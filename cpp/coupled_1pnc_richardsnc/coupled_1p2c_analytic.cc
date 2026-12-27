// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:

/*!
 * Couples the root system stomata model (based on 1pnc),
 * to the richards equation (in soil) with a monolythic coupling
 *
 * Same as coupled_1p2c.cc, but with an analytic Jacobian (DiffMethod::analytic) in both domains and
 * for the root-soil coupling, see propertiesCC_analytic.hh.
 * With [Assembly] CheckJacobian = true, the analytic Jacobian is compared to the numeric one
 * before the time loop (see checkJacobian below).
 */
#include <config.h>

#include <ctime>
#include <iostream>
#include <iomanip>
#include <fstream>
#include <random>
#include <algorithm>

// Dune
#include <dune/common/parallel/mpihelper.hh>
#include <dumux/common/initialize.hh>
#include <dune/common/timer.hh>
#include <dune/grid/io/file/dgfparser/dgfexception.hh>
#include <dune/grid/io/file/vtk.hh>
#include <dune/istl/io.hh>
#include <dune/grid/common/rangegenerators.hh>

// Dumux
#include <dumux/common/parameters.hh>
// #include <dumux/common/valgrind.hh>
#include <dumux/common/dumuxmessage.hh>
#include <dumux/common/defaultusagemessage.hh>
#include <dumux/linear/seqsolverbackend.hh> 
#include <dumux/linear/istlsolvers.hh>
#include <dumux/linear/linearsolvertraits.hh>
#include <dumux/linear/linearalgebratraits.hh>
#include <dumux/linear/blockdiagamgumfpacksolver.hh> // dumux-rosi: AMG (soil, reused hierarchy) + UMFPack (roots)
#include <dune/common/std/type_traits.hh> // Dune::Std::is_detected_v 
#include <dumux/nonlinear/newtonsolver.hh>
#include <dumux/common/timeloop.hh>
#include <dumux/assembly/fvassembler.hh>
#include <dumux/io/vtkoutputmodule.hh>
#include <dumux/io/grid/gridmanager.hh>

// #include <dumux/periodic/tpfa/periodicnetworkgridmanager.hh>
#include <dumux/periodic/tpfa/fvgridgeometry.hh>

#include <dumux/multidomain/traits.hh>
#include <dumux/multidomain/subdomaincclocalassembler.hh> // dumux-rosi version (analytic fix), must come before fvassembler.hh
#include <dumux/multidomain/fvassembler.hh>
#include <dumux/multidomain/newtonsolver.hh>

// growth model
#include <Plant.h>

// dumux-rosi
#include <dumux/growth/rootsystemgridfactory.hh>
#include <dumux/growth/growthinterface.hh>
#include <dumux/growth/cplantboxadapter.hh>
#include <dumux/growth/gridgrowth.hh>

#include "../roots_1pnc/rootsproblem_1p2c_analytic.hh" // root model with analytic derivatives
#include "../soil_richardsnc/richards1p2cproblem_analytic.hh" // Richards model in soil with point source derivatives

#include "propertiesCC_analytic.hh" // includes root properties, soil properties, analytic coupling manager

namespace Dumux {

using SoilTypeTag = Properties::TTag::Richards2CAnalyticCC;
using RootTypeTag = Properties::TTag::RootsOnePTwoCAnalyticCCTpfa;



/**
 * debugging
 */
using SoilFVGridGeometry = GetPropType<SoilTypeTag, Properties::GridGeometry>;
template<class SoilGridVariables, class SoilSolution>
void soilControl(const SoilFVGridGeometry& gridGeometry, const SoilGridVariables& gridVariables,
    const SoilSolution& sol, const SoilSolution& oldSol, double t, double dt) {
    double cVol = 0.;
    double oldVol = 0.;
    const auto& gridView = gridGeometry.gridView();  // soil
    for (const auto& element : elements(gridView)) { // soil elements
        auto fvGeometry = localView(gridGeometry); // soil solution -> volume variable
        fvGeometry.bindElement(element);
        auto elemVolVars = localView(gridVariables.curGridVolVars());
        elemVolVars.bindElement(element, fvGeometry, sol);
        for (const auto& scv : scvs(fvGeometry)) {
            cVol += elemVolVars[scv].saturation(0)*scv.volume();
        }
        elemVolVars.bindElement(element, fvGeometry, oldSol);
        for (const auto& scv : scvs(fvGeometry)) {
            oldVol += elemVolVars[scv].saturation(0)*scv.volume();
        }
    }
    std::cout << "\nWater in domain: " << cVol*1.e6 << " g at day " << t/24/3600 << " \n";
    std::cout << "...   a change of: " << (oldVol-cVol)*1.e3 << " kg = " << (oldVol-cVol)*1.e6*24*3600/dt << " g/day \n" ;
}

/*!
 * As assembler.updateAfterGridAdaption(), but if only the root grid has changed: the sparsity pattern of the soil block
 * of the Jacobian depends only on the soil grid and is kept
 */
template<class Assembler, class CouplingManager>
void updateAssemblerAfterRootGrowth(Assembler& assembler, CouplingManager& couplingManager)
{
    using namespace Dune::Indices;
    const auto& soilGG = assembler.gridGeometry(_0);
    const auto& rootGG = assembler.gridGeometry(_1);
    auto& jacobian = assembler.jacobian();
    getJacobianPattern<true>(rootGG).exportIdx(jacobian[_1][_1]);
    getCouplingJacobianPattern<true>(couplingManager, _0, soilGG, _1, rootGG).exportIdx(jacobian[_0][_1]);
    getCouplingJacobianPattern<true>(couplingManager, _1, rootGG, _0, soilGG).exportIdx(jacobian[_1][_0]);
    assembler.residual()[_1].resize(rootGG.numDofs());
    if (couplingManager.hasColors()) // multithreaded assembly
        couplingManager.computeColorsForAssembly();
}

/**
 * Compares the analytic with the numeric Jacobian at a perturbed state: pressures +- amplitude
 * (Assembly.CheckJacobianSoilPressure, Assembly.CheckJacobianRootPressure [Pa]), solute mass fractions
 * in [0, Assembly.CheckJacobianFraction]. Prints, for each of the four blocks (soil/root rows and columns) and each
 * block entry (equation, primary variable), the largest difference relative to the largest numeric entry of the same
 * equation and primary variable in the same matrix row of the same block.
 * Restores the coupling manager and the grid variables to x afterwards.
 */
template<class NumericAssembler, class AnalyticAssembler, class Problems, class GridGeometries, class GridVariablesTuple,
         class CouplingManager, class TimeLoop, class SolutionVector>
void checkJacobian(AnalyticAssembler& analyticAssembler, const Problems& problems, const GridGeometries& gridGeometries,
                   const GridVariablesTuple& gridVariables, std::shared_ptr<CouplingManager> couplingManager,
                   std::shared_ptr<TimeLoop> timeLoop, const SolutionVector& x)
{
    using namespace Dune::Hybrid;
    constexpr int numEq = 2;
    const double pAmplitude[2] = { getParam<double>("Assembly.CheckJacobianSoilPressure", 1.e4), // [Pa]
                                   getParam<double>("Assembly.CheckJacobianRootPressure", 2.e5) }; // [Pa]
    const double fractionMax = getParam<double>("Assembly.CheckJacobianFraction", 1.e-3); // [1]
    std::mt19937 gen(42);
    std::uniform_real_distribution<double> dist(0., 1.);
    SolutionVector xTest = x, xOldTest = x;
    forEach(std::make_index_sequence<2>(), [&](const auto d) {
        for (std::size_t i = 0; i < x[d].size(); ++i) {
            xTest[d][i][0] += pAmplitude[d]*(2.*dist(gen) - 1.);
            xTest[d][i][1] = fractionMax*dist(gen);
            xOldTest[d][i][1] = fractionMax*dist(gen);
        }
    });

    auto numericAssembler = std::make_shared<NumericAssembler>(problems, gridGeometries, gridVariables, couplingManager, timeLoop, xOldTest);
    numericAssembler->setPreviousSolution(xOldTest);
    analyticAssembler.setPreviousSolution(xOldTest);

    couplingManager->updateSolution(xTest);
    numericAssembler->updateGridVariables(xTest);
    numericAssembler->assembleJacobianAndResidual(xTest);
    const auto An = numericAssembler->jacobian();
    const auto rn = numericAssembler->residual();
    couplingManager->updateSolution(xTest);
    analyticAssembler.updateGridVariables(xTest);
    analyticAssembler.assembleJacobianAndResidual(xTest);
    const auto& Aa = analyticAssembler.jacobian();
    const auto& ra = analyticAssembler.residual();

    const char* domainName[2] = { "soil", "root" };
    const char* eqName[2] = { "water ", "solute" };
    const char* pvName[2] = { "p", "X" };
    std::cout << "\n*** Jacobian check: analytic vs numeric (relative to the largest numeric entry of the same equation and variable in the row of the block) ***\n";
    std::cout << std::scientific << std::setprecision(3);
    forEach(std::make_index_sequence<2>(), [&](const auto di) {
        double maxRes = 0., maxResDiff = 0.;
        for (std::size_t i = 0; i < rn[di].size(); ++i)
            for (int e = 0; e < numEq; ++e) {
                maxRes = std::max(maxRes, std::abs(rn[di][i][e]));
                maxResDiff = std::max(maxResDiff, std::abs(rn[di][i][e] - ra[di][i][e]));
            }
        std::cout << domainName[di] << " residual: max |r| " << maxRes << ", max |r_analytic - r_numeric| " << maxResDiff << "\n";
    });
    forEach(std::make_index_sequence<2>(), [&](const auto di) {
        forEach(std::make_index_sequence<2>(), [&](const auto dj) {
            const auto& Bn = An[di][dj];
            const auto& Ba = Aa[di][dj];
            double maxRel[numEq][numEq] = {}, maxNum[numEq][numEq] = {};
            std::size_t worstRow[numEq][numEq] = {}, worstCol[numEq][numEq] = {};
            double worstNum[numEq][numEq] = {}, worstAna[numEq][numEq] = {};
            for (auto row = Bn.begin(); row != Bn.end(); ++row) {
                const auto i = row.index();
                double rowScale[numEq][numEq] = {};
                for (auto col = row->begin(); col != row->end(); ++col)
                    for (int e = 0; e < numEq; ++e)
                        for (int v = 0; v < numEq; ++v) {
                            rowScale[e][v] = std::max(rowScale[e][v], std::abs((*col)[e][v]));
                            maxNum[e][v] = std::max(maxNum[e][v], std::abs((*col)[e][v]));
                        }
                for (auto col = row->begin(); col != row->end(); ++col) {
                    const auto j = col.index();
                    for (int e = 0; e < numEq; ++e)
                        for (int v = 0; v < numEq; ++v) {
                            const double num = (*col)[e][v];
                            const double ana = Ba[i][j][e][v];
                            const double rel = rowScale[e][v] > 0. ? std::abs(ana - num)/rowScale[e][v] : std::abs(ana - num);
                            if (rel > maxRel[e][v]) {
                                maxRel[e][v] = rel; worstRow[e][v] = i; worstCol[e][v] = j;
                                worstNum[e][v] = num; worstAna[e][v] = ana;
                            }
                        }
                }
            }
            for (int e = 0; e < numEq; ++e)
                for (int v = 0; v < numEq; ++v)
                    std::cout << "d " << domainName[di] << " " << eqName[e] << " / d " << domainName[dj] << " " << pvName[v]
                        << ": max rel. error " << maxRel[e][v] << " (row " << worstRow[e][v] << ", col " << worstCol[e][v]
                        << ": numeric " << worstNum[e][v] << ", analytic " << worstAna[e][v] << "; max |numeric| " << maxNum[e][v] << ")\n";
        });
    });
    std::cout << std::defaultfloat << "***\n\n";

    couplingManager->updateSolution(x); // restore
    analyticAssembler.updateGridVariables(x);
}

/*!
 * Multidomain Newton solver that accumulates the wall time spent in assembly, in the linear solver,
 * and in the update of the secondary variables (and the coupling) after each Newton update,
 * over all Newton iterations of the whole run (failed time steps included)
 *
 * Line search (Newton.UseLineSearch = true, default false): an update that does not reduce the residual is halved, up to
 * Newton.LineSearchMinRelaxationFactor. Helps if Newton overshoots, e.g. heavy rain on very dry soil, but costs a residual
 * evaluation per iteration. With Newton.LineSearchOnlyIfDifficult = true (default false: always), it is used only in
 * difficult time steps: from the start, if the last attempt failed or the last time step was difficult; otherwise from the
 * iteration on in which the maximum relative shift grows, or after Newton.LineSearchMaxEasyIterations (default 5) iterations.
 * A time step is not difficult any more if it needs at most that many iterations and no update is shortened.
 *
 * Newton.MaxSoluteShift (default 0: off): additional convergence criterion for the solute, the largest change of the mole or
 * mass fraction in the last iteration divided by the largest value, in the soil and in the roots. Newton.MaxRelativeShift does
 * not control the solute: for values below 1 it is the absolute change, and the fractions are tiny.
 */
template<class Assembler, class LinearSolver, class CouplingManager>
class TimedMultiDomainNewtonSolver : public MultiDomainNewtonSolver<Assembler, LinearSolver, CouplingManager>
{
    using ParentType = MultiDomainNewtonSolver<Assembler, LinearSolver, CouplingManager>;
    using Variables = typename ParentType::Variables;
    using SolutionVector = typename Assembler::SolutionVector;
    using ResidualVector = typename Assembler::ResidualType;
    template<class S>
    using HasReset = decltype(std::declval<S&>().reset());
public:
    using ParentType::ParentType;

    //! start of the Newton solve of a time step (also after a failed attempt): linear solvers that keep a
    //! preconditioner between solves (e.g. BlockDiagAMGUMFPackBiCGSTABSolver) rebuild it
    void newtonBegin(Variables& vars) override
    {
        ParentType::newtonBegin(vars);
        lineSearch_ = !onlyIfDifficult_ || difficult_;
        shortened_ = false;
        if constexpr (Dune::Std::is_detected_v<HasReset, LinearSolver>)
            this->linearSolver().reset();
    }

    void assembleLinearSystem(const Variables& vars) override
    {
        Dune::Timer timer;
        ParentType::assembleLinearSystem(vars);
        assembleTime += timer.elapsed();
    }

    //! an attempt failed: the next one uses the line search from the start
    void newtonFail(Variables& vars) override
    {
        ParentType::newtonFail(vars);
        difficult_ = true;
    }

    void newtonSucceed() override
    {
        ParentType::newtonSucceed();
        difficult_ = lineSearch_ && (shortened_ || this->numSteps_ > maxEasyIterations_);
        if (lineSearch_)
            ++numLineSearchSteps;
    }

    void newtonEndStep(Variables& vars, const SolutionVector& uLastIter) override
    {
        if (maxSoluteShift_ > 0.)
        {
            using namespace Dune::Hybrid;
            const auto& x = VariablesBackend<Variables>::dofs(vars);
            soluteShift_ = 0.;
            forEach(std::make_index_sequence<2>(), [&](const auto d) {
                double maxValue = 0.;
                for (const auto& v : x[d])
                    maxValue = std::max(maxValue, std::abs(double(v[1])));
                if (maxDeltaSolute_[d] > 0.)
                    soluteShift_ = std::max(soluteShift_, maxDeltaSolute_[d]/std::max(maxValue, 1.e-30));
            });
            this->endIterMsgStream_ << ", solute shift = " << soluteShift_;
        }
        ParentType::newtonEndStep(vars, uLastIter);
    }

    bool newtonConverged() const override
    { return ParentType::newtonConverged() && (maxSoluteShift_ <= 0. || soluteShift_ <= maxSoluteShift_); }

    int numLineSearchSteps = 0; //!< number of time steps in which the line search was used
    double assembleTime = 0.; //!< [s] wall time in assembly (residual and Jacobian)
    double solveTime = 0.; //!< [s] wall time in the linear solver
    double updateTime = 0.; //!< [s] wall time updating secondary variables and coupling after a Newton update

protected:
    bool solveLinearSystem_(ResidualVector& deltaU) override
    {
        Dune::Timer timer;
        bool converged = false;
        try { converged = this->linearSolver().solve(this->assembler().jacobian(), deltaU, this->assembler().residual()); } // as NewtonSolver::solveLinearSystem_ (private)
        catch (...) { solveTime += timer.elapsed(); throw; } // a failed linear solve also costs time
        solveTime += timer.elapsed();
        if (maxSoluteShift_ > 0.)
        {
            using namespace Dune::Hybrid;
            forEach(std::make_index_sequence<2>(), [&](const auto d) {
                maxDeltaSolute_[d] = 0.;
                for (const auto& v : deltaU[d])
                    maxDeltaSolute_[d] = std::max(maxDeltaSolute_[d], std::abs(double(v[1])));
            });
        }
        return converged;
    }

    void solutionChanged_(Variables& vars, const SolutionVector& uCurrentIter) override
    {
        Dune::Timer timer;
        ParentType::solutionChanged_(vars, uCurrentIter);
        updateTime += timer.elapsed();
    }

    //! called by the Newton solver instead of the normal update if Newton.UseLineSearch = true
    void lineSearchUpdate_(Variables& vars, const SolutionVector& uLastIter, const ResidualVector& deltaU) override
    {
        using Backend = VariablesBackend<Variables>;
        const bool shiftGrows = this->numSteps_ > 0 && this->shift_ > this->lastShift_; // shift_: of the full update deltaU
        if (!lineSearch_ && (shiftGrows || this->numSteps_ >= maxEasyIterations_))
            lineSearch_ = true;

        auto uCurrentIter = uLastIter;
        if (!lineSearch_) // full update
        {
            Backend::axpy(-1.0, deltaU, uCurrentIter);
            solutionChanged_(vars, uCurrentIter);
            return;
        }

        // residual before the update: still in the assembler. Not known otherwise, if the last update was made without line search
        this->lastReduction_ = this->linearSolver().norm(this->assembler().residual())/this->initialResidual_;
        for (double lambda = 1.0; ; lambda *= 0.5)
        {
            uCurrentIter = uLastIter;
            Backend::axpy(-lambda, deltaU, uCurrentIter);
            solutionChanged_(vars, uCurrentIter);
            this->computeResidualReduction_(vars);
            if (this->reduction_ < this->lastReduction_ || lambda <= minRelaxationFactor_)
            {
                shortened_ = shortened_ || lambda < 1.0;
                this->endIterMsgStream_ << ", line search: residual " << this->lastReduction_ << " -> " << this->reduction_
                                        << " with " << lambda << " x update";
                return;
            }
        }
    }

private:
    const bool onlyIfDifficult_ = getParam<bool>("Newton.LineSearchOnlyIfDifficult", false);
    const int maxEasyIterations_ = getParam<int>("Newton.LineSearchMaxEasyIterations", 5);
    const double minRelaxationFactor_ = getParam<double>("Newton.LineSearchMinRelaxationFactor", 0.125); // as in Dumux::NewtonSolver
    const double maxSoluteShift_ = getParam<double>("Newton.MaxSoluteShift", 0.);
    double soluteShift_ = 0.; // in the last iteration
    std::array<double, 2> maxDeltaSolute_ = {{0., 0.}}; // largest change in the soil and in the roots
    bool lineSearch_ = false; // in use in the current time step
    bool shortened_ = false;  // an update of the current time step was shortened
    bool difficult_ = false;  // the last time step or attempt was difficult
};

/*!
 * Starting guess of the Newton solver for the next time step, extrapolated from the last one:
 *   guess = last solution + (change per second in the last time step) * (new time step size)
 * Only the start of the iteration changes, not the equations or the convergence criterion.
 *
 * After each time step the extrapolation is compared with the solution that was found. It is used for the next time step
 * only if its error was less than maxError times the change of the solution (i.e. maxError times the error of starting
 * from the last solution). So it switches itself off if conditions change suddenly (rain, start of stress), and on again.
 * If Newton does not converge from the guess, DuMux retries from the last solution (NewtonSolver::solve).
 */
template<class SolutionVector>
class StartingGuess
{
    static constexpr int pressureIdx = 0;
    static constexpr int soluteIdx = 1;
public:
    StartingGuess(const SolutionVector& sol, double maxError) : rate(sol), maxError_(maxError) { rate = 0.; }

    //! before solving a time step of size dt: replaces sol (the last solution) by the guess, returns false if sol is unchanged
    bool apply(SolutionVector& sol, double dt)
    {
        if (!hasRate_)
            return false;
        guess_ = sol;
        forEachDomain_([&](const auto i) {
            for (std::size_t k = 0; k < guess_[i].size(); ++k) {
                const double c = guess_[i][k][soluteIdx];
                guess_[i][k].axpy(dt, rate[i][k]);
                if (guess_[i][k][soluteIdx] < 0.) // no negative concentrations
                    guess_[i][k][soluteIdx] = std::max(0., c);
            }
        });
        dtGuess_ = dt;
        hasGuess_ = true;
        if (!(error_ < maxError_))
            return false;
        sol = guess_;
        ++numUsed;
        return true;
    }

    //! after solving a time step, dt is the time step size that was solved (smaller than in apply() after a failed attempt)
    void update(const SolutionVector& sol, const SolutionVector& oldSol, double dt)
    {
        error_ = std::numeric_limits<double>::max();
        if (hasGuess_ && dt == dtGuess_) {
            error_ = 0.;
            forEachDomain_([&](const auto i) { // largest pressure error, the larger ratio of the two domains
                double e = 0., change = 0.;
                for (std::size_t k = 0; k < sol[i].size(); ++k) {
                    e = std::max(e, std::abs(guess_[i][k][pressureIdx] - sol[i][k][pressureIdx]));
                    change = std::max(change, std::abs(oldSol[i][k][pressureIdx] - sol[i][k][pressureIdx]));
                }
                error_ = std::max(error_, e/std::max(change, 1.e-30));
            });
        }
        rate = sol;
        rate -= oldSol;
        rate *= 1./dt;
        hasRate_ = true;
        hasGuess_ = false;
    }

    double error() const { return error_; } //!< error of the last extrapolation relative to the change of the solution

    SolutionVector rate; //!< change per second in the last time step, must be transferred to the new grid after growth
    int numUsed = 0;

private:
    template<class F>
    static void forEachDomain_(F&& f)
    { Dune::Hybrid::forEach(std::make_index_sequence<SolutionVector::size()>(), std::forward<F>(f)); }

    SolutionVector guess_;
    double maxError_;
    double error_ = std::numeric_limits<double>::max();
    double dtGuess_ = 0.;
    bool hasRate_ = false;
    bool hasGuess_ = false;
};

} // namespace Dumux



/**
 * and so it begins...
 */
int main(int argc, char** argv) try
{
    using namespace Dumux;

    // initialize MPI (finalize is done automatically on exit), and the multithreading backend (DUMUX_NUM_THREADS)
    Dumux::initialize(argc, argv);
    const auto& mpiHelper = Dune::MPIHelper::instance(argc, argv); // of type MPIHelper, or FakeMPIHelper (in mpihelper.hh)
    if (mpiHelper.rank() == 0) { // print dumux start message
        DumuxMessage::print(/*firstCall=*/true);
    } else {
        throw Dumux::ParameterException("Care! Foamgrid does not support parallel computation");
    }

    // parse command line arguments and input fileProperties
    Parameters::init(argc, argv);
    // optional file with solver settings (e.g. input/fast_settings.input). Files read earlier take precedence:
    // command line, input file, settings file, root file, soil file
    if (hasParam("Problem.SettingsFile"))
        Parameters::init(0, argv, getParam<std::string>("Problem.SettingsFile"));
    std::string rootName = getParam<std::string>("Problem.RootName");
    Parameters::init(0, argv, rootName);
    std::string soilName = getParam<std::string>("Problem.SoilName");
    Parameters::init(0, argv, soilName);
    Parameters::init(argc, argv);

    // Define the sub problem type tags (see properties.hh)
    int simtype = Properties::simtype;

    // soil grid
    GridManager<GetPropType<SoilTypeTag, Properties::Grid>> soilGridManager;
    soilGridManager.init("Soil"); // pass parameter group (see input file)

    // soil grid geometry
    const auto& soilGridView = soilGridManager.grid().leafGridView();
    using SoilFVGridGeometry = GetPropType<SoilTypeTag, Properties::GridGeometry>;
    auto soilGridGeometry = std::make_shared<SoilFVGridGeometry>(soilGridView);
    soilGridGeometry->update(soilGridView);

    // root gridmanager and grid
    using GlobalPosition = Dune::FieldVector<double, 3>;
    using Grid = Dune::FoamGrid<1, 3>;
    std::shared_ptr<Grid> rootGrid;
    GridManager<Grid> rootGridManager; // only for dgf
    std::shared_ptr<CPlantBox::Plant> rootSystem; // only for rootbox
    bool artificialShoot = false; // only for rootbox: extra segment between the seed node and the root collar
    std::shared_ptr<CPlantBox::SDF_PlantBox> soilBox; // only for rootbox: soil domain [cm]
    std::shared_ptr<CPlantBox::SDF_PlantBox> confiningBox; // only for rootbox: confining geometry of the roots = soil domain minus a margin [cm]
    GrowthModule::GrowthInterface<GlobalPosition>* growth = nullptr; // in case of RootBox (or in future PlantBox)
	double initialTime = getParam<double>("RootSystem.Grid.InitialT", 1.);
	// random seed of the root growth: 0 (default) = no seed (CPlantBox seeds from the clock), > 0 = same plant in every run
	const int seed = getParam<int>("RootSystem.Seed", 0);
	if (seed < 0)
	    DUNE_THROW(Dune::InvalidStateException, "RootSystem.Seed must be >= 0 (0 = no seed), got " << seed);
    if (simtype==Properties::dgf) { // for a static dgf grid
        std::cout << "\nSimulation type is dgf \n\n" << std::flush;
        rootGridManager.init("RootSystem");
        rootGrid = std::shared_ptr<Grid>(&rootGridManager.grid(), Properties::empty_delete<Grid>());
    } else if (simtype==Properties::rootbox) { // for a root model (static or dynamic)
        std::cout << "\nSimulation type is RootBox \n\n" << std::flush;
        // the seed goes to the constructor, not to setSeed(): setSeed() only resets the organism's generator,
        // while the tropism seeds its own generators from the constructor's seed value (getSeedVal())
        rootSystem = std::make_shared<CPlantBox::Plant>(static_cast<unsigned int>(seed));
        rootSystem->readParameters(getParam<std::string>("RootSystem.Grid.File"));//, "modelparameter/");
        // make sure we don't grow above the soil, but allow to grow in x and y because we will do the periodic mapping TODO
        // rootSystem->setGeometry(new CPlantBox::SDF_HalfPlane(CPlantBox::Vector3d(0.,0.,0.5), CPlantBox::Vector3d(0.,0.,1.))); // care, collar needs to be top, make sure plant seed is located below -1 cm
        const auto size = soilGridGeometry->bBoxMax() - soilGridGeometry->bBoxMin();
        soilBox = std::make_shared<CPlantBox::SDF_PlantBox>(size[0]*100, size[1]*100, size[2]*100);
        // CPlantBox confines the roots only softly: single tips can end up slightly outside of its geometry (0.13 cm in the 140 days
        // of input/jorda2021_scenario2.input). With a margin [cm] to the side and bottom walls they stay inside the soil domain.
        const double margin = getParam<double>("RootSystem.Grid.ConfinementMargin", 0.);
        confiningBox = std::make_shared<CPlantBox::SDF_PlantBox>(size[0]*100 - 2*margin, size[1]*100 - 2*margin, size[2]*100 - margin);
        rootSystem->setGeometry(confiningBox);
        rootSystem->initialize();
		rootSystem->simulate(initialTime, true);//need to have the plant grow befor creating the grid
        double shootZ = getParam<double>("RootSystem.Grid.ShootZ", 0.); // root system initial time
        artificialShoot = getParam<bool>("RootSystem.Grid.ArtificialShoot", false);
        if (!artificialShoot) { // the collar boundary condition needs an open end
            int atCollar = 0;
            for (const auto& s : rootSystem->getSegments()) { atCollar += (s.x == 0); }
            if (atCollar > 1) {
                DUNE_THROW(Dune::InvalidStateException, atCollar << " roots start at the collar node, which is then no boundary of the root grid: "
                           << "the plant would not transpire. Set RootSystem.Grid.ArtificialShoot = true");
            }
        }
        rootGrid = GrowthModule::RootSystemGridFactory::makeGrid(*rootSystem, shootZ, true, artificialShoot); // in dumux/growth/rootsystemgridfactory.hh
        //  todo static soil for hydrotropsim ...
        //    auto soilLookup = SoilLookUpBBoxTree<GrowthModule::Grid> (soilGridView, soilGridGeoemtry->boundingBoxTree(), saturation);
        //    rootSystem->setSoil(&soilLookup);
        growth = new GrowthModule::CPlantBoxAdapter<GlobalPosition>(rootSystem, artificialShoot);
    }

    // checks that all root nodes are inside the soil domain (CPlantBox confines the roots only softly)
    auto checkConfinement = [&](double t) {
        if (!soilBox) { return; } // dgf grid, no confining geometry
        const auto nodes = rootSystem->getNodes(); // [cm]
        int c = 0;
        double maxDist = 0.; // [cm]
        for (const auto& n : nodes) {
            double d = soilBox->getDist(n); // < 0 inside, > 0 outside [cm]
            if (d > 0.) {
                c++;
                maxDist = std::max(maxDist, d);
            }
        }
        std::cout << "checkConfinement() at t = " << t/86400. << " d: " << c << " of " << nodes.size()
                  << " root nodes outside the soil domain\n" << std::flush;
        if (c > 0) {
            DUNE_THROW(Dune::InvalidStateException, "checkConfinement(): " << c << " of " << nodes.size()
                       << " root nodes are outside the soil domain, furthest " << maxDist << " cm outside (t = " << t/86400. << " d)");
        }
    };
    checkConfinement(0.); // initial root system

    // tip movement [cm] since the last rebuild of the root-soil coupling that triggers a new one (0: any movement)
    const double rebuildTolerance = getParam<double>("RootSystem.Grid.RebuildTolerance", 1.e-2);
    std::vector<CPlantBox::Vector3d> nodesAtRebuild; // root nodes at the last rebuild [cm]
    if (rootSystem) { nodesAtRebuild = rootSystem->getNodes(); }

    // root grid geometry
    const auto& rootGridView = rootGrid->leafGridView();
    using FVGridGeometry = GetPropType<RootTypeTag, Properties::GridGeometry>;
    auto rootGridGeometry = std::make_shared<FVGridGeometry>(rootGridView);
    rootGridGeometry->update(rootGridView);

    ////////////////////////////////////////////////////////////
    // run stationary or dynamic problem on this grid
    ////////////////////////////////////////////////////////////

    // the mixed dimension type traits
    using Traits = MultiDomainTraits<SoilTypeTag, RootTypeTag>;
    constexpr auto soilDomainIdx = Traits::template SubDomain<0>::Index();
    constexpr auto rootDomainIdx = Traits::template SubDomain<1>::Index();

    // the coupling manager
    using CouplingManager = GetPropType<SoilTypeTag, Properties::CouplingManager>;
    auto couplingManager = std::make_shared<CouplingManager>(soilGridGeometry, rootGridGeometry);

    // the problems
    using SoilProblem = GetPropType<SoilTypeTag, Properties::Problem>;
    auto soilProblem = std::make_shared<SoilProblem>(soilGridGeometry);
    soilProblem->setCouplingManager(&(*couplingManager));
    using RootProblem = GetPropType<RootTypeTag, Properties::Problem>;
    auto rootProblem = std::make_shared<RootProblem>(rootGridGeometry);
    rootProblem->setCouplingManager(&(*couplingManager));

    // the solution vector
    Traits::SolutionVector sol;
    sol[soilDomainIdx].resize(soilGridGeometry->numDofs());
    sol[rootDomainIdx].resize(rootGridGeometry->numDofs());
    soilProblem->applyInitialSolution(sol[soilDomainIdx]);
    rootProblem->applyInitialSolution(sol[rootDomainIdx]);
    auto oldSol = sol;

    // initial root growth
    GrowthModule::GridGrowth<RootTypeTag>* gridGrowth = nullptr;
    if (simtype==Properties::rootbox) {
        gridGrowth = new GrowthModule::GridGrowth<RootTypeTag>(rootGrid, rootGridGeometry, growth, sol[rootDomainIdx]); // in growth/gridgrowth.hh
        // std::cout << "...grid grower initialized \n" << std::flush;
        // initialTime = getParam<double>("RootSystem.Grid.InitialT")*24*3600;
        // gridGrowth->grow(initialTime);
        // std::cout << "\ninitial growth performed... \n" << std::flush;
    }

    // obtain parameters from the cplantbox or dgf
    if (simtype==Properties::dgf) {
        rootProblem->spatialParams().initParameters(*rootGridManager.getGridData());
    } else if (simtype==Properties::rootbox){
        rootProblem->spatialParams().updateParameters(*growth);
    }

    // the solution vector
    sol[soilDomainIdx].resize(soilGridGeometry->numDofs());
    sol[rootDomainIdx].resize(rootGridGeometry->numDofs());
    soilProblem->applyInitialSolution(sol[soilDomainIdx]);
    rootProblem->applyInitialSolution(sol[rootDomainIdx]);
    oldSol = sol;


    // coupling manager
    couplingManager->init(soilProblem, rootProblem, sol);
    soilProblem->computePointSourceMap();
    rootProblem->computePointSourceMap();

    // the grid variables
    using SoilGridVariables = GetPropType<SoilTypeTag, Properties::GridVariables>;
    auto soilGridVariables = std::make_shared<SoilGridVariables>(soilProblem, soilGridGeometry);
    soilGridVariables->init(sol[soilDomainIdx]);
    using RootGridVariables = GetPropType<RootTypeTag, Properties::GridVariables>;
    auto rootGridVariables = std::make_shared<RootGridVariables>(rootProblem, rootGridGeometry);
    rootGridVariables->init(sol[rootDomainIdx]);

    // update the saturation vector
    // RootSoil::updateSaturation(saturation, *soilGridGeoemtry, *soilGridVariables, sol[soilDomainIdx]);

    // get some time loop parameters & instantiate time loop
    bool grow = false;
    const auto tEnd = getParam<double>("TimeLoop.TEnd");
    std::shared_ptr<CheckPointTimeLoop<double>> timeLoop;
    if (tEnd > 0) { // dynamic problem
        grow = getParam<bool>("RootSystem.Grid.Grow", false); // use grid growth
        auto initialDt = getParam<double>("TimeLoop.DtInitial"); // initial time step
        timeLoop = std::make_shared<CheckPointTimeLoop<double>>(/*start time*/0., initialDt, tEnd);
        timeLoop->setMaxTimeStepSize(getParam<double>("TimeLoop.MaxTimeStepSize"));
        if (hasParam("TimeLoop.CheckTimes")) {
            std::vector<double> checkPoints = getParam<std::vector<double>>("TimeLoop.CheckTimes");
            std::cout << "using "<< checkPoints.size() << "check times \n";
            for (auto p : checkPoints) {
                timeLoop->setCheckPoint(p);
            }
        }
        if (hasParam("TimeLoop.PeriodicCheckTimes")) {
            std::cout << "using periodic check times \n";
            timeLoop->setPeriodicCheckPoint(getParam<double>("TimeLoop.PeriodicCheckTimes"));
        }
    } else { // static
    }

    // intialize the vtk output module
    using SoilSolution = std::decay_t<decltype(sol[soilDomainIdx])>;
    VtkOutputModule<SoilGridVariables, SoilSolution> soilVtkWriter(*soilGridVariables, sol[soilDomainIdx], soilProblem->name());
    GetPropType<SoilTypeTag, Properties::IOFields>::initOutputModule(soilVtkWriter);
    soilVtkWriter.write(0.0);

    using RootSolution = std::decay_t<decltype(sol[rootDomainIdx])>;
    VtkOutputModule<RootGridVariables, RootSolution> rootVtkWriter(*rootGridVariables, sol[rootDomainIdx], rootProblem->name());
    GetPropType<RootTypeTag, Properties::IOFields>::initOutputModule(rootVtkWriter);

    rootProblem->userData("pSoil", sol[rootDomainIdx]);
    rootProblem->userData("pXylem", sol[rootDomainIdx]); // xylem pressure head [cm]
    rootProblem->userData("radius", sol[rootDomainIdx]);
    rootProblem->userData("order", sol[rootDomainIdx]);
    rootProblem->userData("id", sol[rootDomainIdx]);
    rootProblem->userData("axialFlux", sol[rootDomainIdx]); // todo wrong (coarse approximation)
    rootProblem->userData("radialFlux", sol[rootDomainIdx]);
    rootProblem->userData("age", sol[rootDomainIdx]);
    rootProblem->userData("initialPressure",sol[rootDomainIdx]);
    rootProblem->userData("kr", sol[rootDomainIdx]);
    rootProblem->userData("kx", sol[rootDomainIdx]);
    rootVtkWriter.addField(rootProblem->p(), "p [cm]");
    rootVtkWriter.addField(rootProblem->pXylem(), "p xylem [cm]");
    rootVtkWriter.addField(rootProblem->radius(), "radius [m]"); // not in cm, because of tube plot
    rootVtkWriter.addField(rootProblem->order(), "order [1]");
    rootVtkWriter.addField(rootProblem->id(), "id [1]");
    rootVtkWriter.addField(rootProblem->axialFlux(), "axial flux [cm3/d]");
    rootVtkWriter.addField(rootProblem->radialFlux(), "radial flux [cm3/d]");
    rootVtkWriter.addField(rootProblem->age(), "age [d]");
    rootVtkWriter.addField(rootProblem->initialPressure(), "initial pressure [cm]");
    rootVtkWriter.addField(rootProblem->kr(), "kr [cm/hPa/d]");
    rootVtkWriter.addField(rootProblem->kx(), "kx [cm4/hPa/day]");
    rootProblem->updateSoilPressure(); // soil pressure head around the segments [cm]
    rootVtkWriter.write(0.0);

    // the assembler with time loop for instationary problem
    using Assembler = MultiDomainFVAssembler<Traits, CouplingManager, DiffMethod::analytic>;
    std::shared_ptr<Assembler> assembler;
    if (tEnd > 0) {
        assembler = std::make_shared<Assembler>(std::make_tuple(soilProblem, rootProblem),
            std::make_tuple(soilGridGeometry, rootGridGeometry),
            std::make_tuple(soilGridVariables, rootGridVariables),
            couplingManager, timeLoop, oldSol); // dynamic
    } else {
        assembler = std::make_shared<Assembler>(std::make_tuple(soilProblem, rootProblem),
            std::make_tuple(soilGridGeometry, rootGridGeometry),
            std::make_tuple(soilGridVariables, rootGridVariables),
            couplingManager); // static
    }

    // the linear solver
#ifndef LINEARSOLVERTYPE
#define LINEARSOLVERTYPE BlockDiagILU0BiCGSTABSolver // set in CMakeLists.txt, e.g. BlockDiagAMGBiCGSTABSolver
#endif
    using LinearSolver = LINEARSOLVERTYPE;
    auto linearSolver = std::make_shared<LinearSolver>();

    // the non-linear solver
    using NewtonSolver = TimedMultiDomainNewtonSolver<Assembler, LinearSolver, CouplingManager>; // MultiDomainNewtonSolver with timers
    NewtonSolver nonLinearSolver(assembler, linearSolver, couplingManager);

    // optional: extrapolated starting guess for the Newton solver (default: start from the last solution)
    std::unique_ptr<StartingGuess<Traits::SolutionVector>> startingGuess;
    if (tEnd > 0 && getParam<bool>("Newton.ExtrapolateStartingGuess", false)) {
        startingGuess = std::make_unique<StartingGuess<Traits::SolutionVector>>(sol, getParam<double>("Newton.ExtrapolationMaxError", 0.5));
        if (gridGrowth)
            gridGrowth->setAdditionalData(startingGuess->rate[rootDomainIdx]);
    }

    if (tEnd > 0 && getParam<bool>("Assembly.CheckJacobian", false)) {
        rootProblem->setTime(timeLoop->time(), timeLoop->timeStepSize());
        soilProblem->setTime(timeLoop->time(), timeLoop->timeStepSize());
        checkJacobian<MultiDomainFVAssembler<Traits, CouplingManager, DiffMethod::numeric>>(*assembler,
            std::make_tuple(soilProblem, rootProblem), std::make_tuple(soilGridGeometry, rootGridGeometry),
            std::make_tuple(soilGridVariables, rootGridVariables), couplingManager, timeLoop, sol);
    }

    std::cout << "\ni plan to actually start \n" << std::flush;
    if (tEnd > 0) // dynamic
    {
        std::cout << "a time dependent model\n\n" << std::flush;

        // wall time [s] of the parts of the time loop, cumulative; the Newton solver times assembly, linear solver and update itself
        double tGrowth = 0., tNewton = 0., tOutput = 0., tBookkeeping = 0.;
        double tGrid = 0., tRootVars = 0., tCoupling = 0., tSourceMaps = 0., tPattern = 0.; // parts of tGrowth
        Dune::Timer loopTimer, partTimer;
        std::ofstream timingFile(getParam<std::string>("Problem.Name") + "_timing.txt");
        timingFile << "# cumulative wall time [s] per time step: step, simulation time [s], time step size [s], number of root segments, "
                   << "total, assembly, linear solver, Newton update (secondary variables and coupling), Newton other, growth, output (VTK), bookkeeping (postTimeStep, files), rest\n";
        auto writeTiming = [&](int step, std::ostream& os) {
            const double total = loopTimer.elapsed();
            const double newtonOther = tNewton - nonLinearSolver.assembleTime - nonLinearSolver.solveTime - nonLinearSolver.updateTime;
            const double rest = total - tNewton - tGrowth - tOutput - tBookkeeping;
            os << step << ", " << timeLoop->time() << ", " << timeLoop->timeStepSize() << ", " << rootGridGeometry->gridView().size(0) << ", "
               << total << ", " << nonLinearSolver.assembleTime << ", " << nonLinearSolver.solveTime << ", " << nonLinearSolver.updateTime << ", "
               << newtonOther << ", " << tGrowth << ", " << tOutput << ", " << tBookkeeping << ", " << rest << "\n" << std::flush;
        };
        auto printTiming = [&]() {
            const double total = loopTimer.elapsed();
            const double newtonOther = tNewton - nonLinearSolver.assembleTime - nonLinearSolver.solveTime - nonLinearSolver.updateTime;
            const double rest = total - tNewton - tGrowth - tOutput - tBookkeeping;
            auto line = [&](const std::string& name, double v) {
                std::cout << "  " << std::left << std::setw(48) << name << std::right << std::setw(10) << std::fixed << std::setprecision(1)
                          << v << " s " << std::setw(6) << std::setprecision(1) << 100.*v/std::max(total, 1.e-12) << " %\n";
            };
            std::cout << "\nWall time of the time loop up to t = " << timeLoop->time()/86400. << " days:\n";
            line("assembly (residual and Jacobian)", nonLinearSolver.assembleTime);
            line("linear solver", nonLinearSolver.solveTime);
            line("Newton update (secondary variables, coupling)", nonLinearSolver.updateTime);
            line("Newton other (convergence checks, retries...)", newtonOther);
            line("root growth (grid, coupling maps, parameters)", tGrowth);
            line("  - CPlantBox, root grid and parameters", tGrid);
            line("  - secondary variables of the roots", tRootVars);
            line("  - intersections of roots and soil", tCoupling);
            line("  - point source maps", tSourceMaps);
            line("  - matrix pattern and coloring", tPattern);
            line("output (VTK)", tOutput);
            line("bookkeeping (postTimeStep, text files)", tBookkeeping);
            line("rest", rest);
            line("total", total);
            if (nonLinearSolver.numLineSearchSteps > 0)
                std::cout << "Newton line search used in " << nonLinearSolver.numLineSearchSteps << " time steps\n";
            std::cout << std::defaultfloat << std::setprecision(6) << std::flush;
        };
        int step = 0;

        timeLoop->start();
        loopTimer.reset();
        do {

            double t = timeLoop->time(); // dumux time
            double dt = timeLoop->timeStepSize(); // dumux time step
            partTimer.reset();
            rootProblem->setTime(t, dt); // pass current time to the root problem
            rootProblem->postTimeStep(sol[rootDomainIdx], *rootGridVariables);
            rootProblem->writeTranspirationRate(); // add transpiration data into the text file
            soilProblem->setTime(t, dt);
            soilProblem->postTimeStep(sol[soilDomainIdx], *soilGridVariables);
            soilProblem->writeBoundaryFluxes();
            tBookkeeping += partTimer.elapsed();

            partTimer.reset();
            if (simtype==Properties::rootbox) {
                if (grow) {
                    double dt_growth = t + initialTime*24*3600 - growth->simTime(); // growth->simTime() includes the initial time [s]
                    if (dt_growth > 0.) {

                        Dune::Timer growthTimer;
                        const auto lap = [&growthTimer](double& t) { t += growthTimer.elapsed(); growthTimer.reset(); };
                        std::cout << "grow "<<dt_growth<<" "<<t <<" "<< growth->simTime() <<"\n"<< std::flush;

                        gridGrowth->grow(dt_growth);

                        rootProblem->spatialParams().updateParameters(*growth); // new segments, and creation times of moved tips
                        lap(tGrid);

                        // The coupling maps, point sources and matrix pattern of the last rebuild are kept as long as no segment
                        // was added and no tip moved further than rebuildTolerance since that rebuild: nearly fully grown roots
                        // still elongate a little in every step. kr and kx use the current root age in any case.
                        bool rebuild = !growth->newSegments().empty();
                        const auto movedIndices = growth->updatedNodeIndices();
                        const auto movedNodes = growth->updatedNodes(); // [m]
                        for (std::size_t i = 0; i < movedIndices.size() && !rebuild; i++) {
                            const auto& n = nodesAtRebuild.at(movedIndices[i] - (artificialShoot ? 1 : 0)); // [cm]
                            const GlobalPosition old({ n.x/100., n.y/100., n.z/100. });
                            rebuild = (movedNodes[i] - old).two_norm()*100. > rebuildTolerance;
                        }
                        if (rebuild) {

                            checkConfinement(t);
                            rootGridVariables->updateAfterGridAdaption(sol[rootDomainIdx]); // update the secondary variables
                            lap(tRootVars);

                            couplingManager->updateAfterGridAdaption(soilGridGeometry, rootGridGeometry);
                            couplingManager->init(soilProblem, rootProblem, sol); // recompute coupling maps
                            couplingManager->updateSolution(sol); // update the solution vector for the coupling manager

                            lap(tCoupling);

                            soilProblem->computePointSourceMap(); // recompute the coupling sources
                            rootProblem->computePointSourceMap(); // recompute the coupling sources
                            lap(tSourceMaps);

                            updateAssemblerAfterRootGrowth(*assembler, *couplingManager);
                            lap(tPattern);
                            oldSol[rootDomainIdx] = sol[rootDomainIdx]; // update old solution to new grid

                            nodesAtRebuild = rootSystem->getNodes();
                            std::cout << "grew \n"<< std::flush;
                        } else {
                            std::cout << "no root growth above the tolerance, coupling not rebuilt \n"<< std::flush;
                        }
                    }
                }
            }
            tGrowth += partTimer.elapsed();

            // set previous solution for storage evaluations
            assembler->setPreviousSolution(oldSol);

            partTimer.reset();
            if (startingGuess) {
                const double lastError = startingGuess->error();
                const bool used = startingGuess->apply(sol, timeLoop->timeStepSize());
                if (used)
                    assembler->updateGridVariables(sol); // secondary variables of the guess; the Newton solver updates the coupling
                if (lastError < std::numeric_limits<double>::max())
                    std::cout << "Starting guess: " << (used ? "extrapolated" : "last solution")
                              << " (relative error of the last extrapolation " << lastError << ")\n";
            }
            nonLinearSolver.solve(sol, *timeLoop);
            if (startingGuess)
                startingGuess->update(sol, oldSol, timeLoop->timeStepSize());
            tNewton += partTimer.elapsed();

            soilControl(*soilGridGeometry, *soilGridVariables, sol[soilDomainIdx], oldSol[soilDomainIdx], t, dt); //debugging soil water content

            // make the new solution the old solution
            oldSol = sol;
            soilGridVariables->advanceTimeStep();
            rootGridVariables->advanceTimeStep();

            // update the saturation vector
            // updateSaturation(saturation, *soilGridGeoemtry, *soilGridVariables, sol[soilDomainIdx]);

            timeLoop->advanceTimeStep(); // advance to the time loop to the next step

            partTimer.reset();
            if ((timeLoop->isCheckPoint()) || (timeLoop->finished())) { // write vtk output (only at check points)
                if (grow) { // prepare static fields also
                    rootProblem->userData("radius", sol[rootDomainIdx]);
                    rootProblem->userData("order", sol[rootDomainIdx]);
                    rootProblem->userData("id", sol[rootDomainIdx]);
                    rootProblem->userData("initialPressure", sol[rootDomainIdx]);
                }
                rootProblem->userData("pXylem", sol[rootDomainIdx]); // xylem pressure head [cm]
                rootProblem->userData("axialFlux", sol[rootDomainIdx]);
                rootProblem->userData("radialFlux", sol[rootDomainIdx]);
                rootProblem->userData("age", sol[rootDomainIdx]); // age changes with time
                rootProblem->userData("kr", sol[rootDomainIdx]);  // conductivities change with age
                rootProblem->userData("kx", sol[rootDomainIdx]);
                rootProblem->updateSoilPressure(); // soil pressure head around the segments [cm]
                rootVtkWriter.write(timeLoop->time());
                soilVtkWriter.write(timeLoop->time());
            }
            tOutput += partTimer.elapsed();
            partTimer.reset();
            soilProblem->computeSourceIntegral(sol[soilDomainIdx], *soilGridVariables);
            rootProblem->computeSourceIntegral(sol[rootDomainIdx], *rootGridVariables);
            tBookkeeping += partTimer.elapsed();
            std::cout << "\n";

            writeTiming(++step, timingFile);
            if (timeLoop->isCheckPoint() || timeLoop->finished()) {
                printTiming();
            }

            timeLoop->reportTimeStep();  // report statistics of this time step
            timeLoop->setTimeStepSize(nonLinearSolver.suggestTimeStepSize(timeLoop->timeStepSize())); // set new dt as suggested by the newton solver

        } while (!timeLoop->finished());

        timeLoop->finalize();

    } else { // static

        std::cout << "a static model \n\n" << std::flush;

        assembler->setPreviousSolution(oldSol); // set previous solution for storage evaluations

        nonLinearSolver.solve(sol); // solve the non-linear system

        // write outputs
        rootProblem->userData("pXylem", sol[rootDomainIdx]); // xylem pressure head [cm]
        rootProblem->userData("axialFlux", sol[rootDomainIdx]);
        rootProblem->userData("radialFlux", sol[rootDomainIdx]);
        rootProblem->userData("age", sol[rootDomainIdx]); // prepare fields
        rootProblem->userData("kr", sol[rootDomainIdx]);  // conductivities change with age
        rootProblem->userData("kx", sol[rootDomainIdx]);
        rootProblem->updateSoilPressure(); // soil pressure head around the segments [cm]
        rootVtkWriter.write(1); // write vtk output
        soilVtkWriter.write(1);
        rootProblem->postTimeStep(sol[rootDomainIdx], *rootGridVariables);
        rootProblem->writeTranspirationRate(); // add transpiration data into the text file
        soilProblem->postTimeStep(sol[soilDomainIdx], *soilGridVariables);
        soilProblem->writeBoundaryFluxes();
    }

    ////////////////////////////////////////////////////////////
    // finalize, print dumux message to say goodbye
    ////////////////////////////////////////////////////////////

    // print dumux end message
    if (mpiHelper.rank() == 0) {
        Parameters::print();
    }

    return 0;
} // end main
catch (Dumux::ParameterException &e) {
    std::cerr << std::endl << e << " ---> Abort!" << std::endl;
    return 1;
} catch (Dune::DGFException & e) {
    std::cerr << "DGF exception thrown (" << e <<
        "). Most likely, the DGF file name is wrong "
        "or the DGF file is corrupted, "
        "e.g. missing hash at end of file or wrong number (dimensions) of entries." << " ---> Abort!" << std::endl;
    return 2;
} catch (Dune::Exception &e) {
    std::cerr << "Dune reported error: " << e << " ---> Abort!" << std::endl;
    return 3;
} catch (std::exception &e) {
    std::cerr << "Unknown exception thrown: " << e.what() << " ---> Abort!" << std::endl;
    return 4;
}

