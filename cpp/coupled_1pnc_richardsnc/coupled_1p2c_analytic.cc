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
        if constexpr (Dune::Std::is_detected_v<HasReset, LinearSolver>)
            this->linearSolver().reset();
    }

    void assembleLinearSystem(const Variables& vars) override
    {
        Dune::Timer timer;
        ParentType::assembleLinearSystem(vars);
        assembleTime += timer.elapsed();
    }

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
        return converged;
    }

    void solutionChanged_(Variables& vars, const SolutionVector& uCurrentIter) override
    {
        Dune::Timer timer;
        ParentType::solutionChanged_(vars, uCurrentIter);
        updateTime += timer.elapsed();
    }
};

} // namespace Dumux



/**
 * and so it begins...
 */
int main(int argc, char** argv) try
{
    using namespace Dumux;

    // initialize MPI, finalize is done automatically on exit
    const auto& mpiHelper = Dune::MPIHelper::instance(argc, argv); // of type MPIHelper, or FakeMPIHelper (in mpihelper.hh)
    if (mpiHelper.rank() == 0) { // print dumux start message
        DumuxMessage::print(/*firstCall=*/true);
    } else {
        throw Dumux::ParameterException("Care! Foamgrid does not support parallel computation");
    }

    // parse command line arguments and input fileProperties
    Parameters::init(argc, argv);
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
    std::shared_ptr<CPlantBox::SDF_PlantBox> soilBox; // only for rootbox: confining geometry = soil domain [cm]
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
        rootSystem->setGeometry(soilBox);
        rootSystem->initialize();
		rootSystem->simulate(initialTime, true);//need to have the plant grow befor creating the grid
        double shootZ = getParam<double>("RootSystem.Grid.ShootZ", 0.); // root system initial time
        rootGrid = GrowthModule::RootSystemGridFactory::makeGrid(*rootSystem, shootZ, true); // in dumux/growth/rootsystemgridfactory.hh
        //  todo static soil for hydrotropsim ...
        //    auto soilLookup = SoilLookUpBBoxTree<GrowthModule::Grid> (soilGridView, soilGridGeoemtry->boundingBoxTree(), saturation);
        //    rootSystem->setSoil(&soilLookup);
        growth = new GrowthModule::CPlantBoxAdapter<GlobalPosition>(rootSystem);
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
            line("output (VTK)", tOutput);
            line("bookkeeping (postTimeStep, text files)", tBookkeeping);
            line("rest", rest);
            line("total", total);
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

                        std::cout << "grow "<<dt_growth<<" "<<t <<" "<< growth->simTime() <<"\n"<< std::flush;

                        gridGrowth->grow(dt_growth);
                        checkConfinement(t);
                        rootProblem->spatialParams().updateParameters(*growth);
                        rootGridVariables->updateAfterGridAdaption(sol[rootDomainIdx]); // update the secondary variables

                        couplingManager->updateAfterGridAdaption(soilGridGeometry, rootGridGeometry);
                        couplingManager->init(soilProblem, rootProblem, sol); // recompute coupling maps
                        couplingManager->updateSolution(sol); // update the solution vector for the coupling manager

                        soilProblem->computePointSourceMap(); // recompute the coupling sources
                        rootProblem->computePointSourceMap(); // recompute the coupling sources

                        assembler->updateAfterGridAdaption();
                        oldSol[rootDomainIdx] = sol[rootDomainIdx]; // update old solution to new grid

                        std::cout << "grew \n"<< std::flush;
                    }
                }
            }
            tGrowth += partTimer.elapsed();

            // set previous solution for storage evaluations
            assembler->setPreviousSolution(oldSol);

            partTimer.reset();
            nonLinearSolver.solve(sol, *timeLoop);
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

