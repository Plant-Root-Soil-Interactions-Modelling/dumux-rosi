// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
#ifndef DUMUX_ROSI_BLOCKDIAG_AMG_UMFPACK_SOLVER_HH
#define DUMUX_ROSI_BLOCKDIAG_AMG_UMFPACK_SOLVER_HH

/*!
 * BiCGSTAB for a 2x2 multidomain system (soil | roots) with a block-diagonal preconditioner:
 *  - soil block (0,0): algebraic multigrid (Dune AMG, same settings as Dumux::BlockDiagAMGBiCGSTABSolver),
 *    whose hierarchy is reused within a time step instead of being rebuilt at every linear solve
 *  - root block (1,1): exact solve with UMFPack (the root system is small, a few thousand unknowns at most)
 *
 * Reuse of the AMG hierarchy (parameter LinearSolver.AMGReuse):
 *  0: rebuild at every linear solve (as Dumux::BlockDiagAMGBiCGSTABSolver)
 *  1: rebuild at the first solve of a time step; later solves only recompute the coarse-level matrices
 *     with the same aggregates (Dune::Amg::AMG::recalculateHierarchy), skipping the aggregation (default)
 *  2: rebuild at the first solve of a time step; later solves reuse the hierarchy as it is
 * In modes 1 and 2 the finest-level smoother always uses the current Jacobian: it refers to the matrix the assembler
 * updates in place. The hierarchy is also rebuilt when the matrix changes size or storage (e.g. after root growth).
 * Call reset() at the start of each time step (done in newtonBegin of the Newton solver).
 *
 * AMG smoothing (SSOR, on every level), defaults as in Dumux::BlockDiagAMGBiCGSTABSolver:
 *  LinearSolver.AMGPreSmoothSteps (2), LinearSolver.AMGPostSmoothSteps (2), LinearSolver.AMGSmootherRelaxation (1.0)
 * Fewer sweeps make each AMG cycle cheaper but may need more BiCGSTAB iterations.
 * AMG coarsening, defaults as in Dumux::BlockDiagAMGBiCGSTABSolver:
 *  LinearSolver.AMGCoarsenTarget (2000), LinearSolver.AMGProlongationDamping (1.6),
 *  LinearSolver.AMGAggregateDiameter (2), LinearSolver.AMGAlpha (1/3, threshold for strong connections)
 *
 * Krylov method: LinearSolver.Krylov = BiCGSTAB (default, 2 preconditioner applications per iteration)
 * or GMRes (restarted, 1 application per iteration; restart length LinearSolver.GMResRestart, default 10)
 *
 * Requires UMFPack (libsuitesparse-dev).
 */

#include <memory>
#include <string>
#include <typeinfo>
#include <typeindex>
#include <optional>

#include <dune/common/exceptions.hh>
#include <dune/common/indices.hh>
#include <dune/istl/preconditioner.hh>
#include <dune/istl/operators.hh>
#include <dune/istl/solvers.hh>
#include <dune/istl/paamg/amg.hh>
#include <dune/istl/umfpack.hh>

#include <dumux/common/parameters.hh>
#include <dumux/linear/solver.hh>
#include <dumux/linear/parallelmatrixadapter.hh>

namespace Dumux {

#if HAVE_UMFPACK

class BlockDiagAMGUMFPackBiCGSTABSolver : public LinearSolver
{
    //! AMG smoothing settings (defaults as in Dumux::BlockDiagAMGBiCGSTABSolver)
    struct AMGSettings
    {
        std::size_t preSmoothSteps = 2;   //!< SSOR sweeps before the coarse-grid correction, on every level
        std::size_t postSmoothSteps = 2;  //!< SSOR sweeps after the coarse-grid correction, on every level
        double smootherRelaxation = 1.0;  //!< relaxation factor of the SSOR smoother
        int coarsenTarget = 2000;         //!< coarsening stops at this number of unknowns (blocks)
        double prolongationDamping = 1.6; //!< damping factor of the prolongation
        std::size_t aggregateDiameter = 2;//!< aggregate diameter (in cells) for setDefaultValuesIsotropic(3, diameter)
        double alpha = 1.0/3.0;           //!< threshold for strong connections in the aggregation
    };

    //! everything that is kept between linear solves, for one matrix and vector type
    template<class Matrix, class Vector>
    struct State
    {
        static constexpr auto _0 = Dune::index_constant<0>{};
        static constexpr auto _1 = Dune::index_constant<1>{};
        using SoilMatrix = std::decay_t<decltype(std::declval<Matrix>()[_0][_0])>;
        using RootMatrix = std::decay_t<decltype(std::declval<Matrix>()[_1][_1])>;
        using SoilVector = std::decay_t<decltype(std::declval<Vector>()[_0])>;
        using RootVector = std::decay_t<decltype(std::declval<Vector>()[_1])>;

        using SoilOperator = Dune::MatrixAdapter<SoilMatrix, SoilVector, SoilVector>;
        using Smoother = Dune::SeqSSOR<SoilMatrix, SoilVector, SoilVector>;
        using SmootherArgs = typename Dune::Amg::SmootherTraits<Smoother>::Arguments;
        using Criterion = Dune::Amg::CoarsenCriterion<Dune::Amg::SymmetricCriterion<SoilMatrix, Dune::Amg::FirstDiagonal>>;
        using SoilAMG = Dune::Amg::AMG<SoilOperator, SoilVector, Smoother>;

        std::unique_ptr<SoilOperator> soilOperator; // the AMG refers to it, so it is kept alive
        std::unique_ptr<SoilAMG> soilAMG;
        std::unique_ptr<Dune::UMFPack<RootMatrix>> rootSolver;
        const SoilMatrix* soilMatrixAddress = nullptr;
        std::size_t soilRows = 0, soilNonZeros = 0;

        void buildSoilAMG(const SoilMatrix& A, const AMGSettings& settings, int verbosity)
        {
            // same parameters as Dumux::BlockDiagAMGBiCGSTABSolver, except the smoothing ones, which are configurable
            Dune::Amg::Parameters params(15, settings.coarsenTarget, 1.2, settings.prolongationDamping, Dune::Amg::atOnceAccu);
            params.setDefaultValuesIsotropic(3, settings.aggregateDiameter);
            params.setAlpha(settings.alpha);
            params.setDebugLevel(verbosity);
            params.setNoPreSmoothSteps(settings.preSmoothSteps);
            params.setNoPostSmoothSteps(settings.postSmoothSteps);
            Criterion criterion(params);
            SmootherArgs smootherArgs;
            smootherArgs.iterations = 1;
            smootherArgs.relaxationFactor = settings.smootherRelaxation;

            soilAMG.reset(); // the AMG refers to the operator: destroy it first
            soilOperator = std::make_unique<SoilOperator>(A);
            soilAMG = std::make_unique<SoilAMG>(*soilOperator, criterion, smootherArgs);
            soilMatrixAddress = &A;
            soilRows = A.N();
            soilNonZeros = A.nonzeroes();
        }

        bool soilMatrixChanged(const SoilMatrix& A) const
        { return !soilAMG || &A != soilMatrixAddress || A.N() != soilRows || A.nonzeroes() != soilNonZeros; }
    };

    //! block-diagonal preconditioner: AMG on the soil block, UMFPack on the root block
    template<class Matrix, class Vector>
    class Preconditioner : public Dune::Preconditioner<Vector, Vector>
    {
        using S = State<Matrix, Vector>;
    public:
        explicit Preconditioner(S& state) : state_(state) {}

        void pre(Vector& v, Vector& d) final
        { state_.soilAMG->pre(v[S::_0], d[S::_0]); }

        void apply(Vector& v, const Vector& d) final
        {
            state_.soilAMG->apply(v[S::_0], d[S::_0]);
            auto rootRhs = d[S::_1]; // UMFPack takes a non-const right-hand side
            Dune::InverseOperatorResult result;
            state_.rootSolver->apply(v[S::_1], rootRhs, result);
        }

        void post(Vector& v) final
        { state_.soilAMG->post(v[S::_0]); }

        Dune::SolverCategory::Category category() const final
        { return Dune::SolverCategory::sequential; }

    private:
        S& state_;
    };

public:
    explicit BlockDiagAMGUMFPackBiCGSTABSolver(const std::string& paramGroup = "")
    : LinearSolver(paramGroup)
    {
        reuse_ = getParamFromGroup<int>(paramGroup, "LinearSolver.AMGReuse", 1);
        if (reuse_ < 0 || reuse_ > 2)
            DUNE_THROW(Dune::InvalidStateException, "LinearSolver.AMGReuse must be 0, 1 or 2, got " << reuse_);

        const int pre = getParamFromGroup<int>(paramGroup, "LinearSolver.AMGPreSmoothSteps", 2);
        const int post = getParamFromGroup<int>(paramGroup, "LinearSolver.AMGPostSmoothSteps", 2);
        if (pre < 0 || post < 0 || pre + post == 0)
            DUNE_THROW(Dune::InvalidStateException, "LinearSolver.AMGPreSmoothSteps and AMGPostSmoothSteps must be >= 0, "
                                                    "and at least one of them > 0, got " << pre << " and " << post);
        settings_.preSmoothSteps = pre;
        settings_.postSmoothSteps = post;
        settings_.smootherRelaxation = getParamFromGroup<double>(paramGroup, "LinearSolver.AMGSmootherRelaxation", 1.0);
        settings_.coarsenTarget = getParamFromGroup<int>(paramGroup, "LinearSolver.AMGCoarsenTarget", 2000);
        settings_.prolongationDamping = getParamFromGroup<double>(paramGroup, "LinearSolver.AMGProlongationDamping", 1.6);
        settings_.aggregateDiameter = getParamFromGroup<int>(paramGroup, "LinearSolver.AMGAggregateDiameter", 2);
        settings_.alpha = getParamFromGroup<double>(paramGroup, "LinearSolver.AMGAlpha", 1.0/3.0);

        const auto krylov = getParamFromGroup<std::string>(paramGroup, "LinearSolver.Krylov", "BiCGSTAB");
        if (krylov == "BiCGSTAB")
            useGMRes_ = false;
        else if (krylov == "GMRes")
            useGMRes_ = true;
        else
            DUNE_THROW(Dune::InvalidStateException, "LinearSolver.Krylov must be BiCGSTAB or GMRes, got " << krylov);
        gmresRestart_ = getParamFromGroup<int>(paramGroup, "LinearSolver.GMResRestart", 10);
    }

    //! the next solve rebuilds the AMG hierarchy (call at the start of each time step)
    void reset()
    { newTimeStep_ = true; }

    template<class Matrix, class Vector>
    bool solve(const Matrix& M, Vector& x, const Vector& b)
    {
        static_assert(Matrix::N() == 2, "BlockDiagAMGUMFPackBiCGSTABSolver expects a 2x2 multi-type block matrix (soil, roots)");
        using S = State<Matrix, Vector>;
        if (!state_ || stateType_ != std::type_index(typeid(S)))
        {
            state_ = std::make_shared<S>();
            stateType_ = std::type_index(typeid(S));
        }
        auto& state = *std::static_pointer_cast<S>(state_);

        // soil block: AMG, rebuilt or updated depending on AMGReuse
        const auto& soilMatrix = M[S::_0][S::_0];
        if (reuse_ == 0 || newTimeStep_ || state.soilMatrixChanged(soilMatrix))
        {
            state.buildSoilAMG(soilMatrix, settings_, this->verbosity() > 1 ? this->verbosity() : 0);
            ++numBuilds_;
            if (this->verbosity() > 0)
                std::cout << "AMG hierarchy of the soil block built (" << numBuilds_ << " builds in " << numSolves_ + 1 << " linear solves)" << std::endl;
        }
        else if (reuse_ == 1)
            state.soilAMG->recalculateHierarchy();
        newTimeStep_ = false;

        // root block: factorize the current matrix (cheap for a root system)
        const auto& rootMatrix = M[S::_1][S::_1];
        if (!state.rootSolver)
            state.rootSolver = std::make_unique<Dune::UMFPack<typename S::RootMatrix>>(rootMatrix, 0);
        else
            state.rootSolver->setMatrix(rootMatrix);

        Preconditioner<Matrix, Vector> preconditioner(state);
        ParallelMultiTypeMatrixAdapter<Matrix, Vector, Vector> op(M);
        auto bTmp(b);
        if (useGMRes_)
        {
            Dune::RestartedGMResSolver<Vector> solver(op, preconditioner, this->residReduction(), gmresRestart_, this->maxIter(), this->verbosity());
            solver.apply(x, bTmp, result_);
        }
        else
        {
            Dune::BiCGSTABSolver<Vector> solver(op, preconditioner, this->residReduction(), this->maxIter(), this->verbosity());
            solver.apply(x, bTmp, result_);
        }
        ++numSolves_;
        return result_.converged;
    }

    const Dune::InverseOperatorResult& result() const
    { return result_; }

    //! number of AMG hierarchy builds and of linear solves so far
    std::size_t numBuilds() const { return numBuilds_; }
    std::size_t numSolves() const { return numSolves_; }

    std::string name() const
    { return "block-diagonal AMG (soil, reused hierarchy) / UMFPack (roots) preconditioned BiCGSTAB solver"; }

private:
    int reuse_ = 1;
    AMGSettings settings_;
    bool useGMRes_ = false;
    int gmresRestart_ = 10;
    bool newTimeStep_ = true;
    std::shared_ptr<void> state_;
    std::type_index stateType_ = std::type_index(typeid(void));
    std::size_t numBuilds_ = 0, numSolves_ = 0;
    Dune::InverseOperatorResult result_;
};

#endif // HAVE_UMFPACK

} // end namespace Dumux

#endif
