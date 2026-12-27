// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
#ifndef DUMUX_ROSI_THREADED_AMG_HH
#define DUMUX_ROSI_THREADED_AMG_HH

/*!
 * Multithreaded building blocks for Dune's sequential AMG (Dune::Amg::AMG), which itself runs on one core.
 * They are plugged in by Dune's traits, no changes in dune-istl or dumux are needed. Threads as in the assembly (Dumux::parallelFor).
 *
 *  - HybridSSOR: smoother. The rows are split into one contiguous chunk per thread. Within a chunk, it is the same as
 *    Dune::SeqSSOR; values of other chunks are those from before the half sweep ("hybrid Gauss-Seidel").
 *    With one chunk, it is identical to Dune::SeqSSOR. Reproducible for a fixed number of chunks (no race conditions), but
 *    the number of chunks slightly changes the preconditioner, and therefore the number of iterations.
 *  - ThreadedMatrixAdapter: matrix-vector products (defect on every level), identical results as Dune::MatrixAdapter.
 *
 * Small levels are not split, since starting the threads would cost more than it saves.
 */

#include <algorithm>
#include <cstddef>
#include <memory>

#include <dune/istl/operators.hh>
#include <dune/istl/preconditioner.hh>
#include <dune/istl/solvercategory.hh>
#include <dune/istl/paamg/construction.hh>
#include <dune/istl/paamg/smoother.hh>

#include <dumux/parallel/parallel_for.hh>

namespace Dumux {

//! minimal number of rows (blocks) per chunk
inline constexpr std::size_t minRowsPerSmootherChunk = 1000;

template<class M, class X, class Y>
class HybridSSOR : public Dune::Preconditioner<X, Y>
{
public:
    using matrix_type = M;
    using domain_type = X;
    using range_type = Y;
    using field_type = typename X::field_type;

    /*!
     * \param A matrix
     * \param iterations number of symmetric sweeps per application
     * \param relaxation relaxation factor
     * \param chunks maximal number of chunks (threads)
     */
    HybridSSOR(const M& A, int iterations, double relaxation, int chunks)
    : A_(A), iterations_(iterations), relaxation_(relaxation)
    , chunks_(std::clamp<std::size_t>(A.N()/minRowsPerSmootherChunk, 1, std::max(chunks, 1)))
    {
        if (chunks_ > 1)
            old_.resize(A.N());
    }

    void pre(X&, Y&) override {}
    void post(X&) override {}

    void apply(X& v, const Y& d) override
    {
        for (int i = 0; i < iterations_; ++i)
        {
            sweep_</*forward=*/true>(v, d);
            sweep_</*forward=*/false>(v, d);
        }
    }

    Dune::SolverCategory::Category category() const override
    { return Dune::SolverCategory::sequential; }

private:
    std::size_t chunkBegin_(std::size_t k) const
    { return k*A_.N()/chunks_; }

    template<bool forward>
    void sweep_(X& v, const Y& d)
    {
        if (chunks_ == 1)
        {
            sweepChunk_<forward>(v, v, d, 0, A_.N());
            return;
        }

        // the values of other chunks are read from a copy, so that the result does not depend on the timing of the threads
        parallelFor(chunks_, [&](const std::size_t k)
        {
            for (auto i = chunkBegin_(k); i < chunkBegin_(k+1); ++i)
                old_[i] = v[i];
        });
        parallelFor(chunks_, [&](const std::size_t k)
        { sweepChunk_<forward>(v, old_, d, chunkBegin_(k), chunkBegin_(k+1)); });
    }

    template<bool forward>
    void sweepChunk_(X& v, const X& other, const Y& d, const std::size_t begin, const std::size_t end) const
    {
        for (std::size_t n = begin; n < end; ++n)
        {
            const std::size_t i = forward ? n : begin + end - 1 - n;
            auto rhs = d[i];
            const typename M::block_type* diagonal = nullptr;
            const auto& row = A_[i];
            for (auto a = row.begin(); a != row.end(); ++a)
            {
                const std::size_t j = a.index();
                if (j == i)
                    diagonal = &(*a);
                a->mmv((j >= begin && j < end) ? v[j] : other[j], rhs);
            }
            typename X::block_type update;
            diagonal->solve(update, rhs);
            v[i].axpy(relaxation_, update);
        }
    }

    const M& A_;
    int iterations_;
    double relaxation_;
    std::size_t chunks_;
    X old_;
};

//! smoother arguments: as for the Dune smoothers, and the number of chunks
template<class Scalar>
struct HybridSSORArgs : public Dune::Amg::DefaultSmootherArgs<Scalar>
{
    int chunks = 1;
};

//! matrix adapter with multithreaded products for large matrices
template<class M, class X, class Y>
class ThreadedMatrixAdapter : public Dune::MatrixAdapter<M, X, Y>
{
    using ParentType = Dune::MatrixAdapter<M, X, Y>;
public:
    using field_type = typename X::field_type;
    using ParentType::ParentType;

    void apply(const X& x, Y& y) const override
    {
        const M& A = this->getmat();
        if (A.N() < 2*minRowsPerSmootherChunk)
            return ParentType::apply(x, y);
        parallelFor(A.N(), [&](const std::size_t i)
        {
            y[i] = 0.0;
            const auto& row = A[i];
            for (auto a = row.begin(); a != row.end(); ++a)
                a->umv(x[a.index()], y[i]);
        });
    }

    void applyscaleadd(field_type alpha, const X& x, Y& y) const override
    {
        const M& A = this->getmat();
        if (A.N() < 2*minRowsPerSmootherChunk)
            return ParentType::applyscaleadd(alpha, x, y);
        parallelFor(A.N(), [&](const std::size_t i)
        {
            const auto& row = A[i];
            for (auto a = row.begin(); a != row.end(); ++a)
                a->usmv(alpha, x[a.index()], y[i]);
        });
    }
};

} // end namespace Dumux

namespace Dune::Amg {

template<class M, class X, class Y>
struct SmootherTraits<Dumux::HybridSSOR<M, X, Y>>
{
    using Arguments = Dumux::HybridSSORArgs<typename M::field_type>;
};

template<class M, class X, class Y>
struct ConstructionTraits<Dumux::HybridSSOR<M, X, Y>>
{
    using Arguments = DefaultConstructionArgs<Dumux::HybridSSOR<M, X, Y>>;

    static std::shared_ptr<Dumux::HybridSSOR<M, X, Y>> construct(Arguments& args)
    {
        const auto smootherArgs = args.getArgs();
        return std::make_shared<Dumux::HybridSSOR<M, X, Y>>(args.getMatrix(), smootherArgs.iterations,
                                                          smootherArgs.relaxationFactor, smootherArgs.chunks);
    }
};

template<class M, class X, class Y>
struct ConstructionTraits<Dumux::ThreadedMatrixAdapter<M, X, Y>>
{
    using Arguments = const MatrixAdapterArgs<M, X, Y>;

    static std::shared_ptr<Dumux::ThreadedMatrixAdapter<M, X, Y>> construct(Arguments& args)
    { return std::make_shared<Dumux::ThreadedMatrixAdapter<M, X, Y>>(args.matrix_); }
};

} // end namespace Dune::Amg

#endif
