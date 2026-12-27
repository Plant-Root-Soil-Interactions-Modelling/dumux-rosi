// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
#ifndef DUMUX_ROSI_ROOTSYSTEM_TREE_SOLVER_HH
#define DUMUX_ROSI_ROOTSYSTEM_TREE_SOLVER_HH

#include <algorithm>
#include <cstddef>
#include <memory>
#include <vector>

#include <dune/istl/bcrsmatrix.hh>
#include <dune/istl/ilu.hh>

namespace Dumux {

/*!
 * Exact direct solver for the matrix of a root system (cell-centered, one row per segment).
 *
 * Segments are only connected at nodes, and the root system has no loops. If the segments are eliminated from the tips to the
 * collar, the segments still connected to an eliminated one all meet at one node, so they are already connected to each other:
 * no new matrix entries arise, and Dune's incomplete factorization ILU0 is a complete (exact) LU factorization.
 *
 * The order is a reversed breadth-first search, so it does not depend on the numbering of the segments. analyze() checks that
 * no new entries arise; if they would (loops), exact() is false and the solver must not be used.
 */
template<class Matrix, class Vector>
class RootSystemTreeSolver
{
    using LUMatrix = Dune::BCRSMatrix<typename Matrix::block_type>;
public:
    //! factorizes the matrix. Returns false if that is not possible exactly. Throws Dune::MatrixBlockError for a singular pivot
    bool setMatrix(const Matrix& A)
    {
        if (patternChanged_(A))
            analyze_(A);
        if (!exact_)
            return false;

        std::size_t k = 0;
        for (auto row = A.begin(); row != A.end(); ++row)
            for (auto a = row->begin(); a != row->end(); ++a)
                *target_[k++] = *a;
        Dune::ILU::blockILU0Decomposition(*lu_);
        return true;
    }

    //! x = A^-1 b
    void apply(Vector& x, const Vector& b)
    {
        for (std::size_t i = 0; i < position_.size(); ++i)
            b_[position_[i]] = b[i];
        Dune::ILU::blockILUBacksolve(*lu_, x_, b_);
        for (std::size_t i = 0; i < position_.size(); ++i)
            x[i] = x_[position_[i]];
    }

    bool exact() const { return exact_; }
    std::size_t numAnalyses() const { return numAnalyses_; }

private:
    bool patternChanged_(const Matrix& A) const
    {
        if (rowStart_.size() != A.N() + 1 || columns_.size() != A.nonzeroes())
            return true;
        std::size_t k = 0;
        for (auto row = A.begin(); row != A.end(); ++row)
        {
            if (rowStart_[row.index()] != k)
                return true;
            for (auto a = row->begin(); a != row->end(); ++a, ++k)
                if (k >= columns_.size() || columns_[k] != a.index())
                    return true;
        }
        return k != columns_.size();
    }

    void analyze_(const Matrix& A)
    {
        ++numAnalyses_;
        const std::size_t n = A.N();

        rowStart_.assign(1, 0);
        columns_.clear();
        for (auto row = A.begin(); row != A.end(); ++row)
        {
            for (auto a = row->begin(); a != row->end(); ++a)
                columns_.push_back(a.index());
            rowStart_.push_back(columns_.size());
        }

        // breadth-first search, from the first segment of each connected part
        std::vector<std::size_t> order;
        order.reserve(n);
        std::vector<bool> visited(n, false);
        for (std::size_t start = 0; start < n; ++start)
        {
            if (visited[start])
                continue;
            visited[start] = true;
            order.push_back(start);
            for (std::size_t next = order.size() - 1; next < order.size(); ++next)
            {
                const auto i = order[next];
                for (auto k = rowStart_[i]; k < rowStart_[i+1]; ++k)
                    if (!visited[columns_[k]])
                    {
                        visited[columns_[k]] = true;
                        order.push_back(columns_[k]);
                    }
            }
        }
        std::reverse(order.begin(), order.end()); // farthest segments first
        position_.resize(n);
        for (std::size_t p = 0; p < n; ++p)
            position_[order[p]] = p;

        // reordered pattern
        std::vector<std::vector<std::size_t>> rows(n);
        for (std::size_t p = 0; p < n; ++p)
        {
            for (auto k = rowStart_[order[p]]; k < rowStart_[order[p]+1]; ++k)
                rows[p].push_back(position_[columns_[k]]);
            std::sort(rows[p].begin(), rows[p].end());
        }

        exact_ = noFillIn_(rows);
        if (!exact_)
            return;

        lu_ = std::make_unique<LUMatrix>(n, n, columns_.size(), LUMatrix::row_wise);
        for (auto row = lu_->createbegin(); row != lu_->createend(); ++row)
            for (const auto j : rows[row.index()])
                row.insert(j);

        target_.clear();
        target_.reserve(columns_.size());
        for (std::size_t i = 0; i < n; ++i)
            for (auto k = rowStart_[i]; k < rowStart_[i+1]; ++k)
                target_.push_back(&(*lu_)[position_[i]][position_[columns_[k]]]);
        x_.resize(n);
        b_.resize(n);
    }

    //! no new entries arise, if the segments still connected to an eliminated one are connected to the first of them (for each segment)
    static bool noFillIn_(const std::vector<std::vector<std::size_t>>& rows)
    {
        const auto has = [&](std::size_t i, std::size_t j)
        { return std::binary_search(rows[i].begin(), rows[i].end(), j); };

        for (std::size_t p = 0; p < rows.size(); ++p)
        {
            if (!has(p, p))
                return false;
            const auto first = std::upper_bound(rows[p].begin(), rows[p].end(), p);
            for (auto j = first; j != rows[p].end(); ++j)
                if (!has(*j, p) || !has(*first, *j) || !has(*j, *first))
                    return false;
            for (auto j = rows[p].begin(); j != first; ++j) // symmetric pattern
                if (!has(*j, p))
                    return false;
        }
        return true;
    }

    std::vector<std::size_t> rowStart_, columns_; // pattern of the analyzed matrix
    std::vector<std::size_t> position_;           // segment -> position in the elimination order
    std::vector<typename Matrix::block_type*> target_; // entry of A -> entry of lu_
    std::unique_ptr<LUMatrix> lu_;
    Vector x_, b_;
    bool exact_ = false;
    std::size_t numAnalyses_ = 0;
};

} // end namespace Dumux

#endif
