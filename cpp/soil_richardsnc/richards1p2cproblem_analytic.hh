// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
#ifndef RICHARDS1P2C_PROBLEM_ANALYTIC_HH
#define RICHARDS1P2C_PROBLEM_ANALYTIC_HH

/*!
 * Richards1P2CProblem (richards1p2cproblem.hh) with the derivatives of the root-soil point sources,
 * for the coupled root-soil model with analytic Jacobian (cpp/coupled_1pnc_richardsnc/coupled_1p2c_analytic.cc).
 *
 * The soil point source (Richards1P2CProblem::pointSource) is the exact negative of the root point source
 * (Roots1P2CProblem::pointSource), its derivatives are taken from the analytic root problem
 * (Roots1P2CAnalyticProblem::exchangeDerivatives, cpp/roots_1pnc/rootsproblem_1p2c_analytic.hh).
 *
 * Use together with Richards1P2CAnalyticLocalResidual, which forwards addSourceDerivatives to the problem
 * (CompositionalLocalResidual::addSourceDerivatives does nothing).
 */

#include <utility>
#include <dune/common/indices.hh>
#include <dumux/flux/referencesystemformulation.hh> // needed by compositional/localresidual.hh
#include <dumux/porousmediumflow/compositional/localresidual.hh>
#include "richards1p2cproblem.hh"

namespace Dumux {

/*!
 * CompositionalLocalResidual with source derivatives forwarded to the problem
 */
template<class TypeTag>
class Richards1P2CAnalyticLocalResidual : public CompositionalLocalResidual<TypeTag>
{
    using ParentType = CompositionalLocalResidual<TypeTag>;
    using Problem = GetPropType<TypeTag, Properties::Problem>;
    using GridGeometry = GetPropType<TypeTag, Properties::GridGeometry>;
    using FVElementGeometry = typename GridGeometry::LocalView;
    using SubControlVolume = typename GridGeometry::SubControlVolume;
    using Element = typename GridGeometry::GridView::template Codim<0>::Entity;
    using VolumeVariables = GetPropType<TypeTag, Properties::VolumeVariables>;

public:
    using ParentType::ParentType;

    template<class PartialDerivativeMatrix>
    void addSourceDerivatives(PartialDerivativeMatrix& partialDerivatives,
                              const Problem& problem,
                              const Element& element,
                              const FVElementGeometry& fvGeometry,
                              const VolumeVariables& curVolVars,
                              const SubControlVolume& scv) const
    {
        problem.addSourceDerivatives(partialDerivatives, element, fvGeometry, curVolVars, scv);
    }
};

template<class TypeTag>
class Richards1P2CAnalyticProblem : public Richards1P2CProblem<TypeTag>
{
    using ParentType = Richards1P2CProblem<TypeTag>;
    using GridGeometry = GetPropType<TypeTag, Properties::GridGeometry>;
    using FVElementGeometry = typename GridGeometry::LocalView;
    using SubControlVolume = typename GridGeometry::SubControlVolume;
    using Element = typename GridGeometry::GridView::template Codim<0>::Entity;
    using CouplingManager = GetPropType<TypeTag, Properties::CouplingManager>;

    static_assert(!getPropValue<TypeTag, Properties::UseMoles>(), "Richards1P2CAnalyticProblem: only implemented for mass fractions (UseMoles = false)");
    static_assert(GridGeometry::discMethod == DiscretizationMethods::cctpfa, "Richards1P2CAnalyticProblem: only implemented for cctpfa");

public:
    using ParentType::ParentType;

    //! Set the coupling manager (hides Richards1P2CProblem::setCouplingManager, keeps a copy of the pointer)
    void setCouplingManager(CouplingManager* cm)
    {
        ParentType::setCouplingManager(cm);
        couplingManager_ = cm;
    }

    /*!
     * \brief Derivative of the source term of the residual (residual = storage + flux - source*V*extrusion)
     *
     * The residual contains -sum(point source value/embeddings) over the point sources of the element
     * (see FVProblem::scvPointSources), soil point source = - root point source.
     * The element sources (setSource) do not depend on the solution.
     */
    template<class MatrixBlock, class VolumeVariables>
    void addSourceDerivatives(MatrixBlock& block,
                              const Element& element,
                              const FVElementGeometry& fvGeometry,
                              const VolumeVariables& volVars,
                              const SubControlVolume& scv) const
    {
        if (couplingManager_ == nullptr)
            return;

        const auto key = std::make_pair(this->gridGeometry().elementMapper().index(element), scv.indexInElement());
        const auto& pointSourceMap = this->pointSourceMap();
        const auto it = pointSourceMap.find(key);
        if (it == pointSourceMap.end())
            return;

        const auto& rootProblem = couplingManager_->problem(Dune::index_constant<1>{});
        for (const auto& ps : it->second)
        {
            const auto d = rootProblem.exchangeDerivatives(ps);
            for (int eqIdx = 0; eqIdx < 2; ++eqIdx)
                for (int pvIdx = 0; pvIdx < 2; ++pvIdx)
                    block[eqIdx][pvIdx] += d[eqIdx][pvIdx]/ps.embeddings(); // soil columns
        }
    }

private:
    CouplingManager* couplingManager_ = nullptr;
};

} // end namespace Dumux

#endif
