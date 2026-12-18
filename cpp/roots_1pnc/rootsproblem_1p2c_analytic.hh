// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
#ifndef ROOTS_PROBLEM_1P2C_ANALYTIC_HH
#define ROOTS_PROBLEM_1P2C_ANALYTIC_HH

/*!
 * Roots1P2CProblem (rootsproblem_1p2c.hh) with the derivatives needed for an analytic Jacobian (DiffMethod::analytic):
 *  - addSourceDerivatives: radial water uptake from the static soil (uncoupled case), or
 *    the root-soil point sources (coupled case, w.r.t. the root's own primary variables)
 *  - exchangeDerivatives: derivatives of one root-soil point source w.r.t. soil and root primary variables,
 *    used by addSourceDerivatives, by the analytic soil problem and by the analytic coupling manager
 *    (cpp/coupled_1pnc_richardsnc/couplingmanager_analytic.hh)
 *  - addRobinFluxDerivatives: root collar (transpiration) boundary condition
 *
 * Residual, sources and boundary conditions are the ones of Roots1P2CProblem; the derivatives must match
 * Roots1P2CProblem::source(...), Roots1P2CProblem::pointSource(...) and Roots1P2CProblem::neumann(...) exactly.
 * Use together with RootsAnalyticLocalResidual (rootslocalresidual_analytic.hh), see properties_1p2c_analytic.hh.
 */

#include <type_traits>
#include <utility>
#include <dune/common/exceptions.hh>
#include <dune/common/fmatrix.hh>
#include "rootsproblem_1p2c.hh"

namespace Dumux {

namespace Detail {
//! true if CM is a real embedded coupling manager (not the dummy of properties_nocoupling.hh)
template<class CM, class = void>
struct IsEmbeddedCouplingManager : std::false_type {};
template<class CM>
struct IsEmbeddedCouplingManager<CM, std::void_t<decltype(std::declval<const CM&>().pointSourceData(std::size_t(0)).bulkElementIdx())>>
: std::true_type {};
} // end namespace Detail

template<class TypeTag>
class Roots1P2CAnalyticProblem : public Roots1P2CProblem<TypeTag>
{
    using ParentType = Roots1P2CProblem<TypeTag>;
    using Scalar = GetPropType<TypeTag, Properties::Scalar>;
    using GridGeometry = GetPropType<TypeTag, Properties::GridGeometry>;
    using FVElementGeometry = typename GridGeometry::LocalView;
    using SubControlVolume = typename GridGeometry::SubControlVolume;
    using SubControlVolumeFace = typename GridGeometry::SubControlVolumeFace;
    using Extrusion = Extrusion_t<GridGeometry>;
    using Element = typename GridGeometry::GridView::template Codim<0>::Entity;
    using GridVariables = GetPropType<TypeTag, Properties::GridVariables>;
    using ElementVolumeVariables = typename GridVariables::GridVolumeVariables::LocalView;
    using ElementFluxVariablesCache = typename GridVariables::GridFluxVariablesCache::LocalView;
    using CouplingManager = GetPropType<TypeTag, Properties::CouplingManager>;
    static constexpr bool isCoupled_ = Detail::IsEmbeddedCouplingManager<CouplingManager>::value;

    enum {
        pressureIdx = 0, // primary variables
        soluteIdx = 1,
        conti0EqIdx = 0, // equations
        transportEqIdx = 1,
        bcDirichlet = 0, // collar boundary types of Roots1P2CProblem
        bcNeumann = 1
    };

    static constexpr bool useMoles = getPropValue<TypeTag, Properties::UseMoles>();
    static_assert(!useMoles, "Roots1P2CAnalyticProblem: only implemented for mass fractions (UseMoles = false)");

public:

    using ParentType::ParentType;

    /*!
     * \brief Derivative of the source term of the residual (residual = storage + flux - source*V*extrusion)
     *
     * uncoupled: water source q = rho*kr*2*pi*a*(pSoil - p)/(pi*a^2) [kg/(m^3 s)], solute source 0,
     * residual derivative -dq/dp*V*extrusion = rho*kr*2*pi*a/(pi*a^2)*V*extrusion
     *
     * coupled: the residual contains -sum(point source value/embeddings) over the point sources of the element
     * (see FVProblem::scvPointSources), the point source values are given by exchangeDerivatives
     */
    template<class MatrixBlock, class VolumeVariables>
    void addSourceDerivatives(MatrixBlock& block,
                              const Element& element,
                              const FVElementGeometry& fvGeometry,
                              const VolumeVariables& volVars,
                              const SubControlVolume& scv) const
    {
        if (this->couplingManager_ != nullptr)
        {
            if constexpr (isCoupled_)
            {
                const auto key = std::make_pair(this->gridGeometry().elementMapper().index(element), scv.indexInElement());
                const auto& pointSourceMap = this->pointSourceMap();
                const auto it = pointSourceMap.find(key);
                if (it == pointSourceMap.end())
                    return;
                for (const auto& ps : it->second)
                {
                    const auto d = exchangeDerivatives(ps);
                    for (int eqIdx = 0; eqIdx < 2; ++eqIdx)
                        for (int pvIdx = 0; pvIdx < 2; ++pvIdx)
                            block[eqIdx][pvIdx] -= d[eqIdx][2 + pvIdx]/ps.embeddings(); // root columns
                }
                return;
            }
            else
                DUNE_THROW(Dune::NotImplemented, "Roots1P2CAnalyticProblem: analytic derivatives of the point sources need an embedded coupling manager");
        }

        const auto eIdx = this->gridGeometry().elementMapper().index(element);
        const Scalar a = this->spatialParams().radius(eIdx); // [m]
        const Scalar kr = this->spatialParams().kr(eIdx); // [m/Pa/s]
        const Scalar dq_dp = -kr*2*a*M_PI/(a*a*M_PI)*this->rho_; // [kg/(m^3 s Pa)]
        block[conti0EqIdx][pressureIdx] -= dq_dp*Extrusion::volume(fvGeometry, scv)*volVars.extrusionFactor();
    }

    /*!
     * \brief Derivatives of one root-soil point source (Roots1P2CProblem::pointSource, positive = into the root) [kg/s]
     *
     * rows: water, solute; columns: soil pressure, soil mass fraction, root pressure, root mass fraction.
     * The soil point source (Richards1P2CProblem::pointSource) is the exact negative.
     * Not divided by the point source embeddings.
     *
     * water   = A*kr*rho*(pS - pR), A = 2*pi*a
     * passive = A*P*rho*(XS - XR) + eps*water*(water > 0 ? XS : XR)
     * active  = A*vMax*c/(km + c), c = max(XS, 0)*rho
     * solute  = sigma*active + (1 - sigma)*passive
     */
    template<class PointSource>
    Dune::FieldMatrix<Scalar, 2, 4> exchangeDerivatives(const PointSource& ps) const
    {
        static_assert(isCoupled_, "Roots1P2CAnalyticProblem::exchangeDerivatives needs an embedded coupling manager");
        const auto& cm = *this->couplingManager_;
        const auto id = ps.id();
        const auto eIdx = cm.pointSourceData(id).lowDimElementIdx();
        const auto soilPriVars = cm.bulkPriVars(id);
        const auto rootPriVars = cm.lowDimPriVars(id);
        const Scalar pS = soilPriVars[pressureIdx], XS = soilPriVars[soluteIdx];
        const Scalar pR = rootPriVars[pressureIdx], XR = rootPriVars[soluteIdx];

        const Scalar kr = this->spatialParams().kr(eIdx); // [m/Pa/s]
        const Scalar a = this->spatialParams().radius(eIdx); // [m]
        const Scalar rho = 1000.; // [kg/m^3], same as in Roots1P2CProblem::pointSource
        const Scalar A = 2*M_PI*a; // [m]
        const Scalar w = ps.quadratureWeight()*ps.integrationElement(); // [m]

        Dune::FieldMatrix<Scalar, 2, 4> d(0.0);
        enum { dpS = 0, dXS = 1, dpR = 2, dXR = 3 };

        // water
        const Scalar water = A*kr*(pS - pR)*rho; // [kg/m/s]
        const Scalar dWater = A*kr*rho; // d water/d pS = - d water/d pR
        d[conti0EqIdx][dpS] = dWater;
        d[conti0EqIdx][dpR] = -dWater;

        // passive solute uptake
        const Scalar sigma = this->sigma_;
        if (sigma != 1.)
        {
            const Scalar diff = A*this->permeability_*rho;
            const Scalar eps = this->advectionFactor_;
            const bool fromSoil = water > 0; // upwind: the side the water comes from
            const Scalar C = fromSoil ? XS : XR;
            d[transportEqIdx][dpS] += (1. - sigma)*eps*dWater*C;
            d[transportEqIdx][dpR] += -(1. - sigma)*eps*dWater*C;
            d[transportEqIdx][dXS] += (1. - sigma)*(diff + (fromSoil ? eps*water : 0.));
            d[transportEqIdx][dXR] += (1. - sigma)*(-diff + (fromSoil ? 0. : eps*water));
        }

        // active solute uptake (Michaelis Menten)
        if (sigma != 0. && XS > 0.)
        {
            const Scalar c = XS*rho;
            const Scalar km = this->km_;
            d[transportEqIdx][dXS] += sigma*A*this->vMax_*km/((km + c)*(km + c))*rho;
        }

        d *= w;
        return d;
    }

    /*!
     * \brief Derivatives of the Neumann fluxes (see Roots1P2CProblem::neumann)
     *
     * residual contribution = neumann*area*extrusionFactorAtPos, neumann = actTrans/extrusionFactorAtPos
     *  => residual contribution = actTrans*area (water), solute*area
     * root collar:
     *   collar Dirichlet (P given): actTrans = rho*kx*(p - pCollar)/dist, solute = max(actTrans, 0)*X
     *   collar transpiration:       actTrans = min(potentialTrans, rho*kx*(p - pCrit)/dist), solute = actTrans*X
     * root tips: zero flux
     */
    template<class PartialDerivativeMatrices>
    void addRobinFluxDerivatives(PartialDerivativeMatrices& derivativeMatrices,
                                 const Element& element,
                                 const FVElementGeometry& fvGeometry,
                                 const ElementVolumeVariables& curElemVolVars,
                                 const ElementFluxVariablesCache& elemFluxVarsCache,
                                 const SubControlVolumeFace& scvf) const
    {
        const auto globalPos = scvf.center();
        if (!this->onUpperBoundary_(globalPos)) // root tip: no flux
            return;

        const auto insideScvIdx = scvf.insideScvIdx();
        const auto& volVars = curElemVolVars[insideScvIdx];
        const auto eIdx = this->gridGeometry().elementMapper().index(element);
        const Scalar p = volVars.pressure();
        const Scalar kx = this->spatialParams().kx(eIdx);
        const Scalar dist = (globalPos - fvGeometry.scv(insideScvIdx).center()).two_norm();
        const Scalar X = volVars.massFraction(0, soluteIdx);
        const Scalar rho = volVars.density(0); // constant
        const Scalar dTrans_dp = rho*kx/dist; // d(rho*kx*(p - pRef)/dist)/dp

        Scalar dAct_dp = 0.0, dSolute_dp = 0.0, dSolute_dX = 0.0;
        if (this->bcType_ == bcDirichlet)
        {
            const Scalar actTrans = rho*kx*(p - (this->collar_.f(this->time_) + this->pRef_))/dist;
            dAct_dp = dTrans_dp;
            if (!(actTrans < 0.0)) // std::max(actTrans, 0.) = actTrans
            {
                dSolute_dp = dAct_dp*X;
                dSolute_dX = actTrans;
            }
        }
        else
        {
            const Scalar criticalTranspiration = rho*kx*(p - this->critPCollarDirichlet_)/dist;
            const Scalar potentialTrans = this->collar_.f(this->time_);
            Scalar actTrans = potentialTrans;
            if (criticalTranspiration < potentialTrans) // std::min(potentialTrans, criticalTranspiration) = criticalTranspiration
            {
                actTrans = criticalTranspiration;
                dAct_dp = dTrans_dp;
            }
            dSolute_dp = dAct_dp*X;
            dSolute_dX = actTrans;
        }

        const Scalar area = Extrusion::area(fvGeometry, scvf); // the extrusion factor at the face cancels, see neumann()
        auto& dI_dI = derivativeMatrices[insideScvIdx];
        dI_dI[conti0EqIdx][pressureIdx] += dAct_dp*area;
        dI_dI[transportEqIdx][pressureIdx] += dSolute_dp*area;
        dI_dI[transportEqIdx][soluteIdx] += dSolute_dX*area;
    }
};

} //end namespace Dumux

#endif
