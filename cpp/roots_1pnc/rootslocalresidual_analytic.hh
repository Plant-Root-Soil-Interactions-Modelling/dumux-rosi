// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
#ifndef DUMUX_ROOTS_ANALYTIC_LOCAL_RESIDUAL_HH
#define DUMUX_ROOTS_ANALYTIC_LOCAL_RESIDUAL_HH

/*!
 * \file
 * \brief Local residual with analytic derivatives for the root system 1p2c model (1pnc, two components)
 *
 * The residual itself is the one of the CompositionalLocalResidual (dumux-rosi/dumux/porousmediumflow/compositional),
 * only the derivatives for DiffMethod::analytic are added. Assumptions (checked where possible):
 *  - cell-centered TPFA on a network grid (FoamGrid<1,3>), branching points are treated as in
 *    CCTpfaDarcysLaw (network), the CCTpfa upwind scheme and CCTpfa Fick's law
 *  - one phase, two components (water and solute), mass fractions (UseMoles = false)
 *  - no total mass balance (ReplaceCompEqIdx = numComponents): equation 0 is the water component balance,
 *    equation 1 the solute balance
 *  - constant density and viscosity (H2OABA: 1000 kg/m3, 1e-3 Pa s), saturation 1, constant porosity,
 *    effective diffusion coefficient independent of the solution
 *  - source and boundary (Neumann) derivatives are added by the problem (addSourceDerivatives, addRobinFluxDerivatives)
 */

#include <cmath>
#include <dune/common/exceptions.hh>
#include <dumux/common/properties.hh>
#include <dumux/common/parameters.hh>
#include <dumux/porousmediumflow/compositional/localresidual.hh>

namespace Dumux {

template<class TypeTag>
class RootsAnalyticLocalResidual : public CompositionalLocalResidual<TypeTag>
{
    using ParentType = CompositionalLocalResidual<TypeTag>;
    using Scalar = GetPropType<TypeTag, Properties::Scalar>;
    using Problem = GetPropType<TypeTag, Properties::Problem>;
    using GridGeometry = GetPropType<TypeTag, Properties::GridGeometry>;
    using FVElementGeometry = typename GridGeometry::LocalView;
    using SubControlVolume = typename FVElementGeometry::SubControlVolume;
    using SubControlVolumeFace = typename FVElementGeometry::SubControlVolumeFace;
    using Extrusion = Extrusion_t<GridGeometry>;
    using GridView = typename GridGeometry::GridView;
    using Element = typename GridView::template Codim<0>::Entity;
    using ElementVolumeVariables = typename GetPropType<TypeTag, Properties::GridVolumeVariables>::LocalView;
    using VolumeVariables = GetPropType<TypeTag, Properties::VolumeVariables>;
    using ElementFluxVariablesCache = typename GetPropType<TypeTag, Properties::GridFluxVariablesCache>::LocalView;
    using AdvectionType = GetPropType<TypeTag, Properties::AdvectionType>;
    using ModelTraits = GetPropType<TypeTag, Properties::ModelTraits>;
    using Indices = typename ModelTraits::Indices;

    static constexpr int dim = GridView::dimension;
    static constexpr int dimWorld = GridView::dimensionworld;

    static_assert(GridGeometry::discMethod == DiscretizationMethods::cctpfa,
                  "RootsAnalyticLocalResidual: only implemented for cell-centered TPFA");
    static_assert(ModelTraits::numFluidPhases() == 1 && ModelTraits::numFluidComponents() == 2,
                  "RootsAnalyticLocalResidual: only implemented for one phase and two components");
    static_assert(ModelTraits::replaceCompEqIdx() >= ModelTraits::numFluidComponents(),
                  "RootsAnalyticLocalResidual: only implemented for component balances (no total mass balance)");
    static_assert(!ModelTraits::useMoles(),
                  "RootsAnalyticLocalResidual: only implemented for mass fractions (UseMoles = false)");
    static_assert(!ModelTraits::enableEnergyBalance(),
                  "RootsAnalyticLocalResidual: only implemented for isothermal models");

    enum {
        pressureIdx = Indices::pressureIdx, // primary variable: pressure [Pa]
        soluteIdx = 1, // primary variable: solute mass fraction [1]
        waterEqIdx = Indices::conti0EqIdx, // water component balance
        soluteEqIdx = Indices::conti0EqIdx + 1, // solute balance
        soluteCompIdx = 1
    };

    //! solute mass fraction
    static Scalar X_(const VolumeVariables& volVars)
    { return volVars.massFraction(0, soluteCompIdx); }

public:
    using ParentType::ParentType;

    /*!
     * \brief Storage derivatives
     *
     * storage of component c: (phi*Sw + b_c) * rho * X_c, with X_water = 1 - X, Sw = 1, phi, rho constant,
     * b_c buffer power of the problem (0 for the roots), b_water assumed independent of the solution
     */
    template<class PartialDerivativeMatrix>
    void addStorageDerivatives(PartialDerivativeMatrix& partialDerivatives,
                               const Problem& problem,
                               const Element& element,
                               const FVElementGeometry& fvGeometry,
                               const VolumeVariables& curVolVars,
                               const SubControlVolume& scv) const
    {
        const Scalar volume_dt = Extrusion::volume(fvGeometry, scv)*curVolVars.extrusionFactor()/this->timeLoop().timeStepSize();
        const Scalar rho = curVolVars.density(0);
        const Scalar phiS = curVolVars.porosity()*curVolVars.saturation(0);
        const Scalar bWater = problem.bufferPower(scv, curVolVars, 0);
        const Scalar bSolute = problem.bufferPower(scv, curVolVars, soluteCompIdx);
        Scalar dbSolute_dX = 0.0;
        if constexpr (Detail::HasBufferPowerDerivative<Problem, SubControlVolume, VolumeVariables>::value)
            dbSolute_dX = problem.bufferPowerDerivative(scv, curVolVars, soluteCompIdx);

        partialDerivatives[waterEqIdx][soluteIdx] += -(phiS + bWater)*rho*volume_dt; // d((phi + b)*rho*(1 - X))/dX
        partialDerivatives[soluteEqIdx][soluteIdx] += ((phiS + bSolute) + X_(curVolVars)*dbSolute_dX)*rho*volume_dt;
    }

    /*!
     * \brief Source derivatives, implemented by the problem (derivative of the residual, i.e. -dq/du*V*extrusion)
     */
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

    /*!
     * \brief Flux derivatives for interior faces (CC-TPFA, including branching points of network grids)
     *
     * advection of component c: F_c = q * U_c, q = Darcy flux without mobility, U_c upwinded rho*X_c/mu
     * diffusion (Fick, mass averaged): J = rho * tD * (X_inside - X_outside), solute += J, water -= J
     */
    template<class PartialDerivativeMatrices>
    void addFluxDerivatives(PartialDerivativeMatrices& derivativeMatrices,
                            const Problem& problem,
                            const Element& element,
                            const FVElementGeometry& fvGeometry,
                            const ElementVolumeVariables& curElemVolVars,
                            const ElementFluxVariablesCache& elemFluxVarsCache,
                            const SubControlVolumeFace& scvf) const
    {
        if (dim < dimWorld && scvf.numOutsideScvs() > 1)
            addBranchingFluxDerivatives_(derivativeMatrices, problem, element, fvGeometry, curElemVolVars, elemFluxVarsCache, scvf);
        else
            addTwoPointFluxDerivatives_(derivativeMatrices, problem, element, fvGeometry, curElemVolVars, elemFluxVarsCache, scvf);
    }

    //! Dirichlet boundaries are not used by the root problems (all boundaries are Neumann)
    template<class PartialDerivativeMatrices>
    void addCCDirichletFluxDerivatives(PartialDerivativeMatrices& derivativeMatrices,
                                       const Problem& problem,
                                       const Element& element,
                                       const FVElementGeometry& fvGeometry,
                                       const ElementVolumeVariables& curElemVolVars,
                                       const ElementFluxVariablesCache& elemFluxVarsCache,
                                       const SubControlVolumeFace& scvf) const
    {
        DUNE_THROW(Dune::NotImplemented, "RootsAnalyticLocalResidual: Dirichlet boundary derivatives, use Neumann boundaries");
    }

    // addRobinFluxDerivatives: inherited, forwards to problem.addRobinFluxDerivatives(...)

private:

    //! interior face with exactly one neighbour
    template<class PartialDerivativeMatrices>
    void addTwoPointFluxDerivatives_(PartialDerivativeMatrices& derivativeMatrices,
                                     const Problem& problem,
                                     const Element& element,
                                     const FVElementGeometry& fvGeometry,
                                     const ElementVolumeVariables& curElemVolVars,
                                     const ElementFluxVariablesCache& elemFluxVarsCache,
                                     const SubControlVolumeFace& scvf) const
    {
        static const Scalar upwindWeight = getParamFromGroup<Scalar>(problem.paramGroup(), "Flux.UpwindWeight");

        const auto insideScvIdx = scvf.insideScvIdx();
        const auto outsideScvIdx = scvf.outsideScvIdx();
        const auto& insideVolVars = curElemVolVars[insideScvIdx];
        const auto& outsideVolVars = curElemVolVars[outsideScvIdx];
        auto& dI_dI = derivativeMatrices[insideScvIdx];
        auto& dI_dJ = derivativeMatrices[outsideScvIdx];

        const Scalar rho = insideVolVars.density(0); // constant
        const Scalar rho_mu = rho/insideVolVars.viscosity(0); // constant

        // advection: q = tij*(pI - pJ) + (constant gravity terms)
        const Scalar tij = elemFluxVarsCache[scvf].advectionTij();
        const Scalar q = AdvectionType::flux(problem, element, fvGeometry, curElemVolVars, scvf, 0, elemFluxVarsCache);
        const Scalar wI = std::signbit(q) ? (1.0 - upwindWeight) : upwindWeight;
        const Scalar wJ = 1.0 - wI;
        const Scalar XI = X_(insideVolVars);
        const Scalar XJ = X_(outsideVolVars);
        const Scalar UWater = rho_mu*(wI*(1.0 - XI) + wJ*(1.0 - XJ));
        const Scalar USolute = rho_mu*(wI*XI + wJ*XJ);

        dI_dI[waterEqIdx][pressureIdx] += tij*UWater;
        dI_dJ[waterEqIdx][pressureIdx] -= tij*UWater;
        dI_dI[soluteEqIdx][pressureIdx] += tij*USolute;
        dI_dJ[soluteEqIdx][pressureIdx] -= tij*USolute;

        dI_dI[waterEqIdx][soluteIdx] -= q*wI*rho_mu;
        dI_dJ[waterEqIdx][soluteIdx] -= q*wJ*rho_mu;
        dI_dI[soluteEqIdx][soluteIdx] += q*wI*rho_mu;
        dI_dJ[soluteEqIdx][soluteIdx] += q*wJ*rho_mu;

        // diffusion: J = rhoFace*tD*(XI - XJ)
        const Scalar tD = elemFluxVarsCache[scvf].diffusionTij(0, soluteCompIdx);
        const Scalar rhoFace = 0.5*(insideVolVars.density(0) + outsideVolVars.density(0));
        dI_dI[soluteEqIdx][soluteIdx] += rhoFace*tD;
        dI_dJ[soluteEqIdx][soluteIdx] -= rhoFace*tD;
        dI_dI[waterEqIdx][soluteIdx] -= rhoFace*tD;
        dI_dJ[waterEqIdx][soluteIdx] += rhoFace*tD;
    }

    /*!
     * \brief interior face at a branching point (network grid), n = numOutsideScvs() > 1 neighbours
     *
     * participants m = 0 (inside), 1..n (outside, flipped faces), transmissibilities t_m, S = sum t_m
     * Darcy: q_m = t_m*(p_m - pBranch) + const, pBranch = (sum t_m p_m + const)/S  =>  dq_m/dp_j = t_m*(delta_mj - t_j/S)
     * upwind (fully upwind at branching points, see UpwindSchemeImpl<CCTpfa>):
     *   q_0 >= 0: F_c = q_0*u_c(0)
     *   q_0 < 0:  F_c = q_0*N_c/D, N_c = sum_{m>0, q_m>=0} u_c(m)*q_m, D = -(q_0 + sum_{m>0, q_m<0} q_m)  (F_c = 0 if D = 0)
     *             (the derivative needs special treatment if all q_m are zero up to rounding errors, see below)
     * Fick: J = rhoBranch*d_0*(X_0 - XBranch), XBranch = sum d_m X_m / sum d_m  (0 if sum d_m = 0)
     */
    template<class PartialDerivativeMatrices>
    void addBranchingFluxDerivatives_(PartialDerivativeMatrices& derivativeMatrices,
                                      const Problem& problem,
                                      const Element& element,
                                      const FVElementGeometry& fvGeometry,
                                      const ElementVolumeVariables& curElemVolVars,
                                      const ElementFluxVariablesCache& elemFluxVarsCache,
                                      const SubControlVolumeFace& scvf) const
    {
        const unsigned int n = scvf.numOutsideScvs();
        const unsigned int nm = n + 1;

        // participants
        std::vector<std::size_t> scvIdx(nm);
        std::vector<Scalar> t(nm), d(nm), q(nm), X(nm);
        scvIdx[0] = scvf.insideScvIdx();
        t[0] = elemFluxVarsCache[scvf].advectionTij();
        d[0] = elemFluxVarsCache[scvf].diffusionTij(0, soluteCompIdx);
        q[0] = AdvectionType::flux(problem, element, fvGeometry, curElemVolVars, scvf, 0, elemFluxVarsCache);
        for (unsigned int i = 0; i < n; ++i)
        {
            const auto& flippedScvf = fvGeometry.flipScvf(scvf.index(), i);
            scvIdx[i+1] = scvf.outsideScvIdx(i);
            t[i+1] = elemFluxVarsCache[flippedScvf].advectionTij();
            d[i+1] = elemFluxVarsCache[flippedScvf].diffusionTij(0, soluteCompIdx);
            const auto outsideElement = fvGeometry.gridGeometry().element(scvIdx[i+1]);
            q[i+1] = AdvectionType::flux(problem, outsideElement, fvGeometry, curElemVolVars, flippedScvf, 0, elemFluxVarsCache);
        }
        for (unsigned int m = 0; m < nm; ++m)
            X[m] = X_(curElemVolVars[scvIdx[m]]);

        Scalar S = 0.0, Sd = 0.0;
        for (unsigned int m = 0; m < nm; ++m) { S += t[m]; Sd += d[m]; }
        const auto dq_dp = [&](unsigned int m, unsigned int j) { return t[m]*((m == j ? 1.0 : 0.0) - t[j]/S); };

        const Scalar rho = curElemVolVars[scvIdx[0]].density(0); // constant
        const Scalar rho_mu = rho/curElemVolVars[scvIdx[0]].viscosity(0); // constant
        const Scalar sign[2] = { -1.0, 1.0 }; // d u_c/dX = sign[c]*rho/mu, u_water = rho*(1 - X)/mu, u_solute = rho*X/mu
        const auto u = [&](int c, unsigned int m) { return c == 0 ? rho_mu*(1.0 - X[m]) : rho_mu*X[m]; };
        const int eqIdx[2] = { waterEqIdx, soluteEqIdx };

        auto& dI = derivativeMatrices;

        /*
         * advection
         */
        if (!std::signbit(q[0])) // outflow: fully upwind from the inside
        {
            for (int c = 0; c < 2; ++c)
            {
                for (unsigned int j = 0; j < nm; ++j)
                    dI[scvIdx[j]][eqIdx[c]][pressureIdx] += dq_dp(0, j)*u(c, 0);
                dI[scvIdx[0]][eqIdx[c]][soluteIdx] += q[0]*sign[c]*rho_mu;
            }
        }
        else // inflow: flux weighted average of the outflowing branches
        {
            Scalar D = -q[0];
            for (unsigned int m = 1; m < nm; ++m)
                if (std::signbit(q[m]))
                    D -= q[m];

            // mass balance of the branching point: inflow into the node = outflow D. If this is violated, the fluxes are only
            // rounding errors (e.g. hydrostatic initial conditions), and their signs and N/D are meaningless: N = 0 would
            // give an empty matrix row (singular matrix).
            Scalar inflow = 0.0;
            for (unsigned int m = 1; m < nm; ++m)
                if (!std::signbit(q[m]))
                    inflow += q[m];

            if (!(std::abs(inflow - D) <= 1e-6*D) || D == 0.0)
            {
                // no flow: dF_c = dq_0*U_c, U_c is the mean of the other branches weighted by their transmissibilities
                for (int c = 0; c < 2; ++c)
                {
                    Scalar U = 0.0, sumT = 0.0;
                    for (unsigned int m = 1; m < nm; ++m) { U += t[m]*u(c, m); sumT += t[m]; }
                    U = sumT > 0.0 ? U/sumT : u(c, 0);
                    for (unsigned int j = 0; j < nm; ++j)
                        dI[scvIdx[j]][eqIdx[c]][pressureIdx] += dq_dp(0, j)*U;
                }
            }
            else
            {
                for (int c = 0; c < 2; ++c)
                {
                    Scalar N = 0.0;
                    for (unsigned int m = 1; m < nm; ++m)
                        if (!std::signbit(q[m]))
                            N += u(c, m)*q[m];

                    for (unsigned int j = 0; j < nm; ++j)
                    {
                        Scalar dN = 0.0, dD = -dq_dp(0, j);
                        for (unsigned int m = 1; m < nm; ++m)
                        {
                            if (!std::signbit(q[m]))
                                dN += u(c, m)*dq_dp(m, j);
                            else
                                dD -= dq_dp(m, j);
                        }
                        dI[scvIdx[j]][eqIdx[c]][pressureIdx] += dq_dp(0, j)*N/D + q[0]*(dN/D - N*dD/(D*D));
                    }
                    for (unsigned int m = 1; m < nm; ++m)
                        if (!std::signbit(q[m]))
                            dI[scvIdx[m]][eqIdx[c]][soluteIdx] += q[0]*sign[c]*rho_mu*q[m]/D;
                }
            }
        }

        /*
         * diffusion
         */
        if (Sd > 0.0)
        {
            Scalar rhoBranch = 0.0; // arithmetic mean, as in CCTpfa Fick's law (constant)
            for (unsigned int m = 0; m < nm; ++m)
                rhoBranch += curElemVolVars[scvIdx[m]].density(0);
            rhoBranch /= nm;

            for (unsigned int j = 0; j < nm; ++j)
            {
                const Scalar dJ_dXj = rhoBranch*d[0]*((j == 0 ? 1.0 : 0.0) - d[j]/Sd);
                dI[scvIdx[j]][soluteEqIdx][soluteIdx] += dJ_dXj;
                dI[scvIdx[j]][waterEqIdx][soluteIdx] -= dJ_dXj;
            }
        }
    }
};

} // end namespace Dumux

#endif
