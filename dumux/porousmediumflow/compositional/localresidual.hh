// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
/*****************************************************************************
 *   See the file COPYING for full copying permissions.                      *
 *                                                                           *
 *   This program is free software: you can redistribute it and/or modify    *
 *   it under the terms of the GNU General Public License as published by    *
 *   the Free Software Foundation, either version 3 of the License, or       *
 *   (at your option) any later version.                                     *
 *                                                                           *
 *   This program is distributed in the hope that it will be useful,         *
 *   but WITHOUT ANY WARRANTY; without even the implied warranty of          *
 *   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the            *
 *   GNU General Public License for more details.                            *
 *                                                                           *
 *   You should have received a copy of the GNU General Public License       *
 *   along with this program.  If not, see <http://www.gnu.org/licenses/>.   *
 *****************************************************************************/
/*!
 * \file
 * \ingroup PorousmediumflowModels
 * \brief Element-wise calculation of the local residual for problems
 *        using compositional fully implicit model.
 */

#ifndef DUMUX_COMPOSITIONAL_LOCAL_RESIDUAL_HH
#define DUMUX_COMPOSITIONAL_LOCAL_RESIDUAL_HH

#include <vector>
#include <type_traits>
#include <dumux/common/properties.hh>
#include <dumux/assembly/numeqanalytic.hh>
#include <dumux/discretization/cellcentered/tpfa/computetransmissibility.hh>
#include <dumux/material/fluidmatrixinteractions/diffusivitymillingtonquirk.hh>

namespace Dumux {

namespace Detail {
//! true if the problem implements bufferPowerDerivative(scv, volVars, compIdx) (derivative of the buffer power w.r.t. the mass fraction)
template<class Problem, class SubControlVolume, class VolumeVariables, class = void>
struct HasBufferPowerDerivative : std::false_type {};

template<class Problem, class SubControlVolume, class VolumeVariables>
struct HasBufferPowerDerivative<Problem, SubControlVolume, VolumeVariables,
    std::void_t<decltype(std::declval<const Problem&>().bufferPowerDerivative(std::declval<const SubControlVolume&>(),
                                                                               std::declval<const VolumeVariables&>(), 0))>>
: std::true_type {};

//! true if the volume variables store the derivatives of the material law (DerivativeVolumeVariables)
template<class VolumeVariables, class = void>
struct HasMaterialLawDerivatives : std::false_type {};

template<class VolumeVariables>
struct HasMaterialLawDerivatives<VolumeVariables,
    std::void_t<decltype(std::declval<const VolumeVariables&>().dsw_dpc()), decltype(std::declval<const VolumeVariables&>().dkrw_dsw())>>
: std::true_type {};
} // end namespace Detail

/*!
 * \ingroup PorousmediumflowModels
 * \brief Element-wise calculation of the local residual for problems
 *        using compositional fully implicit model.
 */
template<class TypeTag>
class CompositionalLocalResidual: public GetPropType<TypeTag, Properties::BaseLocalResidual>
{
    using ParentType = GetPropType<TypeTag, Properties::BaseLocalResidual>;
    using Implementation = GetPropType<TypeTag, Properties::LocalResidual>;
    using Scalar = GetPropType<TypeTag, Properties::Scalar>;
    using Problem = GetPropType<TypeTag, Properties::Problem>;
    using FVElementGeometry = typename GetPropType<TypeTag, Properties::GridGeometry>::LocalView;
    using GridGeometry = GetPropType<TypeTag, Properties::GridGeometry>;
    using Extrusion = Extrusion_t<GridGeometry>;
    using SubControlVolume = typename FVElementGeometry::SubControlVolume;
    using SubControlVolumeFace = typename FVElementGeometry::SubControlVolumeFace;
    using NumEqVector = Dumux::NumEqVector<GetPropType<TypeTag, Properties::PrimaryVariables>>;
    using FluxVariables = GetPropType<TypeTag, Properties::FluxVariables>;
    using ElementFluxVariablesCache = typename GetPropType<TypeTag, Properties::GridFluxVariablesCache>::LocalView;
    using FVGridGeometry = GetPropType<TypeTag, Properties::GridGeometry>;
    using GridView = typename FVGridGeometry::GridView;
    using Element = typename GridView::template Codim<0>::Entity;
    using ElementVolumeVariables = typename GetPropType<TypeTag, Properties::GridVolumeVariables>::LocalView;
    using VolumeVariables = GetPropType<TypeTag, Properties::VolumeVariables>;
    using EnergyLocalResidual = GetPropType<TypeTag, Properties::EnergyLocalResidual>;
    using FluidSystem = GetPropType<TypeTag, Properties::FluidSystem>;
    using ModelTraits = GetPropType<TypeTag, Properties::ModelTraits>;
    using Indices = typename ModelTraits::Indices;

    static constexpr int numPhases = ModelTraits::numFluidPhases();
    static constexpr int numComponents = ModelTraits::numFluidComponents();
    static constexpr bool useMoles = ModelTraits::useMoles();
	static constexpr int dimWorld = GridView::dimensionworld;
    static constexpr int dim = GridView::dimension;

    enum { conti0EqIdx = Indices::conti0EqIdx };

    //! The index of the component balance equation that gets replaced with the total mass balance
    static constexpr int replaceCompEqIdx = ModelTraits::replaceCompEqIdx();
    static constexpr bool useTotalMoleOrMassBalance = replaceCompEqIdx < numComponents;

    //! number of equations with analytic derivatives (ModelTraits::numEqAnalytic(), otherwise 1 = water only)
    static constexpr int numEqAnalytic = Detail::NumEqAnalytic<ModelTraits>::value;
    //! analytic solute derivatives: richardsnc with water (total balance, equation 0) and one solute
    static constexpr int soluteCompIdx = 1; // component index of the solute
    static constexpr int soluteEqIdx = conti0EqIdx + soluteCompIdx; // solute balance equation
    static constexpr int soluteIdx = 1; // primary variable: mass or mole fraction of the solute
    //! checked in the derivative functions below (not for the whole class), so that derived residuals
    //! (e.g. RootsAnalyticLocalResidual, cpp/roots_1pnc) can implement other analytic derivatives
    static constexpr bool analyticSoluteSupported_ = numEqAnalytic == 1 || (numEqAnalytic == 2 && numComponents == 2 && replaceCompEqIdx == conti0EqIdx);

    using EffectiveDiffusivityModel = GetPropType<TypeTag, Properties::EffectiveDiffusivityModel>;
    static constexpr bool isMillingtonQuirk = std::is_same_v<EffectiveDiffusivityModel, DiffusivityMillingtonQuirk<Scalar>>;

    //! mass or mole fraction (= primary variable of the solute)
    static Scalar massOrMoleFraction_(const VolumeVariables& volVars, const int compIdx)
    { return useMoles ? volVars.moleFraction(0, compIdx) : volVars.massFraction(0, compIdx); }

    //! material law derivatives: stored in the volume variables (DerivativeVolumeVariables), otherwise evaluated here
    template<class FluidMatrixInteraction>
    static Scalar dsw_dpc_(const FluidMatrixInteraction& fluidMatrixInteraction, const VolumeVariables& volVars)
    {
        if constexpr (Detail::HasMaterialLawDerivatives<VolumeVariables>::value)
            return volVars.dsw_dpc();
        else
            return fluidMatrixInteraction.dsw_dpc(volVars.capillaryPressure());
    }
    template<class FluidMatrixInteraction>
    static Scalar dkrw_dsw_(const FluidMatrixInteraction& fluidMatrixInteraction, const VolumeVariables& volVars)
    {
        if constexpr (Detail::HasMaterialLawDerivatives<VolumeVariables>::value)
            return volVars.dkrw_dsw();
        else
            return fluidMatrixInteraction.dkrw_dsw(volVars.saturation(0));
    }

	struct InvalidElemSol
    {
        template<class Index>
        double operator[] (const Index i) const
        { static_assert(AlwaysFalse<Index>::value, "Solution-dependent material parameters not supported with analytical differentiation"); return 0.0; }
    };
public:

    using ParentType::ParentType;

    /*!
     * \brief Evaluates the amount of all conservation quantities
     *        (e.g. phase mass) within a sub-control volume.
     *
     * The result should be averaged over the volume (e.g. phase mass
     * inside a sub control volume divided by the volume)
     *
     * \param problem The problem
     * \param scv The sub control volume
     * \param volVars The current or previous volVars
     */
    NumEqVector computeStorage(const Problem& problem,
                               const SubControlVolume& scv,
                               const VolumeVariables& volVars) const
    {
        NumEqVector storage(0.0);
		double pos0 = 1.;
        if((dimWorld==1)&&(!problem.spatialParams().useExtrusion))//cylindrical model
		{
			pos0 = scv.center()[0];
		}

        const auto massOrMoleDensity = [](const auto& volVars, const int phaseIdx)
        { return useMoles ? volVars.molarDensity(phaseIdx) : volVars.density(phaseIdx); };

        const auto massOrMoleFraction= [](const auto& volVars, const int phaseIdx, const int compIdx)
        { return useMoles ? volVars.moleFraction(phaseIdx, compIdx) : volVars.massFraction(phaseIdx, compIdx); };


        // compute storage term of all components within all phases
        for (int phaseIdx = 0; phaseIdx < numPhases; ++phaseIdx)
        {
            for (int compIdx = 0; compIdx < numComponents; ++compIdx)
            {
            	auto eqIdx = conti0EqIdx + compIdx;
            	Scalar b = problem.bufferPower(scv, volVars, compIdx);
                if (eqIdx != replaceCompEqIdx) {
                    storage[eqIdx] += (volVars.porosity()*volVars.saturation(phaseIdx)+b)
                                      * massOrMoleDensity(volVars, phaseIdx)
                                      * massOrMoleFraction(volVars, phaseIdx, compIdx) * pos0 ;
                }
            }

            // in case one balance is substituted by the total mole balance
            if (useTotalMoleOrMassBalance) {
                storage[replaceCompEqIdx] += massOrMoleDensity(volVars, phaseIdx)
                                             *  (volVars.porosity()*volVars.saturation(phaseIdx)) * pos0;
            }

            //! The energy storage in the fluid phase with index phaseIdx
            EnergyLocalResidual::fluidPhaseStorage(storage, scv, volVars, phaseIdx);
        }

        //! The energy storage in the solid matrix
        EnergyLocalResidual::solidPhaseStorage(storage, scv, volVars);

        return storage;
    }

    /*!
     * \brief Evaluates the total flux of all conservation quantities
     *        over a face of a sub-control volume.
     *
     * \param problem The problem
     * \param element The current element.
     * \param fvGeometry The finite-volume geometry
     * \param elemVolVars The volume variables of the current element
     * \param scvf The sub control volume face to compute the flux on
     * \param elemFluxVarsCache The cache related to flux compuation
     */
    NumEqVector computeFlux(const Problem& problem,
                            const Element& element,
                            const FVElementGeometry& fvGeometry,
                            const ElementVolumeVariables& elemVolVars,
                            const SubControlVolumeFace& scvf,
                            const ElementFluxVariablesCache& elemFluxVarsCache) const
    {
		double pos0 = 1.;
		// double scvf_area = 1.;
        if((dimWorld==1)&&(!problem.spatialParams().useExtrusion))//cylindrical model
		{
			pos0 = scvf.center()[0];
			// scvf_area = 2 * M_PI * scvf.center()[0] * problem.segLength;//m2
		}
        FluxVariables fluxVars;
        fluxVars.init(problem, element, fvGeometry, elemVolVars, scvf, elemFluxVarsCache);
        static constexpr auto referenceSystemFormulation = FluxVariables::MolecularDiffusionType::referenceSystemFormulation();
        // get upwind weights into local scope
        NumEqVector flux(0.0);

        const auto massOrMoleDensity = [](const auto& volVars, const int phaseIdx)
        { return useMoles ? volVars.molarDensity(phaseIdx) : volVars.density(phaseIdx); };

        const auto massOrMoleFraction= [](const auto& volVars, const int phaseIdx, const int compIdx)
        { return useMoles ? volVars.moleFraction(phaseIdx, compIdx) : volVars.massFraction(phaseIdx, compIdx); };

        // advective fluxes
        for (int phaseIdx = 0; phaseIdx < numPhases; ++phaseIdx)
        {
            const auto diffusiveFluxes = fluxVars.molecularDiffusionFlux(phaseIdx) * pos0;
            for (int compIdx = 0; compIdx < numComponents; ++compIdx)
            {
                // get equation index
                const auto eqIdx = conti0EqIdx + compIdx;

                // the physical quantities for which we perform upwinding
                const auto upwindTerm = [&massOrMoleDensity, &massOrMoleFraction, phaseIdx, compIdx] (const auto& volVars)
                { return massOrMoleDensity(volVars, phaseIdx)*massOrMoleFraction(volVars, phaseIdx, compIdx)*volVars.mobility(phaseIdx); };

                if (eqIdx != replaceCompEqIdx)
                    flux[eqIdx] += fluxVars.advectiveFlux(phaseIdx, upwindTerm) * pos0;

                // diffusive fluxes (only for the component balances)
                if(eqIdx != replaceCompEqIdx)
                {
                    //check for the reference system and adapt units of the diffusive flux accordingly.
                    if (referenceSystemFormulation == ReferenceSystemFormulation::massAveraged)
                        flux[eqIdx] += useMoles ? diffusiveFluxes[compIdx]/FluidSystem::molarMass(compIdx)
                                            : diffusiveFluxes[compIdx];
                    else if (referenceSystemFormulation == ReferenceSystemFormulation::molarAveraged)
                        flux[eqIdx] += useMoles ? diffusiveFluxes[compIdx]
                                            : diffusiveFluxes[compIdx]*FluidSystem::molarMass(compIdx);
                    else
                        DUNE_THROW(Dune::NotImplemented, "other reference systems than mass and molar averaged are not implemented");
                }
            }

            // in case one balance is substituted by the total mole balance
            if (useTotalMoleOrMassBalance)
            {
                // the physical quantities for which we perform upwinding
                const auto upwindTerm = [&massOrMoleDensity, phaseIdx] (const auto& volVars)
                { return massOrMoleDensity(volVars, phaseIdx)*volVars.mobility(phaseIdx); };

                flux[replaceCompEqIdx] += fluxVars.advectiveFlux(phaseIdx, upwindTerm) * pos0;

                for(int compIdx = 0; compIdx < numComponents; ++compIdx)
				{
                    //check for the reference system and adapt units of the diffusive flux accordingly.
                    if (referenceSystemFormulation == ReferenceSystemFormulation::massAveraged)
                        flux[replaceCompEqIdx] += useMoles ? diffusiveFluxes[compIdx]/FluidSystem::molarMass(compIdx) : diffusiveFluxes[compIdx];
                    else if (referenceSystemFormulation == ReferenceSystemFormulation::molarAveraged)
                        flux[replaceCompEqIdx] += useMoles ? diffusiveFluxes[compIdx]
                                                : diffusiveFluxes[compIdx]*FluidSystem::molarMass(compIdx);
                    else
                        DUNE_THROW(Dune::NotImplemented, "other reference systems than mass and molar averaged are not implemented");
                }
            }

            //! Add advective phase energy fluxes. For isothermal model the contribution is zero.
            EnergyLocalResidual::heatConvectionFlux(flux, fluxVars, phaseIdx);
        }

        //! Add diffusive energy fluxes. For isothermal model the contribution is zero.
        EnergyLocalResidual::heatConductionFlux(flux, fluxVars);

        return flux;
    }
/*!
     * \brief Adds the storage derivative
     *
     * \param partialDerivatives The partial derivatives
     * \param problem The problem
     * \param element The element
     * \param fvGeometry The finite volume element geometry
     * \param curVolVars The current volume variables
     * \param scv The sub control volume
     */
    template<class PartialDerivativeMatrix>
    void addStorageDerivatives(PartialDerivativeMatrix& partialDerivatives,
                               const Problem& problem,
                               const Element& element,
                               const FVElementGeometry& fvGeometry,
                               const VolumeVariables& curVolVars,
                               const SubControlVolume& scv) const
    {
        static_assert(analyticSoluteSupported_,
                      "analytic solute derivatives are only implemented for one solute, with the total balance as equation 0");
        static_assert(!FluidSystem::isCompressible(0),
                      "richards/localresidual.hh: Analytic Jacobian only supports incompressible fluids!");
        // static_assert(useMoles,
                      // "richards/localresidual.hh: need to use moles!");

        const auto poreVolume = Extrusion::volume(fvGeometry, scv)*curVolVars.porosity()*curVolVars.extrusionFactor();
        static const auto rho = useMoles ? curVolVars.molarDensity(0) : curVolVars.density(0);

        // partial derivative of storage term w.r.t. p_w
        // d(Sw*rho*phi*V/dt)/dpw = rho*phi*V/dt*dsw/dpw = rho*phi*V/dt*dsw/dpc*dpc/dpw = -rho*phi*V/dt*dsw/dpc
        const auto fluidMatrixInteraction = problem.spatialParams().fluidMatrixInteraction(element, scv, InvalidElemSol{});
        partialDerivatives[conti0EqIdx][0] += -rho*poreVolume/this->timeLoop().timeStepSize()*dsw_dpc_(fluidMatrixInteraction, curVolVars);

        // solute storage S = (phi*Sw + b(X)) * rho * x, x = mass or mole fraction = primary variable
        // b = buffer power: constant (linear sorption) or b(X) (Freundlich isotherm, X = mass fraction), independent of pw
        // dS/dx = (phi*Sw + b)*rho + rho*x*db/dX*dX/dx
        if constexpr (numEqAnalytic > 1)
        {
            const auto volume_dt = Extrusion::volume(fvGeometry, scv)*curVolVars.extrusionFactor()/this->timeLoop().timeStepSize();
            const auto porosity = curVolVars.porosity();
            const auto dsw_dpw = -dsw_dpc_(fluidMatrixInteraction, curVolVars);
            const Scalar b = problem.bufferPower(scv, curVolVars, soluteCompIdx);
            const Scalar x = massOrMoleFraction_(curVolVars, soluteCompIdx);

            // sorption: derivative of the buffer power w.r.t. the mass fraction (0 for linear sorption or if the problem does not provide it)
            Scalar db_dX = 0.0;
            if constexpr (Detail::HasBufferPowerDerivative<Problem, SubControlVolume, VolumeVariables>::value)
                db_dX = problem.bufferPowerDerivative(scv, curVolVars, soluteCompIdx);
            Scalar dX_dx = 1.0; // mass fraction w.r.t. the primary variable
            if constexpr (useMoles) // X = x*Ms/Mavg
            {
                static const Scalar Ms = FluidSystem::molarMass(soluteCompIdx);
                static const Scalar Mw = FluidSystem::molarMass(0);
                const Scalar Mavg = curVolVars.averageMolarMass(0);
                dX_dx = Ms*Mw/(Mavg*Mavg);
            }

            partialDerivatives[soluteEqIdx][soluteIdx] += ((porosity*curVolVars.saturation(0) + b) + x*db_dX*dX_dx)*rho*volume_dt; // dS/dx
            partialDerivatives[soluteEqIdx][0] += porosity*dsw_dpw*rho*x*volume_dt; // dS/dpw
        }
    }

    /*!
     * \brief Adds source derivatives for wetting and nonwetting phase.
     *
     * \param partialDerivatives The partial derivatives
     * \param problem The problem
     * \param element The element
     * \param fvGeometry The finite volume element geometry
     * \param curVolVars The current volume variables
     * \param scv The sub control volume
     *
     * \todo Maybe forward to problem for the user to implement the source derivatives?
     */
    template<class PartialDerivativeMatrix>
    void addSourceDerivatives(PartialDerivativeMatrix& partialDerivatives,
                              const Problem& problem,
                              const Element& element,
                              const FVElementGeometry& fvGeometry,
                              const VolumeVariables& curVolVars,
                              const SubControlVolume& scv) const
    { /* TODO maybe forward to problem for the user to implement the source derivatives?*/ }

    /*!
     * \brief Adds flux derivatives for wetting and nonwetting phase for cell-centered FVM using TPFA
     *
     * Compute derivatives for the wetting and the nonwetting phase flux with respect to \f$p_w\f$
     * and \f$S_n\f$.
     *
     * \param derivativeMatrices The partial derivatives
     * \param problem The problem
     * \param element The element
     * \param fvGeometry The finite volume element geometry
     * \param curElemVolVars The current element volume variables
     * \param elemFluxVarsCache The element flux variables cache
     * \param scvf The sub control volume face
     */
    template<class PartialDerivativeMatrices, class T = TypeTag>
    std::enable_if_t<GetPropType<T, Properties::GridGeometry>::discMethod == DiscretizationMethods::cctpfa, void>
    addFluxDerivatives(PartialDerivativeMatrices& derivativeMatrices,
                       const Problem& problem,
                       const Element& element,
                       const FVElementGeometry& fvGeometry,
                       const ElementVolumeVariables& curElemVolVars,
                       const ElementFluxVariablesCache& elemFluxVarsCache,
                       const SubControlVolumeFace& scvf) const
    {
        static_assert(analyticSoluteSupported_,
                      "analytic solute derivatives are only implemented for one solute, with the total balance as equation 0");
        static_assert(!FluidSystem::isCompressible(0),
                      "richards/localresidual.hh: Analytic Jacobian only supports incompressible fluids!");
        static_assert(FluidSystem::viscosityIsConstant(0),
                      "richards/localresidual.hh: Analytic Jacobian only supports fluids with constant viscosity!");
        // static_assert(useMoles,
                      // "richards/localresidual.hh: need to use moles!");

        // get references to the two participating vol vars & parameters
        const auto insideScvIdx = scvf.insideScvIdx();
        const auto outsideScvIdx = scvf.outsideScvIdx();
        const auto outsideElement = fvGeometry.gridGeometry().element(outsideScvIdx);
        const auto& insideScv = fvGeometry.scv(insideScvIdx);
        const auto& outsideScv = fvGeometry.scv(outsideScvIdx);
        const auto& insideVolVars = curElemVolVars[insideScvIdx];
        const auto& outsideVolVars = curElemVolVars[outsideScvIdx];

        // some quantities to be reused (rho & mu are constant and thus equal for all cells)
        static const auto rho = useMoles ? insideVolVars.molarDensity(0) : insideVolVars.density(0); //insideVolVars.density(0);
        static const auto mu = insideVolVars.viscosity(0);
        static const auto rho_mu = rho/mu;

        // upwind term
        // evaluate the current wetting phase Darcy flux and resulting upwind weights
        using AdvectionType = GetPropType<TypeTag, Properties::AdvectionType>;
        static const Scalar upwindWeight = getParamFromGroup<Scalar>(problem.paramGroup(), "Flux.UpwindWeight");
        const auto flux = AdvectionType::flux(problem, element, fvGeometry, curElemVolVars, scvf, 0, elemFluxVarsCache);
        const auto insideWeight = std::signbit(flux) ? (1.0 - upwindWeight) : upwindWeight;
        const auto outsideWeight = 1.0 - insideWeight;
        const auto upwindTerm = rho*insideVolVars.mobility(0)*insideWeight + rho*outsideVolVars.mobility(0)*outsideWeight;

        const auto insideFluidMatrixInteraction = problem.spatialParams().fluidMatrixInteraction(element, insideScv, InvalidElemSol{});
        const auto outsideFluidMatrixInteraction = problem.spatialParams().fluidMatrixInteraction(outsideElement, outsideScv, InvalidElemSol{});

        // material law derivatives
        const auto dkrw_dsw_inside = dkrw_dsw_(insideFluidMatrixInteraction, insideVolVars);
        const auto dkrw_dsw_outside = dkrw_dsw_(outsideFluidMatrixInteraction, outsideVolVars);
        const auto dsw_dpw_inside = -dsw_dpc_(insideFluidMatrixInteraction, insideVolVars);
        const auto dsw_dpw_outside = -dsw_dpc_(outsideFluidMatrixInteraction, outsideVolVars);

        // the transmissibility
        const auto tij = elemFluxVarsCache[scvf].advectionTij();

        // get references to the two participating derivative matrices
        auto& dI_dI = derivativeMatrices[insideScvIdx];
        auto& dI_dJ = derivativeMatrices[outsideScvIdx];

        // partial derivative of the wetting phase flux w.r.t. pw
        dI_dI[conti0EqIdx][0] += tij*upwindTerm + rho_mu*flux*insideWeight*dkrw_dsw_inside*dsw_dpw_inside;
        dI_dJ[conti0EqIdx][0] += -tij*upwindTerm + rho_mu*flux*outsideWeight*dkrw_dsw_outside*dsw_dpw_outside;

        // solute flux (advection and diffusion)
        if constexpr (numEqAnalytic > 1)
            addSoluteFluxDerivatives_(dI_dI, dI_dJ, /*interior*/true, fvGeometry, insideVolVars, outsideVolVars,
                                      insideScv, outsideScv, scvf, flux, insideWeight, outsideWeight, tij,
                                      dsw_dpw_inside, dsw_dpw_outside, dkrw_dsw_inside, dkrw_dsw_outside);
    }

    /*!
     * \brief Adds flux derivatives for box method
     *
     * \param A The Jacobian Matrix
     * \param problem The problem
     * \param element The element
     * \param fvGeometry The finite volume element geometry
     * \param curElemVolVars The current element volume variables
     * \param elemFluxVarsCache The element flux variables cache
     * \param scvf The sub control volume face
     */
    template<class JacobianMatrix, class T = TypeTag>
    std::enable_if_t<GetPropType<T, Properties::GridGeometry>::discMethod == DiscretizationMethods::box, void>
    addFluxDerivatives(JacobianMatrix& A,
                       const Problem& problem,
                       const Element& element,
                       const FVElementGeometry& fvGeometry,
                       const ElementVolumeVariables& curElemVolVars,
                       const ElementFluxVariablesCache& elemFluxVarsCache,
                       const SubControlVolumeFace& scvf) const
    {
        static_assert(Detail::NumEqAnalytic<GetPropType<T, Properties::ModelTraits>>::value == 1,
                      "compositional/localresidual.hh: analytic solute derivatives (numEqAnalytic > 1) are only implemented for cell-centered TPFA, use the Mixed model (numEqAnalytic = 1) with box");
        static_assert(!FluidSystem::isCompressible(0),
                      "richards/localresidual.hh: Analytic Jacobian only supports incompressible fluids!");
        static_assert(FluidSystem::viscosityIsConstant(0),
                      "richards/localresidual.hh: Analytic Jacobian only supports fluids with constant viscosity!");
        // static_assert(useMoles,
                      // "richards/localresidual.hh: need to use moles!");

        // get references to the two participating vol vars & parameters
        const auto insideScvIdx = scvf.insideScvIdx();
        const auto outsideScvIdx = scvf.outsideScvIdx();
        const auto& insideScv = fvGeometry.scv(insideScvIdx);
        const auto& outsideScv = fvGeometry.scv(outsideScvIdx);
        const auto& insideVolVars = curElemVolVars[insideScvIdx];
        const auto& outsideVolVars = curElemVolVars[outsideScvIdx];

        // some quantities to be reused (rho & mu are constant and thus equal for all cells)
        static const auto rho =  useMoles ? insideVolVars.molarDensity(0) : insideVolVars.density(0); //insideVolVars.density(0);
        static const auto mu = insideVolVars.viscosity(0);
        static const auto rho_mu = rho/mu;

        // upwind term
        // evaluate the current wetting phase Darcy flux and resulting upwind weights
        using AdvectionType = GetPropType<TypeTag, Properties::AdvectionType>;
        static const Scalar upwindWeight = getParamFromGroup<Scalar>(problem.paramGroup(), "Flux.UpwindWeight");
        const auto flux = AdvectionType::flux(problem, element, fvGeometry, curElemVolVars, scvf, 0, elemFluxVarsCache);
        const auto insideWeight = std::signbit(flux) ? (1.0 - upwindWeight) : upwindWeight;
        const auto outsideWeight = 1.0 - insideWeight;
        const auto upwindTerm = rho*insideVolVars.mobility(0)*insideWeight + rho*outsideVolVars.mobility(0)*outsideWeight;

        const auto insideFluidMatrixInteraction = problem.spatialParams().fluidMatrixInteraction(element, insideScv, InvalidElemSol{});
        const auto outsideFluidMatrixInteraction = problem.spatialParams().fluidMatrixInteraction(element, outsideScv, InvalidElemSol{});

        // material law derivatives
        const auto dkrw_dsw_inside = dkrw_dsw_(insideFluidMatrixInteraction, insideVolVars);
        const auto dkrw_dsw_outside = dkrw_dsw_(outsideFluidMatrixInteraction, outsideVolVars);
        const auto dsw_dpw_inside = -dsw_dpc_(insideFluidMatrixInteraction, insideVolVars);
        const auto dsw_dpw_outside = -dsw_dpc_(outsideFluidMatrixInteraction, outsideVolVars);

        // so far it was the same as for tpfa
        // the transmissibilities (flux derivatives with respect to all pw-dofs on the element)
        const auto ti = AdvectionType::calculateTransmissibilities(
            problem, element, fvGeometry, curElemVolVars, scvf, elemFluxVarsCache[scvf]
        );

        // get the rows of the jacobian matrix for the inside/outside scv
        auto& dI_dJ_inside = A[insideScv.dofIndex()];
        auto& dI_dJ_outside = A[outsideScv.dofIndex()];

        // add the partial derivatives w.r.t all scvs in the element
        for (const auto& scvJ : scvs(fvGeometry))
        {
            // the transmissibily associated with the scvJ
            const auto& tj = ti[scvJ.indexInElement()];
            const auto globalJ = scvJ.dofIndex();

            // partial derivative of the wetting phase flux w.r.t. p_w
            dI_dJ_inside[globalJ][conti0EqIdx][0] += tj*upwindTerm;
            dI_dJ_outside[globalJ][conti0EqIdx][0] += -tj*upwindTerm;
        }

        const auto upwindContributionInside = rho_mu*flux*insideWeight*dkrw_dsw_inside*dsw_dpw_inside;
        const auto upwindContributionOutside = rho_mu*flux*outsideWeight*dkrw_dsw_outside*dsw_dpw_outside;

        // additional contribution of the upwind term only for inside and outside dof
        A[insideScv.dofIndex()][insideScv.dofIndex()][conti0EqIdx][0] += upwindContributionInside;
        A[insideScv.dofIndex()][outsideScv.dofIndex()][conti0EqIdx][0] += upwindContributionOutside;

        A[outsideScv.dofIndex()][insideScv.dofIndex()][conti0EqIdx][0] -= upwindContributionInside;
        A[outsideScv.dofIndex()][outsideScv.dofIndex()][conti0EqIdx][0] -= upwindContributionOutside;
    }

    /*!
     * \brief Adds cell-centered Dirichlet flux derivatives for wetting and nonwetting phase
     *
     * Compute derivatives for the wetting and the nonwetting phase flux with respect to \f$p_w\f$
     * and \f$S_n\f$.
     *
     * \param derivativeMatrices The matrices containing the derivatives
     * \param problem The problem
     * \param element The element
     * \param fvGeometry The finite volume element geometry
     * \param curElemVolVars The current element volume variables
     * \param elemFluxVarsCache The element flux variables cache
     * \param scvf The sub control volume face
     */
    template<class PartialDerivativeMatrices>
    void addCCDirichletFluxDerivatives(PartialDerivativeMatrices& derivativeMatrices,
                                       const Problem& problem,
                                       const Element& element,
                                       const FVElementGeometry& fvGeometry,
                                       const ElementVolumeVariables& curElemVolVars,
                                       const ElementFluxVariablesCache& elemFluxVarsCache,
                                       const SubControlVolumeFace& scvf) const
    {
        static_assert(analyticSoluteSupported_,
                      "analytic solute derivatives are only implemented for one solute, with the total balance as equation 0");
        static_assert(!FluidSystem::isCompressible(0),
                      "richards/localresidual.hh: Analytic Jacobian only supports incompressible fluids!");
        static_assert(FluidSystem::viscosityIsConstant(0),
                      "richards/localresidual.hh: Analytic Jacobian only supports fluids with constant viscosity!");
		// static_assert(useMoles, "should use useMoles");


        // get references to the two participating vol vars & parameters
        const auto insideScvIdx = scvf.insideScvIdx();
        const auto& insideScv = fvGeometry.scv(insideScvIdx);
        const auto& insideVolVars = curElemVolVars[insideScvIdx];
        const auto& outsideVolVars = curElemVolVars[scvf.outsideScvIdx()];
        const auto insideFluidMatrixInteraction = problem.spatialParams().fluidMatrixInteraction(element, insideScv, InvalidElemSol{});

        // some quantities to be reused (rho & mu are constant and thus equal for all cells)
        static const auto rho =  useMoles ? insideVolVars.molarDensity(0) : insideVolVars.density(0); //insideVolVars.density(0);
        static const auto mu = insideVolVars.viscosity(0);
        static const auto rho_mu = rho/mu;

        // upwind term
        // evaluate the current wetting phase Darcy flux and resulting upwind weights
        using AdvectionType = GetPropType<TypeTag, Properties::AdvectionType>;
        static const Scalar upwindWeight = getParamFromGroup<Scalar>(problem.paramGroup(), "Flux.UpwindWeight");
        const auto flux = AdvectionType::flux(problem, element, fvGeometry, curElemVolVars, scvf, 0, elemFluxVarsCache);
        const auto insideWeight = std::signbit(flux) ? (1.0 - upwindWeight) : upwindWeight;
        const auto outsideWeight = 1.0 - insideWeight;
        const auto upwindTerm = rho*insideVolVars.mobility(0)*insideWeight + rho*outsideVolVars.mobility(0)*outsideWeight;

        // material law derivatives
        const auto dkrw_dsw_inside = dkrw_dsw_(insideFluidMatrixInteraction, insideVolVars);
        const auto dsw_dpw_inside = -dsw_dpc_(insideFluidMatrixInteraction, insideVolVars);

        // the transmissibility
        const auto tij = elemFluxVarsCache[scvf].advectionTij();

        // partial derivative of the wetting phase flux w.r.t. pw
        derivativeMatrices[insideScvIdx][conti0EqIdx][0] += tij*upwindTerm + rho_mu*flux*insideWeight*dkrw_dsw_inside*dsw_dpw_inside;

        // solute flux (advection and diffusion), the outside (Dirichlet) values are fixed
        if constexpr (numEqAnalytic > 1)
            addSoluteFluxDerivatives_(derivativeMatrices[insideScvIdx], derivativeMatrices[insideScvIdx], /*interior*/false,
                                      fvGeometry, insideVolVars, outsideVolVars, insideScv, insideScv, scvf,
                                      flux, insideWeight, outsideWeight, tij,
                                      dsw_dpw_inside, 0.0, dkrw_dsw_inside, 0.0);
    }

    /*!
     * \brief Adds Robin flux derivatives for wetting and nonwetting phase
     *
     * \param derivativeMatrices The matrices containing the derivatives
     * \param problem The problem
     * \param element The element
     * \param fvGeometry The finite volume element geometry
     * \param curElemVolVars The current element volume variables
     * \param elemFluxVarsCache The element flux variables cache
     * \param scvf The sub control volume face
     */
    template<class PartialDerivativeMatrices>
    void addRobinFluxDerivatives(PartialDerivativeMatrices& derivativeMatrices,
                                 const Problem& problem,
                                 const Element& element,
                                 const FVElementGeometry& fvGeometry,
                                 const ElementVolumeVariables& curElemVolVars,
                                 const ElementFluxVariablesCache& elemFluxVarsCache,
                                 const SubControlVolumeFace& scvf) const
    {
        problem.addRobinFluxDerivatives(derivativeMatrices, element, fvGeometry, curElemVolVars, elemFluxVarsCache, scvf);
    }
protected:

    /*!
     * \brief Adds the derivatives of the solute flux over scvf (CC-TPFA) to the residual of the inside scv,
     *        w.r.t. the inside primary variables (dI_dI) and, for interior faces, the outside ones (dI_dJ)
     *
     * advection: F = q * rho * (wI*xI*lambdaI + wJ*xJ*lambdaJ), q = tij*(pI - pJ) + gravity (Darcy flux without mobility)
     * diffusion: J = rhoMass * tD * (XI - XJ), Fick's law (mass averaged) with mass fractions X,
     *            tD = area * ti*tj/(ti + tj) (interior) or area * ti (Dirichlet), ti = gI * D_eff,I
     *            solute equation: J [kg/s] or J/Ms [mol/s], total balance: 0 [kg/s] or J*(1/Ms - 1/Mw) [mol/s]
     * rho, rhoMass and mu are assumed constant (liquidPhase.constantDensity), pos0 = 1 (extrusion)
     */
    template<class Block>
    void addSoluteFluxDerivatives_(Block& dI_dI, Block& dI_dJ, const bool interior,
                                   const FVElementGeometry& fvGeometry,
                                   const VolumeVariables& insideVolVars, const VolumeVariables& outsideVolVars,
                                   const SubControlVolume& insideScv, const SubControlVolume& outsideScv,
                                   const SubControlVolumeFace& scvf,
                                   const Scalar flux, const Scalar insideWeight, const Scalar outsideWeight, const Scalar advectionTij,
                                   const Scalar dsw_dpw_inside, const Scalar dsw_dpw_outside,
                                   const Scalar dkrw_dsw_inside, const Scalar dkrw_dsw_outside) const
    {
        static const Scalar rho = useMoles ? insideVolVars.molarDensity(0) : insideVolVars.density(0);
        static const Scalar mu = insideVolVars.viscosity(0);

        /*
         * advection
         */
        const Scalar xI = massOrMoleFraction_(insideVolVars, soluteCompIdx);
        const Scalar xJ = massOrMoleFraction_(outsideVolVars, soluteCompIdx);
        const Scalar lambdaI = insideVolVars.mobility(0);
        const Scalar lambdaJ = outsideVolVars.mobility(0);
        const Scalar upwindTermS = rho*(insideWeight*xI*lambdaI + outsideWeight*xJ*lambdaJ);

        dI_dI[soluteEqIdx][0] += advectionTij*upwindTermS + flux*insideWeight*rho*xI/mu*dkrw_dsw_inside*dsw_dpw_inside;
        dI_dI[soluteEqIdx][soluteIdx] += flux*insideWeight*rho*lambdaI;
        if (interior)
        {
            dI_dJ[soluteEqIdx][0] += -advectionTij*upwindTermS + flux*outsideWeight*rho*xJ/mu*dkrw_dsw_outside*dsw_dpw_outside;
            dI_dJ[soluteEqIdx][soluteIdx] += flux*outsideWeight*rho*lambdaJ;
        }

        /*
         * diffusion
         */
        const Scalar rhoMass = 0.5*(insideVolVars.density(0) + outsideVolVars.density(0));
        const Scalar XI = insideVolVars.massFraction(0, soluteCompIdx);
        const Scalar XJ = outsideVolVars.massFraction(0, soluteCompIdx);
        const Scalar DI = insideVolVars.effectiveDiffusionCoefficient(0, 0, soluteCompIdx);
        const Scalar DJ = outsideVolVars.effectiveDiffusionCoefficient(0, 0, soluteCompIdx);

        // transmissibility tD and its derivatives w.r.t. the effective diffusion coefficients (same as the TPFA Fick's law)
        const Scalar area = Extrusion::area(fvGeometry, scvf);
        const Scalar gI = computeTpfaTransmissibility(fvGeometry, scvf, insideScv, Scalar(1.0), insideVolVars.extrusionFactor());
        Scalar tD = 0.0, dtD_dDI = 0.0, dtD_dDJ = 0.0;
        if (!interior)
        {
            tD = area*gI*DI;
            dtD_dDI = area*gI;
        }
        else
        {
            Scalar gJ;
            if constexpr (dim == dimWorld)
                gJ = -1.0*computeTpfaTransmissibility(fvGeometry, scvf, outsideScv, Scalar(1.0), outsideVolVars.extrusionFactor());
            else
                gJ = computeTpfaTransmissibility(fvGeometry, fvGeometry.flipScvf(scvf.index()), outsideScv, Scalar(1.0), outsideVolVars.extrusionFactor());
            const Scalar ti = gI*DI;
            const Scalar tj = gJ*DJ;
            if (ti*tj > 0.0)
            {
                tD = area*ti*tj/(ti + tj);
                dtD_dDI = area*tj*tj/((ti + tj)*(ti + tj))*gI;
                dtD_dDJ = area*ti*ti/((ti + tj)*(ti + tj))*gJ;
            }
        }

        // effective diffusion coefficient w.r.t. pw: Millington-Quirk D_eff ~ Sw^(10/3), otherwise neglected
        const auto dD_dpw = [](const VolumeVariables& vv, const Scalar D, const Scalar dsw_dpw) -> Scalar
        {
            if constexpr (isMillingtonQuirk)
            {
                const Scalar sw = vv.saturation(0);
                return (sw > 0.0) ? 10.0/3.0*D/sw*dsw_dpw : 0.0;
            }
            else
                return 0.0;
        };

        // mass fraction w.r.t. the primary variable (mass fraction, or mole fraction: X = x*Ms/Mavg)
        static const Scalar Ms = FluidSystem::molarMass(soluteCompIdx);
        static const Scalar Mw = FluidSystem::molarMass(0);
        const auto dX_dx = [](const VolumeVariables& vv) -> Scalar
        {
            if constexpr (useMoles)
            {
                const Scalar Mavg = vv.averageMolarMass(0);
                return Ms*Mw/(Mavg*Mavg);
            }
            else
                return 1.0;
        };

        // dJ w.r.t. the primary variables
        const Scalar dJ_dxI = rhoMass*tD*dX_dx(insideVolVars);
        const Scalar dJ_dpI = rhoMass*(XI - XJ)*dtD_dDI*dD_dpw(insideVolVars, DI, dsw_dpw_inside);
        const Scalar dJ_dxJ = -rhoMass*tD*dX_dx(outsideVolVars);
        const Scalar dJ_dpJ = rhoMass*(XI - XJ)*dtD_dDJ*dD_dpw(outsideVolVars, DJ, dsw_dpw_outside);

        const Scalar factorSolute = useMoles ? 1.0/Ms : 1.0; // [kg/s] -> [mol/s]
        dI_dI[soluteEqIdx][soluteIdx] += factorSolute*dJ_dxI;
        dI_dI[soluteEqIdx][0] += factorSolute*dJ_dpI;
        if (interior)
        {
            dI_dJ[soluteEqIdx][soluteIdx] += factorSolute*dJ_dxJ;
            dI_dJ[soluteEqIdx][0] += factorSolute*dJ_dpJ;
        }

        if constexpr (useMoles) // total mole balance: J_w/Mw + J/Ms with J_w = -J
        {
            const Scalar factorTotal = 1.0/Ms - 1.0/Mw;
            dI_dI[conti0EqIdx][soluteIdx] += factorTotal*dJ_dxI;
            dI_dI[conti0EqIdx][0] += factorTotal*dJ_dpI;
            if (interior)
            {
                dI_dJ[conti0EqIdx][soluteIdx] += factorTotal*dJ_dxJ;
                dI_dJ[conti0EqIdx][0] += factorTotal*dJ_dpJ;
            }
        }
    }

    Implementation *asImp_()
    { return static_cast<Implementation *> (this); }

    const Implementation *asImp_() const
    { return static_cast<const Implementation *> (this); }
};

} // end namespace Dumux

#endif
