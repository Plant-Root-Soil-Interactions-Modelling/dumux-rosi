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

#ifndef DUMUX_COMPOSITIONAL_5C_LOCAL_RESIDUAL_HH
#define DUMUX_COMPOSITIONAL_5C_LOCAL_RESIDUAL_HH

#include <vector>
#include <type_traits>
#include <dumux/common/properties.hh>
#include <dumux/discretization/extrusion.hh>
#include <dumux/assembly/numeqanalytic.hh>
#include <dumux/discretization/cellcentered/tpfa/computetransmissibility.hh>
#include <dumux/material/fluidmatrixinteractions/diffusivitymillingtonquirk.hh>
#include <dumux/flux/referencesystemformulation.hh>

namespace Dumux {

namespace Detail5C {
//! true if the problem implements sorbedStorageDerivative(volVars, compIdx, dofIndex):
//! derivative of the sorbed amount b(x)*rho*x w.r.t. the mole fraction x
template<class Problem, class VolumeVariables, class = void>
struct HasSorbedStorageDerivative : std::false_type {};

template<class Problem, class VolumeVariables>
struct HasSorbedStorageDerivative<Problem, VolumeVariables,
    std::void_t<decltype(std::declval<const Problem&>().sorbedStorageDerivative(std::declval<const VolumeVariables&>(), 0, 0))>>
: std::true_type {};
} // end namespace Detail5C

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
	using FVGridGeometry = typename Problem::GridGeometry;
    using GridView = typename FVGridGeometry::GridView;
    using Element = typename GridView::template Codim<0>::Entity;
    using ElementVolumeVariables = typename GetPropType<TypeTag, Properties::GridVolumeVariables>::LocalView;
    using VolumeVariables = GetPropType<TypeTag, Properties::VolumeVariables>;
    using EnergyLocalResidual = GetPropType<TypeTag, Properties::EnergyLocalResidual>;
    using FluidSystem = GetPropType<TypeTag, Properties::FluidSystem>;
    using SolidSystem = GetPropType<TypeTag, Properties::SolidSystem>;
    using ModelTraits = GetPropType<TypeTag, Properties::ModelTraits>;
    using Indices = typename ModelTraits::Indices;

    static constexpr int numFluidPhases = ModelTraits::numFluidPhases();
    static constexpr int numFluidComponents = ModelTraits::numFluidComponents();
    static constexpr int numSolidComps =  ModelTraits::numSolidComponents();
    static constexpr int numInertSolidComps =  ModelTraits::numInertSolidComps();
    static constexpr int soilIdx =  SolidSystem::mainCompIdx;
    static constexpr bool useMoles = ModelTraits::useMoles();
	static constexpr int dimWorld = GridView::dimensionworld;
    static constexpr int dim = GridView::dimension;

    enum { conti0EqIdx = Indices::conti0EqIdx };

    //! The index of the component balance equation that gets replaced with the total mass balance
    static constexpr int replaceCompEqIdx = ModelTraits::replaceCompEqIdx();
    static constexpr bool useTotalMoleOrMassBalance = replaceCompEqIdx < numFluidComponents;

    //! number of equations with analytic derivatives (ModelTraits::numEqAnalytic(), otherwise 1 = water only)
    //! 1: water analytic, solutes and solid components numeric; numEq: all analytic (source derivatives still missing)
    static constexpr int numEqAnalytic = Detail::NumEqAnalytic<ModelTraits>::value;
    static_assert(numEqAnalytic == 1 || (numEqAnalytic == ModelTraits::numEq() && replaceCompEqIdx == conti0EqIdx),
                  "richards5c/localresidual.hh: analytic derivatives for the water only (numEqAnalytic = 1) or for all equations, with the total balance as equation 0");

    using EffectiveDiffusivityModel = GetPropType<TypeTag, Properties::EffectiveDiffusivityModel>;
    static constexpr bool isMillingtonQuirk = std::is_same_v<EffectiveDiffusivityModel, DiffusivityMillingtonQuirk<Scalar>>;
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
		double pos0 = 1.;
        if((dimWorld==1)&&(!problem.spatialParams().useExtrusion))//cylindrical model
		{
			pos0 = scv.center()[0];
		}
		// int comIdxinit = 1;
		// if(problem.diffMethod == 1){comIdxinit = 0;}
		
		auto storage = computeSolidStorage(problem, scv, volVars);//compute storage for solid phase

        const auto massOrMoleDensity = [](const auto& volVars, const int phaseIdx)
        { return useMoles ? volVars.molarDensity(phaseIdx) : volVars.density(phaseIdx); };

        const auto massOrMoleFraction= [](const auto& volVars, const int phaseIdx, const int compIdx)
        { return useMoles ? volVars.moleFraction(phaseIdx, compIdx) : volVars.massFraction(phaseIdx, compIdx); };
        // compute storage term of all components within all phases
        for (int phaseIdx = 0; phaseIdx < numFluidPhases; ++phaseIdx)
        {
            for (int compIdx = 0; compIdx < numFluidComponents; ++compIdx)
            {
            	auto eqIdx = conti0EqIdx + compIdx;
                if (eqIdx != replaceCompEqIdx) {
						int dofIndex = scv.dofIndex();
						Scalar b = problem.bufferPower(volVars, compIdx, dofIndex);
						
					// mol solute / m3 space
                    storage[eqIdx] += std::max(0.,//manually force it to remaine above 0.
                                        (volVars.porosity()*volVars.saturation(phaseIdx) //m3 liquide / m3 space
									  + b) // [-]
                                      * massOrMoleDensity(volVars, phaseIdx) // mol liquid / m3 liquid
                                      * massOrMoleFraction(volVars, phaseIdx, compIdx) 
									  * pos0);// mol solute / mol liquid 
									  
                }
            }

            if (useTotalMoleOrMassBalance) {//just for water phase
                storage[replaceCompEqIdx] += massOrMoleDensity(volVars, phaseIdx)
											* (volVars.porosity()*volVars.saturation(phaseIdx) 
											* pos0);
            }

            //! The energy storage in the fluid phase with index phaseIdx
            EnergyLocalResidual::fluidPhaseStorage(storage, scv, volVars, phaseIdx);
        }

        //! The energy storage in the solid matrix
        EnergyLocalResidual::solidPhaseStorage(storage, scv, volVars);

        return storage;
    }
	
	
    /*!
     * \brief Evaluates the amount of all conservation quantities
     *        (e.g. phase mass) within a sub-control volume.
     *
     * We consider the volume-average here (e.g. phase mass inside a
     * sub control volume divided by the volume). The volume is multiplied
     * onto it afterwards in the local residual of the respective spatial
     * discretization scheme.
     *
     * \param problem The problem (Initial/Boundary conditions...) to be solved
     * \param scv The sub-control volume of the finite volume grid
     * \param volVars The volume variables (primary/secondary variables) in the scv
     * \return Amount per volume of the conserved quantities
     */
    NumEqVector computeSolidStorage(const Problem& problem,
                               const SubControlVolume& scv,
                               const VolumeVariables& volVars) const
    {
		double pos0 = 1.;
        if((dimWorld==1)&&(!problem.spatialParams().useExtrusion))//cylindrical model
		{
			pos0 = scv.center()[0];
		}
		
        NumEqVector storage(0.0);
		if(numSolidComps > numInertSolidComps)
		{
                
			//soil mass or mol density (mol soil C / m3 soil)
		double massOrMoleDensity =  useMoles ? volVars.solidComponentMolarDensity(soilIdx) : volVars.solidComponentDensity(soilIdx);
			//component mole fraction (mol comp C/mol soil C)
        const auto massOrMoleFraction= [](const auto& volVars, const int compIdx)
        { double mOMF = useMoles ? volVars.solidMoleFraction(compIdx) : volVars.solidMassFraction(compIdx); return mOMF; };

			// compute storage term of all components within all fluid phases
			for (int sCompIdx = 0; sCompIdx < numSolidComps - numInertSolidComps; ++sCompIdx)
			{
				auto eqIdx = Indices::conti0EqIdx + numFluidComponents + sCompIdx ;
				// mol comp / m3 space
				storage[eqIdx] += std::max(0.,//manually force it to remaine above 0.
                                (1 - volVars.porosity())// m3 solide / m3 space
								* massOrMoleDensity	//mol solid / m3 solide
								* massOrMoleFraction(volVars, sCompIdx) // mol comp / mol solid
								* pos0); // mol comp / mol solid
								
               
			}
		}
		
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
     * \param elemFluxVarsCache The cache related to flux computation
     */
    NumEqVector computeFlux(const Problem& problem,
                            const Element& element,
                            const FVElementGeometry& fvGeometry,
                            const ElementVolumeVariables& elemVolVars,
                            const SubControlVolumeFace& scvf,
                            const ElementFluxVariablesCache& elemFluxVarsCache) const
    {
        // the diffusive fluxes below are used as [mol/s] (useMoles) or converted with the molar mass,
        // which is only correct for Fick's law with the molar averaged reference system (see model.hh)
        static_assert(FluxVariables::MolecularDiffusionType::referenceSystemFormulation() == ReferenceSystemFormulation::molarAveraged,
                      "richards5c/localresidual.hh: computeFlux assumes Fick's law with the molar averaged reference system");
		double pos0 = 1.;
		double scvf_area = 1.;
        if((dimWorld==1)&&(!problem.spatialParams().useExtrusion))//cylindrical model
		{
			pos0 = scvf.center()[0];
			scvf_area = 2 * M_PI * scvf.center()[0] * problem.segLength;//m2
		}
		
        FluxVariables fluxVars;
        fluxVars.init(problem, element, fvGeometry, elemVolVars, scvf, elemFluxVarsCache);
        // get upwind weights into local scope
        NumEqVector flux = computeSolidFlux();//(0.0);

		//default: use mass fraction => density == pure water density [kg/m^3]
        const auto massOrMoleDensity = [](const auto& volVars, const int phaseIdx)
        { return useMoles ? volVars.molarDensity(phaseIdx) : volVars.density(phaseIdx); };

        const auto massOrMoleFraction= [](const auto& volVars, const int phaseIdx, const int compIdx)
        { return useMoles ? volVars.moleFraction(phaseIdx, compIdx) : volVars.massFraction(phaseIdx, compIdx); };

        // advective fluxes
        for (int phaseIdx = 0; phaseIdx < numFluidPhases; ++phaseIdx)
        {
			// see @dumux/porousmediumflow/fluxvariables.hh (advectiveFlux())
			//see @dumux/flux/box/fickslaw.h (flux())
            auto diffusiveFluxes = fluxVars.molecularDiffusionFlux(phaseIdx) * pos0;
			
			
			
            for (int compIdx = 0; compIdx < numFluidComponents; ++compIdx)
            {
                // get equation index
                const auto eqIdx = conti0EqIdx + compIdx;

                // the physical quantities for which we perform upwinding * relative_permability / viscosity
				// relative_permability for the wetting phase of the medium implied by van Genuchten's parameterization.
				// [kg_h2o/m^3_h2o] * kg_a/kg_h2o * [-] / [Pa*s] = [kg_a/m^3_h2o] / [Pa*s]
				
                const auto upwindTerm = [&massOrMoleDensity, &massOrMoleFraction, phaseIdx, compIdx] (const auto& volVars)
                { 
					return massOrMoleDensity(volVars, phaseIdx) * massOrMoleFraction(volVars, phaseIdx, compIdx) * volVars.mobility(phaseIdx) ; 
				};
				

                if ((eqIdx != replaceCompEqIdx))//&&(compIdx != problem.mucilIdx))//&&(problem.doSoluteFlow))
				{
					
					// see @dumux/porousmediumflow/fluxvariables.hh (advectiveFlux())
					//see @dumux/flux/box/darcyslaw.h (flux())
					// gives upwindTerm() * Ks [m/s] * dp [Pa] ==> kg_a / s
                    flux[eqIdx] += fluxVars.advectiveFlux(phaseIdx, upwindTerm)*pos0; //
				}

                // diffusive fluxes (only for the component balances)
                if(eqIdx != replaceCompEqIdx)
				{
                    flux[eqIdx] += (( useMoles ? diffusiveFluxes[compIdx]
                                            : diffusiveFluxes[compIdx]*FluidSystem::molarMass(compIdx)));
				}
				
            }

            // // in case one balance is substituted by the total mole balance
            if (useTotalMoleOrMassBalance)//water phase
            {
                // the physical quantities for which we perform upwinding
                const auto upwindTerm = [&massOrMoleDensity, phaseIdx] (const auto& volVars)
                { return massOrMoleDensity(volVars, phaseIdx)*volVars.mobility(phaseIdx); };

                flux[replaceCompEqIdx] += fluxVars.advectiveFlux(phaseIdx, upwindTerm) * pos0; // ;

                for(int compIdx = 0; compIdx < numFluidComponents; ++compIdx)
                    flux[replaceCompEqIdx] += useMoles ? diffusiveFluxes[compIdx]
                                                       : diffusiveFluxes[compIdx]*FluidSystem::molarMass(compIdx);
            }

            //! Add advective phase energy fluxes. For isothermal model the contribution is zero.
            // EnergyLocalResidual::heatConvectionFlux(flux, fluxVars, phaseIdx);
        }

        //! Add diffusive energy fluxes. For isothermal model the contribution is zero.
        // EnergyLocalResidual::heatConductionFlux(flux, fluxVars);
		
			
		return flux;
    }


    NumEqVector computeSolidFlux() const
    {
        NumEqVector flux(0.0);
		if(numSolidComps > numInertSolidComps)
		{
			// compute storage term of all components within all fluid phases
			for (int sCompIdx = 0; sCompIdx < numSolidComps - numInertSolidComps; ++sCompIdx)
			{
				auto eqIdx = Indices::conti0EqIdx + numFluidComponents + sCompIdx ;
				flux[eqIdx] += 0.;
			}
		}
        return flux;
    }
	
    /*!
     * \brief Adds the storage derivative
     *
     * water:  S_w = rho*phi*Sw*pos0                                   (always)
     * solute: S_s = max(0, (phi*Sw + b(x))*rho*x*pos0)                (numEqAnalytic > 1)
     *         b(x)*rho*x = CSS1(C), C = rho*x: sorbed amount, its derivative is given by the problem (sorbedStorageDerivative)
     * solid:  S_k = max(0, (1-phi)*rhoSoil*max(0, x_k)*pos0)          (numEqAnalytic > 1)
     * at the clipping (x <= 0) the slope of the unclipped storage is used, to keep the diagonal entries nonzero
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
        static_assert(!FluidSystem::isCompressible(0),
                      "richards5c/localresidual.hh: Analytic Jacobian only supports incompressible fluids!");
		static_assert(useMoles,
                      "richards5c/localresidual.hh: need to use moles!");

        const Scalar pos0 = pos0Scv_(problem, scv); // radial factor of the cylindrical model (1 with extrusion)
        const auto volume_dt = Extrusion::volume(fvGeometry, scv)*curVolVars.extrusionFactor()/this->timeLoop().timeStepSize();
        const auto porosity = curVolVars.porosity();
        static const auto rho = useMoles ? curVolVars.molarDensity(0) : curVolVars.density(0);

        // partial derivative of storage term w.r.t. p_w
        // d(Sw*rho*phi*V/dt)/dpw = rho*phi*V/dt*dsw/dpw = rho*phi*V/dt*dsw/dpc*dpc/dpw = -rho*phi*V/dt*dsw/dpc
        const auto fluidMatrixInteraction = problem.spatialParams().fluidMatrixInteraction(element, scv, InvalidElemSol{});
        const auto dsw_dpw = -fluidMatrixInteraction.dsw_dpc(curVolVars.capillaryPressure());
        partialDerivatives[conti0EqIdx][0] += rho*porosity*volume_dt*dsw_dpw*pos0;

        if constexpr (numEqAnalytic > 1)
        {
            const auto sw = curVolVars.saturation(0);
            const int dofIndex = scv.dofIndex();

            // fluid solutes, primary variable = mole fraction x (pvIdx == eqIdx)
            for (int compIdx = 0; compIdx < numFluidComponents; ++compIdx)
            {
                const int eqIdx = conti0EqIdx + compIdx;
                if (eqIdx == replaceCompEqIdx)
                    continue;

                const Scalar x = curVolVars.moleFraction(0, compIdx);
                const Scalar b = problem.bufferPower(curVolVars, compIdx, dofIndex);
                if ((porosity*sw + b)*rho*x*pos0 <= 0.)
                {
                    // storage clipped to 0 in computeStorage: use the slope of the unclipped dissolved storage
                    // (as a forward difference would), otherwise the diagonal entry vanishes for x = 0
                    partialDerivatives[eqIdx][compIdx] += porosity*sw*rho*pos0*volume_dt;
                    continue;
                }

                // d(b(x)*rho*x)/dx: from the problem if available, otherwise b assumed constant
                Scalar dSorbed_dx = b*rho;
                if constexpr (Detail5C::HasSorbedStorageDerivative<Problem, VolumeVariables>::value)
                    dSorbed_dx = problem.sorbedStorageDerivative(curVolVars, compIdx, dofIndex);

                partialDerivatives[eqIdx][compIdx] += (porosity*sw*rho + dSorbed_dx)*pos0*volume_dt; // dS/dx
                partialDerivatives[eqIdx][0] += porosity*dsw_dpw*rho*x*pos0*volume_dt; // dS/dpw
            }

            // solid components, primary variable = solid mole fraction (clipped at 0 in updateNCSolidstate)
            if constexpr (numSolidComps > numInertSolidComps)
            {
                const Scalar rhoSoil = useMoles ? curVolVars.solidComponentMolarDensity(soilIdx) : curVolVars.solidComponentDensity(soilIdx);
                for (int sCompIdx = 0; sCompIdx < numSolidComps - numInertSolidComps; ++sCompIdx)
                {
                    const int eqIdx = conti0EqIdx + numFluidComponents + sCompIdx;
                    // the clipping at 0 (max(0, x)) is ignored: slope of the unclipped storage, as a forward difference would give
                    // at x = 0, otherwise the matrix is singular for a solid component that is 0 and has no source
                    partialDerivatives[eqIdx][eqIdx] += (1. - porosity)*rhoSoil*pos0*volume_dt;
                }
            }
        }
    }

    /*!
     * \brief Adds source derivatives
     *
     * \param partialDerivatives The partial derivatives
     * \param problem The problem
     * \param element The element
     * \param fvGeometry The finite volume element geometry
     * \param curVolVars The current volume variables
     * \param scv The sub control volume
     *
     * Forwarded to the problem (see Richards1P5CProblem::addSourceDerivatives): regularised water sink and,
     * if numEqAnalytic > 1, the reactions (decay, dynamic adsorption) of the solutes and solid components.
     * The problem adds - dq/dx * volume * extrusion (residual = storage + flux - source).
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
     * \brief Adds flux derivatives for cell-centered FVM using TPFA
     *
     * Water: derivative of the total (water) flux w.r.t. \f$p_w\f$.
     * Solutes (numEqAnalytic > 1): advection and diffusion, w.r.t. \f$p_w\f$ and the mole fraction.
     * The solid components have no flux.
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
        static_assert(!FluidSystem::isCompressible(0),
                      "richards5c/localresidual.hh: Analytic Jacobian only supports incompressible fluids!");
        static_assert(FluidSystem::viscosityIsConstant(0),
                      "richards5c/localresidual.hh: Analytic Jacobian only supports fluids with constant viscosity!");
		static_assert(useMoles,
                      "richards5c/localresidual.hh: need to use moles!");

        // get references to the two participating vol vars & parameters
        const auto insideScvIdx = scvf.insideScvIdx();
        const auto outsideScvIdx = scvf.outsideScvIdx();
        const auto outsideElement = fvGeometry.gridGeometry().element(outsideScvIdx);
        const auto& insideScv = fvGeometry.scv(insideScvIdx);
        const auto& outsideScv = fvGeometry.scv(outsideScvIdx);
        const auto& insideVolVars = curElemVolVars[insideScvIdx];
        const auto& outsideVolVars = curElemVolVars[outsideScvIdx];
        const Scalar pos0 = pos0Scvf_(problem, scvf); // radial factor of the cylindrical model (1 with extrusion)

        // some quantities to be reused (rho & mu are constant and thus equal for all cells)
        static const auto rho = useMoles ? insideVolVars.molarDensity(0) : insideVolVars.density(0);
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
        const auto insideSw = insideVolVars.saturation(0);
        const auto outsideSw = outsideVolVars.saturation(0);
        const auto insidePc = insideVolVars.capillaryPressure();
        const auto outsidePc = outsideVolVars.capillaryPressure();
        const auto dkrw_dsw_inside = insideFluidMatrixInteraction.dkrw_dsw(insideSw);
        const auto dkrw_dsw_outside = outsideFluidMatrixInteraction.dkrw_dsw(outsideSw);
        const auto dsw_dpw_inside = -insideFluidMatrixInteraction.dsw_dpc(insidePc);
        const auto dsw_dpw_outside = -outsideFluidMatrixInteraction.dsw_dpc(outsidePc);

        // the transmissibility
        const auto tij = elemFluxVarsCache[scvf].advectionTij();

        // get references to the two participating derivative matrices
        auto& dI_dI = derivativeMatrices[insideScvIdx];
        auto& dI_dJ = derivativeMatrices[outsideScvIdx];

        // partial derivative of the wetting phase flux w.r.t. pw
        dI_dI[conti0EqIdx][0] += (tij*upwindTerm + rho_mu*flux*insideWeight*dkrw_dsw_inside*dsw_dpw_inside)*pos0;
        dI_dJ[conti0EqIdx][0] += (-tij*upwindTerm + rho_mu*flux*outsideWeight*dkrw_dsw_outside*dsw_dpw_outside)*pos0;

        // solute fluxes (advection and diffusion)
        if constexpr (numEqAnalytic > 1)
            addSoluteFluxDerivatives_(dI_dI, dI_dJ, /*interior*/true, fvGeometry, insideVolVars, outsideVolVars,
                                      insideScv, outsideScv, scvf, pos0, flux, insideWeight, outsideWeight, tij,
                                      dsw_dpw_inside, dsw_dpw_outside, dkrw_dsw_inside, dkrw_dsw_outside);
    }

    /*!
     * \brief Adds cell-centered Dirichlet flux derivatives
     *
     * Water: derivative of the total (water) flux w.r.t. \f$p_w\f$.
     * Solutes (numEqAnalytic > 1): advection and diffusion, the outside (Dirichlet) values are fixed.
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
        static_assert(!FluidSystem::isCompressible(0),
                      "richards5c/localresidual.hh: Analytic Jacobian only supports incompressible fluids!");
        static_assert(FluidSystem::viscosityIsConstant(0),
                      "richards5c/localresidual.hh: Analytic Jacobian only supports fluids with constant viscosity!");
		static_assert(useMoles, "richards5c/localresidual.hh: need to use moles!");

        // get references to the two participating vol vars & parameters
        const auto insideScvIdx = scvf.insideScvIdx();
        const auto& insideScv = fvGeometry.scv(insideScvIdx);
        const auto& insideVolVars = curElemVolVars[insideScvIdx];
        const auto& outsideVolVars = curElemVolVars[scvf.outsideScvIdx()];
        const auto insideFluidMatrixInteraction = problem.spatialParams().fluidMatrixInteraction(element, insideScv, InvalidElemSol{});
        const Scalar pos0 = pos0Scvf_(problem, scvf); // radial factor of the cylindrical model (1 with extrusion)

        // some quantities to be reused (rho & mu are constant and thus equal for all cells)
        static const auto rho =  useMoles ? insideVolVars.molarDensity(0) : insideVolVars.density(0);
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
        const auto insideSw = insideVolVars.saturation(0);
        const auto insidePc = insideVolVars.capillaryPressure();
        const auto dkrw_dsw_inside = insideFluidMatrixInteraction.dkrw_dsw(insideSw);
        const auto dsw_dpw_inside = -insideFluidMatrixInteraction.dsw_dpc(insidePc);

        // the transmissibility
        const auto tij = elemFluxVarsCache[scvf].advectionTij();

        // partial derivative of the wetting phase flux w.r.t. pw
        derivativeMatrices[insideScvIdx][conti0EqIdx][0] += (tij*upwindTerm + rho_mu*flux*insideWeight*dkrw_dsw_inside*dsw_dpw_inside)*pos0;

        // solute fluxes (advection and diffusion), the outside (Dirichlet) values are fixed
        if constexpr (numEqAnalytic > 1)
            addSoluteFluxDerivatives_(derivativeMatrices[insideScvIdx], derivativeMatrices[insideScvIdx], /*interior*/false,
                                      fvGeometry, insideVolVars, outsideVolVars, insideScv, insideScv, scvf, pos0,
                                      flux, insideWeight, outsideWeight, tij,
                                      dsw_dpw_inside, 0.0, dkrw_dsw_inside, 0.0);
    }

    /*!
     * \brief Adds Robin flux derivatives (solution dependent Neumann boundary conditions), forwarded to the problem
     *
     * The problem has to provide the derivatives of its neumann() fluxes,
     * for the water and, if numEqAnalytic > 1, for the solutes.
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

    //! radial factor of the cylindrical model without extrusion (same as in computeStorage), otherwise 1
    static Scalar pos0Scv_(const Problem& problem, const SubControlVolume& scv)
    { return ((dimWorld == 1) && (!problem.spatialParams().useExtrusion)) ? scv.center()[0] : 1.; }

    //! radial factor of the cylindrical model without extrusion (same as in computeFlux), otherwise 1
    static Scalar pos0Scvf_(const Problem& problem, const SubControlVolumeFace& scvf)
    { return ((dimWorld == 1) && (!problem.spatialParams().useExtrusion)) ? scvf.center()[0] : 1.; }

    /*!
     * \brief Adds the derivatives of the solute fluxes over scvf (CC-TPFA) to the residual of the inside scv,
     *        w.r.t. the inside primary variables (dI_dI) and, for interior faces, the outside ones (dI_dJ)
     *
     * for each fluid solute (primary variable = mole fraction x, pvIdx == eqIdx):
     * advection: F = q * rho * (wI*xI*lambdaI + wJ*xJ*lambdaJ) * pos0, q = tij*(pI - pJ) + gravity (Darcy flux without mobility)
     * diffusion: J = rho * tD * (xI - xJ) * pos0, Fick's law (molar averaged) with mole fractions,
     *            tD = area * ti*tj/(ti + tj) (interior) or area * ti (Dirichlet), ti = gI * D_eff,I
     *            total mole balance: the diffusive fluxes sum up to 0 (molar averaged), no contribution
     * rho (molar density) and mu are constant
     */
    template<class Block>
    void addSoluteFluxDerivatives_(Block& dI_dI, Block& dI_dJ, const bool interior,
                                   const FVElementGeometry& fvGeometry,
                                   const VolumeVariables& insideVolVars, const VolumeVariables& outsideVolVars,
                                   const SubControlVolume& insideScv, const SubControlVolume& outsideScv,
                                   const SubControlVolumeFace& scvf, const Scalar pos0,
                                   const Scalar flux, const Scalar insideWeight, const Scalar outsideWeight, const Scalar advectionTij,
                                   const Scalar dsw_dpw_inside, const Scalar dsw_dpw_outside,
                                   const Scalar dkrw_dsw_inside, const Scalar dkrw_dsw_outside) const
    {
        static_assert(FluxVariables::MolecularDiffusionType::referenceSystemFormulation() == ReferenceSystemFormulation::molarAveraged,
                      "richards5c/localresidual.hh: analytic solute derivatives assume Fick's law with the molar averaged reference system");
        static const Scalar rho = insideVolVars.molarDensity(0);
        static const Scalar mu = insideVolVars.viscosity(0);
        const Scalar lambdaI = insideVolVars.mobility(0);
        const Scalar lambdaJ = outsideVolVars.mobility(0);
        const Scalar rhoFace = 0.5*(insideVolVars.molarDensity(0) + outsideVolVars.molarDensity(0)); // same as in Fick's law

        // geometric part of the diffusion transmissibility (same as the TPFA Fick's law, which is linear in D)
        const Scalar area = Extrusion::area(fvGeometry, scvf);
        const Scalar gI = computeTpfaTransmissibility(fvGeometry, scvf, insideScv, Scalar(1.0), insideVolVars.extrusionFactor());
        Scalar gJ = 0.0;
        if (interior)
        {
            if constexpr (dim == dimWorld)
                gJ = -1.0*computeTpfaTransmissibility(fvGeometry, scvf, outsideScv, Scalar(1.0), outsideVolVars.extrusionFactor());
            else
                gJ = computeTpfaTransmissibility(fvGeometry, fvGeometry.flipScvf(scvf.index()), outsideScv, Scalar(1.0), outsideVolVars.extrusionFactor());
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

        for (int compIdx = 0; compIdx < numFluidComponents; ++compIdx)
        {
            const int eqIdx = conti0EqIdx + compIdx;
            if (eqIdx == replaceCompEqIdx)
                continue;
            const int pvIdx = compIdx;

            /*
             * advection
             */
            const Scalar xI = insideVolVars.moleFraction(0, compIdx);
            const Scalar xJ = outsideVolVars.moleFraction(0, compIdx);
            const Scalar upwindTermS = rho*(insideWeight*xI*lambdaI + outsideWeight*xJ*lambdaJ);

            dI_dI[eqIdx][0] += (advectionTij*upwindTermS + flux*insideWeight*rho*xI/mu*dkrw_dsw_inside*dsw_dpw_inside)*pos0;
            dI_dI[eqIdx][pvIdx] += flux*insideWeight*rho*lambdaI*pos0;
            if (interior)
            {
                dI_dJ[eqIdx][0] += (-advectionTij*upwindTermS + flux*outsideWeight*rho*xJ/mu*dkrw_dsw_outside*dsw_dpw_outside)*pos0;
                dI_dJ[eqIdx][pvIdx] += flux*outsideWeight*rho*lambdaJ*pos0;
            }

            /*
             * diffusion
             */
            const Scalar DI = insideVolVars.effectiveDiffusionCoefficient(0, FluidSystem::getMainComponent(0), compIdx);
            const Scalar DJ = outsideVolVars.effectiveDiffusionCoefficient(0, FluidSystem::getMainComponent(0), compIdx);

            // transmissibility tD and its derivatives w.r.t. the effective diffusion coefficients
            Scalar tD = 0.0, dtD_dDI = 0.0, dtD_dDJ = 0.0;
            if (!interior)
            {
                tD = area*gI*DI;
                dtD_dDI = area*gI;
            }
            else
            {
                const Scalar ti = gI*DI;
                const Scalar tj = gJ*DJ;
                if (ti*tj > 0.0)
                {
                    tD = area*ti*tj/(ti + tj);
                    dtD_dDI = area*tj*tj/((ti + tj)*(ti + tj))*gI;
                    dtD_dDJ = area*ti*ti/((ti + tj)*(ti + tj))*gJ;
                }
            }

            // dJ w.r.t. the primary variables
            const Scalar dJ_dxI = rhoFace*tD*pos0;
            const Scalar dJ_dpI = rhoFace*(xI - xJ)*dtD_dDI*dD_dpw(insideVolVars, DI, dsw_dpw_inside)*pos0;
            dI_dI[eqIdx][pvIdx] += dJ_dxI;
            dI_dI[eqIdx][0] += dJ_dpI;
            if (interior)
            {
                const Scalar dJ_dxJ = -rhoFace*tD*pos0;
                const Scalar dJ_dpJ = rhoFace*(xI - xJ)*dtD_dDJ*dD_dpw(outsideVolVars, DJ, dsw_dpw_outside)*pos0;
                dI_dJ[eqIdx][pvIdx] += dJ_dxJ;
                dI_dJ[eqIdx][0] += dJ_dpJ;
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
