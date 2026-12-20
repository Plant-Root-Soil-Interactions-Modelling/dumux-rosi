// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
#ifndef RICHARDS1P2C_PROBLEM_HH
#define RICHARDS1P2C_PROBLEM_HH


#include <dumux/porousmediumflow/problem.hh> // base class
#include <dumux/common/boundarytypes.hh>
#include <dumux/common/numeqvector.hh>
#include <dumux/discretization/method.hh>
#include <dumux/assembly/numeqanalytic.hh>
#include <dumux/material/fluidmatrixinteractions/diffusivitymillingtonquirk.hh>

#include "../soil_richards/richardsparams.hh"

namespace Dumux {

/*!
 * RichardsProblem:
 * Uses Dumux as an easy to use Richards equation solver,
 * where most parameters can be set dynamically
 */
template <class TypeTag>
class Richards1P2CProblem : public PorousMediumFlowProblem<TypeTag>
{
public:

    using ParentType = PorousMediumFlowProblem<TypeTag>;

	// exports, used by the binding
	using Grid = GetPropType<TypeTag, Properties::Grid>;
																	   
	using GridGeometry = GetPropType<TypeTag, Properties::GridGeometry>;
	using SolutionVector = GetPropType<TypeTag, Properties::SolutionVector>;
	using GridVariables = GetPropType<TypeTag, Properties::GridVariables>;
	using FluxVariables = GetPropType<TypeTag, Properties::FluxVariables>;

	// other
	using GridView = typename GridGeometry::GridView;
	using PrimaryVariables = GetPropType<TypeTag, Properties::PrimaryVariables>;
																		 
	using NumEqVector = typename Dumux::NumEqVector<PrimaryVariables>;
	using FVElementGeometry = typename GridGeometry::LocalView;
	using SubControlVolume = typename GridGeometry::SubControlVolume;
	using SubControlVolumeFace = typename GridGeometry::SubControlVolumeFace;
	using VolumeVariables = GetPropType<TypeTag, Properties::VolumeVariables>;
	//using ElementVolumeVariables = typename GetPropType<TypeTag, Properties::GridVolumeVariables>::LocalView;
    using ElementVolumeVariables = typename GridVariables::GridVolumeVariables::LocalView;
    using ElementFluxVariablesCache = typename GridVariables::GridFluxVariablesCache::LocalView;

	using Scalar = GetPropType<TypeTag, Properties::Scalar>;
	using Indices = typename GetPropType<TypeTag, Properties::ModelTraits>::Indices;
	using Element = typename GridView::template Codim<0>::Entity;
	using GlobalPosition = typename Element::Geometry::GlobalCoordinate;

																													   
	using PcKrSwCurve = Dumux::FluidMatrix::VanGenuchtenDefault<Scalar>;
	// VanGenuchtenNoReg<double>  // both of type TwoPMaterialLaw // using MaterialLaw = typename GetPropType<TypeTag, Properties::SpatialParams>::MaterialLaw;
	using BasicParams = typename PcKrSwCurve::BasicParams;
    using EffToAbsParams = typename PcKrSwCurve::EffToAbsParams;
    using RegularizationParams = typename PcKrSwCurve::RegularizationParams;

	using BoundaryTypes = Dumux::BoundaryTypes<PrimaryVariables::size()>;

	using PointSource = GetPropType<TypeTag, Properties::PointSource>;
	using CouplingManager= GetPropType<TypeTag, Properties::CouplingManager>;
	using FluidSystem = GetPropType<TypeTag, Properties::FluidSystem>;
	using EffectiveDiffusivityModel = GetPropType<TypeTag, Properties::EffectiveDiffusivityModel>;
	using ModelTraits = GetPropType<TypeTag, Properties::ModelTraits>;   
	static constexpr bool isBox = GridGeometry::discMethod == DiscretizationMethods::box;
    static constexpr bool useMoles = ModelTraits::useMoles();
    static constexpr int numFluidComps = ModelTraits::numFluidComponents();
    static constexpr int numEqAnalytic_ = Detail::NumEqAnalytic<ModelTraits>::value; // equations with analytic derivatives
    static constexpr bool isMillingtonQuirk_ = std::is_same_v<EffectiveDiffusivityModel, DiffusivityMillingtonQuirk<Scalar>>;


	enum {		
    pressureIdx = Indices::pressureIdx, // index of primary variables
		h2OIdx = 0, // fluid index
		soluteIdx = 1, // solute index
		conti0EqIdx = Indices::conti0EqIdx, // indices of the equations
		transportEqIdx = 1,

		dimWorld = GridView::dimensionworld,

		
	};

	enum BCTypes {
		constantPressure = 1,
		constantConcentration = 1,
		constantFlux = 2,
		constantFluxCyl = 3,
		atmospheric = 4,
		FixedFlux = 4,
		freeDrainage = 5,
		outflow = 6,
		linear = 7,
		michaelisMenten = 8,
		managed = 9,
		advectiveflow = 10,
		dummyDirichlet = 11
	};

	enum GridParameterIndex {
		materialLayerNumber = 0
	};

	/*!
	 * \brief Constructor: constructed in the main file
	 */
	Richards1P2CProblem(std::shared_ptr<const GridGeometry> fvGridGeometry)
	: PorousMediumFlowProblem<TypeTag>(fvGridGeometry) {

		gravityOn_ = Dumux::getParam<bool>("Problem.EnableGravity", true);

		verbose = Dumux::getParam<int>("Problem.Verbose", verbose);
		k_dz = Dumux::getParam<Scalar>("Problem.Factor_dz", k_dz);

		source_.resize(2); // 2 equations (currently hard coded, where can I get the value?)
		source_[0] = nullptr;
		source_[1] = nullptr;

		// BC
		bcTopType_ = getParam<int>("Soil.BC.Top.Type");
		bcBotType_ = getParam<int>("Soil.BC.Bot.Type");
		bcTopValues_.push_back(getParam<Scalar>("Soil.BC.Top.Value",0.));
		bcBotValues_.push_back(getParam<Scalar>("Soil.BC.Bot.Value",0.));

		// Component
		bcSTopType_[0] = getParam<int>("Soil.BC.Top.SType", outflow);
		bcSBotType_[0] = getParam<int>("Soil.BC.Bot.SType", outflow);
		// concentration [g/cm3 water] or [mol/cm3 water], or flux [g/(cm2 day)] or [mol/(cm2 day)], depending on SType
		bcSTopValue_[0] = getParam<Scalar>("Soil.BC.Top.CValue", 0.);
		bcSBotValue_[0] = getParam<Scalar>("Soil.BC.Bot.CValue", 0.);

		criticalPressure_ = getParam<double>("Soil.CriticalPressure", -1.e4); // cm
		criticalPressure_ = getParam<double>("Climate.CriticalPressure", criticalPressure_); // cm

		// Precipitation & Evaporation, and solute input
		if (bcTopType_==atmospheric) {
			precipitation_ = InputFileFunction("Climate", "Precipitation", "Time", 0.); // cm/day (day)
			precipitation_.setVariableScale(1./(24.*60.*60.)); // s -> day
			if(useMoles){
				precipitation_.setFunctionScale(rho_molar/(24.*60.*60.)/100); // cm/day) -> mol/(m²*s)
			} else {
				precipitation_.setFunctionScale(rho_/(24.*60.*60.)/100); // cm/day -> kg/(m²*s)
			}
		}
        if (bcSTopType_[0]==managed) {
            soluteInput_ = InputFileFunction("Managed", "Input", "Time", 0.); // cm/day (day)
            soluteInput_.setVariableScale(1./(24.*60.*60.)); // s -> day
			if(useMoles){
				soluteInput_.setFunctionScale(10000./(24.*60.*60.)); // mol/(cm2 day) -> mol/(m²*s)
			}else{
				soluteInput_.setFunctionScale(10./(24.*60.*60.)); // g/(cm2 day) -> kg/(m²*s)
			}
//            for (int i=0; i<27; i++) {
//                std::cout << soluteInput_.f(i*0.333*24.*60.*60.) << "\n";
//            }
        }
		//FixedFlux Data for the bottom
		if (bcBotType_==FixedFlux) {
			bottomflux_ = InputFileFunction("Bottom", "Waterflux", "Time", 0.); // cm/day (day)
			bottomflux_.setVariableScale(1./(24.*60.*60.)); // s -> day
			// bottomflux_.setFunctionScale(1.e3/(24.*60.*60.)/100); // cm/day -> kg/(m²*s)
			if(useMoles){
				bottomflux_.setFunctionScale(rho_molar/(24.*60.*60.)/100); // cm/day) -> mol/(m²*s)
			} else {
				bottomflux_.setFunctionScale(rho_/(24.*60.*60.)/100); // cm/day -> kg/(m²*s)
			}
			
		}
		if (bcSBotType_[0]==managed) {
            bottomfluxS_ = InputFileFunction("ManagedBottom", "Input", "Time", 0.); // cm/day (day)
            bottomfluxS_.setVariableScale(1./(24.*60.*60.)); // s -> day
			if(useMoles){
				bottomfluxS_.setFunctionScale(10000./(24.*60.*60.)); // mol/(cm2 day) -> mol/(m²*s)
			}else{
				bottomfluxS_.setFunctionScale(10./(24.*60.*60.)); // g/(cm2 day) -> kg/(m²*s)
			}
//            for (int i=0; i<27; i++) {
//                std::cout << soluteInput_.f(i*0.333*24.*60.*60.) << "\n";
//            }
        }
		// IC
		initialSoilP_ = InputFileFunction("Soil.IC", "P", "Z", 0., this->spatialParams().layerIFF()); // [cm]([m]) pressure head, conversions hard coded
		initialSoilC_ = InputFileFunction("Soil.IC", "C", "CZ", 0., this->spatialParams().layerIFF()); // kg/m2
//		for (int i=0; i<100; i++) {
//		    std::cout << initialSoilC_.f(-i*0.02) << "\n";
//		}

		// Uptake params
        if(useMoles){
            vMax_ =  getParam<Scalar>("RootSystem.Uptake.Vmax", 6.2e-11/(10./24./3600.))/24./3600.*1e4; //  [mol cm-2 day-1] -> [mol m-2 s-1]
            km_ = getParam<Scalar>("RootSystem.Uptake.Km", 3.1e-9 /1000. )*1e6;  // [mol cm-3] -> [mol m-3]
        }else{
            vMax_ =  getParam<Scalar>("RootSystem.Uptake.Vmax", 6.2e-11/(10./24./3600.))/24./3600.*1e1; //  [g cm-2 day-1] -> [kg m-2 s-1]
            km_ = getParam<Scalar>("RootSystem.Uptake.Km", 3.1e-9 /1000. )*1e3;  // [g cm-3] -> [kg m-3]
        }
		sigma_ = getParam<Scalar>("RootSystem.Uptake.ActiveTransport", 0.); // 1 for active transport, 0 for passive
		// passive uptake A*(P*(Cs-Cr) + epsilon*Jw*C): membrane permeability P and advection factor epsilon (defaults 0: no passive uptake)
		permeability_ = getParam<Scalar>("RootSystem.Uptake.Permeability", 0.)/100./24./3600.; // [cm/day] -> [m/s]
		advectionFactor_ = getParam<Scalar>("RootSystem.Uptake.AdvectionFactor", 0.); // epsilon [1]
		kLin_ = getParam<Scalar>("RootSystem.Uptake.kLin", 0.)/100./24./3600.; // [cm day-1] -> [m s-1], same for mol and g
		
		// Buffer power
		b_ = getParam<Scalar>("Component.BufferPower", 0.);
		freundlichN_ = getParam<Scalar>("Component.FreundlichN", 0.);
		freundlichK_ = getParam<Scalar>("Component.FreundlichK", 0.);
		bulkDensity_ = getParam<Scalar>("Soil.BulkDensity", 1.4)*1.e3; // dry bulk density [g/cm3] -> [kg/m3], default: typical mineral soil
		freundlichCMin_ = getParam<Scalar>("Component.FreundlichCMin", 0.)*1.e3; // [g/cm3] -> [kg/m3], below: linear isotherm (b = b(cMin)), 0: none

		// Output
		std::string filestr = this->name() + ".csv"; // output file
		// myfile_.open(filestr.c_str());
            if(verbose >= 1)
            {
            std::cout << "Richards1P2CProblem constructed: bcTopType " << bcTopType_ << ", " << bcTopValues_.at(0) << "; bcBotType "
                    <<  bcBotType_ << ", " << bcBotValues_.at(0)  << " bcSTopType " << bcSTopType_[0] << "; bcSBotType " << bcSBotType_[0]
                    << ", gravitation " << gravityOn_ <<", Critical pressure "
                    << criticalPressure_ << "\n" << "Sorption:" << "buffer power "<< b_ << ", Freundlich " << freundlichK_ << ", " <<
                    freundlichN_ << ", bulk density " << bulkDensity_ << " kg/m3\n" << std::flush;
            }
            
            
        smoothEpsRel = getParam<Scalar>("Problem.smoothEpsRel", smoothEpsRel);
        auto kc_ = getParam<std::vector<Scalar>>("Soil.VanGenuchten.Ks");
        auto kc = kc_.at(0)/100./24./3600.; 

        rhoW = useMoles ? rho_molar : rho_;
        smoothEps = smoothEpsRel * rhoW * kc;
        }

	/**
	 * \brief Eventually, closes output file
	 */
	~Richards1P2CProblem() {
		// std::cout << "closing file \n";
		// myfile_.close();
	}

	/*!
	 * \brief Temperature [K] within a finite volume. This problem assumes a temperature of 10 degrees Celsius.
	 *
	 * called EnergyVolumeVariablesImplementation::updateTemperature(...) in porousmediumflow/nonisothermal/volumevariables.hh,
	 * included by porousmediumflow/volumevariables.hh,
	 *
	 * todo this makes very little sense for isothermal!
	 *
	 * overwrites PorousMediumFlowProblem::temperature (compiles without, throws exception of base class)
	 */
	Scalar temperature() const {
		return 273.15 + 10; // -> 10°C
	}

	/*!
	 * \brief Reference pressure [Pa] of the non-wetting. This problem assumes a constant reference pressure of 1 bar.
	 *
	 * called by porousmediumflow/richards/volumevariables.hh
	 */
	Scalar nonWettingReferencePressure() const {
		return pRef_;
	}
	Scalar nonwettingReferencePressure() const {
		return nonWettingReferencePressure();
	}

	/**
	 * The buffer power for a scv for a volVar (linear in this implementation), equals $\rho_b K_d$ in Eqn (4) in phosphate draft
	 *
	 * used by my the modified localresidual.hh (see dumux-rosi/dumux/porousmediumflow/compositional)
	 */
	Scalar bufferPower(const SubControlVolume& scv, const VolumeVariables& volVars, int compIdx = 0) const {
		if (b_>0.) {
			return b_;
		} else {
			if (freundlichK_==0.) {
				return 0.;
			}
			if (volVars.massFraction(h2OIdx, compIdx) <= 0) {
				return 0.;
			} else {
                Scalar c = volVars.massFraction(h2OIdx, compIdx)*volVars.density(h2OIdx); // mass concentration
                c = std::max(c, freundlichCMin_); // for n < 1, b ~ c^(n-1) is unbounded at c -> 0: linear isotherm below cMin
                return bulkDensity_*freundlichK_*std::pow(c*1e3, freundlichN_)*1e-6/c; // [kg/m3]*[mg/kg]*1e-6 = [kg/m3], divided by c [kg/m3]: dimensionless; c*1e3 = [mg/l]
			}
		}
	}

	/**
	 * Derivative of the buffer power w.r.t. the solute mass fraction X (for the analytic Jacobian)
	 * linear sorption (constant b): 0
	 * Freundlich: b = rho_b*K*(1e3*c)^n*1e-6/c, c = X*rho  =>  b ~ X^(n-1)  =>  db/dX = (n-1)*b/X
	 *
	 * used by the modified localresidual.hh (see dumux-rosi/dumux/porousmediumflow/compositional)
	 
	 NB: For Freundlich with n < 1, the derivative becomes very large as X approaches 0, and b drops to 0 at X <= 0. 
	 Newton may struggle near zero concentration, but the numeric Jacobian has the same behaviour.
	 */
	Scalar bufferPowerDerivative(const SubControlVolume& scv, const VolumeVariables& volVars, int compIdx = 0) const {
		if ((b_>0.) || (freundlichK_==0.)) {
			return 0.;
		}
		const Scalar X = volVars.massFraction(h2OIdx, compIdx);
		if ((X <= 0) || (X*volVars.density(h2OIdx) < freundlichCMin_)) { // b = 0 or b = b(cMin): constant
			return 0.;
		}
		return (freundlichN_ - 1.)*bufferPower(scv, volVars, compIdx)/X;
	}

	/*!
	 * \copydoc FVProblem::initial
	 *
	 * called by FVProblem::applyInitialSolution(...)
	 */
	template<class Entity>
	PrimaryVariables initial(const Entity& entity) const {
		auto eIdx = this->gridGeometry().elementMapper().index(entity);
		Scalar z = entity.geometry().center()[dimWorld - 1];
		PrimaryVariables v(0.0);
		v[pressureIdx] = toPa_(initialSoilP_.f(z,eIdx));
		v[soluteIdx] = initialSoilC_.f(z,eIdx);
		return v;
	}

	/*!
	 * @copydoc FVProblem::boundaryTypesAtPos
	 *
	 * discretization dependent, e.g. called by BoxElementBoundaryTypes::boundaryTypes(...)
	 * when?
	 * either all BC use dirichlet, and then we can implement the real dirichlet BC
	 * or we have a mixed case. Then we need to use teh neumann pseudo-dirichlet setup
	 */
	BoundaryTypes boundaryTypesAtPos(const GlobalPosition &globalPos) const {
		BoundaryTypes bcTypes;
		bcTypes.setAllNeumann();

		bool waterDirichlet = false;
		bool soluteDirichlet = false;
		if (onUpperBoundary_(globalPos)) { // top or outer bc
			waterDirichlet  = (bcTopType_ == constantPressure);
			soluteDirichlet = (bcSTopType_[0] == constantConcentration);
		} else if (onLowerBoundary_(globalPos)) { // bot or inner bc
			waterDirichlet  = (bcBotType_ == constantPressure);
			soluteDirichlet = (bcSBotType_[0] == constantConcentration);
		}

		if (waterDirichlet && soluteDirichlet) { // pure Dirichlet face
			bcTypes.setDirichlet(pressureIdx, conti0EqIdx);
			bcTypes.setDirichlet(soluteIdx, transportEqIdx);
		}
		return bcTypes;
	}

    /*!
     * \copydoc FVProblem::dirichletAtPos
     *
     * dirchlet(...) is called by the local assembler, e.g. BoxLocalAssembler::evalDirichletBoundaries
     */
    PrimaryVariables dirichletAtPos(const GlobalPosition &globalPos) const {
        PrimaryVariables values;
        if (onUpperBoundary_(globalPos)) { // top bc
            switch (bcTopType_) {
            case constantPressure: values[pressureIdx] = toPa_(bcTopValues_[0]); break;
            default: DUNE_THROW(Dune::InvalidStateException, "Top boundary type Dirichlet: unknown boundary type");
            }
            switch (bcSTopType_[0]) {
            case constantConcentration: values[soluteIdx] = bcSTopValue_[0]*concUnitConversion_/rhoW; break; // [kg/m3] or [mol/m3] -> mass or mole fraction
            default: DUNE_THROW(Dune::InvalidStateException, "Top boundary type Dirichlet: unknown boundary type");
            }
        } else if (onLowerBoundary_(globalPos)) { // bot bc
            switch (bcBotType_) {
            case constantPressure: values[pressureIdx] = toPa_(bcBotValues_[0]); break;
            default: DUNE_THROW(Dune::InvalidStateException, "Bottom boundary type Dirichlet: unknown boundary type");
            }
            switch (bcSBotType_[0]) {
            case constantConcentration: values[soluteIdx] = bcSBotValue_[0]*concUnitConversion_/rhoW; break; // [kg/m3] or [mol/m3] -> mass or mole fraction
            default: DUNE_THROW(Dune::InvalidStateException, "Bottom boundary type Dirichlet: unknown boundary type");
            }
        }
        // values.setState(Indices::bothPhases); /// <--?????
        return values;
    }

	PcKrSwCurve materialLaw(const Element& element) const {
	    const BasicParams& basicParams = this->spatialParams().basicParams(element);
	    const EffToAbsParams& effToAbsParams = this->spatialParams().effToAbsParams(element);
	    const RegularizationParams& regularizationParams = this->spatialParams().regularizationParams(element);
	    return PcKrSwCurve(basicParams, effToAbsParams, regularizationParams);
	}


template<class PartialDerivativeMatrices>
void addRobinFluxDerivatives(PartialDerivativeMatrices& derivativeMatrices,
                              const Element& element,
                              const FVElementGeometry& fvGeometry,
                              const ElementVolumeVariables& curElemVolVars,
                              const ElementFluxVariablesCache& elemFluxVarsCache,
                              const SubControlVolumeFace& scvf) const
{

    const auto insideScvIdx = scvf.insideScvIdx();
    const auto& insideScv = fvGeometry.scv(insideScvIdx);
    const auto& volVars = curElemVolVars[insideScvIdx];

    // constant conductivity term (K, rho, mu all constant -> no derivative)
    const Scalar kc = volVars.permeability() * volVars.density(h2OIdx) * g_ / volVars.viscosity(h2OIdx);

    // pressure head and its (constant) derivative w.r.t. pw
    const Scalar h = volVars.pressureHead(0); //toHead_(volVars.pressure(0));
    const Scalar dh_dpw = 100. / rho_ / g_;

    // saturation-related derivatives, same pattern as addFluxDerivatives
    const auto fluidMatrixInteraction = this->spatialParams().fluidMatrixInteraction(element, insideScv, InvalidElemSol{});
    const auto sw  = volVars.saturation(h2OIdx); // correct? or is this swe?
    const auto pc  = volVars.capillaryPressure();
    PcKrSwCurve materialLaw_ = materialLaw(element);
    const Scalar krw = materialLaw_.krw(sw); //volVars.relativePermeability(h2OIdx);
    const auto dkrw_dsw = fluidMatrixInteraction.dkrw_dsw(sw);
    const auto dsw_dpw = -fluidMatrixInteraction.dsw_dpc(pc);
    const Scalar dkrw_dpw = dkrw_dsw * dsw_dpw;

    // geometric / BC quantities - must match neumann() exactly
    GlobalPosition ePos = element.geometry().center();
    GlobalPosition pos = scvf.center();
    const Scalar dz =100 * k_dz * std::fabs(ePos[dimWorld - 1] - pos[dimWorld - 1]); //2 *// m->cm /* same boundary distance used in neumann() */;
    
    // static const auto rhoW = useMoles ? volVars.molarDensity(h2OIdx) : volVars.density(h2OIdx) ;
    double cm2m = 1./100. ; //[m/cm]
	const Scalar unitConversion = cm2m; //something else needed? 
    // same scaling as the Neumann flux in CCLocalResidual::evalFlux: extrusion factor at the face (e.g. root surface),
    // not at the cell centre (volVars.extrusionFactor() is the volume factor)
    const Scalar area = scvf.area() * this->spatialParams().extrusionFactorAtPos(scvf.center());
    // pos0 = 1 for the analytic models (extrusion), therefore no pos0 below

    const auto smoothPositivePart = [](const Scalar x, const Scalar eps) -> Scalar { // same as in neumann()
                        const Scalar y = x / eps;
                        if (y <= -1.0) return 0.0;
                        if (y >= 1.0) return x;
                        return (-y * y * y * y / 16.0 + 3.0 * y * y / 8.0 + y / 2.0 + 3.0 / 16.0) * eps;
                        };
    const auto smoothPositivePartDerivative = [](const Scalar x) -> Scalar { // x = (scaled) argument / eps
                        if (x <= -1.0) {return 0.0;};
                        if (x >= 1.0) {return 1.0;};
                        return -x*x*x / 4.0 + 3.0*x / 4.0 + 0.5;
                        };

    const bool upper = onUpperBoundary_(pos);
    const bool lower = (!upper) && onLowerBoundary_(pos);
    if (!(upper || lower)) {
        return;
    }

    /*
     * WATER: flux f [kg m-2 s-1] or [mol m-2 s-1], same as in neumann(), and df/dpw
     */
    const int bcType = upper ? bcTopType_ : bcBotType_;
    Scalar f = 0.;
    Scalar dfdpw = 0.;
    if ((upper && ((bcType == constantFlux) || (bcType == constantFluxCyl) || (bcType == atmospheric))) ||
        (lower && ((bcType == constantFlux) || (bcType == constantFluxCyl) || (bcType == FixedFlux)))) {
        // prescribed flux, limited by the maximal in- or outflow
        if (upper && (bcType == atmospheric)) {
            f = -precipitation_.f(time_);
        } else if (lower && (bcType == FixedFlux)) {
            f = bottomflux_.f(time_);
        } else {
            const Scalar value = upper ? bcTopValues_[pressureIdx] : bcBotValues_[pressureIdx];
            f = -value * rhoW / (24. * 60. * 60.) * unitConversion;
        }

        if (f < 0) // inflow, f = max(f, imax)
        {
            const Scalar imax = rhoW * kc * ((h - 0.) / dz - gravityOn_) ;
            const Scalar dimax_dpw = rhoW * kc / dz * dh_dpw;
            if (smoothEps <= 0.0)
            {
                // sharp: derivative of std::max(f, imax)
                dfdpw = (imax > f) ? dimax_dpw : 0.0;
                f = std::max(f, imax);
            }
            else
            {
                // derivative of smoothMax(prescribedFlux, imax)
                // prescribedFlux does not depend on pw, therefore only imax contributes.
                const Scalar dSmooth_dD = smoothPositivePartDerivative((f - imax) / smoothEps);
                dfdpw = (1.0 - dSmooth_dD) * dimax_dpw;
                f = imax + smoothPositivePart(f - imax, smoothEps);
            }
        }
        else // outflow, f = min(f, omax)
        {
            const Scalar A = (h - criticalPressure_) / dz - gravityOn_;
            const Scalar omax = rhoW * krw * kc * A;
            const Scalar domax_dpw = rhoW * kc * (dkrw_dpw * A + krw / dz * dh_dpw);
            if (smoothEps <= 0.0)
            {
                // sharp: derivative of std::min(f, omax)
                dfdpw = (omax < f) ? domax_dpw : 0.0;
                f = std::min(f, omax);
            }
            else
            {
                const Scalar dSmooth_dD = smoothPositivePartDerivative((f - omax) / smoothEps);
                dfdpw = dSmooth_dD * domax_dpw;
                f = f - smoothPositivePart(f - omax, smoothEps);
            }
        }
    } else if ((bcType == constantPressure) || (bcType == dummyDirichlet)) { // Robin (pseudo-Dirichlet)
        // same as in neumann(): krw is upwinded
        const Scalar hBC = upper ? bcTopValues_[0] : bcBotValues_[0];
        const Scalar A = (h - hBC) / dz - gravityOn_;
        f = rhoW * kc * A; // > 0: outflow, < 0: inflow
        if (f < 0) // inflow: krw at hBC (constant), f = rhoW * kc * krwBC * A
        {
            const Scalar krwBC = materialLaw_.krw(materialLaw_.sw(pRef_ - toPa_(hBC)));
            f *= krwBC;
            dfdpw = rhoW * kc * krwBC / dz * dh_dpw;
        }
        else // outflow: krw of the cell, f = rhoW * kc * krw * A
        {
            f *= krw;
            dfdpw = rhoW * kc * (dkrw_dpw * A + krw / dz * dh_dpw);
        }
    } else if (bcType == freeDrainage) {
        f = krw * kc * rhoW;
        dfdpw = rhoW * kc * dkrw_dpw; // df/dpw = rhoW * kc * dkrw/dpw
    }
    derivativeMatrices[insideScvIdx][conti0EqIdx][pressureIdx] += dfdpw * area;

    /*
     * SOLUTE: flux F [kg m-2 s-1] or [mol m-2 s-1], same as in neumann(), and dF/dX, dF/dpw
     * only if the solute rows are assembled analytically too (ModelTraits::numEqAnalytic() > 1), otherwise
     * the numeric solute derivatives of the Mixed assembler would be added twice
     */
    if constexpr (numEqAnalytic_ > 1) {
        const int sType = upper ? bcSTopType_[0] : bcSBotType_[0];
        const Scalar X = useMoles ? volVars.moleFraction(0, soluteIdx) : volVars.massFraction(0, soluteIdx);
        Scalar dFdX = 0.;
        Scalar dFdpw = 0.;
        switch (sType) {
        case constantConcentration:
        case dummyDirichlet: { // F = de * (X*rhoW - C) / dzS + f * X
            // same distance as in neumann() [m], k_dz is only used at the top for constantConcentration
            const Scalar dist = std::fabs(ePos[dimWorld - 1] - pos[dimWorld - 1]);
            const Scalar dzS = (upper && (sType == constantConcentration)) ? k_dz * dist : dist;
            const Scalar de = volVars.effectiveDiffusionCoefficient(conti0EqIdx, soluteIdx, 0);
            // de depends on pw via the water content: Millington-Quirk de ~ Sw^(10/3) => d(de)/dpw = 10/3 * de/Sw * dSw/dpw
            Scalar dde_dpw = 0.;
            if constexpr (isMillingtonQuirk_) {
                if (sw > 0.) {
                    dde_dpw = 10. / 3. * de / sw * dsw_dpw;
                }
            }
            const Scalar C = (upper ? bcSTopValue_[0] : bcSBotValue_[0]) * concUnitConversion_;
            // diffusion
            dFdX = de * rhoW / dzS;
            dFdpw = dde_dpw * (X * rhoW - C) / dzS;
            // advection, upwinded as in neumann()
            if (f < 0) { // inflow: boundary concentration (constant), F = f * C / rhoW
                dFdpw += dfdpw * C / rhoW;
            } else { // outflow: cell concentration, F = f * X
                dFdX += f;
                dFdpw += dfdpw * X;
            }
            break;
        }
        case outflow: { // F = f * X
            dFdX = f;
            dFdpw = dfdpw * X;
            break;
        }
        case advectiveflow: { // F = f * max(X, 0)
            if (X > 0.) {
                dFdX = f;
                dFdpw = dfdpw * X;
            }
            break;
        }
        case linear: { // F = kLin * X * rhoW
            dFdX = kLin_ * rhoW;
            break;
        }
        case michaelisMenten: { // F = vMax * c / (km + c), c = max(X, 0) * rhoW
            if (X > 0.) {
                const Scalar c = X * rhoW;
                dFdX = vMax_ * km_ * rhoW / ((km_ + c) * (km_ + c));
            }
            break;
        }
        default: // constantFlux, constantFluxCyl, managed: prescribed, independent of the solution
            break;
        }
        auto& dI_dI = derivativeMatrices[insideScvIdx];
        dI_dI[transportEqIdx][soluteIdx] += dFdX * area;
        dI_dI[transportEqIdx][pressureIdx] += dFdpw * area;
    }
}
	/*!
	 * \copydoc FVProblem::neumann // [kg/(m²*s)]
	 *
	 * called by BoxLocalResidual::evalFlux,
	 * negative = influx, mass flux in \f$ [ kg / (m^2 \cdot s)] \f$
	 */
	NumEqVector neumann(const Element& element,
			const FVElementGeometry& fvGeometry,
			const ElementVolumeVariables& elemVolVars,
			const ElementFluxVariablesCache&  fluxCache,
			const SubControlVolumeFace& scvf) const {

		NumEqVector flux;
		GlobalPosition pos = scvf.center();
		auto& volVars = elemVolVars[scvf.insideScvIdx()];
		double pos0 = 1;
		if((dimWorld == 1)&&(!this->spatialParams().useExtrusion)){
			pos0 = pos[0]; 
		}

    // static const auto rhoW = useMoles ? volVars.molarDensity(h2OIdx) : volVars.density(h2OIdx) ;
		/*
		 *  WATER
		 */
		double f = 0.; // return value [kg m-2 s-1)] or [mol m-2 s-1)]
		if ( onUpperBoundary_(pos) || onLowerBoundary_(pos) ) {

			Scalar s = volVars.saturation(0);
			const Scalar kc = volVars.permeability() * volVars.density(h2OIdx) * g_ / volVars.viscosity(h2OIdx);
			PcKrSwCurve materialLaw_ = materialLaw(element);
			Scalar p = materialLaw_.pc(s) + pRef_;//TODO still works? params, 
			Scalar h = volVars.pressureHead(0); // todo why minus -pc?
			GlobalPosition ePos = element.geometry().center();
            // distance between center of inner cell and root surface * empirical factor (k_dz)
			Scalar dz = 100 * k_dz * std::fabs(ePos[dimWorld - 1] - pos[dimWorld - 1]); // m->cm
			Scalar krw = materialLaw_.krw(s);//TODO still works? params, 
            
            
			double cm2m = 1./100. ; //[m/cm]
			double unitConversion = cm2m; //something else needed? 
            const Scalar smoothEps_local = smoothEps; 
            const auto smoothPositivePart = [smoothEps_local](Scalar x) -> Scalar { 
                        x /= smoothEps_local;
                        if (x <= -1.0) return 0.0;
                        if (x >= 1.0) return x * smoothEps_local; 
                        return (-x * x * x * x / 16.0 + 3.0 * x * x / 8.0 + x / 2.0 + 3.0 / 16.0) * smoothEps_local;
                        };

			if (onUpperBoundary_(pos)) { // top bc
				switch (bcTopType_) {
                case constantFluxCyl: { // with switch for maximum in- or outflow
					f = -bcTopValues_[pressureIdx]*rhoW/(24.*60.*60.) * unitConversion; // cm/day -> kg/(m²*s) or mol/(m²*s)
					if (f < 0) { // inflow
						Scalar imax = rhoW * kc * ((h - 0.) / dz - gravityOn_); // maximal inflow
                        if(verbose >= 2)
                        {
                            std::cout << "onUpperBoundary_constantFlux f "<<f<<" imax "<<imax<<std::endl;
                        }
                        if (smoothEps <= 0.0)
                        {
                            f = std::max(f, imax);
                        }else{
                            f = imax + smoothPositivePart( f - imax);
                        }
					} else { // outflow
                    // mol/m2/s = mol/m3 * m/s * - * (cm -cm )/cm
						Scalar omax = rhoW * krw * kc * ((h - criticalPressure_) / dz - gravityOn_); // maximal outflow (evaporation)
                        if(verbose >= 2)
                        {
                            std::cout << "onUpperBoundary_constantFlux f "<<f<<" omax "<<omax<<std::endl;
                        }
						if (smoothEps <= 0.0)
                        {
                            f = std::min(f, omax);
                        }else{
                            f = f - smoothPositivePart( f - omax);
                        }
					}
                    f *= pos0;
					break;
				}
				case constantFlux: { // with switch for maximum in- or outflow
					f = -bcTopValues_[pressureIdx]*rhoW/(24.*60.*60.) * unitConversion; // cm/day -> kg/(m²*s) or mol/(m²*s)
					if (f < 0) { // inflow
						Scalar imax = rhoW * kc * ((h - 0.) / dz - gravityOn_); // maximal inflow
                        if(verbose >= 2)
                        {
                            std::cout << "onUpperBoundary_constantFlux f "<<f<<" imax "<<imax<<std::endl;
                        }
                        if (smoothEps <= 0.0)
                        {
                            f = std::max(f, imax);
                        }else{
                            f = imax + smoothPositivePart( f - imax);
                        }
					} else { // outflow
                    // mol/m2/s = mol/m3 * m/s * - * (cm -cm )/cm
						Scalar omax = rhoW * krw * kc * ((h - criticalPressure_) / dz - gravityOn_); // maximal outflow (evaporation)
                        if(verbose >= 2)
                        {
                            std::cout << "onUpperBoundary_constantFlux f "<<f<<" omax "<<omax<<std::endl;
                        }
						if (smoothEps <= 0.0)
                        {
                            f = std::min(f, omax);
                        }else{
                            f = f - smoothPositivePart( f - omax);
                        }
					}
                    f *= pos0;
					break;
				}
				
				case atmospheric: { // atmospheric boundary condition (with surface run-off) // TODO needs testing & improvement
					Scalar prec = -precipitation_.f(time_);
					if (prec < 0) { // precipitation
						Scalar imax = rhoW * kc * ((h - 0.) / dz - gravityOn_); // maximal infiltration
						
                        if (smoothEps <= 0.0)
                        {
                            f = std::max(prec, imax);
                        }else{
                            f = imax + smoothPositivePart( prec - imax);
                        }
					} else { // evaporation
						Scalar omax = rhoW * krw * kc * ((h - criticalPressure_) / dz - gravityOn_); // maximal evaporation
						
						
						if (smoothEps <= 0.0)
                        {
                            f = std::min(prec, omax);
                        }else{
                            f = prec - smoothPositivePart( prec - omax);
                        }
					}
                        f *= pos0;
					break;
				}
                case constantPressure: {
                    // Robin (pseudo-Dirichlet): same as a TPFA Dirichlet face, krw is upwinded
                    const Scalar hBC = bcTopValues_[0];
                    f = rhoW * kc * ((h - hBC) / dz - gravityOn_); // > 0: outflow, < 0: inflow
                    if (f < 0) { // inflow: water comes from the boundary, use krw at hBC
                        const Scalar krwBC = materialLaw_.krw(materialLaw_.sw(pRef_ - toPa_(hBC)));
                        f *= krwBC;
                        if(verbose >= 2)
                        {
                            std::cout << "onUpperBoundary_constantPressure inflow f "<<f<<" krwBC "<<krwBC<<std::endl;
                        }
                    } else { // outflow: water comes from the cell, use krw of the cell
                        f *= krw;
                        if(verbose >= 2)
                        {
                            std::cout << "onUpperBoundary_constantPressure outflow f "<<f<<" krw "<<krw<<std::endl;
                        }
                    }
                    f *= pos0;
                    break;
                }
				case dummyDirichlet: {
                    // Robin (pseudo-Dirichlet): same as a TPFA Dirichlet face, krw is upwinded
                    const Scalar hBC = bcTopValues_[0];
                    f = rhoW * kc * ((h - hBC) / dz - gravityOn_); // > 0: outflow, < 0: inflow
                    if (f < 0) { // inflow: water comes from the boundary, use krw at hBC
                        const Scalar krwBC = materialLaw_.krw(materialLaw_.sw(pRef_ - toPa_(hBC)));
                        f *= krwBC;
                        if(verbose >= 2)
                        {
                            std::cout << "onUpperBoundary_constantPressure inflow f "<<f<<" krwBC "<<krwBC<<std::endl;
                        }
                    } else { // outflow: water comes from the cell, use krw of the cell
                        f *= krw;
                        if(verbose >= 2)
                        {
                            std::cout << "onUpperBoundary_constantPressure outflow f "<<f<<" krw "<<krw<<std::endl;
                        }
                    }
                    f *= pos0;
                    break;
                }
				case freeDrainage: {
					f = krw * kc * rhoW * pos0; // * 1 [m]
					break;
				}
				default: DUNE_THROW(Dune::InvalidStateException, "Top boundary type Neumann (water) unknown type: "+std::to_string(bcTopType_));
				}
			} else if (onLowerBoundary_(pos)) { // bot bc
				switch (bcBotType_) {
                
                case constantPressure: {
                    // Robin (pseudo-Dirichlet): same as a TPFA Dirichlet face, krw is upwinded
                    const Scalar hBC = bcBotValues_[0];
                    f = rhoW * kc * ((h - hBC) / dz - gravityOn_); // > 0: outflow, < 0: inflow
                    if (f < 0) { // inflow: water comes from the boundary, use krw at hBC
                        const Scalar krwBC = materialLaw_.krw(materialLaw_.sw(pRef_ - toPa_(hBC)));
                        f *= krwBC;
                        if(verbose >= 2)
                        {
                            std::cout << "onLowerBoundary_constantPressure inflow f "<<f<<" krwBC "<<krwBC<<std::endl;
                        }
                    } else { // outflow: water comes from the cell, use krw of the cell
                        f *= krw;
                        if(verbose >= 2)
                        {
                            std::cout << "onLowerBoundary_constantPressure outflow f "<<f<<" krw "<<krw<<std::endl;
                        }
                    }
                    f *= pos0;
//                    Scalar omax = rhoW * krw * kc * ((h - criticalPressure_) / dz - gravityOn_); // maximal outflow (evaporation)
//                    f = std::min(f, omax);
                    break;
                }
				case dummyDirichlet: {
                    // Robin (pseudo-Dirichlet): same as a TPFA Dirichlet face, krw is upwinded
                    const Scalar hBC = bcBotValues_[0];
                    f = rhoW * kc * ((h - hBC) / dz - gravityOn_); // > 0: outflow, < 0: inflow
                    if (f < 0) { // inflow: water comes from the boundary, use krw at hBC
                        const Scalar krwBC = materialLaw_.krw(materialLaw_.sw(pRef_ - toPa_(hBC)));
                        f *= krwBC;
                        if(verbose >= 2)
                        {
                            std::cout << "onLowerBoundary_constantPressure inflow f "<<f<<" krwBC "<<krwBC<<std::endl;
                        }
                    } else { // outflow: water comes from the cell, use krw of the cell
                        f *= krw;
                        if(verbose >= 2)
                        {
                            std::cout << "onLowerBoundary_constantPressure outflow f "<<f<<" krw "<<krw<<std::endl;
                        }
                    }
                    f *= pos0;
                    break;
                }
                  case constantFlux: { // bottom, with switch for maximum in- or outflow
                        f = -bcBotValues_[pressureIdx]*rhoW/(24.*60.*60.) * unitConversion;
                        if (f < 0) { // inflow
                            Scalar imax = rhoW * kc * ((h - 0.) / dz - gravityOn_);
                            if(verbose >= 2)
                        {
                            std::cout << "onLowerBoundary_constantFlux f "<<f<<" imax "<<imax<< " verbose "<<verbose << " (verbose >= 1) "<< (verbose >= 1)<<std::endl;
                        }
                            if (smoothEps <= 0.0)
                            {
                                f = std::max(f, imax);
                            } else {
                                f = imax + smoothPositivePart(f - imax);
                            }
                        } else { // outflow
                            Scalar omax = rhoW * krw * kc * ((h - criticalPressure_) / dz - gravityOn_);
                             if(verbose >= 2)
                        {
                            std::cout << "onLowerBoundary_constantFlux f "<<f<<" omax "<<omax<<std::endl;
                        }
                            if (smoothEps <= 0.0)
                            {
                                f = std::min(f, omax);
                            } else {
                                f = f - smoothPositivePart(f - omax);
                            }
                        }
                        f *= pos0;
                        break;
                    }
				
                  case constantFluxCyl: { // bottom, with switch for maximum in- or outflow
                        f = -bcBotValues_[pressureIdx]*rhoW/(24.*60.*60.) * unitConversion;
                        if (f < 0) { // inflow
                            Scalar imax = rhoW * kc * ((h - 0.) / dz - gravityOn_);
                            if(verbose >= 2)
                        {
                            std::cout << "onLowerBoundary_constantFlux f "<<f<<" imax "<<imax<< " verbose "<<verbose << " (verbose >= 1) "<< (verbose >= 1)<<std::endl;
                        }
                            if (smoothEps <= 0.0)
                            {
                                f = std::max(f, imax);
                            } else {
                                f = imax + smoothPositivePart(f - imax);
                            }
                        } else { // outflow
                            Scalar omax = rhoW * krw * kc * ((h - criticalPressure_) / dz - gravityOn_);
                             if(verbose >= 2)
                        {
                            std::cout << "onLowerBoundary_constantFlux f "<<f<<" omax "<<omax<<std::endl;
                        }
                            if (smoothEps <= 0.0)
                            {
                                f = std::min(f, omax);
                            } else {
                                f = f - smoothPositivePart(f - omax);
                            }
                        }
                        f *= pos0;
                        break;
                    }
				case FixedFlux: { // FixedFlux boundary condition (with surface run-off) // TODO needs testing & improvement
					Scalar inflow = bottomflux_.f(time_);
					if (inflow < 0) { // inflow
						Scalar imax = rhoW * kc * ((h - 0.) / dz - gravityOn_); // maximal infiltration
					
						if (smoothEps <= 0.0)
						{
							f = std::max(inflow, imax);
						} else {
							f = imax + smoothPositivePart(inflow - imax);
						}
					} else { // outflow
						Scalar omax = rhoW * krw * kc * ((h - criticalPressure_) / dz - gravityOn_); // maximal outflow
						
                            if (smoothEps <= 0.0)
                            {
                                f = std::min(inflow, omax);
                            } else {
                                f = inflow - smoothPositivePart(inflow - omax);
                            }
					}
                        f *= pos0;
					break;
				}
				case freeDrainage: {
					f = krw * kc * rhoW * pos0; // * 1 [m]
					break;
				}
				default: DUNE_THROW(Dune::InvalidStateException, "Bottom boundary type Neumann (water) unknown: "+std::to_string(bcBotType_));
				}
			}
		}
		flux[conti0EqIdx] = f;

		/*
		 * SOLUTE
		 */
		double g2kg = 1./1000. ;
		double m2_2_cm2 = 10000;
		double unitConversion = useMoles ? m2_2_cm2 : m2_2_cm2 * g2kg;
        Scalar massOrMolFraction = useMoles? volVars.moleFraction(0, soluteIdx) : volVars.massFraction(0, soluteIdx);
		if (onUpperBoundary_(pos)) { // top bc Solute
			switch (bcSTopType_[0]) {
			case constantConcentration: {
				GlobalPosition ePos = element.geometry().center();
				Scalar dz = k_dz * std::fabs(ePos[dimWorld - 1] - pos[dimWorld - 1]);
                //static const Scalar d = getParam<Scalar>("Component.LiquidDiffusionCoefficient"); // m2 / s
				//Scalar porosity = this->spatialParams().porosity(element);
				Scalar de = volVars.effectiveDiffusionCoefficient(conti0EqIdx,soluteIdx,0);
				// advection upwinded: outflow (f > 0) carries the cell concentration, inflow (f < 0) the boundary concentration
				const Scalar xUp = (f < 0) ? bcSTopValue_[0]*concUnitConversion_/rhoW : massOrMolFraction;
				flux[transportEqIdx] = de * (massOrMolFraction*rhoW-bcSTopValue_[0]*concUnitConversion_) / dz  * pos0 + f * xUp;
				break;

			}
			case constantFlux: {
				flux[transportEqIdx] = -bcSTopValue_[0]/(24.*60.*60.)* unitConversion * pos0; // cm/day -> kg/(m²*s)
				break;
			}
			case constantFluxCyl: {
                flux[transportEqIdx] = -bcSTopValue_[0]* unitConversion /(24.*60.*60.)*pos0; // cm/day -> kg/(m²*s)
                break;
			}
			case outflow: {
				// std::cout << "f " << f << ", "  << volVars.massFraction(0, soluteIdx) << "=" << f*volVars.massFraction(0, soluteIdx) << "\n";
				flux[transportEqIdx] = f * massOrMolFraction;//pos0 already in f
				break;
			}
			case linear: {
				flux[transportEqIdx] = kLin_ * massOrMolFraction*rhoW * pos0;
				if(verbose >= 1)
                        {
                            std::cout << "onLowerBoundary_linear f "
                            <<flux[transportEqIdx]
                            <<" massOrMolFraction "<<massOrMolFraction
                            << " rhoW "<<rhoW << " vMax_ "<< vMax_<< " pos0 "<< pos0  <<std::endl;
                        }
				break;
			}
			case michaelisMenten: {
				flux[transportEqIdx] = vMax_ * (std::max(massOrMolFraction,0.)*rhoW)/(km_ + std::max(massOrMolFraction,0.)*rhoW) * pos0;
					// [mol m-2 s-1] * [mols / molw] * [molw/m3] / ([mol m-3] + [mols / molw] * [molw/m3])
					if(verbose >= 1)
                        {
                            std::cout << "onUpperBoundary_michaelisMenten f "
                            <<flux[transportEqIdx]
                            <<" massOrMolFraction "<<massOrMolFraction
                            << " rhoW "<<rhoW << " km_ "<< km_<< " pos0 "<< pos0 <<std::endl;
                        }
				break;
			}
            case managed: {
                Scalar input = soluteInput_.f(time_);
                flux[transportEqIdx] = input * pos0;
                break;
            }
			case advectiveflow:{
				// [molw] * [mols / molw]
				//flux[transportEqIdx] = flux[h2OIdx] * std::max(volVars.massFraction(0, soluteIdx),0.)*pos0;
				flux[transportEqIdx] = flux[h2OIdx] * std::max(massOrMolFraction,0.);
				break;
		    }
			case dummyDirichlet:{
				GlobalPosition ePos = element.geometry().center();
				Scalar dz = std::fabs(ePos[dimWorld - 1] - pos[dimWorld - 1]);
				Scalar de = volVars.effectiveDiffusionCoefficient(conti0EqIdx,soluteIdx,0);
				// advection upwinded: outflow (f > 0) carries the cell concentration, inflow (f < 0) the boundary concentration
				const Scalar xUp = (f < 0) ? bcSTopValue_[0]*concUnitConversion_/rhoW : massOrMolFraction;
				flux[transportEqIdx] = de * (massOrMolFraction*rhoW-bcSTopValue_[0]*concUnitConversion_) / dz * pos0 + f * xUp;
				break;
		    }
			default:
				DUNE_THROW(Dune::InvalidStateException, "Top boundary type Neumann (solute) unknown: "+std::to_string(bcSTopType_[0]));
			}
		} else if (onLowerBoundary_(pos)) { // bot bc Solute
			switch (bcSBotType_[0]) {
			case constantConcentration: {
				GlobalPosition ePos = element.geometry().center();
				Scalar dz = std::fabs(ePos[dimWorld - 1] - pos[dimWorld - 1]);
                //static const Scalar d = getParam<Scalar>("Component.LiquidDiffusionCoefficient"); // m2 / s
				//Scalar porosity = this->spatialParams().porosity(element);
				Scalar de = volVars.effectiveDiffusionCoefficient(conti0EqIdx,soluteIdx,0);
				// advection upwinded: outflow (f > 0) carries the cell concentration, inflow (f < 0) the boundary concentration
				const Scalar xUp = (f < 0) ? bcSBotValue_[0]*concUnitConversion_/rhoW : massOrMolFraction;
				flux[transportEqIdx] =de * (massOrMolFraction*rhoW-bcSBotValue_[0]*concUnitConversion_) / dz  * pos0 + f * xUp;
				// std::cout << d*1.e9 << ", "<< de*1.e9 << ", " << volVars.massFraction(0, soluteIdx) << ", " << bcSBotValue_ << ", " << flux[transportEqIdx]*1.e9  << "\n";
				break;
			}
			case constantFlux: {
				flux[transportEqIdx] = -bcSBotValue_[0]* unitConversion /(24.*60.*60.) * pos0; // cm/day -> kg/(m²*s)
					if(verbose >= 1)
                        {
                            std::cout << "onLowerBoundary_constantFlux f "
                            <<flux[transportEqIdx]
                            <<" massOrMolFraction "<<massOrMolFraction
                            << " rhoW "<<rhoW << " bcSBotValue_[0] "<< bcSBotValue_[0] 
                            << " unitconversion " << unitConversion
                            << " pos0 "<< pos0  <<std::endl;
                        }
				break;
			}
            case constantFluxCyl: {
                flux[transportEqIdx] = -bcSBotValue_[0]* unitConversion /(24.*60.*60.)*pos0; // cm/day -> kg/(m²*s)
                break;
            }
			case outflow: {
				// std::cout << "f " << f*1.e6 << ", "  << volVars.massFraction(0, soluteIdx) << "=" << f*volVars.massFraction(0, soluteIdx) << "\n";
				flux[transportEqIdx] = f * massOrMolFraction;
				break;
			}
			case linear: {
				flux[transportEqIdx] = kLin_ * massOrMolFraction*rhoW * pos0;
				if(verbose >= 1)
                        {
                            std::cout << "onLowerBoundary_linear f "
                            <<flux[transportEqIdx]
                            <<" massOrMolFraction "<<massOrMolFraction
                            << " rhoW "<<rhoW << " vMax_ "<< vMax_<< " pos0 "<< pos0  <<std::endl;
                        }
				break;
			}
			case michaelisMenten: {
				flux[transportEqIdx] = vMax_ * (std::max(massOrMolFraction,0.)*rhoW)/(km_ + std::max(massOrMolFraction,0.)*rhoW) * pos0;
					if(verbose >= 1)
                        {
                            std::cout << "onLowerBoundary_michaelisMenten f "
                            <<flux[transportEqIdx]
                            <<" massOrMolFraction "<<massOrMolFraction
                            << " rhoW "<<rhoW << " km_ "<< km_<< " pos0 "<< pos0  <<std::endl;
                        }
				break;
			}
			case managed: {
                Scalar input = bottomfluxS_.f(time_);
                flux[transportEqIdx] = input * pos0;
                break;
            }
			case advectiveflow:{
				// [molw] * [mols / molw]
				flux[transportEqIdx] = flux[h2OIdx] * std::max(massOrMolFraction,0.);
				break;
		    }
			case dummyDirichlet: {
				GlobalPosition ePos = element.geometry().center();
				Scalar dz = std::fabs(ePos[dimWorld - 1] - pos[dimWorld - 1]);
				Scalar de = volVars.effectiveDiffusionCoefficient(conti0EqIdx,soluteIdx,0);
				// advection upwinded: outflow (f > 0) carries the cell concentration, inflow (f < 0) the boundary concentration
				const Scalar xUp = (f < 0) ? bcSBotValue_[0]*concUnitConversion_/rhoW : massOrMolFraction;
				flux[transportEqIdx] =de * (massOrMolFraction*rhoW-bcSBotValue_[0]*concUnitConversion_) / dz * pos0 + f * xUp;
				break;
			}
			default: DUNE_THROW(Dune::InvalidStateException, "Bottom boundary type Neumann (solute): unknown error");
			}
		} else {
			flux[transportEqIdx] = 0.;
		}

		return flux;
	}



	/*!
	 * \copydoc FVProblem::source
	 *
	 * called by FVLocalResidual:computeSource(...)
	 *
     * E.g. for the mass balance that would be a mass rate in \f$ [ kg / (m^3 \cdot s)] \f
     */
	NumEqVector source(const Element &element, const FVElementGeometry& fvGeometry, const ElementVolumeVariables& elemVolVars,
			const SubControlVolume &scv) const {

		GlobalPosition pos = scv.center();
		double pos0 = 1.; 
        double svc_volume = scv.volume();
        int dofIndex = scv.dofIndex();
		if (dimWorld == 1)
		{
			// to do for next update
            // svc_volume = getCellVolumesCyl(dofIndex);//with 1d model, need to evaluate manually the volume of the cell.
			if(!this->spatialParams().useExtrusion){
				pos0 = pos[0];
			}
		}
		auto eIdx = this->spatialParams().gridGeometry().elementMapper().index(element);
		double h = 0.;
		if (source_[h2OIdx] != nullptr) {
			h = source_[h2OIdx]->at(eIdx)/svc_volume * pos0;
		}
		double s = 0.;
		if (source_[soluteIdx] != nullptr) {
			s = source_[soluteIdx]->at(eIdx)/svc_volume * pos0;
		}
		return NumEqVector({ h, s });
	}

	/*!
	 * \brief Applies a vector of point sources. The point sources
	 *        are possibly solution dependent.
	 *
	 * \param pointSources A vector of Dumux::PointSource s that contain
              source values for all phases and space positions.
	 *
	 * For this method, the \a values method of the point source
	 * has to return the absolute mass rate in kg/s. Positive values mean
	 * that mass is created, negative ones mean that it vanishes.
	 */
	template<class PointSource>
	void addPointSources(std::vector<PointSource>& pointSources) const {
		if (couplingManager_!=nullptr) {
			pointSources = couplingManager_->bulkPointSources();
		}
	}

	/*!
	 * \brief Evaluate the point sources (added by addPointSources) TODO
	 *        for all phases within a given sub-control-volume.
	 *
	 * This is the method for the case where the point source is
	 * solution dependent and requires some quantities that
	 * are specific to the fully-implicit method.
	 *
	 * For this method, the \a values() method of the point sources returns
	 * the absolute rate mass generated or annihilate in kg/s. Positive values mean
	 * that mass is created, negative ones mean that it vanishes.
	 */
	template<class ElementVolumeVariables>
	void pointSource(PointSource& source,
			const Element &element,
			const FVElementGeometry& fvGeometry,
			const ElementVolumeVariables& elemVolVars,
			const SubControlVolume &scv) const {

		PrimaryVariables sourceValue(0.);

		if (couplingManager_!=nullptr) { // compute source at every integration point
			// must be the exact negative of the root side (Roots1P2CProblem::pointSource in roots_1pnc/rootsproblem_1p2c.hh)
			const Scalar soilP = couplingManager_->bulkPriVars(source.id())[pressureIdx];
			const Scalar tipP = couplingManager_->lowDimPriVars(source.id())[pressureIdx];
			const auto& spatialParams = couplingManager_->problem(Dune::index_constant<1>{}).spatialParams();
			const auto lowDimElementIdx = couplingManager_->pointSourceData(source.id()).lowDimElementIdx();
			const Scalar kr = spatialParams.kr(lowDimElementIdx);
			const Scalar rootRadius = spatialParams.radius(lowDimElementIdx);
			// water and solute exchange, positive = into the soil
			const Scalar water = 2 * M_PI * rootRadius * kr * (tipP - soilP) * rho_; // [kg/m/s]
			sourceValue[h2OIdx] = water * source.quadratureWeight()*source.integrationElement(); // [kg/s]

			const Scalar tipC = couplingManager_->lowDimPriVars(source.id())[soluteIdx]; // units [1], fraction
			const Scalar soilC = couplingManager_->bulkPriVars(source.id())[soluteIdx]; // units [1], fraction
			// passive: -A*(P*(Cs-Cr) + epsilon*Jw*C), per unit root length (A = 2 pi a, Jw*A*rho = water into the root, C = rho*X):
			// diffusion through the root membrane, plus the fraction epsilon of the solute the water carries,
			// at the concentration of the side the water comes from
			const Scalar passiveUptake = 2 * M_PI * rootRadius * permeability_ * rho_ * (tipC - soilC)
				+ advectionFactor_ * water * (water > 0 ? tipC : soilC); // [kg/m/s]
			// active: Michaelis Menten
			const Scalar c = std::max(soilC, 0.) * rho_; // [kg/m3]
			const Scalar activeUptake = -2 * M_PI * rootRadius * vMax_ * c / (km_ + c); // [kg/m/s]
			// choose active (sigma = 1) or passive (sigma = 0)
			sourceValue[transportEqIdx] = (sigma_*activeUptake + (1.-sigma_)*passiveUptake) * source.quadratureWeight()*source.integrationElement(); // [kg/s]
		}

		source = sourceValue; // return value as reference
	}

	/*!
	 * Sets the current simulation time (within the simulation loop) for atmospheric look up [s]
	 *
	 * eventually, called in the main file (example specific, richards.cc)
	 */
	void setTime(Scalar t, Scalar dt) {
		time_ = t;
		dt_ = dt; // currently unused
	}

	/*!
	 * Source per element index \f$ [ kg / s)] \f$
	 *
	 * eventually, called in the main file (example specific, richards.cc)
	 */
	void setSource(std::shared_ptr<std::vector<double>> s, int eqIdx = 0) {
		source_[eqIdx] = s;
	}

	//! Set the coupling manager
	void setCouplingManager(CouplingManager* cm) {
		couplingManager_ = cm;
	}

	/*!
	 * sets the critical pressure for evaporation [cm] (default = -10000 cm)
	 *
	 *  eventually, called in the main file (example specific, richards.cc)
	 */
	void criticalPressure(Scalar p) {
		criticalPressure_ = p;
	}

	/**
	 * Sets boundary fluxes according to the last solution TODO
	 */
	void postTimeStep(const SolutionVector& sol, const GridVariables& gridVars) {
		bc_flux_upper = 0.;
		bc_flux_lower = 0.;
		int uc = 0;
		int lc = 0;
		for (const auto& e :elements(this->gridGeometry().gridView())) {
			auto fvGeometry = localView(this->gridGeometry());
			fvGeometry.bindElement(e);
			auto elemVolVars = localView(gridVars.curGridVolVars());
			elemVolVars.bindElement(e, fvGeometry, sol);
			for (const auto& scvf :scvfs(fvGeometry)) { // evaluate root collar sub control faces
				auto p = scvf.center();
				if (onUpperBoundary_(p)) { // top
					// bc_flux_upper += neumann(e, fvGeometry, elemVolVars, scvf);
					uc++;
				} else if (onLowerBoundary_(p)) { // bottom
					// bc_flux_lower += neumann(e, fvGeometry, elemVolVars, scvf);
					lc++;
				}
			}
		}
		bc_flux_upper /= uc;
		bc_flux_lower /= lc;
	}

	/*!
	 * Writes the actual boundary fluxes (top and bottom) into a text file. Call postTimeStep before using it.
	 */
	void writeBoundaryFluxes() {
		// myfile_ << time_ << ", " << bc_flux_upper << ", " << bc_flux_lower << "\n";
	}

	/**
	 * debug info TODO make meaningful for 2c
	 */
	void computeSourceIntegral(const SolutionVector& sol, const GridVariables& gridVars) const {
		NumEqVector source(0.0);
		for (const auto& element : elements(this->gridGeometry().gridView())) {
			auto fvGeometry = localView(this->gridGeometry());
			fvGeometry.bindElement(element);
			auto elemVolVars = localView(gridVars.curGridVolVars());
			elemVolVars.bindElement(element, fvGeometry, sol);
			for (auto&& scv : scvs(fvGeometry)) {
				auto pointSources = this->scvPointSources(element, fvGeometry, elemVolVars, scv);
				pointSources *= scv.volume()*elemVolVars[scv].extrusionFactor();
				source += pointSources;
			}
		}
        if(verbose >=1)
        {
            std::cout << "Global integrated source (soil): " << source[h2OIdx] << " (kg/s) / " << source[h2OIdx]*3600*24*1000 << " (g/day)" << '\n';
        }
	}

	/**
	 * Forwards to spatialParams
	 *
     * Call to change default setting (of 1.e-6 for both)
     *
     * pcEps    capillary pressure regularisation
     * krEps 	relative permeabiltiy regularisation
     */
    void setRegularisation(double pcEps, double krEps) {
    	this->spatialParams().setRegularisation(pcEps,krEps);
    }

    /**
     * Forwards to spatialParams
     */
    void addVanGenuchtenDomain(double minx, double miny, double minz, double maxx, double maxy, double maxz, int layerIndex) {
        this->spatialParams().addVanGenuchtenDomain(minx, miny, minz, maxx, maxy, maxz, layerIndex);
    }

    /**
     * Forwards to spatialParams
     */
    void changeVanGenuchtenSet(int vgIndex, double qr, double qs, double alpha, double n, double ks){
        this->spatialParams().changeVanGenuchtenSet(vgIndex, qr, qs, alpha, n, ks);
    }

	// BC, direct access for Python binding (setTopBC, setBotBC, in richards.hh)
	int bcTopType_;
	int bcBotType_;
	std::vector<double> bcTopValues_ = std::vector<double>(0);
	std::vector<double> bcBotValues_ = std::vector<double>(0);

	std::vector<int> bcSTopType_ = std::vector<int>(1); // one solute
	std::vector<int> bcSBotType_ = std::vector<int>(1);
	std::vector<double> bcSTopValue_ = std::vector<double>(1);
	std::vector<double> bcSBotValue_= std::vector<double>(1);


    int verbose = 0;// level of verbosity
    // for perirhizal model:
    // factor by which to multiply the distance between the center of the inner cell
    // see @neumann()
    Scalar k_dz = 1;// [-]

    // smooting to avoid a sharp cut when the limiting flux is reached
    Scalar smoothEps = 0;// example of acceptable/possible small value: 1e-7;
    Scalar smoothEpsRel = 0;// example of acceptable/possible small value:1e-2;

	Scalar rho_ = 1.e3; //FluidSystem::H2O::liquidDensity(0,0); //1.e3; // kg / m^3 (for type conversions)
	Scalar rho_molar = 1.e3/18e-3;//FluidSystem::H2O::liquidMolarDensity(0,0); // mol water / m^3 (for type conversions)
    
    struct InvalidElemSol
    {
        template<class Index>
        double operator[] (const Index i) const
        { static_assert(AlwaysFalse<Index>::value, "Solution-dependent material parameters not supported with analytical differentiation"); return 0.0; }
    };
private:

	//! cm pressure head -> Pascal
	Scalar toPa_(Scalar ph) const {
		return pRef_ + ph / 100. * rho_ * g_;
	}

	//! Pascal -> cm pressure head
	Scalar toHead_(Scalar p) const {
		return (p - pRef_) * 100. / rho_ / g_;
	}

	//! true if on the point lies on the upper boundary
	bool onUpperBoundary_(const GlobalPosition &globalPos) const {
		return globalPos[dimWorld - 1] > this->gridGeometry().bBoxMax()[dimWorld - 1] - eps_;
	}

	//! true if on the point lies on the upper boundary
	bool onLowerBoundary_(const GlobalPosition &globalPos) const {
		return globalPos[dimWorld - 1] < this->gridGeometry().bBoxMin()[dimWorld - 1] + eps_;
	}

	// Initial
	InputFileFunction initialSoilP_;
	InputFileFunction initialSoilC_;

	bool gravityOn_;

	// Source
	std::vector<std::shared_ptr<std::vector<double>>> source_; // [kg/s]
	CouplingManager* couplingManager_ = nullptr;

	InputFileFunction precipitation_, bottomflux_;
	InputFileFunction soluteInput_, bottomfluxS_;
	Scalar criticalPressure_; // cm
	Scalar time_ = 0.;
	Scalar dt_ = 0.;

	std::ofstream myfile_;
	NumEqVector bc_flux_upper = NumEqVector(0.);
	NumEqVector bc_flux_lower = NumEqVector(0.);

	static constexpr Scalar eps_ = 1.e-7;
	static constexpr Scalar g_ = 9.81; // cm / s^2 (for type conversions)
	// static constexpr Scalar rho_ = 1.e3; // kg / m^3 (for type conversions)
	static constexpr Scalar pRef_ = 1.e5; // Pa

	// Uptake params
	Scalar vMax_; // Michaelis Menten Parameter [kg m-2 s-1]
	Scalar km_;  // Michaelis Menten Parameter  [kg m-3]
	Scalar sigma_;// 1 for active transport, 0 for passive
	Scalar permeability_ = 0.; // root membrane permeability for the solute [m/s]
	Scalar advectionFactor_ = 0.; // fraction of the solute carried by the water that crosses the root membrane [1]
	Scalar kLin_; //linear uptake rate [m s-1]

	Scalar b_; // buffer power
	Scalar freundlichK_; // Freundlich parameters
	Scalar freundlichN_;
	Scalar bulkDensity_; // dry bulk density [kg/m3], Soil.BulkDensity [g/cm3]
	Scalar freundlichCMin_; // [kg/m3], Component.FreundlichCMin [g/cm3]
	Scalar rhoW;
	// Soil.BC.Top/Bot.CValue is a concentration [g/cm3 water] or [mol/cm3 water] (constantConcentration, dummyDirichlet)
	// or a flux [g/(cm2 day)] or [mol/(cm2 day)] (constantFlux, constantFluxCyl)
	static constexpr Scalar concUnitConversion_ = useMoles ? 1.e6 : 1.e3; // g/cm3 -> kg/m3, mol/cm3 -> mol/m3

};

} //end namespace Dumux

#endif
