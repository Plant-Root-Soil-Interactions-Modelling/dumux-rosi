#ifndef PYTHON_RICHARDS5C_H_
#define PYTHON_RICHARDS5C_H_

#include "../../../CPlantBox/src/external/pybind11/include/pybind11/pybind11.h"
#include "../../../CPlantBox/src/external/pybind11/include/pybind11/stl.h"
namespace py = pybind11;

#include <config.h> // configuration file

#include "../soil_richards/richardsparams.hh"							   
#include "richards5.hh" // includes in solverbase

#include "../soil_richards5c/richards1p5cproblem.hh" // the problem class

#include <dumux/common/properties.hh>
#include <dumux/linear/istlsolvers.hh>
#include <dumux/linear/linearsolvertraits.hh>
#include <dumux/linear/linearalgebratraits.hh>
#include <dumux/assembly/fvassembler.hh>

#include <dumux/discretization/cctpfa.hh>
#include <dumux/discretization/box.hh>

#include <dumux/porousmediumflow/richards5c/model.hh> // the model

#include <dune/grid/spgrid.hh>	  
#if HAVE_DUNE_ALUGRID
#include <dune/alugrid/grid.hh>
#endif
#if HAVE_UG
#include <dune/grid/uggrid.hh>
#endif

#define PYBIND11_DETAILED_ERROR_MESSAGES		
/**
 * create type tags
 */
namespace Dumux { namespace Properties {

namespace TTag { // Create new type tags

struct RichardsNCTT { using InheritsFrom = std::tuple<Richards5C>; }; // defaults, dumux/porousmediumflow/richards/model.hh
struct RichardsSPTT { using InheritsFrom = std::tuple<RichardsNCTT>; }; // sp grid
struct RichardsUGTT { using InheritsFrom = std::tuple<RichardsNCTT>; }; // ug grid
struct RichardsNCSPCC { using InheritsFrom = std::tuple<RichardsSPTT, CCTpfaModel>; };
struct RichardsNCSPBox { using InheritsFrom = std::tuple<RichardsSPTT, BoxModel>; };
struct RichardsUGCC { using InheritsFrom = std::tuple<RichardsUGTT, CCTpfaModel>; };
struct RichardsUGBox { using InheritsFrom = std::tuple<RichardsUGTT, BoxModel>; };
struct RichardsNCSPCCAnaFull { using InheritsFrom = std::tuple<Richards5CAnalytic, RichardsNCSPCC>; }; // all equations with analytic derivatives
};


template<class TypeTag> // Set Problem
struct Problem<TypeTag, TTag::RichardsNCTT> { using type = Richards1P5CProblem<TypeTag>; };

template<class TypeTag> // Set the spatial parameters
struct SpatialParams<TypeTag, TTag::RichardsNCTT> { using type = RichardsParams<GetPropType<TypeTag, Properties::GridGeometry>, GetPropType<TypeTag, Properties::Scalar>>; };

template<class TypeTag> // Set grid type
struct Grid<TypeTag, TTag::RichardsNCTT> { using type = Dune::SPGrid<GetPropType<TypeTag, Properties::Scalar>, 3>; };

template<class TypeTag>
struct UseMoles<TypeTag, TTag::RichardsNCTT> { static constexpr bool value = false; };


} }

#include "../soil_richardsnc/properties_nocoupling.hh" // dummy types for replacing the coupling types (for RichardsTT)

/*
 * pick assembler, linear solver and problem
 */
using RNCSPTT = Dumux::Properties::TTag::RichardsNCSPCC; // CC!
using GridGeometryRSPTT = typename Dumux::GetPropType<RNCSPTT, Dumux::Properties::GridGeometry>;
using RichardsSPAssembler = Dumux::FVAssembler<RNCSPTT, Dumux::DiffMethod::analytic>;
using RichardsSPAssemblerNum = Dumux::FVAssembler<RNCSPTT, Dumux::DiffMethod::numeric>;

using RichardsSPLinearSolver = Dumux::AMGBiCGSTABIstlSolver<Dumux::LinearSolverTraits<GridGeometryRSPTT>,
		 Dumux::LinearAlgebraTraitsFromAssembler<RichardsSPAssembler>>; 
using RichardsSPSeqLinearSolver = Dumux::AMGBiCGSTABIstlSolver<Dumux::SeqLinearSolverTraits,
	 Dumux::LinearAlgebraTraitsFromAssembler<RichardsSPAssemblerNum>>;
using RichardsSPLinearSolverNum = Dumux::AMGBiCGSTABIstlSolver<Dumux::LinearSolverTraits<GridGeometryRSPTT>,
	 Dumux::LinearAlgebraTraitsFromAssembler<RichardsSPAssemblerNum>>;


using RichardsILUIstlLinearSolverAna = Dumux::ILUBiCGSTABIstlSolver<Dumux::LinearSolverTraits<GridGeometryRSPTT>,
	 Dumux::LinearAlgebraTraitsFromAssembler<RichardsSPAssembler>>; 
using RichardsILUIstlLinearSolver = Dumux::ILUBiCGSTABIstlSolver<Dumux::LinearSolverTraits<GridGeometryRSPTT>,
	 Dumux::LinearAlgebraTraitsFromAssembler<RichardsSPAssemblerNum>>; 
using RichardsSPSSORCGIstlLinearSolver = Dumux::SSORCGIstlSolver<Dumux::LinearSolverTraits<GridGeometryRSPTT>,
	 Dumux::LinearAlgebraTraitsFromAssembler<RichardsSPAssemblerNum>>;
using RichardsSPILURestartedGMResIstlLinearSolver = Dumux::ILURestartedGMResIstlSolver<Dumux::LinearSolverTraits<GridGeometryRSPTT>,
	 Dumux::LinearAlgebraTraitsFromAssembler<RichardsSPAssemblerNum>>;

using RichardsNCSPProblem = Dumux::Richards1P5CProblem<RNCSPTT>;

// all equations (water, solute, solid components) with analytic derivatives (source derivatives not implemented yet)
using RNCSPTTAnaFull = Dumux::Properties::TTag::RichardsNCSPCCAnaFull;
using GridGeometryRSPTTAnaFull = typename Dumux::GetPropType<RNCSPTTAnaFull, Dumux::Properties::GridGeometry>;
using RichardsSPAssemblerAnaFull = Dumux::FVAssembler<RNCSPTTAnaFull, Dumux::DiffMethod::analytic>;
using RichardsILUIstlLinearSolverAnaFull = Dumux::ILUBiCGSTABIstlSolver<Dumux::LinearSolverTraits<GridGeometryRSPTTAnaFull>,
	 Dumux::LinearAlgebraTraitsFromAssembler<RichardsSPAssemblerAnaFull>>;
using RichardsNCSPProblemAnaFull = Dumux::Richards1P5CProblem<RNCSPTTAnaFull>;


PYBIND11_MODULE(rosi_richards5c, m) {
    init_solverbase<RichardsNCSPProblem, RichardsSPAssembler, RichardsSPLinearSolver>(m, "BaseRichards5CSP");
    init_richards_5<RichardsNCSPProblem, RichardsSPAssembler, RichardsSPLinearSolver>(m, "Richards5CSP");

	init_solverbase<RichardsNCSPProblem, RichardsSPAssemblerNum, RichardsSPLinearSolverNum>(m, "BaseRichards5CSPnum");
    init_richards_5<RichardsNCSPProblem, RichardsSPAssemblerNum, RichardsSPLinearSolverNum>(m, "Richards5CSPnum");
	
	init_solverbase<RichardsNCSPProblem, RichardsSPAssemblerNum, RichardsSPSeqLinearSolver>(m, "BaseRichards5CSPSeq");
    init_richards_5<RichardsNCSPProblem, RichardsSPAssemblerNum, RichardsSPSeqLinearSolver>(m, "Richards5CSPSeq");
	
	init_solverbase<RichardsNCSPProblem, RichardsSPAssemblerNum, RichardsILUIstlLinearSolver>(m, "BaseRichards5CSPILU");
    init_richards_5<RichardsNCSPProblem, RichardsSPAssemblerNum, RichardsILUIstlLinearSolver>(m, "Richards5CSPILU");
	
	init_solverbase<RichardsNCSPProblem, RichardsSPAssembler, RichardsILUIstlLinearSolverAna>(m, "BaseRichards5CSPILUAna");
    init_richards_5<RichardsNCSPProblem, RichardsSPAssembler, RichardsILUIstlLinearSolverAna>(m, "Richards5CSPILUAna");

	init_solverbase<RichardsNCSPProblemAnaFull, RichardsSPAssemblerAnaFull, RichardsILUIstlLinearSolverAnaFull>(m, "BaseRichards5CSPILUAnaFull");
    init_richards_5<RichardsNCSPProblemAnaFull, RichardsSPAssemblerAnaFull, RichardsILUIstlLinearSolverAnaFull>(m, "Richards5CSPILUAnaFull");
	
	init_solverbase<RichardsNCSPProblem, RichardsSPAssemblerNum, RichardsSPSSORCGIstlLinearSolver>(m, "BaseRichards5CSPSSORC");
    init_richards_5<RichardsNCSPProblem, RichardsSPAssemblerNum, RichardsSPSSORCGIstlLinearSolver>(m, "Richards5CSPSSORC");
	
	init_solverbase<RichardsNCSPProblem, RichardsSPAssemblerNum, RichardsSPILURestartedGMResIstlLinearSolver>(m, "BaseRichards5CSPILURes");
    init_richards_5<RichardsNCSPProblem, RichardsSPAssemblerNum, RichardsSPILURestartedGMResIstlLinearSolver>(m, "Richards5CSPILURes");
}

#endif
