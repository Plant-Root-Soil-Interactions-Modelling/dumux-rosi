#ifndef PYTHON_RICHARDSNC_MIXED_H_
#define PYTHON_RICHARDSNC_MIXED_H_

#include "../../../CPlantBox/src/external/pybind11/include/pybind11/pybind11.h"
#include "../../../CPlantBox/src/external/pybind11/include/pybind11/stl.h"
namespace py = pybind11;

#include <config.h> // configuration file

#include "../soil_richards/richardsparams.hh"							   
#include "richards.hh" // includes solverbase

#include "../soil_richardsnc/richards1p2cproblem.hh" // the problem class

#include <dumux/common/properties.hh>
#include <dumux/linear/istlsolvers.hh>
#include <dumux/linear/linearsolvertraits.hh>
#include <dumux/linear/linearalgebratraits.hh>
#include <dumux/assembly/fvassembler.hh>

#include <dumux/discretization/cctpfa.hh>
#include <dumux/discretization/box.hh>

#include <dumux/porousmediumflow/richardsnc/modelMixed.hh> // the model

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

struct RichardsNCTT; // only declared, needed by properties_nocoupling.hh (unused here)
struct RichardsNCMixedTT { using InheritsFrom = std::tuple<RichardsNC>; }; // defaults, dumux/porousmediumflow/richards/model.hh
struct RichardsNCMixedSPTT { using InheritsFrom = std::tuple<RichardsNCMixedTT>; }; // sp grid
struct RichardsNCMixedUGTT { using InheritsFrom = std::tuple<RichardsNCMixedTT>; }; // ug grid
struct RichardsNCMixedSPCC { using InheritsFrom = std::tuple<RichardsNCMixedSPTT, CCTpfaModel>; };
struct RichardsNCMixedSPBox { using InheritsFrom = std::tuple<RichardsNCMixedSPTT, BoxModel>; };
struct RichardsNCMixedUGCC { using InheritsFrom = std::tuple<RichardsNCMixedUGTT, CCTpfaModel>; };
struct RichardsNCMixedUGBox { using InheritsFrom = std::tuple<RichardsNCMixedUGTT, BoxModel>; };
};


template<class TypeTag> // Set Problem
struct Problem<TypeTag, TTag::RichardsNCMixedTT> { using type = Richards1P2CProblem<TypeTag>; };

template<class TypeTag> // Set the spatial parameters
struct SpatialParams<TypeTag, TTag::RichardsNCMixedTT> { using type = RichardsParams<GetPropType<TypeTag, Properties::GridGeometry>, GetPropType<TypeTag, Properties::Scalar>>; };

template<class TypeTag> // Set grid type
struct Grid<TypeTag, TTag::RichardsNCMixedTT> { using type = Dune::SPGrid<GetPropType<TypeTag, Properties::Scalar>, 3>; };

template<class TypeTag>
struct UseMoles<TypeTag, TTag::RichardsNCMixedTT> { static constexpr bool value = false; };


} }

#include "../soil_richardsnc/properties_nocoupling.hh" // dummy types for replacing the coupling types (for RichardsTT)

namespace Dumux { namespace Properties {
// own type tags (RichardsNCMixed*) so pybind11 types do not clash with rosi_richardsnc; nocoupling header only covers RichardsNCTT
template<class TypeTag>
struct CouplingManager<TypeTag, TTag::RichardsNCMixedTT> { using type = DummyCouplingManager; };
template<class TypeTag> // point source type with id(), quadratureWeight(), integrationElement(), used by Richards1P2CProblem::pointSource
struct PointSource<TypeTag, TTag::RichardsNCMixedTT> {
    using NumEqVector = Dumux::NumEqVector<GetPropType<TypeTag, Properties::PrimaryVariables>>;
    using GlobalPosition = typename GetPropType<TypeTag, Properties::GridGeometry>::GridView::template Codim<0>::Geometry::GlobalCoordinate;
    using type = IntegrationPointSource<GlobalPosition, NumEqVector>;
};
} }

/*
 * pick assembler, linear solver and problem
 */
using RNCSPTT = Dumux::Properties::TTag::RichardsNCMixedSPCC; // CC!
using GridGeometryRSPTT = typename Dumux::GetPropType<RNCSPTT, Dumux::Properties::GridGeometry>;
using RichardsNCSPAssemblerMixed = Dumux::FVAssembler<RNCSPTT, Dumux::DiffMethod::analytic>;
using RichardsNCSPAssemblerNum = Dumux::FVAssembler<RNCSPTT, Dumux::DiffMethod::numeric>;
using RichardsNCSPLinearSolver = Dumux::AMGBiCGSTABIstlSolver<Dumux::LinearSolverTraits<GridGeometryRSPTT>,// 
	Dumux::LinearAlgebraTraitsFromAssembler<RichardsNCSPAssemblerMixed>>;
using RichardsNCSPLinearSolverNum = Dumux::AMGBiCGSTABIstlSolver<Dumux::LinearSolverTraits<GridGeometryRSPTT>,
	 Dumux::LinearAlgebraTraitsFromAssembler<RichardsNCSPAssemblerNum>>;
using RichardsNCSPProblem = Dumux::Richards1P2CProblem<RNCSPTT>;

using RUGTT = Dumux::Properties::TTag::RichardsNCMixedUGCC; // choose CC or Box
using GridGeometryRUGTT = Dumux::GetPropType<RUGTT, Dumux::Properties::GridGeometry>; // typename ????
using RichardsUGAssembler = Dumux::FVAssembler<RUGTT, Dumux::DiffMethod::numeric>;
using RichardsUGLinearSolver = Dumux::AMGBiCGSTABIstlSolver<Dumux::LinearSolverTraits<GridGeometryRUGTT>,
		Dumux::LinearAlgebraTraitsFromAssembler<RichardsUGAssembler>>;
using RichardsUGProblem = Dumux::Richards1P2CProblem<RUGTT>;


PYBIND11_MODULE(rosi_richardsnc_mixed, m) {
    init_solverbase<RichardsNCSPProblem, RichardsNCSPAssemblerMixed, RichardsNCSPLinearSolver>(m, "BaseRichardsNCSPMixed");
    init_richards<RichardsNCSPProblem, RichardsNCSPAssemblerMixed, RichardsNCSPLinearSolver>(m, "RichardsNCSPMixed");
	
}

#endif
