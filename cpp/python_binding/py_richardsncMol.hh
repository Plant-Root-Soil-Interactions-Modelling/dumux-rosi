#ifndef PYTHON_RICHARDSNCMOL_H_
#define PYTHON_RICHARDSNCMOL_H_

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

#include <dumux/porousmediumflow/richardsnc/modelMol.hh> // the model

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
struct RichardsNCMolTT { using InheritsFrom = std::tuple<RichardsNC>; }; // defaults, dumux/porousmediumflow/richards/model.hh
struct RichardsNCMolSPTT { using InheritsFrom = std::tuple<RichardsNCMolTT>; }; // sp grid
struct RichardsNCMolUGTT { using InheritsFrom = std::tuple<RichardsNCMolTT>; }; // ug grid
struct RichardsNCMolSPCC { using InheritsFrom = std::tuple<RichardsNCMolSPTT, CCTpfaModel>; };
struct RichardsNCMolSPBox { using InheritsFrom = std::tuple<RichardsNCMolSPTT, BoxModel>; };
struct RichardsNCMolUGCC { using InheritsFrom = std::tuple<RichardsNCMolUGTT, CCTpfaModel>; };
struct RichardsNCMolUGBox { using InheritsFrom = std::tuple<RichardsNCMolUGTT, BoxModel>; };
};


template<class TypeTag> // Set Problem
struct Problem<TypeTag, TTag::RichardsNCMolTT> { using type = Richards1P2CProblem<TypeTag>; };

template<class TypeTag> // Set the spatial parameters
struct SpatialParams<TypeTag, TTag::RichardsNCMolTT> { using type = RichardsParams<GetPropType<TypeTag, Properties::GridGeometry>, GetPropType<TypeTag, Properties::Scalar>>; };

template<class TypeTag> // Set grid type
struct Grid<TypeTag, TTag::RichardsNCMolTT> { using type = Dune::SPGrid<GetPropType<TypeTag, Properties::Scalar>, 3>; };

template<class TypeTag>
struct UseMoles<TypeTag, TTag::RichardsNCMolTT> { static constexpr bool value = true; };


} }

#include "../soil_richardsnc/properties_nocoupling.hh" // dummy types for replacing the coupling types (for RichardsTT)

namespace Dumux { namespace Properties {
// own type tags (RichardsNCMol*) so pybind11 types do not clash with rosi_richardsnc; nocoupling header only covers RichardsNCTT
template<class TypeTag>
struct CouplingManager<TypeTag, TTag::RichardsNCMolTT> { using type = DummyCouplingManager; };
template<class TypeTag> // point source type with id(), quadratureWeight(), integrationElement(), used by Richards1P2CProblem::pointSource
struct PointSource<TypeTag, TTag::RichardsNCMolTT> {
    using NumEqVector = Dumux::NumEqVector<GetPropType<TypeTag, Properties::PrimaryVariables>>;
    using GlobalPosition = typename GetPropType<TypeTag, Properties::GridGeometry>::GridView::template Codim<0>::Geometry::GlobalCoordinate;
    using type = IntegrationPointSource<GlobalPosition, NumEqVector>;
};
} }

/*
 * pick assembler, linear solver and problem
 */
using RNCSPTT = Dumux::Properties::TTag::RichardsNCMolSPCC; // CC!
using GridGeometryRSPTT = typename Dumux::GetPropType<RNCSPTT, Dumux::Properties::GridGeometry>;
using RichardsNCSPAssemblerAna = Dumux::FVAssembler<RNCSPTT, Dumux::DiffMethod::analytic>;
using RichardsNCSPAssemblerNum = Dumux::FVAssembler<RNCSPTT, Dumux::DiffMethod::numeric>;
using RichardsNCSPLinearSolver = Dumux::AMGBiCGSTABIstlSolver<Dumux::LinearSolverTraits<GridGeometryRSPTT>,// 
	Dumux::LinearAlgebraTraitsFromAssembler<RichardsNCSPAssemblerAna>>;
using RichardsNCSPLinearSolverNum = Dumux::AMGBiCGSTABIstlSolver<Dumux::LinearSolverTraits<GridGeometryRSPTT>,
	 Dumux::LinearAlgebraTraitsFromAssembler<RichardsNCSPAssemblerNum>>;
using RichardsNCSPProblem = Dumux::Richards1P2CProblem<RNCSPTT>;

using RUGTT = Dumux::Properties::TTag::RichardsNCMolUGCC; // choose CC or Box
using GridGeometryRUGTT = Dumux::GetPropType<RUGTT, Dumux::Properties::GridGeometry>; // typename ????
using RichardsUGAssembler = Dumux::FVAssembler<RUGTT, Dumux::DiffMethod::numeric>;
using RichardsUGLinearSolver = Dumux::AMGBiCGSTABIstlSolver<Dumux::LinearSolverTraits<GridGeometryRUGTT>,
		Dumux::LinearAlgebraTraitsFromAssembler<RichardsUGAssembler>>;
using RichardsUGProblem = Dumux::Richards1P2CProblem<RUGTT>;


PYBIND11_MODULE(rosi_richardsncMol, m) {
    init_solverbase<RichardsNCSPProblem, RichardsNCSPAssemblerAna, RichardsNCSPLinearSolver>(m, "BaseRichardsNCSPMolAna");
    init_richards<RichardsNCSPProblem, RichardsNCSPAssemblerAna, RichardsNCSPLinearSolver>(m, "RichardsNCSPMolAna");
	
	init_solverbase<RichardsNCSPProblem, RichardsNCSPAssemblerNum, RichardsNCSPLinearSolver>(m, "BaseRichardsNCSPMol");
    init_richards<RichardsNCSPProblem, RichardsNCSPAssemblerNum, RichardsNCSPLinearSolver>(m, "RichardsNCSPMol");
}

#endif
