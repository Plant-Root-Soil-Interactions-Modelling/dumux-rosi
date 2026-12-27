// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
#ifndef DUMUX_COUPLED_1P2C_PROPERTIES_ANALYTIC_HH
#define DUMUX_COUPLED_1P2C_PROPERTIES_ANALYTIC_HH

/**
 * Properties of the coupled root-soil 1p2c model with analytic Jacobian (coupled_1p2c_analytic.cc),
 * same as propertiesCC.hh, but with
 *  - soil: Richards2CAnalyticCC (Richards1P2CAnalyticProblem, Richards1P2CAnalyticLocalResidual)
 *  - roots: RootsOnePTwoCAnalyticCCTpfa (see cpp/roots_1pnc/properties_1p2c_analytic.hh)
 *  - coupling manager: AnalyticEmbedded1d3dCouplingManager (couplingmanager_analytic.hh)
 *  - soil grid geometry, volume variables (including material law derivatives) and flux variables cached
 *  - root grid geometry cached
 */

#include <dune/foamgrid/foamgrid.hh>
#include <dumux/discretization/cctpfa.hh>
#include <dumux/multidomain/traits.hh>
#include <dumux/porousmediumflow/richardsnc/derivativevolumevariables.hh>

#include "../roots_1pnc/properties.hh"
#include "../roots_1pnc/properties_1p2c_analytic.hh" // TypeTag: RootsOnePTwoCAnalyticCCTpfa
#include "../soil_richardsnc/properties.hh" // TypeTag: Richards2CCC
#include "../soil_richardsnc/richards1p2cproblem_analytic.hh"
#include "couplingmanager_analytic.hh"

namespace Dumux {
namespace Properties {

namespace TTag {
struct Richards2CAnalyticCC { using InheritsFrom = std::tuple<Richards2CCC>; };
}

template<class TypeTag>
struct Problem<TypeTag, TTag::Richards2CAnalyticCC> { using type = Richards1P2CAnalyticProblem<TypeTag>; };

template<class TypeTag>
struct LocalResidual<TypeTag, TTag::Richards2CAnalyticCC> { using type = Richards1P2CAnalyticLocalResidual<TypeTag>; };

// cache the soil grid geometry, volume variables and flux variables (transmissibilities) instead of recomputing
// them for every element in every assembly (dumux default: all off); the soil grid does not change.
// 1-hour jorda2021_scenario2 test: assembly 11 s -> 4.7 s, identical results, ~170 MB more memory
template<class TypeTag> struct EnableGridGeometryCache<TypeTag, TTag::Richards2CAnalyticCC> { static constexpr bool value = true; };
template<class TypeTag> struct EnableGridVolumeVariablesCache<TypeTag, TTag::Richards2CAnalyticCC> { static constexpr bool value = true; };
template<class TypeTag> struct EnableGridFluxVariablesCache<TypeTag, TTag::Richards2CAnalyticCC> { static constexpr bool value = true; };

// store the derivatives of the van Genuchten curves once per cell, instead of evaluating them at every face
template<class TypeTag>
struct VolumeVariables<TypeTag, TTag::Richards2CAnalyticCC> {
    using type = DerivativeVolumeVariables<typename VolumeVariables<TypeTag, TTag::RichardsNC>::type>;
};

// cache the root grid geometry, GridGrowth updates it whenever the roots grow. The volume variables and transmissibilities
// are not cached: kr and kx change with root age in every time step
template<class TypeTag> struct EnableGridGeometryCache<TypeTag, TTag::RootsOnePTwoCAnalyticCCTpfa> { static constexpr bool value = true; };

using CouplingTransportAnalytic = AnalyticEmbedded1d3dCouplingManager<MultiDomainTraits<
    Properties::TTag::Richards2CAnalyticCC, Properties::TTag::RootsOnePTwoCAnalyticCCTpfa>>;

// tell the soil sub-model about the coupling
template<class TypeTag> struct CouplingManager<TypeTag, TTag::Richards2CAnalyticCC> { using type = CouplingTransportAnalytic; };
template<class TypeTag> struct PointSource<TypeTag, TTag::Richards2CAnalyticCC> { using type = CouplingTransportAnalytic::PointSourceTraits::template PointSource<0>; };
template<class TypeTag> struct PointSourceHelper<TypeTag, TTag::Richards2CAnalyticCC> { using type = CouplingTransportAnalytic::PointSourceTraits::template PointSourceHelper<0>; };

// tell the root sub-model about the coupling
template<class TypeTag> struct CouplingManager<TypeTag, TTag::RootsOnePTwoCAnalyticCCTpfa> { using type = CouplingTransportAnalytic; };
template<class TypeTag> struct PointSource<TypeTag, TTag::RootsOnePTwoCAnalyticCCTpfa> { using type = CouplingTransportAnalytic::PointSourceTraits::template PointSource<1>; };
template<class TypeTag> struct PointSourceHelper<TypeTag, TTag::RootsOnePTwoCAnalyticCCTpfa> { using type = CouplingTransportAnalytic::PointSourceTraits::template PointSourceHelper<1>; };

} // namespace Properties
} // namespace Dumux

#endif
