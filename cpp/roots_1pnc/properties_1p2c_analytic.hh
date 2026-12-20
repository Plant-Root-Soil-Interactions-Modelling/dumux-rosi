// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
#ifndef DUMUX_ROOT_PROPERTIES_1P2C_ANALYTIC_HH
#define DUMUX_ROOT_PROPERTIES_1P2C_ANALYTIC_HH

/**
 * Properties of the root system 1p2c model with analytic Jacobian (DiffMethod::analytic):
 * same as RootsOnePTwoCCCTpfa (properties_1p2c.hh), with
 *  - Problem: Roots1P2CAnalyticProblem (rootsproblem_1p2c_analytic.hh)
 *  - LocalResidual: RootsAnalyticLocalResidual (rootslocalresidual_analytic.hh)
 *  - ModelTraits::numEqAnalytic() = 2: water and solute rows are assembled analytically
 */
#include "properties_1p2c.hh"
#include "rootslocalresidual_analytic.hh"

namespace Dumux {

//! model traits with analytic derivatives for both equations, see Detail::NumEqAnalytic (dumux/assembly/numeqanalytic.hh)
template<class BaseTraits>
struct RootsAnalyticModelTraits : public BaseTraits
{
    static constexpr int numEqAnalytic() { return 2; }
};

namespace Properties {

namespace TTag {
struct RootsOnePTwoCAnalyticCCTpfa { using InheritsFrom = std::tuple<RootsOnePTwoCCCTpfa>; };
}

template<class TypeTag>
struct Problem<TypeTag, TTag::RootsOnePTwoCAnalyticCCTpfa> { using type = Roots1P2CAnalyticProblem<TypeTag>; };

template<class TypeTag>
struct LocalResidual<TypeTag, TTag::RootsOnePTwoCAnalyticCCTpfa> { using type = RootsAnalyticLocalResidual<TypeTag>; };

template<class TypeTag>
struct ModelTraits<TypeTag, TTag::RootsOnePTwoCAnalyticCCTpfa>
{ using type = RootsAnalyticModelTraits<GetPropType<TypeTag, Properties::BaseModelTraits>>; };

/**
 * CC grid geometry as for RootsOnePTwoCCCTpfa, but allowing up to 64 segments at one root node:
 * the default (8 for a 1d grid in 3d) is too small for monocots, where all axes start at the seed node
 * (e.g. 31 axes for Zea_mays_1_Leitner_2010.xml)
 */
template<class GridView, class MapperTraits>
struct RootsManyBranchesGridGeometryTraits : public CCTpfaDefaultGridGeometryTraits<GridView, MapperTraits>
{
    static constexpr int maxNumScvfNeighbors = 64;
};

template<class TypeTag>
struct GridGeometry<TypeTag, TTag::RootsOnePTwoCAnalyticCCTpfa> {
private:
    using GridView = typename GetPropType<TypeTag, Properties::Grid>::LeafGridView;
    static constexpr bool enableCache = getPropValue<TypeTag, Properties::EnableGridGeometryCache>();
    using ElementMapper = Dune::MultipleCodimMultipleGeomTypeMapper<GridView>;
    using VertexMapper = Dune::MultipleCodimMultipleGeomTypeMapper<GridView>;
    using MapperTraits = DefaultMapperTraits<GridView, ElementMapper, VertexMapper>;
public:
    using type = CCTpfaFVGridGeometry<GridView, enableCache, RootsManyBranchesGridGeometryTraits<GridView, MapperTraits>>;
};

} // namespace Properties
} // namespace Dumux

#endif
