// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
#ifndef RICHARDSNC_PROPERTIES_NOCOUPLING_HH
#define RICHARDSNC_PROPERTIES_NOCOUPLING_HH


#include <dumux/multidomain/embedded/integrationpointsource.hh>

namespace Dumux {
namespace Properties {

/**
 * no functionality (but Dumux wants its static bindings)
 * ugly, but I found no other option...
 */
// The point source type (not used)
// template<class TypeTag>
// struct PointSource<TypeTag, TTag::Richards2CTT> {
    // using NumEqVector = Dumux::NumEqVector<PrimaryVariables>;
    // using type = IntegrationPointSource<Dune::FieldVector<double, 3>, NumEqVector>;
// };
// type tags this header is used for: RichardsNCTT (python bindings), Richards2CTT (richards1p2c.cc, richards1p2c_cyl.cc)
// only declared here, so the header works whichever of them the including file defines
namespace TTag {
struct RichardsNCTT;
struct Richards2CTT;
}
// needed since Richards1P2CProblem::pointSource uses source.id(), quadratureWeight(), integrationElement() (coupling to roots)
template<class TypeTag>
struct NoCouplingPointSource {
    using PrimaryVariables = GetPropType<TypeTag, Properties::PrimaryVariables>;
    using NumEqVector = Dumux::NumEqVector<PrimaryVariables>;
    using GlobalPosition = typename GetPropType<TypeTag, Properties::GridGeometry>::GridView::template Codim<0>::Geometry::GlobalCoordinate;
    using type = IntegrationPointSource<GlobalPosition, NumEqVector>;
};
template<class TypeTag>
struct PointSource<TypeTag, TTag::RichardsNCTT> { using type = typename NoCouplingPointSource<TypeTag>::type; };
template<class TypeTag>
struct PointSource<TypeTag, TTag::Richards2CTT> { using type = typename NoCouplingPointSource<TypeTag>::type; };
/// Dummy types
class DummyPointSourceData {
public:
    double lowDimElementIdx() { throw 1; };
};
class DummySpatial {
public:
    double kr(int i) const { throw 1; };
    double radius(int i) const { throw 1; };
};
class DummyProblem {
public:
    DummySpatial spatialParams() { throw 1; };
};
class DummyCouplingManager {
public:
    std::vector<double> bulkPriVars(int i) { throw 1; };
    std::vector<double>  lowDimPriVars(int i) { throw 1; };
    DummyProblem& problem(int i) { throw 1; };
    DummyPointSourceData& pointSourceData(int i) { throw 1; };
    std::vector<double>& lowDimPointSources() { throw 1; };
    std::vector<double>& bulkPointSources() { throw 1; };
};
// For a dummy manager
template<class TypeTag>
struct CouplingManager<TypeTag, TTag::RichardsNCTT> {
    using type = DummyCouplingManager;
};
template<class TypeTag>
struct CouplingManager<TypeTag, TTag::Richards2CTT> {
    using type = DummyCouplingManager;
};

} // end namespace properties
} // end namespace DUMUX

#endif
