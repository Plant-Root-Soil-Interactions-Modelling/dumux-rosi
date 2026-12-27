// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
#ifndef DUMUX_COUPLED_1P2C_COUPLINGMANAGER_ANALYTIC_HH
#define DUMUX_COUPLED_1P2C_COUPLINGMANAGER_ANALYTIC_HH

/*!
 * Embedded1d3dCouplingManager (line sources) with the analytic coupling derivatives, i.e. the off-diagonal
 * blocks soil <-> root of the Jacobian, for MultiDomainFVAssembler<..., DiffMethod::analytic>
 * (see SubDomainCCLocalAssembler<..., DiffMethod::analytic>::assembleJacobianCoupling in dumux/multidomain/subdomaincclocalassembler.hh).
 *
 * The derivatives of each point source are computed by the analytic root problem
 * (Roots1P2CAnalyticProblem::exchangeDerivatives, cpp/roots_1pnc/rootsproblem_1p2c_analytic.hh):
 *  - root residual contains -value/embeddings, soil residual +value/embeddings (value positive = into the root)
 *
 * Only for cell-centered schemes in both domains.
 */

#include <algorithm>
#include <array>
#include <iostream>
#include <memory>
#include <tuple>
#include <utility>
#include <vector>
#include <dune/common/exceptions.hh>
#include <dune/common/indices.hh>
#include <dune/common/timer.hh>
#include <dune/geometry/quadraturerules.hh>
#include <dumux/common/parameters.hh>
#include <dumux/discretization/method.hh>
#include <dumux/geometry/distance.hh>
#include <dumux/geometry/intersectingentities.hh>
#include <dumux/parallel/parallel_for.hh>
#include <dumux/multidomain/embedded/couplingmanager1d3d.hh>

namespace Dumux {

template<class MDTraits>
class AnalyticEmbedded1d3dCouplingManager
: public Embedded1d3dCouplingManager<MDTraits, Embedded1d3dCouplingMode::Line>
{
    using ParentType = Embedded1d3dCouplingManager<MDTraits, Embedded1d3dCouplingMode::Line>;
    static constexpr auto bulkIdx = typename MDTraits::template SubDomain<0>::Index();
    static constexpr auto lowDimIdx = typename MDTraits::template SubDomain<1>::Index();

    template<std::size_t id> using GridGeometry = GetPropType<typename MDTraits::template SubDomain<id>::TypeTag, Properties::GridGeometry>;
    template<std::size_t id> using ElementSeed = typename GridGeometry<id>::GridView::Grid::template Codim<0>::EntitySeed;

    static_assert(GridGeometry<0>::discMethod == DiscretizationMethods::cctpfa && GridGeometry<1>::discMethod == DiscretizationMethods::cctpfa,
                  "AnalyticEmbedded1d3dCouplingManager: only for cell-centered tpfa in both domains");

    //! elements of a grid in the order of the grid view, and which elements must not have the same color because of the grid:
    //! the neighbors, and the neighbors of the neighbors (flat list: those of element k are others[offsets[k]] ... others[offsets[k+1]-1])
    template<std::size_t id>
    struct Adjacency
    {
        std::vector<ElementSeed<id>> seeds;
        std::vector<std::size_t> indices;
        std::vector<std::size_t> offsets;
        std::vector<std::size_t> others;
    };

    using Scalar = typename MDTraits::Scalar;
    using GlobalPosition = typename GridGeometry<0>::GridView::template Codim<0>::Entity::Geometry::GlobalCoordinate;
    using PointSourceData = std::decay_t<decltype(std::declval<const ParentType&>().pointSourceData(std::size_t(0)))>;

    //! an integration point on a root segment and the soil cells it lies in (several, if it lies on a face)
    struct IntegrationPoint
    {
        GlobalPosition position;
        Scalar weight;
        Scalar integrationElement;
        std::vector<std::size_t> soilCells;
        std::vector<Scalar> averageDistances;
    };

    //! the integration points of a root segment between two nodes
    struct SegmentIntersections
    {
        std::array<GlobalPosition, 2> nodes;
        std::vector<IntegrationPoint> points;
        bool valid = false;
    };

public:
    using ParentType::ParentType;

    //! hides the function of Embedded1d3dCouplingManager to call computePointSourceData of this class
    template<class SoilProblem, class RootProblem, class SolutionVector>
    void init(std::shared_ptr<SoilProblem> soilProblem, std::shared_ptr<RootProblem> rootProblem, const SolutionVector& curSol)
    {
        this->updateSolution(curSol);
        this->setSubProblems(std::make_tuple(soilProblem, rootProblem));
        computePointSourceData(getParam<int>("MixedDimension.IntegrationOrder", 1));
    }

    //! not computed by this class (nor needed by the root and soil problems)
    template<class Element> Scalar lowDimVolume(const Element&) const = delete;
    template<class Element> Scalar lowDimVolumeFraction(const Element&) const = delete;

    /*!
     * \brief Intersects root segments and soil cells, and sets the point sources and coupling stencils.
     *
     * As in EmbeddedCouplingManagerBase, but the intersections are kept from one call to the next: after root growth, only
     * those of new or moved segments are computed (multithreaded). The soil grid must not be adapted.
     */
    void computePointSourceData(std::size_t order)
    {
        Dune::Timer timer;
        this->clear();

        const auto& soilGG = this->problem(bulkIdx).gridGeometry();
        const auto& rootGG = this->problem(lowDimIdx).gridGeometry();
        const auto& soilTree = soilGG.boundingBoxTree();

        intersections_.resize(rootGG.gridView().size(0));
        std::vector<ElementSeed<1>> changed;
        std::vector<std::size_t> changedIndices;
        for (const auto& element : elements(rootGG.gridView()))
        {
            const auto eIdx = rootGG.elementMapper().index(element);
            const auto geometry = element.geometry();
            const std::array<GlobalPosition, 2> nodes{{ geometry.corner(0), geometry.corner(1) }};
            auto& segment = intersections_[eIdx];
            if (!segment.valid || segment.nodes != nodes)
            {
                segment.nodes = nodes;
                segment.valid = true;
                changed.push_back(element.seed());
                changedIndices.push_back(eIdx);
            }
        }

        const auto& quad = Dune::QuadratureRules<Scalar, 1>::rule(Dune::GeometryTypes::line, order);
        Dumux::parallelFor(changed.size(), [&](const std::size_t n)
        {
            const auto geometry = rootGG.gridView().grid().entity(changed[n]).geometry();
            auto raw = intersectingEntities(geometry, soilTree);

            auto& points = intersections_[changedIndices[n]].points;
            points.clear();
            std::vector<bool> done(raw.size(), false);
            for (std::size_t k = 0; k < raw.size(); ++k)
            {
                if (done[k])
                    continue;

                // the same intersection with several cells: the segment lies on a face
                std::vector<std::size_t> cells;
                for (std::size_t l = k; l < raw.size(); ++l)
                    if (!done[l] && (l == k || raw[l].cornersMatch(raw[k].corners())))
                    {
                        cells.push_back(raw[l].second());
                        done[l] = true;
                    }

                const auto corners = raw[k].corners();
                const auto direction = corners[1] - corners[0];
                for (const auto& qp : quad)
                {
                    IntegrationPoint p;
                    p.position = corners[0];
                    p.position.axpy(qp.position()[0], direction);
                    p.weight = qp.weight();
                    p.integrationElement = direction.two_norm();
                    p.soilCells = cells;
                    for (const auto cell : cells)
                        p.averageDistances.push_back(averageDistancePointGeometry(p.position, soilTree.entitySet().entity(cell).geometry()));
                    points.push_back(std::move(p));
                }
            }
        });

        auto& soilSources = this->pointSources(bulkIdx);
        auto& rootSources = this->pointSources(lowDimIdx);
        using SoilSource = typename std::decay_t<decltype(soilSources)>::value_type;
        using RootSource = typename std::decay_t<decltype(rootSources)>::value_type;
        auto& soilStencils = this->couplingStencils(bulkIdx);
        auto& rootStencils = this->couplingStencils(lowDimIdx);
        rootStencils.reserve(intersections_.size());
        for (std::size_t rootIdx = 0; rootIdx < intersections_.size(); ++rootIdx)
        {
            for (const auto& p : intersections_[rootIdx].points)
            {
                for (std::size_t k = 0; k < p.soilCells.size(); ++k)
                {
                    const auto soilIdx = p.soilCells[k];
                    const auto id = this->idCounter_++;
                    soilSources.push_back(SoilSource(p.position, id, p.weight, p.integrationElement, soilIdx));
                    soilSources.back().setEmbeddings(p.soilCells.size());
                    rootSources.push_back(RootSource(p.position, id, p.weight, p.integrationElement, rootIdx));
                    rootSources.back().setEmbeddings(p.soilCells.size());

                    PointSourceData data;
                    data.addLowDimInterpolation(rootIdx);
                    data.addBulkInterpolation(soilIdx);
                    this->pointSourceData().push_back(std::move(data));
                    this->averageDistanceToBulkCell().push_back(p.averageDistances[k]);

                    rootStencils[rootIdx].push_back(soilIdx);
                    soilStencils[soilIdx].push_back(rootIdx);
                }
            }
        }
        const auto makeUnique = [](auto& stencils)
        {
            for (auto& [eIdx, stencil] : stencils)
            {
                std::sort(stencil.begin(), stencil.end());
                stencil.erase(std::unique(stencil.begin(), stencil.end()), stencil.end());
            }
        };
        makeUnique(soilStencils);
        makeUnique(rootStencils);

        std::cout << "Point sources: " << soilSources.size() << ", intersections computed for " << changed.size() << " of "
                  << intersections_.size() << " segments, took " << timer.elapsed() << " seconds." << std::endl;
    }

    /*!
     * \brief Colors the elements for the multithreaded assembly, hides the function of EmbeddedCouplingManagerBase.
     *
     * Same coloring, but quicker to repeat after root growth: what follows from the soil grid, which does not change, is
     * computed only once (the soil grid must not be adapted), and the coupling stencils are used directly.
     */
    void computeColorsForAssembly()
    {
        Dune::Timer timer;
        if (std::get<0>(adjacency_).seeds.empty())
            std::get<0>(adjacency_) = computeAdjacency_(bulkIdx);
        std::get<1>(adjacency_) = computeAdjacency_(lowDimIdx);
        color_(bulkIdx, lowDimIdx);
        color_(lowDimIdx, bulkIdx);
        std::cout << "Colored in " << timer.elapsed() << " seconds:\n"
                  << "-- " << std::get<0>(adjacency_).seeds.size() << " elements in subdomain 0 with " << std::get<0>(elementSets_).size() << " colors\n"
                  << "-- " << std::get<1>(adjacency_).seeds.size() << " elements in subdomain 1 with " << std::get<1>(elementSets_).size() << " colors\n";
    }

    //! true if the elements were colored, i.e. if the assembly is multithreaded
    bool hasColors() const
    { return !std::get<0>(elementSets_).empty(); }

    //! as in EmbeddedCouplingManagerBase, with the element sets of this class
    template<std::size_t i, class AssembleElementFunc>
    void assembleMultithreaded(Dune::index_constant<i> domainId, AssembleElementFunc&& assembleElement) const
    {
        if (std::get<i>(elementSets_).empty())
            DUNE_THROW(Dune::InvalidStateException, "Call computeColorsForAssembly before assembling in parallel!");

        const auto& grid = this->problem(domainId).gridGeometry().gridView().grid();
        for (const auto& elements : std::get<i>(elementSets_))
        {
            Dumux::parallelFor(elements.size(), [&](const std::size_t n)
            {
                const auto element = grid.entity(elements[n]);
                assembleElement(element);
            });
        }
    }

    /*!
     * \brief Adds the derivatives of the residual of element I (domain I) w.r.t. the primary variables
     *        of element J (domain J) to the Jacobian block A
     */
    template<std::size_t i, std::size_t j, class JacobianBlock, class ElementI, class FVElementGeometryI,
             class ElementVolumeVariablesI, class ElementJ>
    void addCouplingDerivatives(JacobianBlock& A,
                                Dune::index_constant<i> domainI,
                                const ElementI& elementI,
                                const FVElementGeometryI& fvGeometry,
                                const ElementVolumeVariablesI& curElemVolVars,
                                Dune::index_constant<j> domainJ,
                                const ElementJ& elementJ) const
    {
        static_assert(i != j, "addCouplingDerivatives: domains must differ");
        const auto& problemI = this->problem(domainI);
        const auto eIdxI = problemI.gridGeometry().elementMapper().index(elementI);
        const auto eIdxJ = this->problem(domainJ).gridGeometry().elementMapper().index(elementJ);
        const auto& rootProblem = this->problem(lowDimIdx);
        const auto& pointSourceMap = problemI.pointSourceMap();

        constexpr double sign = (i == bulkIdx) ? 1.0 : -1.0; // soil: +value, root: -value
        constexpr int colOffset = (j == bulkIdx) ? 0 : 2; // columns of exchangeDerivatives: pS, XS, pR, XR

        for (const auto& scv : scvs(fvGeometry))
        {
            const auto it = pointSourceMap.find(std::make_pair(eIdxI, scv.indexInElement()));
            if (it == pointSourceMap.end())
                continue;

            for (const auto& ps : it->second)
            {
                const auto& data = this->pointSourceData(ps.id());
                const auto otherIdx = (i == bulkIdx) ? data.lowDimElementIdx() : data.bulkElementIdx();
                if (otherIdx != eIdxJ)
                    continue;

                const auto d = rootProblem.exchangeDerivatives(ps);
                for (int eqIdx = 0; eqIdx < 2; ++eqIdx)
                    for (int pvIdx = 0; pvIdx < 2; ++pvIdx)
                        A[eqIdx][pvIdx] += sign*d[eqIdx][colOffset + pvIdx]/ps.embeddings();
            }
        }
    }

private:
    template<std::size_t i>
    Adjacency<i> computeAdjacency_(Dune::index_constant<i> domainI) const
    {
        const auto& gg = this->problem(domainI).gridGeometry();
        const auto& gridView = gg.gridView();
        const auto& eMapper = gg.elementMapper();

        std::vector<std::vector<std::size_t>> neighbors(gridView.size(0));
        for (const auto& element : elements(gridView))
        {
            auto& n = neighbors[eMapper.index(element)];
            for (const auto& intersection : intersections(gridView, element))
                if (intersection.neighbor())
                    n.push_back(eMapper.index(intersection.outside()));
        }

        Adjacency<i> a;
        a.seeds.reserve(neighbors.size());
        a.indices.reserve(neighbors.size());
        a.offsets.reserve(neighbors.size() + 1);
        a.offsets.push_back(0);
        for (const auto& element : elements(gridView))
        {
            const auto eIdx = eMapper.index(element);
            a.seeds.push_back(element.seed());
            a.indices.push_back(eIdx);
            const auto begin = a.others.size();
            for (const auto n : neighbors[eIdx])
            {
                a.others.push_back(n);
                a.others.insert(a.others.end(), neighbors[n].begin(), neighbors[n].end());
            }
            std::sort(a.others.begin() + begin, a.others.end());
            a.others.erase(std::unique(a.others.begin() + begin, a.others.end()), a.others.end());
            a.offsets.push_back(a.others.size());
        }
        return a;
    }

    //! greedy coloring: each element gets the smallest color not used by an element that writes to the same rows, i.e. by
    //! a neighbor, a neighbor of a neighbor, or an element coupled to the same element of the other domain
    template<std::size_t i, std::size_t j>
    void color_(Dune::index_constant<i> domainI, Dune::index_constant<j> domainJ)
    {
        const auto& a = std::get<i>(adjacency_);
        const auto& stencilsI = this->couplingStencils(domainI); // elements of the other domain, for each element of this domain
        const auto& stencilsJ = this->couplingStencils(domainJ); // and the other way round

        auto& sets = std::get<i>(elementSets_);
        sets.clear();
        std::vector<int> colors(a.seeds.size(), -1);
        std::vector<std::size_t> usedBy; // for each color, the last element k (+1) that must not get it
        for (std::size_t k = 0; k < a.seeds.size(); ++k)
        {
            const auto exclude = [&](const std::size_t eIdx) { if (colors[eIdx] >= 0) usedBy[colors[eIdx]] = k + 1; };
            for (auto n = a.offsets[k]; n < a.offsets[k+1]; ++n)
                exclude(a.others[n]);
            if (const auto it = stencilsI.find(a.indices[k]); it != stencilsI.end())
                for (const auto dofJ : it->second)
                    for (const auto eIdx : stencilsJ.at(dofJ))
                        exclude(eIdx);

            std::size_t color = 0;
            while (color < usedBy.size() && usedBy[color] == k + 1)
                ++color;
            if (color == usedBy.size())
            {
                usedBy.push_back(0);
                sets.emplace_back();
            }
            colors[a.indices[k]] = color;
            sets[color].push_back(a.seeds[k]);
        }
    }

    std::vector<SegmentIntersections> intersections_; //!< for each root segment
    std::tuple<Adjacency<0>, Adjacency<1>> adjacency_;
    std::tuple<std::vector<std::vector<ElementSeed<0>>>, std::vector<std::vector<ElementSeed<1>>>> elementSets_;
};

/*!
 * \brief Like its parent (line coupling), the analytic coupling manager supports multithreaded assembly:
 *        addCouplingDerivatives only reads from the coupling manager and the problems.
 *        The trait is not inherited from the parent class, so without this the assembler silently assembles serially.
 */
template<class MDTraits>
struct CouplingManagerSupportsMultithreadedAssembly<AnalyticEmbedded1d3dCouplingManager<MDTraits>>
: public std::true_type {};

} // end namespace Dumux

#endif
