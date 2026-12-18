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

#include <utility>
#include <dune/common/indices.hh>
#include <dumux/multidomain/embedded/couplingmanager1d3d.hh>

namespace Dumux {

template<class MDTraits>
class AnalyticEmbedded1d3dCouplingManager
: public Embedded1d3dCouplingManager<MDTraits, Embedded1d3dCouplingMode::Line>
{
    using ParentType = Embedded1d3dCouplingManager<MDTraits, Embedded1d3dCouplingMode::Line>;
    static constexpr auto bulkIdx = typename MDTraits::template SubDomain<0>::Index();
    static constexpr auto lowDimIdx = typename MDTraits::template SubDomain<1>::Index();

public:
    using ParentType::ParentType;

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
};

/*!
 * \brief Like its parent (line coupling), the analytic coupling manager supports multithreaded assembly:
 *        it holds no data of its own and addCouplingDerivatives only reads from the coupling manager and the problems.
 *        The trait is not inherited from the parent class, so without this the assembler silently assembles serially.
 */
template<class MDTraits>
struct CouplingManagerSupportsMultithreadedAssembly<AnalyticEmbedded1d3dCouplingManager<MDTraits>>
: public std::true_type {};

} // end namespace Dumux

#endif
