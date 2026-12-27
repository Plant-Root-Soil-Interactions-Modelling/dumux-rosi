// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
/*****************************************************************************
 *   See the file COPYING for full copying permissions.                      *
 *                                                                           *
 *   This program is free software: you can redistribute it and/or modify    *
 *   it under the terms of the GNU General Public License as published by    *
 *   the Free Software Foundation, either version 2 of the License, or       *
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
 * \brief This file contains a growth algorithm using crootbox as a backend
 */
#ifndef DUMUX_GRIDGROWTH_HH
#define DUMUX_GRIDGROWTH_HH

#include <memory>

#include <dune/common/version.hh>
#include <dune/common/exceptions.hh>
#include <dune/grid/common/exceptions.hh>
#include <dune/geometry/type.hh>
#include <dune/grid/utility/persistentcontainer.hh>
#include <dumux/common/properties.hh>
#include <dumux/common/entitymap.hh>

#include "growthinterface.hh" // holds base class, and crootbox interface

namespace Dumux {

namespace GrowthModule {

/**
 * A class managing the growth of the grid (Dune::FoamGrid<1,3>) according to a some grow model implementing GrowthInterface
 */
template<class TypeTag>
class GridGrowth {

    using Grid = GetPropType<TypeTag, Properties::Grid>;
    using GridGeometry = GetPropType<TypeTag, Properties::GridGeometry>;
    using SolutionVector = GetPropType<TypeTag, Properties::SolutionVector>;
    using PrimaryVariables = GetPropType<TypeTag, Properties::PrimaryVariables>;
    using GridView = typename GridGeometry::GridView;
    using Element = typename GridView::template Codim<0>::Entity;
    using GlobalPosition = typename Element::Geometry::GlobalCoordinate;
    using PersistentContainer = Dune::PersistentContainer<Grid, PrimaryVariables>;
    using Growth = GrowthInterface<GlobalPosition>*;

public:

    //! constructs the grow
    GridGrowth(std::shared_ptr<Grid> grid, std::shared_ptr<GridGeometry> fvGridGeometry, Growth growth, SolutionVector& sol) :
        grid_(grid),
        fvGridGeometry_(fvGridGeometry),
        growth_(growth),
        indexToVertex_(*grid, fvGridGeometry->vertexMapper()),
        data_(*grid, 0),
        sol_(sol) {
        const auto& gv = grid->leafGridView();
        indexMap_.resize(gv.size(Grid::dimension));  // TODO: we assume that in the beginning the node indices are the same
        std::iota(indexMap_.begin(), indexMap_.end(), 0);
        std::iota(indexMapInv_.begin(), indexMapInv_.end(), 0);
    }

    //! a second vector (one entry per segment, e.g. the rate of change of the solution) that is transferred to the grown grid
    //! like the solution; it must live as long as this object
    void setAdditionalData(SolutionVector& v) {
        additional_ = &v;
        additionalData_ = std::make_unique<PersistentContainer>(*grid_, 0);
    }

    //! \param dt the time step size in seconds
    void grow(double dt) {

        // remember the old segment and vertex amount
        const auto& gv = grid_->leafGridView();
        const auto oldNumSegments = gv.size(0);
        const auto oldNumVertices = gv.size(Grid::dimension);

        //! store the old grid data
        storeData_();

        //! grow the root system
        growth_->simulate(dt);

        std::cout << "simulate \n" << std::flush;
        auto newNodes2 = growth_->newNodes();

        //! get nodes that changed their position
        auto updatedNodeIndices = growth_->updatedNodeIndices();
        auto updatedNodes = growth_->updatedNodes();
        assert((updatedNodeIndices.size() == updatedNodes.size()) && "GridGrowth: number of updated nodes <> updated indices"); // a little trust...
        for (unsigned int i = 0; i < updatedNodeIndices.size(); i++) {
            grid_->setPosition(indexToVertex_[getDuneIndex_(updatedNodeIndices[i])], updatedNodes[i]);
        }

        std::cout << "nodes moved \n" << std::flush;

        //! nodes and segments that have be added
        auto newNodes = growth_->newNodes();

        std::cout << "newNodes \n" << std::flush;

        auto newNodeIndices = growth_->newNodeIndices();

        std::cout << "newNodeIndices \n" << std::flush;


        auto newSegments = growth_->newSegments();

        std::cout << "growth interface worked \n" << std::flush;

        //! add them to the dune-foamgrid
        if (!newSegments.empty()) {

            // register new vertices
            std::vector<size_t> newNodeIndicesDune(newNodes.size());
            for (size_t i = 0; i < newNodes.size(); i++) {
                newNodeIndicesDune[i] = grid_->insertVertex(newNodes[i]);
                //! Do a check that newly inserted vertices are numbered consecutively in both dune and the growth model
                if (newNodeIndicesDune[i] != newNodeIndices[i]) {
                    DUNE_THROW(Dune::GridError, "Nodes are not consecutively numbered!");
                }
            }
            std::cout << "register new vertices \n" << std::flush;

            // insert the line elements
            for (size_t i = 0; i < newSegments.size(); i++) {
                const auto& s = newSegments[i];
                grid_->insertElement(Dune::GeometryTypes::line, { getDuneIndex_(s[0]), getDuneIndex_(s[1]) });
            }

            std::cout << "segments inserted \n" << std::flush;

            // this actually inserts the new vertices and segments

            grid_->preGrow();
            grid_->grow();

            // update grid geometry (updates the mappers)
            fvGridGeometry_->update(gv);

            // update the index maps
            indexMap_.resize(gv.size(Grid::dimension));
            indexMapInv_.resize(gv.size(Grid::dimension)); // inverse map

            std::cout << "someting \n" << std::flush;

            // update the actual index of new vertices, map growth model index to dune vertex index
            auto vMapper = fvGridGeometry_->vertexMapper();
            for (const auto& v : vertices(gv)) {
                if (vMapper.index(v) >= oldNumVertices) {
                    auto insertionIdx = grid_->growthInsertionIndex(v);
                    auto vIdx = vMapper.index(v);
                    indexMap_.at(insertionIdx) = vIdx; // indexMap[rIdx] = vIdx
                    indexMapInv_.at(vIdx) = insertionIdx; // indexMapInv[vIdx] = rIdx
                    // std::cout << " vertex: growth insertion index " << insertionIdx << ", final index " << vIdx << "\n"<< std::flush;
                }
            }

            std::cout << "update vMapper \n" << std::flush;

            // update the actual index the new elements, map growth model segment index to dune element index
            auto eMapper = fvGridGeometry_->elementMapper();
            growth_->root2dune.resize(gv.size(0));
            for (const auto& e : elements(gv)) {
                if (e.isNew()) {
                    auto eIdx = eMapper.index(e);
                    auto insertionIdx = grid_->growthInsertionIndex(e); // not working //?
                    auto i0 = vMapper.subIndex(e, 0, 1);
                    auto i1 = vMapper.subIndex(e, 1, 1);
                    auto insertionIdx2 = std::max(indexMapInv_[i0],indexMapInv_[i1])-1;
                    // the bigger rIdx is the one created later (segment tip)
                    // rIdx - 1  = root box segment index, where rIdx is the rootbox node index
                    // std::cout << " element: growth insertion index " << insertionIdx << " vs. " << insertionIdx2 << ", final index " << eIdx << "\n"<< std::flush;
                    growth_->root2dune[insertionIdx2] = eIdx; // root2dune[rIdx] = eIdx
                }
            }

            std::cout << "update eMapper \n" << std::flush;

            // also update the index to vertex map
            indexToVertex_.update(fvGridGeometry_->vertexMapper());

            // restore the old grid data and initialize new data
            reconstructData_();

            std::cout << "reconstruct \n" << std::flush;

            // cleanup grid after growth
            grid_->postGrow();

            std::cout << "postGrow \n" << std::flush;

        } else if constexpr (getPropValue<TypeTag, Properties::EnableGridGeometryCache>()) {
            // no new segments, but moved tips: a cached grid geometry stores centers, areas and volumes
            if (!updatedNodes.empty()) {
                fvGridGeometry_->update(gv);
            }
        }

        std::cout << "segments inserted \n" << std::flush;


        // check if all segments could be inserted
        if (oldNumSegments + newSegments.size() != gv.size(0)) {
            DUNE_THROW(Dune::GridError, "Not all segments could be inserted!");
        }

    }

private:

    /*!
     * dune vertex index from a root model node index
     */
    unsigned int getDuneIndex_(int cRootBoxIdx) {
        if (cRootBoxIdx >= indexMap_.size()) {
            return static_cast<unsigned int>(cRootBoxIdx); //! new vertices have to same numbering during insertion
        } else {
            return indexMap_[cRootBoxIdx];
        }
    }

    /*!
     * Store the primary variables of the old grid into data_
     */
    void storeData_() {
        data_.resize();
        const auto& gv = grid_->leafGridView();
        for (const auto& element : elements(gv)) {
            const auto eIdx = fvGridGeometry_->elementMapper().index(element);
            data_[element] = sol_[eIdx];
        }
        if (additional_) {
            additionalData_->resize();
            for (const auto& element : elements(gv)) {
                (*additionalData_)[element] = (*additional_)[fvGridGeometry_->elementMapper().index(element)];
            }
        }
    }

    /*!
     * Reconstruct missing primary variables (where elements are created/deleted)
     * \param problem The current problem
     */
    void reconstructData_() {
        data_.resize();
        const auto& gv = grid_->leafGridView();
        sol_.resize(gv.size(0));
        if (additional_) {
            additionalData_->resize();
            additional_->resize(gv.size(0));
        }
        const auto& eMapper = fvGridGeometry_->elementMapper();
        std::vector<bool> isSet(gv.size(0), false);
        for (const auto& element : elements(gv)) { // old elements get their old variables assigned
            if (!element.isNew()) { // get your primary variables from the map
                const auto eIdx = eMapper.index(element);
                sol_[eIdx] = data_[element];
                if (additional_) {
                    (*additional_)[eIdx] = (*additionalData_)[element];
                }
                isSet[eIdx] = true;
            }
        }
        // new elements get the value of the neighbouring segment they grow from;
        // repeated, so that chains of new segments (several new tip or lateral segments) are filled from the old segment onwards
        bool changed = true;
        while (changed) {
            changed = false;
            for (const auto& element : elements(gv)) {
                const auto eIdx = eMapper.index(element);
                if (isSet[eIdx]) {
                    continue;
                }
                for (const auto& intersection : intersections(gv, element)) {
                    if (intersection.neighbor()) {
                        const auto nIdx = eMapper.index(intersection.outside());
                        if (isSet[nIdx]) {
                            sol_[eIdx] = sol_[nIdx];
                            if (additional_) {
                                (*additional_)[eIdx] = (*additional_)[nIdx];
                            }
                            isSet[eIdx] = true;
                            changed = true;
                            break;
                        }
                    }
                }
            }
        }
        for (std::size_t eIdx = 0; eIdx < isSet.size(); eIdx++) { // fallback: new segment not connected to any old one
            if (!isSet[eIdx]) {
                sol_[eIdx] = -10000;
                if (additional_) {
                    (*additional_)[eIdx] = 0.;
                }
            }
        }
        // reset entries in restrictionmap
        data_.resize(typename PersistentContainer::Value());
        data_.shrinkToFit();
        data_.fill(typename PersistentContainer::Value());
        if (additional_) {
            additionalData_->resize(typename PersistentContainer::Value());
            additionalData_->shrinkToFit();
            additionalData_->fill(typename PersistentContainer::Value());
        }
    }

    std::shared_ptr<Grid> grid_; //! the dune-foamgrid
    std::shared_ptr<GridGeometry> fvGridGeometry_; //! fv grid geometry
    Growth growth_;

    // index mapping stuff
    EntityMap<Grid, Grid::dimension> indexToVertex_; //! a map from dune vertex indices to vertex entitites (?)
    std::vector<size_t> indexMap_; //! a map from crootbox node indices to foamgrid vertex indices
    std::vector<size_t> indexMapInv_;

    PersistentContainer data_; //! data container with persistent ids as key to transfer element data from old to new grid

    SolutionVector* additional_ = nullptr; //! optional second vector to transfer, see setAdditionalData
    std::unique_ptr<PersistentContainer> additionalData_;

    SolutionVector& sol_; // the data (non-const) to transfer from the old to the new grid
};

} // end namespace GridGrowth

} // end namespace Dumux

#endif
