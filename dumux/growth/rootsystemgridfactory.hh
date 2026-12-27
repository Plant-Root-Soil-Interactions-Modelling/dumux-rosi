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
 * \brief A grid factory using a CRootBox root system
 */
#ifndef DUMUX_ROOTSYSTEM_GRIDFACTORY_HH
#define DUMUX_ROOTSYSTEM_GRIDFACTORY_HH

#include <algorithm>
#include <dune/foamgrid/foamgrid.hh>
#include <dune/grid/common/gridfactory.hh>
#include <MappedOrganism.h>

namespace Dumux {

namespace GrowthModule {

/**
 * Builds a grid (Dune::FoamGrid<1, 3>) from a root system (CPlantBox::Plant)
 *
 * use static member function: RootSystemGridFactory::makeGrid(Plant)
 */
class RootSystemGridFactory
{
    static constexpr int dim = 1;
    static constexpr int dimworld = 3;
    using GlobalPosition = Dune::FieldVector<double, dimworld>;

public:
    //! export grid type
    using Grid = Dune::FoamGrid<1, 3>;

    /**
     * make the grid from the initial root system
     *
     * @param rs                the plant
     * @param shootZ            z-coordinate of the root collar [cm]
     * @param artificialShoot   false: the first node (seed) is moved to shootZ and is the collar.
     *                          true: the first node stays where it is, and an extra segment connects it to a new collar node at shootZ
     *                          (as MappedPlant::enableExtraNode). Needed if several roots start at the first node: it is then no
     *                          boundary of the grid, and the collar boundary condition (transpiration) is never applied.
     *                          All node indices are shifted by one, use the same setting in CPlantBoxAdapter.
     */
    static std::shared_ptr<Grid> makeGrid(const CPlantBox::Plant& rs, double shootZ = 0., bool verbose = false, bool artificialShoot = false)
    {
        // the grid factory creates the grid
        if (verbose) std::cout << "RootSystemGridFactory: " << std::endl;
        Dune::GridFactory<Grid> factory;
        constexpr auto line = Dune::GeometryTypes::line;

        auto nodes = rs.getNodes();
        if (artificialShoot) {
            nodes.insert(nodes.begin(), CPlantBox::Vector3d(nodes[0].x, nodes[0].y, shootZ)); // new collar node
        } else {
            nodes[0].z = shootZ; // optionally, fix depth of first node
        }
        int counter = 0;
        for (const auto& n : nodes) {
            if (verbose) std::cout << "-- add vertex " << counter++ <<  " at " << n.toString() << std::endl;
            factory.insertVertex(convert_(n));
        }

        auto segments = rs.getSegments( CPlantBox::Organism::ot_stem);
        const auto rootSegments = rs.getSegments( CPlantBox::Organism::ot_root);
        segments.insert(segments.end(), rootSegments.begin(), rootSegments.end());
        if (artificialShoot) {
            for (auto& s : segments) { // shift
                s.x++;
                s.y++;
            }
            segments.push_back(CPlantBox::Vector2i(0, 1));
        }
        // The growth interface assumes that segment i ends in node i+1 (root2dune is the identity initially), but getSegments()
        // returns them root by root. Without sorting, segments get the age, order and radius of other segments.
        std::sort(segments.begin(), segments.end(), [](const auto& a, const auto& b) { return a.y < b.y; });
        for (const auto& s : segments) {
            if (verbose) std::cout << "-- add element with vertices " << s.toString() << std::endl;
            factory.insertElement(line, convert_(s));
        }

        return std::shared_ptr<Grid>(factory.createGrid());
    }

private:

    static GlobalPosition convert_(const CPlantBox::Vector3d& v, double scale = 0.01) {
        return GlobalPosition( { v.x * scale, v.y * scale, v.z * scale });
    }

    static std::vector<unsigned int> convert_(const CPlantBox::Vector2i& v) {
        return {static_cast<unsigned int>(v.x), static_cast<unsigned int>(v.y)};
    }

};

} // end namespace GridGrowth

} // end namespace Dumux

#endif
