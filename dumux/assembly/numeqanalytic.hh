// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
/*!
 * \file
 * \ingroup Assembly
 * \brief Number of equations assembled analytically by the analytic local assembler
 */
#ifndef DUMUX_NUM_EQ_ANALYTIC_HH
#define DUMUX_NUM_EQ_ANALYTIC_HH

#include <type_traits>

namespace Dumux {
namespace Detail {

/*!
 * \brief Number of equations (the first ones) assembled analytically by the analytic local assembler,
 *        the remaining equations are assembled by numeric differentiation.
 *        Taken from ModelTraits::numEqAnalytic() if the model traits define it, otherwise 1 (water only).
 */
template<class ModelTraits, class = void>
struct NumEqAnalytic
{ static constexpr int value = 1; };

template<class ModelTraits>
struct NumEqAnalytic<ModelTraits, std::void_t<decltype(ModelTraits::numEqAnalytic())>>
{ static constexpr int value = ModelTraits::numEqAnalytic(); };

} // end namespace Detail
} // end namespace Dumux

#endif
