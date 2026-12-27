// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
#ifndef DUMUX_RICHARDSNC_DERIVATIVE_VOLUME_VARIABLES_HH
#define DUMUX_RICHARDSNC_DERIVATIVE_VOLUME_VARIABLES_HH

namespace Dumux {

/*!
 * \brief Volume variables that also store the derivatives of the material law, for the analytic Jacobian
 *        (dumux/porousmediumflow/compositional/localresidual.hh uses them if they are available).
 *
 * Otherwise, the derivatives are evaluated at every face for both neighbouring cells: 12 times per cell in 3d, with several
 * calls of pow each. Only worthwhile with cached grid volume variables (EnableGridVolumeVariablesCache).
 *
 * \tparam BaseVolumeVariables e.g. RichardsNCVolumeVariables
 */
template<class BaseVolumeVariables>
class DerivativeVolumeVariables : public BaseVolumeVariables
{
    using Scalar = typename BaseVolumeVariables::PrimaryVariables::value_type;

public:
    template<class ElemSol, class Problem, class Element, class Scv>
    void update(const ElemSol& elemSol, const Problem& problem, const Element& element, const Scv& scv)
    {
        BaseVolumeVariables::update(elemSol, problem, element, scv);
        const auto fluidMatrixInteraction = problem.spatialParams().fluidMatrixInteraction(element, scv, elemSol);
        dsw_dpc_ = fluidMatrixInteraction.dsw_dpc(this->capillaryPressure());
        dkrw_dsw_ = fluidMatrixInteraction.dkrw_dsw(this->saturation(0));
    }

    //! derivative of the water saturation with respect to the capillary pressure [1/Pa]
    Scalar dsw_dpc() const { return dsw_dpc_; }

    //! derivative of the relative permeability with respect to the water saturation [1]
    Scalar dkrw_dsw() const { return dkrw_dsw_; }

private:
    Scalar dsw_dpc_ = 0.0;
    Scalar dkrw_dsw_ = 0.0;
};

} // end namespace Dumux

#endif
