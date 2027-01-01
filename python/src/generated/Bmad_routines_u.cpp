#include "pybmad/generated/Bmad_routines_u.hpp"

namespace nb = nanobind;
using namespace nanobind::literals;
using namespace Pybmad;

void init_Bmad_routines_u(nb::module_ &m) {
  m.def(
      "update_beta_after_energy_kicks",
      &Bmad::update_beta_after_energy_kicks,
      nb::arg("bunch"),
      nb::arg("pz_old"),
      R"""(Routine to make %beta and %vec(5) of the live particles consistent with %vec(6) after the wake
routines have kicked %vec(6). The particle time, %t, is left unchanged.
A particle whose momentum is zero or negative after the kick is marked as lost_pz$.
See update_beta_after_pz_kick for details.

The wake kicks change %vec(6) only. Tracking routines that use %beta, like the bmad_standard
lcavity tracking which converts to energy coordinates, would otherwise use the velocity from before
the kick. This shifts the arrival time of a particle in proportion to its energy kick, but with the
opposite sign to the actual change in velocity.

Parameters
----------
bunch : BunchStruct
    Bunch after the wake kicks.
    This parameter is an input/output and is modified in-place.
    As an output, bunch: Bunch with .beta and .vec(5) updated and .state set to lost_pz$ if needed.

pz_old : 1D array of float
    .vec(6) of each particle before the wake kicks.
)"""
  );
  m.def(
      "update_beta_after_pz_kick",
      &Bmad::update_beta_after_pz_kick,
      nb::arg("orbit"),
      nb::arg("pz_old"),
      R"""(Wrapper for Fortran routine update_beta_after_pz_kick

Parameters
----------
orbit : CoordStruct
    Particle after the kick.
    This parameter is an input/output and is modified in-place.
    As an output, orbit: Particle with .beta and .vec(5) updated and .state set to lost_pz$ if needed.

pz_old : float
    orbit.vec(6) before the kick.
)"""
  );
  m.def(
      "update_ele_from_fibre",
      &Bmad::update_ele_from_fibre,
      nb::arg("ele"),
      R"""(Routine to update a bmad lattice element when the associated PTC fibre has been modified.
Remember to call lattice_bookkeeper after calling this routine.

Parameters
----------
ele : EleStruct
    Element with corresponding ele.ptc_fibre fibre.
    This parameter is an input/output and is modified in-place.
    As an output, ele: Modified element.
)"""
  );
  m.def(
      "update_fibre_from_ele",
      &Bmad::update_fibre_from_ele,
      nb::arg("ele"),
      R"""(Wrapper for Fortran routine update_fibre_from_ele

Parameters
----------
ele : EleStruct
    Element with corresponding PTC fibre.

Returns
-------
survey_needed : bool
    Set True if a call to survey will be needed. Calling survey is avoided in this routine to save time if
    multiple elements are being updated.
)"""
  );
  m.def(
      "update_floor_angles",
      [](FloorPositionStruct &floor, FloorPositionStruct *floor0) {
        auto fn = static_cast<void (*)(FloorPositionStruct &, optional_ref<FloorPositionStruct>)>(
            &Bmad::update_floor_angles
        );
        return fn(floor, ptr_to_opt_ref(floor0));
      },
      nb::arg("floor"),
      nb::arg("floor0") = nb::none(),
      R"""(Wrapper for Fortran routine update_floor_angles

Parameters
----------
floor : FloorPositionStruct
    Position with input w matrix.
    This parameter is an input/output and is modified in-place.
    As an output, floor: Position with output angles.

floor0 : FloorPositionStruct, optional
    Reference position. There are two solutions related by: [theta, phi, psi] & [pi+theta, pi-phi, pi+psi] If
    floor0 is present, choose the solution "nearest" the angles in floor0.
)"""
  );
}
