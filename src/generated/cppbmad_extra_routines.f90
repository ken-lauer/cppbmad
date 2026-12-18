module cppbmad_cppbmad_extra_routines

use bmad_interface
use bmad_struct
use fortran_cpp_utils
use precision_def ! , only: global_com, rp

use bmad_struct_proxy_mod
use array_desc_mod
use shim_util_mod

use cppbmad_ele_misalignments_mod, only: set_ele_misalignments


use, intrinsic :: iso_c_binding

implicit none

contains

subroutine fortran_set_ele_misalignments (ele, x_offset, y_offset, z_offset, x_pitch, y_pitch, &
    tilt, check_free, ok) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  real(c_double) :: x_offset  ! 0D_NOT_real
  real(c_double) :: y_offset  ! 0D_NOT_real
  real(c_double) :: z_offset  ! 0D_NOT_real
  real(c_double) :: x_pitch  ! 0D_NOT_real
  real(c_double) :: y_pitch  ! 0D_NOT_real
  real(c_double) :: tilt  ! 0D_NOT_real
  logical(c_bool), optional :: check_free  ! 0D_NOT_logical
  logical, target :: f_check_free
  logical, pointer :: f_check_free_ptr
  logical(c_bool) :: ok  ! 0D_NOT_logical
  call c_f_pointer(ele, f_ele)
  call opt_logical_in(check_free, f_check_free, f_check_free_ptr)
  ok = set_ele_misalignments(f_ele, x_offset, y_offset, z_offset, x_pitch, y_pitch, tilt, &
      f_check_free_ptr)

end subroutine

end module cppbmad_cppbmad_extra_routines
