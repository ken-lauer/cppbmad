! Hand-written helpers shared by the generated routine shims (*_routines.f90).
module shim_util_mod
  use, intrinsic :: iso_c_binding
  use fortran_cpp_utils, only: to_f_str
  use precision_def, only: rp, dp
  implicit none

  ! The shims pass these kinds straight through to Bmad as the C types the C++
  ! side declares (codegen/fortran.py PASSTHROUGH_NATIVE_TYPES). A mismatch makes
  ! these constant expressions divide by zero, failing the build.
  integer, parameter, private :: assert_rp_is_c_double = 1 / merge(1, 0, rp == c_double)
  integer, parameter, private :: assert_dp_is_c_double = 1 / merge(1, 0, dp == c_double)
  integer, parameter, private :: assert_int_is_c_int = 1 / merge(1, 0, kind(1) == c_int)
  integer, parameter, private :: assert_int8_is_c_int64 = 1 / merge(1, 0, c_int64_t == 8)
  integer, parameter, private :: assert_complex_rp = 1 / merge(1, 0, rp == c_double_complex)

contains

! Map an optional C bool to a default-kind logical that stays absent when the
! C side passed NULL: `p` is null (=> absent when passed to an optional dummy)
! or points at `native`, which must be a TARGET in the caller.
subroutine opt_logical_in(c, native, p)
  logical(c_bool), optional, intent(in) :: c
  logical, target, intent(inout) :: native
  logical, pointer, intent(out) :: p

  if (present(c)) then
    native = c
    p => native
  else
    p => null()
  endif
end subroutine

! As `opt_logical_in`, for NUL-terminated C strings copied into a fixed buffer.
subroutine opt_str_in(c, buf, p, copy_in)
  character(kind=c_char), optional, intent(in) :: c(*)
  character(len=4096), target, intent(inout) :: buf
  character(len=4096), pointer, intent(out) :: p
  logical, intent(in) :: copy_in

  if (present(c)) then
    buf = ''
    if (copy_in) call to_f_str(c, buf)
    p => buf
  else
    p => null()
  endif
end subroutine

! Copy an array of NUL-terminated C strings into Fortran strings; NULL entries become blank.
subroutine c_strs_to_f(c, f)
  type(c_ptr), intent(in) :: c(:)
  character(*), intent(out) :: f(:)
  character(kind=c_char), pointer :: p(:)
  integer :: i

  do i = 1, size(f)
    f(i) = ''
    if (.not. c_associated(c(i))) cycle
    call c_f_pointer(c(i), p, [huge(0)])
    call to_f_str(p, f(i))
  enddo
end subroutine

end module shim_util_mod
