module cppbmad_cppbmad_test_routines

use bmad_interface
use bmad_struct
use fortran_cpp_utils
use precision_def ! , only: global_com, rp

use bmad_struct_proxy_mod
use array_desc_mod
use shim_util_mod

use cppbmad_test_mod, only: test_arg_order, test_bunch_struct_array, test_bunch_struct_scalar, &
    test_character_array, test_character_fixed_array, test_character_scalar, &
    test_complex_array, test_complex_scalar, test_dirty_stack, test_fn_complex, &
    test_fn_integer, test_fn_integer8, test_fn_logical, test_fn_optional, test_fn_real, &
    test_fn_real16, test_integer8_array, test_integer8_scalar, test_integer_array, &
    test_integer_scalar, test_kinds_inout, test_logical_array, test_logical_scalar, &
    test_out_opt, test_real16_scalar, test_real_array, test_real_scalar, test_unset_out


use, intrinsic :: iso_c_binding

implicit none

contains

subroutine fortran_test_arg_order (a, b_opt, c, d_opt, e_opt, total, presence) bind(c)

  integer(c_int) :: a  ! 0D_NOT_integer
  integer(c_int), optional :: b_opt  ! 0D_NOT_integer
  integer(c_int) :: c  ! 0D_NOT_integer
  real(c_double), optional :: d_opt  ! 0D_NOT_real
  logical(c_bool), optional :: e_opt  ! 0D_NOT_logical
  logical, target :: f_e_opt
  logical, pointer :: f_e_opt_ptr
  integer(c_int) :: total  ! 0D_NOT_integer
  integer(c_int) :: presence  ! 0D_NOT_integer
  call opt_logical_in(e_opt, f_e_opt, f_e_opt_ptr)
  call test_arg_order(a, b_opt, c, d_opt, f_e_opt_ptr, total, presence)

end subroutine
subroutine fortran_test_bunch_struct_array (arr_in, arr_inout, arr_out, opt_status, arr_in_opt, &
    arr_inout_opt) bind(c)

  use bmad_struct, only: bunch_struct
  type(array_descriptor_t), intent(in) :: arr_in
  type(bunch_struct), pointer :: f_arr_in(:)
  type(bunch_struct), pointer :: f_arr_in_ptr(:)
  type(array_descriptor_t), intent(in) :: arr_inout
  type(bunch_struct), pointer :: f_arr_inout(:)
  type(bunch_struct), pointer :: f_arr_inout_ptr(:)
  type(c_ptr), intent(in), value :: arr_out
  type(bunch_struct_container_alloc), pointer :: f_arr_out
  type(array_descriptor_t), intent(in) :: opt_status
  integer :: f_opt_status(2)
  integer(c_int), pointer :: f_opt_status_ptr(:)
  type(array_descriptor_t), intent(in) :: arr_in_opt
  type(bunch_struct), pointer :: f_arr_in_opt(:)
  type(bunch_struct), pointer :: f_arr_in_opt_ptr(:)
  type(array_descriptor_t), intent(in) :: arr_inout_opt
  type(bunch_struct), pointer :: f_arr_inout_opt(:)
  type(bunch_struct), pointer :: f_arr_inout_opt_ptr(:)
  !! type array (1D_NOT_type)
  if (c_associated(arr_in%data_ptr)) then
    call c_f_pointer(arr_in%data_ptr, f_arr_in_ptr, [arr_in%dims(1)])
    f_arr_in => f_arr_in_ptr
  else
    f_arr_in => null()
  endif
  !! type array (1D_NOT_type)
  if (c_associated(arr_inout%data_ptr)) then
    call c_f_pointer(arr_inout%data_ptr, f_arr_inout_ptr, [arr_inout%dims(1)])
    f_arr_inout => f_arr_inout_ptr
  else
    f_arr_inout => null()
  endif
  nullify(f_arr_out)
  if (c_associated(arr_out))   call c_f_pointer(arr_out, f_arr_out)
  !! general array (1D_NOT_integer) out
  if (c_associated(opt_status%data_ptr)) then
    call c_f_pointer(opt_status%data_ptr, f_opt_status_ptr, [opt_status%dims(1)])
    ! output-only
  else
    f_opt_status_ptr => null()
  endif
  !! type array (1D_NOT_type)
  if (c_associated(arr_in_opt%data_ptr)) then
    call c_f_pointer(arr_in_opt%data_ptr, f_arr_in_opt_ptr, [arr_in_opt%dims(1)])
    f_arr_in_opt => f_arr_in_opt_ptr
  else
    f_arr_in_opt => null()
  endif
  !! type array (1D_NOT_type)
  if (c_associated(arr_inout_opt%data_ptr)) then
    call c_f_pointer(arr_inout_opt%data_ptr, f_arr_inout_opt_ptr, [arr_inout_opt%dims(1)])
    f_arr_inout_opt => f_arr_inout_opt_ptr
  else
    f_arr_inout_opt => null()
  endif
  call test_bunch_struct_array(f_arr_in, f_arr_inout, f_arr_out%data, f_opt_status, &
      f_arr_in_opt, f_arr_inout_opt)

  ! out: f_opt_status 1D_NOT_integer
  if (c_associated(opt_status%data_ptr)) then
    call c_f_pointer(opt_status%data_ptr, f_opt_status_ptr, [opt_status%dims(1)])
    f_opt_status_ptr = f_opt_status(:)
  endif
end subroutine
subroutine fortran_test_bunch_struct_scalar (val_in, val_inout, val_out, opt_status, &
    val_in_opt, val_inout_opt) bind(c)

  use bmad_struct, only: bunch_struct
  type(c_ptr), value :: val_in  ! 0D_NOT_type
  type(bunch_struct), pointer :: f_val_in
  type(c_ptr), value :: val_inout  ! 0D_NOT_type
  type(bunch_struct), pointer :: f_val_inout
  type(c_ptr), value :: val_out  ! 0D_NOT_type
  type(bunch_struct), pointer :: f_val_out
  type(array_descriptor_t), intent(in) :: opt_status
  integer :: f_opt_status(2)
  integer(c_int), pointer :: f_opt_status_ptr(:)
  type(c_ptr), value :: val_in_opt  ! 0D_NOT_type
  type(bunch_struct), pointer :: f_val_in_opt
  type(c_ptr), value :: val_inout_opt  ! 0D_NOT_type
  type(bunch_struct), pointer :: f_val_inout_opt
  call c_f_pointer(val_in, f_val_in)
  call c_f_pointer(val_inout, f_val_inout)
  call c_f_pointer(val_out, f_val_out)
  !! general array (1D_NOT_integer) out
  if (c_associated(opt_status%data_ptr)) then
    call c_f_pointer(opt_status%data_ptr, f_opt_status_ptr, [opt_status%dims(1)])
    ! output-only
  else
    f_opt_status_ptr => null()
  endif
  nullify(f_val_in_opt)
  if (c_associated(val_in_opt))   call c_f_pointer(val_in_opt, f_val_in_opt)
  nullify(f_val_inout_opt)
  if (c_associated(val_inout_opt))   call c_f_pointer(val_inout_opt, f_val_inout_opt)
  call test_bunch_struct_scalar(f_val_in, f_val_inout, f_val_out, f_opt_status, f_val_in_opt, &
      f_val_inout_opt)

  ! out: f_opt_status 1D_NOT_integer
  if (c_associated(opt_status%data_ptr)) then
    call c_f_pointer(opt_status%data_ptr, f_opt_status_ptr, [opt_status%dims(1)])
    f_opt_status_ptr = f_opt_status(:)
  endif
end subroutine
subroutine fortran_test_character_array (arr_in, arr_inout, arr_out, opt_status, arr_in_opt, &
    arr_inout_opt) bind(c)

  type(c_ptr), intent(in), value :: arr_in
  type(character_container_alloc), pointer :: f_arr_in
  character(200), allocatable :: f_arr_in_local(:)
  type(c_ptr), intent(in), value :: arr_inout
  type(character_container_alloc), pointer :: f_arr_inout
  character(200), allocatable :: f_arr_inout_local(:)
  type(c_ptr), intent(in), value :: arr_out
  type(character_container_alloc), pointer :: f_arr_out
  character(200), allocatable :: f_arr_out_local(:)
  type(array_descriptor_t), intent(in) :: opt_status
  integer :: f_opt_status(2)
  integer(c_int), pointer :: f_opt_status_ptr(:)
  type(c_ptr), intent(in), value :: arr_in_opt
  type(character_container_alloc), pointer :: f_arr_in_opt
  character(200), allocatable :: f_arr_in_opt_local(:)
  type(c_ptr), intent(in), value :: arr_inout_opt
  type(character_container_alloc), pointer :: f_arr_inout_opt
  character(200), allocatable :: f_arr_inout_opt_local(:)
  nullify(f_arr_in)
  if (c_associated(arr_in))   call c_f_pointer(arr_in, f_arr_in)
  if (associated(f_arr_in)) then
    if (allocated(f_arr_in%data)) then
      allocate(f_arr_in_local, mold=f_arr_in%data)
      f_arr_in_local = f_arr_in%data
    endif
  endif
  nullify(f_arr_inout)
  if (c_associated(arr_inout))   call c_f_pointer(arr_inout, f_arr_inout)
  if (associated(f_arr_inout)) then
    if (allocated(f_arr_inout%data)) then
      allocate(f_arr_inout_local, mold=f_arr_inout%data)
      f_arr_inout_local = f_arr_inout%data
    endif
  endif
  nullify(f_arr_out)
  if (c_associated(arr_out))   call c_f_pointer(arr_out, f_arr_out)
  !! general array (1D_NOT_integer) out
  if (c_associated(opt_status%data_ptr)) then
    call c_f_pointer(opt_status%data_ptr, f_opt_status_ptr, [opt_status%dims(1)])
    ! output-only
  else
    f_opt_status_ptr => null()
  endif
  nullify(f_arr_in_opt)
  if (c_associated(arr_in_opt))   call c_f_pointer(arr_in_opt, f_arr_in_opt)
  if (associated(f_arr_in_opt)) then
    if (allocated(f_arr_in_opt%data)) then
      allocate(f_arr_in_opt_local, mold=f_arr_in_opt%data)
      f_arr_in_opt_local = f_arr_in_opt%data
    endif
  endif
  nullify(f_arr_inout_opt)
  if (c_associated(arr_inout_opt))   call c_f_pointer(arr_inout_opt, f_arr_inout_opt)
  if (associated(f_arr_inout_opt)) then
    if (allocated(f_arr_inout_opt%data)) then
      allocate(f_arr_inout_opt_local, mold=f_arr_inout_opt%data)
      f_arr_inout_opt_local = f_arr_inout_opt%data
    endif
  endif
  call test_character_array(f_arr_in_local, f_arr_inout_local, f_arr_out_local, f_opt_status, &
      f_arr_in_opt_local, f_arr_inout_opt_local)

  !! copy allocatable character result into container
  if (associated(f_arr_in)) then
    if (allocated(f_arr_in_local)) then
      if (allocated(f_arr_in%data)) deallocate(f_arr_in%data)
      allocate(f_arr_in%data, source=f_arr_in_local)
    endif
  endif
  !! copy allocatable character result into container
  if (associated(f_arr_inout)) then
    if (allocated(f_arr_inout_local)) then
      if (allocated(f_arr_inout%data)) deallocate(f_arr_inout%data)
      allocate(f_arr_inout%data, source=f_arr_inout_local)
    endif
  endif
  !! copy allocatable character result into container
  if (associated(f_arr_out)) then
    if (allocated(f_arr_out_local)) then
      if (allocated(f_arr_out%data)) deallocate(f_arr_out%data)
      allocate(f_arr_out%data, source=f_arr_out_local)
    endif
  endif
  ! out: f_opt_status 1D_NOT_integer
  if (c_associated(opt_status%data_ptr)) then
    call c_f_pointer(opt_status%data_ptr, f_opt_status_ptr, [opt_status%dims(1)])
    f_opt_status_ptr = f_opt_status(:)
  endif
  !! copy allocatable character result into container
  if (associated(f_arr_in_opt)) then
    if (allocated(f_arr_in_opt_local)) then
      if (allocated(f_arr_in_opt%data)) deallocate(f_arr_in_opt%data)
      allocate(f_arr_in_opt%data, source=f_arr_in_opt_local)
    endif
  endif
  !! copy allocatable character result into container
  if (associated(f_arr_inout_opt)) then
    if (allocated(f_arr_inout_opt_local)) then
      if (allocated(f_arr_inout_opt%data)) deallocate(f_arr_inout_opt%data)
      allocate(f_arr_inout_opt%data, source=f_arr_inout_opt_local)
    endif
  endif
end subroutine
subroutine fortran_test_character_fixed_array (names, joined, opt_status, names_opt) bind(c)

  type(c_ptr), intent(in) :: names(3)
  character(len=4096), target :: f_names(3)
  character(kind=c_char) :: joined(*)
  character(len=4096), target :: f_joined
  type(array_descriptor_t), intent(in) :: opt_status
  integer :: f_opt_status(1)
  integer(c_int), pointer :: f_opt_status_ptr(:)
  type(c_ptr), intent(in), optional :: names_opt(2)
  character(len=4096), target :: f_names_opt(2)
  character(len=4096), pointer :: f_names_opt_ptr(:)
  call c_strs_to_f(names, f_names)
  !! general array (1D_NOT_integer) out
  if (c_associated(opt_status%data_ptr)) then
    call c_f_pointer(opt_status%data_ptr, f_opt_status_ptr, [opt_status%dims(1)])
    ! output-only
  else
    f_opt_status_ptr => null()
  endif
  if (present(names_opt)) then
    call c_strs_to_f(names_opt, f_names_opt)
    f_names_opt_ptr => f_names_opt
  else
    f_names_opt_ptr => null()
  endif
  call test_character_fixed_array(f_names, f_joined, f_opt_status, f_names_opt_ptr)

  call to_c_str(f_joined, joined)
  ! out: f_opt_status 1D_NOT_integer
  if (c_associated(opt_status%data_ptr)) then
    call c_f_pointer(opt_status%data_ptr, f_opt_status_ptr, [opt_status%dims(1)])
    f_opt_status_ptr = f_opt_status(:)
  endif
end subroutine
subroutine fortran_test_character_scalar (val_in, val_inout, val_out, opt_status, val_in_opt, &
    val_inout_opt) bind(c)

  character(kind=c_char) :: val_in(*)
  character(len=4096), target :: f_val_in
  character(kind=c_char) :: val_inout(*)
  character(len=4096), target :: f_val_inout
  character(kind=c_char) :: val_out(*)
  character(len=4096), target :: f_val_out
  type(array_descriptor_t), intent(in) :: opt_status
  integer :: f_opt_status(2)
  integer(c_int), pointer :: f_opt_status_ptr(:)
  character(kind=c_char), optional :: val_in_opt(*)
  character(len=4096), target :: f_val_in_opt
  character(len=4096), pointer :: f_val_in_opt_call_ptr
  character(kind=c_char), optional :: val_inout_opt(*)
  character(len=4096), target :: f_val_inout_opt
  character(len=4096), pointer :: f_val_inout_opt_call_ptr
  call to_f_str(val_in, f_val_in)
  call to_f_str(val_inout, f_val_inout)
  !! general array (1D_NOT_integer) out
  if (c_associated(opt_status%data_ptr)) then
    call c_f_pointer(opt_status%data_ptr, f_opt_status_ptr, [opt_status%dims(1)])
    ! output-only
  else
    f_opt_status_ptr => null()
  endif
  call opt_str_in(val_in_opt, f_val_in_opt, f_val_in_opt_call_ptr, .true.)
  call opt_str_in(val_inout_opt, f_val_inout_opt, f_val_inout_opt_call_ptr, .true.)
  call test_character_scalar(f_val_in, f_val_inout, f_val_out, f_opt_status, &
      f_val_in_opt_call_ptr, f_val_inout_opt_call_ptr)

  call to_c_str(f_val_inout, val_inout)
  call to_c_str(f_val_out, val_out)
  ! out: f_opt_status 1D_NOT_integer
  if (c_associated(opt_status%data_ptr)) then
    call c_f_pointer(opt_status%data_ptr, f_opt_status_ptr, [opt_status%dims(1)])
    f_opt_status_ptr = f_opt_status(:)
  endif
  if (present(val_inout_opt)) call to_c_str(f_val_inout_opt, val_inout_opt)
end subroutine
subroutine fortran_test_complex_array (arr_in, arr_inout, arr_out, opt_status, arr_in_opt, &
    arr_inout_opt) bind(c)

  type(array_descriptor_t), intent(in) :: arr_in
  complex(rp), pointer :: f_arr_in(:)
  complex(c_double_complex), pointer :: f_arr_in_ptr(:)
  type(array_descriptor_t), intent(in) :: arr_inout
  complex(rp), pointer :: f_arr_inout(:)
  complex(c_double_complex), pointer :: f_arr_inout_ptr(:)
  type(c_ptr), intent(in), value :: arr_out
  type(complex_container_alloc), pointer :: f_arr_out
  type(array_descriptor_t), intent(in) :: opt_status
  integer :: f_opt_status(2)
  integer(c_int), pointer :: f_opt_status_ptr(:)
  type(array_descriptor_t), intent(in) :: arr_in_opt
  complex(rp), pointer :: f_arr_in_opt(:)
  complex(c_double_complex), pointer :: f_arr_in_opt_ptr(:)
  type(array_descriptor_t), intent(in) :: arr_inout_opt
  complex(rp), pointer :: f_arr_inout_opt(:)
  complex(c_double_complex), pointer :: f_arr_inout_opt_ptr(:)
  !! general array (1D_NOT_complex) in
  if (c_associated(arr_in%data_ptr)) then
    call c_f_pointer(arr_in%data_ptr, f_arr_in_ptr, [arr_in%dims(1)])
    f_arr_in => f_arr_in_ptr
  else
    f_arr_in => null()
  endif
  !! general array (1D_NOT_complex) inout
  if (c_associated(arr_inout%data_ptr)) then
    call c_f_pointer(arr_inout%data_ptr, f_arr_inout_ptr, [arr_inout%dims(1)])
    f_arr_inout => f_arr_inout_ptr
  else
    f_arr_inout => null()
  endif
  nullify(f_arr_out)
  if (c_associated(arr_out))   call c_f_pointer(arr_out, f_arr_out)
  !! general array (1D_NOT_integer) out
  if (c_associated(opt_status%data_ptr)) then
    call c_f_pointer(opt_status%data_ptr, f_opt_status_ptr, [opt_status%dims(1)])
    ! output-only
  else
    f_opt_status_ptr => null()
  endif
  !! general array (1D_NOT_complex) in
  if (c_associated(arr_in_opt%data_ptr)) then
    call c_f_pointer(arr_in_opt%data_ptr, f_arr_in_opt_ptr, [arr_in_opt%dims(1)])
    f_arr_in_opt => f_arr_in_opt_ptr
  else
    f_arr_in_opt => null()
  endif
  !! general array (1D_NOT_complex) inout
  if (c_associated(arr_inout_opt%data_ptr)) then
    call c_f_pointer(arr_inout_opt%data_ptr, f_arr_inout_opt_ptr, [arr_inout_opt%dims(1)])
    f_arr_inout_opt => f_arr_inout_opt_ptr
  else
    f_arr_inout_opt => null()
  endif
  call test_complex_array(f_arr_in, f_arr_inout, f_arr_out%data, f_opt_status, f_arr_in_opt, &
      f_arr_inout_opt)

  ! out: f_opt_status 1D_NOT_integer
  if (c_associated(opt_status%data_ptr)) then
    call c_f_pointer(opt_status%data_ptr, f_opt_status_ptr, [opt_status%dims(1)])
    f_opt_status_ptr = f_opt_status(:)
  endif
end subroutine
subroutine fortran_test_complex_scalar (val_in, val_inout, val_out, opt_status, val_in_opt, &
    val_inout_opt) bind(c)

  complex(c_double_complex) :: val_in  ! 0D_NOT_complex
  complex(c_double_complex) :: val_inout  ! 0D_NOT_complex
  complex(c_double_complex) :: val_out  ! 0D_NOT_complex
  type(array_descriptor_t), intent(in) :: opt_status
  integer :: f_opt_status(2)
  integer(c_int), pointer :: f_opt_status_ptr(:)
  complex(c_double_complex), optional :: val_in_opt  ! 0D_NOT_complex
  complex(c_double_complex), optional :: val_inout_opt  ! 0D_NOT_complex
  !! general array (1D_NOT_integer) out
  if (c_associated(opt_status%data_ptr)) then
    call c_f_pointer(opt_status%data_ptr, f_opt_status_ptr, [opt_status%dims(1)])
    ! output-only
  else
    f_opt_status_ptr => null()
  endif
  call test_complex_scalar(val_in, val_inout, val_out, f_opt_status, val_in_opt, val_inout_opt)

  ! out: f_opt_status 1D_NOT_integer
  if (c_associated(opt_status%data_ptr)) then
    call c_f_pointer(opt_status%data_ptr, f_opt_status_ptr, [opt_status%dims(1)])
    f_opt_status_ptr = f_opt_status(:)
  endif
end subroutine
subroutine fortran_test_dirty_stack (checksum) bind(c)

  integer(c_int) :: checksum  ! 0D_NOT_integer
  call test_dirty_stack(checksum)

end subroutine
subroutine fortran_test_fn_complex (x, y) bind(c)

  complex(c_double_complex) :: x  ! 0D_NOT_complex
  complex(c_double_complex) :: y  ! 0D_NOT_complex
  y = test_fn_complex(x)

end subroutine
subroutine fortran_test_fn_integer (x, y) bind(c)

  integer(c_int) :: x  ! 0D_NOT_integer
  integer(c_int) :: y  ! 0D_NOT_integer
  y = test_fn_integer(x)

end subroutine
subroutine fortran_test_fn_integer8 (x, y) bind(c)

  integer(c_int64_t) :: x  ! 0D_NOT_integer8
  integer(c_int64_t) :: y  ! 0D_NOT_integer8
  y = test_fn_integer8(x)

end subroutine
subroutine fortran_test_fn_logical (x, y) bind(c)

  logical(c_bool) :: x  ! 0D_NOT_logical
  logical :: f_x
  logical(c_bool) :: y  ! 0D_NOT_logical
  f_x = x
  y = test_fn_logical(f_x)

end subroutine
subroutine fortran_test_fn_optional (x, scale, y) bind(c)

  real(c_double) :: x  ! 0D_NOT_real
  real(c_double), optional :: scale  ! 0D_NOT_real
  real(c_double) :: y  ! 0D_NOT_real
  y = test_fn_optional(x, scale)

end subroutine
subroutine fortran_test_fn_real (x, y) bind(c)

  real(c_double) :: x  ! 0D_NOT_real
  real(c_double) :: y  ! 0D_NOT_real
  y = test_fn_real(x)

end subroutine
subroutine fortran_test_fn_real16 (x, y) bind(c)

  real(c_long_double) :: x  ! 0D_NOT_real16
  real(qp) :: f_x
  real(c_long_double) :: y  ! 0D_NOT_real16
  f_x = x
  y = test_fn_real16(f_x)

end subroutine
subroutine fortran_test_integer8_array (arr_in, arr_inout, arr_out, opt_status, arr_in_opt, &
    arr_inout_opt) bind(c)

  type(array_descriptor_t), intent(in) :: arr_in
  integer(8), pointer :: f_arr_in(:)
  integer(c_int64_t), pointer :: f_arr_in_ptr(:)
  type(array_descriptor_t), intent(in) :: arr_inout
  integer(8), pointer :: f_arr_inout(:)
  integer(c_int64_t), pointer :: f_arr_inout_ptr(:)
  type(c_ptr), intent(in), value :: arr_out
  type(integer8_container_alloc), pointer :: f_arr_out
  type(array_descriptor_t), intent(in) :: opt_status
  integer :: f_opt_status(2)
  integer(c_int), pointer :: f_opt_status_ptr(:)
  type(array_descriptor_t), intent(in) :: arr_in_opt
  integer(8), pointer :: f_arr_in_opt(:)
  integer(c_int64_t), pointer :: f_arr_in_opt_ptr(:)
  type(array_descriptor_t), intent(in) :: arr_inout_opt
  integer(8), pointer :: f_arr_inout_opt(:)
  integer(c_int64_t), pointer :: f_arr_inout_opt_ptr(:)
  !! general array (1D_NOT_integer8) in
  if (c_associated(arr_in%data_ptr)) then
    call c_f_pointer(arr_in%data_ptr, f_arr_in_ptr, [arr_in%dims(1)])
    f_arr_in => f_arr_in_ptr
  else
    f_arr_in => null()
  endif
  !! general array (1D_NOT_integer8) inout
  if (c_associated(arr_inout%data_ptr)) then
    call c_f_pointer(arr_inout%data_ptr, f_arr_inout_ptr, [arr_inout%dims(1)])
    f_arr_inout => f_arr_inout_ptr
  else
    f_arr_inout => null()
  endif
  nullify(f_arr_out)
  if (c_associated(arr_out))   call c_f_pointer(arr_out, f_arr_out)
  !! general array (1D_NOT_integer) out
  if (c_associated(opt_status%data_ptr)) then
    call c_f_pointer(opt_status%data_ptr, f_opt_status_ptr, [opt_status%dims(1)])
    ! output-only
  else
    f_opt_status_ptr => null()
  endif
  !! general array (1D_NOT_integer8) in
  if (c_associated(arr_in_opt%data_ptr)) then
    call c_f_pointer(arr_in_opt%data_ptr, f_arr_in_opt_ptr, [arr_in_opt%dims(1)])
    f_arr_in_opt => f_arr_in_opt_ptr
  else
    f_arr_in_opt => null()
  endif
  !! general array (1D_NOT_integer8) inout
  if (c_associated(arr_inout_opt%data_ptr)) then
    call c_f_pointer(arr_inout_opt%data_ptr, f_arr_inout_opt_ptr, [arr_inout_opt%dims(1)])
    f_arr_inout_opt => f_arr_inout_opt_ptr
  else
    f_arr_inout_opt => null()
  endif
  call test_integer8_array(f_arr_in, f_arr_inout, f_arr_out%data, f_opt_status, f_arr_in_opt, &
      f_arr_inout_opt)

  ! out: f_opt_status 1D_NOT_integer
  if (c_associated(opt_status%data_ptr)) then
    call c_f_pointer(opt_status%data_ptr, f_opt_status_ptr, [opt_status%dims(1)])
    f_opt_status_ptr = f_opt_status(:)
  endif
end subroutine
subroutine fortran_test_integer8_scalar (val_in, val_inout, val_out, opt_status, val_in_opt, &
    val_inout_opt) bind(c)

  integer(c_int64_t) :: val_in  ! 0D_NOT_integer8
  integer(c_int64_t) :: val_inout  ! 0D_NOT_integer8
  integer(c_int64_t) :: val_out  ! 0D_NOT_integer8
  type(array_descriptor_t), intent(in) :: opt_status
  integer :: f_opt_status(2)
  integer(c_int), pointer :: f_opt_status_ptr(:)
  integer(c_int64_t), optional :: val_in_opt  ! 0D_NOT_integer8
  integer(c_int64_t), optional :: val_inout_opt  ! 0D_NOT_integer8
  !! general array (1D_NOT_integer) out
  if (c_associated(opt_status%data_ptr)) then
    call c_f_pointer(opt_status%data_ptr, f_opt_status_ptr, [opt_status%dims(1)])
    ! output-only
  else
    f_opt_status_ptr => null()
  endif
  call test_integer8_scalar(val_in, val_inout, val_out, f_opt_status, val_in_opt, &
      val_inout_opt)

  ! out: f_opt_status 1D_NOT_integer
  if (c_associated(opt_status%data_ptr)) then
    call c_f_pointer(opt_status%data_ptr, f_opt_status_ptr, [opt_status%dims(1)])
    f_opt_status_ptr = f_opt_status(:)
  endif
end subroutine
subroutine fortran_test_integer_array (arr_in, arr_inout, arr_out, opt_status, arr_in_opt, &
    arr_inout_opt) bind(c)

  type(array_descriptor_t), intent(in) :: arr_in
  integer, pointer :: f_arr_in(:)
  integer(c_int), pointer :: f_arr_in_ptr(:)
  type(array_descriptor_t), intent(in) :: arr_inout
  integer, pointer :: f_arr_inout(:)
  integer(c_int), pointer :: f_arr_inout_ptr(:)
  type(c_ptr), intent(in), value :: arr_out
  type(integer_container_alloc), pointer :: f_arr_out
  type(array_descriptor_t), intent(in) :: opt_status
  integer :: f_opt_status(2)
  integer(c_int), pointer :: f_opt_status_ptr(:)
  type(array_descriptor_t), intent(in) :: arr_in_opt
  integer, pointer :: f_arr_in_opt(:)
  integer(c_int), pointer :: f_arr_in_opt_ptr(:)
  type(array_descriptor_t), intent(in) :: arr_inout_opt
  integer, pointer :: f_arr_inout_opt(:)
  integer(c_int), pointer :: f_arr_inout_opt_ptr(:)
  !! general array (1D_NOT_integer) in
  if (c_associated(arr_in%data_ptr)) then
    call c_f_pointer(arr_in%data_ptr, f_arr_in_ptr, [arr_in%dims(1)])
    f_arr_in => f_arr_in_ptr
  else
    f_arr_in => null()
  endif
  !! general array (1D_NOT_integer) inout
  if (c_associated(arr_inout%data_ptr)) then
    call c_f_pointer(arr_inout%data_ptr, f_arr_inout_ptr, [arr_inout%dims(1)])
    f_arr_inout => f_arr_inout_ptr
  else
    f_arr_inout => null()
  endif
  nullify(f_arr_out)
  if (c_associated(arr_out))   call c_f_pointer(arr_out, f_arr_out)
  !! general array (1D_NOT_integer) out
  if (c_associated(opt_status%data_ptr)) then
    call c_f_pointer(opt_status%data_ptr, f_opt_status_ptr, [opt_status%dims(1)])
    ! output-only
  else
    f_opt_status_ptr => null()
  endif
  !! general array (1D_NOT_integer) in
  if (c_associated(arr_in_opt%data_ptr)) then
    call c_f_pointer(arr_in_opt%data_ptr, f_arr_in_opt_ptr, [arr_in_opt%dims(1)])
    f_arr_in_opt => f_arr_in_opt_ptr
  else
    f_arr_in_opt => null()
  endif
  !! general array (1D_NOT_integer) inout
  if (c_associated(arr_inout_opt%data_ptr)) then
    call c_f_pointer(arr_inout_opt%data_ptr, f_arr_inout_opt_ptr, [arr_inout_opt%dims(1)])
    f_arr_inout_opt => f_arr_inout_opt_ptr
  else
    f_arr_inout_opt => null()
  endif
  call test_integer_array(f_arr_in, f_arr_inout, f_arr_out%data, f_opt_status, f_arr_in_opt, &
      f_arr_inout_opt)

  ! out: f_opt_status 1D_NOT_integer
  if (c_associated(opt_status%data_ptr)) then
    call c_f_pointer(opt_status%data_ptr, f_opt_status_ptr, [opt_status%dims(1)])
    f_opt_status_ptr = f_opt_status(:)
  endif
end subroutine
subroutine fortran_test_integer_scalar (val_in, val_inout, val_out, opt_status, val_in_opt, &
    val_inout_opt) bind(c)

  integer(c_int) :: val_in  ! 0D_NOT_integer
  integer(c_int) :: val_inout  ! 0D_NOT_integer
  integer(c_int) :: val_out  ! 0D_NOT_integer
  type(array_descriptor_t), intent(in) :: opt_status
  integer :: f_opt_status(2)
  integer(c_int), pointer :: f_opt_status_ptr(:)
  integer(c_int), optional :: val_in_opt  ! 0D_NOT_integer
  integer(c_int), optional :: val_inout_opt  ! 0D_NOT_integer
  !! general array (1D_NOT_integer) out
  if (c_associated(opt_status%data_ptr)) then
    call c_f_pointer(opt_status%data_ptr, f_opt_status_ptr, [opt_status%dims(1)])
    ! output-only
  else
    f_opt_status_ptr => null()
  endif
  call test_integer_scalar(val_in, val_inout, val_out, f_opt_status, val_in_opt, val_inout_opt)

  ! out: f_opt_status 1D_NOT_integer
  if (c_associated(opt_status%data_ptr)) then
    call c_f_pointer(opt_status%data_ptr, f_opt_status_ptr, [opt_status%dims(1)])
    f_opt_status_ptr = f_opt_status(:)
  endif
end subroutine
subroutine fortran_test_kinds_inout (i4, i8_, r_rp, r_dp, r_qp, z_rp, flag, opt_status, i4_opt, &
    i8_opt, r_rp_opt, r_dp_opt, z_rp_opt, flag_opt) bind(c)

  integer(c_int) :: i4  ! 0D_NOT_integer
  integer(c_int64_t) :: i8_  ! 0D_NOT_integer8
  real(c_double) :: r_rp  ! 0D_NOT_real
  real(c_double) :: r_dp  ! 0D_NOT_real
  real(c_long_double) :: r_qp  ! 0D_NOT_real16
  real(qp) :: f_r_qp
  complex(c_double_complex) :: z_rp  ! 0D_NOT_complex
  logical(c_bool) :: flag  ! 0D_NOT_logical
  logical :: f_flag
  type(array_descriptor_t), intent(in) :: opt_status
  integer :: f_opt_status(6)
  integer(c_int), pointer :: f_opt_status_ptr(:)
  integer(c_int), optional :: i4_opt  ! 0D_NOT_integer
  integer(c_int64_t), optional :: i8_opt  ! 0D_NOT_integer8
  real(c_double), optional :: r_rp_opt  ! 0D_NOT_real
  real(c_double), optional :: r_dp_opt  ! 0D_NOT_real
  complex(c_double_complex), optional :: z_rp_opt  ! 0D_NOT_complex
  logical(c_bool), optional :: flag_opt  ! 0D_NOT_logical
  logical, target :: f_flag_opt
  logical, pointer :: f_flag_opt_ptr
  f_r_qp = r_qp
  f_flag = flag
  !! general array (1D_NOT_integer) out
  if (c_associated(opt_status%data_ptr)) then
    call c_f_pointer(opt_status%data_ptr, f_opt_status_ptr, [opt_status%dims(1)])
    ! output-only
  else
    f_opt_status_ptr => null()
  endif
  call opt_logical_in(flag_opt, f_flag_opt, f_flag_opt_ptr)
  call test_kinds_inout(i4, i8_, r_rp, r_dp, f_r_qp, z_rp, f_flag, f_opt_status, i4_opt, &
      i8_opt, r_rp_opt, r_dp_opt, z_rp_opt, f_flag_opt_ptr)

  r_qp = f_r_qp
  flag = f_flag
  ! out: f_opt_status 1D_NOT_integer
  if (c_associated(opt_status%data_ptr)) then
    call c_f_pointer(opt_status%data_ptr, f_opt_status_ptr, [opt_status%dims(1)])
    f_opt_status_ptr = f_opt_status(:)
  endif
  if (present(flag_opt)) flag_opt = f_flag_opt
end subroutine
subroutine fortran_test_logical_array (arr_in, arr_inout, arr_out, opt_status, arr_in_opt, &
    arr_inout_opt) bind(c)

  type(c_ptr), intent(in), value :: arr_in
  type(logical_container_alloc), pointer :: f_arr_in
  type(c_ptr), intent(in), value :: arr_inout
  type(logical_container_alloc), pointer :: f_arr_inout
  type(c_ptr), intent(in), value :: arr_out
  type(logical_container_alloc), pointer :: f_arr_out
  type(array_descriptor_t), intent(in) :: opt_status
  integer :: f_opt_status(2)
  integer(c_int), pointer :: f_opt_status_ptr(:)
  type(c_ptr), intent(in), value :: arr_in_opt
  type(logical_container_alloc), pointer :: f_arr_in_opt
  type(c_ptr), intent(in), value :: arr_inout_opt
  type(logical_container_alloc), pointer :: f_arr_inout_opt
  nullify(f_arr_in)
  if (c_associated(arr_in))   call c_f_pointer(arr_in, f_arr_in)
  nullify(f_arr_inout)
  if (c_associated(arr_inout))   call c_f_pointer(arr_inout, f_arr_inout)
  nullify(f_arr_out)
  if (c_associated(arr_out))   call c_f_pointer(arr_out, f_arr_out)
  !! general array (1D_NOT_integer) out
  if (c_associated(opt_status%data_ptr)) then
    call c_f_pointer(opt_status%data_ptr, f_opt_status_ptr, [opt_status%dims(1)])
    ! output-only
  else
    f_opt_status_ptr => null()
  endif
  nullify(f_arr_in_opt)
  if (c_associated(arr_in_opt))   call c_f_pointer(arr_in_opt, f_arr_in_opt)
  nullify(f_arr_inout_opt)
  if (c_associated(arr_inout_opt))   call c_f_pointer(arr_inout_opt, f_arr_inout_opt)
  call test_logical_array(f_arr_in%data, f_arr_inout%data, f_arr_out%data, f_opt_status, &
      f_arr_in_opt%data, f_arr_inout_opt%data)

  ! out: f_opt_status 1D_NOT_integer
  if (c_associated(opt_status%data_ptr)) then
    call c_f_pointer(opt_status%data_ptr, f_opt_status_ptr, [opt_status%dims(1)])
    f_opt_status_ptr = f_opt_status(:)
  endif
end subroutine
subroutine fortran_test_logical_scalar (val_in, val_inout, val_out, opt_status, val_in_opt, &
    val_inout_opt) bind(c)

  logical(c_bool) :: val_in  ! 0D_NOT_logical
  logical :: f_val_in
  logical(c_bool) :: val_inout  ! 0D_NOT_logical
  logical :: f_val_inout
  logical(c_bool) :: val_out  ! 0D_NOT_logical
  logical :: f_val_out
  type(array_descriptor_t), intent(in) :: opt_status
  integer :: f_opt_status(2)
  integer(c_int), pointer :: f_opt_status_ptr(:)
  logical(c_bool), optional :: val_in_opt  ! 0D_NOT_logical
  logical, target :: f_val_in_opt
  logical, pointer :: f_val_in_opt_ptr
  logical(c_bool), optional :: val_inout_opt  ! 0D_NOT_logical
  logical, target :: f_val_inout_opt
  logical, pointer :: f_val_inout_opt_ptr
  f_val_in = val_in
  f_val_inout = val_inout
  !! general array (1D_NOT_integer) out
  if (c_associated(opt_status%data_ptr)) then
    call c_f_pointer(opt_status%data_ptr, f_opt_status_ptr, [opt_status%dims(1)])
    ! output-only
  else
    f_opt_status_ptr => null()
  endif
  call opt_logical_in(val_in_opt, f_val_in_opt, f_val_in_opt_ptr)
  call opt_logical_in(val_inout_opt, f_val_inout_opt, f_val_inout_opt_ptr)
  call test_logical_scalar(f_val_in, f_val_inout, f_val_out, f_opt_status, f_val_in_opt_ptr, &
      f_val_inout_opt_ptr)

  val_inout = f_val_inout
  val_out = f_val_out
  ! out: f_opt_status 1D_NOT_integer
  if (c_associated(opt_status%data_ptr)) then
    call c_f_pointer(opt_status%data_ptr, f_opt_status_ptr, [opt_status%dims(1)])
    f_opt_status_ptr = f_opt_status(:)
  endif
  if (present(val_inout_opt)) val_inout_opt = f_val_inout_opt
end subroutine
subroutine fortran_test_out_opt (opt_status, i_out, r_out, l_out, s_out) bind(c)

  type(array_descriptor_t), intent(in) :: opt_status
  integer :: f_opt_status(4)
  integer(c_int), pointer :: f_opt_status_ptr(:)
  integer(c_int) :: i_out  ! 0D_NOT_integer
  real(c_double) :: r_out  ! 0D_NOT_real
  logical(c_bool) :: l_out  ! 0D_NOT_logical
  logical :: f_l_out
  character(kind=c_char), optional :: s_out(*)
  character(len=4096), target :: f_s_out
  character(len=4096), pointer :: f_s_out_call_ptr
  !! general array (1D_NOT_integer) out
  if (c_associated(opt_status%data_ptr)) then
    call c_f_pointer(opt_status%data_ptr, f_opt_status_ptr, [opt_status%dims(1)])
    ! output-only
  else
    f_opt_status_ptr => null()
  endif
  call opt_str_in(s_out, f_s_out, f_s_out_call_ptr, .false.)
  call test_out_opt(f_opt_status, i_out, r_out, f_l_out, f_s_out_call_ptr)

  ! out: f_opt_status 1D_NOT_integer
  if (c_associated(opt_status%data_ptr)) then
    call c_f_pointer(opt_status%data_ptr, f_opt_status_ptr, [opt_status%dims(1)])
    f_opt_status_ptr = f_opt_status(:)
  endif
  l_out = f_l_out
  if (present(s_out)) call to_c_str(f_s_out, s_out)
end subroutine
subroutine fortran_test_real16_scalar (val_in, val_inout, val_out, opt_status, val_in_opt, &
    val_inout_opt) bind(c)

  real(c_long_double) :: val_in  ! 0D_NOT_real16
  real(qp) :: f_val_in
  real(c_long_double) :: val_inout  ! 0D_NOT_real16
  real(qp) :: f_val_inout
  real(c_long_double) :: val_out  ! 0D_NOT_real16
  real(qp) :: f_val_out
  type(array_descriptor_t), intent(in) :: opt_status
  integer :: f_opt_status(2)
  integer(c_int), pointer :: f_opt_status_ptr(:)
  real(c_long_double), optional :: val_in_opt  ! 0D_NOT_real16
  real(qp), target :: f_val_in_opt
  real(qp), pointer :: f_val_in_opt_ptr
  real(c_long_double), optional :: val_inout_opt  ! 0D_NOT_real16
  real(qp), target :: f_val_inout_opt
  real(qp), pointer :: f_val_inout_opt_ptr
  f_val_in = val_in
  f_val_inout = val_inout
  !! general array (1D_NOT_integer) out
  if (c_associated(opt_status%data_ptr)) then
    call c_f_pointer(opt_status%data_ptr, f_opt_status_ptr, [opt_status%dims(1)])
    ! output-only
  else
    f_opt_status_ptr => null()
  endif
  if (present(val_in_opt)) then
    f_val_in_opt = val_in_opt
    f_val_in_opt_ptr => f_val_in_opt
  else
    f_val_in_opt_ptr => null()
  endif
  if (present(val_inout_opt)) then
    f_val_inout_opt = val_inout_opt
    f_val_inout_opt_ptr => f_val_inout_opt
  else
    f_val_inout_opt_ptr => null()
  endif
  call test_real16_scalar(f_val_in, f_val_inout, f_val_out, f_opt_status, f_val_in_opt_ptr, &
      f_val_inout_opt_ptr)

  val_inout = f_val_inout
  val_out = f_val_out
  ! out: f_opt_status 1D_NOT_integer
  if (c_associated(opt_status%data_ptr)) then
    call c_f_pointer(opt_status%data_ptr, f_opt_status_ptr, [opt_status%dims(1)])
    f_opt_status_ptr = f_opt_status(:)
  endif
  if (present(val_inout_opt)) val_inout_opt = f_val_inout_opt
end subroutine
subroutine fortran_test_real_array (arr_in, arr_inout, arr_out, opt_status, arr_in_opt, &
    arr_inout_opt) bind(c)

  type(array_descriptor_t), intent(in) :: arr_in
  real(rp), pointer :: f_arr_in(:)
  real(c_double), pointer :: f_arr_in_ptr(:)
  type(array_descriptor_t), intent(in) :: arr_inout
  real(rp), pointer :: f_arr_inout(:)
  real(c_double), pointer :: f_arr_inout_ptr(:)
  type(c_ptr), intent(in), value :: arr_out
  type(real_container_alloc), pointer :: f_arr_out
  type(array_descriptor_t), intent(in) :: opt_status
  integer :: f_opt_status(2)
  integer(c_int), pointer :: f_opt_status_ptr(:)
  type(array_descriptor_t), intent(in) :: arr_in_opt
  real(rp), pointer :: f_arr_in_opt(:)
  real(c_double), pointer :: f_arr_in_opt_ptr(:)
  type(array_descriptor_t), intent(in) :: arr_inout_opt
  real(rp), pointer :: f_arr_inout_opt(:)
  real(c_double), pointer :: f_arr_inout_opt_ptr(:)
  !! general array (1D_NOT_real) in
  if (c_associated(arr_in%data_ptr)) then
    call c_f_pointer(arr_in%data_ptr, f_arr_in_ptr, [arr_in%dims(1)])
    f_arr_in => f_arr_in_ptr
  else
    f_arr_in => null()
  endif
  !! general array (1D_NOT_real) inout
  if (c_associated(arr_inout%data_ptr)) then
    call c_f_pointer(arr_inout%data_ptr, f_arr_inout_ptr, [arr_inout%dims(1)])
    f_arr_inout => f_arr_inout_ptr
  else
    f_arr_inout => null()
  endif
  nullify(f_arr_out)
  if (c_associated(arr_out))   call c_f_pointer(arr_out, f_arr_out)
  !! general array (1D_NOT_integer) out
  if (c_associated(opt_status%data_ptr)) then
    call c_f_pointer(opt_status%data_ptr, f_opt_status_ptr, [opt_status%dims(1)])
    ! output-only
  else
    f_opt_status_ptr => null()
  endif
  !! general array (1D_NOT_real) in
  if (c_associated(arr_in_opt%data_ptr)) then
    call c_f_pointer(arr_in_opt%data_ptr, f_arr_in_opt_ptr, [arr_in_opt%dims(1)])
    f_arr_in_opt => f_arr_in_opt_ptr
  else
    f_arr_in_opt => null()
  endif
  !! general array (1D_NOT_real) inout
  if (c_associated(arr_inout_opt%data_ptr)) then
    call c_f_pointer(arr_inout_opt%data_ptr, f_arr_inout_opt_ptr, [arr_inout_opt%dims(1)])
    f_arr_inout_opt => f_arr_inout_opt_ptr
  else
    f_arr_inout_opt => null()
  endif
  call test_real_array(f_arr_in, f_arr_inout, f_arr_out%data, f_opt_status, f_arr_in_opt, &
      f_arr_inout_opt)

  ! out: f_opt_status 1D_NOT_integer
  if (c_associated(opt_status%data_ptr)) then
    call c_f_pointer(opt_status%data_ptr, f_opt_status_ptr, [opt_status%dims(1)])
    f_opt_status_ptr = f_opt_status(:)
  endif
end subroutine
subroutine fortran_test_real_scalar (val_in, val_inout, val_out, opt_status, val_in_opt, &
    val_inout_opt) bind(c)

  real(c_double) :: val_in  ! 0D_NOT_real
  real(c_double) :: val_inout  ! 0D_NOT_real
  real(c_double) :: val_out  ! 0D_NOT_real
  type(array_descriptor_t), intent(in) :: opt_status
  integer :: f_opt_status(2)
  integer(c_int), pointer :: f_opt_status_ptr(:)
  real(c_double), optional :: val_in_opt  ! 0D_NOT_real
  real(c_double), optional :: val_inout_opt  ! 0D_NOT_real
  !! general array (1D_NOT_integer) out
  if (c_associated(opt_status%data_ptr)) then
    call c_f_pointer(opt_status%data_ptr, f_opt_status_ptr, [opt_status%dims(1)])
    ! output-only
  else
    f_opt_status_ptr => null()
  endif
  call test_real_scalar(val_in, val_inout, val_out, f_opt_status, val_in_opt, val_inout_opt)

  ! out: f_opt_status 1D_NOT_integer
  if (c_associated(opt_status%data_ptr)) then
    call c_f_pointer(opt_status%data_ptr, f_opt_status_ptr, [opt_status%dims(1)])
    f_opt_status_ptr = f_opt_status(:)
  endif
end subroutine
subroutine fortran_test_unset_out (set, val_out) bind(c)

  logical(c_bool) :: set  ! 0D_NOT_logical
  logical :: f_set
  integer(c_int) :: val_out  ! 0D_NOT_integer
  f_set = set
  call test_unset_out(f_set, val_out)

end subroutine

end module cppbmad_cppbmad_test_routines
