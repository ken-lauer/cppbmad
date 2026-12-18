module cppbmad_bsim_routines

use bmad_interface
use bmad_struct
use fortran_cpp_utils
use precision_def ! , only: global_com, rp

use bmad_struct_proxy_mod
use array_desc_mod
use shim_util_mod

use bbu_track_mod, only: bbu_add_a_bunch, bbu_hom_voltage_calc, bbu_remove_head_bunch, &
    bbu_setup, bbu_track_a_stage, bbu_track_all, check_rf_freq, hom_voltage, logical_to_python, &
    rf_cav_names, write_bunch_by_bunch_info

use count_lines_in_file_mod, only: count_lines_in_file

use bsim_interface, only: insert_phase_trombone, set_tune_3d


use, intrinsic :: iso_c_binding

implicit none

contains

subroutine fortran_bbu_add_a_bunch (lat, bbu_beam, bbu_param, beam_init) bind(c)

  use bmad_struct, only: beam_init_struct, lat_struct
  use bbu_track_mod, only: bbu_beam_struct, bbu_param_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  type(c_ptr), value :: bbu_beam  ! 0D_NOT_type
  type(bbu_beam_struct), pointer :: f_bbu_beam
  type(c_ptr), value :: bbu_param  ! 0D_NOT_type
  type(bbu_param_struct), pointer :: f_bbu_param
  type(c_ptr), value :: beam_init  ! 0D_NOT_type
  type(beam_init_struct), pointer :: f_beam_init
  call c_f_pointer(lat, f_lat)
  call c_f_pointer(bbu_beam, f_bbu_beam)
  call c_f_pointer(bbu_param, f_bbu_param)
  call c_f_pointer(beam_init, f_beam_init)
  call bbu_add_a_bunch(f_lat, f_bbu_beam, f_bbu_param, f_beam_init)

end subroutine
subroutine fortran_bbu_hom_voltage_calc (lat, bbu_beam, n_period, ix_stage_last_tracked) &
    bind(c)

  use bmad_struct, only: lat_struct
  use bbu_track_mod, only: bbu_beam_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  type(c_ptr), value :: bbu_beam  ! 0D_NOT_type
  type(bbu_beam_struct), pointer :: f_bbu_beam
  integer(c_int) :: n_period  ! 0D_NOT_integer
  integer(c_int) :: ix_stage_last_tracked  ! 0D_NOT_integer
  call c_f_pointer(lat, f_lat)
  call c_f_pointer(bbu_beam, f_bbu_beam)
  call bbu_hom_voltage_calc(f_lat, f_bbu_beam, n_period, ix_stage_last_tracked)

end subroutine
subroutine fortran_bbu_remove_head_bunch (bbu_beam) bind(c)

  use bbu_track_mod, only: bbu_beam_struct
  type(c_ptr), value :: bbu_beam  ! 0D_NOT_type
  type(bbu_beam_struct), pointer :: f_bbu_beam
  call c_f_pointer(bbu_beam, f_bbu_beam)
  call bbu_remove_head_bunch(f_bbu_beam)

end subroutine
subroutine fortran_bbu_setup (lat, dt_bunch, bbu_param, bbu_beam) bind(c)

  use bmad_struct, only: lat_struct
  use bbu_track_mod, only: bbu_beam_struct, bbu_param_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  real(c_double) :: dt_bunch  ! 0D_NOT_real
  type(c_ptr), value :: bbu_param  ! 0D_NOT_type
  type(bbu_param_struct), pointer :: f_bbu_param
  type(c_ptr), value :: bbu_beam  ! 0D_NOT_type
  type(bbu_beam_struct), pointer :: f_bbu_beam
  call c_f_pointer(lat, f_lat)
  call c_f_pointer(bbu_param, f_bbu_param)
  call c_f_pointer(bbu_beam, f_bbu_beam)
  call bbu_setup(f_lat, dt_bunch, f_bbu_param, f_bbu_beam)

end subroutine
subroutine fortran_bbu_track_a_stage (lat, bbu_beam, bbu_param, lost, ix_stage_tracked) bind(c)

  use bmad_struct, only: lat_struct
  use bbu_track_mod, only: bbu_beam_struct, bbu_param_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  type(c_ptr), value :: bbu_beam  ! 0D_NOT_type
  type(bbu_beam_struct), pointer :: f_bbu_beam
  type(c_ptr), value :: bbu_param  ! 0D_NOT_type
  type(bbu_param_struct), pointer :: f_bbu_param
  logical(c_bool) :: lost  ! 0D_NOT_logical
  logical :: f_lost
  integer(c_int) :: ix_stage_tracked  ! 0D_NOT_integer
  call c_f_pointer(lat, f_lat)
  call c_f_pointer(bbu_beam, f_bbu_beam)
  call c_f_pointer(bbu_param, f_bbu_param)
  f_lost = lost
  call bbu_track_a_stage(f_lat, f_bbu_beam, f_bbu_param, f_lost, ix_stage_tracked)

end subroutine
subroutine fortran_bbu_track_all (lat, bbu_beam, bbu_param, beam_init, hom_voltage_normalized, &
    growth_rate, lost, irep) bind(c)

  use bmad_struct, only: beam_init_struct, lat_struct
  use bbu_track_mod, only: bbu_beam_struct, bbu_param_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  type(c_ptr), value :: bbu_beam  ! 0D_NOT_type
  type(bbu_beam_struct), pointer :: f_bbu_beam
  type(c_ptr), value :: bbu_param  ! 0D_NOT_type
  type(bbu_param_struct), pointer :: f_bbu_param
  type(c_ptr), value :: beam_init  ! 0D_NOT_type
  type(beam_init_struct), pointer :: f_beam_init
  real(c_double) :: hom_voltage_normalized  ! 0D_NOT_real
  real(c_double) :: growth_rate  ! 0D_NOT_real
  logical(c_bool) :: lost  ! 0D_NOT_logical
  logical :: f_lost
  integer(c_int) :: irep  ! 0D_NOT_integer
  call c_f_pointer(lat, f_lat)
  call c_f_pointer(bbu_beam, f_bbu_beam)
  call c_f_pointer(bbu_param, f_bbu_param)
  call c_f_pointer(beam_init, f_beam_init)
  call bbu_track_all(f_lat, f_bbu_beam, f_bbu_param, f_beam_init, hom_voltage_normalized, &
      growth_rate, f_lost, irep)

  lost = f_lost
end subroutine
subroutine fortran_check_rf_freq (lat, fb) bind(c)

  use bmad_struct, only: lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  real(c_double) :: fb  ! 0D_NOT_real
  call c_f_pointer(lat, f_lat)
  call check_rf_freq(f_lat, fb)

end subroutine
subroutine fortran_count_lines_in_file (file_name, lines) bind(c)

  character(kind=c_char) :: file_name(*)
  character(len=4096), target :: f_file_name
  integer(c_int) :: lines  ! 0D_NOT_integer
  call to_f_str(file_name, f_file_name)
  call count_lines_in_file(f_file_name, lines)

end subroutine
subroutine fortran_hom_voltage (lr_wake, voltage) bind(c)

  use bmad_struct, only: wake_lr_mode_struct
  type(c_ptr), value :: lr_wake  ! 0D_NOT_type
  type(wake_lr_mode_struct), pointer :: f_lr_wake
  real(c_double) :: voltage  ! 0D_NOT_real
  call c_f_pointer(lr_wake, f_lr_wake)
  voltage = hom_voltage(f_lr_wake)

end subroutine
subroutine fortran_insert_phase_trombone (branch) bind(c)

  use bmad_struct, only: branch_struct
  type(c_ptr), value :: branch  ! 0D_NOT_type
  type(branch_struct), pointer :: f_branch
  call c_f_pointer(branch, f_branch)
  call insert_phase_trombone(f_branch)

end subroutine
subroutine fortran_logical_to_python (logic, string) bind(c)

  logical(c_bool) :: logic  ! 0D_NOT_logical
  logical :: f_logic
  character(kind=c_char) :: string(*)
  character(len=4096), target :: f_string
  f_logic = logic
  f_string = logical_to_python(f_logic)

  call to_c_str(f_string, string)
end subroutine
subroutine fortran_rf_cav_names (lat) bind(c)

  use bmad_struct, only: lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  call c_f_pointer(lat, f_lat)
  call rf_cav_names(f_lat)

end subroutine
subroutine fortran_set_tune_3d (branch, target_tunes, mask, use_phase_trombone, z_tune_set, &
    group_knobs, print_err, everything_ok) bind(c)

  use bmad_struct, only: branch_struct
  type(c_ptr), value :: branch  ! 0D_NOT_type
  type(branch_struct), pointer :: f_branch
  type(array_descriptor_t), intent(in) :: target_tunes
  real(rp) :: f_target_tunes(3)
  real(c_double), pointer :: f_target_tunes_ptr(:)
  character(kind=c_char), optional :: mask(*)
  character(len=4096), target :: f_mask
  character(len=4096), pointer :: f_mask_call_ptr
  logical(c_bool), optional :: use_phase_trombone  ! 0D_NOT_logical
  logical, target :: f_use_phase_trombone
  logical, pointer :: f_use_phase_trombone_ptr
  logical(c_bool), optional :: z_tune_set  ! 0D_NOT_logical
  logical, target :: f_z_tune_set
  logical, pointer :: f_z_tune_set_ptr
  type(c_ptr), intent(in), optional :: group_knobs(2)
  character(len=4096), target :: f_group_knobs(2)
  character(len=4096), pointer :: f_group_knobs_ptr(:)
  logical(c_bool), optional :: print_err  ! 0D_NOT_logical
  logical, target :: f_print_err
  logical, pointer :: f_print_err_ptr
  logical(c_bool) :: everything_ok  ! 0D_NOT_logical
  call c_f_pointer(branch, f_branch)
  !! general array (1D_NOT_real) in
  if (c_associated(target_tunes%data_ptr)) then
    call c_f_pointer(target_tunes%data_ptr, f_target_tunes_ptr, [target_tunes%dims(1)])
    f_target_tunes = f_target_tunes_ptr(:)
  else
    f_target_tunes_ptr => null()
  endif
  call opt_str_in(mask, f_mask, f_mask_call_ptr, .true.)
  call opt_logical_in(use_phase_trombone, f_use_phase_trombone, f_use_phase_trombone_ptr)
  call opt_logical_in(z_tune_set, f_z_tune_set, f_z_tune_set_ptr)
  if (present(group_knobs)) then
    call c_strs_to_f(group_knobs, f_group_knobs)
    f_group_knobs_ptr => f_group_knobs
  else
    f_group_knobs_ptr => null()
  endif
  call opt_logical_in(print_err, f_print_err, f_print_err_ptr)
  everything_ok = set_tune_3d(f_branch, f_target_tunes, f_mask_call_ptr, &
      f_use_phase_trombone_ptr, f_z_tune_set_ptr, f_group_knobs_ptr, f_print_err_ptr)

end subroutine
subroutine fortran_write_bunch_by_bunch_info (lat, bbu_beam, bbu_param, this_stage) bind(c)

  use bmad_struct, only: lat_struct
  use bbu_track_mod, only: bbu_beam_struct, bbu_param_struct, bbu_stage_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  type(c_ptr), value :: bbu_beam  ! 0D_NOT_type
  type(bbu_beam_struct), pointer :: f_bbu_beam
  type(c_ptr), value :: bbu_param  ! 0D_NOT_type
  type(bbu_param_struct), pointer :: f_bbu_param
  type(c_ptr), value :: this_stage  ! 0D_PTR_type
  type(bbu_stage_struct), pointer :: f_this_stage
  call c_f_pointer(lat, f_lat)
  call c_f_pointer(bbu_beam, f_bbu_beam)
  call c_f_pointer(bbu_param, f_bbu_param)
  ! inout: f_this_stage 0D_PTR_type
  if (.not. c_associated(this_stage)) return
  call c_f_pointer(this_stage, f_this_stage)
  call write_bunch_by_bunch_info(f_lat, f_bbu_beam, f_bbu_param, f_this_stage)

end subroutine

end module cppbmad_bsim_routines
