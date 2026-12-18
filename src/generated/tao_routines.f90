module cppbmad_tao_routines

use bmad_interface
use bmad_struct
use fortran_cpp_utils
use precision_def ! , only: global_com, rp

use bmad_struct_proxy_mod
use array_desc_mod
use shim_util_mod

use tao_expression_tree_mod, only: deallocate_node_components, tao_deallocate_tree, &
    tao_expression_tree_to_string, tao_re_associate_node_array, tao_type_expression_tree

use tao_data_and_eval_mod, only: integrate_max, integrate_min, tao_datum_integrate, &
    tao_datum_s_position, tao_do_wire_scan, tao_ele_geometry_with_misalignments, &
    tao_eval_floor_orbit, tao_evaluate_datum_at_s, tao_evaluate_lat_or_beam_data, &
    tao_evaluate_stack_old, tao_expression_hash_substitute, tao_get_data, tao_load_this_datum, &
    tao_param_value_routine, tao_pointer_to_datum_ele, tao_scratch_values_calc, tao_to_int, &
    tao_to_phase_and_coupling_reading, tao_tracking_ele_index

use tao_interface, only: tao_abort_command_file, tao_alias_cmd, tao_beam_emit_calc, &
    tao_beam_track_endpoint, tao_branch_index, tao_call_cmd, tao_chrom_calc_needed, &
    tao_clear_cmd, tao_clip_cmd, tao_close_command_file, tao_command, tao_constraint_type_name, &
    tao_control_tree_list, tao_count_strings, tao_curve_ele_ref, tao_curve_ix_uni, &
    tao_curve_name, tao_curve_rms_calc, tao_d2_d1_name, tao_data_check, tao_data_coupling_init, &
    tao_data_sanity_check, tao_data_show_use, tao_datum_has_associated_ele, tao_datum_name, &
    tao_de_optimizer, tao_ele_shape_info, tao_evaluate_a_datum, &
    tao_evaluate_element_parameters, tao_evaluate_expression, tao_evaluate_expression_new, &
    tao_evaluate_expression_old, tao_evaluate_tree, tao_evaluate_tune, tao_find_data, &
    tao_find_plot_region, tao_find_plots, tao_find_var, tao_fixer, tao_floor_to_screen, &
    tao_floor_to_screen_coords, tao_get_opt_vars, tao_graph_name, tao_help, tao_init, &
    tao_init_find_elements, tao_init_lattice, tao_init_plotting, tao_is_valid_name, &
    tao_json_cmd, tao_key_info_to_str, tao_lat_bookkeeper, tao_lat_emit_calc, &
    tao_lat_sigma_calc_needed, tao_lattice_calc, tao_limit_calc, tao_lmdif_optimizer, &
    tao_locate_all_elements, tao_locate_elements, tao_mark_lattice_ele, tao_merit, &
    tao_one_turn_map_calc_needed, tao_open_file, tao_open_scratch_file, &
    tao_optimization_status, tao_oreint_building_wall_pt, tao_param_value_at_s, &
    tao_parse_command_args, tao_parse_element_param_str, tao_pause_cmd, tao_pick_universe, &
    tao_pipe_cmd, tao_place_cmd, tao_plot_cmd, tao_plot_setup, tao_plot_struct_transfer, &
    tao_pointer_to_branches, tao_pointer_to_building_wall_shape, tao_pointer_to_datum, &
    tao_pointer_to_ele_shape, tao_pointer_to_tao_lat, tao_pointer_to_universe, &
    tao_pointer_to_universes, tao_print_command_line_info, tao_ptc_normal_form, tao_python_cmd, &
    tao_quiet_set, tao_rad_int_calc_needed, tao_re_allocate_expression_info, tao_read_cmd, &
    tao_read_phase_space_index, tao_regression_test, tao_remove_blank_characters, tao_run_cmd, &
    tao_run_program, tao_run_python_script, tao_scale_ping_data, tao_set_data_useit_opt, &
    tao_set_flags_for_changed_attribute, tao_set_invalid, tao_set_opt_vars, &
    tao_set_var_model_value, tao_set_var_useit_opt, tao_setup_key_table, tao_shape_init, &
    tao_show_cmd, tao_show_this, tao_show_this_capture, tao_single_mode, &
    tao_spin_matrices_calc_needed, tao_spin_tracking_turn_on, tao_split_component, &
    tao_srdt_calc_needed, tao_subin_uni_number, tao_symbol_import_from_lat, tao_taper_cmd, &
    tao_to_real, tao_top_level, tao_turn_on_special_calcs_if_needed_for_plotting, &
    tao_uni_atsign_index, tao_universe_index, tao_use_data, tao_use_var, &
    tao_user_is_terminating_optimization, tao_var1_name, tao_var_attrib_name, tao_var_check, &
    tao_var_repoint, tao_var_show_use, tao_var_target_calc, tao_var_useit_plot_calc, &
    tao_write_cmd, tao_x_axis_cmd

use tao_init_data_mod, only: tao_add_to_normal_mode_h_array, tao_allocate_data_array, &
    tao_d2_data_stuffit, tao_init_data, tao_init_data_end_stuff, tao_init_data_in_universe

use tao_init_variables_mod, only: tao_allocate_v1_var, tao_allocate_var_array, &
    tao_init_variables, tao_pointer_to_var_in_lattice, tao_pointer_to_var_in_lattice2

use tao_lattice_calc_mod, only: tao_beam_track, tao_inject_beam, tao_inject_particle, &
    tao_lat_sigma_track, tao_single_track, tao_too_many_particles_lost

use tao_graph_setup_mod, only: tao_calc_data_at_s_pts, tao_curve_beam_ellipse_setup, &
    tao_curve_check_universe, tao_curve_data_setup, tao_curve_datum_calc, &
    tao_data_type_substitute, tao_data_useit_plot_calc, tao_graph_controller_setup, &
    tao_graph_data_setup, tao_graph_data_slice_setup, tao_graph_dynamic_aperture_setup, &
    tao_graph_histogram_setup, tao_graph_phase_space_setup, tao_graph_s_min_max_calc, &
    tao_graph_setup, tao_particle_data_value, tao_phase_space_axis_index, tao_set_curve_invalid

use tao_wave_mod, only: tao_cbar_wave_anal, tao_orbit_beta_wave_anal, tao_phase_wave_anal, &
    tao_wave_analysis, tao_wave_cmd, tao_wave_fit

use tao_change_mod, only: tao_change_ele, tao_change_tune, tao_change_var, tao_change_z_tune, &
    tao_to_change_number

use tao_command_mod, only: tao_cmd_history_record, tao_cmd_split, tao_next_switch, &
    tao_next_word, tao_re_execute

use tao_completion_mod, only: tao_complete, tao_register_completion

use tao_plot_window_mod, only: tao_create_plot_window, tao_destroy_plot_window

use tao_struct, only: tao_deallocate_plot_cache, &
    tao_lattice_branches_equal_tao_lattice_branches, tao_lattice_equal_tao_lattice

use tao_dmerit_mod, only: tao_dmerit_calc, tao_dmodel_dvar_calc, tao_veto_vars_with_zero_dmodel

use tao_plot_mod, only: tao_draw_beam_chamber_wall, tao_draw_curve_data, &
    tao_draw_ele_for_floor_plan, tao_draw_floor_plan, tao_draw_graph_axes, &
    tao_draw_histogram_data, tao_draw_lat_layout, tao_draw_plots, tao_plot_data, &
    tao_plot_histogram, tao_plot_key_table, tao_plot_wave, tao_set_floor_plan_axis_label

use tao_input_struct, only: tao_ele_shape_input_to_struct, tao_ele_shape_struct_to_input, &
    tao_set_plotting

use tao_command_names_mod, only: tao_enum_value_names, tao_switches_for

use tao_geodesic_lm_optimizer_mod, only: tao_geodesic_lm_optimizer

use tao_get_user_input_mod, only: tao_get_user_input

use tao_init_mod, only: tao_init_beam_in_universe, tao_init_beams, tao_init_dynamic_aperture, &
    tao_init_global

use tao_lm_optimizer_mod, only: tao_lm_optimizer

use tao_top10_mod, only: tao_print_vars, tao_show_constraints, tao_to_top10, &
    tao_top10_derivative_print, tao_top10_merit_categories_print, tao_var_write, &
    tao_write_lines

use tao_scale_mod, only: tao_scale_cmd, tao_scale_graph, tao_scale_plot

use tao_set_mod, only: tao_set_beam_cmd, tao_set_beam_init_cmd, tao_set_bmad_com_cmd, &
    tao_set_branch_cmd, tao_set_calculate_cmd, tao_set_curve_cmd, tao_set_data_cmd, &
    tao_set_default_cmd, tao_set_drawing_cmd, tao_set_dynamic_aperture_cmd, &
    tao_set_elements_cmd, tao_set_geodesic_lm_cmd, tao_set_global_cmd, tao_set_graph_cmd, &
    tao_set_integer_value, tao_set_key_cmd, tao_set_lattice_cmd, tao_set_logical_value, &
    tao_set_openmp_n_threads, tao_set_opti_de_param_cmd, tao_set_particle_start_cmd, &
    tao_set_plot_cmd, tao_set_plot_page_cmd, tao_set_ptc_com_cmd, tao_set_qp_axis_struct, &
    tao_set_qp_point_struct, tao_set_qp_rect_struct, tao_set_ran_state_cmd, tao_set_real_value, &
    tao_set_region_cmd, tao_set_space_charge_com_cmd, tao_set_symbolic_number_cmd, &
    tao_set_tune_cmd, tao_set_universe_cmd, tao_set_var_cmd, tao_set_wave_cmd, &
    tao_set_z_tune_cmd

use tao_svd_optimizer_mod, only: tao_svd_optimizer

use tao_x_scale_mod, only: tao_x_scale_cmd, tao_x_scale_graph, tao_x_scale_plot


use, intrinsic :: iso_c_binding

implicit none

contains

subroutine fortran_deallocate_node_components (node) bind(c)

  use tao_struct, only: tao_eval_node_struct
  type(c_ptr), value :: node  ! 0D_NOT_type
  type(tao_eval_node_struct), pointer :: f_node
  call c_f_pointer(node, f_node)
  call deallocate_node_components(f_node)

end subroutine
subroutine fortran_integrate_max (ix_start, ix_ele, datum_value, ix_m, branch, vec, datum) &
    bind(c)

  use bmad_struct, only: branch_struct
  use tao_struct, only: tao_data_struct
  integer(c_int) :: ix_start  ! 0D_NOT_integer
  integer(c_int) :: ix_ele  ! 0D_NOT_integer
  real(c_double) :: datum_value  ! 0D_NOT_real
  integer(c_int) :: ix_m  ! 0D_NOT_integer
  type(c_ptr), value :: branch  ! 0D_NOT_type
  type(branch_struct), pointer :: f_branch
  type(array_descriptor_t), intent(in) :: vec
  real(rp), pointer :: f_vec(:)
  real(c_double), pointer :: f_vec_ptr(:)
  type(c_ptr), value :: datum  ! 0D_NOT_type
  type(tao_data_struct), pointer :: f_datum
  call c_f_pointer(branch, f_branch)
  !! general array (1D_NOT_real) inout
  if (c_associated(vec%data_ptr)) then
    call c_f_pointer(vec%data_ptr, f_vec_ptr, [vec%dims(1)])
    f_vec(0:) => f_vec_ptr
  else
    f_vec => null()
  endif
  call c_f_pointer(datum, f_datum)
  call integrate_max(ix_start, ix_ele, datum_value, ix_m, f_branch, f_vec(0:), f_datum)

end subroutine
subroutine fortran_integrate_min (ix_start, ix_ele, datum_value, ix_m, branch, vec, datum) &
    bind(c)

  use bmad_struct, only: branch_struct
  use tao_struct, only: tao_data_struct
  integer(c_int) :: ix_start  ! 0D_NOT_integer
  integer(c_int) :: ix_ele  ! 0D_NOT_integer
  real(c_double) :: datum_value  ! 0D_NOT_real
  integer(c_int) :: ix_m  ! 0D_NOT_integer
  type(c_ptr), value :: branch  ! 0D_NOT_type
  type(branch_struct), pointer :: f_branch
  type(array_descriptor_t), intent(in) :: vec
  real(rp), pointer :: f_vec(:)
  real(c_double), pointer :: f_vec_ptr(:)
  type(c_ptr), value :: datum  ! 0D_NOT_type
  type(tao_data_struct), pointer :: f_datum
  call c_f_pointer(branch, f_branch)
  !! general array (1D_NOT_real) inout
  if (c_associated(vec%data_ptr)) then
    call c_f_pointer(vec%data_ptr, f_vec_ptr, [vec%dims(1)])
    f_vec(0:) => f_vec_ptr
  else
    f_vec => null()
  endif
  call c_f_pointer(datum, f_datum)
  call integrate_min(ix_start, ix_ele, datum_value, ix_m, f_branch, f_vec(0:), f_datum)

end subroutine
subroutine fortran_tao_abort_command_file (force_abort) bind(c)

  logical(c_bool), optional :: force_abort  ! 0D_NOT_logical
  logical, target :: f_force_abort
  logical, pointer :: f_force_abort_ptr
  call opt_logical_in(force_abort, f_force_abort, f_force_abort_ptr)
  call tao_abort_command_file(f_force_abort_ptr)

end subroutine
subroutine fortran_tao_add_to_normal_mode_h_array (h_str, h_array) bind(c)

  use bmad_struct, only: resonance_h_struct
  character(kind=c_char) :: h_str(*)
  character(len=4096), target :: f_h_str
  type(c_ptr), intent(in), value :: h_array
  type(resonance_h_struct_container_alloc), pointer :: f_h_array
  call to_f_str(h_str, f_h_str)
  nullify(f_h_array)
  if (c_associated(h_array))   call c_f_pointer(h_array, f_h_array)
  call tao_add_to_normal_mode_h_array(f_h_str, f_h_array%data)

end subroutine
subroutine fortran_tao_alias_cmd (alias, string) bind(c)

  character(kind=c_char) :: alias(*)
  character(len=4096), target :: f_alias
  character(kind=c_char) :: string(*)
  character(len=4096), target :: f_string
  call to_f_str(alias, f_alias)
  call to_f_str(string, f_string)
  call tao_alias_cmd(f_alias, f_string)

end subroutine
subroutine fortran_tao_allocate_data_array (u, n_data, exact) bind(c)

  use tao_struct, only: tao_universe_struct
  type(c_ptr), value :: u  ! 0D_NOT_type
  type(tao_universe_struct), pointer :: f_u
  integer(c_int) :: n_data  ! 0D_NOT_integer
  logical(c_bool), optional :: exact  ! 0D_NOT_logical
  logical, target :: f_exact
  logical, pointer :: f_exact_ptr
  call c_f_pointer(u, f_u)
  call opt_logical_in(exact, f_exact, f_exact_ptr)
  call tao_allocate_data_array(f_u, n_data, f_exact_ptr)

end subroutine
subroutine fortran_tao_allocate_v1_var (n_v1, save_old) bind(c)

  integer(c_int) :: n_v1  ! 0D_NOT_integer
  logical(c_bool) :: save_old  ! 0D_NOT_logical
  logical :: f_save_old
  f_save_old = save_old
  call tao_allocate_v1_var(n_v1, f_save_old)

end subroutine
subroutine fortran_tao_allocate_var_array (n_var, default_good_user) bind(c)

  integer(c_int) :: n_var  ! 0D_NOT_integer
  logical(c_bool) :: default_good_user  ! 0D_NOT_logical
  logical :: f_default_good_user
  f_default_good_user = default_good_user
  call tao_allocate_var_array(n_var, f_default_good_user)

end subroutine
subroutine fortran_tao_beam_emit_calc (plane, emit_type, ele, bunch_params, emit) bind(c)

  use bmad_struct, only: bunch_params_struct, ele_struct
  integer(c_int) :: plane  ! 0D_NOT_integer
  integer(c_int) :: emit_type  ! 0D_NOT_integer
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: bunch_params  ! 0D_NOT_type
  type(bunch_params_struct), pointer :: f_bunch_params
  real(c_double) :: emit  ! 0D_NOT_real
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(bunch_params, f_bunch_params)
  emit = tao_beam_emit_calc(plane, emit_type, f_ele, f_bunch_params)

end subroutine
subroutine fortran_tao_beam_track (u, tao_lat, ix_branch, beam, calc_ok) bind(c)

  use tao_struct, only: tao_lattice_struct, tao_universe_struct
  use bmad_struct, only: beam_struct
  type(c_ptr), value :: u  ! 0D_NOT_type
  type(tao_universe_struct), pointer :: f_u
  type(c_ptr), value :: tao_lat  ! 0D_NOT_type
  type(tao_lattice_struct), pointer :: f_tao_lat
  integer(c_int) :: ix_branch  ! 0D_NOT_integer
  type(c_ptr), value :: beam  ! 0D_NOT_type
  type(beam_struct), pointer :: f_beam
  logical(c_bool) :: calc_ok  ! 0D_NOT_logical
  logical :: f_calc_ok
  call c_f_pointer(u, f_u)
  call c_f_pointer(tao_lat, f_tao_lat)
  call c_f_pointer(beam, f_beam)
  call tao_beam_track(f_u, f_tao_lat, ix_branch, f_beam, f_calc_ok)

  calc_ok = f_calc_ok
end subroutine
subroutine fortran_tao_beam_track_endpoint (ele_id, lat, branch_str, where, u, ele) bind(c)

  use bmad_struct, only: ele_struct, lat_struct
  use tao_struct, only: tao_universe_struct
  character(kind=c_char) :: ele_id(*)
  character(len=4096), target :: f_ele_id
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  character(kind=c_char) :: branch_str(*)
  character(len=4096), target :: f_branch_str
  character(kind=c_char) :: where(*)
  character(len=4096), target :: f_where
  type(c_ptr), value :: u  ! 0D_NOT_type
  type(tao_universe_struct), pointer :: f_u
  type(c_ptr) :: ele  ! 0D_PTR_type
  type(ele_struct), pointer :: f_ele
  call to_f_str(ele_id, f_ele_id)
  call c_f_pointer(lat, f_lat)
  call to_f_str(branch_str, f_branch_str)
  call to_f_str(where, f_where)
  call c_f_pointer(u, f_u)
  nullify(f_ele)
  if (c_associated(ele))   call c_f_pointer(ele, f_ele)
  f_ele => tao_beam_track_endpoint(f_ele_id, f_lat, f_branch_str, f_where, f_u)

  ! out: f_ele 0D_PTR_type
  ele = c_loc(f_ele)
end subroutine
subroutine fortran_tao_branch_index (ix_branch, ix_this) bind(c)

  integer(c_int) :: ix_branch  ! 0D_NOT_integer
  integer(c_int) :: ix_this  ! 0D_NOT_integer
  ix_this = tao_branch_index(ix_branch)

end subroutine
subroutine fortran_tao_calc_data_at_s_pts (tao_lat, curve, comp_sign, good) bind(c)

  use tao_struct, only: tao_curve_struct, tao_lattice_struct
  type(c_ptr), value :: tao_lat  ! 0D_NOT_type
  type(tao_lattice_struct), pointer :: f_tao_lat
  type(c_ptr), value :: curve  ! 0D_NOT_type
  type(tao_curve_struct), pointer :: f_curve
  real(c_double) :: comp_sign  ! 0D_NOT_real
  type(c_ptr), intent(in), value :: good
  type(logical_container_alloc), pointer :: f_good
  call c_f_pointer(tao_lat, f_tao_lat)
  call c_f_pointer(curve, f_curve)
  nullify(f_good)
  if (c_associated(good))   call c_f_pointer(good, f_good)
  call tao_calc_data_at_s_pts(f_tao_lat, f_curve, comp_sign, f_good%data)

end subroutine
subroutine fortran_tao_call_cmd (file_name, cmd_arg) bind(c)

  character(kind=c_char) :: file_name(*)
  character(len=4096), target :: f_file_name
  type(c_ptr), intent(in), value :: cmd_arg
  type(character_container_alloc), pointer :: f_cmd_arg
  character(200), allocatable :: f_cmd_arg_local(:)
  call to_f_str(file_name, f_file_name)
  nullify(f_cmd_arg)
  if (c_associated(cmd_arg))   call c_f_pointer(cmd_arg, f_cmd_arg)
  if (associated(f_cmd_arg)) then
    if (allocated(f_cmd_arg%data)) then
      allocate(f_cmd_arg_local, mold=f_cmd_arg%data)
      f_cmd_arg_local = f_cmd_arg%data
    endif
  endif
  call tao_call_cmd(f_file_name, f_cmd_arg_local)

  !! copy allocatable character result into container
  if (associated(f_cmd_arg)) then
    if (allocated(f_cmd_arg_local)) then
      if (allocated(f_cmd_arg%data)) deallocate(f_cmd_arg%data)
      allocate(f_cmd_arg%data, source=f_cmd_arg_local)
    endif
  endif
end subroutine
subroutine fortran_tao_cbar_wave_anal (plot) bind(c)

  use tao_struct, only: tao_plot_struct
  type(c_ptr), value :: plot  ! 0D_NOT_type
  type(tao_plot_struct), pointer :: f_plot
  call c_f_pointer(plot, f_plot)
  call tao_cbar_wave_anal(f_plot)

end subroutine
subroutine fortran_tao_change_ele (ele_name, attrib_name, num_str, update, err_flag) bind(c)

  character(kind=c_char) :: ele_name(*)
  character(len=4096), target :: f_ele_name
  character(kind=c_char) :: attrib_name(*)
  character(len=4096), target :: f_attrib_name
  character(kind=c_char) :: num_str(*)
  character(len=4096), target :: f_num_str
  logical(c_bool) :: update  ! 0D_NOT_logical
  logical :: f_update
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call to_f_str(ele_name, f_ele_name)
  call to_f_str(attrib_name, f_attrib_name)
  call to_f_str(num_str, f_num_str)
  f_update = update
  call tao_change_ele(f_ele_name, f_attrib_name, f_num_str, f_update, f_err_flag)

  err_flag = f_err_flag
end subroutine
subroutine fortran_tao_change_tune (branch_str, mask_str, print_list, dqa_str, dqb_str, &
    err_flag) bind(c)

  character(kind=c_char) :: branch_str(*)
  character(len=4096), target :: f_branch_str
  character(kind=c_char) :: mask_str(*)
  character(len=4096), target :: f_mask_str
  logical(c_bool) :: print_list  ! 0D_NOT_logical
  logical :: f_print_list
  character(kind=c_char) :: dqa_str(*)
  character(len=4096), target :: f_dqa_str
  character(kind=c_char) :: dqb_str(*)
  character(len=4096), target :: f_dqb_str
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call to_f_str(branch_str, f_branch_str)
  call to_f_str(mask_str, f_mask_str)
  f_print_list = print_list
  call to_f_str(dqa_str, f_dqa_str)
  call to_f_str(dqb_str, f_dqb_str)
  call tao_change_tune(f_branch_str, f_mask_str, f_print_list, f_dqa_str, f_dqb_str, &
      f_err_flag)

  err_flag = f_err_flag
end subroutine
subroutine fortran_tao_change_var (name, num_str, silent, err_flag) bind(c)

  character(kind=c_char) :: name(*)
  character(len=4096), target :: f_name
  character(kind=c_char) :: num_str(*)
  character(len=4096), target :: f_num_str
  logical(c_bool) :: silent  ! 0D_NOT_logical
  logical :: f_silent
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call to_f_str(name, f_name)
  call to_f_str(num_str, f_num_str)
  f_silent = silent
  call tao_change_var(f_name, f_num_str, f_silent, f_err_flag)

  err_flag = f_err_flag
end subroutine
subroutine fortran_tao_change_z_tune (branch_str, dq_str, err_flag) bind(c)

  character(kind=c_char) :: branch_str(*)
  character(len=4096), target :: f_branch_str
  character(kind=c_char) :: dq_str(*)
  character(len=4096), target :: f_dq_str
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call to_f_str(branch_str, f_branch_str)
  call to_f_str(dq_str, f_dq_str)
  call tao_change_z_tune(f_branch_str, f_dq_str, f_err_flag)

  err_flag = f_err_flag
end subroutine
subroutine fortran_tao_chrom_calc_needed (data_type, data_source, do_chrom) bind(c)

  character(kind=c_char) :: data_type(*)
  character(len=4096), target :: f_data_type
  character(kind=c_char) :: data_source(*)
  character(len=4096), target :: f_data_source
  logical(c_bool) :: do_chrom  ! 0D_NOT_logical
  call to_f_str(data_type, f_data_type)
  call to_f_str(data_source, f_data_source)
  do_chrom = tao_chrom_calc_needed(f_data_type, f_data_source)

end subroutine
subroutine fortran_tao_clear_cmd (cmd_line) bind(c)

  character(kind=c_char) :: cmd_line(*)
  character(len=4096), target :: f_cmd_line
  call to_f_str(cmd_line, f_cmd_line)
  call tao_clear_cmd(f_cmd_line)

end subroutine
subroutine fortran_tao_clip_cmd (gang, where, value1, value2) bind(c)

  logical(c_bool) :: gang  ! 0D_NOT_logical
  logical :: f_gang
  character(kind=c_char) :: where(*)
  character(len=4096), target :: f_where
  real(c_double) :: value1  ! 0D_NOT_real
  real(c_double) :: value2  ! 0D_NOT_real
  f_gang = gang
  call to_f_str(where, f_where)
  call tao_clip_cmd(f_gang, f_where, value1, value2)

end subroutine
subroutine fortran_tao_close_command_file () bind(c)

  call tao_close_command_file()

end subroutine
subroutine fortran_tao_cmd_history_record (cmd) bind(c)

  character(kind=c_char) :: cmd(*)
  character(len=4096), target :: f_cmd
  call to_f_str(cmd, f_cmd)
  call tao_cmd_history_record(f_cmd)

end subroutine
subroutine fortran_tao_cmd_split (cmd_line, n_word, cmd_word, extra_words_is_error, err, &
    separator) bind(c)

  character(kind=c_char) :: cmd_line(*)
  character(len=4096), target :: f_cmd_line
  integer(c_int) :: n_word  ! 0D_NOT_integer
  type(c_ptr), intent(in), value :: cmd_word
  type(character_container_alloc), pointer :: f_cmd_word
  character(200), allocatable :: f_cmd_word_local(:)
  logical(c_bool) :: extra_words_is_error  ! 0D_NOT_logical
  logical :: f_extra_words_is_error
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  character(kind=c_char), optional :: separator(*)
  character(len=4096), target :: f_separator
  character(len=4096), pointer :: f_separator_call_ptr
  call to_f_str(cmd_line, f_cmd_line)
  nullify(f_cmd_word)
  if (c_associated(cmd_word))   call c_f_pointer(cmd_word, f_cmd_word)
  if (associated(f_cmd_word)) then
    if (allocated(f_cmd_word%data)) then
      allocate(f_cmd_word_local, mold=f_cmd_word%data)
      f_cmd_word_local = f_cmd_word%data
    endif
  endif
  f_extra_words_is_error = extra_words_is_error
  call opt_str_in(separator, f_separator, f_separator_call_ptr, .true.)
  call tao_cmd_split(f_cmd_line, n_word, f_cmd_word_local, f_extra_words_is_error, f_err, &
      f_separator_call_ptr)

  !! copy allocatable character result into container
  if (associated(f_cmd_word)) then
    if (allocated(f_cmd_word_local)) then
      if (allocated(f_cmd_word%data)) deallocate(f_cmd_word%data)
      allocate(f_cmd_word%data, source=f_cmd_word_local)
    endif
  endif
  err = f_err
end subroutine
subroutine fortran_tao_command (command_line, err, err_is_fatal) bind(c)

  character(kind=c_char) :: command_line(*)
  character(len=4096), target :: f_command_line
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  logical(c_bool) :: err_is_fatal  ! 0D_NOT_logical
  logical :: f_err_is_fatal
  call to_f_str(command_line, f_command_line)
  f_err = err
  call tao_command(f_command_line, f_err, f_err_is_fatal)

  err_is_fatal = f_err_is_fatal
end subroutine
subroutine fortran_tao_complete (line, cursor, word_start, context, matches, common_prefix, &
    no_append) bind(c)

  character(kind=c_char) :: line(*)
  character(len=4096), target :: f_line
  integer(c_int) :: cursor  ! 0D_NOT_integer
  integer(c_int) :: word_start  ! 0D_NOT_integer
  character(kind=c_char) :: context(*)
  character(len=4096), target :: f_context
  type(c_ptr), intent(in), value :: matches
  type(character_container_alloc), pointer :: f_matches
  character(100), allocatable :: f_matches_local(:)
  character(kind=c_char), optional :: common_prefix(*)
  character(len=4096), target :: f_common_prefix
  character(len=4096), pointer :: f_common_prefix_call_ptr
  logical(c_bool) :: no_append  ! 0D_NOT_logical
  logical :: f_no_append
  call to_f_str(line, f_line)
  nullify(f_matches)
  if (c_associated(matches))   call c_f_pointer(matches, f_matches)
  call opt_str_in(common_prefix, f_common_prefix, f_common_prefix_call_ptr, .false.)
  call tao_complete(f_line, cursor, word_start, f_context, f_matches_local, &
      f_common_prefix_call_ptr, f_no_append)

  call to_c_str(f_context, context)
  !! copy allocatable character result into container
  if (associated(f_matches)) then
    if (allocated(f_matches_local)) then
      if (allocated(f_matches%data)) deallocate(f_matches%data)
      allocate(f_matches%data, source=f_matches_local)
    endif
  endif
  if (present(common_prefix)) call to_c_str(f_common_prefix, common_prefix)
  no_append = f_no_append
end subroutine
subroutine fortran_tao_constraint_type_name (datum, datum_name) bind(c)

  use tao_struct, only: tao_data_struct
  type(c_ptr), value :: datum  ! 0D_NOT_type
  type(tao_data_struct), pointer :: f_datum
  character(kind=c_char) :: datum_name(*)
  character(len=4096), target :: f_datum_name
  call c_f_pointer(datum, f_datum)
  f_datum_name = tao_constraint_type_name(f_datum)

  call to_c_str(f_datum_name, datum_name)
end subroutine
subroutine fortran_tao_control_tree_list (ele, tree) bind(c)

  use bmad_struct, only: ele_pointer_struct, ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), intent(in), value :: tree
  type(ele_pointer_struct_container_alloc), pointer :: f_tree
  call c_f_pointer(ele, f_ele)
  nullify(f_tree)
  if (c_associated(tree))   call c_f_pointer(tree, f_tree)
  call tao_control_tree_list(f_ele, f_tree%data)

end subroutine
subroutine fortran_tao_count_strings (string, pattern, num) bind(c)

  character(kind=c_char) :: string(*)
  character(len=4096), target :: f_string
  character(kind=c_char) :: pattern(*)
  character(len=4096), target :: f_pattern
  integer(c_int) :: num  ! 0D_NOT_integer
  call to_f_str(string, f_string)
  call to_f_str(pattern, f_pattern)
  call tao_count_strings(f_string, f_pattern, num)

end subroutine
subroutine fortran_tao_create_plot_window () bind(c)

  call tao_create_plot_window()

end subroutine
subroutine fortran_tao_curve_beam_ellipse_setup (curve) bind(c)

  use tao_struct, only: tao_curve_struct
  type(c_ptr), value :: curve  ! 0D_NOT_type
  type(tao_curve_struct), pointer :: f_curve
  call c_f_pointer(curve, f_curve)
  call tao_curve_beam_ellipse_setup(f_curve)

end subroutine
subroutine fortran_tao_curve_check_universe (curve, uni, is_ok) bind(c)

  use tao_struct, only: tao_curve_struct, tao_universe_struct
  type(c_ptr), value :: curve  ! 0D_NOT_type
  type(tao_curve_struct), pointer :: f_curve
  type(c_ptr), value :: uni  ! 0D_PTR_type
  type(tao_universe_struct), pointer :: f_uni
  logical(c_bool) :: is_ok  ! 0D_NOT_logical
  call c_f_pointer(curve, f_curve)
  ! in: f_uni 0D_PTR_type
  if (.not. c_associated(uni)) return
  call c_f_pointer(uni, f_uni)
  is_ok = tao_curve_check_universe(f_curve, f_uni)

end subroutine
subroutine fortran_tao_curve_data_setup (plot, graph, curve) bind(c)

  use tao_struct, only: tao_curve_struct, tao_graph_struct, tao_plot_struct
  type(c_ptr), value :: plot  ! 0D_NOT_type
  type(tao_plot_struct), pointer :: f_plot
  type(c_ptr), value :: graph  ! 0D_NOT_type
  type(tao_graph_struct), pointer :: f_graph
  type(c_ptr), value :: curve  ! 0D_NOT_type
  type(tao_curve_struct), pointer :: f_curve
  call c_f_pointer(plot, f_plot)
  call c_f_pointer(graph, f_graph)
  call c_f_pointer(curve, f_curve)
  call tao_curve_data_setup(f_plot, f_graph, f_curve)

end subroutine
subroutine fortran_tao_curve_datum_calc (eles, plot, curve, who) bind(c)

  use bmad_struct, only: ele_pointer_struct
  use tao_struct, only: tao_curve_struct, tao_plot_struct
  type(c_ptr), intent(in), value :: eles
  type(ele_pointer_struct_container_alloc), pointer :: f_eles
  type(c_ptr), value :: plot  ! 0D_NOT_type
  type(tao_plot_struct), pointer :: f_plot
  type(c_ptr), value :: curve  ! 0D_NOT_type
  type(tao_curve_struct), pointer :: f_curve
  character(kind=c_char) :: who(*)
  character(len=4096), target :: f_who
  nullify(f_eles)
  if (c_associated(eles))   call c_f_pointer(eles, f_eles)
  call c_f_pointer(plot, f_plot)
  call c_f_pointer(curve, f_curve)
  call to_f_str(who, f_who)
  call tao_curve_datum_calc(f_eles%data, f_plot, f_curve, f_who)

end subroutine
subroutine fortran_tao_curve_ele_ref (curve, point_to_ele_ref, ele_track) bind(c)

  use tao_struct, only: tao_curve_struct
  use bmad_struct, only: ele_struct
  type(c_ptr), value :: curve  ! 0D_NOT_type
  type(tao_curve_struct), pointer :: f_curve
  logical(c_bool) :: point_to_ele_ref  ! 0D_NOT_logical
  logical :: f_point_to_ele_ref
  type(c_ptr) :: ele_track  ! 0D_PTR_type
  type(ele_struct), pointer :: f_ele_track
  call c_f_pointer(curve, f_curve)
  f_point_to_ele_ref = point_to_ele_ref
  ! out: f_ele_track 0D_PTR_type
  if (.not. c_associated(ele_track)) return
  call c_f_pointer(ele_track, f_ele_track)
  f_ele_track => tao_curve_ele_ref(f_curve, f_point_to_ele_ref)

  ! out: f_ele_track 0D_PTR_type
  ele_track = c_loc(f_ele_track)
end subroutine
subroutine fortran_tao_curve_ix_uni (curve, ix_uni) bind(c)

  use tao_struct, only: tao_curve_struct
  type(c_ptr), value :: curve  ! 0D_NOT_type
  type(tao_curve_struct), pointer :: f_curve
  integer(c_int) :: ix_uni  ! 0D_NOT_integer
  call c_f_pointer(curve, f_curve)
  ix_uni = tao_curve_ix_uni(f_curve)

end subroutine
subroutine fortran_tao_curve_name (curve, use_region, curve_name) bind(c)

  use tao_struct, only: tao_curve_struct
  type(c_ptr), value :: curve  ! 0D_NOT_type
  type(tao_curve_struct), pointer :: f_curve
  logical(c_bool), optional :: use_region  ! 0D_NOT_logical
  logical, target :: f_use_region
  logical, pointer :: f_use_region_ptr
  character(kind=c_char) :: curve_name(*)
  character(len=4096), target :: f_curve_name
  call c_f_pointer(curve, f_curve)
  call opt_logical_in(use_region, f_use_region, f_use_region_ptr)
  f_curve_name = tao_curve_name(f_curve, f_use_region_ptr)

  call to_c_str(f_curve_name, curve_name)
end subroutine
subroutine fortran_tao_curve_rms_calc (curve, who, rms, mean) bind(c)

  use tao_struct, only: tao_curve_struct
  type(c_ptr), value :: curve  ! 0D_NOT_type
  type(tao_curve_struct), pointer :: f_curve
  character(kind=c_char) :: who(*)
  character(len=4096), target :: f_who
  real(c_double) :: rms  ! 0D_NOT_real
  real(c_double) :: mean  ! 0D_NOT_real
  call c_f_pointer(curve, f_curve)
  call to_f_str(who, f_who)
  call tao_curve_rms_calc(f_curve, f_who, rms, mean)

end subroutine
subroutine fortran_tao_d2_d1_name (d1, show_universe, d2_d1_name) bind(c)

  use tao_struct, only: tao_d1_data_struct
  type(c_ptr), value :: d1  ! 0D_NOT_type
  type(tao_d1_data_struct), pointer :: f_d1
  logical(c_bool), optional :: show_universe  ! 0D_NOT_logical
  logical, target :: f_show_universe
  logical, pointer :: f_show_universe_ptr
  character(kind=c_char) :: d2_d1_name(*)
  character(len=4096), target :: f_d2_d1_name
  call c_f_pointer(d1, f_d1)
  call opt_logical_in(show_universe, f_show_universe, f_show_universe_ptr)
  f_d2_d1_name = tao_d2_d1_name(f_d1, f_show_universe_ptr)

  call to_c_str(f_d2_d1_name, d2_d1_name)
end subroutine
subroutine fortran_tao_d2_data_stuffit (u, d2_name, n_d1_data) bind(c)

  use tao_struct, only: tao_universe_struct
  type(c_ptr), value :: u  ! 0D_NOT_type
  type(tao_universe_struct), pointer :: f_u
  character(kind=c_char) :: d2_name(*)
  character(len=4096), target :: f_d2_name
  integer(c_int) :: n_d1_data  ! 0D_NOT_integer
  call c_f_pointer(u, f_u)
  call to_f_str(d2_name, f_d2_name)
  call tao_d2_data_stuffit(f_u, f_d2_name, n_d1_data)

end subroutine
subroutine fortran_tao_data_check (err) bind(c)

  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  f_err = err
  call tao_data_check(f_err)

end subroutine
subroutine fortran_tao_data_coupling_init (branch) bind(c)

  use bmad_struct, only: branch_struct
  type(c_ptr), value :: branch  ! 0D_NOT_type
  type(branch_struct), pointer :: f_branch
  call c_f_pointer(branch, f_branch)
  call tao_data_coupling_init(f_branch)

end subroutine
subroutine fortran_tao_data_sanity_check (datum, print_err, default_data_type, uni, is_valid) &
    bind(c)

  use tao_struct, only: tao_data_struct, tao_universe_struct
  type(c_ptr), value :: datum  ! 0D_NOT_type
  type(tao_data_struct), pointer :: f_datum
  logical(c_bool) :: print_err  ! 0D_NOT_logical
  logical :: f_print_err
  character(kind=c_char) :: default_data_type(*)
  character(len=4096), target :: f_default_data_type
  type(c_ptr), value :: uni  ! 0D_NOT_type
  type(tao_universe_struct), pointer :: f_uni
  logical(c_bool) :: is_valid  ! 0D_NOT_logical
  call c_f_pointer(datum, f_datum)
  f_print_err = print_err
  call to_f_str(default_data_type, f_default_data_type)
  nullify(f_uni)
  if (c_associated(uni))   call c_f_pointer(uni, f_uni)
  is_valid = tao_data_sanity_check(f_datum, f_print_err, f_default_data_type, f_uni)

end subroutine
subroutine fortran_tao_data_show_use (d2_data, lines, nl) bind(c)

  use tao_struct, only: tao_d2_data_struct
  type(c_ptr), value :: d2_data  ! 0D_NOT_type
  type(tao_d2_data_struct), pointer :: f_d2_data
  type(c_ptr), intent(in), value :: lines
  type(character_container_alloc), pointer :: f_lines
  character(200), allocatable :: f_lines_local(:)
  integer(c_int), optional :: nl  ! 0D_NOT_integer
  call c_f_pointer(d2_data, f_d2_data)
  nullify(f_lines)
  if (c_associated(lines))   call c_f_pointer(lines, f_lines)
  call tao_data_show_use(f_d2_data, f_lines_local, nl)

  !! copy allocatable character result into container
  if (associated(f_lines)) then
    if (allocated(f_lines_local)) then
      if (allocated(f_lines%data)) deallocate(f_lines%data)
      allocate(f_lines%data, source=f_lines_local)
    endif
  endif
end subroutine
subroutine fortran_tao_data_type_substitute (template_, str_out, curve, graph) bind(c)

  use tao_struct, only: tao_curve_struct, tao_graph_struct
  character(kind=c_char) :: template_(*)
  character(len=4096), target :: f_template
  character(kind=c_char) :: str_out(*)
  character(len=4096), target :: f_str_out
  type(c_ptr), value :: curve  ! 0D_NOT_type
  type(tao_curve_struct), pointer :: f_curve
  type(c_ptr), value :: graph  ! 0D_NOT_type
  type(tao_graph_struct), pointer :: f_graph
  call to_f_str(template_, f_template)
  call c_f_pointer(curve, f_curve)
  call c_f_pointer(graph, f_graph)
  call tao_data_type_substitute(f_template, f_str_out, f_curve, f_graph)

  call to_c_str(f_str_out, str_out)
end subroutine
subroutine fortran_tao_data_useit_plot_calc (curve, graph, data, check_s_position, &
    most_invalid) bind(c)

  use tao_struct, only: tao_curve_struct, tao_data_struct, tao_graph_struct
  type(c_ptr), value :: curve  ! 0D_NOT_type
  type(tao_curve_struct), pointer :: f_curve
  type(c_ptr), value :: graph  ! 0D_NOT_type
  type(tao_graph_struct), pointer :: f_graph
  type(array_descriptor_t), intent(in) :: data
  type(tao_data_struct), pointer :: f_data(:)
  type(tao_data_struct), pointer :: f_data_ptr(:)
  logical(c_bool) :: check_s_position  ! 0D_NOT_logical
  logical :: f_check_s_position
  character(kind=c_char) :: most_invalid(*)
  character(len=4096), target :: f_most_invalid
  call c_f_pointer(curve, f_curve)
  call c_f_pointer(graph, f_graph)
  !! type array (1D_NOT_type)
  if (c_associated(data%data_ptr)) then
    call c_f_pointer(data%data_ptr, f_data_ptr, [data%dims(1)])
    f_data => f_data_ptr
  else
    f_data => null()
  endif
  f_check_s_position = check_s_position
  call tao_data_useit_plot_calc(f_curve, f_graph, f_data, f_check_s_position, f_most_invalid)

  call to_c_str(f_most_invalid, most_invalid)
end subroutine
subroutine fortran_tao_datum_has_associated_ele (data_type, branch_geometry, &
    has_associated_ele) bind(c)

  character(kind=c_char) :: data_type(*)
  character(len=4096), target :: f_data_type
  integer(c_int), optional :: branch_geometry  ! 0D_NOT_integer
  integer(c_int) :: has_associated_ele  ! 0D_NOT_integer
  call to_f_str(data_type, f_data_type)
  has_associated_ele = tao_datum_has_associated_ele(f_data_type, branch_geometry)

end subroutine
subroutine fortran_tao_datum_integrate (datum, branch, s_pos, values, valid_value, why_invalid, &
    result) bind(c)

  use tao_struct, only: tao_data_struct
  use bmad_struct, only: branch_struct
  type(c_ptr), value :: datum  ! 0D_NOT_type
  type(tao_data_struct), pointer :: f_datum
  type(c_ptr), value :: branch  ! 0D_NOT_type
  type(branch_struct), pointer :: f_branch
  type(array_descriptor_t), intent(in) :: s_pos
  real(rp), pointer :: f_s_pos(:)
  real(c_double), pointer :: f_s_pos_ptr(:)
  type(array_descriptor_t), intent(in) :: values
  real(rp), pointer :: f_values(:)
  real(c_double), pointer :: f_values_ptr(:)
  logical(c_bool) :: valid_value  ! 0D_NOT_logical
  logical :: f_valid_value
  character(kind=c_char) :: why_invalid(*)
  character(len=4096), target :: f_why_invalid
  real(c_double) :: result  ! 0D_NOT_real
  call c_f_pointer(datum, f_datum)
  call c_f_pointer(branch, f_branch)
  !! general array (1D_NOT_real) in
  if (c_associated(s_pos%data_ptr)) then
    call c_f_pointer(s_pos%data_ptr, f_s_pos_ptr, [s_pos%dims(1)])
    f_s_pos => f_s_pos_ptr
  else
    f_s_pos => null()
  endif
  !! general array (1D_NOT_real) in
  if (c_associated(values%data_ptr)) then
    call c_f_pointer(values%data_ptr, f_values_ptr, [values%dims(1)])
    f_values => f_values_ptr
  else
    f_values => null()
  endif
  result = tao_datum_integrate(f_datum, f_branch, f_s_pos, f_values, f_valid_value, &
      f_why_invalid)

  valid_value = f_valid_value
  call to_c_str(f_why_invalid, why_invalid)
end subroutine
subroutine fortran_tao_datum_name (datum, show_universe, datum_name) bind(c)

  use tao_struct, only: tao_data_struct
  type(c_ptr), value :: datum  ! 0D_NOT_type
  type(tao_data_struct), pointer :: f_datum
  logical(c_bool), optional :: show_universe  ! 0D_NOT_logical
  logical, target :: f_show_universe
  logical, pointer :: f_show_universe_ptr
  character(kind=c_char) :: datum_name(*)
  character(len=4096), target :: f_datum_name
  call c_f_pointer(datum, f_datum)
  call opt_logical_in(show_universe, f_show_universe, f_show_universe_ptr)
  f_datum_name = tao_datum_name(f_datum, f_show_universe_ptr)

  call to_c_str(f_datum_name, datum_name)
end subroutine
subroutine fortran_tao_datum_s_position (datum, ele, s_pos) bind(c)

  use tao_struct, only: tao_data_struct
  use bmad_struct, only: ele_struct
  type(c_ptr), value :: datum  ! 0D_NOT_type
  type(tao_data_struct), pointer :: f_datum
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  real(c_double) :: s_pos  ! 0D_NOT_real
  call c_f_pointer(datum, f_datum)
  call c_f_pointer(ele, f_ele)
  s_pos = tao_datum_s_position(f_datum, f_ele)

end subroutine
subroutine fortran_tao_de_optimizer (abort) bind(c)

  logical(c_bool) :: abort  ! 0D_NOT_logical
  logical :: f_abort
  call tao_de_optimizer(f_abort)

  abort = f_abort
end subroutine
subroutine fortran_tao_deallocate_plot_cache (plot_cache) bind(c)

  use tao_struct, only: tao_plot_cache_struct
  type(c_ptr), intent(in), value :: plot_cache
  type(tao_plot_cache_struct_container_alloc), pointer :: f_plot_cache
  nullify(f_plot_cache)
  if (c_associated(plot_cache))   call c_f_pointer(plot_cache, f_plot_cache)
  call tao_deallocate_plot_cache(f_plot_cache%data)

end subroutine
subroutine fortran_tao_deallocate_tree (tree) bind(c)

  use tao_struct, only: tao_eval_node_struct
  type(c_ptr), value :: tree  ! 0D_NOT_type
  type(tao_eval_node_struct), pointer :: f_tree
  call c_f_pointer(tree, f_tree)
  call tao_deallocate_tree(f_tree)

end subroutine
subroutine fortran_tao_destroy_plot_window () bind(c)

  call tao_destroy_plot_window()

end subroutine
subroutine fortran_tao_dmerit_calc () bind(c)

  call tao_dmerit_calc()

end subroutine
subroutine fortran_tao_dmodel_dvar_calc (force_calc, err_flag) bind(c)

  logical(c_bool) :: force_calc  ! 0D_NOT_logical
  logical :: f_force_calc
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  f_force_calc = force_calc
  call tao_dmodel_dvar_calc(f_force_calc, f_err_flag)

  err_flag = f_err_flag
end subroutine
subroutine fortran_tao_do_wire_scan (ele, theta, beam, moment) bind(c)

  use bmad_struct, only: beam_struct, ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  real(c_double) :: theta  ! 0D_NOT_real
  type(c_ptr), value :: beam  ! 0D_NOT_type
  type(beam_struct), pointer :: f_beam
  real(c_double) :: moment  ! 0D_NOT_real
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(beam, f_beam)
  moment = tao_do_wire_scan(f_ele, theta, f_beam)

end subroutine
subroutine fortran_tao_draw_beam_chamber_wall (plot, graph) bind(c)

  use tao_struct, only: tao_graph_struct, tao_plot_struct
  type(c_ptr), value :: plot  ! 0D_NOT_type
  type(tao_plot_struct), pointer :: f_plot
  type(c_ptr), value :: graph  ! 0D_NOT_type
  type(tao_graph_struct), pointer :: f_graph
  call c_f_pointer(plot, f_plot)
  call c_f_pointer(graph, f_graph)
  call tao_draw_beam_chamber_wall(f_plot, f_graph)

end subroutine
subroutine fortran_tao_draw_curve_data (plot, graph, curve, have_data) bind(c)

  use tao_struct, only: tao_curve_struct, tao_graph_struct, tao_plot_struct
  type(c_ptr), value :: plot  ! 0D_NOT_type
  type(tao_plot_struct), pointer :: f_plot
  type(c_ptr), value :: graph  ! 0D_NOT_type
  type(tao_graph_struct), pointer :: f_graph
  type(c_ptr), value :: curve  ! 0D_NOT_type
  type(tao_curve_struct), pointer :: f_curve
  logical(c_bool) :: have_data  ! 0D_NOT_logical
  logical :: f_have_data
  call c_f_pointer(plot, f_plot)
  call c_f_pointer(graph, f_graph)
  call c_f_pointer(curve, f_curve)
  f_have_data = have_data
  call tao_draw_curve_data(f_plot, f_graph, f_curve, f_have_data)

  have_data = f_have_data
end subroutine
subroutine fortran_tao_draw_ele_for_floor_plan (plot, graph, tao_lat, ele, ele_shape, &
    label_name, offset1, offset2) bind(c)

  use tao_struct, only: tao_ele_shape_struct, tao_graph_struct, tao_lattice_struct, tao_plot_struct
  use bmad_struct, only: ele_struct
  type(c_ptr), value :: plot  ! 0D_NOT_type
  type(tao_plot_struct), pointer :: f_plot
  type(c_ptr), value :: graph  ! 0D_NOT_type
  type(tao_graph_struct), pointer :: f_graph
  type(c_ptr), value :: tao_lat  ! 0D_NOT_type
  type(tao_lattice_struct), pointer :: f_tao_lat
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: ele_shape  ! 0D_PTR_type
  type(tao_ele_shape_struct), pointer :: f_ele_shape
  character(kind=c_char) :: label_name(*)
  character(len=4096), target :: f_label_name
  real(c_double) :: offset1  ! 0D_NOT_real
  real(c_double) :: offset2  ! 0D_NOT_real
  call c_f_pointer(plot, f_plot)
  call c_f_pointer(graph, f_graph)
  call c_f_pointer(tao_lat, f_tao_lat)
  call c_f_pointer(ele, f_ele)
  ! in: f_ele_shape 0D_PTR_type
  if (.not. c_associated(ele_shape)) return
  call c_f_pointer(ele_shape, f_ele_shape)
  call to_f_str(label_name, f_label_name)
  call tao_draw_ele_for_floor_plan(f_plot, f_graph, f_tao_lat, f_ele, f_ele_shape, &
      f_label_name, offset1, offset2)

end subroutine
subroutine fortran_tao_draw_floor_plan (plot, graph) bind(c)

  use tao_struct, only: tao_graph_struct, tao_plot_struct
  type(c_ptr), value :: plot  ! 0D_NOT_type
  type(tao_plot_struct), pointer :: f_plot
  type(c_ptr), value :: graph  ! 0D_NOT_type
  type(tao_graph_struct), pointer :: f_graph
  call c_f_pointer(plot, f_plot)
  call c_f_pointer(graph, f_graph)
  call tao_draw_floor_plan(f_plot, f_graph)

end subroutine
subroutine fortran_tao_draw_graph_axes (plot, graph) bind(c)

  use tao_struct, only: tao_graph_struct, tao_plot_struct
  type(c_ptr), value :: plot  ! 0D_NOT_type
  type(tao_plot_struct), pointer :: f_plot
  type(c_ptr), value :: graph  ! 0D_NOT_type
  type(tao_graph_struct), pointer :: f_graph
  call c_f_pointer(plot, f_plot)
  call c_f_pointer(graph, f_graph)
  call tao_draw_graph_axes(f_plot, f_graph)

end subroutine
subroutine fortran_tao_draw_histogram_data (plot, graph, curve, have_data) bind(c)

  use tao_struct, only: tao_curve_struct, tao_graph_struct, tao_plot_struct
  type(c_ptr), value :: plot  ! 0D_NOT_type
  type(tao_plot_struct), pointer :: f_plot
  type(c_ptr), value :: graph  ! 0D_NOT_type
  type(tao_graph_struct), pointer :: f_graph
  type(c_ptr), value :: curve  ! 0D_NOT_type
  type(tao_curve_struct), pointer :: f_curve
  logical(c_bool) :: have_data  ! 0D_NOT_logical
  logical :: f_have_data
  call c_f_pointer(plot, f_plot)
  call c_f_pointer(graph, f_graph)
  call c_f_pointer(curve, f_curve)
  f_have_data = have_data
  call tao_draw_histogram_data(f_plot, f_graph, f_curve, f_have_data)

  have_data = f_have_data
end subroutine
subroutine fortran_tao_draw_lat_layout (plot, graph) bind(c)

  use tao_struct, only: tao_graph_struct, tao_plot_struct
  type(c_ptr), value :: plot  ! 0D_NOT_type
  type(tao_plot_struct), pointer :: f_plot
  type(c_ptr), value :: graph  ! 0D_NOT_type
  type(tao_graph_struct), pointer :: f_graph
  call c_f_pointer(plot, f_plot)
  call c_f_pointer(graph, f_graph)
  call tao_draw_lat_layout(f_plot, f_graph)

end subroutine
subroutine fortran_tao_draw_plots (do_clear) bind(c)

  logical(c_bool), optional :: do_clear  ! 0D_NOT_logical
  logical, target :: f_do_clear
  logical, pointer :: f_do_clear_ptr
  call opt_logical_in(do_clear, f_do_clear, f_do_clear_ptr)
  call tao_draw_plots(f_do_clear_ptr)

end subroutine
subroutine fortran_tao_ele_geometry_with_misalignments (datum, ele, valid_value, why_invalid, &
    value) bind(c)

  use tao_struct, only: tao_data_struct
  use bmad_struct, only: ele_struct
  type(c_ptr), value :: datum  ! 0D_NOT_type
  type(tao_data_struct), pointer :: f_datum
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  logical(c_bool) :: valid_value  ! 0D_NOT_logical
  logical :: f_valid_value
  character(kind=c_char) :: why_invalid(*)
  character(len=4096), target :: f_why_invalid
  real(c_double) :: value  ! 0D_NOT_real
  call c_f_pointer(datum, f_datum)
  call c_f_pointer(ele, f_ele)
  value = tao_ele_geometry_with_misalignments(f_datum, f_ele, f_valid_value, f_why_invalid)

  valid_value = f_valid_value
  call to_c_str(f_why_invalid, why_invalid)
end subroutine
subroutine fortran_tao_ele_shape_info (ix_uni, ele, ele_shapes, e_shape, label_name, y1, y2, &
    ix_shape_min, include_undrawn) bind(c)

  use bmad_struct, only: ele_struct
  use tao_struct, only: tao_ele_shape_struct
  integer(c_int) :: ix_uni  ! 0D_NOT_integer
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(array_descriptor_t), intent(in) :: ele_shapes
  type(tao_ele_shape_struct), pointer :: f_ele_shapes(:)
  type(tao_ele_shape_struct), pointer :: f_ele_shapes_ptr(:)
  type(c_ptr) :: e_shape  ! 0D_PTR_type
  type(tao_ele_shape_struct), pointer :: f_e_shape
  character(kind=c_char) :: label_name(*)
  character(len=4096), target :: f_label_name
  real(c_double) :: y1  ! 0D_NOT_real
  real(c_double) :: y2  ! 0D_NOT_real
  integer(c_int), optional :: ix_shape_min  ! 0D_NOT_integer
  logical(c_bool), optional :: include_undrawn  ! 0D_NOT_logical
  logical, target :: f_include_undrawn
  logical, pointer :: f_include_undrawn_ptr
  call c_f_pointer(ele, f_ele)
  !! type array (1D_NOT_type)
  if (c_associated(ele_shapes%data_ptr)) then
    call c_f_pointer(ele_shapes%data_ptr, f_ele_shapes_ptr, [ele_shapes%dims(1)])
    f_ele_shapes => f_ele_shapes_ptr
  else
    f_ele_shapes => null()
  endif
  nullify(f_e_shape)
  if (c_associated(e_shape))   call c_f_pointer(e_shape, f_e_shape)
  call opt_logical_in(include_undrawn, f_include_undrawn, f_include_undrawn_ptr)
  call tao_ele_shape_info(ix_uni, f_ele, f_ele_shapes, f_e_shape, f_label_name, y1, y2, &
      ix_shape_min, f_include_undrawn_ptr)

  ! out: f_e_shape 0D_PTR_type
  e_shape = c_loc(f_e_shape)
  call to_c_str(f_label_name, label_name)
end subroutine
subroutine fortran_tao_ele_shape_input_to_struct (shape_input, namelist_name, shape_struct) &
    bind(c)

  use tao_input_struct, only: tao_ele_shape_input
  use tao_struct, only: tao_ele_shape_struct
  type(c_ptr), value :: shape_input  ! 0D_NOT_type
  type(tao_ele_shape_input), pointer :: f_shape_input
  character(kind=c_char), optional :: namelist_name(*)
  character(len=4096), target :: f_namelist_name
  character(len=4096), pointer :: f_namelist_name_call_ptr
  type(c_ptr), value :: shape_struct  ! 0D_NOT_type
  type(tao_ele_shape_struct), pointer :: f_shape_struct
  call c_f_pointer(shape_input, f_shape_input)
  call opt_str_in(namelist_name, f_namelist_name, f_namelist_name_call_ptr, .true.)
  call c_f_pointer(shape_struct, f_shape_struct)
  f_shape_struct = tao_ele_shape_input_to_struct(f_shape_input, f_namelist_name_call_ptr)

end subroutine
subroutine fortran_tao_ele_shape_struct_to_input (shape_struct, shape_input) bind(c)

  use tao_struct, only: tao_ele_shape_struct
  use tao_input_struct, only: tao_ele_shape_input
  type(c_ptr), value :: shape_struct  ! 0D_NOT_type
  type(tao_ele_shape_struct), pointer :: f_shape_struct
  type(c_ptr), value :: shape_input  ! 0D_NOT_type
  type(tao_ele_shape_input), pointer :: f_shape_input
  call c_f_pointer(shape_struct, f_shape_struct)
  call c_f_pointer(shape_input, f_shape_input)
  f_shape_input = tao_ele_shape_struct_to_input(f_shape_struct)

end subroutine
subroutine fortran_tao_enum_value_names (who, names, ix_names, ele, switch_attribs) bind(c)

  use bmad_struct, only: ele_struct
  character(kind=c_char) :: who(*)
  character(len=4096), target :: f_who
  type(c_ptr), intent(in), value :: names
  type(character_container_alloc), pointer :: f_names
  character(200), allocatable :: f_names_local(:)
  type(c_ptr), intent(in), value :: ix_names
  type(integer_container_alloc), pointer :: f_ix_names
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  logical(c_bool), optional :: switch_attribs  ! 0D_NOT_logical
  logical, target :: f_switch_attribs
  logical, pointer :: f_switch_attribs_ptr
  call to_f_str(who, f_who)
  nullify(f_names)
  if (c_associated(names))   call c_f_pointer(names, f_names)
  nullify(f_ix_names)
  if (c_associated(ix_names))   call c_f_pointer(ix_names, f_ix_names)
  nullify(f_ele)
  if (c_associated(ele))   call c_f_pointer(ele, f_ele)
  call opt_logical_in(switch_attribs, f_switch_attribs, f_switch_attribs_ptr)
  call tao_enum_value_names(f_who, f_names_local, f_ix_names%data, f_ele, f_switch_attribs_ptr)

  !! copy allocatable character result into container
  if (associated(f_names)) then
    if (allocated(f_names_local)) then
      if (allocated(f_names%data)) deallocate(f_names%data)
      allocate(f_names%data, source=f_names_local)
    endif
  endif
end subroutine
subroutine fortran_tao_eval_floor_orbit (datum, ele, orbit, bunch_params, valid_value, &
    why_invalid, value) bind(c)

  use tao_struct, only: tao_data_struct
  use bmad_struct, only: bunch_params_struct, coord_struct, ele_struct
  type(c_ptr), value :: datum  ! 0D_NOT_type
  type(tao_data_struct), pointer :: f_datum
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  type(c_ptr), value :: bunch_params  ! 0D_NOT_type
  type(bunch_params_struct), pointer :: f_bunch_params
  logical(c_bool) :: valid_value  ! 0D_NOT_logical
  logical :: f_valid_value
  character(kind=c_char) :: why_invalid(*)
  character(len=4096), target :: f_why_invalid
  real(c_double) :: value  ! 0D_NOT_real
  call c_f_pointer(datum, f_datum)
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(orbit, f_orbit)
  call c_f_pointer(bunch_params, f_bunch_params)
  value = tao_eval_floor_orbit(f_datum, f_ele, f_orbit, f_bunch_params, f_valid_value, &
      f_why_invalid)

  valid_value = f_valid_value
  call to_c_str(f_why_invalid, why_invalid)
end subroutine
subroutine fortran_tao_evaluate_a_datum (datum, u, tao_lat, datum_value, valid_value, &
    why_invalid, called_from_lat_calc, print_err) bind(c)

  use tao_struct, only: tao_data_struct, tao_lattice_struct, tao_universe_struct
  type(c_ptr), value :: datum  ! 0D_NOT_type
  type(tao_data_struct), pointer :: f_datum
  type(c_ptr), value :: u  ! 0D_NOT_type
  type(tao_universe_struct), pointer :: f_u
  type(c_ptr), value :: tao_lat  ! 0D_NOT_type
  type(tao_lattice_struct), pointer :: f_tao_lat
  real(c_double) :: datum_value  ! 0D_NOT_real
  logical(c_bool) :: valid_value  ! 0D_NOT_logical
  logical :: f_valid_value
  character(kind=c_char), optional :: why_invalid(*)
  character(len=4096), target :: f_why_invalid
  character(len=4096), pointer :: f_why_invalid_call_ptr
  logical(c_bool), optional :: called_from_lat_calc  ! 0D_NOT_logical
  logical, target :: f_called_from_lat_calc
  logical, pointer :: f_called_from_lat_calc_ptr
  logical(c_bool), optional :: print_err  ! 0D_NOT_logical
  logical, target :: f_print_err
  logical, pointer :: f_print_err_ptr
  call c_f_pointer(datum, f_datum)
  call c_f_pointer(u, f_u)
  call c_f_pointer(tao_lat, f_tao_lat)
  call opt_str_in(why_invalid, f_why_invalid, f_why_invalid_call_ptr, .false.)
  call opt_logical_in(called_from_lat_calc, f_called_from_lat_calc, f_called_from_lat_calc_ptr)
  call opt_logical_in(print_err, f_print_err, f_print_err_ptr)
  call tao_evaluate_a_datum(f_datum, f_u, f_tao_lat, datum_value, f_valid_value, &
      f_why_invalid_call_ptr, f_called_from_lat_calc_ptr, f_print_err_ptr)

  valid_value = f_valid_value
  if (present(why_invalid)) call to_c_str(f_why_invalid, why_invalid)
end subroutine
subroutine fortran_tao_evaluate_datum_at_s (datum, tao_lat, ele, ele_ref, valid_value, err_str, &
    bad_datum, value) bind(c)

  use tao_struct, only: tao_data_struct, tao_lattice_struct
  use bmad_struct, only: ele_struct
  type(c_ptr), value :: datum  ! 0D_NOT_type
  type(tao_data_struct), pointer :: f_datum
  type(c_ptr), value :: tao_lat  ! 0D_NOT_type
  type(tao_lattice_struct), pointer :: f_tao_lat
  type(c_ptr), value :: ele  ! 0D_PTR_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: ele_ref  ! 0D_PTR_type
  type(ele_struct), pointer :: f_ele_ref
  logical(c_bool) :: valid_value  ! 0D_NOT_logical
  logical :: f_valid_value
  character(kind=c_char) :: err_str(*)
  character(len=4096), target :: f_err_str
  logical(c_bool) :: bad_datum  ! 0D_NOT_logical
  logical :: f_bad_datum
  real(c_double) :: value  ! 0D_NOT_real
  call c_f_pointer(datum, f_datum)
  call c_f_pointer(tao_lat, f_tao_lat)
  ! in: f_ele 0D_PTR_type
  if (.not. c_associated(ele)) return
  call c_f_pointer(ele, f_ele)
  ! in: f_ele_ref 0D_PTR_type
  if (.not. c_associated(ele_ref)) return
  call c_f_pointer(ele_ref, f_ele_ref)
  f_valid_value = valid_value
  value = tao_evaluate_datum_at_s(f_datum, f_tao_lat, f_ele, f_ele_ref, f_valid_value, &
      f_err_str, f_bad_datum)

  call to_c_str(f_err_str, err_str)
  bad_datum = f_bad_datum
end subroutine
subroutine fortran_tao_evaluate_element_parameters (err, param_name, values, print_err, &
    dflt_ele, dflt_source, dflt_component, dflt_uni, eval_point, info) bind(c)

  use bmad_struct, only: ele_struct
  use tao_struct, only: tao_expression_info_struct
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  character(kind=c_char) :: param_name(*)
  character(len=4096), target :: f_param_name
  type(c_ptr), intent(in), value :: values
  type(real_container_alloc), pointer :: f_values
  logical(c_bool) :: print_err  ! 0D_NOT_logical
  logical :: f_print_err
  type(c_ptr), value :: dflt_ele  ! 0D_PTR_type
  type(ele_struct), pointer :: f_dflt_ele
  character(kind=c_char) :: dflt_source(*)
  character(len=4096), target :: f_dflt_source
  character(kind=c_char), optional :: dflt_component(*)
  character(len=4096), target :: f_dflt_component
  character(len=4096), pointer :: f_dflt_component_call_ptr
  integer(c_int), optional :: dflt_uni  ! 0D_NOT_integer
  integer(c_int), optional :: eval_point  ! 0D_NOT_integer
  type(c_ptr), intent(in), value :: info
  type(tao_expression_info_struct_container_alloc), pointer :: f_info
  call to_f_str(param_name, f_param_name)
  nullify(f_values)
  if (c_associated(values))   call c_f_pointer(values, f_values)
  f_print_err = print_err
  nullify(f_dflt_ele)
  if (c_associated(dflt_ele))   call c_f_pointer(dflt_ele, f_dflt_ele)
  call to_f_str(dflt_source, f_dflt_source)
  call opt_str_in(dflt_component, f_dflt_component, f_dflt_component_call_ptr, .true.)
  nullify(f_info)
  if (c_associated(info))   call c_f_pointer(info, f_info)
  call tao_evaluate_element_parameters(f_err, f_param_name, f_values%data, f_print_err, &
      f_dflt_ele, f_dflt_source, f_dflt_component_call_ptr, dflt_uni, eval_point, f_info%data)

  err = f_err
end subroutine
subroutine fortran_tao_evaluate_expression (expression, n_size, use_good_user, value, err_flag, &
    print_err, info, stack, dflt_component, dflt_source, dflt_ele_ref, dflt_ele_start, &
    dflt_ele, dflt_dat_or_var_index, dflt_uni, dflt_eval_point, dflt_s_offset, dflt_orbit, &
    datum) bind(c)

  use tao_struct, only: tao_data_struct, tao_eval_node_struct, tao_expression_info_struct
  use bmad_struct, only: coord_struct, ele_struct
  character(kind=c_char) :: expression(*)
  character(len=4096), target :: f_expression
  integer(c_int) :: n_size  ! 0D_NOT_integer
  logical(c_bool) :: use_good_user  ! 0D_NOT_logical
  logical :: f_use_good_user
  type(c_ptr), intent(in), value :: value
  type(real_container_alloc), pointer :: f_value
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  logical(c_bool), optional :: print_err  ! 0D_NOT_logical
  logical, target :: f_print_err
  logical, pointer :: f_print_err_ptr
  type(c_ptr), intent(in), value :: info
  type(tao_expression_info_struct_container_alloc), pointer :: f_info
  type(c_ptr), intent(in), value :: stack
  type(tao_eval_node_struct_container_alloc), pointer :: f_stack
  character(kind=c_char), optional :: dflt_component(*)
  character(len=4096), target :: f_dflt_component
  character(len=4096), pointer :: f_dflt_component_call_ptr
  character(kind=c_char), optional :: dflt_source(*)
  character(len=4096), target :: f_dflt_source
  character(len=4096), pointer :: f_dflt_source_call_ptr
  type(c_ptr), value :: dflt_ele_ref  ! 0D_PTR_type
  type(ele_struct), pointer :: f_dflt_ele_ref
  type(c_ptr), value :: dflt_ele_start  ! 0D_PTR_type
  type(ele_struct), pointer :: f_dflt_ele_start
  type(c_ptr), value :: dflt_ele  ! 0D_PTR_type
  type(ele_struct), pointer :: f_dflt_ele
  character(kind=c_char), optional :: dflt_dat_or_var_index(*)
  character(len=4096), target :: f_dflt_dat_or_var_index
  character(len=4096), pointer :: f_dflt_dat_or_var_index_call_ptr
  integer(c_int), optional :: dflt_uni  ! 0D_NOT_integer
  integer(c_int), optional :: dflt_eval_point  ! 0D_NOT_integer
  real(c_double), optional :: dflt_s_offset  ! 0D_NOT_real
  type(c_ptr), value :: dflt_orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_dflt_orbit
  type(c_ptr), value :: datum  ! 0D_NOT_type
  type(tao_data_struct), pointer :: f_datum
  call to_f_str(expression, f_expression)
  f_use_good_user = use_good_user
  nullify(f_value)
  if (c_associated(value))   call c_f_pointer(value, f_value)
  call opt_logical_in(print_err, f_print_err, f_print_err_ptr)
  nullify(f_info)
  if (c_associated(info))   call c_f_pointer(info, f_info)
  nullify(f_stack)
  if (c_associated(stack))   call c_f_pointer(stack, f_stack)
  call opt_str_in(dflt_component, f_dflt_component, f_dflt_component_call_ptr, .true.)
  call opt_str_in(dflt_source, f_dflt_source, f_dflt_source_call_ptr, .true.)
  nullify(f_dflt_ele_ref)
  if (c_associated(dflt_ele_ref))   call c_f_pointer(dflt_ele_ref, f_dflt_ele_ref)
  nullify(f_dflt_ele_start)
  if (c_associated(dflt_ele_start))   call c_f_pointer(dflt_ele_start, f_dflt_ele_start)
  nullify(f_dflt_ele)
  if (c_associated(dflt_ele))   call c_f_pointer(dflt_ele, f_dflt_ele)
  call opt_str_in(dflt_dat_or_var_index, f_dflt_dat_or_var_index, f_dflt_dat_or_var_index_call_ptr, .true.)
  nullify(f_dflt_orbit)
  if (c_associated(dflt_orbit))   call c_f_pointer(dflt_orbit, f_dflt_orbit)
  nullify(f_datum)
  if (c_associated(datum))   call c_f_pointer(datum, f_datum)
  call tao_evaluate_expression(f_expression, n_size, f_use_good_user, f_value%data, f_err_flag, &
      f_print_err_ptr, f_info%data, f_stack%data, f_dflt_component_call_ptr, &
      f_dflt_source_call_ptr, f_dflt_ele_ref, f_dflt_ele_start, f_dflt_ele, &
      f_dflt_dat_or_var_index_call_ptr, dflt_uni, dflt_eval_point, dflt_s_offset, f_dflt_orbit, &
      f_datum)

  err_flag = f_err_flag
end subroutine
subroutine fortran_tao_evaluate_expression_new (expression, n_size, use_good_user, value, &
    err_flag, print_err, info, stack, dflt_component, dflt_source, dflt_ele_ref, &
    dflt_ele_start, dflt_ele, dflt_dat_or_var_index, dflt_uni, dflt_eval_point, dflt_s_offset, &
    dflt_orbit, datum) bind(c)

  use tao_struct, only: tao_data_struct, tao_eval_node_struct, tao_expression_info_struct
  use bmad_struct, only: coord_struct, ele_struct
  character(kind=c_char) :: expression(*)
  character(len=4096), target :: f_expression
  integer(c_int) :: n_size  ! 0D_NOT_integer
  logical(c_bool) :: use_good_user  ! 0D_NOT_logical
  logical :: f_use_good_user
  type(c_ptr), intent(in), value :: value
  type(real_container_alloc), pointer :: f_value
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  logical(c_bool), optional :: print_err  ! 0D_NOT_logical
  logical, target :: f_print_err
  logical, pointer :: f_print_err_ptr
  type(c_ptr), intent(in), value :: info
  type(tao_expression_info_struct_container_alloc), pointer :: f_info
  type(c_ptr), intent(in), value :: stack
  type(tao_eval_node_struct_container_alloc), pointer :: f_stack
  character(kind=c_char), optional :: dflt_component(*)
  character(len=4096), target :: f_dflt_component
  character(len=4096), pointer :: f_dflt_component_call_ptr
  character(kind=c_char), optional :: dflt_source(*)
  character(len=4096), target :: f_dflt_source
  character(len=4096), pointer :: f_dflt_source_call_ptr
  type(c_ptr), value :: dflt_ele_ref  ! 0D_PTR_type
  type(ele_struct), pointer :: f_dflt_ele_ref
  type(c_ptr), value :: dflt_ele_start  ! 0D_PTR_type
  type(ele_struct), pointer :: f_dflt_ele_start
  type(c_ptr), value :: dflt_ele  ! 0D_PTR_type
  type(ele_struct), pointer :: f_dflt_ele
  character(kind=c_char), optional :: dflt_dat_or_var_index(*)
  character(len=4096), target :: f_dflt_dat_or_var_index
  character(len=4096), pointer :: f_dflt_dat_or_var_index_call_ptr
  integer(c_int), optional :: dflt_uni  ! 0D_NOT_integer
  integer(c_int), optional :: dflt_eval_point  ! 0D_NOT_integer
  real(c_double), optional :: dflt_s_offset  ! 0D_NOT_real
  type(c_ptr), value :: dflt_orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_dflt_orbit
  type(c_ptr), value :: datum  ! 0D_NOT_type
  type(tao_data_struct), pointer :: f_datum
  call to_f_str(expression, f_expression)
  f_use_good_user = use_good_user
  nullify(f_value)
  if (c_associated(value))   call c_f_pointer(value, f_value)
  call opt_logical_in(print_err, f_print_err, f_print_err_ptr)
  nullify(f_info)
  if (c_associated(info))   call c_f_pointer(info, f_info)
  nullify(f_stack)
  if (c_associated(stack))   call c_f_pointer(stack, f_stack)
  call opt_str_in(dflt_component, f_dflt_component, f_dflt_component_call_ptr, .true.)
  call opt_str_in(dflt_source, f_dflt_source, f_dflt_source_call_ptr, .true.)
  nullify(f_dflt_ele_ref)
  if (c_associated(dflt_ele_ref))   call c_f_pointer(dflt_ele_ref, f_dflt_ele_ref)
  nullify(f_dflt_ele_start)
  if (c_associated(dflt_ele_start))   call c_f_pointer(dflt_ele_start, f_dflt_ele_start)
  nullify(f_dflt_ele)
  if (c_associated(dflt_ele))   call c_f_pointer(dflt_ele, f_dflt_ele)
  call opt_str_in(dflt_dat_or_var_index, f_dflt_dat_or_var_index, f_dflt_dat_or_var_index_call_ptr, .true.)
  nullify(f_dflt_orbit)
  if (c_associated(dflt_orbit))   call c_f_pointer(dflt_orbit, f_dflt_orbit)
  nullify(f_datum)
  if (c_associated(datum))   call c_f_pointer(datum, f_datum)
  call tao_evaluate_expression_new(f_expression, n_size, f_use_good_user, f_value%data, &
      f_err_flag, f_print_err_ptr, f_info%data, f_stack%data, f_dflt_component_call_ptr, &
      f_dflt_source_call_ptr, f_dflt_ele_ref, f_dflt_ele_start, f_dflt_ele, &
      f_dflt_dat_or_var_index_call_ptr, dflt_uni, dflt_eval_point, dflt_s_offset, f_dflt_orbit, &
      f_datum)

  err_flag = f_err_flag
end subroutine
subroutine fortran_tao_evaluate_expression_old (expression, n_size, use_good_user, value, &
    err_flag, print_err, info, stack, dflt_component, dflt_source, dflt_ele_ref, &
    dflt_ele_start, dflt_ele, dflt_dat_or_var_index, dflt_uni, dflt_eval_point, dflt_s_offset, &
    dflt_orbit, datum) bind(c)

  use tao_struct, only: tao_data_struct, tao_eval_node_struct, tao_expression_info_struct
  use bmad_struct, only: coord_struct, ele_struct
  character(kind=c_char) :: expression(*)
  character(len=4096), target :: f_expression
  integer(c_int) :: n_size  ! 0D_NOT_integer
  logical(c_bool) :: use_good_user  ! 0D_NOT_logical
  logical :: f_use_good_user
  type(c_ptr), intent(in), value :: value
  type(real_container_alloc), pointer :: f_value
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  logical(c_bool), optional :: print_err  ! 0D_NOT_logical
  logical, target :: f_print_err
  logical, pointer :: f_print_err_ptr
  type(c_ptr), intent(in), value :: info
  type(tao_expression_info_struct_container_alloc), pointer :: f_info
  type(c_ptr), intent(in), value :: stack
  type(tao_eval_node_struct_container_alloc), pointer :: f_stack
  character(kind=c_char), optional :: dflt_component(*)
  character(len=4096), target :: f_dflt_component
  character(len=4096), pointer :: f_dflt_component_call_ptr
  character(kind=c_char), optional :: dflt_source(*)
  character(len=4096), target :: f_dflt_source
  character(len=4096), pointer :: f_dflt_source_call_ptr
  type(c_ptr), value :: dflt_ele_ref  ! 0D_PTR_type
  type(ele_struct), pointer :: f_dflt_ele_ref
  type(c_ptr), value :: dflt_ele_start  ! 0D_PTR_type
  type(ele_struct), pointer :: f_dflt_ele_start
  type(c_ptr), value :: dflt_ele  ! 0D_PTR_type
  type(ele_struct), pointer :: f_dflt_ele
  character(kind=c_char), optional :: dflt_dat_or_var_index(*)
  character(len=4096), target :: f_dflt_dat_or_var_index
  character(len=4096), pointer :: f_dflt_dat_or_var_index_call_ptr
  integer(c_int), optional :: dflt_uni  ! 0D_NOT_integer
  integer(c_int), optional :: dflt_eval_point  ! 0D_NOT_integer
  real(c_double), optional :: dflt_s_offset  ! 0D_NOT_real
  type(c_ptr), value :: dflt_orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_dflt_orbit
  type(c_ptr), value :: datum  ! 0D_NOT_type
  type(tao_data_struct), pointer :: f_datum
  call to_f_str(expression, f_expression)
  f_use_good_user = use_good_user
  nullify(f_value)
  if (c_associated(value))   call c_f_pointer(value, f_value)
  call opt_logical_in(print_err, f_print_err, f_print_err_ptr)
  nullify(f_info)
  if (c_associated(info))   call c_f_pointer(info, f_info)
  nullify(f_stack)
  if (c_associated(stack))   call c_f_pointer(stack, f_stack)
  call opt_str_in(dflt_component, f_dflt_component, f_dflt_component_call_ptr, .true.)
  call opt_str_in(dflt_source, f_dflt_source, f_dflt_source_call_ptr, .true.)
  nullify(f_dflt_ele_ref)
  if (c_associated(dflt_ele_ref))   call c_f_pointer(dflt_ele_ref, f_dflt_ele_ref)
  nullify(f_dflt_ele_start)
  if (c_associated(dflt_ele_start))   call c_f_pointer(dflt_ele_start, f_dflt_ele_start)
  nullify(f_dflt_ele)
  if (c_associated(dflt_ele))   call c_f_pointer(dflt_ele, f_dflt_ele)
  call opt_str_in(dflt_dat_or_var_index, f_dflt_dat_or_var_index, f_dflt_dat_or_var_index_call_ptr, .true.)
  nullify(f_dflt_orbit)
  if (c_associated(dflt_orbit))   call c_f_pointer(dflt_orbit, f_dflt_orbit)
  nullify(f_datum)
  if (c_associated(datum))   call c_f_pointer(datum, f_datum)
  call tao_evaluate_expression_old(f_expression, n_size, f_use_good_user, f_value%data, &
      f_err_flag, f_print_err_ptr, f_info%data, f_stack%data, f_dflt_component_call_ptr, &
      f_dflt_source_call_ptr, f_dflt_ele_ref, f_dflt_ele_start, f_dflt_ele, &
      f_dflt_dat_or_var_index_call_ptr, dflt_uni, dflt_eval_point, dflt_s_offset, f_dflt_orbit, &
      f_datum)

  err_flag = f_err_flag
end subroutine
subroutine fortran_tao_evaluate_lat_or_beam_data (err, data_name, values, print_err, &
    default_source, dflt_ele_ref, dflt_ele_start, dflt_ele, dflt_component, dflt_uni, &
    dflt_eval_point, dflt_s_offset) bind(c)

  use bmad_struct, only: ele_struct
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  character(kind=c_char) :: data_name(*)
  character(len=4096), target :: f_data_name
  type(c_ptr), intent(in), value :: values
  type(real_container_alloc), pointer :: f_values
  logical(c_bool) :: print_err  ! 0D_NOT_logical
  logical :: f_print_err
  character(kind=c_char) :: default_source(*)
  character(len=4096), target :: f_default_source
  type(c_ptr), value :: dflt_ele_ref  ! 0D_PTR_type
  type(ele_struct), pointer :: f_dflt_ele_ref
  type(c_ptr), value :: dflt_ele_start  ! 0D_PTR_type
  type(ele_struct), pointer :: f_dflt_ele_start
  type(c_ptr), value :: dflt_ele  ! 0D_PTR_type
  type(ele_struct), pointer :: f_dflt_ele
  character(kind=c_char), optional :: dflt_component(*)
  character(len=4096), target :: f_dflt_component
  character(len=4096), pointer :: f_dflt_component_call_ptr
  integer(c_int), optional :: dflt_uni  ! 0D_NOT_integer
  integer(c_int), optional :: dflt_eval_point  ! 0D_NOT_integer
  real(c_double), optional :: dflt_s_offset  ! 0D_NOT_real
  call to_f_str(data_name, f_data_name)
  nullify(f_values)
  if (c_associated(values))   call c_f_pointer(values, f_values)
  f_print_err = print_err
  call to_f_str(default_source, f_default_source)
  nullify(f_dflt_ele_ref)
  if (c_associated(dflt_ele_ref))   call c_f_pointer(dflt_ele_ref, f_dflt_ele_ref)
  nullify(f_dflt_ele_start)
  if (c_associated(dflt_ele_start))   call c_f_pointer(dflt_ele_start, f_dflt_ele_start)
  nullify(f_dflt_ele)
  if (c_associated(dflt_ele))   call c_f_pointer(dflt_ele, f_dflt_ele)
  call opt_str_in(dflt_component, f_dflt_component, f_dflt_component_call_ptr, .true.)
  call tao_evaluate_lat_or_beam_data(f_err, f_data_name, f_values%data, f_print_err, &
      f_default_source, f_dflt_ele_ref, f_dflt_ele_start, f_dflt_ele, &
      f_dflt_component_call_ptr, dflt_uni, dflt_eval_point, dflt_s_offset)

  err = f_err
end subroutine
subroutine fortran_tao_evaluate_stack_old (stack, n_size_in, use_good_user, value, err_flag, &
    print_err, expression, info_in) bind(c)

  use tao_struct, only: tao_eval_node_struct, tao_expression_info_struct
  type(array_descriptor_t), intent(in) :: stack
  type(tao_eval_node_struct), pointer :: f_stack(:)
  type(tao_eval_node_struct), pointer :: f_stack_ptr(:)
  integer(c_int) :: n_size_in  ! 0D_NOT_integer
  logical(c_bool) :: use_good_user  ! 0D_NOT_logical
  logical :: f_use_good_user
  type(c_ptr), intent(in), value :: value
  type(real_container_alloc), pointer :: f_value
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  logical(c_bool) :: print_err  ! 0D_NOT_logical
  logical :: f_print_err
  character(kind=c_char) :: expression(*)
  character(len=4096), target :: f_expression
  type(c_ptr), intent(in), value :: info_in
  type(tao_expression_info_struct_container_alloc), pointer :: f_info_in
  !! type array (1D_NOT_type)
  if (c_associated(stack%data_ptr)) then
    call c_f_pointer(stack%data_ptr, f_stack_ptr, [stack%dims(1)])
    f_stack => f_stack_ptr
  else
    f_stack => null()
  endif
  f_use_good_user = use_good_user
  nullify(f_value)
  if (c_associated(value))   call c_f_pointer(value, f_value)
  f_print_err = print_err
  call to_f_str(expression, f_expression)
  nullify(f_info_in)
  if (c_associated(info_in))   call c_f_pointer(info_in, f_info_in)
  call tao_evaluate_stack_old(f_stack, n_size_in, f_use_good_user, f_value%data, f_err_flag, &
      f_print_err, f_expression, f_info_in%data)

  err_flag = f_err_flag
end subroutine
subroutine fortran_tao_evaluate_tree (tao_tree, n_size, use_good_user, value, err_flag, &
    print_err, expression, info_in) bind(c)

  use tao_struct, only: tao_eval_node_struct, tao_expression_info_struct
  type(c_ptr), value :: tao_tree  ! 0D_NOT_type
  type(tao_eval_node_struct), pointer :: f_tao_tree
  integer(c_int) :: n_size  ! 0D_NOT_integer
  logical(c_bool) :: use_good_user  ! 0D_NOT_logical
  logical :: f_use_good_user
  type(c_ptr), intent(in), value :: value
  type(real_container_alloc), pointer :: f_value
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  logical(c_bool) :: print_err  ! 0D_NOT_logical
  logical :: f_print_err
  character(kind=c_char) :: expression(*)
  character(len=4096), target :: f_expression
  type(c_ptr), intent(in), value :: info_in
  type(tao_expression_info_struct_container_alloc), pointer :: f_info_in
  call c_f_pointer(tao_tree, f_tao_tree)
  f_use_good_user = use_good_user
  nullify(f_value)
  if (c_associated(value))   call c_f_pointer(value, f_value)
  f_print_err = print_err
  call to_f_str(expression, f_expression)
  nullify(f_info_in)
  if (c_associated(info_in))   call c_f_pointer(info_in, f_info_in)
  call tao_evaluate_tree(f_tao_tree, n_size, f_use_good_user, f_value%data, f_err_flag, &
      f_print_err, f_expression, f_info_in%data)

  err_flag = f_err_flag
end subroutine
subroutine fortran_tao_evaluate_tune (q_str, q0, delta_input, q_val) bind(c)

  character(kind=c_char) :: q_str(*)
  character(len=4096), target :: f_q_str
  real(c_double) :: q0  ! 0D_NOT_real
  logical(c_bool) :: delta_input  ! 0D_NOT_logical
  logical :: f_delta_input
  real(c_double) :: q_val  ! 0D_NOT_real
  call to_f_str(q_str, f_q_str)
  f_delta_input = delta_input
  q_val = tao_evaluate_tune(f_q_str, q0, f_delta_input)

end subroutine
subroutine fortran_tao_expression_hash_substitute (expression_in, expression_out, eval_ele) &
    bind(c)

  use bmad_struct, only: ele_struct
  character(kind=c_char) :: expression_in(*)
  character(len=4096), target :: f_expression_in
  character(kind=c_char) :: expression_out(*)
  character(len=4096), target :: f_expression_out
  type(c_ptr), value :: eval_ele  ! 0D_PTR_type
  type(ele_struct), pointer :: f_eval_ele
  call to_f_str(expression_in, f_expression_in)
  nullify(f_eval_ele)
  if (c_associated(eval_ele))   call c_f_pointer(eval_ele, f_eval_ele)
  call tao_expression_hash_substitute(f_expression_in, f_expression_out, f_eval_ele)

  call to_c_str(f_expression_out, expression_out)
end subroutine
subroutine fortran_tao_expression_tree_to_string (tree, include_root, n_node, parent, str_out) &
    bind(c)

  use tao_struct, only: tao_eval_node_struct
  type(c_ptr), value :: tree  ! 0D_NOT_type
  type(tao_eval_node_struct), pointer :: f_tree
  logical(c_bool), optional :: include_root  ! 0D_NOT_logical
  logical, target :: f_include_root
  logical, pointer :: f_include_root_ptr
  integer(c_int), optional :: n_node  ! 0D_NOT_integer
  type(c_ptr), value :: parent  ! 0D_NOT_type
  type(tao_eval_node_struct), pointer :: f_parent
  character(kind=c_char) :: str_out(*)
  character(len=4096), target :: f_str_out
  call c_f_pointer(tree, f_tree)
  call opt_logical_in(include_root, f_include_root, f_include_root_ptr)
  nullify(f_parent)
  if (c_associated(parent))   call c_f_pointer(parent, f_parent)
  f_str_out = tao_expression_tree_to_string(f_tree, f_include_root_ptr, n_node, f_parent)

  call to_c_str(f_str_out, str_out)
end subroutine
subroutine fortran_tao_find_data (err, data_name, d2_array, d1_array, d_array, re_array, &
    log_array, str_array, int_array, ix_uni, dflt_index, print_err, component) bind(c)

  use tao_struct, only: tao_d1_data_array_struct, tao_d2_data_array_struct, tao_data_array_struct, tao_integer_array_struct, tao_logical_array_struct, tao_real_pointer_struct, tao_string_array_struct
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  character(kind=c_char) :: data_name(*)
  character(len=4096), target :: f_data_name
  type(c_ptr), intent(in), value :: d2_array
  type(tao_d2_data_array_struct_container_alloc), pointer :: f_d2_array
  type(c_ptr), intent(in), value :: d1_array
  type(tao_d1_data_array_struct_container_alloc), pointer :: f_d1_array
  type(c_ptr), intent(in), value :: d_array
  type(tao_data_array_struct_container_alloc), pointer :: f_d_array
  type(c_ptr), intent(in), value :: re_array
  type(tao_real_pointer_struct_container_alloc), pointer :: f_re_array
  type(c_ptr), intent(in), value :: log_array
  type(tao_logical_array_struct_container_alloc), pointer :: f_log_array
  type(c_ptr), intent(in), value :: str_array
  type(tao_string_array_struct_container_alloc), pointer :: f_str_array
  type(c_ptr), intent(in), value :: int_array
  type(tao_integer_array_struct_container_alloc), pointer :: f_int_array
  integer(c_int), optional :: ix_uni  ! 0D_NOT_integer
  character(kind=c_char), optional :: dflt_index(*)
  character(len=4096), target :: f_dflt_index
  character(len=4096), pointer :: f_dflt_index_call_ptr
  logical(c_bool), optional :: print_err  ! 0D_NOT_logical
  logical, target :: f_print_err
  logical, pointer :: f_print_err_ptr
  character(kind=c_char), optional :: component(*)
  character(len=4096), target :: f_component
  character(len=4096), pointer :: f_component_call_ptr
  call to_f_str(data_name, f_data_name)
  nullify(f_d2_array)
  if (c_associated(d2_array))   call c_f_pointer(d2_array, f_d2_array)
  nullify(f_d1_array)
  if (c_associated(d1_array))   call c_f_pointer(d1_array, f_d1_array)
  nullify(f_d_array)
  if (c_associated(d_array))   call c_f_pointer(d_array, f_d_array)
  nullify(f_re_array)
  if (c_associated(re_array))   call c_f_pointer(re_array, f_re_array)
  nullify(f_log_array)
  if (c_associated(log_array))   call c_f_pointer(log_array, f_log_array)
  nullify(f_str_array)
  if (c_associated(str_array))   call c_f_pointer(str_array, f_str_array)
  nullify(f_int_array)
  if (c_associated(int_array))   call c_f_pointer(int_array, f_int_array)
  call opt_str_in(dflt_index, f_dflt_index, f_dflt_index_call_ptr, .true.)
  call opt_logical_in(print_err, f_print_err, f_print_err_ptr)
  call opt_str_in(component, f_component, f_component_call_ptr, .false.)
  call tao_find_data(f_err, f_data_name, f_d2_array%data, f_d1_array%data, f_d_array%data, &
      f_re_array%data, f_log_array%data, f_str_array%data, f_int_array%data, ix_uni, &
      f_dflt_index_call_ptr, f_print_err_ptr, f_component_call_ptr)

  err = f_err
  if (present(component)) call to_c_str(f_component, component)
end subroutine
subroutine fortran_tao_find_plot_region (err, where, region, print_flag) bind(c)

  use tao_struct, only: tao_plot_region_struct
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  character(kind=c_char) :: where(*)
  character(len=4096), target :: f_where
  type(c_ptr) :: region  ! 0D_PTR_type
  type(tao_plot_region_struct), pointer :: f_region
  logical(c_bool), optional :: print_flag  ! 0D_NOT_logical
  logical, target :: f_print_flag
  logical, pointer :: f_print_flag_ptr
  call to_f_str(where, f_where)
  nullify(f_region)
  if (c_associated(region))   call c_f_pointer(region, f_region)
  call opt_logical_in(print_flag, f_print_flag, f_print_flag_ptr)
  call tao_find_plot_region(f_err, f_where, f_region, f_print_flag_ptr)

  err = f_err
  ! out: f_region 0D_PTR_type
  region = c_loc(f_region)
end subroutine
subroutine fortran_tao_find_plots (err, name, where, plot, graph, curve, print_flag, &
    blank_means_all, only_visible) bind(c)

  use tao_struct, only: tao_curve_array_struct, tao_graph_array_struct, tao_plot_array_struct
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  character(kind=c_char) :: name(*)
  character(len=4096), target :: f_name
  character(kind=c_char) :: where(*)
  character(len=4096), target :: f_where
  type(c_ptr), intent(in), value :: plot
  type(tao_plot_array_struct_container_alloc), pointer :: f_plot
  type(c_ptr), intent(in), value :: graph
  type(tao_graph_array_struct_container_alloc), pointer :: f_graph
  type(c_ptr), intent(in), value :: curve
  type(tao_curve_array_struct_container_alloc), pointer :: f_curve
  logical(c_bool), optional :: print_flag  ! 0D_NOT_logical
  logical, target :: f_print_flag
  logical, pointer :: f_print_flag_ptr
  logical(c_bool), optional :: blank_means_all  ! 0D_NOT_logical
  logical, target :: f_blank_means_all
  logical, pointer :: f_blank_means_all_ptr
  logical(c_bool), optional :: only_visible  ! 0D_NOT_logical
  logical, target :: f_only_visible
  logical, pointer :: f_only_visible_ptr
  call to_f_str(name, f_name)
  call to_f_str(where, f_where)
  nullify(f_plot)
  if (c_associated(plot))   call c_f_pointer(plot, f_plot)
  nullify(f_graph)
  if (c_associated(graph))   call c_f_pointer(graph, f_graph)
  nullify(f_curve)
  if (c_associated(curve))   call c_f_pointer(curve, f_curve)
  call opt_logical_in(print_flag, f_print_flag, f_print_flag_ptr)
  call opt_logical_in(blank_means_all, f_blank_means_all, f_blank_means_all_ptr)
  call opt_logical_in(only_visible, f_only_visible, f_only_visible_ptr)
  call tao_find_plots(f_err, f_name, f_where, f_plot%data, f_graph%data, f_curve%data, &
      f_print_flag_ptr, f_blank_means_all_ptr, f_only_visible_ptr)

  err = f_err
end subroutine
subroutine fortran_tao_find_var (err, var_name, v1_array, v_array, re_array, log_array, &
    str_array, print_err, component, dflt_var_index) bind(c)

  use tao_struct, only: tao_logical_array_struct, tao_real_pointer_struct, tao_string_array_struct, tao_v1_var_array_struct, tao_var_array_struct
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  character(kind=c_char) :: var_name(*)
  character(len=4096), target :: f_var_name
  type(c_ptr), intent(in), value :: v1_array
  type(tao_v1_var_array_struct_container_alloc), pointer :: f_v1_array
  type(c_ptr), intent(in), value :: v_array
  type(tao_var_array_struct_container_alloc), pointer :: f_v_array
  type(c_ptr), intent(in), value :: re_array
  type(tao_real_pointer_struct_container_alloc), pointer :: f_re_array
  type(c_ptr), intent(in), value :: log_array
  type(tao_logical_array_struct_container_alloc), pointer :: f_log_array
  type(c_ptr), intent(in), value :: str_array
  type(tao_string_array_struct_container_alloc), pointer :: f_str_array
  logical(c_bool), optional :: print_err  ! 0D_NOT_logical
  logical, target :: f_print_err
  logical, pointer :: f_print_err_ptr
  character(kind=c_char), optional :: component(*)
  character(len=4096), target :: f_component
  character(len=4096), pointer :: f_component_call_ptr
  character(kind=c_char), optional :: dflt_var_index(*)
  character(len=4096), target :: f_dflt_var_index
  character(len=4096), pointer :: f_dflt_var_index_call_ptr
  call to_f_str(var_name, f_var_name)
  nullify(f_v1_array)
  if (c_associated(v1_array))   call c_f_pointer(v1_array, f_v1_array)
  nullify(f_v_array)
  if (c_associated(v_array))   call c_f_pointer(v_array, f_v_array)
  nullify(f_re_array)
  if (c_associated(re_array))   call c_f_pointer(re_array, f_re_array)
  nullify(f_log_array)
  if (c_associated(log_array))   call c_f_pointer(log_array, f_log_array)
  nullify(f_str_array)
  if (c_associated(str_array))   call c_f_pointer(str_array, f_str_array)
  call opt_logical_in(print_err, f_print_err, f_print_err_ptr)
  call opt_str_in(component, f_component, f_component_call_ptr, .false.)
  call opt_str_in(dflt_var_index, f_dflt_var_index, f_dflt_var_index_call_ptr, .true.)
  call tao_find_var(f_err, f_var_name, f_v1_array%data, f_v_array%data, f_re_array%data, &
      f_log_array%data, f_str_array%data, f_print_err_ptr, f_component_call_ptr, &
      f_dflt_var_index_call_ptr)

  err = f_err
  if (present(component)) call to_c_str(f_component, component)
end subroutine
subroutine fortran_tao_fixer (switch_, word1, word2) bind(c)

  character(kind=c_char) :: switch_(*)
  character(len=4096), target :: f_switch
  character(kind=c_char) :: word1(*)
  character(len=4096), target :: f_word1
  character(kind=c_char) :: word2(*)
  character(len=4096), target :: f_word2
  call to_f_str(switch_, f_switch)
  call to_f_str(word1, f_word1)
  call to_f_str(word2, f_word2)
  call tao_fixer(f_switch, f_word1, f_word2)

end subroutine
subroutine fortran_tao_floor_to_screen (graph, r_floor, x_screen, y_screen) bind(c)

  use tao_struct, only: tao_graph_struct
  type(c_ptr), value :: graph  ! 0D_NOT_type
  type(tao_graph_struct), pointer :: f_graph
  type(array_descriptor_t), intent(in) :: r_floor
  real(rp) :: f_r_floor(3)
  real(c_double), pointer :: f_r_floor_ptr(:)
  real(c_double) :: x_screen  ! 0D_NOT_real
  real(c_double) :: y_screen  ! 0D_NOT_real
  call c_f_pointer(graph, f_graph)
  !! general array (1D_NOT_real) inout
  if (c_associated(r_floor%data_ptr)) then
    call c_f_pointer(r_floor%data_ptr, f_r_floor_ptr, [r_floor%dims(1)])
    f_r_floor = f_r_floor_ptr(:)
  else
    f_r_floor_ptr => null()
  endif
  call tao_floor_to_screen(f_graph, f_r_floor, x_screen, y_screen)

end subroutine
subroutine fortran_tao_floor_to_screen_coords (graph, floor, screen) bind(c)

  use tao_struct, only: tao_graph_struct
  use bmad_struct, only: floor_position_struct
  type(c_ptr), value :: graph  ! 0D_NOT_type
  type(tao_graph_struct), pointer :: f_graph
  type(c_ptr), value :: floor  ! 0D_NOT_type
  type(floor_position_struct), pointer :: f_floor
  type(c_ptr), value :: screen  ! 0D_NOT_type
  type(floor_position_struct), pointer :: f_screen
  call c_f_pointer(graph, f_graph)
  call c_f_pointer(floor, f_floor)
  call c_f_pointer(screen, f_screen)
  call tao_floor_to_screen_coords(f_graph, f_floor, f_screen)

end subroutine
subroutine fortran_tao_geodesic_lm_optimizer (abort) bind(c)

  logical(c_bool) :: abort  ! 0D_NOT_logical
  logical :: f_abort
  call tao_geodesic_lm_optimizer(f_abort)

  abort = f_abort
end subroutine
subroutine fortran_tao_get_data (data_value, data_weight, data_meas_value, data_ix_dModel) &
    bind(c)

  type(c_ptr), intent(in), value :: data_value
  type(real_container_alloc), pointer :: f_data_value
  type(c_ptr), intent(in), value :: data_weight
  type(real_container_alloc), pointer :: f_data_weight
  type(c_ptr), intent(in), value :: data_meas_value
  type(real_container_alloc), pointer :: f_data_meas_value
  type(c_ptr), intent(in), value :: data_ix_dModel
  type(integer_container_alloc), pointer :: f_data_ix_dModel
  nullify(f_data_value)
  if (c_associated(data_value))   call c_f_pointer(data_value, f_data_value)
  nullify(f_data_weight)
  if (c_associated(data_weight))   call c_f_pointer(data_weight, f_data_weight)
  nullify(f_data_meas_value)
  if (c_associated(data_meas_value))   call c_f_pointer(data_meas_value, f_data_meas_value)
  nullify(f_data_ix_dModel)
  if (c_associated(data_ix_dModel))   call c_f_pointer(data_ix_dModel, f_data_ix_dModel)
  call tao_get_data(f_data_value%data, f_data_weight%data, f_data_meas_value%data, &
      f_data_ix_dModel%data)

end subroutine
subroutine fortran_tao_get_opt_vars (var_value, var_step, var_delta, var_weight, var_ix, &
    ignore_if_weight_is_zero, ignore_if_not_limited) bind(c)

  type(c_ptr), intent(in), value :: var_value
  type(real_container_alloc), pointer :: f_var_value
  type(c_ptr), intent(in), value :: var_step
  type(real_container_alloc), pointer :: f_var_step
  type(c_ptr), intent(in), value :: var_delta
  type(real_container_alloc), pointer :: f_var_delta
  type(c_ptr), intent(in), value :: var_weight
  type(real_container_alloc), pointer :: f_var_weight
  type(c_ptr), intent(in), value :: var_ix
  type(integer_container_alloc), pointer :: f_var_ix
  logical(c_bool) :: ignore_if_weight_is_zero  ! 0D_NOT_logical
  logical :: f_ignore_if_weight_is_zero
  logical(c_bool) :: ignore_if_not_limited  ! 0D_NOT_logical
  logical :: f_ignore_if_not_limited
  nullify(f_var_value)
  if (c_associated(var_value))   call c_f_pointer(var_value, f_var_value)
  nullify(f_var_step)
  if (c_associated(var_step))   call c_f_pointer(var_step, f_var_step)
  nullify(f_var_delta)
  if (c_associated(var_delta))   call c_f_pointer(var_delta, f_var_delta)
  nullify(f_var_weight)
  if (c_associated(var_weight))   call c_f_pointer(var_weight, f_var_weight)
  nullify(f_var_ix)
  if (c_associated(var_ix))   call c_f_pointer(var_ix, f_var_ix)
  call tao_get_opt_vars(f_var_value%data, f_var_step%data, f_var_delta%data, f_var_weight%data, &
      f_var_ix%data, f_ignore_if_weight_is_zero, f_ignore_if_not_limited)

  ignore_if_weight_is_zero = f_ignore_if_weight_is_zero
  ignore_if_not_limited = f_ignore_if_not_limited
end subroutine
subroutine fortran_tao_get_user_input (cmd_out, prompt_str, wait_flag, cmd_in) bind(c)

  character(kind=c_char) :: cmd_out(*)
  character(len=4096), target :: f_cmd_out
  character(kind=c_char), optional :: prompt_str(*)
  character(len=4096), target :: f_prompt_str
  character(len=4096), pointer :: f_prompt_str_call_ptr
  logical(c_bool), optional :: wait_flag  ! 0D_NOT_logical
  logical, target :: f_wait_flag
  logical, pointer :: f_wait_flag_ptr
  character(kind=c_char), optional :: cmd_in(*)
  character(len=4096), target :: f_cmd_in
  character(len=4096), pointer :: f_cmd_in_call_ptr
  call opt_str_in(prompt_str, f_prompt_str, f_prompt_str_call_ptr, .true.)
  call opt_logical_in(wait_flag, f_wait_flag, f_wait_flag_ptr)
  call opt_str_in(cmd_in, f_cmd_in, f_cmd_in_call_ptr, .true.)
  call tao_get_user_input(f_cmd_out, f_prompt_str_call_ptr, f_wait_flag_ptr, f_cmd_in_call_ptr)

  call to_c_str(f_cmd_out, cmd_out)
end subroutine
subroutine fortran_tao_graph_controller_setup (graph) bind(c)

  use tao_struct, only: tao_graph_struct
  type(c_ptr), value :: graph  ! 0D_NOT_type
  type(tao_graph_struct), pointer :: f_graph
  call c_f_pointer(graph, f_graph)
  call tao_graph_controller_setup(f_graph)

end subroutine
subroutine fortran_tao_graph_data_setup (plot, graph) bind(c)

  use tao_struct, only: tao_graph_struct, tao_plot_struct
  type(c_ptr), value :: plot  ! 0D_NOT_type
  type(tao_plot_struct), pointer :: f_plot
  type(c_ptr), value :: graph  ! 0D_NOT_type
  type(tao_graph_struct), pointer :: f_graph
  call c_f_pointer(plot, f_plot)
  call c_f_pointer(graph, f_graph)
  call tao_graph_data_setup(f_plot, f_graph)

end subroutine
subroutine fortran_tao_graph_data_slice_setup (plot, graph) bind(c)

  use tao_struct, only: tao_graph_struct, tao_plot_struct
  type(c_ptr), value :: plot  ! 0D_NOT_type
  type(tao_plot_struct), pointer :: f_plot
  type(c_ptr), value :: graph  ! 0D_NOT_type
  type(tao_graph_struct), pointer :: f_graph
  call c_f_pointer(plot, f_plot)
  call c_f_pointer(graph, f_graph)
  call tao_graph_data_slice_setup(f_plot, f_graph)

end subroutine
subroutine fortran_tao_graph_dynamic_aperture_setup (plot, graph) bind(c)

  use tao_struct, only: tao_graph_struct, tao_plot_struct
  type(c_ptr), value :: plot  ! 0D_NOT_type
  type(tao_plot_struct), pointer :: f_plot
  type(c_ptr), value :: graph  ! 0D_NOT_type
  type(tao_graph_struct), pointer :: f_graph
  call c_f_pointer(plot, f_plot)
  call c_f_pointer(graph, f_graph)
  call tao_graph_dynamic_aperture_setup(f_plot, f_graph)

end subroutine
subroutine fortran_tao_graph_histogram_setup (plot, graph) bind(c)

  use tao_struct, only: tao_graph_struct, tao_plot_struct
  type(c_ptr), value :: plot  ! 0D_NOT_type
  type(tao_plot_struct), pointer :: f_plot
  type(c_ptr), value :: graph  ! 0D_NOT_type
  type(tao_graph_struct), pointer :: f_graph
  call c_f_pointer(plot, f_plot)
  call c_f_pointer(graph, f_graph)
  call tao_graph_histogram_setup(f_plot, f_graph)

end subroutine
subroutine fortran_tao_graph_name (graph, use_region, graph_name) bind(c)

  use tao_struct, only: tao_graph_struct
  type(c_ptr), value :: graph  ! 0D_NOT_type
  type(tao_graph_struct), pointer :: f_graph
  logical(c_bool), optional :: use_region  ! 0D_NOT_logical
  logical, target :: f_use_region
  logical, pointer :: f_use_region_ptr
  character(kind=c_char) :: graph_name(*)
  character(len=4096), target :: f_graph_name
  call c_f_pointer(graph, f_graph)
  call opt_logical_in(use_region, f_use_region, f_use_region_ptr)
  f_graph_name = tao_graph_name(f_graph, f_use_region_ptr)

  call to_c_str(f_graph_name, graph_name)
end subroutine
subroutine fortran_tao_graph_phase_space_setup (plot, graph) bind(c)

  use tao_struct, only: tao_graph_struct, tao_plot_struct
  type(c_ptr), value :: plot  ! 0D_NOT_type
  type(tao_plot_struct), pointer :: f_plot
  type(c_ptr), value :: graph  ! 0D_NOT_type
  type(tao_graph_struct), pointer :: f_graph
  call c_f_pointer(plot, f_plot)
  call c_f_pointer(graph, f_graph)
  call tao_graph_phase_space_setup(f_plot, f_graph)

end subroutine
subroutine fortran_tao_graph_s_min_max_calc (graph, branch, s_min, s_max) bind(c)

  use tao_struct, only: tao_graph_struct
  use bmad_struct, only: branch_struct
  type(c_ptr), value :: graph  ! 0D_NOT_type
  type(tao_graph_struct), pointer :: f_graph
  type(c_ptr), value :: branch  ! 0D_NOT_type
  type(branch_struct), pointer :: f_branch
  real(c_double) :: s_min  ! 0D_NOT_real
  real(c_double) :: s_max  ! 0D_NOT_real
  call c_f_pointer(graph, f_graph)
  call c_f_pointer(branch, f_branch)
  call tao_graph_s_min_max_calc(f_graph, f_branch, s_min, s_max)

end subroutine
subroutine fortran_tao_graph_setup (plot, graph) bind(c)

  use tao_struct, only: tao_graph_struct, tao_plot_struct
  type(c_ptr), value :: plot  ! 0D_NOT_type
  type(tao_plot_struct), pointer :: f_plot
  type(c_ptr), value :: graph  ! 0D_NOT_type
  type(tao_graph_struct), pointer :: f_graph
  call c_f_pointer(plot, f_plot)
  call c_f_pointer(graph, f_graph)
  call tao_graph_setup(f_plot, f_graph)

end subroutine
subroutine fortran_tao_help (what1, what2, lines, n_lines) bind(c)

  character(kind=c_char) :: what1(*)
  character(len=4096), target :: f_what1
  character(kind=c_char) :: what2(*)
  character(len=4096), target :: f_what2
  type(c_ptr), intent(in), value :: lines
  type(character_container_alloc), pointer :: f_lines
  character(200), allocatable :: f_lines_local(:)
  integer(c_int) :: n_lines  ! 0D_NOT_integer
  call to_f_str(what1, f_what1)
  call to_f_str(what2, f_what2)
  nullify(f_lines)
  if (c_associated(lines))   call c_f_pointer(lines, f_lines)
  call tao_help(f_what1, f_what2, f_lines_local, n_lines)

  !! copy allocatable character result into container
  if (associated(f_lines)) then
    if (allocated(f_lines_local)) then
      if (allocated(f_lines%data)) deallocate(f_lines%data)
      allocate(f_lines%data, source=f_lines_local)
    endif
  endif
end subroutine
subroutine fortran_tao_init (err_flag) bind(c)

  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call tao_init(f_err_flag)

  err_flag = f_err_flag
end subroutine
subroutine fortran_tao_init_beam_in_universe (u, beam_init, track_start, track_end, &
    comb_ds_save) bind(c)

  use tao_struct, only: tao_universe_struct
  use bmad_struct, only: beam_init_struct
  type(c_ptr), value :: u  ! 0D_NOT_type
  type(tao_universe_struct), pointer :: f_u
  type(c_ptr), value :: beam_init  ! 0D_NOT_type
  type(beam_init_struct), pointer :: f_beam_init
  character(kind=c_char) :: track_start(*)
  character(len=4096), target :: f_track_start
  character(kind=c_char) :: track_end(*)
  character(len=4096), target :: f_track_end
  real(c_double) :: comb_ds_save  ! 0D_NOT_real
  call c_f_pointer(u, f_u)
  call c_f_pointer(beam_init, f_beam_init)
  call to_f_str(track_start, f_track_start)
  call to_f_str(track_end, f_track_end)
  call tao_init_beam_in_universe(f_u, f_beam_init, f_track_start, f_track_end, comb_ds_save)

end subroutine
subroutine fortran_tao_init_beams (init_file) bind(c)

  character(kind=c_char) :: init_file(*)
  character(len=4096), target :: f_init_file
  call to_f_str(init_file, f_init_file)
  call tao_init_beams(f_init_file)

end subroutine
subroutine fortran_tao_init_data (data_file) bind(c)

  character(kind=c_char) :: data_file(*)
  character(len=4096), target :: f_data_file
  call to_f_str(data_file, f_data_file)
  call tao_init_data(f_data_file)

end subroutine
subroutine fortran_tao_init_data_end_stuff () bind(c)

  call tao_init_data_end_stuff()

end subroutine
subroutine fortran_tao_init_data_in_universe (u, n_d2_add, keep_existing_data) bind(c)

  use tao_struct, only: tao_universe_struct
  type(c_ptr), value :: u  ! 0D_NOT_type
  type(tao_universe_struct), pointer :: f_u
  integer(c_int) :: n_d2_add  ! 0D_NOT_integer
  logical(c_bool), optional :: keep_existing_data  ! 0D_NOT_logical
  logical, target :: f_keep_existing_data
  logical, pointer :: f_keep_existing_data_ptr
  call c_f_pointer(u, f_u)
  call opt_logical_in(keep_existing_data, f_keep_existing_data, f_keep_existing_data_ptr)
  call tao_init_data_in_universe(f_u, n_d2_add, f_keep_existing_data_ptr)

end subroutine
subroutine fortran_tao_init_dynamic_aperture (init_file) bind(c)

  character(kind=c_char) :: init_file(*)
  character(len=4096), target :: f_init_file
  call to_f_str(init_file, f_init_file)
  call tao_init_dynamic_aperture(f_init_file)

end subroutine
subroutine fortran_tao_init_find_elements (u, search_string, eles, attribute, found_one) &
    bind(c)

  use tao_struct, only: tao_universe_struct
  use bmad_struct, only: ele_pointer_struct
  type(c_ptr), value :: u  ! 0D_NOT_type
  type(tao_universe_struct), pointer :: f_u
  character(kind=c_char) :: search_string(*)
  character(len=4096), target :: f_search_string
  type(c_ptr), intent(in), value :: eles
  type(ele_pointer_struct_container_alloc), pointer :: f_eles
  character(kind=c_char), optional :: attribute(*)
  character(len=4096), target :: f_attribute
  character(len=4096), pointer :: f_attribute_call_ptr
  logical(c_bool) :: found_one  ! 0D_NOT_logical
  logical :: f_found_one
  call c_f_pointer(u, f_u)
  call to_f_str(search_string, f_search_string)
  nullify(f_eles)
  if (c_associated(eles))   call c_f_pointer(eles, f_eles)
  call opt_str_in(attribute, f_attribute, f_attribute_call_ptr, .true.)
  call tao_init_find_elements(f_u, f_search_string, f_eles%data, f_attribute_call_ptr, &
      f_found_one)

  found_one = f_found_one
end subroutine
subroutine fortran_tao_init_global (init_file) bind(c)

  character(kind=c_char) :: init_file(*)
  character(len=4096), target :: f_init_file
  call to_f_str(init_file, f_init_file)
  call tao_init_global(f_init_file)

end subroutine
subroutine fortran_tao_init_lattice (lat_file, err_flag) bind(c)

  character(kind=c_char) :: lat_file(*)
  character(len=4096), target :: f_lat_file
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call to_f_str(lat_file, f_lat_file)
  f_err_flag = err_flag
  call tao_init_lattice(f_lat_file, f_err_flag)

end subroutine
subroutine fortran_tao_init_plotting (plot_file) bind(c)

  character(kind=c_char) :: plot_file(*)
  character(len=4096), target :: f_plot_file
  call to_f_str(plot_file, f_plot_file)
  call tao_init_plotting(f_plot_file)

end subroutine
subroutine fortran_tao_init_variables (var_file) bind(c)

  character(kind=c_char) :: var_file(*)
  character(len=4096), target :: f_var_file
  call to_f_str(var_file, f_var_file)
  call tao_init_variables(f_var_file)

end subroutine
subroutine fortran_tao_inject_beam (u, model, ix_branch, beam, init_ok) bind(c)

  use tao_struct, only: tao_lattice_struct, tao_universe_struct
  use bmad_struct, only: beam_struct
  type(c_ptr), value :: u  ! 0D_NOT_type
  type(tao_universe_struct), pointer :: f_u
  type(c_ptr), value :: model  ! 0D_NOT_type
  type(tao_lattice_struct), pointer :: f_model
  integer(c_int) :: ix_branch  ! 0D_NOT_integer
  type(c_ptr), value :: beam  ! 0D_NOT_type
  type(beam_struct), pointer :: f_beam
  logical(c_bool) :: init_ok  ! 0D_NOT_logical
  logical :: f_init_ok
  call c_f_pointer(u, f_u)
  call c_f_pointer(model, f_model)
  call c_f_pointer(beam, f_beam)
  call tao_inject_beam(f_u, f_model, ix_branch, f_beam, f_init_ok)

  init_ok = f_init_ok
end subroutine
subroutine fortran_tao_inject_particle (u, model, ix_branch) bind(c)

  use tao_struct, only: tao_lattice_struct, tao_universe_struct
  type(c_ptr), value :: u  ! 0D_NOT_type
  type(tao_universe_struct), pointer :: f_u
  type(c_ptr), value :: model  ! 0D_NOT_type
  type(tao_lattice_struct), pointer :: f_model
  integer(c_int) :: ix_branch  ! 0D_NOT_integer
  call c_f_pointer(u, f_u)
  call c_f_pointer(model, f_model)
  call tao_inject_particle(f_u, f_model, ix_branch)

end subroutine
subroutine fortran_tao_is_valid_name (name, why_invalid, is_valid) bind(c)

  character(kind=c_char) :: name(*)
  character(len=4096), target :: f_name
  character(kind=c_char) :: why_invalid(*)
  character(len=4096), target :: f_why_invalid
  logical(c_bool) :: is_valid  ! 0D_NOT_logical
  call to_f_str(name, f_name)
  is_valid = tao_is_valid_name(f_name, f_why_invalid)

  call to_c_str(f_why_invalid, why_invalid)
end subroutine
subroutine fortran_tao_json_cmd (input_str) bind(c)

  character(kind=c_char) :: input_str(*)
  character(len=4096), target :: f_input_str
  call to_f_str(input_str, f_input_str)
  call tao_json_cmd(f_input_str)

end subroutine
subroutine fortran_tao_key_info_to_str (ix_key, ix_min_key, ix_max_key, key_str, header_str) &
    bind(c)

  integer(c_int) :: ix_key  ! 0D_NOT_integer
  integer(c_int) :: ix_min_key  ! 0D_NOT_integer
  integer(c_int) :: ix_max_key  ! 0D_NOT_integer
  character(kind=c_char) :: key_str(*)
  character(len=4096), target :: f_key_str
  character(kind=c_char) :: header_str(*)
  character(len=4096), target :: f_header_str
  call to_f_str(key_str, f_key_str)
  call to_f_str(header_str, f_header_str)
  call tao_key_info_to_str(ix_key, ix_min_key, ix_max_key, f_key_str, f_header_str)

end subroutine
subroutine fortran_tao_lat_bookkeeper (u, tao_lat, err_flag) bind(c)

  use tao_struct, only: tao_lattice_struct, tao_universe_struct
  type(c_ptr), value :: u  ! 0D_NOT_type
  type(tao_universe_struct), pointer :: f_u
  type(c_ptr), value :: tao_lat  ! 0D_NOT_type
  type(tao_lattice_struct), pointer :: f_tao_lat
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call c_f_pointer(u, f_u)
  call c_f_pointer(tao_lat, f_tao_lat)
  call tao_lat_bookkeeper(f_u, f_tao_lat, f_err_flag)

  err_flag = f_err_flag
end subroutine
subroutine fortran_tao_lat_emit_calc (plane, emit_type, ele, modes, emit) bind(c)

  use bmad_struct, only: ele_struct, normal_modes_struct
  integer(c_int) :: plane  ! 0D_NOT_integer
  integer(c_int) :: emit_type  ! 0D_NOT_integer
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: modes  ! 0D_NOT_type
  type(normal_modes_struct), pointer :: f_modes
  real(c_double) :: emit  ! 0D_NOT_real
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(modes, f_modes)
  emit = tao_lat_emit_calc(plane, emit_type, f_ele, f_modes)

end subroutine
subroutine fortran_tao_lat_sigma_calc_needed (data_type, data_source, do_lat_sigma) bind(c)

  character(kind=c_char) :: data_type(*)
  character(len=4096), target :: f_data_type
  character(kind=c_char) :: data_source(*)
  character(len=4096), target :: f_data_source
  logical(c_bool) :: do_lat_sigma  ! 0D_NOT_logical
  call to_f_str(data_type, f_data_type)
  call to_f_str(data_source, f_data_source)
  do_lat_sigma = tao_lat_sigma_calc_needed(f_data_type, f_data_source)

end subroutine
subroutine fortran_tao_lat_sigma_track (tao_lat, calc_ok, ix_branch, print_err, force_calc) &
    bind(c)

  use tao_struct, only: tao_lattice_struct
  type(c_ptr), value :: tao_lat  ! 0D_NOT_type
  type(tao_lattice_struct), pointer :: f_tao_lat
  logical(c_bool) :: calc_ok  ! 0D_NOT_logical
  logical :: f_calc_ok
  integer(c_int) :: ix_branch  ! 0D_NOT_integer
  logical(c_bool), optional :: print_err  ! 0D_NOT_logical
  logical, target :: f_print_err
  logical, pointer :: f_print_err_ptr
  logical(c_bool), optional :: force_calc  ! 0D_NOT_logical
  logical, target :: f_force_calc
  logical, pointer :: f_force_calc_ptr
  call c_f_pointer(tao_lat, f_tao_lat)
  call opt_logical_in(print_err, f_print_err, f_print_err_ptr)
  call opt_logical_in(force_calc, f_force_calc, f_force_calc_ptr)
  call tao_lat_sigma_track(f_tao_lat, f_calc_ok, ix_branch, f_print_err_ptr, f_force_calc_ptr)

  calc_ok = f_calc_ok
end subroutine
subroutine fortran_tao_lattice_branches_equal_tao_lattice_branches (tlb1, tlb2) bind(c)

  use tao_struct, only: tao_lattice_branch_struct
  type(array_descriptor_t), intent(in) :: tlb1
  type(tao_lattice_branch_struct), pointer :: f_tlb1(:)
  type(tao_lattice_branch_struct), pointer :: f_tlb1_ptr(:)
  type(array_descriptor_t), intent(in) :: tlb2
  type(tao_lattice_branch_struct), pointer :: f_tlb2(:)
  type(tao_lattice_branch_struct), pointer :: f_tlb2_ptr(:)
  !! type array (1D_NOT_type)
  if (c_associated(tlb1%data_ptr)) then
    call c_f_pointer(tlb1%data_ptr, f_tlb1_ptr, [tlb1%dims(1)])
    f_tlb1 => f_tlb1_ptr
  else
    f_tlb1 => null()
  endif
  !! type array (1D_NOT_type)
  if (c_associated(tlb2%data_ptr)) then
    call c_f_pointer(tlb2%data_ptr, f_tlb2_ptr, [tlb2%dims(1)])
    f_tlb2 => f_tlb2_ptr
  else
    f_tlb2 => null()
  endif
  call tao_lattice_branches_equal_tao_lattice_branches(f_tlb1, f_tlb2)

end subroutine
subroutine fortran_tao_lattice_calc (calc_ok, print_err) bind(c)

  logical(c_bool) :: calc_ok  ! 0D_NOT_logical
  logical :: f_calc_ok
  logical(c_bool) :: print_err  ! 0D_NOT_logical
  logical :: f_print_err
  call tao_lattice_calc(f_calc_ok, f_print_err)

  calc_ok = f_calc_ok
  print_err = f_print_err
end subroutine
subroutine fortran_tao_lattice_equal_tao_lattice (lat1, lat2) bind(c)

  use tao_struct, only: tao_lattice_struct
  type(c_ptr), value :: lat1  ! 0D_NOT_type
  type(tao_lattice_struct), pointer :: f_lat1
  type(c_ptr), value :: lat2  ! 0D_NOT_type
  type(tao_lattice_struct), pointer :: f_lat2
  call c_f_pointer(lat1, f_lat1)
  call c_f_pointer(lat2, f_lat2)
  call tao_lattice_equal_tao_lattice(f_lat1, f_lat2)

end subroutine
subroutine fortran_tao_limit_calc (limited) bind(c)

  logical(c_bool) :: limited  ! 0D_NOT_logical
  logical :: f_limited
  call tao_limit_calc(f_limited)

  limited = f_limited
end subroutine
subroutine fortran_tao_lm_optimizer (abort) bind(c)

  logical(c_bool) :: abort  ! 0D_NOT_logical
  logical :: f_abort
  call tao_lm_optimizer(f_abort)

  abort = f_abort
end subroutine
subroutine fortran_tao_lmdif_optimizer (abort) bind(c)

  logical(c_bool) :: abort  ! 0D_NOT_logical
  logical :: f_abort
  call tao_lmdif_optimizer(f_abort)

  abort = f_abort
end subroutine
subroutine fortran_tao_load_this_datum (vec, ele_ref, ele_start, ele, datum_value, valid_value, &
    datum, branch, why_invalid, good) bind(c)

  use bmad_struct, only: branch_struct, ele_struct
  use tao_struct, only: tao_data_struct
  type(array_descriptor_t), intent(in) :: vec
  real(rp), pointer :: f_vec(:)
  real(c_double), pointer :: f_vec_ptr(:)
  type(c_ptr), value :: ele_ref  ! 0D_PTR_type
  type(ele_struct), pointer :: f_ele_ref
  type(c_ptr), value :: ele_start  ! 0D_PTR_type
  type(ele_struct), pointer :: f_ele_start
  type(c_ptr), value :: ele  ! 0D_PTR_type
  type(ele_struct), pointer :: f_ele
  real(c_double) :: datum_value  ! 0D_NOT_real
  logical(c_bool) :: valid_value  ! 0D_NOT_logical
  logical :: f_valid_value
  type(c_ptr), value :: datum  ! 0D_NOT_type
  type(tao_data_struct), pointer :: f_datum
  type(c_ptr), value :: branch  ! 0D_NOT_type
  type(branch_struct), pointer :: f_branch
  character(kind=c_char), optional :: why_invalid(*)
  character(len=4096), target :: f_why_invalid
  character(len=4096), pointer :: f_why_invalid_call_ptr
  type(c_ptr), intent(in), value :: good
  type(logical_container_alloc), pointer :: f_good
  !! general array (1D_NOT_real) inout
  if (c_associated(vec%data_ptr)) then
    call c_f_pointer(vec%data_ptr, f_vec_ptr, [vec%dims(1)])
    f_vec(0:) => f_vec_ptr
  else
    f_vec => null()
  endif
  ! inout: f_ele_ref 0D_PTR_type
  if (.not. c_associated(ele_ref)) return
  call c_f_pointer(ele_ref, f_ele_ref)
  ! inout: f_ele_start 0D_PTR_type
  if (.not. c_associated(ele_start)) return
  call c_f_pointer(ele_start, f_ele_start)
  ! inout: f_ele 0D_PTR_type
  if (.not. c_associated(ele)) return
  call c_f_pointer(ele, f_ele)
  f_valid_value = valid_value
  call c_f_pointer(datum, f_datum)
  call c_f_pointer(branch, f_branch)
  call opt_str_in(why_invalid, f_why_invalid, f_why_invalid_call_ptr, .true.)
  nullify(f_good)
  if (c_associated(good))   call c_f_pointer(good, f_good)
  call tao_load_this_datum(f_vec(0:), f_ele_ref, f_ele_start, f_ele, datum_value, &
      f_valid_value, f_datum, f_branch, f_why_invalid_call_ptr, f_good%data)

end subroutine
subroutine fortran_tao_locate_all_elements (ele_list, eles, err, ignore_blank) bind(c)

  use bmad_struct, only: ele_pointer_struct
  character(kind=c_char) :: ele_list(*)
  character(len=4096), target :: f_ele_list
  type(c_ptr), intent(in), value :: eles
  type(ele_pointer_struct_container_alloc), pointer :: f_eles
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  logical(c_bool), optional :: ignore_blank  ! 0D_NOT_logical
  logical, target :: f_ignore_blank
  logical, pointer :: f_ignore_blank_ptr
  call to_f_str(ele_list, f_ele_list)
  nullify(f_eles)
  if (c_associated(eles))   call c_f_pointer(eles, f_eles)
  call opt_logical_in(ignore_blank, f_ignore_blank, f_ignore_blank_ptr)
  call tao_locate_all_elements(f_ele_list, f_eles%data, f_err, f_ignore_blank_ptr)

  err = f_err
end subroutine
subroutine fortran_tao_locate_elements (ele_list, ix_universe, eles, err, lat_type, &
    ignore_blank, err_stat_level, above_ubound_is_err, ix_branch, multiple_eles_is_err) bind(c)

  use bmad_struct, only: ele_pointer_struct
  character(kind=c_char) :: ele_list(*)
  character(len=4096), target :: f_ele_list
  integer(c_int) :: ix_universe  ! 0D_NOT_integer
  type(c_ptr), intent(in), value :: eles
  type(ele_pointer_struct_container_alloc), pointer :: f_eles
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  integer(c_int), optional :: lat_type  ! 0D_NOT_integer
  logical(c_bool), optional :: ignore_blank  ! 0D_NOT_logical
  logical, target :: f_ignore_blank
  logical, pointer :: f_ignore_blank_ptr
  integer(c_int), optional :: err_stat_level  ! 0D_NOT_integer
  logical(c_bool), optional :: above_ubound_is_err  ! 0D_NOT_logical
  logical, target :: f_above_ubound_is_err
  logical, pointer :: f_above_ubound_is_err_ptr
  integer(c_int), optional :: ix_branch  ! 0D_NOT_integer
  logical(c_bool), optional :: multiple_eles_is_err  ! 0D_NOT_logical
  logical, target :: f_multiple_eles_is_err
  logical, pointer :: f_multiple_eles_is_err_ptr
  call to_f_str(ele_list, f_ele_list)
  nullify(f_eles)
  if (c_associated(eles))   call c_f_pointer(eles, f_eles)
  call opt_logical_in(ignore_blank, f_ignore_blank, f_ignore_blank_ptr)
  call opt_logical_in(above_ubound_is_err, f_above_ubound_is_err, f_above_ubound_is_err_ptr)
  call opt_logical_in(multiple_eles_is_err, f_multiple_eles_is_err, f_multiple_eles_is_err_ptr)
  call tao_locate_elements(f_ele_list, ix_universe, f_eles%data, f_err, lat_type, &
      f_ignore_blank_ptr, err_stat_level, f_above_ubound_is_err_ptr, ix_branch, &
      f_multiple_eles_is_err_ptr)

  err = f_err
end subroutine
subroutine fortran_tao_mark_lattice_ele (lat) bind(c)

  use bmad_struct, only: lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  call c_f_pointer(lat, f_lat)
  call tao_mark_lattice_ele(f_lat)

end subroutine
subroutine fortran_tao_merit (calc_ok, this_merit) bind(c)

  logical(c_bool) :: calc_ok  ! 0D_NOT_logical
  logical :: f_calc_ok
  real(c_double) :: this_merit  ! 0D_NOT_real
  this_merit = tao_merit(f_calc_ok)

  calc_ok = f_calc_ok
end subroutine
subroutine fortran_tao_next_switch (line, switch_list, return_next_word, switch_, err, &
    neg_num_not_switch, print_err) bind(c)

  character(kind=c_char) :: line(*)
  character(len=4096), target :: f_line
  type(c_ptr), intent(in), value :: switch_list
  type(character_container_alloc), pointer :: f_switch_list
  character(200), allocatable :: f_switch_list_local(:)
  logical(c_bool) :: return_next_word  ! 0D_NOT_logical
  logical :: f_return_next_word
  character(kind=c_char) :: switch_(*)
  character(len=4096), target :: f_switch
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  logical(c_bool), optional :: neg_num_not_switch  ! 0D_NOT_logical
  logical, target :: f_neg_num_not_switch
  logical, pointer :: f_neg_num_not_switch_ptr
  logical(c_bool), optional :: print_err  ! 0D_NOT_logical
  logical, target :: f_print_err
  logical, pointer :: f_print_err_ptr
  call to_f_str(line, f_line)
  nullify(f_switch_list)
  if (c_associated(switch_list))   call c_f_pointer(switch_list, f_switch_list)
  if (associated(f_switch_list)) then
    if (allocated(f_switch_list%data)) then
      allocate(f_switch_list_local, mold=f_switch_list%data)
      f_switch_list_local = f_switch_list%data
    endif
  endif
  f_return_next_word = return_next_word
  call opt_logical_in(neg_num_not_switch, f_neg_num_not_switch, f_neg_num_not_switch_ptr)
  call opt_logical_in(print_err, f_print_err, f_print_err_ptr)
  call tao_next_switch(f_line, f_switch_list_local, f_return_next_word, f_switch, f_err, &
      f_neg_num_not_switch_ptr, f_print_err_ptr)

  call to_c_str(f_line, line)
  !! copy allocatable character result into container
  if (associated(f_switch_list)) then
    if (allocated(f_switch_list_local)) then
      if (allocated(f_switch_list%data)) deallocate(f_switch_list%data)
      allocate(f_switch_list%data, source=f_switch_list_local)
    endif
  endif
  call to_c_str(f_switch, switch_)
  err = f_err
end subroutine
subroutine fortran_tao_next_word (line, word) bind(c)

  character(kind=c_char) :: line(*)
  character(len=4096), target :: f_line
  character(kind=c_char) :: word(*)
  character(len=4096), target :: f_word
  call to_f_str(line, f_line)
  call tao_next_word(f_line, f_word)

  call to_c_str(f_line, line)
  call to_c_str(f_word, word)
end subroutine
subroutine fortran_tao_one_turn_map_calc_needed (data_type, data_source, do_one_turn_map) &
    bind(c)

  character(kind=c_char) :: data_type(*)
  character(len=4096), target :: f_data_type
  character(kind=c_char) :: data_source(*)
  character(len=4096), target :: f_data_source
  logical(c_bool) :: do_one_turn_map  ! 0D_NOT_logical
  call to_f_str(data_type, f_data_type)
  call to_f_str(data_source, f_data_source)
  do_one_turn_map = tao_one_turn_map_calc_needed(f_data_type, f_data_source)

end subroutine
subroutine fortran_tao_open_file (file, iunit, file_name, error_severity, binary) bind(c)

  character(kind=c_char) :: file(*)
  character(len=4096), target :: f_file
  integer(c_int) :: iunit  ! 0D_NOT_integer
  character(kind=c_char) :: file_name(*)
  character(len=4096), target :: f_file_name
  integer(c_int) :: error_severity  ! 0D_NOT_integer
  logical(c_bool), optional :: binary  ! 0D_NOT_logical
  logical, target :: f_binary
  logical, pointer :: f_binary_ptr
  call to_f_str(file, f_file)
  call to_f_str(file_name, f_file_name)
  call opt_logical_in(binary, f_binary, f_binary_ptr)
  call tao_open_file(f_file, iunit, f_file_name, error_severity, f_binary_ptr)

end subroutine
subroutine fortran_tao_open_scratch_file (err, iu) bind(c)

  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  integer(c_int) :: iu  ! 0D_NOT_integer
  iu = tao_open_scratch_file(f_err)

  err = f_err
end subroutine
subroutine fortran_tao_optimization_status (datum, why_str) bind(c)

  use tao_struct, only: tao_data_struct
  type(c_ptr), value :: datum  ! 0D_NOT_type
  type(tao_data_struct), pointer :: f_datum
  character(kind=c_char) :: why_str(*)
  character(len=4096), target :: f_why_str
  call c_f_pointer(datum, f_datum)
  f_why_str = tao_optimization_status(f_datum)

  call to_c_str(f_why_str, why_str)
end subroutine
subroutine fortran_tao_orbit_beta_wave_anal (plot) bind(c)

  use tao_struct, only: tao_plot_struct
  type(c_ptr), value :: plot  ! 0D_NOT_type
  type(tao_plot_struct), pointer :: f_plot
  call c_f_pointer(plot, f_plot)
  call tao_orbit_beta_wave_anal(f_plot)

end subroutine
subroutine fortran_tao_oreint_building_wall_pt (pt_in, pt_out) bind(c)

  use tao_struct, only: tao_building_wall_point_struct
  type(c_ptr), value :: pt_in  ! 0D_NOT_type
  type(tao_building_wall_point_struct), pointer :: f_pt_in
  type(c_ptr), value :: pt_out  ! 0D_NOT_type
  type(tao_building_wall_point_struct), pointer :: f_pt_out
  call c_f_pointer(pt_in, f_pt_in)
  call c_f_pointer(pt_out, f_pt_out)
  f_pt_out = tao_oreint_building_wall_pt(f_pt_in)

end subroutine
subroutine fortran_tao_param_value_at_s (dat_name, ele_to_s, ele_here, orbit, err_flag, &
    why_invalid, print_err, bad_datum, value) bind(c)

  use bmad_struct, only: coord_struct, ele_struct
  character(kind=c_char) :: dat_name(*)
  character(len=4096), target :: f_dat_name
  type(c_ptr), value :: ele_to_s  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele_to_s
  type(c_ptr), value :: ele_here  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele_here
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  character(kind=c_char), optional :: why_invalid(*)
  character(len=4096), target :: f_why_invalid
  character(len=4096), pointer :: f_why_invalid_call_ptr
  logical(c_bool) :: print_err  ! 0D_NOT_logical
  logical :: f_print_err
  logical(c_bool) :: bad_datum  ! 0D_NOT_logical
  logical :: f_bad_datum
  real(c_double) :: value  ! 0D_NOT_real
  call to_f_str(dat_name, f_dat_name)
  call c_f_pointer(ele_to_s, f_ele_to_s)
  call c_f_pointer(ele_here, f_ele_here)
  call c_f_pointer(orbit, f_orbit)
  call opt_str_in(why_invalid, f_why_invalid, f_why_invalid_call_ptr, .false.)
  value = tao_param_value_at_s(f_dat_name, f_ele_to_s, f_ele_here, f_orbit, f_err_flag, &
      f_why_invalid_call_ptr, f_print_err, f_bad_datum)

  err_flag = f_err_flag
  if (present(why_invalid)) call to_c_str(f_why_invalid, why_invalid)
  print_err = f_print_err
  bad_datum = f_bad_datum
end subroutine
subroutine fortran_tao_param_value_routine (str, use_good_user, saved_prefix, stack, err_flag, &
    print_err, dflt_component, dflt_source, dflt_ele_ref, dflt_ele_start, dflt_ele, &
    dflt_dat_or_var_index, dflt_uni, dflt_eval_point, dflt_s_offset, dflt_orbit, datum) bind(c)

  use tao_struct, only: tao_data_struct, tao_eval_node_struct
  use bmad_struct, only: coord_struct, ele_struct
  character(kind=c_char) :: str(*)
  character(len=4096), target :: f_str
  logical(c_bool) :: use_good_user  ! 0D_NOT_logical
  logical :: f_use_good_user
  character(kind=c_char) :: saved_prefix(*)
  character(len=4096), target :: f_saved_prefix
  type(c_ptr), value :: stack  ! 0D_NOT_type
  type(tao_eval_node_struct), pointer :: f_stack
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  logical(c_bool) :: print_err  ! 0D_NOT_logical
  logical :: f_print_err
  character(kind=c_char), optional :: dflt_component(*)
  character(len=4096), target :: f_dflt_component
  character(len=4096), pointer :: f_dflt_component_call_ptr
  character(kind=c_char), optional :: dflt_source(*)
  character(len=4096), target :: f_dflt_source
  character(len=4096), pointer :: f_dflt_source_call_ptr
  type(c_ptr), value :: dflt_ele_ref  ! 0D_PTR_type
  type(ele_struct), pointer :: f_dflt_ele_ref
  type(c_ptr), value :: dflt_ele_start  ! 0D_PTR_type
  type(ele_struct), pointer :: f_dflt_ele_start
  type(c_ptr), value :: dflt_ele  ! 0D_PTR_type
  type(ele_struct), pointer :: f_dflt_ele
  character(kind=c_char), optional :: dflt_dat_or_var_index(*)
  character(len=4096), target :: f_dflt_dat_or_var_index
  character(len=4096), pointer :: f_dflt_dat_or_var_index_call_ptr
  integer(c_int), optional :: dflt_uni  ! 0D_NOT_integer
  integer(c_int), optional :: dflt_eval_point  ! 0D_NOT_integer
  real(c_double), optional :: dflt_s_offset  ! 0D_NOT_real
  type(c_ptr), value :: dflt_orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_dflt_orbit
  type(c_ptr), value :: datum  ! 0D_NOT_type
  type(tao_data_struct), pointer :: f_datum
  call to_f_str(str, f_str)
  f_use_good_user = use_good_user
  call to_f_str(saved_prefix, f_saved_prefix)
  call c_f_pointer(stack, f_stack)
  f_err_flag = err_flag
  f_print_err = print_err
  call opt_str_in(dflt_component, f_dflt_component, f_dflt_component_call_ptr, .true.)
  call opt_str_in(dflt_source, f_dflt_source, f_dflt_source_call_ptr, .true.)
  nullify(f_dflt_ele_ref)
  if (c_associated(dflt_ele_ref))   call c_f_pointer(dflt_ele_ref, f_dflt_ele_ref)
  nullify(f_dflt_ele_start)
  if (c_associated(dflt_ele_start))   call c_f_pointer(dflt_ele_start, f_dflt_ele_start)
  nullify(f_dflt_ele)
  if (c_associated(dflt_ele))   call c_f_pointer(dflt_ele, f_dflt_ele)
  call opt_str_in(dflt_dat_or_var_index, f_dflt_dat_or_var_index, f_dflt_dat_or_var_index_call_ptr, .true.)
  nullify(f_dflt_orbit)
  if (c_associated(dflt_orbit))   call c_f_pointer(dflt_orbit, f_dflt_orbit)
  nullify(f_datum)
  if (c_associated(datum))   call c_f_pointer(datum, f_datum)
  call tao_param_value_routine(f_str, f_use_good_user, f_saved_prefix, f_stack, f_err_flag, &
      f_print_err, f_dflt_component_call_ptr, f_dflt_source_call_ptr, f_dflt_ele_ref, &
      f_dflt_ele_start, f_dflt_ele, f_dflt_dat_or_var_index_call_ptr, dflt_uni, &
      dflt_eval_point, dflt_s_offset, f_dflt_orbit, f_datum)

end subroutine
subroutine fortran_tao_parse_command_args (error, cmd_line) bind(c)

  logical(c_bool) :: error  ! 0D_NOT_logical
  logical :: f_error
  character(kind=c_char), optional :: cmd_line(*)
  character(len=4096), target :: f_cmd_line
  character(len=4096), pointer :: f_cmd_line_call_ptr
  call opt_str_in(cmd_line, f_cmd_line, f_cmd_line_call_ptr, .true.)
  call tao_parse_command_args(f_error, f_cmd_line_call_ptr)

  error = f_error
end subroutine
subroutine fortran_tao_parse_element_param_str (err, in_str, uni, element, parameter, where, &
    component) bind(c)

  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  character(kind=c_char) :: in_str(*)
  character(len=4096), target :: f_in_str
  character(kind=c_char) :: uni(*)
  character(len=4096), target :: f_uni
  character(kind=c_char) :: element(*)
  character(len=4096), target :: f_element
  character(kind=c_char) :: parameter(*)
  character(len=4096), target :: f_parameter
  integer(c_int) :: where  ! 0D_NOT_integer
  character(kind=c_char) :: component(*)
  character(len=4096), target :: f_component
  call to_f_str(in_str, f_in_str)
  call tao_parse_element_param_str(f_err, f_in_str, f_uni, f_element, f_parameter, where, &
      f_component)

  err = f_err
  call to_c_str(f_uni, uni)
  call to_c_str(f_element, element)
  call to_c_str(f_parameter, parameter)
  call to_c_str(f_component, component)
end subroutine
subroutine fortran_tao_particle_data_value (data_type, p, value, err, ele, ix_bunch) bind(c)

  use bmad_struct, only: coord_struct, ele_struct
  character(kind=c_char) :: data_type(*)
  character(len=4096), target :: f_data_type
  type(array_descriptor_t), intent(in) :: p
  type(coord_struct), pointer :: f_p(:)
  type(coord_struct), pointer :: f_p_ptr(:)
  type(c_ptr), intent(in), value :: value
  type(real_container_alloc), pointer :: f_value
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  integer(c_int) :: ix_bunch  ! 0D_NOT_integer
  call to_f_str(data_type, f_data_type)
  !! type array (1D_NOT_type)
  if (c_associated(p%data_ptr)) then
    call c_f_pointer(p%data_ptr, f_p_ptr, [p%dims(1)])
    f_p => f_p_ptr
  else
    f_p => null()
  endif
  nullify(f_value)
  if (c_associated(value))   call c_f_pointer(value, f_value)
  call c_f_pointer(ele, f_ele)
  call tao_particle_data_value(f_data_type, f_p, f_value%data, f_err, f_ele, ix_bunch)

  err = f_err
end subroutine
subroutine fortran_tao_pause_cmd (time) bind(c)

  real(c_double) :: time  ! 0D_NOT_real
  call tao_pause_cmd(time)

end subroutine
subroutine fortran_tao_phase_space_axis_index (data_type, err, ix_axis) bind(c)

  character(kind=c_char) :: data_type(*)
  character(len=4096), target :: f_data_type
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  integer(c_int) :: ix_axis  ! 0D_NOT_integer
  call to_f_str(data_type, f_data_type)
  f_err = err
  ix_axis = tao_phase_space_axis_index(f_data_type, f_err)

end subroutine
subroutine fortran_tao_phase_wave_anal (plot) bind(c)

  use tao_struct, only: tao_plot_struct
  type(c_ptr), value :: plot  ! 0D_NOT_type
  type(tao_plot_struct), pointer :: f_plot
  call c_f_pointer(plot, f_plot)
  call tao_phase_wave_anal(f_plot)

end subroutine
subroutine fortran_tao_pick_universe (name_in, name_out, picked, err, ix_uni, explicit_uni, &
    dflt_uni, pure_uni) bind(c)

  character(kind=c_char) :: name_in(*)
  character(len=4096), target :: f_name_in
  character(kind=c_char) :: name_out(*)
  character(len=4096), target :: f_name_out
  type(c_ptr), intent(in), value :: picked
  type(logical_container_alloc), pointer :: f_picked
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  integer(c_int) :: ix_uni  ! 0D_NOT_integer
  logical(c_bool) :: explicit_uni  ! 0D_NOT_logical
  logical :: f_explicit_uni
  integer(c_int), optional :: dflt_uni  ! 0D_NOT_integer
  logical(c_bool), optional :: pure_uni  ! 0D_NOT_logical
  logical, target :: f_pure_uni
  logical, pointer :: f_pure_uni_ptr
  call to_f_str(name_in, f_name_in)
  nullify(f_picked)
  if (c_associated(picked))   call c_f_pointer(picked, f_picked)
  call opt_logical_in(pure_uni, f_pure_uni, f_pure_uni_ptr)
  call tao_pick_universe(f_name_in, f_name_out, f_picked%data, f_err, ix_uni, f_explicit_uni, &
      dflt_uni, f_pure_uni_ptr)

  call to_c_str(f_name_out, name_out)
  err = f_err
  explicit_uni = f_explicit_uni
end subroutine
subroutine fortran_tao_pipe_cmd (input_str) bind(c)

  character(kind=c_char) :: input_str(*)
  character(len=4096), target :: f_input_str
  call to_f_str(input_str, f_input_str)
  call tao_pipe_cmd(f_input_str)

end subroutine
subroutine fortran_tao_place_cmd (where, who, no_buffer) bind(c)

  character(kind=c_char) :: where(*)
  character(len=4096), target :: f_where
  character(kind=c_char) :: who(*)
  character(len=4096), target :: f_who
  logical(c_bool), optional :: no_buffer  ! 0D_NOT_logical
  logical, target :: f_no_buffer
  logical, pointer :: f_no_buffer_ptr
  call to_f_str(where, f_where)
  call to_f_str(who, f_who)
  call opt_logical_in(no_buffer, f_no_buffer, f_no_buffer_ptr)
  call tao_place_cmd(f_where, f_who, f_no_buffer_ptr)

end subroutine
subroutine fortran_tao_plot_cmd (where, component) bind(c)

  character(kind=c_char) :: where(*)
  character(len=4096), target :: f_where
  character(kind=c_char) :: component(*)
  character(len=4096), target :: f_component
  call to_f_str(where, f_where)
  call to_f_str(component, f_component)
  call tao_plot_cmd(f_where, f_component)

end subroutine
subroutine fortran_tao_plot_data (plot, graph) bind(c)

  use tao_struct, only: tao_graph_struct, tao_plot_struct
  type(c_ptr), value :: plot  ! 0D_NOT_type
  type(tao_plot_struct), pointer :: f_plot
  type(c_ptr), value :: graph  ! 0D_NOT_type
  type(tao_graph_struct), pointer :: f_graph
  call c_f_pointer(plot, f_plot)
  call c_f_pointer(graph, f_graph)
  call tao_plot_data(f_plot, f_graph)

end subroutine
subroutine fortran_tao_plot_histogram (plot, graph) bind(c)

  use tao_struct, only: tao_graph_struct, tao_plot_struct
  type(c_ptr), value :: plot  ! 0D_NOT_type
  type(tao_plot_struct), pointer :: f_plot
  type(c_ptr), value :: graph  ! 0D_NOT_type
  type(tao_graph_struct), pointer :: f_graph
  call c_f_pointer(plot, f_plot)
  call c_f_pointer(graph, f_graph)
  call tao_plot_histogram(f_plot, f_graph)

end subroutine
subroutine fortran_tao_plot_key_table (plot, graph) bind(c)

  use tao_struct, only: tao_graph_struct, tao_plot_struct
  type(c_ptr), value :: plot  ! 0D_NOT_type
  type(tao_plot_struct), pointer :: f_plot
  type(c_ptr), value :: graph  ! 0D_NOT_type
  type(tao_graph_struct), pointer :: f_graph
  call c_f_pointer(plot, f_plot)
  call c_f_pointer(graph, f_graph)
  call tao_plot_key_table(f_plot, f_graph)

end subroutine
subroutine fortran_tao_plot_setup () bind(c)

  call tao_plot_setup()

end subroutine
subroutine fortran_tao_plot_struct_transfer (plot_in, plot_out) bind(c)

  use tao_struct, only: tao_plot_struct
  type(c_ptr), value :: plot_in  ! 0D_NOT_type
  type(tao_plot_struct), pointer :: f_plot_in
  type(c_ptr), value :: plot_out  ! 0D_NOT_type
  type(tao_plot_struct), pointer :: f_plot_out
  call c_f_pointer(plot_in, f_plot_in)
  call c_f_pointer(plot_out, f_plot_out)
  call tao_plot_struct_transfer(f_plot_in, f_plot_out)

end subroutine
subroutine fortran_tao_plot_wave (plot, graph) bind(c)

  use tao_struct, only: tao_graph_struct, tao_plot_struct
  type(c_ptr), value :: plot  ! 0D_NOT_type
  type(tao_plot_struct), pointer :: f_plot
  type(c_ptr), value :: graph  ! 0D_NOT_type
  type(tao_graph_struct), pointer :: f_graph
  call c_f_pointer(plot, f_plot)
  call c_f_pointer(graph, f_graph)
  call tao_plot_wave(f_plot, f_graph)

end subroutine
subroutine fortran_tao_pointer_to_branches (branch_str, branches, unis, err) bind(c)

  use bmad_struct, only: branch_pointer_struct
  use tao_struct, only: tao_universe_pointer_struct
  character(kind=c_char) :: branch_str(*)
  character(len=4096), target :: f_branch_str
  type(c_ptr), intent(in), value :: branches
  type(branch_pointer_struct_container_alloc), pointer :: f_branches
  type(c_ptr), intent(in), value :: unis
  type(tao_universe_pointer_struct_container_alloc), pointer :: f_unis
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  call to_f_str(branch_str, f_branch_str)
  nullify(f_branches)
  if (c_associated(branches))   call c_f_pointer(branches, f_branches)
  nullify(f_unis)
  if (c_associated(unis))   call c_f_pointer(unis, f_unis)
  call tao_pointer_to_branches(f_branch_str, f_branches%data, f_unis%data, f_err)

  err = f_err
end subroutine
subroutine fortran_tao_pointer_to_building_wall_shape (wall_name, e_shape) bind(c)

  use tao_struct, only: tao_ele_shape_struct
  character(kind=c_char) :: wall_name(*)
  character(len=4096), target :: f_wall_name
  type(c_ptr) :: e_shape  ! 0D_PTR_type
  type(tao_ele_shape_struct), pointer :: f_e_shape
  call to_f_str(wall_name, f_wall_name)
  nullify(f_e_shape)
  if (c_associated(e_shape))   call c_f_pointer(e_shape, f_e_shape)
  f_e_shape => tao_pointer_to_building_wall_shape(f_wall_name)

  ! out: f_e_shape 0D_PTR_type
  e_shape = c_loc(f_e_shape)
end subroutine
subroutine fortran_tao_pointer_to_datum (d1, ele_name, datum_ptr) bind(c)

  use tao_struct, only: tao_d1_data_struct, tao_data_struct
  type(c_ptr), value :: d1  ! 0D_NOT_type
  type(tao_d1_data_struct), pointer :: f_d1
  character(kind=c_char) :: ele_name(*)
  character(len=4096), target :: f_ele_name
  type(c_ptr) :: datum_ptr  ! 0D_PTR_type
  type(tao_data_struct), pointer :: f_datum_ptr
  call c_f_pointer(d1, f_d1)
  call to_f_str(ele_name, f_ele_name)
  nullify(f_datum_ptr)
  if (c_associated(datum_ptr))   call c_f_pointer(datum_ptr, f_datum_ptr)
  f_datum_ptr => tao_pointer_to_datum(f_d1, f_ele_name)

  ! out: f_datum_ptr 0D_PTR_type
  datum_ptr = c_loc(f_datum_ptr)
end subroutine
subroutine fortran_tao_pointer_to_datum_ele (lat, ele_name, ix_ele, datum, valid, why_invalid, &
    print_err, ele) bind(c)

  use bmad_struct, only: ele_struct, lat_struct
  use tao_struct, only: tao_data_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  character(kind=c_char) :: ele_name(*)
  character(len=4096), target :: f_ele_name
  integer(c_int) :: ix_ele  ! 0D_NOT_integer
  type(c_ptr), value :: datum  ! 0D_NOT_type
  type(tao_data_struct), pointer :: f_datum
  logical(c_bool) :: valid  ! 0D_NOT_logical
  logical :: f_valid
  character(kind=c_char), optional :: why_invalid(*)
  character(len=4096), target :: f_why_invalid
  character(len=4096), pointer :: f_why_invalid_call_ptr
  logical(c_bool), optional :: print_err  ! 0D_NOT_logical
  logical, target :: f_print_err
  logical, pointer :: f_print_err_ptr
  type(c_ptr) :: ele  ! 0D_PTR_type
  type(ele_struct), pointer :: f_ele
  call c_f_pointer(lat, f_lat)
  call to_f_str(ele_name, f_ele_name)
  call c_f_pointer(datum, f_datum)
  call opt_str_in(why_invalid, f_why_invalid, f_why_invalid_call_ptr, .false.)
  call opt_logical_in(print_err, f_print_err, f_print_err_ptr)
  nullify(f_ele)
  if (c_associated(ele))   call c_f_pointer(ele, f_ele)
  f_ele => tao_pointer_to_datum_ele(f_lat, f_ele_name, ix_ele, f_datum, f_valid, &
      f_why_invalid_call_ptr, f_print_err_ptr)

  valid = f_valid
  if (present(why_invalid)) call to_c_str(f_why_invalid, why_invalid)
  ! out: f_ele 0D_PTR_type
  ele = c_loc(f_ele)
end subroutine
subroutine fortran_tao_pointer_to_ele_shape (ix_uni, ele, ele_shape, dat_var_name, &
    dat_var_value, ix_shape_min, include_undrawn, e_shape) bind(c)

  use bmad_struct, only: ele_struct
  use tao_struct, only: tao_ele_shape_struct
  integer(c_int) :: ix_uni  ! 0D_NOT_integer
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(array_descriptor_t), intent(in) :: ele_shape
  type(tao_ele_shape_struct), pointer :: f_ele_shape(:)
  type(tao_ele_shape_struct), pointer :: f_ele_shape_ptr(:)
  character(kind=c_char), optional :: dat_var_name(*)
  character(len=4096), target :: f_dat_var_name
  character(len=4096), pointer :: f_dat_var_name_call_ptr
  real(c_double) :: dat_var_value  ! 0D_NOT_real
  integer(c_int), optional :: ix_shape_min  ! 0D_NOT_integer
  logical(c_bool), optional :: include_undrawn  ! 0D_NOT_logical
  logical, target :: f_include_undrawn
  logical, pointer :: f_include_undrawn_ptr
  type(c_ptr) :: e_shape  ! 0D_PTR_type
  type(tao_ele_shape_struct), pointer :: f_e_shape
  call c_f_pointer(ele, f_ele)
  !! type array (1D_NOT_type)
  if (c_associated(ele_shape%data_ptr)) then
    call c_f_pointer(ele_shape%data_ptr, f_ele_shape_ptr, [ele_shape%dims(1)])
    f_ele_shape => f_ele_shape_ptr
  else
    f_ele_shape => null()
  endif
  call opt_str_in(dat_var_name, f_dat_var_name, f_dat_var_name_call_ptr, .false.)
  call opt_logical_in(include_undrawn, f_include_undrawn, f_include_undrawn_ptr)
  nullify(f_e_shape)
  if (c_associated(e_shape))   call c_f_pointer(e_shape, f_e_shape)
  f_e_shape => tao_pointer_to_ele_shape(ix_uni, f_ele, f_ele_shape, f_dat_var_name_call_ptr, &
      dat_var_value, ix_shape_min, f_include_undrawn_ptr)

  if (present(dat_var_name)) call to_c_str(f_dat_var_name, dat_var_name)
  ! out: f_e_shape 0D_PTR_type
  e_shape = c_loc(f_e_shape)
end subroutine
subroutine fortran_tao_pointer_to_tao_lat (u, lat_type, tao_lat) bind(c)

  use tao_struct, only: tao_lattice_struct, tao_universe_struct
  type(c_ptr), value :: u  ! 0D_NOT_type
  type(tao_universe_struct), pointer :: f_u
  integer(c_int), optional :: lat_type  ! 0D_NOT_integer
  type(c_ptr) :: tao_lat  ! 0D_PTR_type
  type(tao_lattice_struct), pointer :: f_tao_lat
  call c_f_pointer(u, f_u)
  nullify(f_tao_lat)
  if (c_associated(tao_lat))   call c_f_pointer(tao_lat, f_tao_lat)
  f_tao_lat => tao_pointer_to_tao_lat(f_u, lat_type)

  ! out: f_tao_lat 0D_PTR_type
  tao_lat = c_loc(f_tao_lat)
end subroutine
subroutine fortran_tao_pointer_to_universe_int (ix_uni, neg2_to_default, u) bind(c)

  use tao_struct, only: tao_universe_struct
  integer(c_int) :: ix_uni  ! 0D_NOT_integer
  logical(c_bool), optional :: neg2_to_default  ! 0D_NOT_logical
  logical, target :: f_neg2_to_default
  logical, pointer :: f_neg2_to_default_ptr
  type(c_ptr) :: u  ! 0D_PTR_type
  type(tao_universe_struct), pointer :: f_u
  call opt_logical_in(neg2_to_default, f_neg2_to_default, f_neg2_to_default_ptr)
  nullify(f_u)
  if (c_associated(u))   call c_f_pointer(u, f_u)
  f_u => tao_pointer_to_universe(ix_uni, f_neg2_to_default_ptr)

  ! out: f_u 0D_PTR_type
  u = c_loc(f_u)
end subroutine
subroutine fortran_tao_pointer_to_universe_str (string, neg2_to_default, u) bind(c)

  use tao_struct, only: tao_universe_struct
  character(kind=c_char) :: string(*)
  character(len=4096), target :: f_string
  logical(c_bool), optional :: neg2_to_default  ! 0D_NOT_logical
  logical, target :: f_neg2_to_default
  logical, pointer :: f_neg2_to_default_ptr
  type(c_ptr) :: u  ! 0D_PTR_type
  type(tao_universe_struct), pointer :: f_u
  call to_f_str(string, f_string)
  call opt_logical_in(neg2_to_default, f_neg2_to_default, f_neg2_to_default_ptr)
  nullify(f_u)
  if (c_associated(u))   call c_f_pointer(u, f_u)
  f_u => tao_pointer_to_universe(f_string, f_neg2_to_default_ptr)

  call to_c_str(f_string, string)
  ! out: f_u 0D_PTR_type
  u = c_loc(f_u)
end subroutine
subroutine fortran_tao_pointer_to_universes (name_in, unis, err, name_out, explicit_uni, &
    dflt_uni) bind(c)

  use tao_struct, only: tao_universe_pointer_struct
  character(kind=c_char) :: name_in(*)
  character(len=4096), target :: f_name_in
  type(c_ptr), intent(in), value :: unis
  type(tao_universe_pointer_struct_container_alloc), pointer :: f_unis
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  character(kind=c_char), optional :: name_out(*)
  character(len=4096), target :: f_name_out
  character(len=4096), pointer :: f_name_out_call_ptr
  logical(c_bool) :: explicit_uni  ! 0D_NOT_logical
  logical :: f_explicit_uni
  integer(c_int), optional :: dflt_uni  ! 0D_NOT_integer
  call to_f_str(name_in, f_name_in)
  nullify(f_unis)
  if (c_associated(unis))   call c_f_pointer(unis, f_unis)
  call opt_str_in(name_out, f_name_out, f_name_out_call_ptr, .false.)
  call tao_pointer_to_universes(f_name_in, f_unis%data, f_err, f_name_out_call_ptr, &
      f_explicit_uni, dflt_uni)

  err = f_err
  if (present(name_out)) call to_c_str(f_name_out, name_out)
  explicit_uni = f_explicit_uni
end subroutine
subroutine fortran_tao_pointer_to_var_in_lattice (var, ix_uni, ele, err) bind(c)

  use tao_struct, only: tao_var_struct
  use bmad_struct, only: ele_struct
  type(c_ptr), value :: var  ! 0D_NOT_type
  type(tao_var_struct), pointer :: f_var
  integer(c_int) :: ix_uni  ! 0D_NOT_integer
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  call c_f_pointer(var, f_var)
  call c_f_pointer(ele, f_ele)
  call tao_pointer_to_var_in_lattice(f_var, ix_uni, f_ele, f_err)

  err = f_err
end subroutine
subroutine fortran_tao_pointer_to_var_in_lattice2 (var, ix_uni, err) bind(c)

  use tao_struct, only: tao_var_struct
  type(c_ptr), value :: var  ! 0D_NOT_type
  type(tao_var_struct), pointer :: f_var
  integer(c_int) :: ix_uni  ! 0D_NOT_integer
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  call c_f_pointer(var, f_var)
  call tao_pointer_to_var_in_lattice2(f_var, ix_uni, f_err)

  err = f_err
end subroutine
subroutine fortran_tao_print_command_line_info () bind(c)

  call tao_print_command_line_info()

end subroutine
subroutine fortran_tao_print_vars (iu, ix_uni, show_good_opt_only, tao_format, v_array) bind(c)

  use tao_struct, only: tao_var_array_struct
  integer(c_int) :: iu  ! 0D_NOT_integer
  integer(c_int) :: ix_uni  ! 0D_NOT_integer
  logical(c_bool), optional :: show_good_opt_only  ! 0D_NOT_logical
  logical, target :: f_show_good_opt_only
  logical, pointer :: f_show_good_opt_only_ptr
  logical(c_bool), optional :: tao_format  ! 0D_NOT_logical
  logical, target :: f_tao_format
  logical, pointer :: f_tao_format_ptr
  type(array_descriptor_t), intent(in) :: v_array
  type(tao_var_array_struct), pointer :: f_v_array(:)
  type(tao_var_array_struct), pointer :: f_v_array_ptr(:)
  call opt_logical_in(show_good_opt_only, f_show_good_opt_only, f_show_good_opt_only_ptr)
  call opt_logical_in(tao_format, f_tao_format, f_tao_format_ptr)
  !! type array (1D_NOT_type)
  if (c_associated(v_array%data_ptr)) then
    call c_f_pointer(v_array%data_ptr, f_v_array_ptr, [v_array%dims(1)])
    f_v_array => f_v_array_ptr
  else
    f_v_array => null()
  endif
  call tao_print_vars(iu, ix_uni, f_show_good_opt_only_ptr, f_tao_format_ptr, f_v_array)

end subroutine
subroutine fortran_tao_ptc_normal_form (do_calc, tao_lat, ix_branch, rf_on) bind(c)

  use tao_struct, only: tao_lattice_struct
  logical(c_bool) :: do_calc  ! 0D_NOT_logical
  logical :: f_do_calc
  type(c_ptr), value :: tao_lat  ! 0D_NOT_type
  type(tao_lattice_struct), pointer :: f_tao_lat
  integer(c_int) :: ix_branch  ! 0D_NOT_integer
  integer(c_int), optional :: rf_on  ! 0D_NOT_integer
  f_do_calc = do_calc
  call c_f_pointer(tao_lat, f_tao_lat)
  call tao_ptc_normal_form(f_do_calc, f_tao_lat, ix_branch, rf_on)

end subroutine
subroutine fortran_tao_python_cmd (input_str) bind(c)

  character(kind=c_char) :: input_str(*)
  character(len=4096), target :: f_input_str
  call to_f_str(input_str, f_input_str)
  call tao_python_cmd(f_input_str)

end subroutine
subroutine fortran_tao_quiet_set (set) bind(c)

  character(kind=c_char) :: set(*)
  character(len=4096), target :: f_set
  call to_f_str(set, f_set)
  call tao_quiet_set(f_set)

end subroutine
subroutine fortran_tao_rad_int_calc_needed (data_type, data_source, do_rad_int) bind(c)

  character(kind=c_char) :: data_type(*)
  character(len=4096), target :: f_data_type
  character(kind=c_char) :: data_source(*)
  character(len=4096), target :: f_data_source
  logical(c_bool) :: do_rad_int  ! 0D_NOT_logical
  call to_f_str(data_type, f_data_type)
  call to_f_str(data_source, f_data_source)
  do_rad_int = tao_rad_int_calc_needed(f_data_type, f_data_source)

end subroutine
subroutine fortran_tao_re_allocate_expression_info (info, n, exact) bind(c)

  use tao_struct, only: tao_expression_info_struct
  type(c_ptr), intent(in), value :: info
  type(tao_expression_info_struct_container_alloc), pointer :: f_info
  integer(c_int) :: n  ! 0D_NOT_integer
  logical(c_bool), optional :: exact  ! 0D_NOT_logical
  logical, target :: f_exact
  logical, pointer :: f_exact_ptr
  nullify(f_info)
  if (c_associated(info))   call c_f_pointer(info, f_info)
  call opt_logical_in(exact, f_exact, f_exact_ptr)
  call tao_re_allocate_expression_info(f_info%data, n, f_exact_ptr)

end subroutine
subroutine fortran_tao_re_associate_node_array (tree, n, exact) bind(c)

  use tao_struct, only: tao_eval_node_struct
  type(c_ptr), value :: tree  ! 0D_NOT_type
  type(tao_eval_node_struct), pointer :: f_tree
  integer(c_int) :: n  ! 0D_NOT_integer
  logical(c_bool), optional :: exact  ! 0D_NOT_logical
  logical, target :: f_exact
  logical, pointer :: f_exact_ptr
  call c_f_pointer(tree, f_tree)
  call opt_logical_in(exact, f_exact, f_exact_ptr)
  call tao_re_associate_node_array(f_tree, n, f_exact_ptr)

end subroutine
subroutine fortran_tao_re_execute (string, err) bind(c)

  character(kind=c_char) :: string(*)
  character(len=4096), target :: f_string
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  call to_f_str(string, f_string)
  f_err = err
  call tao_re_execute(f_string, f_err)

end subroutine
subroutine fortran_tao_read_cmd (which, unis, file, silent) bind(c)

  character(kind=c_char) :: which(*)
  character(len=4096), target :: f_which
  character(kind=c_char) :: unis(*)
  character(len=4096), target :: f_unis
  character(kind=c_char) :: file(*)
  character(len=4096), target :: f_file
  logical(c_bool) :: silent  ! 0D_NOT_logical
  logical :: f_silent
  call to_f_str(which, f_which)
  call to_f_str(unis, f_unis)
  call to_f_str(file, f_file)
  f_silent = silent
  call tao_read_cmd(f_which, f_unis, f_file, f_silent)

end subroutine
subroutine fortran_tao_read_phase_space_index (name, ixc, print_err, ix_ps) bind(c)

  character(kind=c_char) :: name(*)
  character(len=4096), target :: f_name
  integer(c_int) :: ixc  ! 0D_NOT_integer
  logical(c_bool), optional :: print_err  ! 0D_NOT_logical
  logical, target :: f_print_err
  logical, pointer :: f_print_err_ptr
  integer(c_int) :: ix_ps  ! 0D_NOT_integer
  call to_f_str(name, f_name)
  call opt_logical_in(print_err, f_print_err, f_print_err_ptr)
  ix_ps = tao_read_phase_space_index(f_name, ixc, f_print_err_ptr)

end subroutine
subroutine fortran_tao_register_completion () bind(c)

  call tao_register_completion()

end subroutine
subroutine fortran_tao_regression_test (cmd_str) bind(c)

  character(kind=c_char) :: cmd_str(*)
  character(len=4096), target :: f_cmd_str
  call to_f_str(cmd_str, f_cmd_str)
  call tao_regression_test(f_cmd_str)

end subroutine
subroutine fortran_tao_remove_blank_characters (str) bind(c)

  character(kind=c_char) :: str(*)
  character(len=4096), target :: f_str
  call to_f_str(str, f_str)
  call tao_remove_blank_characters(f_str)

  call to_c_str(f_str, str)
end subroutine
subroutine fortran_tao_run_cmd (which, abort) bind(c)

  character(kind=c_char) :: which(*)
  character(len=4096), target :: f_which
  logical(c_bool) :: abort  ! 0D_NOT_logical
  logical :: f_abort
  call to_f_str(which, f_which)
  call tao_run_cmd(f_which, f_abort)

  abort = f_abort
end subroutine
subroutine fortran_tao_run_program (command, lines, err) bind(c)

  character(kind=c_char) :: command(*)
  character(len=4096), target :: f_command
  type(c_ptr), intent(in), value :: lines
  type(character_container_alloc), pointer :: f_lines
  character(200), allocatable :: f_lines_local(:)
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  call to_f_str(command, f_command)
  nullify(f_lines)
  if (c_associated(lines))   call c_f_pointer(lines, f_lines)
  if (associated(f_lines)) then
    if (allocated(f_lines%data)) then
      allocate(f_lines_local, mold=f_lines%data)
      f_lines_local = f_lines%data
    endif
  endif
  call tao_run_program(f_command, f_lines_local, f_err)

  !! copy allocatable character result into container
  if (associated(f_lines)) then
    if (allocated(f_lines_local)) then
      if (allocated(f_lines%data)) deallocate(f_lines%data)
      allocate(f_lines%data, source=f_lines_local)
    endif
  endif
  err = f_err
end subroutine
subroutine fortran_tao_run_python_script (script, lines, err) bind(c)

  character(kind=c_char) :: script(*)
  character(len=4096), target :: f_script
  type(c_ptr), intent(in), value :: lines
  type(character_container_alloc), pointer :: f_lines
  character(200), allocatable :: f_lines_local(:)
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  call to_f_str(script, f_script)
  nullify(f_lines)
  if (c_associated(lines))   call c_f_pointer(lines, f_lines)
  if (associated(f_lines)) then
    if (allocated(f_lines%data)) then
      allocate(f_lines_local, mold=f_lines%data)
      f_lines_local = f_lines%data
    endif
  endif
  call tao_run_python_script(f_script, f_lines_local, f_err)

  !! copy allocatable character result into container
  if (associated(f_lines)) then
    if (allocated(f_lines_local)) then
      if (allocated(f_lines%data)) deallocate(f_lines%data)
      allocate(f_lines%data, source=f_lines_local)
    endif
  endif
  err = f_err
end subroutine
subroutine fortran_tao_scale_cmd (where, y_min_in, y_max_in, axis, include_wall, gang, exact, &
    turn_autoscale_off) bind(c)

  character(kind=c_char) :: where(*)
  character(len=4096), target :: f_where
  real(c_double) :: y_min_in  ! 0D_NOT_real
  real(c_double) :: y_max_in  ! 0D_NOT_real
  character(kind=c_char), optional :: axis(*)
  character(len=4096), target :: f_axis
  character(len=4096), pointer :: f_axis_call_ptr
  logical(c_bool), optional :: include_wall  ! 0D_NOT_logical
  logical, target :: f_include_wall
  logical, pointer :: f_include_wall_ptr
  character(kind=c_char), optional :: gang(*)
  character(len=4096), target :: f_gang
  character(len=4096), pointer :: f_gang_call_ptr
  logical(c_bool), optional :: exact  ! 0D_NOT_logical
  logical, target :: f_exact
  logical, pointer :: f_exact_ptr
  logical(c_bool), optional :: turn_autoscale_off  ! 0D_NOT_logical
  logical, target :: f_turn_autoscale_off
  logical, pointer :: f_turn_autoscale_off_ptr
  call to_f_str(where, f_where)
  call opt_str_in(axis, f_axis, f_axis_call_ptr, .true.)
  call opt_logical_in(include_wall, f_include_wall, f_include_wall_ptr)
  call opt_str_in(gang, f_gang, f_gang_call_ptr, .true.)
  call opt_logical_in(exact, f_exact, f_exact_ptr)
  call opt_logical_in(turn_autoscale_off, f_turn_autoscale_off, f_turn_autoscale_off_ptr)
  call tao_scale_cmd(f_where, y_min_in, y_max_in, f_axis_call_ptr, f_include_wall_ptr, &
      f_gang_call_ptr, f_exact_ptr, f_turn_autoscale_off_ptr)

end subroutine
subroutine fortran_tao_scale_graph (graph, y_min, y_max, axis, include_wall, y_range, y2_range) &
    bind(c)

  use tao_struct, only: tao_graph_struct
  type(c_ptr), value :: graph  ! 0D_NOT_type
  type(tao_graph_struct), pointer :: f_graph
  real(c_double) :: y_min  ! 0D_NOT_real
  real(c_double) :: y_max  ! 0D_NOT_real
  character(kind=c_char), optional :: axis(*)
  character(len=4096), target :: f_axis
  character(len=4096), pointer :: f_axis_call_ptr
  logical(c_bool), optional :: include_wall  ! 0D_NOT_logical
  logical, target :: f_include_wall
  logical, pointer :: f_include_wall_ptr
  type(array_descriptor_t), intent(in) :: y_range
  real(rp) :: f_y_range(2)
  real(c_double), pointer :: f_y_range_ptr(:)
  type(array_descriptor_t), intent(in) :: y2_range
  real(rp) :: f_y2_range(2)
  real(c_double), pointer :: f_y2_range_ptr(:)
  call c_f_pointer(graph, f_graph)
  call opt_str_in(axis, f_axis, f_axis_call_ptr, .true.)
  call opt_logical_in(include_wall, f_include_wall, f_include_wall_ptr)
  !! general array (1D_NOT_real) out
  if (c_associated(y_range%data_ptr)) then
    call c_f_pointer(y_range%data_ptr, f_y_range_ptr, [y_range%dims(1)])
    ! output-only
  else
    f_y_range_ptr => null()
  endif
  !! general array (1D_NOT_real) out
  if (c_associated(y2_range%data_ptr)) then
    call c_f_pointer(y2_range%data_ptr, f_y2_range_ptr, [y2_range%dims(1)])
    ! output-only
  else
    f_y2_range_ptr => null()
  endif
  call tao_scale_graph(f_graph, y_min, y_max, f_axis_call_ptr, f_include_wall_ptr, f_y_range, &
      f_y2_range)

  ! out: f_y_range 1D_NOT_real
  if (c_associated(y_range%data_ptr)) then
    call c_f_pointer(y_range%data_ptr, f_y_range_ptr, [y_range%dims(1)])
    f_y_range_ptr = f_y_range(:)
  endif
  ! out: f_y2_range 1D_NOT_real
  if (c_associated(y2_range%data_ptr)) then
    call c_f_pointer(y2_range%data_ptr, f_y2_range_ptr, [y2_range%dims(1)])
    f_y2_range_ptr = f_y2_range(:)
  endif
end subroutine
subroutine fortran_tao_scale_ping_data (u) bind(c)

  use tao_struct, only: tao_universe_struct
  type(c_ptr), value :: u  ! 0D_NOT_type
  type(tao_universe_struct), pointer :: f_u
  call c_f_pointer(u, f_u)
  call tao_scale_ping_data(f_u)

end subroutine
subroutine fortran_tao_scale_plot (plot, y_min_in, y_max_in, axis, include_wall, gang, &
    skip_lat_layout) bind(c)

  use tao_struct, only: tao_plot_struct
  type(c_ptr), value :: plot  ! 0D_NOT_type
  type(tao_plot_struct), pointer :: f_plot
  real(c_double) :: y_min_in  ! 0D_NOT_real
  real(c_double) :: y_max_in  ! 0D_NOT_real
  character(kind=c_char), optional :: axis(*)
  character(len=4096), target :: f_axis
  character(len=4096), pointer :: f_axis_call_ptr
  logical(c_bool), optional :: include_wall  ! 0D_NOT_logical
  logical, target :: f_include_wall
  logical, pointer :: f_include_wall_ptr
  character(kind=c_char), optional :: gang(*)
  character(len=4096), target :: f_gang
  character(len=4096), pointer :: f_gang_call_ptr
  logical(c_bool), optional :: skip_lat_layout  ! 0D_NOT_logical
  logical, target :: f_skip_lat_layout
  logical, pointer :: f_skip_lat_layout_ptr
  call c_f_pointer(plot, f_plot)
  call opt_str_in(axis, f_axis, f_axis_call_ptr, .true.)
  call opt_logical_in(include_wall, f_include_wall, f_include_wall_ptr)
  call opt_str_in(gang, f_gang, f_gang_call_ptr, .true.)
  call opt_logical_in(skip_lat_layout, f_skip_lat_layout, f_skip_lat_layout_ptr)
  call tao_scale_plot(f_plot, y_min_in, y_max_in, f_axis_call_ptr, f_include_wall_ptr, &
      f_gang_call_ptr, f_skip_lat_layout_ptr)

end subroutine
subroutine fortran_tao_scratch_values_calc (ele_ref, ele_start, ele, datum, branch, orbit) &
    bind(c)

  use bmad_struct, only: branch_struct, coord_struct, ele_struct
  use tao_struct, only: tao_data_struct
  type(c_ptr), value :: ele_ref  ! 0D_PTR_type
  type(ele_struct), pointer :: f_ele_ref
  type(c_ptr), value :: ele_start  ! 0D_PTR_type
  type(ele_struct), pointer :: f_ele_start
  type(c_ptr), value :: ele  ! 0D_PTR_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: datum  ! 0D_NOT_type
  type(tao_data_struct), pointer :: f_datum
  type(c_ptr), value :: branch  ! 0D_NOT_type
  type(branch_struct), pointer :: f_branch
  type(array_descriptor_t), intent(in) :: orbit
  type(coord_struct), pointer :: f_orbit(:)
  type(coord_struct), pointer :: f_orbit_ptr(:)
  ! inout: f_ele_ref 0D_PTR_type
  if (.not. c_associated(ele_ref)) return
  call c_f_pointer(ele_ref, f_ele_ref)
  ! inout: f_ele_start 0D_PTR_type
  if (.not. c_associated(ele_start)) return
  call c_f_pointer(ele_start, f_ele_start)
  ! inout: f_ele 0D_PTR_type
  if (.not. c_associated(ele)) return
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(datum, f_datum)
  call c_f_pointer(branch, f_branch)
  !! type array (1D_NOT_type)
  if (c_associated(orbit%data_ptr)) then
    call c_f_pointer(orbit%data_ptr, f_orbit_ptr, [orbit%dims(1)])
    f_orbit(0:) => f_orbit_ptr
  else
    f_orbit => null()
  endif
  call tao_scratch_values_calc(f_ele_ref, f_ele_start, f_ele, f_datum, f_branch, f_orbit)

end subroutine
subroutine fortran_tao_set_beam_cmd (who, value_str, branch_str) bind(c)

  character(kind=c_char) :: who(*)
  character(len=4096), target :: f_who
  character(kind=c_char) :: value_str(*)
  character(len=4096), target :: f_value_str
  character(kind=c_char) :: branch_str(*)
  character(len=4096), target :: f_branch_str
  call to_f_str(who, f_who)
  call to_f_str(value_str, f_value_str)
  call to_f_str(branch_str, f_branch_str)
  call tao_set_beam_cmd(f_who, f_value_str, f_branch_str)

end subroutine
subroutine fortran_tao_set_beam_init_cmd (who, value_str, branch_str) bind(c)

  character(kind=c_char) :: who(*)
  character(len=4096), target :: f_who
  character(kind=c_char) :: value_str(*)
  character(len=4096), target :: f_value_str
  character(kind=c_char) :: branch_str(*)
  character(len=4096), target :: f_branch_str
  call to_f_str(who, f_who)
  call to_f_str(value_str, f_value_str)
  call to_f_str(branch_str, f_branch_str)
  call tao_set_beam_init_cmd(f_who, f_value_str, f_branch_str)

end subroutine
subroutine fortran_tao_set_bmad_com_cmd (who, value_str) bind(c)

  character(kind=c_char) :: who(*)
  character(len=4096), target :: f_who
  character(kind=c_char) :: value_str(*)
  character(len=4096), target :: f_value_str
  call to_f_str(who, f_who)
  call to_f_str(value_str, f_value_str)
  call tao_set_bmad_com_cmd(f_who, f_value_str)

end subroutine
subroutine fortran_tao_set_branch_cmd (branch_str, component_str, value_str) bind(c)

  character(kind=c_char) :: branch_str(*)
  character(len=4096), target :: f_branch_str
  character(kind=c_char) :: component_str(*)
  character(len=4096), target :: f_component_str
  character(kind=c_char) :: value_str(*)
  character(len=4096), target :: f_value_str
  call to_f_str(branch_str, f_branch_str)
  call to_f_str(component_str, f_component_str)
  call to_f_str(value_str, f_value_str)
  call tao_set_branch_cmd(f_branch_str, f_component_str, f_value_str)

end subroutine
subroutine fortran_tao_set_calculate_cmd (switch_) bind(c)

  character(kind=c_char), optional :: switch_(*)
  character(len=4096), target :: f_switch
  character(len=4096), pointer :: f_switch_call_ptr
  call opt_str_in(switch_, f_switch, f_switch_call_ptr, .true.)
  call tao_set_calculate_cmd(f_switch_call_ptr)

end subroutine
subroutine fortran_tao_set_curve_cmd (curve_name, component, value_str) bind(c)

  character(kind=c_char) :: curve_name(*)
  character(len=4096), target :: f_curve_name
  character(kind=c_char) :: component(*)
  character(len=4096), target :: f_component
  character(kind=c_char) :: value_str(*)
  character(len=4096), target :: f_value_str
  call to_f_str(curve_name, f_curve_name)
  call to_f_str(component, f_component)
  call to_f_str(value_str, f_value_str)
  call tao_set_curve_cmd(f_curve_name, f_component, f_value_str)

end subroutine
subroutine fortran_tao_set_curve_invalid (curve, why_invalid, print_err) bind(c)

  use tao_struct, only: tao_curve_struct
  type(c_ptr), value :: curve  ! 0D_NOT_type
  type(tao_curve_struct), pointer :: f_curve
  character(kind=c_char) :: why_invalid(*)
  character(len=4096), target :: f_why_invalid
  logical(c_bool), optional :: print_err  ! 0D_NOT_logical
  logical, target :: f_print_err
  logical, pointer :: f_print_err_ptr
  call c_f_pointer(curve, f_curve)
  call to_f_str(why_invalid, f_why_invalid)
  call opt_logical_in(print_err, f_print_err, f_print_err_ptr)
  call tao_set_curve_invalid(f_curve, f_why_invalid, f_print_err_ptr)

end subroutine
subroutine fortran_tao_set_data_cmd (who_str, value_str, silent) bind(c)

  character(kind=c_char) :: who_str(*)
  character(len=4096), target :: f_who_str
  character(kind=c_char) :: value_str(*)
  character(len=4096), target :: f_value_str
  logical(c_bool), optional :: silent  ! 0D_NOT_logical
  logical, target :: f_silent
  logical, pointer :: f_silent_ptr
  call to_f_str(who_str, f_who_str)
  call to_f_str(value_str, f_value_str)
  call opt_logical_in(silent, f_silent, f_silent_ptr)
  call tao_set_data_cmd(f_who_str, f_value_str, f_silent_ptr)

end subroutine
subroutine fortran_tao_set_data_useit_opt (data) bind(c)

  use tao_struct, only: tao_data_struct
  type(array_descriptor_t), intent(in) :: data
  type(tao_data_struct), pointer :: f_data(:)
  type(tao_data_struct), pointer :: f_data_ptr(:)
  !! type array (1D_NOT_type)
  if (c_associated(data%data_ptr)) then
    call c_f_pointer(data%data_ptr, f_data_ptr, [data%dims(1)])
    f_data => f_data_ptr
  else
    f_data => null()
  endif
  call tao_set_data_useit_opt(f_data)

end subroutine
subroutine fortran_tao_set_default_cmd (who_str, value_str) bind(c)

  character(kind=c_char) :: who_str(*)
  character(len=4096), target :: f_who_str
  character(kind=c_char) :: value_str(*)
  character(len=4096), target :: f_value_str
  call to_f_str(who_str, f_who_str)
  call to_f_str(value_str, f_value_str)
  call tao_set_default_cmd(f_who_str, f_value_str)

end subroutine
subroutine fortran_tao_set_drawing_cmd (drawing, component, value_str) bind(c)

  use tao_struct, only: tao_drawing_struct
  type(c_ptr), value :: drawing  ! 0D_NOT_type
  type(tao_drawing_struct), pointer :: f_drawing
  character(kind=c_char) :: component(*)
  character(len=4096), target :: f_component
  character(kind=c_char) :: value_str(*)
  character(len=4096), target :: f_value_str
  call c_f_pointer(drawing, f_drawing)
  call to_f_str(component, f_component)
  call to_f_str(value_str, f_value_str)
  call tao_set_drawing_cmd(f_drawing, f_component, f_value_str)

end subroutine
subroutine fortran_tao_set_dynamic_aperture_cmd (who, value_str) bind(c)

  character(kind=c_char) :: who(*)
  character(len=4096), target :: f_who
  character(kind=c_char) :: value_str(*)
  character(len=4096), target :: f_value_str
  call to_f_str(who, f_who)
  call to_f_str(value_str, f_value_str)
  call tao_set_dynamic_aperture_cmd(f_who, f_value_str)

end subroutine
subroutine fortran_tao_set_elements_cmd (ele_list, attribute, value, update) bind(c)

  character(kind=c_char) :: ele_list(*)
  character(len=4096), target :: f_ele_list
  character(kind=c_char) :: attribute(*)
  character(len=4096), target :: f_attribute
  character(kind=c_char) :: value(*)
  character(len=4096), target :: f_value
  logical(c_bool) :: update  ! 0D_NOT_logical
  logical :: f_update
  call to_f_str(ele_list, f_ele_list)
  call to_f_str(attribute, f_attribute)
  call to_f_str(value, f_value)
  f_update = update
  call tao_set_elements_cmd(f_ele_list, f_attribute, f_value, f_update)

end subroutine
subroutine fortran_tao_set_flags_for_changed_attribute (u, ele_name, ele_ptr, val_ptr, who) &
    bind(c)

  use tao_struct, only: tao_universe_struct
  use bmad_struct, only: ele_struct
  use sim_utils_struct, only: all_pointer_struct
  type(c_ptr), value :: u  ! 0D_NOT_type
  type(tao_universe_struct), pointer :: f_u
  character(kind=c_char) :: ele_name(*)
  character(len=4096), target :: f_ele_name
  type(c_ptr), value :: ele_ptr  ! 0D_PTR_type
  type(ele_struct), pointer :: f_ele_ptr
  type(c_ptr), value :: val_ptr  ! 0D_NOT_type
  type(all_pointer_struct), pointer :: f_val_ptr
  character(kind=c_char), optional :: who(*)
  character(len=4096), target :: f_who
  character(len=4096), pointer :: f_who_call_ptr
  call c_f_pointer(u, f_u)
  call to_f_str(ele_name, f_ele_name)
  nullify(f_ele_ptr)
  if (c_associated(ele_ptr))   call c_f_pointer(ele_ptr, f_ele_ptr)
  nullify(f_val_ptr)
  if (c_associated(val_ptr))   call c_f_pointer(val_ptr, f_val_ptr)
  call opt_str_in(who, f_who, f_who_call_ptr, .true.)
  call tao_set_flags_for_changed_attribute(f_u, f_ele_name, f_ele_ptr, f_val_ptr, &
      f_who_call_ptr)

end subroutine
subroutine fortran_tao_set_floor_plan_axis_label (graph, axis_in, axis_out, which) bind(c)

  use tao_struct, only: tao_graph_struct
  use quick_plot_struct, only: qp_axis_struct
  type(c_ptr), value :: graph  ! 0D_NOT_type
  type(tao_graph_struct), pointer :: f_graph
  type(c_ptr), value :: axis_in  ! 0D_NOT_type
  type(qp_axis_struct), pointer :: f_axis_in
  type(c_ptr), value :: axis_out  ! 0D_NOT_type
  type(qp_axis_struct), pointer :: f_axis_out
  character(kind=c_char) :: which(*)
  character(len=4096), target :: f_which
  call c_f_pointer(graph, f_graph)
  call c_f_pointer(axis_in, f_axis_in)
  call c_f_pointer(axis_out, f_axis_out)
  call to_f_str(which, f_which)
  call tao_set_floor_plan_axis_label(f_graph, f_axis_in, f_axis_out, f_which)

end subroutine
subroutine fortran_tao_set_geodesic_lm_cmd (who, value_str) bind(c)

  character(kind=c_char) :: who(*)
  character(len=4096), target :: f_who
  character(kind=c_char) :: value_str(*)
  character(len=4096), target :: f_value_str
  call to_f_str(who, f_who)
  call to_f_str(value_str, f_value_str)
  call tao_set_geodesic_lm_cmd(f_who, f_value_str)

end subroutine
subroutine fortran_tao_set_global_cmd (who, value_str) bind(c)

  character(kind=c_char) :: who(*)
  character(len=4096), target :: f_who
  character(kind=c_char) :: value_str(*)
  character(len=4096), target :: f_value_str
  call to_f_str(who, f_who)
  call to_f_str(value_str, f_value_str)
  call tao_set_global_cmd(f_who, f_value_str)

end subroutine
subroutine fortran_tao_set_graph_cmd (graph_name, component, value_str) bind(c)

  character(kind=c_char) :: graph_name(*)
  character(len=4096), target :: f_graph_name
  character(kind=c_char) :: component(*)
  character(len=4096), target :: f_component
  character(kind=c_char) :: value_str(*)
  character(len=4096), target :: f_value_str
  call to_f_str(graph_name, f_graph_name)
  call to_f_str(component, f_component)
  call to_f_str(value_str, f_value_str)
  call tao_set_graph_cmd(f_graph_name, f_component, f_value_str)

end subroutine
subroutine fortran_tao_set_integer_value (var, var_str, value_str, error, min_val, max_val, &
    print_err) bind(c)

  integer(c_int) :: var  ! 0D_NOT_integer
  character(kind=c_char) :: var_str(*)
  character(len=4096), target :: f_var_str
  character(kind=c_char) :: value_str(*)
  character(len=4096), target :: f_value_str
  logical(c_bool) :: error  ! 0D_NOT_logical
  logical :: f_error
  integer(c_int), optional :: min_val  ! 0D_NOT_integer
  integer(c_int), optional :: max_val  ! 0D_NOT_integer
  logical(c_bool), optional :: print_err  ! 0D_NOT_logical
  logical, target :: f_print_err
  logical, pointer :: f_print_err_ptr
  call to_f_str(var_str, f_var_str)
  call to_f_str(value_str, f_value_str)
  call opt_logical_in(print_err, f_print_err, f_print_err_ptr)
  call tao_set_integer_value(var, f_var_str, f_value_str, f_error, min_val, max_val, &
      f_print_err_ptr)

  error = f_error
end subroutine
subroutine fortran_tao_set_invalid (datum, message, why_invalid, exterminate, err_level, &
    print_err) bind(c)

  use tao_struct, only: tao_data_struct
  type(c_ptr), value :: datum  ! 0D_NOT_type
  type(tao_data_struct), pointer :: f_datum
  character(kind=c_char) :: message(*)
  character(len=4096), target :: f_message
  character(kind=c_char), optional :: why_invalid(*)
  character(len=4096), target :: f_why_invalid
  character(len=4096), pointer :: f_why_invalid_call_ptr
  logical(c_bool), optional :: exterminate  ! 0D_NOT_logical
  logical, target :: f_exterminate
  logical, pointer :: f_exterminate_ptr
  integer(c_int), optional :: err_level  ! 0D_NOT_integer
  logical(c_bool), optional :: print_err  ! 0D_NOT_logical
  logical, target :: f_print_err
  logical, pointer :: f_print_err_ptr
  call c_f_pointer(datum, f_datum)
  call to_f_str(message, f_message)
  call opt_str_in(why_invalid, f_why_invalid, f_why_invalid_call_ptr, .false.)
  call opt_logical_in(exterminate, f_exterminate, f_exterminate_ptr)
  call opt_logical_in(print_err, f_print_err, f_print_err_ptr)
  call tao_set_invalid(f_datum, f_message, f_why_invalid_call_ptr, f_exterminate_ptr, &
      err_level, f_print_err_ptr)

  if (present(why_invalid)) call to_c_str(f_why_invalid, why_invalid)
end subroutine
subroutine fortran_tao_set_key_cmd (key_str, cmd_str) bind(c)

  character(kind=c_char) :: key_str(*)
  character(len=4096), target :: f_key_str
  character(kind=c_char) :: cmd_str(*)
  character(len=4096), target :: f_cmd_str
  call to_f_str(key_str, f_key_str)
  call to_f_str(cmd_str, f_cmd_str)
  call tao_set_key_cmd(f_key_str, f_cmd_str)

end subroutine
subroutine fortran_tao_set_lattice_cmd (dest_lat, source_lat) bind(c)

  character(kind=c_char) :: dest_lat(*)
  character(len=4096), target :: f_dest_lat
  character(kind=c_char) :: source_lat(*)
  character(len=4096), target :: f_source_lat
  call to_f_str(dest_lat, f_dest_lat)
  call to_f_str(source_lat, f_source_lat)
  call tao_set_lattice_cmd(f_dest_lat, f_source_lat)

end subroutine
subroutine fortran_tao_set_logical_value (var, var_str, value_str, error) bind(c)

  logical(c_bool) :: var  ! 0D_NOT_logical
  logical :: f_var
  character(kind=c_char) :: var_str(*)
  character(len=4096), target :: f_var_str
  character(kind=c_char) :: value_str(*)
  character(len=4096), target :: f_value_str
  logical(c_bool) :: error  ! 0D_NOT_logical
  logical :: f_error
  call to_f_str(var_str, f_var_str)
  call to_f_str(value_str, f_value_str)
  call tao_set_logical_value(f_var, f_var_str, f_value_str, f_error)

  var = f_var
  error = f_error
end subroutine
subroutine fortran_tao_set_openmp_n_threads (n_threads) bind(c)

  integer(c_int) :: n_threads  ! 0D_NOT_integer
  call tao_set_openmp_n_threads(n_threads)

end subroutine
subroutine fortran_tao_set_opt_vars (var_vec, print_limit_warning) bind(c)

  type(array_descriptor_t), intent(in) :: var_vec
  real(rp), pointer :: f_var_vec(:)
  real(c_double), pointer :: f_var_vec_ptr(:)
  logical(c_bool), optional :: print_limit_warning  ! 0D_NOT_logical
  logical, target :: f_print_limit_warning
  logical, pointer :: f_print_limit_warning_ptr
  !! general array (1D_NOT_real) in
  if (c_associated(var_vec%data_ptr)) then
    call c_f_pointer(var_vec%data_ptr, f_var_vec_ptr, [var_vec%dims(1)])
    f_var_vec => f_var_vec_ptr
  else
    f_var_vec => null()
  endif
  call opt_logical_in(print_limit_warning, f_print_limit_warning, f_print_limit_warning_ptr)
  call tao_set_opt_vars(f_var_vec, f_print_limit_warning_ptr)

end subroutine
subroutine fortran_tao_set_opti_de_param_cmd (who, value_str) bind(c)

  character(kind=c_char) :: who(*)
  character(len=4096), target :: f_who
  character(kind=c_char) :: value_str(*)
  character(len=4096), target :: f_value_str
  call to_f_str(who, f_who)
  call to_f_str(value_str, f_value_str)
  call tao_set_opti_de_param_cmd(f_who, f_value_str)

end subroutine
subroutine fortran_tao_set_particle_start_cmd (who, value_str) bind(c)

  character(kind=c_char) :: who(*)
  character(len=4096), target :: f_who
  character(kind=c_char) :: value_str(*)
  character(len=4096), target :: f_value_str
  call to_f_str(who, f_who)
  call to_f_str(value_str, f_value_str)
  call tao_set_particle_start_cmd(f_who, f_value_str)

end subroutine
subroutine fortran_tao_set_plot_cmd (plot_name, component, value_str) bind(c)

  character(kind=c_char) :: plot_name(*)
  character(len=4096), target :: f_plot_name
  character(kind=c_char) :: component(*)
  character(len=4096), target :: f_component
  character(kind=c_char) :: value_str(*)
  character(len=4096), target :: f_value_str
  call to_f_str(plot_name, f_plot_name)
  call to_f_str(component, f_component)
  call to_f_str(value_str, f_value_str)
  call tao_set_plot_cmd(f_plot_name, f_component, f_value_str)

end subroutine
subroutine fortran_tao_set_plot_page_cmd (component, value_str, value_str2) bind(c)

  character(kind=c_char) :: component(*)
  character(len=4096), target :: f_component
  character(kind=c_char) :: value_str(*)
  character(len=4096), target :: f_value_str
  character(kind=c_char), optional :: value_str2(*)
  character(len=4096), target :: f_value_str2
  character(len=4096), pointer :: f_value_str2_call_ptr
  call to_f_str(component, f_component)
  call to_f_str(value_str, f_value_str)
  call opt_str_in(value_str2, f_value_str2, f_value_str2_call_ptr, .true.)
  call tao_set_plot_page_cmd(f_component, f_value_str, f_value_str2_call_ptr)

end subroutine
subroutine fortran_tao_set_plotting (plot_input, plot_page, use_cmd_line_geom, reverse) bind(c)

  use tao_input_struct, only: tao_plot_page_input
  use tao_struct, only: tao_plot_page_struct
  type(c_ptr), value :: plot_input  ! 0D_NOT_type
  type(tao_plot_page_input), pointer :: f_plot_input
  type(c_ptr), value :: plot_page  ! 0D_NOT_type
  type(tao_plot_page_struct), pointer :: f_plot_page
  logical(c_bool) :: use_cmd_line_geom  ! 0D_NOT_logical
  logical :: f_use_cmd_line_geom
  logical(c_bool), optional :: reverse  ! 0D_NOT_logical
  logical, target :: f_reverse
  logical, pointer :: f_reverse_ptr
  call c_f_pointer(plot_input, f_plot_input)
  call c_f_pointer(plot_page, f_plot_page)
  f_use_cmd_line_geom = use_cmd_line_geom
  call opt_logical_in(reverse, f_reverse, f_reverse_ptr)
  call tao_set_plotting(f_plot_input, f_plot_page, f_use_cmd_line_geom, f_reverse_ptr)

end subroutine
subroutine fortran_tao_set_ptc_com_cmd (who, value_str) bind(c)

  character(kind=c_char) :: who(*)
  character(len=4096), target :: f_who
  character(kind=c_char) :: value_str(*)
  character(len=4096), target :: f_value_str
  call to_f_str(who, f_who)
  call to_f_str(value_str, f_value_str)
  call tao_set_ptc_com_cmd(f_who, f_value_str)

end subroutine
subroutine fortran_tao_set_qp_axis_struct (qp_axis_name, component, qp_axis, value, error, &
    ix_uni) bind(c)

  use quick_plot_struct, only: qp_axis_struct
  character(kind=c_char) :: qp_axis_name(*)
  character(len=4096), target :: f_qp_axis_name
  character(kind=c_char) :: component(*)
  character(len=4096), target :: f_component
  type(c_ptr), value :: qp_axis  ! 0D_NOT_type
  type(qp_axis_struct), pointer :: f_qp_axis
  character(kind=c_char) :: value(*)
  character(len=4096), target :: f_value
  logical(c_bool) :: error  ! 0D_NOT_logical
  logical :: f_error
  integer(c_int) :: ix_uni  ! 0D_NOT_integer
  call to_f_str(qp_axis_name, f_qp_axis_name)
  call to_f_str(component, f_component)
  call c_f_pointer(qp_axis, f_qp_axis)
  call to_f_str(value, f_value)
  call tao_set_qp_axis_struct(f_qp_axis_name, f_component, f_qp_axis, f_value, f_error, ix_uni)

  error = f_error
end subroutine
subroutine fortran_tao_set_qp_point_struct (qp_point_name, component, qp_point, value, error, &
    ix_uni) bind(c)

  use quick_plot_struct, only: qp_point_struct
  character(kind=c_char) :: qp_point_name(*)
  character(len=4096), target :: f_qp_point_name
  character(kind=c_char) :: component(*)
  character(len=4096), target :: f_component
  type(c_ptr), value :: qp_point  ! 0D_NOT_type
  type(qp_point_struct), pointer :: f_qp_point
  character(kind=c_char) :: value(*)
  character(len=4096), target :: f_value
  logical(c_bool) :: error  ! 0D_NOT_logical
  logical :: f_error
  integer(c_int) :: ix_uni  ! 0D_NOT_integer
  call to_f_str(qp_point_name, f_qp_point_name)
  call to_f_str(component, f_component)
  call c_f_pointer(qp_point, f_qp_point)
  call to_f_str(value, f_value)
  call tao_set_qp_point_struct(f_qp_point_name, f_component, f_qp_point, f_value, f_error, &
      ix_uni)

  error = f_error
end subroutine
subroutine fortran_tao_set_qp_rect_struct (qp_rect_name, component, qp_rect, value, error, &
    ix_uni) bind(c)

  use quick_plot_struct, only: qp_rect_struct
  character(kind=c_char) :: qp_rect_name(*)
  character(len=4096), target :: f_qp_rect_name
  character(kind=c_char) :: component(*)
  character(len=4096), target :: f_component
  type(c_ptr), value :: qp_rect  ! 0D_NOT_type
  type(qp_rect_struct), pointer :: f_qp_rect
  character(kind=c_char) :: value(*)
  character(len=4096), target :: f_value
  logical(c_bool) :: error  ! 0D_NOT_logical
  logical :: f_error
  integer(c_int) :: ix_uni  ! 0D_NOT_integer
  call to_f_str(qp_rect_name, f_qp_rect_name)
  call to_f_str(component, f_component)
  call c_f_pointer(qp_rect, f_qp_rect)
  call to_f_str(value, f_value)
  call tao_set_qp_rect_struct(f_qp_rect_name, f_component, f_qp_rect, f_value, f_error, ix_uni)

  error = f_error
end subroutine
subroutine fortran_tao_set_ran_state_cmd (state_string) bind(c)

  character(kind=c_char) :: state_string(*)
  character(len=4096), target :: f_state_string
  call to_f_str(state_string, f_state_string)
  call tao_set_ran_state_cmd(f_state_string)

end subroutine
subroutine fortran_tao_set_real_value (var, var_str, value_str, error, min_val, max_val, &
    dflt_uni) bind(c)

  real(c_double) :: var  ! 0D_NOT_real
  character(kind=c_char) :: var_str(*)
  character(len=4096), target :: f_var_str
  character(kind=c_char) :: value_str(*)
  character(len=4096), target :: f_value_str
  logical(c_bool) :: error  ! 0D_NOT_logical
  logical :: f_error
  real(c_double), optional :: min_val  ! 0D_NOT_real
  real(c_double), optional :: max_val  ! 0D_NOT_real
  integer(c_int), optional :: dflt_uni  ! 0D_NOT_integer
  call to_f_str(var_str, f_var_str)
  call to_f_str(value_str, f_value_str)
  call tao_set_real_value(var, f_var_str, f_value_str, f_error, min_val, max_val, dflt_uni)

  error = f_error
end subroutine
subroutine fortran_tao_set_region_cmd (region_name, component, value_str) bind(c)

  character(kind=c_char) :: region_name(*)
  character(len=4096), target :: f_region_name
  character(kind=c_char) :: component(*)
  character(len=4096), target :: f_component
  character(kind=c_char) :: value_str(*)
  character(len=4096), target :: f_value_str
  call to_f_str(region_name, f_region_name)
  call to_f_str(component, f_component)
  call to_f_str(value_str, f_value_str)
  call tao_set_region_cmd(f_region_name, f_component, f_value_str)

end subroutine
subroutine fortran_tao_set_space_charge_com_cmd (who, value_str) bind(c)

  character(kind=c_char) :: who(*)
  character(len=4096), target :: f_who
  character(kind=c_char) :: value_str(*)
  character(len=4096), target :: f_value_str
  call to_f_str(who, f_who)
  call to_f_str(value_str, f_value_str)
  call tao_set_space_charge_com_cmd(f_who, f_value_str)

end subroutine
subroutine fortran_tao_set_symbolic_number_cmd (sym_str, num_str, val) bind(c)

  character(kind=c_char) :: sym_str(*)
  character(len=4096), target :: f_sym_str
  character(kind=c_char), optional :: num_str(*)
  character(len=4096), target :: f_num_str
  character(len=4096), pointer :: f_num_str_call_ptr
  real(c_double), optional :: val  ! 0D_NOT_real
  call to_f_str(sym_str, f_sym_str)
  call opt_str_in(num_str, f_num_str, f_num_str_call_ptr, .true.)
  call tao_set_symbolic_number_cmd(f_sym_str, f_num_str_call_ptr, val)

end subroutine
subroutine fortran_tao_set_tune_cmd (branch_str, mask_str, print_list, qa_str, qb_str, &
    delta_input) bind(c)

  character(kind=c_char) :: branch_str(*)
  character(len=4096), target :: f_branch_str
  character(kind=c_char) :: mask_str(*)
  character(len=4096), target :: f_mask_str
  logical(c_bool) :: print_list  ! 0D_NOT_logical
  logical :: f_print_list
  character(kind=c_char) :: qa_str(*)
  character(len=4096), target :: f_qa_str
  character(kind=c_char) :: qb_str(*)
  character(len=4096), target :: f_qb_str
  logical(c_bool) :: delta_input  ! 0D_NOT_logical
  logical :: f_delta_input
  call to_f_str(branch_str, f_branch_str)
  call to_f_str(mask_str, f_mask_str)
  f_print_list = print_list
  call to_f_str(qa_str, f_qa_str)
  call to_f_str(qb_str, f_qb_str)
  f_delta_input = delta_input
  call tao_set_tune_cmd(f_branch_str, f_mask_str, f_print_list, f_qa_str, f_qb_str, &
      f_delta_input)

end subroutine
subroutine fortran_tao_set_universe_cmd (uni, who, what) bind(c)

  character(kind=c_char) :: uni(*)
  character(len=4096), target :: f_uni
  character(kind=c_char) :: who(*)
  character(len=4096), target :: f_who
  character(kind=c_char) :: what(*)
  character(len=4096), target :: f_what
  call to_f_str(uni, f_uni)
  call to_f_str(who, f_who)
  call to_f_str(what, f_what)
  call tao_set_universe_cmd(f_uni, f_who, f_what)

end subroutine
subroutine fortran_tao_set_var_cmd (var_str, value_str) bind(c)

  character(kind=c_char) :: var_str(*)
  character(len=4096), target :: f_var_str
  character(kind=c_char) :: value_str(*)
  character(len=4096), target :: f_value_str
  call to_f_str(var_str, f_var_str)
  call to_f_str(value_str, f_value_str)
  call tao_set_var_cmd(f_var_str, f_value_str)

end subroutine
subroutine fortran_tao_set_var_model_value (var, value, print_limit_warning) bind(c)

  use tao_struct, only: tao_var_struct
  type(c_ptr), value :: var  ! 0D_NOT_type
  type(tao_var_struct), pointer :: f_var
  real(c_double) :: value  ! 0D_NOT_real
  logical(c_bool), optional :: print_limit_warning  ! 0D_NOT_logical
  logical, target :: f_print_limit_warning
  logical, pointer :: f_print_limit_warning_ptr
  call c_f_pointer(var, f_var)
  call opt_logical_in(print_limit_warning, f_print_limit_warning, f_print_limit_warning_ptr)
  call tao_set_var_model_value(f_var, value, f_print_limit_warning_ptr)

end subroutine
subroutine fortran_tao_set_var_useit_opt () bind(c)

  call tao_set_var_useit_opt()

end subroutine
subroutine fortran_tao_set_wave_cmd (who, value_str, err) bind(c)

  character(kind=c_char) :: who(*)
  character(len=4096), target :: f_who
  character(kind=c_char) :: value_str(*)
  character(len=4096), target :: f_value_str
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  call to_f_str(who, f_who)
  call to_f_str(value_str, f_value_str)
  call tao_set_wave_cmd(f_who, f_value_str, f_err)

  err = f_err
end subroutine
subroutine fortran_tao_set_z_tune_cmd (branch_str, q_str, delta_input) bind(c)

  character(kind=c_char) :: branch_str(*)
  character(len=4096), target :: f_branch_str
  character(kind=c_char) :: q_str(*)
  character(len=4096), target :: f_q_str
  logical(c_bool) :: delta_input  ! 0D_NOT_logical
  logical :: f_delta_input
  call to_f_str(branch_str, f_branch_str)
  call to_f_str(q_str, f_q_str)
  f_delta_input = delta_input
  call tao_set_z_tune_cmd(f_branch_str, f_q_str, f_delta_input)

end subroutine
subroutine fortran_tao_setup_key_table () bind(c)

  call tao_setup_key_table()

end subroutine
subroutine fortran_tao_shape_init (shape, err, print_err) bind(c)

  use tao_struct, only: tao_ele_shape_struct
  type(c_ptr), value :: shape  ! 0D_NOT_type
  type(tao_ele_shape_struct), pointer :: f_shape
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  logical(c_bool), optional :: print_err  ! 0D_NOT_logical
  logical, target :: f_print_err
  logical, pointer :: f_print_err_ptr
  call c_f_pointer(shape, f_shape)
  call opt_logical_in(print_err, f_print_err, f_print_err_ptr)
  call tao_shape_init(f_shape, f_err, f_print_err_ptr)

  err = f_err
end subroutine
subroutine fortran_tao_show_cmd (what) bind(c)

  character(kind=c_char) :: what(*)
  character(len=4096), target :: f_what
  call to_f_str(what, f_what)
  call tao_show_cmd(f_what)

end subroutine
subroutine fortran_tao_show_constraints (iunit, form) bind(c)

  integer(c_int) :: iunit  ! 0D_NOT_integer
  character(kind=c_char) :: form(*)
  character(len=4096), target :: f_form
  call to_f_str(form, f_form)
  call tao_show_constraints(iunit, f_form)

end subroutine
subroutine fortran_tao_show_this (what, result_id, lines, nl) bind(c)

  character(kind=c_char) :: what(*)
  character(len=4096), target :: f_what
  character(kind=c_char) :: result_id(*)
  character(len=4096), target :: f_result_id
  type(c_ptr), intent(in), value :: lines
  type(character_container_alloc), pointer :: f_lines
  character(200), allocatable :: f_lines_local(:)
  integer(c_int) :: nl  ! 0D_NOT_integer
  call to_f_str(what, f_what)
  nullify(f_lines)
  if (c_associated(lines))   call c_f_pointer(lines, f_lines)
  call tao_show_this(f_what, f_result_id, f_lines_local, nl)

  call to_c_str(f_result_id, result_id)
  !! copy allocatable character result into container
  if (associated(f_lines)) then
    if (allocated(f_lines_local)) then
      if (allocated(f_lines%data)) deallocate(f_lines%data)
      allocate(f_lines%data, source=f_lines_local)
    endif
  endif
end subroutine
subroutine fortran_tao_show_this_capture (what, result_id, lines, nl) bind(c)

  character(kind=c_char) :: what(*)
  character(len=4096), target :: f_what
  character(kind=c_char) :: result_id(*)
  character(len=4096), target :: f_result_id
  type(c_ptr), intent(in), value :: lines
  type(character_container_alloc), pointer :: f_lines
  character(200), allocatable :: f_lines_local(:)
  integer(c_int) :: nl  ! 0D_NOT_integer
  call to_f_str(what, f_what)
  nullify(f_lines)
  if (c_associated(lines))   call c_f_pointer(lines, f_lines)
  call tao_show_this_capture(f_what, f_result_id, f_lines_local, nl)

  call to_c_str(f_result_id, result_id)
  !! copy allocatable character result into container
  if (associated(f_lines)) then
    if (allocated(f_lines_local)) then
      if (allocated(f_lines%data)) deallocate(f_lines%data)
      allocate(f_lines%data, source=f_lines_local)
    endif
  endif
end subroutine
subroutine fortran_tao_single_mode (char_) bind(c)

  character(kind=c_char) :: char_(*)
  character(len=4096), target :: f_char
  call to_f_str(char_, f_char)
  call tao_single_mode(f_char)

end subroutine
subroutine fortran_tao_single_track (tao_lat, calc_ok, ix_branch, print_err) bind(c)

  use tao_struct, only: tao_lattice_struct
  type(c_ptr), value :: tao_lat  ! 0D_NOT_type
  type(tao_lattice_struct), pointer :: f_tao_lat
  logical(c_bool) :: calc_ok  ! 0D_NOT_logical
  logical :: f_calc_ok
  integer(c_int) :: ix_branch  ! 0D_NOT_integer
  logical(c_bool), optional :: print_err  ! 0D_NOT_logical
  logical, target :: f_print_err
  logical, pointer :: f_print_err_ptr
  call c_f_pointer(tao_lat, f_tao_lat)
  call opt_logical_in(print_err, f_print_err, f_print_err_ptr)
  call tao_single_track(f_tao_lat, f_calc_ok, ix_branch, f_print_err_ptr)

  calc_ok = f_calc_ok
end subroutine
subroutine fortran_tao_spin_matrices_calc_needed (data_type, data_source, do_calc) bind(c)

  character(kind=c_char) :: data_type(*)
  character(len=4096), target :: f_data_type
  character(kind=c_char) :: data_source(*)
  character(len=4096), target :: f_data_source
  logical(c_bool) :: do_calc  ! 0D_NOT_logical
  call to_f_str(data_type, f_data_type)
  call to_f_str(data_source, f_data_source)
  do_calc = tao_spin_matrices_calc_needed(f_data_type, f_data_source)

end subroutine
subroutine fortran_tao_spin_tracking_turn_on () bind(c)

  call tao_spin_tracking_turn_on()

end subroutine
subroutine fortran_tao_split_component (comp_str, comp, err) bind(c)

  use tao_struct, only: tao_data_var_component_struct
  character(kind=c_char) :: comp_str(*)
  character(len=4096), target :: f_comp_str
  type(c_ptr), intent(in), value :: comp
  type(tao_data_var_component_struct_container_alloc), pointer :: f_comp
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  call to_f_str(comp_str, f_comp_str)
  nullify(f_comp)
  if (c_associated(comp))   call c_f_pointer(comp, f_comp)
  call tao_split_component(f_comp_str, f_comp%data, f_err)

  err = f_err
end subroutine
subroutine fortran_tao_srdt_calc_needed (data_type, data_source, do_srdt) bind(c)

  character(kind=c_char) :: data_type(*)
  character(len=4096), target :: f_data_type
  character(kind=c_char) :: data_source(*)
  character(len=4096), target :: f_data_source
  integer(c_int) :: do_srdt  ! 0D_NOT_integer
  call to_f_str(data_type, f_data_type)
  call to_f_str(data_source, f_data_source)
  do_srdt = tao_srdt_calc_needed(f_data_type, f_data_source)

end subroutine
subroutine fortran_tao_subin_uni_number (name_in, ix_uni, name_out, ok) bind(c)

  character(kind=c_char) :: name_in(*)
  character(len=4096), target :: f_name_in
  integer(c_int) :: ix_uni  ! 0D_NOT_integer
  character(kind=c_char) :: name_out(*)
  character(len=4096), target :: f_name_out
  logical(c_bool) :: ok  ! 0D_NOT_logical
  call to_f_str(name_in, f_name_in)
  ok = tao_subin_uni_number(f_name_in, ix_uni, f_name_out)

  call to_c_str(f_name_out, name_out)
end subroutine
subroutine fortran_tao_svd_optimizer (abort) bind(c)

  logical(c_bool) :: abort  ! 0D_NOT_logical
  logical :: f_abort
  call tao_svd_optimizer(f_abort)

  abort = f_abort
end subroutine
subroutine fortran_tao_switches_for (context, switches) bind(c)

  character(kind=c_char) :: context(*)
  character(len=4096), target :: f_context
  type(c_ptr), intent(in), value :: switches
  type(character_container_alloc), pointer :: f_switches
  character(28), allocatable :: f_switches_local(:)
  call to_f_str(context, f_context)
  nullify(f_switches)
  if (c_associated(switches))   call c_f_pointer(switches, f_switches)
  f_switches_local = tao_switches_for(f_context)

  !! copy allocatable character result into container
  if (associated(f_switches)) then
    if (allocated(f_switches_local)) then
      if (allocated(f_switches%data)) deallocate(f_switches%data)
      allocate(f_switches%data, source=f_switches_local)
    endif
  endif
end subroutine
subroutine fortran_tao_symbol_import_from_lat (lat) bind(c)

  use bmad_struct, only: lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  call c_f_pointer(lat, f_lat)
  call tao_symbol_import_from_lat(f_lat)

end subroutine
subroutine fortran_tao_taper_cmd (except, uni_names) bind(c)

  character(kind=c_char) :: except(*)
  character(len=4096), target :: f_except
  character(kind=c_char) :: uni_names(*)
  character(len=4096), target :: f_uni_names
  call to_f_str(except, f_except)
  call to_f_str(uni_names, f_uni_names)
  call tao_taper_cmd(f_except, f_uni_names)

end subroutine
subroutine fortran_tao_to_change_number (num_str, n_size, change_number, abs_or_rel, err) &
    bind(c)

  character(kind=c_char) :: num_str(*)
  character(len=4096), target :: f_num_str
  integer(c_int) :: n_size  ! 0D_NOT_integer
  type(c_ptr), intent(in), value :: change_number
  type(real_container_alloc), pointer :: f_change_number
  character(kind=c_char) :: abs_or_rel(*)
  character(len=4096), target :: f_abs_or_rel
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  call to_f_str(num_str, f_num_str)
  nullify(f_change_number)
  if (c_associated(change_number))   call c_f_pointer(change_number, f_change_number)
  call to_f_str(abs_or_rel, f_abs_or_rel)
  f_err = err
  call tao_to_change_number(f_num_str, n_size, f_change_number%data, f_abs_or_rel, f_err)

end subroutine
subroutine fortran_tao_to_int (str, i_int, err) bind(c)

  character(kind=c_char) :: str(*)
  character(len=4096), target :: f_str
  integer(c_int) :: i_int  ! 0D_NOT_integer
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  call to_f_str(str, f_str)
  f_err = err
  call tao_to_int(f_str, i_int, f_err)

end subroutine
subroutine fortran_tao_to_phase_and_coupling_reading (ele, bpm_data, valid_value, why_invalid, &
    datum) bind(c)

  use bmad_struct, only: bpm_phase_coupling_struct, ele_struct
  use tao_struct, only: tao_data_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: bpm_data  ! 0D_NOT_type
  type(bpm_phase_coupling_struct), pointer :: f_bpm_data
  logical(c_bool) :: valid_value  ! 0D_NOT_logical
  logical :: f_valid_value
  character(kind=c_char) :: why_invalid(*)
  character(len=4096), target :: f_why_invalid
  type(c_ptr), value :: datum  ! 0D_NOT_type
  type(tao_data_struct), pointer :: f_datum
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(bpm_data, f_bpm_data)
  call to_f_str(why_invalid, f_why_invalid)
  call c_f_pointer(datum, f_datum)
  call tao_to_phase_and_coupling_reading(f_ele, f_bpm_data, f_valid_value, f_why_invalid, &
      f_datum)

  valid_value = f_valid_value
end subroutine
subroutine fortran_tao_to_real (expression, value, err_flag) bind(c)

  character(kind=c_char) :: expression(*)
  character(len=4096), target :: f_expression
  real(c_double) :: value  ! 0D_NOT_real
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call to_f_str(expression, f_expression)
  call tao_to_real(f_expression, value, f_err_flag)

  err_flag = f_err_flag
end subroutine
subroutine fortran_tao_to_top10 (top10, value, name, c_index, order) bind(c)

  use tao_top10_mod, only: tao_top10_struct
  type(array_descriptor_t), intent(in) :: top10
  type(tao_top10_struct), pointer :: f_top10(:)
  type(tao_top10_struct), pointer :: f_top10_ptr(:)
  real(c_double) :: value  ! 0D_NOT_real
  character(kind=c_char) :: name(*)
  character(len=4096), target :: f_name
  integer(c_int) :: c_index  ! 0D_NOT_integer
  character(kind=c_char) :: order(*)
  character(len=4096), target :: f_order
  !! type array (1D_NOT_type)
  if (c_associated(top10%data_ptr)) then
    call c_f_pointer(top10%data_ptr, f_top10_ptr, [top10%dims(1)])
    f_top10 => f_top10_ptr
  else
    f_top10 => null()
  endif
  call to_f_str(name, f_name)
  call to_f_str(order, f_order)
  call tao_to_top10(f_top10, value, f_name, c_index, f_order)

end subroutine
subroutine fortran_tao_too_many_particles_lost (beam, no_beam) bind(c)

  use bmad_struct, only: beam_struct
  type(c_ptr), value :: beam  ! 0D_NOT_type
  type(beam_struct), pointer :: f_beam
  logical(c_bool) :: no_beam  ! 0D_NOT_logical
  call c_f_pointer(beam, f_beam)
  no_beam = tao_too_many_particles_lost(f_beam)

end subroutine
subroutine fortran_tao_top10_derivative_print () bind(c)

  call tao_top10_derivative_print()

end subroutine
subroutine fortran_tao_top10_merit_categories_print (iunit) bind(c)

  integer(c_int) :: iunit  ! 0D_NOT_integer
  call tao_top10_merit_categories_print(iunit)

end subroutine
subroutine fortran_tao_top_level (command, errcode) bind(c)

  character(kind=c_char), optional :: command(*)
  character(len=4096), target :: f_command
  character(len=4096), pointer :: f_command_call_ptr
  integer(c_int) :: errcode  ! 0D_NOT_integer
  call opt_str_in(command, f_command, f_command_call_ptr, .true.)
  call tao_top_level(f_command_call_ptr, errcode)

end subroutine
subroutine fortran_tao_tracking_ele_index (ele, datum, ix_branch, ix_ele) bind(c)

  use bmad_struct, only: ele_struct
  use tao_struct, only: tao_data_struct
  type(c_ptr), value :: ele  ! 0D_PTR_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: datum  ! 0D_NOT_type
  type(tao_data_struct), pointer :: f_datum
  integer(c_int) :: ix_branch  ! 0D_NOT_integer
  integer(c_int) :: ix_ele  ! 0D_NOT_integer
  ! in: f_ele 0D_PTR_type
  if (.not. c_associated(ele)) return
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(datum, f_datum)
  ix_ele = tao_tracking_ele_index(f_ele, f_datum, ix_branch)

end subroutine
subroutine fortran_tao_turn_on_special_calcs_if_needed_for_plotting () bind(c)

  call tao_turn_on_special_calcs_if_needed_for_plotting()

end subroutine
subroutine fortran_tao_type_expression_tree (tree, indent) bind(c)

  use tao_struct, only: tao_eval_node_struct
  type(c_ptr), value :: tree  ! 0D_NOT_type
  type(tao_eval_node_struct), pointer :: f_tree
  integer(c_int), optional :: indent  ! 0D_NOT_integer
  call c_f_pointer(tree, f_tree)
  call tao_type_expression_tree(f_tree, indent)

end subroutine
subroutine fortran_tao_uni_atsign_index (string, ix_amp) bind(c)

  character(kind=c_char) :: string(*)
  character(len=4096), target :: f_string
  integer(c_int) :: ix_amp  ! 0D_NOT_integer
  call to_f_str(string, f_string)
  ix_amp = tao_uni_atsign_index(f_string)

end subroutine
subroutine fortran_tao_universe_index (i_uni, neg2_to_default, i_this_uni) bind(c)

  integer(c_int) :: i_uni  ! 0D_NOT_integer
  logical(c_bool), optional :: neg2_to_default  ! 0D_NOT_logical
  logical, target :: f_neg2_to_default
  logical, pointer :: f_neg2_to_default_ptr
  integer(c_int) :: i_this_uni  ! 0D_NOT_integer
  call opt_logical_in(neg2_to_default, f_neg2_to_default, f_neg2_to_default_ptr)
  i_this_uni = tao_universe_index(i_uni, f_neg2_to_default_ptr)

end subroutine
subroutine fortran_tao_use_data (action, data_name) bind(c)

  character(kind=c_char) :: action(*)
  character(len=4096), target :: f_action
  character(kind=c_char) :: data_name(*)
  character(len=4096), target :: f_data_name
  call to_f_str(action, f_action)
  call to_f_str(data_name, f_data_name)
  call tao_use_data(f_action, f_data_name)

end subroutine
subroutine fortran_tao_use_var (action, var_name) bind(c)

  character(kind=c_char) :: action(*)
  character(len=4096), target :: f_action
  character(kind=c_char) :: var_name(*)
  character(len=4096), target :: f_var_name
  call to_f_str(action, f_action)
  call to_f_str(var_name, f_var_name)
  call tao_use_var(f_action, f_var_name)

end subroutine
subroutine fortran_tao_user_is_terminating_optimization (is_terminating) bind(c)

  logical(c_bool) :: is_terminating  ! 0D_NOT_logical
  is_terminating = tao_user_is_terminating_optimization()

end subroutine
subroutine fortran_tao_var1_name (var, var1_name) bind(c)

  use tao_struct, only: tao_var_struct
  type(c_ptr), value :: var  ! 0D_NOT_type
  type(tao_var_struct), pointer :: f_var
  character(kind=c_char) :: var1_name(*)
  character(len=4096), target :: f_var1_name
  call c_f_pointer(var, f_var)
  f_var1_name = tao_var1_name(f_var)

  call to_c_str(f_var1_name, var1_name)
end subroutine
subroutine fortran_tao_var_attrib_name (var, var_attrib_name) bind(c)

  use tao_struct, only: tao_var_struct
  type(c_ptr), value :: var  ! 0D_NOT_type
  type(tao_var_struct), pointer :: f_var
  character(kind=c_char) :: var_attrib_name(*)
  character(len=4096), target :: f_var_attrib_name
  call c_f_pointer(var, f_var)
  f_var_attrib_name = tao_var_attrib_name(f_var)

  call to_c_str(f_var_attrib_name, var_attrib_name)
end subroutine
subroutine fortran_tao_var_check (eles, attribute, silent) bind(c)

  use bmad_struct, only: ele_pointer_struct
  type(c_ptr), intent(in), value :: eles
  type(ele_pointer_struct_container_alloc), pointer :: f_eles
  character(kind=c_char) :: attribute(*)
  character(len=4096), target :: f_attribute
  logical(c_bool) :: silent  ! 0D_NOT_logical
  logical :: f_silent
  nullify(f_eles)
  if (c_associated(eles))   call c_f_pointer(eles, f_eles)
  call to_f_str(attribute, f_attribute)
  f_silent = silent
  call tao_var_check(f_eles%data, f_attribute, f_silent)

end subroutine
subroutine fortran_tao_var_repoint () bind(c)

  call tao_var_repoint()

end subroutine
subroutine fortran_tao_var_show_use (v1_var, lines, nl) bind(c)

  use tao_struct, only: tao_v1_var_struct
  type(c_ptr), value :: v1_var  ! 0D_NOT_type
  type(tao_v1_var_struct), pointer :: f_v1_var
  type(c_ptr), intent(in), value :: lines
  type(character_container_alloc), pointer :: f_lines
  character(200), allocatable :: f_lines_local(:)
  integer(c_int), optional :: nl  ! 0D_NOT_integer
  call c_f_pointer(v1_var, f_v1_var)
  nullify(f_lines)
  if (c_associated(lines))   call c_f_pointer(lines, f_lines)
  call tao_var_show_use(f_v1_var, f_lines_local, nl)

  !! copy allocatable character result into container
  if (associated(f_lines)) then
    if (allocated(f_lines_local)) then
      if (allocated(f_lines%data)) deallocate(f_lines%data)
      allocate(f_lines%data, source=f_lines_local)
    endif
  endif
end subroutine
subroutine fortran_tao_var_target_calc () bind(c)

  call tao_var_target_calc()

end subroutine
subroutine fortran_tao_var_useit_plot_calc (graph, var) bind(c)

  use tao_struct, only: tao_graph_struct, tao_var_struct
  type(c_ptr), value :: graph  ! 0D_NOT_type
  type(tao_graph_struct), pointer :: f_graph
  type(array_descriptor_t), intent(in) :: var
  type(tao_var_struct), pointer :: f_var(:)
  type(tao_var_struct), pointer :: f_var_ptr(:)
  call c_f_pointer(graph, f_graph)
  !! type array (1D_NOT_type)
  if (c_associated(var%data_ptr)) then
    call c_f_pointer(var%data_ptr, f_var_ptr, [var%dims(1)])
    f_var => f_var_ptr
  else
    f_var => null()
  endif
  call tao_var_useit_plot_calc(f_graph, f_var)

end subroutine
subroutine fortran_tao_var_write (out_file, show_good_opt_only, tao_format) bind(c)

  character(kind=c_char) :: out_file(*)
  character(len=4096), target :: f_out_file
  logical(c_bool), optional :: show_good_opt_only  ! 0D_NOT_logical
  logical, target :: f_show_good_opt_only
  logical, pointer :: f_show_good_opt_only_ptr
  logical(c_bool), optional :: tao_format  ! 0D_NOT_logical
  logical, target :: f_tao_format
  logical, pointer :: f_tao_format_ptr
  call to_f_str(out_file, f_out_file)
  call opt_logical_in(show_good_opt_only, f_show_good_opt_only, f_show_good_opt_only_ptr)
  call opt_logical_in(tao_format, f_tao_format, f_tao_format_ptr)
  call tao_var_write(f_out_file, f_show_good_opt_only_ptr, f_tao_format_ptr)

end subroutine
subroutine fortran_tao_veto_vars_with_zero_dmodel () bind(c)

  call tao_veto_vars_with_zero_dmodel()

end subroutine
subroutine fortran_tao_wave_analysis (plot) bind(c)

  use tao_struct, only: tao_plot_struct
  type(c_ptr), value :: plot  ! 0D_NOT_type
  type(tao_plot_struct), pointer :: f_plot
  call c_f_pointer(plot, f_plot)
  call tao_wave_analysis(f_plot)

end subroutine
subroutine fortran_tao_wave_cmd (curve_name, plot_place, err_flag) bind(c)

  character(kind=c_char) :: curve_name(*)
  character(len=4096), target :: f_curve_name
  character(kind=c_char) :: plot_place(*)
  character(len=4096), target :: f_plot_place
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call to_f_str(curve_name, f_curve_name)
  call to_f_str(plot_place, f_plot_place)
  f_err_flag = err_flag
  call tao_wave_cmd(f_curve_name, f_plot_place, f_err_flag)

end subroutine
subroutine fortran_tao_wave_fit (curve, ix1, n_dat, coef, rms, f1, f2, f3, f4) bind(c)

  use tao_struct, only: tao_curve_struct
  type(c_ptr), value :: curve  ! 0D_NOT_type
  type(tao_curve_struct), pointer :: f_curve
  integer(c_int) :: ix1  ! 0D_NOT_integer
  integer(c_int) :: n_dat  ! 0D_NOT_integer
  type(array_descriptor_t), intent(in) :: coef
  real(rp), pointer :: f_coef(:)
  real(c_double), pointer :: f_coef_ptr(:)
  type(array_descriptor_t), intent(in) :: rms
  real(rp), pointer :: f_rms(:)
  real(c_double), pointer :: f_rms_ptr(:)
  type(array_descriptor_t), intent(in) :: f1
  real(rp), pointer :: f_f1(:)
  real(c_double), pointer :: f_f1_ptr(:)
  type(array_descriptor_t), intent(in) :: f2
  real(rp), pointer :: f_f2(:)
  real(c_double), pointer :: f_f2_ptr(:)
  type(array_descriptor_t), intent(in) :: f3
  real(rp), pointer :: f_f3(:)
  real(c_double), pointer :: f_f3_ptr(:)
  type(array_descriptor_t), intent(in) :: f4
  real(rp), pointer :: f_f4(:)
  real(c_double), pointer :: f_f4_ptr(:)
  call c_f_pointer(curve, f_curve)
  !! general array (1D_NOT_real) inout
  if (c_associated(coef%data_ptr)) then
    call c_f_pointer(coef%data_ptr, f_coef_ptr, [coef%dims(1)])
    f_coef => f_coef_ptr
  else
    f_coef => null()
  endif
  !! general array (1D_NOT_real) inout
  if (c_associated(rms%data_ptr)) then
    call c_f_pointer(rms%data_ptr, f_rms_ptr, [rms%dims(1)])
    f_rms => f_rms_ptr
  else
    f_rms => null()
  endif
  !! general array (1D_NOT_real) in
  if (c_associated(f1%data_ptr)) then
    call c_f_pointer(f1%data_ptr, f_f1_ptr, [f1%dims(1)])
    f_f1 => f_f1_ptr
  else
    f_f1 => null()
  endif
  !! general array (1D_NOT_real) in
  if (c_associated(f2%data_ptr)) then
    call c_f_pointer(f2%data_ptr, f_f2_ptr, [f2%dims(1)])
    f_f2 => f_f2_ptr
  else
    f_f2 => null()
  endif
  !! general array (1D_NOT_real) in
  if (c_associated(f3%data_ptr)) then
    call c_f_pointer(f3%data_ptr, f_f3_ptr, [f3%dims(1)])
    f_f3 => f_f3_ptr
  else
    f_f3 => null()
  endif
  !! general array (1D_NOT_real) in
  if (c_associated(f4%data_ptr)) then
    call c_f_pointer(f4%data_ptr, f_f4_ptr, [f4%dims(1)])
    f_f4 => f_f4_ptr
  else
    f_f4 => null()
  endif
  call tao_wave_fit(f_curve, ix1, n_dat, f_coef, f_rms, f_f1, f_f2, f_f3, f_f4)

end subroutine
subroutine fortran_tao_write_cmd (what) bind(c)

  character(kind=c_char) :: what(*)
  character(len=4096), target :: f_what
  call to_f_str(what, f_what)
  call tao_write_cmd(f_what)

end subroutine
subroutine fortran_tao_write_lines (iunit, line) bind(c)

  integer(c_int) :: iunit  ! 0D_NOT_integer
  type(c_ptr), intent(in), value :: line
  type(character_container_alloc), pointer :: f_line
  character(200), allocatable :: f_line_local(:)
  nullify(f_line)
  if (c_associated(line))   call c_f_pointer(line, f_line)
  if (associated(f_line)) then
    if (allocated(f_line%data)) then
      allocate(f_line_local, mold=f_line%data)
      f_line_local = f_line%data
    endif
  endif
  call tao_write_lines(iunit, f_line_local)

  !! copy allocatable character result into container
  if (associated(f_line)) then
    if (allocated(f_line_local)) then
      if (allocated(f_line%data)) deallocate(f_line%data)
      allocate(f_line%data, source=f_line_local)
    endif
  endif
end subroutine
subroutine fortran_tao_x_axis_cmd (where, what) bind(c)

  character(kind=c_char) :: where(*)
  character(len=4096), target :: f_where
  character(kind=c_char) :: what(*)
  character(len=4096), target :: f_what
  call to_f_str(where, f_where)
  call to_f_str(what, f_what)
  call tao_x_axis_cmd(f_where, f_what)

end subroutine
subroutine fortran_tao_x_scale_cmd (where, x_min_in, x_max_in, err, include_wall, gang, exact, &
    turn_autoscale_off) bind(c)

  character(kind=c_char) :: where(*)
  character(len=4096), target :: f_where
  real(c_double) :: x_min_in  ! 0D_NOT_real
  real(c_double) :: x_max_in  ! 0D_NOT_real
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  logical(c_bool), optional :: include_wall  ! 0D_NOT_logical
  logical, target :: f_include_wall
  logical, pointer :: f_include_wall_ptr
  character(kind=c_char), optional :: gang(*)
  character(len=4096), target :: f_gang
  character(len=4096), pointer :: f_gang_call_ptr
  logical(c_bool), optional :: exact  ! 0D_NOT_logical
  logical, target :: f_exact
  logical, pointer :: f_exact_ptr
  logical(c_bool), optional :: turn_autoscale_off  ! 0D_NOT_logical
  logical, target :: f_turn_autoscale_off
  logical, pointer :: f_turn_autoscale_off_ptr
  call to_f_str(where, f_where)
  call opt_logical_in(include_wall, f_include_wall, f_include_wall_ptr)
  call opt_str_in(gang, f_gang, f_gang_call_ptr, .true.)
  call opt_logical_in(exact, f_exact, f_exact_ptr)
  call opt_logical_in(turn_autoscale_off, f_turn_autoscale_off, f_turn_autoscale_off_ptr)
  call tao_x_scale_cmd(f_where, x_min_in, x_max_in, f_err, f_include_wall_ptr, f_gang_call_ptr, &
      f_exact_ptr, f_turn_autoscale_off_ptr)

  err = f_err
end subroutine
subroutine fortran_tao_x_scale_graph (graph, x_min, x_max, include_wall, have_scaled) bind(c)

  use tao_struct, only: tao_graph_struct
  type(c_ptr), value :: graph  ! 0D_NOT_type
  type(tao_graph_struct), pointer :: f_graph
  real(c_double) :: x_min  ! 0D_NOT_real
  real(c_double) :: x_max  ! 0D_NOT_real
  logical(c_bool), optional :: include_wall  ! 0D_NOT_logical
  logical, target :: f_include_wall
  logical, pointer :: f_include_wall_ptr
  logical(c_bool), optional :: have_scaled  ! 0D_NOT_logical
  logical, target :: f_have_scaled
  logical, pointer :: f_have_scaled_ptr
  call c_f_pointer(graph, f_graph)
  call opt_logical_in(include_wall, f_include_wall, f_include_wall_ptr)
  call opt_logical_in(have_scaled, f_have_scaled, f_have_scaled_ptr)
  call tao_x_scale_graph(f_graph, x_min, x_max, f_include_wall_ptr, f_have_scaled_ptr)

end subroutine
subroutine fortran_tao_x_scale_plot (plot, x_min_in, x_max_in, include_wall, gang, have_scaled) &
    bind(c)

  use tao_struct, only: tao_plot_struct
  type(c_ptr), value :: plot  ! 0D_NOT_type
  type(tao_plot_struct), pointer :: f_plot
  real(c_double) :: x_min_in  ! 0D_NOT_real
  real(c_double) :: x_max_in  ! 0D_NOT_real
  logical(c_bool), optional :: include_wall  ! 0D_NOT_logical
  logical, target :: f_include_wall
  logical, pointer :: f_include_wall_ptr
  character(kind=c_char), optional :: gang(*)
  character(len=4096), target :: f_gang
  character(len=4096), pointer :: f_gang_call_ptr
  logical(c_bool) :: have_scaled  ! 0D_NOT_logical
  logical :: f_have_scaled
  call c_f_pointer(plot, f_plot)
  call opt_logical_in(include_wall, f_include_wall, f_include_wall_ptr)
  call opt_str_in(gang, f_gang, f_gang_call_ptr, .true.)
  call tao_x_scale_plot(f_plot, x_min_in, x_max_in, f_include_wall_ptr, f_gang_call_ptr, &
      f_have_scaled)

  have_scaled = f_have_scaled
end subroutine

end module cppbmad_tao_routines
