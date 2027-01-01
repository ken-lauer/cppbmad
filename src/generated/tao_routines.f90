module cppbmad_tao_routines

use bmad_interface
use bmad_struct
use fortran_cpp_utils
use precision_def ! , only: global_com, rp

use bmad_struct_proxy_mod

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

contains

! shorthand for c_associated since we're going to use it a lot here
elemental function assc(ptr) result(associated)
  type(c_ptr), intent(in) :: ptr
  logical :: associated
  
  associated = c_associated(ptr)
end function assc

subroutine fortran_deallocate_node_components (node) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_eval_node_struct
  implicit none
  ! ** Inout parameters **
  type(c_ptr), value :: node  ! 0D_NOT_type
  type(tao_eval_node_struct), pointer :: f_node
  ! ** End of parameters **
  ! inout: f_node 0D_NOT_type
  if (.not. c_associated(node)) return
  call c_f_pointer(node, f_node)
  call deallocate_node_components(f_node)

end subroutine
subroutine fortran_integrate_max (ix_start, ix_ele, datum_value, ix_m, branch, vec, datum) &
    bind(c)

  use array_desc_mod
  use bmad_struct, only: branch_struct
  use tao_struct, only: tao_data_struct
  implicit none
  ! ** In parameters **
  integer(c_int) :: ix_start  ! 0D_NOT_integer
  integer :: f_ix_start
  integer(c_int) :: ix_ele  ! 0D_NOT_integer
  integer :: f_ix_ele
  real(c_double) :: datum_value  ! 0D_NOT_real
  real(rp) :: f_datum_value
  integer(c_int) :: ix_m  ! 0D_NOT_integer
  integer :: f_ix_m
  ! ** Inout parameters **
  type(c_ptr), value :: branch  ! 0D_NOT_type
  type(branch_struct), pointer :: f_branch
  type(array_descriptor_t), intent(in) :: vec
  real(rp), pointer :: f_vec(:)
  real(c_double), pointer :: f_vec_ptr(:)
  type(c_ptr), value :: datum  ! 0D_NOT_type
  type(tao_data_struct), pointer :: f_datum
  ! ** End of parameters **
  ! in: f_ix_start 0D_NOT_integer
  f_ix_start = ix_start
  ! in: f_ix_ele 0D_NOT_integer
  f_ix_ele = ix_ele
  ! in: f_datum_value 0D_NOT_real
  f_datum_value = datum_value
  ! in: f_ix_m 0D_NOT_integer
  f_ix_m = ix_m
  ! inout: f_branch 0D_NOT_type
  if (.not. c_associated(branch)) return
  call c_f_pointer(branch, f_branch)
  !! general array (1D_NOT_real) inout
  if (c_associated(vec%data_ptr)) then
    call c_f_pointer(vec%data_ptr, f_vec_ptr, [vec%dims(1)])
    f_vec(0:) => f_vec_ptr
  else
    f_vec => null()
  endif
  ! inout: f_datum 0D_NOT_type
  if (.not. c_associated(datum)) return
  call c_f_pointer(datum, f_datum)
  call integrate_max(f_ix_start, f_ix_ele, f_datum_value, f_ix_m, f_branch, f_vec(0:), f_datum)

end subroutine
subroutine fortran_integrate_min (ix_start, ix_ele, datum_value, ix_m, branch, vec, datum) &
    bind(c)

  use array_desc_mod
  use bmad_struct, only: branch_struct
  use tao_struct, only: tao_data_struct
  implicit none
  ! ** In parameters **
  integer(c_int) :: ix_start  ! 0D_NOT_integer
  integer :: f_ix_start
  integer(c_int) :: ix_ele  ! 0D_NOT_integer
  integer :: f_ix_ele
  real(c_double) :: datum_value  ! 0D_NOT_real
  real(rp) :: f_datum_value
  integer(c_int) :: ix_m  ! 0D_NOT_integer
  integer :: f_ix_m
  ! ** Inout parameters **
  type(c_ptr), value :: branch  ! 0D_NOT_type
  type(branch_struct), pointer :: f_branch
  type(array_descriptor_t), intent(in) :: vec
  real(rp), pointer :: f_vec(:)
  real(c_double), pointer :: f_vec_ptr(:)
  type(c_ptr), value :: datum  ! 0D_NOT_type
  type(tao_data_struct), pointer :: f_datum
  ! ** End of parameters **
  ! in: f_ix_start 0D_NOT_integer
  f_ix_start = ix_start
  ! in: f_ix_ele 0D_NOT_integer
  f_ix_ele = ix_ele
  ! in: f_datum_value 0D_NOT_real
  f_datum_value = datum_value
  ! in: f_ix_m 0D_NOT_integer
  f_ix_m = ix_m
  ! inout: f_branch 0D_NOT_type
  if (.not. c_associated(branch)) return
  call c_f_pointer(branch, f_branch)
  !! general array (1D_NOT_real) inout
  if (c_associated(vec%data_ptr)) then
    call c_f_pointer(vec%data_ptr, f_vec_ptr, [vec%dims(1)])
    f_vec(0:) => f_vec_ptr
  else
    f_vec => null()
  endif
  ! inout: f_datum 0D_NOT_type
  if (.not. c_associated(datum)) return
  call c_f_pointer(datum, f_datum)
  call integrate_min(f_ix_start, f_ix_ele, f_datum_value, f_ix_m, f_branch, f_vec(0:), f_datum)

end subroutine
subroutine fortran_tao_abort_command_file (force_abort) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: force_abort  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_force_abort
  logical, target :: f_force_abort_native
  logical, pointer :: f_force_abort_native_ptr
  logical(c_bool), pointer :: f_force_abort_ptr
  ! ** End of parameters **
  ! in: f_force_abort 0D_NOT_logical
  if (c_associated(force_abort)) then
    call c_f_pointer(force_abort, f_force_abort_ptr)
    f_force_abort_native = f_force_abort_ptr
    f_force_abort_native_ptr => f_force_abort_native
  else
    f_force_abort_native_ptr => null()
  endif
  call tao_abort_command_file(f_force_abort_native_ptr)

end subroutine
subroutine fortran_tao_add_to_normal_mode_h_array (h_str, h_array) bind(c)

  use array_desc_mod
  use bmad_struct, only: resonance_h_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: h_str
  character(len=4096), target :: f_h_str
  character(kind=c_char), pointer :: f_h_str_ptr(:)
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: h_array
  type(resonance_h_struct_container_alloc), pointer :: f_h_array
  ! ** End of parameters **
  ! in: f_h_str 0D_NOT_character
  if (.not. c_associated(h_str)) return
  call c_f_pointer(h_str, f_h_str_ptr, [huge(0)])
  call to_f_str(f_h_str_ptr, f_h_str)
  !! container type array (1D_ALLOC_type)
  nullify(f_h_array)
  if (c_associated(h_array))   call c_f_pointer(h_array, f_h_array)
  call tao_add_to_normal_mode_h_array(f_h_str, f_h_array%data)

end subroutine
subroutine fortran_tao_alias_cmd (alias, string) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: alias
  character(len=4096), target :: f_alias
  character(kind=c_char), pointer :: f_alias_ptr(:)
  type(c_ptr), intent(in), value :: string
  character(len=4096), target :: f_string
  character(kind=c_char), pointer :: f_string_ptr(:)
  ! ** End of parameters **
  ! in: f_alias 0D_NOT_character
  if (.not. c_associated(alias)) return
  call c_f_pointer(alias, f_alias_ptr, [huge(0)])
  call to_f_str(f_alias_ptr, f_alias)
  ! in: f_string 0D_NOT_character
  if (.not. c_associated(string)) return
  call c_f_pointer(string, f_string_ptr, [huge(0)])
  call to_f_str(f_string_ptr, f_string)
  call tao_alias_cmd(f_alias, f_string)

end subroutine
subroutine fortran_tao_allocate_data_array (u, n_data, exact) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_universe_struct
  implicit none
  ! ** In parameters **
  integer(c_int) :: n_data  ! 0D_NOT_integer
  integer :: f_n_data
  type(c_ptr), intent(in), value :: exact  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_exact
  logical, target :: f_exact_native
  logical, pointer :: f_exact_native_ptr
  logical(c_bool), pointer :: f_exact_ptr
  ! ** Inout parameters **
  type(c_ptr), value :: u  ! 0D_NOT_type
  type(tao_universe_struct), pointer :: f_u
  ! ** End of parameters **
  ! inout: f_u 0D_NOT_type
  if (.not. c_associated(u)) return
  call c_f_pointer(u, f_u)
  ! in: f_n_data 0D_NOT_integer
  f_n_data = n_data
  ! in: f_exact 0D_NOT_logical
  if (c_associated(exact)) then
    call c_f_pointer(exact, f_exact_ptr)
    f_exact_native = f_exact_ptr
    f_exact_native_ptr => f_exact_native
  else
    f_exact_native_ptr => null()
  endif
  call tao_allocate_data_array(f_u, f_n_data, f_exact_native_ptr)

end subroutine
subroutine fortran_tao_allocate_v1_var (n_v1, save_old) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  integer(c_int) :: n_v1  ! 0D_NOT_integer
  integer :: f_n_v1
  logical(c_bool) :: save_old  ! 0D_NOT_logical
  logical :: f_save_old
  ! ** End of parameters **
  ! in: f_n_v1 0D_NOT_integer
  f_n_v1 = n_v1
  ! in: f_save_old 0D_NOT_logical
  f_save_old = save_old
  call tao_allocate_v1_var(f_n_v1, f_save_old)

end subroutine
subroutine fortran_tao_allocate_var_array (n_var, default_good_user) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  integer(c_int) :: n_var  ! 0D_NOT_integer
  integer :: f_n_var
  logical(c_bool) :: default_good_user  ! 0D_NOT_logical
  logical :: f_default_good_user
  ! ** End of parameters **
  ! in: f_n_var 0D_NOT_integer
  f_n_var = n_var
  ! in: f_default_good_user 0D_NOT_logical
  f_default_good_user = default_good_user
  call tao_allocate_var_array(f_n_var, f_default_good_user)

end subroutine
subroutine fortran_tao_beam_emit_calc (plane, emit_type, ele, bunch_params, emit) bind(c)

  use array_desc_mod
  use bmad_struct, only: bunch_params_struct, ele_struct
  implicit none
  ! ** In parameters **
  integer(c_int) :: plane  ! 0D_NOT_integer
  integer :: f_plane
  integer(c_int) :: emit_type  ! 0D_NOT_integer
  integer :: f_emit_type
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: bunch_params  ! 0D_NOT_type
  type(bunch_params_struct), pointer :: f_bunch_params
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: emit  ! 0D_NOT_real
  real(rp) :: f_emit
  real(c_double), pointer :: f_emit_ptr
  ! ** End of parameters **
  ! in: f_plane 0D_NOT_integer
  f_plane = plane
  ! in: f_emit_type 0D_NOT_integer
  f_emit_type = emit_type
  ! in: f_ele 0D_NOT_type
  if (.not. c_associated(ele)) return
  call c_f_pointer(ele, f_ele)
  ! in: f_bunch_params 0D_NOT_type
  if (.not. c_associated(bunch_params)) return
  call c_f_pointer(bunch_params, f_bunch_params)
  f_emit = tao_beam_emit_calc(f_plane, f_emit_type, f_ele, f_bunch_params)

  ! out: f_emit 0D_NOT_real
  call c_f_pointer(emit, f_emit_ptr)
  f_emit_ptr = f_emit
end subroutine
subroutine fortran_tao_beam_track (u, tao_lat, ix_branch, beam, calc_ok) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_lattice_struct, tao_universe_struct
  use bmad_struct, only: beam_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), value :: u  ! 0D_NOT_type
  type(tao_universe_struct), pointer :: f_u
  type(c_ptr), value :: tao_lat  ! 0D_NOT_type
  type(tao_lattice_struct), pointer :: f_tao_lat
  integer(c_int) :: ix_branch  ! 0D_NOT_integer
  integer :: f_ix_branch
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: calc_ok  ! 0D_NOT_logical
  logical :: f_calc_ok
  logical(c_bool), pointer :: f_calc_ok_ptr
  ! ** Inout parameters **
  type(c_ptr), value :: beam  ! 0D_NOT_type
  type(beam_struct), pointer :: f_beam
  ! ** End of parameters **
  ! in: f_u 0D_NOT_type
  if (.not. c_associated(u)) return
  call c_f_pointer(u, f_u)
  ! in: f_tao_lat 0D_NOT_type
  if (.not. c_associated(tao_lat)) return
  call c_f_pointer(tao_lat, f_tao_lat)
  ! in: f_ix_branch 0D_NOT_integer
  f_ix_branch = ix_branch
  ! inout: f_beam 0D_NOT_type
  if (.not. c_associated(beam)) return
  call c_f_pointer(beam, f_beam)
  call tao_beam_track(f_u, f_tao_lat, f_ix_branch, f_beam, f_calc_ok)

  ! out: f_calc_ok 0D_NOT_logical
  call c_f_pointer(calc_ok, f_calc_ok_ptr)
  f_calc_ok_ptr = f_calc_ok
end subroutine
subroutine fortran_tao_beam_track_endpoint (ele_id, lat, branch_str, where, u, ele) bind(c)

  use array_desc_mod
  use bmad_struct, only: ele_struct, lat_struct
  use tao_struct, only: tao_universe_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: ele_id
  character(len=4096), target :: f_ele_id
  character(kind=c_char), pointer :: f_ele_id_ptr(:)
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  type(c_ptr), intent(in), value :: branch_str
  character(len=4096), target :: f_branch_str
  character(kind=c_char), pointer :: f_branch_str_ptr(:)
  type(c_ptr), intent(in), value :: where
  character(len=4096), target :: f_where
  character(kind=c_char), pointer :: f_where_ptr(:)
  type(c_ptr), value :: u  ! 0D_NOT_type
  type(tao_universe_struct), pointer :: f_u
  ! ** Out parameters **
  type(c_ptr) :: ele  ! 0D_PTR_type
  type(ele_struct), pointer :: f_ele
  ! ** End of parameters **
  ! in: f_ele_id 0D_NOT_character
  if (.not. c_associated(ele_id)) return
  call c_f_pointer(ele_id, f_ele_id_ptr, [huge(0)])
  call to_f_str(f_ele_id_ptr, f_ele_id)
  ! in: f_lat 0D_NOT_type
  if (.not. c_associated(lat)) return
  call c_f_pointer(lat, f_lat)
  ! in: f_branch_str 0D_NOT_character
  if (.not. c_associated(branch_str)) return
  call c_f_pointer(branch_str, f_branch_str_ptr, [huge(0)])
  call to_f_str(f_branch_str_ptr, f_branch_str)
  ! in: f_where 0D_NOT_character
  if (.not. c_associated(where)) return
  call c_f_pointer(where, f_where_ptr, [huge(0)])
  call to_f_str(f_where_ptr, f_where)
  ! in: f_u 0D_NOT_type
  if (.not. c_associated(u)) return
  call c_f_pointer(u, f_u)
  ! out: f_ele 0D_PTR_type
  nullify(f_ele)
  if (c_associated(ele))   call c_f_pointer(ele, f_ele)
  f_ele => tao_beam_track_endpoint(f_ele_id, f_lat, f_branch_str, f_where, f_u)

  ! out: f_ele 0D_PTR_type
  ele = c_loc(f_ele)
end subroutine
subroutine fortran_tao_branch_index (ix_branch, ix_this) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  integer(c_int) :: ix_branch  ! 0D_NOT_integer
  integer :: f_ix_branch
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: ix_this  ! 0D_NOT_integer
  integer :: f_ix_this
  integer(c_int), pointer :: f_ix_this_ptr
  ! ** End of parameters **
  ! in: f_ix_branch 0D_NOT_integer
  f_ix_branch = ix_branch
  f_ix_this = tao_branch_index(f_ix_branch)

  ! out: f_ix_this 0D_NOT_integer
  call c_f_pointer(ix_this, f_ix_this_ptr)
  f_ix_this_ptr = f_ix_this
end subroutine
subroutine fortran_tao_calc_data_at_s_pts (tao_lat, curve, comp_sign, good) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_curve_struct, tao_lattice_struct
  implicit none
  ! ** In parameters **
  real(c_double) :: comp_sign  ! 0D_NOT_real
  real(rp) :: f_comp_sign
  ! ** Inout parameters **
  type(c_ptr), value :: tao_lat  ! 0D_NOT_type
  type(tao_lattice_struct), pointer :: f_tao_lat
  type(c_ptr), value :: curve  ! 0D_NOT_type
  type(tao_curve_struct), pointer :: f_curve
  type(c_ptr), intent(in), value :: good
  type(logical_container_alloc), pointer :: f_good
  ! ** End of parameters **
  ! inout: f_tao_lat 0D_NOT_type
  if (.not. c_associated(tao_lat)) return
  call c_f_pointer(tao_lat, f_tao_lat)
  ! inout: f_curve 0D_NOT_type
  if (.not. c_associated(curve)) return
  call c_f_pointer(curve, f_curve)
  ! in: f_comp_sign 0D_NOT_real
  f_comp_sign = comp_sign
  !! container general array (1D_ALLOC_logical)
  nullify(f_good)
  if (c_associated(good))   call c_f_pointer(good, f_good)
  call tao_calc_data_at_s_pts(f_tao_lat, f_curve, f_comp_sign, f_good%data)

end subroutine
subroutine fortran_tao_call_cmd (file_name, cmd_arg) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: file_name
  character(len=4096), target :: f_file_name
  character(kind=c_char), pointer :: f_file_name_ptr(:)
  type(c_ptr), intent(in), value :: cmd_arg
  type(character_container_alloc), pointer :: f_cmd_arg
  character(200), allocatable :: f_cmd_arg_local(:)
  ! ** End of parameters **
  ! in: f_file_name 0D_NOT_character
  if (.not. c_associated(file_name)) return
  call c_f_pointer(file_name, f_file_name_ptr, [huge(0)])
  call to_f_str(f_file_name_ptr, f_file_name)
  !! container character array (1D_NOT_character)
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

  use array_desc_mod
  use tao_struct, only: tao_plot_struct
  implicit none
  ! ** Inout parameters **
  type(c_ptr), value :: plot  ! 0D_NOT_type
  type(tao_plot_struct), pointer :: f_plot
  ! ** End of parameters **
  ! inout: f_plot 0D_NOT_type
  if (.not. c_associated(plot)) return
  call c_f_pointer(plot, f_plot)
  call tao_cbar_wave_anal(f_plot)

end subroutine
subroutine fortran_tao_change_ele (ele_name, attrib_name, num_str, update, err_flag) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: ele_name
  character(len=4096), target :: f_ele_name
  character(kind=c_char), pointer :: f_ele_name_ptr(:)
  type(c_ptr), intent(in), value :: attrib_name
  character(len=4096), target :: f_attrib_name
  character(kind=c_char), pointer :: f_attrib_name_ptr(:)
  type(c_ptr), intent(in), value :: num_str
  character(len=4096), target :: f_num_str
  character(kind=c_char), pointer :: f_num_str_ptr(:)
  logical(c_bool) :: update  ! 0D_NOT_logical
  logical :: f_update
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  logical(c_bool), pointer :: f_err_flag_ptr
  ! ** End of parameters **
  ! in: f_ele_name 0D_NOT_character
  if (.not. c_associated(ele_name)) then
    call c_f_pointer(err_flag, f_err_flag_ptr)
    f_err_flag_ptr = .true.
    return
  endif
  call c_f_pointer(ele_name, f_ele_name_ptr, [huge(0)])
  call to_f_str(f_ele_name_ptr, f_ele_name)
  ! in: f_attrib_name 0D_NOT_character
  if (.not. c_associated(attrib_name)) then
    call c_f_pointer(err_flag, f_err_flag_ptr)
    f_err_flag_ptr = .true.
    return
  endif
  call c_f_pointer(attrib_name, f_attrib_name_ptr, [huge(0)])
  call to_f_str(f_attrib_name_ptr, f_attrib_name)
  ! in: f_num_str 0D_NOT_character
  if (.not. c_associated(num_str)) then
    call c_f_pointer(err_flag, f_err_flag_ptr)
    f_err_flag_ptr = .true.
    return
  endif
  call c_f_pointer(num_str, f_num_str_ptr, [huge(0)])
  call to_f_str(f_num_str_ptr, f_num_str)
  ! in: f_update 0D_NOT_logical
  f_update = update
  call tao_change_ele(f_ele_name, f_attrib_name, f_num_str, f_update, f_err_flag)

  ! out: f_err_flag 0D_NOT_logical
  call c_f_pointer(err_flag, f_err_flag_ptr)
  f_err_flag_ptr = f_err_flag
end subroutine
subroutine fortran_tao_change_tune (branch_str, mask_str, print_list, dqa_str, dqb_str, &
    err_flag) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: branch_str
  character(len=4096), target :: f_branch_str
  character(kind=c_char), pointer :: f_branch_str_ptr(:)
  type(c_ptr), intent(in), value :: mask_str
  character(len=4096), target :: f_mask_str
  character(kind=c_char), pointer :: f_mask_str_ptr(:)
  logical(c_bool) :: print_list  ! 0D_NOT_logical
  logical :: f_print_list
  type(c_ptr), intent(in), value :: dqa_str
  character(len=4096), target :: f_dqa_str
  character(kind=c_char), pointer :: f_dqa_str_ptr(:)
  type(c_ptr), intent(in), value :: dqb_str
  character(len=4096), target :: f_dqb_str
  character(kind=c_char), pointer :: f_dqb_str_ptr(:)
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  logical(c_bool), pointer :: f_err_flag_ptr
  ! ** End of parameters **
  ! in: f_branch_str 0D_NOT_character
  if (.not. c_associated(branch_str)) then
    call c_f_pointer(err_flag, f_err_flag_ptr)
    f_err_flag_ptr = .true.
    return
  endif
  call c_f_pointer(branch_str, f_branch_str_ptr, [huge(0)])
  call to_f_str(f_branch_str_ptr, f_branch_str)
  ! in: f_mask_str 0D_NOT_character
  if (.not. c_associated(mask_str)) then
    call c_f_pointer(err_flag, f_err_flag_ptr)
    f_err_flag_ptr = .true.
    return
  endif
  call c_f_pointer(mask_str, f_mask_str_ptr, [huge(0)])
  call to_f_str(f_mask_str_ptr, f_mask_str)
  ! in: f_print_list 0D_NOT_logical
  f_print_list = print_list
  ! in: f_dqa_str 0D_NOT_character
  if (.not. c_associated(dqa_str)) then
    call c_f_pointer(err_flag, f_err_flag_ptr)
    f_err_flag_ptr = .true.
    return
  endif
  call c_f_pointer(dqa_str, f_dqa_str_ptr, [huge(0)])
  call to_f_str(f_dqa_str_ptr, f_dqa_str)
  ! in: f_dqb_str 0D_NOT_character
  if (.not. c_associated(dqb_str)) then
    call c_f_pointer(err_flag, f_err_flag_ptr)
    f_err_flag_ptr = .true.
    return
  endif
  call c_f_pointer(dqb_str, f_dqb_str_ptr, [huge(0)])
  call to_f_str(f_dqb_str_ptr, f_dqb_str)
  call tao_change_tune(f_branch_str, f_mask_str, f_print_list, f_dqa_str, f_dqb_str, &
      f_err_flag)

  ! out: f_err_flag 0D_NOT_logical
  call c_f_pointer(err_flag, f_err_flag_ptr)
  f_err_flag_ptr = f_err_flag
end subroutine
subroutine fortran_tao_change_var (name, num_str, silent, err_flag) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: name
  character(len=4096), target :: f_name
  character(kind=c_char), pointer :: f_name_ptr(:)
  type(c_ptr), intent(in), value :: num_str
  character(len=4096), target :: f_num_str
  character(kind=c_char), pointer :: f_num_str_ptr(:)
  logical(c_bool) :: silent  ! 0D_NOT_logical
  logical :: f_silent
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  logical(c_bool), pointer :: f_err_flag_ptr
  ! ** End of parameters **
  ! in: f_name 0D_NOT_character
  if (.not. c_associated(name)) then
    call c_f_pointer(err_flag, f_err_flag_ptr)
    f_err_flag_ptr = .true.
    return
  endif
  call c_f_pointer(name, f_name_ptr, [huge(0)])
  call to_f_str(f_name_ptr, f_name)
  ! in: f_num_str 0D_NOT_character
  if (.not. c_associated(num_str)) then
    call c_f_pointer(err_flag, f_err_flag_ptr)
    f_err_flag_ptr = .true.
    return
  endif
  call c_f_pointer(num_str, f_num_str_ptr, [huge(0)])
  call to_f_str(f_num_str_ptr, f_num_str)
  ! in: f_silent 0D_NOT_logical
  f_silent = silent
  call tao_change_var(f_name, f_num_str, f_silent, f_err_flag)

  ! out: f_err_flag 0D_NOT_logical
  call c_f_pointer(err_flag, f_err_flag_ptr)
  f_err_flag_ptr = f_err_flag
end subroutine
subroutine fortran_tao_change_z_tune (branch_str, dq_str, err_flag) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: branch_str
  character(len=4096), target :: f_branch_str
  character(kind=c_char), pointer :: f_branch_str_ptr(:)
  type(c_ptr), intent(in), value :: dq_str
  character(len=4096), target :: f_dq_str
  character(kind=c_char), pointer :: f_dq_str_ptr(:)
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  logical(c_bool), pointer :: f_err_flag_ptr
  ! ** End of parameters **
  ! in: f_branch_str 0D_NOT_character
  if (.not. c_associated(branch_str)) then
    call c_f_pointer(err_flag, f_err_flag_ptr)
    f_err_flag_ptr = .true.
    return
  endif
  call c_f_pointer(branch_str, f_branch_str_ptr, [huge(0)])
  call to_f_str(f_branch_str_ptr, f_branch_str)
  ! in: f_dq_str 0D_NOT_character
  if (.not. c_associated(dq_str)) then
    call c_f_pointer(err_flag, f_err_flag_ptr)
    f_err_flag_ptr = .true.
    return
  endif
  call c_f_pointer(dq_str, f_dq_str_ptr, [huge(0)])
  call to_f_str(f_dq_str_ptr, f_dq_str)
  call tao_change_z_tune(f_branch_str, f_dq_str, f_err_flag)

  ! out: f_err_flag 0D_NOT_logical
  call c_f_pointer(err_flag, f_err_flag_ptr)
  f_err_flag_ptr = f_err_flag
end subroutine
subroutine fortran_tao_chrom_calc_needed (data_type, data_source, do_chrom) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: data_type
  character(len=4096), target :: f_data_type
  character(kind=c_char), pointer :: f_data_type_ptr(:)
  type(c_ptr), intent(in), value :: data_source
  character(len=4096), target :: f_data_source
  character(kind=c_char), pointer :: f_data_source_ptr(:)
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: do_chrom  ! 0D_NOT_logical
  logical :: f_do_chrom
  logical(c_bool), pointer :: f_do_chrom_ptr
  ! ** End of parameters **
  ! in: f_data_type 0D_NOT_character
  if (.not. c_associated(data_type)) return
  call c_f_pointer(data_type, f_data_type_ptr, [huge(0)])
  call to_f_str(f_data_type_ptr, f_data_type)
  ! in: f_data_source 0D_NOT_character
  if (.not. c_associated(data_source)) return
  call c_f_pointer(data_source, f_data_source_ptr, [huge(0)])
  call to_f_str(f_data_source_ptr, f_data_source)
  f_do_chrom = tao_chrom_calc_needed(f_data_type, f_data_source)

  ! out: f_do_chrom 0D_NOT_logical
  call c_f_pointer(do_chrom, f_do_chrom_ptr)
  f_do_chrom_ptr = f_do_chrom
end subroutine
subroutine fortran_tao_clear_cmd (cmd_line) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: cmd_line
  character(len=4096), target :: f_cmd_line
  character(kind=c_char), pointer :: f_cmd_line_ptr(:)
  ! ** End of parameters **
  ! in: f_cmd_line 0D_NOT_character
  if (.not. c_associated(cmd_line)) return
  call c_f_pointer(cmd_line, f_cmd_line_ptr, [huge(0)])
  call to_f_str(f_cmd_line_ptr, f_cmd_line)
  call tao_clear_cmd(f_cmd_line)

end subroutine
subroutine fortran_tao_clip_cmd (gang, where, value1, value2) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  logical(c_bool) :: gang  ! 0D_NOT_logical
  logical :: f_gang
  type(c_ptr), intent(in), value :: where
  character(len=4096), target :: f_where
  character(kind=c_char), pointer :: f_where_ptr(:)
  real(c_double) :: value1  ! 0D_NOT_real
  real(rp) :: f_value1
  real(c_double) :: value2  ! 0D_NOT_real
  real(rp) :: f_value2
  ! ** End of parameters **
  ! in: f_gang 0D_NOT_logical
  f_gang = gang
  ! in: f_where 0D_NOT_character
  if (.not. c_associated(where)) return
  call c_f_pointer(where, f_where_ptr, [huge(0)])
  call to_f_str(f_where_ptr, f_where)
  ! in: f_value1 0D_NOT_real
  f_value1 = value1
  ! in: f_value2 0D_NOT_real
  f_value2 = value2
  call tao_clip_cmd(f_gang, f_where, f_value1, f_value2)

end subroutine
subroutine fortran_tao_close_command_file () bind(c)

  use array_desc_mod
  implicit none
  ! ** End of parameters **
  call tao_close_command_file()

end subroutine
subroutine fortran_tao_cmd_history_record (cmd) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: cmd
  character(len=4096), target :: f_cmd
  character(kind=c_char), pointer :: f_cmd_ptr(:)
  ! ** End of parameters **
  ! in: f_cmd 0D_NOT_character
  if (.not. c_associated(cmd)) return
  call c_f_pointer(cmd, f_cmd_ptr, [huge(0)])
  call to_f_str(f_cmd_ptr, f_cmd)
  call tao_cmd_history_record(f_cmd)

end subroutine
subroutine fortran_tao_cmd_split (cmd_line, n_word, cmd_word, extra_words_is_error, err, &
    separator) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: cmd_line
  character(len=4096), target :: f_cmd_line
  character(kind=c_char), pointer :: f_cmd_line_ptr(:)
  integer(c_int) :: n_word  ! 0D_NOT_integer
  integer :: f_n_word
  logical(c_bool) :: extra_words_is_error  ! 0D_NOT_logical
  logical :: f_extra_words_is_error
  type(c_ptr), intent(in), value :: separator
  character(len=4096), target :: f_separator
  character(kind=c_char), pointer :: f_separator_ptr(:)
  character(len=4096), pointer :: f_separator_call_ptr
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: err  ! 0D_NOT_logical
  logical :: f_err
  logical(c_bool), pointer :: f_err_ptr
  ! ** Inout parameters **
  type(c_ptr), intent(in), value :: cmd_word
  type(character_container_alloc), pointer :: f_cmd_word
  character(200), allocatable :: f_cmd_word_local(:)
  ! ** End of parameters **
  ! in: f_cmd_line 0D_NOT_character
  if (.not. c_associated(cmd_line)) return
  call c_f_pointer(cmd_line, f_cmd_line_ptr, [huge(0)])
  call to_f_str(f_cmd_line_ptr, f_cmd_line)
  ! in: f_n_word 0D_NOT_integer
  f_n_word = n_word
  !! container character array (1D_NOT_character)
  nullify(f_cmd_word)
  if (c_associated(cmd_word))   call c_f_pointer(cmd_word, f_cmd_word)
  if (associated(f_cmd_word)) then
    if (allocated(f_cmd_word%data)) then
      allocate(f_cmd_word_local, mold=f_cmd_word%data)
      f_cmd_word_local = f_cmd_word%data
    endif
  endif
  ! in: f_extra_words_is_error 0D_NOT_logical
  f_extra_words_is_error = extra_words_is_error
  ! in: f_separator 0D_NOT_character
  if (c_associated(separator)) then
    call c_f_pointer(separator, f_separator_ptr, [huge(0)])
    call to_f_str(f_separator_ptr, f_separator)
    f_separator_call_ptr => f_separator
  else
    f_separator_call_ptr => null()
  endif
  call tao_cmd_split(f_cmd_line, f_n_word, f_cmd_word_local, f_extra_words_is_error, f_err, &
      f_separator_call_ptr)

  !! copy allocatable character result into container
  if (associated(f_cmd_word)) then
    if (allocated(f_cmd_word_local)) then
      if (allocated(f_cmd_word%data)) deallocate(f_cmd_word%data)
      allocate(f_cmd_word%data, source=f_cmd_word_local)
    endif
  endif
  ! out: f_err 0D_NOT_logical
  call c_f_pointer(err, f_err_ptr)
  f_err_ptr = f_err
end subroutine
subroutine fortran_tao_command (command_line, err, err_is_fatal) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: command_line
  character(len=4096), target :: f_command_line
  character(kind=c_char), pointer :: f_command_line_ptr(:)
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: err_is_fatal  ! 0D_NOT_logical
  logical :: f_err_is_fatal
  logical(c_bool), pointer :: f_err_is_fatal_ptr
  ! ** End of parameters **
  ! in: f_command_line 0D_NOT_character
  if (.not. c_associated(command_line)) return
  call c_f_pointer(command_line, f_command_line_ptr, [huge(0)])
  call to_f_str(f_command_line_ptr, f_command_line)
  ! in: f_err 0D_NOT_logical
  f_err = err
  call tao_command(f_command_line, f_err, f_err_is_fatal)

  ! out: f_err_is_fatal 0D_NOT_logical
  call c_f_pointer(err_is_fatal, f_err_is_fatal_ptr)
  f_err_is_fatal_ptr = f_err_is_fatal
end subroutine
subroutine fortran_tao_complete (line, cursor, word_start, context, matches, common_prefix, &
    no_append) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: line
  character(len=4096), target :: f_line
  character(kind=c_char), pointer :: f_line_ptr(:)
  integer(c_int) :: cursor  ! 0D_NOT_integer
  integer :: f_cursor
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: word_start  ! 0D_NOT_integer
  integer :: f_word_start
  integer(c_int), pointer :: f_word_start_ptr
  type(c_ptr), intent(in), value :: context
  character(len=4096), target :: f_context
  character(kind=c_char), pointer :: f_context_ptr(:)
  type(c_ptr), intent(in), value :: matches
  type(character_container_alloc), pointer :: f_matches
  character(100), allocatable :: f_matches_local(:)
  type(c_ptr), intent(in), value :: common_prefix
  character(len=4096), target :: f_common_prefix
  character(kind=c_char), pointer :: f_common_prefix_ptr(:)
  character(len=4096), pointer :: f_common_prefix_call_ptr
  type(c_ptr), intent(in), value :: no_append  ! 0D_NOT_logical
  logical :: f_no_append
  logical(c_bool), pointer :: f_no_append_ptr
  ! ** End of parameters **
  ! in: f_line 0D_NOT_character
  if (.not. c_associated(line)) return
  call c_f_pointer(line, f_line_ptr, [huge(0)])
  call to_f_str(f_line_ptr, f_line)
  ! in: f_cursor 0D_NOT_integer
  f_cursor = cursor
  !! container character array (1D_ALLOC_character)
  nullify(f_matches)
  if (c_associated(matches))   call c_f_pointer(matches, f_matches)
  ! out: f_common_prefix 0D_NOT_character
  if (c_associated(common_prefix)) then
    call c_f_pointer(common_prefix, f_common_prefix_ptr, [huge(0)])
    f_common_prefix_call_ptr => f_common_prefix
  else
    f_common_prefix_call_ptr => null()
  endif
  ! out: f_no_append 0D_NOT_logical
  if (c_associated(no_append)) then
    call c_f_pointer(no_append, f_no_append_ptr)
  else
    f_no_append_ptr => null()
  endif
  call tao_complete(f_line, f_cursor, f_word_start, f_context, f_matches_local, &
      f_common_prefix_call_ptr, f_no_append)

  ! out: f_word_start 0D_NOT_integer
  call c_f_pointer(word_start, f_word_start_ptr)
  f_word_start_ptr = f_word_start
  ! out: f_context 0D_NOT_character
  call c_f_pointer(context, f_context_ptr, [len_trim(f_context) + 1])
  call to_c_str(f_context, f_context_ptr)
  !! copy allocatable character result into container
  if (associated(f_matches)) then
    if (allocated(f_matches_local)) then
      if (allocated(f_matches%data)) deallocate(f_matches%data)
      allocate(f_matches%data, source=f_matches_local)
    endif
  endif
  ! out: f_common_prefix 0D_NOT_character
  if (c_associated(common_prefix)) then
    call c_f_pointer(common_prefix, f_common_prefix_ptr, [len_trim(f_common_prefix) + 1])
    call to_c_str(f_common_prefix, f_common_prefix_ptr)
  endif
  ! out: f_no_append 0D_NOT_logical
  call c_f_pointer(no_append, f_no_append_ptr)
  f_no_append_ptr = f_no_append
end subroutine
subroutine fortran_tao_constraint_type_name (datum, datum_name) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_data_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), value :: datum  ! 0D_NOT_type
  type(tao_data_struct), pointer :: f_datum
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: datum_name
  character(len=4096), target :: f_datum_name
  character(kind=c_char), pointer :: f_datum_name_ptr(:)
  ! ** End of parameters **
  ! in: f_datum 0D_NOT_type
  if (.not. c_associated(datum)) return
  call c_f_pointer(datum, f_datum)
  f_datum_name = tao_constraint_type_name(f_datum)

  ! out: f_datum_name 0D_NOT_character
  call c_f_pointer(datum_name, f_datum_name_ptr, [len_trim(f_datum_name) + 1])
  call to_c_str(f_datum_name, f_datum_name_ptr)
end subroutine
subroutine fortran_tao_control_tree_list (ele, tree) bind(c)

  use array_desc_mod
  use bmad_struct, only: ele_pointer_struct, ele_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: tree
  type(ele_pointer_struct_container_alloc), pointer :: f_tree
  ! ** End of parameters **
  ! in: f_ele 0D_NOT_type
  if (.not. c_associated(ele)) return
  call c_f_pointer(ele, f_ele)
  !! container type array (1D_ALLOC_type)
  nullify(f_tree)
  if (c_associated(tree))   call c_f_pointer(tree, f_tree)
  call tao_control_tree_list(f_ele, f_tree%data)

end subroutine
subroutine fortran_tao_count_strings (string, pattern, num) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: string
  character(len=4096), target :: f_string
  character(kind=c_char), pointer :: f_string_ptr(:)
  type(c_ptr), intent(in), value :: pattern
  character(len=4096), target :: f_pattern
  character(kind=c_char), pointer :: f_pattern_ptr(:)
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: num  ! 0D_NOT_integer
  integer :: f_num
  integer(c_int), pointer :: f_num_ptr
  ! ** End of parameters **
  ! in: f_string 0D_NOT_character
  if (.not. c_associated(string)) return
  call c_f_pointer(string, f_string_ptr, [huge(0)])
  call to_f_str(f_string_ptr, f_string)
  ! in: f_pattern 0D_NOT_character
  if (.not. c_associated(pattern)) return
  call c_f_pointer(pattern, f_pattern_ptr, [huge(0)])
  call to_f_str(f_pattern_ptr, f_pattern)
  call tao_count_strings(f_string, f_pattern, f_num)

  ! out: f_num 0D_NOT_integer
  call c_f_pointer(num, f_num_ptr)
  f_num_ptr = f_num
end subroutine
subroutine fortran_tao_create_plot_window () bind(c)

  use array_desc_mod
  implicit none
  ! ** End of parameters **
  call tao_create_plot_window()

end subroutine
subroutine fortran_tao_curve_beam_ellipse_setup (curve) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_curve_struct
  implicit none
  ! ** Inout parameters **
  type(c_ptr), value :: curve  ! 0D_NOT_type
  type(tao_curve_struct), pointer :: f_curve
  ! ** End of parameters **
  ! inout: f_curve 0D_NOT_type
  if (.not. c_associated(curve)) return
  call c_f_pointer(curve, f_curve)
  call tao_curve_beam_ellipse_setup(f_curve)

end subroutine
subroutine fortran_tao_curve_check_universe (curve, uni, is_ok) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_curve_struct, tao_universe_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), value :: uni  ! 0D_PTR_type
  type(tao_universe_struct), pointer :: f_uni
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: is_ok  ! 0D_NOT_logical
  logical :: f_is_ok
  logical(c_bool), pointer :: f_is_ok_ptr
  ! ** Inout parameters **
  type(c_ptr), value :: curve  ! 0D_NOT_type
  type(tao_curve_struct), pointer :: f_curve
  ! ** End of parameters **
  ! inout: f_curve 0D_NOT_type
  if (.not. c_associated(curve)) return
  call c_f_pointer(curve, f_curve)
  ! in: f_uni 0D_PTR_type
  if (.not. c_associated(uni)) return
  call c_f_pointer(uni, f_uni)
  f_is_ok = tao_curve_check_universe(f_curve, f_uni)

  ! out: f_is_ok 0D_NOT_logical
  call c_f_pointer(is_ok, f_is_ok_ptr)
  f_is_ok_ptr = f_is_ok
end subroutine
subroutine fortran_tao_curve_data_setup (plot, graph, curve) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_curve_struct, tao_graph_struct, tao_plot_struct
  implicit none
  ! ** Inout parameters **
  type(c_ptr), value :: plot  ! 0D_NOT_type
  type(tao_plot_struct), pointer :: f_plot
  type(c_ptr), value :: graph  ! 0D_NOT_type
  type(tao_graph_struct), pointer :: f_graph
  type(c_ptr), value :: curve  ! 0D_NOT_type
  type(tao_curve_struct), pointer :: f_curve
  ! ** End of parameters **
  ! inout: f_plot 0D_NOT_type
  if (.not. c_associated(plot)) return
  call c_f_pointer(plot, f_plot)
  ! inout: f_graph 0D_NOT_type
  if (.not. c_associated(graph)) return
  call c_f_pointer(graph, f_graph)
  ! inout: f_curve 0D_NOT_type
  if (.not. c_associated(curve)) return
  call c_f_pointer(curve, f_curve)
  call tao_curve_data_setup(f_plot, f_graph, f_curve)

end subroutine
subroutine fortran_tao_curve_datum_calc (eles, plot, curve, who) bind(c)

  use array_desc_mod
  use bmad_struct, only: ele_pointer_struct
  use tao_struct, only: tao_curve_struct, tao_plot_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: eles
  type(ele_pointer_struct_container_alloc), pointer :: f_eles
  type(c_ptr), value :: plot  ! 0D_NOT_type
  type(tao_plot_struct), pointer :: f_plot
  type(c_ptr), intent(in), value :: who
  character(len=4096), target :: f_who
  character(kind=c_char), pointer :: f_who_ptr(:)
  ! ** Inout parameters **
  type(c_ptr), value :: curve  ! 0D_NOT_type
  type(tao_curve_struct), pointer :: f_curve
  ! ** End of parameters **
  !! container type array (1D_ALLOC_type)
  nullify(f_eles)
  if (c_associated(eles))   call c_f_pointer(eles, f_eles)
  ! in: f_plot 0D_NOT_type
  if (.not. c_associated(plot)) return
  call c_f_pointer(plot, f_plot)
  ! inout: f_curve 0D_NOT_type
  if (.not. c_associated(curve)) return
  call c_f_pointer(curve, f_curve)
  ! in: f_who 0D_NOT_character
  if (.not. c_associated(who)) return
  call c_f_pointer(who, f_who_ptr, [huge(0)])
  call to_f_str(f_who_ptr, f_who)
  call tao_curve_datum_calc(f_eles%data, f_plot, f_curve, f_who)

end subroutine
subroutine fortran_tao_curve_ele_ref (curve, point_to_ele_ref, ele_track) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_curve_struct
  use bmad_struct, only: ele_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), value :: curve  ! 0D_NOT_type
  type(tao_curve_struct), pointer :: f_curve
  logical(c_bool) :: point_to_ele_ref  ! 0D_NOT_logical
  logical :: f_point_to_ele_ref
  ! ** Out parameters **
  type(c_ptr) :: ele_track  ! 0D_PTR_type
  type(ele_struct), pointer :: f_ele_track
  ! ** End of parameters **
  ! in: f_curve 0D_NOT_type
  if (.not. c_associated(curve)) return
  call c_f_pointer(curve, f_curve)
  ! in: f_point_to_ele_ref 0D_NOT_logical
  f_point_to_ele_ref = point_to_ele_ref
  ! out: f_ele_track 0D_PTR_type
  if (.not. c_associated(ele_track)) return
  call c_f_pointer(ele_track, f_ele_track)
  f_ele_track => tao_curve_ele_ref(f_curve, f_point_to_ele_ref)

  ! out: f_ele_track 0D_PTR_type
  ele_track = c_loc(f_ele_track)
end subroutine
subroutine fortran_tao_curve_ix_uni (curve, ix_uni) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_curve_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), value :: curve  ! 0D_NOT_type
  type(tao_curve_struct), pointer :: f_curve
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: ix_uni  ! 0D_NOT_integer
  integer :: f_ix_uni
  integer(c_int), pointer :: f_ix_uni_ptr
  ! ** End of parameters **
  ! in: f_curve 0D_NOT_type
  if (.not. c_associated(curve)) return
  call c_f_pointer(curve, f_curve)
  f_ix_uni = tao_curve_ix_uni(f_curve)

  ! out: f_ix_uni 0D_NOT_integer
  call c_f_pointer(ix_uni, f_ix_uni_ptr)
  f_ix_uni_ptr = f_ix_uni
end subroutine
subroutine fortran_tao_curve_name (curve, use_region, curve_name) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_curve_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), value :: curve  ! 0D_NOT_type
  type(tao_curve_struct), pointer :: f_curve
  type(c_ptr), intent(in), value :: use_region  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_use_region
  logical, target :: f_use_region_native
  logical, pointer :: f_use_region_native_ptr
  logical(c_bool), pointer :: f_use_region_ptr
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: curve_name
  character(len=4096), target :: f_curve_name
  character(kind=c_char), pointer :: f_curve_name_ptr(:)
  ! ** End of parameters **
  ! in: f_curve 0D_NOT_type
  if (.not. c_associated(curve)) return
  call c_f_pointer(curve, f_curve)
  ! in: f_use_region 0D_NOT_logical
  if (c_associated(use_region)) then
    call c_f_pointer(use_region, f_use_region_ptr)
    f_use_region_native = f_use_region_ptr
    f_use_region_native_ptr => f_use_region_native
  else
    f_use_region_native_ptr => null()
  endif
  f_curve_name = tao_curve_name(f_curve, f_use_region_native_ptr)

  ! out: f_curve_name 0D_NOT_character
  call c_f_pointer(curve_name, f_curve_name_ptr, [len_trim(f_curve_name) + 1])
  call to_c_str(f_curve_name, f_curve_name_ptr)
end subroutine
subroutine fortran_tao_curve_rms_calc (curve, who, rms, mean) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_curve_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), value :: curve  ! 0D_NOT_type
  type(tao_curve_struct), pointer :: f_curve
  type(c_ptr), intent(in), value :: who
  character(len=4096), target :: f_who
  character(kind=c_char), pointer :: f_who_ptr(:)
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: rms  ! 0D_NOT_real
  real(rp) :: f_rms
  real(c_double), pointer :: f_rms_ptr
  type(c_ptr), intent(in), value :: mean  ! 0D_NOT_real
  real(rp) :: f_mean
  real(c_double), pointer :: f_mean_ptr
  ! ** End of parameters **
  ! in: f_curve 0D_NOT_type
  if (.not. c_associated(curve)) return
  call c_f_pointer(curve, f_curve)
  ! in: f_who 0D_NOT_character
  if (.not. c_associated(who)) return
  call c_f_pointer(who, f_who_ptr, [huge(0)])
  call to_f_str(f_who_ptr, f_who)
  call tao_curve_rms_calc(f_curve, f_who, f_rms, f_mean)

  ! out: f_rms 0D_NOT_real
  call c_f_pointer(rms, f_rms_ptr)
  f_rms_ptr = f_rms
  ! out: f_mean 0D_NOT_real
  call c_f_pointer(mean, f_mean_ptr)
  f_mean_ptr = f_mean
end subroutine
subroutine fortran_tao_d2_d1_name (d1, show_universe, d2_d1_name) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_d1_data_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), value :: d1  ! 0D_NOT_type
  type(tao_d1_data_struct), pointer :: f_d1
  type(c_ptr), intent(in), value :: show_universe  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_show_universe
  logical, target :: f_show_universe_native
  logical, pointer :: f_show_universe_native_ptr
  logical(c_bool), pointer :: f_show_universe_ptr
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: d2_d1_name
  character(len=4096), target :: f_d2_d1_name
  character(kind=c_char), pointer :: f_d2_d1_name_ptr(:)
  ! ** End of parameters **
  ! in: f_d1 0D_NOT_type
  if (.not. c_associated(d1)) return
  call c_f_pointer(d1, f_d1)
  ! in: f_show_universe 0D_NOT_logical
  if (c_associated(show_universe)) then
    call c_f_pointer(show_universe, f_show_universe_ptr)
    f_show_universe_native = f_show_universe_ptr
    f_show_universe_native_ptr => f_show_universe_native
  else
    f_show_universe_native_ptr => null()
  endif
  f_d2_d1_name = tao_d2_d1_name(f_d1, f_show_universe_native_ptr)

  ! out: f_d2_d1_name 0D_NOT_character
  call c_f_pointer(d2_d1_name, f_d2_d1_name_ptr, [len_trim(f_d2_d1_name) + 1])
  call to_c_str(f_d2_d1_name, f_d2_d1_name_ptr)
end subroutine
subroutine fortran_tao_d2_data_stuffit (u, d2_name, n_d1_data) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_universe_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: d2_name
  character(len=4096), target :: f_d2_name
  character(kind=c_char), pointer :: f_d2_name_ptr(:)
  integer(c_int) :: n_d1_data  ! 0D_NOT_integer
  integer :: f_n_d1_data
  ! ** Inout parameters **
  type(c_ptr), value :: u  ! 0D_NOT_type
  type(tao_universe_struct), pointer :: f_u
  ! ** End of parameters **
  ! inout: f_u 0D_NOT_type
  if (.not. c_associated(u)) return
  call c_f_pointer(u, f_u)
  ! in: f_d2_name 0D_NOT_character
  if (.not. c_associated(d2_name)) return
  call c_f_pointer(d2_name, f_d2_name_ptr, [huge(0)])
  call to_f_str(f_d2_name_ptr, f_d2_name)
  ! in: f_n_d1_data 0D_NOT_integer
  f_n_d1_data = n_d1_data
  call tao_d2_data_stuffit(f_u, f_d2_name, f_n_d1_data)

end subroutine
subroutine fortran_tao_data_check (err) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  ! ** End of parameters **
  ! in: f_err 0D_NOT_logical
  f_err = err
  call tao_data_check(f_err)

end subroutine
subroutine fortran_tao_data_coupling_init (branch) bind(c)

  use array_desc_mod
  use bmad_struct, only: branch_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), value :: branch  ! 0D_NOT_type
  type(branch_struct), pointer :: f_branch
  ! ** End of parameters **
  ! in: f_branch 0D_NOT_type
  if (.not. c_associated(branch)) return
  call c_f_pointer(branch, f_branch)
  call tao_data_coupling_init(f_branch)

end subroutine
subroutine fortran_tao_data_sanity_check (datum, print_err, default_data_type, uni, is_valid) &
    bind(c)

  use array_desc_mod
  use tao_struct, only: tao_data_struct, tao_universe_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), value :: datum  ! 0D_NOT_type
  type(tao_data_struct), pointer :: f_datum
  logical(c_bool) :: print_err  ! 0D_NOT_logical
  logical :: f_print_err
  type(c_ptr), intent(in), value :: default_data_type
  character(len=4096), target :: f_default_data_type
  character(kind=c_char), pointer :: f_default_data_type_ptr(:)
  type(c_ptr), value :: uni  ! 0D_NOT_type
  type(tao_universe_struct), pointer :: f_uni
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: is_valid  ! 0D_NOT_logical
  logical :: f_is_valid
  logical(c_bool), pointer :: f_is_valid_ptr
  ! ** End of parameters **
  ! in: f_datum 0D_NOT_type
  if (.not. c_associated(datum)) return
  call c_f_pointer(datum, f_datum)
  ! in: f_print_err 0D_NOT_logical
  f_print_err = print_err
  ! in: f_default_data_type 0D_NOT_character
  if (.not. c_associated(default_data_type)) return
  call c_f_pointer(default_data_type, f_default_data_type_ptr, [huge(0)])
  call to_f_str(f_default_data_type_ptr, f_default_data_type)
  ! in: f_uni 0D_NOT_type
  nullify(f_uni)
  if (c_associated(uni))   call c_f_pointer(uni, f_uni)
  f_is_valid = tao_data_sanity_check(f_datum, f_print_err, f_default_data_type, f_uni)

  ! out: f_is_valid 0D_NOT_logical
  call c_f_pointer(is_valid, f_is_valid_ptr)
  f_is_valid_ptr = f_is_valid
end subroutine
subroutine fortran_tao_data_show_use (d2_data, lines, nl) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_d2_data_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), value :: d2_data  ! 0D_NOT_type
  type(tao_d2_data_struct), pointer :: f_d2_data
  type(c_ptr), intent(in), value :: nl  ! 0D_NOT_integer
  integer(c_int) :: f_nl
  integer(c_int), pointer :: f_nl_ptr
  ! ** Inout parameters **
  type(c_ptr), intent(in), value :: lines
  type(character_container_alloc), pointer :: f_lines
  character(200), allocatable :: f_lines_local(:)
  ! ** End of parameters **
  ! in: f_d2_data 0D_NOT_type
  if (.not. c_associated(d2_data)) return
  call c_f_pointer(d2_data, f_d2_data)
  !! container character array (1D_ALLOC_character)
  nullify(f_lines)
  if (c_associated(lines))   call c_f_pointer(lines, f_lines)
  ! in: f_nl 0D_NOT_integer
  if (c_associated(nl)) then
    call c_f_pointer(nl, f_nl_ptr)
  else
    f_nl_ptr => null()
  endif
  call tao_data_show_use(f_d2_data, f_lines_local, f_nl_ptr)

  !! copy allocatable character result into container
  if (associated(f_lines)) then
    if (allocated(f_lines_local)) then
      if (allocated(f_lines%data)) deallocate(f_lines%data)
      allocate(f_lines%data, source=f_lines_local)
    endif
  endif
end subroutine
subroutine fortran_tao_data_type_substitute (template_, str_out, curve, graph) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_curve_struct, tao_graph_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: template_
  character(len=4096), target :: f_template
  character(kind=c_char), pointer :: f_template_ptr(:)
  type(c_ptr), value :: curve  ! 0D_NOT_type
  type(tao_curve_struct), pointer :: f_curve
  type(c_ptr), value :: graph  ! 0D_NOT_type
  type(tao_graph_struct), pointer :: f_graph
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: str_out
  character(len=4096), target :: f_str_out
  character(kind=c_char), pointer :: f_str_out_ptr(:)
  ! ** End of parameters **
  ! in: f_template 0D_NOT_character
  if (.not. c_associated(template_)) return
  call c_f_pointer(template_, f_template_ptr, [huge(0)])
  call to_f_str(f_template_ptr, f_template)
  ! in: f_curve 0D_NOT_type
  if (.not. c_associated(curve)) return
  call c_f_pointer(curve, f_curve)
  ! in: f_graph 0D_NOT_type
  if (.not. c_associated(graph)) return
  call c_f_pointer(graph, f_graph)
  call tao_data_type_substitute(f_template, f_str_out, f_curve, f_graph)

  ! out: f_str_out 0D_NOT_character
  call c_f_pointer(str_out, f_str_out_ptr, [len_trim(f_str_out) + 1])
  call to_c_str(f_str_out, f_str_out_ptr)
end subroutine
subroutine fortran_tao_data_useit_plot_calc (curve, graph, data, check_s_position, &
    most_invalid) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_curve_struct, tao_data_struct, tao_graph_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), value :: curve  ! 0D_NOT_type
  type(tao_curve_struct), pointer :: f_curve
  type(c_ptr), value :: graph  ! 0D_NOT_type
  type(tao_graph_struct), pointer :: f_graph
  logical(c_bool) :: check_s_position  ! 0D_NOT_logical
  logical :: f_check_s_position
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: most_invalid
  character(len=4096), target :: f_most_invalid
  character(kind=c_char), pointer :: f_most_invalid_ptr(:)
  ! ** Inout parameters **
  type(array_descriptor_t), intent(in) :: data
  type(tao_data_struct), pointer :: f_data(:)
  type(tao_data_struct), pointer :: f_data_ptr(:)
  ! ** End of parameters **
  ! in: f_curve 0D_NOT_type
  if (.not. c_associated(curve)) return
  call c_f_pointer(curve, f_curve)
  ! in: f_graph 0D_NOT_type
  if (.not. c_associated(graph)) return
  call c_f_pointer(graph, f_graph)
  !! type array (1D_NOT_type)
  if (c_associated(data%data_ptr)) then
    call c_f_pointer(data%data_ptr, f_data_ptr, [data%dims(1)])
    f_data => f_data_ptr
  else
    f_data => null()
  endif
  ! in: f_check_s_position 0D_NOT_logical
  f_check_s_position = check_s_position
  call tao_data_useit_plot_calc(f_curve, f_graph, f_data, f_check_s_position, f_most_invalid)

  ! out: f_most_invalid 0D_NOT_character
  call c_f_pointer(most_invalid, f_most_invalid_ptr, [len_trim(f_most_invalid) + 1])
  call to_c_str(f_most_invalid, f_most_invalid_ptr)
end subroutine
subroutine fortran_tao_datum_has_associated_ele (data_type, branch_geometry, &
    has_associated_ele) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: data_type
  character(len=4096), target :: f_data_type
  character(kind=c_char), pointer :: f_data_type_ptr(:)
  type(c_ptr), intent(in), value :: branch_geometry  ! 0D_NOT_integer
  integer(c_int) :: f_branch_geometry
  integer(c_int), pointer :: f_branch_geometry_ptr
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: has_associated_ele  ! 0D_NOT_integer
  integer :: f_has_associated_ele
  integer(c_int), pointer :: f_has_associated_ele_ptr
  ! ** End of parameters **
  ! in: f_data_type 0D_NOT_character
  if (.not. c_associated(data_type)) return
  call c_f_pointer(data_type, f_data_type_ptr, [huge(0)])
  call to_f_str(f_data_type_ptr, f_data_type)
  ! in: f_branch_geometry 0D_NOT_integer
  if (c_associated(branch_geometry)) then
    call c_f_pointer(branch_geometry, f_branch_geometry_ptr)
  else
    f_branch_geometry_ptr => null()
  endif
  f_has_associated_ele = tao_datum_has_associated_ele(f_data_type, f_branch_geometry_ptr)

  ! out: f_has_associated_ele 0D_NOT_integer
  call c_f_pointer(has_associated_ele, f_has_associated_ele_ptr)
  f_has_associated_ele_ptr = f_has_associated_ele
end subroutine
subroutine fortran_tao_datum_integrate (datum, branch, s_pos, values, valid_value, why_invalid, &
    result) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_data_struct
  use bmad_struct, only: branch_struct
  implicit none
  ! ** In parameters **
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
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: valid_value  ! 0D_NOT_logical
  logical :: f_valid_value
  logical(c_bool), pointer :: f_valid_value_ptr
  type(c_ptr), intent(in), value :: why_invalid
  character(len=4096), target :: f_why_invalid
  character(kind=c_char), pointer :: f_why_invalid_ptr(:)
  type(c_ptr), intent(in), value :: result  ! 0D_NOT_real
  real(rp) :: f_result
  real(c_double), pointer :: f_result_ptr
  ! ** End of parameters **
  ! in: f_datum 0D_NOT_type
  if (.not. c_associated(datum)) return
  call c_f_pointer(datum, f_datum)
  ! in: f_branch 0D_NOT_type
  if (.not. c_associated(branch)) return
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
  f_result = tao_datum_integrate(f_datum, f_branch, f_s_pos, f_values, f_valid_value, &
      f_why_invalid)

  ! out: f_valid_value 0D_NOT_logical
  call c_f_pointer(valid_value, f_valid_value_ptr)
  f_valid_value_ptr = f_valid_value
  ! out: f_why_invalid 0D_NOT_character
  call c_f_pointer(why_invalid, f_why_invalid_ptr, [len_trim(f_why_invalid) + 1])
  call to_c_str(f_why_invalid, f_why_invalid_ptr)
  ! out: f_result 0D_NOT_real
  call c_f_pointer(result, f_result_ptr)
  f_result_ptr = f_result
end subroutine
subroutine fortran_tao_datum_name (datum, show_universe, datum_name) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_data_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), value :: datum  ! 0D_NOT_type
  type(tao_data_struct), pointer :: f_datum
  type(c_ptr), intent(in), value :: show_universe  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_show_universe
  logical, target :: f_show_universe_native
  logical, pointer :: f_show_universe_native_ptr
  logical(c_bool), pointer :: f_show_universe_ptr
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: datum_name
  character(len=4096), target :: f_datum_name
  character(kind=c_char), pointer :: f_datum_name_ptr(:)
  ! ** End of parameters **
  ! in: f_datum 0D_NOT_type
  if (.not. c_associated(datum)) return
  call c_f_pointer(datum, f_datum)
  ! in: f_show_universe 0D_NOT_logical
  if (c_associated(show_universe)) then
    call c_f_pointer(show_universe, f_show_universe_ptr)
    f_show_universe_native = f_show_universe_ptr
    f_show_universe_native_ptr => f_show_universe_native
  else
    f_show_universe_native_ptr => null()
  endif
  f_datum_name = tao_datum_name(f_datum, f_show_universe_native_ptr)

  ! out: f_datum_name 0D_NOT_character
  call c_f_pointer(datum_name, f_datum_name_ptr, [len_trim(f_datum_name) + 1])
  call to_c_str(f_datum_name, f_datum_name_ptr)
end subroutine
subroutine fortran_tao_datum_s_position (datum, ele, s_pos) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_data_struct
  use bmad_struct, only: ele_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), value :: datum  ! 0D_NOT_type
  type(tao_data_struct), pointer :: f_datum
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: s_pos  ! 0D_NOT_real
  real(rp) :: f_s_pos
  real(c_double), pointer :: f_s_pos_ptr
  ! ** End of parameters **
  ! in: f_datum 0D_NOT_type
  if (.not. c_associated(datum)) return
  call c_f_pointer(datum, f_datum)
  ! in: f_ele 0D_NOT_type
  if (.not. c_associated(ele)) return
  call c_f_pointer(ele, f_ele)
  f_s_pos = tao_datum_s_position(f_datum, f_ele)

  ! out: f_s_pos 0D_NOT_real
  call c_f_pointer(s_pos, f_s_pos_ptr)
  f_s_pos_ptr = f_s_pos
end subroutine
subroutine fortran_tao_de_optimizer (abort) bind(c)

  use array_desc_mod
  implicit none
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: abort  ! 0D_NOT_logical
  logical :: f_abort
  logical(c_bool), pointer :: f_abort_ptr
  ! ** End of parameters **
  call tao_de_optimizer(f_abort)

  ! out: f_abort 0D_NOT_logical
  call c_f_pointer(abort, f_abort_ptr)
  f_abort_ptr = f_abort
end subroutine
subroutine fortran_tao_deallocate_plot_cache (plot_cache) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_plot_cache_struct
  implicit none
  ! ** Inout parameters **
  type(c_ptr), intent(in), value :: plot_cache
  type(tao_plot_cache_struct_container_alloc), pointer :: f_plot_cache
  ! ** End of parameters **
  !! container type array (1D_ALLOC_type)
  nullify(f_plot_cache)
  if (c_associated(plot_cache))   call c_f_pointer(plot_cache, f_plot_cache)
  call tao_deallocate_plot_cache(f_plot_cache%data)

end subroutine
subroutine fortran_tao_deallocate_tree (tree) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_eval_node_struct
  implicit none
  ! ** Inout parameters **
  type(c_ptr), value :: tree  ! 0D_NOT_type
  type(tao_eval_node_struct), pointer :: f_tree
  ! ** End of parameters **
  ! inout: f_tree 0D_NOT_type
  if (.not. c_associated(tree)) return
  call c_f_pointer(tree, f_tree)
  call tao_deallocate_tree(f_tree)

end subroutine
subroutine fortran_tao_destroy_plot_window () bind(c)

  use array_desc_mod
  implicit none
  ! ** End of parameters **
  call tao_destroy_plot_window()

end subroutine
subroutine fortran_tao_dmerit_calc () bind(c)

  use array_desc_mod
  implicit none
  ! ** End of parameters **
  call tao_dmerit_calc()

end subroutine
subroutine fortran_tao_dmodel_dvar_calc (force_calc, err_flag) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  logical(c_bool) :: force_calc  ! 0D_NOT_logical
  logical :: f_force_calc
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  logical(c_bool), pointer :: f_err_flag_ptr
  ! ** End of parameters **
  ! in: f_force_calc 0D_NOT_logical
  f_force_calc = force_calc
  call tao_dmodel_dvar_calc(f_force_calc, f_err_flag)

  ! out: f_err_flag 0D_NOT_logical
  call c_f_pointer(err_flag, f_err_flag_ptr)
  f_err_flag_ptr = f_err_flag
end subroutine
subroutine fortran_tao_do_wire_scan (ele, theta, beam, moment) bind(c)

  use array_desc_mod
  use bmad_struct, only: beam_struct, ele_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  real(c_double) :: theta  ! 0D_NOT_real
  real(rp) :: f_theta
  type(c_ptr), value :: beam  ! 0D_NOT_type
  type(beam_struct), pointer :: f_beam
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: moment  ! 0D_NOT_real
  real(rp) :: f_moment
  real(c_double), pointer :: f_moment_ptr
  ! ** End of parameters **
  ! in: f_ele 0D_NOT_type
  if (.not. c_associated(ele)) return
  call c_f_pointer(ele, f_ele)
  ! in: f_theta 0D_NOT_real
  f_theta = theta
  ! in: f_beam 0D_NOT_type
  if (.not. c_associated(beam)) return
  call c_f_pointer(beam, f_beam)
  f_moment = tao_do_wire_scan(f_ele, f_theta, f_beam)

  ! out: f_moment 0D_NOT_real
  call c_f_pointer(moment, f_moment_ptr)
  f_moment_ptr = f_moment
end subroutine
subroutine fortran_tao_draw_beam_chamber_wall (plot, graph) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_graph_struct, tao_plot_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), value :: plot  ! 0D_NOT_type
  type(tao_plot_struct), pointer :: f_plot
  type(c_ptr), value :: graph  ! 0D_NOT_type
  type(tao_graph_struct), pointer :: f_graph
  ! ** End of parameters **
  ! in: f_plot 0D_NOT_type
  if (.not. c_associated(plot)) return
  call c_f_pointer(plot, f_plot)
  ! in: f_graph 0D_NOT_type
  if (.not. c_associated(graph)) return
  call c_f_pointer(graph, f_graph)
  call tao_draw_beam_chamber_wall(f_plot, f_graph)

end subroutine
subroutine fortran_tao_draw_curve_data (plot, graph, curve, have_data) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_curve_struct, tao_graph_struct, tao_plot_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), value :: plot  ! 0D_NOT_type
  type(tao_plot_struct), pointer :: f_plot
  type(c_ptr), value :: graph  ! 0D_NOT_type
  type(tao_graph_struct), pointer :: f_graph
  type(c_ptr), value :: curve  ! 0D_NOT_type
  type(tao_curve_struct), pointer :: f_curve
  ! ** Inout parameters **
  type(c_ptr), intent(in), value :: have_data  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_have_data
  logical, target :: f_have_data_native
  logical, pointer :: f_have_data_native_ptr
  logical(c_bool), pointer :: f_have_data_ptr
  ! ** End of parameters **
  ! in: f_plot 0D_NOT_type
  if (.not. c_associated(plot)) return
  call c_f_pointer(plot, f_plot)
  ! in: f_graph 0D_NOT_type
  if (.not. c_associated(graph)) return
  call c_f_pointer(graph, f_graph)
  ! in: f_curve 0D_NOT_type
  if (.not. c_associated(curve)) return
  call c_f_pointer(curve, f_curve)
  ! inout: f_have_data 0D_NOT_logical
  if (c_associated(have_data)) then
    call c_f_pointer(have_data, f_have_data_ptr)
    f_have_data_native = f_have_data_ptr
    f_have_data_native_ptr => f_have_data_native
  else
    f_have_data_native_ptr => null()
  endif
  call tao_draw_curve_data(f_plot, f_graph, f_curve, f_have_data_native_ptr)

  ! inout: f_have_data 0D_NOT_logical
  if (c_associated(have_data)) then
    call c_f_pointer(have_data, f_have_data_ptr)
    f_have_data_ptr = f_have_data_native
  else
    ! f_have_data unset
  endif
end subroutine
subroutine fortran_tao_draw_ele_for_floor_plan (plot, graph, tao_lat, ele, ele_shape, &
    label_name, offset1, offset2) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_ele_shape_struct, tao_graph_struct, tao_lattice_struct, tao_plot_struct
  use bmad_struct, only: ele_struct
  implicit none
  ! ** In parameters **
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
  type(c_ptr), intent(in), value :: label_name
  character(len=4096), target :: f_label_name
  character(kind=c_char), pointer :: f_label_name_ptr(:)
  real(c_double) :: offset1  ! 0D_NOT_real
  real(rp) :: f_offset1
  real(c_double) :: offset2  ! 0D_NOT_real
  real(rp) :: f_offset2
  ! ** End of parameters **
  ! in: f_plot 0D_NOT_type
  if (.not. c_associated(plot)) return
  call c_f_pointer(plot, f_plot)
  ! in: f_graph 0D_NOT_type
  if (.not. c_associated(graph)) return
  call c_f_pointer(graph, f_graph)
  ! in: f_tao_lat 0D_NOT_type
  if (.not. c_associated(tao_lat)) return
  call c_f_pointer(tao_lat, f_tao_lat)
  ! in: f_ele 0D_NOT_type
  if (.not. c_associated(ele)) return
  call c_f_pointer(ele, f_ele)
  ! in: f_ele_shape 0D_PTR_type
  if (.not. c_associated(ele_shape)) return
  call c_f_pointer(ele_shape, f_ele_shape)
  ! in: f_label_name 0D_NOT_character
  if (.not. c_associated(label_name)) return
  call c_f_pointer(label_name, f_label_name_ptr, [huge(0)])
  call to_f_str(f_label_name_ptr, f_label_name)
  ! in: f_offset1 0D_NOT_real
  f_offset1 = offset1
  ! in: f_offset2 0D_NOT_real
  f_offset2 = offset2
  call tao_draw_ele_for_floor_plan(f_plot, f_graph, f_tao_lat, f_ele, f_ele_shape, &
      f_label_name, f_offset1, f_offset2)

end subroutine
subroutine fortran_tao_draw_floor_plan (plot, graph) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_graph_struct, tao_plot_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), value :: plot  ! 0D_NOT_type
  type(tao_plot_struct), pointer :: f_plot
  type(c_ptr), value :: graph  ! 0D_NOT_type
  type(tao_graph_struct), pointer :: f_graph
  ! ** End of parameters **
  ! in: f_plot 0D_NOT_type
  if (.not. c_associated(plot)) return
  call c_f_pointer(plot, f_plot)
  ! in: f_graph 0D_NOT_type
  if (.not. c_associated(graph)) return
  call c_f_pointer(graph, f_graph)
  call tao_draw_floor_plan(f_plot, f_graph)

end subroutine
subroutine fortran_tao_draw_graph_axes (plot, graph) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_graph_struct, tao_plot_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), value :: plot  ! 0D_NOT_type
  type(tao_plot_struct), pointer :: f_plot
  type(c_ptr), value :: graph  ! 0D_NOT_type
  type(tao_graph_struct), pointer :: f_graph
  ! ** End of parameters **
  ! in: f_plot 0D_NOT_type
  if (.not. c_associated(plot)) return
  call c_f_pointer(plot, f_plot)
  ! in: f_graph 0D_NOT_type
  if (.not. c_associated(graph)) return
  call c_f_pointer(graph, f_graph)
  call tao_draw_graph_axes(f_plot, f_graph)

end subroutine
subroutine fortran_tao_draw_histogram_data (plot, graph, curve, have_data) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_curve_struct, tao_graph_struct, tao_plot_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), value :: plot  ! 0D_NOT_type
  type(tao_plot_struct), pointer :: f_plot
  type(c_ptr), value :: graph  ! 0D_NOT_type
  type(tao_graph_struct), pointer :: f_graph
  type(c_ptr), value :: curve  ! 0D_NOT_type
  type(tao_curve_struct), pointer :: f_curve
  ! ** Inout parameters **
  type(c_ptr), intent(in), value :: have_data  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_have_data
  logical, target :: f_have_data_native
  logical, pointer :: f_have_data_native_ptr
  logical(c_bool), pointer :: f_have_data_ptr
  ! ** End of parameters **
  ! in: f_plot 0D_NOT_type
  if (.not. c_associated(plot)) return
  call c_f_pointer(plot, f_plot)
  ! in: f_graph 0D_NOT_type
  if (.not. c_associated(graph)) return
  call c_f_pointer(graph, f_graph)
  ! in: f_curve 0D_NOT_type
  if (.not. c_associated(curve)) return
  call c_f_pointer(curve, f_curve)
  ! inout: f_have_data 0D_NOT_logical
  if (c_associated(have_data)) then
    call c_f_pointer(have_data, f_have_data_ptr)
    f_have_data_native = f_have_data_ptr
    f_have_data_native_ptr => f_have_data_native
  else
    f_have_data_native_ptr => null()
  endif
  call tao_draw_histogram_data(f_plot, f_graph, f_curve, f_have_data_native_ptr)

  ! inout: f_have_data 0D_NOT_logical
  if (c_associated(have_data)) then
    call c_f_pointer(have_data, f_have_data_ptr)
    f_have_data_ptr = f_have_data_native
  else
    ! f_have_data unset
  endif
end subroutine
subroutine fortran_tao_draw_lat_layout (plot, graph) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_graph_struct, tao_plot_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), value :: plot  ! 0D_NOT_type
  type(tao_plot_struct), pointer :: f_plot
  type(c_ptr), value :: graph  ! 0D_NOT_type
  type(tao_graph_struct), pointer :: f_graph
  ! ** End of parameters **
  ! in: f_plot 0D_NOT_type
  if (.not. c_associated(plot)) return
  call c_f_pointer(plot, f_plot)
  ! in: f_graph 0D_NOT_type
  if (.not. c_associated(graph)) return
  call c_f_pointer(graph, f_graph)
  call tao_draw_lat_layout(f_plot, f_graph)

end subroutine
subroutine fortran_tao_draw_plots (do_clear) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: do_clear  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_do_clear
  logical, target :: f_do_clear_native
  logical, pointer :: f_do_clear_native_ptr
  logical(c_bool), pointer :: f_do_clear_ptr
  ! ** End of parameters **
  ! in: f_do_clear 0D_NOT_logical
  if (c_associated(do_clear)) then
    call c_f_pointer(do_clear, f_do_clear_ptr)
    f_do_clear_native = f_do_clear_ptr
    f_do_clear_native_ptr => f_do_clear_native
  else
    f_do_clear_native_ptr => null()
  endif
  call tao_draw_plots(f_do_clear_native_ptr)

end subroutine
subroutine fortran_tao_ele_geometry_with_misalignments (datum, ele, valid_value, why_invalid, &
    value) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_data_struct
  use bmad_struct, only: ele_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), value :: datum  ! 0D_NOT_type
  type(tao_data_struct), pointer :: f_datum
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: valid_value  ! 0D_NOT_logical
  logical :: f_valid_value
  logical(c_bool), pointer :: f_valid_value_ptr
  type(c_ptr), intent(in), value :: why_invalid
  character(len=4096), target :: f_why_invalid
  character(kind=c_char), pointer :: f_why_invalid_ptr(:)
  type(c_ptr), intent(in), value :: value  ! 0D_NOT_real
  real(rp) :: f_value
  real(c_double), pointer :: f_value_ptr
  ! ** End of parameters **
  ! in: f_datum 0D_NOT_type
  if (.not. c_associated(datum)) return
  call c_f_pointer(datum, f_datum)
  ! in: f_ele 0D_NOT_type
  if (.not. c_associated(ele)) return
  call c_f_pointer(ele, f_ele)
  f_value = tao_ele_geometry_with_misalignments(f_datum, f_ele, f_valid_value, f_why_invalid)

  ! out: f_valid_value 0D_NOT_logical
  call c_f_pointer(valid_value, f_valid_value_ptr)
  f_valid_value_ptr = f_valid_value
  ! out: f_why_invalid 0D_NOT_character
  call c_f_pointer(why_invalid, f_why_invalid_ptr, [len_trim(f_why_invalid) + 1])
  call to_c_str(f_why_invalid, f_why_invalid_ptr)
  ! out: f_value 0D_NOT_real
  call c_f_pointer(value, f_value_ptr)
  f_value_ptr = f_value
end subroutine
subroutine fortran_tao_ele_shape_info (ix_uni, ele, ele_shapes, e_shape, label_name, y1, y2, &
    ix_shape_min, include_undrawn) bind(c)

  use array_desc_mod
  use bmad_struct, only: ele_struct
  use tao_struct, only: tao_ele_shape_struct
  implicit none
  ! ** In parameters **
  integer(c_int) :: ix_uni  ! 0D_NOT_integer
  integer :: f_ix_uni
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(array_descriptor_t), intent(in) :: ele_shapes
  type(tao_ele_shape_struct), pointer :: f_ele_shapes(:)
  type(tao_ele_shape_struct), pointer :: f_ele_shapes_ptr(:)
  type(c_ptr), intent(in), value :: include_undrawn  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_include_undrawn
  logical, target :: f_include_undrawn_native
  logical, pointer :: f_include_undrawn_native_ptr
  logical(c_bool), pointer :: f_include_undrawn_ptr
  ! ** Out parameters **
  type(c_ptr) :: e_shape  ! 0D_PTR_type
  type(tao_ele_shape_struct), pointer :: f_e_shape
  type(c_ptr), intent(in), value :: label_name
  character(len=4096), target :: f_label_name
  character(kind=c_char), pointer :: f_label_name_ptr(:)
  type(c_ptr), intent(in), value :: y1  ! 0D_NOT_real
  real(rp) :: f_y1
  real(c_double), pointer :: f_y1_ptr
  type(c_ptr), intent(in), value :: y2  ! 0D_NOT_real
  real(rp) :: f_y2
  real(c_double), pointer :: f_y2_ptr
  ! ** Inout parameters **
  type(c_ptr), intent(in), value :: ix_shape_min  ! 0D_NOT_integer
  integer(c_int) :: f_ix_shape_min
  integer(c_int), pointer :: f_ix_shape_min_ptr
  ! ** End of parameters **
  ! in: f_ix_uni 0D_NOT_integer
  f_ix_uni = ix_uni
  ! in: f_ele 0D_NOT_type
  if (.not. c_associated(ele)) return
  call c_f_pointer(ele, f_ele)
  !! type array (1D_NOT_type)
  if (c_associated(ele_shapes%data_ptr)) then
    call c_f_pointer(ele_shapes%data_ptr, f_ele_shapes_ptr, [ele_shapes%dims(1)])
    f_ele_shapes => f_ele_shapes_ptr
  else
    f_ele_shapes => null()
  endif
  ! out: f_e_shape 0D_PTR_type
  nullify(f_e_shape)
  if (c_associated(e_shape))   call c_f_pointer(e_shape, f_e_shape)
  ! inout: f_ix_shape_min 0D_NOT_integer
  if (c_associated(ix_shape_min)) then
    call c_f_pointer(ix_shape_min, f_ix_shape_min_ptr)
  else
    f_ix_shape_min_ptr => null()
  endif
  ! in: f_include_undrawn 0D_NOT_logical
  if (c_associated(include_undrawn)) then
    call c_f_pointer(include_undrawn, f_include_undrawn_ptr)
    f_include_undrawn_native = f_include_undrawn_ptr
    f_include_undrawn_native_ptr => f_include_undrawn_native
  else
    f_include_undrawn_native_ptr => null()
  endif
  call tao_ele_shape_info(f_ix_uni, f_ele, f_ele_shapes, f_e_shape, f_label_name, f_y1, f_y2, &
      f_ix_shape_min_ptr, f_include_undrawn_native_ptr)

  ! out: f_e_shape 0D_PTR_type
  e_shape = c_loc(f_e_shape)
  ! out: f_label_name 0D_NOT_character
  call c_f_pointer(label_name, f_label_name_ptr, [len_trim(f_label_name) + 1])
  call to_c_str(f_label_name, f_label_name_ptr)
  ! out: f_y1 0D_NOT_real
  call c_f_pointer(y1, f_y1_ptr)
  f_y1_ptr = f_y1
  ! out: f_y2 0D_NOT_real
  call c_f_pointer(y2, f_y2_ptr)
  f_y2_ptr = f_y2
  ! inout: f_ix_shape_min 0D_NOT_integer
  ! no output conversion for f_ix_shape_min
end subroutine
subroutine fortran_tao_ele_shape_input_to_struct (shape_input, namelist_name, shape_struct) &
    bind(c)

  use array_desc_mod
  use tao_input_struct, only: tao_ele_shape_input
  use tao_struct, only: tao_ele_shape_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: namelist_name
  character(len=4096), target :: f_namelist_name
  character(kind=c_char), pointer :: f_namelist_name_ptr(:)
  character(len=4096), pointer :: f_namelist_name_call_ptr
  ! ** Out parameters **
  type(c_ptr), value :: shape_struct  ! 0D_NOT_type
  type(tao_ele_shape_struct), pointer :: f_shape_struct
  ! ** Inout parameters **
  type(c_ptr), value :: shape_input  ! 0D_NOT_type
  type(tao_ele_shape_input), pointer :: f_shape_input
  ! ** End of parameters **
  ! inout: f_shape_input 0D_NOT_type
  if (.not. c_associated(shape_input)) return
  call c_f_pointer(shape_input, f_shape_input)
  ! in: f_namelist_name 0D_NOT_character
  if (c_associated(namelist_name)) then
    call c_f_pointer(namelist_name, f_namelist_name_ptr, [huge(0)])
    call to_f_str(f_namelist_name_ptr, f_namelist_name)
    f_namelist_name_call_ptr => f_namelist_name
  else
    f_namelist_name_call_ptr => null()
  endif
  ! out: f_shape_struct 0D_NOT_type
  if (.not. c_associated(shape_struct)) return
  call c_f_pointer(shape_struct, f_shape_struct)
  f_shape_struct = tao_ele_shape_input_to_struct(f_shape_input, f_namelist_name_call_ptr)

  ! out: f_shape_struct 0D_NOT_type
  ! TODO may require output conversion? 0D_NOT_type
end subroutine
subroutine fortran_tao_ele_shape_struct_to_input (shape_struct, shape_input) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_ele_shape_struct
  use tao_input_struct, only: tao_ele_shape_input
  implicit none
  ! ** In parameters **
  type(c_ptr), value :: shape_struct  ! 0D_NOT_type
  type(tao_ele_shape_struct), pointer :: f_shape_struct
  ! ** Out parameters **
  type(c_ptr), value :: shape_input  ! 0D_NOT_type
  type(tao_ele_shape_input), pointer :: f_shape_input
  ! ** End of parameters **
  ! in: f_shape_struct 0D_NOT_type
  if (.not. c_associated(shape_struct)) return
  call c_f_pointer(shape_struct, f_shape_struct)
  ! out: f_shape_input 0D_NOT_type
  if (.not. c_associated(shape_input)) return
  call c_f_pointer(shape_input, f_shape_input)
  f_shape_input = tao_ele_shape_struct_to_input(f_shape_struct)

  ! out: f_shape_input 0D_NOT_type
  ! TODO may require output conversion? 0D_NOT_type
end subroutine
subroutine fortran_tao_enum_value_names (who, names, ix_names, ele, switch_attribs) bind(c)

  use array_desc_mod
  use bmad_struct, only: ele_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: who
  character(len=4096), target :: f_who
  character(kind=c_char), pointer :: f_who_ptr(:)
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), intent(in), value :: switch_attribs  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_switch_attribs
  logical, target :: f_switch_attribs_native
  logical, pointer :: f_switch_attribs_native_ptr
  logical(c_bool), pointer :: f_switch_attribs_ptr
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: names
  type(character_container_alloc), pointer :: f_names
  character(200), allocatable :: f_names_local(:)
  type(c_ptr), intent(in), value :: ix_names
  type(integer_container_alloc), pointer :: f_ix_names
  ! ** End of parameters **
  ! in: f_who 0D_NOT_character
  if (.not. c_associated(who)) return
  call c_f_pointer(who, f_who_ptr, [huge(0)])
  call to_f_str(f_who_ptr, f_who)
  !! container character array (1D_ALLOC_character)
  nullify(f_names)
  if (c_associated(names))   call c_f_pointer(names, f_names)
  !! container general array (1D_ALLOC_integer)
  nullify(f_ix_names)
  if (c_associated(ix_names))   call c_f_pointer(ix_names, f_ix_names)
  ! in: f_ele 0D_NOT_type
  nullify(f_ele)
  if (c_associated(ele))   call c_f_pointer(ele, f_ele)
  ! in: f_switch_attribs 0D_NOT_logical
  if (c_associated(switch_attribs)) then
    call c_f_pointer(switch_attribs, f_switch_attribs_ptr)
    f_switch_attribs_native = f_switch_attribs_ptr
    f_switch_attribs_native_ptr => f_switch_attribs_native
  else
    f_switch_attribs_native_ptr => null()
  endif
  call tao_enum_value_names(f_who, f_names_local, f_ix_names%data, f_ele, &
      f_switch_attribs_native_ptr)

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

  use array_desc_mod
  use tao_struct, only: tao_data_struct
  use bmad_struct, only: bunch_params_struct, coord_struct, ele_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), value :: datum  ! 0D_NOT_type
  type(tao_data_struct), pointer :: f_datum
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  type(c_ptr), value :: bunch_params  ! 0D_NOT_type
  type(bunch_params_struct), pointer :: f_bunch_params
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: valid_value  ! 0D_NOT_logical
  logical :: f_valid_value
  logical(c_bool), pointer :: f_valid_value_ptr
  type(c_ptr), intent(in), value :: why_invalid
  character(len=4096), target :: f_why_invalid
  character(kind=c_char), pointer :: f_why_invalid_ptr(:)
  type(c_ptr), intent(in), value :: value  ! 0D_NOT_real
  real(rp) :: f_value
  real(c_double), pointer :: f_value_ptr
  ! ** End of parameters **
  ! in: f_datum 0D_NOT_type
  if (.not. c_associated(datum)) return
  call c_f_pointer(datum, f_datum)
  ! in: f_ele 0D_NOT_type
  if (.not. c_associated(ele)) return
  call c_f_pointer(ele, f_ele)
  ! in: f_orbit 0D_NOT_type
  if (.not. c_associated(orbit)) return
  call c_f_pointer(orbit, f_orbit)
  ! in: f_bunch_params 0D_NOT_type
  if (.not. c_associated(bunch_params)) return
  call c_f_pointer(bunch_params, f_bunch_params)
  f_value = tao_eval_floor_orbit(f_datum, f_ele, f_orbit, f_bunch_params, f_valid_value, &
      f_why_invalid)

  ! out: f_valid_value 0D_NOT_logical
  call c_f_pointer(valid_value, f_valid_value_ptr)
  f_valid_value_ptr = f_valid_value
  ! out: f_why_invalid 0D_NOT_character
  call c_f_pointer(why_invalid, f_why_invalid_ptr, [len_trim(f_why_invalid) + 1])
  call to_c_str(f_why_invalid, f_why_invalid_ptr)
  ! out: f_value 0D_NOT_real
  call c_f_pointer(value, f_value_ptr)
  f_value_ptr = f_value
end subroutine
subroutine fortran_tao_evaluate_a_datum (datum, u, tao_lat, datum_value, valid_value, &
    why_invalid, called_from_lat_calc, print_err) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_data_struct, tao_lattice_struct, tao_universe_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), value :: u  ! 0D_NOT_type
  type(tao_universe_struct), pointer :: f_u
  type(c_ptr), value :: tao_lat  ! 0D_NOT_type
  type(tao_lattice_struct), pointer :: f_tao_lat
  type(c_ptr), intent(in), value :: called_from_lat_calc  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_called_from_lat_calc
  logical, target :: f_called_from_lat_calc_native
  logical, pointer :: f_called_from_lat_calc_native_ptr
  logical(c_bool), pointer :: f_called_from_lat_calc_ptr
  type(c_ptr), intent(in), value :: print_err  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_print_err
  logical, target :: f_print_err_native
  logical, pointer :: f_print_err_native_ptr
  logical(c_bool), pointer :: f_print_err_ptr
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: datum_value  ! 0D_NOT_real
  real(rp) :: f_datum_value
  real(c_double), pointer :: f_datum_value_ptr
  type(c_ptr), intent(in), value :: valid_value  ! 0D_NOT_logical
  logical :: f_valid_value
  logical(c_bool), pointer :: f_valid_value_ptr
  type(c_ptr), intent(in), value :: why_invalid
  character(len=4096), target :: f_why_invalid
  character(kind=c_char), pointer :: f_why_invalid_ptr(:)
  character(len=4096), pointer :: f_why_invalid_call_ptr
  ! ** Inout parameters **
  type(c_ptr), value :: datum  ! 0D_NOT_type
  type(tao_data_struct), pointer :: f_datum
  ! ** End of parameters **
  ! inout: f_datum 0D_NOT_type
  if (.not. c_associated(datum)) return
  call c_f_pointer(datum, f_datum)
  ! in: f_u 0D_NOT_type
  if (.not. c_associated(u)) return
  call c_f_pointer(u, f_u)
  ! in: f_tao_lat 0D_NOT_type
  if (.not. c_associated(tao_lat)) return
  call c_f_pointer(tao_lat, f_tao_lat)
  ! out: f_why_invalid 0D_NOT_character
  if (c_associated(why_invalid)) then
    call c_f_pointer(why_invalid, f_why_invalid_ptr, [huge(0)])
    f_why_invalid_call_ptr => f_why_invalid
  else
    f_why_invalid_call_ptr => null()
  endif
  ! in: f_called_from_lat_calc 0D_NOT_logical
  if (c_associated(called_from_lat_calc)) then
    call c_f_pointer(called_from_lat_calc, f_called_from_lat_calc_ptr)
    f_called_from_lat_calc_native = f_called_from_lat_calc_ptr
    f_called_from_lat_calc_native_ptr => f_called_from_lat_calc_native
  else
    f_called_from_lat_calc_native_ptr => null()
  endif
  ! in: f_print_err 0D_NOT_logical
  if (c_associated(print_err)) then
    call c_f_pointer(print_err, f_print_err_ptr)
    f_print_err_native = f_print_err_ptr
    f_print_err_native_ptr => f_print_err_native
  else
    f_print_err_native_ptr => null()
  endif
  call tao_evaluate_a_datum(f_datum, f_u, f_tao_lat, f_datum_value, f_valid_value, &
      f_why_invalid_call_ptr, f_called_from_lat_calc_native_ptr, f_print_err_native_ptr)

  ! out: f_datum_value 0D_NOT_real
  call c_f_pointer(datum_value, f_datum_value_ptr)
  f_datum_value_ptr = f_datum_value
  ! out: f_valid_value 0D_NOT_logical
  call c_f_pointer(valid_value, f_valid_value_ptr)
  f_valid_value_ptr = f_valid_value
  ! out: f_why_invalid 0D_NOT_character
  if (c_associated(why_invalid)) then
    call c_f_pointer(why_invalid, f_why_invalid_ptr, [len_trim(f_why_invalid) + 1])
    call to_c_str(f_why_invalid, f_why_invalid_ptr)
  endif
end subroutine
subroutine fortran_tao_evaluate_datum_at_s (datum, tao_lat, ele, ele_ref, valid_value, err_str, &
    bad_datum, value) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_data_struct, tao_lattice_struct
  use bmad_struct, only: ele_struct
  implicit none
  ! ** In parameters **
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
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: err_str
  character(len=4096), target :: f_err_str
  character(kind=c_char), pointer :: f_err_str_ptr(:)
  type(c_ptr), intent(in), value :: bad_datum  ! 0D_NOT_logical
  logical :: f_bad_datum
  logical(c_bool), pointer :: f_bad_datum_ptr
  type(c_ptr), intent(in), value :: value  ! 0D_NOT_real
  real(rp) :: f_value
  real(c_double), pointer :: f_value_ptr
  ! ** End of parameters **
  ! in: f_datum 0D_NOT_type
  if (.not. c_associated(datum)) return
  call c_f_pointer(datum, f_datum)
  ! in: f_tao_lat 0D_NOT_type
  if (.not. c_associated(tao_lat)) return
  call c_f_pointer(tao_lat, f_tao_lat)
  ! in: f_ele 0D_PTR_type
  if (.not. c_associated(ele)) return
  call c_f_pointer(ele, f_ele)
  ! in: f_ele_ref 0D_PTR_type
  if (.not. c_associated(ele_ref)) return
  call c_f_pointer(ele_ref, f_ele_ref)
  ! in: f_valid_value 0D_NOT_logical
  f_valid_value = valid_value
  f_value = tao_evaluate_datum_at_s(f_datum, f_tao_lat, f_ele, f_ele_ref, f_valid_value, &
      f_err_str, f_bad_datum)

  ! out: f_err_str 0D_NOT_character
  call c_f_pointer(err_str, f_err_str_ptr, [len_trim(f_err_str) + 1])
  call to_c_str(f_err_str, f_err_str_ptr)
  ! out: f_bad_datum 0D_NOT_logical
  call c_f_pointer(bad_datum, f_bad_datum_ptr)
  f_bad_datum_ptr = f_bad_datum
  ! out: f_value 0D_NOT_real
  call c_f_pointer(value, f_value_ptr)
  f_value_ptr = f_value
end subroutine
subroutine fortran_tao_evaluate_element_parameters (err, param_name, values, print_err, &
    dflt_ele, dflt_source, dflt_component, dflt_uni, dflt_eval_point, info, drop_slaves) &
    bind(c)

  use array_desc_mod
  use bmad_struct, only: ele_struct
  use tao_struct, only: tao_expression_info_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: param_name
  character(len=4096), target :: f_param_name
  character(kind=c_char), pointer :: f_param_name_ptr(:)
  logical(c_bool) :: print_err  ! 0D_NOT_logical
  logical :: f_print_err
  type(c_ptr), value :: dflt_ele  ! 0D_PTR_type
  type(ele_struct), pointer :: f_dflt_ele
  type(c_ptr), intent(in), value :: dflt_source
  character(len=4096), target :: f_dflt_source
  character(kind=c_char), pointer :: f_dflt_source_ptr(:)
  type(c_ptr), intent(in), value :: dflt_component
  character(len=4096), target :: f_dflt_component
  character(kind=c_char), pointer :: f_dflt_component_ptr(:)
  character(len=4096), pointer :: f_dflt_component_call_ptr
  type(c_ptr), intent(in), value :: dflt_uni  ! 0D_NOT_integer
  integer(c_int) :: f_dflt_uni
  integer(c_int), pointer :: f_dflt_uni_ptr
  type(c_ptr), intent(in), value :: dflt_eval_point  ! 0D_NOT_integer
  integer(c_int) :: f_dflt_eval_point
  integer(c_int), pointer :: f_dflt_eval_point_ptr
  type(c_ptr), intent(in), value :: drop_slaves  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_drop_slaves
  logical, target :: f_drop_slaves_native
  logical, pointer :: f_drop_slaves_native_ptr
  logical(c_bool), pointer :: f_drop_slaves_ptr
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: err  ! 0D_NOT_logical
  logical :: f_err
  logical(c_bool), pointer :: f_err_ptr
  type(c_ptr), intent(in), value :: values
  type(real_container_alloc), pointer :: f_values
  type(c_ptr), intent(in), value :: info
  type(tao_expression_info_struct_container_alloc), pointer :: f_info
  ! ** End of parameters **
  ! in: f_param_name 0D_NOT_character
  if (.not. c_associated(param_name)) return
  call c_f_pointer(param_name, f_param_name_ptr, [huge(0)])
  call to_f_str(f_param_name_ptr, f_param_name)
  !! container general array (1D_ALLOC_real)
  nullify(f_values)
  if (c_associated(values))   call c_f_pointer(values, f_values)
  ! in: f_print_err 0D_NOT_logical
  f_print_err = print_err
  ! in: f_dflt_ele 0D_PTR_type
  nullify(f_dflt_ele)
  if (c_associated(dflt_ele))   call c_f_pointer(dflt_ele, f_dflt_ele)
  ! in: f_dflt_source 0D_NOT_character
  if (.not. c_associated(dflt_source)) return
  call c_f_pointer(dflt_source, f_dflt_source_ptr, [huge(0)])
  call to_f_str(f_dflt_source_ptr, f_dflt_source)
  ! in: f_dflt_component 0D_NOT_character
  if (c_associated(dflt_component)) then
    call c_f_pointer(dflt_component, f_dflt_component_ptr, [huge(0)])
    call to_f_str(f_dflt_component_ptr, f_dflt_component)
    f_dflt_component_call_ptr => f_dflt_component
  else
    f_dflt_component_call_ptr => null()
  endif
  ! in: f_dflt_uni 0D_NOT_integer
  if (c_associated(dflt_uni)) then
    call c_f_pointer(dflt_uni, f_dflt_uni_ptr)
  else
    f_dflt_uni_ptr => null()
  endif
  ! in: f_dflt_eval_point 0D_NOT_integer
  if (c_associated(dflt_eval_point)) then
    call c_f_pointer(dflt_eval_point, f_dflt_eval_point_ptr)
  else
    f_dflt_eval_point_ptr => null()
  endif
  !! container type array (1D_ALLOC_type)
  nullify(f_info)
  if (c_associated(info))   call c_f_pointer(info, f_info)
  ! in: f_drop_slaves 0D_NOT_logical
  if (c_associated(drop_slaves)) then
    call c_f_pointer(drop_slaves, f_drop_slaves_ptr)
    f_drop_slaves_native = f_drop_slaves_ptr
    f_drop_slaves_native_ptr => f_drop_slaves_native
  else
    f_drop_slaves_native_ptr => null()
  endif
  call tao_evaluate_element_parameters(f_err, f_param_name, f_values%data, f_print_err, &
      f_dflt_ele, f_dflt_source, f_dflt_component_call_ptr, f_dflt_uni_ptr, &
      f_dflt_eval_point_ptr, f_info%data, f_drop_slaves_native_ptr)

  ! out: f_err 0D_NOT_logical
  call c_f_pointer(err, f_err_ptr)
  f_err_ptr = f_err
end subroutine
subroutine fortran_tao_evaluate_expression (expression, n_size, use_good_user, value, err_flag, &
    print_err, info, stack, dflt_component, dflt_source, dflt_ele_ref, dflt_ele_start, &
    dflt_ele, dflt_dat_or_var_index, dflt_uni, dflt_eval_point, dflt_s_offset, dflt_orbit, &
    datum) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_data_struct, tao_eval_node_struct, tao_expression_info_struct
  use bmad_struct, only: coord_struct, ele_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: expression
  character(len=4096), target :: f_expression
  character(kind=c_char), pointer :: f_expression_ptr(:)
  integer(c_int) :: n_size  ! 0D_NOT_integer
  integer :: f_n_size
  logical(c_bool) :: use_good_user  ! 0D_NOT_logical
  logical :: f_use_good_user
  type(c_ptr), intent(in), value :: print_err  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_print_err
  logical, target :: f_print_err_native
  logical, pointer :: f_print_err_native_ptr
  logical(c_bool), pointer :: f_print_err_ptr
  type(c_ptr), intent(in), value :: dflt_component
  character(len=4096), target :: f_dflt_component
  character(kind=c_char), pointer :: f_dflt_component_ptr(:)
  character(len=4096), pointer :: f_dflt_component_call_ptr
  type(c_ptr), intent(in), value :: dflt_source
  character(len=4096), target :: f_dflt_source
  character(kind=c_char), pointer :: f_dflt_source_ptr(:)
  character(len=4096), pointer :: f_dflt_source_call_ptr
  type(c_ptr), value :: dflt_ele_ref  ! 0D_PTR_type
  type(ele_struct), pointer :: f_dflt_ele_ref
  type(c_ptr), value :: dflt_ele_start  ! 0D_PTR_type
  type(ele_struct), pointer :: f_dflt_ele_start
  type(c_ptr), value :: dflt_ele  ! 0D_PTR_type
  type(ele_struct), pointer :: f_dflt_ele
  type(c_ptr), intent(in), value :: dflt_dat_or_var_index
  character(len=4096), target :: f_dflt_dat_or_var_index
  character(kind=c_char), pointer :: f_dflt_dat_or_var_index_ptr(:)
  character(len=4096), pointer :: f_dflt_dat_or_var_index_call_ptr
  type(c_ptr), intent(in), value :: dflt_uni  ! 0D_NOT_integer
  integer(c_int) :: f_dflt_uni
  integer(c_int), pointer :: f_dflt_uni_ptr
  type(c_ptr), intent(in), value :: dflt_eval_point  ! 0D_NOT_integer
  integer(c_int) :: f_dflt_eval_point
  integer(c_int), pointer :: f_dflt_eval_point_ptr
  type(c_ptr), intent(in), value :: dflt_s_offset  ! 0D_NOT_real
  real(c_double) :: f_dflt_s_offset
  real(c_double), pointer :: f_dflt_s_offset_ptr
  type(c_ptr), value :: dflt_orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_dflt_orbit
  type(c_ptr), value :: datum  ! 0D_NOT_type
  type(tao_data_struct), pointer :: f_datum
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: value
  type(real_container_alloc), pointer :: f_value
  type(c_ptr), intent(in), value :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  logical(c_bool), pointer :: f_err_flag_ptr
  type(c_ptr), intent(in), value :: info
  type(tao_expression_info_struct_container_alloc), pointer :: f_info
  type(c_ptr), intent(in), value :: stack
  type(tao_eval_node_struct_container_alloc), pointer :: f_stack
  ! ** End of parameters **
  ! in: f_expression 0D_NOT_character
  if (.not. c_associated(expression)) then
    call c_f_pointer(err_flag, f_err_flag_ptr)
    f_err_flag_ptr = .true.
    return
  endif
  call c_f_pointer(expression, f_expression_ptr, [huge(0)])
  call to_f_str(f_expression_ptr, f_expression)
  ! in: f_n_size 0D_NOT_integer
  f_n_size = n_size
  ! in: f_use_good_user 0D_NOT_logical
  f_use_good_user = use_good_user
  !! container general array (1D_ALLOC_real)
  nullify(f_value)
  if (c_associated(value))   call c_f_pointer(value, f_value)
  ! in: f_print_err 0D_NOT_logical
  if (c_associated(print_err)) then
    call c_f_pointer(print_err, f_print_err_ptr)
    f_print_err_native = f_print_err_ptr
    f_print_err_native_ptr => f_print_err_native
  else
    f_print_err_native_ptr => null()
  endif
  !! container type array (1D_ALLOC_type)
  nullify(f_info)
  if (c_associated(info))   call c_f_pointer(info, f_info)
  !! container type array (1D_ALLOC_type)
  nullify(f_stack)
  if (c_associated(stack))   call c_f_pointer(stack, f_stack)
  ! in: f_dflt_component 0D_NOT_character
  if (c_associated(dflt_component)) then
    call c_f_pointer(dflt_component, f_dflt_component_ptr, [huge(0)])
    call to_f_str(f_dflt_component_ptr, f_dflt_component)
    f_dflt_component_call_ptr => f_dflt_component
  else
    f_dflt_component_call_ptr => null()
  endif
  ! in: f_dflt_source 0D_NOT_character
  if (c_associated(dflt_source)) then
    call c_f_pointer(dflt_source, f_dflt_source_ptr, [huge(0)])
    call to_f_str(f_dflt_source_ptr, f_dflt_source)
    f_dflt_source_call_ptr => f_dflt_source
  else
    f_dflt_source_call_ptr => null()
  endif
  ! in: f_dflt_ele_ref 0D_PTR_type
  nullify(f_dflt_ele_ref)
  if (c_associated(dflt_ele_ref))   call c_f_pointer(dflt_ele_ref, f_dflt_ele_ref)
  ! in: f_dflt_ele_start 0D_PTR_type
  nullify(f_dflt_ele_start)
  if (c_associated(dflt_ele_start))   call c_f_pointer(dflt_ele_start, f_dflt_ele_start)
  ! in: f_dflt_ele 0D_PTR_type
  nullify(f_dflt_ele)
  if (c_associated(dflt_ele))   call c_f_pointer(dflt_ele, f_dflt_ele)
  ! in: f_dflt_dat_or_var_index 0D_NOT_character
  if (c_associated(dflt_dat_or_var_index)) then
    call c_f_pointer(dflt_dat_or_var_index, f_dflt_dat_or_var_index_ptr, [huge(0)])
    call to_f_str(f_dflt_dat_or_var_index_ptr, f_dflt_dat_or_var_index)
    f_dflt_dat_or_var_index_call_ptr => f_dflt_dat_or_var_index
  else
    f_dflt_dat_or_var_index_call_ptr => null()
  endif
  ! in: f_dflt_uni 0D_NOT_integer
  if (c_associated(dflt_uni)) then
    call c_f_pointer(dflt_uni, f_dflt_uni_ptr)
  else
    f_dflt_uni_ptr => null()
  endif
  ! in: f_dflt_eval_point 0D_NOT_integer
  if (c_associated(dflt_eval_point)) then
    call c_f_pointer(dflt_eval_point, f_dflt_eval_point_ptr)
  else
    f_dflt_eval_point_ptr => null()
  endif
  ! in: f_dflt_s_offset 0D_NOT_real
  if (c_associated(dflt_s_offset)) then
    call c_f_pointer(dflt_s_offset, f_dflt_s_offset_ptr)
  else
    f_dflt_s_offset_ptr => null()
  endif
  ! in: f_dflt_orbit 0D_NOT_type
  nullify(f_dflt_orbit)
  if (c_associated(dflt_orbit))   call c_f_pointer(dflt_orbit, f_dflt_orbit)
  ! in: f_datum 0D_NOT_type
  nullify(f_datum)
  if (c_associated(datum))   call c_f_pointer(datum, f_datum)
  call tao_evaluate_expression(f_expression, f_n_size, f_use_good_user, f_value%data, &
      f_err_flag, f_print_err_native_ptr, f_info%data, f_stack%data, f_dflt_component_call_ptr, &
      f_dflt_source_call_ptr, f_dflt_ele_ref, f_dflt_ele_start, f_dflt_ele, &
      f_dflt_dat_or_var_index_call_ptr, f_dflt_uni_ptr, f_dflt_eval_point_ptr, &
      f_dflt_s_offset_ptr, f_dflt_orbit, f_datum)

  ! out: f_err_flag 0D_NOT_logical
  call c_f_pointer(err_flag, f_err_flag_ptr)
  f_err_flag_ptr = f_err_flag
end subroutine
subroutine fortran_tao_evaluate_expression_new (expression, n_size, use_good_user, value, &
    err_flag, print_err, info, stack, dflt_component, dflt_source, dflt_ele_ref, &
    dflt_ele_start, dflt_ele, dflt_dat_or_var_index, dflt_uni, dflt_eval_point, dflt_s_offset, &
    dflt_orbit, datum) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_data_struct, tao_eval_node_struct, tao_expression_info_struct
  use bmad_struct, only: coord_struct, ele_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: expression
  character(len=4096), target :: f_expression
  character(kind=c_char), pointer :: f_expression_ptr(:)
  integer(c_int) :: n_size  ! 0D_NOT_integer
  integer :: f_n_size
  logical(c_bool) :: use_good_user  ! 0D_NOT_logical
  logical :: f_use_good_user
  type(c_ptr), intent(in), value :: print_err  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_print_err
  logical, target :: f_print_err_native
  logical, pointer :: f_print_err_native_ptr
  logical(c_bool), pointer :: f_print_err_ptr
  type(c_ptr), intent(in), value :: dflt_component
  character(len=4096), target :: f_dflt_component
  character(kind=c_char), pointer :: f_dflt_component_ptr(:)
  character(len=4096), pointer :: f_dflt_component_call_ptr
  type(c_ptr), intent(in), value :: dflt_source
  character(len=4096), target :: f_dflt_source
  character(kind=c_char), pointer :: f_dflt_source_ptr(:)
  character(len=4096), pointer :: f_dflt_source_call_ptr
  type(c_ptr), value :: dflt_ele_ref  ! 0D_PTR_type
  type(ele_struct), pointer :: f_dflt_ele_ref
  type(c_ptr), value :: dflt_ele_start  ! 0D_PTR_type
  type(ele_struct), pointer :: f_dflt_ele_start
  type(c_ptr), value :: dflt_ele  ! 0D_PTR_type
  type(ele_struct), pointer :: f_dflt_ele
  type(c_ptr), intent(in), value :: dflt_dat_or_var_index
  character(len=4096), target :: f_dflt_dat_or_var_index
  character(kind=c_char), pointer :: f_dflt_dat_or_var_index_ptr(:)
  character(len=4096), pointer :: f_dflt_dat_or_var_index_call_ptr
  type(c_ptr), intent(in), value :: dflt_uni  ! 0D_NOT_integer
  integer(c_int) :: f_dflt_uni
  integer(c_int), pointer :: f_dflt_uni_ptr
  type(c_ptr), intent(in), value :: dflt_eval_point  ! 0D_NOT_integer
  integer(c_int) :: f_dflt_eval_point
  integer(c_int), pointer :: f_dflt_eval_point_ptr
  type(c_ptr), intent(in), value :: dflt_s_offset  ! 0D_NOT_real
  real(c_double) :: f_dflt_s_offset
  real(c_double), pointer :: f_dflt_s_offset_ptr
  type(c_ptr), value :: dflt_orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_dflt_orbit
  type(c_ptr), value :: datum  ! 0D_NOT_type
  type(tao_data_struct), pointer :: f_datum
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: value
  type(real_container_alloc), pointer :: f_value
  type(c_ptr), intent(in), value :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  logical(c_bool), pointer :: f_err_flag_ptr
  type(c_ptr), intent(in), value :: info
  type(tao_expression_info_struct_container_alloc), pointer :: f_info
  type(c_ptr), intent(in), value :: stack
  type(tao_eval_node_struct_container_alloc), pointer :: f_stack
  ! ** End of parameters **
  ! in: f_expression 0D_NOT_character
  if (.not. c_associated(expression)) then
    call c_f_pointer(err_flag, f_err_flag_ptr)
    f_err_flag_ptr = .true.
    return
  endif
  call c_f_pointer(expression, f_expression_ptr, [huge(0)])
  call to_f_str(f_expression_ptr, f_expression)
  ! in: f_n_size 0D_NOT_integer
  f_n_size = n_size
  ! in: f_use_good_user 0D_NOT_logical
  f_use_good_user = use_good_user
  !! container general array (1D_ALLOC_real)
  nullify(f_value)
  if (c_associated(value))   call c_f_pointer(value, f_value)
  ! in: f_print_err 0D_NOT_logical
  if (c_associated(print_err)) then
    call c_f_pointer(print_err, f_print_err_ptr)
    f_print_err_native = f_print_err_ptr
    f_print_err_native_ptr => f_print_err_native
  else
    f_print_err_native_ptr => null()
  endif
  !! container type array (1D_ALLOC_type)
  nullify(f_info)
  if (c_associated(info))   call c_f_pointer(info, f_info)
  !! container type array (1D_ALLOC_type)
  nullify(f_stack)
  if (c_associated(stack))   call c_f_pointer(stack, f_stack)
  ! in: f_dflt_component 0D_NOT_character
  if (c_associated(dflt_component)) then
    call c_f_pointer(dflt_component, f_dflt_component_ptr, [huge(0)])
    call to_f_str(f_dflt_component_ptr, f_dflt_component)
    f_dflt_component_call_ptr => f_dflt_component
  else
    f_dflt_component_call_ptr => null()
  endif
  ! in: f_dflt_source 0D_NOT_character
  if (c_associated(dflt_source)) then
    call c_f_pointer(dflt_source, f_dflt_source_ptr, [huge(0)])
    call to_f_str(f_dflt_source_ptr, f_dflt_source)
    f_dflt_source_call_ptr => f_dflt_source
  else
    f_dflt_source_call_ptr => null()
  endif
  ! in: f_dflt_ele_ref 0D_PTR_type
  nullify(f_dflt_ele_ref)
  if (c_associated(dflt_ele_ref))   call c_f_pointer(dflt_ele_ref, f_dflt_ele_ref)
  ! in: f_dflt_ele_start 0D_PTR_type
  nullify(f_dflt_ele_start)
  if (c_associated(dflt_ele_start))   call c_f_pointer(dflt_ele_start, f_dflt_ele_start)
  ! in: f_dflt_ele 0D_PTR_type
  nullify(f_dflt_ele)
  if (c_associated(dflt_ele))   call c_f_pointer(dflt_ele, f_dflt_ele)
  ! in: f_dflt_dat_or_var_index 0D_NOT_character
  if (c_associated(dflt_dat_or_var_index)) then
    call c_f_pointer(dflt_dat_or_var_index, f_dflt_dat_or_var_index_ptr, [huge(0)])
    call to_f_str(f_dflt_dat_or_var_index_ptr, f_dflt_dat_or_var_index)
    f_dflt_dat_or_var_index_call_ptr => f_dflt_dat_or_var_index
  else
    f_dflt_dat_or_var_index_call_ptr => null()
  endif
  ! in: f_dflt_uni 0D_NOT_integer
  if (c_associated(dflt_uni)) then
    call c_f_pointer(dflt_uni, f_dflt_uni_ptr)
  else
    f_dflt_uni_ptr => null()
  endif
  ! in: f_dflt_eval_point 0D_NOT_integer
  if (c_associated(dflt_eval_point)) then
    call c_f_pointer(dflt_eval_point, f_dflt_eval_point_ptr)
  else
    f_dflt_eval_point_ptr => null()
  endif
  ! in: f_dflt_s_offset 0D_NOT_real
  if (c_associated(dflt_s_offset)) then
    call c_f_pointer(dflt_s_offset, f_dflt_s_offset_ptr)
  else
    f_dflt_s_offset_ptr => null()
  endif
  ! in: f_dflt_orbit 0D_NOT_type
  nullify(f_dflt_orbit)
  if (c_associated(dflt_orbit))   call c_f_pointer(dflt_orbit, f_dflt_orbit)
  ! in: f_datum 0D_NOT_type
  nullify(f_datum)
  if (c_associated(datum))   call c_f_pointer(datum, f_datum)
  call tao_evaluate_expression_new(f_expression, f_n_size, f_use_good_user, f_value%data, &
      f_err_flag, f_print_err_native_ptr, f_info%data, f_stack%data, f_dflt_component_call_ptr, &
      f_dflt_source_call_ptr, f_dflt_ele_ref, f_dflt_ele_start, f_dflt_ele, &
      f_dflt_dat_or_var_index_call_ptr, f_dflt_uni_ptr, f_dflt_eval_point_ptr, &
      f_dflt_s_offset_ptr, f_dflt_orbit, f_datum)

  ! out: f_err_flag 0D_NOT_logical
  call c_f_pointer(err_flag, f_err_flag_ptr)
  f_err_flag_ptr = f_err_flag
end subroutine
subroutine fortran_tao_evaluate_expression_old (expression, n_size, use_good_user, value, &
    err_flag, print_err, info, stack, dflt_component, dflt_source, dflt_ele_ref, &
    dflt_ele_start, dflt_ele, dflt_dat_or_var_index, dflt_uni, dflt_eval_point, dflt_s_offset, &
    dflt_orbit, datum) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_data_struct, tao_eval_node_struct, tao_expression_info_struct
  use bmad_struct, only: coord_struct, ele_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: expression
  character(len=4096), target :: f_expression
  character(kind=c_char), pointer :: f_expression_ptr(:)
  integer(c_int) :: n_size  ! 0D_NOT_integer
  integer :: f_n_size
  logical(c_bool) :: use_good_user  ! 0D_NOT_logical
  logical :: f_use_good_user
  type(c_ptr), intent(in), value :: print_err  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_print_err
  logical, target :: f_print_err_native
  logical, pointer :: f_print_err_native_ptr
  logical(c_bool), pointer :: f_print_err_ptr
  type(c_ptr), intent(in), value :: dflt_component
  character(len=4096), target :: f_dflt_component
  character(kind=c_char), pointer :: f_dflt_component_ptr(:)
  character(len=4096), pointer :: f_dflt_component_call_ptr
  type(c_ptr), intent(in), value :: dflt_source
  character(len=4096), target :: f_dflt_source
  character(kind=c_char), pointer :: f_dflt_source_ptr(:)
  character(len=4096), pointer :: f_dflt_source_call_ptr
  type(c_ptr), value :: dflt_ele_ref  ! 0D_PTR_type
  type(ele_struct), pointer :: f_dflt_ele_ref
  type(c_ptr), value :: dflt_ele_start  ! 0D_PTR_type
  type(ele_struct), pointer :: f_dflt_ele_start
  type(c_ptr), value :: dflt_ele  ! 0D_PTR_type
  type(ele_struct), pointer :: f_dflt_ele
  type(c_ptr), intent(in), value :: dflt_dat_or_var_index
  character(len=4096), target :: f_dflt_dat_or_var_index
  character(kind=c_char), pointer :: f_dflt_dat_or_var_index_ptr(:)
  character(len=4096), pointer :: f_dflt_dat_or_var_index_call_ptr
  type(c_ptr), intent(in), value :: dflt_uni  ! 0D_NOT_integer
  integer(c_int) :: f_dflt_uni
  integer(c_int), pointer :: f_dflt_uni_ptr
  type(c_ptr), intent(in), value :: dflt_eval_point  ! 0D_NOT_integer
  integer(c_int) :: f_dflt_eval_point
  integer(c_int), pointer :: f_dflt_eval_point_ptr
  type(c_ptr), intent(in), value :: dflt_s_offset  ! 0D_NOT_real
  real(c_double) :: f_dflt_s_offset
  real(c_double), pointer :: f_dflt_s_offset_ptr
  type(c_ptr), value :: dflt_orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_dflt_orbit
  type(c_ptr), value :: datum  ! 0D_NOT_type
  type(tao_data_struct), pointer :: f_datum
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: value
  type(real_container_alloc), pointer :: f_value
  type(c_ptr), intent(in), value :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  logical(c_bool), pointer :: f_err_flag_ptr
  type(c_ptr), intent(in), value :: info
  type(tao_expression_info_struct_container_alloc), pointer :: f_info
  type(c_ptr), intent(in), value :: stack
  type(tao_eval_node_struct_container_alloc), pointer :: f_stack
  ! ** End of parameters **
  ! in: f_expression 0D_NOT_character
  if (.not. c_associated(expression)) then
    call c_f_pointer(err_flag, f_err_flag_ptr)
    f_err_flag_ptr = .true.
    return
  endif
  call c_f_pointer(expression, f_expression_ptr, [huge(0)])
  call to_f_str(f_expression_ptr, f_expression)
  ! in: f_n_size 0D_NOT_integer
  f_n_size = n_size
  ! in: f_use_good_user 0D_NOT_logical
  f_use_good_user = use_good_user
  !! container general array (1D_ALLOC_real)
  nullify(f_value)
  if (c_associated(value))   call c_f_pointer(value, f_value)
  ! in: f_print_err 0D_NOT_logical
  if (c_associated(print_err)) then
    call c_f_pointer(print_err, f_print_err_ptr)
    f_print_err_native = f_print_err_ptr
    f_print_err_native_ptr => f_print_err_native
  else
    f_print_err_native_ptr => null()
  endif
  !! container type array (1D_ALLOC_type)
  nullify(f_info)
  if (c_associated(info))   call c_f_pointer(info, f_info)
  !! container type array (1D_ALLOC_type)
  nullify(f_stack)
  if (c_associated(stack))   call c_f_pointer(stack, f_stack)
  ! in: f_dflt_component 0D_NOT_character
  if (c_associated(dflt_component)) then
    call c_f_pointer(dflt_component, f_dflt_component_ptr, [huge(0)])
    call to_f_str(f_dflt_component_ptr, f_dflt_component)
    f_dflt_component_call_ptr => f_dflt_component
  else
    f_dflt_component_call_ptr => null()
  endif
  ! in: f_dflt_source 0D_NOT_character
  if (c_associated(dflt_source)) then
    call c_f_pointer(dflt_source, f_dflt_source_ptr, [huge(0)])
    call to_f_str(f_dflt_source_ptr, f_dflt_source)
    f_dflt_source_call_ptr => f_dflt_source
  else
    f_dflt_source_call_ptr => null()
  endif
  ! in: f_dflt_ele_ref 0D_PTR_type
  nullify(f_dflt_ele_ref)
  if (c_associated(dflt_ele_ref))   call c_f_pointer(dflt_ele_ref, f_dflt_ele_ref)
  ! in: f_dflt_ele_start 0D_PTR_type
  nullify(f_dflt_ele_start)
  if (c_associated(dflt_ele_start))   call c_f_pointer(dflt_ele_start, f_dflt_ele_start)
  ! in: f_dflt_ele 0D_PTR_type
  nullify(f_dflt_ele)
  if (c_associated(dflt_ele))   call c_f_pointer(dflt_ele, f_dflt_ele)
  ! in: f_dflt_dat_or_var_index 0D_NOT_character
  if (c_associated(dflt_dat_or_var_index)) then
    call c_f_pointer(dflt_dat_or_var_index, f_dflt_dat_or_var_index_ptr, [huge(0)])
    call to_f_str(f_dflt_dat_or_var_index_ptr, f_dflt_dat_or_var_index)
    f_dflt_dat_or_var_index_call_ptr => f_dflt_dat_or_var_index
  else
    f_dflt_dat_or_var_index_call_ptr => null()
  endif
  ! in: f_dflt_uni 0D_NOT_integer
  if (c_associated(dflt_uni)) then
    call c_f_pointer(dflt_uni, f_dflt_uni_ptr)
  else
    f_dflt_uni_ptr => null()
  endif
  ! in: f_dflt_eval_point 0D_NOT_integer
  if (c_associated(dflt_eval_point)) then
    call c_f_pointer(dflt_eval_point, f_dflt_eval_point_ptr)
  else
    f_dflt_eval_point_ptr => null()
  endif
  ! in: f_dflt_s_offset 0D_NOT_real
  if (c_associated(dflt_s_offset)) then
    call c_f_pointer(dflt_s_offset, f_dflt_s_offset_ptr)
  else
    f_dflt_s_offset_ptr => null()
  endif
  ! in: f_dflt_orbit 0D_NOT_type
  nullify(f_dflt_orbit)
  if (c_associated(dflt_orbit))   call c_f_pointer(dflt_orbit, f_dflt_orbit)
  ! in: f_datum 0D_NOT_type
  nullify(f_datum)
  if (c_associated(datum))   call c_f_pointer(datum, f_datum)
  call tao_evaluate_expression_old(f_expression, f_n_size, f_use_good_user, f_value%data, &
      f_err_flag, f_print_err_native_ptr, f_info%data, f_stack%data, f_dflt_component_call_ptr, &
      f_dflt_source_call_ptr, f_dflt_ele_ref, f_dflt_ele_start, f_dflt_ele, &
      f_dflt_dat_or_var_index_call_ptr, f_dflt_uni_ptr, f_dflt_eval_point_ptr, &
      f_dflt_s_offset_ptr, f_dflt_orbit, f_datum)

  ! out: f_err_flag 0D_NOT_logical
  call c_f_pointer(err_flag, f_err_flag_ptr)
  f_err_flag_ptr = f_err_flag
end subroutine
subroutine fortran_tao_evaluate_lat_or_beam_data (err, data_name, values, print_err, &
    default_source, dflt_ele_ref, dflt_ele_start, dflt_ele, dflt_component, dflt_uni, &
    dflt_eval_point, dflt_s_offset) bind(c)

  use array_desc_mod
  use bmad_struct, only: ele_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: data_name
  character(len=4096), target :: f_data_name
  character(kind=c_char), pointer :: f_data_name_ptr(:)
  logical(c_bool) :: print_err  ! 0D_NOT_logical
  logical :: f_print_err
  type(c_ptr), intent(in), value :: default_source
  character(len=4096), target :: f_default_source
  character(kind=c_char), pointer :: f_default_source_ptr(:)
  type(c_ptr), value :: dflt_ele_ref  ! 0D_PTR_type
  type(ele_struct), pointer :: f_dflt_ele_ref
  type(c_ptr), value :: dflt_ele_start  ! 0D_PTR_type
  type(ele_struct), pointer :: f_dflt_ele_start
  type(c_ptr), value :: dflt_ele  ! 0D_PTR_type
  type(ele_struct), pointer :: f_dflt_ele
  type(c_ptr), intent(in), value :: dflt_component
  character(len=4096), target :: f_dflt_component
  character(kind=c_char), pointer :: f_dflt_component_ptr(:)
  character(len=4096), pointer :: f_dflt_component_call_ptr
  type(c_ptr), intent(in), value :: dflt_uni  ! 0D_NOT_integer
  integer(c_int) :: f_dflt_uni
  integer(c_int), pointer :: f_dflt_uni_ptr
  type(c_ptr), intent(in), value :: dflt_eval_point  ! 0D_NOT_integer
  integer(c_int) :: f_dflt_eval_point
  integer(c_int), pointer :: f_dflt_eval_point_ptr
  type(c_ptr), intent(in), value :: dflt_s_offset  ! 0D_NOT_real
  real(c_double) :: f_dflt_s_offset
  real(c_double), pointer :: f_dflt_s_offset_ptr
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: err  ! 0D_NOT_logical
  logical :: f_err
  logical(c_bool), pointer :: f_err_ptr
  type(c_ptr), intent(in), value :: values
  type(real_container_alloc), pointer :: f_values
  ! ** End of parameters **
  ! in: f_data_name 0D_NOT_character
  if (.not. c_associated(data_name)) return
  call c_f_pointer(data_name, f_data_name_ptr, [huge(0)])
  call to_f_str(f_data_name_ptr, f_data_name)
  !! container general array (1D_ALLOC_real)
  nullify(f_values)
  if (c_associated(values))   call c_f_pointer(values, f_values)
  ! in: f_print_err 0D_NOT_logical
  f_print_err = print_err
  ! in: f_default_source 0D_NOT_character
  if (.not. c_associated(default_source)) return
  call c_f_pointer(default_source, f_default_source_ptr, [huge(0)])
  call to_f_str(f_default_source_ptr, f_default_source)
  ! in: f_dflt_ele_ref 0D_PTR_type
  nullify(f_dflt_ele_ref)
  if (c_associated(dflt_ele_ref))   call c_f_pointer(dflt_ele_ref, f_dflt_ele_ref)
  ! in: f_dflt_ele_start 0D_PTR_type
  nullify(f_dflt_ele_start)
  if (c_associated(dflt_ele_start))   call c_f_pointer(dflt_ele_start, f_dflt_ele_start)
  ! in: f_dflt_ele 0D_PTR_type
  nullify(f_dflt_ele)
  if (c_associated(dflt_ele))   call c_f_pointer(dflt_ele, f_dflt_ele)
  ! in: f_dflt_component 0D_NOT_character
  if (c_associated(dflt_component)) then
    call c_f_pointer(dflt_component, f_dflt_component_ptr, [huge(0)])
    call to_f_str(f_dflt_component_ptr, f_dflt_component)
    f_dflt_component_call_ptr => f_dflt_component
  else
    f_dflt_component_call_ptr => null()
  endif
  ! in: f_dflt_uni 0D_NOT_integer
  if (c_associated(dflt_uni)) then
    call c_f_pointer(dflt_uni, f_dflt_uni_ptr)
  else
    f_dflt_uni_ptr => null()
  endif
  ! in: f_dflt_eval_point 0D_NOT_integer
  if (c_associated(dflt_eval_point)) then
    call c_f_pointer(dflt_eval_point, f_dflt_eval_point_ptr)
  else
    f_dflt_eval_point_ptr => null()
  endif
  ! in: f_dflt_s_offset 0D_NOT_real
  if (c_associated(dflt_s_offset)) then
    call c_f_pointer(dflt_s_offset, f_dflt_s_offset_ptr)
  else
    f_dflt_s_offset_ptr => null()
  endif
  call tao_evaluate_lat_or_beam_data(f_err, f_data_name, f_values%data, f_print_err, &
      f_default_source, f_dflt_ele_ref, f_dflt_ele_start, f_dflt_ele, &
      f_dflt_component_call_ptr, f_dflt_uni_ptr, f_dflt_eval_point_ptr, f_dflt_s_offset_ptr)

  ! out: f_err 0D_NOT_logical
  call c_f_pointer(err, f_err_ptr)
  f_err_ptr = f_err
end subroutine
subroutine fortran_tao_evaluate_stack_old (stack, n_size_in, use_good_user, value, err_flag, &
    print_err, expression, info_in) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_eval_node_struct, tao_expression_info_struct
  implicit none
  ! ** In parameters **
  type(array_descriptor_t), intent(in) :: stack
  type(tao_eval_node_struct), pointer :: f_stack(:)
  type(tao_eval_node_struct), pointer :: f_stack_ptr(:)
  integer(c_int) :: n_size_in  ! 0D_NOT_integer
  integer :: f_n_size_in
  logical(c_bool) :: use_good_user  ! 0D_NOT_logical
  logical :: f_use_good_user
  logical(c_bool) :: print_err  ! 0D_NOT_logical
  logical :: f_print_err
  type(c_ptr), intent(in), value :: expression
  character(len=4096), target :: f_expression
  character(kind=c_char), pointer :: f_expression_ptr(:)
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: value
  type(real_container_alloc), pointer :: f_value
  type(c_ptr), intent(in), value :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  logical(c_bool), pointer :: f_err_flag_ptr
  ! ** Inout parameters **
  type(c_ptr), intent(in), value :: info_in
  type(tao_expression_info_struct_container_alloc), pointer :: f_info_in
  ! ** End of parameters **
  !! type array (1D_NOT_type)
  if (c_associated(stack%data_ptr)) then
    call c_f_pointer(stack%data_ptr, f_stack_ptr, [stack%dims(1)])
    f_stack => f_stack_ptr
  else
    f_stack => null()
  endif
  ! in: f_n_size_in 0D_NOT_integer
  f_n_size_in = n_size_in
  ! in: f_use_good_user 0D_NOT_logical
  f_use_good_user = use_good_user
  !! container general array (1D_ALLOC_real)
  nullify(f_value)
  if (c_associated(value))   call c_f_pointer(value, f_value)
  ! in: f_print_err 0D_NOT_logical
  f_print_err = print_err
  ! in: f_expression 0D_NOT_character
  if (.not. c_associated(expression)) then
    call c_f_pointer(err_flag, f_err_flag_ptr)
    f_err_flag_ptr = .true.
    return
  endif
  call c_f_pointer(expression, f_expression_ptr, [huge(0)])
  call to_f_str(f_expression_ptr, f_expression)
  !! container type array (1D_ALLOC_type)
  nullify(f_info_in)
  if (c_associated(info_in))   call c_f_pointer(info_in, f_info_in)
  call tao_evaluate_stack_old(f_stack, f_n_size_in, f_use_good_user, f_value%data, f_err_flag, &
      f_print_err, f_expression, f_info_in%data)

  ! out: f_err_flag 0D_NOT_logical
  call c_f_pointer(err_flag, f_err_flag_ptr)
  f_err_flag_ptr = f_err_flag
end subroutine
subroutine fortran_tao_evaluate_tree (tao_tree, n_size, use_good_user, value, err_flag, &
    print_err, expression, info_in) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_eval_node_struct, tao_expression_info_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), value :: tao_tree  ! 0D_NOT_type
  type(tao_eval_node_struct), pointer :: f_tao_tree
  integer(c_int) :: n_size  ! 0D_NOT_integer
  integer :: f_n_size
  logical(c_bool) :: use_good_user  ! 0D_NOT_logical
  logical :: f_use_good_user
  logical(c_bool) :: print_err  ! 0D_NOT_logical
  logical :: f_print_err
  type(c_ptr), intent(in), value :: expression
  character(len=4096), target :: f_expression
  character(kind=c_char), pointer :: f_expression_ptr(:)
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: value
  type(real_container_alloc), pointer :: f_value
  type(c_ptr), intent(in), value :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  logical(c_bool), pointer :: f_err_flag_ptr
  ! ** Inout parameters **
  type(c_ptr), intent(in), value :: info_in
  type(tao_expression_info_struct_container_alloc), pointer :: f_info_in
  ! ** End of parameters **
  ! in: f_tao_tree 0D_NOT_type
  if (.not. c_associated(tao_tree)) then
    call c_f_pointer(err_flag, f_err_flag_ptr)
    f_err_flag_ptr = .true.
    return
  endif
  call c_f_pointer(tao_tree, f_tao_tree)
  ! in: f_n_size 0D_NOT_integer
  f_n_size = n_size
  ! in: f_use_good_user 0D_NOT_logical
  f_use_good_user = use_good_user
  !! container general array (1D_ALLOC_real)
  nullify(f_value)
  if (c_associated(value))   call c_f_pointer(value, f_value)
  ! in: f_print_err 0D_NOT_logical
  f_print_err = print_err
  ! in: f_expression 0D_NOT_character
  if (.not. c_associated(expression)) then
    call c_f_pointer(err_flag, f_err_flag_ptr)
    f_err_flag_ptr = .true.
    return
  endif
  call c_f_pointer(expression, f_expression_ptr, [huge(0)])
  call to_f_str(f_expression_ptr, f_expression)
  !! container type array (1D_ALLOC_type)
  nullify(f_info_in)
  if (c_associated(info_in))   call c_f_pointer(info_in, f_info_in)
  call tao_evaluate_tree(f_tao_tree, f_n_size, f_use_good_user, f_value%data, f_err_flag, &
      f_print_err, f_expression, f_info_in%data)

  ! out: f_err_flag 0D_NOT_logical
  call c_f_pointer(err_flag, f_err_flag_ptr)
  f_err_flag_ptr = f_err_flag
end subroutine
subroutine fortran_tao_evaluate_tune (q_str, q0, delta_input, q_val) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: q_str
  character(len=4096), target :: f_q_str
  character(kind=c_char), pointer :: f_q_str_ptr(:)
  real(c_double) :: q0  ! 0D_NOT_real
  real(rp) :: f_q0
  logical(c_bool) :: delta_input  ! 0D_NOT_logical
  logical :: f_delta_input
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: q_val  ! 0D_NOT_real
  real(rp) :: f_q_val
  real(c_double), pointer :: f_q_val_ptr
  ! ** End of parameters **
  ! in: f_q_str 0D_NOT_character
  if (.not. c_associated(q_str)) return
  call c_f_pointer(q_str, f_q_str_ptr, [huge(0)])
  call to_f_str(f_q_str_ptr, f_q_str)
  ! in: f_q0 0D_NOT_real
  f_q0 = q0
  ! in: f_delta_input 0D_NOT_logical
  f_delta_input = delta_input
  f_q_val = tao_evaluate_tune(f_q_str, f_q0, f_delta_input)

  ! out: f_q_val 0D_NOT_real
  call c_f_pointer(q_val, f_q_val_ptr)
  f_q_val_ptr = f_q_val
end subroutine
subroutine fortran_tao_expression_hash_substitute (expression_in, expression_out, eval_ele) &
    bind(c)

  use array_desc_mod
  use bmad_struct, only: ele_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: expression_in
  character(len=4096), target :: f_expression_in
  character(kind=c_char), pointer :: f_expression_in_ptr(:)
  type(c_ptr), value :: eval_ele  ! 0D_PTR_type
  type(ele_struct), pointer :: f_eval_ele
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: expression_out
  character(len=4096), target :: f_expression_out
  character(kind=c_char), pointer :: f_expression_out_ptr(:)
  ! ** End of parameters **
  ! in: f_expression_in 0D_NOT_character
  if (.not. c_associated(expression_in)) return
  call c_f_pointer(expression_in, f_expression_in_ptr, [huge(0)])
  call to_f_str(f_expression_in_ptr, f_expression_in)
  ! in: f_eval_ele 0D_PTR_type
  nullify(f_eval_ele)
  if (c_associated(eval_ele))   call c_f_pointer(eval_ele, f_eval_ele)
  call tao_expression_hash_substitute(f_expression_in, f_expression_out, f_eval_ele)

  ! out: f_expression_out 0D_NOT_character
  call c_f_pointer(expression_out, f_expression_out_ptr, [len_trim(f_expression_out) + 1])
  call to_c_str(f_expression_out, f_expression_out_ptr)
end subroutine
subroutine fortran_tao_expression_tree_to_string (tree, include_root, n_node, parent, str_out) &
    bind(c)

  use array_desc_mod
  use tao_struct, only: tao_eval_node_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), value :: tree  ! 0D_NOT_type
  type(tao_eval_node_struct), pointer :: f_tree
  type(c_ptr), intent(in), value :: include_root  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_include_root
  logical, target :: f_include_root_native
  logical, pointer :: f_include_root_native_ptr
  logical(c_bool), pointer :: f_include_root_ptr
  type(c_ptr), intent(in), value :: n_node  ! 0D_NOT_integer
  integer(c_int) :: f_n_node
  integer(c_int), pointer :: f_n_node_ptr
  type(c_ptr), value :: parent  ! 0D_NOT_type
  type(tao_eval_node_struct), pointer :: f_parent
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: str_out
  character(len=4096), target :: f_str_out
  character(kind=c_char), pointer :: f_str_out_ptr(:)
  ! ** End of parameters **
  ! in: f_tree 0D_NOT_type
  if (.not. c_associated(tree)) return
  call c_f_pointer(tree, f_tree)
  ! in: f_include_root 0D_NOT_logical
  if (c_associated(include_root)) then
    call c_f_pointer(include_root, f_include_root_ptr)
    f_include_root_native = f_include_root_ptr
    f_include_root_native_ptr => f_include_root_native
  else
    f_include_root_native_ptr => null()
  endif
  ! in: f_n_node 0D_NOT_integer
  if (c_associated(n_node)) then
    call c_f_pointer(n_node, f_n_node_ptr)
  else
    f_n_node_ptr => null()
  endif
  ! in: f_parent 0D_NOT_type
  nullify(f_parent)
  if (c_associated(parent))   call c_f_pointer(parent, f_parent)
  f_str_out = tao_expression_tree_to_string(f_tree, f_include_root_native_ptr, f_n_node_ptr, &
      f_parent)

  ! out: f_str_out 0D_ALLOC_character
  call c_f_pointer(str_out, f_str_out_ptr, [len_trim(f_str_out) + 1])
  call to_c_str(f_str_out, f_str_out_ptr)
end subroutine
subroutine fortran_tao_find_data (err, data_name, d2_array, d1_array, d_array, re_array, &
    log_array, str_array, int_array, ix_uni, dflt_index, print_err, component) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_d1_data_array_struct, tao_d2_data_array_struct, tao_data_array_struct, tao_integer_array_struct, tao_logical_array_struct, tao_real_pointer_struct, tao_string_array_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: data_name
  character(len=4096), target :: f_data_name
  character(kind=c_char), pointer :: f_data_name_ptr(:)
  type(c_ptr), intent(in), value :: ix_uni  ! 0D_NOT_integer
  integer(c_int) :: f_ix_uni
  integer(c_int), pointer :: f_ix_uni_ptr
  type(c_ptr), intent(in), value :: dflt_index
  character(len=4096), target :: f_dflt_index
  character(kind=c_char), pointer :: f_dflt_index_ptr(:)
  character(len=4096), pointer :: f_dflt_index_call_ptr
  type(c_ptr), intent(in), value :: print_err  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_print_err
  logical, target :: f_print_err_native
  logical, pointer :: f_print_err_native_ptr
  logical(c_bool), pointer :: f_print_err_ptr
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: err  ! 0D_NOT_logical
  logical :: f_err
  logical(c_bool), pointer :: f_err_ptr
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
  type(c_ptr), intent(in), value :: component
  character(len=4096), target :: f_component
  character(kind=c_char), pointer :: f_component_ptr(:)
  character(len=4096), pointer :: f_component_call_ptr
  ! ** End of parameters **
  ! in: f_data_name 0D_NOT_character
  if (.not. c_associated(data_name)) return
  call c_f_pointer(data_name, f_data_name_ptr, [huge(0)])
  call to_f_str(f_data_name_ptr, f_data_name)
  !! container type array (1D_ALLOC_type)
  nullify(f_d2_array)
  if (c_associated(d2_array))   call c_f_pointer(d2_array, f_d2_array)
  !! container type array (1D_ALLOC_type)
  nullify(f_d1_array)
  if (c_associated(d1_array))   call c_f_pointer(d1_array, f_d1_array)
  !! container type array (1D_ALLOC_type)
  nullify(f_d_array)
  if (c_associated(d_array))   call c_f_pointer(d_array, f_d_array)
  !! container type array (1D_ALLOC_type)
  nullify(f_re_array)
  if (c_associated(re_array))   call c_f_pointer(re_array, f_re_array)
  !! container type array (1D_ALLOC_type)
  nullify(f_log_array)
  if (c_associated(log_array))   call c_f_pointer(log_array, f_log_array)
  !! container type array (1D_ALLOC_type)
  nullify(f_str_array)
  if (c_associated(str_array))   call c_f_pointer(str_array, f_str_array)
  !! container type array (1D_ALLOC_type)
  nullify(f_int_array)
  if (c_associated(int_array))   call c_f_pointer(int_array, f_int_array)
  ! in: f_ix_uni 0D_NOT_integer
  if (c_associated(ix_uni)) then
    call c_f_pointer(ix_uni, f_ix_uni_ptr)
  else
    f_ix_uni_ptr => null()
  endif
  ! in: f_dflt_index 0D_NOT_character
  if (c_associated(dflt_index)) then
    call c_f_pointer(dflt_index, f_dflt_index_ptr, [huge(0)])
    call to_f_str(f_dflt_index_ptr, f_dflt_index)
    f_dflt_index_call_ptr => f_dflt_index
  else
    f_dflt_index_call_ptr => null()
  endif
  ! in: f_print_err 0D_NOT_logical
  if (c_associated(print_err)) then
    call c_f_pointer(print_err, f_print_err_ptr)
    f_print_err_native = f_print_err_ptr
    f_print_err_native_ptr => f_print_err_native
  else
    f_print_err_native_ptr => null()
  endif
  ! out: f_component 0D_NOT_character
  if (c_associated(component)) then
    call c_f_pointer(component, f_component_ptr, [huge(0)])
    f_component_call_ptr => f_component
  else
    f_component_call_ptr => null()
  endif
  call tao_find_data(f_err, f_data_name, f_d2_array%data, f_d1_array%data, f_d_array%data, &
      f_re_array%data, f_log_array%data, f_str_array%data, f_int_array%data, f_ix_uni_ptr, &
      f_dflt_index_call_ptr, f_print_err_native_ptr, f_component_call_ptr)

  ! out: f_err 0D_NOT_logical
  call c_f_pointer(err, f_err_ptr)
  f_err_ptr = f_err
  ! out: f_component 0D_NOT_character
  if (c_associated(component)) then
    call c_f_pointer(component, f_component_ptr, [len_trim(f_component) + 1])
    call to_c_str(f_component, f_component_ptr)
  endif
end subroutine
subroutine fortran_tao_find_plot_region (err, where, region, print_flag) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_plot_region_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: where
  character(len=4096), target :: f_where
  character(kind=c_char), pointer :: f_where_ptr(:)
  type(c_ptr), intent(in), value :: print_flag  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_print_flag
  logical, target :: f_print_flag_native
  logical, pointer :: f_print_flag_native_ptr
  logical(c_bool), pointer :: f_print_flag_ptr
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: err  ! 0D_NOT_logical
  logical :: f_err
  logical(c_bool), pointer :: f_err_ptr
  type(c_ptr) :: region  ! 0D_PTR_type
  type(tao_plot_region_struct), pointer :: f_region
  ! ** End of parameters **
  ! in: f_where 0D_NOT_character
  if (.not. c_associated(where)) return
  call c_f_pointer(where, f_where_ptr, [huge(0)])
  call to_f_str(f_where_ptr, f_where)
  ! out: f_region 0D_PTR_type
  nullify(f_region)
  if (c_associated(region))   call c_f_pointer(region, f_region)
  ! in: f_print_flag 0D_NOT_logical
  if (c_associated(print_flag)) then
    call c_f_pointer(print_flag, f_print_flag_ptr)
    f_print_flag_native = f_print_flag_ptr
    f_print_flag_native_ptr => f_print_flag_native
  else
    f_print_flag_native_ptr => null()
  endif
  call tao_find_plot_region(f_err, f_where, f_region, f_print_flag_native_ptr)

  ! out: f_err 0D_NOT_logical
  call c_f_pointer(err, f_err_ptr)
  f_err_ptr = f_err
  ! out: f_region 0D_PTR_type
  region = c_loc(f_region)
end subroutine
subroutine fortran_tao_find_plots (err, name, where, plot, graph, curve, print_flag, &
    blank_means_all, only_visible) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_curve_array_struct, tao_graph_array_struct, tao_plot_array_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: name
  character(len=4096), target :: f_name
  character(kind=c_char), pointer :: f_name_ptr(:)
  type(c_ptr), intent(in), value :: where
  character(len=4096), target :: f_where
  character(kind=c_char), pointer :: f_where_ptr(:)
  type(c_ptr), intent(in), value :: print_flag  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_print_flag
  logical, target :: f_print_flag_native
  logical, pointer :: f_print_flag_native_ptr
  logical(c_bool), pointer :: f_print_flag_ptr
  type(c_ptr), intent(in), value :: blank_means_all  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_blank_means_all
  logical, target :: f_blank_means_all_native
  logical, pointer :: f_blank_means_all_native_ptr
  logical(c_bool), pointer :: f_blank_means_all_ptr
  type(c_ptr), intent(in), value :: only_visible  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_only_visible
  logical, target :: f_only_visible_native
  logical, pointer :: f_only_visible_native_ptr
  logical(c_bool), pointer :: f_only_visible_ptr
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: err  ! 0D_NOT_logical
  logical :: f_err
  logical(c_bool), pointer :: f_err_ptr
  type(c_ptr), intent(in), value :: plot
  type(tao_plot_array_struct_container_alloc), pointer :: f_plot
  type(c_ptr), intent(in), value :: graph
  type(tao_graph_array_struct_container_alloc), pointer :: f_graph
  type(c_ptr), intent(in), value :: curve
  type(tao_curve_array_struct_container_alloc), pointer :: f_curve
  ! ** End of parameters **
  ! in: f_name 0D_NOT_character
  if (.not. c_associated(name)) return
  call c_f_pointer(name, f_name_ptr, [huge(0)])
  call to_f_str(f_name_ptr, f_name)
  ! in: f_where 0D_NOT_character
  if (.not. c_associated(where)) return
  call c_f_pointer(where, f_where_ptr, [huge(0)])
  call to_f_str(f_where_ptr, f_where)
  !! container type array (1D_ALLOC_type)
  nullify(f_plot)
  if (c_associated(plot))   call c_f_pointer(plot, f_plot)
  !! container type array (1D_ALLOC_type)
  nullify(f_graph)
  if (c_associated(graph))   call c_f_pointer(graph, f_graph)
  !! container type array (1D_ALLOC_type)
  nullify(f_curve)
  if (c_associated(curve))   call c_f_pointer(curve, f_curve)
  ! in: f_print_flag 0D_NOT_logical
  if (c_associated(print_flag)) then
    call c_f_pointer(print_flag, f_print_flag_ptr)
    f_print_flag_native = f_print_flag_ptr
    f_print_flag_native_ptr => f_print_flag_native
  else
    f_print_flag_native_ptr => null()
  endif
  ! in: f_blank_means_all 0D_NOT_logical
  if (c_associated(blank_means_all)) then
    call c_f_pointer(blank_means_all, f_blank_means_all_ptr)
    f_blank_means_all_native = f_blank_means_all_ptr
    f_blank_means_all_native_ptr => f_blank_means_all_native
  else
    f_blank_means_all_native_ptr => null()
  endif
  ! in: f_only_visible 0D_NOT_logical
  if (c_associated(only_visible)) then
    call c_f_pointer(only_visible, f_only_visible_ptr)
    f_only_visible_native = f_only_visible_ptr
    f_only_visible_native_ptr => f_only_visible_native
  else
    f_only_visible_native_ptr => null()
  endif
  call tao_find_plots(f_err, f_name, f_where, f_plot%data, f_graph%data, f_curve%data, &
      f_print_flag_native_ptr, f_blank_means_all_native_ptr, f_only_visible_native_ptr)

  ! out: f_err 0D_NOT_logical
  call c_f_pointer(err, f_err_ptr)
  f_err_ptr = f_err
end subroutine
subroutine fortran_tao_find_var (err, var_name, v1_array, v_array, re_array, log_array, &
    str_array, print_err, component, dflt_var_index) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_logical_array_struct, tao_real_pointer_struct, tao_string_array_struct, tao_v1_var_array_struct, tao_var_array_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: var_name
  character(len=4096), target :: f_var_name
  character(kind=c_char), pointer :: f_var_name_ptr(:)
  type(c_ptr), intent(in), value :: print_err  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_print_err
  logical, target :: f_print_err_native
  logical, pointer :: f_print_err_native_ptr
  logical(c_bool), pointer :: f_print_err_ptr
  type(c_ptr), intent(in), value :: dflt_var_index
  character(len=4096), target :: f_dflt_var_index
  character(kind=c_char), pointer :: f_dflt_var_index_ptr(:)
  character(len=4096), pointer :: f_dflt_var_index_call_ptr
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: err  ! 0D_NOT_logical
  logical :: f_err
  logical(c_bool), pointer :: f_err_ptr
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
  type(c_ptr), intent(in), value :: component
  character(len=4096), target :: f_component
  character(kind=c_char), pointer :: f_component_ptr(:)
  character(len=4096), pointer :: f_component_call_ptr
  ! ** End of parameters **
  ! in: f_var_name 0D_NOT_character
  if (.not. c_associated(var_name)) return
  call c_f_pointer(var_name, f_var_name_ptr, [huge(0)])
  call to_f_str(f_var_name_ptr, f_var_name)
  !! container type array (1D_ALLOC_type)
  nullify(f_v1_array)
  if (c_associated(v1_array))   call c_f_pointer(v1_array, f_v1_array)
  !! container type array (1D_ALLOC_type)
  nullify(f_v_array)
  if (c_associated(v_array))   call c_f_pointer(v_array, f_v_array)
  !! container type array (1D_ALLOC_type)
  nullify(f_re_array)
  if (c_associated(re_array))   call c_f_pointer(re_array, f_re_array)
  !! container type array (1D_ALLOC_type)
  nullify(f_log_array)
  if (c_associated(log_array))   call c_f_pointer(log_array, f_log_array)
  !! container type array (1D_ALLOC_type)
  nullify(f_str_array)
  if (c_associated(str_array))   call c_f_pointer(str_array, f_str_array)
  ! in: f_print_err 0D_NOT_logical
  if (c_associated(print_err)) then
    call c_f_pointer(print_err, f_print_err_ptr)
    f_print_err_native = f_print_err_ptr
    f_print_err_native_ptr => f_print_err_native
  else
    f_print_err_native_ptr => null()
  endif
  ! out: f_component 0D_NOT_character
  if (c_associated(component)) then
    call c_f_pointer(component, f_component_ptr, [huge(0)])
    f_component_call_ptr => f_component
  else
    f_component_call_ptr => null()
  endif
  ! in: f_dflt_var_index 0D_NOT_character
  if (c_associated(dflt_var_index)) then
    call c_f_pointer(dflt_var_index, f_dflt_var_index_ptr, [huge(0)])
    call to_f_str(f_dflt_var_index_ptr, f_dflt_var_index)
    f_dflt_var_index_call_ptr => f_dflt_var_index
  else
    f_dflt_var_index_call_ptr => null()
  endif
  call tao_find_var(f_err, f_var_name, f_v1_array%data, f_v_array%data, f_re_array%data, &
      f_log_array%data, f_str_array%data, f_print_err_native_ptr, f_component_call_ptr, &
      f_dflt_var_index_call_ptr)

  ! out: f_err 0D_NOT_logical
  call c_f_pointer(err, f_err_ptr)
  f_err_ptr = f_err
  ! out: f_component 0D_NOT_character
  if (c_associated(component)) then
    call c_f_pointer(component, f_component_ptr, [len_trim(f_component) + 1])
    call to_c_str(f_component, f_component_ptr)
  endif
end subroutine
subroutine fortran_tao_fixer (switch_, word1, word2) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: switch_
  character(len=4096), target :: f_switch
  character(kind=c_char), pointer :: f_switch_ptr(:)
  type(c_ptr), intent(in), value :: word1
  character(len=4096), target :: f_word1
  character(kind=c_char), pointer :: f_word1_ptr(:)
  type(c_ptr), intent(in), value :: word2
  character(len=4096), target :: f_word2
  character(kind=c_char), pointer :: f_word2_ptr(:)
  ! ** End of parameters **
  ! in: f_switch 0D_NOT_character
  if (.not. c_associated(switch_)) return
  call c_f_pointer(switch_, f_switch_ptr, [huge(0)])
  call to_f_str(f_switch_ptr, f_switch)
  ! in: f_word1 0D_NOT_character
  if (.not. c_associated(word1)) return
  call c_f_pointer(word1, f_word1_ptr, [huge(0)])
  call to_f_str(f_word1_ptr, f_word1)
  ! in: f_word2 0D_NOT_character
  if (.not. c_associated(word2)) return
  call c_f_pointer(word2, f_word2_ptr, [huge(0)])
  call to_f_str(f_word2_ptr, f_word2)
  call tao_fixer(f_switch, f_word1, f_word2)

end subroutine
subroutine fortran_tao_floor_to_screen (graph, r_floor, x_screen, y_screen) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_graph_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), value :: graph  ! 0D_NOT_type
  type(tao_graph_struct), pointer :: f_graph
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: x_screen  ! 0D_NOT_real
  real(rp) :: f_x_screen
  real(c_double), pointer :: f_x_screen_ptr
  type(c_ptr), intent(in), value :: y_screen  ! 0D_NOT_real
  real(rp) :: f_y_screen
  real(c_double), pointer :: f_y_screen_ptr
  ! ** Inout parameters **
  type(array_descriptor_t), intent(in) :: r_floor
  real(rp) :: f_r_floor(3)
  real(c_double), pointer :: f_r_floor_ptr(:)
  ! ** End of parameters **
  ! in: f_graph 0D_NOT_type
  if (.not. c_associated(graph)) return
  call c_f_pointer(graph, f_graph)
  !! general array (1D_NOT_real) inout
  if (c_associated(r_floor%data_ptr)) then
    call c_f_pointer(r_floor%data_ptr, f_r_floor_ptr, [r_floor%dims(1)])
    f_r_floor = f_r_floor_ptr(:)
  else
    f_r_floor_ptr => null()
  endif
  call tao_floor_to_screen(f_graph, f_r_floor, f_x_screen, f_y_screen)

  ! out: f_x_screen 0D_NOT_real
  call c_f_pointer(x_screen, f_x_screen_ptr)
  f_x_screen_ptr = f_x_screen
  ! out: f_y_screen 0D_NOT_real
  call c_f_pointer(y_screen, f_y_screen_ptr)
  f_y_screen_ptr = f_y_screen
end subroutine
subroutine fortran_tao_floor_to_screen_coords (graph, floor, screen) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_graph_struct
  use bmad_struct, only: floor_position_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), value :: graph  ! 0D_NOT_type
  type(tao_graph_struct), pointer :: f_graph
  type(c_ptr), value :: floor  ! 0D_NOT_type
  type(floor_position_struct), pointer :: f_floor
  ! ** Out parameters **
  type(c_ptr), value :: screen  ! 0D_NOT_type
  type(floor_position_struct), pointer :: f_screen
  ! ** End of parameters **
  ! in: f_graph 0D_NOT_type
  if (.not. c_associated(graph)) return
  call c_f_pointer(graph, f_graph)
  ! in: f_floor 0D_NOT_type
  if (.not. c_associated(floor)) return
  call c_f_pointer(floor, f_floor)
  ! out: f_screen 0D_NOT_type
  if (.not. c_associated(screen)) return
  call c_f_pointer(screen, f_screen)
  call tao_floor_to_screen_coords(f_graph, f_floor, f_screen)

  ! out: f_screen 0D_NOT_type
  ! TODO may require output conversion? 0D_NOT_type
end subroutine
subroutine fortran_tao_geodesic_lm_optimizer (abort) bind(c)

  use array_desc_mod
  implicit none
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: abort  ! 0D_NOT_logical
  logical :: f_abort
  logical(c_bool), pointer :: f_abort_ptr
  ! ** End of parameters **
  call tao_geodesic_lm_optimizer(f_abort)

  ! out: f_abort 0D_NOT_logical
  call c_f_pointer(abort, f_abort_ptr)
  f_abort_ptr = f_abort
end subroutine
subroutine fortran_tao_get_data (data_value, data_weight, data_meas_value, data_ix_dModel) &
    bind(c)

  use array_desc_mod
  implicit none
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: data_value
  type(real_container_alloc), pointer :: f_data_value
  type(c_ptr), intent(in), value :: data_weight
  type(real_container_alloc), pointer :: f_data_weight
  type(c_ptr), intent(in), value :: data_meas_value
  type(real_container_alloc), pointer :: f_data_meas_value
  type(c_ptr), intent(in), value :: data_ix_dModel
  type(integer_container_alloc), pointer :: f_data_ix_dModel
  ! ** End of parameters **
  !! container general array (1D_ALLOC_real)
  nullify(f_data_value)
  if (c_associated(data_value))   call c_f_pointer(data_value, f_data_value)
  !! container general array (1D_ALLOC_real)
  nullify(f_data_weight)
  if (c_associated(data_weight))   call c_f_pointer(data_weight, f_data_weight)
  !! container general array (1D_ALLOC_real)
  nullify(f_data_meas_value)
  if (c_associated(data_meas_value))   call c_f_pointer(data_meas_value, f_data_meas_value)
  !! container general array (1D_ALLOC_integer)
  nullify(f_data_ix_dModel)
  if (c_associated(data_ix_dModel))   call c_f_pointer(data_ix_dModel, f_data_ix_dModel)
  call tao_get_data(f_data_value%data, f_data_weight%data, f_data_meas_value%data, &
      f_data_ix_dModel%data)

end subroutine
subroutine fortran_tao_get_opt_vars (var_value, var_step, var_delta, var_weight, var_ix, &
    ignore_if_weight_is_zero, ignore_if_not_limited) bind(c)

  use array_desc_mod
  implicit none
  ! ** Out parameters **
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
  type(c_ptr), intent(in), value :: ignore_if_weight_is_zero  ! 0D_NOT_logical
  logical :: f_ignore_if_weight_is_zero
  logical(c_bool), pointer :: f_ignore_if_weight_is_zero_ptr
  type(c_ptr), intent(in), value :: ignore_if_not_limited  ! 0D_NOT_logical
  logical :: f_ignore_if_not_limited
  logical(c_bool), pointer :: f_ignore_if_not_limited_ptr
  ! ** End of parameters **
  !! container general array (1D_ALLOC_real)
  nullify(f_var_value)
  if (c_associated(var_value))   call c_f_pointer(var_value, f_var_value)
  !! container general array (1D_ALLOC_real)
  nullify(f_var_step)
  if (c_associated(var_step))   call c_f_pointer(var_step, f_var_step)
  !! container general array (1D_ALLOC_real)
  nullify(f_var_delta)
  if (c_associated(var_delta))   call c_f_pointer(var_delta, f_var_delta)
  !! container general array (1D_ALLOC_real)
  nullify(f_var_weight)
  if (c_associated(var_weight))   call c_f_pointer(var_weight, f_var_weight)
  !! container general array (1D_ALLOC_integer)
  nullify(f_var_ix)
  if (c_associated(var_ix))   call c_f_pointer(var_ix, f_var_ix)
  ! out: f_ignore_if_weight_is_zero 0D_NOT_logical
  if (c_associated(ignore_if_weight_is_zero)) then
    call c_f_pointer(ignore_if_weight_is_zero, f_ignore_if_weight_is_zero_ptr)
  else
    f_ignore_if_weight_is_zero_ptr => null()
  endif
  ! out: f_ignore_if_not_limited 0D_NOT_logical
  if (c_associated(ignore_if_not_limited)) then
    call c_f_pointer(ignore_if_not_limited, f_ignore_if_not_limited_ptr)
  else
    f_ignore_if_not_limited_ptr => null()
  endif
  call tao_get_opt_vars(f_var_value%data, f_var_step%data, f_var_delta%data, f_var_weight%data, &
      f_var_ix%data, f_ignore_if_weight_is_zero, f_ignore_if_not_limited)

  ! out: f_ignore_if_weight_is_zero 0D_NOT_logical
  call c_f_pointer(ignore_if_weight_is_zero, f_ignore_if_weight_is_zero_ptr)
  f_ignore_if_weight_is_zero_ptr = f_ignore_if_weight_is_zero
  ! out: f_ignore_if_not_limited 0D_NOT_logical
  call c_f_pointer(ignore_if_not_limited, f_ignore_if_not_limited_ptr)
  f_ignore_if_not_limited_ptr = f_ignore_if_not_limited
end subroutine
subroutine fortran_tao_get_user_input (cmd_out, prompt_str, wait_flag, cmd_in) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: prompt_str
  character(len=4096), target :: f_prompt_str
  character(kind=c_char), pointer :: f_prompt_str_ptr(:)
  character(len=4096), pointer :: f_prompt_str_call_ptr
  type(c_ptr), intent(in), value :: wait_flag  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_wait_flag
  logical, target :: f_wait_flag_native
  logical, pointer :: f_wait_flag_native_ptr
  logical(c_bool), pointer :: f_wait_flag_ptr
  type(c_ptr), intent(in), value :: cmd_in
  character(len=4096), target :: f_cmd_in
  character(kind=c_char), pointer :: f_cmd_in_ptr(:)
  character(len=4096), pointer :: f_cmd_in_call_ptr
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: cmd_out
  character(len=4096), target :: f_cmd_out
  character(kind=c_char), pointer :: f_cmd_out_ptr(:)
  ! ** End of parameters **
  ! in: f_prompt_str 0D_NOT_character
  if (c_associated(prompt_str)) then
    call c_f_pointer(prompt_str, f_prompt_str_ptr, [huge(0)])
    call to_f_str(f_prompt_str_ptr, f_prompt_str)
    f_prompt_str_call_ptr => f_prompt_str
  else
    f_prompt_str_call_ptr => null()
  endif
  ! in: f_wait_flag 0D_NOT_logical
  if (c_associated(wait_flag)) then
    call c_f_pointer(wait_flag, f_wait_flag_ptr)
    f_wait_flag_native = f_wait_flag_ptr
    f_wait_flag_native_ptr => f_wait_flag_native
  else
    f_wait_flag_native_ptr => null()
  endif
  ! in: f_cmd_in 0D_NOT_character
  if (c_associated(cmd_in)) then
    call c_f_pointer(cmd_in, f_cmd_in_ptr, [huge(0)])
    call to_f_str(f_cmd_in_ptr, f_cmd_in)
    f_cmd_in_call_ptr => f_cmd_in
  else
    f_cmd_in_call_ptr => null()
  endif
  call tao_get_user_input(f_cmd_out, f_prompt_str_call_ptr, f_wait_flag_native_ptr, &
      f_cmd_in_call_ptr)

  ! out: f_cmd_out 0D_NOT_character
  call c_f_pointer(cmd_out, f_cmd_out_ptr, [len_trim(f_cmd_out) + 1])
  call to_c_str(f_cmd_out, f_cmd_out_ptr)
end subroutine
subroutine fortran_tao_graph_controller_setup (graph) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_graph_struct
  implicit none
  ! ** Inout parameters **
  type(c_ptr), value :: graph  ! 0D_NOT_type
  type(tao_graph_struct), pointer :: f_graph
  ! ** End of parameters **
  ! inout: f_graph 0D_NOT_type
  if (.not. c_associated(graph)) return
  call c_f_pointer(graph, f_graph)
  call tao_graph_controller_setup(f_graph)

end subroutine
subroutine fortran_tao_graph_data_setup (plot, graph) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_graph_struct, tao_plot_struct
  implicit none
  ! ** Inout parameters **
  type(c_ptr), value :: plot  ! 0D_NOT_type
  type(tao_plot_struct), pointer :: f_plot
  type(c_ptr), value :: graph  ! 0D_NOT_type
  type(tao_graph_struct), pointer :: f_graph
  ! ** End of parameters **
  ! inout: f_plot 0D_NOT_type
  if (.not. c_associated(plot)) return
  call c_f_pointer(plot, f_plot)
  ! inout: f_graph 0D_NOT_type
  if (.not. c_associated(graph)) return
  call c_f_pointer(graph, f_graph)
  call tao_graph_data_setup(f_plot, f_graph)

end subroutine
subroutine fortran_tao_graph_data_slice_setup (plot, graph) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_graph_struct, tao_plot_struct
  implicit none
  ! ** Inout parameters **
  type(c_ptr), value :: plot  ! 0D_NOT_type
  type(tao_plot_struct), pointer :: f_plot
  type(c_ptr), value :: graph  ! 0D_NOT_type
  type(tao_graph_struct), pointer :: f_graph
  ! ** End of parameters **
  ! inout: f_plot 0D_NOT_type
  if (.not. c_associated(plot)) return
  call c_f_pointer(plot, f_plot)
  ! inout: f_graph 0D_NOT_type
  if (.not. c_associated(graph)) return
  call c_f_pointer(graph, f_graph)
  call tao_graph_data_slice_setup(f_plot, f_graph)

end subroutine
subroutine fortran_tao_graph_dynamic_aperture_setup (plot, graph) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_graph_struct, tao_plot_struct
  implicit none
  ! ** Inout parameters **
  type(c_ptr), value :: plot  ! 0D_NOT_type
  type(tao_plot_struct), pointer :: f_plot
  type(c_ptr), value :: graph  ! 0D_NOT_type
  type(tao_graph_struct), pointer :: f_graph
  ! ** End of parameters **
  ! inout: f_plot 0D_NOT_type
  if (.not. c_associated(plot)) return
  call c_f_pointer(plot, f_plot)
  ! inout: f_graph 0D_NOT_type
  if (.not. c_associated(graph)) return
  call c_f_pointer(graph, f_graph)
  call tao_graph_dynamic_aperture_setup(f_plot, f_graph)

end subroutine
subroutine fortran_tao_graph_histogram_setup (plot, graph) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_graph_struct, tao_plot_struct
  implicit none
  ! ** Inout parameters **
  type(c_ptr), value :: plot  ! 0D_NOT_type
  type(tao_plot_struct), pointer :: f_plot
  type(c_ptr), value :: graph  ! 0D_NOT_type
  type(tao_graph_struct), pointer :: f_graph
  ! ** End of parameters **
  ! inout: f_plot 0D_NOT_type
  if (.not. c_associated(plot)) return
  call c_f_pointer(plot, f_plot)
  ! inout: f_graph 0D_NOT_type
  if (.not. c_associated(graph)) return
  call c_f_pointer(graph, f_graph)
  call tao_graph_histogram_setup(f_plot, f_graph)

end subroutine
subroutine fortran_tao_graph_name (graph, use_region, graph_name) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_graph_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), value :: graph  ! 0D_NOT_type
  type(tao_graph_struct), pointer :: f_graph
  type(c_ptr), intent(in), value :: use_region  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_use_region
  logical, target :: f_use_region_native
  logical, pointer :: f_use_region_native_ptr
  logical(c_bool), pointer :: f_use_region_ptr
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: graph_name
  character(len=4096), target :: f_graph_name
  character(kind=c_char), pointer :: f_graph_name_ptr(:)
  ! ** End of parameters **
  ! in: f_graph 0D_NOT_type
  if (.not. c_associated(graph)) return
  call c_f_pointer(graph, f_graph)
  ! in: f_use_region 0D_NOT_logical
  if (c_associated(use_region)) then
    call c_f_pointer(use_region, f_use_region_ptr)
    f_use_region_native = f_use_region_ptr
    f_use_region_native_ptr => f_use_region_native
  else
    f_use_region_native_ptr => null()
  endif
  f_graph_name = tao_graph_name(f_graph, f_use_region_native_ptr)

  ! out: f_graph_name 0D_NOT_character
  call c_f_pointer(graph_name, f_graph_name_ptr, [len_trim(f_graph_name) + 1])
  call to_c_str(f_graph_name, f_graph_name_ptr)
end subroutine
subroutine fortran_tao_graph_phase_space_setup (plot, graph) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_graph_struct, tao_plot_struct
  implicit none
  ! ** Inout parameters **
  type(c_ptr), value :: plot  ! 0D_NOT_type
  type(tao_plot_struct), pointer :: f_plot
  type(c_ptr), value :: graph  ! 0D_NOT_type
  type(tao_graph_struct), pointer :: f_graph
  ! ** End of parameters **
  ! inout: f_plot 0D_NOT_type
  if (.not. c_associated(plot)) return
  call c_f_pointer(plot, f_plot)
  ! inout: f_graph 0D_NOT_type
  if (.not. c_associated(graph)) return
  call c_f_pointer(graph, f_graph)
  call tao_graph_phase_space_setup(f_plot, f_graph)

end subroutine
subroutine fortran_tao_graph_s_min_max_calc (graph, branch, s_min, s_max) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_graph_struct
  use bmad_struct, only: branch_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), value :: graph  ! 0D_NOT_type
  type(tao_graph_struct), pointer :: f_graph
  type(c_ptr), value :: branch  ! 0D_NOT_type
  type(branch_struct), pointer :: f_branch
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: s_min  ! 0D_NOT_real
  real(rp) :: f_s_min
  real(c_double), pointer :: f_s_min_ptr
  type(c_ptr), intent(in), value :: s_max  ! 0D_NOT_real
  real(rp) :: f_s_max
  real(c_double), pointer :: f_s_max_ptr
  ! ** End of parameters **
  ! in: f_graph 0D_NOT_type
  if (.not. c_associated(graph)) return
  call c_f_pointer(graph, f_graph)
  ! in: f_branch 0D_NOT_type
  if (.not. c_associated(branch)) return
  call c_f_pointer(branch, f_branch)
  call tao_graph_s_min_max_calc(f_graph, f_branch, f_s_min, f_s_max)

  ! out: f_s_min 0D_NOT_real
  call c_f_pointer(s_min, f_s_min_ptr)
  f_s_min_ptr = f_s_min
  ! out: f_s_max 0D_NOT_real
  call c_f_pointer(s_max, f_s_max_ptr)
  f_s_max_ptr = f_s_max
end subroutine
subroutine fortran_tao_graph_setup (plot, graph) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_graph_struct, tao_plot_struct
  implicit none
  ! ** Inout parameters **
  type(c_ptr), value :: plot  ! 0D_NOT_type
  type(tao_plot_struct), pointer :: f_plot
  type(c_ptr), value :: graph  ! 0D_NOT_type
  type(tao_graph_struct), pointer :: f_graph
  ! ** End of parameters **
  ! inout: f_plot 0D_NOT_type
  if (.not. c_associated(plot)) return
  call c_f_pointer(plot, f_plot)
  ! inout: f_graph 0D_NOT_type
  if (.not. c_associated(graph)) return
  call c_f_pointer(graph, f_graph)
  call tao_graph_setup(f_plot, f_graph)

end subroutine
subroutine fortran_tao_help (what1, what2, lines, n_lines) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: what1
  character(len=4096), target :: f_what1
  character(kind=c_char), pointer :: f_what1_ptr(:)
  type(c_ptr), intent(in), value :: what2
  character(len=4096), target :: f_what2
  character(kind=c_char), pointer :: f_what2_ptr(:)
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: lines
  type(character_container_alloc), pointer :: f_lines
  character(200), allocatable :: f_lines_local(:)
  type(c_ptr), intent(in), value :: n_lines  ! 0D_NOT_integer
  integer :: f_n_lines
  integer(c_int), pointer :: f_n_lines_ptr
  ! ** End of parameters **
  ! in: f_what1 0D_NOT_character
  if (.not. c_associated(what1)) return
  call c_f_pointer(what1, f_what1_ptr, [huge(0)])
  call to_f_str(f_what1_ptr, f_what1)
  ! in: f_what2 0D_NOT_character
  if (.not. c_associated(what2)) return
  call c_f_pointer(what2, f_what2_ptr, [huge(0)])
  call to_f_str(f_what2_ptr, f_what2)
  !! container character array (1D_ALLOC_character)
  nullify(f_lines)
  if (c_associated(lines))   call c_f_pointer(lines, f_lines)
  ! out: f_n_lines 0D_NOT_integer
  if (c_associated(n_lines)) then
    call c_f_pointer(n_lines, f_n_lines_ptr)
  else
    f_n_lines_ptr => null()
  endif
  call tao_help(f_what1, f_what2, f_lines_local, f_n_lines)

  !! copy allocatable character result into container
  if (associated(f_lines)) then
    if (allocated(f_lines_local)) then
      if (allocated(f_lines%data)) deallocate(f_lines%data)
      allocate(f_lines%data, source=f_lines_local)
    endif
  endif
  ! out: f_n_lines 0D_NOT_integer
  call c_f_pointer(n_lines, f_n_lines_ptr)
  f_n_lines_ptr = f_n_lines
end subroutine
subroutine fortran_tao_init (err_flag) bind(c)

  use array_desc_mod
  implicit none
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  logical(c_bool), pointer :: f_err_flag_ptr
  ! ** End of parameters **
  call tao_init(f_err_flag)

  ! out: f_err_flag 0D_NOT_logical
  call c_f_pointer(err_flag, f_err_flag_ptr)
  f_err_flag_ptr = f_err_flag
end subroutine
subroutine fortran_tao_init_beam_in_universe (u, beam_init, track_start, track_end, &
    comb_ds_save) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_universe_struct
  use bmad_struct, only: beam_init_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: track_start
  character(len=4096), target :: f_track_start
  character(kind=c_char), pointer :: f_track_start_ptr(:)
  type(c_ptr), intent(in), value :: track_end
  character(len=4096), target :: f_track_end
  character(kind=c_char), pointer :: f_track_end_ptr(:)
  real(c_double) :: comb_ds_save  ! 0D_NOT_real
  real(rp) :: f_comb_ds_save
  ! ** Inout parameters **
  type(c_ptr), value :: u  ! 0D_NOT_type
  type(tao_universe_struct), pointer :: f_u
  type(c_ptr), value :: beam_init  ! 0D_NOT_type
  type(beam_init_struct), pointer :: f_beam_init
  ! ** End of parameters **
  ! inout: f_u 0D_NOT_type
  if (.not. c_associated(u)) return
  call c_f_pointer(u, f_u)
  ! inout: f_beam_init 0D_NOT_type
  if (.not. c_associated(beam_init)) return
  call c_f_pointer(beam_init, f_beam_init)
  ! in: f_track_start 0D_NOT_character
  if (.not. c_associated(track_start)) return
  call c_f_pointer(track_start, f_track_start_ptr, [huge(0)])
  call to_f_str(f_track_start_ptr, f_track_start)
  ! in: f_track_end 0D_NOT_character
  if (.not. c_associated(track_end)) return
  call c_f_pointer(track_end, f_track_end_ptr, [huge(0)])
  call to_f_str(f_track_end_ptr, f_track_end)
  ! in: f_comb_ds_save 0D_NOT_real
  f_comb_ds_save = comb_ds_save
  call tao_init_beam_in_universe(f_u, f_beam_init, f_track_start, f_track_end, f_comb_ds_save)

end subroutine
subroutine fortran_tao_init_beams (init_file) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: init_file
  character(len=4096), target :: f_init_file
  character(kind=c_char), pointer :: f_init_file_ptr(:)
  ! ** End of parameters **
  ! in: f_init_file 0D_NOT_character
  if (.not. c_associated(init_file)) return
  call c_f_pointer(init_file, f_init_file_ptr, [huge(0)])
  call to_f_str(f_init_file_ptr, f_init_file)
  call tao_init_beams(f_init_file)

end subroutine
subroutine fortran_tao_init_data (data_file) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: data_file
  character(len=4096), target :: f_data_file
  character(kind=c_char), pointer :: f_data_file_ptr(:)
  ! ** End of parameters **
  ! in: f_data_file 0D_NOT_character
  if (.not. c_associated(data_file)) return
  call c_f_pointer(data_file, f_data_file_ptr, [huge(0)])
  call to_f_str(f_data_file_ptr, f_data_file)
  call tao_init_data(f_data_file)

end subroutine
subroutine fortran_tao_init_data_end_stuff () bind(c)

  use array_desc_mod
  implicit none
  ! ** End of parameters **
  call tao_init_data_end_stuff()

end subroutine
subroutine fortran_tao_init_data_in_universe (u, n_d2_add, keep_existing_data) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_universe_struct
  implicit none
  ! ** In parameters **
  integer(c_int) :: n_d2_add  ! 0D_NOT_integer
  integer :: f_n_d2_add
  type(c_ptr), intent(in), value :: keep_existing_data  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_keep_existing_data
  logical, target :: f_keep_existing_data_native
  logical, pointer :: f_keep_existing_data_native_ptr
  logical(c_bool), pointer :: f_keep_existing_data_ptr
  ! ** Inout parameters **
  type(c_ptr), value :: u  ! 0D_NOT_type
  type(tao_universe_struct), pointer :: f_u
  ! ** End of parameters **
  ! inout: f_u 0D_NOT_type
  if (.not. c_associated(u)) return
  call c_f_pointer(u, f_u)
  ! in: f_n_d2_add 0D_NOT_integer
  f_n_d2_add = n_d2_add
  ! in: f_keep_existing_data 0D_NOT_logical
  if (c_associated(keep_existing_data)) then
    call c_f_pointer(keep_existing_data, f_keep_existing_data_ptr)
    f_keep_existing_data_native = f_keep_existing_data_ptr
    f_keep_existing_data_native_ptr => f_keep_existing_data_native
  else
    f_keep_existing_data_native_ptr => null()
  endif
  call tao_init_data_in_universe(f_u, f_n_d2_add, f_keep_existing_data_native_ptr)

end subroutine
subroutine fortran_tao_init_dynamic_aperture (init_file) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: init_file
  character(len=4096), target :: f_init_file
  character(kind=c_char), pointer :: f_init_file_ptr(:)
  ! ** End of parameters **
  ! in: f_init_file 0D_NOT_character
  if (.not. c_associated(init_file)) return
  call c_f_pointer(init_file, f_init_file_ptr, [huge(0)])
  call to_f_str(f_init_file_ptr, f_init_file)
  call tao_init_dynamic_aperture(f_init_file)

end subroutine
subroutine fortran_tao_init_find_elements (u, search_string, eles, attribute, found_one) &
    bind(c)

  use array_desc_mod
  use tao_struct, only: tao_universe_struct
  use bmad_struct, only: ele_pointer_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), value :: u  ! 0D_NOT_type
  type(tao_universe_struct), pointer :: f_u
  type(c_ptr), intent(in), value :: search_string
  character(len=4096), target :: f_search_string
  character(kind=c_char), pointer :: f_search_string_ptr(:)
  type(c_ptr), intent(in), value :: attribute
  character(len=4096), target :: f_attribute
  character(kind=c_char), pointer :: f_attribute_ptr(:)
  character(len=4096), pointer :: f_attribute_call_ptr
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: eles
  type(ele_pointer_struct_container_alloc), pointer :: f_eles
  type(c_ptr), intent(in), value :: found_one  ! 0D_NOT_logical
  logical :: f_found_one
  logical(c_bool), pointer :: f_found_one_ptr
  ! ** End of parameters **
  ! in: f_u 0D_NOT_type
  if (.not. c_associated(u)) return
  call c_f_pointer(u, f_u)
  ! in: f_search_string 0D_NOT_character
  if (.not. c_associated(search_string)) return
  call c_f_pointer(search_string, f_search_string_ptr, [huge(0)])
  call to_f_str(f_search_string_ptr, f_search_string)
  !! container type array (1D_ALLOC_type)
  nullify(f_eles)
  if (c_associated(eles))   call c_f_pointer(eles, f_eles)
  ! in: f_attribute 0D_NOT_character
  if (c_associated(attribute)) then
    call c_f_pointer(attribute, f_attribute_ptr, [huge(0)])
    call to_f_str(f_attribute_ptr, f_attribute)
    f_attribute_call_ptr => f_attribute
  else
    f_attribute_call_ptr => null()
  endif
  ! out: f_found_one 0D_NOT_logical
  if (c_associated(found_one)) then
    call c_f_pointer(found_one, f_found_one_ptr)
  else
    f_found_one_ptr => null()
  endif
  call tao_init_find_elements(f_u, f_search_string, f_eles%data, f_attribute_call_ptr, &
      f_found_one)

  ! out: f_found_one 0D_NOT_logical
  call c_f_pointer(found_one, f_found_one_ptr)
  f_found_one_ptr = f_found_one
end subroutine
subroutine fortran_tao_init_global (init_file) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: init_file
  character(len=4096), target :: f_init_file
  character(kind=c_char), pointer :: f_init_file_ptr(:)
  ! ** End of parameters **
  ! in: f_init_file 0D_NOT_character
  if (.not. c_associated(init_file)) return
  call c_f_pointer(init_file, f_init_file_ptr, [huge(0)])
  call to_f_str(f_init_file_ptr, f_init_file)
  call tao_init_global(f_init_file)

end subroutine
subroutine fortran_tao_init_lattice (lat_file, err_flag) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: lat_file
  character(len=4096), target :: f_lat_file
  character(kind=c_char), pointer :: f_lat_file_ptr(:)
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  ! ** End of parameters **
  ! in: f_lat_file 0D_NOT_character
  if (.not. c_associated(lat_file)) return
  call c_f_pointer(lat_file, f_lat_file_ptr, [huge(0)])
  call to_f_str(f_lat_file_ptr, f_lat_file)
  ! in: f_err_flag 0D_NOT_logical
  f_err_flag = err_flag
  call tao_init_lattice(f_lat_file, f_err_flag)

end subroutine
subroutine fortran_tao_init_plotting (plot_file) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: plot_file
  character(len=4096), target :: f_plot_file
  character(kind=c_char), pointer :: f_plot_file_ptr(:)
  ! ** End of parameters **
  ! in: f_plot_file 0D_NOT_character
  if (.not. c_associated(plot_file)) return
  call c_f_pointer(plot_file, f_plot_file_ptr, [huge(0)])
  call to_f_str(f_plot_file_ptr, f_plot_file)
  call tao_init_plotting(f_plot_file)

end subroutine
subroutine fortran_tao_init_variables (var_file) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: var_file
  character(len=4096), target :: f_var_file
  character(kind=c_char), pointer :: f_var_file_ptr(:)
  ! ** End of parameters **
  ! in: f_var_file 0D_NOT_character
  if (.not. c_associated(var_file)) return
  call c_f_pointer(var_file, f_var_file_ptr, [huge(0)])
  call to_f_str(f_var_file_ptr, f_var_file)
  call tao_init_variables(f_var_file)

end subroutine
subroutine fortran_tao_inject_beam (u, model, ix_branch, beam, init_ok) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_lattice_struct, tao_universe_struct
  use bmad_struct, only: beam_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), value :: u  ! 0D_NOT_type
  type(tao_universe_struct), pointer :: f_u
  type(c_ptr), value :: model  ! 0D_NOT_type
  type(tao_lattice_struct), pointer :: f_model
  integer(c_int) :: ix_branch  ! 0D_NOT_integer
  integer :: f_ix_branch
  ! ** Out parameters **
  type(c_ptr), value :: beam  ! 0D_NOT_type
  type(beam_struct), pointer :: f_beam
  type(c_ptr), intent(in), value :: init_ok  ! 0D_NOT_logical
  logical :: f_init_ok
  logical(c_bool), pointer :: f_init_ok_ptr
  ! ** End of parameters **
  ! in: f_u 0D_NOT_type
  if (.not. c_associated(u)) return
  call c_f_pointer(u, f_u)
  ! in: f_model 0D_NOT_type
  if (.not. c_associated(model)) return
  call c_f_pointer(model, f_model)
  ! in: f_ix_branch 0D_NOT_integer
  f_ix_branch = ix_branch
  ! out: f_beam 0D_NOT_type
  if (.not. c_associated(beam)) return
  call c_f_pointer(beam, f_beam)
  call tao_inject_beam(f_u, f_model, f_ix_branch, f_beam, f_init_ok)

  ! out: f_beam 0D_NOT_type
  ! TODO may require output conversion? 0D_NOT_type
  ! out: f_init_ok 0D_NOT_logical
  call c_f_pointer(init_ok, f_init_ok_ptr)
  f_init_ok_ptr = f_init_ok
end subroutine
subroutine fortran_tao_inject_particle (u, model, ix_branch) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_lattice_struct, tao_universe_struct
  implicit none
  ! ** In parameters **
  integer(c_int) :: ix_branch  ! 0D_NOT_integer
  integer :: f_ix_branch
  ! ** Inout parameters **
  type(c_ptr), value :: u  ! 0D_NOT_type
  type(tao_universe_struct), pointer :: f_u
  type(c_ptr), value :: model  ! 0D_NOT_type
  type(tao_lattice_struct), pointer :: f_model
  ! ** End of parameters **
  ! inout: f_u 0D_NOT_type
  if (.not. c_associated(u)) return
  call c_f_pointer(u, f_u)
  ! inout: f_model 0D_NOT_type
  if (.not. c_associated(model)) return
  call c_f_pointer(model, f_model)
  ! in: f_ix_branch 0D_NOT_integer
  f_ix_branch = ix_branch
  call tao_inject_particle(f_u, f_model, f_ix_branch)

end subroutine
subroutine fortran_tao_is_valid_name (name, why_invalid, is_valid) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: name
  character(len=4096), target :: f_name
  character(kind=c_char), pointer :: f_name_ptr(:)
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: why_invalid
  character(len=4096), target :: f_why_invalid
  character(kind=c_char), pointer :: f_why_invalid_ptr(:)
  type(c_ptr), intent(in), value :: is_valid  ! 0D_NOT_logical
  logical :: f_is_valid
  logical(c_bool), pointer :: f_is_valid_ptr
  ! ** End of parameters **
  ! in: f_name 0D_NOT_character
  if (.not. c_associated(name)) return
  call c_f_pointer(name, f_name_ptr, [huge(0)])
  call to_f_str(f_name_ptr, f_name)
  f_is_valid = tao_is_valid_name(f_name, f_why_invalid)

  ! out: f_why_invalid 0D_NOT_character
  call c_f_pointer(why_invalid, f_why_invalid_ptr, [len_trim(f_why_invalid) + 1])
  call to_c_str(f_why_invalid, f_why_invalid_ptr)
  ! out: f_is_valid 0D_NOT_logical
  call c_f_pointer(is_valid, f_is_valid_ptr)
  f_is_valid_ptr = f_is_valid
end subroutine
subroutine fortran_tao_json_cmd (input_str) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: input_str
  character(len=4096), target :: f_input_str
  character(kind=c_char), pointer :: f_input_str_ptr(:)
  ! ** End of parameters **
  ! in: f_input_str 0D_NOT_character
  if (.not. c_associated(input_str)) return
  call c_f_pointer(input_str, f_input_str_ptr, [huge(0)])
  call to_f_str(f_input_str_ptr, f_input_str)
  call tao_json_cmd(f_input_str)

end subroutine
subroutine fortran_tao_key_info_to_str (ix_key, ix_min_key, ix_max_key, key_str, header_str) &
    bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  integer(c_int) :: ix_key  ! 0D_NOT_integer
  integer :: f_ix_key
  integer(c_int) :: ix_min_key  ! 0D_NOT_integer
  integer :: f_ix_min_key
  integer(c_int) :: ix_max_key  ! 0D_NOT_integer
  integer :: f_ix_max_key
  type(c_ptr), intent(in), value :: key_str
  character(len=4096), target :: f_key_str
  character(kind=c_char), pointer :: f_key_str_ptr(:)
  type(c_ptr), intent(in), value :: header_str
  character(len=4096), target :: f_header_str
  character(kind=c_char), pointer :: f_header_str_ptr(:)
  ! ** End of parameters **
  ! in: f_ix_key 0D_NOT_integer
  f_ix_key = ix_key
  ! in: f_ix_min_key 0D_NOT_integer
  f_ix_min_key = ix_min_key
  ! in: f_ix_max_key 0D_NOT_integer
  f_ix_max_key = ix_max_key
  ! in: f_key_str 0D_NOT_character
  if (.not. c_associated(key_str)) return
  call c_f_pointer(key_str, f_key_str_ptr, [huge(0)])
  call to_f_str(f_key_str_ptr, f_key_str)
  ! in: f_header_str 0D_NOT_character
  if (.not. c_associated(header_str)) return
  call c_f_pointer(header_str, f_header_str_ptr, [huge(0)])
  call to_f_str(f_header_str_ptr, f_header_str)
  call tao_key_info_to_str(f_ix_key, f_ix_min_key, f_ix_max_key, f_key_str, f_header_str)

end subroutine
subroutine fortran_tao_lat_bookkeeper (u, tao_lat, err_flag) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_lattice_struct, tao_universe_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), value :: u  ! 0D_NOT_type
  type(tao_universe_struct), pointer :: f_u
  type(c_ptr), value :: tao_lat  ! 0D_NOT_type
  type(tao_lattice_struct), pointer :: f_tao_lat
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  logical(c_bool), pointer :: f_err_flag_ptr
  ! ** End of parameters **
  ! in: f_u 0D_NOT_type
  if (.not. c_associated(u)) then
    call c_f_pointer(err_flag, f_err_flag_ptr)
    f_err_flag_ptr = .true.
    return
  endif
  call c_f_pointer(u, f_u)
  ! in: f_tao_lat 0D_NOT_type
  if (.not. c_associated(tao_lat)) then
    call c_f_pointer(err_flag, f_err_flag_ptr)
    f_err_flag_ptr = .true.
    return
  endif
  call c_f_pointer(tao_lat, f_tao_lat)
  call tao_lat_bookkeeper(f_u, f_tao_lat, f_err_flag)

  ! out: f_err_flag 0D_NOT_logical
  call c_f_pointer(err_flag, f_err_flag_ptr)
  f_err_flag_ptr = f_err_flag
end subroutine
subroutine fortran_tao_lat_emit_calc (plane, emit_type, ele, modes, emit) bind(c)

  use array_desc_mod
  use bmad_struct, only: ele_struct, normal_modes_struct
  implicit none
  ! ** In parameters **
  integer(c_int) :: plane  ! 0D_NOT_integer
  integer :: f_plane
  integer(c_int) :: emit_type  ! 0D_NOT_integer
  integer :: f_emit_type
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: modes  ! 0D_NOT_type
  type(normal_modes_struct), pointer :: f_modes
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: emit  ! 0D_NOT_real
  real(rp) :: f_emit
  real(c_double), pointer :: f_emit_ptr
  ! ** End of parameters **
  ! in: f_plane 0D_NOT_integer
  f_plane = plane
  ! in: f_emit_type 0D_NOT_integer
  f_emit_type = emit_type
  ! in: f_ele 0D_NOT_type
  if (.not. c_associated(ele)) return
  call c_f_pointer(ele, f_ele)
  ! in: f_modes 0D_NOT_type
  if (.not. c_associated(modes)) return
  call c_f_pointer(modes, f_modes)
  f_emit = tao_lat_emit_calc(f_plane, f_emit_type, f_ele, f_modes)

  ! out: f_emit 0D_NOT_real
  call c_f_pointer(emit, f_emit_ptr)
  f_emit_ptr = f_emit
end subroutine
subroutine fortran_tao_lat_sigma_calc_needed (data_type, data_source, do_lat_sigma) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: data_type
  character(len=4096), target :: f_data_type
  character(kind=c_char), pointer :: f_data_type_ptr(:)
  type(c_ptr), intent(in), value :: data_source
  character(len=4096), target :: f_data_source
  character(kind=c_char), pointer :: f_data_source_ptr(:)
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: do_lat_sigma  ! 0D_NOT_logical
  logical :: f_do_lat_sigma
  logical(c_bool), pointer :: f_do_lat_sigma_ptr
  ! ** End of parameters **
  ! in: f_data_type 0D_NOT_character
  if (.not. c_associated(data_type)) return
  call c_f_pointer(data_type, f_data_type_ptr, [huge(0)])
  call to_f_str(f_data_type_ptr, f_data_type)
  ! in: f_data_source 0D_NOT_character
  if (.not. c_associated(data_source)) return
  call c_f_pointer(data_source, f_data_source_ptr, [huge(0)])
  call to_f_str(f_data_source_ptr, f_data_source)
  f_do_lat_sigma = tao_lat_sigma_calc_needed(f_data_type, f_data_source)

  ! out: f_do_lat_sigma 0D_NOT_logical
  call c_f_pointer(do_lat_sigma, f_do_lat_sigma_ptr)
  f_do_lat_sigma_ptr = f_do_lat_sigma
end subroutine
subroutine fortran_tao_lat_sigma_track (tao_lat, calc_ok, ix_branch, print_err, force_calc) &
    bind(c)

  use array_desc_mod
  use tao_struct, only: tao_lattice_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), value :: tao_lat  ! 0D_NOT_type
  type(tao_lattice_struct), pointer :: f_tao_lat
  integer(c_int) :: ix_branch  ! 0D_NOT_integer
  integer :: f_ix_branch
  type(c_ptr), intent(in), value :: print_err  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_print_err
  logical, target :: f_print_err_native
  logical, pointer :: f_print_err_native_ptr
  logical(c_bool), pointer :: f_print_err_ptr
  type(c_ptr), intent(in), value :: force_calc  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_force_calc
  logical, target :: f_force_calc_native
  logical, pointer :: f_force_calc_native_ptr
  logical(c_bool), pointer :: f_force_calc_ptr
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: calc_ok  ! 0D_NOT_logical
  logical :: f_calc_ok
  logical(c_bool), pointer :: f_calc_ok_ptr
  ! ** End of parameters **
  ! in: f_tao_lat 0D_NOT_type
  if (.not. c_associated(tao_lat)) return
  call c_f_pointer(tao_lat, f_tao_lat)
  ! in: f_ix_branch 0D_NOT_integer
  f_ix_branch = ix_branch
  ! in: f_print_err 0D_NOT_logical
  if (c_associated(print_err)) then
    call c_f_pointer(print_err, f_print_err_ptr)
    f_print_err_native = f_print_err_ptr
    f_print_err_native_ptr => f_print_err_native
  else
    f_print_err_native_ptr => null()
  endif
  ! in: f_force_calc 0D_NOT_logical
  if (c_associated(force_calc)) then
    call c_f_pointer(force_calc, f_force_calc_ptr)
    f_force_calc_native = f_force_calc_ptr
    f_force_calc_native_ptr => f_force_calc_native
  else
    f_force_calc_native_ptr => null()
  endif
  call tao_lat_sigma_track(f_tao_lat, f_calc_ok, f_ix_branch, f_print_err_native_ptr, &
      f_force_calc_native_ptr)

  ! out: f_calc_ok 0D_NOT_logical
  call c_f_pointer(calc_ok, f_calc_ok_ptr)
  f_calc_ok_ptr = f_calc_ok
end subroutine
subroutine fortran_tao_lattice_branches_equal_tao_lattice_branches (tlb1, tlb2) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_lattice_branch_struct
  implicit none
  ! ** In parameters **
  type(array_descriptor_t), intent(in) :: tlb2
  type(tao_lattice_branch_struct), pointer :: f_tlb2(:)
  type(tao_lattice_branch_struct), pointer :: f_tlb2_ptr(:)
  ! ** Inout parameters **
  type(array_descriptor_t), intent(in) :: tlb1
  type(tao_lattice_branch_struct), pointer :: f_tlb1(:)
  type(tao_lattice_branch_struct), pointer :: f_tlb1_ptr(:)
  ! ** End of parameters **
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

  use array_desc_mod
  implicit none
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: calc_ok  ! 0D_NOT_logical
  logical :: f_calc_ok
  logical(c_bool), pointer :: f_calc_ok_ptr
  type(c_ptr), intent(in), value :: print_err  ! 0D_NOT_logical
  logical :: f_print_err
  logical(c_bool), pointer :: f_print_err_ptr
  ! ** End of parameters **
  ! out: f_print_err 0D_NOT_logical
  if (c_associated(print_err)) then
    call c_f_pointer(print_err, f_print_err_ptr)
  else
    f_print_err_ptr => null()
  endif
  call tao_lattice_calc(f_calc_ok, f_print_err)

  ! out: f_calc_ok 0D_NOT_logical
  call c_f_pointer(calc_ok, f_calc_ok_ptr)
  f_calc_ok_ptr = f_calc_ok
  ! out: f_print_err 0D_NOT_logical
  call c_f_pointer(print_err, f_print_err_ptr)
  f_print_err_ptr = f_print_err
end subroutine
subroutine fortran_tao_lattice_equal_tao_lattice (lat1, lat2) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_lattice_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), value :: lat2  ! 0D_NOT_type
  type(tao_lattice_struct), pointer :: f_lat2
  ! ** Inout parameters **
  type(c_ptr), value :: lat1  ! 0D_NOT_type
  type(tao_lattice_struct), pointer :: f_lat1
  ! ** End of parameters **
  ! inout: f_lat1 0D_NOT_type
  if (.not. c_associated(lat1)) return
  call c_f_pointer(lat1, f_lat1)
  ! in: f_lat2 0D_NOT_type
  if (.not. c_associated(lat2)) return
  call c_f_pointer(lat2, f_lat2)
  call tao_lattice_equal_tao_lattice(f_lat1, f_lat2)

end subroutine
subroutine fortran_tao_limit_calc (limited) bind(c)

  use array_desc_mod
  implicit none
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: limited  ! 0D_NOT_logical
  logical :: f_limited
  logical(c_bool), pointer :: f_limited_ptr
  ! ** End of parameters **
  call tao_limit_calc(f_limited)

  ! out: f_limited 0D_NOT_logical
  call c_f_pointer(limited, f_limited_ptr)
  f_limited_ptr = f_limited
end subroutine
subroutine fortran_tao_lm_optimizer (abort) bind(c)

  use array_desc_mod
  implicit none
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: abort  ! 0D_NOT_logical
  logical :: f_abort
  logical(c_bool), pointer :: f_abort_ptr
  ! ** End of parameters **
  call tao_lm_optimizer(f_abort)

  ! out: f_abort 0D_NOT_logical
  call c_f_pointer(abort, f_abort_ptr)
  f_abort_ptr = f_abort
end subroutine
subroutine fortran_tao_lmdif_optimizer (abort) bind(c)

  use array_desc_mod
  implicit none
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: abort  ! 0D_NOT_logical
  logical :: f_abort
  logical(c_bool), pointer :: f_abort_ptr
  ! ** End of parameters **
  call tao_lmdif_optimizer(f_abort)

  ! out: f_abort 0D_NOT_logical
  call c_f_pointer(abort, f_abort_ptr)
  f_abort_ptr = f_abort
end subroutine
subroutine fortran_tao_load_this_datum (vec, ele_ref, ele_start, ele, datum_value, valid_value, &
    datum, branch, why_invalid, good) bind(c)

  use array_desc_mod
  use bmad_struct, only: branch_struct, ele_struct
  use tao_struct, only: tao_data_struct
  implicit none
  ! ** In parameters **
  real(c_double) :: datum_value  ! 0D_NOT_real
  real(rp) :: f_datum_value
  logical(c_bool) :: valid_value  ! 0D_NOT_logical
  logical :: f_valid_value
  type(c_ptr), intent(in), value :: why_invalid
  character(len=4096), target :: f_why_invalid
  character(kind=c_char), pointer :: f_why_invalid_ptr(:)
  character(len=4096), pointer :: f_why_invalid_call_ptr
  ! ** Inout parameters **
  type(array_descriptor_t), intent(in) :: vec
  real(rp), pointer :: f_vec(:)
  real(c_double), pointer :: f_vec_ptr(:)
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
  type(c_ptr), intent(in), value :: good
  type(logical_container_alloc), pointer :: f_good
  ! ** End of parameters **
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
  ! in: f_datum_value 0D_NOT_real
  f_datum_value = datum_value
  ! in: f_valid_value 0D_NOT_logical
  f_valid_value = valid_value
  ! inout: f_datum 0D_NOT_type
  if (.not. c_associated(datum)) return
  call c_f_pointer(datum, f_datum)
  ! inout: f_branch 0D_NOT_type
  if (.not. c_associated(branch)) return
  call c_f_pointer(branch, f_branch)
  ! in: f_why_invalid 0D_NOT_character
  if (c_associated(why_invalid)) then
    call c_f_pointer(why_invalid, f_why_invalid_ptr, [huge(0)])
    call to_f_str(f_why_invalid_ptr, f_why_invalid)
    f_why_invalid_call_ptr => f_why_invalid
  else
    f_why_invalid_call_ptr => null()
  endif
  !! container general array (1D_ALLOC_logical)
  nullify(f_good)
  if (c_associated(good))   call c_f_pointer(good, f_good)
  call tao_load_this_datum(f_vec(0:), f_ele_ref, f_ele_start, f_ele, f_datum_value, &
      f_valid_value, f_datum, f_branch, f_why_invalid_call_ptr, f_good%data)

end subroutine
subroutine fortran_tao_locate_all_elements (ele_list, eles, err, ignore_blank) bind(c)

  use array_desc_mod
  use bmad_struct, only: ele_pointer_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: ele_list
  character(len=4096), target :: f_ele_list
  character(kind=c_char), pointer :: f_ele_list_ptr(:)
  type(c_ptr), intent(in), value :: ignore_blank  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_ignore_blank
  logical, target :: f_ignore_blank_native
  logical, pointer :: f_ignore_blank_native_ptr
  logical(c_bool), pointer :: f_ignore_blank_ptr
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: eles
  type(ele_pointer_struct_container_alloc), pointer :: f_eles
  type(c_ptr), intent(in), value :: err  ! 0D_NOT_logical
  logical :: f_err
  logical(c_bool), pointer :: f_err_ptr
  ! ** End of parameters **
  ! in: f_ele_list 0D_NOT_character
  if (.not. c_associated(ele_list)) return
  call c_f_pointer(ele_list, f_ele_list_ptr, [huge(0)])
  call to_f_str(f_ele_list_ptr, f_ele_list)
  !! container type array (1D_ALLOC_type)
  nullify(f_eles)
  if (c_associated(eles))   call c_f_pointer(eles, f_eles)
  ! in: f_ignore_blank 0D_NOT_logical
  if (c_associated(ignore_blank)) then
    call c_f_pointer(ignore_blank, f_ignore_blank_ptr)
    f_ignore_blank_native = f_ignore_blank_ptr
    f_ignore_blank_native_ptr => f_ignore_blank_native
  else
    f_ignore_blank_native_ptr => null()
  endif
  call tao_locate_all_elements(f_ele_list, f_eles%data, f_err, f_ignore_blank_native_ptr)

  ! out: f_err 0D_NOT_logical
  call c_f_pointer(err, f_err_ptr)
  f_err_ptr = f_err
end subroutine
subroutine fortran_tao_locate_elements (ele_list, ix_universe, eles, err, lat_type, &
    ignore_blank, err_stat_level, above_ubound_is_err, ix_branch, multiple_eles_is_err) bind(c)

  use array_desc_mod
  use bmad_struct, only: ele_pointer_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: ele_list
  character(len=4096), target :: f_ele_list
  character(kind=c_char), pointer :: f_ele_list_ptr(:)
  integer(c_int) :: ix_universe  ! 0D_NOT_integer
  integer :: f_ix_universe
  type(c_ptr), intent(in), value :: lat_type  ! 0D_NOT_integer
  integer(c_int) :: f_lat_type
  integer(c_int), pointer :: f_lat_type_ptr
  type(c_ptr), intent(in), value :: ignore_blank  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_ignore_blank
  logical, target :: f_ignore_blank_native
  logical, pointer :: f_ignore_blank_native_ptr
  logical(c_bool), pointer :: f_ignore_blank_ptr
  type(c_ptr), intent(in), value :: err_stat_level  ! 0D_NOT_integer
  integer(c_int) :: f_err_stat_level
  integer(c_int), pointer :: f_err_stat_level_ptr
  type(c_ptr), intent(in), value :: above_ubound_is_err  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_above_ubound_is_err
  logical, target :: f_above_ubound_is_err_native
  logical, pointer :: f_above_ubound_is_err_native_ptr
  logical(c_bool), pointer :: f_above_ubound_is_err_ptr
  type(c_ptr), intent(in), value :: ix_branch  ! 0D_NOT_integer
  integer(c_int) :: f_ix_branch
  integer(c_int), pointer :: f_ix_branch_ptr
  type(c_ptr), intent(in), value :: multiple_eles_is_err  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_multiple_eles_is_err
  logical, target :: f_multiple_eles_is_err_native
  logical, pointer :: f_multiple_eles_is_err_native_ptr
  logical(c_bool), pointer :: f_multiple_eles_is_err_ptr
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: eles
  type(ele_pointer_struct_container_alloc), pointer :: f_eles
  type(c_ptr), intent(in), value :: err  ! 0D_NOT_logical
  logical :: f_err
  logical(c_bool), pointer :: f_err_ptr
  ! ** End of parameters **
  ! in: f_ele_list 0D_NOT_character
  if (.not. c_associated(ele_list)) return
  call c_f_pointer(ele_list, f_ele_list_ptr, [huge(0)])
  call to_f_str(f_ele_list_ptr, f_ele_list)
  ! in: f_ix_universe 0D_NOT_integer
  f_ix_universe = ix_universe
  !! container type array (1D_ALLOC_type)
  nullify(f_eles)
  if (c_associated(eles))   call c_f_pointer(eles, f_eles)
  ! in: f_lat_type 0D_NOT_integer
  if (c_associated(lat_type)) then
    call c_f_pointer(lat_type, f_lat_type_ptr)
  else
    f_lat_type_ptr => null()
  endif
  ! in: f_ignore_blank 0D_NOT_logical
  if (c_associated(ignore_blank)) then
    call c_f_pointer(ignore_blank, f_ignore_blank_ptr)
    f_ignore_blank_native = f_ignore_blank_ptr
    f_ignore_blank_native_ptr => f_ignore_blank_native
  else
    f_ignore_blank_native_ptr => null()
  endif
  ! in: f_err_stat_level 0D_NOT_integer
  if (c_associated(err_stat_level)) then
    call c_f_pointer(err_stat_level, f_err_stat_level_ptr)
  else
    f_err_stat_level_ptr => null()
  endif
  ! in: f_above_ubound_is_err 0D_NOT_logical
  if (c_associated(above_ubound_is_err)) then
    call c_f_pointer(above_ubound_is_err, f_above_ubound_is_err_ptr)
    f_above_ubound_is_err_native = f_above_ubound_is_err_ptr
    f_above_ubound_is_err_native_ptr => f_above_ubound_is_err_native
  else
    f_above_ubound_is_err_native_ptr => null()
  endif
  ! in: f_ix_branch 0D_NOT_integer
  if (c_associated(ix_branch)) then
    call c_f_pointer(ix_branch, f_ix_branch_ptr)
  else
    f_ix_branch_ptr => null()
  endif
  ! in: f_multiple_eles_is_err 0D_NOT_logical
  if (c_associated(multiple_eles_is_err)) then
    call c_f_pointer(multiple_eles_is_err, f_multiple_eles_is_err_ptr)
    f_multiple_eles_is_err_native = f_multiple_eles_is_err_ptr
    f_multiple_eles_is_err_native_ptr => f_multiple_eles_is_err_native
  else
    f_multiple_eles_is_err_native_ptr => null()
  endif
  call tao_locate_elements(f_ele_list, f_ix_universe, f_eles%data, f_err, f_lat_type_ptr, &
      f_ignore_blank_native_ptr, f_err_stat_level_ptr, f_above_ubound_is_err_native_ptr, &
      f_ix_branch_ptr, f_multiple_eles_is_err_native_ptr)

  ! out: f_err 0D_NOT_logical
  call c_f_pointer(err, f_err_ptr)
  f_err_ptr = f_err
end subroutine
subroutine fortran_tao_mark_lattice_ele (lat) bind(c)

  use array_desc_mod
  use bmad_struct, only: lat_struct
  implicit none
  ! ** Inout parameters **
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  ! ** End of parameters **
  ! inout: f_lat 0D_NOT_type
  if (.not. c_associated(lat)) return
  call c_f_pointer(lat, f_lat)
  call tao_mark_lattice_ele(f_lat)

end subroutine
subroutine fortran_tao_merit (calc_ok, this_merit) bind(c)

  use array_desc_mod
  implicit none
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: calc_ok  ! 0D_NOT_logical
  logical :: f_calc_ok
  logical(c_bool), pointer :: f_calc_ok_ptr
  type(c_ptr), intent(in), value :: this_merit  ! 0D_NOT_real
  real(rp) :: f_this_merit
  real(c_double), pointer :: f_this_merit_ptr
  ! ** End of parameters **
  ! out: f_calc_ok 0D_NOT_logical
  if (c_associated(calc_ok)) then
    call c_f_pointer(calc_ok, f_calc_ok_ptr)
  else
    f_calc_ok_ptr => null()
  endif
  f_this_merit = tao_merit(f_calc_ok)

  ! out: f_calc_ok 0D_NOT_logical
  call c_f_pointer(calc_ok, f_calc_ok_ptr)
  f_calc_ok_ptr = f_calc_ok
  ! out: f_this_merit 0D_NOT_real
  call c_f_pointer(this_merit, f_this_merit_ptr)
  f_this_merit_ptr = f_this_merit
end subroutine
subroutine fortran_tao_next_switch (line, switch_list, return_next_word, switch_, err, &
    neg_num_not_switch, print_err) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: switch_list
  type(character_container_alloc), pointer :: f_switch_list
  character(200), allocatable :: f_switch_list_local(:)
  logical(c_bool) :: return_next_word  ! 0D_NOT_logical
  logical :: f_return_next_word
  type(c_ptr), intent(in), value :: neg_num_not_switch  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_neg_num_not_switch
  logical, target :: f_neg_num_not_switch_native
  logical, pointer :: f_neg_num_not_switch_native_ptr
  logical(c_bool), pointer :: f_neg_num_not_switch_ptr
  type(c_ptr), intent(in), value :: print_err  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_print_err
  logical, target :: f_print_err_native
  logical, pointer :: f_print_err_native_ptr
  logical(c_bool), pointer :: f_print_err_ptr
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: switch_
  character(len=4096), target :: f_switch
  character(kind=c_char), pointer :: f_switch_ptr(:)
  type(c_ptr), intent(in), value :: err  ! 0D_NOT_logical
  logical :: f_err
  logical(c_bool), pointer :: f_err_ptr
  ! ** Inout parameters **
  type(c_ptr), intent(in), value :: line
  character(len=4096), target :: f_line
  character(kind=c_char), pointer :: f_line_ptr(:)
  ! ** End of parameters **
  ! inout: f_line 0D_NOT_character
  if (.not. c_associated(line)) return
  call c_f_pointer(line, f_line_ptr, [huge(0)])
  call to_f_str(f_line_ptr, f_line)
  !! container character array (1D_NOT_character)
  nullify(f_switch_list)
  if (c_associated(switch_list))   call c_f_pointer(switch_list, f_switch_list)
  if (associated(f_switch_list)) then
    if (allocated(f_switch_list%data)) then
      allocate(f_switch_list_local, mold=f_switch_list%data)
      f_switch_list_local = f_switch_list%data
    endif
  endif
  ! in: f_return_next_word 0D_NOT_logical
  f_return_next_word = return_next_word
  ! in: f_neg_num_not_switch 0D_NOT_logical
  if (c_associated(neg_num_not_switch)) then
    call c_f_pointer(neg_num_not_switch, f_neg_num_not_switch_ptr)
    f_neg_num_not_switch_native = f_neg_num_not_switch_ptr
    f_neg_num_not_switch_native_ptr => f_neg_num_not_switch_native
  else
    f_neg_num_not_switch_native_ptr => null()
  endif
  ! in: f_print_err 0D_NOT_logical
  if (c_associated(print_err)) then
    call c_f_pointer(print_err, f_print_err_ptr)
    f_print_err_native = f_print_err_ptr
    f_print_err_native_ptr => f_print_err_native
  else
    f_print_err_native_ptr => null()
  endif
  call tao_next_switch(f_line, f_switch_list_local, f_return_next_word, f_switch, f_err, &
      f_neg_num_not_switch_native_ptr, f_print_err_native_ptr)

  ! inout: f_line 0D_NOT_character
  call c_f_pointer(line, f_line_ptr, [len_trim(f_line) + 1])
  call to_c_str(f_line, f_line_ptr)
  !! copy allocatable character result into container
  if (associated(f_switch_list)) then
    if (allocated(f_switch_list_local)) then
      if (allocated(f_switch_list%data)) deallocate(f_switch_list%data)
      allocate(f_switch_list%data, source=f_switch_list_local)
    endif
  endif
  ! out: f_switch 0D_NOT_character
  call c_f_pointer(switch_, f_switch_ptr, [len_trim(f_switch) + 1])
  call to_c_str(f_switch, f_switch_ptr)
  ! out: f_err 0D_NOT_logical
  call c_f_pointer(err, f_err_ptr)
  f_err_ptr = f_err
end subroutine
subroutine fortran_tao_next_word (line, word) bind(c)

  use array_desc_mod
  implicit none
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: word
  character(len=4096), target :: f_word
  character(kind=c_char), pointer :: f_word_ptr(:)
  ! ** Inout parameters **
  type(c_ptr), intent(in), value :: line
  character(len=4096), target :: f_line
  character(kind=c_char), pointer :: f_line_ptr(:)
  ! ** End of parameters **
  ! inout: f_line 0D_NOT_character
  if (.not. c_associated(line)) return
  call c_f_pointer(line, f_line_ptr, [huge(0)])
  call to_f_str(f_line_ptr, f_line)
  call tao_next_word(f_line, f_word)

  ! inout: f_line 0D_NOT_character
  call c_f_pointer(line, f_line_ptr, [len_trim(f_line) + 1])
  call to_c_str(f_line, f_line_ptr)
  ! out: f_word 0D_NOT_character
  call c_f_pointer(word, f_word_ptr, [len_trim(f_word) + 1])
  call to_c_str(f_word, f_word_ptr)
end subroutine
subroutine fortran_tao_one_turn_map_calc_needed (data_type, data_source, do_one_turn_map) &
    bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: data_type
  character(len=4096), target :: f_data_type
  character(kind=c_char), pointer :: f_data_type_ptr(:)
  type(c_ptr), intent(in), value :: data_source
  character(len=4096), target :: f_data_source
  character(kind=c_char), pointer :: f_data_source_ptr(:)
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: do_one_turn_map  ! 0D_NOT_logical
  logical :: f_do_one_turn_map
  logical(c_bool), pointer :: f_do_one_turn_map_ptr
  ! ** End of parameters **
  ! in: f_data_type 0D_NOT_character
  if (.not. c_associated(data_type)) return
  call c_f_pointer(data_type, f_data_type_ptr, [huge(0)])
  call to_f_str(f_data_type_ptr, f_data_type)
  ! in: f_data_source 0D_NOT_character
  if (.not. c_associated(data_source)) return
  call c_f_pointer(data_source, f_data_source_ptr, [huge(0)])
  call to_f_str(f_data_source_ptr, f_data_source)
  f_do_one_turn_map = tao_one_turn_map_calc_needed(f_data_type, f_data_source)

  ! out: f_do_one_turn_map 0D_NOT_logical
  call c_f_pointer(do_one_turn_map, f_do_one_turn_map_ptr)
  f_do_one_turn_map_ptr = f_do_one_turn_map
end subroutine
subroutine fortran_tao_open_file (file, iunit, file_name, error_severity, binary) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: file
  character(len=4096), target :: f_file
  character(kind=c_char), pointer :: f_file_ptr(:)
  type(c_ptr), intent(in), value :: file_name
  character(len=4096), target :: f_file_name
  character(kind=c_char), pointer :: f_file_name_ptr(:)
  integer(c_int) :: error_severity  ! 0D_NOT_integer
  integer :: f_error_severity
  type(c_ptr), intent(in), value :: binary  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_binary
  logical, target :: f_binary_native
  logical, pointer :: f_binary_native_ptr
  logical(c_bool), pointer :: f_binary_ptr
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: iunit  ! 0D_NOT_integer
  integer :: f_iunit
  integer(c_int), pointer :: f_iunit_ptr
  ! ** End of parameters **
  ! in: f_file 0D_NOT_character
  if (.not. c_associated(file)) return
  call c_f_pointer(file, f_file_ptr, [huge(0)])
  call to_f_str(f_file_ptr, f_file)
  ! in: f_file_name 0D_NOT_character
  if (.not. c_associated(file_name)) return
  call c_f_pointer(file_name, f_file_name_ptr, [huge(0)])
  call to_f_str(f_file_name_ptr, f_file_name)
  ! in: f_error_severity 0D_NOT_integer
  f_error_severity = error_severity
  ! in: f_binary 0D_NOT_logical
  if (c_associated(binary)) then
    call c_f_pointer(binary, f_binary_ptr)
    f_binary_native = f_binary_ptr
    f_binary_native_ptr => f_binary_native
  else
    f_binary_native_ptr => null()
  endif
  call tao_open_file(f_file, f_iunit, f_file_name, f_error_severity, f_binary_native_ptr)

  ! out: f_iunit 0D_NOT_integer
  call c_f_pointer(iunit, f_iunit_ptr)
  f_iunit_ptr = f_iunit
end subroutine
subroutine fortran_tao_open_scratch_file (err, iu) bind(c)

  use array_desc_mod
  implicit none
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: err  ! 0D_NOT_logical
  logical :: f_err
  logical(c_bool), pointer :: f_err_ptr
  type(c_ptr), intent(in), value :: iu  ! 0D_NOT_integer
  integer :: f_iu
  integer(c_int), pointer :: f_iu_ptr
  ! ** End of parameters **
  f_iu = tao_open_scratch_file(f_err)

  ! out: f_err 0D_NOT_logical
  call c_f_pointer(err, f_err_ptr)
  f_err_ptr = f_err
  ! out: f_iu 0D_NOT_integer
  call c_f_pointer(iu, f_iu_ptr)
  f_iu_ptr = f_iu
end subroutine
subroutine fortran_tao_optimization_status (datum, why_str) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_data_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), value :: datum  ! 0D_NOT_type
  type(tao_data_struct), pointer :: f_datum
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: why_str
  character(len=4096), target :: f_why_str
  character(kind=c_char), pointer :: f_why_str_ptr(:)
  ! ** End of parameters **
  ! in: f_datum 0D_NOT_type
  if (.not. c_associated(datum)) return
  call c_f_pointer(datum, f_datum)
  f_why_str = tao_optimization_status(f_datum)

  ! out: f_why_str 0D_NOT_character
  call c_f_pointer(why_str, f_why_str_ptr, [len_trim(f_why_str) + 1])
  call to_c_str(f_why_str, f_why_str_ptr)
end subroutine
subroutine fortran_tao_orbit_beta_wave_anal (plot) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_plot_struct
  implicit none
  ! ** Inout parameters **
  type(c_ptr), value :: plot  ! 0D_NOT_type
  type(tao_plot_struct), pointer :: f_plot
  ! ** End of parameters **
  ! inout: f_plot 0D_NOT_type
  if (.not. c_associated(plot)) return
  call c_f_pointer(plot, f_plot)
  call tao_orbit_beta_wave_anal(f_plot)

end subroutine
subroutine fortran_tao_oreint_building_wall_pt (pt_in, pt_out) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_building_wall_point_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), value :: pt_in  ! 0D_NOT_type
  type(tao_building_wall_point_struct), pointer :: f_pt_in
  ! ** Out parameters **
  type(c_ptr), value :: pt_out  ! 0D_NOT_type
  type(tao_building_wall_point_struct), pointer :: f_pt_out
  ! ** End of parameters **
  ! in: f_pt_in 0D_NOT_type
  if (.not. c_associated(pt_in)) return
  call c_f_pointer(pt_in, f_pt_in)
  ! out: f_pt_out 0D_NOT_type
  if (.not. c_associated(pt_out)) return
  call c_f_pointer(pt_out, f_pt_out)
  f_pt_out = tao_oreint_building_wall_pt(f_pt_in)

  ! out: f_pt_out 0D_NOT_type
  ! TODO may require output conversion? 0D_NOT_type
end subroutine
subroutine fortran_tao_param_value_at_s (dat_name, ele_to_s, ele_here, orbit, err_flag, &
    why_invalid, print_err, bad_datum, value) bind(c)

  use array_desc_mod
  use bmad_struct, only: coord_struct, ele_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: dat_name
  character(len=4096), target :: f_dat_name
  character(kind=c_char), pointer :: f_dat_name_ptr(:)
  type(c_ptr), value :: ele_to_s  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele_to_s
  type(c_ptr), value :: ele_here  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele_here
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  logical(c_bool), pointer :: f_err_flag_ptr
  type(c_ptr), intent(in), value :: why_invalid
  character(len=4096), target :: f_why_invalid
  character(kind=c_char), pointer :: f_why_invalid_ptr(:)
  character(len=4096), pointer :: f_why_invalid_call_ptr
  type(c_ptr), intent(in), value :: print_err  ! 0D_NOT_logical
  logical :: f_print_err
  logical(c_bool), pointer :: f_print_err_ptr
  type(c_ptr), intent(in), value :: bad_datum  ! 0D_NOT_logical
  logical :: f_bad_datum
  logical(c_bool), pointer :: f_bad_datum_ptr
  type(c_ptr), intent(in), value :: value  ! 0D_NOT_real
  real(rp) :: f_value
  real(c_double), pointer :: f_value_ptr
  ! ** End of parameters **
  ! in: f_dat_name 0D_NOT_character
  if (.not. c_associated(dat_name)) then
    call c_f_pointer(err_flag, f_err_flag_ptr)
    f_err_flag_ptr = .true.
    return
  endif
  call c_f_pointer(dat_name, f_dat_name_ptr, [huge(0)])
  call to_f_str(f_dat_name_ptr, f_dat_name)
  ! in: f_ele_to_s 0D_NOT_type
  if (.not. c_associated(ele_to_s)) then
    call c_f_pointer(err_flag, f_err_flag_ptr)
    f_err_flag_ptr = .true.
    return
  endif
  call c_f_pointer(ele_to_s, f_ele_to_s)
  ! in: f_ele_here 0D_NOT_type
  if (.not. c_associated(ele_here)) then
    call c_f_pointer(err_flag, f_err_flag_ptr)
    f_err_flag_ptr = .true.
    return
  endif
  call c_f_pointer(ele_here, f_ele_here)
  ! in: f_orbit 0D_NOT_type
  if (.not. c_associated(orbit)) then
    call c_f_pointer(err_flag, f_err_flag_ptr)
    f_err_flag_ptr = .true.
    return
  endif
  call c_f_pointer(orbit, f_orbit)
  ! out: f_why_invalid 0D_NOT_character
  if (c_associated(why_invalid)) then
    call c_f_pointer(why_invalid, f_why_invalid_ptr, [huge(0)])
    f_why_invalid_call_ptr => f_why_invalid
  else
    f_why_invalid_call_ptr => null()
  endif
  ! out: f_print_err 0D_NOT_logical
  if (c_associated(print_err)) then
    call c_f_pointer(print_err, f_print_err_ptr)
  else
    f_print_err_ptr => null()
  endif
  ! out: f_bad_datum 0D_NOT_logical
  if (c_associated(bad_datum)) then
    call c_f_pointer(bad_datum, f_bad_datum_ptr)
  else
    f_bad_datum_ptr => null()
  endif
  f_value = tao_param_value_at_s(f_dat_name, f_ele_to_s, f_ele_here, f_orbit, f_err_flag, &
      f_why_invalid_call_ptr, f_print_err, f_bad_datum)

  ! out: f_err_flag 0D_NOT_logical
  call c_f_pointer(err_flag, f_err_flag_ptr)
  f_err_flag_ptr = f_err_flag
  ! out: f_why_invalid 0D_NOT_character
  if (c_associated(why_invalid)) then
    call c_f_pointer(why_invalid, f_why_invalid_ptr, [len_trim(f_why_invalid) + 1])
    call to_c_str(f_why_invalid, f_why_invalid_ptr)
  endif
  ! out: f_print_err 0D_NOT_logical
  call c_f_pointer(print_err, f_print_err_ptr)
  f_print_err_ptr = f_print_err
  ! out: f_bad_datum 0D_NOT_logical
  call c_f_pointer(bad_datum, f_bad_datum_ptr)
  f_bad_datum_ptr = f_bad_datum
  ! out: f_value 0D_NOT_real
  call c_f_pointer(value, f_value_ptr)
  f_value_ptr = f_value
end subroutine
subroutine fortran_tao_param_value_routine (str, use_good_user, saved_prefix, stack, err_flag, &
    print_err, dflt_component, dflt_source, dflt_ele_ref, dflt_ele_start, dflt_ele, &
    dflt_dat_or_var_index, dflt_uni, dflt_eval_point, dflt_s_offset, dflt_orbit, datum, &
    drop_slaves) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_data_struct, tao_eval_node_struct
  use bmad_struct, only: coord_struct, ele_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: str
  character(len=4096), target :: f_str
  character(kind=c_char), pointer :: f_str_ptr(:)
  logical(c_bool) :: use_good_user  ! 0D_NOT_logical
  logical :: f_use_good_user
  type(c_ptr), intent(in), value :: saved_prefix
  character(len=4096), target :: f_saved_prefix
  character(kind=c_char), pointer :: f_saved_prefix_ptr(:)
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  logical(c_bool) :: print_err  ! 0D_NOT_logical
  logical :: f_print_err
  type(c_ptr), intent(in), value :: dflt_component
  character(len=4096), target :: f_dflt_component
  character(kind=c_char), pointer :: f_dflt_component_ptr(:)
  character(len=4096), pointer :: f_dflt_component_call_ptr
  type(c_ptr), intent(in), value :: dflt_source
  character(len=4096), target :: f_dflt_source
  character(kind=c_char), pointer :: f_dflt_source_ptr(:)
  character(len=4096), pointer :: f_dflt_source_call_ptr
  type(c_ptr), intent(in), value :: dflt_dat_or_var_index
  character(len=4096), target :: f_dflt_dat_or_var_index
  character(kind=c_char), pointer :: f_dflt_dat_or_var_index_ptr(:)
  character(len=4096), pointer :: f_dflt_dat_or_var_index_call_ptr
  type(c_ptr), intent(in), value :: dflt_uni  ! 0D_NOT_integer
  integer(c_int) :: f_dflt_uni
  integer(c_int), pointer :: f_dflt_uni_ptr
  type(c_ptr), intent(in), value :: dflt_eval_point  ! 0D_NOT_integer
  integer(c_int) :: f_dflt_eval_point
  integer(c_int), pointer :: f_dflt_eval_point_ptr
  type(c_ptr), intent(in), value :: dflt_s_offset  ! 0D_NOT_real
  real(c_double) :: f_dflt_s_offset
  real(c_double), pointer :: f_dflt_s_offset_ptr
  type(c_ptr), intent(in), value :: drop_slaves  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_drop_slaves
  logical, target :: f_drop_slaves_native
  logical, pointer :: f_drop_slaves_native_ptr
  logical(c_bool), pointer :: f_drop_slaves_ptr
  ! ** Inout parameters **
  type(c_ptr), value :: stack  ! 0D_NOT_type
  type(tao_eval_node_struct), pointer :: f_stack
  type(c_ptr), value :: dflt_ele_ref  ! 0D_PTR_type
  type(ele_struct), pointer :: f_dflt_ele_ref
  type(c_ptr), value :: dflt_ele_start  ! 0D_PTR_type
  type(ele_struct), pointer :: f_dflt_ele_start
  type(c_ptr), value :: dflt_ele  ! 0D_PTR_type
  type(ele_struct), pointer :: f_dflt_ele
  type(c_ptr), value :: dflt_orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_dflt_orbit
  type(c_ptr), value :: datum  ! 0D_NOT_type
  type(tao_data_struct), pointer :: f_datum
  ! ** End of parameters **
  ! in: f_str 0D_NOT_character
  if (.not. c_associated(str)) return
  call c_f_pointer(str, f_str_ptr, [huge(0)])
  call to_f_str(f_str_ptr, f_str)
  ! in: f_use_good_user 0D_NOT_logical
  f_use_good_user = use_good_user
  ! in: f_saved_prefix 0D_NOT_character
  if (.not. c_associated(saved_prefix)) return
  call c_f_pointer(saved_prefix, f_saved_prefix_ptr, [huge(0)])
  call to_f_str(f_saved_prefix_ptr, f_saved_prefix)
  ! inout: f_stack 0D_NOT_type
  if (.not. c_associated(stack)) return
  call c_f_pointer(stack, f_stack)
  ! in: f_err_flag 0D_NOT_logical
  f_err_flag = err_flag
  ! in: f_print_err 0D_NOT_logical
  f_print_err = print_err
  ! in: f_dflt_component 0D_NOT_character
  if (c_associated(dflt_component)) then
    call c_f_pointer(dflt_component, f_dflt_component_ptr, [huge(0)])
    call to_f_str(f_dflt_component_ptr, f_dflt_component)
    f_dflt_component_call_ptr => f_dflt_component
  else
    f_dflt_component_call_ptr => null()
  endif
  ! in: f_dflt_source 0D_NOT_character
  if (c_associated(dflt_source)) then
    call c_f_pointer(dflt_source, f_dflt_source_ptr, [huge(0)])
    call to_f_str(f_dflt_source_ptr, f_dflt_source)
    f_dflt_source_call_ptr => f_dflt_source
  else
    f_dflt_source_call_ptr => null()
  endif
  ! inout: f_dflt_ele_ref 0D_PTR_type
  nullify(f_dflt_ele_ref)
  if (c_associated(dflt_ele_ref))   call c_f_pointer(dflt_ele_ref, f_dflt_ele_ref)
  ! inout: f_dflt_ele_start 0D_PTR_type
  nullify(f_dflt_ele_start)
  if (c_associated(dflt_ele_start))   call c_f_pointer(dflt_ele_start, f_dflt_ele_start)
  ! inout: f_dflt_ele 0D_PTR_type
  nullify(f_dflt_ele)
  if (c_associated(dflt_ele))   call c_f_pointer(dflt_ele, f_dflt_ele)
  ! in: f_dflt_dat_or_var_index 0D_NOT_character
  if (c_associated(dflt_dat_or_var_index)) then
    call c_f_pointer(dflt_dat_or_var_index, f_dflt_dat_or_var_index_ptr, [huge(0)])
    call to_f_str(f_dflt_dat_or_var_index_ptr, f_dflt_dat_or_var_index)
    f_dflt_dat_or_var_index_call_ptr => f_dflt_dat_or_var_index
  else
    f_dflt_dat_or_var_index_call_ptr => null()
  endif
  ! in: f_dflt_uni 0D_NOT_integer
  if (c_associated(dflt_uni)) then
    call c_f_pointer(dflt_uni, f_dflt_uni_ptr)
  else
    f_dflt_uni_ptr => null()
  endif
  ! in: f_dflt_eval_point 0D_NOT_integer
  if (c_associated(dflt_eval_point)) then
    call c_f_pointer(dflt_eval_point, f_dflt_eval_point_ptr)
  else
    f_dflt_eval_point_ptr => null()
  endif
  ! in: f_dflt_s_offset 0D_NOT_real
  if (c_associated(dflt_s_offset)) then
    call c_f_pointer(dflt_s_offset, f_dflt_s_offset_ptr)
  else
    f_dflt_s_offset_ptr => null()
  endif
  ! inout: f_dflt_orbit 0D_NOT_type
  nullify(f_dflt_orbit)
  if (c_associated(dflt_orbit))   call c_f_pointer(dflt_orbit, f_dflt_orbit)
  ! inout: f_datum 0D_NOT_type
  nullify(f_datum)
  if (c_associated(datum))   call c_f_pointer(datum, f_datum)
  ! in: f_drop_slaves 0D_NOT_logical
  if (c_associated(drop_slaves)) then
    call c_f_pointer(drop_slaves, f_drop_slaves_ptr)
    f_drop_slaves_native = f_drop_slaves_ptr
    f_drop_slaves_native_ptr => f_drop_slaves_native
  else
    f_drop_slaves_native_ptr => null()
  endif
  call tao_param_value_routine(f_str, f_use_good_user, f_saved_prefix, f_stack, f_err_flag, &
      f_print_err, f_dflt_component_call_ptr, f_dflt_source_call_ptr, f_dflt_ele_ref, &
      f_dflt_ele_start, f_dflt_ele, f_dflt_dat_or_var_index_call_ptr, f_dflt_uni_ptr, &
      f_dflt_eval_point_ptr, f_dflt_s_offset_ptr, f_dflt_orbit, f_datum, &
      f_drop_slaves_native_ptr)

end subroutine
subroutine fortran_tao_parse_command_args (error, cmd_line) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: cmd_line
  character(len=4096), target :: f_cmd_line
  character(kind=c_char), pointer :: f_cmd_line_ptr(:)
  character(len=4096), pointer :: f_cmd_line_call_ptr
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: error  ! 0D_NOT_logical
  logical :: f_error
  logical(c_bool), pointer :: f_error_ptr
  ! ** End of parameters **
  ! in: f_cmd_line 0D_NOT_character
  if (c_associated(cmd_line)) then
    call c_f_pointer(cmd_line, f_cmd_line_ptr, [huge(0)])
    call to_f_str(f_cmd_line_ptr, f_cmd_line)
    f_cmd_line_call_ptr => f_cmd_line
  else
    f_cmd_line_call_ptr => null()
  endif
  call tao_parse_command_args(f_error, f_cmd_line_call_ptr)

  ! out: f_error 0D_NOT_logical
  call c_f_pointer(error, f_error_ptr)
  f_error_ptr = f_error
end subroutine
subroutine fortran_tao_parse_element_param_str (err, in_str, uni, element, parameter, where, &
    component) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: in_str
  character(len=4096), target :: f_in_str
  character(kind=c_char), pointer :: f_in_str_ptr(:)
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: err  ! 0D_NOT_logical
  logical :: f_err
  logical(c_bool), pointer :: f_err_ptr
  type(c_ptr), intent(in), value :: uni
  character(len=4096), target :: f_uni
  character(kind=c_char), pointer :: f_uni_ptr(:)
  type(c_ptr), intent(in), value :: element
  character(len=4096), target :: f_element
  character(kind=c_char), pointer :: f_element_ptr(:)
  type(c_ptr), intent(in), value :: parameter
  character(len=4096), target :: f_parameter
  character(kind=c_char), pointer :: f_parameter_ptr(:)
  type(c_ptr), intent(in), value :: where  ! 0D_NOT_integer
  integer :: f_where
  integer(c_int), pointer :: f_where_ptr
  type(c_ptr), intent(in), value :: component
  character(len=4096), target :: f_component
  character(kind=c_char), pointer :: f_component_ptr(:)
  ! ** End of parameters **
  ! in: f_in_str 0D_NOT_character
  if (.not. c_associated(in_str)) return
  call c_f_pointer(in_str, f_in_str_ptr, [huge(0)])
  call to_f_str(f_in_str_ptr, f_in_str)
  call tao_parse_element_param_str(f_err, f_in_str, f_uni, f_element, f_parameter, f_where, &
      f_component)

  ! out: f_err 0D_NOT_logical
  call c_f_pointer(err, f_err_ptr)
  f_err_ptr = f_err
  ! out: f_uni 0D_NOT_character
  call c_f_pointer(uni, f_uni_ptr, [len_trim(f_uni) + 1])
  call to_c_str(f_uni, f_uni_ptr)
  ! out: f_element 0D_NOT_character
  call c_f_pointer(element, f_element_ptr, [len_trim(f_element) + 1])
  call to_c_str(f_element, f_element_ptr)
  ! out: f_parameter 0D_NOT_character
  call c_f_pointer(parameter, f_parameter_ptr, [len_trim(f_parameter) + 1])
  call to_c_str(f_parameter, f_parameter_ptr)
  ! out: f_where 0D_NOT_integer
  call c_f_pointer(where, f_where_ptr)
  f_where_ptr = f_where
  ! out: f_component 0D_NOT_character
  call c_f_pointer(component, f_component_ptr, [len_trim(f_component) + 1])
  call to_c_str(f_component, f_component_ptr)
end subroutine
subroutine fortran_tao_particle_data_value (data_type, p, value, err, ele, ix_bunch) bind(c)

  use array_desc_mod
  use bmad_struct, only: coord_struct, ele_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: data_type
  character(len=4096), target :: f_data_type
  character(kind=c_char), pointer :: f_data_type_ptr(:)
  type(array_descriptor_t), intent(in) :: p
  type(coord_struct), pointer :: f_p(:)
  type(coord_struct), pointer :: f_p_ptr(:)
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  integer(c_int) :: ix_bunch  ! 0D_NOT_integer
  integer :: f_ix_bunch
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: value
  type(real_container_alloc), pointer :: f_value
  type(c_ptr), intent(in), value :: err  ! 0D_NOT_logical
  logical :: f_err
  logical(c_bool), pointer :: f_err_ptr
  ! ** End of parameters **
  ! in: f_data_type 0D_NOT_character
  if (.not. c_associated(data_type)) return
  call c_f_pointer(data_type, f_data_type_ptr, [huge(0)])
  call to_f_str(f_data_type_ptr, f_data_type)
  !! type array (1D_NOT_type)
  if (c_associated(p%data_ptr)) then
    call c_f_pointer(p%data_ptr, f_p_ptr, [p%dims(1)])
    f_p => f_p_ptr
  else
    f_p => null()
  endif
  !! container general array (1D_ALLOC_real)
  nullify(f_value)
  if (c_associated(value))   call c_f_pointer(value, f_value)
  ! in: f_ele 0D_NOT_type
  if (.not. c_associated(ele)) return
  call c_f_pointer(ele, f_ele)
  ! in: f_ix_bunch 0D_NOT_integer
  f_ix_bunch = ix_bunch
  call tao_particle_data_value(f_data_type, f_p, f_value%data, f_err, f_ele, f_ix_bunch)

  ! out: f_err 0D_NOT_logical
  call c_f_pointer(err, f_err_ptr)
  f_err_ptr = f_err
end subroutine
subroutine fortran_tao_pause_cmd (time) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  real(c_double) :: time  ! 0D_NOT_real
  real(rp) :: f_time
  ! ** End of parameters **
  ! in: f_time 0D_NOT_real
  f_time = time
  call tao_pause_cmd(f_time)

end subroutine
subroutine fortran_tao_phase_space_axis_index (data_type, err, ix_axis) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: data_type
  character(len=4096), target :: f_data_type
  character(kind=c_char), pointer :: f_data_type_ptr(:)
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: ix_axis  ! 0D_NOT_integer
  integer :: f_ix_axis
  integer(c_int), pointer :: f_ix_axis_ptr
  ! ** End of parameters **
  ! in: f_data_type 0D_NOT_character
  if (.not. c_associated(data_type)) return
  call c_f_pointer(data_type, f_data_type_ptr, [huge(0)])
  call to_f_str(f_data_type_ptr, f_data_type)
  ! in: f_err 0D_NOT_logical
  f_err = err
  f_ix_axis = tao_phase_space_axis_index(f_data_type, f_err)

  ! out: f_ix_axis 0D_NOT_integer
  call c_f_pointer(ix_axis, f_ix_axis_ptr)
  f_ix_axis_ptr = f_ix_axis
end subroutine
subroutine fortran_tao_phase_wave_anal (plot) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_plot_struct
  implicit none
  ! ** Inout parameters **
  type(c_ptr), value :: plot  ! 0D_NOT_type
  type(tao_plot_struct), pointer :: f_plot
  ! ** End of parameters **
  ! inout: f_plot 0D_NOT_type
  if (.not. c_associated(plot)) return
  call c_f_pointer(plot, f_plot)
  call tao_phase_wave_anal(f_plot)

end subroutine
subroutine fortran_tao_pick_universe (name_in, name_out, picked, err, ix_uni, explicit_uni, &
    dflt_uni, pure_uni) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: name_in
  character(len=4096), target :: f_name_in
  character(kind=c_char), pointer :: f_name_in_ptr(:)
  type(c_ptr), intent(in), value :: dflt_uni  ! 0D_NOT_integer
  integer(c_int) :: f_dflt_uni
  integer(c_int), pointer :: f_dflt_uni_ptr
  type(c_ptr), intent(in), value :: pure_uni  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_pure_uni
  logical, target :: f_pure_uni_native
  logical, pointer :: f_pure_uni_native_ptr
  logical(c_bool), pointer :: f_pure_uni_ptr
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: name_out
  character(len=4096), target :: f_name_out
  character(kind=c_char), pointer :: f_name_out_ptr(:)
  type(c_ptr), intent(in), value :: picked
  type(logical_container_alloc), pointer :: f_picked
  type(c_ptr), intent(in), value :: err  ! 0D_NOT_logical
  logical :: f_err
  logical(c_bool), pointer :: f_err_ptr
  type(c_ptr), intent(in), value :: ix_uni  ! 0D_NOT_integer
  integer :: f_ix_uni
  integer(c_int), pointer :: f_ix_uni_ptr
  type(c_ptr), intent(in), value :: explicit_uni  ! 0D_NOT_logical
  logical :: f_explicit_uni
  logical(c_bool), pointer :: f_explicit_uni_ptr
  ! ** End of parameters **
  ! in: f_name_in 0D_NOT_character
  if (.not. c_associated(name_in)) return
  call c_f_pointer(name_in, f_name_in_ptr, [huge(0)])
  call to_f_str(f_name_in_ptr, f_name_in)
  !! container general array (1D_ALLOC_logical)
  nullify(f_picked)
  if (c_associated(picked))   call c_f_pointer(picked, f_picked)
  ! out: f_ix_uni 0D_NOT_integer
  if (c_associated(ix_uni)) then
    call c_f_pointer(ix_uni, f_ix_uni_ptr)
  else
    f_ix_uni_ptr => null()
  endif
  ! out: f_explicit_uni 0D_NOT_logical
  if (c_associated(explicit_uni)) then
    call c_f_pointer(explicit_uni, f_explicit_uni_ptr)
  else
    f_explicit_uni_ptr => null()
  endif
  ! in: f_dflt_uni 0D_NOT_integer
  if (c_associated(dflt_uni)) then
    call c_f_pointer(dflt_uni, f_dflt_uni_ptr)
  else
    f_dflt_uni_ptr => null()
  endif
  ! in: f_pure_uni 0D_NOT_logical
  if (c_associated(pure_uni)) then
    call c_f_pointer(pure_uni, f_pure_uni_ptr)
    f_pure_uni_native = f_pure_uni_ptr
    f_pure_uni_native_ptr => f_pure_uni_native
  else
    f_pure_uni_native_ptr => null()
  endif
  call tao_pick_universe(f_name_in, f_name_out, f_picked%data, f_err, f_ix_uni, f_explicit_uni, &
      f_dflt_uni_ptr, f_pure_uni_native_ptr)

  ! out: f_name_out 0D_NOT_character
  call c_f_pointer(name_out, f_name_out_ptr, [len_trim(f_name_out) + 1])
  call to_c_str(f_name_out, f_name_out_ptr)
  ! out: f_err 0D_NOT_logical
  call c_f_pointer(err, f_err_ptr)
  f_err_ptr = f_err
  ! out: f_ix_uni 0D_NOT_integer
  call c_f_pointer(ix_uni, f_ix_uni_ptr)
  f_ix_uni_ptr = f_ix_uni
  ! out: f_explicit_uni 0D_NOT_logical
  call c_f_pointer(explicit_uni, f_explicit_uni_ptr)
  f_explicit_uni_ptr = f_explicit_uni
end subroutine
subroutine fortran_tao_pipe_cmd (input_str) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: input_str
  character(len=4096), target :: f_input_str
  character(kind=c_char), pointer :: f_input_str_ptr(:)
  ! ** End of parameters **
  ! in: f_input_str 0D_NOT_character
  if (.not. c_associated(input_str)) return
  call c_f_pointer(input_str, f_input_str_ptr, [huge(0)])
  call to_f_str(f_input_str_ptr, f_input_str)
  call tao_pipe_cmd(f_input_str)

end subroutine
subroutine fortran_tao_place_cmd (where, who, no_buffer) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: where
  character(len=4096), target :: f_where
  character(kind=c_char), pointer :: f_where_ptr(:)
  type(c_ptr), intent(in), value :: who
  character(len=4096), target :: f_who
  character(kind=c_char), pointer :: f_who_ptr(:)
  type(c_ptr), intent(in), value :: no_buffer  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_no_buffer
  logical, target :: f_no_buffer_native
  logical, pointer :: f_no_buffer_native_ptr
  logical(c_bool), pointer :: f_no_buffer_ptr
  ! ** End of parameters **
  ! in: f_where 0D_NOT_character
  if (.not. c_associated(where)) return
  call c_f_pointer(where, f_where_ptr, [huge(0)])
  call to_f_str(f_where_ptr, f_where)
  ! in: f_who 0D_NOT_character
  if (.not. c_associated(who)) return
  call c_f_pointer(who, f_who_ptr, [huge(0)])
  call to_f_str(f_who_ptr, f_who)
  ! in: f_no_buffer 0D_NOT_logical
  if (c_associated(no_buffer)) then
    call c_f_pointer(no_buffer, f_no_buffer_ptr)
    f_no_buffer_native = f_no_buffer_ptr
    f_no_buffer_native_ptr => f_no_buffer_native
  else
    f_no_buffer_native_ptr => null()
  endif
  call tao_place_cmd(f_where, f_who, f_no_buffer_native_ptr)

end subroutine
subroutine fortran_tao_plot_cmd (where, component) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: where
  character(len=4096), target :: f_where
  character(kind=c_char), pointer :: f_where_ptr(:)
  type(c_ptr), intent(in), value :: component
  character(len=4096), target :: f_component
  character(kind=c_char), pointer :: f_component_ptr(:)
  ! ** End of parameters **
  ! in: f_where 0D_NOT_character
  if (.not. c_associated(where)) return
  call c_f_pointer(where, f_where_ptr, [huge(0)])
  call to_f_str(f_where_ptr, f_where)
  ! in: f_component 0D_NOT_character
  if (.not. c_associated(component)) return
  call c_f_pointer(component, f_component_ptr, [huge(0)])
  call to_f_str(f_component_ptr, f_component)
  call tao_plot_cmd(f_where, f_component)

end subroutine
subroutine fortran_tao_plot_data (plot, graph) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_graph_struct, tao_plot_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), value :: plot  ! 0D_NOT_type
  type(tao_plot_struct), pointer :: f_plot
  type(c_ptr), value :: graph  ! 0D_NOT_type
  type(tao_graph_struct), pointer :: f_graph
  ! ** End of parameters **
  ! in: f_plot 0D_NOT_type
  if (.not. c_associated(plot)) return
  call c_f_pointer(plot, f_plot)
  ! in: f_graph 0D_NOT_type
  if (.not. c_associated(graph)) return
  call c_f_pointer(graph, f_graph)
  call tao_plot_data(f_plot, f_graph)

end subroutine
subroutine fortran_tao_plot_histogram (plot, graph) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_graph_struct, tao_plot_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), value :: plot  ! 0D_NOT_type
  type(tao_plot_struct), pointer :: f_plot
  type(c_ptr), value :: graph  ! 0D_NOT_type
  type(tao_graph_struct), pointer :: f_graph
  ! ** End of parameters **
  ! in: f_plot 0D_NOT_type
  if (.not. c_associated(plot)) return
  call c_f_pointer(plot, f_plot)
  ! in: f_graph 0D_NOT_type
  if (.not. c_associated(graph)) return
  call c_f_pointer(graph, f_graph)
  call tao_plot_histogram(f_plot, f_graph)

end subroutine
subroutine fortran_tao_plot_key_table (plot, graph) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_graph_struct, tao_plot_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), value :: plot  ! 0D_NOT_type
  type(tao_plot_struct), pointer :: f_plot
  type(c_ptr), value :: graph  ! 0D_NOT_type
  type(tao_graph_struct), pointer :: f_graph
  ! ** End of parameters **
  ! in: f_plot 0D_NOT_type
  if (.not. c_associated(plot)) return
  call c_f_pointer(plot, f_plot)
  ! in: f_graph 0D_NOT_type
  if (.not. c_associated(graph)) return
  call c_f_pointer(graph, f_graph)
  call tao_plot_key_table(f_plot, f_graph)

end subroutine
subroutine fortran_tao_plot_setup () bind(c)

  use array_desc_mod
  implicit none
  ! ** End of parameters **
  call tao_plot_setup()

end subroutine
subroutine fortran_tao_plot_struct_transfer (plot_in, plot_out) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_plot_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), value :: plot_in  ! 0D_NOT_type
  type(tao_plot_struct), pointer :: f_plot_in
  ! ** Out parameters **
  type(c_ptr), value :: plot_out  ! 0D_NOT_type
  type(tao_plot_struct), pointer :: f_plot_out
  ! ** End of parameters **
  ! in: f_plot_in 0D_NOT_type
  if (.not. c_associated(plot_in)) return
  call c_f_pointer(plot_in, f_plot_in)
  ! out: f_plot_out 0D_NOT_type
  if (.not. c_associated(plot_out)) return
  call c_f_pointer(plot_out, f_plot_out)
  call tao_plot_struct_transfer(f_plot_in, f_plot_out)

  ! out: f_plot_out 0D_NOT_type
  ! TODO may require output conversion? 0D_NOT_type
end subroutine
subroutine fortran_tao_plot_wave (plot, graph) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_graph_struct, tao_plot_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), value :: plot  ! 0D_NOT_type
  type(tao_plot_struct), pointer :: f_plot
  type(c_ptr), value :: graph  ! 0D_NOT_type
  type(tao_graph_struct), pointer :: f_graph
  ! ** End of parameters **
  ! in: f_plot 0D_NOT_type
  if (.not. c_associated(plot)) return
  call c_f_pointer(plot, f_plot)
  ! in: f_graph 0D_NOT_type
  if (.not. c_associated(graph)) return
  call c_f_pointer(graph, f_graph)
  call tao_plot_wave(f_plot, f_graph)

end subroutine
subroutine fortran_tao_pointer_to_branches (branch_str, branches, unis, err) bind(c)

  use array_desc_mod
  use bmad_struct, only: branch_pointer_struct
  use tao_struct, only: tao_universe_pointer_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: branch_str
  character(len=4096), target :: f_branch_str
  character(kind=c_char), pointer :: f_branch_str_ptr(:)
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: branches
  type(branch_pointer_struct_container_alloc), pointer :: f_branches
  type(c_ptr), intent(in), value :: unis
  type(tao_universe_pointer_struct_container_alloc), pointer :: f_unis
  type(c_ptr), intent(in), value :: err  ! 0D_NOT_logical
  logical :: f_err
  logical(c_bool), pointer :: f_err_ptr
  ! ** End of parameters **
  ! in: f_branch_str 0D_NOT_character
  if (.not. c_associated(branch_str)) return
  call c_f_pointer(branch_str, f_branch_str_ptr, [huge(0)])
  call to_f_str(f_branch_str_ptr, f_branch_str)
  !! container type array (1D_ALLOC_type)
  nullify(f_branches)
  if (c_associated(branches))   call c_f_pointer(branches, f_branches)
  !! container type array (1D_ALLOC_type)
  nullify(f_unis)
  if (c_associated(unis))   call c_f_pointer(unis, f_unis)
  call tao_pointer_to_branches(f_branch_str, f_branches%data, f_unis%data, f_err)

  ! out: f_err 0D_NOT_logical
  call c_f_pointer(err, f_err_ptr)
  f_err_ptr = f_err
end subroutine
subroutine fortran_tao_pointer_to_building_wall_shape (wall_name, e_shape) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_ele_shape_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: wall_name
  character(len=4096), target :: f_wall_name
  character(kind=c_char), pointer :: f_wall_name_ptr(:)
  ! ** Out parameters **
  type(c_ptr) :: e_shape  ! 0D_PTR_type
  type(tao_ele_shape_struct), pointer :: f_e_shape
  ! ** End of parameters **
  ! in: f_wall_name 0D_NOT_character
  if (.not. c_associated(wall_name)) return
  call c_f_pointer(wall_name, f_wall_name_ptr, [huge(0)])
  call to_f_str(f_wall_name_ptr, f_wall_name)
  ! out: f_e_shape 0D_PTR_type
  nullify(f_e_shape)
  if (c_associated(e_shape))   call c_f_pointer(e_shape, f_e_shape)
  f_e_shape => tao_pointer_to_building_wall_shape(f_wall_name)

  ! out: f_e_shape 0D_PTR_type
  e_shape = c_loc(f_e_shape)
end subroutine
subroutine fortran_tao_pointer_to_datum (d1, ele_name, datum_ptr) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_d1_data_struct, tao_data_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), value :: d1  ! 0D_NOT_type
  type(tao_d1_data_struct), pointer :: f_d1
  type(c_ptr), intent(in), value :: ele_name
  character(len=4096), target :: f_ele_name
  character(kind=c_char), pointer :: f_ele_name_ptr(:)
  ! ** Out parameters **
  type(c_ptr) :: datum_ptr  ! 0D_PTR_type
  type(tao_data_struct), pointer :: f_datum_ptr
  ! ** End of parameters **
  ! in: f_d1 0D_NOT_type
  if (.not. c_associated(d1)) return
  call c_f_pointer(d1, f_d1)
  ! in: f_ele_name 0D_NOT_character
  if (.not. c_associated(ele_name)) return
  call c_f_pointer(ele_name, f_ele_name_ptr, [huge(0)])
  call to_f_str(f_ele_name_ptr, f_ele_name)
  ! out: f_datum_ptr 0D_PTR_type
  nullify(f_datum_ptr)
  if (c_associated(datum_ptr))   call c_f_pointer(datum_ptr, f_datum_ptr)
  f_datum_ptr => tao_pointer_to_datum(f_d1, f_ele_name)

  ! out: f_datum_ptr 0D_PTR_type
  datum_ptr = c_loc(f_datum_ptr)
end subroutine
subroutine fortran_tao_pointer_to_datum_ele (lat, ele_name, ix_ele, datum, valid, why_invalid, &
    print_err, ele) bind(c)

  use array_desc_mod
  use bmad_struct, only: ele_struct, lat_struct
  use tao_struct, only: tao_data_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  type(c_ptr), intent(in), value :: ele_name
  character(len=4096), target :: f_ele_name
  character(kind=c_char), pointer :: f_ele_name_ptr(:)
  integer(c_int) :: ix_ele  ! 0D_NOT_integer
  integer :: f_ix_ele
  type(c_ptr), value :: datum  ! 0D_NOT_type
  type(tao_data_struct), pointer :: f_datum
  type(c_ptr), intent(in), value :: print_err  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_print_err
  logical, target :: f_print_err_native
  logical, pointer :: f_print_err_native_ptr
  logical(c_bool), pointer :: f_print_err_ptr
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: valid  ! 0D_NOT_logical
  logical :: f_valid
  logical(c_bool), pointer :: f_valid_ptr
  type(c_ptr), intent(in), value :: why_invalid
  character(len=4096), target :: f_why_invalid
  character(kind=c_char), pointer :: f_why_invalid_ptr(:)
  character(len=4096), pointer :: f_why_invalid_call_ptr
  type(c_ptr) :: ele  ! 0D_PTR_type
  type(ele_struct), pointer :: f_ele
  ! ** End of parameters **
  ! in: f_lat 0D_NOT_type
  if (.not. c_associated(lat)) return
  call c_f_pointer(lat, f_lat)
  ! in: f_ele_name 0D_NOT_character
  if (.not. c_associated(ele_name)) return
  call c_f_pointer(ele_name, f_ele_name_ptr, [huge(0)])
  call to_f_str(f_ele_name_ptr, f_ele_name)
  ! in: f_ix_ele 0D_NOT_integer
  f_ix_ele = ix_ele
  ! in: f_datum 0D_NOT_type
  if (.not. c_associated(datum)) return
  call c_f_pointer(datum, f_datum)
  ! out: f_why_invalid 0D_NOT_character
  if (c_associated(why_invalid)) then
    call c_f_pointer(why_invalid, f_why_invalid_ptr, [huge(0)])
    f_why_invalid_call_ptr => f_why_invalid
  else
    f_why_invalid_call_ptr => null()
  endif
  ! in: f_print_err 0D_NOT_logical
  if (c_associated(print_err)) then
    call c_f_pointer(print_err, f_print_err_ptr)
    f_print_err_native = f_print_err_ptr
    f_print_err_native_ptr => f_print_err_native
  else
    f_print_err_native_ptr => null()
  endif
  ! out: f_ele 0D_PTR_type
  nullify(f_ele)
  if (c_associated(ele))   call c_f_pointer(ele, f_ele)
  f_ele => tao_pointer_to_datum_ele(f_lat, f_ele_name, f_ix_ele, f_datum, f_valid, &
      f_why_invalid_call_ptr, f_print_err_native_ptr)

  ! out: f_valid 0D_NOT_logical
  call c_f_pointer(valid, f_valid_ptr)
  f_valid_ptr = f_valid
  ! out: f_why_invalid 0D_NOT_character
  if (c_associated(why_invalid)) then
    call c_f_pointer(why_invalid, f_why_invalid_ptr, [len_trim(f_why_invalid) + 1])
    call to_c_str(f_why_invalid, f_why_invalid_ptr)
  endif
  ! out: f_ele 0D_PTR_type
  ele = c_loc(f_ele)
end subroutine
subroutine fortran_tao_pointer_to_ele_shape (ix_uni, ele, ele_shape, dat_var_name, &
    dat_var_value, ix_shape_min, include_undrawn, e_shape) bind(c)

  use array_desc_mod
  use bmad_struct, only: ele_struct
  use tao_struct, only: tao_ele_shape_struct
  implicit none
  ! ** In parameters **
  integer(c_int) :: ix_uni  ! 0D_NOT_integer
  integer :: f_ix_uni
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(array_descriptor_t), intent(in) :: ele_shape
  type(tao_ele_shape_struct), pointer :: f_ele_shape(:)
  type(tao_ele_shape_struct), pointer :: f_ele_shape_ptr(:)
  type(c_ptr), intent(in), value :: include_undrawn  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_include_undrawn
  logical, target :: f_include_undrawn_native
  logical, pointer :: f_include_undrawn_native_ptr
  logical(c_bool), pointer :: f_include_undrawn_ptr
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: dat_var_name
  character(len=4096), target :: f_dat_var_name
  character(kind=c_char), pointer :: f_dat_var_name_ptr(:)
  character(len=4096), pointer :: f_dat_var_name_call_ptr
  type(c_ptr), intent(in), value :: dat_var_value  ! 0D_NOT_real
  real(rp) :: f_dat_var_value
  real(c_double), pointer :: f_dat_var_value_ptr
  type(c_ptr) :: e_shape  ! 0D_PTR_type
  type(tao_ele_shape_struct), pointer :: f_e_shape
  ! ** Inout parameters **
  type(c_ptr), intent(in), value :: ix_shape_min  ! 0D_NOT_integer
  integer(c_int) :: f_ix_shape_min
  integer(c_int), pointer :: f_ix_shape_min_ptr
  ! ** End of parameters **
  ! in: f_ix_uni 0D_NOT_integer
  f_ix_uni = ix_uni
  ! in: f_ele 0D_NOT_type
  if (.not. c_associated(ele)) return
  call c_f_pointer(ele, f_ele)
  !! type array (1D_NOT_type)
  if (c_associated(ele_shape%data_ptr)) then
    call c_f_pointer(ele_shape%data_ptr, f_ele_shape_ptr, [ele_shape%dims(1)])
    f_ele_shape => f_ele_shape_ptr
  else
    f_ele_shape => null()
  endif
  ! out: f_dat_var_name 0D_NOT_character
  if (c_associated(dat_var_name)) then
    call c_f_pointer(dat_var_name, f_dat_var_name_ptr, [huge(0)])
    f_dat_var_name_call_ptr => f_dat_var_name
  else
    f_dat_var_name_call_ptr => null()
  endif
  ! out: f_dat_var_value 0D_NOT_real
  if (c_associated(dat_var_value)) then
    call c_f_pointer(dat_var_value, f_dat_var_value_ptr)
  else
    f_dat_var_value_ptr => null()
  endif
  ! inout: f_ix_shape_min 0D_NOT_integer
  if (c_associated(ix_shape_min)) then
    call c_f_pointer(ix_shape_min, f_ix_shape_min_ptr)
  else
    f_ix_shape_min_ptr => null()
  endif
  ! in: f_include_undrawn 0D_NOT_logical
  if (c_associated(include_undrawn)) then
    call c_f_pointer(include_undrawn, f_include_undrawn_ptr)
    f_include_undrawn_native = f_include_undrawn_ptr
    f_include_undrawn_native_ptr => f_include_undrawn_native
  else
    f_include_undrawn_native_ptr => null()
  endif
  ! out: f_e_shape 0D_PTR_type
  nullify(f_e_shape)
  if (c_associated(e_shape))   call c_f_pointer(e_shape, f_e_shape)
  f_e_shape => tao_pointer_to_ele_shape(f_ix_uni, f_ele, f_ele_shape, f_dat_var_name_call_ptr, &
      f_dat_var_value, f_ix_shape_min_ptr, f_include_undrawn_native_ptr)

  ! out: f_dat_var_name 0D_NOT_character
  if (c_associated(dat_var_name)) then
    call c_f_pointer(dat_var_name, f_dat_var_name_ptr, [len_trim(f_dat_var_name) + 1])
    call to_c_str(f_dat_var_name, f_dat_var_name_ptr)
  endif
  ! out: f_dat_var_value 0D_NOT_real
  call c_f_pointer(dat_var_value, f_dat_var_value_ptr)
  f_dat_var_value_ptr = f_dat_var_value
  ! inout: f_ix_shape_min 0D_NOT_integer
  ! no output conversion for f_ix_shape_min
  ! out: f_e_shape 0D_PTR_type
  e_shape = c_loc(f_e_shape)
end subroutine
subroutine fortran_tao_pointer_to_tao_lat (u, lat_type, tao_lat) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_lattice_struct, tao_universe_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), value :: u  ! 0D_NOT_type
  type(tao_universe_struct), pointer :: f_u
  type(c_ptr), intent(in), value :: lat_type  ! 0D_NOT_integer
  integer(c_int) :: f_lat_type
  integer(c_int), pointer :: f_lat_type_ptr
  ! ** Out parameters **
  type(c_ptr) :: tao_lat  ! 0D_PTR_type
  type(tao_lattice_struct), pointer :: f_tao_lat
  ! ** End of parameters **
  ! in: f_u 0D_NOT_type
  if (.not. c_associated(u)) return
  call c_f_pointer(u, f_u)
  ! in: f_lat_type 0D_NOT_integer
  if (c_associated(lat_type)) then
    call c_f_pointer(lat_type, f_lat_type_ptr)
  else
    f_lat_type_ptr => null()
  endif
  ! out: f_tao_lat 0D_PTR_type
  nullify(f_tao_lat)
  if (c_associated(tao_lat))   call c_f_pointer(tao_lat, f_tao_lat)
  f_tao_lat => tao_pointer_to_tao_lat(f_u, f_lat_type_ptr)

  ! out: f_tao_lat 0D_PTR_type
  tao_lat = c_loc(f_tao_lat)
end subroutine
subroutine fortran_tao_pointer_to_universe_int (ix_uni, neg2_to_default, u) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_universe_struct
  implicit none
  ! ** In parameters **
  integer(c_int) :: ix_uni  ! 0D_NOT_integer
  integer :: f_ix_uni
  type(c_ptr), intent(in), value :: neg2_to_default  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_neg2_to_default
  logical, target :: f_neg2_to_default_native
  logical, pointer :: f_neg2_to_default_native_ptr
  logical(c_bool), pointer :: f_neg2_to_default_ptr
  ! ** Out parameters **
  type(c_ptr) :: u  ! 0D_PTR_type
  type(tao_universe_struct), pointer :: f_u
  ! ** End of parameters **
  ! in: f_ix_uni 0D_NOT_integer
  f_ix_uni = ix_uni
  ! in: f_neg2_to_default 0D_NOT_logical
  if (c_associated(neg2_to_default)) then
    call c_f_pointer(neg2_to_default, f_neg2_to_default_ptr)
    f_neg2_to_default_native = f_neg2_to_default_ptr
    f_neg2_to_default_native_ptr => f_neg2_to_default_native
  else
    f_neg2_to_default_native_ptr => null()
  endif
  ! out: f_u 0D_PTR_type
  nullify(f_u)
  if (c_associated(u))   call c_f_pointer(u, f_u)
  f_u => tao_pointer_to_universe(f_ix_uni, f_neg2_to_default_native_ptr)

  ! out: f_u 0D_PTR_type
  u = c_loc(f_u)
end subroutine
subroutine fortran_tao_pointer_to_universe_str (string, neg2_to_default, u) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_universe_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: neg2_to_default  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_neg2_to_default
  logical, target :: f_neg2_to_default_native
  logical, pointer :: f_neg2_to_default_native_ptr
  logical(c_bool), pointer :: f_neg2_to_default_ptr
  ! ** Out parameters **
  type(c_ptr) :: u  ! 0D_PTR_type
  type(tao_universe_struct), pointer :: f_u
  ! ** Inout parameters **
  type(c_ptr), intent(in), value :: string
  character(len=4096), target :: f_string
  character(kind=c_char), pointer :: f_string_ptr(:)
  ! ** End of parameters **
  ! inout: f_string 0D_NOT_character
  if (.not. c_associated(string)) return
  call c_f_pointer(string, f_string_ptr, [huge(0)])
  call to_f_str(f_string_ptr, f_string)
  ! in: f_neg2_to_default 0D_NOT_logical
  if (c_associated(neg2_to_default)) then
    call c_f_pointer(neg2_to_default, f_neg2_to_default_ptr)
    f_neg2_to_default_native = f_neg2_to_default_ptr
    f_neg2_to_default_native_ptr => f_neg2_to_default_native
  else
    f_neg2_to_default_native_ptr => null()
  endif
  ! out: f_u 0D_PTR_type
  nullify(f_u)
  if (c_associated(u))   call c_f_pointer(u, f_u)
  f_u => tao_pointer_to_universe(f_string, f_neg2_to_default_native_ptr)

  ! inout: f_string 0D_NOT_character
  call c_f_pointer(string, f_string_ptr, [len_trim(f_string) + 1])
  call to_c_str(f_string, f_string_ptr)
  ! out: f_u 0D_PTR_type
  u = c_loc(f_u)
end subroutine
subroutine fortran_tao_pointer_to_universes (name_in, unis, err, name_out, explicit_uni, &
    dflt_uni) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_universe_pointer_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: name_in
  character(len=4096), target :: f_name_in
  character(kind=c_char), pointer :: f_name_in_ptr(:)
  type(c_ptr), intent(in), value :: dflt_uni  ! 0D_NOT_integer
  integer(c_int) :: f_dflt_uni
  integer(c_int), pointer :: f_dflt_uni_ptr
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: unis
  type(tao_universe_pointer_struct_container_alloc), pointer :: f_unis
  type(c_ptr), intent(in), value :: err  ! 0D_NOT_logical
  logical :: f_err
  logical(c_bool), pointer :: f_err_ptr
  type(c_ptr), intent(in), value :: name_out
  character(len=4096), target :: f_name_out
  character(kind=c_char), pointer :: f_name_out_ptr(:)
  character(len=4096), pointer :: f_name_out_call_ptr
  type(c_ptr), intent(in), value :: explicit_uni  ! 0D_NOT_logical
  logical :: f_explicit_uni
  logical(c_bool), pointer :: f_explicit_uni_ptr
  ! ** End of parameters **
  ! in: f_name_in 0D_NOT_character
  if (.not. c_associated(name_in)) return
  call c_f_pointer(name_in, f_name_in_ptr, [huge(0)])
  call to_f_str(f_name_in_ptr, f_name_in)
  !! container type array (1D_ALLOC_type)
  nullify(f_unis)
  if (c_associated(unis))   call c_f_pointer(unis, f_unis)
  ! out: f_name_out 0D_NOT_character
  if (c_associated(name_out)) then
    call c_f_pointer(name_out, f_name_out_ptr, [huge(0)])
    f_name_out_call_ptr => f_name_out
  else
    f_name_out_call_ptr => null()
  endif
  ! out: f_explicit_uni 0D_NOT_logical
  if (c_associated(explicit_uni)) then
    call c_f_pointer(explicit_uni, f_explicit_uni_ptr)
  else
    f_explicit_uni_ptr => null()
  endif
  ! in: f_dflt_uni 0D_NOT_integer
  if (c_associated(dflt_uni)) then
    call c_f_pointer(dflt_uni, f_dflt_uni_ptr)
  else
    f_dflt_uni_ptr => null()
  endif
  call tao_pointer_to_universes(f_name_in, f_unis%data, f_err, f_name_out_call_ptr, &
      f_explicit_uni, f_dflt_uni_ptr)

  ! out: f_err 0D_NOT_logical
  call c_f_pointer(err, f_err_ptr)
  f_err_ptr = f_err
  ! out: f_name_out 0D_NOT_character
  if (c_associated(name_out)) then
    call c_f_pointer(name_out, f_name_out_ptr, [len_trim(f_name_out) + 1])
    call to_c_str(f_name_out, f_name_out_ptr)
  endif
  ! out: f_explicit_uni 0D_NOT_logical
  call c_f_pointer(explicit_uni, f_explicit_uni_ptr)
  f_explicit_uni_ptr = f_explicit_uni
end subroutine
subroutine fortran_tao_pointer_to_var_in_lattice (var, ix_uni, ele, err) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_var_struct
  use bmad_struct, only: ele_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), value :: var  ! 0D_NOT_type
  type(tao_var_struct), pointer :: f_var
  integer(c_int) :: ix_uni  ! 0D_NOT_integer
  integer :: f_ix_uni
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: err  ! 0D_NOT_logical
  logical :: f_err
  logical(c_bool), pointer :: f_err_ptr
  ! ** End of parameters **
  ! in: f_var 0D_NOT_type
  if (.not. c_associated(var)) return
  call c_f_pointer(var, f_var)
  ! in: f_ix_uni 0D_NOT_integer
  f_ix_uni = ix_uni
  ! in: f_ele 0D_NOT_type
  if (.not. c_associated(ele)) return
  call c_f_pointer(ele, f_ele)
  call tao_pointer_to_var_in_lattice(f_var, f_ix_uni, f_ele, f_err)

  ! out: f_err 0D_NOT_logical
  call c_f_pointer(err, f_err_ptr)
  f_err_ptr = f_err
end subroutine
subroutine fortran_tao_pointer_to_var_in_lattice2 (var, ix_uni, err) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_var_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), value :: var  ! 0D_NOT_type
  type(tao_var_struct), pointer :: f_var
  integer(c_int) :: ix_uni  ! 0D_NOT_integer
  integer :: f_ix_uni
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: err  ! 0D_NOT_logical
  logical :: f_err
  logical(c_bool), pointer :: f_err_ptr
  ! ** End of parameters **
  ! in: f_var 0D_NOT_type
  if (.not. c_associated(var)) return
  call c_f_pointer(var, f_var)
  ! in: f_ix_uni 0D_NOT_integer
  f_ix_uni = ix_uni
  call tao_pointer_to_var_in_lattice2(f_var, f_ix_uni, f_err)

  ! out: f_err 0D_NOT_logical
  call c_f_pointer(err, f_err_ptr)
  f_err_ptr = f_err
end subroutine
subroutine fortran_tao_print_command_line_info () bind(c)

  use array_desc_mod
  implicit none
  ! ** End of parameters **
  call tao_print_command_line_info()

end subroutine
subroutine fortran_tao_print_vars (iu, ix_uni, show_good_opt_only, tao_format, v_array) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_var_array_struct
  implicit none
  ! ** In parameters **
  integer(c_int) :: iu  ! 0D_NOT_integer
  integer :: f_iu
  integer(c_int) :: ix_uni  ! 0D_NOT_integer
  integer :: f_ix_uni
  type(c_ptr), intent(in), value :: show_good_opt_only  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_show_good_opt_only
  logical, target :: f_show_good_opt_only_native
  logical, pointer :: f_show_good_opt_only_native_ptr
  logical(c_bool), pointer :: f_show_good_opt_only_ptr
  type(c_ptr), intent(in), value :: tao_format  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_tao_format
  logical, target :: f_tao_format_native
  logical, pointer :: f_tao_format_native_ptr
  logical(c_bool), pointer :: f_tao_format_ptr
  type(array_descriptor_t), intent(in) :: v_array
  type(tao_var_array_struct), pointer :: f_v_array(:)
  type(tao_var_array_struct), pointer :: f_v_array_ptr(:)
  ! ** End of parameters **
  ! in: f_iu 0D_NOT_integer
  f_iu = iu
  ! in: f_ix_uni 0D_NOT_integer
  f_ix_uni = ix_uni
  ! in: f_show_good_opt_only 0D_NOT_logical
  if (c_associated(show_good_opt_only)) then
    call c_f_pointer(show_good_opt_only, f_show_good_opt_only_ptr)
    f_show_good_opt_only_native = f_show_good_opt_only_ptr
    f_show_good_opt_only_native_ptr => f_show_good_opt_only_native
  else
    f_show_good_opt_only_native_ptr => null()
  endif
  ! in: f_tao_format 0D_NOT_logical
  if (c_associated(tao_format)) then
    call c_f_pointer(tao_format, f_tao_format_ptr)
    f_tao_format_native = f_tao_format_ptr
    f_tao_format_native_ptr => f_tao_format_native
  else
    f_tao_format_native_ptr => null()
  endif
  !! type array (1D_NOT_type)
  if (c_associated(v_array%data_ptr)) then
    call c_f_pointer(v_array%data_ptr, f_v_array_ptr, [v_array%dims(1)])
    f_v_array => f_v_array_ptr
  else
    f_v_array => null()
  endif
  call tao_print_vars(f_iu, f_ix_uni, f_show_good_opt_only_native_ptr, f_tao_format_native_ptr, &
      f_v_array)

end subroutine
subroutine fortran_tao_ptc_normal_form (do_calc, tao_lat, ix_branch, rf_on) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_lattice_struct
  implicit none
  ! ** In parameters **
  logical(c_bool) :: do_calc  ! 0D_NOT_logical
  logical :: f_do_calc
  type(c_ptr), value :: tao_lat  ! 0D_NOT_type
  type(tao_lattice_struct), pointer :: f_tao_lat
  integer(c_int) :: ix_branch  ! 0D_NOT_integer
  integer :: f_ix_branch
  type(c_ptr), intent(in), value :: rf_on  ! 0D_NOT_integer
  integer(c_int) :: f_rf_on
  integer(c_int), pointer :: f_rf_on_ptr
  ! ** End of parameters **
  ! in: f_do_calc 0D_NOT_logical
  f_do_calc = do_calc
  ! in: f_tao_lat 0D_NOT_type
  if (.not. c_associated(tao_lat)) return
  call c_f_pointer(tao_lat, f_tao_lat)
  ! in: f_ix_branch 0D_NOT_integer
  f_ix_branch = ix_branch
  ! in: f_rf_on 0D_NOT_integer
  if (c_associated(rf_on)) then
    call c_f_pointer(rf_on, f_rf_on_ptr)
  else
    f_rf_on_ptr => null()
  endif
  call tao_ptc_normal_form(f_do_calc, f_tao_lat, f_ix_branch, f_rf_on_ptr)

end subroutine
subroutine fortran_tao_python_cmd (input_str) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: input_str
  character(len=4096), target :: f_input_str
  character(kind=c_char), pointer :: f_input_str_ptr(:)
  ! ** End of parameters **
  ! in: f_input_str 0D_NOT_character
  if (.not. c_associated(input_str)) return
  call c_f_pointer(input_str, f_input_str_ptr, [huge(0)])
  call to_f_str(f_input_str_ptr, f_input_str)
  call tao_python_cmd(f_input_str)

end subroutine
subroutine fortran_tao_quiet_set (set) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: set
  character(len=4096), target :: f_set
  character(kind=c_char), pointer :: f_set_ptr(:)
  ! ** End of parameters **
  ! in: f_set 0D_NOT_character
  if (.not. c_associated(set)) return
  call c_f_pointer(set, f_set_ptr, [huge(0)])
  call to_f_str(f_set_ptr, f_set)
  call tao_quiet_set(f_set)

end subroutine
subroutine fortran_tao_rad_int_calc_needed (data_type, data_source, do_rad_int) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: data_type
  character(len=4096), target :: f_data_type
  character(kind=c_char), pointer :: f_data_type_ptr(:)
  type(c_ptr), intent(in), value :: data_source
  character(len=4096), target :: f_data_source
  character(kind=c_char), pointer :: f_data_source_ptr(:)
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: do_rad_int  ! 0D_NOT_logical
  logical :: f_do_rad_int
  logical(c_bool), pointer :: f_do_rad_int_ptr
  ! ** End of parameters **
  ! in: f_data_type 0D_NOT_character
  if (.not. c_associated(data_type)) return
  call c_f_pointer(data_type, f_data_type_ptr, [huge(0)])
  call to_f_str(f_data_type_ptr, f_data_type)
  ! in: f_data_source 0D_NOT_character
  if (.not. c_associated(data_source)) return
  call c_f_pointer(data_source, f_data_source_ptr, [huge(0)])
  call to_f_str(f_data_source_ptr, f_data_source)
  f_do_rad_int = tao_rad_int_calc_needed(f_data_type, f_data_source)

  ! out: f_do_rad_int 0D_NOT_logical
  call c_f_pointer(do_rad_int, f_do_rad_int_ptr)
  f_do_rad_int_ptr = f_do_rad_int
end subroutine
subroutine fortran_tao_re_allocate_expression_info (info, n, exact) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_expression_info_struct
  implicit none
  ! ** In parameters **
  integer(c_int) :: n  ! 0D_NOT_integer
  integer :: f_n
  type(c_ptr), intent(in), value :: exact  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_exact
  logical, target :: f_exact_native
  logical, pointer :: f_exact_native_ptr
  logical(c_bool), pointer :: f_exact_ptr
  ! ** Inout parameters **
  type(c_ptr), intent(in), value :: info
  type(tao_expression_info_struct_container_alloc), pointer :: f_info
  ! ** End of parameters **
  !! container type array (1D_ALLOC_type)
  nullify(f_info)
  if (c_associated(info))   call c_f_pointer(info, f_info)
  ! in: f_n 0D_NOT_integer
  f_n = n
  ! in: f_exact 0D_NOT_logical
  if (c_associated(exact)) then
    call c_f_pointer(exact, f_exact_ptr)
    f_exact_native = f_exact_ptr
    f_exact_native_ptr => f_exact_native
  else
    f_exact_native_ptr => null()
  endif
  call tao_re_allocate_expression_info(f_info%data, f_n, f_exact_native_ptr)

end subroutine
subroutine fortran_tao_re_associate_node_array (tree, n, exact) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_eval_node_struct
  implicit none
  ! ** In parameters **
  integer(c_int) :: n  ! 0D_NOT_integer
  integer :: f_n
  type(c_ptr), intent(in), value :: exact  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_exact
  logical, target :: f_exact_native
  logical, pointer :: f_exact_native_ptr
  logical(c_bool), pointer :: f_exact_ptr
  ! ** Inout parameters **
  type(c_ptr), value :: tree  ! 0D_NOT_type
  type(tao_eval_node_struct), pointer :: f_tree
  ! ** End of parameters **
  ! inout: f_tree 0D_NOT_type
  if (.not. c_associated(tree)) return
  call c_f_pointer(tree, f_tree)
  ! in: f_n 0D_NOT_integer
  f_n = n
  ! in: f_exact 0D_NOT_logical
  if (c_associated(exact)) then
    call c_f_pointer(exact, f_exact_ptr)
    f_exact_native = f_exact_ptr
    f_exact_native_ptr => f_exact_native
  else
    f_exact_native_ptr => null()
  endif
  call tao_re_associate_node_array(f_tree, f_n, f_exact_native_ptr)

end subroutine
subroutine fortran_tao_re_execute (string, err) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: string
  character(len=4096), target :: f_string
  character(kind=c_char), pointer :: f_string_ptr(:)
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  ! ** End of parameters **
  ! in: f_string 0D_NOT_character
  if (.not. c_associated(string)) return
  call c_f_pointer(string, f_string_ptr, [huge(0)])
  call to_f_str(f_string_ptr, f_string)
  ! in: f_err 0D_NOT_logical
  f_err = err
  call tao_re_execute(f_string, f_err)

end subroutine
subroutine fortran_tao_read_cmd (which, unis, file, silent) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: which
  character(len=4096), target :: f_which
  character(kind=c_char), pointer :: f_which_ptr(:)
  type(c_ptr), intent(in), value :: unis
  character(len=4096), target :: f_unis
  character(kind=c_char), pointer :: f_unis_ptr(:)
  type(c_ptr), intent(in), value :: file
  character(len=4096), target :: f_file
  character(kind=c_char), pointer :: f_file_ptr(:)
  logical(c_bool) :: silent  ! 0D_NOT_logical
  logical :: f_silent
  ! ** End of parameters **
  ! in: f_which 0D_NOT_character
  if (.not. c_associated(which)) return
  call c_f_pointer(which, f_which_ptr, [huge(0)])
  call to_f_str(f_which_ptr, f_which)
  ! in: f_unis 0D_NOT_character
  if (.not. c_associated(unis)) return
  call c_f_pointer(unis, f_unis_ptr, [huge(0)])
  call to_f_str(f_unis_ptr, f_unis)
  ! in: f_file 0D_NOT_character
  if (.not. c_associated(file)) return
  call c_f_pointer(file, f_file_ptr, [huge(0)])
  call to_f_str(f_file_ptr, f_file)
  ! in: f_silent 0D_NOT_logical
  f_silent = silent
  call tao_read_cmd(f_which, f_unis, f_file, f_silent)

end subroutine
subroutine fortran_tao_read_phase_space_index (name, ixc, print_err, ix_ps) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: name
  character(len=4096), target :: f_name
  character(kind=c_char), pointer :: f_name_ptr(:)
  integer(c_int) :: ixc  ! 0D_NOT_integer
  integer :: f_ixc
  type(c_ptr), intent(in), value :: print_err  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_print_err
  logical, target :: f_print_err_native
  logical, pointer :: f_print_err_native_ptr
  logical(c_bool), pointer :: f_print_err_ptr
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: ix_ps  ! 0D_NOT_integer
  integer :: f_ix_ps
  integer(c_int), pointer :: f_ix_ps_ptr
  ! ** End of parameters **
  ! in: f_name 0D_NOT_character
  if (.not. c_associated(name)) return
  call c_f_pointer(name, f_name_ptr, [huge(0)])
  call to_f_str(f_name_ptr, f_name)
  ! in: f_ixc 0D_NOT_integer
  f_ixc = ixc
  ! in: f_print_err 0D_NOT_logical
  if (c_associated(print_err)) then
    call c_f_pointer(print_err, f_print_err_ptr)
    f_print_err_native = f_print_err_ptr
    f_print_err_native_ptr => f_print_err_native
  else
    f_print_err_native_ptr => null()
  endif
  f_ix_ps = tao_read_phase_space_index(f_name, f_ixc, f_print_err_native_ptr)

  ! out: f_ix_ps 0D_NOT_integer
  call c_f_pointer(ix_ps, f_ix_ps_ptr)
  f_ix_ps_ptr = f_ix_ps
end subroutine
subroutine fortran_tao_register_completion () bind(c)

  use array_desc_mod
  implicit none
  ! ** End of parameters **
  call tao_register_completion()

end subroutine
subroutine fortran_tao_regression_test (cmd_str) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: cmd_str
  character(len=4096), target :: f_cmd_str
  character(kind=c_char), pointer :: f_cmd_str_ptr(:)
  ! ** End of parameters **
  ! in: f_cmd_str 0D_NOT_character
  if (.not. c_associated(cmd_str)) return
  call c_f_pointer(cmd_str, f_cmd_str_ptr, [huge(0)])
  call to_f_str(f_cmd_str_ptr, f_cmd_str)
  call tao_regression_test(f_cmd_str)

end subroutine
subroutine fortran_tao_remove_blank_characters (str) bind(c)

  use array_desc_mod
  implicit none
  ! ** Inout parameters **
  type(c_ptr), intent(in), value :: str
  character(len=4096), target :: f_str
  character(kind=c_char), pointer :: f_str_ptr(:)
  ! ** End of parameters **
  ! inout: f_str 0D_NOT_character
  if (.not. c_associated(str)) return
  call c_f_pointer(str, f_str_ptr, [huge(0)])
  call to_f_str(f_str_ptr, f_str)
  call tao_remove_blank_characters(f_str)

  ! inout: f_str 0D_NOT_character
  call c_f_pointer(str, f_str_ptr, [len_trim(f_str) + 1])
  call to_c_str(f_str, f_str_ptr)
end subroutine
subroutine fortran_tao_run_cmd (which, abort) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: which
  character(len=4096), target :: f_which
  character(kind=c_char), pointer :: f_which_ptr(:)
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: abort  ! 0D_NOT_logical
  logical :: f_abort
  logical(c_bool), pointer :: f_abort_ptr
  ! ** End of parameters **
  ! in: f_which 0D_NOT_character
  if (.not. c_associated(which)) return
  call c_f_pointer(which, f_which_ptr, [huge(0)])
  call to_f_str(f_which_ptr, f_which)
  call tao_run_cmd(f_which, f_abort)

  ! out: f_abort 0D_NOT_logical
  call c_f_pointer(abort, f_abort_ptr)
  f_abort_ptr = f_abort
end subroutine
subroutine fortran_tao_run_program (command, lines, err) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: command
  character(len=4096), target :: f_command
  character(kind=c_char), pointer :: f_command_ptr(:)
  type(c_ptr), intent(in), value :: lines
  type(character_container_alloc), pointer :: f_lines
  character(200), allocatable :: f_lines_local(:)
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: err  ! 0D_NOT_logical
  logical :: f_err
  logical(c_bool), pointer :: f_err_ptr
  ! ** End of parameters **
  ! in: f_command 0D_NOT_character
  if (.not. c_associated(command)) return
  call c_f_pointer(command, f_command_ptr, [huge(0)])
  call to_f_str(f_command_ptr, f_command)
  !! container character array (1D_NOT_character)
  nullify(f_lines)
  if (c_associated(lines))   call c_f_pointer(lines, f_lines)
  if (associated(f_lines)) then
    if (allocated(f_lines%data)) then
      allocate(f_lines_local, mold=f_lines%data)
      f_lines_local = f_lines%data
    endif
  endif
  ! out: f_err 0D_NOT_logical
  if (c_associated(err)) then
    call c_f_pointer(err, f_err_ptr)
  else
    f_err_ptr => null()
  endif
  call tao_run_program(f_command, f_lines_local, f_err)

  !! copy allocatable character result into container
  if (associated(f_lines)) then
    if (allocated(f_lines_local)) then
      if (allocated(f_lines%data)) deallocate(f_lines%data)
      allocate(f_lines%data, source=f_lines_local)
    endif
  endif
  ! out: f_err 0D_NOT_logical
  call c_f_pointer(err, f_err_ptr)
  f_err_ptr = f_err
end subroutine
subroutine fortran_tao_run_python_script (script, lines, err) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: script
  character(len=4096), target :: f_script
  character(kind=c_char), pointer :: f_script_ptr(:)
  type(c_ptr), intent(in), value :: lines
  type(character_container_alloc), pointer :: f_lines
  character(200), allocatable :: f_lines_local(:)
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: err  ! 0D_NOT_logical
  logical :: f_err
  logical(c_bool), pointer :: f_err_ptr
  ! ** End of parameters **
  ! in: f_script 0D_NOT_character
  if (.not. c_associated(script)) return
  call c_f_pointer(script, f_script_ptr, [huge(0)])
  call to_f_str(f_script_ptr, f_script)
  !! container character array (1D_NOT_character)
  nullify(f_lines)
  if (c_associated(lines))   call c_f_pointer(lines, f_lines)
  if (associated(f_lines)) then
    if (allocated(f_lines%data)) then
      allocate(f_lines_local, mold=f_lines%data)
      f_lines_local = f_lines%data
    endif
  endif
  ! out: f_err 0D_NOT_logical
  if (c_associated(err)) then
    call c_f_pointer(err, f_err_ptr)
  else
    f_err_ptr => null()
  endif
  call tao_run_python_script(f_script, f_lines_local, f_err)

  !! copy allocatable character result into container
  if (associated(f_lines)) then
    if (allocated(f_lines_local)) then
      if (allocated(f_lines%data)) deallocate(f_lines%data)
      allocate(f_lines%data, source=f_lines_local)
    endif
  endif
  ! out: f_err 0D_NOT_logical
  call c_f_pointer(err, f_err_ptr)
  f_err_ptr = f_err
end subroutine
subroutine fortran_tao_scale_cmd (where, y_min_in, y_max_in, axis, include_wall, gang, exact, &
    turn_autoscale_off) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: where
  character(len=4096), target :: f_where
  character(kind=c_char), pointer :: f_where_ptr(:)
  real(c_double) :: y_min_in  ! 0D_NOT_real
  real(rp) :: f_y_min_in
  real(c_double) :: y_max_in  ! 0D_NOT_real
  real(rp) :: f_y_max_in
  type(c_ptr), intent(in), value :: axis
  character(len=4096), target :: f_axis
  character(kind=c_char), pointer :: f_axis_ptr(:)
  character(len=4096), pointer :: f_axis_call_ptr
  type(c_ptr), intent(in), value :: include_wall  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_include_wall
  logical, target :: f_include_wall_native
  logical, pointer :: f_include_wall_native_ptr
  logical(c_bool), pointer :: f_include_wall_ptr
  type(c_ptr), intent(in), value :: gang
  character(len=4096), target :: f_gang
  character(kind=c_char), pointer :: f_gang_ptr(:)
  character(len=4096), pointer :: f_gang_call_ptr
  type(c_ptr), intent(in), value :: exact  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_exact
  logical, target :: f_exact_native
  logical, pointer :: f_exact_native_ptr
  logical(c_bool), pointer :: f_exact_ptr
  type(c_ptr), intent(in), value :: turn_autoscale_off  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_turn_autoscale_off
  logical, target :: f_turn_autoscale_off_native
  logical, pointer :: f_turn_autoscale_off_native_ptr
  logical(c_bool), pointer :: f_turn_autoscale_off_ptr
  ! ** End of parameters **
  ! in: f_where 0D_NOT_character
  if (.not. c_associated(where)) return
  call c_f_pointer(where, f_where_ptr, [huge(0)])
  call to_f_str(f_where_ptr, f_where)
  ! in: f_y_min_in 0D_NOT_real
  f_y_min_in = y_min_in
  ! in: f_y_max_in 0D_NOT_real
  f_y_max_in = y_max_in
  ! in: f_axis 0D_NOT_character
  if (c_associated(axis)) then
    call c_f_pointer(axis, f_axis_ptr, [huge(0)])
    call to_f_str(f_axis_ptr, f_axis)
    f_axis_call_ptr => f_axis
  else
    f_axis_call_ptr => null()
  endif
  ! in: f_include_wall 0D_NOT_logical
  if (c_associated(include_wall)) then
    call c_f_pointer(include_wall, f_include_wall_ptr)
    f_include_wall_native = f_include_wall_ptr
    f_include_wall_native_ptr => f_include_wall_native
  else
    f_include_wall_native_ptr => null()
  endif
  ! in: f_gang 0D_NOT_character
  if (c_associated(gang)) then
    call c_f_pointer(gang, f_gang_ptr, [huge(0)])
    call to_f_str(f_gang_ptr, f_gang)
    f_gang_call_ptr => f_gang
  else
    f_gang_call_ptr => null()
  endif
  ! in: f_exact 0D_NOT_logical
  if (c_associated(exact)) then
    call c_f_pointer(exact, f_exact_ptr)
    f_exact_native = f_exact_ptr
    f_exact_native_ptr => f_exact_native
  else
    f_exact_native_ptr => null()
  endif
  ! in: f_turn_autoscale_off 0D_NOT_logical
  if (c_associated(turn_autoscale_off)) then
    call c_f_pointer(turn_autoscale_off, f_turn_autoscale_off_ptr)
    f_turn_autoscale_off_native = f_turn_autoscale_off_ptr
    f_turn_autoscale_off_native_ptr => f_turn_autoscale_off_native
  else
    f_turn_autoscale_off_native_ptr => null()
  endif
  call tao_scale_cmd(f_where, f_y_min_in, f_y_max_in, f_axis_call_ptr, &
      f_include_wall_native_ptr, f_gang_call_ptr, f_exact_native_ptr, &
      f_turn_autoscale_off_native_ptr)

end subroutine
subroutine fortran_tao_scale_graph (graph, y_min, y_max, axis, include_wall, y_range, y2_range) &
    bind(c)

  use array_desc_mod
  use tao_struct, only: tao_graph_struct
  implicit none
  ! ** In parameters **
  real(c_double) :: y_min  ! 0D_NOT_real
  real(rp) :: f_y_min
  real(c_double) :: y_max  ! 0D_NOT_real
  real(rp) :: f_y_max
  type(c_ptr), intent(in), value :: axis
  character(len=4096), target :: f_axis
  character(kind=c_char), pointer :: f_axis_ptr(:)
  character(len=4096), pointer :: f_axis_call_ptr
  type(c_ptr), intent(in), value :: include_wall  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_include_wall
  logical, target :: f_include_wall_native
  logical, pointer :: f_include_wall_native_ptr
  logical(c_bool), pointer :: f_include_wall_ptr
  ! ** Out parameters **
  type(array_descriptor_t), intent(in) :: y_range
  real(rp) :: f_y_range(2)
  real(c_double), pointer :: f_y_range_ptr(:)
  type(array_descriptor_t), intent(in) :: y2_range
  real(rp) :: f_y2_range(2)
  real(c_double), pointer :: f_y2_range_ptr(:)
  ! ** Inout parameters **
  type(c_ptr), value :: graph  ! 0D_NOT_type
  type(tao_graph_struct), pointer :: f_graph
  ! ** End of parameters **
  ! inout: f_graph 0D_NOT_type
  if (.not. c_associated(graph)) return
  call c_f_pointer(graph, f_graph)
  ! in: f_y_min 0D_NOT_real
  f_y_min = y_min
  ! in: f_y_max 0D_NOT_real
  f_y_max = y_max
  ! in: f_axis 0D_NOT_character
  if (c_associated(axis)) then
    call c_f_pointer(axis, f_axis_ptr, [huge(0)])
    call to_f_str(f_axis_ptr, f_axis)
    f_axis_call_ptr => f_axis
  else
    f_axis_call_ptr => null()
  endif
  ! in: f_include_wall 0D_NOT_logical
  if (c_associated(include_wall)) then
    call c_f_pointer(include_wall, f_include_wall_ptr)
    f_include_wall_native = f_include_wall_ptr
    f_include_wall_native_ptr => f_include_wall_native
  else
    f_include_wall_native_ptr => null()
  endif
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
  call tao_scale_graph(f_graph, f_y_min, f_y_max, f_axis_call_ptr, f_include_wall_native_ptr, &
      f_y_range, f_y2_range)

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

  use array_desc_mod
  use tao_struct, only: tao_universe_struct
  implicit none
  ! ** Inout parameters **
  type(c_ptr), value :: u  ! 0D_NOT_type
  type(tao_universe_struct), pointer :: f_u
  ! ** End of parameters **
  ! inout: f_u 0D_NOT_type
  if (.not. c_associated(u)) return
  call c_f_pointer(u, f_u)
  call tao_scale_ping_data(f_u)

end subroutine
subroutine fortran_tao_scale_plot (plot, y_min_in, y_max_in, axis, include_wall, gang, &
    skip_lat_layout) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_plot_struct
  implicit none
  ! ** In parameters **
  real(c_double) :: y_min_in  ! 0D_NOT_real
  real(rp) :: f_y_min_in
  real(c_double) :: y_max_in  ! 0D_NOT_real
  real(rp) :: f_y_max_in
  type(c_ptr), intent(in), value :: axis
  character(len=4096), target :: f_axis
  character(kind=c_char), pointer :: f_axis_ptr(:)
  character(len=4096), pointer :: f_axis_call_ptr
  type(c_ptr), intent(in), value :: include_wall  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_include_wall
  logical, target :: f_include_wall_native
  logical, pointer :: f_include_wall_native_ptr
  logical(c_bool), pointer :: f_include_wall_ptr
  type(c_ptr), intent(in), value :: gang
  character(len=4096), target :: f_gang
  character(kind=c_char), pointer :: f_gang_ptr(:)
  character(len=4096), pointer :: f_gang_call_ptr
  type(c_ptr), intent(in), value :: skip_lat_layout  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_skip_lat_layout
  logical, target :: f_skip_lat_layout_native
  logical, pointer :: f_skip_lat_layout_native_ptr
  logical(c_bool), pointer :: f_skip_lat_layout_ptr
  ! ** Inout parameters **
  type(c_ptr), value :: plot  ! 0D_NOT_type
  type(tao_plot_struct), pointer :: f_plot
  ! ** End of parameters **
  ! inout: f_plot 0D_NOT_type
  if (.not. c_associated(plot)) return
  call c_f_pointer(plot, f_plot)
  ! in: f_y_min_in 0D_NOT_real
  f_y_min_in = y_min_in
  ! in: f_y_max_in 0D_NOT_real
  f_y_max_in = y_max_in
  ! in: f_axis 0D_NOT_character
  if (c_associated(axis)) then
    call c_f_pointer(axis, f_axis_ptr, [huge(0)])
    call to_f_str(f_axis_ptr, f_axis)
    f_axis_call_ptr => f_axis
  else
    f_axis_call_ptr => null()
  endif
  ! in: f_include_wall 0D_NOT_logical
  if (c_associated(include_wall)) then
    call c_f_pointer(include_wall, f_include_wall_ptr)
    f_include_wall_native = f_include_wall_ptr
    f_include_wall_native_ptr => f_include_wall_native
  else
    f_include_wall_native_ptr => null()
  endif
  ! in: f_gang 0D_NOT_character
  if (c_associated(gang)) then
    call c_f_pointer(gang, f_gang_ptr, [huge(0)])
    call to_f_str(f_gang_ptr, f_gang)
    f_gang_call_ptr => f_gang
  else
    f_gang_call_ptr => null()
  endif
  ! in: f_skip_lat_layout 0D_NOT_logical
  if (c_associated(skip_lat_layout)) then
    call c_f_pointer(skip_lat_layout, f_skip_lat_layout_ptr)
    f_skip_lat_layout_native = f_skip_lat_layout_ptr
    f_skip_lat_layout_native_ptr => f_skip_lat_layout_native
  else
    f_skip_lat_layout_native_ptr => null()
  endif
  call tao_scale_plot(f_plot, f_y_min_in, f_y_max_in, f_axis_call_ptr, &
      f_include_wall_native_ptr, f_gang_call_ptr, f_skip_lat_layout_native_ptr)

end subroutine
subroutine fortran_tao_scratch_values_calc (ele_ref, ele_start, ele, datum, branch, orbit) &
    bind(c)

  use array_desc_mod
  use bmad_struct, only: branch_struct, coord_struct, ele_struct
  use tao_struct, only: tao_data_struct
  implicit none
  ! ** Inout parameters **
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
  ! ** End of parameters **
  ! inout: f_ele_ref 0D_PTR_type
  if (.not. c_associated(ele_ref)) return
  call c_f_pointer(ele_ref, f_ele_ref)
  ! inout: f_ele_start 0D_PTR_type
  if (.not. c_associated(ele_start)) return
  call c_f_pointer(ele_start, f_ele_start)
  ! inout: f_ele 0D_PTR_type
  if (.not. c_associated(ele)) return
  call c_f_pointer(ele, f_ele)
  ! inout: f_datum 0D_NOT_type
  if (.not. c_associated(datum)) return
  call c_f_pointer(datum, f_datum)
  ! inout: f_branch 0D_NOT_type
  if (.not. c_associated(branch)) return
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

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: who
  character(len=4096), target :: f_who
  character(kind=c_char), pointer :: f_who_ptr(:)
  type(c_ptr), intent(in), value :: value_str
  character(len=4096), target :: f_value_str
  character(kind=c_char), pointer :: f_value_str_ptr(:)
  type(c_ptr), intent(in), value :: branch_str
  character(len=4096), target :: f_branch_str
  character(kind=c_char), pointer :: f_branch_str_ptr(:)
  ! ** End of parameters **
  ! in: f_who 0D_NOT_character
  if (.not. c_associated(who)) return
  call c_f_pointer(who, f_who_ptr, [huge(0)])
  call to_f_str(f_who_ptr, f_who)
  ! in: f_value_str 0D_NOT_character
  if (.not. c_associated(value_str)) return
  call c_f_pointer(value_str, f_value_str_ptr, [huge(0)])
  call to_f_str(f_value_str_ptr, f_value_str)
  ! in: f_branch_str 0D_NOT_character
  if (.not. c_associated(branch_str)) return
  call c_f_pointer(branch_str, f_branch_str_ptr, [huge(0)])
  call to_f_str(f_branch_str_ptr, f_branch_str)
  call tao_set_beam_cmd(f_who, f_value_str, f_branch_str)

end subroutine
subroutine fortran_tao_set_beam_init_cmd (who, value_str, branch_str) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: who
  character(len=4096), target :: f_who
  character(kind=c_char), pointer :: f_who_ptr(:)
  type(c_ptr), intent(in), value :: value_str
  character(len=4096), target :: f_value_str
  character(kind=c_char), pointer :: f_value_str_ptr(:)
  type(c_ptr), intent(in), value :: branch_str
  character(len=4096), target :: f_branch_str
  character(kind=c_char), pointer :: f_branch_str_ptr(:)
  ! ** End of parameters **
  ! in: f_who 0D_NOT_character
  if (.not. c_associated(who)) return
  call c_f_pointer(who, f_who_ptr, [huge(0)])
  call to_f_str(f_who_ptr, f_who)
  ! in: f_value_str 0D_NOT_character
  if (.not. c_associated(value_str)) return
  call c_f_pointer(value_str, f_value_str_ptr, [huge(0)])
  call to_f_str(f_value_str_ptr, f_value_str)
  ! in: f_branch_str 0D_NOT_character
  if (.not. c_associated(branch_str)) return
  call c_f_pointer(branch_str, f_branch_str_ptr, [huge(0)])
  call to_f_str(f_branch_str_ptr, f_branch_str)
  call tao_set_beam_init_cmd(f_who, f_value_str, f_branch_str)

end subroutine
subroutine fortran_tao_set_bmad_com_cmd (who, value_str) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: who
  character(len=4096), target :: f_who
  character(kind=c_char), pointer :: f_who_ptr(:)
  type(c_ptr), intent(in), value :: value_str
  character(len=4096), target :: f_value_str
  character(kind=c_char), pointer :: f_value_str_ptr(:)
  ! ** End of parameters **
  ! in: f_who 0D_NOT_character
  if (.not. c_associated(who)) return
  call c_f_pointer(who, f_who_ptr, [huge(0)])
  call to_f_str(f_who_ptr, f_who)
  ! in: f_value_str 0D_NOT_character
  if (.not. c_associated(value_str)) return
  call c_f_pointer(value_str, f_value_str_ptr, [huge(0)])
  call to_f_str(f_value_str_ptr, f_value_str)
  call tao_set_bmad_com_cmd(f_who, f_value_str)

end subroutine
subroutine fortran_tao_set_branch_cmd (branch_str, component_str, value_str) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: branch_str
  character(len=4096), target :: f_branch_str
  character(kind=c_char), pointer :: f_branch_str_ptr(:)
  type(c_ptr), intent(in), value :: component_str
  character(len=4096), target :: f_component_str
  character(kind=c_char), pointer :: f_component_str_ptr(:)
  type(c_ptr), intent(in), value :: value_str
  character(len=4096), target :: f_value_str
  character(kind=c_char), pointer :: f_value_str_ptr(:)
  ! ** End of parameters **
  ! in: f_branch_str 0D_NOT_character
  if (.not. c_associated(branch_str)) return
  call c_f_pointer(branch_str, f_branch_str_ptr, [huge(0)])
  call to_f_str(f_branch_str_ptr, f_branch_str)
  ! in: f_component_str 0D_NOT_character
  if (.not. c_associated(component_str)) return
  call c_f_pointer(component_str, f_component_str_ptr, [huge(0)])
  call to_f_str(f_component_str_ptr, f_component_str)
  ! in: f_value_str 0D_NOT_character
  if (.not. c_associated(value_str)) return
  call c_f_pointer(value_str, f_value_str_ptr, [huge(0)])
  call to_f_str(f_value_str_ptr, f_value_str)
  call tao_set_branch_cmd(f_branch_str, f_component_str, f_value_str)

end subroutine
subroutine fortran_tao_set_calculate_cmd (switch_) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: switch_
  character(len=4096), target :: f_switch
  character(kind=c_char), pointer :: f_switch_ptr(:)
  character(len=4096), pointer :: f_switch_call_ptr
  ! ** End of parameters **
  ! in: f_switch 0D_NOT_character
  if (c_associated(switch_)) then
    call c_f_pointer(switch_, f_switch_ptr, [huge(0)])
    call to_f_str(f_switch_ptr, f_switch)
    f_switch_call_ptr => f_switch
  else
    f_switch_call_ptr => null()
  endif
  call tao_set_calculate_cmd(f_switch_call_ptr)

end subroutine
subroutine fortran_tao_set_curve_cmd (curve_name, component, value_str) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: curve_name
  character(len=4096), target :: f_curve_name
  character(kind=c_char), pointer :: f_curve_name_ptr(:)
  type(c_ptr), intent(in), value :: component
  character(len=4096), target :: f_component
  character(kind=c_char), pointer :: f_component_ptr(:)
  type(c_ptr), intent(in), value :: value_str
  character(len=4096), target :: f_value_str
  character(kind=c_char), pointer :: f_value_str_ptr(:)
  ! ** End of parameters **
  ! in: f_curve_name 0D_NOT_character
  if (.not. c_associated(curve_name)) return
  call c_f_pointer(curve_name, f_curve_name_ptr, [huge(0)])
  call to_f_str(f_curve_name_ptr, f_curve_name)
  ! in: f_component 0D_NOT_character
  if (.not. c_associated(component)) return
  call c_f_pointer(component, f_component_ptr, [huge(0)])
  call to_f_str(f_component_ptr, f_component)
  ! in: f_value_str 0D_NOT_character
  if (.not. c_associated(value_str)) return
  call c_f_pointer(value_str, f_value_str_ptr, [huge(0)])
  call to_f_str(f_value_str_ptr, f_value_str)
  call tao_set_curve_cmd(f_curve_name, f_component, f_value_str)

end subroutine
subroutine fortran_tao_set_curve_invalid (curve, why_invalid, print_err) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_curve_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: why_invalid
  character(len=4096), target :: f_why_invalid
  character(kind=c_char), pointer :: f_why_invalid_ptr(:)
  type(c_ptr), intent(in), value :: print_err  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_print_err
  logical, target :: f_print_err_native
  logical, pointer :: f_print_err_native_ptr
  logical(c_bool), pointer :: f_print_err_ptr
  ! ** Inout parameters **
  type(c_ptr), value :: curve  ! 0D_NOT_type
  type(tao_curve_struct), pointer :: f_curve
  ! ** End of parameters **
  ! inout: f_curve 0D_NOT_type
  if (.not. c_associated(curve)) return
  call c_f_pointer(curve, f_curve)
  ! in: f_why_invalid 0D_NOT_character
  if (.not. c_associated(why_invalid)) return
  call c_f_pointer(why_invalid, f_why_invalid_ptr, [huge(0)])
  call to_f_str(f_why_invalid_ptr, f_why_invalid)
  ! in: f_print_err 0D_NOT_logical
  if (c_associated(print_err)) then
    call c_f_pointer(print_err, f_print_err_ptr)
    f_print_err_native = f_print_err_ptr
    f_print_err_native_ptr => f_print_err_native
  else
    f_print_err_native_ptr => null()
  endif
  call tao_set_curve_invalid(f_curve, f_why_invalid, f_print_err_native_ptr)

end subroutine
subroutine fortran_tao_set_data_cmd (who_str, value_str, silent) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: who_str
  character(len=4096), target :: f_who_str
  character(kind=c_char), pointer :: f_who_str_ptr(:)
  type(c_ptr), intent(in), value :: value_str
  character(len=4096), target :: f_value_str
  character(kind=c_char), pointer :: f_value_str_ptr(:)
  type(c_ptr), intent(in), value :: silent  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_silent
  logical, target :: f_silent_native
  logical, pointer :: f_silent_native_ptr
  logical(c_bool), pointer :: f_silent_ptr
  ! ** End of parameters **
  ! in: f_who_str 0D_NOT_character
  if (.not. c_associated(who_str)) return
  call c_f_pointer(who_str, f_who_str_ptr, [huge(0)])
  call to_f_str(f_who_str_ptr, f_who_str)
  ! in: f_value_str 0D_NOT_character
  if (.not. c_associated(value_str)) return
  call c_f_pointer(value_str, f_value_str_ptr, [huge(0)])
  call to_f_str(f_value_str_ptr, f_value_str)
  ! in: f_silent 0D_NOT_logical
  if (c_associated(silent)) then
    call c_f_pointer(silent, f_silent_ptr)
    f_silent_native = f_silent_ptr
    f_silent_native_ptr => f_silent_native
  else
    f_silent_native_ptr => null()
  endif
  call tao_set_data_cmd(f_who_str, f_value_str, f_silent_native_ptr)

end subroutine
subroutine fortran_tao_set_data_useit_opt (data) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_data_struct
  implicit none
  ! ** In parameters **
  type(array_descriptor_t), intent(in) :: data
  type(tao_data_struct), pointer :: f_data(:)
  type(tao_data_struct), pointer :: f_data_ptr(:)
  ! ** End of parameters **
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

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: who_str
  character(len=4096), target :: f_who_str
  character(kind=c_char), pointer :: f_who_str_ptr(:)
  type(c_ptr), intent(in), value :: value_str
  character(len=4096), target :: f_value_str
  character(kind=c_char), pointer :: f_value_str_ptr(:)
  ! ** End of parameters **
  ! in: f_who_str 0D_NOT_character
  if (.not. c_associated(who_str)) return
  call c_f_pointer(who_str, f_who_str_ptr, [huge(0)])
  call to_f_str(f_who_str_ptr, f_who_str)
  ! in: f_value_str 0D_NOT_character
  if (.not. c_associated(value_str)) return
  call c_f_pointer(value_str, f_value_str_ptr, [huge(0)])
  call to_f_str(f_value_str_ptr, f_value_str)
  call tao_set_default_cmd(f_who_str, f_value_str)

end subroutine
subroutine fortran_tao_set_drawing_cmd (drawing, component, value_str) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_drawing_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), value :: drawing  ! 0D_NOT_type
  type(tao_drawing_struct), pointer :: f_drawing
  type(c_ptr), intent(in), value :: component
  character(len=4096), target :: f_component
  character(kind=c_char), pointer :: f_component_ptr(:)
  type(c_ptr), intent(in), value :: value_str
  character(len=4096), target :: f_value_str
  character(kind=c_char), pointer :: f_value_str_ptr(:)
  ! ** End of parameters **
  ! in: f_drawing 0D_NOT_type
  if (.not. c_associated(drawing)) return
  call c_f_pointer(drawing, f_drawing)
  ! in: f_component 0D_NOT_character
  if (.not. c_associated(component)) return
  call c_f_pointer(component, f_component_ptr, [huge(0)])
  call to_f_str(f_component_ptr, f_component)
  ! in: f_value_str 0D_NOT_character
  if (.not. c_associated(value_str)) return
  call c_f_pointer(value_str, f_value_str_ptr, [huge(0)])
  call to_f_str(f_value_str_ptr, f_value_str)
  call tao_set_drawing_cmd(f_drawing, f_component, f_value_str)

end subroutine
subroutine fortran_tao_set_dynamic_aperture_cmd (who, value_str) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: who
  character(len=4096), target :: f_who
  character(kind=c_char), pointer :: f_who_ptr(:)
  type(c_ptr), intent(in), value :: value_str
  character(len=4096), target :: f_value_str
  character(kind=c_char), pointer :: f_value_str_ptr(:)
  ! ** End of parameters **
  ! in: f_who 0D_NOT_character
  if (.not. c_associated(who)) return
  call c_f_pointer(who, f_who_ptr, [huge(0)])
  call to_f_str(f_who_ptr, f_who)
  ! in: f_value_str 0D_NOT_character
  if (.not. c_associated(value_str)) return
  call c_f_pointer(value_str, f_value_str_ptr, [huge(0)])
  call to_f_str(f_value_str_ptr, f_value_str)
  call tao_set_dynamic_aperture_cmd(f_who, f_value_str)

end subroutine
subroutine fortran_tao_set_elements_cmd (ele_list, attribute, value, update) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: ele_list
  character(len=4096), target :: f_ele_list
  character(kind=c_char), pointer :: f_ele_list_ptr(:)
  type(c_ptr), intent(in), value :: attribute
  character(len=4096), target :: f_attribute
  character(kind=c_char), pointer :: f_attribute_ptr(:)
  type(c_ptr), intent(in), value :: value
  character(len=4096), target :: f_value
  character(kind=c_char), pointer :: f_value_ptr(:)
  logical(c_bool) :: update  ! 0D_NOT_logical
  logical :: f_update
  ! ** End of parameters **
  ! in: f_ele_list 0D_NOT_character
  if (.not. c_associated(ele_list)) return
  call c_f_pointer(ele_list, f_ele_list_ptr, [huge(0)])
  call to_f_str(f_ele_list_ptr, f_ele_list)
  ! in: f_attribute 0D_NOT_character
  if (.not. c_associated(attribute)) return
  call c_f_pointer(attribute, f_attribute_ptr, [huge(0)])
  call to_f_str(f_attribute_ptr, f_attribute)
  ! in: f_value 0D_NOT_character
  if (.not. c_associated(value)) return
  call c_f_pointer(value, f_value_ptr, [huge(0)])
  call to_f_str(f_value_ptr, f_value)
  ! in: f_update 0D_NOT_logical
  f_update = update
  call tao_set_elements_cmd(f_ele_list, f_attribute, f_value, f_update)

end subroutine
subroutine fortran_tao_set_flags_for_changed_attribute (u, ele_name, ele_ptr, val_ptr, who) &
    bind(c)

  use array_desc_mod
  use tao_struct, only: tao_universe_struct
  use bmad_struct, only: ele_struct
  use sim_utils_struct, only: all_pointer_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), value :: u  ! 0D_NOT_type
  type(tao_universe_struct), pointer :: f_u
  type(c_ptr), intent(in), value :: ele_name
  character(len=4096), target :: f_ele_name
  character(kind=c_char), pointer :: f_ele_name_ptr(:)
  type(c_ptr), value :: ele_ptr  ! 0D_PTR_type
  type(ele_struct), pointer :: f_ele_ptr
  type(c_ptr), value :: val_ptr  ! 0D_NOT_type
  type(all_pointer_struct), pointer :: f_val_ptr
  type(c_ptr), intent(in), value :: who
  character(len=4096), target :: f_who
  character(kind=c_char), pointer :: f_who_ptr(:)
  character(len=4096), pointer :: f_who_call_ptr
  ! ** End of parameters **
  ! in: f_u 0D_NOT_type
  if (.not. c_associated(u)) return
  call c_f_pointer(u, f_u)
  ! in: f_ele_name 0D_NOT_character
  if (.not. c_associated(ele_name)) return
  call c_f_pointer(ele_name, f_ele_name_ptr, [huge(0)])
  call to_f_str(f_ele_name_ptr, f_ele_name)
  ! in: f_ele_ptr 0D_PTR_type
  nullify(f_ele_ptr)
  if (c_associated(ele_ptr))   call c_f_pointer(ele_ptr, f_ele_ptr)
  ! in: f_val_ptr 0D_NOT_type
  nullify(f_val_ptr)
  if (c_associated(val_ptr))   call c_f_pointer(val_ptr, f_val_ptr)
  ! in: f_who 0D_NOT_character
  if (c_associated(who)) then
    call c_f_pointer(who, f_who_ptr, [huge(0)])
    call to_f_str(f_who_ptr, f_who)
    f_who_call_ptr => f_who
  else
    f_who_call_ptr => null()
  endif
  call tao_set_flags_for_changed_attribute(f_u, f_ele_name, f_ele_ptr, f_val_ptr, &
      f_who_call_ptr)

end subroutine
subroutine fortran_tao_set_floor_plan_axis_label (graph, axis_in, axis_out, which) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_graph_struct
  use quick_plot_struct, only: qp_axis_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: which
  character(len=4096), target :: f_which
  character(kind=c_char), pointer :: f_which_ptr(:)
  ! ** Inout parameters **
  type(c_ptr), value :: graph  ! 0D_NOT_type
  type(tao_graph_struct), pointer :: f_graph
  type(c_ptr), value :: axis_in  ! 0D_NOT_type
  type(qp_axis_struct), pointer :: f_axis_in
  type(c_ptr), value :: axis_out  ! 0D_NOT_type
  type(qp_axis_struct), pointer :: f_axis_out
  ! ** End of parameters **
  ! inout: f_graph 0D_NOT_type
  if (.not. c_associated(graph)) return
  call c_f_pointer(graph, f_graph)
  ! inout: f_axis_in 0D_NOT_type
  if (.not. c_associated(axis_in)) return
  call c_f_pointer(axis_in, f_axis_in)
  ! inout: f_axis_out 0D_NOT_type
  if (.not. c_associated(axis_out)) return
  call c_f_pointer(axis_out, f_axis_out)
  ! in: f_which 0D_NOT_character
  if (.not. c_associated(which)) return
  call c_f_pointer(which, f_which_ptr, [huge(0)])
  call to_f_str(f_which_ptr, f_which)
  call tao_set_floor_plan_axis_label(f_graph, f_axis_in, f_axis_out, f_which)

end subroutine
subroutine fortran_tao_set_geodesic_lm_cmd (who, value_str) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: who
  character(len=4096), target :: f_who
  character(kind=c_char), pointer :: f_who_ptr(:)
  type(c_ptr), intent(in), value :: value_str
  character(len=4096), target :: f_value_str
  character(kind=c_char), pointer :: f_value_str_ptr(:)
  ! ** End of parameters **
  ! in: f_who 0D_NOT_character
  if (.not. c_associated(who)) return
  call c_f_pointer(who, f_who_ptr, [huge(0)])
  call to_f_str(f_who_ptr, f_who)
  ! in: f_value_str 0D_NOT_character
  if (.not. c_associated(value_str)) return
  call c_f_pointer(value_str, f_value_str_ptr, [huge(0)])
  call to_f_str(f_value_str_ptr, f_value_str)
  call tao_set_geodesic_lm_cmd(f_who, f_value_str)

end subroutine
subroutine fortran_tao_set_global_cmd (who, value_str) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: who
  character(len=4096), target :: f_who
  character(kind=c_char), pointer :: f_who_ptr(:)
  type(c_ptr), intent(in), value :: value_str
  character(len=4096), target :: f_value_str
  character(kind=c_char), pointer :: f_value_str_ptr(:)
  ! ** End of parameters **
  ! in: f_who 0D_NOT_character
  if (.not. c_associated(who)) return
  call c_f_pointer(who, f_who_ptr, [huge(0)])
  call to_f_str(f_who_ptr, f_who)
  ! in: f_value_str 0D_NOT_character
  if (.not. c_associated(value_str)) return
  call c_f_pointer(value_str, f_value_str_ptr, [huge(0)])
  call to_f_str(f_value_str_ptr, f_value_str)
  call tao_set_global_cmd(f_who, f_value_str)

end subroutine
subroutine fortran_tao_set_graph_cmd (graph_name, component, value_str) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: graph_name
  character(len=4096), target :: f_graph_name
  character(kind=c_char), pointer :: f_graph_name_ptr(:)
  type(c_ptr), intent(in), value :: component
  character(len=4096), target :: f_component
  character(kind=c_char), pointer :: f_component_ptr(:)
  type(c_ptr), intent(in), value :: value_str
  character(len=4096), target :: f_value_str
  character(kind=c_char), pointer :: f_value_str_ptr(:)
  ! ** End of parameters **
  ! in: f_graph_name 0D_NOT_character
  if (.not. c_associated(graph_name)) return
  call c_f_pointer(graph_name, f_graph_name_ptr, [huge(0)])
  call to_f_str(f_graph_name_ptr, f_graph_name)
  ! in: f_component 0D_NOT_character
  if (.not. c_associated(component)) return
  call c_f_pointer(component, f_component_ptr, [huge(0)])
  call to_f_str(f_component_ptr, f_component)
  ! in: f_value_str 0D_NOT_character
  if (.not. c_associated(value_str)) return
  call c_f_pointer(value_str, f_value_str_ptr, [huge(0)])
  call to_f_str(f_value_str_ptr, f_value_str)
  call tao_set_graph_cmd(f_graph_name, f_component, f_value_str)

end subroutine
subroutine fortran_tao_set_integer_value (var, var_str, value_str, error, min_val, max_val, &
    print_err) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: var_str
  character(len=4096), target :: f_var_str
  character(kind=c_char), pointer :: f_var_str_ptr(:)
  type(c_ptr), intent(in), value :: value_str
  character(len=4096), target :: f_value_str
  character(kind=c_char), pointer :: f_value_str_ptr(:)
  type(c_ptr), intent(in), value :: min_val  ! 0D_NOT_integer
  integer(c_int) :: f_min_val
  integer(c_int), pointer :: f_min_val_ptr
  type(c_ptr), intent(in), value :: max_val  ! 0D_NOT_integer
  integer(c_int) :: f_max_val
  integer(c_int), pointer :: f_max_val_ptr
  type(c_ptr), intent(in), value :: print_err  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_print_err
  logical, target :: f_print_err_native
  logical, pointer :: f_print_err_native_ptr
  logical(c_bool), pointer :: f_print_err_ptr
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: var  ! 0D_NOT_integer
  integer :: f_var
  integer(c_int), pointer :: f_var_ptr
  type(c_ptr), intent(in), value :: error  ! 0D_NOT_logical
  logical :: f_error
  logical(c_bool), pointer :: f_error_ptr
  ! ** End of parameters **
  ! in: f_var_str 0D_NOT_character
  if (.not. c_associated(var_str)) return
  call c_f_pointer(var_str, f_var_str_ptr, [huge(0)])
  call to_f_str(f_var_str_ptr, f_var_str)
  ! in: f_value_str 0D_NOT_character
  if (.not. c_associated(value_str)) return
  call c_f_pointer(value_str, f_value_str_ptr, [huge(0)])
  call to_f_str(f_value_str_ptr, f_value_str)
  ! in: f_min_val 0D_NOT_integer
  if (c_associated(min_val)) then
    call c_f_pointer(min_val, f_min_val_ptr)
  else
    f_min_val_ptr => null()
  endif
  ! in: f_max_val 0D_NOT_integer
  if (c_associated(max_val)) then
    call c_f_pointer(max_val, f_max_val_ptr)
  else
    f_max_val_ptr => null()
  endif
  ! in: f_print_err 0D_NOT_logical
  if (c_associated(print_err)) then
    call c_f_pointer(print_err, f_print_err_ptr)
    f_print_err_native = f_print_err_ptr
    f_print_err_native_ptr => f_print_err_native
  else
    f_print_err_native_ptr => null()
  endif
  call tao_set_integer_value(f_var, f_var_str, f_value_str, f_error, f_min_val_ptr, &
      f_max_val_ptr, f_print_err_native_ptr)

  ! out: f_var 0D_NOT_integer
  call c_f_pointer(var, f_var_ptr)
  f_var_ptr = f_var
  ! out: f_error 0D_NOT_logical
  call c_f_pointer(error, f_error_ptr)
  f_error_ptr = f_error
end subroutine
subroutine fortran_tao_set_invalid (datum, message, why_invalid, exterminate, err_level, &
    print_err) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_data_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), value :: datum  ! 0D_NOT_type
  type(tao_data_struct), pointer :: f_datum
  type(c_ptr), intent(in), value :: message
  character(len=4096), target :: f_message
  character(kind=c_char), pointer :: f_message_ptr(:)
  type(c_ptr), intent(in), value :: exterminate  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_exterminate
  logical, target :: f_exterminate_native
  logical, pointer :: f_exterminate_native_ptr
  logical(c_bool), pointer :: f_exterminate_ptr
  type(c_ptr), intent(in), value :: err_level  ! 0D_NOT_integer
  integer(c_int) :: f_err_level
  integer(c_int), pointer :: f_err_level_ptr
  type(c_ptr), intent(in), value :: print_err  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_print_err
  logical, target :: f_print_err_native
  logical, pointer :: f_print_err_native_ptr
  logical(c_bool), pointer :: f_print_err_ptr
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: why_invalid
  character(len=4096), target :: f_why_invalid
  character(kind=c_char), pointer :: f_why_invalid_ptr(:)
  character(len=4096), pointer :: f_why_invalid_call_ptr
  ! ** End of parameters **
  ! in: f_datum 0D_NOT_type
  if (.not. c_associated(datum)) return
  call c_f_pointer(datum, f_datum)
  ! in: f_message 0D_NOT_character
  if (.not. c_associated(message)) return
  call c_f_pointer(message, f_message_ptr, [huge(0)])
  call to_f_str(f_message_ptr, f_message)
  ! out: f_why_invalid 0D_NOT_character
  if (c_associated(why_invalid)) then
    call c_f_pointer(why_invalid, f_why_invalid_ptr, [huge(0)])
    f_why_invalid_call_ptr => f_why_invalid
  else
    f_why_invalid_call_ptr => null()
  endif
  ! in: f_exterminate 0D_NOT_logical
  if (c_associated(exterminate)) then
    call c_f_pointer(exterminate, f_exterminate_ptr)
    f_exterminate_native = f_exterminate_ptr
    f_exterminate_native_ptr => f_exterminate_native
  else
    f_exterminate_native_ptr => null()
  endif
  ! in: f_err_level 0D_NOT_integer
  if (c_associated(err_level)) then
    call c_f_pointer(err_level, f_err_level_ptr)
  else
    f_err_level_ptr => null()
  endif
  ! in: f_print_err 0D_NOT_logical
  if (c_associated(print_err)) then
    call c_f_pointer(print_err, f_print_err_ptr)
    f_print_err_native = f_print_err_ptr
    f_print_err_native_ptr => f_print_err_native
  else
    f_print_err_native_ptr => null()
  endif
  call tao_set_invalid(f_datum, f_message, f_why_invalid_call_ptr, f_exterminate_native_ptr, &
      f_err_level_ptr, f_print_err_native_ptr)

  ! out: f_why_invalid 0D_NOT_character
  if (c_associated(why_invalid)) then
    call c_f_pointer(why_invalid, f_why_invalid_ptr, [len_trim(f_why_invalid) + 1])
    call to_c_str(f_why_invalid, f_why_invalid_ptr)
  endif
end subroutine
subroutine fortran_tao_set_key_cmd (key_str, cmd_str) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: key_str
  character(len=4096), target :: f_key_str
  character(kind=c_char), pointer :: f_key_str_ptr(:)
  type(c_ptr), intent(in), value :: cmd_str
  character(len=4096), target :: f_cmd_str
  character(kind=c_char), pointer :: f_cmd_str_ptr(:)
  ! ** End of parameters **
  ! in: f_key_str 0D_NOT_character
  if (.not. c_associated(key_str)) return
  call c_f_pointer(key_str, f_key_str_ptr, [huge(0)])
  call to_f_str(f_key_str_ptr, f_key_str)
  ! in: f_cmd_str 0D_NOT_character
  if (.not. c_associated(cmd_str)) return
  call c_f_pointer(cmd_str, f_cmd_str_ptr, [huge(0)])
  call to_f_str(f_cmd_str_ptr, f_cmd_str)
  call tao_set_key_cmd(f_key_str, f_cmd_str)

end subroutine
subroutine fortran_tao_set_lattice_cmd (dest_lat, source_lat) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: dest_lat
  character(len=4096), target :: f_dest_lat
  character(kind=c_char), pointer :: f_dest_lat_ptr(:)
  type(c_ptr), intent(in), value :: source_lat
  character(len=4096), target :: f_source_lat
  character(kind=c_char), pointer :: f_source_lat_ptr(:)
  ! ** End of parameters **
  ! in: f_dest_lat 0D_NOT_character
  if (.not. c_associated(dest_lat)) return
  call c_f_pointer(dest_lat, f_dest_lat_ptr, [huge(0)])
  call to_f_str(f_dest_lat_ptr, f_dest_lat)
  ! in: f_source_lat 0D_NOT_character
  if (.not. c_associated(source_lat)) return
  call c_f_pointer(source_lat, f_source_lat_ptr, [huge(0)])
  call to_f_str(f_source_lat_ptr, f_source_lat)
  call tao_set_lattice_cmd(f_dest_lat, f_source_lat)

end subroutine
subroutine fortran_tao_set_logical_value (var, var_str, value_str, error) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: var_str
  character(len=4096), target :: f_var_str
  character(kind=c_char), pointer :: f_var_str_ptr(:)
  type(c_ptr), intent(in), value :: value_str
  character(len=4096), target :: f_value_str
  character(kind=c_char), pointer :: f_value_str_ptr(:)
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: var  ! 0D_NOT_logical
  logical :: f_var
  logical(c_bool), pointer :: f_var_ptr
  type(c_ptr), intent(in), value :: error  ! 0D_NOT_logical
  logical :: f_error
  logical(c_bool), pointer :: f_error_ptr
  ! ** End of parameters **
  ! in: f_var_str 0D_NOT_character
  if (.not. c_associated(var_str)) return
  call c_f_pointer(var_str, f_var_str_ptr, [huge(0)])
  call to_f_str(f_var_str_ptr, f_var_str)
  ! in: f_value_str 0D_NOT_character
  if (.not. c_associated(value_str)) return
  call c_f_pointer(value_str, f_value_str_ptr, [huge(0)])
  call to_f_str(f_value_str_ptr, f_value_str)
  call tao_set_logical_value(f_var, f_var_str, f_value_str, f_error)

  ! out: f_var 0D_NOT_logical
  call c_f_pointer(var, f_var_ptr)
  f_var_ptr = f_var
  ! out: f_error 0D_NOT_logical
  call c_f_pointer(error, f_error_ptr)
  f_error_ptr = f_error
end subroutine
subroutine fortran_tao_set_openmp_n_threads (n_threads) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  integer(c_int) :: n_threads  ! 0D_NOT_integer
  integer :: f_n_threads
  ! ** End of parameters **
  ! in: f_n_threads 0D_NOT_integer
  f_n_threads = n_threads
  call tao_set_openmp_n_threads(f_n_threads)

end subroutine
subroutine fortran_tao_set_opt_vars (var_vec, print_limit_warning) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(array_descriptor_t), intent(in) :: var_vec
  real(rp), pointer :: f_var_vec(:)
  real(c_double), pointer :: f_var_vec_ptr(:)
  type(c_ptr), intent(in), value :: print_limit_warning  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_print_limit_warning
  logical, target :: f_print_limit_warning_native
  logical, pointer :: f_print_limit_warning_native_ptr
  logical(c_bool), pointer :: f_print_limit_warning_ptr
  ! ** End of parameters **
  !! general array (1D_NOT_real) in
  if (c_associated(var_vec%data_ptr)) then
    call c_f_pointer(var_vec%data_ptr, f_var_vec_ptr, [var_vec%dims(1)])
    f_var_vec => f_var_vec_ptr
  else
    f_var_vec => null()
  endif
  ! in: f_print_limit_warning 0D_NOT_logical
  if (c_associated(print_limit_warning)) then
    call c_f_pointer(print_limit_warning, f_print_limit_warning_ptr)
    f_print_limit_warning_native = f_print_limit_warning_ptr
    f_print_limit_warning_native_ptr => f_print_limit_warning_native
  else
    f_print_limit_warning_native_ptr => null()
  endif
  call tao_set_opt_vars(f_var_vec, f_print_limit_warning_native_ptr)

end subroutine
subroutine fortran_tao_set_opti_de_param_cmd (who, value_str) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: who
  character(len=4096), target :: f_who
  character(kind=c_char), pointer :: f_who_ptr(:)
  type(c_ptr), intent(in), value :: value_str
  character(len=4096), target :: f_value_str
  character(kind=c_char), pointer :: f_value_str_ptr(:)
  ! ** End of parameters **
  ! in: f_who 0D_NOT_character
  if (.not. c_associated(who)) return
  call c_f_pointer(who, f_who_ptr, [huge(0)])
  call to_f_str(f_who_ptr, f_who)
  ! in: f_value_str 0D_NOT_character
  if (.not. c_associated(value_str)) return
  call c_f_pointer(value_str, f_value_str_ptr, [huge(0)])
  call to_f_str(f_value_str_ptr, f_value_str)
  call tao_set_opti_de_param_cmd(f_who, f_value_str)

end subroutine
subroutine fortran_tao_set_particle_start_cmd (who, value_str) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: who
  character(len=4096), target :: f_who
  character(kind=c_char), pointer :: f_who_ptr(:)
  type(c_ptr), intent(in), value :: value_str
  character(len=4096), target :: f_value_str
  character(kind=c_char), pointer :: f_value_str_ptr(:)
  ! ** End of parameters **
  ! in: f_who 0D_NOT_character
  if (.not. c_associated(who)) return
  call c_f_pointer(who, f_who_ptr, [huge(0)])
  call to_f_str(f_who_ptr, f_who)
  ! in: f_value_str 0D_NOT_character
  if (.not. c_associated(value_str)) return
  call c_f_pointer(value_str, f_value_str_ptr, [huge(0)])
  call to_f_str(f_value_str_ptr, f_value_str)
  call tao_set_particle_start_cmd(f_who, f_value_str)

end subroutine
subroutine fortran_tao_set_plot_cmd (plot_name, component, value_str) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: plot_name
  character(len=4096), target :: f_plot_name
  character(kind=c_char), pointer :: f_plot_name_ptr(:)
  type(c_ptr), intent(in), value :: component
  character(len=4096), target :: f_component
  character(kind=c_char), pointer :: f_component_ptr(:)
  type(c_ptr), intent(in), value :: value_str
  character(len=4096), target :: f_value_str
  character(kind=c_char), pointer :: f_value_str_ptr(:)
  ! ** End of parameters **
  ! in: f_plot_name 0D_NOT_character
  if (.not. c_associated(plot_name)) return
  call c_f_pointer(plot_name, f_plot_name_ptr, [huge(0)])
  call to_f_str(f_plot_name_ptr, f_plot_name)
  ! in: f_component 0D_NOT_character
  if (.not. c_associated(component)) return
  call c_f_pointer(component, f_component_ptr, [huge(0)])
  call to_f_str(f_component_ptr, f_component)
  ! in: f_value_str 0D_NOT_character
  if (.not. c_associated(value_str)) return
  call c_f_pointer(value_str, f_value_str_ptr, [huge(0)])
  call to_f_str(f_value_str_ptr, f_value_str)
  call tao_set_plot_cmd(f_plot_name, f_component, f_value_str)

end subroutine
subroutine fortran_tao_set_plot_page_cmd (component, value_str, value_str2) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: component
  character(len=4096), target :: f_component
  character(kind=c_char), pointer :: f_component_ptr(:)
  type(c_ptr), intent(in), value :: value_str
  character(len=4096), target :: f_value_str
  character(kind=c_char), pointer :: f_value_str_ptr(:)
  type(c_ptr), intent(in), value :: value_str2
  character(len=4096), target :: f_value_str2
  character(kind=c_char), pointer :: f_value_str2_ptr(:)
  character(len=4096), pointer :: f_value_str2_call_ptr
  ! ** End of parameters **
  ! in: f_component 0D_NOT_character
  if (.not. c_associated(component)) return
  call c_f_pointer(component, f_component_ptr, [huge(0)])
  call to_f_str(f_component_ptr, f_component)
  ! in: f_value_str 0D_NOT_character
  if (.not. c_associated(value_str)) return
  call c_f_pointer(value_str, f_value_str_ptr, [huge(0)])
  call to_f_str(f_value_str_ptr, f_value_str)
  ! in: f_value_str2 0D_NOT_character
  if (c_associated(value_str2)) then
    call c_f_pointer(value_str2, f_value_str2_ptr, [huge(0)])
    call to_f_str(f_value_str2_ptr, f_value_str2)
    f_value_str2_call_ptr => f_value_str2
  else
    f_value_str2_call_ptr => null()
  endif
  call tao_set_plot_page_cmd(f_component, f_value_str, f_value_str2_call_ptr)

end subroutine
subroutine fortran_tao_set_plotting (plot_input, plot_page, use_cmd_line_geom, reverse) bind(c)

  use array_desc_mod
  use tao_input_struct, only: tao_plot_page_input
  use tao_struct, only: tao_plot_page_struct
  implicit none
  ! ** In parameters **
  logical(c_bool) :: use_cmd_line_geom  ! 0D_NOT_logical
  logical :: f_use_cmd_line_geom
  type(c_ptr), intent(in), value :: reverse  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_reverse
  logical, target :: f_reverse_native
  logical, pointer :: f_reverse_native_ptr
  logical(c_bool), pointer :: f_reverse_ptr
  ! ** Inout parameters **
  type(c_ptr), value :: plot_input  ! 0D_NOT_type
  type(tao_plot_page_input), pointer :: f_plot_input
  type(c_ptr), value :: plot_page  ! 0D_NOT_type
  type(tao_plot_page_struct), pointer :: f_plot_page
  ! ** End of parameters **
  ! inout: f_plot_input 0D_NOT_type
  if (.not. c_associated(plot_input)) return
  call c_f_pointer(plot_input, f_plot_input)
  ! inout: f_plot_page 0D_NOT_type
  if (.not. c_associated(plot_page)) return
  call c_f_pointer(plot_page, f_plot_page)
  ! in: f_use_cmd_line_geom 0D_NOT_logical
  f_use_cmd_line_geom = use_cmd_line_geom
  ! in: f_reverse 0D_NOT_logical
  if (c_associated(reverse)) then
    call c_f_pointer(reverse, f_reverse_ptr)
    f_reverse_native = f_reverse_ptr
    f_reverse_native_ptr => f_reverse_native
  else
    f_reverse_native_ptr => null()
  endif
  call tao_set_plotting(f_plot_input, f_plot_page, f_use_cmd_line_geom, f_reverse_native_ptr)

end subroutine
subroutine fortran_tao_set_ptc_com_cmd (who, value_str) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: who
  character(len=4096), target :: f_who
  character(kind=c_char), pointer :: f_who_ptr(:)
  type(c_ptr), intent(in), value :: value_str
  character(len=4096), target :: f_value_str
  character(kind=c_char), pointer :: f_value_str_ptr(:)
  ! ** End of parameters **
  ! in: f_who 0D_NOT_character
  if (.not. c_associated(who)) return
  call c_f_pointer(who, f_who_ptr, [huge(0)])
  call to_f_str(f_who_ptr, f_who)
  ! in: f_value_str 0D_NOT_character
  if (.not. c_associated(value_str)) return
  call c_f_pointer(value_str, f_value_str_ptr, [huge(0)])
  call to_f_str(f_value_str_ptr, f_value_str)
  call tao_set_ptc_com_cmd(f_who, f_value_str)

end subroutine
subroutine fortran_tao_set_qp_axis_struct (qp_axis_name, component, qp_axis, value, error, &
    ix_uni) bind(c)

  use array_desc_mod
  use quick_plot_struct, only: qp_axis_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: qp_axis_name
  character(len=4096), target :: f_qp_axis_name
  character(kind=c_char), pointer :: f_qp_axis_name_ptr(:)
  type(c_ptr), intent(in), value :: component
  character(len=4096), target :: f_component
  character(kind=c_char), pointer :: f_component_ptr(:)
  type(c_ptr), intent(in), value :: value
  character(len=4096), target :: f_value
  character(kind=c_char), pointer :: f_value_ptr(:)
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: error  ! 0D_NOT_logical
  logical :: f_error
  logical(c_bool), pointer :: f_error_ptr
  type(c_ptr), intent(in), value :: ix_uni  ! 0D_NOT_integer
  integer :: f_ix_uni
  integer(c_int), pointer :: f_ix_uni_ptr
  ! ** Inout parameters **
  type(c_ptr), value :: qp_axis  ! 0D_NOT_type
  type(qp_axis_struct), pointer :: f_qp_axis
  ! ** End of parameters **
  ! in: f_qp_axis_name 0D_NOT_character
  if (.not. c_associated(qp_axis_name)) return
  call c_f_pointer(qp_axis_name, f_qp_axis_name_ptr, [huge(0)])
  call to_f_str(f_qp_axis_name_ptr, f_qp_axis_name)
  ! in: f_component 0D_NOT_character
  if (.not. c_associated(component)) return
  call c_f_pointer(component, f_component_ptr, [huge(0)])
  call to_f_str(f_component_ptr, f_component)
  ! inout: f_qp_axis 0D_NOT_type
  if (.not. c_associated(qp_axis)) return
  call c_f_pointer(qp_axis, f_qp_axis)
  ! in: f_value 0D_NOT_character
  if (.not. c_associated(value)) return
  call c_f_pointer(value, f_value_ptr, [huge(0)])
  call to_f_str(f_value_ptr, f_value)
  ! out: f_ix_uni 0D_NOT_integer
  if (c_associated(ix_uni)) then
    call c_f_pointer(ix_uni, f_ix_uni_ptr)
  else
    f_ix_uni_ptr => null()
  endif
  call tao_set_qp_axis_struct(f_qp_axis_name, f_component, f_qp_axis, f_value, f_error, &
      f_ix_uni)

  ! out: f_error 0D_NOT_logical
  call c_f_pointer(error, f_error_ptr)
  f_error_ptr = f_error
  ! out: f_ix_uni 0D_NOT_integer
  call c_f_pointer(ix_uni, f_ix_uni_ptr)
  f_ix_uni_ptr = f_ix_uni
end subroutine
subroutine fortran_tao_set_qp_point_struct (qp_point_name, component, qp_point, value, error, &
    ix_uni) bind(c)

  use array_desc_mod
  use quick_plot_struct, only: qp_point_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: qp_point_name
  character(len=4096), target :: f_qp_point_name
  character(kind=c_char), pointer :: f_qp_point_name_ptr(:)
  type(c_ptr), intent(in), value :: component
  character(len=4096), target :: f_component
  character(kind=c_char), pointer :: f_component_ptr(:)
  type(c_ptr), intent(in), value :: value
  character(len=4096), target :: f_value
  character(kind=c_char), pointer :: f_value_ptr(:)
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: error  ! 0D_NOT_logical
  logical :: f_error
  logical(c_bool), pointer :: f_error_ptr
  type(c_ptr), intent(in), value :: ix_uni  ! 0D_NOT_integer
  integer :: f_ix_uni
  integer(c_int), pointer :: f_ix_uni_ptr
  ! ** Inout parameters **
  type(c_ptr), value :: qp_point  ! 0D_NOT_type
  type(qp_point_struct), pointer :: f_qp_point
  ! ** End of parameters **
  ! in: f_qp_point_name 0D_NOT_character
  if (.not. c_associated(qp_point_name)) return
  call c_f_pointer(qp_point_name, f_qp_point_name_ptr, [huge(0)])
  call to_f_str(f_qp_point_name_ptr, f_qp_point_name)
  ! in: f_component 0D_NOT_character
  if (.not. c_associated(component)) return
  call c_f_pointer(component, f_component_ptr, [huge(0)])
  call to_f_str(f_component_ptr, f_component)
  ! inout: f_qp_point 0D_NOT_type
  if (.not. c_associated(qp_point)) return
  call c_f_pointer(qp_point, f_qp_point)
  ! in: f_value 0D_NOT_character
  if (.not. c_associated(value)) return
  call c_f_pointer(value, f_value_ptr, [huge(0)])
  call to_f_str(f_value_ptr, f_value)
  ! out: f_ix_uni 0D_NOT_integer
  if (c_associated(ix_uni)) then
    call c_f_pointer(ix_uni, f_ix_uni_ptr)
  else
    f_ix_uni_ptr => null()
  endif
  call tao_set_qp_point_struct(f_qp_point_name, f_component, f_qp_point, f_value, f_error, &
      f_ix_uni)

  ! out: f_error 0D_NOT_logical
  call c_f_pointer(error, f_error_ptr)
  f_error_ptr = f_error
  ! out: f_ix_uni 0D_NOT_integer
  call c_f_pointer(ix_uni, f_ix_uni_ptr)
  f_ix_uni_ptr = f_ix_uni
end subroutine
subroutine fortran_tao_set_qp_rect_struct (qp_rect_name, component, qp_rect, value, error, &
    ix_uni) bind(c)

  use array_desc_mod
  use quick_plot_struct, only: qp_rect_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: qp_rect_name
  character(len=4096), target :: f_qp_rect_name
  character(kind=c_char), pointer :: f_qp_rect_name_ptr(:)
  type(c_ptr), intent(in), value :: component
  character(len=4096), target :: f_component
  character(kind=c_char), pointer :: f_component_ptr(:)
  type(c_ptr), intent(in), value :: value
  character(len=4096), target :: f_value
  character(kind=c_char), pointer :: f_value_ptr(:)
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: error  ! 0D_NOT_logical
  logical :: f_error
  logical(c_bool), pointer :: f_error_ptr
  type(c_ptr), intent(in), value :: ix_uni  ! 0D_NOT_integer
  integer :: f_ix_uni
  integer(c_int), pointer :: f_ix_uni_ptr
  ! ** Inout parameters **
  type(c_ptr), value :: qp_rect  ! 0D_NOT_type
  type(qp_rect_struct), pointer :: f_qp_rect
  ! ** End of parameters **
  ! in: f_qp_rect_name 0D_NOT_character
  if (.not. c_associated(qp_rect_name)) return
  call c_f_pointer(qp_rect_name, f_qp_rect_name_ptr, [huge(0)])
  call to_f_str(f_qp_rect_name_ptr, f_qp_rect_name)
  ! in: f_component 0D_NOT_character
  if (.not. c_associated(component)) return
  call c_f_pointer(component, f_component_ptr, [huge(0)])
  call to_f_str(f_component_ptr, f_component)
  ! inout: f_qp_rect 0D_NOT_type
  if (.not. c_associated(qp_rect)) return
  call c_f_pointer(qp_rect, f_qp_rect)
  ! in: f_value 0D_NOT_character
  if (.not. c_associated(value)) return
  call c_f_pointer(value, f_value_ptr, [huge(0)])
  call to_f_str(f_value_ptr, f_value)
  ! out: f_ix_uni 0D_NOT_integer
  if (c_associated(ix_uni)) then
    call c_f_pointer(ix_uni, f_ix_uni_ptr)
  else
    f_ix_uni_ptr => null()
  endif
  call tao_set_qp_rect_struct(f_qp_rect_name, f_component, f_qp_rect, f_value, f_error, &
      f_ix_uni)

  ! out: f_error 0D_NOT_logical
  call c_f_pointer(error, f_error_ptr)
  f_error_ptr = f_error
  ! out: f_ix_uni 0D_NOT_integer
  call c_f_pointer(ix_uni, f_ix_uni_ptr)
  f_ix_uni_ptr = f_ix_uni
end subroutine
subroutine fortran_tao_set_ran_state_cmd (state_string) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: state_string
  character(len=4096), target :: f_state_string
  character(kind=c_char), pointer :: f_state_string_ptr(:)
  ! ** End of parameters **
  ! in: f_state_string 0D_NOT_character
  if (.not. c_associated(state_string)) return
  call c_f_pointer(state_string, f_state_string_ptr, [huge(0)])
  call to_f_str(f_state_string_ptr, f_state_string)
  call tao_set_ran_state_cmd(f_state_string)

end subroutine
subroutine fortran_tao_set_real_value (var, var_str, value_str, error, min_val, max_val, &
    dflt_uni) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: var_str
  character(len=4096), target :: f_var_str
  character(kind=c_char), pointer :: f_var_str_ptr(:)
  type(c_ptr), intent(in), value :: value_str
  character(len=4096), target :: f_value_str
  character(kind=c_char), pointer :: f_value_str_ptr(:)
  type(c_ptr), intent(in), value :: min_val  ! 0D_NOT_real
  real(c_double) :: f_min_val
  real(c_double), pointer :: f_min_val_ptr
  type(c_ptr), intent(in), value :: max_val  ! 0D_NOT_real
  real(c_double) :: f_max_val
  real(c_double), pointer :: f_max_val_ptr
  type(c_ptr), intent(in), value :: dflt_uni  ! 0D_NOT_integer
  integer(c_int) :: f_dflt_uni
  integer(c_int), pointer :: f_dflt_uni_ptr
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: var  ! 0D_NOT_real
  real(rp) :: f_var
  real(c_double), pointer :: f_var_ptr
  type(c_ptr), intent(in), value :: error  ! 0D_NOT_logical
  logical :: f_error
  logical(c_bool), pointer :: f_error_ptr
  ! ** End of parameters **
  ! in: f_var_str 0D_NOT_character
  if (.not. c_associated(var_str)) return
  call c_f_pointer(var_str, f_var_str_ptr, [huge(0)])
  call to_f_str(f_var_str_ptr, f_var_str)
  ! in: f_value_str 0D_NOT_character
  if (.not. c_associated(value_str)) return
  call c_f_pointer(value_str, f_value_str_ptr, [huge(0)])
  call to_f_str(f_value_str_ptr, f_value_str)
  ! in: f_min_val 0D_NOT_real
  if (c_associated(min_val)) then
    call c_f_pointer(min_val, f_min_val_ptr)
  else
    f_min_val_ptr => null()
  endif
  ! in: f_max_val 0D_NOT_real
  if (c_associated(max_val)) then
    call c_f_pointer(max_val, f_max_val_ptr)
  else
    f_max_val_ptr => null()
  endif
  ! in: f_dflt_uni 0D_NOT_integer
  if (c_associated(dflt_uni)) then
    call c_f_pointer(dflt_uni, f_dflt_uni_ptr)
  else
    f_dflt_uni_ptr => null()
  endif
  call tao_set_real_value(f_var, f_var_str, f_value_str, f_error, f_min_val_ptr, f_max_val_ptr, &
      f_dflt_uni_ptr)

  ! out: f_var 0D_NOT_real
  call c_f_pointer(var, f_var_ptr)
  f_var_ptr = f_var
  ! out: f_error 0D_NOT_logical
  call c_f_pointer(error, f_error_ptr)
  f_error_ptr = f_error
end subroutine
subroutine fortran_tao_set_region_cmd (region_name, component, value_str) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: region_name
  character(len=4096), target :: f_region_name
  character(kind=c_char), pointer :: f_region_name_ptr(:)
  type(c_ptr), intent(in), value :: component
  character(len=4096), target :: f_component
  character(kind=c_char), pointer :: f_component_ptr(:)
  type(c_ptr), intent(in), value :: value_str
  character(len=4096), target :: f_value_str
  character(kind=c_char), pointer :: f_value_str_ptr(:)
  ! ** End of parameters **
  ! in: f_region_name 0D_NOT_character
  if (.not. c_associated(region_name)) return
  call c_f_pointer(region_name, f_region_name_ptr, [huge(0)])
  call to_f_str(f_region_name_ptr, f_region_name)
  ! in: f_component 0D_NOT_character
  if (.not. c_associated(component)) return
  call c_f_pointer(component, f_component_ptr, [huge(0)])
  call to_f_str(f_component_ptr, f_component)
  ! in: f_value_str 0D_NOT_character
  if (.not. c_associated(value_str)) return
  call c_f_pointer(value_str, f_value_str_ptr, [huge(0)])
  call to_f_str(f_value_str_ptr, f_value_str)
  call tao_set_region_cmd(f_region_name, f_component, f_value_str)

end subroutine
subroutine fortran_tao_set_space_charge_com_cmd (who, value_str) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: who
  character(len=4096), target :: f_who
  character(kind=c_char), pointer :: f_who_ptr(:)
  type(c_ptr), intent(in), value :: value_str
  character(len=4096), target :: f_value_str
  character(kind=c_char), pointer :: f_value_str_ptr(:)
  ! ** End of parameters **
  ! in: f_who 0D_NOT_character
  if (.not. c_associated(who)) return
  call c_f_pointer(who, f_who_ptr, [huge(0)])
  call to_f_str(f_who_ptr, f_who)
  ! in: f_value_str 0D_NOT_character
  if (.not. c_associated(value_str)) return
  call c_f_pointer(value_str, f_value_str_ptr, [huge(0)])
  call to_f_str(f_value_str_ptr, f_value_str)
  call tao_set_space_charge_com_cmd(f_who, f_value_str)

end subroutine
subroutine fortran_tao_set_symbolic_number_cmd (sym_str, num_str, val) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: sym_str
  character(len=4096), target :: f_sym_str
  character(kind=c_char), pointer :: f_sym_str_ptr(:)
  type(c_ptr), intent(in), value :: num_str
  character(len=4096), target :: f_num_str
  character(kind=c_char), pointer :: f_num_str_ptr(:)
  character(len=4096), pointer :: f_num_str_call_ptr
  type(c_ptr), intent(in), value :: val  ! 0D_NOT_real
  real(c_double) :: f_val
  real(c_double), pointer :: f_val_ptr
  ! ** End of parameters **
  ! in: f_sym_str 0D_NOT_character
  if (.not. c_associated(sym_str)) return
  call c_f_pointer(sym_str, f_sym_str_ptr, [huge(0)])
  call to_f_str(f_sym_str_ptr, f_sym_str)
  ! in: f_num_str 0D_NOT_character
  if (c_associated(num_str)) then
    call c_f_pointer(num_str, f_num_str_ptr, [huge(0)])
    call to_f_str(f_num_str_ptr, f_num_str)
    f_num_str_call_ptr => f_num_str
  else
    f_num_str_call_ptr => null()
  endif
  ! in: f_val 0D_NOT_real
  if (c_associated(val)) then
    call c_f_pointer(val, f_val_ptr)
  else
    f_val_ptr => null()
  endif
  call tao_set_symbolic_number_cmd(f_sym_str, f_num_str_call_ptr, f_val_ptr)

end subroutine
subroutine fortran_tao_set_tune_cmd (branch_str, mask_str, print_list, qa_str, qb_str, &
    delta_input) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: branch_str
  character(len=4096), target :: f_branch_str
  character(kind=c_char), pointer :: f_branch_str_ptr(:)
  type(c_ptr), intent(in), value :: mask_str
  character(len=4096), target :: f_mask_str
  character(kind=c_char), pointer :: f_mask_str_ptr(:)
  logical(c_bool) :: print_list  ! 0D_NOT_logical
  logical :: f_print_list
  type(c_ptr), intent(in), value :: qa_str
  character(len=4096), target :: f_qa_str
  character(kind=c_char), pointer :: f_qa_str_ptr(:)
  type(c_ptr), intent(in), value :: qb_str
  character(len=4096), target :: f_qb_str
  character(kind=c_char), pointer :: f_qb_str_ptr(:)
  logical(c_bool) :: delta_input  ! 0D_NOT_logical
  logical :: f_delta_input
  ! ** End of parameters **
  ! in: f_branch_str 0D_NOT_character
  if (.not. c_associated(branch_str)) return
  call c_f_pointer(branch_str, f_branch_str_ptr, [huge(0)])
  call to_f_str(f_branch_str_ptr, f_branch_str)
  ! in: f_mask_str 0D_NOT_character
  if (.not. c_associated(mask_str)) return
  call c_f_pointer(mask_str, f_mask_str_ptr, [huge(0)])
  call to_f_str(f_mask_str_ptr, f_mask_str)
  ! in: f_print_list 0D_NOT_logical
  f_print_list = print_list
  ! in: f_qa_str 0D_NOT_character
  if (.not. c_associated(qa_str)) return
  call c_f_pointer(qa_str, f_qa_str_ptr, [huge(0)])
  call to_f_str(f_qa_str_ptr, f_qa_str)
  ! in: f_qb_str 0D_NOT_character
  if (.not. c_associated(qb_str)) return
  call c_f_pointer(qb_str, f_qb_str_ptr, [huge(0)])
  call to_f_str(f_qb_str_ptr, f_qb_str)
  ! in: f_delta_input 0D_NOT_logical
  f_delta_input = delta_input
  call tao_set_tune_cmd(f_branch_str, f_mask_str, f_print_list, f_qa_str, f_qb_str, &
      f_delta_input)

end subroutine
subroutine fortran_tao_set_universe_cmd (uni, who, what) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: uni
  character(len=4096), target :: f_uni
  character(kind=c_char), pointer :: f_uni_ptr(:)
  type(c_ptr), intent(in), value :: who
  character(len=4096), target :: f_who
  character(kind=c_char), pointer :: f_who_ptr(:)
  type(c_ptr), intent(in), value :: what
  character(len=4096), target :: f_what
  character(kind=c_char), pointer :: f_what_ptr(:)
  ! ** End of parameters **
  ! in: f_uni 0D_NOT_character
  if (.not. c_associated(uni)) return
  call c_f_pointer(uni, f_uni_ptr, [huge(0)])
  call to_f_str(f_uni_ptr, f_uni)
  ! in: f_who 0D_NOT_character
  if (.not. c_associated(who)) return
  call c_f_pointer(who, f_who_ptr, [huge(0)])
  call to_f_str(f_who_ptr, f_who)
  ! in: f_what 0D_NOT_character
  if (.not. c_associated(what)) return
  call c_f_pointer(what, f_what_ptr, [huge(0)])
  call to_f_str(f_what_ptr, f_what)
  call tao_set_universe_cmd(f_uni, f_who, f_what)

end subroutine
subroutine fortran_tao_set_var_cmd (var_str, value_str) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: var_str
  character(len=4096), target :: f_var_str
  character(kind=c_char), pointer :: f_var_str_ptr(:)
  type(c_ptr), intent(in), value :: value_str
  character(len=4096), target :: f_value_str
  character(kind=c_char), pointer :: f_value_str_ptr(:)
  ! ** End of parameters **
  ! in: f_var_str 0D_NOT_character
  if (.not. c_associated(var_str)) return
  call c_f_pointer(var_str, f_var_str_ptr, [huge(0)])
  call to_f_str(f_var_str_ptr, f_var_str)
  ! in: f_value_str 0D_NOT_character
  if (.not. c_associated(value_str)) return
  call c_f_pointer(value_str, f_value_str_ptr, [huge(0)])
  call to_f_str(f_value_str_ptr, f_value_str)
  call tao_set_var_cmd(f_var_str, f_value_str)

end subroutine
subroutine fortran_tao_set_var_model_value (var, value, print_limit_warning) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_var_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), value :: var  ! 0D_NOT_type
  type(tao_var_struct), pointer :: f_var
  real(c_double) :: value  ! 0D_NOT_real
  real(rp) :: f_value
  type(c_ptr), intent(in), value :: print_limit_warning  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_print_limit_warning
  logical, target :: f_print_limit_warning_native
  logical, pointer :: f_print_limit_warning_native_ptr
  logical(c_bool), pointer :: f_print_limit_warning_ptr
  ! ** End of parameters **
  ! in: f_var 0D_NOT_type
  if (.not. c_associated(var)) return
  call c_f_pointer(var, f_var)
  ! in: f_value 0D_NOT_real
  f_value = value
  ! in: f_print_limit_warning 0D_NOT_logical
  if (c_associated(print_limit_warning)) then
    call c_f_pointer(print_limit_warning, f_print_limit_warning_ptr)
    f_print_limit_warning_native = f_print_limit_warning_ptr
    f_print_limit_warning_native_ptr => f_print_limit_warning_native
  else
    f_print_limit_warning_native_ptr => null()
  endif
  call tao_set_var_model_value(f_var, f_value, f_print_limit_warning_native_ptr)

end subroutine
subroutine fortran_tao_set_var_useit_opt () bind(c)

  use array_desc_mod
  implicit none
  ! ** End of parameters **
  call tao_set_var_useit_opt()

end subroutine
subroutine fortran_tao_set_wave_cmd (who, value_str, err) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: who
  character(len=4096), target :: f_who
  character(kind=c_char), pointer :: f_who_ptr(:)
  type(c_ptr), intent(in), value :: value_str
  character(len=4096), target :: f_value_str
  character(kind=c_char), pointer :: f_value_str_ptr(:)
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: err  ! 0D_NOT_logical
  logical :: f_err
  logical(c_bool), pointer :: f_err_ptr
  ! ** End of parameters **
  ! in: f_who 0D_NOT_character
  if (.not. c_associated(who)) return
  call c_f_pointer(who, f_who_ptr, [huge(0)])
  call to_f_str(f_who_ptr, f_who)
  ! in: f_value_str 0D_NOT_character
  if (.not. c_associated(value_str)) return
  call c_f_pointer(value_str, f_value_str_ptr, [huge(0)])
  call to_f_str(f_value_str_ptr, f_value_str)
  call tao_set_wave_cmd(f_who, f_value_str, f_err)

  ! out: f_err 0D_NOT_logical
  call c_f_pointer(err, f_err_ptr)
  f_err_ptr = f_err
end subroutine
subroutine fortran_tao_set_z_tune_cmd (branch_str, q_str, delta_input) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: branch_str
  character(len=4096), target :: f_branch_str
  character(kind=c_char), pointer :: f_branch_str_ptr(:)
  type(c_ptr), intent(in), value :: q_str
  character(len=4096), target :: f_q_str
  character(kind=c_char), pointer :: f_q_str_ptr(:)
  logical(c_bool) :: delta_input  ! 0D_NOT_logical
  logical :: f_delta_input
  ! ** End of parameters **
  ! in: f_branch_str 0D_NOT_character
  if (.not. c_associated(branch_str)) return
  call c_f_pointer(branch_str, f_branch_str_ptr, [huge(0)])
  call to_f_str(f_branch_str_ptr, f_branch_str)
  ! in: f_q_str 0D_NOT_character
  if (.not. c_associated(q_str)) return
  call c_f_pointer(q_str, f_q_str_ptr, [huge(0)])
  call to_f_str(f_q_str_ptr, f_q_str)
  ! in: f_delta_input 0D_NOT_logical
  f_delta_input = delta_input
  call tao_set_z_tune_cmd(f_branch_str, f_q_str, f_delta_input)

end subroutine
subroutine fortran_tao_setup_key_table () bind(c)

  use array_desc_mod
  implicit none
  ! ** End of parameters **
  call tao_setup_key_table()

end subroutine
subroutine fortran_tao_shape_init (shape, err, print_err) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_ele_shape_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: print_err  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_print_err
  logical, target :: f_print_err_native
  logical, pointer :: f_print_err_native_ptr
  logical(c_bool), pointer :: f_print_err_ptr
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: err  ! 0D_NOT_logical
  logical :: f_err
  logical(c_bool), pointer :: f_err_ptr
  ! ** Inout parameters **
  type(c_ptr), value :: shape  ! 0D_NOT_type
  type(tao_ele_shape_struct), pointer :: f_shape
  ! ** End of parameters **
  ! inout: f_shape 0D_NOT_type
  if (.not. c_associated(shape)) return
  call c_f_pointer(shape, f_shape)
  ! in: f_print_err 0D_NOT_logical
  if (c_associated(print_err)) then
    call c_f_pointer(print_err, f_print_err_ptr)
    f_print_err_native = f_print_err_ptr
    f_print_err_native_ptr => f_print_err_native
  else
    f_print_err_native_ptr => null()
  endif
  call tao_shape_init(f_shape, f_err, f_print_err_native_ptr)

  ! out: f_err 0D_NOT_logical
  call c_f_pointer(err, f_err_ptr)
  f_err_ptr = f_err
end subroutine
subroutine fortran_tao_show_cmd (what) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: what
  character(len=4096), target :: f_what
  character(kind=c_char), pointer :: f_what_ptr(:)
  ! ** End of parameters **
  ! in: f_what 0D_NOT_character
  if (.not. c_associated(what)) return
  call c_f_pointer(what, f_what_ptr, [huge(0)])
  call to_f_str(f_what_ptr, f_what)
  call tao_show_cmd(f_what)

end subroutine
subroutine fortran_tao_show_constraints (iunit, form) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  integer(c_int) :: iunit  ! 0D_NOT_integer
  integer :: f_iunit
  type(c_ptr), intent(in), value :: form
  character(len=4096), target :: f_form
  character(kind=c_char), pointer :: f_form_ptr(:)
  ! ** End of parameters **
  ! in: f_iunit 0D_NOT_integer
  f_iunit = iunit
  ! in: f_form 0D_NOT_character
  if (.not. c_associated(form)) return
  call c_f_pointer(form, f_form_ptr, [huge(0)])
  call to_f_str(f_form_ptr, f_form)
  call tao_show_constraints(f_iunit, f_form)

end subroutine
subroutine fortran_tao_show_this (what, result_id, lines, nl) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: what
  character(len=4096), target :: f_what
  character(kind=c_char), pointer :: f_what_ptr(:)
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: result_id
  character(len=4096), target :: f_result_id
  character(kind=c_char), pointer :: f_result_id_ptr(:)
  type(c_ptr), intent(in), value :: lines
  type(character_container_alloc), pointer :: f_lines
  character(200), allocatable :: f_lines_local(:)
  type(c_ptr), intent(in), value :: nl  ! 0D_NOT_integer
  integer :: f_nl
  integer(c_int), pointer :: f_nl_ptr
  ! ** End of parameters **
  ! in: f_what 0D_NOT_character
  if (.not. c_associated(what)) return
  call c_f_pointer(what, f_what_ptr, [huge(0)])
  call to_f_str(f_what_ptr, f_what)
  !! container character array (1D_ALLOC_character)
  nullify(f_lines)
  if (c_associated(lines))   call c_f_pointer(lines, f_lines)
  call tao_show_this(f_what, f_result_id, f_lines_local, f_nl)

  ! out: f_result_id 0D_NOT_character
  call c_f_pointer(result_id, f_result_id_ptr, [len_trim(f_result_id) + 1])
  call to_c_str(f_result_id, f_result_id_ptr)
  !! copy allocatable character result into container
  if (associated(f_lines)) then
    if (allocated(f_lines_local)) then
      if (allocated(f_lines%data)) deallocate(f_lines%data)
      allocate(f_lines%data, source=f_lines_local)
    endif
  endif
  ! out: f_nl 0D_NOT_integer
  call c_f_pointer(nl, f_nl_ptr)
  f_nl_ptr = f_nl
end subroutine
subroutine fortran_tao_show_this_capture (what, result_id, lines, nl) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: what
  character(len=4096), target :: f_what
  character(kind=c_char), pointer :: f_what_ptr(:)
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: result_id
  character(len=4096), target :: f_result_id
  character(kind=c_char), pointer :: f_result_id_ptr(:)
  type(c_ptr), intent(in), value :: lines
  type(character_container_alloc), pointer :: f_lines
  character(200), allocatable :: f_lines_local(:)
  type(c_ptr), intent(in), value :: nl  ! 0D_NOT_integer
  integer :: f_nl
  integer(c_int), pointer :: f_nl_ptr
  ! ** End of parameters **
  ! in: f_what 0D_NOT_character
  if (.not. c_associated(what)) return
  call c_f_pointer(what, f_what_ptr, [huge(0)])
  call to_f_str(f_what_ptr, f_what)
  !! container character array (1D_ALLOC_character)
  nullify(f_lines)
  if (c_associated(lines))   call c_f_pointer(lines, f_lines)
  call tao_show_this_capture(f_what, f_result_id, f_lines_local, f_nl)

  ! out: f_result_id 0D_NOT_character
  call c_f_pointer(result_id, f_result_id_ptr, [len_trim(f_result_id) + 1])
  call to_c_str(f_result_id, f_result_id_ptr)
  !! copy allocatable character result into container
  if (associated(f_lines)) then
    if (allocated(f_lines_local)) then
      if (allocated(f_lines%data)) deallocate(f_lines%data)
      allocate(f_lines%data, source=f_lines_local)
    endif
  endif
  ! out: f_nl 0D_NOT_integer
  call c_f_pointer(nl, f_nl_ptr)
  f_nl_ptr = f_nl
end subroutine
subroutine fortran_tao_single_mode (char_) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: char_
  character(len=4096), target :: f_char
  character(kind=c_char), pointer :: f_char_ptr(:)
  ! ** End of parameters **
  ! in: f_char 0D_NOT_character
  if (.not. c_associated(char_)) return
  call c_f_pointer(char_, f_char_ptr, [huge(0)])
  call to_f_str(f_char_ptr, f_char)
  call tao_single_mode(f_char)

end subroutine
subroutine fortran_tao_single_track (tao_lat, calc_ok, ix_branch, print_err) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_lattice_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), value :: tao_lat  ! 0D_NOT_type
  type(tao_lattice_struct), pointer :: f_tao_lat
  integer(c_int) :: ix_branch  ! 0D_NOT_integer
  integer :: f_ix_branch
  type(c_ptr), intent(in), value :: print_err  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_print_err
  logical, target :: f_print_err_native
  logical, pointer :: f_print_err_native_ptr
  logical(c_bool), pointer :: f_print_err_ptr
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: calc_ok  ! 0D_NOT_logical
  logical :: f_calc_ok
  logical(c_bool), pointer :: f_calc_ok_ptr
  ! ** End of parameters **
  ! in: f_tao_lat 0D_NOT_type
  if (.not. c_associated(tao_lat)) return
  call c_f_pointer(tao_lat, f_tao_lat)
  ! in: f_ix_branch 0D_NOT_integer
  f_ix_branch = ix_branch
  ! in: f_print_err 0D_NOT_logical
  if (c_associated(print_err)) then
    call c_f_pointer(print_err, f_print_err_ptr)
    f_print_err_native = f_print_err_ptr
    f_print_err_native_ptr => f_print_err_native
  else
    f_print_err_native_ptr => null()
  endif
  call tao_single_track(f_tao_lat, f_calc_ok, f_ix_branch, f_print_err_native_ptr)

  ! out: f_calc_ok 0D_NOT_logical
  call c_f_pointer(calc_ok, f_calc_ok_ptr)
  f_calc_ok_ptr = f_calc_ok
end subroutine
subroutine fortran_tao_spin_matrices_calc_needed (data_type, data_source, do_calc) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: data_type
  character(len=4096), target :: f_data_type
  character(kind=c_char), pointer :: f_data_type_ptr(:)
  type(c_ptr), intent(in), value :: data_source
  character(len=4096), target :: f_data_source
  character(kind=c_char), pointer :: f_data_source_ptr(:)
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: do_calc  ! 0D_NOT_logical
  logical :: f_do_calc
  logical(c_bool), pointer :: f_do_calc_ptr
  ! ** End of parameters **
  ! in: f_data_type 0D_NOT_character
  if (.not. c_associated(data_type)) return
  call c_f_pointer(data_type, f_data_type_ptr, [huge(0)])
  call to_f_str(f_data_type_ptr, f_data_type)
  ! in: f_data_source 0D_NOT_character
  if (.not. c_associated(data_source)) return
  call c_f_pointer(data_source, f_data_source_ptr, [huge(0)])
  call to_f_str(f_data_source_ptr, f_data_source)
  f_do_calc = tao_spin_matrices_calc_needed(f_data_type, f_data_source)

  ! out: f_do_calc 0D_NOT_logical
  call c_f_pointer(do_calc, f_do_calc_ptr)
  f_do_calc_ptr = f_do_calc
end subroutine
subroutine fortran_tao_spin_tracking_turn_on () bind(c)

  use array_desc_mod
  implicit none
  ! ** End of parameters **
  call tao_spin_tracking_turn_on()

end subroutine
subroutine fortran_tao_split_component (comp_str, comp, err) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_data_var_component_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: comp_str
  character(len=4096), target :: f_comp_str
  character(kind=c_char), pointer :: f_comp_str_ptr(:)
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: comp
  type(tao_data_var_component_struct_container_alloc), pointer :: f_comp
  type(c_ptr), intent(in), value :: err  ! 0D_NOT_logical
  logical :: f_err
  logical(c_bool), pointer :: f_err_ptr
  ! ** End of parameters **
  ! in: f_comp_str 0D_NOT_character
  if (.not. c_associated(comp_str)) return
  call c_f_pointer(comp_str, f_comp_str_ptr, [huge(0)])
  call to_f_str(f_comp_str_ptr, f_comp_str)
  !! container type array (1D_ALLOC_type)
  nullify(f_comp)
  if (c_associated(comp))   call c_f_pointer(comp, f_comp)
  call tao_split_component(f_comp_str, f_comp%data, f_err)

  ! out: f_err 0D_NOT_logical
  call c_f_pointer(err, f_err_ptr)
  f_err_ptr = f_err
end subroutine
subroutine fortran_tao_srdt_calc_needed (data_type, data_source, do_srdt) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: data_type
  character(len=4096), target :: f_data_type
  character(kind=c_char), pointer :: f_data_type_ptr(:)
  type(c_ptr), intent(in), value :: data_source
  character(len=4096), target :: f_data_source
  character(kind=c_char), pointer :: f_data_source_ptr(:)
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: do_srdt  ! 0D_NOT_integer
  integer :: f_do_srdt
  integer(c_int), pointer :: f_do_srdt_ptr
  ! ** End of parameters **
  ! in: f_data_type 0D_NOT_character
  if (.not. c_associated(data_type)) return
  call c_f_pointer(data_type, f_data_type_ptr, [huge(0)])
  call to_f_str(f_data_type_ptr, f_data_type)
  ! in: f_data_source 0D_NOT_character
  if (.not. c_associated(data_source)) return
  call c_f_pointer(data_source, f_data_source_ptr, [huge(0)])
  call to_f_str(f_data_source_ptr, f_data_source)
  f_do_srdt = tao_srdt_calc_needed(f_data_type, f_data_source)

  ! out: f_do_srdt 0D_NOT_integer
  call c_f_pointer(do_srdt, f_do_srdt_ptr)
  f_do_srdt_ptr = f_do_srdt
end subroutine
subroutine fortran_tao_subin_uni_number (name_in, ix_uni, name_out, ok) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: name_in
  character(len=4096), target :: f_name_in
  character(kind=c_char), pointer :: f_name_in_ptr(:)
  integer(c_int) :: ix_uni  ! 0D_NOT_integer
  integer :: f_ix_uni
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: name_out
  character(len=4096), target :: f_name_out
  character(kind=c_char), pointer :: f_name_out_ptr(:)
  type(c_ptr), intent(in), value :: ok  ! 0D_NOT_logical
  logical :: f_ok
  logical(c_bool), pointer :: f_ok_ptr
  ! ** End of parameters **
  ! in: f_name_in 0D_NOT_character
  if (.not. c_associated(name_in)) return
  call c_f_pointer(name_in, f_name_in_ptr, [huge(0)])
  call to_f_str(f_name_in_ptr, f_name_in)
  ! in: f_ix_uni 0D_NOT_integer
  f_ix_uni = ix_uni
  f_ok = tao_subin_uni_number(f_name_in, f_ix_uni, f_name_out)

  ! out: f_name_out 0D_NOT_character
  call c_f_pointer(name_out, f_name_out_ptr, [len_trim(f_name_out) + 1])
  call to_c_str(f_name_out, f_name_out_ptr)
  ! out: f_ok 0D_NOT_logical
  call c_f_pointer(ok, f_ok_ptr)
  f_ok_ptr = f_ok
end subroutine
subroutine fortran_tao_svd_optimizer (abort) bind(c)

  use array_desc_mod
  implicit none
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: abort  ! 0D_NOT_logical
  logical :: f_abort
  logical(c_bool), pointer :: f_abort_ptr
  ! ** End of parameters **
  call tao_svd_optimizer(f_abort)

  ! out: f_abort 0D_NOT_logical
  call c_f_pointer(abort, f_abort_ptr)
  f_abort_ptr = f_abort
end subroutine
subroutine fortran_tao_switches_for (context, switches) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: context
  character(len=4096), target :: f_context
  character(kind=c_char), pointer :: f_context_ptr(:)
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: switches
  type(character_container_alloc), pointer :: f_switches
  character(28), allocatable :: f_switches_local(:)
  ! ** End of parameters **
  ! in: f_context 0D_NOT_character
  if (.not. c_associated(context)) return
  call c_f_pointer(context, f_context_ptr, [huge(0)])
  call to_f_str(f_context_ptr, f_context)
  !! container character array (1D_ALLOC_character)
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

  use array_desc_mod
  use bmad_struct, only: lat_struct
  implicit none
  ! ** Inout parameters **
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  ! ** End of parameters **
  ! inout: f_lat 0D_NOT_type
  if (.not. c_associated(lat)) return
  call c_f_pointer(lat, f_lat)
  call tao_symbol_import_from_lat(f_lat)

end subroutine
subroutine fortran_tao_taper_cmd (except, uni_names) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: except
  character(len=4096), target :: f_except
  character(kind=c_char), pointer :: f_except_ptr(:)
  type(c_ptr), intent(in), value :: uni_names
  character(len=4096), target :: f_uni_names
  character(kind=c_char), pointer :: f_uni_names_ptr(:)
  ! ** End of parameters **
  ! in: f_except 0D_NOT_character
  if (.not. c_associated(except)) return
  call c_f_pointer(except, f_except_ptr, [huge(0)])
  call to_f_str(f_except_ptr, f_except)
  ! in: f_uni_names 0D_NOT_character
  if (.not. c_associated(uni_names)) return
  call c_f_pointer(uni_names, f_uni_names_ptr, [huge(0)])
  call to_f_str(f_uni_names_ptr, f_uni_names)
  call tao_taper_cmd(f_except, f_uni_names)

end subroutine
subroutine fortran_tao_to_change_number (num_str, n_size, change_number, abs_or_rel, err) &
    bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: num_str
  character(len=4096), target :: f_num_str
  character(kind=c_char), pointer :: f_num_str_ptr(:)
  integer(c_int) :: n_size  ! 0D_NOT_integer
  integer :: f_n_size
  type(c_ptr), intent(in), value :: abs_or_rel
  character(len=4096), target :: f_abs_or_rel
  character(kind=c_char), pointer :: f_abs_or_rel_ptr(:)
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  ! ** Inout parameters **
  type(c_ptr), intent(in), value :: change_number
  type(real_container_alloc), pointer :: f_change_number
  ! ** End of parameters **
  ! in: f_num_str 0D_NOT_character
  if (.not. c_associated(num_str)) return
  call c_f_pointer(num_str, f_num_str_ptr, [huge(0)])
  call to_f_str(f_num_str_ptr, f_num_str)
  ! in: f_n_size 0D_NOT_integer
  f_n_size = n_size
  !! container general array (1D_ALLOC_real)
  nullify(f_change_number)
  if (c_associated(change_number))   call c_f_pointer(change_number, f_change_number)
  ! in: f_abs_or_rel 0D_NOT_character
  if (.not. c_associated(abs_or_rel)) return
  call c_f_pointer(abs_or_rel, f_abs_or_rel_ptr, [huge(0)])
  call to_f_str(f_abs_or_rel_ptr, f_abs_or_rel)
  ! in: f_err 0D_NOT_logical
  f_err = err
  call tao_to_change_number(f_num_str, f_n_size, f_change_number%data, f_abs_or_rel, f_err)

end subroutine
subroutine fortran_tao_to_int (str, i_int, err) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: str
  character(len=4096), target :: f_str
  character(kind=c_char), pointer :: f_str_ptr(:)
  integer(c_int) :: i_int  ! 0D_NOT_integer
  integer :: f_i_int
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  ! ** End of parameters **
  ! in: f_str 0D_NOT_character
  if (.not. c_associated(str)) return
  call c_f_pointer(str, f_str_ptr, [huge(0)])
  call to_f_str(f_str_ptr, f_str)
  ! in: f_i_int 0D_NOT_integer
  f_i_int = i_int
  ! in: f_err 0D_NOT_logical
  f_err = err
  call tao_to_int(f_str, f_i_int, f_err)

end subroutine
subroutine fortran_tao_to_phase_and_coupling_reading (ele, bpm_data, valid_value, why_invalid, &
    datum) bind(c)

  use array_desc_mod
  use bmad_struct, only: bpm_phase_coupling_struct, ele_struct
  use tao_struct, only: tao_data_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), intent(in), value :: why_invalid
  character(len=4096), target :: f_why_invalid
  character(kind=c_char), pointer :: f_why_invalid_ptr(:)
  ! ** Out parameters **
  type(c_ptr), value :: bpm_data  ! 0D_NOT_type
  type(bpm_phase_coupling_struct), pointer :: f_bpm_data
  type(c_ptr), intent(in), value :: valid_value  ! 0D_NOT_logical
  logical :: f_valid_value
  logical(c_bool), pointer :: f_valid_value_ptr
  ! ** Inout parameters **
  type(c_ptr), value :: datum  ! 0D_NOT_type
  type(tao_data_struct), pointer :: f_datum
  ! ** End of parameters **
  ! in: f_ele 0D_NOT_type
  if (.not. c_associated(ele)) return
  call c_f_pointer(ele, f_ele)
  ! out: f_bpm_data 0D_NOT_type
  if (.not. c_associated(bpm_data)) return
  call c_f_pointer(bpm_data, f_bpm_data)
  ! in: f_why_invalid 0D_NOT_character
  if (.not. c_associated(why_invalid)) return
  call c_f_pointer(why_invalid, f_why_invalid_ptr, [huge(0)])
  call to_f_str(f_why_invalid_ptr, f_why_invalid)
  ! inout: f_datum 0D_NOT_type
  if (.not. c_associated(datum)) return
  call c_f_pointer(datum, f_datum)
  call tao_to_phase_and_coupling_reading(f_ele, f_bpm_data, f_valid_value, f_why_invalid, &
      f_datum)

  ! out: f_bpm_data 0D_NOT_type
  ! TODO may require output conversion? 0D_NOT_type
  ! out: f_valid_value 0D_NOT_logical
  call c_f_pointer(valid_value, f_valid_value_ptr)
  f_valid_value_ptr = f_valid_value
end subroutine
subroutine fortran_tao_to_real (expression, value, err_flag) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: expression
  character(len=4096), target :: f_expression
  character(kind=c_char), pointer :: f_expression_ptr(:)
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: value  ! 0D_NOT_real
  real(rp) :: f_value
  real(c_double), pointer :: f_value_ptr
  type(c_ptr), intent(in), value :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  logical(c_bool), pointer :: f_err_flag_ptr
  ! ** End of parameters **
  ! in: f_expression 0D_NOT_character
  if (.not. c_associated(expression)) then
    call c_f_pointer(err_flag, f_err_flag_ptr)
    f_err_flag_ptr = .true.
    return
  endif
  call c_f_pointer(expression, f_expression_ptr, [huge(0)])
  call to_f_str(f_expression_ptr, f_expression)
  call tao_to_real(f_expression, f_value, f_err_flag)

  ! out: f_value 0D_NOT_real
  call c_f_pointer(value, f_value_ptr)
  f_value_ptr = f_value
  ! out: f_err_flag 0D_NOT_logical
  call c_f_pointer(err_flag, f_err_flag_ptr)
  f_err_flag_ptr = f_err_flag
end subroutine
subroutine fortran_tao_to_top10 (top10, value, name, c_index, order) bind(c)

  use array_desc_mod
  use tao_top10_mod, only: tao_top10_struct
  implicit none
  ! ** In parameters **
  real(c_double) :: value  ! 0D_NOT_real
  real(rp) :: f_value
  type(c_ptr), intent(in), value :: name
  character(len=4096), target :: f_name
  character(kind=c_char), pointer :: f_name_ptr(:)
  integer(c_int) :: c_index  ! 0D_NOT_integer
  integer :: f_c_index
  type(c_ptr), intent(in), value :: order
  character(len=4096), target :: f_order
  character(kind=c_char), pointer :: f_order_ptr(:)
  ! ** Inout parameters **
  type(array_descriptor_t), intent(in) :: top10
  type(tao_top10_struct), pointer :: f_top10(:)
  type(tao_top10_struct), pointer :: f_top10_ptr(:)
  ! ** End of parameters **
  !! type array (1D_NOT_type)
  if (c_associated(top10%data_ptr)) then
    call c_f_pointer(top10%data_ptr, f_top10_ptr, [top10%dims(1)])
    f_top10 => f_top10_ptr
  else
    f_top10 => null()
  endif
  ! in: f_value 0D_NOT_real
  f_value = value
  ! in: f_name 0D_NOT_character
  if (.not. c_associated(name)) return
  call c_f_pointer(name, f_name_ptr, [huge(0)])
  call to_f_str(f_name_ptr, f_name)
  ! in: f_c_index 0D_NOT_integer
  f_c_index = c_index
  ! in: f_order 0D_NOT_character
  if (.not. c_associated(order)) return
  call c_f_pointer(order, f_order_ptr, [huge(0)])
  call to_f_str(f_order_ptr, f_order)
  call tao_to_top10(f_top10, f_value, f_name, f_c_index, f_order)

end subroutine
subroutine fortran_tao_too_many_particles_lost (beam, no_beam) bind(c)

  use array_desc_mod
  use bmad_struct, only: beam_struct
  implicit none
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: no_beam  ! 0D_NOT_logical
  logical :: f_no_beam
  logical(c_bool), pointer :: f_no_beam_ptr
  ! ** Inout parameters **
  type(c_ptr), value :: beam  ! 0D_NOT_type
  type(beam_struct), pointer :: f_beam
  ! ** End of parameters **
  ! inout: f_beam 0D_NOT_type
  if (.not. c_associated(beam)) return
  call c_f_pointer(beam, f_beam)
  f_no_beam = tao_too_many_particles_lost(f_beam)

  ! out: f_no_beam 0D_NOT_logical
  call c_f_pointer(no_beam, f_no_beam_ptr)
  f_no_beam_ptr = f_no_beam
end subroutine
subroutine fortran_tao_top10_derivative_print () bind(c)

  use array_desc_mod
  implicit none
  ! ** End of parameters **
  call tao_top10_derivative_print()

end subroutine
subroutine fortran_tao_top10_merit_categories_print (iunit) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  integer(c_int) :: iunit  ! 0D_NOT_integer
  integer :: f_iunit
  ! ** End of parameters **
  ! in: f_iunit 0D_NOT_integer
  f_iunit = iunit
  call tao_top10_merit_categories_print(f_iunit)

end subroutine
subroutine fortran_tao_top_level (command, errcode) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: command
  character(len=4096), target :: f_command
  character(kind=c_char), pointer :: f_command_ptr(:)
  character(len=4096), pointer :: f_command_call_ptr
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: errcode  ! 0D_NOT_integer
  integer :: f_errcode
  integer(c_int), pointer :: f_errcode_ptr
  ! ** End of parameters **
  ! in: f_command 0D_NOT_character
  if (c_associated(command)) then
    call c_f_pointer(command, f_command_ptr, [huge(0)])
    call to_f_str(f_command_ptr, f_command)
    f_command_call_ptr => f_command
  else
    f_command_call_ptr => null()
  endif
  ! out: f_errcode 0D_NOT_integer
  if (c_associated(errcode)) then
    call c_f_pointer(errcode, f_errcode_ptr)
  else
    f_errcode_ptr => null()
  endif
  call tao_top_level(f_command_call_ptr, f_errcode)

  ! out: f_errcode 0D_NOT_integer
  call c_f_pointer(errcode, f_errcode_ptr)
  f_errcode_ptr = f_errcode
end subroutine
subroutine fortran_tao_tracking_ele_index (ele, datum, ix_branch, ix_ele) bind(c)

  use array_desc_mod
  use bmad_struct, only: ele_struct
  use tao_struct, only: tao_data_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), value :: ele  ! 0D_PTR_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: datum  ! 0D_NOT_type
  type(tao_data_struct), pointer :: f_datum
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: ix_branch  ! 0D_NOT_integer
  integer :: f_ix_branch
  integer(c_int), pointer :: f_ix_branch_ptr
  type(c_ptr), intent(in), value :: ix_ele  ! 0D_NOT_integer
  integer :: f_ix_ele
  integer(c_int), pointer :: f_ix_ele_ptr
  ! ** End of parameters **
  ! in: f_ele 0D_PTR_type
  if (.not. c_associated(ele)) return
  call c_f_pointer(ele, f_ele)
  ! in: f_datum 0D_NOT_type
  if (.not. c_associated(datum)) return
  call c_f_pointer(datum, f_datum)
  ! out: f_ix_branch 0D_NOT_integer
  if (c_associated(ix_branch)) then
    call c_f_pointer(ix_branch, f_ix_branch_ptr)
  else
    f_ix_branch_ptr => null()
  endif
  f_ix_ele = tao_tracking_ele_index(f_ele, f_datum, f_ix_branch)

  ! out: f_ix_branch 0D_NOT_integer
  call c_f_pointer(ix_branch, f_ix_branch_ptr)
  f_ix_branch_ptr = f_ix_branch
  ! out: f_ix_ele 0D_NOT_integer
  call c_f_pointer(ix_ele, f_ix_ele_ptr)
  f_ix_ele_ptr = f_ix_ele
end subroutine
subroutine fortran_tao_turn_on_special_calcs_if_needed_for_plotting () bind(c)

  use array_desc_mod
  implicit none
  ! ** End of parameters **
  call tao_turn_on_special_calcs_if_needed_for_plotting()

end subroutine
subroutine fortran_tao_type_expression_tree (tree, indent) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_eval_node_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), value :: tree  ! 0D_NOT_type
  type(tao_eval_node_struct), pointer :: f_tree
  type(c_ptr), intent(in), value :: indent  ! 0D_NOT_integer
  integer(c_int) :: f_indent
  integer(c_int), pointer :: f_indent_ptr
  ! ** End of parameters **
  ! in: f_tree 0D_NOT_type
  if (.not. c_associated(tree)) return
  call c_f_pointer(tree, f_tree)
  ! in: f_indent 0D_NOT_integer
  if (c_associated(indent)) then
    call c_f_pointer(indent, f_indent_ptr)
  else
    f_indent_ptr => null()
  endif
  call tao_type_expression_tree(f_tree, f_indent_ptr)

end subroutine
subroutine fortran_tao_uni_atsign_index (string, ix_amp) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: string
  character(len=4096), target :: f_string
  character(kind=c_char), pointer :: f_string_ptr(:)
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: ix_amp  ! 0D_NOT_integer
  integer :: f_ix_amp
  integer(c_int), pointer :: f_ix_amp_ptr
  ! ** End of parameters **
  ! in: f_string 0D_NOT_character
  if (.not. c_associated(string)) return
  call c_f_pointer(string, f_string_ptr, [huge(0)])
  call to_f_str(f_string_ptr, f_string)
  f_ix_amp = tao_uni_atsign_index(f_string)

  ! out: f_ix_amp 0D_NOT_integer
  call c_f_pointer(ix_amp, f_ix_amp_ptr)
  f_ix_amp_ptr = f_ix_amp
end subroutine
subroutine fortran_tao_universe_index (i_uni, neg2_to_default, i_this_uni) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  integer(c_int) :: i_uni  ! 0D_NOT_integer
  integer :: f_i_uni
  type(c_ptr), intent(in), value :: neg2_to_default  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_neg2_to_default
  logical, target :: f_neg2_to_default_native
  logical, pointer :: f_neg2_to_default_native_ptr
  logical(c_bool), pointer :: f_neg2_to_default_ptr
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: i_this_uni  ! 0D_NOT_integer
  integer :: f_i_this_uni
  integer(c_int), pointer :: f_i_this_uni_ptr
  ! ** End of parameters **
  ! in: f_i_uni 0D_NOT_integer
  f_i_uni = i_uni
  ! in: f_neg2_to_default 0D_NOT_logical
  if (c_associated(neg2_to_default)) then
    call c_f_pointer(neg2_to_default, f_neg2_to_default_ptr)
    f_neg2_to_default_native = f_neg2_to_default_ptr
    f_neg2_to_default_native_ptr => f_neg2_to_default_native
  else
    f_neg2_to_default_native_ptr => null()
  endif
  f_i_this_uni = tao_universe_index(f_i_uni, f_neg2_to_default_native_ptr)

  ! out: f_i_this_uni 0D_NOT_integer
  call c_f_pointer(i_this_uni, f_i_this_uni_ptr)
  f_i_this_uni_ptr = f_i_this_uni
end subroutine
subroutine fortran_tao_use_data (action, data_name) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: action
  character(len=4096), target :: f_action
  character(kind=c_char), pointer :: f_action_ptr(:)
  type(c_ptr), intent(in), value :: data_name
  character(len=4096), target :: f_data_name
  character(kind=c_char), pointer :: f_data_name_ptr(:)
  ! ** End of parameters **
  ! in: f_action 0D_NOT_character
  if (.not. c_associated(action)) return
  call c_f_pointer(action, f_action_ptr, [huge(0)])
  call to_f_str(f_action_ptr, f_action)
  ! in: f_data_name 0D_NOT_character
  if (.not. c_associated(data_name)) return
  call c_f_pointer(data_name, f_data_name_ptr, [huge(0)])
  call to_f_str(f_data_name_ptr, f_data_name)
  call tao_use_data(f_action, f_data_name)

end subroutine
subroutine fortran_tao_use_var (action, var_name) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: action
  character(len=4096), target :: f_action
  character(kind=c_char), pointer :: f_action_ptr(:)
  type(c_ptr), intent(in), value :: var_name
  character(len=4096), target :: f_var_name
  character(kind=c_char), pointer :: f_var_name_ptr(:)
  ! ** End of parameters **
  ! in: f_action 0D_NOT_character
  if (.not. c_associated(action)) return
  call c_f_pointer(action, f_action_ptr, [huge(0)])
  call to_f_str(f_action_ptr, f_action)
  ! in: f_var_name 0D_NOT_character
  if (.not. c_associated(var_name)) return
  call c_f_pointer(var_name, f_var_name_ptr, [huge(0)])
  call to_f_str(f_var_name_ptr, f_var_name)
  call tao_use_var(f_action, f_var_name)

end subroutine
subroutine fortran_tao_user_is_terminating_optimization (is_terminating) bind(c)

  use array_desc_mod
  implicit none
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: is_terminating  ! 0D_NOT_logical
  logical :: f_is_terminating
  logical(c_bool), pointer :: f_is_terminating_ptr
  ! ** End of parameters **
  f_is_terminating = tao_user_is_terminating_optimization()

  ! out: f_is_terminating 0D_NOT_logical
  call c_f_pointer(is_terminating, f_is_terminating_ptr)
  f_is_terminating_ptr = f_is_terminating
end subroutine
subroutine fortran_tao_var1_name (var, var1_name) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_var_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), value :: var  ! 0D_NOT_type
  type(tao_var_struct), pointer :: f_var
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: var1_name
  character(len=4096), target :: f_var1_name
  character(kind=c_char), pointer :: f_var1_name_ptr(:)
  ! ** End of parameters **
  ! in: f_var 0D_NOT_type
  if (.not. c_associated(var)) return
  call c_f_pointer(var, f_var)
  f_var1_name = tao_var1_name(f_var)

  ! out: f_var1_name 0D_NOT_character
  call c_f_pointer(var1_name, f_var1_name_ptr, [len_trim(f_var1_name) + 1])
  call to_c_str(f_var1_name, f_var1_name_ptr)
end subroutine
subroutine fortran_tao_var_attrib_name (var, var_attrib_name) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_var_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), value :: var  ! 0D_NOT_type
  type(tao_var_struct), pointer :: f_var
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: var_attrib_name
  character(len=4096), target :: f_var_attrib_name
  character(kind=c_char), pointer :: f_var_attrib_name_ptr(:)
  ! ** End of parameters **
  ! in: f_var 0D_NOT_type
  if (.not. c_associated(var)) return
  call c_f_pointer(var, f_var)
  f_var_attrib_name = tao_var_attrib_name(f_var)

  ! out: f_var_attrib_name 0D_NOT_character
  call c_f_pointer(var_attrib_name, f_var_attrib_name_ptr, [len_trim(f_var_attrib_name) + 1])
  call to_c_str(f_var_attrib_name, f_var_attrib_name_ptr)
end subroutine
subroutine fortran_tao_var_check (eles, attribute, silent) bind(c)

  use array_desc_mod
  use bmad_struct, only: ele_pointer_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: eles
  type(ele_pointer_struct_container_alloc), pointer :: f_eles
  type(c_ptr), intent(in), value :: attribute
  character(len=4096), target :: f_attribute
  character(kind=c_char), pointer :: f_attribute_ptr(:)
  logical(c_bool) :: silent  ! 0D_NOT_logical
  logical :: f_silent
  ! ** End of parameters **
  !! container type array (1D_ALLOC_type)
  nullify(f_eles)
  if (c_associated(eles))   call c_f_pointer(eles, f_eles)
  ! in: f_attribute 0D_NOT_character
  if (.not. c_associated(attribute)) return
  call c_f_pointer(attribute, f_attribute_ptr, [huge(0)])
  call to_f_str(f_attribute_ptr, f_attribute)
  ! in: f_silent 0D_NOT_logical
  f_silent = silent
  call tao_var_check(f_eles%data, f_attribute, f_silent)

end subroutine
subroutine fortran_tao_var_repoint () bind(c)

  use array_desc_mod
  implicit none
  ! ** End of parameters **
  call tao_var_repoint()

end subroutine
subroutine fortran_tao_var_show_use (v1_var, lines, nl) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_v1_var_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), value :: v1_var  ! 0D_NOT_type
  type(tao_v1_var_struct), pointer :: f_v1_var
  type(c_ptr), intent(in), value :: nl  ! 0D_NOT_integer
  integer(c_int) :: f_nl
  integer(c_int), pointer :: f_nl_ptr
  ! ** Inout parameters **
  type(c_ptr), intent(in), value :: lines
  type(character_container_alloc), pointer :: f_lines
  character(200), allocatable :: f_lines_local(:)
  ! ** End of parameters **
  ! in: f_v1_var 0D_NOT_type
  if (.not. c_associated(v1_var)) return
  call c_f_pointer(v1_var, f_v1_var)
  !! container character array (1D_ALLOC_character)
  nullify(f_lines)
  if (c_associated(lines))   call c_f_pointer(lines, f_lines)
  ! in: f_nl 0D_NOT_integer
  if (c_associated(nl)) then
    call c_f_pointer(nl, f_nl_ptr)
  else
    f_nl_ptr => null()
  endif
  call tao_var_show_use(f_v1_var, f_lines_local, f_nl_ptr)

  !! copy allocatable character result into container
  if (associated(f_lines)) then
    if (allocated(f_lines_local)) then
      if (allocated(f_lines%data)) deallocate(f_lines%data)
      allocate(f_lines%data, source=f_lines_local)
    endif
  endif
end subroutine
subroutine fortran_tao_var_target_calc () bind(c)

  use array_desc_mod
  implicit none
  ! ** End of parameters **
  call tao_var_target_calc()

end subroutine
subroutine fortran_tao_var_useit_plot_calc (graph, var) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_graph_struct, tao_var_struct
  implicit none
  ! ** Inout parameters **
  type(c_ptr), value :: graph  ! 0D_NOT_type
  type(tao_graph_struct), pointer :: f_graph
  type(array_descriptor_t), intent(in) :: var
  type(tao_var_struct), pointer :: f_var(:)
  type(tao_var_struct), pointer :: f_var_ptr(:)
  ! ** End of parameters **
  ! inout: f_graph 0D_NOT_type
  if (.not. c_associated(graph)) return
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

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: out_file
  character(len=4096), target :: f_out_file
  character(kind=c_char), pointer :: f_out_file_ptr(:)
  type(c_ptr), intent(in), value :: show_good_opt_only  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_show_good_opt_only
  logical, target :: f_show_good_opt_only_native
  logical, pointer :: f_show_good_opt_only_native_ptr
  logical(c_bool), pointer :: f_show_good_opt_only_ptr
  type(c_ptr), intent(in), value :: tao_format  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_tao_format
  logical, target :: f_tao_format_native
  logical, pointer :: f_tao_format_native_ptr
  logical(c_bool), pointer :: f_tao_format_ptr
  ! ** End of parameters **
  ! in: f_out_file 0D_NOT_character
  if (.not. c_associated(out_file)) return
  call c_f_pointer(out_file, f_out_file_ptr, [huge(0)])
  call to_f_str(f_out_file_ptr, f_out_file)
  ! in: f_show_good_opt_only 0D_NOT_logical
  if (c_associated(show_good_opt_only)) then
    call c_f_pointer(show_good_opt_only, f_show_good_opt_only_ptr)
    f_show_good_opt_only_native = f_show_good_opt_only_ptr
    f_show_good_opt_only_native_ptr => f_show_good_opt_only_native
  else
    f_show_good_opt_only_native_ptr => null()
  endif
  ! in: f_tao_format 0D_NOT_logical
  if (c_associated(tao_format)) then
    call c_f_pointer(tao_format, f_tao_format_ptr)
    f_tao_format_native = f_tao_format_ptr
    f_tao_format_native_ptr => f_tao_format_native
  else
    f_tao_format_native_ptr => null()
  endif
  call tao_var_write(f_out_file, f_show_good_opt_only_native_ptr, f_tao_format_native_ptr)

end subroutine
subroutine fortran_tao_veto_vars_with_zero_dmodel () bind(c)

  use array_desc_mod
  implicit none
  ! ** End of parameters **
  call tao_veto_vars_with_zero_dmodel()

end subroutine
subroutine fortran_tao_wave_analysis (plot) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_plot_struct
  implicit none
  ! ** Inout parameters **
  type(c_ptr), value :: plot  ! 0D_NOT_type
  type(tao_plot_struct), pointer :: f_plot
  ! ** End of parameters **
  ! inout: f_plot 0D_NOT_type
  if (.not. c_associated(plot)) return
  call c_f_pointer(plot, f_plot)
  call tao_wave_analysis(f_plot)

end subroutine
subroutine fortran_tao_wave_cmd (curve_name, plot_place, err_flag) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: curve_name
  character(len=4096), target :: f_curve_name
  character(kind=c_char), pointer :: f_curve_name_ptr(:)
  type(c_ptr), intent(in), value :: plot_place
  character(len=4096), target :: f_plot_place
  character(kind=c_char), pointer :: f_plot_place_ptr(:)
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  ! ** End of parameters **
  ! in: f_curve_name 0D_NOT_character
  if (.not. c_associated(curve_name)) return
  call c_f_pointer(curve_name, f_curve_name_ptr, [huge(0)])
  call to_f_str(f_curve_name_ptr, f_curve_name)
  ! in: f_plot_place 0D_NOT_character
  if (.not. c_associated(plot_place)) return
  call c_f_pointer(plot_place, f_plot_place_ptr, [huge(0)])
  call to_f_str(f_plot_place_ptr, f_plot_place)
  ! in: f_err_flag 0D_NOT_logical
  f_err_flag = err_flag
  call tao_wave_cmd(f_curve_name, f_plot_place, f_err_flag)

end subroutine
subroutine fortran_tao_wave_fit (curve, ix1, n_dat, coef, rms, f1, f2, f3, f4) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_curve_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), value :: curve  ! 0D_NOT_type
  type(tao_curve_struct), pointer :: f_curve
  integer(c_int) :: ix1  ! 0D_NOT_integer
  integer :: f_ix1
  integer(c_int) :: n_dat  ! 0D_NOT_integer
  integer :: f_n_dat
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
  ! ** Inout parameters **
  type(array_descriptor_t), intent(in) :: coef
  real(rp), pointer :: f_coef(:)
  real(c_double), pointer :: f_coef_ptr(:)
  type(array_descriptor_t), intent(in) :: rms
  real(rp), pointer :: f_rms(:)
  real(c_double), pointer :: f_rms_ptr(:)
  ! ** End of parameters **
  ! in: f_curve 0D_NOT_type
  if (.not. c_associated(curve)) return
  call c_f_pointer(curve, f_curve)
  ! in: f_ix1 0D_NOT_integer
  f_ix1 = ix1
  ! in: f_n_dat 0D_NOT_integer
  f_n_dat = n_dat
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
  call tao_wave_fit(f_curve, f_ix1, f_n_dat, f_coef, f_rms, f_f1, f_f2, f_f3, f_f4)

end subroutine
subroutine fortran_tao_write_cmd (what) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: what
  character(len=4096), target :: f_what
  character(kind=c_char), pointer :: f_what_ptr(:)
  ! ** End of parameters **
  ! in: f_what 0D_NOT_character
  if (.not. c_associated(what)) return
  call c_f_pointer(what, f_what_ptr, [huge(0)])
  call to_f_str(f_what_ptr, f_what)
  call tao_write_cmd(f_what)

end subroutine
subroutine fortran_tao_write_lines (iunit, line) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  integer(c_int) :: iunit  ! 0D_NOT_integer
  integer :: f_iunit
  type(c_ptr), intent(in), value :: line
  type(character_container_alloc), pointer :: f_line
  character(200), allocatable :: f_line_local(:)
  ! ** End of parameters **
  ! in: f_iunit 0D_NOT_integer
  f_iunit = iunit
  !! container character array (1D_NOT_character)
  nullify(f_line)
  if (c_associated(line))   call c_f_pointer(line, f_line)
  if (associated(f_line)) then
    if (allocated(f_line%data)) then
      allocate(f_line_local, mold=f_line%data)
      f_line_local = f_line%data
    endif
  endif
  call tao_write_lines(f_iunit, f_line_local)

  !! copy allocatable character result into container
  if (associated(f_line)) then
    if (allocated(f_line_local)) then
      if (allocated(f_line%data)) deallocate(f_line%data)
      allocate(f_line%data, source=f_line_local)
    endif
  endif
end subroutine
subroutine fortran_tao_x_axis_cmd (where, what) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: where
  character(len=4096), target :: f_where
  character(kind=c_char), pointer :: f_where_ptr(:)
  type(c_ptr), intent(in), value :: what
  character(len=4096), target :: f_what
  character(kind=c_char), pointer :: f_what_ptr(:)
  ! ** End of parameters **
  ! in: f_where 0D_NOT_character
  if (.not. c_associated(where)) return
  call c_f_pointer(where, f_where_ptr, [huge(0)])
  call to_f_str(f_where_ptr, f_where)
  ! in: f_what 0D_NOT_character
  if (.not. c_associated(what)) return
  call c_f_pointer(what, f_what_ptr, [huge(0)])
  call to_f_str(f_what_ptr, f_what)
  call tao_x_axis_cmd(f_where, f_what)

end subroutine
subroutine fortran_tao_x_scale_cmd (where, x_min_in, x_max_in, err, include_wall, gang, exact, &
    turn_autoscale_off) bind(c)

  use array_desc_mod
  implicit none
  ! ** In parameters **
  type(c_ptr), intent(in), value :: where
  character(len=4096), target :: f_where
  character(kind=c_char), pointer :: f_where_ptr(:)
  real(c_double) :: x_min_in  ! 0D_NOT_real
  real(rp) :: f_x_min_in
  real(c_double) :: x_max_in  ! 0D_NOT_real
  real(rp) :: f_x_max_in
  type(c_ptr), intent(in), value :: include_wall  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_include_wall
  logical, target :: f_include_wall_native
  logical, pointer :: f_include_wall_native_ptr
  logical(c_bool), pointer :: f_include_wall_ptr
  type(c_ptr), intent(in), value :: gang
  character(len=4096), target :: f_gang
  character(kind=c_char), pointer :: f_gang_ptr(:)
  character(len=4096), pointer :: f_gang_call_ptr
  type(c_ptr), intent(in), value :: exact  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_exact
  logical, target :: f_exact_native
  logical, pointer :: f_exact_native_ptr
  logical(c_bool), pointer :: f_exact_ptr
  type(c_ptr), intent(in), value :: turn_autoscale_off  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_turn_autoscale_off
  logical, target :: f_turn_autoscale_off_native
  logical, pointer :: f_turn_autoscale_off_native_ptr
  logical(c_bool), pointer :: f_turn_autoscale_off_ptr
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: err  ! 0D_NOT_logical
  logical :: f_err
  logical(c_bool), pointer :: f_err_ptr
  ! ** End of parameters **
  ! in: f_where 0D_NOT_character
  if (.not. c_associated(where)) return
  call c_f_pointer(where, f_where_ptr, [huge(0)])
  call to_f_str(f_where_ptr, f_where)
  ! in: f_x_min_in 0D_NOT_real
  f_x_min_in = x_min_in
  ! in: f_x_max_in 0D_NOT_real
  f_x_max_in = x_max_in
  ! in: f_include_wall 0D_NOT_logical
  if (c_associated(include_wall)) then
    call c_f_pointer(include_wall, f_include_wall_ptr)
    f_include_wall_native = f_include_wall_ptr
    f_include_wall_native_ptr => f_include_wall_native
  else
    f_include_wall_native_ptr => null()
  endif
  ! in: f_gang 0D_NOT_character
  if (c_associated(gang)) then
    call c_f_pointer(gang, f_gang_ptr, [huge(0)])
    call to_f_str(f_gang_ptr, f_gang)
    f_gang_call_ptr => f_gang
  else
    f_gang_call_ptr => null()
  endif
  ! in: f_exact 0D_NOT_logical
  if (c_associated(exact)) then
    call c_f_pointer(exact, f_exact_ptr)
    f_exact_native = f_exact_ptr
    f_exact_native_ptr => f_exact_native
  else
    f_exact_native_ptr => null()
  endif
  ! in: f_turn_autoscale_off 0D_NOT_logical
  if (c_associated(turn_autoscale_off)) then
    call c_f_pointer(turn_autoscale_off, f_turn_autoscale_off_ptr)
    f_turn_autoscale_off_native = f_turn_autoscale_off_ptr
    f_turn_autoscale_off_native_ptr => f_turn_autoscale_off_native
  else
    f_turn_autoscale_off_native_ptr => null()
  endif
  call tao_x_scale_cmd(f_where, f_x_min_in, f_x_max_in, f_err, f_include_wall_native_ptr, &
      f_gang_call_ptr, f_exact_native_ptr, f_turn_autoscale_off_native_ptr)

  ! out: f_err 0D_NOT_logical
  call c_f_pointer(err, f_err_ptr)
  f_err_ptr = f_err
end subroutine
subroutine fortran_tao_x_scale_graph (graph, x_min, x_max, include_wall, have_scaled) bind(c)

  use array_desc_mod
  use tao_struct, only: tao_graph_struct
  implicit none
  ! ** In parameters **
  real(c_double) :: x_min  ! 0D_NOT_real
  real(rp) :: f_x_min
  real(c_double) :: x_max  ! 0D_NOT_real
  real(rp) :: f_x_max
  type(c_ptr), intent(in), value :: include_wall  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_include_wall
  logical, target :: f_include_wall_native
  logical, pointer :: f_include_wall_native_ptr
  logical(c_bool), pointer :: f_include_wall_ptr
  type(c_ptr), intent(in), value :: have_scaled  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_have_scaled
  logical, target :: f_have_scaled_native
  logical, pointer :: f_have_scaled_native_ptr
  logical(c_bool), pointer :: f_have_scaled_ptr
  ! ** Inout parameters **
  type(c_ptr), value :: graph  ! 0D_NOT_type
  type(tao_graph_struct), pointer :: f_graph
  ! ** End of parameters **
  ! inout: f_graph 0D_NOT_type
  if (.not. c_associated(graph)) return
  call c_f_pointer(graph, f_graph)
  ! in: f_x_min 0D_NOT_real
  f_x_min = x_min
  ! in: f_x_max 0D_NOT_real
  f_x_max = x_max
  ! in: f_include_wall 0D_NOT_logical
  if (c_associated(include_wall)) then
    call c_f_pointer(include_wall, f_include_wall_ptr)
    f_include_wall_native = f_include_wall_ptr
    f_include_wall_native_ptr => f_include_wall_native
  else
    f_include_wall_native_ptr => null()
  endif
  ! in: f_have_scaled 0D_NOT_logical
  if (c_associated(have_scaled)) then
    call c_f_pointer(have_scaled, f_have_scaled_ptr)
    f_have_scaled_native = f_have_scaled_ptr
    f_have_scaled_native_ptr => f_have_scaled_native
  else
    f_have_scaled_native_ptr => null()
  endif
  call tao_x_scale_graph(f_graph, f_x_min, f_x_max, f_include_wall_native_ptr, &
      f_have_scaled_native_ptr)

end subroutine
subroutine fortran_tao_x_scale_plot (plot, x_min_in, x_max_in, include_wall, gang, have_scaled) &
    bind(c)

  use array_desc_mod
  use tao_struct, only: tao_plot_struct
  implicit none
  ! ** In parameters **
  type(c_ptr), value :: plot  ! 0D_NOT_type
  type(tao_plot_struct), pointer :: f_plot
  real(c_double) :: x_min_in  ! 0D_NOT_real
  real(rp) :: f_x_min_in
  real(c_double) :: x_max_in  ! 0D_NOT_real
  real(rp) :: f_x_max_in
  type(c_ptr), intent(in), value :: include_wall  ! 0D_NOT_logical
  logical(c_bool), pointer :: f_include_wall
  logical, target :: f_include_wall_native
  logical, pointer :: f_include_wall_native_ptr
  logical(c_bool), pointer :: f_include_wall_ptr
  type(c_ptr), intent(in), value :: gang
  character(len=4096), target :: f_gang
  character(kind=c_char), pointer :: f_gang_ptr(:)
  character(len=4096), pointer :: f_gang_call_ptr
  ! ** Out parameters **
  type(c_ptr), intent(in), value :: have_scaled  ! 0D_NOT_logical
  logical :: f_have_scaled
  logical(c_bool), pointer :: f_have_scaled_ptr
  ! ** End of parameters **
  ! in: f_plot 0D_NOT_type
  if (.not. c_associated(plot)) return
  call c_f_pointer(plot, f_plot)
  ! in: f_x_min_in 0D_NOT_real
  f_x_min_in = x_min_in
  ! in: f_x_max_in 0D_NOT_real
  f_x_max_in = x_max_in
  ! in: f_include_wall 0D_NOT_logical
  if (c_associated(include_wall)) then
    call c_f_pointer(include_wall, f_include_wall_ptr)
    f_include_wall_native = f_include_wall_ptr
    f_include_wall_native_ptr => f_include_wall_native
  else
    f_include_wall_native_ptr => null()
  endif
  ! in: f_gang 0D_NOT_character
  if (c_associated(gang)) then
    call c_f_pointer(gang, f_gang_ptr, [huge(0)])
    call to_f_str(f_gang_ptr, f_gang)
    f_gang_call_ptr => f_gang
  else
    f_gang_call_ptr => null()
  endif
  ! out: f_have_scaled 0D_NOT_logical
  if (c_associated(have_scaled)) then
    call c_f_pointer(have_scaled, f_have_scaled_ptr)
  else
    f_have_scaled_ptr => null()
  endif
  call tao_x_scale_plot(f_plot, f_x_min_in, f_x_max_in, f_include_wall_native_ptr, &
      f_gang_call_ptr, f_have_scaled)

  ! out: f_have_scaled 0D_NOT_logical
  call c_f_pointer(have_scaled, f_have_scaled_ptr)
  f_have_scaled_ptr = f_have_scaled
end subroutine

end module cppbmad_tao_routines
