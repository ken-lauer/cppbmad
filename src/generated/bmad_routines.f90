module cppbmad_bmad_routines

use bmad_interface
use bmad_struct
use fortran_cpp_utils
use precision_def ! , only: global_com, rp

use bmad_struct_proxy_mod
use array_desc_mod
use shim_util_mod

use multipole_mod, only: ab_multipole_kick, ab_multipole_kicks, multipole_kick, multipole_kicks

use photon_init_mod, only: absolute_photon_position, bend_photon_e_rel_init, &
    bend_photon_energy_integ_prob, bend_photon_energy_normalized_probability, bend_photon_init, &
    bend_photon_polarization_init, bend_photon_vert_angle_init, bend_vert_angle_integ_prob, &
    e_crit_photon, energy_func, init_photon_integ_prob, p_func, vert_angle_func

use bmad_routine_interface, only: absolute_time_tracking, ac_kicker_amp, &
    add_lattice_control_structs, allocate_branch_array, allocate_grid_field, &
    allocate_lat_ele_array, angle_between_polars, angle_to_canonical_coords, &
    aperture_at_is_wall_transition, apply_all_rampers, apply_element_edge_kick, &
    apply_energy_kick, apply_rampers_to_slave, at_this_ele_end, attribute_bookkeeper, &
    attribute_set_bookkeeping, autoscale_phase_and_amp, average_twiss, bbi_kick, &
    bbi_slice_calc, beam_equal_beam, beam_init_setup, bend_exact_multipole_field, &
    bend_length_has_been_set, bend_shift, bmad_parser, bmad_parser2, branch_equal_branch, &
    branch_name, bunch_equal_bunch, c_to_cbar, calc_next_fringe_edge, calc_super_slave_key, &
    calc_z_tune, canonical_to_angle_coords, cbar_to_c, check_aperture_limit, &
    check_controller_controls, check_if_s_in_bounds, choose_quads_for_set_tune, chrom_calc, &
    chrom_tune, classical_radius, clear_lat_1turn_mats, clear_taylor_maps_from_elements, &
    closed_orbit_calc, closed_orbit_from_tracking, combine_consecutive_elements, &
    complex_taylor_equal_complex_taylor, complex_taylors_equal_complex_taylors, &
    control_bookkeeper, convert_bend_exact_multipole, convert_coords, &
    convert_particle_coordinates_s_to_t, convert_particle_coordinates_t_to_s, convert_pc_to, &
    convert_total_energy_to, converter_distribution_parser, coord_equal_coord, &
    coords_body_to_local, coords_body_to_rel_exit, coords_curvilinear_to_floor, &
    coords_floor_to_curvilinear, coords_floor_to_local_curvilinear, coords_floor_to_relative, &
    coords_local_curvilinear_to_body, coords_local_curvilinear_to_floor, &
    coords_relative_to_floor, create_element_slice, create_feedback, create_field_overlap, &
    create_girder, create_group, create_lat_ele_nametable, create_overlay, create_ramper, &
    create_unique_ele_names, create_wiggler_cartesian_map, crystal_attribute_bookkeeper, &
    deallocate_ele_pointers, deallocate_lat_pointers, default_tracking_species, &
    diffraction_plate_or_mask_hit_spot, distance_to_aperture, do_mode_flip, dpc_given_de, &
    e_accel_field, ele_compute_ref_energy_and_time, ele_equal_ele, ele_equals_ele, &
    ele_full_name, ele_geometry, ele_geometry_with_misalignments, ele_has_constant_ds_dt_ref, &
    ele_has_nonzero_kick, ele_has_nonzero_offset, ele_loc, ele_loc_name, &
    ele_misalignment_l_s_calc, ele_nametable_index, ele_order_calc, &
    ele_reference_energy_correction, ele_rf_step_index, ele_to_fibre, ele_to_spin_taylor, &
    ele_to_taylor, ele_unique_name, ele_value_has_changed, ele_vec_equal_ele_vec, &
    elec_multipole_field, element_slice_iterator, em_field_calc, em_field_plus_em_field, &
    entering_element, equivalent_taylor_attributes, fibre_to_ele, find_element_ends, &
    find_matching_fieldmap, floor_angles_to_w_mat, floor_w_mat_to_angles, fringe_here, &
    g_bending_strength_from_em_field, g_integrals_calc, gamma_ref, &
    gen_grad_at_s_to_gg_a_taylor, gen_grad_at_s_to_gg_taylor, get_slave_list, &
    gg_taylor_equal_gg_taylor, gg_taylors_equal_gg_taylors, gradient_shift_sr_wake, &
    hdf5_read_beam, hdf5_read_grid_field, hdf5_write_beam, hdf5_write_grid_field, init_bmad, &
    init_bmad_parser_common, init_complex_taylor_series, init_coord, init_custom, init_ele, &
    init_fringe_info, init_gg_taylor_series, init_lat, init_multipole_cache, &
    init_photon_from_a_photon_init_ele, init_taylor_series, init_wake, insert_element, &
    ion_kick, key_name_to_key_index, kill_ptc_layouts, kill_taylor, knot_interpolate, &
    knots_to_string, lat_compute_ref_energy_and_time, lat_ele_locator, lat_equal_lat, &
    lat_geometry, lat_make_mat6, lat_sanity_check, lat_to_ptc_layout, lat_vec_equal_lat_vec, &
    lattice_bookkeeper, lcavity_rf_step_setup, linear_to_spin_taylor, lord_edge_aligned, &
    low_energy_z_correction, make_g2_mats, make_g_mats, make_hybrid_lat, make_mat6, &
    make_mat6_bmad, make_mat6_bmad_photon, make_mat6_symp_lie_ptc, make_mat6_taylor, &
    make_mat6_tracking, make_v_mats, map1_inverse, map1_make_unit, map1_times_map1, &
    map_to_angle_coords, master_parameter_value, mat4_multipole, mat6_add_offsets, &
    mat6_add_pitch, mat_symp_decouple, match_ele_to_mat6, mexp, momentum_compaction, &
    multi_turn_tracking_analysis, multipass_all_info, multipass_chain, multipole1_ab_to_kt, &
    multipole1_kt_to_ab, multipole_ab_to_kt, multipole_ele_to_ab, multipole_ele_to_kt, &
    multipole_init, multipole_kick_mat, multipole_kt_to_ab, multipole_spin_tracking, &
    new_control, normal_mode_dispersion, num_field_eles, num_lords, offset_particle, &
    offset_photon, one_turn_mat_at_ele, orbit_amplitude_calc, &
    orbit_reference_energy_correction, orbit_to_floor_phase_space, orbit_to_local_curvilinear, &
    orbit_too_large, order_super_lord_slaves, particle_is_moving_backwards, &
    particle_is_moving_forward, particle_rf_time, patch_flips_propagation_direction, &
    patch_length, physical_ele_end, pointer_to_attribute, pointer_to_branch, pointer_to_ele, &
    pointer_to_fibre, pointer_to_field_ele, pointer_to_girder, pointer_to_indexed_attribute, &
    pointer_to_lord, pointer_to_multipass_lord, pointer_to_next_ele, pointer_to_super_lord, &
    pointer_to_wake_ele, pointers_to_attribute, polar_to_spinor, polar_to_vec, ptc_bookkeeper, &
    ptc_linear_isf_calc, ptc_ran_seed_put, ptc_read_flat_file, ptc_set_rf_state_for_c_normal, &
    ptc_spin_matching_calc, ptc_transfer_map_with_spin, radiation_integrals, &
    ramper_slave_setup, ramper_value, re_allocate_eles, read_digested_bmad_file, &
    reallocate_beam, reallocate_bunch, reallocate_control, reallocate_coord, &
    reallocate_expression_stack, rel_tracking_charge_to_mass, relative_mode_flip, &
    remove_dead_from_bunch, remove_eles_from_lat, remove_lord_slave_link, reverse_lat, &
    rf_coupler_kick, rf_is_on, rf_ref_time_offset, rotate_for_curved_surface, rotate_spin, &
    rotate_spin_a_step, rotate_spin_given_field, s_body_calc, s_calc, save_a_beam_step, &
    save_a_bunch_step, save_a_step, sbend_body_with_k1_map, set_ele_attribute, &
    set_ele_defaults, set_ele_name, set_ele_real_attribute, set_ele_status_stale, &
    set_flags_for_changed_attribute, set_fringe_on_off, set_lords_status_stale, set_on_off, &
    set_orbit_to_zero, set_ptc, set_ptc_base_state, set_status_flags, set_tune, &
    set_tune_via_group_knobs, set_twiss, set_z_tune, significant_difference, slice_lattice, &
    sol_quad_mat6_calc, spin_concat_linear_maps, spin_depolarization_rate, &
    spin_dn_dpz_from_mat8, spin_dn_dpz_from_qmap, spin_map1_normalize, &
    spin_mat8_resonance_strengths, spin_mat_to_eigen, spin_omega, &
    spin_quat_resonance_strengths, spin_taylor_to_linear, spinor_to_polar, spinor_to_vec, &
    spline_fit_orbit, split_lat, sprint_spin_taylor_map, start_branch_at, stream_ele_end, &
    strong_beam_sigma_calc, strong_beam_strength, symp_lie_bmad, taper_mag_strengths, &
    taylor_equal_taylor, taylors_equal_taylors, tilt_coords, tilt_coords_photon, tilt_mat6, &
    to_surface_coords, track1, track1_bmad, track1_bmad_photon, track1_bunch_space_charge, &
    track1_linear, track1_runge_kutta, track1_spin, track1_spin_integration, &
    track1_spin_taylor, track1_symp_lie_ptc, track1_taylor, track1_time_runge_kutta, &
    track_a_beambeam, track_a_bend, track_a_converter, track_a_crab_cavity, track_a_drift, &
    track_a_drift_photon, track_a_foil, track_a_gkicker, track_a_lcavity, track_a_lcavity_old, &
    track_a_mask, track_a_match, track_a_patch, track_a_pickup, track_a_quadrupole, &
    track_a_rfcavity, track_a_sad_mult, track_a_sol_quad, track_a_thick_multipole, &
    track_a_wiggler, track_a_zero_length_element, track_all, track_bunch_time, &
    track_from_s_to_s, track_many, track_to_surface, tracking_rad_map_setup, transfer_ac_kick, &
    transfer_branch, transfer_branch_parameters, transfer_branches, transfer_ele, &
    transfer_ele_taylor, transfer_eles, transfer_fieldmap, transfer_lat, &
    transfer_lat_parameters, transfer_map_calc, transfer_mat2_from_twiss, &
    transfer_mat_from_twiss, transfer_matrix_calc, transfer_twiss, transfer_wake, &
    twiss1_propagate, twiss_and_track_from_s_to_s, twiss_and_track_intra_ele, twiss_at_element, &
    twiss_at_start, twiss_from_tracking, twiss_propagate1, twiss_propagate_all, &
    twiss_to_1_turn_mat, type_coord, type_ele, type_taylors, type_twiss, update_fibre_from_ele, &
    update_floor_angles, valid_field_calc, valid_fringe_type, valid_mat6_calc_method, &
    valid_spin_tracking_method, valid_tracking_method, value_of_attribute, vec_to_polar, &
    vec_to_spinor, w_mat_for_bend_angle, w_mat_for_tilt, w_mat_for_x_pitch, w_mat_for_y_pitch, &
    write_beam_floor_positions, write_bmad_lattice_file, write_digested_bmad_file, &
    write_lattice_elegant_format, write_lattice_foreign_format, write_lattice_mad_format, &
    write_lattice_pals_format, write_lattice_sad_format, write_lattice_scibmad_format, &
    zero_ele_kicks, zero_ele_offsets

use mode3_mod, only: action_to_xyz, beam_tilts, eigen_decomp_6mat, get_emit_from_sigma_mat, &
    make_hvbp, make_n, make_smat_from_abc, mytan, normal_mode3_calc, normalize_evecs, &
    order_evecs_by_n_similarity, order_evecs_by_plane_dominance, order_evecs_by_tune, &
    project_emit_to_xyz, t6_to_b123, twiss3_at_start, twiss3_from_twiss2, twiss3_propagate1, &
    twiss3_propagate_all

use ptc_layout_mod, only: add_ptc_layout_to_list, branch_to_ptc_m_u, &
    normal_form_complex_taylors, normal_form_taylors, ptc_calculate_tracking_step_size, &
    ptc_check_for_lost_particle, ptc_closed_orbit_calc, ptc_emit_calc, ptc_layouts_resplit, &
    ptc_one_turn_mat_and_closed_orbit_calc, ptc_spin_calc, ptc_track_all, set_ptc_verbose, &
    type_ptc_layout, update_ele_from_fibre

use superimpose_mod, only: add_superimpose, adjust_super_slave_names

use bmad_parser_mod, only: add_this_multipass, add_this_taylor_term, allocate_plat, &
    bmad_parser_string_attribute_set, bp_set_ran_status, check_for_superimpose_problem, &
    compute_super_lord_s, drift_and_pipe_track_methods_adjustment, &
    drift_multipass_name_correction, equal_sign_here, evaluate_array_index, evaluate_logical, &
    expect_one_of, expect_this, form_digested_bmad_file_name, get_called_file, &
    get_list_of_names, get_next_word, get_overlay_group_names, get_sequence_args, get_switch, &
    init_surface_segment, load_parse_line, nint_chk, parse_cartesian_map, &
    parse_cylindrical_map, parse_gen_gradients, parse_grid_field, parse_integer_list, &
    parse_integer_list2, parse_line_or_list, parse_real_list, parse_real_list2, &
    parse_superimpose_command, parser2_add_superimpose, parser_add_branch, parser_add_constant, &
    parser_add_lords, parser_add_superimpose, parser_call_check, parser_debug_print_info, &
    parser_error, parser_expand_line, parser_fast_complex_read, parser_fast_integer_read, &
    parser_fast_real_read, parser_file_stack, parser_get_integer, parser_get_logical, &
    parser_identify_fork_to_element, parser_init_custom_elements, parser_print_line, &
    parser_read_lr_wake, parser_read_old_format_lr_wake, parser_read_old_format_sr_wake, &
    parser_read_sr_wake, parser_transfer_control_struct, reallocate_bp_com_const, &
    reallocate_sequence, settable_dep_var_bookkeeping, verify_valid_name, word_to_value

use write_lattice_file_mod, only: add_this_name_to_list, array_re_str, cmplx_re_str, &
    multipass_region_info, rchomp, re_str, value_to_line, write_lat_line, write_line_element

use bookkeeper_mod, only: aperture_bookkeeper, compute_slave_coupler, makeup_control_slave, &
    makeup_group_lord, makeup_multipass_slave, makeup_super_slave, makeup_super_slave1

use csr_and_space_charge_mod, only: apply_fft_3d_kicks, csr_and_sc_apply_kicks, csr_bin_kicks, &
    csr_bin_particles, ddz_calc_csr, dspline_len, i_csr, image_charge_kick_calc, &
    lsc_kick_params_calc, s_ref_to_s_chord, s_source_calc, track1_bunch_csr, track1_bunch_csr3d

use ptc_interface_mod, only: apply_patch_to_ptc_fibre, beambeam_fibre_setup, &
    bmad_patch_parameters_to_ptc, concat_ele_taylor, concat_taylor, ele_to_ptc_magnetic_bn_an, &
    form_complex_taylor, kind_name, misalign_ptc_fibre, ptc_set_taylor_order_if_needed, &
    remove_constant_taylor, set_ptc_com_pointers, set_ptc_quiet, sigma_mat_ptc_to_bmad, &
    taylor_inverse, taylor_propagate1, type_end_stuff, type_ptc_fibre

use astra_interface_mod, only: astra_max_field_reference, get_astra_fieldgrid_name_and_scaling, &
    rotate3, write_astra_bend, write_astra_ele, write_astra_field_grid_file, &
    write_astra_field_grid_file_3d, write_astra_lattice_file

use attribute_mod, only: attribute_free, attribute_index, attribute_info, attribute_name, &
    attribute_type, attribute_units, custom_attribute_ubound_index, &
    custom_ele_attrib_name_list, field_attribute_free, has_attribute, &
    has_orientation_attributes, init_attribute_name1, init_attribute_name_array, &
    n_attrib_string_max_len, set_custom_attribute_name, string_attrib, switch_attrib_value_name

use ibs_rates_mod, only: bane1, bjmt1, cimp1, mpxx1, mpzt1

use envelope_mod, only: beam_envelope_ibs, damping_matrix_d, diffusion_matrix_b, &
    envelope_radints, envelope_radints_ibs, etdiv, ibs_matrix_c, integrated_mats, make_pbrh, &
    make_v

use fringe_mod, only: bend_edge_kick, exact_bend_edge_kick, exact_bend_edge_kick_ptc, &
    hard_multipole_edge_kick, hwang_bend_edge_kick, linear_bend_edge_kick, &
    sad_mult_hard_bend_edge_kick, sad_soft_bend_edge_kick, soft_quadrupole_edge_kick

use ibs_mod, only: bl_via_mat, bl_via_vlassov, ibs1, ibs_blowup1turn, ibs_delta_calc, &
    ibs_equib_der, ibs_equib_rlx, ibs_lifetime, ibs_rates1turn, multi_coulomb_log, &
    residual_pwd_sig_z

use beam_utils, only: calc_bunch_params, calc_bunch_params_slice, calc_bunch_params_z_slice, &
    calc_bunch_sigma_matrix_etc, calc_emittances_and_twiss_from_sigma_matrix, calc_spin_params, &
    init_beam_distribution, init_bunch_distribution, init_spin_distribution, track1_bunch_hom

use wall3d_mod, only: calc_wall_radius, create_concatenated_wall3d, mark_patch_regions, &
    pointer_to_wall3d, re_allocate, wall3d_d_radius, wall3d_initializer, wall3d_section_index, &
    wall3d_section_initializer, wall3d_to_position

use rad_int_common, only: calc_wiggler_g_params, propagate_part_way

use capillary_mod, only: capillary_photon_hit_spot_calc, capillary_propagate_photon_a_step, &
    capillary_reflect_photon, capillary_track_photon_to_wall, photon_hit_func, &
    track_a_capillary

use complex_taylor_mod, only: complex_taylor_clean, complex_taylor_coef, &
    complex_taylor_exponent_index, complex_taylor_make_unit, complex_taylor_to_mat6, &
    kill_complex_taylor, mat6_to_complex_taylor, sort_complex_taylor_terms, &
    track_complex_taylor, truncate_complex_taylor_to_order, type_complex_taylors

use transfer_map_mod, only: concat_transfer_mat, transfer_map_from_s_to_s

use em_field_mod, only: convert_field_ele_to_lab, em_field_derivatives, g_bend_from_em_field, &
    grid_field_interpolate, rotate_em_field, to_fieldmap_coords

use gpt_interface_mod, only: convert_local_cartesian_to_local_curvilinear, &
    convert_local_curvilinear_to_local_cartesian, get_gpt_fieldgrid_name_and_scaling, &
    gpt_field_grid_scaling, gpt_max_field_reference, gpt_to_particle_bunch, rotate_field_zx, &
    write_gpt_ele, write_gpt_field_grid_file_1d, write_gpt_field_grid_file_2d, &
    write_gpt_field_grid_file_3d, write_gpt_lattice_file

use bmad_struct, only: coord_state_name, ele_finalizer, is_attribute, pointer_to_slave

use photon_reflection_mod, only: cos_phi, cumulr, d_integral, finalize_reflectivity_table, &
    photon_diffuse_scattering, photon_reflection, photon_reflection_std_surface_init, &
    photon_reflectivity, prob_x_diffuse, ptwo, read_surface_reflection_file

use open_spacecharge_core_mod, only: coulombfun, igfcoulombfun, igfexfun, igfeyfun, igfezfun, &
    lafun, osc_alloc_freespace_array, osc_alloc_image_array, osc_alloc_rectpipe_arrays, &
    osc_getgrnpipe, osc_read_rectpipe_grn, osc_write_rectpipe_grn, rfun, xlafun, ylafun, zlafun

use element_modeling_mod, only: create_planar_wiggler_model, create_sol_quad_model

use photon_utils_mod, only: crystal_diffraction_field_calc, has_curvature, photon_type, &
    pointer_to_surface_displacement_pt, pointer_to_surface_segmented_pt, &
    surface_grid_displacement, z_at_surface

use track1_photon_mod, only: crystal_h_misalign, point_photon_emission, target_min_max_calc, &
    target_rot_mats, track1_crystal, track1_diffraction_plate_or_mask, track1_lens, &
    track1_mirror, track1_mosaic_crystal, track1_multilayer_mirror, track1_sample, &
    track_a_bend_photon, track_a_patch_photon

use xraylib_interface, only: crystal_type_to_crystal_params, &
    multilayer_type_to_multilayer_params, photon_absorption_and_phase_shift, &
    xraylib_nist_compound

use expression_mod, only: deallocate_expression_tree, expression_stack_to_string, &
    expression_stack_value, expression_string_to_stack, expression_string_to_tree, &
    expression_tree_to_string, expression_value, linear_coef, re_associate_node_array, &
    split_expression_string, type_expression_tree

use open_spacecharge_mod, only: deposit_particles, interpolate_field, print_mesh3d, &
    space_charge_cathodeimages, space_charge_freespace, space_charge_rectpipe

use photon_target_mod, only: detector_pixel_pt, photon_add_to_detector_statistics, &
    photon_target_corner_calc, photon_target_setup, to_photon_angle_coords

use time_tracker_mod, only: drift_orbit_time, em_field_kick_vector_time, odeint_bmad_time, &
    particle_in_global_frame, rk_adaptive_time_step, rk_time_step1, track_until_dead, &
    write_time_particle_distribution

use space_charge_mod, only: drift_particle_to_s, drift_particle_to_t, sc_adaptive_step, &
    sc_step, track_bunch_to_s, track_bunch_to_t, track_func

use dynamic_aperture_mod, only: dynamic_aperture_point, dynamic_aperture_scan, &
    set_branch_and_ele_for_omp

use measurement_mod, only: ele_is_monitor, to_eta_reading, to_orbit_reading, &
    to_phase_and_coupling_reading

use element_at_s_mod, only: element_at_s, pointer_to_element_at_s

use csr3d_mod, only: ellipinc_test

use rad_6d_mod, only: emit_6d, rad1_damp_and_stoc_mats, rad_damp_and_stoc_mats, rad_g_integrals

use equality_mod, only: eq_ac_kicker, eq_ac_kicker_freq, eq_ac_kicker_time, eq_anormal_mode, &
    eq_aperture_param, eq_aperture_point, eq_aperture_scan, eq_beam, eq_beam_init, &
    eq_bmad_common, eq_bookkeeping_state, eq_bpm_phase_coupling, eq_branch, eq_bunch, &
    eq_bunch_params, eq_cartesian_map, eq_cartesian_map_term, eq_cartesian_map_term1, &
    eq_complex_taylor, eq_complex_taylor_term, eq_control, eq_control_ramp1, eq_control_var1, &
    eq_controller, eq_coord, eq_coord_array, eq_cylindrical_map, eq_cylindrical_map_term, &
    eq_cylindrical_map_term1, eq_ele, eq_ellipse_beam_init, eq_em_field, eq_expression_atom, &
    eq_floor_position, eq_gen_grad_curve, eq_gen_gradients, eq_gg_taylor, eq_gg_taylor_term, &
    eq_grid_beam_init, eq_grid_field, eq_grid_field_pt, eq_grid_field_pt1, &
    eq_high_energy_space_charge, eq_interval1_coef, eq_kv_beam_init, eq_lat, eq_lat_ele_loc, &
    eq_lat_param, eq_linac_normal_mode, eq_mode3, eq_mode_info, eq_normal_modes, &
    eq_photon_element, eq_photon_material, eq_photon_reflect_surface, eq_photon_reflect_table, &
    eq_photon_target, eq_pixel_detec, eq_pixel_pt, eq_pre_tracker, eq_rad_int1, &
    eq_rad_int_all_ele, eq_rad_int_branch, eq_rad_map, eq_rad_map_ele, eq_ramper_lord, &
    eq_space_charge_common, eq_spin_polar, eq_spline, eq_strong_beam, eq_surface_curvature, &
    eq_surface_displacement, eq_surface_displacement_pt, eq_surface_h_misalign, &
    eq_surface_h_misalign_pt, eq_surface_segmented, eq_surface_segmented_pt, eq_target_point, &
    eq_taylor, eq_taylor_term, eq_track, eq_track_point, eq_twiss, eq_wake, eq_wake_lr, &
    eq_wake_lr_mode, eq_wake_sr, eq_wake_sr_mode, eq_wake_sr_z_long, eq_wall3d, &
    eq_wall3d_section, eq_wall3d_vertex, eq_xy_disp

use touschek_mod, only: exp_bessi0, integrand_base, touschek_lifetime, &
    touschek_lifetime_ele_by_ele, touschek_lifetime_with_aperture, touschek_rate1, &
    touschek_rate1_zap

use fast_fourier_am, only: fft1, mfft1

use longitudinal_profile_mod, only: find_fwhm, find_normalization, get_bl_from_fwhm, &
    integrate_psi, psi_prime_sca, pwd_mat, set_pwd_ele, solve_psi_adaptive, &
    solve_psi_fixed_steps

use opal_interface_mod, only: get_opal_fieldgrid_name_and_scaling, write_opal_field_grid_file, &
    write_opal_lattice_file

use gg_coef_table_mod, only: gg_coef_table_init, gg_set_block_001, gg_set_block_002, &
    gg_set_block_003, gg_set_block_004, gg_set_block_005, gg_set_block_006, gg_set_block_007, &
    gg_set_block_008, gg_set_block_009, gg_set_block_010, gg_set_block_011, gg_set_block_012, &
    gg_set_block_013, gg_set_block_014

use integration_timer_mod, only: integration_timer

use runge_kutta_mod, only: kick_vector_calc, odeint_bmad

use mad_mod, only: mad_add_offsets_and_multipoles, mad_concat_map2, mad_drift, mad_elsep, &
    mad_map_to_taylor, mad_quadrupole, mad_rfcavity, mad_sbend, mad_sbend_body, &
    mad_sbend_fringe, mad_sextupole, mad_solenoid, mad_tmfoc, mad_tmsymm, mad_tmtilt, &
    mad_track1, make_mad_map, make_mat6_mad, make_unit_mad_map, taylor_to_mad_map, track1_mad

use high_energy_space_charge_mod, only: make_mat6_high_energy_space_charge, &
    setup_high_energy_space_charge_calc, track1_high_energy_space_charge

use binary_parser_mod, only: open_binary_file, read_binary_cartesian_map, &
    read_binary_cylindrical_map, read_binary_grid_field, write_binary_cartesian_map, &
    write_binary_cylindrical_map, write_binary_grid_field

use wake_mod, only: order_particles_in_z, randomize_lr_wake_frequencies, &
    sr_longitudinal_wake_particle, sr_transverse_wake_particle, sr_z_long_wake, track1_lr_wake, &
    track1_sr_wake, zero_lr_wakes_in_lat

use parser_set_attribute_mod, only: parser_set_attribute

use photon_init_spline_mod, only: photon_read_spline

use ptc_map_with_radiation_mod, only: ptc_kill_map_with_radiation, ptc_read_map_with_radiation, &
    ptc_setup_map_with_radiation, ptc_track_map_with_radiation, ptc_write_map_with_radiation

use radiation_mod, only: radiation_map_setup, release_rad_int_cache, track1_radiation, &
    track1_radiation_center

use beam_file_io, only: read_beam_ascii, read_beam_file, write_ascii_beam_file, write_beam_file

use fixer_mod, only: set_active_fixer, transfer_fixer_params

use blender_interface_mod, only: skip_ele_blender, write_blender_ele, write_blender_lat_layout

use srdt_mod, only: srdt_calc, srdt_lsq_solution

use beam_mod, only: track1_beam, track1_bunch, track_beam, track_bunch

use twiss_and_track_mod, only: twiss_and_track, twiss_and_track_at_s


use, intrinsic :: iso_c_binding

implicit none

contains

subroutine fortran_ab_multipole_kick (a, b, n, ref_species, ele_orientation, coord, kx, ky, dk, &
    pole_type, scale) bind(c)

  use bmad_struct, only: coord_struct
  real(c_double) :: a  ! 0D_NOT_real
  real(c_double) :: b  ! 0D_NOT_real
  integer(c_int) :: n  ! 0D_NOT_integer
  integer(c_int) :: ref_species  ! 0D_NOT_integer
  integer(c_int) :: ele_orientation  ! 0D_NOT_integer
  type(c_ptr), value :: coord  ! 0D_NOT_type
  type(coord_struct), pointer :: f_coord
  real(c_double) :: kx  ! 0D_NOT_real
  real(c_double) :: ky  ! 0D_NOT_real
  type(array_descriptor_t), intent(in) :: dk
  real(rp) :: f_dk(2,2)
  real(c_double), pointer :: f_dk_ptr(:)
  integer(c_int), optional :: pole_type  ! 0D_NOT_integer
  real(c_double), optional :: scale  ! 0D_NOT_real
  call c_f_pointer(coord, f_coord)
  !! general array (2D_NOT_real) out
  if (c_associated(dk%data_ptr)) then
    call c_f_pointer(dk%data_ptr, f_dk_ptr, [product(dk%dims(1:dk%rank))])
    ! output-only
  else
    f_dk_ptr => null()
  endif
  call ab_multipole_kick(a, b, n, ref_species, ele_orientation, f_coord, kx, ky, f_dk, &
      pole_type, scale)

  ! out: f_dk 2D_NOT_real
  if (c_associated(dk%data_ptr)) f_dk_ptr = mat2vec(f_dk, product(dk%dims(1:dk%rank)))
end subroutine
subroutine fortran_ab_multipole_kicks (an, bn, ix_pole_max, ele, orbit, pole_type, scale, mat6, &
    make_matrix) bind(c)

  use bmad_struct, only: coord_struct, ele_struct
  type(array_descriptor_t), intent(in) :: an
  real(rp), pointer :: f_an(:)
  real(c_double), pointer :: f_an_ptr(:)
  type(array_descriptor_t), intent(in) :: bn
  real(rp), pointer :: f_bn(:)
  real(c_double), pointer :: f_bn_ptr(:)
  integer(c_int) :: ix_pole_max  ! 0D_NOT_integer
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  integer(c_int), optional :: pole_type  ! 0D_NOT_integer
  real(c_double), optional :: scale  ! 0D_NOT_real
  type(array_descriptor_t), intent(in) :: mat6
  real(rp) :: f_mat6(6,6)
  real(c_double), pointer :: f_mat6_ptr(:)
  logical(c_bool), optional :: make_matrix  ! 0D_NOT_logical
  logical, target :: f_make_matrix
  logical, pointer :: f_make_matrix_ptr
  !! general array (1D_NOT_real) in
  if (c_associated(an%data_ptr)) then
    call c_f_pointer(an%data_ptr, f_an_ptr, [an%dims(1)])
    f_an(0:) => f_an_ptr
  else
    f_an => null()
  endif
  !! general array (1D_NOT_real) in
  if (c_associated(bn%data_ptr)) then
    call c_f_pointer(bn%data_ptr, f_bn_ptr, [bn%dims(1)])
    f_bn(0:) => f_bn_ptr
  else
    f_bn => null()
  endif
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(orbit, f_orbit)
  !! general array (2D_NOT_real) inout
  if (c_associated(mat6%data_ptr)) then
    call c_f_pointer(mat6%data_ptr, f_mat6_ptr, [product(mat6%dims(1:mat6%rank))])
    call vec2mat(f_mat6_ptr, f_mat6)
  else
    f_mat6_ptr => null()
  endif
  call opt_logical_in(make_matrix, f_make_matrix, f_make_matrix_ptr)
  call ab_multipole_kicks(f_an(0:), f_bn(0:), ix_pole_max, f_ele, f_orbit, pole_type, scale, &
      f_mat6, f_make_matrix_ptr)

end subroutine
subroutine fortran_absolute_photon_position (e_orb, photon_orb) bind(c)

  use bmad_struct, only: coord_struct
  type(c_ptr), value :: e_orb  ! 0D_NOT_type
  type(coord_struct), pointer :: f_e_orb
  type(c_ptr), value :: photon_orb  ! 0D_NOT_type
  type(coord_struct), pointer :: f_photon_orb
  call c_f_pointer(e_orb, f_e_orb)
  call c_f_pointer(photon_orb, f_photon_orb)
  call absolute_photon_position(f_e_orb, f_photon_orb)

end subroutine
subroutine fortran_absolute_time_tracking (ele, is_abs_time) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  logical(c_bool) :: is_abs_time  ! 0D_NOT_logical
  call c_f_pointer(ele, f_ele)
  is_abs_time = absolute_time_tracking(f_ele)

end subroutine
subroutine fortran_ac_kicker_amp (ele, orbit, true_time, ac_amp) bind(c)

  use bmad_struct, only: coord_struct, ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  real(c_double), optional :: true_time  ! 0D_NOT_real
  real(c_double) :: ac_amp  ! 0D_NOT_real
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(orbit, f_orbit)
  ac_amp = ac_kicker_amp(f_ele, f_orbit, true_time)

end subroutine
subroutine fortran_action_to_xyz (ring, ix, J, X, err_flag) bind(c)

  use bmad_struct, only: lat_struct
  type(c_ptr), value :: ring  ! 0D_NOT_type
  type(lat_struct), pointer :: f_ring
  integer(c_int) :: ix  ! 0D_NOT_integer
  type(array_descriptor_t), intent(in) :: J
  real(rp) :: f_J(1:6)
  real(c_double), pointer :: f_J_ptr(:)
  type(array_descriptor_t), intent(in) :: X
  real(rp) :: f_X(1:6)
  real(c_double), pointer :: f_X_ptr(:)
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call c_f_pointer(ring, f_ring)
  !! general array (1D_NOT_real) in
  if (c_associated(J%data_ptr)) then
    call c_f_pointer(J%data_ptr, f_J_ptr, [J%dims(1)])
    f_J = f_J_ptr(:)
  else
    f_J_ptr => null()
  endif
  !! general array (1D_NOT_real) out
  if (c_associated(X%data_ptr)) then
    call c_f_pointer(X%data_ptr, f_X_ptr, [X%dims(1)])
    ! output-only
  else
    f_X_ptr => null()
  endif
  call action_to_xyz(f_ring, ix, f_J, f_X, f_err_flag)

  ! out: f_X 1D_NOT_real
  if (c_associated(X%data_ptr)) then
    call c_f_pointer(X%data_ptr, f_X_ptr, [X%dims(1)])
    f_X_ptr = f_X(:)
  endif
  err_flag = f_err_flag
end subroutine
subroutine fortran_add_lattice_control_structs (ele, n_add_slave, n_add_lord, &
    n_add_slave_field, n_add_lord_field, add_at_end) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  integer(c_int), optional :: n_add_slave  ! 0D_NOT_integer
  integer(c_int), optional :: n_add_lord  ! 0D_NOT_integer
  integer(c_int), optional :: n_add_slave_field  ! 0D_NOT_integer
  integer(c_int), optional :: n_add_lord_field  ! 0D_NOT_integer
  logical(c_bool), optional :: add_at_end  ! 0D_NOT_logical
  logical, target :: f_add_at_end
  logical, pointer :: f_add_at_end_ptr
  call c_f_pointer(ele, f_ele)
  call opt_logical_in(add_at_end, f_add_at_end, f_add_at_end_ptr)
  call add_lattice_control_structs(f_ele, n_add_slave, n_add_lord, n_add_slave_field, &
      n_add_lord_field, f_add_at_end_ptr)

end subroutine
subroutine fortran_add_ptc_layout_to_list (branch_ptc_info, layout_end) bind(c)

  use bmad_struct, only: ptc_branch1_struct
  use definition, only: layout
  type(c_ptr), value :: branch_ptc_info  ! 0D_NOT_type
  type(ptc_branch1_struct), pointer :: f_branch_ptc_info
  type(c_ptr), value :: layout_end  ! 0D_NOT_type
  type(layout), pointer :: f_layout_end
  call c_f_pointer(branch_ptc_info, f_branch_ptc_info)
  call c_f_pointer(layout_end, f_layout_end)
  call add_ptc_layout_to_list(f_branch_ptc_info, f_layout_end)

end subroutine
subroutine fortran_add_superimpose (lat, super_ele_in, ix_branch, err_flag, super_ele_out, &
    save_null_drift, create_jumbo_slave, ix_insert, mangle_slave_names, wrap) bind(c)

  use bmad_struct, only: ele_struct, lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  type(c_ptr), value :: super_ele_in  ! 0D_NOT_type
  type(ele_struct), pointer :: f_super_ele_in
  integer(c_int) :: ix_branch  ! 0D_NOT_integer
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  type(c_ptr) :: super_ele_out  ! 0D_PTR_type
  type(ele_struct), pointer :: f_super_ele_out
  logical(c_bool), optional :: save_null_drift  ! 0D_NOT_logical
  logical, target :: f_save_null_drift
  logical, pointer :: f_save_null_drift_ptr
  logical(c_bool), optional :: create_jumbo_slave  ! 0D_NOT_logical
  logical, target :: f_create_jumbo_slave
  logical, pointer :: f_create_jumbo_slave_ptr
  integer(c_int), optional :: ix_insert  ! 0D_NOT_integer
  logical(c_bool), optional :: mangle_slave_names  ! 0D_NOT_logical
  logical, target :: f_mangle_slave_names
  logical, pointer :: f_mangle_slave_names_ptr
  logical(c_bool), optional :: wrap  ! 0D_NOT_logical
  logical, target :: f_wrap
  logical, pointer :: f_wrap_ptr
  call c_f_pointer(lat, f_lat)
  call c_f_pointer(super_ele_in, f_super_ele_in)
  nullify(f_super_ele_out)
  if (c_associated(super_ele_out))   call c_f_pointer(super_ele_out, f_super_ele_out)
  call opt_logical_in(save_null_drift, f_save_null_drift, f_save_null_drift_ptr)
  call opt_logical_in(create_jumbo_slave, f_create_jumbo_slave, f_create_jumbo_slave_ptr)
  call opt_logical_in(mangle_slave_names, f_mangle_slave_names, f_mangle_slave_names_ptr)
  call opt_logical_in(wrap, f_wrap, f_wrap_ptr)
  call add_superimpose(f_lat, f_super_ele_in, ix_branch, f_err_flag, f_super_ele_out, &
      f_save_null_drift_ptr, f_create_jumbo_slave_ptr, ix_insert, f_mangle_slave_names_ptr, &
      f_wrap_ptr)

  err_flag = f_err_flag
  ! out: f_super_ele_out 0D_PTR_type
  super_ele_out = c_loc(f_super_ele_out)
end subroutine
subroutine fortran_add_this_multipass (lat, m_slaves, lord_in) bind(c)

  use bmad_struct, only: ele_struct, lat_ele_loc_struct, lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  type(array_descriptor_t), intent(in) :: m_slaves
  type(lat_ele_loc_struct), pointer :: f_m_slaves(:)
  type(lat_ele_loc_struct), pointer :: f_m_slaves_ptr(:)
  type(c_ptr), value :: lord_in  ! 0D_NOT_type
  type(ele_struct), pointer :: f_lord_in
  call c_f_pointer(lat, f_lat)
  !! type array (1D_NOT_type)
  if (c_associated(m_slaves%data_ptr)) then
    call c_f_pointer(m_slaves%data_ptr, f_m_slaves_ptr, [m_slaves%dims(1)])
    f_m_slaves => f_m_slaves_ptr
  else
    f_m_slaves => null()
  endif
  nullify(f_lord_in)
  if (c_associated(lord_in))   call c_f_pointer(lord_in, f_lord_in)
  call add_this_multipass(f_lat, f_m_slaves, f_lord_in)

end subroutine
subroutine fortran_add_this_name_to_list (ele, names, an_indexx, n_names, ix_match, &
    has_been_added, named_eles, name_in_list) bind(c)

  use bmad_struct, only: ele_pointer_struct, ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), intent(in), value :: names
  type(character_container_alloc), pointer :: f_names
  character(40), allocatable :: f_names_local(:)
  type(c_ptr), intent(in), value :: an_indexx
  type(integer_container_alloc), pointer :: f_an_indexx
  integer(c_int) :: n_names  ! 0D_NOT_integer
  integer(c_int) :: ix_match  ! 0D_NOT_integer
  logical(c_bool) :: has_been_added  ! 0D_NOT_logical
  logical :: f_has_been_added
  type(c_ptr), intent(in), value :: named_eles
  type(ele_pointer_struct_container_alloc), pointer :: f_named_eles
  character(kind=c_char), optional :: name_in_list(*)
  character(len=4096), target :: f_name_in_list
  character(len=4096), pointer :: f_name_in_list_call_ptr
  call c_f_pointer(ele, f_ele)
  nullify(f_names)
  if (c_associated(names))   call c_f_pointer(names, f_names)
  nullify(f_an_indexx)
  if (c_associated(an_indexx))   call c_f_pointer(an_indexx, f_an_indexx)
  f_has_been_added = has_been_added
  nullify(f_named_eles)
  if (c_associated(named_eles))   call c_f_pointer(named_eles, f_named_eles)
  call opt_str_in(name_in_list, f_name_in_list, f_name_in_list_call_ptr, .true.)
  call add_this_name_to_list(f_ele, f_names_local, f_an_indexx%data, n_names, ix_match, &
      f_has_been_added, f_named_eles%data, f_name_in_list_call_ptr)

  !! copy allocatable character result into container
  if (associated(f_names)) then
    if (allocated(f_names_local)) then
      if (allocated(f_names%data)) deallocate(f_names%data)
      allocate(f_names%data, source=f_names_local)
    endif
  endif
end subroutine
subroutine fortran_add_this_taylor_term (ele, i_out, coef, expn) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  integer(c_int) :: i_out  ! 0D_NOT_integer
  real(c_double) :: coef  ! 0D_NOT_real
  type(array_descriptor_t), intent(in) :: expn
  integer :: f_expn(6)
  integer(c_int), pointer :: f_expn_ptr(:)
  call c_f_pointer(ele, f_ele)
  !! general array (1D_NOT_integer) inout
  if (c_associated(expn%data_ptr)) then
    call c_f_pointer(expn%data_ptr, f_expn_ptr, [expn%dims(1)])
    f_expn = f_expn_ptr(:)
  else
    f_expn_ptr => null()
  endif
  call add_this_taylor_term(f_ele, i_out, coef, f_expn)

end subroutine
subroutine fortran_adjust_super_slave_names (lat, ix1_lord, ix2_lord, first_time) bind(c)

  use bmad_struct, only: lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  integer(c_int) :: ix1_lord  ! 0D_NOT_integer
  integer(c_int) :: ix2_lord  ! 0D_NOT_integer
  logical(c_bool), optional :: first_time  ! 0D_NOT_logical
  logical, target :: f_first_time
  logical, pointer :: f_first_time_ptr
  call c_f_pointer(lat, f_lat)
  call opt_logical_in(first_time, f_first_time, f_first_time_ptr)
  call adjust_super_slave_names(f_lat, ix1_lord, ix2_lord, f_first_time_ptr)

end subroutine
subroutine fortran_allocate_branch_array (lat, upper_bound) bind(c)

  use bmad_struct, only: lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  integer(c_int) :: upper_bound  ! 0D_NOT_integer
  call c_f_pointer(lat, f_lat)
  call allocate_branch_array(f_lat, upper_bound)

end subroutine
subroutine fortran_allocate_grid_field (g_field, n_gf) bind(c)

  use bmad_struct, only: grid_field_struct
  type(array_descriptor_t), intent(in) :: g_field
  type(grid_field_struct), pointer :: f_g_field(:)
  type(grid_field_struct), pointer :: f_g_field_ptr(:)
  integer(c_int) :: n_gf  ! 0D_NOT_integer
  !! type array (1D_PTR_type)
  if (c_associated(g_field%data_ptr)) then
    call c_f_pointer(g_field%data_ptr, f_g_field_ptr, [g_field%dims(1)])
    f_g_field => f_g_field_ptr
  else
    f_g_field => null()
  endif
  call allocate_grid_field(f_g_field, n_gf)

end subroutine
subroutine fortran_allocate_lat_ele_array (lat, upper_bound, ix_branch, do_ramper_slave_setup) &
    bind(c)

  use bmad_struct, only: lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  integer(c_int), optional :: upper_bound  ! 0D_NOT_integer
  integer(c_int), optional :: ix_branch  ! 0D_NOT_integer
  logical(c_bool), optional :: do_ramper_slave_setup  ! 0D_NOT_logical
  logical, target :: f_do_ramper_slave_setup
  logical, pointer :: f_do_ramper_slave_setup_ptr
  call c_f_pointer(lat, f_lat)
  call opt_logical_in(do_ramper_slave_setup, f_do_ramper_slave_setup, f_do_ramper_slave_setup_ptr)
  call allocate_lat_ele_array(f_lat, upper_bound, ix_branch, f_do_ramper_slave_setup_ptr)

end subroutine
subroutine fortran_allocate_plat (plat, n_ele_max) bind(c)

  use bmad_parser_struct, only: parser_lat_struct
  type(c_ptr), value :: plat  ! 0D_NOT_type
  type(parser_lat_struct), pointer :: f_plat
  integer(c_int) :: n_ele_max  ! 0D_NOT_integer
  call c_f_pointer(plat, f_plat)
  call allocate_plat(f_plat, n_ele_max)

end subroutine
subroutine fortran_angle_between_polars (polar1, polar2, angle) bind(c)

  use bmad_struct, only: spin_polar_struct
  type(c_ptr), value :: polar1  ! 0D_NOT_type
  type(spin_polar_struct), pointer :: f_polar1
  type(c_ptr), value :: polar2  ! 0D_NOT_type
  type(spin_polar_struct), pointer :: f_polar2
  real(c_double) :: angle  ! 0D_NOT_real
  call c_f_pointer(polar1, f_polar1)
  call c_f_pointer(polar2, f_polar2)
  angle = angle_between_polars(f_polar1, f_polar2)

end subroutine
subroutine fortran_angle_to_canonical_coords (orbit, coord_type) bind(c)

  use bmad_struct, only: coord_struct
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  character(kind=c_char), optional :: coord_type(*)
  character(len=4096), target :: f_coord_type
  character(len=4096), pointer :: f_coord_type_call_ptr
  call c_f_pointer(orbit, f_orbit)
  call opt_str_in(coord_type, f_coord_type, f_coord_type_call_ptr, .true.)
  call angle_to_canonical_coords(f_orbit, f_coord_type_call_ptr)

end subroutine
subroutine fortran_aperture_at_is_wall_transition (ele, is_wall_transition) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  logical(c_bool) :: is_wall_transition  ! 0D_NOT_logical
  call c_f_pointer(ele, f_ele)
  is_wall_transition = aperture_at_is_wall_transition(f_ele)

end subroutine
subroutine fortran_aperture_bookkeeper (ele) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  call c_f_pointer(ele, f_ele)
  call aperture_bookkeeper(f_ele)

end subroutine
subroutine fortran_apply_all_rampers (lat, err_flag) bind(c)

  use bmad_struct, only: lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call c_f_pointer(lat, f_lat)
  call apply_all_rampers(f_lat, f_err_flag)

  err_flag = f_err_flag
end subroutine
subroutine fortran_apply_element_edge_kick (orb, fringe_info, track_ele, param, track_spin, &
    mat6, make_matrix, rf_time, apply_sol_fringe) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, fringe_field_info_struct, lat_param_struct
  type(c_ptr), value :: orb  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orb
  type(c_ptr), value :: fringe_info  ! 0D_NOT_type
  type(fringe_field_info_struct), pointer :: f_fringe_info
  type(c_ptr), value :: track_ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_track_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  logical(c_bool) :: track_spin  ! 0D_NOT_logical
  logical :: f_track_spin
  type(array_descriptor_t), intent(in) :: mat6
  real(rp) :: f_mat6(6,6)
  real(c_double), pointer :: f_mat6_ptr(:)
  logical(c_bool), optional :: make_matrix  ! 0D_NOT_logical
  logical, target :: f_make_matrix
  logical, pointer :: f_make_matrix_ptr
  real(c_double), optional :: rf_time  ! 0D_NOT_real
  logical(c_bool), optional :: apply_sol_fringe  ! 0D_NOT_logical
  logical, target :: f_apply_sol_fringe
  logical, pointer :: f_apply_sol_fringe_ptr
  call c_f_pointer(orb, f_orb)
  call c_f_pointer(fringe_info, f_fringe_info)
  call c_f_pointer(track_ele, f_track_ele)
  call c_f_pointer(param, f_param)
  f_track_spin = track_spin
  !! general array (2D_NOT_real) inout
  if (c_associated(mat6%data_ptr)) then
    call c_f_pointer(mat6%data_ptr, f_mat6_ptr, [product(mat6%dims(1:mat6%rank))])
    call vec2mat(f_mat6_ptr, f_mat6)
  else
    f_mat6_ptr => null()
  endif
  call opt_logical_in(make_matrix, f_make_matrix, f_make_matrix_ptr)
  call opt_logical_in(apply_sol_fringe, f_apply_sol_fringe, f_apply_sol_fringe_ptr)
  call apply_element_edge_kick(f_orb, f_fringe_info, f_track_ele, f_param, f_track_spin, &
      f_mat6, f_make_matrix_ptr, rf_time, f_apply_sol_fringe_ptr)

end subroutine
subroutine fortran_apply_energy_kick (dE, orbit, ddE_dr, mat6, make_matrix) bind(c)

  use bmad_struct, only: coord_struct
  real(c_double) :: dE  ! 0D_NOT_real
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  type(array_descriptor_t), intent(in) :: ddE_dr
  real(rp) :: f_ddE_dr(2)
  real(c_double), pointer :: f_ddE_dr_ptr(:)
  type(array_descriptor_t), intent(in) :: mat6
  real(rp) :: f_mat6(6,6)
  real(c_double), pointer :: f_mat6_ptr(:)
  logical(c_bool), optional :: make_matrix  ! 0D_NOT_logical
  logical, target :: f_make_matrix
  logical, pointer :: f_make_matrix_ptr
  call c_f_pointer(orbit, f_orbit)
  !! general array (1D_NOT_real) in
  if (c_associated(ddE_dr%data_ptr)) then
    call c_f_pointer(ddE_dr%data_ptr, f_ddE_dr_ptr, [ddE_dr%dims(1)])
    f_ddE_dr = f_ddE_dr_ptr(:)
  else
    f_ddE_dr_ptr => null()
  endif
  !! general array (2D_NOT_real) inout
  if (c_associated(mat6%data_ptr)) then
    call c_f_pointer(mat6%data_ptr, f_mat6_ptr, [product(mat6%dims(1:mat6%rank))])
    call vec2mat(f_mat6_ptr, f_mat6)
  else
    f_mat6_ptr => null()
  endif
  call opt_logical_in(make_matrix, f_make_matrix, f_make_matrix_ptr)
  call apply_energy_kick(dE, f_orbit, f_ddE_dr, f_mat6, f_make_matrix_ptr)

end subroutine
subroutine fortran_apply_fft_3d_kicks (csr, particle) bind(c)

  use csr_and_space_charge_mod, only: csr_struct
  use bmad_struct, only: coord_struct
  type(c_ptr), value :: csr  ! 0D_NOT_type
  type(csr_struct), pointer :: f_csr
  type(array_descriptor_t), intent(in) :: particle
  type(coord_struct), pointer :: f_particle(:)
  type(coord_struct), pointer :: f_particle_ptr(:)
  call c_f_pointer(csr, f_csr)
  !! type array (1D_NOT_type)
  if (c_associated(particle%data_ptr)) then
    call c_f_pointer(particle%data_ptr, f_particle_ptr, [particle%dims(1)])
    f_particle => f_particle_ptr
  else
    f_particle => null()
  endif
  call apply_fft_3d_kicks(f_csr, f_particle)

end subroutine
subroutine fortran_apply_patch_to_ptc_fibre (ele) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  call c_f_pointer(ele, f_ele)
  call apply_patch_to_ptc_fibre(f_ele)

end subroutine
subroutine fortran_apply_rampers_to_slave (slave, err_flag) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: slave  ! 0D_NOT_type
  type(ele_struct), pointer :: f_slave
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call c_f_pointer(slave, f_slave)
  call apply_rampers_to_slave(f_slave, f_err_flag)

  err_flag = f_err_flag
end subroutine
subroutine fortran_array_re_str (arr, parens_in, str_out) bind(c)

  type(array_descriptor_t), intent(in) :: arr
  real(rp), pointer :: f_arr(:)
  real(c_double), pointer :: f_arr_ptr(:)
  character(kind=c_char), optional :: parens_in(*)
  character(len=4096), target :: f_parens_in
  character(len=4096), pointer :: f_parens_in_call_ptr
  character(kind=c_char) :: str_out(*)
  character(len=4096), target :: f_str_out
  !! general array (1D_NOT_real) inout
  if (c_associated(arr%data_ptr)) then
    call c_f_pointer(arr%data_ptr, f_arr_ptr, [arr%dims(1)])
    f_arr => f_arr_ptr
  else
    f_arr => null()
  endif
  call opt_str_in(parens_in, f_parens_in, f_parens_in_call_ptr, .true.)
  f_str_out = array_re_str(f_arr, f_parens_in_call_ptr)

  call to_c_str(f_str_out, str_out)
end subroutine
subroutine fortran_astra_max_field_reference (pt0, ele, field_value) bind(c)

  use bmad_struct, only: ele_struct, grid_field_pt1_struct
  type(c_ptr), value :: pt0  ! 0D_NOT_type
  type(grid_field_pt1_struct), pointer :: f_pt0
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  real(c_double) :: field_value  ! 0D_NOT_real
  call c_f_pointer(pt0, f_pt0)
  call c_f_pointer(ele, f_ele)
  field_value = astra_max_field_reference(f_pt0, f_ele)

end subroutine
subroutine fortran_at_this_ele_end (now_at, where_at, is_at_this_end) bind(c)

  integer(c_int) :: now_at  ! 0D_NOT_integer
  integer(c_int) :: where_at  ! 0D_NOT_integer
  logical(c_bool) :: is_at_this_end  ! 0D_NOT_logical
  is_at_this_end = at_this_ele_end(now_at, where_at)

end subroutine
subroutine fortran_attribute_bookkeeper (ele, force_bookkeeping) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  logical(c_bool), optional :: force_bookkeeping  ! 0D_NOT_logical
  logical, target :: f_force_bookkeeping
  logical, pointer :: f_force_bookkeeping_ptr
  call c_f_pointer(ele, f_ele)
  call opt_logical_in(force_bookkeeping, f_force_bookkeeping, f_force_bookkeeping_ptr)
  call attribute_bookkeeper(f_ele, f_force_bookkeeping_ptr)

end subroutine
subroutine fortran_attribute_free1 (ix_ele, attrib_name, lat, err_print_flag, except_overlay, &
    dependent_attribs_free, why_not_free, free) bind(c)

  use bmad_struct, only: lat_struct
  integer(c_int) :: ix_ele  ! 0D_NOT_integer
  character(kind=c_char) :: attrib_name(*)
  character(len=4096), target :: f_attrib_name
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  logical(c_bool), optional :: err_print_flag  ! 0D_NOT_logical
  logical, target :: f_err_print_flag
  logical, pointer :: f_err_print_flag_ptr
  logical(c_bool), optional :: except_overlay  ! 0D_NOT_logical
  logical, target :: f_except_overlay
  logical, pointer :: f_except_overlay_ptr
  logical(c_bool), optional :: dependent_attribs_free  ! 0D_NOT_logical
  logical, target :: f_dependent_attribs_free
  logical, pointer :: f_dependent_attribs_free_ptr
  integer(c_int) :: why_not_free  ! 0D_NOT_integer
  logical(c_bool) :: free  ! 0D_NOT_logical
  call to_f_str(attrib_name, f_attrib_name)
  call c_f_pointer(lat, f_lat)
  call opt_logical_in(err_print_flag, f_err_print_flag, f_err_print_flag_ptr)
  call opt_logical_in(except_overlay, f_except_overlay, f_except_overlay_ptr)
  call opt_logical_in(dependent_attribs_free, f_dependent_attribs_free, f_dependent_attribs_free_ptr)
  free = attribute_free(ix_ele, f_attrib_name, f_lat, f_err_print_flag_ptr, &
      f_except_overlay_ptr, f_dependent_attribs_free_ptr, why_not_free)

end subroutine
subroutine fortran_attribute_free2 (ele, attrib_name, err_print_flag, except_overlay, &
    dependent_attribs_free, why_not_free, ix_attrib, free) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  character(kind=c_char) :: attrib_name(*)
  character(len=4096), target :: f_attrib_name
  logical(c_bool), optional :: err_print_flag  ! 0D_NOT_logical
  logical, target :: f_err_print_flag
  logical, pointer :: f_err_print_flag_ptr
  logical(c_bool), optional :: except_overlay  ! 0D_NOT_logical
  logical, target :: f_except_overlay
  logical, pointer :: f_except_overlay_ptr
  logical(c_bool), optional :: dependent_attribs_free  ! 0D_NOT_logical
  logical, target :: f_dependent_attribs_free
  logical, pointer :: f_dependent_attribs_free_ptr
  integer(c_int) :: why_not_free  ! 0D_NOT_integer
  integer(c_int), optional :: ix_attrib  ! 0D_NOT_integer
  logical(c_bool) :: free  ! 0D_NOT_logical
  call c_f_pointer(ele, f_ele)
  call to_f_str(attrib_name, f_attrib_name)
  call opt_logical_in(err_print_flag, f_err_print_flag, f_err_print_flag_ptr)
  call opt_logical_in(except_overlay, f_except_overlay, f_except_overlay_ptr)
  call opt_logical_in(dependent_attribs_free, f_dependent_attribs_free, f_dependent_attribs_free_ptr)
  free = attribute_free(f_ele, f_attrib_name, f_err_print_flag_ptr, f_except_overlay_ptr, &
      f_dependent_attribs_free_ptr, why_not_free, ix_attrib)

end subroutine
subroutine fortran_attribute_free3 (ix_ele, ix_branch, attrib_name, lat, err_print_flag, &
    except_overlay, dependent_attribs_free, why_not_free, free) bind(c)

  use bmad_struct, only: lat_struct
  integer(c_int) :: ix_ele  ! 0D_NOT_integer
  integer(c_int) :: ix_branch  ! 0D_NOT_integer
  character(kind=c_char) :: attrib_name(*)
  character(len=4096), target :: f_attrib_name
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  logical(c_bool), optional :: err_print_flag  ! 0D_NOT_logical
  logical, target :: f_err_print_flag
  logical, pointer :: f_err_print_flag_ptr
  logical(c_bool), optional :: except_overlay  ! 0D_NOT_logical
  logical, target :: f_except_overlay
  logical, pointer :: f_except_overlay_ptr
  logical(c_bool), optional :: dependent_attribs_free  ! 0D_NOT_logical
  logical, target :: f_dependent_attribs_free
  logical, pointer :: f_dependent_attribs_free_ptr
  integer(c_int) :: why_not_free  ! 0D_NOT_integer
  logical(c_bool) :: free  ! 0D_NOT_logical
  call to_f_str(attrib_name, f_attrib_name)
  call c_f_pointer(lat, f_lat)
  call opt_logical_in(err_print_flag, f_err_print_flag, f_err_print_flag_ptr)
  call opt_logical_in(except_overlay, f_except_overlay, f_except_overlay_ptr)
  call opt_logical_in(dependent_attribs_free, f_dependent_attribs_free, f_dependent_attribs_free_ptr)
  free = attribute_free(ix_ele, ix_branch, f_attrib_name, f_lat, f_err_print_flag_ptr, &
      f_except_overlay_ptr, f_dependent_attribs_free_ptr, why_not_free)

end subroutine
subroutine fortran_attribute_index1 (ele, name, full_name, can_abbreviate, print_error, &
    attrib_index) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  character(kind=c_char) :: name(*)
  character(len=4096), target :: f_name
  character(kind=c_char), optional :: full_name(*)
  character(len=4096), target :: f_full_name
  character(len=4096), pointer :: f_full_name_call_ptr
  logical(c_bool), optional :: can_abbreviate  ! 0D_NOT_logical
  logical, target :: f_can_abbreviate
  logical, pointer :: f_can_abbreviate_ptr
  logical(c_bool), optional :: print_error  ! 0D_NOT_logical
  logical, target :: f_print_error
  logical, pointer :: f_print_error_ptr
  integer(c_int) :: attrib_index  ! 0D_NOT_integer
  call c_f_pointer(ele, f_ele)
  call to_f_str(name, f_name)
  call opt_str_in(full_name, f_full_name, f_full_name_call_ptr, .false.)
  call opt_logical_in(can_abbreviate, f_can_abbreviate, f_can_abbreviate_ptr)
  call opt_logical_in(print_error, f_print_error, f_print_error_ptr)
  attrib_index = attribute_index(f_ele, f_name, f_full_name_call_ptr, f_can_abbreviate_ptr, &
      f_print_error_ptr)

  if (present(full_name)) call to_c_str(f_full_name, full_name)
end subroutine
subroutine fortran_attribute_index2 (key, name, full_name, can_abbreviate, print_error, &
    attrib_index) bind(c)

  integer(c_int) :: key  ! 0D_NOT_integer
  character(kind=c_char) :: name(*)
  character(len=4096), target :: f_name
  character(kind=c_char), optional :: full_name(*)
  character(len=4096), target :: f_full_name
  character(len=4096), pointer :: f_full_name_call_ptr
  logical(c_bool), optional :: can_abbreviate  ! 0D_NOT_logical
  logical, target :: f_can_abbreviate
  logical, pointer :: f_can_abbreviate_ptr
  logical(c_bool), optional :: print_error  ! 0D_NOT_logical
  logical, target :: f_print_error
  logical, pointer :: f_print_error_ptr
  integer(c_int) :: attrib_index  ! 0D_NOT_integer
  call to_f_str(name, f_name)
  call opt_str_in(full_name, f_full_name, f_full_name_call_ptr, .false.)
  call opt_logical_in(can_abbreviate, f_can_abbreviate, f_can_abbreviate_ptr)
  call opt_logical_in(print_error, f_print_error, f_print_error_ptr)
  attrib_index = attribute_index(key, f_name, f_full_name_call_ptr, f_can_abbreviate_ptr, &
      f_print_error_ptr)

  if (present(full_name)) call to_c_str(f_full_name, full_name)
end subroutine
subroutine fortran_attribute_info (ele, ix_att, attrib_info) bind(c)

  use bmad_struct, only: ele_struct
  use attribute_mod, only: ele_attribute_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  integer(c_int) :: ix_att  ! 0D_NOT_integer
  type(c_ptr), value :: attrib_info  ! 0D_NOT_type
  type(ele_attribute_struct), pointer :: f_attrib_info
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(attrib_info, f_attrib_info)
  f_attrib_info = attribute_info(f_ele, ix_att)

end subroutine
subroutine fortran_attribute_name1 (key, ix_att, show_private, attrib_name) bind(c)

  integer(c_int) :: key  ! 0D_NOT_integer
  integer(c_int) :: ix_att  ! 0D_NOT_integer
  logical(c_bool), optional :: show_private  ! 0D_NOT_logical
  logical, target :: f_show_private
  logical, pointer :: f_show_private_ptr
  character(kind=c_char) :: attrib_name(*)
  character(len=4096), target :: f_attrib_name
  call opt_logical_in(show_private, f_show_private, f_show_private_ptr)
  f_attrib_name = attribute_name(key, ix_att, f_show_private_ptr)

  call to_c_str(f_attrib_name, attrib_name)
end subroutine
subroutine fortran_attribute_name2 (ele, ix_att, show_private, attrib_name) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  integer(c_int) :: ix_att  ! 0D_NOT_integer
  logical(c_bool), optional :: show_private  ! 0D_NOT_logical
  logical, target :: f_show_private
  logical, pointer :: f_show_private_ptr
  character(kind=c_char) :: attrib_name(*)
  character(len=4096), target :: f_attrib_name
  call c_f_pointer(ele, f_ele)
  call opt_logical_in(show_private, f_show_private, f_show_private_ptr)
  f_attrib_name = attribute_name(f_ele, ix_att, f_show_private_ptr)

  call to_c_str(f_attrib_name, attrib_name)
end subroutine
subroutine fortran_attribute_set_bookkeeping (ele, attrib_name, err_flag, attrib_ptr) bind(c)

  use bmad_struct, only: ele_struct
  use sim_utils_struct, only: all_pointer_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  character(kind=c_char) :: attrib_name(*)
  character(len=4096), target :: f_attrib_name
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  type(c_ptr), value :: attrib_ptr  ! 0D_NOT_type
  type(all_pointer_struct), pointer :: f_attrib_ptr
  call c_f_pointer(ele, f_ele)
  call to_f_str(attrib_name, f_attrib_name)
  f_err_flag = err_flag
  nullify(f_attrib_ptr)
  if (c_associated(attrib_ptr))   call c_f_pointer(attrib_ptr, f_attrib_ptr)
  call attribute_set_bookkeeping(f_ele, f_attrib_name, f_err_flag, f_attrib_ptr)

end subroutine
subroutine fortran_attribute_type (attrib_name, ele, attrib_type) bind(c)

  use bmad_struct, only: ele_struct
  character(kind=c_char) :: attrib_name(*)
  character(len=4096), target :: f_attrib_name
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  integer(c_int) :: attrib_type  ! 0D_NOT_integer
  call to_f_str(attrib_name, f_attrib_name)
  nullify(f_ele)
  if (c_associated(ele))   call c_f_pointer(ele, f_ele)
  attrib_type = attribute_type(f_attrib_name, f_ele)

end subroutine
subroutine fortran_attribute_units (attrib_name, unrecognized_units, attrib_units) bind(c)

  character(kind=c_char) :: attrib_name(*)
  character(len=4096), target :: f_attrib_name
  character(kind=c_char), optional :: unrecognized_units(*)
  character(len=4096), target :: f_unrecognized_units
  character(len=4096), pointer :: f_unrecognized_units_call_ptr
  character(kind=c_char) :: attrib_units(*)
  character(len=4096), target :: f_attrib_units
  call to_f_str(attrib_name, f_attrib_name)
  call opt_str_in(unrecognized_units, f_unrecognized_units, f_unrecognized_units_call_ptr, .true.)
  f_attrib_units = attribute_units(f_attrib_name, f_unrecognized_units_call_ptr)

  call to_c_str(f_attrib_units, attrib_units)
end subroutine
subroutine fortran_autoscale_phase_and_amp (ele, param, err_flag, scale_phase, scale_amp, &
    call_bookkeeper) bind(c)

  use bmad_struct, only: ele_struct, lat_param_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  logical(c_bool), optional :: scale_phase  ! 0D_NOT_logical
  logical, target :: f_scale_phase
  logical, pointer :: f_scale_phase_ptr
  logical(c_bool), optional :: scale_amp  ! 0D_NOT_logical
  logical, target :: f_scale_amp
  logical, pointer :: f_scale_amp_ptr
  logical(c_bool), optional :: call_bookkeeper  ! 0D_NOT_logical
  logical, target :: f_call_bookkeeper
  logical, pointer :: f_call_bookkeeper_ptr
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  call opt_logical_in(scale_phase, f_scale_phase, f_scale_phase_ptr)
  call opt_logical_in(scale_amp, f_scale_amp, f_scale_amp_ptr)
  call opt_logical_in(call_bookkeeper, f_call_bookkeeper, f_call_bookkeeper_ptr)
  call autoscale_phase_and_amp(f_ele, f_param, f_err_flag, f_scale_phase_ptr, f_scale_amp_ptr, &
      f_call_bookkeeper_ptr)

  err_flag = f_err_flag
end subroutine
subroutine fortran_average_twiss (frac1, twiss1, twiss2, ave_twiss) bind(c)

  use bmad_struct, only: twiss_struct
  real(c_double) :: frac1  ! 0D_NOT_real
  type(c_ptr), value :: twiss1  ! 0D_NOT_type
  type(twiss_struct), pointer :: f_twiss1
  type(c_ptr), value :: twiss2  ! 0D_NOT_type
  type(twiss_struct), pointer :: f_twiss2
  type(c_ptr), value :: ave_twiss  ! 0D_NOT_type
  type(twiss_struct), pointer :: f_ave_twiss
  call c_f_pointer(twiss1, f_twiss1)
  call c_f_pointer(twiss2, f_twiss2)
  call c_f_pointer(ave_twiss, f_ave_twiss)
  f_ave_twiss = average_twiss(frac1, f_twiss1, f_twiss2)

end subroutine
subroutine fortran_bane1 (ele, coulomb_log, rates, lambda) bind(c)

  use bmad_struct, only: ele_struct
  use ibs_rates_mod, only: ibs_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  real(c_double) :: coulomb_log  ! 0D_NOT_real
  type(c_ptr), value :: rates  ! 0D_NOT_type
  type(ibs_struct), pointer :: f_rates
  real(c_double) :: lambda  ! 0D_NOT_real
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(rates, f_rates)
  call bane1(f_ele, coulomb_log, f_rates, lambda)

end subroutine
subroutine fortran_bbi_kick (x, y, sigma, nk, dnk, linear_kick) bind(c)

  real(c_double) :: x  ! 0D_NOT_real
  real(c_double) :: y  ! 0D_NOT_real
  type(array_descriptor_t), intent(in) :: sigma
  real(rp) :: f_sigma(2)
  real(c_double), pointer :: f_sigma_ptr(:)
  type(array_descriptor_t), intent(in) :: nk
  real(rp) :: f_nk(2)
  real(c_double), pointer :: f_nk_ptr(:)
  type(array_descriptor_t), intent(in) :: dnk
  real(rp) :: f_dnk(2,2)
  real(c_double), pointer :: f_dnk_ptr(:)
  logical(c_bool), optional :: linear_kick  ! 0D_NOT_logical
  logical, target :: f_linear_kick
  logical, pointer :: f_linear_kick_ptr
  !! general array (1D_NOT_real) in
  if (c_associated(sigma%data_ptr)) then
    call c_f_pointer(sigma%data_ptr, f_sigma_ptr, [sigma%dims(1)])
    f_sigma = f_sigma_ptr(:)
  else
    f_sigma_ptr => null()
  endif
  !! general array (1D_NOT_real) out
  if (c_associated(nk%data_ptr)) then
    call c_f_pointer(nk%data_ptr, f_nk_ptr, [nk%dims(1)])
    ! output-only
  else
    f_nk_ptr => null()
  endif
  !! general array (2D_NOT_real) out
  if (c_associated(dnk%data_ptr)) then
    call c_f_pointer(dnk%data_ptr, f_dnk_ptr, [product(dnk%dims(1:dnk%rank))])
    ! output-only
  else
    f_dnk_ptr => null()
  endif
  call opt_logical_in(linear_kick, f_linear_kick, f_linear_kick_ptr)
  call bbi_kick(x, y, f_sigma, f_nk, f_dnk, f_linear_kick_ptr)

  ! out: f_nk 1D_NOT_real
  if (c_associated(nk%data_ptr)) then
    call c_f_pointer(nk%data_ptr, f_nk_ptr, [nk%dims(1)])
    f_nk_ptr = f_nk(:)
  endif
  ! out: f_dnk 2D_NOT_real
  if (c_associated(dnk%data_ptr)) f_dnk_ptr = mat2vec(f_dnk, product(dnk%dims(1:dnk%rank)))
end subroutine
subroutine fortran_bbi_slice_calc (ele, n_slice, z_slice) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  integer(c_int) :: n_slice  ! 0D_NOT_integer
  type(array_descriptor_t), intent(in) :: z_slice
  real(rp), pointer :: f_z_slice(:)
  real(c_double), pointer :: f_z_slice_ptr(:)
  call c_f_pointer(ele, f_ele)
  !! general array (1D_NOT_real) inout
  if (c_associated(z_slice%data_ptr)) then
    call c_f_pointer(z_slice%data_ptr, f_z_slice_ptr, [z_slice%dims(1)])
    f_z_slice => f_z_slice_ptr
  else
    f_z_slice => null()
  endif
  call bbi_slice_calc(f_ele, n_slice, f_z_slice)

end subroutine
subroutine fortran_beam_envelope_ibs (sigma_mat, ibs_mat, tail_cut, tau, energy, n_part, &
    species) bind(c)

  type(array_descriptor_t), intent(in) :: sigma_mat
  real(rp) :: f_sigma_mat(6,6)
  real(c_double), pointer :: f_sigma_mat_ptr(:)
  type(array_descriptor_t), intent(in) :: ibs_mat
  real(rp) :: f_ibs_mat(6,6)
  real(c_double), pointer :: f_ibs_mat_ptr(:)
  logical(c_bool) :: tail_cut  ! 0D_NOT_logical
  logical :: f_tail_cut
  real(c_double) :: tau  ! 0D_NOT_real
  real(c_double) :: energy  ! 0D_NOT_real
  real(c_double) :: n_part  ! 0D_NOT_real
  integer(c_int) :: species  ! 0D_NOT_integer
  !! general array (2D_NOT_real) in
  if (c_associated(sigma_mat%data_ptr)) then
    call c_f_pointer(sigma_mat%data_ptr, f_sigma_mat_ptr, [product(sigma_mat%dims(1:sigma_mat%rank))])
    call vec2mat(f_sigma_mat_ptr, f_sigma_mat)
  else
    f_sigma_mat_ptr => null()
  endif
  !! general array (2D_NOT_real) out
  if (c_associated(ibs_mat%data_ptr)) then
    call c_f_pointer(ibs_mat%data_ptr, f_ibs_mat_ptr, [product(ibs_mat%dims(1:ibs_mat%rank))])
    ! output-only
  else
    f_ibs_mat_ptr => null()
  endif
  f_tail_cut = tail_cut
  call beam_envelope_ibs(f_sigma_mat, f_ibs_mat, f_tail_cut, tau, energy, n_part, species)

  ! out: f_ibs_mat 2D_NOT_real
  if (c_associated(ibs_mat%data_ptr)) f_ibs_mat_ptr = mat2vec(f_ibs_mat, product(ibs_mat%dims(1:ibs_mat%rank)))
end subroutine
subroutine fortran_beam_equal_beam (beam1, beam2) bind(c)

  use bmad_struct, only: beam_struct
  type(c_ptr), value :: beam1  ! 0D_NOT_type
  type(beam_struct), pointer :: f_beam1
  type(c_ptr), value :: beam2  ! 0D_NOT_type
  type(beam_struct), pointer :: f_beam2
  call c_f_pointer(beam1, f_beam1)
  call c_f_pointer(beam2, f_beam2)
  call beam_equal_beam(f_beam1, f_beam2)

end subroutine
subroutine fortran_beam_init_setup (beam_init_in, ele, species, modes, err_flag, beam_init_set) &
    bind(c)

  use bmad_struct, only: beam_init_struct, ele_struct, normal_modes_struct
  type(c_ptr), value :: beam_init_in  ! 0D_NOT_type
  type(beam_init_struct), pointer :: f_beam_init_in
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  integer(c_int) :: species  ! 0D_NOT_integer
  type(c_ptr), value :: modes  ! 0D_NOT_type
  type(normal_modes_struct), pointer :: f_modes
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  type(c_ptr), value :: beam_init_set  ! 0D_NOT_type
  type(beam_init_struct), pointer :: f_beam_init_set
  call c_f_pointer(beam_init_in, f_beam_init_in)
  call c_f_pointer(ele, f_ele)
  nullify(f_modes)
  if (c_associated(modes))   call c_f_pointer(modes, f_modes)
  call c_f_pointer(beam_init_set, f_beam_init_set)
  f_beam_init_set = beam_init_setup(f_beam_init_in, f_ele, species, f_modes, f_err_flag)

  err_flag = f_err_flag
end subroutine
subroutine fortran_beam_tilts (S, angle_xy, angle_xz, angle_yz, angle_xpz, angle_ypz) bind(c)

  type(array_descriptor_t), intent(in) :: S
  real(rp) :: f_S(6,6)
  real(c_double), pointer :: f_S_ptr(:)
  real(c_double) :: angle_xy  ! 0D_NOT_real
  real(c_double) :: angle_xz  ! 0D_NOT_real
  real(c_double) :: angle_yz  ! 0D_NOT_real
  real(c_double) :: angle_xpz  ! 0D_NOT_real
  real(c_double) :: angle_ypz  ! 0D_NOT_real
  !! general array (2D_NOT_real) in
  if (c_associated(S%data_ptr)) then
    call c_f_pointer(S%data_ptr, f_S_ptr, [product(S%dims(1:S%rank))])
    call vec2mat(f_S_ptr, f_S)
  else
    f_S_ptr => null()
  endif
  call beam_tilts(f_S, angle_xy, angle_xz, angle_yz, angle_xpz, angle_ypz)

end subroutine
subroutine fortran_beambeam_fibre_setup (ele, ptc_fibre) bind(c)

  use bmad_struct, only: ele_struct
  use definition, only: fibre
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: ptc_fibre  ! 0D_NOT_type
  type(fibre), pointer :: f_ptc_fibre
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(ptc_fibre, f_ptc_fibre)
  call beambeam_fibre_setup(f_ele, f_ptc_fibre)

end subroutine
subroutine fortran_bend_edge_kick (ele, param, particle_at, orb, mat6, make_matrix, track_spin) &
    bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  integer(c_int) :: particle_at  ! 0D_NOT_integer
  type(c_ptr), value :: orb  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orb
  type(array_descriptor_t), intent(in) :: mat6
  real(rp) :: f_mat6(6,6)
  real(c_double), pointer :: f_mat6_ptr(:)
  logical(c_bool), optional :: make_matrix  ! 0D_NOT_logical
  logical, target :: f_make_matrix
  logical, pointer :: f_make_matrix_ptr
  logical(c_bool), optional :: track_spin  ! 0D_NOT_logical
  logical, target :: f_track_spin
  logical, pointer :: f_track_spin_ptr
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  call c_f_pointer(orb, f_orb)
  !! general array (2D_NOT_real) inout
  if (c_associated(mat6%data_ptr)) then
    call c_f_pointer(mat6%data_ptr, f_mat6_ptr, [product(mat6%dims(1:mat6%rank))])
    call vec2mat(f_mat6_ptr, f_mat6)
  else
    f_mat6_ptr => null()
  endif
  call opt_logical_in(make_matrix, f_make_matrix, f_make_matrix_ptr)
  call opt_logical_in(track_spin, f_track_spin, f_track_spin_ptr)
  call bend_edge_kick(f_ele, f_param, particle_at, f_orb, f_mat6, f_make_matrix_ptr, &
      f_track_spin_ptr)

end subroutine
subroutine fortran_bend_exact_multipole_field (ele, param, orbit, local_ref_frame, field, &
    calc_dfield, calc_potential) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, em_field_struct, lat_param_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  logical(c_bool) :: local_ref_frame  ! 0D_NOT_logical
  logical :: f_local_ref_frame
  type(c_ptr), value :: field  ! 0D_NOT_type
  type(em_field_struct), pointer :: f_field
  logical(c_bool), optional :: calc_dfield  ! 0D_NOT_logical
  logical, target :: f_calc_dfield
  logical, pointer :: f_calc_dfield_ptr
  logical(c_bool), optional :: calc_potential  ! 0D_NOT_logical
  logical, target :: f_calc_potential
  logical, pointer :: f_calc_potential_ptr
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  call c_f_pointer(orbit, f_orbit)
  f_local_ref_frame = local_ref_frame
  call c_f_pointer(field, f_field)
  call opt_logical_in(calc_dfield, f_calc_dfield, f_calc_dfield_ptr)
  call opt_logical_in(calc_potential, f_calc_potential, f_calc_potential_ptr)
  call bend_exact_multipole_field(f_ele, f_param, f_orbit, f_local_ref_frame, f_field, &
      f_calc_dfield_ptr, f_calc_potential_ptr)

end subroutine
subroutine fortran_bend_length_has_been_set (ele, is_set) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  logical(c_bool) :: is_set  ! 0D_NOT_logical
  call c_f_pointer(ele, f_ele)
  is_set = bend_length_has_been_set(f_ele)

end subroutine
subroutine fortran_bend_photon_e_rel_init (r_in, E_rel) bind(c)

  real(c_double), optional :: r_in  ! 0D_NOT_real
  real(c_double) :: E_rel  ! 0D_NOT_real
  E_rel = bend_photon_e_rel_init(r_in)

end subroutine
subroutine fortran_bend_photon_energy_integ_prob (E_photon, g_bend, gamma, integ_prob) bind(c)

  real(c_double) :: E_photon  ! 0D_NOT_real
  real(c_double) :: g_bend  ! 0D_NOT_real
  real(c_double) :: gamma  ! 0D_NOT_real
  real(c_double) :: integ_prob  ! 0D_NOT_real
  integ_prob = bend_photon_energy_integ_prob(E_photon, g_bend, gamma)

end subroutine
subroutine fortran_bend_photon_energy_normalized_probability (E_rel, prob) bind(c)

  real(c_double) :: E_rel  ! 0D_NOT_real
  real(c_double) :: prob  ! 0D_NOT_real
  prob = bend_photon_energy_normalized_probability(E_rel)

end subroutine
subroutine fortran_bend_photon_init (g_bend_x, g_bend_y, gamma, orbit, E_min, E_max, &
    E_integ_prob, vert_angle_min, vert_angle_max, vert_angle_symmetric, emit_probability) &
    bind(c)

  use bmad_struct, only: coord_struct
  real(c_double) :: g_bend_x  ! 0D_NOT_real
  real(c_double) :: g_bend_y  ! 0D_NOT_real
  real(c_double) :: gamma  ! 0D_NOT_real
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  real(c_double), optional :: E_min  ! 0D_NOT_real
  real(c_double), optional :: E_max  ! 0D_NOT_real
  real(c_double), optional :: E_integ_prob  ! 0D_NOT_real
  real(c_double), optional :: vert_angle_min  ! 0D_NOT_real
  real(c_double), optional :: vert_angle_max  ! 0D_NOT_real
  logical(c_bool), optional :: vert_angle_symmetric  ! 0D_NOT_logical
  logical, target :: f_vert_angle_symmetric
  logical, pointer :: f_vert_angle_symmetric_ptr
  real(c_double), optional :: emit_probability  ! 0D_NOT_real
  call c_f_pointer(orbit, f_orbit)
  call opt_logical_in(vert_angle_symmetric, f_vert_angle_symmetric, f_vert_angle_symmetric_ptr)
  call bend_photon_init(g_bend_x, g_bend_y, gamma, f_orbit, E_min, E_max, E_integ_prob, &
      vert_angle_min, vert_angle_max, f_vert_angle_symmetric_ptr, emit_probability)

end subroutine
subroutine fortran_bend_photon_polarization_init (g_bend_x, g_bend_y, E_rel, gamma_phi, orbit) &
    bind(c)

  use bmad_struct, only: coord_struct
  real(c_double) :: g_bend_x  ! 0D_NOT_real
  real(c_double) :: g_bend_y  ! 0D_NOT_real
  real(c_double) :: E_rel  ! 0D_NOT_real
  real(c_double) :: gamma_phi  ! 0D_NOT_real
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  call c_f_pointer(orbit, f_orbit)
  call bend_photon_polarization_init(g_bend_x, g_bend_y, E_rel, gamma_phi, f_orbit)

end subroutine
subroutine fortran_bend_photon_vert_angle_init (E_rel, gamma, r_in, invert, phi) bind(c)

  real(c_double) :: E_rel  ! 0D_NOT_real
  real(c_double) :: gamma  ! 0D_NOT_real
  real(c_double), optional :: r_in  ! 0D_NOT_real
  logical(c_bool), optional :: invert  ! 0D_NOT_logical
  logical, target :: f_invert
  logical, pointer :: f_invert_ptr
  real(c_double) :: phi  ! 0D_NOT_real
  call opt_logical_in(invert, f_invert, f_invert_ptr)
  phi = bend_photon_vert_angle_init(E_rel, gamma, r_in, f_invert_ptr)

end subroutine
subroutine fortran_bend_shift (position1, g, delta_s, w_mat, ref_tilt, position2) bind(c)

  use bmad_struct, only: floor_position_struct
  type(c_ptr), value :: position1  ! 0D_NOT_type
  type(floor_position_struct), pointer :: f_position1
  real(c_double) :: g  ! 0D_NOT_real
  real(c_double) :: delta_s  ! 0D_NOT_real
  type(array_descriptor_t), intent(in) :: w_mat
  real(rp) :: f_w_mat(3,3)
  real(c_double), pointer :: f_w_mat_ptr(:)
  real(c_double), optional :: ref_tilt  ! 0D_NOT_real
  type(c_ptr), value :: position2  ! 0D_NOT_type
  type(floor_position_struct), pointer :: f_position2
  call c_f_pointer(position1, f_position1)
  !! general array (2D_NOT_real) out
  if (c_associated(w_mat%data_ptr)) then
    call c_f_pointer(w_mat%data_ptr, f_w_mat_ptr, [product(w_mat%dims(1:w_mat%rank))])
    ! output-only
  else
    f_w_mat_ptr => null()
  endif
  call c_f_pointer(position2, f_position2)
  f_position2 = bend_shift(f_position1, g, delta_s, f_w_mat, ref_tilt)

  ! out: f_w_mat 2D_NOT_real
  if (c_associated(w_mat%data_ptr)) f_w_mat_ptr = mat2vec(f_w_mat, product(w_mat%dims(1:w_mat%rank)))
end subroutine
subroutine fortran_bend_vert_angle_integ_prob (vert_angle, E_rel, gamma, integ_prob) bind(c)

  real(c_double) :: vert_angle  ! 0D_NOT_real
  real(c_double) :: E_rel  ! 0D_NOT_real
  real(c_double) :: gamma  ! 0D_NOT_real
  real(c_double) :: integ_prob  ! 0D_NOT_real
  integ_prob = bend_vert_angle_integ_prob(vert_angle, E_rel, gamma)

end subroutine
subroutine fortran_bjmt1 (ele, coulomb_log, rates, lambda) bind(c)

  use bmad_struct, only: ele_struct
  use ibs_rates_mod, only: ibs_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  real(c_double) :: coulomb_log  ! 0D_NOT_real
  type(c_ptr), value :: rates  ! 0D_NOT_type
  type(ibs_struct), pointer :: f_rates
  real(c_double) :: lambda  ! 0D_NOT_real
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(rates, f_rates)
  call bjmt1(f_ele, coulomb_log, f_rates, lambda)

end subroutine
subroutine fortran_bl_via_mat (lat, ibs_sim_params, mode, sig_z) bind(c)

  use bmad_struct, only: lat_struct, normal_modes_struct
  use ibs_mod, only: ibs_sim_param_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  type(c_ptr), value :: ibs_sim_params  ! 0D_NOT_type
  type(ibs_sim_param_struct), pointer :: f_ibs_sim_params
  type(c_ptr), value :: mode  ! 0D_NOT_type
  type(normal_modes_struct), pointer :: f_mode
  real(c_double) :: sig_z  ! 0D_NOT_real
  call c_f_pointer(lat, f_lat)
  call c_f_pointer(ibs_sim_params, f_ibs_sim_params)
  call c_f_pointer(mode, f_mode)
  call bl_via_mat(f_lat, f_ibs_sim_params, f_mode, sig_z)

end subroutine
subroutine fortran_bl_via_vlassov (current, alpha, Energy, sigma_p, Vrf, omega, U0, circ, R, L, &
    sigma_z) bind(c)

  real(c_double) :: current  ! 0D_NOT_real
  real(c_double) :: alpha  ! 0D_NOT_real
  real(c_double) :: Energy  ! 0D_NOT_real
  real(c_double) :: sigma_p  ! 0D_NOT_real
  real(c_double) :: Vrf  ! 0D_NOT_real
  real(c_double) :: omega  ! 0D_NOT_real
  real(c_double) :: U0  ! 0D_NOT_real
  real(c_double) :: circ  ! 0D_NOT_real
  real(c_double) :: R  ! 0D_NOT_real
  real(c_double) :: L  ! 0D_NOT_real
  real(c_double) :: sigma_z  ! 0D_NOT_real
  call bl_via_vlassov(current, alpha, Energy, sigma_p, Vrf, omega, U0, circ, R, L, sigma_z)

end subroutine
subroutine fortran_bmad_parser (lat_file, lat, make_mats6, digested_read_ok, use_line, &
    err_flag, parse_lat) bind(c)

  use bmad_struct, only: lat_struct
  character(kind=c_char) :: lat_file(*)
  character(len=4096), target :: f_lat_file
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  logical(c_bool), optional :: make_mats6  ! 0D_NOT_logical
  logical, target :: f_make_mats6
  logical, pointer :: f_make_mats6_ptr
  logical(c_bool) :: digested_read_ok  ! 0D_NOT_logical
  logical :: f_digested_read_ok
  character(kind=c_char), optional :: use_line(*)
  character(len=4096), target :: f_use_line
  character(len=4096), pointer :: f_use_line_call_ptr
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  type(c_ptr), value :: parse_lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_parse_lat
  call to_f_str(lat_file, f_lat_file)
  call c_f_pointer(lat, f_lat)
  call opt_logical_in(make_mats6, f_make_mats6, f_make_mats6_ptr)
  call opt_str_in(use_line, f_use_line, f_use_line_call_ptr, .true.)
  nullify(f_parse_lat)
  if (c_associated(parse_lat))   call c_f_pointer(parse_lat, f_parse_lat)
  call bmad_parser(f_lat_file, f_lat, f_make_mats6_ptr, f_digested_read_ok, &
      f_use_line_call_ptr, f_err_flag, f_parse_lat)

  digested_read_ok = f_digested_read_ok
  err_flag = f_err_flag
end subroutine
subroutine fortran_bmad_parser2 (lat_file, lat, orbit, make_mats6, err_flag, parse_lat) bind(c)

  use bmad_struct, only: coord_struct, lat_struct
  character(kind=c_char) :: lat_file(*)
  character(len=4096), target :: f_lat_file
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  type(array_descriptor_t), intent(in) :: orbit
  type(coord_struct), pointer :: f_orbit(:)
  type(coord_struct), pointer :: f_orbit_ptr(:)
  logical(c_bool), optional :: make_mats6  ! 0D_NOT_logical
  logical, target :: f_make_mats6
  logical, pointer :: f_make_mats6_ptr
  logical(c_bool), optional :: err_flag  ! 0D_NOT_logical
  logical, target :: f_err_flag
  logical, pointer :: f_err_flag_ptr
  type(c_ptr), value :: parse_lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_parse_lat
  call to_f_str(lat_file, f_lat_file)
  call c_f_pointer(lat, f_lat)
  !! type array (1D_NOT_type)
  if (c_associated(orbit%data_ptr)) then
    call c_f_pointer(orbit%data_ptr, f_orbit_ptr, [orbit%dims(1)])
    f_orbit(0:) => f_orbit_ptr
  else
    f_orbit => null()
  endif
  call opt_logical_in(make_mats6, f_make_mats6, f_make_mats6_ptr)
  call opt_logical_in(err_flag, f_err_flag, f_err_flag_ptr)
  nullify(f_parse_lat)
  if (c_associated(parse_lat))   call c_f_pointer(parse_lat, f_parse_lat)
  call bmad_parser2(f_lat_file, f_lat, f_orbit, f_make_mats6_ptr, f_err_flag_ptr, f_parse_lat)

end subroutine
subroutine fortran_bmad_parser_string_attribute_set (ele, attrib_name, delim, delim_found, &
    pele, str_out) bind(c)

  use bmad_struct, only: ele_struct
  use bmad_parser_struct, only: parser_ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  character(kind=c_char) :: attrib_name(*)
  character(len=4096), target :: f_attrib_name
  character(kind=c_char) :: delim(*)
  character(len=4096), target :: f_delim
  logical(c_bool) :: delim_found  ! 0D_NOT_logical
  logical :: f_delim_found
  type(c_ptr), value :: pele  ! 0D_NOT_type
  type(parser_ele_struct), pointer :: f_pele
  character(kind=c_char), optional :: str_out(*)
  character(len=4096), target :: f_str_out
  character(len=4096), pointer :: f_str_out_call_ptr
  call c_f_pointer(ele, f_ele)
  call to_f_str(attrib_name, f_attrib_name)
  call to_f_str(delim, f_delim)
  f_delim_found = delim_found
  nullify(f_pele)
  if (c_associated(pele))   call c_f_pointer(pele, f_pele)
  call opt_str_in(str_out, f_str_out, f_str_out_call_ptr, .true.)
  call bmad_parser_string_attribute_set(f_ele, f_attrib_name, f_delim, f_delim_found, f_pele, &
      f_str_out_call_ptr)

end subroutine
subroutine fortran_bmad_patch_parameters_to_ptc (ang, exi) bind(c)

  type(array_descriptor_t), intent(in) :: ang
  real(dp) :: f_ang(3)
  real(c_double), pointer :: f_ang_ptr(:)
  type(array_descriptor_t), intent(in) :: exi
  real(dp) :: f_exi(3,3)
  real(c_double), pointer :: f_exi_ptr(:)
  !! general array (1D_NOT_real) inout
  if (c_associated(ang%data_ptr)) then
    call c_f_pointer(ang%data_ptr, f_ang_ptr, [ang%dims(1)])
    f_ang = f_ang_ptr(:)
  else
    f_ang_ptr => null()
  endif
  !! general array (2D_NOT_real) inout
  if (c_associated(exi%data_ptr)) then
    call c_f_pointer(exi%data_ptr, f_exi_ptr, [product(exi%dims(1:exi%rank))])
    call vec2mat(f_exi_ptr, f_exi)
  else
    f_exi_ptr => null()
  endif
  call bmad_patch_parameters_to_ptc(f_ang, f_exi)

end subroutine
subroutine fortran_bp_set_ran_status () bind(c)

  call bp_set_ran_status()

end subroutine
subroutine fortran_branch_equal_branch (branch1, branch2) bind(c)

  use bmad_struct, only: branch_struct
  type(c_ptr), value :: branch1  ! 0D_NOT_type
  type(branch_struct), pointer :: f_branch1
  type(c_ptr), value :: branch2  ! 0D_NOT_type
  type(branch_struct), pointer :: f_branch2
  call c_f_pointer(branch1, f_branch1)
  call c_f_pointer(branch2, f_branch2)
  call branch_equal_branch(f_branch1, f_branch2)

end subroutine
subroutine fortran_branch_name (branch, name) bind(c)

  use bmad_struct, only: branch_struct
  type(c_ptr), value :: branch  ! 0D_NOT_type
  type(branch_struct), pointer :: f_branch
  character(kind=c_char) :: name(*)
  character(len=4096), target :: f_name
  call c_f_pointer(branch, f_branch)
  f_name = branch_name(f_branch)

  call to_c_str(f_name, name)
end subroutine
subroutine fortran_branch_to_ptc_m_u (branch) bind(c)

  use bmad_struct, only: branch_struct
  type(c_ptr), value :: branch  ! 0D_NOT_type
  type(branch_struct), pointer :: f_branch
  call c_f_pointer(branch, f_branch)
  call branch_to_ptc_m_u(f_branch)

end subroutine
subroutine fortran_bunch_equal_bunch (bunch1, bunch2) bind(c)

  use bmad_struct, only: bunch_struct
  type(c_ptr), value :: bunch1  ! 0D_NOT_type
  type(bunch_struct), pointer :: f_bunch1
  type(c_ptr), value :: bunch2  ! 0D_NOT_type
  type(bunch_struct), pointer :: f_bunch2
  call c_f_pointer(bunch1, f_bunch1)
  call c_f_pointer(bunch2, f_bunch2)
  call bunch_equal_bunch(f_bunch1, f_bunch2)

end subroutine
subroutine fortran_c_to_cbar (ele, cbar_mat) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(array_descriptor_t), intent(in) :: cbar_mat
  real(rp) :: f_cbar_mat(2,2)
  real(c_double), pointer :: f_cbar_mat_ptr(:)
  call c_f_pointer(ele, f_ele)
  !! general array (2D_NOT_real) out
  if (c_associated(cbar_mat%data_ptr)) then
    call c_f_pointer(cbar_mat%data_ptr, f_cbar_mat_ptr, [product(cbar_mat%dims(1:cbar_mat%rank))])
    ! output-only
  else
    f_cbar_mat_ptr => null()
  endif
  call c_to_cbar(f_ele, f_cbar_mat)

  ! out: f_cbar_mat 2D_NOT_real
  if (c_associated(cbar_mat%data_ptr)) f_cbar_mat_ptr = mat2vec(f_cbar_mat, product(cbar_mat%dims(1:cbar_mat%rank)))
end subroutine
subroutine fortran_calc_bunch_params (bunch, bunch_params, error, print_err, n_mat, &
    is_time_coords, ele) bind(c)

  use bmad_struct, only: bunch_params_struct, bunch_struct, ele_struct
  type(c_ptr), value :: bunch  ! 0D_NOT_type
  type(bunch_struct), pointer :: f_bunch
  type(c_ptr), value :: bunch_params  ! 0D_NOT_type
  type(bunch_params_struct), pointer :: f_bunch_params
  logical(c_bool) :: error  ! 0D_NOT_logical
  logical :: f_error
  logical(c_bool), optional :: print_err  ! 0D_NOT_logical
  logical, target :: f_print_err
  logical, pointer :: f_print_err_ptr
  type(array_descriptor_t), intent(in) :: n_mat
  real(rp) :: f_n_mat(6,6)
  real(c_double), pointer :: f_n_mat_ptr(:)
  logical(c_bool), optional :: is_time_coords  ! 0D_NOT_logical
  logical, target :: f_is_time_coords
  logical, pointer :: f_is_time_coords_ptr
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  call c_f_pointer(bunch, f_bunch)
  call c_f_pointer(bunch_params, f_bunch_params)
  call opt_logical_in(print_err, f_print_err, f_print_err_ptr)
  !! general array (2D_NOT_real) out
  if (c_associated(n_mat%data_ptr)) then
    call c_f_pointer(n_mat%data_ptr, f_n_mat_ptr, [product(n_mat%dims(1:n_mat%rank))])
    ! output-only
  else
    f_n_mat_ptr => null()
  endif
  call opt_logical_in(is_time_coords, f_is_time_coords, f_is_time_coords_ptr)
  nullify(f_ele)
  if (c_associated(ele))   call c_f_pointer(ele, f_ele)
  call calc_bunch_params(f_bunch, f_bunch_params, f_error, f_print_err_ptr, f_n_mat, &
      f_is_time_coords_ptr, f_ele)

  error = f_error
  ! out: f_n_mat 2D_NOT_real
  if (c_associated(n_mat%data_ptr)) f_n_mat_ptr = mat2vec(f_n_mat, product(n_mat%dims(1:n_mat%rank)))
end subroutine
subroutine fortran_calc_bunch_params_slice (bunch, bunch_params, plane, slice_center, &
    slice_spread, err, print_err, is_time_coords, ele) bind(c)

  use bmad_struct, only: bunch_params_struct, bunch_struct, ele_struct
  type(c_ptr), value :: bunch  ! 0D_NOT_type
  type(bunch_struct), pointer :: f_bunch
  type(c_ptr), value :: bunch_params  ! 0D_NOT_type
  type(bunch_params_struct), pointer :: f_bunch_params
  integer(c_int) :: plane  ! 0D_NOT_integer
  real(c_double) :: slice_center  ! 0D_NOT_real
  real(c_double) :: slice_spread  ! 0D_NOT_real
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  logical(c_bool), optional :: print_err  ! 0D_NOT_logical
  logical, target :: f_print_err
  logical, pointer :: f_print_err_ptr
  logical(c_bool), optional :: is_time_coords  ! 0D_NOT_logical
  logical, target :: f_is_time_coords
  logical, pointer :: f_is_time_coords_ptr
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  call c_f_pointer(bunch, f_bunch)
  call c_f_pointer(bunch_params, f_bunch_params)
  call opt_logical_in(print_err, f_print_err, f_print_err_ptr)
  call opt_logical_in(is_time_coords, f_is_time_coords, f_is_time_coords_ptr)
  nullify(f_ele)
  if (c_associated(ele))   call c_f_pointer(ele, f_ele)
  call calc_bunch_params_slice(f_bunch, f_bunch_params, plane, slice_center, slice_spread, &
      f_err, f_print_err_ptr, f_is_time_coords_ptr, f_ele)

  err = f_err
end subroutine
subroutine fortran_calc_bunch_params_z_slice (bunch, bunch_params, slice_bounds, err, &
    print_err, is_time_coords, ele) bind(c)

  use bmad_struct, only: bunch_params_struct, bunch_struct, ele_struct
  type(c_ptr), value :: bunch  ! 0D_NOT_type
  type(bunch_struct), pointer :: f_bunch
  type(c_ptr), value :: bunch_params  ! 0D_NOT_type
  type(bunch_params_struct), pointer :: f_bunch_params
  type(array_descriptor_t), intent(in) :: slice_bounds
  real(rp) :: f_slice_bounds(2)
  real(c_double), pointer :: f_slice_bounds_ptr(:)
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  logical(c_bool), optional :: print_err  ! 0D_NOT_logical
  logical, target :: f_print_err
  logical, pointer :: f_print_err_ptr
  logical(c_bool), optional :: is_time_coords  ! 0D_NOT_logical
  logical, target :: f_is_time_coords
  logical, pointer :: f_is_time_coords_ptr
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  call c_f_pointer(bunch, f_bunch)
  call c_f_pointer(bunch_params, f_bunch_params)
  !! general array (1D_NOT_real) in
  if (c_associated(slice_bounds%data_ptr)) then
    call c_f_pointer(slice_bounds%data_ptr, f_slice_bounds_ptr, [slice_bounds%dims(1)])
    f_slice_bounds = f_slice_bounds_ptr(:)
  else
    f_slice_bounds_ptr => null()
  endif
  call opt_logical_in(print_err, f_print_err, f_print_err_ptr)
  call opt_logical_in(is_time_coords, f_is_time_coords, f_is_time_coords_ptr)
  nullify(f_ele)
  if (c_associated(ele))   call c_f_pointer(ele, f_ele)
  call calc_bunch_params_z_slice(f_bunch, f_bunch_params, f_slice_bounds, f_err, &
      f_print_err_ptr, f_is_time_coords_ptr, f_ele)

  err = f_err
end subroutine
subroutine fortran_calc_bunch_sigma_matrix_etc (particle, charge, bunch_params, is_time_coords, &
    ele) bind(c)

  use bmad_struct, only: bunch_params_struct, coord_struct, ele_struct
  type(array_descriptor_t), intent(in) :: particle
  type(coord_struct), pointer :: f_particle(:)
  type(coord_struct), pointer :: f_particle_ptr(:)
  type(array_descriptor_t), intent(in) :: charge
  real(rp), pointer :: f_charge(:)
  real(c_double), pointer :: f_charge_ptr(:)
  type(c_ptr), value :: bunch_params  ! 0D_NOT_type
  type(bunch_params_struct), pointer :: f_bunch_params
  logical(c_bool), optional :: is_time_coords  ! 0D_NOT_logical
  logical, target :: f_is_time_coords
  logical, pointer :: f_is_time_coords_ptr
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  !! type array (1D_NOT_type)
  if (c_associated(particle%data_ptr)) then
    call c_f_pointer(particle%data_ptr, f_particle_ptr, [particle%dims(1)])
    f_particle => f_particle_ptr
  else
    f_particle => null()
  endif
  !! general array (1D_NOT_real) in
  if (c_associated(charge%data_ptr)) then
    call c_f_pointer(charge%data_ptr, f_charge_ptr, [charge%dims(1)])
    f_charge => f_charge_ptr
  else
    f_charge => null()
  endif
  call c_f_pointer(bunch_params, f_bunch_params)
  call opt_logical_in(is_time_coords, f_is_time_coords, f_is_time_coords_ptr)
  nullify(f_ele)
  if (c_associated(ele))   call c_f_pointer(ele, f_ele)
  call calc_bunch_sigma_matrix_etc(f_particle, f_charge, f_bunch_params, f_is_time_coords_ptr, &
      f_ele)

end subroutine
subroutine fortran_calc_emittances_and_twiss_from_sigma_matrix (sigma_mat, bunch_params, error, &
    print_err, n_mat) bind(c)

  use bmad_struct, only: bunch_params_struct
  type(array_descriptor_t), intent(in) :: sigma_mat
  real(rp) :: f_sigma_mat(6,6)
  real(c_double), pointer :: f_sigma_mat_ptr(:)
  type(c_ptr), value :: bunch_params  ! 0D_NOT_type
  type(bunch_params_struct), pointer :: f_bunch_params
  logical(c_bool) :: error  ! 0D_NOT_logical
  logical :: f_error
  logical(c_bool), optional :: print_err  ! 0D_NOT_logical
  logical, target :: f_print_err
  logical, pointer :: f_print_err_ptr
  type(array_descriptor_t), intent(in) :: n_mat
  real(rp) :: f_n_mat(6,6)
  real(c_double), pointer :: f_n_mat_ptr(:)
  !! general array (2D_NOT_real) in
  if (c_associated(sigma_mat%data_ptr)) then
    call c_f_pointer(sigma_mat%data_ptr, f_sigma_mat_ptr, [product(sigma_mat%dims(1:sigma_mat%rank))])
    call vec2mat(f_sigma_mat_ptr, f_sigma_mat)
  else
    f_sigma_mat_ptr => null()
  endif
  call c_f_pointer(bunch_params, f_bunch_params)
  call opt_logical_in(print_err, f_print_err, f_print_err_ptr)
  !! general array (2D_NOT_real) out
  if (c_associated(n_mat%data_ptr)) then
    call c_f_pointer(n_mat%data_ptr, f_n_mat_ptr, [product(n_mat%dims(1:n_mat%rank))])
    ! output-only
  else
    f_n_mat_ptr => null()
  endif
  call calc_emittances_and_twiss_from_sigma_matrix(f_sigma_mat, f_bunch_params, f_error, &
      f_print_err_ptr, f_n_mat)

  error = f_error
  ! out: f_n_mat 2D_NOT_real
  if (c_associated(n_mat%data_ptr)) f_n_mat_ptr = mat2vec(f_n_mat, product(n_mat%dims(1:n_mat%rank)))
end subroutine
subroutine fortran_calc_next_fringe_edge (track_ele, s_edge_body, fringe_info, orbit, &
    init_needed, time_tracking) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, fringe_field_info_struct
  type(c_ptr), value :: track_ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_track_ele
  real(c_double) :: s_edge_body  ! 0D_NOT_real
  type(c_ptr), value :: fringe_info  ! 0D_NOT_type
  type(fringe_field_info_struct), pointer :: f_fringe_info
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  logical(c_bool), optional :: init_needed  ! 0D_NOT_logical
  logical, target :: f_init_needed
  logical, pointer :: f_init_needed_ptr
  logical(c_bool), optional :: time_tracking  ! 0D_NOT_logical
  logical, target :: f_time_tracking
  logical, pointer :: f_time_tracking_ptr
  call c_f_pointer(track_ele, f_track_ele)
  call c_f_pointer(fringe_info, f_fringe_info)
  call c_f_pointer(orbit, f_orbit)
  call opt_logical_in(init_needed, f_init_needed, f_init_needed_ptr)
  call opt_logical_in(time_tracking, f_time_tracking, f_time_tracking_ptr)
  call calc_next_fringe_edge(f_track_ele, s_edge_body, f_fringe_info, f_orbit, &
      f_init_needed_ptr, f_time_tracking_ptr)

end subroutine
subroutine fortran_calc_spin_params (bunch, bunch_params) bind(c)

  use bmad_struct, only: bunch_params_struct, bunch_struct
  type(c_ptr), value :: bunch  ! 0D_NOT_type
  type(bunch_struct), pointer :: f_bunch
  type(c_ptr), value :: bunch_params  ! 0D_NOT_type
  type(bunch_params_struct), pointer :: f_bunch_params
  call c_f_pointer(bunch, f_bunch)
  call c_f_pointer(bunch_params, f_bunch_params)
  call calc_spin_params(f_bunch, f_bunch_params)

end subroutine
subroutine fortran_calc_super_slave_key (lord1, lord2, slave, create_jumbo_slave) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: lord1  ! 0D_NOT_type
  type(ele_struct), pointer :: f_lord1
  type(c_ptr), value :: lord2  ! 0D_NOT_type
  type(ele_struct), pointer :: f_lord2
  type(c_ptr), value :: slave  ! 0D_NOT_type
  type(ele_struct), pointer :: f_slave
  logical(c_bool), optional :: create_jumbo_slave  ! 0D_NOT_logical
  logical, target :: f_create_jumbo_slave
  logical, pointer :: f_create_jumbo_slave_ptr
  call c_f_pointer(lord1, f_lord1)
  call c_f_pointer(lord2, f_lord2)
  call c_f_pointer(slave, f_slave)
  call opt_logical_in(create_jumbo_slave, f_create_jumbo_slave, f_create_jumbo_slave_ptr)
  call calc_super_slave_key(f_lord1, f_lord2, f_slave, f_create_jumbo_slave_ptr)

end subroutine
subroutine fortran_calc_wall_radius (v, cos_ang, sin_ang, r_wall, dr_dtheta, ix_vertex) bind(c)

  use bmad_struct, only: wall3d_vertex_struct
  type(array_descriptor_t), intent(in) :: v
  type(wall3d_vertex_struct), pointer :: f_v(:)
  type(wall3d_vertex_struct), pointer :: f_v_ptr(:)
  real(c_double) :: cos_ang  ! 0D_NOT_real
  real(c_double) :: sin_ang  ! 0D_NOT_real
  real(c_double) :: r_wall  ! 0D_NOT_real
  real(c_double) :: dr_dtheta  ! 0D_NOT_real
  integer(c_int) :: ix_vertex  ! 0D_NOT_integer
  !! type array (1D_NOT_type)
  if (c_associated(v%data_ptr)) then
    call c_f_pointer(v%data_ptr, f_v_ptr, [v%dims(1)])
    f_v => f_v_ptr
  else
    f_v => null()
  endif
  call calc_wall_radius(f_v, cos_ang, sin_ang, r_wall, dr_dtheta, ix_vertex)

end subroutine
subroutine fortran_calc_wiggler_g_params (ele, param, s_rel, orb, pt, info) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct
  use rad_int_common, only: rad_int_info_struct, rad_int_track_point_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  real(c_double) :: s_rel  ! 0D_NOT_real
  type(c_ptr), value :: orb  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orb
  type(c_ptr), value :: pt  ! 0D_NOT_type
  type(rad_int_track_point_struct), pointer :: f_pt
  type(c_ptr), value :: info  ! 0D_NOT_type
  type(rad_int_info_struct), pointer :: f_info
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  call c_f_pointer(orb, f_orb)
  call c_f_pointer(pt, f_pt)
  nullify(f_info)
  if (c_associated(info))   call c_f_pointer(info, f_info)
  call calc_wiggler_g_params(f_ele, f_param, s_rel, f_orb, f_pt, f_info)

end subroutine
subroutine fortran_calc_z_tune (branch) bind(c)

  use bmad_struct, only: branch_struct
  type(c_ptr), value :: branch  ! 0D_NOT_type
  type(branch_struct), pointer :: f_branch
  call c_f_pointer(branch, f_branch)
  call calc_z_tune(f_branch)

end subroutine
subroutine fortran_canonical_to_angle_coords (orbit, coord_type) bind(c)

  use bmad_struct, only: coord_struct
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  character(kind=c_char), optional :: coord_type(*)
  character(len=4096), target :: f_coord_type
  character(len=4096), pointer :: f_coord_type_call_ptr
  call c_f_pointer(orbit, f_orbit)
  call opt_str_in(coord_type, f_coord_type, f_coord_type_call_ptr, .true.)
  call canonical_to_angle_coords(f_orbit, f_coord_type_call_ptr)

end subroutine
subroutine fortran_capillary_photon_hit_spot_calc (photon, ele) bind(c)

  use capillary_mod, only: photon_track_struct
  use bmad_struct, only: ele_struct
  type(c_ptr), value :: photon  ! 0D_NOT_type
  type(photon_track_struct), pointer :: f_photon
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  call c_f_pointer(photon, f_photon)
  call c_f_pointer(ele, f_ele)
  call capillary_photon_hit_spot_calc(f_photon, f_ele)

end subroutine
subroutine fortran_capillary_propagate_photon_a_step (photon, ele, dlen, stop_at_boundary) &
    bind(c)

  use capillary_mod, only: photon_track_struct
  use bmad_struct, only: ele_struct
  type(c_ptr), value :: photon  ! 0D_NOT_type
  type(photon_track_struct), pointer :: f_photon
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  real(c_double) :: dlen  ! 0D_NOT_real
  logical(c_bool) :: stop_at_boundary  ! 0D_NOT_logical
  logical :: f_stop_at_boundary
  call c_f_pointer(photon, f_photon)
  call c_f_pointer(ele, f_ele)
  call capillary_propagate_photon_a_step(f_photon, f_ele, dlen, f_stop_at_boundary)

  stop_at_boundary = f_stop_at_boundary
end subroutine
subroutine fortran_capillary_reflect_photon (photon, ele) bind(c)

  use capillary_mod, only: photon_track_struct
  use bmad_struct, only: ele_struct
  type(c_ptr), value :: photon  ! 0D_NOT_type
  type(photon_track_struct), pointer :: f_photon
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  call c_f_pointer(photon, f_photon)
  call c_f_pointer(ele, f_ele)
  call capillary_reflect_photon(f_photon, f_ele)

end subroutine
subroutine fortran_capillary_track_photon_to_wall (photon, ele) bind(c)

  use capillary_mod, only: photon_track_struct
  use bmad_struct, only: ele_struct
  type(c_ptr), value :: photon  ! 0D_NOT_type
  type(photon_track_struct), pointer :: f_photon
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  call c_f_pointer(photon, f_photon)
  call c_f_pointer(ele, f_ele)
  call capillary_track_photon_to_wall(f_photon, f_ele)

end subroutine
subroutine fortran_cbar_to_c (cbar_mat, a, b, c_mat) bind(c)

  use bmad_struct, only: twiss_struct
  type(array_descriptor_t), intent(in) :: cbar_mat
  real(rp) :: f_cbar_mat(2,2)
  real(c_double), pointer :: f_cbar_mat_ptr(:)
  type(c_ptr), value :: a  ! 0D_NOT_type
  type(twiss_struct), pointer :: f_a
  type(c_ptr), value :: b  ! 0D_NOT_type
  type(twiss_struct), pointer :: f_b
  type(array_descriptor_t), intent(in) :: c_mat
  real(rp) :: f_c_mat(2,2)
  real(c_double), pointer :: f_c_mat_ptr(:)
  !! general array (2D_NOT_real) in
  if (c_associated(cbar_mat%data_ptr)) then
    call c_f_pointer(cbar_mat%data_ptr, f_cbar_mat_ptr, [product(cbar_mat%dims(1:cbar_mat%rank))])
    call vec2mat(f_cbar_mat_ptr, f_cbar_mat)
  else
    f_cbar_mat_ptr => null()
  endif
  call c_f_pointer(a, f_a)
  call c_f_pointer(b, f_b)
  !! general array (2D_NOT_real) out
  if (c_associated(c_mat%data_ptr)) then
    call c_f_pointer(c_mat%data_ptr, f_c_mat_ptr, [product(c_mat%dims(1:c_mat%rank))])
    ! output-only
  else
    f_c_mat_ptr => null()
  endif
  call cbar_to_c(f_cbar_mat, f_a, f_b, f_c_mat)

  ! out: f_c_mat 2D_NOT_real
  if (c_associated(c_mat%data_ptr)) f_c_mat_ptr = mat2vec(f_c_mat, product(c_mat%dims(1:c_mat%rank)))
end subroutine
subroutine fortran_check_aperture_limit (orb, ele, particle_at, param, old_orb, check_momentum) &
    bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct
  type(c_ptr), value :: orb  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orb
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  integer(c_int) :: particle_at  ! 0D_NOT_integer
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  type(c_ptr), value :: old_orb  ! 0D_NOT_type
  type(coord_struct), pointer :: f_old_orb
  logical(c_bool), optional :: check_momentum  ! 0D_NOT_logical
  logical, target :: f_check_momentum
  logical, pointer :: f_check_momentum_ptr
  call c_f_pointer(orb, f_orb)
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  nullify(f_old_orb)
  if (c_associated(old_orb))   call c_f_pointer(old_orb, f_old_orb)
  call opt_logical_in(check_momentum, f_check_momentum, f_check_momentum_ptr)
  call check_aperture_limit(f_orb, f_ele, particle_at, f_param, f_old_orb, &
      f_check_momentum_ptr)

end subroutine
subroutine fortran_check_controller_controls (ele_key, contrl, name, err) bind(c)

  use bmad_struct, only: control_struct
  integer(c_int) :: ele_key  ! 0D_NOT_integer
  type(array_descriptor_t), intent(in) :: contrl
  type(control_struct), pointer :: f_contrl(:)
  type(control_struct), pointer :: f_contrl_ptr(:)
  character(kind=c_char) :: name(*)
  character(len=4096), target :: f_name
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  !! type array (1D_NOT_type)
  if (c_associated(contrl%data_ptr)) then
    call c_f_pointer(contrl%data_ptr, f_contrl_ptr, [contrl%dims(1)])
    f_contrl => f_contrl_ptr
  else
    f_contrl => null()
  endif
  call to_f_str(name, f_name)
  call check_controller_controls(ele_key, f_contrl, f_name, f_err)

  err = f_err
end subroutine
subroutine fortran_check_for_superimpose_problem (branch, super_ele, err_flag, ref_ele, wrap) &
    bind(c)

  use bmad_struct, only: branch_struct, ele_struct
  type(c_ptr), value :: branch  ! 0D_NOT_type
  type(branch_struct), pointer :: f_branch
  type(c_ptr), value :: super_ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_super_ele
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  type(c_ptr), value :: ref_ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ref_ele
  logical(c_bool) :: wrap  ! 0D_NOT_logical
  logical :: f_wrap
  call c_f_pointer(branch, f_branch)
  call c_f_pointer(super_ele, f_super_ele)
  f_err_flag = err_flag
  nullify(f_ref_ele)
  if (c_associated(ref_ele))   call c_f_pointer(ref_ele, f_ref_ele)
  f_wrap = wrap
  call check_for_superimpose_problem(f_branch, f_super_ele, f_err_flag, f_ref_ele, f_wrap)

end subroutine
subroutine fortran_check_if_s_in_bounds (branch, s, err_flag, translated_s, print_err) bind(c)

  use bmad_struct, only: branch_struct
  type(c_ptr), value :: branch  ! 0D_NOT_type
  type(branch_struct), pointer :: f_branch
  real(c_double) :: s  ! 0D_NOT_real
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  real(c_double) :: translated_s  ! 0D_NOT_real
  logical(c_bool), optional :: print_err  ! 0D_NOT_logical
  logical, target :: f_print_err
  logical, pointer :: f_print_err_ptr
  call c_f_pointer(branch, f_branch)
  call opt_logical_in(print_err, f_print_err, f_print_err_ptr)
  call check_if_s_in_bounds(f_branch, s, f_err_flag, translated_s, f_print_err_ptr)

  err_flag = f_err_flag
end subroutine
subroutine fortran_choose_quads_for_set_tune (branch, dk1, eles, mask, err_flag) bind(c)

  use bmad_struct, only: branch_struct, ele_pointer_struct
  type(c_ptr), value :: branch  ! 0D_NOT_type
  type(branch_struct), pointer :: f_branch
  type(c_ptr), intent(in), value :: dk1
  type(real_container_alloc), pointer :: f_dk1
  type(c_ptr), intent(in), value :: eles
  type(ele_pointer_struct_container_alloc), pointer :: f_eles
  character(kind=c_char), optional :: mask(*)
  character(len=4096), target :: f_mask
  character(len=4096), pointer :: f_mask_call_ptr
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call c_f_pointer(branch, f_branch)
  nullify(f_dk1)
  if (c_associated(dk1))   call c_f_pointer(dk1, f_dk1)
  nullify(f_eles)
  if (c_associated(eles))   call c_f_pointer(eles, f_eles)
  call opt_str_in(mask, f_mask, f_mask_call_ptr, .true.)
  call choose_quads_for_set_tune(f_branch, f_dk1%data, f_eles%data, f_mask_call_ptr, &
      f_err_flag)

  err_flag = f_err_flag
end subroutine
subroutine fortran_chrom_calc (lat, delta_e, chrom_a, chrom_b, err_flag, pz, low_E_lat, &
    high_E_lat, low_E_orb, high_E_orb, ix_branch, orb0) bind(c)

  use bmad_struct, only: coord_struct, lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  real(c_double) :: delta_e  ! 0D_NOT_real
  real(c_double) :: chrom_a  ! 0D_NOT_real
  real(c_double) :: chrom_b  ! 0D_NOT_real
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  real(c_double), optional :: pz  ! 0D_NOT_real
  type(c_ptr), value :: low_E_lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_low_E_lat
  type(c_ptr), value :: high_E_lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_high_E_lat
  type(c_ptr), intent(in), value :: low_E_orb
  type(coord_struct_container_alloc), pointer :: f_low_E_orb
  type(c_ptr), intent(in), value :: high_E_orb
  type(coord_struct_container_alloc), pointer :: f_high_E_orb
  integer(c_int), optional :: ix_branch  ! 0D_NOT_integer
  type(c_ptr), value :: orb0  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orb0
  call c_f_pointer(lat, f_lat)
  nullify(f_low_E_lat)
  if (c_associated(low_E_lat))   call c_f_pointer(low_E_lat, f_low_E_lat)
  nullify(f_high_E_lat)
  if (c_associated(high_E_lat))   call c_f_pointer(high_E_lat, f_high_E_lat)
  nullify(f_low_E_orb)
  if (c_associated(low_E_orb))   call c_f_pointer(low_E_orb, f_low_E_orb)
  nullify(f_high_E_orb)
  if (c_associated(high_E_orb))   call c_f_pointer(high_E_orb, f_high_E_orb)
  nullify(f_orb0)
  if (c_associated(orb0))   call c_f_pointer(orb0, f_orb0)
  call chrom_calc(f_lat, delta_e, chrom_a, chrom_b, f_err_flag, pz, f_low_E_lat, f_high_E_lat, &
      f_low_E_orb%data, f_high_E_orb%data, ix_branch, f_orb0)

  err_flag = f_err_flag
end subroutine
subroutine fortran_chrom_tune (lat, delta_e, target_x, target_y, err_tol, err_flag) bind(c)

  use bmad_struct, only: lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  real(c_double) :: delta_e  ! 0D_NOT_real
  real(c_double) :: target_x  ! 0D_NOT_real
  real(c_double) :: target_y  ! 0D_NOT_real
  real(c_double) :: err_tol  ! 0D_NOT_real
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call c_f_pointer(lat, f_lat)
  call chrom_tune(f_lat, delta_e, target_x, target_y, err_tol, f_err_flag)

  err_flag = f_err_flag
end subroutine
subroutine fortran_cimp1 (ele, coulomb_log, rates, lambda) bind(c)

  use bmad_struct, only: ele_struct
  use ibs_rates_mod, only: ibs_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  real(c_double) :: coulomb_log  ! 0D_NOT_real
  type(c_ptr), value :: rates  ! 0D_NOT_type
  type(ibs_struct), pointer :: f_rates
  real(c_double) :: lambda  ! 0D_NOT_real
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(rates, f_rates)
  call cimp1(f_ele, coulomb_log, f_rates, lambda)

end subroutine
subroutine fortran_classical_radius (species, radius) bind(c)

  integer(c_int) :: species  ! 0D_NOT_integer
  real(c_double) :: radius  ! 0D_NOT_real
  radius = classical_radius(species)

end subroutine
subroutine fortran_clear_lat_1turn_mats (lat) bind(c)

  use bmad_struct, only: lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  call c_f_pointer(lat, f_lat)
  call clear_lat_1turn_mats(f_lat)

end subroutine
subroutine fortran_clear_taylor_maps_from_elements (lat) bind(c)

  use bmad_struct, only: lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  call c_f_pointer(lat, f_lat)
  call clear_taylor_maps_from_elements(f_lat)

end subroutine
subroutine fortran_closed_orbit_calc (lat, closed_orb, i_dim, direction, ix_branch, err_flag, &
    print_err) bind(c)

  use bmad_struct, only: coord_struct, lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  type(c_ptr), intent(in), value :: closed_orb
  type(coord_struct_container_alloc), pointer :: f_closed_orb
  integer(c_int), optional :: i_dim  ! 0D_NOT_integer
  integer(c_int), optional :: direction  ! 0D_NOT_integer
  integer(c_int), optional :: ix_branch  ! 0D_NOT_integer
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  logical(c_bool), optional :: print_err  ! 0D_NOT_logical
  logical, target :: f_print_err
  logical, pointer :: f_print_err_ptr
  call c_f_pointer(lat, f_lat)
  nullify(f_closed_orb)
  if (c_associated(closed_orb))   call c_f_pointer(closed_orb, f_closed_orb)
  call opt_logical_in(print_err, f_print_err, f_print_err_ptr)
  call closed_orbit_calc(f_lat, f_closed_orb%data, i_dim, direction, ix_branch, f_err_flag, &
      f_print_err_ptr)

  err_flag = f_err_flag
end subroutine
subroutine fortran_closed_orbit_from_tracking (lat, closed_orb, i_dim, eps_rel, eps_abs, &
    init_guess, err_flag) bind(c)

  use bmad_struct, only: coord_struct, lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  type(c_ptr), intent(in), value :: closed_orb
  type(coord_struct_container_alloc), pointer :: f_closed_orb
  integer(c_int) :: i_dim  ! 0D_NOT_integer
  type(array_descriptor_t), intent(in) :: eps_rel
  real(rp), pointer :: f_eps_rel(:)
  real(c_double), pointer :: f_eps_rel_ptr(:)
  type(array_descriptor_t), intent(in) :: eps_abs
  real(rp), pointer :: f_eps_abs(:)
  real(c_double), pointer :: f_eps_abs_ptr(:)
  type(c_ptr), value :: init_guess  ! 0D_NOT_type
  type(coord_struct), pointer :: f_init_guess
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call c_f_pointer(lat, f_lat)
  nullify(f_closed_orb)
  if (c_associated(closed_orb))   call c_f_pointer(closed_orb, f_closed_orb)
  !! general array (1D_NOT_real) in
  if (c_associated(eps_rel%data_ptr)) then
    call c_f_pointer(eps_rel%data_ptr, f_eps_rel_ptr, [eps_rel%dims(1)])
    f_eps_rel => f_eps_rel_ptr
  else
    f_eps_rel => null()
  endif
  !! general array (1D_NOT_real) in
  if (c_associated(eps_abs%data_ptr)) then
    call c_f_pointer(eps_abs%data_ptr, f_eps_abs_ptr, [eps_abs%dims(1)])
    f_eps_abs => f_eps_abs_ptr
  else
    f_eps_abs => null()
  endif
  nullify(f_init_guess)
  if (c_associated(init_guess))   call c_f_pointer(init_guess, f_init_guess)
  call closed_orbit_from_tracking(f_lat, f_closed_orb%data, i_dim, f_eps_rel, f_eps_abs, &
      f_init_guess, f_err_flag)

  err_flag = f_err_flag
end subroutine
subroutine fortran_cmplx_re_str (cmp, str_out) bind(c)

  complex(c_double_complex) :: cmp  ! 0D_NOT_complex
  character(kind=c_char) :: str_out(*)
  character(len=4096), target :: f_str_out
  f_str_out = cmplx_re_str(cmp)

  call to_c_str(f_str_out, str_out)
end subroutine
subroutine fortran_combine_consecutive_elements (lat, error) bind(c)

  use bmad_struct, only: lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  logical(c_bool) :: error  ! 0D_NOT_logical
  logical :: f_error
  call c_f_pointer(lat, f_lat)
  call combine_consecutive_elements(f_lat, f_error)

  error = f_error
end subroutine
subroutine fortran_complex_taylor_clean (complex_taylor) bind(c)

  use bmad_struct, only: complex_taylor_struct
  type(c_ptr), value :: complex_taylor  ! 0D_NOT_type
  type(complex_taylor_struct), pointer :: f_complex_taylor
  call c_f_pointer(complex_taylor, f_complex_taylor)
  call complex_taylor_clean(f_complex_taylor)

end subroutine
subroutine fortran_complex_taylor_coef1 (complex_taylor, exp, coef) bind(c)

  use bmad_struct, only: complex_taylor_struct
  type(c_ptr), value :: complex_taylor  ! 0D_NOT_type
  type(complex_taylor_struct), pointer :: f_complex_taylor
  type(array_descriptor_t), intent(in) :: exp
  integer, pointer :: f_exp(:)
  integer(c_int), pointer :: f_exp_ptr(:)
  complex(c_double_complex) :: coef  ! 0D_NOT_complex
  call c_f_pointer(complex_taylor, f_complex_taylor)
  !! general array (1D_NOT_integer) in
  if (c_associated(exp%data_ptr)) then
    call c_f_pointer(exp%data_ptr, f_exp_ptr, [exp%dims(1)])
    f_exp => f_exp_ptr
  else
    f_exp => null()
  endif
  coef = complex_taylor_coef(f_complex_taylor, f_exp)

end subroutine
subroutine fortran_complex_taylor_coef2 (complex_taylor, i1, i2, i3, i4, i5, i6, i7, i8, i9, &
    coef) bind(c)

  use bmad_struct, only: complex_taylor_struct
  type(c_ptr), value :: complex_taylor  ! 0D_NOT_type
  type(complex_taylor_struct), pointer :: f_complex_taylor
  integer(c_int), optional :: i1  ! 0D_NOT_integer
  integer(c_int), optional :: i2  ! 0D_NOT_integer
  integer(c_int), optional :: i3  ! 0D_NOT_integer
  integer(c_int), optional :: i4  ! 0D_NOT_integer
  integer(c_int), optional :: i5  ! 0D_NOT_integer
  integer(c_int), optional :: i6  ! 0D_NOT_integer
  integer(c_int), optional :: i7  ! 0D_NOT_integer
  integer(c_int), optional :: i8  ! 0D_NOT_integer
  integer(c_int), optional :: i9  ! 0D_NOT_integer
  complex(c_double_complex) :: coef  ! 0D_NOT_complex
  call c_f_pointer(complex_taylor, f_complex_taylor)
  coef = complex_taylor_coef(f_complex_taylor, i1, i2, i3, i4, i5, i6, i7, i8, i9)

end subroutine
subroutine fortran_complex_taylor_equal_complex_taylor (complex_taylor1, complex_taylor2) &
    bind(c)

  use bmad_struct, only: complex_taylor_struct
  type(c_ptr), value :: complex_taylor1  ! 0D_NOT_type
  type(complex_taylor_struct), pointer :: f_complex_taylor1
  type(c_ptr), value :: complex_taylor2  ! 0D_NOT_type
  type(complex_taylor_struct), pointer :: f_complex_taylor2
  call c_f_pointer(complex_taylor1, f_complex_taylor1)
  call c_f_pointer(complex_taylor2, f_complex_taylor2)
  call complex_taylor_equal_complex_taylor(f_complex_taylor1, f_complex_taylor2)

end subroutine
subroutine fortran_complex_taylor_exponent_index (expn, index) bind(c)

  type(array_descriptor_t), intent(in) :: expn
  integer :: f_expn(6)
  integer(c_int), pointer :: f_expn_ptr(:)
  integer(c_int) :: index  ! 0D_NOT_integer
  !! general array (1D_NOT_integer) in
  if (c_associated(expn%data_ptr)) then
    call c_f_pointer(expn%data_ptr, f_expn_ptr, [expn%dims(1)])
    f_expn = f_expn_ptr(:)
  else
    f_expn_ptr => null()
  endif
  index = complex_taylor_exponent_index(f_expn)

end subroutine
subroutine fortran_complex_taylor_make_unit (complex_taylor) bind(c)

  use bmad_struct, only: complex_taylor_struct
  type(array_descriptor_t), intent(in) :: complex_taylor
  type(complex_taylor_struct), pointer :: f_complex_taylor(:)
  type(complex_taylor_struct), pointer :: f_complex_taylor_ptr(:)
  !! type array (1D_NOT_type)
  if (c_associated(complex_taylor%data_ptr)) then
    call c_f_pointer(complex_taylor%data_ptr, f_complex_taylor_ptr, [complex_taylor%dims(1)])
    f_complex_taylor => f_complex_taylor_ptr
  else
    f_complex_taylor => null()
  endif
  call complex_taylor_make_unit(f_complex_taylor)

end subroutine
subroutine fortran_complex_taylor_to_mat6 (a_complex_taylor, r_in, vec0, mat6, r_out) bind(c)

  use bmad_struct, only: complex_taylor_struct
  type(array_descriptor_t), intent(in) :: a_complex_taylor
  type(complex_taylor_struct), pointer :: f_a_complex_taylor(:)
  type(complex_taylor_struct), pointer :: f_a_complex_taylor_ptr(:)
  type(array_descriptor_t), intent(in) :: r_in
  complex(rp), pointer :: f_r_in(:)
  complex(c_double_complex), pointer :: f_r_in_ptr(:)
  type(array_descriptor_t), intent(in) :: vec0
  complex(rp) :: f_vec0(6)
  complex(c_double_complex), pointer :: f_vec0_ptr(:)
  type(array_descriptor_t), intent(in) :: mat6
  complex(rp) :: f_mat6(6,6)
  complex(c_double_complex), pointer :: f_mat6_ptr(:)
  type(array_descriptor_t), intent(in) :: r_out
  complex(rp), pointer :: f_r_out(:)
  complex(c_double_complex), pointer :: f_r_out_ptr(:)
  !! type array (1D_NOT_type)
  if (c_associated(a_complex_taylor%data_ptr)) then
    call c_f_pointer(a_complex_taylor%data_ptr, f_a_complex_taylor_ptr, [a_complex_taylor%dims(1)])
    f_a_complex_taylor => f_a_complex_taylor_ptr
  else
    f_a_complex_taylor => null()
  endif
  !! general array (1D_NOT_complex) in
  if (c_associated(r_in%data_ptr)) then
    call c_f_pointer(r_in%data_ptr, f_r_in_ptr, [r_in%dims(1)])
    f_r_in => f_r_in_ptr
  else
    f_r_in => null()
  endif
  !! general array (1D_NOT_complex) out
  if (c_associated(vec0%data_ptr)) then
    call c_f_pointer(vec0%data_ptr, f_vec0_ptr, [vec0%dims(1)])
    ! output-only
  else
    f_vec0_ptr => null()
  endif
  !! general array (2D_NOT_complex) out
  if (c_associated(mat6%data_ptr)) then
    call c_f_pointer(mat6%data_ptr, f_mat6_ptr, [product(mat6%dims(1:mat6%rank))])
    ! output-only
  else
    f_mat6_ptr => null()
  endif
  !! general array (1D_NOT_complex) inout
  if (c_associated(r_out%data_ptr)) then
    call c_f_pointer(r_out%data_ptr, f_r_out_ptr, [r_out%dims(1)])
    f_r_out => f_r_out_ptr
  else
    f_r_out => null()
  endif
  call complex_taylor_to_mat6(f_a_complex_taylor, f_r_in, f_vec0, f_mat6, f_r_out)

  ! out: f_vec0 1D_NOT_complex
  if (c_associated(vec0%data_ptr)) then
    call c_f_pointer(vec0%data_ptr, f_vec0_ptr, [vec0%dims(1)])
    f_vec0_ptr = f_vec0(:)
  endif
  ! out: f_mat6 2D_NOT_complex
  if (c_associated(mat6%data_ptr)) f_mat6_ptr = mat2vec(f_mat6, product(mat6%dims(1:mat6%rank)))
end subroutine
subroutine fortran_complex_taylors_equal_complex_taylors (complex_taylor1, complex_taylor2) &
    bind(c)

  use bmad_struct, only: complex_taylor_struct
  type(array_descriptor_t), intent(in) :: complex_taylor1
  type(complex_taylor_struct), pointer :: f_complex_taylor1(:)
  type(complex_taylor_struct), pointer :: f_complex_taylor1_ptr(:)
  type(array_descriptor_t), intent(in) :: complex_taylor2
  type(complex_taylor_struct), pointer :: f_complex_taylor2(:)
  type(complex_taylor_struct), pointer :: f_complex_taylor2_ptr(:)
  !! type array (1D_NOT_type)
  if (c_associated(complex_taylor1%data_ptr)) then
    call c_f_pointer(complex_taylor1%data_ptr, f_complex_taylor1_ptr, [complex_taylor1%dims(1)])
    f_complex_taylor1 => f_complex_taylor1_ptr
  else
    f_complex_taylor1 => null()
  endif
  !! type array (1D_NOT_type)
  if (c_associated(complex_taylor2%data_ptr)) then
    call c_f_pointer(complex_taylor2%data_ptr, f_complex_taylor2_ptr, [complex_taylor2%dims(1)])
    f_complex_taylor2 => f_complex_taylor2_ptr
  else
    f_complex_taylor2 => null()
  endif
  call complex_taylors_equal_complex_taylors(f_complex_taylor1, f_complex_taylor2)

end subroutine
subroutine fortran_compute_slave_coupler (slave) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: slave  ! 0D_NOT_type
  type(ele_struct), pointer :: f_slave
  call c_f_pointer(slave, f_slave)
  call compute_slave_coupler(f_slave)

end subroutine
subroutine fortran_compute_super_lord_s (ref_ele, super_ele, pele, ix_insert) bind(c)

  use bmad_struct, only: ele_struct
  use bmad_parser_struct, only: parser_ele_struct
  type(c_ptr), value :: ref_ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ref_ele
  type(c_ptr), value :: super_ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_super_ele
  type(c_ptr), value :: pele  ! 0D_NOT_type
  type(parser_ele_struct), pointer :: f_pele
  integer(c_int) :: ix_insert  ! 0D_NOT_integer
  call c_f_pointer(ref_ele, f_ref_ele)
  call c_f_pointer(super_ele, f_super_ele)
  call c_f_pointer(pele, f_pele)
  call compute_super_lord_s(f_ref_ele, f_super_ele, f_pele, ix_insert)

end subroutine
subroutine fortran_concat_ele_taylor (orb_taylor, ele, err_flag, spin_taylor) bind(c)

  use bmad_struct, only: ele_struct, taylor_struct
  type(array_descriptor_t), intent(in) :: orb_taylor
  type(taylor_struct), pointer :: f_orb_taylor(:)
  type(taylor_struct), pointer :: f_orb_taylor_ptr(:)
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  type(array_descriptor_t), intent(in) :: spin_taylor
  type(taylor_struct), pointer :: f_spin_taylor(:)
  type(taylor_struct), pointer :: f_spin_taylor_ptr(:)
  !! type array (1D_NOT_type)
  if (c_associated(orb_taylor%data_ptr)) then
    call c_f_pointer(orb_taylor%data_ptr, f_orb_taylor_ptr, [orb_taylor%dims(1)])
    f_orb_taylor => f_orb_taylor_ptr
  else
    f_orb_taylor => null()
  endif
  call c_f_pointer(ele, f_ele)
  !! type array (1D_NOT_type)
  if (c_associated(spin_taylor%data_ptr)) then
    call c_f_pointer(spin_taylor%data_ptr, f_spin_taylor_ptr, [spin_taylor%dims(1)])
    f_spin_taylor => f_spin_taylor_ptr
  else
    f_spin_taylor => null()
  endif
  call concat_ele_taylor(f_orb_taylor, f_ele, f_err_flag, f_spin_taylor)

  err_flag = f_err_flag
end subroutine
subroutine fortran_concat_taylor (taylor1, taylor2, taylor3) bind(c)

  use bmad_struct, only: taylor_struct
  type(array_descriptor_t), intent(in) :: taylor1
  type(taylor_struct), pointer :: f_taylor1(:)
  type(taylor_struct), pointer :: f_taylor1_ptr(:)
  type(array_descriptor_t), intent(in) :: taylor2
  type(taylor_struct), pointer :: f_taylor2(:)
  type(taylor_struct), pointer :: f_taylor2_ptr(:)
  type(array_descriptor_t), intent(in) :: taylor3
  type(taylor_struct), pointer :: f_taylor3(:)
  type(taylor_struct), pointer :: f_taylor3_ptr(:)
  !! type array (1D_NOT_type)
  if (c_associated(taylor1%data_ptr)) then
    call c_f_pointer(taylor1%data_ptr, f_taylor1_ptr, [taylor1%dims(1)])
    f_taylor1 => f_taylor1_ptr
  else
    f_taylor1 => null()
  endif
  !! type array (1D_NOT_type)
  if (c_associated(taylor2%data_ptr)) then
    call c_f_pointer(taylor2%data_ptr, f_taylor2_ptr, [taylor2%dims(1)])
    f_taylor2 => f_taylor2_ptr
  else
    f_taylor2 => null()
  endif
  !! type array (1D_NOT_type)
  if (c_associated(taylor3%data_ptr)) then
    call c_f_pointer(taylor3%data_ptr, f_taylor3_ptr, [taylor3%dims(1)])
    f_taylor3 => f_taylor3_ptr
  else
    f_taylor3 => null()
  endif
  call concat_taylor(f_taylor1, f_taylor2, f_taylor3)

end subroutine
subroutine fortran_concat_transfer_mat (mat_1, vec_1, mat_0, vec_0, mat_out, vec_out) bind(c)

  type(array_descriptor_t), intent(in) :: mat_1
  real(rp) :: f_mat_1(6,6)
  real(c_double), pointer :: f_mat_1_ptr(:)
  type(array_descriptor_t), intent(in) :: vec_1
  real(rp) :: f_vec_1(6)
  real(c_double), pointer :: f_vec_1_ptr(:)
  type(array_descriptor_t), intent(in) :: mat_0
  real(rp) :: f_mat_0(6,6)
  real(c_double), pointer :: f_mat_0_ptr(:)
  type(array_descriptor_t), intent(in) :: vec_0
  real(rp) :: f_vec_0(6)
  real(c_double), pointer :: f_vec_0_ptr(:)
  type(array_descriptor_t), intent(in) :: mat_out
  real(rp) :: f_mat_out(6,6)
  real(c_double), pointer :: f_mat_out_ptr(:)
  type(array_descriptor_t), intent(in) :: vec_out
  real(rp) :: f_vec_out(6)
  real(c_double), pointer :: f_vec_out_ptr(:)
  !! general array (2D_NOT_real) in
  if (c_associated(mat_1%data_ptr)) then
    call c_f_pointer(mat_1%data_ptr, f_mat_1_ptr, [product(mat_1%dims(1:mat_1%rank))])
    call vec2mat(f_mat_1_ptr, f_mat_1)
  else
    f_mat_1_ptr => null()
  endif
  !! general array (1D_NOT_real) in
  if (c_associated(vec_1%data_ptr)) then
    call c_f_pointer(vec_1%data_ptr, f_vec_1_ptr, [vec_1%dims(1)])
    f_vec_1 = f_vec_1_ptr(:)
  else
    f_vec_1_ptr => null()
  endif
  !! general array (2D_NOT_real) in
  if (c_associated(mat_0%data_ptr)) then
    call c_f_pointer(mat_0%data_ptr, f_mat_0_ptr, [product(mat_0%dims(1:mat_0%rank))])
    call vec2mat(f_mat_0_ptr, f_mat_0)
  else
    f_mat_0_ptr => null()
  endif
  !! general array (1D_NOT_real) in
  if (c_associated(vec_0%data_ptr)) then
    call c_f_pointer(vec_0%data_ptr, f_vec_0_ptr, [vec_0%dims(1)])
    f_vec_0 = f_vec_0_ptr(:)
  else
    f_vec_0_ptr => null()
  endif
  !! general array (2D_NOT_real) out
  if (c_associated(mat_out%data_ptr)) then
    call c_f_pointer(mat_out%data_ptr, f_mat_out_ptr, [product(mat_out%dims(1:mat_out%rank))])
    ! output-only
  else
    f_mat_out_ptr => null()
  endif
  !! general array (1D_NOT_real) out
  if (c_associated(vec_out%data_ptr)) then
    call c_f_pointer(vec_out%data_ptr, f_vec_out_ptr, [vec_out%dims(1)])
    ! output-only
  else
    f_vec_out_ptr => null()
  endif
  call concat_transfer_mat(f_mat_1, f_vec_1, f_mat_0, f_vec_0, f_mat_out, f_vec_out)

  ! out: f_mat_out 2D_NOT_real
  if (c_associated(mat_out%data_ptr)) f_mat_out_ptr = mat2vec(f_mat_out, product(mat_out%dims(1:mat_out%rank)))
  ! out: f_vec_out 1D_NOT_real
  if (c_associated(vec_out%data_ptr)) then
    call c_f_pointer(vec_out%data_ptr, f_vec_out_ptr, [vec_out%dims(1)])
    f_vec_out_ptr = f_vec_out(:)
  endif
end subroutine
subroutine fortran_control_bookkeeper (lat, ele, err_flag) bind(c)

  use bmad_struct, only: ele_struct, lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  logical(c_bool), optional :: err_flag  ! 0D_NOT_logical
  logical, target :: f_err_flag
  logical, pointer :: f_err_flag_ptr
  call c_f_pointer(lat, f_lat)
  nullify(f_ele)
  if (c_associated(ele))   call c_f_pointer(ele, f_ele)
  call opt_logical_in(err_flag, f_err_flag, f_err_flag_ptr)
  call control_bookkeeper(f_lat, f_ele, f_err_flag_ptr)

end subroutine
subroutine fortran_convert_bend_exact_multipole (g, out_type, an, bn) bind(c)

  real(c_double) :: g  ! 0D_NOT_real
  integer(c_int) :: out_type  ! 0D_NOT_integer
  type(array_descriptor_t), intent(in) :: an
  real(rp) :: f_an(0:n_pole_maxx)
  real(c_double), pointer :: f_an_ptr(:)
  type(array_descriptor_t), intent(in) :: bn
  real(rp) :: f_bn(0:n_pole_maxx)
  real(c_double), pointer :: f_bn_ptr(:)
  !! general array (1D_NOT_real) inout
  if (c_associated(an%data_ptr)) then
    call c_f_pointer(an%data_ptr, f_an_ptr, [an%dims(1)])
    f_an = f_an_ptr(:)
  else
    f_an_ptr => null()
  endif
  !! general array (1D_NOT_real) inout
  if (c_associated(bn%data_ptr)) then
    call c_f_pointer(bn%data_ptr, f_bn_ptr, [bn%dims(1)])
    f_bn = f_bn_ptr(:)
  else
    f_bn_ptr => null()
  endif
  call convert_bend_exact_multipole(g, out_type, f_an, f_bn)

end subroutine
subroutine fortran_convert_coords (in_type_str, coord_in, ele, out_type_str, coord_out, &
    err_flag) bind(c)

  use bmad_struct, only: coord_struct, ele_struct
  character(kind=c_char) :: in_type_str(*)
  character(len=4096), target :: f_in_type_str
  type(c_ptr), value :: coord_in  ! 0D_NOT_type
  type(coord_struct), pointer :: f_coord_in
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  character(kind=c_char) :: out_type_str(*)
  character(len=4096), target :: f_out_type_str
  type(c_ptr), value :: coord_out  ! 0D_NOT_type
  type(coord_struct), pointer :: f_coord_out
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call to_f_str(in_type_str, f_in_type_str)
  call c_f_pointer(coord_in, f_coord_in)
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(coord_out, f_coord_out)
  call convert_coords(f_in_type_str, f_coord_in, f_ele, f_out_type_str, f_coord_out, &
      f_err_flag)

  call to_c_str(f_out_type_str, out_type_str)
  err_flag = f_err_flag
end subroutine
subroutine fortran_convert_field_ele_to_lab (ele, s_here, forward_transform, field, &
    calc_dfield, calc_potential) bind(c)

  use bmad_struct, only: ele_struct, em_field_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  real(c_double) :: s_here  ! 0D_NOT_real
  logical(c_bool) :: forward_transform  ! 0D_NOT_logical
  logical :: f_forward_transform
  type(c_ptr), value :: field  ! 0D_NOT_type
  type(em_field_struct), pointer :: f_field
  logical(c_bool), optional :: calc_dfield  ! 0D_NOT_logical
  logical, target :: f_calc_dfield
  logical, pointer :: f_calc_dfield_ptr
  logical(c_bool), optional :: calc_potential  ! 0D_NOT_logical
  logical, target :: f_calc_potential
  logical, pointer :: f_calc_potential_ptr
  call c_f_pointer(ele, f_ele)
  f_forward_transform = forward_transform
  call c_f_pointer(field, f_field)
  call opt_logical_in(calc_dfield, f_calc_dfield, f_calc_dfield_ptr)
  call opt_logical_in(calc_potential, f_calc_potential, f_calc_potential_ptr)
  call convert_field_ele_to_lab(f_ele, s_here, f_forward_transform, f_field, f_calc_dfield_ptr, &
      f_calc_potential_ptr)

end subroutine
subroutine fortran_convert_local_cartesian_to_local_curvilinear (x, z, g, xout, sout) bind(c)

  real(c_double) :: x  ! 0D_NOT_real
  real(c_double) :: z  ! 0D_NOT_real
  real(c_double) :: g  ! 0D_NOT_real
  real(c_double) :: xout  ! 0D_NOT_real
  real(c_double) :: sout  ! 0D_NOT_real
  call convert_local_cartesian_to_local_curvilinear(x, z, g, xout, sout)

end subroutine
subroutine fortran_convert_local_curvilinear_to_local_cartesian (x, s, g, xout, zout) bind(c)

  real(c_double) :: x  ! 0D_NOT_real
  real(c_double) :: s  ! 0D_NOT_real
  real(c_double) :: g  ! 0D_NOT_real
  real(c_double) :: xout  ! 0D_NOT_real
  real(c_double) :: zout  ! 0D_NOT_real
  call convert_local_curvilinear_to_local_cartesian(x, s, g, xout, zout)

end subroutine
subroutine fortran_convert_particle_coordinates_s_to_t (particle, s_body, orientation) bind(c)

  use bmad_struct, only: coord_struct
  type(c_ptr), value :: particle  ! 0D_NOT_type
  type(coord_struct), pointer :: f_particle
  real(c_double) :: s_body  ! 0D_NOT_real
  integer(c_int) :: orientation  ! 0D_NOT_integer
  call c_f_pointer(particle, f_particle)
  call convert_particle_coordinates_s_to_t(f_particle, s_body, orientation)

end subroutine
subroutine fortran_convert_particle_coordinates_t_to_s (particle, ele, s_body, &
    use_downstream_p0c) bind(c)

  use bmad_struct, only: coord_struct, ele_struct
  type(c_ptr), value :: particle  ! 0D_NOT_type
  type(coord_struct), pointer :: f_particle
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  real(c_double) :: s_body  ! 0D_NOT_real
  logical(c_bool), optional :: use_downstream_p0c  ! 0D_NOT_logical
  logical, target :: f_use_downstream_p0c
  logical, pointer :: f_use_downstream_p0c_ptr
  call c_f_pointer(particle, f_particle)
  call c_f_pointer(ele, f_ele)
  call opt_logical_in(use_downstream_p0c, f_use_downstream_p0c, f_use_downstream_p0c_ptr)
  call convert_particle_coordinates_t_to_s(f_particle, f_ele, s_body, f_use_downstream_p0c_ptr)

end subroutine
subroutine fortran_convert_pc_to (pc, particle, E_tot, gamma, kinetic, beta, brho, beta1, &
    err_flag) bind(c)

  real(c_double) :: pc  ! 0D_NOT_real
  integer(c_int) :: particle  ! 0D_NOT_integer
  real(c_double) :: E_tot  ! 0D_NOT_real
  real(c_double) :: gamma  ! 0D_NOT_real
  real(c_double) :: kinetic  ! 0D_NOT_real
  real(c_double) :: beta  ! 0D_NOT_real
  real(c_double) :: brho  ! 0D_NOT_real
  real(c_double) :: beta1  ! 0D_NOT_real
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call convert_pc_to(pc, particle, E_tot, gamma, kinetic, beta, brho, beta1, f_err_flag)

  err_flag = f_err_flag
end subroutine
subroutine fortran_convert_total_energy_to (E_tot, particle, gamma, kinetic, beta, pc, brho, &
    beta1, err_flag, print_err) bind(c)

  real(c_double) :: E_tot  ! 0D_NOT_real
  integer(c_int) :: particle  ! 0D_NOT_integer
  real(c_double) :: gamma  ! 0D_NOT_real
  real(c_double) :: kinetic  ! 0D_NOT_real
  real(c_double) :: beta  ! 0D_NOT_real
  real(c_double) :: pc  ! 0D_NOT_real
  real(c_double) :: brho  ! 0D_NOT_real
  real(c_double) :: beta1  ! 0D_NOT_real
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  logical(c_bool), optional :: print_err  ! 0D_NOT_logical
  logical, target :: f_print_err
  logical, pointer :: f_print_err_ptr
  call opt_logical_in(print_err, f_print_err, f_print_err_ptr)
  call convert_total_energy_to(E_tot, particle, gamma, kinetic, beta, pc, brho, beta1, &
      f_err_flag, f_print_err_ptr)

  err_flag = f_err_flag
end subroutine
subroutine fortran_converter_distribution_parser (ele, delim, delim_found, err_flag) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  character(kind=c_char) :: delim(*)
  character(len=4096), target :: f_delim
  logical(c_bool) :: delim_found  ! 0D_NOT_logical
  logical :: f_delim_found
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call c_f_pointer(ele, f_ele)
  call to_f_str(delim, f_delim)
  f_delim_found = delim_found
  f_err_flag = err_flag
  call converter_distribution_parser(f_ele, f_delim, f_delim_found, f_err_flag)

end subroutine
subroutine fortran_coord_equal_coord (coord1, coord2) bind(c)

  use bmad_struct, only: coord_struct
  type(c_ptr), value :: coord1  ! 0D_NOT_type
  type(coord_struct), pointer :: f_coord1
  type(c_ptr), value :: coord2  ! 0D_NOT_type
  type(coord_struct), pointer :: f_coord2
  call c_f_pointer(coord1, f_coord1)
  call c_f_pointer(coord2, f_coord2)
  call coord_equal_coord(f_coord1, f_coord2)

end subroutine
subroutine fortran_coord_state_name (coord_state, one_word, state_str) bind(c)

  integer(c_int) :: coord_state  ! 0D_NOT_integer
  logical(c_bool), optional :: one_word  ! 0D_NOT_logical
  logical, target :: f_one_word
  logical, pointer :: f_one_word_ptr
  character(kind=c_char) :: state_str(*)
  character(len=4096), target :: f_state_str
  call opt_logical_in(one_word, f_one_word, f_one_word_ptr)
  f_state_str = coord_state_name(coord_state, f_one_word_ptr)

  call to_c_str(f_state_str, state_str)
end subroutine
subroutine fortran_coords_body_to_local (body_position, ele, w_mat, calculate_angles, &
    local_position) bind(c)

  use bmad_struct, only: ele_struct, floor_position_struct
  type(c_ptr), value :: body_position  ! 0D_NOT_type
  type(floor_position_struct), pointer :: f_body_position
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(array_descriptor_t), intent(in) :: w_mat
  real(rp) :: f_w_mat(3,3)
  real(c_double), pointer :: f_w_mat_ptr(:)
  logical(c_bool), optional :: calculate_angles  ! 0D_NOT_logical
  logical, target :: f_calculate_angles
  logical, pointer :: f_calculate_angles_ptr
  type(c_ptr), value :: local_position  ! 0D_NOT_type
  type(floor_position_struct), pointer :: f_local_position
  call c_f_pointer(body_position, f_body_position)
  call c_f_pointer(ele, f_ele)
  !! general array (2D_NOT_real) out
  if (c_associated(w_mat%data_ptr)) then
    call c_f_pointer(w_mat%data_ptr, f_w_mat_ptr, [product(w_mat%dims(1:w_mat%rank))])
    ! output-only
  else
    f_w_mat_ptr => null()
  endif
  call opt_logical_in(calculate_angles, f_calculate_angles, f_calculate_angles_ptr)
  call c_f_pointer(local_position, f_local_position)
  f_local_position = coords_body_to_local(f_body_position, f_ele, f_w_mat, &
      f_calculate_angles_ptr)

  ! out: f_w_mat 2D_NOT_real
  if (c_associated(w_mat%data_ptr)) f_w_mat_ptr = mat2vec(f_w_mat, product(w_mat%dims(1:w_mat%rank)))
end subroutine
subroutine fortran_coords_body_to_rel_exit (body_position, ele, w_mat, calculate_angles, &
    rel_exit) bind(c)

  use bmad_struct, only: ele_struct, floor_position_struct
  type(c_ptr), value :: body_position  ! 0D_NOT_type
  type(floor_position_struct), pointer :: f_body_position
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(array_descriptor_t), intent(in) :: w_mat
  real(rp) :: f_w_mat(3,3)
  real(c_double), pointer :: f_w_mat_ptr(:)
  logical(c_bool), optional :: calculate_angles  ! 0D_NOT_logical
  logical, target :: f_calculate_angles
  logical, pointer :: f_calculate_angles_ptr
  type(c_ptr), value :: rel_exit  ! 0D_NOT_type
  type(floor_position_struct), pointer :: f_rel_exit
  call c_f_pointer(body_position, f_body_position)
  call c_f_pointer(ele, f_ele)
  !! general array (2D_NOT_real) out
  if (c_associated(w_mat%data_ptr)) then
    call c_f_pointer(w_mat%data_ptr, f_w_mat_ptr, [product(w_mat%dims(1:w_mat%rank))])
    ! output-only
  else
    f_w_mat_ptr => null()
  endif
  call opt_logical_in(calculate_angles, f_calculate_angles, f_calculate_angles_ptr)
  call c_f_pointer(rel_exit, f_rel_exit)
  f_rel_exit = coords_body_to_rel_exit(f_body_position, f_ele, f_w_mat, f_calculate_angles_ptr)

  ! out: f_w_mat 2D_NOT_real
  if (c_associated(w_mat%data_ptr)) f_w_mat_ptr = mat2vec(f_w_mat, product(w_mat%dims(1:w_mat%rank)))
end subroutine
subroutine fortran_coords_curvilinear_to_floor (xys, branch, err_flag, global) bind(c)

  use bmad_struct, only: branch_struct, floor_position_struct
  type(array_descriptor_t), intent(in) :: xys
  real(rp) :: f_xys(3)
  real(c_double), pointer :: f_xys_ptr(:)
  type(c_ptr), value :: branch  ! 0D_NOT_type
  type(branch_struct), pointer :: f_branch
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  type(c_ptr), value :: global  ! 0D_NOT_type
  type(floor_position_struct), pointer :: f_global
  !! general array (1D_NOT_real) in
  if (c_associated(xys%data_ptr)) then
    call c_f_pointer(xys%data_ptr, f_xys_ptr, [xys%dims(1)])
    f_xys = f_xys_ptr(:)
  else
    f_xys_ptr => null()
  endif
  call c_f_pointer(branch, f_branch)
  call c_f_pointer(global, f_global)
  f_global = coords_curvilinear_to_floor(f_xys, f_branch, f_err_flag)

  err_flag = f_err_flag
end subroutine
subroutine fortran_coords_floor_to_curvilinear (floor_coords, ele0, ele1, status, w_mat, &
    local_coords) bind(c)

  use bmad_struct, only: ele_struct, floor_position_struct
  type(c_ptr), value :: floor_coords  ! 0D_NOT_type
  type(floor_position_struct), pointer :: f_floor_coords
  type(c_ptr), value :: ele0  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele0
  type(c_ptr) :: ele1  ! 0D_PTR_type
  type(ele_struct), pointer :: f_ele1
  integer(c_int) :: status  ! 0D_NOT_integer
  type(array_descriptor_t), intent(in) :: w_mat
  real(rp) :: f_w_mat(3,3)
  real(c_double), pointer :: f_w_mat_ptr(:)
  type(c_ptr), value :: local_coords  ! 0D_NOT_type
  type(floor_position_struct), pointer :: f_local_coords
  call c_f_pointer(floor_coords, f_floor_coords)
  call c_f_pointer(ele0, f_ele0)
  nullify(f_ele1)
  if (c_associated(ele1))   call c_f_pointer(ele1, f_ele1)
  !! general array (2D_NOT_real) out
  if (c_associated(w_mat%data_ptr)) then
    call c_f_pointer(w_mat%data_ptr, f_w_mat_ptr, [product(w_mat%dims(1:w_mat%rank))])
    ! output-only
  else
    f_w_mat_ptr => null()
  endif
  call c_f_pointer(local_coords, f_local_coords)
  f_local_coords = coords_floor_to_curvilinear(f_floor_coords, f_ele0, f_ele1, status, f_w_mat)

  ! out: f_ele1 0D_PTR_type
  ele1 = c_loc(f_ele1)
  ! out: f_w_mat 2D_NOT_real
  if (c_associated(w_mat%data_ptr)) f_w_mat_ptr = mat2vec(f_w_mat, product(w_mat%dims(1:w_mat%rank)))
end subroutine
subroutine fortran_coords_floor_to_local_curvilinear (global_position, ele, status, w_mat, &
    relative_to, local_position) bind(c)

  use bmad_struct, only: ele_struct, floor_position_struct
  type(c_ptr), value :: global_position  ! 0D_NOT_type
  type(floor_position_struct), pointer :: f_global_position
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  integer(c_int) :: status  ! 0D_NOT_integer
  type(array_descriptor_t), intent(in) :: w_mat
  real(rp) :: f_w_mat(3,3)
  real(c_double), pointer :: f_w_mat_ptr(:)
  integer(c_int), optional :: relative_to  ! 0D_NOT_integer
  type(c_ptr), value :: local_position  ! 0D_NOT_type
  type(floor_position_struct), pointer :: f_local_position
  call c_f_pointer(global_position, f_global_position)
  call c_f_pointer(ele, f_ele)
  !! general array (2D_NOT_real) out
  if (c_associated(w_mat%data_ptr)) then
    call c_f_pointer(w_mat%data_ptr, f_w_mat_ptr, [product(w_mat%dims(1:w_mat%rank))])
    ! output-only
  else
    f_w_mat_ptr => null()
  endif
  call c_f_pointer(local_position, f_local_position)
  f_local_position = coords_floor_to_local_curvilinear(f_global_position, f_ele, status, &
      f_w_mat, relative_to)

  ! out: f_w_mat 2D_NOT_real
  if (c_associated(w_mat%data_ptr)) f_w_mat_ptr = mat2vec(f_w_mat, product(w_mat%dims(1:w_mat%rank)))
end subroutine
subroutine fortran_coords_floor_to_relative (floor0, global_position, calculate_angles, &
    is_delta_position, local_position) bind(c)

  use bmad_struct, only: floor_position_struct
  type(c_ptr), value :: floor0  ! 0D_NOT_type
  type(floor_position_struct), pointer :: f_floor0
  type(c_ptr), value :: global_position  ! 0D_NOT_type
  type(floor_position_struct), pointer :: f_global_position
  logical(c_bool), optional :: calculate_angles  ! 0D_NOT_logical
  logical, target :: f_calculate_angles
  logical, pointer :: f_calculate_angles_ptr
  logical(c_bool), optional :: is_delta_position  ! 0D_NOT_logical
  logical, target :: f_is_delta_position
  logical, pointer :: f_is_delta_position_ptr
  type(c_ptr), value :: local_position  ! 0D_NOT_type
  type(floor_position_struct), pointer :: f_local_position
  call c_f_pointer(floor0, f_floor0)
  call c_f_pointer(global_position, f_global_position)
  call opt_logical_in(calculate_angles, f_calculate_angles, f_calculate_angles_ptr)
  call opt_logical_in(is_delta_position, f_is_delta_position, f_is_delta_position_ptr)
  call c_f_pointer(local_position, f_local_position)
  f_local_position = coords_floor_to_relative(f_floor0, f_global_position, &
      f_calculate_angles_ptr, f_is_delta_position_ptr)

end subroutine
subroutine fortran_coords_local_curvilinear_to_body (local_position, ele, w_mat, &
    calculate_angles, body_position) bind(c)

  use bmad_struct, only: ele_struct, floor_position_struct
  type(c_ptr), value :: local_position  ! 0D_NOT_type
  type(floor_position_struct), pointer :: f_local_position
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(array_descriptor_t), intent(in) :: w_mat
  real(rp) :: f_w_mat(3,3)
  real(c_double), pointer :: f_w_mat_ptr(:)
  logical(c_bool), optional :: calculate_angles  ! 0D_NOT_logical
  logical, target :: f_calculate_angles
  logical, pointer :: f_calculate_angles_ptr
  type(c_ptr), value :: body_position  ! 0D_NOT_type
  type(floor_position_struct), pointer :: f_body_position
  call c_f_pointer(local_position, f_local_position)
  call c_f_pointer(ele, f_ele)
  !! general array (2D_NOT_real) out
  if (c_associated(w_mat%data_ptr)) then
    call c_f_pointer(w_mat%data_ptr, f_w_mat_ptr, [product(w_mat%dims(1:w_mat%rank))])
    ! output-only
  else
    f_w_mat_ptr => null()
  endif
  call opt_logical_in(calculate_angles, f_calculate_angles, f_calculate_angles_ptr)
  call c_f_pointer(body_position, f_body_position)
  f_body_position = coords_local_curvilinear_to_body(f_local_position, f_ele, f_w_mat, &
      f_calculate_angles_ptr)

  ! out: f_w_mat 2D_NOT_real
  if (c_associated(w_mat%data_ptr)) f_w_mat_ptr = mat2vec(f_w_mat, product(w_mat%dims(1:w_mat%rank)))
end subroutine
subroutine fortran_coords_local_curvilinear_to_floor (local_position, ele, in_body_frame, &
    w_mat, calculate_angles, end_origin, downstream_dir_ref, global_position) bind(c)

  use bmad_struct, only: ele_struct, floor_position_struct
  type(c_ptr), value :: local_position  ! 0D_NOT_type
  type(floor_position_struct), pointer :: f_local_position
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  logical(c_bool), optional :: in_body_frame  ! 0D_NOT_logical
  logical, target :: f_in_body_frame
  logical, pointer :: f_in_body_frame_ptr
  type(array_descriptor_t), intent(in) :: w_mat
  real(rp) :: f_w_mat(3,3)
  real(c_double), pointer :: f_w_mat_ptr(:)
  logical(c_bool), optional :: calculate_angles  ! 0D_NOT_logical
  logical, target :: f_calculate_angles
  logical, pointer :: f_calculate_angles_ptr
  integer(c_int), optional :: end_origin  ! 0D_NOT_integer
  logical(c_bool), optional :: downstream_dir_ref  ! 0D_NOT_logical
  logical, target :: f_downstream_dir_ref
  logical, pointer :: f_downstream_dir_ref_ptr
  type(c_ptr), value :: global_position  ! 0D_NOT_type
  type(floor_position_struct), pointer :: f_global_position
  call c_f_pointer(local_position, f_local_position)
  call c_f_pointer(ele, f_ele)
  call opt_logical_in(in_body_frame, f_in_body_frame, f_in_body_frame_ptr)
  !! general array (2D_NOT_real) out
  if (c_associated(w_mat%data_ptr)) then
    call c_f_pointer(w_mat%data_ptr, f_w_mat_ptr, [product(w_mat%dims(1:w_mat%rank))])
    ! output-only
  else
    f_w_mat_ptr => null()
  endif
  call opt_logical_in(calculate_angles, f_calculate_angles, f_calculate_angles_ptr)
  call opt_logical_in(downstream_dir_ref, f_downstream_dir_ref, f_downstream_dir_ref_ptr)
  call c_f_pointer(global_position, f_global_position)
  f_global_position = coords_local_curvilinear_to_floor(f_local_position, f_ele, &
      f_in_body_frame_ptr, f_w_mat, f_calculate_angles_ptr, end_origin, &
      f_downstream_dir_ref_ptr)

  ! out: f_w_mat 2D_NOT_real
  if (c_associated(w_mat%data_ptr)) f_w_mat_ptr = mat2vec(f_w_mat, product(w_mat%dims(1:w_mat%rank)))
end subroutine
subroutine fortran_coords_relative_to_floor (floor0, dr, theta, phi, psi, floor1) bind(c)

  use bmad_struct, only: floor_position_struct
  type(c_ptr), value :: floor0  ! 0D_NOT_type
  type(floor_position_struct), pointer :: f_floor0
  type(array_descriptor_t), intent(in) :: dr
  real(rp) :: f_dr(3)
  real(c_double), pointer :: f_dr_ptr(:)
  real(c_double), optional :: theta  ! 0D_NOT_real
  real(c_double), optional :: phi  ! 0D_NOT_real
  real(c_double), optional :: psi  ! 0D_NOT_real
  type(c_ptr), value :: floor1  ! 0D_NOT_type
  type(floor_position_struct), pointer :: f_floor1
  call c_f_pointer(floor0, f_floor0)
  !! general array (1D_NOT_real) in
  if (c_associated(dr%data_ptr)) then
    call c_f_pointer(dr%data_ptr, f_dr_ptr, [dr%dims(1)])
    f_dr = f_dr_ptr(:)
  else
    f_dr_ptr => null()
  endif
  call c_f_pointer(floor1, f_floor1)
  f_floor1 = coords_relative_to_floor(f_floor0, f_dr, theta, phi, psi)

end subroutine
subroutine fortran_cos_phi (sigma, t, phi, d_param, cphi) bind(c)

  use photon_reflection_mod, only: diffuse_param_struct
  real(c_double) :: sigma  ! 0D_NOT_real
  real(c_double) :: t  ! 0D_NOT_real
  real(c_double) :: phi  ! 0D_NOT_real
  type(c_ptr), value :: d_param  ! 0D_NOT_type
  type(diffuse_param_struct), pointer :: f_d_param
  real(c_double) :: cphi  ! 0D_NOT_real
  call c_f_pointer(d_param, f_d_param)
  cphi = cos_phi(sigma, t, phi, f_d_param)

end subroutine
subroutine fortran_coulombfun (u, v, w, gam, res) bind(c)

  real(c_double) :: u  ! 0D_NOT_real
  real(c_double) :: v  ! 0D_NOT_real
  real(c_double) :: w  ! 0D_NOT_real
  real(c_double) :: gam  ! 0D_NOT_real
  real(c_double) :: res  ! 0D_NOT_real
  res = coulombfun(u, v, w, gam)

end subroutine
subroutine fortran_create_concatenated_wall3d (lat, err) bind(c)

  use bmad_struct, only: lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  call c_f_pointer(lat, f_lat)
  f_err = err
  call create_concatenated_wall3d(f_lat, f_err)

end subroutine
subroutine fortran_create_element_slice (sliced_ele, ele_in, l_slice, offset, param, &
    include_upstream_end, include_downstream_end, err_flag, old_slice, orb_in) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct
  type(c_ptr), value :: sliced_ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_sliced_ele
  type(c_ptr), value :: ele_in  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele_in
  real(c_double) :: l_slice  ! 0D_NOT_real
  real(c_double) :: offset  ! 0D_NOT_real
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  logical(c_bool) :: include_upstream_end  ! 0D_NOT_logical
  logical :: f_include_upstream_end
  logical(c_bool) :: include_downstream_end  ! 0D_NOT_logical
  logical :: f_include_downstream_end
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  type(c_ptr), value :: old_slice  ! 0D_NOT_type
  type(ele_struct), pointer :: f_old_slice
  type(c_ptr), value :: orb_in  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orb_in
  call c_f_pointer(sliced_ele, f_sliced_ele)
  call c_f_pointer(ele_in, f_ele_in)
  call c_f_pointer(param, f_param)
  f_include_upstream_end = include_upstream_end
  f_include_downstream_end = include_downstream_end
  nullify(f_old_slice)
  if (c_associated(old_slice))   call c_f_pointer(old_slice, f_old_slice)
  nullify(f_orb_in)
  if (c_associated(orb_in))   call c_f_pointer(orb_in, f_orb_in)
  call create_element_slice(f_sliced_ele, f_ele_in, l_slice, offset, f_param, &
      f_include_upstream_end, f_include_downstream_end, f_err_flag, f_old_slice, f_orb_in)

  err_flag = f_err_flag
end subroutine
subroutine fortran_create_feedback (lord, input, output, err_flag) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: lord  ! 0D_NOT_type
  type(ele_struct), pointer :: f_lord
  type(c_ptr), intent(in), value :: input
  type(character_container_alloc), pointer :: f_input
  character(200), allocatable :: f_input_local(:)
  type(c_ptr), intent(in), value :: output
  type(character_container_alloc), pointer :: f_output
  character(200), allocatable :: f_output_local(:)
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call c_f_pointer(lord, f_lord)
  nullify(f_input)
  if (c_associated(input))   call c_f_pointer(input, f_input)
  if (associated(f_input)) then
    if (allocated(f_input%data)) then
      allocate(f_input_local, mold=f_input%data)
      f_input_local = f_input%data
    endif
  endif
  nullify(f_output)
  if (c_associated(output))   call c_f_pointer(output, f_output)
  if (associated(f_output)) then
    if (allocated(f_output%data)) then
      allocate(f_output_local, mold=f_output%data)
      f_output_local = f_output%data
    endif
  endif
  f_err_flag = err_flag
  call create_feedback(f_lord, f_input_local, f_output_local, f_err_flag)

  !! copy allocatable character result into container
  if (associated(f_input)) then
    if (allocated(f_input_local)) then
      if (allocated(f_input%data)) deallocate(f_input%data)
      allocate(f_input%data, source=f_input_local)
    endif
  endif
  !! copy allocatable character result into container
  if (associated(f_output)) then
    if (allocated(f_output_local)) then
      if (allocated(f_output%data)) deallocate(f_output%data)
      allocate(f_output%data, source=f_output_local)
    endif
  endif
end subroutine
subroutine fortran_create_field_overlap (lat, lord_name, slave_name, err_flag) bind(c)

  use bmad_struct, only: lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  character(kind=c_char) :: lord_name(*)
  character(len=4096), target :: f_lord_name
  character(kind=c_char) :: slave_name(*)
  character(len=4096), target :: f_slave_name
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call c_f_pointer(lat, f_lat)
  call to_f_str(lord_name, f_lord_name)
  call to_f_str(slave_name, f_slave_name)
  call create_field_overlap(f_lat, f_lord_name, f_slave_name, f_err_flag)

  err_flag = f_err_flag
end subroutine
subroutine fortran_create_girder (lat, ix_girder, contrl, girder_info, err_flag) bind(c)

  use bmad_struct, only: control_struct, ele_struct, lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  integer(c_int) :: ix_girder  ! 0D_NOT_integer
  type(array_descriptor_t), intent(in) :: contrl
  type(control_struct), pointer :: f_contrl(:)
  type(control_struct), pointer :: f_contrl_ptr(:)
  type(c_ptr), value :: girder_info  ! 0D_NOT_type
  type(ele_struct), pointer :: f_girder_info
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call c_f_pointer(lat, f_lat)
  !! type array (1D_NOT_type)
  if (c_associated(contrl%data_ptr)) then
    call c_f_pointer(contrl%data_ptr, f_contrl_ptr, [contrl%dims(1)])
    f_contrl => f_contrl_ptr
  else
    f_contrl => null()
  endif
  call c_f_pointer(girder_info, f_girder_info)
  f_err_flag = err_flag
  call create_girder(f_lat, ix_girder, f_contrl, f_girder_info, f_err_flag)

end subroutine
subroutine fortran_create_group (lord, contrl, err) bind(c)

  use bmad_struct, only: control_struct, ele_struct
  type(c_ptr), value :: lord  ! 0D_NOT_type
  type(ele_struct), pointer :: f_lord
  type(array_descriptor_t), intent(in) :: contrl
  type(control_struct), pointer :: f_contrl(:)
  type(control_struct), pointer :: f_contrl_ptr(:)
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  call c_f_pointer(lord, f_lord)
  !! type array (1D_NOT_type)
  if (c_associated(contrl%data_ptr)) then
    call c_f_pointer(contrl%data_ptr, f_contrl_ptr, [contrl%dims(1)])
    f_contrl => f_contrl_ptr
  else
    f_contrl => null()
  endif
  f_err = err
  call create_group(f_lord, f_contrl, f_err)

end subroutine
subroutine fortran_create_lat_ele_nametable (lat, nametable) bind(c)

  use bmad_struct, only: lat_struct
  use sim_utils_struct, only: nametable_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  type(c_ptr), value :: nametable  ! 0D_NOT_type
  type(nametable_struct), pointer :: f_nametable
  call c_f_pointer(lat, f_lat)
  call c_f_pointer(nametable, f_nametable)
  call create_lat_ele_nametable(f_lat, f_nametable)

end subroutine
subroutine fortran_create_overlay (lord, contrl, err) bind(c)

  use bmad_struct, only: control_struct, ele_struct
  type(c_ptr), value :: lord  ! 0D_NOT_type
  type(ele_struct), pointer :: f_lord
  type(array_descriptor_t), intent(in) :: contrl
  type(control_struct), pointer :: f_contrl(:)
  type(control_struct), pointer :: f_contrl_ptr(:)
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  call c_f_pointer(lord, f_lord)
  !! type array (1D_NOT_type)
  if (c_associated(contrl%data_ptr)) then
    call c_f_pointer(contrl%data_ptr, f_contrl_ptr, [contrl%dims(1)])
    f_contrl => f_contrl_ptr
  else
    f_contrl => null()
  endif
  f_err = err
  call create_overlay(f_lord, f_contrl, f_err)

end subroutine
subroutine fortran_create_planar_wiggler_model (wiggler_in, lat, err_flag, print_err) bind(c)

  use bmad_struct, only: ele_struct, lat_struct
  type(c_ptr), value :: wiggler_in  ! 0D_NOT_type
  type(ele_struct), pointer :: f_wiggler_in
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  logical(c_bool), optional :: print_err  ! 0D_NOT_logical
  logical, target :: f_print_err
  logical, pointer :: f_print_err_ptr
  call c_f_pointer(wiggler_in, f_wiggler_in)
  call c_f_pointer(lat, f_lat)
  call opt_logical_in(print_err, f_print_err, f_print_err_ptr)
  call create_planar_wiggler_model(f_wiggler_in, f_lat, f_err_flag, f_print_err_ptr)

  err_flag = f_err_flag
end subroutine
subroutine fortran_create_ramper (lord, contrl, err) bind(c)

  use bmad_struct, only: control_struct, ele_struct
  type(c_ptr), value :: lord  ! 0D_NOT_type
  type(ele_struct), pointer :: f_lord
  type(array_descriptor_t), intent(in) :: contrl
  type(control_struct), pointer :: f_contrl(:)
  type(control_struct), pointer :: f_contrl_ptr(:)
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  call c_f_pointer(lord, f_lord)
  !! type array (1D_NOT_type)
  if (c_associated(contrl%data_ptr)) then
    call c_f_pointer(contrl%data_ptr, f_contrl_ptr, [contrl%dims(1)])
    f_contrl => f_contrl_ptr
  else
    f_contrl => null()
  endif
  f_err = err
  call create_ramper(f_lord, f_contrl, f_err)

end subroutine
subroutine fortran_create_sol_quad_model (sol_quad, lat) bind(c)

  use bmad_struct, only: ele_struct, lat_struct
  type(c_ptr), value :: sol_quad  ! 0D_NOT_type
  type(ele_struct), pointer :: f_sol_quad
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  call c_f_pointer(sol_quad, f_sol_quad)
  call c_f_pointer(lat, f_lat)
  call create_sol_quad_model(f_sol_quad, f_lat)

end subroutine
subroutine fortran_create_unique_ele_names (lat, key, suffix) bind(c)

  use bmad_struct, only: lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  integer(c_int) :: key  ! 0D_NOT_integer
  character(kind=c_char) :: suffix(*)
  character(len=4096), target :: f_suffix
  call c_f_pointer(lat, f_lat)
  call to_f_str(suffix, f_suffix)
  call create_unique_ele_names(f_lat, key, f_suffix)

end subroutine
subroutine fortran_create_wiggler_cartesian_map (ele, cart_map) bind(c)

  use bmad_struct, only: cartesian_map_struct, ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: cart_map  ! 0D_NOT_type
  type(cartesian_map_struct), pointer :: f_cart_map
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(cart_map, f_cart_map)
  call create_wiggler_cartesian_map(f_ele, f_cart_map)

end subroutine
subroutine fortran_crystal_attribute_bookkeeper (ele) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  call c_f_pointer(ele, f_ele)
  call crystal_attribute_bookkeeper(f_ele)

end subroutine
subroutine fortran_crystal_diffraction_field_calc (cp, ele, thickness, param, p_factor, &
    do_branch_calc, e_field, e_phase, orbit_state, dr, follow_undiffracted) bind(c)

  use photon_utils_mod, only: crystal_param_struct
  use bmad_struct, only: ele_struct, lat_param_struct
  type(c_ptr), value :: cp  ! 0D_NOT_type
  type(crystal_param_struct), pointer :: f_cp
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  real(c_double) :: thickness  ! 0D_NOT_real
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  real(c_double) :: p_factor  ! 0D_NOT_real
  logical(c_bool) :: do_branch_calc  ! 0D_NOT_logical
  logical :: f_do_branch_calc
  real(c_double) :: e_field  ! 0D_NOT_real
  real(c_double) :: e_phase  ! 0D_NOT_real
  integer(c_int) :: orbit_state  ! 0D_NOT_integer
  type(array_descriptor_t), intent(in) :: dr
  real(rp) :: f_dr(3)
  real(c_double), pointer :: f_dr_ptr(:)
  logical(c_bool), optional :: follow_undiffracted  ! 0D_NOT_logical
  logical, target :: f_follow_undiffracted
  logical, pointer :: f_follow_undiffracted_ptr
  call c_f_pointer(cp, f_cp)
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  f_do_branch_calc = do_branch_calc
  !! general array (1D_NOT_real) out
  if (c_associated(dr%data_ptr)) then
    call c_f_pointer(dr%data_ptr, f_dr_ptr, [dr%dims(1)])
    ! output-only
  else
    f_dr_ptr => null()
  endif
  call opt_logical_in(follow_undiffracted, f_follow_undiffracted, f_follow_undiffracted_ptr)
  call crystal_diffraction_field_calc(f_cp, f_ele, thickness, f_param, p_factor, &
      f_do_branch_calc, e_field, e_phase, orbit_state, f_dr, f_follow_undiffracted_ptr)

  ! out: f_dr 1D_NOT_real
  if (c_associated(dr%data_ptr)) then
    call c_f_pointer(dr%data_ptr, f_dr_ptr, [dr%dims(1)])
    f_dr_ptr = f_dr(:)
  endif
end subroutine
subroutine fortran_crystal_h_misalign (ele, orbit, h_vec) bind(c)

  use bmad_struct, only: coord_struct, ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  type(array_descriptor_t), intent(in) :: h_vec
  real(rp) :: f_h_vec(3)
  real(c_double), pointer :: f_h_vec_ptr(:)
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(orbit, f_orbit)
  !! general array (1D_NOT_real) inout
  if (c_associated(h_vec%data_ptr)) then
    call c_f_pointer(h_vec%data_ptr, f_h_vec_ptr, [h_vec%dims(1)])
    f_h_vec = f_h_vec_ptr(:)
  else
    f_h_vec_ptr => null()
  endif
  call crystal_h_misalign(f_ele, f_orbit, f_h_vec)

end subroutine
subroutine fortran_crystal_type_to_crystal_params (ele, err_flag) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call c_f_pointer(ele, f_ele)
  call crystal_type_to_crystal_params(f_ele, f_err_flag)

  err_flag = f_err_flag
end subroutine
subroutine fortran_csr_and_sc_apply_kicks (ele, csr, particle) bind(c)

  use bmad_struct, only: coord_struct, ele_struct
  use csr_and_space_charge_mod, only: csr_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: csr  ! 0D_NOT_type
  type(csr_struct), pointer :: f_csr
  type(array_descriptor_t), intent(in) :: particle
  type(coord_struct), pointer :: f_particle(:)
  type(coord_struct), pointer :: f_particle_ptr(:)
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(csr, f_csr)
  !! type array (1D_NOT_type)
  if (c_associated(particle%data_ptr)) then
    call c_f_pointer(particle%data_ptr, f_particle_ptr, [particle%dims(1)])
    f_particle => f_particle_ptr
  else
    f_particle => null()
  endif
  call csr_and_sc_apply_kicks(f_ele, f_csr, f_particle)

end subroutine
subroutine fortran_csr_bin_kicks (ele, ds_kick_pt, csr, err_flag) bind(c)

  use bmad_struct, only: ele_struct
  use csr_and_space_charge_mod, only: csr_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  real(c_double) :: ds_kick_pt  ! 0D_NOT_real
  type(c_ptr), value :: csr  ! 0D_NOT_type
  type(csr_struct), pointer :: f_csr
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(csr, f_csr)
  call csr_bin_kicks(f_ele, ds_kick_pt, f_csr, f_err_flag)

  err_flag = f_err_flag
end subroutine
subroutine fortran_csr_bin_particles (ele, particle, csr, err_flag) bind(c)

  use bmad_struct, only: coord_struct, ele_struct
  use csr_and_space_charge_mod, only: csr_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(array_descriptor_t), intent(in) :: particle
  type(coord_struct), pointer :: f_particle(:)
  type(coord_struct), pointer :: f_particle_ptr(:)
  type(c_ptr), value :: csr  ! 0D_NOT_type
  type(csr_struct), pointer :: f_csr
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call c_f_pointer(ele, f_ele)
  !! type array (1D_NOT_type)
  if (c_associated(particle%data_ptr)) then
    call c_f_pointer(particle%data_ptr, f_particle_ptr, [particle%dims(1)])
    f_particle => f_particle_ptr
  else
    f_particle => null()
  endif
  call c_f_pointer(csr, f_csr)
  f_err_flag = err_flag
  call csr_bin_particles(f_ele, f_particle, f_csr, f_err_flag)

end subroutine
subroutine fortran_cumulr (phi, fn, df, status) bind(c)

  real(c_double) :: phi  ! 0D_NOT_real
  real(c_double) :: fn  ! 0D_NOT_real
  real(c_double) :: df  ! 0D_NOT_real
  integer(c_int) :: status  ! 0D_NOT_integer
  call cumulr(phi, fn, df, status)

end subroutine
subroutine fortran_custom_attribute_ubound_index (ele_class, ix_ubound) bind(c)

  integer(c_int) :: ele_class  ! 0D_NOT_integer
  integer(c_int) :: ix_ubound  ! 0D_NOT_integer
  ix_ubound = custom_attribute_ubound_index(ele_class)

end subroutine
subroutine fortran_custom_ele_attrib_name_list (index_list, name_list) bind(c)

  type(c_ptr), intent(in), value :: index_list
  type(integer_container_alloc), pointer :: f_index_list
  type(c_ptr), intent(in), value :: name_list
  type(character_container_alloc), pointer :: f_name_list
  character(200), allocatable :: f_name_list_local(:)
  nullify(f_index_list)
  if (c_associated(index_list))   call c_f_pointer(index_list, f_index_list)
  nullify(f_name_list)
  if (c_associated(name_list))   call c_f_pointer(name_list, f_name_list)
  call custom_ele_attrib_name_list(f_index_list%data, f_name_list_local)

  !! copy allocatable character result into container
  if (associated(f_name_list)) then
    if (allocated(f_name_list_local)) then
      if (allocated(f_name_list%data)) deallocate(f_name_list%data)
      allocate(f_name_list%data, source=f_name_list_local)
    endif
  endif
end subroutine
subroutine fortran_d_integral (x, fn, df, status) bind(c)

  real(c_double) :: x  ! 0D_NOT_real
  real(c_double) :: fn  ! 0D_NOT_real
  real(c_double) :: df  ! 0D_NOT_real
  integer(c_int) :: status  ! 0D_NOT_integer
  call d_integral(x, fn, df, status)

end subroutine
subroutine fortran_damping_matrix_d (gamma, g_tot, B0, B1, delta, species, mat) bind(c)

  real(c_double) :: gamma  ! 0D_NOT_real
  real(c_double) :: g_tot  ! 0D_NOT_real
  real(c_double) :: B0  ! 0D_NOT_real
  real(c_double) :: B1  ! 0D_NOT_real
  real(c_double) :: delta  ! 0D_NOT_real
  integer(c_int) :: species  ! 0D_NOT_integer
  type(array_descriptor_t), intent(in) :: mat
  real(rp) :: f_mat(6,6)
  real(c_double), pointer :: f_mat_ptr(:)
  !! general array (2D_NOT_real) out
  if (c_associated(mat%data_ptr)) then
    call c_f_pointer(mat%data_ptr, f_mat_ptr, [product(mat%dims(1:mat%rank))])
    ! output-only
  else
    f_mat_ptr => null()
  endif
  f_mat = damping_matrix_d(gamma, g_tot, B0, B1, delta, species)

  ! out: f_mat 2D_NOT_real
  if (c_associated(mat%data_ptr)) f_mat_ptr = mat2vec(f_mat, product(mat%dims(1:mat%rank)))
end subroutine
subroutine fortran_ddz_calc_csr (s_chord_source, status, ddz_this) bind(c)

  real(c_double) :: s_chord_source  ! 0D_NOT_real
  integer(c_int) :: status  ! 0D_NOT_integer
  real(c_double) :: ddz_this  ! 0D_NOT_real
  ddz_this = ddz_calc_csr(s_chord_source, status)

end subroutine
subroutine fortran_deallocate_ele_pointers (ele, nullify_only, nullify_branch, dealloc_poles) &
    bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  logical(c_bool), optional :: nullify_only  ! 0D_NOT_logical
  logical, target :: f_nullify_only
  logical, pointer :: f_nullify_only_ptr
  logical(c_bool), optional :: nullify_branch  ! 0D_NOT_logical
  logical, target :: f_nullify_branch
  logical, pointer :: f_nullify_branch_ptr
  logical(c_bool), optional :: dealloc_poles  ! 0D_NOT_logical
  logical, target :: f_dealloc_poles
  logical, pointer :: f_dealloc_poles_ptr
  call c_f_pointer(ele, f_ele)
  call opt_logical_in(nullify_only, f_nullify_only, f_nullify_only_ptr)
  call opt_logical_in(nullify_branch, f_nullify_branch, f_nullify_branch_ptr)
  call opt_logical_in(dealloc_poles, f_dealloc_poles, f_dealloc_poles_ptr)
  call deallocate_ele_pointers(f_ele, f_nullify_only_ptr, f_nullify_branch_ptr, &
      f_dealloc_poles_ptr)

end subroutine
subroutine fortran_deallocate_expression_tree (tree) bind(c)

  use bmad_struct, only: expression_tree_struct
  type(c_ptr), value :: tree  ! 0D_NOT_type
  type(expression_tree_struct), pointer :: f_tree
  call c_f_pointer(tree, f_tree)
  call deallocate_expression_tree(f_tree)

end subroutine
subroutine fortran_deallocate_lat_pointers (lat) bind(c)

  use bmad_struct, only: lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  call c_f_pointer(lat, f_lat)
  call deallocate_lat_pointers(f_lat)

end subroutine
subroutine fortran_default_tracking_species (param, species) bind(c)

  use bmad_struct, only: lat_param_struct
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  integer(c_int) :: species  ! 0D_NOT_integer
  call c_f_pointer(param, f_param)
  species = default_tracking_species(f_param)

end subroutine
subroutine fortran_deposit_particles (xa, ya, za, mesh3d, qa, total_charge, resize_mesh, &
    mesh_growth_factor, mesh_shrink_factor) bind(c)

  use open_spacecharge_mod, only: mesh3d_struct
  type(array_descriptor_t), intent(in) :: xa
  real(dp), pointer :: f_xa(:)
  real(c_double), pointer :: f_xa_ptr(:)
  type(array_descriptor_t), intent(in) :: ya
  real(dp), pointer :: f_ya(:)
  real(c_double), pointer :: f_ya_ptr(:)
  type(array_descriptor_t), intent(in) :: za
  real(dp), pointer :: f_za(:)
  real(c_double), pointer :: f_za_ptr(:)
  type(c_ptr), value :: mesh3d  ! 0D_NOT_type
  type(mesh3d_struct), pointer :: f_mesh3d
  type(array_descriptor_t), intent(in) :: qa
  real(dp), pointer :: f_qa(:)
  real(c_double), pointer :: f_qa_ptr(:)
  real(c_double), optional :: total_charge  ! 0D_NOT_real
  logical(c_bool), optional :: resize_mesh  ! 0D_NOT_logical
  logical, target :: f_resize_mesh
  logical, pointer :: f_resize_mesh_ptr
  real(c_double), optional :: mesh_growth_factor  ! 0D_NOT_real
  real(c_double), optional :: mesh_shrink_factor  ! 0D_NOT_real
  !! general array (1D_NOT_real) in
  if (c_associated(xa%data_ptr)) then
    call c_f_pointer(xa%data_ptr, f_xa_ptr, [xa%dims(1)])
    f_xa => f_xa_ptr
  else
    f_xa => null()
  endif
  !! general array (1D_NOT_real) in
  if (c_associated(ya%data_ptr)) then
    call c_f_pointer(ya%data_ptr, f_ya_ptr, [ya%dims(1)])
    f_ya => f_ya_ptr
  else
    f_ya => null()
  endif
  !! general array (1D_NOT_real) in
  if (c_associated(za%data_ptr)) then
    call c_f_pointer(za%data_ptr, f_za_ptr, [za%dims(1)])
    f_za => f_za_ptr
  else
    f_za => null()
  endif
  call c_f_pointer(mesh3d, f_mesh3d)
  !! general array (1D_NOT_real) in
  if (c_associated(qa%data_ptr)) then
    call c_f_pointer(qa%data_ptr, f_qa_ptr, [qa%dims(1)])
    f_qa => f_qa_ptr
  else
    f_qa => null()
  endif
  call opt_logical_in(resize_mesh, f_resize_mesh, f_resize_mesh_ptr)
  call deposit_particles(f_xa, f_ya, f_za, f_mesh3d, f_qa, total_charge, f_resize_mesh_ptr, &
      mesh_growth_factor, mesh_shrink_factor)

end subroutine
subroutine fortran_detector_pixel_pt (orbit, ele, ix_pix) bind(c)

  use bmad_struct, only: coord_struct, ele_struct
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(array_descriptor_t), intent(in) :: ix_pix
  integer :: f_ix_pix(2)
  integer(c_int), pointer :: f_ix_pix_ptr(:)
  call c_f_pointer(orbit, f_orbit)
  call c_f_pointer(ele, f_ele)
  !! general array (1D_NOT_integer) out
  if (c_associated(ix_pix%data_ptr)) then
    call c_f_pointer(ix_pix%data_ptr, f_ix_pix_ptr, [ix_pix%dims(1)])
    ! output-only
  else
    f_ix_pix_ptr => null()
  endif
  f_ix_pix = detector_pixel_pt(f_orbit, f_ele)

  ! out: f_ix_pix 1D_NOT_integer
  if (c_associated(ix_pix%data_ptr)) then
    call c_f_pointer(ix_pix%data_ptr, f_ix_pix_ptr, [ix_pix%dims(1)])
    f_ix_pix_ptr = f_ix_pix(:)
  endif
end subroutine
subroutine fortran_diffraction_plate_or_mask_hit_spot (ele, orbit, ix_section) bind(c)

  use bmad_struct, only: coord_struct, ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  integer(c_int) :: ix_section  ! 0D_NOT_integer
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(orbit, f_orbit)
  ix_section = diffraction_plate_or_mask_hit_spot(f_ele, f_orbit)

end subroutine
subroutine fortran_diffusion_matrix_b (gamma, g_tot, species, mat) bind(c)

  real(c_double) :: gamma  ! 0D_NOT_real
  real(c_double) :: g_tot  ! 0D_NOT_real
  integer(c_int) :: species  ! 0D_NOT_integer
  type(array_descriptor_t), intent(in) :: mat
  real(rp) :: f_mat(6,6)
  real(c_double), pointer :: f_mat_ptr(:)
  !! general array (2D_NOT_real) out
  if (c_associated(mat%data_ptr)) then
    call c_f_pointer(mat%data_ptr, f_mat_ptr, [product(mat%dims(1:mat%rank))])
    ! output-only
  else
    f_mat_ptr => null()
  endif
  f_mat = diffusion_matrix_b(gamma, g_tot, species)

  ! out: f_mat 2D_NOT_real
  if (c_associated(mat%data_ptr)) f_mat_ptr = mat2vec(f_mat, product(mat%dims(1:mat%rank)))
end subroutine
subroutine fortran_distance_to_aperture (orbit, particle_at, ele, no_aperture_here, dist) &
    bind(c)

  use bmad_struct, only: coord_struct, ele_struct
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  integer(c_int) :: particle_at  ! 0D_NOT_integer
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  logical(c_bool) :: no_aperture_here  ! 0D_NOT_logical
  logical :: f_no_aperture_here
  real(c_double) :: dist  ! 0D_NOT_real
  call c_f_pointer(orbit, f_orbit)
  call c_f_pointer(ele, f_ele)
  dist = distance_to_aperture(f_orbit, particle_at, f_ele, f_no_aperture_here)

  no_aperture_here = f_no_aperture_here
end subroutine
subroutine fortran_do_mode_flip (ele, err_flag) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call c_f_pointer(ele, f_ele)
  call do_mode_flip(f_ele, f_err_flag)

  err_flag = f_err_flag
end subroutine
subroutine fortran_dpc_given_de (pc_old, mass, dE, dpc) bind(c)

  real(c_double) :: pc_old  ! 0D_NOT_real
  real(c_double) :: mass  ! 0D_NOT_real
  real(c_double) :: dE  ! 0D_NOT_real
  real(c_double) :: dpc  ! 0D_NOT_real
  dpc = dpc_given_de(pc_old, mass, dE)

end subroutine
subroutine fortran_drift_and_pipe_track_methods_adjustment (lat) bind(c)

  use bmad_struct, only: lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  call c_f_pointer(lat, f_lat)
  call drift_and_pipe_track_methods_adjustment(f_lat)

end subroutine
subroutine fortran_drift_multipass_name_correction (lat) bind(c)

  use bmad_struct, only: lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  call c_f_pointer(lat, f_lat)
  call drift_multipass_name_correction(f_lat)

end subroutine
subroutine fortran_drift_orbit_time (orbit, beta0, delta_s, delta_t) bind(c)

  use bmad_struct, only: coord_struct
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  real(c_double) :: beta0  ! 0D_NOT_real
  real(c_double), optional :: delta_s  ! 0D_NOT_real
  real(c_double), optional :: delta_t  ! 0D_NOT_real
  call c_f_pointer(orbit, f_orbit)
  call drift_orbit_time(f_orbit, beta0, delta_s, delta_t)

end subroutine
subroutine fortran_drift_particle_to_s (p, s, branch) bind(c)

  use bmad_struct, only: branch_struct, coord_struct
  type(c_ptr), value :: p  ! 0D_NOT_type
  type(coord_struct), pointer :: f_p
  real(c_double) :: s  ! 0D_NOT_real
  type(c_ptr), value :: branch  ! 0D_NOT_type
  type(branch_struct), pointer :: f_branch
  call c_f_pointer(p, f_p)
  call c_f_pointer(branch, f_branch)
  call drift_particle_to_s(f_p, s, f_branch)

end subroutine
subroutine fortran_drift_particle_to_t (p, t, branch) bind(c)

  use bmad_struct, only: branch_struct, coord_struct
  type(c_ptr), value :: p  ! 0D_NOT_type
  type(coord_struct), pointer :: f_p
  real(c_double) :: t  ! 0D_NOT_real
  type(c_ptr), value :: branch  ! 0D_NOT_type
  type(branch_struct), pointer :: f_branch
  call c_f_pointer(p, f_p)
  call c_f_pointer(branch, f_branch)
  call drift_particle_to_t(f_p, t, f_branch)

end subroutine
subroutine fortran_dspline_len (s_chord0, s_chord1, spline, dtheta_ref, dlen) bind(c)

  use spline_mod, only: spline_struct
  real(c_double) :: s_chord0  ! 0D_NOT_real
  real(c_double) :: s_chord1  ! 0D_NOT_real
  type(c_ptr), value :: spline  ! 0D_NOT_type
  type(spline_struct), pointer :: f_spline
  real(c_double), optional :: dtheta_ref  ! 0D_NOT_real
  real(c_double) :: dlen  ! 0D_NOT_real
  call c_f_pointer(spline, f_spline)
  dlen = dspline_len(s_chord0, s_chord1, f_spline, dtheta_ref)

end subroutine
subroutine fortran_dynamic_aperture_point (branch, ele0, orb0, theta_xy, ap_param, ap_point, &
    ix_angle, check_xy_init) bind(c)

  use bmad_struct, only: aperture_param_struct, aperture_point_struct, branch_struct, coord_struct, ele_struct
  type(c_ptr), value :: branch  ! 0D_NOT_type
  type(branch_struct), pointer :: f_branch
  type(c_ptr), value :: ele0  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele0
  type(c_ptr), value :: orb0  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orb0
  real(c_double) :: theta_xy  ! 0D_NOT_real
  type(c_ptr), value :: ap_param  ! 0D_NOT_type
  type(aperture_param_struct), pointer :: f_ap_param
  type(c_ptr), value :: ap_point  ! 0D_NOT_type
  type(aperture_point_struct), pointer :: f_ap_point
  integer(c_int) :: ix_angle  ! 0D_NOT_integer
  logical(c_bool), optional :: check_xy_init  ! 0D_NOT_logical
  logical, target :: f_check_xy_init
  logical, pointer :: f_check_xy_init_ptr
  call c_f_pointer(branch, f_branch)
  call c_f_pointer(ele0, f_ele0)
  call c_f_pointer(orb0, f_orb0)
  call c_f_pointer(ap_param, f_ap_param)
  call c_f_pointer(ap_point, f_ap_point)
  call opt_logical_in(check_xy_init, f_check_xy_init, f_check_xy_init_ptr)
  call dynamic_aperture_point(f_branch, f_ele0, f_orb0, theta_xy, f_ap_param, f_ap_point, &
      ix_angle, f_check_xy_init_ptr)

end subroutine
subroutine fortran_dynamic_aperture_scan (aperture_scan, aperture_param, pz_start, lat, &
    print_timing) bind(c)

  use bmad_struct, only: aperture_param_struct, aperture_scan_struct, lat_struct
  type(c_ptr), intent(in), value :: aperture_scan
  type(aperture_scan_struct_container_alloc), pointer :: f_aperture_scan
  type(c_ptr), value :: aperture_param  ! 0D_NOT_type
  type(aperture_param_struct), pointer :: f_aperture_param
  type(array_descriptor_t), intent(in) :: pz_start
  real(rp), pointer :: f_pz_start(:)
  real(c_double), pointer :: f_pz_start_ptr(:)
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  logical(c_bool), optional :: print_timing  ! 0D_NOT_logical
  logical, target :: f_print_timing
  logical, pointer :: f_print_timing_ptr
  nullify(f_aperture_scan)
  if (c_associated(aperture_scan))   call c_f_pointer(aperture_scan, f_aperture_scan)
  call c_f_pointer(aperture_param, f_aperture_param)
  !! general array (1D_NOT_real) in
  if (c_associated(pz_start%data_ptr)) then
    call c_f_pointer(pz_start%data_ptr, f_pz_start_ptr, [pz_start%dims(1)])
    f_pz_start => f_pz_start_ptr
  else
    f_pz_start => null()
  endif
  call c_f_pointer(lat, f_lat)
  call opt_logical_in(print_timing, f_print_timing, f_print_timing_ptr)
  call dynamic_aperture_scan(f_aperture_scan%data, f_aperture_param, f_pz_start, f_lat, &
      f_print_timing_ptr)

end subroutine
subroutine fortran_e_accel_field (ele, voltage_or_gradient, bmad_standard_tracking, field) &
    bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  integer(c_int) :: voltage_or_gradient  ! 0D_NOT_integer
  logical(c_bool), optional :: bmad_standard_tracking  ! 0D_NOT_logical
  logical, target :: f_bmad_standard_tracking
  logical, pointer :: f_bmad_standard_tracking_ptr
  real(c_double) :: field  ! 0D_NOT_real
  call c_f_pointer(ele, f_ele)
  call opt_logical_in(bmad_standard_tracking, f_bmad_standard_tracking, f_bmad_standard_tracking_ptr)
  field = e_accel_field(f_ele, voltage_or_gradient, f_bmad_standard_tracking_ptr)

end subroutine
subroutine fortran_e_crit_photon (gamma, g_bend, E_crit) bind(c)

  real(c_double) :: gamma  ! 0D_NOT_real
  real(c_double) :: g_bend  ! 0D_NOT_real
  real(c_double) :: E_crit  ! 0D_NOT_real
  E_crit = e_crit_photon(gamma, g_bend)

end subroutine
subroutine fortran_eigen_decomp_6mat (mat, eval, evec, err_flag, tunes) bind(c)

  type(array_descriptor_t), intent(in) :: mat
  real(rp) :: f_mat(6,6)
  real(c_double), pointer :: f_mat_ptr(:)
  type(array_descriptor_t), intent(in) :: eval
  complex(rp) :: f_eval(6)
  complex(c_double_complex), pointer :: f_eval_ptr(:)
  type(array_descriptor_t), intent(in) :: evec
  complex(rp) :: f_evec(6,6)
  complex(c_double_complex), pointer :: f_evec_ptr(:)
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  type(array_descriptor_t), intent(in) :: tunes
  real(rp) :: f_tunes(3)
  real(c_double), pointer :: f_tunes_ptr(:)
  !! general array (2D_NOT_real) in
  if (c_associated(mat%data_ptr)) then
    call c_f_pointer(mat%data_ptr, f_mat_ptr, [product(mat%dims(1:mat%rank))])
    call vec2mat(f_mat_ptr, f_mat)
  else
    f_mat_ptr => null()
  endif
  !! general array (1D_NOT_complex) out
  if (c_associated(eval%data_ptr)) then
    call c_f_pointer(eval%data_ptr, f_eval_ptr, [eval%dims(1)])
    ! output-only
  else
    f_eval_ptr => null()
  endif
  !! general array (2D_NOT_complex) out
  if (c_associated(evec%data_ptr)) then
    call c_f_pointer(evec%data_ptr, f_evec_ptr, [product(evec%dims(1:evec%rank))])
    ! output-only
  else
    f_evec_ptr => null()
  endif
  !! general array (1D_NOT_real) out
  if (c_associated(tunes%data_ptr)) then
    call c_f_pointer(tunes%data_ptr, f_tunes_ptr, [tunes%dims(1)])
    ! output-only
  else
    f_tunes_ptr => null()
  endif
  call eigen_decomp_6mat(f_mat, f_eval, f_evec, f_err_flag, f_tunes)

  ! out: f_eval 1D_NOT_complex
  if (c_associated(eval%data_ptr)) then
    call c_f_pointer(eval%data_ptr, f_eval_ptr, [eval%dims(1)])
    f_eval_ptr = f_eval(:)
  endif
  ! out: f_evec 2D_NOT_complex
  if (c_associated(evec%data_ptr)) f_evec_ptr = mat2vec(f_evec, product(evec%dims(1:evec%rank)))
  err_flag = f_err_flag
  ! out: f_tunes 1D_NOT_real
  if (c_associated(tunes%data_ptr)) then
    call c_f_pointer(tunes%data_ptr, f_tunes_ptr, [tunes%dims(1)])
    f_tunes_ptr = f_tunes(:)
  endif
end subroutine
subroutine fortran_ele_compute_ref_energy_and_time (ele0, ele, param, err_flag) bind(c)

  use bmad_struct, only: ele_struct, lat_param_struct
  type(c_ptr), value :: ele0  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele0
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call c_f_pointer(ele0, f_ele0)
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  f_err_flag = err_flag
  call ele_compute_ref_energy_and_time(f_ele0, f_ele, f_param, f_err_flag)

end subroutine
subroutine fortran_ele_equal_ele (ele_out, ele_in) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele_out  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele_out
  type(c_ptr), value :: ele_in  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele_in
  call c_f_pointer(ele_out, f_ele_out)
  call c_f_pointer(ele_in, f_ele_in)
  call ele_equal_ele(f_ele_out, f_ele_in)

end subroutine
subroutine fortran_ele_equals_ele (ele_out, ele_in, update_nametable) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele_out  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele_out
  type(c_ptr), value :: ele_in  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele_in
  logical(c_bool) :: update_nametable  ! 0D_NOT_logical
  logical :: f_update_nametable
  call c_f_pointer(ele_out, f_ele_out)
  call c_f_pointer(ele_in, f_ele_in)
  f_update_nametable = update_nametable
  call ele_equals_ele(f_ele_out, f_ele_in, f_update_nametable)

end subroutine
subroutine fortran_ele_finalizer (ele) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  call c_f_pointer(ele, f_ele)
  call ele_finalizer(f_ele)

end subroutine
subroutine fortran_ele_full_name (ele, template_, str) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  character(kind=c_char), optional :: template_(*)
  character(len=4096), target :: f_template
  character(len=4096), pointer :: f_template_call_ptr
  character(kind=c_char) :: str(*)
  character(len=4096), target :: f_str
  call c_f_pointer(ele, f_ele)
  call opt_str_in(template_, f_template, f_template_call_ptr, .true.)
  f_str = ele_full_name(f_ele, f_template_call_ptr)

  call to_c_str(f_str, str)
end subroutine
subroutine fortran_ele_geometry (floor_start, ele, floor_end, len_scale, ignore_patch_err) &
    bind(c)

  use bmad_struct, only: ele_struct, floor_position_struct
  type(c_ptr), value :: floor_start  ! 0D_NOT_type
  type(floor_position_struct), pointer :: f_floor_start
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: floor_end  ! 0D_NOT_type
  type(floor_position_struct), pointer :: f_floor_end
  real(c_double), optional :: len_scale  ! 0D_NOT_real
  logical(c_bool), optional :: ignore_patch_err  ! 0D_NOT_logical
  logical, target :: f_ignore_patch_err
  logical, pointer :: f_ignore_patch_err_ptr
  call c_f_pointer(floor_start, f_floor_start)
  call c_f_pointer(ele, f_ele)
  nullify(f_floor_end)
  if (c_associated(floor_end))   call c_f_pointer(floor_end, f_floor_end)
  call opt_logical_in(ignore_patch_err, f_ignore_patch_err, f_ignore_patch_err_ptr)
  call ele_geometry(f_floor_start, f_ele, f_floor_end, len_scale, f_ignore_patch_err_ptr)

end subroutine
subroutine fortran_ele_geometry_with_misalignments (ele, len_scale, floor) bind(c)

  use bmad_struct, only: ele_struct, floor_position_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  real(c_double), optional :: len_scale  ! 0D_NOT_real
  type(c_ptr), value :: floor  ! 0D_NOT_type
  type(floor_position_struct), pointer :: f_floor
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(floor, f_floor)
  f_floor = ele_geometry_with_misalignments(f_ele, len_scale)

end subroutine
subroutine fortran_ele_has_constant_ds_dt_ref (ele, is_const) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  logical(c_bool) :: is_const  ! 0D_NOT_logical
  call c_f_pointer(ele, f_ele)
  is_const = ele_has_constant_ds_dt_ref(f_ele)

end subroutine
subroutine fortran_ele_has_nonzero_kick (ele, has_kick) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  logical(c_bool) :: has_kick  ! 0D_NOT_logical
  call c_f_pointer(ele, f_ele)
  has_kick = ele_has_nonzero_kick(f_ele)

end subroutine
subroutine fortran_ele_has_nonzero_offset (ele, has_offset) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  logical(c_bool) :: has_offset  ! 0D_NOT_logical
  call c_f_pointer(ele, f_ele)
  has_offset = ele_has_nonzero_offset(f_ele)

end subroutine
subroutine fortran_ele_is_monitor (ele, print_warning, is_monitor) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  logical(c_bool), optional :: print_warning  ! 0D_NOT_logical
  logical, target :: f_print_warning
  logical, pointer :: f_print_warning_ptr
  logical(c_bool) :: is_monitor  ! 0D_NOT_logical
  call c_f_pointer(ele, f_ele)
  call opt_logical_in(print_warning, f_print_warning, f_print_warning_ptr)
  is_monitor = ele_is_monitor(f_ele, f_print_warning_ptr)

end subroutine
subroutine fortran_ele_loc (ele, loc) bind(c)

  use bmad_struct, only: ele_struct, lat_ele_loc_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: loc  ! 0D_NOT_type
  type(lat_ele_loc_struct), pointer :: f_loc
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(loc, f_loc)
  f_loc = ele_loc(f_ele)

end subroutine
subroutine fortran_ele_loc_name (ele, show_branch0, parens, str) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  logical(c_bool), optional :: show_branch0  ! 0D_NOT_logical
  logical, target :: f_show_branch0
  logical, pointer :: f_show_branch0_ptr
  character(kind=c_char), optional :: parens(*)
  character(len=4096), target :: f_parens
  character(len=4096), pointer :: f_parens_call_ptr
  character(kind=c_char) :: str(*)
  character(len=4096), target :: f_str
  call c_f_pointer(ele, f_ele)
  call opt_logical_in(show_branch0, f_show_branch0, f_show_branch0_ptr)
  call opt_str_in(parens, f_parens, f_parens_call_ptr, .true.)
  f_str = ele_loc_name(f_ele, f_show_branch0_ptr, f_parens_call_ptr)

  call to_c_str(f_str, str)
end subroutine
subroutine fortran_ele_misalignment_l_s_calc (ele, L_mis, S_mis) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(array_descriptor_t), intent(in) :: L_mis
  real(rp) :: f_L_mis(3)
  real(c_double), pointer :: f_L_mis_ptr(:)
  type(array_descriptor_t), intent(in) :: S_mis
  real(rp) :: f_S_mis(3,3)
  real(c_double), pointer :: f_S_mis_ptr(:)
  call c_f_pointer(ele, f_ele)
  !! general array (1D_NOT_real) out
  if (c_associated(L_mis%data_ptr)) then
    call c_f_pointer(L_mis%data_ptr, f_L_mis_ptr, [L_mis%dims(1)])
    ! output-only
  else
    f_L_mis_ptr => null()
  endif
  !! general array (2D_NOT_real) out
  if (c_associated(S_mis%data_ptr)) then
    call c_f_pointer(S_mis%data_ptr, f_S_mis_ptr, [product(S_mis%dims(1:S_mis%rank))])
    ! output-only
  else
    f_S_mis_ptr => null()
  endif
  call ele_misalignment_l_s_calc(f_ele, f_L_mis, f_S_mis)

  ! out: f_L_mis 1D_NOT_real
  if (c_associated(L_mis%data_ptr)) then
    call c_f_pointer(L_mis%data_ptr, f_L_mis_ptr, [L_mis%dims(1)])
    f_L_mis_ptr = f_L_mis(:)
  endif
  ! out: f_S_mis 2D_NOT_real
  if (c_associated(S_mis%data_ptr)) f_S_mis_ptr = mat2vec(f_S_mis, product(S_mis%dims(1:S_mis%rank)))
end subroutine
subroutine fortran_ele_nametable_index (ele, ix_nt) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  integer(c_int) :: ix_nt  ! 0D_NOT_integer
  call c_f_pointer(ele, f_ele)
  ix_nt = ele_nametable_index(f_ele)

end subroutine
subroutine fortran_ele_order_calc (lat, order) bind(c)

  use bmad_struct, only: lat_ele_order_struct, lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  type(c_ptr), value :: order  ! 0D_NOT_type
  type(lat_ele_order_struct), pointer :: f_order
  call c_f_pointer(lat, f_lat)
  call c_f_pointer(order, f_order)
  call ele_order_calc(f_lat, f_order)

end subroutine
subroutine fortran_ele_reference_energy_correction (ele, orbit, particle_at, mat6, make_matrix) &
    bind(c)

  use bmad_struct, only: coord_struct, ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  integer(c_int) :: particle_at  ! 0D_NOT_integer
  type(array_descriptor_t), intent(in) :: mat6
  real(rp) :: f_mat6(6,6)
  real(c_double), pointer :: f_mat6_ptr(:)
  logical(c_bool), optional :: make_matrix  ! 0D_NOT_logical
  logical, target :: f_make_matrix
  logical, pointer :: f_make_matrix_ptr
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(orbit, f_orbit)
  !! general array (2D_NOT_real) inout
  if (c_associated(mat6%data_ptr)) then
    call c_f_pointer(mat6%data_ptr, f_mat6_ptr, [product(mat6%dims(1:mat6%rank))])
    call vec2mat(f_mat6_ptr, f_mat6)
  else
    f_mat6_ptr => null()
  endif
  call opt_logical_in(make_matrix, f_make_matrix, f_make_matrix_ptr)
  call ele_reference_energy_correction(f_ele, f_orbit, particle_at, f_mat6, f_make_matrix_ptr)

end subroutine
subroutine fortran_ele_rf_step_index (E_ref, s_rel, ele, ix_step) bind(c)

  use bmad_struct, only: ele_struct
  real(c_double) :: E_ref  ! 0D_NOT_real
  real(c_double) :: s_rel  ! 0D_NOT_real
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  integer(c_int) :: ix_step  ! 0D_NOT_integer
  call c_f_pointer(ele, f_ele)
  ix_step = ele_rf_step_index(E_ref, s_rel, f_ele)

end subroutine
subroutine fortran_ele_to_fibre (ele, ptc_fibre, use_offsets, err_flag, integ_order, steps, &
    for_layout, ref_in) bind(c)

  use bmad_struct, only: coord_struct, ele_struct
  use definition, only: fibre
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr) :: ptc_fibre  ! 0D_PTR_type
  type(fibre), pointer :: f_ptc_fibre
  logical(c_bool) :: use_offsets  ! 0D_NOT_logical
  logical :: f_use_offsets
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  integer(c_int), optional :: integ_order  ! 0D_NOT_integer
  integer(c_int), optional :: steps  ! 0D_NOT_integer
  logical(c_bool), optional :: for_layout  ! 0D_NOT_logical
  logical, target :: f_for_layout
  logical, pointer :: f_for_layout_ptr
  type(c_ptr), value :: ref_in  ! 0D_NOT_type
  type(coord_struct), pointer :: f_ref_in
  call c_f_pointer(ele, f_ele)
  nullify(f_ptc_fibre)
  if (c_associated(ptc_fibre))   call c_f_pointer(ptc_fibre, f_ptc_fibre)
  f_use_offsets = use_offsets
  call opt_logical_in(for_layout, f_for_layout, f_for_layout_ptr)
  nullify(f_ref_in)
  if (c_associated(ref_in))   call c_f_pointer(ref_in, f_ref_in)
  call ele_to_fibre(f_ele, f_ptc_fibre, f_use_offsets, f_err_flag, integ_order, steps, &
      f_for_layout_ptr, f_ref_in)

  ! out: f_ptc_fibre 0D_PTR_type
  ptc_fibre = c_loc(f_ptc_fibre)
  err_flag = f_err_flag
end subroutine
subroutine fortran_ele_to_ptc_magnetic_bn_an (ele, bn, an, n_max, crab_bn1) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(array_descriptor_t), intent(in) :: bn
  real(rp), pointer :: f_bn(:)
  real(c_double), pointer :: f_bn_ptr(:)
  type(array_descriptor_t), intent(in) :: an
  real(rp), pointer :: f_an(:)
  real(c_double), pointer :: f_an_ptr(:)
  integer(c_int) :: n_max  ! 0D_NOT_integer
  real(c_double) :: crab_bn1  ! 0D_NOT_real
  call c_f_pointer(ele, f_ele)
  !! general array (1D_NOT_real) inout
  if (c_associated(bn%data_ptr)) then
    call c_f_pointer(bn%data_ptr, f_bn_ptr, [bn%dims(1)])
    f_bn => f_bn_ptr
  else
    f_bn => null()
  endif
  !! general array (1D_NOT_real) inout
  if (c_associated(an%data_ptr)) then
    call c_f_pointer(an%data_ptr, f_an_ptr, [an%dims(1)])
    f_an => f_an_ptr
  else
    f_an => null()
  endif
  call ele_to_ptc_magnetic_bn_an(f_ele, f_bn, f_an, n_max, crab_bn1)

end subroutine
subroutine fortran_ele_to_spin_taylor (ele, param, orb0) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  type(c_ptr), value :: orb0  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orb0
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  call c_f_pointer(orb0, f_orb0)
  call ele_to_spin_taylor(f_ele, f_param, f_orb0)

end subroutine
subroutine fortran_ele_to_taylor (ele, orb0, taylor_map_includes_offsets, include_damping, &
    orbital_taylor, spin_taylor) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, taylor_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: orb0  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orb0
  logical(c_bool), optional :: taylor_map_includes_offsets  ! 0D_NOT_logical
  logical, target :: f_taylor_map_includes_offsets
  logical, pointer :: f_taylor_map_includes_offsets_ptr
  logical(c_bool), optional :: include_damping  ! 0D_NOT_logical
  logical, target :: f_include_damping
  logical, pointer :: f_include_damping_ptr
  type(array_descriptor_t), intent(in) :: orbital_taylor
  type(taylor_struct), pointer :: f_orbital_taylor(:)
  type(taylor_struct), pointer :: f_orbital_taylor_ptr(:)
  type(array_descriptor_t), intent(in) :: spin_taylor
  type(taylor_struct), pointer :: f_spin_taylor(:)
  type(taylor_struct), pointer :: f_spin_taylor_ptr(:)
  call c_f_pointer(ele, f_ele)
  nullify(f_orb0)
  if (c_associated(orb0))   call c_f_pointer(orb0, f_orb0)
  call opt_logical_in(taylor_map_includes_offsets, f_taylor_map_includes_offsets, f_taylor_map_includes_offsets_ptr)
  call opt_logical_in(include_damping, f_include_damping, f_include_damping_ptr)
  !! type array (1D_NOT_type)
  if (c_associated(orbital_taylor%data_ptr)) then
    call c_f_pointer(orbital_taylor%data_ptr, f_orbital_taylor_ptr, [orbital_taylor%dims(1)])
    f_orbital_taylor => f_orbital_taylor_ptr
  else
    f_orbital_taylor => null()
  endif
  !! type array (1D_NOT_type)
  if (c_associated(spin_taylor%data_ptr)) then
    call c_f_pointer(spin_taylor%data_ptr, f_spin_taylor_ptr, [spin_taylor%dims(1)])
    f_spin_taylor(0:) => f_spin_taylor_ptr
  else
    f_spin_taylor => null()
  endif
  call ele_to_taylor(f_ele, f_orb0, f_taylor_map_includes_offsets_ptr, f_include_damping_ptr, &
      f_orbital_taylor, f_spin_taylor)

  ! out: f_orbital_taylor 1D_NOT_type
  ! TODO may require output conversion? 1D_NOT_type
  ! out: f_spin_taylor 1D_NOT_type
  ! TODO may require output conversion? 1D_NOT_type
end subroutine
subroutine fortran_ele_unique_name (ele, order, unique_name) bind(c)

  use bmad_struct, only: ele_struct, lat_ele_order_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: order  ! 0D_NOT_type
  type(lat_ele_order_struct), pointer :: f_order
  character(kind=c_char) :: unique_name(*)
  character(len=4096), target :: f_unique_name
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(order, f_order)
  f_unique_name = ele_unique_name(f_ele, f_order)

  call to_c_str(f_unique_name, unique_name)
end subroutine
subroutine fortran_ele_value_has_changed (ele, list, abs_tol, set_old, has_changed) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(array_descriptor_t), intent(in) :: list
  integer, pointer :: f_list(:)
  integer(c_int), pointer :: f_list_ptr(:)
  type(array_descriptor_t), intent(in) :: abs_tol
  real(rp), pointer :: f_abs_tol(:)
  real(c_double), pointer :: f_abs_tol_ptr(:)
  logical(c_bool) :: set_old  ! 0D_NOT_logical
  logical :: f_set_old
  logical(c_bool) :: has_changed  ! 0D_NOT_logical
  call c_f_pointer(ele, f_ele)
  !! general array (1D_NOT_integer) in
  if (c_associated(list%data_ptr)) then
    call c_f_pointer(list%data_ptr, f_list_ptr, [list%dims(1)])
    f_list => f_list_ptr
  else
    f_list => null()
  endif
  !! general array (1D_NOT_real) in
  if (c_associated(abs_tol%data_ptr)) then
    call c_f_pointer(abs_tol%data_ptr, f_abs_tol_ptr, [abs_tol%dims(1)])
    f_abs_tol => f_abs_tol_ptr
  else
    f_abs_tol => null()
  endif
  f_set_old = set_old
  has_changed = ele_value_has_changed(f_ele, f_list, f_abs_tol, f_set_old)

end subroutine
subroutine fortran_ele_vec_equal_ele_vec (ele1, ele2) bind(c)

  use bmad_struct, only: ele_struct
  type(array_descriptor_t), intent(in) :: ele1
  type(ele_struct), pointer :: f_ele1(:)
  type(ele_struct), pointer :: f_ele1_ptr(:)
  type(array_descriptor_t), intent(in) :: ele2
  type(ele_struct), pointer :: f_ele2(:)
  type(ele_struct), pointer :: f_ele2_ptr(:)
  !! type array (1D_NOT_type)
  if (c_associated(ele1%data_ptr)) then
    call c_f_pointer(ele1%data_ptr, f_ele1_ptr, [ele1%dims(1)])
    f_ele1 => f_ele1_ptr
  else
    f_ele1 => null()
  endif
  !! type array (1D_NOT_type)
  if (c_associated(ele2%data_ptr)) then
    call c_f_pointer(ele2%data_ptr, f_ele2_ptr, [ele2%dims(1)])
    f_ele2 => f_ele2_ptr
  else
    f_ele2 => null()
  endif
  call ele_vec_equal_ele_vec(f_ele1, f_ele2)

end subroutine
subroutine fortran_elec_multipole_field (a, b, n, coord, Ex, Ey, dE, compute_dE) bind(c)

  use bmad_struct, only: coord_struct
  real(c_double) :: a  ! 0D_NOT_real
  real(c_double) :: b  ! 0D_NOT_real
  integer(c_int) :: n  ! 0D_NOT_integer
  type(c_ptr), value :: coord  ! 0D_NOT_type
  type(coord_struct), pointer :: f_coord
  real(c_double) :: Ex  ! 0D_NOT_real
  real(c_double) :: Ey  ! 0D_NOT_real
  type(array_descriptor_t), intent(in) :: dE
  real(rp) :: f_dE(2,2)
  real(c_double), pointer :: f_dE_ptr(:)
  logical(c_bool) :: compute_dE  ! 0D_NOT_logical
  logical :: f_compute_dE
  call c_f_pointer(coord, f_coord)
  !! general array (2D_NOT_real) out
  if (c_associated(dE%data_ptr)) then
    call c_f_pointer(dE%data_ptr, f_dE_ptr, [product(dE%dims(1:dE%rank))])
    ! output-only
  else
    f_dE_ptr => null()
  endif
  call elec_multipole_field(a, b, n, f_coord, Ex, Ey, f_dE, f_compute_dE)

  ! out: f_dE 2D_NOT_real
  if (c_associated(dE%data_ptr)) f_dE_ptr = mat2vec(f_dE, product(dE%dims(1:dE%rank)))
  compute_dE = f_compute_dE
end subroutine
subroutine fortran_element_at_s_branch (branch, s, choose_max, err_flag, s_eff, position, &
    print_err, ix_ele) bind(c)

  use bmad_struct, only: branch_struct, coord_struct
  type(c_ptr), value :: branch  ! 0D_NOT_type
  type(branch_struct), pointer :: f_branch
  real(c_double) :: s  ! 0D_NOT_real
  logical(c_bool) :: choose_max  ! 0D_NOT_logical
  logical :: f_choose_max
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  real(c_double) :: s_eff  ! 0D_NOT_real
  type(c_ptr), value :: position  ! 0D_NOT_type
  type(coord_struct), pointer :: f_position
  logical(c_bool), optional :: print_err  ! 0D_NOT_logical
  logical, target :: f_print_err
  logical, pointer :: f_print_err_ptr
  integer(c_int) :: ix_ele  ! 0D_NOT_integer
  call c_f_pointer(branch, f_branch)
  f_choose_max = choose_max
  nullify(f_position)
  if (c_associated(position))   call c_f_pointer(position, f_position)
  call opt_logical_in(print_err, f_print_err, f_print_err_ptr)
  ix_ele = element_at_s(f_branch, s, f_choose_max, f_err_flag, s_eff, f_position, &
      f_print_err_ptr)

  err_flag = f_err_flag
end subroutine
subroutine fortran_element_at_s_lat (lat, s, choose_max, ix_branch, err_flag, s_eff, position, &
    print_err, ix_ele) bind(c)

  use bmad_struct, only: coord_struct, lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  real(c_double) :: s  ! 0D_NOT_real
  logical(c_bool) :: choose_max  ! 0D_NOT_logical
  logical :: f_choose_max
  integer(c_int), optional :: ix_branch  ! 0D_NOT_integer
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  real(c_double) :: s_eff  ! 0D_NOT_real
  type(c_ptr), value :: position  ! 0D_NOT_type
  type(coord_struct), pointer :: f_position
  logical(c_bool), optional :: print_err  ! 0D_NOT_logical
  logical, target :: f_print_err
  logical, pointer :: f_print_err_ptr
  integer(c_int) :: ix_ele  ! 0D_NOT_integer
  call c_f_pointer(lat, f_lat)
  f_choose_max = choose_max
  nullify(f_position)
  if (c_associated(position))   call c_f_pointer(position, f_position)
  call opt_logical_in(print_err, f_print_err, f_print_err_ptr)
  ix_ele = element_at_s(f_lat, s, f_choose_max, ix_branch, f_err_flag, s_eff, f_position, &
      f_print_err_ptr)

  err_flag = f_err_flag
end subroutine
subroutine fortran_element_slice_iterator (ele, param, i_slice, n_slice_tot, sliced_ele, &
    s_start, s_end) bind(c)

  use bmad_struct, only: ele_struct, lat_param_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  integer(c_int) :: i_slice  ! 0D_NOT_integer
  integer(c_int) :: n_slice_tot  ! 0D_NOT_integer
  type(c_ptr), value :: sliced_ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_sliced_ele
  real(c_double), optional :: s_start  ! 0D_NOT_real
  real(c_double), optional :: s_end  ! 0D_NOT_real
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  call c_f_pointer(sliced_ele, f_sliced_ele)
  call element_slice_iterator(f_ele, f_param, i_slice, n_slice_tot, f_sliced_ele, s_start, &
      s_end)

end subroutine
subroutine fortran_ellipinc_test () bind(c)

  call ellipinc_test()

end subroutine
subroutine fortran_em_field_calc (ele, param, s_pos, orbit, local_ref_frame, field, &
    calc_dfield, err_flag, calc_potential, use_overlap, grid_allow_s_out_of_bounds, rf_time, &
    used_eles, print_err, original_ele) bind(c)

  use bmad_struct, only: coord_struct, ele_pointer_struct, ele_struct, em_field_struct, lat_param_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  real(c_double) :: s_pos  ! 0D_NOT_real
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  logical(c_bool) :: local_ref_frame  ! 0D_NOT_logical
  logical :: f_local_ref_frame
  type(c_ptr), value :: field  ! 0D_NOT_type
  type(em_field_struct), pointer :: f_field
  logical(c_bool), optional :: calc_dfield  ! 0D_NOT_logical
  logical, target :: f_calc_dfield
  logical, pointer :: f_calc_dfield_ptr
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  logical(c_bool), optional :: calc_potential  ! 0D_NOT_logical
  logical, target :: f_calc_potential
  logical, pointer :: f_calc_potential_ptr
  logical(c_bool), optional :: use_overlap  ! 0D_NOT_logical
  logical, target :: f_use_overlap
  logical, pointer :: f_use_overlap_ptr
  logical(c_bool), optional :: grid_allow_s_out_of_bounds  ! 0D_NOT_logical
  logical, target :: f_grid_allow_s_out_of_bounds
  logical, pointer :: f_grid_allow_s_out_of_bounds_ptr
  real(c_double), optional :: rf_time  ! 0D_NOT_real
  type(c_ptr), intent(in), value :: used_eles
  type(ele_pointer_struct_container_alloc), pointer :: f_used_eles
  logical(c_bool), optional :: print_err  ! 0D_NOT_logical
  logical, target :: f_print_err
  logical, pointer :: f_print_err_ptr
  type(c_ptr), value :: original_ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_original_ele
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  call c_f_pointer(orbit, f_orbit)
  f_local_ref_frame = local_ref_frame
  call c_f_pointer(field, f_field)
  call opt_logical_in(calc_dfield, f_calc_dfield, f_calc_dfield_ptr)
  call opt_logical_in(calc_potential, f_calc_potential, f_calc_potential_ptr)
  call opt_logical_in(use_overlap, f_use_overlap, f_use_overlap_ptr)
  call opt_logical_in(grid_allow_s_out_of_bounds, f_grid_allow_s_out_of_bounds, f_grid_allow_s_out_of_bounds_ptr)
  nullify(f_used_eles)
  if (c_associated(used_eles))   call c_f_pointer(used_eles, f_used_eles)
  call opt_logical_in(print_err, f_print_err, f_print_err_ptr)
  nullify(f_original_ele)
  if (c_associated(original_ele))   call c_f_pointer(original_ele, f_original_ele)
  call em_field_calc(f_ele, f_param, s_pos, f_orbit, f_local_ref_frame, f_field, &
      f_calc_dfield_ptr, f_err_flag, f_calc_potential_ptr, f_use_overlap_ptr, &
      f_grid_allow_s_out_of_bounds_ptr, rf_time, f_used_eles%data, f_print_err_ptr, &
      f_original_ele)

  err_flag = f_err_flag
end subroutine
subroutine fortran_em_field_derivatives (ele, param, s_pos, orbit, local_ref_frame, dfield, &
    grid_allow_s_out_of_bounds, rf_time) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, em_field_struct, lat_param_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  real(c_double) :: s_pos  ! 0D_NOT_real
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  logical(c_bool) :: local_ref_frame  ! 0D_NOT_logical
  logical :: f_local_ref_frame
  type(c_ptr), value :: dfield  ! 0D_NOT_type
  type(em_field_struct), pointer :: f_dfield
  logical(c_bool), optional :: grid_allow_s_out_of_bounds  ! 0D_NOT_logical
  logical, target :: f_grid_allow_s_out_of_bounds
  logical, pointer :: f_grid_allow_s_out_of_bounds_ptr
  real(c_double), optional :: rf_time  ! 0D_NOT_real
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  call c_f_pointer(orbit, f_orbit)
  f_local_ref_frame = local_ref_frame
  call c_f_pointer(dfield, f_dfield)
  call opt_logical_in(grid_allow_s_out_of_bounds, f_grid_allow_s_out_of_bounds, f_grid_allow_s_out_of_bounds_ptr)
  call em_field_derivatives(f_ele, f_param, s_pos, f_orbit, f_local_ref_frame, f_dfield, &
      f_grid_allow_s_out_of_bounds_ptr, rf_time)

end subroutine
subroutine fortran_em_field_kick_vector_time (ele, param, rf_time, orbit, dvec_dt, err_flag, &
    print_err, extra_field) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, em_field_struct, lat_param_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  real(c_double) :: rf_time  ! 0D_NOT_real
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  type(array_descriptor_t), intent(in) :: dvec_dt
  real(rp) :: f_dvec_dt(10)
  real(c_double), pointer :: f_dvec_dt_ptr(:)
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  logical(c_bool), optional :: print_err  ! 0D_NOT_logical
  logical, target :: f_print_err
  logical, pointer :: f_print_err_ptr
  type(c_ptr), value :: extra_field  ! 0D_NOT_type
  type(em_field_struct), pointer :: f_extra_field
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  call c_f_pointer(orbit, f_orbit)
  !! general array (1D_NOT_real) out
  if (c_associated(dvec_dt%data_ptr)) then
    call c_f_pointer(dvec_dt%data_ptr, f_dvec_dt_ptr, [dvec_dt%dims(1)])
    ! output-only
  else
    f_dvec_dt_ptr => null()
  endif
  f_err_flag = err_flag
  call opt_logical_in(print_err, f_print_err, f_print_err_ptr)
  nullify(f_extra_field)
  if (c_associated(extra_field))   call c_f_pointer(extra_field, f_extra_field)
  call em_field_kick_vector_time(f_ele, f_param, rf_time, f_orbit, f_dvec_dt, f_err_flag, &
      f_print_err_ptr, f_extra_field)

  ! out: f_dvec_dt 1D_NOT_real
  if (c_associated(dvec_dt%data_ptr)) then
    call c_f_pointer(dvec_dt%data_ptr, f_dvec_dt_ptr, [dvec_dt%dims(1)])
    f_dvec_dt_ptr = f_dvec_dt(:)
  endif
end subroutine
subroutine fortran_em_field_plus_em_field (field1, field2, field_tot) bind(c)

  use bmad_struct, only: em_field_struct
  type(c_ptr), value :: field1  ! 0D_NOT_type
  type(em_field_struct), pointer :: f_field1
  type(c_ptr), value :: field2  ! 0D_NOT_type
  type(em_field_struct), pointer :: f_field2
  type(c_ptr), value :: field_tot  ! 0D_NOT_type
  type(em_field_struct), pointer :: f_field_tot
  call c_f_pointer(field1, f_field1)
  call c_f_pointer(field2, f_field2)
  call c_f_pointer(field_tot, f_field_tot)
  f_field_tot = em_field_plus_em_field(f_field1, f_field2)

end subroutine
subroutine fortran_emit_6d (ele_ref, include_opening_angle, mode, sigma_mat, closed_orbit, &
    rad_int_by_ele) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, normal_modes_struct, rad_int_all_ele_struct
  type(c_ptr), value :: ele_ref  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele_ref
  logical(c_bool) :: include_opening_angle  ! 0D_NOT_logical
  logical :: f_include_opening_angle
  type(c_ptr), value :: mode  ! 0D_NOT_type
  type(normal_modes_struct), pointer :: f_mode
  type(array_descriptor_t), intent(in) :: sigma_mat
  real(rp) :: f_sigma_mat(6,6)
  real(c_double), pointer :: f_sigma_mat_ptr(:)
  type(array_descriptor_t), intent(in) :: closed_orbit
  type(coord_struct), pointer :: f_closed_orbit(:)
  type(coord_struct), pointer :: f_closed_orbit_ptr(:)
  type(c_ptr), value :: rad_int_by_ele  ! 0D_NOT_type
  type(rad_int_all_ele_struct), pointer :: f_rad_int_by_ele
  call c_f_pointer(ele_ref, f_ele_ref)
  f_include_opening_angle = include_opening_angle
  call c_f_pointer(mode, f_mode)
  !! general array (2D_NOT_real) out
  if (c_associated(sigma_mat%data_ptr)) then
    call c_f_pointer(sigma_mat%data_ptr, f_sigma_mat_ptr, [product(sigma_mat%dims(1:sigma_mat%rank))])
    ! output-only
  else
    f_sigma_mat_ptr => null()
  endif
  !! type array (1D_NOT_type)
  if (c_associated(closed_orbit%data_ptr)) then
    call c_f_pointer(closed_orbit%data_ptr, f_closed_orbit_ptr, [closed_orbit%dims(1)])
    f_closed_orbit(0:) => f_closed_orbit_ptr
  else
    f_closed_orbit => null()
  endif
  nullify(f_rad_int_by_ele)
  if (c_associated(rad_int_by_ele))   call c_f_pointer(rad_int_by_ele, f_rad_int_by_ele)
  call emit_6d(f_ele_ref, f_include_opening_angle, f_mode, f_sigma_mat, f_closed_orbit, &
      f_rad_int_by_ele)

  ! out: f_sigma_mat 2D_NOT_real
  if (c_associated(sigma_mat%data_ptr)) f_sigma_mat_ptr = mat2vec(f_sigma_mat, product(sigma_mat%dims(1:sigma_mat%rank)))
end subroutine
subroutine fortran_energy_func (integ_prob, status, dE) bind(c)

  real(c_double) :: integ_prob  ! 0D_NOT_real
  integer(c_int) :: status  ! 0D_NOT_integer
  real(c_double) :: dE  ! 0D_NOT_real
  dE = energy_func(integ_prob, status)

end subroutine
subroutine fortran_entering_element (orbit, particle_at, is_entering) bind(c)

  use bmad_struct, only: coord_struct
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  integer(c_int) :: particle_at  ! 0D_NOT_integer
  logical(c_bool) :: is_entering  ! 0D_NOT_logical
  call c_f_pointer(orbit, f_orbit)
  is_entering = entering_element(f_orbit, particle_at)

end subroutine
subroutine fortran_envelope_radints (Lambda, Theta, Iota, alpha, emit) bind(c)

  type(array_descriptor_t), intent(in) :: Lambda
  complex(rp) :: f_Lambda(6,6)
  complex(c_double_complex), pointer :: f_Lambda_ptr(:)
  type(array_descriptor_t), intent(in) :: Theta
  complex(rp) :: f_Theta(6,6)
  complex(c_double_complex), pointer :: f_Theta_ptr(:)
  type(array_descriptor_t), intent(in) :: Iota
  complex(rp) :: f_Iota(6,6)
  complex(c_double_complex), pointer :: f_Iota_ptr(:)
  type(array_descriptor_t), intent(in) :: alpha
  real(rp) :: f_alpha(3)
  real(c_double), pointer :: f_alpha_ptr(:)
  type(array_descriptor_t), intent(in) :: emit
  real(rp) :: f_emit(3)
  real(c_double), pointer :: f_emit_ptr(:)
  !! general array (2D_NOT_complex) inout
  if (c_associated(Lambda%data_ptr)) then
    call c_f_pointer(Lambda%data_ptr, f_Lambda_ptr, [product(Lambda%dims(1:Lambda%rank))])
    call vec2mat(f_Lambda_ptr, f_Lambda)
  else
    f_Lambda_ptr => null()
  endif
  !! general array (2D_NOT_complex) inout
  if (c_associated(Theta%data_ptr)) then
    call c_f_pointer(Theta%data_ptr, f_Theta_ptr, [product(Theta%dims(1:Theta%rank))])
    call vec2mat(f_Theta_ptr, f_Theta)
  else
    f_Theta_ptr => null()
  endif
  !! general array (2D_NOT_complex) inout
  if (c_associated(Iota%data_ptr)) then
    call c_f_pointer(Iota%data_ptr, f_Iota_ptr, [product(Iota%dims(1:Iota%rank))])
    call vec2mat(f_Iota_ptr, f_Iota)
  else
    f_Iota_ptr => null()
  endif
  !! general array (1D_NOT_real) inout
  if (c_associated(alpha%data_ptr)) then
    call c_f_pointer(alpha%data_ptr, f_alpha_ptr, [alpha%dims(1)])
    f_alpha = f_alpha_ptr(:)
  else
    f_alpha_ptr => null()
  endif
  !! general array (1D_NOT_real) inout
  if (c_associated(emit%data_ptr)) then
    call c_f_pointer(emit%data_ptr, f_emit_ptr, [emit%dims(1)])
    f_emit = f_emit_ptr(:)
  else
    f_emit_ptr => null()
  endif
  call envelope_radints(f_Lambda, f_Theta, f_Iota, f_alpha, f_emit)

end subroutine
subroutine fortran_envelope_radints_ibs (Lambda, Theta, Iota, eles, alpha, emit, mode, &
    tail_cut, npart, species) bind(c)

  use bmad_struct, only: ele_struct, normal_modes_struct
  type(array_descriptor_t), intent(in) :: Lambda
  complex(rp) :: f_Lambda(6,6)
  complex(c_double_complex), pointer :: f_Lambda_ptr(:)
  type(array_descriptor_t), intent(in) :: Theta
  complex(rp) :: f_Theta(6,6)
  complex(c_double_complex), pointer :: f_Theta_ptr(:)
  type(array_descriptor_t), intent(in) :: Iota
  complex(rp) :: f_Iota(6,6)
  complex(c_double_complex), pointer :: f_Iota_ptr(:)
  type(array_descriptor_t), intent(in) :: eles
  type(ele_struct), pointer :: f_eles(:)
  type(ele_struct), pointer :: f_eles_ptr(:)
  type(array_descriptor_t), intent(in) :: alpha
  real(rp) :: f_alpha(3)
  real(c_double), pointer :: f_alpha_ptr(:)
  type(array_descriptor_t), intent(in) :: emit
  real(rp) :: f_emit(3)
  real(c_double), pointer :: f_emit_ptr(:)
  type(c_ptr), value :: mode  ! 0D_NOT_type
  type(normal_modes_struct), pointer :: f_mode
  logical(c_bool) :: tail_cut  ! 0D_NOT_logical
  logical :: f_tail_cut
  real(c_double) :: npart  ! 0D_NOT_real
  integer(c_int) :: species  ! 0D_NOT_integer
  !! general array (2D_NOT_complex) in
  if (c_associated(Lambda%data_ptr)) then
    call c_f_pointer(Lambda%data_ptr, f_Lambda_ptr, [product(Lambda%dims(1:Lambda%rank))])
    call vec2mat(f_Lambda_ptr, f_Lambda)
  else
    f_Lambda_ptr => null()
  endif
  !! general array (2D_NOT_complex) in
  if (c_associated(Theta%data_ptr)) then
    call c_f_pointer(Theta%data_ptr, f_Theta_ptr, [product(Theta%dims(1:Theta%rank))])
    call vec2mat(f_Theta_ptr, f_Theta)
  else
    f_Theta_ptr => null()
  endif
  !! general array (2D_NOT_complex) in
  if (c_associated(Iota%data_ptr)) then
    call c_f_pointer(Iota%data_ptr, f_Iota_ptr, [product(Iota%dims(1:Iota%rank))])
    call vec2mat(f_Iota_ptr, f_Iota)
  else
    f_Iota_ptr => null()
  endif
  !! type array (1D_NOT_type)
  if (c_associated(eles%data_ptr)) then
    call c_f_pointer(eles%data_ptr, f_eles_ptr, [eles%dims(1)])
    f_eles => f_eles_ptr
  else
    f_eles => null()
  endif
  !! general array (1D_NOT_real) out
  if (c_associated(alpha%data_ptr)) then
    call c_f_pointer(alpha%data_ptr, f_alpha_ptr, [alpha%dims(1)])
    ! output-only
  else
    f_alpha_ptr => null()
  endif
  !! general array (1D_NOT_real) out
  if (c_associated(emit%data_ptr)) then
    call c_f_pointer(emit%data_ptr, f_emit_ptr, [emit%dims(1)])
    ! output-only
  else
    f_emit_ptr => null()
  endif
  call c_f_pointer(mode, f_mode)
  f_tail_cut = tail_cut
  call envelope_radints_ibs(f_Lambda, f_Theta, f_Iota, f_eles, f_alpha, f_emit, f_mode, &
      f_tail_cut, npart, species)

  ! out: f_alpha 1D_NOT_real
  if (c_associated(alpha%data_ptr)) then
    call c_f_pointer(alpha%data_ptr, f_alpha_ptr, [alpha%dims(1)])
    f_alpha_ptr = f_alpha(:)
  endif
  ! out: f_emit 1D_NOT_real
  if (c_associated(emit%data_ptr)) then
    call c_f_pointer(emit%data_ptr, f_emit_ptr, [emit%dims(1)])
    f_emit_ptr = f_emit(:)
  endif
end subroutine
subroutine fortran_eq_ac_kicker (f1, f2, is_eq) bind(c)

  use bmad_struct, only: ac_kicker_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(ac_kicker_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(ac_kicker_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_ac_kicker(f_f1, f_f2)

end subroutine
subroutine fortran_eq_ac_kicker_freq (f1, f2, is_eq) bind(c)

  use bmad_struct, only: ac_kicker_freq_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(ac_kicker_freq_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(ac_kicker_freq_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_ac_kicker_freq(f_f1, f_f2)

end subroutine
subroutine fortran_eq_ac_kicker_time (f1, f2, is_eq) bind(c)

  use bmad_struct, only: ac_kicker_time_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(ac_kicker_time_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(ac_kicker_time_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_ac_kicker_time(f_f1, f_f2)

end subroutine
subroutine fortran_eq_anormal_mode (f1, f2, is_eq) bind(c)

  use bmad_struct, only: anormal_mode_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(anormal_mode_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(anormal_mode_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_anormal_mode(f_f1, f_f2)

end subroutine
subroutine fortran_eq_aperture_param (f1, f2, is_eq) bind(c)

  use bmad_struct, only: aperture_param_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(aperture_param_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(aperture_param_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_aperture_param(f_f1, f_f2)

end subroutine
subroutine fortran_eq_aperture_point (f1, f2, is_eq) bind(c)

  use bmad_struct, only: aperture_point_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(aperture_point_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(aperture_point_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_aperture_point(f_f1, f_f2)

end subroutine
subroutine fortran_eq_aperture_scan (f1, f2, is_eq) bind(c)

  use bmad_struct, only: aperture_scan_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(aperture_scan_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(aperture_scan_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_aperture_scan(f_f1, f_f2)

end subroutine
subroutine fortran_eq_beam (f1, f2, is_eq) bind(c)

  use bmad_struct, only: beam_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(beam_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(beam_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_beam(f_f1, f_f2)

end subroutine
subroutine fortran_eq_beam_init (f1, f2, is_eq) bind(c)

  use bmad_struct, only: beam_init_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(beam_init_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(beam_init_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_beam_init(f_f1, f_f2)

end subroutine
subroutine fortran_eq_bmad_common (f1, f2, is_eq) bind(c)

  use bmad_struct, only: bmad_common_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(bmad_common_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(bmad_common_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_bmad_common(f_f1, f_f2)

end subroutine
subroutine fortran_eq_bookkeeping_state (f1, f2, is_eq) bind(c)

  use bmad_struct, only: bookkeeping_state_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(bookkeeping_state_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(bookkeeping_state_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_bookkeeping_state(f_f1, f_f2)

end subroutine
subroutine fortran_eq_bpm_phase_coupling (f1, f2, is_eq) bind(c)

  use bmad_struct, only: bpm_phase_coupling_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(bpm_phase_coupling_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(bpm_phase_coupling_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_bpm_phase_coupling(f_f1, f_f2)

end subroutine
subroutine fortran_eq_branch (f1, f2, is_eq) bind(c)

  use bmad_struct, only: branch_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(branch_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(branch_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_branch(f_f1, f_f2)

end subroutine
subroutine fortran_eq_bunch (f1, f2, is_eq) bind(c)

  use bmad_struct, only: bunch_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(bunch_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(bunch_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_bunch(f_f1, f_f2)

end subroutine
subroutine fortran_eq_bunch_params (f1, f2, is_eq) bind(c)

  use bmad_struct, only: bunch_params_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(bunch_params_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(bunch_params_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_bunch_params(f_f1, f_f2)

end subroutine
subroutine fortran_eq_cartesian_map (f1, f2, is_eq) bind(c)

  use bmad_struct, only: cartesian_map_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(cartesian_map_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(cartesian_map_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_cartesian_map(f_f1, f_f2)

end subroutine
subroutine fortran_eq_cartesian_map_term (f1, f2, is_eq) bind(c)

  use bmad_struct, only: cartesian_map_term_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(cartesian_map_term_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(cartesian_map_term_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_cartesian_map_term(f_f1, f_f2)

end subroutine
subroutine fortran_eq_cartesian_map_term1 (f1, f2, is_eq) bind(c)

  use bmad_struct, only: cartesian_map_term1_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(cartesian_map_term1_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(cartesian_map_term1_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_cartesian_map_term1(f_f1, f_f2)

end subroutine
subroutine fortran_eq_complex_taylor (f1, f2, is_eq) bind(c)

  use bmad_struct, only: complex_taylor_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(complex_taylor_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(complex_taylor_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_complex_taylor(f_f1, f_f2)

end subroutine
subroutine fortran_eq_complex_taylor_term (f1, f2, is_eq) bind(c)

  use bmad_struct, only: complex_taylor_term_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(complex_taylor_term_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(complex_taylor_term_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_complex_taylor_term(f_f1, f_f2)

end subroutine
subroutine fortran_eq_control (f1, f2, is_eq) bind(c)

  use bmad_struct, only: control_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(control_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(control_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_control(f_f1, f_f2)

end subroutine
subroutine fortran_eq_control_ramp1 (f1, f2, is_eq) bind(c)

  use bmad_struct, only: control_ramp1_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(control_ramp1_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(control_ramp1_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_control_ramp1(f_f1, f_f2)

end subroutine
subroutine fortran_eq_control_var1 (f1, f2, is_eq) bind(c)

  use bmad_struct, only: control_var1_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(control_var1_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(control_var1_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_control_var1(f_f1, f_f2)

end subroutine
subroutine fortran_eq_controller (f1, f2, is_eq) bind(c)

  use bmad_struct, only: controller_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(controller_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(controller_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_controller(f_f1, f_f2)

end subroutine
subroutine fortran_eq_coord (f1, f2, is_eq) bind(c)

  use bmad_struct, only: coord_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(coord_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(coord_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_coord(f_f1, f_f2)

end subroutine
subroutine fortran_eq_coord_array (f1, f2, is_eq) bind(c)

  use bmad_struct, only: coord_array_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(coord_array_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(coord_array_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_coord_array(f_f1, f_f2)

end subroutine
subroutine fortran_eq_cylindrical_map (f1, f2, is_eq) bind(c)

  use bmad_struct, only: cylindrical_map_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(cylindrical_map_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(cylindrical_map_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_cylindrical_map(f_f1, f_f2)

end subroutine
subroutine fortran_eq_cylindrical_map_term (f1, f2, is_eq) bind(c)

  use bmad_struct, only: cylindrical_map_term_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(cylindrical_map_term_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(cylindrical_map_term_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_cylindrical_map_term(f_f1, f_f2)

end subroutine
subroutine fortran_eq_cylindrical_map_term1 (f1, f2, is_eq) bind(c)

  use bmad_struct, only: cylindrical_map_term1_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(cylindrical_map_term1_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(cylindrical_map_term1_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_cylindrical_map_term1(f_f1, f_f2)

end subroutine
subroutine fortran_eq_ele (f1, f2, is_eq) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(ele_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(ele_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_ele(f_f1, f_f2)

end subroutine
subroutine fortran_eq_ellipse_beam_init (f1, f2, is_eq) bind(c)

  use bmad_struct, only: ellipse_beam_init_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(ellipse_beam_init_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(ellipse_beam_init_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_ellipse_beam_init(f_f1, f_f2)

end subroutine
subroutine fortran_eq_em_field (f1, f2, is_eq) bind(c)

  use bmad_struct, only: em_field_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(em_field_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(em_field_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_em_field(f_f1, f_f2)

end subroutine
subroutine fortran_eq_expression_atom (f1, f2, is_eq) bind(c)

  use bmad_struct, only: expression_atom_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(expression_atom_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(expression_atom_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_expression_atom(f_f1, f_f2)

end subroutine
subroutine fortran_eq_floor_position (f1, f2, is_eq) bind(c)

  use bmad_struct, only: floor_position_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(floor_position_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(floor_position_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_floor_position(f_f1, f_f2)

end subroutine
subroutine fortran_eq_gen_grad_curve (f1, f2, is_eq) bind(c)

  use bmad_struct, only: gen_grad_curve_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(gen_grad_curve_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(gen_grad_curve_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_gen_grad_curve(f_f1, f_f2)

end subroutine
subroutine fortran_eq_gen_gradients (f1, f2, is_eq) bind(c)

  use bmad_struct, only: gen_gradients_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(gen_gradients_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(gen_gradients_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_gen_gradients(f_f1, f_f2)

end subroutine
subroutine fortran_eq_gg_taylor (f1, f2, is_eq) bind(c)

  use bmad_struct, only: gg_taylor_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(gg_taylor_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(gg_taylor_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_gg_taylor(f_f1, f_f2)

end subroutine
subroutine fortran_eq_gg_taylor_term (f1, f2, is_eq) bind(c)

  use bmad_struct, only: gg_taylor_term_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(gg_taylor_term_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(gg_taylor_term_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_gg_taylor_term(f_f1, f_f2)

end subroutine
subroutine fortran_eq_grid_beam_init (f1, f2, is_eq) bind(c)

  use bmad_struct, only: grid_beam_init_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(grid_beam_init_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(grid_beam_init_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_grid_beam_init(f_f1, f_f2)

end subroutine
subroutine fortran_eq_grid_field (f1, f2, is_eq) bind(c)

  use bmad_struct, only: grid_field_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(grid_field_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(grid_field_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_grid_field(f_f1, f_f2)

end subroutine
subroutine fortran_eq_grid_field_pt (f1, f2, is_eq) bind(c)

  use bmad_struct, only: grid_field_pt_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(grid_field_pt_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(grid_field_pt_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_grid_field_pt(f_f1, f_f2)

end subroutine
subroutine fortran_eq_grid_field_pt1 (f1, f2, is_eq) bind(c)

  use bmad_struct, only: grid_field_pt1_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(grid_field_pt1_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(grid_field_pt1_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_grid_field_pt1(f_f1, f_f2)

end subroutine
subroutine fortran_eq_high_energy_space_charge (f1, f2, is_eq) bind(c)

  use bmad_struct, only: high_energy_space_charge_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(high_energy_space_charge_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(high_energy_space_charge_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_high_energy_space_charge(f_f1, f_f2)

end subroutine
subroutine fortran_eq_interval1_coef (f1, f2, is_eq) bind(c)

  use bmad_struct, only: interval1_coef_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(interval1_coef_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(interval1_coef_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_interval1_coef(f_f1, f_f2)

end subroutine
subroutine fortran_eq_kv_beam_init (f1, f2, is_eq) bind(c)

  use bmad_struct, only: kv_beam_init_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(kv_beam_init_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(kv_beam_init_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_kv_beam_init(f_f1, f_f2)

end subroutine
subroutine fortran_eq_lat (f1, f2, is_eq) bind(c)

  use bmad_struct, only: lat_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(lat_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(lat_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_lat(f_f1, f_f2)

end subroutine
subroutine fortran_eq_lat_ele_loc (f1, f2, is_eq) bind(c)

  use bmad_struct, only: lat_ele_loc_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(lat_ele_loc_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(lat_ele_loc_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_lat_ele_loc(f_f1, f_f2)

end subroutine
subroutine fortran_eq_lat_param (f1, f2, is_eq) bind(c)

  use bmad_struct, only: lat_param_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_lat_param(f_f1, f_f2)

end subroutine
subroutine fortran_eq_linac_normal_mode (f1, f2, is_eq) bind(c)

  use bmad_struct, only: linac_normal_mode_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(linac_normal_mode_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(linac_normal_mode_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_linac_normal_mode(f_f1, f_f2)

end subroutine
subroutine fortran_eq_mode3 (f1, f2, is_eq) bind(c)

  use bmad_struct, only: mode3_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(mode3_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(mode3_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_mode3(f_f1, f_f2)

end subroutine
subroutine fortran_eq_mode_info (f1, f2, is_eq) bind(c)

  use bmad_struct, only: mode_info_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(mode_info_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(mode_info_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_mode_info(f_f1, f_f2)

end subroutine
subroutine fortran_eq_normal_modes (f1, f2, is_eq) bind(c)

  use bmad_struct, only: normal_modes_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(normal_modes_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(normal_modes_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_normal_modes(f_f1, f_f2)

end subroutine
subroutine fortran_eq_photon_element (f1, f2, is_eq) bind(c)

  use bmad_struct, only: photon_element_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(photon_element_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(photon_element_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_photon_element(f_f1, f_f2)

end subroutine
subroutine fortran_eq_photon_material (f1, f2, is_eq) bind(c)

  use bmad_struct, only: photon_material_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(photon_material_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(photon_material_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_photon_material(f_f1, f_f2)

end subroutine
subroutine fortran_eq_photon_reflect_surface (f1, f2, is_eq) bind(c)

  use bmad_struct, only: photon_reflect_surface_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(photon_reflect_surface_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(photon_reflect_surface_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_photon_reflect_surface(f_f1, f_f2)

end subroutine
subroutine fortran_eq_photon_reflect_table (f1, f2, is_eq) bind(c)

  use bmad_struct, only: photon_reflect_table_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(photon_reflect_table_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(photon_reflect_table_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_photon_reflect_table(f_f1, f_f2)

end subroutine
subroutine fortran_eq_photon_target (f1, f2, is_eq) bind(c)

  use bmad_struct, only: photon_target_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(photon_target_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(photon_target_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_photon_target(f_f1, f_f2)

end subroutine
subroutine fortran_eq_pixel_detec (f1, f2, is_eq) bind(c)

  use bmad_struct, only: pixel_detec_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(pixel_detec_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(pixel_detec_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_pixel_detec(f_f1, f_f2)

end subroutine
subroutine fortran_eq_pixel_pt (f1, f2, is_eq) bind(c)

  use bmad_struct, only: pixel_pt_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(pixel_pt_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(pixel_pt_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_pixel_pt(f_f1, f_f2)

end subroutine
subroutine fortran_eq_pre_tracker (f1, f2, is_eq) bind(c)

  use bmad_struct, only: pre_tracker_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(pre_tracker_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(pre_tracker_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_pre_tracker(f_f1, f_f2)

end subroutine
subroutine fortran_eq_rad_int1 (f1, f2, is_eq) bind(c)

  use bmad_struct, only: rad_int1_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(rad_int1_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(rad_int1_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_rad_int1(f_f1, f_f2)

end subroutine
subroutine fortran_eq_rad_int_all_ele (f1, f2, is_eq) bind(c)

  use bmad_struct, only: rad_int_all_ele_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(rad_int_all_ele_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(rad_int_all_ele_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_rad_int_all_ele(f_f1, f_f2)

end subroutine
subroutine fortran_eq_rad_int_branch (f1, f2, is_eq) bind(c)

  use bmad_struct, only: rad_int_branch_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(rad_int_branch_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(rad_int_branch_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_rad_int_branch(f_f1, f_f2)

end subroutine
subroutine fortran_eq_rad_map (f1, f2, is_eq) bind(c)

  use bmad_struct, only: rad_map_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(rad_map_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(rad_map_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_rad_map(f_f1, f_f2)

end subroutine
subroutine fortran_eq_rad_map_ele (f1, f2, is_eq) bind(c)

  use bmad_struct, only: rad_map_ele_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(rad_map_ele_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(rad_map_ele_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_rad_map_ele(f_f1, f_f2)

end subroutine
subroutine fortran_eq_ramper_lord (f1, f2, is_eq) bind(c)

  use bmad_struct, only: ramper_lord_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(ramper_lord_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(ramper_lord_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_ramper_lord(f_f1, f_f2)

end subroutine
subroutine fortran_eq_space_charge_common (f1, f2, is_eq) bind(c)

  use bmad_struct, only: space_charge_common_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(space_charge_common_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(space_charge_common_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_space_charge_common(f_f1, f_f2)

end subroutine
subroutine fortran_eq_spin_polar (f1, f2, is_eq) bind(c)

  use bmad_struct, only: spin_polar_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(spin_polar_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(spin_polar_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_spin_polar(f_f1, f_f2)

end subroutine
subroutine fortran_eq_spline (f1, f2, is_eq) bind(c)

  use spline_mod, only: spline_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(spline_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(spline_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_spline(f_f1, f_f2)

end subroutine
subroutine fortran_eq_strong_beam (f1, f2, is_eq) bind(c)

  use bmad_struct, only: strong_beam_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(strong_beam_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(strong_beam_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_strong_beam(f_f1, f_f2)

end subroutine
subroutine fortran_eq_surface_curvature (f1, f2, is_eq) bind(c)

  use bmad_struct, only: surface_curvature_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(surface_curvature_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(surface_curvature_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_surface_curvature(f_f1, f_f2)

end subroutine
subroutine fortran_eq_surface_displacement (f1, f2, is_eq) bind(c)

  use bmad_struct, only: surface_displacement_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(surface_displacement_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(surface_displacement_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_surface_displacement(f_f1, f_f2)

end subroutine
subroutine fortran_eq_surface_displacement_pt (f1, f2, is_eq) bind(c)

  use bmad_struct, only: surface_displacement_pt_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(surface_displacement_pt_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(surface_displacement_pt_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_surface_displacement_pt(f_f1, f_f2)

end subroutine
subroutine fortran_eq_surface_h_misalign (f1, f2, is_eq) bind(c)

  use bmad_struct, only: surface_h_misalign_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(surface_h_misalign_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(surface_h_misalign_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_surface_h_misalign(f_f1, f_f2)

end subroutine
subroutine fortran_eq_surface_h_misalign_pt (f1, f2, is_eq) bind(c)

  use bmad_struct, only: surface_h_misalign_pt_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(surface_h_misalign_pt_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(surface_h_misalign_pt_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_surface_h_misalign_pt(f_f1, f_f2)

end subroutine
subroutine fortran_eq_surface_segmented (f1, f2, is_eq) bind(c)

  use bmad_struct, only: surface_segmented_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(surface_segmented_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(surface_segmented_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_surface_segmented(f_f1, f_f2)

end subroutine
subroutine fortran_eq_surface_segmented_pt (f1, f2, is_eq) bind(c)

  use bmad_struct, only: surface_segmented_pt_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(surface_segmented_pt_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(surface_segmented_pt_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_surface_segmented_pt(f_f1, f_f2)

end subroutine
subroutine fortran_eq_target_point (f1, f2, is_eq) bind(c)

  use bmad_struct, only: target_point_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(target_point_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(target_point_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_target_point(f_f1, f_f2)

end subroutine
subroutine fortran_eq_taylor (f1, f2, is_eq) bind(c)

  use bmad_struct, only: taylor_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(taylor_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(taylor_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_taylor(f_f1, f_f2)

end subroutine
subroutine fortran_eq_taylor_term (f1, f2, is_eq) bind(c)

  use bmad_struct, only: taylor_term_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(taylor_term_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(taylor_term_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_taylor_term(f_f1, f_f2)

end subroutine
subroutine fortran_eq_track (f1, f2, is_eq) bind(c)

  use bmad_struct, only: track_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(track_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(track_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_track(f_f1, f_f2)

end subroutine
subroutine fortran_eq_track_point (f1, f2, is_eq) bind(c)

  use bmad_struct, only: track_point_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(track_point_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(track_point_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_track_point(f_f1, f_f2)

end subroutine
subroutine fortran_eq_twiss (f1, f2, is_eq) bind(c)

  use bmad_struct, only: twiss_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(twiss_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(twiss_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_twiss(f_f1, f_f2)

end subroutine
subroutine fortran_eq_wake (f1, f2, is_eq) bind(c)

  use bmad_struct, only: wake_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(wake_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(wake_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_wake(f_f1, f_f2)

end subroutine
subroutine fortran_eq_wake_lr (f1, f2, is_eq) bind(c)

  use bmad_struct, only: wake_lr_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(wake_lr_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(wake_lr_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_wake_lr(f_f1, f_f2)

end subroutine
subroutine fortran_eq_wake_lr_mode (f1, f2, is_eq) bind(c)

  use bmad_struct, only: wake_lr_mode_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(wake_lr_mode_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(wake_lr_mode_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_wake_lr_mode(f_f1, f_f2)

end subroutine
subroutine fortran_eq_wake_sr (f1, f2, is_eq) bind(c)

  use bmad_struct, only: wake_sr_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(wake_sr_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(wake_sr_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_wake_sr(f_f1, f_f2)

end subroutine
subroutine fortran_eq_wake_sr_mode (f1, f2, is_eq) bind(c)

  use bmad_struct, only: wake_sr_mode_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(wake_sr_mode_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(wake_sr_mode_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_wake_sr_mode(f_f1, f_f2)

end subroutine
subroutine fortran_eq_wake_sr_z_long (f1, f2, is_eq) bind(c)

  use bmad_struct, only: wake_sr_z_long_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(wake_sr_z_long_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(wake_sr_z_long_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_wake_sr_z_long(f_f1, f_f2)

end subroutine
subroutine fortran_eq_wall3d (f1, f2, is_eq) bind(c)

  use bmad_struct, only: wall3d_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(wall3d_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(wall3d_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_wall3d(f_f1, f_f2)

end subroutine
subroutine fortran_eq_wall3d_section (f1, f2, is_eq) bind(c)

  use bmad_struct, only: wall3d_section_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(wall3d_section_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(wall3d_section_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_wall3d_section(f_f1, f_f2)

end subroutine
subroutine fortran_eq_wall3d_vertex (f1, f2, is_eq) bind(c)

  use bmad_struct, only: wall3d_vertex_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(wall3d_vertex_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(wall3d_vertex_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_wall3d_vertex(f_f1, f_f2)

end subroutine
subroutine fortran_eq_xy_disp (f1, f2, is_eq) bind(c)

  use bmad_struct, only: xy_disp_struct
  type(c_ptr), value :: f1  ! 0D_NOT_type
  type(xy_disp_struct), pointer :: f_f1
  type(c_ptr), value :: f2  ! 0D_NOT_type
  type(xy_disp_struct), pointer :: f_f2
  logical(c_bool) :: is_eq  ! 0D_NOT_logical
  call c_f_pointer(f1, f_f1)
  call c_f_pointer(f2, f_f2)
  is_eq = eq_xy_disp(f_f1, f_f2)

end subroutine
subroutine fortran_equal_sign_here (ele, delim, is_here) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  character(kind=c_char) :: delim(*)
  character(len=4096), target :: f_delim
  logical(c_bool) :: is_here  ! 0D_NOT_logical
  call c_f_pointer(ele, f_ele)
  call to_f_str(delim, f_delim)
  is_here = equal_sign_here(f_ele, f_delim)

end subroutine
subroutine fortran_equivalent_taylor_attributes (ele_taylor, ele2, equiv) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele_taylor  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele_taylor
  type(c_ptr), value :: ele2  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele2
  logical(c_bool) :: equiv  ! 0D_NOT_logical
  call c_f_pointer(ele_taylor, f_ele_taylor)
  call c_f_pointer(ele2, f_ele2)
  equiv = equivalent_taylor_attributes(f_ele_taylor, f_ele2)

end subroutine
subroutine fortran_etdiv (A, B, C, D, E, F) bind(c)

  real(c_double) :: A  ! 0D_NOT_real
  real(c_double) :: B  ! 0D_NOT_real
  real(c_double) :: C  ! 0D_NOT_real
  real(c_double) :: D  ! 0D_NOT_real
  real(c_double) :: E  ! 0D_NOT_real
  real(c_double) :: F  ! 0D_NOT_real
  call etdiv(A, B, C, D, E, F)

end subroutine
subroutine fortran_evaluate_array_index (err_flag, delim_list1, word2, delim_list2, delim2, &
    this_index) bind(c)

  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  character(kind=c_char) :: delim_list1(*)
  character(len=4096), target :: f_delim_list1
  character(kind=c_char) :: word2(*)
  character(len=4096), target :: f_word2
  character(kind=c_char) :: delim_list2(*)
  character(len=4096), target :: f_delim_list2
  character(kind=c_char) :: delim2(*)
  character(len=4096), target :: f_delim2
  integer(c_int) :: this_index  ! 0D_NOT_integer
  call to_f_str(delim_list1, f_delim_list1)
  call to_f_str(delim_list2, f_delim_list2)
  this_index = evaluate_array_index(f_err_flag, f_delim_list1, f_word2, f_delim_list2, &
      f_delim2)

  err_flag = f_err_flag
  call to_c_str(f_word2, word2)
  call to_c_str(f_delim2, delim2)
end subroutine
subroutine fortran_evaluate_logical (word, iostat, this_logic) bind(c)

  character(kind=c_char) :: word(*)
  character(len=4096), target :: f_word
  integer(c_int) :: iostat  ! 0D_NOT_integer
  logical(c_bool) :: this_logic  ! 0D_NOT_logical
  call to_f_str(word, f_word)
  this_logic = evaluate_logical(f_word, iostat)

end subroutine
subroutine fortran_exact_bend_edge_kick (ele, param, particle_at, orb, mat6, make_matrix) &
    bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  integer(c_int) :: particle_at  ! 0D_NOT_integer
  type(c_ptr), value :: orb  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orb
  type(array_descriptor_t), intent(in) :: mat6
  real(rp) :: f_mat6(6,6)
  real(c_double), pointer :: f_mat6_ptr(:)
  logical(c_bool), optional :: make_matrix  ! 0D_NOT_logical
  logical, target :: f_make_matrix
  logical, pointer :: f_make_matrix_ptr
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  call c_f_pointer(orb, f_orb)
  !! general array (2D_NOT_real) inout
  if (c_associated(mat6%data_ptr)) then
    call c_f_pointer(mat6%data_ptr, f_mat6_ptr, [product(mat6%dims(1:mat6%rank))])
    call vec2mat(f_mat6_ptr, f_mat6)
  else
    f_mat6_ptr => null()
  endif
  call opt_logical_in(make_matrix, f_make_matrix, f_make_matrix_ptr)
  call exact_bend_edge_kick(f_ele, f_param, particle_at, f_orb, f_mat6, f_make_matrix_ptr)

end subroutine
subroutine fortran_exact_bend_edge_kick_ptc (ele, param, particle_at, orb, mat6, make_matrix) &
    bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  integer(c_int) :: particle_at  ! 0D_NOT_integer
  type(c_ptr), value :: orb  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orb
  type(array_descriptor_t), intent(in) :: mat6
  real(rp) :: f_mat6(6,6)
  real(c_double), pointer :: f_mat6_ptr(:)
  logical(c_bool), optional :: make_matrix  ! 0D_NOT_logical
  logical, target :: f_make_matrix
  logical, pointer :: f_make_matrix_ptr
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  call c_f_pointer(orb, f_orb)
  !! general array (2D_NOT_real) inout
  if (c_associated(mat6%data_ptr)) then
    call c_f_pointer(mat6%data_ptr, f_mat6_ptr, [product(mat6%dims(1:mat6%rank))])
    call vec2mat(f_mat6_ptr, f_mat6)
  else
    f_mat6_ptr => null()
  endif
  call opt_logical_in(make_matrix, f_make_matrix, f_make_matrix_ptr)
  call exact_bend_edge_kick_ptc(f_ele, f_param, particle_at, f_orb, f_mat6, f_make_matrix_ptr)

end subroutine
subroutine fortran_exp_bessi0 (t, B1, B2, func_retval__) bind(c)

  real(c_double) :: t  ! 0D_NOT_real
  real(c_double) :: B1  ! 0D_NOT_real
  real(c_double) :: B2  ! 0D_NOT_real
  real(c_double) :: func_retval__  ! 0D_NOT_real
  func_retval__ = exp_bessi0(t, B1, B2)

end subroutine
subroutine fortran_expect_one_of (delim_list, check_input_delim, ele_name, delim, delim_found, &
    is_ok) bind(c)

  character(kind=c_char) :: delim_list(*)
  character(len=4096), target :: f_delim_list
  logical(c_bool) :: check_input_delim  ! 0D_NOT_logical
  logical :: f_check_input_delim
  character(kind=c_char) :: ele_name(*)
  character(len=4096), target :: f_ele_name
  character(kind=c_char) :: delim(*)
  character(len=4096), target :: f_delim
  logical(c_bool) :: delim_found  ! 0D_NOT_logical
  logical :: f_delim_found
  logical(c_bool) :: is_ok  ! 0D_NOT_logical
  call to_f_str(delim_list, f_delim_list)
  f_check_input_delim = check_input_delim
  call to_f_str(ele_name, f_ele_name)
  call to_f_str(delim, f_delim)
  f_delim_found = delim_found
  is_ok = expect_one_of(f_delim_list, f_check_input_delim, f_ele_name, f_delim, f_delim_found)

  call to_c_str(f_delim, delim)
end subroutine
subroutine fortran_expect_this (expecting, check_delim, call_check, err_str, ele, delim, &
    delim_found, is_ok) bind(c)

  use bmad_struct, only: ele_struct
  character(kind=c_char) :: expecting(*)
  character(len=4096), target :: f_expecting
  logical(c_bool) :: check_delim  ! 0D_NOT_logical
  logical :: f_check_delim
  logical(c_bool) :: call_check  ! 0D_NOT_logical
  logical :: f_call_check
  character(kind=c_char) :: err_str(*)
  character(len=4096), target :: f_err_str
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  character(kind=c_char) :: delim(*)
  character(len=4096), target :: f_delim
  logical(c_bool) :: delim_found  ! 0D_NOT_logical
  logical :: f_delim_found
  logical(c_bool) :: is_ok  ! 0D_NOT_logical
  call to_f_str(expecting, f_expecting)
  f_check_delim = check_delim
  f_call_check = call_check
  call to_f_str(err_str, f_err_str)
  call c_f_pointer(ele, f_ele)
  is_ok = expect_this(f_expecting, f_check_delim, f_call_check, f_err_str, f_ele, f_delim, &
      f_delim_found)

  call to_c_str(f_delim, delim)
  delim_found = f_delim_found
end subroutine
subroutine fortran_expression_stack_to_string (stack, polish, str) bind(c)

  use bmad_struct, only: expression_atom_struct
  type(array_descriptor_t), intent(in) :: stack
  type(expression_atom_struct), pointer :: f_stack(:)
  type(expression_atom_struct), pointer :: f_stack_ptr(:)
  logical(c_bool), optional :: polish  ! 0D_NOT_logical
  logical, target :: f_polish
  logical, pointer :: f_polish_ptr
  character(kind=c_char) :: str(*)
  character(len=4096), target :: f_str
  !! type array (1D_NOT_type)
  if (c_associated(stack%data_ptr)) then
    call c_f_pointer(stack%data_ptr, f_stack_ptr, [stack%dims(1)])
    f_stack => f_stack_ptr
  else
    f_stack => null()
  endif
  call opt_logical_in(polish, f_polish, f_polish_ptr)
  f_str = expression_stack_to_string(f_stack, f_polish_ptr)

  call to_c_str(f_str, str)
end subroutine
subroutine fortran_expression_stack_value (stack, err_flag, err_str, var, use_old, value) &
    bind(c)

  use bmad_struct, only: control_var1_struct, expression_atom_struct
  type(array_descriptor_t), intent(in) :: stack
  type(expression_atom_struct), pointer :: f_stack(:)
  type(expression_atom_struct), pointer :: f_stack_ptr(:)
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  character(kind=c_char) :: err_str(*)
  character(len=4096), target :: f_err_str
  type(array_descriptor_t), intent(in) :: var
  type(control_var1_struct), pointer :: f_var(:)
  type(control_var1_struct), pointer :: f_var_ptr(:)
  logical(c_bool), optional :: use_old  ! 0D_NOT_logical
  logical, target :: f_use_old
  logical, pointer :: f_use_old_ptr
  real(c_double) :: value  ! 0D_NOT_real
  !! type array (1D_NOT_type)
  if (c_associated(stack%data_ptr)) then
    call c_f_pointer(stack%data_ptr, f_stack_ptr, [stack%dims(1)])
    f_stack => f_stack_ptr
  else
    f_stack => null()
  endif
  !! type array (1D_NOT_type)
  if (c_associated(var%data_ptr)) then
    call c_f_pointer(var%data_ptr, f_var_ptr, [var%dims(1)])
    f_var => f_var_ptr
  else
    f_var => null()
  endif
  call opt_logical_in(use_old, f_use_old, f_use_old_ptr)
  value = expression_stack_value(f_stack, f_err_flag, f_err_str, f_var, f_use_old_ptr)

  err_flag = f_err_flag
  call to_c_str(f_err_str, err_str)
end subroutine
subroutine fortran_expression_string_to_stack (string, stack, n_stack, err_flag, err_str) &
    bind(c)

  use bmad_struct, only: expression_atom_struct
  character(kind=c_char) :: string(*)
  character(len=4096), target :: f_string
  type(c_ptr), intent(in), value :: stack
  type(expression_atom_struct_container_alloc), pointer :: f_stack
  integer(c_int) :: n_stack  ! 0D_NOT_integer
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  character(kind=c_char) :: err_str(*)
  character(len=4096), target :: f_err_str
  call to_f_str(string, f_string)
  nullify(f_stack)
  if (c_associated(stack))   call c_f_pointer(stack, f_stack)
  call expression_string_to_stack(f_string, f_stack%data, n_stack, f_err_flag, f_err_str)

  err_flag = f_err_flag
  call to_c_str(f_err_str, err_str)
end subroutine
subroutine fortran_expression_string_to_tree (string, root_tree, err_flag, err_str) bind(c)

  use bmad_struct, only: expression_tree_struct
  character(kind=c_char) :: string(*)
  character(len=4096), target :: f_string
  type(c_ptr), value :: root_tree  ! 0D_NOT_type
  type(expression_tree_struct), pointer :: f_root_tree
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  character(kind=c_char) :: err_str(*)
  character(len=4096), target :: f_err_str
  call to_f_str(string, f_string)
  call c_f_pointer(root_tree, f_root_tree)
  call expression_string_to_tree(f_string, f_root_tree, f_err_flag, f_err_str)

  err_flag = f_err_flag
  call to_c_str(f_err_str, err_str)
end subroutine
subroutine fortran_expression_tree_to_string (tree, include_root, n_node, parent, str_out) &
    bind(c)

  use bmad_struct, only: expression_tree_struct
  type(c_ptr), value :: tree  ! 0D_NOT_type
  type(expression_tree_struct), pointer :: f_tree
  logical(c_bool), optional :: include_root  ! 0D_NOT_logical
  logical, target :: f_include_root
  logical, pointer :: f_include_root_ptr
  integer(c_int), optional :: n_node  ! 0D_NOT_integer
  type(c_ptr), value :: parent  ! 0D_NOT_type
  type(expression_tree_struct), pointer :: f_parent
  character(kind=c_char) :: str_out(*)
  character(len=4096), target :: f_str_out
  call c_f_pointer(tree, f_tree)
  call opt_logical_in(include_root, f_include_root, f_include_root_ptr)
  nullify(f_parent)
  if (c_associated(parent))   call c_f_pointer(parent, f_parent)
  f_str_out = expression_tree_to_string(f_tree, f_include_root_ptr, n_node, f_parent)

  call to_c_str(f_str_out, str_out)
end subroutine
subroutine fortran_expression_value (expression, err_flag, err_str, var, use_old, value) &
    bind(c)

  use bmad_struct, only: control_var1_struct
  character(kind=c_char) :: expression(*)
  character(len=4096), target :: f_expression
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  character(kind=c_char), optional :: err_str(*)
  character(len=4096), target :: f_err_str
  character(len=4096), pointer :: f_err_str_call_ptr
  type(array_descriptor_t), intent(in) :: var
  type(control_var1_struct), pointer :: f_var(:)
  type(control_var1_struct), pointer :: f_var_ptr(:)
  logical(c_bool), optional :: use_old  ! 0D_NOT_logical
  logical, target :: f_use_old
  logical, pointer :: f_use_old_ptr
  real(c_double) :: value  ! 0D_NOT_real
  call to_f_str(expression, f_expression)
  call opt_str_in(err_str, f_err_str, f_err_str_call_ptr, .false.)
  !! type array (1D_NOT_type)
  if (c_associated(var%data_ptr)) then
    call c_f_pointer(var%data_ptr, f_var_ptr, [var%dims(1)])
    f_var => f_var_ptr
  else
    f_var => null()
  endif
  call opt_logical_in(use_old, f_use_old, f_use_old_ptr)
  value = expression_value(f_expression, f_err_flag, f_err_str_call_ptr, f_var, f_use_old_ptr)

  err_flag = f_err_flag
  if (present(err_str)) call to_c_str(f_err_str, err_str)
end subroutine
subroutine fortran_fft1 (a, b, n, isn, ierr) bind(c)

  type(array_descriptor_t), intent(in) :: a
  REAL(dp), pointer :: f_a(:)
  real(c_double), pointer :: f_a_ptr(:)
  type(array_descriptor_t), intent(in) :: b
  REAL(dp), pointer :: f_b(:)
  real(c_double), pointer :: f_b_ptr(:)
  integer(c_int) :: n  ! 0D_NOT_integer
  integer(c_int) :: isn  ! 0D_NOT_integer
  integer(c_int) :: ierr  ! 0D_NOT_integer
  !! general array (1D_NOT_real) inout
  if (c_associated(a%data_ptr)) then
    call c_f_pointer(a%data_ptr, f_a_ptr, [a%dims(1)])
    f_a => f_a_ptr
  else
    f_a => null()
  endif
  !! general array (1D_NOT_real) inout
  if (c_associated(b%data_ptr)) then
    call c_f_pointer(b%data_ptr, f_b_ptr, [b%dims(1)])
    f_b => f_b_ptr
  else
    f_b => null()
  endif
  call fft1(f_a, f_b, n, isn, ierr)

end subroutine
subroutine fortran_fibre_to_ele (ptc_fibre, branch, ix_ele, err_flag, from_mad) bind(c)

  use definition, only: fibre
  use bmad_struct, only: branch_struct
  type(c_ptr), value :: ptc_fibre  ! 0D_NOT_type
  type(fibre), pointer :: f_ptc_fibre
  type(c_ptr), value :: branch  ! 0D_NOT_type
  type(branch_struct), pointer :: f_branch
  integer(c_int) :: ix_ele  ! 0D_NOT_integer
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  logical(c_bool), optional :: from_mad  ! 0D_NOT_logical
  logical, target :: f_from_mad
  logical, pointer :: f_from_mad_ptr
  call c_f_pointer(ptc_fibre, f_ptc_fibre)
  call c_f_pointer(branch, f_branch)
  call opt_logical_in(from_mad, f_from_mad, f_from_mad_ptr)
  call fibre_to_ele(f_ptc_fibre, f_branch, ix_ele, f_err_flag, f_from_mad_ptr)

  err_flag = f_err_flag
end subroutine
subroutine fortran_field_attribute_free (ele, attrib_name, free) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  character(kind=c_char) :: attrib_name(*)
  character(len=4096), target :: f_attrib_name
  logical(c_bool) :: free  ! 0D_NOT_logical
  call c_f_pointer(ele, f_ele)
  call to_f_str(attrib_name, f_attrib_name)
  free = field_attribute_free(f_ele, f_attrib_name)

end subroutine
subroutine fortran_finalize_reflectivity_table (table, in_degrees) bind(c)

  use bmad_struct, only: photon_reflect_table_struct
  type(c_ptr), value :: table  ! 0D_NOT_type
  type(photon_reflect_table_struct), pointer :: f_table
  logical(c_bool) :: in_degrees  ! 0D_NOT_logical
  logical :: f_in_degrees
  call c_f_pointer(table, f_table)
  f_in_degrees = in_degrees
  call finalize_reflectivity_table(f_table, f_in_degrees)

end subroutine
subroutine fortran_find_element_ends (ele, ele1, ele2, ix_multipass) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr) :: ele1  ! 0D_PTR_type
  type(ele_struct), pointer :: f_ele1
  type(c_ptr) :: ele2  ! 0D_PTR_type
  type(ele_struct), pointer :: f_ele2
  integer(c_int), optional :: ix_multipass  ! 0D_NOT_integer
  call c_f_pointer(ele, f_ele)
  nullify(f_ele1)
  if (c_associated(ele1))   call c_f_pointer(ele1, f_ele1)
  nullify(f_ele2)
  if (c_associated(ele2))   call c_f_pointer(ele2, f_ele2)
  call find_element_ends(f_ele, f_ele1, f_ele2, ix_multipass)

  ! out: f_ele1 0D_PTR_type
  ele1 = c_loc(f_ele1)
  ! out: f_ele2 0D_PTR_type
  ele2 = c_loc(f_ele2)
end subroutine
subroutine fortran_find_fwhm (bound, args, fwhm) bind(c)

  real(c_double) :: bound  ! 0D_NOT_real
  type(array_descriptor_t), intent(in) :: args
  REAL(rp) :: f_args(1:8)
  real(c_double), pointer :: f_args_ptr(:)
  real(c_double) :: fwhm  ! 0D_NOT_real
  !! general array (1D_NOT_real) in
  if (c_associated(args%data_ptr)) then
    call c_f_pointer(args%data_ptr, f_args_ptr, [args%dims(1)])
    f_args = f_args_ptr(:)
  else
    f_args_ptr => null()
  endif
  call find_fwhm(bound, f_args, fwhm)

end subroutine
subroutine fortran_find_matching_fieldmap (file_name, ele, fm_type, match_ele, ix_field, &
    ignore_slaves) bind(c)

  use bmad_struct, only: ele_struct
  character(kind=c_char) :: file_name(*)
  character(len=4096), target :: f_file_name
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  integer(c_int) :: fm_type  ! 0D_NOT_integer
  type(c_ptr) :: match_ele  ! 0D_PTR_type
  type(ele_struct), pointer :: f_match_ele
  integer(c_int) :: ix_field  ! 0D_NOT_integer
  logical(c_bool), optional :: ignore_slaves  ! 0D_NOT_logical
  logical, target :: f_ignore_slaves
  logical, pointer :: f_ignore_slaves_ptr
  call to_f_str(file_name, f_file_name)
  call c_f_pointer(ele, f_ele)
  nullify(f_match_ele)
  if (c_associated(match_ele))   call c_f_pointer(match_ele, f_match_ele)
  call opt_logical_in(ignore_slaves, f_ignore_slaves, f_ignore_slaves_ptr)
  call find_matching_fieldmap(f_file_name, f_ele, fm_type, f_match_ele, ix_field, &
      f_ignore_slaves_ptr)

  ! out: f_match_ele 0D_PTR_type
  match_ele = c_loc(f_match_ele)
end subroutine
subroutine fortran_find_normalization (bound, p0, args, pnrml) bind(c)

  real(c_double) :: bound  ! 0D_NOT_real
  real(c_double) :: p0  ! 0D_NOT_real
  type(array_descriptor_t), intent(in) :: args
  REAL(rp) :: f_args(1:8)
  real(c_double), pointer :: f_args_ptr(:)
  real(c_double) :: pnrml  ! 0D_NOT_real
  !! general array (1D_NOT_real) in
  if (c_associated(args%data_ptr)) then
    call c_f_pointer(args%data_ptr, f_args_ptr, [args%dims(1)])
    f_args = f_args_ptr(:)
  else
    f_args_ptr => null()
  endif
  call find_normalization(bound, p0, f_args, pnrml)

end subroutine
subroutine fortran_floor_angles_to_w_mat (theta, phi, psi, w_mat, w_mat_inv) bind(c)

  real(c_double) :: theta  ! 0D_NOT_real
  real(c_double) :: phi  ! 0D_NOT_real
  real(c_double) :: psi  ! 0D_NOT_real
  type(array_descriptor_t), intent(in) :: w_mat
  real(rp) :: f_w_mat(3,3)
  real(c_double), pointer :: f_w_mat_ptr(:)
  type(array_descriptor_t), intent(in) :: w_mat_inv
  real(rp) :: f_w_mat_inv(3,3)
  real(c_double), pointer :: f_w_mat_inv_ptr(:)
  !! general array (2D_NOT_real) out
  if (c_associated(w_mat%data_ptr)) then
    call c_f_pointer(w_mat%data_ptr, f_w_mat_ptr, [product(w_mat%dims(1:w_mat%rank))])
    ! output-only
  else
    f_w_mat_ptr => null()
  endif
  !! general array (2D_NOT_real) out
  if (c_associated(w_mat_inv%data_ptr)) then
    call c_f_pointer(w_mat_inv%data_ptr, f_w_mat_inv_ptr, [product(w_mat_inv%dims(1:w_mat_inv%rank))])
    ! output-only
  else
    f_w_mat_inv_ptr => null()
  endif
  call floor_angles_to_w_mat(theta, phi, psi, f_w_mat, f_w_mat_inv)

  ! out: f_w_mat 2D_NOT_real
  if (c_associated(w_mat%data_ptr)) f_w_mat_ptr = mat2vec(f_w_mat, product(w_mat%dims(1:w_mat%rank)))
  ! out: f_w_mat_inv 2D_NOT_real
  if (c_associated(w_mat_inv%data_ptr)) f_w_mat_inv_ptr = mat2vec(f_w_mat_inv, product(w_mat_inv%dims(1:w_mat_inv%rank)))
end subroutine
subroutine fortran_floor_w_mat_to_angles (w_mat, theta, phi, psi, floor0) bind(c)

  use bmad_struct, only: floor_position_struct
  type(array_descriptor_t), intent(in) :: w_mat
  real(rp) :: f_w_mat(3,3)
  real(c_double), pointer :: f_w_mat_ptr(:)
  real(c_double) :: theta  ! 0D_NOT_real
  real(c_double) :: phi  ! 0D_NOT_real
  real(c_double) :: psi  ! 0D_NOT_real
  type(c_ptr), value :: floor0  ! 0D_NOT_type
  type(floor_position_struct), pointer :: f_floor0
  !! general array (2D_NOT_real) in
  if (c_associated(w_mat%data_ptr)) then
    call c_f_pointer(w_mat%data_ptr, f_w_mat_ptr, [product(w_mat%dims(1:w_mat%rank))])
    call vec2mat(f_w_mat_ptr, f_w_mat)
  else
    f_w_mat_ptr => null()
  endif
  nullify(f_floor0)
  if (c_associated(floor0))   call c_f_pointer(floor0, f_floor0)
  call floor_w_mat_to_angles(f_w_mat, theta, phi, psi, f_floor0)

end subroutine
subroutine fortran_form_complex_taylor (re_taylor, im_taylor, complex_taylor) bind(c)

  use bmad_struct, only: complex_taylor_struct, taylor_struct
  type(c_ptr), value :: re_taylor  ! 0D_NOT_type
  type(taylor_struct), pointer :: f_re_taylor
  type(c_ptr), value :: im_taylor  ! 0D_NOT_type
  type(taylor_struct), pointer :: f_im_taylor
  type(c_ptr), value :: complex_taylor  ! 0D_NOT_type
  type(complex_taylor_struct), pointer :: f_complex_taylor
  call c_f_pointer(re_taylor, f_re_taylor)
  call c_f_pointer(im_taylor, f_im_taylor)
  call c_f_pointer(complex_taylor, f_complex_taylor)
  call form_complex_taylor(f_re_taylor, f_im_taylor, f_complex_taylor)

end subroutine
subroutine fortran_form_digested_bmad_file_name (lat_file, digested_file, full_lat_file, &
    use_line) bind(c)

  character(kind=c_char) :: lat_file(*)
  character(len=4096), target :: f_lat_file
  character(kind=c_char) :: digested_file(*)
  character(len=4096), target :: f_digested_file
  character(kind=c_char), optional :: full_lat_file(*)
  character(len=4096), target :: f_full_lat_file
  character(len=4096), pointer :: f_full_lat_file_call_ptr
  character(kind=c_char), optional :: use_line(*)
  character(len=4096), target :: f_use_line
  character(len=4096), pointer :: f_use_line_call_ptr
  call to_f_str(lat_file, f_lat_file)
  call opt_str_in(full_lat_file, f_full_lat_file, f_full_lat_file_call_ptr, .false.)
  call opt_str_in(use_line, f_use_line, f_use_line_call_ptr, .true.)
  call form_digested_bmad_file_name(f_lat_file, f_digested_file, f_full_lat_file_call_ptr, &
      f_use_line_call_ptr)

  call to_c_str(f_digested_file, digested_file)
  if (present(full_lat_file)) call to_c_str(f_full_lat_file, full_lat_file)
end subroutine
subroutine fortran_fringe_here (ele, orbit, particle_at, is_here) bind(c)

  use bmad_struct, only: coord_struct, ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  integer(c_int) :: particle_at  ! 0D_NOT_integer
  logical(c_bool) :: is_here  ! 0D_NOT_logical
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(orbit, f_orbit)
  is_here = fringe_here(f_ele, f_orbit, particle_at)

end subroutine
subroutine fortran_g_bend_from_em_field (b, e, orbit, g_bend) bind(c)

  use bmad_struct, only: coord_struct
  type(array_descriptor_t), intent(in) :: b
  real(rp) :: f_b(3)
  real(c_double), pointer :: f_b_ptr(:)
  type(array_descriptor_t), intent(in) :: e
  real(rp) :: f_e(3)
  real(c_double), pointer :: f_e_ptr(:)
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  type(array_descriptor_t), intent(in) :: g_bend
  real(rp) :: f_g_bend(3)
  real(c_double), pointer :: f_g_bend_ptr(:)
  !! general array (1D_NOT_real) in
  if (c_associated(b%data_ptr)) then
    call c_f_pointer(b%data_ptr, f_b_ptr, [b%dims(1)])
    f_b = f_b_ptr(:)
  else
    f_b_ptr => null()
  endif
  !! general array (1D_NOT_real) in
  if (c_associated(e%data_ptr)) then
    call c_f_pointer(e%data_ptr, f_e_ptr, [e%dims(1)])
    f_e = f_e_ptr(:)
  else
    f_e_ptr => null()
  endif
  call c_f_pointer(orbit, f_orbit)
  !! general array (1D_NOT_real) out
  if (c_associated(g_bend%data_ptr)) then
    call c_f_pointer(g_bend%data_ptr, f_g_bend_ptr, [g_bend%dims(1)])
    ! output-only
  else
    f_g_bend_ptr => null()
  endif
  f_g_bend = g_bend_from_em_field(f_b, f_e, f_orbit)

  ! out: f_g_bend 1D_NOT_real
  if (c_associated(g_bend%data_ptr)) then
    call c_f_pointer(g_bend%data_ptr, f_g_bend_ptr, [g_bend%dims(1)])
    f_g_bend_ptr = f_g_bend(:)
  endif
end subroutine
subroutine fortran_g_bending_strength_from_em_field (ele, param, s_rel, orbit, local_ref_frame, &
    g, dg) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  real(c_double) :: s_rel  ! 0D_NOT_real
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  logical(c_bool) :: local_ref_frame  ! 0D_NOT_logical
  logical :: f_local_ref_frame
  type(array_descriptor_t), intent(in) :: g
  real(rp) :: f_g(3)
  real(c_double), pointer :: f_g_ptr(:)
  type(array_descriptor_t), intent(in) :: dg
  real(rp) :: f_dg(3,3)
  real(c_double), pointer :: f_dg_ptr(:)
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  call c_f_pointer(orbit, f_orbit)
  f_local_ref_frame = local_ref_frame
  !! general array (1D_NOT_real) out
  if (c_associated(g%data_ptr)) then
    call c_f_pointer(g%data_ptr, f_g_ptr, [g%dims(1)])
    ! output-only
  else
    f_g_ptr => null()
  endif
  !! general array (2D_NOT_real) out
  if (c_associated(dg%data_ptr)) then
    call c_f_pointer(dg%data_ptr, f_dg_ptr, [product(dg%dims(1:dg%rank))])
    ! output-only
  else
    f_dg_ptr => null()
  endif
  call g_bending_strength_from_em_field(f_ele, f_param, s_rel, f_orbit, f_local_ref_frame, f_g, &
      f_dg)

  ! out: f_g 1D_NOT_real
  if (c_associated(g%data_ptr)) then
    call c_f_pointer(g%data_ptr, f_g_ptr, [g%dims(1)])
    f_g_ptr = f_g(:)
  endif
  ! out: f_dg 2D_NOT_real
  if (c_associated(dg%data_ptr)) f_dg_ptr = mat2vec(f_dg, product(dg%dims(1:dg%rank)))
end subroutine
subroutine fortran_g_integrals_calc (lat) bind(c)

  use bmad_struct, only: lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  call c_f_pointer(lat, f_lat)
  call g_integrals_calc(f_lat)

end subroutine
subroutine fortran_gamma_ref (ele, gamma) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  real(c_double) :: gamma  ! 0D_NOT_real
  call c_f_pointer(ele, f_ele)
  gamma = gamma_ref(f_ele)

end subroutine
subroutine fortran_gen_grad_at_s_to_gg_a_taylor (ele, gen_grad, s_pos, gg_a, gg_da_ds) bind(c)

  use bmad_struct, only: ele_struct, gen_gradients_struct, gg_taylor_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: gen_grad  ! 0D_NOT_type
  type(gen_gradients_struct), pointer :: f_gen_grad
  real(c_double) :: s_pos  ! 0D_NOT_real
  type(array_descriptor_t), intent(in) :: gg_a
  type(gg_taylor_struct), pointer :: f_gg_a(:)
  type(gg_taylor_struct), pointer :: f_gg_a_ptr(:)
  type(array_descriptor_t), intent(in) :: gg_da_ds
  type(gg_taylor_struct), pointer :: f_gg_da_ds(:)
  type(gg_taylor_struct), pointer :: f_gg_da_ds_ptr(:)
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(gen_grad, f_gen_grad)
  !! type array (1D_NOT_type)
  if (c_associated(gg_a%data_ptr)) then
    call c_f_pointer(gg_a%data_ptr, f_gg_a_ptr, [gg_a%dims(1)])
    f_gg_a => f_gg_a_ptr
  else
    f_gg_a => null()
  endif
  !! type array (1D_NOT_type)
  if (c_associated(gg_da_ds%data_ptr)) then
    call c_f_pointer(gg_da_ds%data_ptr, f_gg_da_ds_ptr, [gg_da_ds%dims(1)])
    f_gg_da_ds => f_gg_da_ds_ptr
  else
    f_gg_da_ds => null()
  endif
  call gen_grad_at_s_to_gg_a_taylor(f_ele, f_gen_grad, s_pos, f_gg_a, f_gg_da_ds)

  ! out: f_gg_a 1D_NOT_type
  ! TODO may require output conversion? 1D_NOT_type
  ! out: f_gg_da_ds 1D_NOT_type
  ! TODO may require output conversion? 1D_NOT_type
end subroutine
subroutine fortran_gen_grad_at_s_to_gg_taylor (ele, gen_grad, s_pos, gg_taylor) bind(c)

  use bmad_struct, only: ele_struct, gen_gradients_struct, gg_taylor_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: gen_grad  ! 0D_NOT_type
  type(gen_gradients_struct), pointer :: f_gen_grad
  real(c_double) :: s_pos  ! 0D_NOT_real
  type(array_descriptor_t), intent(in) :: gg_taylor
  type(gg_taylor_struct), pointer :: f_gg_taylor(:)
  type(gg_taylor_struct), pointer :: f_gg_taylor_ptr(:)
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(gen_grad, f_gen_grad)
  !! type array (1D_NOT_type)
  if (c_associated(gg_taylor%data_ptr)) then
    call c_f_pointer(gg_taylor%data_ptr, f_gg_taylor_ptr, [gg_taylor%dims(1)])
    f_gg_taylor => f_gg_taylor_ptr
  else
    f_gg_taylor => null()
  endif
  call gen_grad_at_s_to_gg_taylor(f_ele, f_gen_grad, s_pos, f_gg_taylor)

  ! out: f_gg_taylor 1D_NOT_type
  ! TODO may require output conversion? 1D_NOT_type
end subroutine
subroutine fortran_get_astra_fieldgrid_name_and_scaling (ele, name_indexx, output_name, &
    field_scale, dimensions) bind(c)

  use bmad_struct, only: ele_struct
  use sim_utils_struct, only: str_index_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: name_indexx  ! 0D_NOT_type
  type(str_index_struct), pointer :: f_name_indexx
  character(kind=c_char) :: output_name(*)
  character(len=4096), target :: f_output_name
  real(c_double) :: field_scale  ! 0D_NOT_real
  integer(c_int), optional :: dimensions  ! 0D_NOT_integer
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(name_indexx, f_name_indexx)
  call get_astra_fieldgrid_name_and_scaling(f_ele, f_name_indexx, f_output_name, field_scale, &
      dimensions)

  call to_c_str(f_output_name, output_name)
end subroutine
subroutine fortran_get_bl_from_fwhm (bound, args, sigma) bind(c)

  real(c_double) :: bound  ! 0D_NOT_real
  type(array_descriptor_t), intent(in) :: args
  REAL(rp) :: f_args(1:8)
  real(c_double), pointer :: f_args_ptr(:)
  real(c_double) :: sigma  ! 0D_NOT_real
  !! general array (1D_NOT_real) in
  if (c_associated(args%data_ptr)) then
    call c_f_pointer(args%data_ptr, f_args_ptr, [args%dims(1)])
    f_args = f_args_ptr(:)
  else
    f_args_ptr => null()
  endif
  call get_bl_from_fwhm(bound, f_args, sigma)

end subroutine
subroutine fortran_get_called_file (delim, call_file, err) bind(c)

  character(kind=c_char) :: delim(*)
  character(len=4096), target :: f_delim
  character(kind=c_char) :: call_file(*)
  character(len=4096), target :: f_call_file
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  call to_f_str(delim, f_delim)
  call to_f_str(call_file, f_call_file)
  f_err = err
  call get_called_file(f_delim, f_call_file, f_err)

end subroutine
subroutine fortran_get_emit_from_sigma_mat (sigma_mat, normal, Nmat, err_flag) bind(c)

  type(array_descriptor_t), intent(in) :: sigma_mat
  real(rp) :: f_sigma_mat(6,6)
  real(c_double), pointer :: f_sigma_mat_ptr(:)
  type(array_descriptor_t), intent(in) :: normal
  real(rp) :: f_normal(3)
  real(c_double), pointer :: f_normal_ptr(:)
  type(array_descriptor_t), intent(in) :: Nmat
  real(rp) :: f_Nmat(6,6)
  real(c_double), pointer :: f_Nmat_ptr(:)
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  !! general array (2D_NOT_real) in
  if (c_associated(sigma_mat%data_ptr)) then
    call c_f_pointer(sigma_mat%data_ptr, f_sigma_mat_ptr, [product(sigma_mat%dims(1:sigma_mat%rank))])
    call vec2mat(f_sigma_mat_ptr, f_sigma_mat)
  else
    f_sigma_mat_ptr => null()
  endif
  !! general array (1D_NOT_real) out
  if (c_associated(normal%data_ptr)) then
    call c_f_pointer(normal%data_ptr, f_normal_ptr, [normal%dims(1)])
    ! output-only
  else
    f_normal_ptr => null()
  endif
  !! general array (2D_NOT_real) in
  if (c_associated(Nmat%data_ptr)) then
    call c_f_pointer(Nmat%data_ptr, f_Nmat_ptr, [product(Nmat%dims(1:Nmat%rank))])
    call vec2mat(f_Nmat_ptr, f_Nmat)
  else
    f_Nmat_ptr => null()
  endif
  call get_emit_from_sigma_mat(f_sigma_mat, f_normal, f_Nmat, f_err_flag)

  ! out: f_normal 1D_NOT_real
  if (c_associated(normal%data_ptr)) then
    call c_f_pointer(normal%data_ptr, f_normal_ptr, [normal%dims(1)])
    f_normal_ptr = f_normal(:)
  endif
  err_flag = f_err_flag
end subroutine
subroutine fortran_get_gpt_fieldgrid_name_and_scaling (ele, name_indexx, output_name, &
    field_scale, ref_time, dimensions) bind(c)

  use bmad_struct, only: ele_struct
  use sim_utils_struct, only: str_index_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: name_indexx  ! 0D_NOT_type
  type(str_index_struct), pointer :: f_name_indexx
  character(kind=c_char) :: output_name(*)
  character(len=4096), target :: f_output_name
  real(c_double) :: field_scale  ! 0D_NOT_real
  real(c_double) :: ref_time  ! 0D_NOT_real
  integer(c_int), optional :: dimensions  ! 0D_NOT_integer
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(name_indexx, f_name_indexx)
  call get_gpt_fieldgrid_name_and_scaling(f_ele, f_name_indexx, f_output_name, field_scale, &
      ref_time, dimensions)

  call to_c_str(f_output_name, output_name)
end subroutine
subroutine fortran_get_list_of_names (ele, err_str, name_list, delim, delim_found, err_flag) &
    bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  character(kind=c_char) :: err_str(*)
  character(len=4096), target :: f_err_str
  type(c_ptr), intent(in), value :: name_list
  type(character_container_alloc), pointer :: f_name_list
  character(200), allocatable :: f_name_list_local(:)
  character(kind=c_char) :: delim(*)
  character(len=4096), target :: f_delim
  logical(c_bool) :: delim_found  ! 0D_NOT_logical
  logical :: f_delim_found
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call c_f_pointer(ele, f_ele)
  call to_f_str(err_str, f_err_str)
  nullify(f_name_list)
  if (c_associated(name_list))   call c_f_pointer(name_list, f_name_list)
  call to_f_str(delim, f_delim)
  f_delim_found = delim_found
  f_err_flag = err_flag
  call get_list_of_names(f_ele, f_err_str, f_name_list_local, f_delim, f_delim_found, &
      f_err_flag)

  !! copy allocatable character result into container
  if (associated(f_name_list)) then
    if (allocated(f_name_list_local)) then
      if (allocated(f_name_list%data)) deallocate(f_name_list%data)
      allocate(f_name_list%data, source=f_name_list_local)
    endif
  endif
end subroutine
subroutine fortran_get_next_word (word, ix_word, delim_list, delim, delim_found, &
    upper_case_word, call_check, err_flag) bind(c)

  character(kind=c_char) :: word(*)
  character(len=4096), target :: f_word
  integer(c_int) :: ix_word  ! 0D_NOT_integer
  character(kind=c_char) :: delim_list(*)
  character(len=4096), target :: f_delim_list
  character(kind=c_char) :: delim(*)
  character(len=4096), target :: f_delim
  logical(c_bool) :: delim_found  ! 0D_NOT_logical
  logical :: f_delim_found
  logical(c_bool), optional :: upper_case_word  ! 0D_NOT_logical
  logical, target :: f_upper_case_word
  logical, pointer :: f_upper_case_word_ptr
  logical(c_bool), optional :: call_check  ! 0D_NOT_logical
  logical, target :: f_call_check
  logical, pointer :: f_call_check_ptr
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call to_f_str(word, f_word)
  call to_f_str(delim_list, f_delim_list)
  call opt_logical_in(upper_case_word, f_upper_case_word, f_upper_case_word_ptr)
  call opt_logical_in(call_check, f_call_check, f_call_check_ptr)
  call get_next_word(f_word, ix_word, f_delim_list, f_delim, f_delim_found, &
      f_upper_case_word_ptr, f_call_check_ptr, f_err_flag)

  call to_c_str(f_delim, delim)
  delim_found = f_delim_found
  err_flag = f_err_flag
end subroutine
subroutine fortran_get_opal_fieldgrid_name_and_scaling (ele, param, name_indexx, output_name, &
    field_scale) bind(c)

  use bmad_struct, only: ele_struct, lat_param_struct
  use sim_utils_struct, only: str_index_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  type(c_ptr), value :: name_indexx  ! 0D_NOT_type
  type(str_index_struct), pointer :: f_name_indexx
  character(kind=c_char) :: output_name(*)
  character(len=4096), target :: f_output_name
  real(c_double) :: field_scale  ! 0D_NOT_real
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  call c_f_pointer(name_indexx, f_name_indexx)
  call get_opal_fieldgrid_name_and_scaling(f_ele, f_param, f_name_indexx, f_output_name, &
      field_scale)

  call to_c_str(f_output_name, output_name)
end subroutine
subroutine fortran_get_overlay_group_names (ele, lat, pele, delim, delim_found, &
    is_control_var_list, err_flag, names_out) bind(c)

  use bmad_struct, only: ele_struct, lat_struct
  use bmad_parser_struct, only: parser_ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  type(c_ptr), value :: pele  ! 0D_NOT_type
  type(parser_ele_struct), pointer :: f_pele
  character(kind=c_char) :: delim(*)
  character(len=4096), target :: f_delim
  logical(c_bool) :: delim_found  ! 0D_NOT_logical
  logical :: f_delim_found
  logical(c_bool) :: is_control_var_list  ! 0D_NOT_logical
  logical :: f_is_control_var_list
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  type(c_ptr), intent(in), value :: names_out
  type(character_container_alloc), pointer :: f_names_out
  character(200), allocatable :: f_names_out_local(:)
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(lat, f_lat)
  call c_f_pointer(pele, f_pele)
  call to_f_str(delim, f_delim)
  f_delim_found = delim_found
  f_is_control_var_list = is_control_var_list
  f_err_flag = err_flag
  nullify(f_names_out)
  if (c_associated(names_out))   call c_f_pointer(names_out, f_names_out)
  call get_overlay_group_names(f_ele, f_lat, f_pele, f_delim, f_delim_found, &
      f_is_control_var_list, f_err_flag, f_names_out_local)

  !! copy allocatable character result into container
  if (associated(f_names_out)) then
    if (allocated(f_names_out_local)) then
      if (allocated(f_names_out%data)) deallocate(f_names_out%data)
      allocate(f_names_out%data, source=f_names_out_local)
    endif
  endif
end subroutine
subroutine fortran_get_sequence_args (seq_name, arg_list, delim, err_flag) bind(c)

  character(kind=c_char) :: seq_name(*)
  character(len=4096), target :: f_seq_name
  type(c_ptr), intent(in), value :: arg_list
  type(character_container_alloc), pointer :: f_arg_list
  character(200), allocatable :: f_arg_list_local(:)
  character(kind=c_char) :: delim(*)
  character(len=4096), target :: f_delim
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call to_f_str(seq_name, f_seq_name)
  nullify(f_arg_list)
  if (c_associated(arg_list))   call c_f_pointer(arg_list, f_arg_list)
  call to_f_str(delim, f_delim)
  f_err_flag = err_flag
  call get_sequence_args(f_seq_name, f_arg_list_local, f_delim, f_err_flag)

  !! copy allocatable character result into container
  if (associated(f_arg_list)) then
    if (allocated(f_arg_list_local)) then
      if (allocated(f_arg_list%data)) deallocate(f_arg_list%data)
      allocate(f_arg_list%data, source=f_arg_list_local)
    endif
  endif
end subroutine
subroutine fortran_get_slave_list (lord, slaves, n_slave) bind(c)

  use bmad_struct, only: ele_pointer_struct, ele_struct
  type(c_ptr), value :: lord  ! 0D_NOT_type
  type(ele_struct), pointer :: f_lord
  type(c_ptr), intent(in), value :: slaves
  type(ele_pointer_struct_container_alloc), pointer :: f_slaves
  integer(c_int) :: n_slave  ! 0D_NOT_integer
  call c_f_pointer(lord, f_lord)
  nullify(f_slaves)
  if (c_associated(slaves))   call c_f_pointer(slaves, f_slaves)
  call get_slave_list(f_lord, f_slaves%data, n_slave)

end subroutine
subroutine fortran_get_switch (name, name_list, switch_, err, ele, delim, delim_found) bind(c)

  use bmad_struct, only: ele_struct
  character(kind=c_char) :: name(*)
  character(len=4096), target :: f_name
  type(c_ptr), intent(in), value :: name_list
  type(character_container_alloc), pointer :: f_name_list
  character(200), allocatable :: f_name_list_local(:)
  integer(c_int) :: switch_  ! 0D_NOT_integer
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  character(kind=c_char) :: delim(*)
  character(len=4096), target :: f_delim
  logical(c_bool) :: delim_found  ! 0D_NOT_logical
  logical :: f_delim_found
  call to_f_str(name, f_name)
  nullify(f_name_list)
  if (c_associated(name_list))   call c_f_pointer(name_list, f_name_list)
  if (associated(f_name_list)) then
    if (allocated(f_name_list%data)) then
      allocate(f_name_list_local, mold=f_name_list%data)
      f_name_list_local = f_name_list%data
    endif
  endif
  f_err = err
  call c_f_pointer(ele, f_ele)
  call to_f_str(delim, f_delim)
  f_delim_found = delim_found
  call get_switch(f_name, f_name_list_local, switch_, f_err, f_ele, f_delim, f_delim_found)

  !! copy allocatable character result into container
  if (associated(f_name_list)) then
    if (allocated(f_name_list_local)) then
      if (allocated(f_name_list%data)) deallocate(f_name_list%data)
      allocate(f_name_list%data, source=f_name_list_local)
    endif
  endif
end subroutine
subroutine fortran_gg_coef_table_init () bind(c)

  call gg_coef_table_init()

end subroutine
subroutine fortran_gg_set_block_001 () bind(c)

  call gg_set_block_001()

end subroutine
subroutine fortran_gg_set_block_002 () bind(c)

  call gg_set_block_002()

end subroutine
subroutine fortran_gg_set_block_003 () bind(c)

  call gg_set_block_003()

end subroutine
subroutine fortran_gg_set_block_004 () bind(c)

  call gg_set_block_004()

end subroutine
subroutine fortran_gg_set_block_005 () bind(c)

  call gg_set_block_005()

end subroutine
subroutine fortran_gg_set_block_006 () bind(c)

  call gg_set_block_006()

end subroutine
subroutine fortran_gg_set_block_007 () bind(c)

  call gg_set_block_007()

end subroutine
subroutine fortran_gg_set_block_008 () bind(c)

  call gg_set_block_008()

end subroutine
subroutine fortran_gg_set_block_009 () bind(c)

  call gg_set_block_009()

end subroutine
subroutine fortran_gg_set_block_010 () bind(c)

  call gg_set_block_010()

end subroutine
subroutine fortran_gg_set_block_011 () bind(c)

  call gg_set_block_011()

end subroutine
subroutine fortran_gg_set_block_012 () bind(c)

  call gg_set_block_012()

end subroutine
subroutine fortran_gg_set_block_013 () bind(c)

  call gg_set_block_013()

end subroutine
subroutine fortran_gg_set_block_014 () bind(c)

  call gg_set_block_014()

end subroutine
subroutine fortran_gg_taylor_equal_gg_taylor (gg_taylor1, gg_taylor2) bind(c)

  use bmad_struct, only: gg_taylor_struct
  type(c_ptr), value :: gg_taylor1  ! 0D_NOT_type
  type(gg_taylor_struct), pointer :: f_gg_taylor1
  type(c_ptr), value :: gg_taylor2  ! 0D_NOT_type
  type(gg_taylor_struct), pointer :: f_gg_taylor2
  call c_f_pointer(gg_taylor1, f_gg_taylor1)
  call c_f_pointer(gg_taylor2, f_gg_taylor2)
  call gg_taylor_equal_gg_taylor(f_gg_taylor1, f_gg_taylor2)

end subroutine
subroutine fortran_gg_taylors_equal_gg_taylors (gg_taylor1, gg_taylor2) bind(c)

  use bmad_struct, only: gg_taylor_struct
  type(array_descriptor_t), intent(in) :: gg_taylor1
  type(gg_taylor_struct), pointer :: f_gg_taylor1(:)
  type(gg_taylor_struct), pointer :: f_gg_taylor1_ptr(:)
  type(array_descriptor_t), intent(in) :: gg_taylor2
  type(gg_taylor_struct), pointer :: f_gg_taylor2(:)
  type(gg_taylor_struct), pointer :: f_gg_taylor2_ptr(:)
  !! type array (1D_NOT_type)
  if (c_associated(gg_taylor1%data_ptr)) then
    call c_f_pointer(gg_taylor1%data_ptr, f_gg_taylor1_ptr, [gg_taylor1%dims(1)])
    f_gg_taylor1 => f_gg_taylor1_ptr
  else
    f_gg_taylor1 => null()
  endif
  !! type array (1D_NOT_type)
  if (c_associated(gg_taylor2%data_ptr)) then
    call c_f_pointer(gg_taylor2%data_ptr, f_gg_taylor2_ptr, [gg_taylor2%dims(1)])
    f_gg_taylor2 => f_gg_taylor2_ptr
  else
    f_gg_taylor2 => null()
  endif
  call gg_taylors_equal_gg_taylors(f_gg_taylor1, f_gg_taylor2)

end subroutine
subroutine fortran_gpt_field_grid_scaling (ele, dimensions, field_scale, ref_time) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  integer(c_int) :: dimensions  ! 0D_NOT_integer
  real(c_double) :: field_scale  ! 0D_NOT_real
  real(c_double) :: ref_time  ! 0D_NOT_real
  call c_f_pointer(ele, f_ele)
  call gpt_field_grid_scaling(f_ele, dimensions, field_scale, ref_time)

end subroutine
subroutine fortran_gpt_max_field_reference (pt0, ele, field_value) bind(c)

  use bmad_struct, only: ele_struct, grid_field_pt1_struct
  type(c_ptr), value :: pt0  ! 0D_NOT_type
  type(grid_field_pt1_struct), pointer :: f_pt0
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  real(c_double) :: field_value  ! 0D_NOT_real
  call c_f_pointer(pt0, f_pt0)
  call c_f_pointer(ele, f_ele)
  field_value = gpt_max_field_reference(f_pt0, f_ele)

end subroutine
subroutine fortran_gpt_to_particle_bunch (gpt_file, ele, bunch, err_flag) bind(c)

  use bmad_struct, only: bunch_struct, ele_struct
  character(kind=c_char) :: gpt_file(*)
  character(len=4096), target :: f_gpt_file
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: bunch  ! 0D_NOT_type
  type(bunch_struct), pointer :: f_bunch
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call to_f_str(gpt_file, f_gpt_file)
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(bunch, f_bunch)
  call gpt_to_particle_bunch(f_gpt_file, f_ele, f_bunch, f_err_flag)

  err_flag = f_err_flag
end subroutine
subroutine fortran_gradient_shift_sr_wake (ele, param, grad_shift) bind(c)

  use bmad_struct, only: ele_struct, lat_param_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  real(c_double) :: grad_shift  ! 0D_NOT_real
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  grad_shift = gradient_shift_sr_wake(f_ele, f_param)

end subroutine
subroutine fortran_grid_field_interpolate (ele, orbit, grid, g_field, err_flag, x1, x2, x3, &
    allow_s_out_of_bounds, print_err) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, grid_field_pt1_struct, grid_field_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  type(c_ptr), value :: grid  ! 0D_NOT_type
  type(grid_field_struct), pointer :: f_grid
  type(c_ptr), value :: g_field  ! 0D_NOT_type
  type(grid_field_pt1_struct), pointer :: f_g_field
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  real(c_double) :: x1  ! 0D_NOT_real
  real(c_double), optional :: x2  ! 0D_NOT_real
  real(c_double), optional :: x3  ! 0D_NOT_real
  logical(c_bool), optional :: allow_s_out_of_bounds  ! 0D_NOT_logical
  logical, target :: f_allow_s_out_of_bounds
  logical, pointer :: f_allow_s_out_of_bounds_ptr
  logical(c_bool), optional :: print_err  ! 0D_NOT_logical
  logical, target :: f_print_err
  logical, pointer :: f_print_err_ptr
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(orbit, f_orbit)
  call c_f_pointer(grid, f_grid)
  call c_f_pointer(g_field, f_g_field)
  f_err_flag = err_flag
  call opt_logical_in(allow_s_out_of_bounds, f_allow_s_out_of_bounds, f_allow_s_out_of_bounds_ptr)
  call opt_logical_in(print_err, f_print_err, f_print_err_ptr)
  call grid_field_interpolate(f_ele, f_orbit, f_grid, f_g_field, f_err_flag, x1, x2, x3, &
      f_allow_s_out_of_bounds_ptr, f_print_err_ptr)

end subroutine
subroutine fortran_hard_multipole_edge_kick (ele, param, particle_at, orbit, mat6, make_matrix) &
    bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  integer(c_int) :: particle_at  ! 0D_NOT_integer
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  type(array_descriptor_t), intent(in) :: mat6
  real(rp) :: f_mat6(6,6)
  real(c_double), pointer :: f_mat6_ptr(:)
  logical(c_bool), optional :: make_matrix  ! 0D_NOT_logical
  logical, target :: f_make_matrix
  logical, pointer :: f_make_matrix_ptr
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  call c_f_pointer(orbit, f_orbit)
  !! general array (2D_NOT_real) inout
  if (c_associated(mat6%data_ptr)) then
    call c_f_pointer(mat6%data_ptr, f_mat6_ptr, [product(mat6%dims(1:mat6%rank))])
    call vec2mat(f_mat6_ptr, f_mat6)
  else
    f_mat6_ptr => null()
  endif
  call opt_logical_in(make_matrix, f_make_matrix, f_make_matrix_ptr)
  call hard_multipole_edge_kick(f_ele, f_param, particle_at, f_orbit, f_mat6, &
      f_make_matrix_ptr)

end subroutine
subroutine fortran_has_attribute (ele, attrib, has_it) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  character(kind=c_char) :: attrib(*)
  character(len=4096), target :: f_attrib
  logical(c_bool) :: has_it  ! 0D_NOT_logical
  call c_f_pointer(ele, f_ele)
  call to_f_str(attrib, f_attrib)
  has_it = has_attribute(f_ele, f_attrib)

end subroutine
subroutine fortran_has_curvature (phot_ele, curved) bind(c)

  use bmad_struct, only: photon_element_struct
  type(c_ptr), value :: phot_ele  ! 0D_NOT_type
  type(photon_element_struct), pointer :: f_phot_ele
  logical(c_bool) :: curved  ! 0D_NOT_logical
  call c_f_pointer(phot_ele, f_phot_ele)
  curved = has_curvature(f_phot_ele)

end subroutine
subroutine fortran_has_orientation_attributes (ele, has_attribs) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  logical(c_bool) :: has_attribs  ! 0D_NOT_logical
  call c_f_pointer(ele, f_ele)
  has_attribs = has_orientation_attributes(f_ele)

end subroutine
subroutine fortran_hdf5_read_beam (file_name, beam, error, ele, pmd_header, &
    print_mom_shift_warning, conserve_momentum) bind(c)

  use bmad_struct, only: beam_struct, ele_struct, pmd_header_struct
  character(kind=c_char) :: file_name(*)
  character(len=4096), target :: f_file_name
  type(c_ptr), value :: beam  ! 0D_NOT_type
  type(beam_struct), pointer :: f_beam
  logical(c_bool) :: error  ! 0D_NOT_logical
  logical :: f_error
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: pmd_header  ! 0D_NOT_type
  type(pmd_header_struct), pointer :: f_pmd_header
  logical(c_bool), optional :: print_mom_shift_warning  ! 0D_NOT_logical
  logical, target :: f_print_mom_shift_warning
  logical, pointer :: f_print_mom_shift_warning_ptr
  logical(c_bool), optional :: conserve_momentum  ! 0D_NOT_logical
  logical, target :: f_conserve_momentum
  logical, pointer :: f_conserve_momentum_ptr
  call to_f_str(file_name, f_file_name)
  call c_f_pointer(beam, f_beam)
  f_error = error
  nullify(f_ele)
  if (c_associated(ele))   call c_f_pointer(ele, f_ele)
  nullify(f_pmd_header)
  if (c_associated(pmd_header))   call c_f_pointer(pmd_header, f_pmd_header)
  call opt_logical_in(print_mom_shift_warning, f_print_mom_shift_warning, f_print_mom_shift_warning_ptr)
  call opt_logical_in(conserve_momentum, f_conserve_momentum, f_conserve_momentum_ptr)
  call hdf5_read_beam(f_file_name, f_beam, f_error, f_ele, f_pmd_header, &
      f_print_mom_shift_warning_ptr, f_conserve_momentum_ptr)

end subroutine
subroutine fortran_hdf5_read_grid_field (file_name, ele, g_field, err_flag, pmd_header, &
    combine) bind(c)

  use bmad_struct, only: ele_struct, grid_field_struct, pmd_header_struct
  character(kind=c_char) :: file_name(*)
  character(len=4096), target :: f_file_name
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(array_descriptor_t), intent(in) :: g_field
  type(grid_field_struct), pointer :: f_g_field(:)
  type(grid_field_struct), pointer :: f_g_field_ptr(:)
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  type(c_ptr), value :: pmd_header  ! 0D_NOT_type
  type(pmd_header_struct), pointer :: f_pmd_header
  logical(c_bool), optional :: combine  ! 0D_NOT_logical
  logical, target :: f_combine
  logical, pointer :: f_combine_ptr
  call to_f_str(file_name, f_file_name)
  call c_f_pointer(ele, f_ele)
  !! type array (1D_PTR_type)
  if (c_associated(g_field%data_ptr)) then
    call c_f_pointer(g_field%data_ptr, f_g_field_ptr, [g_field%dims(1)])
    f_g_field => f_g_field_ptr
  else
    f_g_field => null()
  endif
  f_err_flag = err_flag
  nullify(f_pmd_header)
  if (c_associated(pmd_header))   call c_f_pointer(pmd_header, f_pmd_header)
  call opt_logical_in(combine, f_combine, f_combine_ptr)
  call hdf5_read_grid_field(f_file_name, f_ele, f_g_field, f_err_flag, f_pmd_header, &
      f_combine_ptr)

end subroutine
subroutine fortran_hdf5_write_beam (file_name, bunches, append, error, lat, alive_only, &
    as_patches) bind(c)

  use bmad_struct, only: bunch_struct, lat_struct
  character(kind=c_char) :: file_name(*)
  character(len=4096), target :: f_file_name
  type(array_descriptor_t), intent(in) :: bunches
  type(bunch_struct), pointer :: f_bunches(:)
  type(bunch_struct), pointer :: f_bunches_ptr(:)
  logical(c_bool) :: append  ! 0D_NOT_logical
  logical :: f_append
  logical(c_bool) :: error  ! 0D_NOT_logical
  logical :: f_error
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  logical(c_bool), optional :: alive_only  ! 0D_NOT_logical
  logical, target :: f_alive_only
  logical, pointer :: f_alive_only_ptr
  logical(c_bool), optional :: as_patches  ! 0D_NOT_logical
  logical, target :: f_as_patches
  logical, pointer :: f_as_patches_ptr
  call to_f_str(file_name, f_file_name)
  !! type array (1D_NOT_type)
  if (c_associated(bunches%data_ptr)) then
    call c_f_pointer(bunches%data_ptr, f_bunches_ptr, [bunches%dims(1)])
    f_bunches => f_bunches_ptr
  else
    f_bunches => null()
  endif
  f_append = append
  f_error = error
  nullify(f_lat)
  if (c_associated(lat))   call c_f_pointer(lat, f_lat)
  call opt_logical_in(alive_only, f_alive_only, f_alive_only_ptr)
  call opt_logical_in(as_patches, f_as_patches, f_as_patches_ptr)
  call hdf5_write_beam(f_file_name, f_bunches, f_append, f_error, f_lat, f_alive_only_ptr, &
      f_as_patches_ptr)

end subroutine
subroutine fortran_hdf5_write_grid_field (file_name, ele, g_field, err_flag) bind(c)

  use bmad_struct, only: ele_struct, grid_field_struct
  character(kind=c_char) :: file_name(*)
  character(len=4096), target :: f_file_name
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(array_descriptor_t), intent(in) :: g_field
  type(grid_field_struct), pointer :: f_g_field(:)
  type(grid_field_struct), pointer :: f_g_field_ptr(:)
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call to_f_str(file_name, f_file_name)
  call c_f_pointer(ele, f_ele)
  !! type array (1D_NOT_type)
  if (c_associated(g_field%data_ptr)) then
    call c_f_pointer(g_field%data_ptr, f_g_field_ptr, [g_field%dims(1)])
    f_g_field => f_g_field_ptr
  else
    f_g_field => null()
  endif
  f_err_flag = err_flag
  call hdf5_write_grid_field(f_file_name, f_ele, f_g_field, f_err_flag)

end subroutine
subroutine fortran_hwang_bend_edge_kick (ele, param, particle_at, orb, mat6, make_matrix) &
    bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  integer(c_int) :: particle_at  ! 0D_NOT_integer
  type(c_ptr), value :: orb  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orb
  type(array_descriptor_t), intent(in) :: mat6
  real(rp) :: f_mat6(6,6)
  real(c_double), pointer :: f_mat6_ptr(:)
  logical(c_bool), optional :: make_matrix  ! 0D_NOT_logical
  logical, target :: f_make_matrix
  logical, pointer :: f_make_matrix_ptr
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  call c_f_pointer(orb, f_orb)
  !! general array (2D_NOT_real) inout
  if (c_associated(mat6%data_ptr)) then
    call c_f_pointer(mat6%data_ptr, f_mat6_ptr, [product(mat6%dims(1:mat6%rank))])
    call vec2mat(f_mat6_ptr, f_mat6)
  else
    f_mat6_ptr => null()
  endif
  call opt_logical_in(make_matrix, f_make_matrix, f_make_matrix_ptr)
  call hwang_bend_edge_kick(f_ele, f_param, particle_at, f_orb, f_mat6, f_make_matrix_ptr)

end subroutine
subroutine fortran_i_csr (kick1, i_bin, csr) bind(c)

  use csr_and_space_charge_mod, only: csr_kick1_struct, csr_struct
  type(c_ptr), value :: kick1  ! 0D_NOT_type
  type(csr_kick1_struct), pointer :: f_kick1
  integer(c_int) :: i_bin  ! 0D_NOT_integer
  type(c_ptr), value :: csr  ! 0D_NOT_type
  type(csr_struct), pointer :: f_csr
  call c_f_pointer(kick1, f_kick1)
  call c_f_pointer(csr, f_csr)
  call i_csr(f_kick1, i_bin, f_csr)

end subroutine
subroutine fortran_ibs1 (lat, ibs_sim_params, rates, i, s) bind(c)

  use bmad_struct, only: lat_struct
  use ibs_mod, only: ibs_sim_param_struct
  use ibs_rates_mod, only: ibs_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  type(c_ptr), value :: ibs_sim_params  ! 0D_NOT_type
  type(ibs_sim_param_struct), pointer :: f_ibs_sim_params
  type(c_ptr), value :: rates  ! 0D_NOT_type
  type(ibs_struct), pointer :: f_rates
  integer(c_int), optional :: i  ! 0D_NOT_integer
  real(c_double), optional :: s  ! 0D_NOT_real
  call c_f_pointer(lat, f_lat)
  call c_f_pointer(ibs_sim_params, f_ibs_sim_params)
  call c_f_pointer(rates, f_rates)
  call ibs1(f_lat, f_ibs_sim_params, f_rates, i, s)

end subroutine
subroutine fortran_ibs_blowup1turn (lat, ibs_sim_params) bind(c)

  use bmad_struct, only: lat_struct
  use ibs_mod, only: ibs_sim_param_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  type(c_ptr), value :: ibs_sim_params  ! 0D_NOT_type
  type(ibs_sim_param_struct), pointer :: f_ibs_sim_params
  call c_f_pointer(lat, f_lat)
  call c_f_pointer(ibs_sim_params, f_ibs_sim_params)
  call ibs_blowup1turn(f_lat, f_ibs_sim_params)

end subroutine
subroutine fortran_ibs_delta_calc (lat, ix, ibs_sim_params, sigma_mat, delta_sigma_energy, &
    delta_emit_a, delta_emit_b) bind(c)

  use bmad_struct, only: lat_struct
  use ibs_mod, only: ibs_sim_param_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  integer(c_int) :: ix  ! 0D_NOT_integer
  type(c_ptr), value :: ibs_sim_params  ! 0D_NOT_type
  type(ibs_sim_param_struct), pointer :: f_ibs_sim_params
  type(array_descriptor_t), intent(in) :: sigma_mat
  real(rp) :: f_sigma_mat(6,6)
  real(c_double), pointer :: f_sigma_mat_ptr(:)
  real(c_double) :: delta_sigma_energy  ! 0D_NOT_real
  real(c_double) :: delta_emit_a  ! 0D_NOT_real
  real(c_double) :: delta_emit_b  ! 0D_NOT_real
  call c_f_pointer(lat, f_lat)
  call c_f_pointer(ibs_sim_params, f_ibs_sim_params)
  !! general array (2D_NOT_real) in
  if (c_associated(sigma_mat%data_ptr)) then
    call c_f_pointer(sigma_mat%data_ptr, f_sigma_mat_ptr, [product(sigma_mat%dims(1:sigma_mat%rank))])
    call vec2mat(f_sigma_mat_ptr, f_sigma_mat)
  else
    f_sigma_mat_ptr => null()
  endif
  call ibs_delta_calc(f_lat, ix, f_ibs_sim_params, f_sigma_mat, delta_sigma_energy, &
      delta_emit_a, delta_emit_b)

end subroutine
subroutine fortran_ibs_equib_der (lat, ibs_sim_params, inmode, ibsmode, granularity) bind(c)

  use bmad_struct, only: lat_struct, normal_modes_struct
  use ibs_mod, only: ibs_sim_param_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  type(c_ptr), value :: ibs_sim_params  ! 0D_NOT_type
  type(ibs_sim_param_struct), pointer :: f_ibs_sim_params
  type(c_ptr), value :: inmode  ! 0D_NOT_type
  type(normal_modes_struct), pointer :: f_inmode
  type(c_ptr), value :: ibsmode  ! 0D_NOT_type
  type(normal_modes_struct), pointer :: f_ibsmode
  real(c_double) :: granularity  ! 0D_NOT_real
  call c_f_pointer(lat, f_lat)
  call c_f_pointer(ibs_sim_params, f_ibs_sim_params)
  call c_f_pointer(inmode, f_inmode)
  call c_f_pointer(ibsmode, f_ibsmode)
  call ibs_equib_der(f_lat, f_ibs_sim_params, f_inmode, f_ibsmode, granularity)

end subroutine
subroutine fortran_ibs_equib_rlx (lat, ibs_sim_params, inmode, ibsmode, ratio, initial_blow_up, &
    granularity) bind(c)

  use bmad_struct, only: lat_struct, normal_modes_struct
  use ibs_mod, only: ibs_sim_param_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  type(c_ptr), value :: ibs_sim_params  ! 0D_NOT_type
  type(ibs_sim_param_struct), pointer :: f_ibs_sim_params
  type(c_ptr), value :: inmode  ! 0D_NOT_type
  type(normal_modes_struct), pointer :: f_inmode
  type(c_ptr), value :: ibsmode  ! 0D_NOT_type
  type(normal_modes_struct), pointer :: f_ibsmode
  real(c_double) :: ratio  ! 0D_NOT_real
  type(array_descriptor_t), intent(in) :: initial_blow_up
  real(rp) :: f_initial_blow_up(3)
  real(c_double), pointer :: f_initial_blow_up_ptr(:)
  real(c_double) :: granularity  ! 0D_NOT_real
  call c_f_pointer(lat, f_lat)
  call c_f_pointer(ibs_sim_params, f_ibs_sim_params)
  call c_f_pointer(inmode, f_inmode)
  call c_f_pointer(ibsmode, f_ibsmode)
  !! general array (1D_NOT_real) in
  if (c_associated(initial_blow_up%data_ptr)) then
    call c_f_pointer(initial_blow_up%data_ptr, f_initial_blow_up_ptr, [initial_blow_up%dims(1)])
    f_initial_blow_up = f_initial_blow_up_ptr(:)
  else
    f_initial_blow_up_ptr => null()
  endif
  call ibs_equib_rlx(f_lat, f_ibs_sim_params, f_inmode, f_ibsmode, ratio, f_initial_blow_up, &
      granularity)

end subroutine
subroutine fortran_ibs_lifetime (lat, ibs_sim_params, maxratio, lifetime, granularity) bind(c)

  use bmad_struct, only: lat_struct
  use ibs_mod, only: ibs_lifetime_struct, ibs_maxratio_struct, ibs_sim_param_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  type(c_ptr), value :: ibs_sim_params  ! 0D_NOT_type
  type(ibs_sim_param_struct), pointer :: f_ibs_sim_params
  type(c_ptr), value :: maxratio  ! 0D_NOT_type
  type(ibs_maxratio_struct), pointer :: f_maxratio
  type(c_ptr), value :: lifetime  ! 0D_NOT_type
  type(ibs_lifetime_struct), pointer :: f_lifetime
  real(c_double) :: granularity  ! 0D_NOT_real
  call c_f_pointer(lat, f_lat)
  call c_f_pointer(ibs_sim_params, f_ibs_sim_params)
  call c_f_pointer(maxratio, f_maxratio)
  call c_f_pointer(lifetime, f_lifetime)
  call ibs_lifetime(f_lat, f_ibs_sim_params, f_maxratio, f_lifetime, granularity)

end subroutine
subroutine fortran_ibs_matrix_c (sigma_mat, tail_cut, tau, energy, n_part, species, ibs_mat) &
    bind(c)

  type(array_descriptor_t), intent(in) :: sigma_mat
  real(rp) :: f_sigma_mat(6,6)
  real(c_double), pointer :: f_sigma_mat_ptr(:)
  logical(c_bool) :: tail_cut  ! 0D_NOT_logical
  logical :: f_tail_cut
  real(c_double) :: tau  ! 0D_NOT_real
  real(c_double) :: energy  ! 0D_NOT_real
  real(c_double) :: n_part  ! 0D_NOT_real
  integer(c_int) :: species  ! 0D_NOT_integer
  type(array_descriptor_t), intent(in) :: ibs_mat
  real(rp) :: f_ibs_mat(6,6)
  real(c_double), pointer :: f_ibs_mat_ptr(:)
  !! general array (2D_NOT_real) inout
  if (c_associated(sigma_mat%data_ptr)) then
    call c_f_pointer(sigma_mat%data_ptr, f_sigma_mat_ptr, [product(sigma_mat%dims(1:sigma_mat%rank))])
    call vec2mat(f_sigma_mat_ptr, f_sigma_mat)
  else
    f_sigma_mat_ptr => null()
  endif
  f_tail_cut = tail_cut
  !! general array (2D_NOT_real) out
  if (c_associated(ibs_mat%data_ptr)) then
    call c_f_pointer(ibs_mat%data_ptr, f_ibs_mat_ptr, [product(ibs_mat%dims(1:ibs_mat%rank))])
    ! output-only
  else
    f_ibs_mat_ptr => null()
  endif
  f_ibs_mat = ibs_matrix_c(f_sigma_mat, f_tail_cut, tau, energy, n_part, species)

  ! out: f_ibs_mat 2D_NOT_real
  if (c_associated(ibs_mat%data_ptr)) f_ibs_mat_ptr = mat2vec(f_ibs_mat, product(ibs_mat%dims(1:ibs_mat%rank)))
end subroutine
subroutine fortran_ibs_rates1turn (lat, ibs_sim_params, rates1turn, granularity) bind(c)

  use bmad_struct, only: lat_struct
  use ibs_mod, only: ibs_sim_param_struct
  use ibs_rates_mod, only: ibs_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  type(c_ptr), value :: ibs_sim_params  ! 0D_NOT_type
  type(ibs_sim_param_struct), pointer :: f_ibs_sim_params
  type(c_ptr), value :: rates1turn  ! 0D_NOT_type
  type(ibs_struct), pointer :: f_rates1turn
  real(c_double) :: granularity  ! 0D_NOT_real
  call c_f_pointer(lat, f_lat)
  call c_f_pointer(ibs_sim_params, f_ibs_sim_params)
  call c_f_pointer(rates1turn, f_rates1turn)
  call ibs_rates1turn(f_lat, f_ibs_sim_params, f_rates1turn, granularity)

end subroutine
subroutine fortran_igfcoulombfun (u, v, w, gam, dx, dy, dz, res) bind(c)

  real(c_double) :: u  ! 0D_NOT_real
  real(c_double) :: v  ! 0D_NOT_real
  real(c_double) :: w  ! 0D_NOT_real
  real(c_double) :: gam  ! 0D_NOT_real
  real(c_double) :: dx  ! 0D_NOT_real
  real(c_double) :: dy  ! 0D_NOT_real
  real(c_double) :: dz  ! 0D_NOT_real
  real(c_double) :: res  ! 0D_NOT_real
  res = igfcoulombfun(u, v, w, gam, dx, dy, dz)

end subroutine
subroutine fortran_igfexfun (u, v, w, gam, dx, dy, dz, res) bind(c)

  real(c_double) :: u  ! 0D_NOT_real
  real(c_double) :: v  ! 0D_NOT_real
  real(c_double) :: w  ! 0D_NOT_real
  real(c_double) :: gam  ! 0D_NOT_real
  real(c_double) :: dx  ! 0D_NOT_real
  real(c_double) :: dy  ! 0D_NOT_real
  real(c_double) :: dz  ! 0D_NOT_real
  real(c_double) :: res  ! 0D_NOT_real
  res = igfexfun(u, v, w, gam, dx, dy, dz)

end subroutine
subroutine fortran_igfeyfun (u, v, w, gam, dx, dy, dz, res) bind(c)

  real(c_double) :: u  ! 0D_NOT_real
  real(c_double) :: v  ! 0D_NOT_real
  real(c_double) :: w  ! 0D_NOT_real
  real(c_double) :: gam  ! 0D_NOT_real
  real(c_double) :: dx  ! 0D_NOT_real
  real(c_double) :: dy  ! 0D_NOT_real
  real(c_double) :: dz  ! 0D_NOT_real
  real(c_double) :: res  ! 0D_NOT_real
  res = igfeyfun(u, v, w, gam, dx, dy, dz)

end subroutine
subroutine fortran_igfezfun (u, v, w, gam, dx, dy, dz, res) bind(c)

  real(c_double) :: u  ! 0D_NOT_real
  real(c_double) :: v  ! 0D_NOT_real
  real(c_double) :: w  ! 0D_NOT_real
  real(c_double) :: gam  ! 0D_NOT_real
  real(c_double) :: dx  ! 0D_NOT_real
  real(c_double) :: dy  ! 0D_NOT_real
  real(c_double) :: dz  ! 0D_NOT_real
  real(c_double) :: res  ! 0D_NOT_real
  res = igfezfun(u, v, w, gam, dx, dy, dz)

end subroutine
subroutine fortran_image_charge_kick_calc (kick1, csr) bind(c)

  use csr_and_space_charge_mod, only: csr_kick1_struct, csr_struct
  type(c_ptr), value :: kick1  ! 0D_NOT_type
  type(csr_kick1_struct), pointer :: f_kick1
  type(c_ptr), value :: csr  ! 0D_NOT_type
  type(csr_struct), pointer :: f_csr
  call c_f_pointer(kick1, f_kick1)
  call c_f_pointer(csr, f_csr)
  call image_charge_kick_calc(f_kick1, f_csr)

end subroutine
subroutine fortran_init_attribute_name1 (is_ok, ix_key, ix_attrib, name, attrib_state, &
    override) bind(c)

  logical(c_bool) :: is_ok  ! 0D_NOT_logical
  logical :: f_is_ok
  integer(c_int) :: ix_key  ! 0D_NOT_integer
  integer(c_int) :: ix_attrib  ! 0D_NOT_integer
  character(kind=c_char) :: name(*)
  character(len=4096), target :: f_name
  integer(c_int), optional :: attrib_state  ! 0D_NOT_integer
  logical(c_bool), optional :: override  ! 0D_NOT_logical
  logical, target :: f_override
  logical, pointer :: f_override_ptr
  f_is_ok = is_ok
  call to_f_str(name, f_name)
  call opt_logical_in(override, f_override, f_override_ptr)
  call init_attribute_name1(f_is_ok, ix_key, ix_attrib, f_name, attrib_state, f_override_ptr)

  is_ok = f_is_ok
end subroutine
subroutine fortran_init_attribute_name_array () bind(c)

  call init_attribute_name_array()

end subroutine
subroutine fortran_init_beam_distribution (ele, param, beam_init, beam, err_flag, modes, &
    beam_init_set, print_p0c_shift_warning, conserve_momentum) bind(c)

  use bmad_struct, only: beam_init_struct, beam_struct, ele_struct, lat_param_struct, normal_modes_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  type(c_ptr), value :: beam_init  ! 0D_NOT_type
  type(beam_init_struct), pointer :: f_beam_init
  type(c_ptr), value :: beam  ! 0D_NOT_type
  type(beam_struct), pointer :: f_beam
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  type(c_ptr), value :: modes  ! 0D_NOT_type
  type(normal_modes_struct), pointer :: f_modes
  type(c_ptr), value :: beam_init_set  ! 0D_NOT_type
  type(beam_init_struct), pointer :: f_beam_init_set
  logical(c_bool), optional :: print_p0c_shift_warning  ! 0D_NOT_logical
  logical, target :: f_print_p0c_shift_warning
  logical, pointer :: f_print_p0c_shift_warning_ptr
  logical(c_bool), optional :: conserve_momentum  ! 0D_NOT_logical
  logical, target :: f_conserve_momentum
  logical, pointer :: f_conserve_momentum_ptr
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  call c_f_pointer(beam_init, f_beam_init)
  call c_f_pointer(beam, f_beam)
  nullify(f_modes)
  if (c_associated(modes))   call c_f_pointer(modes, f_modes)
  nullify(f_beam_init_set)
  if (c_associated(beam_init_set))   call c_f_pointer(beam_init_set, f_beam_init_set)
  call opt_logical_in(print_p0c_shift_warning, f_print_p0c_shift_warning, f_print_p0c_shift_warning_ptr)
  call opt_logical_in(conserve_momentum, f_conserve_momentum, f_conserve_momentum_ptr)
  call init_beam_distribution(f_ele, f_param, f_beam_init, f_beam, f_err_flag, f_modes, &
      f_beam_init_set, f_print_p0c_shift_warning_ptr, f_conserve_momentum_ptr)

  err_flag = f_err_flag
end subroutine
subroutine fortran_init_bmad () bind(c)

  call init_bmad()

end subroutine
subroutine fortran_init_bmad_parser_common (lat) bind(c)

  use bmad_struct, only: lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  nullify(f_lat)
  if (c_associated(lat))   call c_f_pointer(lat, f_lat)
  call init_bmad_parser_common(f_lat)

end subroutine
subroutine fortran_init_bunch_distribution (ele, param, beam_init, ix_bunch, bunch, err_flag, &
    modes, beam_init_used, print_p0c_shift_warning, conserve_momentum) bind(c)

  use bmad_struct, only: beam_init_struct, bunch_struct, ele_struct, lat_param_struct, normal_modes_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  type(c_ptr), value :: beam_init  ! 0D_NOT_type
  type(beam_init_struct), pointer :: f_beam_init
  integer(c_int) :: ix_bunch  ! 0D_NOT_integer
  type(c_ptr), value :: bunch  ! 0D_NOT_type
  type(bunch_struct), pointer :: f_bunch
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  type(c_ptr), value :: modes  ! 0D_NOT_type
  type(normal_modes_struct), pointer :: f_modes
  type(c_ptr), value :: beam_init_used  ! 0D_NOT_type
  type(beam_init_struct), pointer :: f_beam_init_used
  logical(c_bool), optional :: print_p0c_shift_warning  ! 0D_NOT_logical
  logical, target :: f_print_p0c_shift_warning
  logical, pointer :: f_print_p0c_shift_warning_ptr
  logical(c_bool), optional :: conserve_momentum  ! 0D_NOT_logical
  logical, target :: f_conserve_momentum
  logical, pointer :: f_conserve_momentum_ptr
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  call c_f_pointer(beam_init, f_beam_init)
  call c_f_pointer(bunch, f_bunch)
  nullify(f_modes)
  if (c_associated(modes))   call c_f_pointer(modes, f_modes)
  nullify(f_beam_init_used)
  if (c_associated(beam_init_used))   call c_f_pointer(beam_init_used, f_beam_init_used)
  call opt_logical_in(print_p0c_shift_warning, f_print_p0c_shift_warning, f_print_p0c_shift_warning_ptr)
  call opt_logical_in(conserve_momentum, f_conserve_momentum, f_conserve_momentum_ptr)
  call init_bunch_distribution(f_ele, f_param, f_beam_init, ix_bunch, f_bunch, f_err_flag, &
      f_modes, f_beam_init_used, f_print_p0c_shift_warning_ptr, f_conserve_momentum_ptr)

  err_flag = f_err_flag
end subroutine
subroutine fortran_init_complex_taylor_series (complex_taylor, n_term, save) bind(c)

  use bmad_struct, only: complex_taylor_struct
  type(c_ptr), value :: complex_taylor  ! 0D_NOT_type
  type(complex_taylor_struct), pointer :: f_complex_taylor
  integer(c_int) :: n_term  ! 0D_NOT_integer
  logical(c_bool), optional :: save  ! 0D_NOT_logical
  logical, target :: f_save
  logical, pointer :: f_save_ptr
  call c_f_pointer(complex_taylor, f_complex_taylor)
  call opt_logical_in(save, f_save, f_save_ptr)
  call init_complex_taylor_series(f_complex_taylor, n_term, f_save_ptr)

end subroutine
subroutine fortran_init_coord1 (orb, vec, ele, element_end, particle, direction, E_photon, &
    t_offset, shift_vec6, spin, s_pos, random_on) bind(c)

  use bmad_struct, only: coord_struct, ele_struct
  type(c_ptr), value :: orb  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orb
  type(array_descriptor_t), intent(in) :: vec
  real(rp) :: f_vec(6)
  real(c_double), pointer :: f_vec_ptr(:)
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  integer(c_int), optional :: element_end  ! 0D_NOT_integer
  integer(c_int), optional :: particle  ! 0D_NOT_integer
  integer(c_int), optional :: direction  ! 0D_NOT_integer
  real(c_double), optional :: E_photon  ! 0D_NOT_real
  real(c_double), optional :: t_offset  ! 0D_NOT_real
  logical(c_bool), optional :: shift_vec6  ! 0D_NOT_logical
  logical, target :: f_shift_vec6
  logical, pointer :: f_shift_vec6_ptr
  type(array_descriptor_t), intent(in) :: spin
  real(rp) :: f_spin(3)
  real(c_double), pointer :: f_spin_ptr(:)
  real(c_double), optional :: s_pos  ! 0D_NOT_real
  logical(c_bool), optional :: random_on  ! 0D_NOT_logical
  logical, target :: f_random_on
  logical, pointer :: f_random_on_ptr
  call c_f_pointer(orb, f_orb)
  !! general array (1D_NOT_real) in
  if (c_associated(vec%data_ptr)) then
    call c_f_pointer(vec%data_ptr, f_vec_ptr, [vec%dims(1)])
    f_vec = f_vec_ptr(:)
  else
    f_vec_ptr => null()
  endif
  nullify(f_ele)
  if (c_associated(ele))   call c_f_pointer(ele, f_ele)
  call opt_logical_in(shift_vec6, f_shift_vec6, f_shift_vec6_ptr)
  !! general array (1D_NOT_real) in
  if (c_associated(spin%data_ptr)) then
    call c_f_pointer(spin%data_ptr, f_spin_ptr, [spin%dims(1)])
    f_spin = f_spin_ptr(:)
  else
    f_spin_ptr => null()
  endif
  call opt_logical_in(random_on, f_random_on, f_random_on_ptr)
  call init_coord(f_orb, f_vec, f_ele, element_end, particle, direction, E_photon, t_offset, &
      f_shift_vec6_ptr, f_spin, s_pos, f_random_on_ptr)

end subroutine
subroutine fortran_init_coord2 (orb_out, orb_in, ele, element_end, particle, direction, &
    E_photon, t_offset, shift_vec6, spin, s_pos, random_on) bind(c)

  use bmad_struct, only: coord_struct, ele_struct
  type(c_ptr), value :: orb_out  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orb_out
  type(c_ptr), value :: orb_in  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orb_in
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  integer(c_int), optional :: element_end  ! 0D_NOT_integer
  integer(c_int), optional :: particle  ! 0D_NOT_integer
  integer(c_int), optional :: direction  ! 0D_NOT_integer
  real(c_double), optional :: E_photon  ! 0D_NOT_real
  real(c_double), optional :: t_offset  ! 0D_NOT_real
  logical(c_bool), optional :: shift_vec6  ! 0D_NOT_logical
  logical, target :: f_shift_vec6
  logical, pointer :: f_shift_vec6_ptr
  type(array_descriptor_t), intent(in) :: spin
  real(rp) :: f_spin(3)
  real(c_double), pointer :: f_spin_ptr(:)
  real(c_double), optional :: s_pos  ! 0D_NOT_real
  logical(c_bool), optional :: random_on  ! 0D_NOT_logical
  logical, target :: f_random_on
  logical, pointer :: f_random_on_ptr
  call c_f_pointer(orb_out, f_orb_out)
  call c_f_pointer(orb_in, f_orb_in)
  nullify(f_ele)
  if (c_associated(ele))   call c_f_pointer(ele, f_ele)
  call opt_logical_in(shift_vec6, f_shift_vec6, f_shift_vec6_ptr)
  !! general array (1D_NOT_real) in
  if (c_associated(spin%data_ptr)) then
    call c_f_pointer(spin%data_ptr, f_spin_ptr, [spin%dims(1)])
    f_spin = f_spin_ptr(:)
  else
    f_spin_ptr => null()
  endif
  call opt_logical_in(random_on, f_random_on, f_random_on_ptr)
  call init_coord(f_orb_out, f_orb_in, f_ele, element_end, particle, direction, E_photon, &
      t_offset, f_shift_vec6_ptr, f_spin, s_pos, f_random_on_ptr)

end subroutine
subroutine fortran_init_coord3 (orb, ele, element_end, particle, direction, E_photon, t_offset, &
    shift_vec6, spin) bind(c)

  use bmad_struct, only: coord_struct, ele_struct
  type(c_ptr), value :: orb  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orb
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  integer(c_int), optional :: element_end  ! 0D_NOT_integer
  integer(c_int), optional :: particle  ! 0D_NOT_integer
  integer(c_int), optional :: direction  ! 0D_NOT_integer
  real(c_double), optional :: E_photon  ! 0D_NOT_real
  real(c_double), optional :: t_offset  ! 0D_NOT_real
  logical(c_bool), optional :: shift_vec6  ! 0D_NOT_logical
  logical, target :: f_shift_vec6
  logical, pointer :: f_shift_vec6_ptr
  type(array_descriptor_t), intent(in) :: spin
  real(rp) :: f_spin(3)
  real(c_double), pointer :: f_spin_ptr(:)
  call c_f_pointer(orb, f_orb)
  nullify(f_ele)
  if (c_associated(ele))   call c_f_pointer(ele, f_ele)
  call opt_logical_in(shift_vec6, f_shift_vec6, f_shift_vec6_ptr)
  !! general array (1D_NOT_real) in
  if (c_associated(spin%data_ptr)) then
    call c_f_pointer(spin%data_ptr, f_spin_ptr, [spin%dims(1)])
    f_spin = f_spin_ptr(:)
  else
    f_spin_ptr => null()
  endif
  call init_coord(f_orb, f_ele, element_end, particle, direction, E_photon, t_offset, &
      f_shift_vec6_ptr, f_spin)

end subroutine
subroutine fortran_init_custom (lat) bind(c)

  use bmad_struct, only: lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  call c_f_pointer(lat, f_lat)
  call init_custom(f_lat)

end subroutine
subroutine fortran_init_ele (ele, key, sub_key, ix_ele, branch) bind(c)

  use bmad_struct, only: branch_struct, ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  integer(c_int), optional :: key  ! 0D_NOT_integer
  integer(c_int), optional :: sub_key  ! 0D_NOT_integer
  integer(c_int), optional :: ix_ele  ! 0D_NOT_integer
  type(c_ptr), value :: branch  ! 0D_NOT_type
  type(branch_struct), pointer :: f_branch
  call c_f_pointer(ele, f_ele)
  nullify(f_branch)
  if (c_associated(branch))   call c_f_pointer(branch, f_branch)
  call init_ele(f_ele, key, sub_key, ix_ele, f_branch)

end subroutine
subroutine fortran_init_fringe_info (fringe_info, ele, orbit, leng_sign) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, fringe_field_info_struct
  type(c_ptr), value :: fringe_info  ! 0D_NOT_type
  type(fringe_field_info_struct), pointer :: f_fringe_info
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  integer(c_int), optional :: leng_sign  ! 0D_NOT_integer
  call c_f_pointer(fringe_info, f_fringe_info)
  call c_f_pointer(ele, f_ele)
  nullify(f_orbit)
  if (c_associated(orbit))   call c_f_pointer(orbit, f_orbit)
  call init_fringe_info(f_fringe_info, f_ele, f_orbit, leng_sign)

end subroutine
subroutine fortran_init_gg_taylor_series (gg_taylor, n_term, save_old) bind(c)

  use bmad_struct, only: gg_taylor_struct
  type(c_ptr), value :: gg_taylor  ! 0D_NOT_type
  type(gg_taylor_struct), pointer :: f_gg_taylor
  integer(c_int) :: n_term  ! 0D_NOT_integer
  logical(c_bool), optional :: save_old  ! 0D_NOT_logical
  logical, target :: f_save_old
  logical, pointer :: f_save_old_ptr
  call c_f_pointer(gg_taylor, f_gg_taylor)
  call opt_logical_in(save_old, f_save_old, f_save_old_ptr)
  call init_gg_taylor_series(f_gg_taylor, n_term, f_save_old_ptr)

end subroutine
subroutine fortran_init_lat (lat, n, init_beginning_ele) bind(c)

  use bmad_struct, only: lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  integer(c_int), optional :: n  ! 0D_NOT_integer
  logical(c_bool), optional :: init_beginning_ele  ! 0D_NOT_logical
  logical, target :: f_init_beginning_ele
  logical, pointer :: f_init_beginning_ele_ptr
  call c_f_pointer(lat, f_lat)
  call opt_logical_in(init_beginning_ele, f_init_beginning_ele, f_init_beginning_ele_ptr)
  call init_lat(f_lat, n, f_init_beginning_ele_ptr)

end subroutine
subroutine fortran_init_multipole_cache (ele) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  call c_f_pointer(ele, f_ele)
  call init_multipole_cache(f_ele)

end subroutine
subroutine fortran_init_photon_from_a_photon_init_ele (ele, param, orbit, random_on) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  logical(c_bool), optional :: random_on  ! 0D_NOT_logical
  logical, target :: f_random_on
  logical, pointer :: f_random_on_ptr
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  call c_f_pointer(orbit, f_orbit)
  call opt_logical_in(random_on, f_random_on, f_random_on_ptr)
  call init_photon_from_a_photon_init_ele(f_ele, f_param, f_orbit, f_random_on_ptr)

end subroutine
subroutine fortran_init_photon_integ_prob (gamma, g, E_min, E_max, vert_angle_min, &
    vert_angle_max, vert_angle_symmetric, energy_integ_prob, E_photon, integ_prob) bind(c)

  real(c_double) :: gamma  ! 0D_NOT_real
  real(c_double) :: g  ! 0D_NOT_real
  real(c_double) :: E_min  ! 0D_NOT_real
  real(c_double) :: E_max  ! 0D_NOT_real
  real(c_double), optional :: vert_angle_min  ! 0D_NOT_real
  real(c_double), optional :: vert_angle_max  ! 0D_NOT_real
  logical(c_bool), optional :: vert_angle_symmetric  ! 0D_NOT_logical
  logical, target :: f_vert_angle_symmetric
  logical, pointer :: f_vert_angle_symmetric_ptr
  real(c_double), optional :: energy_integ_prob  ! 0D_NOT_real
  real(c_double) :: E_photon  ! 0D_NOT_real
  real(c_double) :: integ_prob  ! 0D_NOT_real
  call opt_logical_in(vert_angle_symmetric, f_vert_angle_symmetric, f_vert_angle_symmetric_ptr)
  integ_prob = init_photon_integ_prob(gamma, g, E_min, E_max, vert_angle_min, vert_angle_max, &
      f_vert_angle_symmetric_ptr, energy_integ_prob, E_photon)

end subroutine
subroutine fortran_init_spin_distribution (beam_init, bunch, ele) bind(c)

  use bmad_struct, only: beam_init_struct, bunch_struct, ele_struct
  type(c_ptr), value :: beam_init  ! 0D_NOT_type
  type(beam_init_struct), pointer :: f_beam_init
  type(c_ptr), value :: bunch  ! 0D_NOT_type
  type(bunch_struct), pointer :: f_bunch
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  call c_f_pointer(beam_init, f_beam_init)
  call c_f_pointer(bunch, f_bunch)
  call c_f_pointer(ele, f_ele)
  call init_spin_distribution(f_beam_init, f_bunch, f_ele)

end subroutine
subroutine fortran_init_surface_segment (phot, ix_pt, iy_pt) bind(c)

  use bmad_struct, only: photon_element_struct
  type(c_ptr), value :: phot  ! 0D_NOT_type
  type(photon_element_struct), pointer :: f_phot
  integer(c_int) :: ix_pt  ! 0D_NOT_integer
  integer(c_int) :: iy_pt  ! 0D_NOT_integer
  call c_f_pointer(phot, f_phot)
  call init_surface_segment(f_phot, ix_pt, iy_pt)

end subroutine
subroutine fortran_init_taylor_series (bmad_taylor, n_term, save_old) bind(c)

  use bmad_struct, only: taylor_struct
  type(c_ptr), value :: bmad_taylor  ! 0D_NOT_type
  type(taylor_struct), pointer :: f_bmad_taylor
  integer(c_int) :: n_term  ! 0D_NOT_integer
  logical(c_bool), optional :: save_old  ! 0D_NOT_logical
  logical, target :: f_save_old
  logical, pointer :: f_save_old_ptr
  call c_f_pointer(bmad_taylor, f_bmad_taylor)
  call opt_logical_in(save_old, f_save_old, f_save_old_ptr)
  call init_taylor_series(f_bmad_taylor, n_term, f_save_old_ptr)

end subroutine
subroutine fortran_init_wake (wake, n_sr_long, n_sr_trans, n_sr_z, n_lr_mode, always_allocate) &
    bind(c)

  use bmad_struct, only: wake_struct
  type(c_ptr) :: wake  ! 0D_PTR_type
  type(wake_struct), pointer :: f_wake
  integer(c_int) :: n_sr_long  ! 0D_NOT_integer
  integer(c_int) :: n_sr_trans  ! 0D_NOT_integer
  integer(c_int) :: n_sr_z  ! 0D_NOT_integer
  integer(c_int) :: n_lr_mode  ! 0D_NOT_integer
  logical(c_bool), optional :: always_allocate  ! 0D_NOT_logical
  logical, target :: f_always_allocate
  logical, pointer :: f_always_allocate_ptr
  nullify(f_wake)
  if (c_associated(wake))   call c_f_pointer(wake, f_wake)
  call opt_logical_in(always_allocate, f_always_allocate, f_always_allocate_ptr)
  call init_wake(f_wake, n_sr_long, n_sr_trans, n_sr_z, n_lr_mode, f_always_allocate_ptr)

  ! out: f_wake 0D_PTR_type
  wake = c_loc(f_wake)
end subroutine
subroutine fortran_insert_element (lat, insert_ele, ix_ele, ix_branch, orbit) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  type(c_ptr), value :: insert_ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_insert_ele
  integer(c_int) :: ix_ele  ! 0D_NOT_integer
  integer(c_int), optional :: ix_branch  ! 0D_NOT_integer
  type(c_ptr), intent(in), value :: orbit
  type(coord_struct_container_alloc), pointer :: f_orbit
  call c_f_pointer(lat, f_lat)
  call c_f_pointer(insert_ele, f_insert_ele)
  nullify(f_orbit)
  if (c_associated(orbit))   call c_f_pointer(orbit, f_orbit)
  call insert_element(f_lat, f_insert_ele, ix_ele, ix_branch, f_orbit%data)

end subroutine
subroutine fortran_integrand_base (t, args, func_retval__) bind(c)

  real(c_double) :: t  ! 0D_NOT_real
  type(array_descriptor_t), intent(in) :: args
  REAL(rp), pointer :: f_args(:)
  real(c_double), pointer :: f_args_ptr(:)
  real(c_double) :: func_retval__  ! 0D_NOT_real
  !! general array (1D_NOT_real) inout
  if (c_associated(args%data_ptr)) then
    call c_f_pointer(args%data_ptr, f_args_ptr, [args%dims(1)])
    f_args => f_args_ptr
  else
    f_args => null()
  endif
  func_retval__ = integrand_base(t, f_args)

end subroutine
subroutine fortran_integrate_psi (bound, p0, args, result) bind(c)

  real(c_double) :: bound  ! 0D_NOT_real
  real(c_double) :: p0  ! 0D_NOT_real
  type(array_descriptor_t), intent(in) :: args
  REAL(rp) :: f_args(1:8)
  real(c_double), pointer :: f_args_ptr(:)
  real(c_double) :: result  ! 0D_NOT_real
  !! general array (1D_NOT_real) in
  if (c_associated(args%data_ptr)) then
    call c_f_pointer(args%data_ptr, f_args_ptr, [args%dims(1)])
    f_args = f_args_ptr(:)
  else
    f_args_ptr => null()
  endif
  call integrate_psi(bound, p0, f_args, result)

end subroutine
subroutine fortran_integrated_mats (eles, coos, Lambda, Theta, Iota, mode) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, normal_modes_struct
  type(array_descriptor_t), intent(in) :: eles
  type(ele_struct), pointer :: f_eles(:)
  type(ele_struct), pointer :: f_eles_ptr(:)
  type(array_descriptor_t), intent(in) :: coos
  type(coord_struct), pointer :: f_coos(:)
  type(coord_struct), pointer :: f_coos_ptr(:)
  type(array_descriptor_t), intent(in) :: Lambda
  complex(rp) :: f_Lambda(6,6)
  complex(c_double_complex), pointer :: f_Lambda_ptr(:)
  type(array_descriptor_t), intent(in) :: Theta
  complex(rp) :: f_Theta(6,6)
  complex(c_double_complex), pointer :: f_Theta_ptr(:)
  type(array_descriptor_t), intent(in) :: Iota
  complex(rp) :: f_Iota(6,6)
  complex(c_double_complex), pointer :: f_Iota_ptr(:)
  type(c_ptr), value :: mode  ! 0D_NOT_type
  type(normal_modes_struct), pointer :: f_mode
  !! type array (1D_NOT_type)
  if (c_associated(eles%data_ptr)) then
    call c_f_pointer(eles%data_ptr, f_eles_ptr, [eles%dims(1)])
    f_eles => f_eles_ptr
  else
    f_eles => null()
  endif
  !! type array (1D_NOT_type)
  if (c_associated(coos%data_ptr)) then
    call c_f_pointer(coos%data_ptr, f_coos_ptr, [coos%dims(1)])
    f_coos => f_coos_ptr
  else
    f_coos => null()
  endif
  !! general array (2D_NOT_complex) inout
  if (c_associated(Lambda%data_ptr)) then
    call c_f_pointer(Lambda%data_ptr, f_Lambda_ptr, [product(Lambda%dims(1:Lambda%rank))])
    call vec2mat(f_Lambda_ptr, f_Lambda)
  else
    f_Lambda_ptr => null()
  endif
  !! general array (2D_NOT_complex) inout
  if (c_associated(Theta%data_ptr)) then
    call c_f_pointer(Theta%data_ptr, f_Theta_ptr, [product(Theta%dims(1:Theta%rank))])
    call vec2mat(f_Theta_ptr, f_Theta)
  else
    f_Theta_ptr => null()
  endif
  !! general array (2D_NOT_complex) inout
  if (c_associated(Iota%data_ptr)) then
    call c_f_pointer(Iota%data_ptr, f_Iota_ptr, [product(Iota%dims(1:Iota%rank))])
    call vec2mat(f_Iota_ptr, f_Iota)
  else
    f_Iota_ptr => null()
  endif
  call c_f_pointer(mode, f_mode)
  call integrated_mats(f_eles, f_coos, f_Lambda, f_Theta, f_Iota, f_mode)

end subroutine
subroutine fortran_integration_timer_ele (ele, param, start, orb_max, tol) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  type(c_ptr), value :: start  ! 0D_NOT_type
  type(coord_struct), pointer :: f_start
  type(c_ptr), value :: orb_max  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orb_max
  real(c_double) :: tol  ! 0D_NOT_real
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  call c_f_pointer(start, f_start)
  call c_f_pointer(orb_max, f_orb_max)
  call integration_timer(f_ele, f_param, f_start, f_orb_max, tol)

end subroutine
subroutine fortran_integration_timer_fibre (a_fibre, orbit, orbit_max, tol_dp) bind(c)

  use definition, only: fibre
  type(c_ptr), value :: a_fibre  ! 0D_NOT_type
  type(fibre), pointer :: f_a_fibre
  type(array_descriptor_t), intent(in) :: orbit
  real(dp) :: f_orbit(6)
  real(c_double), pointer :: f_orbit_ptr(:)
  type(array_descriptor_t), intent(in) :: orbit_max
  real(dp) :: f_orbit_max(6)
  real(c_double), pointer :: f_orbit_max_ptr(:)
  real(c_double) :: tol_dp  ! 0D_NOT_real
  call c_f_pointer(a_fibre, f_a_fibre)
  !! general array (1D_NOT_real) in
  if (c_associated(orbit%data_ptr)) then
    call c_f_pointer(orbit%data_ptr, f_orbit_ptr, [orbit%dims(1)])
    f_orbit = f_orbit_ptr(:)
  else
    f_orbit_ptr => null()
  endif
  !! general array (1D_NOT_real) in
  if (c_associated(orbit_max%data_ptr)) then
    call c_f_pointer(orbit_max%data_ptr, f_orbit_max_ptr, [orbit_max%dims(1)])
    f_orbit_max = f_orbit_max_ptr(:)
  else
    f_orbit_max_ptr => null()
  endif
  call integration_timer(f_a_fibre, f_orbit, f_orbit_max, tol_dp)

end subroutine
subroutine fortran_interpolate_field (x, y, z, mesh3d, E, B) bind(c)

  use open_spacecharge_mod, only: mesh3d_struct
  real(c_double) :: x  ! 0D_NOT_real
  real(c_double) :: y  ! 0D_NOT_real
  real(c_double) :: z  ! 0D_NOT_real
  type(c_ptr), value :: mesh3d  ! 0D_NOT_type
  type(mesh3d_struct), pointer :: f_mesh3d
  type(array_descriptor_t), intent(in) :: E
  real(dp) :: f_E(3)
  real(c_double), pointer :: f_E_ptr(:)
  type(array_descriptor_t), intent(in) :: B
  real(dp) :: f_B(3)
  real(c_double), pointer :: f_B_ptr(:)
  call c_f_pointer(mesh3d, f_mesh3d)
  !! general array (1D_NOT_real) out
  if (c_associated(E%data_ptr)) then
    call c_f_pointer(E%data_ptr, f_E_ptr, [E%dims(1)])
    ! output-only
  else
    f_E_ptr => null()
  endif
  !! general array (1D_NOT_real) out
  if (c_associated(B%data_ptr)) then
    call c_f_pointer(B%data_ptr, f_B_ptr, [B%dims(1)])
    ! output-only
  else
    f_B_ptr => null()
  endif
  call interpolate_field(x, y, z, f_mesh3d, f_E, f_B)

  ! out: f_E 1D_NOT_real
  if (c_associated(E%data_ptr)) then
    call c_f_pointer(E%data_ptr, f_E_ptr, [E%dims(1)])
    f_E_ptr = f_E(:)
  endif
  ! out: f_B 1D_NOT_real
  if (c_associated(B%data_ptr)) then
    call c_f_pointer(B%data_ptr, f_B_ptr, [B%dims(1)])
    f_B_ptr = f_B(:)
  endif
end subroutine
subroutine fortran_ion_kick (orbit, r_beam, n_beam_part, a_twiss, b_twiss, sig_ee, kick) &
    bind(c)

  use bmad_struct, only: coord_struct, twiss_struct
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  type(array_descriptor_t), intent(in) :: r_beam
  real(rp) :: f_r_beam(2)
  real(c_double), pointer :: f_r_beam_ptr(:)
  real(c_double) :: n_beam_part  ! 0D_NOT_real
  type(c_ptr), value :: a_twiss  ! 0D_NOT_type
  type(twiss_struct), pointer :: f_a_twiss
  type(c_ptr), value :: b_twiss  ! 0D_NOT_type
  type(twiss_struct), pointer :: f_b_twiss
  real(c_double) :: sig_ee  ! 0D_NOT_real
  type(array_descriptor_t), intent(in) :: kick
  real(rp) :: f_kick(3)
  real(c_double), pointer :: f_kick_ptr(:)
  call c_f_pointer(orbit, f_orbit)
  !! general array (1D_NOT_real) in
  if (c_associated(r_beam%data_ptr)) then
    call c_f_pointer(r_beam%data_ptr, f_r_beam_ptr, [r_beam%dims(1)])
    f_r_beam = f_r_beam_ptr(:)
  else
    f_r_beam_ptr => null()
  endif
  call c_f_pointer(a_twiss, f_a_twiss)
  call c_f_pointer(b_twiss, f_b_twiss)
  !! general array (1D_NOT_real) out
  if (c_associated(kick%data_ptr)) then
    call c_f_pointer(kick%data_ptr, f_kick_ptr, [kick%dims(1)])
    ! output-only
  else
    f_kick_ptr => null()
  endif
  call ion_kick(f_orbit, f_r_beam, n_beam_part, f_a_twiss, f_b_twiss, sig_ee, f_kick)

  ! out: f_kick 1D_NOT_real
  if (c_associated(kick%data_ptr)) then
    call c_f_pointer(kick%data_ptr, f_kick_ptr, [kick%dims(1)])
    f_kick_ptr = f_kick(:)
  endif
end subroutine
subroutine fortran_is_attribute (ix_attrib, which, is_attrib) bind(c)

  integer(c_int) :: ix_attrib  ! 0D_NOT_integer
  integer(c_int) :: which  ! 0D_NOT_integer
  logical(c_bool) :: is_attrib  ! 0D_NOT_logical
  is_attrib = is_attribute(ix_attrib, which)

end subroutine
subroutine fortran_key_name_to_key_index (key_str, abbrev_allowed, key_index) bind(c)

  character(kind=c_char) :: key_str(*)
  character(len=4096), target :: f_key_str
  logical(c_bool), optional :: abbrev_allowed  ! 0D_NOT_logical
  logical, target :: f_abbrev_allowed
  logical, pointer :: f_abbrev_allowed_ptr
  integer(c_int) :: key_index  ! 0D_NOT_integer
  call to_f_str(key_str, f_key_str)
  call opt_logical_in(abbrev_allowed, f_abbrev_allowed, f_abbrev_allowed_ptr)
  key_index = key_name_to_key_index(f_key_str, f_abbrev_allowed_ptr)

end subroutine
subroutine fortran_kick_vector_calc (ele, param, s_body, orbit, dr_ds, err, print_err) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  real(c_double) :: s_body  ! 0D_NOT_real
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  type(array_descriptor_t), intent(in) :: dr_ds
  real(rp) :: f_dr_ds(11)
  real(c_double), pointer :: f_dr_ds_ptr(:)
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  logical(c_bool), optional :: print_err  ! 0D_NOT_logical
  logical, target :: f_print_err
  logical, pointer :: f_print_err_ptr
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  call c_f_pointer(orbit, f_orbit)
  !! general array (1D_NOT_real) out
  if (c_associated(dr_ds%data_ptr)) then
    call c_f_pointer(dr_ds%data_ptr, f_dr_ds_ptr, [dr_ds%dims(1)])
    ! output-only
  else
    f_dr_ds_ptr => null()
  endif
  call opt_logical_in(print_err, f_print_err, f_print_err_ptr)
  call kick_vector_calc(f_ele, f_param, s_body, f_orbit, f_dr_ds, f_err, f_print_err_ptr)

  ! out: f_dr_ds 1D_NOT_real
  if (c_associated(dr_ds%data_ptr)) then
    call c_f_pointer(dr_ds%data_ptr, f_dr_ds_ptr, [dr_ds%dims(1)])
    f_dr_ds_ptr = f_dr_ds(:)
  endif
  err = f_err
end subroutine
subroutine fortran_kill_complex_taylor (complex_taylor) bind(c)

  use bmad_struct, only: complex_taylor_struct
  type(array_descriptor_t), intent(in) :: complex_taylor
  type(complex_taylor_struct), pointer :: f_complex_taylor(:)
  type(complex_taylor_struct), pointer :: f_complex_taylor_ptr(:)
  !! type array (1D_NOT_type)
  if (c_associated(complex_taylor%data_ptr)) then
    call c_f_pointer(complex_taylor%data_ptr, f_complex_taylor_ptr, [complex_taylor%dims(1)])
    f_complex_taylor => f_complex_taylor_ptr
  else
    f_complex_taylor => null()
  endif
  call kill_complex_taylor(f_complex_taylor)

end subroutine
subroutine fortran_kill_ptc_layouts (lat) bind(c)

  use bmad_struct, only: lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  call c_f_pointer(lat, f_lat)
  call kill_ptc_layouts(f_lat)

end subroutine
subroutine fortran_kill_taylor (bmad_taylor) bind(c)

  use bmad_struct, only: taylor_struct
  type(array_descriptor_t), intent(in) :: bmad_taylor
  type(taylor_struct), pointer :: f_bmad_taylor(:)
  type(taylor_struct), pointer :: f_bmad_taylor_ptr(:)
  !! type array (1D_NOT_type)
  if (c_associated(bmad_taylor%data_ptr)) then
    call c_f_pointer(bmad_taylor%data_ptr, f_bmad_taylor_ptr, [bmad_taylor%dims(1)])
    f_bmad_taylor => f_bmad_taylor_ptr
  else
    f_bmad_taylor => null()
  endif
  call kill_taylor(f_bmad_taylor)

end subroutine
subroutine fortran_kind_name (this_kind, kind_str) bind(c)

  type(c_ptr), intent(in), value :: this_kind  ! 0D_PTR_integer
  integer, pointer :: f_this_kind
  character(kind=c_char) :: kind_str(*)
  character(len=4096), target :: f_kind_str
  if (c_associated(this_kind)) then
    call c_f_pointer(this_kind, f_this_kind)
  else
    f_this_kind => null()
  endif
  f_kind_str = kind_name(f_this_kind)

  call to_c_str(f_kind_str, kind_str)
end subroutine
subroutine fortran_knot_interpolate (x_knot, y_knot, x_pt, interpolation, err_flag, y_pt) &
    bind(c)

  type(array_descriptor_t), intent(in) :: x_knot
  real(rp), pointer :: f_x_knot(:)
  real(c_double), pointer :: f_x_knot_ptr(:)
  type(array_descriptor_t), intent(in) :: y_knot
  real(rp), pointer :: f_y_knot(:)
  real(c_double), pointer :: f_y_knot_ptr(:)
  real(c_double) :: x_pt  ! 0D_NOT_real
  integer(c_int) :: interpolation  ! 0D_NOT_integer
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  real(c_double) :: y_pt  ! 0D_NOT_real
  !! general array (1D_NOT_real) in
  if (c_associated(x_knot%data_ptr)) then
    call c_f_pointer(x_knot%data_ptr, f_x_knot_ptr, [x_knot%dims(1)])
    f_x_knot => f_x_knot_ptr
  else
    f_x_knot => null()
  endif
  !! general array (1D_NOT_real) in
  if (c_associated(y_knot%data_ptr)) then
    call c_f_pointer(y_knot%data_ptr, f_y_knot_ptr, [y_knot%dims(1)])
    f_y_knot => f_y_knot_ptr
  else
    f_y_knot => null()
  endif
  y_pt = knot_interpolate(f_x_knot, f_y_knot, x_pt, interpolation, f_err_flag)

  err_flag = f_err_flag
end subroutine
subroutine fortran_knots_to_string (x_knot, y_knot, str) bind(c)

  type(array_descriptor_t), intent(in) :: x_knot
  real(rp), pointer :: f_x_knot(:)
  real(c_double), pointer :: f_x_knot_ptr(:)
  type(array_descriptor_t), intent(in) :: y_knot
  real(rp), pointer :: f_y_knot(:)
  real(c_double), pointer :: f_y_knot_ptr(:)
  character(kind=c_char) :: str(*)
  character(len=4096), target :: f_str
  !! general array (1D_NOT_real) inout
  if (c_associated(x_knot%data_ptr)) then
    call c_f_pointer(x_knot%data_ptr, f_x_knot_ptr, [x_knot%dims(1)])
    f_x_knot => f_x_knot_ptr
  else
    f_x_knot => null()
  endif
  !! general array (1D_NOT_real) inout
  if (c_associated(y_knot%data_ptr)) then
    call c_f_pointer(y_knot%data_ptr, f_y_knot_ptr, [y_knot%dims(1)])
    f_y_knot => f_y_knot_ptr
  else
    f_y_knot => null()
  endif
  f_str = knots_to_string(f_x_knot, f_y_knot)

  call to_c_str(f_str, str)
end subroutine
subroutine fortran_lafun (x, y, z, res) bind(c)

  real(c_double) :: x  ! 0D_NOT_real
  real(c_double) :: y  ! 0D_NOT_real
  real(c_double) :: z  ! 0D_NOT_real
  real(c_double) :: res  ! 0D_NOT_real
  res = lafun(x, y, z)

end subroutine
subroutine fortran_lat_compute_ref_energy_and_time (lat, err_flag) bind(c)

  use bmad_struct, only: lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call c_f_pointer(lat, f_lat)
  call lat_compute_ref_energy_and_time(f_lat, f_err_flag)

  err_flag = f_err_flag
end subroutine
subroutine fortran_lat_ele_locator (loc_str, lat, eles, n_loc, err, above_ubound_is_err, &
    ix_dflt_branch, order_by_index, append_eles) bind(c)

  use bmad_struct, only: ele_pointer_struct, lat_struct
  character(kind=c_char) :: loc_str(*)
  character(len=4096), target :: f_loc_str
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  type(c_ptr), intent(in), value :: eles
  type(ele_pointer_struct_container_alloc), pointer :: f_eles
  integer(c_int) :: n_loc  ! 0D_NOT_integer
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  logical(c_bool), optional :: above_ubound_is_err  ! 0D_NOT_logical
  logical, target :: f_above_ubound_is_err
  logical, pointer :: f_above_ubound_is_err_ptr
  integer(c_int), optional :: ix_dflt_branch  ! 0D_NOT_integer
  logical(c_bool), optional :: order_by_index  ! 0D_NOT_logical
  logical, target :: f_order_by_index
  logical, pointer :: f_order_by_index_ptr
  logical(c_bool), optional :: append_eles  ! 0D_NOT_logical
  logical, target :: f_append_eles
  logical, pointer :: f_append_eles_ptr
  call to_f_str(loc_str, f_loc_str)
  call c_f_pointer(lat, f_lat)
  nullify(f_eles)
  if (c_associated(eles))   call c_f_pointer(eles, f_eles)
  call opt_logical_in(above_ubound_is_err, f_above_ubound_is_err, f_above_ubound_is_err_ptr)
  call opt_logical_in(order_by_index, f_order_by_index, f_order_by_index_ptr)
  call opt_logical_in(append_eles, f_append_eles, f_append_eles_ptr)
  call lat_ele_locator(f_loc_str, f_lat, f_eles%data, n_loc, f_err, f_above_ubound_is_err_ptr, &
      ix_dflt_branch, f_order_by_index_ptr, f_append_eles_ptr)

  err = f_err
end subroutine
subroutine fortran_lat_equal_lat (lat_out, lat_in) bind(c)

  use bmad_struct, only: lat_struct
  type(c_ptr), value :: lat_out  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat_out
  type(c_ptr), value :: lat_in  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat_in
  call c_f_pointer(lat_out, f_lat_out)
  call c_f_pointer(lat_in, f_lat_in)
  call lat_equal_lat(f_lat_out, f_lat_in)

end subroutine
subroutine fortran_lat_geometry (lat) bind(c)

  use bmad_struct, only: lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  call c_f_pointer(lat, f_lat)
  call lat_geometry(f_lat)

end subroutine
subroutine fortran_lat_make_mat6 (lat, ix_ele, ref_orb, ix_branch, err_flag) bind(c)

  use bmad_struct, only: coord_struct, lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  integer(c_int), optional :: ix_ele  ! 0D_NOT_integer
  type(array_descriptor_t), intent(in) :: ref_orb
  type(coord_struct), pointer :: f_ref_orb(:)
  type(coord_struct), pointer :: f_ref_orb_ptr(:)
  integer(c_int), optional :: ix_branch  ! 0D_NOT_integer
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call c_f_pointer(lat, f_lat)
  !! type array (1D_NOT_type)
  if (c_associated(ref_orb%data_ptr)) then
    call c_f_pointer(ref_orb%data_ptr, f_ref_orb_ptr, [ref_orb%dims(1)])
    f_ref_orb(0:) => f_ref_orb_ptr
  else
    f_ref_orb => null()
  endif
  call lat_make_mat6(f_lat, ix_ele, f_ref_orb, ix_branch, f_err_flag)

  err_flag = f_err_flag
end subroutine
subroutine fortran_lat_sanity_check (lat, err_flag) bind(c)

  use bmad_struct, only: lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call c_f_pointer(lat, f_lat)
  call lat_sanity_check(f_lat, f_err_flag)

  err_flag = f_err_flag
end subroutine
subroutine fortran_lat_to_ptc_layout (lat) bind(c)

  use bmad_struct, only: lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  call c_f_pointer(lat, f_lat)
  call lat_to_ptc_layout(f_lat)

end subroutine
subroutine fortran_lat_vec_equal_lat_vec (lat1, lat2) bind(c)

  use bmad_struct, only: lat_struct
  type(array_descriptor_t), intent(in) :: lat1
  type(lat_struct), pointer :: f_lat1(:)
  type(lat_struct), pointer :: f_lat1_ptr(:)
  type(array_descriptor_t), intent(in) :: lat2
  type(lat_struct), pointer :: f_lat2(:)
  type(lat_struct), pointer :: f_lat2_ptr(:)
  !! type array (1D_NOT_type)
  if (c_associated(lat1%data_ptr)) then
    call c_f_pointer(lat1%data_ptr, f_lat1_ptr, [lat1%dims(1)])
    f_lat1 => f_lat1_ptr
  else
    f_lat1 => null()
  endif
  !! type array (1D_NOT_type)
  if (c_associated(lat2%data_ptr)) then
    call c_f_pointer(lat2%data_ptr, f_lat2_ptr, [lat2%dims(1)])
    f_lat2 => f_lat2_ptr
  else
    f_lat2 => null()
  endif
  call lat_vec_equal_lat_vec(f_lat1, f_lat2)

end subroutine
subroutine fortran_lattice_bookkeeper (lat, err_flag) bind(c)

  use bmad_struct, only: lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call c_f_pointer(lat, f_lat)
  call lattice_bookkeeper(f_lat, f_err_flag)

  err_flag = f_err_flag
end subroutine
subroutine fortran_lcavity_rf_step_setup (ele) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  call c_f_pointer(ele, f_ele)
  call lcavity_rf_step_setup(f_ele)

end subroutine
subroutine fortran_linear_bend_edge_kick (ele, param, particle_at, orb, mat6, make_matrix) &
    bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  integer(c_int) :: particle_at  ! 0D_NOT_integer
  type(c_ptr), value :: orb  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orb
  type(array_descriptor_t), intent(in) :: mat6
  real(rp) :: f_mat6(6,6)
  real(c_double), pointer :: f_mat6_ptr(:)
  logical(c_bool), optional :: make_matrix  ! 0D_NOT_logical
  logical, target :: f_make_matrix
  logical, pointer :: f_make_matrix_ptr
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  call c_f_pointer(orb, f_orb)
  !! general array (2D_NOT_real) inout
  if (c_associated(mat6%data_ptr)) then
    call c_f_pointer(mat6%data_ptr, f_mat6_ptr, [product(mat6%dims(1:mat6%rank))])
    call vec2mat(f_mat6_ptr, f_mat6)
  else
    f_mat6_ptr => null()
  endif
  call opt_logical_in(make_matrix, f_make_matrix, f_make_matrix_ptr)
  call linear_bend_edge_kick(f_ele, f_param, particle_at, f_orb, f_mat6, f_make_matrix_ptr)

end subroutine
subroutine fortran_linear_coef (stack, err_flag, coef) bind(c)

  use bmad_struct, only: expression_atom_struct
  type(array_descriptor_t), intent(in) :: stack
  type(expression_atom_struct), pointer :: f_stack(:)
  type(expression_atom_struct), pointer :: f_stack_ptr(:)
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  real(c_double) :: coef  ! 0D_NOT_real
  !! type array (1D_NOT_type)
  if (c_associated(stack%data_ptr)) then
    call c_f_pointer(stack%data_ptr, f_stack_ptr, [stack%dims(1)])
    f_stack => f_stack_ptr
  else
    f_stack => null()
  endif
  coef = linear_coef(f_stack, f_err_flag)

  err_flag = f_err_flag
end subroutine
subroutine fortran_linear_to_spin_taylor (q_map, spin_taylor) bind(c)

  use bmad_struct, only: taylor_struct
  type(array_descriptor_t), intent(in) :: q_map
  real(rp) :: f_q_map(0:3,0:6)
  real(c_double), pointer :: f_q_map_ptr(:)
  type(array_descriptor_t), intent(in) :: spin_taylor
  type(taylor_struct), pointer :: f_spin_taylor(:)
  type(taylor_struct), pointer :: f_spin_taylor_ptr(:)
  !! general array (2D_NOT_real) in
  if (c_associated(q_map%data_ptr)) then
    call c_f_pointer(q_map%data_ptr, f_q_map_ptr, [product(q_map%dims(1:q_map%rank))])
    call vec2mat(f_q_map_ptr, f_q_map)
  else
    f_q_map_ptr => null()
  endif
  !! type array (1D_NOT_type)
  if (c_associated(spin_taylor%data_ptr)) then
    call c_f_pointer(spin_taylor%data_ptr, f_spin_taylor_ptr, [spin_taylor%dims(1)])
    f_spin_taylor(0:) => f_spin_taylor_ptr
  else
    f_spin_taylor => null()
  endif
  call linear_to_spin_taylor(f_q_map, f_spin_taylor)

  ! out: f_spin_taylor 1D_NOT_type
  ! TODO may require output conversion? 1D_NOT_type
end subroutine
subroutine fortran_load_parse_line (action, ix_start, end_of_file, err_flag) bind(c)

  character(kind=c_char) :: action(*)
  character(len=4096), target :: f_action
  integer(c_int) :: ix_start  ! 0D_NOT_integer
  logical(c_bool) :: end_of_file  ! 0D_NOT_logical
  logical :: f_end_of_file
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call to_f_str(action, f_action)
  call load_parse_line(f_action, ix_start, f_end_of_file, f_err_flag)

  end_of_file = f_end_of_file
  err_flag = f_err_flag
end subroutine
subroutine fortran_lord_edge_aligned (slave, slave_edge, lord, is_aligned) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: slave  ! 0D_NOT_type
  type(ele_struct), pointer :: f_slave
  integer(c_int) :: slave_edge  ! 0D_NOT_integer
  type(c_ptr), value :: lord  ! 0D_NOT_type
  type(ele_struct), pointer :: f_lord
  logical(c_bool) :: is_aligned  ! 0D_NOT_logical
  call c_f_pointer(slave, f_slave)
  call c_f_pointer(lord, f_lord)
  is_aligned = lord_edge_aligned(f_slave, slave_edge, f_lord)

end subroutine
subroutine fortran_low_energy_z_correction (orbit, ele, ds, mat6, make_matrix, dz) bind(c)

  use bmad_struct, only: coord_struct, ele_struct
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  real(c_double) :: ds  ! 0D_NOT_real
  type(array_descriptor_t), intent(in) :: mat6
  real(rp) :: f_mat6(6,6)
  real(c_double), pointer :: f_mat6_ptr(:)
  logical(c_bool), optional :: make_matrix  ! 0D_NOT_logical
  logical, target :: f_make_matrix
  logical, pointer :: f_make_matrix_ptr
  real(c_double) :: dz  ! 0D_NOT_real
  call c_f_pointer(orbit, f_orbit)
  call c_f_pointer(ele, f_ele)
  !! general array (2D_NOT_real) inout
  if (c_associated(mat6%data_ptr)) then
    call c_f_pointer(mat6%data_ptr, f_mat6_ptr, [product(mat6%dims(1:mat6%rank))])
    call vec2mat(f_mat6_ptr, f_mat6)
  else
    f_mat6_ptr => null()
  endif
  call opt_logical_in(make_matrix, f_make_matrix, f_make_matrix_ptr)
  dz = low_energy_z_correction(f_orbit, f_ele, ds, f_mat6, f_make_matrix_ptr)

end subroutine
subroutine fortran_lsc_kick_params_calc (ele, csr) bind(c)

  use bmad_struct, only: ele_struct
  use csr_and_space_charge_mod, only: csr_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: csr  ! 0D_NOT_type
  type(csr_struct), pointer :: f_csr
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(csr, f_csr)
  call lsc_kick_params_calc(f_ele, f_csr)

end subroutine
subroutine fortran_mad_add_offsets_and_multipoles (ele, map) bind(c)

  use bmad_struct, only: ele_struct
  use mad_mod, only: mad_map_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: map  ! 0D_NOT_type
  type(mad_map_struct), pointer :: f_map
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(map, f_map)
  call mad_add_offsets_and_multipoles(f_ele, f_map)

end subroutine
subroutine fortran_mad_concat_map2 (map1, map2, map3) bind(c)

  use mad_mod, only: mad_map_struct
  type(c_ptr), value :: map1  ! 0D_NOT_type
  type(mad_map_struct), pointer :: f_map1
  type(c_ptr), value :: map2  ! 0D_NOT_type
  type(mad_map_struct), pointer :: f_map2
  type(c_ptr), value :: map3  ! 0D_NOT_type
  type(mad_map_struct), pointer :: f_map3
  call c_f_pointer(map1, f_map1)
  call c_f_pointer(map2, f_map2)
  call c_f_pointer(map3, f_map3)
  call mad_concat_map2(f_map1, f_map2, f_map3)

end subroutine
subroutine fortran_mad_drift (ele, energy, map) bind(c)

  use bmad_struct, only: ele_struct
  use mad_mod, only: mad_energy_struct, mad_map_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: energy  ! 0D_NOT_type
  type(mad_energy_struct), pointer :: f_energy
  type(c_ptr), value :: map  ! 0D_NOT_type
  type(mad_map_struct), pointer :: f_map
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(energy, f_energy)
  call c_f_pointer(map, f_map)
  call mad_drift(f_ele, f_energy, f_map)

end subroutine
subroutine fortran_mad_elsep (ele, energy, map) bind(c)

  use bmad_struct, only: ele_struct
  use mad_mod, only: mad_energy_struct, mad_map_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: energy  ! 0D_NOT_type
  type(mad_energy_struct), pointer :: f_energy
  type(c_ptr), value :: map  ! 0D_NOT_type
  type(mad_map_struct), pointer :: f_map
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(energy, f_energy)
  call c_f_pointer(map, f_map)
  call mad_elsep(f_ele, f_energy, f_map)

end subroutine
subroutine fortran_mad_map_to_taylor (map, energy, taylor) bind(c)

  use mad_mod, only: mad_energy_struct, mad_map_struct
  use bmad_struct, only: taylor_struct
  type(c_ptr), value :: map  ! 0D_NOT_type
  type(mad_map_struct), pointer :: f_map
  type(c_ptr), value :: energy  ! 0D_NOT_type
  type(mad_energy_struct), pointer :: f_energy
  type(array_descriptor_t), intent(in) :: taylor
  type(taylor_struct), pointer :: f_taylor(:)
  type(taylor_struct), pointer :: f_taylor_ptr(:)
  call c_f_pointer(map, f_map)
  call c_f_pointer(energy, f_energy)
  !! type array (1D_NOT_type)
  if (c_associated(taylor%data_ptr)) then
    call c_f_pointer(taylor%data_ptr, f_taylor_ptr, [taylor%dims(1)])
    f_taylor => f_taylor_ptr
  else
    f_taylor => null()
  endif
  call mad_map_to_taylor(f_map, f_energy, f_taylor)

end subroutine
subroutine fortran_mad_quadrupole (ele, energy, map) bind(c)

  use bmad_struct, only: ele_struct
  use mad_mod, only: mad_energy_struct, mad_map_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: energy  ! 0D_NOT_type
  type(mad_energy_struct), pointer :: f_energy
  type(c_ptr), value :: map  ! 0D_NOT_type
  type(mad_map_struct), pointer :: f_map
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(energy, f_energy)
  call c_f_pointer(map, f_map)
  call mad_quadrupole(f_ele, f_energy, f_map)

end subroutine
subroutine fortran_mad_rfcavity (ele, energy, map) bind(c)

  use bmad_struct, only: ele_struct
  use mad_mod, only: mad_energy_struct, mad_map_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: energy  ! 0D_NOT_type
  type(mad_energy_struct), pointer :: f_energy
  type(c_ptr), value :: map  ! 0D_NOT_type
  type(mad_map_struct), pointer :: f_map
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(energy, f_energy)
  call c_f_pointer(map, f_map)
  call mad_rfcavity(f_ele, f_energy, f_map)

end subroutine
subroutine fortran_mad_sbend (ele, energy, map) bind(c)

  use bmad_struct, only: ele_struct
  use mad_mod, only: mad_energy_struct, mad_map_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: energy  ! 0D_NOT_type
  type(mad_energy_struct), pointer :: f_energy
  type(c_ptr), value :: map  ! 0D_NOT_type
  type(mad_map_struct), pointer :: f_map
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(energy, f_energy)
  call c_f_pointer(map, f_map)
  call mad_sbend(f_ele, f_energy, f_map)

end subroutine
subroutine fortran_mad_sbend_body (ele, energy, map) bind(c)

  use bmad_struct, only: ele_struct
  use mad_mod, only: mad_energy_struct, mad_map_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: energy  ! 0D_NOT_type
  type(mad_energy_struct), pointer :: f_energy
  type(c_ptr), value :: map  ! 0D_NOT_type
  type(mad_map_struct), pointer :: f_map
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(energy, f_energy)
  call c_f_pointer(map, f_map)
  call mad_sbend_body(f_ele, f_energy, f_map)

end subroutine
subroutine fortran_mad_sbend_fringe (ele, energy, into, map) bind(c)

  use bmad_struct, only: ele_struct
  use mad_mod, only: mad_energy_struct, mad_map_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: energy  ! 0D_NOT_type
  type(mad_energy_struct), pointer :: f_energy
  logical(c_bool) :: into  ! 0D_NOT_logical
  logical :: f_into
  type(c_ptr), value :: map  ! 0D_NOT_type
  type(mad_map_struct), pointer :: f_map
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(energy, f_energy)
  f_into = into
  call c_f_pointer(map, f_map)
  call mad_sbend_fringe(f_ele, f_energy, f_into, f_map)

end subroutine
subroutine fortran_mad_sextupole (ele, energy, map) bind(c)

  use bmad_struct, only: ele_struct
  use mad_mod, only: mad_energy_struct, mad_map_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: energy  ! 0D_NOT_type
  type(mad_energy_struct), pointer :: f_energy
  type(c_ptr), value :: map  ! 0D_NOT_type
  type(mad_map_struct), pointer :: f_map
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(energy, f_energy)
  call c_f_pointer(map, f_map)
  call mad_sextupole(f_ele, f_energy, f_map)

end subroutine
subroutine fortran_mad_solenoid (ele, energy, map) bind(c)

  use bmad_struct, only: ele_struct
  use mad_mod, only: mad_energy_struct, mad_map_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: energy  ! 0D_NOT_type
  type(mad_energy_struct), pointer :: f_energy
  type(c_ptr), value :: map  ! 0D_NOT_type
  type(mad_map_struct), pointer :: f_map
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(energy, f_energy)
  call c_f_pointer(map, f_map)
  call mad_solenoid(f_ele, f_energy, f_map)

end subroutine
subroutine fortran_mad_tmfoc (el, sk1, c, s, d, f) bind(c)

  real(c_double) :: el  ! 0D_NOT_real
  real(c_double) :: sk1  ! 0D_NOT_real
  real(c_double) :: c  ! 0D_NOT_real
  real(c_double) :: s  ! 0D_NOT_real
  real(c_double) :: d  ! 0D_NOT_real
  real(c_double) :: f  ! 0D_NOT_real
  call mad_tmfoc(el, sk1, c, s, d, f)

end subroutine
subroutine fortran_mad_tmsymm (te) bind(c)

  type(array_descriptor_t), intent(in) :: te
  real(rp) :: f_te(6,6,6)
  real(c_double), pointer :: f_te_ptr(:)
  !! general array (3D_NOT_real) inout
  if (c_associated(te%data_ptr)) then
    call c_f_pointer(te%data_ptr, f_te_ptr, [product(te%dims(1:te%rank))])
    call vec2tensor(f_te_ptr, f_te)
  else
    f_te_ptr => null()
  endif
  call mad_tmsymm(f_te)

end subroutine
subroutine fortran_mad_tmtilt (map, tilt) bind(c)

  use mad_mod, only: mad_map_struct
  type(c_ptr), value :: map  ! 0D_NOT_type
  type(mad_map_struct), pointer :: f_map
  real(c_double) :: tilt  ! 0D_NOT_real
  call c_f_pointer(map, f_map)
  call mad_tmtilt(f_map, tilt)

end subroutine
subroutine fortran_mad_track1 (c0, map, c1) bind(c)

  use bmad_struct, only: coord_struct
  use mad_mod, only: mad_map_struct
  type(c_ptr), value :: c0  ! 0D_NOT_type
  type(coord_struct), pointer :: f_c0
  type(c_ptr), value :: map  ! 0D_NOT_type
  type(mad_map_struct), pointer :: f_map
  type(c_ptr), value :: c1  ! 0D_NOT_type
  type(coord_struct), pointer :: f_c1
  call c_f_pointer(c0, f_c0)
  call c_f_pointer(map, f_map)
  call c_f_pointer(c1, f_c1)
  call mad_track1(f_c0, f_map, f_c1)

end subroutine
subroutine fortran_make_g2_mats (twiss, g2_mat, g2_inv_mat) bind(c)

  use bmad_struct, only: twiss_struct
  type(c_ptr), value :: twiss  ! 0D_NOT_type
  type(twiss_struct), pointer :: f_twiss
  type(array_descriptor_t), intent(in) :: g2_mat
  real(rp) :: f_g2_mat(2,2)
  real(c_double), pointer :: f_g2_mat_ptr(:)
  type(array_descriptor_t), intent(in) :: g2_inv_mat
  real(rp) :: f_g2_inv_mat(2,2)
  real(c_double), pointer :: f_g2_inv_mat_ptr(:)
  call c_f_pointer(twiss, f_twiss)
  !! general array (2D_NOT_real) inout
  if (c_associated(g2_mat%data_ptr)) then
    call c_f_pointer(g2_mat%data_ptr, f_g2_mat_ptr, [product(g2_mat%dims(1:g2_mat%rank))])
    call vec2mat(f_g2_mat_ptr, f_g2_mat)
  else
    f_g2_mat_ptr => null()
  endif
  !! general array (2D_NOT_real) inout
  if (c_associated(g2_inv_mat%data_ptr)) then
    call c_f_pointer(g2_inv_mat%data_ptr, f_g2_inv_mat_ptr, [product(g2_inv_mat%dims(1:g2_inv_mat%rank))])
    call vec2mat(f_g2_inv_mat_ptr, f_g2_inv_mat)
  else
    f_g2_inv_mat_ptr => null()
  endif
  call make_g2_mats(f_twiss, f_g2_mat, f_g2_inv_mat)

end subroutine
subroutine fortran_make_g_mats (ele, g_mat, g_inv_mat) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(array_descriptor_t), intent(in) :: g_mat
  real(rp) :: f_g_mat(4,4)
  real(c_double), pointer :: f_g_mat_ptr(:)
  type(array_descriptor_t), intent(in) :: g_inv_mat
  real(rp) :: f_g_inv_mat(4,4)
  real(c_double), pointer :: f_g_inv_mat_ptr(:)
  call c_f_pointer(ele, f_ele)
  !! general array (2D_NOT_real) out
  if (c_associated(g_mat%data_ptr)) then
    call c_f_pointer(g_mat%data_ptr, f_g_mat_ptr, [product(g_mat%dims(1:g_mat%rank))])
    ! output-only
  else
    f_g_mat_ptr => null()
  endif
  !! general array (2D_NOT_real) out
  if (c_associated(g_inv_mat%data_ptr)) then
    call c_f_pointer(g_inv_mat%data_ptr, f_g_inv_mat_ptr, [product(g_inv_mat%dims(1:g_inv_mat%rank))])
    ! output-only
  else
    f_g_inv_mat_ptr => null()
  endif
  call make_g_mats(f_ele, f_g_mat, f_g_inv_mat)

  ! out: f_g_mat 2D_NOT_real
  if (c_associated(g_mat%data_ptr)) f_g_mat_ptr = mat2vec(f_g_mat, product(g_mat%dims(1:g_mat%rank)))
  ! out: f_g_inv_mat 2D_NOT_real
  if (c_associated(g_inv_mat%data_ptr)) f_g_inv_mat_ptr = mat2vec(f_g_inv_mat, product(g_inv_mat%dims(1:g_inv_mat%rank)))
end subroutine
subroutine fortran_make_hvbp (N, B, V, H, Vbar, Hbar) bind(c)

  type(array_descriptor_t), intent(in) :: N
  real(rp) :: f_N(6,6)
  real(c_double), pointer :: f_N_ptr(:)
  type(array_descriptor_t), intent(in) :: B
  real(rp) :: f_B(6,6)
  real(c_double), pointer :: f_B_ptr(:)
  type(array_descriptor_t), intent(in) :: V
  real(rp) :: f_V(6,6)
  real(c_double), pointer :: f_V_ptr(:)
  type(array_descriptor_t), intent(in) :: H
  real(rp) :: f_H(6,6)
  real(c_double), pointer :: f_H_ptr(:)
  type(array_descriptor_t), intent(in) :: Vbar
  real(rp) :: f_Vbar(6,6)
  real(c_double), pointer :: f_Vbar_ptr(:)
  type(array_descriptor_t), intent(in) :: Hbar
  real(rp) :: f_Hbar(6,6)
  real(c_double), pointer :: f_Hbar_ptr(:)
  !! general array (2D_NOT_real) in
  if (c_associated(N%data_ptr)) then
    call c_f_pointer(N%data_ptr, f_N_ptr, [product(N%dims(1:N%rank))])
    call vec2mat(f_N_ptr, f_N)
  else
    f_N_ptr => null()
  endif
  !! general array (2D_NOT_real) out
  if (c_associated(B%data_ptr)) then
    call c_f_pointer(B%data_ptr, f_B_ptr, [product(B%dims(1:B%rank))])
    ! output-only
  else
    f_B_ptr => null()
  endif
  !! general array (2D_NOT_real) out
  if (c_associated(V%data_ptr)) then
    call c_f_pointer(V%data_ptr, f_V_ptr, [product(V%dims(1:V%rank))])
    ! output-only
  else
    f_V_ptr => null()
  endif
  !! general array (2D_NOT_real) out
  if (c_associated(H%data_ptr)) then
    call c_f_pointer(H%data_ptr, f_H_ptr, [product(H%dims(1:H%rank))])
    ! output-only
  else
    f_H_ptr => null()
  endif
  !! general array (2D_NOT_real) out
  if (c_associated(Vbar%data_ptr)) then
    call c_f_pointer(Vbar%data_ptr, f_Vbar_ptr, [product(Vbar%dims(1:Vbar%rank))])
    ! output-only
  else
    f_Vbar_ptr => null()
  endif
  !! general array (2D_NOT_real) out
  if (c_associated(Hbar%data_ptr)) then
    call c_f_pointer(Hbar%data_ptr, f_Hbar_ptr, [product(Hbar%dims(1:Hbar%rank))])
    ! output-only
  else
    f_Hbar_ptr => null()
  endif
  call make_hvbp(f_N, f_B, f_V, f_H, f_Vbar, f_Hbar)

  ! out: f_B 2D_NOT_real
  if (c_associated(B%data_ptr)) f_B_ptr = mat2vec(f_B, product(B%dims(1:B%rank)))
  ! out: f_V 2D_NOT_real
  if (c_associated(V%data_ptr)) f_V_ptr = mat2vec(f_V, product(V%dims(1:V%rank)))
  ! out: f_H 2D_NOT_real
  if (c_associated(H%data_ptr)) f_H_ptr = mat2vec(f_H, product(H%dims(1:H%rank)))
  ! out: f_Vbar 2D_NOT_real
  if (c_associated(Vbar%data_ptr)) f_Vbar_ptr = mat2vec(f_Vbar, product(Vbar%dims(1:Vbar%rank)))
  ! out: f_Hbar 2D_NOT_real
  if (c_associated(Hbar%data_ptr)) f_Hbar_ptr = mat2vec(f_Hbar, product(Hbar%dims(1:Hbar%rank)))
end subroutine
subroutine fortran_make_hybrid_lat (lat_in, lat_out, use_taylor, orb0_arr) bind(c)

  use bmad_struct, only: coord_array_struct, lat_struct
  type(c_ptr), value :: lat_in  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat_in
  type(c_ptr), value :: lat_out  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat_out
  logical(c_bool), optional :: use_taylor  ! 0D_NOT_logical
  logical, target :: f_use_taylor
  logical, pointer :: f_use_taylor_ptr
  type(array_descriptor_t), intent(in) :: orb0_arr
  type(coord_array_struct), pointer :: f_orb0_arr(:)
  type(coord_array_struct), pointer :: f_orb0_arr_ptr(:)
  call c_f_pointer(lat_in, f_lat_in)
  call c_f_pointer(lat_out, f_lat_out)
  call opt_logical_in(use_taylor, f_use_taylor, f_use_taylor_ptr)
  !! type array (1D_NOT_type)
  if (c_associated(orb0_arr%data_ptr)) then
    call c_f_pointer(orb0_arr%data_ptr, f_orb0_arr_ptr, [orb0_arr%dims(1)])
    f_orb0_arr(0:) => f_orb0_arr_ptr
  else
    f_orb0_arr => null()
  endif
  call make_hybrid_lat(f_lat_in, f_lat_out, f_use_taylor_ptr, f_orb0_arr)

end subroutine
subroutine fortran_make_mad_map (ele, param, energy, map) bind(c)

  use bmad_struct, only: ele_struct, lat_param_struct
  use mad_mod, only: mad_energy_struct, mad_map_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  type(c_ptr), value :: energy  ! 0D_NOT_type
  type(mad_energy_struct), pointer :: f_energy
  type(c_ptr), value :: map  ! 0D_NOT_type
  type(mad_map_struct), pointer :: f_map
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  call c_f_pointer(energy, f_energy)
  call c_f_pointer(map, f_map)
  call make_mad_map(f_ele, f_param, f_energy, f_map)

end subroutine
subroutine fortran_make_mat6 (ele, param, start_orb, end_orb, err_flag) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  type(c_ptr), value :: start_orb  ! 0D_NOT_type
  type(coord_struct), pointer :: f_start_orb
  type(c_ptr), value :: end_orb  ! 0D_NOT_type
  type(coord_struct), pointer :: f_end_orb
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  nullify(f_start_orb)
  if (c_associated(start_orb))   call c_f_pointer(start_orb, f_start_orb)
  nullify(f_end_orb)
  if (c_associated(end_orb))   call c_f_pointer(end_orb, f_end_orb)
  call make_mat6(f_ele, f_param, f_start_orb, f_end_orb, f_err_flag)

  err_flag = f_err_flag
end subroutine
subroutine fortran_make_mat6_bmad (ele, param, start_orb, end_orb, err) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  type(c_ptr), value :: start_orb  ! 0D_NOT_type
  type(coord_struct), pointer :: f_start_orb
  type(c_ptr), value :: end_orb  ! 0D_NOT_type
  type(coord_struct), pointer :: f_end_orb
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  call c_f_pointer(start_orb, f_start_orb)
  call c_f_pointer(end_orb, f_end_orb)
  call make_mat6_bmad(f_ele, f_param, f_start_orb, f_end_orb, f_err)

  err = f_err
end subroutine
subroutine fortran_make_mat6_bmad_photon (ele, param, start_orb, end_orb, err) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  type(c_ptr), value :: start_orb  ! 0D_NOT_type
  type(coord_struct), pointer :: f_start_orb
  type(c_ptr), value :: end_orb  ! 0D_NOT_type
  type(coord_struct), pointer :: f_end_orb
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  call c_f_pointer(start_orb, f_start_orb)
  call c_f_pointer(end_orb, f_end_orb)
  call make_mat6_bmad_photon(f_ele, f_param, f_start_orb, f_end_orb, f_err)

  err = f_err
end subroutine
subroutine fortran_make_mat6_high_energy_space_charge (ele, param) bind(c)

  use bmad_struct, only: ele_struct, lat_param_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  call make_mat6_high_energy_space_charge(f_ele, f_param)

end subroutine
subroutine fortran_make_mat6_mad (ele, param, c0, c1) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  type(c_ptr), value :: c0  ! 0D_NOT_type
  type(coord_struct), pointer :: f_c0
  type(c_ptr), value :: c1  ! 0D_NOT_type
  type(coord_struct), pointer :: f_c1
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  call c_f_pointer(c0, f_c0)
  call c_f_pointer(c1, f_c1)
  call make_mat6_mad(f_ele, f_param, f_c0, f_c1)

end subroutine
subroutine fortran_make_mat6_symp_lie_ptc (ele, start_orb, end_orb) bind(c)

  use bmad_struct, only: coord_struct, ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: start_orb  ! 0D_NOT_type
  type(coord_struct), pointer :: f_start_orb
  type(c_ptr), value :: end_orb  ! 0D_NOT_type
  type(coord_struct), pointer :: f_end_orb
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(start_orb, f_start_orb)
  call c_f_pointer(end_orb, f_end_orb)
  call make_mat6_symp_lie_ptc(f_ele, f_start_orb, f_end_orb)

end subroutine
subroutine fortran_make_mat6_taylor (ele, start_orb, end_orb, err_flag) bind(c)

  use bmad_struct, only: coord_struct, ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: start_orb  ! 0D_NOT_type
  type(coord_struct), pointer :: f_start_orb
  type(c_ptr), value :: end_orb  ! 0D_NOT_type
  type(coord_struct), pointer :: f_end_orb
  logical(c_bool), optional :: err_flag  ! 0D_NOT_logical
  logical, target :: f_err_flag
  logical, pointer :: f_err_flag_ptr
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(start_orb, f_start_orb)
  call c_f_pointer(end_orb, f_end_orb)
  call opt_logical_in(err_flag, f_err_flag, f_err_flag_ptr)
  call make_mat6_taylor(f_ele, f_start_orb, f_end_orb, f_err_flag_ptr)

end subroutine
subroutine fortran_make_mat6_tracking (ele, param, start_orb, end_orb, err_flag, spin_only) &
    bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  type(c_ptr), value :: start_orb  ! 0D_NOT_type
  type(coord_struct), pointer :: f_start_orb
  type(c_ptr), value :: end_orb  ! 0D_NOT_type
  type(coord_struct), pointer :: f_end_orb
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  logical(c_bool), optional :: spin_only  ! 0D_NOT_logical
  logical, target :: f_spin_only
  logical, pointer :: f_spin_only_ptr
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  call c_f_pointer(start_orb, f_start_orb)
  call c_f_pointer(end_orb, f_end_orb)
  call opt_logical_in(spin_only, f_spin_only, f_spin_only_ptr)
  call make_mat6_tracking(f_ele, f_param, f_start_orb, f_end_orb, f_err_flag, f_spin_only_ptr)

  err_flag = f_err_flag
end subroutine
subroutine fortran_make_n (t6, N, err_flag, abz_tunes, tunes_out, U) bind(c)

  type(array_descriptor_t), intent(in) :: t6
  real(rp) :: f_t6(6,6)
  real(c_double), pointer :: f_t6_ptr(:)
  type(array_descriptor_t), intent(in) :: N
  real(rp) :: f_N(6,6)
  real(c_double), pointer :: f_N_ptr(:)
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  type(array_descriptor_t), intent(in) :: abz_tunes
  real(rp) :: f_abz_tunes(3)
  real(c_double), pointer :: f_abz_tunes_ptr(:)
  type(array_descriptor_t), intent(in) :: tunes_out
  real(rp) :: f_tunes_out(3)
  real(c_double), pointer :: f_tunes_out_ptr(:)
  type(array_descriptor_t), intent(in) :: U
  real(rp) :: f_U(6,6)
  real(c_double), pointer :: f_U_ptr(:)
  !! general array (2D_NOT_real) in
  if (c_associated(t6%data_ptr)) then
    call c_f_pointer(t6%data_ptr, f_t6_ptr, [product(t6%dims(1:t6%rank))])
    call vec2mat(f_t6_ptr, f_t6)
  else
    f_t6_ptr => null()
  endif
  !! general array (2D_NOT_real) out
  if (c_associated(N%data_ptr)) then
    call c_f_pointer(N%data_ptr, f_N_ptr, [product(N%dims(1:N%rank))])
    ! output-only
  else
    f_N_ptr => null()
  endif
  !! general array (1D_NOT_real) in
  if (c_associated(abz_tunes%data_ptr)) then
    call c_f_pointer(abz_tunes%data_ptr, f_abz_tunes_ptr, [abz_tunes%dims(1)])
    f_abz_tunes = f_abz_tunes_ptr(:)
  else
    f_abz_tunes_ptr => null()
  endif
  !! general array (1D_NOT_real) out
  if (c_associated(tunes_out%data_ptr)) then
    call c_f_pointer(tunes_out%data_ptr, f_tunes_out_ptr, [tunes_out%dims(1)])
    ! output-only
  else
    f_tunes_out_ptr => null()
  endif
  !! general array (2D_NOT_real) out
  if (c_associated(U%data_ptr)) then
    call c_f_pointer(U%data_ptr, f_U_ptr, [product(U%dims(1:U%rank))])
    ! output-only
  else
    f_U_ptr => null()
  endif
  call make_n(f_t6, f_N, f_err_flag, f_abz_tunes, f_tunes_out, f_U)

  ! out: f_N 2D_NOT_real
  if (c_associated(N%data_ptr)) f_N_ptr = mat2vec(f_N, product(N%dims(1:N%rank)))
  err_flag = f_err_flag
  ! out: f_tunes_out 1D_NOT_real
  if (c_associated(tunes_out%data_ptr)) then
    call c_f_pointer(tunes_out%data_ptr, f_tunes_out_ptr, [tunes_out%dims(1)])
    f_tunes_out_ptr = f_tunes_out(:)
  endif
  ! out: f_U 2D_NOT_real
  if (c_associated(U%data_ptr)) f_U_ptr = mat2vec(f_U, product(U%dims(1:U%rank)))
end subroutine
subroutine fortran_make_pbrh (M, P, Bp, R, H, abz_tunes) bind(c)

  type(array_descriptor_t), intent(in) :: M
  real(rp) :: f_M(6,6)
  real(c_double), pointer :: f_M_ptr(:)
  type(array_descriptor_t), intent(in) :: P
  complex(rp) :: f_P(6,6)
  complex(c_double_complex), pointer :: f_P_ptr(:)
  type(array_descriptor_t), intent(in) :: Bp
  complex(rp) :: f_Bp(6,6)
  complex(c_double_complex), pointer :: f_Bp_ptr(:)
  type(array_descriptor_t), intent(in) :: R
  complex(rp) :: f_R(6,6)
  complex(c_double_complex), pointer :: f_R_ptr(:)
  type(array_descriptor_t), intent(in) :: H
  complex(rp) :: f_H(6,6)
  complex(c_double_complex), pointer :: f_H_ptr(:)
  type(array_descriptor_t), intent(in) :: abz_tunes
  real(rp) :: f_abz_tunes(3)
  real(c_double), pointer :: f_abz_tunes_ptr(:)
  !! general array (2D_NOT_real) in
  if (c_associated(M%data_ptr)) then
    call c_f_pointer(M%data_ptr, f_M_ptr, [product(M%dims(1:M%rank))])
    call vec2mat(f_M_ptr, f_M)
  else
    f_M_ptr => null()
  endif
  !! general array (2D_NOT_complex) out
  if (c_associated(P%data_ptr)) then
    call c_f_pointer(P%data_ptr, f_P_ptr, [product(P%dims(1:P%rank))])
    ! output-only
  else
    f_P_ptr => null()
  endif
  !! general array (2D_NOT_complex) out
  if (c_associated(Bp%data_ptr)) then
    call c_f_pointer(Bp%data_ptr, f_Bp_ptr, [product(Bp%dims(1:Bp%rank))])
    ! output-only
  else
    f_Bp_ptr => null()
  endif
  !! general array (2D_NOT_complex) out
  if (c_associated(R%data_ptr)) then
    call c_f_pointer(R%data_ptr, f_R_ptr, [product(R%dims(1:R%rank))])
    ! output-only
  else
    f_R_ptr => null()
  endif
  !! general array (2D_NOT_complex) out
  if (c_associated(H%data_ptr)) then
    call c_f_pointer(H%data_ptr, f_H_ptr, [product(H%dims(1:H%rank))])
    ! output-only
  else
    f_H_ptr => null()
  endif
  !! general array (1D_NOT_real) in
  if (c_associated(abz_tunes%data_ptr)) then
    call c_f_pointer(abz_tunes%data_ptr, f_abz_tunes_ptr, [abz_tunes%dims(1)])
    f_abz_tunes = f_abz_tunes_ptr(:)
  else
    f_abz_tunes_ptr => null()
  endif
  call make_pbrh(f_M, f_P, f_Bp, f_R, f_H, f_abz_tunes)

  ! out: f_P 2D_NOT_complex
  if (c_associated(P%data_ptr)) f_P_ptr = mat2vec(f_P, product(P%dims(1:P%rank)))
  ! out: f_Bp 2D_NOT_complex
  if (c_associated(Bp%data_ptr)) f_Bp_ptr = mat2vec(f_Bp, product(Bp%dims(1:Bp%rank)))
  ! out: f_R 2D_NOT_complex
  if (c_associated(R%data_ptr)) f_R_ptr = mat2vec(f_R, product(R%dims(1:R%rank)))
  ! out: f_H 2D_NOT_complex
  if (c_associated(H%data_ptr)) f_H_ptr = mat2vec(f_H, product(H%dims(1:H%rank)))
end subroutine
subroutine fortran_make_smat_from_abc (t6, mode, sigma_mat, err_flag, Nout) bind(c)

  use bmad_struct, only: normal_modes_struct
  type(array_descriptor_t), intent(in) :: t6
  real(rp) :: f_t6(6,6)
  real(c_double), pointer :: f_t6_ptr(:)
  type(c_ptr), value :: mode  ! 0D_NOT_type
  type(normal_modes_struct), pointer :: f_mode
  type(array_descriptor_t), intent(in) :: sigma_mat
  real(rp) :: f_sigma_mat(6,6)
  real(c_double), pointer :: f_sigma_mat_ptr(:)
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  type(array_descriptor_t), intent(in) :: Nout
  real(rp) :: f_Nout(6,6)
  real(c_double), pointer :: f_Nout_ptr(:)
  !! general array (2D_NOT_real) in
  if (c_associated(t6%data_ptr)) then
    call c_f_pointer(t6%data_ptr, f_t6_ptr, [product(t6%dims(1:t6%rank))])
    call vec2mat(f_t6_ptr, f_t6)
  else
    f_t6_ptr => null()
  endif
  call c_f_pointer(mode, f_mode)
  !! general array (2D_NOT_real) out
  if (c_associated(sigma_mat%data_ptr)) then
    call c_f_pointer(sigma_mat%data_ptr, f_sigma_mat_ptr, [product(sigma_mat%dims(1:sigma_mat%rank))])
    ! output-only
  else
    f_sigma_mat_ptr => null()
  endif
  !! general array (2D_NOT_real) out
  if (c_associated(Nout%data_ptr)) then
    call c_f_pointer(Nout%data_ptr, f_Nout_ptr, [product(Nout%dims(1:Nout%rank))])
    ! output-only
  else
    f_Nout_ptr => null()
  endif
  call make_smat_from_abc(f_t6, f_mode, f_sigma_mat, f_err_flag, f_Nout)

  ! out: f_sigma_mat 2D_NOT_real
  if (c_associated(sigma_mat%data_ptr)) f_sigma_mat_ptr = mat2vec(f_sigma_mat, product(sigma_mat%dims(1:sigma_mat%rank)))
  err_flag = f_err_flag
  ! out: f_Nout 2D_NOT_real
  if (c_associated(Nout%data_ptr)) f_Nout_ptr = mat2vec(f_Nout, product(Nout%dims(1:Nout%rank)))
end subroutine
subroutine fortran_make_unit_mad_map (map) bind(c)

  use mad_mod, only: mad_map_struct
  type(c_ptr), value :: map  ! 0D_NOT_type
  type(mad_map_struct), pointer :: f_map
  call c_f_pointer(map, f_map)
  call make_unit_mad_map(f_map)

end subroutine
subroutine fortran_make_v (M, V, abz_tunes) bind(c)

  type(array_descriptor_t), intent(in) :: M
  real(rp) :: f_M(6,6)
  real(c_double), pointer :: f_M_ptr(:)
  type(array_descriptor_t), intent(in) :: V
  complex(rp) :: f_V(6,6)
  complex(c_double_complex), pointer :: f_V_ptr(:)
  type(array_descriptor_t), intent(in) :: abz_tunes
  real(rp) :: f_abz_tunes(3)
  real(c_double), pointer :: f_abz_tunes_ptr(:)
  !! general array (2D_NOT_real) inout
  if (c_associated(M%data_ptr)) then
    call c_f_pointer(M%data_ptr, f_M_ptr, [product(M%dims(1:M%rank))])
    call vec2mat(f_M_ptr, f_M)
  else
    f_M_ptr => null()
  endif
  !! general array (2D_NOT_complex) inout
  if (c_associated(V%data_ptr)) then
    call c_f_pointer(V%data_ptr, f_V_ptr, [product(V%dims(1:V%rank))])
    call vec2mat(f_V_ptr, f_V)
  else
    f_V_ptr => null()
  endif
  !! general array (1D_NOT_real) inout
  if (c_associated(abz_tunes%data_ptr)) then
    call c_f_pointer(abz_tunes%data_ptr, f_abz_tunes_ptr, [abz_tunes%dims(1)])
    f_abz_tunes = f_abz_tunes_ptr(:)
  else
    f_abz_tunes_ptr => null()
  endif
  call make_v(f_M, f_V, f_abz_tunes)

end subroutine
subroutine fortran_make_v_mats (ele, v_mat, v_inv_mat) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(array_descriptor_t), intent(in) :: v_mat
  real(rp) :: f_v_mat(4,4)
  real(c_double), pointer :: f_v_mat_ptr(:)
  type(array_descriptor_t), intent(in) :: v_inv_mat
  real(rp) :: f_v_inv_mat(4,4)
  real(c_double), pointer :: f_v_inv_mat_ptr(:)
  call c_f_pointer(ele, f_ele)
  !! general array (2D_NOT_real) out
  if (c_associated(v_mat%data_ptr)) then
    call c_f_pointer(v_mat%data_ptr, f_v_mat_ptr, [product(v_mat%dims(1:v_mat%rank))])
    ! output-only
  else
    f_v_mat_ptr => null()
  endif
  !! general array (2D_NOT_real) out
  if (c_associated(v_inv_mat%data_ptr)) then
    call c_f_pointer(v_inv_mat%data_ptr, f_v_inv_mat_ptr, [product(v_inv_mat%dims(1:v_inv_mat%rank))])
    ! output-only
  else
    f_v_inv_mat_ptr => null()
  endif
  call make_v_mats(f_ele, f_v_mat, f_v_inv_mat)

  ! out: f_v_mat 2D_NOT_real
  if (c_associated(v_mat%data_ptr)) f_v_mat_ptr = mat2vec(f_v_mat, product(v_mat%dims(1:v_mat%rank)))
  ! out: f_v_inv_mat 2D_NOT_real
  if (c_associated(v_inv_mat%data_ptr)) f_v_inv_mat_ptr = mat2vec(f_v_inv_mat, product(v_inv_mat%dims(1:v_inv_mat%rank)))
end subroutine
subroutine fortran_makeup_control_slave (lat, slave, err_flag) bind(c)

  use bmad_struct, only: ele_struct, lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  type(c_ptr), value :: slave  ! 0D_NOT_type
  type(ele_struct), pointer :: f_slave
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call c_f_pointer(lat, f_lat)
  call c_f_pointer(slave, f_slave)
  f_err_flag = err_flag
  call makeup_control_slave(f_lat, f_slave, f_err_flag)

end subroutine
subroutine fortran_makeup_group_lord (lat, lord, err_flag) bind(c)

  use bmad_struct, only: ele_struct, lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  type(c_ptr), value :: lord  ! 0D_NOT_type
  type(ele_struct), pointer :: f_lord
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call c_f_pointer(lat, f_lat)
  call c_f_pointer(lord, f_lord)
  f_err_flag = err_flag
  call makeup_group_lord(f_lat, f_lord, f_err_flag)

end subroutine
subroutine fortran_makeup_multipass_slave (lat, slave, err_flag) bind(c)

  use bmad_struct, only: ele_struct, lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  type(c_ptr), value :: slave  ! 0D_NOT_type
  type(ele_struct), pointer :: f_slave
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call c_f_pointer(lat, f_lat)
  call c_f_pointer(slave, f_slave)
  f_err_flag = err_flag
  call makeup_multipass_slave(f_lat, f_slave, f_err_flag)

end subroutine
subroutine fortran_makeup_super_slave (lat, slave, err_flag) bind(c)

  use bmad_struct, only: ele_struct, lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  type(c_ptr), value :: slave  ! 0D_NOT_type
  type(ele_struct), pointer :: f_slave
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call c_f_pointer(lat, f_lat)
  call c_f_pointer(slave, f_slave)
  f_err_flag = err_flag
  call makeup_super_slave(f_lat, f_slave, f_err_flag)

end subroutine
subroutine fortran_makeup_super_slave1 (slave, lord, offset, param, include_upstream_end, &
    include_downstream_end, err_flag) bind(c)

  use bmad_struct, only: ele_struct, lat_param_struct
  type(c_ptr), value :: slave  ! 0D_NOT_type
  type(ele_struct), pointer :: f_slave
  type(c_ptr), value :: lord  ! 0D_NOT_type
  type(ele_struct), pointer :: f_lord
  real(c_double) :: offset  ! 0D_NOT_real
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  logical(c_bool) :: include_upstream_end  ! 0D_NOT_logical
  logical :: f_include_upstream_end
  logical(c_bool) :: include_downstream_end  ! 0D_NOT_logical
  logical :: f_include_downstream_end
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call c_f_pointer(slave, f_slave)
  call c_f_pointer(lord, f_lord)
  call c_f_pointer(param, f_param)
  f_include_upstream_end = include_upstream_end
  f_include_downstream_end = include_downstream_end
  call makeup_super_slave1(f_slave, f_lord, offset, f_param, f_include_upstream_end, &
      f_include_downstream_end, f_err_flag)

  err_flag = f_err_flag
end subroutine
subroutine fortran_map1_inverse (map1, inv_map1) bind(c)

  use bmad_struct, only: spin_orbit_map1_struct
  type(c_ptr), value :: map1  ! 0D_NOT_type
  type(spin_orbit_map1_struct), pointer :: f_map1
  type(c_ptr), value :: inv_map1  ! 0D_NOT_type
  type(spin_orbit_map1_struct), pointer :: f_inv_map1
  call c_f_pointer(map1, f_map1)
  call c_f_pointer(inv_map1, f_inv_map1)
  f_inv_map1 = map1_inverse(f_map1)

end subroutine
subroutine fortran_map1_make_unit (map1) bind(c)

  use bmad_struct, only: spin_orbit_map1_struct
  type(c_ptr), value :: map1  ! 0D_NOT_type
  type(spin_orbit_map1_struct), pointer :: f_map1
  call c_f_pointer(map1, f_map1)
  call map1_make_unit(f_map1)

end subroutine
subroutine fortran_map1_times_map1 (map2, map1, map_out) bind(c)

  use bmad_struct, only: spin_orbit_map1_struct
  type(c_ptr), value :: map2  ! 0D_NOT_type
  type(spin_orbit_map1_struct), pointer :: f_map2
  type(c_ptr), value :: map1  ! 0D_NOT_type
  type(spin_orbit_map1_struct), pointer :: f_map1
  type(c_ptr), value :: map_out  ! 0D_NOT_type
  type(spin_orbit_map1_struct), pointer :: f_map_out
  call c_f_pointer(map2, f_map2)
  call c_f_pointer(map1, f_map1)
  call c_f_pointer(map_out, f_map_out)
  f_map_out = map1_times_map1(f_map2, f_map1)

end subroutine
subroutine fortran_map_to_angle_coords (t_canon, t_angle) bind(c)

  use bmad_struct, only: taylor_struct
  type(array_descriptor_t), intent(in) :: t_canon
  type(taylor_struct), pointer :: f_t_canon(:)
  type(taylor_struct), pointer :: f_t_canon_ptr(:)
  type(array_descriptor_t), intent(in) :: t_angle
  type(taylor_struct), pointer :: f_t_angle(:)
  type(taylor_struct), pointer :: f_t_angle_ptr(:)
  !! type array (1D_NOT_type)
  if (c_associated(t_canon%data_ptr)) then
    call c_f_pointer(t_canon%data_ptr, f_t_canon_ptr, [t_canon%dims(1)])
    f_t_canon => f_t_canon_ptr
  else
    f_t_canon => null()
  endif
  !! type array (1D_NOT_type)
  if (c_associated(t_angle%data_ptr)) then
    call c_f_pointer(t_angle%data_ptr, f_t_angle_ptr, [t_angle%dims(1)])
    f_t_angle => f_t_angle_ptr
  else
    f_t_angle => null()
  endif
  call map_to_angle_coords(f_t_canon, f_t_angle)

  ! out: f_t_angle 1D_NOT_type
  ! TODO may require output conversion? 1D_NOT_type
end subroutine
subroutine fortran_mark_patch_regions (branch) bind(c)

  use bmad_struct, only: branch_struct
  type(c_ptr), value :: branch  ! 0D_NOT_type
  type(branch_struct), pointer :: f_branch
  call c_f_pointer(branch, f_branch)
  call mark_patch_regions(f_branch)

end subroutine
subroutine fortran_master_parameter_value (master_parameter, ele, value) bind(c)

  use bmad_struct, only: ele_struct
  integer(c_int) :: master_parameter  ! 0D_NOT_integer
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  real(c_double) :: value  ! 0D_NOT_real
  call c_f_pointer(ele, f_ele)
  value = master_parameter_value(master_parameter, f_ele)

end subroutine
subroutine fortran_mat4_multipole (knl, tilt, n, orbit, kick_mat) bind(c)

  use bmad_struct, only: coord_struct
  real(c_double) :: knl  ! 0D_NOT_real
  real(c_double) :: tilt  ! 0D_NOT_real
  integer(c_int) :: n  ! 0D_NOT_integer
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  type(array_descriptor_t), intent(in) :: kick_mat
  real(rp) :: f_kick_mat(4,4)
  real(c_double), pointer :: f_kick_mat_ptr(:)
  call c_f_pointer(orbit, f_orbit)
  !! general array (2D_NOT_real) out
  if (c_associated(kick_mat%data_ptr)) then
    call c_f_pointer(kick_mat%data_ptr, f_kick_mat_ptr, [product(kick_mat%dims(1:kick_mat%rank))])
    ! output-only
  else
    f_kick_mat_ptr => null()
  endif
  call mat4_multipole(knl, tilt, n, f_orbit, f_kick_mat)

  ! out: f_kick_mat 2D_NOT_real
  if (c_associated(kick_mat%data_ptr)) f_kick_mat_ptr = mat2vec(f_kick_mat, product(kick_mat%dims(1:kick_mat%rank)))
end subroutine
subroutine fortran_mat6_add_offsets (ele, param) bind(c)

  use bmad_struct, only: ele_struct, lat_param_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  call mat6_add_offsets(f_ele, f_param)

end subroutine
subroutine fortran_mat6_add_pitch (x_pitch_tot, y_pitch_tot, orientation, mat6) bind(c)

  real(c_double) :: x_pitch_tot  ! 0D_NOT_real
  real(c_double) :: y_pitch_tot  ! 0D_NOT_real
  integer(c_int) :: orientation  ! 0D_NOT_integer
  type(array_descriptor_t), intent(in) :: mat6
  real(rp) :: f_mat6(6,6)
  real(c_double), pointer :: f_mat6_ptr(:)
  !! general array (2D_NOT_real) inout
  if (c_associated(mat6%data_ptr)) then
    call c_f_pointer(mat6%data_ptr, f_mat6_ptr, [product(mat6%dims(1:mat6%rank))])
    call vec2mat(f_mat6_ptr, f_mat6)
  else
    f_mat6_ptr => null()
  endif
  call mat6_add_pitch(x_pitch_tot, y_pitch_tot, orientation, f_mat6)

end subroutine
subroutine fortran_mat6_to_complex_taylor (vec0, mat6, complex_taylor) bind(c)

  use bmad_struct, only: complex_taylor_struct
  type(array_descriptor_t), intent(in) :: vec0
  complex(rp) :: f_vec0(6)
  complex(c_double_complex), pointer :: f_vec0_ptr(:)
  type(array_descriptor_t), intent(in) :: mat6
  complex(rp) :: f_mat6(6,6)
  complex(c_double_complex), pointer :: f_mat6_ptr(:)
  type(array_descriptor_t), intent(in) :: complex_taylor
  type(complex_taylor_struct), pointer :: f_complex_taylor(:)
  type(complex_taylor_struct), pointer :: f_complex_taylor_ptr(:)
  !! general array (1D_NOT_complex) in
  if (c_associated(vec0%data_ptr)) then
    call c_f_pointer(vec0%data_ptr, f_vec0_ptr, [vec0%dims(1)])
    f_vec0 = f_vec0_ptr(:)
  else
    f_vec0_ptr => null()
  endif
  !! general array (2D_NOT_complex) in
  if (c_associated(mat6%data_ptr)) then
    call c_f_pointer(mat6%data_ptr, f_mat6_ptr, [product(mat6%dims(1:mat6%rank))])
    call vec2mat(f_mat6_ptr, f_mat6)
  else
    f_mat6_ptr => null()
  endif
  !! type array (1D_NOT_type)
  if (c_associated(complex_taylor%data_ptr)) then
    call c_f_pointer(complex_taylor%data_ptr, f_complex_taylor_ptr, [complex_taylor%dims(1)])
    f_complex_taylor => f_complex_taylor_ptr
  else
    f_complex_taylor => null()
  endif
  call mat6_to_complex_taylor(f_vec0, f_mat6, f_complex_taylor)

  ! out: f_complex_taylor 1D_NOT_type
  ! TODO may require output conversion? 1D_NOT_type
end subroutine
subroutine fortran_mat_symp_decouple (t0, stat, U, V, Ubar, Vbar, G, twiss1, twiss2, gamma, &
    type_out) bind(c)

  use bmad_struct, only: twiss_struct
  type(array_descriptor_t), intent(in) :: t0
  real(rp) :: f_t0(4,4)
  real(c_double), pointer :: f_t0_ptr(:)
  integer(c_int) :: stat  ! 0D_NOT_integer
  type(array_descriptor_t), intent(in) :: U
  real(rp) :: f_U(4,4)
  real(c_double), pointer :: f_U_ptr(:)
  type(array_descriptor_t), intent(in) :: V
  real(rp) :: f_V(4,4)
  real(c_double), pointer :: f_V_ptr(:)
  type(array_descriptor_t), intent(in) :: Ubar
  real(rp) :: f_Ubar(4,4)
  real(c_double), pointer :: f_Ubar_ptr(:)
  type(array_descriptor_t), intent(in) :: Vbar
  real(rp) :: f_Vbar(4,4)
  real(c_double), pointer :: f_Vbar_ptr(:)
  type(array_descriptor_t), intent(in) :: G
  real(rp) :: f_G(4,4)
  real(c_double), pointer :: f_G_ptr(:)
  type(c_ptr), value :: twiss1  ! 0D_NOT_type
  type(twiss_struct), pointer :: f_twiss1
  type(c_ptr), value :: twiss2  ! 0D_NOT_type
  type(twiss_struct), pointer :: f_twiss2
  real(c_double) :: gamma  ! 0D_NOT_real
  logical(c_bool) :: type_out  ! 0D_NOT_logical
  logical :: f_type_out
  !! general array (2D_NOT_real) in
  if (c_associated(t0%data_ptr)) then
    call c_f_pointer(t0%data_ptr, f_t0_ptr, [product(t0%dims(1:t0%rank))])
    call vec2mat(f_t0_ptr, f_t0)
  else
    f_t0_ptr => null()
  endif
  !! general array (2D_NOT_real) out
  if (c_associated(U%data_ptr)) then
    call c_f_pointer(U%data_ptr, f_U_ptr, [product(U%dims(1:U%rank))])
    ! output-only
  else
    f_U_ptr => null()
  endif
  !! general array (2D_NOT_real) out
  if (c_associated(V%data_ptr)) then
    call c_f_pointer(V%data_ptr, f_V_ptr, [product(V%dims(1:V%rank))])
    ! output-only
  else
    f_V_ptr => null()
  endif
  !! general array (2D_NOT_real) out
  if (c_associated(Ubar%data_ptr)) then
    call c_f_pointer(Ubar%data_ptr, f_Ubar_ptr, [product(Ubar%dims(1:Ubar%rank))])
    ! output-only
  else
    f_Ubar_ptr => null()
  endif
  !! general array (2D_NOT_real) out
  if (c_associated(Vbar%data_ptr)) then
    call c_f_pointer(Vbar%data_ptr, f_Vbar_ptr, [product(Vbar%dims(1:Vbar%rank))])
    ! output-only
  else
    f_Vbar_ptr => null()
  endif
  !! general array (2D_NOT_real) out
  if (c_associated(G%data_ptr)) then
    call c_f_pointer(G%data_ptr, f_G_ptr, [product(G%dims(1:G%rank))])
    ! output-only
  else
    f_G_ptr => null()
  endif
  call c_f_pointer(twiss1, f_twiss1)
  call c_f_pointer(twiss2, f_twiss2)
  f_type_out = type_out
  call mat_symp_decouple(f_t0, stat, f_U, f_V, f_Ubar, f_Vbar, f_G, f_twiss1, f_twiss2, gamma, &
      f_type_out)

  ! out: f_U 2D_NOT_real
  if (c_associated(U%data_ptr)) f_U_ptr = mat2vec(f_U, product(U%dims(1:U%rank)))
  ! out: f_V 2D_NOT_real
  if (c_associated(V%data_ptr)) f_V_ptr = mat2vec(f_V, product(V%dims(1:V%rank)))
  ! out: f_Ubar 2D_NOT_real
  if (c_associated(Ubar%data_ptr)) f_Ubar_ptr = mat2vec(f_Ubar, product(Ubar%dims(1:Ubar%rank)))
  ! out: f_Vbar 2D_NOT_real
  if (c_associated(Vbar%data_ptr)) f_Vbar_ptr = mat2vec(f_Vbar, product(Vbar%dims(1:Vbar%rank)))
  ! out: f_G 2D_NOT_real
  if (c_associated(G%data_ptr)) f_G_ptr = mat2vec(f_G, product(G%dims(1:G%rank)))
end subroutine
subroutine fortran_match_ele_to_mat6 (ele, start_orb, mat6, vec0, err_flag, include_delta_time, &
    set_trombone) bind(c)

  use bmad_struct, only: coord_struct, ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: start_orb  ! 0D_NOT_type
  type(coord_struct), pointer :: f_start_orb
  type(array_descriptor_t), intent(in) :: mat6
  real(rp) :: f_mat6(6,6)
  real(c_double), pointer :: f_mat6_ptr(:)
  type(array_descriptor_t), intent(in) :: vec0
  real(rp) :: f_vec0(6)
  real(c_double), pointer :: f_vec0_ptr(:)
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  logical(c_bool), optional :: include_delta_time  ! 0D_NOT_logical
  logical, target :: f_include_delta_time
  logical, pointer :: f_include_delta_time_ptr
  logical(c_bool), optional :: set_trombone  ! 0D_NOT_logical
  logical, target :: f_set_trombone
  logical, pointer :: f_set_trombone_ptr
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(start_orb, f_start_orb)
  !! general array (2D_NOT_real) out
  if (c_associated(mat6%data_ptr)) then
    call c_f_pointer(mat6%data_ptr, f_mat6_ptr, [product(mat6%dims(1:mat6%rank))])
    ! output-only
  else
    f_mat6_ptr => null()
  endif
  !! general array (1D_NOT_real) out
  if (c_associated(vec0%data_ptr)) then
    call c_f_pointer(vec0%data_ptr, f_vec0_ptr, [vec0%dims(1)])
    ! output-only
  else
    f_vec0_ptr => null()
  endif
  call opt_logical_in(include_delta_time, f_include_delta_time, f_include_delta_time_ptr)
  call opt_logical_in(set_trombone, f_set_trombone, f_set_trombone_ptr)
  call match_ele_to_mat6(f_ele, f_start_orb, f_mat6, f_vec0, f_err_flag, &
      f_include_delta_time_ptr, f_set_trombone_ptr)

  ! out: f_mat6 2D_NOT_real
  if (c_associated(mat6%data_ptr)) f_mat6_ptr = mat2vec(f_mat6, product(mat6%dims(1:mat6%rank)))
  ! out: f_vec0 1D_NOT_real
  if (c_associated(vec0%data_ptr)) then
    call c_f_pointer(vec0%data_ptr, f_vec0_ptr, [vec0%dims(1)])
    f_vec0_ptr = f_vec0(:)
  endif
  err_flag = f_err_flag
end subroutine
subroutine fortran_mexp (x, m, this_exp) bind(c)

  real(c_double) :: x  ! 0D_NOT_real
  integer(c_int) :: m  ! 0D_NOT_integer
  real(c_double) :: this_exp  ! 0D_NOT_real
  this_exp = mexp(x, m)

end subroutine
subroutine fortran_mfft1 (a, b, n, ndim, isn, ierr) bind(c)

  type(array_descriptor_t), intent(in) :: a
  REAL(dp), pointer :: f_a(:)
  real(c_double), pointer :: f_a_ptr(:)
  type(array_descriptor_t), intent(in) :: b
  REAL(dp), pointer :: f_b(:)
  real(c_double), pointer :: f_b_ptr(:)
  type(array_descriptor_t), intent(in) :: n
  INTEGER, pointer :: f_n(:)
  integer(c_int), pointer :: f_n_ptr(:)
  integer(c_int) :: ndim  ! 0D_NOT_integer
  integer(c_int) :: isn  ! 0D_NOT_integer
  integer(c_int) :: ierr  ! 0D_NOT_integer
  !! general array (1D_NOT_real) inout
  if (c_associated(a%data_ptr)) then
    call c_f_pointer(a%data_ptr, f_a_ptr, [a%dims(1)])
    f_a => f_a_ptr
  else
    f_a => null()
  endif
  !! general array (1D_NOT_real) inout
  if (c_associated(b%data_ptr)) then
    call c_f_pointer(b%data_ptr, f_b_ptr, [b%dims(1)])
    f_b => f_b_ptr
  else
    f_b => null()
  endif
  !! general array (1D_NOT_integer) in
  if (c_associated(n%data_ptr)) then
    call c_f_pointer(n%data_ptr, f_n_ptr, [n%dims(1)])
    f_n => f_n_ptr
  else
    f_n => null()
  endif
  call mfft1(f_a, f_b, f_n, ndim, isn, ierr)

end subroutine
subroutine fortran_misalign_ptc_fibre (ele, use_offsets, ptc_fibre, for_layout) bind(c)

  use bmad_struct, only: ele_struct
  use definition, only: fibre
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  logical(c_bool) :: use_offsets  ! 0D_NOT_logical
  logical :: f_use_offsets
  type(c_ptr) :: ptc_fibre  ! 0D_PTR_type
  type(fibre), pointer :: f_ptc_fibre
  logical(c_bool) :: for_layout  ! 0D_NOT_logical
  logical :: f_for_layout
  call c_f_pointer(ele, f_ele)
  f_use_offsets = use_offsets
  nullify(f_ptc_fibre)
  if (c_associated(ptc_fibre))   call c_f_pointer(ptc_fibre, f_ptc_fibre)
  f_for_layout = for_layout
  call misalign_ptc_fibre(f_ele, f_use_offsets, f_ptc_fibre, f_for_layout)

  ! out: f_ptc_fibre 0D_PTR_type
  ptc_fibre = c_loc(f_ptc_fibre)
end subroutine
subroutine fortran_momentum_compaction (branch, mom_comp) bind(c)

  use bmad_struct, only: branch_struct
  type(c_ptr), value :: branch  ! 0D_NOT_type
  type(branch_struct), pointer :: f_branch
  real(c_double) :: mom_comp  ! 0D_NOT_real
  call c_f_pointer(branch, f_branch)
  mom_comp = momentum_compaction(f_branch)

end subroutine
subroutine fortran_mpxx1 (ele, coulomb_log, rates, lambda) bind(c)

  use bmad_struct, only: ele_struct
  use ibs_rates_mod, only: ibs_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  real(c_double) :: coulomb_log  ! 0D_NOT_real
  type(c_ptr), value :: rates  ! 0D_NOT_type
  type(ibs_struct), pointer :: f_rates
  real(c_double) :: lambda  ! 0D_NOT_real
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(rates, f_rates)
  call mpxx1(f_ele, coulomb_log, f_rates, lambda)

end subroutine
subroutine fortran_mpzt1 (ele, coulomb_log, rates, lambda) bind(c)

  use bmad_struct, only: ele_struct
  use ibs_rates_mod, only: ibs_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  real(c_double) :: coulomb_log  ! 0D_NOT_real
  type(c_ptr), value :: rates  ! 0D_NOT_type
  type(ibs_struct), pointer :: f_rates
  real(c_double) :: lambda  ! 0D_NOT_real
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(rates, f_rates)
  call mpzt1(f_ele, coulomb_log, f_rates, lambda)

end subroutine
subroutine fortran_multi_coulomb_log (ibs_sim_params, ele, coulomb_log, lambda) bind(c)

  use ibs_mod, only: ibs_sim_param_struct
  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ibs_sim_params  ! 0D_NOT_type
  type(ibs_sim_param_struct), pointer :: f_ibs_sim_params
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  real(c_double) :: coulomb_log  ! 0D_NOT_real
  real(c_double) :: lambda  ! 0D_NOT_real
  call c_f_pointer(ibs_sim_params, f_ibs_sim_params)
  call c_f_pointer(ele, f_ele)
  call multi_coulomb_log(f_ibs_sim_params, f_ele, coulomb_log, lambda)

end subroutine
subroutine fortran_multi_turn_tracking_analysis (track, i_dim, track0, ele, stable, &
    growth_rate, chi, err_flag) bind(c)

  use bmad_struct, only: coord_struct, ele_struct
  type(array_descriptor_t), intent(in) :: track
  type(coord_struct), pointer :: f_track(:)
  type(coord_struct), pointer :: f_track_ptr(:)
  integer(c_int) :: i_dim  ! 0D_NOT_integer
  type(c_ptr), value :: track0  ! 0D_NOT_type
  type(coord_struct), pointer :: f_track0
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  logical(c_bool) :: stable  ! 0D_NOT_logical
  logical :: f_stable
  real(c_double) :: growth_rate  ! 0D_NOT_real
  real(c_double) :: chi  ! 0D_NOT_real
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  !! type array (1D_NOT_type)
  if (c_associated(track%data_ptr)) then
    call c_f_pointer(track%data_ptr, f_track_ptr, [track%dims(1)])
    f_track => f_track_ptr
  else
    f_track => null()
  endif
  call c_f_pointer(track0, f_track0)
  call c_f_pointer(ele, f_ele)
  call multi_turn_tracking_analysis(f_track, i_dim, f_track0, f_ele, f_stable, growth_rate, &
      chi, f_err_flag)

  stable = f_stable
  err_flag = f_err_flag
end subroutine
subroutine fortran_multilayer_type_to_multilayer_params (ele, err_flag) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call c_f_pointer(ele, f_ele)
  call multilayer_type_to_multilayer_params(f_ele, f_err_flag)

  err_flag = f_err_flag
end subroutine
subroutine fortran_multipass_all_info (lat, info) bind(c)

  use bmad_struct, only: lat_struct, multipass_all_info_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  type(c_ptr), value :: info  ! 0D_NOT_type
  type(multipass_all_info_struct), pointer :: f_info
  call c_f_pointer(lat, f_lat)
  call c_f_pointer(info, f_info)
  call multipass_all_info(f_lat, f_info)

end subroutine
subroutine fortran_multipass_chain (ele, ix_pass, n_links, chain_ele, use_super_lord) bind(c)

  use bmad_struct, only: ele_pointer_struct, ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  integer(c_int) :: ix_pass  ! 0D_NOT_integer
  integer(c_int) :: n_links  ! 0D_NOT_integer
  type(c_ptr), intent(in), value :: chain_ele
  type(ele_pointer_struct_container_alloc), pointer :: f_chain_ele
  logical(c_bool), optional :: use_super_lord  ! 0D_NOT_logical
  logical, target :: f_use_super_lord
  logical, pointer :: f_use_super_lord_ptr
  call c_f_pointer(ele, f_ele)
  nullify(f_chain_ele)
  if (c_associated(chain_ele))   call c_f_pointer(chain_ele, f_chain_ele)
  call opt_logical_in(use_super_lord, f_use_super_lord, f_use_super_lord_ptr)
  call multipass_chain(f_ele, ix_pass, n_links, f_chain_ele%data, f_use_super_lord_ptr)

end subroutine
subroutine fortran_multipass_region_info (lat, mult_lat, m_info) bind(c)

  use bmad_struct, only: lat_struct, multipass_all_info_struct
  use write_lattice_file_mod, only: multipass_region_lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  type(c_ptr), value :: mult_lat  ! 0D_NOT_type
  type(multipass_region_lat_struct), pointer :: f_mult_lat
  type(c_ptr), value :: m_info  ! 0D_NOT_type
  type(multipass_all_info_struct), pointer :: f_m_info
  call c_f_pointer(lat, f_lat)
  call c_f_pointer(mult_lat, f_mult_lat)
  call c_f_pointer(m_info, f_m_info)
  call multipass_region_info(f_lat, f_mult_lat, f_m_info)

end subroutine
subroutine fortran_multipole1_ab_to_kt (an, bn, n, knl, tn) bind(c)

  real(c_double) :: an  ! 0D_NOT_real
  real(c_double) :: bn  ! 0D_NOT_real
  integer(c_int) :: n  ! 0D_NOT_integer
  real(c_double) :: knl  ! 0D_NOT_real
  real(c_double) :: tn  ! 0D_NOT_real
  call multipole1_ab_to_kt(an, bn, n, knl, tn)

end subroutine
subroutine fortran_multipole1_kt_to_ab (knl, knsl, tn, n, an, bn) bind(c)

  real(c_double) :: knl  ! 0D_NOT_real
  real(c_double) :: knsl  ! 0D_NOT_real
  real(c_double) :: tn  ! 0D_NOT_real
  integer(c_int) :: n  ! 0D_NOT_integer
  real(c_double) :: an  ! 0D_NOT_real
  real(c_double) :: bn  ! 0D_NOT_real
  call multipole1_kt_to_ab(knl, knsl, tn, n, an, bn)

end subroutine
subroutine fortran_multipole_ab_to_kt (an, bn, knl, tn) bind(c)

  type(array_descriptor_t), intent(in) :: an
  real(rp), pointer :: f_an(:)
  real(c_double), pointer :: f_an_ptr(:)
  type(array_descriptor_t), intent(in) :: bn
  real(rp), pointer :: f_bn(:)
  real(c_double), pointer :: f_bn_ptr(:)
  type(array_descriptor_t), intent(in) :: knl
  real(rp), pointer :: f_knl(:)
  real(c_double), pointer :: f_knl_ptr(:)
  type(array_descriptor_t), intent(in) :: tn
  real(rp), pointer :: f_tn(:)
  real(c_double), pointer :: f_tn_ptr(:)
  !! general array (1D_NOT_real) in
  if (c_associated(an%data_ptr)) then
    call c_f_pointer(an%data_ptr, f_an_ptr, [an%dims(1)])
    f_an(0:) => f_an_ptr
  else
    f_an => null()
  endif
  !! general array (1D_NOT_real) in
  if (c_associated(bn%data_ptr)) then
    call c_f_pointer(bn%data_ptr, f_bn_ptr, [bn%dims(1)])
    f_bn(0:) => f_bn_ptr
  else
    f_bn => null()
  endif
  !! general array (1D_NOT_real) inout
  if (c_associated(knl%data_ptr)) then
    call c_f_pointer(knl%data_ptr, f_knl_ptr, [knl%dims(1)])
    f_knl(0:) => f_knl_ptr
  else
    f_knl => null()
  endif
  !! general array (1D_NOT_real) inout
  if (c_associated(tn%data_ptr)) then
    call c_f_pointer(tn%data_ptr, f_tn_ptr, [tn%dims(1)])
    f_tn(0:) => f_tn_ptr
  else
    f_tn => null()
  endif
  call multipole_ab_to_kt(f_an(0:), f_bn(0:), f_knl(0:), f_tn(0:))

end subroutine
subroutine fortran_multipole_ele_to_ab (ele, use_ele_tilt, ix_pole_max, a, b, pole_type, &
    include_kicks, b1, original) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  logical(c_bool) :: use_ele_tilt  ! 0D_NOT_logical
  logical :: f_use_ele_tilt
  integer(c_int) :: ix_pole_max  ! 0D_NOT_integer
  type(array_descriptor_t), intent(in) :: a
  real(rp) :: f_a(0:n_pole_maxx)
  real(c_double), pointer :: f_a_ptr(:)
  type(array_descriptor_t), intent(in) :: b
  real(rp) :: f_b(0:n_pole_maxx)
  real(c_double), pointer :: f_b_ptr(:)
  integer(c_int), optional :: pole_type  ! 0D_NOT_integer
  integer(c_int), optional :: include_kicks  ! 0D_NOT_integer
  real(c_double) :: b1  ! 0D_NOT_real
  logical(c_bool), optional :: original  ! 0D_NOT_logical
  logical, target :: f_original
  logical, pointer :: f_original_ptr
  call c_f_pointer(ele, f_ele)
  f_use_ele_tilt = use_ele_tilt
  !! general array (1D_NOT_real) out
  if (c_associated(a%data_ptr)) then
    call c_f_pointer(a%data_ptr, f_a_ptr, [a%dims(1)])
    ! output-only
  else
    f_a_ptr => null()
  endif
  !! general array (1D_NOT_real) out
  if (c_associated(b%data_ptr)) then
    call c_f_pointer(b%data_ptr, f_b_ptr, [b%dims(1)])
    ! output-only
  else
    f_b_ptr => null()
  endif
  call opt_logical_in(original, f_original, f_original_ptr)
  call multipole_ele_to_ab(f_ele, f_use_ele_tilt, ix_pole_max, f_a, f_b, pole_type, &
      include_kicks, b1, f_original_ptr)

  ! out: f_a 1D_NOT_real
  if (c_associated(a%data_ptr)) then
    call c_f_pointer(a%data_ptr, f_a_ptr, [a%dims(1)])
    f_a_ptr = f_a(:)
  endif
  ! out: f_b 1D_NOT_real
  if (c_associated(b%data_ptr)) then
    call c_f_pointer(b%data_ptr, f_b_ptr, [b%dims(1)])
    f_b_ptr = f_b(:)
  endif
end subroutine
subroutine fortran_multipole_ele_to_kt (ele, use_ele_tilt, ix_pole_max, knl, tilt, pole_type, &
    include_kicks) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  logical(c_bool) :: use_ele_tilt  ! 0D_NOT_logical
  logical :: f_use_ele_tilt
  integer(c_int) :: ix_pole_max  ! 0D_NOT_integer
  type(array_descriptor_t), intent(in) :: knl
  real(rp), pointer :: f_knl(:)
  real(c_double), pointer :: f_knl_ptr(:)
  type(array_descriptor_t), intent(in) :: tilt
  real(rp), pointer :: f_tilt(:)
  real(c_double), pointer :: f_tilt_ptr(:)
  integer(c_int), optional :: pole_type  ! 0D_NOT_integer
  integer(c_int), optional :: include_kicks  ! 0D_NOT_integer
  call c_f_pointer(ele, f_ele)
  f_use_ele_tilt = use_ele_tilt
  !! general array (1D_NOT_real) inout
  if (c_associated(knl%data_ptr)) then
    call c_f_pointer(knl%data_ptr, f_knl_ptr, [knl%dims(1)])
    f_knl(0:) => f_knl_ptr
  else
    f_knl => null()
  endif
  !! general array (1D_NOT_real) inout
  if (c_associated(tilt%data_ptr)) then
    call c_f_pointer(tilt%data_ptr, f_tilt_ptr, [tilt%dims(1)])
    f_tilt(0:) => f_tilt_ptr
  else
    f_tilt => null()
  endif
  call multipole_ele_to_kt(f_ele, f_use_ele_tilt, ix_pole_max, f_knl(0:), f_tilt(0:), &
      pole_type, include_kicks)

end subroutine
subroutine fortran_multipole_init (ele, who, zero) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  integer(c_int) :: who  ! 0D_NOT_integer
  logical(c_bool), optional :: zero  ! 0D_NOT_logical
  logical, target :: f_zero
  logical, pointer :: f_zero_ptr
  call c_f_pointer(ele, f_ele)
  call opt_logical_in(zero, f_zero, f_zero_ptr)
  call multipole_init(f_ele, who, f_zero_ptr)

end subroutine
subroutine fortran_multipole_kick (knl, tilt, n, ref_species, ele_orientation, coord, &
    pole_type, ref_orb_offset) bind(c)

  use bmad_struct, only: coord_struct
  real(c_double) :: knl  ! 0D_NOT_real
  real(c_double) :: tilt  ! 0D_NOT_real
  integer(c_int) :: n  ! 0D_NOT_integer
  integer(c_int) :: ref_species  ! 0D_NOT_integer
  integer(c_int) :: ele_orientation  ! 0D_NOT_integer
  type(c_ptr), value :: coord  ! 0D_NOT_type
  type(coord_struct), pointer :: f_coord
  integer(c_int), optional :: pole_type  ! 0D_NOT_integer
  logical(c_bool), optional :: ref_orb_offset  ! 0D_NOT_logical
  logical, target :: f_ref_orb_offset
  logical, pointer :: f_ref_orb_offset_ptr
  call c_f_pointer(coord, f_coord)
  call opt_logical_in(ref_orb_offset, f_ref_orb_offset, f_ref_orb_offset_ptr)
  call multipole_kick(knl, tilt, n, ref_species, ele_orientation, f_coord, pole_type, &
      f_ref_orb_offset_ptr)

end subroutine
subroutine fortran_multipole_kick_mat (knl, tilt, ref_species, ele, orbit, factor, mat6) &
    bind(c)

  use bmad_struct, only: coord_struct, ele_struct
  type(array_descriptor_t), intent(in) :: knl
  real(rp), pointer :: f_knl(:)
  real(c_double), pointer :: f_knl_ptr(:)
  type(array_descriptor_t), intent(in) :: tilt
  real(rp), pointer :: f_tilt(:)
  real(c_double), pointer :: f_tilt_ptr(:)
  integer(c_int) :: ref_species  ! 0D_NOT_integer
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  real(c_double) :: factor  ! 0D_NOT_real
  type(array_descriptor_t), intent(in) :: mat6
  real(rp) :: f_mat6(6,6)
  real(c_double), pointer :: f_mat6_ptr(:)
  !! general array (1D_NOT_real) in
  if (c_associated(knl%data_ptr)) then
    call c_f_pointer(knl%data_ptr, f_knl_ptr, [knl%dims(1)])
    f_knl(0:) => f_knl_ptr
  else
    f_knl => null()
  endif
  !! general array (1D_NOT_real) in
  if (c_associated(tilt%data_ptr)) then
    call c_f_pointer(tilt%data_ptr, f_tilt_ptr, [tilt%dims(1)])
    f_tilt(0:) => f_tilt_ptr
  else
    f_tilt => null()
  endif
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(orbit, f_orbit)
  !! general array (2D_NOT_real) out
  if (c_associated(mat6%data_ptr)) then
    call c_f_pointer(mat6%data_ptr, f_mat6_ptr, [product(mat6%dims(1:mat6%rank))])
    ! output-only
  else
    f_mat6_ptr => null()
  endif
  call multipole_kick_mat(f_knl(0:), f_tilt(0:), ref_species, f_ele, f_orbit, factor, f_mat6)

  ! out: f_mat6 2D_NOT_real
  if (c_associated(mat6%data_ptr)) f_mat6_ptr = mat2vec(f_mat6, product(mat6%dims(1:mat6%rank)))
end subroutine
subroutine fortran_multipole_kicks (knl, tilt, ele, orbit, pole_type, ref_orb_offset) bind(c)

  use bmad_struct, only: coord_struct, ele_struct
  type(array_descriptor_t), intent(in) :: knl
  real(rp), pointer :: f_knl(:)
  real(c_double), pointer :: f_knl_ptr(:)
  type(array_descriptor_t), intent(in) :: tilt
  real(rp), pointer :: f_tilt(:)
  real(c_double), pointer :: f_tilt_ptr(:)
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  integer(c_int), optional :: pole_type  ! 0D_NOT_integer
  logical(c_bool), optional :: ref_orb_offset  ! 0D_NOT_logical
  logical, target :: f_ref_orb_offset
  logical, pointer :: f_ref_orb_offset_ptr
  !! general array (1D_NOT_real) in
  if (c_associated(knl%data_ptr)) then
    call c_f_pointer(knl%data_ptr, f_knl_ptr, [knl%dims(1)])
    f_knl(0:) => f_knl_ptr
  else
    f_knl => null()
  endif
  !! general array (1D_NOT_real) in
  if (c_associated(tilt%data_ptr)) then
    call c_f_pointer(tilt%data_ptr, f_tilt_ptr, [tilt%dims(1)])
    f_tilt(0:) => f_tilt_ptr
  else
    f_tilt => null()
  endif
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(orbit, f_orbit)
  call opt_logical_in(ref_orb_offset, f_ref_orb_offset, f_ref_orb_offset_ptr)
  call multipole_kicks(f_knl(0:), f_tilt(0:), f_ele, f_orbit, pole_type, f_ref_orb_offset_ptr)

end subroutine
subroutine fortran_multipole_kt_to_ab (knl, knsl, tn, an, bn) bind(c)

  type(array_descriptor_t), intent(in) :: knl
  real(rp), pointer :: f_knl(:)
  real(c_double), pointer :: f_knl_ptr(:)
  type(array_descriptor_t), intent(in) :: knsl
  real(rp), pointer :: f_knsl(:)
  real(c_double), pointer :: f_knsl_ptr(:)
  type(array_descriptor_t), intent(in) :: tn
  real(rp), pointer :: f_tn(:)
  real(c_double), pointer :: f_tn_ptr(:)
  type(array_descriptor_t), intent(in) :: an
  real(rp), pointer :: f_an(:)
  real(c_double), pointer :: f_an_ptr(:)
  type(array_descriptor_t), intent(in) :: bn
  real(rp), pointer :: f_bn(:)
  real(c_double), pointer :: f_bn_ptr(:)
  !! general array (1D_NOT_real) in
  if (c_associated(knl%data_ptr)) then
    call c_f_pointer(knl%data_ptr, f_knl_ptr, [knl%dims(1)])
    f_knl(0:) => f_knl_ptr
  else
    f_knl => null()
  endif
  !! general array (1D_NOT_real) in
  if (c_associated(knsl%data_ptr)) then
    call c_f_pointer(knsl%data_ptr, f_knsl_ptr, [knsl%dims(1)])
    f_knsl(0:) => f_knsl_ptr
  else
    f_knsl => null()
  endif
  !! general array (1D_NOT_real) in
  if (c_associated(tn%data_ptr)) then
    call c_f_pointer(tn%data_ptr, f_tn_ptr, [tn%dims(1)])
    f_tn(0:) => f_tn_ptr
  else
    f_tn => null()
  endif
  !! general array (1D_NOT_real) inout
  if (c_associated(an%data_ptr)) then
    call c_f_pointer(an%data_ptr, f_an_ptr, [an%dims(1)])
    f_an(0:) => f_an_ptr
  else
    f_an => null()
  endif
  !! general array (1D_NOT_real) inout
  if (c_associated(bn%data_ptr)) then
    call c_f_pointer(bn%data_ptr, f_bn_ptr, [bn%dims(1)])
    f_bn(0:) => f_bn_ptr
  else
    f_bn => null()
  endif
  call multipole_kt_to_ab(f_knl(0:), f_knsl(0:), f_tn(0:), f_an(0:), f_bn(0:))

end subroutine
subroutine fortran_multipole_spin_tracking (ele, param, orbit) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  call c_f_pointer(orbit, f_orbit)
  call multipole_spin_tracking(f_ele, f_param, f_orbit)

end subroutine
subroutine fortran_mytan (y, x, arg) bind(c)

  real(c_double) :: y  ! 0D_NOT_real
  real(c_double) :: x  ! 0D_NOT_real
  real(c_double) :: arg  ! 0D_NOT_real
  arg = mytan(y, x)

end subroutine
subroutine fortran_n_attrib_string_max_len (max_len) bind(c)

  integer(c_int) :: max_len  ! 0D_NOT_integer
  max_len = n_attrib_string_max_len()

end subroutine
subroutine fortran_new_control (lat, ix_ele, ele_name) bind(c)

  use bmad_struct, only: lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  integer(c_int) :: ix_ele  ! 0D_NOT_integer
  character(kind=c_char), optional :: ele_name(*)
  character(len=4096), target :: f_ele_name
  character(len=4096), pointer :: f_ele_name_call_ptr
  call c_f_pointer(lat, f_lat)
  call opt_str_in(ele_name, f_ele_name, f_ele_name_call_ptr, .true.)
  call new_control(f_lat, ix_ele, f_ele_name_call_ptr)

end subroutine
subroutine fortran_nint_chk (re_val, int_val) bind(c)

  real(c_double) :: re_val  ! 0D_NOT_real
  integer(c_int) :: int_val  ! 0D_NOT_integer
  int_val = nint_chk(re_val)

end subroutine
subroutine fortran_normal_form_complex_taylors (one_turn_taylor, rf_on, F, L, A, A_inverse, &
    order) bind(c)

  use bmad_struct, only: complex_taylor_struct, taylor_struct
  type(array_descriptor_t), intent(in) :: one_turn_taylor
  type(taylor_struct), pointer :: f_one_turn_taylor(:)
  type(taylor_struct), pointer :: f_one_turn_taylor_ptr(:)
  logical(c_bool) :: rf_on  ! 0D_NOT_logical
  logical :: f_rf_on
  type(array_descriptor_t), intent(in) :: F
  type(complex_taylor_struct), pointer :: f_F(:)
  type(complex_taylor_struct), pointer :: f_F_ptr(:)
  type(array_descriptor_t), intent(in) :: L
  type(complex_taylor_struct), pointer :: f_L(:)
  type(complex_taylor_struct), pointer :: f_L_ptr(:)
  type(array_descriptor_t), intent(in) :: A
  type(taylor_struct), pointer :: f_A(:)
  type(taylor_struct), pointer :: f_A_ptr(:)
  type(array_descriptor_t), intent(in) :: A_inverse
  type(taylor_struct), pointer :: f_A_inverse(:)
  type(taylor_struct), pointer :: f_A_inverse_ptr(:)
  integer(c_int), optional :: order  ! 0D_NOT_integer
  !! type array (1D_NOT_type)
  if (c_associated(one_turn_taylor%data_ptr)) then
    call c_f_pointer(one_turn_taylor%data_ptr, f_one_turn_taylor_ptr, [one_turn_taylor%dims(1)])
    f_one_turn_taylor => f_one_turn_taylor_ptr
  else
    f_one_turn_taylor => null()
  endif
  f_rf_on = rf_on
  !! type array (1D_NOT_type)
  if (c_associated(F%data_ptr)) then
    call c_f_pointer(F%data_ptr, f_F_ptr, [F%dims(1)])
    f_F => f_F_ptr
  else
    f_F => null()
  endif
  !! type array (1D_NOT_type)
  if (c_associated(L%data_ptr)) then
    call c_f_pointer(L%data_ptr, f_L_ptr, [L%dims(1)])
    f_L => f_L_ptr
  else
    f_L => null()
  endif
  !! type array (1D_NOT_type)
  if (c_associated(A%data_ptr)) then
    call c_f_pointer(A%data_ptr, f_A_ptr, [A%dims(1)])
    f_A => f_A_ptr
  else
    f_A => null()
  endif
  !! type array (1D_NOT_type)
  if (c_associated(A_inverse%data_ptr)) then
    call c_f_pointer(A_inverse%data_ptr, f_A_inverse_ptr, [A_inverse%dims(1)])
    f_A_inverse => f_A_inverse_ptr
  else
    f_A_inverse => null()
  endif
  call normal_form_complex_taylors(f_one_turn_taylor, f_rf_on, f_F, f_L, f_A, f_A_inverse, &
      order)

end subroutine
subroutine fortran_normal_form_taylors (one_turn_taylor, rf_on, dhdj, A, A_inverse) bind(c)

  use bmad_struct, only: taylor_struct
  type(array_descriptor_t), intent(in) :: one_turn_taylor
  type(taylor_struct), pointer :: f_one_turn_taylor(:)
  type(taylor_struct), pointer :: f_one_turn_taylor_ptr(:)
  logical(c_bool) :: rf_on  ! 0D_NOT_logical
  logical :: f_rf_on
  type(array_descriptor_t), intent(in) :: dhdj
  type(taylor_struct), pointer :: f_dhdj(:)
  type(taylor_struct), pointer :: f_dhdj_ptr(:)
  type(array_descriptor_t), intent(in) :: A
  type(taylor_struct), pointer :: f_A(:)
  type(taylor_struct), pointer :: f_A_ptr(:)
  type(array_descriptor_t), intent(in) :: A_inverse
  type(taylor_struct), pointer :: f_A_inverse(:)
  type(taylor_struct), pointer :: f_A_inverse_ptr(:)
  !! type array (1D_NOT_type)
  if (c_associated(one_turn_taylor%data_ptr)) then
    call c_f_pointer(one_turn_taylor%data_ptr, f_one_turn_taylor_ptr, [one_turn_taylor%dims(1)])
    f_one_turn_taylor => f_one_turn_taylor_ptr
  else
    f_one_turn_taylor => null()
  endif
  f_rf_on = rf_on
  !! type array (1D_NOT_type)
  if (c_associated(dhdj%data_ptr)) then
    call c_f_pointer(dhdj%data_ptr, f_dhdj_ptr, [dhdj%dims(1)])
    f_dhdj => f_dhdj_ptr
  else
    f_dhdj => null()
  endif
  !! type array (1D_NOT_type)
  if (c_associated(A%data_ptr)) then
    call c_f_pointer(A%data_ptr, f_A_ptr, [A%dims(1)])
    f_A => f_A_ptr
  else
    f_A => null()
  endif
  !! type array (1D_NOT_type)
  if (c_associated(A_inverse%data_ptr)) then
    call c_f_pointer(A_inverse%data_ptr, f_A_inverse_ptr, [A_inverse%dims(1)])
    f_A_inverse => f_A_inverse_ptr
  else
    f_A_inverse => null()
  endif
  call normal_form_taylors(f_one_turn_taylor, f_rf_on, f_dhdj, f_A, f_A_inverse)

  ! out: f_dhdj 1D_NOT_type
  ! TODO may require output conversion? 1D_NOT_type
  ! out: f_A 1D_NOT_type
  ! TODO may require output conversion? 1D_NOT_type
  ! out: f_A_inverse 1D_NOT_type
  ! TODO may require output conversion? 1D_NOT_type
end subroutine
subroutine fortran_normal_mode3_calc (t6, tune, B, HV, above_transition, abz_tunes) bind(c)

  type(array_descriptor_t), intent(in) :: t6
  real(rp) :: f_t6(6,6)
  real(c_double), pointer :: f_t6_ptr(:)
  type(array_descriptor_t), intent(in) :: tune
  real(rp) :: f_tune(3)
  real(c_double), pointer :: f_tune_ptr(:)
  type(array_descriptor_t), intent(in) :: B
  real(rp) :: f_B(6,6)
  real(c_double), pointer :: f_B_ptr(:)
  type(array_descriptor_t), intent(in) :: HV
  real(rp) :: f_HV(6,6)
  real(c_double), pointer :: f_HV_ptr(:)
  logical(c_bool), optional :: above_transition  ! 0D_NOT_logical
  logical, target :: f_above_transition
  logical, pointer :: f_above_transition_ptr
  type(array_descriptor_t), intent(in) :: abz_tunes
  real(rp) :: f_abz_tunes(3)
  real(c_double), pointer :: f_abz_tunes_ptr(:)
  !! general array (2D_NOT_real) inout
  if (c_associated(t6%data_ptr)) then
    call c_f_pointer(t6%data_ptr, f_t6_ptr, [product(t6%dims(1:t6%rank))])
    call vec2mat(f_t6_ptr, f_t6)
  else
    f_t6_ptr => null()
  endif
  !! general array (1D_NOT_real) out
  if (c_associated(tune%data_ptr)) then
    call c_f_pointer(tune%data_ptr, f_tune_ptr, [tune%dims(1)])
    ! output-only
  else
    f_tune_ptr => null()
  endif
  !! general array (2D_NOT_real) out
  if (c_associated(B%data_ptr)) then
    call c_f_pointer(B%data_ptr, f_B_ptr, [product(B%dims(1:B%rank))])
    ! output-only
  else
    f_B_ptr => null()
  endif
  !! general array (2D_NOT_real) out
  if (c_associated(HV%data_ptr)) then
    call c_f_pointer(HV%data_ptr, f_HV_ptr, [product(HV%dims(1:HV%rank))])
    ! output-only
  else
    f_HV_ptr => null()
  endif
  call opt_logical_in(above_transition, f_above_transition, f_above_transition_ptr)
  !! general array (1D_NOT_real) in
  if (c_associated(abz_tunes%data_ptr)) then
    call c_f_pointer(abz_tunes%data_ptr, f_abz_tunes_ptr, [abz_tunes%dims(1)])
    f_abz_tunes = f_abz_tunes_ptr(:)
  else
    f_abz_tunes_ptr => null()
  endif
  call normal_mode3_calc(f_t6, f_tune, f_B, f_HV, f_above_transition_ptr, f_abz_tunes)

  ! out: f_tune 1D_NOT_real
  if (c_associated(tune%data_ptr)) then
    call c_f_pointer(tune%data_ptr, f_tune_ptr, [tune%dims(1)])
    f_tune_ptr = f_tune(:)
  endif
  ! out: f_B 2D_NOT_real
  if (c_associated(B%data_ptr)) f_B_ptr = mat2vec(f_B, product(B%dims(1:B%rank)))
  ! out: f_HV 2D_NOT_real
  if (c_associated(HV%data_ptr)) f_HV_ptr = mat2vec(f_HV, product(HV%dims(1:HV%rank)))
end subroutine
subroutine fortran_normal_mode_dispersion (ele, reverse) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  logical(c_bool), optional :: reverse  ! 0D_NOT_logical
  logical, target :: f_reverse
  logical, pointer :: f_reverse_ptr
  call c_f_pointer(ele, f_ele)
  call opt_logical_in(reverse, f_reverse, f_reverse_ptr)
  call normal_mode_dispersion(f_ele, f_reverse_ptr)

end subroutine
subroutine fortran_normalize_evecs (evec, err_flag) bind(c)

  type(array_descriptor_t), intent(in) :: evec
  complex(rp) :: f_evec(6,6)
  complex(c_double_complex), pointer :: f_evec_ptr(:)
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  !! general array (2D_NOT_complex) inout
  if (c_associated(evec%data_ptr)) then
    call c_f_pointer(evec%data_ptr, f_evec_ptr, [product(evec%dims(1:evec%rank))])
    call vec2mat(f_evec_ptr, f_evec)
  else
    f_evec_ptr => null()
  endif
  call normalize_evecs(f_evec, f_err_flag)

  err_flag = f_err_flag
end subroutine
subroutine fortran_num_field_eles (ele, n_field_ele) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  integer(c_int) :: n_field_ele  ! 0D_NOT_integer
  call c_f_pointer(ele, f_ele)
  n_field_ele = num_field_eles(f_ele)

end subroutine
subroutine fortran_num_lords (slave, lord_type, num) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: slave  ! 0D_NOT_type
  type(ele_struct), pointer :: f_slave
  integer(c_int) :: lord_type  ! 0D_NOT_integer
  integer(c_int) :: num  ! 0D_NOT_integer
  call c_f_pointer(slave, f_slave)
  num = num_lords(f_slave, lord_type)

end subroutine
subroutine fortran_odeint_bmad (orbit, ele, param, s1_body, s2_body, err_flag, track, mat6, &
    make_matrix) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct, track_struct
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  real(c_double) :: s1_body  ! 0D_NOT_real
  real(c_double) :: s2_body  ! 0D_NOT_real
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  type(c_ptr), value :: track  ! 0D_NOT_type
  type(track_struct), pointer :: f_track
  type(array_descriptor_t), intent(in) :: mat6
  real(rp) :: f_mat6(6,6)
  real(c_double), pointer :: f_mat6_ptr(:)
  logical(c_bool), optional :: make_matrix  ! 0D_NOT_logical
  logical, target :: f_make_matrix
  logical, pointer :: f_make_matrix_ptr
  call c_f_pointer(orbit, f_orbit)
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  nullify(f_track)
  if (c_associated(track))   call c_f_pointer(track, f_track)
  !! general array (2D_NOT_real) inout
  if (c_associated(mat6%data_ptr)) then
    call c_f_pointer(mat6%data_ptr, f_mat6_ptr, [product(mat6%dims(1:mat6%rank))])
    call vec2mat(f_mat6_ptr, f_mat6)
  else
    f_mat6_ptr => null()
  endif
  call opt_logical_in(make_matrix, f_make_matrix, f_make_matrix_ptr)
  call odeint_bmad(f_orbit, f_ele, f_param, s1_body, s2_body, f_err_flag, f_track, f_mat6, &
      f_make_matrix_ptr)

  err_flag = f_err_flag
end subroutine
subroutine fortran_odeint_bmad_time (orb, ele, param, t_dir, rf_time, err_flag, track, t_end, &
    dt_step, extra_field) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, em_field_struct, lat_param_struct, track_struct
  type(c_ptr), value :: orb  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orb
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  integer(c_int) :: t_dir  ! 0D_NOT_integer
  real(c_double) :: rf_time  ! 0D_NOT_real
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  type(c_ptr), value :: track  ! 0D_NOT_type
  type(track_struct), pointer :: f_track
  real(c_double), optional :: t_end  ! 0D_NOT_real
  real(c_double) :: dt_step  ! 0D_NOT_real
  type(c_ptr), value :: extra_field  ! 0D_NOT_type
  type(em_field_struct), pointer :: f_extra_field
  call c_f_pointer(orb, f_orb)
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  nullify(f_track)
  if (c_associated(track))   call c_f_pointer(track, f_track)
  nullify(f_extra_field)
  if (c_associated(extra_field))   call c_f_pointer(extra_field, f_extra_field)
  call odeint_bmad_time(f_orb, f_ele, f_param, t_dir, rf_time, f_err_flag, f_track, t_end, &
      dt_step, f_extra_field)

  err_flag = f_err_flag
end subroutine
subroutine fortran_offset_particle (ele, set, orbit, set_tilt, set_hvkicks, drift_to_edge, &
    s_pos, s_out, set_spin, mat6, make_matrix, spin_qrot, time) bind(c)

  use bmad_struct, only: coord_struct, ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  logical(c_bool) :: set  ! 0D_NOT_logical
  logical :: f_set
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  logical(c_bool), optional :: set_tilt  ! 0D_NOT_logical
  logical, target :: f_set_tilt
  logical, pointer :: f_set_tilt_ptr
  logical(c_bool), optional :: set_hvkicks  ! 0D_NOT_logical
  logical, target :: f_set_hvkicks
  logical, pointer :: f_set_hvkicks_ptr
  integer(c_int), optional :: drift_to_edge  ! 0D_NOT_integer
  real(c_double), optional :: s_pos  ! 0D_NOT_real
  real(c_double) :: s_out  ! 0D_NOT_real
  logical(c_bool), optional :: set_spin  ! 0D_NOT_logical
  logical, target :: f_set_spin
  logical, pointer :: f_set_spin_ptr
  type(array_descriptor_t), intent(in) :: mat6
  real(rp) :: f_mat6(6,6)
  real(c_double), pointer :: f_mat6_ptr(:)
  logical(c_bool), optional :: make_matrix  ! 0D_NOT_logical
  logical, target :: f_make_matrix
  logical, pointer :: f_make_matrix_ptr
  type(array_descriptor_t), intent(in) :: spin_qrot
  real(rp) :: f_spin_qrot(0:3)
  real(c_double), pointer :: f_spin_qrot_ptr(:)
  real(c_double), optional :: time  ! 0D_NOT_real
  call c_f_pointer(ele, f_ele)
  f_set = set
  call c_f_pointer(orbit, f_orbit)
  call opt_logical_in(set_tilt, f_set_tilt, f_set_tilt_ptr)
  call opt_logical_in(set_hvkicks, f_set_hvkicks, f_set_hvkicks_ptr)
  call opt_logical_in(set_spin, f_set_spin, f_set_spin_ptr)
  !! general array (2D_NOT_real) inout
  if (c_associated(mat6%data_ptr)) then
    call c_f_pointer(mat6%data_ptr, f_mat6_ptr, [product(mat6%dims(1:mat6%rank))])
    call vec2mat(f_mat6_ptr, f_mat6)
  else
    f_mat6_ptr => null()
  endif
  call opt_logical_in(make_matrix, f_make_matrix, f_make_matrix_ptr)
  !! general array (1D_NOT_real) out
  if (c_associated(spin_qrot%data_ptr)) then
    call c_f_pointer(spin_qrot%data_ptr, f_spin_qrot_ptr, [spin_qrot%dims(1)])
    ! output-only
  else
    f_spin_qrot_ptr => null()
  endif
  call offset_particle(f_ele, f_set, f_orbit, f_set_tilt_ptr, f_set_hvkicks_ptr, drift_to_edge, &
      s_pos, s_out, f_set_spin_ptr, f_mat6, f_make_matrix_ptr, f_spin_qrot, time)

  ! out: f_spin_qrot 1D_NOT_real
  if (c_associated(spin_qrot%data_ptr)) then
    call c_f_pointer(spin_qrot%data_ptr, f_spin_qrot_ptr, [spin_qrot%dims(1)])
    f_spin_qrot_ptr = f_spin_qrot(:)
  endif
end subroutine
subroutine fortran_offset_photon (ele, orbit, set, offset_position_only, rot_mat) bind(c)

  use bmad_struct, only: coord_struct, ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  logical(c_bool) :: set  ! 0D_NOT_logical
  logical :: f_set
  logical(c_bool), optional :: offset_position_only  ! 0D_NOT_logical
  logical, target :: f_offset_position_only
  logical, pointer :: f_offset_position_only_ptr
  type(array_descriptor_t), intent(in) :: rot_mat
  real(rp) :: f_rot_mat(3,3)
  real(c_double), pointer :: f_rot_mat_ptr(:)
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(orbit, f_orbit)
  f_set = set
  call opt_logical_in(offset_position_only, f_offset_position_only, f_offset_position_only_ptr)
  !! general array (2D_NOT_real) in
  if (c_associated(rot_mat%data_ptr)) then
    call c_f_pointer(rot_mat%data_ptr, f_rot_mat_ptr, [product(rot_mat%dims(1:rot_mat%rank))])
    call vec2mat(f_rot_mat_ptr, f_rot_mat)
  else
    f_rot_mat_ptr => null()
  endif
  call offset_photon(f_ele, f_orbit, f_set, f_offset_position_only_ptr, f_rot_mat)

end subroutine
subroutine fortran_one_turn_mat_at_ele (ele, phi_a, phi_b, mat4) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  real(c_double) :: phi_a  ! 0D_NOT_real
  real(c_double) :: phi_b  ! 0D_NOT_real
  type(array_descriptor_t), intent(in) :: mat4
  real(rp) :: f_mat4(4,4)
  real(c_double), pointer :: f_mat4_ptr(:)
  call c_f_pointer(ele, f_ele)
  !! general array (2D_NOT_real) out
  if (c_associated(mat4%data_ptr)) then
    call c_f_pointer(mat4%data_ptr, f_mat4_ptr, [product(mat4%dims(1:mat4%rank))])
    ! output-only
  else
    f_mat4_ptr => null()
  endif
  call one_turn_mat_at_ele(f_ele, phi_a, phi_b, f_mat4)

  ! out: f_mat4 2D_NOT_real
  if (c_associated(mat4%data_ptr)) f_mat4_ptr = mat2vec(f_mat4, product(mat4%dims(1:mat4%rank)))
end subroutine
subroutine fortran_open_binary_file (file_name, action, iu, r_name, iver, is_ok) bind(c)

  character(kind=c_char) :: file_name(*)
  character(len=4096), target :: f_file_name
  character(kind=c_char) :: action(*)
  character(len=4096), target :: f_action
  integer(c_int) :: iu  ! 0D_NOT_integer
  character(kind=c_char) :: r_name(*)
  character(len=4096), target :: f_r_name
  integer(c_int) :: iver  ! 0D_NOT_integer
  logical(c_bool) :: is_ok  ! 0D_NOT_logical
  call to_f_str(file_name, f_file_name)
  call to_f_str(action, f_action)
  call to_f_str(r_name, f_r_name)
  is_ok = open_binary_file(f_file_name, f_action, iu, f_r_name, iver)

end subroutine
subroutine fortran_orbit_amplitude_calc (ele, orb, amp_a, amp_b, amp_na, amp_nb) bind(c)

  use bmad_struct, only: coord_struct, ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: orb  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orb
  real(c_double) :: amp_a  ! 0D_NOT_real
  real(c_double) :: amp_b  ! 0D_NOT_real
  real(c_double) :: amp_na  ! 0D_NOT_real
  real(c_double) :: amp_nb  ! 0D_NOT_real
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(orb, f_orb)
  call orbit_amplitude_calc(f_ele, f_orb, amp_a, amp_b, amp_na, amp_nb)

end subroutine
subroutine fortran_orbit_reference_energy_correction (orbit, p0c_new, mat6, make_matrix) &
    bind(c)

  use bmad_struct, only: coord_struct
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  real(c_double) :: p0c_new  ! 0D_NOT_real
  type(array_descriptor_t), intent(in) :: mat6
  real(rp) :: f_mat6(6,6)
  real(c_double), pointer :: f_mat6_ptr(:)
  logical(c_bool), optional :: make_matrix  ! 0D_NOT_logical
  logical, target :: f_make_matrix
  logical, pointer :: f_make_matrix_ptr
  call c_f_pointer(orbit, f_orbit)
  !! general array (2D_NOT_real) inout
  if (c_associated(mat6%data_ptr)) then
    call c_f_pointer(mat6%data_ptr, f_mat6_ptr, [product(mat6%dims(1:mat6%rank))])
    call vec2mat(f_mat6_ptr, f_mat6)
  else
    f_mat6_ptr => null()
  endif
  call opt_logical_in(make_matrix, f_make_matrix, f_make_matrix_ptr)
  call orbit_reference_energy_correction(f_orbit, p0c_new, f_mat6, f_make_matrix_ptr)

end subroutine
subroutine fortran_orbit_to_floor_phase_space (orbit, ele, floor_phase_space) bind(c)

  use bmad_struct, only: coord_struct, ele_struct
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(array_descriptor_t), intent(in) :: floor_phase_space
  real(rp) :: f_floor_phase_space(6)
  real(c_double), pointer :: f_floor_phase_space_ptr(:)
  call c_f_pointer(orbit, f_orbit)
  call c_f_pointer(ele, f_ele)
  !! general array (1D_NOT_real) out
  if (c_associated(floor_phase_space%data_ptr)) then
    call c_f_pointer(floor_phase_space%data_ptr, f_floor_phase_space_ptr, [floor_phase_space%dims(1)])
    ! output-only
  else
    f_floor_phase_space_ptr => null()
  endif
  f_floor_phase_space = orbit_to_floor_phase_space(f_orbit, f_ele)

  ! out: f_floor_phase_space 1D_NOT_real
  if (c_associated(floor_phase_space%data_ptr)) then
    call c_f_pointer(floor_phase_space%data_ptr, f_floor_phase_space_ptr, [floor_phase_space%dims(1)])
    f_floor_phase_space_ptr = f_floor_phase_space(:)
  endif
end subroutine
subroutine fortran_orbit_to_local_curvilinear (orbit, ele, z_direction, relative_to, &
    local_position) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, floor_position_struct
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  integer(c_int), optional :: z_direction  ! 0D_NOT_integer
  integer(c_int), optional :: relative_to  ! 0D_NOT_integer
  type(c_ptr), value :: local_position  ! 0D_NOT_type
  type(floor_position_struct), pointer :: f_local_position
  call c_f_pointer(orbit, f_orbit)
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(local_position, f_local_position)
  f_local_position = orbit_to_local_curvilinear(f_orbit, f_ele, z_direction, relative_to)

end subroutine
subroutine fortran_orbit_too_large (orbit, param, check_momentum, is_too_large) bind(c)

  use bmad_struct, only: coord_struct, lat_param_struct
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  logical(c_bool), optional :: check_momentum  ! 0D_NOT_logical
  logical, target :: f_check_momentum
  logical, pointer :: f_check_momentum_ptr
  logical(c_bool) :: is_too_large  ! 0D_NOT_logical
  call c_f_pointer(orbit, f_orbit)
  nullify(f_param)
  if (c_associated(param))   call c_f_pointer(param, f_param)
  call opt_logical_in(check_momentum, f_check_momentum, f_check_momentum_ptr)
  is_too_large = orbit_too_large(f_orbit, f_param, f_check_momentum_ptr)

end subroutine
subroutine fortran_order_evecs_by_n_similarity (evec, eval, mat_tunes, Nmat, err_flag) bind(c)

  type(array_descriptor_t), intent(in) :: evec
  complex(rp) :: f_evec(6,6)
  complex(c_double_complex), pointer :: f_evec_ptr(:)
  type(array_descriptor_t), intent(in) :: eval
  complex(rp) :: f_eval(6)
  complex(c_double_complex), pointer :: f_eval_ptr(:)
  type(array_descriptor_t), intent(in) :: mat_tunes
  real(rp) :: f_mat_tunes(3)
  real(c_double), pointer :: f_mat_tunes_ptr(:)
  type(array_descriptor_t), intent(in) :: Nmat
  real(rp) :: f_Nmat(6,6)
  real(c_double), pointer :: f_Nmat_ptr(:)
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  !! general array (2D_NOT_complex) out
  if (c_associated(evec%data_ptr)) then
    call c_f_pointer(evec%data_ptr, f_evec_ptr, [product(evec%dims(1:evec%rank))])
    ! output-only
  else
    f_evec_ptr => null()
  endif
  !! general array (1D_NOT_complex) inout
  if (c_associated(eval%data_ptr)) then
    call c_f_pointer(eval%data_ptr, f_eval_ptr, [eval%dims(1)])
    f_eval = f_eval_ptr(:)
  else
    f_eval_ptr => null()
  endif
  !! general array (1D_NOT_real) inout
  if (c_associated(mat_tunes%data_ptr)) then
    call c_f_pointer(mat_tunes%data_ptr, f_mat_tunes_ptr, [mat_tunes%dims(1)])
    f_mat_tunes = f_mat_tunes_ptr(:)
  else
    f_mat_tunes_ptr => null()
  endif
  !! general array (2D_NOT_real) in
  if (c_associated(Nmat%data_ptr)) then
    call c_f_pointer(Nmat%data_ptr, f_Nmat_ptr, [product(Nmat%dims(1:Nmat%rank))])
    call vec2mat(f_Nmat_ptr, f_Nmat)
  else
    f_Nmat_ptr => null()
  endif
  call order_evecs_by_n_similarity(f_evec, f_eval, f_mat_tunes, f_Nmat, f_err_flag)

  ! out: f_evec 2D_NOT_complex
  if (c_associated(evec%data_ptr)) f_evec_ptr = mat2vec(f_evec, product(evec%dims(1:evec%rank)))
  err_flag = f_err_flag
end subroutine
subroutine fortran_order_evecs_by_plane_dominance (evec, eval, mat_tunes) bind(c)

  type(array_descriptor_t), intent(in) :: evec
  complex(rp) :: f_evec(6,6)
  complex(c_double_complex), pointer :: f_evec_ptr(:)
  type(array_descriptor_t), intent(in) :: eval
  complex(rp) :: f_eval(6)
  complex(c_double_complex), pointer :: f_eval_ptr(:)
  type(array_descriptor_t), intent(in) :: mat_tunes
  real(rp) :: f_mat_tunes(3)
  real(c_double), pointer :: f_mat_tunes_ptr(:)
  !! general array (2D_NOT_complex) inout
  if (c_associated(evec%data_ptr)) then
    call c_f_pointer(evec%data_ptr, f_evec_ptr, [product(evec%dims(1:evec%rank))])
    call vec2mat(f_evec_ptr, f_evec)
  else
    f_evec_ptr => null()
  endif
  !! general array (1D_NOT_complex) inout
  if (c_associated(eval%data_ptr)) then
    call c_f_pointer(eval%data_ptr, f_eval_ptr, [eval%dims(1)])
    f_eval = f_eval_ptr(:)
  else
    f_eval_ptr => null()
  endif
  !! general array (1D_NOT_real) inout
  if (c_associated(mat_tunes%data_ptr)) then
    call c_f_pointer(mat_tunes%data_ptr, f_mat_tunes_ptr, [mat_tunes%dims(1)])
    f_mat_tunes = f_mat_tunes_ptr(:)
  else
    f_mat_tunes_ptr => null()
  endif
  call order_evecs_by_plane_dominance(f_evec, f_eval, f_mat_tunes)

end subroutine
subroutine fortran_order_evecs_by_tune (evec, eval, mat_tunes, abz_tunes, err_flag) bind(c)

  type(array_descriptor_t), intent(in) :: evec
  complex(rp) :: f_evec(6,6)
  complex(c_double_complex), pointer :: f_evec_ptr(:)
  type(array_descriptor_t), intent(in) :: eval
  complex(rp) :: f_eval(6)
  complex(c_double_complex), pointer :: f_eval_ptr(:)
  type(array_descriptor_t), intent(in) :: mat_tunes
  real(rp) :: f_mat_tunes(3)
  real(c_double), pointer :: f_mat_tunes_ptr(:)
  type(array_descriptor_t), intent(in) :: abz_tunes
  real(rp) :: f_abz_tunes(3)
  real(c_double), pointer :: f_abz_tunes_ptr(:)
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  !! general array (2D_NOT_complex) inout
  if (c_associated(evec%data_ptr)) then
    call c_f_pointer(evec%data_ptr, f_evec_ptr, [product(evec%dims(1:evec%rank))])
    call vec2mat(f_evec_ptr, f_evec)
  else
    f_evec_ptr => null()
  endif
  !! general array (1D_NOT_complex) inout
  if (c_associated(eval%data_ptr)) then
    call c_f_pointer(eval%data_ptr, f_eval_ptr, [eval%dims(1)])
    f_eval = f_eval_ptr(:)
  else
    f_eval_ptr => null()
  endif
  !! general array (1D_NOT_real) in
  if (c_associated(mat_tunes%data_ptr)) then
    call c_f_pointer(mat_tunes%data_ptr, f_mat_tunes_ptr, [mat_tunes%dims(1)])
    f_mat_tunes = f_mat_tunes_ptr(:)
  else
    f_mat_tunes_ptr => null()
  endif
  !! general array (1D_NOT_real) in
  if (c_associated(abz_tunes%data_ptr)) then
    call c_f_pointer(abz_tunes%data_ptr, f_abz_tunes_ptr, [abz_tunes%dims(1)])
    f_abz_tunes = f_abz_tunes_ptr(:)
  else
    f_abz_tunes_ptr => null()
  endif
  call order_evecs_by_tune(f_evec, f_eval, f_mat_tunes, f_abz_tunes, f_err_flag)

  err_flag = f_err_flag
end subroutine
subroutine fortran_order_particles_in_z (bunch) bind(c)

  use bmad_struct, only: bunch_struct
  type(c_ptr), value :: bunch  ! 0D_NOT_type
  type(bunch_struct), pointer :: f_bunch
  call c_f_pointer(bunch, f_bunch)
  call order_particles_in_z(f_bunch)

end subroutine
subroutine fortran_order_super_lord_slaves (lat, ix_lord) bind(c)

  use bmad_struct, only: lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  integer(c_int) :: ix_lord  ! 0D_NOT_integer
  call c_f_pointer(lat, f_lat)
  call order_super_lord_slaves(f_lat, ix_lord)

end subroutine
subroutine fortran_osc_alloc_freespace_array (nlo, nhi, npad) bind(c)

  type(array_descriptor_t), intent(in) :: nlo
  integer :: f_nlo(3)
  integer(c_int), pointer :: f_nlo_ptr(:)
  type(array_descriptor_t), intent(in) :: nhi
  integer :: f_nhi(3)
  integer(c_int), pointer :: f_nhi_ptr(:)
  type(array_descriptor_t), intent(in) :: npad
  integer :: f_npad(3)
  integer(c_int), pointer :: f_npad_ptr(:)
  !! general array (1D_NOT_integer) in
  if (c_associated(nlo%data_ptr)) then
    call c_f_pointer(nlo%data_ptr, f_nlo_ptr, [nlo%dims(1)])
    f_nlo = f_nlo_ptr(:)
  else
    f_nlo_ptr => null()
  endif
  !! general array (1D_NOT_integer) in
  if (c_associated(nhi%data_ptr)) then
    call c_f_pointer(nhi%data_ptr, f_nhi_ptr, [nhi%dims(1)])
    f_nhi = f_nhi_ptr(:)
  else
    f_nhi_ptr => null()
  endif
  !! general array (1D_NOT_integer) in
  if (c_associated(npad%data_ptr)) then
    call c_f_pointer(npad%data_ptr, f_npad_ptr, [npad%dims(1)])
    f_npad = f_npad_ptr(:)
  else
    f_npad_ptr => null()
  endif
  call osc_alloc_freespace_array(f_nlo, f_nhi, f_npad)

end subroutine
subroutine fortran_osc_alloc_image_array (nlo, nhi, npad) bind(c)

  type(array_descriptor_t), intent(in) :: nlo
  integer :: f_nlo(3)
  integer(c_int), pointer :: f_nlo_ptr(:)
  type(array_descriptor_t), intent(in) :: nhi
  integer :: f_nhi(3)
  integer(c_int), pointer :: f_nhi_ptr(:)
  type(array_descriptor_t), intent(in) :: npad
  integer :: f_npad(3)
  integer(c_int), pointer :: f_npad_ptr(:)
  !! general array (1D_NOT_integer) in
  if (c_associated(nlo%data_ptr)) then
    call c_f_pointer(nlo%data_ptr, f_nlo_ptr, [nlo%dims(1)])
    f_nlo = f_nlo_ptr(:)
  else
    f_nlo_ptr => null()
  endif
  !! general array (1D_NOT_integer) in
  if (c_associated(nhi%data_ptr)) then
    call c_f_pointer(nhi%data_ptr, f_nhi_ptr, [nhi%dims(1)])
    f_nhi = f_nhi_ptr(:)
  else
    f_nhi_ptr => null()
  endif
  !! general array (1D_NOT_integer) in
  if (c_associated(npad%data_ptr)) then
    call c_f_pointer(npad%data_ptr, f_npad_ptr, [npad%dims(1)])
    f_npad = f_npad_ptr(:)
  else
    f_npad_ptr => null()
  endif
  call osc_alloc_image_array(f_nlo, f_nhi, f_npad)

end subroutine
subroutine fortran_osc_alloc_rectpipe_arrays (nlo, nhi, npad) bind(c)

  type(array_descriptor_t), intent(in) :: nlo
  integer :: f_nlo(3)
  integer(c_int), pointer :: f_nlo_ptr(:)
  type(array_descriptor_t), intent(in) :: nhi
  integer :: f_nhi(3)
  integer(c_int), pointer :: f_nhi_ptr(:)
  type(array_descriptor_t), intent(in) :: npad
  integer :: f_npad(3)
  integer(c_int), pointer :: f_npad_ptr(:)
  !! general array (1D_NOT_integer) in
  if (c_associated(nlo%data_ptr)) then
    call c_f_pointer(nlo%data_ptr, f_nlo_ptr, [nlo%dims(1)])
    f_nlo = f_nlo_ptr(:)
  else
    f_nlo_ptr => null()
  endif
  !! general array (1D_NOT_integer) in
  if (c_associated(nhi%data_ptr)) then
    call c_f_pointer(nhi%data_ptr, f_nhi_ptr, [nhi%dims(1)])
    f_nhi = f_nhi_ptr(:)
  else
    f_nhi_ptr => null()
  endif
  !! general array (1D_NOT_integer) in
  if (c_associated(npad%data_ptr)) then
    call c_f_pointer(npad%data_ptr, f_npad_ptr, [npad%dims(1)])
    f_npad = f_npad_ptr(:)
  else
    f_npad_ptr => null()
  endif
  call osc_alloc_rectpipe_arrays(f_nlo, f_nhi, f_npad)

end subroutine
subroutine fortran_osc_getgrnpipe (gam, a, b, delta, umin, npad) bind(c)

  real(c_double) :: gam  ! 0D_NOT_real
  real(c_double) :: a  ! 0D_NOT_real
  real(c_double) :: b  ! 0D_NOT_real
  type(array_descriptor_t), intent(in) :: delta
  real(dp) :: f_delta(3)
  real(c_double), pointer :: f_delta_ptr(:)
  type(array_descriptor_t), intent(in) :: umin
  real(dp) :: f_umin(3)
  real(c_double), pointer :: f_umin_ptr(:)
  type(array_descriptor_t), intent(in) :: npad
  integer :: f_npad(3)
  integer(c_int), pointer :: f_npad_ptr(:)
  !! general array (1D_NOT_real) inout
  if (c_associated(delta%data_ptr)) then
    call c_f_pointer(delta%data_ptr, f_delta_ptr, [delta%dims(1)])
    f_delta = f_delta_ptr(:)
  else
    f_delta_ptr => null()
  endif
  !! general array (1D_NOT_real) inout
  if (c_associated(umin%data_ptr)) then
    call c_f_pointer(umin%data_ptr, f_umin_ptr, [umin%dims(1)])
    f_umin = f_umin_ptr(:)
  else
    f_umin_ptr => null()
  endif
  !! general array (1D_NOT_integer) inout
  if (c_associated(npad%data_ptr)) then
    call c_f_pointer(npad%data_ptr, f_npad_ptr, [npad%dims(1)])
    f_npad = f_npad_ptr(:)
  else
    f_npad_ptr => null()
  endif
  call osc_getgrnpipe(gam, a, b, f_delta, f_umin, f_npad)

end subroutine
subroutine fortran_osc_read_rectpipe_grn () bind(c)

  call osc_read_rectpipe_grn()

end subroutine
subroutine fortran_osc_write_rectpipe_grn (apipe, bpipe, delta, umin, umax, nlo, nhi, gamma) &
    bind(c)

  real(c_double) :: apipe  ! 0D_NOT_real
  real(c_double) :: bpipe  ! 0D_NOT_real
  type(array_descriptor_t), intent(in) :: delta
  real(dp) :: f_delta(3)
  real(c_double), pointer :: f_delta_ptr(:)
  type(array_descriptor_t), intent(in) :: umin
  real(dp) :: f_umin(3)
  real(c_double), pointer :: f_umin_ptr(:)
  type(array_descriptor_t), intent(in) :: umax
  real(dp) :: f_umax(3)
  real(c_double), pointer :: f_umax_ptr(:)
  type(array_descriptor_t), intent(in) :: nlo
  integer :: f_nlo(3)
  integer(c_int), pointer :: f_nlo_ptr(:)
  type(array_descriptor_t), intent(in) :: nhi
  integer :: f_nhi(3)
  integer(c_int), pointer :: f_nhi_ptr(:)
  real(c_double) :: gamma  ! 0D_NOT_real
  !! general array (1D_NOT_real) inout
  if (c_associated(delta%data_ptr)) then
    call c_f_pointer(delta%data_ptr, f_delta_ptr, [delta%dims(1)])
    f_delta = f_delta_ptr(:)
  else
    f_delta_ptr => null()
  endif
  !! general array (1D_NOT_real) inout
  if (c_associated(umin%data_ptr)) then
    call c_f_pointer(umin%data_ptr, f_umin_ptr, [umin%dims(1)])
    f_umin = f_umin_ptr(:)
  else
    f_umin_ptr => null()
  endif
  !! general array (1D_NOT_real) inout
  if (c_associated(umax%data_ptr)) then
    call c_f_pointer(umax%data_ptr, f_umax_ptr, [umax%dims(1)])
    f_umax = f_umax_ptr(:)
  else
    f_umax_ptr => null()
  endif
  !! general array (1D_NOT_integer) inout
  if (c_associated(nlo%data_ptr)) then
    call c_f_pointer(nlo%data_ptr, f_nlo_ptr, [nlo%dims(1)])
    f_nlo = f_nlo_ptr(:)
  else
    f_nlo_ptr => null()
  endif
  !! general array (1D_NOT_integer) inout
  if (c_associated(nhi%data_ptr)) then
    call c_f_pointer(nhi%data_ptr, f_nhi_ptr, [nhi%dims(1)])
    f_nhi = f_nhi_ptr(:)
  else
    f_nhi_ptr => null()
  endif
  call osc_write_rectpipe_grn(apipe, bpipe, f_delta, f_umin, f_umax, f_nlo, f_nhi, gamma)

end subroutine
subroutine fortran_p_func (E_in, rr1) bind(c)

  real(c_double) :: E_in  ! 0D_NOT_real
  real(c_double) :: rr1  ! 0D_NOT_real
  rr1 = p_func(E_in)

end subroutine
subroutine fortran_parse_cartesian_map (ct_map, ele, lat, delim, delim_found, err_flag) bind(c)

  use bmad_struct, only: cartesian_map_struct, ele_struct, lat_struct
  type(c_ptr), value :: ct_map  ! 0D_NOT_type
  type(cartesian_map_struct), pointer :: f_ct_map
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  character(kind=c_char) :: delim(*)
  character(len=4096), target :: f_delim
  logical(c_bool) :: delim_found  ! 0D_NOT_logical
  logical :: f_delim_found
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call c_f_pointer(ct_map, f_ct_map)
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(lat, f_lat)
  call to_f_str(delim, f_delim)
  f_delim_found = delim_found
  f_err_flag = err_flag
  call parse_cartesian_map(f_ct_map, f_ele, f_lat, f_delim, f_delim_found, f_err_flag)

end subroutine
subroutine fortran_parse_cylindrical_map (cl_map, ele, lat, delim, delim_found, err_flag) &
    bind(c)

  use bmad_struct, only: cylindrical_map_struct, ele_struct, lat_struct
  type(c_ptr), value :: cl_map  ! 0D_PTR_type
  type(cylindrical_map_struct), pointer :: f_cl_map
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  character(kind=c_char) :: delim(*)
  character(len=4096), target :: f_delim
  logical(c_bool) :: delim_found  ! 0D_NOT_logical
  logical :: f_delim_found
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  ! inout: f_cl_map 0D_PTR_type
  if (.not. c_associated(cl_map)) return
  call c_f_pointer(cl_map, f_cl_map)
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(lat, f_lat)
  call to_f_str(delim, f_delim)
  f_delim_found = delim_found
  f_err_flag = err_flag
  call parse_cylindrical_map(f_cl_map, f_ele, f_lat, f_delim, f_delim_found, f_err_flag)

end subroutine
subroutine fortran_parse_gen_gradients (gg_map, ele, lat, delim, delim_found, err_flag) bind(c)

  use bmad_struct, only: ele_struct, gen_gradients_struct, lat_struct
  type(c_ptr), value :: gg_map  ! 0D_PTR_type
  type(gen_gradients_struct), pointer :: f_gg_map
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  character(kind=c_char) :: delim(*)
  character(len=4096), target :: f_delim
  logical(c_bool) :: delim_found  ! 0D_NOT_logical
  logical :: f_delim_found
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  ! inout: f_gg_map 0D_PTR_type
  if (.not. c_associated(gg_map)) return
  call c_f_pointer(gg_map, f_gg_map)
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(lat, f_lat)
  call to_f_str(delim, f_delim)
  f_delim_found = delim_found
  f_err_flag = err_flag
  call parse_gen_gradients(f_gg_map, f_ele, f_lat, f_delim, f_delim_found, f_err_flag)

end subroutine
subroutine fortran_parse_grid_field (g_field, ele, lat, delim, delim_found, err_flag) bind(c)

  use bmad_struct, only: ele_struct, grid_field_struct, lat_struct
  type(c_ptr), value :: g_field  ! 0D_PTR_type
  type(grid_field_struct), pointer :: f_g_field
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  character(kind=c_char) :: delim(*)
  character(len=4096), target :: f_delim
  logical(c_bool) :: delim_found  ! 0D_NOT_logical
  logical :: f_delim_found
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  ! inout: f_g_field 0D_PTR_type
  if (.not. c_associated(g_field)) return
  call c_f_pointer(g_field, f_g_field)
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(lat, f_lat)
  call to_f_str(delim, f_delim)
  f_delim_found = delim_found
  f_err_flag = err_flag
  call parse_grid_field(f_g_field, f_ele, f_lat, f_delim, f_delim_found, f_err_flag)

end subroutine
subroutine fortran_parse_integer_list (err_str, lat, int_array, exact_size, delim, delim_found, &
    open_delim, separator, close_delim, default_value, is_ok) bind(c)

  use bmad_struct, only: lat_struct
  character(kind=c_char) :: err_str(*)
  character(len=4096), target :: f_err_str
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  type(array_descriptor_t), intent(in) :: int_array
  integer, pointer :: f_int_array(:)
  integer(c_int), pointer :: f_int_array_ptr(:)
  logical(c_bool) :: exact_size  ! 0D_NOT_logical
  logical :: f_exact_size
  character(kind=c_char) :: delim(*)
  character(len=4096), target :: f_delim
  logical(c_bool) :: delim_found  ! 0D_NOT_logical
  logical :: f_delim_found
  character(kind=c_char), optional :: open_delim(*)
  character(len=4096), target :: f_open_delim
  character(len=4096), pointer :: f_open_delim_call_ptr
  character(kind=c_char), optional :: separator(*)
  character(len=4096), target :: f_separator
  character(len=4096), pointer :: f_separator_call_ptr
  character(kind=c_char), optional :: close_delim(*)
  character(len=4096), target :: f_close_delim
  character(len=4096), pointer :: f_close_delim_call_ptr
  integer(c_int), optional :: default_value  ! 0D_NOT_integer
  logical(c_bool) :: is_ok  ! 0D_NOT_logical
  call to_f_str(err_str, f_err_str)
  call c_f_pointer(lat, f_lat)
  !! general array (1D_NOT_integer) inout
  if (c_associated(int_array%data_ptr)) then
    call c_f_pointer(int_array%data_ptr, f_int_array_ptr, [int_array%dims(1)])
    f_int_array => f_int_array_ptr
  else
    f_int_array => null()
  endif
  f_exact_size = exact_size
  call to_f_str(delim, f_delim)
  f_delim_found = delim_found
  call opt_str_in(open_delim, f_open_delim, f_open_delim_call_ptr, .true.)
  call opt_str_in(separator, f_separator, f_separator_call_ptr, .true.)
  call opt_str_in(close_delim, f_close_delim, f_close_delim_call_ptr, .true.)
  is_ok = parse_integer_list(f_err_str, f_lat, f_int_array, f_exact_size, f_delim, &
      f_delim_found, f_open_delim_call_ptr, f_separator_call_ptr, f_close_delim_call_ptr, &
      default_value)

end subroutine
subroutine fortran_parse_integer_list2 (err_str, lat, int_array, num_found, delim, delim_found, &
    num_expected, open_delim, separator, close_delim, default_value, is_ok) bind(c)

  use bmad_struct, only: lat_struct
  character(kind=c_char) :: err_str(*)
  character(len=4096), target :: f_err_str
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  type(c_ptr), intent(in), value :: int_array
  type(integer_container_alloc), pointer :: f_int_array
  integer(c_int) :: num_found  ! 0D_NOT_integer
  character(kind=c_char) :: delim(*)
  character(len=4096), target :: f_delim
  logical(c_bool) :: delim_found  ! 0D_NOT_logical
  logical :: f_delim_found
  integer(c_int), optional :: num_expected  ! 0D_NOT_integer
  character(kind=c_char), optional :: open_delim(*)
  character(len=4096), target :: f_open_delim
  character(len=4096), pointer :: f_open_delim_call_ptr
  character(kind=c_char), optional :: separator(*)
  character(len=4096), target :: f_separator
  character(len=4096), pointer :: f_separator_call_ptr
  character(kind=c_char), optional :: close_delim(*)
  character(len=4096), target :: f_close_delim
  character(len=4096), pointer :: f_close_delim_call_ptr
  integer(c_int), optional :: default_value  ! 0D_NOT_integer
  logical(c_bool) :: is_ok  ! 0D_NOT_logical
  call to_f_str(err_str, f_err_str)
  call c_f_pointer(lat, f_lat)
  nullify(f_int_array)
  if (c_associated(int_array))   call c_f_pointer(int_array, f_int_array)
  call opt_str_in(open_delim, f_open_delim, f_open_delim_call_ptr, .true.)
  call opt_str_in(separator, f_separator, f_separator_call_ptr, .true.)
  call opt_str_in(close_delim, f_close_delim, f_close_delim_call_ptr, .true.)
  is_ok = parse_integer_list2(f_err_str, f_lat, f_int_array%data, num_found, f_delim, &
      f_delim_found, num_expected, f_open_delim_call_ptr, f_separator_call_ptr, &
      f_close_delim_call_ptr, default_value)

  call to_c_str(f_delim, delim)
  delim_found = f_delim_found
end subroutine
subroutine fortran_parse_line_or_list (sequence, iseq_tot, lat, top_level) bind(c)

  use bmad_parser_struct, only: seq_struct
  use bmad_struct, only: lat_struct
  type(c_ptr), intent(in), value :: sequence
  type(seq_struct_container_alloc), pointer :: f_sequence
  integer(c_int) :: iseq_tot  ! 0D_NOT_integer
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  logical(c_bool) :: top_level  ! 0D_NOT_logical
  logical :: f_top_level
  nullify(f_sequence)
  if (c_associated(sequence))   call c_f_pointer(sequence, f_sequence)
  call c_f_pointer(lat, f_lat)
  f_top_level = top_level
  call parse_line_or_list(f_sequence%data, iseq_tot, f_lat, f_top_level)

end subroutine
subroutine fortran_parse_real_list (lat, err_str, real_array, exact_size, delim, delim_found, &
    open_delim, separator, close_delim, default_value, num_found, is_ok) bind(c)

  use bmad_struct, only: lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  character(kind=c_char) :: err_str(*)
  character(len=4096), target :: f_err_str
  type(array_descriptor_t), intent(in) :: real_array
  real(rp), pointer :: f_real_array(:)
  real(c_double), pointer :: f_real_array_ptr(:)
  logical(c_bool) :: exact_size  ! 0D_NOT_logical
  logical :: f_exact_size
  character(kind=c_char) :: delim(*)
  character(len=4096), target :: f_delim
  logical(c_bool) :: delim_found  ! 0D_NOT_logical
  logical :: f_delim_found
  character(kind=c_char), optional :: open_delim(*)
  character(len=4096), target :: f_open_delim
  character(len=4096), pointer :: f_open_delim_call_ptr
  character(kind=c_char), optional :: separator(*)
  character(len=4096), target :: f_separator
  character(len=4096), pointer :: f_separator_call_ptr
  character(kind=c_char), optional :: close_delim(*)
  character(len=4096), target :: f_close_delim
  character(len=4096), pointer :: f_close_delim_call_ptr
  real(c_double), optional :: default_value  ! 0D_NOT_real
  integer(c_int) :: num_found  ! 0D_NOT_integer
  logical(c_bool) :: is_ok  ! 0D_NOT_logical
  call c_f_pointer(lat, f_lat)
  call to_f_str(err_str, f_err_str)
  !! general array (1D_NOT_real) inout
  if (c_associated(real_array%data_ptr)) then
    call c_f_pointer(real_array%data_ptr, f_real_array_ptr, [real_array%dims(1)])
    f_real_array => f_real_array_ptr
  else
    f_real_array => null()
  endif
  f_exact_size = exact_size
  call opt_str_in(open_delim, f_open_delim, f_open_delim_call_ptr, .true.)
  call opt_str_in(separator, f_separator, f_separator_call_ptr, .true.)
  call opt_str_in(close_delim, f_close_delim, f_close_delim_call_ptr, .true.)
  is_ok = parse_real_list(f_lat, f_err_str, f_real_array, f_exact_size, f_delim, f_delim_found, &
      f_open_delim_call_ptr, f_separator_call_ptr, f_close_delim_call_ptr, default_value, &
      num_found)

  call to_c_str(f_delim, delim)
  delim_found = f_delim_found
end subroutine
subroutine fortran_parse_real_list2 (lat, err_str, real_array, num_found, delim, delim_found, &
    num_expected, open_brace, separator, close_brace, default_value, single_value, is_ok) &
    bind(c)

  use bmad_struct, only: lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  character(kind=c_char) :: err_str(*)
  character(len=4096), target :: f_err_str
  type(c_ptr), intent(in), value :: real_array
  type(real_container_alloc), pointer :: f_real_array
  integer(c_int) :: num_found  ! 0D_NOT_integer
  character(kind=c_char) :: delim(*)
  character(len=4096), target :: f_delim
  logical(c_bool) :: delim_found  ! 0D_NOT_logical
  logical :: f_delim_found
  integer(c_int), optional :: num_expected  ! 0D_NOT_integer
  character(kind=c_char), optional :: open_brace(*)
  character(len=4096), target :: f_open_brace
  character(len=4096), pointer :: f_open_brace_call_ptr
  character(kind=c_char), optional :: separator(*)
  character(len=4096), target :: f_separator
  character(len=4096), pointer :: f_separator_call_ptr
  character(kind=c_char), optional :: close_brace(*)
  character(len=4096), target :: f_close_brace
  character(len=4096), pointer :: f_close_brace_call_ptr
  real(c_double), optional :: default_value  ! 0D_NOT_real
  logical(c_bool), optional :: single_value  ! 0D_NOT_logical
  logical, target :: f_single_value
  logical, pointer :: f_single_value_ptr
  logical(c_bool) :: is_ok  ! 0D_NOT_logical
  call c_f_pointer(lat, f_lat)
  call to_f_str(err_str, f_err_str)
  nullify(f_real_array)
  if (c_associated(real_array))   call c_f_pointer(real_array, f_real_array)
  call opt_str_in(open_brace, f_open_brace, f_open_brace_call_ptr, .true.)
  call opt_str_in(separator, f_separator, f_separator_call_ptr, .true.)
  call opt_str_in(close_brace, f_close_brace, f_close_brace_call_ptr, .true.)
  call opt_logical_in(single_value, f_single_value, f_single_value_ptr)
  is_ok = parse_real_list2(f_lat, f_err_str, f_real_array%data, num_found, f_delim, &
      f_delim_found, num_expected, f_open_brace_call_ptr, f_separator_call_ptr, &
      f_close_brace_call_ptr, default_value, f_single_value_ptr)

  call to_c_str(f_delim, delim)
  delim_found = f_delim_found
end subroutine
subroutine fortran_parse_superimpose_command (lat, ele, pele, delim) bind(c)

  use bmad_struct, only: ele_struct, lat_struct
  use bmad_parser_struct, only: parser_ele_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: pele  ! 0D_NOT_type
  type(parser_ele_struct), pointer :: f_pele
  character(kind=c_char) :: delim(*)
  character(len=4096), target :: f_delim
  call c_f_pointer(lat, f_lat)
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(pele, f_pele)
  call to_f_str(delim, f_delim)
  call parse_superimpose_command(f_lat, f_ele, f_pele, f_delim)

end subroutine
subroutine fortran_parser2_add_superimpose (lat, super_ele_in, pele, in_lat) bind(c)

  use bmad_struct, only: ele_struct, lat_struct
  use bmad_parser_struct, only: parser_ele_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  type(c_ptr), value :: super_ele_in  ! 0D_NOT_type
  type(ele_struct), pointer :: f_super_ele_in
  type(c_ptr), value :: pele  ! 0D_NOT_type
  type(parser_ele_struct), pointer :: f_pele
  type(c_ptr), value :: in_lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_in_lat
  call c_f_pointer(lat, f_lat)
  call c_f_pointer(super_ele_in, f_super_ele_in)
  call c_f_pointer(pele, f_pele)
  nullify(f_in_lat)
  if (c_associated(in_lat))   call c_f_pointer(in_lat, f_in_lat)
  call parser2_add_superimpose(f_lat, f_super_ele_in, f_pele, f_in_lat)

end subroutine
subroutine fortran_parser_add_branch (fork_ele, lat, sequence, seq_name, seq_indexx, &
    no_end_marker, in_lat, plat, created_new_branch, new_branch_name) bind(c)

  use bmad_struct, only: ele_struct, lat_struct
  use bmad_parser_struct, only: parser_lat_struct, seq_struct
  type(c_ptr), value :: fork_ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_fork_ele
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  type(c_ptr), intent(in), value :: sequence
  type(seq_struct_container_alloc), pointer :: f_sequence
  type(c_ptr), intent(in), value :: seq_name
  type(character_container_alloc), pointer :: f_seq_name
  character(200), allocatable :: f_seq_name_local(:)
  type(c_ptr), intent(in), value :: seq_indexx
  type(integer_container_alloc), pointer :: f_seq_indexx
  logical(c_bool) :: no_end_marker  ! 0D_NOT_logical
  logical :: f_no_end_marker
  type(c_ptr), value :: in_lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_in_lat
  type(c_ptr), value :: plat  ! 0D_NOT_type
  type(parser_lat_struct), pointer :: f_plat
  logical(c_bool) :: created_new_branch  ! 0D_NOT_logical
  logical :: f_created_new_branch
  character(kind=c_char), optional :: new_branch_name(*)
  character(len=4096), target :: f_new_branch_name
  character(len=4096), pointer :: f_new_branch_name_call_ptr
  call c_f_pointer(fork_ele, f_fork_ele)
  call c_f_pointer(lat, f_lat)
  nullify(f_sequence)
  if (c_associated(sequence))   call c_f_pointer(sequence, f_sequence)
  nullify(f_seq_name)
  if (c_associated(seq_name))   call c_f_pointer(seq_name, f_seq_name)
  nullify(f_seq_indexx)
  if (c_associated(seq_indexx))   call c_f_pointer(seq_indexx, f_seq_indexx)
  f_no_end_marker = no_end_marker
  call c_f_pointer(in_lat, f_in_lat)
  call c_f_pointer(plat, f_plat)
  f_created_new_branch = created_new_branch
  call opt_str_in(new_branch_name, f_new_branch_name, f_new_branch_name_call_ptr, .true.)
  call parser_add_branch(f_fork_ele, f_lat, f_sequence%data, f_seq_name_local, &
      f_seq_indexx%data, f_no_end_marker, f_in_lat, f_plat, f_created_new_branch, &
      f_new_branch_name_call_ptr)

  !! copy allocatable character result into container
  if (associated(f_seq_name)) then
    if (allocated(f_seq_name_local)) then
      if (allocated(f_seq_name%data)) deallocate(f_seq_name%data)
      allocate(f_seq_name%data, source=f_seq_name_local)
    endif
  endif
end subroutine
subroutine fortran_parser_add_constant (word, lat, redef_is_error) bind(c)

  use bmad_struct, only: lat_struct
  character(kind=c_char) :: word(*)
  character(len=4096), target :: f_word
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  logical(c_bool) :: redef_is_error  ! 0D_NOT_logical
  logical :: f_redef_is_error
  call to_f_str(word, f_word)
  call c_f_pointer(lat, f_lat)
  f_redef_is_error = redef_is_error
  call parser_add_constant(f_word, f_lat, f_redef_is_error)

end subroutine
subroutine fortran_parser_add_lords (lord_lat, n_ele_max, plat, lat, check_lat) bind(c)

  use bmad_struct, only: lat_struct
  use bmad_parser_struct, only: parser_lat_struct
  type(c_ptr), value :: lord_lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lord_lat
  integer(c_int) :: n_ele_max  ! 0D_NOT_integer
  type(c_ptr), value :: plat  ! 0D_NOT_type
  type(parser_lat_struct), pointer :: f_plat
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  type(c_ptr), value :: check_lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_check_lat
  call c_f_pointer(lord_lat, f_lord_lat)
  call c_f_pointer(plat, f_plat)
  call c_f_pointer(lat, f_lat)
  nullify(f_check_lat)
  if (c_associated(check_lat))   call c_f_pointer(check_lat, f_check_lat)
  call parser_add_lords(f_lord_lat, n_ele_max, f_plat, f_lat, f_check_lat)

end subroutine
subroutine fortran_parser_add_superimpose (branch, super_ele_in, pele, in_lat, plat) bind(c)

  use bmad_struct, only: branch_struct, ele_struct, lat_struct
  use bmad_parser_struct, only: parser_ele_struct, parser_lat_struct
  type(c_ptr), value :: branch  ! 0D_NOT_type
  type(branch_struct), pointer :: f_branch
  type(c_ptr), value :: super_ele_in  ! 0D_NOT_type
  type(ele_struct), pointer :: f_super_ele_in
  type(c_ptr), value :: pele  ! 0D_NOT_type
  type(parser_ele_struct), pointer :: f_pele
  type(c_ptr), value :: in_lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_in_lat
  type(c_ptr), value :: plat  ! 0D_NOT_type
  type(parser_lat_struct), pointer :: f_plat
  call c_f_pointer(branch, f_branch)
  call c_f_pointer(super_ele_in, f_super_ele_in)
  call c_f_pointer(pele, f_pele)
  call c_f_pointer(in_lat, f_in_lat)
  call c_f_pointer(plat, f_plat)
  call parser_add_superimpose(f_branch, f_super_ele_in, f_pele, f_in_lat, f_plat)

end subroutine
subroutine fortran_parser_call_check (word, ix_word, delim, delim_found, call_found, err_flag) &
    bind(c)

  character(kind=c_char) :: word(*)
  character(len=4096), target :: f_word
  integer(c_int) :: ix_word  ! 0D_NOT_integer
  character(kind=c_char) :: delim(*)
  character(len=4096), target :: f_delim
  logical(c_bool) :: delim_found  ! 0D_NOT_logical
  logical :: f_delim_found
  logical(c_bool) :: call_found  ! 0D_NOT_logical
  logical :: f_call_found
  logical(c_bool), optional :: err_flag  ! 0D_NOT_logical
  logical, target :: f_err_flag
  logical, pointer :: f_err_flag_ptr
  call to_f_str(word, f_word)
  call to_f_str(delim, f_delim)
  f_delim_found = delim_found
  f_call_found = call_found
  call opt_logical_in(err_flag, f_err_flag, f_err_flag_ptr)
  call parser_call_check(f_word, ix_word, f_delim, f_delim_found, f_call_found, f_err_flag_ptr)

end subroutine
subroutine fortran_parser_debug_print_info (lat, debug_line, sequence) bind(c)

  use bmad_struct, only: lat_struct
  use bmad_parser_struct, only: seq_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  character(kind=c_char) :: debug_line(*)
  character(len=4096), target :: f_debug_line
  type(array_descriptor_t), intent(in) :: sequence
  type(seq_struct), pointer :: f_sequence(:)
  type(seq_struct), pointer :: f_sequence_ptr(:)
  call c_f_pointer(lat, f_lat)
  call to_f_str(debug_line, f_debug_line)
  !! type array (1D_NOT_type)
  if (c_associated(sequence%data_ptr)) then
    call c_f_pointer(sequence%data_ptr, f_sequence_ptr, [sequence%dims(1)])
    f_sequence => f_sequence_ptr
  else
    f_sequence => null()
  endif
  call parser_debug_print_info(f_lat, f_debug_line, f_sequence)

end subroutine
subroutine fortran_parser_error (what1, what2, what3, what4, seq, pele, stop_here, level, &
    r_array, i_array) bind(c)

  use bmad_parser_struct, only: parser_ele_struct, seq_struct
  character(kind=c_char) :: what1(*)
  character(len=4096), target :: f_what1
  character(kind=c_char), optional :: what2(*)
  character(len=4096), target :: f_what2
  character(len=4096), pointer :: f_what2_call_ptr
  character(kind=c_char), optional :: what3(*)
  character(len=4096), target :: f_what3
  character(len=4096), pointer :: f_what3_call_ptr
  character(kind=c_char), optional :: what4(*)
  character(len=4096), target :: f_what4
  character(len=4096), pointer :: f_what4_call_ptr
  type(c_ptr), value :: seq  ! 0D_NOT_type
  type(seq_struct), pointer :: f_seq
  type(c_ptr), value :: pele  ! 0D_NOT_type
  type(parser_ele_struct), pointer :: f_pele
  logical(c_bool), optional :: stop_here  ! 0D_NOT_logical
  logical, target :: f_stop_here
  logical, pointer :: f_stop_here_ptr
  integer(c_int), optional :: level  ! 0D_NOT_integer
  type(array_descriptor_t), intent(in) :: r_array
  real(rp), pointer :: f_r_array(:)
  real(c_double), pointer :: f_r_array_ptr(:)
  type(array_descriptor_t), intent(in) :: i_array
  integer, pointer :: f_i_array(:)
  integer(c_int), pointer :: f_i_array_ptr(:)
  call to_f_str(what1, f_what1)
  call opt_str_in(what2, f_what2, f_what2_call_ptr, .true.)
  call opt_str_in(what3, f_what3, f_what3_call_ptr, .true.)
  call opt_str_in(what4, f_what4, f_what4_call_ptr, .true.)
  nullify(f_seq)
  if (c_associated(seq))   call c_f_pointer(seq, f_seq)
  nullify(f_pele)
  if (c_associated(pele))   call c_f_pointer(pele, f_pele)
  call opt_logical_in(stop_here, f_stop_here, f_stop_here_ptr)
  !! general array (1D_NOT_real) in
  if (c_associated(r_array%data_ptr)) then
    call c_f_pointer(r_array%data_ptr, f_r_array_ptr, [r_array%dims(1)])
    f_r_array => f_r_array_ptr
  else
    f_r_array => null()
  endif
  !! general array (1D_NOT_integer) in
  if (c_associated(i_array%data_ptr)) then
    call c_f_pointer(i_array%data_ptr, f_i_array_ptr, [i_array%dims(1)])
    f_i_array => f_i_array_ptr
  else
    f_i_array => null()
  endif
  call parser_error(f_what1, f_what2_call_ptr, f_what3_call_ptr, f_what4_call_ptr, f_seq, &
      f_pele, f_stop_here_ptr, level, f_r_array, f_i_array)

end subroutine
subroutine fortran_parser_expand_line (i_lev, line_name, sequence, seq_name, seq_indexx, &
    no_end_marker, n_ele_expand, lat, in_lat, expanded_line) bind(c)

  use bmad_parser_struct, only: base_line_ele_struct, seq_struct
  use bmad_struct, only: lat_struct
  integer(c_int) :: i_lev  ! 0D_NOT_integer
  character(kind=c_char) :: line_name(*)
  character(len=4096), target :: f_line_name
  type(c_ptr), intent(in), value :: sequence
  type(seq_struct_container_alloc), pointer :: f_sequence
  type(c_ptr), intent(in), value :: seq_name
  type(character_container_alloc), pointer :: f_seq_name
  character(200), allocatable :: f_seq_name_local(:)
  type(c_ptr), intent(in), value :: seq_indexx
  type(integer_container_alloc), pointer :: f_seq_indexx
  logical(c_bool) :: no_end_marker  ! 0D_NOT_logical
  logical :: f_no_end_marker
  integer(c_int) :: n_ele_expand  ! 0D_NOT_integer
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  type(c_ptr), value :: in_lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_in_lat
  type(c_ptr), intent(in), value :: expanded_line
  type(base_line_ele_struct_container_alloc), pointer :: f_expanded_line
  call to_f_str(line_name, f_line_name)
  nullify(f_sequence)
  if (c_associated(sequence))   call c_f_pointer(sequence, f_sequence)
  nullify(f_seq_name)
  if (c_associated(seq_name))   call c_f_pointer(seq_name, f_seq_name)
  nullify(f_seq_indexx)
  if (c_associated(seq_indexx))   call c_f_pointer(seq_indexx, f_seq_indexx)
  f_no_end_marker = no_end_marker
  nullify(f_lat)
  if (c_associated(lat))   call c_f_pointer(lat, f_lat)
  nullify(f_in_lat)
  if (c_associated(in_lat))   call c_f_pointer(in_lat, f_in_lat)
  nullify(f_expanded_line)
  if (c_associated(expanded_line))   call c_f_pointer(expanded_line, f_expanded_line)
  call parser_expand_line(i_lev, f_line_name, f_sequence%data, f_seq_name_local, &
      f_seq_indexx%data, f_no_end_marker, n_ele_expand, f_lat, f_in_lat, f_expanded_line%data)

  !! copy allocatable character result into container
  if (associated(f_seq_name)) then
    if (allocated(f_seq_name_local)) then
      if (allocated(f_seq_name%data)) deallocate(f_seq_name%data)
      allocate(f_seq_name%data, source=f_seq_name_local)
    endif
  endif
end subroutine
subroutine fortran_parser_fast_complex_read (cmplx_vec, ele, delim, err_str, is_ok) bind(c)

  use bmad_struct, only: ele_struct
  type(array_descriptor_t), intent(in) :: cmplx_vec
  complex(rp), pointer :: f_cmplx_vec(:)
  complex(c_double_complex), pointer :: f_cmplx_vec_ptr(:)
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  character(kind=c_char) :: delim(*)
  character(len=4096), target :: f_delim
  character(kind=c_char) :: err_str(*)
  character(len=4096), target :: f_err_str
  logical(c_bool) :: is_ok  ! 0D_NOT_logical
  !! general array (1D_NOT_complex) inout
  if (c_associated(cmplx_vec%data_ptr)) then
    call c_f_pointer(cmplx_vec%data_ptr, f_cmplx_vec_ptr, [cmplx_vec%dims(1)])
    f_cmplx_vec => f_cmplx_vec_ptr
  else
    f_cmplx_vec => null()
  endif
  call c_f_pointer(ele, f_ele)
  call to_f_str(err_str, f_err_str)
  is_ok = parser_fast_complex_read(f_cmplx_vec, f_ele, f_delim, f_err_str)

  call to_c_str(f_delim, delim)
end subroutine
subroutine fortran_parser_fast_integer_read (int_vec, ele, delim_wanted, err_str, is_ok) &
    bind(c)

  use bmad_struct, only: ele_struct
  type(array_descriptor_t), intent(in) :: int_vec
  integer, pointer :: f_int_vec(:)
  integer(c_int), pointer :: f_int_vec_ptr(:)
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  character(kind=c_char) :: delim_wanted(*)
  character(len=4096), target :: f_delim_wanted
  character(kind=c_char) :: err_str(*)
  character(len=4096), target :: f_err_str
  logical(c_bool) :: is_ok  ! 0D_NOT_logical
  !! general array (1D_NOT_integer) inout
  if (c_associated(int_vec%data_ptr)) then
    call c_f_pointer(int_vec%data_ptr, f_int_vec_ptr, [int_vec%dims(1)])
    f_int_vec => f_int_vec_ptr
  else
    f_int_vec => null()
  endif
  call c_f_pointer(ele, f_ele)
  call to_f_str(delim_wanted, f_delim_wanted)
  call to_f_str(err_str, f_err_str)
  is_ok = parser_fast_integer_read(f_int_vec, f_ele, f_delim_wanted, f_err_str)

end subroutine
subroutine fortran_parser_fast_real_read (real_vec, ele, end_delims, delim, err_str, &
    exact_size, n_real, is_ok) bind(c)

  use bmad_struct, only: ele_struct
  type(array_descriptor_t), intent(in) :: real_vec
  real(rp), pointer :: f_real_vec(:)
  real(c_double), pointer :: f_real_vec_ptr(:)
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  character(kind=c_char) :: end_delims(*)
  character(len=4096), target :: f_end_delims
  character(kind=c_char) :: delim(*)
  character(len=4096), target :: f_delim
  character(kind=c_char) :: err_str(*)
  character(len=4096), target :: f_err_str
  logical(c_bool), optional :: exact_size  ! 0D_NOT_logical
  logical, target :: f_exact_size
  logical, pointer :: f_exact_size_ptr
  integer(c_int) :: n_real  ! 0D_NOT_integer
  logical(c_bool) :: is_ok  ! 0D_NOT_logical
  !! general array (1D_NOT_real) inout
  if (c_associated(real_vec%data_ptr)) then
    call c_f_pointer(real_vec%data_ptr, f_real_vec_ptr, [real_vec%dims(1)])
    f_real_vec => f_real_vec_ptr
  else
    f_real_vec => null()
  endif
  call c_f_pointer(ele, f_ele)
  call to_f_str(end_delims, f_end_delims)
  call to_f_str(err_str, f_err_str)
  call opt_logical_in(exact_size, f_exact_size, f_exact_size_ptr)
  is_ok = parser_fast_real_read(f_real_vec, f_ele, f_end_delims, f_delim, f_err_str, &
      f_exact_size_ptr, n_real)

  call to_c_str(f_delim, delim)
end subroutine
subroutine fortran_parser_file_stack (how, file_name_in, finished, err, open_file, &
    abort_on_open_error) bind(c)

  character(kind=c_char) :: how(*)
  character(len=4096), target :: f_how
  character(kind=c_char), optional :: file_name_in(*)
  character(len=4096), target :: f_file_name_in
  character(len=4096), pointer :: f_file_name_in_call_ptr
  logical(c_bool), optional :: finished  ! 0D_NOT_logical
  logical, target :: f_finished
  logical, pointer :: f_finished_ptr
  logical(c_bool), optional :: err  ! 0D_NOT_logical
  logical, target :: f_err
  logical, pointer :: f_err_ptr
  logical(c_bool), optional :: open_file  ! 0D_NOT_logical
  logical, target :: f_open_file
  logical, pointer :: f_open_file_ptr
  logical(c_bool), optional :: abort_on_open_error  ! 0D_NOT_logical
  logical, target :: f_abort_on_open_error
  logical, pointer :: f_abort_on_open_error_ptr
  call to_f_str(how, f_how)
  call opt_str_in(file_name_in, f_file_name_in, f_file_name_in_call_ptr, .true.)
  call opt_logical_in(finished, f_finished, f_finished_ptr)
  call opt_logical_in(err, f_err, f_err_ptr)
  call opt_logical_in(open_file, f_open_file, f_open_file_ptr)
  call opt_logical_in(abort_on_open_error, f_abort_on_open_error, f_abort_on_open_error_ptr)
  call parser_file_stack(f_how, f_file_name_in_call_ptr, f_finished_ptr, f_err_ptr, &
      f_open_file_ptr, f_abort_on_open_error_ptr)

end subroutine
subroutine fortran_parser_get_integer (int_val, word, ix_word, delim, delim_found, err, str1, &
    str2) bind(c)

  integer(c_int) :: int_val  ! 0D_NOT_integer
  character(kind=c_char) :: word(*)
  character(len=4096), target :: f_word
  integer(c_int) :: ix_word  ! 0D_NOT_integer
  character(kind=c_char) :: delim(*)
  character(len=4096), target :: f_delim
  logical(c_bool) :: delim_found  ! 0D_NOT_logical
  logical :: f_delim_found
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  character(kind=c_char), optional :: str1(*)
  character(len=4096), target :: f_str1
  character(len=4096), pointer :: f_str1_call_ptr
  character(kind=c_char), optional :: str2(*)
  character(len=4096), target :: f_str2
  character(len=4096), pointer :: f_str2_call_ptr
  call to_f_str(word, f_word)
  call to_f_str(delim, f_delim)
  f_delim_found = delim_found
  f_err = err
  call opt_str_in(str1, f_str1, f_str1_call_ptr, .true.)
  call opt_str_in(str2, f_str2, f_str2_call_ptr, .true.)
  call parser_get_integer(int_val, f_word, ix_word, f_delim, f_delim_found, f_err, &
      f_str1_call_ptr, f_str2_call_ptr)

end subroutine
subroutine fortran_parser_get_logical (attrib_name, this_logic, ele_name, delim, delim_found, &
    err) bind(c)

  character(kind=c_char) :: attrib_name(*)
  character(len=4096), target :: f_attrib_name
  logical(c_bool) :: this_logic  ! 0D_NOT_logical
  logical :: f_this_logic
  character(kind=c_char) :: ele_name(*)
  character(len=4096), target :: f_ele_name
  character(kind=c_char) :: delim(*)
  character(len=4096), target :: f_delim
  logical(c_bool) :: delim_found  ! 0D_NOT_logical
  logical :: f_delim_found
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  call to_f_str(attrib_name, f_attrib_name)
  f_this_logic = this_logic
  call to_f_str(ele_name, f_ele_name)
  call to_f_str(delim, f_delim)
  f_delim_found = delim_found
  f_err = err
  call parser_get_logical(f_attrib_name, f_this_logic, f_ele_name, f_delim, f_delim_found, &
      f_err)

end subroutine
subroutine fortran_parser_identify_fork_to_element (lat) bind(c)

  use bmad_struct, only: lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  call c_f_pointer(lat, f_lat)
  call parser_identify_fork_to_element(f_lat)

end subroutine
subroutine fortran_parser_init_custom_elements (lat) bind(c)

  use bmad_struct, only: lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  call c_f_pointer(lat, f_lat)
  call parser_init_custom_elements(f_lat)

end subroutine
subroutine fortran_parser_print_line (lat, end_of_file) bind(c)

  use bmad_struct, only: lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  logical(c_bool) :: end_of_file  ! 0D_NOT_logical
  logical :: f_end_of_file
  call c_f_pointer(lat, f_lat)
  f_end_of_file = end_of_file
  call parser_print_line(f_lat, f_end_of_file)

end subroutine
subroutine fortran_parser_read_lr_wake (ele, delim, delim_found, err_flag) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  character(kind=c_char) :: delim(*)
  character(len=4096), target :: f_delim
  logical(c_bool) :: delim_found  ! 0D_NOT_logical
  logical :: f_delim_found
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call c_f_pointer(ele, f_ele)
  call to_f_str(delim, f_delim)
  f_delim_found = delim_found
  f_err_flag = err_flag
  call parser_read_lr_wake(f_ele, f_delim, f_delim_found, f_err_flag)

end subroutine
subroutine fortran_parser_read_old_format_lr_wake (ele, lr_file_name) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  character(kind=c_char) :: lr_file_name(*)
  character(len=4096), target :: f_lr_file_name
  call c_f_pointer(ele, f_ele)
  call to_f_str(lr_file_name, f_lr_file_name)
  call parser_read_old_format_lr_wake(f_ele, f_lr_file_name)

end subroutine
subroutine fortran_parser_read_old_format_sr_wake (ele, sr_file_name) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  character(kind=c_char) :: sr_file_name(*)
  character(len=4096), target :: f_sr_file_name
  call c_f_pointer(ele, f_ele)
  call to_f_str(sr_file_name, f_sr_file_name)
  call parser_read_old_format_sr_wake(f_ele, f_sr_file_name)

end subroutine
subroutine fortran_parser_read_sr_wake (ele, delim, delim_found, err_flag) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  character(kind=c_char) :: delim(*)
  character(len=4096), target :: f_delim
  logical(c_bool) :: delim_found  ! 0D_NOT_logical
  logical :: f_delim_found
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call c_f_pointer(ele, f_ele)
  call to_f_str(delim, f_delim)
  f_delim_found = delim_found
  f_err_flag = err_flag
  call parser_read_sr_wake(f_ele, f_delim, f_delim_found, f_err_flag)

end subroutine
subroutine fortran_parser_set_attribute (how, ele, delim, delim_found, err_flag, pele, &
    check_free, heterogeneous_ele_list, set_field_master) bind(c)

  use bmad_struct, only: ele_struct
  use bmad_parser_struct, only: parser_ele_struct
  integer(c_int) :: how  ! 0D_NOT_integer
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  character(kind=c_char) :: delim(*)
  character(len=4096), target :: f_delim
  logical(c_bool) :: delim_found  ! 0D_NOT_logical
  logical :: f_delim_found
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  type(c_ptr), value :: pele  ! 0D_NOT_type
  type(parser_ele_struct), pointer :: f_pele
  logical(c_bool), optional :: check_free  ! 0D_NOT_logical
  logical, target :: f_check_free
  logical, pointer :: f_check_free_ptr
  logical(c_bool), optional :: heterogeneous_ele_list  ! 0D_NOT_logical
  logical, target :: f_heterogeneous_ele_list
  logical, pointer :: f_heterogeneous_ele_list_ptr
  logical(c_bool), optional :: set_field_master  ! 0D_NOT_logical
  logical, target :: f_set_field_master
  logical, pointer :: f_set_field_master_ptr
  call c_f_pointer(ele, f_ele)
  nullify(f_pele)
  if (c_associated(pele))   call c_f_pointer(pele, f_pele)
  call opt_logical_in(check_free, f_check_free, f_check_free_ptr)
  call opt_logical_in(heterogeneous_ele_list, f_heterogeneous_ele_list, f_heterogeneous_ele_list_ptr)
  call opt_logical_in(set_field_master, f_set_field_master, f_set_field_master_ptr)
  call parser_set_attribute(how, f_ele, f_delim, f_delim_found, f_err_flag, f_pele, &
      f_check_free_ptr, f_heterogeneous_ele_list_ptr, f_set_field_master_ptr)

  call to_c_str(f_delim, delim)
  delim_found = f_delim_found
  err_flag = f_err_flag
end subroutine
subroutine fortran_parser_transfer_control_struct (con_in, con_out, lord, ix_var) bind(c)

  use bmad_struct, only: control_struct, ele_struct
  type(c_ptr), value :: con_in  ! 0D_NOT_type
  type(control_struct), pointer :: f_con_in
  type(c_ptr), value :: con_out  ! 0D_NOT_type
  type(control_struct), pointer :: f_con_out
  type(c_ptr), value :: lord  ! 0D_NOT_type
  type(ele_struct), pointer :: f_lord
  integer(c_int) :: ix_var  ! 0D_NOT_integer
  call c_f_pointer(con_in, f_con_in)
  call c_f_pointer(con_out, f_con_out)
  call c_f_pointer(lord, f_lord)
  call parser_transfer_control_struct(f_con_in, f_con_out, f_lord, ix_var)

end subroutine
subroutine fortran_particle_in_global_frame (orb, branch, in_time_coordinates, in_body_frame, &
    w_mat_out, particle) bind(c)

  use bmad_struct, only: branch_struct, coord_struct
  type(c_ptr), value :: orb  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orb
  type(c_ptr), value :: branch  ! 0D_NOT_type
  type(branch_struct), pointer :: f_branch
  logical(c_bool), optional :: in_time_coordinates  ! 0D_NOT_logical
  logical, target :: f_in_time_coordinates
  logical, pointer :: f_in_time_coordinates_ptr
  logical(c_bool), optional :: in_body_frame  ! 0D_NOT_logical
  logical, target :: f_in_body_frame
  logical, pointer :: f_in_body_frame_ptr
  type(array_descriptor_t), intent(in) :: w_mat_out
  real(rp) :: f_w_mat_out(3,3)
  real(c_double), pointer :: f_w_mat_out_ptr(:)
  type(c_ptr), value :: particle  ! 0D_NOT_type
  type(coord_struct), pointer :: f_particle
  call c_f_pointer(orb, f_orb)
  call c_f_pointer(branch, f_branch)
  call opt_logical_in(in_time_coordinates, f_in_time_coordinates, f_in_time_coordinates_ptr)
  call opt_logical_in(in_body_frame, f_in_body_frame, f_in_body_frame_ptr)
  !! general array (2D_NOT_real) inout
  if (c_associated(w_mat_out%data_ptr)) then
    call c_f_pointer(w_mat_out%data_ptr, f_w_mat_out_ptr, [product(w_mat_out%dims(1:w_mat_out%rank))])
    call vec2mat(f_w_mat_out_ptr, f_w_mat_out)
  else
    f_w_mat_out_ptr => null()
  endif
  call c_f_pointer(particle, f_particle)
  f_particle = particle_in_global_frame(f_orb, f_branch, f_in_time_coordinates_ptr, &
      f_in_body_frame_ptr, f_w_mat_out)

end subroutine
subroutine fortran_particle_is_moving_backwards (orbit, is_moving_backwards) bind(c)

  use bmad_struct, only: coord_struct
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  logical(c_bool) :: is_moving_backwards  ! 0D_NOT_logical
  call c_f_pointer(orbit, f_orbit)
  is_moving_backwards = particle_is_moving_backwards(f_orbit)

end subroutine
subroutine fortran_particle_is_moving_forward (orbit, dir, is_moving_forward) bind(c)

  use bmad_struct, only: coord_struct
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  integer(c_int), optional :: dir  ! 0D_NOT_integer
  logical(c_bool) :: is_moving_forward  ! 0D_NOT_logical
  call c_f_pointer(orbit, f_orbit)
  is_moving_forward = particle_is_moving_forward(f_orbit, dir)

end subroutine
subroutine fortran_particle_rf_time (orbit, ele, reference_active_edge, s_rel, time_coords, &
    rf_freq, abs_time, time) bind(c)

  use bmad_struct, only: coord_struct, ele_struct
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  logical(c_bool), optional :: reference_active_edge  ! 0D_NOT_logical
  logical, target :: f_reference_active_edge
  logical, pointer :: f_reference_active_edge_ptr
  real(c_double), optional :: s_rel  ! 0D_NOT_real
  logical(c_bool), optional :: time_coords  ! 0D_NOT_logical
  logical, target :: f_time_coords
  logical, pointer :: f_time_coords_ptr
  real(c_double), optional :: rf_freq  ! 0D_NOT_real
  logical(c_bool), optional :: abs_time  ! 0D_NOT_logical
  logical, target :: f_abs_time
  logical, pointer :: f_abs_time_ptr
  real(c_long_double) :: time  ! 0D_NOT_real16
  call c_f_pointer(orbit, f_orbit)
  call c_f_pointer(ele, f_ele)
  call opt_logical_in(reference_active_edge, f_reference_active_edge, f_reference_active_edge_ptr)
  call opt_logical_in(time_coords, f_time_coords, f_time_coords_ptr)
  call opt_logical_in(abs_time, f_abs_time, f_abs_time_ptr)
  time = particle_rf_time(f_orbit, f_ele, f_reference_active_edge_ptr, s_rel, &
      f_time_coords_ptr, rf_freq, f_abs_time_ptr)

end subroutine
subroutine fortran_patch_flips_propagation_direction (x_pitch, y_pitch, is_flip) bind(c)

  real(c_double) :: x_pitch  ! 0D_NOT_real
  real(c_double) :: y_pitch  ! 0D_NOT_real
  logical(c_bool) :: is_flip  ! 0D_NOT_logical
  is_flip = patch_flips_propagation_direction(x_pitch, y_pitch)

end subroutine
subroutine fortran_patch_length (patch, ref_coords, length) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: patch  ! 0D_NOT_type
  type(ele_struct), pointer :: f_patch
  integer(c_int), optional :: ref_coords  ! 0D_NOT_integer
  real(c_double) :: length  ! 0D_NOT_real
  call c_f_pointer(patch, f_patch)
  length = patch_length(f_patch, ref_coords)

end subroutine
subroutine fortran_photon_absorption_and_phase_shift (material, Energy, absorption, &
    phase_shift, err_flag) bind(c)

  character(kind=c_char) :: material(*)
  character(len=4096), target :: f_material
  real(c_double) :: Energy  ! 0D_NOT_real
  real(c_double) :: absorption  ! 0D_NOT_real
  real(c_double) :: phase_shift  ! 0D_NOT_real
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call to_f_str(material, f_material)
  call photon_absorption_and_phase_shift(f_material, Energy, absorption, phase_shift, &
      f_err_flag)

  err_flag = f_err_flag
end subroutine
subroutine fortran_photon_add_to_detector_statistics (orbit0, orbit, ele, ix_pt, iy_pt, &
    pixel_pt) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, pixel_pt_struct
  type(c_ptr), value :: orbit0  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit0
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  integer(c_int) :: ix_pt  ! 0D_NOT_integer
  integer(c_int) :: iy_pt  ! 0D_NOT_integer
  type(c_ptr), value :: pixel_pt  ! 0D_NOT_type
  type(pixel_pt_struct), pointer :: f_pixel_pt
  call c_f_pointer(orbit0, f_orbit0)
  call c_f_pointer(orbit, f_orbit)
  call c_f_pointer(ele, f_ele)
  nullify(f_pixel_pt)
  if (c_associated(pixel_pt))   call c_f_pointer(pixel_pt, f_pixel_pt)
  call photon_add_to_detector_statistics(f_orbit0, f_orbit, f_ele, ix_pt, iy_pt, f_pixel_pt)

end subroutine
subroutine fortran_photon_diffuse_scattering (graze_angle_in, energy, surface, graze_angle_out, &
    phi_out, diffuse_param) bind(c)

  use bmad_struct, only: photon_reflect_surface_struct
  use photon_reflection_mod, only: diffuse_param_struct
  real(c_double) :: graze_angle_in  ! 0D_NOT_real
  real(c_double) :: energy  ! 0D_NOT_real
  type(c_ptr), value :: surface  ! 0D_NOT_type
  type(photon_reflect_surface_struct), pointer :: f_surface
  real(c_double) :: graze_angle_out  ! 0D_NOT_real
  real(c_double) :: phi_out  ! 0D_NOT_real
  type(c_ptr), value :: diffuse_param  ! 0D_NOT_type
  type(diffuse_param_struct), pointer :: f_diffuse_param
  call c_f_pointer(surface, f_surface)
  nullify(f_diffuse_param)
  if (c_associated(diffuse_param))   call c_f_pointer(diffuse_param, f_diffuse_param)
  call photon_diffuse_scattering(graze_angle_in, energy, f_surface, graze_angle_out, phi_out, &
      f_diffuse_param)

end subroutine
subroutine fortran_photon_hit_func (track_len, status, d_radius) bind(c)

  real(c_double) :: track_len  ! 0D_NOT_real
  integer(c_int) :: status  ! 0D_NOT_integer
  real(c_double) :: d_radius  ! 0D_NOT_real
  d_radius = photon_hit_func(track_len, status)

end subroutine
subroutine fortran_photon_read_spline (spline_dir, splines) bind(c)

  use photon_init_spline_mod, only: photon_init_splines_struct
  character(kind=c_char) :: spline_dir(*)
  character(len=4096), target :: f_spline_dir
  type(c_ptr), value :: splines  ! 0D_NOT_type
  type(photon_init_splines_struct), pointer :: f_splines
  call to_f_str(spline_dir, f_spline_dir)
  call c_f_pointer(splines, f_splines)
  call photon_read_spline(f_spline_dir, f_splines)

end subroutine
subroutine fortran_photon_reflection (graze_angle_in, energy, surface, graze_angle_out, &
    phi_out) bind(c)

  use bmad_struct, only: photon_reflect_surface_struct
  real(c_double) :: graze_angle_in  ! 0D_NOT_real
  real(c_double) :: energy  ! 0D_NOT_real
  type(c_ptr), value :: surface  ! 0D_NOT_type
  type(photon_reflect_surface_struct), pointer :: f_surface
  real(c_double) :: graze_angle_out  ! 0D_NOT_real
  real(c_double) :: phi_out  ! 0D_NOT_real
  call c_f_pointer(surface, f_surface)
  call photon_reflection(graze_angle_in, energy, f_surface, graze_angle_out, phi_out)

end subroutine
subroutine fortran_photon_reflection_std_surface_init (surface) bind(c)

  use bmad_struct, only: photon_reflect_surface_struct
  type(c_ptr), value :: surface  ! 0D_NOT_type
  type(photon_reflect_surface_struct), pointer :: f_surface
  call c_f_pointer(surface, f_surface)
  call photon_reflection_std_surface_init(f_surface)

end subroutine
subroutine fortran_photon_reflectivity (angle, energy, surface, p_reflect, rel_p_specular) &
    bind(c)

  use bmad_struct, only: photon_reflect_surface_struct
  real(c_double) :: angle  ! 0D_NOT_real
  real(c_double) :: energy  ! 0D_NOT_real
  type(c_ptr), value :: surface  ! 0D_NOT_type
  type(photon_reflect_surface_struct), pointer :: f_surface
  real(c_double) :: p_reflect  ! 0D_NOT_real
  real(c_double) :: rel_p_specular  ! 0D_NOT_real
  call c_f_pointer(surface, f_surface)
  call photon_reflectivity(angle, energy, f_surface, p_reflect, rel_p_specular)

end subroutine
subroutine fortran_photon_target_corner_calc (aperture_ele, x_lim, y_lim, z_lim, source_ele, &
    corner) bind(c)

  use bmad_struct, only: ele_struct, target_point_struct
  type(c_ptr), value :: aperture_ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_aperture_ele
  real(c_double) :: x_lim  ! 0D_NOT_real
  real(c_double) :: y_lim  ! 0D_NOT_real
  real(c_double) :: z_lim  ! 0D_NOT_real
  type(c_ptr), value :: source_ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_source_ele
  type(c_ptr), value :: corner  ! 0D_NOT_type
  type(target_point_struct), pointer :: f_corner
  call c_f_pointer(aperture_ele, f_aperture_ele)
  call c_f_pointer(source_ele, f_source_ele)
  call c_f_pointer(corner, f_corner)
  call photon_target_corner_calc(f_aperture_ele, x_lim, y_lim, z_lim, f_source_ele, f_corner)

end subroutine
subroutine fortran_photon_target_setup (ele) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  call c_f_pointer(ele, f_ele)
  call photon_target_setup(f_ele)

end subroutine
subroutine fortran_photon_type (ele, e_type) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  integer(c_int) :: e_type  ! 0D_NOT_integer
  call c_f_pointer(ele, f_ele)
  e_type = photon_type(f_ele)

end subroutine
subroutine fortran_physical_ele_end (track_end, orbit, ele_orientation, return_stream_end, &
    physical_end) bind(c)

  use bmad_struct, only: coord_struct
  integer(c_int) :: track_end  ! 0D_NOT_integer
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  integer(c_int) :: ele_orientation  ! 0D_NOT_integer
  logical(c_bool), optional :: return_stream_end  ! 0D_NOT_logical
  logical, target :: f_return_stream_end
  logical, pointer :: f_return_stream_end_ptr
  integer(c_int) :: physical_end  ! 0D_NOT_integer
  call c_f_pointer(orbit, f_orbit)
  call opt_logical_in(return_stream_end, f_return_stream_end, f_return_stream_end_ptr)
  physical_end = physical_ele_end(track_end, f_orbit, ele_orientation, f_return_stream_end_ptr)

end subroutine
subroutine fortran_point_photon_emission (ele, param, orbit, direction, max_target_area, &
    w_to_surface) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  integer(c_int) :: direction  ! 0D_NOT_integer
  real(c_double) :: max_target_area  ! 0D_NOT_real
  type(array_descriptor_t), intent(in) :: w_to_surface
  real(rp) :: f_w_to_surface(3,3)
  real(c_double), pointer :: f_w_to_surface_ptr(:)
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  call c_f_pointer(orbit, f_orbit)
  !! general array (2D_NOT_real) in
  if (c_associated(w_to_surface%data_ptr)) then
    call c_f_pointer(w_to_surface%data_ptr, f_w_to_surface_ptr, [product(w_to_surface%dims(1:w_to_surface%rank))])
    call vec2mat(f_w_to_surface_ptr, f_w_to_surface)
  else
    f_w_to_surface_ptr => null()
  endif
  call point_photon_emission(f_ele, f_param, f_orbit, direction, max_target_area, &
      f_w_to_surface)

end subroutine
subroutine fortran_pointer_to_attribute (ele, attrib_name, do_allocation, a_ptr, err_flag, &
    err_print_flag, ix_attrib, do_unlink) bind(c)

  use bmad_struct, only: ele_struct
  use sim_utils_struct, only: all_pointer_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  character(kind=c_char) :: attrib_name(*)
  character(len=4096), target :: f_attrib_name
  logical(c_bool) :: do_allocation  ! 0D_NOT_logical
  logical :: f_do_allocation
  type(c_ptr), value :: a_ptr  ! 0D_NOT_type
  type(all_pointer_struct), pointer :: f_a_ptr
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  logical(c_bool), optional :: err_print_flag  ! 0D_NOT_logical
  logical, target :: f_err_print_flag
  logical, pointer :: f_err_print_flag_ptr
  integer(c_int) :: ix_attrib  ! 0D_NOT_integer
  logical(c_bool), optional :: do_unlink  ! 0D_NOT_logical
  logical, target :: f_do_unlink
  logical, pointer :: f_do_unlink_ptr
  call c_f_pointer(ele, f_ele)
  call to_f_str(attrib_name, f_attrib_name)
  f_do_allocation = do_allocation
  call c_f_pointer(a_ptr, f_a_ptr)
  call opt_logical_in(err_print_flag, f_err_print_flag, f_err_print_flag_ptr)
  call opt_logical_in(do_unlink, f_do_unlink, f_do_unlink_ptr)
  call pointer_to_attribute(f_ele, f_attrib_name, f_do_allocation, f_a_ptr, f_err_flag, &
      f_err_print_flag_ptr, ix_attrib, f_do_unlink_ptr)

  err_flag = f_err_flag
end subroutine
subroutine fortran_pointer_to_branch_given_ele (ele, branch_ptr) bind(c)

  use bmad_struct, only: branch_struct, ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr) :: branch_ptr  ! 0D_PTR_type
  type(branch_struct), pointer :: f_branch_ptr
  call c_f_pointer(ele, f_ele)
  nullify(f_branch_ptr)
  if (c_associated(branch_ptr))   call c_f_pointer(branch_ptr, f_branch_ptr)
  f_branch_ptr => pointer_to_branch(f_ele)

  ! out: f_branch_ptr 0D_PTR_type
  branch_ptr = c_loc(f_branch_ptr)
end subroutine
subroutine fortran_pointer_to_branch_given_name (branch_name, lat, parameter_is_branch0, &
    blank_branch, branch_ptr) bind(c)

  use bmad_struct, only: branch_struct, lat_struct
  character(kind=c_char) :: branch_name(*)
  character(len=4096), target :: f_branch_name
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  logical(c_bool), optional :: parameter_is_branch0  ! 0D_NOT_logical
  logical, target :: f_parameter_is_branch0
  logical, pointer :: f_parameter_is_branch0_ptr
  integer(c_int), optional :: blank_branch  ! 0D_NOT_integer
  type(c_ptr) :: branch_ptr  ! 0D_PTR_type
  type(branch_struct), pointer :: f_branch_ptr
  call to_f_str(branch_name, f_branch_name)
  call c_f_pointer(lat, f_lat)
  call opt_logical_in(parameter_is_branch0, f_parameter_is_branch0, f_parameter_is_branch0_ptr)
  nullify(f_branch_ptr)
  if (c_associated(branch_ptr))   call c_f_pointer(branch_ptr, f_branch_ptr)
  f_branch_ptr => pointer_to_branch(f_branch_name, f_lat, f_parameter_is_branch0_ptr, &
      blank_branch)

  ! out: f_branch_ptr 0D_PTR_type
  branch_ptr = c_loc(f_branch_ptr)
end subroutine
subroutine fortran_pointer_to_ele1 (lat, ix_ele, ix_branch, ele_ptr) bind(c)

  use bmad_struct, only: ele_struct, lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  integer(c_int) :: ix_ele  ! 0D_NOT_integer
  integer(c_int), optional :: ix_branch  ! 0D_NOT_integer
  type(c_ptr) :: ele_ptr  ! 0D_PTR_type
  type(ele_struct), pointer :: f_ele_ptr
  call c_f_pointer(lat, f_lat)
  nullify(f_ele_ptr)
  if (c_associated(ele_ptr))   call c_f_pointer(ele_ptr, f_ele_ptr)
  f_ele_ptr => pointer_to_ele(f_lat, ix_ele, ix_branch)

  ! out: f_ele_ptr 0D_PTR_type
  ele_ptr = c_loc(f_ele_ptr)
end subroutine
subroutine fortran_pointer_to_ele2 (lat, ele_loc, ele_ptr) bind(c)

  use bmad_struct, only: ele_struct, lat_ele_loc_struct, lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  type(c_ptr), value :: ele_loc  ! 0D_NOT_type
  type(lat_ele_loc_struct), pointer :: f_ele_loc
  type(c_ptr) :: ele_ptr  ! 0D_PTR_type
  type(ele_struct), pointer :: f_ele_ptr
  call c_f_pointer(lat, f_lat)
  call c_f_pointer(ele_loc, f_ele_loc)
  nullify(f_ele_ptr)
  if (c_associated(ele_ptr))   call c_f_pointer(ele_ptr, f_ele_ptr)
  f_ele_ptr => pointer_to_ele(f_lat, f_ele_loc)

  ! out: f_ele_ptr 0D_PTR_type
  ele_ptr = c_loc(f_ele_ptr)
end subroutine
subroutine fortran_pointer_to_ele3 (lat, ele_name, ele_ptr) bind(c)

  use bmad_struct, only: ele_struct, lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  character(kind=c_char) :: ele_name(*)
  character(len=4096), target :: f_ele_name
  type(c_ptr) :: ele_ptr  ! 0D_PTR_type
  type(ele_struct), pointer :: f_ele_ptr
  call c_f_pointer(lat, f_lat)
  call to_f_str(ele_name, f_ele_name)
  nullify(f_ele_ptr)
  if (c_associated(ele_ptr))   call c_f_pointer(ele_ptr, f_ele_ptr)
  f_ele_ptr => pointer_to_ele(f_lat, f_ele_name)

  ! out: f_ele_ptr 0D_PTR_type
  ele_ptr = c_loc(f_ele_ptr)
end subroutine
subroutine fortran_pointer_to_ele4 (lat, foreign_ele, ele_ptr) bind(c)

  use bmad_struct, only: ele_struct, lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  type(c_ptr), value :: foreign_ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_foreign_ele
  type(c_ptr) :: ele_ptr  ! 0D_PTR_type
  type(ele_struct), pointer :: f_ele_ptr
  call c_f_pointer(lat, f_lat)
  call c_f_pointer(foreign_ele, f_foreign_ele)
  nullify(f_ele_ptr)
  if (c_associated(ele_ptr))   call c_f_pointer(ele_ptr, f_ele_ptr)
  f_ele_ptr => pointer_to_ele(f_lat, f_foreign_ele)

  ! out: f_ele_ptr 0D_PTR_type
  ele_ptr = c_loc(f_ele_ptr)
end subroutine
subroutine fortran_pointer_to_element_at_s (branch, s, choose_max, err_flag, s_eff, position, &
    print_err, ele) bind(c)

  use bmad_struct, only: branch_struct, coord_struct, ele_struct
  type(c_ptr), value :: branch  ! 0D_NOT_type
  type(branch_struct), pointer :: f_branch
  real(c_double) :: s  ! 0D_NOT_real
  logical(c_bool) :: choose_max  ! 0D_NOT_logical
  logical :: f_choose_max
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  real(c_double) :: s_eff  ! 0D_NOT_real
  type(c_ptr), value :: position  ! 0D_NOT_type
  type(coord_struct), pointer :: f_position
  logical(c_bool), optional :: print_err  ! 0D_NOT_logical
  logical, target :: f_print_err
  logical, pointer :: f_print_err_ptr
  type(c_ptr) :: ele  ! 0D_PTR_type
  type(ele_struct), pointer :: f_ele
  call c_f_pointer(branch, f_branch)
  f_choose_max = choose_max
  nullify(f_position)
  if (c_associated(position))   call c_f_pointer(position, f_position)
  call opt_logical_in(print_err, f_print_err, f_print_err_ptr)
  nullify(f_ele)
  if (c_associated(ele))   call c_f_pointer(ele, f_ele)
  f_ele => pointer_to_element_at_s(f_branch, s, f_choose_max, f_err_flag, s_eff, f_position, &
      f_print_err_ptr)

  err_flag = f_err_flag
  ! out: f_ele 0D_PTR_type
  ele = c_loc(f_ele)
end subroutine
subroutine fortran_pointer_to_fibre (ele, assoc_fibre) bind(c)

  use bmad_struct, only: ele_struct
  use definition, only: fibre
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr) :: assoc_fibre  ! 0D_PTR_type
  type(fibre), pointer :: f_assoc_fibre
  call c_f_pointer(ele, f_ele)
  nullify(f_assoc_fibre)
  if (c_associated(assoc_fibre))   call c_f_pointer(assoc_fibre, f_assoc_fibre)
  f_assoc_fibre => pointer_to_fibre(f_ele)

  ! out: f_assoc_fibre 0D_PTR_type
  assoc_fibre = c_loc(f_assoc_fibre)
end subroutine
subroutine fortran_pointer_to_field_ele (ele, ix_field_ele, dz_offset, field_ele) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  integer(c_int) :: ix_field_ele  ! 0D_NOT_integer
  real(c_double) :: dz_offset  ! 0D_NOT_real
  type(c_ptr) :: field_ele  ! 0D_PTR_type
  type(ele_struct), pointer :: f_field_ele
  call c_f_pointer(ele, f_ele)
  nullify(f_field_ele)
  if (c_associated(field_ele))   call c_f_pointer(field_ele, f_field_ele)
  f_field_ele => pointer_to_field_ele(f_ele, ix_field_ele, dz_offset)

  ! out: f_field_ele 0D_PTR_type
  field_ele = c_loc(f_field_ele)
end subroutine
subroutine fortran_pointer_to_girder (ele, ix_slave_back, girder) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  integer(c_int) :: ix_slave_back  ! 0D_NOT_integer
  type(c_ptr) :: girder  ! 0D_PTR_type
  type(ele_struct), pointer :: f_girder
  call c_f_pointer(ele, f_ele)
  nullify(f_girder)
  if (c_associated(girder))   call c_f_pointer(girder, f_girder)
  f_girder => pointer_to_girder(f_ele, ix_slave_back)

  ! out: f_girder 0D_PTR_type
  girder = c_loc(f_girder)
end subroutine
subroutine fortran_pointer_to_indexed_attribute (ele, ix_attrib, do_allocation, a_ptr, &
    err_flag, err_print_flag) bind(c)

  use bmad_struct, only: ele_struct
  use sim_utils_struct, only: all_pointer_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  integer(c_int) :: ix_attrib  ! 0D_NOT_integer
  logical(c_bool) :: do_allocation  ! 0D_NOT_logical
  logical :: f_do_allocation
  type(c_ptr), value :: a_ptr  ! 0D_NOT_type
  type(all_pointer_struct), pointer :: f_a_ptr
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  logical(c_bool), optional :: err_print_flag  ! 0D_NOT_logical
  logical, target :: f_err_print_flag
  logical, pointer :: f_err_print_flag_ptr
  call c_f_pointer(ele, f_ele)
  f_do_allocation = do_allocation
  call c_f_pointer(a_ptr, f_a_ptr)
  call opt_logical_in(err_print_flag, f_err_print_flag, f_err_print_flag_ptr)
  call pointer_to_indexed_attribute(f_ele, ix_attrib, f_do_allocation, f_a_ptr, f_err_flag, &
      f_err_print_flag_ptr)

  err_flag = f_err_flag
end subroutine
subroutine fortran_pointer_to_lord (slave, ix_lord, control, ix_slave_back, lord_type, &
    ix_control, ix_ic, lord_ptr) bind(c)

  use bmad_struct, only: control_struct, ele_struct
  type(c_ptr), value :: slave  ! 0D_NOT_type
  type(ele_struct), pointer :: f_slave
  integer(c_int) :: ix_lord  ! 0D_NOT_integer
  type(c_ptr) :: control  ! 0D_PTR_type
  type(control_struct), pointer :: f_control
  integer(c_int) :: ix_slave_back  ! 0D_NOT_integer
  integer(c_int), optional :: lord_type  ! 0D_NOT_integer
  integer(c_int) :: ix_control  ! 0D_NOT_integer
  integer(c_int) :: ix_ic  ! 0D_NOT_integer
  type(c_ptr) :: lord_ptr  ! 0D_PTR_type
  type(ele_struct), pointer :: f_lord_ptr
  call c_f_pointer(slave, f_slave)
  nullify(f_control)
  if (c_associated(control))   call c_f_pointer(control, f_control)
  nullify(f_lord_ptr)
  if (c_associated(lord_ptr))   call c_f_pointer(lord_ptr, f_lord_ptr)
  f_lord_ptr => pointer_to_lord(f_slave, ix_lord, f_control, ix_slave_back, lord_type, &
      ix_control, ix_ic)

  ! out: f_control 0D_PTR_type
  control = c_loc(f_control)
  ! out: f_lord_ptr 0D_PTR_type
  lord_ptr = c_loc(f_lord_ptr)
end subroutine
subroutine fortran_pointer_to_multipass_lord (ele, ix_pass, super_lord, multi_lord) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  integer(c_int) :: ix_pass  ! 0D_NOT_integer
  type(c_ptr) :: super_lord  ! 0D_PTR_type
  type(ele_struct), pointer :: f_super_lord
  type(c_ptr) :: multi_lord  ! 0D_PTR_type
  type(ele_struct), pointer :: f_multi_lord
  call c_f_pointer(ele, f_ele)
  nullify(f_super_lord)
  if (c_associated(super_lord))   call c_f_pointer(super_lord, f_super_lord)
  nullify(f_multi_lord)
  if (c_associated(multi_lord))   call c_f_pointer(multi_lord, f_multi_lord)
  f_multi_lord => pointer_to_multipass_lord(f_ele, ix_pass, f_super_lord)

  ! out: f_super_lord 0D_PTR_type
  super_lord = c_loc(f_super_lord)
  ! out: f_multi_lord 0D_PTR_type
  multi_lord = c_loc(f_multi_lord)
end subroutine
subroutine fortran_pointer_to_next_ele (this_ele, offset, skip_beginning, follow_fork, &
    ix_multipass, next_ele) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: this_ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_this_ele
  integer(c_int), optional :: offset  ! 0D_NOT_integer
  logical(c_bool), optional :: skip_beginning  ! 0D_NOT_logical
  logical, target :: f_skip_beginning
  logical, pointer :: f_skip_beginning_ptr
  logical(c_bool), optional :: follow_fork  ! 0D_NOT_logical
  logical, target :: f_follow_fork
  logical, pointer :: f_follow_fork_ptr
  integer(c_int), optional :: ix_multipass  ! 0D_NOT_integer
  type(c_ptr) :: next_ele  ! 0D_PTR_type
  type(ele_struct), pointer :: f_next_ele
  call c_f_pointer(this_ele, f_this_ele)
  call opt_logical_in(skip_beginning, f_skip_beginning, f_skip_beginning_ptr)
  call opt_logical_in(follow_fork, f_follow_fork, f_follow_fork_ptr)
  nullify(f_next_ele)
  if (c_associated(next_ele))   call c_f_pointer(next_ele, f_next_ele)
  f_next_ele => pointer_to_next_ele(f_this_ele, offset, f_skip_beginning_ptr, &
      f_follow_fork_ptr, ix_multipass)

  ! out: f_next_ele 0D_PTR_type
  next_ele = c_loc(f_next_ele)
end subroutine
subroutine fortran_pointer_to_slave (lord, ix_slave, control, slave_type, ix_lord_back, &
    ix_control, ix_ic, slave_ptr) bind(c)

  use bmad_struct, only: control_struct, ele_struct
  type(c_ptr), value :: lord  ! 0D_NOT_type
  type(ele_struct), pointer :: f_lord
  integer(c_int) :: ix_slave  ! 0D_NOT_integer
  type(c_ptr) :: control  ! 0D_PTR_type
  type(control_struct), pointer :: f_control
  integer(c_int), optional :: slave_type  ! 0D_NOT_integer
  integer(c_int) :: ix_lord_back  ! 0D_NOT_integer
  integer(c_int) :: ix_control  ! 0D_NOT_integer
  integer(c_int) :: ix_ic  ! 0D_NOT_integer
  type(c_ptr) :: slave_ptr  ! 0D_PTR_type
  type(ele_struct), pointer :: f_slave_ptr
  call c_f_pointer(lord, f_lord)
  nullify(f_control)
  if (c_associated(control))   call c_f_pointer(control, f_control)
  nullify(f_slave_ptr)
  if (c_associated(slave_ptr))   call c_f_pointer(slave_ptr, f_slave_ptr)
  f_slave_ptr => pointer_to_slave(f_lord, ix_slave, f_control, slave_type, ix_lord_back, &
      ix_control, ix_ic)

  ! out: f_control 0D_PTR_type
  control = c_loc(f_control)
  ! out: f_slave_ptr 0D_PTR_type
  slave_ptr = c_loc(f_slave_ptr)
end subroutine
subroutine fortran_pointer_to_super_lord (slave, control, ix_slave_back, ix_control, ix_ic, &
    lord_type, lord_ptr) bind(c)

  use bmad_struct, only: control_struct, ele_struct
  type(c_ptr), value :: slave  ! 0D_NOT_type
  type(ele_struct), pointer :: f_slave
  type(c_ptr) :: control  ! 0D_PTR_type
  type(control_struct), pointer :: f_control
  integer(c_int) :: ix_slave_back  ! 0D_NOT_integer
  integer(c_int) :: ix_control  ! 0D_NOT_integer
  integer(c_int) :: ix_ic  ! 0D_NOT_integer
  integer(c_int), optional :: lord_type  ! 0D_NOT_integer
  type(c_ptr) :: lord_ptr  ! 0D_PTR_type
  type(ele_struct), pointer :: f_lord_ptr
  call c_f_pointer(slave, f_slave)
  nullify(f_control)
  if (c_associated(control))   call c_f_pointer(control, f_control)
  nullify(f_lord_ptr)
  if (c_associated(lord_ptr))   call c_f_pointer(lord_ptr, f_lord_ptr)
  f_lord_ptr => pointer_to_super_lord(f_slave, f_control, ix_slave_back, ix_control, ix_ic, &
      lord_type)

  ! out: f_control 0D_PTR_type
  control = c_loc(f_control)
  ! out: f_lord_ptr 0D_PTR_type
  lord_ptr = c_loc(f_lord_ptr)
end subroutine
subroutine fortran_pointer_to_surface_displacement_pt (ele, nearest, x, y, ix, iy, extend_grid, &
    xx, yy, pt) bind(c)

  use bmad_struct, only: ele_struct, surface_displacement_pt_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  logical(c_bool) :: nearest  ! 0D_NOT_logical
  logical :: f_nearest
  real(c_double) :: x  ! 0D_NOT_real
  real(c_double) :: y  ! 0D_NOT_real
  integer(c_int) :: ix  ! 0D_NOT_integer
  integer(c_int) :: iy  ! 0D_NOT_integer
  logical(c_bool), optional :: extend_grid  ! 0D_NOT_logical
  logical, target :: f_extend_grid
  logical, pointer :: f_extend_grid_ptr
  real(c_double) :: xx  ! 0D_NOT_real
  real(c_double) :: yy  ! 0D_NOT_real
  type(c_ptr) :: pt  ! 0D_PTR_type
  type(surface_displacement_pt_struct), pointer :: f_pt
  call c_f_pointer(ele, f_ele)
  f_nearest = nearest
  call opt_logical_in(extend_grid, f_extend_grid, f_extend_grid_ptr)
  nullify(f_pt)
  if (c_associated(pt))   call c_f_pointer(pt, f_pt)
  f_pt => pointer_to_surface_displacement_pt(f_ele, f_nearest, x, y, ix, iy, f_extend_grid_ptr, &
      xx, yy)

  ! out: f_pt 0D_PTR_type
  pt = c_loc(f_pt)
end subroutine
subroutine fortran_pointer_to_surface_segmented_pt (ele, nearest, x, y, ix, iy, extend_grid, &
    xx, yy, pt) bind(c)

  use bmad_struct, only: ele_struct, surface_segmented_pt_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  logical(c_bool) :: nearest  ! 0D_NOT_logical
  logical :: f_nearest
  real(c_double) :: x  ! 0D_NOT_real
  real(c_double) :: y  ! 0D_NOT_real
  integer(c_int) :: ix  ! 0D_NOT_integer
  integer(c_int) :: iy  ! 0D_NOT_integer
  logical(c_bool), optional :: extend_grid  ! 0D_NOT_logical
  logical, target :: f_extend_grid
  logical, pointer :: f_extend_grid_ptr
  real(c_double) :: xx  ! 0D_NOT_real
  real(c_double) :: yy  ! 0D_NOT_real
  type(c_ptr) :: pt  ! 0D_PTR_type
  type(surface_segmented_pt_struct), pointer :: f_pt
  call c_f_pointer(ele, f_ele)
  f_nearest = nearest
  call opt_logical_in(extend_grid, f_extend_grid, f_extend_grid_ptr)
  nullify(f_pt)
  if (c_associated(pt))   call c_f_pointer(pt, f_pt)
  f_pt => pointer_to_surface_segmented_pt(f_ele, f_nearest, x, y, ix, iy, f_extend_grid_ptr, &
      xx, yy)

  ! out: f_pt 0D_PTR_type
  pt = c_loc(f_pt)
end subroutine
subroutine fortran_pointer_to_wake_ele (ele, delta_s, wake_ele) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  real(c_double) :: delta_s  ! 0D_NOT_real
  type(c_ptr) :: wake_ele  ! 0D_PTR_type
  type(ele_struct), pointer :: f_wake_ele
  call c_f_pointer(ele, f_ele)
  nullify(f_wake_ele)
  if (c_associated(wake_ele))   call c_f_pointer(wake_ele, f_wake_ele)
  f_wake_ele => pointer_to_wake_ele(f_ele, delta_s)

  ! out: f_wake_ele 0D_PTR_type
  wake_ele = c_loc(f_wake_ele)
end subroutine
subroutine fortran_pointer_to_wall3d (ele, ix_wall, ds_offset, is_branch_wall, wall3d) bind(c)

  use bmad_struct, only: ele_struct, wall3d_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  integer(c_int), optional :: ix_wall  ! 0D_NOT_integer
  real(c_double) :: ds_offset  ! 0D_NOT_real
  logical(c_bool) :: is_branch_wall  ! 0D_NOT_logical
  logical :: f_is_branch_wall
  type(c_ptr) :: wall3d  ! 0D_PTR_type
  type(wall3d_struct), pointer :: f_wall3d
  call c_f_pointer(ele, f_ele)
  nullify(f_wall3d)
  if (c_associated(wall3d))   call c_f_pointer(wall3d, f_wall3d)
  f_wall3d => pointer_to_wall3d(f_ele, ix_wall, ds_offset, f_is_branch_wall)

  is_branch_wall = f_is_branch_wall
  ! out: f_wall3d 0D_PTR_type
  wall3d = c_loc(f_wall3d)
end subroutine
subroutine fortran_pointers_to_attribute (lat, ele_name, attrib_name, do_allocation, ptr_array, &
    err_flag, err_print_flag, eles, ix_attrib, do_unlink) bind(c)

  use bmad_struct, only: ele_pointer_struct, lat_struct
  use sim_utils_struct, only: all_pointer_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  character(kind=c_char) :: ele_name(*)
  character(len=4096), target :: f_ele_name
  character(kind=c_char) :: attrib_name(*)
  character(len=4096), target :: f_attrib_name
  logical(c_bool) :: do_allocation  ! 0D_NOT_logical
  logical :: f_do_allocation
  type(c_ptr), intent(in), value :: ptr_array
  type(all_pointer_struct_container_alloc), pointer :: f_ptr_array
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  logical(c_bool), optional :: err_print_flag  ! 0D_NOT_logical
  logical, target :: f_err_print_flag
  logical, pointer :: f_err_print_flag_ptr
  type(c_ptr), intent(in), value :: eles
  type(ele_pointer_struct_container_alloc), pointer :: f_eles
  integer(c_int) :: ix_attrib  ! 0D_NOT_integer
  logical(c_bool), optional :: do_unlink  ! 0D_NOT_logical
  logical, target :: f_do_unlink
  logical, pointer :: f_do_unlink_ptr
  call c_f_pointer(lat, f_lat)
  call to_f_str(ele_name, f_ele_name)
  call to_f_str(attrib_name, f_attrib_name)
  f_do_allocation = do_allocation
  nullify(f_ptr_array)
  if (c_associated(ptr_array))   call c_f_pointer(ptr_array, f_ptr_array)
  call opt_logical_in(err_print_flag, f_err_print_flag, f_err_print_flag_ptr)
  nullify(f_eles)
  if (c_associated(eles))   call c_f_pointer(eles, f_eles)
  call opt_logical_in(do_unlink, f_do_unlink, f_do_unlink_ptr)
  call pointers_to_attribute(f_lat, f_ele_name, f_attrib_name, f_do_allocation, &
      f_ptr_array%data, f_err_flag, f_err_print_flag_ptr, f_eles%data, ix_attrib, &
      f_do_unlink_ptr)

  err_flag = f_err_flag
end subroutine
subroutine fortran_polar_to_spinor (polar, spinor) bind(c)

  use bmad_struct, only: spin_polar_struct
  type(c_ptr), value :: polar  ! 0D_NOT_type
  type(spin_polar_struct), pointer :: f_polar
  type(array_descriptor_t), intent(in) :: spinor
  complex(rp) :: f_spinor(2)
  complex(c_double_complex), pointer :: f_spinor_ptr(:)
  call c_f_pointer(polar, f_polar)
  !! general array (1D_NOT_complex) out
  if (c_associated(spinor%data_ptr)) then
    call c_f_pointer(spinor%data_ptr, f_spinor_ptr, [spinor%dims(1)])
    ! output-only
  else
    f_spinor_ptr => null()
  endif
  f_spinor = polar_to_spinor(f_polar)

  ! out: f_spinor 1D_NOT_complex
  if (c_associated(spinor%data_ptr)) then
    call c_f_pointer(spinor%data_ptr, f_spinor_ptr, [spinor%dims(1)])
    f_spinor_ptr = f_spinor(:)
  endif
end subroutine
subroutine fortran_polar_to_vec (polar, vec) bind(c)

  use bmad_struct, only: spin_polar_struct
  type(c_ptr), value :: polar  ! 0D_NOT_type
  type(spin_polar_struct), pointer :: f_polar
  type(array_descriptor_t), intent(in) :: vec
  real(rp) :: f_vec(3)
  real(c_double), pointer :: f_vec_ptr(:)
  call c_f_pointer(polar, f_polar)
  !! general array (1D_NOT_real) out
  if (c_associated(vec%data_ptr)) then
    call c_f_pointer(vec%data_ptr, f_vec_ptr, [vec%dims(1)])
    ! output-only
  else
    f_vec_ptr => null()
  endif
  f_vec = polar_to_vec(f_polar)

  ! out: f_vec 1D_NOT_real
  if (c_associated(vec%data_ptr)) then
    call c_f_pointer(vec%data_ptr, f_vec_ptr, [vec%dims(1)])
    f_vec_ptr = f_vec(:)
  endif
end subroutine
subroutine fortran_print_mesh3d (mesh3d) bind(c)

  use open_spacecharge_mod, only: mesh3d_struct
  type(c_ptr), value :: mesh3d  ! 0D_NOT_type
  type(mesh3d_struct), pointer :: f_mesh3d
  call c_f_pointer(mesh3d, f_mesh3d)
  call print_mesh3d(f_mesh3d)

end subroutine
subroutine fortran_prob_x_diffuse (x, d_param, surface, prob_x) bind(c)

  use photon_reflection_mod, only: diffuse_param_struct
  use bmad_struct, only: photon_reflect_surface_struct
  real(c_double) :: x  ! 0D_NOT_real
  type(c_ptr), value :: d_param  ! 0D_NOT_type
  type(diffuse_param_struct), pointer :: f_d_param
  type(c_ptr), value :: surface  ! 0D_NOT_type
  type(photon_reflect_surface_struct), pointer :: f_surface
  real(c_double) :: prob_x  ! 0D_NOT_real
  call c_f_pointer(d_param, f_d_param)
  call c_f_pointer(surface, f_surface)
  prob_x = prob_x_diffuse(x, f_d_param, f_surface)

end subroutine
subroutine fortran_project_emit_to_xyz (ring, ix, mode, sigma_x, sigma_y, sigma_z) bind(c)

  use bmad_struct, only: lat_struct, normal_modes_struct
  type(c_ptr), value :: ring  ! 0D_NOT_type
  type(lat_struct), pointer :: f_ring
  integer(c_int) :: ix  ! 0D_NOT_integer
  type(c_ptr), value :: mode  ! 0D_NOT_type
  type(normal_modes_struct), pointer :: f_mode
  real(c_double) :: sigma_x  ! 0D_NOT_real
  real(c_double) :: sigma_y  ! 0D_NOT_real
  real(c_double) :: sigma_z  ! 0D_NOT_real
  call c_f_pointer(ring, f_ring)
  call c_f_pointer(mode, f_mode)
  call project_emit_to_xyz(f_ring, ix, f_mode, sigma_x, sigma_y, sigma_z)

end subroutine
subroutine fortran_propagate_part_way (orb_start, param, pt, info, z_here, runt) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct
  use rad_int_common, only: rad_int_info_struct, rad_int_track_point_struct
  type(c_ptr), value :: orb_start  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orb_start
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  type(c_ptr), value :: pt  ! 0D_NOT_type
  type(rad_int_track_point_struct), pointer :: f_pt
  type(c_ptr), value :: info  ! 0D_NOT_type
  type(rad_int_info_struct), pointer :: f_info
  real(c_double) :: z_here  ! 0D_NOT_real
  type(c_ptr), value :: runt  ! 0D_NOT_type
  type(ele_struct), pointer :: f_runt
  call c_f_pointer(orb_start, f_orb_start)
  call c_f_pointer(param, f_param)
  call c_f_pointer(pt, f_pt)
  call c_f_pointer(info, f_info)
  call c_f_pointer(runt, f_runt)
  call propagate_part_way(f_orb_start, f_param, f_pt, f_info, z_here, f_runt)

end subroutine
subroutine fortran_psi_prime_sca (t, p, dpdt, args) bind(c)

  real(c_double) :: t  ! 0D_NOT_real
  real(c_double) :: p  ! 0D_NOT_real
  real(c_double) :: dpdt  ! 0D_NOT_real
  type(array_descriptor_t), intent(in) :: args
  real(rp) :: f_args(1:8)
  real(c_double), pointer :: f_args_ptr(:)
  !! general array (1D_NOT_real) in
  if (c_associated(args%data_ptr)) then
    call c_f_pointer(args%data_ptr, f_args_ptr, [args%dims(1)])
    f_args = f_args_ptr(:)
  else
    f_args_ptr => null()
  endif
  call psi_prime_sca(t, p, dpdt, f_args)

end subroutine
subroutine fortran_ptc_bookkeeper (lat) bind(c)

  use bmad_struct, only: lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  call c_f_pointer(lat, f_lat)
  call ptc_bookkeeper(f_lat)

end subroutine
subroutine fortran_ptc_calculate_tracking_step_size (ptc_layout, kl_max, ds_max, even_steps, &
    r_typical, dx_tol_bend, use_2nd_order, crossover, crossover_wiggler) bind(c)

  use definition, only: layout
  type(c_ptr), value :: ptc_layout  ! 0D_NOT_type
  type(layout), pointer :: f_ptc_layout
  real(c_double) :: kl_max  ! 0D_NOT_real
  real(c_double), optional :: ds_max  ! 0D_NOT_real
  type(c_ptr), intent(in), value :: even_steps
  type(logical_container_alloc), pointer :: f_even_steps
  real(c_double), optional :: r_typical  ! 0D_NOT_real
  real(c_double), optional :: dx_tol_bend  ! 0D_NOT_real
  logical(c_bool), optional :: use_2nd_order  ! 0D_NOT_logical
  logical, target :: f_use_2nd_order
  logical, pointer :: f_use_2nd_order_ptr
  type(array_descriptor_t), intent(in) :: crossover
  integer :: f_crossover(2)
  integer(c_int), pointer :: f_crossover_ptr(:)
  type(array_descriptor_t), intent(in) :: crossover_wiggler
  integer :: f_crossover_wiggler(2)
  integer(c_int), pointer :: f_crossover_wiggler_ptr(:)
  call c_f_pointer(ptc_layout, f_ptc_layout)
  nullify(f_even_steps)
  if (c_associated(even_steps))   call c_f_pointer(even_steps, f_even_steps)
  call opt_logical_in(use_2nd_order, f_use_2nd_order, f_use_2nd_order_ptr)
  !! general array (1D_NOT_integer) in
  if (c_associated(crossover%data_ptr)) then
    call c_f_pointer(crossover%data_ptr, f_crossover_ptr, [crossover%dims(1)])
    f_crossover = f_crossover_ptr(:)
  else
    f_crossover_ptr => null()
  endif
  !! general array (1D_NOT_integer) in
  if (c_associated(crossover_wiggler%data_ptr)) then
    call c_f_pointer(crossover_wiggler%data_ptr, f_crossover_wiggler_ptr, [crossover_wiggler%dims(1)])
    f_crossover_wiggler = f_crossover_wiggler_ptr(:)
  else
    f_crossover_wiggler_ptr => null()
  endif
  call ptc_calculate_tracking_step_size(f_ptc_layout, kl_max, ds_max, f_even_steps%data, &
      r_typical, dx_tol_bend, f_use_2nd_order_ptr, f_crossover, f_crossover_wiggler)

end subroutine
subroutine fortran_ptc_check_for_lost_particle (state, ptc_fibre, do_reset) bind(c)

  use definition, only: fibre
  integer(c_int) :: state  ! 0D_NOT_integer
  type(c_ptr) :: ptc_fibre  ! 0D_PTR_type
  type(fibre), pointer :: f_ptc_fibre
  logical(c_bool) :: do_reset  ! 0D_NOT_logical
  logical :: f_do_reset
  nullify(f_ptc_fibre)
  if (c_associated(ptc_fibre))   call c_f_pointer(ptc_fibre, f_ptc_fibre)
  f_do_reset = do_reset
  call ptc_check_for_lost_particle(state, f_ptc_fibre, f_do_reset)

  ! out: f_ptc_fibre 0D_PTR_type
  ptc_fibre = c_loc(f_ptc_fibre)
end subroutine
subroutine fortran_ptc_closed_orbit_calc (branch, closed_orbit, radiation_damping_on) bind(c)

  use bmad_struct, only: branch_struct, coord_struct
  type(c_ptr), value :: branch  ! 0D_NOT_type
  type(branch_struct), pointer :: f_branch
  type(c_ptr), intent(in), value :: closed_orbit
  type(coord_struct_container_alloc), pointer :: f_closed_orbit
  logical(c_bool), optional :: radiation_damping_on  ! 0D_NOT_logical
  logical, target :: f_radiation_damping_on
  logical, pointer :: f_radiation_damping_on_ptr
  call c_f_pointer(branch, f_branch)
  nullify(f_closed_orbit)
  if (c_associated(closed_orbit))   call c_f_pointer(closed_orbit, f_closed_orbit)
  call opt_logical_in(radiation_damping_on, f_radiation_damping_on, f_radiation_damping_on_ptr)
  call ptc_closed_orbit_calc(f_branch, f_closed_orbit%data, f_radiation_damping_on_ptr)

end subroutine
subroutine fortran_ptc_emit_calc (ele, norm_mode, sigma_mat, closed_orb) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, normal_modes_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: norm_mode  ! 0D_NOT_type
  type(normal_modes_struct), pointer :: f_norm_mode
  type(array_descriptor_t), intent(in) :: sigma_mat
  real(rp) :: f_sigma_mat(6,6)
  real(c_double), pointer :: f_sigma_mat_ptr(:)
  type(c_ptr), value :: closed_orb  ! 0D_NOT_type
  type(coord_struct), pointer :: f_closed_orb
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(norm_mode, f_norm_mode)
  !! general array (2D_NOT_real) inout
  if (c_associated(sigma_mat%data_ptr)) then
    call c_f_pointer(sigma_mat%data_ptr, f_sigma_mat_ptr, [product(sigma_mat%dims(1:sigma_mat%rank))])
    call vec2mat(f_sigma_mat_ptr, f_sigma_mat)
  else
    f_sigma_mat_ptr => null()
  endif
  call c_f_pointer(closed_orb, f_closed_orb)
  call ptc_emit_calc(f_ele, f_norm_mode, f_sigma_mat, f_closed_orb)

end subroutine
subroutine fortran_ptc_kill_map_with_radiation (rad_map) bind(c)

  use ptc_map_with_radiation_mod, only: ptc_rad_map_struct
  type(c_ptr), value :: rad_map  ! 0D_NOT_type
  type(ptc_rad_map_struct), pointer :: f_rad_map
  call c_f_pointer(rad_map, f_rad_map)
  call ptc_kill_map_with_radiation(f_rad_map)

end subroutine
subroutine fortran_ptc_layouts_resplit (dKL_max, l_max, l_max_drift_only, bend_dorb, sex_dx, &
    even, crossover, crossover_wiggler) bind(c)

  real(c_double) :: dKL_max  ! 0D_NOT_real
  real(c_double) :: l_max  ! 0D_NOT_real
  logical(c_bool) :: l_max_drift_only  ! 0D_NOT_logical
  logical :: f_l_max_drift_only
  real(c_double) :: bend_dorb  ! 0D_NOT_real
  real(c_double) :: sex_dx  ! 0D_NOT_real
  logical(c_bool), optional :: even  ! 0D_NOT_logical
  logical, target :: f_even
  logical, pointer :: f_even_ptr
  type(array_descriptor_t), intent(in) :: crossover
  integer :: f_crossover(2)
  integer(c_int), pointer :: f_crossover_ptr(:)
  type(array_descriptor_t), intent(in) :: crossover_wiggler
  integer :: f_crossover_wiggler(2)
  integer(c_int), pointer :: f_crossover_wiggler_ptr(:)
  f_l_max_drift_only = l_max_drift_only
  call opt_logical_in(even, f_even, f_even_ptr)
  !! general array (1D_NOT_integer) in
  if (c_associated(crossover%data_ptr)) then
    call c_f_pointer(crossover%data_ptr, f_crossover_ptr, [crossover%dims(1)])
    f_crossover = f_crossover_ptr(:)
  else
    f_crossover_ptr => null()
  endif
  !! general array (1D_NOT_integer) in
  if (c_associated(crossover_wiggler%data_ptr)) then
    call c_f_pointer(crossover_wiggler%data_ptr, f_crossover_wiggler_ptr, [crossover_wiggler%dims(1)])
    f_crossover_wiggler = f_crossover_wiggler_ptr(:)
  else
    f_crossover_wiggler_ptr => null()
  endif
  call ptc_layouts_resplit(dKL_max, l_max, f_l_max_drift_only, bend_dorb, sex_dx, f_even_ptr, &
      f_crossover, f_crossover_wiggler)

end subroutine
subroutine fortran_ptc_linear_isf_calc (branch, ele_isf) bind(c)

  use bmad_struct, only: branch_struct, linear_ele_isf_struct
  type(c_ptr), value :: branch  ! 0D_NOT_type
  type(branch_struct), pointer :: f_branch
  type(c_ptr), intent(in), value :: ele_isf
  type(linear_ele_isf_struct_container_alloc), pointer :: f_ele_isf
  call c_f_pointer(branch, f_branch)
  nullify(f_ele_isf)
  if (c_associated(ele_isf))   call c_f_pointer(ele_isf, f_ele_isf)
  call ptc_linear_isf_calc(f_branch, f_ele_isf%data)

end subroutine
subroutine fortran_ptc_one_turn_mat_and_closed_orbit_calc (branch, pz) bind(c)

  use bmad_struct, only: branch_struct
  type(c_ptr), value :: branch  ! 0D_NOT_type
  type(branch_struct), pointer :: f_branch
  real(c_double), optional :: pz  ! 0D_NOT_real
  call c_f_pointer(branch, f_branch)
  call ptc_one_turn_mat_and_closed_orbit_calc(f_branch, pz)

end subroutine
subroutine fortran_ptc_ran_seed_put (iseed) bind(c)

  integer(c_int) :: iseed  ! 0D_NOT_integer
  call ptc_ran_seed_put(iseed)

end subroutine
subroutine fortran_ptc_read_flat_file (flat_file, err_flag, lat, create_end_marker, from_mad) &
    bind(c)

  use bmad_struct, only: lat_struct
  type(c_ptr), intent(in), value :: flat_file
  type(character_container_alloc), pointer :: f_flat_file
  character(200), allocatable :: f_flat_file_local(:)
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  logical(c_bool), optional :: create_end_marker  ! 0D_NOT_logical
  logical, target :: f_create_end_marker
  logical, pointer :: f_create_end_marker_ptr
  logical(c_bool), optional :: from_mad  ! 0D_NOT_logical
  logical, target :: f_from_mad
  logical, pointer :: f_from_mad_ptr
  nullify(f_flat_file)
  if (c_associated(flat_file))   call c_f_pointer(flat_file, f_flat_file)
  if (associated(f_flat_file)) then
    if (allocated(f_flat_file%data)) then
      allocate(f_flat_file_local, mold=f_flat_file%data)
      f_flat_file_local = f_flat_file%data
    endif
  endif
  nullify(f_lat)
  if (c_associated(lat))   call c_f_pointer(lat, f_lat)
  call opt_logical_in(create_end_marker, f_create_end_marker, f_create_end_marker_ptr)
  call opt_logical_in(from_mad, f_from_mad, f_from_mad_ptr)
  call ptc_read_flat_file(f_flat_file_local, f_err_flag, f_lat, f_create_end_marker_ptr, &
      f_from_mad_ptr)

  !! copy allocatable character result into container
  if (associated(f_flat_file)) then
    if (allocated(f_flat_file_local)) then
      if (allocated(f_flat_file%data)) deallocate(f_flat_file%data)
      allocate(f_flat_file%data, source=f_flat_file_local)
    endif
  endif
  err_flag = f_err_flag
end subroutine
subroutine fortran_ptc_read_map_with_radiation (rad_map, err_flag, file_name, file_unit) &
    bind(c)

  use ptc_map_with_radiation_mod, only: ptc_rad_map_struct
  type(c_ptr), value :: rad_map  ! 0D_NOT_type
  type(ptc_rad_map_struct), pointer :: f_rad_map
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  character(kind=c_char), optional :: file_name(*)
  character(len=4096), target :: f_file_name
  character(len=4096), pointer :: f_file_name_call_ptr
  integer(c_int), optional :: file_unit  ! 0D_NOT_integer
  call c_f_pointer(rad_map, f_rad_map)
  call opt_str_in(file_name, f_file_name, f_file_name_call_ptr, .true.)
  call ptc_read_map_with_radiation(f_rad_map, f_err_flag, f_file_name_call_ptr, file_unit)

  err_flag = f_err_flag
end subroutine
subroutine fortran_ptc_set_rf_state_for_c_normal (nocavity) bind(c)

  logical(c_bool) :: nocavity  ! 0D_NOT_logical
  logical :: f_nocavity
  f_nocavity = nocavity
  call ptc_set_rf_state_for_c_normal(f_nocavity)

end subroutine
subroutine fortran_ptc_set_taylor_order_if_needed () bind(c)

  call ptc_set_taylor_order_if_needed()

end subroutine
subroutine fortran_ptc_setup_map_with_radiation (rad_map, ele1, ele2, map_order, &
    include_damping, create_symplectic_map, orbit1, err_flag) bind(c)

  use ptc_map_with_radiation_mod, only: ptc_rad_map_struct
  use bmad_struct, only: coord_struct, ele_struct
  type(c_ptr), value :: rad_map  ! 0D_NOT_type
  type(ptc_rad_map_struct), pointer :: f_rad_map
  type(c_ptr), value :: ele1  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele1
  type(c_ptr), value :: ele2  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele2
  integer(c_int), optional :: map_order  ! 0D_NOT_integer
  logical(c_bool), optional :: include_damping  ! 0D_NOT_logical
  logical, target :: f_include_damping
  logical, pointer :: f_include_damping_ptr
  logical(c_bool), optional :: create_symplectic_map  ! 0D_NOT_logical
  logical, target :: f_create_symplectic_map
  logical, pointer :: f_create_symplectic_map_ptr
  type(c_ptr), value :: orbit1  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit1
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call c_f_pointer(rad_map, f_rad_map)
  call c_f_pointer(ele1, f_ele1)
  nullify(f_ele2)
  if (c_associated(ele2))   call c_f_pointer(ele2, f_ele2)
  call opt_logical_in(include_damping, f_include_damping, f_include_damping_ptr)
  call opt_logical_in(create_symplectic_map, f_create_symplectic_map, f_create_symplectic_map_ptr)
  nullify(f_orbit1)
  if (c_associated(orbit1))   call c_f_pointer(orbit1, f_orbit1)
  call ptc_setup_map_with_radiation(f_rad_map, f_ele1, f_ele2, map_order, &
      f_include_damping_ptr, f_create_symplectic_map_ptr, f_orbit1, f_err_flag)

  err_flag = f_err_flag
end subroutine
subroutine fortran_ptc_spin_calc (ele, norm_mode, sigma_mat, closed_orb) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, normal_modes_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: norm_mode  ! 0D_NOT_type
  type(normal_modes_struct), pointer :: f_norm_mode
  type(array_descriptor_t), intent(in) :: sigma_mat
  real(rp) :: f_sigma_mat(6,6)
  real(c_double), pointer :: f_sigma_mat_ptr(:)
  type(c_ptr), value :: closed_orb  ! 0D_NOT_type
  type(coord_struct), pointer :: f_closed_orb
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(norm_mode, f_norm_mode)
  !! general array (2D_NOT_real) inout
  if (c_associated(sigma_mat%data_ptr)) then
    call c_f_pointer(sigma_mat%data_ptr, f_sigma_mat_ptr, [product(sigma_mat%dims(1:sigma_mat%rank))])
    call vec2mat(f_sigma_mat_ptr, f_sigma_mat)
  else
    f_sigma_mat_ptr => null()
  endif
  call c_f_pointer(closed_orb, f_closed_orb)
  call ptc_spin_calc(f_ele, f_norm_mode, f_sigma_mat, f_closed_orb)

end subroutine
subroutine fortran_ptc_spin_matching_calc (branch, match_info) bind(c)

  use bmad_struct, only: branch_struct, spin_matching_struct
  type(c_ptr), value :: branch  ! 0D_NOT_type
  type(branch_struct), pointer :: f_branch
  type(c_ptr), intent(in), value :: match_info
  type(spin_matching_struct_container_alloc), pointer :: f_match_info
  call c_f_pointer(branch, f_branch)
  nullify(f_match_info)
  if (c_associated(match_info))   call c_f_pointer(match_info, f_match_info)
  call ptc_spin_matching_calc(f_branch, f_match_info%data)

end subroutine
subroutine fortran_ptc_track_all (branch, orbit, track_state, err_flag) bind(c)

  use bmad_struct, only: branch_struct, coord_struct
  type(c_ptr), value :: branch  ! 0D_NOT_type
  type(branch_struct), pointer :: f_branch
  type(c_ptr), intent(in), value :: orbit
  type(coord_struct_container_alloc), pointer :: f_orbit
  integer(c_int) :: track_state  ! 0D_NOT_integer
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call c_f_pointer(branch, f_branch)
  nullify(f_orbit)
  if (c_associated(orbit))   call c_f_pointer(orbit, f_orbit)
  call ptc_track_all(f_branch, f_orbit%data, track_state, f_err_flag)

  err_flag = f_err_flag
end subroutine
subroutine fortran_ptc_track_map_with_radiation (orbit, rad_map, rad_damp, rad_fluct) bind(c)

  use bmad_struct, only: coord_struct
  use ptc_map_with_radiation_mod, only: ptc_rad_map_struct
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  type(c_ptr), value :: rad_map  ! 0D_NOT_type
  type(ptc_rad_map_struct), pointer :: f_rad_map
  logical(c_bool), optional :: rad_damp  ! 0D_NOT_logical
  logical, target :: f_rad_damp
  logical, pointer :: f_rad_damp_ptr
  logical(c_bool), optional :: rad_fluct  ! 0D_NOT_logical
  logical, target :: f_rad_fluct
  logical, pointer :: f_rad_fluct_ptr
  call c_f_pointer(orbit, f_orbit)
  call c_f_pointer(rad_map, f_rad_map)
  call opt_logical_in(rad_damp, f_rad_damp, f_rad_damp_ptr)
  call opt_logical_in(rad_fluct, f_rad_fluct, f_rad_fluct_ptr)
  call ptc_track_map_with_radiation(f_orbit, f_rad_map, f_rad_damp_ptr, f_rad_fluct_ptr)

end subroutine
subroutine fortran_ptc_transfer_map_with_spin (branch, t_map, s_map, orb0, err_flag, ix1, ix2, &
    one_turn, unit_start) bind(c)

  use bmad_struct, only: branch_struct, coord_struct, taylor_struct
  type(c_ptr), value :: branch  ! 0D_NOT_type
  type(branch_struct), pointer :: f_branch
  type(array_descriptor_t), intent(in) :: t_map
  type(taylor_struct), pointer :: f_t_map(:)
  type(taylor_struct), pointer :: f_t_map_ptr(:)
  type(array_descriptor_t), intent(in) :: s_map
  type(taylor_struct), pointer :: f_s_map(:)
  type(taylor_struct), pointer :: f_s_map_ptr(:)
  type(c_ptr), value :: orb0  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orb0
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  integer(c_int), optional :: ix1  ! 0D_NOT_integer
  integer(c_int), optional :: ix2  ! 0D_NOT_integer
  logical(c_bool), optional :: one_turn  ! 0D_NOT_logical
  logical, target :: f_one_turn
  logical, pointer :: f_one_turn_ptr
  logical(c_bool), optional :: unit_start  ! 0D_NOT_logical
  logical, target :: f_unit_start
  logical, pointer :: f_unit_start_ptr
  call c_f_pointer(branch, f_branch)
  !! type array (1D_NOT_type)
  if (c_associated(t_map%data_ptr)) then
    call c_f_pointer(t_map%data_ptr, f_t_map_ptr, [t_map%dims(1)])
    f_t_map => f_t_map_ptr
  else
    f_t_map => null()
  endif
  !! type array (1D_NOT_type)
  if (c_associated(s_map%data_ptr)) then
    call c_f_pointer(s_map%data_ptr, f_s_map_ptr, [s_map%dims(1)])
    f_s_map => f_s_map_ptr
  else
    f_s_map => null()
  endif
  call c_f_pointer(orb0, f_orb0)
  call opt_logical_in(one_turn, f_one_turn, f_one_turn_ptr)
  call opt_logical_in(unit_start, f_unit_start, f_unit_start_ptr)
  call ptc_transfer_map_with_spin(f_branch, f_t_map, f_s_map, f_orb0, f_err_flag, ix1, ix2, &
      f_one_turn_ptr, f_unit_start_ptr)

  err_flag = f_err_flag
end subroutine
subroutine fortran_ptc_write_map_with_radiation (rad_map, file_name, file_unit) bind(c)

  use ptc_map_with_radiation_mod, only: ptc_rad_map_struct
  type(c_ptr), value :: rad_map  ! 0D_NOT_type
  type(ptc_rad_map_struct), pointer :: f_rad_map
  character(kind=c_char), optional :: file_name(*)
  character(len=4096), target :: f_file_name
  character(len=4096), pointer :: f_file_name_call_ptr
  integer(c_int), optional :: file_unit  ! 0D_NOT_integer
  call c_f_pointer(rad_map, f_rad_map)
  call opt_str_in(file_name, f_file_name, f_file_name_call_ptr, .true.)
  call ptc_write_map_with_radiation(f_rad_map, f_file_name_call_ptr, file_unit)

end subroutine
subroutine fortran_ptwo (sigma, t, phi, d_param, p_two) bind(c)

  use photon_reflection_mod, only: diffuse_param_struct
  real(c_double) :: sigma  ! 0D_NOT_real
  real(c_double) :: t  ! 0D_NOT_real
  real(c_double) :: phi  ! 0D_NOT_real
  type(c_ptr), value :: d_param  ! 0D_NOT_type
  type(diffuse_param_struct), pointer :: f_d_param
  real(c_double) :: p_two  ! 0D_NOT_real
  call c_f_pointer(d_param, f_d_param)
  p_two = ptwo(sigma, t, phi, f_d_param)

end subroutine
subroutine fortran_pwd_mat (lat, t6, inductance, sig_z, t6_pwd) bind(c)

  use bmad_struct, only: lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  TYPE(lat_struct), pointer :: f_lat
  type(array_descriptor_t), intent(in) :: t6
  REAL(rp) :: f_t6(6,6)
  real(c_double), pointer :: f_t6_ptr(:)
  real(c_double) :: inductance  ! 0D_NOT_real
  real(c_double) :: sig_z  ! 0D_NOT_real
  type(array_descriptor_t), intent(in) :: t6_pwd
  REAL(rp) :: f_t6_pwd(6,6)
  real(c_double), pointer :: f_t6_pwd_ptr(:)
  call c_f_pointer(lat, f_lat)
  !! general array (2D_NOT_real) in
  if (c_associated(t6%data_ptr)) then
    call c_f_pointer(t6%data_ptr, f_t6_ptr, [product(t6%dims(1:t6%rank))])
    call vec2mat(f_t6_ptr, f_t6)
  else
    f_t6_ptr => null()
  endif
  !! general array (2D_NOT_real) out
  if (c_associated(t6_pwd%data_ptr)) then
    call c_f_pointer(t6_pwd%data_ptr, f_t6_pwd_ptr, [product(t6_pwd%dims(1:t6_pwd%rank))])
    ! output-only
  else
    f_t6_pwd_ptr => null()
  endif
  f_t6_pwd = pwd_mat(f_lat, f_t6, inductance, sig_z)

  ! out: f_t6_pwd 2D_NOT_real
  if (c_associated(t6_pwd%data_ptr)) f_t6_pwd_ptr = mat2vec(f_t6_pwd, product(t6_pwd%dims(1:t6_pwd%rank)))
end subroutine
subroutine fortran_rad1_damp_and_stoc_mats (ele, include_opening_angle, orb_in, orb_out, &
    rad_map, g2_tol, g3_tol, err_flag, ele0, rad_int1) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, rad_int1_struct, rad_map_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  logical(c_bool) :: include_opening_angle  ! 0D_NOT_logical
  logical :: f_include_opening_angle
  type(c_ptr), value :: orb_in  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orb_in
  type(c_ptr), value :: orb_out  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orb_out
  type(c_ptr), value :: rad_map  ! 0D_NOT_type
  type(rad_map_struct), pointer :: f_rad_map
  real(c_double) :: g2_tol  ! 0D_NOT_real
  real(c_double) :: g3_tol  ! 0D_NOT_real
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  type(c_ptr), value :: ele0  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele0
  type(c_ptr), value :: rad_int1  ! 0D_NOT_type
  type(rad_int1_struct), pointer :: f_rad_int1
  call c_f_pointer(ele, f_ele)
  f_include_opening_angle = include_opening_angle
  call c_f_pointer(orb_in, f_orb_in)
  call c_f_pointer(orb_out, f_orb_out)
  call c_f_pointer(rad_map, f_rad_map)
  nullify(f_ele0)
  if (c_associated(ele0))   call c_f_pointer(ele0, f_ele0)
  nullify(f_rad_int1)
  if (c_associated(rad_int1))   call c_f_pointer(rad_int1, f_rad_int1)
  call rad1_damp_and_stoc_mats(f_ele, f_include_opening_angle, f_orb_in, f_orb_out, f_rad_map, &
      g2_tol, g3_tol, f_err_flag, f_ele0, f_rad_int1)

  err_flag = f_err_flag
end subroutine
subroutine fortran_rad_damp_and_stoc_mats (ele1, ele2, include_opening_angle, rmap, mode, &
    xfer_nodamp_mat, err_flag, closed_orbit, rad_int_branch) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, normal_modes_struct, rad_int_branch_struct, rad_map_struct
  type(c_ptr), value :: ele1  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele1
  type(c_ptr), value :: ele2  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele2
  logical(c_bool) :: include_opening_angle  ! 0D_NOT_logical
  logical :: f_include_opening_angle
  type(c_ptr), value :: rmap  ! 0D_NOT_type
  type(rad_map_struct), pointer :: f_rmap
  type(c_ptr), value :: mode  ! 0D_NOT_type
  type(normal_modes_struct), pointer :: f_mode
  type(array_descriptor_t), intent(in) :: xfer_nodamp_mat
  real(rp) :: f_xfer_nodamp_mat(6,6)
  real(c_double), pointer :: f_xfer_nodamp_mat_ptr(:)
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  type(array_descriptor_t), intent(in) :: closed_orbit
  type(coord_struct), pointer :: f_closed_orbit(:)
  type(coord_struct), pointer :: f_closed_orbit_ptr(:)
  type(c_ptr), value :: rad_int_branch  ! 0D_NOT_type
  type(rad_int_branch_struct), pointer :: f_rad_int_branch
  call c_f_pointer(ele1, f_ele1)
  call c_f_pointer(ele2, f_ele2)
  f_include_opening_angle = include_opening_angle
  call c_f_pointer(rmap, f_rmap)
  call c_f_pointer(mode, f_mode)
  !! general array (2D_NOT_real) out
  if (c_associated(xfer_nodamp_mat%data_ptr)) then
    call c_f_pointer(xfer_nodamp_mat%data_ptr, f_xfer_nodamp_mat_ptr, [product(xfer_nodamp_mat%dims(1:xfer_nodamp_mat%rank))])
    ! output-only
  else
    f_xfer_nodamp_mat_ptr => null()
  endif
  !! type array (1D_NOT_type)
  if (c_associated(closed_orbit%data_ptr)) then
    call c_f_pointer(closed_orbit%data_ptr, f_closed_orbit_ptr, [closed_orbit%dims(1)])
    f_closed_orbit(0:) => f_closed_orbit_ptr
  else
    f_closed_orbit => null()
  endif
  nullify(f_rad_int_branch)
  if (c_associated(rad_int_branch))   call c_f_pointer(rad_int_branch, f_rad_int_branch)
  call rad_damp_and_stoc_mats(f_ele1, f_ele2, f_include_opening_angle, f_rmap, f_mode, &
      f_xfer_nodamp_mat, f_err_flag, f_closed_orbit, f_rad_int_branch)

  ! out: f_xfer_nodamp_mat 2D_NOT_real
  if (c_associated(xfer_nodamp_mat%data_ptr)) f_xfer_nodamp_mat_ptr = mat2vec(f_xfer_nodamp_mat, product(xfer_nodamp_mat%dims(1:xfer_nodamp_mat%rank)))
  err_flag = f_err_flag
end subroutine
subroutine fortran_rad_g_integrals (ele, where, orb_in, orb_out, int_g, int_g2, int_g3, g_tol, &
    g2_tol, g3_tol) bind(c)

  use bmad_struct, only: coord_struct, ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  integer(c_int) :: where  ! 0D_NOT_integer
  type(c_ptr), value :: orb_in  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orb_in
  type(c_ptr), value :: orb_out  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orb_out
  type(array_descriptor_t), intent(in) :: int_g
  real(rp) :: f_int_g(2)
  real(c_double), pointer :: f_int_g_ptr(:)
  real(c_double) :: int_g2  ! 0D_NOT_real
  real(c_double) :: int_g3  ! 0D_NOT_real
  real(c_double) :: g_tol  ! 0D_NOT_real
  real(c_double) :: g2_tol  ! 0D_NOT_real
  real(c_double) :: g3_tol  ! 0D_NOT_real
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(orb_in, f_orb_in)
  call c_f_pointer(orb_out, f_orb_out)
  !! general array (1D_NOT_real) out
  if (c_associated(int_g%data_ptr)) then
    call c_f_pointer(int_g%data_ptr, f_int_g_ptr, [int_g%dims(1)])
    ! output-only
  else
    f_int_g_ptr => null()
  endif
  call rad_g_integrals(f_ele, where, f_orb_in, f_orb_out, f_int_g, int_g2, int_g3, g_tol, &
      g2_tol, g3_tol)

  ! out: f_int_g 1D_NOT_real
  if (c_associated(int_g%data_ptr)) then
    call c_f_pointer(int_g%data_ptr, f_int_g_ptr, [int_g%dims(1)])
    f_int_g_ptr = f_int_g(:)
  endif
end subroutine
subroutine fortran_radiation_integrals (lat, orbit, mode, ix_cache, ix_branch, rad_int_by_ele) &
    bind(c)

  use bmad_struct, only: coord_struct, lat_struct, normal_modes_struct, rad_int_all_ele_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  type(array_descriptor_t), intent(in) :: orbit
  type(coord_struct), pointer :: f_orbit(:)
  type(coord_struct), pointer :: f_orbit_ptr(:)
  type(c_ptr), value :: mode  ! 0D_NOT_type
  type(normal_modes_struct), pointer :: f_mode
  integer(c_int), optional :: ix_cache  ! 0D_NOT_integer
  integer(c_int), optional :: ix_branch  ! 0D_NOT_integer
  type(c_ptr), value :: rad_int_by_ele  ! 0D_NOT_type
  type(rad_int_all_ele_struct), pointer :: f_rad_int_by_ele
  call c_f_pointer(lat, f_lat)
  !! type array (1D_NOT_type)
  if (c_associated(orbit%data_ptr)) then
    call c_f_pointer(orbit%data_ptr, f_orbit_ptr, [orbit%dims(1)])
    f_orbit(0:) => f_orbit_ptr
  else
    f_orbit => null()
  endif
  call c_f_pointer(mode, f_mode)
  nullify(f_rad_int_by_ele)
  if (c_associated(rad_int_by_ele))   call c_f_pointer(rad_int_by_ele, f_rad_int_by_ele)
  call radiation_integrals(f_lat, f_orbit, f_mode, ix_cache, ix_branch, f_rad_int_by_ele)

end subroutine
subroutine fortran_radiation_map_setup (ele, err_flag, ref_orbit_in) bind(c)

  use bmad_struct, only: coord_struct, ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  type(c_ptr), value :: ref_orbit_in  ! 0D_NOT_type
  type(coord_struct), pointer :: f_ref_orbit_in
  call c_f_pointer(ele, f_ele)
  nullify(f_ref_orbit_in)
  if (c_associated(ref_orbit_in))   call c_f_pointer(ref_orbit_in, f_ref_orbit_in)
  call radiation_map_setup(f_ele, f_err_flag, f_ref_orbit_in)

  err_flag = f_err_flag
end subroutine
subroutine fortran_ramper_slave_setup (lat, force_setup) bind(c)

  use bmad_struct, only: lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  logical(c_bool), optional :: force_setup  ! 0D_NOT_logical
  logical, target :: f_force_setup
  logical, pointer :: f_force_setup_ptr
  call c_f_pointer(lat, f_lat)
  call opt_logical_in(force_setup, f_force_setup, f_force_setup_ptr)
  call ramper_slave_setup(f_lat, f_force_setup_ptr)

end subroutine
subroutine fortran_ramper_value (ramper, r1, err_flag, value) bind(c)

  use bmad_struct, only: control_ramp1_struct, ele_struct
  type(c_ptr), value :: ramper  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ramper
  type(c_ptr), value :: r1  ! 0D_NOT_type
  type(control_ramp1_struct), pointer :: f_r1
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  real(c_double) :: value  ! 0D_NOT_real
  call c_f_pointer(ramper, f_ramper)
  call c_f_pointer(r1, f_r1)
  value = ramper_value(f_ramper, f_r1, f_err_flag)

  err_flag = f_err_flag
end subroutine
subroutine fortran_randomize_lr_wake_frequencies (ele, set_done) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  logical(c_bool) :: set_done  ! 0D_NOT_logical
  logical :: f_set_done
  call c_f_pointer(ele, f_ele)
  call randomize_lr_wake_frequencies(f_ele, f_set_done)

  set_done = f_set_done
end subroutine
subroutine fortran_rchomp (rel, plc, out) bind(c)

  real(c_double) :: rel  ! 0D_NOT_real
  integer(c_int) :: plc  ! 0D_NOT_integer
  character(kind=c_char) :: out(*)
  character(len=4096), target :: f_out
  f_out = rchomp(rel, plc)

  call to_c_str(f_out, out)
end subroutine
subroutine fortran_re_allocate_eles (eles, n, save_old, exact) bind(c)

  use bmad_struct, only: ele_pointer_struct
  type(c_ptr), intent(in), value :: eles
  type(ele_pointer_struct_container_alloc), pointer :: f_eles
  integer(c_int) :: n  ! 0D_NOT_integer
  logical(c_bool), optional :: save_old  ! 0D_NOT_logical
  logical, target :: f_save_old
  logical, pointer :: f_save_old_ptr
  logical(c_bool), optional :: exact  ! 0D_NOT_logical
  logical, target :: f_exact
  logical, pointer :: f_exact_ptr
  nullify(f_eles)
  if (c_associated(eles))   call c_f_pointer(eles, f_eles)
  call opt_logical_in(save_old, f_save_old, f_save_old_ptr)
  call opt_logical_in(exact, f_exact, f_exact_ptr)
  call re_allocate_eles(f_eles%data, n, f_save_old_ptr, f_exact_ptr)

end subroutine
subroutine fortran_re_allocate_wall3d_section_array (section, n, exact) bind(c)

  use bmad_struct, only: wall3d_section_struct
  type(c_ptr), intent(in), value :: section
  type(wall3d_section_struct_container_alloc), pointer :: f_section
  integer(c_int) :: n  ! 0D_NOT_integer
  logical(c_bool), optional :: exact  ! 0D_NOT_logical
  logical, target :: f_exact
  logical, pointer :: f_exact_ptr
  nullify(f_section)
  if (c_associated(section))   call c_f_pointer(section, f_section)
  call opt_logical_in(exact, f_exact, f_exact_ptr)
  call re_allocate(f_section%data, n, f_exact_ptr)

end subroutine
subroutine fortran_re_allocate_wall3d_vertex_array (v, n, exact) bind(c)

  use bmad_struct, only: wall3d_vertex_struct
  type(c_ptr), intent(in), value :: v
  type(wall3d_vertex_struct_container_alloc), pointer :: f_v
  integer(c_int) :: n  ! 0D_NOT_integer
  logical(c_bool), optional :: exact  ! 0D_NOT_logical
  logical, target :: f_exact
  logical, pointer :: f_exact_ptr
  nullify(f_v)
  if (c_associated(v))   call c_f_pointer(v, f_v)
  call opt_logical_in(exact, f_exact, f_exact_ptr)
  call re_allocate(f_v%data, n, f_exact_ptr)

end subroutine
subroutine fortran_re_associate_node_array (tree, n, exact) bind(c)

  use bmad_struct, only: expression_tree_struct
  type(c_ptr), value :: tree  ! 0D_NOT_type
  type(expression_tree_struct), pointer :: f_tree
  integer(c_int) :: n  ! 0D_NOT_integer
  logical(c_bool), optional :: exact  ! 0D_NOT_logical
  logical, target :: f_exact
  logical, pointer :: f_exact_ptr
  call c_f_pointer(tree, f_tree)
  call opt_logical_in(exact, f_exact, f_exact_ptr)
  call re_associate_node_array(f_tree, n, f_exact_ptr)

end subroutine
subroutine fortran_re_str_qp (rel, str_out) bind(c)

  real(c_long_double) :: rel  ! 0D_NOT_real16
  real(qp) :: f_rel
  character(kind=c_char) :: str_out(*)
  character(len=4096), target :: f_str_out
  f_rel = rel
  f_str_out = re_str(f_rel)

  call to_c_str(f_str_out, str_out)
end subroutine
subroutine fortran_re_str_rp (rel, str_out) bind(c)

  real(c_double) :: rel  ! 0D_NOT_real
  character(kind=c_char) :: str_out(*)
  character(len=4096), target :: f_str_out
  f_str_out = re_str(rel)

  call to_c_str(f_str_out, str_out)
end subroutine
subroutine fortran_read_beam_ascii (file_name, beam, beam_init, err_flag) bind(c)

  use bmad_struct, only: beam_init_struct, beam_struct
  character(kind=c_char) :: file_name(*)
  character(len=4096), target :: f_file_name
  type(c_ptr), value :: beam  ! 0D_NOT_type
  type(beam_struct), pointer :: f_beam
  type(c_ptr), value :: beam_init  ! 0D_NOT_type
  type(beam_init_struct), pointer :: f_beam_init
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call to_f_str(file_name, f_file_name)
  call c_f_pointer(beam, f_beam)
  call c_f_pointer(beam_init, f_beam_init)
  call read_beam_ascii(f_file_name, f_beam, f_beam_init, f_err_flag)

  err_flag = f_err_flag
end subroutine
subroutine fortran_read_beam_file (file_name, beam, beam_init, err_flag, ele, &
    print_mom_shift_warning, conserve_momentum) bind(c)

  use bmad_struct, only: beam_init_struct, beam_struct, ele_struct
  character(kind=c_char) :: file_name(*)
  character(len=4096), target :: f_file_name
  type(c_ptr), value :: beam  ! 0D_NOT_type
  type(beam_struct), pointer :: f_beam
  type(c_ptr), value :: beam_init  ! 0D_NOT_type
  type(beam_init_struct), pointer :: f_beam_init
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  logical(c_bool), optional :: print_mom_shift_warning  ! 0D_NOT_logical
  logical, target :: f_print_mom_shift_warning
  logical, pointer :: f_print_mom_shift_warning_ptr
  logical(c_bool), optional :: conserve_momentum  ! 0D_NOT_logical
  logical, target :: f_conserve_momentum
  logical, pointer :: f_conserve_momentum_ptr
  call to_f_str(file_name, f_file_name)
  call c_f_pointer(beam, f_beam)
  call c_f_pointer(beam_init, f_beam_init)
  nullify(f_ele)
  if (c_associated(ele))   call c_f_pointer(ele, f_ele)
  call opt_logical_in(print_mom_shift_warning, f_print_mom_shift_warning, f_print_mom_shift_warning_ptr)
  call opt_logical_in(conserve_momentum, f_conserve_momentum, f_conserve_momentum_ptr)
  call read_beam_file(f_file_name, f_beam, f_beam_init, f_err_flag, f_ele, &
      f_print_mom_shift_warning_ptr, f_conserve_momentum_ptr)

  err_flag = f_err_flag
end subroutine
subroutine fortran_read_binary_cartesian_map (file_name, ele, cart_map, err_flag) bind(c)

  use bmad_struct, only: cartesian_map_struct, ele_struct
  character(kind=c_char) :: file_name(*)
  character(len=4096), target :: f_file_name
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: cart_map  ! 0D_NOT_type
  type(cartesian_map_struct), pointer :: f_cart_map
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call to_f_str(file_name, f_file_name)
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(cart_map, f_cart_map)
  call read_binary_cartesian_map(f_file_name, f_ele, f_cart_map, f_err_flag)

  err_flag = f_err_flag
end subroutine
subroutine fortran_read_binary_cylindrical_map (file_name, ele, cl_map, err_flag) bind(c)

  use bmad_struct, only: cylindrical_map_struct, ele_struct
  character(kind=c_char) :: file_name(*)
  character(len=4096), target :: f_file_name
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: cl_map  ! 0D_NOT_type
  type(cylindrical_map_struct), pointer :: f_cl_map
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call to_f_str(file_name, f_file_name)
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(cl_map, f_cl_map)
  call read_binary_cylindrical_map(f_file_name, f_ele, f_cl_map, f_err_flag)

  err_flag = f_err_flag
end subroutine
subroutine fortran_read_binary_grid_field (file_name, ele, g_field, err_flag) bind(c)

  use bmad_struct, only: ele_struct, grid_field_struct
  character(kind=c_char) :: file_name(*)
  character(len=4096), target :: f_file_name
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: g_field  ! 0D_NOT_type
  type(grid_field_struct), pointer :: f_g_field
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call to_f_str(file_name, f_file_name)
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(g_field, f_g_field)
  call read_binary_grid_field(f_file_name, f_ele, f_g_field, f_err_flag)

  err_flag = f_err_flag
end subroutine
subroutine fortran_read_digested_bmad_file (digested_file, lat, inc_version, err_flag, &
    parser_calling, lat_files) bind(c)

  use bmad_struct, only: lat_struct
  character(kind=c_char) :: digested_file(*)
  character(len=4096), target :: f_digested_file
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  integer(c_int) :: inc_version  ! 0D_NOT_integer
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  logical(c_bool) :: parser_calling  ! 0D_NOT_logical
  logical :: f_parser_calling
  type(c_ptr), intent(in), value :: lat_files
  type(character_container_alloc), pointer :: f_lat_files
  character(200), allocatable :: f_lat_files_local(:)
  call to_f_str(digested_file, f_digested_file)
  call c_f_pointer(lat, f_lat)
  nullify(f_lat_files)
  if (c_associated(lat_files))   call c_f_pointer(lat_files, f_lat_files)
  call read_digested_bmad_file(f_digested_file, f_lat, inc_version, f_err_flag, &
      f_parser_calling, f_lat_files_local)

  err_flag = f_err_flag
  parser_calling = f_parser_calling
  !! copy allocatable character result into container
  if (associated(f_lat_files)) then
    if (allocated(f_lat_files_local)) then
      if (allocated(f_lat_files%data)) deallocate(f_lat_files%data)
      allocate(f_lat_files%data, source=f_lat_files_local)
    endif
  endif
end subroutine
subroutine fortran_read_surface_reflection_file (file_name, surface) bind(c)

  use bmad_struct, only: photon_reflect_surface_struct
  character(kind=c_char) :: file_name(*)
  character(len=4096), target :: f_file_name
  type(c_ptr), value :: surface  ! 0D_NOT_type
  type(photon_reflect_surface_struct), pointer :: f_surface
  call to_f_str(file_name, f_file_name)
  call c_f_pointer(surface, f_surface)
  call read_surface_reflection_file(f_file_name, f_surface)

end subroutine
subroutine fortran_reallocate_beam (beam, n_bunch, n_particle, extend) bind(c)

  use bmad_struct, only: beam_struct
  type(c_ptr), value :: beam  ! 0D_NOT_type
  type(beam_struct), pointer :: f_beam
  integer(c_int) :: n_bunch  ! 0D_NOT_integer
  integer(c_int), optional :: n_particle  ! 0D_NOT_integer
  logical(c_bool), optional :: extend  ! 0D_NOT_logical
  logical, target :: f_extend
  logical, pointer :: f_extend_ptr
  call c_f_pointer(beam, f_beam)
  call opt_logical_in(extend, f_extend, f_extend_ptr)
  call reallocate_beam(f_beam, n_bunch, n_particle, f_extend_ptr)

end subroutine
subroutine fortran_reallocate_bp_com_const () bind(c)

  call reallocate_bp_com_const()

end subroutine
subroutine fortran_reallocate_bunch (bunch, n_particle, save) bind(c)

  use bmad_struct, only: bunch_struct
  type(c_ptr), value :: bunch  ! 0D_NOT_type
  type(bunch_struct), pointer :: f_bunch
  integer(c_int) :: n_particle  ! 0D_NOT_integer
  logical(c_bool), optional :: save  ! 0D_NOT_logical
  logical, target :: f_save
  logical, pointer :: f_save_ptr
  call c_f_pointer(bunch, f_bunch)
  call opt_logical_in(save, f_save, f_save_ptr)
  call reallocate_bunch(f_bunch, n_particle, f_save_ptr)

end subroutine
subroutine fortran_reallocate_control (lat, n) bind(c)

  use bmad_struct, only: lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  integer(c_int) :: n  ! 0D_NOT_integer
  call c_f_pointer(lat, f_lat)
  call reallocate_control(f_lat, n)

end subroutine
subroutine fortran_reallocate_coord_array (coord_array, lat) bind(c)

  use bmad_struct, only: coord_array_struct, lat_struct
  type(c_ptr), intent(in), value :: coord_array
  type(coord_array_struct_container_alloc), pointer :: f_coord_array
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  nullify(f_coord_array)
  if (c_associated(coord_array))   call c_f_pointer(coord_array, f_coord_array)
  call c_f_pointer(lat, f_lat)
  call reallocate_coord(f_coord_array%data, f_lat)

end subroutine
subroutine fortran_reallocate_coord_lat (coord, lat, ix_branch) bind(c)

  use bmad_struct, only: coord_struct, lat_struct
  type(c_ptr), intent(in), value :: coord
  type(coord_struct_container_alloc), pointer :: f_coord
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  integer(c_int), optional :: ix_branch  ! 0D_NOT_integer
  nullify(f_coord)
  if (c_associated(coord))   call c_f_pointer(coord, f_coord)
  call c_f_pointer(lat, f_lat)
  call reallocate_coord(f_coord%data, f_lat, ix_branch)

end subroutine
subroutine fortran_reallocate_coord_n (coord, n_coord) bind(c)

  use bmad_struct, only: coord_struct
  type(c_ptr), intent(in), value :: coord
  type(coord_struct_container_alloc), pointer :: f_coord
  integer(c_int) :: n_coord  ! 0D_NOT_integer
  nullify(f_coord)
  if (c_associated(coord))   call c_f_pointer(coord, f_coord)
  call reallocate_coord(f_coord%data, n_coord)

end subroutine
subroutine fortran_reallocate_expression_stack (stack, n, exact) bind(c)

  use bmad_struct, only: expression_atom_struct
  type(c_ptr), intent(in), value :: stack
  type(expression_atom_struct_container_alloc), pointer :: f_stack
  integer(c_int) :: n  ! 0D_NOT_integer
  logical(c_bool), optional :: exact  ! 0D_NOT_logical
  logical, target :: f_exact
  logical, pointer :: f_exact_ptr
  nullify(f_stack)
  if (c_associated(stack))   call c_f_pointer(stack, f_stack)
  call opt_logical_in(exact, f_exact, f_exact_ptr)
  call reallocate_expression_stack(f_stack%data, n, f_exact_ptr)

end subroutine
subroutine fortran_reallocate_sequence (sequence, n_seq) bind(c)

  use bmad_parser_struct, only: seq_struct
  type(c_ptr), intent(in), value :: sequence
  type(seq_struct_container_alloc), pointer :: f_sequence
  integer(c_int) :: n_seq  ! 0D_NOT_integer
  nullify(f_sequence)
  if (c_associated(sequence))   call c_f_pointer(sequence, f_sequence)
  call reallocate_sequence(f_sequence%data, n_seq)

end subroutine
subroutine fortran_rel_tracking_charge_to_mass (orbit, ref_species, rel_charge) bind(c)

  use bmad_struct, only: coord_struct
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  integer(c_int) :: ref_species  ! 0D_NOT_integer
  real(c_double) :: rel_charge  ! 0D_NOT_real
  call c_f_pointer(orbit, f_orbit)
  rel_charge = rel_tracking_charge_to_mass(f_orbit, ref_species)

end subroutine
subroutine fortran_relative_mode_flip (ele1, ele2, func_retval__) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele1  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele1
  type(c_ptr), value :: ele2  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele2
  logical(c_bool) :: func_retval__  ! 0D_NOT_logical
  call c_f_pointer(ele1, f_ele1)
  call c_f_pointer(ele2, f_ele2)
  func_retval__ = relative_mode_flip(f_ele1, f_ele2)

end subroutine
subroutine fortran_release_rad_int_cache (ix_cache) bind(c)

  integer(c_int) :: ix_cache  ! 0D_NOT_integer
  call release_rad_int_cache(ix_cache)

end subroutine
subroutine fortran_remove_constant_taylor (taylor_in, taylor_out, c0, &
    remove_higher_order_terms) bind(c)

  use bmad_struct, only: taylor_struct
  type(array_descriptor_t), intent(in) :: taylor_in
  type(taylor_struct), pointer :: f_taylor_in(:)
  type(taylor_struct), pointer :: f_taylor_in_ptr(:)
  type(array_descriptor_t), intent(in) :: taylor_out
  type(taylor_struct), pointer :: f_taylor_out(:)
  type(taylor_struct), pointer :: f_taylor_out_ptr(:)
  type(array_descriptor_t), intent(in) :: c0
  real(rp), pointer :: f_c0(:)
  real(c_double), pointer :: f_c0_ptr(:)
  logical(c_bool) :: remove_higher_order_terms  ! 0D_NOT_logical
  logical :: f_remove_higher_order_terms
  !! type array (1D_NOT_type)
  if (c_associated(taylor_in%data_ptr)) then
    call c_f_pointer(taylor_in%data_ptr, f_taylor_in_ptr, [taylor_in%dims(1)])
    f_taylor_in => f_taylor_in_ptr
  else
    f_taylor_in => null()
  endif
  !! type array (1D_NOT_type)
  if (c_associated(taylor_out%data_ptr)) then
    call c_f_pointer(taylor_out%data_ptr, f_taylor_out_ptr, [taylor_out%dims(1)])
    f_taylor_out => f_taylor_out_ptr
  else
    f_taylor_out => null()
  endif
  !! general array (1D_NOT_real) inout
  if (c_associated(c0%data_ptr)) then
    call c_f_pointer(c0%data_ptr, f_c0_ptr, [c0%dims(1)])
    f_c0 => f_c0_ptr
  else
    f_c0 => null()
  endif
  f_remove_higher_order_terms = remove_higher_order_terms
  call remove_constant_taylor(f_taylor_in, f_taylor_out, f_c0, f_remove_higher_order_terms)

end subroutine
subroutine fortran_remove_dead_from_bunch (bunch_in, bunch_out) bind(c)

  use bmad_struct, only: bunch_struct
  type(c_ptr), value :: bunch_in  ! 0D_NOT_type
  type(bunch_struct), pointer :: f_bunch_in
  type(c_ptr), value :: bunch_out  ! 0D_NOT_type
  type(bunch_struct), pointer :: f_bunch_out
  call c_f_pointer(bunch_in, f_bunch_in)
  call c_f_pointer(bunch_out, f_bunch_out)
  call remove_dead_from_bunch(f_bunch_in, f_bunch_out)

end subroutine
subroutine fortran_remove_eles_from_lat (lat, check_sanity) bind(c)

  use bmad_struct, only: lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  logical(c_bool), optional :: check_sanity  ! 0D_NOT_logical
  logical, target :: f_check_sanity
  logical, pointer :: f_check_sanity_ptr
  call c_f_pointer(lat, f_lat)
  call opt_logical_in(check_sanity, f_check_sanity, f_check_sanity_ptr)
  call remove_eles_from_lat(f_lat, f_check_sanity_ptr)

end subroutine
subroutine fortran_remove_lord_slave_link (lord, slave) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: lord  ! 0D_NOT_type
  type(ele_struct), pointer :: f_lord
  type(c_ptr), value :: slave  ! 0D_NOT_type
  type(ele_struct), pointer :: f_slave
  call c_f_pointer(lord, f_lord)
  call c_f_pointer(slave, f_slave)
  call remove_lord_slave_link(f_lord, f_slave)

end subroutine
subroutine fortran_residual_pwd_sig_z (zz, status, func_retval__) bind(c)

  real(c_double) :: zz  ! 0D_NOT_real
  integer(c_int), optional :: status  ! 0D_NOT_integer
  real(c_double) :: func_retval__  ! 0D_NOT_real
  func_retval__ = residual_pwd_sig_z(zz, status)

end subroutine
subroutine fortran_reverse_lat (lat_in, lat_rev, track_antiparticle) bind(c)

  use bmad_struct, only: lat_struct
  type(c_ptr), value :: lat_in  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat_in
  type(c_ptr), value :: lat_rev  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat_rev
  logical(c_bool), optional :: track_antiparticle  ! 0D_NOT_logical
  logical, target :: f_track_antiparticle
  logical, pointer :: f_track_antiparticle_ptr
  call c_f_pointer(lat_in, f_lat_in)
  call c_f_pointer(lat_rev, f_lat_rev)
  call opt_logical_in(track_antiparticle, f_track_antiparticle, f_track_antiparticle_ptr)
  call reverse_lat(f_lat_in, f_lat_rev, f_track_antiparticle_ptr)

end subroutine
subroutine fortran_rf_coupler_kick (ele, param, particle_at, phase, orbit, mat6, make_matrix) &
    bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  integer(c_int) :: particle_at  ! 0D_NOT_integer
  real(c_double) :: phase  ! 0D_NOT_real
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  type(array_descriptor_t), intent(in) :: mat6
  real(rp) :: f_mat6(6,6)
  real(c_double), pointer :: f_mat6_ptr(:)
  logical(c_bool), optional :: make_matrix  ! 0D_NOT_logical
  logical, target :: f_make_matrix
  logical, pointer :: f_make_matrix_ptr
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  call c_f_pointer(orbit, f_orbit)
  !! general array (2D_NOT_real) inout
  if (c_associated(mat6%data_ptr)) then
    call c_f_pointer(mat6%data_ptr, f_mat6_ptr, [product(mat6%dims(1:mat6%rank))])
    call vec2mat(f_mat6_ptr, f_mat6)
  else
    f_mat6_ptr => null()
  endif
  call opt_logical_in(make_matrix, f_make_matrix, f_make_matrix_ptr)
  call rf_coupler_kick(f_ele, f_param, particle_at, phase, f_orbit, f_mat6, f_make_matrix_ptr)

end subroutine
subroutine fortran_rf_is_on (branch, ix_ele1, ix_ele2, is_on) bind(c)

  use bmad_struct, only: branch_struct
  type(c_ptr), value :: branch  ! 0D_NOT_type
  type(branch_struct), pointer :: f_branch
  integer(c_int), optional :: ix_ele1  ! 0D_NOT_integer
  integer(c_int), optional :: ix_ele2  ! 0D_NOT_integer
  logical(c_bool) :: is_on  ! 0D_NOT_logical
  call c_f_pointer(branch, f_branch)
  is_on = rf_is_on(f_branch, ix_ele1, ix_ele2)

end subroutine
subroutine fortran_rf_ref_time_offset (ele, ds, time) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  real(c_double), optional :: ds  ! 0D_NOT_real
  real(c_double) :: time  ! 0D_NOT_real
  call c_f_pointer(ele, f_ele)
  time = rf_ref_time_offset(f_ele, ds)

end subroutine
subroutine fortran_rfun (u, v, w, gam, a, b, hz, i, j, res) bind(c)

  real(c_double) :: u  ! 0D_NOT_real
  real(c_double) :: v  ! 0D_NOT_real
  real(c_double) :: w  ! 0D_NOT_real
  real(c_double) :: gam  ! 0D_NOT_real
  real(c_double) :: a  ! 0D_NOT_real
  real(c_double) :: b  ! 0D_NOT_real
  real(c_double) :: hz  ! 0D_NOT_real
  integer(c_int) :: i  ! 0D_NOT_integer
  integer(c_int) :: j  ! 0D_NOT_integer
  real(c_double) :: res  ! 0D_NOT_real
  res = rfun(u, v, w, gam, a, b, hz, i, j)

end subroutine
subroutine fortran_rk_adaptive_time_step (ele, param, orb, t_dir, rf_time, dt_try, dt_did, &
    dt_next, err_flag, extra_field) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, em_field_struct, lat_param_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  type(c_ptr), value :: orb  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orb
  integer(c_int) :: t_dir  ! 0D_NOT_integer
  real(c_double) :: rf_time  ! 0D_NOT_real
  real(c_double) :: dt_try  ! 0D_NOT_real
  real(c_double) :: dt_did  ! 0D_NOT_real
  real(c_double) :: dt_next  ! 0D_NOT_real
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  type(c_ptr), value :: extra_field  ! 0D_NOT_type
  type(em_field_struct), pointer :: f_extra_field
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  call c_f_pointer(orb, f_orb)
  f_err_flag = err_flag
  nullify(f_extra_field)
  if (c_associated(extra_field))   call c_f_pointer(extra_field, f_extra_field)
  call rk_adaptive_time_step(f_ele, f_param, f_orb, t_dir, rf_time, dt_try, dt_did, dt_next, &
      f_err_flag, f_extra_field)

end subroutine
subroutine fortran_rk_time_step1 (ele, param, rf_time, orb, dt, new_orb, r_err, dr_dt, &
    err_flag, print_err, extra_field) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, em_field_struct, lat_param_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  real(c_double) :: rf_time  ! 0D_NOT_real
  type(c_ptr), value :: orb  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orb
  real(c_double) :: dt  ! 0D_NOT_real
  type(c_ptr), value :: new_orb  ! 0D_NOT_type
  type(coord_struct), pointer :: f_new_orb
  type(array_descriptor_t), intent(in) :: r_err
  real(rp) :: f_r_err(10)
  real(c_double), pointer :: f_r_err_ptr(:)
  type(array_descriptor_t), intent(in) :: dr_dt
  real(rp) :: f_dr_dt(10)
  real(c_double), pointer :: f_dr_dt_ptr(:)
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  logical(c_bool), optional :: print_err  ! 0D_NOT_logical
  logical, target :: f_print_err
  logical, pointer :: f_print_err_ptr
  type(c_ptr), value :: extra_field  ! 0D_NOT_type
  type(em_field_struct), pointer :: f_extra_field
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  call c_f_pointer(orb, f_orb)
  call c_f_pointer(new_orb, f_new_orb)
  !! general array (1D_NOT_real) out
  if (c_associated(r_err%data_ptr)) then
    call c_f_pointer(r_err%data_ptr, f_r_err_ptr, [r_err%dims(1)])
    ! output-only
  else
    f_r_err_ptr => null()
  endif
  !! general array (1D_NOT_real) in
  if (c_associated(dr_dt%data_ptr)) then
    call c_f_pointer(dr_dt%data_ptr, f_dr_dt_ptr, [dr_dt%dims(1)])
    f_dr_dt = f_dr_dt_ptr(:)
  else
    f_dr_dt_ptr => null()
  endif
  f_err_flag = err_flag
  call opt_logical_in(print_err, f_print_err, f_print_err_ptr)
  nullify(f_extra_field)
  if (c_associated(extra_field))   call c_f_pointer(extra_field, f_extra_field)
  call rk_time_step1(f_ele, f_param, rf_time, f_orb, dt, f_new_orb, f_r_err, f_dr_dt, &
      f_err_flag, f_print_err_ptr, f_extra_field)

  ! out: f_r_err 1D_NOT_real
  if (c_associated(r_err%data_ptr)) then
    call c_f_pointer(r_err%data_ptr, f_r_err_ptr, [r_err%dims(1)])
    f_r_err_ptr = f_r_err(:)
  endif
end subroutine
subroutine fortran_rotate3 (vec, angle, rvec) bind(c)

  type(array_descriptor_t), intent(in) :: vec
  real(rp) :: f_vec(3)
  real(c_double), pointer :: f_vec_ptr(:)
  real(c_double) :: angle  ! 0D_NOT_real
  type(array_descriptor_t), intent(in) :: rvec
  real(rp) :: f_rvec(3)
  real(c_double), pointer :: f_rvec_ptr(:)
  !! general array (1D_NOT_real) inout
  if (c_associated(vec%data_ptr)) then
    call c_f_pointer(vec%data_ptr, f_vec_ptr, [vec%dims(1)])
    f_vec = f_vec_ptr(:)
  else
    f_vec_ptr => null()
  endif
  !! general array (1D_NOT_real) out
  if (c_associated(rvec%data_ptr)) then
    call c_f_pointer(rvec%data_ptr, f_rvec_ptr, [rvec%dims(1)])
    ! output-only
  else
    f_rvec_ptr => null()
  endif
  f_rvec = rotate3(f_vec, angle)

  ! out: f_rvec 1D_NOT_real
  if (c_associated(rvec%data_ptr)) then
    call c_f_pointer(rvec%data_ptr, f_rvec_ptr, [rvec%dims(1)])
    f_rvec_ptr = f_rvec(:)
  endif
end subroutine
subroutine fortran_rotate_em_field (field, w_mat, w_inv, calc_dfield, calc_potential) bind(c)

  use bmad_struct, only: em_field_struct
  type(c_ptr), value :: field  ! 0D_NOT_type
  type(em_field_struct), pointer :: f_field
  type(array_descriptor_t), intent(in) :: w_mat
  real(rp) :: f_w_mat(3,3)
  real(c_double), pointer :: f_w_mat_ptr(:)
  type(array_descriptor_t), intent(in) :: w_inv
  real(rp) :: f_w_inv(3,3)
  real(c_double), pointer :: f_w_inv_ptr(:)
  logical(c_bool), optional :: calc_dfield  ! 0D_NOT_logical
  logical, target :: f_calc_dfield
  logical, pointer :: f_calc_dfield_ptr
  logical(c_bool), optional :: calc_potential  ! 0D_NOT_logical
  logical, target :: f_calc_potential
  logical, pointer :: f_calc_potential_ptr
  call c_f_pointer(field, f_field)
  !! general array (2D_NOT_real) in
  if (c_associated(w_mat%data_ptr)) then
    call c_f_pointer(w_mat%data_ptr, f_w_mat_ptr, [product(w_mat%dims(1:w_mat%rank))])
    call vec2mat(f_w_mat_ptr, f_w_mat)
  else
    f_w_mat_ptr => null()
  endif
  !! general array (2D_NOT_real) in
  if (c_associated(w_inv%data_ptr)) then
    call c_f_pointer(w_inv%data_ptr, f_w_inv_ptr, [product(w_inv%dims(1:w_inv%rank))])
    call vec2mat(f_w_inv_ptr, f_w_inv)
  else
    f_w_inv_ptr => null()
  endif
  call opt_logical_in(calc_dfield, f_calc_dfield, f_calc_dfield_ptr)
  call opt_logical_in(calc_potential, f_calc_potential, f_calc_potential_ptr)
  call rotate_em_field(f_field, f_w_mat, f_w_inv, f_calc_dfield_ptr, f_calc_potential_ptr)

end subroutine
subroutine fortran_rotate_field_zx (field, theta) bind(c)

  use bmad_struct, only: em_field_struct
  type(c_ptr), value :: field  ! 0D_NOT_type
  type(em_field_struct), pointer :: f_field
  real(c_double) :: theta  ! 0D_NOT_real
  call c_f_pointer(field, f_field)
  call rotate_field_zx(f_field, theta)

end subroutine
subroutine fortran_rotate_for_curved_surface (ele, orbit, set, rot_mat) bind(c)

  use bmad_struct, only: coord_struct, ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  logical(c_bool) :: set  ! 0D_NOT_logical
  logical :: f_set
  type(array_descriptor_t), intent(in) :: rot_mat
  real(rp) :: f_rot_mat(3,3)
  real(c_double), pointer :: f_rot_mat_ptr(:)
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(orbit, f_orbit)
  f_set = set
  !! general array (2D_NOT_real) inout
  if (c_associated(rot_mat%data_ptr)) then
    call c_f_pointer(rot_mat%data_ptr, f_rot_mat_ptr, [product(rot_mat%dims(1:rot_mat%rank))])
    call vec2mat(f_rot_mat_ptr, f_rot_mat)
  else
    f_rot_mat_ptr => null()
  endif
  call rotate_for_curved_surface(f_ele, f_orbit, f_set, f_rot_mat)

end subroutine
subroutine fortran_rotate_spin (rot_vec, spin, qrot) bind(c)

  type(array_descriptor_t), intent(in) :: rot_vec
  real(rp) :: f_rot_vec(3)
  real(c_double), pointer :: f_rot_vec_ptr(:)
  type(array_descriptor_t), intent(in) :: spin
  real(rp) :: f_spin(3)
  real(c_double), pointer :: f_spin_ptr(:)
  type(array_descriptor_t), intent(in) :: qrot
  real(rp) :: f_qrot(0:3)
  real(c_double), pointer :: f_qrot_ptr(:)
  !! general array (1D_NOT_real) in
  if (c_associated(rot_vec%data_ptr)) then
    call c_f_pointer(rot_vec%data_ptr, f_rot_vec_ptr, [rot_vec%dims(1)])
    f_rot_vec = f_rot_vec_ptr(:)
  else
    f_rot_vec_ptr => null()
  endif
  !! general array (1D_NOT_real) inout
  if (c_associated(spin%data_ptr)) then
    call c_f_pointer(spin%data_ptr, f_spin_ptr, [spin%dims(1)])
    f_spin = f_spin_ptr(:)
  else
    f_spin_ptr => null()
  endif
  !! general array (1D_NOT_real) out
  if (c_associated(qrot%data_ptr)) then
    call c_f_pointer(qrot%data_ptr, f_qrot_ptr, [qrot%dims(1)])
    ! output-only
  else
    f_qrot_ptr => null()
  endif
  call rotate_spin(f_rot_vec, f_spin, f_qrot)

  ! out: f_qrot 1D_NOT_real
  if (c_associated(qrot%data_ptr)) then
    call c_f_pointer(qrot%data_ptr, f_qrot_ptr, [qrot%dims(1)])
    f_qrot_ptr = f_qrot(:)
  endif
end subroutine
subroutine fortran_rotate_spin_a_step (orbit, field, ele, ds) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, em_field_struct
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  type(c_ptr), value :: field  ! 0D_NOT_type
  type(em_field_struct), pointer :: f_field
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  real(c_double) :: ds  ! 0D_NOT_real
  call c_f_pointer(orbit, f_orbit)
  call c_f_pointer(field, f_field)
  call c_f_pointer(ele, f_ele)
  call rotate_spin_a_step(f_orbit, f_field, f_ele, ds)

end subroutine
subroutine fortran_rotate_spin_given_field (orbit, sign_z_vel, BL, EL, qrot) bind(c)

  use bmad_struct, only: coord_struct
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  integer(c_int) :: sign_z_vel  ! 0D_NOT_integer
  type(array_descriptor_t), intent(in) :: BL
  real(rp) :: f_BL(3)
  real(c_double), pointer :: f_BL_ptr(:)
  type(array_descriptor_t), intent(in) :: EL
  real(rp) :: f_EL(3)
  real(c_double), pointer :: f_EL_ptr(:)
  type(array_descriptor_t), intent(in) :: qrot
  real(rp) :: f_qrot(0:3)
  real(c_double), pointer :: f_qrot_ptr(:)
  call c_f_pointer(orbit, f_orbit)
  !! general array (1D_NOT_real) in
  if (c_associated(BL%data_ptr)) then
    call c_f_pointer(BL%data_ptr, f_BL_ptr, [BL%dims(1)])
    f_BL = f_BL_ptr(:)
  else
    f_BL_ptr => null()
  endif
  !! general array (1D_NOT_real) in
  if (c_associated(EL%data_ptr)) then
    call c_f_pointer(EL%data_ptr, f_EL_ptr, [EL%dims(1)])
    f_EL = f_EL_ptr(:)
  else
    f_EL_ptr => null()
  endif
  !! general array (1D_NOT_real) inout
  if (c_associated(qrot%data_ptr)) then
    call c_f_pointer(qrot%data_ptr, f_qrot_ptr, [qrot%dims(1)])
    f_qrot = f_qrot_ptr(:)
  else
    f_qrot_ptr => null()
  endif
  call rotate_spin_given_field(f_orbit, sign_z_vel, f_BL, f_EL, f_qrot)

end subroutine
subroutine fortran_s_body_calc (orbit, ele, s_body) bind(c)

  use bmad_struct, only: coord_struct, ele_struct
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  real(c_double) :: s_body  ! 0D_NOT_real
  call c_f_pointer(orbit, f_orbit)
  call c_f_pointer(ele, f_ele)
  s_body = s_body_calc(f_orbit, f_ele)

end subroutine
subroutine fortran_s_calc (lat) bind(c)

  use bmad_struct, only: lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  call c_f_pointer(lat, f_lat)
  call s_calc(f_lat)

end subroutine
subroutine fortran_s_ref_to_s_chord (s_ref, eleinfo, s_chord) bind(c)

  use csr_and_space_charge_mod, only: csr_ele_info_struct
  real(c_double) :: s_ref  ! 0D_NOT_real
  type(c_ptr), value :: eleinfo  ! 0D_NOT_type
  type(csr_ele_info_struct), pointer :: f_eleinfo
  real(c_double) :: s_chord  ! 0D_NOT_real
  call c_f_pointer(eleinfo, f_eleinfo)
  s_chord = s_ref_to_s_chord(s_ref, f_eleinfo)

end subroutine
subroutine fortran_s_source_calc (kick1, csr, err_flag, dr_match, s_source) bind(c)

  use csr_and_space_charge_mod, only: csr_kick1_struct, csr_struct
  type(c_ptr), value :: kick1  ! 0D_NOT_type
  type(csr_kick1_struct), pointer :: f_kick1
  type(c_ptr), value :: csr  ! 0D_NOT_type
  type(csr_struct), pointer :: f_csr
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  type(array_descriptor_t), intent(in) :: dr_match
  real(rp) :: f_dr_match(3)
  real(c_double), pointer :: f_dr_match_ptr(:)
  real(c_double) :: s_source  ! 0D_NOT_real
  call c_f_pointer(kick1, f_kick1)
  call c_f_pointer(csr, f_csr)
  !! general array (1D_NOT_real) inout
  if (c_associated(dr_match%data_ptr)) then
    call c_f_pointer(dr_match%data_ptr, f_dr_match_ptr, [dr_match%dims(1)])
    f_dr_match = f_dr_match_ptr(:)
  else
    f_dr_match_ptr => null()
  endif
  s_source = s_source_calc(f_kick1, f_csr, f_err_flag, f_dr_match)

  err_flag = f_err_flag
end subroutine
subroutine fortran_sad_mult_hard_bend_edge_kick (ele, param, particle_at, orbit, mat6, &
    make_matrix) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  integer(c_int) :: particle_at  ! 0D_NOT_integer
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  type(array_descriptor_t), intent(in) :: mat6
  real(rp) :: f_mat6(6,6)
  real(c_double), pointer :: f_mat6_ptr(:)
  logical(c_bool), optional :: make_matrix  ! 0D_NOT_logical
  logical, target :: f_make_matrix
  logical, pointer :: f_make_matrix_ptr
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  call c_f_pointer(orbit, f_orbit)
  !! general array (2D_NOT_real) inout
  if (c_associated(mat6%data_ptr)) then
    call c_f_pointer(mat6%data_ptr, f_mat6_ptr, [product(mat6%dims(1:mat6%rank))])
    call vec2mat(f_mat6_ptr, f_mat6)
  else
    f_mat6_ptr => null()
  endif
  call opt_logical_in(make_matrix, f_make_matrix, f_make_matrix_ptr)
  call sad_mult_hard_bend_edge_kick(f_ele, f_param, particle_at, f_orbit, f_mat6, &
      f_make_matrix_ptr)

end subroutine
subroutine fortran_sad_soft_bend_edge_kick (ele, param, particle_at, orb, mat6, make_matrix) &
    bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  integer(c_int) :: particle_at  ! 0D_NOT_integer
  type(c_ptr), value :: orb  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orb
  type(array_descriptor_t), intent(in) :: mat6
  real(rp) :: f_mat6(6,6)
  real(c_double), pointer :: f_mat6_ptr(:)
  logical(c_bool), optional :: make_matrix  ! 0D_NOT_logical
  logical, target :: f_make_matrix
  logical, pointer :: f_make_matrix_ptr
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  call c_f_pointer(orb, f_orb)
  !! general array (2D_NOT_real) inout
  if (c_associated(mat6%data_ptr)) then
    call c_f_pointer(mat6%data_ptr, f_mat6_ptr, [product(mat6%dims(1:mat6%rank))])
    call vec2mat(f_mat6_ptr, f_mat6)
  else
    f_mat6_ptr => null()
  endif
  call opt_logical_in(make_matrix, f_make_matrix, f_make_matrix_ptr)
  call sad_soft_bend_edge_kick(f_ele, f_param, particle_at, f_orb, f_mat6, f_make_matrix_ptr)

end subroutine
subroutine fortran_save_a_beam_step (ele, beam, bunch_tracks, s_body, is_time_coords) bind(c)

  use bmad_struct, only: beam_struct, bunch_track_struct, ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: beam  ! 0D_NOT_type
  type(beam_struct), pointer :: f_beam
  type(array_descriptor_t), intent(in) :: bunch_tracks
  type(bunch_track_struct), pointer :: f_bunch_tracks(:)
  type(bunch_track_struct), pointer :: f_bunch_tracks_ptr(:)
  real(c_double), optional :: s_body  ! 0D_NOT_real
  logical(c_bool), optional :: is_time_coords  ! 0D_NOT_logical
  logical, target :: f_is_time_coords
  logical, pointer :: f_is_time_coords_ptr
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(beam, f_beam)
  !! type array (1D_NOT_type)
  if (c_associated(bunch_tracks%data_ptr)) then
    call c_f_pointer(bunch_tracks%data_ptr, f_bunch_tracks_ptr, [bunch_tracks%dims(1)])
    f_bunch_tracks => f_bunch_tracks_ptr
  else
    f_bunch_tracks => null()
  endif
  call opt_logical_in(is_time_coords, f_is_time_coords, f_is_time_coords_ptr)
  call save_a_beam_step(f_ele, f_beam, f_bunch_tracks, s_body, f_is_time_coords_ptr)

end subroutine
subroutine fortran_save_a_bunch_step (ele, bunch, bunch_track, s_body, is_time_coords) bind(c)

  use bmad_struct, only: bunch_struct, bunch_track_struct, ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: bunch  ! 0D_NOT_type
  type(bunch_struct), pointer :: f_bunch
  type(c_ptr), value :: bunch_track  ! 0D_NOT_type
  type(bunch_track_struct), pointer :: f_bunch_track
  real(c_double), optional :: s_body  ! 0D_NOT_real
  logical(c_bool), optional :: is_time_coords  ! 0D_NOT_logical
  logical, target :: f_is_time_coords
  logical, pointer :: f_is_time_coords_ptr
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(bunch, f_bunch)
  nullify(f_bunch_track)
  if (c_associated(bunch_track))   call c_f_pointer(bunch_track, f_bunch_track)
  call opt_logical_in(is_time_coords, f_is_time_coords, f_is_time_coords_ptr)
  call save_a_bunch_step(f_ele, f_bunch, f_bunch_track, s_body, f_is_time_coords_ptr)

end subroutine
subroutine fortran_save_a_step (track, ele, param, local_ref_frame, orb, s_rel, save_field, &
    mat6, make_matrix, rf_time, strong_beam) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct, strong_beam_struct, track_struct
  type(c_ptr), value :: track  ! 0D_NOT_type
  type(track_struct), pointer :: f_track
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  logical(c_bool) :: local_ref_frame  ! 0D_NOT_logical
  logical :: f_local_ref_frame
  type(c_ptr), value :: orb  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orb
  real(c_double) :: s_rel  ! 0D_NOT_real
  logical(c_bool), optional :: save_field  ! 0D_NOT_logical
  logical, target :: f_save_field
  logical, pointer :: f_save_field_ptr
  type(array_descriptor_t), intent(in) :: mat6
  real(rp) :: f_mat6(6,6)
  real(c_double), pointer :: f_mat6_ptr(:)
  logical(c_bool), optional :: make_matrix  ! 0D_NOT_logical
  logical, target :: f_make_matrix
  logical, pointer :: f_make_matrix_ptr
  real(c_double), optional :: rf_time  ! 0D_NOT_real
  type(c_ptr), value :: strong_beam  ! 0D_NOT_type
  type(strong_beam_struct), pointer :: f_strong_beam
  call c_f_pointer(track, f_track)
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  f_local_ref_frame = local_ref_frame
  call c_f_pointer(orb, f_orb)
  call opt_logical_in(save_field, f_save_field, f_save_field_ptr)
  !! general array (2D_NOT_real) in
  if (c_associated(mat6%data_ptr)) then
    call c_f_pointer(mat6%data_ptr, f_mat6_ptr, [product(mat6%dims(1:mat6%rank))])
    call vec2mat(f_mat6_ptr, f_mat6)
  else
    f_mat6_ptr => null()
  endif
  call opt_logical_in(make_matrix, f_make_matrix, f_make_matrix_ptr)
  nullify(f_strong_beam)
  if (c_associated(strong_beam))   call c_f_pointer(strong_beam, f_strong_beam)
  call save_a_step(f_track, f_ele, f_param, f_local_ref_frame, f_orb, s_rel, f_save_field_ptr, &
      f_mat6, f_make_matrix_ptr, rf_time, f_strong_beam)

end subroutine
subroutine fortran_sbend_body_with_k1_map (ele, dg, b1, param, n_step, orbit, mat6, &
    make_matrix) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  real(c_double) :: dg  ! 0D_NOT_real
  real(c_double) :: b1  ! 0D_NOT_real
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  integer(c_int) :: n_step  ! 0D_NOT_integer
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  type(array_descriptor_t), intent(in) :: mat6
  real(rp) :: f_mat6(6,6)
  real(c_double), pointer :: f_mat6_ptr(:)
  logical(c_bool), optional :: make_matrix  ! 0D_NOT_logical
  logical, target :: f_make_matrix
  logical, pointer :: f_make_matrix_ptr
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  call c_f_pointer(orbit, f_orbit)
  !! general array (2D_NOT_real) inout
  if (c_associated(mat6%data_ptr)) then
    call c_f_pointer(mat6%data_ptr, f_mat6_ptr, [product(mat6%dims(1:mat6%rank))])
    call vec2mat(f_mat6_ptr, f_mat6)
  else
    f_mat6_ptr => null()
  endif
  call opt_logical_in(make_matrix, f_make_matrix, f_make_matrix_ptr)
  call sbend_body_with_k1_map(f_ele, dg, b1, f_param, n_step, f_orbit, f_mat6, &
      f_make_matrix_ptr)

end subroutine
subroutine fortran_sc_adaptive_step (bunch, ele, include_image, t_now, dt_step, dt_next, &
    sc_field) bind(c)

  use bmad_struct, only: bunch_struct, ele_struct, em_field_struct
  type(c_ptr), value :: bunch  ! 0D_NOT_type
  type(bunch_struct), pointer :: f_bunch
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  logical(c_bool) :: include_image  ! 0D_NOT_logical
  logical :: f_include_image
  real(c_double) :: t_now  ! 0D_NOT_real
  real(c_double) :: dt_step  ! 0D_NOT_real
  real(c_double) :: dt_next  ! 0D_NOT_real
  type(array_descriptor_t), intent(in) :: sc_field
  type(em_field_struct), pointer :: f_sc_field(:)
  type(em_field_struct), pointer :: f_sc_field_ptr(:)
  call c_f_pointer(bunch, f_bunch)
  call c_f_pointer(ele, f_ele)
  f_include_image = include_image
  !! type array (1D_NOT_type)
  if (c_associated(sc_field%data_ptr)) then
    call c_f_pointer(sc_field%data_ptr, f_sc_field_ptr, [sc_field%dims(1)])
    f_sc_field => f_sc_field_ptr
  else
    f_sc_field => null()
  endif
  call sc_adaptive_step(f_bunch, f_ele, f_include_image, t_now, dt_step, dt_next, f_sc_field)

  include_image = f_include_image
end subroutine
subroutine fortran_sc_step (bunch, ele, include_image, t_end, sc_field, n_emit) bind(c)

  use bmad_struct, only: bunch_struct, ele_struct, em_field_struct
  type(c_ptr), value :: bunch  ! 0D_NOT_type
  type(bunch_struct), pointer :: f_bunch
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  logical(c_bool) :: include_image  ! 0D_NOT_logical
  logical :: f_include_image
  real(c_double) :: t_end  ! 0D_NOT_real
  type(array_descriptor_t), intent(in) :: sc_field
  type(em_field_struct), pointer :: f_sc_field(:)
  type(em_field_struct), pointer :: f_sc_field_ptr(:)
  integer(c_int) :: n_emit  ! 0D_NOT_integer
  call c_f_pointer(bunch, f_bunch)
  call c_f_pointer(ele, f_ele)
  f_include_image = include_image
  !! type array (1D_NOT_type)
  if (c_associated(sc_field%data_ptr)) then
    call c_f_pointer(sc_field%data_ptr, f_sc_field_ptr, [sc_field%dims(1)])
    f_sc_field => f_sc_field_ptr
  else
    f_sc_field => null()
  endif
  call sc_step(f_bunch, f_ele, f_include_image, t_end, f_sc_field, n_emit)

  include_image = f_include_image
end subroutine
subroutine fortran_set_active_fixer (fixer, turn_on, orbit) bind(c)

  use bmad_struct, only: coord_struct, ele_struct
  type(c_ptr), value :: fixer  ! 0D_NOT_type
  type(ele_struct), pointer :: f_fixer
  logical(c_bool), optional :: turn_on  ! 0D_NOT_logical
  logical, target :: f_turn_on
  logical, pointer :: f_turn_on_ptr
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  call c_f_pointer(fixer, f_fixer)
  call opt_logical_in(turn_on, f_turn_on, f_turn_on_ptr)
  nullify(f_orbit)
  if (c_associated(orbit))   call c_f_pointer(orbit, f_orbit)
  call set_active_fixer(f_fixer, f_turn_on_ptr, f_orbit)

end subroutine
subroutine fortran_set_branch_and_ele_for_omp (ix_lat, ele0_loc, lats, lat, branch, ele0) &
    bind(c)

  use bmad_struct, only: branch_struct, ele_struct, lat_ele_loc_struct, lat_pointer_struct, lat_struct
  integer(c_int) :: ix_lat  ! 0D_NOT_integer
  type(c_ptr), value :: ele0_loc  ! 0D_NOT_type
  type(lat_ele_loc_struct), pointer :: f_ele0_loc
  type(array_descriptor_t), intent(in) :: lats
  type(lat_pointer_struct), pointer :: f_lats(:)
  type(lat_pointer_struct), pointer :: f_lats_ptr(:)
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  type(c_ptr) :: branch  ! 0D_PTR_type
  type(branch_struct), pointer :: f_branch
  type(c_ptr) :: ele0  ! 0D_PTR_type
  type(ele_struct), pointer :: f_ele0
  call c_f_pointer(ele0_loc, f_ele0_loc)
  !! type array (1D_NOT_type)
  if (c_associated(lats%data_ptr)) then
    call c_f_pointer(lats%data_ptr, f_lats_ptr, [lats%dims(1)])
    f_lats => f_lats_ptr
  else
    f_lats => null()
  endif
  call c_f_pointer(lat, f_lat)
  nullify(f_branch)
  if (c_associated(branch))   call c_f_pointer(branch, f_branch)
  nullify(f_ele0)
  if (c_associated(ele0))   call c_f_pointer(ele0, f_ele0)
  call set_branch_and_ele_for_omp(ix_lat, f_ele0_loc, f_lats, f_lat, f_branch, f_ele0)

  ! out: f_branch 0D_PTR_type
  branch = c_loc(f_branch)
  ! out: f_ele0 0D_PTR_type
  ele0 = c_loc(f_ele0)
end subroutine
subroutine fortran_set_custom_attribute_name (custom_name, err_flag, custom_index) bind(c)

  character(kind=c_char) :: custom_name(*)
  character(len=4096), target :: f_custom_name
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  integer(c_int), optional :: custom_index  ! 0D_NOT_integer
  call to_f_str(custom_name, f_custom_name)
  call set_custom_attribute_name(f_custom_name, f_err_flag, custom_index)

  err_flag = f_err_flag
end subroutine
subroutine fortran_set_ele_attribute (ele, set_string, err_flag, err_print_flag, set_lords, &
    err_id) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  character(kind=c_char) :: set_string(*)
  character(len=4096), target :: f_set_string
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  logical(c_bool), optional :: err_print_flag  ! 0D_NOT_logical
  logical, target :: f_err_print_flag
  logical, pointer :: f_err_print_flag_ptr
  logical(c_bool), optional :: set_lords  ! 0D_NOT_logical
  logical, target :: f_set_lords
  logical, pointer :: f_set_lords_ptr
  integer(c_int) :: err_id  ! 0D_NOT_integer
  call c_f_pointer(ele, f_ele)
  call to_f_str(set_string, f_set_string)
  call opt_logical_in(err_print_flag, f_err_print_flag, f_err_print_flag_ptr)
  call opt_logical_in(set_lords, f_set_lords, f_set_lords_ptr)
  call set_ele_attribute(f_ele, f_set_string, f_err_flag, f_err_print_flag_ptr, &
      f_set_lords_ptr, err_id)

  err_flag = f_err_flag
end subroutine
subroutine fortran_set_ele_defaults (ele, do_allocate) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  logical(c_bool), optional :: do_allocate  ! 0D_NOT_logical
  logical, target :: f_do_allocate
  logical, pointer :: f_do_allocate_ptr
  call c_f_pointer(ele, f_ele)
  call opt_logical_in(do_allocate, f_do_allocate, f_do_allocate_ptr)
  call set_ele_defaults(f_ele, f_do_allocate_ptr)

end subroutine
subroutine fortran_set_ele_name (ele, name) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  character(kind=c_char) :: name(*)
  character(len=4096), target :: f_name
  call c_f_pointer(ele, f_ele)
  call to_f_str(name, f_name)
  call set_ele_name(f_ele, f_name)

end subroutine
subroutine fortran_set_ele_real_attribute (ele, attrib_name, value, err_flag, err_print_flag) &
    bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  character(kind=c_char) :: attrib_name(*)
  character(len=4096), target :: f_attrib_name
  real(c_double) :: value  ! 0D_NOT_real
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  logical(c_bool), optional :: err_print_flag  ! 0D_NOT_logical
  logical, target :: f_err_print_flag
  logical, pointer :: f_err_print_flag_ptr
  call c_f_pointer(ele, f_ele)
  call to_f_str(attrib_name, f_attrib_name)
  call opt_logical_in(err_print_flag, f_err_print_flag, f_err_print_flag_ptr)
  call set_ele_real_attribute(f_ele, f_attrib_name, value, f_err_flag, f_err_print_flag_ptr)

  err_flag = f_err_flag
end subroutine
subroutine fortran_set_ele_status_stale (ele, status_group, set_slaves, old_eles) bind(c)

  use bmad_struct, only: ele_pointer_struct, ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  integer(c_int) :: status_group  ! 0D_NOT_integer
  logical(c_bool), optional :: set_slaves  ! 0D_NOT_logical
  logical, target :: f_set_slaves
  logical, pointer :: f_set_slaves_ptr
  type(c_ptr), intent(in), value :: old_eles
  type(ele_pointer_struct_container_alloc), pointer :: f_old_eles
  call c_f_pointer(ele, f_ele)
  call opt_logical_in(set_slaves, f_set_slaves, f_set_slaves_ptr)
  nullify(f_old_eles)
  if (c_associated(old_eles))   call c_f_pointer(old_eles, f_old_eles)
  call set_ele_status_stale(f_ele, status_group, f_set_slaves_ptr, f_old_eles%data)

end subroutine
subroutine fortran_set_flags_for_changed_all_attribute (ele, all_attrib, set_dependent) bind(c)

  use bmad_struct, only: ele_struct
  use sim_utils_struct, only: all_pointer_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: all_attrib  ! 0D_NOT_type
  type(all_pointer_struct), pointer :: f_all_attrib
  logical(c_bool), optional :: set_dependent  ! 0D_NOT_logical
  logical, target :: f_set_dependent
  logical, pointer :: f_set_dependent_ptr
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(all_attrib, f_all_attrib)
  call opt_logical_in(set_dependent, f_set_dependent, f_set_dependent_ptr)
  call set_flags_for_changed_attribute(f_ele, f_all_attrib, f_set_dependent_ptr)

end subroutine
subroutine fortran_set_flags_for_changed_integer_attribute (ele, attrib, set_dependent) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  integer(c_int) :: attrib  ! 0D_NOT_integer
  logical(c_bool), optional :: set_dependent  ! 0D_NOT_logical
  logical, target :: f_set_dependent
  logical, pointer :: f_set_dependent_ptr
  call c_f_pointer(ele, f_ele)
  call opt_logical_in(set_dependent, f_set_dependent, f_set_dependent_ptr)
  call set_flags_for_changed_attribute(f_ele, attrib, f_set_dependent_ptr)

end subroutine
subroutine fortran_set_flags_for_changed_lat_attribute (lat, set_dependent) bind(c)

  use bmad_struct, only: lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  logical(c_bool), optional :: set_dependent  ! 0D_NOT_logical
  logical, target :: f_set_dependent
  logical, pointer :: f_set_dependent_ptr
  call c_f_pointer(lat, f_lat)
  call opt_logical_in(set_dependent, f_set_dependent, f_set_dependent_ptr)
  call set_flags_for_changed_attribute(f_lat, f_set_dependent_ptr)

end subroutine
subroutine fortran_set_flags_for_changed_logical_attribute (ele, attrib, set_dependent) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  logical(c_bool) :: attrib  ! 0D_NOT_logical
  logical :: f_attrib
  logical(c_bool), optional :: set_dependent  ! 0D_NOT_logical
  logical, target :: f_set_dependent
  logical, pointer :: f_set_dependent_ptr
  call c_f_pointer(ele, f_ele)
  f_attrib = attrib
  call opt_logical_in(set_dependent, f_set_dependent, f_set_dependent_ptr)
  call set_flags_for_changed_attribute(f_ele, f_attrib, f_set_dependent_ptr)

end subroutine
subroutine fortran_set_flags_for_changed_real_attribute (ele, attrib, set_dependent) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  real(c_double), optional :: attrib  ! 0D_NOT_real
  logical(c_bool), optional :: set_dependent  ! 0D_NOT_logical
  logical, target :: f_set_dependent
  logical, pointer :: f_set_dependent_ptr
  call c_f_pointer(ele, f_ele)
  call opt_logical_in(set_dependent, f_set_dependent, f_set_dependent_ptr)
  call set_flags_for_changed_attribute(f_ele, attrib, f_set_dependent_ptr)

end subroutine
subroutine fortran_set_fringe_on_off (fringe_at, ele_end, on_or_off) bind(c)

  real(c_double) :: fringe_at  ! 0D_NOT_real
  integer(c_int) :: ele_end  ! 0D_NOT_integer
  integer(c_int) :: on_or_off  ! 0D_NOT_integer
  call set_fringe_on_off(fringe_at, ele_end, on_or_off)

end subroutine
subroutine fortran_set_lords_status_stale (ele, stat_group, control_bookkeeping, flag) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  integer(c_int) :: stat_group  ! 0D_NOT_integer
  logical(c_bool), optional :: control_bookkeeping  ! 0D_NOT_logical
  logical, target :: f_control_bookkeeping
  logical, pointer :: f_control_bookkeeping_ptr
  integer(c_int), optional :: flag  ! 0D_NOT_integer
  call c_f_pointer(ele, f_ele)
  call opt_logical_in(control_bookkeeping, f_control_bookkeeping, f_control_bookkeeping_ptr)
  call set_lords_status_stale(f_ele, stat_group, f_control_bookkeeping_ptr, flag)

end subroutine
subroutine fortran_set_on_off (key, lat, switch_, orb, use_ref_orb, ix_branch, saved_values, &
    attribute, set_val) bind(c)

  use bmad_struct, only: coord_struct, lat_struct
  integer(c_int) :: key  ! 0D_NOT_integer
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  integer(c_int) :: switch_  ! 0D_NOT_integer
  type(array_descriptor_t), intent(in) :: orb
  type(coord_struct), pointer :: f_orb(:)
  type(coord_struct), pointer :: f_orb_ptr(:)
  logical(c_bool), optional :: use_ref_orb  ! 0D_NOT_logical
  logical, target :: f_use_ref_orb
  logical, pointer :: f_use_ref_orb_ptr
  integer(c_int), optional :: ix_branch  ! 0D_NOT_integer
  type(c_ptr), intent(in), value :: saved_values
  type(real_container_alloc), pointer :: f_saved_values
  character(kind=c_char), optional :: attribute(*)
  character(len=4096), target :: f_attribute
  character(len=4096), pointer :: f_attribute_call_ptr
  integer(c_int), optional :: set_val  ! 0D_NOT_integer
  call c_f_pointer(lat, f_lat)
  !! type array (1D_NOT_type)
  if (c_associated(orb%data_ptr)) then
    call c_f_pointer(orb%data_ptr, f_orb_ptr, [orb%dims(1)])
    f_orb(0:) => f_orb_ptr
  else
    f_orb => null()
  endif
  call opt_logical_in(use_ref_orb, f_use_ref_orb, f_use_ref_orb_ptr)
  nullify(f_saved_values)
  if (c_associated(saved_values))   call c_f_pointer(saved_values, f_saved_values)
  call opt_str_in(attribute, f_attribute, f_attribute_call_ptr, .true.)
  call set_on_off(key, f_lat, switch_, f_orb, f_use_ref_orb_ptr, ix_branch, &
      f_saved_values%data, f_attribute_call_ptr, set_val)

end subroutine
subroutine fortran_set_orbit_to_zero (orbit, n1, n2, ix_noset) bind(c)

  use bmad_struct, only: coord_struct
  type(array_descriptor_t), intent(in) :: orbit
  type(coord_struct), pointer :: f_orbit(:)
  type(coord_struct), pointer :: f_orbit_ptr(:)
  integer(c_int) :: n1  ! 0D_NOT_integer
  integer(c_int) :: n2  ! 0D_NOT_integer
  integer(c_int), optional :: ix_noset  ! 0D_NOT_integer
  !! type array (1D_NOT_type)
  if (c_associated(orbit%data_ptr)) then
    call c_f_pointer(orbit%data_ptr, f_orbit_ptr, [orbit%dims(1)])
    f_orbit(0:) => f_orbit_ptr
  else
    f_orbit => null()
  endif
  call set_orbit_to_zero(f_orbit, n1, n2, ix_noset)

end subroutine
subroutine fortran_set_ptc (e_tot, particle, taylor_order, integ_order, n_step, no_cavity, &
    force_init) bind(c)

  real(c_double), optional :: e_tot  ! 0D_NOT_real
  integer(c_int), optional :: particle  ! 0D_NOT_integer
  integer(c_int), optional :: taylor_order  ! 0D_NOT_integer
  integer(c_int), optional :: integ_order  ! 0D_NOT_integer
  integer(c_int), optional :: n_step  ! 0D_NOT_integer
  logical(c_bool), optional :: no_cavity  ! 0D_NOT_logical
  logical, target :: f_no_cavity
  logical, pointer :: f_no_cavity_ptr
  logical(c_bool), optional :: force_init  ! 0D_NOT_logical
  logical, target :: f_force_init
  logical, pointer :: f_force_init_ptr
  call opt_logical_in(no_cavity, f_no_cavity, f_no_cavity_ptr)
  call opt_logical_in(force_init, f_force_init, f_force_init_ptr)
  call set_ptc(e_tot, particle, taylor_order, integ_order, n_step, f_no_cavity_ptr, &
      f_force_init_ptr)

end subroutine
subroutine fortran_set_ptc_base_state (component, set_val, old_val) bind(c)

  character(kind=c_char) :: component(*)
  character(len=4096), target :: f_component
  logical(c_bool) :: set_val  ! 0D_NOT_logical
  logical :: f_set_val
  logical(c_bool) :: old_val  ! 0D_NOT_logical
  logical :: f_old_val
  call to_f_str(component, f_component)
  f_set_val = set_val
  call set_ptc_base_state(f_component, f_set_val, f_old_val)

  old_val = f_old_val
end subroutine
subroutine fortran_set_ptc_com_pointers () bind(c)

  call set_ptc_com_pointers()

end subroutine
subroutine fortran_set_ptc_quiet (channel, set, old_val) bind(c)

  integer(c_int) :: channel  ! 0D_NOT_integer
  logical(c_bool) :: set  ! 0D_NOT_logical
  logical :: f_set
  integer(c_int) :: old_val  ! 0D_NOT_integer
  f_set = set
  call set_ptc_quiet(channel, f_set, old_val)

end subroutine
subroutine fortran_set_ptc_verbose (on) bind(c)

  logical(c_bool) :: on  ! 0D_NOT_logical
  logical :: f_on
  f_on = on
  call set_ptc_verbose(f_on)

end subroutine
subroutine fortran_set_pwd_ele (lat, mode0, inductance) bind(c)

  use bmad_struct, only: lat_struct, normal_modes_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  type(c_ptr), value :: mode0  ! 0D_NOT_type
  type(normal_modes_struct), pointer :: f_mode0
  real(c_double) :: inductance  ! 0D_NOT_real
  call c_f_pointer(lat, f_lat)
  call c_f_pointer(mode0, f_mode0)
  call set_pwd_ele(f_lat, f_mode0, inductance)

end subroutine
subroutine fortran_set_status_flags (bookkeeping_state, stat) bind(c)

  use bmad_struct, only: bookkeeping_state_struct
  type(c_ptr), value :: bookkeeping_state  ! 0D_NOT_type
  type(bookkeeping_state_struct), pointer :: f_bookkeeping_state
  integer(c_int) :: stat  ! 0D_NOT_integer
  call c_f_pointer(bookkeeping_state, f_bookkeeping_state)
  call set_status_flags(f_bookkeeping_state, stat)

end subroutine
subroutine fortran_set_tune (phi_a_set, phi_b_set, dk1, eles, branch, orb, print_err, ok) &
    bind(c)

  use bmad_struct, only: branch_struct, coord_struct, ele_pointer_struct
  real(c_double) :: phi_a_set  ! 0D_NOT_real
  real(c_double) :: phi_b_set  ! 0D_NOT_real
  type(array_descriptor_t), intent(in) :: dk1
  real(rp), pointer :: f_dk1(:)
  real(c_double), pointer :: f_dk1_ptr(:)
  type(array_descriptor_t), intent(in) :: eles
  type(ele_pointer_struct), pointer :: f_eles(:)
  type(ele_pointer_struct), pointer :: f_eles_ptr(:)
  type(c_ptr), value :: branch  ! 0D_NOT_type
  type(branch_struct), pointer :: f_branch
  type(c_ptr), intent(in), value :: orb
  type(coord_struct_container_alloc), pointer :: f_orb
  logical(c_bool), optional :: print_err  ! 0D_NOT_logical
  logical, target :: f_print_err
  logical, pointer :: f_print_err_ptr
  logical(c_bool) :: ok  ! 0D_NOT_logical
  !! general array (1D_NOT_real) in
  if (c_associated(dk1%data_ptr)) then
    call c_f_pointer(dk1%data_ptr, f_dk1_ptr, [dk1%dims(1)])
    f_dk1 => f_dk1_ptr
  else
    f_dk1 => null()
  endif
  !! type array (1D_NOT_type)
  if (c_associated(eles%data_ptr)) then
    call c_f_pointer(eles%data_ptr, f_eles_ptr, [eles%dims(1)])
    f_eles => f_eles_ptr
  else
    f_eles => null()
  endif
  call c_f_pointer(branch, f_branch)
  nullify(f_orb)
  if (c_associated(orb))   call c_f_pointer(orb, f_orb)
  call opt_logical_in(print_err, f_print_err, f_print_err_ptr)
  ok = set_tune(phi_a_set, phi_b_set, f_dk1, f_eles, f_branch, f_orb%data, f_print_err_ptr)

end subroutine
subroutine fortran_set_tune_via_group_knobs (phi_set, branch, group_knobs, orb, print_err, ok) &
    bind(c)

  use bmad_struct, only: branch_struct, coord_struct
  type(array_descriptor_t), intent(in) :: phi_set
  real(rp) :: f_phi_set(2)
  real(c_double), pointer :: f_phi_set_ptr(:)
  type(c_ptr), value :: branch  ! 0D_NOT_type
  type(branch_struct), pointer :: f_branch
  type(c_ptr), intent(in) :: group_knobs(2)
  character(len=4096), target :: f_group_knobs(2)
  type(c_ptr), intent(in), value :: orb
  type(coord_struct_container_alloc), pointer :: f_orb
  logical(c_bool), optional :: print_err  ! 0D_NOT_logical
  logical, target :: f_print_err
  logical, pointer :: f_print_err_ptr
  logical(c_bool) :: ok  ! 0D_NOT_logical
  !! general array (1D_NOT_real) in
  if (c_associated(phi_set%data_ptr)) then
    call c_f_pointer(phi_set%data_ptr, f_phi_set_ptr, [phi_set%dims(1)])
    f_phi_set = f_phi_set_ptr(:)
  else
    f_phi_set_ptr => null()
  endif
  call c_f_pointer(branch, f_branch)
  call c_strs_to_f(group_knobs, f_group_knobs)
  nullify(f_orb)
  if (c_associated(orb))   call c_f_pointer(orb, f_orb)
  call opt_logical_in(print_err, f_print_err, f_print_err_ptr)
  ok = set_tune_via_group_knobs(f_phi_set, f_branch, f_group_knobs, f_orb%data, &
      f_print_err_ptr)

end subroutine
subroutine fortran_set_twiss (branch, twiss_ele, ix_ele, match_deta_ds, err_flag, print_err) &
    bind(c)

  use bmad_struct, only: branch_struct, ele_struct
  type(c_ptr), value :: branch  ! 0D_NOT_type
  type(branch_struct), pointer :: f_branch
  type(c_ptr), value :: twiss_ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_twiss_ele
  integer(c_int) :: ix_ele  ! 0D_NOT_integer
  logical(c_bool) :: match_deta_ds  ! 0D_NOT_logical
  logical :: f_match_deta_ds
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  logical(c_bool), optional :: print_err  ! 0D_NOT_logical
  logical, target :: f_print_err
  logical, pointer :: f_print_err_ptr
  call c_f_pointer(branch, f_branch)
  call c_f_pointer(twiss_ele, f_twiss_ele)
  f_match_deta_ds = match_deta_ds
  f_err_flag = err_flag
  call opt_logical_in(print_err, f_print_err, f_print_err_ptr)
  call set_twiss(f_branch, f_twiss_ele, ix_ele, f_match_deta_ds, f_err_flag, f_print_err_ptr)

end subroutine
subroutine fortran_set_z_tune (branch, z_tune, ok, print_err) bind(c)

  use bmad_struct, only: branch_struct
  type(c_ptr), value :: branch  ! 0D_NOT_type
  type(branch_struct), pointer :: f_branch
  real(c_double) :: z_tune  ! 0D_NOT_real
  logical(c_bool) :: ok  ! 0D_NOT_logical
  logical :: f_ok
  logical(c_bool), optional :: print_err  ! 0D_NOT_logical
  logical, target :: f_print_err
  logical, pointer :: f_print_err_ptr
  call c_f_pointer(branch, f_branch)
  call opt_logical_in(print_err, f_print_err, f_print_err_ptr)
  call set_z_tune(f_branch, z_tune, f_ok, f_print_err_ptr)

  ok = f_ok
end subroutine
subroutine fortran_settable_dep_var_bookkeeping (ele) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  call c_f_pointer(ele, f_ele)
  call settable_dep_var_bookkeeping(f_ele)

end subroutine
subroutine fortran_setup_high_energy_space_charge_calc (calc_on, branch, n_part, mode, &
    beam_init, closed_orb) bind(c)

  use bmad_struct, only: beam_init_struct, branch_struct, coord_struct, normal_modes_struct
  logical(c_bool) :: calc_on  ! 0D_NOT_logical
  logical :: f_calc_on
  type(c_ptr), value :: branch  ! 0D_NOT_type
  type(branch_struct), pointer :: f_branch
  real(c_double) :: n_part  ! 0D_NOT_real
  type(c_ptr), value :: mode  ! 0D_NOT_type
  type(normal_modes_struct), pointer :: f_mode
  type(c_ptr), value :: beam_init  ! 0D_NOT_type
  type(beam_init_struct), pointer :: f_beam_init
  type(array_descriptor_t), intent(in) :: closed_orb
  type(coord_struct), pointer :: f_closed_orb(:)
  type(coord_struct), pointer :: f_closed_orb_ptr(:)
  f_calc_on = calc_on
  call c_f_pointer(branch, f_branch)
  call c_f_pointer(mode, f_mode)
  nullify(f_beam_init)
  if (c_associated(beam_init))   call c_f_pointer(beam_init, f_beam_init)
  !! type array (1D_NOT_type)
  if (c_associated(closed_orb%data_ptr)) then
    call c_f_pointer(closed_orb%data_ptr, f_closed_orb_ptr, [closed_orb%dims(1)])
    f_closed_orb(0:) => f_closed_orb_ptr
  else
    f_closed_orb => null()
  endif
  call setup_high_energy_space_charge_calc(f_calc_on, f_branch, n_part, f_mode, f_beam_init, &
      f_closed_orb)

end subroutine
subroutine fortran_sigma_mat_ptc_to_bmad (sigma_mat_ptc, beta0, sigma_mat_bmad) bind(c)

  type(array_descriptor_t), intent(in) :: sigma_mat_ptc
  real(rp) :: f_sigma_mat_ptc(6,6)
  real(c_double), pointer :: f_sigma_mat_ptc_ptr(:)
  real(c_double) :: beta0  ! 0D_NOT_real
  type(array_descriptor_t), intent(in) :: sigma_mat_bmad
  real(rp) :: f_sigma_mat_bmad(6,6)
  real(c_double), pointer :: f_sigma_mat_bmad_ptr(:)
  !! general array (2D_NOT_real) in
  if (c_associated(sigma_mat_ptc%data_ptr)) then
    call c_f_pointer(sigma_mat_ptc%data_ptr, f_sigma_mat_ptc_ptr, [product(sigma_mat_ptc%dims(1:sigma_mat_ptc%rank))])
    call vec2mat(f_sigma_mat_ptc_ptr, f_sigma_mat_ptc)
  else
    f_sigma_mat_ptc_ptr => null()
  endif
  !! general array (2D_NOT_real) out
  if (c_associated(sigma_mat_bmad%data_ptr)) then
    call c_f_pointer(sigma_mat_bmad%data_ptr, f_sigma_mat_bmad_ptr, [product(sigma_mat_bmad%dims(1:sigma_mat_bmad%rank))])
    ! output-only
  else
    f_sigma_mat_bmad_ptr => null()
  endif
  call sigma_mat_ptc_to_bmad(f_sigma_mat_ptc, beta0, f_sigma_mat_bmad)

  ! out: f_sigma_mat_bmad 2D_NOT_real
  if (c_associated(sigma_mat_bmad%data_ptr)) f_sigma_mat_bmad_ptr = mat2vec(f_sigma_mat_bmad, product(sigma_mat_bmad%dims(1:sigma_mat_bmad%rank)))
end subroutine
subroutine fortran_significant_difference (value1, value2, abs_tol, rel_tol, is_different) &
    bind(c)

  real(c_double) :: value1  ! 0D_NOT_real
  real(c_double) :: value2  ! 0D_NOT_real
  real(c_double), optional :: abs_tol  ! 0D_NOT_real
  real(c_double), optional :: rel_tol  ! 0D_NOT_real
  logical(c_bool) :: is_different  ! 0D_NOT_logical
  is_different = significant_difference(value1, value2, abs_tol, rel_tol)

end subroutine
subroutine fortran_skip_ele_blender (ele, skip) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  logical(c_bool) :: skip  ! 0D_NOT_logical
  call c_f_pointer(ele, f_ele)
  skip = skip_ele_blender(f_ele)

end subroutine
subroutine fortran_slice_lattice (lat, ele_list, error, do_bookkeeping, set_phase_zero) bind(c)

  use bmad_struct, only: lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  character(kind=c_char) :: ele_list(*)
  character(len=4096), target :: f_ele_list
  logical(c_bool) :: error  ! 0D_NOT_logical
  logical :: f_error
  logical(c_bool), optional :: do_bookkeeping  ! 0D_NOT_logical
  logical, target :: f_do_bookkeeping
  logical, pointer :: f_do_bookkeeping_ptr
  logical(c_bool), optional :: set_phase_zero  ! 0D_NOT_logical
  logical, target :: f_set_phase_zero
  logical, pointer :: f_set_phase_zero_ptr
  call c_f_pointer(lat, f_lat)
  call to_f_str(ele_list, f_ele_list)
  call opt_logical_in(do_bookkeeping, f_do_bookkeeping, f_do_bookkeeping_ptr)
  call opt_logical_in(set_phase_zero, f_set_phase_zero, f_set_phase_zero_ptr)
  call slice_lattice(f_lat, f_ele_list, f_error, f_do_bookkeeping_ptr, f_set_phase_zero_ptr)

  error = f_error
end subroutine
subroutine fortran_soft_quadrupole_edge_kick (ele, param, particle_at, orbit, mat6, &
    make_matrix) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  integer(c_int) :: particle_at  ! 0D_NOT_integer
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  type(array_descriptor_t), intent(in) :: mat6
  real(rp) :: f_mat6(6,6)
  real(c_double), pointer :: f_mat6_ptr(:)
  logical(c_bool), optional :: make_matrix  ! 0D_NOT_logical
  logical, target :: f_make_matrix
  logical, pointer :: f_make_matrix_ptr
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  call c_f_pointer(orbit, f_orbit)
  !! general array (2D_NOT_real) inout
  if (c_associated(mat6%data_ptr)) then
    call c_f_pointer(mat6%data_ptr, f_mat6_ptr, [product(mat6%dims(1:mat6%rank))])
    call vec2mat(f_mat6_ptr, f_mat6)
  else
    f_mat6_ptr => null()
  endif
  call opt_logical_in(make_matrix, f_make_matrix, f_make_matrix_ptr)
  call soft_quadrupole_edge_kick(f_ele, f_param, particle_at, f_orbit, f_mat6, &
      f_make_matrix_ptr)

end subroutine
subroutine fortran_sol_quad_mat6_calc (ks_in, k1_in, tilt, length, ele, orbit, mat6, &
    make_matrix) bind(c)

  use bmad_struct, only: coord_struct, ele_struct
  real(c_double) :: ks_in  ! 0D_NOT_real
  real(c_double) :: k1_in  ! 0D_NOT_real
  real(c_double) :: tilt  ! 0D_NOT_real
  real(c_double) :: length  ! 0D_NOT_real
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  type(array_descriptor_t), intent(in) :: mat6
  real(rp) :: f_mat6(6,6)
  real(c_double), pointer :: f_mat6_ptr(:)
  logical(c_bool), optional :: make_matrix  ! 0D_NOT_logical
  logical, target :: f_make_matrix
  logical, pointer :: f_make_matrix_ptr
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(orbit, f_orbit)
  !! general array (2D_NOT_real) inout
  if (c_associated(mat6%data_ptr)) then
    call c_f_pointer(mat6%data_ptr, f_mat6_ptr, [product(mat6%dims(1:mat6%rank))])
    call vec2mat(f_mat6_ptr, f_mat6)
  else
    f_mat6_ptr => null()
  endif
  call opt_logical_in(make_matrix, f_make_matrix, f_make_matrix_ptr)
  call sol_quad_mat6_calc(ks_in, k1_in, tilt, length, f_ele, f_orbit, f_mat6, &
      f_make_matrix_ptr)

end subroutine
subroutine fortran_solve_psi_adaptive (t0, t1, p0, args, p1) bind(c)

  real(c_double) :: t0  ! 0D_NOT_real
  real(c_double) :: t1  ! 0D_NOT_real
  real(c_double) :: p0  ! 0D_NOT_real
  type(array_descriptor_t), intent(in) :: args
  REAL(rp) :: f_args(1:8)
  real(c_double), pointer :: f_args_ptr(:)
  real(c_double) :: p1  ! 0D_NOT_real
  !! general array (1D_NOT_real) in
  if (c_associated(args%data_ptr)) then
    call c_f_pointer(args%data_ptr, f_args_ptr, [args%dims(1)])
    f_args = f_args_ptr(:)
  else
    f_args_ptr => null()
  endif
  call solve_psi_adaptive(t0, t1, p0, f_args, p1)

end subroutine
subroutine fortran_solve_psi_fixed_steps (t0, t1, p0, args, t, p) bind(c)

  real(c_double) :: t0  ! 0D_NOT_real
  real(c_double) :: t1  ! 0D_NOT_real
  real(c_double) :: p0  ! 0D_NOT_real
  type(array_descriptor_t), intent(in) :: args
  REAL(rp) :: f_args(1:8)
  real(c_double), pointer :: f_args_ptr(:)
  type(array_descriptor_t), intent(in) :: t
  REAL(rp), pointer :: f_t(:)
  real(c_double), pointer :: f_t_ptr(:)
  type(array_descriptor_t), intent(in) :: p
  REAL(rp), pointer :: f_p(:)
  real(c_double), pointer :: f_p_ptr(:)
  !! general array (1D_NOT_real) in
  if (c_associated(args%data_ptr)) then
    call c_f_pointer(args%data_ptr, f_args_ptr, [args%dims(1)])
    f_args = f_args_ptr(:)
  else
    f_args_ptr => null()
  endif
  !! general array (1D_NOT_real) inout
  if (c_associated(t%data_ptr)) then
    call c_f_pointer(t%data_ptr, f_t_ptr, [t%dims(1)])
    f_t => f_t_ptr
  else
    f_t => null()
  endif
  !! general array (1D_NOT_real) inout
  if (c_associated(p%data_ptr)) then
    call c_f_pointer(p%data_ptr, f_p_ptr, [p%dims(1)])
    f_p => f_p_ptr
  else
    f_p => null()
  endif
  call solve_psi_fixed_steps(t0, t1, p0, f_args, f_t, f_p)

end subroutine
subroutine fortran_sort_complex_taylor_terms (complex_taylor_in, complex_taylor_sorted) bind(c)

  use bmad_struct, only: complex_taylor_struct
  type(c_ptr), value :: complex_taylor_in  ! 0D_NOT_type
  type(complex_taylor_struct), pointer :: f_complex_taylor_in
  type(c_ptr), value :: complex_taylor_sorted  ! 0D_NOT_type
  type(complex_taylor_struct), pointer :: f_complex_taylor_sorted
  call c_f_pointer(complex_taylor_in, f_complex_taylor_in)
  call c_f_pointer(complex_taylor_sorted, f_complex_taylor_sorted)
  call sort_complex_taylor_terms(f_complex_taylor_in, f_complex_taylor_sorted)

end subroutine
subroutine fortran_space_charge_cathodeimages (mesh3d, direct_field_calc, &
    integrated_green_function, image_method) bind(c)

  use open_spacecharge_mod, only: mesh3d_struct
  type(c_ptr), value :: mesh3d  ! 0D_NOT_type
  type(mesh3d_struct), pointer :: f_mesh3d
  logical(c_bool), optional :: direct_field_calc  ! 0D_NOT_logical
  logical, target :: f_direct_field_calc
  logical, pointer :: f_direct_field_calc_ptr
  logical(c_bool), optional :: integrated_green_function  ! 0D_NOT_logical
  logical, target :: f_integrated_green_function
  logical, pointer :: f_integrated_green_function_ptr
  integer(c_int), optional :: image_method  ! 0D_NOT_integer
  call c_f_pointer(mesh3d, f_mesh3d)
  call opt_logical_in(direct_field_calc, f_direct_field_calc, f_direct_field_calc_ptr)
  call opt_logical_in(integrated_green_function, f_integrated_green_function, f_integrated_green_function_ptr)
  call space_charge_cathodeimages(f_mesh3d, f_direct_field_calc_ptr, &
      f_integrated_green_function_ptr, image_method)

end subroutine
subroutine fortran_space_charge_freespace (mesh3d, direct_field_calc, &
    integrated_green_function) bind(c)

  use open_spacecharge_mod, only: mesh3d_struct
  type(c_ptr), value :: mesh3d  ! 0D_NOT_type
  type(mesh3d_struct), pointer :: f_mesh3d
  logical(c_bool), optional :: direct_field_calc  ! 0D_NOT_logical
  logical, target :: f_direct_field_calc
  logical, pointer :: f_direct_field_calc_ptr
  logical(c_bool), optional :: integrated_green_function  ! 0D_NOT_logical
  logical, target :: f_integrated_green_function
  logical, pointer :: f_integrated_green_function_ptr
  call c_f_pointer(mesh3d, f_mesh3d)
  call opt_logical_in(direct_field_calc, f_direct_field_calc, f_direct_field_calc_ptr)
  call opt_logical_in(integrated_green_function, f_integrated_green_function, f_integrated_green_function_ptr)
  call space_charge_freespace(f_mesh3d, f_direct_field_calc_ptr, &
      f_integrated_green_function_ptr)

end subroutine
subroutine fortran_space_charge_rectpipe (mesh3d, apipe, bpipe, direct_field_calc, &
    integrated_green_function) bind(c)

  use open_spacecharge_mod, only: mesh3d_struct
  type(c_ptr), value :: mesh3d  ! 0D_NOT_type
  type(mesh3d_struct), pointer :: f_mesh3d
  real(c_double) :: apipe  ! 0D_NOT_real
  real(c_double) :: bpipe  ! 0D_NOT_real
  logical(c_bool), optional :: direct_field_calc  ! 0D_NOT_logical
  logical, target :: f_direct_field_calc
  logical, pointer :: f_direct_field_calc_ptr
  logical(c_bool), optional :: integrated_green_function  ! 0D_NOT_logical
  logical, target :: f_integrated_green_function
  logical, pointer :: f_integrated_green_function_ptr
  call c_f_pointer(mesh3d, f_mesh3d)
  call opt_logical_in(direct_field_calc, f_direct_field_calc, f_direct_field_calc_ptr)
  call opt_logical_in(integrated_green_function, f_integrated_green_function, f_integrated_green_function_ptr)
  call space_charge_rectpipe(f_mesh3d, apipe, bpipe, f_direct_field_calc_ptr, &
      f_integrated_green_function_ptr)

end subroutine
subroutine fortran_spin_concat_linear_maps (err_flag, map1, branch, n1, n2, map1_ele, orbit, &
    excite_zero) bind(c)

  use bmad_struct, only: branch_struct, coord_struct, spin_orbit_map1_struct
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  type(c_ptr), value :: map1  ! 0D_NOT_type
  type(spin_orbit_map1_struct), pointer :: f_map1
  type(c_ptr), value :: branch  ! 0D_NOT_type
  type(branch_struct), pointer :: f_branch
  integer(c_int) :: n1  ! 0D_NOT_integer
  integer(c_int) :: n2  ! 0D_NOT_integer
  type(array_descriptor_t), intent(in) :: map1_ele
  type(spin_orbit_map1_struct), pointer :: f_map1_ele(:)
  type(spin_orbit_map1_struct), pointer :: f_map1_ele_ptr(:)
  type(array_descriptor_t), intent(in) :: orbit
  type(coord_struct), pointer :: f_orbit(:)
  type(coord_struct), pointer :: f_orbit_ptr(:)
  type(c_ptr), intent(in), optional :: excite_zero(3)
  character(len=4096), target :: f_excite_zero(3)
  character(len=4096), pointer :: f_excite_zero_ptr(:)
  call c_f_pointer(map1, f_map1)
  call c_f_pointer(branch, f_branch)
  !! type array (1D_NOT_type)
  if (c_associated(map1_ele%data_ptr)) then
    call c_f_pointer(map1_ele%data_ptr, f_map1_ele_ptr, [map1_ele%dims(1)])
    f_map1_ele(0:) => f_map1_ele_ptr
  else
    f_map1_ele => null()
  endif
  !! type array (1D_NOT_type)
  if (c_associated(orbit%data_ptr)) then
    call c_f_pointer(orbit%data_ptr, f_orbit_ptr, [orbit%dims(1)])
    f_orbit(0:) => f_orbit_ptr
  else
    f_orbit => null()
  endif
  if (present(excite_zero)) then
    call c_strs_to_f(excite_zero, f_excite_zero)
    f_excite_zero_ptr => f_excite_zero
  else
    f_excite_zero_ptr => null()
  endif
  call spin_concat_linear_maps(f_err_flag, f_map1, f_branch, n1, n2, f_map1_ele, f_orbit, &
      f_excite_zero_ptr)

  err_flag = f_err_flag
end subroutine
subroutine fortran_spin_depolarization_rate (branch, match_info, rad_int_by_ele, depol_rate) &
    bind(c)

  use bmad_struct, only: branch_struct, rad_int_all_ele_struct, spin_matching_struct
  type(c_ptr), value :: branch  ! 0D_NOT_type
  type(branch_struct), pointer :: f_branch
  type(array_descriptor_t), intent(in) :: match_info
  type(spin_matching_struct), pointer :: f_match_info(:)
  type(spin_matching_struct), pointer :: f_match_info_ptr(:)
  type(c_ptr), value :: rad_int_by_ele  ! 0D_NOT_type
  type(rad_int_all_ele_struct), pointer :: f_rad_int_by_ele
  real(c_double) :: depol_rate  ! 0D_NOT_real
  call c_f_pointer(branch, f_branch)
  !! type array (1D_NOT_type)
  if (c_associated(match_info%data_ptr)) then
    call c_f_pointer(match_info%data_ptr, f_match_info_ptr, [match_info%dims(1)])
    f_match_info(0:) => f_match_info_ptr
  else
    f_match_info => null()
  endif
  call c_f_pointer(rad_int_by_ele, f_rad_int_by_ele)
  depol_rate = spin_depolarization_rate(f_branch, f_match_info, f_rad_int_by_ele)

end subroutine
subroutine fortran_spin_dn_dpz_from_mat8 (mat_1turn, dn_dpz_partial, error, dn_dpz) bind(c)

  type(array_descriptor_t), intent(in) :: mat_1turn
  real(rp) :: f_mat_1turn(8,8)
  real(c_double), pointer :: f_mat_1turn_ptr(:)
  type(array_descriptor_t), intent(in) :: dn_dpz_partial
  real(rp) :: f_dn_dpz_partial(3,3)
  real(c_double), pointer :: f_dn_dpz_partial_ptr(:)
  logical(c_bool) :: error  ! 0D_NOT_logical
  logical :: f_error
  type(array_descriptor_t), intent(in) :: dn_dpz
  real(rp) :: f_dn_dpz(3)
  real(c_double), pointer :: f_dn_dpz_ptr(:)
  !! general array (2D_NOT_real) in
  if (c_associated(mat_1turn%data_ptr)) then
    call c_f_pointer(mat_1turn%data_ptr, f_mat_1turn_ptr, [product(mat_1turn%dims(1:mat_1turn%rank))])
    call vec2mat(f_mat_1turn_ptr, f_mat_1turn)
  else
    f_mat_1turn_ptr => null()
  endif
  !! general array (2D_NOT_real) in
  if (c_associated(dn_dpz_partial%data_ptr)) then
    call c_f_pointer(dn_dpz_partial%data_ptr, f_dn_dpz_partial_ptr, [product(dn_dpz_partial%dims(1:dn_dpz_partial%rank))])
    call vec2mat(f_dn_dpz_partial_ptr, f_dn_dpz_partial)
  else
    f_dn_dpz_partial_ptr => null()
  endif
  !! general array (1D_NOT_real) out
  if (c_associated(dn_dpz%data_ptr)) then
    call c_f_pointer(dn_dpz%data_ptr, f_dn_dpz_ptr, [dn_dpz%dims(1)])
    ! output-only
  else
    f_dn_dpz_ptr => null()
  endif
  f_dn_dpz = spin_dn_dpz_from_mat8(f_mat_1turn, f_dn_dpz_partial, f_error)

  error = f_error
  ! out: f_dn_dpz 1D_NOT_real
  if (c_associated(dn_dpz%data_ptr)) then
    call c_f_pointer(dn_dpz%data_ptr, f_dn_dpz_ptr, [dn_dpz%dims(1)])
    f_dn_dpz_ptr = f_dn_dpz(:)
  endif
end subroutine
subroutine fortran_spin_dn_dpz_from_qmap (orb_mat, q_map, dn_dpz_partial, dn_dpz_partial2, &
    error, n0, dn_dpz) bind(c)

  type(array_descriptor_t), intent(in) :: orb_mat
  real(rp) :: f_orb_mat(6,6)
  real(c_double), pointer :: f_orb_mat_ptr(:)
  type(array_descriptor_t), intent(in) :: q_map
  real(rp) :: f_q_map(0:3,0:6)
  real(c_double), pointer :: f_q_map_ptr(:)
  type(array_descriptor_t), intent(in) :: dn_dpz_partial
  real(rp) :: f_dn_dpz_partial(3,3)
  real(c_double), pointer :: f_dn_dpz_partial_ptr(:)
  type(array_descriptor_t), intent(in) :: dn_dpz_partial2
  real(rp) :: f_dn_dpz_partial2(3,3)
  real(c_double), pointer :: f_dn_dpz_partial2_ptr(:)
  logical(c_bool) :: error  ! 0D_NOT_logical
  logical :: f_error
  type(array_descriptor_t), intent(in) :: n0
  real(rp) :: f_n0(3)
  real(c_double), pointer :: f_n0_ptr(:)
  type(array_descriptor_t), intent(in) :: dn_dpz
  real(rp) :: f_dn_dpz(3)
  real(c_double), pointer :: f_dn_dpz_ptr(:)
  !! general array (2D_NOT_real) in
  if (c_associated(orb_mat%data_ptr)) then
    call c_f_pointer(orb_mat%data_ptr, f_orb_mat_ptr, [product(orb_mat%dims(1:orb_mat%rank))])
    call vec2mat(f_orb_mat_ptr, f_orb_mat)
  else
    f_orb_mat_ptr => null()
  endif
  !! general array (2D_NOT_real) in
  if (c_associated(q_map%data_ptr)) then
    call c_f_pointer(q_map%data_ptr, f_q_map_ptr, [product(q_map%dims(1:q_map%rank))])
    call vec2mat(f_q_map_ptr, f_q_map)
  else
    f_q_map_ptr => null()
  endif
  !! general array (2D_NOT_real) in
  if (c_associated(dn_dpz_partial%data_ptr)) then
    call c_f_pointer(dn_dpz_partial%data_ptr, f_dn_dpz_partial_ptr, [product(dn_dpz_partial%dims(1:dn_dpz_partial%rank))])
    call vec2mat(f_dn_dpz_partial_ptr, f_dn_dpz_partial)
  else
    f_dn_dpz_partial_ptr => null()
  endif
  !! general array (2D_NOT_real) in
  if (c_associated(dn_dpz_partial2%data_ptr)) then
    call c_f_pointer(dn_dpz_partial2%data_ptr, f_dn_dpz_partial2_ptr, [product(dn_dpz_partial2%dims(1:dn_dpz_partial2%rank))])
    call vec2mat(f_dn_dpz_partial2_ptr, f_dn_dpz_partial2)
  else
    f_dn_dpz_partial2_ptr => null()
  endif
  !! general array (1D_NOT_real) in
  if (c_associated(n0%data_ptr)) then
    call c_f_pointer(n0%data_ptr, f_n0_ptr, [n0%dims(1)])
    f_n0 = f_n0_ptr(:)
  else
    f_n0_ptr => null()
  endif
  !! general array (1D_NOT_real) out
  if (c_associated(dn_dpz%data_ptr)) then
    call c_f_pointer(dn_dpz%data_ptr, f_dn_dpz_ptr, [dn_dpz%dims(1)])
    ! output-only
  else
    f_dn_dpz_ptr => null()
  endif
  f_dn_dpz = spin_dn_dpz_from_qmap(f_orb_mat, f_q_map, f_dn_dpz_partial, f_dn_dpz_partial2, &
      f_error, f_n0)

  error = f_error
  ! out: f_dn_dpz 1D_NOT_real
  if (c_associated(dn_dpz%data_ptr)) then
    call c_f_pointer(dn_dpz%data_ptr, f_dn_dpz_ptr, [dn_dpz%dims(1)])
    f_dn_dpz_ptr = f_dn_dpz(:)
  endif
end subroutine
subroutine fortran_spin_map1_normalize (spin1) bind(c)

  type(array_descriptor_t), intent(in) :: spin1
  real(rp) :: f_spin1(0:3,0:6)
  real(c_double), pointer :: f_spin1_ptr(:)
  !! general array (2D_NOT_real) inout
  if (c_associated(spin1%data_ptr)) then
    call c_f_pointer(spin1%data_ptr, f_spin1_ptr, [product(spin1%dims(1:spin1%rank))])
    call vec2mat(f_spin1_ptr, f_spin1)
  else
    f_spin1_ptr => null()
  endif
  call spin_map1_normalize(f_spin1)

end subroutine
subroutine fortran_spin_mat8_resonance_strengths (orb_evec, mat8, xi_sum, xi_diff) bind(c)

  type(array_descriptor_t), intent(in) :: orb_evec
  complex(rp) :: f_orb_evec(6)
  complex(c_double_complex), pointer :: f_orb_evec_ptr(:)
  type(array_descriptor_t), intent(in) :: mat8
  real(rp) :: f_mat8(6,6)
  real(c_double), pointer :: f_mat8_ptr(:)
  real(c_double) :: xi_sum  ! 0D_NOT_real
  real(c_double) :: xi_diff  ! 0D_NOT_real
  !! general array (1D_NOT_complex) in
  if (c_associated(orb_evec%data_ptr)) then
    call c_f_pointer(orb_evec%data_ptr, f_orb_evec_ptr, [orb_evec%dims(1)])
    f_orb_evec = f_orb_evec_ptr(:)
  else
    f_orb_evec_ptr => null()
  endif
  !! general array (2D_NOT_real) in
  if (c_associated(mat8%data_ptr)) then
    call c_f_pointer(mat8%data_ptr, f_mat8_ptr, [product(mat8%dims(1:mat8%rank))])
    call vec2mat(f_mat8_ptr, f_mat8)
  else
    f_mat8_ptr => null()
  endif
  call spin_mat8_resonance_strengths(f_orb_evec, f_mat8, xi_sum, xi_diff)

end subroutine
subroutine fortran_spin_mat_to_eigen (orb_mat, spin_map, orb_eval, orb_evec, n0, spin_evec, &
    error) bind(c)

  type(array_descriptor_t), intent(in) :: orb_mat
  real(rp) :: f_orb_mat(6,6)
  real(c_double), pointer :: f_orb_mat_ptr(:)
  type(array_descriptor_t), intent(in) :: spin_map
  real(rp) :: f_spin_map(0:3,0:6)
  real(c_double), pointer :: f_spin_map_ptr(:)
  type(array_descriptor_t), intent(in) :: orb_eval
  complex(rp) :: f_orb_eval(6)
  complex(c_double_complex), pointer :: f_orb_eval_ptr(:)
  type(array_descriptor_t), intent(in) :: orb_evec
  complex(rp) :: f_orb_evec(6,6)
  complex(c_double_complex), pointer :: f_orb_evec_ptr(:)
  type(array_descriptor_t), intent(in) :: n0
  real(rp) :: f_n0(3)
  real(c_double), pointer :: f_n0_ptr(:)
  type(array_descriptor_t), intent(in) :: spin_evec
  complex(rp) :: f_spin_evec(6,3)
  complex(c_double_complex), pointer :: f_spin_evec_ptr(:)
  logical(c_bool) :: error  ! 0D_NOT_logical
  logical :: f_error
  !! general array (2D_NOT_real) in
  if (c_associated(orb_mat%data_ptr)) then
    call c_f_pointer(orb_mat%data_ptr, f_orb_mat_ptr, [product(orb_mat%dims(1:orb_mat%rank))])
    call vec2mat(f_orb_mat_ptr, f_orb_mat)
  else
    f_orb_mat_ptr => null()
  endif
  !! general array (2D_NOT_real) in
  if (c_associated(spin_map%data_ptr)) then
    call c_f_pointer(spin_map%data_ptr, f_spin_map_ptr, [product(spin_map%dims(1:spin_map%rank))])
    call vec2mat(f_spin_map_ptr, f_spin_map)
  else
    f_spin_map_ptr => null()
  endif
  !! general array (1D_NOT_complex) out
  if (c_associated(orb_eval%data_ptr)) then
    call c_f_pointer(orb_eval%data_ptr, f_orb_eval_ptr, [orb_eval%dims(1)])
    ! output-only
  else
    f_orb_eval_ptr => null()
  endif
  !! general array (2D_NOT_complex) out
  if (c_associated(orb_evec%data_ptr)) then
    call c_f_pointer(orb_evec%data_ptr, f_orb_evec_ptr, [product(orb_evec%dims(1:orb_evec%rank))])
    ! output-only
  else
    f_orb_evec_ptr => null()
  endif
  !! general array (1D_NOT_real) out
  if (c_associated(n0%data_ptr)) then
    call c_f_pointer(n0%data_ptr, f_n0_ptr, [n0%dims(1)])
    ! output-only
  else
    f_n0_ptr => null()
  endif
  !! general array (2D_NOT_complex) out
  if (c_associated(spin_evec%data_ptr)) then
    call c_f_pointer(spin_evec%data_ptr, f_spin_evec_ptr, [product(spin_evec%dims(1:spin_evec%rank))])
    ! output-only
  else
    f_spin_evec_ptr => null()
  endif
  call spin_mat_to_eigen(f_orb_mat, f_spin_map, f_orb_eval, f_orb_evec, f_n0, f_spin_evec, &
      f_error)

  ! out: f_orb_eval 1D_NOT_complex
  if (c_associated(orb_eval%data_ptr)) then
    call c_f_pointer(orb_eval%data_ptr, f_orb_eval_ptr, [orb_eval%dims(1)])
    f_orb_eval_ptr = f_orb_eval(:)
  endif
  ! out: f_orb_evec 2D_NOT_complex
  if (c_associated(orb_evec%data_ptr)) f_orb_evec_ptr = mat2vec(f_orb_evec, product(orb_evec%dims(1:orb_evec%rank)))
  ! out: f_n0 1D_NOT_real
  if (c_associated(n0%data_ptr)) then
    call c_f_pointer(n0%data_ptr, f_n0_ptr, [n0%dims(1)])
    f_n0_ptr = f_n0(:)
  endif
  ! out: f_spin_evec 2D_NOT_complex
  if (c_associated(spin_evec%data_ptr)) f_spin_evec_ptr = mat2vec(f_spin_evec, product(spin_evec%dims(1:spin_evec%rank)))
  error = f_error
end subroutine
subroutine fortran_spin_omega (field, orbit, sign_z_vel, phase_space_coords, omega) bind(c)

  use bmad_struct, only: coord_struct, em_field_struct
  type(c_ptr), value :: field  ! 0D_NOT_type
  type(em_field_struct), pointer :: f_field
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  integer(c_int) :: sign_z_vel  ! 0D_NOT_integer
  logical(c_bool), optional :: phase_space_coords  ! 0D_NOT_logical
  logical, target :: f_phase_space_coords
  logical, pointer :: f_phase_space_coords_ptr
  type(array_descriptor_t), intent(in) :: omega
  real(rp) :: f_omega(3)
  real(c_double), pointer :: f_omega_ptr(:)
  call c_f_pointer(field, f_field)
  call c_f_pointer(orbit, f_orbit)
  call opt_logical_in(phase_space_coords, f_phase_space_coords, f_phase_space_coords_ptr)
  !! general array (1D_NOT_real) out
  if (c_associated(omega%data_ptr)) then
    call c_f_pointer(omega%data_ptr, f_omega_ptr, [omega%dims(1)])
    ! output-only
  else
    f_omega_ptr => null()
  endif
  f_omega = spin_omega(f_field, f_orbit, sign_z_vel, f_phase_space_coords_ptr)

  ! out: f_omega 1D_NOT_real
  if (c_associated(omega%data_ptr)) then
    call c_f_pointer(omega%data_ptr, f_omega_ptr, [omega%dims(1)])
    f_omega_ptr = f_omega(:)
  endif
end subroutine
subroutine fortran_spin_quat_resonance_strengths (orb_evec, spin_q, xi_sum, xi_diff) bind(c)

  type(array_descriptor_t), intent(in) :: orb_evec
  complex(rp) :: f_orb_evec(6)
  complex(c_double_complex), pointer :: f_orb_evec_ptr(:)
  type(array_descriptor_t), intent(in) :: spin_q
  real(rp) :: f_spin_q(0:3,0:6)
  real(c_double), pointer :: f_spin_q_ptr(:)
  real(c_double) :: xi_sum  ! 0D_NOT_real
  real(c_double) :: xi_diff  ! 0D_NOT_real
  !! general array (1D_NOT_complex) in
  if (c_associated(orb_evec%data_ptr)) then
    call c_f_pointer(orb_evec%data_ptr, f_orb_evec_ptr, [orb_evec%dims(1)])
    f_orb_evec = f_orb_evec_ptr(:)
  else
    f_orb_evec_ptr => null()
  endif
  !! general array (2D_NOT_real) in
  if (c_associated(spin_q%data_ptr)) then
    call c_f_pointer(spin_q%data_ptr, f_spin_q_ptr, [product(spin_q%dims(1:spin_q%rank))])
    call vec2mat(f_spin_q_ptr, f_spin_q)
  else
    f_spin_q_ptr => null()
  endif
  call spin_quat_resonance_strengths(f_orb_evec, f_spin_q, xi_sum, xi_diff)

end subroutine
subroutine fortran_spin_taylor_to_linear (spin_taylor, normalize, dref_orb, is_on, spin_map1) &
    bind(c)

  use bmad_struct, only: taylor_struct
  type(array_descriptor_t), intent(in) :: spin_taylor
  type(taylor_struct), pointer :: f_spin_taylor(:)
  type(taylor_struct), pointer :: f_spin_taylor_ptr(:)
  logical(c_bool) :: normalize  ! 0D_NOT_logical
  logical :: f_normalize
  type(array_descriptor_t), intent(in) :: dref_orb
  real(rp) :: f_dref_orb(6)
  real(c_double), pointer :: f_dref_orb_ptr(:)
  logical(c_bool) :: is_on  ! 0D_NOT_logical
  logical :: f_is_on
  type(array_descriptor_t), intent(in) :: spin_map1
  real(rp) :: f_spin_map1(0:3,0:6)
  real(c_double), pointer :: f_spin_map1_ptr(:)
  !! type array (1D_NOT_type)
  if (c_associated(spin_taylor%data_ptr)) then
    call c_f_pointer(spin_taylor%data_ptr, f_spin_taylor_ptr, [spin_taylor%dims(1)])
    f_spin_taylor(0:) => f_spin_taylor_ptr
  else
    f_spin_taylor => null()
  endif
  f_normalize = normalize
  !! general array (1D_NOT_real) in
  if (c_associated(dref_orb%data_ptr)) then
    call c_f_pointer(dref_orb%data_ptr, f_dref_orb_ptr, [dref_orb%dims(1)])
    f_dref_orb = f_dref_orb_ptr(:)
  else
    f_dref_orb_ptr => null()
  endif
  f_is_on = is_on
  !! general array (2D_NOT_real) out
  if (c_associated(spin_map1%data_ptr)) then
    call c_f_pointer(spin_map1%data_ptr, f_spin_map1_ptr, [product(spin_map1%dims(1:spin_map1%rank))])
    ! output-only
  else
    f_spin_map1_ptr => null()
  endif
  f_spin_map1 = spin_taylor_to_linear(f_spin_taylor, f_normalize, f_dref_orb, f_is_on)

  ! out: f_spin_map1 2D_NOT_real
  if (c_associated(spin_map1%data_ptr)) f_spin_map1_ptr = mat2vec(f_spin_map1, product(spin_map1%dims(1:spin_map1%rank)))
end subroutine
subroutine fortran_spinor_to_polar (spinor, polar) bind(c)

  use bmad_struct, only: spin_polar_struct
  type(array_descriptor_t), intent(in) :: spinor
  complex(rp) :: f_spinor(2)
  complex(c_double_complex), pointer :: f_spinor_ptr(:)
  type(c_ptr), value :: polar  ! 0D_NOT_type
  type(spin_polar_struct), pointer :: f_polar
  !! general array (1D_NOT_complex) in
  if (c_associated(spinor%data_ptr)) then
    call c_f_pointer(spinor%data_ptr, f_spinor_ptr, [spinor%dims(1)])
    f_spinor = f_spinor_ptr(:)
  else
    f_spinor_ptr => null()
  endif
  call c_f_pointer(polar, f_polar)
  f_polar = spinor_to_polar(f_spinor)

end subroutine
subroutine fortran_spinor_to_vec (spinor, vec) bind(c)

  type(array_descriptor_t), intent(in) :: spinor
  complex(rp) :: f_spinor(2)
  complex(c_double_complex), pointer :: f_spinor_ptr(:)
  type(array_descriptor_t), intent(in) :: vec
  real(rp) :: f_vec(3)
  real(c_double), pointer :: f_vec_ptr(:)
  !! general array (1D_NOT_complex) in
  if (c_associated(spinor%data_ptr)) then
    call c_f_pointer(spinor%data_ptr, f_spinor_ptr, [spinor%dims(1)])
    f_spinor = f_spinor_ptr(:)
  else
    f_spinor_ptr => null()
  endif
  !! general array (1D_NOT_real) out
  if (c_associated(vec%data_ptr)) then
    call c_f_pointer(vec%data_ptr, f_vec_ptr, [vec%dims(1)])
    ! output-only
  else
    f_vec_ptr => null()
  endif
  f_vec = spinor_to_vec(f_spinor)

  ! out: f_vec 1D_NOT_real
  if (c_associated(vec%data_ptr)) then
    call c_f_pointer(vec%data_ptr, f_vec_ptr, [vec%dims(1)])
    f_vec_ptr = f_vec(:)
  endif
end subroutine
subroutine fortran_spline_fit_orbit (start_orb, end_orb, spline_x, spline_y) bind(c)

  use bmad_struct, only: coord_struct
  type(c_ptr), value :: start_orb  ! 0D_NOT_type
  type(coord_struct), pointer :: f_start_orb
  type(c_ptr), value :: end_orb  ! 0D_NOT_type
  type(coord_struct), pointer :: f_end_orb
  type(array_descriptor_t), intent(in) :: spline_x
  real(rp) :: f_spline_x(0:3)
  real(c_double), pointer :: f_spline_x_ptr(:)
  type(array_descriptor_t), intent(in) :: spline_y
  real(rp) :: f_spline_y(0:3)
  real(c_double), pointer :: f_spline_y_ptr(:)
  call c_f_pointer(start_orb, f_start_orb)
  call c_f_pointer(end_orb, f_end_orb)
  !! general array (1D_NOT_real) in
  if (c_associated(spline_x%data_ptr)) then
    call c_f_pointer(spline_x%data_ptr, f_spline_x_ptr, [spline_x%dims(1)])
    f_spline_x = f_spline_x_ptr(:)
  else
    f_spline_x_ptr => null()
  endif
  !! general array (1D_NOT_real) in
  if (c_associated(spline_y%data_ptr)) then
    call c_f_pointer(spline_y%data_ptr, f_spline_y_ptr, [spline_y%dims(1)])
    f_spline_y = f_spline_y_ptr(:)
  else
    f_spline_y_ptr => null()
  endif
  call spline_fit_orbit(f_start_orb, f_end_orb, f_spline_x, f_spline_y)

end subroutine
subroutine fortran_split_expression_string (expr, width, indent, lines, break_str) bind(c)

  character(kind=c_char) :: expr(*)
  character(len=4096), target :: f_expr
  integer(c_int) :: width  ! 0D_NOT_integer
  integer(c_int) :: indent  ! 0D_NOT_integer
  type(c_ptr), intent(in), value :: lines
  type(character_container_alloc), pointer :: f_lines
  character(200), allocatable :: f_lines_local(:)
  character(kind=c_char), optional :: break_str(*)
  character(len=4096), target :: f_break_str
  character(len=4096), pointer :: f_break_str_call_ptr
  call to_f_str(expr, f_expr)
  nullify(f_lines)
  if (c_associated(lines))   call c_f_pointer(lines, f_lines)
  call opt_str_in(break_str, f_break_str, f_break_str_call_ptr, .true.)
  call split_expression_string(f_expr, width, indent, f_lines_local, f_break_str_call_ptr)

  !! copy allocatable character result into container
  if (associated(f_lines)) then
    if (allocated(f_lines_local)) then
      if (allocated(f_lines%data)) deallocate(f_lines%data)
      allocate(f_lines%data, source=f_lines_local)
    endif
  endif
end subroutine
subroutine fortran_split_lat (lat, s_split, ix_branch, ix_split, split_done, add_suffix, &
    check_sanity, save_null_drift, err_flag, choose_max, ix_insert) bind(c)

  use bmad_struct, only: lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  real(c_double) :: s_split  ! 0D_NOT_real
  integer(c_int) :: ix_branch  ! 0D_NOT_integer
  integer(c_int) :: ix_split  ! 0D_NOT_integer
  logical(c_bool) :: split_done  ! 0D_NOT_logical
  logical :: f_split_done
  logical(c_bool), optional :: add_suffix  ! 0D_NOT_logical
  logical, target :: f_add_suffix
  logical, pointer :: f_add_suffix_ptr
  logical(c_bool), optional :: check_sanity  ! 0D_NOT_logical
  logical, target :: f_check_sanity
  logical, pointer :: f_check_sanity_ptr
  logical(c_bool), optional :: save_null_drift  ! 0D_NOT_logical
  logical, target :: f_save_null_drift
  logical, pointer :: f_save_null_drift_ptr
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  logical(c_bool), optional :: choose_max  ! 0D_NOT_logical
  logical, target :: f_choose_max
  logical, pointer :: f_choose_max_ptr
  integer(c_int), optional :: ix_insert  ! 0D_NOT_integer
  call c_f_pointer(lat, f_lat)
  call opt_logical_in(add_suffix, f_add_suffix, f_add_suffix_ptr)
  call opt_logical_in(check_sanity, f_check_sanity, f_check_sanity_ptr)
  call opt_logical_in(save_null_drift, f_save_null_drift, f_save_null_drift_ptr)
  call opt_logical_in(choose_max, f_choose_max, f_choose_max_ptr)
  call split_lat(f_lat, s_split, ix_branch, ix_split, f_split_done, f_add_suffix_ptr, &
      f_check_sanity_ptr, f_save_null_drift_ptr, f_err_flag, f_choose_max_ptr, ix_insert)

  split_done = f_split_done
  err_flag = f_err_flag
end subroutine
subroutine fortran_sprint_spin_taylor_map (ele, start_orbit) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(array_descriptor_t), intent(in) :: start_orbit
  real(rp) :: f_start_orbit(6)
  real(c_double), pointer :: f_start_orbit_ptr(:)
  call c_f_pointer(ele, f_ele)
  !! general array (1D_NOT_real) in
  if (c_associated(start_orbit%data_ptr)) then
    call c_f_pointer(start_orbit%data_ptr, f_start_orbit_ptr, [start_orbit%dims(1)])
    f_start_orbit = f_start_orbit_ptr(:)
  else
    f_start_orbit_ptr => null()
  endif
  call sprint_spin_taylor_map(f_ele, f_start_orbit)

end subroutine
subroutine fortran_sr_longitudinal_wake_particle (ele, orbit) bind(c)

  use bmad_struct, only: coord_struct, ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(orbit, f_orbit)
  call sr_longitudinal_wake_particle(f_ele, f_orbit)

end subroutine
subroutine fortran_sr_transverse_wake_particle (ele, orbit) bind(c)

  use bmad_struct, only: coord_struct, ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(orbit, f_orbit)
  call sr_transverse_wake_particle(f_ele, f_orbit)

end subroutine
subroutine fortran_sr_z_long_wake (ele, bunch, z_ave) bind(c)

  use bmad_struct, only: bunch_struct, ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: bunch  ! 0D_NOT_type
  type(bunch_struct), pointer :: f_bunch
  real(c_double) :: z_ave  ! 0D_NOT_real
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(bunch, f_bunch)
  call sr_z_long_wake(f_ele, f_bunch, z_ave)

end subroutine
subroutine fortran_srdt_calc (lat, srdt_sums, order, n_slices_gen_opt, n_slices_sxt_opt, &
    per_ele_out) bind(c)

  use bmad_struct, only: lat_struct
  use srdt_mod, only: summation_rdt_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  type(c_ptr), value :: srdt_sums  ! 0D_NOT_type
  type(summation_rdt_struct), pointer :: f_srdt_sums
  integer(c_int) :: order  ! 0D_NOT_integer
  integer(c_int), optional :: n_slices_gen_opt  ! 0D_NOT_integer
  integer(c_int), optional :: n_slices_sxt_opt  ! 0D_NOT_integer
  type(c_ptr), intent(in), value :: per_ele_out
  type(summation_rdt_struct_container_alloc), pointer :: f_per_ele_out
  call c_f_pointer(lat, f_lat)
  call c_f_pointer(srdt_sums, f_srdt_sums)
  nullify(f_per_ele_out)
  if (c_associated(per_ele_out))   call c_f_pointer(per_ele_out, f_per_ele_out)
  call srdt_calc(f_lat, f_srdt_sums, order, n_slices_gen_opt, n_slices_sxt_opt, &
      f_per_ele_out%data)

end subroutine
subroutine fortran_srdt_lsq_solution (lat, var_indexes, ls_soln, n_slices_gen_opt, &
    n_slices_sxt_opt, chrom_set_x_opt, chrom_set_y_opt, weight_in) bind(c)

  use bmad_struct, only: lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  type(array_descriptor_t), intent(in) :: var_indexes
  integer, pointer :: f_var_indexes(:)
  integer(c_int), pointer :: f_var_indexes_ptr(:)
  type(c_ptr), intent(in), value :: ls_soln
  type(real_container_alloc), pointer :: f_ls_soln
  integer(c_int), optional :: n_slices_gen_opt  ! 0D_NOT_integer
  integer(c_int), optional :: n_slices_sxt_opt  ! 0D_NOT_integer
  real(c_double), optional :: chrom_set_x_opt  ! 0D_NOT_real
  real(c_double), optional :: chrom_set_y_opt  ! 0D_NOT_real
  type(array_descriptor_t), intent(in) :: weight_in
  real(rp) :: f_weight_in(10)
  real(c_double), pointer :: f_weight_in_ptr(:)
  call c_f_pointer(lat, f_lat)
  !! general array (1D_NOT_integer) in
  if (c_associated(var_indexes%data_ptr)) then
    call c_f_pointer(var_indexes%data_ptr, f_var_indexes_ptr, [var_indexes%dims(1)])
    f_var_indexes => f_var_indexes_ptr
  else
    f_var_indexes => null()
  endif
  nullify(f_ls_soln)
  if (c_associated(ls_soln))   call c_f_pointer(ls_soln, f_ls_soln)
  !! general array (1D_NOT_real) in
  if (c_associated(weight_in%data_ptr)) then
    call c_f_pointer(weight_in%data_ptr, f_weight_in_ptr, [weight_in%dims(1)])
    f_weight_in = f_weight_in_ptr(:)
  else
    f_weight_in_ptr => null()
  endif
  call srdt_lsq_solution(f_lat, f_var_indexes, f_ls_soln%data, n_slices_gen_opt, &
      n_slices_sxt_opt, chrom_set_x_opt, chrom_set_y_opt, f_weight_in)

end subroutine
subroutine fortran_start_branch_at (lat, ele_start, move_end_marker, error) bind(c)

  use bmad_struct, only: lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  character(kind=c_char) :: ele_start(*)
  character(len=4096), target :: f_ele_start
  logical(c_bool) :: move_end_marker  ! 0D_NOT_logical
  logical :: f_move_end_marker
  logical(c_bool) :: error  ! 0D_NOT_logical
  logical :: f_error
  call c_f_pointer(lat, f_lat)
  call to_f_str(ele_start, f_ele_start)
  f_move_end_marker = move_end_marker
  call start_branch_at(f_lat, f_ele_start, f_move_end_marker, f_error)

  error = f_error
end subroutine
subroutine fortran_stream_ele_end (physical_end, ele_orientation, stream_end) bind(c)

  integer(c_int) :: physical_end  ! 0D_NOT_integer
  integer(c_int) :: ele_orientation  ! 0D_NOT_integer
  integer(c_int) :: stream_end  ! 0D_NOT_integer
  stream_end = stream_ele_end(physical_end, ele_orientation)

end subroutine
subroutine fortran_string_attrib (attrib_name, ele, attrib_value) bind(c)

  use bmad_struct, only: ele_struct
  character(kind=c_char) :: attrib_name(*)
  character(len=4096), target :: f_attrib_name
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  character(kind=c_char) :: attrib_value(*)
  character(len=4096), target :: f_attrib_value
  call to_f_str(attrib_name, f_attrib_name)
  call c_f_pointer(ele, f_ele)
  call string_attrib(f_attrib_name, f_ele, f_attrib_value)

  call to_c_str(f_attrib_value, attrib_value)
end subroutine
subroutine fortran_strong_beam_sigma_calc (ele, s_pos, sigma, bbi_const, dsigma_ds) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  real(c_double) :: s_pos  ! 0D_NOT_real
  type(array_descriptor_t), intent(in) :: sigma
  real(rp) :: f_sigma(2)
  real(c_double), pointer :: f_sigma_ptr(:)
  real(c_double) :: bbi_const  ! 0D_NOT_real
  type(array_descriptor_t), intent(in) :: dsigma_ds
  real(rp) :: f_dsigma_ds(2)
  real(c_double), pointer :: f_dsigma_ds_ptr(:)
  call c_f_pointer(ele, f_ele)
  !! general array (1D_NOT_real) out
  if (c_associated(sigma%data_ptr)) then
    call c_f_pointer(sigma%data_ptr, f_sigma_ptr, [sigma%dims(1)])
    ! output-only
  else
    f_sigma_ptr => null()
  endif
  !! general array (1D_NOT_real) out
  if (c_associated(dsigma_ds%data_ptr)) then
    call c_f_pointer(dsigma_ds%data_ptr, f_dsigma_ds_ptr, [dsigma_ds%dims(1)])
    ! output-only
  else
    f_dsigma_ds_ptr => null()
  endif
  call strong_beam_sigma_calc(f_ele, s_pos, f_sigma, bbi_const, f_dsigma_ds)

  ! out: f_sigma 1D_NOT_real
  if (c_associated(sigma%data_ptr)) then
    call c_f_pointer(sigma%data_ptr, f_sigma_ptr, [sigma%dims(1)])
    f_sigma_ptr = f_sigma(:)
  endif
  ! out: f_dsigma_ds 1D_NOT_real
  if (c_associated(dsigma_ds%data_ptr)) then
    call c_f_pointer(dsigma_ds%data_ptr, f_dsigma_ds_ptr, [dsigma_ds%dims(1)])
    f_dsigma_ds_ptr = f_dsigma_ds(:)
  endif
end subroutine
subroutine fortran_strong_beam_strength (ele, strength) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  real(c_double) :: strength  ! 0D_NOT_real
  call c_f_pointer(ele, f_ele)
  strength = strong_beam_strength(f_ele)

end subroutine
subroutine fortran_surface_grid_displacement (ele, x, y, err_flag, z, dz_dxy, extend_grid) &
    bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  real(c_double) :: x  ! 0D_NOT_real
  real(c_double) :: y  ! 0D_NOT_real
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  real(c_double) :: z  ! 0D_NOT_real
  type(array_descriptor_t), intent(in) :: dz_dxy
  real(rp) :: f_dz_dxy(2)
  real(c_double), pointer :: f_dz_dxy_ptr(:)
  logical(c_bool), optional :: extend_grid  ! 0D_NOT_logical
  logical, target :: f_extend_grid
  logical, pointer :: f_extend_grid_ptr
  call c_f_pointer(ele, f_ele)
  !! general array (1D_NOT_real) out
  if (c_associated(dz_dxy%data_ptr)) then
    call c_f_pointer(dz_dxy%data_ptr, f_dz_dxy_ptr, [dz_dxy%dims(1)])
    ! output-only
  else
    f_dz_dxy_ptr => null()
  endif
  call opt_logical_in(extend_grid, f_extend_grid, f_extend_grid_ptr)
  call surface_grid_displacement(f_ele, x, y, f_err_flag, z, f_dz_dxy, f_extend_grid_ptr)

  err_flag = f_err_flag
  ! out: f_dz_dxy 1D_NOT_real
  if (c_associated(dz_dxy%data_ptr)) then
    call c_f_pointer(dz_dxy%data_ptr, f_dz_dxy_ptr, [dz_dxy%dims(1)])
    f_dz_dxy_ptr = f_dz_dxy(:)
  endif
end subroutine
subroutine fortran_switch_attrib_value_name (attrib_name, attrib_value, ele, is_default, &
    name_list, attrib_val_name) bind(c)

  use bmad_struct, only: ele_struct
  character(kind=c_char) :: attrib_name(*)
  character(len=4096), target :: f_attrib_name
  real(c_double) :: attrib_value  ! 0D_NOT_real
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  logical(c_bool) :: is_default  ! 0D_NOT_logical
  logical :: f_is_default
  type(c_ptr), intent(in), value :: name_list
  type(character_container_alloc), pointer :: f_name_list
  character(200), allocatable :: f_name_list_local(:)
  character(kind=c_char) :: attrib_val_name(*)
  character(len=4096), target :: f_attrib_val_name
  call to_f_str(attrib_name, f_attrib_name)
  call c_f_pointer(ele, f_ele)
  nullify(f_name_list)
  if (c_associated(name_list))   call c_f_pointer(name_list, f_name_list)
  f_attrib_val_name = switch_attrib_value_name(f_attrib_name, attrib_value, f_ele, &
      f_is_default, f_name_list_local)

  is_default = f_is_default
  !! copy allocatable character result into container
  if (associated(f_name_list)) then
    if (allocated(f_name_list_local)) then
      if (allocated(f_name_list%data)) deallocate(f_name_list%data)
      allocate(f_name_list%data, source=f_name_list_local)
    endif
  endif
  call to_c_str(f_attrib_val_name, attrib_val_name)
end subroutine
subroutine fortran_symp_lie_bmad (ele, param, orbit, track, mat6, make_matrix, offset_ele) &
    bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct, track_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  type(c_ptr), value :: track  ! 0D_NOT_type
  type(track_struct), pointer :: f_track
  type(array_descriptor_t), intent(in) :: mat6
  real(rp) :: f_mat6(6,6)
  real(c_double), pointer :: f_mat6_ptr(:)
  logical(c_bool), optional :: make_matrix  ! 0D_NOT_logical
  logical, target :: f_make_matrix
  logical, pointer :: f_make_matrix_ptr
  logical(c_bool), optional :: offset_ele  ! 0D_NOT_logical
  logical, target :: f_offset_ele
  logical, pointer :: f_offset_ele_ptr
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  call c_f_pointer(orbit, f_orbit)
  nullify(f_track)
  if (c_associated(track))   call c_f_pointer(track, f_track)
  !! general array (2D_NOT_real) inout
  if (c_associated(mat6%data_ptr)) then
    call c_f_pointer(mat6%data_ptr, f_mat6_ptr, [product(mat6%dims(1:mat6%rank))])
    call vec2mat(f_mat6_ptr, f_mat6)
  else
    f_mat6_ptr => null()
  endif
  call opt_logical_in(make_matrix, f_make_matrix, f_make_matrix_ptr)
  call opt_logical_in(offset_ele, f_offset_ele, f_offset_ele_ptr)
  call symp_lie_bmad(f_ele, f_param, f_orbit, f_track, f_mat6, f_make_matrix_ptr, &
      f_offset_ele_ptr)

end subroutine
subroutine fortran_t6_to_b123 (t6, abz_tunes, B1, B2, B3, err_flag) bind(c)

  type(array_descriptor_t), intent(in) :: t6
  real(rp) :: f_t6(6,6)
  real(c_double), pointer :: f_t6_ptr(:)
  type(array_descriptor_t), intent(in) :: abz_tunes
  real(rp) :: f_abz_tunes(3)
  real(c_double), pointer :: f_abz_tunes_ptr(:)
  type(array_descriptor_t), intent(in) :: B1
  real(rp) :: f_B1(6,6)
  real(c_double), pointer :: f_B1_ptr(:)
  type(array_descriptor_t), intent(in) :: B2
  real(rp) :: f_B2(6,6)
  real(c_double), pointer :: f_B2_ptr(:)
  type(array_descriptor_t), intent(in) :: B3
  real(rp) :: f_B3(6,6)
  real(c_double), pointer :: f_B3_ptr(:)
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  !! general array (2D_NOT_real) in
  if (c_associated(t6%data_ptr)) then
    call c_f_pointer(t6%data_ptr, f_t6_ptr, [product(t6%dims(1:t6%rank))])
    call vec2mat(f_t6_ptr, f_t6)
  else
    f_t6_ptr => null()
  endif
  !! general array (1D_NOT_real) in
  if (c_associated(abz_tunes%data_ptr)) then
    call c_f_pointer(abz_tunes%data_ptr, f_abz_tunes_ptr, [abz_tunes%dims(1)])
    f_abz_tunes = f_abz_tunes_ptr(:)
  else
    f_abz_tunes_ptr => null()
  endif
  !! general array (2D_NOT_real) out
  if (c_associated(B1%data_ptr)) then
    call c_f_pointer(B1%data_ptr, f_B1_ptr, [product(B1%dims(1:B1%rank))])
    ! output-only
  else
    f_B1_ptr => null()
  endif
  !! general array (2D_NOT_real) out
  if (c_associated(B2%data_ptr)) then
    call c_f_pointer(B2%data_ptr, f_B2_ptr, [product(B2%dims(1:B2%rank))])
    ! output-only
  else
    f_B2_ptr => null()
  endif
  !! general array (2D_NOT_real) out
  if (c_associated(B3%data_ptr)) then
    call c_f_pointer(B3%data_ptr, f_B3_ptr, [product(B3%dims(1:B3%rank))])
    ! output-only
  else
    f_B3_ptr => null()
  endif
  call t6_to_b123(f_t6, f_abz_tunes, f_B1, f_B2, f_B3, f_err_flag)

  ! out: f_B1 2D_NOT_real
  if (c_associated(B1%data_ptr)) f_B1_ptr = mat2vec(f_B1, product(B1%dims(1:B1%rank)))
  ! out: f_B2 2D_NOT_real
  if (c_associated(B2%data_ptr)) f_B2_ptr = mat2vec(f_B2, product(B2%dims(1:B2%rank)))
  ! out: f_B3 2D_NOT_real
  if (c_associated(B3%data_ptr)) f_B3_ptr = mat2vec(f_B3, product(B3%dims(1:B3%rank)))
  err_flag = f_err_flag
end subroutine
subroutine fortran_taper_mag_strengths (lat, ref_lat, except, err_flag) bind(c)

  use bmad_struct, only: lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  type(c_ptr), value :: ref_lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_ref_lat
  character(kind=c_char), optional :: except(*)
  character(len=4096), target :: f_except
  character(len=4096), pointer :: f_except_call_ptr
  logical(c_bool), optional :: err_flag  ! 0D_NOT_logical
  logical, target :: f_err_flag
  logical, pointer :: f_err_flag_ptr
  call c_f_pointer(lat, f_lat)
  nullify(f_ref_lat)
  if (c_associated(ref_lat))   call c_f_pointer(ref_lat, f_ref_lat)
  call opt_str_in(except, f_except, f_except_call_ptr, .true.)
  call opt_logical_in(err_flag, f_err_flag, f_err_flag_ptr)
  call taper_mag_strengths(f_lat, f_ref_lat, f_except_call_ptr, f_err_flag_ptr)

end subroutine
subroutine fortran_target_min_max_calc (r_corner1, r_corner2, y_min, y_max, phi_min, phi_max, &
    initial) bind(c)

  type(array_descriptor_t), intent(in) :: r_corner1
  real(rp) :: f_r_corner1(3)
  real(c_double), pointer :: f_r_corner1_ptr(:)
  type(array_descriptor_t), intent(in) :: r_corner2
  real(rp) :: f_r_corner2(3)
  real(c_double), pointer :: f_r_corner2_ptr(:)
  real(c_double) :: y_min  ! 0D_NOT_real
  real(c_double) :: y_max  ! 0D_NOT_real
  real(c_double) :: phi_min  ! 0D_NOT_real
  real(c_double) :: phi_max  ! 0D_NOT_real
  logical(c_bool), optional :: initial  ! 0D_NOT_logical
  logical, target :: f_initial
  logical, pointer :: f_initial_ptr
  !! general array (1D_NOT_real) in
  if (c_associated(r_corner1%data_ptr)) then
    call c_f_pointer(r_corner1%data_ptr, f_r_corner1_ptr, [r_corner1%dims(1)])
    f_r_corner1 = f_r_corner1_ptr(:)
  else
    f_r_corner1_ptr => null()
  endif
  !! general array (1D_NOT_real) in
  if (c_associated(r_corner2%data_ptr)) then
    call c_f_pointer(r_corner2%data_ptr, f_r_corner2_ptr, [r_corner2%dims(1)])
    f_r_corner2 = f_r_corner2_ptr(:)
  else
    f_r_corner2_ptr => null()
  endif
  call opt_logical_in(initial, f_initial, f_initial_ptr)
  call target_min_max_calc(f_r_corner1, f_r_corner2, y_min, y_max, phi_min, phi_max, &
      f_initial_ptr)

end subroutine
subroutine fortran_target_rot_mats (r_center, w_to_target, w_to_ele) bind(c)

  type(array_descriptor_t), intent(in) :: r_center
  real(rp) :: f_r_center(3)
  real(c_double), pointer :: f_r_center_ptr(:)
  type(array_descriptor_t), intent(in) :: w_to_target
  real(rp) :: f_w_to_target(3,3)
  real(c_double), pointer :: f_w_to_target_ptr(:)
  type(array_descriptor_t), intent(in) :: w_to_ele
  real(rp) :: f_w_to_ele(3,3)
  real(c_double), pointer :: f_w_to_ele_ptr(:)
  !! general array (1D_NOT_real) in
  if (c_associated(r_center%data_ptr)) then
    call c_f_pointer(r_center%data_ptr, f_r_center_ptr, [r_center%dims(1)])
    f_r_center = f_r_center_ptr(:)
  else
    f_r_center_ptr => null()
  endif
  !! general array (2D_NOT_real) out
  if (c_associated(w_to_target%data_ptr)) then
    call c_f_pointer(w_to_target%data_ptr, f_w_to_target_ptr, [product(w_to_target%dims(1:w_to_target%rank))])
    ! output-only
  else
    f_w_to_target_ptr => null()
  endif
  !! general array (2D_NOT_real) out
  if (c_associated(w_to_ele%data_ptr)) then
    call c_f_pointer(w_to_ele%data_ptr, f_w_to_ele_ptr, [product(w_to_ele%dims(1:w_to_ele%rank))])
    ! output-only
  else
    f_w_to_ele_ptr => null()
  endif
  call target_rot_mats(f_r_center, f_w_to_target, f_w_to_ele)

  ! out: f_w_to_target 2D_NOT_real
  if (c_associated(w_to_target%data_ptr)) f_w_to_target_ptr = mat2vec(f_w_to_target, product(w_to_target%dims(1:w_to_target%rank)))
  ! out: f_w_to_ele 2D_NOT_real
  if (c_associated(w_to_ele%data_ptr)) f_w_to_ele_ptr = mat2vec(f_w_to_ele, product(w_to_ele%dims(1:w_to_ele%rank)))
end subroutine
subroutine fortran_taylor_equal_taylor (taylor1, taylor2) bind(c)

  use bmad_struct, only: taylor_struct
  type(c_ptr), value :: taylor1  ! 0D_NOT_type
  type(taylor_struct), pointer :: f_taylor1
  type(c_ptr), value :: taylor2  ! 0D_NOT_type
  type(taylor_struct), pointer :: f_taylor2
  call c_f_pointer(taylor1, f_taylor1)
  call c_f_pointer(taylor2, f_taylor2)
  call taylor_equal_taylor(f_taylor1, f_taylor2)

end subroutine
subroutine fortran_taylor_inverse (taylor_in, taylor_inv, err) bind(c)

  use bmad_struct, only: taylor_struct
  type(array_descriptor_t), intent(in) :: taylor_in
  type(taylor_struct), pointer :: f_taylor_in(:)
  type(taylor_struct), pointer :: f_taylor_in_ptr(:)
  type(array_descriptor_t), intent(in) :: taylor_inv
  type(taylor_struct), pointer :: f_taylor_inv(:)
  type(taylor_struct), pointer :: f_taylor_inv_ptr(:)
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  !! type array (1D_NOT_type)
  if (c_associated(taylor_in%data_ptr)) then
    call c_f_pointer(taylor_in%data_ptr, f_taylor_in_ptr, [taylor_in%dims(1)])
    f_taylor_in => f_taylor_in_ptr
  else
    f_taylor_in => null()
  endif
  !! type array (1D_NOT_type)
  if (c_associated(taylor_inv%data_ptr)) then
    call c_f_pointer(taylor_inv%data_ptr, f_taylor_inv_ptr, [taylor_inv%dims(1)])
    f_taylor_inv => f_taylor_inv_ptr
  else
    f_taylor_inv => null()
  endif
  call taylor_inverse(f_taylor_in, f_taylor_inv, f_err)

  err = f_err
end subroutine
subroutine fortran_taylor_propagate1 (orb_taylor, ele, param, err_flag, ref_in, spin_taylor) &
    bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct, taylor_struct
  type(array_descriptor_t), intent(in) :: orb_taylor
  type(taylor_struct), pointer :: f_orb_taylor(:)
  type(taylor_struct), pointer :: f_orb_taylor_ptr(:)
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  type(c_ptr), value :: ref_in  ! 0D_NOT_type
  type(coord_struct), pointer :: f_ref_in
  type(array_descriptor_t), intent(in) :: spin_taylor
  type(taylor_struct), pointer :: f_spin_taylor(:)
  type(taylor_struct), pointer :: f_spin_taylor_ptr(:)
  !! type array (1D_NOT_type)
  if (c_associated(orb_taylor%data_ptr)) then
    call c_f_pointer(orb_taylor%data_ptr, f_orb_taylor_ptr, [orb_taylor%dims(1)])
    f_orb_taylor => f_orb_taylor_ptr
  else
    f_orb_taylor => null()
  endif
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  nullify(f_ref_in)
  if (c_associated(ref_in))   call c_f_pointer(ref_in, f_ref_in)
  !! type array (1D_NOT_type)
  if (c_associated(spin_taylor%data_ptr)) then
    call c_f_pointer(spin_taylor%data_ptr, f_spin_taylor_ptr, [spin_taylor%dims(1)])
    f_spin_taylor(0:) => f_spin_taylor_ptr
  else
    f_spin_taylor => null()
  endif
  call taylor_propagate1(f_orb_taylor, f_ele, f_param, f_err_flag, f_ref_in, f_spin_taylor)

  err_flag = f_err_flag
end subroutine
subroutine fortran_taylor_to_mad_map (taylor, energy, map) bind(c)

  use bmad_struct, only: taylor_struct
  use mad_mod, only: mad_energy_struct, mad_map_struct
  type(array_descriptor_t), intent(in) :: taylor
  type(taylor_struct), pointer :: f_taylor(:)
  type(taylor_struct), pointer :: f_taylor_ptr(:)
  type(c_ptr), value :: energy  ! 0D_NOT_type
  type(mad_energy_struct), pointer :: f_energy
  type(c_ptr), value :: map  ! 0D_NOT_type
  type(mad_map_struct), pointer :: f_map
  !! type array (1D_NOT_type)
  if (c_associated(taylor%data_ptr)) then
    call c_f_pointer(taylor%data_ptr, f_taylor_ptr, [taylor%dims(1)])
    f_taylor => f_taylor_ptr
  else
    f_taylor => null()
  endif
  call c_f_pointer(energy, f_energy)
  call c_f_pointer(map, f_map)
  call taylor_to_mad_map(f_taylor, f_energy, f_map)

end subroutine
subroutine fortran_taylors_equal_taylors (taylor1, taylor2) bind(c)

  use bmad_struct, only: taylor_struct
  type(array_descriptor_t), intent(in) :: taylor1
  type(taylor_struct), pointer :: f_taylor1(:)
  type(taylor_struct), pointer :: f_taylor1_ptr(:)
  type(array_descriptor_t), intent(in) :: taylor2
  type(taylor_struct), pointer :: f_taylor2(:)
  type(taylor_struct), pointer :: f_taylor2_ptr(:)
  !! type array (1D_NOT_type)
  if (c_associated(taylor1%data_ptr)) then
    call c_f_pointer(taylor1%data_ptr, f_taylor1_ptr, [taylor1%dims(1)])
    f_taylor1 => f_taylor1_ptr
  else
    f_taylor1 => null()
  endif
  !! type array (1D_NOT_type)
  if (c_associated(taylor2%data_ptr)) then
    call c_f_pointer(taylor2%data_ptr, f_taylor2_ptr, [taylor2%dims(1)])
    f_taylor2 => f_taylor2_ptr
  else
    f_taylor2 => null()
  endif
  call taylors_equal_taylors(f_taylor1, f_taylor2)

end subroutine
subroutine fortran_tilt_coords (tilt_val, coord, mat6, make_matrix) bind(c)

  real(c_double) :: tilt_val  ! 0D_NOT_real
  type(array_descriptor_t), intent(in) :: coord
  real(rp), pointer :: f_coord(:)
  real(c_double), pointer :: f_coord_ptr(:)
  type(array_descriptor_t), intent(in) :: mat6
  real(rp) :: f_mat6(6,6)
  real(c_double), pointer :: f_mat6_ptr(:)
  logical(c_bool), optional :: make_matrix  ! 0D_NOT_logical
  logical, target :: f_make_matrix
  logical, pointer :: f_make_matrix_ptr
  !! general array (1D_NOT_real) inout
  if (c_associated(coord%data_ptr)) then
    call c_f_pointer(coord%data_ptr, f_coord_ptr, [coord%dims(1)])
    f_coord => f_coord_ptr
  else
    f_coord => null()
  endif
  !! general array (2D_NOT_real) inout
  if (c_associated(mat6%data_ptr)) then
    call c_f_pointer(mat6%data_ptr, f_mat6_ptr, [product(mat6%dims(1:mat6%rank))])
    call vec2mat(f_mat6_ptr, f_mat6)
  else
    f_mat6_ptr => null()
  endif
  call opt_logical_in(make_matrix, f_make_matrix, f_make_matrix_ptr)
  call tilt_coords(tilt_val, f_coord, f_mat6, f_make_matrix_ptr)

end subroutine
subroutine fortran_tilt_coords_photon (tilt_val, coord, w_mat) bind(c)

  real(c_double) :: tilt_val  ! 0D_NOT_real
  type(array_descriptor_t), intent(in) :: coord
  real(rp), pointer :: f_coord(:)
  real(c_double), pointer :: f_coord_ptr(:)
  type(array_descriptor_t), intent(in) :: w_mat
  real(rp) :: f_w_mat(3,3)
  real(c_double), pointer :: f_w_mat_ptr(:)
  !! general array (1D_NOT_real) inout
  if (c_associated(coord%data_ptr)) then
    call c_f_pointer(coord%data_ptr, f_coord_ptr, [coord%dims(1)])
    f_coord => f_coord_ptr
  else
    f_coord => null()
  endif
  !! general array (2D_NOT_real) inout
  if (c_associated(w_mat%data_ptr)) then
    call c_f_pointer(w_mat%data_ptr, f_w_mat_ptr, [product(w_mat%dims(1:w_mat%rank))])
    call vec2mat(f_w_mat_ptr, f_w_mat)
  else
    f_w_mat_ptr => null()
  endif
  call tilt_coords_photon(tilt_val, f_coord, f_w_mat)

end subroutine
subroutine fortran_tilt_mat6 (mat6, tilt) bind(c)

  type(array_descriptor_t), intent(in) :: mat6
  real(rp) :: f_mat6(6,6)
  real(c_double), pointer :: f_mat6_ptr(:)
  real(c_double) :: tilt  ! 0D_NOT_real
  !! general array (2D_NOT_real) inout
  if (c_associated(mat6%data_ptr)) then
    call c_f_pointer(mat6%data_ptr, f_mat6_ptr, [product(mat6%dims(1:mat6%rank))])
    call vec2mat(f_mat6_ptr, f_mat6)
  else
    f_mat6_ptr => null()
  endif
  call tilt_mat6(f_mat6, tilt)

end subroutine
subroutine fortran_to_eta_reading (eta_actual, ele, axis, add_noise, reading, err) bind(c)

  use bmad_struct, only: ele_struct
  type(array_descriptor_t), intent(in) :: eta_actual
  real(rp), pointer :: f_eta_actual(:)
  real(c_double), pointer :: f_eta_actual_ptr(:)
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  integer(c_int) :: axis  ! 0D_NOT_integer
  logical(c_bool) :: add_noise  ! 0D_NOT_logical
  logical :: f_add_noise
  real(c_double) :: reading  ! 0D_NOT_real
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  !! general array (1D_NOT_real) in
  if (c_associated(eta_actual%data_ptr)) then
    call c_f_pointer(eta_actual%data_ptr, f_eta_actual_ptr, [eta_actual%dims(1)])
    f_eta_actual => f_eta_actual_ptr
  else
    f_eta_actual => null()
  endif
  call c_f_pointer(ele, f_ele)
  f_add_noise = add_noise
  call to_eta_reading(f_eta_actual, f_ele, axis, f_add_noise, reading, f_err)

  err = f_err
end subroutine
subroutine fortran_to_fieldmap_coords (ele, local_orb, s_body, ele_anchor_pt, r0, &
    curved_ref_frame, x, y, z, cos_ang, sin_ang, err_flag) bind(c)

  use bmad_struct, only: coord_struct, ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: local_orb  ! 0D_NOT_type
  type(coord_struct), pointer :: f_local_orb
  real(c_double) :: s_body  ! 0D_NOT_real
  integer(c_int) :: ele_anchor_pt  ! 0D_NOT_integer
  type(array_descriptor_t), intent(in) :: r0
  real(rp) :: f_r0(3)
  real(c_double), pointer :: f_r0_ptr(:)
  logical(c_bool) :: curved_ref_frame  ! 0D_NOT_logical
  logical :: f_curved_ref_frame
  real(c_double) :: x  ! 0D_NOT_real
  real(c_double) :: y  ! 0D_NOT_real
  real(c_double) :: z  ! 0D_NOT_real
  real(c_double) :: cos_ang  ! 0D_NOT_real
  real(c_double) :: sin_ang  ! 0D_NOT_real
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(local_orb, f_local_orb)
  !! general array (1D_NOT_real) in
  if (c_associated(r0%data_ptr)) then
    call c_f_pointer(r0%data_ptr, f_r0_ptr, [r0%dims(1)])
    f_r0 = f_r0_ptr(:)
  else
    f_r0_ptr => null()
  endif
  f_curved_ref_frame = curved_ref_frame
  call to_fieldmap_coords(f_ele, f_local_orb, s_body, ele_anchor_pt, f_r0, f_curved_ref_frame, &
      x, y, z, cos_ang, sin_ang, f_err_flag)

  err_flag = f_err_flag
end subroutine
subroutine fortran_to_orbit_reading (orb, ele, axis, add_noise, reading, err) bind(c)

  use bmad_struct, only: coord_struct, ele_struct
  type(c_ptr), value :: orb  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orb
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  integer(c_int) :: axis  ! 0D_NOT_integer
  logical(c_bool) :: add_noise  ! 0D_NOT_logical
  logical :: f_add_noise
  real(c_double) :: reading  ! 0D_NOT_real
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  call c_f_pointer(orb, f_orb)
  call c_f_pointer(ele, f_ele)
  f_add_noise = add_noise
  call to_orbit_reading(f_orb, f_ele, axis, f_add_noise, reading, f_err)

  err = f_err
end subroutine
subroutine fortran_to_phase_and_coupling_reading (ele, add_noise, reading, err) bind(c)

  use bmad_struct, only: bpm_phase_coupling_struct, ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  logical(c_bool) :: add_noise  ! 0D_NOT_logical
  logical :: f_add_noise
  type(c_ptr), value :: reading  ! 0D_NOT_type
  type(bpm_phase_coupling_struct), pointer :: f_reading
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  call c_f_pointer(ele, f_ele)
  f_add_noise = add_noise
  call c_f_pointer(reading, f_reading)
  call to_phase_and_coupling_reading(f_ele, f_add_noise, f_reading, f_err)

  err = f_err
end subroutine
subroutine fortran_to_photon_angle_coords (orb_in, ele, orb_out) bind(c)

  use bmad_struct, only: coord_struct, ele_struct
  type(c_ptr), value :: orb_in  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orb_in
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: orb_out  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orb_out
  call c_f_pointer(orb_in, f_orb_in)
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(orb_out, f_orb_out)
  f_orb_out = to_photon_angle_coords(f_orb_in, f_ele)

end subroutine
subroutine fortran_to_surface_coords (lab_orbit, ele, surface_orbit) bind(c)

  use bmad_struct, only: coord_struct, ele_struct
  type(c_ptr), value :: lab_orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_lab_orbit
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: surface_orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_surface_orbit
  call c_f_pointer(lab_orbit, f_lab_orbit)
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(surface_orbit, f_surface_orbit)
  call to_surface_coords(f_lab_orbit, f_ele, f_surface_orbit)

end subroutine
subroutine fortran_touschek_lifetime (mode, Tl, lat) bind(c)

  use bmad_struct, only: lat_struct, normal_modes_struct
  type(c_ptr), value :: mode  ! 0D_NOT_type
  TYPE(normal_modes_struct), pointer :: f_mode
  real(c_double) :: Tl  ! 0D_NOT_real
  type(c_ptr), value :: lat  ! 0D_NOT_type
  TYPE(lat_struct), pointer :: f_lat
  call c_f_pointer(mode, f_mode)
  call c_f_pointer(lat, f_lat)
  call touschek_lifetime(f_mode, Tl, f_lat)

end subroutine
subroutine fortran_touschek_lifetime_ele_by_ele (mode, Tl, lat, momentum_aperture) bind(c)

  use bmad_struct, only: lat_struct, normal_modes_struct
  use touschek_mod, only: momentum_aperture_struct
  type(c_ptr), value :: mode  ! 0D_NOT_type
  type(normal_modes_struct), pointer :: f_mode
  real(c_double) :: Tl  ! 0D_NOT_real
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  type(array_descriptor_t), intent(in) :: momentum_aperture
  type(momentum_aperture_struct), pointer :: f_momentum_aperture(:)
  type(momentum_aperture_struct), pointer :: f_momentum_aperture_ptr(:)
  call c_f_pointer(mode, f_mode)
  call c_f_pointer(lat, f_lat)
  !! type array (1D_NOT_type)
  if (c_associated(momentum_aperture%data_ptr)) then
    call c_f_pointer(momentum_aperture%data_ptr, f_momentum_aperture_ptr, [momentum_aperture%dims(1)])
    f_momentum_aperture => f_momentum_aperture_ptr
  else
    f_momentum_aperture => null()
  endif
  call touschek_lifetime_ele_by_ele(f_mode, Tl, f_lat, f_momentum_aperture)

end subroutine
subroutine fortran_touschek_lifetime_with_aperture (mode, Tl, lat, momentum_aperture) bind(c)

  use bmad_struct, only: lat_struct, normal_modes_struct
  use touschek_mod, only: momentum_aperture_struct
  type(c_ptr), value :: mode  ! 0D_NOT_type
  type(normal_modes_struct), pointer :: f_mode
  real(c_double) :: Tl  ! 0D_NOT_real
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  type(array_descriptor_t), intent(in) :: momentum_aperture
  type(momentum_aperture_struct), pointer :: f_momentum_aperture(:)
  type(momentum_aperture_struct), pointer :: f_momentum_aperture_ptr(:)
  call c_f_pointer(mode, f_mode)
  call c_f_pointer(lat, f_lat)
  !! type array (1D_NOT_type)
  if (c_associated(momentum_aperture%data_ptr)) then
    call c_f_pointer(momentum_aperture%data_ptr, f_momentum_aperture_ptr, [momentum_aperture%dims(1)])
    f_momentum_aperture => f_momentum_aperture_ptr
  else
    f_momentum_aperture => null()
  endif
  call touschek_lifetime_with_aperture(f_mode, Tl, f_lat, f_momentum_aperture)

end subroutine
subroutine fortran_touschek_rate1 (mode, rate, lat, ix, s) bind(c)

  use bmad_struct, only: lat_struct, normal_modes_struct
  type(c_ptr), value :: mode  ! 0D_NOT_type
  TYPE(normal_modes_struct), pointer :: f_mode
  real(c_double) :: rate  ! 0D_NOT_real
  type(c_ptr), value :: lat  ! 0D_NOT_type
  TYPE(lat_struct), pointer :: f_lat
  integer(c_int), optional :: ix  ! 0D_NOT_integer
  real(c_double), optional :: s  ! 0D_NOT_real
  call c_f_pointer(mode, f_mode)
  call c_f_pointer(lat, f_lat)
  call touschek_rate1(f_mode, rate, f_lat, ix, s)

end subroutine
subroutine fortran_touschek_rate1_zap (mode, rate, lat, ix, s) bind(c)

  use bmad_struct, only: lat_struct, normal_modes_struct
  type(c_ptr), value :: mode  ! 0D_NOT_type
  type(normal_modes_struct), pointer :: f_mode
  real(c_double) :: rate  ! 0D_NOT_real
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  integer(c_int), optional :: ix  ! 0D_NOT_integer
  real(c_double), optional :: s  ! 0D_NOT_real
  call c_f_pointer(mode, f_mode)
  call c_f_pointer(lat, f_lat)
  call touschek_rate1_zap(f_mode, rate, f_lat, ix, s)

end subroutine
subroutine fortran_track1 (start_orb, ele, param, end_orb, track, err_flag, ignore_radiation, &
    make_map1, init_to_edge) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct, track_struct
  type(c_ptr), value :: start_orb  ! 0D_NOT_type
  type(coord_struct), pointer :: f_start_orb
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  type(c_ptr), value :: end_orb  ! 0D_NOT_type
  type(coord_struct), pointer :: f_end_orb
  type(c_ptr), value :: track  ! 0D_NOT_type
  type(track_struct), pointer :: f_track
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  logical(c_bool), optional :: ignore_radiation  ! 0D_NOT_logical
  logical, target :: f_ignore_radiation
  logical, pointer :: f_ignore_radiation_ptr
  logical(c_bool), optional :: make_map1  ! 0D_NOT_logical
  logical, target :: f_make_map1
  logical, pointer :: f_make_map1_ptr
  logical(c_bool), optional :: init_to_edge  ! 0D_NOT_logical
  logical, target :: f_init_to_edge
  logical, pointer :: f_init_to_edge_ptr
  call c_f_pointer(start_orb, f_start_orb)
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  call c_f_pointer(end_orb, f_end_orb)
  nullify(f_track)
  if (c_associated(track))   call c_f_pointer(track, f_track)
  call opt_logical_in(ignore_radiation, f_ignore_radiation, f_ignore_radiation_ptr)
  call opt_logical_in(make_map1, f_make_map1, f_make_map1_ptr)
  call opt_logical_in(init_to_edge, f_init_to_edge, f_init_to_edge_ptr)
  call track1(f_start_orb, f_ele, f_param, f_end_orb, f_track, f_err_flag, &
      f_ignore_radiation_ptr, f_make_map1_ptr, f_init_to_edge_ptr)

  err_flag = f_err_flag
end subroutine
subroutine fortran_track1_beam (beam, ele, err, centroid, direction) bind(c)

  use bmad_struct, only: beam_struct, coord_struct, ele_struct
  type(c_ptr), value :: beam  ! 0D_NOT_type
  type(beam_struct), pointer :: f_beam
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  type(array_descriptor_t), intent(in) :: centroid
  type(coord_struct), pointer :: f_centroid(:)
  type(coord_struct), pointer :: f_centroid_ptr(:)
  integer(c_int), optional :: direction  ! 0D_NOT_integer
  call c_f_pointer(beam, f_beam)
  call c_f_pointer(ele, f_ele)
  !! type array (1D_NOT_type)
  if (c_associated(centroid%data_ptr)) then
    call c_f_pointer(centroid%data_ptr, f_centroid_ptr, [centroid%dims(1)])
    f_centroid(0:) => f_centroid_ptr
  else
    f_centroid => null()
  endif
  call track1_beam(f_beam, f_ele, f_err, f_centroid, direction)

  err = f_err
end subroutine
subroutine fortran_track1_bmad (orbit, ele, param, err_flag, track, mat6, make_matrix) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct, track_struct
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  type(c_ptr), value :: track  ! 0D_NOT_type
  type(track_struct), pointer :: f_track
  type(array_descriptor_t), intent(in) :: mat6
  real(rp) :: f_mat6(6,6)
  real(c_double), pointer :: f_mat6_ptr(:)
  logical(c_bool), optional :: make_matrix  ! 0D_NOT_logical
  logical, target :: f_make_matrix
  logical, pointer :: f_make_matrix_ptr
  call c_f_pointer(orbit, f_orbit)
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  nullify(f_track)
  if (c_associated(track))   call c_f_pointer(track, f_track)
  !! general array (2D_NOT_real) inout
  if (c_associated(mat6%data_ptr)) then
    call c_f_pointer(mat6%data_ptr, f_mat6_ptr, [product(mat6%dims(1:mat6%rank))])
    call vec2mat(f_mat6_ptr, f_mat6)
  else
    f_mat6_ptr => null()
  endif
  call opt_logical_in(make_matrix, f_make_matrix, f_make_matrix_ptr)
  call track1_bmad(f_orbit, f_ele, f_param, f_err_flag, f_track, f_mat6, f_make_matrix_ptr)

  err_flag = f_err_flag
end subroutine
subroutine fortran_track1_bmad_photon (orbit, ele, param, err_flag) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call c_f_pointer(orbit, f_orbit)
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  call track1_bmad_photon(f_orbit, f_ele, f_param, f_err_flag)

  err_flag = f_err_flag
end subroutine
subroutine fortran_track1_bunch (bunch, ele, err, centroid, direction, bunch_track) bind(c)

  use bmad_struct, only: bunch_struct, bunch_track_struct, coord_struct, ele_struct
  type(c_ptr), value :: bunch  ! 0D_NOT_type
  type(bunch_struct), pointer :: f_bunch
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  type(array_descriptor_t), intent(in) :: centroid
  type(coord_struct), pointer :: f_centroid(:)
  type(coord_struct), pointer :: f_centroid_ptr(:)
  integer(c_int), optional :: direction  ! 0D_NOT_integer
  type(c_ptr), value :: bunch_track  ! 0D_NOT_type
  type(bunch_track_struct), pointer :: f_bunch_track
  call c_f_pointer(bunch, f_bunch)
  call c_f_pointer(ele, f_ele)
  !! type array (1D_NOT_type)
  if (c_associated(centroid%data_ptr)) then
    call c_f_pointer(centroid%data_ptr, f_centroid_ptr, [centroid%dims(1)])
    f_centroid(0:) => f_centroid_ptr
  else
    f_centroid => null()
  endif
  nullify(f_bunch_track)
  if (c_associated(bunch_track))   call c_f_pointer(bunch_track, f_bunch_track)
  call track1_bunch(f_bunch, f_ele, f_err, f_centroid, direction, f_bunch_track)

  err = f_err
end subroutine
subroutine fortran_track1_bunch_csr (bunch, ele, centroid, err, s_start, s_end, bunch_track) &
    bind(c)

  use bmad_struct, only: bunch_struct, bunch_track_struct, coord_struct, ele_struct
  type(c_ptr), value :: bunch  ! 0D_NOT_type
  type(bunch_struct), pointer :: f_bunch
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(array_descriptor_t), intent(in) :: centroid
  type(coord_struct), pointer :: f_centroid(:)
  type(coord_struct), pointer :: f_centroid_ptr(:)
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  real(c_double), optional :: s_start  ! 0D_NOT_real
  real(c_double), optional :: s_end  ! 0D_NOT_real
  type(c_ptr), value :: bunch_track  ! 0D_NOT_type
  type(bunch_track_struct), pointer :: f_bunch_track
  call c_f_pointer(bunch, f_bunch)
  call c_f_pointer(ele, f_ele)
  !! type array (1D_NOT_type)
  if (c_associated(centroid%data_ptr)) then
    call c_f_pointer(centroid%data_ptr, f_centroid_ptr, [centroid%dims(1)])
    f_centroid(0:) => f_centroid_ptr
  else
    f_centroid => null()
  endif
  nullify(f_bunch_track)
  if (c_associated(bunch_track))   call c_f_pointer(bunch_track, f_bunch_track)
  call track1_bunch_csr(f_bunch, f_ele, f_centroid, f_err, s_start, s_end, f_bunch_track)

  err = f_err
end subroutine
subroutine fortran_track1_bunch_csr3d (bunch, ele, centroid, err, s_start, s_end, bunch_track) &
    bind(c)

  use bmad_struct, only: bunch_struct, bunch_track_struct, coord_struct, ele_struct
  type(c_ptr), value :: bunch  ! 0D_NOT_type
  type(bunch_struct), pointer :: f_bunch
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(array_descriptor_t), intent(in) :: centroid
  type(coord_struct), pointer :: f_centroid(:)
  type(coord_struct), pointer :: f_centroid_ptr(:)
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  real(c_double), optional :: s_start  ! 0D_NOT_real
  real(c_double), optional :: s_end  ! 0D_NOT_real
  type(c_ptr), value :: bunch_track  ! 0D_NOT_type
  type(bunch_track_struct), pointer :: f_bunch_track
  call c_f_pointer(bunch, f_bunch)
  call c_f_pointer(ele, f_ele)
  !! type array (1D_NOT_type)
  if (c_associated(centroid%data_ptr)) then
    call c_f_pointer(centroid%data_ptr, f_centroid_ptr, [centroid%dims(1)])
    f_centroid(0:) => f_centroid_ptr
  else
    f_centroid => null()
  endif
  nullify(f_bunch_track)
  if (c_associated(bunch_track))   call c_f_pointer(bunch_track, f_bunch_track)
  call track1_bunch_csr3d(f_bunch, f_ele, f_centroid, f_err, s_start, s_end, f_bunch_track)

  err = f_err
end subroutine
subroutine fortran_track1_bunch_hom (bunch, ele, direction, bunch_track) bind(c)

  use bmad_struct, only: bunch_struct, bunch_track_struct, ele_struct
  type(c_ptr), value :: bunch  ! 0D_NOT_type
  type(bunch_struct), pointer :: f_bunch
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  integer(c_int), optional :: direction  ! 0D_NOT_integer
  type(c_ptr), value :: bunch_track  ! 0D_NOT_type
  type(bunch_track_struct), pointer :: f_bunch_track
  call c_f_pointer(bunch, f_bunch)
  call c_f_pointer(ele, f_ele)
  nullify(f_bunch_track)
  if (c_associated(bunch_track))   call c_f_pointer(bunch_track, f_bunch_track)
  call track1_bunch_hom(f_bunch, f_ele, direction, f_bunch_track)

end subroutine
subroutine fortran_track1_bunch_space_charge (bunch, ele, err, track_to_same_s, bunch_track) &
    bind(c)

  use bmad_struct, only: bunch_struct, bunch_track_struct, ele_struct
  type(c_ptr), value :: bunch  ! 0D_NOT_type
  type(bunch_struct), pointer :: f_bunch
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  logical(c_bool), optional :: track_to_same_s  ! 0D_NOT_logical
  logical, target :: f_track_to_same_s
  logical, pointer :: f_track_to_same_s_ptr
  type(c_ptr), value :: bunch_track  ! 0D_NOT_type
  type(bunch_track_struct), pointer :: f_bunch_track
  call c_f_pointer(bunch, f_bunch)
  call c_f_pointer(ele, f_ele)
  call opt_logical_in(track_to_same_s, f_track_to_same_s, f_track_to_same_s_ptr)
  nullify(f_bunch_track)
  if (c_associated(bunch_track))   call c_f_pointer(bunch_track, f_bunch_track)
  call track1_bunch_space_charge(f_bunch, f_ele, f_err, f_track_to_same_s_ptr, f_bunch_track)

  err = f_err
end subroutine
subroutine fortran_track1_crystal (ele, param, orbit) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  call c_f_pointer(orbit, f_orbit)
  call track1_crystal(f_ele, f_param, f_orbit)

end subroutine
subroutine fortran_track1_diffraction_plate_or_mask (ele, param, orbit) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  call c_f_pointer(orbit, f_orbit)
  call track1_diffraction_plate_or_mask(f_ele, f_param, f_orbit)

end subroutine
subroutine fortran_track1_high_energy_space_charge (ele, param, orbit) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  call c_f_pointer(orbit, f_orbit)
  call track1_high_energy_space_charge(f_ele, f_param, f_orbit)

end subroutine
subroutine fortran_track1_lens (ele, param, orbit) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  call c_f_pointer(orbit, f_orbit)
  call track1_lens(f_ele, f_param, f_orbit)

end subroutine
subroutine fortran_track1_linear (orbit, ele, param) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  call c_f_pointer(orbit, f_orbit)
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  call track1_linear(f_orbit, f_ele, f_param)

end subroutine
subroutine fortran_track1_lr_wake (bunch, ele) bind(c)

  use bmad_struct, only: bunch_struct, ele_struct
  type(c_ptr), value :: bunch  ! 0D_NOT_type
  type(bunch_struct), pointer :: f_bunch
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  call c_f_pointer(bunch, f_bunch)
  call c_f_pointer(ele, f_ele)
  call track1_lr_wake(f_bunch, f_ele)

end subroutine
subroutine fortran_track1_mad (orbit, ele, param) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  call c_f_pointer(orbit, f_orbit)
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  call track1_mad(f_orbit, f_ele, f_param)

end subroutine
subroutine fortran_track1_mirror (ele, param, orbit) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  call c_f_pointer(orbit, f_orbit)
  call track1_mirror(f_ele, f_param, f_orbit)

end subroutine
subroutine fortran_track1_mosaic_crystal (ele, param, orbit) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  call c_f_pointer(orbit, f_orbit)
  call track1_mosaic_crystal(f_ele, f_param, f_orbit)

end subroutine
subroutine fortran_track1_multilayer_mirror (ele, param, orbit) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  call c_f_pointer(orbit, f_orbit)
  call track1_multilayer_mirror(f_ele, f_param, f_orbit)

end subroutine
subroutine fortran_track1_radiation (orbit, ele, edge) bind(c)

  use bmad_struct, only: coord_struct, ele_struct
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  integer(c_int) :: edge  ! 0D_NOT_integer
  call c_f_pointer(orbit, f_orbit)
  call c_f_pointer(ele, f_ele)
  call track1_radiation(f_orbit, f_ele, edge)

end subroutine
subroutine fortran_track1_radiation_center (orbit, ele1, ele2, rad_damp, rad_fluct) bind(c)

  use bmad_struct, only: coord_struct, ele_struct
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  type(c_ptr), value :: ele1  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele1
  type(c_ptr), value :: ele2  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele2
  logical(c_bool), optional :: rad_damp  ! 0D_NOT_logical
  logical, target :: f_rad_damp
  logical, pointer :: f_rad_damp_ptr
  logical(c_bool), optional :: rad_fluct  ! 0D_NOT_logical
  logical, target :: f_rad_fluct
  logical, pointer :: f_rad_fluct_ptr
  call c_f_pointer(orbit, f_orbit)
  call c_f_pointer(ele1, f_ele1)
  call c_f_pointer(ele2, f_ele2)
  call opt_logical_in(rad_damp, f_rad_damp, f_rad_damp_ptr)
  call opt_logical_in(rad_fluct, f_rad_fluct, f_rad_fluct_ptr)
  call track1_radiation_center(f_orbit, f_ele1, f_ele2, f_rad_damp_ptr, f_rad_fluct_ptr)

end subroutine
subroutine fortran_track1_runge_kutta (orbit, ele, param, err_flag, track, mat6, make_matrix) &
    bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct, track_struct
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  type(c_ptr), value :: track  ! 0D_NOT_type
  type(track_struct), pointer :: f_track
  type(array_descriptor_t), intent(in) :: mat6
  real(rp) :: f_mat6(6,6)
  real(c_double), pointer :: f_mat6_ptr(:)
  logical(c_bool), optional :: make_matrix  ! 0D_NOT_logical
  logical, target :: f_make_matrix
  logical, pointer :: f_make_matrix_ptr
  call c_f_pointer(orbit, f_orbit)
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  nullify(f_track)
  if (c_associated(track))   call c_f_pointer(track, f_track)
  !! general array (2D_NOT_real) inout
  if (c_associated(mat6%data_ptr)) then
    call c_f_pointer(mat6%data_ptr, f_mat6_ptr, [product(mat6%dims(1:mat6%rank))])
    call vec2mat(f_mat6_ptr, f_mat6)
  else
    f_mat6_ptr => null()
  endif
  call opt_logical_in(make_matrix, f_make_matrix, f_make_matrix_ptr)
  call track1_runge_kutta(f_orbit, f_ele, f_param, f_err_flag, f_track, f_mat6, &
      f_make_matrix_ptr)

  err_flag = f_err_flag
end subroutine
subroutine fortran_track1_sample (ele, param, orbit) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  call c_f_pointer(orbit, f_orbit)
  call track1_sample(f_ele, f_param, f_orbit)

end subroutine
subroutine fortran_track1_spin (start_orb, ele, param, end_orb, make_quaternion) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct
  type(c_ptr), value :: start_orb  ! 0D_NOT_type
  type(coord_struct), pointer :: f_start_orb
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  type(c_ptr), value :: end_orb  ! 0D_NOT_type
  type(coord_struct), pointer :: f_end_orb
  logical(c_bool), optional :: make_quaternion  ! 0D_NOT_logical
  logical, target :: f_make_quaternion
  logical, pointer :: f_make_quaternion_ptr
  call c_f_pointer(start_orb, f_start_orb)
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  call c_f_pointer(end_orb, f_end_orb)
  call opt_logical_in(make_quaternion, f_make_quaternion, f_make_quaternion_ptr)
  call track1_spin(f_start_orb, f_ele, f_param, f_end_orb, f_make_quaternion_ptr)

end subroutine
subroutine fortran_track1_spin_integration (start_orb, ele, param, end_orb) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct
  type(c_ptr), value :: start_orb  ! 0D_NOT_type
  type(coord_struct), pointer :: f_start_orb
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  type(c_ptr), value :: end_orb  ! 0D_NOT_type
  type(coord_struct), pointer :: f_end_orb
  call c_f_pointer(start_orb, f_start_orb)
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  call c_f_pointer(end_orb, f_end_orb)
  call track1_spin_integration(f_start_orb, f_ele, f_param, f_end_orb)

end subroutine
subroutine fortran_track1_spin_taylor (start_orb, ele, param, end_orb) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct
  type(c_ptr), value :: start_orb  ! 0D_NOT_type
  type(coord_struct), pointer :: f_start_orb
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  type(c_ptr), value :: end_orb  ! 0D_NOT_type
  type(coord_struct), pointer :: f_end_orb
  call c_f_pointer(start_orb, f_start_orb)
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  call c_f_pointer(end_orb, f_end_orb)
  call track1_spin_taylor(f_start_orb, f_ele, f_param, f_end_orb)

end subroutine
subroutine fortran_track1_sr_wake (bunch, ele) bind(c)

  use bmad_struct, only: bunch_struct, ele_struct
  type(c_ptr), value :: bunch  ! 0D_NOT_type
  type(bunch_struct), pointer :: f_bunch
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  call c_f_pointer(bunch, f_bunch)
  call c_f_pointer(ele, f_ele)
  call track1_sr_wake(f_bunch, f_ele)

end subroutine
subroutine fortran_track1_symp_lie_ptc (orbit, ele, param, track) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct, track_struct
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  type(c_ptr), value :: track  ! 0D_NOT_type
  type(track_struct), pointer :: f_track
  call c_f_pointer(orbit, f_orbit)
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  nullify(f_track)
  if (c_associated(track))   call c_f_pointer(track, f_track)
  call track1_symp_lie_ptc(f_orbit, f_ele, f_param, f_track)

end subroutine
subroutine fortran_track1_taylor (orbit, ele, taylor, mat6, make_matrix) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, taylor_struct
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(array_descriptor_t), intent(in) :: taylor
  type(taylor_struct), pointer :: f_taylor(:)
  type(taylor_struct), pointer :: f_taylor_ptr(:)
  type(array_descriptor_t), intent(in) :: mat6
  real(rp) :: f_mat6(6,6)
  real(c_double), pointer :: f_mat6_ptr(:)
  logical(c_bool), optional :: make_matrix  ! 0D_NOT_logical
  logical, target :: f_make_matrix
  logical, pointer :: f_make_matrix_ptr
  call c_f_pointer(orbit, f_orbit)
  call c_f_pointer(ele, f_ele)
  !! type array (1D_NOT_type)
  if (c_associated(taylor%data_ptr)) then
    call c_f_pointer(taylor%data_ptr, f_taylor_ptr, [taylor%dims(1)])
    f_taylor => f_taylor_ptr
  else
    f_taylor => null()
  endif
  !! general array (2D_NOT_real) out
  if (c_associated(mat6%data_ptr)) then
    call c_f_pointer(mat6%data_ptr, f_mat6_ptr, [product(mat6%dims(1:mat6%rank))])
    ! output-only
  else
    f_mat6_ptr => null()
  endif
  call opt_logical_in(make_matrix, f_make_matrix, f_make_matrix_ptr)
  call track1_taylor(f_orbit, f_ele, f_taylor, f_mat6, f_make_matrix_ptr)

  ! out: f_mat6 2D_NOT_real
  if (c_associated(mat6%data_ptr)) f_mat6_ptr = mat2vec(f_mat6, product(mat6%dims(1:mat6%rank)))
end subroutine
subroutine fortran_track1_time_runge_kutta (orbit, ele, param, err_flag, track, t_end, dt_step) &
    bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct, track_struct
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  type(c_ptr), value :: track  ! 0D_NOT_type
  type(track_struct), pointer :: f_track
  real(c_double), optional :: t_end  ! 0D_NOT_real
  real(c_double), optional :: dt_step  ! 0D_NOT_real
  call c_f_pointer(orbit, f_orbit)
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  nullify(f_track)
  if (c_associated(track))   call c_f_pointer(track, f_track)
  call track1_time_runge_kutta(f_orbit, f_ele, f_param, f_err_flag, f_track, t_end, dt_step)

  err_flag = f_err_flag
end subroutine
subroutine fortran_track_a_beambeam (orbit, ele, param, track, mat6, make_matrix) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct, track_struct
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  type(c_ptr), value :: track  ! 0D_NOT_type
  type(track_struct), pointer :: f_track
  type(array_descriptor_t), intent(in) :: mat6
  real(rp) :: f_mat6(6,6)
  real(c_double), pointer :: f_mat6_ptr(:)
  logical(c_bool), optional :: make_matrix  ! 0D_NOT_logical
  logical, target :: f_make_matrix
  logical, pointer :: f_make_matrix_ptr
  call c_f_pointer(orbit, f_orbit)
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  nullify(f_track)
  if (c_associated(track))   call c_f_pointer(track, f_track)
  !! general array (2D_NOT_real) out
  if (c_associated(mat6%data_ptr)) then
    call c_f_pointer(mat6%data_ptr, f_mat6_ptr, [product(mat6%dims(1:mat6%rank))])
    ! output-only
  else
    f_mat6_ptr => null()
  endif
  call opt_logical_in(make_matrix, f_make_matrix, f_make_matrix_ptr)
  call track_a_beambeam(f_orbit, f_ele, f_param, f_track, f_mat6, f_make_matrix_ptr)

  ! out: f_mat6 2D_NOT_real
  if (c_associated(mat6%data_ptr)) f_mat6_ptr = mat2vec(f_mat6, product(mat6%dims(1:mat6%rank)))
end subroutine
subroutine fortran_track_a_bend (orbit, ele, param, mat6, make_matrix) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  type(array_descriptor_t), intent(in) :: mat6
  real(rp) :: f_mat6(6,6)
  real(c_double), pointer :: f_mat6_ptr(:)
  logical(c_bool), optional :: make_matrix  ! 0D_NOT_logical
  logical, target :: f_make_matrix
  logical, pointer :: f_make_matrix_ptr
  call c_f_pointer(orbit, f_orbit)
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  !! general array (2D_NOT_real) inout
  if (c_associated(mat6%data_ptr)) then
    call c_f_pointer(mat6%data_ptr, f_mat6_ptr, [product(mat6%dims(1:mat6%rank))])
    call vec2mat(f_mat6_ptr, f_mat6)
  else
    f_mat6_ptr => null()
  endif
  call opt_logical_in(make_matrix, f_make_matrix, f_make_matrix_ptr)
  call track_a_bend(f_orbit, f_ele, f_param, f_mat6, f_make_matrix_ptr)

end subroutine
subroutine fortran_track_a_bend_photon (orb, ele, length) bind(c)

  use bmad_struct, only: coord_struct, ele_struct
  type(c_ptr), value :: orb  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orb
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  real(c_double) :: length  ! 0D_NOT_real
  call c_f_pointer(orb, f_orb)
  call c_f_pointer(ele, f_ele)
  call track_a_bend_photon(f_orb, f_ele, length)

end subroutine
subroutine fortran_track_a_capillary (orb, ele) bind(c)

  use bmad_struct, only: coord_struct, ele_struct
  type(c_ptr), value :: orb  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orb
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  call c_f_pointer(orb, f_orb)
  call c_f_pointer(ele, f_ele)
  call track_a_capillary(f_orb, f_ele)

end subroutine
subroutine fortran_track_a_converter (orbit, ele, param, mat6, make_matrix) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  type(array_descriptor_t), intent(in) :: mat6
  real(rp) :: f_mat6(6,6)
  real(c_double), pointer :: f_mat6_ptr(:)
  logical(c_bool), optional :: make_matrix  ! 0D_NOT_logical
  logical, target :: f_make_matrix
  logical, pointer :: f_make_matrix_ptr
  call c_f_pointer(orbit, f_orbit)
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  !! general array (2D_NOT_real) out
  if (c_associated(mat6%data_ptr)) then
    call c_f_pointer(mat6%data_ptr, f_mat6_ptr, [product(mat6%dims(1:mat6%rank))])
    ! output-only
  else
    f_mat6_ptr => null()
  endif
  call opt_logical_in(make_matrix, f_make_matrix, f_make_matrix_ptr)
  call track_a_converter(f_orbit, f_ele, f_param, f_mat6, f_make_matrix_ptr)

  ! out: f_mat6 2D_NOT_real
  if (c_associated(mat6%data_ptr)) f_mat6_ptr = mat2vec(f_mat6, product(mat6%dims(1:mat6%rank)))
end subroutine
subroutine fortran_track_a_crab_cavity (orbit, ele, param, mat6, make_matrix) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  type(array_descriptor_t), intent(in) :: mat6
  real(rp) :: f_mat6(6,6)
  real(c_double), pointer :: f_mat6_ptr(:)
  logical(c_bool), optional :: make_matrix  ! 0D_NOT_logical
  logical, target :: f_make_matrix
  logical, pointer :: f_make_matrix_ptr
  call c_f_pointer(orbit, f_orbit)
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  !! general array (2D_NOT_real) out
  if (c_associated(mat6%data_ptr)) then
    call c_f_pointer(mat6%data_ptr, f_mat6_ptr, [product(mat6%dims(1:mat6%rank))])
    ! output-only
  else
    f_mat6_ptr => null()
  endif
  call opt_logical_in(make_matrix, f_make_matrix, f_make_matrix_ptr)
  call track_a_crab_cavity(f_orbit, f_ele, f_param, f_mat6, f_make_matrix_ptr)

  ! out: f_mat6 2D_NOT_real
  if (c_associated(mat6%data_ptr)) f_mat6_ptr = mat2vec(f_mat6, product(mat6%dims(1:mat6%rank)))
end subroutine
subroutine fortran_track_a_drift (orb, length, mat6, make_matrix, ele_orientation, &
    include_ref_motion, time) bind(c)

  use bmad_struct, only: coord_struct
  type(c_ptr), value :: orb  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orb
  real(c_double) :: length  ! 0D_NOT_real
  type(array_descriptor_t), intent(in) :: mat6
  real(rp) :: f_mat6(6,6)
  real(c_double), pointer :: f_mat6_ptr(:)
  logical(c_bool), optional :: make_matrix  ! 0D_NOT_logical
  logical, target :: f_make_matrix
  logical, pointer :: f_make_matrix_ptr
  integer(c_int), optional :: ele_orientation  ! 0D_NOT_integer
  logical(c_bool), optional :: include_ref_motion  ! 0D_NOT_logical
  logical, target :: f_include_ref_motion
  logical, pointer :: f_include_ref_motion_ptr
  real(c_double), optional :: time  ! 0D_NOT_real
  call c_f_pointer(orb, f_orb)
  !! general array (2D_NOT_real) inout
  if (c_associated(mat6%data_ptr)) then
    call c_f_pointer(mat6%data_ptr, f_mat6_ptr, [product(mat6%dims(1:mat6%rank))])
    call vec2mat(f_mat6_ptr, f_mat6)
  else
    f_mat6_ptr => null()
  endif
  call opt_logical_in(make_matrix, f_make_matrix, f_make_matrix_ptr)
  call opt_logical_in(include_ref_motion, f_include_ref_motion, f_include_ref_motion_ptr)
  call track_a_drift(f_orb, length, f_mat6, f_make_matrix_ptr, ele_orientation, &
      f_include_ref_motion_ptr, time)

end subroutine
subroutine fortran_track_a_drift_photon (orb, length, phase_relative_to_ref) bind(c)

  use bmad_struct, only: coord_struct
  type(c_ptr), value :: orb  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orb
  real(c_double) :: length  ! 0D_NOT_real
  logical(c_bool) :: phase_relative_to_ref  ! 0D_NOT_logical
  logical :: f_phase_relative_to_ref
  call c_f_pointer(orb, f_orb)
  f_phase_relative_to_ref = phase_relative_to_ref
  call track_a_drift_photon(f_orb, length, f_phase_relative_to_ref)

end subroutine
subroutine fortran_track_a_foil (orbit, ele, param, mat6, make_matrix) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  type(array_descriptor_t), intent(in) :: mat6
  real(rp) :: f_mat6(6,6)
  real(c_double), pointer :: f_mat6_ptr(:)
  logical(c_bool), optional :: make_matrix  ! 0D_NOT_logical
  logical, target :: f_make_matrix
  logical, pointer :: f_make_matrix_ptr
  call c_f_pointer(orbit, f_orbit)
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  !! general array (2D_NOT_real) out
  if (c_associated(mat6%data_ptr)) then
    call c_f_pointer(mat6%data_ptr, f_mat6_ptr, [product(mat6%dims(1:mat6%rank))])
    ! output-only
  else
    f_mat6_ptr => null()
  endif
  call opt_logical_in(make_matrix, f_make_matrix, f_make_matrix_ptr)
  call track_a_foil(f_orbit, f_ele, f_param, f_mat6, f_make_matrix_ptr)

  ! out: f_mat6 2D_NOT_real
  if (c_associated(mat6%data_ptr)) f_mat6_ptr = mat2vec(f_mat6, product(mat6%dims(1:mat6%rank)))
end subroutine
subroutine fortran_track_a_gkicker (orbit, ele, param, mat6, make_matrix) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  type(array_descriptor_t), intent(in) :: mat6
  real(rp) :: f_mat6(6,6)
  real(c_double), pointer :: f_mat6_ptr(:)
  logical(c_bool), optional :: make_matrix  ! 0D_NOT_logical
  logical, target :: f_make_matrix
  logical, pointer :: f_make_matrix_ptr
  call c_f_pointer(orbit, f_orbit)
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  !! general array (2D_NOT_real) inout
  if (c_associated(mat6%data_ptr)) then
    call c_f_pointer(mat6%data_ptr, f_mat6_ptr, [product(mat6%dims(1:mat6%rank))])
    call vec2mat(f_mat6_ptr, f_mat6)
  else
    f_mat6_ptr => null()
  endif
  call opt_logical_in(make_matrix, f_make_matrix, f_make_matrix_ptr)
  call track_a_gkicker(f_orbit, f_ele, f_param, f_mat6, f_make_matrix_ptr)

end subroutine
subroutine fortran_track_a_lcavity (orbit, ele, param, mat6, make_matrix) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  type(array_descriptor_t), intent(in) :: mat6
  real(rp) :: f_mat6(6,6)
  real(c_double), pointer :: f_mat6_ptr(:)
  logical(c_bool), optional :: make_matrix  ! 0D_NOT_logical
  logical, target :: f_make_matrix
  logical, pointer :: f_make_matrix_ptr
  call c_f_pointer(orbit, f_orbit)
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  !! general array (2D_NOT_real) inout
  if (c_associated(mat6%data_ptr)) then
    call c_f_pointer(mat6%data_ptr, f_mat6_ptr, [product(mat6%dims(1:mat6%rank))])
    call vec2mat(f_mat6_ptr, f_mat6)
  else
    f_mat6_ptr => null()
  endif
  call opt_logical_in(make_matrix, f_make_matrix, f_make_matrix_ptr)
  call track_a_lcavity(f_orbit, f_ele, f_param, f_mat6, f_make_matrix_ptr)

end subroutine
subroutine fortran_track_a_lcavity_old (orbit, ele, param, mat6, make_matrix) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  type(array_descriptor_t), intent(in) :: mat6
  real(rp) :: f_mat6(6,6)
  real(c_double), pointer :: f_mat6_ptr(:)
  logical(c_bool), optional :: make_matrix  ! 0D_NOT_logical
  logical, target :: f_make_matrix
  logical, pointer :: f_make_matrix_ptr
  call c_f_pointer(orbit, f_orbit)
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  !! general array (2D_NOT_real) inout
  if (c_associated(mat6%data_ptr)) then
    call c_f_pointer(mat6%data_ptr, f_mat6_ptr, [product(mat6%dims(1:mat6%rank))])
    call vec2mat(f_mat6_ptr, f_mat6)
  else
    f_mat6_ptr => null()
  endif
  call opt_logical_in(make_matrix, f_make_matrix, f_make_matrix_ptr)
  call track_a_lcavity_old(f_orbit, f_ele, f_param, f_mat6, f_make_matrix_ptr)

end subroutine
subroutine fortran_track_a_mask (orbit, ele, param, mat6, make_matrix) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  type(array_descriptor_t), intent(in) :: mat6
  real(rp) :: f_mat6(6,6)
  real(c_double), pointer :: f_mat6_ptr(:)
  logical(c_bool), optional :: make_matrix  ! 0D_NOT_logical
  logical, target :: f_make_matrix
  logical, pointer :: f_make_matrix_ptr
  call c_f_pointer(orbit, f_orbit)
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  !! general array (2D_NOT_real) out
  if (c_associated(mat6%data_ptr)) then
    call c_f_pointer(mat6%data_ptr, f_mat6_ptr, [product(mat6%dims(1:mat6%rank))])
    ! output-only
  else
    f_mat6_ptr => null()
  endif
  call opt_logical_in(make_matrix, f_make_matrix, f_make_matrix_ptr)
  call track_a_mask(f_orbit, f_ele, f_param, f_mat6, f_make_matrix_ptr)

  ! out: f_mat6 2D_NOT_real
  if (c_associated(mat6%data_ptr)) f_mat6_ptr = mat2vec(f_mat6, product(mat6%dims(1:mat6%rank)))
end subroutine
subroutine fortran_track_a_match (orbit, ele, param, err_flag, mat6, make_matrix) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  logical(c_bool), optional :: err_flag  ! 0D_NOT_logical
  logical, target :: f_err_flag
  logical, pointer :: f_err_flag_ptr
  type(array_descriptor_t), intent(in) :: mat6
  real(rp) :: f_mat6(6,6)
  real(c_double), pointer :: f_mat6_ptr(:)
  logical(c_bool), optional :: make_matrix  ! 0D_NOT_logical
  logical, target :: f_make_matrix
  logical, pointer :: f_make_matrix_ptr
  call c_f_pointer(orbit, f_orbit)
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  call opt_logical_in(err_flag, f_err_flag, f_err_flag_ptr)
  !! general array (2D_NOT_real) out
  if (c_associated(mat6%data_ptr)) then
    call c_f_pointer(mat6%data_ptr, f_mat6_ptr, [product(mat6%dims(1:mat6%rank))])
    ! output-only
  else
    f_mat6_ptr => null()
  endif
  call opt_logical_in(make_matrix, f_make_matrix, f_make_matrix_ptr)
  call track_a_match(f_orbit, f_ele, f_param, f_err_flag_ptr, f_mat6, f_make_matrix_ptr)

  ! out: f_mat6 2D_NOT_real
  if (c_associated(mat6%data_ptr)) f_mat6_ptr = mat2vec(f_mat6, product(mat6%dims(1:mat6%rank)))
end subroutine
subroutine fortran_track_a_patch (ele, orbit, drift_to_exit, s_ent, ds_ref, track_spin, mat6, &
    make_matrix) bind(c)

  use bmad_struct, only: coord_struct, ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  logical(c_bool), optional :: drift_to_exit  ! 0D_NOT_logical
  logical, target :: f_drift_to_exit
  logical, pointer :: f_drift_to_exit_ptr
  real(c_double) :: s_ent  ! 0D_NOT_real
  real(c_double) :: ds_ref  ! 0D_NOT_real
  logical(c_bool), optional :: track_spin  ! 0D_NOT_logical
  logical, target :: f_track_spin
  logical, pointer :: f_track_spin_ptr
  type(array_descriptor_t), intent(in) :: mat6
  real(rp) :: f_mat6(6,6)
  real(c_double), pointer :: f_mat6_ptr(:)
  logical(c_bool), optional :: make_matrix  ! 0D_NOT_logical
  logical, target :: f_make_matrix
  logical, pointer :: f_make_matrix_ptr
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(orbit, f_orbit)
  call opt_logical_in(drift_to_exit, f_drift_to_exit, f_drift_to_exit_ptr)
  call opt_logical_in(track_spin, f_track_spin, f_track_spin_ptr)
  !! general array (2D_NOT_real) out
  if (c_associated(mat6%data_ptr)) then
    call c_f_pointer(mat6%data_ptr, f_mat6_ptr, [product(mat6%dims(1:mat6%rank))])
    ! output-only
  else
    f_mat6_ptr => null()
  endif
  call opt_logical_in(make_matrix, f_make_matrix, f_make_matrix_ptr)
  call track_a_patch(f_ele, f_orbit, f_drift_to_exit_ptr, s_ent, ds_ref, f_track_spin_ptr, &
      f_mat6, f_make_matrix_ptr)

  ! out: f_mat6 2D_NOT_real
  if (c_associated(mat6%data_ptr)) f_mat6_ptr = mat2vec(f_mat6, product(mat6%dims(1:mat6%rank)))
end subroutine
subroutine fortran_track_a_patch_photon (ele, orbit, drift_to_exit, use_z_pos) bind(c)

  use bmad_struct, only: coord_struct, ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  logical(c_bool), optional :: drift_to_exit  ! 0D_NOT_logical
  logical, target :: f_drift_to_exit
  logical, pointer :: f_drift_to_exit_ptr
  logical(c_bool), optional :: use_z_pos  ! 0D_NOT_logical
  logical, target :: f_use_z_pos
  logical, pointer :: f_use_z_pos_ptr
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(orbit, f_orbit)
  call opt_logical_in(drift_to_exit, f_drift_to_exit, f_drift_to_exit_ptr)
  call opt_logical_in(use_z_pos, f_use_z_pos, f_use_z_pos_ptr)
  call track_a_patch_photon(f_ele, f_orbit, f_drift_to_exit_ptr, f_use_z_pos_ptr)

end subroutine
subroutine fortran_track_a_pickup (orbit, ele, param, err_flag, mat6, make_matrix) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  logical(c_bool), optional :: err_flag  ! 0D_NOT_logical
  logical, target :: f_err_flag
  logical, pointer :: f_err_flag_ptr
  type(array_descriptor_t), intent(in) :: mat6
  real(rp) :: f_mat6(6,6)
  real(c_double), pointer :: f_mat6_ptr(:)
  logical(c_bool), optional :: make_matrix  ! 0D_NOT_logical
  logical, target :: f_make_matrix
  logical, pointer :: f_make_matrix_ptr
  call c_f_pointer(orbit, f_orbit)
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  call opt_logical_in(err_flag, f_err_flag, f_err_flag_ptr)
  !! general array (2D_NOT_real) out
  if (c_associated(mat6%data_ptr)) then
    call c_f_pointer(mat6%data_ptr, f_mat6_ptr, [product(mat6%dims(1:mat6%rank))])
    ! output-only
  else
    f_mat6_ptr => null()
  endif
  call opt_logical_in(make_matrix, f_make_matrix, f_make_matrix_ptr)
  call track_a_pickup(f_orbit, f_ele, f_param, f_err_flag_ptr, f_mat6, f_make_matrix_ptr)

  ! out: f_mat6 2D_NOT_real
  if (c_associated(mat6%data_ptr)) f_mat6_ptr = mat2vec(f_mat6, product(mat6%dims(1:mat6%rank)))
end subroutine
subroutine fortran_track_a_quadrupole (orbit, ele, param, mat6, make_matrix) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  type(array_descriptor_t), intent(in) :: mat6
  real(rp) :: f_mat6(6,6)
  real(c_double), pointer :: f_mat6_ptr(:)
  logical(c_bool), optional :: make_matrix  ! 0D_NOT_logical
  logical, target :: f_make_matrix
  logical, pointer :: f_make_matrix_ptr
  call c_f_pointer(orbit, f_orbit)
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  !! general array (2D_NOT_real) out
  if (c_associated(mat6%data_ptr)) then
    call c_f_pointer(mat6%data_ptr, f_mat6_ptr, [product(mat6%dims(1:mat6%rank))])
    ! output-only
  else
    f_mat6_ptr => null()
  endif
  call opt_logical_in(make_matrix, f_make_matrix, f_make_matrix_ptr)
  call track_a_quadrupole(f_orbit, f_ele, f_param, f_mat6, f_make_matrix_ptr)

  ! out: f_mat6 2D_NOT_real
  if (c_associated(mat6%data_ptr)) f_mat6_ptr = mat2vec(f_mat6, product(mat6%dims(1:mat6%rank)))
end subroutine
subroutine fortran_track_a_rfcavity (orbit, ele, param, mat6, make_matrix) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  type(array_descriptor_t), intent(in) :: mat6
  real(rp) :: f_mat6(6,6)
  real(c_double), pointer :: f_mat6_ptr(:)
  logical(c_bool), optional :: make_matrix  ! 0D_NOT_logical
  logical, target :: f_make_matrix
  logical, pointer :: f_make_matrix_ptr
  call c_f_pointer(orbit, f_orbit)
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  !! general array (2D_NOT_real) out
  if (c_associated(mat6%data_ptr)) then
    call c_f_pointer(mat6%data_ptr, f_mat6_ptr, [product(mat6%dims(1:mat6%rank))])
    ! output-only
  else
    f_mat6_ptr => null()
  endif
  call opt_logical_in(make_matrix, f_make_matrix, f_make_matrix_ptr)
  call track_a_rfcavity(f_orbit, f_ele, f_param, f_mat6, f_make_matrix_ptr)

  ! out: f_mat6 2D_NOT_real
  if (c_associated(mat6%data_ptr)) f_mat6_ptr = mat2vec(f_mat6, product(mat6%dims(1:mat6%rank)))
end subroutine
subroutine fortran_track_a_sad_mult (orbit, ele, param, mat6, make_matrix) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  type(array_descriptor_t), intent(in) :: mat6
  real(rp) :: f_mat6(6,6)
  real(c_double), pointer :: f_mat6_ptr(:)
  logical(c_bool), optional :: make_matrix  ! 0D_NOT_logical
  logical, target :: f_make_matrix
  logical, pointer :: f_make_matrix_ptr
  call c_f_pointer(orbit, f_orbit)
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  !! general array (2D_NOT_real) inout
  if (c_associated(mat6%data_ptr)) then
    call c_f_pointer(mat6%data_ptr, f_mat6_ptr, [product(mat6%dims(1:mat6%rank))])
    call vec2mat(f_mat6_ptr, f_mat6)
  else
    f_mat6_ptr => null()
  endif
  call opt_logical_in(make_matrix, f_make_matrix, f_make_matrix_ptr)
  call track_a_sad_mult(f_orbit, f_ele, f_param, f_mat6, f_make_matrix_ptr)

end subroutine
subroutine fortran_track_a_sol_quad (orbit, ele, param, mat6, make_matrix) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  type(array_descriptor_t), intent(in) :: mat6
  real(rp) :: f_mat6(6,6)
  real(c_double), pointer :: f_mat6_ptr(:)
  logical(c_bool), optional :: make_matrix  ! 0D_NOT_logical
  logical, target :: f_make_matrix
  logical, pointer :: f_make_matrix_ptr
  call c_f_pointer(orbit, f_orbit)
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  !! general array (2D_NOT_real) out
  if (c_associated(mat6%data_ptr)) then
    call c_f_pointer(mat6%data_ptr, f_mat6_ptr, [product(mat6%dims(1:mat6%rank))])
    ! output-only
  else
    f_mat6_ptr => null()
  endif
  call opt_logical_in(make_matrix, f_make_matrix, f_make_matrix_ptr)
  call track_a_sol_quad(f_orbit, f_ele, f_param, f_mat6, f_make_matrix_ptr)

  ! out: f_mat6 2D_NOT_real
  if (c_associated(mat6%data_ptr)) f_mat6_ptr = mat2vec(f_mat6, product(mat6%dims(1:mat6%rank)))
end subroutine
subroutine fortran_track_a_thick_multipole (orbit, ele, param, mat6, make_matrix) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  type(array_descriptor_t), intent(in) :: mat6
  real(rp) :: f_mat6(6,6)
  real(c_double), pointer :: f_mat6_ptr(:)
  logical(c_bool), optional :: make_matrix  ! 0D_NOT_logical
  logical, target :: f_make_matrix
  logical, pointer :: f_make_matrix_ptr
  call c_f_pointer(orbit, f_orbit)
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  !! general array (2D_NOT_real) inout
  if (c_associated(mat6%data_ptr)) then
    call c_f_pointer(mat6%data_ptr, f_mat6_ptr, [product(mat6%dims(1:mat6%rank))])
    call vec2mat(f_mat6_ptr, f_mat6)
  else
    f_mat6_ptr => null()
  endif
  call opt_logical_in(make_matrix, f_make_matrix, f_make_matrix_ptr)
  call track_a_thick_multipole(f_orbit, f_ele, f_param, f_mat6, f_make_matrix_ptr)

end subroutine
subroutine fortran_track_a_wiggler (orbit, ele, param, mat6, make_matrix) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  type(array_descriptor_t), intent(in) :: mat6
  real(rp) :: f_mat6(6,6)
  real(c_double), pointer :: f_mat6_ptr(:)
  logical(c_bool), optional :: make_matrix  ! 0D_NOT_logical
  logical, target :: f_make_matrix
  logical, pointer :: f_make_matrix_ptr
  call c_f_pointer(orbit, f_orbit)
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  !! general array (2D_NOT_real) out
  if (c_associated(mat6%data_ptr)) then
    call c_f_pointer(mat6%data_ptr, f_mat6_ptr, [product(mat6%dims(1:mat6%rank))])
    ! output-only
  else
    f_mat6_ptr => null()
  endif
  call opt_logical_in(make_matrix, f_make_matrix, f_make_matrix_ptr)
  call track_a_wiggler(f_orbit, f_ele, f_param, f_mat6, f_make_matrix_ptr)

  ! out: f_mat6 2D_NOT_real
  if (c_associated(mat6%data_ptr)) f_mat6_ptr = mat2vec(f_mat6, product(mat6%dims(1:mat6%rank)))
end subroutine
subroutine fortran_track_a_zero_length_element (orbit, ele, param, err_flag, track) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct, track_struct
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  type(c_ptr), value :: track  ! 0D_NOT_type
  type(track_struct), pointer :: f_track
  call c_f_pointer(orbit, f_orbit)
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  nullify(f_track)
  if (c_associated(track))   call c_f_pointer(track, f_track)
  call track_a_zero_length_element(f_orbit, f_ele, f_param, f_err_flag, f_track)

  err_flag = f_err_flag
end subroutine
subroutine fortran_track_all (lat, orbit, ix_branch, track_state, err_flag, orbit0, init_lost) &
    bind(c)

  use bmad_struct, only: coord_struct, lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  type(c_ptr), intent(in), value :: orbit
  type(coord_struct_container_alloc), pointer :: f_orbit
  integer(c_int), optional :: ix_branch  ! 0D_NOT_integer
  integer(c_int) :: track_state  ! 0D_NOT_integer
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  type(c_ptr), intent(in), value :: orbit0
  type(coord_struct_container_alloc), pointer :: f_orbit0
  logical(c_bool), optional :: init_lost  ! 0D_NOT_logical
  logical, target :: f_init_lost
  logical, pointer :: f_init_lost_ptr
  call c_f_pointer(lat, f_lat)
  nullify(f_orbit)
  if (c_associated(orbit))   call c_f_pointer(orbit, f_orbit)
  nullify(f_orbit0)
  if (c_associated(orbit0))   call c_f_pointer(orbit0, f_orbit0)
  call opt_logical_in(init_lost, f_init_lost, f_init_lost_ptr)
  call track_all(f_lat, f_orbit%data, ix_branch, track_state, f_err_flag, f_orbit0%data, &
      f_init_lost_ptr)

  err_flag = f_err_flag
end subroutine
subroutine fortran_track_beam (lat, beam, ele1, ele2, err, centroid, direction, bunch_tracks) &
    bind(c)

  use bmad_struct, only: beam_struct, bunch_track_struct, coord_struct, ele_struct, lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  type(c_ptr), value :: beam  ! 0D_NOT_type
  type(beam_struct), pointer :: f_beam
  type(c_ptr), value :: ele1  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele1
  type(c_ptr), value :: ele2  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele2
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  type(array_descriptor_t), intent(in) :: centroid
  type(coord_struct), pointer :: f_centroid(:)
  type(coord_struct), pointer :: f_centroid_ptr(:)
  integer(c_int), optional :: direction  ! 0D_NOT_integer
  type(array_descriptor_t), intent(in) :: bunch_tracks
  type(bunch_track_struct), pointer :: f_bunch_tracks(:)
  type(bunch_track_struct), pointer :: f_bunch_tracks_ptr(:)
  call c_f_pointer(lat, f_lat)
  call c_f_pointer(beam, f_beam)
  nullify(f_ele1)
  if (c_associated(ele1))   call c_f_pointer(ele1, f_ele1)
  nullify(f_ele2)
  if (c_associated(ele2))   call c_f_pointer(ele2, f_ele2)
  !! type array (1D_NOT_type)
  if (c_associated(centroid%data_ptr)) then
    call c_f_pointer(centroid%data_ptr, f_centroid_ptr, [centroid%dims(1)])
    f_centroid(0:) => f_centroid_ptr
  else
    f_centroid => null()
  endif
  !! type array (1D_NOT_type)
  if (c_associated(bunch_tracks%data_ptr)) then
    call c_f_pointer(bunch_tracks%data_ptr, f_bunch_tracks_ptr, [bunch_tracks%dims(1)])
    f_bunch_tracks => f_bunch_tracks_ptr
  else
    f_bunch_tracks => null()
  endif
  call track_beam(f_lat, f_beam, f_ele1, f_ele2, f_err, f_centroid, direction, f_bunch_tracks)

  err = f_err
end subroutine
subroutine fortran_track_bunch (lat, bunch, ele1, ele2, err, centroid, direction, bunch_track) &
    bind(c)

  use bmad_struct, only: bunch_struct, bunch_track_struct, coord_struct, ele_struct, lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  type(c_ptr), value :: bunch  ! 0D_NOT_type
  type(bunch_struct), pointer :: f_bunch
  type(c_ptr), value :: ele1  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele1
  type(c_ptr), value :: ele2  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele2
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  type(array_descriptor_t), intent(in) :: centroid
  type(coord_struct), pointer :: f_centroid(:)
  type(coord_struct), pointer :: f_centroid_ptr(:)
  integer(c_int), optional :: direction  ! 0D_NOT_integer
  type(c_ptr), value :: bunch_track  ! 0D_NOT_type
  type(bunch_track_struct), pointer :: f_bunch_track
  call c_f_pointer(lat, f_lat)
  call c_f_pointer(bunch, f_bunch)
  nullify(f_ele1)
  if (c_associated(ele1))   call c_f_pointer(ele1, f_ele1)
  nullify(f_ele2)
  if (c_associated(ele2))   call c_f_pointer(ele2, f_ele2)
  !! type array (1D_NOT_type)
  if (c_associated(centroid%data_ptr)) then
    call c_f_pointer(centroid%data_ptr, f_centroid_ptr, [centroid%dims(1)])
    f_centroid(0:) => f_centroid_ptr
  else
    f_centroid => null()
  endif
  nullify(f_bunch_track)
  if (c_associated(bunch_track))   call c_f_pointer(bunch_track, f_bunch_track)
  call track_bunch(f_lat, f_bunch, f_ele1, f_ele2, f_err, f_centroid, direction, f_bunch_track)

  err = f_err
end subroutine
subroutine fortran_track_bunch_time (bunch, branch, t_end, s_end, dt_step, extra_field) bind(c)

  use bmad_struct, only: branch_struct, bunch_struct, em_field_struct
  type(c_ptr), value :: bunch  ! 0D_NOT_type
  type(bunch_struct), pointer :: f_bunch
  type(c_ptr), value :: branch  ! 0D_NOT_type
  type(branch_struct), pointer :: f_branch
  real(c_double) :: t_end  ! 0D_NOT_real
  real(c_double) :: s_end  ! 0D_NOT_real
  type(array_descriptor_t), intent(in) :: dt_step
  real(rp), pointer :: f_dt_step(:)
  real(c_double), pointer :: f_dt_step_ptr(:)
  type(array_descriptor_t), intent(in) :: extra_field
  type(em_field_struct), pointer :: f_extra_field(:)
  type(em_field_struct), pointer :: f_extra_field_ptr(:)
  call c_f_pointer(bunch, f_bunch)
  call c_f_pointer(branch, f_branch)
  !! general array (1D_NOT_real) inout
  if (c_associated(dt_step%data_ptr)) then
    call c_f_pointer(dt_step%data_ptr, f_dt_step_ptr, [dt_step%dims(1)])
    f_dt_step => f_dt_step_ptr
  else
    f_dt_step => null()
  endif
  !! type array (1D_NOT_type)
  if (c_associated(extra_field%data_ptr)) then
    call c_f_pointer(extra_field%data_ptr, f_extra_field_ptr, [extra_field%dims(1)])
    f_extra_field => f_extra_field_ptr
  else
    f_extra_field => null()
  endif
  call track_bunch_time(f_bunch, f_branch, t_end, s_end, f_dt_step, f_extra_field)

end subroutine
subroutine fortran_track_bunch_to_s (bunch, s, branch) bind(c)

  use bmad_struct, only: branch_struct, bunch_struct
  type(c_ptr), value :: bunch  ! 0D_NOT_type
  type(bunch_struct), pointer :: f_bunch
  real(c_double) :: s  ! 0D_NOT_real
  type(c_ptr), value :: branch  ! 0D_NOT_type
  type(branch_struct), pointer :: f_branch
  call c_f_pointer(bunch, f_bunch)
  call c_f_pointer(branch, f_branch)
  call track_bunch_to_s(f_bunch, s, f_branch)

end subroutine
subroutine fortran_track_bunch_to_t (bunch, t_target, branch) bind(c)

  use bmad_struct, only: branch_struct, bunch_struct
  type(c_ptr), value :: bunch  ! 0D_NOT_type
  type(bunch_struct), pointer :: f_bunch
  real(c_double) :: t_target  ! 0D_NOT_real
  type(c_ptr), value :: branch  ! 0D_NOT_type
  type(branch_struct), pointer :: f_branch
  call c_f_pointer(bunch, f_bunch)
  call c_f_pointer(branch, f_branch)
  call track_bunch_to_t(f_bunch, t_target, f_branch)

end subroutine
subroutine fortran_track_complex_taylor (start_orb, complex_taylor, end_orb) bind(c)

  use bmad_struct, only: complex_taylor_struct
  type(array_descriptor_t), intent(in) :: start_orb
  complex(rp), pointer :: f_start_orb(:)
  complex(c_double_complex), pointer :: f_start_orb_ptr(:)
  type(array_descriptor_t), intent(in) :: complex_taylor
  type(complex_taylor_struct), pointer :: f_complex_taylor(:)
  type(complex_taylor_struct), pointer :: f_complex_taylor_ptr(:)
  type(array_descriptor_t), intent(in) :: end_orb
  complex(rp), pointer :: f_end_orb(:)
  complex(c_double_complex), pointer :: f_end_orb_ptr(:)
  !! general array (1D_NOT_complex) in
  if (c_associated(start_orb%data_ptr)) then
    call c_f_pointer(start_orb%data_ptr, f_start_orb_ptr, [start_orb%dims(1)])
    f_start_orb => f_start_orb_ptr
  else
    f_start_orb => null()
  endif
  !! type array (1D_NOT_type)
  if (c_associated(complex_taylor%data_ptr)) then
    call c_f_pointer(complex_taylor%data_ptr, f_complex_taylor_ptr, [complex_taylor%dims(1)])
    f_complex_taylor => f_complex_taylor_ptr
  else
    f_complex_taylor => null()
  endif
  !! general array (1D_NOT_complex) inout
  if (c_associated(end_orb%data_ptr)) then
    call c_f_pointer(end_orb%data_ptr, f_end_orb_ptr, [end_orb%dims(1)])
    f_end_orb => f_end_orb_ptr
  else
    f_end_orb => null()
  endif
  call track_complex_taylor(f_start_orb, f_complex_taylor, f_end_orb)

end subroutine
subroutine fortran_track_from_s_to_s (lat, s_start, s_end, orbit_start, orbit_end, all_orb, &
    ix_branch, track_state, ix_ele_end, one_turn) bind(c)

  use bmad_struct, only: coord_struct, lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  real(c_double) :: s_start  ! 0D_NOT_real
  real(c_double) :: s_end  ! 0D_NOT_real
  type(c_ptr), value :: orbit_start  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit_start
  type(c_ptr), value :: orbit_end  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit_end
  type(c_ptr), intent(in), value :: all_orb
  type(coord_struct_container_alloc), pointer :: f_all_orb
  integer(c_int), optional :: ix_branch  ! 0D_NOT_integer
  integer(c_int) :: track_state  ! 0D_NOT_integer
  integer(c_int), optional :: ix_ele_end  ! 0D_NOT_integer
  logical(c_bool), optional :: one_turn  ! 0D_NOT_logical
  logical, target :: f_one_turn
  logical, pointer :: f_one_turn_ptr
  call c_f_pointer(lat, f_lat)
  call c_f_pointer(orbit_start, f_orbit_start)
  call c_f_pointer(orbit_end, f_orbit_end)
  nullify(f_all_orb)
  if (c_associated(all_orb))   call c_f_pointer(all_orb, f_all_orb)
  call opt_logical_in(one_turn, f_one_turn, f_one_turn_ptr)
  call track_from_s_to_s(f_lat, s_start, s_end, f_orbit_start, f_orbit_end, f_all_orb%data, &
      ix_branch, track_state, ix_ele_end, f_one_turn_ptr)

end subroutine
subroutine fortran_track_func (s_target, status, dt) bind(c)

  real(c_double) :: s_target  ! 0D_NOT_real
  integer(c_int) :: status  ! 0D_NOT_integer
  real(c_double) :: dt  ! 0D_NOT_real
  dt = track_func(s_target, status)

end subroutine
subroutine fortran_track_many (lat, orbit, ix_start, ix_end, direction, ix_branch, track_state) &
    bind(c)

  use bmad_struct, only: coord_struct, lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  type(array_descriptor_t), intent(in) :: orbit
  type(coord_struct), pointer :: f_orbit(:)
  type(coord_struct), pointer :: f_orbit_ptr(:)
  integer(c_int) :: ix_start  ! 0D_NOT_integer
  integer(c_int) :: ix_end  ! 0D_NOT_integer
  integer(c_int) :: direction  ! 0D_NOT_integer
  integer(c_int), optional :: ix_branch  ! 0D_NOT_integer
  integer(c_int) :: track_state  ! 0D_NOT_integer
  call c_f_pointer(lat, f_lat)
  !! type array (1D_NOT_type)
  if (c_associated(orbit%data_ptr)) then
    call c_f_pointer(orbit%data_ptr, f_orbit_ptr, [orbit%dims(1)])
    f_orbit(0:) => f_orbit_ptr
  else
    f_orbit => null()
  endif
  call track_many(f_lat, f_orbit, ix_start, ix_end, direction, ix_branch, track_state)

end subroutine
subroutine fortran_track_to_surface (ele, orbit, param, w_surface) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  type(array_descriptor_t), intent(in) :: w_surface
  real(rp) :: f_w_surface(3,3)
  real(c_double), pointer :: f_w_surface_ptr(:)
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(orbit, f_orbit)
  call c_f_pointer(param, f_param)
  !! general array (2D_NOT_real) out
  if (c_associated(w_surface%data_ptr)) then
    call c_f_pointer(w_surface%data_ptr, f_w_surface_ptr, [product(w_surface%dims(1:w_surface%rank))])
    ! output-only
  else
    f_w_surface_ptr => null()
  endif
  call track_to_surface(f_ele, f_orbit, f_param, f_w_surface)

  ! out: f_w_surface 2D_NOT_real
  if (c_associated(w_surface%data_ptr)) f_w_surface_ptr = mat2vec(f_w_surface, product(w_surface%dims(1:w_surface%rank)))
end subroutine
subroutine fortran_track_until_dead (start_orb, lat, end_orb, track) bind(c)

  use bmad_struct, only: coord_struct, lat_struct, track_struct
  type(c_ptr), value :: start_orb  ! 0D_NOT_type
  type(coord_struct), pointer :: f_start_orb
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  type(c_ptr), value :: end_orb  ! 0D_NOT_type
  type(coord_struct), pointer :: f_end_orb
  type(c_ptr), value :: track  ! 0D_NOT_type
  type(track_struct), pointer :: f_track
  call c_f_pointer(start_orb, f_start_orb)
  call c_f_pointer(lat, f_lat)
  call c_f_pointer(end_orb, f_end_orb)
  nullify(f_track)
  if (c_associated(track))   call c_f_pointer(track, f_track)
  call track_until_dead(f_start_orb, f_lat, f_end_orb, f_track)

end subroutine
subroutine fortran_tracking_rad_map_setup (ele, tollerance, ref_edge, rad_map, err_flag) &
    bind(c)

  use bmad_struct, only: ele_struct, rad_map_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  real(c_double) :: tollerance  ! 0D_NOT_real
  integer(c_int) :: ref_edge  ! 0D_NOT_integer
  type(c_ptr), value :: rad_map  ! 0D_NOT_type
  type(rad_map_struct), pointer :: f_rad_map
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(rad_map, f_rad_map)
  call tracking_rad_map_setup(f_ele, tollerance, ref_edge, f_rad_map, f_err_flag)

  err_flag = f_err_flag
end subroutine
subroutine fortran_transfer_ac_kick (ac_in, ac_out) bind(c)

  use bmad_struct, only: ac_kicker_struct
  type(c_ptr), value :: ac_in  ! 0D_PTR_type
  type(ac_kicker_struct), pointer :: f_ac_in
  type(c_ptr) :: ac_out  ! 0D_PTR_type
  type(ac_kicker_struct), pointer :: f_ac_out
  ! in: f_ac_in 0D_PTR_type
  if (.not. c_associated(ac_in)) return
  call c_f_pointer(ac_in, f_ac_in)
  nullify(f_ac_out)
  if (c_associated(ac_out))   call c_f_pointer(ac_out, f_ac_out)
  call transfer_ac_kick(f_ac_in, f_ac_out)

  ! out: f_ac_out 0D_PTR_type
  ac_out = c_loc(f_ac_out)
end subroutine
subroutine fortran_transfer_branch (branch1, branch2) bind(c)

  use bmad_struct, only: branch_struct
  type(c_ptr), value :: branch1  ! 0D_NOT_type
  type(branch_struct), pointer :: f_branch1
  type(c_ptr), value :: branch2  ! 0D_NOT_type
  type(branch_struct), pointer :: f_branch2
  call c_f_pointer(branch1, f_branch1)
  call c_f_pointer(branch2, f_branch2)
  call transfer_branch(f_branch1, f_branch2)

end subroutine
subroutine fortran_transfer_branch_parameters (branch_in, branch_out) bind(c)

  use bmad_struct, only: branch_struct
  type(c_ptr), value :: branch_in  ! 0D_NOT_type
  type(branch_struct), pointer :: f_branch_in
  type(c_ptr), value :: branch_out  ! 0D_NOT_type
  type(branch_struct), pointer :: f_branch_out
  call c_f_pointer(branch_in, f_branch_in)
  call c_f_pointer(branch_out, f_branch_out)
  call transfer_branch_parameters(f_branch_in, f_branch_out)

end subroutine
subroutine fortran_transfer_branches (branch1, branch2) bind(c)

  use bmad_struct, only: branch_struct
  type(array_descriptor_t), intent(in) :: branch1
  type(branch_struct), pointer :: f_branch1(:)
  type(branch_struct), pointer :: f_branch1_ptr(:)
  type(array_descriptor_t), intent(in) :: branch2
  type(branch_struct), pointer :: f_branch2(:)
  type(branch_struct), pointer :: f_branch2_ptr(:)
  !! type array (1D_NOT_type)
  if (c_associated(branch1%data_ptr)) then
    call c_f_pointer(branch1%data_ptr, f_branch1_ptr, [branch1%dims(1)])
    f_branch1 => f_branch1_ptr
  else
    f_branch1 => null()
  endif
  !! type array (1D_NOT_type)
  if (c_associated(branch2%data_ptr)) then
    call c_f_pointer(branch2%data_ptr, f_branch2_ptr, [branch2%dims(1)])
    f_branch2 => f_branch2_ptr
  else
    f_branch2 => null()
  endif
  call transfer_branches(f_branch1, f_branch2)

end subroutine
subroutine fortran_transfer_ele (ele1, ele2, nullify_pointers) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele1  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele1
  type(c_ptr), value :: ele2  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele2
  logical(c_bool), optional :: nullify_pointers  ! 0D_NOT_logical
  logical, target :: f_nullify_pointers
  logical, pointer :: f_nullify_pointers_ptr
  call c_f_pointer(ele1, f_ele1)
  call c_f_pointer(ele2, f_ele2)
  call opt_logical_in(nullify_pointers, f_nullify_pointers, f_nullify_pointers_ptr)
  call transfer_ele(f_ele1, f_ele2, f_nullify_pointers_ptr)

end subroutine
subroutine fortran_transfer_ele_taylor (ele_in, ele_out, taylor_order) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele_in  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele_in
  type(c_ptr), value :: ele_out  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele_out
  integer(c_int), optional :: taylor_order  ! 0D_NOT_integer
  call c_f_pointer(ele_in, f_ele_in)
  call c_f_pointer(ele_out, f_ele_out)
  call transfer_ele_taylor(f_ele_in, f_ele_out, taylor_order)

end subroutine
subroutine fortran_transfer_eles (ele1, ele2) bind(c)

  use bmad_struct, only: ele_struct
  type(array_descriptor_t), intent(in) :: ele1
  type(ele_struct), pointer :: f_ele1(:)
  type(ele_struct), pointer :: f_ele1_ptr(:)
  type(array_descriptor_t), intent(in) :: ele2
  type(ele_struct), pointer :: f_ele2(:)
  type(ele_struct), pointer :: f_ele2_ptr(:)
  !! type array (1D_NOT_type)
  if (c_associated(ele1%data_ptr)) then
    call c_f_pointer(ele1%data_ptr, f_ele1_ptr, [ele1%dims(1)])
    f_ele1 => f_ele1_ptr
  else
    f_ele1 => null()
  endif
  !! type array (1D_NOT_type)
  if (c_associated(ele2%data_ptr)) then
    call c_f_pointer(ele2%data_ptr, f_ele2_ptr, [ele2%dims(1)])
    f_ele2 => f_ele2_ptr
  else
    f_ele2 => null()
  endif
  call transfer_eles(f_ele1, f_ele2)

end subroutine
subroutine fortran_transfer_fieldmap (ele_in, ele_out, who) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele_in  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele_in
  type(c_ptr), value :: ele_out  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele_out
  integer(c_int) :: who  ! 0D_NOT_integer
  call c_f_pointer(ele_in, f_ele_in)
  call c_f_pointer(ele_out, f_ele_out)
  call transfer_fieldmap(f_ele_in, f_ele_out, who)

end subroutine
subroutine fortran_transfer_fixer_params (fixer, to_stored, orbit, who, is_ok) bind(c)

  use bmad_struct, only: coord_struct, ele_struct
  type(c_ptr), value :: fixer  ! 0D_NOT_type
  type(ele_struct), pointer :: f_fixer
  logical(c_bool) :: to_stored  ! 0D_NOT_logical
  logical :: f_to_stored
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  character(kind=c_char), optional :: who(*)
  character(len=4096), target :: f_who
  character(len=4096), pointer :: f_who_call_ptr
  logical(c_bool) :: is_ok  ! 0D_NOT_logical
  call c_f_pointer(fixer, f_fixer)
  f_to_stored = to_stored
  nullify(f_orbit)
  if (c_associated(orbit))   call c_f_pointer(orbit, f_orbit)
  call opt_str_in(who, f_who, f_who_call_ptr, .true.)
  is_ok = transfer_fixer_params(f_fixer, f_to_stored, f_orbit, f_who_call_ptr)

end subroutine
subroutine fortran_transfer_lat (lat1, lat2) bind(c)

  use bmad_struct, only: lat_struct
  type(c_ptr), value :: lat1  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat1
  type(c_ptr), value :: lat2  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat2
  call c_f_pointer(lat1, f_lat1)
  call c_f_pointer(lat2, f_lat2)
  call transfer_lat(f_lat1, f_lat2)

end subroutine
subroutine fortran_transfer_lat_parameters (lat_in, lat_out) bind(c)

  use bmad_struct, only: lat_struct
  type(c_ptr), value :: lat_in  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat_in
  type(c_ptr), value :: lat_out  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat_out
  call c_f_pointer(lat_in, f_lat_in)
  call c_f_pointer(lat_out, f_lat_out)
  call transfer_lat_parameters(f_lat_in, f_lat_out)

end subroutine
subroutine fortran_transfer_map_calc (lat, orb_map, err_flag, ix1, ix2, ref_orb, ix_branch, &
    one_turn, unit_start, concat_if_possible, spin_map) bind(c)

  use bmad_struct, only: coord_struct, lat_struct, taylor_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  type(array_descriptor_t), intent(in) :: orb_map
  type(taylor_struct), pointer :: f_orb_map(:)
  type(taylor_struct), pointer :: f_orb_map_ptr(:)
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  integer(c_int), optional :: ix1  ! 0D_NOT_integer
  integer(c_int), optional :: ix2  ! 0D_NOT_integer
  type(c_ptr), value :: ref_orb  ! 0D_NOT_type
  type(coord_struct), pointer :: f_ref_orb
  integer(c_int), optional :: ix_branch  ! 0D_NOT_integer
  logical(c_bool), optional :: one_turn  ! 0D_NOT_logical
  logical, target :: f_one_turn
  logical, pointer :: f_one_turn_ptr
  logical(c_bool), optional :: unit_start  ! 0D_NOT_logical
  logical, target :: f_unit_start
  logical, pointer :: f_unit_start_ptr
  logical(c_bool), optional :: concat_if_possible  ! 0D_NOT_logical
  logical, target :: f_concat_if_possible
  logical, pointer :: f_concat_if_possible_ptr
  type(array_descriptor_t), intent(in) :: spin_map
  type(taylor_struct), pointer :: f_spin_map(:)
  type(taylor_struct), pointer :: f_spin_map_ptr(:)
  call c_f_pointer(lat, f_lat)
  !! type array (1D_NOT_type)
  if (c_associated(orb_map%data_ptr)) then
    call c_f_pointer(orb_map%data_ptr, f_orb_map_ptr, [orb_map%dims(1)])
    f_orb_map => f_orb_map_ptr
  else
    f_orb_map => null()
  endif
  nullify(f_ref_orb)
  if (c_associated(ref_orb))   call c_f_pointer(ref_orb, f_ref_orb)
  call opt_logical_in(one_turn, f_one_turn, f_one_turn_ptr)
  call opt_logical_in(unit_start, f_unit_start, f_unit_start_ptr)
  call opt_logical_in(concat_if_possible, f_concat_if_possible, f_concat_if_possible_ptr)
  !! type array (1D_NOT_type)
  if (c_associated(spin_map%data_ptr)) then
    call c_f_pointer(spin_map%data_ptr, f_spin_map_ptr, [spin_map%dims(1)])
    f_spin_map => f_spin_map_ptr
  else
    f_spin_map => null()
  endif
  call transfer_map_calc(f_lat, f_orb_map, f_err_flag, ix1, ix2, f_ref_orb, ix_branch, &
      f_one_turn_ptr, f_unit_start_ptr, f_concat_if_possible_ptr, f_spin_map)

  err_flag = f_err_flag
end subroutine
subroutine fortran_transfer_map_from_s_to_s (lat, t_map, s1, s2, ref_orb_in, ref_orb_out, &
    ix_branch, one_turn, unit_start, err_flag, concat_if_possible, spin_map) bind(c)

  use bmad_struct, only: coord_struct, lat_struct, taylor_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  type(array_descriptor_t), intent(in) :: t_map
  type(taylor_struct), pointer :: f_t_map(:)
  type(taylor_struct), pointer :: f_t_map_ptr(:)
  real(c_double), optional :: s1  ! 0D_NOT_real
  real(c_double), optional :: s2  ! 0D_NOT_real
  type(c_ptr), value :: ref_orb_in  ! 0D_NOT_type
  type(coord_struct), pointer :: f_ref_orb_in
  type(c_ptr), value :: ref_orb_out  ! 0D_NOT_type
  type(coord_struct), pointer :: f_ref_orb_out
  integer(c_int), optional :: ix_branch  ! 0D_NOT_integer
  logical(c_bool), optional :: one_turn  ! 0D_NOT_logical
  logical, target :: f_one_turn
  logical, pointer :: f_one_turn_ptr
  logical(c_bool), optional :: unit_start  ! 0D_NOT_logical
  logical, target :: f_unit_start
  logical, pointer :: f_unit_start_ptr
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  logical(c_bool), optional :: concat_if_possible  ! 0D_NOT_logical
  logical, target :: f_concat_if_possible
  logical, pointer :: f_concat_if_possible_ptr
  type(array_descriptor_t), intent(in) :: spin_map
  type(taylor_struct), pointer :: f_spin_map(:)
  type(taylor_struct), pointer :: f_spin_map_ptr(:)
  call c_f_pointer(lat, f_lat)
  !! type array (1D_NOT_type)
  if (c_associated(t_map%data_ptr)) then
    call c_f_pointer(t_map%data_ptr, f_t_map_ptr, [t_map%dims(1)])
    f_t_map => f_t_map_ptr
  else
    f_t_map => null()
  endif
  nullify(f_ref_orb_in)
  if (c_associated(ref_orb_in))   call c_f_pointer(ref_orb_in, f_ref_orb_in)
  nullify(f_ref_orb_out)
  if (c_associated(ref_orb_out))   call c_f_pointer(ref_orb_out, f_ref_orb_out)
  call opt_logical_in(one_turn, f_one_turn, f_one_turn_ptr)
  call opt_logical_in(unit_start, f_unit_start, f_unit_start_ptr)
  call opt_logical_in(concat_if_possible, f_concat_if_possible, f_concat_if_possible_ptr)
  !! type array (1D_NOT_type)
  if (c_associated(spin_map%data_ptr)) then
    call c_f_pointer(spin_map%data_ptr, f_spin_map_ptr, [spin_map%dims(1)])
    f_spin_map => f_spin_map_ptr
  else
    f_spin_map => null()
  endif
  call transfer_map_from_s_to_s(f_lat, f_t_map, s1, s2, f_ref_orb_in, f_ref_orb_out, ix_branch, &
      f_one_turn_ptr, f_unit_start_ptr, f_err_flag, f_concat_if_possible_ptr, f_spin_map)

  err_flag = f_err_flag
end subroutine
subroutine fortran_transfer_mat2_from_twiss (twiss1, twiss2, mat) bind(c)

  use bmad_struct, only: twiss_struct
  type(c_ptr), value :: twiss1  ! 0D_NOT_type
  type(twiss_struct), pointer :: f_twiss1
  type(c_ptr), value :: twiss2  ! 0D_NOT_type
  type(twiss_struct), pointer :: f_twiss2
  type(array_descriptor_t), intent(in) :: mat
  real(rp) :: f_mat(2,2)
  real(c_double), pointer :: f_mat_ptr(:)
  call c_f_pointer(twiss1, f_twiss1)
  call c_f_pointer(twiss2, f_twiss2)
  !! general array (2D_NOT_real) out
  if (c_associated(mat%data_ptr)) then
    call c_f_pointer(mat%data_ptr, f_mat_ptr, [product(mat%dims(1:mat%rank))])
    ! output-only
  else
    f_mat_ptr => null()
  endif
  call transfer_mat2_from_twiss(f_twiss1, f_twiss2, f_mat)

  ! out: f_mat 2D_NOT_real
  if (c_associated(mat%data_ptr)) f_mat_ptr = mat2vec(f_mat, product(mat%dims(1:mat%rank)))
end subroutine
subroutine fortran_transfer_mat_from_twiss (ele1, ele2, orb1, orb2, m) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele1  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele1
  type(c_ptr), value :: ele2  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele2
  type(array_descriptor_t), intent(in) :: orb1
  real(rp) :: f_orb1(6)
  real(c_double), pointer :: f_orb1_ptr(:)
  type(array_descriptor_t), intent(in) :: orb2
  real(rp) :: f_orb2(6)
  real(c_double), pointer :: f_orb2_ptr(:)
  type(array_descriptor_t), intent(in) :: m
  real(rp) :: f_m(6,6)
  real(c_double), pointer :: f_m_ptr(:)
  call c_f_pointer(ele1, f_ele1)
  call c_f_pointer(ele2, f_ele2)
  !! general array (1D_NOT_real) in
  if (c_associated(orb1%data_ptr)) then
    call c_f_pointer(orb1%data_ptr, f_orb1_ptr, [orb1%dims(1)])
    f_orb1 = f_orb1_ptr(:)
  else
    f_orb1_ptr => null()
  endif
  !! general array (1D_NOT_real) in
  if (c_associated(orb2%data_ptr)) then
    call c_f_pointer(orb2%data_ptr, f_orb2_ptr, [orb2%dims(1)])
    f_orb2 = f_orb2_ptr(:)
  else
    f_orb2_ptr => null()
  endif
  !! general array (2D_NOT_real) out
  if (c_associated(m%data_ptr)) then
    call c_f_pointer(m%data_ptr, f_m_ptr, [product(m%dims(1:m%rank))])
    ! output-only
  else
    f_m_ptr => null()
  endif
  call transfer_mat_from_twiss(f_ele1, f_ele2, f_orb1, f_orb2, f_m)

  ! out: f_m 2D_NOT_real
  if (c_associated(m%data_ptr)) f_m_ptr = mat2vec(f_m, product(m%dims(1:m%rank)))
end subroutine
subroutine fortran_transfer_matrix_calc (lat, xfer_mat, xfer_vec, ix1, ix2, ix_branch, &
    one_turn) bind(c)

  use bmad_struct, only: lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  type(array_descriptor_t), intent(in) :: xfer_mat
  real(rp) :: f_xfer_mat(6,6)
  real(c_double), pointer :: f_xfer_mat_ptr(:)
  type(array_descriptor_t), intent(in) :: xfer_vec
  real(rp) :: f_xfer_vec(6)
  real(c_double), pointer :: f_xfer_vec_ptr(:)
  integer(c_int), optional :: ix1  ! 0D_NOT_integer
  integer(c_int), optional :: ix2  ! 0D_NOT_integer
  integer(c_int), optional :: ix_branch  ! 0D_NOT_integer
  logical(c_bool), optional :: one_turn  ! 0D_NOT_logical
  logical, target :: f_one_turn
  logical, pointer :: f_one_turn_ptr
  call c_f_pointer(lat, f_lat)
  !! general array (2D_NOT_real) inout
  if (c_associated(xfer_mat%data_ptr)) then
    call c_f_pointer(xfer_mat%data_ptr, f_xfer_mat_ptr, [product(xfer_mat%dims(1:xfer_mat%rank))])
    call vec2mat(f_xfer_mat_ptr, f_xfer_mat)
  else
    f_xfer_mat_ptr => null()
  endif
  !! general array (1D_NOT_real) inout
  if (c_associated(xfer_vec%data_ptr)) then
    call c_f_pointer(xfer_vec%data_ptr, f_xfer_vec_ptr, [xfer_vec%dims(1)])
    f_xfer_vec = f_xfer_vec_ptr(:)
  else
    f_xfer_vec_ptr => null()
  endif
  call opt_logical_in(one_turn, f_one_turn, f_one_turn_ptr)
  call transfer_matrix_calc(f_lat, f_xfer_mat, f_xfer_vec, ix1, ix2, ix_branch, f_one_turn_ptr)

end subroutine
subroutine fortran_transfer_twiss (ele_in, ele_out, reverse) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele_in  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele_in
  type(c_ptr), value :: ele_out  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele_out
  logical(c_bool), optional :: reverse  ! 0D_NOT_logical
  logical, target :: f_reverse
  logical, pointer :: f_reverse_ptr
  call c_f_pointer(ele_in, f_ele_in)
  call c_f_pointer(ele_out, f_ele_out)
  call opt_logical_in(reverse, f_reverse, f_reverse_ptr)
  call transfer_twiss(f_ele_in, f_ele_out, f_reverse_ptr)

end subroutine
subroutine fortran_transfer_wake (wake_in, wake_out) bind(c)

  use bmad_struct, only: wake_struct
  type(c_ptr), value :: wake_in  ! 0D_PTR_type
  type(wake_struct), pointer :: f_wake_in
  type(c_ptr) :: wake_out  ! 0D_PTR_type
  type(wake_struct), pointer :: f_wake_out
  ! in: f_wake_in 0D_PTR_type
  if (.not. c_associated(wake_in)) return
  call c_f_pointer(wake_in, f_wake_in)
  nullify(f_wake_out)
  if (c_associated(wake_out))   call c_f_pointer(wake_out, f_wake_out)
  call transfer_wake(f_wake_in, f_wake_out)

  ! out: f_wake_out 0D_PTR_type
  wake_out = c_loc(f_wake_out)
end subroutine
subroutine fortran_truncate_complex_taylor_to_order (complex_taylor_in, order, &
    complex_taylor_out) bind(c)

  use bmad_struct, only: complex_taylor_struct
  type(array_descriptor_t), intent(in) :: complex_taylor_in
  type(complex_taylor_struct), pointer :: f_complex_taylor_in(:)
  type(complex_taylor_struct), pointer :: f_complex_taylor_in_ptr(:)
  integer(c_int) :: order  ! 0D_NOT_integer
  type(array_descriptor_t), intent(in) :: complex_taylor_out
  type(complex_taylor_struct), pointer :: f_complex_taylor_out(:)
  type(complex_taylor_struct), pointer :: f_complex_taylor_out_ptr(:)
  !! type array (1D_NOT_type)
  if (c_associated(complex_taylor_in%data_ptr)) then
    call c_f_pointer(complex_taylor_in%data_ptr, f_complex_taylor_in_ptr, [complex_taylor_in%dims(1)])
    f_complex_taylor_in => f_complex_taylor_in_ptr
  else
    f_complex_taylor_in => null()
  endif
  !! type array (1D_NOT_type)
  if (c_associated(complex_taylor_out%data_ptr)) then
    call c_f_pointer(complex_taylor_out%data_ptr, f_complex_taylor_out_ptr, [complex_taylor_out%dims(1)])
    f_complex_taylor_out => f_complex_taylor_out_ptr
  else
    f_complex_taylor_out => null()
  endif
  call truncate_complex_taylor_to_order(f_complex_taylor_in, order, f_complex_taylor_out)

end subroutine
subroutine fortran_twiss1_propagate (twiss1, mat2, ele_key, length, twiss2, err) bind(c)

  use bmad_struct, only: twiss_struct
  type(c_ptr), value :: twiss1  ! 0D_NOT_type
  type(twiss_struct), pointer :: f_twiss1
  type(array_descriptor_t), intent(in) :: mat2
  real(rp) :: f_mat2(2,2)
  real(c_double), pointer :: f_mat2_ptr(:)
  integer(c_int) :: ele_key  ! 0D_NOT_integer
  real(c_double) :: length  ! 0D_NOT_real
  type(c_ptr), value :: twiss2  ! 0D_NOT_type
  type(twiss_struct), pointer :: f_twiss2
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  call c_f_pointer(twiss1, f_twiss1)
  !! general array (2D_NOT_real) in
  if (c_associated(mat2%data_ptr)) then
    call c_f_pointer(mat2%data_ptr, f_mat2_ptr, [product(mat2%dims(1:mat2%rank))])
    call vec2mat(f_mat2_ptr, f_mat2)
  else
    f_mat2_ptr => null()
  endif
  call c_f_pointer(twiss2, f_twiss2)
  call twiss1_propagate(f_twiss1, f_mat2, ele_key, length, f_twiss2, f_err)

  err = f_err
end subroutine
subroutine fortran_twiss3_at_start (lat, err_flag, ix_branch, tune3) bind(c)

  use bmad_struct, only: lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  integer(c_int), optional :: ix_branch  ! 0D_NOT_integer
  type(array_descriptor_t), intent(in) :: tune3
  real(rp) :: f_tune3(3)
  real(c_double), pointer :: f_tune3_ptr(:)
  call c_f_pointer(lat, f_lat)
  f_err_flag = err_flag
  !! general array (1D_NOT_real) out
  if (c_associated(tune3%data_ptr)) then
    call c_f_pointer(tune3%data_ptr, f_tune3_ptr, [tune3%dims(1)])
    ! output-only
  else
    f_tune3_ptr => null()
  endif
  call twiss3_at_start(f_lat, f_err_flag, ix_branch, f_tune3)

  ! out: f_tune3 1D_NOT_real
  if (c_associated(tune3%data_ptr)) then
    call c_f_pointer(tune3%data_ptr, f_tune3_ptr, [tune3%dims(1)])
    f_tune3_ptr = f_tune3(:)
  endif
end subroutine
subroutine fortran_twiss3_from_twiss2 (ele) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  call c_f_pointer(ele, f_ele)
  call twiss3_from_twiss2(f_ele)

end subroutine
subroutine fortran_twiss3_propagate1 (ele1, ele2, err_flag) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele1  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele1
  type(c_ptr), value :: ele2  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele2
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call c_f_pointer(ele1, f_ele1)
  call c_f_pointer(ele2, f_ele2)
  f_err_flag = err_flag
  call twiss3_propagate1(f_ele1, f_ele2, f_err_flag)

end subroutine
subroutine fortran_twiss3_propagate_all (lat, ix_branch) bind(c)

  use bmad_struct, only: lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  integer(c_int), optional :: ix_branch  ! 0D_NOT_integer
  call c_f_pointer(lat, f_lat)
  call twiss3_propagate_all(f_lat, ix_branch)

end subroutine
subroutine fortran_twiss_and_track_all (lat, orb_array, status, print_err, calc_chrom, &
    use_particle_start) bind(c)

  use bmad_struct, only: coord_array_struct, lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  type(c_ptr), intent(in), value :: orb_array
  type(coord_array_struct_container_alloc), pointer :: f_orb_array
  integer(c_int) :: status  ! 0D_NOT_integer
  logical(c_bool), optional :: print_err  ! 0D_NOT_logical
  logical, target :: f_print_err
  logical, pointer :: f_print_err_ptr
  logical(c_bool), optional :: calc_chrom  ! 0D_NOT_logical
  logical, target :: f_calc_chrom
  logical, pointer :: f_calc_chrom_ptr
  logical(c_bool), optional :: use_particle_start  ! 0D_NOT_logical
  logical, target :: f_use_particle_start
  logical, pointer :: f_use_particle_start_ptr
  call c_f_pointer(lat, f_lat)
  nullify(f_orb_array)
  if (c_associated(orb_array))   call c_f_pointer(orb_array, f_orb_array)
  call opt_logical_in(print_err, f_print_err, f_print_err_ptr)
  call opt_logical_in(calc_chrom, f_calc_chrom, f_calc_chrom_ptr)
  call opt_logical_in(use_particle_start, f_use_particle_start, f_use_particle_start_ptr)
  call twiss_and_track(f_lat, f_orb_array%data, status, f_print_err_ptr, f_calc_chrom_ptr, &
      f_use_particle_start_ptr)

end subroutine
subroutine fortran_twiss_and_track_at_s (lat, s, ele_at_s, orb, orb_at_s, ix_branch, err, &
    use_last, compute_floor_coords) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  real(c_double) :: s  ! 0D_NOT_real
  type(c_ptr), value :: ele_at_s  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele_at_s
  type(array_descriptor_t), intent(in) :: orb
  type(coord_struct), pointer :: f_orb(:)
  type(coord_struct), pointer :: f_orb_ptr(:)
  type(c_ptr), value :: orb_at_s  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orb_at_s
  integer(c_int), optional :: ix_branch  ! 0D_NOT_integer
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  logical(c_bool), optional :: use_last  ! 0D_NOT_logical
  logical, target :: f_use_last
  logical, pointer :: f_use_last_ptr
  logical(c_bool), optional :: compute_floor_coords  ! 0D_NOT_logical
  logical, target :: f_compute_floor_coords
  logical, pointer :: f_compute_floor_coords_ptr
  call c_f_pointer(lat, f_lat)
  nullify(f_ele_at_s)
  if (c_associated(ele_at_s))   call c_f_pointer(ele_at_s, f_ele_at_s)
  !! type array (1D_NOT_type)
  if (c_associated(orb%data_ptr)) then
    call c_f_pointer(orb%data_ptr, f_orb_ptr, [orb%dims(1)])
    f_orb(0:) => f_orb_ptr
  else
    f_orb => null()
  endif
  nullify(f_orb_at_s)
  if (c_associated(orb_at_s))   call c_f_pointer(orb_at_s, f_orb_at_s)
  call opt_logical_in(use_last, f_use_last, f_use_last_ptr)
  call opt_logical_in(compute_floor_coords, f_compute_floor_coords, f_compute_floor_coords_ptr)
  call twiss_and_track_at_s(f_lat, s, f_ele_at_s, f_orb, f_orb_at_s, ix_branch, f_err, &
      f_use_last_ptr, f_compute_floor_coords_ptr)

  err = f_err
end subroutine
subroutine fortran_twiss_and_track_branch (lat, orb, status, ix_branch, print_err, calc_chrom, &
    orb_start, use_particle_start) bind(c)

  use bmad_struct, only: coord_struct, lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  type(c_ptr), intent(in), value :: orb
  type(coord_struct_container_alloc), pointer :: f_orb
  integer(c_int) :: status  ! 0D_NOT_integer
  integer(c_int), optional :: ix_branch  ! 0D_NOT_integer
  logical(c_bool), optional :: print_err  ! 0D_NOT_logical
  logical, target :: f_print_err
  logical, pointer :: f_print_err_ptr
  logical(c_bool), optional :: calc_chrom  ! 0D_NOT_logical
  logical, target :: f_calc_chrom
  logical, pointer :: f_calc_chrom_ptr
  type(c_ptr), value :: orb_start  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orb_start
  logical(c_bool), optional :: use_particle_start  ! 0D_NOT_logical
  logical, target :: f_use_particle_start
  logical, pointer :: f_use_particle_start_ptr
  call c_f_pointer(lat, f_lat)
  nullify(f_orb)
  if (c_associated(orb))   call c_f_pointer(orb, f_orb)
  call opt_logical_in(print_err, f_print_err, f_print_err_ptr)
  call opt_logical_in(calc_chrom, f_calc_chrom, f_calc_chrom_ptr)
  nullify(f_orb_start)
  if (c_associated(orb_start))   call c_f_pointer(orb_start, f_orb_start)
  call opt_logical_in(use_particle_start, f_use_particle_start, f_use_particle_start_ptr)
  call twiss_and_track(f_lat, f_orb%data, status, ix_branch, f_print_err_ptr, f_calc_chrom_ptr, &
      f_orb_start, f_use_particle_start_ptr)

end subroutine
subroutine fortran_twiss_and_track_from_s_to_s (branch, orbit_start, s_end, orbit_end, &
    ele_start, ele_end, err, compute_floor_coords, compute_twiss) bind(c)

  use bmad_struct, only: branch_struct, coord_struct, ele_struct
  type(c_ptr), value :: branch  ! 0D_NOT_type
  type(branch_struct), pointer :: f_branch
  type(c_ptr), value :: orbit_start  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit_start
  real(c_double) :: s_end  ! 0D_NOT_real
  type(c_ptr), value :: orbit_end  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit_end
  type(c_ptr), value :: ele_start  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele_start
  type(c_ptr), value :: ele_end  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele_end
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  logical(c_bool), optional :: compute_floor_coords  ! 0D_NOT_logical
  logical, target :: f_compute_floor_coords
  logical, pointer :: f_compute_floor_coords_ptr
  logical(c_bool), optional :: compute_twiss  ! 0D_NOT_logical
  logical, target :: f_compute_twiss
  logical, pointer :: f_compute_twiss_ptr
  call c_f_pointer(branch, f_branch)
  call c_f_pointer(orbit_start, f_orbit_start)
  call c_f_pointer(orbit_end, f_orbit_end)
  nullify(f_ele_start)
  if (c_associated(ele_start))   call c_f_pointer(ele_start, f_ele_start)
  nullify(f_ele_end)
  if (c_associated(ele_end))   call c_f_pointer(ele_end, f_ele_end)
  call opt_logical_in(compute_floor_coords, f_compute_floor_coords, f_compute_floor_coords_ptr)
  call opt_logical_in(compute_twiss, f_compute_twiss, f_compute_twiss_ptr)
  call twiss_and_track_from_s_to_s(f_branch, f_orbit_start, s_end, f_orbit_end, f_ele_start, &
      f_ele_end, f_err, f_compute_floor_coords_ptr, f_compute_twiss_ptr)

  err = f_err
end subroutine
subroutine fortran_twiss_and_track_intra_ele (ele, param, l_start, l_end, track_upstream_end, &
    track_downstream_end, orbit_start, orbit_end, ele_start, ele_end, err, &
    compute_floor_coords, compute_twiss, reuse_ele_end) bind(c)

  use bmad_struct, only: coord_struct, ele_struct, lat_param_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  real(c_double) :: l_start  ! 0D_NOT_real
  real(c_double) :: l_end  ! 0D_NOT_real
  logical(c_bool) :: track_upstream_end  ! 0D_NOT_logical
  logical :: f_track_upstream_end
  logical(c_bool) :: track_downstream_end  ! 0D_NOT_logical
  logical :: f_track_downstream_end
  type(c_ptr), value :: orbit_start  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit_start
  type(c_ptr), value :: orbit_end  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit_end
  type(c_ptr), value :: ele_start  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele_start
  type(c_ptr), value :: ele_end  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele_end
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  logical(c_bool), optional :: compute_floor_coords  ! 0D_NOT_logical
  logical, target :: f_compute_floor_coords
  logical, pointer :: f_compute_floor_coords_ptr
  logical(c_bool), optional :: compute_twiss  ! 0D_NOT_logical
  logical, target :: f_compute_twiss
  logical, pointer :: f_compute_twiss_ptr
  logical(c_bool), optional :: reuse_ele_end  ! 0D_NOT_logical
  logical, target :: f_reuse_ele_end
  logical, pointer :: f_reuse_ele_end_ptr
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  f_track_upstream_end = track_upstream_end
  f_track_downstream_end = track_downstream_end
  nullify(f_orbit_start)
  if (c_associated(orbit_start))   call c_f_pointer(orbit_start, f_orbit_start)
  nullify(f_orbit_end)
  if (c_associated(orbit_end))   call c_f_pointer(orbit_end, f_orbit_end)
  nullify(f_ele_start)
  if (c_associated(ele_start))   call c_f_pointer(ele_start, f_ele_start)
  nullify(f_ele_end)
  if (c_associated(ele_end))   call c_f_pointer(ele_end, f_ele_end)
  call opt_logical_in(compute_floor_coords, f_compute_floor_coords, f_compute_floor_coords_ptr)
  call opt_logical_in(compute_twiss, f_compute_twiss, f_compute_twiss_ptr)
  call opt_logical_in(reuse_ele_end, f_reuse_ele_end, f_reuse_ele_end_ptr)
  call twiss_and_track_intra_ele(f_ele, f_param, l_start, l_end, f_track_upstream_end, &
      f_track_downstream_end, f_orbit_start, f_orbit_end, f_ele_start, f_ele_end, f_err, &
      f_compute_floor_coords_ptr, f_compute_twiss_ptr, f_reuse_ele_end_ptr)

  err = f_err
end subroutine
subroutine fortran_twiss_at_element (ele, start, end, average) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: start  ! 0D_NOT_type
  type(ele_struct), pointer :: f_start
  type(c_ptr), value :: end  ! 0D_NOT_type
  type(ele_struct), pointer :: f_end
  type(c_ptr), value :: average  ! 0D_NOT_type
  type(ele_struct), pointer :: f_average
  call c_f_pointer(ele, f_ele)
  nullify(f_start)
  if (c_associated(start))   call c_f_pointer(start, f_start)
  nullify(f_end)
  if (c_associated(end))   call c_f_pointer(end, f_end)
  nullify(f_average)
  if (c_associated(average))   call c_f_pointer(average, f_average)
  call twiss_at_element(f_ele, f_start, f_end, f_average)

end subroutine
subroutine fortran_twiss_at_start (lat, status, ix_branch, type_out) bind(c)

  use bmad_struct, only: lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  integer(c_int) :: status  ! 0D_NOT_integer
  integer(c_int), optional :: ix_branch  ! 0D_NOT_integer
  logical(c_bool), optional :: type_out  ! 0D_NOT_logical
  logical, target :: f_type_out
  logical, pointer :: f_type_out_ptr
  call c_f_pointer(lat, f_lat)
  call opt_logical_in(type_out, f_type_out, f_type_out_ptr)
  call twiss_at_start(f_lat, status, ix_branch, f_type_out_ptr)

end subroutine
subroutine fortran_twiss_from_tracking (lat, ref_orb0, symp_err, err_flag, d_orb) bind(c)

  use bmad_struct, only: coord_struct, lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  type(c_ptr), value :: ref_orb0  ! 0D_NOT_type
  type(coord_struct), pointer :: f_ref_orb0
  real(c_double) :: symp_err  ! 0D_NOT_real
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  type(array_descriptor_t), intent(in) :: d_orb
  real(rp), pointer :: f_d_orb(:)
  real(c_double), pointer :: f_d_orb_ptr(:)
  call c_f_pointer(lat, f_lat)
  call c_f_pointer(ref_orb0, f_ref_orb0)
  !! general array (1D_NOT_real) in
  if (c_associated(d_orb%data_ptr)) then
    call c_f_pointer(d_orb%data_ptr, f_d_orb_ptr, [d_orb%dims(1)])
    f_d_orb => f_d_orb_ptr
  else
    f_d_orb => null()
  endif
  call twiss_from_tracking(f_lat, f_ref_orb0, symp_err, f_err_flag, f_d_orb)

  err_flag = f_err_flag
end subroutine
subroutine fortran_twiss_propagate1 (ele1, ele2, err_flag, forward) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele1  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele1
  type(c_ptr), value :: ele2  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele2
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  logical(c_bool), optional :: forward  ! 0D_NOT_logical
  logical, target :: f_forward
  logical, pointer :: f_forward_ptr
  call c_f_pointer(ele1, f_ele1)
  call c_f_pointer(ele2, f_ele2)
  call opt_logical_in(forward, f_forward, f_forward_ptr)
  call twiss_propagate1(f_ele1, f_ele2, f_err_flag, f_forward_ptr)

  err_flag = f_err_flag
end subroutine
subroutine fortran_twiss_propagate_all (lat, ix_branch, err_flag, ie_start, ie_end) bind(c)

  use bmad_struct, only: lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  integer(c_int), optional :: ix_branch  ! 0D_NOT_integer
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  integer(c_int), optional :: ie_start  ! 0D_NOT_integer
  integer(c_int), optional :: ie_end  ! 0D_NOT_integer
  call c_f_pointer(lat, f_lat)
  call twiss_propagate_all(f_lat, ix_branch, f_err_flag, ie_start, ie_end)

  err_flag = f_err_flag
end subroutine
subroutine fortran_twiss_to_1_turn_mat (twiss, phi, mat2) bind(c)

  use bmad_struct, only: twiss_struct
  type(c_ptr), value :: twiss  ! 0D_NOT_type
  type(twiss_struct), pointer :: f_twiss
  real(c_double) :: phi  ! 0D_NOT_real
  type(array_descriptor_t), intent(in) :: mat2
  real(rp) :: f_mat2(2,2)
  real(c_double), pointer :: f_mat2_ptr(:)
  call c_f_pointer(twiss, f_twiss)
  !! general array (2D_NOT_real) out
  if (c_associated(mat2%data_ptr)) then
    call c_f_pointer(mat2%data_ptr, f_mat2_ptr, [product(mat2%dims(1:mat2%rank))])
    ! output-only
  else
    f_mat2_ptr => null()
  endif
  call twiss_to_1_turn_mat(f_twiss, phi, f_mat2)

  ! out: f_mat2 2D_NOT_real
  if (c_associated(mat2%data_ptr)) f_mat2_ptr = mat2vec(f_mat2, product(mat2%dims(1:mat2%rank)))
end subroutine
subroutine fortran_type_complex_taylors (complex_taylor, max_order, lines, n_lines, file_id, &
    out_type, clean) bind(c)

  use bmad_struct, only: complex_taylor_struct
  type(array_descriptor_t), intent(in) :: complex_taylor
  type(complex_taylor_struct), pointer :: f_complex_taylor(:)
  type(complex_taylor_struct), pointer :: f_complex_taylor_ptr(:)
  integer(c_int), optional :: max_order  ! 0D_NOT_integer
  type(c_ptr), intent(in), value :: lines
  type(character_container_alloc), pointer :: f_lines
  character(200), allocatable :: f_lines_local(:)
  integer(c_int) :: n_lines  ! 0D_NOT_integer
  integer(c_int), optional :: file_id  ! 0D_NOT_integer
  character(kind=c_char), optional :: out_type(*)
  character(len=4096), target :: f_out_type
  character(len=4096), pointer :: f_out_type_call_ptr
  logical(c_bool), optional :: clean  ! 0D_NOT_logical
  logical, target :: f_clean
  logical, pointer :: f_clean_ptr
  !! type array (1D_NOT_type)
  if (c_associated(complex_taylor%data_ptr)) then
    call c_f_pointer(complex_taylor%data_ptr, f_complex_taylor_ptr, [complex_taylor%dims(1)])
    f_complex_taylor => f_complex_taylor_ptr
  else
    f_complex_taylor => null()
  endif
  nullify(f_lines)
  if (c_associated(lines))   call c_f_pointer(lines, f_lines)
  call opt_str_in(out_type, f_out_type, f_out_type_call_ptr, .true.)
  call opt_logical_in(clean, f_clean, f_clean_ptr)
  call type_complex_taylors(f_complex_taylor, max_order, f_lines_local, n_lines, file_id, &
      f_out_type_call_ptr, f_clean_ptr)

  !! copy allocatable character result into container
  if (associated(f_lines)) then
    if (allocated(f_lines_local)) then
      if (allocated(f_lines%data)) deallocate(f_lines%data)
      allocate(f_lines%data, source=f_lines_local)
    endif
  endif
end subroutine
subroutine fortran_type_coord (coord) bind(c)

  use bmad_struct, only: coord_struct
  type(c_ptr), value :: coord  ! 0D_NOT_type
  type(coord_struct), pointer :: f_coord
  call c_f_pointer(coord, f_coord)
  call type_coord(f_coord)

end subroutine
subroutine fortran_type_ele (ele, type_zero_attrib, type_mat6, type_taylor, twiss_out, &
    type_control, type_wake, type_floor_coords, type_field, type_wall, type_rad_kick, &
    type_internal, lines, n_lines) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  logical(c_bool), optional :: type_zero_attrib  ! 0D_NOT_logical
  logical, target :: f_type_zero_attrib
  logical, pointer :: f_type_zero_attrib_ptr
  integer(c_int), optional :: type_mat6  ! 0D_NOT_integer
  logical(c_bool), optional :: type_taylor  ! 0D_NOT_logical
  logical, target :: f_type_taylor
  logical, pointer :: f_type_taylor_ptr
  integer(c_int), optional :: twiss_out  ! 0D_NOT_integer
  integer(c_int), optional :: type_control  ! 0D_NOT_integer
  logical(c_bool), optional :: type_wake  ! 0D_NOT_logical
  logical, target :: f_type_wake
  logical, pointer :: f_type_wake_ptr
  logical(c_bool), optional :: type_floor_coords  ! 0D_NOT_logical
  logical, target :: f_type_floor_coords
  logical, pointer :: f_type_floor_coords_ptr
  integer(c_int), optional :: type_field  ! 0D_NOT_integer
  logical(c_bool), optional :: type_wall  ! 0D_NOT_logical
  logical, target :: f_type_wall
  logical, pointer :: f_type_wall_ptr
  logical(c_bool), optional :: type_rad_kick  ! 0D_NOT_logical
  logical, target :: f_type_rad_kick
  logical, pointer :: f_type_rad_kick_ptr
  logical(c_bool), optional :: type_internal  ! 0D_NOT_logical
  logical, target :: f_type_internal
  logical, pointer :: f_type_internal_ptr
  type(c_ptr), intent(in), value :: lines
  type(character_container_alloc), pointer :: f_lines
  character(200), allocatable :: f_lines_local(:)
  integer(c_int) :: n_lines  ! 0D_NOT_integer
  call c_f_pointer(ele, f_ele)
  call opt_logical_in(type_zero_attrib, f_type_zero_attrib, f_type_zero_attrib_ptr)
  call opt_logical_in(type_taylor, f_type_taylor, f_type_taylor_ptr)
  call opt_logical_in(type_wake, f_type_wake, f_type_wake_ptr)
  call opt_logical_in(type_floor_coords, f_type_floor_coords, f_type_floor_coords_ptr)
  call opt_logical_in(type_wall, f_type_wall, f_type_wall_ptr)
  call opt_logical_in(type_rad_kick, f_type_rad_kick, f_type_rad_kick_ptr)
  call opt_logical_in(type_internal, f_type_internal, f_type_internal_ptr)
  nullify(f_lines)
  if (c_associated(lines))   call c_f_pointer(lines, f_lines)
  call type_ele(f_ele, f_type_zero_attrib_ptr, type_mat6, f_type_taylor_ptr, twiss_out, &
      type_control, f_type_wake_ptr, f_type_floor_coords_ptr, type_field, f_type_wall_ptr, &
      f_type_rad_kick_ptr, f_type_internal_ptr, f_lines_local, n_lines)

  !! copy allocatable character result into container
  if (associated(f_lines)) then
    if (allocated(f_lines_local)) then
      if (allocated(f_lines%data)) deallocate(f_lines%data)
      allocate(f_lines%data, source=f_lines_local)
    endif
  endif
end subroutine
subroutine fortran_type_end_stuff (li, nl, lines, n_lines) bind(c)

  type(c_ptr), intent(in), value :: li
  type(character_container_alloc), pointer :: f_li
  character(200), allocatable :: f_li_local(:)
  integer(c_int) :: nl  ! 0D_NOT_integer
  type(c_ptr), intent(in), value :: lines
  type(character_container_alloc), pointer :: f_lines
  character(200), allocatable :: f_lines_local(:)
  integer(c_int), optional :: n_lines  ! 0D_NOT_integer
  nullify(f_li)
  if (c_associated(li))   call c_f_pointer(li, f_li)
  nullify(f_lines)
  if (c_associated(lines))   call c_f_pointer(lines, f_lines)
  call type_end_stuff(f_li_local, nl, f_lines_local, n_lines)

  !! copy allocatable character result into container
  if (associated(f_li)) then
    if (allocated(f_li_local)) then
      if (allocated(f_li%data)) deallocate(f_li%data)
      allocate(f_li%data, source=f_li_local)
    endif
  endif
  !! copy allocatable character result into container
  if (associated(f_lines)) then
    if (allocated(f_lines_local)) then
      if (allocated(f_lines%data)) deallocate(f_lines%data)
      allocate(f_lines%data, source=f_lines_local)
    endif
  endif
end subroutine
subroutine fortran_type_expression_tree (tree, indent) bind(c)

  use bmad_struct, only: expression_tree_struct
  type(c_ptr), value :: tree  ! 0D_NOT_type
  type(expression_tree_struct), pointer :: f_tree
  integer(c_int), optional :: indent  ! 0D_NOT_integer
  call c_f_pointer(tree, f_tree)
  call type_expression_tree(f_tree, indent)

end subroutine
subroutine fortran_type_ptc_fibre (ptc_fibre, print_coords, lines, n_lines) bind(c)

  use definition, only: fibre
  type(c_ptr), value :: ptc_fibre  ! 0D_PTR_type
  type(fibre), pointer :: f_ptc_fibre
  logical(c_bool), optional :: print_coords  ! 0D_NOT_logical
  logical, target :: f_print_coords
  logical, pointer :: f_print_coords_ptr
  type(c_ptr), intent(in), value :: lines
  type(character_container_alloc), pointer :: f_lines
  character(200), allocatable :: f_lines_local(:)
  integer(c_int) :: n_lines  ! 0D_NOT_integer
  ! in: f_ptc_fibre 0D_PTR_type
  if (.not. c_associated(ptc_fibre)) return
  call c_f_pointer(ptc_fibre, f_ptc_fibre)
  call opt_logical_in(print_coords, f_print_coords, f_print_coords_ptr)
  nullify(f_lines)
  if (c_associated(lines))   call c_f_pointer(lines, f_lines)
  call type_ptc_fibre(f_ptc_fibre, f_print_coords_ptr, f_lines_local, n_lines)

  !! copy allocatable character result into container
  if (associated(f_lines)) then
    if (allocated(f_lines_local)) then
      if (allocated(f_lines%data)) deallocate(f_lines%data)
      allocate(f_lines%data, source=f_lines_local)
    endif
  endif
end subroutine
subroutine fortran_type_ptc_layout (lay) bind(c)

  use definition, only: layout
  type(c_ptr), value :: lay  ! 0D_NOT_type
  type(layout), pointer :: f_lay
  call c_f_pointer(lay, f_lay)
  call type_ptc_layout(f_lay)

end subroutine
subroutine fortran_type_taylors (bmad_taylor, max_order, lines, n_lines, file_id, out_style, &
    clean, out_var_suffix, append) bind(c)

  use bmad_struct, only: taylor_struct
  type(array_descriptor_t), intent(in) :: bmad_taylor
  type(taylor_struct), pointer :: f_bmad_taylor(:)
  type(taylor_struct), pointer :: f_bmad_taylor_ptr(:)
  integer(c_int), optional :: max_order  ! 0D_NOT_integer
  type(c_ptr), intent(in), value :: lines
  type(character_container_alloc), pointer :: f_lines
  character(200), allocatable :: f_lines_local(:)
  integer(c_int), optional :: n_lines  ! 0D_NOT_integer
  integer(c_int), optional :: file_id  ! 0D_NOT_integer
  character(kind=c_char), optional :: out_style(*)
  character(len=4096), target :: f_out_style
  character(len=4096), pointer :: f_out_style_call_ptr
  logical(c_bool), optional :: clean  ! 0D_NOT_logical
  logical, target :: f_clean
  logical, pointer :: f_clean_ptr
  character(kind=c_char), optional :: out_var_suffix(*)
  character(len=4096), target :: f_out_var_suffix
  character(len=4096), pointer :: f_out_var_suffix_call_ptr
  logical(c_bool), optional :: append  ! 0D_NOT_logical
  logical, target :: f_append
  logical, pointer :: f_append_ptr
  !! type array (1D_NOT_type)
  if (c_associated(bmad_taylor%data_ptr)) then
    call c_f_pointer(bmad_taylor%data_ptr, f_bmad_taylor_ptr, [bmad_taylor%dims(1)])
    f_bmad_taylor => f_bmad_taylor_ptr
  else
    f_bmad_taylor => null()
  endif
  nullify(f_lines)
  if (c_associated(lines))   call c_f_pointer(lines, f_lines)
  call opt_str_in(out_style, f_out_style, f_out_style_call_ptr, .true.)
  call opt_logical_in(clean, f_clean, f_clean_ptr)
  call opt_str_in(out_var_suffix, f_out_var_suffix, f_out_var_suffix_call_ptr, .true.)
  call opt_logical_in(append, f_append, f_append_ptr)
  call type_taylors(f_bmad_taylor, max_order, f_lines_local, n_lines, file_id, &
      f_out_style_call_ptr, f_clean_ptr, f_out_var_suffix_call_ptr, f_append_ptr)

  !! copy allocatable character result into container
  if (associated(f_lines)) then
    if (allocated(f_lines_local)) then
      if (allocated(f_lines%data)) deallocate(f_lines%data)
      allocate(f_lines%data, source=f_lines_local)
    endif
  endif
end subroutine
subroutine fortran_type_twiss (ele, frequency_units, compact_format, lines, n_lines) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  integer(c_int), optional :: frequency_units  ! 0D_NOT_integer
  logical(c_bool), optional :: compact_format  ! 0D_NOT_logical
  logical, target :: f_compact_format
  logical, pointer :: f_compact_format_ptr
  type(c_ptr), intent(in), value :: lines
  type(character_container_alloc), pointer :: f_lines
  character(200), allocatable :: f_lines_local(:)
  integer(c_int) :: n_lines  ! 0D_NOT_integer
  call c_f_pointer(ele, f_ele)
  call opt_logical_in(compact_format, f_compact_format, f_compact_format_ptr)
  nullify(f_lines)
  if (c_associated(lines))   call c_f_pointer(lines, f_lines)
  if (associated(f_lines)) then
    if (allocated(f_lines%data)) then
      allocate(f_lines_local, mold=f_lines%data)
      f_lines_local = f_lines%data
    endif
  endif
  call type_twiss(f_ele, frequency_units, f_compact_format_ptr, f_lines_local, n_lines)

  !! copy allocatable character result into container
  if (associated(f_lines)) then
    if (allocated(f_lines_local)) then
      if (allocated(f_lines%data)) deallocate(f_lines%data)
      allocate(f_lines%data, source=f_lines_local)
    endif
  endif
end subroutine
subroutine fortran_update_ele_from_fibre (ele) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  call c_f_pointer(ele, f_ele)
  call update_ele_from_fibre(f_ele)

end subroutine
subroutine fortran_update_fibre_from_ele (ele, survey_needed) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  logical(c_bool) :: survey_needed  ! 0D_NOT_logical
  logical :: f_survey_needed
  call c_f_pointer(ele, f_ele)
  call update_fibre_from_ele(f_ele, f_survey_needed)

  survey_needed = f_survey_needed
end subroutine
subroutine fortran_update_floor_angles (floor, floor0) bind(c)

  use bmad_struct, only: floor_position_struct
  type(c_ptr), value :: floor  ! 0D_NOT_type
  type(floor_position_struct), pointer :: f_floor
  type(c_ptr), value :: floor0  ! 0D_NOT_type
  type(floor_position_struct), pointer :: f_floor0
  call c_f_pointer(floor, f_floor)
  nullify(f_floor0)
  if (c_associated(floor0))   call c_f_pointer(floor0, f_floor0)
  call update_floor_angles(f_floor, f_floor0)

end subroutine
subroutine fortran_valid_field_calc (ele, field_calc, is_valid) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  integer(c_int) :: field_calc  ! 0D_NOT_integer
  logical(c_bool) :: is_valid  ! 0D_NOT_logical
  call c_f_pointer(ele, f_ele)
  is_valid = valid_field_calc(f_ele, field_calc)

end subroutine
subroutine fortran_valid_fringe_type (ele, fringe_type, is_valid) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  integer(c_int) :: fringe_type  ! 0D_NOT_integer
  logical(c_bool) :: is_valid  ! 0D_NOT_logical
  call c_f_pointer(ele, f_ele)
  is_valid = valid_fringe_type(f_ele, fringe_type)

end subroutine
subroutine fortran_valid_mat6_calc_method (ele, species, mat6_calc_method, is_valid) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  integer(c_int) :: species  ! 0D_NOT_integer
  integer(c_int) :: mat6_calc_method  ! 0D_NOT_integer
  logical(c_bool) :: is_valid  ! 0D_NOT_logical
  call c_f_pointer(ele, f_ele)
  is_valid = valid_mat6_calc_method(f_ele, species, mat6_calc_method)

end subroutine
subroutine fortran_valid_spin_tracking_method (ele, spin_tracking_method, is_valid) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  integer(c_int) :: spin_tracking_method  ! 0D_NOT_integer
  logical(c_bool) :: is_valid  ! 0D_NOT_logical
  call c_f_pointer(ele, f_ele)
  is_valid = valid_spin_tracking_method(f_ele, spin_tracking_method)

end subroutine
subroutine fortran_valid_tracking_method (ele, species, tracking_method, is_valid) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  integer(c_int) :: species  ! 0D_NOT_integer
  integer(c_int) :: tracking_method  ! 0D_NOT_integer
  logical(c_bool) :: is_valid  ! 0D_NOT_logical
  call c_f_pointer(ele, f_ele)
  is_valid = valid_tracking_method(f_ele, species, tracking_method)

end subroutine
subroutine fortran_value_of_attribute (ele, attrib_name, err_flag, err_print_flag, err_value, &
    value) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  character(kind=c_char) :: attrib_name(*)
  character(len=4096), target :: f_attrib_name
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  logical(c_bool), optional :: err_print_flag  ! 0D_NOT_logical
  logical, target :: f_err_print_flag
  logical, pointer :: f_err_print_flag_ptr
  real(c_double), optional :: err_value  ! 0D_NOT_real
  real(c_double) :: value  ! 0D_NOT_real
  call c_f_pointer(ele, f_ele)
  call to_f_str(attrib_name, f_attrib_name)
  call opt_logical_in(err_print_flag, f_err_print_flag, f_err_print_flag_ptr)
  value = value_of_attribute(f_ele, f_attrib_name, f_err_flag, f_err_print_flag_ptr, err_value)

  err_flag = f_err_flag
end subroutine
subroutine fortran_value_to_line (line, value, str, typ, ignore_if_zero, use_comma) bind(c)

  character(kind=c_char) :: line(*)
  character(len=4096), target :: f_line
  real(c_double) :: value  ! 0D_NOT_real
  character(kind=c_char) :: str(*)
  character(len=4096), target :: f_str
  character(kind=c_char) :: typ(*)
  character(len=4096), target :: f_typ
  logical(c_bool), optional :: ignore_if_zero  ! 0D_NOT_logical
  logical, target :: f_ignore_if_zero
  logical, pointer :: f_ignore_if_zero_ptr
  logical(c_bool), optional :: use_comma  ! 0D_NOT_logical
  logical, target :: f_use_comma
  logical, pointer :: f_use_comma_ptr
  call to_f_str(line, f_line)
  call to_f_str(str, f_str)
  call to_f_str(typ, f_typ)
  call opt_logical_in(ignore_if_zero, f_ignore_if_zero, f_ignore_if_zero_ptr)
  call opt_logical_in(use_comma, f_use_comma, f_use_comma_ptr)
  call value_to_line(f_line, value, f_str, f_typ, f_ignore_if_zero_ptr, f_use_comma_ptr)

end subroutine
subroutine fortran_vec_to_polar (vec, phase, polar) bind(c)

  use bmad_struct, only: spin_polar_struct
  type(array_descriptor_t), intent(in) :: vec
  real(rp) :: f_vec(3)
  real(c_double), pointer :: f_vec_ptr(:)
  real(c_double), optional :: phase  ! 0D_NOT_real
  type(c_ptr), value :: polar  ! 0D_NOT_type
  type(spin_polar_struct), pointer :: f_polar
  !! general array (1D_NOT_real) in
  if (c_associated(vec%data_ptr)) then
    call c_f_pointer(vec%data_ptr, f_vec_ptr, [vec%dims(1)])
    f_vec = f_vec_ptr(:)
  else
    f_vec_ptr => null()
  endif
  call c_f_pointer(polar, f_polar)
  f_polar = vec_to_polar(f_vec, phase)

end subroutine
subroutine fortran_vec_to_spinor (vec, phase, spinor) bind(c)

  type(array_descriptor_t), intent(in) :: vec
  real(rp) :: f_vec(3)
  real(c_double), pointer :: f_vec_ptr(:)
  real(c_double), optional :: phase  ! 0D_NOT_real
  type(array_descriptor_t), intent(in) :: spinor
  complex(rp) :: f_spinor(2)
  complex(c_double_complex), pointer :: f_spinor_ptr(:)
  !! general array (1D_NOT_real) in
  if (c_associated(vec%data_ptr)) then
    call c_f_pointer(vec%data_ptr, f_vec_ptr, [vec%dims(1)])
    f_vec = f_vec_ptr(:)
  else
    f_vec_ptr => null()
  endif
  !! general array (1D_NOT_complex) out
  if (c_associated(spinor%data_ptr)) then
    call c_f_pointer(spinor%data_ptr, f_spinor_ptr, [spinor%dims(1)])
    ! output-only
  else
    f_spinor_ptr => null()
  endif
  f_spinor = vec_to_spinor(f_vec, phase)

  ! out: f_spinor 1D_NOT_complex
  if (c_associated(spinor%data_ptr)) then
    call c_f_pointer(spinor%data_ptr, f_spinor_ptr, [spinor%dims(1)])
    f_spinor_ptr = f_spinor(:)
  endif
end subroutine
subroutine fortran_verify_valid_name (name, ix_name, pure_name, include_wild, is_valid) bind(c)

  character(kind=c_char) :: name(*)
  character(len=4096), target :: f_name
  integer(c_int) :: ix_name  ! 0D_NOT_integer
  logical(c_bool), optional :: pure_name  ! 0D_NOT_logical
  logical, target :: f_pure_name
  logical, pointer :: f_pure_name_ptr
  logical(c_bool), optional :: include_wild  ! 0D_NOT_logical
  logical, target :: f_include_wild
  logical, pointer :: f_include_wild_ptr
  logical(c_bool) :: is_valid  ! 0D_NOT_logical
  call to_f_str(name, f_name)
  call opt_logical_in(pure_name, f_pure_name, f_pure_name_ptr)
  call opt_logical_in(include_wild, f_include_wild, f_include_wild_ptr)
  is_valid = verify_valid_name(f_name, ix_name, f_pure_name_ptr, f_include_wild_ptr)

end subroutine
subroutine fortran_vert_angle_func (integ_prob, status, d_angle) bind(c)

  real(c_double) :: integ_prob  ! 0D_NOT_real
  integer(c_int) :: status  ! 0D_NOT_integer
  real(c_double) :: d_angle  ! 0D_NOT_real
  d_angle = vert_angle_func(integ_prob, status)

end subroutine
subroutine fortran_w_mat_for_bend_angle (angle, ref_tilt, r_vec, w_mat) bind(c)

  real(c_double) :: angle  ! 0D_NOT_real
  real(c_double) :: ref_tilt  ! 0D_NOT_real
  type(array_descriptor_t), intent(in) :: r_vec
  real(rp) :: f_r_vec(3)
  real(c_double), pointer :: f_r_vec_ptr(:)
  type(array_descriptor_t), intent(in) :: w_mat
  real(rp) :: f_w_mat(3,3)
  real(c_double), pointer :: f_w_mat_ptr(:)
  !! general array (1D_NOT_real) inout
  if (c_associated(r_vec%data_ptr)) then
    call c_f_pointer(r_vec%data_ptr, f_r_vec_ptr, [r_vec%dims(1)])
    f_r_vec = f_r_vec_ptr(:)
  else
    f_r_vec_ptr => null()
  endif
  !! general array (2D_NOT_real) out
  if (c_associated(w_mat%data_ptr)) then
    call c_f_pointer(w_mat%data_ptr, f_w_mat_ptr, [product(w_mat%dims(1:w_mat%rank))])
    ! output-only
  else
    f_w_mat_ptr => null()
  endif
  f_w_mat = w_mat_for_bend_angle(angle, ref_tilt, f_r_vec)

  ! out: f_w_mat 2D_NOT_real
  if (c_associated(w_mat%data_ptr)) f_w_mat_ptr = mat2vec(f_w_mat, product(w_mat%dims(1:w_mat%rank)))
end subroutine
subroutine fortran_w_mat_for_tilt (tilt, return_inverse, w_mat) bind(c)

  real(c_double) :: tilt  ! 0D_NOT_real
  logical(c_bool), optional :: return_inverse  ! 0D_NOT_logical
  logical, target :: f_return_inverse
  logical, pointer :: f_return_inverse_ptr
  type(array_descriptor_t), intent(in) :: w_mat
  real(rp) :: f_w_mat(3,3)
  real(c_double), pointer :: f_w_mat_ptr(:)
  call opt_logical_in(return_inverse, f_return_inverse, f_return_inverse_ptr)
  !! general array (2D_NOT_real) out
  if (c_associated(w_mat%data_ptr)) then
    call c_f_pointer(w_mat%data_ptr, f_w_mat_ptr, [product(w_mat%dims(1:w_mat%rank))])
    ! output-only
  else
    f_w_mat_ptr => null()
  endif
  f_w_mat = w_mat_for_tilt(tilt, f_return_inverse_ptr)

  ! out: f_w_mat 2D_NOT_real
  if (c_associated(w_mat%data_ptr)) f_w_mat_ptr = mat2vec(f_w_mat, product(w_mat%dims(1:w_mat%rank)))
end subroutine
subroutine fortran_w_mat_for_x_pitch (x_pitch, return_inverse, w_mat) bind(c)

  real(c_double) :: x_pitch  ! 0D_NOT_real
  logical(c_bool), optional :: return_inverse  ! 0D_NOT_logical
  logical, target :: f_return_inverse
  logical, pointer :: f_return_inverse_ptr
  type(array_descriptor_t), intent(in) :: w_mat
  real(rp) :: f_w_mat(3,3)
  real(c_double), pointer :: f_w_mat_ptr(:)
  call opt_logical_in(return_inverse, f_return_inverse, f_return_inverse_ptr)
  !! general array (2D_NOT_real) out
  if (c_associated(w_mat%data_ptr)) then
    call c_f_pointer(w_mat%data_ptr, f_w_mat_ptr, [product(w_mat%dims(1:w_mat%rank))])
    ! output-only
  else
    f_w_mat_ptr => null()
  endif
  f_w_mat = w_mat_for_x_pitch(x_pitch, f_return_inverse_ptr)

  ! out: f_w_mat 2D_NOT_real
  if (c_associated(w_mat%data_ptr)) f_w_mat_ptr = mat2vec(f_w_mat, product(w_mat%dims(1:w_mat%rank)))
end subroutine
subroutine fortran_w_mat_for_y_pitch (y_pitch, return_inverse, w_mat) bind(c)

  real(c_double) :: y_pitch  ! 0D_NOT_real
  logical(c_bool), optional :: return_inverse  ! 0D_NOT_logical
  logical, target :: f_return_inverse
  logical, pointer :: f_return_inverse_ptr
  type(array_descriptor_t), intent(in) :: w_mat
  real(rp) :: f_w_mat(3,3)
  real(c_double), pointer :: f_w_mat_ptr(:)
  call opt_logical_in(return_inverse, f_return_inverse, f_return_inverse_ptr)
  !! general array (2D_NOT_real) out
  if (c_associated(w_mat%data_ptr)) then
    call c_f_pointer(w_mat%data_ptr, f_w_mat_ptr, [product(w_mat%dims(1:w_mat%rank))])
    ! output-only
  else
    f_w_mat_ptr => null()
  endif
  f_w_mat = w_mat_for_y_pitch(y_pitch, f_return_inverse_ptr)

  ! out: f_w_mat 2D_NOT_real
  if (c_associated(w_mat%data_ptr)) f_w_mat_ptr = mat2vec(f_w_mat, product(w_mat%dims(1:w_mat%rank)))
end subroutine
subroutine fortran_wall3d_d_radius (position, ele, ix_wall, perp, ix_section, no_wall_here, &
    origin, radius_wall, err_flag, d_radius) bind(c)

  use bmad_struct, only: ele_struct
  type(array_descriptor_t), intent(in) :: position
  real(rp), pointer :: f_position(:)
  real(c_double), pointer :: f_position_ptr(:)
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  integer(c_int), optional :: ix_wall  ! 0D_NOT_integer
  type(array_descriptor_t), intent(in) :: perp
  real(rp) :: f_perp(3)
  real(c_double), pointer :: f_perp_ptr(:)
  integer(c_int) :: ix_section  ! 0D_NOT_integer
  logical(c_bool) :: no_wall_here  ! 0D_NOT_logical
  logical :: f_no_wall_here
  type(array_descriptor_t), intent(in) :: origin
  real(rp) :: f_origin(3)
  real(c_double), pointer :: f_origin_ptr(:)
  real(c_double) :: radius_wall  ! 0D_NOT_real
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  real(c_double) :: d_radius  ! 0D_NOT_real
  !! general array (1D_NOT_real) in
  if (c_associated(position%data_ptr)) then
    call c_f_pointer(position%data_ptr, f_position_ptr, [position%dims(1)])
    f_position => f_position_ptr
  else
    f_position => null()
  endif
  call c_f_pointer(ele, f_ele)
  !! general array (1D_NOT_real) out
  if (c_associated(perp%data_ptr)) then
    call c_f_pointer(perp%data_ptr, f_perp_ptr, [perp%dims(1)])
    ! output-only
  else
    f_perp_ptr => null()
  endif
  !! general array (1D_NOT_real) out
  if (c_associated(origin%data_ptr)) then
    call c_f_pointer(origin%data_ptr, f_origin_ptr, [origin%dims(1)])
    ! output-only
  else
    f_origin_ptr => null()
  endif
  d_radius = wall3d_d_radius(f_position, f_ele, ix_wall, f_perp, ix_section, f_no_wall_here, &
      f_origin, radius_wall, f_err_flag)

  ! out: f_perp 1D_NOT_real
  if (c_associated(perp%data_ptr)) then
    call c_f_pointer(perp%data_ptr, f_perp_ptr, [perp%dims(1)])
    f_perp_ptr = f_perp(:)
  endif
  no_wall_here = f_no_wall_here
  ! out: f_origin 1D_NOT_real
  if (c_associated(origin%data_ptr)) then
    call c_f_pointer(origin%data_ptr, f_origin_ptr, [origin%dims(1)])
    f_origin_ptr = f_origin(:)
  endif
  err_flag = f_err_flag
end subroutine
subroutine fortran_wall3d_initializer (wall3d, err) bind(c)

  use bmad_struct, only: wall3d_struct
  type(c_ptr), value :: wall3d  ! 0D_NOT_type
  type(wall3d_struct), pointer :: f_wall3d
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  call c_f_pointer(wall3d, f_wall3d)
  call wall3d_initializer(f_wall3d, f_err)

  err = f_err
end subroutine
subroutine fortran_wall3d_section_index (s, wall3d, ix0, ix) bind(c)

  use bmad_struct, only: wall3d_struct
  real(c_double) :: s  ! 0D_NOT_real
  type(c_ptr), value :: wall3d  ! 0D_NOT_type
  type(wall3d_struct), pointer :: f_wall3d
  integer(c_int), optional :: ix0  ! 0D_NOT_integer
  integer(c_int) :: ix  ! 0D_NOT_integer
  call c_f_pointer(wall3d, f_wall3d)
  ix = wall3d_section_index(s, f_wall3d, ix0)

end subroutine
subroutine fortran_wall3d_section_initializer (section, err) bind(c)

  use bmad_struct, only: wall3d_section_struct
  type(c_ptr), value :: section  ! 0D_NOT_type
  type(wall3d_section_struct), pointer :: f_section
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  call c_f_pointer(section, f_section)
  call wall3d_section_initializer(f_section, f_err)

  err = f_err
end subroutine
subroutine fortran_wall3d_to_position (orbit, ele, position) bind(c)

  use bmad_struct, only: coord_struct, ele_struct
  type(c_ptr), value :: orbit  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(array_descriptor_t), intent(in) :: position
  real(rp) :: f_position(6)
  real(c_double), pointer :: f_position_ptr(:)
  call c_f_pointer(orbit, f_orbit)
  call c_f_pointer(ele, f_ele)
  !! general array (1D_NOT_real) out
  if (c_associated(position%data_ptr)) then
    call c_f_pointer(position%data_ptr, f_position_ptr, [position%dims(1)])
    ! output-only
  else
    f_position_ptr => null()
  endif
  f_position = wall3d_to_position(f_orbit, f_ele)

  ! out: f_position 1D_NOT_real
  if (c_associated(position%data_ptr)) then
    call c_f_pointer(position%data_ptr, f_position_ptr, [position%dims(1)])
    f_position_ptr = f_position(:)
  endif
end subroutine
subroutine fortran_word_to_value (word, lat, value, err_flag, ele) bind(c)

  use bmad_struct, only: ele_struct, lat_struct
  character(kind=c_char) :: word(*)
  character(len=4096), target :: f_word
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  real(c_double) :: value  ! 0D_NOT_real
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  call to_f_str(word, f_word)
  call c_f_pointer(lat, f_lat)
  f_err_flag = err_flag
  nullify(f_ele)
  if (c_associated(ele))   call c_f_pointer(ele, f_ele)
  call word_to_value(f_word, f_lat, value, f_err_flag, f_ele)

end subroutine
subroutine fortran_write_ascii_beam_file (file_name, beam, new_file, alive_only) bind(c)

  use bmad_struct, only: beam_struct
  character(kind=c_char) :: file_name(*)
  character(len=4096), target :: f_file_name
  type(c_ptr), value :: beam  ! 0D_NOT_type
  type(beam_struct), pointer :: f_beam
  logical(c_bool), optional :: new_file  ! 0D_NOT_logical
  logical, target :: f_new_file
  logical, pointer :: f_new_file_ptr
  logical(c_bool), optional :: alive_only  ! 0D_NOT_logical
  logical, target :: f_alive_only
  logical, pointer :: f_alive_only_ptr
  call to_f_str(file_name, f_file_name)
  call c_f_pointer(beam, f_beam)
  call opt_logical_in(new_file, f_new_file, f_new_file_ptr)
  call opt_logical_in(alive_only, f_alive_only, f_alive_only_ptr)
  call write_ascii_beam_file(f_file_name, f_beam, f_new_file_ptr, f_alive_only_ptr)

end subroutine
subroutine fortran_write_astra_bend (iu, strength, id, d1, d2, d3, d4) bind(c)

  integer(c_int) :: iu  ! 0D_NOT_integer
  real(c_double) :: strength  ! 0D_NOT_real
  integer(c_int) :: id  ! 0D_NOT_integer
  type(array_descriptor_t), intent(in) :: d1
  real(rp) :: f_d1(2)
  real(c_double), pointer :: f_d1_ptr(:)
  type(array_descriptor_t), intent(in) :: d2
  real(rp) :: f_d2(2)
  real(c_double), pointer :: f_d2_ptr(:)
  type(array_descriptor_t), intent(in) :: d3
  real(rp) :: f_d3(2)
  real(c_double), pointer :: f_d3_ptr(:)
  type(array_descriptor_t), intent(in) :: d4
  real(rp) :: f_d4(2)
  real(c_double), pointer :: f_d4_ptr(:)
  !! general array (1D_NOT_real) inout
  if (c_associated(d1%data_ptr)) then
    call c_f_pointer(d1%data_ptr, f_d1_ptr, [d1%dims(1)])
    f_d1 = f_d1_ptr(:)
  else
    f_d1_ptr => null()
  endif
  !! general array (1D_NOT_real) inout
  if (c_associated(d2%data_ptr)) then
    call c_f_pointer(d2%data_ptr, f_d2_ptr, [d2%dims(1)])
    f_d2 = f_d2_ptr(:)
  else
    f_d2_ptr => null()
  endif
  !! general array (1D_NOT_real) inout
  if (c_associated(d3%data_ptr)) then
    call c_f_pointer(d3%data_ptr, f_d3_ptr, [d3%dims(1)])
    f_d3 = f_d3_ptr(:)
  else
    f_d3_ptr => null()
  endif
  !! general array (1D_NOT_real) inout
  if (c_associated(d4%data_ptr)) then
    call c_f_pointer(d4%data_ptr, f_d4_ptr, [d4%dims(1)])
    f_d4 = f_d4_ptr(:)
  else
    f_d4_ptr => null()
  endif
  call write_astra_bend(iu, strength, id, f_d1, f_d2, f_d3, f_d4)

end subroutine
subroutine fortran_write_astra_ele (iu, ele, id, fieldgrid_names, dimensions) bind(c)

  use bmad_struct, only: ele_struct
  use sim_utils_struct, only: str_index_struct
  integer(c_int) :: iu  ! 0D_NOT_integer
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  integer(c_int) :: id  ! 0D_NOT_integer
  type(c_ptr), value :: fieldgrid_names  ! 0D_NOT_type
  type(str_index_struct), pointer :: f_fieldgrid_names
  integer(c_int), optional :: dimensions  ! 0D_NOT_integer
  call c_f_pointer(ele, f_ele)
  nullify(f_fieldgrid_names)
  if (c_associated(fieldgrid_names))   call c_f_pointer(fieldgrid_names, f_fieldgrid_names)
  call write_astra_ele(iu, f_ele, id, f_fieldgrid_names, dimensions)

end subroutine
subroutine fortran_write_astra_field_grid_file (astra_file_unit, ele, maxfield, dz, err) &
    bind(c)

  use bmad_struct, only: ele_struct
  integer(c_int) :: astra_file_unit  ! 0D_NOT_integer
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  real(c_double) :: maxfield  ! 0D_NOT_real
  real(c_double), optional :: dz  ! 0D_NOT_real
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  call c_f_pointer(ele, f_ele)
  call write_astra_field_grid_file(astra_file_unit, f_ele, maxfield, dz, f_err)

  err = f_err
end subroutine
subroutine fortran_write_astra_field_grid_file_3d (base_filename, ele, maxfield, dz, err) &
    bind(c)

  use bmad_struct, only: ele_struct
  character(kind=c_char) :: base_filename(*)
  character(len=4096), target :: f_base_filename
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  real(c_double) :: maxfield  ! 0D_NOT_real
  real(c_double), optional :: dz  ! 0D_NOT_real
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  call to_f_str(base_filename, f_base_filename)
  call c_f_pointer(ele, f_ele)
  call write_astra_field_grid_file_3d(f_base_filename, f_ele, maxfield, dz, f_err)

  err = f_err
end subroutine
subroutine fortran_write_astra_lattice_file (astra_file_unit, lat, astra_lattice_param, err) &
    bind(c)

  use bmad_struct, only: lat_struct
  use astra_interface_mod, only: astra_lattice_param_struct
  integer(c_int) :: astra_file_unit  ! 0D_NOT_integer
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  type(c_ptr), value :: astra_lattice_param  ! 0D_NOT_type
  type(astra_lattice_param_struct), pointer :: f_astra_lattice_param
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  call c_f_pointer(lat, f_lat)
  call c_f_pointer(astra_lattice_param, f_astra_lattice_param)
  call write_astra_lattice_file(astra_file_unit, f_lat, f_astra_lattice_param, f_err)

  err = f_err
end subroutine
subroutine fortran_write_beam_file (file_name, beam, new_file, file_format, lat, alive_only, &
    as_patches) bind(c)

  use bmad_struct, only: beam_struct, lat_struct
  character(kind=c_char) :: file_name(*)
  character(len=4096), target :: f_file_name
  type(c_ptr), value :: beam  ! 0D_NOT_type
  type(beam_struct), pointer :: f_beam
  logical(c_bool), optional :: new_file  ! 0D_NOT_logical
  logical, target :: f_new_file
  logical, pointer :: f_new_file_ptr
  integer(c_int), optional :: file_format  ! 0D_NOT_integer
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  logical(c_bool), optional :: alive_only  ! 0D_NOT_logical
  logical, target :: f_alive_only
  logical, pointer :: f_alive_only_ptr
  logical(c_bool), optional :: as_patches  ! 0D_NOT_logical
  logical, target :: f_as_patches
  logical, pointer :: f_as_patches_ptr
  call to_f_str(file_name, f_file_name)
  call c_f_pointer(beam, f_beam)
  call opt_logical_in(new_file, f_new_file, f_new_file_ptr)
  nullify(f_lat)
  if (c_associated(lat))   call c_f_pointer(lat, f_lat)
  call opt_logical_in(alive_only, f_alive_only, f_alive_only_ptr)
  call opt_logical_in(as_patches, f_as_patches, f_as_patches_ptr)
  call write_beam_file(f_file_name, f_beam, f_new_file_ptr, file_format, f_lat, &
      f_alive_only_ptr, f_as_patches_ptr)

end subroutine
subroutine fortran_write_beam_floor_positions (file_name, beam, ele, new_file) bind(c)

  use bmad_struct, only: beam_struct, ele_struct
  character(kind=c_char) :: file_name(*)
  character(len=4096), target :: f_file_name
  type(c_ptr), value :: beam  ! 0D_NOT_type
  type(beam_struct), pointer :: f_beam
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  logical(c_bool), optional :: new_file  ! 0D_NOT_logical
  logical, target :: f_new_file
  logical, pointer :: f_new_file_ptr
  call to_f_str(file_name, f_file_name)
  call c_f_pointer(beam, f_beam)
  call c_f_pointer(ele, f_ele)
  call opt_logical_in(new_file, f_new_file, f_new_file_ptr)
  call write_beam_floor_positions(f_file_name, f_beam, f_ele, f_new_file_ptr)

end subroutine
subroutine fortran_write_binary_cartesian_map (file_name, ele, cart_map, err_flag) bind(c)

  use bmad_struct, only: cartesian_map_struct, ele_struct
  character(kind=c_char) :: file_name(*)
  character(len=4096), target :: f_file_name
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: cart_map  ! 0D_NOT_type
  type(cartesian_map_struct), pointer :: f_cart_map
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call to_f_str(file_name, f_file_name)
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(cart_map, f_cart_map)
  call write_binary_cartesian_map(f_file_name, f_ele, f_cart_map, f_err_flag)

  err_flag = f_err_flag
end subroutine
subroutine fortran_write_binary_cylindrical_map (file_name, ele, cl_map, err_flag) bind(c)

  use bmad_struct, only: cylindrical_map_struct, ele_struct
  character(kind=c_char) :: file_name(*)
  character(len=4096), target :: f_file_name
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: cl_map  ! 0D_NOT_type
  type(cylindrical_map_struct), pointer :: f_cl_map
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call to_f_str(file_name, f_file_name)
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(cl_map, f_cl_map)
  call write_binary_cylindrical_map(f_file_name, f_ele, f_cl_map, f_err_flag)

  err_flag = f_err_flag
end subroutine
subroutine fortran_write_binary_grid_field (file_name, ele, g_field, err_flag) bind(c)

  use bmad_struct, only: ele_struct, grid_field_struct
  character(kind=c_char) :: file_name(*)
  character(len=4096), target :: f_file_name
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: g_field  ! 0D_NOT_type
  type(grid_field_struct), pointer :: f_g_field
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call to_f_str(file_name, f_file_name)
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(g_field, f_g_field)
  call write_binary_grid_field(f_file_name, f_ele, f_g_field, f_err_flag)

  err_flag = f_err_flag
end subroutine
subroutine fortran_write_blender_ele (iu, ele, old_format) bind(c)

  use bmad_struct, only: ele_struct
  integer(c_int) :: iu  ! 0D_NOT_integer
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  logical(c_bool), optional :: old_format  ! 0D_NOT_logical
  logical, target :: f_old_format
  logical, pointer :: f_old_format_ptr
  call c_f_pointer(ele, f_ele)
  call opt_logical_in(old_format, f_old_format, f_old_format_ptr)
  call write_blender_ele(iu, f_ele, f_old_format_ptr)

end subroutine
subroutine fortran_write_blender_lat_layout (file_name, lat) bind(c)

  use bmad_struct, only: lat_struct
  character(kind=c_char) :: file_name(*)
  character(len=4096), target :: f_file_name
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  call to_f_str(file_name, f_file_name)
  call c_f_pointer(lat, f_lat)
  call write_blender_lat_layout(f_file_name, f_lat)

end subroutine
subroutine fortran_write_bmad_lattice_file (bmad_file, lat, err, output_form, orbit0) bind(c)

  use bmad_struct, only: coord_struct, lat_struct
  character(kind=c_char) :: bmad_file(*)
  character(len=4096), target :: f_bmad_file
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  integer(c_int), optional :: output_form  ! 0D_NOT_integer
  type(c_ptr), value :: orbit0  ! 0D_NOT_type
  type(coord_struct), pointer :: f_orbit0
  call to_f_str(bmad_file, f_bmad_file)
  call c_f_pointer(lat, f_lat)
  nullify(f_orbit0)
  if (c_associated(orbit0))   call c_f_pointer(orbit0, f_orbit0)
  call write_bmad_lattice_file(f_bmad_file, f_lat, f_err, output_form, f_orbit0)

  err = f_err
end subroutine
subroutine fortran_write_digested_bmad_file (digested_name, lat, n_files, file_names, extra, &
    err_flag) bind(c)

  use bmad_struct, only: extra_parsing_info_struct, lat_struct
  character(kind=c_char) :: digested_name(*)
  character(len=4096), target :: f_digested_name
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  integer(c_int), optional :: n_files  ! 0D_NOT_integer
  type(c_ptr), intent(in), value :: file_names
  type(character_container_alloc), pointer :: f_file_names
  character(200), allocatable :: f_file_names_local(:)
  type(c_ptr), value :: extra  ! 0D_NOT_type
  type(extra_parsing_info_struct), pointer :: f_extra
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call to_f_str(digested_name, f_digested_name)
  call c_f_pointer(lat, f_lat)
  nullify(f_file_names)
  if (c_associated(file_names))   call c_f_pointer(file_names, f_file_names)
  if (associated(f_file_names)) then
    if (allocated(f_file_names%data)) then
      allocate(f_file_names_local, mold=f_file_names%data)
      f_file_names_local = f_file_names%data
    endif
  endif
  nullify(f_extra)
  if (c_associated(extra))   call c_f_pointer(extra, f_extra)
  call write_digested_bmad_file(f_digested_name, f_lat, n_files, f_file_names_local, f_extra, &
      f_err_flag)

  !! copy allocatable character result into container
  if (associated(f_file_names)) then
    if (allocated(f_file_names_local)) then
      if (allocated(f_file_names%data)) deallocate(f_file_names%data)
      allocate(f_file_names%data, source=f_file_names_local)
    endif
  endif
  err_flag = f_err_flag
end subroutine
subroutine fortran_write_gpt_ele (iu, ele, name, fieldgrid_names, dimensions, only_phasing) &
    bind(c)

  use bmad_struct, only: ele_struct
  use sim_utils_struct, only: str_index_struct
  integer(c_int) :: iu  ! 0D_NOT_integer
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  character(kind=c_char) :: name(*)
  character(len=4096), target :: f_name
  type(c_ptr), value :: fieldgrid_names  ! 0D_NOT_type
  type(str_index_struct), pointer :: f_fieldgrid_names
  integer(c_int) :: dimensions  ! 0D_NOT_integer
  logical(c_bool), optional :: only_phasing  ! 0D_NOT_logical
  logical, target :: f_only_phasing
  logical, pointer :: f_only_phasing_ptr
  call c_f_pointer(ele, f_ele)
  call to_f_str(name, f_name)
  nullify(f_fieldgrid_names)
  if (c_associated(fieldgrid_names))   call c_f_pointer(fieldgrid_names, f_fieldgrid_names)
  call opt_logical_in(only_phasing, f_only_phasing, f_only_phasing_ptr)
  call write_gpt_ele(iu, f_ele, f_name, f_fieldgrid_names, dimensions, f_only_phasing_ptr)

end subroutine
subroutine fortran_write_gpt_field_grid_file_1d (gpt_file_unit, ele, maxfield, ref_time, dz, &
    err) bind(c)

  use bmad_struct, only: ele_struct
  integer(c_int) :: gpt_file_unit  ! 0D_NOT_integer
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  real(c_double) :: maxfield  ! 0D_NOT_real
  real(c_double) :: ref_time  ! 0D_NOT_real
  real(c_double), optional :: dz  ! 0D_NOT_real
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  call c_f_pointer(ele, f_ele)
  call write_gpt_field_grid_file_1d(gpt_file_unit, f_ele, maxfield, ref_time, dz, f_err)

  err = f_err
end subroutine
subroutine fortran_write_gpt_field_grid_file_2d (gpt_file_unit, ele, maxfield, ref_time, dr, &
    dz, r_max, err) bind(c)

  use bmad_struct, only: ele_struct
  integer(c_int) :: gpt_file_unit  ! 0D_NOT_integer
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  real(c_double) :: maxfield  ! 0D_NOT_real
  real(c_double) :: ref_time  ! 0D_NOT_real
  real(c_double), optional :: dr  ! 0D_NOT_real
  real(c_double), optional :: dz  ! 0D_NOT_real
  real(c_double), optional :: r_max  ! 0D_NOT_real
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  call c_f_pointer(ele, f_ele)
  call write_gpt_field_grid_file_2d(gpt_file_unit, f_ele, maxfield, ref_time, dr, dz, r_max, &
      f_err)

  err = f_err
end subroutine
subroutine fortran_write_gpt_field_grid_file_3d (base_filename, ele, maxfield, ref_time, dz, &
    err) bind(c)

  use bmad_struct, only: ele_struct
  character(kind=c_char) :: base_filename(*)
  character(len=4096), target :: f_base_filename
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  real(c_double) :: maxfield  ! 0D_NOT_real
  real(c_double) :: ref_time  ! 0D_NOT_real
  real(c_double), optional :: dz  ! 0D_NOT_real
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  call to_f_str(base_filename, f_base_filename)
  call c_f_pointer(ele, f_ele)
  call write_gpt_field_grid_file_3d(f_base_filename, f_ele, maxfield, ref_time, dz, f_err)

  err = f_err
end subroutine
subroutine fortran_write_gpt_lattice_file (lat, gpt_lat_param, err) bind(c)

  use bmad_struct, only: lat_struct
  use gpt_interface_mod, only: gpt_lat_param_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  type(c_ptr), value :: gpt_lat_param  ! 0D_NOT_type
  type(gpt_lat_param_struct), pointer :: f_gpt_lat_param
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  call c_f_pointer(lat, f_lat)
  call c_f_pointer(gpt_lat_param, f_gpt_lat_param)
  call write_gpt_lattice_file(f_lat, f_gpt_lat_param, f_err)

  err = f_err
end subroutine
subroutine fortran_write_lat_line (line, iu, end_is_neigh, do_split, ampersand_at_ends) bind(c)

  character(kind=c_char) :: line(*)
  character(len=4096), target :: f_line
  integer(c_int) :: iu  ! 0D_NOT_integer
  logical(c_bool) :: end_is_neigh  ! 0D_NOT_logical
  logical :: f_end_is_neigh
  logical(c_bool), optional :: do_split  ! 0D_NOT_logical
  logical, target :: f_do_split
  logical, pointer :: f_do_split_ptr
  logical(c_bool), optional :: ampersand_at_ends  ! 0D_NOT_logical
  logical, target :: f_ampersand_at_ends
  logical, pointer :: f_ampersand_at_ends_ptr
  call to_f_str(line, f_line)
  f_end_is_neigh = end_is_neigh
  call opt_logical_in(do_split, f_do_split, f_do_split_ptr)
  call opt_logical_in(ampersand_at_ends, f_ampersand_at_ends, f_ampersand_at_ends_ptr)
  call write_lat_line(f_line, iu, f_end_is_neigh, f_do_split_ptr, f_ampersand_at_ends_ptr)

  call to_c_str(f_line, line)
end subroutine
subroutine fortran_write_lattice_elegant_format (out_file_name, lat, ref_orbit, &
    use_matrix_model, include_apertures, dr12_drift_max, ix_branch, err) bind(c)

  use bmad_struct, only: coord_struct, lat_struct
  character(kind=c_char) :: out_file_name(*)
  character(len=4096), target :: f_out_file_name
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  type(c_ptr), intent(in), value :: ref_orbit
  type(coord_struct_container_alloc), pointer :: f_ref_orbit
  logical(c_bool), optional :: use_matrix_model  ! 0D_NOT_logical
  logical, target :: f_use_matrix_model
  logical, pointer :: f_use_matrix_model_ptr
  logical(c_bool), optional :: include_apertures  ! 0D_NOT_logical
  logical, target :: f_include_apertures
  logical, pointer :: f_include_apertures_ptr
  real(c_double), optional :: dr12_drift_max  ! 0D_NOT_real
  integer(c_int), optional :: ix_branch  ! 0D_NOT_integer
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  call to_f_str(out_file_name, f_out_file_name)
  call c_f_pointer(lat, f_lat)
  nullify(f_ref_orbit)
  if (c_associated(ref_orbit))   call c_f_pointer(ref_orbit, f_ref_orbit)
  call opt_logical_in(use_matrix_model, f_use_matrix_model, f_use_matrix_model_ptr)
  call opt_logical_in(include_apertures, f_include_apertures, f_include_apertures_ptr)
  call write_lattice_elegant_format(f_out_file_name, f_lat, f_ref_orbit%data, &
      f_use_matrix_model_ptr, f_include_apertures_ptr, dr12_drift_max, ix_branch, f_err)

  err = f_err
end subroutine
subroutine fortran_write_lattice_foreign_format (out_type, out_file_name, lat, ref_orbit, &
    use_matrix_model, include_apertures, dr12_drift_max, ix_branch, err) bind(c)

  use bmad_struct, only: coord_struct, lat_struct
  character(kind=c_char) :: out_type(*)
  character(len=4096), target :: f_out_type
  character(kind=c_char) :: out_file_name(*)
  character(len=4096), target :: f_out_file_name
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  type(c_ptr), intent(in), value :: ref_orbit
  type(coord_struct_container_alloc), pointer :: f_ref_orbit
  logical(c_bool), optional :: use_matrix_model  ! 0D_NOT_logical
  logical, target :: f_use_matrix_model
  logical, pointer :: f_use_matrix_model_ptr
  logical(c_bool), optional :: include_apertures  ! 0D_NOT_logical
  logical, target :: f_include_apertures
  logical, pointer :: f_include_apertures_ptr
  real(c_double), optional :: dr12_drift_max  ! 0D_NOT_real
  integer(c_int), optional :: ix_branch  ! 0D_NOT_integer
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  call to_f_str(out_type, f_out_type)
  call to_f_str(out_file_name, f_out_file_name)
  call c_f_pointer(lat, f_lat)
  nullify(f_ref_orbit)
  if (c_associated(ref_orbit))   call c_f_pointer(ref_orbit, f_ref_orbit)
  call opt_logical_in(use_matrix_model, f_use_matrix_model, f_use_matrix_model_ptr)
  call opt_logical_in(include_apertures, f_include_apertures, f_include_apertures_ptr)
  call write_lattice_foreign_format(f_out_type, f_out_file_name, f_lat, f_ref_orbit%data, &
      f_use_matrix_model_ptr, f_include_apertures_ptr, dr12_drift_max, ix_branch, f_err)

  err = f_err
end subroutine
subroutine fortran_write_lattice_mad_format (out_type, out_file_name, lat, ref_orbit, &
    use_matrix_model, include_apertures, dr12_drift_max, ix_branch, err) bind(c)

  use bmad_struct, only: coord_struct, lat_struct
  character(kind=c_char) :: out_type(*)
  character(len=4096), target :: f_out_type
  character(kind=c_char) :: out_file_name(*)
  character(len=4096), target :: f_out_file_name
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  type(c_ptr), intent(in), value :: ref_orbit
  type(coord_struct_container_alloc), pointer :: f_ref_orbit
  logical(c_bool), optional :: use_matrix_model  ! 0D_NOT_logical
  logical, target :: f_use_matrix_model
  logical, pointer :: f_use_matrix_model_ptr
  logical(c_bool), optional :: include_apertures  ! 0D_NOT_logical
  logical, target :: f_include_apertures
  logical, pointer :: f_include_apertures_ptr
  real(c_double), optional :: dr12_drift_max  ! 0D_NOT_real
  integer(c_int), optional :: ix_branch  ! 0D_NOT_integer
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  call to_f_str(out_type, f_out_type)
  call to_f_str(out_file_name, f_out_file_name)
  call c_f_pointer(lat, f_lat)
  nullify(f_ref_orbit)
  if (c_associated(ref_orbit))   call c_f_pointer(ref_orbit, f_ref_orbit)
  call opt_logical_in(use_matrix_model, f_use_matrix_model, f_use_matrix_model_ptr)
  call opt_logical_in(include_apertures, f_include_apertures, f_include_apertures_ptr)
  call write_lattice_mad_format(f_out_type, f_out_file_name, f_lat, f_ref_orbit%data, &
      f_use_matrix_model_ptr, f_include_apertures_ptr, dr12_drift_max, ix_branch, f_err)

  err = f_err
end subroutine
subroutine fortran_write_lattice_pals_format (pals_file, lat, err_flag) bind(c)

  use bmad_struct, only: lat_struct
  character(kind=c_char) :: pals_file(*)
  character(len=4096), target :: f_pals_file
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call c_f_pointer(lat, f_lat)
  call write_lattice_pals_format(f_pals_file, f_lat, f_err_flag)

  call to_c_str(f_pals_file, pals_file)
  err_flag = f_err_flag
end subroutine
subroutine fortran_write_lattice_sad_format (out_file_name, lat, include_apertures, ix_branch, &
    err) bind(c)

  use bmad_struct, only: lat_struct
  character(kind=c_char) :: out_file_name(*)
  character(len=4096), target :: f_out_file_name
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  logical(c_bool), optional :: include_apertures  ! 0D_NOT_logical
  logical, target :: f_include_apertures
  logical, pointer :: f_include_apertures_ptr
  integer(c_int), optional :: ix_branch  ! 0D_NOT_integer
  logical(c_bool), optional :: err  ! 0D_NOT_logical
  logical, target :: f_err
  logical, pointer :: f_err_ptr
  call to_f_str(out_file_name, f_out_file_name)
  call c_f_pointer(lat, f_lat)
  call opt_logical_in(include_apertures, f_include_apertures, f_include_apertures_ptr)
  call opt_logical_in(err, f_err, f_err_ptr)
  call write_lattice_sad_format(f_out_file_name, f_lat, f_include_apertures_ptr, ix_branch, &
      f_err_ptr)

end subroutine
subroutine fortran_write_lattice_scibmad_format (scibmad_file, lat, err_flag) bind(c)

  use bmad_struct, only: lat_struct
  character(kind=c_char) :: scibmad_file(*)
  character(len=4096), target :: f_scibmad_file
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call to_f_str(scibmad_file, f_scibmad_file)
  call c_f_pointer(lat, f_lat)
  call write_lattice_scibmad_format(f_scibmad_file, f_lat, f_err_flag)

  err_flag = f_err_flag
end subroutine
subroutine fortran_write_line_element (line, iu, ele, lat) bind(c)

  use bmad_struct, only: ele_struct, lat_struct
  character(kind=c_char) :: line(*)
  character(len=4096), target :: f_line
  integer(c_int) :: iu  ! 0D_NOT_integer
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  call to_f_str(line, f_line)
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(lat, f_lat)
  call write_line_element(f_line, iu, f_ele, f_lat)

end subroutine
subroutine fortran_write_opal_field_grid_file (opal_file_unit, ele, param, maxfield, err) &
    bind(c)

  use bmad_struct, only: ele_struct, lat_param_struct
  integer(c_int) :: opal_file_unit  ! 0D_NOT_integer
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  type(c_ptr), value :: param  ! 0D_NOT_type
  type(lat_param_struct), pointer :: f_param
  real(c_double) :: maxfield  ! 0D_NOT_real
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  call c_f_pointer(ele, f_ele)
  call c_f_pointer(param, f_param)
  call write_opal_field_grid_file(opal_file_unit, f_ele, f_param, maxfield, f_err)

  err = f_err
end subroutine
subroutine fortran_write_opal_lattice_file (opal_file_unit, lat, err) bind(c)

  use bmad_struct, only: lat_struct
  integer(c_int) :: opal_file_unit  ! 0D_NOT_integer
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  call c_f_pointer(lat, f_lat)
  call write_opal_lattice_file(opal_file_unit, f_lat, f_err)

  err = f_err
end subroutine
subroutine fortran_write_time_particle_distribution (time_file_unit, bunch, ele, style, branch, &
    format, err) bind(c)

  use bmad_struct, only: branch_struct, bunch_struct, ele_struct
  integer(c_int) :: time_file_unit  ! 0D_NOT_integer
  type(c_ptr), value :: bunch  ! 0D_NOT_type
  type(bunch_struct), pointer :: f_bunch
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  character(kind=c_char), optional :: style(*)
  character(len=4096), target :: f_style
  character(len=4096), pointer :: f_style_call_ptr
  type(c_ptr), value :: branch  ! 0D_NOT_type
  type(branch_struct), pointer :: f_branch
  character(kind=c_char), optional :: format(*)
  character(len=4096), target :: f_format
  character(len=4096), pointer :: f_format_call_ptr
  logical(c_bool) :: err  ! 0D_NOT_logical
  logical :: f_err
  call c_f_pointer(bunch, f_bunch)
  call c_f_pointer(ele, f_ele)
  call opt_str_in(style, f_style, f_style_call_ptr, .true.)
  nullify(f_branch)
  if (c_associated(branch))   call c_f_pointer(branch, f_branch)
  call opt_str_in(format, f_format, f_format_call_ptr, .true.)
  call write_time_particle_distribution(time_file_unit, f_bunch, f_ele, f_style_call_ptr, &
      f_branch, f_format_call_ptr, f_err)

  err = f_err
end subroutine
subroutine fortran_xlafun (x, y, z, res) bind(c)

  real(c_double) :: x  ! 0D_NOT_real
  real(c_double) :: y  ! 0D_NOT_real
  real(c_double) :: z  ! 0D_NOT_real
  real(c_double) :: res  ! 0D_NOT_real
  res = xlafun(x, y, z)

end subroutine
subroutine fortran_xraylib_nist_compound (name, indx) bind(c)

  character(kind=c_char) :: name(*)
  character(len=4096), target :: f_name
  integer(c_int) :: indx  ! 0D_NOT_integer
  call to_f_str(name, f_name)
  indx = xraylib_nist_compound(f_name)

end subroutine
subroutine fortran_ylafun (x, y, z, res) bind(c)

  real(c_double) :: x  ! 0D_NOT_real
  real(c_double) :: y  ! 0D_NOT_real
  real(c_double) :: z  ! 0D_NOT_real
  real(c_double) :: res  ! 0D_NOT_real
  res = ylafun(x, y, z)

end subroutine
subroutine fortran_z_at_surface (ele, x, y, err_flag, extend_grid, dz_dxy, z) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  real(c_double) :: x  ! 0D_NOT_real
  real(c_double) :: y  ! 0D_NOT_real
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  logical(c_bool), optional :: extend_grid  ! 0D_NOT_logical
  logical, target :: f_extend_grid
  logical, pointer :: f_extend_grid_ptr
  type(array_descriptor_t), intent(in) :: dz_dxy
  real(rp) :: f_dz_dxy(2)
  real(c_double), pointer :: f_dz_dxy_ptr(:)
  real(c_double) :: z  ! 0D_NOT_real
  call c_f_pointer(ele, f_ele)
  call opt_logical_in(extend_grid, f_extend_grid, f_extend_grid_ptr)
  !! general array (1D_NOT_real) out
  if (c_associated(dz_dxy%data_ptr)) then
    call c_f_pointer(dz_dxy%data_ptr, f_dz_dxy_ptr, [dz_dxy%dims(1)])
    ! output-only
  else
    f_dz_dxy_ptr => null()
  endif
  z = z_at_surface(f_ele, x, y, f_err_flag, f_extend_grid_ptr, f_dz_dxy)

  err_flag = f_err_flag
  ! out: f_dz_dxy 1D_NOT_real
  if (c_associated(dz_dxy%data_ptr)) then
    call c_f_pointer(dz_dxy%data_ptr, f_dz_dxy_ptr, [dz_dxy%dims(1)])
    f_dz_dxy_ptr = f_dz_dxy(:)
  endif
end subroutine
subroutine fortran_zero_ele_kicks (ele) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  call c_f_pointer(ele, f_ele)
  call zero_ele_kicks(f_ele)

end subroutine
subroutine fortran_zero_ele_offsets (ele) bind(c)

  use bmad_struct, only: ele_struct
  type(c_ptr), value :: ele  ! 0D_NOT_type
  type(ele_struct), pointer :: f_ele
  call c_f_pointer(ele, f_ele)
  call zero_ele_offsets(f_ele)

end subroutine
subroutine fortran_zero_lr_wakes_in_lat (lat) bind(c)

  use bmad_struct, only: lat_struct
  type(c_ptr), value :: lat  ! 0D_NOT_type
  type(lat_struct), pointer :: f_lat
  call c_f_pointer(lat, f_lat)
  call zero_lr_wakes_in_lat(f_lat)

end subroutine
subroutine fortran_zlafun (x, y, z, res) bind(c)

  real(c_double) :: x  ! 0D_NOT_real
  real(c_double) :: y  ! 0D_NOT_real
  real(c_double) :: z  ! 0D_NOT_real
  real(c_double) :: res  ! 0D_NOT_real
  res = zlafun(x, y, z)

end subroutine

end module cppbmad_bmad_routines
