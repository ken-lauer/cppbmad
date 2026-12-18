module cppbmad_sim_utils_routines

use bmad_interface
use bmad_struct
use fortran_cpp_utils
use precision_def ! , only: global_com, rp

use bmad_struct_proxy_mod
use array_desc_mod
use shim_util_mod

use sim_utils_interface, only: all_pointer_to_string, asinc, assert_equal, calc_file_number, &
    change_file_number, complex_error_function, cos_one, cosc, cross_product, &
    date_and_time_stamp, detab, display_size_and_resolution, dj_bessel, djb_hash, djb_str_hash, &
    downcase_string, err_exit, factorial, faddeeva_function, fft_1d, file_directorizer, &
    file_get, file_get_open, file_suffixer, find_location, gen_complete_elliptic, &
    get_file_number, get_file_time_stamp, i_bessel, i_bessel_extended, increment_file_number, &
    index_nocase, int_str, is_alphabetic, is_decreasing_sequence, is_increasing_sequence, &
    is_integer, is_logical, is_real, j_bessel, linear_fit, linear_fit_2d, logic_str, lunget, &
    make_legal_comment, match_reg, match_wild, match_word, milli_sleep, n_choose_k, &
    n_spline_create, nametable_add, nametable_bracket_indexx, nametable_change1, &
    nametable_init, nametable_remove, ordinal_str, parse_fortran_format, pointer_to_locations, &
    poly_eval, probability_funct, quadratic_roots, query_string, quote, quoten, &
    real_num_fortran_format, real_path, real_str, real_to_string, rms_value, rot_2d, run_timer, &
    set_all_ptr, set_env, set_parameter, sinc, sincc, sinhx_x, skip_header, sqrt_alpha, &
    sqrt_one, str_count, str_downcase, str_first_in_set, str_first_not_in_set, str_last_in_set, &
    str_last_not_in_set, str_match_wild, str_substitute, str_upcase, string_to_int, &
    string_to_real, string_trim, string_trim2, system_command, to_str, type_this_file, &
    upcase_string, value_of_all_ptr, virtual_memory_usage, word_len, word_read

use random_mod, only: allocate_thread_states, pointer_to_ran_state, ran_default_state, &
    ran_engine, ran_gauss_converter, ran_gauss_scalar, ran_gauss_vector, ran_seed_get, &
    ran_seed_put, ran_uniform, super_sobseq, zig_table_init

use particle_species_mod, only: anomalous_moment_of, antiparticle, atomic_number, &
    atomic_species_id, charge_of, charge_to_mass_of, is_subatomic_species, mass_of, &
    molecular_components, openpmd_species_name, set_species_charge, species_id, &
    species_id_from_openpmd, species_name, species_of, spin_of, x0_radiation_length

use all_phase_fft, only: apfft, apfft_corr, apfft_ext, hanhan

use rotation_3d_mod, only: axis_angle_to_quat, axis_angle_to_w_mat, omega_to_quat, quat_conj, &
    quat_inverse, quat_mul, quat_rotate, quat_to_axis_angle, quat_to_omega, quat_to_w_mat, &
    rotate_vec, rotate_vec_given_axis_angle, w_mat_to_axis_angle, w_mat_to_quat

use cubic_interpolation_mod, only: bicubic_cmplx_eval, bicubic_eval, &
    bicubic_interpolation_cmplx_coefs, bicubic_interpolation_coefs, tricubic_cmplx_eval, &
    tricubic_eval, tricubic_interpolation_cmplx_coefs, tricubic_interpolation_coefs

use bin_mod, only: bin_2d, bin_data, bin_data_density, bin_data_density_2d, bin_index, &
    bin_x_center, count_at_index, general_bin_count, general_bin_index, &
    general_bin_index_in_bounds, n_bins_automatic

use bit_mod, only: bit_set

use spline_mod, only: bracket_index_for_spline, create_a_spline, end_akima_spline_calc, &
    reallocate_spline, spline1, spline_akima, spline_akima_interpolate, spline_evaluate

use elliptic_integral_mod, only: celbd, elbd, elcbd, ellipinc, elsbd, gelbd, rcelbd, relbd, &
    relcbd, relsbd, rgelbd, rserbd, serbd, test_xgelbd

use command_line_mod, only: cesr_getarg, cesr_iargc

use fourier_mod, only: coarse_frequency_estimate, fine_frequency_estimate, fourier_amplitude, &
    negative_ampsquared, negative_dampsquared

use windowls_mod, only: destfixedwindowls, fixedwindowls, initfixedwindowls

use input_mod, only: get_a_char, get_tty_char, read_a_line, readline_read_history, &
    readline_write_history

use lmdif_mod, only: initial_lmdif, suggest_lmdif

use naff_mod, only: interpolated_fft, interpolated_fft_gsl, maximize_projection, naff, projdd, &
    special_projection

use sim_utils_struct, only: is_false, is_true

use modulo2_mod, only: modulo2_dp, modulo2_int, modulo2_qp, modulo2_sp

use output_mod, only: out_io, out_io_buffer_get_line, out_io_buffer_num_lines, &
    out_io_buffer_reset, out_io_print_and_capture_setup, output_direct

use precision_def, only: rp8

use sign_of_mod, only: sign_of

use super_recipes_mod, only: super_bicubic_coef, super_bicubic_interpolation, super_polint, &
    super_poly, super_sort


use, intrinsic :: iso_c_binding

implicit none

contains

subroutine fortran_all_pointer_to_string (a_ptr, err, str) bind(c)

  use sim_utils_struct, only: all_pointer_struct
  type(c_ptr), value :: a_ptr  ! 0D_NOT_type
  type(all_pointer_struct), pointer :: f_a_ptr
  logical(c_bool), optional :: err  ! 0D_NOT_logical
  logical, target :: f_err
  logical, pointer :: f_err_ptr
  character(kind=c_char) :: str(*)
  character(len=4096), target :: f_str
  call c_f_pointer(a_ptr, f_a_ptr)
  call opt_logical_in(err, f_err, f_err_ptr)
  f_str = all_pointer_to_string(f_a_ptr, f_err_ptr)

  call to_c_str(f_str, str)
end subroutine
subroutine fortran_allocate_thread_states () bind(c)

  call allocate_thread_states()

end subroutine
subroutine fortran_anomalous_moment_of (species, moment) bind(c)

  integer(c_int) :: species  ! 0D_NOT_integer
  real(c_double) :: moment  ! 0D_NOT_real
  moment = anomalous_moment_of(species)

end subroutine
subroutine fortran_antiparticle (species, anti_species) bind(c)

  integer(c_int) :: species  ! 0D_NOT_integer
  integer(c_int) :: anti_species  ! 0D_NOT_integer
  anti_species = antiparticle(species)

end subroutine
subroutine fortran_apfft (rdata_in, bounds, window, phase, diag) bind(c)

  type(array_descriptor_t), intent(in) :: rdata_in
  real(rp), pointer :: f_rdata_in(:)
  real(c_double), pointer :: f_rdata_in_ptr(:)
  type(array_descriptor_t), intent(in) :: bounds
  real(rp) :: f_bounds(2)
  real(c_double), pointer :: f_bounds_ptr(:)
  character(kind=c_char) :: window(*)
  character(len=4096), target :: f_window
  real(c_double) :: phase  ! 0D_NOT_real
  integer(c_int), optional :: diag  ! 0D_NOT_integer
  !! general array (1D_NOT_real) inout
  if (c_associated(rdata_in%data_ptr)) then
    call c_f_pointer(rdata_in%data_ptr, f_rdata_in_ptr, [rdata_in%dims(1)])
    f_rdata_in => f_rdata_in_ptr
  else
    f_rdata_in => null()
  endif
  !! general array (1D_NOT_real) inout
  if (c_associated(bounds%data_ptr)) then
    call c_f_pointer(bounds%data_ptr, f_bounds_ptr, [bounds%dims(1)])
    f_bounds = f_bounds_ptr(:)
  else
    f_bounds_ptr => null()
  endif
  call to_f_str(window, f_window)
  call apfft(f_rdata_in, f_bounds, f_window, phase, diag)

end subroutine
subroutine fortran_apfft_corr (rdata_in, bounds, window, phase, amp, freq, diag) bind(c)

  type(array_descriptor_t), intent(in) :: rdata_in
  real(rp), pointer :: f_rdata_in(:)
  real(c_double), pointer :: f_rdata_in_ptr(:)
  type(array_descriptor_t), intent(in) :: bounds
  real(rp) :: f_bounds(2)
  real(c_double), pointer :: f_bounds_ptr(:)
  character(kind=c_char) :: window(*)
  character(len=4096), target :: f_window
  real(c_double) :: phase  ! 0D_NOT_real
  real(c_double) :: amp  ! 0D_NOT_real
  real(c_double) :: freq  ! 0D_NOT_real
  integer(c_int), optional :: diag  ! 0D_NOT_integer
  !! general array (1D_NOT_real) in
  if (c_associated(rdata_in%data_ptr)) then
    call c_f_pointer(rdata_in%data_ptr, f_rdata_in_ptr, [rdata_in%dims(1)])
    f_rdata_in => f_rdata_in_ptr
  else
    f_rdata_in => null()
  endif
  !! general array (1D_NOT_real) in
  if (c_associated(bounds%data_ptr)) then
    call c_f_pointer(bounds%data_ptr, f_bounds_ptr, [bounds%dims(1)])
    f_bounds = f_bounds_ptr(:)
  else
    f_bounds_ptr => null()
  endif
  call to_f_str(window, f_window)
  call apfft_corr(f_rdata_in, f_bounds, f_window, phase, amp, freq, diag)

end subroutine
subroutine fortran_apfft_ext (rdata, bounds, window, phase, amp, freq, diag) bind(c)

  type(array_descriptor_t), intent(in) :: rdata
  real(rp), pointer :: f_rdata(:)
  real(c_double), pointer :: f_rdata_ptr(:)
  type(array_descriptor_t), intent(in) :: bounds
  real(rp) :: f_bounds(2)
  real(c_double), pointer :: f_bounds_ptr(:)
  character(kind=c_char) :: window(*)
  character(len=4096), target :: f_window
  real(c_double) :: phase  ! 0D_NOT_real
  real(c_double) :: amp  ! 0D_NOT_real
  real(c_double) :: freq  ! 0D_NOT_real
  integer(c_int), optional :: diag  ! 0D_NOT_integer
  !! general array (1D_NOT_real) inout
  if (c_associated(rdata%data_ptr)) then
    call c_f_pointer(rdata%data_ptr, f_rdata_ptr, [rdata%dims(1)])
    f_rdata => f_rdata_ptr
  else
    f_rdata => null()
  endif
  !! general array (1D_NOT_real) inout
  if (c_associated(bounds%data_ptr)) then
    call c_f_pointer(bounds%data_ptr, f_bounds_ptr, [bounds%dims(1)])
    f_bounds = f_bounds_ptr(:)
  else
    f_bounds_ptr => null()
  endif
  call to_f_str(window, f_window)
  call apfft_ext(f_rdata, f_bounds, f_window, phase, amp, freq, diag)

end subroutine
subroutine fortran_asinc (x, nd, y) bind(c)

  real(c_double) :: x  ! 0D_NOT_real
  integer(c_int), optional :: nd  ! 0D_NOT_integer
  real(c_double) :: y  ! 0D_NOT_real
  y = asinc(x, nd)

end subroutine
subroutine fortran_assert_equal (int_arr, err_str, ival) bind(c)

  type(array_descriptor_t), intent(in) :: int_arr
  integer, pointer :: f_int_arr(:)
  integer(c_int), pointer :: f_int_arr_ptr(:)
  character(kind=c_char) :: err_str(*)
  character(len=4096), target :: f_err_str
  integer(c_int) :: ival  ! 0D_NOT_integer
  !! general array (1D_NOT_integer) in
  if (c_associated(int_arr%data_ptr)) then
    call c_f_pointer(int_arr%data_ptr, f_int_arr_ptr, [int_arr%dims(1)])
    f_int_arr => f_int_arr_ptr
  else
    f_int_arr => null()
  endif
  call to_f_str(err_str, f_err_str)
  ival = assert_equal(f_int_arr, f_err_str)

end subroutine
subroutine fortran_atomic_number (species, atomic_num) bind(c)

  integer(c_int) :: species  ! 0D_NOT_integer
  integer(c_int) :: atomic_num  ! 0D_NOT_integer
  atomic_num = atomic_number(species)

end subroutine
subroutine fortran_atomic_species_id (charge, is_anti, atomic_num, n_nuc, species_id) bind(c)

  integer(c_int) :: charge  ! 0D_NOT_integer
  logical(c_bool) :: is_anti  ! 0D_NOT_logical
  logical :: f_is_anti
  integer(c_int) :: atomic_num  ! 0D_NOT_integer
  integer(c_int) :: n_nuc  ! 0D_NOT_integer
  integer(c_int) :: species_id  ! 0D_NOT_integer
  f_is_anti = is_anti
  species_id = atomic_species_id(charge, f_is_anti, atomic_num, n_nuc)

end subroutine
subroutine fortran_axis_angle_to_quat (axis, angle, quat) bind(c)

  type(array_descriptor_t), intent(in) :: axis
  real(rp) :: f_axis(3)
  real(c_double), pointer :: f_axis_ptr(:)
  real(c_double) :: angle  ! 0D_NOT_real
  type(array_descriptor_t), intent(in) :: quat
  real(rp) :: f_quat(0:3)
  real(c_double), pointer :: f_quat_ptr(:)
  !! general array (1D_NOT_real) in
  if (c_associated(axis%data_ptr)) then
    call c_f_pointer(axis%data_ptr, f_axis_ptr, [axis%dims(1)])
    f_axis = f_axis_ptr(:)
  else
    f_axis_ptr => null()
  endif
  !! general array (1D_NOT_real) out
  if (c_associated(quat%data_ptr)) then
    call c_f_pointer(quat%data_ptr, f_quat_ptr, [quat%dims(1)])
    ! output-only
  else
    f_quat_ptr => null()
  endif
  f_quat = axis_angle_to_quat(f_axis, angle)

  ! out: f_quat 1D_NOT_real
  if (c_associated(quat%data_ptr)) then
    call c_f_pointer(quat%data_ptr, f_quat_ptr, [quat%dims(1)])
    f_quat_ptr = f_quat(:)
  endif
end subroutine
subroutine fortran_axis_angle_to_w_mat (axis, angle, w_mat) bind(c)

  type(array_descriptor_t), intent(in) :: axis
  real(rp) :: f_axis(3)
  real(c_double), pointer :: f_axis_ptr(:)
  real(c_double) :: angle  ! 0D_NOT_real
  type(array_descriptor_t), intent(in) :: w_mat
  real(rp) :: f_w_mat(3,3)
  real(c_double), pointer :: f_w_mat_ptr(:)
  !! general array (1D_NOT_real) in
  if (c_associated(axis%data_ptr)) then
    call c_f_pointer(axis%data_ptr, f_axis_ptr, [axis%dims(1)])
    f_axis = f_axis_ptr(:)
  else
    f_axis_ptr => null()
  endif
  !! general array (2D_NOT_real) out
  if (c_associated(w_mat%data_ptr)) then
    call c_f_pointer(w_mat%data_ptr, f_w_mat_ptr, [product(w_mat%dims(1:w_mat%rank))])
    ! output-only
  else
    f_w_mat_ptr => null()
  endif
  call axis_angle_to_w_mat(f_axis, angle, f_w_mat)

  ! out: f_w_mat 2D_NOT_real
  if (c_associated(w_mat%data_ptr)) f_w_mat_ptr = mat2vec(f_w_mat, product(w_mat%dims(1:w_mat%rank)))
end subroutine
subroutine fortran_bicubic_cmplx_eval (x_norm, y_norm, bi_coef, df_dx, df_dy, f_val) bind(c)

  use cubic_interpolation_mod, only: bicubic_cmplx_coef_struct
  real(c_double) :: x_norm  ! 0D_NOT_real
  real(c_double) :: y_norm  ! 0D_NOT_real
  type(c_ptr), value :: bi_coef  ! 0D_NOT_type
  type(bicubic_cmplx_coef_struct), pointer :: f_bi_coef
  complex(c_double_complex) :: df_dx  ! 0D_NOT_complex
  complex(c_double_complex) :: df_dy  ! 0D_NOT_complex
  complex(c_double_complex) :: f_val  ! 0D_NOT_complex
  call c_f_pointer(bi_coef, f_bi_coef)
  f_val = bicubic_cmplx_eval(x_norm, y_norm, f_bi_coef, df_dx, df_dy)

end subroutine
subroutine fortran_bicubic_eval (x_norm, y_norm, bi_coef, df_dx, df_dy, f_val) bind(c)

  use cubic_interpolation_mod, only: bicubic_coef_struct
  real(c_double) :: x_norm  ! 0D_NOT_real
  real(c_double) :: y_norm  ! 0D_NOT_real
  type(c_ptr), value :: bi_coef  ! 0D_NOT_type
  type(bicubic_coef_struct), pointer :: f_bi_coef
  real(c_double) :: df_dx  ! 0D_NOT_real
  real(c_double) :: df_dy  ! 0D_NOT_real
  real(c_double) :: f_val  ! 0D_NOT_real
  call c_f_pointer(bi_coef, f_bi_coef)
  f_val = bicubic_eval(x_norm, y_norm, f_bi_coef, df_dx, df_dy)

end subroutine
subroutine fortran_bicubic_interpolation_cmplx_coefs (field_at_box, bi_coef) bind(c)

  use cubic_interpolation_mod, only: bicubic_cmplx_coef_struct, cmplx_field_at_2D_box_struct
  type(c_ptr), value :: field_at_box  ! 0D_NOT_type
  type(cmplx_field_at_2D_box_struct), pointer :: f_field_at_box
  type(c_ptr), value :: bi_coef  ! 0D_NOT_type
  type(bicubic_cmplx_coef_struct), pointer :: f_bi_coef
  call c_f_pointer(field_at_box, f_field_at_box)
  call c_f_pointer(bi_coef, f_bi_coef)
  call bicubic_interpolation_cmplx_coefs(f_field_at_box, f_bi_coef)

end subroutine
subroutine fortran_bicubic_interpolation_coefs (field_at_box, bi_coef) bind(c)

  use cubic_interpolation_mod, only: bicubic_coef_struct, field_at_2D_box_struct
  type(c_ptr), value :: field_at_box  ! 0D_NOT_type
  type(field_at_2D_box_struct), pointer :: f_field_at_box
  type(c_ptr), value :: bi_coef  ! 0D_NOT_type
  type(bicubic_coef_struct), pointer :: f_bi_coef
  call c_f_pointer(field_at_box, f_field_at_box)
  call c_f_pointer(bi_coef, f_bi_coef)
  call bicubic_interpolation_coefs(f_field_at_box, f_bi_coef)

end subroutine
subroutine fortran_bin_2d (data1, data2, weight, min1, max1, min2, max2, n_bins1, n_bins2, &
    bin_data) bind(c)

  use bin_mod, only: general_bin_struct
  type(array_descriptor_t), intent(in) :: data1
  real(rp), pointer :: f_data1(:)
  real(c_double), pointer :: f_data1_ptr(:)
  type(array_descriptor_t), intent(in) :: data2
  real(rp), pointer :: f_data2(:)
  real(c_double), pointer :: f_data2_ptr(:)
  type(array_descriptor_t), intent(in) :: weight
  real(rp), pointer :: f_weight(:)
  real(c_double), pointer :: f_weight_ptr(:)
  real(c_double), optional :: min1  ! 0D_NOT_real
  real(c_double), optional :: max1  ! 0D_NOT_real
  real(c_double), optional :: min2  ! 0D_NOT_real
  real(c_double), optional :: max2  ! 0D_NOT_real
  integer(c_int), optional :: n_bins1  ! 0D_NOT_integer
  integer(c_int), optional :: n_bins2  ! 0D_NOT_integer
  type(c_ptr), value :: bin_data  ! 0D_NOT_type
  type(general_bin_struct), pointer :: f_bin_data
  !! general array (1D_NOT_real) in
  if (c_associated(data1%data_ptr)) then
    call c_f_pointer(data1%data_ptr, f_data1_ptr, [data1%dims(1)])
    f_data1 => f_data1_ptr
  else
    f_data1 => null()
  endif
  !! general array (1D_NOT_real) in
  if (c_associated(data2%data_ptr)) then
    call c_f_pointer(data2%data_ptr, f_data2_ptr, [data2%dims(1)])
    f_data2 => f_data2_ptr
  else
    f_data2 => null()
  endif
  !! general array (1D_NOT_real) in
  if (c_associated(weight%data_ptr)) then
    call c_f_pointer(weight%data_ptr, f_weight_ptr, [weight%dims(1)])
    f_weight => f_weight_ptr
  else
    f_weight => null()
  endif
  call c_f_pointer(bin_data, f_bin_data)
  f_bin_data = bin_2d(f_data1, f_data2, f_weight, min1, max1, min2, max2, n_bins1, n_bins2)

end subroutine
subroutine fortran_bin_data (data, weight, min, max, n_bins, binned_data) bind(c)

  use bin_mod, only: bin_struct
  type(array_descriptor_t), intent(in) :: data
  real(rp), pointer :: f_data(:)
  real(c_double), pointer :: f_data_ptr(:)
  type(array_descriptor_t), intent(in) :: weight
  real(rp), pointer :: f_weight(:)
  real(c_double), pointer :: f_weight_ptr(:)
  real(c_double), optional :: min  ! 0D_NOT_real
  real(c_double), optional :: max  ! 0D_NOT_real
  integer(c_int), optional :: n_bins  ! 0D_NOT_integer
  type(c_ptr), value :: binned_data  ! 0D_NOT_type
  type(bin_struct), pointer :: f_binned_data
  !! general array (1D_NOT_real) in
  if (c_associated(data%data_ptr)) then
    call c_f_pointer(data%data_ptr, f_data_ptr, [data%dims(1)])
    f_data => f_data_ptr
  else
    f_data => null()
  endif
  !! general array (1D_NOT_real) in
  if (c_associated(weight%data_ptr)) then
    call c_f_pointer(weight%data_ptr, f_weight_ptr, [weight%dims(1)])
    f_weight => f_weight_ptr
  else
    f_weight => null()
  endif
  call c_f_pointer(binned_data, f_binned_data)
  f_binned_data = bin_data(f_data, f_weight, min, max, n_bins)

end subroutine
subroutine fortran_bin_data_density (bin_data, x, order, r) bind(c)

  use bin_mod, only: bin_struct
  type(c_ptr), value :: bin_data  ! 0D_NOT_type
  type(bin_struct), pointer :: f_bin_data
  real(c_double) :: x  ! 0D_NOT_real
  integer(c_int), optional :: order  ! 0D_NOT_integer
  real(c_double) :: r  ! 0D_NOT_real
  call c_f_pointer(bin_data, f_bin_data)
  r = bin_data_density(f_bin_data, x, order)

end subroutine
subroutine fortran_bin_data_density_2d (bin_data, x, y, order, r0) bind(c)

  use bin_mod, only: general_bin_struct
  type(c_ptr), value :: bin_data  ! 0D_NOT_type
  type(general_bin_struct), pointer :: f_bin_data
  real(c_double) :: x  ! 0D_NOT_real
  real(c_double) :: y  ! 0D_NOT_real
  integer(c_int), optional :: order  ! 0D_NOT_integer
  real(c_double) :: r0  ! 0D_NOT_real
  call c_f_pointer(bin_data, f_bin_data)
  r0 = bin_data_density_2d(f_bin_data, x, y, order)

end subroutine
subroutine fortran_bin_index (x, bin1_x_min, bin_delta, ix_bin) bind(c)

  real(c_double) :: x  ! 0D_NOT_real
  real(c_double) :: bin1_x_min  ! 0D_NOT_real
  real(c_double) :: bin_delta  ! 0D_NOT_real
  integer(c_int) :: ix_bin  ! 0D_NOT_integer
  ix_bin = bin_index(x, bin1_x_min, bin_delta)

end subroutine
subroutine fortran_bin_x_center (ix_bin, bin1_x_min, bin_delta, x_center) bind(c)

  integer(c_int) :: ix_bin  ! 0D_NOT_integer
  real(c_double) :: bin1_x_min  ! 0D_NOT_real
  real(c_double) :: bin_delta  ! 0D_NOT_real
  real(c_double) :: x_center  ! 0D_NOT_real
  x_center = bin_x_center(ix_bin, bin1_x_min, bin_delta)

end subroutine
subroutine fortran_bit_set (word, pos, set_to_1) bind(c)

  integer(c_int) :: word  ! 0D_NOT_integer
  integer(c_int) :: pos  ! 0D_NOT_integer
  logical(c_bool) :: set_to_1  ! 0D_NOT_logical
  logical :: f_set_to_1
  f_set_to_1 = set_to_1
  call bit_set(word, pos, f_set_to_1)

end subroutine
subroutine fortran_bracket_index_for_spline (x_knot, x, ix0, strict, print_err, ok) bind(c)

  type(array_descriptor_t), intent(in) :: x_knot
  real(rp), pointer :: f_x_knot(:)
  real(c_double), pointer :: f_x_knot_ptr(:)
  real(c_double) :: x  ! 0D_NOT_real
  integer(c_int) :: ix0  ! 0D_NOT_integer
  logical(c_bool), optional :: strict  ! 0D_NOT_logical
  logical, target :: f_strict
  logical, pointer :: f_strict_ptr
  logical(c_bool), optional :: print_err  ! 0D_NOT_logical
  logical, target :: f_print_err
  logical, pointer :: f_print_err_ptr
  logical(c_bool) :: ok  ! 0D_NOT_logical
  !! general array (1D_NOT_real) in
  if (c_associated(x_knot%data_ptr)) then
    call c_f_pointer(x_knot%data_ptr, f_x_knot_ptr, [x_knot%dims(1)])
    f_x_knot => f_x_knot_ptr
  else
    f_x_knot => null()
  endif
  call opt_logical_in(strict, f_strict, f_strict_ptr)
  call opt_logical_in(print_err, f_print_err, f_print_err_ptr)
  ok = bracket_index_for_spline(f_x_knot, x, ix0, f_strict_ptr, f_print_err_ptr)

end subroutine
subroutine fortran_calc_file_number (file_name, num_in, num_out, err_flag) bind(c)

  character(kind=c_char) :: file_name(*)
  character(len=4096), target :: f_file_name
  integer(c_int) :: num_in  ! 0D_NOT_integer
  integer(c_int) :: num_out  ! 0D_NOT_integer
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call to_f_str(file_name, f_file_name)
  f_err_flag = err_flag
  call calc_file_number(f_file_name, num_in, num_out, f_err_flag)

end subroutine
subroutine fortran_celbd (mc, elb, eld) bind(c)

  real(c_double) :: mc  ! 0D_NOT_real
  real(c_double) :: elb  ! 0D_NOT_real
  real(c_double) :: eld  ! 0D_NOT_real
  call celbd(mc, elb, eld)

end subroutine
subroutine fortran_cesr_getarg (i_arg, arg) bind(c)

  integer(c_int) :: i_arg  ! 0D_NOT_integer
  character(kind=c_char) :: arg(*)
  character(len=4096), target :: f_arg
  call cesr_getarg(i_arg, f_arg)

  call to_c_str(f_arg, arg)
end subroutine
subroutine fortran_cesr_iargc (func_retval__) bind(c)

  integer(c_int) :: func_retval__  ! 0D_NOT_integer
  func_retval__ = cesr_iargc()

end subroutine
subroutine fortran_change_file_number (file_name, change) bind(c)

  character(kind=c_char) :: file_name(*)
  character(len=4096), target :: f_file_name
  integer(c_int) :: change  ! 0D_NOT_integer
  call to_f_str(file_name, f_file_name)
  call change_file_number(f_file_name, change)

end subroutine
subroutine fortran_charge_of (species, default_, charge) bind(c)

  integer(c_int) :: species  ! 0D_NOT_integer
  integer(c_int), optional :: default_  ! 0D_NOT_integer
  integer(c_int) :: charge  ! 0D_NOT_integer
  charge = charge_of(species, default_)

end subroutine
subroutine fortran_charge_to_mass_of (species, charge_mass_ratio) bind(c)

  integer(c_int) :: species  ! 0D_NOT_integer
  real(c_double) :: charge_mass_ratio  ! 0D_NOT_real
  charge_mass_ratio = charge_to_mass_of(species)

end subroutine
subroutine fortran_coarse_frequency_estimate (data, error, frequency) bind(c)

  type(array_descriptor_t), intent(in) :: data
  real(rp), pointer :: f_data(:)
  real(c_double), pointer :: f_data_ptr(:)
  logical(c_bool), optional :: error  ! 0D_NOT_logical
  logical, target :: f_error
  logical, pointer :: f_error_ptr
  real(c_double) :: frequency  ! 0D_NOT_real
  !! general array (1D_NOT_real) in
  if (c_associated(data%data_ptr)) then
    call c_f_pointer(data%data_ptr, f_data_ptr, [data%dims(1)])
    f_data => f_data_ptr
  else
    f_data => null()
  endif
  call opt_logical_in(error, f_error, f_error_ptr)
  frequency = coarse_frequency_estimate(f_data, f_error_ptr)

end subroutine
subroutine fortran_complex_error_function (wr, wi, zr, zi) bind(c)

  real(c_double) :: wr  ! 0D_NOT_real
  real(c_double) :: wi  ! 0D_NOT_real
  real(c_double) :: zr  ! 0D_NOT_real
  real(c_double) :: zi  ! 0D_NOT_real
  call complex_error_function(wr, wi, zr, zi)

end subroutine
subroutine fortran_cos_one (angle, cos1) bind(c)

  real(c_double) :: angle  ! 0D_NOT_real
  real(c_double) :: cos1  ! 0D_NOT_real
  cos1 = cos_one(angle)

end subroutine
subroutine fortran_cosc (x, nd, y) bind(c)

  real(c_double) :: x  ! 0D_NOT_real
  integer(c_int), optional :: nd  ! 0D_NOT_integer
  real(c_double) :: y  ! 0D_NOT_real
  y = cosc(x, nd)

end subroutine
subroutine fortran_count_at_index (bin_data, index, c) bind(c)

  use bin_mod, only: bin_struct
  type(c_ptr), value :: bin_data  ! 0D_NOT_type
  type(bin_struct), pointer :: f_bin_data
  integer(c_int) :: index  ! 0D_NOT_integer
  real(c_double) :: c  ! 0D_NOT_real
  call c_f_pointer(bin_data, f_bin_data)
  c = count_at_index(f_bin_data, index)

end subroutine
subroutine fortran_create_a_spline (r0, r1, slope0, slope1, spline) bind(c)

  use spline_mod, only: spline_struct
  type(array_descriptor_t), intent(in) :: r0
  real(rp), pointer :: f_r0(:)
  real(c_double), pointer :: f_r0_ptr(:)
  type(array_descriptor_t), intent(in) :: r1
  real(rp), pointer :: f_r1(:)
  real(c_double), pointer :: f_r1_ptr(:)
  real(c_double) :: slope0  ! 0D_NOT_real
  real(c_double) :: slope1  ! 0D_NOT_real
  type(c_ptr), value :: spline  ! 0D_NOT_type
  type(spline_struct), pointer :: f_spline
  !! general array (1D_NOT_real) in
  if (c_associated(r0%data_ptr)) then
    call c_f_pointer(r0%data_ptr, f_r0_ptr, [r0%dims(1)])
    f_r0 => f_r0_ptr
  else
    f_r0 => null()
  endif
  !! general array (1D_NOT_real) in
  if (c_associated(r1%data_ptr)) then
    call c_f_pointer(r1%data_ptr, f_r1_ptr, [r1%dims(1)])
    f_r1 => f_r1_ptr
  else
    f_r1 => null()
  endif
  call c_f_pointer(spline, f_spline)
  f_spline = create_a_spline(f_r0, f_r1, slope0, slope1)

end subroutine
subroutine fortran_cross_product (a, b, c) bind(c)

  type(array_descriptor_t), intent(in) :: a
  real(rp), pointer :: f_a(:)
  real(c_double), pointer :: f_a_ptr(:)
  type(array_descriptor_t), intent(in) :: b
  real(rp), pointer :: f_b(:)
  real(c_double), pointer :: f_b_ptr(:)
  type(array_descriptor_t), intent(in) :: c
  real(rp) :: f_c(3)
  real(c_double), pointer :: f_c_ptr(:)
  !! general array (1D_NOT_real) in
  if (c_associated(a%data_ptr)) then
    call c_f_pointer(a%data_ptr, f_a_ptr, [a%dims(1)])
    f_a => f_a_ptr
  else
    f_a => null()
  endif
  !! general array (1D_NOT_real) in
  if (c_associated(b%data_ptr)) then
    call c_f_pointer(b%data_ptr, f_b_ptr, [b%dims(1)])
    f_b => f_b_ptr
  else
    f_b => null()
  endif
  !! general array (1D_NOT_real) out
  if (c_associated(c%data_ptr)) then
    call c_f_pointer(c%data_ptr, f_c_ptr, [c%dims(1)])
    ! output-only
  else
    f_c_ptr => null()
  endif
  f_c = cross_product(f_a, f_b)

  ! out: f_c 1D_NOT_real
  if (c_associated(c%data_ptr)) then
    call c_f_pointer(c%data_ptr, f_c_ptr, [c%dims(1)])
    f_c_ptr = f_c(:)
  endif
end subroutine
subroutine fortran_date_and_time_stamp (string, numeric_month, include_zone) bind(c)

  character(kind=c_char) :: string(*)
  character(len=4096), target :: f_string
  logical(c_bool), optional :: numeric_month  ! 0D_NOT_logical
  logical, target :: f_numeric_month
  logical, pointer :: f_numeric_month_ptr
  logical(c_bool), optional :: include_zone  ! 0D_NOT_logical
  logical, target :: f_include_zone
  logical, pointer :: f_include_zone_ptr
  call to_f_str(string, f_string)
  call opt_logical_in(numeric_month, f_numeric_month, f_numeric_month_ptr)
  call opt_logical_in(include_zone, f_include_zone, f_include_zone_ptr)
  call date_and_time_stamp(f_string, f_numeric_month_ptr, f_include_zone_ptr)

end subroutine
subroutine fortran_destfixedwindowls (id) bind(c)

  integer(c_int) :: id  ! 0D_NOT_integer
  call destfixedwindowls(id)

end subroutine
subroutine fortran_detab (str) bind(c)

  character(kind=c_char) :: str(*)
  character(len=4096), target :: f_str
  call to_f_str(str, f_str)
  call detab(f_str)

end subroutine
subroutine fortran_display_size_and_resolution (ix_screen, x_size, y_size, x_res, y_res, x_pix, &
    y_pix) bind(c)

  integer(c_int) :: ix_screen  ! 0D_NOT_integer
  real(c_double) :: x_size  ! 0D_NOT_real
  real(c_double) :: y_size  ! 0D_NOT_real
  real(c_double) :: x_res  ! 0D_NOT_real
  real(c_double) :: y_res  ! 0D_NOT_real
  integer(c_int), optional :: x_pix  ! 0D_NOT_integer
  integer(c_int), optional :: y_pix  ! 0D_NOT_integer
  call display_size_and_resolution(ix_screen, x_size, y_size, x_res, y_res, x_pix, y_pix)

end subroutine
subroutine fortran_dj_bessel (m, arg, dj_bes) bind(c)

  integer(c_int) :: m  ! 0D_NOT_integer
  real(c_double) :: arg  ! 0D_NOT_real
  real(c_double) :: dj_bes  ! 0D_NOT_real
  dj_bes = dj_bessel(m, arg)

end subroutine
subroutine fortran_djb_hash (str, old_hash, hash) bind(c)

  character(kind=c_char) :: str(*)
  character(len=4096), target :: f_str
  integer(c_int), optional :: old_hash  ! 0D_NOT_integer
  integer(c_int) :: hash  ! 0D_NOT_integer
  call to_f_str(str, f_str)
  hash = djb_hash(f_str, old_hash)

end subroutine
subroutine fortran_djb_str_hash (in_str, hash_str) bind(c)

  character(kind=c_char) :: in_str(*)
  character(len=4096), target :: f_in_str
  character(kind=c_char) :: hash_str(*)
  character(len=4096), target :: f_hash_str
  call to_f_str(in_str, f_in_str)
  f_hash_str = djb_str_hash(f_in_str)

  call to_c_str(f_hash_str, hash_str)
end subroutine
subroutine fortran_downcase_string (string) bind(c)

  character(kind=c_char) :: string(*)
  character(len=4096), target :: f_string
  call to_f_str(string, f_string)
  call downcase_string(f_string)

end subroutine
subroutine fortran_elbd (phi, phic, mc, b, d) bind(c)

  real(c_double) :: phi  ! 0D_NOT_real
  real(c_double) :: phic  ! 0D_NOT_real
  real(c_double) :: mc  ! 0D_NOT_real
  real(c_double) :: b  ! 0D_NOT_real
  real(c_double) :: d  ! 0D_NOT_real
  call elbd(phi, phic, mc, b, d)

end subroutine
subroutine fortran_elcbd (c0, mc, b, dx) bind(c)

  real(c_double) :: c0  ! 0D_NOT_real
  real(c_double) :: mc  ! 0D_NOT_real
  real(c_double) :: b  ! 0D_NOT_real
  real(c_double) :: dx  ! 0D_NOT_real
  call elcbd(c0, mc, b, dx)

end subroutine
subroutine fortran_ellipinc (phi, m, ellipkinc, ellipeinc) bind(c)

  real(c_double) :: phi  ! 0D_NOT_real
  real(c_double) :: m  ! 0D_NOT_real
  real(c_double) :: ellipkinc  ! 0D_NOT_real
  real(c_double) :: ellipeinc  ! 0D_NOT_real
  call ellipinc(phi, m, ellipkinc, ellipeinc)

end subroutine
subroutine fortran_elsbd (s0, mc, b, d) bind(c)

  real(c_double) :: s0  ! 0D_NOT_real
  real(c_double) :: mc  ! 0D_NOT_real
  real(c_double) :: b  ! 0D_NOT_real
  real(c_double) :: d  ! 0D_NOT_real
  call elsbd(s0, mc, b, d)

end subroutine
subroutine fortran_end_akima_spline_calc (spline, which_end) bind(c)

  use spline_mod, only: spline_struct
  type(array_descriptor_t), intent(in) :: spline
  type(spline_struct), pointer :: f_spline(:)
  type(spline_struct), pointer :: f_spline_ptr(:)
  integer(c_int) :: which_end  ! 0D_NOT_integer
  !! type array (1D_NOT_type)
  if (c_associated(spline%data_ptr)) then
    call c_f_pointer(spline%data_ptr, f_spline_ptr, [spline%dims(1)])
    f_spline => f_spline_ptr
  else
    f_spline => null()
  endif
  call end_akima_spline_calc(f_spline, which_end)

end subroutine
subroutine fortran_err_exit (err_str) bind(c)

  character(kind=c_char), optional :: err_str(*)
  character(len=4096), target :: f_err_str
  character(len=4096), pointer :: f_err_str_call_ptr
  call opt_str_in(err_str, f_err_str, f_err_str_call_ptr, .true.)
  call err_exit(f_err_str_call_ptr)

end subroutine
subroutine fortran_factorial (n, fact) bind(c)

  integer(c_int) :: n  ! 0D_NOT_integer
  real(c_double) :: fact  ! 0D_NOT_real
  fact = factorial(n)

end subroutine
subroutine fortran_faddeeva_function (z, w, dw) bind(c)

  type(array_descriptor_t), intent(in) :: z
  real(rp) :: f_z(2)
  real(c_double), pointer :: f_z_ptr(:)
  type(array_descriptor_t), intent(in) :: w
  real(rp) :: f_w(2)
  real(c_double), pointer :: f_w_ptr(:)
  type(array_descriptor_t), intent(in) :: dw
  real(rp) :: f_dw(2,2)
  real(c_double), pointer :: f_dw_ptr(:)
  !! general array (1D_NOT_real) inout
  if (c_associated(z%data_ptr)) then
    call c_f_pointer(z%data_ptr, f_z_ptr, [z%dims(1)])
    f_z = f_z_ptr(:)
  else
    f_z_ptr => null()
  endif
  !! general array (1D_NOT_real) inout
  if (c_associated(w%data_ptr)) then
    call c_f_pointer(w%data_ptr, f_w_ptr, [w%dims(1)])
    f_w = f_w_ptr(:)
  else
    f_w_ptr => null()
  endif
  !! general array (2D_NOT_real) inout
  if (c_associated(dw%data_ptr)) then
    call c_f_pointer(dw%data_ptr, f_dw_ptr, [product(dw%dims(1:dw%rank))])
    call vec2mat(f_dw_ptr, f_dw)
  else
    f_dw_ptr => null()
  endif
  call faddeeva_function(f_z, f_w, f_dw)

end subroutine
subroutine fortran_fft_1d (arr, isign) bind(c)

  type(array_descriptor_t), intent(in) :: arr
  complex(rp), pointer :: f_arr(:)
  complex(c_double_complex), pointer :: f_arr_ptr(:)
  integer(c_int) :: isign  ! 0D_NOT_integer
  !! general array (1D_NOT_complex) inout
  if (c_associated(arr%data_ptr)) then
    call c_f_pointer(arr%data_ptr, f_arr_ptr, [arr%dims(1)])
    f_arr => f_arr_ptr
  else
    f_arr => null()
  endif
  call fft_1d(f_arr, isign)

end subroutine
subroutine fortran_file_directorizer (in_file, out_file, directory, add_switch) bind(c)

  character(kind=c_char) :: in_file(*)
  character(len=4096), target :: f_in_file
  character(kind=c_char) :: out_file(*)
  character(len=4096), target :: f_out_file
  character(kind=c_char) :: directory(*)
  character(len=4096), target :: f_directory
  logical(c_bool) :: add_switch  ! 0D_NOT_logical
  logical :: f_add_switch
  call to_f_str(in_file, f_in_file)
  call to_f_str(out_file, f_out_file)
  call to_f_str(directory, f_directory)
  f_add_switch = add_switch
  call file_directorizer(f_in_file, f_out_file, f_directory, f_add_switch)

end subroutine
subroutine fortran_file_get (string, dflt_file_name, file_name) bind(c)

  character(kind=c_char) :: string(*)
  character(len=4096), target :: f_string
  character(kind=c_char) :: dflt_file_name(*)
  character(len=4096), target :: f_dflt_file_name
  character(kind=c_char) :: file_name(*)
  character(len=4096), target :: f_file_name
  call to_f_str(string, f_string)
  call to_f_str(dflt_file_name, f_dflt_file_name)
  call to_f_str(file_name, f_file_name)
  call file_get(f_string, f_dflt_file_name, f_file_name)

end subroutine
subroutine fortran_file_get_open (string, dflt_file_name, file_name, file_unit, readonly) &
    bind(c)

  character(kind=c_char) :: string(*)
  character(len=4096), target :: f_string
  character(kind=c_char) :: dflt_file_name(*)
  character(len=4096), target :: f_dflt_file_name
  character(kind=c_char) :: file_name(*)
  character(len=4096), target :: f_file_name
  integer(c_int) :: file_unit  ! 0D_NOT_integer
  logical(c_bool) :: readonly  ! 0D_NOT_logical
  logical :: f_readonly
  call to_f_str(string, f_string)
  call to_f_str(dflt_file_name, f_dflt_file_name)
  call to_f_str(file_name, f_file_name)
  f_readonly = readonly
  call file_get_open(f_string, f_dflt_file_name, f_file_name, file_unit, f_readonly)

end subroutine
subroutine fortran_file_suffixer (in_file_name, out_file_name, suffix, add_switch) bind(c)

  character(kind=c_char) :: in_file_name(*)
  character(len=4096), target :: f_in_file_name
  character(kind=c_char) :: out_file_name(*)
  character(len=4096), target :: f_out_file_name
  character(kind=c_char) :: suffix(*)
  character(len=4096), target :: f_suffix
  logical(c_bool) :: add_switch  ! 0D_NOT_logical
  logical :: f_add_switch
  call to_f_str(in_file_name, f_in_file_name)
  call to_f_str(out_file_name, f_out_file_name)
  call to_f_str(suffix, f_suffix)
  f_add_switch = add_switch
  call file_suffixer(f_in_file_name, f_out_file_name, f_suffix, f_add_switch)

end subroutine
subroutine fortran_find_location_int (arr, value, ix_match) bind(c)

  type(array_descriptor_t), intent(in) :: arr
  integer, pointer :: f_arr(:)
  integer(c_int), pointer :: f_arr_ptr(:)
  integer(c_int) :: value  ! 0D_NOT_integer
  integer(c_int) :: ix_match  ! 0D_NOT_integer
  !! general array (1D_NOT_integer) inout
  if (c_associated(arr%data_ptr)) then
    call c_f_pointer(arr%data_ptr, f_arr_ptr, [arr%dims(1)])
    f_arr => f_arr_ptr
  else
    f_arr => null()
  endif
  ix_match = find_location(f_arr, value)

end subroutine
subroutine fortran_find_location_logic (arr, value, ix_match) bind(c)

  type(c_ptr), intent(in), value :: arr
  type(logical_container_alloc), pointer :: f_arr
  logical(c_bool) :: value  ! 0D_NOT_logical
  logical :: f_value
  integer(c_int) :: ix_match  ! 0D_NOT_integer
  nullify(f_arr)
  if (c_associated(arr))   call c_f_pointer(arr, f_arr)
  f_value = value
  ix_match = find_location(f_arr%data, f_value)

end subroutine
subroutine fortran_find_location_real (arr, value, ix_match) bind(c)

  type(array_descriptor_t), intent(in) :: arr
  real(rp), pointer :: f_arr(:)
  real(c_double), pointer :: f_arr_ptr(:)
  real(c_double) :: value  ! 0D_NOT_real
  integer(c_int) :: ix_match  ! 0D_NOT_integer
  !! general array (1D_NOT_real) in
  if (c_associated(arr%data_ptr)) then
    call c_f_pointer(arr%data_ptr, f_arr_ptr, [arr%dims(1)])
    f_arr => f_arr_ptr
  else
    f_arr => null()
  endif
  ix_match = find_location(f_arr, value)

end subroutine
subroutine fortran_find_location_str (arr, value, ix_match) bind(c)

  type(c_ptr), intent(in), value :: arr
  type(character_container_alloc), pointer :: f_arr
  character(200), allocatable :: f_arr_local(:)
  character(kind=c_char) :: value(*)
  character(len=4096), target :: f_value
  integer(c_int) :: ix_match  ! 0D_NOT_integer
  nullify(f_arr)
  if (c_associated(arr))   call c_f_pointer(arr, f_arr)
  if (associated(f_arr)) then
    if (allocated(f_arr%data)) then
      allocate(f_arr_local, mold=f_arr%data)
      f_arr_local = f_arr%data
    endif
  endif
  call to_f_str(value, f_value)
  ix_match = find_location(f_arr_local, f_value)

  !! copy allocatable character result into container
  if (associated(f_arr)) then
    if (allocated(f_arr_local)) then
      if (allocated(f_arr%data)) deallocate(f_arr%data)
      allocate(f_arr%data, source=f_arr_local)
    endif
  endif
end subroutine
subroutine fortran_fine_frequency_estimate (data, frequency) bind(c)

  type(array_descriptor_t), intent(in) :: data
  real(rp), pointer :: f_data(:)
  real(c_double), pointer :: f_data_ptr(:)
  real(c_double) :: frequency  ! 0D_NOT_real
  !! general array (1D_NOT_real) in
  if (c_associated(data%data_ptr)) then
    call c_f_pointer(data%data_ptr, f_data_ptr, [data%dims(1)])
    f_data => f_data_ptr
  else
    f_data => null()
  endif
  frequency = fine_frequency_estimate(f_data)

end subroutine
subroutine fortran_fixedwindowls (ynew, id, z) bind(c)

  real(c_double) :: ynew  ! 0D_NOT_real
  integer(c_int) :: id  ! 0D_NOT_integer
  real(c_double) :: z  ! 0D_NOT_real
  z = fixedwindowls(ynew, id)

end subroutine
subroutine fortran_fourier_amplitude (data, frequency, cos_amp, sin_amp, dcos_amp, dsin_amp) &
    bind(c)

  type(array_descriptor_t), intent(in) :: data
  real(rp), pointer :: f_data(:)
  real(c_double), pointer :: f_data_ptr(:)
  real(c_double) :: frequency  ! 0D_NOT_real
  real(c_double) :: cos_amp  ! 0D_NOT_real
  real(c_double) :: sin_amp  ! 0D_NOT_real
  real(c_double) :: dcos_amp  ! 0D_NOT_real
  real(c_double) :: dsin_amp  ! 0D_NOT_real
  !! general array (1D_NOT_real) in
  if (c_associated(data%data_ptr)) then
    call c_f_pointer(data%data_ptr, f_data_ptr, [data%dims(1)])
    f_data => f_data_ptr
  else
    f_data => null()
  endif
  call fourier_amplitude(f_data, frequency, cos_amp, sin_amp, dcos_amp, dsin_amp)

end subroutine
subroutine fortran_gelbd (phi, mc, elb, eld) bind(c)

  real(c_double) :: phi  ! 0D_NOT_real
  real(c_double) :: mc  ! 0D_NOT_real
  real(c_double) :: elb  ! 0D_NOT_real
  real(c_double) :: eld  ! 0D_NOT_real
  call gelbd(phi, mc, elb, eld)

end subroutine
subroutine fortran_gen_complete_elliptic (kc, p, c, s, err_tol, value) bind(c)

  real(c_double) :: kc  ! 0D_NOT_real
  real(c_double) :: p  ! 0D_NOT_real
  real(c_double) :: c  ! 0D_NOT_real
  real(c_double) :: s  ! 0D_NOT_real
  real(c_double), optional :: err_tol  ! 0D_NOT_real
  real(c_double) :: value  ! 0D_NOT_real
  value = gen_complete_elliptic(kc, p, c, s, err_tol)

end subroutine
subroutine fortran_general_bin_count (bin_data, ix1, ix2, ix3, count) bind(c)

  use bin_mod, only: general_bin_struct
  type(c_ptr), value :: bin_data  ! 0D_NOT_type
  type(general_bin_struct), pointer :: f_bin_data
  integer(c_int) :: ix1  ! 0D_NOT_integer
  integer(c_int), optional :: ix2  ! 0D_NOT_integer
  integer(c_int), optional :: ix3  ! 0D_NOT_integer
  real(c_double) :: count  ! 0D_NOT_real
  call c_f_pointer(bin_data, f_bin_data)
  count = general_bin_count(f_bin_data, ix1, ix2, ix3)

end subroutine
subroutine fortran_general_bin_index (bin_data, ix1, ix2, ix3, index) bind(c)

  use bin_mod, only: general_bin_struct
  type(c_ptr), value :: bin_data  ! 0D_NOT_type
  type(general_bin_struct), pointer :: f_bin_data
  integer(c_int) :: ix1  ! 0D_NOT_integer
  integer(c_int), optional :: ix2  ! 0D_NOT_integer
  integer(c_int), optional :: ix3  ! 0D_NOT_integer
  integer(c_int) :: index  ! 0D_NOT_integer
  call c_f_pointer(bin_data, f_bin_data)
  index = general_bin_index(f_bin_data, ix1, ix2, ix3)

end subroutine
subroutine fortran_general_bin_index_in_bounds (bin_data, ix1, ix2, ix3, in_bounds) bind(c)

  use bin_mod, only: general_bin_struct
  type(c_ptr), value :: bin_data  ! 0D_NOT_type
  type(general_bin_struct), pointer :: f_bin_data
  integer(c_int) :: ix1  ! 0D_NOT_integer
  integer(c_int), optional :: ix2  ! 0D_NOT_integer
  integer(c_int), optional :: ix3  ! 0D_NOT_integer
  logical(c_bool) :: in_bounds  ! 0D_NOT_logical
  call c_f_pointer(bin_data, f_bin_data)
  in_bounds = general_bin_index_in_bounds(f_bin_data, ix1, ix2, ix3)

end subroutine
subroutine fortran_get_a_char (this_char, wait, ignore_this) bind(c)

  character(kind=c_char) :: this_char(*)
  character(len=4096), target :: f_this_char
  logical(c_bool) :: wait  ! 0D_NOT_logical
  logical :: f_wait
  type(c_ptr), intent(in), value :: ignore_this
  type(character_container_alloc), pointer :: f_ignore_this
  character(200), allocatable :: f_ignore_this_local(:)
  f_wait = wait
  nullify(f_ignore_this)
  if (c_associated(ignore_this))   call c_f_pointer(ignore_this, f_ignore_this)
  if (associated(f_ignore_this)) then
    if (allocated(f_ignore_this%data)) then
      allocate(f_ignore_this_local, mold=f_ignore_this%data)
      f_ignore_this_local = f_ignore_this%data
    endif
  endif
  call get_a_char(f_this_char, f_wait, f_ignore_this_local)

  call to_c_str(f_this_char, this_char)
  !! copy allocatable character result into container
  if (associated(f_ignore_this)) then
    if (allocated(f_ignore_this_local)) then
      if (allocated(f_ignore_this%data)) deallocate(f_ignore_this%data)
      allocate(f_ignore_this%data, source=f_ignore_this_local)
    endif
  endif
end subroutine
subroutine fortran_get_file_number (file_name, cnum_in, num_out, err_flag) bind(c)

  character(kind=c_char) :: file_name(*)
  character(len=4096), target :: f_file_name
  character(kind=c_char) :: cnum_in(*)
  character(len=4096), target :: f_cnum_in
  integer(c_int) :: num_out  ! 0D_NOT_integer
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call to_f_str(file_name, f_file_name)
  call to_f_str(cnum_in, f_cnum_in)
  f_err_flag = err_flag
  call get_file_number(f_file_name, f_cnum_in, num_out, f_err_flag)

end subroutine
subroutine fortran_get_file_time_stamp (file, time_stamp) bind(c)

  character(kind=c_char) :: file(*)
  character(len=4096), target :: f_file
  character(kind=c_char) :: time_stamp(*)
  character(len=4096), target :: f_time_stamp
  call to_f_str(file, f_file)
  call to_f_str(time_stamp, f_time_stamp)
  call get_file_time_stamp(f_file, f_time_stamp)

end subroutine
subroutine fortran_get_tty_char (this_char, wait, flush) bind(c)

  character(kind=c_char) :: this_char(*)
  character(len=4096), target :: f_this_char
  logical(c_bool) :: wait  ! 0D_NOT_logical
  logical :: f_wait
  logical(c_bool) :: flush  ! 0D_NOT_logical
  logical :: f_flush
  f_wait = wait
  f_flush = flush
  call get_tty_char(f_this_char, f_wait, f_flush)

  call to_c_str(f_this_char, this_char)
end subroutine
subroutine fortran_hanhan (N, hh) bind(c)

  integer(c_int) :: N  ! 0D_NOT_integer
  type(array_descriptor_t), intent(in) :: hh
  real(rp), pointer :: f_hh(:)
  real(c_double), pointer :: f_hh_ptr(:)
  !! general array (1D_NOT_real) inout
  if (c_associated(hh%data_ptr)) then
    call c_f_pointer(hh%data_ptr, f_hh_ptr, [hh%dims(1)])
    f_hh => f_hh_ptr
  else
    f_hh => null()
  endif
  call hanhan(N, f_hh)

end subroutine
subroutine fortran_i_bessel (m, arg, i_bes) bind(c)

  integer(c_int) :: m  ! 0D_NOT_integer
  real(c_double) :: arg  ! 0D_NOT_real
  real(c_double) :: i_bes  ! 0D_NOT_real
  i_bes = i_bessel(m, arg)

end subroutine
subroutine fortran_i_bessel_extended (m, arg, i_bes) bind(c)

  integer(c_int) :: m  ! 0D_NOT_integer
  real(c_double) :: arg  ! 0D_NOT_real
  complex(c_double_complex) :: i_bes  ! 0D_NOT_complex
  i_bes = i_bessel_extended(m, arg)

end subroutine
subroutine fortran_increment_file_number (file_name, digits, number, cnumber) bind(c)

  character(kind=c_char) :: file_name(*)
  character(len=4096), target :: f_file_name
  integer(c_int) :: digits  ! 0D_NOT_integer
  integer(c_int) :: number  ! 0D_NOT_integer
  character(kind=c_char) :: cnumber(*)
  character(len=4096), target :: f_cnumber
  call to_f_str(file_name, f_file_name)
  call to_f_str(cnumber, f_cnumber)
  call increment_file_number(f_file_name, digits, number, f_cnumber)

end subroutine
subroutine fortran_index_nocase (string1, string2, indx) bind(c)

  character(kind=c_char) :: string1(*)
  character(len=4096), target :: f_string1
  character(kind=c_char) :: string2(*)
  character(len=4096), target :: f_string2
  integer(c_int) :: indx  ! 0D_NOT_integer
  call to_f_str(string1, f_string1)
  call to_f_str(string2, f_string2)
  indx = index_nocase(f_string1, f_string2)

end subroutine
subroutine fortran_initfixedwindowls (N, dt, order, der, id) bind(c)

  integer(c_int) :: N  ! 0D_NOT_integer
  real(c_double) :: dt  ! 0D_NOT_real
  integer(c_int) :: order  ! 0D_NOT_integer
  integer(c_int) :: der  ! 0D_NOT_integer
  integer(c_int) :: id  ! 0D_NOT_integer
  id = initfixedwindowls(N, dt, order, der)

end subroutine
subroutine fortran_initial_lmdif () bind(c)

  call initial_lmdif()

end subroutine
subroutine fortran_int_str (int_, width, str) bind(c)

  integer(c_int) :: int_  ! 0D_NOT_integer
  integer(c_int), optional :: width  ! 0D_NOT_integer
  character(kind=c_char) :: str(*)
  character(len=4096), target :: f_str
  f_str = int_str(int_, width)

  call to_c_str(f_str, str)
end subroutine
subroutine fortran_interpolated_fft (cdata, calc_ok, opt_dump_spectrum, opt_dump_index, &
    this_fft) bind(c)

  type(array_descriptor_t), intent(in) :: cdata
  complex(rp), pointer :: f_cdata(:)
  complex(c_double_complex), pointer :: f_cdata_ptr(:)
  logical(c_bool) :: calc_ok  ! 0D_NOT_logical
  logical :: f_calc_ok
  integer(c_int), optional :: opt_dump_spectrum  ! 0D_NOT_integer
  integer(c_int), optional :: opt_dump_index  ! 0D_NOT_integer
  real(c_double) :: this_fft  ! 0D_NOT_real
  !! general array (1D_NOT_complex) inout
  if (c_associated(cdata%data_ptr)) then
    call c_f_pointer(cdata%data_ptr, f_cdata_ptr, [cdata%dims(1)])
    f_cdata => f_cdata_ptr
  else
    f_cdata => null()
  endif
  f_calc_ok = calc_ok
  this_fft = interpolated_fft(f_cdata, f_calc_ok, opt_dump_spectrum, opt_dump_index)

end subroutine
subroutine fortran_interpolated_fft_gsl (cdata, calc_ok, opt_dump_spectrum, opt_dump_index, &
    this_fft) bind(c)

  type(array_descriptor_t), intent(in) :: cdata
  complex(rp), pointer :: f_cdata(:)
  complex(c_double_complex), pointer :: f_cdata_ptr(:)
  logical(c_bool) :: calc_ok  ! 0D_NOT_logical
  logical :: f_calc_ok
  integer(c_int), optional :: opt_dump_spectrum  ! 0D_NOT_integer
  integer(c_int), optional :: opt_dump_index  ! 0D_NOT_integer
  real(c_double) :: this_fft  ! 0D_NOT_real
  !! general array (1D_NOT_complex) inout
  if (c_associated(cdata%data_ptr)) then
    call c_f_pointer(cdata%data_ptr, f_cdata_ptr, [cdata%dims(1)])
    f_cdata => f_cdata_ptr
  else
    f_cdata => null()
  endif
  f_calc_ok = calc_ok
  this_fft = interpolated_fft_gsl(f_cdata, f_calc_ok, opt_dump_spectrum, opt_dump_index)

end subroutine
subroutine fortran_is_alphabetic (string, valid_chars, is_alpha) bind(c)

  character(kind=c_char) :: string(*)
  character(len=4096), target :: f_string
  character(kind=c_char), optional :: valid_chars(*)
  character(len=4096), target :: f_valid_chars
  character(len=4096), pointer :: f_valid_chars_call_ptr
  logical(c_bool) :: is_alpha  ! 0D_NOT_logical
  call to_f_str(string, f_string)
  call opt_str_in(valid_chars, f_valid_chars, f_valid_chars_call_ptr, .true.)
  is_alpha = is_alphabetic(f_string, f_valid_chars_call_ptr)

end subroutine
subroutine fortran_is_decreasing_sequence (array, strict, is_decreasing) bind(c)

  type(array_descriptor_t), intent(in) :: array
  real(rp), pointer :: f_array(:)
  real(c_double), pointer :: f_array_ptr(:)
  logical(c_bool), optional :: strict  ! 0D_NOT_logical
  logical, target :: f_strict
  logical, pointer :: f_strict_ptr
  logical(c_bool) :: is_decreasing  ! 0D_NOT_logical
  !! general array (1D_NOT_real) in
  if (c_associated(array%data_ptr)) then
    call c_f_pointer(array%data_ptr, f_array_ptr, [array%dims(1)])
    f_array => f_array_ptr
  else
    f_array => null()
  endif
  call opt_logical_in(strict, f_strict, f_strict_ptr)
  is_decreasing = is_decreasing_sequence(f_array, f_strict_ptr)

end subroutine
subroutine fortran_is_false (param, this_false) bind(c)

  real(c_double) :: param  ! 0D_NOT_real
  logical(c_bool) :: this_false  ! 0D_NOT_logical
  this_false = is_false(param)

end subroutine
subroutine fortran_is_increasing_sequence (array, strict, is_increasing) bind(c)

  type(array_descriptor_t), intent(in) :: array
  real(rp), pointer :: f_array(:)
  real(c_double), pointer :: f_array_ptr(:)
  logical(c_bool), optional :: strict  ! 0D_NOT_logical
  logical, target :: f_strict
  logical, pointer :: f_strict_ptr
  logical(c_bool) :: is_increasing  ! 0D_NOT_logical
  !! general array (1D_NOT_real) in
  if (c_associated(array%data_ptr)) then
    call c_f_pointer(array%data_ptr, f_array_ptr, [array%dims(1)])
    f_array => f_array_ptr
  else
    f_array => null()
  endif
  call opt_logical_in(strict, f_strict, f_strict_ptr)
  is_increasing = is_increasing_sequence(f_array, f_strict_ptr)

end subroutine
subroutine fortran_is_integer (string, int_, delims, ix_word, valid) bind(c)

  character(kind=c_char) :: string(*)
  character(len=4096), target :: f_string
  integer(c_int), optional :: int_  ! 0D_NOT_integer
  character(kind=c_char), optional :: delims(*)
  character(len=4096), target :: f_delims
  character(len=4096), pointer :: f_delims_call_ptr
  integer(c_int), optional :: ix_word  ! 0D_NOT_integer
  logical(c_bool) :: valid  ! 0D_NOT_logical
  call to_f_str(string, f_string)
  call opt_str_in(delims, f_delims, f_delims_call_ptr, .true.)
  valid = is_integer(f_string, int_, f_delims_call_ptr, ix_word)

end subroutine
subroutine fortran_is_logical (string, ignore, valid) bind(c)

  character(kind=c_char) :: string(*)
  character(len=4096), target :: f_string
  logical(c_bool), optional :: ignore  ! 0D_NOT_logical
  logical, target :: f_ignore
  logical, pointer :: f_ignore_ptr
  logical(c_bool) :: valid  ! 0D_NOT_logical
  call to_f_str(string, f_string)
  call opt_logical_in(ignore, f_ignore, f_ignore_ptr)
  valid = is_logical(f_string, f_ignore_ptr)

end subroutine
subroutine fortran_is_real (string, ignore, real_num, valid) bind(c)

  character(kind=c_char) :: string(*)
  character(len=4096), target :: f_string
  logical(c_bool), optional :: ignore  ! 0D_NOT_logical
  logical, target :: f_ignore
  logical, pointer :: f_ignore_ptr
  real(c_double), optional :: real_num  ! 0D_NOT_real
  logical(c_bool) :: valid  ! 0D_NOT_logical
  call to_f_str(string, f_string)
  call opt_logical_in(ignore, f_ignore, f_ignore_ptr)
  valid = is_real(f_string, f_ignore_ptr, real_num)

end subroutine
subroutine fortran_is_subatomic_species (species, is_subatomic) bind(c)

  integer(c_int) :: species  ! 0D_NOT_integer
  logical(c_bool) :: is_subatomic  ! 0D_NOT_logical
  is_subatomic = is_subatomic_species(species)

end subroutine
subroutine fortran_is_true (param, this_true) bind(c)

  real(c_double) :: param  ! 0D_NOT_real
  logical(c_bool) :: this_true  ! 0D_NOT_logical
  this_true = is_true(param)

end subroutine
subroutine fortran_j_bessel (m, arg, j_bes) bind(c)

  integer(c_int) :: m  ! 0D_NOT_integer
  real(c_double) :: arg  ! 0D_NOT_real
  real(c_double) :: j_bes  ! 0D_NOT_real
  j_bes = j_bessel(m, arg)

end subroutine
subroutine fortran_linear_fit (x, y, n_data, a, b, sig_a, sig_b) bind(c)

  type(array_descriptor_t), intent(in) :: x
  real(rp), pointer :: f_x(:)
  real(c_double), pointer :: f_x_ptr(:)
  type(array_descriptor_t), intent(in) :: y
  real(rp), pointer :: f_y(:)
  real(c_double), pointer :: f_y_ptr(:)
  integer(c_int) :: n_data  ! 0D_NOT_integer
  real(c_double) :: a  ! 0D_NOT_real
  real(c_double) :: b  ! 0D_NOT_real
  real(c_double) :: sig_a  ! 0D_NOT_real
  real(c_double) :: sig_b  ! 0D_NOT_real
  !! general array (1D_NOT_real) inout
  if (c_associated(x%data_ptr)) then
    call c_f_pointer(x%data_ptr, f_x_ptr, [x%dims(1)])
    f_x => f_x_ptr
  else
    f_x => null()
  endif
  !! general array (1D_NOT_real) inout
  if (c_associated(y%data_ptr)) then
    call c_f_pointer(y%data_ptr, f_y_ptr, [y%dims(1)])
    f_y => f_y_ptr
  else
    f_y => null()
  endif
  call linear_fit(f_x, f_y, n_data, a, b, sig_a, sig_b)

end subroutine
subroutine fortran_linear_fit_2d (x, y, z, coef) bind(c)

  type(array_descriptor_t), intent(in) :: x
  real(rp), pointer :: f_x(:)
  real(c_double), pointer :: f_x_ptr(:)
  type(array_descriptor_t), intent(in) :: y
  real(rp), pointer :: f_y(:)
  real(c_double), pointer :: f_y_ptr(:)
  type(array_descriptor_t), intent(in) :: z
  real(rp), pointer :: f_z(:)
  real(c_double), pointer :: f_z_ptr(:)
  type(array_descriptor_t), intent(in) :: coef
  real(rp) :: f_coef(3)
  real(c_double), pointer :: f_coef_ptr(:)
  !! general array (1D_NOT_real) in
  if (c_associated(x%data_ptr)) then
    call c_f_pointer(x%data_ptr, f_x_ptr, [x%dims(1)])
    f_x => f_x_ptr
  else
    f_x => null()
  endif
  !! general array (1D_NOT_real) in
  if (c_associated(y%data_ptr)) then
    call c_f_pointer(y%data_ptr, f_y_ptr, [y%dims(1)])
    f_y => f_y_ptr
  else
    f_y => null()
  endif
  !! general array (1D_NOT_real) in
  if (c_associated(z%data_ptr)) then
    call c_f_pointer(z%data_ptr, f_z_ptr, [z%dims(1)])
    f_z => f_z_ptr
  else
    f_z => null()
  endif
  !! general array (1D_NOT_real) out
  if (c_associated(coef%data_ptr)) then
    call c_f_pointer(coef%data_ptr, f_coef_ptr, [coef%dims(1)])
    ! output-only
  else
    f_coef_ptr => null()
  endif
  call linear_fit_2d(f_x, f_y, f_z, f_coef)

  ! out: f_coef 1D_NOT_real
  if (c_associated(coef%data_ptr)) then
    call c_f_pointer(coef%data_ptr, f_coef_ptr, [coef%dims(1)])
    f_coef_ptr = f_coef(:)
  endif
end subroutine
subroutine fortran_logic_str (logic, str) bind(c)

  logical(c_bool) :: logic  ! 0D_NOT_logical
  logical :: f_logic
  character(kind=c_char) :: str(*)
  character(len=4096), target :: f_str
  f_logic = logic
  f_str = logic_str(f_logic)

  call to_c_str(f_str, str)
end subroutine
subroutine fortran_lunget (func_retval__) bind(c)

  integer(c_int) :: func_retval__  ! 0D_NOT_integer
  func_retval__ = lunget()

end subroutine
subroutine fortran_make_legal_comment (comment_in, comment_out) bind(c)

  character(kind=c_char) :: comment_in(*)
  character(len=4096), target :: f_comment_in
  character(kind=c_char) :: comment_out(*)
  character(len=4096), target :: f_comment_out
  call to_f_str(comment_in, f_comment_in)
  call to_f_str(comment_out, f_comment_out)
  call make_legal_comment(f_comment_in, f_comment_out)

end subroutine
subroutine fortran_mass_of (species, mass) bind(c)

  integer(c_int) :: species  ! 0D_NOT_integer
  real(c_double) :: mass  ! 0D_NOT_real
  mass = mass_of(species)

end subroutine
subroutine fortran_match_reg (str, pat, is_match) bind(c)

  character(kind=c_char) :: str(*)
  character(len=4096), target :: f_str
  character(kind=c_char) :: pat(*)
  character(len=4096), target :: f_pat
  logical(c_bool) :: is_match  ! 0D_NOT_logical
  call to_f_str(str, f_str)
  call to_f_str(pat, f_pat)
  is_match = match_reg(f_str, f_pat)

end subroutine
subroutine fortran_match_wild (string, template_, is_match) bind(c)

  character(kind=c_char) :: string(*)
  character(len=4096), target :: f_string
  character(kind=c_char) :: template_(*)
  character(len=4096), target :: f_template
  logical(c_bool) :: is_match  ! 0D_NOT_logical
  call to_f_str(string, f_string)
  call to_f_str(template_, f_template)
  is_match = match_wild(f_string, f_template)

end subroutine
subroutine fortran_match_word (string, names, ix, exact_case, can_abbreviate, matched_name) &
    bind(c)

  character(kind=c_char) :: string(*)
  character(len=4096), target :: f_string
  type(c_ptr), intent(in), value :: names
  type(character_container_alloc), pointer :: f_names
  character(200), allocatable :: f_names_local(:)
  integer(c_int) :: ix  ! 0D_NOT_integer
  logical(c_bool), optional :: exact_case  ! 0D_NOT_logical
  logical, target :: f_exact_case
  logical, pointer :: f_exact_case_ptr
  logical(c_bool), optional :: can_abbreviate  ! 0D_NOT_logical
  logical, target :: f_can_abbreviate
  logical, pointer :: f_can_abbreviate_ptr
  character(kind=c_char), optional :: matched_name(*)
  character(len=4096), target :: f_matched_name
  character(len=4096), pointer :: f_matched_name_call_ptr
  call to_f_str(string, f_string)
  nullify(f_names)
  if (c_associated(names))   call c_f_pointer(names, f_names)
  if (associated(f_names)) then
    if (allocated(f_names%data)) then
      allocate(f_names_local, mold=f_names%data)
      f_names_local = f_names%data
    endif
  endif
  call opt_logical_in(exact_case, f_exact_case, f_exact_case_ptr)
  call opt_logical_in(can_abbreviate, f_can_abbreviate, f_can_abbreviate_ptr)
  call opt_str_in(matched_name, f_matched_name, f_matched_name_call_ptr, .true.)
  call match_word(f_string, f_names_local, ix, f_exact_case_ptr, f_can_abbreviate_ptr, &
      f_matched_name_call_ptr)

  !! copy allocatable character result into container
  if (associated(f_names)) then
    if (allocated(f_names_local)) then
      if (allocated(f_names%data)) deallocate(f_names%data)
      allocate(f_names%data, source=f_names_local)
    endif
  endif
end subroutine
subroutine fortran_maximize_projection (seed, cdata, func_retval__) bind(c)

  real(c_double) :: seed  ! 0D_NOT_real
  type(array_descriptor_t), intent(in) :: cdata
  complex(rp), pointer :: f_cdata(:)
  complex(c_double_complex), pointer :: f_cdata_ptr(:)
  real(c_double) :: func_retval__  ! 0D_NOT_real
  !! general array (1D_NOT_complex) inout
  if (c_associated(cdata%data_ptr)) then
    call c_f_pointer(cdata%data_ptr, f_cdata_ptr, [cdata%dims(1)])
    f_cdata => f_cdata_ptr
  else
    f_cdata => null()
  endif
  func_retval__ = maximize_projection(seed, f_cdata)

end subroutine
subroutine fortran_milli_sleep (milli_sec) bind(c)

  integer(c_int) :: milli_sec  ! 0D_NOT_integer
  call milli_sleep(milli_sec)

end subroutine
subroutine fortran_modulo2_dp (x, amp, mod2) bind(c)

  real(c_double) :: x  ! 0D_NOT_real
  real(c_double) :: amp  ! 0D_NOT_real
  real(c_double) :: mod2  ! 0D_NOT_real
  mod2 = modulo2_dp(x, amp)

end subroutine
subroutine fortran_modulo2_int (x, amp, mod2) bind(c)

  integer(c_int) :: x  ! 0D_NOT_integer
  integer(c_int) :: amp  ! 0D_NOT_integer
  integer(c_int) :: mod2  ! 0D_NOT_integer
  mod2 = modulo2_int(x, amp)

end subroutine
subroutine fortran_modulo2_qp (x, amp, mod2) bind(c)

  real(c_double) :: x  ! 0D_NOT_real
  real(quadp) :: f_x
  real(c_double) :: amp  ! 0D_NOT_real
  real(quadp) :: f_amp
  real(c_double) :: mod2  ! 0D_NOT_real
  f_x = x
  f_amp = amp
  mod2 = modulo2_qp(f_x, f_amp)

end subroutine
subroutine fortran_modulo2_sp (x, amp, mod2) bind(c)

  real(c_double) :: x  ! 0D_NOT_real
  real(sp) :: f_x
  real(c_double) :: amp  ! 0D_NOT_real
  real(sp) :: f_amp
  real(c_double) :: mod2  ! 0D_NOT_real
  f_x = x
  f_amp = amp
  mod2 = modulo2_sp(f_x, f_amp)

end subroutine
subroutine fortran_molecular_components (molecule, component) bind(c)

  use sim_utils_struct, only: molecular_component_struct
  character(kind=c_char) :: molecule(*)
  character(len=4096), target :: f_molecule
  type(c_ptr), intent(in), value :: component
  type(molecular_component_struct_container_alloc), pointer :: f_component
  call to_f_str(molecule, f_molecule)
  nullify(f_component)
  if (c_associated(component))   call c_f_pointer(component, f_component)
  call molecular_components(f_molecule, f_component%data)

end subroutine
subroutine fortran_n_bins_automatic (n_data, n) bind(c)

  integer(c_int) :: n_data  ! 0D_NOT_integer
  integer(c_int) :: n  ! 0D_NOT_integer
  n = n_bins_automatic(n_data)

end subroutine
subroutine fortran_n_choose_k (n, k, nck) bind(c)

  integer(c_int) :: n  ! 0D_NOT_integer
  integer(c_int) :: k  ! 0D_NOT_integer
  real(c_double) :: nck  ! 0D_NOT_real
  nck = n_choose_k(n, k)

end subroutine
subroutine fortran_n_spline_create (deriv0, deriv1, x1, n_spline) bind(c)

  type(array_descriptor_t), intent(in) :: deriv0
  real(rp), pointer :: f_deriv0(:)
  real(c_double), pointer :: f_deriv0_ptr(:)
  type(array_descriptor_t), intent(in) :: deriv1
  real(rp), pointer :: f_deriv1(:)
  real(c_double), pointer :: f_deriv1_ptr(:)
  real(c_double) :: x1  ! 0D_NOT_real
  type(array_descriptor_t), intent(in) :: n_spline
  real(rp), pointer :: f_n_spline(:)
  real(c_double), pointer :: f_n_spline_ptr(:)
  !! general array (1D_NOT_real) in
  if (c_associated(deriv0%data_ptr)) then
    call c_f_pointer(deriv0%data_ptr, f_deriv0_ptr, [deriv0%dims(1)])
    f_deriv0(0:) => f_deriv0_ptr
  else
    f_deriv0 => null()
  endif
  !! general array (1D_NOT_real) in
  if (c_associated(deriv1%data_ptr)) then
    call c_f_pointer(deriv1%data_ptr, f_deriv1_ptr, [deriv1%dims(1)])
    f_deriv1(0:) => f_deriv1_ptr
  else
    f_deriv1 => null()
  endif
  !! general array (1D_NOT_real) inout
  if (c_associated(n_spline%data_ptr)) then
    call c_f_pointer(n_spline%data_ptr, f_n_spline_ptr, [n_spline%dims(1)])
    f_n_spline(0:) => f_n_spline_ptr
  else
    f_n_spline => null()
  endif
  call n_spline_create(f_deriv0(0:), f_deriv1(0:), x1, f_n_spline(0:))

end subroutine
subroutine fortran_naff (cdata, freqs, amps, opt_dump_spectra, opt_zero_first) bind(c)

  type(array_descriptor_t), intent(in) :: cdata
  complex(rp), pointer :: f_cdata(:)
  complex(c_double_complex), pointer :: f_cdata_ptr(:)
  type(array_descriptor_t), intent(in) :: freqs
  real(rp), pointer :: f_freqs(:)
  real(c_double), pointer :: f_freqs_ptr(:)
  type(array_descriptor_t), intent(in) :: amps
  complex(rp), pointer :: f_amps(:)
  complex(c_double_complex), pointer :: f_amps_ptr(:)
  integer(c_int), optional :: opt_dump_spectra  ! 0D_NOT_integer
  logical(c_bool), optional :: opt_zero_first  ! 0D_NOT_logical
  logical, target :: f_opt_zero_first
  logical, pointer :: f_opt_zero_first_ptr
  !! general array (1D_NOT_complex) inout
  if (c_associated(cdata%data_ptr)) then
    call c_f_pointer(cdata%data_ptr, f_cdata_ptr, [cdata%dims(1)])
    f_cdata => f_cdata_ptr
  else
    f_cdata => null()
  endif
  !! general array (1D_NOT_real) inout
  if (c_associated(freqs%data_ptr)) then
    call c_f_pointer(freqs%data_ptr, f_freqs_ptr, [freqs%dims(1)])
    f_freqs => f_freqs_ptr
  else
    f_freqs => null()
  endif
  !! general array (1D_NOT_complex) inout
  if (c_associated(amps%data_ptr)) then
    call c_f_pointer(amps%data_ptr, f_amps_ptr, [amps%dims(1)])
    f_amps => f_amps_ptr
  else
    f_amps => null()
  endif
  call opt_logical_in(opt_zero_first, f_opt_zero_first, f_opt_zero_first_ptr)
  call naff(f_cdata, f_freqs, f_amps, opt_dump_spectra, f_opt_zero_first_ptr)

end subroutine
subroutine fortran_nametable_add (nametable, name, ix_name) bind(c)

  use sim_utils_struct, only: nametable_struct
  type(c_ptr), value :: nametable  ! 0D_NOT_type
  type(nametable_struct), pointer :: f_nametable
  character(kind=c_char) :: name(*)
  character(len=4096), target :: f_name
  integer(c_int) :: ix_name  ! 0D_NOT_integer
  call c_f_pointer(nametable, f_nametable)
  call to_f_str(name, f_name)
  call nametable_add(f_nametable, f_name, ix_name)

end subroutine
subroutine fortran_nametable_bracket_indexx (nametable, name, n_match, ix_max) bind(c)

  use sim_utils_struct, only: nametable_struct
  type(c_ptr), value :: nametable  ! 0D_NOT_type
  type(nametable_struct), pointer :: f_nametable
  character(kind=c_char) :: name(*)
  character(len=4096), target :: f_name
  integer(c_int), optional :: n_match  ! 0D_NOT_integer
  integer(c_int) :: ix_max  ! 0D_NOT_integer
  call c_f_pointer(nametable, f_nametable)
  call to_f_str(name, f_name)
  ix_max = nametable_bracket_indexx(f_nametable, f_name, n_match)

end subroutine
subroutine fortran_nametable_change1 (nametable, name, ix_name) bind(c)

  use sim_utils_struct, only: nametable_struct
  type(c_ptr), value :: nametable  ! 0D_NOT_type
  type(nametable_struct), pointer :: f_nametable
  character(kind=c_char) :: name(*)
  character(len=4096), target :: f_name
  integer(c_int) :: ix_name  ! 0D_NOT_integer
  call c_f_pointer(nametable, f_nametable)
  call to_f_str(name, f_name)
  call nametable_change1(f_nametable, f_name, ix_name)

end subroutine
subroutine fortran_nametable_init (nametable, n_min, n_max) bind(c)

  use sim_utils_struct, only: nametable_struct
  type(c_ptr), value :: nametable  ! 0D_NOT_type
  type(nametable_struct), pointer :: f_nametable
  integer(c_int), optional :: n_min  ! 0D_NOT_integer
  integer(c_int), optional :: n_max  ! 0D_NOT_integer
  call c_f_pointer(nametable, f_nametable)
  call nametable_init(f_nametable, n_min, n_max)

end subroutine
subroutine fortran_nametable_remove (nametable, ix_name) bind(c)

  use sim_utils_struct, only: nametable_struct
  type(c_ptr), value :: nametable  ! 0D_NOT_type
  type(nametable_struct), pointer :: f_nametable
  integer(c_int) :: ix_name  ! 0D_NOT_integer
  call c_f_pointer(nametable, f_nametable)
  call nametable_remove(f_nametable, ix_name)

end subroutine
subroutine fortran_negative_ampsquared (frequency, status, amp) bind(c)

  real(c_double) :: frequency  ! 0D_NOT_real
  integer(c_int), optional :: status  ! 0D_NOT_integer
  real(c_double) :: amp  ! 0D_NOT_real
  amp = negative_ampsquared(frequency, status)

end subroutine
subroutine fortran_negative_dampsquared (frequency, status, damp) bind(c)

  real(c_double) :: frequency  ! 0D_NOT_real
  integer(c_int), optional :: status  ! 0D_NOT_integer
  real(c_double) :: damp  ! 0D_NOT_real
  damp = negative_dampsquared(frequency, status)

end subroutine
subroutine fortran_omega_to_quat (omega, quat) bind(c)

  type(array_descriptor_t), intent(in) :: omega
  real(rp) :: f_omega(3)
  real(c_double), pointer :: f_omega_ptr(:)
  type(array_descriptor_t), intent(in) :: quat
  real(rp) :: f_quat(0:3)
  real(c_double), pointer :: f_quat_ptr(:)
  !! general array (1D_NOT_real) in
  if (c_associated(omega%data_ptr)) then
    call c_f_pointer(omega%data_ptr, f_omega_ptr, [omega%dims(1)])
    f_omega = f_omega_ptr(:)
  else
    f_omega_ptr => null()
  endif
  !! general array (1D_NOT_real) out
  if (c_associated(quat%data_ptr)) then
    call c_f_pointer(quat%data_ptr, f_quat_ptr, [quat%dims(1)])
    ! output-only
  else
    f_quat_ptr => null()
  endif
  f_quat = omega_to_quat(f_omega)

  ! out: f_quat 1D_NOT_real
  if (c_associated(quat%data_ptr)) then
    call c_f_pointer(quat%data_ptr, f_quat_ptr, [quat%dims(1)])
    f_quat_ptr = f_quat(:)
  endif
end subroutine
subroutine fortran_openpmd_species_name (species, pmd_name) bind(c)

  integer(c_int) :: species  ! 0D_NOT_integer
  character(kind=c_char) :: pmd_name(*)
  character(len=4096), target :: f_pmd_name
  f_pmd_name = openpmd_species_name(species)

  call to_c_str(f_pmd_name, pmd_name)
end subroutine
subroutine fortran_ordinal_str (n, str) bind(c)

  integer(c_int) :: n  ! 0D_NOT_integer
  character(kind=c_char) :: str(*)
  character(len=4096), target :: f_str
  f_str = ordinal_str(n)

  call to_c_str(f_str, str)
end subroutine
subroutine fortran_out_io_buffer_get_line (ix_line, line) bind(c)

  integer(c_int) :: ix_line  ! 0D_NOT_integer
  character(kind=c_char) :: line(*)
  character(len=4096), target :: f_line
  f_line = out_io_buffer_get_line(ix_line)

  call to_c_str(f_line, line)
end subroutine
subroutine fortran_out_io_buffer_num_lines (n_lines) bind(c)

  integer(c_int) :: n_lines  ! 0D_NOT_integer
  n_lines = out_io_buffer_num_lines()

end subroutine
subroutine fortran_out_io_buffer_reset () bind(c)

  call out_io_buffer_reset()

end subroutine
subroutine fortran_out_io_int (level, routine_name, line, i_num, insert_tag_line) bind(c)

  integer(c_int) :: level  ! 0D_NOT_integer
  character(kind=c_char) :: routine_name(*)
  character(len=4096), target :: f_routine_name
  character(kind=c_char) :: line(*)
  character(len=4096), target :: f_line
  integer(c_int) :: i_num  ! 0D_NOT_integer
  logical(c_bool), optional :: insert_tag_line  ! 0D_NOT_logical
  logical, target :: f_insert_tag_line
  logical, pointer :: f_insert_tag_line_ptr
  call to_f_str(routine_name, f_routine_name)
  call to_f_str(line, f_line)
  call opt_logical_in(insert_tag_line, f_insert_tag_line, f_insert_tag_line_ptr)
  call out_io(level, f_routine_name, f_line, i_num, f_insert_tag_line_ptr)

end subroutine
subroutine fortran_out_io_line12 (level, routine_name, line1, line2, line3, line4, line5, &
    line6, line7, line8, line9, line10, line11, line12, r_array, i_array, l_array, &
    insert_tag_line) bind(c)

  integer(c_int) :: level  ! 0D_NOT_integer
  character(kind=c_char) :: routine_name(*)
  character(len=4096), target :: f_routine_name
  character(kind=c_char) :: line1(*)
  character(len=4096), target :: f_line1
  character(kind=c_char), optional :: line2(*)
  character(len=4096), target :: f_line2
  character(len=4096), pointer :: f_line2_call_ptr
  character(kind=c_char), optional :: line3(*)
  character(len=4096), target :: f_line3
  character(len=4096), pointer :: f_line3_call_ptr
  character(kind=c_char), optional :: line4(*)
  character(len=4096), target :: f_line4
  character(len=4096), pointer :: f_line4_call_ptr
  character(kind=c_char), optional :: line5(*)
  character(len=4096), target :: f_line5
  character(len=4096), pointer :: f_line5_call_ptr
  character(kind=c_char), optional :: line6(*)
  character(len=4096), target :: f_line6
  character(len=4096), pointer :: f_line6_call_ptr
  character(kind=c_char), optional :: line7(*)
  character(len=4096), target :: f_line7
  character(len=4096), pointer :: f_line7_call_ptr
  character(kind=c_char), optional :: line8(*)
  character(len=4096), target :: f_line8
  character(len=4096), pointer :: f_line8_call_ptr
  character(kind=c_char), optional :: line9(*)
  character(len=4096), target :: f_line9
  character(len=4096), pointer :: f_line9_call_ptr
  character(kind=c_char), optional :: line10(*)
  character(len=4096), target :: f_line10
  character(len=4096), pointer :: f_line10_call_ptr
  character(kind=c_char), optional :: line11(*)
  character(len=4096), target :: f_line11
  character(len=4096), pointer :: f_line11_call_ptr
  character(kind=c_char), optional :: line12(*)
  character(len=4096), target :: f_line12
  character(len=4096), pointer :: f_line12_call_ptr
  type(array_descriptor_t), intent(in) :: r_array
  real(rp), pointer :: f_r_array(:)
  real(c_double), pointer :: f_r_array_ptr(:)
  type(array_descriptor_t), intent(in) :: i_array
  integer, pointer :: f_i_array(:)
  integer(c_int), pointer :: f_i_array_ptr(:)
  type(c_ptr), intent(in), value :: l_array
  type(logical_container_alloc), pointer :: f_l_array
  logical(c_bool), optional :: insert_tag_line  ! 0D_NOT_logical
  logical, target :: f_insert_tag_line
  logical, pointer :: f_insert_tag_line_ptr
  call to_f_str(routine_name, f_routine_name)
  call to_f_str(line1, f_line1)
  call opt_str_in(line2, f_line2, f_line2_call_ptr, .true.)
  call opt_str_in(line3, f_line3, f_line3_call_ptr, .true.)
  call opt_str_in(line4, f_line4, f_line4_call_ptr, .true.)
  call opt_str_in(line5, f_line5, f_line5_call_ptr, .true.)
  call opt_str_in(line6, f_line6, f_line6_call_ptr, .true.)
  call opt_str_in(line7, f_line7, f_line7_call_ptr, .true.)
  call opt_str_in(line8, f_line8, f_line8_call_ptr, .true.)
  call opt_str_in(line9, f_line9, f_line9_call_ptr, .true.)
  call opt_str_in(line10, f_line10, f_line10_call_ptr, .true.)
  call opt_str_in(line11, f_line11, f_line11_call_ptr, .true.)
  call opt_str_in(line12, f_line12, f_line12_call_ptr, .true.)
  !! general array (1D_NOT_real) inout
  if (c_associated(r_array%data_ptr)) then
    call c_f_pointer(r_array%data_ptr, f_r_array_ptr, [r_array%dims(1)])
    f_r_array => f_r_array_ptr
  else
    f_r_array => null()
  endif
  !! general array (1D_NOT_integer) inout
  if (c_associated(i_array%data_ptr)) then
    call c_f_pointer(i_array%data_ptr, f_i_array_ptr, [i_array%dims(1)])
    f_i_array => f_i_array_ptr
  else
    f_i_array => null()
  endif
  nullify(f_l_array)
  if (c_associated(l_array))   call c_f_pointer(l_array, f_l_array)
  call opt_logical_in(insert_tag_line, f_insert_tag_line, f_insert_tag_line_ptr)
  call out_io(level, f_routine_name, f_line1, f_line2_call_ptr, f_line3_call_ptr, &
      f_line4_call_ptr, f_line5_call_ptr, f_line6_call_ptr, f_line7_call_ptr, f_line8_call_ptr, &
      f_line9_call_ptr, f_line10_call_ptr, f_line11_call_ptr, f_line12_call_ptr, f_r_array, &
      f_i_array, f_l_array%data, f_insert_tag_line_ptr)

end subroutine
subroutine fortran_out_io_lines (level, routine_name, lines, r_array, i_array, l_array, &
    insert_tag_line) bind(c)

  integer(c_int) :: level  ! 0D_NOT_integer
  character(kind=c_char) :: routine_name(*)
  character(len=4096), target :: f_routine_name
  type(c_ptr), intent(in), value :: lines
  type(character_container_alloc), pointer :: f_lines
  character(200), allocatable :: f_lines_local(:)
  type(array_descriptor_t), intent(in) :: r_array
  real(rp), pointer :: f_r_array(:)
  real(c_double), pointer :: f_r_array_ptr(:)
  type(array_descriptor_t), intent(in) :: i_array
  integer, pointer :: f_i_array(:)
  integer(c_int), pointer :: f_i_array_ptr(:)
  type(c_ptr), intent(in), value :: l_array
  type(logical_container_alloc), pointer :: f_l_array
  logical(c_bool), optional :: insert_tag_line  ! 0D_NOT_logical
  logical, target :: f_insert_tag_line
  logical, pointer :: f_insert_tag_line_ptr
  call to_f_str(routine_name, f_routine_name)
  nullify(f_lines)
  if (c_associated(lines))   call c_f_pointer(lines, f_lines)
  if (associated(f_lines)) then
    if (allocated(f_lines%data)) then
      allocate(f_lines_local, mold=f_lines%data)
      f_lines_local = f_lines%data
    endif
  endif
  !! general array (1D_NOT_real) inout
  if (c_associated(r_array%data_ptr)) then
    call c_f_pointer(r_array%data_ptr, f_r_array_ptr, [r_array%dims(1)])
    f_r_array => f_r_array_ptr
  else
    f_r_array => null()
  endif
  !! general array (1D_NOT_integer) inout
  if (c_associated(i_array%data_ptr)) then
    call c_f_pointer(i_array%data_ptr, f_i_array_ptr, [i_array%dims(1)])
    f_i_array => f_i_array_ptr
  else
    f_i_array => null()
  endif
  nullify(f_l_array)
  if (c_associated(l_array))   call c_f_pointer(l_array, f_l_array)
  call opt_logical_in(insert_tag_line, f_insert_tag_line, f_insert_tag_line_ptr)
  call out_io(level, f_routine_name, f_lines_local, f_r_array, f_i_array, f_l_array%data, &
      f_insert_tag_line_ptr)

  !! copy allocatable character result into container
  if (associated(f_lines)) then
    if (allocated(f_lines_local)) then
      if (allocated(f_lines%data)) deallocate(f_lines%data)
      allocate(f_lines%data, source=f_lines_local)
    endif
  endif
end subroutine
subroutine fortran_out_io_logical (level, routine_name, line, l_num, insert_tag_line) bind(c)

  integer(c_int) :: level  ! 0D_NOT_integer
  character(kind=c_char) :: routine_name(*)
  character(len=4096), target :: f_routine_name
  character(kind=c_char) :: line(*)
  character(len=4096), target :: f_line
  logical(c_bool) :: l_num  ! 0D_NOT_logical
  logical :: f_l_num
  logical(c_bool), optional :: insert_tag_line  ! 0D_NOT_logical
  logical, target :: f_insert_tag_line
  logical, pointer :: f_insert_tag_line_ptr
  call to_f_str(routine_name, f_routine_name)
  call to_f_str(line, f_line)
  f_l_num = l_num
  call opt_logical_in(insert_tag_line, f_insert_tag_line, f_insert_tag_line_ptr)
  call out_io(level, f_routine_name, f_line, f_l_num, f_insert_tag_line_ptr)

end subroutine
subroutine fortran_out_io_print_and_capture_setup (print_on, capture_state, capture_add_null) &
    bind(c)

  logical(c_bool), optional :: print_on  ! 0D_NOT_logical
  logical, target :: f_print_on
  logical, pointer :: f_print_on_ptr
  character(kind=c_char), optional :: capture_state(*)
  character(len=4096), target :: f_capture_state
  character(len=4096), pointer :: f_capture_state_call_ptr
  logical(c_bool), optional :: capture_add_null  ! 0D_NOT_logical
  logical, target :: f_capture_add_null
  logical, pointer :: f_capture_add_null_ptr
  call opt_logical_in(print_on, f_print_on, f_print_on_ptr)
  call opt_str_in(capture_state, f_capture_state, f_capture_state_call_ptr, .true.)
  call opt_logical_in(capture_add_null, f_capture_add_null, f_capture_add_null_ptr)
  call out_io_print_and_capture_setup(f_print_on_ptr, f_capture_state_call_ptr, &
      f_capture_add_null_ptr)

end subroutine
subroutine fortran_out_io_real (level, routine_name, line, r_num, insert_tag_line) bind(c)

  integer(c_int) :: level  ! 0D_NOT_integer
  character(kind=c_char) :: routine_name(*)
  character(len=4096), target :: f_routine_name
  character(kind=c_char) :: line(*)
  character(len=4096), target :: f_line
  real(c_double) :: r_num  ! 0D_NOT_real
  logical(c_bool), optional :: insert_tag_line  ! 0D_NOT_logical
  logical, target :: f_insert_tag_line
  logical, pointer :: f_insert_tag_line_ptr
  call to_f_str(routine_name, f_routine_name)
  call to_f_str(line, f_line)
  call opt_logical_in(insert_tag_line, f_insert_tag_line, f_insert_tag_line_ptr)
  call out_io(level, f_routine_name, f_line, r_num, f_insert_tag_line_ptr)

end subroutine
subroutine fortran_output_direct (file_unit, print_and_capture, min_level, max_level, set, get) &
    bind(c)

  use output_mod, only: out_io_output_direct_struct
  integer(c_int), optional :: file_unit  ! 0D_NOT_integer
  logical(c_bool), optional :: print_and_capture  ! 0D_NOT_logical
  logical, target :: f_print_and_capture
  logical, pointer :: f_print_and_capture_ptr
  integer(c_int), optional :: min_level  ! 0D_NOT_integer
  integer(c_int), optional :: max_level  ! 0D_NOT_integer
  type(c_ptr), value :: set  ! 0D_NOT_type
  type(out_io_output_direct_struct), pointer :: f_set
  type(c_ptr), value :: get  ! 0D_NOT_type
  type(out_io_output_direct_struct), pointer :: f_get
  call opt_logical_in(print_and_capture, f_print_and_capture, f_print_and_capture_ptr)
  nullify(f_set)
  if (c_associated(set))   call c_f_pointer(set, f_set)
  nullify(f_get)
  if (c_associated(get))   call c_f_pointer(get, f_get)
  call output_direct(file_unit, f_print_and_capture_ptr, min_level, max_level, f_set, f_get)

end subroutine
subroutine fortran_parse_fortran_format (format_str, n_repeat, power, descrip, width, digits) &
    bind(c)

  character(kind=c_char) :: format_str(*)
  character(len=4096), target :: f_format_str
  integer(c_int) :: n_repeat  ! 0D_NOT_integer
  integer(c_int) :: power  ! 0D_NOT_integer
  character(kind=c_char) :: descrip(*)
  character(len=4096), target :: f_descrip
  integer(c_int) :: width  ! 0D_NOT_integer
  integer(c_int) :: digits  ! 0D_NOT_integer
  call to_f_str(format_str, f_format_str)
  call to_f_str(descrip, f_descrip)
  call parse_fortran_format(f_format_str, n_repeat, power, f_descrip, width, digits)

end subroutine
subroutine fortran_pointer_to_locations (string, array, num, ix_min, ix_max, names, exact_case, &
    print_err) bind(c)

  character(kind=c_char) :: string(*)
  character(len=4096), target :: f_string
  type(c_ptr), intent(in), value :: array
  type(integer_container_alloc), pointer :: f_array
  integer(c_int) :: num  ! 0D_NOT_integer
  integer(c_int) :: ix_min  ! 0D_NOT_integer
  integer(c_int) :: ix_max  ! 0D_NOT_integer
  type(c_ptr), intent(in), value :: names
  type(character_container_alloc), pointer :: f_names
  character(200), allocatable :: f_names_local(:)
  logical(c_bool), optional :: exact_case  ! 0D_NOT_logical
  logical, target :: f_exact_case
  logical, pointer :: f_exact_case_ptr
  logical(c_bool), optional :: print_err  ! 0D_NOT_logical
  logical, target :: f_print_err
  logical, pointer :: f_print_err_ptr
  call to_f_str(string, f_string)
  nullify(f_array)
  if (c_associated(array))   call c_f_pointer(array, f_array)
  nullify(f_names)
  if (c_associated(names))   call c_f_pointer(names, f_names)
  if (associated(f_names)) then
    if (allocated(f_names%data)) then
      allocate(f_names_local, mold=f_names%data)
      f_names_local = f_names%data
    endif
  endif
  call opt_logical_in(exact_case, f_exact_case, f_exact_case_ptr)
  call opt_logical_in(print_err, f_print_err, f_print_err_ptr)
  call pointer_to_locations(f_string, f_array%data, num, ix_min, ix_max, f_names_local, &
      f_exact_case_ptr, f_print_err_ptr)

  !! copy allocatable character result into container
  if (associated(f_names)) then
    if (allocated(f_names_local)) then
      if (allocated(f_names%data)) deallocate(f_names%data)
      allocate(f_names%data, source=f_names_local)
    endif
  endif
end subroutine
subroutine fortran_pointer_to_ran_state (ran_state, ix_thread, ran_state_ptr) bind(c)

  use random_mod, only: random_state_struct
  type(c_ptr), value :: ran_state  ! 0D_NOT_type
  type(random_state_struct), pointer :: f_ran_state
  integer(c_int), optional :: ix_thread  ! 0D_NOT_integer
  type(c_ptr) :: ran_state_ptr  ! 0D_PTR_type
  type(random_state_struct), pointer :: f_ran_state_ptr
  nullify(f_ran_state)
  if (c_associated(ran_state))   call c_f_pointer(ran_state, f_ran_state)
  nullify(f_ran_state_ptr)
  if (c_associated(ran_state_ptr))   call c_f_pointer(ran_state_ptr, f_ran_state_ptr)
  f_ran_state_ptr => pointer_to_ran_state(f_ran_state, ix_thread)

  ! out: f_ran_state_ptr 0D_PTR_type
  ran_state_ptr = c_loc(f_ran_state_ptr)
end subroutine
subroutine fortran_poly_eval (poly, x, diff_coef, y) bind(c)

  type(array_descriptor_t), intent(in) :: poly
  real(rp), pointer :: f_poly(:)
  real(c_double), pointer :: f_poly_ptr(:)
  real(c_double) :: x  ! 0D_NOT_real
  logical(c_bool), optional :: diff_coef  ! 0D_NOT_logical
  logical, target :: f_diff_coef
  logical, pointer :: f_diff_coef_ptr
  real(c_double) :: y  ! 0D_NOT_real
  !! general array (1D_NOT_real) in
  if (c_associated(poly%data_ptr)) then
    call c_f_pointer(poly%data_ptr, f_poly_ptr, [poly%dims(1)])
    f_poly(0:) => f_poly_ptr
  else
    f_poly => null()
  endif
  call opt_logical_in(diff_coef, f_diff_coef, f_diff_coef_ptr)
  y = poly_eval(f_poly(0:), x, f_diff_coef_ptr)

end subroutine
subroutine fortran_probability_funct (x, prob) bind(c)

  real(c_double) :: x  ! 0D_NOT_real
  real(c_double) :: prob  ! 0D_NOT_real
  prob = probability_funct(x)

end subroutine
subroutine fortran_projdd (a, b, func_retval__) bind(c)

  type(array_descriptor_t), intent(in) :: a
  complex(rp), pointer :: f_a(:)
  complex(c_double_complex), pointer :: f_a_ptr(:)
  type(array_descriptor_t), intent(in) :: b
  complex(rp), pointer :: f_b(:)
  complex(c_double_complex), pointer :: f_b_ptr(:)
  complex(c_double_complex) :: func_retval__  ! 0D_NOT_complex
  !! general array (1D_NOT_complex) inout
  if (c_associated(a%data_ptr)) then
    call c_f_pointer(a%data_ptr, f_a_ptr, [a%dims(1)])
    f_a => f_a_ptr
  else
    f_a => null()
  endif
  !! general array (1D_NOT_complex) inout
  if (c_associated(b%data_ptr)) then
    call c_f_pointer(b%data_ptr, f_b_ptr, [b%dims(1)])
    f_b => f_b_ptr
  else
    f_b => null()
  endif
  func_retval__ = projdd(f_a, f_b)

end subroutine
subroutine fortran_quadratic_roots (coefs, root) bind(c)

  type(array_descriptor_t), intent(in) :: coefs
  real(rp) :: f_coefs(3)
  real(c_double), pointer :: f_coefs_ptr(:)
  type(array_descriptor_t), intent(in) :: root
  complex(rp) :: f_root(2)
  complex(c_double_complex), pointer :: f_root_ptr(:)
  !! general array (1D_NOT_real) in
  if (c_associated(coefs%data_ptr)) then
    call c_f_pointer(coefs%data_ptr, f_coefs_ptr, [coefs%dims(1)])
    f_coefs = f_coefs_ptr(:)
  else
    f_coefs_ptr => null()
  endif
  !! general array (1D_NOT_complex) out
  if (c_associated(root%data_ptr)) then
    call c_f_pointer(root%data_ptr, f_root_ptr, [root%dims(1)])
    ! output-only
  else
    f_root_ptr => null()
  endif
  f_root = quadratic_roots(f_coefs)

  ! out: f_root 1D_NOT_complex
  if (c_associated(root%data_ptr)) then
    call c_f_pointer(root%data_ptr, f_root_ptr, [root%dims(1)])
    f_root_ptr = f_root(:)
  endif
end subroutine
subroutine fortran_quat_conj_complex (q_in, q_out) bind(c)

  type(array_descriptor_t), intent(in) :: q_in
  complex(rp) :: f_q_in(0:3)
  complex(c_double_complex), pointer :: f_q_in_ptr(:)
  type(array_descriptor_t), intent(in) :: q_out
  complex(rp) :: f_q_out(0:3)
  complex(c_double_complex), pointer :: f_q_out_ptr(:)
  !! general array (1D_NOT_complex) in
  if (c_associated(q_in%data_ptr)) then
    call c_f_pointer(q_in%data_ptr, f_q_in_ptr, [q_in%dims(1)])
    f_q_in = f_q_in_ptr(:)
  else
    f_q_in_ptr => null()
  endif
  !! general array (1D_NOT_complex) out
  if (c_associated(q_out%data_ptr)) then
    call c_f_pointer(q_out%data_ptr, f_q_out_ptr, [q_out%dims(1)])
    ! output-only
  else
    f_q_out_ptr => null()
  endif
  f_q_out = quat_conj(f_q_in)

  ! out: f_q_out 1D_NOT_complex
  if (c_associated(q_out%data_ptr)) then
    call c_f_pointer(q_out%data_ptr, f_q_out_ptr, [q_out%dims(1)])
    f_q_out_ptr = f_q_out(:)
  endif
end subroutine
subroutine fortran_quat_conj_real (q_in, q_out) bind(c)

  type(array_descriptor_t), intent(in) :: q_in
  real(rp) :: f_q_in(0:3)
  real(c_double), pointer :: f_q_in_ptr(:)
  type(array_descriptor_t), intent(in) :: q_out
  real(rp) :: f_q_out(0:3)
  real(c_double), pointer :: f_q_out_ptr(:)
  !! general array (1D_NOT_real) in
  if (c_associated(q_in%data_ptr)) then
    call c_f_pointer(q_in%data_ptr, f_q_in_ptr, [q_in%dims(1)])
    f_q_in = f_q_in_ptr(:)
  else
    f_q_in_ptr => null()
  endif
  !! general array (1D_NOT_real) out
  if (c_associated(q_out%data_ptr)) then
    call c_f_pointer(q_out%data_ptr, f_q_out_ptr, [q_out%dims(1)])
    ! output-only
  else
    f_q_out_ptr => null()
  endif
  f_q_out = quat_conj(f_q_in)

  ! out: f_q_out 1D_NOT_real
  if (c_associated(q_out%data_ptr)) then
    call c_f_pointer(q_out%data_ptr, f_q_out_ptr, [q_out%dims(1)])
    f_q_out_ptr = f_q_out(:)
  endif
end subroutine
subroutine fortran_quat_inverse (q_in, q_out) bind(c)

  type(array_descriptor_t), intent(in) :: q_in
  real(rp) :: f_q_in(0:3)
  real(c_double), pointer :: f_q_in_ptr(:)
  type(array_descriptor_t), intent(in) :: q_out
  real(rp) :: f_q_out(0:3)
  real(c_double), pointer :: f_q_out_ptr(:)
  !! general array (1D_NOT_real) in
  if (c_associated(q_in%data_ptr)) then
    call c_f_pointer(q_in%data_ptr, f_q_in_ptr, [q_in%dims(1)])
    f_q_in = f_q_in_ptr(:)
  else
    f_q_in_ptr => null()
  endif
  !! general array (1D_NOT_real) out
  if (c_associated(q_out%data_ptr)) then
    call c_f_pointer(q_out%data_ptr, f_q_out_ptr, [q_out%dims(1)])
    ! output-only
  else
    f_q_out_ptr => null()
  endif
  f_q_out = quat_inverse(f_q_in)

  ! out: f_q_out 1D_NOT_real
  if (c_associated(q_out%data_ptr)) then
    call c_f_pointer(q_out%data_ptr, f_q_out_ptr, [q_out%dims(1)])
    f_q_out_ptr = f_q_out(:)
  endif
end subroutine
subroutine fortran_quat_mul_complex (q1, q2, q3, q4, q5, q6, q7, q8, q9, q_out) bind(c)

  type(array_descriptor_t), intent(in) :: q1
  complex(rp) :: f_q1(0:3)
  complex(c_double_complex), pointer :: f_q1_ptr(:)
  type(array_descriptor_t), intent(in) :: q2
  complex(rp) :: f_q2(0:3)
  complex(c_double_complex), pointer :: f_q2_ptr(:)
  type(array_descriptor_t), intent(in) :: q3
  complex(rp) :: f_q3(0:3)
  complex(c_double_complex), pointer :: f_q3_ptr(:)
  type(array_descriptor_t), intent(in) :: q4
  complex(rp) :: f_q4(0:3)
  complex(c_double_complex), pointer :: f_q4_ptr(:)
  type(array_descriptor_t), intent(in) :: q5
  complex(rp) :: f_q5(0:3)
  complex(c_double_complex), pointer :: f_q5_ptr(:)
  type(array_descriptor_t), intent(in) :: q6
  complex(rp) :: f_q6(0:3)
  complex(c_double_complex), pointer :: f_q6_ptr(:)
  type(array_descriptor_t), intent(in) :: q7
  complex(rp) :: f_q7(0:3)
  complex(c_double_complex), pointer :: f_q7_ptr(:)
  type(array_descriptor_t), intent(in) :: q8
  complex(rp) :: f_q8(0:3)
  complex(c_double_complex), pointer :: f_q8_ptr(:)
  type(array_descriptor_t), intent(in) :: q9
  complex(rp) :: f_q9(0:3)
  complex(c_double_complex), pointer :: f_q9_ptr(:)
  type(array_descriptor_t), intent(in) :: q_out
  complex(rp) :: f_q_out(0:3)
  complex(c_double_complex), pointer :: f_q_out_ptr(:)
  !! general array (1D_NOT_complex) in
  if (c_associated(q1%data_ptr)) then
    call c_f_pointer(q1%data_ptr, f_q1_ptr, [q1%dims(1)])
    f_q1 = f_q1_ptr(:)
  else
    f_q1_ptr => null()
  endif
  !! general array (1D_NOT_complex) in
  if (c_associated(q2%data_ptr)) then
    call c_f_pointer(q2%data_ptr, f_q2_ptr, [q2%dims(1)])
    f_q2 = f_q2_ptr(:)
  else
    f_q2_ptr => null()
  endif
  !! general array (1D_NOT_complex) in
  if (c_associated(q3%data_ptr)) then
    call c_f_pointer(q3%data_ptr, f_q3_ptr, [q3%dims(1)])
    f_q3 = f_q3_ptr(:)
  else
    f_q3_ptr => null()
  endif
  !! general array (1D_NOT_complex) inout
  if (c_associated(q4%data_ptr)) then
    call c_f_pointer(q4%data_ptr, f_q4_ptr, [q4%dims(1)])
    f_q4 = f_q4_ptr(:)
  else
    f_q4_ptr => null()
  endif
  !! general array (1D_NOT_complex) inout
  if (c_associated(q5%data_ptr)) then
    call c_f_pointer(q5%data_ptr, f_q5_ptr, [q5%dims(1)])
    f_q5 = f_q5_ptr(:)
  else
    f_q5_ptr => null()
  endif
  !! general array (1D_NOT_complex) inout
  if (c_associated(q6%data_ptr)) then
    call c_f_pointer(q6%data_ptr, f_q6_ptr, [q6%dims(1)])
    f_q6 = f_q6_ptr(:)
  else
    f_q6_ptr => null()
  endif
  !! general array (1D_NOT_complex) inout
  if (c_associated(q7%data_ptr)) then
    call c_f_pointer(q7%data_ptr, f_q7_ptr, [q7%dims(1)])
    f_q7 = f_q7_ptr(:)
  else
    f_q7_ptr => null()
  endif
  !! general array (1D_NOT_complex) inout
  if (c_associated(q8%data_ptr)) then
    call c_f_pointer(q8%data_ptr, f_q8_ptr, [q8%dims(1)])
    f_q8 = f_q8_ptr(:)
  else
    f_q8_ptr => null()
  endif
  !! general array (1D_NOT_complex) in
  if (c_associated(q9%data_ptr)) then
    call c_f_pointer(q9%data_ptr, f_q9_ptr, [q9%dims(1)])
    f_q9 = f_q9_ptr(:)
  else
    f_q9_ptr => null()
  endif
  !! general array (1D_NOT_complex) out
  if (c_associated(q_out%data_ptr)) then
    call c_f_pointer(q_out%data_ptr, f_q_out_ptr, [q_out%dims(1)])
    ! output-only
  else
    f_q_out_ptr => null()
  endif
  f_q_out = quat_mul(f_q1, f_q2, f_q3, f_q4, f_q5, f_q6, f_q7, f_q8, f_q9)

  ! out: f_q_out 1D_NOT_complex
  if (c_associated(q_out%data_ptr)) then
    call c_f_pointer(q_out%data_ptr, f_q_out_ptr, [q_out%dims(1)])
    f_q_out_ptr = f_q_out(:)
  endif
end subroutine
subroutine fortran_quat_mul_real (q1, q2, q3, q4, q5, q6, q7, q8, q9, q_out) bind(c)

  type(array_descriptor_t), intent(in) :: q1
  real(rp) :: f_q1(0:3)
  real(c_double), pointer :: f_q1_ptr(:)
  type(array_descriptor_t), intent(in) :: q2
  real(rp) :: f_q2(0:3)
  real(c_double), pointer :: f_q2_ptr(:)
  type(array_descriptor_t), intent(in) :: q3
  real(rp) :: f_q3(0:3)
  real(c_double), pointer :: f_q3_ptr(:)
  type(array_descriptor_t), intent(in) :: q4
  real(rp) :: f_q4(0:3)
  real(c_double), pointer :: f_q4_ptr(:)
  type(array_descriptor_t), intent(in) :: q5
  real(rp) :: f_q5(0:3)
  real(c_double), pointer :: f_q5_ptr(:)
  type(array_descriptor_t), intent(in) :: q6
  real(rp) :: f_q6(0:3)
  real(c_double), pointer :: f_q6_ptr(:)
  type(array_descriptor_t), intent(in) :: q7
  real(rp) :: f_q7(0:3)
  real(c_double), pointer :: f_q7_ptr(:)
  type(array_descriptor_t), intent(in) :: q8
  real(rp) :: f_q8(0:3)
  real(c_double), pointer :: f_q8_ptr(:)
  type(array_descriptor_t), intent(in) :: q9
  real(rp) :: f_q9(0:3)
  real(c_double), pointer :: f_q9_ptr(:)
  type(array_descriptor_t), intent(in) :: q_out
  real(rp) :: f_q_out(0:3)
  real(c_double), pointer :: f_q_out_ptr(:)
  !! general array (1D_NOT_real) in
  if (c_associated(q1%data_ptr)) then
    call c_f_pointer(q1%data_ptr, f_q1_ptr, [q1%dims(1)])
    f_q1 = f_q1_ptr(:)
  else
    f_q1_ptr => null()
  endif
  !! general array (1D_NOT_real) in
  if (c_associated(q2%data_ptr)) then
    call c_f_pointer(q2%data_ptr, f_q2_ptr, [q2%dims(1)])
    f_q2 = f_q2_ptr(:)
  else
    f_q2_ptr => null()
  endif
  !! general array (1D_NOT_real) in
  if (c_associated(q3%data_ptr)) then
    call c_f_pointer(q3%data_ptr, f_q3_ptr, [q3%dims(1)])
    f_q3 = f_q3_ptr(:)
  else
    f_q3_ptr => null()
  endif
  !! general array (1D_NOT_real) inout
  if (c_associated(q4%data_ptr)) then
    call c_f_pointer(q4%data_ptr, f_q4_ptr, [q4%dims(1)])
    f_q4 = f_q4_ptr(:)
  else
    f_q4_ptr => null()
  endif
  !! general array (1D_NOT_real) inout
  if (c_associated(q5%data_ptr)) then
    call c_f_pointer(q5%data_ptr, f_q5_ptr, [q5%dims(1)])
    f_q5 = f_q5_ptr(:)
  else
    f_q5_ptr => null()
  endif
  !! general array (1D_NOT_real) inout
  if (c_associated(q6%data_ptr)) then
    call c_f_pointer(q6%data_ptr, f_q6_ptr, [q6%dims(1)])
    f_q6 = f_q6_ptr(:)
  else
    f_q6_ptr => null()
  endif
  !! general array (1D_NOT_real) inout
  if (c_associated(q7%data_ptr)) then
    call c_f_pointer(q7%data_ptr, f_q7_ptr, [q7%dims(1)])
    f_q7 = f_q7_ptr(:)
  else
    f_q7_ptr => null()
  endif
  !! general array (1D_NOT_real) inout
  if (c_associated(q8%data_ptr)) then
    call c_f_pointer(q8%data_ptr, f_q8_ptr, [q8%dims(1)])
    f_q8 = f_q8_ptr(:)
  else
    f_q8_ptr => null()
  endif
  !! general array (1D_NOT_real) in
  if (c_associated(q9%data_ptr)) then
    call c_f_pointer(q9%data_ptr, f_q9_ptr, [q9%dims(1)])
    f_q9 = f_q9_ptr(:)
  else
    f_q9_ptr => null()
  endif
  !! general array (1D_NOT_real) out
  if (c_associated(q_out%data_ptr)) then
    call c_f_pointer(q_out%data_ptr, f_q_out_ptr, [q_out%dims(1)])
    ! output-only
  else
    f_q_out_ptr => null()
  endif
  f_q_out = quat_mul(f_q1, f_q2, f_q3, f_q4, f_q5, f_q6, f_q7, f_q8, f_q9)

  ! out: f_q_out 1D_NOT_real
  if (c_associated(q_out%data_ptr)) then
    call c_f_pointer(q_out%data_ptr, f_q_out_ptr, [q_out%dims(1)])
    f_q_out_ptr = f_q_out(:)
  endif
end subroutine
subroutine fortran_quat_rotate_complex (quat, vec_in, vec_out) bind(c)

  type(array_descriptor_t), intent(in) :: quat
  complex(rp) :: f_quat(0:3)
  complex(c_double_complex), pointer :: f_quat_ptr(:)
  type(array_descriptor_t), intent(in) :: vec_in
  complex(rp) :: f_vec_in(3)
  complex(c_double_complex), pointer :: f_vec_in_ptr(:)
  type(array_descriptor_t), intent(in) :: vec_out
  complex(rp) :: f_vec_out(3)
  complex(c_double_complex), pointer :: f_vec_out_ptr(:)
  !! general array (1D_NOT_complex) in
  if (c_associated(quat%data_ptr)) then
    call c_f_pointer(quat%data_ptr, f_quat_ptr, [quat%dims(1)])
    f_quat = f_quat_ptr(:)
  else
    f_quat_ptr => null()
  endif
  !! general array (1D_NOT_complex) in
  if (c_associated(vec_in%data_ptr)) then
    call c_f_pointer(vec_in%data_ptr, f_vec_in_ptr, [vec_in%dims(1)])
    f_vec_in = f_vec_in_ptr(:)
  else
    f_vec_in_ptr => null()
  endif
  !! general array (1D_NOT_complex) out
  if (c_associated(vec_out%data_ptr)) then
    call c_f_pointer(vec_out%data_ptr, f_vec_out_ptr, [vec_out%dims(1)])
    ! output-only
  else
    f_vec_out_ptr => null()
  endif
  f_vec_out = quat_rotate(f_quat, f_vec_in)

  ! out: f_vec_out 1D_NOT_complex
  if (c_associated(vec_out%data_ptr)) then
    call c_f_pointer(vec_out%data_ptr, f_vec_out_ptr, [vec_out%dims(1)])
    f_vec_out_ptr = f_vec_out(:)
  endif
end subroutine
subroutine fortran_quat_rotate_real (quat, vec_in, vec_out) bind(c)

  type(array_descriptor_t), intent(in) :: quat
  real(rp) :: f_quat(0:3)
  real(c_double), pointer :: f_quat_ptr(:)
  type(array_descriptor_t), intent(in) :: vec_in
  real(rp) :: f_vec_in(3)
  real(c_double), pointer :: f_vec_in_ptr(:)
  type(array_descriptor_t), intent(in) :: vec_out
  real(rp) :: f_vec_out(3)
  real(c_double), pointer :: f_vec_out_ptr(:)
  !! general array (1D_NOT_real) in
  if (c_associated(quat%data_ptr)) then
    call c_f_pointer(quat%data_ptr, f_quat_ptr, [quat%dims(1)])
    f_quat = f_quat_ptr(:)
  else
    f_quat_ptr => null()
  endif
  !! general array (1D_NOT_real) in
  if (c_associated(vec_in%data_ptr)) then
    call c_f_pointer(vec_in%data_ptr, f_vec_in_ptr, [vec_in%dims(1)])
    f_vec_in = f_vec_in_ptr(:)
  else
    f_vec_in_ptr => null()
  endif
  !! general array (1D_NOT_real) out
  if (c_associated(vec_out%data_ptr)) then
    call c_f_pointer(vec_out%data_ptr, f_vec_out_ptr, [vec_out%dims(1)])
    ! output-only
  else
    f_vec_out_ptr => null()
  endif
  f_vec_out = quat_rotate(f_quat, f_vec_in)

  ! out: f_vec_out 1D_NOT_real
  if (c_associated(vec_out%data_ptr)) then
    call c_f_pointer(vec_out%data_ptr, f_vec_out_ptr, [vec_out%dims(1)])
    f_vec_out_ptr = f_vec_out(:)
  endif
end subroutine
subroutine fortran_quat_to_axis_angle (quat, axis, angle) bind(c)

  type(array_descriptor_t), intent(in) :: quat
  real(rp) :: f_quat(0:3)
  real(c_double), pointer :: f_quat_ptr(:)
  type(array_descriptor_t), intent(in) :: axis
  real(rp) :: f_axis(3)
  real(c_double), pointer :: f_axis_ptr(:)
  real(c_double) :: angle  ! 0D_NOT_real
  !! general array (1D_NOT_real) in
  if (c_associated(quat%data_ptr)) then
    call c_f_pointer(quat%data_ptr, f_quat_ptr, [quat%dims(1)])
    f_quat = f_quat_ptr(:)
  else
    f_quat_ptr => null()
  endif
  !! general array (1D_NOT_real) out
  if (c_associated(axis%data_ptr)) then
    call c_f_pointer(axis%data_ptr, f_axis_ptr, [axis%dims(1)])
    ! output-only
  else
    f_axis_ptr => null()
  endif
  call quat_to_axis_angle(f_quat, f_axis, angle)

  ! out: f_axis 1D_NOT_real
  if (c_associated(axis%data_ptr)) then
    call c_f_pointer(axis%data_ptr, f_axis_ptr, [axis%dims(1)])
    f_axis_ptr = f_axis(:)
  endif
end subroutine
subroutine fortran_quat_to_omega (quat, omega) bind(c)

  type(array_descriptor_t), intent(in) :: quat
  real(rp) :: f_quat(0:3)
  real(c_double), pointer :: f_quat_ptr(:)
  type(array_descriptor_t), intent(in) :: omega
  real(rp) :: f_omega(3)
  real(c_double), pointer :: f_omega_ptr(:)
  !! general array (1D_NOT_real) in
  if (c_associated(quat%data_ptr)) then
    call c_f_pointer(quat%data_ptr, f_quat_ptr, [quat%dims(1)])
    f_quat = f_quat_ptr(:)
  else
    f_quat_ptr => null()
  endif
  !! general array (1D_NOT_real) out
  if (c_associated(omega%data_ptr)) then
    call c_f_pointer(omega%data_ptr, f_omega_ptr, [omega%dims(1)])
    ! output-only
  else
    f_omega_ptr => null()
  endif
  f_omega = quat_to_omega(f_quat)

  ! out: f_omega 1D_NOT_real
  if (c_associated(omega%data_ptr)) then
    call c_f_pointer(omega%data_ptr, f_omega_ptr, [omega%dims(1)])
    f_omega_ptr = f_omega(:)
  endif
end subroutine
subroutine fortran_quat_to_w_mat (quat, w_mat) bind(c)

  type(array_descriptor_t), intent(in) :: quat
  real(rp) :: f_quat(0:3)
  real(c_double), pointer :: f_quat_ptr(:)
  type(array_descriptor_t), intent(in) :: w_mat
  real(rp) :: f_w_mat(3,3)
  real(c_double), pointer :: f_w_mat_ptr(:)
  !! general array (1D_NOT_real) in
  if (c_associated(quat%data_ptr)) then
    call c_f_pointer(quat%data_ptr, f_quat_ptr, [quat%dims(1)])
    f_quat = f_quat_ptr(:)
  else
    f_quat_ptr => null()
  endif
  !! general array (2D_NOT_real) out
  if (c_associated(w_mat%data_ptr)) then
    call c_f_pointer(w_mat%data_ptr, f_w_mat_ptr, [product(w_mat%dims(1:w_mat%rank))])
    ! output-only
  else
    f_w_mat_ptr => null()
  endif
  f_w_mat = quat_to_w_mat(f_quat)

  ! out: f_w_mat 2D_NOT_real
  if (c_associated(w_mat%data_ptr)) f_w_mat_ptr = mat2vec(f_w_mat, product(w_mat%dims(1:w_mat%rank)))
end subroutine
subroutine fortran_query_string (query_str, upcase, return_str, ix, ios) bind(c)

  character(kind=c_char) :: query_str(*)
  character(len=4096), target :: f_query_str
  logical(c_bool) :: upcase  ! 0D_NOT_logical
  logical :: f_upcase
  character(kind=c_char) :: return_str(*)
  character(len=4096), target :: f_return_str
  integer(c_int) :: ix  ! 0D_NOT_integer
  integer(c_int) :: ios  ! 0D_NOT_integer
  call to_f_str(query_str, f_query_str)
  f_upcase = upcase
  call to_f_str(return_str, f_return_str)
  call query_string(f_query_str, f_upcase, f_return_str, ix, ios)

end subroutine
subroutine fortran_quote (str, q_str) bind(c)

  character(kind=c_char) :: str(*)
  character(len=4096), target :: f_str
  character(kind=c_char) :: q_str(*)
  character(len=4096), target :: f_q_str
  call to_f_str(str, f_str)
  f_q_str = quote(f_str)

  call to_c_str(f_q_str, q_str)
end subroutine
subroutine fortran_quoten (str, delim, q_str) bind(c)

  type(c_ptr), intent(in), value :: str
  type(character_container_alloc), pointer :: f_str
  character(200), allocatable :: f_str_local(:)
  character(kind=c_char), optional :: delim(*)
  character(len=4096), target :: f_delim
  character(len=4096), pointer :: f_delim_call_ptr
  character(kind=c_char) :: q_str(*)
  character(len=4096), target :: f_q_str
  nullify(f_str)
  if (c_associated(str))   call c_f_pointer(str, f_str)
  if (associated(f_str)) then
    if (allocated(f_str%data)) then
      allocate(f_str_local, mold=f_str%data)
      f_str_local = f_str%data
    endif
  endif
  call opt_str_in(delim, f_delim, f_delim_call_ptr, .true.)
  f_q_str = quoten(f_str_local, f_delim_call_ptr)

  !! copy allocatable character result into container
  if (associated(f_str)) then
    if (allocated(f_str_local)) then
      if (allocated(f_str%data)) deallocate(f_str%data)
      allocate(f_str%data, source=f_str_local)
    endif
  endif
  call to_c_str(f_q_str, q_str)
end subroutine
subroutine fortran_ran_default_state (set_state, get_state) bind(c)

  use random_mod, only: random_state_struct
  type(c_ptr), value :: set_state  ! 0D_NOT_type
  type(random_state_struct), pointer :: f_set_state
  type(c_ptr), value :: get_state  ! 0D_NOT_type
  type(random_state_struct), pointer :: f_get_state
  nullify(f_set_state)
  if (c_associated(set_state))   call c_f_pointer(set_state, f_set_state)
  nullify(f_get_state)
  if (c_associated(get_state))   call c_f_pointer(get_state, f_get_state)
  call ran_default_state(f_set_state, f_get_state)

end subroutine
subroutine fortran_ran_engine (set, get, ran_state) bind(c)

  use random_mod, only: random_state_struct
  character(kind=c_char), optional :: set(*)
  character(len=4096), target :: f_set
  character(len=4096), pointer :: f_set_call_ptr
  character(kind=c_char), optional :: get(*)
  character(len=4096), target :: f_get
  character(len=4096), pointer :: f_get_call_ptr
  type(c_ptr), value :: ran_state  ! 0D_NOT_type
  type(random_state_struct), pointer :: f_ran_state
  call opt_str_in(set, f_set, f_set_call_ptr, .true.)
  call opt_str_in(get, f_get, f_get_call_ptr, .true.)
  nullify(f_ran_state)
  if (c_associated(ran_state))   call c_f_pointer(ran_state, f_ran_state)
  call ran_engine(f_set_call_ptr, f_get_call_ptr, f_ran_state)

end subroutine
subroutine fortran_ran_gauss_converter (set, set_sigma_cut, get, get_sigma_cut, ran_state) &
    bind(c)

  use random_mod, only: random_state_struct
  character(kind=c_char), optional :: set(*)
  character(len=4096), target :: f_set
  character(len=4096), pointer :: f_set_call_ptr
  real(c_double), optional :: set_sigma_cut  ! 0D_NOT_real
  character(kind=c_char), optional :: get(*)
  character(len=4096), target :: f_get
  character(len=4096), pointer :: f_get_call_ptr
  real(c_double) :: get_sigma_cut  ! 0D_NOT_real
  type(c_ptr), value :: ran_state  ! 0D_NOT_type
  type(random_state_struct), pointer :: f_ran_state
  call opt_str_in(set, f_set, f_set_call_ptr, .true.)
  call opt_str_in(get, f_get, f_get_call_ptr, .false.)
  nullify(f_ran_state)
  if (c_associated(ran_state))   call c_f_pointer(ran_state, f_ran_state)
  call ran_gauss_converter(f_set_call_ptr, set_sigma_cut, f_get_call_ptr, get_sigma_cut, &
      f_ran_state)

  if (present(get)) call to_c_str(f_get, get)
end subroutine
subroutine fortran_ran_gauss_scalar (harvest, ran_state, sigma_cut, index_quasi) bind(c)

  use random_mod, only: random_state_struct
  real(c_double) :: harvest  ! 0D_NOT_real
  type(c_ptr), value :: ran_state  ! 0D_NOT_type
  type(random_state_struct), pointer :: f_ran_state
  real(c_double), optional :: sigma_cut  ! 0D_NOT_real
  integer(c_int), optional :: index_quasi  ! 0D_NOT_integer
  nullify(f_ran_state)
  if (c_associated(ran_state))   call c_f_pointer(ran_state, f_ran_state)
  call ran_gauss_scalar(harvest, f_ran_state, sigma_cut, index_quasi)

end subroutine
subroutine fortran_ran_gauss_vector (harvest, ran_state, sigma_cut) bind(c)

  use random_mod, only: random_state_struct
  type(array_descriptor_t), intent(in) :: harvest
  real(rp), pointer :: f_harvest(:)
  real(c_double), pointer :: f_harvest_ptr(:)
  type(c_ptr), value :: ran_state  ! 0D_NOT_type
  type(random_state_struct), pointer :: f_ran_state
  real(c_double), optional :: sigma_cut  ! 0D_NOT_real
  !! general array (1D_NOT_real) inout
  if (c_associated(harvest%data_ptr)) then
    call c_f_pointer(harvest%data_ptr, f_harvest_ptr, [harvest%dims(1)])
    f_harvest => f_harvest_ptr
  else
    f_harvest => null()
  endif
  nullify(f_ran_state)
  if (c_associated(ran_state))   call c_f_pointer(ran_state, f_ran_state)
  call ran_gauss_vector(f_harvest, f_ran_state, sigma_cut)

end subroutine
subroutine fortran_ran_seed_get (seed) bind(c)

  integer(c_int) :: seed  ! 0D_NOT_integer
  call ran_seed_get(seed)

end subroutine
subroutine fortran_ran_seed_put (seed, mpi_offset) bind(c)

  integer(c_int) :: seed  ! 0D_NOT_integer
  integer(c_int), optional :: mpi_offset  ! 0D_NOT_integer
  call ran_seed_put(seed, mpi_offset)

end subroutine
subroutine fortran_ran_uniform_scalar (harvest, ran_state, index_quasi) bind(c)

  use random_mod, only: random_state_struct
  real(c_double) :: harvest  ! 0D_NOT_real
  type(c_ptr), value :: ran_state  ! 0D_NOT_type
  type(random_state_struct), pointer :: f_ran_state
  integer(c_int), optional :: index_quasi  ! 0D_NOT_integer
  nullify(f_ran_state)
  if (c_associated(ran_state))   call c_f_pointer(ran_state, f_ran_state)
  call ran_uniform(harvest, f_ran_state, index_quasi)

end subroutine
subroutine fortran_ran_uniform_vector (harvest, ran_state) bind(c)

  use random_mod, only: random_state_struct
  type(array_descriptor_t), intent(in) :: harvest
  real(rp), pointer :: f_harvest(:)
  real(c_double), pointer :: f_harvest_ptr(:)
  type(c_ptr), value :: ran_state  ! 0D_NOT_type
  type(random_state_struct), pointer :: f_ran_state
  !! general array (1D_NOT_real) inout
  if (c_associated(harvest%data_ptr)) then
    call c_f_pointer(harvest%data_ptr, f_harvest_ptr, [harvest%dims(1)])
    f_harvest => f_harvest_ptr
  else
    f_harvest => null()
  endif
  nullify(f_ran_state)
  if (c_associated(ran_state))   call c_f_pointer(ran_state, f_ran_state)
  call ran_uniform(f_harvest, f_ran_state)

end subroutine
subroutine fortran_rcelbd (mc, elb, eld) bind(c)

  real(c_double) :: mc  ! 0D_NOT_real
  real(sp) :: f_mc
  real(c_double) :: elb  ! 0D_NOT_real
  real(sp) :: f_elb
  real(c_double) :: eld  ! 0D_NOT_real
  real(sp) :: f_eld
  f_mc = mc
  f_elb = elb
  f_eld = eld
  call rcelbd(f_mc, f_elb, f_eld)

end subroutine
subroutine fortran_read_a_line (prompt, line_out, trim_prompt, prompt_color, prompt_bold, &
    history_file) bind(c)

  character(kind=c_char) :: prompt(*)
  character(len=4096), target :: f_prompt
  character(kind=c_char) :: line_out(*)
  character(len=4096), target :: f_line_out
  logical(c_bool), optional :: trim_prompt  ! 0D_NOT_logical
  logical, target :: f_trim_prompt
  logical, pointer :: f_trim_prompt_ptr
  character(kind=c_char), optional :: prompt_color(*)
  character(len=4096), target :: f_prompt_color
  character(len=4096), pointer :: f_prompt_color_call_ptr
  logical(c_bool), optional :: prompt_bold  ! 0D_NOT_logical
  logical, target :: f_prompt_bold
  logical, pointer :: f_prompt_bold_ptr
  character(kind=c_char), optional :: history_file(*)
  character(len=4096), target :: f_history_file
  character(len=4096), pointer :: f_history_file_call_ptr
  call to_f_str(prompt, f_prompt)
  call opt_logical_in(trim_prompt, f_trim_prompt, f_trim_prompt_ptr)
  call opt_str_in(prompt_color, f_prompt_color, f_prompt_color_call_ptr, .true.)
  call opt_logical_in(prompt_bold, f_prompt_bold, f_prompt_bold_ptr)
  call opt_str_in(history_file, f_history_file, f_history_file_call_ptr, .true.)
  call read_a_line(f_prompt, f_line_out, f_trim_prompt_ptr, f_prompt_color_call_ptr, &
      f_prompt_bold_ptr, f_history_file_call_ptr)

  call to_c_str(f_line_out, line_out)
end subroutine
subroutine fortran_readline_read_history (history_file, status) bind(c)

  character(kind=c_char) :: history_file(*)
  character(len=4096), target :: f_history_file
  integer(c_int) :: status  ! 0D_NOT_integer
  call to_f_str(history_file, f_history_file)
  call readline_read_history(f_history_file, status)

end subroutine
subroutine fortran_readline_write_history (history_file, status) bind(c)

  character(kind=c_char) :: history_file(*)
  character(len=4096), target :: f_history_file
  integer(c_int) :: status  ! 0D_NOT_integer
  call to_f_str(history_file, f_history_file)
  call readline_write_history(f_history_file, status)

end subroutine
subroutine fortran_real_num_fortran_format (number, width, n_blanks, fmt_str) bind(c)

  real(c_double) :: number  ! 0D_NOT_real
  integer(c_int) :: width  ! 0D_NOT_integer
  integer(c_int), optional :: n_blanks  ! 0D_NOT_integer
  character(kind=c_char) :: fmt_str(*)
  character(len=4096), target :: f_fmt_str
  f_fmt_str = real_num_fortran_format(number, width, n_blanks)

  call to_c_str(f_fmt_str, fmt_str)
end subroutine
subroutine fortran_real_path (path_in, path_out, is_ok) bind(c)

  character(kind=c_char) :: path_in(*)
  character(len=4096), target :: f_path_in
  character(kind=c_char) :: path_out(*)
  character(len=4096), target :: f_path_out
  logical(c_bool) :: is_ok  ! 0D_NOT_logical
  call to_f_str(path_in, f_path_in)
  call to_f_str(path_out, f_path_out)
  is_ok = real_path(f_path_in, f_path_out)

end subroutine
subroutine fortran_real_str (r_num, n_signif, n_decimal, str) bind(c)

  real(c_double) :: r_num  ! 0D_NOT_real
  integer(c_int), optional :: n_signif  ! 0D_NOT_integer
  integer(c_int), optional :: n_decimal  ! 0D_NOT_integer
  character(kind=c_char) :: str(*)
  character(len=4096), target :: f_str
  f_str = real_str(r_num, n_signif, n_decimal)

  call to_c_str(f_str, str)
end subroutine
subroutine fortran_real_to_string (real_num, width, n_signif, n_decimal, str) bind(c)

  real(c_double) :: real_num  ! 0D_NOT_real
  integer(c_int) :: width  ! 0D_NOT_integer
  integer(c_int), optional :: n_signif  ! 0D_NOT_integer
  integer(c_int), optional :: n_decimal  ! 0D_NOT_integer
  character(kind=c_char) :: str(*)
  character(len=4096), target :: f_str
  f_str = real_to_string(real_num, width, n_signif, n_decimal)

  call to_c_str(f_str, str)
end subroutine
subroutine fortran_reallocate_spline (spline, n, n_min, exact) bind(c)

  use spline_mod, only: spline_struct
  type(c_ptr), intent(in), value :: spline
  type(spline_struct_container_alloc), pointer :: f_spline
  integer(c_int) :: n  ! 0D_NOT_integer
  integer(c_int), optional :: n_min  ! 0D_NOT_integer
  logical(c_bool), optional :: exact  ! 0D_NOT_logical
  logical, target :: f_exact
  logical, pointer :: f_exact_ptr
  nullify(f_spline)
  if (c_associated(spline))   call c_f_pointer(spline, f_spline)
  call opt_logical_in(exact, f_exact, f_exact_ptr)
  call reallocate_spline(f_spline%data, n, n_min, f_exact_ptr)

end subroutine
subroutine fortran_relbd (phi, phic, mc, b, d) bind(c)

  real(c_double) :: phi  ! 0D_NOT_real
  real(sp) :: f_phi
  real(c_double) :: phic  ! 0D_NOT_real
  real(sp) :: f_phic
  real(c_double) :: mc  ! 0D_NOT_real
  real(sp) :: f_mc
  real(c_double) :: b  ! 0D_NOT_real
  real(sp) :: f_b
  real(c_double) :: d  ! 0D_NOT_real
  real(sp) :: f_d
  f_phi = phi
  f_phic = phic
  f_mc = mc
  f_b = b
  f_d = d
  call relbd(f_phi, f_phic, f_mc, f_b, f_d)

end subroutine
subroutine fortran_relcbd (c0, mc, b, dx) bind(c)

  real(c_double) :: c0  ! 0D_NOT_real
  real(sp) :: f_c0
  real(c_double) :: mc  ! 0D_NOT_real
  real(sp) :: f_mc
  real(c_double) :: b  ! 0D_NOT_real
  real(sp) :: f_b
  real(c_double) :: dx  ! 0D_NOT_real
  real(sp) :: f_dx
  f_c0 = c0
  f_mc = mc
  f_b = b
  f_dx = dx
  call relcbd(f_c0, f_mc, f_b, f_dx)

end subroutine
subroutine fortran_relsbd (s0, mc, b, d) bind(c)

  real(c_double) :: s0  ! 0D_NOT_real
  real(sp) :: f_s0
  real(c_double) :: mc  ! 0D_NOT_real
  real(sp) :: f_mc
  real(c_double) :: b  ! 0D_NOT_real
  real(sp) :: f_b
  real(c_double) :: d  ! 0D_NOT_real
  real(sp) :: f_d
  f_s0 = s0
  f_mc = mc
  f_b = b
  f_d = d
  call relsbd(f_s0, f_mc, f_b, f_d)

end subroutine
subroutine fortran_rgelbd (phi, mc, elb, eld) bind(c)

  real(c_double) :: phi  ! 0D_NOT_real
  real(sp) :: f_phi
  real(c_double) :: mc  ! 0D_NOT_real
  real(sp) :: f_mc
  real(c_double) :: elb  ! 0D_NOT_real
  real(sp) :: f_elb
  real(c_double) :: eld  ! 0D_NOT_real
  real(sp) :: f_eld
  f_phi = phi
  f_mc = mc
  f_elb = elb
  f_eld = eld
  call rgelbd(f_phi, f_mc, f_elb, f_eld)

end subroutine
subroutine fortran_rms_value (val_arr, good_val, ave_val, rms_val) bind(c)

  type(array_descriptor_t), intent(in) :: val_arr
  real(rp), pointer :: f_val_arr(:)
  real(c_double), pointer :: f_val_arr_ptr(:)
  type(c_ptr), intent(in), value :: good_val
  type(logical_container_alloc), pointer :: f_good_val
  real(c_double) :: ave_val  ! 0D_NOT_real
  real(c_double) :: rms_val  ! 0D_NOT_real
  !! general array (1D_NOT_real) in
  if (c_associated(val_arr%data_ptr)) then
    call c_f_pointer(val_arr%data_ptr, f_val_arr_ptr, [val_arr%dims(1)])
    f_val_arr => f_val_arr_ptr
  else
    f_val_arr => null()
  endif
  nullify(f_good_val)
  if (c_associated(good_val))   call c_f_pointer(good_val, f_good_val)
  rms_val = rms_value(f_val_arr, f_good_val%data, ave_val)

end subroutine
subroutine fortran_rot_2d (vec_in, angle, vec_out) bind(c)

  type(array_descriptor_t), intent(in) :: vec_in
  real(rp) :: f_vec_in(2)
  real(c_double), pointer :: f_vec_in_ptr(:)
  real(c_double) :: angle  ! 0D_NOT_real
  type(array_descriptor_t), intent(in) :: vec_out
  real(rp) :: f_vec_out(2)
  real(c_double), pointer :: f_vec_out_ptr(:)
  !! general array (1D_NOT_real) in
  if (c_associated(vec_in%data_ptr)) then
    call c_f_pointer(vec_in%data_ptr, f_vec_in_ptr, [vec_in%dims(1)])
    f_vec_in = f_vec_in_ptr(:)
  else
    f_vec_in_ptr => null()
  endif
  !! general array (1D_NOT_real) out
  if (c_associated(vec_out%data_ptr)) then
    call c_f_pointer(vec_out%data_ptr, f_vec_out_ptr, [vec_out%dims(1)])
    ! output-only
  else
    f_vec_out_ptr => null()
  endif
  f_vec_out = rot_2d(f_vec_in, angle)

  ! out: f_vec_out 1D_NOT_real
  if (c_associated(vec_out%data_ptr)) then
    call c_f_pointer(vec_out%data_ptr, f_vec_out_ptr, [vec_out%dims(1)])
    f_vec_out_ptr = f_vec_out(:)
  endif
end subroutine
subroutine fortran_rotate_vec (vec, axis, angle) bind(c)

  type(array_descriptor_t), intent(in) :: vec
  real(rp), pointer :: f_vec(:)
  real(c_double), pointer :: f_vec_ptr(:)
  integer(c_int) :: axis  ! 0D_NOT_integer
  real(c_double) :: angle  ! 0D_NOT_real
  !! general array (1D_NOT_real) inout
  if (c_associated(vec%data_ptr)) then
    call c_f_pointer(vec%data_ptr, f_vec_ptr, [vec%dims(1)])
    f_vec => f_vec_ptr
  else
    f_vec => null()
  endif
  call rotate_vec(f_vec, axis, angle)

end subroutine
subroutine fortran_rotate_vec_given_axis_angle (vec_in, axis, angle, vec_out) bind(c)

  type(array_descriptor_t), intent(in) :: vec_in
  real(rp) :: f_vec_in(3)
  real(c_double), pointer :: f_vec_in_ptr(:)
  type(array_descriptor_t), intent(in) :: axis
  real(rp), pointer :: f_axis(:)
  real(c_double), pointer :: f_axis_ptr(:)
  real(c_double) :: angle  ! 0D_NOT_real
  type(array_descriptor_t), intent(in) :: vec_out
  real(rp) :: f_vec_out(3)
  real(c_double), pointer :: f_vec_out_ptr(:)
  !! general array (1D_NOT_real) in
  if (c_associated(vec_in%data_ptr)) then
    call c_f_pointer(vec_in%data_ptr, f_vec_in_ptr, [vec_in%dims(1)])
    f_vec_in = f_vec_in_ptr(:)
  else
    f_vec_in_ptr => null()
  endif
  !! general array (1D_NOT_real) in
  if (c_associated(axis%data_ptr)) then
    call c_f_pointer(axis%data_ptr, f_axis_ptr, [axis%dims(1)])
    f_axis => f_axis_ptr
  else
    f_axis => null()
  endif
  !! general array (1D_NOT_real) out
  if (c_associated(vec_out%data_ptr)) then
    call c_f_pointer(vec_out%data_ptr, f_vec_out_ptr, [vec_out%dims(1)])
    ! output-only
  else
    f_vec_out_ptr => null()
  endif
  f_vec_out = rotate_vec_given_axis_angle(f_vec_in, f_axis, angle)

  ! out: f_vec_out 1D_NOT_real
  if (c_associated(vec_out%data_ptr)) then
    call c_f_pointer(vec_out%data_ptr, f_vec_out_ptr, [vec_out%dims(1)])
    f_vec_out_ptr = f_vec_out(:)
  endif
end subroutine
subroutine fortran_rp8 (int_in, re_out) bind(c)

  integer(c_int) :: int_in  ! 0D_NOT_integer
  real(c_double) :: re_out  ! 0D_NOT_real
  re_out = rp8(int_in)

end subroutine
subroutine fortran_rserbd (y, m, b, d) bind(c)

  real(c_double) :: y  ! 0D_NOT_real
  real(sp) :: f_y
  real(c_double) :: m  ! 0D_NOT_real
  real(sp) :: f_m
  real(c_double) :: b  ! 0D_NOT_real
  real(sp) :: f_b
  real(c_double) :: d  ! 0D_NOT_real
  real(sp) :: f_d
  f_y = y
  f_m = m
  f_b = b
  f_d = d
  call rserbd(f_y, f_m, f_b, f_d)

end subroutine
subroutine fortran_run_timer (command, time, time0) bind(c)

  character(kind=c_char) :: command(*)
  character(len=4096), target :: f_command
  real(c_double), optional :: time  ! 0D_NOT_real
  real(c_double), optional :: time0  ! 0D_NOT_real
  call to_f_str(command, f_command)
  call run_timer(f_command, time, time0)

end subroutine
subroutine fortran_serbd (y, m, b, d) bind(c)

  real(c_double) :: y  ! 0D_NOT_real
  real(c_double) :: m  ! 0D_NOT_real
  real(c_double) :: b  ! 0D_NOT_real
  real(c_double) :: d  ! 0D_NOT_real
  call serbd(y, m, b, d)

end subroutine
subroutine fortran_set_all_ptr (a_ptr, value, delta, value_set) bind(c)

  use sim_utils_struct, only: all_pointer_struct
  type(c_ptr), value :: a_ptr  ! 0D_NOT_type
  type(all_pointer_struct), pointer :: f_a_ptr
  real(c_double) :: value  ! 0D_NOT_real
  logical(c_bool), optional :: delta  ! 0D_NOT_logical
  logical, target :: f_delta
  logical, pointer :: f_delta_ptr
  real(c_double), optional :: value_set  ! 0D_NOT_real
  call c_f_pointer(a_ptr, f_a_ptr)
  call opt_logical_in(delta, f_delta, f_delta_ptr)
  call set_all_ptr(f_a_ptr, value, f_delta_ptr, value_set)

end subroutine
subroutine fortran_set_env (env_name, env_value, err_flag) bind(c)

  character(kind=c_char) :: env_name(*)
  character(len=4096), target :: f_env_name
  character(kind=c_char) :: env_value(*)
  character(len=4096), target :: f_env_value
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call to_f_str(env_name, f_env_name)
  call to_f_str(env_value, f_env_value)
  f_err_flag = err_flag
  call set_env(f_env_name, f_env_value, f_err_flag)

end subroutine
subroutine fortran_set_parameter_int (param_val, set_val, save_val) bind(c)

  integer(c_int) :: param_val  ! 0D_NOT_integer
  integer(c_int) :: set_val  ! 0D_NOT_integer
  integer(c_int) :: save_val  ! 0D_NOT_integer
  save_val = set_parameter(param_val, set_val)

end subroutine
subroutine fortran_set_parameter_logic (param_val, set_val, save_val) bind(c)

  logical(c_bool) :: param_val  ! 0D_NOT_logical
  logical :: f_param_val
  logical(c_bool) :: set_val  ! 0D_NOT_logical
  logical :: f_set_val
  logical(c_bool) :: save_val  ! 0D_NOT_logical
  f_param_val = param_val
  f_set_val = set_val
  save_val = set_parameter(f_param_val, f_set_val)

end subroutine
subroutine fortran_set_parameter_real (param_val, set_val, save_val) bind(c)

  real(c_double) :: param_val  ! 0D_NOT_real
  real(c_double) :: set_val  ! 0D_NOT_real
  real(c_double) :: save_val  ! 0D_NOT_real
  save_val = set_parameter(param_val, set_val)

end subroutine
subroutine fortran_set_species_charge (species_in, charge, species_charged) bind(c)

  integer(c_int) :: species_in  ! 0D_NOT_integer
  integer(c_int) :: charge  ! 0D_NOT_integer
  integer(c_int) :: species_charged  ! 0D_NOT_integer
  species_charged = set_species_charge(species_in, charge)

end subroutine
subroutine fortran_sign_of_int (num, zero_is_zero, num_sign) bind(c)

  integer(c_int) :: num  ! 0D_NOT_integer
  logical(c_bool), optional :: zero_is_zero  ! 0D_NOT_logical
  logical, target :: f_zero_is_zero
  logical, pointer :: f_zero_is_zero_ptr
  integer(c_int) :: num_sign  ! 0D_NOT_integer
  call opt_logical_in(zero_is_zero, f_zero_is_zero, f_zero_is_zero_ptr)
  num_sign = sign_of(num, f_zero_is_zero_ptr)

end subroutine
subroutine fortran_sign_of_real (num, zero_is_zero, num_sign) bind(c)

  real(c_double) :: num  ! 0D_NOT_real
  logical(c_bool), optional :: zero_is_zero  ! 0D_NOT_logical
  logical, target :: f_zero_is_zero
  logical, pointer :: f_zero_is_zero_ptr
  integer(c_int) :: num_sign  ! 0D_NOT_integer
  call opt_logical_in(zero_is_zero, f_zero_is_zero, f_zero_is_zero_ptr)
  num_sign = sign_of(num, f_zero_is_zero_ptr)

end subroutine
subroutine fortran_sinc (x, nd, y) bind(c)

  real(c_double) :: x  ! 0D_NOT_real
  integer(c_int), optional :: nd  ! 0D_NOT_integer
  real(c_double) :: y  ! 0D_NOT_real
  y = sinc(x, nd)

end subroutine
subroutine fortran_sincc (x, nd, y) bind(c)

  real(c_double) :: x  ! 0D_NOT_real
  integer(c_int), optional :: nd  ! 0D_NOT_integer
  real(c_double) :: y  ! 0D_NOT_real
  y = sincc(x, nd)

end subroutine
subroutine fortran_sinhx_x (x, nd, y) bind(c)

  real(c_double) :: x  ! 0D_NOT_real
  integer(c_int), optional :: nd  ! 0D_NOT_integer
  real(c_double) :: y  ! 0D_NOT_real
  y = sinhx_x(x, nd)

end subroutine
subroutine fortran_skip_header (ix_unit, error_flag) bind(c)

  integer(c_int) :: ix_unit  ! 0D_NOT_integer
  logical(c_bool) :: error_flag  ! 0D_NOT_logical
  logical :: f_error_flag
  f_error_flag = error_flag
  call skip_header(ix_unit, f_error_flag)

end subroutine
subroutine fortran_special_projection (f, status, func_retval__) bind(c)

  real(c_double) :: f  ! 0D_NOT_real
  integer(c_int), optional :: status  ! 0D_NOT_integer
  real(c_double) :: func_retval__  ! 0D_NOT_real
  func_retval__ = special_projection(f, status)

end subroutine
subroutine fortran_species_id (name, default_, print_err, species) bind(c)

  character(kind=c_char) :: name(*)
  character(len=4096), target :: f_name
  integer(c_int), optional :: default_  ! 0D_NOT_integer
  logical(c_bool), optional :: print_err  ! 0D_NOT_logical
  logical, target :: f_print_err
  logical, pointer :: f_print_err_ptr
  integer(c_int) :: species  ! 0D_NOT_integer
  call to_f_str(name, f_name)
  call opt_logical_in(print_err, f_print_err, f_print_err_ptr)
  species = species_id(f_name, default_, f_print_err_ptr)

end subroutine
subroutine fortran_species_id_from_openpmd (pmd_name, charge, species) bind(c)

  character(kind=c_char) :: pmd_name(*)
  character(len=4096), target :: f_pmd_name
  integer(c_int) :: charge  ! 0D_NOT_integer
  integer(c_int) :: species  ! 0D_NOT_integer
  call to_f_str(pmd_name, f_pmd_name)
  species = species_id_from_openpmd(f_pmd_name, charge)

end subroutine
subroutine fortran_species_name (species, name) bind(c)

  integer(c_int) :: species  ! 0D_NOT_integer
  character(kind=c_char) :: name(*)
  character(len=4096), target :: f_name
  f_name = species_name(species)

  call to_c_str(f_name, name)
end subroutine
subroutine fortran_species_of (mass, charge, species) bind(c)

  real(c_double) :: mass  ! 0D_NOT_real
  integer(c_int) :: charge  ! 0D_NOT_integer
  integer(c_int) :: species  ! 0D_NOT_integer
  species = species_of(mass, charge)

end subroutine
subroutine fortran_spin_of (species, non_subatomic_default, spin) bind(c)

  integer(c_int) :: species  ! 0D_NOT_integer
  real(c_double), optional :: non_subatomic_default  ! 0D_NOT_real
  real(c_double) :: spin  ! 0D_NOT_real
  spin = spin_of(species, non_subatomic_default)

end subroutine
subroutine fortran_spline1 (a_spline, x, n, y) bind(c)

  use spline_mod, only: spline_struct
  type(c_ptr), value :: a_spline  ! 0D_NOT_type
  type(spline_struct), pointer :: f_a_spline
  real(c_double) :: x  ! 0D_NOT_real
  integer(c_int), optional :: n  ! 0D_NOT_integer
  real(c_double) :: y  ! 0D_NOT_real
  call c_f_pointer(a_spline, f_a_spline)
  y = spline1(f_a_spline, x, n)

end subroutine
subroutine fortran_spline_akima (spline, ok) bind(c)

  use spline_mod, only: spline_struct
  type(array_descriptor_t), intent(in) :: spline
  type(spline_struct), pointer :: f_spline(:)
  type(spline_struct), pointer :: f_spline_ptr(:)
  logical(c_bool) :: ok  ! 0D_NOT_logical
  logical :: f_ok
  !! type array (1D_NOT_type)
  if (c_associated(spline%data_ptr)) then
    call c_f_pointer(spline%data_ptr, f_spline_ptr, [spline%dims(1)])
    f_spline => f_spline_ptr
  else
    f_spline => null()
  endif
  call spline_akima(f_spline, f_ok)

  ok = f_ok
end subroutine
subroutine fortran_spline_akima_interpolate (x_knot, y_knot, x, ok, y, dy) bind(c)

  type(array_descriptor_t), intent(in) :: x_knot
  real(rp), pointer :: f_x_knot(:)
  real(c_double), pointer :: f_x_knot_ptr(:)
  type(array_descriptor_t), intent(in) :: y_knot
  real(rp), pointer :: f_y_knot(:)
  real(c_double), pointer :: f_y_knot_ptr(:)
  real(c_double) :: x  ! 0D_NOT_real
  logical(c_bool) :: ok  ! 0D_NOT_logical
  logical :: f_ok
  real(c_double) :: y  ! 0D_NOT_real
  real(c_double) :: dy  ! 0D_NOT_real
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
  call spline_akima_interpolate(f_x_knot, f_y_knot, x, f_ok, y, dy)

  ok = f_ok
end subroutine
subroutine fortran_spline_evaluate (spline, x, ok, y, dy) bind(c)

  use spline_mod, only: spline_struct
  type(array_descriptor_t), intent(in) :: spline
  type(spline_struct), pointer :: f_spline(:)
  type(spline_struct), pointer :: f_spline_ptr(:)
  real(c_double) :: x  ! 0D_NOT_real
  logical(c_bool) :: ok  ! 0D_NOT_logical
  logical :: f_ok
  real(c_double) :: y  ! 0D_NOT_real
  real(c_double) :: dy  ! 0D_NOT_real
  !! type array (1D_NOT_type)
  if (c_associated(spline%data_ptr)) then
    call c_f_pointer(spline%data_ptr, f_spline_ptr, [spline%dims(1)])
    f_spline => f_spline_ptr
  else
    f_spline => null()
  endif
  call spline_evaluate(f_spline, x, f_ok, y, dy)

  ok = f_ok
end subroutine
subroutine fortran_sqrt_alpha (alpha, x, y) bind(c)

  real(c_double) :: alpha  ! 0D_NOT_real
  real(c_double) :: x  ! 0D_NOT_real
  real(c_double) :: y  ! 0D_NOT_real
  y = sqrt_alpha(alpha, x)

end subroutine
subroutine fortran_sqrt_one (x, nd, ds1) bind(c)

  real(c_double) :: x  ! 0D_NOT_real
  integer(c_int), optional :: nd  ! 0D_NOT_integer
  real(c_double) :: ds1  ! 0D_NOT_real
  ds1 = sqrt_one(x, nd)

end subroutine
subroutine fortran_str_count (str, match, num) bind(c)

  character(kind=c_char) :: str(*)
  character(len=4096), target :: f_str
  character(kind=c_char) :: match(*)
  character(len=4096), target :: f_match
  integer(c_int) :: num  ! 0D_NOT_integer
  call to_f_str(str, f_str)
  call to_f_str(match, f_match)
  num = str_count(f_str, f_match)

end subroutine
subroutine fortran_str_downcase (dst, src) bind(c)

  character(kind=c_char) :: dst(*)
  character(len=4096), target :: f_dst
  character(kind=c_char) :: src(*)
  character(len=4096), target :: f_src
  call to_f_str(src, f_src)
  call str_downcase(f_dst, f_src)

  call to_c_str(f_dst, dst)
end subroutine
subroutine fortran_str_first_in_set (line, set, ignore_clauses, ix_match) bind(c)

  character(kind=c_char) :: line(*)
  character(len=4096), target :: f_line
  character(kind=c_char) :: set(*)
  character(len=4096), target :: f_set
  logical(c_bool), optional :: ignore_clauses  ! 0D_NOT_logical
  logical, target :: f_ignore_clauses
  logical, pointer :: f_ignore_clauses_ptr
  integer(c_int) :: ix_match  ! 0D_NOT_integer
  call to_f_str(line, f_line)
  call to_f_str(set, f_set)
  call opt_logical_in(ignore_clauses, f_ignore_clauses, f_ignore_clauses_ptr)
  ix_match = str_first_in_set(f_line, f_set, f_ignore_clauses_ptr)

end subroutine
subroutine fortran_str_first_not_in_set (line, set, ix_match) bind(c)

  character(kind=c_char) :: line(*)
  character(len=4096), target :: f_line
  character(kind=c_char) :: set(*)
  character(len=4096), target :: f_set
  integer(c_int) :: ix_match  ! 0D_NOT_integer
  call to_f_str(line, f_line)
  call to_f_str(set, f_set)
  ix_match = str_first_not_in_set(f_line, f_set)

end subroutine
subroutine fortran_str_last_in_set (line, set, ix_match) bind(c)

  character(kind=c_char) :: line(*)
  character(len=4096), target :: f_line
  character(kind=c_char) :: set(*)
  character(len=4096), target :: f_set
  integer(c_int) :: ix_match  ! 0D_NOT_integer
  call to_f_str(line, f_line)
  call to_f_str(set, f_set)
  ix_match = str_last_in_set(f_line, f_set)

end subroutine
subroutine fortran_str_last_not_in_set (line, set, ix_match) bind(c)

  character(kind=c_char) :: line(*)
  character(len=4096), target :: f_line
  character(kind=c_char) :: set(*)
  character(len=4096), target :: f_set
  integer(c_int) :: ix_match  ! 0D_NOT_integer
  call to_f_str(line, f_line)
  call to_f_str(set, f_set)
  ix_match = str_last_not_in_set(f_line, f_set)

end subroutine
subroutine fortran_str_match_wild (str, pat, a_match) bind(c)

  character(kind=c_char) :: str(*)
  character(len=4096), target :: f_str
  character(kind=c_char) :: pat(*)
  character(len=4096), target :: f_pat
  logical(c_bool) :: a_match  ! 0D_NOT_logical
  call to_f_str(str, f_str)
  call to_f_str(pat, f_pat)
  a_match = str_match_wild(f_str, f_pat)

end subroutine
subroutine fortran_str_substitute (string, str_match, str_replace, do_trim, ignore_escaped) &
    bind(c)

  character(kind=c_char) :: string(*)
  character(len=4096), target :: f_string
  character(kind=c_char), optional :: str_match(*)
  character(len=4096), target :: f_str_match
  character(len=4096), pointer :: f_str_match_call_ptr
  character(kind=c_char), optional :: str_replace(*)
  character(len=4096), target :: f_str_replace
  character(len=4096), pointer :: f_str_replace_call_ptr
  logical(c_bool), optional :: do_trim  ! 0D_NOT_logical
  logical, target :: f_do_trim
  logical, pointer :: f_do_trim_ptr
  logical(c_bool), optional :: ignore_escaped  ! 0D_NOT_logical
  logical, target :: f_ignore_escaped
  logical, pointer :: f_ignore_escaped_ptr
  call to_f_str(string, f_string)
  call opt_str_in(str_match, f_str_match, f_str_match_call_ptr, .true.)
  call opt_str_in(str_replace, f_str_replace, f_str_replace_call_ptr, .true.)
  call opt_logical_in(do_trim, f_do_trim, f_do_trim_ptr)
  call opt_logical_in(ignore_escaped, f_ignore_escaped, f_ignore_escaped_ptr)
  call str_substitute(f_string, f_str_match_call_ptr, f_str_replace_call_ptr, f_do_trim_ptr, &
      f_ignore_escaped_ptr)

end subroutine
subroutine fortran_str_upcase (dst, src) bind(c)

  character(kind=c_char) :: dst(*)
  character(len=4096), target :: f_dst
  character(kind=c_char) :: src(*)
  character(len=4096), target :: f_src
  call to_f_str(src, f_src)
  call str_upcase(f_dst, f_src)

  call to_c_str(f_dst, dst)
end subroutine
subroutine fortran_string_to_int (line, default_, err_flag, err_print_flag, value) bind(c)

  character(kind=c_char) :: line(*)
  character(len=4096), target :: f_line
  integer(c_int) :: default_  ! 0D_NOT_integer
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  logical(c_bool), optional :: err_print_flag  ! 0D_NOT_logical
  logical, target :: f_err_print_flag
  logical, pointer :: f_err_print_flag_ptr
  integer(c_int) :: value  ! 0D_NOT_integer
  call to_f_str(line, f_line)
  f_err_flag = err_flag
  call opt_logical_in(err_print_flag, f_err_print_flag, f_err_print_flag_ptr)
  value = string_to_int(f_line, default_, f_err_flag, f_err_print_flag_ptr)

end subroutine
subroutine fortran_string_to_real (line, default_, err_flag, err_print_flag, value) bind(c)

  character(kind=c_char) :: line(*)
  character(len=4096), target :: f_line
  real(c_double) :: default_  ! 0D_NOT_real
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  logical(c_bool), optional :: err_print_flag  ! 0D_NOT_logical
  logical, target :: f_err_print_flag
  logical, pointer :: f_err_print_flag_ptr
  real(c_double) :: value  ! 0D_NOT_real
  call to_f_str(line, f_line)
  f_err_flag = err_flag
  call opt_logical_in(err_print_flag, f_err_print_flag, f_err_print_flag_ptr)
  value = string_to_real(f_line, default_, f_err_flag, f_err_print_flag_ptr)

end subroutine
subroutine fortran_string_trim (in_string, out_string, word_len) bind(c)

  character(kind=c_char) :: in_string(*)
  character(len=4096), target :: f_in_string
  character(kind=c_char) :: out_string(*)
  character(len=4096), target :: f_out_string
  integer(c_int) :: word_len  ! 0D_NOT_integer
  call to_f_str(in_string, f_in_string)
  call to_f_str(out_string, f_out_string)
  call string_trim(f_in_string, f_out_string, word_len)

end subroutine
subroutine fortran_string_trim2 (in_str, delimitors, out_str, ix_word, delim, ix_next) bind(c)

  character(kind=c_char) :: in_str(*)
  character(len=4096), target :: f_in_str
  character(kind=c_char) :: delimitors(*)
  character(len=4096), target :: f_delimitors
  character(kind=c_char) :: out_str(*)
  character(len=4096), target :: f_out_str
  integer(c_int) :: ix_word  ! 0D_NOT_integer
  character(kind=c_char) :: delim(*)
  character(len=4096), target :: f_delim
  integer(c_int) :: ix_next  ! 0D_NOT_integer
  call to_f_str(in_str, f_in_str)
  call to_f_str(delimitors, f_delimitors)
  call to_f_str(out_str, f_out_str)
  call to_f_str(delim, f_delim)
  call string_trim2(f_in_str, f_delimitors, f_out_str, ix_word, f_delim, ix_next)

end subroutine
subroutine fortran_suggest_lmdif (XV, FV, eps, itermx, at_end, reset_flag) bind(c)

  type(array_descriptor_t), intent(in) :: XV
  real(dp), pointer :: f_XV(:)
  real(c_double), pointer :: f_XV_ptr(:)
  type(array_descriptor_t), intent(in) :: FV
  real(dp), pointer :: f_FV(:)
  real(c_double), pointer :: f_FV_ptr(:)
  real(c_double) :: eps  ! 0D_NOT_real
  integer(c_int) :: itermx  ! 0D_NOT_integer
  logical(c_bool) :: at_end  ! 0D_NOT_logical
  logical :: f_at_end
  logical(c_bool), optional :: reset_flag  ! 0D_NOT_logical
  logical, target :: f_reset_flag
  logical, pointer :: f_reset_flag_ptr
  !! general array (1D_NOT_real) inout
  if (c_associated(XV%data_ptr)) then
    call c_f_pointer(XV%data_ptr, f_XV_ptr, [XV%dims(1)])
    f_XV => f_XV_ptr
  else
    f_XV => null()
  endif
  !! general array (1D_NOT_real) inout
  if (c_associated(FV%data_ptr)) then
    call c_f_pointer(FV%data_ptr, f_FV_ptr, [FV%dims(1)])
    f_FV => f_FV_ptr
  else
    f_FV => null()
  endif
  call opt_logical_in(reset_flag, f_reset_flag, f_reset_flag_ptr)
  call suggest_lmdif(f_XV, f_FV, eps, itermx, f_at_end, f_reset_flag_ptr)

  at_end = f_at_end
end subroutine
subroutine fortran_super_bicubic_coef (y, y1, y2, y12, d1, d2, c) bind(c)

  type(array_descriptor_t), intent(in) :: y
  real(dp) :: f_y(4)
  real(c_double), pointer :: f_y_ptr(:)
  type(array_descriptor_t), intent(in) :: y1
  real(dp) :: f_y1(4)
  real(c_double), pointer :: f_y1_ptr(:)
  type(array_descriptor_t), intent(in) :: y2
  real(dp) :: f_y2(4)
  real(c_double), pointer :: f_y2_ptr(:)
  type(array_descriptor_t), intent(in) :: y12
  real(dp) :: f_y12(4)
  real(c_double), pointer :: f_y12_ptr(:)
  real(c_double) :: d1  ! 0D_NOT_real
  real(c_double) :: d2  ! 0D_NOT_real
  type(array_descriptor_t), intent(in) :: c
  real(dp) :: f_c(4,4)
  real(c_double), pointer :: f_c_ptr(:)
  !! general array (1D_NOT_real) in
  if (c_associated(y%data_ptr)) then
    call c_f_pointer(y%data_ptr, f_y_ptr, [y%dims(1)])
    f_y = f_y_ptr(:)
  else
    f_y_ptr => null()
  endif
  !! general array (1D_NOT_real) in
  if (c_associated(y1%data_ptr)) then
    call c_f_pointer(y1%data_ptr, f_y1_ptr, [y1%dims(1)])
    f_y1 = f_y1_ptr(:)
  else
    f_y1_ptr => null()
  endif
  !! general array (1D_NOT_real) in
  if (c_associated(y2%data_ptr)) then
    call c_f_pointer(y2%data_ptr, f_y2_ptr, [y2%dims(1)])
    f_y2 = f_y2_ptr(:)
  else
    f_y2_ptr => null()
  endif
  !! general array (1D_NOT_real) in
  if (c_associated(y12%data_ptr)) then
    call c_f_pointer(y12%data_ptr, f_y12_ptr, [y12%dims(1)])
    f_y12 = f_y12_ptr(:)
  else
    f_y12_ptr => null()
  endif
  !! general array (2D_NOT_real) out
  if (c_associated(c%data_ptr)) then
    call c_f_pointer(c%data_ptr, f_c_ptr, [product(c%dims(1:c%rank))])
    ! output-only
  else
    f_c_ptr => null()
  endif
  call super_bicubic_coef(f_y, f_y1, f_y2, f_y12, d1, d2, f_c)

  ! out: f_c 2D_NOT_real
  if (c_associated(c%data_ptr)) f_c_ptr = mat2vec(f_c, product(c%dims(1:c%rank)))
end subroutine
subroutine fortran_super_bicubic_interpolation (y, y1, y2, y12, x1l, x1u, x2l, x2u, x1, x2, &
    ansy, ansy1, ansy2) bind(c)

  type(array_descriptor_t), intent(in) :: y
  real(rp) :: f_y(4)
  real(c_double), pointer :: f_y_ptr(:)
  type(array_descriptor_t), intent(in) :: y1
  real(rp) :: f_y1(4)
  real(c_double), pointer :: f_y1_ptr(:)
  type(array_descriptor_t), intent(in) :: y2
  real(rp) :: f_y2(4)
  real(c_double), pointer :: f_y2_ptr(:)
  type(array_descriptor_t), intent(in) :: y12
  real(rp) :: f_y12(4)
  real(c_double), pointer :: f_y12_ptr(:)
  real(c_double) :: x1l  ! 0D_NOT_real
  real(c_double) :: x1u  ! 0D_NOT_real
  real(c_double) :: x2l  ! 0D_NOT_real
  real(c_double) :: x2u  ! 0D_NOT_real
  real(c_double) :: x1  ! 0D_NOT_real
  real(c_double) :: x2  ! 0D_NOT_real
  real(c_double) :: ansy  ! 0D_NOT_real
  real(c_double) :: ansy1  ! 0D_NOT_real
  real(c_double) :: ansy2  ! 0D_NOT_real
  !! general array (1D_NOT_real) in
  if (c_associated(y%data_ptr)) then
    call c_f_pointer(y%data_ptr, f_y_ptr, [y%dims(1)])
    f_y = f_y_ptr(:)
  else
    f_y_ptr => null()
  endif
  !! general array (1D_NOT_real) in
  if (c_associated(y1%data_ptr)) then
    call c_f_pointer(y1%data_ptr, f_y1_ptr, [y1%dims(1)])
    f_y1 = f_y1_ptr(:)
  else
    f_y1_ptr => null()
  endif
  !! general array (1D_NOT_real) in
  if (c_associated(y2%data_ptr)) then
    call c_f_pointer(y2%data_ptr, f_y2_ptr, [y2%dims(1)])
    f_y2 = f_y2_ptr(:)
  else
    f_y2_ptr => null()
  endif
  !! general array (1D_NOT_real) in
  if (c_associated(y12%data_ptr)) then
    call c_f_pointer(y12%data_ptr, f_y12_ptr, [y12%dims(1)])
    f_y12 = f_y12_ptr(:)
  else
    f_y12_ptr => null()
  endif
  call super_bicubic_interpolation(f_y, f_y1, f_y2, f_y12, x1l, x1u, x2l, x2u, x1, x2, ansy, &
      ansy1, ansy2)

end subroutine
subroutine fortran_super_polint (xa, ya, x, y, dy) bind(c)

  type(array_descriptor_t), intent(in) :: xa
  real(rp), pointer :: f_xa(:)
  real(c_double), pointer :: f_xa_ptr(:)
  type(array_descriptor_t), intent(in) :: ya
  real(rp), pointer :: f_ya(:)
  real(c_double), pointer :: f_ya_ptr(:)
  real(c_double) :: x  ! 0D_NOT_real
  real(c_double) :: y  ! 0D_NOT_real
  real(c_double) :: dy  ! 0D_NOT_real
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
  call super_polint(f_xa, f_ya, x, y, dy)

end subroutine
subroutine fortran_super_poly (x, coeffs, value) bind(c)

  real(c_double) :: x  ! 0D_NOT_real
  type(array_descriptor_t), intent(in) :: coeffs
  real(rp), pointer :: f_coeffs(:)
  real(c_double), pointer :: f_coeffs_ptr(:)
  real(c_double) :: value  ! 0D_NOT_real
  !! general array (1D_NOT_real) in
  if (c_associated(coeffs%data_ptr)) then
    call c_f_pointer(coeffs%data_ptr, f_coeffs_ptr, [coeffs%dims(1)])
    f_coeffs => f_coeffs_ptr
  else
    f_coeffs => null()
  endif
  value = super_poly(x, f_coeffs)

end subroutine
subroutine fortran_super_sobseq (x, ran_state) bind(c)

  use random_mod, only: random_state_struct
  type(array_descriptor_t), intent(in) :: x
  real(rp), pointer :: f_x(:)
  real(c_double), pointer :: f_x_ptr(:)
  type(c_ptr), value :: ran_state  ! 0D_NOT_type
  type(random_state_struct), pointer :: f_ran_state
  !! general array (1D_NOT_real) inout
  if (c_associated(x%data_ptr)) then
    call c_f_pointer(x%data_ptr, f_x_ptr, [x%dims(1)])
    f_x => f_x_ptr
  else
    f_x => null()
  endif
  nullify(f_ran_state)
  if (c_associated(ran_state))   call c_f_pointer(ran_state, f_ran_state)
  call super_sobseq(f_x, f_ran_state)

end subroutine
subroutine fortran_super_sort (arr) bind(c)

  type(array_descriptor_t), intent(in) :: arr
  integer, pointer :: f_arr(:)
  integer(c_int), pointer :: f_arr_ptr(:)
  !! general array (1D_NOT_integer) inout
  if (c_associated(arr%data_ptr)) then
    call c_f_pointer(arr%data_ptr, f_arr_ptr, [arr%dims(1)])
    f_arr => f_arr_ptr
  else
    f_arr => null()
  endif
  call super_sort(f_arr)

end subroutine
subroutine fortran_system_command (line, err_flag) bind(c)

  character(kind=c_char) :: line(*)
  character(len=4096), target :: f_line
  logical(c_bool) :: err_flag  ! 0D_NOT_logical
  logical :: f_err_flag
  call to_f_str(line, f_line)
  call system_command(f_line, f_err_flag)

  err_flag = f_err_flag
end subroutine
subroutine fortran_test_xgelbd () bind(c)

  call test_xgelbd()

end subroutine
subroutine fortran_to_str (num, max_signif, string) bind(c)

  real(c_double) :: num  ! 0D_NOT_real
  integer(c_int), optional :: max_signif  ! 0D_NOT_integer
  character(kind=c_char) :: string(*)
  character(len=4096), target :: f_string
  f_string = to_str(num, max_signif)

  call to_c_str(f_string, string)
end subroutine
subroutine fortran_tricubic_cmplx_eval (x_norm, y_norm, z_norm, tri_coef, df_dx, df_dy, df_dz, &
    f_val) bind(c)

  use cubic_interpolation_mod, only: tricubic_cmplx_coef_struct
  real(c_double) :: x_norm  ! 0D_NOT_real
  real(c_double) :: y_norm  ! 0D_NOT_real
  real(c_double) :: z_norm  ! 0D_NOT_real
  type(c_ptr), value :: tri_coef  ! 0D_NOT_type
  type(tricubic_cmplx_coef_struct), pointer :: f_tri_coef
  complex(c_double_complex) :: df_dx  ! 0D_NOT_complex
  complex(c_double_complex) :: df_dy  ! 0D_NOT_complex
  complex(c_double_complex) :: df_dz  ! 0D_NOT_complex
  complex(c_double_complex) :: f_val  ! 0D_NOT_complex
  call c_f_pointer(tri_coef, f_tri_coef)
  f_val = tricubic_cmplx_eval(x_norm, y_norm, z_norm, f_tri_coef, df_dx, df_dy, df_dz)

end subroutine
subroutine fortran_tricubic_eval (x_norm, y_norm, z_norm, tri_coef, df_dx, df_dy, df_dz, f_val) &
    bind(c)

  use cubic_interpolation_mod, only: tricubic_coef_struct
  real(c_double) :: x_norm  ! 0D_NOT_real
  real(c_double) :: y_norm  ! 0D_NOT_real
  real(c_double) :: z_norm  ! 0D_NOT_real
  type(c_ptr), value :: tri_coef  ! 0D_NOT_type
  type(tricubic_coef_struct), pointer :: f_tri_coef
  real(c_double) :: df_dx  ! 0D_NOT_real
  real(c_double) :: df_dy  ! 0D_NOT_real
  real(c_double) :: df_dz  ! 0D_NOT_real
  real(c_double) :: f_val  ! 0D_NOT_real
  call c_f_pointer(tri_coef, f_tri_coef)
  f_val = tricubic_eval(x_norm, y_norm, z_norm, f_tri_coef, df_dx, df_dy, df_dz)

end subroutine
subroutine fortran_tricubic_interpolation_cmplx_coefs (field_at_box, tri_coef) bind(c)

  use cubic_interpolation_mod, only: cmplx_field_at_3D_box_struct, tricubic_cmplx_coef_struct
  type(c_ptr), value :: field_at_box  ! 0D_NOT_type
  type(cmplx_field_at_3D_box_struct), pointer :: f_field_at_box
  type(c_ptr), value :: tri_coef  ! 0D_NOT_type
  type(tricubic_cmplx_coef_struct), pointer :: f_tri_coef
  call c_f_pointer(field_at_box, f_field_at_box)
  call c_f_pointer(tri_coef, f_tri_coef)
  call tricubic_interpolation_cmplx_coefs(f_field_at_box, f_tri_coef)

end subroutine
subroutine fortran_tricubic_interpolation_coefs (field_at_box, tri_coef) bind(c)

  use cubic_interpolation_mod, only: field_at_3D_box_struct, tricubic_coef_struct
  type(c_ptr), value :: field_at_box  ! 0D_NOT_type
  type(field_at_3D_box_struct), pointer :: f_field_at_box
  type(c_ptr), value :: tri_coef  ! 0D_NOT_type
  type(tricubic_coef_struct), pointer :: f_tri_coef
  call c_f_pointer(field_at_box, f_field_at_box)
  call c_f_pointer(tri_coef, f_tri_coef)
  call tricubic_interpolation_coefs(f_field_at_box, f_tri_coef)

end subroutine
subroutine fortran_type_this_file (filename) bind(c)

  character(kind=c_char) :: filename(*)
  character(len=4096), target :: f_filename
  call to_f_str(filename, f_filename)
  call type_this_file(f_filename)

end subroutine
subroutine fortran_upcase_string (string) bind(c)

  character(kind=c_char) :: string(*)
  character(len=4096), target :: f_string
  call to_f_str(string, f_string)
  call upcase_string(f_string)

end subroutine
subroutine fortran_value_of_all_ptr (a_ptr, value) bind(c)

  use sim_utils_struct, only: all_pointer_struct
  type(c_ptr), value :: a_ptr  ! 0D_NOT_type
  type(all_pointer_struct), pointer :: f_a_ptr
  real(c_double) :: value  ! 0D_NOT_real
  call c_f_pointer(a_ptr, f_a_ptr)
  value = value_of_all_ptr(f_a_ptr)

end subroutine
subroutine fortran_virtual_memory_usage (usage) bind(c)

  integer(c_int) :: usage  ! 0D_NOT_integer
  usage = virtual_memory_usage()

end subroutine
subroutine fortran_w_mat_to_axis_angle (w_mat, axis, angle) bind(c)

  type(array_descriptor_t), intent(in) :: w_mat
  real(rp) :: f_w_mat(3,3)
  real(c_double), pointer :: f_w_mat_ptr(:)
  type(array_descriptor_t), intent(in) :: axis
  real(rp) :: f_axis(3)
  real(c_double), pointer :: f_axis_ptr(:)
  real(c_double) :: angle  ! 0D_NOT_real
  !! general array (2D_NOT_real) in
  if (c_associated(w_mat%data_ptr)) then
    call c_f_pointer(w_mat%data_ptr, f_w_mat_ptr, [product(w_mat%dims(1:w_mat%rank))])
    call vec2mat(f_w_mat_ptr, f_w_mat)
  else
    f_w_mat_ptr => null()
  endif
  !! general array (1D_NOT_real) out
  if (c_associated(axis%data_ptr)) then
    call c_f_pointer(axis%data_ptr, f_axis_ptr, [axis%dims(1)])
    ! output-only
  else
    f_axis_ptr => null()
  endif
  call w_mat_to_axis_angle(f_w_mat, f_axis, angle)

  ! out: f_axis 1D_NOT_real
  if (c_associated(axis%data_ptr)) then
    call c_f_pointer(axis%data_ptr, f_axis_ptr, [axis%dims(1)])
    f_axis_ptr = f_axis(:)
  endif
end subroutine
subroutine fortran_w_mat_to_quat (w_mat, quat) bind(c)

  type(array_descriptor_t), intent(in) :: w_mat
  real(rp) :: f_w_mat(3,3)
  real(c_double), pointer :: f_w_mat_ptr(:)
  type(array_descriptor_t), intent(in) :: quat
  real(rp) :: f_quat(0:3)
  real(c_double), pointer :: f_quat_ptr(:)
  !! general array (2D_NOT_real) in
  if (c_associated(w_mat%data_ptr)) then
    call c_f_pointer(w_mat%data_ptr, f_w_mat_ptr, [product(w_mat%dims(1:w_mat%rank))])
    call vec2mat(f_w_mat_ptr, f_w_mat)
  else
    f_w_mat_ptr => null()
  endif
  !! general array (1D_NOT_real) out
  if (c_associated(quat%data_ptr)) then
    call c_f_pointer(quat%data_ptr, f_quat_ptr, [quat%dims(1)])
    ! output-only
  else
    f_quat_ptr => null()
  endif
  f_quat = w_mat_to_quat(f_w_mat)

  ! out: f_quat 1D_NOT_real
  if (c_associated(quat%data_ptr)) then
    call c_f_pointer(quat%data_ptr, f_quat_ptr, [quat%dims(1)])
    f_quat_ptr = f_quat(:)
  endif
end subroutine
subroutine fortran_word_len (wording, wlen) bind(c)

  character(kind=c_char) :: wording(*)
  character(len=4096), target :: f_wording
  integer(c_int) :: wlen  ! 0D_NOT_integer
  call to_f_str(wording, f_wording)
  wlen = word_len(f_wording)

end subroutine
subroutine fortran_word_read (in_str, delim_list, word, ix_word, delim, delim_found, out_str, &
    ignore_interior) bind(c)

  character(kind=c_char) :: in_str(*)
  character(len=4096), target :: f_in_str
  character(kind=c_char) :: delim_list(*)
  character(len=4096), target :: f_delim_list
  character(kind=c_char) :: word(*)
  character(len=4096), target :: f_word
  integer(c_int) :: ix_word  ! 0D_NOT_integer
  character(kind=c_char) :: delim(*)
  character(len=4096), target :: f_delim
  logical(c_bool) :: delim_found  ! 0D_NOT_logical
  logical :: f_delim_found
  character(kind=c_char) :: out_str(*)
  character(len=4096), target :: f_out_str
  logical(c_bool), optional :: ignore_interior  ! 0D_NOT_logical
  logical, target :: f_ignore_interior
  logical, pointer :: f_ignore_interior_ptr
  call to_f_str(in_str, f_in_str)
  call to_f_str(delim_list, f_delim_list)
  call to_f_str(word, f_word)
  call to_f_str(delim, f_delim)
  f_delim_found = delim_found
  call to_f_str(out_str, f_out_str)
  call opt_logical_in(ignore_interior, f_ignore_interior, f_ignore_interior_ptr)
  call word_read(f_in_str, f_delim_list, f_word, ix_word, f_delim, f_delim_found, f_out_str, &
      f_ignore_interior_ptr)

end subroutine
subroutine fortran_x0_radiation_length (species, x0) bind(c)

  integer(c_int) :: species  ! 0D_NOT_integer
  real(c_double) :: x0  ! 0D_NOT_real
  x0 = x0_radiation_length(species)

end subroutine
subroutine fortran_zig_table_init () bind(c)

  call zig_table_init()

end subroutine

end module cppbmad_sim_utils_routines
