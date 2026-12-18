#pragma once

#include <functional>

#include "bmad/convert.h"
#include "bmad/generated/enums.hpp"
#include "bmad/generated/proxy.hpp"
#include "bmad/types.hpp"

using namespace Bmad;

namespace CppBmadTest {
extern "C" void fortran_test_arg_order(
    int &a /* 0D_NOT_integer in */,
    int *b_opt /* 0D_NOT_integer in */,
    int &c /* 0D_NOT_integer in */,
    double *d_opt /* 0D_NOT_real in */,
    bool *e_opt /* 0D_NOT_logical in */,
    int &total /* 0D_NOT_integer out */,
    int &presence /* 0D_NOT_integer out */
);
struct TestArgOrder {
  int total;
  int presence;
};
CppBmadTest::TestArgOrder test_arg_order(
    int a,
    int c,
    std::optional<int> b_opt = std::nullopt,
    std::optional<double> d_opt = std::nullopt,
    std::optional<bool> e_opt = std::nullopt
);
extern "C" void fortran_test_bunch_struct_array(
    Bmad::array_descriptor_t &arr_in /* 1D_NOT_type in */,
    Bmad::array_descriptor_t &arr_inout /* 1D_NOT_type inout */,
    void *arr_out /* 1D_ALLOC_type out */,
    Bmad::array_descriptor_t &opt_status /* 1D_NOT_integer out */,
    Bmad::array_descriptor_t &arr_in_opt /* 1D_NOT_type in */,
    Bmad::array_descriptor_t &arr_inout_opt /* 1D_NOT_type inout */
);
struct TestBunchStructArray {
  BunchStructAlloc1D arr_out;
  FixedArray1D<Int, 2> opt_status;
};
CppBmadTest::TestBunchStructArray test_bunch_struct_array(
    BunchStructArray1D arr_in,
    BunchStructArray1D arr_inout,
    std::optional<BunchStructArray1D> arr_in_opt = std::nullopt,
    std::optional<BunchStructArray1D> arr_inout_opt = std::nullopt
);
extern "C" void fortran_test_bunch_struct_scalar(
    void *val_in /* 0D_NOT_type in */,
    void *val_inout /* 0D_NOT_type inout */,
    void *val_out /* 0D_NOT_type out */,
    Bmad::array_descriptor_t &opt_status /* 1D_NOT_integer out */,
    void *val_in_opt /* 0D_NOT_type in */,
    void *val_inout_opt /* 0D_NOT_type inout */
);
struct TestBunchStructScalar {
  BunchStruct val_out;
  FixedArray1D<Int, 2> opt_status;
};
CppBmadTest::TestBunchStructScalar test_bunch_struct_scalar(
    BunchStruct &val_in,
    BunchStruct &val_inout,
    optional_ref<BunchStruct> val_in_opt = std::nullopt,
    optional_ref<BunchStruct> val_inout_opt = std::nullopt
);
extern "C" void fortran_test_character_array(
    void *arr_in /* 1D_NOT_character in */,
    void *arr_inout /* 1D_NOT_character inout */,
    void *arr_out /* 1D_ALLOC_character out */,
    Bmad::array_descriptor_t &opt_status /* 1D_NOT_integer out */,
    void *arr_in_opt /* 1D_NOT_character in */,
    void *arr_inout_opt /* 1D_NOT_character inout */
);
struct TestCharacterArray {
  CharacterAlloc1D arr_out;
  FixedArray1D<Int, 2> opt_status;
};
CppBmadTest::TestCharacterArray test_character_array(
    CharacterAlloc1D &arr_in,
    CharacterAlloc1D &arr_inout,
    optional_ref<CharacterAlloc1D> arr_in_opt = std::nullopt,
    optional_ref<CharacterAlloc1D> arr_inout_opt = std::nullopt
);
extern "C" void fortran_test_character_fixed_array(
    const char **names /* 1D_NOT_character in */,
    const char *joined /* 0D_NOT_character out */,
    Bmad::array_descriptor_t &opt_status /* 1D_NOT_integer out */,
    const char **names_opt /* 1D_NOT_character in */
);
struct TestCharacterFixedArray {
  std::string joined;
  FixedArray1D<Int, 1> opt_status;
};
CppBmadTest::TestCharacterFixedArray test_character_fixed_array(
    FixedArray1D<string, 3> names,
    std::optional<FixedArray1D<string, 2>> names_opt = std::nullopt
);
extern "C" void fortran_test_character_scalar(
    const char *val_in /* 0D_NOT_character in */,
    const char *val_inout /* 0D_NOT_character inout */,
    const char *val_out /* 0D_NOT_character out */,
    Bmad::array_descriptor_t &opt_status /* 1D_NOT_integer out */,
    const char *val_in_opt /* 0D_NOT_character in */,
    const char *val_inout_opt /* 0D_NOT_character inout */
);
struct TestCharacterScalar {
  std::string val_out;
  FixedArray1D<Int, 2> opt_status;
};
CppBmadTest::TestCharacterScalar test_character_scalar(
    std::string val_in,
    std::string &val_inout,
    std::optional<std::string> val_in_opt = std::nullopt,
    optional_ref<std::string> val_inout_opt = std::nullopt
);
extern "C" void fortran_test_complex_array(
    Bmad::array_descriptor_t &arr_in /* 1D_NOT_complex in */,
    Bmad::array_descriptor_t &arr_inout /* 1D_NOT_complex inout */,
    void *arr_out /* 1D_ALLOC_complex out */,
    Bmad::array_descriptor_t &opt_status /* 1D_NOT_integer out */,
    Bmad::array_descriptor_t &arr_in_opt /* 1D_NOT_complex in */,
    Bmad::array_descriptor_t &arr_inout_opt /* 1D_NOT_complex inout */
);
struct TestComplexArray {
  ComplexAlloc1D arr_out;
  FixedArray1D<Int, 2> opt_status;
};
CppBmadTest::TestComplexArray test_complex_array(
    FArray1D<Complex> &arr_in,
    FArray1D<Complex> &arr_inout,
    std::optional<FArray1D<Complex>> arr_in_opt = std::nullopt,
    std::optional<FArray1D<Complex>> arr_inout_opt = std::nullopt
);
extern "C" void fortran_test_complex_scalar(
    std::complex<double> &val_in /* 0D_NOT_complex in */,
    std::complex<double> &val_inout /* 0D_NOT_complex inout */,
    std::complex<double> &val_out /* 0D_NOT_complex out */,
    Bmad::array_descriptor_t &opt_status /* 1D_NOT_integer out */,
    std::complex<double> *val_in_opt /* 0D_NOT_complex in */,
    std::complex<double> *val_inout_opt /* 0D_NOT_complex inout */
);
struct TestComplexScalar {
  std::complex<double> val_out;
  FixedArray1D<Int, 2> opt_status;
};
CppBmadTest::TestComplexScalar test_complex_scalar(
    std::complex<double> val_in,
    std::complex<double> &val_inout,
    std::optional<std::complex<double>> val_in_opt = std::nullopt,
    optional_ref<std::complex<double>> val_inout_opt = std::nullopt
);
extern "C" void fortran_test_dirty_stack(int &checksum /* 0D_NOT_integer out */);
int test_dirty_stack();
extern "C" void fortran_test_fn_complex(
    std::complex<double> &x /* 0D_NOT_complex in */,
    std::complex<double> &y /* 0D_NOT_complex out */
);
std::complex<double> test_fn_complex(std::complex<double> x);
extern "C" void
fortran_test_fn_integer(int &x /* 0D_NOT_integer in */, int &y /* 0D_NOT_integer out */);
int test_fn_integer(int x);
extern "C" void
fortran_test_fn_integer8(int64_t &x /* 0D_NOT_integer8 in */, int64_t &y /* 0D_NOT_integer8 out */);
int64_t test_fn_integer8(int64_t x);
extern "C" void
fortran_test_fn_logical(bool &x /* 0D_NOT_logical in */, bool &y /* 0D_NOT_logical out */);
bool test_fn_logical(bool x);
extern "C" void fortran_test_fn_optional(
    double &x /* 0D_NOT_real in */,
    double *scale /* 0D_NOT_real in */,
    double &y /* 0D_NOT_real out */
);
double test_fn_optional(double x, std::optional<double> scale = std::nullopt);
extern "C" void
fortran_test_fn_real(double &x /* 0D_NOT_real in */, double &y /* 0D_NOT_real out */);
double test_fn_real(double x);
extern "C" void fortran_test_fn_real16(
    long double &x /* 0D_NOT_real16 in */,
    long double &y /* 0D_NOT_real16 out */
);
long double test_fn_real16(long double x);
extern "C" void fortran_test_integer8_array(
    Bmad::array_descriptor_t &arr_in /* 1D_NOT_integer8 in */,
    Bmad::array_descriptor_t &arr_inout /* 1D_NOT_integer8 inout */,
    void *arr_out /* 1D_ALLOC_integer8 out */,
    Bmad::array_descriptor_t &opt_status /* 1D_NOT_integer out */,
    Bmad::array_descriptor_t &arr_in_opt /* 1D_NOT_integer8 in */,
    Bmad::array_descriptor_t &arr_inout_opt /* 1D_NOT_integer8 inout */
);
struct TestInteger8Array {
  Int8Alloc1D arr_out;
  FixedArray1D<Int, 2> opt_status;
};
CppBmadTest::TestInteger8Array test_integer8_array(
    FArray1D<Int8> &arr_in,
    FArray1D<Int8> &arr_inout,
    std::optional<FArray1D<Int8>> arr_in_opt = std::nullopt,
    std::optional<FArray1D<Int8>> arr_inout_opt = std::nullopt
);
extern "C" void fortran_test_integer8_scalar(
    int64_t &val_in /* 0D_NOT_integer8 in */,
    int64_t &val_inout /* 0D_NOT_integer8 inout */,
    int64_t &val_out /* 0D_NOT_integer8 out */,
    Bmad::array_descriptor_t &opt_status /* 1D_NOT_integer out */,
    int64_t *val_in_opt /* 0D_NOT_integer8 in */,
    int64_t *val_inout_opt /* 0D_NOT_integer8 inout */
);
struct TestInteger8Scalar {
  int64_t val_out;
  FixedArray1D<Int, 2> opt_status;
};
CppBmadTest::TestInteger8Scalar test_integer8_scalar(
    int64_t val_in,
    int64_t &val_inout,
    std::optional<int64_t> val_in_opt = std::nullopt,
    optional_ref<int64_t> val_inout_opt = std::nullopt
);
extern "C" void fortran_test_integer_array(
    Bmad::array_descriptor_t &arr_in /* 1D_NOT_integer in */,
    Bmad::array_descriptor_t &arr_inout /* 1D_NOT_integer inout */,
    void *arr_out /* 1D_ALLOC_integer out */,
    Bmad::array_descriptor_t &opt_status /* 1D_NOT_integer out */,
    Bmad::array_descriptor_t &arr_in_opt /* 1D_NOT_integer in */,
    Bmad::array_descriptor_t &arr_inout_opt /* 1D_NOT_integer inout */
);
struct TestIntegerArray {
  IntAlloc1D arr_out;
  FixedArray1D<Int, 2> opt_status;
};
CppBmadTest::TestIntegerArray test_integer_array(
    FArray1D<Int> &arr_in,
    FArray1D<Int> &arr_inout,
    std::optional<FArray1D<Int>> arr_in_opt = std::nullopt,
    std::optional<FArray1D<Int>> arr_inout_opt = std::nullopt
);
extern "C" void fortran_test_integer_scalar(
    int &val_in /* 0D_NOT_integer in */,
    int &val_inout /* 0D_NOT_integer inout */,
    int &val_out /* 0D_NOT_integer out */,
    Bmad::array_descriptor_t &opt_status /* 1D_NOT_integer out */,
    int *val_in_opt /* 0D_NOT_integer in */,
    int *val_inout_opt /* 0D_NOT_integer inout */
);
struct TestIntegerScalar {
  int val_out;
  FixedArray1D<Int, 2> opt_status;
};
CppBmadTest::TestIntegerScalar test_integer_scalar(
    int val_in,
    int &val_inout,
    std::optional<int> val_in_opt = std::nullopt,
    optional_ref<int> val_inout_opt = std::nullopt
);
extern "C" void fortran_test_kinds_inout(
    int &i4 /* 0D_NOT_integer inout */,
    int64_t &i8_ /* 0D_NOT_integer8 inout */,
    double &r_rp /* 0D_NOT_real inout */,
    double &r_dp /* 0D_NOT_real inout */,
    long double &r_qp /* 0D_NOT_real16 inout */,
    std::complex<double> &z_rp /* 0D_NOT_complex inout */,
    bool &flag /* 0D_NOT_logical inout */,
    Bmad::array_descriptor_t &opt_status /* 1D_NOT_integer out */,
    int *i4_opt /* 0D_NOT_integer inout */,
    int64_t *i8_opt /* 0D_NOT_integer8 inout */,
    double *r_rp_opt /* 0D_NOT_real inout */,
    double *r_dp_opt /* 0D_NOT_real inout */,
    std::complex<double> *z_rp_opt /* 0D_NOT_complex inout */,
    bool *flag_opt /* 0D_NOT_logical inout */
);
FixedArray1D<Int, 6> test_kinds_inout(
    int &i4,
    int64_t &i8_,
    double &r_rp,
    double &r_dp,
    long double &r_qp,
    std::complex<double> &z_rp,
    bool &flag,
    optional_ref<int> i4_opt = std::nullopt,
    optional_ref<int64_t> i8_opt = std::nullopt,
    optional_ref<double> r_rp_opt = std::nullopt,
    optional_ref<double> r_dp_opt = std::nullopt,
    optional_ref<std::complex<double>> z_rp_opt = std::nullopt,
    optional_ref<bool> flag_opt = std::nullopt
);
extern "C" void fortran_test_logical_array(
    void *arr_in /* 1D_ALLOC_logical in */,
    void *arr_inout /* 1D_ALLOC_logical inout */,
    void *arr_out /* 1D_ALLOC_logical out */,
    Bmad::array_descriptor_t &opt_status /* 1D_NOT_integer out */,
    void *arr_in_opt /* 1D_ALLOC_logical in */,
    void *arr_inout_opt /* 1D_ALLOC_logical inout */
);
struct TestLogicalArray {
  BoolAlloc1D arr_out;
  FixedArray1D<Int, 2> opt_status;
};
CppBmadTest::TestLogicalArray test_logical_array(
    BoolAlloc1D &arr_in,
    BoolAlloc1D &arr_inout,
    optional_ref<BoolAlloc1D> arr_in_opt = std::nullopt,
    optional_ref<BoolAlloc1D> arr_inout_opt = std::nullopt
);
extern "C" void fortran_test_logical_scalar(
    bool &val_in /* 0D_NOT_logical in */,
    bool &val_inout /* 0D_NOT_logical inout */,
    bool &val_out /* 0D_NOT_logical out */,
    Bmad::array_descriptor_t &opt_status /* 1D_NOT_integer out */,
    bool *val_in_opt /* 0D_NOT_logical in */,
    bool *val_inout_opt /* 0D_NOT_logical inout */
);
struct TestLogicalScalar {
  bool val_out;
  FixedArray1D<Int, 2> opt_status;
};
CppBmadTest::TestLogicalScalar test_logical_scalar(
    bool val_in,
    bool &val_inout,
    std::optional<bool> val_in_opt = std::nullopt,
    optional_ref<bool> val_inout_opt = std::nullopt
);
extern "C" void fortran_test_out_opt(
    Bmad::array_descriptor_t &opt_status /* 1D_NOT_integer out */,
    int &i_out /* 0D_NOT_integer out */,
    double &r_out /* 0D_NOT_real out */,
    bool &l_out /* 0D_NOT_logical out */,
    const char *s_out /* 0D_NOT_character out */
);
struct TestOutOpt {
  FixedArray1D<Int, 4> opt_status;
  int i_out;
  double r_out;
  bool l_out;
  std::string s_out;
};
CppBmadTest::TestOutOpt test_out_opt();
extern "C" void fortran_test_real16_scalar(
    long double &val_in /* 0D_NOT_real16 in */,
    long double &val_inout /* 0D_NOT_real16 inout */,
    long double &val_out /* 0D_NOT_real16 out */,
    Bmad::array_descriptor_t &opt_status /* 1D_NOT_integer out */,
    long double *val_in_opt /* 0D_NOT_real16 in */,
    long double *val_inout_opt /* 0D_NOT_real16 inout */
);
struct TestReal16Scalar {
  long double val_out;
  FixedArray1D<Int, 2> opt_status;
};
CppBmadTest::TestReal16Scalar test_real16_scalar(
    long double val_in,
    long double &val_inout,
    std::optional<long double> val_in_opt = std::nullopt,
    optional_ref<long double> val_inout_opt = std::nullopt
);
extern "C" void fortran_test_real_array(
    Bmad::array_descriptor_t &arr_in /* 1D_NOT_real in */,
    Bmad::array_descriptor_t &arr_inout /* 1D_NOT_real inout */,
    void *arr_out /* 1D_ALLOC_real out */,
    Bmad::array_descriptor_t &opt_status /* 1D_NOT_integer out */,
    Bmad::array_descriptor_t &arr_in_opt /* 1D_NOT_real in */,
    Bmad::array_descriptor_t &arr_inout_opt /* 1D_NOT_real inout */
);
struct TestRealArray {
  RealAlloc1D arr_out;
  FixedArray1D<Int, 2> opt_status;
};
CppBmadTest::TestRealArray test_real_array(
    FArray1D<Real> &arr_in,
    FArray1D<Real> &arr_inout,
    std::optional<FArray1D<Real>> arr_in_opt = std::nullopt,
    std::optional<FArray1D<Real>> arr_inout_opt = std::nullopt
);
extern "C" void fortran_test_real_scalar(
    double &val_in /* 0D_NOT_real in */,
    double &val_inout /* 0D_NOT_real inout */,
    double &val_out /* 0D_NOT_real out */,
    Bmad::array_descriptor_t &opt_status /* 1D_NOT_integer out */,
    double *val_in_opt /* 0D_NOT_real in */,
    double *val_inout_opt /* 0D_NOT_real inout */
);
struct TestRealScalar {
  double val_out;
  FixedArray1D<Int, 2> opt_status;
};
CppBmadTest::TestRealScalar test_real_scalar(
    double val_in,
    double &val_inout,
    std::optional<double> val_in_opt = std::nullopt,
    optional_ref<double> val_inout_opt = std::nullopt
);
extern "C" void
fortran_test_unset_out(bool &set /* 0D_NOT_logical in */, int &val_out /* 0D_NOT_integer out */);
int test_unset_out(bool set);
} // namespace CppBmadTest
