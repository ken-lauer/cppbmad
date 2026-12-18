#include "bmad/generated/cppbmad_test_routines.hpp"

#include <complex>
#include <iostream>
#include <memory>
#include <optional>
#include <string>
#include <vector>

#include "bmad/generated/proxy.hpp"
#include "bmad/json.hpp"
#include "bmad/types.hpp"

using namespace Bmad;

using json = nlohmann::json;
CppBmadTest::TestArgOrder CppBmadTest::test_arg_order(
    int a,
    int c,
    std::optional<int> b_opt,
    std::optional<double> d_opt,
    std::optional<bool> e_opt
) {
  int b_opt_lvalue;
  auto *_b_opt{&b_opt_lvalue};
  if (b_opt.has_value()) {
    b_opt_lvalue = b_opt.value();
  } else {
    _b_opt = nullptr;
  }
  double d_opt_lvalue;
  auto *_d_opt{&d_opt_lvalue};
  if (d_opt.has_value()) {
    d_opt_lvalue = d_opt.value();
  } else {
    _d_opt = nullptr;
  }
  bool e_opt_lvalue;
  auto *_e_opt{&e_opt_lvalue};
  if (e_opt.has_value()) {
    e_opt_lvalue = e_opt.value();
  } else {
    _e_opt = nullptr;
  }
  int _total{};
  int _presence{};
  fortran_test_arg_order(/* int& */ a,
                         /* int* */ _b_opt,
                         /* int& */ c,
                         /* double* */ _d_opt,
                         /* bool* */ _e_opt,
                         /* int& */ _total,
                         /* int& */ _presence);
  return TestArgOrder{_total, _presence};
}
CppBmadTest::TestBunchStructArray CppBmadTest::test_bunch_struct_array(
    BunchStructArray1D arr_in,
    BunchStructArray1D arr_inout,
    std::optional<BunchStructArray1D> arr_in_opt,
    std::optional<BunchStructArray1D> arr_inout_opt
) {
  // arr_in: BunchStruct in (CppWrapperTypeArgumentArray)
  Bmad::array_descriptor_t _arr_in_desc;
  _arr_in_desc.rank = 1;
  _arr_in_desc.data_ptr = arr_in.data();
  _arr_in_desc.dims[0] = arr_in.size();
  _arr_in_desc.strides[0] = 1;
  // arr_inout: BunchStruct inout (CppWrapperTypeArgumentArray)
  Bmad::array_descriptor_t _arr_inout_desc;
  _arr_inout_desc.rank = 1;
  _arr_inout_desc.data_ptr = arr_inout.data();
  _arr_inout_desc.dims[0] = arr_inout.size();
  _arr_inout_desc.strides[0] = 1;
  // intent=out allocatable type array
  auto arr_out{BunchStructAlloc1D()};
  // opt_status: out NOT (CppWrapperGeneralArgumentArray) (['2'])
  Bmad::array_descriptor_t _opt_status_desc;
  _opt_status_desc.rank = 1;
  FixedArray1D<Int, 2> _opt_status;
  _opt_status_desc.data_ptr = _opt_status.data();
  _opt_status_desc.dims[0] = _opt_status.size();
  // arr_in_opt: BunchStruct in (CppWrapperTypeArgumentArray)
  Bmad::array_descriptor_t _arr_in_opt_desc;
  _arr_in_opt_desc.rank = 1;
  if (arr_in_opt) {
    _arr_in_opt_desc.data_ptr = arr_in_opt->data();
    _arr_in_opt_desc.dims[0] = arr_in_opt->size();
  } else {
    _arr_in_opt_desc.data_ptr = nullptr;
    _arr_in_opt_desc.dims[0] = 0;
  }
  _arr_in_opt_desc.strides[0] = 1;
  // arr_inout_opt: BunchStruct inout (CppWrapperTypeArgumentArray)
  Bmad::array_descriptor_t _arr_inout_opt_desc;
  _arr_inout_opt_desc.rank = 1;
  if (arr_inout_opt) {
    _arr_inout_opt_desc.data_ptr = arr_inout_opt->data();
    _arr_inout_opt_desc.dims[0] = arr_inout_opt->size();
  } else {
    _arr_inout_opt_desc.data_ptr = nullptr;
    _arr_inout_opt_desc.dims[0] = 0;
  }
  _arr_inout_opt_desc.strides[0] = 1;
  fortran_test_bunch_struct_array(/* Bmad::array_descriptor_t& */ _arr_in_desc,
                                  /* Bmad::array_descriptor_t& */ _arr_inout_desc,
                                  /* void* */ arr_out.get_fortran_ptr(),
                                  /* Bmad::array_descriptor_t& */ _opt_status_desc,
                                  /* Bmad::array_descriptor_t& */ _arr_in_opt_desc,
                                  /* Bmad::array_descriptor_t& */ _arr_inout_opt_desc);
  return TestBunchStructArray{std::move(arr_out), _opt_status};
}
CppBmadTest::TestBunchStructScalar CppBmadTest::test_bunch_struct_scalar(
    BunchStruct &val_in,
    BunchStruct &val_inout,
    optional_ref<BunchStruct> val_in_opt,
    optional_ref<BunchStruct> val_inout_opt
) {
  BunchStruct _val_out;
  // opt_status: out NOT (CppWrapperGeneralArgumentArray) (['2'])
  Bmad::array_descriptor_t _opt_status_desc;
  _opt_status_desc.rank = 1;
  FixedArray1D<Int, 2> _opt_status;
  _opt_status_desc.data_ptr = _opt_status.data();
  _opt_status_desc.dims[0] = _opt_status.size();
  auto *_val_in_opt =
      val_in_opt.has_value() ? val_in_opt->get().get_fortran_ptr() : nullptr; // input, optional
  auto *_val_inout_opt = val_inout_opt.has_value() ? val_inout_opt->get().get_fortran_ptr()
                                                   : nullptr; // input, optional
  fortran_test_bunch_struct_scalar(/* void* */ val_in.get_fortran_ptr(),
                                   /* void* */ val_inout.get_fortran_ptr(),
                                   /* void* */ _val_out.get_fortran_ptr(),
                                   /* Bmad::array_descriptor_t& */ _opt_status_desc,
                                   /* void* */ _val_in_opt,
                                   /* void* */ _val_inout_opt);
  return TestBunchStructScalar{std::move(_val_out), _opt_status};
}
CppBmadTest::TestCharacterArray CppBmadTest::test_character_array(
    CharacterAlloc1D &arr_in,
    CharacterAlloc1D &arr_inout,
    optional_ref<CharacterAlloc1D> arr_in_opt,
    optional_ref<CharacterAlloc1D> arr_inout_opt
) {
  // intent=in character array container
  // intent=inout character array container
  // intent=out character array container
  auto arr_out{CharacterAlloc1D()};
  // opt_status: out NOT (CppWrapperGeneralArgumentArray) (['2'])
  Bmad::array_descriptor_t _opt_status_desc;
  _opt_status_desc.rank = 1;
  FixedArray1D<Int, 2> _opt_status;
  _opt_status_desc.data_ptr = _opt_status.data();
  _opt_status_desc.dims[0] = _opt_status.size();
  // intent=in character array container
  auto *_arr_in_opt =
      arr_in_opt.has_value() ? arr_in_opt->get().get_fortran_ptr() : nullptr; // input, optional
  // intent=inout character array container
  auto *_arr_inout_opt = arr_inout_opt.has_value() ? arr_inout_opt->get().get_fortran_ptr()
                                                   : nullptr; // input, optional
  fortran_test_character_array(/* void* */ arr_in.get_fortran_ptr(),
                               /* void* */ arr_inout.get_fortran_ptr(),
                               /* void* */ arr_out.get_fortran_ptr(),
                               /* Bmad::array_descriptor_t& */ _opt_status_desc,
                               /* void* */ _arr_in_opt,
                               /* void* */ _arr_inout_opt);
  return TestCharacterArray{std::move(arr_out), _opt_status};
}
CppBmadTest::TestCharacterFixedArray CppBmadTest::test_character_fixed_array(
    FixedArray1D<string, 3> names,
    std::optional<FixedArray1D<string, 2>> names_opt
) {
  // String array: one char* per element
  std::vector<const char *> _names;
  for (const auto &s : names)
    _names.push_back(s.c_str());

  char _joined[4097];
  // opt_status: out NOT (CppWrapperGeneralArgumentArray) (['1'])
  Bmad::array_descriptor_t _opt_status_desc;
  _opt_status_desc.rank = 1;
  FixedArray1D<Int, 1> _opt_status;
  _opt_status_desc.data_ptr = _opt_status.data();
  _opt_status_desc.dims[0] = _opt_status.size();
  // Optional string array: one char* per element, none (=> nullptr) when absent
  std::vector<const char *> _names_opt;
  if (names_opt.has_value()) {
    for (const auto &s : *names_opt)
      _names_opt.push_back(s.c_str());
  }

  fortran_test_character_fixed_array(/* const char** */ _names.data(),
                                     /* const char* */ _joined,
                                     /* Bmad::array_descriptor_t& */ _opt_status_desc,
                                     /* const char** */ _names_opt.size() ? _names_opt.data()
                                                                          : nullptr);
  return TestCharacterFixedArray{_joined, _opt_status};
}
CppBmadTest::TestCharacterScalar CppBmadTest::test_character_scalar(
    std::string val_in,
    std::string &val_inout,
    std::optional<std::string> val_in_opt,
    optional_ref<std::string> val_inout_opt
) {
  auto _val_in = val_in.c_str();
  auto _val_inout = to_fortran_str_buf(val_inout);
  char _val_out[4097];
  // opt_status: out NOT (CppWrapperGeneralArgumentArray) (['2'])
  Bmad::array_descriptor_t _opt_status_desc;
  _opt_status_desc.rank = 1;
  FixedArray1D<Int, 2> _opt_status;
  _opt_status_desc.data_ptr = _opt_status.data();
  _opt_status_desc.dims[0] = _opt_status.size();
  const char *_val_in_opt = val_in_opt.has_value() ? val_in_opt->c_str() : nullptr;
  auto _val_inout_opt =
      val_inout_opt.has_value() ? to_fortran_str_buf(val_inout_opt->get()) : FortranStrBuf{};
  fortran_test_character_scalar(/* const char* */ _val_in,
                                /* const char* */ _val_inout.data(),
                                /* const char* */ _val_out,
                                /* Bmad::array_descriptor_t& */ _opt_status_desc,
                                /* const char* */ _val_in_opt,
                                /* const char* */ val_inout_opt.has_value() ? _val_inout_opt.data()
                                                                            : nullptr);
  val_inout = _val_inout.data();
  if (val_inout_opt.has_value())
    val_inout_opt->get() = _val_inout_opt.data();
  return TestCharacterScalar{_val_out, _opt_status};
}
CppBmadTest::TestComplexArray CppBmadTest::test_complex_array(
    FArray1D<Complex> &arr_in,
    FArray1D<Complex> &arr_inout,
    std::optional<FArray1D<Complex>> arr_in_opt,
    std::optional<FArray1D<Complex>> arr_inout_opt
) {
  // arr_in: in NOT (CppWrapperGeneralArgumentArray) ([':'])
  Bmad::array_descriptor_t _arr_in_desc;
  _arr_in_desc.rank = 1;
  _arr_in_desc.data_ptr = arr_in.data();
  _arr_in_desc.dims[0] = arr_in.size();
  // arr_inout: inout NOT (CppWrapperGeneralArgumentArray) ([':'])
  Bmad::array_descriptor_t _arr_inout_desc;
  _arr_inout_desc.rank = 1;
  _arr_inout_desc.data_ptr = arr_inout.data();
  _arr_inout_desc.dims[0] = arr_inout.size();
  // intent=out allocatable general array
  auto arr_out{ComplexAlloc1D()};
  // opt_status: out NOT (CppWrapperGeneralArgumentArray) (['2'])
  Bmad::array_descriptor_t _opt_status_desc;
  _opt_status_desc.rank = 1;
  FixedArray1D<Int, 2> _opt_status;
  _opt_status_desc.data_ptr = _opt_status.data();
  _opt_status_desc.dims[0] = _opt_status.size();
  // arr_in_opt: in NOT (CppWrapperGeneralArgumentArray) ([':'])
  Bmad::array_descriptor_t _arr_in_opt_desc;
  _arr_in_opt_desc.rank = 1;
  if (arr_in_opt.has_value()) {
    _arr_in_opt_desc.data_ptr = arr_in_opt->data();
    _arr_in_opt_desc.dims[0] = arr_in_opt->size();
  } else {
    _arr_in_opt_desc.data_ptr = nullptr;
    _arr_in_opt_desc.dims[0] = 0;
  }
  // arr_inout_opt: inout NOT (CppWrapperGeneralArgumentArray) ([':'])
  Bmad::array_descriptor_t _arr_inout_opt_desc;
  _arr_inout_opt_desc.rank = 1;
  if (arr_inout_opt.has_value()) {
    _arr_inout_opt_desc.data_ptr = arr_inout_opt->data();
    _arr_inout_opt_desc.dims[0] = arr_inout_opt->size();
  } else {
    _arr_inout_opt_desc.data_ptr = nullptr;
    _arr_inout_opt_desc.dims[0] = 0;
  }
  fortran_test_complex_array(/* Bmad::array_descriptor_t& */ _arr_in_desc,
                             /* Bmad::array_descriptor_t& */ _arr_inout_desc,
                             /* void* */ arr_out.get_fortran_ptr(),
                             /* Bmad::array_descriptor_t& */ _opt_status_desc,
                             /* Bmad::array_descriptor_t& */ _arr_in_opt_desc,
                             /* Bmad::array_descriptor_t& */ _arr_inout_opt_desc);
  return TestComplexArray{std::move(arr_out), _opt_status};
}
CppBmadTest::TestComplexScalar CppBmadTest::test_complex_scalar(
    std::complex<double> val_in,
    std::complex<double> &val_inout,
    std::optional<std::complex<double>> val_in_opt,
    optional_ref<std::complex<double>> val_inout_opt
) {
  std::complex<double> _val_out{};
  // opt_status: out NOT (CppWrapperGeneralArgumentArray) (['2'])
  Bmad::array_descriptor_t _opt_status_desc;
  _opt_status_desc.rank = 1;
  FixedArray1D<Int, 2> _opt_status;
  _opt_status_desc.data_ptr = _opt_status.data();
  _opt_status_desc.dims[0] = _opt_status.size();
  std::complex<double> val_in_opt_lvalue;
  auto *_val_in_opt{&val_in_opt_lvalue};
  if (val_in_opt.has_value()) {
    val_in_opt_lvalue = val_in_opt.value();
  } else {
    _val_in_opt = nullptr;
  }
  auto *_val_inout_opt =
      val_inout_opt.has_value() ? &val_inout_opt->get() : nullptr; // inout, optional
  fortran_test_complex_scalar(/* std::complex<double>& */ val_in,
                              /* std::complex<double>& */ val_inout,
                              /* std::complex<double>& */ _val_out,
                              /* Bmad::array_descriptor_t& */ _opt_status_desc,
                              /* std::complex<double>* */ _val_in_opt,
                              /* std::complex<double>* */ _val_inout_opt);
  return TestComplexScalar{_val_out, _opt_status};
}
int CppBmadTest::test_dirty_stack() {
  int _checksum{};
  fortran_test_dirty_stack(/* int& */ _checksum);
  return _checksum;
}
std::complex<double> CppBmadTest::test_fn_complex(std::complex<double> x) {
  std::complex<double> _y{};
  fortran_test_fn_complex(/* std::complex<double>& */ x, /* std::complex<double>& */ _y);
  return _y;
}
int CppBmadTest::test_fn_integer(int x) {
  int _y{};
  fortran_test_fn_integer(/* int& */ x, /* int& */ _y);
  return _y;
}
int64_t CppBmadTest::test_fn_integer8(int64_t x) {
  int64_t _y{};
  fortran_test_fn_integer8(/* int64_t& */ x, /* int64_t& */ _y);
  return _y;
}
bool CppBmadTest::test_fn_logical(bool x) {
  bool _y{};
  fortran_test_fn_logical(/* bool& */ x, /* bool& */ _y);
  return _y;
}
double CppBmadTest::test_fn_optional(double x, std::optional<double> scale) {
  double scale_lvalue;
  auto *_scale{&scale_lvalue};
  if (scale.has_value()) {
    scale_lvalue = scale.value();
  } else {
    _scale = nullptr;
  }
  double _y{};
  fortran_test_fn_optional(/* double& */ x, /* double* */ _scale, /* double& */ _y);
  return _y;
}
double CppBmadTest::test_fn_real(double x) {
  double _y{};
  fortran_test_fn_real(/* double& */ x, /* double& */ _y);
  return _y;
}
long double CppBmadTest::test_fn_real16(long double x) {
  long double _y{};
  fortran_test_fn_real16(/* long double& */ x, /* long double& */ _y);
  return _y;
}
CppBmadTest::TestInteger8Array CppBmadTest::test_integer8_array(
    FArray1D<Int8> &arr_in,
    FArray1D<Int8> &arr_inout,
    std::optional<FArray1D<Int8>> arr_in_opt,
    std::optional<FArray1D<Int8>> arr_inout_opt
) {
  // arr_in: in NOT (CppWrapperGeneralArgumentArray) ([':'])
  Bmad::array_descriptor_t _arr_in_desc;
  _arr_in_desc.rank = 1;
  _arr_in_desc.data_ptr = arr_in.data();
  _arr_in_desc.dims[0] = arr_in.size();
  // arr_inout: inout NOT (CppWrapperGeneralArgumentArray) ([':'])
  Bmad::array_descriptor_t _arr_inout_desc;
  _arr_inout_desc.rank = 1;
  _arr_inout_desc.data_ptr = arr_inout.data();
  _arr_inout_desc.dims[0] = arr_inout.size();
  // intent=out allocatable general array
  auto arr_out{Int8Alloc1D()};
  // opt_status: out NOT (CppWrapperGeneralArgumentArray) (['2'])
  Bmad::array_descriptor_t _opt_status_desc;
  _opt_status_desc.rank = 1;
  FixedArray1D<Int, 2> _opt_status;
  _opt_status_desc.data_ptr = _opt_status.data();
  _opt_status_desc.dims[0] = _opt_status.size();
  // arr_in_opt: in NOT (CppWrapperGeneralArgumentArray) ([':'])
  Bmad::array_descriptor_t _arr_in_opt_desc;
  _arr_in_opt_desc.rank = 1;
  if (arr_in_opt.has_value()) {
    _arr_in_opt_desc.data_ptr = arr_in_opt->data();
    _arr_in_opt_desc.dims[0] = arr_in_opt->size();
  } else {
    _arr_in_opt_desc.data_ptr = nullptr;
    _arr_in_opt_desc.dims[0] = 0;
  }
  // arr_inout_opt: inout NOT (CppWrapperGeneralArgumentArray) ([':'])
  Bmad::array_descriptor_t _arr_inout_opt_desc;
  _arr_inout_opt_desc.rank = 1;
  if (arr_inout_opt.has_value()) {
    _arr_inout_opt_desc.data_ptr = arr_inout_opt->data();
    _arr_inout_opt_desc.dims[0] = arr_inout_opt->size();
  } else {
    _arr_inout_opt_desc.data_ptr = nullptr;
    _arr_inout_opt_desc.dims[0] = 0;
  }
  fortran_test_integer8_array(/* Bmad::array_descriptor_t& */ _arr_in_desc,
                              /* Bmad::array_descriptor_t& */ _arr_inout_desc,
                              /* void* */ arr_out.get_fortran_ptr(),
                              /* Bmad::array_descriptor_t& */ _opt_status_desc,
                              /* Bmad::array_descriptor_t& */ _arr_in_opt_desc,
                              /* Bmad::array_descriptor_t& */ _arr_inout_opt_desc);
  return TestInteger8Array{std::move(arr_out), _opt_status};
}
CppBmadTest::TestInteger8Scalar CppBmadTest::test_integer8_scalar(
    int64_t val_in,
    int64_t &val_inout,
    std::optional<int64_t> val_in_opt,
    optional_ref<int64_t> val_inout_opt
) {
  int64_t _val_out{};
  // opt_status: out NOT (CppWrapperGeneralArgumentArray) (['2'])
  Bmad::array_descriptor_t _opt_status_desc;
  _opt_status_desc.rank = 1;
  FixedArray1D<Int, 2> _opt_status;
  _opt_status_desc.data_ptr = _opt_status.data();
  _opt_status_desc.dims[0] = _opt_status.size();
  int64_t val_in_opt_lvalue;
  auto *_val_in_opt{&val_in_opt_lvalue};
  if (val_in_opt.has_value()) {
    val_in_opt_lvalue = val_in_opt.value();
  } else {
    _val_in_opt = nullptr;
  }
  auto *_val_inout_opt =
      val_inout_opt.has_value() ? &val_inout_opt->get() : nullptr; // inout, optional
  fortran_test_integer8_scalar(/* int64_t& */ val_in,
                               /* int64_t& */ val_inout,
                               /* int64_t& */ _val_out,
                               /* Bmad::array_descriptor_t& */ _opt_status_desc,
                               /* int64_t* */ _val_in_opt,
                               /* int64_t* */ _val_inout_opt);
  return TestInteger8Scalar{_val_out, _opt_status};
}
CppBmadTest::TestIntegerArray CppBmadTest::test_integer_array(
    FArray1D<Int> &arr_in,
    FArray1D<Int> &arr_inout,
    std::optional<FArray1D<Int>> arr_in_opt,
    std::optional<FArray1D<Int>> arr_inout_opt
) {
  // arr_in: in NOT (CppWrapperGeneralArgumentArray) ([':'])
  Bmad::array_descriptor_t _arr_in_desc;
  _arr_in_desc.rank = 1;
  _arr_in_desc.data_ptr = arr_in.data();
  _arr_in_desc.dims[0] = arr_in.size();
  // arr_inout: inout NOT (CppWrapperGeneralArgumentArray) ([':'])
  Bmad::array_descriptor_t _arr_inout_desc;
  _arr_inout_desc.rank = 1;
  _arr_inout_desc.data_ptr = arr_inout.data();
  _arr_inout_desc.dims[0] = arr_inout.size();
  // intent=out allocatable general array
  auto arr_out{IntAlloc1D()};
  // opt_status: out NOT (CppWrapperGeneralArgumentArray) (['2'])
  Bmad::array_descriptor_t _opt_status_desc;
  _opt_status_desc.rank = 1;
  FixedArray1D<Int, 2> _opt_status;
  _opt_status_desc.data_ptr = _opt_status.data();
  _opt_status_desc.dims[0] = _opt_status.size();
  // arr_in_opt: in NOT (CppWrapperGeneralArgumentArray) ([':'])
  Bmad::array_descriptor_t _arr_in_opt_desc;
  _arr_in_opt_desc.rank = 1;
  if (arr_in_opt.has_value()) {
    _arr_in_opt_desc.data_ptr = arr_in_opt->data();
    _arr_in_opt_desc.dims[0] = arr_in_opt->size();
  } else {
    _arr_in_opt_desc.data_ptr = nullptr;
    _arr_in_opt_desc.dims[0] = 0;
  }
  // arr_inout_opt: inout NOT (CppWrapperGeneralArgumentArray) ([':'])
  Bmad::array_descriptor_t _arr_inout_opt_desc;
  _arr_inout_opt_desc.rank = 1;
  if (arr_inout_opt.has_value()) {
    _arr_inout_opt_desc.data_ptr = arr_inout_opt->data();
    _arr_inout_opt_desc.dims[0] = arr_inout_opt->size();
  } else {
    _arr_inout_opt_desc.data_ptr = nullptr;
    _arr_inout_opt_desc.dims[0] = 0;
  }
  fortran_test_integer_array(/* Bmad::array_descriptor_t& */ _arr_in_desc,
                             /* Bmad::array_descriptor_t& */ _arr_inout_desc,
                             /* void* */ arr_out.get_fortran_ptr(),
                             /* Bmad::array_descriptor_t& */ _opt_status_desc,
                             /* Bmad::array_descriptor_t& */ _arr_in_opt_desc,
                             /* Bmad::array_descriptor_t& */ _arr_inout_opt_desc);
  return TestIntegerArray{std::move(arr_out), _opt_status};
}
CppBmadTest::TestIntegerScalar CppBmadTest::test_integer_scalar(
    int val_in,
    int &val_inout,
    std::optional<int> val_in_opt,
    optional_ref<int> val_inout_opt
) {
  int _val_out{};
  // opt_status: out NOT (CppWrapperGeneralArgumentArray) (['2'])
  Bmad::array_descriptor_t _opt_status_desc;
  _opt_status_desc.rank = 1;
  FixedArray1D<Int, 2> _opt_status;
  _opt_status_desc.data_ptr = _opt_status.data();
  _opt_status_desc.dims[0] = _opt_status.size();
  int val_in_opt_lvalue;
  auto *_val_in_opt{&val_in_opt_lvalue};
  if (val_in_opt.has_value()) {
    val_in_opt_lvalue = val_in_opt.value();
  } else {
    _val_in_opt = nullptr;
  }
  auto *_val_inout_opt =
      val_inout_opt.has_value() ? &val_inout_opt->get() : nullptr; // inout, optional
  fortran_test_integer_scalar(/* int& */ val_in,
                              /* int& */ val_inout,
                              /* int& */ _val_out,
                              /* Bmad::array_descriptor_t& */ _opt_status_desc,
                              /* int* */ _val_in_opt,
                              /* int* */ _val_inout_opt);
  return TestIntegerScalar{_val_out, _opt_status};
}
FixedArray1D<Int, 6> CppBmadTest::test_kinds_inout(
    int &i4,
    int64_t &i8_,
    double &r_rp,
    double &r_dp,
    long double &r_qp,
    std::complex<double> &z_rp,
    bool &flag,
    optional_ref<int> i4_opt,
    optional_ref<int64_t> i8_opt,
    optional_ref<double> r_rp_opt,
    optional_ref<double> r_dp_opt,
    optional_ref<std::complex<double>> z_rp_opt,
    optional_ref<bool> flag_opt
) {
  // opt_status: out NOT (CppWrapperGeneralArgumentArray) (['6'])
  Bmad::array_descriptor_t _opt_status_desc;
  _opt_status_desc.rank = 1;
  FixedArray1D<Int, 6> _opt_status;
  _opt_status_desc.data_ptr = _opt_status.data();
  _opt_status_desc.dims[0] = _opt_status.size();
  auto *_i4_opt = i4_opt.has_value() ? &i4_opt->get() : nullptr; // inout, optional
  auto *_i8_opt = i8_opt.has_value() ? &i8_opt->get() : nullptr; // inout, optional
  auto *_r_rp_opt = r_rp_opt.has_value() ? &r_rp_opt->get() : nullptr; // inout, optional
  auto *_r_dp_opt = r_dp_opt.has_value() ? &r_dp_opt->get() : nullptr; // inout, optional
  auto *_z_rp_opt = z_rp_opt.has_value() ? &z_rp_opt->get() : nullptr; // inout, optional
  auto *_flag_opt = flag_opt.has_value() ? &flag_opt->get() : nullptr; // inout, optional
  fortran_test_kinds_inout(/* int& */ i4,
                           /* int64_t& */ i8_,
                           /* double& */ r_rp,
                           /* double& */ r_dp,
                           /* long double& */ r_qp,
                           /* std::complex<double>& */ z_rp,
                           /* bool& */ flag,
                           /* Bmad::array_descriptor_t& */ _opt_status_desc,
                           /* int* */ _i4_opt,
                           /* int64_t* */ _i8_opt,
                           /* double* */ _r_rp_opt,
                           /* double* */ _r_dp_opt,
                           /* std::complex<double>* */ _z_rp_opt,
                           /* bool* */ _flag_opt);
  return _opt_status;
}
CppBmadTest::TestLogicalArray CppBmadTest::test_logical_array(
    BoolAlloc1D &arr_in,
    BoolAlloc1D &arr_inout,
    optional_ref<BoolAlloc1D> arr_in_opt,
    optional_ref<BoolAlloc1D> arr_inout_opt
) {
  // intent=in allocatable general array
  // intent=inout allocatable general array
  // intent=out allocatable general array
  auto arr_out{BoolAlloc1D()};
  // opt_status: out NOT (CppWrapperGeneralArgumentArray) (['2'])
  Bmad::array_descriptor_t _opt_status_desc;
  _opt_status_desc.rank = 1;
  FixedArray1D<Int, 2> _opt_status;
  _opt_status_desc.data_ptr = _opt_status.data();
  _opt_status_desc.dims[0] = _opt_status.size();
  // intent=in allocatable general array
  auto *_arr_in_opt =
      arr_in_opt.has_value() ? arr_in_opt->get().get_fortran_ptr() : nullptr; // input, optional
  // intent=inout allocatable general array
  auto *_arr_inout_opt = arr_inout_opt.has_value() ? arr_inout_opt->get().get_fortran_ptr()
                                                   : nullptr; // input, optional
  fortran_test_logical_array(/* void* */ arr_in.get_fortran_ptr(),
                             /* void* */ arr_inout.get_fortran_ptr(),
                             /* void* */ arr_out.get_fortran_ptr(),
                             /* Bmad::array_descriptor_t& */ _opt_status_desc,
                             /* void* */ _arr_in_opt,
                             /* void* */ _arr_inout_opt);
  return TestLogicalArray{std::move(arr_out), _opt_status};
}
CppBmadTest::TestLogicalScalar CppBmadTest::test_logical_scalar(
    bool val_in,
    bool &val_inout,
    std::optional<bool> val_in_opt,
    optional_ref<bool> val_inout_opt
) {
  bool _val_out{};
  // opt_status: out NOT (CppWrapperGeneralArgumentArray) (['2'])
  Bmad::array_descriptor_t _opt_status_desc;
  _opt_status_desc.rank = 1;
  FixedArray1D<Int, 2> _opt_status;
  _opt_status_desc.data_ptr = _opt_status.data();
  _opt_status_desc.dims[0] = _opt_status.size();
  bool val_in_opt_lvalue;
  auto *_val_in_opt{&val_in_opt_lvalue};
  if (val_in_opt.has_value()) {
    val_in_opt_lvalue = val_in_opt.value();
  } else {
    _val_in_opt = nullptr;
  }
  auto *_val_inout_opt =
      val_inout_opt.has_value() ? &val_inout_opt->get() : nullptr; // inout, optional
  fortran_test_logical_scalar(/* bool& */ val_in,
                              /* bool& */ val_inout,
                              /* bool& */ _val_out,
                              /* Bmad::array_descriptor_t& */ _opt_status_desc,
                              /* bool* */ _val_in_opt,
                              /* bool* */ _val_inout_opt);
  return TestLogicalScalar{_val_out, _opt_status};
}
CppBmadTest::TestOutOpt CppBmadTest::test_out_opt() {
  // opt_status: out NOT (CppWrapperGeneralArgumentArray) (['4'])
  Bmad::array_descriptor_t _opt_status_desc;
  _opt_status_desc.rank = 1;
  FixedArray1D<Int, 4> _opt_status;
  _opt_status_desc.data_ptr = _opt_status.data();
  _opt_status_desc.dims[0] = _opt_status.size();
  int _i_out{};
  double _r_out{};
  bool _l_out{};
  char _s_out[4097];
  fortran_test_out_opt(/* Bmad::array_descriptor_t& */ _opt_status_desc,
                       /* int& */ _i_out,
                       /* double& */ _r_out,
                       /* bool& */ _l_out,
                       /* const char* */ _s_out);
  return TestOutOpt{_opt_status, _i_out, _r_out, _l_out, _s_out};
}
CppBmadTest::TestReal16Scalar CppBmadTest::test_real16_scalar(
    long double val_in,
    long double &val_inout,
    std::optional<long double> val_in_opt,
    optional_ref<long double> val_inout_opt
) {
  long double _val_out{};
  // opt_status: out NOT (CppWrapperGeneralArgumentArray) (['2'])
  Bmad::array_descriptor_t _opt_status_desc;
  _opt_status_desc.rank = 1;
  FixedArray1D<Int, 2> _opt_status;
  _opt_status_desc.data_ptr = _opt_status.data();
  _opt_status_desc.dims[0] = _opt_status.size();
  long double val_in_opt_lvalue;
  auto *_val_in_opt{&val_in_opt_lvalue};
  if (val_in_opt.has_value()) {
    val_in_opt_lvalue = val_in_opt.value();
  } else {
    _val_in_opt = nullptr;
  }
  auto *_val_inout_opt =
      val_inout_opt.has_value() ? &val_inout_opt->get() : nullptr; // inout, optional
  fortran_test_real16_scalar(/* long double& */ val_in,
                             /* long double& */ val_inout,
                             /* long double& */ _val_out,
                             /* Bmad::array_descriptor_t& */ _opt_status_desc,
                             /* long double* */ _val_in_opt,
                             /* long double* */ _val_inout_opt);
  return TestReal16Scalar{_val_out, _opt_status};
}
CppBmadTest::TestRealArray CppBmadTest::test_real_array(
    FArray1D<Real> &arr_in,
    FArray1D<Real> &arr_inout,
    std::optional<FArray1D<Real>> arr_in_opt,
    std::optional<FArray1D<Real>> arr_inout_opt
) {
  // arr_in: in NOT (CppWrapperGeneralArgumentArray) ([':'])
  Bmad::array_descriptor_t _arr_in_desc;
  _arr_in_desc.rank = 1;
  _arr_in_desc.data_ptr = arr_in.data();
  _arr_in_desc.dims[0] = arr_in.size();
  // arr_inout: inout NOT (CppWrapperGeneralArgumentArray) ([':'])
  Bmad::array_descriptor_t _arr_inout_desc;
  _arr_inout_desc.rank = 1;
  _arr_inout_desc.data_ptr = arr_inout.data();
  _arr_inout_desc.dims[0] = arr_inout.size();
  // intent=out allocatable general array
  auto arr_out{RealAlloc1D()};
  // opt_status: out NOT (CppWrapperGeneralArgumentArray) (['2'])
  Bmad::array_descriptor_t _opt_status_desc;
  _opt_status_desc.rank = 1;
  FixedArray1D<Int, 2> _opt_status;
  _opt_status_desc.data_ptr = _opt_status.data();
  _opt_status_desc.dims[0] = _opt_status.size();
  // arr_in_opt: in NOT (CppWrapperGeneralArgumentArray) ([':'])
  Bmad::array_descriptor_t _arr_in_opt_desc;
  _arr_in_opt_desc.rank = 1;
  if (arr_in_opt.has_value()) {
    _arr_in_opt_desc.data_ptr = arr_in_opt->data();
    _arr_in_opt_desc.dims[0] = arr_in_opt->size();
  } else {
    _arr_in_opt_desc.data_ptr = nullptr;
    _arr_in_opt_desc.dims[0] = 0;
  }
  // arr_inout_opt: inout NOT (CppWrapperGeneralArgumentArray) ([':'])
  Bmad::array_descriptor_t _arr_inout_opt_desc;
  _arr_inout_opt_desc.rank = 1;
  if (arr_inout_opt.has_value()) {
    _arr_inout_opt_desc.data_ptr = arr_inout_opt->data();
    _arr_inout_opt_desc.dims[0] = arr_inout_opt->size();
  } else {
    _arr_inout_opt_desc.data_ptr = nullptr;
    _arr_inout_opt_desc.dims[0] = 0;
  }
  fortran_test_real_array(/* Bmad::array_descriptor_t& */ _arr_in_desc,
                          /* Bmad::array_descriptor_t& */ _arr_inout_desc,
                          /* void* */ arr_out.get_fortran_ptr(),
                          /* Bmad::array_descriptor_t& */ _opt_status_desc,
                          /* Bmad::array_descriptor_t& */ _arr_in_opt_desc,
                          /* Bmad::array_descriptor_t& */ _arr_inout_opt_desc);
  return TestRealArray{std::move(arr_out), _opt_status};
}
CppBmadTest::TestRealScalar CppBmadTest::test_real_scalar(
    double val_in,
    double &val_inout,
    std::optional<double> val_in_opt,
    optional_ref<double> val_inout_opt
) {
  double _val_out{};
  // opt_status: out NOT (CppWrapperGeneralArgumentArray) (['2'])
  Bmad::array_descriptor_t _opt_status_desc;
  _opt_status_desc.rank = 1;
  FixedArray1D<Int, 2> _opt_status;
  _opt_status_desc.data_ptr = _opt_status.data();
  _opt_status_desc.dims[0] = _opt_status.size();
  double val_in_opt_lvalue;
  auto *_val_in_opt{&val_in_opt_lvalue};
  if (val_in_opt.has_value()) {
    val_in_opt_lvalue = val_in_opt.value();
  } else {
    _val_in_opt = nullptr;
  }
  auto *_val_inout_opt =
      val_inout_opt.has_value() ? &val_inout_opt->get() : nullptr; // inout, optional
  fortran_test_real_scalar(/* double& */ val_in,
                           /* double& */ val_inout,
                           /* double& */ _val_out,
                           /* Bmad::array_descriptor_t& */ _opt_status_desc,
                           /* double* */ _val_in_opt,
                           /* double* */ _val_inout_opt);
  return TestRealScalar{_val_out, _opt_status};
}
int CppBmadTest::test_unset_out(bool set) {
  int _val_out{};
  fortran_test_unset_out(/* bool& */ set, /* int& */ _val_out);
  return _val_out;
}