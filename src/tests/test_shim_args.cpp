// Argument-passing coverage for the generated routine shims.
//
// Every call is preceded by dirty_stack() so that shim locals or pointers left
// undefined pick up garbage rather than zeros: an undefined pointer passed to an
// optional dummy would then show up as "present" in opt_status.

#include <complex>
#include <optional>
#include <string>

#include "bmad/generated/cppbmad_test_routines.hpp"
#include "bmad/generated/proxy.hpp"
#include "doctest.h"

using namespace CppBmadTest;
using cdouble = std::complex<double>;

namespace {

void dirty_stack() { CHECK(test_dirty_stack() < 0); }

struct Presence {
  bool in_opt;
  bool inout_opt;
};

constexpr Presence kPresence[] = {{false, false}, {true, false}, {false, true}, {true, true}};

template <typename Result>
void check_status(const Result &res, const Presence &p) {
  CHECK(res.opt_status[0] == (p.in_opt ? 1 : 0));
  CHECK(res.opt_status[1] == (p.inout_opt ? 1 : 0));
}

} // namespace

TEST_CASE("integer scalar: in/inout/out and optionals") {
  for (const auto &p : kPresence) {
    CAPTURE(p.in_opt);
    CAPTURE(p.inout_opt);
    int inout = 20;
    int inout_opt = 50;
    dirty_stack();
    auto res = test_integer_scalar(
        10,
        inout,
        p.in_opt ? std::optional<int>(5) : std::nullopt,
        p.inout_opt ? optional_ref<int>(inout_opt) : std::nullopt
    );
    CHECK(res.val_out == (p.in_opt ? 15 : 10));
    CHECK(inout == 21);
    CHECK(inout_opt == (p.inout_opt ? 51 : 50));
    check_status(res, p);
  }
}

TEST_CASE("integer8 scalar: values beyond 32 bits") {
  constexpr int64_t big = int64_t{1} << 40;
  for (const auto &p : kPresence) {
    CAPTURE(p.in_opt);
    CAPTURE(p.inout_opt);
    int64_t inout = big;
    int64_t inout_opt = -big;
    dirty_stack();
    auto res = test_integer8_scalar(
        big,
        inout,
        p.in_opt ? std::optional<int64_t>(big) : std::nullopt,
        p.inout_opt ? optional_ref<int64_t>(inout_opt) : std::nullopt
    );
    CHECK(res.val_out == (p.in_opt ? 2 * big : big));
    CHECK(inout == big + 1);
    CHECK(inout_opt == (p.inout_opt ? -big + 1 : -big));
    check_status(res, p);
  }
}

TEST_CASE("real scalar") {
  for (const auto &p : kPresence) {
    CAPTURE(p.in_opt);
    CAPTURE(p.inout_opt);
    double inout = 2.5;
    double inout_opt = -1.25;
    dirty_stack();
    auto res = test_real_scalar(
        1.5,
        inout,
        p.in_opt ? std::optional<double>(0.25) : std::nullopt,
        p.inout_opt ? optional_ref<double>(inout_opt) : std::nullopt
    );
    CHECK(res.val_out == (p.in_opt ? 1.75 : 1.5));
    CHECK(inout == 3.5);
    CHECK(inout_opt == (p.inout_opt ? -0.25 : -1.25));
    check_status(res, p);
  }
}

TEST_CASE("real16 scalar") {
  for (const auto &p : kPresence) {
    CAPTURE(p.in_opt);
    CAPTURE(p.inout_opt);
    long double inout = 2.5L;
    long double inout_opt = -1.25L;
    dirty_stack();
    auto res = test_real16_scalar(
        1.5L,
        inout,
        p.in_opt ? std::optional<long double>(0.25L) : std::nullopt,
        p.inout_opt ? optional_ref<long double>(inout_opt) : std::nullopt
    );
    CHECK(res.val_out == (p.in_opt ? 1.75L : 1.5L));
    CHECK(inout == 3.5L);
    CHECK(inout_opt == (p.inout_opt ? -0.25L : -1.25L));
    check_status(res, p);
  }
}

TEST_CASE("complex scalar") {
  for (const auto &p : kPresence) {
    CAPTURE(p.in_opt);
    CAPTURE(p.inout_opt);
    cdouble inout{1.0, -2.0};
    cdouble inout_opt{-3.0, 4.0};
    dirty_stack();
    auto res = test_complex_scalar(
        cdouble{0.5, 0.25},
        inout,
        p.in_opt ? std::optional<cdouble>(cdouble{1.0, 1.0}) : std::nullopt,
        p.inout_opt ? optional_ref<cdouble>(inout_opt) : std::nullopt
    );
    CHECK(res.val_out == (p.in_opt ? cdouble{1.5, 1.25} : cdouble{0.5, 0.25}));
    CHECK(inout == cdouble{2.0, -1.0});
    CHECK(inout_opt == (p.inout_opt ? cdouble{-2.0, 5.0} : cdouble{-3.0, 4.0}));
    check_status(res, p);
  }
}

TEST_CASE("logical scalar") {
  for (const auto &p : kPresence) {
    for (bool in_value : {false, true}) {
      CAPTURE(p.in_opt);
      CAPTURE(p.inout_opt);
      CAPTURE(in_value);
      bool inout = in_value;
      bool inout_opt = in_value;
      dirty_stack();
      auto res = test_logical_scalar(
          in_value,
          inout,
          p.in_opt ? std::optional<bool>(true) : std::nullopt,
          p.inout_opt ? optional_ref<bool>(inout_opt) : std::nullopt
      );
      // val_out = val_in, then (val_out .eqv. val_in_opt) when present; val_in_opt is true.
      CHECK(res.val_out == in_value);
      CHECK(inout == !in_value);
      CHECK(inout_opt == (p.inout_opt ? !in_value : in_value));
      check_status(res, p);
    }
  }
}

TEST_CASE("character scalar") {
  for (const auto &p : kPresence) {
    CAPTURE(p.in_opt);
    CAPTURE(p.inout_opt);
    std::string inout = "io";
    std::string inout_opt = "opt";
    dirty_stack();
    auto res = test_character_scalar(
        "in",
        inout,
        p.in_opt ? std::optional<std::string>("+x") : std::nullopt,
        p.inout_opt ? optional_ref<std::string>(inout_opt) : std::nullopt
    );
    CHECK(res.val_out == (p.in_opt ? "in+x" : "in"));
    CHECK(inout == "io_mod");
    CHECK(inout_opt == (p.inout_opt ? "opt_mod" : "opt"));
    check_status(res, p);
  }
}

TEST_CASE("character scalar lengths") {
  for (size_t n : {size_t{0}, size_t{1}, size_t{4091}, size_t{4092}}) {
    CAPTURE(n);
    // val_inout = trim(val_inout) // "_mod" must still fit the 4096-char shim buffer.
    std::string inout(n, 'w');
    std::string in(n, 'r');
    dirty_stack();
    auto res = test_character_scalar(in, inout);
    CHECK(res.val_out == in);
    CHECK(inout == std::string(n, 'w') + "_mod");
  }
}

TEST_CASE("character scalar trailing blanks are trimmed") {
  std::string inout = "ab  ";
  dirty_stack();
  auto res = test_character_scalar("x  ", inout);
  CHECK(res.val_out == "x");
  CHECK(inout == "ab_mod");
}

TEST_CASE("struct scalar: optional presence") {
  for (const auto &p : kPresence) {
    CAPTURE(p.in_opt);
    CAPTURE(p.inout_opt);
    BunchStruct in, inout, in_opt, inout_opt;
    in.set_ix_ele(3);
    inout.set_ix_ele(10);
    in_opt.set_ix_ele(100);
    inout_opt.set_ix_ele(20);
    dirty_stack();
    auto res = test_bunch_struct_scalar(
        in,
        inout,
        p.in_opt ? optional_ref<BunchStruct>(in_opt) : std::nullopt,
        p.inout_opt ? optional_ref<BunchStruct>(inout_opt) : std::nullopt
    );
    CHECK(res.val_out.ix_ele() == (p.in_opt ? 103 : 3));
    CHECK(inout.ix_ele() == 11);
    CHECK(inout_opt.ix_ele() == (p.inout_opt ? 21 : 20));
    check_status(res, p);
  }
}

TEST_CASE("argument order with interleaved optionals") {
  for (int mask = 0; mask < 8; ++mask) {
    for (bool e_value : {false, true}) {
      CAPTURE(mask);
      CAPTURE(e_value);
      const bool b = mask & 1, d = mask & 2, e = mask & 4;
      dirty_stack();
      auto res = test_arg_order(
          1,
          3,
          b ? std::optional<int>(2) : std::nullopt,
          d ? std::optional<double>(4.0) : std::nullopt,
          e ? std::optional<bool>(e_value) : std::nullopt
      );
      int expected = 1 + 300 + (b ? 20 : 0) + (d ? 4000 : 0) + (e && e_value ? 10000 : 0);
      CHECK(res.total == expected);
      CHECK(res.presence == mask);
    }
  }
}

TEST_CASE("scalar kinds: inout, required and optional") {
  // mask bit i => optional argument i present
  for (int mask = 0; mask < 64; mask = mask ? mask << 1 : 1) {
    for (int all : {0, 1}) {
      const int m = all ? 63 : mask;
      CAPTURE(m);
      int i4 = 5, i4_opt = 6;
      int64_t i8 = int64_t{1} << 35, i8_opt = -(int64_t{1} << 36);
      double r_rp = 1.5, r_dp = -2.5, r_rp_opt = 0.5, r_dp_opt = 4.0;
      long double r_qp = 0.75L;
      cdouble z{1.0, 2.0}, z_opt{-1.0, 0.5};
      bool flag = false, flag_opt = true;
      dirty_stack();
      auto status = test_kinds_inout(
          i4,
          i8,
          r_rp,
          r_dp,
          r_qp,
          z,
          flag,
          m & 1 ? optional_ref<int>(i4_opt) : std::nullopt,
          m & 2 ? optional_ref<int64_t>(i8_opt) : std::nullopt,
          m & 4 ? optional_ref<double>(r_rp_opt) : std::nullopt,
          m & 8 ? optional_ref<double>(r_dp_opt) : std::nullopt,
          m & 16 ? optional_ref<cdouble>(z_opt) : std::nullopt,
          m & 32 ? optional_ref<bool>(flag_opt) : std::nullopt
      );
      CHECK(i4 == -4);
      CHECK(i8 == -(int64_t{1} << 35) + 2);
      CHECK(r_rp == -3.0);
      CHECK(r_dp == 7.5);
      CHECK(r_qp == -3.0L);
      CHECK(z == cdouble{2.0, -4.0});
      CHECK(flag == true);
      CHECK(i4_opt == (m & 1 ? -5 : 6));
      CHECK(i8_opt == (m & 2 ? (int64_t{1} << 36) + 2 : -(int64_t{1} << 36)));
      CHECK(r_rp_opt == (m & 4 ? -1.0 : 0.5));
      CHECK(r_dp_opt == (m & 8 ? -12.0 : 4.0));
      CHECK(z_opt == (m & 16 ? cdouble{-2.0, -1.0} : cdouble{-1.0, 0.5}));
      CHECK(flag_opt == (m & 32 ? false : true));
      for (int i = 0; i < 6; ++i)
        CHECK(status[i] == ((m >> i) & 1));
      if (all)
        break;
    }
  }
}

TEST_CASE("optional out scalars are always requested by the C++ wrapper") {
  dirty_stack();
  auto res = test_out_opt();
  for (int i = 0; i < 4; ++i)
    CHECK(res.opt_status[i] == 1);
  CHECK(res.i_out == 7);
  CHECK(res.r_out == 7.5);
  CHECK(res.l_out == true);
  CHECK(res.s_out == "seven");
}

TEST_CASE("out argument assigned by the routine") {
  dirty_stack();
  CHECK(test_unset_out(true) == 42);
}

TEST_CASE("function results") {
  dirty_stack();
  CHECK(test_fn_integer(7) == 21);
  dirty_stack();
  CHECK(test_fn_integer8(int64_t{1} << 40) == 3 * (int64_t{1} << 40));
  dirty_stack();
  CHECK(test_fn_real(1.25) == 3.75);
  dirty_stack();
  CHECK(test_fn_real16(1.25L) == 3.75L);
  dirty_stack();
  CHECK(test_fn_complex(cdouble{1.0, 2.0}) == cdouble{3.0, -6.0});
  for (bool x : {false, true}) {
    dirty_stack();
    CHECK(test_fn_logical(x) == !x);
  }
  dirty_stack();
  CHECK(test_fn_optional(2.0) == 2.0);
  dirty_stack();
  CHECK(test_fn_optional(2.0, 4.0) == 8.0);
}

TEST_CASE("fixed-size character array: one char* per element") {
  for (bool with_opt : {false, true}) {
    CAPTURE(with_opt);
    dirty_stack();
    auto res = test_character_fixed_array(
        {"alpha", "", "gamma"},
        with_opt ? std::optional<FixedArray1D<string, 2>>({"x", "yy"}) : std::nullopt
    );
    CHECK(res.joined == (with_opt ? "alpha||gamma|x|yy" : "alpha||gamma"));
    CHECK(res.opt_status[0] == (with_opt ? 1 : 0));
  }
}
