#include <string>

#include "bmad/routines.hpp"
#include "doctest.h"

using CppBmadTest::test_character_scalar;

TEST_CASE("inout string grows and is written back") {
  std::string inout = "a";
  test_character_scalar("in", inout);
  CHECK(inout == "a_mod");
  CHECK(inout.size() == 5);
}

TEST_CASE("optional inout string written back only when present") {
  std::string inout = "x";
  std::string inout_opt = "b";
  auto res = test_character_scalar("in", inout, std::nullopt, inout_opt);
  CHECK(inout_opt == "b_mod");
  CHECK(res.opt_status[1] == 1);

  std::string inout2 = "y";
  res = test_character_scalar("in", inout2);
  CHECK(res.opt_status[1] == 0);
}

TEST_CASE("out string of the full Fortran buffer length") {
  std::string inout = "z";
  std::string long_in(4096, 'q');
  auto res = test_character_scalar(long_in, inout);
  CHECK(res.val_out == long_in);
}
