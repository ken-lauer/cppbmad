#pragma once

#include <algorithm>
#include <array>
#include <complex>
#include <optional>
#include <string>
#include <vector>

using std::array;
using std::complex;
using std::string;
using std::vector;

namespace Bmad {

// Believe it or not, this is not in C++ until C++20:
constexpr double pi = 3.14159265358979323846;

using Bool = bool;
using Complex = complex<double>;
using Real = double;
using Int = int;
using Int8 = int64_t;
using Char = char *;

template <typename T, std::size_t DIM1>
using FixedArray1D = std::array<T, DIM1>;
template <typename T, std::size_t DIM1, std::size_t DIM2>
using FixedArray2D = std::array<std::array<T, DIM2>, DIM1>;
template <typename T, std::size_t DIM1, std::size_t DIM2, std::size_t DIM3>
using FixedArray3D = std::array<std::array<std::array<T, DIM3>, DIM2>, DIM1>;

template <typename T>
using VariableArray1D = std::vector<T>;
template <typename T>
using VariableArray2D = std::vector<VariableArray1D<T>>;
template <typename T>
using VariableArray3D = std::vector<VariableArray2D<T>>;

template <typename T>
using optional_ref = std::optional<std::reference_wrapper<T>>;

// Fortran shims hold strings in character(len=4096) and to_c_str writes back
// len_trim chars + NUL, so writable C buffers need 4097 bytes.
using FortranStrBuf = std::array<char, 4097>;

inline FortranStrBuf to_fortran_str_buf(const std::string &s) {
  FortranStrBuf buf{};
  s.copy(buf.data(), std::min(s.size(), buf.size() - 1));
  return buf;
}

} // namespace Bmad
