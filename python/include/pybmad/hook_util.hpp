#pragma once

// Shared nanobind helpers for the hand-written hook bindings
// (python/src/tao_hooks.cpp, python/src/bmad_hooks.cpp).

#include <nanobind/nanobind.h>

#include <array>
#include <cstddef>
#include <cstdio>
#include <exception>
#include <stdexcept>
#include <string>

namespace nb = nanobind;

namespace Pybmad {
namespace hooks {

// Wrap a live proxy as a non-owning Python object (valid only for the call).
template <class T>
inline nb::object ref(T &x) {
  return nb::cast(&x, nb::rv_policy::reference);
}

// On Python 3.15+ (PEP 788) attaching a thread state fails once the interpreter
// is finalizing, e.g. for a hook reached from an OpenMP worker thread at exit.
// The hook must then skip the Python call. Older nanobind/Python block instead.
inline bool attached(const nb::gil_scoped_acquire &acq) {
#if NB_VERSION_MAJOR >= 3
  return acq.is_valid();
#else
  (void)acq;
  return true;
#endif
}

// Python truthiness, so a callback may return e.g. numpy.bool_ or an int where a
// bool is expected (nanobind's bool caster accepts only True/False).
inline bool truthy(nb::handle h) {
  int v = PyObject_IsTrue(h.ptr());
  if (v < 0)
    throw nb::python_error();
  return v != 0;
}

// Unpack a callback's multi-value return into exactly N items.
template <std::size_t N>
inline std::array<nb::object, N> unpack(nb::handle r) {
  if (!nb::isinstance<nb::sequence>(r) || nb::isinstance<nb::str>(r) || nb::len(r) != N)
    throw std::invalid_argument("expected a sequence of " + std::to_string(N) + " values");
  std::array<nb::object, N> out;
  for (std::size_t i = 0; i < N; ++i)
    out[i] = r[i];
  return out;
}

// Report a Python exception raised inside a hook callback. Uses the
// unraisable-hook path (not PyErr_Print) so that a SystemExit / KeyboardInterrupt
// does not terminate the process, and the error never unwinds into the C
// trampoline / Fortran.
inline void report_error(nb::python_error &e) {
  e.restore();
  PyErr_WriteUnraisable(nullptr);
}

// Report a C++ exception from a hook callback -- most commonly a return value of
// the wrong shape (a nanobind cast_error). Names the hook and the reason so the
// user sees more than the generic trampoline "exception was swallowed".
inline void report_error(const char *hook, const std::exception &e) {
  std::fprintf(stderr, "[cppbmad] hook '%s' returned an unexpected value: %s\n", hook, e.what());
}

} // namespace hooks
} // namespace Pybmad
