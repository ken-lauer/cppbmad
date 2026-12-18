"""
Argument-passing coverage for the generated routine shims, from Python.

Every test runs after `test_dirty_stack`, so shim locals or pointers left undefined
pick up garbage rather than zeros (an absent optional then shows up as present).
"""

from __future__ import annotations

import math
import struct

import pybmad
import pytest

T = pybmad.test

INT32_EDGES = [0, 1, -1, 2**31 - 1, -(2**31) + 1]
INT64_EDGES = [0, -1, 2**40, -(2**62), 2**62]
REAL_EDGES = [0.0, -0.0, 1.5, -2.25, 5e-324, 1e308, -1e308, math.inf, -math.inf, math.nan]

PRESENCE = pytest.mark.parametrize(
    ("in_opt", "inout_opt"),
    [(False, False), (True, False), (False, True), (True, True)],
    ids=["none", "in_opt", "inout_opt", "both"],
)


@pytest.fixture(autouse=True)
def dirty_stack():
    assert T.test_dirty_stack() < 0


def same_float(a: float, b: float) -> bool:
    """Bitwise equality, so -0.0 and NaN payloads round-trip exactly."""
    return struct.pack("<d", a) == struct.pack("<d", b)


def check_status(res, in_opt: bool, inout_opt: bool):
    assert list(res.opt_status) == [int(in_opt), int(inout_opt)]


@PRESENCE
def test_integer_scalar(in_opt: bool, inout_opt: bool):
    res = T.test_integer_scalar(
        val_in=10, val_inout=20, val_in_opt=5 if in_opt else None, val_inout_opt=50 if inout_opt else None
    )
    assert res.val_out == (15 if in_opt else 10)
    assert res.val_inout == 21
    assert res.val_inout_opt == (51 if inout_opt else None)
    check_status(res, in_opt, inout_opt)


@PRESENCE
def test_integer8_scalar(in_opt: bool, inout_opt: bool):
    big = 2**40
    res = T.test_integer8_scalar(
        val_in=big,
        val_inout=-big,
        val_in_opt=big if in_opt else None,
        val_inout_opt=big if inout_opt else None,
    )
    assert res.val_out == (2 * big if in_opt else big)
    assert res.val_inout == -big + 1
    assert res.val_inout_opt == (big + 1 if inout_opt else None)
    check_status(res, in_opt, inout_opt)


@PRESENCE
def test_real_scalar(in_opt: bool, inout_opt: bool):
    res = T.test_real_scalar(
        val_in=1.5,
        val_inout=2.5,
        val_in_opt=0.25 if in_opt else None,
        val_inout_opt=-1.25 if inout_opt else None,
    )
    assert res.val_out == (1.75 if in_opt else 1.5)
    assert res.val_inout == 3.5
    assert res.val_inout_opt == (-0.25 if inout_opt else None)
    check_status(res, in_opt, inout_opt)


@PRESENCE
def test_real16_scalar(in_opt: bool, inout_opt: bool):
    res = T.test_real16_scalar(
        val_in=1.5,
        val_inout=2.5,
        val_in_opt=0.25 if in_opt else None,
        val_inout_opt=-1.25 if inout_opt else None,
    )
    assert res.val_out == (1.75 if in_opt else 1.5)
    assert res.val_inout == 3.5
    assert res.val_inout_opt == (-0.25 if inout_opt else None)
    check_status(res, in_opt, inout_opt)


@PRESENCE
def test_complex_scalar(in_opt: bool, inout_opt: bool):
    res = T.test_complex_scalar(
        val_in=0.5 + 0.25j,
        val_inout=1 - 2j,
        val_in_opt=1 + 1j if in_opt else None,
        val_inout_opt=-3 + 4j if inout_opt else None,
    )
    assert res.val_out == (1.5 + 1.25j if in_opt else 0.5 + 0.25j)
    assert res.val_inout == 2 - 1j
    assert res.val_inout_opt == (-2 + 5j if inout_opt else None)
    check_status(res, in_opt, inout_opt)


@PRESENCE
@pytest.mark.parametrize("value", [False, True])
def test_logical_scalar(in_opt: bool, inout_opt: bool, value: bool):
    res = T.test_logical_scalar(
        val_in=value,
        val_inout=value,
        val_in_opt=True if in_opt else None,
        val_inout_opt=value if inout_opt else None,
    )
    assert res.val_out is value
    assert res.val_inout is (not value)
    assert res.val_inout_opt == ((not value) if inout_opt else None)
    check_status(res, in_opt, inout_opt)


@PRESENCE
def test_character_scalar(in_opt: bool, inout_opt: bool):
    res = T.test_character_scalar(
        val_in="in",
        val_inout="io",
        val_in_opt="+x" if in_opt else None,
        val_inout_opt="opt" if inout_opt else None,
    )
    assert res.val_out == ("in+x" if in_opt else "in")
    assert res.val_inout == "io_mod"
    assert res.val_inout_opt == ("opt_mod" if inout_opt else None)
    check_status(res, in_opt, inout_opt)


@pytest.mark.parametrize("length", [0, 1, 100, 4091, 4092])
def test_character_lengths(length: int):
    res = T.test_character_scalar(val_in="r" * length, val_inout="w" * length)
    assert res.val_out == "r" * length
    assert res.val_inout == "w" * length + "_mod"


def test_character_trailing_blanks_trimmed():
    res = T.test_character_scalar(val_in="x  ", val_inout="ab  ")
    assert res.val_out == "x"
    assert res.val_inout == "ab_mod"


@pytest.mark.parametrize("value", INT32_EDGES)
def test_integer_edges(value: int):
    res = T.test_integer_scalar(val_in=value, val_inout=0)
    assert res.val_out == value


@pytest.mark.parametrize("value", INT64_EDGES)
def test_integer8_edges(value: int):
    res = T.test_integer8_scalar(val_in=value, val_inout=0)
    assert res.val_out == value


@pytest.mark.parametrize("value", REAL_EDGES, ids=repr)
def test_real_edges(value: float):
    res = T.test_real_scalar(val_in=value, val_inout=0.0)
    if math.isnan(value):
        assert math.isnan(res.val_out)
    else:
        assert same_float(res.val_out, value)


@pytest.mark.parametrize("value", REAL_EDGES, ids=repr)
def test_complex_edges(value: float):
    z = complex(value, -value)
    res = T.test_complex_scalar(val_in=z, val_inout=0j)
    for got, want in ((res.val_out.real, z.real), (res.val_out.imag, z.imag)):
        if math.isnan(want):
            assert math.isnan(got)
        else:
            assert same_float(got, want)


@pytest.mark.parametrize("mask", range(8))
@pytest.mark.parametrize("e_value", [False, True])
def test_arg_order(mask: int, e_value: bool):
    b, d, e = bool(mask & 1), bool(mask & 2), bool(mask & 4)
    res = T.test_arg_order(
        a=1, c=3, b_opt=2 if b else None, d_opt=4.0 if d else None, e_opt=e_value if e else None
    )
    assert res.total == 1 + 300 + 20 * b + 4000 * d + 10000 * (e and e_value)
    assert res.presence == mask


KIND_OPTIONALS = ["i4_opt", "i8_opt", "r_rp_opt", "r_dp_opt", "z_rp_opt", "flag_opt"]
KIND_OPTIONAL_INPUTS = {
    "i4_opt": 6,
    "i8_opt": -(2**36),
    "r_rp_opt": 0.5,
    "r_dp_opt": 4.0,
    "z_rp_opt": -1 + 0.5j,
    "flag_opt": True,
}
KIND_OPTIONAL_OUTPUTS = {
    "i4_opt": -5,
    "i8_opt": 2**36 + 2,
    "r_rp_opt": -1.0,
    "r_dp_opt": -12.0,
    "z_rp_opt": -2 - 1j,
    "flag_opt": False,
}


@pytest.mark.parametrize(
    "present",
    [(), *((name,) for name in KIND_OPTIONALS), tuple(KIND_OPTIONALS)],
    ids=lambda p: "+".join(p) or "none",
)
def test_kinds_inout(present: tuple[str, ...]):
    res = T.test_kinds_inout(
        i4=5,
        i8_=2**35,
        r_rp=1.5,
        r_dp=-2.5,
        r_qp=0.75,
        z_rp=1 + 2j,
        flag=False,
        **{name: KIND_OPTIONAL_INPUTS[name] for name in present},
    )
    assert (res.i4, res.i8_, res.r_rp, res.r_dp, res.r_qp) == (-4, -(2**35) + 2, -3.0, 7.5, -3.0)
    assert res.z_rp == 2 - 4j
    assert res.flag is True
    for name in KIND_OPTIONALS:
        assert getattr(res, name) == (KIND_OPTIONAL_OUTPUTS[name] if name in present else None), name
    assert list(res.opt_status) == [int(name in present) for name in KIND_OPTIONALS]


def test_out_opt_always_requested():
    res = T.test_out_opt()
    assert list(res.opt_status) == [1, 1, 1, 1]
    assert (res.i_out, res.r_out, res.l_out, res.s_out) == (7, 7.5, True, "seven")


def test_unset_out_assigned():
    assert T.test_unset_out(set=True) == 42


@pytest.mark.parametrize(
    ("func", "arg", "expected"),
    [
        ("test_fn_integer", 7, 21),
        ("test_fn_integer8", 2**40, 3 * 2**40),
        ("test_fn_real", 1.25, 3.75),
        ("test_fn_real16", 1.25, 3.75),
        ("test_fn_complex", 1 + 2j, 3 - 6j),
        ("test_fn_logical", False, True),
        ("test_fn_logical", True, False),
    ],
)
def test_function_results(func: str, arg, expected):
    assert getattr(T, func)(arg) == expected


@pytest.mark.parametrize(("scale", "expected"), [(None, 2.0), (4.0, 8.0)])
def test_function_optional_arg(scale: float | None, expected: float):
    assert T.test_fn_optional(2.0, scale=scale) == expected


@pytest.mark.parametrize("names_opt", [None, ["x", "yy"]])
def test_character_fixed_array(names_opt: list[str] | None):
    res = T.test_character_fixed_array(names=["alpha", "", "gamma"], names_opt=names_opt)
    expected = "alpha||gamma" + ("|x|yy" if names_opt else "")
    assert res.joined == expected
    assert list(res.opt_status) == [int(names_opt is not None)]
