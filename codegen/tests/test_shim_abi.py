"""
Cross-check the C ABI of the generated Fortran routine shims against the C++ declarations.

gfortran's `-fc-prototypes` prints a C prototype for every `bind(c)` procedure. Each
prototype is compared, argument by argument, with the matching `extern "C"`
declaration in `include/bmad/generated/*_routines.hpp`.

Requires a configured build directory (for `compile_commands.json` and the `.mod`
files): `$CPPBMAD_BUILD_DIR`, defaulting to `debug/` in the repository root.
"""

from __future__ import annotations

import ctypes
import dataclasses
import json
import os
import pathlib
import re
import shlex
import subprocess

import pytest

REPO_ROOT = pathlib.Path(__file__).resolve().parents[2]
GENERATED_HEADERS = REPO_ROOT / "include" / "bmad" / "generated"
ROUTINE_SOURCES = sorted((REPO_ROOT / "src" / "generated").glob("*_routines.f90"))

TYPE_ALIASES = {
    "_Bool": "bool",
    "__GFORTRAN_DOUBLE_COMPLEX": "complex<double>",
    "std::complex<double>": "complex<double>",
    "Bmad::array_descriptor_t": "array_descriptor_t",
    "long": "int64_t",
    "long long": "int64_t",
    "Int8": "int64_t",
}
if ctypes.sizeof(ctypes.c_longdouble) == ctypes.sizeof(ctypes.c_double):
    # e.g. arm64 macOS: real(c_long_double) is kind 8 and gfortran prints it as `double`.
    TYPE_ALIASES["long double"] = "double"


@dataclasses.dataclass(frozen=True)
class CParam:
    """
    One parameter of a C prototype, reduced to what matters for the ABI.

    Parameters
    ----------
    name : str
        Parameter name (for messages only).
    indirect : bool
        Passed as an address (pointer or reference) rather than by value.
    base : str
        Normalized pointee type (or value type when not indirect).
    """

    name: str
    indirect: bool
    base: str

    @classmethod
    def from_decl(cls, decl: str) -> CParam:
        decl = re.sub(r"/\*.*?\*/", "", decl).replace("const ", "").strip()
        # gfortran prints `type(c_ptr) :: x(2)` as `void x[2]`: an array of void*, decaying to void**.
        array = re.match(r"^(?P<decl>.*?)\s*\[\d+\]$", decl)
        if array:
            inner = cls.from_decl(array["decl"])
            element = inner.base + "*" if inner.base == "void" and not inner.indirect else inner.base
            return cls(name=inner.name, indirect=True, base=element)
        match = re.match(r"^(?P<type>.*?)(?P<ptr>[\s*&]*)\b(?P<name>\w+)$", decl)
        if match is None:
            raise ValueError(f"Unparseable parameter: {decl!r}")
        typ = " ".join(match["type"].split())
        ptrs = match["ptr"].replace(" ", "")
        base = TYPE_ALIASES.get(typ, typ)
        # One level of `*` or `&` is the by-reference convention; anything deeper is part of the pointee.
        if len(ptrs) > 1:
            base += "*" * (len(ptrs) - 1)
        return cls(name=match["name"], indirect=bool(ptrs), base=base)

    def compatible_with(self, cpp: CParam) -> bool:
        if self.indirect != cpp.indirect:
            return False
        # `type(c_ptr)` is `void *` and may point at anything; arrays of them are `void **`.
        if self.indirect and self.base.rstrip("*") == "void":
            return self.base.count("*") == cpp.base.count("*")
        return self.base == cpp.base


@dataclasses.dataclass(frozen=True)
class CPrototype:
    name: str
    result: str
    params: tuple[CParam, ...]

    @classmethod
    def from_text(cls, result: str, name: str, params: str) -> CPrototype:
        result = " ".join(result.replace("const ", "").split())
        parsed = tuple(CParam.from_decl(p) for p in split_params(params))
        return cls(name=name, result=TYPE_ALIASES.get(result, result), params=parsed)


def split_params(params: str) -> list[str]:
    params = re.sub(r"/\*.*?\*/", "", params, flags=re.DOTALL).strip()
    if not params or params == "void":
        return []
    return [p.strip() for p in params.split(",")]


def parse_cpp_externs(text: str) -> dict[str, CPrototype]:
    """Parse `extern "C" <result> fortran_x(...);` declarations from a generated header."""
    pattern = re.compile(
        r'extern "C" (?P<result>[\w:<> ]+?)\s+(?P<name>fortran_\w+)\((?P<params>.*?)\);', re.DOTALL
    )
    return {
        m["name"]: CPrototype.from_text(m["result"], m["name"], m["params"]) for m in pattern.finditer(text)
    }


def parse_fortran_prototypes(text: str) -> dict[str, CPrototype]:
    """Parse gfortran `-fc-prototypes` output."""
    pattern = re.compile(
        r"^(?P<result>[\w ]+?)\s+(?P<name>fortran_\w+)\s*\((?P<params>.*?)\);$", re.MULTILINE
    )
    return {
        m["name"]: CPrototype.from_text(m["result"], m["name"], m["params"]) for m in pattern.finditer(text)
    }


def compare(fortran: CPrototype, cpp: CPrototype) -> list[str]:
    problems = []
    if fortran.result != cpp.result:
        problems.append(f"result: Fortran {fortran.result!r} vs C++ {cpp.result!r}")
    if len(fortran.params) != len(cpp.params):
        problems.append(f"arg count: Fortran {len(fortran.params)} vs C++ {len(cpp.params)}")
        return problems
    for idx, (f_param, c_param) in enumerate(zip(fortran.params, cpp.params, strict=True)):
        if not f_param.compatible_with(c_param):
            problems.append(f"arg {idx} ({f_param.name}): Fortran {f_param} vs C++ {c_param}")
    return problems


def build_dir() -> pathlib.Path:
    return pathlib.Path(os.environ.get("CPPBMAD_BUILD_DIR", REPO_ROOT / "debug")).resolve()


def fortran_prototypes_for(source: pathlib.Path, tmp_path: pathlib.Path) -> str:
    commands_file = build_dir() / "compile_commands.json"
    if not commands_file.exists():
        pytest.skip(f"No compile_commands.json in {build_dir()} (set CPPBMAD_BUILD_DIR)")
    commands = json.loads(commands_file.read_text())
    entry = next((c for c in commands if pathlib.Path(c["file"]).resolve() == source.resolve()), None)
    if entry is None:
        pytest.skip(f"{source.name} not in {commands_file}")

    args = shlex.split(entry["command"])
    out_idx = args.index("-o")
    del args[out_idx : out_idx + 2]
    args = [a for a in args if a != "-c" and not a.startswith("-J")]
    # -fsyntax-only still writes .mod files: keep them out of the build directory.
    args += ["-fsyntax-only", "-fc-prototypes", f"-J{tmp_path}", f"-I{entry['directory']}"]
    result = subprocess.run(args, cwd=entry["directory"], capture_output=True, text=True, check=False)
    assert result.returncode == 0, result.stderr
    return result.stdout


@pytest.mark.parametrize("source", ROUTINE_SOURCES, ids=lambda p: p.stem)
def test_shim_abi_matches_cpp_declarations(source: pathlib.Path, tmp_path: pathlib.Path):
    header = GENERATED_HEADERS / f"{source.stem}.hpp"
    cpp = parse_cpp_externs(header.read_text())
    fortran = parse_fortran_prototypes(fortran_prototypes_for(source, tmp_path))
    assert fortran, "gfortran produced no prototypes"

    problems = [f"{name}: missing in C++ header" for name in sorted(fortran.keys() - cpp.keys())]
    problems += [f"{name}: missing in Fortran shims" for name in sorted(cpp.keys() - fortran.keys())]
    for name in sorted(fortran.keys() & cpp.keys()):
        problems += [f"{name}: {p}" for p in compare(fortran[name], cpp[name])]
    assert not problems, "\n".join(problems)


@pytest.mark.parametrize(
    ("decl", "expected"),
    [
        ("double &a /* 0D_NOT_real in */", CParam("a", True, "double")),
        ("int *pole_type", CParam("pole_type", True, "int")),
        ("const char *val_in", CParam("val_in", True, "char")),
        ("Bmad::array_descriptor_t &an", CParam("an", True, "array_descriptor_t")),
        ("const array_descriptor_t *an", CParam("an", True, "array_descriptor_t")),
        ("void *ele", CParam("ele", True, "void")),
        ("void **ptr", CParam("ptr", True, "void*")),
        ("__GFORTRAN_DOUBLE_COMPLEX *z", CParam("z", True, "complex<double>")),
        ("int n", CParam("n", False, "int")),
        ("long *i", CParam("i", True, "int64_t")),
        ("void names[3]", CParam("names", True, "void*")),
        ("double v[6]", CParam("v", True, "double")),
    ],
)
def test_param_parsing(decl: str, expected: CParam):
    assert CParam.from_decl(decl) == expected


@pytest.mark.parametrize(
    ("fortran", "cpp", "ok"),
    [
        ("double *x", "double &x", True),
        ("void *x", "const char *x", True),
        ("void **x", "const char **x", True),
        ("void **x", "const char *x", False),
        ("int *x", "int64_t &x", False),
        ("double x", "double &x", False),
        ("int x", "int x", True),
    ],
)
def test_param_compatibility(fortran: str, cpp: str, ok: bool):
    assert CParam.from_decl(fortran).compatible_with(CParam.from_decl(cpp)) is ok
