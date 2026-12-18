"""
Static checks of the generated routine shims (`src/generated/*_routines.{f90,cpp}`).

These guard against classes of bug that tests only catch by luck of stack layout:

- A Fortran pointer handed to the Bmad routine must be nullified or associated on
  every path first; an undefined pointer passed to an optional dummy may look present.
- Fortran `.and.` does not short-circuit, so `c_associated(x) .and. allocated(f_x...)`
  can dereference a null pointer.
- Every C++ call argument that may be `nullptr` must land on a Fortran dummy that is
  `optional` or a `type(c_ptr), value` checked with `c_associated`.
"""

from __future__ import annotations

import dataclasses
import pathlib
import re

import pytest

REPO_ROOT = pathlib.Path(__file__).resolve().parents[2]
GENERATED = REPO_ROOT / "src" / "generated"
FORTRAN_SOURCES = sorted(GENERATED.glob("*_routines.f90"))
CPP_SOURCES = sorted(GENERATED.glob("*_routines.cpp"))

SHIM_HELPERS = frozenset(
    {
        "c_f_pointer",
        "to_f_str",
        "to_c_str",
        "vec2mat",
        "mat2vec",
        "vec2tensor",
        "tensor2vec",
        "opt_logical_in",
        "opt_str_in",
    }
)
NON_ROUTINE_FUNCTIONS = SHIM_HELPERS | {"null", "c_loc", "trim", "len_trim", "size", "huge", "present"}


@dataclasses.dataclass
class FortranShim:
    name: str
    dummies: list[str]
    statements: list[str]

    @classmethod
    def parse_all(cls, text: str) -> list[FortranShim]:
        shims = []
        for match in re.finditer(
            r"^subroutine (fortran_\w+) *\(([^)]*)\)\s*&?\s*bind\(c\)\n(.*?)^end subroutine",
            text,
            flags=re.MULTILINE | re.DOTALL,
        ):
            dummies = [d.strip() for d in match[2].replace("&", "").split(",") if d.strip()]
            shims.append(cls(name=match[1], dummies=dummies, statements=join_continuations(match[3])))
        return shims

    def declarations(self) -> dict[str, str]:
        """Map variable name -> lowercase type spec, for one-name-per-line declarations."""
        decls = {}
        for stmt in self.statements:
            match = re.match(r"^\s*([^!:]+?)\s*::\s*(\w+)", stmt)
            if match:
                decls[match[2].lower()] = match[1].lower()
        return decls

    def routine_call_index(self) -> int:
        target = self.name.removeprefix("fortran_").lower()
        # `x = arr(:)` looks like a function call; local arrays are not the routine.
        local_names = self.declarations().keys()
        candidates = []
        for idx, stmt in enumerate(self.statements):
            # `call f(...)`, or a function result: `x = f(...)` / `x => f(...)`
            match = re.match(r"^\s*(?:call\s+(\w+)\s*\(|\w+\s*=>?\s*(\w+)\s*\()", stmt, flags=re.IGNORECASE)
            if not match:
                continue
            called = (match[1] or match[2]).lower()
            if called == target:
                return idx
            if called not in NON_ROUTINE_FUNCTIONS and called not in local_names:
                candidates.append(idx)
        if not candidates:
            raise ValueError(f"{self.name}: cannot find the wrapped routine call")
        return candidates[0]


def join_continuations(body: str) -> list[str]:
    statements: list[str] = []
    pending = ""
    for line in body.splitlines():
        code = line.split("!", 1)[0].rstrip() if "'" not in line and '"' not in line else line.rstrip()
        if code.endswith("&"):
            pending += code[:-1] + " "
            continue
        statements.append(pending + code.lstrip("& ") if pending else code)
        pending = ""
    return statements


def pointer_initialized_before(shim: FortranShim, ptr: str, call_idx: int) -> bool:
    """Whether `ptr` is nullified or associated on every path before statement `call_idx`."""
    word = rf"\b{re.escape(ptr)}\b"
    depth = 0
    for stmt in shim.statements[:call_idx]:
        lowered = stmt.lower().strip()
        if re.match(rf"^nullify\({word}", lowered):
            return True
        if re.search(rf"{word}(\([^)]*\))?\s*=>\s*null\(\)", lowered):
            return True
        if re.match(rf"^call opt_\w+\(.*{word}", lowered):
            return True
        single_line_if = re.match(r"^if\s*\(.*\)\s*(?!then$)\S", lowered) and not lowered.endswith("then")
        if depth == 0 and not single_line_if:
            if re.match(rf"^call c_f_pointer\([^,]+,\s*{word}", lowered):
                return True
            if re.match(rf"^{word}(\([^)]*\))?\s*=>", lowered):
                return True
        if re.match(r"^if\s*\(.*\)\s*then$", lowered):
            depth += 1
        elif re.match(r"^end\s*if\b", lowered):
            depth -= 1
    return False


def uninitialized_pointer_args(shim: FortranShim) -> list[str]:
    call_idx = shim.routine_call_index()
    call_stmt = shim.statements[call_idx].lower()
    pointers = [
        name
        for name, spec in shim.declarations().items()
        if "pointer" in spec.split(",")[1:] or ", pointer" in spec
    ]
    return [
        f"{shim.name}: pointer {ptr} may be undefined when passed to the routine"
        for ptr in pointers
        if re.search(rf"\b{re.escape(ptr)}\b", call_stmt)
        and not pointer_initialized_before(shim, ptr, call_idx)
    ]


@pytest.mark.parametrize("source", FORTRAN_SOURCES, ids=lambda p: p.stem)
def test_pointers_defined_before_routine_call(source: pathlib.Path):
    problems = []
    for shim in FortranShim.parse_all(source.read_text()):
        problems += uninitialized_pointer_args(shim)
    assert not problems, "\n".join(problems)


@pytest.mark.parametrize("source", FORTRAN_SOURCES, ids=lambda p: p.stem)
def test_no_short_circuit_assumption(source: pathlib.Path):
    bad = [
        f"{source.name}:{lineno}: {line.strip()}"
        for lineno, line in enumerate(source.read_text().splitlines(), 1)
        if re.search(r"c_associated\([^)]*\)\s*\.and\.\s*allocated", line, flags=re.IGNORECASE)
    ]
    assert not bad, "\n".join(bad)


@dataclasses.dataclass
class CppCall:
    """A `fortran_x(...)` call in a generated C++ wrapper, with its nullable arguments."""

    shim: str
    args: list[str]
    nullable_vars: set[str]

    def nullable_positions(self) -> list[int]:
        positions = []
        for idx, arg in enumerate(self.args):
            expr = re.sub(r"/\*.*?\*/", "", arg).strip()
            if "nullptr" in expr or expr in self.nullable_vars:
                positions.append(idx)
        return positions


def split_top_level(text: str) -> list[str]:
    parts, depth, current = [], 0, ""
    for char in text:
        if char in "([{":
            depth += 1
        elif char in ")]}":
            depth -= 1
        if char == "," and depth == 0:
            parts.append(current)
            current = ""
        else:
            current += char
    if current.strip():
        parts.append(current)
    return parts


def function_bodies(text: str) -> list[str]:
    bodies, depth, current = [], 0, []
    for line in text.splitlines():
        if depth > 0:
            current.append(line)
        depth += line.count("{") - line.count("}")
        if depth == 0 and current:
            bodies.append("\n".join(current))
            current = []
        elif depth > 0 and not current:
            current.append(line)
    return bodies


def parse_cpp_calls(text: str) -> list[CppCall]:
    calls = []
    for body in function_bodies(text):
        nullable = set(re.findall(r"(\w+)\s*=\s*nullptr\s*;", body))
        nullable |= set(re.findall(r"(\w+)\s*=\s*[^;{}]*\?[^;{}]*:\s*nullptr\s*;", body))
        for match in re.finditer(r"\b(fortran_\w+)\(", body):
            start = match.end()
            depth, idx = 1, start
            while depth:
                depth += {"(": 1, ")": -1}.get(body[idx], 0)
                idx += 1
            calls.append(CppCall(match[1], split_top_level(body[start : idx - 1]), nullable))
    return calls


def nullable_args_without_optional_dummy(fortran_text: str, cpp_text: str) -> list[str]:
    shims = {shim.name: shim for shim in FortranShim.parse_all(fortran_text)}
    problems = []
    for call in parse_cpp_calls(cpp_text):
        shim = shims.get(call.shim)
        if shim is None:
            continue
        decls = shim.declarations()
        for pos in call.nullable_positions():
            dummy = shim.dummies[pos].lower()
            spec = decls.get(dummy, "")
            nullable_ok = "optional" in spec or ("type(c_ptr)" in spec and "value" in spec)
            if not nullable_ok:
                problems.append(
                    f"{call.shim}: C++ may pass nullptr for {dummy!r}, but Fortran declares {spec!r}"
                )
    return problems


@pytest.mark.parametrize("cpp_source", CPP_SOURCES, ids=lambda p: p.stem)
def test_nullable_args_reach_optional_dummies(cpp_source: pathlib.Path):
    fortran_source = cpp_source.with_suffix(".f90")
    problems = nullable_args_without_optional_dummy(fortran_source.read_text(), cpp_source.read_text())
    assert not problems, "\n".join(problems)


UNINITIALIZED_EXAMPLE = """\
subroutine fortran_foo (track) bind(c)
  type(c_ptr), value :: track
  type(track_struct), pointer :: f_track
  if (c_associated(track))   call c_f_pointer(track, f_track)
  call foo(f_track)
end subroutine
"""


def test_lint_flags_uninitialized_optional_pointer():
    (shim,) = FortranShim.parse_all(UNINITIALIZED_EXAMPLE)
    assert uninitialized_pointer_args(shim)


@pytest.mark.parametrize(
    "fix",
    [
        "  nullify(f_track)\n",
        "",
    ],
    ids=["nullified", "unconditional"],
)
def test_lint_accepts_defined_pointer(fix: str):
    text = UNINITIALIZED_EXAMPLE.replace("  if (c_associated(track))   call", fix + "  call")
    if fix:
        text = UNINITIALIZED_EXAMPLE.replace("  if (c_associated", fix + "  if (c_associated")
    (shim,) = FortranShim.parse_all(text)
    assert not uninitialized_pointer_args(shim)


def test_lint_flags_nullable_arg_to_required_dummy():
    fortran = """\
subroutine fortran_bar (x) bind(c)
  real(c_double) :: x
  call bar(x)
end subroutine
"""
    cpp = """\
void Bmad::bar(std::optional<double> x) {
  double *_x = x.has_value() ? &x.value() : nullptr;
  fortran_bar(/* double* */ _x);
}
"""
    assert nullable_args_without_optional_dummy(fortran, cpp)
    assert not nullable_args_without_optional_dummy(
        fortran.replace("c_double) ::", "c_double), optional ::"), cpp
    )
