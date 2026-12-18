from __future__ import annotations

import dataclasses
import textwrap
import typing
from abc import ABC, abstractmethod

from .context import ctx, get_params
from .structs import TypeInformation
from .util import wrap_line

if typing.TYPE_CHECKING:
    from .routines import FortranRoutine, RoutineArg


def change_attributes(ftype: str, add: list[str] | None = None, remove: list[str] | None = None) -> str:
    exclude = frozenset(remove or {})
    if "intent" in exclude:
        exclude = frozenset(exclude | {"intent(in)", "intent(out)", "intent(inout)"})

    existing = {part.lower().strip() for part in ftype.split(",")}
    parts = ftype.split(",") + [item for item in add or [] if item.lower() not in existing]
    return ", ".join(part.strip() for part in parts if part.strip().lower() not in exclude)


@dataclasses.dataclass
class FortranWrapperArgument(ABC):
    arg: RoutineArg
    routine: FortranRoutine
    lines: list[str]
    have_err_flag: bool = False
    custom_call_arg_name: str | None = None

    @property
    def type_info(self):
        return self.arg.member.type_info

    @property
    def f_ptr_name(self):
        return f"{self.f_name}_ptr"

    @property
    def c_f_ptr_conversion(self):
        return f"call c_f_pointer({self.c_name}, {self.f_ptr_name})"

    @staticmethod
    def from_arg(
        arg: RoutineArg,
        routine: FortranRoutine,
        lines: list[str],
        have_err_flag: bool = True,
    ) -> FortranWrapperArgument:
        """Factory function to create the appropriate argument handler."""
        assert arg.member is not None
        arg_type = arg.member.type.lower()

        if arg_type == "character":
            if arg.array and (arg.member.type_info.allocatable or arg.is_dynamic_array):
                return FortranWrapperStringArrayAllocatableArgument(arg, routine, lines, have_err_flag)
            return FortranWrapperStringArgument(arg, routine, lines, have_err_flag)
        if arg.array:
            if arg_type == "type":
                if arg.member.type_info.allocatable:  #  or arg.is_dynamic_array:
                    return FortranWrapperTypeArrayAllocatableArgument(arg, routine, lines, have_err_flag)
                return FortranWrapperTypeArrayArgument(arg, routine, lines, have_err_flag)
            if arg.member.type_info.allocatable:  #  or arg.is_dynamic_array:
                return FortranWrapperGeneralArrayAllocatableArgument(arg, routine, lines, have_err_flag)
            return FortranWrapperGeneralArrayArgument(arg, routine, lines, have_err_flag)

        if arg_type == "type":
            return FortranWrapperTypeArgument(arg, routine, lines, have_err_flag)
        return FortranWrapperGeneralArgument(arg, routine, lines, have_err_flag)

    @property
    def intent(self) -> str:
        """Get the intent of this argument, accounting for function results."""
        return "out" if self.arg.c_name == self.routine.result_name else self.arg.intent

    @property
    def is_function_result(self) -> bool:
        return self.arg.c_name == self.routine.result_name

    @property
    def f_name(self) -> str:
        return self.arg.f_name

    @property
    def c_name(self) -> str:
        return self.arg.c_name

    @staticmethod
    def if_block(cond: str, then: str) -> list[str]:
        """Add an if block to the lines."""
        if "\n" in then:
            then = textwrap.indent(then, " " * 4)
            return [
                f"  if ({cond}) then",
                then,
                "  endif",
            ]
        return [f"  if ({cond}) {then}"]

    @staticmethod
    def if_then_else_block(cond: str, then: str, else_: str) -> list[str]:
        """Add an if-then-else block to the lines."""
        then = textwrap.indent(then, " " * 4)
        else_ = textwrap.indent(else_, " " * 4)
        return [
            f"  if ({cond}) then",
            then,
            "  else",
            else_,
            "  endif",
        ]

    @staticmethod
    def if_associated(var: str, ptr: str, then: str) -> list[str]:
        """Add an if-then-else block to the lines."""
        then = textwrap.indent(then, " " * 4)
        return [
            f"  if (c_associated({var})) then",
            then,
            "  else",
            f"    {ptr} => null()",
            "  endif",
        ]

    def error_if(self, cond: str, else_: str = "") -> list[str]:
        """Add error handling code to the lines."""
        else_lines = []
        if else_:
            else_lines = ["else", textwrap.indent(else_, "  ")]

        if "err_flag" in self.routine.declarations and self.have_err_flag:
            return [
                f"  if ({cond}) then",
                "    call c_f_pointer(err_flag, f_err_flag_ptr)",
                "    f_err_flag_ptr = .true.",
                "    return",
                *else_lines,
                "  endif",
            ]

        return [f"  if ({cond}) return"]

    def native_fortran_argument_type(self) -> str:
        """Extract Fortran type from definition and clean it up."""
        typ = TypeInformation.from_line(self.arg.member.definition)

        name = typ.type
        if typ.kind:
            kind = typ.kind.replace("fgsl_double", "c_double")
            return f"{name}({kind})"
        return name

    @abstractmethod
    def get_declarations(self) -> list[str]:
        """Get the declarations for this argument."""

    @abstractmethod
    def get_input_conversion(self) -> list[str]:
        """Get the code to convert this argument from C to Fortran."""

    @abstractmethod
    def get_output_conversion(self) -> list[str]:
        """Get the code to convert this argument from Fortran to C."""

    def get_call_arg_name(self) -> str:
        """Get the name of this argument for use in the function call."""
        if self.custom_call_arg_name:
            return self.custom_call_arg_name
        if self.type_info.pointer and self.arg.full_type.type != "type":
            return f"{self.f_ptr_name}"
        return self.f_name


@dataclasses.dataclass
class FortranWrapperGeneralArrayAllocatableArgument(FortranWrapperArgument):
    """Handler for allocatable arrays of standard numerical/logical arguments."""

    @property
    def container_type(self) -> str:
        return f"{self.arg.type}_container_alloc"

    def get_declarations(self) -> list[str]:
        arg_ctype = "type(c_ptr), intent(in), value"
        arg_ftype = f"type({self.container_type}), pointer"

        return [
            f"  {arg_ctype} :: {self.c_name}",
            f"  {arg_ftype} :: {self.f_name}",
        ]

    def get_input_conversion(self) -> list[str]:
        result = [f"  !! container general array ({self.arg.full_type})", f"  nullify({self.f_name})"]
        code = f"  call c_f_pointer({self.c_name}, {self.f_name})"
        result.extend(self.if_block(f"c_associated({self.c_name})", code))
        self.custom_call_arg_name = f"{self.f_name}%data"
        return result

    def get_output_conversion(self) -> list[str]:
        return []


@dataclasses.dataclass
class FortranWrapperStringArrayAllocatableArgument(FortranWrapperArgument):
    """Handler for allocatable character arrays passed via container.

    When the dummy argument uses ``character(*)`` (assumed-length), a local
    variable with a fixed character length is needed because ``character(*)``
    is incompatible with the container's ``character(:)`` (deferred-length)
    component.  When the kind is ``:`` (deferred) or a fixed integer, the
    container data can be passed directly.
    """

    _DEFAULT_CHAR_LEN = 200

    @property
    def container_type(self) -> str:
        return "character_container_alloc"

    @property
    def local_name(self) -> str:
        return f"{self.f_name}_local"

    @property
    def needs_local_copy(self) -> bool:
        """Whether a local variable + copy is required.

        The container stores ``character(:)`` (deferred-length).  Passing
        this to ``character(*)`` or ``character(N)`` dummies is unreliable
        at runtime even when the compiler accepts it, because the
        deferred-length metadata does not propagate correctly.  Only
        ``character(:)`` dummies can receive the container data directly.
        """
        return self.type_info.kind != ":"

    @property
    def char_len(self) -> str:
        """Character length specifier for the local variable declaration."""
        kind = self.type_info.kind
        if kind is not None and kind not in ("*", ":"):
            return kind  # e.g., "40", "200"
        return str(self._DEFAULT_CHAR_LEN)

    def get_declarations(self) -> list[str]:
        arg_ctype = "type(c_ptr), intent(in), value"
        arg_ftype = f"type({self.container_type}), pointer"
        decls = [
            f"  {arg_ctype} :: {self.c_name}",
            f"  {arg_ftype} :: {self.f_name}",
        ]
        if self.needs_local_copy:
            decls.append(f"  character({self.char_len}), allocatable :: {self.local_name}(:)")
        return decls

    def get_input_conversion(self) -> list[str]:
        result = [f"  !! container character array ({self.arg.full_type})", f"  nullify({self.f_name})"]
        code = f"  call c_f_pointer({self.c_name}, {self.f_name})"
        result.extend(self.if_block(f"c_associated({self.c_name})", code))
        if self.needs_local_copy:
            self.custom_call_arg_name = self.local_name
            if not self.type_info.allocatable:
                # Non-allocatable dummy: pre-allocate local and copy in from the container
                result.extend(
                    [
                        # Fortran .and. does not short-circuit: nest to avoid dereferencing a null container
                        f"  if (associated({self.f_name})) then",
                        f"    if (allocated({self.f_name}%data)) then",
                        f"      allocate({self.local_name}, mold={self.f_name}%data)",
                        f"      {self.local_name} = {self.f_name}%data",
                        "    endif",
                        "  endif",
                    ]
                )
        else:
            self.custom_call_arg_name = f"{self.f_name}%data"
        return result

    def get_output_conversion(self) -> list[str]:
        if not self.needs_local_copy:
            return []
        return [
            "  !! copy allocatable character result into container",
            f"  if (associated({self.f_name})) then",
            f"    if (allocated({self.local_name})) then",
            f"      if (allocated({self.f_name}%data)) deallocate({self.f_name}%data)",
            f"      allocate({self.f_name}%data, source={self.local_name})",
            "    endif",
            "  endif",
        ]


@dataclasses.dataclass
class FortranWrapperGeneralArrayArgument(FortranWrapperArgument):
    """Handler for arrays of standard numerical/logical arguments."""

    def get_declarations(self) -> list[str]:
        arg_ftype = self.native_fortran_argument_type()
        arg_ctype = "type(array_descriptor_t), intent(in)"
        tf_type = change_attributes(self.arg.transform.fortran_type, add=["pointer"], remove=["value"])
        arg_ftype = change_attributes(arg_ftype, remove=["intent"])
        dims = ",".join(self.arg.array)

        if self.arg.is_dynamic_array:
            dims = ",".join([":"] * len(self.arg.array))
            arg_ftype = change_attributes(arg_ftype, add=["pointer"])
        return [
            f"  {arg_ctype} :: {self.c_name}",
            f"  {arg_ftype} :: {self.f_name}({dims})",
            f"  {tf_type} :: {self.f_ptr_name}(:)",
        ]

    @property
    def dims_calc(self) -> str:
        if len(self.arg.array) == 1:
            return f"{self.c_name}%dims(1)"
        return f"product({self.c_name}%dims(1:{self.c_name}%rank))"

    def get_input_conversion(self) -> list[str]:
        result = [f"  !! general array ({self.arg.full_type}) {self.arg.intent}"]
        dims_calc = f"[{self.dims_calc}]"

        arr = self.arg.array
        ptr_conv = f"call c_f_pointer({self.c_name}%data_ptr, {self.f_ptr_name}, {dims_calc})"

        set_null = f"{self.f_ptr_name} => null()"

        if self.intent == "out" or self.is_function_result:
            code = "! output-only"
        elif len(arr) == 1:
            if self.arg.is_dynamic_array:
                if self.arg.array[0].startswith("0"):
                    ptr = f"{self.f_name}(0:)"
                else:
                    ptr = self.f_name
                code = f"{ptr} => {self.f_ptr_name}"
                self.custom_call_arg_name = ptr
                # dynamic arrays are passed as pointers; so use f_name directly
                set_null = f"{self.f_name} => null()"
            else:
                code = f"{self.f_name} = {self.f_ptr_name}(:)"
        elif len(arr) == 2:
            code = f"call vec2mat({self.f_ptr_name}, {self.f_name})"
        elif len(arr) == 3:
            code = f"call vec2tensor({self.f_ptr_name}, {self.f_name})"
        else:
            raise NotImplementedError(f"{self.routine.name} {self.arg.c_name} {len(arr)}")

        code = "\n".join((ptr_conv, code))
        result.extend(self.if_then_else_block(f"c_associated({self.c_name}%data_ptr)", code, set_null))
        return result

    def get_output_conversion(self) -> list[str]:
        if self.intent != "out":
            return []

        result = [f"  ! {self.intent}: {self.f_name} {self.arg.full_type}"]
        arr = self.arg.array

        dims_calc = f"[{self.dims_calc}]"
        ptr_conv = f"call c_f_pointer({self.c_name}%data_ptr, {self.f_ptr_name}, {dims_calc})"

        if len(arr) == 1:
            code = textwrap.dedent(f"""\
                {ptr_conv}
                {self.f_ptr_name} = {self.f_name}(:)""")
        elif len(arr) == 2:
            # result.append(f"! TODO general output array 2D {self.arg}")
            code = textwrap.dedent(f"""\
                {self.f_ptr_name} = mat2vec({self.f_name}, {self.dims_calc})""")
        elif len(arr) == 3:
            # result.append(f"! TODO general output array 3D {self.arg}")
            code = textwrap.dedent(f"""\
                {self.f_ptr_name} = tensor2vec({self.f_name}, {self.dims_calc})""")
        else:
            raise NotImplementedError(len(arr))

        result.extend(self.if_block(f"c_associated({self.c_name}%data_ptr)", code))

        return result


@dataclasses.dataclass
class FortranWrapperGeneralArgument(FortranWrapperArgument):
    """Handler for standard numerical/logical arguments."""

    native_type_conversion: bool = False

    def get_declarations(self) -> list[str]:
        arg_ftype = self.native_fortran_argument_type()
        arg_ctype = "type(c_ptr), intent(in), value"
        tf_type = self.arg.transform.fortran_type
        extra_decls = []

        assert self.arg.member is not None
        pointer_type = change_attributes(tf_type, add=["pointer"], remove=["value", "target"])

        if self.intent == "out":
            arg_ftype = change_attributes(arg_ftype, add=[], remove=["value", "target", "pointer"])
            extra_decls.append(f"  {pointer_type} :: {self.f_ptr_name}")
        elif self.intent == "inout" or self.type_info.optional:
            if self.arg.type in {"logical", "real16"}:
                self.native_type_conversion = True
                native_type = self.arg.transform.fortran_native_type
                arg_ftype = f"{self.arg.transform.fortran_type}, pointer"
                extra_decls.append(f"  {native_type}, target :: {self.f_name}_native")
                extra_decls.append(f"  {native_type}, pointer :: {self.f_name}_native_ptr")
                self.custom_call_arg_name = f"{self.f_name}_native_ptr"
            else:
                self.custom_call_arg_name = self.f_ptr_name
                arg_ftype = tf_type
            extra_decls.append(f"  {pointer_type} :: {self.f_ptr_name}")
        elif self.type_info.pointer:
            self.custom_call_arg_name = self.f_name
            arg_ftype = change_attributes(arg_ftype, add=["pointer"], remove=["value", "target"])
        else:
            arg_ctype = self.arg.transform.fortran_type

        arg_ftype = change_attributes(arg_ftype, add=[], remove=["intent"])

        return [
            f"  {arg_ctype} :: {self.c_name}  ! {self.arg.full_type}",
            f"  {arg_ftype} :: {self.f_name}",
            *extra_decls,
        ]

    def get_input_conversion(self) -> list[str]:
        if self.is_function_result or (self.intent == "out" and not self.arg.is_optional):
            return []

        result = [f"  ! {self.intent}: {self.f_name} {self.arg.full_type}"]
        if self.native_type_conversion:
            parts = [
                self.c_f_ptr_conversion,
                f"{self.f_name}_native = {self.f_ptr_name}",
                f"{self.f_name}_native_ptr => {self.f_name}_native",
            ]
            result.extend(
                self.if_associated(
                    self.c_name,
                    f"{self.f_name}_native_ptr",
                    "\n".join(parts),
                )
            )
        elif self.type_info.optional or self.intent == "inout":
            result.extend(
                self.if_associated(
                    self.c_name,
                    self.f_ptr_name,
                    self.c_f_ptr_conversion,
                )
            )
        elif self.type_info.pointer:
            result.extend(
                self.if_associated(
                    self.c_name,
                    self.f_name,  # <--
                    f"call c_f_pointer({self.c_name}, {self.f_name})",
                )
            )
        else:
            result.append(f"  {self.f_name} = {self.c_name}")

        return result

    def get_output_conversion(self) -> list[str]:
        if self.intent == "in":
            return []

        result = [f"  ! {self.intent}: {self.f_name} {self.arg.full_type}"]

        if self.native_type_conversion:
            code = textwrap.dedent(f"""\
                {self.c_f_ptr_conversion}
                {self.f_ptr_name} = {self.f_name}_native""")
            result.extend(
                self.if_then_else_block(f"c_associated({self.c_name})", code, f"! {self.f_name} unset")
            )

        elif self.intent == "inout" or self.type_info.pointer:
            result.append(f"  ! no output conversion for {self.f_name}")
            # code = textwrap.dedent(f"""\
            #     {self.c_f_ptr_conversion}
            #     {self.f_ptr_name} = {self.f_name}""")
            # result.extend(self.if_block(f"c_associated({self.c_name})", code))

        else:
            result.append(f"  {self.c_f_ptr_conversion}")
            result.append(f"  {self.f_ptr_name} = {self.f_name}")

        return result


@dataclasses.dataclass
class FortranWrapperStringArgument(FortranWrapperArgument):
    """Handler for character/string arguments."""

    def get_declarations(self) -> list[str]:
        decls = [
            f"  type(c_ptr), intent(in), value :: {self.c_name}",
            f"  character(len=4096), target :: {self.f_name}",
            f"  character(kind=c_char), pointer :: {self.f_ptr_name}(:)",
            # NOTE: cannot use '=> null()' here as it turns it into an implicit 'save'? Weird...
        ]
        if self.type_info.optional:
            self.custom_call_arg_name = f"{self.f_name}_call_ptr"
            decls.append(f"  character(len=4096), pointer :: {self.f_name}_call_ptr")

        return decls

    def get_input_conversion(self) -> list[str]:
        if (self.intent == "out" and not self.arg.is_optional) or self.is_function_result:
            return []

        result = [f"  ! {self.intent}: {self.f_name} {self.arg.full_type}"]

        ptr_conv = f"call c_f_pointer({self.c_name}, {self.f_ptr_name}, [huge(0)])"
        if self.intent != "out":
            code = "\n".join(
                (
                    ptr_conv,
                    f"call to_f_str({self.f_ptr_name}, {self.f_name})",
                )
            )
        else:
            code = ptr_conv

        if self.type_info.optional:
            code = f"{code}\n{self.custom_call_arg_name} => {self.f_name}"
            assert self.custom_call_arg_name is not None
            result.extend(
                self.if_associated(
                    self.c_name,
                    self.custom_call_arg_name,
                    code,
                )
            )
        else:
            result.extend(self.error_if(f".not. c_associated({self.c_name})"))
            result.append(f"  call c_f_pointer({self.c_name}, {self.f_ptr_name}, [huge(0)])")
            if self.intent != "out":
                result.append(f"  call to_f_str({self.f_ptr_name}, {self.f_name})")

        return result

    def get_output_conversion(self) -> list[str]:
        if self.intent == "in":
            return []

        result = [f"  ! {self.intent}: {self.f_name} {self.arg.full_type}"]

        code = textwrap.dedent(f"""\
            call c_f_pointer({self.c_name}, {self.f_ptr_name}, [len_trim({self.f_name}) + 1])
            call to_c_str({self.f_name}, {self.f_ptr_name})""")

        if self.type_info.optional:
            result.extend(self.if_block(f"c_associated({self.c_name})", code))
        else:
            result.append(textwrap.indent(code, "  "))

        return result


@dataclasses.dataclass
class FortranWrapperTypeArgument(FortranWrapperArgument):
    """Handler for TYPE arguments (derived types)."""

    def get_declarations(self) -> list[str]:
        arg_ctype = self.arg.transform.fortran_type
        arg_ftype = change_attributes(self.native_fortran_argument_type(), add=["pointer"])

        return [
            f"  {arg_ctype} :: {self.c_name}  ! {self.arg.full_type}",
            f"  {arg_ftype} :: {self.f_name}",
        ]

    def get_input_conversion(self) -> list[str]:
        # if self.is_function_result:
        #     return []

        result = [f"  ! {self.intent}: {self.f_name} {self.arg.full_type}"]
        code = f"  call c_f_pointer({self.c_name}, {self.f_name})"

        if self.arg.is_optional:
            # An undefined pointer passed to an optional dummy may appear present
            result.append(f"  nullify({self.f_name})")
            result.extend(self.if_block(f"c_associated({self.c_name})", code))
        else:
            result.extend(self.error_if(f".not. c_associated({self.c_name})"))
            result.append(code)

        return result

    def get_output_conversion(self) -> list[str]:
        if self.intent != "out":
            return []
        res = [
            f"  ! {self.intent}: {self.f_name} {self.arg.full_type}",
        ]

        if self.type_info.pointer:
            res.append(f"  {self.c_name} = c_loc({self.f_name})")
        else:
            res.append(f"  ! TODO may require output conversion? {self.arg.full_type}")
        return res


@dataclasses.dataclass
class FortranWrapperTypeArrayAllocatableArgument(FortranWrapperTypeArgument):
    @property
    def container_type(self) -> str:
        return f"{self.type_info.kind}_container_alloc"

    def get_declarations(self) -> list[str]:
        arg_ctype = "type(c_ptr), intent(in), value"
        arg_ftype = f"type({self.container_type}), pointer"

        return [
            f"  {arg_ctype} :: {self.c_name}",
            f"  {arg_ftype} :: {self.f_name}",
        ]

    def get_input_conversion(self) -> list[str]:
        result = [f"  !! container type array ({self.arg.full_type})", f"  nullify({self.f_name})"]
        code = f"  call c_f_pointer({self.c_name}, {self.f_name})"
        result.extend(self.if_block(f"c_associated({self.c_name})", code))
        self.custom_call_arg_name = f"{self.f_name}%data"
        return result

    def get_output_conversion(self) -> list[str]:
        return []


@dataclasses.dataclass
class FortranWrapperTypeArrayArgument(FortranWrapperTypeArgument):
    def get_declarations(self) -> list[str]:
        arg_ctype = "type(array_descriptor_t), intent(in)"
        arg_ftype = f"type({self.type_info.kind}), pointer"

        return [
            f"  {arg_ctype} :: {self.c_name}",
            f"  {arg_ftype} :: {self.f_name}(:)",
            f"  {arg_ftype} :: {self.f_ptr_name}(:)",
        ]

    def get_input_conversion(self) -> list[str]:
        result = [f"  !! type array ({self.arg.full_type})"]
        dimensions = f"[{self.c_name}%dims(1)]"

        ptr_conv = f"call c_f_pointer({self.c_name}%data_ptr, {self.f_ptr_name}, {dimensions})"

        if self.arg.array and self.arg.array[0].startswith("0"):
            assign = f"{self.f_name}(0:) => {self.f_ptr_name}"
        else:
            assign = f"{self.f_name} => {self.f_ptr_name}"

        code = "\n".join((ptr_conv, assign))

        result.extend(
            self.if_then_else_block(
                f"c_associated({self.c_name}%data_ptr)",
                code,
                f"{self.f_name} => null()",
            )
        )
        return result

    def get_output_conversion(self) -> list[str]:
        if self.intent != "out":
            return []
        return [
            f"  ! {self.intent}: {self.f_name} {self.arg.full_type}",
            f"  ! TODO may require output conversion? {self.arg.full_type}",
        ]


def generate_fortran_routine_with_c_binding(routine: FortranRoutine) -> str:
    assert routine.docstring is not None
    lines = []
    structs = ctx().codegen_structs_by_name

    imports = {}
    for arg in routine.args:
        if arg.type == "type":
            module = structs[arg.kind].module
            imports.setdefault(module, set())
            imports[module].add(arg.member.kind)

    have_err_flag = any(arg.c_name == "err_flag" and arg.intent == "out" for arg in routine.args)
    arg_names = [arg.c_name for arg in routine.args]
    routine_and_args = f"fortran_{routine.name} ({', '.join(arg_names)})"

    lines.append(wrap_line(f"subroutine {routine_and_args} bind(c)"))

    lines.append("  use array_desc_mod")
    for module, imps in imports.items():
        lines.append(f"  use {module}, only: " + ", ".join(sorted(imps)))

    handlers = [FortranWrapperArgument.from_arg(arg, routine, lines, have_err_flag) for arg in routine.args]

    lines.append("  implicit none")

    by_intent = {"in": [], "out": [], "inout": []}
    for handler in handlers:
        by_intent[handler.intent].extend(handler.get_declarations())

    for intent, defns in by_intent.items():
        if defns:
            lines.extend([f"  ! ** {intent.capitalize()} parameters **", *defns])

    lines.append("  ! ** End of parameters **")

    for handler in handlers:
        lines.extend(handler.get_input_conversion())

    # required_args = [handler for handler in handlers if not handler.arg.is_optional]
    # optional_args = [handler for handler in handlers if handler.arg.is_optional]
    # optional_combinations = []
    # for i in range(len(optional_args), -1, -1):
    #     optional_combinations.extend([list(combo) for combo in combinations(optional_args, i)])
    #
    handlers_by_name = {handler.arg.c_name: handler for handler in handlers}

    # bmad_arg_names = {
    #     arg.c_name: decl for decl, arg in zip(routine.arg_names_with_result, routine.args, strict=True)
    # }

    def get_f_args(arg_handlers: list[FortranWrapperArgument]):
        for handler in arg_handlers:
            name = handler.c_name
            if name == routine.result_name:
                continue
            # TODO: note, we used to call using 'kwarg=value' syntax,
            # but it can be problematic when using overloads.
            # is there a reason to go back?
            #
            # decl = bmad_arg_names[name]
            # yield f"{decl}=" + handler.get_call_arg_name()
            yield handler.get_call_arg_name()

    def add_call(f_args: str, indent: str = "  "):
        if routine.result_name:
            f_to_c_name = get_params().c_side_name_translation
            res_name = f_to_c_name.get(routine.result_name, routine.result_name)
            resh = handlers_by_name[res_name]
            res = resh.custom_call_arg_name or f"f_{routine.result_name}"
            if resh.type_info.pointer:
                eq = "=>"
            else:
                eq = "="
            lines.append(wrap_line(f"{res} {eq} {routine.overloaded_name}({f_args})", indent=indent))
        else:
            lines.append(wrap_line(f"call {routine.overloaded_name}({f_args})", indent=indent))

    f_args = ", ".join(get_f_args(handlers))
    add_call(f_args, indent="  ")

    for handler in handlers:
        lines.extend(handler.get_output_conversion())

    lines.append("end subroutine")
    return "\n".join(lines)
