module ${module_name}

use bmad_interface
use bmad_struct
use fortran_cpp_utils
use precision_def ! , only: global_com, rp

use bmad_struct_proxy_mod
use array_desc_mod
use shim_util_mod

! ${use_lines}

use, intrinsic :: iso_c_binding

implicit none

contains

! ${routines}

end module ${module_name}
