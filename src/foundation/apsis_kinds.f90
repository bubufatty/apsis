module apsis_kinds
  use, intrinsic :: iso_fortran_env, only: int32, int64, real64
  implicit none
  private

  integer, parameter, public :: i32 = int32
  integer, parameter, public :: i64 = int64
  integer, parameter, public :: r64 = real64
end module apsis_kinds
