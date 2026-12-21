module apsis_status
  use apsis_kinds, only: i32
  implicit none
  private

  integer(i32), parameter, public :: status_ok = 0_i32
  integer(i32), parameter, public :: status_invalid_argument = 1_i32
  integer(i32), parameter, public :: status_missing_data = 2_i32
  integer(i32), parameter, public :: status_invalid_data = 3_i32
  integer(i32), parameter, public :: status_outside_validity = 4_i32

  type, public :: operation_status_t
    integer(i32) :: code = status_ok
    character(len=:), allocatable :: message
  contains
    procedure :: is_ok
  end type operation_status_t

contains

  pure logical function is_ok(self)
    class(operation_status_t), intent(in) :: self

    is_ok = self%code == status_ok
  end function is_ok

end module apsis_status
