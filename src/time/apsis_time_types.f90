module apsis_time_types
  use apsis_kinds, only: i32, r64
  implicit none
  private

  integer(i32), parameter, public :: time_scale_unknown = 0_i32
  integer(i32), parameter, public :: time_scale_utc = 1_i32
  integer(i32), parameter, public :: time_scale_tai = 2_i32
  integer(i32), parameter, public :: time_scale_tt = 3_i32
  integer(i32), parameter, public :: time_scale_ut1 = 4_i32
  integer(i32), parameter, public :: time_scale_tcg = 5_i32
  integer(i32), parameter, public :: time_scale_tdb = 6_i32
  integer(i32), parameter, public :: time_scale_tcb = 7_i32

  type, public :: two_part_jd_t
    real(r64) :: part1 = 0.0_r64
    real(r64) :: part2 = 0.0_r64
  contains
    procedure :: normalized
    procedure :: value
  end type two_part_jd_t

  type, public :: epoch_t
    type(two_part_jd_t) :: jd
    integer(i32) :: scale = time_scale_unknown
  contains
    procedure :: has_known_scale
  end type epoch_t

  public :: make_epoch

contains

  pure function make_epoch(part1, part2, scale) result(epoch)
    real(r64), intent(in) :: part1
    real(r64), intent(in) :: part2
    integer(i32), intent(in) :: scale
    type(epoch_t) :: epoch

    epoch%jd%part1 = part1
    epoch%jd%part2 = part2
    epoch%scale = scale
  end function make_epoch

  pure function normalized(self) result(jd)
    class(two_part_jd_t), intent(in) :: self
    type(two_part_jd_t) :: jd
    real(r64) :: whole_days

    whole_days = anint(self%part2)
    jd%part1 = self%part1 + whole_days
    jd%part2 = self%part2 - whole_days
  end function normalized

  pure real(r64) function value(self)
    class(two_part_jd_t), intent(in) :: self

    value = self%part1 + self%part2
  end function value

  pure logical function has_known_scale(self)
    class(epoch_t), intent(in) :: self

    has_known_scale = self%scale >= time_scale_utc .and. &
                      self%scale <= time_scale_tcb
  end function has_known_scale

end module apsis_time_types
