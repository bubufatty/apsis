! IERS Conventions (2010), updated Chapter 7, equations (21) and (25).
! Shared instantaneous-polar-motion convention for pole-tide models.
module apsis_polar_wobble
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use apsis_kinds, only: r64
  use apsis_status, only: operation_status_t, status_invalid_argument, &
                              status_ok
  use apsis_time_types, only: epoch_t, time_scale_utc
  implicit none
  private

  real(r64), parameter :: pi = acos(-1.0_r64)
  real(r64), parameter :: arcseconds_to_radians = &
      pi / (180.0_r64 * 3600.0_r64)
  real(r64), parameter :: radians_to_arcseconds = 1.0_r64 / arcseconds_to_radians
  real(r64), parameter :: milliarcseconds_to_arcseconds = 1.0e-3_r64
  real(r64), parameter :: jd_j2000 = 2451545.0_r64
  real(r64), parameter :: days_per_julian_year = 365.25_r64
  real(r64), parameter :: maximum_polar_motion_radians = 1.0e-3_r64

  type, public :: polar_wobble_result_t
    real(r64) :: secular_pole_arcseconds(2) = 0.0_r64
    real(r64) :: wobble_arcseconds(2) = 0.0_r64
    real(r64) :: wobble_radians(2) = 0.0_r64
    type(operation_status_t) :: status
    logical :: has_value = .false.
  end type polar_wobble_result_t

  public :: iers2018_polar_wobble

contains

  pure function iers2018_polar_wobble(xp_radians, yp_radians, utc) &
      result(result)
    real(r64), intent(in) :: xp_radians
    real(r64), intent(in) :: yp_radians
    type(epoch_t), intent(in) :: utc
    type(polar_wobble_result_t) :: result
    real(r64) :: decimal_year

    if (utc%scale /= time_scale_utc) then
      call fail(result, "polar wobble requires a UTC epoch")
      return
    end if
    if (.not. ieee_is_finite(utc%jd%part1) .or. &
        .not. ieee_is_finite(utc%jd%part2)) then
      call fail(result, "polar wobble UTC epoch must be finite")
      return
    end if
    if (.not. ieee_is_finite(xp_radians) .or. &
        .not. ieee_is_finite(yp_radians)) then
      call fail(result, "polar wobble polar motion must be finite")
      return
    end if
    if (max(abs(xp_radians), abs(yp_radians)) > &
        maximum_polar_motion_radians) then
      call fail(result, "polar motion is outside the pole-tide model domain")
      return
    end if

    decimal_year = 2000.0_r64 + &
        ((utc%jd%part1 - jd_j2000) + utc%jd%part2) / &
        days_per_julian_year
    result%secular_pole_arcseconds = milliarcseconds_to_arcseconds * [ &
        55.0_r64 + 1.677_r64 * (decimal_year - 2000.0_r64), &
        320.5_r64 + 3.460_r64 * (decimal_year - 2000.0_r64)]
    result%wobble_arcseconds = [ &
        xp_radians * radians_to_arcseconds - &
            result%secular_pole_arcseconds(1), &
       -(yp_radians * radians_to_arcseconds - &
            result%secular_pole_arcseconds(2))]
    result%wobble_radians = result%wobble_arcseconds * arcseconds_to_radians
    result%status%code = status_ok
    result%status%message = "ok"
    result%has_value = .true.
  end function iers2018_polar_wobble

  pure subroutine fail(result, message)
    type(polar_wobble_result_t), intent(inout) :: result
    character(len=*), intent(in) :: message

    result%status%code = status_invalid_argument
    result%status%message = message
    result%has_value = .false.
  end subroutine fail

end module apsis_polar_wobble
