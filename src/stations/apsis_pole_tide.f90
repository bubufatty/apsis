! IERS Conventions (2010), updated Chapter 7 text published after the
! 2018-12-28 secular-pole revision, equations (21), (25), and (26)-(28).
! This independently named Apsis implementation does not use the withdrawn
! IERS conventional mean-pole software.
module apsis_pole_tide
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use apsis_kinds, only: r64
  use apsis_polar_wobble, only: iers2018_polar_wobble, polar_wobble_result_t
  use apsis_status, only: operation_status_t, status_invalid_argument, &
                              status_ok
  use apsis_time_types, only: epoch_t, time_scale_utc
  implicit none
  private

  character(len=*), parameter, public :: iers_pole_tide_source_uri = &
      "https://iers-conventions.obspm.fr/content/chapter7/icc7.pdf"
  character(len=*), parameter, public :: iers_pole_tide_source_sha256 = &
      "FFE8FFB13C8BBC3B07AC298F458FCBB564974377B165FB93921A05BB0D55043D"
  character(len=*), parameter, public :: iers_pole_tide_model = &
      "IERS Conventions 2010 updated Chapter 7; 2018 secular pole"

  real(r64), parameter :: millimetres_to_metres = 1.0e-3_r64

  type, public :: pole_tide_result_t
    real(r64) :: displacement_m(3) = 0.0_r64
    real(r64) :: local_up_north_east_m(3) = 0.0_r64
    real(r64) :: secular_pole_arcseconds(2) = 0.0_r64
    real(r64) :: wobble_arcseconds(2) = 0.0_r64
    character(len=len(iers_pole_tide_model)) :: model = iers_pole_tide_model
    character(len=64) :: source_sha256 = iers_pole_tide_source_sha256
    type(operation_status_t) :: status
    logical :: has_value = .false.
  end type pole_tide_result_t

  type, public :: pole_tide_batch_result_t
    real(r64), allocatable :: displacement_m(:, :)
    real(r64), allocatable :: local_up_north_east_m(:, :)
    real(r64), allocatable :: secular_pole_arcseconds(:, :)
    real(r64), allocatable :: wobble_arcseconds(:, :)
    character(len=len(iers_pole_tide_model)) :: model = iers_pole_tide_model
    character(len=64) :: source_sha256 = iers_pole_tide_source_sha256
    type(operation_status_t) :: status
    logical :: has_value = .false.
  end type pole_tide_batch_result_t

  public :: iers2010_solid_earth_pole_tide
  public :: iers2010_solid_earth_pole_tide_batch

contains

  pure function iers2010_solid_earth_pole_tide( &
      station_itrs_m, xp_radians, yp_radians, utc) result(result)
    real(r64), intent(in) :: station_itrs_m(3)
    real(r64), intent(in) :: xp_radians
    real(r64), intent(in) :: yp_radians
    type(epoch_t), intent(in) :: utc
    type(pole_tide_result_t) :: result
    real(r64) :: horizontal
    real(r64) :: radius
    real(r64) :: colatitude
    real(r64) :: longitude
    real(r64) :: combination
    real(r64) :: quadrature
    real(r64) :: south_mm
    real(r64) :: east_mm
    real(r64) :: up_mm
    real(r64) :: local_south_east_up_m(3)
    real(r64) :: local_from_itrs(3, 3)
    type(polar_wobble_result_t) :: wobble

    if (utc%scale /= time_scale_utc) then
      call fail(result, "solid Earth pole tide requires a UTC epoch")
      return
    end if
    if (.not. all(ieee_is_finite(station_itrs_m))) then
      call fail(result, "pole-tide station must be finite")
      return
    end if

    radius = norm2(station_itrs_m)
    horizontal = norm2(station_itrs_m(1:2))
    if (radius <= 0.0_r64 .or. horizontal <= 0.0_r64) then
      call fail(result, "pole-tide station geometry is invalid")
      return
    end if

    wobble = iers2018_polar_wobble(xp_radians, yp_radians, utc)
    if (.not. wobble%has_value) then
      result%status = wobble%status
      return
    end if
    result%secular_pole_arcseconds = wobble%secular_pole_arcseconds
    result%wobble_arcseconds = wobble%wobble_arcseconds

    colatitude = atan2(horizontal, station_itrs_m(3))
    longitude = atan2(station_itrs_m(2), station_itrs_m(1))
    combination = result%wobble_arcseconds(1) * cos(longitude) + &
                  result%wobble_arcseconds(2) * sin(longitude)
    quadrature = result%wobble_arcseconds(1) * sin(longitude) - &
                 result%wobble_arcseconds(2) * cos(longitude)

    south_mm = -9.0_r64 * cos(2.0_r64 * colatitude) * combination
    east_mm = 9.0_r64 * cos(colatitude) * quadrature
    up_mm = -33.0_r64 * sin(2.0_r64 * colatitude) * combination
    local_south_east_up_m = millimetres_to_metres * &
                            [south_mm, east_mm, up_mm]

    local_from_itrs(1, :) = [ &
        cos(colatitude) * cos(longitude), &
        cos(colatitude) * sin(longitude), -sin(colatitude)]
    local_from_itrs(2, :) = [-sin(longitude), cos(longitude), 0.0_r64]
    local_from_itrs(3, :) = [ &
        sin(colatitude) * cos(longitude), &
        sin(colatitude) * sin(longitude), cos(colatitude)]
    result%displacement_m = matmul( &
        transpose(local_from_itrs), local_south_east_up_m)
    result%local_up_north_east_m = [ &
        local_south_east_up_m(3), -local_south_east_up_m(1), &
        local_south_east_up_m(2)]
    result%status%code = status_ok
    result%status%message = "ok"
    result%has_value = .true.
  end function iers2010_solid_earth_pole_tide

  function iers2010_solid_earth_pole_tide_batch( &
      station_itrs_m, xp_radians, yp_radians, utc) result(result)
    real(r64), intent(in) :: station_itrs_m(:, :)
    real(r64), intent(in) :: xp_radians(:)
    real(r64), intent(in) :: yp_radians(:)
    type(epoch_t), intent(in) :: utc(:)
    type(pole_tide_batch_result_t) :: result
    type(pole_tide_result_t), allocatable :: scalar(:)
    integer :: allocation_status, count, index

    if (size(station_itrs_m, 1) /= 3 .or. &
        size(station_itrs_m, 2) /= size(utc) .or. &
        size(xp_radians) /= size(utc) .or. &
        size(yp_radians) /= size(utc) .or. size(utc) <= 0) then
      call fail_batch(result, &
          "pole-tide batches require positions (3,n), xp/yp (n), and UTC (n)", &
          status_invalid_argument)
      return
    end if
    if (.not. all(ieee_is_finite(station_itrs_m)) .or. &
        .not. all(ieee_is_finite(xp_radians)) .or. &
        .not. all(ieee_is_finite(yp_radians))) then
      call fail_batch(result, "pole-tide batch inputs must be finite", &
          status_invalid_argument)
      return
    end if

    count = size(utc)
    allocate(scalar(count), result%displacement_m(3, count), &
        result%local_up_north_east_m(3, count), &
        result%secular_pole_arcseconds(2, count), &
        result%wobble_arcseconds(2, count), stat=allocation_status)
    if (allocation_status /= 0) then
      call fail_batch(result, "cannot allocate pole-tide batch", &
          status_invalid_argument)
      return
    end if

    do concurrent (index = 1:count)
      scalar(index) = iers2010_solid_earth_pole_tide( &
          station_itrs_m(:, index), xp_radians(index), yp_radians(index), &
          utc(index))
    end do
    do index = 1, count
      if (.not. scalar(index)%has_value) then
        if (allocated(scalar(index)%status%message)) then
          call fail_batch(result, scalar(index)%status%message, &
              scalar(index)%status%code)
        else
          call fail_batch(result, "pole-tide batch evaluation failed", &
              status_invalid_argument)
        end if
        return
      end if
    end do
    do concurrent (index = 1:count)
      result%displacement_m(:, index) = scalar(index)%displacement_m
      result%local_up_north_east_m(:, index) = &
          scalar(index)%local_up_north_east_m
      result%secular_pole_arcseconds(:, index) = &
          scalar(index)%secular_pole_arcseconds
      result%wobble_arcseconds(:, index) = scalar(index)%wobble_arcseconds
    end do
    result%status%code = status_ok
    result%status%message = "ok"
    result%has_value = .true.
  end function iers2010_solid_earth_pole_tide_batch

  pure subroutine fail(result, message)
    type(pole_tide_result_t), intent(inout) :: result
    character(len=*), intent(in) :: message

    result%status%code = status_invalid_argument
    result%status%message = message
    result%has_value = .false.
  end subroutine fail

  subroutine fail_batch(result, message, code)
    type(pole_tide_batch_result_t), intent(inout) :: result
    character(len=*), intent(in) :: message
    integer, intent(in) :: code

    if (allocated(result%displacement_m)) deallocate(result%displacement_m)
    if (allocated(result%local_up_north_east_m)) &
        deallocate(result%local_up_north_east_m)
    if (allocated(result%secular_pole_arcseconds)) &
        deallocate(result%secular_pole_arcseconds)
    if (allocated(result%wobble_arcseconds)) &
        deallocate(result%wobble_arcseconds)
    result%status%code = code
    result%status%message = message
    result%has_value = .false.
  end subroutine fail_batch

end module apsis_pole_tide
