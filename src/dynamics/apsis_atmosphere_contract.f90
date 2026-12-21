module apsis_atmosphere_contract
  !! Typed SI-facing contract for empirical neutral-atmosphere providers.
  !!
  !! The NRLMSIS 2.1 backend accepts calendar/day-of-year and legacy driver
  !! units.  This module performs that boundary conversion from Apsis's UTC
  !! epoch and geodetic SI/radian inputs.  It deliberately does not contain a
  !! density approximation or a copied model implementation.
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use apsis_kinds, only: i32, r64
  use apsis_status, only: operation_status_t, status_invalid_argument, &
                              status_invalid_data, status_ok
  use apsis_time_service, only: calendar_result_t, utc_to_calendar
  use apsis_time_types, only: epoch_t, time_scale_utc
  implicit none
  private

  real(r64), parameter :: pi = acos(-1.0_r64)
  real(r64), parameter :: radians_to_degrees = 180.0_r64 / pi
  real(r64), parameter :: seconds_per_day = 86400.0_r64
  real(r64), parameter :: metres_per_kilometre = 1000.0_r64
  real(r64), parameter :: nanoseconds_per_second = 1.0e9_r64
  real(r64), parameter :: minimum_atmosphere_altitude_m = -2000.0_r64
  real(r64), parameter, public :: maximum_atmosphere_altitude_m = 2.0e6_r64

  integer(i32), parameter, public :: atmosphere_species_h = 1_i32
  integer(i32), parameter, public :: atmosphere_species_he = 2_i32
  integer(i32), parameter, public :: atmosphere_species_n = 3_i32
  integer(i32), parameter, public :: atmosphere_species_o = 4_i32
  integer(i32), parameter, public :: atmosphere_species_n2 = 5_i32
  integer(i32), parameter, public :: atmosphere_species_o2 = 6_i32
  integer(i32), parameter, public :: atmosphere_species_ar = 7_i32
  integer(i32), parameter, public :: atmosphere_species_anomalous_o = 8_i32
  integer(i32), parameter, public :: atmosphere_species_no = 9_i32
  integer(i32), parameter, public :: atmosphere_species_count = 9_i32

  type, public :: atmosphere_driver_t
    !! Solar and geomagnetic drivers in the units used by MSIS.
    real(r64) :: f107_previous_day_sfu = 0.0_r64
    real(r64) :: f107_81_day_sfu = 0.0_r64
    real(r64) :: ap_daily = 0.0_r64
    !! AP(2:7): current 3-hour Ap, then 3/6/9-hour lags and the
    !! 12--33-hour and 36--57-hour eight-sample means.
    real(r64) :: ap_history(6) = 0.0_r64
    logical :: has_ap_history = .false.
  end type atmosphere_driver_t

  type, public :: atmosphere_geodetic_point_t
    !! Geodetic point in SI/radian units. Longitude is normalized at output.
    real(r64) :: altitude_m = 0.0_r64
    real(r64) :: latitude_rad = 0.0_r64
    real(r64) :: longitude_rad = 0.0_r64
  end type atmosphere_geodetic_point_t

  type, public :: nrlmsis21_request_t
    !! Exact scalar request expected by an NRLMSIS 2.1 adapter.
    integer(i32) :: year = 0_i32
    integer(i32) :: day_of_year = 0_i32
    real(r64) :: seconds_of_day = 0.0_r64
    real(r64) :: altitude_km = 0.0_r64
    real(r64) :: latitude_deg = 0.0_r64
    real(r64) :: longitude_deg = 0.0_r64
    real(r64) :: local_apparent_solar_time_hours = 0.0_r64
    real(r64) :: f107_previous_day_sfu = 0.0_r64
    real(r64) :: f107_81_day_sfu = 0.0_r64
    real(r64) :: ap_daily = 0.0_r64
    !! AP(2:7): current 3-hour Ap, then 3/6/9-hour lags and the
    !! 12--33-hour and 36--57-hour eight-sample means.
    real(r64) :: ap_history(6) = 0.0_r64
    logical :: has_ap_history = .false.
    type(operation_status_t) :: status
    logical :: has_value = .false.
  end type nrlmsis21_request_t

  type, public :: atmosphere_density_result_t
    !! SI output values, independent of the upstream model's legacy units.
    real(r64) :: number_density_m3(atmosphere_species_count) = 0.0_r64
    real(r64) :: mass_density_kg_m3 = 0.0_r64
    real(r64) :: exospheric_temperature_K = 0.0_r64
    real(r64) :: neutral_temperature_K = 0.0_r64
    type(operation_status_t) :: status
    logical :: has_value = .false.
  end type atmosphere_density_result_t

  public :: make_nrlmsis21_request
  public :: nrlmsis21_request_is_valid
  public :: normalize_longitude_radians

contains

  function make_nrlmsis21_request(utc, point, drivers) result(result)
    type(epoch_t), intent(in) :: utc
    type(atmosphere_geodetic_point_t), intent(in) :: point
    type(atmosphere_driver_t), intent(in) :: drivers
    type(nrlmsis21_request_t) :: result
    type(calendar_result_t) :: calendar
    real(r64) :: fractional_second
    real(r64) :: normalized_longitude_rad
    real(r64) :: universal_time_hours
    integer(i32) :: day_of_year

    if (utc%scale /= time_scale_utc) then
      call fail(result, "NRLMSIS request requires a UTC epoch")
      return
    end if
    if (.not. valid_point(point)) then
      call fail(result, "atmosphere geodetic point is outside its domain")
      return
    end if
    if (.not. valid_drivers(drivers)) then
      call fail(result, "atmosphere drivers must be finite and non-negative")
      return
    end if

    calendar = utc_to_calendar(utc, 9_i32)
    if (.not. calendar%has_value) then
      result%status = calendar%status
      return
    end if
    day_of_year = day_number(calendar%year, calendar%month, calendar%day)
    if (day_of_year < 1_i32 .or. day_of_year > days_in_year(calendar%year)) then
      call fail(result, "SOFA returned an invalid day of year", &
                status_invalid_data)
      return
    end if

    fractional_second = real(calendar%fraction, r64) / nanoseconds_per_second
    result%year = calendar%year
    result%day_of_year = day_of_year
    result%seconds_of_day = real(calendar%hour, r64) * 3600.0_r64 + &
                            real(calendar%minute, r64) * 60.0_r64 + &
                            real(calendar%second, r64) + fractional_second
    result%altitude_km = point%altitude_m / metres_per_kilometre
    result%latitude_deg = point%latitude_rad * radians_to_degrees
    normalized_longitude_rad = normalize_longitude_radians(point%longitude_rad)
    result%longitude_deg = normalized_longitude_rad * radians_to_degrees
    universal_time_hours = result%seconds_of_day / 3600.0_r64
    result%local_apparent_solar_time_hours = modulo( &
        universal_time_hours + result%longitude_deg / 15.0_r64, 24.0_r64)
    result%f107_previous_day_sfu = drivers%f107_previous_day_sfu
    result%f107_81_day_sfu = drivers%f107_81_day_sfu
    result%ap_daily = drivers%ap_daily
    result%has_ap_history = drivers%has_ap_history
    if (drivers%has_ap_history) then
      result%ap_history = drivers%ap_history
    else
      result%ap_history = 0.0_r64
    end if
    result%status%code = status_ok
    result%status%message = "ok"
    result%has_value = .true.
  end function make_nrlmsis21_request

  pure real(r64) function normalize_longitude_radians(longitude_rad)
    real(r64), intent(in) :: longitude_rad

    normalize_longitude_radians = modulo(longitude_rad + pi, 2.0_r64 * pi) - pi
  end function normalize_longitude_radians

  pure logical function nrlmsis21_request_is_valid(request)
    !! Revalidate a public request before it reaches an external evaluator.
    !!
    !! ``nrlmsis21_request_t`` is intentionally a transparent interchange
    !! value, so callers may alter one after SOFA created it.  This guard
    !! preserves the UTC-calendar, geodetic, and driver contract at every
    !! provider boundary without recomputing an epoch or a reference frame.
    type(nrlmsis21_request_t), intent(in) :: request

    nrlmsis21_request_is_valid = request%has_value .and. &
        request%status%code == status_ok .and. request%year >= 1_i32 .and. &
        request%day_of_year >= 1_i32 .and. &
        request%day_of_year <= days_in_year(request%year) .and. &
        all(ieee_is_finite([request%seconds_of_day, request%altitude_km, &
            request%latitude_deg, request%longitude_deg, &
            request%local_apparent_solar_time_hours, &
            request%f107_previous_day_sfu, request%f107_81_day_sfu, &
            request%ap_daily])) .and. &
        request%seconds_of_day >= 0.0_r64 .and. &
        request%seconds_of_day <= seconds_per_day .and. &
        request%altitude_km >= minimum_atmosphere_altitude_m / &
            metres_per_kilometre .and. &
        request%altitude_km <= maximum_atmosphere_altitude_m / &
            metres_per_kilometre .and. &
        abs(request%latitude_deg) <= 90.0_r64 .and. &
        request%longitude_deg >= -180.0_r64 .and. &
        request%longitude_deg < 180.0_r64 .and. &
        request%local_apparent_solar_time_hours >= 0.0_r64 .and. &
        request%local_apparent_solar_time_hours < 24.0_r64 .and. &
        request%f107_previous_day_sfu >= 0.0_r64 .and. &
        request%f107_81_day_sfu >= 0.0_r64 .and. &
        request%ap_daily >= 0.0_r64
    if (request%has_ap_history) then
      nrlmsis21_request_is_valid = nrlmsis21_request_is_valid .and. &
          all(ieee_is_finite(request%ap_history)) .and. &
          all(request%ap_history >= 0.0_r64)
    end if
  end function nrlmsis21_request_is_valid

  pure logical function valid_point(point)
    type(atmosphere_geodetic_point_t), intent(in) :: point

    valid_point = all(ieee_is_finite([point%altitude_m, point%latitude_rad, &
                                      point%longitude_rad])) .and. &
                  point%altitude_m >= minimum_atmosphere_altitude_m .and. &
                  point%altitude_m <= maximum_atmosphere_altitude_m .and. &
                  abs(point%latitude_rad) <= 0.5_r64 * pi .and. &
                  abs(point%longitude_rad) <= 1.0e6_r64
  end function valid_point

  pure logical function valid_drivers(drivers)
    type(atmosphere_driver_t), intent(in) :: drivers

    valid_drivers = ieee_is_finite(drivers%f107_previous_day_sfu) .and. &
                    ieee_is_finite(drivers%f107_81_day_sfu) .and. &
                    ieee_is_finite(drivers%ap_daily) .and. &
                    drivers%f107_previous_day_sfu >= 0.0_r64 .and. &
                    drivers%f107_81_day_sfu >= 0.0_r64 .and. &
                    drivers%ap_daily >= 0.0_r64
    if (drivers%has_ap_history) then
      valid_drivers = valid_drivers .and. &
                      all(ieee_is_finite(drivers%ap_history)) .and. &
                      all(drivers%ap_history >= 0.0_r64)
    end if
  end function valid_drivers

  pure integer(i32) function day_number(year, month, day)
    integer(i32), intent(in) :: year
    integer(i32), intent(in) :: month
    integer(i32), intent(in) :: day
    integer(i32), parameter :: month_offsets(12) = [0_i32, 31_i32, 59_i32, &
        90_i32, 120_i32, 151_i32, 181_i32, 212_i32, 243_i32, 273_i32, &
        304_i32, 334_i32]

    day_number = month_offsets(month) + day
    if (month > 2_i32 .and. is_leap_year(year)) day_number = day_number + 1_i32
  end function day_number

  pure integer(i32) function days_in_year(year)
    integer(i32), intent(in) :: year

    days_in_year = 365_i32
    if (is_leap_year(year)) days_in_year = 366_i32
  end function days_in_year

  pure logical function is_leap_year(year)
    integer(i32), intent(in) :: year

    is_leap_year = modulo(year, 4_i32) == 0_i32 .and. &
                   (modulo(year, 100_i32) /= 0_i32 .or. &
                    modulo(year, 400_i32) == 0_i32)
  end function is_leap_year

  subroutine fail(result, message, code)
    type(nrlmsis21_request_t), intent(inout) :: result
    character(len=*), intent(in) :: message
    integer(i32), intent(in), optional :: code

    result = nrlmsis21_request_t()
    result%status%code = status_invalid_argument
    if (present(code)) result%status%code = code
    result%status%message = message
  end subroutine fail

end module apsis_atmosphere_contract
