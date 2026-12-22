! Apsis derived work based on the IERS Conventions software routines
! DEHANTTIDEINEL, ST1IDIU, ST1ISEM, ST1L1, STEP2DIU, and STEP2LON.
! This is not software distributed by or endorsed by the IERS Conventions
! Center. The original routine names have been changed; fixed-form DATA
! statements are represented by typed parameter arrays; dot_product, norm2,
! array expressions, matmul, and sum replace utility routines and scalar
! accumulation loops. The embedded CAL2JD and DAT copies are not used:
! Apsis obtains TT from UTC through the bundled IAU SOFA Fortran routines.
module apsis_solid_earth_tide
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use apsis_kinds, only: i32, r64
  use apsis_status, only: operation_status_t, status_invalid_argument, &
                              status_invalid_data, status_ok
  use apsis_time_service, only: calendar_result_t, tai_to_tt, &
                                    time_conversion_result_t, &
                                    utc_to_calendar, utc_to_tai
  use apsis_time_types, only: epoch_t, time_scale_utc
  implicit none
  private

  character(len=*), parameter, public :: iers_dehanttideinel_source_uri = &
      "https://iers-conventions.obspm.fr/content/chapter7/software/dehanttideinel/DEHANTTIDEINEL.F"
  character(len=*), parameter, public :: iers_dehanttideinel_source_sha256 = &
      "BC6039A1704761881BB785CE44CE084EA82783107FF64C576E69155A4914E2CB"
  character(len=*), parameter, public :: iers_st1idiu_source_sha256 = &
      "D2976B8B76BE8DD1D57E57A8D6B48F5764676126515BADA3592753A07D3ACD1E"
  character(len=*), parameter, public :: iers_st1isem_source_sha256 = &
      "EFDF284BD977826A1F4AEA4C79C5DBD0C38FC1C403A2376010048B511A11F2C6"
  character(len=*), parameter, public :: iers_st1l1_source_sha256 = &
      "B1DFD0E797A3CE950631AD7DBBF5F576BF6B58DC515688253A3D84CA059BC282"
  character(len=*), parameter, public :: iers_step2diu_source_sha256 = &
      "898C70D4B8D50E09E0C717C911C4117B3AD1CA4996D369C258B68D00EA3A5674"
  character(len=*), parameter, public :: iers_step2lon_source_sha256 = &
      "F9D3BF0317222986D22E53557020BB13A6FBB90F8E3C9915137DA6184D82813A"

  real(r64), parameter :: pi = acos(-1.0_r64)
  real(r64), parameter :: degrees_to_radians = pi / 180.0_r64
  real(r64), parameter :: jd_j2000 = 2451545.0_r64
  real(r64), parameter :: days_per_julian_century = 36525.0_r64
  real(r64), parameter :: earth_equatorial_radius_m = 6378136.6_r64
  real(r64), parameter :: sun_earth_mass_ratio = 332946.0482_r64
  real(r64), parameter :: moon_earth_mass_ratio = 0.0123000371_r64
  real(r64), parameter :: h20 = 0.6078_r64
  real(r64), parameter :: l20 = 0.0847_r64
  real(r64), parameter :: h3 = 0.292_r64
  real(r64), parameter :: l3 = 0.015_r64

  integer, parameter :: diurnal_term_count = 31
  integer, parameter :: diurnal_multipliers(5, diurnal_term_count) = &
      reshape([ &
      -3,  0,  2,  0,  0,  -3,  2,  0,  0,  0, &
      -2,  0,  1, -1,  0,  -2,  0,  1,  0,  0, &
      -2,  2, -1,  0,  0,  -1,  0,  0, -1,  0, &
      -1,  0,  0,  0,  0,  -1,  2,  0,  0,  0, &
       0, -2,  1,  0,  0,   0,  0, -1,  0,  0, &
       0,  0,  1,  0,  0,   0,  0,  1,  1,  0, &
       0,  2, -1,  0,  0,   1, -3,  0,  0,  1, &
       1, -2,  0, -1,  0,   1, -2,  0,  0,  0, &
       1, -1,  0,  0, -1,   1, -1,  0,  0,  1, &
       1,  0,  0, -1,  0,   1,  0,  0,  0,  0, &
       1,  0,  0,  1,  0,   1,  0,  0,  2,  0, &
       1,  1,  0,  0, -1,   1,  1,  0,  0,  1, &
       0,  1,  0,  1, -1,   1,  2, -2,  0,  0, &
       1,  2,  0,  0,  0,   2, -2,  1,  0,  0, &
       2,  0, -1,  0,  0,   3,  0,  0,  0,  0, &
       3,  0,  0,  1,  0], [5, diurnal_term_count])
  real(r64), parameter :: diurnal_coefficients(4, diurnal_term_count) = &
      reshape([ &
      -0.01_r64, 0.00_r64, 0.00_r64, 0.00_r64, &
      -0.01_r64, 0.00_r64, 0.00_r64, 0.00_r64, &
      -0.02_r64, 0.00_r64, 0.00_r64, 0.00_r64, &
      -0.08_r64, 0.00_r64,-0.01_r64, 0.01_r64, &
      -0.02_r64, 0.00_r64, 0.00_r64, 0.00_r64, &
      -0.10_r64, 0.00_r64, 0.00_r64, 0.00_r64, &
      -0.51_r64, 0.00_r64,-0.02_r64, 0.03_r64, &
       0.01_r64, 0.00_r64, 0.00_r64, 0.00_r64, &
       0.01_r64, 0.00_r64, 0.00_r64, 0.00_r64, &
       0.02_r64, 0.00_r64, 0.00_r64, 0.00_r64, &
       0.06_r64, 0.00_r64, 0.00_r64, 0.00_r64, &
       0.01_r64, 0.00_r64, 0.00_r64, 0.00_r64, &
       0.01_r64, 0.00_r64, 0.00_r64, 0.00_r64, &
      -0.06_r64, 0.00_r64, 0.00_r64, 0.00_r64, &
       0.01_r64, 0.00_r64, 0.00_r64, 0.00_r64, &
      -1.23_r64,-0.07_r64, 0.06_r64, 0.01_r64, &
       0.02_r64, 0.00_r64, 0.00_r64, 0.00_r64, &
       0.04_r64, 0.00_r64, 0.00_r64, 0.00_r64, &
      -0.22_r64, 0.01_r64, 0.01_r64, 0.00_r64, &
      12.00_r64,-0.80_r64,-0.67_r64,-0.03_r64, &
       1.73_r64,-0.12_r64,-0.10_r64, 0.00_r64, &
      -0.04_r64, 0.00_r64, 0.00_r64, 0.00_r64, &
      -0.50_r64,-0.01_r64, 0.03_r64, 0.00_r64, &
       0.01_r64, 0.00_r64, 0.00_r64, 0.00_r64, &
      -0.01_r64, 0.00_r64, 0.00_r64, 0.00_r64, &
      -0.01_r64, 0.00_r64, 0.00_r64, 0.00_r64, &
      -0.11_r64, 0.01_r64, 0.01_r64, 0.00_r64, &
      -0.01_r64, 0.00_r64, 0.00_r64, 0.00_r64, &
      -0.02_r64, 0.00_r64, 0.00_r64, 0.00_r64, &
       0.00_r64, 0.00_r64, 0.00_r64, 0.00_r64, &
       0.00_r64, 0.00_r64, 0.00_r64, 0.00_r64], &
      [4, diurnal_term_count])

  integer, parameter :: long_period_term_count = 5
  integer, parameter :: long_period_multipliers(5, long_period_term_count) = &
      reshape([ &
      0, 0,  0, 1, 0,  0, 2,  0, 0, 0,  1, 0, -1, 0, 0, &
      2, 0,  0, 0, 0,  2, 0,  0, 1, 0], [5, long_period_term_count])
  real(r64), parameter :: long_period_coefficients(4, &
      long_period_term_count) = reshape([ &
       0.47_r64, 0.23_r64, 0.16_r64, 0.07_r64, &
      -0.20_r64,-0.12_r64,-0.11_r64,-0.05_r64, &
      -0.11_r64,-0.08_r64,-0.09_r64,-0.04_r64, &
      -0.13_r64,-0.11_r64,-0.15_r64,-0.07_r64, &
      -0.05_r64,-0.05_r64,-0.06_r64,-0.03_r64], &
      [4, long_period_term_count])

  type, public :: solid_earth_tide_result_t
    real(r64) :: displacement_m(3) = 0.0_r64
    real(r64) :: nominal_degree23_m(3) = 0.0_r64
    real(r64) :: out_of_phase_diurnal_m(3) = 0.0_r64
    real(r64) :: out_of_phase_semidiurnal_m(3) = 0.0_r64
    real(r64) :: latitude_dependence_m(3) = 0.0_r64
    real(r64) :: frequency_diurnal_m(3) = 0.0_r64
    real(r64) :: frequency_long_period_m(3) = 0.0_r64
    type(operation_status_t) :: status
    logical :: has_value = .false.
  end type solid_earth_tide_result_t

  public :: iers2010_solid_earth_tide

contains

  function iers2010_solid_earth_tide( &
      station_itrs_m, sun_itrs_m, moon_itrs_m, utc) result(result)
    real(r64), intent(in) :: station_itrs_m(3)
    real(r64), intent(in) :: sun_itrs_m(3)
    real(r64), intent(in) :: moon_itrs_m(3)
    type(epoch_t), intent(in) :: utc
    type(solid_earth_tide_result_t) :: result
    type(calendar_result_t) :: calendar
    type(time_conversion_result_t) :: tai
    type(time_conversion_result_t) :: tt
    real(r64) :: fractional_hour_utc
    real(r64) :: tt_centuries

    if (utc%scale /= time_scale_utc) then
      call fail(result, "solid Earth tide requires a UTC epoch")
      return
    end if
    if (.not. all(ieee_is_finite(station_itrs_m)) .or. &
        .not. all(ieee_is_finite(sun_itrs_m)) .or. &
        .not. all(ieee_is_finite(moon_itrs_m))) then
      call fail(result, "solid Earth tide vectors must be finite")
      return
    end if
    if (norm2(station_itrs_m) <= 0.0_r64 .or. &
        norm2(station_itrs_m(1:2)) <= 0.0_r64 .or. &
        norm2(sun_itrs_m) <= earth_equatorial_radius_m .or. &
        norm2(moon_itrs_m) <= earth_equatorial_radius_m) then
      call fail(result, "solid Earth tide vector geometry is invalid")
      return
    end if

    calendar = utc_to_calendar(utc, 9)
    if (.not. calendar%has_value) then
      result%status = calendar%status
      return
    end if
    tai = utc_to_tai(utc)
    if (.not. tai%has_value) then
      result%status = tai%status
      return
    end if
    tt = tai_to_tt(tai%epoch)
    if (.not. tt%has_value) then
      result%status = tt%status
      return
    end if

    fractional_hour_utc = real(calendar%hour, r64) + &
        real(calendar%minute, r64) / 60.0_r64 + &
        (real(calendar%second, r64) + &
         real(calendar%fraction, r64) / &
         10.0_r64**calendar%decimal_places) / 3600.0_r64
    tt_centuries = ((tt%epoch%jd%part1 - jd_j2000) + &
                    tt%epoch%jd%part2) / days_per_julian_century

    result%nominal_degree23_m = nominal_degree23( &
        station_itrs_m, sun_itrs_m, moon_itrs_m)
    result%out_of_phase_diurnal_m = out_of_phase_diurnal( &
        station_itrs_m, sun_itrs_m, moon_itrs_m)
    result%out_of_phase_semidiurnal_m = out_of_phase_semidiurnal( &
        station_itrs_m, sun_itrs_m, moon_itrs_m)
    result%latitude_dependence_m = latitude_dependence( &
        station_itrs_m, sun_itrs_m, moon_itrs_m)
    result%frequency_diurnal_m = frequency_diurnal( &
        station_itrs_m, fractional_hour_utc, tt_centuries)
    result%frequency_long_period_m = frequency_long_period( &
        station_itrs_m, tt_centuries)
    result%displacement_m = result%nominal_degree23_m + &
        result%out_of_phase_diurnal_m + &
        result%out_of_phase_semidiurnal_m + &
        result%latitude_dependence_m + result%frequency_diurnal_m + &
        result%frequency_long_period_m
    result%status%code = status_ok
    result%status%message = "ok"
    result%has_value = .true.
  end function iers2010_solid_earth_tide

  function nominal_degree23(station, sun, moon) result(displacement)
    real(r64), intent(in) :: station(3)
    real(r64), intent(in) :: sun(3)
    real(r64), intent(in) :: moon(3)
    real(r64) :: displacement(3)
    real(r64) :: station_radius
    real(r64) :: sun_radius
    real(r64) :: moon_radius
    real(r64) :: station_sun_cosine
    real(r64) :: station_moon_cosine
    real(r64) :: cosphi
    real(r64) :: h2
    real(r64) :: l2
    real(r64) :: p2_sun
    real(r64) :: p2_moon
    real(r64) :: p3_sun
    real(r64) :: p3_moon
    real(r64) :: x2_sun
    real(r64) :: x2_moon
    real(r64) :: x3_sun
    real(r64) :: x3_moon
    real(r64) :: fac2_sun
    real(r64) :: fac2_moon
    real(r64) :: fac3_sun
    real(r64) :: fac3_moon

    station_radius = norm2(station)
    sun_radius = norm2(sun)
    moon_radius = norm2(moon)
    station_sun_cosine = dot_product(station, sun) / &
                         (station_radius * sun_radius)
    station_moon_cosine = dot_product(station, moon) / &
                          (station_radius * moon_radius)
    cosphi = norm2(station(1:2)) / station_radius
    h2 = h20 - 0.0006_r64 * (1.0_r64 - 1.5_r64 * cosphi**2)
    l2 = l20 + 0.0002_r64 * (1.0_r64 - 1.5_r64 * cosphi**2)
    p2_sun = 3.0_r64 * (0.5_r64 * h2 - l2) * &
             station_sun_cosine**2 - 0.5_r64 * h2
    p2_moon = 3.0_r64 * (0.5_r64 * h2 - l2) * &
              station_moon_cosine**2 - 0.5_r64 * h2
    p3_sun = 2.5_r64 * (h3 - 3.0_r64 * l3) * &
             station_sun_cosine**3 + 1.5_r64 * (l3 - h3) * &
             station_sun_cosine
    p3_moon = 2.5_r64 * (h3 - 3.0_r64 * l3) * &
              station_moon_cosine**3 + 1.5_r64 * (l3 - h3) * &
              station_moon_cosine
    x2_sun = 3.0_r64 * l2 * station_sun_cosine
    x2_moon = 3.0_r64 * l2 * station_moon_cosine
    x3_sun = 1.5_r64 * l3 * (5.0_r64 * station_sun_cosine**2 - 1.0_r64)
    x3_moon = 1.5_r64 * l3 * &
              (5.0_r64 * station_moon_cosine**2 - 1.0_r64)
    fac2_sun = sun_earth_mass_ratio * earth_equatorial_radius_m * &
        (earth_equatorial_radius_m / sun_radius)**3
    fac2_moon = moon_earth_mass_ratio * earth_equatorial_radius_m * &
        (earth_equatorial_radius_m / moon_radius)**3
    fac3_sun = fac2_sun * earth_equatorial_radius_m / sun_radius
    fac3_moon = fac2_moon * earth_equatorial_radius_m / moon_radius
    displacement = &
        fac2_sun * (x2_sun * sun / sun_radius + &
                    p2_sun * station / station_radius) + &
        fac2_moon * (x2_moon * moon / moon_radius + &
                     p2_moon * station / station_radius) + &
        fac3_sun * (x3_sun * sun / sun_radius + &
                    p3_sun * station / station_radius) + &
        fac3_moon * (x3_moon * moon / moon_radius + &
                     p3_moon * station / station_radius)
  end function nominal_degree23

  function out_of_phase_diurnal(station, sun, moon) result(correction)
    real(r64), intent(in) :: station(3)
    real(r64), intent(in) :: sun(3)
    real(r64), intent(in) :: moon(3)
    real(r64) :: correction(3)
    real(r64), parameter :: dhi = -0.0025_r64
    real(r64), parameter :: dli = -0.0007_r64
    real(r64) :: sinphi
    real(r64) :: cosphi
    real(r64) :: sinla
    real(r64) :: cosla
    real(r64) :: fac2_sun
    real(r64) :: fac2_moon
    real(r64) :: sun_radius
    real(r64) :: moon_radius
    real(r64) :: dr
    real(r64) :: dn
    real(r64) :: de

    call geometry(station, sinphi, cosphi, sinla, cosla)
    sun_radius = norm2(sun)
    moon_radius = norm2(moon)
    call degree2_factors(sun_radius, moon_radius, fac2_sun, fac2_moon)
    dr = -3.0_r64 * dhi * sinphi * cosphi * ( &
        fac2_sun * sun(3) * (sun(1) * sinla - sun(2) * cosla) / &
            sun_radius**2 + &
        fac2_moon * moon(3) * (moon(1) * sinla - moon(2) * cosla) / &
            moon_radius**2)
    dn = -3.0_r64 * dli * (cosphi**2 - sinphi**2) * ( &
        fac2_sun * sun(3) * (sun(1) * sinla - sun(2) * cosla) / &
            sun_radius**2 + &
        fac2_moon * moon(3) * (moon(1) * sinla - moon(2) * cosla) / &
            moon_radius**2)
    de = -3.0_r64 * dli * sinphi * ( &
        fac2_sun * sun(3) * (sun(1) * cosla + sun(2) * sinla) / &
            sun_radius**2 + &
        fac2_moon * moon(3) * (moon(1) * cosla + moon(2) * sinla) / &
            moon_radius**2)
    correction = local_to_itrs(dr, dn, de, sinphi, cosphi, sinla, cosla)
  end function out_of_phase_diurnal

  function out_of_phase_semidiurnal(station, sun, moon) result(correction)
    real(r64), intent(in) :: station(3)
    real(r64), intent(in) :: sun(3)
    real(r64), intent(in) :: moon(3)
    real(r64) :: correction(3)
    real(r64), parameter :: dhi = -0.0022_r64
    real(r64), parameter :: dli = -0.0007_r64
    real(r64) :: sinphi
    real(r64) :: cosphi
    real(r64) :: sinla
    real(r64) :: cosla
    real(r64) :: cos_two_lambda
    real(r64) :: sin_two_lambda
    real(r64) :: fac2_sun
    real(r64) :: fac2_moon
    real(r64) :: sun_radius
    real(r64) :: moon_radius
    real(r64) :: sun_cross
    real(r64) :: moon_cross
    real(r64) :: sun_direct
    real(r64) :: moon_direct
    real(r64) :: dr
    real(r64) :: dn
    real(r64) :: de

    call geometry(station, sinphi, cosphi, sinla, cosla)
    cos_two_lambda = cosla**2 - sinla**2
    sin_two_lambda = 2.0_r64 * cosla * sinla
    sun_radius = norm2(sun)
    moon_radius = norm2(moon)
    call degree2_factors(sun_radius, moon_radius, fac2_sun, fac2_moon)
    sun_cross = (sun(1)**2 - sun(2)**2) * sin_two_lambda - &
                2.0_r64 * sun(1) * sun(2) * cos_two_lambda
    moon_cross = (moon(1)**2 - moon(2)**2) * sin_two_lambda - &
                 2.0_r64 * moon(1) * moon(2) * cos_two_lambda
    sun_direct = (sun(1)**2 - sun(2)**2) * cos_two_lambda + &
                 2.0_r64 * sun(1) * sun(2) * sin_two_lambda
    moon_direct = (moon(1)**2 - moon(2)**2) * cos_two_lambda + &
                  2.0_r64 * moon(1) * moon(2) * sin_two_lambda
    dr = -0.75_r64 * dhi * cosphi**2 * ( &
        fac2_sun * sun_cross / sun_radius**2 + &
        fac2_moon * moon_cross / moon_radius**2)
    dn = 1.5_r64 * dli * sinphi * cosphi * ( &
        fac2_sun * sun_cross / sun_radius**2 + &
        fac2_moon * moon_cross / moon_radius**2)
    de = -1.5_r64 * dli * cosphi * ( &
        fac2_sun * sun_direct / sun_radius**2 + &
        fac2_moon * moon_direct / moon_radius**2)
    correction = local_to_itrs(dr, dn, de, sinphi, cosphi, sinla, cosla)
  end function out_of_phase_semidiurnal

  function latitude_dependence(station, sun, moon) result(correction)
    real(r64), intent(in) :: station(3)
    real(r64), intent(in) :: sun(3)
    real(r64), intent(in) :: moon(3)
    real(r64) :: correction(3)
    real(r64) :: sinphi
    real(r64) :: cosphi
    real(r64) :: sinla
    real(r64) :: cosla
    real(r64) :: cos_two_lambda
    real(r64) :: sin_two_lambda
    real(r64) :: fac2_sun
    real(r64) :: fac2_moon
    real(r64) :: sun_radius
    real(r64) :: moon_radius
    real(r64) :: de
    real(r64) :: dn

    call geometry(station, sinphi, cosphi, sinla, cosla)
    sun_radius = norm2(sun)
    moon_radius = norm2(moon)
    call degree2_factors(sun_radius, moon_radius, fac2_sun, fac2_moon)
    dn = -0.0012_r64 * sinphi**2 * ( &
        fac2_sun * sun(3) * (sun(1) * cosla + sun(2) * sinla) / &
            sun_radius**2 + &
        fac2_moon * moon(3) * (moon(1) * cosla + moon(2) * sinla) / &
            moon_radius**2)
    de = 0.0012_r64 * sinphi * (cosphi**2 - sinphi**2) * ( &
        fac2_sun * sun(3) * (sun(1) * sinla - sun(2) * cosla) / &
            sun_radius**2 + &
        fac2_moon * moon(3) * (moon(1) * sinla - moon(2) * cosla) / &
            moon_radius**2)
    correction = local_to_itrs(0.0_r64, 3.0_r64 * dn, 3.0_r64 * de, &
                               sinphi, cosphi, sinla, cosla)

    cos_two_lambda = cosla**2 - sinla**2
    sin_two_lambda = 2.0_r64 * cosla * sinla
    dn = -0.0012_r64 * sinphi * cosphi * ( &
        fac2_sun * ((sun(1)**2 - sun(2)**2) * cos_two_lambda + &
                    2.0_r64 * sun(1) * sun(2) * sin_two_lambda) / &
            sun_radius**2 + &
        fac2_moon * ((moon(1)**2 - moon(2)**2) * cos_two_lambda + &
                     2.0_r64 * moon(1) * moon(2) * sin_two_lambda) / &
            moon_radius**2)
    de = -0.0012_r64 * sinphi**2 * cosphi * ( &
        fac2_sun * ((sun(1)**2 - sun(2)**2) * sin_two_lambda - &
                    2.0_r64 * sun(1) * sun(2) * cos_two_lambda) / &
            sun_radius**2 + &
        fac2_moon * ((moon(1)**2 - moon(2)**2) * sin_two_lambda - &
                     2.0_r64 * moon(1) * moon(2) * cos_two_lambda) / &
            moon_radius**2)
    correction = correction + local_to_itrs( &
        0.0_r64, 3.0_r64 * dn, 3.0_r64 * de, &
        sinphi, cosphi, sinla, cosla)
  end function latitude_dependence

  function frequency_diurnal(station, fractional_hour, centuries) &
      result(correction)
    real(r64), intent(in) :: station(3)
    real(r64), intent(in) :: fractional_hour
    real(r64), intent(in) :: centuries
    real(r64) :: correction(3)
    real(r64) :: arguments(5)
    real(r64) :: base_s
    real(r64) :: tau
    real(r64) :: theta(diurnal_term_count)
    real(r64) :: dr_terms(diurnal_term_count)
    real(r64) :: dn_terms(diurnal_term_count)
    real(r64) :: de_terms(diurnal_term_count)
    real(r64) :: sinphi
    real(r64) :: cosphi
    real(r64) :: sinla
    real(r64) :: cosla
    real(r64) :: longitude

    call geometry(station, sinphi, cosphi, sinla, cosla)
    longitude = atan2(station(2), station(1))
    call tidal_arguments(centuries, arguments, base_s)
    tau = modulo(fractional_hour * 15.0_r64 + 280.4606184_r64 + &
        centuries * (36000.7700536_r64 + &
        centuries * (0.00038793_r64 - &
        centuries * 0.0000000258_r64)) - base_s, 360.0_r64)
    theta = (tau + matmul(transpose(diurnal_multipliers), arguments)) * &
            degrees_to_radians + longitude
    dr_terms = diurnal_coefficients(1, :) * &
                   2.0_r64 * sinphi * cosphi * sin(theta) + &
               diurnal_coefficients(2, :) * &
                   2.0_r64 * sinphi * cosphi * cos(theta)
    dn_terms = diurnal_coefficients(3, :) * &
                   (cosphi**2 - sinphi**2) * sin(theta) + &
               diurnal_coefficients(4, :) * &
                   (cosphi**2 - sinphi**2) * cos(theta)
    de_terms = diurnal_coefficients(3, :) * sinphi * cos(theta) - &
               diurnal_coefficients(4, :) * sinphi * sin(theta)
    correction = local_to_itrs(sum(dr_terms), sum(dn_terms), &
        sum(de_terms), sinphi, cosphi, sinla, cosla) / 1000.0_r64
  end function frequency_diurnal

  function frequency_long_period(station, centuries) result(correction)
    real(r64), intent(in) :: station(3)
    real(r64), intent(in) :: centuries
    real(r64) :: correction(3)
    real(r64) :: arguments(5)
    real(r64) :: base_s
    real(r64) :: theta(long_period_term_count)
    real(r64) :: dr_terms(long_period_term_count)
    real(r64) :: dn_terms(long_period_term_count)
    real(r64) :: sinphi
    real(r64) :: cosphi
    real(r64) :: sinla
    real(r64) :: cosla

    call geometry(station, sinphi, cosphi, sinla, cosla)
    call tidal_arguments(centuries, arguments, base_s)
    theta = matmul(transpose(long_period_multipliers), arguments) * &
            degrees_to_radians
    dr_terms = 0.5_r64 * (3.0_r64 * sinphi**2 - 1.0_r64) * ( &
        long_period_coefficients(1, :) * cos(theta) + &
        long_period_coefficients(3, :) * sin(theta))
    dn_terms = 2.0_r64 * cosphi * sinphi * ( &
        long_period_coefficients(2, :) * cos(theta) + &
        long_period_coefficients(4, :) * sin(theta))
    correction = local_to_itrs(sum(dr_terms), sum(dn_terms), 0.0_r64, &
        sinphi, cosphi, sinla, cosla) / 1000.0_r64
  end function frequency_long_period

  subroutine tidal_arguments(centuries, arguments, base_s)
    real(r64), intent(in) :: centuries
    real(r64), intent(out) :: arguments(5)
    real(r64), intent(out) :: base_s
    real(r64) :: precession

    base_s = 218.31664563_r64 + centuries * (481267.88194_r64 + &
        centuries * (-0.0014663889_r64 + &
        centuries * 0.00000185139_r64))
    precession = centuries * (1.396971278_r64 + &
        centuries * (0.000308889_r64 + &
        centuries * (0.000000021_r64 + &
        centuries * 0.000000007_r64)))
    arguments(1) = modulo(base_s + precession, 360.0_r64)
    arguments(2) = modulo(280.46645_r64 + centuries * &
        (36000.7697489_r64 + centuries * (0.00030322222_r64 + &
        centuries * (0.000000020_r64 - &
        centuries * 0.00000000654_r64))), 360.0_r64)
    arguments(3) = modulo(83.35324312_r64 + centuries * &
        (4069.01363525_r64 + centuries * (-0.01032172222_r64 + &
        centuries * (-0.0000124991_r64 + &
        centuries * 0.00000005263_r64))), 360.0_r64)
    arguments(4) = modulo(234.95544499_r64 + centuries * &
        (1934.13626197_r64 + centuries * (-0.00207561111_r64 + &
        centuries * (-0.00000213944_r64 + &
        centuries * 0.00000001650_r64))), 360.0_r64)
    arguments(5) = modulo(282.93734098_r64 + centuries * &
        (1.71945766667_r64 + centuries * (0.00045688889_r64 + &
        centuries * (-0.00000001778_r64 - &
        centuries * 0.00000000334_r64))), 360.0_r64)
  end subroutine tidal_arguments

  subroutine geometry(station, sinphi, cosphi, sinla, cosla)
    real(r64), intent(in) :: station(3)
    real(r64), intent(out) :: sinphi
    real(r64), intent(out) :: cosphi
    real(r64), intent(out) :: sinla
    real(r64), intent(out) :: cosla
    real(r64) :: radius
    real(r64) :: horizontal

    radius = norm2(station)
    horizontal = norm2(station(1:2))
    sinphi = station(3) / radius
    cosphi = horizontal / radius
    sinla = station(2) / horizontal
    cosla = station(1) / horizontal
  end subroutine geometry

  subroutine degree2_factors(sun_radius, moon_radius, fac2_sun, fac2_moon)
    real(r64), intent(in) :: sun_radius
    real(r64), intent(in) :: moon_radius
    real(r64), intent(out) :: fac2_sun
    real(r64), intent(out) :: fac2_moon

    fac2_sun = sun_earth_mass_ratio * earth_equatorial_radius_m * &
        (earth_equatorial_radius_m / sun_radius)**3
    fac2_moon = moon_earth_mass_ratio * earth_equatorial_radius_m * &
        (earth_equatorial_radius_m / moon_radius)**3
  end subroutine degree2_factors

  function local_to_itrs(dr, dn, de, sinphi, cosphi, sinla, cosla) &
      result(vector)
    real(r64), intent(in) :: dr
    real(r64), intent(in) :: dn
    real(r64), intent(in) :: de
    real(r64), intent(in) :: sinphi
    real(r64), intent(in) :: cosphi
    real(r64), intent(in) :: sinla
    real(r64), intent(in) :: cosla
    real(r64) :: vector(3)

    vector = [ &
        dr * cosla * cosphi - de * sinla - dn * sinphi * cosla, &
        dr * sinla * cosphi + de * cosla - dn * sinphi * sinla, &
        dr * sinphi + dn * cosphi]
  end function local_to_itrs

  subroutine fail(result, message)
    type(solid_earth_tide_result_t), intent(inout) :: result
    character(len=*), intent(in) :: message

    result%status%code = status_invalid_argument
    result%status%message = message
    result%has_value = .false.
  end subroutine fail

end module apsis_solid_earth_tide

!+----------------------------------------------------------------------
!
!  Copyright (C) 2008
!  IERS Conventions Center
!
!  ==================================
!  IERS Conventions Software License
!  ==================================
!
!  NOTICE TO USER:
!
!  BY USING THIS SOFTWARE YOU ACCEPT THE FOLLOWING TERMS AND CONDITIONS
!  WHICH APPLY TO ITS USE.
!
!  1. The Software is provided by the IERS Conventions Center ("the
!     Center").
!
!  2. Permission is granted to anyone to use the Software for any
!     purpose, including commercial applications, free of charge,
!     subject to the conditions and restrictions listed below.
!
!  3. You (the user) may adapt the Software and its algorithms for your
!     own purposes and you may distribute the resulting "derived work"
!     to others, provided that the derived work complies with the
!     following requirements:
!
!     a) Your work shall be clearly identified so that it cannot be
!        mistaken for IERS Conventions software and that it has been
!        neither distributed by nor endorsed by the Center.
!
!     b) Your work (including source code) must contain descriptions of
!        how the derived work is based upon and/or differs from the
!        original Software.
!
!     c) The name(s) of all modified routine(s) that you distribute
!        shall be changed.
!
!     d) The origin of the IERS Conventions components of your derived
!        work must not be misrepresented; you must not claim that you
!        wrote the original Software.
!
!     e) The source code must be included for all routine(s) that you
!        distribute.  This notice must be reproduced intact in any
!        source distribution.
!
!  4. In any published work produced by the user and which includes
!     results achieved by using the Software, you shall acknowledge
!     that the Software was used in obtaining those results.
!
!  5. The Software is provided to the user "as is" and the Center makes
!     no warranty as to its use or performance.   The Center does not
!     and cannot warrant the performance or results which the user may
!     obtain by using the Software.  The Center makes no warranties,
!     express or implied, as to non-infringement of third party rights,
!     merchantability, or fitness for any particular purpose.  In no
!     event will the Center be liable to the user for any consequential,
!     incidental, or special damages, including any lost profits or lost
!     savings, even if a Center representative has been advised of such
!     damages, or for any claim by any third party.
!
!  Correspondence concerning IERS Conventions software should be
!  addressed as follows:
!
!                     Gerard Petit
!     Internet email: gpetit[at]bipm.org
!     Postal address: IERS Conventions Center
!                     Time, frequency and gravimetry section, BIPM
!                     Pavillon de Breteuil
!                     92312 Sevres  FRANCE
!
!     or
!
!                     Brian Luzum
!     Internet email: brian.luzum[at]usno.navy.mil
!     Postal address: IERS Conventions Center
!                     Earth Orientation Department
!                     3450 Massachusetts Ave, NW
!                     Washington, DC 20392
!
!
!-----------------------------------------------------------------------
