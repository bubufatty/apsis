! Apsis derived implementation of the IERS HARDISP/ADMINT method.
!
! This is not software distributed or endorsed by the IERS Conventions
! Center.  It differs from the packaged v1.3.0 fixed-form implementation by
! using renamed modern-Fortran procedures, real64 arithmetic, explicit data
! provenance, SOFA UTC-to-TT conversion, no COMMON blocks, and direct
! arbitrary-epoch evaluation.  The complete upstream license is reproduced
! in extern/iers-hardisp-v1.3.0/LICENSE.txt.
module apsis_ocean_tidal_loading
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use, intrinsic :: iso_fortran_env, only: int8, int32
  use apsis_fundamental_astronomy, only: fa_fad03, fa_faf03, fa_fal03, &
                                             fa_falp03, fa_faom03, fa_gc2gd
  use apsis_hardisp_tables, only: hardisp_cartwright_edden, &
                                      hardisp_constituent_count, &
                                      hardisp_doodson
  use apsis_kinds, only: i32, i64, r64
  use apsis_reference_data_io, only: load_reference_data_manifest_only, &
      reference_data_manifest_result_t, reference_data_manifest_t
  use apsis_sha256, only: sha256_bytes, sha256_result_t
  use apsis_status, only: operation_status_t, status_invalid_argument, &
                              status_invalid_data, status_missing_data, status_ok
  use apsis_time_service, only: calendar_result_t, tai_to_tt, &
                                    time_conversion_result_t, &
                                    utc_to_calendar, utc_to_tai
  use apsis_time_types, only: epoch_t, time_scale_utc
  implicit none
  private

  integer(i32), parameter, public :: ocean_loading_principal_count = 11_i32
  integer(i32), parameter :: component_count = 3_i32
  integer(i32), parameter :: doodson_argument_count = 6_i32
  integer(i32), parameter :: grs80_ellipsoid = 2_i32

  real(r64), parameter :: pi = acos(-1.0_r64)
  real(r64), parameter :: degrees_to_radians = pi / 180.0_r64
  real(r64), parameter :: radians_to_degrees = 180.0_r64 / pi
  real(r64), parameter :: jd_j2000 = 2451545.0_r64
  real(r64), parameter :: days_per_julian_century = 36525.0_r64
  real(r64), parameter :: maximum_amplitude_m = 10.0_r64
  real(r64), parameter :: maximum_phase_lag_degrees = 360.0_r64
  real(r64), parameter :: station_coordinate_tolerance_degrees = 1.0e-4_r64

  character(len=*), parameter, public :: hardisp_package_uri = &
      "https://iers-conventions.obspm.fr/packaged_versions/" // &
      "iersconventions_v1_3_0.tar.gz"
  character(len=*), parameter, public :: hardisp_package_sha256 = &
      "5F6215B74D22CF53C5F8C40804DB091F5EA2CAFDAA5E131B8A9CA87C0FB43EA1"
  character(len=*), parameter, public :: hardisp_admint_sha256 = &
      "478E3F0C001C09DD4D9E2E9920033D29E76EB60B808238E416E6DB9FFAEAE6C8"
  character(len=*), parameter, public :: hardisp_rotation_argument_policy = &
      "UTC day fraction, matching packaged HARDISP CLI; TT Delaunay arguments"

  ! M2, S2, N2, K2, K1, O1, P1, Q1, Mf, Mm, Ssa.
  integer(i32), parameter, public :: principal_doodson(6, 11) = reshape([ &
      2_i32,  0_i32,  0_i32,  0_i32, 0_i32, 0_i32, &
      2_i32,  2_i32, -2_i32,  0_i32, 0_i32, 0_i32, &
      2_i32, -1_i32,  0_i32,  1_i32, 0_i32, 0_i32, &
      2_i32,  2_i32,  0_i32,  0_i32, 0_i32, 0_i32, &
      1_i32,  1_i32,  0_i32,  0_i32, 0_i32, 0_i32, &
      1_i32, -1_i32,  0_i32,  0_i32, 0_i32, 0_i32, &
      1_i32,  1_i32, -2_i32,  0_i32, 0_i32, 0_i32, &
      1_i32, -2_i32,  0_i32,  1_i32, 0_i32, 0_i32, &
      0_i32,  2_i32,  0_i32,  0_i32, 0_i32, 0_i32, &
      0_i32,  1_i32,  0_i32, -1_i32, 0_i32, 0_i32, &
      0_i32,  0_i32,  2_i32,  0_i32, 0_i32, 0_i32], [6, 11])

  type, public :: ocean_loading_coefficients_t
    ! BLQ row order is up/radial, west, south.  Columns follow
    ! principal_doodson and phase values are positive lags in degrees.
    real(r64) :: amplitude_uws_m(3, 11) = 0.0_r64
    real(r64) :: phase_lag_uws_degrees(3, 11) = 0.0_r64
    character(len=16) :: station_id = ""
    real(r64) :: station_longitude_degrees = 0.0_r64
    real(r64) :: station_latitude_degrees = 0.0_r64
    character(len=64) :: model_id = ""
    character(len=32) :: model_release = ""
    character(len=64) :: green_function = ""
    character(len=2) :: reference_frame = ""
    logical :: center_of_mass_correction_applied = .false.
    character(len=256) :: source_uri = ""
    character(len=64) :: source_sha256 = ""
    character(len=64) :: coefficient_sha256 = ""
  end type ocean_loading_coefficients_t

  type, public :: ocean_loading_result_t
    real(r64) :: displacement_m(3) = 0.0_r64
    real(r64) :: local_up_west_south_m(3) = 0.0_r64
    real(r64) :: local_up_north_east_m(3) = 0.0_r64
    integer(i32) :: harmonic_count = 0_i32
    character(len=2) :: reference_frame = ""
    logical :: center_of_mass_correction_applied = .false.
    type(operation_status_t) :: status
    logical :: has_value = .false.
  end type ocean_loading_result_t

  type, public :: ocean_loading_coefficients_result_t
    !! A station-specific BLQ coefficient record whose raw payload has been
    !! SHA-256 verified through the shared reference-data manifest boundary.
    type(ocean_loading_coefficients_t) :: value
    type(operation_status_t) :: status
    logical :: has_value = .false.
  end type ocean_loading_coefficients_result_t

  public :: iers2010_ocean_tidal_loading
  public :: load_ocean_tidal_loading_coefficients

contains

  function load_ocean_tidal_loading_coefficients(manifest_path) result(result)
    !! Load one extracted station BLQ record from a hash-pinned manifest.
    !!
    !! Standard BLQ files do not uniformly carry station coordinates, tide
    !! system, or CE/CM declarations.  The production boundary therefore uses
    !! a compact, lossless station extraction format with those quantities in
    !! the manifest, rather than accepting an anonymous six-line BLQ fragment.
    character(len=*), intent(in) :: manifest_path
    type(ocean_loading_coefficients_result_t) :: result
    type(ocean_loading_coefficients_result_t) :: candidate
    type(reference_data_manifest_result_t) :: loaded_manifest
    type(reference_data_manifest_t) :: manifest

    loaded_manifest = load_reference_data_manifest_only(manifest_path)
    if (.not. loaded_manifest%has_value) then
      result%status = loaded_manifest%status
      return
    end if
    manifest = loaded_manifest%value
    if (.not. blq_manifest_is_pinned(manifest)) then
      call fail_coefficients(result, status_invalid_data, &
          "ocean-loading BLQ manifest is incomplete or unsupported")
      return
    end if
    call read_blq_payload(sibling_path(manifest_path, manifest%source_filename), &
        manifest, candidate)
    result = candidate
  end function load_ocean_tidal_loading_coefficients

  function iers2010_ocean_tidal_loading( &
      station_itrs_m, utc, coefficients) result(result)
    real(r64), intent(in) :: station_itrs_m(3)
    type(epoch_t), intent(in) :: utc
    type(ocean_loading_coefficients_t), intent(in) :: coefficients
    type(ocean_loading_result_t) :: result
    type(calendar_result_t) :: calendar
    type(time_conversion_result_t) :: tai
    type(time_conversion_result_t) :: tt
    real(r64) :: doodson_phase_degrees(6)
    real(r64) :: doodson_frequency(6)
    real(r64) :: seconds
    real(r64) :: tt_centuries
    real(r64) :: longitude
    real(r64) :: latitude
    real(r64) :: height
    real(r64) :: local_from_itrs(3, 3)
    integer :: geodetic_status

    if (utc%scale /= time_scale_utc) then
      call fail(result, "ocean tidal loading requires a UTC epoch")
      return
    end if
    if (.not. all(ieee_is_finite(station_itrs_m)) .or. &
        norm2(station_itrs_m) <= 0.0_r64) then
      call fail(result, "ocean-loading station position is invalid")
      return
    end if
    if (.not. valid_coefficients(coefficients)) then
      call fail(result, "ocean-loading BLQ coefficients or provenance are invalid")
      return
    end if

    calendar = utc_to_calendar(utc, 9_i32)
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

    seconds = real(calendar%second, r64) + &
        real(calendar%fraction, r64) / 1.0e9_r64
    tt_centuries = ((tt%epoch%jd%part1 - jd_j2000) + &
                    tt%epoch%jd%part2) / days_per_julian_century
    call hardisp_arguments( &
        calendar%hour, calendar%minute, seconds, tt_centuries, &
        doodson_phase_degrees, doodson_frequency)

    call fa_gc2gd(int(grs80_ellipsoid), station_itrs_m, longitude, &
                  latitude, height, geodetic_status)
    if (geodetic_status /= 0) then
      call fail(result, "SOFA could not form the station local frame")
      return
    end if
    if (longitude_difference_degrees( &
        longitude * radians_to_degrees, &
        coefficients%station_longitude_degrees) > &
            station_coordinate_tolerance_degrees .or. &
        abs(latitude * radians_to_degrees - &
        coefficients%station_latitude_degrees) > &
            station_coordinate_tolerance_degrees) then
      call fail(result, "BLQ coefficients do not match the station coordinates")
      return
    end if
    local_from_itrs(1, :) = [ &
        sin(latitude) * cos(longitude), &
        sin(latitude) * sin(longitude), -cos(latitude)]
    local_from_itrs(2, :) = [-sin(longitude), cos(longitude), 0.0_r64]
    local_from_itrs(3, :) = [ &
        cos(latitude) * cos(longitude), &
        cos(latitude) * sin(longitude), sin(latitude)]
    call evaluate_hardisp_loading_kernel(coefficients, doodson_phase_degrees, &
        doodson_frequency, local_from_itrs, result%local_up_west_south_m, &
        result%local_up_north_east_m, result%displacement_m)
    result%harmonic_count = hardisp_constituent_count
    result%reference_frame = coefficients%reference_frame
    result%center_of_mass_correction_applied = &
        coefficients%center_of_mass_correction_applied
    result%status%code = status_ok
    result%status%message = "ok"
    result%has_value = .true.
  end function iers2010_ocean_tidal_loading

  pure subroutine evaluate_hardisp_loading_kernel(coefficients, &
      doodson_phase_degrees, doodson_frequency, local_from_itrs, &
      local_up_west_south_m, local_up_north_east_m, displacement_m)
    type(ocean_loading_coefficients_t), intent(in) :: coefficients
    real(r64), intent(in) :: doodson_phase_degrees(6)
    real(r64), intent(in) :: doodson_frequency(6)
    real(r64), intent(in) :: local_from_itrs(3, 3)
    real(r64), intent(out) :: local_up_west_south_m(3)
    real(r64), intent(out) :: local_up_north_east_m(3)
    real(r64), intent(out) :: displacement_m(3)
    real(r64) :: harmonic_amplitude(342)
    real(r64) :: harmonic_phase_degrees(342)
    real(r64) :: harmonic_frequency(342)
    real(r64) :: local_south_east_up_m(3)
    integer :: component

    do component = 1, component_count
      call interpolate_admittance(coefficients%amplitude_uws_m, &
          coefficients%phase_lag_uws_degrees, component, doodson_phase_degrees, &
          doodson_frequency, harmonic_amplitude, harmonic_frequency, harmonic_phase_degrees)
      local_up_west_south_m(component) = sum(harmonic_amplitude * &
          cos(degrees_to_radians * harmonic_phase_degrees))
    end do
    local_up_north_east_m = [local_up_west_south_m(1), &
        -local_up_west_south_m(3), -local_up_west_south_m(2)]
    local_south_east_up_m = [local_up_west_south_m(3), &
        -local_up_west_south_m(2), local_up_west_south_m(1)]
    displacement_m = matmul(transpose(local_from_itrs), local_south_east_up_m)
  end subroutine evaluate_hardisp_loading_kernel

  subroutine hardisp_arguments(hour, minute, second, tt_centuries, &
      phase_degrees, frequency_cycles_per_day)
    integer(i32), intent(in) :: hour
    integer(i32), intent(in) :: minute
    real(r64), intent(in) :: second
    real(r64), intent(in) :: tt_centuries
    real(r64), intent(out) :: phase_degrees(6)
    real(r64), intent(out) :: frequency_cycles_per_day(6)
    real(r64) :: day_fraction
    real(r64) :: delaunay(5)
    real(r64) :: delaunay_frequency(5)

    day_fraction = real(hour, r64) / 24.0_r64 + &
                   real(minute, r64) / 1440.0_r64 + &
                   second / 86400.0_r64
    delaunay = radians_to_degrees * [ &
        fa_fal03(tt_centuries), fa_falp03(tt_centuries), &
        fa_faf03(tt_centuries), fa_fad03(tt_centuries), &
        fa_faom03(tt_centuries)]

    phase_degrees(1) = 360.0_r64 * day_fraction - delaunay(4)
    phase_degrees(2) = delaunay(3) + delaunay(5)
    phase_degrees(3) = phase_degrees(2) - delaunay(4)
    phase_degrees(4) = phase_degrees(2) - delaunay(1)
    phase_degrees(5) = -delaunay(5)
    phase_degrees(6) = phase_degrees(3) - delaunay(2)

    delaunay_frequency = [ &
        0.0362916471_r64 + 0.0000000013_r64 * tt_centuries, &
        0.0027377786_r64, &
        0.0367481951_r64 - 0.0000000005_r64 * tt_centuries, &
        0.0338631920_r64 - 0.0000000003_r64 * tt_centuries, &
       -0.0001470938_r64 + 0.0000000003_r64 * tt_centuries]
    frequency_cycles_per_day(1) = 1.0_r64 - delaunay_frequency(4)
    frequency_cycles_per_day(2) = &
        delaunay_frequency(3) + delaunay_frequency(5)
    frequency_cycles_per_day(3) = &
        frequency_cycles_per_day(2) - delaunay_frequency(4)
    frequency_cycles_per_day(4) = &
        frequency_cycles_per_day(2) - delaunay_frequency(1)
    frequency_cycles_per_day(5) = -delaunay_frequency(5)
    frequency_cycles_per_day(6) = &
        frequency_cycles_per_day(3) - delaunay_frequency(2)
  end subroutine hardisp_arguments

  pure subroutine interpolate_admittance( &
      input_amplitude, input_phase_lag_degrees, component, &
      doodson_phase_degrees, doodson_frequency, output_amplitude, &
      output_frequency, output_phase_degrees)
    real(r64), intent(in) :: input_amplitude(3, 11)
    real(r64), intent(in) :: input_phase_lag_degrees(3, 11)
    integer, intent(in) :: component
    real(r64), intent(in) :: doodson_phase_degrees(6)
    real(r64), intent(in) :: doodson_frequency(6)
    real(r64), intent(out) :: output_amplitude(342)
    real(r64), intent(out) :: output_frequency(342)
    real(r64), intent(out) :: output_phase_degrees(342)
    real(r64) :: sample_frequency(11)
    real(r64) :: admittance_real(11)
    real(r64) :: admittance_imaginary(11)
    real(r64) :: spline_real(11)
    real(r64) :: spline_imaginary(11)
    real(r64) :: interpolated_real
    real(r64) :: interpolated_imaginary
    real(r64) :: phase_correction
    integer :: constituent
    integer :: principal
    integer :: table_index
    integer :: first
    integer :: last

    do principal = 1, ocean_loading_principal_count
      table_index = find_constituent(principal_doodson(:, principal))
      sample_frequency(principal) = dot_product( &
          real(principal_doodson(:, principal), r64), doodson_frequency)
      admittance_real(principal) = input_amplitude(component, principal) * &
          cos(-degrees_to_radians * &
          input_phase_lag_degrees(component, principal)) / &
          abs(hardisp_cartwright_edden(table_index))
      admittance_imaginary(principal) = &
          input_amplitude(component, principal) * &
          sin(-degrees_to_radians * &
          input_phase_lag_degrees(component, principal)) / &
          abs(hardisp_cartwright_edden(table_index))
    end do
    call sort_samples(sample_frequency, admittance_real, &
                      admittance_imaginary)

    spline_real = 0.0_r64
    spline_imaginary = 0.0_r64
    call set_species_spline(1, 3, sample_frequency, admittance_real, &
                            admittance_imaginary, spline_real, &
                            spline_imaginary)
    call set_species_spline(4, 7, sample_frequency, admittance_real, &
                            admittance_imaginary, spline_real, &
                            spline_imaginary)
    call set_species_spline(8, 11, sample_frequency, admittance_real, &
                            admittance_imaginary, spline_real, &
                            spline_imaginary)

    do constituent = 1, hardisp_constituent_count
      output_frequency(constituent) = dot_product( &
          real(hardisp_doodson(:, constituent), r64), doodson_frequency)
      output_phase_degrees(constituent) = modulo(dot_product( &
          real(hardisp_doodson(:, constituent), r64), &
          doodson_phase_degrees), 360.0_r64)
      select case (hardisp_doodson(1, constituent))
      case (0_i32)
        first = 1
        last = 3
        phase_correction = 180.0_r64
      case (1_i32)
        first = 4
        last = 7
        phase_correction = 90.0_r64
      case default
        first = 8
        last = 11
        phase_correction = 0.0_r64
      end select
      interpolated_real = spline_value( &
          output_frequency(constituent), sample_frequency(first:last), &
          admittance_real(first:last), spline_real(first:last))
      interpolated_imaginary = spline_value( &
          output_frequency(constituent), sample_frequency(first:last), &
          admittance_imaginary(first:last), spline_imaginary(first:last))
      output_amplitude(constituent) = &
          hardisp_cartwright_edden(constituent) * &
          hypot(interpolated_real, interpolated_imaginary)
      output_phase_degrees(constituent) = modulo( &
          output_phase_degrees(constituent) + phase_correction + &
          admittance_angle_degrees(interpolated_real, &
          interpolated_imaginary), 360.0_r64)
    end do
  end subroutine interpolate_admittance

  pure integer function find_constituent(doodson)
    integer(i32), intent(in) :: doodson(6)
    integer :: constituent

    find_constituent = 0
    do constituent = 1, hardisp_constituent_count
      if (all(hardisp_doodson(:, constituent) == doodson)) then
        find_constituent = constituent
        return
      end if
    end do
    error stop "IERS HARDISP principal constituent is absent"
  end function find_constituent

  pure subroutine sort_samples(frequency, real_part, imaginary_part)
    real(r64), intent(inout) :: frequency(:)
    real(r64), intent(inout) :: real_part(:)
    real(r64), intent(inout) :: imaginary_part(:)
    real(r64) :: saved_frequency
    real(r64) :: saved_real
    real(r64) :: saved_imaginary
    integer :: insertion
    integer :: position

    do insertion = 2, size(frequency)
      saved_frequency = frequency(insertion)
      saved_real = real_part(insertion)
      saved_imaginary = imaginary_part(insertion)
      position = insertion - 1
      do while (position >= 1)
        if (frequency(position) <= saved_frequency) exit
        frequency(position + 1) = frequency(position)
        real_part(position + 1) = real_part(position)
        imaginary_part(position + 1) = imaginary_part(position)
        position = position - 1
      end do
      frequency(position + 1) = saved_frequency
      real_part(position + 1) = saved_real
      imaginary_part(position + 1) = saved_imaginary
    end do
  end subroutine sort_samples

  pure subroutine set_species_spline(first, last, x, real_part, imaginary_part, &
      second_real, second_imaginary)
    integer, intent(in) :: first
    integer, intent(in) :: last
    real(r64), intent(in) :: x(:)
    real(r64), intent(in) :: real_part(:)
    real(r64), intent(in) :: imaginary_part(:)
    real(r64), intent(inout) :: second_real(:)
    real(r64), intent(inout) :: second_imaginary(:)

    call spline_second_derivatives( &
        x(first:last), real_part(first:last), second_real(first:last))
    call spline_second_derivatives( &
        x(first:last), imaginary_part(first:last), &
        second_imaginary(first:last))
  end subroutine set_species_spline

  pure subroutine spline_second_derivatives(x, values, second_derivative)
    real(r64), intent(in) :: x(:)
    real(r64), intent(in) :: values(:)
    real(r64), intent(out) :: second_derivative(:)
    real(r64) :: diagonal(size(x))
    real(r64) :: factor
    real(r64) :: first_slope
    real(r64) :: last_slope
    integer :: point
    integer :: count

    count = size(x)
    second_derivative = 0.0_r64
    if (count <= 3) return

    first_slope = endpoint_slope( &
        values(2) - values(1), x(2) - x(1), &
        values(3) - values(1), x(3) - x(1))
    last_slope = endpoint_slope( &
        values(count - 1) - values(count), x(count - 1) - x(count), &
        values(count - 2) - values(count), x(count - 2) - x(count))
    second_derivative(1) = 6.0_r64 * ( &
        (values(2) - values(1)) / (x(2) - x(1)) - first_slope)
    do point = 2, count - 1
      second_derivative(point) = 6.0_r64 * ( &
          values(point - 1) / (x(point) - x(point - 1)) - &
          values(point) * (1.0_r64 / (x(point) - x(point - 1)) + &
                           1.0_r64 / (x(point + 1) - x(point))) + &
          values(point + 1) / (x(point + 1) - x(point)))
    end do
    second_derivative(count) = 6.0_r64 * ( &
        last_slope + (values(count - 1) - values(count)) / &
        (x(count) - x(count - 1)))

    diagonal(1) = 2.0_r64 * (x(2) - x(1))
    diagonal(2) = 1.5_r64 * (x(2) - x(1)) + &
                  2.0_r64 * (x(3) - x(2))
    second_derivative(2) = second_derivative(2) - &
                           0.5_r64 * second_derivative(1)
    do point = 3, count - 1
      factor = (x(point) - x(point - 1)) / diagonal(point - 1)
      diagonal(point) = 2.0_r64 * (x(point + 1) - x(point - 1)) - &
                        factor * (x(point) - x(point - 1))
      second_derivative(point) = second_derivative(point) - &
                                 factor * second_derivative(point - 1)
    end do
    factor = (x(count) - x(count - 1)) / diagonal(count - 1)
    diagonal(count) = (2.0_r64 - factor) * &
                      (x(count) - x(count - 1))
    second_derivative(count) = (second_derivative(count) - &
        factor * second_derivative(count - 1)) / diagonal(count)
    do point = count - 1, 1, -1
      second_derivative(point) = (second_derivative(point) - &
          (x(point + 1) - x(point)) * second_derivative(point + 1)) / &
          diagonal(point)
    end do
  end subroutine spline_second_derivatives

  pure real(r64) function endpoint_slope(u1, x1, u2, x2)
    real(r64), intent(in) :: u1
    real(r64), intent(in) :: x1
    real(r64), intent(in) :: u2
    real(r64), intent(in) :: x2

    endpoint_slope = (u1 / x1**2 - u2 / x2**2) / &
                     (1.0_r64 / x1 - 1.0_r64 / x2)
  end function endpoint_slope

  pure real(r64) function admittance_angle_degrees(real_part, imaginary_part)
    real(r64), intent(in) :: real_part
    real(r64), intent(in) :: imaginary_part

    if (abs(real_part) + abs(imaginary_part) <= tiny(0.0_r64)) then
      admittance_angle_degrees = 0.0_r64
    else
      admittance_angle_degrees = &
          atan2(imaginary_part, real_part) * radians_to_degrees
    end if
  end function admittance_angle_degrees

  pure real(r64) function spline_value(y, x, values, second_derivative)
    real(r64), intent(in) :: y
    real(r64), intent(in) :: x(:)
    real(r64), intent(in) :: values(:)
    real(r64), intent(in) :: second_derivative(:)
    real(r64) :: left_distance
    real(r64) :: right_distance
    real(r64) :: interval
    integer :: right

    if (y <= x(1)) then
      spline_value = values(1)
      return
    end if
    if (y >= x(size(x))) then
      spline_value = values(size(values))
      return
    end if
    right = 2
    do while (right < size(x) .and. x(right) < y)
      right = right + 1
    end do
    left_distance = y - x(right - 1)
    right_distance = x(right) - y
    interval = x(right) - x(right - 1)
    spline_value = ( &
        second_derivative(right - 1) * right_distance**3 + &
        second_derivative(right) * left_distance**3) / &
        (6.0_r64 * interval) + &
        left_distance * (values(right) / interval - &
        second_derivative(right) * interval / 6.0_r64) + &
        right_distance * (values(right - 1) / interval - &
        second_derivative(right - 1) * interval / 6.0_r64)
  end function spline_value

  subroutine read_blq_payload(path, manifest, result)
    character(len=*), intent(in) :: path
    type(reference_data_manifest_t), intent(in) :: manifest
    type(ocean_loading_coefficients_result_t), intent(inout) :: result
    integer(int8), allocatable :: bytes(:)
    integer(int8) :: trailing_byte
    type(sha256_result_t) :: digest
    character(len=2048) :: line
    character(len=:), allocatable :: retained_line
    character(len=32) :: record
    character(len=256) :: station_id
    integer :: component
    integer :: cursor
    integer :: record_component
    integer :: unit
    integer :: io_status
    integer :: tail_status
    integer :: close_status
    integer(i64) :: byte_count
    logical :: exists
    logical :: has_line

    result = ocean_loading_coefficients_result_t()
    inquire(file=path, exist=exists, size=byte_count, iostat=io_status)
    if (io_status /= 0) then
      call fail_coefficients(result, status_invalid_data, &
          "cannot inspect ocean-loading BLQ payload")
      return
    end if
    if (.not. exists) then
      call fail_coefficients(result, status_missing_data, &
          "ocean-loading BLQ payload does not exist")
      return
    end if
    if (byte_count /= manifest%byte_size .or. byte_count <= 0_i64 .or. &
        byte_count > int(huge(0), i64)) then
      call fail_coefficients(result, status_invalid_data, &
          "ocean-loading BLQ payload size does not match manifest")
      return
    end if
    allocate(bytes(int(byte_count)), stat=io_status)
    if (io_status /= 0) then
      call fail_coefficients(result, status_invalid_data, &
          "cannot allocate retained ocean-loading BLQ payload")
      return
    end if
    open(newunit=unit, file=path, status="old", action="read", &
        access="stream", form="unformatted", iostat=io_status)
    if (io_status /= 0) then
      call fail_coefficients(result, status_missing_data, &
          "cannot open ocean-loading BLQ payload")
      return
    end if
    read(unit, iostat=io_status) bytes
    read(unit, iostat=tail_status) trailing_byte
    close(unit, iostat=close_status)
    if (io_status /= 0 .or. tail_status >= 0 .or. close_status /= 0) then
      call fail_coefficients(result, status_invalid_data, &
          "ocean-loading BLQ payload cannot be retained exactly")
      return
    end if
    digest = sha256_bytes(bytes)
    if (.not. digest%has_value) then
      call fail_coefficients(result, digest%status%code, digest%status%message)
      return
    end if
    if (digest%digest /= manifest%sha256) then
      call fail_coefficients(result, status_invalid_data, &
          "ocean-loading BLQ payload SHA-256 does not match manifest")
      return
    end if
    if (.not. retained_bytes_are_ascii(bytes)) then
      call fail_coefficients(result, status_invalid_data, &
          "ocean-loading BLQ payload is not strict ASCII")
      return
    end if
    cursor = 1

    call next_retained_line(bytes, cursor, retained_line, has_line)
    if (.not. has_line .or. len(retained_line) >= len(line)) then
      call fail_coefficients(result, status_invalid_data, &
          "ocean-loading BLQ payload has no valid opening record")
      return
    end if
    line = ""
    line = retained_line
    if (trim(line) /= "begin_of_ocean_loading_blq") then
      call fail_coefficients(result, status_invalid_data, &
          "ocean-loading BLQ payload has no valid opening record")
      return
    end if
    call next_retained_line(bytes, cursor, retained_line, has_line)
    if (.not. has_line .or. len(retained_line) >= len(line)) then
      call fail_coefficients(result, status_invalid_data, &
          "ocean-loading BLQ payload has no station record")
      return
    end if
    line = ""
    line = retained_line
    record = ""
    station_id = ""
    read(line, *, iostat=io_status) record, station_id, &
        result%value%station_longitude_degrees, &
        result%value%station_latitude_degrees
    if (io_status /= 0 .or. trim(record) /= "station" .or. &
        len_trim(station_id) == 0 .or. len_trim(station_id) > &
            len(result%value%station_id)) then
      call fail_coefficients(result, status_invalid_data, &
          "ocean-loading BLQ station record is invalid")
      return
    end if
    result%value%station_id = trim(station_id)

    do component = 1, component_count
      call next_retained_line(bytes, cursor, retained_line, has_line)
      if (.not. has_line .or. len(retained_line) >= len(line)) then
        call fail_coefficients(result, status_invalid_data, &
            "ocean-loading BLQ amplitude record is missing")
        return
      end if
      line = ""
      line = retained_line
      record = ""
      read(line, *, iostat=io_status) record, record_component, &
          result%value%amplitude_uws_m(component, :)
      if (io_status /= 0 .or. trim(record) /= "amplitude" .or. &
          record_component /= component) then
        call fail_coefficients(result, status_invalid_data, &
            "ocean-loading BLQ amplitude record is invalid")
        return
      end if
    end do
    do component = 1, component_count
      call next_retained_line(bytes, cursor, retained_line, has_line)
      if (.not. has_line .or. len(retained_line) >= len(line)) then
        call fail_coefficients(result, status_invalid_data, &
            "ocean-loading BLQ phase record is missing")
        return
      end if
      line = ""
      line = retained_line
      record = ""
      read(line, *, iostat=io_status) record, record_component, &
          result%value%phase_lag_uws_degrees(component, :)
      if (io_status /= 0 .or. trim(record) /= "phase_lag" .or. &
          record_component /= component) then
        call fail_coefficients(result, status_invalid_data, &
            "ocean-loading BLQ phase record is invalid")
        return
      end if
    end do
    call next_retained_line(bytes, cursor, retained_line, has_line)
    if (.not. has_line .or. len(retained_line) >= len(line)) then
      call fail_coefficients(result, status_invalid_data, &
          "ocean-loading BLQ payload has no valid closing record")
      return
    end if
    line = ""
    line = retained_line
    if (trim(line) /= "end_of_ocean_loading_blq") then
      call fail_coefficients(result, status_invalid_data, &
          "ocean-loading BLQ payload has no valid closing record")
      return
    end if
    call next_retained_line(bytes, cursor, retained_line, has_line)
    if (has_line) then
      call fail_coefficients(result, status_invalid_data, &
          "ocean-loading BLQ payload has trailing records")
      return
    end if

    if (len_trim(manifest%model) > len(result%value%model_id) .or. &
        len_trim(manifest%release) > len(result%value%model_release) .or. &
        len_trim(manifest%conventions) > len(result%value%green_function)) then
      call fail_coefficients(result, status_invalid_data, &
          "ocean-loading BLQ manifest metadata would be truncated")
      return
    end if
    result%value%model_id = trim(manifest%model)
    result%value%model_release = trim(manifest%release)
    result%value%green_function = trim(manifest%conventions)
    result%value%reference_frame = trim(manifest%reference_frame)
    result%value%center_of_mass_correction_applied = &
        manifest%center_of_mass_correction_applied
    result%value%source_uri = trim(manifest%source_uri)
    result%value%source_sha256 = trim(manifest%upstream_sha256)
    result%value%coefficient_sha256 = trim(manifest%sha256)
    if (.not. valid_coefficients(result%value)) then
      call fail_coefficients(result, status_invalid_data, &
          "verified ocean-loading BLQ coefficients are physically invalid")
      return
    end if
    result%status%code = status_ok
    result%status%message = "ok"
    result%has_value = .true.
  end subroutine read_blq_payload

  pure function sibling_path(manifest_path, filename) result(path)
    character(len=*), intent(in) :: manifest_path
    character(len=*), intent(in) :: filename
    character(len=:), allocatable :: path
    integer :: slash

    slash = max(index(manifest_path, "/", back=.true.), &
        index(manifest_path, achar(92), back=.true.))
    if (slash == 0) then
      path = trim(filename)
    else
      path = manifest_path(:slash) // trim(filename)
    end if
  end function sibling_path

  pure logical function retained_bytes_are_ascii(bytes)
    integer(int8), intent(in) :: bytes(:)
    integer(int32) :: byte_value
    integer :: index_value

    retained_bytes_are_ascii = .false.
    do index_value = 1, size(bytes)
      byte_value = iand(int(bytes(index_value), int32), 255_int32)
      if (.not. (byte_value == 9 .or. byte_value == 10 .or. &
          byte_value == 13 .or. (byte_value >= 32 .and. byte_value <= 126))) return
    end do
    retained_bytes_are_ascii = .true.
  end function retained_bytes_are_ascii

  subroutine next_retained_line(bytes, cursor, line, has_line)
    integer(int8), intent(in) :: bytes(:)
    integer, intent(inout) :: cursor
    character(len=:), allocatable, intent(out) :: line
    logical, intent(out) :: has_line
    integer :: index_value
    integer :: line_end
    integer :: line_start

    if (cursor > size(bytes)) then
      line = ""
      has_line = .false.
      return
    end if
    line_start = cursor
    line_end = size(bytes)
    do index_value = line_start, size(bytes)
      if (iand(int(bytes(index_value), int32), 255_int32) == 10_int32) then
        line_end = index_value - 1
        cursor = index_value + 1
        exit
      end if
    end do
    if (line_end == size(bytes)) cursor = size(bytes) + 1
    if (line_end >= line_start) then
      if (iand(int(bytes(line_end), int32), 255_int32) == 13_int32) &
          line_end = line_end - 1
    end if
    if (line_end < line_start) then
      line = ""
    else
      line = repeat(" ", line_end - line_start + 1)
      do index_value = line_start, line_end
        line(index_value - line_start + 1:index_value - line_start + 1) = &
            achar(iand(int(bytes(index_value), int32), 255_int32))
      end do
    end if
    has_line = .true.
  end subroutine next_retained_line

  pure logical function blq_manifest_is_pinned(manifest)
    type(reference_data_manifest_t), intent(in) :: manifest

    blq_manifest_is_pinned = .false.
    if (.not. manifest%is_complete()) return
    if (.not. allocated(manifest%signal_class) .or. &
        .not. allocated(manifest%vector_basis) .or. &
        .not. allocated(manifest%earth_model) .or. &
        .not. allocated(manifest%license)) return
    blq_manifest_is_pinned = &
        trim(manifest%format) == "apsis-ocean-loading-blq" .and. &
        trim(manifest%time_scale) == "UTC" .and. &
        trim(manifest%units) == "m; degree" .and. &
        trim(manifest%signal_class) == "station-ocean-tidal-loading" .and. &
        trim(manifest%vector_basis) == "geodetic-up-west-south" .and. &
        trim(manifest%earth_model) == "GRS80" .and. &
        trim(manifest%extraction_policy) == &
            "station-specific; UWS principal-11 positive-phase-lag" .and. &
        ((trim(manifest%reference_frame) == "CE" .and. &
          .not. manifest%center_of_mass_correction_applied) .or. &
         (trim(manifest%reference_frame) == "CM" .and. &
          manifest%center_of_mass_correction_applied))
  end function blq_manifest_is_pinned

  pure logical function valid_coefficients(coefficients)
    type(ocean_loading_coefficients_t), intent(in) :: coefficients
    logical :: frame_consistent

    frame_consistent = &
        (trim(coefficients%reference_frame) == "CE" .and. &
         .not. coefficients%center_of_mass_correction_applied) .or. &
        (trim(coefficients%reference_frame) == "CM" .and. &
         coefficients%center_of_mass_correction_applied)
    valid_coefficients = &
        all(ieee_is_finite(coefficients%amplitude_uws_m)) .and. &
        all(ieee_is_finite(coefficients%phase_lag_uws_degrees)) .and. &
        all(coefficients%amplitude_uws_m >= 0.0_r64) .and. &
        maxval(coefficients%amplitude_uws_m) <= maximum_amplitude_m .and. &
        maxval(abs(coefficients%phase_lag_uws_degrees)) <= &
            maximum_phase_lag_degrees .and. &
        len_trim(coefficients%station_id) > 0 .and. &
        ieee_is_finite(coefficients%station_longitude_degrees) .and. &
        ieee_is_finite(coefficients%station_latitude_degrees) .and. &
        abs(coefficients%station_longitude_degrees) <= 180.0_r64 .and. &
        abs(coefficients%station_latitude_degrees) <= 90.0_r64 .and. &
        len_trim(coefficients%model_id) > 0 .and. &
        len_trim(coefficients%model_release) > 0 .and. &
        len_trim(coefficients%green_function) > 0 .and. &
        len_trim(coefficients%source_uri) > 0 .and. &
        valid_sha256(coefficients%source_sha256) .and. frame_consistent
    valid_coefficients = valid_coefficients .and. &
        valid_sha256(coefficients%coefficient_sha256)
  end function valid_coefficients

  pure real(r64) function longitude_difference_degrees(left, right)
    real(r64), intent(in) :: left
    real(r64), intent(in) :: right

    longitude_difference_degrees = abs( &
        modulo(left - right + 180.0_r64, 360.0_r64) - 180.0_r64)
  end function longitude_difference_degrees

  pure logical function valid_sha256(value)
    character(len=*), intent(in) :: value
    integer :: character_index

    valid_sha256 = len_trim(value) == 64
    if (.not. valid_sha256) return
    do character_index = 1, 64
      if (index("0123456789abcdefABCDEF", value(character_index:character_index)) == 0) then
        valid_sha256 = .false.
        return
      end if
    end do
  end function valid_sha256

  subroutine fail_coefficients(result, code, message)
    type(ocean_loading_coefficients_result_t), intent(inout) :: result
    integer, intent(in) :: code
    character(len=*), intent(in) :: message

    result%value = ocean_loading_coefficients_t()
    result%status%code = code
    result%status%message = message
    result%has_value = .false.
  end subroutine fail_coefficients

  subroutine fail(result, message)
    type(ocean_loading_result_t), intent(inout) :: result
    character(len=*), intent(in) :: message

    result%status%code = status_invalid_argument
    result%status%message = message
    result%has_value = .false.
  end subroutine fail

end module apsis_ocean_tidal_loading
