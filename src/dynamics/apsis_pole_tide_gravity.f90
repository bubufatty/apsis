module apsis_pole_tide_gravity
  !! IERS Conventions (2010), Chapter 6 pole-tide gravity.
  !!
  !! The provider evaluates the conventional mean pole, the solid-Earth
  !! pole tide, and the degree-2 ocean pole tide.  Coefficients are fully
  !! normalized, tide-only, and are applied in ITRS without a central term.
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use apsis_gravity_evaluation, only: gravity_evaluation_result_t, &
      icgem_gravity_evaluator_result_t, &
      prepare_gravity_evaluator_from_coefficients
  use apsis_kinds, only: i32, r64
  use apsis_status, only: operation_status_t, status_invalid_argument, &
      status_invalid_data, status_ok
  use apsis_time_types, only: epoch_t, time_scale_tt
  implicit none
  private

  integer(i32), parameter, public :: pole_tide_maximum_degree = 2_i32
  integer(i32), parameter, public :: pole_tide_maximum_order = 1_i32
  integer, parameter, public :: pole_tide_coefficient_count = 6
  real(r64), parameter, public :: pole_tide_arcsecond_to_radian = &
      acos(-1.0_r64) / (180.0_r64 * 3600.0_r64)
  character(len=*), parameter, public :: pole_tide_model_id = &
      'IERS-2010-Chapter-6-solid-and-degree2-ocean-pole-tide'

  type, public :: iers2010_mean_pole_result_t
    real(r64) :: years_since_j2000 = 0.0_r64
    real(r64) :: decimal_julian_year = 0.0_r64
    real(r64) :: mean_pole_arcsec(2) = 0.0_r64
    type(operation_status_t) :: status
    logical :: has_value = .false.
  end type iers2010_mean_pole_result_t

  type, public :: pole_tide_coefficients_result_t
    real(r64) :: delta_cbar(pole_tide_coefficient_count) = 0.0_r64
    real(r64) :: delta_sbar(pole_tide_coefficient_count) = 0.0_r64
    real(r64) :: solid_delta_cbar(pole_tide_coefficient_count) = 0.0_r64
    real(r64) :: solid_delta_sbar(pole_tide_coefficient_count) = 0.0_r64
    real(r64) :: ocean_delta_cbar(pole_tide_coefficient_count) = 0.0_r64
    real(r64) :: ocean_delta_sbar(pole_tide_coefficient_count) = 0.0_r64
    real(r64) :: observed_pole_arcsec(2) = 0.0_r64
    real(r64) :: mean_pole_arcsec(2) = 0.0_r64
    real(r64) :: m1_arcsec = 0.0_r64
    real(r64) :: m2_arcsec = 0.0_r64
    type(operation_status_t) :: status
    logical :: fully_normalized = .false.
    logical :: no_condon_shortley_phase = .false.
    logical :: solid_pole_tide_included = .false.
    logical :: ocean_pole_tide_degree2_included = .false.
    logical :: has_value = .false.
  end type pole_tide_coefficients_result_t

  type, public :: pole_tide_gravity_result_t
    type(pole_tide_coefficients_result_t) :: coefficients
    real(r64) :: potential_m2_per_s2 = 0.0_r64
    real(r64) :: acceleration_itrs_m_per_s2(3) = 0.0_r64
    real(r64) :: position_jacobian_itrs_per_s2(3, 3) = 0.0_r64
    real(r64) :: gm_partial_itrs_per_m2(3) = 0.0_r64
    type(operation_status_t) :: status
    logical :: includes_newtonian_central = .false.
    logical :: replaces_static_gravity = .false.
    logical :: has_value = .false.
  end type pole_tide_gravity_result_t

  public :: compute_iers2010_mean_pole
  public :: compute_iers2010_pole_tide_coefficients
  public :: evaluate_iers2010_pole_tide_gravity

contains

  function compute_iers2010_mean_pole(epoch_tt) result(result)
    !! IERS 2010 equations (7.25a,b), with coordinates returned in arcsec.
    type(epoch_t), intent(in) :: epoch_tt
    type(iers2010_mean_pole_result_t) :: result
    real(r64), parameter :: j2000_jd_tt = 2451545.0_r64
    real(r64), parameter :: julian_year_days = 365.25_r64
    real(r64) :: t
    real(r64) :: mean_mas(2)

    result = iers2010_mean_pole_result_t()
    if (epoch_tt%scale /= time_scale_tt .or. &
        .not. ieee_is_finite(epoch_tt%jd%part1) .or. &
        .not. ieee_is_finite(epoch_tt%jd%part2)) then
      call fail_mean_pole(result, status_invalid_argument, &
          'IERS mean pole requires a finite TT epoch')
      return
    end if
    t = ((epoch_tt%jd%part1 - j2000_jd_tt) + epoch_tt%jd%part2) / &
        julian_year_days
    if (.not. ieee_is_finite(t) .or. abs(t) > 200.0_r64) then
      call fail_mean_pole(result, status_invalid_argument, &
          'IERS mean-pole model is restricted to 1800--2200')
      return
    end if

    result%years_since_j2000 = t
    result%decimal_julian_year = 2000.0_r64 + t
    if (result%decimal_julian_year < 2010.0_r64) then
      mean_mas(1) = 55.974_r64 + 1.8243_r64 * t + &
          0.18413_r64 * t**2 + 0.007024_r64 * t**3
      mean_mas(2) = 346.346_r64 + 1.7896_r64 * t - &
          0.10729_r64 * t**2 - 0.000908_r64 * t**3
    else
      mean_mas(1) = 23.513_r64 + 7.6141_r64 * t
      mean_mas(2) = 358.891_r64 - 0.6287_r64 * t
    end if
    result%mean_pole_arcsec = 1.0e-3_r64 * mean_mas
    if (.not. all(ieee_is_finite(result%mean_pole_arcsec))) then
      call fail_mean_pole(result, status_invalid_data, &
          'IERS mean-pole evaluation overflowed')
      return
    end if
    result%status%code = status_ok
    result%status%message = 'ok'
    result%has_value = .true.
  end function compute_iers2010_mean_pole

  function compute_iers2010_pole_tide_coefficients( &
      epoch_tt, xp_radians, yp_radians) result(result)
    !! IERS 2010 equations (6.21) and (6.23), where
    !! m1 = xp - mean_x and m2 = -(yp - mean_y), in arcseconds.
    type(epoch_t), intent(in) :: epoch_tt
    real(r64), intent(in) :: xp_radians
    real(r64), intent(in) :: yp_radians
    type(pole_tide_coefficients_result_t) :: result
    type(iers2010_mean_pole_result_t) :: mean_pole
    integer :: c21

    result = pole_tide_coefficients_result_t()
    if (.not. ieee_is_finite(xp_radians) .or. &
        .not. ieee_is_finite(yp_radians)) then
      call fail_coefficients(result, status_invalid_argument, &
          'pole tide requires finite polar motion in radians')
      return
    end if
    mean_pole = compute_iers2010_mean_pole(epoch_tt)
    if (.not. mean_pole%has_value) then
      result%status = mean_pole%status
      return
    end if

    result%observed_pole_arcsec = [xp_radians, yp_radians] / &
        pole_tide_arcsecond_to_radian
    result%mean_pole_arcsec = mean_pole%mean_pole_arcsec
    result%m1_arcsec = result%observed_pole_arcsec(1) - &
        result%mean_pole_arcsec(1)
    result%m2_arcsec = -(result%observed_pole_arcsec(2) - &
        result%mean_pole_arcsec(2))
    c21 = packed_index(2, 1)

    result%solid_delta_cbar(c21) = -1.333e-9_r64 * &
        (result%m1_arcsec + 0.0115_r64 * result%m2_arcsec)
    result%solid_delta_sbar(c21) = -1.333e-9_r64 * &
        (result%m2_arcsec - 0.0115_r64 * result%m1_arcsec)
    result%ocean_delta_cbar(c21) = -2.1778e-10_r64 * &
        (result%m1_arcsec - 0.01724_r64 * result%m2_arcsec)
    result%ocean_delta_sbar(c21) = -1.7232e-10_r64 * &
        (result%m2_arcsec - 0.03365_r64 * result%m1_arcsec)
    result%delta_cbar = result%solid_delta_cbar + result%ocean_delta_cbar
    result%delta_sbar = result%solid_delta_sbar + result%ocean_delta_sbar
    if (.not. all(ieee_is_finite(result%delta_cbar)) .or. &
        .not. all(ieee_is_finite(result%delta_sbar))) then
      call fail_coefficients(result, status_invalid_data, &
          'pole-tide coefficient evaluation overflowed')
      return
    end if
    result%fully_normalized = .true.
    result%no_condon_shortley_phase = .true.
    result%solid_pole_tide_included = .true.
    result%ocean_pole_tide_degree2_included = .true.
    result%status%code = status_ok
    result%status%message = 'ok'
    result%has_value = .true.
  end function compute_iers2010_pole_tide_coefficients

  function evaluate_iers2010_pole_tide_gravity(epoch_tt, xp_radians, &
      yp_radians, earth_gm_m3_per_s2, earth_reference_radius_m, &
      spacecraft_position_itrs_m, include_position_jacobian) result(result)
    type(epoch_t), intent(in) :: epoch_tt
    real(r64), intent(in) :: xp_radians
    real(r64), intent(in) :: yp_radians
    real(r64), intent(in) :: earth_gm_m3_per_s2
    real(r64), intent(in) :: earth_reference_radius_m
    real(r64), intent(in) :: spacecraft_position_itrs_m(3)
    logical, intent(in), optional :: include_position_jacobian
    type(pole_tide_gravity_result_t) :: result
    type(icgem_gravity_evaluator_result_t) :: prepared
    type(gravity_evaluation_result_t) :: evaluated
    logical :: compute_jacobian

    result = pole_tide_gravity_result_t()
    compute_jacobian = .true.
    if (present(include_position_jacobian)) compute_jacobian = &
        include_position_jacobian
    if (.not. ieee_is_finite(earth_gm_m3_per_s2) .or. &
        earth_gm_m3_per_s2 <= 1.0e10_r64 .or. &
        .not. ieee_is_finite(earth_reference_radius_m) .or. &
        earth_reference_radius_m <= 1.0e6_r64 .or. &
        .not. all(ieee_is_finite(spacecraft_position_itrs_m)) .or. &
        norm2(spacecraft_position_itrs_m) <= earth_reference_radius_m) then
      call fail_gravity(result, status_invalid_argument, &
          'pole-tide force requires finite exterior ITRS SI inputs')
      return
    end if
    result%coefficients = compute_iers2010_pole_tide_coefficients( &
        epoch_tt, xp_radians, yp_radians)
    if (.not. result%coefficients%has_value) then
      result%status = result%coefficients%status
      return
    end if
    prepared = prepare_gravity_evaluator_from_coefficients( &
        earth_gm_m3_per_s2, earth_reference_radius_m, &
        result%coefficients%delta_cbar, result%coefficients%delta_sbar, &
        pole_tide_maximum_degree, pole_tide_maximum_order)
    if (.not. prepared%has_value) then
      result%status = prepared%status
      return
    end if
    evaluated = prepared%value%evaluate_perturbing(spacecraft_position_itrs_m, &
        include_position_jacobian=compute_jacobian)
    if (.not. evaluated%has_value) then
      result%status = evaluated%status
      return
    end if

    result%potential_m2_per_s2 = evaluated%potential_m2_per_s2
    result%acceleration_itrs_m_per_s2 = evaluated%acceleration_itrs_m_per_s2
    result%position_jacobian_itrs_per_s2 = &
        evaluated%position_jacobian_itrs_per_s2
    result%gm_partial_itrs_per_m2 = evaluated%gm_partial_per_m2
    result%includes_newtonian_central = .false.
    result%replaces_static_gravity = .false.
    result%status%code = status_ok
    result%status%message = 'ok'
    result%has_value = .true.
  end function evaluate_iers2010_pole_tide_gravity

  pure integer function packed_index(degree, order)
    integer, intent(in) :: degree
    integer, intent(in) :: order

    packed_index = degree * (degree + 1) / 2 + order + 1
  end function packed_index

  subroutine fail_mean_pole(result, code, message)
    type(iers2010_mean_pole_result_t), intent(inout) :: result
    integer(i32), intent(in) :: code
    character(len=*), intent(in) :: message

    result%status%code = code
    result%status%message = trim(message)
    result%has_value = .false.
  end subroutine fail_mean_pole

  subroutine fail_coefficients(result, code, message)
    type(pole_tide_coefficients_result_t), intent(inout) :: result
    integer(i32), intent(in) :: code
    character(len=*), intent(in) :: message

    result%status%code = code
    result%status%message = trim(message)
    result%has_value = .false.
  end subroutine fail_coefficients

  subroutine fail_gravity(result, code, message)
    type(pole_tide_gravity_result_t), intent(inout) :: result
    integer(i32), intent(in) :: code
    character(len=*), intent(in) :: message

    result%status%code = code
    result%status%message = trim(message)
    result%has_value = .false.
  end subroutine fail_gravity

end module apsis_pole_tide_gravity
