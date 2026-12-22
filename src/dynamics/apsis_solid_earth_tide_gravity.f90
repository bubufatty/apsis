module apsis_solid_earth_tide_gravity
  !! IERS Conventions (2010), Chapter 6, Step-1 solid-Earth-tide gravity.
  !!
  !! The provider returns only the time-variable n=2..4 perturbation.  Its
  !! inputs are explicitly ITRS and SI, and it accepts only a tide-free base
  !! field: the permanent part of the direct tide is therefore retained.  A
  !! zero-tide field needs the separate IERS Step-3 correction and is rejected
  !! rather than silently mixed with this coefficient set.
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use apsis_gravity_evaluation, only: gravity_evaluation_result_t, &
      icgem_gravity_evaluator_result_t, &
      prepare_gravity_evaluator_from_coefficients
  use apsis_got56_ocean_tide, only: got56_doodson_beta
  use apsis_kinds, only: i32, r64
  use apsis_status, only: operation_status_t, status_invalid_argument, &
      status_invalid_data, status_ok
  use apsis_time_types, only: epoch_t, time_scale_tt, time_scale_ut1
  implicit none
  private

  integer(i32), parameter, public :: solid_earth_tide_system_tide_free = 1_i32
  integer(i32), parameter, public :: solid_earth_tide_system_zero_tide = 2_i32
  integer(i32), parameter, public :: solid_earth_tide_maximum_degree = 4_i32
  integer(i32), parameter, public :: solid_earth_tide_maximum_order = 4_i32
  integer, parameter, public :: solid_earth_tide_coefficient_count = 15
  character(len=*), parameter, public :: solid_earth_tide_model_id = &
      'IERS-2010-Chapter-6-solid-Earth-tide-Step-1'
  character(len=*), parameter, public :: solid_earth_tide_step12_model_id = &
      'IERS-2010-Chapter-6-solid-Earth-tide-Steps-1-and-2'

  ! IERS 2010 Tables 6.5a--c.  Doodson digits two through six carry the
  ! conventional +5 offset and are decoded at evaluation time.  Amplitudes
  ! are fully normalized Stokes coefficients in units of 1e-12.
  integer, parameter :: diurnal_term_count = 48
  character(len=6), parameter :: diurnal_doodson(diurnal_term_count) = [ &
      character(len=6) :: &
      '125755', '127555', '135645', '135655', '137455', '145545', &
      '145555', '147555', '153655', '155445', '155455', '155655', &
      '155665', '157455', '157465', '162556', '163545', '163555', &
      '164554', '164556', '165345', '165535', '165545', '165555', &
      '165565', '165575', '166455', '166544', '166554', '166556', &
      '166564', '167355', '167365', '167555', '167565', '168554', &
      '173655', '173665', '175445', '175455', '175465', '183555', &
      '185355', '185555', '185565', '185575', '195455', '195465']
  real(r64), parameter :: diurnal_in_phase(diurnal_term_count) = [ &
      -0.1_r64, -0.1_r64, -0.1_r64, -0.7_r64, -0.1_r64, -1.3_r64, &
      -6.8_r64,  0.1_r64,  0.1_r64,  0.1_r64,  0.4_r64,  1.3_r64, &
       0.3_r64,  0.3_r64,  0.1_r64, -1.9_r64,  0.5_r64,-43.4_r64, &
       0.6_r64,  1.6_r64,  0.1_r64,  0.1_r64, -8.8_r64,470.9_r64, &
      68.1_r64, -1.6_r64,  0.1_r64, -0.1_r64,-20.6_r64,  0.3_r64, &
      -0.3_r64, -0.2_r64, -0.1_r64, -5.0_r64,  0.2_r64, -0.2_r64, &
      -0.5_r64, -0.1_r64,  0.1_r64, -2.1_r64, -0.4_r64, -0.2_r64, &
      -0.1_r64, -0.6_r64, -0.4_r64, -0.1_r64, -0.1_r64, -0.1_r64]
  real(r64), parameter :: diurnal_out_of_phase(diurnal_term_count) = [ &
       0.0_r64, 0.0_r64, 0.0_r64, 0.1_r64, 0.0_r64, 0.1_r64, &
       0.6_r64, 0.0_r64, 0.0_r64, 0.0_r64, 0.0_r64,-0.1_r64, &
       0.0_r64, 0.0_r64, 0.0_r64, 0.1_r64, 0.0_r64, 2.9_r64, &
       0.0_r64,-0.1_r64, 0.0_r64, 0.0_r64, 0.5_r64,-30.2_r64, &
      -4.6_r64, 0.1_r64, 0.0_r64, 0.0_r64,-0.3_r64, 0.0_r64, &
       0.0_r64, 0.0_r64, 0.0_r64, 0.3_r64, 0.0_r64, 0.0_r64, &
       0.0_r64, 0.0_r64, 0.0_r64, 0.1_r64, 0.0_r64, 0.0_r64, &
       0.0_r64, 0.0_r64, 0.0_r64, 0.0_r64, 0.0_r64, 0.0_r64]

  integer, parameter :: zonal_term_count = 21
  character(len=6), parameter :: zonal_doodson(zonal_term_count) = [ &
      character(len=6) :: &
      '055565', '055575', '056554', '057555', '057565', '058554', &
      '063655', '065445', '065455', '065465', '065655', '073555', &
      '075355', '075555', '075565', '075575', '083655', '085455', &
      '085465', '093555', '095355']
  real(r64), parameter :: zonal_in_phase(zonal_term_count) = [ &
      16.6_r64,-0.1_r64,-1.2_r64,-5.5_r64, 0.1_r64,-0.3_r64, &
      -0.3_r64, 0.1_r64,-1.2_r64, 0.1_r64, 0.1_r64, 0.0_r64, &
       0.0_r64, 0.6_r64, 0.2_r64, 0.0_r64, 0.1_r64, 0.4_r64, &
       0.2_r64, 0.1_r64, 0.1_r64]
  real(r64), parameter :: zonal_out_of_phase(zonal_term_count) = [ &
      -6.7_r64, 0.1_r64, 0.8_r64, 4.3_r64,-0.1_r64, 0.2_r64, &
       0.7_r64,-0.2_r64, 3.7_r64,-0.2_r64,-0.2_r64, 0.6_r64, &
       0.3_r64, 6.3_r64, 2.6_r64, 0.2_r64, 0.2_r64, 1.1_r64, &
       0.5_r64, 0.2_r64, 0.1_r64]

  integer, parameter :: semidiurnal_term_count = 2
  character(len=6), parameter :: semidiurnal_doodson( &
      semidiurnal_term_count) = [character(len=6) :: '245655', '255555']
  real(r64), parameter :: semidiurnal_in_phase(semidiurnal_term_count) = &
      [-0.3_r64, -1.2_r64]
  real(r64), parameter :: step2_amplitude_scale = 1.0e-12_r64

  type, public :: solid_earth_tide_coefficients_result_t
    real(r64) :: delta_cbar(solid_earth_tide_coefficient_count) = 0.0_r64
    real(r64) :: delta_sbar(solid_earth_tide_coefficient_count) = 0.0_r64
    integer(i32) :: base_tide_system = 0_i32
    integer(i32) :: maximum_degree = -1_i32
    integer(i32) :: maximum_order = -1_i32
    type(operation_status_t) :: status
    logical :: fully_normalized = .false.
    logical :: no_condon_shortley_phase = .false.
    logical :: step1_included = .false.
    logical :: frequency_corrections_included = .false.
    logical :: permanent_tide_included = .false.
    logical :: has_value = .false.
  end type solid_earth_tide_coefficients_result_t

  type, public :: solid_earth_tide_gravity_result_t
    type(solid_earth_tide_coefficients_result_t) :: coefficients
    real(r64) :: potential_m2_per_s2 = 0.0_r64
    real(r64) :: acceleration_itrs_m_per_s2(3) = 0.0_r64
    real(r64) :: position_jacobian_itrs_per_s2(3, 3) = 0.0_r64
    integer(i32) :: base_tide_system = 0_i32
    type(operation_status_t) :: status
    logical :: includes_newtonian_central = .false.
    logical :: replaces_static_gravity = .false.
    logical :: frequency_corrections_included = .false.
    logical :: permanent_tide_included = .false.
    logical :: has_value = .false.
  end type solid_earth_tide_gravity_result_t

  public :: evaluate_iers2010_solid_earth_tide_step12

contains

  function compute_iers2010_solid_earth_tide_step1_coefficients( &
      earth_gm_m3_per_s2, earth_reference_radius_m, &
      body_positions_itrs_m, body_gm_m3_per_s2, base_tide_system) result(result)
    !! Equations (6.6) and (6.7), using the anelastic nominal Love numbers
    !! from IERS 2010 Table 6.3.  Body columns are Moon and Sun, in either
    !! order; only their geocentric ITRS vectors and GMs enter the formula.
    real(r64), intent(in) :: earth_gm_m3_per_s2
    real(r64), intent(in) :: earth_reference_radius_m
    real(r64), intent(in) :: body_positions_itrs_m(3, 2)
    real(r64), intent(in) :: body_gm_m3_per_s2(2)
    integer(i32), intent(in) :: base_tide_system
    type(solid_earth_tide_coefficients_result_t) :: result

    real(r64), parameter :: degree2_love_real(0:2) = &
        [0.30190_r64, 0.29830_r64, 0.30102_r64]
    real(r64), parameter :: degree2_love_imag(0:2) = &
        [-0.00000_r64, -0.00144_r64, -0.00130_r64]
    real(r64), parameter :: degree2_love_plus(0:2) = &
        [-0.00089_r64, -0.00080_r64, -0.00057_r64]
    real(r64), parameter :: degree3_love(0:3) = &
        [0.093_r64, 0.093_r64, 0.093_r64, 0.094_r64]
    real(r64) :: normalized_legendre(0:3, 0:3)
    real(r64) :: distance_m
    real(r64) :: longitude
    real(r64) :: cosine_longitude
    real(r64) :: sine_longitude
    real(r64) :: gm_ratio
    real(r64) :: radial_ratio
    real(r64) :: scale
    integer :: body
    integer :: degree
    integer :: order
    integer :: packed

    result = solid_earth_tide_coefficients_result_t()
    result%base_tide_system = base_tide_system
    if (base_tide_system /= solid_earth_tide_system_tide_free) then
      call fail_coefficients(result, status_invalid_argument, &
          'Step-1 provider currently requires a tide-free base field')
      return
    end if
    if (.not. ieee_is_finite(earth_gm_m3_per_s2) .or. &
        earth_gm_m3_per_s2 <= 1.0e10_r64 .or. &
        .not. ieee_is_finite(earth_reference_radius_m) .or. &
        earth_reference_radius_m <= 1.0e6_r64) then
      call fail_coefficients(result, status_invalid_argument, &
          'solid-Earth tide requires finite positive Earth GM and radius in SI')
      return
    end if
    if (.not. all(ieee_is_finite(body_positions_itrs_m)) .or. &
        .not. all(ieee_is_finite(body_gm_m3_per_s2)) .or. &
        any(body_gm_m3_per_s2 <= 0.0_r64)) then
      call fail_coefficients(result, status_invalid_argument, &
          'solid-Earth tide requires finite positive Moon/Sun body states and GMs')
      return
    end if

    do body = 1, 2
      distance_m = norm2(body_positions_itrs_m(:, body))
      if (.not. ieee_is_finite(distance_m) .or. &
          distance_m <= earth_reference_radius_m) then
        call fail_coefficients(result, status_invalid_argument, &
            'tide-generating body must lie outside the Earth reference radius')
        return
      end if
      call fully_normalized_legendre_degree3( &
          body_positions_itrs_m(3, body) / distance_m, normalized_legendre)
      longitude = atan2(body_positions_itrs_m(2, body), &
          body_positions_itrs_m(1, body))
      gm_ratio = body_gm_m3_per_s2(body) / earth_gm_m3_per_s2
      radial_ratio = earth_reference_radius_m / distance_m

      degree = 2
      do order = 0, degree
        cosine_longitude = cos(real(order, r64) * longitude)
        sine_longitude = sin(real(order, r64) * longitude)
        scale = gm_ratio * radial_ratio**3 * &
            normalized_legendre(degree, order) / 5.0_r64
        packed = packed_index(degree, order)
        result%delta_cbar(packed) = result%delta_cbar(packed) + scale * &
            (degree2_love_real(order) * cosine_longitude + &
             degree2_love_imag(order) * sine_longitude)
        result%delta_sbar(packed) = result%delta_sbar(packed) + scale * &
            (degree2_love_real(order) * sine_longitude - &
             degree2_love_imag(order) * cosine_longitude)

        packed = packed_index(4, order)
        scale = gm_ratio * radial_ratio**3 * &
            normalized_legendre(2, order) / 5.0_r64
        result%delta_cbar(packed) = result%delta_cbar(packed) + &
            scale * degree2_love_plus(order) * cosine_longitude
        result%delta_sbar(packed) = result%delta_sbar(packed) + &
            scale * degree2_love_plus(order) * sine_longitude
      end do

      degree = 3
      do order = 0, degree
        cosine_longitude = cos(real(order, r64) * longitude)
        sine_longitude = sin(real(order, r64) * longitude)
        scale = degree3_love(order) * gm_ratio * radial_ratio**4 * &
            normalized_legendre(degree, order) / 7.0_r64
        packed = packed_index(degree, order)
        result%delta_cbar(packed) = result%delta_cbar(packed) + &
            scale * cosine_longitude
        result%delta_sbar(packed) = result%delta_sbar(packed) + &
            scale * sine_longitude
      end do
    end do

    if (.not. all(ieee_is_finite(result%delta_cbar)) .or. &
        .not. all(ieee_is_finite(result%delta_sbar))) then
      call fail_coefficients(result, status_invalid_data, &
          'solid-Earth tide coefficient evaluation overflowed')
      return
    end if
    result%maximum_degree = solid_earth_tide_maximum_degree
    result%maximum_order = solid_earth_tide_maximum_order
    result%fully_normalized = .true.
    result%no_condon_shortley_phase = .true.
    result%step1_included = .true.
    result%frequency_corrections_included = .false.
    result%permanent_tide_included = .true.
    result%status%code = status_ok
    result%status%message = 'ok'
    result%has_value = .true.
  end function compute_iers2010_solid_earth_tide_step1_coefficients

  function compute_iers2010_solid_earth_tide_step2_coefficients( &
      epoch_tt, epoch_ut1) result(result)
    !! IERS 2010 equations (6.8a--e) and Tables 6.5a--c.  The tabulated
    !! amplitudes already contain the Love-number and tide-height factors.
    type(epoch_t), intent(in) :: epoch_tt
    type(epoch_t), intent(in) :: epoch_ut1
    type(solid_earth_tide_coefficients_result_t) :: result
    type(operation_status_t) :: phase_status
    real(r64) :: beta(6)
    real(r64) :: phase
    integer :: term

    result = solid_earth_tide_coefficients_result_t()
    result%base_tide_system = solid_earth_tide_system_tide_free
    if (epoch_tt%scale /= time_scale_tt .or. &
        epoch_ut1%scale /= time_scale_ut1 .or. &
        .not. ieee_is_finite(epoch_tt%jd%part1) .or. &
        .not. ieee_is_finite(epoch_tt%jd%part2) .or. &
        .not. ieee_is_finite(epoch_ut1%jd%part1) .or. &
        .not. ieee_is_finite(epoch_ut1%jd%part2)) then
      call fail_coefficients(result, status_invalid_argument, &
          'solid-Earth tide Step 2 requires finite TT and UT1 epochs')
      return
    end if
    call got56_doodson_beta(epoch_tt, epoch_ut1, beta, phase_status)
    if (phase_status%code /= status_ok) then
      result%status = phase_status
      return
    end if

    do term = 1, zonal_term_count
      phase = doodson_phase(zonal_doodson(term), beta)
      result%delta_cbar(packed_index(2, 0)) = &
          result%delta_cbar(packed_index(2, 0)) + &
          step2_amplitude_scale * (zonal_in_phase(term) * cos(phase) - &
          zonal_out_of_phase(term) * sin(phase))
    end do
    do term = 1, diurnal_term_count
      phase = doodson_phase(diurnal_doodson(term), beta)
      result%delta_cbar(packed_index(2, 1)) = &
          result%delta_cbar(packed_index(2, 1)) + &
          step2_amplitude_scale * (diurnal_in_phase(term) * sin(phase) + &
          diurnal_out_of_phase(term) * cos(phase))
      result%delta_sbar(packed_index(2, 1)) = &
          result%delta_sbar(packed_index(2, 1)) + &
          step2_amplitude_scale * (diurnal_in_phase(term) * cos(phase) - &
          diurnal_out_of_phase(term) * sin(phase))
    end do
    do term = 1, semidiurnal_term_count
      phase = doodson_phase(semidiurnal_doodson(term), beta)
      result%delta_cbar(packed_index(2, 2)) = &
          result%delta_cbar(packed_index(2, 2)) + &
          step2_amplitude_scale * semidiurnal_in_phase(term) * cos(phase)
      result%delta_sbar(packed_index(2, 2)) = &
          result%delta_sbar(packed_index(2, 2)) - &
          step2_amplitude_scale * semidiurnal_in_phase(term) * sin(phase)
    end do
    if (.not. all(ieee_is_finite(result%delta_cbar)) .or. &
        .not. all(ieee_is_finite(result%delta_sbar))) then
      call fail_coefficients(result, status_invalid_data, &
          'solid-Earth tide Step-2 coefficient evaluation overflowed')
      return
    end if
    result%maximum_degree = 2_i32
    result%maximum_order = 2_i32
    result%fully_normalized = .true.
    result%no_condon_shortley_phase = .true.
    result%step1_included = .false.
    result%frequency_corrections_included = .true.
    result%permanent_tide_included = .false.
    result%status%code = status_ok
    result%status%message = 'ok'
    result%has_value = .true.
  end function compute_iers2010_solid_earth_tide_step2_coefficients

  function compute_iers2010_solid_earth_tide_step12_coefficients( &
      earth_gm_m3_per_s2, earth_reference_radius_m, &
      body_positions_itrs_m, body_gm_m3_per_s2, base_tide_system, &
      epoch_tt, epoch_ut1) result(result)
    real(r64), intent(in) :: earth_gm_m3_per_s2
    real(r64), intent(in) :: earth_reference_radius_m
    real(r64), intent(in) :: body_positions_itrs_m(3, 2)
    real(r64), intent(in) :: body_gm_m3_per_s2(2)
    integer(i32), intent(in) :: base_tide_system
    type(epoch_t), intent(in) :: epoch_tt
    type(epoch_t), intent(in) :: epoch_ut1
    type(solid_earth_tide_coefficients_result_t) :: result
    type(solid_earth_tide_coefficients_result_t) :: frequency

    result = compute_iers2010_solid_earth_tide_step1_coefficients( &
        earth_gm_m3_per_s2, earth_reference_radius_m, &
        body_positions_itrs_m, body_gm_m3_per_s2, base_tide_system)
    if (.not. result%has_value) return
    frequency = compute_iers2010_solid_earth_tide_step2_coefficients( &
        epoch_tt, epoch_ut1)
    if (.not. frequency%has_value) then
      result%status = frequency%status
      result%has_value = .false.
      return
    end if
    result%delta_cbar = result%delta_cbar + frequency%delta_cbar
    result%delta_sbar = result%delta_sbar + frequency%delta_sbar
    result%frequency_corrections_included = .true.
    result%status%code = status_ok
    result%status%message = 'ok'
    result%has_value = .true.
  end function compute_iers2010_solid_earth_tide_step12_coefficients

  function evaluate_iers2010_solid_earth_tide_step12(earth_gm_m3_per_s2, &
      earth_reference_radius_m, body_positions_itrs_m, body_gm_m3_per_s2, &
      spacecraft_position_itrs_m, base_tide_system, epoch_tt, epoch_ut1, &
      include_position_jacobian) result(result)
    real(r64), intent(in) :: earth_gm_m3_per_s2
    real(r64), intent(in) :: earth_reference_radius_m
    real(r64), intent(in) :: body_positions_itrs_m(3, 2)
    real(r64), intent(in) :: body_gm_m3_per_s2(2)
    real(r64), intent(in) :: spacecraft_position_itrs_m(3)
    integer(i32), intent(in) :: base_tide_system
    type(epoch_t), intent(in) :: epoch_tt
    type(epoch_t), intent(in) :: epoch_ut1
    logical, intent(in), optional :: include_position_jacobian
    type(solid_earth_tide_gravity_result_t) :: result
    type(icgem_gravity_evaluator_result_t) :: prepared
    type(gravity_evaluation_result_t) :: evaluated
    logical :: compute_jacobian

    result = solid_earth_tide_gravity_result_t()
    result%base_tide_system = base_tide_system
    compute_jacobian = .true.
    if (present(include_position_jacobian)) compute_jacobian = &
        include_position_jacobian
    if (.not. all(ieee_is_finite(spacecraft_position_itrs_m)) .or. &
        norm2(spacecraft_position_itrs_m) <= earth_reference_radius_m) then
      call fail_gravity(result, status_invalid_argument, &
          'solid-Earth tide requires a finite exterior ITRS spacecraft position')
      return
    end if

    result%coefficients = &
        compute_iers2010_solid_earth_tide_step12_coefficients( &
            earth_gm_m3_per_s2, earth_reference_radius_m, &
            body_positions_itrs_m, body_gm_m3_per_s2, base_tide_system, &
            epoch_tt, epoch_ut1)
    if (.not. result%coefficients%has_value) then
      result%status = result%coefficients%status
      return
    end if
    prepared = prepare_gravity_evaluator_from_coefficients( &
        earth_gm_m3_per_s2, earth_reference_radius_m, &
        result%coefficients%delta_cbar, result%coefficients%delta_sbar, &
        solid_earth_tide_maximum_degree, solid_earth_tide_maximum_order)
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
    result%includes_newtonian_central = .false.
    result%replaces_static_gravity = .false.
    result%frequency_corrections_included = .true.
    result%permanent_tide_included = .true.
    result%status%code = status_ok
    result%status%message = 'ok'
    result%has_value = .true.
  end function evaluate_iers2010_solid_earth_tide_step12

  pure real(r64) function doodson_phase(code, beta)
    character(len=6), intent(in) :: code
    real(r64), intent(in) :: beta(6)
    integer :: digit
    integer :: multipliers(6)

    do digit = 1, 6
      multipliers(digit) = iachar(code(digit:digit)) - iachar('0')
    end do
    multipliers(2:6) = multipliers(2:6) - 5
    doodson_phase = modulo(dot_product(real(multipliers, r64), beta), &
        2.0_r64 * acos(-1.0_r64))
  end function doodson_phase

  pure subroutine fully_normalized_legendre_degree3(sine_latitude, pbar)
    !! Fully normalized, no Condon--Shortley phase, matching IERS Eq. (6.2).
    real(r64), intent(in) :: sine_latitude
    real(r64), intent(out) :: pbar(0:3, 0:3)
    real(r64) :: recurrence_a(0:3, 0:3)
    real(r64) :: diagonal_factor(0:3)
    real(r64) :: cosine_latitude
    integer :: degree
    integer :: order

    pbar = 0.0_r64
    recurrence_a = 0.0_r64
    diagonal_factor = 0.0_r64
    cosine_latitude = sqrt(max(0.0_r64, &
        1.0_r64 - min(1.0_r64, max(-1.0_r64, sine_latitude))**2))
    do degree = 1, 3
      diagonal_factor(degree) = sqrt(real(2 * degree + 1, r64) / &
          real(2 * degree, r64))
      do order = 0, degree - 1
        recurrence_a(degree, order) = sqrt(real( &
            (2 * degree + 1) * (2 * degree - 1), r64) / real( &
            (degree + order) * (degree - order), r64))
      end do
    end do
    pbar(0, 0) = 1.0_r64
    pbar(1, 0) = sqrt(3.0_r64) * sine_latitude
    pbar(1, 1) = sqrt(3.0_r64) * cosine_latitude
    do degree = 2, 3
      do order = 0, degree - 2
        pbar(degree, order) = recurrence_a(degree, order) * &
            (sine_latitude * pbar(degree - 1, order) - &
             pbar(degree - 2, order) / recurrence_a(degree - 1, order))
      end do
      pbar(degree, degree - 1) = recurrence_a(degree, degree - 1) * &
          sine_latitude * pbar(degree - 1, degree - 1)
      pbar(degree, degree) = diagonal_factor(degree) * cosine_latitude * &
          pbar(degree - 1, degree - 1)
    end do
  end subroutine fully_normalized_legendre_degree3

  pure integer function packed_index(degree, order)
    integer, intent(in) :: degree
    integer, intent(in) :: order

    packed_index = degree * (degree + 1) / 2 + order + 1
  end function packed_index

  subroutine fail_coefficients(result, code, message)
    type(solid_earth_tide_coefficients_result_t), intent(inout) :: result
    integer(i32), intent(in) :: code
    character(len=*), intent(in) :: message

    result%status%code = code
    result%status%message = trim(message)
    result%has_value = .false.
  end subroutine fail_coefficients

  subroutine fail_gravity(result, code, message)
    type(solid_earth_tide_gravity_result_t), intent(inout) :: result
    integer(i32), intent(in) :: code
    character(len=*), intent(in) :: message

    result%status%code = code
    result%status%message = trim(message)
    result%has_value = .false.
  end subroutine fail_gravity

end module apsis_solid_earth_tide_gravity
