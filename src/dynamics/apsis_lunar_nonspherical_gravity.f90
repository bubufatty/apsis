module apsis_lunar_nonspherical_gravity
  !! Complete GRGM1200A lunar field and Earth-centered differential force.
  !! GRGM1200A is expressed in the DE430 principal-axes realization.  The
  !! caller supplies the available DE440 PA orientation; a pinned constant
  !! PA440 -> DE421 MER -> PA430 alignment is applied before evaluation.
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use apsis_gravity_evaluation, only: gravity_evaluation_result_t, &
      icgem_gravity_evaluator_result_t, icgem_gravity_evaluator_t, &
      move_prepared_gravity_evaluator, &
      prepare_gravity_evaluator_from_coefficients
  use apsis_kinds, only: i32, r64
  use apsis_reference_data_io, only: load_verified_reference_data, &
      reference_data_manifest_t, reference_data_result_t
  use apsis_status, only: operation_status_t, status_invalid_argument, &
      status_invalid_data, status_ok
  implicit none
  private

  character(len=*), parameter :: expected_format = "pds-shadr-gravity"
  character(len=*), parameter :: expected_sha256 = &
      "FA04C3DCE9376948AD243F3DF74144E2602F12D183EA4D179604ED0A79DA7DED"
  integer, parameter, public :: grgm1200a_maximum_degree = 1200
  integer, parameter :: adaptive_minimum_degree = 2
  real(r64), parameter, public :: &
      lunar_adaptive_acceleration_tolerance_m_per_s2 = 1.0e-13_r64
  real(r64), parameter :: pi = acos(-1.0_r64)
  real(r64), parameter :: arcsecond_to_radian = pi / (180.0_r64 * 3600.0_r64)

  type, public :: lunar_nonspherical_gravity_t
    private
    type(reference_data_manifest_t) :: manifest
    type(icgem_gravity_evaluator_t) :: evaluator
    real(r64) :: gm_m3_per_s2 = 0.0_r64
    real(r64) :: reference_radius_m = 0.0_r64
    logical :: initialized = .false.
  contains
    procedure, public :: evaluate_differential => &
        evaluate_lunar_nonspherical_differential
    procedure, public :: is_initialized => lunar_model_is_initialized
  end type lunar_nonspherical_gravity_t

  type, public :: lunar_nonspherical_gravity_load_result_t
    type(lunar_nonspherical_gravity_t) :: value
    type(operation_status_t) :: status
    logical :: has_value = .false.
  end type lunar_nonspherical_gravity_load_result_t

  type, public :: lunar_nonspherical_gravity_result_t
    real(r64) :: acceleration_inertial_m_per_s2(3) = 0.0_r64
    real(r64) :: position_jacobian_inertial_per_s2(3, 3) = 0.0_r64
    integer :: active_degree = -1
    integer :: active_order = -1
    real(r64) :: spacecraft_distance_from_moon_m = 0.0_r64
    !! True when the point was inside the GRGM1200A reference sphere (r < 1738.0 km), where the
    !! exterior series is not valid: the direct term was then evaluated at the radial projection
    !! onto the sphere. This only happens in the last kilometres before a surface impact.
    logical :: evaluated_on_reference_sphere = .false.
    type(operation_status_t) :: status
    logical :: has_value = .false.
  end type lunar_nonspherical_gravity_result_t

  public :: load_grgm1200a_lunar_gravity

contains

  function load_grgm1200a_lunar_gravity(manifest_path) result(result)
    character(len=*), intent(in) :: manifest_path
    type(lunar_nonspherical_gravity_load_result_t) :: result
    type(reference_data_result_t) :: verified
    type(icgem_gravity_evaluator_result_t) :: prepared
    type(operation_status_t) :: adaptive_status
    real(r64), allocatable :: cbar(:)
    real(r64), allocatable :: sbar(:)
    real(r64) :: reference_radius_km
    real(r64) :: gm_km3_per_s2
    real(r64) :: gm_uncertainty
    real(r64) :: reference_longitude
    real(r64) :: reference_latitude
    real(r64) :: coefficient_c
    real(r64) :: coefficient_s
    real(r64) :: sigma_c
    real(r64) :: sigma_s
    integer :: maximum_degree
    integer :: maximum_order
    integer :: normalization
    integer :: degree
    integer :: order
    integer :: read_degree
    integer :: read_order
    integer :: coefficient_index
    integer :: io_status
    integer :: unit
    character(len=256) :: trailing_record

    verified = load_verified_reference_data(manifest_path, expected_format)
    if (.not. verified%has_value) then
      result%status = verified%status
      return
    end if
    if (.not. allocated(verified%value%manifest%sha256) .or. &
        verified%value%manifest%sha256 /= expected_sha256 .or. &
        verified%value%manifest%upstream_sha256 /= expected_sha256 .or. &
        .not. verified%value%manifest%has_maximum_degree .or. &
        verified%value%manifest%maximum_degree /= grgm1200a_maximum_degree) then
      call fail_load(result, status_invalid_data, &
          "GRGM1200A manifest identity or degree is invalid")
      return
    end if
    allocate(cbar(packed_count(grgm1200a_maximum_degree)), &
        sbar(packed_count(grgm1200a_maximum_degree)), stat=io_status)
    if (io_status /= 0) then
      call fail_load(result, status_invalid_data, &
          "cannot allocate GRGM1200A coefficient arrays")
      return
    end if
    cbar = 0.0_r64
    sbar = 0.0_r64
    cbar(1) = 1.0_r64
    unit = -1
    open(newunit=unit, file=verified%value%path, status="old", action="read", &
        form="formatted", iostat=io_status)
    if (io_status /= 0) then
      call fail_load(result, status_invalid_data, "cannot open GRGM1200A payload")
      return
    end if
    read(unit, *, iostat=io_status) reference_radius_km, gm_km3_per_s2, &
        gm_uncertainty, maximum_degree, maximum_order, normalization, &
        reference_longitude, reference_latitude
    if (io_status /= 0 .or. maximum_degree /= grgm1200a_maximum_degree .or. &
        maximum_order /= grgm1200a_maximum_degree .or. normalization /= 1 .or. &
        .not. ieee_is_finite(reference_radius_km) .or. &
        .not. ieee_is_finite(gm_km3_per_s2) .or. reference_radius_km <= 0.0_r64 .or. &
        gm_km3_per_s2 <= 0.0_r64) then
      close(unit)
      call fail_load(result, status_invalid_data, "GRGM1200A header is invalid")
      return
    end if
    do degree = 1, grgm1200a_maximum_degree
      do order = 0, degree
        read(unit, *, iostat=io_status) read_degree, read_order, coefficient_c, &
            coefficient_s, sigma_c, sigma_s
        if (io_status /= 0 .or. read_degree /= degree .or. read_order /= order .or. &
            .not. all(ieee_is_finite([coefficient_c, coefficient_s, sigma_c, sigma_s]))) then
          close(unit)
          call fail_load(result, status_invalid_data, &
              "GRGM1200A coefficient sequence is invalid")
          return
        end if
        coefficient_index = packed_index(degree, order)
        cbar(coefficient_index) = coefficient_c
        sbar(coefficient_index) = coefficient_s
      end do
    end do
    do
      read(unit, '(A)', iostat=io_status) trailing_record
      if (io_status /= 0) exit
      if (len_trim(trailing_record) /= 0) then
        close(unit)
        call fail_load(result, status_invalid_data, &
            "GRGM1200A payload has trailing records")
        return
      end if
    end do
    close(unit)
    result%value%reference_radius_m = reference_radius_km * 1000.0_r64
    result%value%gm_m3_per_s2 = gm_km3_per_s2 * 1.0e9_r64
    prepared = prepare_gravity_evaluator_from_coefficients( &
        result%value%gm_m3_per_s2, result%value%reference_radius_m, &
        cbar, sbar, grgm1200a_maximum_degree, grgm1200a_maximum_degree)
    if (.not. prepared%has_value) then
      result%status = prepared%status
      return
    end if
    call prepared%value%configure_adaptive_degree(adaptive_minimum_degree, &
        lunar_adaptive_acceleration_tolerance_m_per_s2, adaptive_status)
    if (.not. adaptive_status%is_ok()) then
      result%status = adaptive_status
      return
    end if
    result%value%manifest = verified%value%manifest
    call move_prepared_gravity_evaluator(prepared%value, result%value%evaluator)
    result%value%initialized = .true.
    result%status%code = status_ok
    result%status%message = "ok"
    result%has_value = .true.
  end function load_grgm1200a_lunar_gravity

  function evaluate_lunar_nonspherical_differential(self, &
      spacecraft_position_inertial_m, moon_position_inertial_m, &
      inertial_to_lunar_pa, include_position_jacobian) result(result)
    class(lunar_nonspherical_gravity_t), intent(in) :: self
    real(r64), intent(in) :: spacecraft_position_inertial_m(3)
    real(r64), intent(in) :: moon_position_inertial_m(3)
    real(r64), intent(in) :: inertial_to_lunar_pa(3, 3)
    logical, intent(in), optional :: include_position_jacobian
    type(lunar_nonspherical_gravity_result_t) :: result
    type(gravity_evaluation_result_t) :: direct, indirect
    real(r64) :: spacecraft_relative_pa_m(3), earth_relative_pa_m(3), inertial_to_grgm_pa(3, 3)
    logical :: compute_jacobian

    compute_jacobian = .true.
    if (present(include_position_jacobian)) compute_jacobian = include_position_jacobian
    if (.not. self%is_initialized()) then
      call fail_evaluation(result, status_invalid_argument, &
          "lunar nonspherical gravity model is not initialized")
      return
    end if
    inertial_to_grgm_pa = matmul(pa_de440_to_pa_de430(), inertial_to_lunar_pa)
    spacecraft_relative_pa_m = matmul(inertial_to_grgm_pa, &
        spacecraft_position_inertial_m - moon_position_inertial_m)
    earth_relative_pa_m = matmul(inertial_to_grgm_pa, -moon_position_inertial_m)
    if (norm2(spacecraft_relative_pa_m) < self%reference_radius_m) then
      if (norm2(spacecraft_relative_pa_m) <= 0.0_r64) then
        call fail_evaluation(result, status_invalid_argument, &
            "lunar nonspherical gravity at the Moon centre")
        return
      end if
      spacecraft_relative_pa_m = spacecraft_relative_pa_m * &
          (self%reference_radius_m * (1.0_r64 + 1.0e-12_r64) / norm2(spacecraft_relative_pa_m))
      result%evaluated_on_reference_sphere = .true.
    end if
    direct = self%evaluator%evaluate_perturbing(spacecraft_relative_pa_m, &
        include_position_jacobian=compute_jacobian)
    if (.not. direct%has_value) then
      result%status = direct%status
      return
    end if
    indirect = self%evaluator%evaluate_perturbing(earth_relative_pa_m, &
        include_position_jacobian=.false.)
    if (.not. indirect%has_value) then
      result%status = indirect%status
      return
    end if
    result%acceleration_inertial_m_per_s2 = matmul( &
        transpose(inertial_to_lunar_pa), direct%acceleration_itrs_m_per_s2 - &
        indirect%acceleration_itrs_m_per_s2)
    if (compute_jacobian) then
      result%position_jacobian_inertial_per_s2 = matmul( &
          transpose(inertial_to_grgm_pa), &
          matmul(direct%position_jacobian_itrs_per_s2, inertial_to_grgm_pa))
    end if
    result%active_degree = max(direct%maximum_degree, indirect%maximum_degree)
    result%active_order = max(direct%maximum_order, indirect%maximum_order)
    result%spacecraft_distance_from_moon_m = norm2( &
        spacecraft_position_inertial_m - moon_position_inertial_m)
    result%status%code = status_ok
    result%status%message = "ok"
    result%has_value = .true.
  end function evaluate_lunar_nonspherical_differential

  pure function pa_de440_to_pa_de430() result(rotation)
    !! Both fixed rotations use the DE421 mean-Earth realization as their
    !! common intermediary.  DE430 angles are from JPL IPN 42-196 Eq. (20);
    !! DE440 angles are pinned by moon_de440_250416.tf frame 31009.
    real(r64) :: rotation(3, 3)
    real(r64) :: pa_de430_to_me_de421(3, 3)
    real(r64) :: me_de421_to_pa_de440(3, 3)

    pa_de430_to_me_de421 = matmul(rotation_1(-0.295_r64 * arcsecond_to_radian), &
        matmul(rotation_2(-78.627_r64 * arcsecond_to_radian), &
        rotation_3(-67.737_r64 * arcsecond_to_radian)))
    me_de421_to_pa_de440 = matmul(rotation_3(67.8526_r64 * arcsecond_to_radian), &
        matmul(rotation_2(78.6944_r64 * arcsecond_to_radian), &
        rotation_1(0.2785_r64 * arcsecond_to_radian)))
    rotation = matmul(transpose(pa_de430_to_me_de421), &
        transpose(me_de421_to_pa_de440))
  end function pa_de440_to_pa_de430

  pure function rotation_1(angle) result(matrix)
    real(r64), intent(in) :: angle
    real(r64) :: matrix(3, 3)
    real(r64) :: c, s
    c = cos(angle)
    s = sin(angle)
    matrix = reshape([1.0_r64, 0.0_r64, 0.0_r64, &
        0.0_r64, c, -s, 0.0_r64, s, c], [3, 3])
  end function rotation_1

  pure function rotation_2(angle) result(matrix)
    real(r64), intent(in) :: angle
    real(r64) :: matrix(3, 3)
    real(r64) :: c, s
    c = cos(angle)
    s = sin(angle)
    matrix = reshape([c, 0.0_r64, s, 0.0_r64, 1.0_r64, 0.0_r64, &
        -s, 0.0_r64, c], [3, 3])
  end function rotation_2

  pure function rotation_3(angle) result(matrix)
    real(r64), intent(in) :: angle
    real(r64) :: matrix(3, 3)
    real(r64) :: c, s
    c = cos(angle)
    s = sin(angle)
    matrix = reshape([c, -s, 0.0_r64, s, c, 0.0_r64, 0.0_r64, &
        0.0_r64, 1.0_r64], [3, 3])
  end function rotation_3

  pure logical function lunar_model_is_initialized(self)
    class(lunar_nonspherical_gravity_t), intent(in) :: self
    lunar_model_is_initialized = self%initialized .and. &
        self%gm_m3_per_s2 > 0.0_r64 .and. self%reference_radius_m > 0.0_r64
  end function lunar_model_is_initialized

  pure integer function packed_count(maximum_degree)
    integer, intent(in) :: maximum_degree
    packed_count = (maximum_degree + 1) * (maximum_degree + 2) / 2
  end function packed_count

  pure integer function packed_index(degree, order)
    integer, intent(in) :: degree
    integer, intent(in) :: order
    packed_index = degree * (degree + 1) / 2 + order + 1
  end function packed_index

  subroutine fail_load(result, code, message)
    type(lunar_nonspherical_gravity_load_result_t), intent(inout) :: result
    integer(i32), intent(in) :: code
    character(len=*), intent(in) :: message
    result%status%code = code
    result%status%message = message
    result%has_value = .false.
  end subroutine fail_load

  subroutine fail_evaluation(result, code, message)
    type(lunar_nonspherical_gravity_result_t), intent(inout) :: result
    integer(i32), intent(in) :: code
    character(len=*), intent(in) :: message
    result%status%code = code
    result%status%message = message
    result%has_value = .false.
  end subroutine fail_evaluation

end module apsis_lunar_nonspherical_gravity
