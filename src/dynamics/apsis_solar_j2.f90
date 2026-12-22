module apsis_solar_j2
  !! Differential solar oblateness acceleration in J2000-aligned axes.
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use apsis_kinds, only: i32, r64
  use apsis_status, only: operation_status_t, status_invalid_argument, &
      status_invalid_data, status_ok
  implicit none
  private

  real(r64), parameter, public :: solar_j2_coefficient = &
      2.11060885327268e-7_r64
  real(r64), parameter, public :: solar_reference_radius_m = 695700000.0_r64
  real(r64), parameter :: degrees_to_radians = acos(-1.0_r64) / 180.0_r64
  real(r64), parameter :: solar_pole_ra_rad = 286.13_r64 * degrees_to_radians
  real(r64), parameter :: solar_pole_dec_rad = 63.87_r64 * degrees_to_radians
  real(r64), parameter :: solar_pole_j2000(3) = [ &
      cos(solar_pole_dec_rad) * cos(solar_pole_ra_rad), &
      cos(solar_pole_dec_rad) * sin(solar_pole_ra_rad), &
      sin(solar_pole_dec_rad)]

  type, public :: solar_j2_result_t
    real(r64) :: acceleration_m_per_s2(3) = 0.0_r64
    real(r64) :: position_jacobian_per_s2(3, 3) = 0.0_r64
    type(operation_status_t) :: status
    logical :: has_value = .false.
  end type solar_j2_result_t

  public :: evaluate_differential_solar_j2

contains

  function evaluate_differential_solar_j2(spacecraft_position_m, &
      sun_position_m, sun_gm_m3_per_s2) result(result)
    real(r64), intent(in) :: spacecraft_position_m(3)
    real(r64), intent(in) :: sun_position_m(3)
    real(r64), intent(in) :: sun_gm_m3_per_s2
    type(solar_j2_result_t) :: result
    real(r64) :: direct_acceleration(3)
    real(r64) :: indirect_acceleration(3)
    real(r64) :: indirect_jacobian(3, 3)
    logical :: valid

    if (.not. all(ieee_is_finite(spacecraft_position_m)) .or. &
        .not. all(ieee_is_finite(sun_position_m)) .or. &
        .not. ieee_is_finite(sun_gm_m3_per_s2) .or. sun_gm_m3_per_s2 <= 0.0_r64) then
      call fail_result(result, status_invalid_argument, &
          "solar J2 inputs must be finite with positive GM")
      return
    end if
    call evaluate_one(spacecraft_position_m - sun_position_m, &
        sun_gm_m3_per_s2, direct_acceleration, &
        result%position_jacobian_per_s2, valid)
    if (.not. valid) then
      call fail_result(result, status_invalid_data, &
          "spacecraft-to-Sun J2 geometry is invalid")
      return
    end if
    call evaluate_one(-sun_position_m, sun_gm_m3_per_s2, &
        indirect_acceleration, indirect_jacobian, valid)
    if (.not. valid) then
      call fail_result(result, status_invalid_data, &
          "Earth-to-Sun J2 geometry is invalid")
      return
    end if
    result%acceleration_m_per_s2 = direct_acceleration - indirect_acceleration
    if (.not. all(ieee_is_finite(result%acceleration_m_per_s2)) .or. &
        .not. all(ieee_is_finite(result%position_jacobian_per_s2))) then
      call fail_result(result, status_invalid_data, "solar J2 result is non-finite")
      return
    end if
    result%status%code = status_ok
    result%status%message = "ok"
    result%has_value = .true.
  end function evaluate_differential_solar_j2

  pure subroutine evaluate_one(relative_position_m, gm_m3_per_s2, &
      acceleration_m_per_s2, jacobian_per_s2, valid)
    real(r64), intent(in) :: relative_position_m(3)
    real(r64), intent(in) :: gm_m3_per_s2
    real(r64), intent(out) :: acceleration_m_per_s2(3)
    real(r64), intent(out) :: jacobian_per_s2(3, 3)
    logical, intent(out) :: valid
    real(r64) :: radius_squared
    real(r64) :: radius
    real(r64) :: z
    real(r64) :: q
    real(r64) :: b
    real(r64) :: factor
    real(r64) :: vector_term(3)
    real(r64) :: gradient_b(3)
    real(r64) :: gradient_factor(3)
    real(r64) :: identity(3, 3)

    acceleration_m_per_s2 = 0.0_r64
    jacobian_per_s2 = 0.0_r64
    valid = .false.
    radius_squared = dot_product(relative_position_m, relative_position_m)
    if (.not. ieee_is_finite(radius_squared) .or. radius_squared <= 0.0_r64) return
    radius = sqrt(radius_squared)
    if (radius <= solar_reference_radius_m) return
    z = dot_product(relative_position_m, solar_pole_j2000)
    q = z * z / radius_squared
    b = 5.0_r64 * q - 1.0_r64
    factor = 1.5_r64 * solar_j2_coefficient * gm_m3_per_s2 * &
        solar_reference_radius_m**2 / radius**5
    vector_term = b * relative_position_m - 2.0_r64 * z * solar_pole_j2000
    acceleration_m_per_s2 = factor * vector_term
    gradient_b = 10.0_r64 * z * solar_pole_j2000 / radius_squared - &
        10.0_r64 * z * z * relative_position_m / radius_squared**2
    gradient_factor = -5.0_r64 * factor * relative_position_m / radius_squared
    identity = 0.0_r64
    identity(1, 1) = 1.0_r64
    identity(2, 2) = 1.0_r64
    identity(3, 3) = 1.0_r64
    jacobian_per_s2 = factor * (b * identity + &
        outer_product(relative_position_m, gradient_b) - &
        2.0_r64 * outer_product(solar_pole_j2000, solar_pole_j2000)) + &
        outer_product(vector_term, gradient_factor)
    valid = all(ieee_is_finite(acceleration_m_per_s2)) .and. &
        all(ieee_is_finite(jacobian_per_s2))
  end subroutine evaluate_one

  pure function outer_product(left, right) result(product)
    real(r64), intent(in) :: left(3)
    real(r64), intent(in) :: right(3)
    real(r64) :: product(3, 3)
    integer :: row
    integer :: column
    do row = 1, 3
      do column = 1, 3
        product(row, column) = left(row) * right(column)
      end do
    end do
  end function outer_product

  subroutine fail_result(result, code, message)
    type(solar_j2_result_t), intent(inout) :: result
    integer(i32), intent(in) :: code
    character(len=*), intent(in) :: message
    result%status%code = code
    result%status%message = message
    result%has_value = .false.
  end subroutine fail_result

end module apsis_solar_j2
