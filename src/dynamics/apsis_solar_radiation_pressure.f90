module apsis_solar_radiation_pressure
  !! Cannonball solar-radiation pressure in inertial Cartesian axes.
  use apsis_kinds, only: r64
  use apsis_srp_constants, only: srp_constants_t
  use apsis_status, only: operation_status_t, status_invalid_argument, &
      status_invalid_data, status_ok, status_outside_validity
  implicit none
  private

  type, public :: srp_acceleration_result_t
    real(r64) :: acceleration_m_per_s2(3) = 0.0_r64
    real(r64) :: position_jacobian_s2_per_m(3, 3) = 0.0_r64
    real(r64) :: visible_fraction = 0.0_r64
    real(r64) :: solar_distance_m = 0.0_r64
    real(r64) :: unshadowed_pressure_pa = 0.0_r64
    real(r64) :: reflectivity_partial_m_per_s2(3) = 0.0_r64
    real(r64) :: area_to_mass_partial_kg_per_m_s2(3) = 0.0_r64
    type(operation_status_t) :: status
    logical :: has_value = .false.
  end type srp_acceleration_result_t

  public :: evaluate_cannonball_srp

contains

  function evaluate_cannonball_srp(spacecraft_position_m, sun_position_m, &
      visible_fraction, constants, reflectivity_coefficient, &
      area_to_mass_m2_per_kg) result(result)
    real(r64), intent(in) :: spacecraft_position_m(3), sun_position_m(3)
    real(r64), intent(in) :: visible_fraction, reflectivity_coefficient, area_to_mass_m2_per_kg
    type(srp_constants_t), intent(in) :: constants
    type(srp_acceleration_result_t) :: result
    real(r64) :: s2sc(3), d_sun, dir(3), scale, jscale
    integer :: r, c

    if (.not. constants%is_initialized()) then
      result%status%code = status_invalid_data
      result%status%message = "SRP constants not initialized"
      return
    end if
    if (visible_fraction < 0.0_r64 .or. visible_fraction > 1.0_r64 .or. &
        reflectivity_coefficient <= 0.0_r64 .or. area_to_mass_m2_per_kg <= 0.0_r64) then
      result%status%code = status_invalid_argument
      result%status%message = "invalid SRP scalar parameters"
      return
    end if

    s2sc = spacecraft_position_m - sun_position_m
    d_sun = norm2(s2sc)
    if (d_sun <= constants%solar_radius_m()) then
      result%status%code = status_outside_validity
      result%status%message = "spacecraft inside Sun"
      return
    end if

    result%solar_distance_m = d_sun
    result%visible_fraction = visible_fraction
    result%unshadowed_pressure_pa = constants%pressure_at_au_pa() * (constants%au_m() / d_sun)**2
    scale = visible_fraction * result%unshadowed_pressure_pa * &
        reflectivity_coefficient * area_to_mass_m2_per_kg
    dir = s2sc / d_sun
    result%acceleration_m_per_s2 = scale * dir
    jscale = scale / d_sun
    do c = 1, 3
      do r = 1, 3
        result%position_jacobian_s2_per_m(r, c) = -3.0_r64 * jscale * dir(r) * dir(c)
      end do
      result%position_jacobian_s2_per_m(c, c) = result%position_jacobian_s2_per_m(c, c) + jscale
    end do
    result%reflectivity_partial_m_per_s2 = result%acceleration_m_per_s2 / reflectivity_coefficient
    result%area_to_mass_partial_kg_per_m_s2 = result%acceleration_m_per_s2 / area_to_mass_m2_per_kg
    result%status%code = status_ok
    result%status%message = "ok"
    result%has_value = .true.
  end function evaluate_cannonball_srp

end module apsis_solar_radiation_pressure
