module apsis_atmospheric_drag
  !! Cannonball atmospheric drag in inertial Cartesian coordinates.
  use apsis_kinds, only: r64
  use apsis_status, only: operation_status_t, status_invalid_argument, status_ok
  implicit none
  private

  type, public :: cannonball_drag_model_t
    private
    real(r64) :: drag_coefficient_value = 0.0_r64
    real(r64) :: area_over_mass_value_m2_per_kg = 0.0_r64
    logical :: initialized = .false.
  end type cannonball_drag_model_t

  type, public :: cannonball_drag_model_result_t
    type(cannonball_drag_model_t) :: value
    type(operation_status_t) :: status
    logical :: has_value = .false.
  end type cannonball_drag_model_result_t

  type, public :: atmospheric_drag_result_t
    real(r64) :: acceleration_m_per_s2(3) = 0.0_r64
    real(r64) :: relative_velocity_m_per_s(3) = 0.0_r64
    real(r64) :: relative_speed_m_per_s = 0.0_r64
    real(r64) :: velocity_jacobian_per_s(3, 3) = 0.0_r64
    real(r64) :: density_partial_m4_per_kg_s2(3) = 0.0_r64
    type(operation_status_t) :: status
    logical :: has_value = .false.
  end type atmospheric_drag_result_t

  public :: prepare_cannonball_drag_model
  public :: evaluate_atmospheric_drag

contains

  function prepare_cannonball_drag_model(drag_coefficient, &
      area_over_mass_m2_per_kg) result(result)
    real(r64), intent(in) :: drag_coefficient, area_over_mass_m2_per_kg
    type(cannonball_drag_model_result_t) :: result

    if (drag_coefficient <= 0.0_r64 .or. area_over_mass_m2_per_kg <= 0.0_r64) then
      result%status%code = status_invalid_argument
      result%status%message = "drag coefficient and area-to-mass ratio must be positive"
      return
    end if
    result%value%drag_coefficient_value = drag_coefficient
    result%value%area_over_mass_value_m2_per_kg = area_over_mass_m2_per_kg
    result%value%initialized = .true.
    result%status%code = status_ok
    result%status%message = "ok"
    result%has_value = .true.
  end function prepare_cannonball_drag_model

  function evaluate_atmospheric_drag(model, density_kg_per_m3, &
      spacecraft_velocity_m_per_s, atmosphere_velocity_m_per_s) result(result)
    type(cannonball_drag_model_t), intent(in) :: model
    real(r64), intent(in) :: density_kg_per_m3
    real(r64), intent(in) :: spacecraft_velocity_m_per_s(3), atmosphere_velocity_m_per_s(3)
    type(atmospheric_drag_result_t) :: result
    real(r64) :: v_rel(3), v_mag, dens_indep_scale, jscale
    integer :: r, c

    if (.not. model%initialized .or. density_kg_per_m3 < 0.0_r64) then
      result%status%code = status_invalid_argument
      result%status%message = "drag model uninitialized or negative density"
      return
    end if

    v_rel = spacecraft_velocity_m_per_s - atmosphere_velocity_m_per_s
    v_mag = norm2(v_rel)
    result%relative_velocity_m_per_s = v_rel
    result%relative_speed_m_per_s = v_mag
    if (v_mag > 0.0_r64) then
      dens_indep_scale = -0.5_r64 * model%drag_coefficient_value * &
          model%area_over_mass_value_m2_per_kg * v_mag
      result%density_partial_m4_per_kg_s2 = dens_indep_scale * v_rel
      result%acceleration_m_per_s2 = density_kg_per_m3 * result%density_partial_m4_per_kg_s2
      jscale = -0.5_r64 * density_kg_per_m3 * model%drag_coefficient_value * &
          model%area_over_mass_value_m2_per_kg
      do c = 1, 3
        do r = 1, 3
          result%velocity_jacobian_per_s(r, c) = jscale * v_rel(r) * v_rel(c) / v_mag
        end do
        result%velocity_jacobian_per_s(c, c) = result%velocity_jacobian_per_s(c, c) + jscale * v_mag
      end do
    end if
    result%status%code = status_ok
    result%status%message = "ok"
    result%has_value = .true.
  end function evaluate_atmospheric_drag

end module apsis_atmospheric_drag
