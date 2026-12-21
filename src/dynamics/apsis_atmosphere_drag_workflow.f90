module apsis_atmosphere_drag_workflow
  !! Typed composition of an NRLMSIS 2.1 density result, atmosphere velocity,
  !! and the cannonball atmospheric drag law.
  use apsis_atmosphere_contract, only: atmosphere_density_result_t, nrlmsis21_request_t
  use apsis_atmosphere_kinematics, only: atmosphere_velocity_result_t
  use apsis_atmospheric_drag, only: atmospheric_drag_result_t, &
      cannonball_drag_model_t, evaluate_atmospheric_drag
  use apsis_kinds, only: r64
  use apsis_nrlmsis21_provider, only: nrlmsis21_provider_t
  use apsis_status, only: operation_status_t, status_invalid_argument
  implicit none
  private

  type, public :: atmospheric_drag_workflow_result_t
    type(atmosphere_density_result_t) :: density
    type(atmosphere_velocity_result_t) :: atmosphere_velocity
    type(atmospheric_drag_result_t) :: drag
    character(len=:), allocatable :: density_provider_source
    type(operation_status_t) :: status
    logical :: has_value = .false.
  end type atmospheric_drag_workflow_result_t

  public :: evaluate_nrlmsis21_drag_workflow

contains

  function evaluate_nrlmsis21_drag_workflow(model, provider, request, &
      atmosphere_velocity, spacecraft_velocity_m_per_s) result(result)
    type(cannonball_drag_model_t), intent(in) :: model
    type(nrlmsis21_provider_t), intent(in) :: provider
    type(nrlmsis21_request_t), intent(in) :: request
    type(atmosphere_velocity_result_t), intent(in) :: atmosphere_velocity
    real(r64), intent(in) :: spacecraft_velocity_m_per_s(3)
    type(atmospheric_drag_workflow_result_t) :: result
    type(atmosphere_density_result_t) :: density

    density = provider%evaluate(request)
    if (.not. density%has_value) then
      result%status = density%status
      return
    end if
    if (.not. atmosphere_velocity%has_value) then
      result%status = atmosphere_velocity%status
      return
    end if
    if (density%mass_density_kg_m3 < 0.0_r64) then
      result%status%code = status_invalid_argument
      result%status%message = "negative atmospheric mass density"
      return
    end if

    result%drag = evaluate_atmospheric_drag(model, density%mass_density_kg_m3, &
        spacecraft_velocity_m_per_s, atmosphere_velocity%velocity_celestial_m_per_s)
    result%density = density
    result%atmosphere_velocity = atmosphere_velocity
    result%status = result%drag%status
    result%has_value = result%drag%has_value
    if (result%has_value) result%density_provider_source = provider%source()
  end function evaluate_nrlmsis21_drag_workflow

end module apsis_atmosphere_drag_workflow
