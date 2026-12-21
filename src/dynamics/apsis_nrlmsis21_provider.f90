module apsis_nrlmsis21_provider
  !! Fortran-only provider boundary for the official NRLMSIS 2.1 evaluator.
  !!
  !! The upstream NRL distribution is deliberately kept outside this module:
  !! its stateful evaluator is adapted once at the boundary, while Apsis
  !! keeps SI units, typed requests, validation, diagnostics, and batching.
  !! Until the official source is installed, no synthetic density is returned
  !! by production code; an uninitialized provider fails explicitly.
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use apsis_atmosphere_contract, only: &
      atmosphere_density_result_t, &
      nrlmsis21_request_is_valid, nrlmsis21_request_t
  use apsis_kinds, only: r64
  use apsis_status, only: operation_status_t, status_invalid_argument, &
                              status_invalid_data, status_missing_data, &
                              status_ok
  implicit none
  private

  abstract interface
    function nrlmsis21_evaluator_interface(request) result(density)
      import :: atmosphere_density_result_t, nrlmsis21_request_t
      type(nrlmsis21_request_t), intent(in) :: request
      type(atmosphere_density_result_t) :: density
    end function nrlmsis21_evaluator_interface
  end interface

  type, public :: nrlmsis21_provider_t
    private
    procedure(nrlmsis21_evaluator_interface), pointer, nopass :: evaluator => &
        null()
    character(len=:), allocatable :: source_id
  contains
    procedure, public :: is_initialized => provider_is_initialized
    procedure, public :: source => provider_source
    procedure, public :: evaluate => evaluate_request
  end type nrlmsis21_provider_t

  public :: make_nrlmsis21_provider

contains

  function make_nrlmsis21_provider(evaluator, source_id) result(provider)
    procedure(nrlmsis21_evaluator_interface) :: evaluator
    character(len=*), intent(in) :: source_id
    type(nrlmsis21_provider_t) :: provider

    if (len_trim(source_id) == 0) return
    provider%evaluator => evaluator
    provider%source_id = trim(source_id)
  end function make_nrlmsis21_provider

  pure logical function provider_is_initialized(self)
    class(nrlmsis21_provider_t), intent(in) :: self

    provider_is_initialized = associated(self%evaluator) .and. &
                              allocated(self%source_id)
  end function provider_is_initialized

  pure function provider_source(self) result(source_id)
    class(nrlmsis21_provider_t), intent(in) :: self
    character(len=:), allocatable :: source_id

    if (allocated(self%source_id)) then
      source_id = self%source_id
    else
      source_id = ""
    end if
  end function provider_source

  function evaluate_request(self, request) result(density)
    class(nrlmsis21_provider_t), intent(in) :: self
    type(nrlmsis21_request_t), intent(in) :: request
    type(atmosphere_density_result_t) :: density

    if (.not. self%is_initialized()) then
      call fail_density(density, "NRLMSIS 2.1 provider is not initialized", &
                        status_missing_data)
      return
    end if
    if (.not. nrlmsis21_request_is_valid(request)) then
      call fail_density(density, "NRLMSIS 2.1 request violates its contract", &
                        status_invalid_argument)
      return
    end if

    density = self%evaluator(request)
    call validate_density(density)
  end function evaluate_request

  subroutine validate_density(density)
    type(atmosphere_density_result_t), intent(inout) :: density

    if (.not. density%has_value) then
      if (.not. allocated(density%status%message)) then
        density%status%code = status_invalid_data
        density%status%message = "NRLMSIS 2.1 evaluator returned no value"
      end if
      return
    end if
    if (density%status%code /= status_ok) then
      if (.not. allocated(density%status%message)) then
        density%status%message = "NRLMSIS 2.1 evaluator returned an error"
      end if
      density%has_value = .false.
      return
    end if
    if (.not. all(ieee_is_finite(density%number_density_m3)) .or. &
        .not. ieee_is_finite(density%mass_density_kg_m3) .or. &
        .not. ieee_is_finite(density%exospheric_temperature_K) .or. &
        .not. ieee_is_finite(density%neutral_temperature_K) .or. &
        any(density%number_density_m3 < 0.0_r64) .or. &
        density%mass_density_kg_m3 < 0.0_r64 .or. &
        density%exospheric_temperature_K < 0.0_r64 .or. &
        density%neutral_temperature_K < 0.0_r64) then
      call fail_density(density, &
          "NRLMSIS 2.1 evaluator returned invalid SI values", &
          status_invalid_data)
      return
    end if
    density%status%code = status_ok
    density%status%message = "ok"
  end subroutine validate_density

  subroutine fail_density(density, message, code)
    type(atmosphere_density_result_t), intent(inout) :: density
    character(len=*), intent(in) :: message
    integer, intent(in) :: code

    density = atmosphere_density_result_t()
    density%status%code = code
    density%status%message = message
  end subroutine fail_density

end module apsis_nrlmsis21_provider
