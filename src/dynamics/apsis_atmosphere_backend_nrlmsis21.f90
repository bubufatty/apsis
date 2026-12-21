module apsis_atmosphere_backend
  !! Optional compile-time atmosphere backend: official NRLMSIS 2.1.
  use apsis_nrlmsis21_official_adapter, only: initialize_official_nrlmsis21_provider, &
      official_nrlmsis21_provider_result_t
  use apsis_nrlmsis21_provider, only: nrlmsis21_provider_t
  implicit none
  private

  character(len=*), parameter, public :: atmosphere_backend_name = "nrlmsis21"

  public :: initialize_atmosphere_backend

contains

  subroutine initialize_atmosphere_backend(atmos_dir, provider, message, ok)
    character(len=*), intent(in) :: atmos_dir
    type(nrlmsis21_provider_t), intent(out) :: provider
    character(len=*), intent(out) :: message
    logical, intent(out) :: ok
    type(official_nrlmsis21_provider_result_t) :: res

    res = initialize_official_nrlmsis21_provider(trim(atmos_dir))
    ok = res%has_value
    if (ok) then
      provider = res%value
      message = "ok"
    else
      message = "NRLMSIS2.1 init: " // trim(res%status%message)
    end if
  end subroutine initialize_atmosphere_backend

end module apsis_atmosphere_backend
