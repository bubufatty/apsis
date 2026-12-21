module apsis_atmosphere_backend
  !! Compile-time default atmosphere backend: built-in MIT Jacchia-Roberts 1971.
  use apsis_jacchia_roberts, only: jacchia_roberts_evaluator
  use apsis_nrlmsis21_provider, only: make_nrlmsis21_provider, nrlmsis21_provider_t
  implicit none
  private

  character(len=*), parameter, public :: atmosphere_backend_name = "jacchia-roberts-1971"
  character(len=*), parameter :: jr_source_id = "Jacchia-Roberts 1971 (built-in MIT)"

  public :: initialize_atmosphere_backend

contains

  subroutine initialize_atmosphere_backend(atmos_dir, provider, message, ok)
    character(len=*), intent(in) :: atmos_dir
    type(nrlmsis21_provider_t), intent(out) :: provider
    character(len=*), intent(out) :: message
    logical, intent(out) :: ok

    if (len_trim(atmos_dir) < 0) then
      ok = .false.; message = "unreachable"; return
    end if
    provider = make_nrlmsis21_provider(jacchia_roberts_evaluator, jr_source_id)
    ok = provider%is_initialized()
    if (ok) then
      message = "ok"
    else
      message = "failed to initialize Jacchia-Roberts 1971 atmosphere provider"
    end if
  end subroutine initialize_atmosphere_backend

end module apsis_atmosphere_backend
