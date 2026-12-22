module apsis_data_manifest
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use apsis_kinds, only: r64
  implicit none
  private

  type, public :: data_manifest_t
    character(len=:), allocatable :: provider
    character(len=:), allocatable :: model
    character(len=:), allocatable :: release
    character(len=:), allocatable :: source_uri
    character(len=:), allocatable :: sha256
    character(len=:), allocatable :: conventions
    character(len=:), allocatable :: time_scale
    character(len=:), allocatable :: reference_frame
    character(len=:), allocatable :: units
    real(r64) :: valid_from_mjd = huge(0.0_r64)
    real(r64) :: valid_until_mjd = -huge(0.0_r64)
  contains
    procedure :: is_identified
    procedure :: has_scientific_context
    procedure :: has_valid_interval
  end type data_manifest_t

contains

  pure logical function is_identified(self)
    class(data_manifest_t), intent(in) :: self

    is_identified = allocated(self%provider) .and. &
                    allocated(self%model) .and. &
                    allocated(self%release) .and. &
                    allocated(self%source_uri) .and. &
                    allocated(self%sha256)

    if (.not. is_identified) return

    is_identified = len_trim(self%provider) > 0 .and. &
                    len_trim(self%model) > 0 .and. &
                    len_trim(self%release) > 0 .and. &
                    len_trim(self%source_uri) > 0 .and. &
                    len_trim(self%sha256) == 64 .and. &
                    verify(trim(self%sha256), &
                           "0123456789abcdefABCDEF") == 0
  end function is_identified

  pure logical function has_scientific_context(self)
    class(data_manifest_t), intent(in) :: self

    has_scientific_context = allocated(self%conventions) .and. &
                             allocated(self%time_scale) .and. &
                             allocated(self%reference_frame) .and. &
                             allocated(self%units)

    if (.not. has_scientific_context) return

    has_scientific_context = len_trim(self%conventions) > 0 .and. &
                             len_trim(self%time_scale) > 0 .and. &
                             len_trim(self%reference_frame) > 0 .and. &
                             len_trim(self%units) > 0
  end function has_scientific_context

  pure logical function has_valid_interval(self)
    class(data_manifest_t), intent(in) :: self

    has_valid_interval = ieee_is_finite(self%valid_from_mjd) .and. &
                         ieee_is_finite(self%valid_until_mjd) .and. &
                         self%valid_from_mjd <= self%valid_until_mjd
  end function has_valid_interval

end module apsis_data_manifest
