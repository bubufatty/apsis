module apsis_manifest_io
  use apsis_data_manifest, only: data_manifest_t
  use apsis_kinds, only: i64, r64
  use apsis_status, only: operation_status_t, status_invalid_argument, &
                              status_invalid_data, status_ok
  implicit none
  private

  character(len=*), parameter :: eop_manifest_schema = &
      "apsis-eop-manifest-v2"
  character(len=*), parameter :: legacy_eop_manifest_schema = &
      "utopia-eop-manifest-v2"
  character(len=*), parameter :: eop20u24c04_units = &
      "x,y,dX,dY:arcsecond;UT1-UTC,LOD:second;" // &
      "xrt,yrt:arcsecond/day"
  character(len=*), parameter :: finals2000a_units = &
      "x,y:arcsecond;UT1-UTC:second;LOD:millisecond;" // &
      "dX,dY:milliarcsecond"
  character(len=*), parameter, public :: eop_tai_utc_sofa_20231011 = &
      "IERS Bulletin C 72 via SOFA 2023-10-11 iau_DAT"
  character(len=*), parameter, public :: eop_quality_policy_c04_final = &
      "IERS C04 final values only"
  character(len=*), parameter, public :: eop_quality_policy_finals_a = &
      "Use Bulletin A fields consistently; preserve I/P per component"
  character(len=*), parameter, public :: eop_correction_removed = "removed"
  character(len=*), parameter, public :: eop_correction_included = "included"

  type, public :: eop_manifest_t
    type(data_manifest_t) :: data
    character(len=:), allocatable :: schema
    character(len=:), allocatable :: format
    character(len=:), allocatable :: source_filename
    character(len=:), allocatable :: retrieved_utc
    character(len=:), allocatable :: upstream_sha256
    character(len=:), allocatable :: source_manifest_filename
    character(len=:), allocatable :: source_manifest_sha256
    character(len=:), allocatable :: extracted_utc
    character(len=:), allocatable :: quality_policy
    character(len=:), allocatable :: ocean_tide_eop_state
    character(len=:), allocatable :: polar_libration_eop_state
    character(len=:), allocatable :: axial_libration_eop_state
    character(len=:), allocatable :: zonal_tide_eop_state
    character(len=:), allocatable :: tai_utc_source
    character(len=:), allocatable :: leap_second_sha256
    integer(i64) :: byte_size = -1_i64
  end type eop_manifest_t

  type, public :: eop_manifest_result_t
    type(eop_manifest_t) :: value
    type(operation_status_t) :: status
    logical :: has_value = .false.
  end type eop_manifest_result_t

  public :: eop_manifest_is_complete, load_eop_manifest

contains

  function load_eop_manifest(path) result(result)
    character(len=*), intent(in) :: path
    type(eop_manifest_result_t) :: result
    character(len=2048) :: line
    character(len=:), allocatable :: key
    character(len=:), allocatable :: value
    character(len=64) :: seen_keys(32)
    integer :: entry_count
    integer :: separator
    integer :: unit
    integer :: io_status

    if (len_trim(path) == 0) then
      call fail(result, status_invalid_argument, "manifest path is empty")
      return
    end if

    entry_count = 0
    seen_keys = ""
    open(newunit=unit, file=trim(path), status="old", action="read", &
         form="formatted", iostat=io_status)
    if (io_status /= 0) then
      call fail(result, status_invalid_argument, "cannot open EOP manifest")
      return
    end if

    do
      read(unit, "(A)", iostat=io_status) line
      if (io_status < 0) exit
      if (io_status > 0) then
        close(unit)
        call fail(result, status_invalid_data, "cannot read EOP manifest")
        return
      end if
      if (len_trim(line) == len(line)) then
        close(unit)
        call fail(result, status_invalid_data, "manifest line is too long")
        return
      end if

      line = adjustl(line)
      if (len_trim(line) == 0 .or. line(1:1) == "#") cycle

      separator = index(line, "=")
      if (separator <= 1 .or. separator >= len_trim(line)) then
        close(unit)
        call fail(result, status_invalid_data, "malformed manifest entry")
        return
      end if

      key = trim(line(:separator - 1))
      value = trim(adjustl(line(separator + 1:)))
      if (entry_count > 0) then
        if (any(seen_keys(:entry_count) == key)) then
          close(unit)
          call fail(result, status_invalid_data, &
                    "duplicate manifest entry: " // key)
          return
        end if
      end if
      if (entry_count == size(seen_keys)) then
        close(unit)
        call fail(result, status_invalid_data, "too many manifest entries")
        return
      end if
      entry_count = entry_count + 1
      seen_keys(entry_count) = key
      call assign_entry(result%value, key, value, io_status)
      if (io_status /= 0) then
        close(unit)
        call fail(result, status_invalid_data, &
                  "invalid or unknown manifest entry: " // key)
        return
      end if
    end do
    close(unit)

    if (.not. eop_manifest_is_complete(result%value)) then
      call fail(result, status_invalid_data, &
                "EOP manifest is incomplete or inconsistent")
      return
    end if

    result%status%code = status_ok
    result%status%message = "ok"
    result%has_value = .true.
  end function load_eop_manifest

  subroutine assign_entry(manifest, key, value, io_status)
    type(eop_manifest_t), intent(inout) :: manifest
    character(len=*), intent(in) :: key
    character(len=*), intent(in) :: value
    integer, intent(out) :: io_status

    io_status = 0
    select case (trim(key))
    case ("schema")
      manifest%schema = value
    case ("format")
      manifest%format = value
    case ("source_filename")
      manifest%source_filename = value
    case ("provider")
      manifest%data%provider = value
    case ("model")
      manifest%data%model = value
    case ("release")
      manifest%data%release = value
    case ("retrieved_utc")
      manifest%retrieved_utc = value
    case ("source_uri")
      manifest%data%source_uri = value
    case ("byte_size")
      if (.not. is_integer_literal(value)) then
        io_status = 1
        return
      end if
      read(value, *, iostat=io_status) manifest%byte_size
    case ("sha256")
      manifest%data%sha256 = value
    case ("upstream_sha256")
      manifest%upstream_sha256 = value
    case ("source_manifest_filename")
      manifest%source_manifest_filename = value
    case ("source_manifest_sha256")
      manifest%source_manifest_sha256 = value
    case ("extracted_utc")
      manifest%extracted_utc = value
    case ("conventions")
      manifest%data%conventions = value
    case ("time_scale")
      manifest%data%time_scale = value
    case ("reference_frame")
      manifest%data%reference_frame = value
    case ("units")
      manifest%data%units = value
    case ("quality_policy")
      manifest%quality_policy = value
    case ("ocean_tide_eop_state")
      manifest%ocean_tide_eop_state = value
    case ("polar_libration_eop_state")
      manifest%polar_libration_eop_state = value
    case ("axial_libration_eop_state")
      manifest%axial_libration_eop_state = value
    case ("zonal_tide_eop_state")
      manifest%zonal_tide_eop_state = value
    case ("tai_utc_source")
      manifest%tai_utc_source = value
    case ("leap_second_sha256")
      manifest%leap_second_sha256 = value
    case ("valid_from_mjd")
      if (.not. is_real_literal(value)) then
        io_status = 1
        return
      end if
      read(value, *, iostat=io_status) manifest%data%valid_from_mjd
    case ("valid_until_mjd")
      if (.not. is_real_literal(value)) then
        io_status = 1
        return
      end if
      read(value, *, iostat=io_status) manifest%data%valid_until_mjd
    case default
      io_status = 1
    end select
  end subroutine assign_entry

  pure logical function eop_manifest_is_complete(manifest)
    type(eop_manifest_t), intent(in) :: manifest
    logical :: has_required_allocations

    has_required_allocations = allocated(manifest%schema) .and. &
                               allocated(manifest%format) .and. &
                               allocated(manifest%source_filename) .and. &
                               allocated(manifest%retrieved_utc) .and. &
                               allocated(manifest%upstream_sha256) .and. &
                               allocated(manifest%quality_policy) .and. &
                               allocated(manifest%ocean_tide_eop_state) .and. &
                               allocated(manifest%polar_libration_eop_state) .and. &
                               allocated(manifest%axial_libration_eop_state) .and. &
                               allocated(manifest%zonal_tide_eop_state) .and. &
                               allocated(manifest%tai_utc_source) .and. &
                               allocated(manifest%leap_second_sha256)
    if (.not. has_required_allocations) then
      eop_manifest_is_complete = .false.
      return
    end if
    if (.not. manifest%data%is_identified()) then
      eop_manifest_is_complete = .false.
      return
    end if
    if (.not. manifest%data%has_scientific_context()) then
      eop_manifest_is_complete = .false.
      return
    end if
    if (.not. manifest%data%has_valid_interval()) then
      eop_manifest_is_complete = .false.
      return
    end if

    eop_manifest_is_complete = (trim(manifest%schema) == eop_manifest_schema .or. &
        trim(manifest%schema) == legacy_eop_manifest_schema) .and. &
        (trim(manifest%format) == "eop20u24c04" .or. &
         trim(manifest%format) == "finals2000a") .and. &
        len_trim(manifest%source_filename) > 0 .and. &
        index(manifest%source_filename, "..") == 0 .and. &
        index(manifest%source_filename, ":") == 0 .and. &
        index(manifest%source_filename, "/") == 0 .and. &
        index(manifest%source_filename, "\") == 0 .and. &
        is_utc_timestamp(manifest%retrieved_utc) .and. &
        is_sha256(manifest%upstream_sha256) .and. &
        is_sha256(manifest%leap_second_sha256) .and. &
        manifest_has_supported_policy(manifest) .and. &
        manifest_has_supported_correction_states(manifest) .and. &
        trim(manifest%tai_utc_source) == eop_tai_utc_sofa_20231011 .and. &
        manifest%byte_size > 0_i64 .and. &
        trim(manifest%data%time_scale) == "UTC" .and. &
        format_has_declared_units(manifest) .and. &
        manifest_has_optional_provenance(manifest)
  end function eop_manifest_is_complete

  pure logical function manifest_has_optional_provenance(manifest)
    type(eop_manifest_t), intent(in) :: manifest
    logical :: present_fields(3)

    present_fields = [allocated(manifest%source_manifest_filename), &
                      allocated(manifest%source_manifest_sha256), &
                      allocated(manifest%extracted_utc)]
    if (.not. any(present_fields)) then
      manifest_has_optional_provenance = .true.
      return
    end if
    if (.not. all(present_fields)) then
      manifest_has_optional_provenance = .false.
      return
    end if

    manifest_has_optional_provenance = &
        len_trim(manifest%source_manifest_filename) > 0 .and. &
        index(manifest%source_manifest_filename, "..") == 0 .and. &
        index(manifest%source_manifest_filename, ":") == 0 .and. &
        index(manifest%source_manifest_filename, "/") == 0 .and. &
        index(manifest%source_manifest_filename, "\") == 0 .and. &
        is_sha256(manifest%source_manifest_sha256) .and. &
        len_trim(manifest%extracted_utc) > 0
  end function manifest_has_optional_provenance

  pure logical function manifest_has_supported_policy(manifest)
    type(eop_manifest_t), intent(in) :: manifest

    select case (trim(manifest%format))
    case ("eop20u24c04")
      manifest_has_supported_policy = trim(manifest%quality_policy) == &
                                      eop_quality_policy_c04_final .or. &
        trim(manifest%quality_policy) == 'model-generated forecast; all records conservatively predicted'
    case ("finals2000a")
      manifest_has_supported_policy = trim(manifest%quality_policy) == &
                                      eop_quality_policy_finals_a
    case default
      manifest_has_supported_policy = .false.
    end select
  end function manifest_has_supported_policy

  pure logical function manifest_has_supported_correction_states(manifest)
    type(eop_manifest_t), intent(in) :: manifest

    manifest_has_supported_correction_states = &
        correction_state_is_supported(manifest%ocean_tide_eop_state) .and. &
        correction_state_is_supported(manifest%polar_libration_eop_state) .and. &
        correction_state_is_supported(manifest%axial_libration_eop_state) .and. &
        correction_state_is_supported(manifest%zonal_tide_eop_state)
  end function manifest_has_supported_correction_states

  pure logical function correction_state_is_supported(state)
    character(len=*), intent(in) :: state

    correction_state_is_supported = &
        trim(state) == eop_correction_removed .or. &
        trim(state) == eop_correction_included
  end function correction_state_is_supported

  pure logical function format_has_declared_units(manifest)
    type(eop_manifest_t), intent(in) :: manifest

    if (.not. allocated(manifest%format) .or. &
        .not. allocated(manifest%data%units)) then
      format_has_declared_units = .false.
      return
    end if

    select case (trim(manifest%format))
    case ("eop20u24c04")
      format_has_declared_units = &
          trim(manifest%data%units) == eop20u24c04_units
    case ("finals2000a")
      format_has_declared_units = &
          trim(manifest%data%units) == finals2000a_units
    case default
      format_has_declared_units = .false.
    end select
  end function format_has_declared_units

  pure logical function is_sha256(value)
    character(len=*), intent(in) :: value

    is_sha256 = len_trim(value) == 64 .and. &
                verify(trim(value), "0123456789abcdefABCDEF") == 0
  end function is_sha256

  pure logical function is_integer_literal(value)
    character(len=*), intent(in) :: value
    integer :: start

    start = 1
    if (len_trim(value) > 0) then
      if (value(1:1) == "+" .or. value(1:1) == "-") start = 2
    end if
    is_integer_literal = start <= len_trim(value) .and. &
                         verify(value(start:len_trim(value)), &
                                "0123456789") == 0
  end function is_integer_literal

  pure logical function is_real_literal(value)
    character(len=*), intent(in) :: value

    is_real_literal = len_trim(value) > 0 .and. &
                      verify(trim(value), "0123456789+-.eEdD") == 0
  end function is_real_literal

  pure logical function is_utc_timestamp(value)
    character(len=*), intent(in) :: value

    is_utc_timestamp = len_trim(value) == 20
    if (.not. is_utc_timestamp) return
    is_utc_timestamp = value(5:5) == "-" .and. &
                       value(8:8) == "-" .and. &
                       value(11:11) == "T" .and. &
                       value(14:14) == ":" .and. &
                       value(17:17) == ":" .and. &
                       value(20:20) == "Z" .and. &
                       verify(value(1:4) // value(6:7) // value(9:10) // &
                              value(12:13) // value(15:16) // value(18:19), &
                              "0123456789") == 0
  end function is_utc_timestamp

  subroutine fail(result, code, message)
    type(eop_manifest_result_t), intent(inout) :: result
    integer, intent(in) :: code
    character(len=*), intent(in) :: message

    result%status%code = code
    result%status%message = message
    result%has_value = .false.
  end subroutine fail

end module apsis_manifest_io
