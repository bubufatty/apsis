module apsis_eop_finals2000a_reader
  !! finals2000A intake retains one stream snapshot before hashing and parsing.
  !! The verified pathname is never reopened after the digest check.
  use apsis_eop_provider, only: eop_quality_missing, &
                                    eop_quality_observed, &
                                    eop_quality_predicted, eop_record_t, &
                                    eop_table_t
  use apsis_fundamental_astronomy, only: fa_dat, fa_dtf2d
  use, intrinsic :: iso_fortran_env, only: int8
  use apsis_kinds, only: i32, i64, r64
  use apsis_leap_second_provider, only: leap_second_provider_state
  use apsis_manifest_io, only: eop_manifest_result_t, eop_manifest_t, &
                                   load_eop_manifest
  use apsis_sha256, only: sha256_bytes, sha256_result_t
  use apsis_status, only: operation_status_t, status_invalid_data, &
                              status_missing_data, &
                              status_ok
  implicit none
  private

  real(r64), parameter :: arcsecond_to_radian = &
      acos(-1.0_r64) / (180.0_r64 * 3600.0_r64)
  real(r64), parameter :: milliarcsecond_to_radian = &
      arcsecond_to_radian / 1000.0_r64
  real(r64), parameter :: mjd_zero = 2400000.5_r64

  type, public :: eop_load_policy_t
    logical :: allow_predicted = .false.
    logical :: require_lod = .true.
    logical :: require_cip_offsets = .true.
  end type eop_load_policy_t

  type, public :: finals2000a_load_result_t
    type(eop_table_t) :: table
    type(operation_status_t) :: status
    integer :: rows_read = 0
    integer :: rows_accepted = 0
    logical :: has_value = .false.
  end type finals2000a_load_result_t

  public :: load_iers_finals2000a

contains

  function load_iers_finals2000a(manifest_path, policy) result(result)
    character(len=*), intent(in) :: manifest_path
    type(eop_load_policy_t), intent(in) :: policy
    type(finals2000a_load_result_t) :: result
    type(eop_manifest_result_t) :: manifest_result
    type(sha256_result_t) :: digest_result
    integer(int8), allocatable :: retained_bytes(:)
    integer(int8) :: trailing_byte
    character(len=:), allocatable :: data_path
    character(len=64) :: leap_second_sha256
    integer(i64) :: actual_size
    integer :: close_status
    integer :: io_status
    integer :: tail_status
    integer :: unit
    logical :: leap_seconds_configured
    logical :: exists
    real(r64) :: leap_valid_from
    real(r64) :: leap_valid_until

    call leap_second_provider_state(leap_seconds_configured, leap_valid_from, &
                                    leap_valid_until, leap_second_sha256)
    if (.not. leap_seconds_configured) then
      call fail(result, status_missing_data, &
                "leap-second provider must be initialized before EOP load")
      return
    end if

    manifest_result = load_eop_manifest(manifest_path)
    if (.not. manifest_result%has_value) then
      result%status = manifest_result%status
      return
    end if
    if (leap_second_sha256 /= &
        manifest_result%value%leap_second_sha256) then
      call fail(result, status_invalid_data, &
                "EOP and active leap-second provenance differ")
      return
    end if
    if (manifest_result%value%data%valid_from_mjd < leap_valid_from .or. &
        manifest_result%value%data%valid_until_mjd >= leap_valid_until) then
      call fail(result, status_invalid_data, &
                "EOP coverage exceeds active leap-second coverage")
      return
    end if
    if (trim(manifest_result%value%format) /= "finals2000a") then
      call fail(result, status_invalid_data, &
                "manifest does not declare finals2000A format")
      return
    end if

    data_path = resolve_sibling(manifest_path, &
                                manifest_result%value%source_filename)
    inquire(file=data_path, exist=exists, size=actual_size, iostat=io_status)
    if (io_status /= 0) then
      call fail(result, status_missing_data, "cannot inspect EOP data file")
      return
    end if
    if (.not. exists) then
      call fail(result, status_missing_data, "cannot inspect EOP data file")
      return
    end if
    if (actual_size /= manifest_result%value%byte_size .or. &
        actual_size <= 0_i64 .or. actual_size > int(huge(0), i64)) then
      call fail(result, status_invalid_data, "EOP data byte size mismatch")
      return
    end if

    allocate(retained_bytes(int(actual_size)), stat=io_status)
    if (io_status /= 0) then
      call fail(result, status_invalid_data, &
                "cannot allocate retained EOP payload")
      return
    end if
    open(newunit=unit, file=data_path, access="stream", form="unformatted", &
         action="read", status="old", iostat=io_status)
    if (io_status /= 0) then
      call fail(result, status_missing_data, "cannot open EOP data file")
      return
    end if
    read(unit, iostat=io_status) retained_bytes
    read(unit, iostat=tail_status) trailing_byte
    close(unit, iostat=close_status)
    if (io_status /= 0 .or. tail_status >= 0 .or. close_status /= 0) then
      call fail(result, status_invalid_data, &
                "EOP payload cannot be retained exactly")
      return
    end if

    digest_result = sha256_bytes(retained_bytes)
    if (.not. digest_result%has_value) then
      result%status = digest_result%status
      return
    end if
    if (digest_result%digest /= manifest_result%value%data%sha256) then
      call fail(result, status_invalid_data, "EOP data SHA-256 mismatch")
      return
    end if

    call load_finals_retained_bytes(retained_bytes, manifest_result%value, &
                                    policy, result)
  end function load_iers_finals2000a

  subroutine load_finals_retained_bytes(bytes, manifest, policy, result)
    integer(int8), intent(in) :: bytes(:)
    type(eop_manifest_t), intent(in) :: manifest
    type(eop_load_policy_t), intent(in) :: policy
    type(finals2000a_load_result_t), intent(inout) :: result
    character(len=512) :: line
    character(len=:), allocatable :: retained_text
    character(len=:), allocatable :: retained_line
    type(operation_status_t) :: table_status
    integer :: cursor
    integer :: data_rows
    integer :: io_status
    integer :: row
    logical :: has_line

    call retained_ascii_text(bytes, retained_text, result%status)
    if (.not. result%status%is_ok()) return

    data_rows = 0
    cursor = 1
    do
      call next_retained_line(retained_text, cursor, retained_line, has_line)
      if (.not. has_line) exit
      if (len(retained_line) > len(line)) then
        call fail(result, status_invalid_data, &
                  "finals2000A line is too long")
        return
      end if
      line = ""
      line = retained_line
      if (len_trim(line) == len(line)) then
        call fail(result, status_invalid_data, &
                  "finals2000A line is too long")
        return
      end if
      if (is_data_line(line)) data_rows = data_rows + 1
    end do

    if (data_rows < 2) then
      call fail(result, status_invalid_data, &
                "EOP data requires at least two records")
      return
    end if

    result%table%manifest = manifest
    allocate(result%table%records(data_rows), stat=io_status)
    if (io_status /= 0) then
      call fail(result, status_invalid_data, &
                "cannot allocate retained finals2000A records")
      return
    end if
    row = 0
    cursor = 1
    do
      call next_retained_line(retained_text, cursor, retained_line, has_line)
      if (.not. has_line) exit
      if (len(retained_line) > len(line)) then
        call fail(result, status_invalid_data, &
                  "finals2000A line is too long")
        return
      end if
      line = ""
      line = retained_line
      if (len_trim(line) == len(line)) then
        call fail(result, status_invalid_data, &
                  "finals2000A line is too long")
        return
      end if
      if (.not. is_data_line(line)) cycle

      row = row + 1
      result%rows_read = result%rows_read + 1
      call parse_finals_record(line, policy, result%table%records(row), &
                               io_status)
      if (io_status /= 0) then
        call fail(result, status_invalid_data, &
                  "finals2000A record violates load policy or format")
        return
      end if
      result%rows_accepted = result%rows_accepted + 1
    end do

    table_status = result%table%validate()
    if (.not. table_status%is_ok()) then
      call fail(result, table_status%code, table_status%message)
      return
    end if

    result%status%code = status_ok
    result%status%message = "ok"
    result%has_value = .true.
  end subroutine load_finals_retained_bytes

  subroutine retained_ascii_text(bytes, text, status)
    integer(int8), intent(in) :: bytes(:)
    character(len=:), allocatable, intent(out) :: text
    type(operation_status_t), intent(out) :: status
    integer :: allocation_status
    integer :: byte_value
    integer :: index_value

    allocate(character(len=size(bytes)) :: text, stat=allocation_status)
    if (allocation_status /= 0) then
      status%code = status_invalid_data
      status%message = "cannot allocate retained EOP text"
      return
    end if
    do index_value = 1, size(bytes)
      byte_value = iand(int(bytes(index_value), i32), 255_i32)
      if (.not. (byte_value == 10 .or. byte_value == 13 .or. &
          byte_value == 9 .or. &
          (byte_value >= 32 .and. byte_value <= 126))) then
        status%code = status_invalid_data
        status%message = "retained EOP payload is not strict ASCII"
        return
      end if
      text(index_value:index_value) = achar(byte_value)
    end do
    status%code = status_ok
    status%message = "ok"
  end subroutine retained_ascii_text

  subroutine next_retained_line(text, cursor, line, has_line)
    character(len=*), intent(in) :: text
    integer, intent(inout) :: cursor
    character(len=:), allocatable, intent(out) :: line
    logical, intent(out) :: has_line
    integer :: line_end
    integer :: line_start
    integer :: newline

    if (cursor > len(text)) then
      line = ""
      has_line = .false.
      return
    end if
    line_start = cursor
    newline = index(text(line_start:), achar(10))
    if (newline == 0) then
      line_end = len(text)
      cursor = len(text) + 1
    else
      line_end = line_start + newline - 2
      cursor = line_start + newline
    end if
    if (line_end < line_start) then
      line = ""
    else
      line = text(line_start:line_end)
    end if
    if (len(line) > 0) then
      if (line(len(line):len(line)) == achar(13)) then
        if (len(line) == 1) then
          line = ""
        else
          line = line(:len(line) - 1)
        end if
      end if
    end if
    has_line = .true.
  end subroutine next_retained_line

  subroutine parse_finals_record(line, policy, record, io_status)
    character(len=*), intent(in) :: line
    type(eop_load_policy_t), intent(in) :: policy
    type(eop_record_t), intent(out) :: record
    integer, intent(out) :: io_status
    character :: cip_flag
    character :: pm_flag
    character :: ut1_flag
    logical :: has_cip
    logical :: has_lod
    logical :: present
    real(r64) :: calendar_mjd
    real(r64) :: delta_at
    real(r64) :: dx_milliarcseconds
    real(r64) :: dx_sigma_milliarcseconds
    real(r64) :: dy_milliarcseconds
    real(r64) :: dy_sigma_milliarcseconds
    real(r64) :: jd1
    real(r64) :: jd2
    real(r64) :: lod_milliseconds
    real(r64) :: lod_sigma_milliseconds
    real(r64) :: value
    integer :: day
    integer :: month
    integer :: sofa_status
    integer :: two_digit_year
    integer :: year

    io_status = 0
    parse_record: block
    call required_integer(line, 1, 2, two_digit_year, present)
    if (.not. present) exit parse_record
    call required_integer(line, 3, 4, month, present)
    if (.not. present) exit parse_record
    call required_integer(line, 5, 6, day, present)
    if (.not. present) exit parse_record
    call required_real(line, 8, 15, record%mjd_utc, present)
    if (.not. present) exit parse_record

    pm_flag = field_character(line, 17)
    ut1_flag = field_character(line, 58)
    cip_flag = field_character(line, 96)
    record%pm_quality = quality_from_flag(pm_flag)
    record%ut1_quality = quality_from_flag(ut1_flag)
    record%cip_quality = quality_from_flag(cip_flag)
    if (record%pm_quality == eop_quality_missing .or. &
        record%ut1_quality == eop_quality_missing) exit parse_record

    call required_real(line, 19, 27, value, present)
    if (.not. present) exit parse_record
    record%xp_radians = value * arcsecond_to_radian
    call required_real(line, 28, 36, value, present)
    if (.not. present) exit parse_record
    record%xp_sigma_radians = value * arcsecond_to_radian
    call required_real(line, 38, 46, value, present)
    if (.not. present) exit parse_record
    record%yp_radians = value * arcsecond_to_radian
    call required_real(line, 47, 55, value, present)
    if (.not. present) exit parse_record
    record%yp_sigma_radians = value * arcsecond_to_radian

    call required_real(line, 59, 68, record%dut1_seconds, present)
    if (.not. present) exit parse_record
    call required_real(line, 69, 78, record%dut1_sigma_seconds, present)
    if (.not. present) exit parse_record

    call optional_real(line, 80, 86, lod_milliseconds, has_lod)
    call optional_real(line, 87, 93, lod_sigma_milliseconds, present)
    has_lod = has_lod .and. present
    record%has_lod = has_lod
    if (has_lod) then
      record%lod_seconds = lod_milliseconds / 1000.0_r64
      record%lod_sigma_seconds = lod_sigma_milliseconds / 1000.0_r64
      record%lod_quality = record%ut1_quality
    else
      record%lod_quality = eop_quality_missing
      if (policy%require_lod) exit parse_record
    end if

    call optional_real(line, 98, 106, dx_milliarcseconds, has_cip)
    call optional_real(line, 107, 115, dx_sigma_milliarcseconds, present)
    has_cip = has_cip .and. present
    call optional_real(line, 117, 125, dy_milliarcseconds, present)
    has_cip = has_cip .and. present
    call optional_real(line, 126, 134, dy_sigma_milliarcseconds, present)
    has_cip = has_cip .and. present
    record%has_dx = has_cip
    record%has_dy = has_cip
    if (has_cip) then
      if (record%cip_quality == eop_quality_missing) exit parse_record
      record%dx_radians = dx_milliarcseconds * milliarcsecond_to_radian
      record%dy_radians = dy_milliarcseconds * milliarcsecond_to_radian
      record%dx_sigma_radians = dx_sigma_milliarcseconds * &
                                milliarcsecond_to_radian
      record%dy_sigma_radians = dy_sigma_milliarcseconds * &
                                milliarcsecond_to_radian
    else
      record%cip_quality = eop_quality_missing
      if (policy%require_cip_offsets) exit parse_record
    end if

    record%predicted = record%pm_quality == eop_quality_predicted .or. &
                       record%ut1_quality == eop_quality_predicted .or. &
                       record%cip_quality == eop_quality_predicted .or. &
                       record%lod_quality == eop_quality_predicted
    if (record%predicted .and. .not. policy%allow_predicted) exit parse_record

    if (record%mjd_utc <= 51543.0_r64) then
      year = 1900 + two_digit_year
    else
      year = 2000 + two_digit_year
    end if
    call fa_dtf2d("UTC", year, month, day, 0, 0, 0.0_r64, &
                  jd1, jd2, sofa_status)
    if (sofa_status < 0) exit parse_record
    calendar_mjd = (jd1 - mjd_zero) + jd2
    if (abs(calendar_mjd - record%mjd_utc) > 1.0e-9_r64) exit parse_record

    call fa_dat(year, month, day, 0.0_r64, delta_at, sofa_status)
    if (sofa_status < 0) exit parse_record
    record%tai_minus_utc_seconds = delta_at
    return
    end block parse_record

    io_status = 1
  end subroutine parse_finals_record

  subroutine required_integer(line, first, last, value, present)
    character(len=*), intent(in) :: line
    integer, intent(in) :: first
    integer, intent(in) :: last
    integer, intent(out) :: value
    logical, intent(out) :: present
    integer :: io_status

    if (len(line) < last) then
      present = .false.
      value = 0
      return
    end if
    if (len_trim(line(first:last)) == 0) then
      present = .false.
      value = 0
      return
    end if
    read(line(first:last), *, iostat=io_status) value
    present = io_status == 0
  end subroutine required_integer

  subroutine required_real(line, first, last, value, present)
    character(len=*), intent(in) :: line
    integer, intent(in) :: first
    integer, intent(in) :: last
    real(r64), intent(out) :: value
    logical, intent(out) :: present

    call optional_real(line, first, last, value, present)
  end subroutine required_real

  subroutine optional_real(line, first, last, value, present)
    character(len=*), intent(in) :: line
    integer, intent(in) :: first
    integer, intent(in) :: last
    real(r64), intent(out) :: value
    logical, intent(out) :: present
    integer :: io_status

    value = 0.0_r64
    if (len_trim(line) < first .or. len(line) < last) then
      present = .false.
      return
    end if
    if (len_trim(line(first:last)) == 0) then
      present = .false.
      return
    end if
    read(line(first:last), *, iostat=io_status) value
    present = io_status == 0
  end subroutine optional_real

  pure character function field_character(line, position)
    character(len=*), intent(in) :: line
    integer, intent(in) :: position

    if (len_trim(line) < position) then
      field_character = " "
    else
      field_character = line(position:position)
    end if
  end function field_character

  pure integer(i32) function quality_from_flag(flag)
    character, intent(in) :: flag

    select case (flag)
    case ("I")
      quality_from_flag = eop_quality_observed
    case ("P")
      quality_from_flag = eop_quality_predicted
    case default
      quality_from_flag = eop_quality_missing
    end select
  end function quality_from_flag

  pure logical function is_data_line(line)
    character(len=*), intent(in) :: line
    character(len=len(line)) :: adjusted

    adjusted = adjustl(line)
    is_data_line = .false.
    if (len_trim(adjusted) == 0) return
    is_data_line = adjusted(1:1) /= "#"
  end function is_data_line

  pure function resolve_sibling(manifest_path, filename) result(path)
    character(len=*), intent(in) :: manifest_path
    character(len=*), intent(in) :: filename
    character(len=:), allocatable :: path
    integer :: separator

    separator = scan(trim(manifest_path), "/\", back=.true.)
    if (separator == 0) then
      path = trim(filename)
    else
      path = manifest_path(:separator) // trim(filename)
    end if
  end function resolve_sibling

  subroutine fail(result, code, message)
    type(finals2000a_load_result_t), intent(inout) :: result
    integer, intent(in) :: code
    character(len=*), intent(in) :: message

    result = finals2000a_load_result_t()
    result%status%code = code
    result%status%message = message
  end subroutine fail

end module apsis_eop_finals2000a_reader
