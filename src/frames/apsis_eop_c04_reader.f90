module apsis_eop_c04_reader
  !! C04 intake retains one stream snapshot, then sizes, hashes, converts and
  !! parses that same byte array.  The verified pathname is never reopened.
  use apsis_eop_provider, only: eop_quality_final, eop_quality_predicted, eop_record_t, &
                                    eop_table_t
  use apsis_fundamental_astronomy, only: fa_dat, fa_dtf2d
  use, intrinsic :: iso_fortran_env, only: int8
  use apsis_kinds, only: i32, i64, r64
  use apsis_leap_second_provider, only: leap_second_provider_state
  use apsis_manifest_io, only: eop_manifest_result_t, eop_manifest_t, &
                                   load_eop_manifest
  use apsis_sha256, only: sha256_bytes, sha256_result_t
  use apsis_status, only: operation_status_t, status_invalid_data, &
                              status_missing_data, status_ok
  implicit none
  private

  real(r64), parameter :: arcsecond_to_radian = &
      acos(-1.0_r64) / (180.0_r64 * 3600.0_r64)
  real(r64), parameter :: mjd_zero = 2400000.5_r64

  type, public :: eop_load_result_t
    type(eop_table_t) :: table
    type(operation_status_t) :: status
    integer :: rows_read = 0
    integer :: rows_accepted = 0
    logical :: has_value = .false.
  end type eop_load_result_t

  public :: load_iers_c04

contains

  function load_iers_c04(manifest_path) result(result)
    character(len=*), intent(in) :: manifest_path
    type(eop_load_result_t) :: result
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
    if (trim(manifest_result%value%format) /= "eop20u24c04") then
      call fail(result, status_invalid_data, &
                "manifest does not declare EOP 20u24 C04 format")
      return
    end if

    data_path = resolve_sibling(manifest_path, &
                                manifest_result%value%source_filename)
    inquire(file=data_path, exist=exists, size=actual_size, iostat=io_status)
    if (io_status /= 0 .or. .not. exists) then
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

    call load_c04_retained_bytes(retained_bytes, manifest_result%value, result)
  end function load_iers_c04

  subroutine load_c04_retained_bytes(bytes, manifest, result)
    integer(int8), intent(in) :: bytes(:)
    type(eop_manifest_t), intent(in) :: manifest
    type(eop_load_result_t), intent(inout) :: result
    character(len=2048) :: line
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
        call fail(result, status_invalid_data, "C04 EOP line is too long")
        return
      end if
      line = ""
      line = retained_line
      if (len_trim(line) == len(line)) then
        call fail(result, status_invalid_data, "C04 EOP line is too long")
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
                "cannot allocate retained C04 records")
      return
    end if
    row = 0
    cursor = 1
    do
      call next_retained_line(retained_text, cursor, retained_line, has_line)
      if (.not. has_line) exit
      if (len(retained_line) > len(line)) then
        call fail(result, status_invalid_data, "C04 EOP line is too long")
        return
      end if
      line = ""
      line = retained_line
      if (len_trim(line) == len(line)) then
        call fail(result, status_invalid_data, "C04 EOP line is too long")
        return
      end if
      if (.not. is_data_line(line)) cycle

      row = row + 1
      result%rows_read = result%rows_read + 1
      call parse_c04_record(line, result%table%records(row), io_status)
      if (io_status /= 0) then
        call fail(result, status_invalid_data, "malformed C04 EOP record")
        return
      end if
      if(trim(manifest%quality_policy)=='model-generated forecast; all records conservatively predicted') then
        result%table%records(row)%pm_quality=eop_quality_predicted
        result%table%records(row)%ut1_quality=eop_quality_predicted
        result%table%records(row)%cip_quality=eop_quality_predicted
        result%table%records(row)%lod_quality=eop_quality_predicted
        result%table%records(row)%predicted=.true.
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
  end subroutine load_c04_retained_bytes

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

  subroutine parse_c04_record(line, record, io_status)
    character(len=*), intent(in) :: line
    type(eop_record_t), intent(out) :: record
    integer, intent(out) :: io_status
    real(r64) :: errors(8)
    real(r64) :: calendar_mjd
    real(r64) :: delta_at
    real(r64) :: dx_arcseconds
    real(r64) :: dy_arcseconds
    real(r64) :: jd1
    real(r64) :: jd2
    real(r64) :: lod_seconds
    real(r64) :: ut1_minus_utc
    real(r64) :: xp_arcseconds
    real(r64) :: xp_rate_arcseconds_per_day
    real(r64) :: yp_arcseconds
    real(r64) :: yp_rate_arcseconds_per_day
    integer :: day
    integer :: hour
    integer :: month
    integer :: sofa_status
    integer :: year

    if (count_fields(line) /= 21) then
      io_status = 1
      return
    end if
    read(line, *, iostat=io_status) year, month, day, hour, &
        record%mjd_utc, xp_arcseconds, yp_arcseconds, ut1_minus_utc, &
        dx_arcseconds, dy_arcseconds, xp_rate_arcseconds_per_day, &
        yp_rate_arcseconds_per_day, lod_seconds, errors
    if (io_status /= 0) return
    if (hour /= 0) then
      io_status = 1
      return
    end if

    call fa_dtf2d("UTC", year, month, day, hour, 0, 0.0_r64, &
                  jd1, jd2, sofa_status)
    if (sofa_status < 0) then
      io_status = 1
      return
    end if
    calendar_mjd = (jd1 - mjd_zero) + jd2
    if (abs(calendar_mjd - record%mjd_utc) > 1.0e-9_r64) then
      io_status = 1
      return
    end if

    call fa_dat(year, month, day, 0.0_r64, delta_at, sofa_status)
    if (sofa_status < 0) then
      io_status = 1
      return
    end if

    record%xp_radians = xp_arcseconds * arcsecond_to_radian
    record%yp_radians = yp_arcseconds * arcsecond_to_radian
    record%dut1_seconds = ut1_minus_utc
    record%tai_minus_utc_seconds = delta_at
    record%dx_radians = dx_arcseconds * arcsecond_to_radian
    record%dy_radians = dy_arcseconds * arcsecond_to_radian
    record%lod_seconds = lod_seconds
    record%xp_rate_rad_per_day = xp_rate_arcseconds_per_day * &
                                 arcsecond_to_radian
    record%yp_rate_rad_per_day = yp_rate_arcseconds_per_day * &
                                 arcsecond_to_radian
    record%xp_sigma_radians = errors(1) * arcsecond_to_radian
    record%yp_sigma_radians = errors(2) * arcsecond_to_radian
    record%dut1_sigma_seconds = errors(3)
    record%dx_sigma_radians = errors(4) * arcsecond_to_radian
    record%dy_sigma_radians = errors(5) * arcsecond_to_radian
    record%xp_rate_sigma_rad_per_day = errors(6) * arcsecond_to_radian
    record%yp_rate_sigma_rad_per_day = errors(7) * arcsecond_to_radian
    record%lod_sigma_seconds = errors(8)
    record%has_pm_rates = .true.
    record%has_lod = .true.
    record%has_dx = .true.
    record%has_dy = .true.
    record%pm_quality = eop_quality_final
    record%ut1_quality = eop_quality_final
    record%cip_quality = eop_quality_final
    record%lod_quality = eop_quality_final
    record%predicted = .false.
    io_status = 0
  end subroutine parse_c04_record

  pure integer function count_fields(line) result(count)
    character(len=*), intent(in) :: line
    integer :: index
    logical :: inside_field

    count = 0
    inside_field = .false.
    do index = 1, len_trim(line)
      if (line(index:index) == " " .or. line(index:index) == achar(9)) then
        inside_field = .false.
      else if (.not. inside_field) then
        count = count + 1
        inside_field = .true.
      end if
    end do
  end function count_fields

  pure logical function is_data_line(line)
    character(len=*), intent(in) :: line
    character(len=len(line)) :: adjusted

    adjusted = adjustl(line)
    is_data_line = len_trim(adjusted) > 0 .and. adjusted(1:1) /= "#"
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
    type(eop_load_result_t), intent(inout) :: result
    integer, intent(in) :: code
    character(len=*), intent(in) :: message

    result = eop_load_result_t()
    result%status%code = code
    result%status%message = message
  end subroutine fail

end module apsis_eop_c04_reader
