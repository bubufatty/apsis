module apsis_atmosphere_driver_series
  !! Strict, versioned F10.7/Ap time-series intake for NRLMSIS requests.
  !!
  !! The checked-in fixture is a regression asset only.  Production data must
  !! be acquired independently and recorded by the accompanying manifest.
  use, intrinsic :: iso_fortran_env, only: int8
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use apsis_atmosphere_contract, only: atmosphere_driver_t, &
      atmosphere_geodetic_point_t, make_nrlmsis21_request, &
      nrlmsis21_request_t
  use apsis_kinds, only: i32, i64, r64
  use apsis_sha256, only: sha256_bytes, sha256_file, sha256_result_t
  use apsis_status, only: operation_status_t, status_invalid_argument, &
                              status_invalid_data, status_missing_data, status_ok, &
                              status_outside_validity
  use apsis_time_types, only: epoch_t, time_scale_utc
  implicit none
  private

  real(r64), parameter :: mjd_zero = 2400000.5_r64
  character(len=*), parameter :: series_header = &
      "# APSIS ATMOSPHERE DRIVER SERIES V1"
  character(len=*), parameter :: legacy_series_header = &
      "# UTOPIA ATMOSPHERE DRIVER SERIES V1"
  character(len=*), parameter, public :: atmosphere_driver_series_format = &
      "apsis-atmosphere-driver-series-v1"
  character(len=*), parameter :: legacy_atmosphere_driver_series_format = &
      "utopia-atmosphere-driver-series-v1"

  type :: atmosphere_driver_manifest_t
    character(len=512) :: source_filename = ""
    character(len=256) :: provider = ""
    character(len=256) :: model = ""
    character(len=256) :: release = ""
    character(len=64) :: data_class = ""
    character(len=64) :: interpolation = ""
    character(len=1024) :: units = ""
    character(len=64) :: time_scale = ""
    character(len=64) :: sha256 = ""
    character(len=64) :: upstream_sha256 = ""
    character(len=512) :: upstream_manifest_filename = ""
    character(len=64) :: upstream_manifest_sha256 = ""
    character(len=256) :: upstream_manifest_release = ""
    character(len=256) :: upstream_manifest_model = ""
    integer(i64) :: byte_size = -1_i64
    integer(i64) :: record_count = -1_i64
    logical :: has_ap_history = .false.
    logical :: has_ap_history_entry = .false.
  end type atmosphere_driver_manifest_t

  type, public :: atmosphere_driver_series_t
    private
    real(r64), allocatable :: mjd(:)
    type(atmosphere_driver_t), allocatable :: drivers(:)
    character(len=256) :: provider = ""
    character(len=256) :: model = ""
    character(len=256) :: release = ""
    character(len=512) :: source_path = ""
    character(len=64) :: manifest_sha256_value = ""
    character(len=64) :: retained_payload_sha256_value = ""
    character(len=64) :: upstream_sha256_value = ""
    integer(i64) :: retained_payload_byte_size_value = -1_i64
    real(r64) :: coverage_start_mjd_value = 0.0_r64
    real(r64) :: coverage_end_mjd_value = 0.0_r64
    character(len=64) :: data_class_value = ""
    logical :: initialized = .false.
    logical :: fixture = .false.
  contains
    procedure, public :: evaluate => evaluate_atmosphere_drivers
    procedure, public :: is_initialized => atmosphere_driver_series_is_initialized
    procedure, public :: is_fixture => atmosphere_driver_series_is_fixture
    procedure, public :: has_ap_history => atmosphere_driver_series_has_ap_history
    procedure, public :: provider_name => atmosphere_driver_series_provider
    procedure, public :: model_name => atmosphere_driver_series_model
    procedure, public :: release_name => atmosphere_driver_series_release
    procedure, public :: manifest_sha256 => atmosphere_driver_series_manifest_sha256
    procedure, public :: retained_payload_sha256 => &
        atmosphere_driver_series_retained_payload_sha256
    procedure, public :: upstream_sha256 => atmosphere_driver_series_upstream_sha256
    procedure, public :: retained_payload_byte_size => &
        atmosphere_driver_series_retained_payload_byte_size
    procedure, public :: coverage_start_mjd => atmosphere_driver_series_start_mjd
    procedure, public :: coverage_end_mjd => atmosphere_driver_series_end_mjd
    procedure, public :: data_class_name => atmosphere_driver_series_data_class
  end type atmosphere_driver_series_t

  type, public :: atmosphere_driver_series_result_t
    type(atmosphere_driver_series_t) :: value
    type(operation_status_t) :: status
    logical :: has_value = .false.
  end type atmosphere_driver_series_result_t

  type, public :: atmosphere_driver_result_t
    type(atmosphere_driver_t) :: value
    type(operation_status_t) :: status
    logical :: has_value = .false.
  end type atmosphere_driver_result_t

  public :: load_atmosphere_driver_series
  public :: make_nrlmsis21_request_from_series

contains

  function load_atmosphere_driver_series(manifest_path, allow_fixture) result(result)
    character(len=*), intent(in) :: manifest_path
    logical, intent(in), optional :: allow_fixture
    type(atmosphere_driver_series_result_t) :: result
    type(atmosphere_driver_manifest_t) :: manifest
    type(sha256_result_t) :: manifest_digest
    logical :: fixture_allowed

    result%status%code = status_invalid_argument
    result%status%message = "invalid atmosphere-driver manifest"
    fixture_allowed = .false.
    if (present(allow_fixture)) fixture_allowed = allow_fixture

    call load_atmosphere_driver_manifest_only(manifest_path, manifest, &
                                               result%status)
    if (.not. result%status%is_ok()) return
    manifest_digest = sha256_file(trim(manifest_path))
    if (.not. manifest_digest%has_value) then
      call fail_series(result, manifest_digest%status%code, &
                       manifest_digest%status%message)
      return
    end if
    if (trim(manifest%data_class) == "fixture" .and. .not. fixture_allowed) then
      call fail_series(result, status_missing_data, &
                       "atmosphere-driver fixture requires explicit opt-in")
      return
    end if
    call read_atmosphere_driver_payload( &
        sibling_path(manifest_path, manifest%source_filename), manifest, result)
    if (result%has_value) then
      result%value%manifest_sha256_value = manifest_digest%digest
    end if
  end function load_atmosphere_driver_series

  subroutine load_atmosphere_driver_manifest_only(path, manifest, status)
    character(len=*), intent(in) :: path
    type(atmosphere_driver_manifest_t), intent(out) :: manifest
    type(operation_status_t), intent(out) :: status
    character(len=1024) :: line
    character(len=256) :: key, value
    character(len=64) :: seen_keys(24)
    integer :: unit, ios, separator, seen_count
    logical :: schema_ok, format_ok
    logical :: upstream_manifest_seen(4)

    status%code = status_invalid_argument
    status%message = "invalid atmosphere-driver manifest"
    if (len_trim(path) == 0) then
      status%message = "atmosphere-driver manifest path is empty"
      return
    end if
    schema_ok = .false.
    format_ok = .false.
    seen_count = 0
    seen_keys = ""
    upstream_manifest_seen = .false.

    open(newunit=unit, file=trim(path), status="old", action="read", &
         form="formatted", iostat=ios)
    if (ios /= 0) then
      status%code = status_missing_data
      status%message = "cannot open atmosphere-driver manifest"
      return
    end if
    do
      read(unit, "(A)", iostat=ios) line
      if (ios < 0) exit
      if (ios /= 0 .or. len_trim(line) == len(line)) then
        close(unit)
        status%code = status_invalid_data
        status%message = "cannot read atmosphere-driver manifest"
        return
      end if
      if (len_trim(line) == 0) cycle
      line = adjustl(line)
      if (line(1:1) == "#") cycle
      separator = index(line, "=")
      if (separator <= 1 .or. separator >= len_trim(line)) then
        close(unit)
        status%code = status_invalid_data
        status%message = "malformed atmosphere-driver manifest entry"
        return
      end if
      key = adjustl(trim(line(:separator - 1)))
      value = adjustl(trim(line(separator + 1:)))
      if (seen_count == size(seen_keys)) then
        close(unit)
        status%code = status_invalid_data
        status%message = "too many atmosphere-driver manifest entries"
        return
      end if
      if (seen_count > 0) then
        if (any(seen_keys(:seen_count) == trim(key))) then
          close(unit)
          status%code = status_invalid_data
          status%message = "duplicate atmosphere-driver manifest entry"
          return
        end if
      end if
      seen_count = seen_count + 1
      seen_keys(seen_count) = trim(key)
      select case (trim(key))
      case ("schema")
        schema_ok = trim(value) == "apsis-reference-data-manifest-v1" .or. &
            trim(value) == "utopia-reference-data-manifest-v1"
        if (.not. schema_ok) then
          close(unit)
          status%code = status_invalid_data
          status%message = "unexpected atmosphere-driver manifest schema"
          return
        end if
      case ("format")
        format_ok = trim(value) == atmosphere_driver_series_format .or. &
            trim(value) == legacy_atmosphere_driver_series_format
        if (.not. format_ok) then
          close(unit)
          status%code = status_invalid_data
          status%message = "unexpected atmosphere-driver format"
          return
        end if
      case ("source_filename")
        manifest%source_filename = trim(value)
      case ("provider")
        manifest%provider = trim(value)
      case ("model")
        manifest%model = trim(value)
      case ("release")
        manifest%release = trim(value)
      case ("time_scale")
        manifest%time_scale = trim(value)
      case ("units")
        manifest%units = trim(value)
      case ("sha256")
        manifest%sha256 = trim(value)
      case ("upstream_sha256")
        manifest%upstream_sha256 = trim(value)
      case ("upstream_manifest_filename")
        manifest%upstream_manifest_filename = trim(value)
        upstream_manifest_seen(1) = .true.
      case ("upstream_manifest_sha256")
        manifest%upstream_manifest_sha256 = trim(value)
        upstream_manifest_seen(2) = .true.
      case ("upstream_manifest_release")
        manifest%upstream_manifest_release = trim(value)
        upstream_manifest_seen(3) = .true.
      case ("upstream_manifest_model")
        manifest%upstream_manifest_model = trim(value)
        upstream_manifest_seen(4) = .true.
      case ("byte_size")
        read(value, *, iostat=ios) manifest%byte_size
        if (ios /= 0) then
          close(unit)
          status%code = status_invalid_data
          status%message = "invalid atmosphere-driver byte_size"
          return
        end if
      case ("record_count")
        read(value, *, iostat=ios) manifest%record_count
        if (ios /= 0) then
          close(unit)
          status%code = status_invalid_data
          status%message = "invalid atmosphere-driver record_count"
          return
        end if
      case ("has_ap_history")
        manifest%has_ap_history_entry = .true.
        select case (trim(value))
        case ("true")
          manifest%has_ap_history = .true.
        case ("false")
          manifest%has_ap_history = .false.
        case default
          close(unit)
          status%code = status_invalid_data
          status%message = "invalid atmosphere-driver has_ap_history"
          return
        end select
      case ("data_class")
        manifest%data_class = trim(value)
      case ("interpolation")
        manifest%interpolation = trim(value)
      case default
        close(unit)
        status%code = status_invalid_data
        status%message = "unknown atmosphere-driver manifest entry"
        return
      end select
    end do
    close(unit)

    if (any(upstream_manifest_seen) .and. .not. all(upstream_manifest_seen)) then
      status%code = status_invalid_data
      status%message = "incomplete atmosphere-driver upstream manifest provenance"
      return
    end if
    if (all(upstream_manifest_seen)) then
      if (len_trim(manifest%upstream_manifest_filename) == 0 .or. &
          len_trim(manifest%upstream_manifest_sha256) /= 64 .or. &
          verify(trim(manifest%upstream_manifest_sha256), &
                 "0123456789abcdefABCDEF") /= 0 .or. &
          len_trim(manifest%upstream_manifest_release) == 0 .or. &
          len_trim(manifest%upstream_manifest_model) == 0) then
        status%code = status_invalid_data
        status%message = "invalid atmosphere-driver upstream manifest provenance"
        return
      end if
    end if

    if (.not. schema_ok .or. .not. format_ok .or. &
        trim(manifest%time_scale) /= "UTC" .or. &
        trim(manifest%units) /= "MJD_UTC,sfu,sfu,Ap" .or. &
        len_trim(manifest%source_filename) == 0 .or. &
        len_trim(manifest%provider) == 0 .or. &
        len_trim(manifest%model) == 0 .or. &
        len_trim(manifest%release) == 0 .or. &
        (trim(manifest%data_class) /= "fixture" .and. &
         trim(manifest%data_class) /= "production") .or. &
        trim(manifest%interpolation) /= "linear" .or. &
        len_trim(manifest%sha256) /= 64 .or. &
        len_trim(manifest%upstream_sha256) /= 64 .or. &
        manifest%byte_size <= 0_i64 .or. &
        manifest%record_count < 2_i64 .or. &
        .not. manifest%has_ap_history_entry) then
      status%code = status_invalid_data
      status%message = "incomplete atmosphere-driver manifest"
      return
    end if
    status%code = status_ok
    status%message = "ok"
  end subroutine load_atmosphere_driver_manifest_only

  subroutine read_atmosphere_driver_payload(path, manifest, result)
    character(len=*), intent(in) :: path
    type(atmosphere_driver_manifest_t), intent(in) :: manifest
    type(atmosphere_driver_series_result_t), intent(inout) :: result
    integer(int8), allocatable :: bytes(:)
    integer(int8) :: trailing_byte
    type(sha256_result_t) :: digest
    integer(i64) :: actual_bytes
    integer :: unit, ios, tail_status, close_status
    logical :: exists

    inquire(file=path, exist=exists, size=actual_bytes, iostat=ios)
    if (ios /= 0) then
      call fail_series(result, status_missing_data, &
                       "cannot inspect atmosphere-driver payload")
      return
    end if
    if (.not. exists) then
      call fail_series(result, status_missing_data, "atmosphere-driver payload is missing")
      return
    end if
    if (actual_bytes /= manifest%byte_size .or. actual_bytes <= 0_i64 .or. &
        actual_bytes > int(huge(0), i64)) then
      call fail_series(result, status_invalid_data, "atmosphere-driver payload size mismatch")
      return
    end if
    allocate(bytes(int(actual_bytes)), stat=ios)
    if (ios /= 0) then
      call fail_series(result, status_invalid_data, &
                       "cannot allocate atmosphere-driver payload")
      return
    end if
    open(newunit=unit, file=path, access="stream", form="unformatted", &
         status="old", action="read", iostat=ios)
    if (ios /= 0) then
      call fail_series(result, status_missing_data, "cannot open atmosphere-driver payload")
      return
    end if
    read(unit, iostat=ios) bytes
    read(unit, iostat=tail_status) trailing_byte
    close(unit, iostat=close_status)
    if (ios /= 0 .or. tail_status >= 0 .or. close_status /= 0) then
      call fail_series(result, status_invalid_data, &
                       "atmosphere-driver payload cannot be retained exactly")
      return
    end if
    digest = sha256_bytes(bytes)
    if (.not. digest%has_value) then
      call fail_series(result, digest%status%code, digest%status%message)
      return
    end if
    if (digest%digest /= manifest%sha256) then
      call fail_series(result, status_invalid_data, &
                       "atmosphere-driver payload SHA-256 mismatch")
      return
    end if
    call parse_atmosphere_driver_payload(bytes, path, manifest, result)
  end subroutine read_atmosphere_driver_payload

  subroutine parse_atmosphere_driver_payload(bytes, path, manifest, result)
    integer(int8), intent(in) :: bytes(:)
    character(len=*), intent(in) :: path
    type(atmosphere_driver_manifest_t), intent(in) :: manifest
    type(atmosphere_driver_series_result_t), intent(inout) :: result
    type(atmosphere_driver_series_t) :: series
    character(len=:), allocatable :: text, retained_line
    character(len=1024) :: line
    integer :: ios, extra_status, n, cursor
    logical :: has_line, saw_header
    real(r64) :: mjd, fprev, favg, ap
    real(r64) :: history(6), extra_history_value

    call retained_ascii_text(bytes, text, result)
    if (.not. result%status%is_ok()) return
    if (manifest%record_count > int(huge(0), i64)) then
      call fail_series(result, status_invalid_data, &
                       "atmosphere-driver record count is too large")
      return
    end if
    allocate(series%mjd(int(manifest%record_count)), &
             series%drivers(int(manifest%record_count)), stat=ios)
    if (ios /= 0) then
      call fail_series(result, status_invalid_data, &
                       "cannot allocate atmosphere-driver series")
      return
    end if

    cursor = 1
    n = 0
    saw_header = .false.
    do
      call next_retained_line(text, cursor, retained_line, has_line)
      if (.not. has_line) exit
      if (len(retained_line) >= len(line)) then
        call fail_series(result, status_invalid_data, &
                         "atmosphere-driver payload line is too long")
        return
      end if
      line = ""
      line = retained_line
      if (.not. saw_header) then
        if (trim(line) /= series_header .and. &
            trim(line) /= legacy_series_header) then
          call fail_series(result, status_invalid_data, &
                           "invalid atmosphere-driver payload header")
          return
        end if
        saw_header = .true.
        cycle
      end if
      line = adjustl(line)
      if (len_trim(line) == 0) cycle
      if (line(1:1) == "#") cycle
      n = n + 1
      if (n > size(series%mjd)) then
        call fail_series(result, status_invalid_data, &
                         "atmosphere-driver record count mismatch")
        return
      end if
      history = 0.0_r64
      extra_history_value = 0.0_r64
      if (manifest%has_ap_history) then
        read(line, *, iostat=ios) mjd, fprev, favg, ap, history
        if (ios == 0) then
          read(line, *, iostat=extra_status) mjd, fprev, favg, ap, history, &
              extra_history_value
          if (extra_status == 0) then
            call fail_series(result, status_invalid_data, &
                "atmosphere-driver record has more than six Ap history values")
            return
          else if (extra_status > 0) then
            call fail_series(result, status_invalid_data, &
                "invalid trailing atmosphere-driver value")
            return
          end if
        end if
      else
        read(line, *, iostat=ios) mjd, fprev, favg, ap
      end if
      if (ios /= 0 .or. .not. all(ieee_is_finite([mjd, fprev, favg, ap])) .or. &
          fprev < 0.0_r64 .or. favg < 0.0_r64 .or. ap < 0.0_r64 .or. &
          (manifest%has_ap_history .and. &
           (any(.not. ieee_is_finite(history)) .or. any(history < 0.0_r64)))) then
        call fail_series(result, status_invalid_data, &
                         "invalid atmosphere-driver record")
        return
      end if
      ! Fortran does not guarantee short-circuit evaluation of .and.; keep
      ! the predecessor access inside an explicit guard for the first row.
      if (n > 1) then
        if (mjd <= series%mjd(n - 1)) then
          call fail_series(result, status_invalid_data, &
              "atmosphere-driver epochs are not increasing"); return
        end if
      end if
      series%mjd(n) = mjd
      series%drivers(n)%f107_previous_day_sfu = fprev
      series%drivers(n)%f107_81_day_sfu = favg
      series%drivers(n)%ap_daily = ap
      series%drivers(n)%has_ap_history = manifest%has_ap_history
      if (manifest%has_ap_history) series%drivers(n)%ap_history = history
    end do
    if (.not. saw_header .or. n /= size(series%mjd)) then
      call fail_series(result, status_invalid_data, &
                       "atmosphere-driver record count mismatch")
      return
    end if
    series%provider = manifest%provider
    series%model = manifest%model
    series%release = manifest%release
    series%source_path = trim(path)
    series%retained_payload_sha256_value = manifest%sha256
    series%upstream_sha256_value = manifest%upstream_sha256
    series%retained_payload_byte_size_value = manifest%byte_size
    series%coverage_start_mjd_value = series%mjd(1)
    series%coverage_end_mjd_value = series%mjd(size(series%mjd))
    series%data_class_value = manifest%data_class
    series%fixture = trim(manifest%data_class) == "fixture"
    series%initialized = .true.
    result%value = series
    result%status%code = status_ok
    result%status%message = "ok"
    result%has_value = .true.
  end subroutine parse_atmosphere_driver_payload

  subroutine retained_ascii_text(bytes, text, result)
    integer(int8), intent(in) :: bytes(:)
    character(len=:), allocatable, intent(out) :: text
    type(atmosphere_driver_series_result_t), intent(inout) :: result
    integer :: i, code

    allocate(character(len=size(bytes)) :: text)
    do i = 1, size(bytes)
      code = iand(int(bytes(i), i32), int(z'FF', i32))
      if (code /= 9 .and. code /= 10 .and. code /= 13 .and. &
          (code < 32 .or. code > 126)) then
        call fail_series(result, status_invalid_data, &
                         "atmosphere-driver payload is not strict ASCII")
        return
      end if
      text(i:i) = achar(code)
    end do
    result%status%code = status_ok
    result%status%message = "ok"
  end subroutine retained_ascii_text

  subroutine next_retained_line(text, cursor, line, has_line)
    character(len=*), intent(in) :: text
    integer, intent(inout) :: cursor
    character(len=:), allocatable, intent(out) :: line
    logical, intent(out) :: has_line
    integer :: newline

    if (cursor > len(text)) then
      line = ""
      has_line = .false.
      return
    end if
    newline = index(text(cursor:), achar(10))
    if (newline == 0) then
      line = text(cursor:)
      cursor = len(text) + 1
    else
      if (newline == 1) then
        line = ""
      else
        line = text(cursor:cursor + newline - 2)
      end if
      cursor = cursor + newline
    end if
    if (len(line) > 0) then
      if (line(len(line):len(line)) == achar(13)) line = line(:len(line) - 1)
    end if
    has_line = .true.
  end subroutine next_retained_line

  function evaluate_atmosphere_drivers(self, utc) result(result)
    class(atmosphere_driver_series_t), intent(in) :: self
    type(epoch_t), intent(in) :: utc
    type(atmosphere_driver_result_t) :: result
    real(r64) :: mjd, weight
    integer :: lower

    if (.not. self%initialized .or. .not. allocated(self%mjd)) then
      call fail_driver(result, status_missing_data, "atmosphere-driver series is uninitialized")
      return
    end if
    if (utc%scale /= time_scale_utc) then
      call fail_driver(result, status_invalid_argument, "atmosphere-driver series requires UTC")
      return
    end if
    mjd = (utc%jd%part1 - mjd_zero) + utc%jd%part2
    if (.not. ieee_is_finite(mjd)) then
      call fail_driver(result, status_invalid_argument, "atmosphere-driver epoch is not finite")
      return
    end if
    if (mjd < self%mjd(1) .or. mjd > self%mjd(size(self%mjd))) then
      call fail_driver(result, status_outside_validity, "atmosphere-driver epoch is outside series")
      return
    end if
    lower = locate_epoch(self%mjd, mjd)
    if (lower == size(self%mjd)) then
      result%value = self%drivers(lower)
    else
      weight = (mjd - self%mjd(lower)) / (self%mjd(lower + 1) - self%mjd(lower))
      result%value%f107_previous_day_sfu = lerp( &
          self%drivers(lower)%f107_previous_day_sfu, &
          self%drivers(lower + 1)%f107_previous_day_sfu, weight)
      result%value%f107_81_day_sfu = lerp(self%drivers(lower)%f107_81_day_sfu, self%drivers(lower + 1)%f107_81_day_sfu, weight)
      result%value%ap_daily = lerp(self%drivers(lower)%ap_daily, self%drivers(lower + 1)%ap_daily, weight)
      result%value%has_ap_history = self%drivers(lower)%has_ap_history
      if (result%value%has_ap_history) then
        result%value%ap_history = (1.0_r64 - weight) * self%drivers(lower)%ap_history + weight * self%drivers(lower + 1)%ap_history
      end if
    end if
    result%status%code = status_ok
    result%status%message = "ok"
    result%has_value = .true.
  end function evaluate_atmosphere_drivers

  function make_nrlmsis21_request_from_series(self, utc, point) result(result)
    !! Compose a versioned driver sample with the SOFA-backed NRLMSIS request
    !! contract.  No density model is called at this boundary.
    class(atmosphere_driver_series_t), intent(in) :: self
    type(epoch_t), intent(in) :: utc
    type(atmosphere_geodetic_point_t), intent(in) :: point
    type(nrlmsis21_request_t) :: result
    type(atmosphere_driver_result_t) :: drivers

    drivers = self%evaluate(utc)
    if (.not. drivers%has_value) then
      result%status = drivers%status
      return
    end if
    result = make_nrlmsis21_request(utc, point, drivers%value)
  end function make_nrlmsis21_request_from_series

  pure integer function locate_epoch(values, x)
    real(r64), intent(in) :: values(:), x
    integer :: low, high, mid
    low = 1
    high = size(values)
    do while (high - low > 1)
      mid = (low + high) / 2
      if (x < values(mid)) then
        high = mid
      else
        low = mid
      end if
    end do
    locate_epoch = low
    if (x >= values(size(values))) locate_epoch = size(values)
  end function locate_epoch

  pure real(r64) function lerp(a, b, weight)
    real(r64), intent(in) :: a, b, weight
    lerp = a + weight * (b - a)
  end function lerp

  pure logical function atmosphere_driver_series_is_initialized(self)
    class(atmosphere_driver_series_t), intent(in) :: self
    atmosphere_driver_series_is_initialized = self%initialized
  end function atmosphere_driver_series_is_initialized

  pure logical function atmosphere_driver_series_is_fixture(self)
    class(atmosphere_driver_series_t), intent(in) :: self
    atmosphere_driver_series_is_fixture = self%fixture
  end function atmosphere_driver_series_is_fixture

  pure logical function atmosphere_driver_series_has_ap_history(self)
    class(atmosphere_driver_series_t), intent(in) :: self

    atmosphere_driver_series_has_ap_history = .false.
    if (.not. self%initialized .or. .not. allocated(self%drivers)) return
    if (size(self%drivers) < 1) return
    atmosphere_driver_series_has_ap_history = self%drivers(1)%has_ap_history
  end function atmosphere_driver_series_has_ap_history

  pure function atmosphere_driver_series_provider(self) result(name)
    class(atmosphere_driver_series_t), intent(in) :: self
    character(len=256) :: name
    name = self%provider
  end function atmosphere_driver_series_provider

  pure function atmosphere_driver_series_model(self) result(name)
    class(atmosphere_driver_series_t), intent(in) :: self
    character(len=256) :: name
    name = self%model
  end function atmosphere_driver_series_model

  pure function atmosphere_driver_series_release(self) result(name)
    class(atmosphere_driver_series_t), intent(in) :: self
    character(len=256) :: name
    name = self%release
  end function atmosphere_driver_series_release

  pure function atmosphere_driver_series_manifest_sha256(self) result(value)
    class(atmosphere_driver_series_t), intent(in) :: self
    character(len=64) :: value
    value = self%manifest_sha256_value
  end function atmosphere_driver_series_manifest_sha256

  pure function atmosphere_driver_series_retained_payload_sha256(self) result(value)
    class(atmosphere_driver_series_t), intent(in) :: self
    character(len=64) :: value
    value = self%retained_payload_sha256_value
  end function atmosphere_driver_series_retained_payload_sha256

  pure function atmosphere_driver_series_upstream_sha256(self) result(value)
    class(atmosphere_driver_series_t), intent(in) :: self
    character(len=64) :: value
    value = self%upstream_sha256_value
  end function atmosphere_driver_series_upstream_sha256

  pure integer(i64) function atmosphere_driver_series_retained_payload_byte_size(self)
    class(atmosphere_driver_series_t), intent(in) :: self
    atmosphere_driver_series_retained_payload_byte_size = &
        self%retained_payload_byte_size_value
  end function atmosphere_driver_series_retained_payload_byte_size

  pure real(r64) function atmosphere_driver_series_start_mjd(self)
    class(atmosphere_driver_series_t), intent(in) :: self
    atmosphere_driver_series_start_mjd = self%coverage_start_mjd_value
  end function atmosphere_driver_series_start_mjd

  pure real(r64) function atmosphere_driver_series_end_mjd(self)
    class(atmosphere_driver_series_t), intent(in) :: self
    atmosphere_driver_series_end_mjd = self%coverage_end_mjd_value
  end function atmosphere_driver_series_end_mjd

  pure function atmosphere_driver_series_data_class(self) result(value)
    class(atmosphere_driver_series_t), intent(in) :: self
    character(len=64) :: value
    value = self%data_class_value
  end function atmosphere_driver_series_data_class

  function sibling_path(manifest_path, filename) result(path)
    character(len=*), intent(in) :: manifest_path, filename
    character(len=1024) :: path
    integer :: slash
    ! A single Windows separator, independent of -fbackslash compiler options.
    slash = max(index(manifest_path, achar(92), back=.true.), index(manifest_path, "/", back=.true.))
    if (slash > 0) then
      path = trim(manifest_path(:slash)) // trim(filename)
    else
      path = trim(filename)
    end if
  end function sibling_path

  subroutine fail_series(result, code, message)
    type(atmosphere_driver_series_result_t), intent(inout) :: result
    integer(i32), intent(in) :: code
    character(len=*), intent(in) :: message
    result%value = atmosphere_driver_series_t()
    result%status%code = code
    result%status%message = message
    result%has_value = .false.
  end subroutine fail_series

  subroutine fail_driver(result, code, message)
    type(atmosphere_driver_result_t), intent(inout) :: result
    integer(i32), intent(in) :: code
    character(len=*), intent(in) :: message
    result%value = atmosphere_driver_t()
    result%status%code = code
    result%status%message = message
    result%has_value = .false.
  end subroutine fail_driver

end module apsis_atmosphere_driver_series
