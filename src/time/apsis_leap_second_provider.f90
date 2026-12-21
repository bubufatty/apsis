module apsis_leap_second_provider
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use apsis_fundamental_astronomy, only: fa_dtf2d
  use apsis_kinds, only: i32, i64, r64
  use apsis_sha256, only: sha256_file, sha256_result_t
  use apsis_status, only: operation_status_t, status_invalid_argument, &
                              status_invalid_data, status_missing_data, &
                              status_ok, status_outside_validity
  implicit none
  private

  character(len=*), parameter, public :: default_leap_second_manifest = &
      "data/time/Leap_Second.manifest"
  character(len=*), parameter :: manifest_schema = &
      "apsis-leap-second-manifest-v1"
  character(len=*), parameter :: legacy_manifest_schema = &
      "utopia-leap-second-manifest-v1"
  character(len=*), parameter :: manifest_format = "iers-leap-second-dat"
  integer, parameter :: maximum_records = 128
  real(r64), parameter :: mjd_zero = 2400000.5_r64

  type, public :: leap_second_table_t
    real(r64), allocatable :: effective_mjd(:)
    real(r64), allocatable :: tai_minus_utc_seconds(:)
    character(len=:), allocatable :: provider
    character(len=:), allocatable :: release
    character(len=:), allocatable :: source_uri
    character(len=64) :: sha256 = repeat("0", 64)
    character(len=64) :: upstream_sha256 = repeat("0", 64)
    real(r64) :: valid_from_mjd = huge(0.0_r64)
    real(r64) :: valid_until_mjd = -huge(0.0_r64)
  contains
    procedure :: lookup_mjd => leap_seconds_at_mjd
    procedure :: validate => validate_leap_second_table
  end type leap_second_table_t

  type, public :: leap_second_lookup_t
    real(r64) :: tai_minus_utc_seconds = 0.0_r64
    type(operation_status_t) :: status
    logical :: has_value = .false.
  end type leap_second_lookup_t

  type, public :: leap_second_load_result_t
    type(leap_second_table_t) :: table
    type(operation_status_t) :: status
    logical :: has_value = .false.
  end type leap_second_load_result_t

  interface
    subroutine apsis_CONFIGURE_DAT(count, mjd, offsets, valid_from, &
                                   valid_until, sha256, raw_status)
      import :: r64
      integer, intent(in) :: count
      real(r64), intent(in) :: mjd(count)
      real(r64), intent(in) :: offsets(count)
      real(r64), intent(in) :: valid_from
      real(r64), intent(in) :: valid_until
      character(len=64), intent(in) :: sha256
      integer, intent(out) :: raw_status
    end subroutine apsis_CONFIGURE_DAT

    subroutine apsis_DAT_PROVIDER_STATE(configured, valid_from, valid_until, &
                                        sha256)
      import :: r64
      logical, intent(out) :: configured
      real(r64), intent(out) :: valid_from
      real(r64), intent(out) :: valid_until
      character(len=64), intent(out) :: sha256
    end subroutine apsis_DAT_PROVIDER_STATE
  end interface

  public :: install_leap_second_provider
  public :: leap_second_provider_state

contains

  function load_leap_second_table(manifest_path) result(result)
    character(len=*), intent(in) :: manifest_path
    type(leap_second_load_result_t) :: result
    character(len=2048) :: line
    character(len=:), allocatable :: data_path
    character(len=:), allocatable :: key
    character(len=:), allocatable :: source_filename
    character(len=:), allocatable :: value
    character(len=64) :: expected_hash
    character(len=64) :: seen(32)
    type(sha256_result_t) :: digest
    type(operation_status_t) :: table_status
    integer(i64) :: actual_size
    integer(i64) :: expected_size
    integer :: entries
    integer :: io_status
    integer :: separator
    integer :: unit
    logical :: exists
    logical :: have_format
    logical :: have_schema
    logical :: have_upstream_hash
    logical :: have_valid_from
    logical :: have_valid_until
    logical :: have_valid_until_policy
    logical :: have_context(8)

    if (len_trim(manifest_path) == 0) then
      call fail_load(result, status_invalid_argument, &
                     "leap-second manifest path is empty")
      return
    end if

    entries = 0
    seen = ""
    expected_hash = ""
    expected_size = -1_i64
    have_format = .false.
    have_schema = .false.
    have_upstream_hash = .false.
    have_valid_from = .false.
    have_valid_until = .false.
    have_valid_until_policy = .false.
    have_context = .false.
    open(newunit=unit, file=trim(manifest_path), status="old", action="read", &
         form="formatted", iostat=io_status)
    if (io_status /= 0) then
      call fail_load(result, status_missing_data, &
                     "cannot open leap-second manifest")
      return
    end if
    do
      read(unit, "(A)", iostat=io_status) line
      if (io_status < 0) exit
      if (io_status > 0 .or. len_trim(line) == len(line)) then
        close(unit)
        call fail_load(result, status_invalid_data, &
                       "cannot read leap-second manifest")
        return
      end if
      line = adjustl(line)
      if (len_trim(line) == 0 .or. line(1:1) == "#") cycle
      separator = index(line, "=")
      if (separator <= 1 .or. separator >= len_trim(line)) then
        close(unit)
        call fail_load(result, status_invalid_data, &
                       "malformed leap-second manifest entry")
        return
      end if
      key = trim(line(:separator - 1))
      value = trim(adjustl(line(separator + 1:)))
      if (entries > 0) then
        if (any(seen(:entries) == key)) then
          close(unit)
          call fail_load(result, status_invalid_data, &
                         "duplicate leap-second manifest entry")
          return
        end if
      end if
      if (entries == size(seen)) then
        close(unit)
        call fail_load(result, status_invalid_data, &
                       "too many leap-second manifest entries")
        return
      end if
      entries = entries + 1
      seen(entries) = key

      select case (key)
      case ("schema")
        have_schema = (value == manifest_schema .or. value == legacy_manifest_schema)
      case ("format")
        have_format = value == manifest_format
      case ("source_filename")
        source_filename = value
      case ("byte_size")
        read(value, *, iostat=io_status) expected_size
      case ("sha256")
        io_status = merge(0, 1, is_sha256(value))
        if (io_status == 0) then
          expected_hash = value
          result%table%sha256 = value
        end if
      case ("upstream_sha256")
        have_upstream_hash = is_sha256(value)
        result%table%upstream_sha256 = value
      case ("valid_from_mjd")
        read(value, *, iostat=io_status) result%table%valid_from_mjd
        have_valid_from = io_status == 0
      case ("valid_until_mjd")
        read(value, *, iostat=io_status) result%table%valid_until_mjd
        have_valid_until = io_status == 0
      case ("valid_until_policy")
        have_valid_until_policy = value == "exclusive"
        io_status = merge(0, 1, have_valid_until_policy)
      case ("provider")
        result%table%provider = value
        have_context(1) = len_trim(value) > 0
        io_status = merge(0, 1, have_context(1))
      case ("model")
        have_context(2) = value == "TAI-UTC"
        io_status = merge(0, 1, have_context(2))
      case ("release")
        result%table%release = value
        have_context(3) = len_trim(value) > 0
        io_status = merge(0, 1, have_context(3))
      case ("retrieved_utc")
        have_context(4) = is_utc_timestamp(value)
        io_status = merge(0, 1, have_context(4))
      case ("source_uri")
        result%table%source_uri = value
        have_context(5) = len_trim(value) > 0
        io_status = merge(0, 1, have_context(5))
      case ("conventions")
        have_context(6) = len_trim(value) > 0
        io_status = merge(0, 1, have_context(6))
      case ("time_scale")
        have_context(7) = value == "UTC"
        io_status = merge(0, 1, have_context(7))
      case ("units")
        have_context(8) = value == "TAI-UTC:second"
        io_status = merge(0, 1, have_context(8))
      case default
        io_status = 1
      end select
      if (io_status /= 0) then
        close(unit)
        call fail_load(result, status_invalid_data, &
                       "invalid leap-second manifest entry")
        return
      end if
    end do
    close(unit)

    if (.not. have_schema .or. .not. have_format .or. &
        .not. allocated(source_filename) .or. expected_size <= 0_i64 .or. &
        .not. is_sha256(expected_hash) .or. .not. have_upstream_hash .or. &
        .not. have_valid_from .or. .not. have_valid_until .or. &
        .not. have_valid_until_policy .or. .not. all(have_context)) then
      call fail_load(result, status_invalid_data, &
                     "leap-second manifest is incomplete")
      return
    end if
    if (.not. safe_filename(source_filename)) then
      call fail_load(result, status_invalid_data, &
                     "unsafe leap-second source filename")
      return
    end if

    data_path = resolve_sibling(manifest_path, source_filename)
    inquire(file=data_path, exist=exists, size=actual_size, iostat=io_status)
    if (io_status /= 0 .or. .not. exists) then
      call fail_load(result, status_missing_data, &
                     "cannot inspect leap-second data file")
      return
    end if
    if (actual_size /= expected_size) then
      call fail_load(result, status_invalid_data, &
                     "leap-second data byte size mismatch")
      return
    end if
    digest = sha256_file(data_path)
    if (.not. digest%has_value) then
      result%status = digest%status
      return
    end if
    if (digest%digest /= expected_hash) then
      call fail_load(result, status_invalid_data, &
                     "leap-second data SHA-256 mismatch")
      return
    end if

    call load_data_file(data_path, result%table, result%status)
    if (.not. result%status%is_ok()) return
    table_status = result%table%validate()
    if (.not. table_status%is_ok()) then
      result%status = table_status
      return
    end if
    result%has_value = .true.
  end function load_leap_second_table

  function install_leap_second_provider(manifest_path) result(status)
    character(len=*), intent(in) :: manifest_path
    type(operation_status_t) :: status
    type(leap_second_load_result_t) :: loaded
    integer :: raw_status

    loaded = load_leap_second_table(manifest_path)
    if (.not. loaded%has_value) then
      status = loaded%status
      return
    end if
    call apsis_CONFIGURE_DAT(size(loaded%table%effective_mjd), &
        loaded%table%effective_mjd, loaded%table%tai_minus_utc_seconds, &
        loaded%table%valid_from_mjd, loaded%table%valid_until_mjd, &
        loaded%table%sha256, raw_status)
    if (raw_status == 0) then
      status%code = status_ok
      status%message = "ok"
    else if (raw_status == 1) then
      status%code = status_invalid_argument
      status%message = "leap-second provider is already configured"
    else
      status%code = status_invalid_data
      status%message = "leap-second provider configuration was rejected"
    end if
  end function install_leap_second_provider

  subroutine leap_second_provider_state(configured, valid_from, valid_until, &
                                        sha256)
    logical, intent(out) :: configured
    real(r64), intent(out) :: valid_from
    real(r64), intent(out) :: valid_until
    character(len=64), intent(out), optional :: sha256
    character(len=64) :: active_sha256

    call apsis_DAT_PROVIDER_STATE(configured, valid_from, valid_until, &
                                  active_sha256)
    if (present(sha256)) sha256 = active_sha256
  end subroutine leap_second_provider_state

  function validate_leap_second_table(self) result(status)
    class(leap_second_table_t), intent(in) :: self
    type(operation_status_t) :: status
    integer :: index

    if (.not. allocated(self%effective_mjd) .or. &
        .not. allocated(self%tai_minus_utc_seconds)) then
      status%code = status_missing_data
      status%message = "leap-second records are not allocated"
      return
    end if
    if (size(self%effective_mjd) < 1 .or. &
        size(self%effective_mjd) /= size(self%tai_minus_utc_seconds)) then
      status%code = status_invalid_data
      status%message = "leap-second record arrays are inconsistent"
      return
    end if
    if (.not. ieee_is_finite(self%valid_from_mjd) .or. &
        .not. ieee_is_finite(self%valid_until_mjd)) then
      status%code = status_invalid_data
      status%message = "leap-second coverage is not finite"
      return
    end if
    if (abs(self%effective_mjd(1) - self%valid_from_mjd) > 1.0e-9_r64 .or. &
        self%valid_until_mjd <= &
        self%effective_mjd(size(self%effective_mjd))) then
      status%code = status_invalid_data
      status%message = "leap-second records do not match manifest coverage"
      return
    end if
    if (abs(self%effective_mjd(1) - 41317.0_r64) > 1.0e-9_r64 .or. &
        abs(self%tai_minus_utc_seconds(1) - 10.0_r64) > 1.0e-9_r64) then
      status%code = status_invalid_data
      status%message = "leap-second table must start at 1972-01-01 with 10 s"
      return
    end if
    do index = 1, size(self%effective_mjd)
      if (.not. ieee_is_finite(self%effective_mjd(index)) .or. &
          .not. ieee_is_finite(self%tai_minus_utc_seconds(index)) .or. &
          self%effective_mjd(index) /= anint(self%effective_mjd(index)) .or. &
          self%tai_minus_utc_seconds(index) /= &
          anint(self%tai_minus_utc_seconds(index))) then
        status%code = status_invalid_data
        status%message = "leap-second record must contain finite integers"
        return
      end if
      if (index > 1) then
        if (self%effective_mjd(index) <= self%effective_mjd(index - 1) .or. &
            abs(self%tai_minus_utc_seconds(index) - &
                self%tai_minus_utc_seconds(index - 1)) /= 1.0_r64) then
          status%code = status_invalid_data
          status%message = &
              "leap-second dates must increase and offsets must change by 1 s"
          return
        end if
      end if
    end do
    status%code = status_ok
    status%message = "ok"
  end function validate_leap_second_table

  function leap_seconds_at_mjd(self, mjd) result(result)
    class(leap_second_table_t), intent(in) :: self
    real(r64), intent(in) :: mjd
    type(leap_second_lookup_t) :: result
    type(operation_status_t) :: table_status
    integer :: index

    table_status = self%validate()
    if (.not. table_status%is_ok()) then
      result%status = table_status
      return
    end if
    if (.not. ieee_is_finite(mjd)) then
      result%status%code = status_invalid_argument
      result%status%message = "leap-second lookup MJD is not finite"
      return
    end if
    if (mjd < self%valid_from_mjd .or. mjd >= self%valid_until_mjd) then
      result%status%code = status_outside_validity
      result%status%message = "epoch is outside leap-second coverage"
      return
    end if
    do index = size(self%effective_mjd), 1, -1
      if (mjd >= self%effective_mjd(index)) then
        result%tai_minus_utc_seconds = self%tai_minus_utc_seconds(index)
        result%status%code = status_ok
        result%status%message = "ok"
        result%has_value = .true.
        return
      end if
    end do
  end function leap_seconds_at_mjd

  subroutine load_data_file(path, table, status)
    character(len=*), intent(in) :: path
    type(leap_second_table_t), intent(inout) :: table
    type(operation_status_t), intent(out) :: status
    character(len=2048) :: line
    real(r64), allocatable :: offsets(:)
    real(r64), allocatable :: epochs(:)
    real(r64) :: calendar_mjd
    real(r64) :: jd1
    real(r64) :: jd2
    integer :: count
    integer :: day
    integer :: io_status
    integer :: month
    integer :: row
    integer :: unit
    integer :: year

    open(newunit=unit, file=path, status="old", action="read", &
         form="formatted", iostat=io_status)
    if (io_status /= 0) then
      status%code = status_missing_data
      status%message = "cannot open leap-second data file"
      return
    end if
    count = 0
    do
      read(unit, "(A)", iostat=io_status) line
      if (io_status < 0) exit
      if (io_status > 0 .or. len_trim(line) == len(line)) then
        close(unit)
        status%code = status_invalid_data
        status%message = "cannot read leap-second data file"
        return
      end if
      line = adjustl(line)
      if (len_trim(line) > 0 .and. line(1:1) /= "#") count = count + 1
    end do
    if (count < 1 .or. count > maximum_records) then
      close(unit)
      status%code = status_invalid_data
      status%message = "invalid leap-second record count"
      return
    end if
    allocate(epochs(count), offsets(count))
    rewind(unit)
    row = 0
    do
      read(unit, "(A)", iostat=io_status) line
      if (io_status < 0) exit
      if (io_status > 0) then
        close(unit)
        status%code = status_invalid_data
        status%message = "cannot read leap-second data file"
        return
      end if
      line = adjustl(line)
      if (len_trim(line) == 0 .or. line(1:1) == "#") cycle
      row = row + 1
      read(line, *, iostat=io_status) epochs(row), day, month, year, &
                                    offsets(row)
      if (io_status /= 0) then
        close(unit)
        status%code = status_invalid_data
        status%message = "malformed leap-second record"
        return
      end if
      call fa_dtf2d("TAI", year, month, day, 0, 0, 0.0_r64, &
                    jd1, jd2, io_status)
      calendar_mjd = (jd1 - mjd_zero) + jd2
      if (io_status < 0 .or. abs(calendar_mjd - epochs(row)) > 1.0e-9_r64) then
        close(unit)
        status%code = status_invalid_data
        status%message = "leap-second date and MJD disagree"
        return
      end if
    end do
    close(unit)
    call move_alloc(epochs, table%effective_mjd)
    call move_alloc(offsets, table%tai_minus_utc_seconds)
    status%code = status_ok
    status%message = "ok"
  end subroutine load_data_file

  pure logical function is_sha256(value)
    character(len=*), intent(in) :: value
    is_sha256 = len_trim(value) == 64 .and. &
                verify(trim(value), "0123456789abcdefABCDEF") == 0
  end function is_sha256

  pure logical function safe_filename(value)
    character(len=*), intent(in) :: value
    safe_filename = len_trim(value) > 0 .and. index(value, "..") == 0 .and. &
                    index(value, ":") == 0 .and. index(value, "/") == 0 .and. &
                    index(value, "\") == 0
  end function safe_filename

  pure logical function is_utc_timestamp(value)
    character(len=*), intent(in) :: value

    is_utc_timestamp = len_trim(value) == 20
    if (.not. is_utc_timestamp) return
    is_utc_timestamp = value(5:5) == "-" .and. value(8:8) == "-" .and. &
        value(11:11) == "T" .and. value(14:14) == ":" .and. &
        value(17:17) == ":" .and. value(20:20) == "Z" .and. &
        verify(value(1:4) // value(6:7) // value(9:10) // &
               value(12:13) // value(15:16) // value(18:19), &
               "0123456789") == 0
  end function is_utc_timestamp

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

  subroutine fail_load(result, code, message)
    type(leap_second_load_result_t), intent(inout) :: result
    integer, intent(in) :: code
    character(len=*), intent(in) :: message

    result%status%code = code
    result%status%message = message
    result%has_value = .false.
  end subroutine fail_load

end module apsis_leap_second_provider
