module apsis_gnss_rinex_parser
  !! Minimal, strict RINEX 3 observation adapter for the NG UOBS boundary.
  !!
  !! Each populated RINEX observable becomes one canonical scalar record:
  !! C* pseudorange is metres, L* carrier phase is cycles converted to
  !! metres, D* Doppler is Hz, and S* signal strength is dB-Hz.  The first
  !! implementation accepts UTC and GPS-tagged observation epochs.  Galileo
  !! and QZSS use the same continuous offset as GPS.  Other time systems are
  !! rejected rather than silently treating their calendar text as UTC.
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use, intrinsic :: iso_fortran_env, only: iostat_end
  use apsis_kinds, only: i32, r64
  use apsis_observation_exchange, only: &
      build_unified_observation_dataset, make_gnss_observation, &
      observation_kind_gnss_carrier_phase, observation_kind_gnss_doppler, &
      observation_kind_gnss_pseudorange, observation_kind_gnss_signal_strength, &
      observation_identity_t, unified_observation_dataset_t, &
      unified_observation_record_t
  use apsis_status, only: operation_status_t, status_invalid_argument, &
      status_invalid_data, status_missing_data, status_ok
  use apsis_time_service, only: tai_to_tt, tai_to_utc, &
      time_conversion_result_t, utc_from_calendar, utc_to_tai
  use apsis_time_types, only: epoch_t, make_epoch, time_scale_tai
  implicit none
  private

  integer, parameter :: maximum_line_length = 8192
  integer, parameter :: maximum_systems = 8
  integer, parameter :: maximum_observation_types = 64
  character(len=*), parameter :: default_reference_system = "GNSS"
  character(len=*), parameter :: default_reference_origin = "receiver antenna"
  real(r64), parameter :: speed_of_light_m_per_s = 299792458.0_r64

  type, public :: rinex3_parse_options_t
    character(len=64) :: receiver_id = ""
    character(len=32) :: reference_system = default_reference_system
    character(len=64) :: reference_origin = default_reference_origin
    character(len=128) :: producer = "NG RINEX 3 GNSS adapter"
    real(r64) :: sigma_pseudorange_m = 1.0_r64
    real(r64) :: sigma_carrier_phase_m = 0.01_r64
    !! Sign convention of the incoming RINEX carrier phase in cycles.
    !! Most receivers publish the usual positive geometric phase; a few
    !! legacy teqc/UNAVCO streams publish the opposite (negative) convention.
    !! The sign is explicit so the UOBS record remains a metric observable.
    real(r64) :: carrier_phase_sign = 1.0_r64
    real(r64) :: sigma_doppler_hz = 0.1_r64
    real(r64) :: sigma_signal_strength_dbhz = 1.0_r64
    logical :: allow_non_gps = .true.
  end type rinex3_parse_options_t

  type, public :: rinex3_parse_result_t
    type(unified_observation_dataset_t) :: value
    type(operation_status_t) :: status
    integer(i32) :: line_number = 0_i32
    integer(i32) :: accepted_count = 0_i32
    integer(i32) :: unsupported_count = 0_i32
    logical :: has_value = .false.
  end type rinex3_parse_result_t

  public :: parse_rinex3_file

contains

  function parse_rinex3_file(path, options) result(result)
    character(len=*), intent(in) :: path
    type(rinex3_parse_options_t), intent(in) :: options
    type(rinex3_parse_result_t) :: result
    type(unified_observation_record_t), allocatable :: records(:)
    type(unified_observation_record_t) :: record
    character(len=maximum_line_length) :: line
    character(len=32) :: label
    character(len=3) :: obs_types(maximum_observation_types, maximum_systems)
    character(len=1) :: system_keys(maximum_systems), current_system
    character(len=64) :: marker_name, receiver_id
    character(len=16) :: version_text
    character(len=8) :: epoch_time_system
    integer(i32) :: obs_count(maximum_systems)
    integer :: unit, ios, line_number, allocation_status, system_index
    integer :: version_status, current_system_index
    integer :: year, month, day, hour, minute, flag, nsat
    integer :: epoch_index, satellite_index
    real(r64) :: second
    logical :: header_seen, end_header, parsed, epoch_parsed

    call clear_result(result)
    if (len_trim(path) == 0 .or. len_trim(options%reference_system) == 0 .or. &
        len_trim(options%reference_origin) == 0 .or. &
        len_trim(options%receiver_id) == 0) then
      call fail_result(result, status_invalid_argument, &
          "RINEX path, receiver id, reference system, and origin are required", 0_i32)
      return
    end if
    if (.not. positive_finite(options%sigma_pseudorange_m) .or. &
        .not. positive_finite(options%sigma_carrier_phase_m) .or. &
        .not. positive_finite(options%sigma_doppler_hz) .or. &
        .not. positive_finite(options%sigma_signal_strength_dbhz)) then
      call fail_result(result, status_invalid_argument, &
          "RINEX default sigmas must be finite and positive", 0_i32)
        return
    end if
    if (.not. ieee_is_finite(options%carrier_phase_sign) .or. &
        abs(abs(options%carrier_phase_sign) - 1.0_r64) > 1.0e-12_r64) then
      result%status%code = status_invalid_argument
      result%status%message = "RINEX carrier phase sign must be +1 or -1"
      return
    end if

    obs_types = ""
    obs_count = 0_i32
    system_keys = ""
    current_system = " "
    current_system_index = 0
    marker_name = ""
    receiver_id = trim(options%receiver_id)
    epoch_time_system = "UTC"
    header_seen = .false.
    end_header = .false.
    epoch_index = 0
    line_number = 0
    allocate(records(0), stat=allocation_status)
    if (allocation_status /= 0) then
      call fail_result(result, status_invalid_data, &
          "cannot allocate RINEX observation records", 0_i32)
      return
    end if
    open(newunit=unit, file=trim(path), status="old", action="read", &
        form="formatted", iostat=ios)
    if (ios /= 0) then
      call fail_result(result, status_missing_data, &
          "cannot open the RINEX observation file", 0_i32)
      return
    end if

    do while (.not. end_header)
      read(unit, "(a)", iostat=ios) line
      if (ios == iostat_end) then
        close(unit)
        call fail_result(result, status_invalid_data, &
            "RINEX file ended before END OF HEADER", int(line_number, i32))
        return
      end if
      line_number = line_number + 1
      if (ios /= 0) then
        close(unit)
        call fail_result(result, status_invalid_data, &
            "cannot read a complete RINEX header line", int(line_number, i32))
        return
      end if
      label = ""
      if (len(line) >= 80) label = adjustl(line(61:80))
      if (index(label, "RINEX VERSION / TYPE") == 1) then
        read(line(1:9), *, iostat=version_status) version_text
        if (version_status /= 0) then
          close(unit)
          call fail_result(result, status_invalid_data, &
              "RINEX version field is invalid", int(line_number, i32))
          return
        end if
        if (.not. read_version(version_text)) then
          close(unit)
          call fail_result(result, status_invalid_data, &
              "only RINEX 3 observation files are supported", int(line_number, i32))
          return
        end if
        if (len(line) >= 21 .and. trim(line(21:21)) /= "O") then
          close(unit)
          call fail_result(result, status_invalid_data, &
              "RINEX file is not an observation file", int(line_number, i32))
          return
        end if
        header_seen = .true.
      else if (index(label, "MARKER NAME") == 1) then
        marker_name = trim(line(1:60))
        if (len_trim(options%receiver_id) == 0 .and. len_trim(marker_name) > 0) &
            receiver_id = trim(marker_name)
      else if (index(label, "TIME OF FIRST OBS") == 1) then
        if (len_trim(line(49:51)) > 0) epoch_time_system = adjustl(line(49:51))
        if (.not. valid_rinex_time_system(epoch_time_system)) then
          close(unit)
          call fail_result(result, status_invalid_data, &
              "RINEX epoch time system is unsupported", int(line_number, i32))
          return
        end if
      else if (index(label, "SYS / # / OBS TYPES") == 1) then
        call parse_observation_type_header(line, current_system, &
            current_system_index, system_keys, obs_count, obs_types, parsed)
        if (.not. parsed) then
          close(unit)
          call fail_result(result, status_invalid_data, &
              "RINEX observation type header is invalid", int(line_number, i32))
          return
        end if
      else if (index(label, "END OF HEADER") == 1) then
        end_header = .true.
      end if
    end do
    if (.not. header_seen .or. len_trim(receiver_id) == 0 .or. &
        all(obs_count == 0_i32)) then
      close(unit)
      call fail_result(result, status_invalid_data, &
          "RINEX header lacks version, receiver, or observation types", &
          int(line_number, i32))
      return
    end if

    do
      read(unit, "(a)", iostat=ios) line
      if (ios == iostat_end) exit
      line_number = line_number + 1
      if (ios /= 0 .or. len_trim(line) == 0) cycle
      if (line(1:1) /= ">") then
        result%unsupported_count = result%unsupported_count + 1_i32
        cycle
      end if
      read(line(2:), *, iostat=ios) year, month, day, hour, minute, second, &
          flag, nsat
      if (ios /= 0 .or. nsat < 0) then
        close(unit)
        call fail_result(result, status_invalid_data, &
            "RINEX epoch record is invalid", int(line_number, i32))
        return
      end if
      epoch_index = epoch_index + 1
      epoch_parsed = .false.
      do satellite_index = 1, nsat
        read(unit, "(a)", iostat=ios) line
        if (ios == iostat_end .or. ios /= 0) then
          close(unit)
          call fail_result(result, status_invalid_data, &
              "RINEX epoch ended before all satellite records", &
              int(line_number, i32))
          return
        end if
        line_number = line_number + 1
        if (flag /= 0 .and. flag /= 1) then
          result%unsupported_count = result%unsupported_count + 1_i32
          cycle
        end if
        call parse_satellite_line(line, year, month, day, hour, minute, second, &
            epoch_index, line_number, receiver_id, epoch_time_system, options, &
            system_keys, &
            obs_count, obs_types, records, result%accepted_count, &
            result%unsupported_count, epoch_parsed, record, allocation_status)
        if (allocation_status /= 0) then
          close(unit)
          call fail_result(result, status_invalid_data, &
              "cannot grow RINEX observation records", int(line_number, i32))
          return
        end if
      end do
    end do
    close(unit)
    call shrink_observations(records, int(result%accepted_count), allocation_status)
    if (allocation_status /= 0) then
      call fail_result(result, status_invalid_data, &
          "cannot shrink RINEX observation workspace", int(line_number, i32))
      return
    end if
    if (.not. epoch_parsed .or. size(records) == 0) then
      call fail_result(result, status_invalid_data, &
          "RINEX file contains no supported populated observations", &
          int(line_number, i32))
      return
    end if
    result%value = build_unified_observation_dataset(records, options%producer)
    if (.not. result%value%has_value) then
      call fail_result(result, result%value%status%code, &
          "RINEX observations failed UOBS validation", int(line_number, i32))
      return
    end if
    result%status = result%value%status
    result%line_number = int(line_number, i32)
    result%has_value = .true.
  end function parse_rinex3_file

  subroutine parse_satellite_line(line, year, month, day, hour, minute, second, &
      epoch_index, line_number, receiver_id, epoch_time_system, options, &
      system_keys, obs_count, &
      obs_types, records, accepted_count, unsupported_count, epoch_parsed, &
      record, allocation_status)
    character(len=*), intent(in) :: line, receiver_id, epoch_time_system
    integer, intent(in) :: year, month, day, hour, minute, epoch_index, line_number
    real(r64), intent(in) :: second
    type(rinex3_parse_options_t), intent(in) :: options
    character(len=1), intent(in) :: system_keys(:)
    integer(i32), intent(in) :: obs_count(:)
    character(len=3), intent(in) :: obs_types(:,:)
    type(unified_observation_record_t), allocatable, intent(inout) :: records(:)
    integer(i32), intent(inout) :: accepted_count, unsupported_count
    logical, intent(inout) :: epoch_parsed
    type(unified_observation_record_t), intent(out) :: record
    integer, intent(out) :: allocation_status
    character(len=3) :: satellite_id, code
    character(len=1) :: system
    character(len=256) :: provenance
    type(observation_identity_t) :: identity
    type(time_conversion_result_t) :: utc, tai, tt
    type(operation_status_t) :: validation
    integer :: system_index, obs_index, start, ios, lli, snr
    real(r64) :: raw_value, frequency_hz, wavelength_m, value, sigma
    integer(i32) :: kind, quality_flags
    logical :: parsed

    allocation_status = 0
    record = unified_observation_record_t()
    satellite_id = adjustl(line(1:3))
    system = satellite_id(1:1)
    system_index = find_system(system_keys, system)
    if (system_index == 0 .or. (system /= "G" .and. .not. options%allow_non_gps) .or. &
        obs_count(system_index) <= 0) then
      unsupported_count = unsupported_count + 1_i32
      return
    end if
    utc = rinex_calendar_to_utc(year, month, day, hour, minute, second, &
        epoch_time_system)
    if (.not. utc%has_value) then
      unsupported_count = unsupported_count + 1_i32
      return
    end if
    tai = utc_to_tai(utc%epoch)
    if (.not. tai%has_value) then
      unsupported_count = unsupported_count + 1_i32
      return
    end if
    tt = tai_to_tt(tai%epoch)
    if (.not. tt%has_value) then
      unsupported_count = unsupported_count + 1_i32
      return
    end if
    do obs_index = 1, obs_count(system_index)
      code = obs_types(obs_index, system_index)
      start = 4 + (obs_index - 1) * 16
      if (start + 13 > len(line)) cycle
      read(line(start:start+13), *, iostat=ios) raw_value
      if (ios /= 0 .or. .not. ieee_is_finite(raw_value)) cycle
      lli = 0
      snr = 0
      if (start + 14 <= len(line)) read(line(start+14:start+14), *, iostat=ios) lli
      if (start + 15 <= len(line)) read(line(start+15:start+15), *, iostat=ios) snr
      if (lli < 0 .or. lli > 7) lli = 0
      if (snr < 0 .or. snr > 9) snr = 0
      call classify_observable(code, kind, sigma, options, parsed)
      if (.not. parsed) then
        unsupported_count = unsupported_count + 1_i32
        cycle
      end if
      frequency_hz = signal_frequency_hz(system, code(2:2))
      wavelength_m = 0.0_r64
      value = raw_value
      if (kind == observation_kind_gnss_carrier_phase) then
        if (frequency_hz <= 0.0_r64) then
          unsupported_count = unsupported_count + 1_i32
          cycle
        end if
        wavelength_m = speed_of_light_m_per_s / frequency_hz
        value = options%carrier_phase_sign * raw_value * wavelength_m
      end if
      identity = observation_identity_t()
      identity%record_id = "rinex-"//trim(integer_text(epoch_index))//"-"// &
          trim(satellite_id)//"-"//trim(code)
      identity%event_id = "rinex-epoch-"//trim(integer_text(epoch_index))
      identity%target_id = trim(satellite_id)
      identity%observer_primary = trim(receiver_id)
      identity%source_id = trim(code)
      identity%source_format = "RINEX-3"
      identity%source_record_id = trim(integer_text(line_number))
      write(provenance, '(a,i0,a,a,a,a,a,i0,a,i0)') &
          "RINEX epoch=", epoch_index, " sat=", trim(satellite_id), &
          " obs=", trim(code), " LLI=", lli, " SNR=", snr
      identity%provenance = trim(provenance)
      quality_flags = int(lli + 16 * snr, i32)
      record = make_gnss_observation(identity, utc%epoch, tt%epoch, kind, value, &
          sigma, frequency_hz, 0.0_r64, trim(system)//trim(code(2:2)), &
          options%reference_system, options%reference_origin, &
          "reception", quality_flags, "RINEX raw observable; carrier phase " // &
          "converted from cycles using broadcast signal frequency")
      record%source_time_system = trim(epoch_time_system)
      record%clock_conversion_model = "RINEX "//trim(epoch_time_system)// &
          " calendar to UTC/TT two-part epoch"
      validation = record%validate()
      record%valid = validation%code == status_ok
      if (record%valid) then
        call append_observation(records, record, int(accepted_count), allocation_status)
        if (allocation_status /= 0) return
        accepted_count = accepted_count + 1_i32
        epoch_parsed = .true.
      else
        unsupported_count = unsupported_count + 1_i32
      end if
    end do
  end subroutine parse_satellite_line

  subroutine classify_observable(code, kind, sigma, options, parsed)
    character(len=3), intent(in) :: code
    integer(i32), intent(out) :: kind
    real(r64), intent(out) :: sigma
    type(rinex3_parse_options_t), intent(in) :: options
    logical, intent(out) :: parsed

    kind = 0_i32
    sigma = 0.0_r64
    parsed = .true.
    select case (code(1:1))
    case ("C", "P")
      kind = observation_kind_gnss_pseudorange
      sigma = options%sigma_pseudorange_m
    case ("L")
      kind = observation_kind_gnss_carrier_phase
      sigma = options%sigma_carrier_phase_m
    case ("D")
      kind = observation_kind_gnss_doppler
      sigma = options%sigma_doppler_hz
    case ("S")
      kind = observation_kind_gnss_signal_strength
      sigma = options%sigma_signal_strength_dbhz
    case default
      parsed = .false.
    end select
  end subroutine classify_observable

  function rinex_calendar_to_utc(year, month, day, hour, minute, second, &
      time_system) result(result)
    integer, intent(in) :: year, month, day, hour, minute
    real(r64), intent(in) :: second
    character(len=*), intent(in) :: time_system
    type(time_conversion_result_t) :: result
    type(time_conversion_result_t) :: calendar, tai
    real(r64) :: tai_offset_s

    calendar = utc_from_calendar(int(year, i32), int(month, i32), int(day, i32), &
        int(hour, i32), int(minute, i32), second)
    if (.not. calendar%has_value) then
      result = calendar
      return
    end if
    if (trim(time_system) == "UTC" .or. len_trim(time_system) == 0) then
      result = calendar
      return
    end if
    tai_offset_s = continuous_time_to_tai_offset(trim(time_system))
    if (tai_offset_s <= 0.0_r64) then
      result%status%code = status_invalid_argument
      result%status%message = "unsupported RINEX epoch time system"
      return
    end if
    tai%epoch = make_epoch(calendar%epoch%jd%part1, &
        calendar%epoch%jd%part2 + tai_offset_s / 86400.0_r64, time_scale_tai)
    tai%status%code = status_ok
    tai%status%message = "RINEX continuous time converted to TAI"
    tai%has_value = .true.
    result = tai_to_utc(tai%epoch)
  end function rinex_calendar_to_utc

  pure real(r64) function continuous_time_to_tai_offset(time_system) result(offset)
    character(len=*), intent(in) :: time_system

    select case (trim(time_system))
    case ("GPS", "GAL", "QZS")
      offset = 19.0_r64
    case ("BDT")
      offset = 5.0_r64
    case default
      offset = 0.0_r64
    end select
  end function continuous_time_to_tai_offset

  pure logical function valid_rinex_time_system(time_system)
    character(len=*), intent(in) :: time_system

    valid_rinex_time_system = trim(time_system) == "UTC" .or. &
        continuous_time_to_tai_offset(time_system) > 0.0_r64
  end function valid_rinex_time_system

  pure real(r64) function signal_frequency_hz(system, band) result(frequency)
    character(len=1), intent(in) :: system
    character(len=1), intent(in) :: band

    frequency = 0.0_r64
    select case (system)
    case ("G", "J", "Q")
      select case (band)
      case ("1"); frequency = 1575.42e6_r64
      case ("2"); frequency = 1227.60e6_r64
      case ("5"); frequency = 1176.45e6_r64
      case ("6"); frequency = 1278.75e6_r64
      case ("7"); frequency = 1207.14e6_r64
      case ("8"); frequency = 1176.45e6_r64
      end select
    case ("E")
      select case (band)
      case ("1"); frequency = 1575.42e6_r64
      case ("5"); frequency = 1176.45e6_r64
      case ("6"); frequency = 1278.75e6_r64
      case ("7"); frequency = 1207.14e6_r64
      case ("8"); frequency = 1191.795e6_r64
      end select
    case ("C")
      select case (band)
      case ("1"); frequency = 1575.42e6_r64
      case ("2"); frequency = 1561.098e6_r64
      case ("5"); frequency = 1176.45e6_r64
      case ("6"); frequency = 1268.52e6_r64
      case ("7"); frequency = 1207.14e6_r64
      case ("8"); frequency = 1191.795e6_r64
      end select
    end select
  end function signal_frequency_hz

  subroutine parse_observation_type_header(line, current_system, current_index, &
      system_keys, obs_count, obs_types, parsed)
    character(len=*), intent(in) :: line
    character(len=1), intent(inout) :: current_system
    integer, intent(inout) :: current_index
    character(len=1), intent(inout) :: system_keys(:)
    integer(i32), intent(inout) :: obs_count(:)
    character(len=3), intent(inout) :: obs_types(:,:)
    logical, intent(out) :: parsed
    character(len=3) :: code
    integer :: ios, declared_count, index, start, last

    parsed = .false.
    if (line(1:1) /= " ") then
      current_system = line(1:1)
      current_index = find_system(system_keys, current_system)
      if (current_index == 0) then
        current_index = first_empty_system(system_keys)
        if (current_index == 0) return
        system_keys(current_index) = current_system
        obs_count(current_index) = 0_i32
      end if
      read(line(4:6), *, iostat=ios) declared_count
      if (ios /= 0 .or. declared_count < 1 .or. &
          declared_count > maximum_observation_types) return
      obs_count(current_index) = 0_i32
    else if (current_index == 0) then
      return
    end if
    index = int(obs_count(current_index))
    start = 8
    last = min(len(line), 60)
    do while (start + 2 <= last .and. index < maximum_observation_types)
      code = adjustl(line(start:start+2))
      if (len_trim(code) > 0) then
        index = index + 1
        obs_types(index, current_index) = code
      end if
      start = start + 4
    end do
    if (index > 0) then
      obs_count(current_index) = int(index, i32)
      parsed = .true.
    end if
  end subroutine parse_observation_type_header

  pure integer function find_system(system_keys, system) result(index)
    character(len=1), intent(in) :: system_keys(:), system
    integer :: i

    index = 0
    do i = 1, size(system_keys)
      if (system_keys(i) == system) then
        index = i
        return
      end if
    end do
  end function find_system

  pure integer function first_empty_system(system_keys) result(index)
    character(len=1), intent(in) :: system_keys(:)
    integer :: i

    index = 0
    do i = 1, size(system_keys)
      if (system_keys(i) == "") then
        index = i
        return
      end if
    end do
  end function first_empty_system

  pure logical function read_version(text)
    character(len=*), intent(in) :: text
    real(r64) :: version
    integer :: ios

    read(text, *, iostat=ios) version
    read_version = ios == 0 .and. version >= 3.0_r64 .and. version < 4.0_r64
  end function read_version

  pure logical function positive_finite(value)
    real(r64), intent(in) :: value
    positive_finite = ieee_is_finite(value) .and. value > 0.0_r64
  end function positive_finite

  subroutine append_observation(records, value, used_count, allocation_status)
    type(unified_observation_record_t), allocatable, intent(inout) :: records(:)
    type(unified_observation_record_t), intent(in) :: value
    integer, intent(in) :: used_count
    integer, intent(out) :: allocation_status
    type(unified_observation_record_t), allocatable :: grown(:)
    integer :: capacity

    allocation_status = 0
    if (allocated(records) .and. used_count < size(records)) then
      records(used_count + 1) = value
      return
    end if
    capacity = 256
    if (allocated(records)) capacity = max(capacity, 2 * size(records))
    allocate(grown(capacity), stat=allocation_status)
    if (allocation_status /= 0) return
    if (used_count > 0 .and. allocated(records)) grown(1:used_count) = records(1:used_count)
    grown(used_count + 1) = value
    call move_alloc(grown, records)
  end subroutine append_observation

  subroutine shrink_observations(records, used_count, allocation_status)
    type(unified_observation_record_t), allocatable, intent(inout) :: records(:)
    integer, intent(in) :: used_count
    integer, intent(out) :: allocation_status
    type(unified_observation_record_t), allocatable :: exact(:)
    allocation_status = 0
    if (.not. allocated(records)) then
      allocate(records(0), stat=allocation_status)
      return
    end if
    allocate(exact(used_count), stat=allocation_status)
    if (allocation_status /= 0) return
    if (used_count > 0) exact = records(1:used_count)
    call move_alloc(exact, records)
  end subroutine shrink_observations

  pure function integer_text(value) result(text)
    integer, intent(in) :: value
    character(len=32) :: text

    write(text, '(i0)') value
  end function integer_text

  subroutine clear_result(result)
    type(rinex3_parse_result_t), intent(out) :: result

    result%status%code = status_missing_data
    result%status%message = "not parsed"
    result%line_number = 0_i32
    result%accepted_count = 0_i32
    result%unsupported_count = 0_i32
    result%has_value = .false.
  end subroutine clear_result

  subroutine fail_result(result, code, message, line_number)
    type(rinex3_parse_result_t), intent(inout) :: result
    integer(i32), intent(in) :: code, line_number
    character(len=*), intent(in) :: message

    result%status%code = code
    result%status%message = message
    result%line_number = line_number
    result%has_value = .false.
  end subroutine fail_result

end module apsis_gnss_rinex_parser
