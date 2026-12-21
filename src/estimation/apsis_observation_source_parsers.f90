module apsis_observation_source_parsers
  !! Strict observation source adapter for ILRS CRD normal points & full-rate.
  !!
  !! The adapters own source syntax and provenance.  They emit only the
  !! unified observation boundary; no source-format assumptions are made by
  !! the estimator.  All absolute epochs remain epoch_t two-part values.
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use, intrinsic :: iso_fortran_env, only: iostat_end
  use apsis_kinds, only: i32, r64
  use apsis_observation_exchange, only: &
      build_unified_observation_dataset, &
      observation_epoch_role_midpoint, observation_epoch_role_normal_point, &
      observation_epoch_role_reception, observation_epoch_role_transmission, &
      observation_family_laser_ranging, &
      observation_kind_range, &
      observation_path_two_way, observation_identity_t, &
      unified_observation_dataset_t, unified_observation_record_t
  use apsis_status, only: operation_status_t, status_invalid_argument, &
      status_invalid_data, status_missing_data, status_ok
  use apsis_time_service, only: tai_to_tt, time_conversion_result_t, &
      utc_from_calendar, utc_to_tai
  use apsis_time_types, only: epoch_t
  implicit none
  private

  real(r64), parameter :: speed_of_light_m_per_s = 299792458.0_r64
  real(r64), parameter :: seconds_per_day = 86400.0_r64
  real(r64), parameter, public :: crd_default_session_boundary_tolerance_s = 60.0_r64
  integer, parameter :: maximum_fields = 64
  integer, parameter :: maximum_field_length = 128

  type, public :: crd_parse_options_t
    character(len=32) :: reference_system = ""
    character(len=64) :: reference_origin = ""
    character(len=128) :: producer = "NG CRD adapter"
    real(r64) :: default_sigma_m = 0.0_r64
    ! The EDC CRD 2.0 validator allows record-11 epochs within +/- 1 minute
    ! of H4 endpoints as a warning. Keep that source-level tolerance explicit.
    real(r64) :: session_boundary_tolerance_s = crd_default_session_boundary_tolerance_s
  end type crd_parse_options_t

  type, public :: crd_normal_point_metadata_t
    integer :: calendar_year = 0, calendar_month = 0, calendar_day = 0, session_number = 0
    real(r64) :: seconds_of_day = 0.0_r64, session_seconds = 0.0_r64
    ! Signed seconds from the declared H4 interval: negative before start,
    ! positive after end, and zero inside. Nonzero values are accepted only
    ! within the configured CRD session-boundary tolerance.
    real(r64) :: session_boundary_offset_s = 0.0_r64
    logical :: has_meteorology = .false., crosses_midnight = .false., session_end_known = .true.
    logical :: sigma_from_default = .false.
    logical :: station_delay_correction_applied_by_adapter = .false.
    logical :: center_of_mass_correction_applied_by_adapter = .false.
    real(r64) :: pressure_mbar = 0.0_r64, temperature_kelvin = 0.0_r64, humidity_percent = 0.0_r64
    real(r64) :: station_system_delay_ps = 0.0_r64, station_calibration_rms_ps = 0.0_r64
    real(r64) :: center_of_mass_correction_m = 0.0_r64
    character(len=64) :: station_id = ""
    character(len=64) :: target_id = ""
    character(len=64) :: station_name = ""
    character(len=32) :: station_pad = ""
    character(len=32) :: station_system = ""
    character(len=32) :: station_occupancy = ""
    character(len=64) :: station_network = ""
    character(len=64) :: target_name = ""
    character(len=32) :: target_ilrs_id = ""
    character(len=32) :: target_sic = ""
    character(len=32) :: target_norad = ""
    character(len=32) :: target_spacecraft_scale = ""
    character(len=32) :: target_class = ""
    character(len=64) :: target_location = ""
    character(len=32) :: system_configuration = ""
    character(len=512) :: source_line = ""
    integer(i32) :: line_number = 0_i32
    integer(i32) :: data_type = 0_i32
    integer(i32) :: epoch_event = -1_i32
    integer(i32) :: range_type = -1_i32
    integer(i32) :: number_of_ranges = 0_i32
    real(r64) :: wavelength_nm = 0.0_r64
    real(r64) :: normal_point_window_s = 0.0_r64
    real(r64) :: bin_rms_ps = 0.0_r64
    integer(i32) :: troposphere_flag = 0_i32
    integer(i32) :: data_release = 0_i32
    integer(i32) :: amplitude_flag = 0_i32
    integer(i32) :: center_of_mass_flag = 0_i32
    integer(i32) :: station_delay_flag = 0_i32
    integer(i32) :: station_calibration_span = -1_i32
    integer(i32) :: spacecraft_delay_flag = 0_i32
    integer(i32) :: data_quality = 0_i32
  end type crd_normal_point_metadata_t

  type, public :: crd_parse_result_t
    type(unified_observation_dataset_t) :: value
    type(crd_normal_point_metadata_t), allocatable :: metadata(:)
    type(operation_status_t) :: status
    integer(i32) :: line_number = 0_i32
    integer(i32) :: accepted_count = 0_i32
    integer(i32) :: unsupported_count = 0_i32
    integer(i32) :: session_boundary_warning_count = 0_i32
    logical :: has_value = .false.
  end type crd_parse_result_t

  public :: parse_crd_file

contains

  function parse_crd_file(path, options) result(result)
    character(len=*), intent(in) :: path
    type(crd_parse_options_t), intent(in) :: options
    type(crd_parse_result_t) :: result
    type(unified_observation_record_t), allocatable :: records(:)
    type(crd_normal_point_metadata_t), allocatable :: metadata(:)
    type(unified_observation_record_t) :: record
    type(crd_normal_point_metadata_t) :: item
    character(len=512) :: line
    character(len=maximum_field_length) :: fields(maximum_fields)
    character(len=64) :: station, system_configuration
    character(len=32), allocatable :: c0_ids(:)
    real(r64), allocatable :: c0_wavelengths(:)
    character(len=32) :: station_code, station_number, occupancy, scale_code
    character(len=64) :: station_network
    character(len=64) :: target_ilrs_id, target_name, target_sic, target_norad
    character(len=32) :: target_spacecraft_scale, target_class
    character(len=64) :: target_location
    integer :: unit, ios, line_number, field_count, allocation_status
    integer :: data_type, year, month, day, hour, minute, station_scale
    integer :: end_year, end_month, end_day, end_hour, end_minute
    integer :: epoch_event, range_type
    integer :: number_of_ranges, troposphere_flag, com_flag
    integer :: station_delay_flag, spacecraft_delay_flag, data_release
    integer :: amplitude_flag, data_quality
    integer :: calibration_data_type, calibration_type, calibration_span
    integer :: h1_seen, h2_seen, h3_seen, h4_seen, current_session
    real(r64) :: second, end_second, seconds_of_day, tof
    real(r64) :: window_s, bin_rms_ps, wavelength_nm
    real(r64) :: effective_tof, calibration_seconds_of_day, station_system_delay_ps
    real(r64) :: station_calibration_rms_ps, range_supplement_seconds
    real(r64) :: range_supplement_correction_m, com_correction_m
    real(r64) :: session_start_seconds, session_end_seconds
    real(r64) :: session_offset_s
    real(r64) :: h1_version_number
    integer :: c0_count
    logical :: session_crosses_midnight, parsed, ok, bin_rms_missing
    logical :: h1_version_ok, h2_scale_ok, session_end_known, session_open
    logical :: station_calibration_available, station_delay_corrected
    logical :: range_supplement_available
    logical :: com_correction_from_supplement
    character(len=64) :: calibration_configuration, range_supplement_configuration
    character(len=256) :: record_failure_message

    call clear_crd_result(result)
    if (.not. valid_crd_options(options)) then
      call fail_crd(result, status_invalid_argument, &
          "CRD options require reference system, origin, and positive default sigma or source bin RMS", 0_i32)
      return
    end if
    if (len_trim(path) == 0) then
      call fail_crd(result, status_invalid_argument, "CRD path is blank", 0_i32)
      return
    end if
    allocate(records(0), metadata(0), stat=allocation_status)
    if (allocation_status /= 0) then
      call fail_crd(result, status_invalid_data, "CRD result allocation failed", 0_i32)
      return
    end if
    open(newunit=unit, file=trim(path), status="old", action="read", &
        form="formatted", iostat=ios)
    if (ios /= 0) then
      call fail_crd(result, status_missing_data, "cannot open CRD input", 0_i32)
      return
    end if

    station = ""
    system_configuration = ""
    session_start_seconds = 0.0_r64
    session_end_seconds = 0.0_r64
    session_crosses_midnight = .false.
    wavelength_nm = 0.0_r64
    station_calibration_available = .false.
    station_system_delay_ps = 0.0_r64
    station_calibration_rms_ps = 0.0_r64
    calibration_seconds_of_day = 0.0_r64
    calibration_configuration = ""
    calibration_data_type = -1
    calibration_type = 0
    calibration_span = 0
    range_supplement_available = .false.
    range_supplement_seconds = 0.0_r64
    range_supplement_correction_m = 0.0_r64
    range_supplement_configuration = ""
    com_correction_m = 0.0_r64
    h1_seen = 0
    h2_seen = 0
    h3_seen = 0
    h4_seen = 0
    current_session = 0
    session_open = .false.
    allocate(c0_ids(0), c0_wavelengths(0), stat=allocation_status)
    if (allocation_status /= 0) then
      close(unit)
      call fail_crd(result, status_invalid_data, &
          "CRD configuration allocation failed", 0_i32)
      return
    end if
    c0_count = 0
    station_network = ""
    target_name = ""
    target_ilrs_id = ""
    target_sic = ""
    target_norad = ""
    target_spacecraft_scale = ""
    target_class = ""
    target_location = ""
    line_number = 0
    do
      read(unit, "(a)", iostat=ios) line
      if (ios == iostat_end) exit
      line_number = line_number + 1
      result%line_number = int(line_number, i32)
      if (ios /= 0) then
        close(unit)
        call fail_crd(result, status_invalid_data, "cannot read CRD line", &
            int(line_number, i32))
        return
      end if
      if (len_trim(line) < 2) cycle
      call split_fields(line, fields, field_count, parsed)
      if (.not. parsed .or. field_count == 0) then
        close(unit)
        call fail_crd(result, status_invalid_data, &
            "CRD line has too many or oversized fields", int(line_number, i32))
        return
      end if
      select case (to_upper(fields(1)))
      case ("H1")
        session_open=.false.
        h2_seen=0; h3_seen=0; c0_count=0
        if (field_count < 3) then
          close(unit)
          call fail_crd(result, status_invalid_data, "CRD H1 is incomplete", &
              int(line_number, i32))
          return
        end if
        call parse_real(fields(3), h1_version_number, ok)
        h1_version_ok = trim(to_upper(fields(2))) == "CRD" .and. ok .and. &
            h1_version_number >= 1.0_r64 .and. h1_version_number < 3.0_r64
        if (.not. h1_version_ok) then
          close(unit)
          call fail_crd(result, status_invalid_data, &
              "unsupported CRD major version; only versions 1 and 2 are accepted", &
              int(line_number, i32))
          return
        end if
        h1_seen = h1_seen + 1
      case ("H2")
        if (field_count < 6) then
          close(unit)
          call fail_crd(result, status_invalid_data, "CRD H2 is incomplete", &
              int(line_number, i32))
          return
        end if
        station = trim(fields(2))
        station_code = trim(fields(3))
        station_number = trim(fields(4))
        occupancy = trim(fields(5))
        scale_code = trim(fields(6))
        station_network = ""
        if (field_count >= 7) station_network = trim(fields(7))
        call parse_integer(scale_code, station_scale, ok)
        h2_scale_ok = ok .and. (station_scale==3 .or. station_scale==4 .or. station_scale==7)
        if (.not. h2_scale_ok) then
          close(unit)
          call fail_crd(result, status_invalid_data, &
              "unsupported CRD epoch time scale; source is not UTC-coded", &
              int(line_number, i32))
          return
        end if
        h2_seen = h2_seen + 1
      case ("H3")
        if (field_count < 3) then
          close(unit)
          call fail_crd(result, status_invalid_data, "CRD H3 is incomplete", &
              int(line_number, i32))
          return
        end if
        target_name = trim(fields(2))
        if (field_count >= 3) target_ilrs_id = trim(fields(3))
        if (field_count >= 4) target_sic = trim(fields(4))
        if (field_count >= 5) target_norad = trim(fields(5))
        if (field_count >= 6) target_spacecraft_scale = trim(fields(6))
        if (field_count >= 7) target_class = trim(fields(7))
        if (field_count >= 8) target_location = trim(fields(8))
        h3_seen = h3_seen + 1
      case ("H4")
        if (h1_seen==0 .or. h2_seen==0 .or. h3_seen==0) then
          close(unit)
          call fail_crd(result,status_invalid_data,'CRD H4 lacks station or target header',int(line_number,i32))
          return
        end if
        if (field_count < 22) then
          close(unit)
          call fail_crd(result, status_invalid_data, "CRD H4 is incomplete", &
              int(line_number, i32))
          return
        end if
        parsed = .true.
        call parse_integer(fields(2), data_type, ok); parsed = parsed .and. ok
        call parse_integer(fields(3), year, ok); parsed = parsed .and. ok
        call parse_integer(fields(4), month, ok); parsed = parsed .and. ok
        call parse_integer(fields(5), day, ok); parsed = parsed .and. ok
        call parse_integer(fields(6), hour, ok); parsed = parsed .and. ok
        call parse_integer(fields(7), minute, ok); parsed = parsed .and. ok
        call parse_real(fields(8), second, ok); parsed = parsed .and. ok
        call parse_integer(fields(9), end_year, ok); parsed = parsed .and. ok
        call parse_integer(fields(10), end_month, ok); parsed = parsed .and. ok
        call parse_integer(fields(11), end_day, ok); parsed = parsed .and. ok
        call parse_integer(fields(12), end_hour, ok); parsed = parsed .and. ok
        call parse_integer(fields(13), end_minute, ok); parsed = parsed .and. ok
        call parse_real(fields(14), end_second, ok); parsed = parsed .and. ok
        call parse_integer(fields(15), data_release, ok); parsed = parsed .and. ok
        call parse_integer(fields(16), troposphere_flag, ok); parsed = parsed .and. ok
        call parse_integer(fields(17), com_flag, ok); parsed = parsed .and. ok
        call parse_integer(fields(18), amplitude_flag, ok); parsed = parsed .and. ok
        call parse_integer(fields(19), station_delay_flag, ok); parsed = parsed .and. ok
        call parse_integer(fields(20), spacecraft_delay_flag, ok); parsed = parsed .and. ok
        call parse_integer(fields(21), range_type, ok); parsed = parsed .and. ok
        call parse_integer(fields(22), data_quality, ok); parsed = parsed .and. ok
        if (.not. parsed) then
          close(unit)
          call fail_crd(result, status_invalid_data, "invalid CRD H4 numeric field", &
              int(line_number, i32))
          return
        end if
        if (data_type /= 1) then
          close(unit)
          call fail_crd(result, status_invalid_data, &
              "unsupported CRD data_type; only data_type=1 is accepted", &
              int(line_number, i32))
          return
        end if
        if (range_type /= 2) then
          close(unit)
          call fail_crd(result, status_invalid_data, &
              "unsupported CRD range_type; only two-way range_type=2 is accepted", &
              int(line_number, i32))
          return
        end if
        session_start_seconds = real(hour * 3600 + minute * 60, r64) + second
        session_end_seconds = real(end_hour * 3600 + end_minute * 60, r64) + &
            end_second
        session_crosses_midnight = calendar_after(year, month, day, end_year, &
            end_month, end_day) .or. end_second >= seconds_per_day
        session_end_known = .not. (end_year==-1 .and. end_month==-1 .and. end_day==-1 .and. &
          end_hour==-1 .and. end_minute==-1 .and. end_second==-1.0_r64)
        if (.not. session_end_known) then
          ! V1 -1 means unavailable, not a negative calendar epoch. Accept
          ! only unambiguous same-day records; do not invent a next-day date.
          session_end_seconds=seconds_per_day
          session_crosses_midnight=.false.
        end if
        current_session = current_session + 1
        session_open=.true.
        station_calibration_available = .false.
        station_system_delay_ps = 0.0_r64
        station_calibration_rms_ps = 0.0_r64
        calibration_seconds_of_day = 0.0_r64
        calibration_configuration = ""
        calibration_data_type = -1
        calibration_type = 0
        calibration_span = 0
        range_supplement_available = .false.
        range_supplement_seconds = 0.0_r64
        range_supplement_correction_m = 0.0_r64
        range_supplement_configuration = ""
        com_correction_m = 0.0_r64
        h4_seen = h4_seen + 1
      case ("C0")
        if (field_count < 4) cycle
        call parse_real(fields(3), wavelength_nm, parsed)
        if (.not. parsed .or. wavelength_nm <= 0.0_r64) cycle
        call append_c0_configuration(c0_ids, c0_wavelengths, c0_count, &
            trim(fields(4)), wavelength_nm, allocation_status)
        if (allocation_status /= 0) then
          close(unit)
          call fail_crd(result, status_invalid_data, &
              "CRD configuration allocation failed", int(line_number, i32))
          return
        end if
      case ("11")
        if (h1_seen == 0 .or. h2_seen == 0 .or. h3_seen == 0 .or. &
            h4_seen == 0 .or. current_session == 0 .or. .not. session_open) then
          close(unit)
          call fail_crd(result, status_invalid_data, &
              "CRD record 11 appears outside a complete session", &
              int(line_number, i32))
          return
        end if
        if (field_count < 8) then
          close(unit)
          call fail_crd(result, status_invalid_data, "CRD record 11 is incomplete", &
              int(line_number, i32))
          return
        end if
        parsed = .true.
        call parse_real(fields(2), seconds_of_day, ok); parsed = parsed .and. ok
        call parse_real(fields(3), tof, ok); parsed = parsed .and. ok
        system_configuration = trim(fields(4))
        call parse_integer(fields(5), epoch_event, ok); parsed = parsed .and. ok
        call parse_real(fields(6), window_s, ok); parsed = parsed .and. ok
        call parse_integer(fields(7), number_of_ranges, ok); parsed = parsed .and. ok
        bin_rms_missing = trim(to_upper(fields(8))) == "NA"
        if (bin_rms_missing) then
          bin_rms_ps = 0.0_r64
          ok = .true.
        else
          call parse_real(fields(8), bin_rms_ps, ok)
          if (ok .and. bin_rms_ps == -1.0_r64) bin_rms_missing=.true.
        end if
        parsed = parsed .and. ok
        if (.not. parsed .or. .not. ieee_is_finite(seconds_of_day) .or. &
            .not. ieee_is_finite(tof) .or. seconds_of_day < 0.0_r64 .or. &
            seconds_of_day > seconds_per_day .or. tof <= 0.0_r64 .or. &
            window_s <= 0.0_r64 .or. number_of_ranges <= 0 .or. &
            (bin_rms_ps < 0.0_r64 .and. .not. bin_rms_missing) .or. epoch_event < 0 .or. epoch_event > 2 .or. &
            (bin_rms_missing .and. options%default_sigma_m <= 0.0_r64)) then
          close(unit)
          call fail_crd(result, status_invalid_data, &
              "invalid CRD record 11 fields or epoch_event", &
              int(line_number, i32))
          return
        end if
        call lookup_configuration_wavelength(system_configuration, c0_ids, &
            c0_wavelengths, c0_count, wavelength_nm, parsed)
        if (.not. parsed) then
          close(unit)
          call fail_crd(result, status_invalid_data, &
              "CRD record 11 system configuration is absent from C0", &
              int(line_number, i32))
          return
        end if
        session_offset_s = crd_session_boundary_offset(seconds_of_day, session_start_seconds, &
            session_end_seconds, session_crosses_midnight)
        if (abs(session_offset_s) > options%session_boundary_tolerance_s) then
          close(unit)
          call fail_crd(result, status_invalid_data, &
              "CRD record 11 epoch is outside its H4 session", &
              int(line_number, i32))
          return
        end if
        effective_tof = tof
        station_delay_corrected = station_delay_flag == 1
        if (station_delay_flag == 0 .and. station_calibration_available .and. &
            calibration_data_type == 0 .and. calibration_type >= 1 .and. &
            (h1_version_number < 2.0_r64 .or. &
                (calibration_span >= 0 .and. calibration_span <= 4)) .and. &
            trim(calibration_configuration) == trim(system_configuration)) then
          effective_tof = tof - station_system_delay_ps * 1.0e-12_r64
          if (effective_tof > 0.0_r64 .and. ieee_is_finite(effective_tof)) &
            station_delay_corrected = .true.
        end if
        com_correction_m = 0.0_r64
        com_correction_from_supplement = .false.
        if (com_flag == 0 .and. range_supplement_available .and. &
            trim(range_supplement_configuration) == trim(system_configuration) .and. &
            abs(range_supplement_seconds - seconds_of_day) <= 1.0e-6_r64) then
          com_correction_m = range_supplement_correction_m
          if (ieee_is_finite(com_correction_m)) then
            com_correction_from_supplement = .true.
          end if
        end if
        call make_crd_record(record, item, station, station_number, station_code, &
            occupancy, station_network, target_name, target_ilrs_id, target_sic, &
            target_norad, target_spacecraft_scale, target_class, target_location, &
            current_session, line, line_number, &
            year, month, day, session_start_seconds, session_crosses_midnight, &
            seconds_of_day, effective_tof, system_configuration, epoch_event, window_s, &
            number_of_ranges, &
            bin_rms_ps, wavelength_nm, troposphere_flag, data_release, &
            amplitude_flag, com_flag, &
            station_delay_flag, station_delay_corrected, station_system_delay_ps, &
            station_calibration_rms_ps, com_correction_m, &
            com_correction_from_supplement, &
            spacecraft_delay_flag, data_quality, options, parsed, &
            record_failure_message)
        if (.not. parsed) then
          close(unit)
          call fail_crd(result, status_invalid_data, &
              "CRD record 11 conversion failed: " // trim(record_failure_message), &
              int(line_number, i32))
          return
        end if
        item%session_boundary_offset_s = session_offset_s
        item%session_end_known=session_end_known
        if (station_delay_flag == 0 .and. station_delay_corrected .and. &
            h1_version_number >= 2.0_r64) &
          item%station_calibration_span = int(calibration_span, i32)
        if (h1_version_number < 2.0_r64) record%identity%source_format = 'ILRS-CRD-1'
        call append_record(records, record, allocation_status)
        if (allocation_status /= 0) then
          close(unit)
          call fail_crd(result, status_invalid_data, "CRD record allocation failed", &
              int(line_number, i32))
          return
        end if
        call append_crd_metadata(metadata, item, allocation_status)
        if (allocation_status /= 0) then
          close(unit)
          call fail_crd(result, status_invalid_data, "CRD metadata allocation failed", &
              int(line_number, i32))
          return
        end if
        if (com_correction_from_supplement) range_supplement_available = .false.
        result%accepted_count = result%accepted_count + 1_i32
        if (session_offset_s /= 0.0_r64) &
          result%session_boundary_warning_count = result%session_boundary_warning_count + 1_i32
      case ("12")
        ! A range supplement may precede or immediately follow its range record.
        ! The H4 flag remains source provenance; this field only records work
        ! actually performed by this adapter.
        range_supplement_available = .false.
        if (field_count < 5) cycle
        call parse_real(fields(2), range_supplement_seconds, ok)
        if (.not. ok .or. .not. ieee_is_finite(range_supplement_seconds)) cycle
        range_supplement_configuration = trim(fields(3))
        if (trim(to_upper(fields(5))) == "NA") cycle
        call parse_real(fields(5), range_supplement_correction_m, ok)
        if (.not. ok .or. .not. ieee_is_finite(range_supplement_correction_m)) cycle
        range_supplement_available = .true.
        if (com_flag == 0 .and. size(records) > 0 .and. size(metadata) > 0) then
          if (metadata(size(metadata))%session_number == current_session .and. &
              metadata(size(metadata))%center_of_mass_flag == 0 .and. &
              trim(metadata(size(metadata))%system_configuration) == &
                  trim(range_supplement_configuration) .and. &
              abs(metadata(size(metadata))%session_seconds - range_supplement_seconds) <= &
                  1.0e-6_r64) then
            records(size(records))%value = records(size(records))%value + range_supplement_correction_m
            metadata(size(metadata))%center_of_mass_correction_m = range_supplement_correction_m
            metadata(size(metadata))%center_of_mass_correction_applied_by_adapter = .true.
            range_supplement_available = .false.
          end if
        end if
      case ("40")
        ! For two-way normal-point ranging, CRD type-0 station delay is in
        ! two-way picoseconds and is subtracted from the raw time of flight.
        station_calibration_available = .false.
        if (h1_version_number < 2.0_r64) then
          ! CRD 1.x has exactly 16 fields; calibration span was introduced
          ! in CRD 2.0, so do not require or infer it for a v1 record.
          if (field_count /= 16) cycle
        else
          if (field_count < 17) cycle
        end if
        call parse_real(fields(2), calibration_seconds_of_day, ok)
        if (.not. ok .or. .not. ieee_is_finite(calibration_seconds_of_day)) cycle
        call parse_integer(fields(3), calibration_data_type, ok)
        if (.not. ok) cycle
        calibration_configuration = trim(fields(4))
        call parse_real(fields(8), station_system_delay_ps, ok)
        if (.not. ok .or. .not. ieee_is_finite(station_system_delay_ps)) cycle
        call parse_real(fields(10), station_calibration_rms_ps, ok)
        if (.not. ok .or. .not. ieee_is_finite(station_calibration_rms_ps) .or. &
            station_calibration_rms_ps < 0.0_r64) cycle
        call parse_integer(fields(14), calibration_type, ok)
        if (.not. ok) cycle
        if (h1_version_number >= 2.0_r64) then
          call parse_integer(fields(17), calibration_span, ok)
          if (.not. ok) cycle
        else
          calibration_span = 0
        end if
        station_calibration_available = calibration_data_type == 0 .and. &
            abs(station_system_delay_ps) <= 1.0e6_r64 .and. &
            calibration_type >= 1 .and. calibration_type <= 5
        if (h1_version_number >= 2.0_r64) then
          station_calibration_available = station_calibration_available .and. &
              calibration_span >= 0 .and. calibration_span <= 4
        end if
      case ("H8", "H9")
        session_open=.false.
        station_calibration_available = .false.
        range_supplement_available = .false.
      case ("20", "30", "41", "42", "50", "60", "C1", "C2", "C3", "C4")
        cycle
      case default
        result%unsupported_count = result%unsupported_count + 1_i32
      end select
    end do
    close(unit)
    if (h1_seen == 0 .or. h2_seen == 0 .or. h3_seen == 0 .or. &
        h4_seen == 0 .or. result%accepted_count == 0_i32) then
      call fail_crd(result, status_invalid_data, &
          "CRD contains no supported data_type=1 record 11 observations", &
          int(line_number, i32))
      return
    end if
    call attach_crd_meteorology(path, metadata, line_number, parsed)
    if (.not. parsed) then
      call fail_crd(result, status_invalid_data, 'invalid CRD meteorology record', int(line_number, i32))
      return
    end if
    result%value = build_unified_observation_dataset(records, options%producer)
    if (.not. result%value%has_value) then
      call fail_crd(result, result%value%status%code, &
          "CRD observations failed UOBS validation", int(line_number, i32))
      return
    end if
    call move_alloc(metadata, result%metadata)
    result%status = result%value%status
    result%has_value = .true.
  end function parse_crd_file

  subroutine attach_crd_meteorology(path, metadata, capacity, ok)
    !! Interpolate within the same session; hold nearest endpoint outside its
    !! meteorology span. Missing meteorology stays explicitly unavailable.
    character(len=*), intent(in) :: path
    type(crd_normal_point_metadata_t), intent(inout) :: metadata(:)
    integer, intent(in) :: capacity
    logical, intent(out) :: ok
    integer :: u, ios, session, n, i, j, lo, hi, count, origin
    integer, allocatable :: sessions(:)
    real(r64), allocatable :: met(:,:)
    real(r64) :: start, t, a
    character(len=512) :: line
    character(len=maximum_field_length) :: f(maximum_fields)
    logical :: split_ok, parsed
    allocate(sessions(capacity), met(4,capacity))
    ok = .false.; session = 0; n = 0; start = 0
    open(newunit=u, file=path, status='old', action='read', iostat=ios)
    if (ios /= 0) return
    do
      read(u,'(A)',iostat=ios) line
      if (ios < 0) exit
      if (ios /= 0) then
        close(u); return
      end if
      call split_fields(line, f, count, split_ok)
      if (.not. split_ok .or. count == 0) cycle
      if (to_upper(f(1)) == 'H4') then
        session = session + 1
        call parse_real(f(6), t, parsed); start = t*3600
        call parse_real(f(7), t, parsed); start = start+t*60
        call parse_real(f(8), t, parsed); start = start+t
      else if (f(1) == '20') then
        if (count < 6 .or. session == 0) then
          close(u); return
        end if
        n=n+1; sessions(n)=session
        do j=1,4
          call parse_real(f(j+1), met(j,n), parsed)
          if (.not. parsed .or. .not. ieee_is_finite(met(j,n))) then
            close(u); return
          end if
        end do
        call parse_integer(f(6), origin, parsed)
        if (.not. parsed .or. origin < 0 .or. origin > 1 .or. &
            met(1,n)<0 .or. met(1,n)>86400 .or. met(2,n)<=0 .or. met(3,n)<=0 .or. &
            met(4,n)<0 .or. met(4,n)>100) then
          close(u); return
        end if
        ! Only a genuine midnight session permits rollover; date span is
        ! already resolved for each normal point by the primary parser.
        if (any(metadata%session_number==session .and. metadata%crosses_midnight)) then
          if (met(1,n)<start) met(1,n)=met(1,n)+86400.0_r64
        end if
      end if
    end do
    close(u)
    do i=1,size(metadata)
      lo=0; hi=0; t=metadata(i)%session_seconds
      do j=1,n
        if (sessions(j)/=metadata(i)%session_number) cycle
        if (met(1,j)<=t) then
          if (lo==0) then
            lo=j
          else if (met(1,j)>met(1,lo)) then
            lo=j
          end if
        end if
        if (met(1,j)>=t) then
          if (hi==0) then
            hi=j
          else if (met(1,j)<met(1,hi)) then
            hi=j
          end if
        end if
      end do
      if (lo==0) lo=hi
      if (hi==0) hi=lo
      if (lo==0) cycle
      a=0
      if (met(1,hi)>met(1,lo)) a=(t-met(1,lo))/(met(1,hi)-met(1,lo))
      metadata(i)%pressure_mbar=(1-a)*met(2,lo)+a*met(2,hi)
      metadata(i)%temperature_kelvin=(1-a)*met(3,lo)+a*met(3,hi)
      ! The source values have already been validated in [0,100], and this is
      ! a convex interpolation. Clamp only floating-point drift at the physical
      ! bounds (for example, 100.00000000000001 from two 100% endpoints).
      metadata(i)%humidity_percent=max(0.0_r64,min(100.0_r64, &
          (1-a)*met(4,lo)+a*met(4,hi)))
      metadata(i)%has_meteorology=.true.
    end do
    ok=.true.
  end subroutine attach_crd_meteorology

  subroutine make_crd_record(record, metadata, station_name, station_system, &
      station_pad, station_occupancy, station_network, target_name, target_ilrs, &
      target_sic, target_norad, target_scale, target_class, target_location, &
      session_number, source_line, line_number, &
      year, month, day, session_start_seconds, crosses_midnight, seconds_of_day, &
      tof, system_configuration, epoch_event, window_s, number_of_ranges, &
      bin_rms_ps, wavelength_nm, &
      troposphere_flag, data_release, amplitude_flag, com_flag, &
      station_delay_flag, station_delay_corrected, station_system_delay_ps, &
      station_calibration_rms_ps, com_correction_m, com_correction_from_supplement, &
      spacecraft_delay_flag, data_quality, options, parsed, &
      failure_message)
    type(unified_observation_record_t), intent(out) :: record
    type(crd_normal_point_metadata_t), intent(out) :: metadata
    character(len=*), intent(in) :: station_name, station_system, station_pad
    character(len=*), intent(in) :: station_occupancy, station_network
    character(len=*), intent(in) :: target_name, target_ilrs, target_sic
    character(len=*), intent(in) :: target_norad, target_scale, target_class
    character(len=*), intent(in) :: target_location
    character(len=*), intent(in) :: system_configuration, source_line
    integer, intent(in) :: session_number, line_number, year, month, day
    integer, intent(in) :: epoch_event, number_of_ranges, troposphere_flag
    integer, intent(in) :: data_release, amplitude_flag, com_flag
    integer, intent(in) :: station_delay_flag, spacecraft_delay_flag
    integer, intent(in) :: data_quality
    real(r64), intent(in) :: station_system_delay_ps, station_calibration_rms_ps
    real(r64), intent(in) :: com_correction_m
    real(r64), intent(in) :: session_start_seconds, seconds_of_day, tof
    real(r64), intent(in) :: window_s, bin_rms_ps, wavelength_nm
    logical, intent(in) :: crosses_midnight, station_delay_corrected
    logical, intent(in) :: com_correction_from_supplement
    type(crd_parse_options_t), intent(in) :: options
    logical, intent(out) :: parsed
    character(len=*), intent(out) :: failure_message
    type(observation_identity_t) :: identity
    type(time_conversion_result_t) :: utc, tai, tt
    type(operation_status_t) :: validation
    integer :: record_year, record_month, record_day, hour, minute
    real(r64) :: second, sigma_m, range_m

    parsed = .false.
    failure_message = ""
    call crd_calendar_for_seconds(year, month, day, session_start_seconds, &
        crosses_midnight, seconds_of_day, record_year, record_month, record_day, &
        hour, minute, second)
    utc = utc_from_calendar(int(record_year, i32), int(record_month, i32), &
        int(record_day, i32), int(hour, i32), int(minute, i32), second)
    if (.not. utc%has_value) then
      failure_message = "UTC conversion failed: "//trim(utc%status%message)
      return
    end if
    tai = utc_to_tai(utc%epoch)
    if (.not. tai%has_value) then
      failure_message = "UTC to TAI conversion failed"
      return
    end if
    tt = tai_to_tt(tai%epoch)
    if (.not. tt%has_value) then
      failure_message = "TAI to TT conversion failed"
      return
    end if
    if (bin_rms_ps > 0.0_r64) then
      sigma_m = 0.5_r64 * speed_of_light_m_per_s * bin_rms_ps * 1.0e-12_r64
    else
      sigma_m = options%default_sigma_m
    end if
    if (sigma_m <= 0.0_r64 .or. .not. ieee_is_finite(sigma_m)) then
      failure_message = "CRD bin RMS is unavailable and no positive default sigma was supplied"
      return
    end if
    range_m = 0.5_r64 * speed_of_light_m_per_s * tof + com_correction_m
    identity = observation_identity_t()
    identity%record_id = "crd-"//trim(station_pad)//"-"// &
        trim(integer_text(line_number))
    identity%event_id = "crd-"//trim(station_pad)//"-"//trim(target_name)//"-"// &
        trim(integer_text(session_number))//"-"//trim(integer_text(line_number))
    identity%target_id = first_non_na(target_norad, target_ilrs, target_name)
    identity%observer_primary = trim(station_pad)//":"//trim(station_system)//":"// &
        trim(station_occupancy)
    identity%source_id = trim(station_pad)
    identity%source_format = "ILRS-CRD-2.01"
    identity%source_record_id = integer_text(line_number)
    identity%provenance = "CRD station_name="//trim(station_name)// &
        " pad="//trim(station_pad)//" system="//trim(station_system)// &
        " occupancy="//trim(station_occupancy)//" network="//trim(station_network)// &
        " target_name="//trim(target_name)//" ILRS="//trim(target_ilrs)// &
        " SIC="//trim(target_sic)//" NORAD="//trim(target_norad)// &
        " epoch_event="//trim(integer_text(epoch_event))// &
        " range_type=2 session="//trim(integer_text(session_number))
    record = unified_observation_record_t()
    record%identity = identity
    record%family = observation_family_laser_ranging
    record%kind = observation_kind_range
    record%epoch_utc = utc%epoch
    record%epoch_tt = tt%epoch
    record%epoch_role = crd_epoch_role(epoch_event)
    record%path = observation_path_two_way
    record%source_time_system = "UTC"
    record%source_time_tag = "CRD-epoch-event-"//trim(integer_text(epoch_event))
    record%clock_owner = trim(station_pad)
    record%clock_conversion_model = "CRD UTC to TAI to TT"
    record%value = range_m
    record%sigma = sigma_m
    record%unit = "m"
    record%reference_system = trim(options%reference_system)
    record%reference_origin = trim(options%reference_origin)
    record%carrier_frequency_hz = speed_of_light_m_per_s / &
        (wavelength_nm * 1.0e-9_r64)
    record%integration_time_s = window_s
    record%correction_model = "CRD r="//trim(integer_text(data_release))// &
        " t="//trim(integer_text(troposphere_flag))// &
        " a="//trim(integer_text(amplitude_flag))// &
        " c="//trim(integer_text(com_flag))// &
        " s="//trim(integer_text(station_delay_flag))// &
        " x="//trim(integer_text(spacecraft_delay_flag))// &
        " q="//trim(integer_text(data_quality))
    validation = record%validate()
    record%valid = validation%code == status_ok
    if (.not. record%valid) failure_message = trim(validation%message)
    metadata = crd_normal_point_metadata_t()
    metadata%calendar_year=record_year
    metadata%calendar_month=record_month
    metadata%calendar_day=record_day
    metadata%seconds_of_day=real(hour*3600+minute*60,r64)+second
    metadata%session_number=session_number
    metadata%sigma_from_default=bin_rms_ps<=0.0_r64
    metadata%station_delay_correction_applied_by_adapter = &
        station_delay_flag == 0 .and. station_delay_corrected
    metadata%station_system_delay_ps = station_system_delay_ps
    metadata%station_calibration_rms_ps = station_calibration_rms_ps
    metadata%center_of_mass_correction_m = com_correction_m
    metadata%center_of_mass_correction_applied_by_adapter = com_correction_from_supplement
    metadata%crosses_midnight=crosses_midnight
    metadata%session_seconds=seconds_of_day
    if (crosses_midnight .and. seconds_of_day<session_start_seconds) &
      metadata%session_seconds=seconds_of_day+86400.0_r64
    metadata%station_id = trim(station_pad)
    metadata%target_id = first_non_na(target_norad, target_ilrs, target_name)
    metadata%station_name = trim(station_name)
    metadata%station_pad = trim(station_pad)
    metadata%station_system = trim(station_system)
    metadata%station_occupancy = trim(station_occupancy)
    metadata%station_network = trim(station_network)
    metadata%target_name = trim(target_name)
    metadata%target_ilrs_id = trim(target_ilrs)
    metadata%target_sic = trim(target_sic)
    metadata%target_norad = trim(target_norad)
    metadata%target_spacecraft_scale = trim(target_scale)
    metadata%target_class = trim(target_class)
    metadata%target_location = trim(target_location)
    metadata%system_configuration = trim(system_configuration)
    metadata%source_line = trim(source_line)
    metadata%line_number = int(line_number, i32)
    metadata%data_type = 1_i32
    metadata%epoch_event = int(epoch_event, i32)
    metadata%range_type = 2_i32
    metadata%number_of_ranges = int(number_of_ranges, i32)
    metadata%wavelength_nm = wavelength_nm
    metadata%normal_point_window_s = window_s
    metadata%bin_rms_ps = bin_rms_ps
    metadata%troposphere_flag = int(troposphere_flag, i32)
    metadata%data_release = int(data_release, i32)
    metadata%amplitude_flag = int(amplitude_flag, i32)
    metadata%center_of_mass_flag = int(com_flag, i32)
    metadata%station_delay_flag = int(station_delay_flag, i32)
    metadata%spacecraft_delay_flag = int(spacecraft_delay_flag, i32)
    metadata%data_quality = int(data_quality, i32)
    parsed = record%valid
  end subroutine make_crd_record

  pure integer(i32) function crd_epoch_role(epoch_event) result(role)
    integer, intent(in) :: epoch_event

    select case (epoch_event)
    case (0)
      role = observation_epoch_role_reception
    case (1)
      role = observation_epoch_role_midpoint
    case default
      role = observation_epoch_role_transmission
    end select
  end function crd_epoch_role

  subroutine crd_calendar_for_seconds(year, month, day, session_start_seconds, &
      crosses_midnight, seconds_of_day, result_year, result_month, result_day, &
      hour, minute, second)
    integer, intent(in) :: year, month, day
    real(r64), intent(in) :: session_start_seconds, seconds_of_day
    logical, intent(in) :: crosses_midnight
    integer, intent(out) :: result_year, result_month, result_day, hour, minute
    real(r64), intent(out) :: second
    real(r64) :: remaining

    result_year = year
    result_month = month
    result_day = day
    if (crosses_midnight .and. seconds_of_day < session_start_seconds) &
        call increment_date(result_year, result_month, result_day)
    remaining = seconds_of_day
    if (remaining >= seconds_per_day .and. remaining < seconds_per_day + &
        1.0e-9_r64) then
      hour = 23
      minute = 59
      second = 60.0_r64
      return
    end if
    if (remaining > seconds_per_day) then
      call increment_date(result_year, result_month, result_day)
      hour = 0
      minute = 0
      second = remaining - seconds_per_day
      return
    end if
    hour = int(remaining / 3600.0_r64)
    remaining = remaining - real(hour * 3600, r64)
    minute = int(remaining / 60.0_r64)
    second = remaining - real(minute * 60, r64)
  end subroutine crd_calendar_for_seconds

  pure logical function calendar_after(year, month, day, end_year, end_month, end_day)
    integer, intent(in) :: year, month, day, end_year, end_month, end_day
    calendar_after = end_year > year .or. &
        (end_year == year .and. end_month > month) .or. &
        (end_year == year .and. end_month == month .and. end_day > day)
  end function calendar_after

  subroutine increment_date(year, month, day)
    integer, intent(inout) :: year, month, day
    integer :: days

    days = days_in_month(year, month)
    day = day + 1
    if (day > days) then
      day = 1
      month = month + 1
      if (month > 12) then
        month = 1
        year = year + 1
      end if
    end if
  end subroutine increment_date

  pure integer function days_in_month(year, month) result(days)
    integer, intent(in) :: year, month
    integer, parameter :: month_days(12) = [31, 28, 31, 30, 31, 30, &
        31, 31, 30, 31, 30, 31]

    days = month_days(month)
    if (month == 2 .and. (mod(year, 400) == 0 .or. &
        (mod(year, 4) == 0 .and. mod(year, 100) /= 0))) days = 29
  end function days_in_month

  subroutine lookup_configuration_wavelength(value, ids, wavelengths, count, &
      wavelength, found)
    character(len=*), intent(in) :: value
    character(len=*), intent(in) :: ids(:)
    real(r64), intent(in) :: wavelengths(:)
    integer, intent(in) :: count
    real(r64), intent(out) :: wavelength
    logical, intent(out) :: found
    integer :: index

    wavelength = 0.0_r64
    found = .false.
    do index = count, 1, -1
      if (trim(value) == trim(ids(index))) then
        wavelength = wavelengths(index)
        found = wavelength > 0.0_r64 .and. ieee_is_finite(wavelength)
        return
      end if
    end do
  end subroutine lookup_configuration_wavelength

  subroutine append_c0_configuration(ids, wavelengths, count, id, wavelength, &
      allocation_status)
    character(len=32), allocatable, intent(inout) :: ids(:)
    real(r64), allocatable, intent(inout) :: wavelengths(:)
    integer, intent(inout) :: count
    character(len=*), intent(in) :: id
    real(r64), intent(in) :: wavelength
    integer, intent(out) :: allocation_status
    character(len=32), allocatable :: next_ids(:)
    real(r64), allocatable :: next_wavelengths(:)
    integer :: capacity

    allocation_status = 0
    if (count < size(ids)) then
      count = count + 1
      ids(count) = trim(id)
      wavelengths(count) = wavelength
      return
    end if
    capacity = max(1, 2 * size(ids))
    allocate(next_ids(capacity), next_wavelengths(capacity), &
        stat=allocation_status)
    if (allocation_status /= 0) return
    next_ids = ""
    next_wavelengths = 0.0_r64
    if (count > 0) then
      next_ids(1:count) = ids(1:count)
      next_wavelengths(1:count) = wavelengths(1:count)
    end if
    count = count + 1
    next_ids(count) = trim(id)
    next_wavelengths(count) = wavelength
    call move_alloc(next_ids, ids)
    call move_alloc(next_wavelengths, wavelengths)
  end subroutine append_c0_configuration

  pure function first_non_na(primary, secondary, fallback) result(value)
    character(len=*), intent(in) :: primary, secondary, fallback
    character(len=64) :: value

    if (len_trim(primary) > 0 .and. trim(to_upper(primary)) /= "NA") then
      value = trim(primary)
    else if (len_trim(secondary) > 0 .and. &
        trim(to_upper(secondary)) /= "NA") then
      value = trim(secondary)
    else
      value = trim(fallback)
    end if
  end function first_non_na

  pure real(r64) function crd_session_boundary_offset(seconds_of_day, start_seconds, &
      end_seconds, crosses_midnight) result(offset_s)
    real(r64), intent(in) :: seconds_of_day, start_seconds, end_seconds
    logical, intent(in) :: crosses_midnight
    real(r64) :: effective_seconds, session_end

    effective_seconds = seconds_of_day
    session_end = end_seconds
    if (crosses_midnight) then
      session_end = session_end + seconds_per_day
      if (seconds_of_day < start_seconds) &
          effective_seconds = seconds_of_day + seconds_per_day
    end if
    if (effective_seconds < start_seconds) then
      offset_s = effective_seconds - start_seconds
    else if (effective_seconds > session_end) then
      offset_s = effective_seconds - session_end
    else
      offset_s = 0.0_r64
    end if
  end function crd_session_boundary_offset

  pure logical function valid_crd_options(options)
    type(crd_parse_options_t), intent(in) :: options

    valid_crd_options = len_trim(options%reference_system) > 0 .and. &
        len_trim(options%reference_origin) > 0 .and. &
        ieee_is_finite(options%default_sigma_m) .and. &
        options%default_sigma_m >= 0.0_r64 .and. &
        ieee_is_finite(options%session_boundary_tolerance_s) .and. &
        options%session_boundary_tolerance_s >= 0.0_r64
  end function valid_crd_options

  subroutine clear_crd_result(result)
    type(crd_parse_result_t), intent(out) :: result

    result%line_number = 0_i32
    result%accepted_count = 0_i32
    result%unsupported_count = 0_i32
    result%session_boundary_warning_count = 0_i32
    result%has_value = .false.
    call set_status(result%status, status_missing_data, "not parsed")
  end subroutine clear_crd_result

  subroutine fail_crd(result, code, message, line_number)
    type(crd_parse_result_t), intent(inout) :: result
    integer(i32), intent(in) :: code, line_number
    character(len=*), intent(in) :: message

    result%line_number = line_number
    result%has_value = .false.
    call set_status(result%status, code, message)
  end subroutine fail_crd

  subroutine append_record(records, value, allocation_status)
    type(unified_observation_record_t), allocatable, intent(inout) :: records(:)
    type(unified_observation_record_t), intent(in) :: value
    integer, intent(out) :: allocation_status
    type(unified_observation_record_t), allocatable :: grown(:)
    integer :: count

    count = size(records)
    allocate(grown(count + 1), stat=allocation_status)
    if (allocation_status /= 0) return
    if (count > 0) grown(1:count) = records
    grown(count + 1) = value
    call move_alloc(grown, records)
  end subroutine append_record

  subroutine append_crd_metadata(metadata, value, allocation_status)
    type(crd_normal_point_metadata_t), allocatable, intent(inout) :: metadata(:)
    type(crd_normal_point_metadata_t), intent(in) :: value
    integer, intent(out) :: allocation_status
    type(crd_normal_point_metadata_t), allocatable :: grown(:)
    integer :: count

    count = size(metadata)
    allocate(grown(count + 1), stat=allocation_status)
    if (allocation_status /= 0) return
    if (count > 0) grown(1:count) = metadata
    grown(count + 1) = value
    call move_alloc(grown, metadata)
  end subroutine append_crd_metadata

  subroutine split_fields(line, fields, field_count, parsed)
    character(len=*), intent(in) :: line
    character(len=maximum_field_length), intent(out) :: fields(maximum_fields)
    integer, intent(out) :: field_count
    logical, intent(out) :: parsed
    integer :: first, last, separator

    fields = ""
    field_count = 0
    parsed = .false.
    first = 1
    last = len_trim(line)
    do while (first <= last)
      if (field_count >= maximum_fields) return
      do while (first <= last .and. line(first:first) == " ")
        first = first + 1
      end do
      if (first > last) exit
      separator = first
      do while (separator <= last .and. line(separator:separator) /= " ")
        separator = separator + 1
      end do
      if (separator - first > maximum_field_length) return
      field_count = field_count + 1
      fields(field_count) = line(first:separator - 1)
      first = separator
    end do
    parsed = .true.
  end subroutine split_fields

  subroutine parse_integer(text, value, parsed)
    character(len=*), intent(in) :: text
    integer, intent(out) :: value
    logical, intent(out) :: parsed
    integer :: ios

    value = 0
    read(text, *, iostat=ios) value
    parsed = ios == 0
  end subroutine parse_integer

  subroutine parse_real(text, value, parsed)
    character(len=*), intent(in) :: text
    real(r64), intent(out) :: value
    logical, intent(out) :: parsed
    integer :: ios

    value = 0.0_r64
    read(text, *, iostat=ios) value
    parsed = ios == 0 .and. ieee_is_finite(value)
  end subroutine parse_real

  pure function integer_text(value) result(text)
    integer, intent(in) :: value
    character(len=16) :: text

    write(text, "(i0)") value
  end function integer_text

  pure function to_upper(value) result(upper)
    character(len=*), intent(in) :: value
    character(len=len(value)) :: upper
    integer :: index, code

    upper = value
    do index = 1, len(value)
      code = iachar(upper(index:index))
      if (code >= iachar("a") .and. code <= iachar("z")) &
          upper(index:index) = achar(code - iachar("a") + iachar("A"))
    end do
  end function to_upper

  pure subroutine set_status(status, code, message)
    type(operation_status_t), intent(out) :: status
    integer(i32), intent(in) :: code
    character(len=*), intent(in) :: message

    status%code = code
    status%message = message
  end subroutine set_status

end module apsis_observation_source_parsers
