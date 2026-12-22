! Apsis standalone CLI entry point (zero legacy / phase1-derived dependencies).
! Unified primary modes: --od | --forecast (with --regime auto|near-earth|cislunar).
! Legacy mode flags (--slr-observations, --cislunar, --cislunar-od, --near-earth,
! --near-earth-od) remain supported as aliases.
program apsis_cli
  use, intrinsic :: iso_fortran_env, only: error_unit, output_unit
  use apsis_cislunar, only: run_apsis_cislunar_cli
  use apsis_cislunar_od, only: run_apsis_cislunar_od_cli
  use apsis_near_earth, only: run_apsis_itrs_to_gcrs_cli, run_apsis_moon_track_cli, run_apsis_near_earth_cli
  use apsis_slr_od, only: run_apsis_common_slr_cli, run_apsis_slr_od_cli
  implicit none

  character(len=512) :: arg, config_path = '', output_path = '', data_root = '.'
  character(len=512) :: gcrs_output_path = '', regime = 'auto'
  character(len=1024) :: slr_obs_path = '', od_data_dir = '', od_output_prefix = ''
  character(len=1024) :: warm_start_path = '', forecast_policy_path = ''
  character(len=512) :: itrs_input_path = '', eop_manifest_path = ''
  logical :: mode_od = .false., mode_forecast = .false., mode_itrs_to_gcrs = .false., mode_moon_track = .false.
  logical :: mode_cislunar = .false., mode_cislunar_od = .false.
  logical :: mode_near_earth = .false., mode_near_earth_od = .false.
  logical :: mode_slr_common = .false., show_help = .false.
  logical :: req_fit_span_rtn = .false., req_nominal_rtn = .false.
  integer :: i, n
  character(len=32) :: detected

  n = command_argument_count()
  i = 1
  do while (i <= n)
    call get_command_argument(i, arg)
    select case (trim(arg))
    case ('-h', '--help')
      show_help = .true.
    case ('--od')
      mode_od = .true.
      if (i + 1 <= n) then
        call get_command_argument(i + 1, config_path)
        if (len_trim(config_path) > 0 .and. config_path(1:1) == '-') then
          config_path = ''
        else
          i = i + 1
        end if
      end if
    case ('--forecast')
      mode_forecast = .true.
      if (i + 1 <= n) then; i = i + 1; call get_command_argument(i, config_path); end if
    case ('--regime')
      if (i + 1 <= n) then; i = i + 1; call get_command_argument(i, regime); end if
    case ('--cislunar')
      mode_cislunar = .true.
      if (i + 1 <= n) then; i = i + 1; call get_command_argument(i, config_path); end if
    case ('--cislunar-od')
      mode_cislunar_od = .true.
      if (i + 1 <= n) then; i = i + 1; call get_command_argument(i, config_path); end if
    case ('--near-earth')
      mode_near_earth = .true.
      if (i + 1 <= n) then; i = i + 1; call get_command_argument(i, config_path); end if
    case ('--near-earth-od')
      mode_near_earth_od = .true.
      if (i + 1 <= n) then; i = i + 1; call get_command_argument(i, config_path); end if
    case ('--slr-observations')
      mode_slr_common = .true.
      if (i + 1 <= n) then; i = i + 1; call get_command_argument(i, slr_obs_path); end if
    case ('--od-data')
      if (i + 1 <= n) then; i = i + 1; call get_command_argument(i, od_data_dir); end if
    case ('--od-output')
      if (i + 1 <= n) then; i = i + 1; call get_command_argument(i, od_output_prefix); end if
    case ('--warm-start')
      if (i + 1 <= n) then; i = i + 1; call get_command_argument(i, warm_start_path); end if
    case ('--forecast-replay-policy')
      if (i + 1 <= n) then; i = i + 1; call get_command_argument(i, forecast_policy_path); end if
    case ('--candidate-fit-span-rtn-frequency')
      req_fit_span_rtn = .true.
    case ('--diagnostic-nominal-rtn-frequency')
      req_nominal_rtn = .true.
    case ('--output')
      if (i + 1 <= n) then; i = i + 1; call get_command_argument(i, output_path); end if
    case ('--data-root')
      if (i + 1 <= n) then; i = i + 1; call get_command_argument(i, data_root); end if
    case ('--gcrs-output')
      if (i + 1 <= n) then; i = i + 1; call get_command_argument(i, gcrs_output_path); end if
    case ('--itrs-to-gcrs')
      mode_itrs_to_gcrs = .true.
      if (i + 1 <= n) then; i = i + 1; call get_command_argument(i, itrs_input_path); end if
    case ('--moon-track')
      mode_moon_track = .true.
      if (i + 1 <= n) then; i = i + 1; call get_command_argument(i, itrs_input_path); end if
    case ('--eop')
      if (i + 1 <= n) then; i = i + 1; call get_command_argument(i, eop_manifest_path); end if
    case default
      write(error_unit, '(A)') 'Unknown option: ' // trim(arg)
      stop 2
    end select
    i = i + 1
  end do

  if (show_help) then
    call print_usage(output_unit)
    stop 0
  end if

  if (req_fit_span_rtn .and. req_nominal_rtn) then
    write(error_unit, '(A)') 'FAILED: conflicting --candidate-fit-span-rtn-frequency and --diagnostic-nominal-rtn-frequency'
    stop 2
  end if

  if (mode_itrs_to_gcrs) then
    if (len_trim(itrs_input_path) == 0 .or. len_trim(output_path) == 0 .or. len_trim(eop_manifest_path) == 0) then
      write(error_unit, '(A)') 'Usage: apsis --itrs-to-gcrs <in.csv> --output <out.csv> --eop <eop.manifest>'
      stop 2
    end if
    call run_apsis_itrs_to_gcrs_cli(itrs_input_path, output_path, eop_manifest_path, data_root)
    stop
  end if

  if (mode_moon_track) then
    if (len_trim(itrs_input_path) == 0 .or. len_trim(output_path) == 0) then
      write(error_unit, '(A)') 'Usage: apsis --moon-track <in_utc.csv> --output <out_moon.csv> [--data-root <dir>]'
      stop 2
    end if
    call run_apsis_moon_track_cli(itrs_input_path, output_path, data_root)
    stop
  end if

  if (mode_od .and. mode_forecast) then
    write(error_unit, '(A)') 'FAILED: cannot specify both --od and --forecast'
    stop 2
  end if

  ! Unified --forecast mode
  if (mode_forecast) then
    if (len_trim(config_path) == 0 .or. len_trim(output_path) == 0) then
      write(error_unit, '(A)') 'Usage: apsis --forecast <config.nml> --output <file.csv> [--regime auto|near-earth|cislunar] [--data-root <dir>] [--gcrs-output <gcrs.csv>]'
      stop 2
    end if
    detected = resolve_regime(regime, config_path, 'forecast')
    if (trim(detected) == 'cislunar') then
      call run_apsis_cislunar_cli(config_path, output_path, data_root, gcrs_output_path)
    else if (trim(detected) == 'near-earth') then
      call run_apsis_near_earth_cli(config_path, output_path, data_root)
    else
      write(error_unit, '(A)') 'FAILED: cannot determine forecast regime for ' // trim(config_path) // ' (use --regime near-earth|cislunar)'
      stop 2
    end if
    stop
  end if

  ! Unified --od mode (supports both namelist configs and --slr-observations)
  if (mode_od) then
    if (mode_slr_common) then
      if (len_trim(slr_obs_path) == 0 .or. len_trim(od_data_dir) == 0 .or. len_trim(od_output_prefix) == 0) then
        write(error_unit, '(A)') 'Usage: apsis --od --slr-observations <file.crd> --od-data <dir> --od-output <prefix> [--warm-start <nml>] [--forecast-replay-policy <nml>]'
        stop 2
      end if
      call run_apsis_common_slr_cli(slr_obs_path, od_data_dir, od_output_prefix, &
          warm_start_path, forecast_policy_path, req_nominal_rtn)
      stop
    end if
    if (len_trim(config_path) == 0 .or. len_trim(output_path) == 0) then
      write(error_unit, '(A)') 'Usage: apsis --od <config.nml> --output <prefix> [--regime auto|near-earth|cislunar] [--data-root <dir>] [--gcrs-output <gcrs.csv>]'
      stop 2
    end if
    detected = resolve_regime(regime, config_path, 'od')
    if (trim(detected) == 'cislunar') then
      call run_apsis_cislunar_od_cli(config_path, output_path, data_root, gcrs_output_path)
    else if (trim(detected) == 'near-earth') then
      call run_apsis_slr_od_cli(config_path, output_path, data_root)
    else
      write(error_unit, '(A)') 'FAILED: cannot determine OD regime for ' // trim(config_path) // ' (use --regime near-earth|cislunar)'
      stop 2
    end if
    stop
  end if

  ! Legacy aliases (preserved for backward compatibility)
  if (mode_slr_common) then
    if (len_trim(slr_obs_path) == 0 .or. len_trim(od_data_dir) == 0 .or. len_trim(od_output_prefix) == 0) then
      write(error_unit, '(A)') 'Usage: apsis --od --slr-observations <file.crd> --od-data <dir> --od-output <prefix> [--warm-start <nml>] [--forecast-replay-policy <nml>]'
      stop 2
    end if
    call run_apsis_common_slr_cli(slr_obs_path, od_data_dir, od_output_prefix, &
        warm_start_path, forecast_policy_path, req_nominal_rtn)
    stop
  end if

  if (mode_cislunar) then
    if (len_trim(config_path) == 0 .or. len_trim(output_path) == 0) then
      write(error_unit, '(A)') 'Usage: apsis --forecast <config.nml> --output <file.csv> [--data-root <dir>] [--gcrs-output <gcrs.csv>]'
      stop 2
    end if
    call run_apsis_cislunar_cli(config_path, output_path, data_root, gcrs_output_path)
    stop
  end if

  if (mode_cislunar_od) then
    if (len_trim(config_path) == 0 .or. len_trim(output_path) == 0) then
      write(error_unit, '(A)') 'Usage: apsis --od <config.nml> --output <prefix> [--data-root <dir>] [--gcrs-output <gcrs.csv>]'
      stop 2
    end if
    call run_apsis_cislunar_od_cli(config_path, output_path, data_root, gcrs_output_path)
    stop
  end if

  if (mode_near_earth) then
    if (len_trim(config_path) == 0 .or. len_trim(output_path) == 0) then
      write(error_unit, '(A)') 'Usage: apsis --forecast <config.nml> --output <file.csv> [--data-root <dir>]'
      stop 2
    end if
    call run_apsis_near_earth_cli(config_path, output_path, data_root)
    stop
  end if

  if (mode_near_earth_od) then
    if (len_trim(config_path) == 0 .or. len_trim(output_path) == 0) then
      write(error_unit, '(A)') 'Usage: apsis --od <config.nml> --output <prefix> [--data-root <dir>]'
      stop 2
    end if
    call run_apsis_slr_od_cli(config_path, output_path, data_root)
    stop
  end if

  call print_usage(error_unit)
  stop 2

contains

  subroutine print_usage(unit_no)
    integer, intent(in) :: unit_no
    write(unit_no, '(A)') 'Apsis CLI'
    write(unit_no, '(A)') 'Modes: --od | --forecast'
    write(unit_no, '(A)') '  apsis --od <config.nml> --output <prefix> [--regime auto|near-earth|cislunar] [--data-root <dir>] [--gcrs-output <gcrs.csv>]'
    write(unit_no, '(A)') '  apsis --od --slr-observations <file.crd> --od-data <dir> --od-output <prefix> [--warm-start <nml>] [--forecast-replay-policy <nml>]'
    write(unit_no, '(A)') '  apsis --forecast <config.nml> --output <file.csv> [--regime auto|near-earth|cislunar] [--data-root <dir>] [--gcrs-output <gcrs.csv>]'
    write(unit_no, '(A)') '  apsis --itrs-to-gcrs <in.csv> --output <out.csv> --eop <eop.manifest>'
  end subroutine print_usage

  function resolve_regime(explicit_regime, nml_path, mode_kind) result(res)
    character(len=*), intent(in) :: explicit_regime, nml_path, mode_kind
    character(len=32) :: res
    character(len=512) :: line, low
    integer :: u, ios, k

    res = trim(adjustl(explicit_regime))
    if (trim(res) == 'near-earth' .or. trim(res) == 'cislunar') return
    res = 'unknown'
    open(newunit=u, file=trim(nml_path), status='old', action='read', iostat=ios)
    if (ios /= 0) return
    do
      read(u, '(A)', iostat=ios) line
      if (ios /= 0) exit
      low = adjustl(line)
      do k = 1, len_trim(low)
        if (iachar(low(k:k)) >= iachar('A') .and. iachar(low(k:k)) <= iachar('Z')) then
          low(k:k) = achar(iachar(low(k:k)) + 32)
        end if
      end do
      if (index(low, '&cislunar_od') == 1 .or. index(low, '&cislunar') == 1) then
        res = 'cislunar'
        exit
      else if (index(low, '&near_earth_od') == 1 .or. index(low, '&near_earth') == 1) then
        res = 'near-earth'
        exit
      end if
    end do
    close(u)
    if (trim(res) == 'unknown' .and. len_trim(mode_kind) == 0) res = 'unknown'
  end function resolve_regime

end program apsis_cli
