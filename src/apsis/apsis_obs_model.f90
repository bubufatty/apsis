! Unified observation abstraction layer for Apsis (regime-agnostic GCRS & BCRS_REL).
! Supports any combination of:
!   - RANGE          (1/2/3-way laser/SLR or coherent USB/UXB radio ranging, m)
!   - RANGE_RATE     (1/2/3-way instantaneous or counted Doppler / USB/UXB, m/s)
!   - RADEC          (optical/radio RA, Dec in deg; residuals/sigma in arcsec)
!   - AZEL           (topocentric ENU Azimuth, Elevation in deg; residuals/sigma in arcsec)
!   - VLBI_DELAY     (near-field spherical-wave baseline group/phase delay / DDOR, s)
!   - VLBI_DELAY_RATE(near-field baseline delay rate / integrated phase delay rate, s/s)
!   - GNSS_PR        (spaceborne/ground GNSS pseudorange via SP3+CLK, m)
!   - GNSS_CP        (spaceborne/ground GNSS carrier phase via SP3+CLK, m)
!   - GNSS_DOPPLER   (spaceborne/ground GNSS range-rate Doppler via SP3+CLK, m/s)
module apsis_obs_model
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use, intrinsic :: iso_fortran_env, only: error_unit
  use apsis_kinds, only: ik => i32, rk => r64
  use apsis_de442_barycentric_kinematics, only: de442_barycentric_kinematics_batch_receipt_t, &
      de442_barycentric_kinematics_receipt_t, de442_barycentric_kinematics_t
  use apsis_eop_provider, only: eop_table_t
  use apsis_frame_service, only: cartesian_state_t, celestial_to_terrestrial_at_utc, &
      celestial_to_terrestrial_kinematics_at_utc, earth_orientation_result_t, &
      frame_kinematics_t, state_transform_result_t, terrestrial_to_celestial_state
  use apsis_gnss_antex, only: evaluate_phase_windup_cycles, find_gnss_sv_entry, &
      gnss_antex_catalog_t, gnss_if_windup_wavelength_m, gnss_rx_antenna_t, gnss_rx_pcv_if_m, &
      gnss_sv_pcv_if_m, gnss_sv_yaw_attitude_gcrs, load_gnss_antex_satellites, &
      load_gnss_rx_antenna, lookup_gnss_sv_pco
  use apsis_gnss_clock, only: gnss_clock_catalog_t, gnss_clock_lookup_t, &
      lookup_gnss_clock, parse_rinex_clock_file
  use apsis_gnss_osb, only: form_melbourne_wubbena_cyc, gnss_osb_catalog_t, &
      load_gnss_osb_file, lookup_gnss_osb_m
  use apsis_gnss_rinex_parser, only: parse_rinex3_file, rinex3_parse_options_t, &
      rinex3_parse_result_t
  use apsis_gnss_sp3, only: gnss_sp3_catalog_t, gnss_sp3_state_result_t, &
      interpolate_gnss_sp3, parse_gnss_sp3_file
  use apsis_itrf_ssc_reader, only: load_itrf_ssc_catalog
  use apsis_observation_exchange, only: observation_kind_gnss_carrier_phase, &
      observation_kind_gnss_doppler, observation_kind_gnss_pseudorange, &
      unified_observation_dataset_t, unified_observation_record_t
  use apsis_observation_source_parsers, only: crd_parse_options_t, crd_parse_result_t, &
      parse_crd_file
  use apsis_ocean_tidal_loading, only: iers2010_ocean_tidal_loading, &
      load_ocean_tidal_loading_coefficients, ocean_loading_coefficients_result_t, &
      ocean_loading_coefficients_t, ocean_loading_result_t
  use apsis_pole_tide, only: iers2010_solid_earth_pole_tide, pole_tide_result_t
  use apsis_reference_data_io, only: load_verified_reference_data, reference_data_result_t
  use apsis_sinex_epoch, only: parse_sinex_epoch, sinex_epoch_result_t
  use apsis_solid_earth_tide, only: iers2010_solid_earth_tide, solid_earth_tide_result_t
  use apsis_station_service, only: station_state_at_tt
  use apsis_station_types, only: station_catalog_result_t, station_catalog_t, &
      station_state_result_t
  use apsis_status, only: operation_status_t, status_ok
  use apsis_time_service, only: calendar_result_t, tai_to_tt, tai_to_utc, tdb_to_tt_geocentric, &
      time_conversion_result_t, tt_to_tai, tt_to_tdb_geocentric, utc_from_calendar, &
      utc_to_calendar, utc_to_tai
  use apsis_time_types, only: epoch_t, make_epoch, time_scale_tai, time_scale_tdb, time_scale_tt
  implicit none
  private

  real(rk), parameter, public :: apsis_c_light = 299792458.0_rk
  real(rk), parameter, public :: apsis_pi = acos(-1.0_rk)
  real(rk), parameter, public :: apsis_deg_to_rad = apsis_pi / 180.0_rk
  real(rk), parameter, public :: apsis_rad_to_deg = 180.0_rk / apsis_pi
  real(rk), parameter, public :: apsis_arcsec_to_rad = apsis_pi / (180.0_rk * 3600.0_rk)
  real(rk), parameter, public :: apsis_rad_to_arcsec = 1.0_rk / apsis_arcsec_to_rad
  real(rk), parameter :: wgs84_a = 6378137.0_rk
  real(rk), parameter :: wgs84_f = 1.0_rk / 298.257223563_rk
  real(rk), parameter :: earth_rot_rate = 7.2921151467e-5_rk
  real(rk), parameter :: earth_gm_default = 3.986004415e14_rk
  real(rk), parameter :: earth_mean_radius_m = 6371000.0_rk
  real(rk), parameter :: iono_shell_height_m = 450000.0_rk

  integer(ik), parameter, public :: obs_kind_range = 1_ik
  integer(ik), parameter, public :: obs_kind_range_rate = 2_ik
  integer(ik), parameter, public :: obs_kind_radec = 3_ik
  integer(ik), parameter, public :: obs_kind_azel = 4_ik
  integer(ik), parameter, public :: obs_kind_vlbi_delay = 5_ik
  integer(ik), parameter, public :: obs_kind_vlbi_delay_rate = 6_ik
  integer(ik), parameter, public :: obs_kind_gnss_pr = 7_ik
  integer(ik), parameter, public :: obs_kind_gnss_cp = 8_ik
  integer(ik), parameter, public :: obs_kind_gnss_doppler = 9_ik

  integer(ik), parameter, public :: obs_path_one_way = 1_ik
  integer(ik), parameter, public :: obs_path_two_way = 2_ik
  integer(ik), parameter, public :: obs_path_three_way = 3_ik

  integer(ik), parameter, public :: obs_media_none = 0_ik
  integer(ik), parameter, public :: obs_media_optical = 1_ik
  integer(ik), parameter, public :: obs_media_radio = 2_ik

  integer(ik), parameter, public :: obs_frame_gcrs = 1_ik
  integer(ik), parameter, public :: obs_frame_bcrs_rel = 2_ik

  integer(ik), parameter, public :: bias_kind_none = 0_ik
  integer(ik), parameter, public :: bias_kind_range = 1_ik
  integer(ik), parameter, public :: bias_kind_range_rate = 2_ik
  integer(ik), parameter, public :: bias_kind_time = 3_ik
  integer(ik), parameter, public :: bias_kind_vlbi_clock = 4_ik
  integer(ik), parameter, public :: bias_kind_vlbi_drift = 5_ik
  integer(ik), parameter, public :: bias_kind_gnss_clk0 = 6_ik
  integer(ik), parameter, public :: bias_kind_gnss_clk1 = 7_ik
  integer(ik), parameter, public :: bias_kind_gnss_amb = 8_ik
  integer(ik), parameter, public :: bias_kind_azel_az = 9_ik
  integer(ik), parameter, public :: bias_kind_azel_el = 10_ik

  type, public :: apsis_gnss_context_t
    type(gnss_sp3_catalog_t) :: sp3
    type(gnss_clock_catalog_t) :: clk
    type(gnss_antex_catalog_t) :: antex
    type(gnss_rx_antenna_t) :: rx_antenna
    ! Receiver antenna reference-frame axes (X, Y, Z=boresight) expressed in the spacecraft body frame
    real(rk) :: rx_axes_body(3, 3) = reshape([1.0_rk, 0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 0.0_rk, &
        0.0_rk, 0.0_rk, 1.0_rk], [3, 3])
    logical :: has_sp3 = .false.
    logical :: has_clk = .false.
    logical :: has_antex = .false.
    logical :: has_rx_antenna = .false.
    logical :: ionosphere_free = .true.
    logical :: use_phase_windup = .false.
  end type apsis_gnss_context_t

  type, public :: apsis_gnss_windup_state_t
    character(len=64) :: groups(64) = ''
    real(rk) :: prev_cycles(64) = 0.0_rk
    integer(ik) :: n_active = 0_ik
  end type apsis_gnss_windup_state_t

  type, public :: apsis_obs_bias_catalog_t
    integer(ik) :: n_params = 0_ik
    integer(ik), allocatable :: kinds(:)
    character(len=64), allocatable :: groups(:)
    character(len=64), allocatable :: par_ids(:)
    real(rk), allocatable :: ref_t_s(:)
    real(rk), allocatable :: prior_val(:)
    real(rk), allocatable :: prior_sig(:)
    integer(ik), allocatable :: obs_b1(:), obs_b2(:), obs_b3(:)
  end type apsis_obs_bias_catalog_t

  type, public :: apsis_station_t
    character(len=64) :: code = ''
    real(rk) :: itrs(3) = 0.0_rk
    real(rk) :: vel_itrs(3) = 0.0_rk
    real(rk) :: ecc_itrs(3) = 0.0_rk
    logical :: has_blq = .false.
    type(ocean_loading_coefficients_t) :: blq
  end type apsis_station_t

  type :: sinex_ecc_entry_t
    character(len=4) :: code = ''
    character(len=2) :: point = ''
    integer(ik) :: system_id = 0_ik
    type(sinex_epoch_result_t) :: first, last
    real(rk) :: offset_m(3) = 0.0_rk
  end type sinex_ecc_entry_t

  type, public :: apsis_slr_station_catalog_t
    type(station_catalog_t) :: monuments
    type(sinex_ecc_entry_t), allocatable :: instruments(:)
    logical :: ready = .false.
  end type apsis_slr_station_catalog_t

  type, public :: apsis_obs_t
    character(len=40) :: utc = ''
    type(epoch_t) :: utc_epoch
    type(epoch_t) :: tt_epoch
    type(epoch_t) :: tdb_epoch
    real(rk) :: t_s = 0.0_rk
    integer(ik) :: kind = obs_kind_range
    integer(ik) :: path_mode = obs_path_two_way
    integer(ik) :: media = obs_media_none
    logical :: two_way = .true.
    logical :: is_gcrs = .true.
    logical :: is_ddor = .false.
    integer(ik) :: station_idx = 0_ik
    integer(ik) :: station2_idx = 0_ik
    character(len=16) :: crd_pad = ''
    character(len=16) :: crd_sys = ''
    character(len=16) :: crd_occ = ''
    character(len=16) :: gnss_sv_id = ''
    character(len=64) :: group = 'default'
    real(rk) :: val(2) = 0.0_rk
    real(rk) :: sigma(2) = 0.0_rk
    real(rk) :: pressure_hpa = 1013.25_rk
    real(rk) :: temp_k = 288.15_rk
    real(rk) :: rh_pct = 50.0_rk
    real(rk) :: wavelength_nm = 532.08_rk
    logical :: has_met = .false.
    real(rk) :: count_time_s = 0.0_rk
    real(rk) :: com_offset_m = 0.0_rk
    real(rk) :: carrier_freq_hz = 0.0_rk
    real(rk) :: f1_hz = 0.0_rk
    real(rk) :: f2_hz = 0.0_rk
    real(rk) :: mw_cyc = 0.0_rk
    logical :: has_mw = .false.
    real(rk) :: vtec_tecu = 0.0_rk
    real(rk) :: vtec2_tecu = -1.0_rk
    real(rk) :: turnaround_ratio = 1.0_rk
    real(rk) :: transponder_delay_s = 0.0_rk
    real(rk) :: sta_itrs(3) = 0.0_rk
    real(rk) :: sta_gcrs(3) = 0.0_rk
    real(rk) :: sta_vel_gcrs(3) = 0.0_rk
    real(rk) :: sta_up_gcrs(3) = 0.0_rk
    real(rk) :: sta_up_itrs(3) = 0.0_rk
    real(rk) :: sta_enu_itrs(3, 3) = 0.0_rk
    real(rk) :: sta_lat_rad = 0.0_rk
    real(rk) :: sta_h_m = 0.0_rk
    real(rk) :: sta2_itrs(3) = 0.0_rk
    real(rk) :: sta2_gcrs(3) = 0.0_rk
    real(rk) :: sta2_vel_gcrs(3) = 0.0_rk
    real(rk) :: sta2_up_gcrs(3) = 0.0_rk
    real(rk) :: sta2_up_itrs(3) = 0.0_rk
    real(rk) :: sta2_lat_rad = 0.0_rk
    real(rk) :: sta2_h_m = 0.0_rk
    real(rk) :: sta_earth_pos(3) = 0.0_rk
    real(rk) :: sta_earth_vel(3) = 0.0_rk
    real(rk) :: sta_earth_acc(3) = 0.0_rk
    integer(ik) :: first_row = 0_ik
    integer(ik) :: n_rows = 1_ik
    real(rk) :: computed(2) = 0.0_rk
    real(rk) :: distance_m = 0.0_rk
  end type apsis_obs_t

  type, public :: apsis_obs_eval_t
    integer(ik) :: n_rows = 1_ik
    real(rk) :: computed(2) = 0.0_rk
    real(rk) :: resid(2) = 0.0_rk
    real(rk) :: h_r(2, 3) = 0.0_rk
    real(rk) :: h_v(2, 3) = 0.0_rk
    real(rk) :: h_t(2) = 0.0_rk
    real(rk) :: distance_m = 0.0_rk
  end type apsis_obs_eval_t

  public :: load_stations_unified_csv
  public :: load_slr_monument_catalog, resolve_slr_station_itrs
  public :: load_obs_unified_csv
  public :: load_obs_native_crd
  public :: load_obs_native_rinex3
  public :: load_apsis_gnss_context
  public :: build_obs_bias_catalog, apply_obs_biases, shift_radec_obs_time
  public :: apply_gnss_epoch_clock_schur, apply_gnss_epoch_clock_resid
  public :: append_apsis_obs
  public :: prepare_obs_kinematics
  public :: sort_apsis_obs
  public :: eval_apsis_obs
  public :: huber_weight_and_loss
  public :: parse_iso_utc_epoch
  public :: mendes_pavlis_delay
  public :: saastamoinen_radio_delay, ionosphere_delay_m
  public :: wrap_angle_diff_deg
  public :: cross3_vec, to_upper_str, to_lower_str

contains

  subroutine fail_obs(msg)
    character(len=*), intent(in) :: msg
    write(error_unit, '(A)') 'Apsis obs model error: ' // trim(msg)
    error stop 2
  end subroutine fail_obs

  pure function cross3_vec(a, b) result(c)
    real(rk), intent(in) :: a(3), b(3)
    real(rk) :: c(3)
    c(1) = a(2) * b(3) - a(3) * b(2)
    c(2) = a(3) * b(1) - a(1) * b(3)
    c(3) = a(1) * b(2) - a(2) * b(1)
  end function cross3_vec

  pure real(rk) function wrap_angle_diff_deg(a, b) result(d)
    real(rk), intent(in) :: a, b
    d = modulo(a - b + 180.0_rk, 360.0_rk) - 180.0_rk
  end function wrap_angle_diff_deg

  pure subroutine huber_weight_and_loss(z, k_huber, floor_w, sig, w_out, loss_out)
    real(rk), intent(in) :: z, k_huber, floor_w, sig
    real(rk), intent(out) :: w_out, loss_out
    real(rk) :: scale_w
    if (z <= k_huber) then
      scale_w = 1.0_rk
      loss_out = 0.5_rk * z * z
    else
      scale_w = max(floor_w, k_huber / z)
      loss_out = k_huber * (z - 0.5_rk * k_huber)
    end if
    w_out = scale_w / (sig * sig)
  end subroutine huber_weight_and_loss

  function parse_iso_utc_epoch(text) result(conv)
    character(len=*), intent(in) :: text
    type(time_conversion_result_t) :: conv
    integer(ik) :: yr, mo, dy, hr, mn
    real(rk) :: sec
    integer :: io
    sec = 0.0_rk
    read(text, '(I4,1X,I2,1X,I2,1X,I2,1X,I2,1X)', iostat=io) yr, mo, dy, hr, mn
    if (io == 0 .and. len_trim(text) >= 19) read(text(18:len_trim(text)), *, iostat=io) sec
    if (io /= 0 .or. len_trim(text) < 19) then
      conv%has_value = .false.
      return
    end if
    conv = utc_from_calendar(yr, mo, dy, hr, mn, sec)
  end function parse_iso_utc_epoch

  subroutine load_stations_unified_csv(path, stations)
    character(len=*), intent(in) :: path
    type(apsis_station_t), allocatable, intent(out) :: stations(:)
    integer(ik) :: u, ios, n, cap, c1, c2, c3, c4
    character(len=512) :: line
    type(apsis_station_t), allocatable :: tmp(:)

    open(newunit=u, file=trim(path), status='old', action='read', iostat=ios)
    if (ios /= 0) call fail_obs('cannot open stations csv: ' // trim(path))
    cap = 64_ik
    n = 0_ik
    allocate(stations(cap))
    do
      read(u, '(A)', iostat=ios) line
      if (ios /= 0) exit
      if (len_trim(line) == 0 .or. line(1:1) == '#' .or. index(line, 'code,') == 1) cycle
      c1 = index(line, ',')
      c2 = c1 + index(line(c1 + 1:), ',')
      c3 = c2 + index(line(c2 + 1:), ',')
      c4 = c3 + index(line(c3 + 1:), ',')
      if (c1 <= 1 .or. c2 <= c1 .or. c3 <= c2) call fail_obs('bad station line: ' // trim(line))
      n = n + 1_ik
      if (n > cap) then
        allocate(tmp(2_ik * cap))
        tmp(1:cap) = stations
        call move_alloc(tmp, stations)
        cap = 2_ik * cap
      end if
      stations(n) = apsis_station_t()
      stations(n)%code = adjustl(trim(line(1:c1 - 1)))
      read(line(c1 + 1:c2 - 1), *) stations(n)%itrs(1)
      read(line(c2 + 1:c3 - 1), *) stations(n)%itrs(2)
      if (c4 > c3) then
        read(line(c3 + 1:c4 - 1), *) stations(n)%itrs(3)
      else
        read(line(c3 + 1:), *) stations(n)%itrs(3)
      end if
    end do
    close(u)
    allocate(tmp(n))
    if (n > 0_ik) tmp = stations(1:n)
    call move_alloc(tmp, stations)
  end subroutine load_stations_unified_csv

  subroutine load_slr_monument_catalog(coord_manifest, disc_manifest, ecc_manifest, cat, ok, msg)
    character(len=*), intent(in) :: coord_manifest, disc_manifest, ecc_manifest
    type(apsis_slr_station_catalog_t), intent(out) :: cat
    logical, intent(out) :: ok
    character(len=*), intent(out) :: msg

    type(station_catalog_result_t) :: sc_res
    type(reference_data_result_t) :: verified
    type(sinex_ecc_entry_t) :: row
    type(sinex_ecc_entry_t), allocatable :: tmp(:)
    character(len=512) :: line
    character(len=16) :: first_s, last_s, frame_s
    character(len=1) :: tech
    integer(ik) :: u, ios, sol, cap, n
    logical :: inside, seen_hdr, seen_end

    ok = .false.
    msg = ''
    sc_res = load_itrf_ssc_catalog(trim(coord_manifest), trim(disc_manifest))
    if (.not. sc_res%has_value) then
      msg = 'ITRF catalog load failed: ' // trim(sc_res%status%message)
      return
    end if
    verified = load_verified_reference_data(trim(ecc_manifest), 'sinex-site-eccentricity-xyz')
    if (.not. verified%has_value) then
      msg = 'eccentricity manifest failed: ' // trim(verified%status%message)
      return
    end if
    open(newunit=u, file=verified%value%path, status='old', action='read', iostat=ios)
    if (ios /= 0) then
      msg = 'cannot open eccentricity file'
      return
    end if
    cap = 512_ik
    n = 0_ik
    allocate(cat%instruments(cap))
    inside = .false.; seen_hdr = .false.; seen_end = .false.
    do
      read(u, '(A)', iostat=ios) line
      if (ios < 0) exit
      if (ios /= 0) then
        close(u); msg = 'read error in eccentricity file'; return
      end if
      if (index(line, '%=SNX 2.02 ') == 1) seen_hdr = .true.
      if (index(line, '%ENDSNX') == 1) seen_end = .true.
      if (trim(line) == '+SITE/ECCENTRICITY') then
        inside = .true.; cycle
      else if (trim(line) == '-SITE/ECCENTRICITY') then
        inside = .false.; cycle
      end if
      if (.not. inside .or. len_trim(line) == 0 .or. line(1:1) == '*') cycle
      row = sinex_ecc_entry_t()
      read(line(:45), *, iostat=ios) row%code, row%point, sol, tech, first_s, last_s, frame_s
      if (ios == 0) read(line(46:72), '(3F9.4)', iostat=ios) row%offset_m
      if (ios == 0) read(line(73:), *, iostat=ios) row%system_id
      if (ios /= 0 .or. frame_s /= 'XYZ') cycle
      row%first = parse_sinex_epoch(trim(first_s), .true.)
      row%last = parse_sinex_epoch(trim(last_s), .true.)
      if (row%first%status%code /= status_ok .or. row%last%status%code /= status_ok) cycle
      n = n + 1_ik
      if (n > cap) then
        allocate(tmp(2_ik * cap)); tmp(1:cap) = cat%instruments; call move_alloc(tmp, cat%instruments); cap = 2_ik * cap
      end if
      cat%instruments(n) = row
    end do
    close(u)
    if (.not. seen_hdr .or. .not. seen_end .or. n == 0_ik) then
      msg = 'incomplete SINEX eccentricity file'; return
    end if
    allocate(tmp(n)); tmp = cat%instruments(1:n); call move_alloc(tmp, cat%instruments)
    cat%monuments = sc_res%value
    cat%ready = .true.
    ok = .true.
  end subroutine load_slr_monument_catalog

  subroutine resolve_slr_station_itrs(cat, pad, sys_str, occ_str, epoch_tt, pos_m, ok, msg)
    type(apsis_slr_station_catalog_t), intent(in) :: cat
    character(len=*), intent(in) :: pad, sys_str, occ_str
    type(epoch_t), intent(in) :: epoch_tt
    real(rk), intent(out) :: pos_m(3)
    logical, intent(out) :: ok
    character(len=*), intent(out) :: msg
    type(station_state_result_t) :: mon
    integer :: pad_n, sys_n, occ_n, sys_id, ios, j, sel, matches
    real(rk) :: d_s

    ok = .false.; pos_m = 0.0_rk; msg = ''
    read(pad, *, iostat=ios) pad_n
    if (ios /= 0) then; msg = 'bad pad'; return; end if
    read(sys_str, *, iostat=ios) sys_n
    if (ios /= 0) then; msg = 'bad sys'; return; end if
    read(occ_str, *, iostat=ios) occ_n
    if (ios /= 0) then; msg = 'bad occ'; return; end if
    sys_id = 10000 * pad_n + 100 * sys_n + occ_n
    sel = 0; matches = 0
    do j = 1, size(cat%instruments)
      if (cat%instruments(j)%system_id /= sys_id .or. cat%instruments(j)%code /= pad(1:4)) cycle
      if (.not. cat%instruments(j)%first%open_bound) then
        d_s = ((epoch_tt%jd%part1 - cat%instruments(j)%first%tt%jd%part1) + &
               (epoch_tt%jd%part2 - cat%instruments(j)%first%tt%jd%part2)) * 86400.0_rk
        if (d_s < 0.0_rk) cycle
      end if
      if (.not. cat%instruments(j)%last%open_bound) then
        d_s = ((epoch_tt%jd%part1 - cat%instruments(j)%last%tt%jd%part1) + &
               (epoch_tt%jd%part2 - cat%instruments(j)%last%tt%jd%part2)) * 86400.0_rk
        if (d_s >= 1.0_rk) cycle
      end if
      matches = matches + 1; sel = j
    end do
    if (matches /= 1) then
      msg = 'no unique SINEX eccentricity for ' // trim(pad); return
    end if
    mon = station_state_at_tt(cat%monuments, pad(1:4), cat%instruments(sel)%point, epoch_tt)
    if (.not. mon%has_value) then
      msg = trim(mon%status%message); return
    end if
    pos_m = mon%position_m + cat%instruments(sel)%offset_m
    ok = .true.
  end subroutine resolve_slr_station_itrs

  integer(ik) function find_station_idx(stations, code) result(idx)
    type(apsis_station_t), intent(in) :: stations(:)
    character(len=*), intent(in) :: code
    integer(ik) :: j
    idx = 0_ik
    do j = 1_ik, size(stations, kind=ik)
      if (trim(stations(j)%code) == trim(code)) then
        idx = j
        return
      end if
    end do
  end function find_station_idx

  subroutine load_obs_unified_csv(path, stations, obs)
    character(len=*), intent(in) :: path
    type(apsis_station_t), intent(in) :: stations(:)
    type(apsis_obs_t), allocatable, intent(out) :: obs(:)
    integer(ik) :: u, ios, n, cap, nf, sep_pos
    character(len=512) :: line, f(22), typ, conv_s, sta1_s, sta2_s
    type(apsis_obs_t), allocatable :: tmp(:)
    logical :: header_seen, is_gnss_kind, is_vlbi_kind, no_media

    open(newunit=u, file=trim(path), status='old', action='read', iostat=ios)
    if (ios /= 0) call fail_obs('cannot open observation csv: ' // trim(path))
    cap = 1024_ik; n = 0_ik; allocate(obs(cap))
    header_seen = .false.
    do
      read(u, '(A)', iostat=ios) line
      if (ios /= 0) exit
      if (len_trim(line) == 0 .or. line(1:1) == '#') cycle
      if (.not. header_seen .and. (index(line, 'utc,') == 1 .or. index(line, 'epoch_utc,') == 1)) then
        header_seen = .true.; cycle
      end if
      call split_csv_fields(line, f, nf)
      if (nf < 8) call fail_obs('bad obs line (need >= 8 cols): ' // trim(line))
      n = n + 1_ik
      if (n > cap) then
        allocate(tmp(2_ik * cap)); tmp(1:cap) = obs; call move_alloc(tmp, obs); cap = 2_ik * cap
      end if
      obs(n) = apsis_obs_t()
      obs(n)%utc = trim(f(1))
      typ = to_upper_str(trim(f(2)))
      conv_s = to_lower_str(trim(f(8)))
      if (nf >= 9 .and. len_trim(f(9)) > 0) obs(n)%group = trim(f(9))

      is_gnss_kind = (index(trim(typ), 'GNSS_') == 1)
      is_vlbi_kind = (trim(typ) == 'VLBI_DELAY' .or. trim(typ) == 'DDOR' .or. trim(typ) == 'VLBI_DELAY_RATE')
      no_media = (index(trim(conv_s), 'no-media') > 0 .or. index(trim(conv_s), 'vacuum') > 0)

      if (is_gnss_kind) then
        obs(n)%gnss_sv_id = adjustl(trim(f(3)))
      else
        sep_pos = index(f(3), '/')
        if (sep_pos == 0) sep_pos = index(f(3), ';')
        if (sep_pos > 0) then
          sta1_s = adjustl(trim(f(3)(1:sep_pos - 1)))
          sta2_s = adjustl(trim(f(3)(sep_pos + 1:)))
        else
          sta1_s = adjustl(trim(f(3)))
          sta2_s = ''
        end if
        obs(n)%station_idx = find_station_idx(stations, sta1_s)
        if (obs(n)%station_idx == 0_ik) call fail_obs('unknown station: ' // trim(sta1_s))
        obs(n)%sta_itrs = stations(obs(n)%station_idx)%itrs
        if (len_trim(sta2_s) > 0) then
          obs(n)%station2_idx = find_station_idx(stations, sta2_s)
          if (obs(n)%station2_idx == 0_ik) call fail_obs('unknown secondary station: ' // trim(sta2_s))
          obs(n)%sta2_itrs = stations(obs(n)%station2_idx)%itrs
        end if
      end if

      obs(n)%media = obs_media_none
      select case (trim(typ))
      case ('RADEC')
        obs(n)%kind = obs_kind_radec
        obs(n)%path_mode = obs_path_one_way
        obs(n)%n_rows = 2_ik
        obs(n)%two_way = .false.
        read(f(4), *) obs(n)%val(1)
        read(f(5), *) obs(n)%val(2)
        read(f(6), *) obs(n)%sigma(1)
        read(f(7), *) obs(n)%sigma(2)
        obs(n)%is_gcrs = (trim(conv_s) == 'gcrs' .or. trim(conv_s) == 'gcrf')
      case ('AZEL')
        obs(n)%kind = obs_kind_azel
        obs(n)%path_mode = obs_path_one_way
        obs(n)%n_rows = 2_ik
        obs(n)%two_way = .false.
        read(f(4), *) obs(n)%val(1)
        read(f(5), *) obs(n)%val(2)
        read(f(6), *) obs(n)%sigma(1)
        read(f(7), *) obs(n)%sigma(2)
      case ('RANGE', 'SLR', 'USB_RANGE', 'UXB_RANGE', 'RADIO_RANGE')
        obs(n)%kind = obs_kind_range
        obs(n)%n_rows = 1_ik
        read(f(4), *) obs(n)%val(1)
        read(f(6), *) obs(n)%sigma(1)
        if (index(trim(conv_s), 'one-way') > 0) then
          obs(n)%path_mode = obs_path_one_way
        else if (index(trim(conv_s), 'three-way') > 0 .or. index(trim(conv_s), '3-way') > 0 .or. &
            obs(n)%station2_idx > 0_ik) then
          obs(n)%path_mode = obs_path_three_way
          if (obs(n)%station2_idx == 0_ik) obs(n)%station2_idx = obs(n)%station_idx
        else
          obs(n)%path_mode = obs_path_two_way
        end if
        obs(n)%two_way = (obs(n)%path_mode /= obs_path_one_way)
        if (trim(typ) == 'SLR' .or. index(trim(conv_s), 'optical') > 0 .or. &
            index(trim(conv_s), 'slr') > 0) then
          obs(n)%media = obs_media_optical
        else if (trim(typ) == 'USB_RANGE' .or. trim(typ) == 'UXB_RANGE' .or. &
            trim(typ) == 'RADIO_RANGE' .or. index(trim(conv_s), 'radio') > 0 .or. &
            index(trim(conv_s), 'usb') > 0 .or. index(trim(conv_s), 'uxb') > 0) then
          if (.not. no_media) obs(n)%media = obs_media_radio
        end if
        if (trim(typ) == 'UXB_RANGE' .or. index(trim(conv_s), 'uxb') > 0) obs(n)%turnaround_ratio = 880.0_rk / 749.0_rk
        if (trim(typ) == 'USB_RANGE' .or. index(trim(conv_s), 'usb') > 0) obs(n)%turnaround_ratio = 240.0_rk / 221.0_rk
      case ('RANGE_RATE', 'DOPPLER', 'USB_DOPPLER', 'UXB_DOPPLER', 'USB_RANGE_RATE', 'UXB_RANGE_RATE')
        obs(n)%kind = obs_kind_range_rate
        obs(n)%n_rows = 1_ik
        read(f(4), *) obs(n)%val(1)
        read(f(6), *) obs(n)%sigma(1)
        if (index(trim(conv_s), 'one-way') > 0) then
          obs(n)%path_mode = obs_path_one_way
        else if (index(trim(conv_s), 'three-way') > 0 .or. index(trim(conv_s), '3-way') > 0 .or. &
            obs(n)%station2_idx > 0_ik) then
          obs(n)%path_mode = obs_path_three_way
          if (obs(n)%station2_idx == 0_ik) obs(n)%station2_idx = obs(n)%station_idx
        else
          obs(n)%path_mode = obs_path_two_way
        end if
        obs(n)%two_way = (obs(n)%path_mode /= obs_path_one_way)
        if (index(trim(typ), 'USB') > 0 .or. index(trim(typ), 'UXB') > 0 .or. &
            index(trim(conv_s), 'radio') > 0 .or. index(trim(conv_s), 'usb') > 0 .or. &
            index(trim(conv_s), 'uxb') > 0) then
          if (.not. no_media) obs(n)%media = obs_media_radio
        end if
        if (index(trim(typ), 'UXB') > 0 .or. index(trim(conv_s), 'uxb') > 0) obs(n)%turnaround_ratio = 880.0_rk / 749.0_rk
        if (index(trim(typ), 'USB') > 0 .or. index(trim(conv_s), 'usb') > 0) obs(n)%turnaround_ratio = 240.0_rk / 221.0_rk
      case ('VLBI_DELAY', 'DDOR')
        if (obs(n)%station2_idx == 0_ik) call fail_obs('VLBI_DELAY requires two stations STA1/STA2 in col 3')
        obs(n)%kind = obs_kind_vlbi_delay
        obs(n)%path_mode = obs_path_one_way
        obs(n)%two_way = .false.
        obs(n)%n_rows = 1_ik
        obs(n)%is_ddor = (trim(typ) == 'DDOR' .or. index(trim(conv_s), 'ddor') > 0)
        if (.not. no_media) obs(n)%media = obs_media_radio
        read(f(4), *) obs(n)%val(1)
        read(f(6), *) obs(n)%sigma(1)
      case ('VLBI_DELAY_RATE')
        if (obs(n)%station2_idx == 0_ik) call fail_obs('VLBI_DELAY_RATE requires two stations STA1/STA2 in col 3')
        obs(n)%kind = obs_kind_vlbi_delay_rate
        obs(n)%path_mode = obs_path_one_way
        obs(n)%two_way = .false.
        obs(n)%n_rows = 1_ik
        if (.not. no_media) obs(n)%media = obs_media_radio
        read(f(4), *) obs(n)%val(1)
        read(f(6), *) obs(n)%sigma(1)
      case ('GNSS_PR', 'GNSS_PSEUDORANGE')
        obs(n)%kind = obs_kind_gnss_pr
        obs(n)%path_mode = obs_path_one_way
        obs(n)%two_way = .false.
        obs(n)%n_rows = 1_ik
        if (.not. no_media) obs(n)%media = obs_media_radio
        read(f(4), *) obs(n)%val(1)
        read(f(6), *) obs(n)%sigma(1)
      case ('GNSS_CP', 'GNSS_CARRIER_PHASE')
        obs(n)%kind = obs_kind_gnss_cp
        obs(n)%path_mode = obs_path_one_way
        obs(n)%two_way = .false.
        obs(n)%n_rows = 1_ik
        if (.not. no_media) obs(n)%media = obs_media_radio
        read(f(4), *) obs(n)%val(1)
        read(f(6), *) obs(n)%sigma(1)
      case ('GNSS_DOPPLER')
        obs(n)%kind = obs_kind_gnss_doppler
        obs(n)%path_mode = obs_path_one_way
        obs(n)%two_way = .false.
        obs(n)%n_rows = 1_ik
        if (.not. no_media) obs(n)%media = obs_media_radio
        read(f(4), *) obs(n)%val(1)
        read(f(6), *) obs(n)%sigma(1)
      case default
        call fail_obs('unsupported observation type: ' // trim(typ))
      end select

      ! Optional extended columns (10..20):
      ! 10..13: pressure_hpa, temp_k, rh_pct, wavelength_nm
      ! 14..15: com_offset_m, count_time_s
      ! 16..20: carrier_freq_hz, vtec_tecu, turnaround_ratio, transponder_delay_s, vtec2_tecu
      if (nf >= 12 .and. len_trim(f(10)) > 0 .and. len_trim(f(11)) > 0 .and. len_trim(f(12)) > 0) then
        read(f(10), *) obs(n)%pressure_hpa
        read(f(11), *) obs(n)%temp_k
        read(f(12), *) obs(n)%rh_pct
        obs(n)%has_met = .true.
      end if
      if (nf >= 13 .and. len_trim(f(13)) > 0) read(f(13), *) obs(n)%wavelength_nm
      if (nf >= 14 .and. len_trim(f(14)) > 0) read(f(14), *) obs(n)%com_offset_m
      if (nf >= 15 .and. len_trim(f(15)) > 0) read(f(15), *) obs(n)%count_time_s
      if (nf >= 16 .and. len_trim(f(16)) > 0) read(f(16), *) obs(n)%carrier_freq_hz
      if (nf >= 17 .and. len_trim(f(17)) > 0) read(f(17), *) obs(n)%vtec_tecu
      if (nf >= 18 .and. len_trim(f(18)) > 0) then
        read(f(18), *) obs(n)%turnaround_ratio
      end if
      if (nf >= 19 .and. len_trim(f(19)) > 0) read(f(19), *) obs(n)%transponder_delay_s
      if (nf >= 20 .and. len_trim(f(20)) > 0) read(f(20), *) obs(n)%vtec2_tecu
    end do
    close(u)
    allocate(tmp(n))
    if (n > 0_ik) tmp = obs(1:n)
    call move_alloc(tmp, obs)
  end subroutine load_obs_unified_csv

  subroutine load_apsis_gnss_context(sp3_path, clk_path, ctx, ok, msg, &
      antex_path_opt, ionosphere_free_opt, use_windup_opt, rx_antex_path_opt, rx_type_opt, &
      rx_axes_opt)
    character(len=*), intent(in) :: sp3_path, clk_path
    type(apsis_gnss_context_t), intent(out) :: ctx
    logical, intent(out) :: ok
    character(len=*), intent(out) :: msg
    character(len=*), intent(in), optional :: antex_path_opt, rx_antex_path_opt, rx_type_opt
    logical, intent(in), optional :: ionosphere_free_opt, use_windup_opt
    real(rk), intent(in), optional :: rx_axes_opt(3, 3)
    logical :: atx_ok
    character(len=256) :: atx_msg

    ok = .false.; msg = ''
    ctx = apsis_gnss_context_t()
    if (present(ionosphere_free_opt)) ctx%ionosphere_free = ionosphere_free_opt
    if (present(use_windup_opt)) ctx%use_phase_windup = use_windup_opt
    if (present(rx_axes_opt)) ctx%rx_axes_body = rx_axes_opt
    if (len_trim(sp3_path) == 0) then
      msg = 'GNSS observations require gnss_sp3_file'
      return
    end if
    ctx%sp3 = parse_gnss_sp3_file(trim(sp3_path))
    if (.not. ctx%sp3%has_value) then
      msg = 'SP3 load failed: ' // trim(ctx%sp3%status%message)
      return
    end if
    ctx%has_sp3 = .true.
    if (len_trim(clk_path) > 0) then
      ctx%clk = parse_rinex_clock_file(trim(clk_path))
      if (.not. ctx%clk%has_value) then
        msg = 'RINEX CLK load failed: ' // trim(ctx%clk%status%message)
        return
      end if
      ctx%has_clk = .true.
    end if
    if (present(antex_path_opt)) then
      if (len_trim(antex_path_opt) > 0) then
        call load_gnss_antex_satellites(trim(antex_path_opt), ctx%antex, atx_ok, atx_msg)
        if (.not. atx_ok) then
          msg = 'ANTEX load failed: ' // trim(atx_msg)
          return
        end if
        ctx%has_antex = .true.
      end if
    end if
    if (present(rx_antex_path_opt) .and. present(rx_type_opt)) then
      if (len_trim(rx_antex_path_opt) > 0 .and. len_trim(rx_type_opt) > 0) then
        call load_gnss_rx_antenna(trim(rx_antex_path_opt), trim(rx_type_opt), ctx%rx_antenna, atx_ok, atx_msg)
        if (.not. atx_ok) then
          msg = 'receiver ANTEX load failed: ' // trim(atx_msg)
          return
        end if
        ctx%has_rx_antenna = .true.
      end if
    end if
    ok = .true.
  end subroutine load_apsis_gnss_context

  subroutine load_obs_native_rinex3(rinex_path, ionosphere_free, use_doppler, sigma_pr, &
      sigma_cp, sigma_dop_hz, obs, ok, msg, osb_path_opt)
    character(len=*), intent(in) :: rinex_path
    logical, intent(in) :: ionosphere_free, use_doppler
    real(rk), intent(in) :: sigma_pr, sigma_cp, sigma_dop_hz
    type(apsis_obs_t), allocatable, intent(out) :: obs(:)
    logical, intent(out) :: ok
    character(len=*), intent(out) :: msg
    character(len=*), intent(in), optional :: osb_path_opt

    type(rinex3_parse_options_t) :: ropt
    type(rinex3_parse_result_t) :: rres
    type(gnss_osb_catalog_t) :: osb_cat
    type(apsis_obs_t), allocatable :: tmp(:)
    type(time_conversion_result_t) :: c_tai, c_utc
    integer(ik) :: n_rec, i, j, k, n_out, cap, pass_no, idx1, idx2
    logical, allocatable :: used(:)
    real(rk) :: t_i, t_j, f1, f2, f1_2, f2_2, denom_if, val_if, v1_corr, v2_corr, b1_m, b2_m, jd_utc
    character(len=16) :: sv_i, sv_j
    character(len=16), allocatable :: cp_sv(:)
    real(rk), allocatable :: cp_last_t(:), pr_last_t(:), pr_last_val(:), cp_last_amb(:)
    real(rk), allocatable :: pr_last_c1(:), pr_last_c2(:)
    integer(ik), allocatable :: cp_pass(:)
    logical, allocatable :: cp_has_amb(:), pr_last_has_osb(:)
    real(rk) :: cur_amb
    logical :: slip_detected, has_osb, f1_ok, f2_ok, pair_has_osb
    integer(ik) :: n_sv_pass, sv_idx
    type(calendar_result_t) :: cal

    ok = .false.; msg = ''
    has_osb = .false.
    if (present(osb_path_opt)) then
      if (len_trim(osb_path_opt) > 0) then
        call load_gnss_osb_file(trim(osb_path_opt), osb_cat, f1_ok, msg)
        if (.not. f1_ok) return
        has_osb = .true.
      end if
    end if
    ropt%receiver_id = 'GNSS_RX'
    if (sigma_pr > 0.0_rk) ropt%sigma_pseudorange_m = sigma_pr
    if (sigma_cp > 0.0_rk) ropt%sigma_carrier_phase_m = sigma_cp
    if (sigma_dop_hz > 0.0_rk) ropt%sigma_doppler_hz = sigma_dop_hz
    rres = parse_rinex3_file(trim(rinex_path), ropt)
    if (.not. rres%has_value) then
      msg = 'RINEX 3 parse failed: ' // trim(rres%status%message)
      return
    end if
    n_rec = size(rres%value%records, kind=ik)
    if (n_rec == 0_ik) then
      msg = 'RINEX 3 file contains 0 records'
      return
    end if

    allocate(used(n_rec))
    used = .false.
    cap = n_rec
    allocate(obs(cap))
    n_out = 0_ik

    ! Pass tracker for continuous carrier-phase ambiguity groups per SV
    allocate(cp_sv(128), cp_last_t(128), cp_pass(128), pr_last_t(128), pr_last_val(128), &
        cp_last_amb(128), cp_has_amb(128), pr_last_c1(128), pr_last_c2(128), pr_last_has_osb(128))
    cp_sv = ''; cp_last_t = -1.0e30_rk; cp_pass = 0_ik
    pr_last_t = -1.0e30_rk; pr_last_val = 0.0_rk; cp_last_amb = 0.0_rk; cp_has_amb = .false.
    pr_last_c1 = 0.0_rk; pr_last_c2 = 0.0_rk; pr_last_has_osb = .false.
    n_sv_pass = 0_ik

    do i = 1_ik, n_rec
      if (used(i)) cycle
      associate(ri => rres%value%records(i))
        if (ri%kind /= observation_kind_gnss_pseudorange .and. &
            ri%kind /= observation_kind_gnss_carrier_phase .and. &
            (ri%kind /= observation_kind_gnss_doppler .or. .not. use_doppler)) then
          used(i) = .true.
          cycle
        end if

        t_i = (ri%epoch_utc%jd%part1 + ri%epoch_utc%jd%part2) * 86400.0_rk
        sv_i = adjustl(trim(ri%identity%target_id))

        idx2 = 0_ik
        if (ionosphere_free .and. (ri%kind == observation_kind_gnss_pseudorange .or. &
            ri%kind == observation_kind_gnss_carrier_phase)) then
          ! Prefer P-code (C1W/L1W) + L2 (C2W/L2W) when multiple L1 codes exist at the same epoch/SV,
          ! and never fall back to single-frequency records in ionosphere-free mode.
          idx1 = i
          idx2 = 0_ik
          do j = i + 1_ik, n_rec
            if (used(j)) cycle
            associate(rj => rres%value%records(j))
              t_j = (rj%epoch_utc%jd%part1 + rj%epoch_utc%jd%part2) * 86400.0_rk
              if (abs(t_j - t_i) > 1.0e-3_rk) exit
              sv_j = adjustl(trim(rj%identity%target_id))
              if (sv_j /= sv_i .or. rj%kind /= ri%kind) cycle
              if (abs(rj%carrier_frequency_hz - ri%carrier_frequency_hz) <= 1.0e6_rk) then
                ! Same band: prefer W-tracking (P1/L1W) to match IGS clock convention (zero C1C-P1 DCB)
                if (len_trim(rj%identity%source_id) >= 3) then
                  if (rj%identity%source_id(3:3) == 'W') idx1 = j
                end if
              else if (rj%carrier_frequency_hz > 0.0_rk .and. ri%carrier_frequency_hz > 0.0_rk) then
                if (idx2 == 0_ik) then
                  idx2 = j
                else if (len_trim(rj%identity%source_id) >= 3) then
                  if (rj%identity%source_id(3:3) == 'W') idx2 = j
                end if
              end if
            end associate
          end do
          ! Mark all same-epoch, same-SV, same-kind records as consumed so redundant codes never leak
          used(i) = .true.
          do j = i + 1_ik, n_rec
            if (used(j)) cycle
            associate(rj => rres%value%records(j))
              t_j = (rj%epoch_utc%jd%part1 + rj%epoch_utc%jd%part2) * 86400.0_rk
              if (abs(t_j - t_i) > 1.0e-3_rk) exit
              sv_j = adjustl(trim(rj%identity%target_id))
              if (sv_j == sv_i .and. rj%kind == ri%kind) used(j) = .true.
            end associate
          end do
          if (idx2 == 0_ik) cycle
          f1 = rres%value%records(idx1)%carrier_frequency_hz
          f2 = rres%value%records(idx2)%carrier_frequency_hz
          v1_corr = rres%value%records(idx1)%value
          v2_corr = rres%value%records(idx2)%value
          pair_has_osb = .false.
          if (has_osb) then
            jd_utc = ri%epoch_utc%jd%part1 + ri%epoch_utc%jd%part2
            call lookup_gnss_osb_m(osb_cat, sv_i, rres%value%records(idx1)%identity%source_id, &
                jd_utc, b1_m, f1_ok)
            call lookup_gnss_osb_m(osb_cat, sv_i, rres%value%records(idx2)%identity%source_id, &
                jd_utc, b2_m, f2_ok)
            if (f1_ok .and. f2_ok) then
              v1_corr = v1_corr - b1_m
              v2_corr = v2_corr - b2_m
              pair_has_osb = .true.
            end if
          end if
          f1_2 = f1 * f1; f2_2 = f2 * f2
          denom_if = f1_2 - f2_2
          val_if = (f1_2 * v1_corr - f2_2 * v2_corr) / denom_if
        else
          idx1 = i
          f1 = ri%carrier_frequency_hz; f2 = 0.0_rk
          v1_corr = ri%value; v2_corr = 0.0_rk
          pair_has_osb = .false.
          if (has_osb) then
            jd_utc = ri%epoch_utc%jd%part1 + ri%epoch_utc%jd%part2
            call lookup_gnss_osb_m(osb_cat, sv_i, ri%identity%source_id, jd_utc, b1_m, f1_ok)
            if (f1_ok) v1_corr = v1_corr - b1_m
          end if
          val_if = v1_corr
          used(i) = .true.
        end if

        n_out = n_out + 1_ik
        if (n_out > cap) then
          allocate(tmp(2_ik * cap)); tmp(1:cap) = obs; call move_alloc(tmp, obs); cap = 2_ik * cap
        end if
        obs(n_out) = apsis_obs_t()
        obs(n_out)%utc_epoch = ri%epoch_utc
        cal = utc_to_calendar(ri%epoch_utc, 3_ik)
        write(obs(n_out)%utc, '(I4.4,"-",I2.2,"-",I2.2,"T",I2.2,":",I2.2,":",I2.2,".",I3.3)') &
            cal%year, cal%month, cal%day, cal%hour, cal%minute, cal%second, cal%fraction
        obs(n_out)%gnss_sv_id = sv_i
        obs(n_out)%path_mode = obs_path_one_way
        obs(n_out)%two_way = .false.
        obs(n_out)%n_rows = 1_ik
        obs(n_out)%media = obs_media_radio
        obs(n_out)%carrier_freq_hz = ri%carrier_frequency_hz
        obs(n_out)%f1_hz = f1
        obs(n_out)%f2_hz = f2

        if (ri%kind == observation_kind_gnss_pseudorange) then
          obs(n_out)%kind = obs_kind_gnss_pr
          obs(n_out)%val(1) = val_if
          obs(n_out)%sigma(1) = merge(sigma_pr, ri%sigma, sigma_pr > 0.0_rk)
          obs(n_out)%group = 'GNSS_PR_' // trim(sv_i)
          sv_idx = 0_ik
          do k = 1_ik, n_sv_pass
            if (cp_sv(k) == sv_i) then
              sv_idx = k; exit
            end if
          end do
          if (sv_idx == 0_ik) then
            n_sv_pass = n_sv_pass + 1_ik
            sv_idx = n_sv_pass
            cp_sv(sv_idx) = sv_i
            cp_pass(sv_idx) = 0_ik
          end if
          pr_last_t(sv_idx) = t_i
          pr_last_val(sv_idx) = val_if
          pr_last_c1(sv_idx) = v1_corr
          pr_last_c2(sv_idx) = v2_corr
          pr_last_has_osb(sv_idx) = pair_has_osb
        else if (ri%kind == observation_kind_gnss_carrier_phase) then
          obs(n_out)%kind = obs_kind_gnss_cp
          obs(n_out)%val(1) = val_if
          obs(n_out)%sigma(1) = merge(sigma_cp, ri%sigma, sigma_cp > 0.0_rk)
          sv_idx = 0_ik
          do k = 1_ik, n_sv_pass
            if (cp_sv(k) == sv_i) then
              sv_idx = k; exit
            end if
          end do
          if (sv_idx == 0_ik) then
            n_sv_pass = n_sv_pass + 1_ik
            sv_idx = n_sv_pass
            cp_sv(sv_idx) = sv_i
            cp_pass(sv_idx) = 1_ik
          else if (cp_pass(sv_idx) == 0_ik) then
            cp_pass(sv_idx) = 1_ik
          else
            slip_detected = ((t_i - cp_last_t(sv_idx)) > 900.0_rk .or. &
                iand(rres%value%records(idx1)%quality_flags, 1_ik) /= 0_ik .or. &
                (idx2 > 0_ik .and. iand(rres%value%records(idx2)%quality_flags, 1_ik) /= 0_ik))
            if (.not. slip_detected .and. abs(t_i - pr_last_t(sv_idx)) < 1.0e-3_rk .and. &
                cp_has_amb(sv_idx)) then
              cur_amb = val_if - pr_last_val(sv_idx)
              if (abs(cur_amb - cp_last_amb(sv_idx)) > 10.0_rk) slip_detected = .true.
            end if
            if (slip_detected) then
              cp_pass(sv_idx) = cp_pass(sv_idx) + 1_ik
              cp_has_amb(sv_idx) = .false.
            end if
          end if
          if (abs(t_i - pr_last_t(sv_idx)) < 1.0e-3_rk) then
            cp_last_amb(sv_idx) = val_if - pr_last_val(sv_idx)
            cp_has_amb(sv_idx) = .true.
            if (pair_has_osb .and. pr_last_has_osb(sv_idx) .and. f1 > f2 .and. f2 > 0.0_rk) then
              obs(n_out)%mw_cyc = form_melbourne_wubbena_cyc( &
                  v1_corr, v2_corr, pr_last_c1(sv_idx), pr_last_c2(sv_idx), f1, f2)
              obs(n_out)%has_mw = .true.
            end if
          end if
          cp_last_t(sv_idx) = t_i
          write(obs(n_out)%group, '("GNSS_AMB_",A,"_",I0)') trim(sv_i), cp_pass(sv_idx)
        else
          obs(n_out)%kind = obs_kind_gnss_doppler
          if (ri%carrier_frequency_hz <= 0.0_rk) then
            n_out = n_out - 1_ik
            cycle
          end if
          obs(n_out)%val(1) = -val_if * (apsis_c_light / ri%carrier_frequency_hz)
          obs(n_out)%sigma(1) = merge(sigma_dop_hz, ri%sigma, sigma_dop_hz > 0.0_rk) * &
              (apsis_c_light / ri%carrier_frequency_hz)
          obs(n_out)%group = 'GNSS_DOP_' // trim(sv_i)
        end if
      end associate
    end do

    allocate(tmp(n_out))
    if (n_out > 0_ik) tmp = obs(1:n_out)
    call move_alloc(tmp, obs)
    if (n_out == 0_ik) then
      msg = 'no usable GNSS PR/CP/DOP records found in ' // trim(rinex_path)
      return
    end if
    ok = .true.
  end subroutine load_obs_native_rinex3

  subroutine append_apsis_obs(obs, extra)
    type(apsis_obs_t), allocatable, intent(inout) :: obs(:)
    type(apsis_obs_t), intent(in) :: extra(:)
    type(apsis_obs_t), allocatable :: combined(:)
    integer(ik) :: n1, n2
    n2 = size(extra, kind=ik)
    if (n2 == 0_ik) return
    if (.not. allocated(obs)) then
      allocate(obs(n2))
      obs = extra
      return
    end if
    n1 = size(obs, kind=ik)
    allocate(combined(n1 + n2))
    if (n1 > 0_ik) combined(1:n1) = obs
    combined(n1 + 1_ik:n1 + n2) = extra
    call move_alloc(combined, obs)
  end subroutine append_apsis_obs

  subroutine split_group_list(text, items, count)
    character(len=*), intent(in) :: text
    character(len=*), allocatable, intent(out) :: items(:)
    integer(ik), intent(out) :: count
    integer(ik) :: s, p, l, cap
    character(len=64), allocatable :: tmp(:)

    cap = 16_ik; count = 0_ik; allocate(items(cap))
    s = 1_ik
    l = len_trim(text)
    do while (s <= l)
      p = index(text(s:l), ',')
      count = count + 1_ik
      if (count > cap) then
        allocate(tmp(2_ik * cap)); tmp(1:cap) = items; call move_alloc(tmp, items); cap = 2_ik * cap
      end if
      if (p == 0_ik) then
        items(count) = adjustl(trim(text(s:l)))
        exit
      else
        items(count) = adjustl(trim(text(s:s + p - 2_ik)))
        s = s + p
      end if
    end do
    allocate(tmp(count))
    if (count > 0_ik) tmp = items(1:count)
    call move_alloc(tmp, items)
  end subroutine split_group_list

  subroutine add_bias_param(cat, bkind, grp, pid, ref_t, pval, psig)
    type(apsis_obs_bias_catalog_t), intent(inout) :: cat
    integer(ik), intent(in) :: bkind
    character(len=*), intent(in) :: grp, pid
    real(rk), intent(in) :: ref_t, pval, psig
    integer(ik) :: n
    integer(ik), allocatable :: tk(:)
    character(len=64), allocatable :: tg(:), tp(:)
    real(rk), allocatable :: tr(:), tv(:), ts(:)

    n = cat%n_params + 1_ik
    allocate(tk(n), tg(n), tp(n), tr(n), tv(n), ts(n))
    if (cat%n_params > 0_ik) then
      tk(1:cat%n_params) = cat%kinds
      tg(1:cat%n_params) = cat%groups
      tp(1:cat%n_params) = cat%par_ids
      tr(1:cat%n_params) = cat%ref_t_s
      tv(1:cat%n_params) = cat%prior_val
      ts(1:cat%n_params) = cat%prior_sig
    end if
    tk(n) = bkind; tg(n) = trim(grp); tp(n) = trim(pid)
    tr(n) = ref_t; tv(n) = pval; ts(n) = psig
    call move_alloc(tk, cat%kinds)
    call move_alloc(tg, cat%groups)
    call move_alloc(tp, cat%par_ids)
    call move_alloc(tr, cat%ref_t_s)
    call move_alloc(tv, cat%prior_val)
    call move_alloc(ts, cat%prior_sig)
    cat%n_params = n
  end subroutine add_bias_param

  subroutine collect_unique_groups(obs, target_kind, only_non_ddor, out_groups, n_grp)
    type(apsis_obs_t), intent(in) :: obs(:)
    integer(ik), intent(in) :: target_kind
    logical, intent(in) :: only_non_ddor
    character(len=64), allocatable, intent(out) :: out_groups(:)
    integer(ik), intent(out) :: n_grp
    integer(ik) :: i, j, cap
    character(len=64), allocatable :: tmp(:)
    logical :: found

    cap = 16_ik; n_grp = 0_ik; allocate(out_groups(cap))
    do i = 1_ik, size(obs, kind=ik)
      if (target_kind == -1_ik) then
        if (obs(i)%kind /= obs_kind_vlbi_delay .and. obs(i)%kind /= obs_kind_vlbi_delay_rate) cycle
      else
        if (obs(i)%kind /= target_kind) cycle
      end if
      if (only_non_ddor .and. obs(i)%is_ddor) cycle
      found = .false.
      do j = 1_ik, n_grp
        if (out_groups(j) == obs(i)%group) then
          found = .true.; exit
        end if
      end do
      if (.not. found) then
        n_grp = n_grp + 1_ik
        if (n_grp > cap) then
          allocate(tmp(2_ik * cap)); tmp(1:cap) = out_groups; call move_alloc(tmp, out_groups); cap = 2_ik * cap
        end if
        out_groups(n_grp) = obs(i)%group
      end if
    end do
    allocate(tmp(n_grp))
    if (n_grp > 0_ik) tmp = out_groups(1:n_grp)
    call move_alloc(tmp, out_groups)
  end subroutine collect_unique_groups

  subroutine build_obs_bias_catalog(obs, range_bias_groups, doppler_bias_groups, time_bias_groups, &
      vlbi_clock_groups, gnss_clock_mode, estimate_gnss_amb, cat, azel_bias_groups_opt, &
      azel_bias_prior_sigma_opt, stations_opt)
    type(apsis_obs_t), intent(in) :: obs(:)
    character(len=*), intent(in) :: range_bias_groups, doppler_bias_groups, time_bias_groups, &
        vlbi_clock_groups, gnss_clock_mode
    logical, intent(in) :: estimate_gnss_amb
    type(apsis_obs_bias_catalog_t), intent(out) :: cat
    character(len=*), intent(in), optional :: azel_bias_groups_opt
    real(rk), intent(in), optional :: azel_bias_prior_sigma_opt
    type(apsis_station_t), intent(in), optional :: stations_opt(:)

    character(len=64), allocatable :: list(:)
    integer(ik) :: n_obs, n_l, i, j, p_clk0, p_clk1, p_idx, p2_idx
    logical :: has_gnss, has_gnss_dop, match_station
    real(rk) :: t_ref, t_min, t_max, azel_sig
    character(len=512) :: azel_mode
    character(len=64) :: cand_key

    cat = apsis_obs_bias_catalog_t()
    n_obs = size(obs, kind=ik)
    allocate(cat%obs_b1(n_obs), cat%obs_b2(n_obs), cat%obs_b3(n_obs))
    cat%obs_b1 = 0_ik; cat%obs_b2 = 0_ik; cat%obs_b3 = 0_ik

    ! 1. Range biases (RANGE groups)
    if (to_lower_str(trim(adjustl(range_bias_groups))) == 'auto') then
      call collect_unique_groups(obs, obs_kind_range, .false., list, n_l)
    else
      call split_group_list(range_bias_groups, list, n_l)
    end if
    do j = 1_ik, n_l
      call add_bias_param(cat, bias_kind_range, list(j), 'range_bias.' // trim(list(j)), &
          0.0_rk, 0.0_rk, 1.0e5_rk)
      p_idx = cat%n_params
      do i = 1_ik, n_obs
        if (obs(i)%kind == obs_kind_range .and. trim(obs(i)%group) == trim(list(j))) cat%obs_b1(i) = p_idx
      end do
    end do

    ! 2. Doppler / range-rate biases (RANGE_RATE groups)
    if (to_lower_str(trim(adjustl(doppler_bias_groups))) == 'auto') then
      call collect_unique_groups(obs, obs_kind_range_rate, .false., list, n_l)
    else
      call split_group_list(doppler_bias_groups, list, n_l)
    end if
    do j = 1_ik, n_l
      call add_bias_param(cat, bias_kind_range_rate, list(j), 'doppler_bias.' // trim(list(j)), &
          0.0_rk, 0.0_rk, 1.0e3_rk)
      p_idx = cat%n_params
      do i = 1_ik, n_obs
        if (obs(i)%kind == obs_kind_range_rate .and. trim(obs(i)%group) == trim(list(j))) cat%obs_b1(i) = p_idx
      end do
    end do

    ! 3. RADEC time biases
    call split_group_list(time_bias_groups, list, n_l)
    do j = 1_ik, n_l
      call add_bias_param(cat, bias_kind_time, list(j), 'time_bias.' // trim(list(j)), &
          0.0_rk, 0.0_rk, 60.0_rk)
      p_idx = cat%n_params
      do i = 1_ik, n_obs
        if (obs(i)%kind == obs_kind_radec .and. trim(obs(i)%group) == trim(list(j))) cat%obs_b3(i) = p_idx
      end do
    end do

    ! 4. VLBI clock offset + drift per baseline group (auto skips DDOR)
    if (to_lower_str(trim(adjustl(vlbi_clock_groups))) == 'auto') then
      call collect_unique_groups(obs, -1_ik, .true., list, n_l)
    else
      call split_group_list(vlbi_clock_groups, list, n_l)
    end if
    do j = 1_ik, n_l
      t_min = 1.0e30_rk; t_max = -1.0e30_rk
      do i = 1_ik, n_obs
        if ((obs(i)%kind == obs_kind_vlbi_delay .or. obs(i)%kind == obs_kind_vlbi_delay_rate) .and. &
            trim(obs(i)%group) == trim(list(j))) then
          t_min = min(t_min, obs(i)%t_s); t_max = max(t_max, obs(i)%t_s)
        end if
      end do
      if (t_min > t_max) cycle
      t_ref = 0.5_rk * (t_min + t_max)
      call add_bias_param(cat, bias_kind_vlbi_clock, list(j), 'vlbi_clk.' // trim(list(j)), &
          t_ref, 0.0_rk, 1.0e-1_rk)
      p_idx = cat%n_params
      call add_bias_param(cat, bias_kind_vlbi_drift, list(j), 'vlbi_drift.' // trim(list(j)), &
          t_ref, 0.0_rk, 1.0e-6_rk)
      p2_idx = cat%n_params
      do i = 1_ik, n_obs
        if ((obs(i)%kind == obs_kind_vlbi_delay .or. obs(i)%kind == obs_kind_vlbi_delay_rate) .and. &
            trim(obs(i)%group) == trim(list(j))) then
          cat%obs_b1(i) = p_idx
          cat%obs_b2(i) = p2_idx
        end if
      end do
    end do

    ! 5. GNSS receiver clock (polynomial mode) + float carrier-phase ambiguities
    has_gnss = any(obs%kind == obs_kind_gnss_pr .or. obs%kind == obs_kind_gnss_cp .or. &
        obs%kind == obs_kind_gnss_doppler)
    has_gnss_dop = any(obs%kind == obs_kind_gnss_doppler)
    if (has_gnss .and. to_lower_str(trim(adjustl(gnss_clock_mode))) == 'polynomial') then
      t_min = 1.0e30_rk; t_max = -1.0e30_rk
      do i = 1_ik, n_obs
        if (obs(i)%kind >= obs_kind_gnss_pr .and. obs(i)%kind <= obs_kind_gnss_doppler) then
          t_min = min(t_min, obs(i)%t_s); t_max = max(t_max, obs(i)%t_s)
        end if
      end do
      t_ref = 0.5_rk * (t_min + t_max)
      call add_bias_param(cat, bias_kind_gnss_clk0, '__gnss__', 'gnss.rx_clk_m', t_ref, 0.0_rk, 1.0e8_rk)
      p_clk0 = cat%n_params
      p_clk1 = 0_ik
      if ((t_max - t_min) > 1.0_rk .or. has_gnss_dop) then
        call add_bias_param(cat, bias_kind_gnss_clk1, '__gnss__', 'gnss.rx_clk_drift_m_s', t_ref, 0.0_rk, 1.0e4_rk)
        p_clk1 = cat%n_params
      end if
      do i = 1_ik, n_obs
        if (obs(i)%kind >= obs_kind_gnss_pr .and. obs(i)%kind <= obs_kind_gnss_doppler) then
          cat%obs_b1(i) = p_clk0
          cat%obs_b2(i) = p_clk1
        end if
      end do
    end if

    if (has_gnss .and. estimate_gnss_amb) then
      call collect_unique_groups(obs, obs_kind_gnss_cp, .false., list, n_l)
      do j = 1_ik, n_l
        call add_bias_param(cat, bias_kind_gnss_amb, list(j), 'gnss_amb.' // trim(list(j)), &
            0.0_rk, 0.0_rk, 1.0e8_rk)
        p_idx = cat%n_params
        do i = 1_ik, n_obs
          if (obs(i)%kind == obs_kind_gnss_cp .and. trim(obs(i)%group) == trim(list(j))) cat%obs_b3(i) = p_idx
        end do
      end do
    end if

    ! 6. AZEL azimuth (Az*cosEl, arcsec) + elevation (arcsec) biases
    azel_mode = ''
    if (present(azel_bias_groups_opt)) azel_mode = trim(adjustl(azel_bias_groups_opt))
    if (len_trim(azel_mode) > 0) then
      azel_sig = 30.0_rk
      if (present(azel_bias_prior_sigma_opt)) then
        if (azel_bias_prior_sigma_opt > 0.0_rk) azel_sig = azel_bias_prior_sigma_opt
      end if
      match_station = (to_lower_str(trim(azel_mode)) == 'station')
      if (match_station) then
        if (allocated(list)) deallocate(list)
        allocate(list(max(1_ik, n_obs)))
        n_l = 0_ik
        do i = 1_ik, n_obs
          if (obs(i)%kind /= obs_kind_azel) cycle
          if (present(stations_opt) .and. obs(i)%station_idx > 0_ik) then
            cand_key = trim(stations_opt(obs(i)%station_idx)%code)
          else
            write(cand_key, '(A,I0)') 'STA_', obs(i)%station_idx
          end if
          if (len_trim(cand_key) == 0) cycle
          if (any(list(1:n_l) == cand_key)) cycle
          n_l = n_l + 1_ik
          list(n_l) = cand_key
        end do
      else if (to_lower_str(trim(azel_mode)) == 'auto' .or. to_lower_str(trim(azel_mode)) == 'group') then
        call collect_unique_groups(obs, obs_kind_azel, .false., list, n_l)
      else
        call split_group_list(azel_mode, list, n_l)
      end if
      do j = 1_ik, n_l
        call add_bias_param(cat, bias_kind_azel_az, list(j), 'az_bias.' // trim(list(j)), &
            0.0_rk, 0.0_rk, azel_sig)
        p_idx = cat%n_params
        call add_bias_param(cat, bias_kind_azel_el, list(j), 'el_bias.' // trim(list(j)), &
            0.0_rk, 0.0_rk, azel_sig)
        p2_idx = cat%n_params
        do i = 1_ik, n_obs
          if (obs(i)%kind /= obs_kind_azel) cycle
          if (present(stations_opt) .and. obs(i)%station_idx > 0_ik) then
            cand_key = trim(stations_opt(obs(i)%station_idx)%code)
          else
            write(cand_key, '(A,I0)') 'STA_', obs(i)%station_idx
          end if
          if ((match_station .and. trim(cand_key) == trim(list(j))) .or. &
              (.not. match_station .and. (trim(obs(i)%group) == trim(list(j)) .or. trim(cand_key) == trim(list(j))))) then
            cat%obs_b1(i) = p_idx
            cat%obs_b2(i) = p2_idx
          end if
        end do
      end do
    end if
  end subroutine build_obs_bias_catalog

  subroutine apply_obs_biases(obs_rec, obs_idx, cat, x_bias, ev, h_bias_row)
    type(apsis_obs_t), intent(in) :: obs_rec
    integer(ik), intent(in) :: obs_idx
    type(apsis_obs_bias_catalog_t), intent(in) :: cat
    real(rk), intent(in) :: x_bias(:)
    type(apsis_obs_eval_t), intent(inout) :: ev
    real(rk), intent(out) :: h_bias_row(:, :)
    integer(ik) :: b1, b2, b3, rl
    real(rk) :: dt

    h_bias_row(:, :) = 0.0_rk
    if (cat%n_params == 0_ik) return
    b1 = cat%obs_b1(obs_idx)
    b2 = cat%obs_b2(obs_idx)
    b3 = cat%obs_b3(obs_idx)

    select case (obs_rec%kind)
    case (obs_kind_range, obs_kind_range_rate)
      if (b1 > 0_ik) then
        ev%computed(1) = ev%computed(1) + x_bias(b1)
        h_bias_row(1, b1) = 1.0_rk
      end if
    case (obs_kind_radec)
      if (b3 > 0_ik) then
        do rl = 1_ik, ev%n_rows
          h_bias_row(rl, b3) = ev%h_t(rl)
        end do
      end if
    case (obs_kind_vlbi_delay)
      if (b1 > 0_ik) then
        ev%computed(1) = ev%computed(1) + x_bias(b1)
        h_bias_row(1, b1) = 1.0_rk
      end if
      if (b2 > 0_ik) then
        dt = obs_rec%t_s - cat%ref_t_s(b2)
        ev%computed(1) = ev%computed(1) + x_bias(b2) * dt
        h_bias_row(1, b2) = dt
      end if
    case (obs_kind_vlbi_delay_rate)
      if (b2 > 0_ik) then
        ev%computed(1) = ev%computed(1) + x_bias(b2)
        h_bias_row(1, b2) = 1.0_rk
      end if
    case (obs_kind_gnss_pr, obs_kind_gnss_cp)
      if (b1 > 0_ik) then
        ev%computed(1) = ev%computed(1) + x_bias(b1)
        h_bias_row(1, b1) = 1.0_rk
      end if
      if (b2 > 0_ik) then
        dt = obs_rec%t_s - cat%ref_t_s(b2)
        ev%computed(1) = ev%computed(1) + x_bias(b2) * dt
        h_bias_row(1, b2) = dt
      end if
      if (b3 > 0_ik .and. obs_rec%kind == obs_kind_gnss_cp) then
        ev%computed(1) = ev%computed(1) + x_bias(b3)
        h_bias_row(1, b3) = 1.0_rk
      end if
    case (obs_kind_gnss_doppler)
      if (b2 > 0_ik) then
        ev%computed(1) = ev%computed(1) + x_bias(b2)
        h_bias_row(1, b2) = 1.0_rk
      end if
    case (obs_kind_azel)
      if (b1 > 0_ik) then
        ev%resid(1) = ev%resid(1) - x_bias(b1)
        h_bias_row(1, b1) = 1.0_rk
      end if
      if (b2 > 0_ik) then
        ev%resid(2) = ev%resid(2) - x_bias(b2)
        h_bias_row(2, b2) = 1.0_rk
      end if
    end select
    do rl = 1_ik, ev%n_rows
      if (obs_rec%kind /= obs_kind_radec .and. obs_rec%kind /= obs_kind_azel) then
        ev%resid(rl) = obs_rec%val(rl) - ev%computed(rl)
      end if
    end do
  end subroutine apply_obs_biases

  ! Shift a RADEC observation record and spacecraft state from labeled time t to true time t + tb_s,
  ! updating station GCRS position/velocity via full EOP rotation, Earth velocity, and 2nd-order state.
  subroutine shift_radec_obs_time(obs_rec, tb_s, eop_table, r_sat, v_sat, a_sat, phi_r, phi_v)
    type(apsis_obs_t), intent(inout) :: obs_rec
    real(rk), intent(in) :: tb_s, a_sat(3)
    type(eop_table_t), intent(in) :: eop_table
    real(rk), intent(inout) :: r_sat(3), v_sat(3)
    real(rk), intent(inout), optional :: phi_r(:,:)
    real(rk), intent(in), optional :: phi_v(:,:)

    type(epoch_t) :: utc_ep, utc_p, utc_m
    type(earth_orientation_result_t) :: ori, ori_p, ori_m

    if (abs(tb_s) == 0.0_rk) return
    utc_ep = make_epoch(obs_rec%utc_epoch%jd%part1, &
        obs_rec%utc_epoch%jd%part2 + tb_s / 86400.0_rk, obs_rec%utc_epoch%scale)
    obs_rec%utc_epoch = utc_ep
    ori = celestial_to_terrestrial_at_utc(utc_ep, eop_table)
    if (ori%has_value) then
      obs_rec%sta_gcrs = matmul(transpose(ori%rotation%matrix), obs_rec%sta_itrs)
      utc_p = make_epoch(utc_ep%jd%part1, utc_ep%jd%part2 + 1.0_rk / 86400.0_rk, utc_ep%scale)
      utc_m = make_epoch(utc_ep%jd%part1, utc_ep%jd%part2 - 1.0_rk / 86400.0_rk, utc_ep%scale)
      ori_p = celestial_to_terrestrial_at_utc(utc_p, eop_table)
      ori_m = celestial_to_terrestrial_at_utc(utc_m, eop_table)
      if (ori_p%has_value .and. ori_m%has_value) then
        obs_rec%sta_vel_gcrs = 0.5_rk * ( &
            matmul(transpose(ori_p%rotation%matrix), obs_rec%sta_itrs) - &
            matmul(transpose(ori_m%rotation%matrix), obs_rec%sta_itrs))
      end if
    end if
    obs_rec%sta_earth_vel = obs_rec%sta_earth_vel + tb_s * obs_rec%sta_earth_acc
    r_sat = r_sat + tb_s * v_sat + 0.5_rk * tb_s * tb_s * a_sat
    v_sat = v_sat + tb_s * a_sat
    if (present(phi_r) .and. present(phi_v)) then
      phi_r = phi_r + tb_s * phi_v
    end if
  end subroutine shift_radec_obs_time

  ! Exact Schur complement elimination of unconstrained epoch-wise receiver clock bias (m)
  ! across simultaneous GNSS_PR and GNSS_CP measurements at the same epoch.
  subroutine apply_gnss_epoch_clock_schur(obs, weights, resid, h_mat, np_tot)
    type(apsis_obs_t), intent(in) :: obs(:)
    real(rk), intent(in) :: weights(:)
    real(rk), intent(inout) :: resid(:), h_mat(:, :)
    integer(ik), intent(in) :: np_tot
    integer(ik) :: n_obs, i, j, r0, r_j
    real(rk) :: w_sum, wr_sum, clk_m
    real(rk), allocatable :: wh_sum(:), h_bar(:)
    logical, allocatable :: done_obs(:)

    n_obs = size(obs, kind=ik)
    allocate(done_obs(n_obs), wh_sum(np_tot), h_bar(np_tot))
    done_obs = .false.
    do i = 1_ik, n_obs
      if (done_obs(i)) cycle
      if (obs(i)%kind /= obs_kind_gnss_pr .and. obs(i)%kind /= obs_kind_gnss_cp) cycle
      w_sum = 0.0_rk; wr_sum = 0.0_rk; wh_sum = 0.0_rk
      do j = i, n_obs
        if (obs(j)%t_s - obs(i)%t_s > 1.0e-6_rk) exit
        if (done_obs(j)) cycle
        if (obs(j)%kind /= obs_kind_gnss_pr .and. obs(j)%kind /= obs_kind_gnss_cp) cycle
        if (abs(obs(j)%t_s - obs(i)%t_s) > 1.0e-6_rk) cycle
        r_j = obs(j)%first_row
        w_sum = w_sum + weights(r_j)
        wr_sum = wr_sum + weights(r_j) * resid(r_j)
        wh_sum = wh_sum + weights(r_j) * h_mat(r_j, 1:np_tot)
      end do
      if (w_sum <= 0.0_rk) cycle
      clk_m = wr_sum / w_sum
      h_bar = wh_sum / w_sum
      do j = i, n_obs
        if (obs(j)%t_s - obs(i)%t_s > 1.0e-6_rk) exit
        if (done_obs(j)) cycle
        if (obs(j)%kind /= obs_kind_gnss_pr .and. obs(j)%kind /= obs_kind_gnss_cp) cycle
        if (abs(obs(j)%t_s - obs(i)%t_s) > 1.0e-6_rk) cycle
        r0 = obs(j)%first_row
        resid(r0) = resid(r0) - clk_m
        h_mat(r0, 1:np_tot) = h_mat(r0, 1:np_tot) - h_bar
        done_obs(j) = .true.
      end do
    end do
    deallocate(done_obs, wh_sum, h_bar)
  end subroutine apply_gnss_epoch_clock_schur

  subroutine apply_gnss_epoch_clock_resid(obs, weights, resid)
    type(apsis_obs_t), intent(in) :: obs(:)
    real(rk), intent(in) :: weights(:)
    real(rk), intent(inout) :: resid(:)
    integer(ik) :: n_obs, i, j, r0, r_j
    real(rk) :: w_sum, wr_sum, clk_m
    logical, allocatable :: done_obs(:)

    n_obs = size(obs, kind=ik)
    allocate(done_obs(n_obs))
    done_obs = .false.
    do i = 1_ik, n_obs
      if (done_obs(i)) cycle
      if (obs(i)%kind /= obs_kind_gnss_pr .and. obs(i)%kind /= obs_kind_gnss_cp) cycle
      w_sum = 0.0_rk; wr_sum = 0.0_rk
      do j = i, n_obs
        if (obs(j)%t_s - obs(i)%t_s > 1.0e-6_rk) exit
        if (done_obs(j)) cycle
        if (obs(j)%kind /= obs_kind_gnss_pr .and. obs(j)%kind /= obs_kind_gnss_cp) cycle
        if (abs(obs(j)%t_s - obs(i)%t_s) > 1.0e-6_rk) cycle
        r_j = obs(j)%first_row
        w_sum = w_sum + weights(r_j)
        wr_sum = wr_sum + weights(r_j) * resid(r_j)
      end do
      if (w_sum <= 0.0_rk) cycle
      clk_m = wr_sum / w_sum
      do j = i, n_obs
        if (obs(j)%t_s - obs(i)%t_s > 1.0e-6_rk) exit
        if (done_obs(j)) cycle
        if (obs(j)%kind /= obs_kind_gnss_pr .and. obs(j)%kind /= obs_kind_gnss_cp) cycle
        if (abs(obs(j)%t_s - obs(i)%t_s) > 1.0e-6_rk) cycle
        r0 = obs(j)%first_row
        resid(r0) = resid(r0) - clk_m
        done_obs(j) = .true.
      end do
    end do
    deallocate(done_obs)
  end subroutine apply_gnss_epoch_clock_resid

  subroutine load_obs_native_crd(crd_path, cat, default_sigma_m, default_com_m, obs, &
      stations, target_ilrs_out, ok, msg)
    character(len=*), intent(in) :: crd_path
    type(apsis_slr_station_catalog_t), intent(in) :: cat
    real(rk), intent(in) :: default_sigma_m, default_com_m
    type(apsis_obs_t), allocatable, intent(out) :: obs(:)
    type(apsis_station_t), allocatable, intent(out) :: stations(:)
    character(len=*), intent(out) :: target_ilrs_out, msg
    logical, intent(out) :: ok

    type(crd_parse_options_t) :: opt
    type(crd_parse_result_t) :: res
    type(time_conversion_result_t) :: conv
    type(epoch_t) :: utc_rx, tt_rx
    real(rk) :: tof, rx_shift_s, sta_pos(3)
    integer(ik) :: i, j, n, n_sta, idx_sta
    character(len=32) :: sta_key
    character(len=32), allocatable :: sta_keys(:)
    type(apsis_station_t), allocatable :: stmp(:)

    ok = .false.; msg = ''; target_ilrs_out = ''
    opt%reference_system = 'GCRS'
    opt%reference_origin = 'geocenter'
    opt%default_sigma_m = default_sigma_m
    res = parse_crd_file(trim(crd_path), opt)
    if (.not. res%has_value) then
      msg = 'CRD parse failed: ' // trim(res%status%message); return
    end if
    n = size(res%value%records, kind=ik)
    if (n < 6_ik) then; msg = 'CRD has fewer than 6 normal points'; return; end if
    target_ilrs_out = trim(res%metadata(1)%target_ilrs_id)
    allocate(obs(n), sta_keys(n), stations(n))
    n_sta = 0_ik

    do i = 1_ik, n
      obs(i) = apsis_obs_t()
      obs(i)%kind = obs_kind_range
      obs(i)%media = obs_media_optical
      obs(i)%two_way = .true.
      obs(i)%n_rows = 1_ik
      obs(i)%val(1) = res%value%records(i)%value
      obs(i)%sigma(1) = res%value%records(i)%sigma
      tof = (res%value%records(i)%value - res%metadata(i)%center_of_mass_correction_m) / &
            (0.5_rk * apsis_c_light)
      select case (res%metadata(i)%epoch_event)
      case (0_ik)
        rx_shift_s = 0.0_rk
      case (1_ik)
        rx_shift_s = 0.5_rk * tof
      case (2_ik)
        rx_shift_s = tof
      case default
        msg = 'unsupported CRD epoch_event'; return
      end select
      utc_rx = make_epoch(res%value%records(i)%epoch_utc%jd%part1, &
          res%value%records(i)%epoch_utc%jd%part2 + rx_shift_s / 86400.0_rk, &
          res%value%records(i)%epoch_utc%scale)
      obs(i)%utc_epoch = utc_rx
      conv = utc_to_tai(utc_rx)
      if (.not. conv%has_value) then; msg = 'CRD UTC->TAI failed'; return; end if
      conv = tai_to_tt(conv%epoch)
      if (.not. conv%has_value) then; msg = 'CRD TAI->TT failed'; return; end if
      tt_rx = conv%epoch
      obs(i)%tt_epoch = tt_rx
      obs(i)%crd_pad = trim(res%metadata(i)%station_pad)
      obs(i)%crd_sys = trim(res%metadata(i)%station_system)
      obs(i)%crd_occ = trim(res%metadata(i)%station_occupancy)
      write(obs(i)%group, '("CRD_SESSION_",I0)') res%metadata(i)%session_number

      if (res%metadata(i)%has_meteorology) then
        obs(i)%pressure_hpa = res%metadata(i)%pressure_mbar
        obs(i)%temp_k = res%metadata(i)%temperature_kelvin
        obs(i)%rh_pct = res%metadata(i)%humidity_percent
        obs(i)%has_met = .true.
      end if
      if (res%metadata(i)%wavelength_nm > 0.0_rk) obs(i)%wavelength_nm = res%metadata(i)%wavelength_nm
      if (res%metadata(i)%center_of_mass_correction_applied_by_adapter .or. &
          res%metadata(i)%center_of_mass_flag == 1_ik) then
        obs(i)%com_offset_m = 0.0_rk
      else
        obs(i)%com_offset_m = default_com_m
      end if

      call resolve_slr_station_itrs(cat, obs(i)%crd_pad, obs(i)%crd_sys, obs(i)%crd_occ, &
          tt_rx, sta_pos, ok, msg)
      if (.not. ok) return
      obs(i)%sta_itrs = sta_pos

      sta_key = trim(obs(i)%crd_pad) // ':' // trim(obs(i)%crd_sys) // ':' // trim(obs(i)%crd_occ)
      idx_sta = 0_ik
      do j = 1_ik, n_sta
        if (sta_keys(j) == sta_key) then
          idx_sta = j; exit
        end if
      end do
      if (idx_sta == 0_ik) then
        n_sta = n_sta + 1_ik
        sta_keys(n_sta) = sta_key
        stations(n_sta) = apsis_station_t()
        stations(n_sta)%code = trim(sta_key)
        stations(n_sta)%itrs = sta_pos
        idx_sta = n_sta
      end if
      obs(i)%station_idx = idx_sta
    end do
    allocate(stmp(n_sta)); stmp = stations(1:n_sta); call move_alloc(stmp, stations)
    ok = .true.
  end subroutine load_obs_native_crd

  subroutine prepare_single_station_kinematics(base_itrs_in, sta_idx, stations, utc_ep, &
      c_tdb_ep, ori, rot, rot_t, ori_p, ori_m, has_pm, sem, include_tides, &
      sta_itrs_out, sta_gcrs_out, sta_vel_out, sta_up_gcrs_out, sta_up_itrs_out, &
      lat_out, h_out, enu_out)
    real(rk), intent(in) :: base_itrs_in(3), rot(3, 3), rot_t(3, 3)
    integer(ik), intent(in) :: sta_idx
    type(apsis_station_t), intent(in) :: stations(:)
    type(epoch_t), intent(in) :: utc_ep, c_tdb_ep
    type(earth_orientation_result_t), intent(in) :: ori, ori_p, ori_m
    type(de442_barycentric_kinematics_batch_receipt_t), intent(in) :: sem
    logical, intent(in) :: has_pm, include_tides
    real(rk), intent(out) :: sta_itrs_out(3), sta_gcrs_out(3), sta_vel_out(3)
    real(rk), intent(out) :: sta_up_gcrs_out(3), sta_up_itrs_out(3), lat_out, h_out, enu_out(3, 3)

    real(rk) :: base_itrs(3), r_itrs(3), r_sun_i(3), r_moon_i(3), up_i(3), e_i(3), n_i(3), lon
    type(solid_earth_tide_result_t) :: set_res
    type(pole_tide_result_t) :: pt_res
    type(ocean_loading_result_t) :: blq_res

    base_itrs = base_itrs_in
    if (norm2(base_itrs) <= 0.0_rk .and. sta_idx > 0_ik) base_itrs = stations(sta_idx)%itrs
    r_itrs = base_itrs

    if (include_tides) then
      if (sem%has_value) then
        r_sun_i = matmul(rot, sem%values(1)%position_m - sem%values(2)%position_m)
        r_moon_i = matmul(rot, sem%values(3)%position_m - sem%values(2)%position_m)
        set_res = iers2010_solid_earth_tide(base_itrs, r_sun_i, r_moon_i, utc_ep)
        if (set_res%has_value) r_itrs = r_itrs + set_res%displacement_m
      end if
      pt_res = iers2010_solid_earth_pole_tide(base_itrs, ori%eop%xp_radians, ori%eop%yp_radians, utc_ep)
      if (pt_res%has_value) r_itrs = r_itrs + pt_res%displacement_m
      if (sta_idx > 0_ik) then
        if (stations(sta_idx)%has_blq) then
          blq_res = iers2010_ocean_tidal_loading(base_itrs, utc_ep, stations(sta_idx)%blq)
          if (blq_res%has_value) r_itrs = r_itrs + blq_res%displacement_m
        end if
      end if
    end if

    sta_itrs_out = r_itrs
    sta_gcrs_out = matmul(rot_t, r_itrs)
    if (has_pm) then
      sta_vel_out = 0.5_rk * (matmul(transpose(ori_p%rotation%matrix), r_itrs) - &
          matmul(transpose(ori_m%rotation%matrix), r_itrs))
    else
      sta_vel_out = cross3_vec([0.0_rk, 0.0_rk, earth_rot_rate], sta_gcrs_out)
    end if

    call ecef_to_geodetic_local(r_itrs, lat_out, lon, h_out, e_i, n_i, up_i)
    sta_up_itrs_out = up_i
    sta_up_gcrs_out = matmul(rot_t, up_i)
    enu_out(:, 1) = e_i
    enu_out(:, 2) = n_i
    enu_out(:, 3) = up_i
  end subroutine prepare_single_station_kinematics

  subroutine prepare_obs_kinematics(obs, stations, frame_mode, eop_table, ephem, &
      ref_epoch, include_tides, n_rows_out)
    type(apsis_obs_t), intent(inout) :: obs(:)
    type(apsis_station_t), intent(in) :: stations(:)
    integer(ik), intent(in) :: frame_mode
    type(eop_table_t), intent(in) :: eop_table
    type(de442_barycentric_kinematics_t), intent(in) :: ephem
    type(epoch_t), intent(in) :: ref_epoch
    logical, intent(in) :: include_tides
    integer(ik), intent(out) :: n_rows_out

    integer(ik) :: i, n_obs
    integer(ik), parameter :: sem_ids(3) = [10_ik, 399_ik, 301_ik]
    type(time_conversion_result_t) :: conv, c_tai, c_tt, c_tdb
    type(earth_orientation_result_t) :: ori, ori_p, ori_m
    type(de442_barycentric_kinematics_receipt_t) :: e_rx
    type(de442_barycentric_kinematics_batch_receipt_t) :: sem
    type(epoch_t) :: utc_ep, utc_p, utc_m, tdb_ep, ep3(3)
    real(rk) :: rot(3, 3), rot_t(3, 3), dummy_enu(3, 3)
    logical :: has_pm, is_gnss

    n_obs = size(obs, kind=ik)
    do i = 1_ik, n_obs
      if (.not. obs(i)%utc_epoch%has_known_scale() .and. len_trim(obs(i)%utc) > 0) then
        conv = parse_iso_utc_epoch(obs(i)%utc)
        if (.not. conv%has_value) call fail_obs('bad utc: ' // trim(obs(i)%utc))
        obs(i)%utc_epoch = conv%epoch
      end if
      utc_ep = obs(i)%utc_epoch
      c_tai = utc_to_tai(utc_ep)
      c_tt = tai_to_tt(c_tai%epoch)
      c_tdb = tt_to_tdb_geocentric(c_tt%epoch)
      obs(i)%tt_epoch = c_tt%epoch
      obs(i)%tdb_epoch = c_tdb%epoch
      if (frame_mode == obs_frame_gcrs) then
        obs(i)%t_s = ((c_tt%epoch%jd%part1 - ref_epoch%jd%part1) + &
                      (c_tt%epoch%jd%part2 - ref_epoch%jd%part2)) * 86400.0_rk
      else
        obs(i)%t_s = ((c_tdb%epoch%jd%part1 - ref_epoch%jd%part1) + &
                      (c_tdb%epoch%jd%part2 - ref_epoch%jd%part2)) * 86400.0_rk
      end if

      is_gnss = (obs(i)%kind >= obs_kind_gnss_pr .and. obs(i)%kind <= obs_kind_gnss_doppler)
      if (.not. is_gnss) then
        ori = celestial_to_terrestrial_at_utc(utc_ep, eop_table)
        if (.not. ori%has_value) call fail_obs('EOP failed at obs epoch')
        rot = ori%rotation%matrix
        rot_t = transpose(rot)
        utc_p = make_epoch(utc_ep%jd%part1, utc_ep%jd%part2 + 1.0_rk / 86400.0_rk, utc_ep%scale)
        utc_m = make_epoch(utc_ep%jd%part1, utc_ep%jd%part2 - 1.0_rk / 86400.0_rk, utc_ep%scale)
        ori_p = celestial_to_terrestrial_at_utc(utc_p, eop_table)
        ori_m = celestial_to_terrestrial_at_utc(utc_m, eop_table)
        has_pm = (ori_p%has_value .and. ori_m%has_value)
        sem%has_value = .false.
        if (include_tides) then
          ep3 = c_tdb%epoch
          sem = ephem%kinematics_batch(sem_ids, ep3)
        end if

        call prepare_single_station_kinematics(obs(i)%sta_itrs, obs(i)%station_idx, stations, &
            utc_ep, c_tdb%epoch, ori, rot, rot_t, ori_p, ori_m, has_pm, sem, include_tides, &
            obs(i)%sta_itrs, obs(i)%sta_gcrs, obs(i)%sta_vel_gcrs, obs(i)%sta_up_gcrs, &
            obs(i)%sta_up_itrs, obs(i)%sta_lat_rad, obs(i)%sta_h_m, obs(i)%sta_enu_itrs)

        if (obs(i)%station2_idx > 0_ik .or. norm2(obs(i)%sta2_itrs) > 0.0_rk) then
          call prepare_single_station_kinematics(obs(i)%sta2_itrs, obs(i)%station2_idx, stations, &
              utc_ep, c_tdb%epoch, ori, rot, rot_t, ori_p, ori_m, has_pm, sem, include_tides, &
              obs(i)%sta2_itrs, obs(i)%sta2_gcrs, obs(i)%sta2_vel_gcrs, obs(i)%sta2_up_gcrs, &
              obs(i)%sta2_up_itrs, obs(i)%sta2_lat_rad, obs(i)%sta2_h_m, dummy_enu)
        end if
      end if

      if (frame_mode == obs_frame_bcrs_rel .or. &
          (obs(i)%kind == obs_kind_radec .and. .not. obs(i)%is_gcrs)) then
        tdb_ep = c_tdb%epoch
        e_rx = ephem%earth_kinematics_at(tdb_ep)
        if (.not. e_rx%has_value) call fail_obs('Earth state failed at obs epoch')
        obs(i)%sta_earth_pos = e_rx%position_m
        obs(i)%sta_earth_vel = e_rx%velocity_m_per_s
        obs(i)%sta_earth_acc = e_rx%acceleration_m_per_s2
      else
        obs(i)%sta_earth_pos = 0.0_rk
        obs(i)%sta_earth_vel = 0.0_rk
        obs(i)%sta_earth_acc = 0.0_rk
      end if
    end do

    call sort_apsis_obs(obs)
    n_rows_out = 0_ik
    do i = 1_ik, n_obs
      obs(i)%first_row = n_rows_out + 1_ik
      n_rows_out = n_rows_out + obs(i)%n_rows
    end do
  end subroutine prepare_obs_kinematics

  subroutine sort_apsis_obs(obs)
    type(apsis_obs_t), intent(inout) :: obs(:)
    type(apsis_obs_t) :: key
    integer(ik) :: i, j
    do i = 2_ik, size(obs, kind=ik)
      key = obs(i)
      j = i - 1_ik
      do while (j >= 1_ik)
        if (obs(j)%t_s <= key%t_s) exit
        obs(j + 1_ik) = obs(j)
        j = j - 1_ik
      end do
      obs(j + 1_ik) = key
    end do
  end subroutine sort_apsis_obs

  subroutine eval_apsis_obs(obs_rec, frame_mode, eop_table, ephem, earth_gm, r_sat, v_sat, a_sat, &
      out, gnss_ctx, rx_b2g_opt, wu_state_opt)
    type(apsis_obs_t), intent(in) :: obs_rec
    integer(ik), intent(in) :: frame_mode
    type(eop_table_t), intent(in) :: eop_table
    type(de442_barycentric_kinematics_t), intent(in) :: ephem
    real(rk), intent(in) :: earth_gm, r_sat(3), v_sat(3), a_sat(3)
    type(apsis_obs_eval_t), intent(out) :: out
    type(apsis_gnss_context_t), intent(in), optional :: gnss_ctx
    real(rk), intent(in), optional :: rx_b2g_opt(3, 3)
    type(apsis_gnss_windup_state_t), intent(inout), optional :: wu_state_opt

    out = apsis_obs_eval_t()
    out%n_rows = obs_rec%n_rows

    select case (obs_rec%kind)
    case (obs_kind_range)
      call eval_range_obs(obs_rec, frame_mode, eop_table, ephem, earth_gm, r_sat, v_sat, a_sat, out)
    case (obs_kind_range_rate)
      call eval_range_rate_obs(obs_rec, frame_mode, eop_table, ephem, earth_gm, r_sat, v_sat, a_sat, out)
    case (obs_kind_radec)
      call eval_radec_obs(obs_rec, frame_mode, ephem, r_sat, v_sat, a_sat, out)
    case (obs_kind_azel)
      call eval_azel_obs(obs_rec, frame_mode, eop_table, r_sat, v_sat, a_sat, out)
    case (obs_kind_vlbi_delay)
      call eval_vlbi_delay_obs(obs_rec, frame_mode, eop_table, ephem, earth_gm, r_sat, v_sat, a_sat, out)
    case (obs_kind_vlbi_delay_rate)
      call eval_vlbi_delay_rate_obs(obs_rec, frame_mode, eop_table, ephem, earth_gm, r_sat, v_sat, a_sat, out)
    case (obs_kind_gnss_pr, obs_kind_gnss_cp, obs_kind_gnss_doppler)
      if (.not. present(gnss_ctx)) call fail_obs('GNSS observation evaluated without gnss_ctx')
      call eval_gnss_obs(obs_rec, frame_mode, eop_table, ephem, earth_gm, gnss_ctx, r_sat, v_sat, a_sat, &
          out, rx_b2g_opt, wu_state_opt)
    end select
  end subroutine eval_apsis_obs

  pure subroutine radio_media_delay_and_deriv(lat_rad, h_m, elev_rad, p_hpa, temp_k, rh_pct, &
      has_met, vtec_tecu, freq_hz, is_phase, delay_m, d_delay_delev)
    real(rk), intent(in) :: lat_rad, h_m, elev_rad, p_hpa, temp_k, rh_pct, vtec_tecu, freq_hz
    logical, intent(in) :: has_met, is_phase
    real(rk), intent(out) :: delay_m, d_delay_delev
    real(rk) :: d_tr, dd_tr, d_io, dd_io, sgn
    delay_m = 0.0_rk
    d_delay_delev = 0.0_rk
    if (has_met) then
      call saastamoinen_radio_delay_and_deriv(lat_rad, h_m, elev_rad, p_hpa, temp_k, rh_pct, d_tr, dd_tr)
      delay_m = delay_m + d_tr
      d_delay_delev = d_delay_delev + dd_tr
    end if
    if (vtec_tecu > 0.0_rk .and. freq_hz > 0.0_rk) then
      call ionosphere_delay_and_deriv(elev_rad, vtec_tecu, freq_hz, d_io, dd_io)
      sgn = merge(-1.0_rk, 1.0_rk, is_phase)
      delay_m = delay_m + sgn * d_io
      d_delay_delev = d_delay_delev + sgn * dd_io
    end if
  end subroutine radio_media_delay_and_deriv

  pure subroutine elev_grad_from_vec(vec_loc, up_gcrs, elev_rad, delev_dvec)
    real(rk), intent(in) :: vec_loc(3), up_gcrs(3)
    real(rk), intent(out) :: elev_rad, delev_dvec(3)
    real(rk) :: r_loc, u_loc(3), sin_e, cos_e
    r_loc = max(norm2(vec_loc), 1.0_rk)
    u_loc = vec_loc / r_loc
    sin_e = max(-1.0_rk, min(1.0_rk, dot_product(u_loc, up_gcrs)))
    elev_rad = asin(sin_e)
    cos_e = max(sqrt(max(0.0_rk, 1.0_rk - sin_e * sin_e)), 1.0e-6_rk)
    delev_dvec = (up_gcrs - sin_e * u_loc) / (r_loc * cos_e)
  end subroutine elev_grad_from_vec

  subroutine eval_range_obs(obs_rec, frame_mode, eop_table, ephem, earth_gm, r_sat, v_sat, a_sat, &
      out, is_phase_media_opt)
    type(apsis_obs_t), intent(in) :: obs_rec
    integer(ik), intent(in) :: frame_mode
    type(eop_table_t), intent(in) :: eop_table
    type(de442_barycentric_kinematics_t), intent(in) :: ephem
    real(rk), intent(in) :: earth_gm, r_sat(3), v_sat(3), a_sat(3)
    type(apsis_obs_eval_t), intent(inout) :: out
    logical, intent(in), optional :: is_phase_media_opt

    real(rk) :: tau_d, tau_u, tau_new, receiver(3), transmitter(3), bounce(3), bounce_vel(3)
    real(rk) :: r_emit(3), v_emit(3), e_vel(3), tx_gcrs(3), tx_vel(3), tx_itrs(3), tx_up_itrs(3), tx_up_gcrs(3)
    real(rk) :: unit_down(3), unit_up(3), rate_scale, shap_d, shap_u, d_tropo, elev_rad, dd_de, de_dv(3)
    real(rk) :: d_med_u, dd_u_de, de_u_dv(3), tx_lat, tx_h, f_u, vtec_u, dt_tx
    real(rk) :: db_dr(3, 3), db_dv(3, 3), dtau_d_dr(3), dtau_u_dr(3), dtau_d_dv(3), dtau_u_dv(3)
    real(rk) :: d_e_b(3), d_e_tx(3), vec_down(3), vec_up(3)
    real(rk) :: rho_raw, denom_d, denom_u, ident(3, 3)
    type(epoch_t) :: tdb_b, utc_tx
    type(earth_orientation_result_t) :: ori_tx
    integer(ik) :: k
    logical :: is_phase, is_3way

    is_phase = .false.
    if (present(is_phase_media_opt)) is_phase = is_phase_media_opt
    is_3way = (obs_rec%path_mode == obs_path_three_way)

    ident = 0.0_rk
    do k = 1_ik, 3_ik; ident(k, k) = 1.0_rk; end do

    receiver = obs_rec%sta_earth_pos + obs_rec%sta_gcrs
    tau_d = 0.0_rk
    do k = 1_ik, 10_ik
      r_emit = r_sat - tau_d * v_sat + 0.5_rk * tau_d * tau_d * a_sat
      v_emit = v_sat - tau_d * a_sat
      tdb_b = make_epoch(obs_rec%tdb_epoch%jd%part1, obs_rec%tdb_epoch%jd%part2 - tau_d / 86400.0_rk, time_scale_tdb)
      call earth_offset_taylor(obs_rec, frame_mode, tau_d, d_e_b, e_vel)
      vec_down = d_e_b + r_emit - obs_rec%sta_gcrs
      bounce = receiver - obs_rec%sta_gcrs + d_e_b + r_emit
      bounce_vel = e_vel + v_emit
      shap_d = shapiro_delay_m(frame_mode, ephem, earth_gm, bounce, receiver, tdb_b)
      tau_new = (norm2(vec_down) + shap_d) / apsis_c_light
      if (abs(tau_new - tau_d) <= 1.0e-15_rk) exit
      tau_d = tau_new
    end do
    out%distance_m = norm2(vec_down)
    unit_down = vec_down / out%distance_m

    if (obs_rec%two_way) then
      tx_itrs = merge(obs_rec%sta2_itrs, obs_rec%sta_itrs, is_3way)
      tx_up_itrs = merge(obs_rec%sta2_up_itrs, obs_rec%sta_up_itrs, is_3way)
      tau_u = tau_d
      do k = 1_ik, 10_ik
        dt_tx = tau_d + obs_rec%transponder_delay_s + tau_u
        call earth_offset_taylor(obs_rec, frame_mode, dt_tx, d_e_tx, e_vel)
        utc_tx = make_epoch(obs_rec%utc_epoch%jd%part1, &
            obs_rec%utc_epoch%jd%part2 - dt_tx / 86400.0_rk, obs_rec%utc_epoch%scale)
        ori_tx = celestial_to_terrestrial_at_utc(utc_tx, eop_table)
        if (.not. ori_tx%has_value) call fail_obs('EOP failed at tx')
        tx_gcrs = matmul(transpose(ori_tx%rotation%matrix), tx_itrs)
        vec_up = (d_e_b - d_e_tx) + r_emit - tx_gcrs
        transmitter = obs_rec%sta_earth_pos + d_e_tx + tx_gcrs
        shap_u = shapiro_delay_m(frame_mode, ephem, earth_gm, bounce, transmitter, tdb_b)
        tau_new = (norm2(vec_up) + shap_u) / apsis_c_light
        if (abs(tau_new - tau_u) <= 1.0e-15_rk) exit
        tau_u = tau_new
      end do
      unit_up = vec_up / norm2(vec_up)
      tx_vel = e_vel + cross3_vec([0.0_rk, 0.0_rk, earth_rot_rate], tx_gcrs)
      rate_scale = 1.0_rk + scale_tt_tdb_rate(frame_mode, obs_rec%tdb_epoch)
      rho_raw = 0.5_rk * apsis_c_light * (tau_d + tau_u + obs_rec%transponder_delay_s) * rate_scale
    else
      rate_scale = 1.0_rk + scale_tt_tdb_rate(frame_mode, obs_rec%tdb_epoch)
      rho_raw = apsis_c_light * tau_d * rate_scale
    end if

    denom_d = apsis_c_light + dot_product(unit_down, bounce_vel)
    db_dr = ident - spread(bounce_vel, 2, 3) * spread(unit_down, 1, 3) / denom_d
    db_dv = -tau_d * db_dr
    dtau_d_dr = matmul(transpose(db_dr), unit_down) / apsis_c_light
    dtau_d_dv = matmul(transpose(db_dv), unit_down) / apsis_c_light
    if (obs_rec%two_way) then
      denom_u = apsis_c_light - dot_product(unit_up, tx_vel)
      dtau_u_dr = (matmul(transpose(db_dr), unit_up) + dot_product(unit_up, tx_vel) * dtau_d_dr) / denom_u
      dtau_u_dv = (matmul(transpose(db_dv), unit_up) + dot_product(unit_up, tx_vel) * dtau_d_dv) / denom_u
      out%h_r(1, :) = 0.5_rk * apsis_c_light * (dtau_d_dr + dtau_u_dr) * rate_scale
      out%h_v(1, :) = 0.5_rk * apsis_c_light * (dtau_d_dv + dtau_u_dv) * rate_scale
    else
      out%h_r(1, :) = apsis_c_light * dtau_d_dr * rate_scale
      out%h_v(1, :) = apsis_c_light * dtau_d_dv * rate_scale
    end if

    d_tropo = 0.0_rk
    if (obs_rec%media == obs_media_optical) then
      elev_rad = asin(max(-1.0_rk, min(1.0_rk, dot_product(r_emit - obs_rec%sta_gcrs, obs_rec%sta_up_gcrs) / &
          norm2(r_emit - obs_rec%sta_gcrs))))
      d_tropo = mendes_pavlis_delay(obs_rec%sta_lat_rad, obs_rec%sta_h_m, elev_rad, &
          obs_rec%pressure_hpa, obs_rec%temp_k, obs_rec%rh_pct, obs_rec%wavelength_nm)
    else if (obs_rec%media == obs_media_radio) then
      call elev_grad_from_vec(r_emit - obs_rec%sta_gcrs, obs_rec%sta_up_gcrs, elev_rad, de_dv)
      call radio_media_delay_and_deriv(obs_rec%sta_lat_rad, obs_rec%sta_h_m, elev_rad, &
          obs_rec%pressure_hpa, obs_rec%temp_k, obs_rec%rh_pct, obs_rec%has_met, &
          obs_rec%vtec_tecu, obs_rec%carrier_freq_hz, is_phase, d_tropo, dd_de)
      if (obs_rec%two_way) then
        tx_up_gcrs = matmul(transpose(ori_tx%rotation%matrix), tx_up_itrs)
        tx_lat = merge(obs_rec%sta2_lat_rad, obs_rec%sta_lat_rad, is_3way)
        tx_h = merge(obs_rec%sta2_h_m, obs_rec%sta_h_m, is_3way)
        vtec_u = merge(obs_rec%vtec2_tecu, obs_rec%vtec_tecu, obs_rec%vtec2_tecu >= 0.0_rk .and. is_3way)
        f_u = 0.0_rk
        if (obs_rec%carrier_freq_hz > 0.0_rk) f_u = obs_rec%carrier_freq_hz / max(obs_rec%turnaround_ratio, 1.0e-12_rk)
        call elev_grad_from_vec(r_emit - tx_gcrs, tx_up_gcrs, elev_rad, de_u_dv)
        call radio_media_delay_and_deriv(tx_lat, tx_h, elev_rad, &
            obs_rec%pressure_hpa, obs_rec%temp_k, obs_rec%rh_pct, obs_rec%has_met, &
            vtec_u, f_u, is_phase, d_med_u, dd_u_de)
        d_tropo = 0.5_rk * (d_tropo + d_med_u)
        out%h_r(1, :) = out%h_r(1, :) + 0.5_rk * (dd_de * matmul(transpose(db_dr), de_dv) + &
            dd_u_de * matmul(transpose(db_dr), de_u_dv))
        out%h_v(1, :) = out%h_v(1, :) + 0.5_rk * (dd_de * matmul(transpose(db_dv), de_dv) + &
            dd_u_de * matmul(transpose(db_dv), de_u_dv))
      else
        out%h_r(1, :) = out%h_r(1, :) + dd_de * matmul(transpose(db_dr), de_dv)
        out%h_v(1, :) = out%h_v(1, :) + dd_de * matmul(transpose(db_dv), de_dv)
      end if
    end if

    out%computed(1) = rho_raw + d_tropo - obs_rec%com_offset_m
    out%resid(1) = obs_rec%val(1) - out%computed(1)
  end subroutine eval_range_obs

  subroutine eval_range_rate_obs(obs_rec, frame_mode, eop_table, ephem, earth_gm, r_sat, v_sat, a_sat, out)
    type(apsis_obs_t), intent(in) :: obs_rec
    integer(ik), intent(in) :: frame_mode
    type(eop_table_t), intent(in) :: eop_table
    type(de442_barycentric_kinematics_t), intent(in) :: ephem
    real(rk), intent(in) :: earth_gm, r_sat(3), v_sat(3), a_sat(3)
    type(apsis_obs_eval_t), intent(inout) :: out

    type(apsis_obs_t) :: obs_tmp
    type(apsis_obs_eval_t) :: ep, em
    real(rk) :: dt, dt2, dt_tx, r_p(3), v_p(3), r_m(3), v_m(3), tx_itrs(3)
    real(rk) :: tau_d, tau_u, tau_new, receiver(3), rx_vel(3), transmitter(3), tx_vel(3)
    real(rk) :: bounce(3), bounce_vel(3), r_emit(3), v_emit(3), e_vel(3), tx_gcrs(3)
    real(rk) :: unit_down(3), unit_up(3), dtau_d, dtau_u, tb_dot, rate_scale
    real(rk) :: p_down(3, 3), p_up(3, 3), dist_d, dist_u, dd_dr(3), dd_dv(3), dv_rel(3)
    real(rk) :: den_d, den_u, g_down(3), g_up(3), ident(3, 3), shap
    real(rk) :: db_dr(3, 3), db_dv(3, 3), dtau_d_dr(3), dtau_d_dv(3), dtau_u_dr(3), dtau_u_dv(3)
    real(rk) :: j_diff_r(3, 3), j_diff_v(3, 3), ratio_u, du_vec(3)
    real(rk) :: d_e_b(3), d_e_tx(3), vec_down(3), vec_up(3), d_e_off(3)
    type(epoch_t) :: tdb_b, utc_tx
    type(earth_orientation_result_t) :: ori_tx
    integer(ik) :: k
    logical :: is_phase, is_3way

    is_3way = (obs_rec%path_mode == obs_path_three_way)

    if (obs_rec%count_time_s > 0.0_rk) then
      ! Counted Doppler: (phase_range(t + dt/2) - phase_range(t - dt/2)) / dt
      dt = obs_rec%count_time_s
      dt2 = 0.5_rk * dt
      obs_tmp = obs_rec
      obs_tmp%kind = obs_kind_range
      obs_tmp%com_offset_m = 0.0_rk
      is_phase = (obs_rec%media == obs_media_radio)

      obs_tmp%utc_epoch = make_epoch(obs_rec%utc_epoch%jd%part1, obs_rec%utc_epoch%jd%part2 + dt2 / 86400.0_rk, &
          obs_rec%utc_epoch%scale)
      obs_tmp%tdb_epoch = make_epoch(obs_rec%tdb_epoch%jd%part1, obs_rec%tdb_epoch%jd%part2 + dt2 / 86400.0_rk, time_scale_tdb)
      ori_tx = celestial_to_terrestrial_at_utc(obs_tmp%utc_epoch, eop_table)
      obs_tmp%sta_gcrs = matmul(transpose(ori_tx%rotation%matrix), obs_rec%sta_itrs)
      obs_tmp%sta_up_gcrs = matmul(transpose(ori_tx%rotation%matrix), obs_rec%sta_up_itrs)
      if (dt2 <= 60.0_rk) then
        call earth_offset_taylor(obs_rec, frame_mode, -dt2, d_e_off, obs_tmp%sta_earth_vel)
        obs_tmp%sta_earth_pos = obs_rec%sta_earth_pos + d_e_off
      else
        call earth_at(frame_mode, ephem, obs_tmp%tdb_epoch, obs_tmp%sta_earth_pos, obs_tmp%sta_earth_vel)
      end if
      r_p = r_sat + dt2 * v_sat + 0.5_rk * dt2 * dt2 * a_sat
      v_p = v_sat + dt2 * a_sat
      call eval_range_obs(obs_tmp, frame_mode, eop_table, ephem, earth_gm, r_p, v_p, a_sat, ep, is_phase)

      obs_tmp%utc_epoch = make_epoch(obs_rec%utc_epoch%jd%part1, obs_rec%utc_epoch%jd%part2 - dt2 / 86400.0_rk, &
          obs_rec%utc_epoch%scale)
      obs_tmp%tdb_epoch = make_epoch(obs_rec%tdb_epoch%jd%part1, obs_rec%tdb_epoch%jd%part2 - dt2 / 86400.0_rk, time_scale_tdb)
      ori_tx = celestial_to_terrestrial_at_utc(obs_tmp%utc_epoch, eop_table)
      obs_tmp%sta_gcrs = matmul(transpose(ori_tx%rotation%matrix), obs_rec%sta_itrs)
      obs_tmp%sta_up_gcrs = matmul(transpose(ori_tx%rotation%matrix), obs_rec%sta_up_itrs)
      if (dt2 <= 60.0_rk) then
        call earth_offset_taylor(obs_rec, frame_mode, dt2, d_e_off, obs_tmp%sta_earth_vel)
        obs_tmp%sta_earth_pos = obs_rec%sta_earth_pos + d_e_off
      else
        call earth_at(frame_mode, ephem, obs_tmp%tdb_epoch, obs_tmp%sta_earth_pos, obs_tmp%sta_earth_vel)
      end if
      r_m = r_sat - dt2 * v_sat + 0.5_rk * dt2 * dt2 * a_sat
      v_m = v_sat - dt2 * a_sat
      call eval_range_obs(obs_tmp, frame_mode, eop_table, ephem, earth_gm, r_m, v_m, a_sat, em, is_phase)

      out%computed(1) = (ep%computed(1) - em%computed(1)) / dt
      out%resid(1) = obs_rec%val(1) - out%computed(1)
      out%distance_m = 0.5_rk * (ep%distance_m + em%distance_m)
      out%h_r(1, :) = (ep%h_r(1, :) - em%h_r(1, :)) / dt
      out%h_v(1, :) = (ep%h_r(1, :) * dt2 + ep%h_v(1, :) - (-em%h_r(1, :) * dt2 + em%h_v(1, :))) / dt
      return
    end if

    ! Instantaneous radial velocity via exact light-time differentiation.
    ident = 0.0_rk
    do k = 1_ik, 3_ik; ident(k, k) = 1.0_rk; end do
    receiver = obs_rec%sta_earth_pos + obs_rec%sta_gcrs
    rx_vel = obs_rec%sta_earth_vel + obs_rec%sta_vel_gcrs
    tau_d = 0.0_rk
    do k = 1_ik, 10_ik
      r_emit = r_sat - tau_d * v_sat + 0.5_rk * tau_d * tau_d * a_sat
      v_emit = v_sat - tau_d * a_sat
      tdb_b = make_epoch(obs_rec%tdb_epoch%jd%part1, obs_rec%tdb_epoch%jd%part2 - tau_d / 86400.0_rk, time_scale_tdb)
      call earth_offset_taylor(obs_rec, frame_mode, tau_d, d_e_b, e_vel)
      vec_down = d_e_b + r_emit - obs_rec%sta_gcrs
      bounce = obs_rec%sta_earth_pos + d_e_b + r_emit
      bounce_vel = e_vel + v_emit
      shap = shapiro_delay_m(frame_mode, ephem, earth_gm, bounce, receiver, tdb_b)
      tau_new = (norm2(vec_down) + shap) / apsis_c_light
      if (abs(tau_new - tau_d) <= 1.0e-15_rk) exit
      tau_d = tau_new
    end do
    dist_d = norm2(vec_down)
    out%distance_m = dist_d
    unit_down = vec_down / dist_d
    den_d = apsis_c_light + dot_product(unit_down, bounce_vel)
    dtau_d = dot_product(unit_down, bounce_vel - rx_vel) / den_d
    tb_dot = 1.0_rk - dtau_d

    p_down = (ident - spread(unit_down, 2, 3) * spread(unit_down, 1, 3)) / dist_d
    dv_rel = bounce_vel - rx_vel
    db_dr = ident - spread(bounce_vel, 2, 3) * spread(unit_down, 1, 3) / den_d
    db_dv = -tau_d * db_dr
    dtau_d_dr = matmul(transpose(db_dr), unit_down) / apsis_c_light
    dtau_d_dv = matmul(transpose(db_dv), unit_down) / apsis_c_light
    g_down = matmul(p_down, dv_rel - dtau_d * bounce_vel) / den_d
    dd_dr = matmul(transpose(db_dr), g_down) - dot_product(unit_down, a_sat) * dtau_d_dr / den_d
    dd_dv = unit_down / den_d + matmul(transpose(db_dv), g_down) - dot_product(unit_down, a_sat) * dtau_d_dv / den_d

    rate_scale = 1.0_rk + scale_tt_tdb_rate(frame_mode, obs_rec%tdb_epoch)
    if (obs_rec%two_way) then
      tx_itrs = merge(obs_rec%sta2_itrs, obs_rec%sta_itrs, is_3way)
      tau_u = tau_d
      do k = 1_ik, 10_ik
        dt_tx = tau_d + obs_rec%transponder_delay_s + tau_u
        call earth_offset_taylor(obs_rec, frame_mode, dt_tx, d_e_tx, e_vel)
        utc_tx = make_epoch(obs_rec%utc_epoch%jd%part1, &
            obs_rec%utc_epoch%jd%part2 - dt_tx / 86400.0_rk, obs_rec%utc_epoch%scale)
        ori_tx = celestial_to_terrestrial_at_utc(utc_tx, eop_table)
        tx_gcrs = matmul(transpose(ori_tx%rotation%matrix), tx_itrs)
        vec_up = (d_e_b - d_e_tx) + r_emit - tx_gcrs
        transmitter = obs_rec%sta_earth_pos + d_e_tx + tx_gcrs
        shap = shapiro_delay_m(frame_mode, ephem, earth_gm, bounce, transmitter, tdb_b)
        tau_new = (norm2(vec_up) + shap) / apsis_c_light
        if (abs(tau_new - tau_u) <= 1.0e-15_rk) exit
        tau_u = tau_new
      end do
      dist_u = norm2(vec_up)
      unit_up = vec_up / dist_u
      tx_vel = e_vel + cross3_vec([0.0_rk, 0.0_rk, earth_rot_rate], tx_gcrs)
      den_u = apsis_c_light - dot_product(unit_up, tx_vel)
      ratio_u = dot_product(unit_up, bounce_vel - tx_vel) / den_u
      dtau_u = tb_dot * ratio_u
      out%computed(1) = 0.5_rk * apsis_c_light * (dtau_d + dtau_u) * rate_scale
      dtau_u_dr = (matmul(transpose(db_dr), unit_up) + dot_product(unit_up, tx_vel) * dtau_d_dr) / den_u
      dtau_u_dv = (matmul(transpose(db_dv), unit_up) + dot_product(unit_up, tx_vel) * dtau_d_dv) / den_u
      j_diff_r = db_dr + spread(tx_vel, 2, 3) * spread(dtau_d_dr + dtau_u_dr, 1, 3)
      j_diff_v = db_dv + spread(tx_vel, 2, 3) * spread(dtau_d_dv + dtau_u_dv, 1, 3)
      p_up = (ident - spread(unit_up, 2, 3) * spread(unit_up, 1, 3)) / dist_u
      du_vec = (bounce_vel - tx_vel + ratio_u * tx_vel) / den_u
      g_up = tb_dot * matmul(transpose(j_diff_r), matmul(p_up, du_vec)) - ratio_u * dd_dr - &
          tb_dot * dot_product(unit_up, a_sat) * dtau_d_dr / den_u
      out%h_r(1, :) = 0.5_rk * apsis_c_light * (dd_dr + g_up) * rate_scale
      out%h_v(1, :) = 0.5_rk * apsis_c_light * (dd_dv + tb_dot * (unit_up / den_u + &
          matmul(transpose(j_diff_v), matmul(p_up, du_vec)) - dot_product(unit_up, a_sat) * dtau_d_dv / den_u) - &
          ratio_u * dd_dv) * rate_scale
    else
      out%computed(1) = apsis_c_light * dtau_d * rate_scale
      out%h_r(1, :) = apsis_c_light * dd_dr * rate_scale
      out%h_v(1, :) = apsis_c_light * dd_dv * rate_scale
    end if
    out%resid(1) = obs_rec%val(1) - out%computed(1)
  end subroutine eval_range_rate_obs

  subroutine eval_vlbi_delay_obs(obs_rec, frame_mode, eop_table, ephem, earth_gm, r_sat, v_sat, a_sat, &
      out, is_phase_media_opt)
    type(apsis_obs_t), intent(in) :: obs_rec
    integer(ik), intent(in) :: frame_mode
    type(eop_table_t), intent(in) :: eop_table
    type(de442_barycentric_kinematics_t), intent(in) :: ephem
    real(rk), intent(in) :: earth_gm, r_sat(3), v_sat(3), a_sat(3)
    type(apsis_obs_eval_t), intent(inout) :: out
    logical, intent(in), optional :: is_phase_media_opt

    real(rk) :: tau_1, tau_2, tau_new, dt_12, receiver1(3), receiver2(3), bounce(3), bounce_vel(3)
    real(rk) :: r_emit(3), v_emit(3), d_e_b(3), d_e_2(3), e_vel(3), s2_gcrs(3), v2_tot(3)
    real(rk) :: vec_1(3), vec_2(3), unit_1(3), unit_2(3), shap_1, shap_2, rate_scale
    real(rk) :: denom_1, denom_2, ident(3, 3), db_dr(3, 3), db_dv(3, 3)
    real(rk) :: dtau1_dr(3), dtau1_dv(3), dtau2_dr(3), dtau2_dv(3)
    real(rk) :: d_med1, dd1_de, d_med2, dd2_de, elev1, elev2, de1_dv(3), de2_dv(3), s2_up_gcrs(3), vtec2
    type(epoch_t) :: tdb_b, utc_2
    type(earth_orientation_result_t) :: ori_2
    integer(ik) :: k
    logical :: is_phase

    is_phase = .false.
    if (present(is_phase_media_opt)) is_phase = is_phase_media_opt
    ident = 0.0_rk
    do k = 1_ik, 3_ik; ident(k, k) = 1.0_rk; end do

    receiver1 = obs_rec%sta_earth_pos + obs_rec%sta_gcrs
    tau_1 = 0.0_rk
    do k = 1_ik, 10_ik
      r_emit = r_sat - tau_1 * v_sat + 0.5_rk * tau_1 * tau_1 * a_sat
      v_emit = v_sat - tau_1 * a_sat
      tdb_b = make_epoch(obs_rec%tdb_epoch%jd%part1, obs_rec%tdb_epoch%jd%part2 - tau_1 / 86400.0_rk, time_scale_tdb)
      call earth_offset_taylor(obs_rec, frame_mode, tau_1, d_e_b, e_vel)
      vec_1 = d_e_b + r_emit - obs_rec%sta_gcrs
      bounce = obs_rec%sta_earth_pos + d_e_b + r_emit
      bounce_vel = e_vel + v_emit
      shap_1 = shapiro_delay_m(frame_mode, ephem, earth_gm, bounce, receiver1, tdb_b)
      tau_new = (norm2(vec_1) + shap_1) / apsis_c_light
      if (abs(tau_new - tau_1) <= 1.0e-15_rk) exit
      tau_1 = tau_new
    end do
    out%distance_m = norm2(vec_1)
    unit_1 = vec_1 / out%distance_m

    tau_2 = tau_1
    do k = 1_ik, 10_ik
      dt_12 = tau_2 - tau_1
      call earth_offset_taylor(obs_rec, frame_mode, -dt_12, d_e_2, e_vel)
      utc_2 = make_epoch(obs_rec%utc_epoch%jd%part1, obs_rec%utc_epoch%jd%part2 + dt_12 / 86400.0_rk, &
          obs_rec%utc_epoch%scale)
      ori_2 = celestial_to_terrestrial_at_utc(utc_2, eop_table)
      if (.not. ori_2%has_value) call fail_obs('EOP failed at VLBI sta2')
      s2_gcrs = matmul(transpose(ori_2%rotation%matrix), obs_rec%sta2_itrs)
      vec_2 = (d_e_b - d_e_2) + r_emit - s2_gcrs
      receiver2 = obs_rec%sta_earth_pos + d_e_2 + s2_gcrs
      shap_2 = shapiro_delay_m(frame_mode, ephem, earth_gm, bounce, receiver2, tdb_b)
      tau_new = (norm2(vec_2) + shap_2) / apsis_c_light
      if (abs(tau_new - tau_2) <= 1.0e-15_rk) exit
      tau_2 = tau_new
    end do
    unit_2 = vec_2 / norm2(vec_2)
    v2_tot = e_vel + cross3_vec([0.0_rk, 0.0_rk, earth_rot_rate], s2_gcrs)

    rate_scale = 1.0_rk + scale_tt_tdb_rate(frame_mode, obs_rec%tdb_epoch)
    denom_1 = apsis_c_light + dot_product(unit_1, bounce_vel)
    denom_2 = apsis_c_light + dot_product(unit_2, v2_tot)
    db_dr = ident - spread(bounce_vel, 2, 3) * spread(unit_1, 1, 3) / denom_1
    db_dv = -tau_1 * db_dr
    dtau1_dr = matmul(transpose(db_dr), unit_1) / apsis_c_light
    dtau1_dv = matmul(transpose(db_dv), unit_1) / apsis_c_light
    dtau2_dr = (matmul(transpose(db_dr), unit_2) + dot_product(unit_2, v2_tot) * dtau1_dr) / denom_2
    dtau2_dv = (matmul(transpose(db_dv), unit_2) + dot_product(unit_2, v2_tot) * dtau1_dv) / denom_2

    out%computed(1) = (tau_2 - tau_1) * rate_scale
    out%h_r(1, :) = (dtau2_dr - dtau1_dr) * rate_scale
    out%h_v(1, :) = (dtau2_dv - dtau1_dv) * rate_scale

    if (obs_rec%media == obs_media_radio) then
      call elev_grad_from_vec(r_emit - obs_rec%sta_gcrs, obs_rec%sta_up_gcrs, elev1, de1_dv)
      call radio_media_delay_and_deriv(obs_rec%sta_lat_rad, obs_rec%sta_h_m, elev1, &
          obs_rec%pressure_hpa, obs_rec%temp_k, obs_rec%rh_pct, obs_rec%has_met, &
          obs_rec%vtec_tecu, obs_rec%carrier_freq_hz, is_phase, d_med1, dd1_de)
      s2_up_gcrs = matmul(transpose(ori_2%rotation%matrix), obs_rec%sta2_up_itrs)
      vtec2 = merge(obs_rec%vtec2_tecu, obs_rec%vtec_tecu, obs_rec%vtec2_tecu >= 0.0_rk)
      call elev_grad_from_vec(r_emit - s2_gcrs, s2_up_gcrs, elev2, de2_dv)
      call radio_media_delay_and_deriv(obs_rec%sta2_lat_rad, obs_rec%sta2_h_m, elev2, &
          obs_rec%pressure_hpa, obs_rec%temp_k, obs_rec%rh_pct, obs_rec%has_met, &
          vtec2, obs_rec%carrier_freq_hz, is_phase, d_med2, dd2_de)
      out%computed(1) = out%computed(1) + (d_med2 - d_med1) / apsis_c_light
      out%h_r(1, :) = out%h_r(1, :) + (dd2_de * matmul(transpose(db_dr), de2_dv) - &
          dd1_de * matmul(transpose(db_dr), de1_dv)) / apsis_c_light
      out%h_v(1, :) = out%h_v(1, :) + (dd2_de * matmul(transpose(db_dv), de2_dv) - &
          dd1_de * matmul(transpose(db_dv), de1_dv)) / apsis_c_light
    end if
    out%resid(1) = obs_rec%val(1) - out%computed(1)
  end subroutine eval_vlbi_delay_obs

  subroutine eval_vlbi_delay_rate_obs(obs_rec, frame_mode, eop_table, ephem, earth_gm, r_sat, v_sat, a_sat, out)
    type(apsis_obs_t), intent(in) :: obs_rec
    integer(ik), intent(in) :: frame_mode
    type(eop_table_t), intent(in) :: eop_table
    type(de442_barycentric_kinematics_t), intent(in) :: ephem
    real(rk), intent(in) :: earth_gm, r_sat(3), v_sat(3), a_sat(3)
    type(apsis_obs_eval_t), intent(inout) :: out

    type(apsis_obs_t) :: obs_tmp
    type(apsis_obs_eval_t) :: ep, em
    real(rk) :: dt, dt2, r_p(3), v_p(3), r_m(3), v_m(3), d_e_off(3)
    real(rk) :: tau_1, tau_2, tau_new, dt_12, receiver1(3), rx1_vel(3), receiver2(3), bounce(3), bounce_vel(3)
    real(rk) :: r_emit(3), v_emit(3), d_e_b(3), d_e_2(3), e_vel(3), s2_gcrs(3), v2_tot(3)
    real(rk) :: vec_1(3), vec_2(3), unit_1(3), unit_2(3), shap_1, shap_2, rate_scale
    real(rk) :: dist_1, dist_2, den_1, den_2, dtau_1, te_dot, ratio_2, dtau_2
    real(rk) :: ident(3, 3), p_1(3, 3), p_2(3, 3), db_dr(3, 3), db_dv(3, 3)
    real(rk) :: dtau1_dr(3), dtau1_dv(3), dtau2_dr(3), dtau2_dv(3), dv1_rel(3)
    real(rk) :: g_1(3), dd1_dr(3), dd1_dv(3), j_vec2_r(3, 3), j_vec2_v(3, 3), du_vec2(3), g_2_r(3), g_2_v(3)
    type(epoch_t) :: tdb_b, utc_2
    type(earth_orientation_result_t) :: ori_tx, ori_2
    integer(ik) :: k
    logical :: is_phase

    if (obs_rec%count_time_s > 0.0_rk) then
      dt = obs_rec%count_time_s
      dt2 = 0.5_rk * dt
      obs_tmp = obs_rec
      obs_tmp%kind = obs_kind_vlbi_delay
      is_phase = (obs_rec%media == obs_media_radio)

      obs_tmp%utc_epoch = make_epoch(obs_rec%utc_epoch%jd%part1, obs_rec%utc_epoch%jd%part2 + dt2 / 86400.0_rk, &
          obs_rec%utc_epoch%scale)
      obs_tmp%tdb_epoch = make_epoch(obs_rec%tdb_epoch%jd%part1, obs_rec%tdb_epoch%jd%part2 + dt2 / 86400.0_rk, time_scale_tdb)
      ori_tx = celestial_to_terrestrial_at_utc(obs_tmp%utc_epoch, eop_table)
      obs_tmp%sta_gcrs = matmul(transpose(ori_tx%rotation%matrix), obs_rec%sta_itrs)
      obs_tmp%sta_up_gcrs = matmul(transpose(ori_tx%rotation%matrix), obs_rec%sta_up_itrs)
      if (dt2 <= 60.0_rk) then
        call earth_offset_taylor(obs_rec, frame_mode, -dt2, d_e_off, obs_tmp%sta_earth_vel)
        obs_tmp%sta_earth_pos = obs_rec%sta_earth_pos + d_e_off
      else
        call earth_at(frame_mode, ephem, obs_tmp%tdb_epoch, obs_tmp%sta_earth_pos, obs_tmp%sta_earth_vel)
      end if
      r_p = r_sat + dt2 * v_sat + 0.5_rk * dt2 * dt2 * a_sat
      v_p = v_sat + dt2 * a_sat
      call eval_vlbi_delay_obs(obs_tmp, frame_mode, eop_table, ephem, earth_gm, r_p, v_p, a_sat, ep, is_phase)

      obs_tmp%utc_epoch = make_epoch(obs_rec%utc_epoch%jd%part1, obs_rec%utc_epoch%jd%part2 - dt2 / 86400.0_rk, &
          obs_rec%utc_epoch%scale)
      obs_tmp%tdb_epoch = make_epoch(obs_rec%tdb_epoch%jd%part1, obs_rec%tdb_epoch%jd%part2 - dt2 / 86400.0_rk, time_scale_tdb)
      ori_tx = celestial_to_terrestrial_at_utc(obs_tmp%utc_epoch, eop_table)
      obs_tmp%sta_gcrs = matmul(transpose(ori_tx%rotation%matrix), obs_rec%sta_itrs)
      obs_tmp%sta_up_gcrs = matmul(transpose(ori_tx%rotation%matrix), obs_rec%sta_up_itrs)
      if (dt2 <= 60.0_rk) then
        call earth_offset_taylor(obs_rec, frame_mode, dt2, d_e_off, obs_tmp%sta_earth_vel)
        obs_tmp%sta_earth_pos = obs_rec%sta_earth_pos + d_e_off
      else
        call earth_at(frame_mode, ephem, obs_tmp%tdb_epoch, obs_tmp%sta_earth_pos, obs_tmp%sta_earth_vel)
      end if
      r_m = r_sat - dt2 * v_sat + 0.5_rk * dt2 * dt2 * a_sat
      v_m = v_sat - dt2 * a_sat
      call eval_vlbi_delay_obs(obs_tmp, frame_mode, eop_table, ephem, earth_gm, r_m, v_m, a_sat, em, is_phase)

      out%computed(1) = (ep%computed(1) - em%computed(1)) / dt
      out%resid(1) = obs_rec%val(1) - out%computed(1)
      out%distance_m = 0.5_rk * (ep%distance_m + em%distance_m)
      out%h_r(1, :) = (ep%h_r(1, :) - em%h_r(1, :)) / dt
      out%h_v(1, :) = (ep%h_r(1, :) * dt2 + ep%h_v(1, :) - (-em%h_r(1, :) * dt2 + em%h_v(1, :))) / dt
      return
    end if

    ident = 0.0_rk
    do k = 1_ik, 3_ik; ident(k, k) = 1.0_rk; end do
    receiver1 = obs_rec%sta_earth_pos + obs_rec%sta_gcrs
    rx1_vel = obs_rec%sta_earth_vel + obs_rec%sta_vel_gcrs
    tau_1 = 0.0_rk
    do k = 1_ik, 10_ik
      r_emit = r_sat - tau_1 * v_sat + 0.5_rk * tau_1 * tau_1 * a_sat
      v_emit = v_sat - tau_1 * a_sat
      tdb_b = make_epoch(obs_rec%tdb_epoch%jd%part1, obs_rec%tdb_epoch%jd%part2 - tau_1 / 86400.0_rk, time_scale_tdb)
      call earth_offset_taylor(obs_rec, frame_mode, tau_1, d_e_b, e_vel)
      vec_1 = d_e_b + r_emit - obs_rec%sta_gcrs
      bounce = obs_rec%sta_earth_pos + d_e_b + r_emit
      bounce_vel = e_vel + v_emit
      shap_1 = shapiro_delay_m(frame_mode, ephem, earth_gm, bounce, receiver1, tdb_b)
      tau_new = (norm2(vec_1) + shap_1) / apsis_c_light
      if (abs(tau_new - tau_1) <= 1.0e-15_rk) exit
      tau_1 = tau_new
    end do
    dist_1 = norm2(vec_1)
    out%distance_m = dist_1
    unit_1 = vec_1 / dist_1
    den_1 = apsis_c_light + dot_product(unit_1, bounce_vel)
    dtau_1 = dot_product(unit_1, bounce_vel - rx1_vel) / den_1
    te_dot = 1.0_rk - dtau_1

    p_1 = (ident - spread(unit_1, 2, 3) * spread(unit_1, 1, 3)) / dist_1
    dv1_rel = bounce_vel - rx1_vel
    db_dr = ident - spread(bounce_vel, 2, 3) * spread(unit_1, 1, 3) / den_1
    db_dv = -tau_1 * db_dr
    dtau1_dr = matmul(transpose(db_dr), unit_1) / apsis_c_light
    dtau1_dv = matmul(transpose(db_dv), unit_1) / apsis_c_light
    g_1 = matmul(p_1, dv1_rel - dtau_1 * bounce_vel) / den_1
    dd1_dr = matmul(transpose(db_dr), g_1) - dot_product(unit_1, a_sat) * dtau1_dr / den_1
    dd1_dv = unit_1 / den_1 + matmul(transpose(db_dv), g_1) - dot_product(unit_1, a_sat) * dtau1_dv / den_1

    tau_2 = tau_1
    do k = 1_ik, 10_ik
      dt_12 = tau_2 - tau_1
      call earth_offset_taylor(obs_rec, frame_mode, -dt_12, d_e_2, e_vel)
      utc_2 = make_epoch(obs_rec%utc_epoch%jd%part1, obs_rec%utc_epoch%jd%part2 + dt_12 / 86400.0_rk, &
          obs_rec%utc_epoch%scale)
      ori_2 = celestial_to_terrestrial_at_utc(utc_2, eop_table)
      s2_gcrs = matmul(transpose(ori_2%rotation%matrix), obs_rec%sta2_itrs)
      vec_2 = (d_e_b - d_e_2) + r_emit - s2_gcrs
      receiver2 = obs_rec%sta_earth_pos + d_e_2 + s2_gcrs
      shap_2 = shapiro_delay_m(frame_mode, ephem, earth_gm, bounce, receiver2, tdb_b)
      tau_new = (norm2(vec_2) + shap_2) / apsis_c_light
      if (abs(tau_new - tau_2) <= 1.0e-15_rk) exit
      tau_2 = tau_new
    end do
    dist_2 = norm2(vec_2)
    unit_2 = vec_2 / dist_2
    v2_tot = e_vel + cross3_vec([0.0_rk, 0.0_rk, earth_rot_rate], s2_gcrs)
    den_2 = apsis_c_light + dot_product(unit_2, v2_tot)
    ratio_2 = dot_product(unit_2, bounce_vel - v2_tot) / den_2
    dtau_2 = te_dot * ratio_2

    rate_scale = 1.0_rk + scale_tt_tdb_rate(frame_mode, obs_rec%tdb_epoch)
    out%computed(1) = (dtau_2 - dtau_1) * rate_scale
    dtau2_dr = (matmul(transpose(db_dr), unit_2) + dot_product(unit_2, v2_tot) * dtau1_dr) / den_2
    dtau2_dv = (matmul(transpose(db_dv), unit_2) + dot_product(unit_2, v2_tot) * dtau1_dv) / den_2
    j_vec2_r = db_dr - spread(v2_tot, 2, 3) * spread(dtau2_dr - dtau1_dr, 1, 3)
    j_vec2_v = db_dv - spread(v2_tot, 2, 3) * spread(dtau2_dv - dtau1_dv, 1, 3)
    p_2 = (ident - spread(unit_2, 2, 3) * spread(unit_2, 1, 3)) / dist_2
    du_vec2 = (bounce_vel - (1.0_rk + ratio_2) * v2_tot) / den_2
    g_2_r = te_dot * matmul(transpose(j_vec2_r), matmul(p_2, du_vec2)) - ratio_2 * dd1_dr - &
        te_dot * dot_product(unit_2, a_sat) * dtau1_dr / den_2
    g_2_v = te_dot * (unit_2 / den_2 + matmul(transpose(j_vec2_v), matmul(p_2, du_vec2)) - &
        dot_product(unit_2, a_sat) * dtau1_dv / den_2) - ratio_2 * dd1_dv

    out%h_r(1, :) = (g_2_r - dd1_dr) * rate_scale
    out%h_v(1, :) = (g_2_v - dd1_dv) * rate_scale
    out%resid(1) = obs_rec%val(1) - out%computed(1)
  end subroutine eval_vlbi_delay_rate_obs

  subroutine eval_gnss_obs(obs_rec, frame_mode, eop_table, ephem, earth_gm, gnss_ctx, r_sat, v_sat, a_sat, &
      out, rx_b2g_opt, wu_state_opt)
    type(apsis_obs_t), intent(in) :: obs_rec
    integer(ik), intent(in) :: frame_mode
    type(eop_table_t), intent(in) :: eop_table
    type(de442_barycentric_kinematics_t), intent(in) :: ephem
    real(rk), intent(in) :: earth_gm, r_sat(3), v_sat(3), a_sat(3)
    type(apsis_gnss_context_t), intent(in) :: gnss_ctx
    type(apsis_obs_eval_t), intent(inout) :: out
    real(rk), intent(in), optional :: rx_b2g_opt(3, 3)
    type(apsis_gnss_windup_state_t), intent(inout), optional :: wu_state_opt

    type(epoch_t) :: tt_tx, tdb_tx, utc_p, utc_m, sun_ep(2)
    type(time_conversion_result_t) :: tai_tx, utc_tx
    type(earth_orientation_result_t) :: ori_tx, ori_p, ori_m
    type(frame_kinematics_t) :: kin_tx
    type(gnss_sp3_state_result_t) :: sp3_res
    type(gnss_clock_lookup_t) :: clk_res
    type(state_transform_result_t) :: tr_sv
    type(de442_barycentric_kinematics_batch_receipt_t) :: sun_earth
    real(rk) :: tau, tau_new, d_e_tx(3), e_vel_tx(3), rx_bcrs(3), rx_vel(3)
    real(rk) :: sv_pos_gcrs(3), sv_vel_gcrs(3), sv_bcrs(3), sv_vel(3), rot_t(3, 3), rdot_t(3, 3)
    real(rk) :: vec_rx_sv(3), dist_m, unit_u(3), shap_m, rate_scale, den_tx
    real(rk) :: sv_clk_s, sv_clk_drift_s_s, dt_rel_s, ident(3, 3), p_u(3, 3)
    real(rk) :: dtau_dr(3), dv_rel(3), j_vec_r(3, 3), g_dop(3), dtau_dot
    real(rk) :: r_sun_gcrs(3), tx_x(3), tx_y(3), tx_z(3), pco_body(3), jd_utc_tx
    real(rk) :: rx_x(3), rx_y(3), r_hat(3), h_vec(3), n_hat(3), t_hat(3)
    real(rk) :: wu_prev, wu_cyc, wu_m, lam_wu, pcv_sv_m, pcv_rx_m, rx_up(3), cos_a
    integer(ik) :: k, wu_idx, j_wu, sv_ant_idx
    logical :: has_sun, yaw_ok, pco_found, has_wu_prev

    ident = 0.0_rk
    do k = 1_ik, 3_ik; ident(k, k) = 1.0_rk; end do
    rx_bcrs = obs_rec%sta_earth_pos + r_sat
    rx_vel = obs_rec%sta_earth_vel + v_sat

    has_sun = .false.
    r_sun_gcrs = 0.0_rk
    if (gnss_ctx%has_antex .or. (gnss_ctx%use_phase_windup .and. obs_rec%kind == obs_kind_gnss_cp)) then
      sun_ep = obs_rec%tdb_epoch
      sun_earth = ephem%kinematics_batch([10_ik, 399_ik], sun_ep)
      if (sun_earth%has_value) then
        r_sun_gcrs = sun_earth%values(1)%position_m - sun_earth%values(2)%position_m
        has_sun = .true.
      end if
    end if

    tau = 0.08_rk
    yaw_ok = .false.
    do k = 1_ik, 10_ik
      tt_tx = make_epoch(obs_rec%tt_epoch%jd%part1, obs_rec%tt_epoch%jd%part2 - tau / 86400.0_rk, time_scale_tt)
      tdb_tx = make_epoch(obs_rec%tdb_epoch%jd%part1, obs_rec%tdb_epoch%jd%part2 - tau / 86400.0_rk, time_scale_tdb)
      sp3_res = interpolate_gnss_sp3(gnss_ctx%sp3, trim(obs_rec%gnss_sv_id), tt_tx)
      if (.not. sp3_res%has_value) call fail_obs('SP3 failed for ' // trim(obs_rec%gnss_sv_id) // ': ' // trim(sp3_res%status%message))
      tai_tx = tt_to_tai(tt_tx)
      utc_tx = tai_to_utc(tai_tx%epoch)
      kin_tx = celestial_to_terrestrial_kinematics_at_utc(utc_tx%epoch, eop_table)
      if (kin_tx%has_value) then
        tr_sv = terrestrial_to_celestial_state(kin_tx, sp3_res%state)
        if (.not. tr_sv%has_value) call fail_obs('GNSS SV ITRF->GCRS failed')
        sv_pos_gcrs = tr_sv%value%position_m
        sv_vel_gcrs = tr_sv%value%velocity_m_per_s
      else
        ori_tx = celestial_to_terrestrial_at_utc(utc_tx%epoch, eop_table)
        if (.not. ori_tx%has_value) call fail_obs('EOP failed at GNSS tx')
        rot_t = transpose(ori_tx%rotation%matrix)
        sv_pos_gcrs = matmul(rot_t, sp3_res%state%position_m)
        sv_vel_gcrs = matmul(rot_t, sp3_res%state%velocity_m_per_s) + &
            cross3_vec([0.0_rk, 0.0_rk, earth_rot_rate], sv_pos_gcrs)
      end if
      if (has_sun) then
        call gnss_sv_yaw_attitude_gcrs(sv_pos_gcrs, r_sun_gcrs, tx_x, tx_y, tx_z, yaw_ok)
        if (yaw_ok .and. gnss_ctx%has_antex) then
          jd_utc_tx = utc_tx%epoch%jd%part1 + utc_tx%epoch%jd%part2
          call lookup_gnss_sv_pco(gnss_ctx%antex, trim(obs_rec%gnss_sv_id), jd_utc_tx, &
              gnss_ctx%ionosphere_free, pco_body, pco_found)
          if (pco_found) then
            sv_pos_gcrs = sv_pos_gcrs + pco_body(1) * tx_x + pco_body(2) * tx_y + pco_body(3) * tx_z
          end if
        end if
      end if
      call earth_offset_taylor(obs_rec, frame_mode, tau, d_e_tx, e_vel_tx)
      vec_rx_sv = r_sat - d_e_tx - sv_pos_gcrs
      sv_bcrs = obs_rec%sta_earth_pos + d_e_tx + sv_pos_gcrs
      sv_vel = e_vel_tx + sv_vel_gcrs
      shap_m = shapiro_delay_m(frame_mode, ephem, earth_gm, rx_bcrs, sv_bcrs, tdb_tx)
      tau_new = (norm2(vec_rx_sv) + shap_m) / apsis_c_light
      if (abs(tau_new - tau) <= 1.0e-15_rk) exit
      tau = tau_new
    end do
    dist_m = norm2(vec_rx_sv)
    out%distance_m = dist_m
    unit_u = vec_rx_sv / dist_m
    den_tx = apsis_c_light - dot_product(unit_u, sv_vel)
    rate_scale = 1.0_rk + scale_tt_tdb_rate(frame_mode, obs_rec%tdb_epoch)

    sv_clk_s = sp3_res%clock_bias_s
    sv_clk_drift_s_s = sp3_res%clock_drift_s_per_s
    if (gnss_ctx%has_clk) then
      clk_res = lookup_gnss_clock(gnss_ctx%clk, trim(obs_rec%gnss_sv_id), tt_tx)
      if (clk_res%has_value) then
        sv_clk_s = clk_res%clock_bias_s
        sv_clk_drift_s_s = clk_res%clock_drift_s_per_s
      end if
    end if
    dt_rel_s = -2.0_rk * dot_product(sv_pos_gcrs, sv_vel_gcrs) / (apsis_c_light * apsis_c_light)

    wu_m = 0.0_rk
    ! Antenna phase-center variations (ANTEX convention: added to the modelled range).
    pcv_sv_m = 0.0_rk
    pcv_rx_m = 0.0_rk
    if (gnss_ctx%has_antex .and. yaw_ok) then
      sv_ant_idx = find_gnss_sv_entry(gnss_ctx%antex, trim(obs_rec%gnss_sv_id), &
          utc_tx%epoch%jd%part1 + utc_tx%epoch%jd%part2)
      if (sv_ant_idx > 0_ik) then
        cos_a = max(-1.0_rk, min(1.0_rk, dot_product(tx_z, unit_u)))
        pcv_sv_m = gnss_sv_pcv_if_m(gnss_ctx%antex, sv_ant_idx, acos(cos_a), gnss_ctx%ionosphere_free)
      end if
    end if
    if (gnss_ctx%has_rx_antenna .and. present(rx_b2g_opt)) then
      rx_up = matmul(rx_b2g_opt, gnss_ctx%rx_axes_body(:, 3))
      cos_a = max(-1.0_rk, min(1.0_rk, -dot_product(rx_up, unit_u)))
      pcv_rx_m = gnss_rx_pcv_if_m(gnss_ctx%rx_antenna, acos(cos_a), gnss_ctx%ionosphere_free)
    end if
    if (gnss_ctx%use_phase_windup .and. obs_rec%kind == obs_kind_gnss_cp .and. yaw_ok) then
      if (present(rx_b2g_opt)) then
        rx_x = matmul(rx_b2g_opt, gnss_ctx%rx_axes_body(:, 1))
        rx_y = matmul(rx_b2g_opt, gnss_ctx%rx_axes_body(:, 2))
      else
        r_hat = r_sat / max(norm2(r_sat), 1.0_rk)
        h_vec = cross3_vec(r_sat, v_sat)
        n_hat = h_vec / max(norm2(h_vec), 1.0_rk)
        t_hat = cross3_vec(n_hat, r_hat)
        rx_x = t_hat
        rx_y = n_hat
      end if
      has_wu_prev = .false.
      wu_prev = 0.0_rk
      wu_idx = 0_ik
      if (present(wu_state_opt)) then
        do j_wu = 1_ik, wu_state_opt%n_active
          if (trim(wu_state_opt%groups(j_wu)) == trim(obs_rec%group)) then
            wu_idx = j_wu
            has_wu_prev = .true.
            wu_prev = wu_state_opt%prev_cycles(j_wu)
            exit
          end if
        end do
        if (wu_idx == 0_ik) then
          if (wu_state_opt%n_active < 64_ik) then
            wu_state_opt%n_active = wu_state_opt%n_active + 1_ik
            wu_idx = wu_state_opt%n_active
          else
            wu_idx = 1_ik
          end if
          wu_state_opt%groups(wu_idx) = trim(obs_rec%group)
        end if
      end if
      call evaluate_phase_windup_cycles(unit_u, tx_x, tx_y, rx_x, rx_y, has_wu_prev, wu_prev, wu_cyc)
      if (present(wu_state_opt) .and. wu_idx > 0_ik) wu_state_opt%prev_cycles(wu_idx) = wu_cyc
      lam_wu = gnss_if_windup_wavelength_m(gnss_ctx%ionosphere_free, obs_rec%carrier_freq_hz)
      wu_m = wu_cyc * lam_wu
    end if

    if (obs_rec%kind == obs_kind_gnss_pr .or. obs_rec%kind == obs_kind_gnss_cp) then
      out%computed(1) = apsis_c_light * tau * rate_scale - apsis_c_light * (sv_clk_s + dt_rel_s) + wu_m + &
          pcv_sv_m + pcv_rx_m
      out%h_r(1, :) = (apsis_c_light / den_tx) * unit_u * rate_scale
      out%h_v(1, :) = 0.0_rk
    else
      dv_rel = rx_vel - sv_vel
      dtau_dot = dot_product(unit_u, dv_rel) / den_tx
      out%computed(1) = apsis_c_light * dtau_dot * rate_scale - apsis_c_light * sv_clk_drift_s_s
      p_u = (ident - spread(unit_u, 2, 3) * spread(unit_u, 1, 3)) / dist_m
      dtau_dr = unit_u / den_tx
      j_vec_r = ident + spread(sv_vel, 2, 3) * spread(dtau_dr, 1, 3)
      g_dop = matmul(p_u, rx_vel - (1.0_rk - dtau_dot) * sv_vel) / den_tx
      out%h_r(1, :) = apsis_c_light * matmul(transpose(j_vec_r), g_dop) * rate_scale
      out%h_v(1, :) = (apsis_c_light / den_tx) * unit_u * rate_scale
    end if
    out%resid(1) = obs_rec%val(1) - out%computed(1)
  end subroutine eval_gnss_obs

  subroutine eval_radec_obs(obs_rec, frame_mode, ephem, r_sat, v_sat, a_sat, out)
    type(apsis_obs_t), intent(in) :: obs_rec
    integer(ik), intent(in) :: frame_mode
    type(de442_barycentric_kinematics_t), intent(in) :: ephem
    real(rk), intent(in) :: r_sat(3), v_sat(3), a_sat(3)
    type(apsis_obs_eval_t), intent(inout) :: out

    real(rk) :: tau, tau_new, r_emit(3), v_emit(3), rho(3), rho_vel(3), unit_rho(3)
    real(rk) :: e_pos(3), e_vel(3), ra_deg, dec_deg, d_ra(3), d_dec(3), cos_obs, denom
    real(rk) :: obs_vel(3), rho_rate(3), drho_dr(3, 3), ident(3, 3)
    type(epoch_t) :: tdb_e
    integer(ik) :: k

    ident = 0.0_rk
    do k = 1_ik, 3_ik; ident(k, k) = 1.0_rk; end do
    tau = 0.0_rk
    do k = 1_ik, 10_ik
      r_emit = r_sat - tau * v_sat + 0.5_rk * tau * tau * a_sat
      v_emit = v_sat - tau * a_sat
      if (obs_rec%is_gcrs) then
        rho = r_emit - obs_rec%sta_gcrs
        rho_vel = v_emit
      else
        e_pos = -tau * obs_rec%sta_earth_vel + 0.5_rk * tau * tau * obs_rec%sta_earth_acc
        e_vel = obs_rec%sta_earth_vel - tau * obs_rec%sta_earth_acc
        rho = r_emit + e_pos - obs_rec%sta_gcrs
        rho_vel = v_emit + e_vel
      end if
      tau_new = norm2(rho) / apsis_c_light
      if (abs(tau_new - tau) <= 1.0e-15_rk) exit
      tau = tau_new
    end do
    out%distance_m = norm2(rho)
    unit_rho = rho / out%distance_m
    call radec_from_vec(rho, ra_deg, dec_deg, d_ra, d_dec)
    out%computed = [ra_deg, dec_deg]
    cos_obs = cos(obs_rec%val(2) * apsis_deg_to_rad)
    out%resid(1) = wrap_angle_diff_deg(obs_rec%val(1), ra_deg) * cos_obs * 3600.0_rk
    out%resid(2) = (obs_rec%val(2) - dec_deg) * 3600.0_rk

    denom = apsis_c_light + dot_product(unit_rho, rho_vel)
    drho_dr = ident - spread(rho_vel, 2, 3) * spread(unit_rho, 1, 3) / denom
    out%h_r(1, :) = matmul(transpose(drho_dr), d_ra) * cos_obs * apsis_rad_to_arcsec
    out%h_r(2, :) = matmul(transpose(drho_dr), d_dec) * apsis_rad_to_arcsec
    out%h_v(1, :) = -tau * out%h_r(1, :)
    out%h_v(2, :) = -tau * out%h_r(2, :)

    obs_vel = obs_rec%sta_vel_gcrs
    if (.not. obs_rec%is_gcrs) obs_vel = obs_vel + obs_rec%sta_earth_vel
    rho_rate = rho_vel * (1.0_rk - dot_product(unit_rho, rho_vel - obs_vel) / denom) - obs_vel
    out%h_t(1) = dot_product(d_ra, rho_rate) * cos_obs * apsis_rad_to_arcsec
    out%h_t(2) = dot_product(d_dec, rho_rate) * apsis_rad_to_arcsec
  end subroutine eval_radec_obs

  subroutine eval_azel_obs(obs_rec, frame_mode, eop_table, r_sat, v_sat, a_sat, out)
    type(apsis_obs_t), intent(in) :: obs_rec
    integer(ik), intent(in) :: frame_mode
    type(eop_table_t), intent(in) :: eop_table
    real(rk), intent(in) :: r_sat(3), v_sat(3), a_sat(3)
    type(apsis_obs_eval_t), intent(inout) :: out

    real(rk) :: tau, tau_new, r_emit(3), v_emit(3), rho_gcrs(3), rho_app(3), unit_rho(3)
    real(rk) :: rot(3, 3), rho_enu(3), rho_h, rho_norm, r2, rh2, denom
    real(rk) :: az_deg, el_deg, cos_obs, d_az_enu(3), d_el_enu(3), d_az_g(3), d_el_g(3)
    real(rk) :: enu_from_gcrs(3, 3), drho_dr(3, 3), ident(3, 3)
    type(earth_orientation_result_t) :: ori
    integer(ik) :: k

    ident = 0.0_rk
    do k = 1_ik, 3_ik; ident(k, k) = 1.0_rk; end do
    tau = 0.0_rk
    do k = 1_ik, 10_ik
      r_emit = r_sat - tau * v_sat + 0.5_rk * tau * tau * a_sat
      v_emit = v_sat - tau * a_sat
      rho_gcrs = r_emit - obs_rec%sta_gcrs
      tau_new = norm2(rho_gcrs) / apsis_c_light
      if (abs(tau_new - tau) <= 1.0e-15_rk) exit
      tau = tau_new
    end do
    ! Include diurnal aberration (+v_sta_gcrs / c) for topocentric apparent AZEL pointing.
    out%distance_m = norm2(rho_gcrs)
    rho_app = rho_gcrs + (out%distance_m / apsis_c_light) * obs_rec%sta_vel_gcrs
    ori = celestial_to_terrestrial_at_utc(obs_rec%utc_epoch, eop_table)
    rot = ori%rotation%matrix
    enu_from_gcrs = matmul(transpose(obs_rec%sta_enu_itrs), rot)
    rho_enu = matmul(enu_from_gcrs, rho_app)
    rh2 = rho_enu(1) ** 2 + rho_enu(2) ** 2
    rho_h = sqrt(rh2)
    r2 = rh2 + rho_enu(3) ** 2
    rho_norm = sqrt(r2)

    az_deg = modulo(atan2(rho_enu(1), rho_enu(2)) * apsis_rad_to_deg, 360.0_rk)
    el_deg = asin(max(-1.0_rk, min(1.0_rk, rho_enu(3) / rho_norm))) * apsis_rad_to_deg
    out%computed = [az_deg, el_deg]
    cos_obs = cos(obs_rec%val(2) * apsis_deg_to_rad)
    out%resid(1) = wrap_angle_diff_deg(obs_rec%val(1), az_deg) * cos_obs * 3600.0_rk
    out%resid(2) = (obs_rec%val(2) - el_deg) * 3600.0_rk

    ! Note Az = atan2(E, N) => dAz/dE = N/(E^2+N^2), dAz/dN = -E/(E^2+N^2)
    d_az_enu = [rho_enu(2) / max(rh2, 1.0_rk), -rho_enu(1) / max(rh2, 1.0_rk), 0.0_rk]
    d_el_enu = [-rho_enu(1) * rho_enu(3) / (r2 * max(rho_h, 1.0_rk)), &
                -rho_enu(2) * rho_enu(3) / (r2 * max(rho_h, 1.0_rk)), rho_h / r2]
    d_az_g = matmul(transpose(enu_from_gcrs), d_az_enu)
    d_el_g = matmul(transpose(enu_from_gcrs), d_el_enu)

    unit_rho = rho_gcrs / rho_norm
    denom = apsis_c_light + dot_product(unit_rho, v_emit)
    drho_dr = ident - spread(v_emit, 2, 3) * spread(unit_rho, 1, 3) / denom
    out%h_r(1, :) = matmul(transpose(drho_dr), d_az_g) * cos_obs * apsis_rad_to_arcsec
    out%h_r(2, :) = matmul(transpose(drho_dr), d_el_g) * apsis_rad_to_arcsec
    out%h_v(1, :) = -tau * out%h_r(1, :)
    out%h_v(2, :) = -tau * out%h_r(2, :)
    if (frame_mode == obs_frame_gcrs) out%h_t = 0.0_rk
  end subroutine eval_azel_obs

  pure subroutine earth_offset_taylor(obs_rec, frame_mode, dt_back_s, d_pos, e_vel)
    type(apsis_obs_t), intent(in) :: obs_rec
    integer(ik), intent(in) :: frame_mode
    real(rk), intent(in) :: dt_back_s
    real(rk), intent(out) :: d_pos(3), e_vel(3)
    if (frame_mode == obs_frame_gcrs) then
      d_pos = 0.0_rk; e_vel = 0.0_rk
    else
      d_pos = -dt_back_s * obs_rec%sta_earth_vel + 0.5_rk * dt_back_s * dt_back_s * obs_rec%sta_earth_acc
      e_vel = obs_rec%sta_earth_vel - dt_back_s * obs_rec%sta_earth_acc
    end if
  end subroutine earth_offset_taylor

  subroutine earth_at(frame_mode, ephem, tdb_ep, pos, vel)
    integer(ik), intent(in) :: frame_mode
    type(de442_barycentric_kinematics_t), intent(in) :: ephem
    type(epoch_t), intent(in) :: tdb_ep
    real(rk), intent(out) :: pos(3), vel(3)
    type(de442_barycentric_kinematics_receipt_t) :: e_rec
    if (frame_mode == obs_frame_gcrs) then
      pos = 0.0_rk; vel = 0.0_rk
    else
      e_rec = ephem%earth_kinematics_at(tdb_ep)
      if (.not. e_rec%has_value) call fail_obs('Earth ephemeris failed')
      pos = e_rec%position_m; vel = e_rec%velocity_m_per_s
    end if
  end subroutine earth_at

  real(rk) function shapiro_delay_m(frame_mode, ephem, earth_gm, a, b, epoch_tdb) result(delay)
    integer(ik), intent(in) :: frame_mode
    type(de442_barycentric_kinematics_t), intent(in) :: ephem
    real(rk), intent(in) :: earth_gm, a(3), b(3)
    type(epoch_t), intent(in) :: epoch_tdb
    type(de442_barycentric_kinematics_batch_receipt_t) :: bodies
    type(epoch_t) :: epochs(3)
    real(rk) :: ra, rb, l
    integer(ik) :: i

    l = norm2(a - b)
    if (frame_mode == obs_frame_gcrs) then
      ra = norm2(a); rb = norm2(b)
      delay = (2.0_rk * earth_gm / (apsis_c_light ** 2)) * log((ra + rb + l) / max(1.0_rk, ra + rb - l))
    else
      epochs = [epoch_tdb, epoch_tdb, epoch_tdb]
      bodies = ephem%kinematics_batch([10_ik, 399_ik, 301_ik], epochs)
      if (.not. bodies%has_value) call fail_obs('Shapiro ephemeris failed')
      delay = 0.0_rk
      do i = 1_ik, 3_ik
        ra = norm2(a - bodies%values(i)%position_m)
        rb = norm2(b - bodies%values(i)%position_m)
        delay = delay + 2.0_rk * bodies%values(i)%target_gm_m3_per_s2 / (apsis_c_light ** 2) * &
            log((ra + rb + l) / max(1.0_rk, ra + rb - l))
      end do
    end if
  end function shapiro_delay_m

  real(rk) function scale_tt_tdb_rate(frame_mode, tdb_ep) result(rate)
    integer(ik), intent(in) :: frame_mode
    type(epoch_t), intent(in) :: tdb_ep
    type(epoch_t) :: ep_m, ep_p
    type(time_conversion_result_t) :: tt_m, tt_p
    real(rk) :: dm, dp
    if (frame_mode == obs_frame_gcrs) then
      rate = 0.0_rk
      return
    end if
    ep_m = make_epoch(tdb_ep%jd%part1, tdb_ep%jd%part2 - 1000.0_rk / 86400.0_rk, time_scale_tdb)
    ep_p = make_epoch(tdb_ep%jd%part1, tdb_ep%jd%part2 + 1000.0_rk / 86400.0_rk, time_scale_tdb)
    tt_m = tdb_to_tt_geocentric(ep_m)
    tt_p = tdb_to_tt_geocentric(ep_p)
    dm = ((tt_m%epoch%jd%part1 - ep_m%jd%part1) + (tt_m%epoch%jd%part2 - ep_m%jd%part2)) * 86400.0_rk
    dp = ((tt_p%epoch%jd%part1 - ep_p%jd%part1) + (tt_p%epoch%jd%part2 - ep_p%jd%part2)) * 86400.0_rk
    rate = (dp - dm) / 2000.0_rk
  end function scale_tt_tdb_rate

  pure subroutine radec_from_vec(rho, ra_deg, dec_deg, d_ra_dr, d_dec_dr)
    real(rk), intent(in) :: rho(3)
    real(rk), intent(out) :: ra_deg, dec_deg, d_ra_dr(3), d_dec_dr(3)
    real(rk) :: rxy2, rxy, r2, r
    rxy2 = rho(1)*rho(1) + rho(2)*rho(2)
    rxy = sqrt(rxy2)
    r2 = rxy2 + rho(3)*rho(3)
    r = sqrt(r2)
    ra_deg = modulo(atan2(rho(2), rho(1)) * apsis_rad_to_deg, 360.0_rk)
    dec_deg = asin(max(-1.0_rk, min(1.0_rk, rho(3) / r))) * apsis_rad_to_deg
    d_ra_dr = [-rho(2) / max(rxy2, 1.0_rk), rho(1) / max(rxy2, 1.0_rk), 0.0_rk]
    d_dec_dr = [-rho(1)*rho(3) / (r2 * max(rxy, 1.0_rk)), &
                -rho(2)*rho(3) / (r2 * max(rxy, 1.0_rk)), rxy / r2]
  end subroutine radec_from_vec

  pure real(rk) function mendes_pavlis_delay(lat_rad, h_m, elev_rad, p_hpa, temp_k, rh_pct, &
      wavelength_nm) result(delay_m)
    real(rk), intent(in) :: lat_rad, h_m, elev_rad, p_hpa, temp_k, rh_pct, wavelength_nm
    real(rk) :: lam_um, sig2, fh, fnh, f_grav, tc, es, e_hpa, dhz, dnhz
    real(rk) :: sin_e, cos_phi, a1, a2, a3, mf

    sin_e = max(sin(elev_rad), 0.05_rk)
    lam_um = max(wavelength_nm * 1.0e-3_rk, 0.3_rk)
    sig2 = 1.0_rk / (lam_um * lam_um)
    fh = 0.01_rk * (19990.975_rk * (238.0185_rk + sig2) / ((238.0185_rk - sig2) ** 2) + &
        579.55174_rk * (57.362_rk + sig2) / ((57.362_rk - sig2) ** 2)) * 1.0000405_rk
    fnh = 0.003101_rk * (295.235_rk + sig2 * (3.0_rk * 2.6422_rk + &
        sig2 * (-5.0_rk * 0.032380_rk + sig2 * 7.0_rk * 0.004028_rk)))
    f_grav = 1.0_rk - 0.00266_rk * cos(2.0_rk * lat_rad) - 2.8e-7_rk * h_m
    tc = temp_k - 273.15_rk
    es = 6.1121_rk * exp((18.678_rk - tc / 234.5_rk) * (tc / (257.14_rk + tc)))
    e_hpa = max(0.0_rk, rh_pct) * 0.01_rk * es
    dhz = 0.002416579_rk * (fh / f_grav) * p_hpa
    dnhz = 1.0e-4_rk * (5.316_rk * fnh - 3.759_rk * fh) * (e_hpa / f_grav)

    cos_phi = cos(lat_rad)
    a1 = 1.21008e-3_rk + 1.7295e-6_rk * cos_phi + 3.191e-5_rk * cos_phi * cos_phi - &
        1.8478e-8_rk * h_m + (1.236e-6_rk - 1.54e-7_rk * cos_phi) * tc
    a2 = 3.04965e-3_rk + 2.346e-6_rk * cos_phi - 1.035e-4_rk * cos_phi * cos_phi - &
        1.856e-8_rk * h_m + (-1.03e-6_rk + 4.3e-7_rk * cos_phi) * tc
    a3 = 0.068777_rk + 1.972e-5_rk * cos_phi - 3.458e-3_rk * cos_phi * cos_phi + &
        1.060e-7_rk * h_m + (-2.05e-5_rk + 3.1e-6_rk * cos_phi) * tc
    mf = (1.0_rk + a1 / (1.0_rk + a2 / (1.0_rk + a3))) / &
         (sin_e + a1 / (sin_e + a2 / (sin_e + a3)))
    delay_m = (dhz + dnhz) * mf
  end function mendes_pavlis_delay

  pure subroutine saastamoinen_radio_delay_and_deriv(lat_rad, h_m, elev_rad, p_hpa, temp_k, &
      rh_pct, delay_m, d_delay_delev)
    real(rk), intent(in) :: lat_rad, h_m, elev_rad, p_hpa, temp_k, rh_pct
    real(rk), intent(out) :: delay_m, d_delay_delev
    real(rk) :: e_clamp, s, c, u_d, u_w, d_d, d_w, mf_d, mf_w, dmf_d, dmf_w
    real(rk) :: tc, es, e_hpa, f_grav, zd_dry, zd_wet
    real(rk), parameter :: a_d = 0.00143_rk, b_d = 0.0445_rk
    real(rk), parameter :: a_w = 0.00035_rk, b_w = 0.0170_rk

    e_clamp = max(elev_rad, 0.02_rk)
    s = sin(e_clamp); c = cos(e_clamp)
    u_d = s + b_d * c; u_w = s + b_w * c
    d_d = s + a_d * c / u_d
    d_w = s + a_w * c / u_w
    mf_d = 1.0_rk / d_d
    mf_w = 1.0_rk / d_w

    tc = temp_k - 273.15_rk
    es = 6.1121_rk * exp((18.678_rk - tc / 234.5_rk) * (tc / (257.14_rk + tc)))
    e_hpa = max(0.0_rk, rh_pct) * 0.01_rk * es
    f_grav = 1.0_rk - 0.00266_rk * cos(2.0_rk * lat_rad) - 2.8e-7_rk * h_m
    zd_dry = 0.0022768_rk * p_hpa / f_grav
    zd_wet = 0.002277_rk * (1255.0_rk / temp_k + 0.05_rk) * e_hpa
    delay_m = zd_dry * mf_d + zd_wet * mf_w

    if (elev_rad > 0.02_rk) then
      dmf_d = -(c - a_d / (u_d * u_d)) * mf_d * mf_d
      dmf_w = -(c - a_w / (u_w * u_w)) * mf_w * mf_w
      d_delay_delev = zd_dry * dmf_d + zd_wet * dmf_w
    else
      d_delay_delev = 0.0_rk
    end if
  end subroutine saastamoinen_radio_delay_and_deriv

  pure real(rk) function saastamoinen_radio_delay(lat_rad, h_m, elev_rad, p_hpa, temp_k, rh_pct) result(delay_m)
    real(rk), intent(in) :: lat_rad, h_m, elev_rad, p_hpa, temp_k, rh_pct
    real(rk) :: dummy_deriv
    call saastamoinen_radio_delay_and_deriv(lat_rad, h_m, elev_rad, p_hpa, temp_k, rh_pct, delay_m, dummy_deriv)
  end function saastamoinen_radio_delay

  pure subroutine ionosphere_delay_and_deriv(elev_rad, vtec_tecu, freq_hz, delay_m, d_delay_delev)
    real(rk), intent(in) :: elev_rad, vtec_tecu, freq_hz
    real(rk), intent(out) :: delay_m, d_delay_delev
    real(rk) :: e_clamp, ratio, q, one_m_q2, mf, iz, dq_de

    delay_m = 0.0_rk
    d_delay_delev = 0.0_rk
    if (vtec_tecu <= 0.0_rk .or. freq_hz <= 0.0_rk) return

    e_clamp = max(elev_rad, 0.02_rk)
    ratio = earth_mean_radius_m / (earth_mean_radius_m + iono_shell_height_m)
    q = ratio * cos(e_clamp)
    one_m_q2 = max(1.0_rk - q * q, 1.0e-6_rk)
    mf = 1.0_rk / sqrt(one_m_q2)
    iz = 40.3e16_rk * vtec_tecu / (freq_hz * freq_hz)
    delay_m = iz * mf

    if (elev_rad > 0.02_rk) then
      dq_de = -ratio * sin(e_clamp)
      d_delay_delev = iz * (q * dq_de) / (one_m_q2 * sqrt(one_m_q2))
    end if
  end subroutine ionosphere_delay_and_deriv

  pure real(rk) function ionosphere_delay_m(elev_rad, vtec_tecu, freq_hz) result(delay_m)
    real(rk), intent(in) :: elev_rad, vtec_tecu, freq_hz
    real(rk) :: dummy_deriv
    call ionosphere_delay_and_deriv(elev_rad, vtec_tecu, freq_hz, delay_m, dummy_deriv)
  end function ionosphere_delay_m

  pure subroutine ecef_to_geodetic_local(r_ecef, lat_rad, lon_rad, h_m, e_vec, n_vec, up_vec)
    real(rk), intent(in) :: r_ecef(3)
    real(rk), intent(out) :: lat_rad, lon_rad, h_m, e_vec(3), n_vec(3), up_vec(3)
    real(rk) :: e2, p, n_rad, slat, clat, slon, clon
    integer(ik) :: k
    e2 = wgs84_f * (2.0_rk - wgs84_f)
    p = sqrt(r_ecef(1)**2 + r_ecef(2)**2)
    lon_rad = atan2(r_ecef(2), r_ecef(1))
    lat_rad = atan2(r_ecef(3), p * (1.0_rk - e2))
    do k = 1_ik, 6_ik
      n_rad = wgs84_a / sqrt(1.0_rk - e2 * (sin(lat_rad)**2))
      lat_rad = atan2(r_ecef(3) + e2 * n_rad * sin(lat_rad), p)
    end do
    n_rad = wgs84_a / sqrt(1.0_rk - e2 * (sin(lat_rad)**2))
    h_m = p / max(cos(lat_rad), 1.0e-12_rk) - n_rad
    slat = sin(lat_rad); clat = cos(lat_rad)
    slon = sin(lon_rad); clon = cos(lon_rad)
    e_vec = [-slon, clon, 0.0_rk]
    n_vec = [-slat * clon, -slat * slon, clat]
    up_vec = [clat * clon, clat * slon, slat]
  end subroutine ecef_to_geodetic_local

  subroutine split_csv_fields(line, fields, nf)
    character(len=*), intent(in) :: line
    character(len=*), intent(out) :: fields(:)
    integer(ik), intent(out) :: nf
    integer(ik) :: i, s, nlen
    nf = 0_ik; s = 1_ik; nlen = len_trim(line)
    fields = ''
    do i = 1_ik, nlen + 1_ik
      if (i > nlen .or. line(i:i) == ',') then
        nf = nf + 1_ik
        if (nf <= size(fields, kind=ik)) fields(nf) = adjustl(line(s:i - 1_ik))
        s = i + 1_ik
      end if
    end do
  end subroutine split_csv_fields

  pure function to_upper_str(s) result(u)
    character(len=*), intent(in) :: s
    character(len=len(s)) :: u
    integer :: i, ic
    u = s
    do i = 1, len(s)
      ic = iachar(u(i:i))
      if (ic >= iachar('a') .and. ic <= iachar('z')) u(i:i) = achar(ic - 32)
    end do
  end function to_upper_str

  pure function to_lower_str(s) result(l)
    character(len=*), intent(in) :: s
    character(len=len(s)) :: l
    integer :: i, ic
    l = s
    do i = 1, len(s)
      ic = iachar(l(i:i))
      if (ic >= iachar('A') .and. ic <= iachar('Z')) l(i:i) = achar(ic + 32)
    end do
  end function to_lower_str

end module apsis_obs_model
