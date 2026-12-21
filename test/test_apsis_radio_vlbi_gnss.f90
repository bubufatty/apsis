! End-to-end closed-loop multi-sensor OD verification across GCRS (Near-Earth) & BCRS_REL (Cislunar):
!   Scenario A: Near-Earth GCRS mixing 3-way USB (CCSDS TDM) + VLBI delay/rate + native RINEX 3 / SP3 / CLK GNSS (polynomial clk + float amb)
!   Scenario B: Near-Earth GCRS native RINEX 3 / SP3 / CLK GNSS with random +-1000 m epoch clock jumps (epoch Schur elimination)
!   Scenario C: Cislunar BCRS_REL mixing 3-way UXB (CCSDS TDM) + VLBI delay/rate + DDOR + Cislunar GNSS (SP3/CLK)
program test_apsis_radio_vlbi_gnss
  use apsis_kinds, only: ik => i32, rk => r64
  use apsis_ksg, only: ksg_options_t, ksg_result_t, ksg_propagate_targets
  use apsis_cislunar, only: apsis_cislunar_accel, apsis_cislunar_load, apsis_cislunar_model_t
  use apsis_cislunar_od, only: run_apsis_cislunar_od_cli
  use apsis_near_earth, only: apsis_near_earth_accel, apsis_near_earth_load, apsis_near_earth_model_t
  use apsis_obs_model, only: apsis_c_light, apsis_gnss_context_t, apsis_obs_eval_t, apsis_obs_t, &
      apsis_station_t, eval_apsis_obs, load_apsis_gnss_context, obs_frame_bcrs_rel, &
      obs_frame_gcrs, obs_kind_gnss_cp, obs_kind_gnss_doppler, obs_kind_gnss_pr, &
      obs_kind_range, obs_kind_range_rate, obs_kind_vlbi_delay, obs_kind_vlbi_delay_rate, &
      obs_media_none, obs_media_radio, obs_path_one_way, obs_path_three_way, &
      parse_iso_utc_epoch, prepare_obs_kinematics
  use apsis_slr_od, only: run_apsis_slr_od_cli
  use apsis_time_service, only: calendar_result_t, tai_to_tt, tai_to_utc, time_conversion_result_t, &
      tt_to_tai, tt_to_tdb_geocentric, utc_to_calendar, utc_to_tai
  use apsis_time_types, only: epoch_t, make_epoch
  implicit none

  character(len=512) :: data_root = 'nextgen', work_dir = '.', eop_manifest, sta_path, sp3_path, clk_path
  type(apsis_near_earth_model_t), target :: ne_model
  type(apsis_cislunar_model_t), target :: cis_model
  type(apsis_station_t) :: sta(3)
  type(apsis_gnss_context_t) :: gnss_ctx
  real(rk), parameter :: mu_e = 3.986004415e14_rk
  real(rk), parameter :: f1_hz = 1575.42e6_rk, f2_hz = 1227.60e6_rk
  logical :: ok
  character(len=256) :: msg

  if (command_argument_count() >= 1) call get_command_argument(1, data_root)
  if (command_argument_count() >= 2) call get_command_argument(2, work_dir)
  eop_manifest = trim(data_root) // '/experiments/droa_cislunar_forecast_20261104/eop/finals2000A.20260928.61340-61360.manifest'

  sta(1)%code = 'GRZL_SYN'; sta(1)%itrs = [4194426.35_rk, 1162693.92_rk, 4647246.60_rk]
  sta(2)%code = 'YAR2_SYN'; sta(2)%itrs = [-2389008.15_rk, 5043329.40_rk, -3078524.80_rk]
  sta(3)%code = '327_SYN';  sta(3)%itrs = [-2252108.069_rk, 4312467.381_rk, 4111981.710_rk]

  sta_path = trim(work_dir) // '/rvg_stations.csv'
  sp3_path = trim(work_dir) // '/rvg_gnss.sp3'
  clk_path = trim(work_dir) // '/rvg_gnss.clk'
  call write_stations_csv(sta_path)

  call run_scenario_a_near_earth()
  call run_scenario_b_epoch_schur()
  call run_scenario_c_cislunar()

  print '(A)', 'PASS test_apsis_radio_vlbi_gnss'

contains

  subroutine unlink_prefix(prefix)
    character(len=*), intent(in) :: prefix
    integer :: u, ios
    character(len=512) :: exts(4), fn
    integer :: i
    exts = ['.solution.json ', '.solution      ', '.residuals.csv ', '.forecast.csv  ']
    do i = 1, 4
      fn = trim(prefix) // trim(exts(i))
      open(newunit=u, file=trim(fn), status='old', iostat=ios)
      if (ios == 0) close(u, status='delete')
    end do
  end subroutine unlink_prefix

  subroutine write_stations_csv(path)
    character(len=*), intent(in) :: path
    integer :: u, i
    open(newunit=u, file=trim(path), status='replace', action='write')
    write(u, '(A)') 'code,x_m,y_m,z_m,source'
    do i = 1, 3
      write(u, '(A,3(",",F16.4),",synthetic")') trim(sta(i)%code), sta(i)%itrs
    end do
    close(u)
  end subroutine write_stations_csv

  ! 6 GPS satellites in 3 planes spanning 2026-11-04 10:00 .. 2026-11-05 16:00 (every 900s)
  subroutine write_constellation_sp3_clk(sp3_file, clk_file)
    character(len=*), intent(in) :: sp3_file, clk_file
    integer :: us, uc, k, sv, plane
    real(rk) :: t_s, a_gnss, omega, inc, raan, u0, u_ang, r_i(3), clk_s, clk_us, x_tmp(3)
    real(rk), parameter :: pi = 3.14159265358979323846_rk
    type(time_conversion_result_t) :: c0, c_tai, cu
    type(epoch_t) :: ep_tt
    type(calendar_result_t) :: cal
    character(len=3) :: sv_id

    a_gnss = 26560000.0_rk
    omega = sqrt(mu_e / (a_gnss ** 3))
    inc = 55.0_rk * pi / 180.0_rk
    c0 = parse_iso_utc_epoch('2026-11-04T10:00:00.000')
    if (.not. c0%has_value) error stop 'SP3 write: parse_iso_utc_epoch failed'
    c0 = utc_to_tai(c0%epoch); if (.not. c0%has_value) error stop 'SP3 write: utc_to_tai failed'
    c0 = tai_to_tt(c0%epoch); if (.not. c0%has_value) error stop 'SP3 write: tai_to_tt failed'

    open(newunit=us, file=trim(sp3_file), status='replace', action='write')
    write(us, '(A)') '#cP2026 11  4 10  0  0.00000000     121 d+D   IGS14 FIT APS '
    write(us, '(A)') '%c G  cc GPS ccc cccc cccc cccc cccc ccccc ccccc ccccc ccccc'

    open(newunit=uc, file=trim(clk_file), status='replace', action='write')
    write(uc, '(A)') '     3.04           C                                       RINEX VERSION / TYPE'
    write(uc, '(A)') 'UTC                                                         TIME SYSTEM ID'
    write(uc, '(A)') '                                                            END OF HEADER'

    do k = 0, 120
      t_s = real(k, rk) * 900.0_rk
      ep_tt = make_epoch(c0%epoch%jd%part1, c0%epoch%jd%part2 + t_s / 86400.0_rk, c0%epoch%scale)
      c_tai = tt_to_tai(ep_tt); cu = tai_to_utc(c_tai%epoch)
      cal = utc_to_calendar(cu%epoch, 6_ik)
      write(us, '("*  ",I4,4(1X,I2.2),1X,F11.8)') &
          cal%year, cal%month, cal%day, cal%hour, cal%minute, &
          real(cal%second, rk) + real(cal%fraction, rk) * 1.0e-6_rk
      do sv = 1, 6
        write(sv_id, '("G",I2.2)') sv
        plane = (sv - 1) / 2
        raan = real(plane, rk) * (120.0_rk * pi / 180.0_rk)
        u0 = mod(sv - 1, 2) * pi + 0.4_rk * real(plane, rk)
        u_ang = u0 + omega * t_s
        x_tmp = [a_gnss * cos(u_ang), a_gnss * sin(u_ang) * cos(inc), a_gnss * sin(u_ang) * sin(inc)]
        r_i(1) = cos(raan) * x_tmp(1) - sin(raan) * x_tmp(2)
        r_i(2) = sin(raan) * x_tmp(1) + cos(raan) * x_tmp(2)
        r_i(3) = x_tmp(3)
        clk_s = 1.0e-4_rk * real(sv, rk) + 1.5e-11_rk * real(sv, rk) * t_s
        clk_us = clk_s * 1.0e6_rk
        write(us, '("P",A3,4F14.6)') sv_id, r_i / 1000.0_rk, clk_us
        write(uc, '("AS ",A3,"  ",I4,4(1X,I2.2),1X,F9.6,"  2   ",ES19.12," ",ES19.12)') &
            sv_id, cal%year, cal%month, cal%day, cal%hour, cal%minute, &
            real(cal%second, rk) + real(cal%fraction, rk) * 1.0e-6_rk, clk_s, 1.0e-11_rk
      end do
    end do
    close(us); close(uc)
  end subroutine write_constellation_sp3_clk

  subroutine ne_truth_cb(time, position, velocity, acceleration, status)
    real(rk), intent(in) :: time, position(:), velocity(:)
    real(rk), intent(out) :: acceleration(:)
    integer(ik), intent(out) :: status
    call apsis_near_earth_accel(ne_model, time, position(1:3), velocity(1:3), acceleration(1:3), status)
  end subroutine ne_truth_cb

  subroutine cis_truth_cb(time, position, velocity, acceleration, status)
    real(rk), intent(in) :: time, position(:), velocity(:)
    real(rk), intent(out) :: acceleration(:)
    integer(ik), intent(out) :: status
    call apsis_cislunar_accel(cis_model, time, position(1:3), velocity(1:3), acceleration(1:3), status)
  end subroutine cis_truth_cb

  subroutine read_ne_json_result(json_path, state_out, b_names, b_vals, nb)
    character(len=*), intent(in) :: json_path
    real(rk), intent(out) :: state_out(6), b_vals(256)
    character(len=64), intent(out) :: b_names(256)
    integer(ik), intent(out) :: nb
    character(len=32768) :: line
    integer :: u, ios, p1, p2, pos, q1, q2
    open(newunit=u, file=trim(json_path), status='old', action='read')
    state_out = 0.0_rk; b_names = ''; b_vals = 0.0_rk; nb = 0_ik
    do
      read(u, '(A)', iostat=ios) line
      if (ios /= 0) exit
      if (index(line, '"state": [') > 0) then
        p1 = index(line, '[') + 1; p2 = index(line, ']') - 1
        if (p2 >= p1) read(line(p1:p2), *) state_out
      else if (index(line, '"bias_names": [') > 0) then
        p1 = index(line, '[') + 1; p2 = index(line, ']') - 1
        if (p2 < p1) cycle
        pos = p1
        do
          q1 = index(line(pos:p2), '"')
          if (q1 == 0) exit
          q1 = pos + q1
          q2 = index(line(q1:p2), '"')
          if (q2 == 0) exit
          if (nb >= size(b_names)) exit
          nb = nb + 1_ik
          b_names(nb) = line(q1:q1 + q2 - 2)
          pos = q1 + q2
        end do
      else if (index(line, '"bias_values": [') > 0) then
        p1 = index(line, '[') + 1; p2 = index(line, ']') - 1
        if (nb > 0 .and. p2 >= p1) read(line(p1:p2), *) b_vals(1:nb)
      end if
    end do
    close(u)
  end subroutine read_ne_json_result

  integer(ik) function find_name_idx(names, n, target_name) result(idx)
    character(len=*), intent(in) :: names(:), target_name
    integer(ik), intent(in) :: n
    integer(ik) :: i
    idx = 0_ik
    do i = 1_ik, n
      if (trim(names(i)) == trim(target_name)) then
        idx = i; return
      end if
    end do
  end function find_name_idx

  ! Scenario A: Near-Earth GCRS mixing 3-way USB (TDM) + VLBI delay/rate (TDM) + native RINEX 3/SP3/CLK GNSS
  subroutine run_scenario_a_near_earth()
    integer(ik), parameter :: n_ep = 24_ik, n_sv = 6_ik
    real(rk) :: q_true(3), v_true(3), a_sat(3), targets(n_ep), obs_ts(n_ep), dt_ep
    real(rk) :: true_rb, true_db, true_vclk, true_vdrf, true_gclk0, true_gclk1, true_amb
    real(rk) :: solved(6), b_vals(256), pos_err, vel_err, t_mid, c1c, c2w, l1c, l2w, d1c
    real(rk) :: iono1, iono2, lam1, lam2, stec, p_pr, p_cp, p_dop, vlbi_d, vlbi_r, usb_r, usb_d
    character(len=64) :: b_names(256)
    character(len=512) :: tdm_a, rnx_a, nml_a, out_a
    type(apsis_obs_t), allocatable :: obs_a(:)
    type(apsis_obs_eval_t) :: ev
    type(ksg_options_t) :: ksg_opt
    type(ksg_result_t) :: ksg_res
    type(time_conversion_result_t) :: c_tai, c_utc
    type(epoch_t) :: tt_i
    type(calendar_result_t) :: cal
    integer :: ut, ur, i, k, sv, u_nml, lli_val
    integer(ik) :: n_rows, nb, idx_rb, idx_db, idx_vc, idx_vd, idx_gc0, idx_gc1, idx_a1, idx_a2, st, n_tot
    character(len=3) :: sv_id
    character(len=40) :: ep_str(n_ep)

    print '(A)', '--- Scenario A: Near-Earth GCRS mixed 3-way USB + VLBI + RINEX3 GNSS ---'
    q_true = [-4.588709812715679e6_rk, 9.938783141021026e6_rk, 5.465064870093890e6_rk]
    v_true = [2.962691759184323e3_rk, -1.215398883392616e3_rk, 4.735224665098752e3_rk]
    call apsis_near_earth_load(ne_model, data_root, eop_manifest, '2026-11-05T00:00:00.000', &
        406.965_rk, 0.282743338823_rk, 1.0_rk, 0.282743338823_rk, 30_ik, ok)
    if (.not. ok) error stop 'Scen A NE load failed'
    call write_constellation_sp3_clk(sp3_path, clk_path)
    call load_apsis_gnss_context(sp3_path, clk_path, gnss_ctx, ok, msg)
    if (.not. ok) error stop 'Scen A GNSS load failed: ' // trim(msg)

    dt_ep = 600.0_rk
    do i = 1_ik, n_ep
      targets(i) = real(i - 1_ik, rk) * dt_ep
      tt_i = make_epoch(ne_model%tt_start%jd%part1, ne_model%tt_start%jd%part2 + targets(i) / 86400.0_rk, ne_model%tt_start%scale)
      c_tai = tt_to_tai(tt_i); c_utc = tai_to_utc(c_tai%epoch)
      cal = utc_to_calendar(c_utc%epoch, 3_ik)
      write(ep_str(i), '(I4.4,"-",I2.2,"-",I2.2,"T",I2.2,":",I2.2,":",I2.2,".",I3.3)') &
          cal%year, cal%month, cal%day, cal%hour, cal%minute, cal%second, cal%fraction
    end do
    t_mid = 0.5_rk * (targets(1) + targets(n_ep))

    ksg_opt%step_seconds = 60.0_rk; ksg_opt%order = 14_ik; ksg_opt%compensated = .true.
    call ksg_propagate_targets(0.0_rk, q_true, v_true, targets, ne_truth_cb, ksg_opt, ksg_res)
    if (.not. ksg_res%valid) error stop 'Scen A truth prop failed'

    ! Build helper obs array: 4 TDM rows + n_sv GNSS PR/CP/DOP per epoch
    n_tot = n_ep * (4_ik + 3_ik * n_sv)
    allocate(obs_a(n_tot))
    k = 0_ik
    do i = 1_ik, n_ep
      ! USB 3-way RANGE (Rx GRZL_SYN, Tx YAR2_SYN)
      k = k + 1_ik; obs_a(k) = apsis_obs_t()
      obs_a(k)%utc = ep_str(i); obs_a(k)%kind = obs_kind_range; obs_a(k)%path_mode = obs_path_three_way
      obs_a(k)%two_way = .true.; obs_a(k)%station_idx = 1_ik; obs_a(k)%station2_idx = 2_ik
      obs_a(k)%media = obs_media_radio; obs_a(k)%has_met = .true.
      obs_a(k)%pressure_hpa = 1012.0_rk; obs_a(k)%temp_k = 289.0_rk; obs_a(k)%rh_pct = 55.0_rk
      obs_a(k)%carrier_freq_hz = 2.25e9_rk; obs_a(k)%vtec_tecu = 25.0_rk; obs_a(k)%vtec2_tecu = 18.0_rk
      obs_a(k)%turnaround_ratio = 240.0_rk / 221.0_rk; obs_a(k)%transponder_delay_s = 1.5e-6_rk
      ! USB 3-way counted Doppler
      k = k + 1_ik; obs_a(k) = obs_a(k - 1_ik)
      obs_a(k)%kind = obs_kind_range_rate; obs_a(k)%count_time_s = 10.0_rk
      ! VLBI delay (GRZL_SYN / 327_SYN)
      k = k + 1_ik; obs_a(k) = apsis_obs_t()
      obs_a(k)%utc = ep_str(i); obs_a(k)%kind = obs_kind_vlbi_delay; obs_a(k)%path_mode = obs_path_one_way
      obs_a(k)%two_way = .false.; obs_a(k)%station_idx = 1_ik; obs_a(k)%station2_idx = 3_ik
      obs_a(k)%media = obs_media_radio; obs_a(k)%has_met = .true.
      obs_a(k)%pressure_hpa = 1012.0_rk; obs_a(k)%temp_k = 289.0_rk; obs_a(k)%rh_pct = 55.0_rk
      obs_a(k)%carrier_freq_hz = 8.4e9_rk; obs_a(k)%vtec_tecu = 25.0_rk; obs_a(k)%vtec2_tecu = 18.0_rk
      ! VLBI delay rate (counted 10s)
      k = k + 1_ik; obs_a(k) = obs_a(k - 1_ik)
      obs_a(k)%kind = obs_kind_vlbi_delay_rate; obs_a(k)%count_time_s = 10.0_rk
      do sv = 1_ik, n_sv
        write(sv_id, '("G",I2.2)') sv
        k = k + 1_ik; obs_a(k) = apsis_obs_t()
        obs_a(k)%utc = ep_str(i); obs_a(k)%kind = obs_kind_gnss_pr; obs_a(k)%path_mode = obs_path_one_way
        obs_a(k)%two_way = .false.; obs_a(k)%gnss_sv_id = sv_id; obs_a(k)%media = obs_media_radio
        k = k + 1_ik; obs_a(k) = obs_a(k - 1_ik); obs_a(k)%kind = obs_kind_gnss_cp
        k = k + 1_ik; obs_a(k) = obs_a(k - 2_ik); obs_a(k)%kind = obs_kind_gnss_doppler
      end do
    end do
    call prepare_obs_kinematics(obs_a, sta, obs_frame_gcrs, ne_model%eop_table, ne_model%ephemeris%value, &
        ne_model%tt_start, .true., n_rows)

    tdm_a = trim(work_dir) // '/scen_a.tdm'
    rnx_a = trim(work_dir) // '/scen_a.rnx'
    nml_a = trim(work_dir) // '/scen_a.nml'
    out_a = trim(work_dir) // '/scen_a_fit'
    call unlink_prefix(out_a)

    true_rb = 12.5_rk
    true_db = -0.08_rk
    true_vclk = 4.5e-7_rk
    true_vdrf = -2.0e-11_rk
    true_gclk0 = 350.0_rk
    true_gclk1 = 0.15_rk
    lam1 = apsis_c_light / f1_hz
    lam2 = apsis_c_light / f2_hz

    open(newunit=ut, file=trim(tdm_a), status='replace', action='write')
    write(ut, '(A)') 'CCSDS_TDM_VERS = 2.0'
    ! Block 1: 3-way USB RANGE + DOPPLER_INTEGRATED
    write(ut, '(A)') 'META_START'
    write(ut, '(A)') 'TIME_SYSTEM = UTC'
    write(ut, '(A)') 'PARTICIPANT_1 = YAR2_SYN'
    write(ut, '(A)') 'PARTICIPANT_2 = LAGEOS_SYN'
    write(ut, '(A)') 'PARTICIPANT_3 = GRZL_SYN'
    write(ut, '(A)') 'PATH = 1,2,3'
    write(ut, '(A)') 'INTEGRATION_INTERVAL = 10.0'
    write(ut, '(A)') 'INTEGRATION_REF = MIDDLE'
    write(ut, '(A)') 'TRANSMIT_FREQ_1 = 2071875000.0'
    write(ut, '(A)') 'TURNAROUND_NUMERATOR = 240'
    write(ut, '(A)') 'TURNAROUND_DENOMINATOR = 221'
    write(ut, '(A)') 'TRANSPONDER_DELAY = 1.5e-6'
    write(ut, '(A)') 'RANGE_UNITS = m'
    write(ut, '(A)') 'DOPPLER_UNITS = m/s'
    write(ut, '(A)') 'SIGMA_RANGE = 0.25'
    write(ut, '(A)') 'SIGMA_DOPPLER = 0.002'
    write(ut, '(A)') 'META_STOP'
    write(ut, '(A)') 'DATA_START'
    write(ut, '(A)') 'PRESSURE = ' // trim(ep_str(1)) // ' 1012.0'
    write(ut, '(A)') 'TEMPERATURE = ' // trim(ep_str(1)) // ' 289.0'
    write(ut, '(A)') 'RHUMIDITY = ' // trim(ep_str(1)) // ' 55.0'
    write(ut, '(A)') 'VTEC = ' // trim(ep_str(1)) // ' 25.0'
    write(ut, '(A)') 'VTEC_2 = ' // trim(ep_str(1)) // ' 18.0'

    open(newunit=ur, file=trim(rnx_a), status='replace', action='write')
    write(ur, '(A)') '     3.04           OBSERVATION DATA    M (MIXED)           RINEX VERSION / TYPE'
    write(ur, '(A)') 'APSIS_LEO                                                   MARKER NAME'
    write(ur, '(A)') '  2026    11     5     0     0    0.0000000     UTC         TIME OF FIRST OBS'
    write(ur, '(A)') 'G    5 C1C C2W L1C L2W D1C                                  SYS / # / OBS TYPES'
    write(ur, '(A)') '                                                            END OF HEADER'

    do i = 1_ik, n_ep
      call apsis_near_earth_accel(ne_model, targets(i), ksg_res%target_positions(:, i), ksg_res%target_velocities(:, i), a_sat, st)
      k = (i - 1_ik) * (4_ik + 3_ik * n_sv)
      ! USB RANGE
      call eval_apsis_obs(obs_a(k + 1_ik), obs_frame_gcrs, ne_model%eop_table, ne_model%ephemeris%value, ne_model%earth_gm, &
          ksg_res%target_positions(:, i), ksg_res%target_velocities(:, i), a_sat, ev, gnss_ctx)
      usb_r = ev%computed(1) + true_rb
      write(ut, '(A,A,1X,ES24.16E3)') 'RANGE = ', trim(ep_str(i)), usb_r
      ! USB DOPPLER
      call eval_apsis_obs(obs_a(k + 2_ik), obs_frame_gcrs, ne_model%eop_table, ne_model%ephemeris%value, ne_model%earth_gm, &
          ksg_res%target_positions(:, i), ksg_res%target_velocities(:, i), a_sat, ev, gnss_ctx)
      usb_d = ev%computed(1) + true_db
      write(ut, '(A,A,1X,ES24.16E3)') 'DOPPLER_INTEGRATED = ', trim(ep_str(i)), usb_d
    end do
    write(ut, '(A)') 'DATA_STOP'

    ! Block 2: VLBI_DELAY + VLBI_DELAY_RATE
    write(ut, '(A)') 'META_START'
    write(ut, '(A)') 'TIME_SYSTEM = UTC'
    write(ut, '(A)') 'PARTICIPANT_1 = GRZL_SYN'
    write(ut, '(A)') 'PARTICIPANT_2 = 327_SYN'
    write(ut, '(A)') 'INTEGRATION_INTERVAL = 10.0'
    write(ut, '(A)') 'INTEGRATION_REF = MIDDLE'
    write(ut, '(A)') 'TRANSMIT_FREQ_1 = 8400000000.0'
    write(ut, '(A)') 'SIGMA_VLBI = 5.0e-10'
    write(ut, '(A)') 'SIGMA_VLBI_RATE = 5.0e-13'
    write(ut, '(A)') 'META_STOP'
    write(ut, '(A)') 'DATA_START'
    write(ut, '(A)') 'PRESSURE = ' // trim(ep_str(1)) // ' 1012.0'
    write(ut, '(A)') 'TEMPERATURE = ' // trim(ep_str(1)) // ' 289.0'
    write(ut, '(A)') 'RHUMIDITY = ' // trim(ep_str(1)) // ' 55.0'
    write(ut, '(A)') 'VTEC = ' // trim(ep_str(1)) // ' 25.0'
    write(ut, '(A)') 'VTEC_2 = ' // trim(ep_str(1)) // ' 18.0'
    do i = 1_ik, n_ep
      call apsis_near_earth_accel(ne_model, targets(i), ksg_res%target_positions(:, i), ksg_res%target_velocities(:, i), a_sat, st)
      k = (i - 1_ik) * (4_ik + 3_ik * n_sv)
      call eval_apsis_obs(obs_a(k + 3_ik), obs_frame_gcrs, ne_model%eop_table, ne_model%ephemeris%value, ne_model%earth_gm, &
          ksg_res%target_positions(:, i), ksg_res%target_velocities(:, i), a_sat, ev, gnss_ctx)
      vlbi_d = ev%computed(1) + true_vclk + true_vdrf * (targets(i) - t_mid)
      write(ut, '(A,A,1X,ES24.16E3)') 'VLBI_DELAY = ', trim(ep_str(i)), vlbi_d
      call eval_apsis_obs(obs_a(k + 4_ik), obs_frame_gcrs, ne_model%eop_table, ne_model%ephemeris%value, ne_model%earth_gm, &
          ksg_res%target_positions(:, i), ksg_res%target_velocities(:, i), a_sat, ev, gnss_ctx)
      vlbi_r = ev%computed(1) + true_vdrf
      write(ut, '(A,A,1X,ES24.16E3)') 'VLBI_DELAY_RATE = ', trim(ep_str(i)), vlbi_r

      ! RINEX 3 epoch + 6 SVs
      c_tai = tt_to_tai(make_epoch(ne_model%tt_start%jd%part1, ne_model%tt_start%jd%part2 + targets(i) / 86400.0_rk, ne_model%tt_start%scale))
      c_utc = tai_to_utc(c_tai%epoch)
      cal = utc_to_calendar(c_utc%epoch, 6_ik)
      write(ur, '("> ",I4,4(1X,I2.2),1X,F10.7,"  0",I3)') &
          cal%year, cal%month, cal%day, cal%hour, cal%minute, &
          real(cal%second, rk) + real(cal%fraction, rk) * 1.0e-6_rk, n_sv
      do sv = 1_ik, n_sv
        write(sv_id, '("G",I2.2)') sv
        call eval_apsis_obs(obs_a(k + 4_ik + 3_ik * (sv - 1_ik) + 1_ik), obs_frame_gcrs, ne_model%eop_table, &
            ne_model%ephemeris%value, ne_model%earth_gm, ksg_res%target_positions(:, i), ksg_res%target_velocities(:, i), a_sat, ev, gnss_ctx)
        p_pr = ev%computed(1)
        call eval_apsis_obs(obs_a(k + 4_ik + 3_ik * (sv - 1_ik) + 2_ik), obs_frame_gcrs, ne_model%eop_table, &
            ne_model%ephemeris%value, ne_model%earth_gm, ksg_res%target_positions(:, i), ksg_res%target_velocities(:, i), a_sat, ev, gnss_ctx)
        p_cp = ev%computed(1)
        call eval_apsis_obs(obs_a(k + 4_ik + 3_ik * (sv - 1_ik) + 3_ik), obs_frame_gcrs, ne_model%eop_table, &
            ne_model%ephemeris%value, ne_model%earth_gm, ksg_res%target_positions(:, i), ksg_res%target_velocities(:, i), a_sat, ev, gnss_ctx)
        p_dop = ev%computed(1)

        stec = 15.0_rk + real(sv, rk)
        iono1 = 40.3e16_rk * stec / (f1_hz * f1_hz)
        iono2 = 40.3e16_rk * stec / (f2_hz * f2_hz)
        lli_val = 0
        true_amb = 120.0_rk + 60.0_rk * real(sv, rk)
        if (sv == 1_ik .and. i >= 13_ik) then
          true_amb = true_amb + 250.0_rk
          if (i == 13_ik) lli_val = 1
        end if
        c1c = p_pr + true_gclk0 + true_gclk1 * (targets(i) - t_mid) + iono1
        c2w = p_pr + true_gclk0 + true_gclk1 * (targets(i) - t_mid) + iono2
        l1c = (p_cp + true_gclk0 + true_gclk1 * (targets(i) - t_mid) - iono1 + true_amb) / lam1
        l2w = (p_cp + true_gclk0 + true_gclk1 * (targets(i) - t_mid) - iono2 + true_amb) / lam2
        d1c = -(p_dop + true_gclk1) / lam1
        if (lli_val == 1) then
          write(ur, '(A3,2(F14.3,2X),2(F14.3,"1 "),F14.3)') sv_id, c1c, c2w, l1c, l2w, d1c
        else
          write(ur, '(A3,5(F14.3,2X))') sv_id, c1c, c2w, l1c, l2w, d1c
        end if
      end do
    end do
    write(ut, '(A)') 'DATA_STOP'
    close(ut); close(ur)
    deallocate(obs_a)

    open(newunit=u_nml, file=trim(nml_a), status='replace', action='write')
    write(u_nml, '(A)') '&near_earth_od'
    write(u_nml, '(A)') " epoch_utc='2026-11-05T00:00:00.000'"
    write(u_nml, '(A,6(ES24.16E3,A))') ' state=', q_true(1)+1200.0_rk, ', ', q_true(2)-950.0_rk, ', ', q_true(3)+800.0_rk, &
        ', ', v_true(1)-0.6_rk, ', ', v_true(2)+0.5_rk, ', ', v_true(3)-0.4_rk, ''
    write(u_nml, '(A)') " eop_manifest='" // trim(eop_manifest) // "'"
    write(u_nml, '(A)') " station_csv='" // trim(sta_path) // "'"
    write(u_nml, '(A)') " tdm_file='" // trim(tdm_a) // "'"
    write(u_nml, '(A)') " gnss_rinex_file='" // trim(rnx_a) // "'"
    write(u_nml, '(A)') " gnss_sp3_file='" // trim(sp3_path) // "'"
    write(u_nml, '(A)') " gnss_clk_file='" // trim(clk_path) // "'"
    write(u_nml, '(A)') " range_bias_groups='TDM_RANGE_GRZL_SYN_YAR2_SYN'"
    write(u_nml, '(A)') " doppler_bias_groups='TDM_DOPPLER_GRZL_SYN_YAR2_SYN'"
    write(u_nml, '(A)') " vlbi_clock_groups='auto'"
    write(u_nml, '(A)') " gnss_clock_mode='polynomial'"
    write(u_nml, '(A)') ' estimate_gnss_amb=.true.'
    write(u_nml, '(A)') ' estimate_rtn=.false.'
    write(u_nml, '(A)') ' gravity_degree=30'
    write(u_nml, '(A)') ' forecast_days=0.0'
    write(u_nml, '(A)') '/'
    close(u_nml)

    call run_apsis_slr_od_cli(nml_a, out_a, data_root)
    call read_ne_json_result(trim(out_a) // '.solution.json', solved, b_names, b_vals, nb)
    pos_err = norm2(solved(1:3) - q_true)
    vel_err = norm2(solved(4:6) - v_true)
    idx_rb = find_name_idx(b_names, nb, 'range_bias.TDM_RANGE_GRZL_SYN_YAR2_SYN')
    idx_db = find_name_idx(b_names, nb, 'doppler_bias.TDM_DOPPLER_GRZL_SYN_YAR2_SYN')
    idx_vc = find_name_idx(b_names, nb, 'vlbi_clk.TDM_VLBI_GRZL_SYN_327_SYN')
    idx_vd = find_name_idx(b_names, nb, 'vlbi_drift.TDM_VLBI_GRZL_SYN_327_SYN')
    idx_gc0 = find_name_idx(b_names, nb, 'gnss.rx_clk_m')
    idx_gc1 = find_name_idx(b_names, nb, 'gnss.rx_clk_drift_m_s')
    idx_a1 = find_name_idx(b_names, nb, 'gnss_amb.GNSS_AMB_G01_1')
    idx_a2 = find_name_idx(b_names, nb, 'gnss_amb.GNSS_AMB_G01_2')
    if (idx_rb <= 0 .or. idx_db <= 0 .or. idx_vc <= 0 .or. idx_vd <= 0 .or. &
        idx_gc0 <= 0 .or. idx_gc1 <= 0 .or. idx_a1 <= 0 .or. idx_a2 <= 0) then
      error stop 'Scen A expected bias names missing'
    end if
    if (nb /= 13_ik) error stop 'Scen A unexpected bias count (pass split mismatch)'
    print '(A,ES10.3,A,ES10.3)', 'Scen A recovered pos_err_m=', pos_err, ' vel_err_m_s=', vel_err
    print '(A,F10.5,A,F10.6,A,ES11.4,A,F10.4,A,F10.6)', 'Scen A biases: rb=', b_vals(idx_rb), &
        ' db=', b_vals(idx_db), ' vclk=', b_vals(idx_vc), ' gclk0=', b_vals(idx_gc0), ' gclk1=', b_vals(idx_gc1)
    if (pos_err > 1.0e-3_rk .or. vel_err > 1.0e-5_rk) error stop 'Scen A orbit failed'
    if (abs(b_vals(idx_rb) - true_rb) > 1.0e-2_rk) error stop 'Scen A range bias failed'
    if (abs(b_vals(idx_db) - true_db) > 1.0e-4_rk) error stop 'Scen A doppler bias failed'
    if (abs(b_vals(idx_vc) - true_vclk) > 1.0e-10_rk) error stop 'Scen A vlbi clk failed'
    if (abs(b_vals(idx_vd) - true_vdrf) > 1.0e-14_rk) error stop 'Scen A vlbi drift failed'
    if (abs(b_vals(idx_gc0) - true_gclk0) > 1.0e-2_rk) error stop 'Scen A gnss clk0 failed'
    if (abs(b_vals(idx_gc1) - true_gclk1) > 1.0e-4_rk) error stop 'Scen A gnss clk1 failed'
    if (abs(b_vals(idx_a1) - 180.0_rk) > 1.0e-2_rk) error stop 'Scen A gnss amb G01_1 failed'
    if (abs(b_vals(idx_a2) - 430.0_rk) > 1.0e-2_rk) error stop 'Scen A gnss amb G01_2 failed'
  end subroutine run_scenario_a_near_earth

  ! Scenario B: Near-Earth GCRS RINEX 3 + SP3/CLK with random +-1000 m per-epoch clock jumps (epoch Schur elimination)
  subroutine run_scenario_b_epoch_schur()
    integer(ik), parameter :: n_ep = 20_ik, n_sv = 6_ik
    real(rk) :: q_true(3), v_true(3), a_sat(3), targets(n_ep), dt_ep, jump_m
    real(rk) :: iono1, iono2, lam1, lam2, stec, p_pr, p_cp, c1c, c2w, l1c, l2w, true_amb
    real(rk) :: solved(6), b_vals(256), pos_err, vel_err
    character(len=64) :: b_names(256)
    character(len=512) :: rnx_b, nml_b, out_b
    type(apsis_obs_t), allocatable :: obs_b(:)
    type(apsis_obs_eval_t) :: ev
    type(ksg_options_t) :: ksg_opt
    type(ksg_result_t) :: ksg_res
    type(time_conversion_result_t) :: c_tai, c_utc
    type(epoch_t) :: tt_i
    type(calendar_result_t) :: cal
    integer :: ur, u_nml, i, k, sv
    integer(ik) :: n_rows, nb, st, n_tot
    character(len=3) :: sv_id
    character(len=40) :: ep_str(n_ep)

    print '(A)', '--- Scenario B: Near-Earth GCRS GNSS epoch-clock Schur elimination (+-1000m jumps) ---'
    q_true = [-4.588709812715679e6_rk, 9.938783141021026e6_rk, 5.465064870093890e6_rk]
    v_true = [2.962691759184323e3_rk, -1.215398883392616e3_rk, 4.735224665098752e3_rk]
    dt_ep = 600.0_rk
    do i = 1_ik, n_ep
      targets(i) = real(i - 1_ik, rk) * dt_ep
      tt_i = make_epoch(ne_model%tt_start%jd%part1, ne_model%tt_start%jd%part2 + targets(i) / 86400.0_rk, ne_model%tt_start%scale)
      c_tai = tt_to_tai(tt_i); c_utc = tai_to_utc(c_tai%epoch)
      cal = utc_to_calendar(c_utc%epoch, 3_ik)
      write(ep_str(i), '(I4.4,"-",I2.2,"-",I2.2,"T",I2.2,":",I2.2,":",I2.2,".",I3.3)') &
          cal%year, cal%month, cal%day, cal%hour, cal%minute, cal%second, cal%fraction
    end do
    ksg_opt%step_seconds = 60.0_rk; ksg_opt%order = 14_ik; ksg_opt%compensated = .true.
    call ksg_propagate_targets(0.0_rk, q_true, v_true, targets, ne_truth_cb, ksg_opt, ksg_res)

    n_tot = n_ep * 2_ik * n_sv
    allocate(obs_b(n_tot))
    k = 0_ik
    do i = 1_ik, n_ep
      do sv = 1_ik, n_sv
        write(sv_id, '("G",I2.2)') sv
        k = k + 1_ik; obs_b(k) = apsis_obs_t()
        obs_b(k)%utc = ep_str(i); obs_b(k)%kind = obs_kind_gnss_pr; obs_b(k)%path_mode = obs_path_one_way
        obs_b(k)%two_way = .false.; obs_b(k)%gnss_sv_id = sv_id; obs_b(k)%media = obs_media_radio
        k = k + 1_ik; obs_b(k) = obs_b(k - 1_ik); obs_b(k)%kind = obs_kind_gnss_cp
      end do
    end do
    call prepare_obs_kinematics(obs_b, sta, obs_frame_gcrs, ne_model%eop_table, ne_model%ephemeris%value, &
        ne_model%tt_start, .true., n_rows)

    rnx_b = trim(work_dir) // '/scen_b.rnx'
    nml_b = trim(work_dir) // '/scen_b.nml'
    out_b = trim(work_dir) // '/scen_b_fit'
    call unlink_prefix(out_b)
    lam1 = apsis_c_light / f1_hz; lam2 = apsis_c_light / f2_hz

    open(newunit=ur, file=trim(rnx_b), status='replace', action='write')
    write(ur, '(A)') '     3.04           OBSERVATION DATA    M (MIXED)           RINEX VERSION / TYPE'
    write(ur, '(A)') 'APSIS_EPOCH_CLK                                             MARKER NAME'
    write(ur, '(A)') '  2026    11     5     0     0    0.0000000     UTC         TIME OF FIRST OBS'
    write(ur, '(A)') 'G    4 C1C C2W L1C L2W                                      SYS / # / OBS TYPES'
    write(ur, '(A)') '                                                            END OF HEADER'

    do i = 1_ik, n_ep
      call apsis_near_earth_accel(ne_model, targets(i), ksg_res%target_positions(:, i), ksg_res%target_velocities(:, i), a_sat, st)
      jump_m = 1000.0_rk * sin(3.7_rk * real(i, rk))
      c_tai = tt_to_tai(make_epoch(ne_model%tt_start%jd%part1, ne_model%tt_start%jd%part2 + targets(i) / 86400.0_rk, ne_model%tt_start%scale))
      c_utc = tai_to_utc(c_tai%epoch); cal = utc_to_calendar(c_utc%epoch, 6_ik)
      write(ur, '("> ",I4,4(1X,I2.2),1X,F10.7,"  0",I3)') &
          cal%year, cal%month, cal%day, cal%hour, cal%minute, &
          real(cal%second, rk) + real(cal%fraction, rk) * 1.0e-6_rk, n_sv
      k = (i - 1_ik) * 2_ik * n_sv
      do sv = 1_ik, n_sv
        write(sv_id, '("G",I2.2)') sv
        call eval_apsis_obs(obs_b(k + 2_ik * (sv - 1_ik) + 1_ik), obs_frame_gcrs, ne_model%eop_table, &
            ne_model%ephemeris%value, ne_model%earth_gm, ksg_res%target_positions(:, i), ksg_res%target_velocities(:, i), a_sat, ev, gnss_ctx)
        p_pr = ev%computed(1)
        call eval_apsis_obs(obs_b(k + 2_ik * (sv - 1_ik) + 2_ik), obs_frame_gcrs, ne_model%eop_table, &
            ne_model%ephemeris%value, ne_model%earth_gm, ksg_res%target_positions(:, i), ksg_res%target_velocities(:, i), a_sat, ev, gnss_ctx)
        p_cp = ev%computed(1)
        stec = 10.0_rk
        iono1 = 40.3e16_rk * stec / (f1_hz * f1_hz); iono2 = 40.3e16_rk * stec / (f2_hz * f2_hz)
        true_amb = 200.0_rk + 50.0_rk * real(sv, rk)
        c1c = p_pr + jump_m + iono1
        c2w = p_pr + jump_m + iono2
        l1c = (p_cp + jump_m - iono1 + true_amb) / lam1
        l2w = (p_cp + jump_m - iono2 + true_amb) / lam2
        write(ur, '(A3,4(F14.3,2X))') sv_id, c1c, c2w, l1c, l2w
      end do
    end do
    close(ur); deallocate(obs_b)

    open(newunit=u_nml, file=trim(nml_b), status='replace', action='write')
    write(u_nml, '(A)') '&near_earth_od'
    write(u_nml, '(A)') " epoch_utc='2026-11-05T00:00:00.000'"
    write(u_nml, '(A,6(ES24.16E3,A))') ' state=', q_true(1)+1500.0_rk, ', ', q_true(2)-1100.0_rk, ', ', q_true(3)+900.0_rk, &
        ', ', v_true(1)+0.7_rk, ', ', v_true(2)-0.6_rk, ', ', v_true(3)+0.5_rk, ''
    write(u_nml, '(A)') " eop_manifest='" // trim(eop_manifest) // "'"
    write(u_nml, '(A)') " gnss_rinex_file='" // trim(rnx_b) // "'"
    write(u_nml, '(A)') " gnss_sp3_file='" // trim(sp3_path) // "'"
    write(u_nml, '(A)') " gnss_clk_file='" // trim(clk_path) // "'"
    write(u_nml, '(A)') ' gnss_use_doppler=.false.'
    write(u_nml, '(A)') " gnss_clock_mode='epoch'"
    write(u_nml, '(A)') ' estimate_gnss_amb=.true.'
    write(u_nml, '(A)') ' estimate_rtn=.false.'
    write(u_nml, '(A)') ' gravity_degree=30'
    write(u_nml, '(A)') ' forecast_days=0.0'
    write(u_nml, '(A)') '/'
    close(u_nml)

    call run_apsis_slr_od_cli(nml_b, out_b, data_root)
    call read_ne_json_result(trim(out_b) // '.solution.json', solved, b_names, b_vals, nb)
    pos_err = norm2(solved(1:3) - q_true)
    vel_err = norm2(solved(4:6) - v_true)
    print '(A,ES10.3,A,ES10.3)', 'Scen B Schur recovered pos_err_m=', pos_err, ' vel_err_m_s=', vel_err
    if (pos_err > 1.0e-3_rk .or. vel_err > 1.0e-5_rk) error stop 'Scen B Schur recovery failed'
  end subroutine run_scenario_b_epoch_schur

  ! Scenario C: Cislunar BCRS_REL mixing 3-way UXB (TDM) + VLBI delay/rate + DDOR (TDM) + sparse Cislunar GNSS CSV
  subroutine run_scenario_c_cislunar()
    integer(ik), parameter :: n_ep = 24_ik
    real(rk) :: q_true(3), v_true(3), a_sat(3), targets(n_ep), dt_ep, t_mid
    real(rk) :: true_rb, true_vclk, true_vdrf, true_gclk0, true_gclk1
    real(rk) :: solved(64), pos_err, vel_err, uxb_r, vlbi_d, vlbi_r, ddor_d
    character(len=64) :: p_ids(64)
    character(len=512) :: tdm_c, csv_c, nml_c, out_c
    character(len=16384) :: line
    type(apsis_obs_t), allocatable :: obs_c(:)
    type(apsis_obs_eval_t) :: ev
    type(ksg_options_t) :: ksg_opt
    type(ksg_result_t) :: ksg_res
    type(time_conversion_result_t) :: c_tai, c_utc, c_tdb
    type(epoch_t) :: tdb_i
    type(calendar_result_t) :: cal
    integer :: ut, uc, u_nml, u_js, ios, i, k, sv1, sv2, p1, p2, pos, q1, q2
    integer(ik) :: n_rows, st, n_tot, np_read, idx_rb, idx_vc, idx_vd, idx_gc0, idx_gc1
    character(len=3) :: sv1_id, sv2_id
    character(len=40) :: ep_str(n_ep)

    print '(A)', '--- Scenario C: Cislunar BCRS_REL mixed 3-way UXB + VLBI + DDOR + Cislunar GNSS ---'
    q_true = [-3.9204594751785493e8_rk, 1.7938031670559400e8_rk, 8.5453324540798008e7_rk]
    v_true = [-2.2703929914806756e2_rk, -6.3298625689092489e2_rk, -3.6291617653085399e2_rk]
    call apsis_cislunar_load(cis_model, data_root, 'DE430', eop_manifest, '2026-11-04T12:00:00.000', .false., 0.0_rk, ok)
    if (.not. ok) error stop 'Scen C Cislunar load failed'

    dt_ep = 1800.0_rk
    do i = 1_ik, n_ep
      targets(i) = real(i - 1_ik, rk) * dt_ep
      tdb_i = make_epoch(cis_model%tdb_start%jd%part1, cis_model%tdb_start%jd%part2 + targets(i) / 86400.0_rk, cis_model%tdb_start%scale)
      ! Write UTC timestamps matching TDB offset closely
      c_tai = tt_to_tai(make_epoch(cis_model%tt_start%jd%part1, cis_model%tt_start%jd%part2 + targets(i) / 86400.0_rk, cis_model%tt_start%scale))
      c_utc = tai_to_utc(c_tai%epoch)
      cal = utc_to_calendar(c_utc%epoch, 3_ik)
      write(ep_str(i), '(I4.4,"-",I2.2,"-",I2.2,"T",I2.2,":",I2.2,":",I2.2,".",I3.3)') &
          cal%year, cal%month, cal%day, cal%hour, cal%minute, cal%second, cal%fraction
    end do

    ! Propagate at exact UTC->TDB timestamps so truth matches prepare_obs_kinematics
    n_tot = n_ep * 7_ik
    allocate(obs_c(n_tot))
    k = 0_ik
    do i = 1_ik, n_ep
      ! 1: UXB 3-way RANGE (GRZL_SYN Rx / YAR2_SYN Tx)
      k = k + 1_ik; obs_c(k) = apsis_obs_t()
      obs_c(k)%utc = ep_str(i); obs_c(k)%kind = obs_kind_range; obs_c(k)%path_mode = obs_path_three_way
      obs_c(k)%two_way = .true.; obs_c(k)%station_idx = 1_ik; obs_c(k)%station2_idx = 2_ik
      obs_c(k)%media = obs_media_radio; obs_c(k)%has_met = .true.
      obs_c(k)%pressure_hpa = 1010.0_rk; obs_c(k)%temp_k = 290.0_rk; obs_c(k)%rh_pct = 50.0_rk
      obs_c(k)%carrier_freq_hz = 8.4e9_rk; obs_c(k)%vtec_tecu = 20.0_rk; obs_c(k)%vtec2_tecu = 14.0_rk
      obs_c(k)%turnaround_ratio = 880.0_rk / 749.0_rk; obs_c(k)%transponder_delay_s = 1.0e-6_rk
      ! 2: VLBI delay (GRZL_SYN / 327_SYN)
      k = k + 1_ik; obs_c(k) = apsis_obs_t()
      obs_c(k)%utc = ep_str(i); obs_c(k)%kind = obs_kind_vlbi_delay; obs_c(k)%path_mode = obs_path_one_way
      obs_c(k)%two_way = .false.; obs_c(k)%station_idx = 1_ik; obs_c(k)%station2_idx = 3_ik
      obs_c(k)%media = obs_media_radio; obs_c(k)%has_met = .true.
      obs_c(k)%pressure_hpa = 1010.0_rk; obs_c(k)%temp_k = 290.0_rk; obs_c(k)%rh_pct = 50.0_rk
      obs_c(k)%carrier_freq_hz = 8.4e9_rk; obs_c(k)%vtec_tecu = 20.0_rk; obs_c(k)%vtec2_tecu = 14.0_rk
      ! 3: VLBI delay rate (instantaneous)
      k = k + 1_ik; obs_c(k) = obs_c(k - 1_ik); obs_c(k)%kind = obs_kind_vlbi_delay_rate
      ! 4: Calibrated DDOR (YAR2_SYN / 327_SYN)
      k = k + 1_ik; obs_c(k) = apsis_obs_t()
      obs_c(k)%utc = ep_str(i); obs_c(k)%kind = obs_kind_vlbi_delay; obs_c(k)%path_mode = obs_path_one_way
      obs_c(k)%two_way = .false.; obs_c(k)%is_ddor = .true.; obs_c(k)%station_idx = 2_ik; obs_c(k)%station2_idx = 3_ik
      obs_c(k)%media = obs_media_none
      ! 5..7: Sparse Cislunar GNSS (2 PR + 1 DOPPLER)
      sv1 = mod(i - 1, 6) + 1; sv2 = mod(i + 2, 6) + 1
      write(sv1_id, '("G",I2.2)') sv1; write(sv2_id, '("G",I2.2)') sv2
      k = k + 1_ik; obs_c(k) = apsis_obs_t()
      obs_c(k)%utc = ep_str(i); obs_c(k)%kind = obs_kind_gnss_pr; obs_c(k)%path_mode = obs_path_one_way
      obs_c(k)%two_way = .false.; obs_c(k)%gnss_sv_id = sv1_id; obs_c(k)%media = obs_media_radio
      k = k + 1_ik; obs_c(k) = obs_c(k - 1_ik); obs_c(k)%gnss_sv_id = sv2_id
      k = k + 1_ik; obs_c(k) = obs_c(k - 2_ik); obs_c(k)%kind = obs_kind_gnss_doppler
    end do
    call prepare_obs_kinematics(obs_c, sta, obs_frame_bcrs_rel, cis_model%eop%table, cis_model%ephemeris%value, &
        cis_model%tdb_start, .false., n_rows)

    do i = 1_ik, n_ep
      targets(i) = obs_c((i - 1_ik) * 7_ik + 1_ik)%t_s
    end do
    t_mid = 0.5_rk * (targets(1) + targets(n_ep))

    ksg_opt%step_seconds = 60.0_rk; ksg_opt%order = 14_ik; ksg_opt%compensated = .true.
    call ksg_propagate_targets(0.0_rk, q_true, v_true, targets, cis_truth_cb, ksg_opt, ksg_res)
    if (.not. ksg_res%valid) error stop 'Scen C truth prop failed'

    tdm_c = trim(work_dir) // '/scen_c.tdm'
    csv_c = trim(work_dir) // '/scen_c_gnss.csv'
    nml_c = trim(work_dir) // '/scen_c.nml'
    out_c = trim(work_dir) // '/scen_c_fit'
    call unlink_prefix(out_c)

    true_rb = 25.0_rk
    true_vclk = -3.2e-7_rk
    true_vdrf = 1.5e-11_rk
    true_gclk0 = 500.0_rk
    true_gclk1 = -0.05_rk

    open(newunit=ut, file=trim(tdm_c), status='replace', action='write')
    write(ut, '(A)') 'CCSDS_TDM_VERS = 2.0'
    write(ut, '(A)') 'META_START'
    write(ut, '(A)') 'TIME_SYSTEM = UTC'
    write(ut, '(A)') 'PARTICIPANT_1 = YAR2_SYN'
    write(ut, '(A)') 'PARTICIPANT_2 = DRO_A'
    write(ut, '(A)') 'PARTICIPANT_3 = GRZL_SYN'
    write(ut, '(A)') 'PATH = 1,2,3'
    write(ut, '(A)') 'TRANSMIT_FREQ_1 = 7156590909.09'
    write(ut, '(A)') 'TURNAROUND_NUMERATOR = 880'
    write(ut, '(A)') 'TURNAROUND_DENOMINATOR = 749'
    write(ut, '(A)') 'TRANSPONDER_DELAY = 1.0e-6'
    write(ut, '(A)') 'RANGE_UNITS = m'
    write(ut, '(A)') 'SIGMA_RANGE = 0.5'
    write(ut, '(A)') 'META_STOP'
    write(ut, '(A)') 'DATA_START'
    write(ut, '(A)') 'PRESSURE = ' // trim(ep_str(1)) // ' 1010.0'
    write(ut, '(A)') 'TEMPERATURE = ' // trim(ep_str(1)) // ' 290.0'
    write(ut, '(A)') 'RHUMIDITY = ' // trim(ep_str(1)) // ' 50.0'
    write(ut, '(A)') 'VTEC = ' // trim(ep_str(1)) // ' 20.0'
    write(ut, '(A)') 'VTEC_2 = ' // trim(ep_str(1)) // ' 14.0'
    do i = 1_ik, n_ep
      call apsis_cislunar_accel(cis_model, targets(i), ksg_res%target_positions(:, i), ksg_res%target_velocities(:, i), a_sat, st)
      k = (i - 1_ik) * 7_ik
      call eval_apsis_obs(obs_c(k + 1_ik), obs_frame_bcrs_rel, cis_model%eop%table, cis_model%ephemeris%value, cis_model%earth_gm, &
          ksg_res%target_positions(:, i), ksg_res%target_velocities(:, i), a_sat, ev, gnss_ctx)
      uxb_r = ev%computed(1) + true_rb
      write(ut, '(A,A,1X,ES24.16E3)') 'RANGE = ', trim(ep_str(i)), uxb_r
    end do
    write(ut, '(A)') 'DATA_STOP'

    write(ut, '(A)') 'META_START'
    write(ut, '(A)') 'TIME_SYSTEM = UTC'
    write(ut, '(A)') 'PARTICIPANT_1 = GRZL_SYN'
    write(ut, '(A)') 'PARTICIPANT_2 = 327_SYN'
    write(ut, '(A)') 'TRANSMIT_FREQ_1 = 8400000000.0'
    write(ut, '(A)') 'SIGMA_VLBI = 5.0e-10'
    write(ut, '(A)') 'SIGMA_VLBI_RATE = 5.0e-13'
    write(ut, '(A)') 'META_STOP'
    write(ut, '(A)') 'DATA_START'
    write(ut, '(A)') 'PRESSURE = ' // trim(ep_str(1)) // ' 1010.0'
    write(ut, '(A)') 'TEMPERATURE = ' // trim(ep_str(1)) // ' 290.0'
    write(ut, '(A)') 'RHUMIDITY = ' // trim(ep_str(1)) // ' 50.0'
    write(ut, '(A)') 'VTEC = ' // trim(ep_str(1)) // ' 20.0'
    write(ut, '(A)') 'VTEC_2 = ' // trim(ep_str(1)) // ' 14.0'
    do i = 1_ik, n_ep
      call apsis_cislunar_accel(cis_model, targets(i), ksg_res%target_positions(:, i), ksg_res%target_velocities(:, i), a_sat, st)
      k = (i - 1_ik) * 7_ik
      call eval_apsis_obs(obs_c(k + 2_ik), obs_frame_bcrs_rel, cis_model%eop%table, cis_model%ephemeris%value, cis_model%earth_gm, &
          ksg_res%target_positions(:, i), ksg_res%target_velocities(:, i), a_sat, ev, gnss_ctx)
      vlbi_d = ev%computed(1) + true_vclk + true_vdrf * (targets(i) - t_mid)
      write(ut, '(A,A,1X,ES24.16E3)') 'VLBI_DELAY = ', trim(ep_str(i)), vlbi_d
      call eval_apsis_obs(obs_c(k + 3_ik), obs_frame_bcrs_rel, cis_model%eop%table, cis_model%ephemeris%value, cis_model%earth_gm, &
          ksg_res%target_positions(:, i), ksg_res%target_velocities(:, i), a_sat, ev, gnss_ctx)
      vlbi_r = ev%computed(1) + true_vdrf
      write(ut, '(A,A,1X,ES24.16E3)') 'VLBI_DELAY_RATE = ', trim(ep_str(i)), vlbi_r
    end do
    write(ut, '(A)') 'DATA_STOP'

    write(ut, '(A)') 'META_START'
    write(ut, '(A)') 'TIME_SYSTEM = UTC'
    write(ut, '(A)') 'PARTICIPANT_1 = YAR2_SYN'
    write(ut, '(A)') 'PARTICIPANT_2 = 327_SYN'
    write(ut, '(A)') 'CORRECTION_MEDIA = VACUUM'
    write(ut, '(A)') 'SIGMA_VLBI = 2.0e-10'
    write(ut, '(A)') 'META_STOP'
    write(ut, '(A)') 'DATA_START'
    open(newunit=uc, file=trim(csv_c), status='replace', action='write')
    write(uc, '(A)') 'utc,type,station,value1,value2,sigma1,sigma2,convention,group'
    do i = 1_ik, n_ep
      call apsis_cislunar_accel(cis_model, targets(i), ksg_res%target_positions(:, i), ksg_res%target_velocities(:, i), a_sat, st)
      k = (i - 1_ik) * 7_ik
      call eval_apsis_obs(obs_c(k + 4_ik), obs_frame_bcrs_rel, cis_model%eop%table, cis_model%ephemeris%value, cis_model%earth_gm, &
          ksg_res%target_positions(:, i), ksg_res%target_velocities(:, i), a_sat, ev, gnss_ctx)
      ddor_d = ev%computed(1)
      write(ut, '(A,A,1X,ES24.16E3)') 'DOR = ', trim(ep_str(i)), ddor_d

      call eval_apsis_obs(obs_c(k + 5_ik), obs_frame_bcrs_rel, cis_model%eop%table, cis_model%ephemeris%value, cis_model%earth_gm, &
          ksg_res%target_positions(:, i), ksg_res%target_velocities(:, i), a_sat, ev, gnss_ctx)
      write(uc, '(A,",GNSS_PR,",A,",",ES24.16E3,", ,1.0, ,one-way,cis_gnss")') &
          trim(ep_str(i)), trim(obs_c(k + 5_ik)%gnss_sv_id), ev%computed(1) + true_gclk0 + true_gclk1 * (targets(i) - t_mid)
      call eval_apsis_obs(obs_c(k + 6_ik), obs_frame_bcrs_rel, cis_model%eop%table, cis_model%ephemeris%value, cis_model%earth_gm, &
          ksg_res%target_positions(:, i), ksg_res%target_velocities(:, i), a_sat, ev, gnss_ctx)
      write(uc, '(A,",GNSS_PR,",A,",",ES24.16E3,", ,1.0, ,one-way,cis_gnss")') &
          trim(ep_str(i)), trim(obs_c(k + 6_ik)%gnss_sv_id), ev%computed(1) + true_gclk0 + true_gclk1 * (targets(i) - t_mid)
      call eval_apsis_obs(obs_c(k + 7_ik), obs_frame_bcrs_rel, cis_model%eop%table, cis_model%ephemeris%value, cis_model%earth_gm, &
          ksg_res%target_positions(:, i), ksg_res%target_velocities(:, i), a_sat, ev, gnss_ctx)
      write(uc, '(A,",GNSS_DOPPLER,",A,",",ES24.16E3,", ,0.005, ,one-way,cis_gnss")') &
          trim(ep_str(i)), trim(obs_c(k + 7_ik)%gnss_sv_id), ev%computed(1) + true_gclk1
    end do
    write(ut, '(A)') 'DATA_STOP'
    close(ut); close(uc); deallocate(obs_c)

    open(newunit=u_nml, file=trim(nml_c), status='replace', action='write')
    write(u_nml, '(A)') '&cislunar_od'
    write(u_nml, '(A)') " epoch_utc='2026-11-04T12:00:00.000'"
    write(u_nml, '(A)') " state_frame='EARTH_RELATIVE_BCRS'"
    write(u_nml, '(A,6(ES24.16E3,A))') ' state=', q_true(1)+1800.0_rk, ', ', q_true(2)-1400.0_rk, ', ', q_true(3)+1100.0_rk, &
        ', ', v_true(1)-0.15_rk, ', ', v_true(2)+0.12_rk, ', ', v_true(3)-0.10_rk, ''
    write(u_nml, '(A)') " ephemeris='DE430'"
    write(u_nml, '(A)') " srp_mode='off'"
    write(u_nml, '(A)') " empirical_force='none'"
    write(u_nml, '(A)') " eop_manifest='" // trim(eop_manifest) // "'"
    write(u_nml, '(A)') " initial_state_source='rvg synthetic test'"
    write(u_nml, '(A)') " initial_state_cutoff_utc='2026-11-04T12:00:00.000'"
    write(u_nml, '(A)') " station_file='" // trim(sta_path) // "'"
    write(u_nml, '(A)') " tdm_file='" // trim(tdm_c) // "'"
    write(u_nml, '(A)') " observation_file='" // trim(csv_c) // "'"
    write(u_nml, '(A)') " gnss_sp3_file='" // trim(sp3_path) // "'"
    write(u_nml, '(A)') " gnss_clk_file='" // trim(clk_path) // "'"
    write(u_nml, '(A)') " range_bias_groups='TDM_RANGE_GRZL_SYN_YAR2_SYN'"
    write(u_nml, '(A)') " vlbi_clock_groups='auto'"
    write(u_nml, '(A)') " gnss_clock_mode='polynomial'"
    write(u_nml, '(A)') ' forecast_days=0.1'
    write(u_nml, '(A)') ' output_step_seconds=3600.0'
    write(u_nml, '(A)') '/'
    close(u_nml)

    call run_apsis_cislunar_od_cli(nml_c, out_c, data_root)
    p_ids = ''; solved = 0.0_rk; np_read = 0_ik
    open(newunit=u_js, file=trim(out_c) // '.solution.json', status='old', action='read')
    do
      read(u_js, '(A)', iostat=ios) line
      if (ios /= 0) exit
      if (index(line, '"parameter_ids": [') > 0) then
        p1 = index(line, '[') + 1; p2 = index(line, ']') - 1
        if (p2 < p1) cycle
        pos = p1
        do
          q1 = index(line(pos:p2), '"'); if (q1 == 0) exit
          q1 = pos + q1; q2 = index(line(q1:p2), '"'); if (q2 == 0) exit
          if (np_read >= size(p_ids)) exit
          np_read = np_read + 1_ik; p_ids(np_read) = line(q1:q1 + q2 - 2); pos = q1 + q2
        end do
      else if (index(line, '"parameters": [') > 0) then
        p1 = index(line, '[') + 1; p2 = index(line, ']') - 1
        if (np_read > 0 .and. p2 >= p1) read(line(p1:p2), *) solved(1:np_read)
      end if
    end do
    close(u_js)
    pos_err = norm2(solved(1:3) - q_true)
    vel_err = norm2(solved(4:6) - v_true)
    idx_rb = find_name_idx(p_ids, np_read, 'range_bias.TDM_RANGE_GRZL_SYN_YAR2_SYN')
    idx_vc = find_name_idx(p_ids, np_read, 'vlbi_clk.TDM_VLBI_GRZL_SYN_327_SYN')
    idx_vd = find_name_idx(p_ids, np_read, 'vlbi_drift.TDM_VLBI_GRZL_SYN_327_SYN')
    idx_gc0 = find_name_idx(p_ids, np_read, 'gnss.rx_clk_m')
    idx_gc1 = find_name_idx(p_ids, np_read, 'gnss.rx_clk_drift_m_s')
    if (idx_rb <= 0 .or. idx_vc <= 0 .or. idx_vd <= 0 .or. idx_gc0 <= 0 .or. idx_gc1 <= 0) then
      error stop 'Scen C expected parameter names missing'
    end if
    print '(A,ES10.3,A,ES10.3)', 'Scen C Cislunar recovered pos_err_m=', pos_err, ' vel_err_m_s=', vel_err
    print '(A,F10.4,A,ES11.4,A,F10.4,A,F10.5)', 'Scen C biases: uxb_rb=', solved(idx_rb), &
        ' vclk=', solved(idx_vc), ' gclk0=', solved(idx_gc0), ' gclk1=', solved(idx_gc1)
    if (pos_err > 5.0e-2_rk .or. vel_err > 1.0e-5_rk) error stop 'Scen C Cislunar orbit failed'
    if (abs(solved(idx_rb) - true_rb) > 0.1_rk) error stop 'Scen C UXB range bias failed'
    if (abs(solved(idx_vc) - true_vclk) > 5.0e-10_rk) error stop 'Scen C VLBI clk failed'
    if (abs(solved(idx_vd) - true_vdrf) > 5.0e-14_rk) error stop 'Scen C VLBI drift failed'
    if (abs(solved(idx_gc0) - true_gclk0) > 0.2_rk) error stop 'Scen C GNSS clk0 failed'
    if (abs(solved(idx_gc1) - true_gclk1) > 1.0e-3_rk) error stop 'Scen C GNSS clk1 failed'
  end subroutine run_scenario_c_cislunar

end program test_apsis_radio_vlbi_gnss
