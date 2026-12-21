! Unit & derivative verification for apsis_obs_model across GCRS and BCRS_REL.
! Covers RANGE (SLR + USB/UXB 1/2/3-way), RANGE_RATE (instant/counted), RADEC, AZEL,
! VLBI_DELAY (DDOR), VLBI_DELAY_RATE (instant/counted), and GNSS (PR/CP/DOPPLER).
program test_apsis_obs_model
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use apsis_kinds, only: ik => i32, rk => r64
  use apsis_de442_barycentric_kinematics, only: de442_barycentric_kinematics_result_t, &
      load_de442_barycentric_kinematics
  use apsis_de442_spk_type2, only: ephemeris_model_de430
  use apsis_eop_finals2000a_reader, only: eop_load_policy_t, finals2000a_load_result_t, &
      load_iers_finals2000a
  use apsis_leap_second_provider, only: install_leap_second_provider
  use apsis_obs_model, only: apsis_gnss_context_t, apsis_obs_eval_t, apsis_obs_t, &
      apsis_station_t, eval_apsis_obs, load_apsis_gnss_context, obs_frame_bcrs_rel, &
      obs_frame_gcrs, obs_kind_azel, obs_kind_gnss_cp, obs_kind_gnss_doppler, &
      obs_kind_gnss_pr, obs_kind_radec, obs_kind_range, obs_kind_range_rate, &
      obs_kind_vlbi_delay, obs_kind_vlbi_delay_rate, obs_media_none, obs_media_optical, &
      obs_media_radio, obs_path_one_way, obs_path_three_way, obs_path_two_way, &
      parse_iso_utc_epoch, prepare_obs_kinematics
  use apsis_status, only: operation_status_t
  use apsis_time_service, only: tai_to_tt, tai_to_utc, time_conversion_result_t, &
      tt_to_tai, tt_to_tdb_geocentric, utc_to_calendar, utc_to_tai, calendar_result_t
  use apsis_time_types, only: epoch_t, make_epoch
  implicit none

  character(len=512) :: data_root = 'nextgen', eop_manifest, sp3_tmp, clk_tmp, msg
  type(operation_status_t) :: st
  type(de442_barycentric_kinematics_result_t) :: ephem
  type(eop_load_policy_t) :: eop_pol
  type(finals2000a_load_result_t) :: eop
  type(time_conversion_result_t) :: conv
  type(epoch_t) :: ref_tt, ref_tdb
  type(apsis_station_t) :: sta(2)
  type(apsis_gnss_context_t) :: gnss_ctx
  real(rk), parameter :: mu_e = 3.986004415e14_rk
  real(rk) :: r0(3), v0(3), a0(3)
  logical :: ok

  if (command_argument_count() >= 1) call get_command_argument(1, data_root)
  st = install_leap_second_provider(trim(data_root) // '/data/time/Leap_Second.manifest')
  if (.not. st%is_ok()) error stop 'leap seconds failed'

  ephem = load_de442_barycentric_kinematics( &
      trim(data_root) // '/extern/de430/de430.full.manifest', &
      trim(data_root) // '/data/ephemerides/DE430.constants.manifest', &
      ephemeris_model=ephemeris_model_de430)
  if (.not. ephem%has_value) error stop 'ephem load failed'

  eop_manifest = trim(data_root) // '/experiments/droa_cislunar_forecast_20261104/eop/finals2000A.20260928.61340-61360.manifest'
  eop_pol%allow_predicted = .true.
  eop_pol%require_lod = .false.
  eop_pol%require_cip_offsets = .true.
  eop = load_iers_finals2000a(trim(eop_manifest), eop_pol)
  if (.not. eop%has_value) error stop 'eop load failed'

  conv = parse_iso_utc_epoch('2026-11-05T00:00:00.000')
  conv = utc_to_tai(conv%epoch)
  conv = tai_to_tt(conv%epoch)
  ref_tt = conv%epoch
  conv = tt_to_tdb_geocentric(ref_tt)
  ref_tdb = conv%epoch

  sta(1)%code = 'TEST_STA1'
  sta(1)%itrs = [-2252108.069_rk, 4312467.381_rk, 4111981.710_rk]
  sta(2)%code = 'TEST_STA2'
  sta(2)%itrs = [-2389008.150_rk, 5043329.400_rk, -3078524.800_rk]

  sp3_tmp = 'tmp_test_obs_model.sp3'
  clk_tmp = 'tmp_test_obs_model.clk'
  call write_synthetic_gnss_sp3_clk(sp3_tmp, clk_tmp)
  call load_apsis_gnss_context(sp3_tmp, clk_tmp, gnss_ctx, ok, msg)
  if (.not. ok) error stop 'gnss context load failed: ' // trim(msg)
  call delete_file_quiet(sp3_tmp)
  call delete_file_quiet(clk_tmp)

  ! 1. Near-Earth GCRS tests (~7500 km range)
  r0 = [-4.2e6_rk, 7.1e6_rk, 5.2e6_rk]
  v0 = [-5100.0_rk, -2100.0_rk, 3800.0_rk]
  a0 = -mu_e * r0 / (norm2(r0)**3)
  call verify_regime(obs_frame_gcrs, ref_tt, r0, v0, a0, 50.0_rk, 0.1_rk, 'GCRS')

  ! 2. Cislunar BCRS_REL tests (~380,000 km)
  r0 = [-3.2e8_rk, 1.8e8_rk, 8.5e7_rk]
  v0 = [-227.0_rk, -633.0_rk, -363.0_rk]
  a0 = -mu_e * r0 / (norm2(r0)**3)
  call verify_regime(obs_frame_bcrs_rel, ref_tdb, r0, v0, a0, 1000.0_rk, 0.5_rk, 'BCRS_REL')

  print '(A)', 'PASS test_apsis_obs_model'

contains

  subroutine delete_file_quiet(path)
    character(len=*), intent(in) :: path
    integer :: u, ios
    open(newunit=u, file=trim(path), status='old', iostat=ios)
    if (ios == 0) close(u, status='delete')
  end subroutine delete_file_quiet

  subroutine write_synthetic_gnss_sp3_clk(sp3_path, clk_path)
    character(len=*), intent(in) :: sp3_path, clk_path
    integer :: us, uc, k
    real(rk) :: t_s, theta, a_gnss, omega, r_i(3), clk_s, clk_us
    type(time_conversion_result_t) :: c0, c_tai, cu
    type(epoch_t) :: ep_tt
    type(calendar_result_t) :: cal

    a_gnss = 26560000.0_rk
    omega = sqrt(mu_e / (a_gnss ** 3))
    c0 = parse_iso_utc_epoch('2026-11-05T04:00:00.000')
    c0 = utc_to_tai(c0%epoch); c0 = tai_to_tt(c0%epoch)

    open(newunit=us, file=trim(sp3_path), status='replace', action='write')
    write(us, '(A)') '#cP2026 11  5  4  0  0.00000000      17 d+D   IGS14 FIT APS '
    write(us, '(A)') '%c G  cc GPS ccc cccc cccc cccc cccc ccccc ccccc ccccc ccccc'

    open(newunit=uc, file=trim(clk_path), status='replace', action='write')
    write(uc, '(A)') '     3.04           C                                       RINEX VERSION / TYPE'
    write(uc, '(A)') 'UTC                                                         TIME SYSTEM ID'
    write(uc, '(A)') '                                                            END OF HEADER'

    do k = 0, 16
      t_s = real(k, rk) * 900.0_rk
      ep_tt = make_epoch(c0%epoch%jd%part1, c0%epoch%jd%part2 + t_s / 86400.0_rk, c0%epoch%scale)
      c_tai = tt_to_tai(ep_tt)
      cu = tai_to_utc(c_tai%epoch)
      cal = utc_to_calendar(cu%epoch, 6_ik)
      theta = 0.7_rk + omega * t_s
      r_i = [a_gnss * cos(theta), a_gnss * sin(theta) * cos(0.96_rk), a_gnss * sin(theta) * sin(0.96_rk)]
      clk_s = 1.2e-4_rk + 2.5e-11_rk * t_s
      clk_us = clk_s * 1.0e6_rk
      write(us, '("*  ",I4,4(1X,I2.2),1X,F11.8)') &
          cal%year, cal%month, cal%day, cal%hour, cal%minute, &
          real(cal%second, rk) + real(cal%fraction, rk) * 1.0e-6_rk
      write(us, '("PG01",4F14.6)') r_i / 1000.0_rk, clk_us
      write(uc, '("AS G01  ",I4,4(1X,I2.2),1X,F9.6,"  2   ",ES19.12," ",ES19.12)') &
          cal%year, cal%month, cal%day, cal%hour, cal%minute, &
          real(cal%second, rk) + real(cal%fraction, rk) * 1.0e-6_rk, clk_s, 1.0e-11_rk
    end do
    close(us); close(uc)
  end subroutine write_synthetic_gnss_sp3_clk

  subroutine verify_regime(frame_mode, ref_ep, r_sat, v_sat, a_sat, eps_r, eps_v, label)
    integer(ik), intent(in) :: frame_mode
    type(epoch_t), intent(in) :: ref_ep
    real(rk), intent(in) :: r_sat(3), v_sat(3), a_sat(3), eps_r, eps_v
    character(len=*), intent(in) :: label
    integer(ik), parameter :: n_cases = 14_ik
    type(apsis_obs_t) :: obs(n_cases)
    type(apsis_obs_eval_t) :: e0, ep, em
    integer(ik) :: n_rows, k, j, row
    real(rk) :: dr(3), dv(3), fd, rel, scale_d, abs_floor

    obs = apsis_obs_t()
    obs(:)%utc = '2026-11-05T06:00:00.000'
    obs(1:12)%station_idx = 1_ik
    do k = 1_ik, 12_ik
      obs(k)%sta_itrs = sta(1)%itrs
    end do

    ! 1: Two-way RANGE (optical for GCRS, no media for BCRS_REL)
    obs(1)%kind = obs_kind_range; obs(1)%path_mode = obs_path_two_way; obs(1)%two_way = .true.; obs(1)%n_rows = 1_ik
    obs(1)%media = merge(obs_media_optical, obs_media_none, frame_mode == obs_frame_gcrs)
    obs(1)%sigma = 1.0_rk

    ! 2: Two-way instantaneous RANGE_RATE
    obs(2)%kind = obs_kind_range_rate; obs(2)%path_mode = obs_path_two_way; obs(2)%two_way = .true.; obs(2)%n_rows = 1_ik
    obs(2)%count_time_s = 0.0_rk; obs(2)%sigma = 1.0e-3_rk

    ! 3: Two-way counted Doppler RANGE_RATE (10 s)
    obs(3)%kind = obs_kind_range_rate; obs(3)%path_mode = obs_path_two_way; obs(3)%two_way = .true.; obs(3)%n_rows = 1_ik
    obs(3)%count_time_s = 10.0_rk; obs(3)%sigma = 1.0e-3_rk

    ! 4: RADEC astrometric
    obs(4)%kind = obs_kind_radec; obs(4)%path_mode = obs_path_one_way; obs(4)%two_way = .false.; obs(4)%is_gcrs = .false.; obs(4)%n_rows = 2_ik
    obs(4)%sigma = 0.5_rk

    ! 5: RADEC gcrs
    obs(5)%kind = obs_kind_radec; obs(5)%path_mode = obs_path_one_way; obs(5)%two_way = .false.; obs(5)%is_gcrs = .true.; obs(5)%n_rows = 2_ik
    obs(5)%sigma = 0.5_rk

    ! 6: AZEL
    obs(6)%kind = obs_kind_azel; obs(6)%path_mode = obs_path_one_way; obs(6)%two_way = .false.; obs(6)%n_rows = 2_ik
    obs(6)%sigma = 1.0_rk

    ! 7: USB/UXB 3-way RANGE (sta1 Rx, sta2 Tx) with radio tropo + S-band ionosphere + transponder delay
    obs(7)%kind = obs_kind_range; obs(7)%path_mode = obs_path_three_way; obs(7)%two_way = .true.; obs(7)%n_rows = 1_ik
    obs(7)%station2_idx = 2_ik; obs(7)%sta2_itrs = sta(2)%itrs
    obs(7)%media = obs_media_radio; obs(7)%has_met = .true.
    obs(7)%pressure_hpa = 1010.0_rk; obs(7)%temp_k = 290.0_rk; obs(7)%rh_pct = 60.0_rk
    obs(7)%carrier_freq_hz = 2.25e9_rk; obs(7)%vtec_tecu = 30.0_rk; obs(7)%vtec2_tecu = 20.0_rk
    obs(7)%turnaround_ratio = 240.0_rk / 221.0_rk; obs(7)%transponder_delay_s = 1.2e-6_rk
    obs(7)%sigma = 1.0_rk

    ! 8: USB/UXB 3-way instantaneous RANGE_RATE
    obs(8)%kind = obs_kind_range_rate; obs(8)%path_mode = obs_path_three_way; obs(8)%two_way = .true.; obs(8)%n_rows = 1_ik
    obs(8)%station2_idx = 2_ik; obs(8)%sta2_itrs = sta(2)%itrs
    obs(8)%transponder_delay_s = 1.2e-6_rk; obs(8)%sigma = 1.0e-3_rk

    ! 9: USB/UXB 3-way counted RANGE_RATE (10 s) with radio media + ionosphere
    obs(9) = obs(8)
    obs(9)%count_time_s = 10.0_rk; obs(9)%media = obs_media_radio; obs(9)%has_met = .true.
    obs(9)%carrier_freq_hz = 2.25e9_rk; obs(9)%vtec_tecu = 30.0_rk; obs(9)%vtec2_tecu = 20.0_rk
    obs(9)%turnaround_ratio = 240.0_rk / 221.0_rk

    ! 10: Near-field VLBI_DELAY (sta1/sta2) with radio tropo + X-band ionosphere
    obs(10)%kind = obs_kind_vlbi_delay; obs(10)%path_mode = obs_path_one_way; obs(10)%two_way = .false.; obs(10)%n_rows = 1_ik
    obs(10)%station2_idx = 2_ik; obs(10)%sta2_itrs = sta(2)%itrs
    obs(10)%media = obs_media_radio; obs(10)%has_met = .true.
    obs(10)%carrier_freq_hz = 8.4e9_rk; obs(10)%vtec_tecu = 25.0_rk; obs(10)%vtec2_tecu = 15.0_rk
    obs(10)%sigma = 1.0e-9_rk

    ! 11: Near-field instantaneous VLBI_DELAY_RATE
    obs(11)%kind = obs_kind_vlbi_delay_rate; obs(11)%path_mode = obs_path_one_way; obs(11)%two_way = .false.; obs(11)%n_rows = 1_ik
    obs(11)%station2_idx = 2_ik; obs(11)%sta2_itrs = sta(2)%itrs
    obs(11)%count_time_s = 0.0_rk; obs(11)%sigma = 1.0e-12_rk

    ! 12: Near-field counted VLBI_DELAY_RATE (10 s) with radio media
    obs(12) = obs(11)
    obs(12)%count_time_s = 10.0_rk; obs(12)%media = obs_media_radio; obs(12)%has_met = .true.
    obs(12)%carrier_freq_hz = 8.4e9_rk; obs(12)%vtec_tecu = 25.0_rk; obs(12)%vtec2_tecu = 15.0_rk

    ! 13: GNSS pseudorange (PR)
    obs(13)%kind = obs_kind_gnss_pr; obs(13)%path_mode = obs_path_one_way; obs(13)%two_way = .false.; obs(13)%n_rows = 1_ik
    obs(13)%gnss_sv_id = 'G01'; obs(13)%media = obs_media_radio; obs(13)%sigma = 1.0_rk

    ! 14: GNSS Doppler (m/s)
    obs(14)%kind = obs_kind_gnss_doppler; obs(14)%path_mode = obs_path_one_way; obs(14)%two_way = .false.; obs(14)%n_rows = 1_ik
    obs(14)%gnss_sv_id = 'G01'; obs(14)%media = obs_media_radio; obs(14)%sigma = 1.0e-2_rk

    call prepare_obs_kinematics(obs, sta, frame_mode, eop%table, ephem%value, ref_ep, .true., n_rows)

    do k = 1_ik, n_cases
      call eval_apsis_obs(obs(k), frame_mode, eop%table, ephem%value, mu_e, r_sat, v_sat, a_sat, e0, gnss_ctx)
      obs(k)%val = e0%computed
      call eval_apsis_obs(obs(k), frame_mode, eop%table, ephem%value, mu_e, r_sat, v_sat, a_sat, e0, gnss_ctx)
      if (.not. all(ieee_is_finite(e0%h_r(1:obs(k)%n_rows, :))) .or. &
          .not. all(ieee_is_finite(e0%h_v(1:obs(k)%n_rows, :)))) error stop 'nonfinite partial'

      abs_floor = merge(1.0e-22_rk, 1.0e-12_rk, obs(k)%kind == obs_kind_vlbi_delay .or. obs(k)%kind == obs_kind_vlbi_delay_rate)
      do j = 1_ik, 3_ik
        dr = 0.0_rk; dr(j) = eps_r
        call eval_apsis_obs(obs(k), frame_mode, eop%table, ephem%value, mu_e, r_sat + dr, v_sat, a_sat, ep, gnss_ctx)
        call eval_apsis_obs(obs(k), frame_mode, eop%table, ephem%value, mu_e, r_sat - dr, v_sat, a_sat, em, gnss_ctx)
        do row = 1_ik, obs(k)%n_rows
          fd = angle_or_scalar_diff(obs(k), row, ep%computed(row), em%computed(row)) / (2.0_rk * eps_r)
          scale_d = max(norm2(e0%h_r(row, :)), abs_floor)
          rel = abs(e0%h_r(row, j) - fd) / scale_d
          if (rel > merge(5.0e-4_rk, 1.0e-4_rk, obs(k)%kind == obs_kind_gnss_doppler) .and. &
              abs(e0%h_r(row, j) - fd) > abs_floor) then
            print *, label, ' obs', k, ' row', row, ' dr axis', j, ' ana=', e0%h_r(row, j), ' fd=', fd, ' rel=', rel
            error stop 'h_r mismatch'
          end if
        end do

        dv = 0.0_rk; dv(j) = eps_v
        call eval_apsis_obs(obs(k), frame_mode, eop%table, ephem%value, mu_e, r_sat, v_sat + dv, a_sat, ep, gnss_ctx)
        call eval_apsis_obs(obs(k), frame_mode, eop%table, ephem%value, mu_e, r_sat, v_sat - dv, a_sat, em, gnss_ctx)
        do row = 1_ik, obs(k)%n_rows
          fd = angle_or_scalar_diff(obs(k), row, ep%computed(row), em%computed(row)) / (2.0_rk * eps_v)
          scale_d = max(norm2(e0%h_v(row, :)), abs_floor)
          rel = abs(e0%h_v(row, j) - fd) / scale_d
          if (rel > 5.0e-4_rk .and. abs(e0%h_v(row, j) - fd) > abs_floor * 100.0_rk) then
            print *, label, ' obs', k, ' row', row, ' dv axis', j, ' ana=', e0%h_v(row, j), ' fd=', fd, ' rel=', rel
            error stop 'h_v mismatch'
          end if
        end do
      end do
    end do
    ! Verify astrometric vs GCRS RADEC differ by annual aberration (> 1 arcsec, <= 25 arcsec) in BOTH regimes
    block
      real(rk) :: d_ra_as, d_dec_as, sep_as
      d_ra_as = angle_or_scalar_diff(obs(4), 1_ik, obs(4)%val(1), obs(5)%val(1))
      d_dec_as = angle_or_scalar_diff(obs(4), 2_ik, obs(4)%val(2), obs(5)%val(2))
      sep_as = hypot(d_ra_as, d_dec_as)
      if (sep_as < 1.0_rk .or. sep_as > 25.0_rk) then
        print *, label, ' astrometric vs GCRS separation unexpected (arcsec):', sep_as
        error stop 'annual aberration check failed'
      end if
      print '(A,A,A,F8.3,A)', 'Verified ', trim(label), ' astrometric vs GCRS separation = ', sep_as, ' arcsec'
    end block
    print '(A,A,A,I0,A)', 'Verified partials for regime: ', trim(label), ' (', n_cases, ' cases)'
  end subroutine verify_regime

  real(rk) function angle_or_scalar_diff(obs_rec, row, a, b) result(d)
    type(apsis_obs_t), intent(in) :: obs_rec
    integer(ik), intent(in) :: row
    real(rk), intent(in) :: a, b
    if (obs_rec%kind == obs_kind_radec .or. obs_rec%kind == obs_kind_azel) then
      d = modulo(a - b + 180.0_rk, 360.0_rk) - 180.0_rk
      if (row == 1_ik) d = d * cos(obs_rec%val(2) * 3.14159265358979323846_rk / 180.0_rk)
      d = d * 3600.0_rk
    else
      d = a - b
    end if
  end function angle_or_scalar_diff

end program test_apsis_obs_model
