! Native CCSDS 503.0-B TDM (Tracking Data Message, KVN) parser for Apsis.
! Maps 1/2/3-way RANGE, DOPPLER_INSTANTANEOUS, DOPPLER_INTEGRATED, RECEIVE_FREQ,
! DOR / VLBI_DELAY, VLBI_DELAY_RATE, ANGLE_1/ANGLE_2 (RADEC/AZEL), and block
! meteorology/ionosphere keywords into regime-agnostic apsis_obs_t records.
module apsis_tdm_parser
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use, intrinsic :: iso_fortran_env, only: iostat_end
  use apsis_kinds, only: ik => i32, rk => r64
  use apsis_obs_model, only: apsis_c_light, apsis_obs_t, apsis_station_t, &
      obs_kind_azel, obs_kind_radec, obs_kind_range, obs_kind_range_rate, &
      obs_kind_vlbi_delay, obs_kind_vlbi_delay_rate, obs_media_none, obs_media_radio, &
      obs_path_one_way, obs_path_three_way, obs_path_two_way, parse_iso_utc_epoch, &
      to_lower_str, to_upper_str
  use apsis_time_service, only: tai_to_utc, time_conversion_result_t, tt_to_tai, &
      utc_from_calendar
  use apsis_time_types, only: epoch_t, make_epoch, time_scale_tai, time_scale_tt
  implicit none
  private

  public :: load_obs_ccsds_tdm

contains

  subroutine load_obs_ccsds_tdm(tdm_path, stations, obs, ok, msg, &
      default_sigma_range_m, default_sigma_rr_m_s, default_sigma_angle_arcsec, &
      default_sigma_vlbi_s, default_sigma_vlbi_rate)
    character(len=*), intent(in) :: tdm_path
    type(apsis_station_t), intent(in) :: stations(:)
    type(apsis_obs_t), allocatable, intent(out) :: obs(:)
    logical, intent(out) :: ok
    character(len=*), intent(out) :: msg
    real(rk), intent(in), optional :: default_sigma_range_m, default_sigma_rr_m_s
    real(rk), intent(in), optional :: default_sigma_angle_arcsec, default_sigma_vlbi_s
    real(rk), intent(in), optional :: default_sigma_vlbi_rate

    integer(ik) :: u, ios, cap, n, block_idx, eq_pos, p_idx, n_path
    integer(ik) :: sta1, sta2, p_sta(5), path_seq(8)
    real(rk) :: sig_rng, sig_rr, sig_ang, sig_vlbi, sig_vlbi_r
    real(rk) :: integ_s, tx_freq_hz, ta_num, ta_den, xp_delay_s, val, half_shift_s
    real(rk) :: cur_p_hpa, cur_t_k, cur_rh_pct, cur_vtec, cur_vtec2
    logical :: in_meta, in_data, cur_has_met, cur_no_media
    character(len=512) :: line, key, rhs, ep_str, val_str, err_msg
    character(len=64) :: parts(5), time_sys, range_units, dop_units, angle_type, integ_ref, group_ovr
    character(len=64) :: mode_str, path_str, ref_frame, radec_conv
    character(len=40) :: pending_ang_utc
    logical :: have_ang1, have_ang2
    real(rk) :: pending_ang1, pending_ang2
    type(epoch_t) :: pending_ang_ep, cur_ep
    type(apsis_obs_t), allocatable :: tmp(:)
    real(rk) :: f_down, rr_scale, rng_scale, raw_val

    ok = .false.; msg = ''
    sig_rng = 1.0_rk; sig_rr = 1.0e-3_rk; sig_ang = 1.0_rk
    sig_vlbi = 1.0e-9_rk; sig_vlbi_r = 1.0e-12_rk
    if (present(default_sigma_range_m)) sig_rng = default_sigma_range_m
    if (present(default_sigma_rr_m_s)) sig_rr = default_sigma_rr_m_s
    if (present(default_sigma_angle_arcsec)) sig_ang = default_sigma_angle_arcsec
    if (present(default_sigma_vlbi_s)) sig_vlbi = default_sigma_vlbi_s
    if (present(default_sigma_vlbi_rate)) sig_vlbi_r = default_sigma_vlbi_rate

    open(newunit=u, file=trim(tdm_path), status='old', action='read', iostat=ios)
    if (ios /= 0) then
      msg = 'cannot open CCSDS TDM file: ' // trim(tdm_path)
      return
    end if

    cap = 512_ik; n = 0_ik; allocate(obs(cap))
    in_meta = .false.; in_data = .false.; block_idx = 0_ik
    call reset_block_meta()

    do
      read(u, '(A)', iostat=ios) line
      if (ios == iostat_end) exit
      if (ios /= 0) then
        close(u); msg = 'TDM read error'; return
      end if
      line = adjustl(line)
      if (len_trim(line) == 0) cycle
      if (line(1:7) == 'COMMENT' .or. line(1:1) == '#') cycle

      if (to_upper_str(trim(line)) == 'META_START') then
        in_meta = .true.; in_data = .false.; block_idx = block_idx + 1_ik
        call reset_block_meta()
        cycle
      else if (to_upper_str(trim(line)) == 'META_STOP') then
        in_meta = .false.
        cycle
      else if (to_upper_str(trim(line)) == 'DATA_START') then
        in_data = .true.; in_meta = .false.
        cycle
      else if (to_upper_str(trim(line)) == 'DATA_STOP') then
        call flush_pending_angle()
        in_data = .false.
        cycle
      end if

      eq_pos = index(line, '=')
      if (eq_pos <= 1) cycle
      key = to_upper_str(adjustl(trim(line(1:eq_pos - 1))))
      rhs = adjustl(trim(line(eq_pos + 1:)))

      if (in_meta) then
        select case (trim(key))
        case ('TIME_SYSTEM')
          time_sys = to_upper_str(trim(rhs))
        case ('PARTICIPANT_1', 'PARTICIPANT_2', 'PARTICIPANT_3', 'PARTICIPANT_4', 'PARTICIPANT_5')
          read(key(13:13), *) p_idx
          parts(p_idx) = adjustl(trim(rhs))
          p_sta(p_idx) = match_station(stations, parts(p_idx))
        case ('MODE')
          mode_str = to_upper_str(trim(rhs))
        case ('PATH', 'PATH_1')
          path_str = trim(rhs)
          call parse_int_list(path_str, path_seq, n_path)
        case ('INTEGRATION_INTERVAL')
          read(rhs, *, iostat=ios) integ_s
        case ('INTEGRATION_REF')
          integ_ref = to_upper_str(trim(rhs))
        case ('TRANSMIT_FREQ_1')
          read(rhs, *, iostat=ios) tx_freq_hz
        case ('TURNAROUND_NUMERATOR')
          read(rhs, *, iostat=ios) ta_num
        case ('TURNAROUND_DENOMINATOR')
          read(rhs, *, iostat=ios) ta_den
        case ('TRANSPONDER_DELAY')
          read(rhs, *, iostat=ios) xp_delay_s
        case ('RANGE_UNITS')
          range_units = to_lower_str(trim(rhs))
        case ('DOPPLER_UNITS')
          dop_units = to_lower_str(trim(rhs))
        case ('ANGLE_TYPE')
          angle_type = to_upper_str(trim(rhs))
        case ('REFERENCE_FRAME')
          ref_frame = to_upper_str(trim(rhs))
        case ('RADEC_CONVENTION', 'ANGLE_CONVENTION')
          radec_conv = to_upper_str(trim(rhs))
        case ('TRACK_ID', 'GROUP')
          group_ovr = adjustl(trim(rhs))
        case ('CORRECTION_MEDIA')
          if (to_upper_str(trim(rhs)) == 'NO' .or. to_upper_str(trim(rhs)) == 'VACUUM') cur_no_media = .true.
        case ('SIGMA_RANGE')
          read(rhs, *, iostat=ios) sig_rng
        case ('SIGMA_DOPPLER', 'SIGMA_RANGE_RATE')
          read(rhs, *, iostat=ios) sig_rr
        case ('SIGMA_ANGLE')
          read(rhs, *, iostat=ios) sig_ang
        case ('SIGMA_VLBI', 'SIGMA_VLBI_DELAY')
          read(rhs, *, iostat=ios) sig_vlbi
        case ('SIGMA_VLBI_DELAY_RATE', 'SIGMA_VLBI_RATE')
          read(rhs, *, iostat=ios) sig_vlbi_r
        end select
        cycle
      end if

      if (.not. in_data) cycle
      call split_epoch_value(rhs, ep_str, val_str, ok)
      if (.not. ok) then
        close(u); msg = 'bad TDM data line: ' // trim(line); return
      end if
      read(val_str, *, iostat=ios) val
      if (ios /= 0 .or. .not. ieee_is_finite(val)) then
        close(u); msg = 'invalid numeric value in TDM line: ' // trim(line); return
      end if

      select case (trim(key))
      case ('PRESSURE')
        cur_p_hpa = val; cur_has_met = .true.; cycle
      case ('TEMPERATURE')
        cur_t_k = val; cur_has_met = .true.; cycle
      case ('RHUMIDITY', 'HUMIDITY')
        cur_rh_pct = val; cur_has_met = .true.; cycle
      case ('VTEC', 'STEC')
        cur_vtec = val; cycle
      case ('VTEC_2', 'STEC_2')
        cur_vtec2 = val; cycle
      end select

      call parse_tdm_epoch(ep_str, time_sys, cur_ep, ok, err_msg)
      if (.not. ok) then
        close(u); msg = trim(err_msg); return
      end if

      if (trim(key) == 'ANGLE_1' .or. trim(key) == 'ANGLE_2') then
        if ((have_ang1 .or. have_ang2) .and. trim(ep_str) /= trim(pending_ang_utc)) then
          call flush_pending_angle()
        end if
        pending_ang_utc = trim(ep_str)
        pending_ang_ep = cur_ep
        if (trim(key) == 'ANGLE_1') then
          pending_ang1 = val; have_ang1 = .true.
        else
          pending_ang2 = val; have_ang2 = .true.
        end if
        if (have_ang1 .and. have_ang2) call flush_pending_angle()
        cycle
      end if

      call flush_pending_angle()
      call resolve_stations_for_kind(trim(key), sta1, sta2, ok, err_msg)
      if (.not. ok) then
        close(u); msg = trim(err_msg); return
      end if

      call grow_obs_if_needed()
      n = n + 1_ik
      obs(n) = apsis_obs_t()
      obs(n)%utc = trim(ep_str)
      obs(n)%utc_epoch = cur_ep
      obs(n)%station_idx = sta1
      obs(n)%sta_itrs = stations(sta1)%itrs
      if (sta2 > 0_ik) then
        obs(n)%station2_idx = sta2
        obs(n)%sta2_itrs = stations(sta2)%itrs
      end if
      obs(n)%media = merge(obs_media_none, obs_media_radio, cur_no_media)
      obs(n)%has_met = cur_has_met
      obs(n)%pressure_hpa = cur_p_hpa
      obs(n)%temp_k = cur_t_k
      obs(n)%rh_pct = cur_rh_pct
      obs(n)%vtec_tecu = cur_vtec
      obs(n)%vtec2_tecu = cur_vtec2
      obs(n)%turnaround_ratio = ta_num / ta_den
      obs(n)%transponder_delay_s = xp_delay_s
      if (tx_freq_hz > 0.0_rk) then
        if (obs(n)%path_mode == obs_path_one_way) then
          obs(n)%carrier_freq_hz = tx_freq_hz
        else
          obs(n)%carrier_freq_hz = tx_freq_hz * obs(n)%turnaround_ratio
        end if
      end if

      select case (trim(key))
      case ('RANGE')
        obs(n)%kind = obs_kind_range
        obs(n)%n_rows = 1_ik
        call set_radio_path(obs(n), sta1, sta2)
        if (trim(range_units) == 's') then
          rng_scale = merge(0.5_rk * apsis_c_light, apsis_c_light, obs(n)%two_way)
        else if (trim(range_units) == 'm') then
          rng_scale = 1.0_rk
        else
          rng_scale = 1000.0_rk
        end if
        obs(n)%val(1) = val * rng_scale
        obs(n)%sigma(1) = sig_rng
        obs(n)%group = make_group_name('RANGE', sta1, sta2)
      case ('DOPPLER_INSTANTANEOUS', 'DOPPLER_INTEGRATED', 'RECEIVE_FREQ')
        obs(n)%kind = obs_kind_range_rate
        obs(n)%n_rows = 1_ik
        call set_radio_path(obs(n), sta1, sta2)
        if (trim(key) == 'DOPPLER_INTEGRATED' .and. integ_s > 0.0_rk) then
          obs(n)%count_time_s = integ_s
          call shift_integ_midpoint(obs(n)%utc_epoch, integ_s, integ_ref)
        end if
        f_down = tx_freq_hz * merge(obs(n)%turnaround_ratio, 1.0_rk, obs(n)%two_way)
        if (trim(key) == 'RECEIVE_FREQ') then
          if (f_down <= 0.0_rk) then
            close(u); msg = 'RECEIVE_FREQ requires positive TRANSMIT_FREQ_1'; return
          end if
          obs(n)%val(1) = apsis_c_light * (1.0_rk - val / f_down)
        else
          if (trim(dop_units) == 'km/s') then
            obs(n)%val(1) = val * 1000.0_rk
          else if (trim(dop_units) == 'hz') then
            if (f_down <= 0.0_rk) then
              close(u); msg = 'DOPPLER_UNITS=hz requires positive TRANSMIT_FREQ_1'; return
            end if
            obs(n)%val(1) = -val * (apsis_c_light / f_down)
          else
            obs(n)%val(1) = val
          end if
        end if
        obs(n)%sigma(1) = sig_rr
        obs(n)%group = make_group_name('DOPPLER', sta1, sta2)
      case ('DOR', 'VLBI_DELAY')
        if (sta2 == 0_ik) then
          close(u); msg = 'TDM ' // trim(key) // ' requires two station participants'; return
        end if
        obs(n)%kind = obs_kind_vlbi_delay
        obs(n)%path_mode = obs_path_one_way
        obs(n)%two_way = .false.
        obs(n)%n_rows = 1_ik
        obs(n)%is_ddor = (trim(key) == 'DOR')
        obs(n)%val(1) = val
        obs(n)%sigma(1) = sig_vlbi
        obs(n)%group = make_group_name('VLBI', sta1, sta2)
      case ('VLBI_DELAY_RATE')
        if (sta2 == 0_ik) then
          close(u); msg = 'TDM VLBI_DELAY_RATE requires two station participants'; return
        end if
        obs(n)%kind = obs_kind_vlbi_delay_rate
        obs(n)%path_mode = obs_path_one_way
        obs(n)%two_way = .false.
        obs(n)%n_rows = 1_ik
        if (integ_s > 0.0_rk) then
          obs(n)%count_time_s = integ_s
          call shift_integ_midpoint(obs(n)%utc_epoch, integ_s, integ_ref)
        end if
        obs(n)%val(1) = val
        obs(n)%sigma(1) = sig_vlbi_r
        obs(n)%group = make_group_name('VLBI', sta1, sta2)
      case default
        n = n - 1_ik
      end select
    end do
    close(u)

    allocate(tmp(n))
    if (n > 0_ik) tmp = obs(1:n)
    call move_alloc(tmp, obs)
    if (n == 0_ik) then
      ok = .false.; msg = 'no supported observations parsed from TDM: ' // trim(tdm_path)
      return
    end if
    ok = .true.

  contains

    subroutine reset_block_meta()
      parts = ''; p_sta = 0_ik; path_seq = 0_ik; n_path = 0_ik
      time_sys = 'UTC'; range_units = 'km'; dop_units = 'm/s'; angle_type = 'RADEC'
      ref_frame = ''; radec_conv = ''
      integ_ref = 'MIDDLE'; mode_str = ''; path_str = ''; group_ovr = ''
      integ_s = 0.0_rk; tx_freq_hz = 0.0_rk; ta_num = 1.0_rk; ta_den = 1.0_rk; xp_delay_s = 0.0_rk
      cur_has_met = .false.; cur_no_media = .false.
      cur_p_hpa = 1013.25_rk; cur_t_k = 288.15_rk; cur_rh_pct = 50.0_rk
      cur_vtec = 0.0_rk; cur_vtec2 = -1.0_rk
      have_ang1 = .false.; have_ang2 = .false.; pending_ang_utc = ''
      pending_ang1 = 0.0_rk; pending_ang2 = 0.0_rk
    end subroutine reset_block_meta

    subroutine grow_obs_if_needed()
      if (n + 1_ik > cap) then
        allocate(tmp(2_ik * cap)); tmp(1:cap) = obs; call move_alloc(tmp, obs); cap = 2_ik * cap
      end if
    end subroutine grow_obs_if_needed

    subroutine flush_pending_angle()
      integer(ik) :: s1, s2
      character(len=128) :: em
      logical :: lok
      if (.not. (have_ang1 .and. have_ang2)) then
        have_ang1 = .false.; have_ang2 = .false.; return
      end if
      call resolve_stations_for_kind('ANGLE', s1, s2, lok, em)
      if (lok) then
        call grow_obs_if_needed()
        n = n + 1_ik
        obs(n) = apsis_obs_t()
        obs(n)%utc = trim(pending_ang_utc)
        obs(n)%utc_epoch = pending_ang_ep
        obs(n)%station_idx = s1
        obs(n)%sta_itrs = stations(s1)%itrs
        obs(n)%two_way = .false.
        obs(n)%path_mode = obs_path_one_way
        obs(n)%n_rows = 2_ik
        obs(n)%media = obs_media_none
        if (trim(angle_type) == 'AZEL') then
          obs(n)%kind = obs_kind_azel
        else
          obs(n)%kind = obs_kind_radec
          if (trim(radec_conv) == 'GCRS' .or. trim(radec_conv) == 'GCRF') then
            obs(n)%is_gcrs = .true.
          else if (trim(radec_conv) == 'ASTROMETRIC') then
            obs(n)%is_gcrs = .false.
          else if (trim(ref_frame) == 'GCRS' .or. trim(ref_frame) == 'GCRF') then
            obs(n)%is_gcrs = .true.
          else
            obs(n)%is_gcrs = .false.
          end if
        end if
        obs(n)%val = [pending_ang1, pending_ang2]
        obs(n)%sigma = [sig_ang, sig_ang]
        obs(n)%group = make_group_name('ANGLE', s1, 0_ik)
      end if
      have_ang1 = .false.; have_ang2 = .false.
    end subroutine flush_pending_angle

    subroutine resolve_stations_for_kind(kw, rx_idx, tx_idx, lok, em)
      character(len=*), intent(in) :: kw
      integer(ik), intent(out) :: rx_idx, tx_idx
      logical, intent(out) :: lok
      character(len=*), intent(out) :: em
      integer(ik) :: i, st_list(5), ns

      lok = .false.; em = ''; rx_idx = 0_ik; tx_idx = 0_ik
      ns = 0_ik
      if (n_path > 0_ik) then
        do i = 1_ik, n_path
          if (path_seq(i) >= 1_ik .and. path_seq(i) <= 5_ik) then
            if (p_sta(path_seq(i)) > 0_ik) then
              ns = ns + 1_ik
              st_list(ns) = p_sta(path_seq(i))
            end if
          end if
        end do
      end if
      if (ns == 0_ik) then
        do i = 1_ik, 5_ik
          if (p_sta(i) > 0_ik) then
            ns = ns + 1_ik
            st_list(ns) = p_sta(i)
          end if
        end do
      end if
      if (ns == 0_ik) then
        em = 'TDM block has no participant matching a known station'; return
      end if
      if (kw == 'DOR' .or. kw == 'VLBI_DELAY' .or. kw == 'VLBI_DELAY_RATE') then
        rx_idx = st_list(1)
        if (ns >= 2_ik .and. st_list(ns) /= rx_idx) tx_idx = st_list(ns)
        if (tx_idx == 0_ik .and. ns >= 2_ik) tx_idx = st_list(2)
      else
        ! PATH order is TX -> SC -> RX, so st_list(ns) is RX and st_list(1) is TX
        rx_idx = st_list(ns)
        if (ns >= 2_ik .and. st_list(1) /= st_list(ns)) then
          tx_idx = st_list(1)
        end if
      end if
      lok = .true.
    end subroutine resolve_stations_for_kind

    subroutine set_radio_path(ob, s1, s2)
      type(apsis_obs_t), intent(inout) :: ob
      integer(ik), intent(in) :: s1, s2
      if (s2 > 0_ik .and. s2 /= s1) then
        ob%path_mode = obs_path_three_way
      else if (n_path == 2_ik) then
        ob%path_mode = obs_path_one_way
      else
        ob%path_mode = obs_path_two_way
      end if
      ob%two_way = (ob%path_mode /= obs_path_one_way)
    end subroutine set_radio_path

    character(len=64) function make_group_name(tag, s1, s2) result(g)
      character(len=*), intent(in) :: tag
      integer(ik), intent(in) :: s1, s2
      if (len_trim(group_ovr) > 0) then
        g = trim(group_ovr)
      else if (s2 > 0_ik) then
        write(g, '("TDM_",A,"_",A,"_",A)') trim(tag), trim(stations(s1)%code), trim(stations(s2)%code)
      else
        write(g, '("TDM_",A,"_",A)') trim(tag), trim(stations(s1)%code)
      end if
    end function make_group_name

  end subroutine load_obs_ccsds_tdm

  integer(ik) function match_station(stations, name) result(idx)
    type(apsis_station_t), intent(in) :: stations(:)
    character(len=*), intent(in) :: name
    integer(ik) :: j
    idx = 0_ik
    do j = 1_ik, size(stations, kind=ik)
      if (trim(stations(j)%code) == trim(name)) then
        idx = j; return
      end if
    end do
  end function match_station

  subroutine parse_int_list(text, arr, n)
    character(len=*), intent(in) :: text
    integer(ik), intent(out) :: arr(:), n
    integer(ik) :: i, s, l, v, ios
    n = 0_ik; arr = 0_ik; l = len_trim(text); s = 1_ik
    do i = 1_ik, l + 1_ik
      if (i > l .or. text(i:i) == ',') then
        read(text(s:i - 1_ik), *, iostat=ios) v
        if (ios == 0 .and. n < size(arr, kind=ik)) then
          n = n + 1_ik; arr(n) = v
        end if
        s = i + 1_ik
      end if
    end do
  end subroutine parse_int_list

  subroutine split_epoch_value(rhs, ep_str, val_str, ok)
    character(len=*), intent(in) :: rhs
    character(len=*), intent(out) :: ep_str, val_str
    logical, intent(out) :: ok
    integer(ik) :: i, l
    ok = .false.; ep_str = ''; val_str = ''
    l = len_trim(rhs)
    do i = 1_ik, l
      if (rhs(i:i) == ' ' .or. rhs(i:i) == achar(9)) then
        ep_str = adjustl(trim(rhs(1:i - 1_ik)))
        val_str = adjustl(trim(rhs(i + 1:l)))
        ok = (len_trim(ep_str) > 0 .and. len_trim(val_str) > 0)
        return
      end if
    end do
  end subroutine split_epoch_value

  subroutine parse_tdm_epoch(text, time_sys, utc_ep, ok, msg)
    character(len=*), intent(in) :: text, time_sys
    type(epoch_t), intent(out) :: utc_ep
    logical, intent(out) :: ok
    character(len=*), intent(out) :: msg
    type(time_conversion_result_t) :: c1, c2

    ok = .false.; msg = ''
    c1 = parse_iso_utc_epoch(trim(text))
    if (.not. c1%has_value) then
      msg = 'invalid TDM ISO epoch: ' // trim(text); return
    end if
    select case (trim(time_sys))
    case ('UTC', '')
      utc_ep = c1%epoch
    case ('TAI')
      c2 = tai_to_utc(make_epoch(c1%epoch%jd%part1, c1%epoch%jd%part2, time_scale_tai))
      utc_ep = c2%epoch
    case ('GPS')
      c2 = tai_to_utc(make_epoch(c1%epoch%jd%part1, c1%epoch%jd%part2 + 19.0_rk / 86400.0_rk, time_scale_tai))
      utc_ep = c2%epoch
    case ('TT', 'TDT')
      c2 = tt_to_tai(make_epoch(c1%epoch%jd%part1, c1%epoch%jd%part2, time_scale_tt))
      c2 = tai_to_utc(c2%epoch)
      utc_ep = c2%epoch
    case default
      msg = 'unsupported TDM TIME_SYSTEM: ' // trim(time_sys); return
    end select
    ok = .true.
  end subroutine parse_tdm_epoch

  subroutine shift_integ_midpoint(utc_ep, dt_s, integ_ref)
    type(epoch_t), intent(inout) :: utc_ep
    real(rk), intent(in) :: dt_s
    character(len=*), intent(in) :: integ_ref
    real(rk) :: shift_s
    shift_s = 0.0_rk
    if (trim(integ_ref) == 'END') then
      shift_s = -0.5_rk * dt_s
    else if (trim(integ_ref) == 'START') then
      shift_s = 0.5_rk * dt_s
    end if
    if (shift_s /= 0.0_rk) then
      utc_ep = make_epoch(utc_ep%jd%part1, utc_ep%jd%part2 + shift_s / 86400.0_rk, utc_ep%scale)
    end if
  end subroutine shift_integ_midpoint

end module apsis_tdm_parser
