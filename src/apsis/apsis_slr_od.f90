! Unified Near-Earth batch orbit determination and forecast module for Apsis.
! Supports:
!   - Multi-modality OD (--near-earth-od): RANGE (1/2/3-way, USB/UXB/SLR),
!     RANGE_RATE (1/2/3-way instant/counted Doppler), RADEC, AZEL,
!     VLBI_DELAY / DDOR, VLBI_DELAY_RATE, GNSS (PR/CP/DOPPLER via SP3+CLK & RINEX 3),
!     and native CCSDS TDM v2 KVN files.
!   - Full ILRS SLR production route (--slr-observations): native CRD v1/v2,
!     ITRF/SINEX monument+eccentricity catalog, BLQ tidal loading, NRLMSIS 2.1 drag
!     with v7 daily Cd mean-equality KKT, v8 fit-span mean u-dot RTN frequency,
!     432-seed J2 cold-start IOD + geometric refinement, warm-start propagation,
!     v6 orbit-domain convergence, and causal replay guards.
module apsis_slr_od
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use, intrinsic :: iso_fortran_env, only: error_unit, output_unit
  use apsis_kinds, only: ik => i32, rk => r64
  use apsis_angles_iod, only: angles_iod_from_apsis_obs, angles_iod_result_t
  use apsis_ksg, only: ksg_options_t, ksg_propagate, ksg_propagate_targets, ksg_result_t, &
      ksg_status_ok
  use apsis_attitude, only: evaluate_attitude_table
  use apsis_gnss_antex, only: gnss_rx_pco_if_m
  use apsis_near_earth, only: apsis_near_earth_accel, apsis_near_earth_configure_box_wing, &
      apsis_near_earth_load, apsis_near_earth_load_attitude, apsis_near_earth_load_drag, &
      apsis_near_earth_load_manifests, apsis_near_earth_model_t, clear_near_earth_param_override, &
      compute_fit_span_mean_u_rate, set_near_earth_param_override
  use apsis_obs_model, only: append_apsis_obs, apply_gnss_epoch_clock_resid, &
      apply_gnss_epoch_clock_schur, apply_obs_biases, apsis_c_light, apsis_deg_to_rad, &
      apsis_gnss_context_t, apsis_gnss_windup_state_t, apsis_obs_bias_catalog_t, &
      apsis_obs_eval_t, apsis_obs_t, &
      apsis_pi, apsis_slr_station_catalog_t, apsis_station_t, bias_kind_gnss_amb, &
      bias_kind_gnss_clk0, &
      bias_kind_time, bias_kind_vlbi_clock, build_obs_bias_catalog, cross3_vec, &
      eval_apsis_obs, huber_weight_and_loss, load_apsis_gnss_context, load_obs_native_crd, &
      load_obs_native_rinex3, load_obs_unified_csv, load_slr_monument_catalog, &
      load_stations_unified_csv, obs_frame_gcrs, obs_kind_azel, obs_kind_gnss_cp, obs_kind_gnss_pr, &
      obs_kind_radec, obs_kind_range, obs_kind_range_rate, obs_kind_vlbi_delay, &
      obs_media_none, obs_media_optical, parse_iso_utc_epoch, prepare_obs_kinematics, &
      shift_radec_obs_time, sort_apsis_obs, to_lower_str
  use apsis_tdm_parser, only: load_obs_ccsds_tdm
  use apsis_spacecraft_parameters, only: resolve_spacecraft_parameters, &
      spacecraft_parameter_input_t, spacecraft_parameter_report, spacecraft_parameters_t
  use apsis_time_service, only: calendar_result_t, tai_to_tt, tai_to_utc, &
      time_conversion_result_t, tt_to_tai, utc_to_calendar, utc_to_tai
  use apsis_time_types, only: epoch_t, make_epoch, time_scale_tt
  implicit none
  private

  real(rk), parameter :: earth_j2 = 1.08262668e-3_rk
  real(rk), parameter :: earth_re = 6378136.3_rk
  real(rk), parameter :: daily_cd_accel_threshold = 5.0e-11_rk
  real(rk), parameter :: daily_cd_prior_sigma = 0.3_rk
  real(rk), parameter :: coarse_iod_rms_limit_m = 10000.0_rk
  integer(ik), parameter :: n_state = 6_ik, n_rtn_max = 9_ik

  type(apsis_near_earth_model_t), pointer, save :: active_model => null()
!$omp threadprivate(active_model)
  integer(ik), save :: active_n_cd = 0_ik
  integer(ik), save :: active_n_cr = 0_ik
  integer(ik), save :: active_n_rtn = 0_ik
  integer(ik), save :: active_n_rtn_seg = 0_ik
  integer(ik), save :: active_np = 6_ik

  public :: run_apsis_slr_od_cli, run_apsis_common_slr_cli

contains

  subroutine ksg_state_cb(time, position, velocity, acceleration, status)
    real(rk), intent(in) :: time, position(:), velocity(:)
    real(rk), intent(out) :: acceleration(:)
    integer(ik), intent(out) :: status
    call apsis_near_earth_accel(active_model, time, position(1:3), velocity(1:3), &
        acceleration(1:3), status)
  end subroutine ksg_state_cb

  ! Variational callback: columns 1..6 = initial state, 7..6+n_cd = daily Cd,
  ! 7+n_cd .. 6+n_cd+n_rtn = 9 RTN empirical accelerations.
  subroutine ksg_var_cb(time, position, velocity, acceleration, status)
    real(rk), intent(in) :: time, position(:), velocity(:)
    real(rk), intent(out) :: acceleration(:)
    integer(ik), intent(out) :: status
    real(rk) :: r(3), v(3), g_mat(3, 3), drag_unit(3), srp_unit(3), r_hat(3), h_vec(3), n_hat(3), t_hat(3)
    real(rk) :: phase, cph, sph, rtn_basis(3, 3), acc_lin(3)
    integer(ik) :: k, seg_idx, cd_seg, rtn_seg, axis_j, i0, i1, col_rtn0

    r = position(1:3)
    v = velocity(1:3)
    call apsis_near_earth_accel(active_model, time, r, v, acceleration(1:3), status, &
        drag_unit_out=drag_unit, cd_seg_out=cd_seg, pos_jac_out=g_mat, rtn_seg_out=rtn_seg, &
        srp_unit_out=srp_unit)
    if (status /= 0_ik) return

    do k = 1_ik, n_state
      i0 = 3_ik * k + 1_ik
      i1 = i0 + 2_ik
      acceleration(i0:i1) = matmul(g_mat, position(i0:i1))
    end do

    do seg_idx = 1_ik, active_n_cd
      k = n_state + seg_idx
      i0 = 3_ik * k + 1_ik
      i1 = i0 + 2_ik
      acc_lin = matmul(g_mat, position(i0:i1))
      if (cd_seg == seg_idx) acc_lin = acc_lin + drag_unit
      acceleration(i0:i1) = acc_lin
    end do

    if (active_n_cr > 0_ik) then
      k = n_state + active_n_cd + 1_ik
      i0 = 3_ik * k + 1_ik
      i1 = i0 + 2_ik
      acceleration(i0:i1) = matmul(g_mat, position(i0:i1)) + srp_unit
    end if

    if (active_n_rtn > 0_ik) then
      r_hat = r / max(norm2(r), 1.0e-30_rk)
      h_vec = cross3_vec(r, v)
      n_hat = h_vec / max(norm2(h_vec), 1.0e-30_rk)
      t_hat = cross3_vec(n_hat, r_hat)
      rtn_basis(:, 1) = r_hat
      rtn_basis(:, 2) = t_hat
      rtn_basis(:, 3) = n_hat
      col_rtn0 = n_state + active_n_cd + active_n_cr
      if (active_n_rtn_seg > 0_ik) then
        do seg_idx = 1_ik, active_n_rtn_seg
          do axis_j = 1_ik, 3_ik
            k = col_rtn0 + 3_ik * (seg_idx - 1_ik) + axis_j
            i0 = 3_ik * k + 1_ik
            i1 = i0 + 2_ik
            acc_lin = matmul(g_mat, position(i0:i1))
            if (rtn_seg == seg_idx) acc_lin = acc_lin + rtn_basis(:, axis_j)
            acceleration(i0:i1) = acc_lin
          end do
        end do
      else
        phase = active_model%rtn_mean_motion * time
        cph = cos(phase)
        sph = sin(phase)
        do k = 1_ik, 3_ik
          i0 = 3_ik * (col_rtn0 + k) + 1_ik
          i1 = i0 + 2_ik
          acceleration(i0:i1) = matmul(g_mat, position(i0:i1)) + rtn_basis(:, k)
        end do
        do k = 4_ik, 6_ik
          i0 = 3_ik * (col_rtn0 + k) + 1_ik
          i1 = i0 + 2_ik
          acceleration(i0:i1) = matmul(g_mat, position(i0:i1)) + cph * rtn_basis(:, k - 3_ik)
        end do
        do k = 7_ik, 9_ik
          i0 = 3_ik * (col_rtn0 + k) + 1_ik
          i1 = i0 + 2_ik
          acceleration(i0:i1) = matmul(g_mat, position(i0:i1)) + sph * rtn_basis(:, k - 6_ik)
        end do
      end if
    end if
  end subroutine ksg_var_cb

  subroutine run_apsis_slr_od_cli(config_path, output_prefix, data_root)
    character(len=*), intent(in) :: config_path, output_prefix, data_root
    character(len=64) :: epoch_utc = '', forecast_start_utc = '', gnss_clock_mode = 'polynomial'
    character(len=512) :: eop_manifest = '', station_csv = '', observation_csv = ''
    character(len=512) :: tdm_file = '', gnss_rinex_file = '', gnss_sp3_file = '', gnss_clk_file = ''
    character(len=512) :: gnss_antex_file = '', gnss_rx_antex_file = '', gnss_osb_file = ''
    character(len=32) :: gnss_rx_antenna_type = ''
    real(rk) :: gnss_rx_x_body(3) = [1.0_rk, 0.0_rk, 0.0_rk]
    real(rk) :: gnss_rx_y_body(3) = [0.0_rk, 1.0_rk, 0.0_rk]
    real(rk) :: gnss_rx_z_body(3) = [0.0_rk, 0.0_rk, 1.0_rk]
    real(rk) :: rx_axes(3, 3), rx_pco_if(3) = 0.0_rk
    character(len=512) :: range_bias_groups = '', doppler_bias_groups = '', time_bias_groups = ''
    character(len=512) :: vlbi_clock_groups = '', azel_bias_groups = ''
    character(len=512) :: atmos_dir = '', atmos_driver_manifest = '', attitude_series_path = ''
    character(len=64) :: attitude_model = 'spherical'
    character(len=256) :: srp_shape_model_id = '', drag_shape_model_id = ''
    real(rk) :: antenna_body_offset_m(3) = 0.0_rk
    real(rk) :: state(6) = 0.0_rk, forecast_days = 7.0_rk, output_step_seconds = 300.0_rk
    real(rk) :: mass_kg = 406.965_rk, srp_area_m2 = 0.282743338823_rk
    real(rk) :: reflectivity = 1.0_rk, erp_area_m2 = 0.282743338823_rk
    real(rk) :: drag_area_m2 = 0.0_rk, drag_coefficient = 2.2_rk
    real(rk) :: com_offset_m = 0.251_rk, rtn_prior_sigma = 1.0e-8_rk, rtn_segment_seconds = 0.0_rk
    real(rk) :: gnss_sigma_pr_m = 1.0_rk, gnss_sigma_cp_m = 0.01_rk, gnss_sigma_doppler_hz = 0.1_rk
    real(rk) :: cr_prior_sigma = 0.2_rk, azel_bias_prior_sigma_arcsec = 30.0_rk
    type(time_conversion_result_t) :: fc_conv
    real(rk) :: fc_start_s, has_fc_start_s
    integer(ik) :: gravity_degree = 30_ik, max_iterations = 20_ik, i
    logical :: estimate_rtn = .false., estimate_cd = .true., estimate_cr = .true.
    logical :: include_drag = .false., include_tides = .true.
    logical :: gnss_ionosphere_free = .true., gnss_use_doppler = .true., estimate_gnss_amb = .true.
    logical :: gnss_phase_windup = .false., gnss_fix_ambiguities = .false.
    namelist /near_earth_od/ epoch_utc, forecast_start_utc, state, forecast_days, output_step_seconds, &
        eop_manifest, station_csv, observation_csv, tdm_file, gnss_rinex_file, &
        gnss_sp3_file, gnss_clk_file, gnss_antex_file, gnss_rx_antex_file, gnss_rx_antenna_type, &
        gnss_rx_x_body, gnss_rx_y_body, gnss_rx_z_body, gnss_osb_file, gnss_ionosphere_free, &
        gnss_use_doppler, gnss_phase_windup, gnss_fix_ambiguities, gnss_sigma_pr_m, gnss_sigma_cp_m, &
        gnss_sigma_doppler_hz, range_bias_groups, doppler_bias_groups, time_bias_groups, &
        vlbi_clock_groups, azel_bias_groups, azel_bias_prior_sigma_arcsec, gnss_clock_mode, estimate_gnss_amb, mass_kg, srp_area_m2, &
        reflectivity, erp_area_m2, drag_area_m2, drag_coefficient, com_offset_m, &
        gravity_degree, max_iterations, estimate_rtn, estimate_cd, estimate_cr, cr_prior_sigma, &
        rtn_prior_sigma, rtn_segment_seconds, include_drag, include_tides, atmos_dir, &
        atmos_driver_manifest, attitude_model, attitude_series_path, antenna_body_offset_m, &
        srp_shape_model_id, drag_shape_model_id

    type(apsis_near_earth_model_t), target :: model
    type(apsis_station_t), allocatable :: stations(:)
    type(apsis_obs_t), allocatable :: obs(:), extra_obs(:)
    type(apsis_gnss_context_t) :: gnss_ctx
    type(apsis_obs_bias_catalog_t) :: bias_cat
    type(angles_iod_result_t) :: iod_res
    type(ksg_options_t) :: iod_ksg_opt
    type(ksg_result_t) :: iod_ksg_res
    integer(ik) :: u_in, ios, n_obs, n_rows
    real(rk) :: body_off(3)
    logical :: ok, exists, has_gnss, epoch_clk
    character(len=256) :: err_msg

    inquire(file=trim(output_prefix) // '.solution.json', exist=exists)
    if (exists) call fail_msg('output already exists: ' // trim(output_prefix) // '.solution.json')

    open(newunit=u_in, file=trim(config_path), status='old', action='read', iostat=ios)
    if (ios /= 0) call fail_msg('cannot open config: ' // trim(config_path))
    read(u_in, nml=near_earth_od, iostat=ios)
    close(u_in)
    if (ios /= 0) call fail_msg('failed reading &near_earth_od namelist')

    call resolve_data_path(eop_manifest, data_root)
    call resolve_data_path(atmos_dir, data_root, is_dir_opt=.true.)
    call resolve_data_path(atmos_driver_manifest, data_root)
    call resolve_data_path(attitude_series_path, data_root)
    call resolve_data_path(station_csv, data_root)
    call resolve_data_path(observation_csv, data_root)
    call resolve_data_path(tdm_file, data_root)
    call resolve_data_path(gnss_rinex_file, data_root)
    call resolve_data_path(gnss_sp3_file, data_root)
    call resolve_data_path(gnss_clk_file, data_root)
    call resolve_data_path(gnss_antex_file, data_root)
    call resolve_data_path(gnss_rx_antex_file, data_root)
    call resolve_data_path(gnss_osb_file, data_root)

    call apsis_near_earth_load(model, data_root, eop_manifest, epoch_utc, &
        mass_kg, srp_area_m2, reflectivity, erp_area_m2, gravity_degree, ok)
    if (.not. ok) call fail_msg('model load failed')

    if (include_drag .or. len_trim(atmos_driver_manifest) > 0) then
      if (len_trim(atmos_dir) == 0) atmos_dir = trim(data_root) // '/extern/nrlmsis21'
      if (drag_area_m2 <= 0.0_rk) drag_area_m2 = srp_area_m2
      call apsis_near_earth_load_drag(model, trim(atmos_dir), trim(atmos_driver_manifest), &
          drag_area_m2, drag_coefficient, ok)
      if (.not. ok) call fail_msg('drag load failed')
    end if
    if (len_trim(attitude_series_path) > 0) then
      call apsis_near_earth_load_attitude(model, attitude_series_path, ok)
      if (.not. ok) call fail_msg('attitude table load failed')
    end if
    if (len_trim(srp_shape_model_id) > 0 .or. len_trim(drag_shape_model_id) > 0) then
      call apsis_near_earth_configure_box_wing(model, srp_shape_model_id, drag_shape_model_id, ok)
      if (.not. ok) call fail_msg('box-wing configuration failed')
    end if

    if (len_trim(station_csv) == 0 .and. len_trim(observation_csv) > 0 .and. &
        len_trim(tdm_file) == 0 .and. len_trim(gnss_rinex_file) == 0 .and. &
        len_trim(gnss_sp3_file) == 0) then
      call load_legacy_slr_csv(trim(observation_csv), com_offset_m, stations, obs)
    else
      if (len_trim(station_csv) > 0) then
        call load_stations_unified_csv(trim(station_csv), stations)
      else
        allocate(stations(0))
      end if
      allocate(obs(0))
      if (len_trim(observation_csv) > 0) then
        call load_obs_unified_csv(trim(observation_csv), stations, extra_obs)
        do i = 1_ik, size(extra_obs, kind=ik)
          if (extra_obs(i)%media == obs_media_optical .and. extra_obs(i)%com_offset_m == 0.0_rk) then
            extra_obs(i)%com_offset_m = com_offset_m
          end if
        end do
        call append_apsis_obs(obs, extra_obs)
      end if
      if (len_trim(tdm_file) > 0) then
        call load_obs_ccsds_tdm(trim(tdm_file), stations, extra_obs, ok, err_msg)
        if (.not. ok) call fail_msg(trim(err_msg))
        call append_apsis_obs(obs, extra_obs)
      end if
      if (len_trim(gnss_rinex_file) > 0) then
        call load_obs_native_rinex3(trim(gnss_rinex_file), gnss_ionosphere_free, &
            gnss_use_doppler, gnss_sigma_pr_m, gnss_sigma_cp_m, gnss_sigma_doppler_hz, &
            extra_obs, ok, err_msg, osb_path_opt=gnss_osb_file)
        if (.not. ok) call fail_msg(trim(err_msg))
        call append_apsis_obs(obs, extra_obs)
      end if
    end if
    n_obs = size(obs, kind=ik)
    if (n_obs < 3_ik) call fail_msg('fewer than 3 observations')

    has_gnss = any(obs%kind >= obs_kind_gnss_pr)
    if (has_gnss) then
      rx_axes(:, 1) = gnss_rx_x_body
      rx_axes(:, 2) = gnss_rx_y_body
      rx_axes(:, 3) = gnss_rx_z_body
      call load_apsis_gnss_context(gnss_sp3_file, gnss_clk_file, gnss_ctx, ok, err_msg, &
          antex_path_opt=gnss_antex_file, ionosphere_free_opt=gnss_ionosphere_free, &
          use_windup_opt=gnss_phase_windup, rx_antex_path_opt=gnss_rx_antex_file, &
          rx_type_opt=gnss_rx_antenna_type, rx_axes_opt=rx_axes)
      if (.not. ok) call fail_msg(trim(err_msg))
      if (gnss_ctx%has_antex) then
        write(output_unit, '(A,I0,A,A)') 'GNSS_ANTEX entries=', gnss_ctx%antex%n_entries, &
            ' source=', trim(gnss_antex_file)
      end if
      if (gnss_ctx%has_rx_antenna) then
        rx_pco_if = gnss_rx_pco_if_m(gnss_ctx%rx_antenna, gnss_ionosphere_free)
        write(output_unit, '(A,A,A,3F9.4,A,A)') 'GNSS_RX_ANTENNA type=', &
            trim(gnss_rx_antenna_type), ' PCO_IF[X,Y,Z]_m=', rx_pco_if, ' source=', &
            trim(gnss_rx_antex_file)
      end if
    end if

    call prepare_obs_kinematics(obs, stations, obs_frame_gcrs, model%eop_table, &
        model%ephemeris%value, model%tt_start, include_tides, n_rows)

    if (all(state == 0.0_rk)) then
      call angles_iod_from_apsis_obs(obs, n_obs, model%earth_gm, model%eop_table, iod_res)
      if (.not. iod_res%valid) then
        call fail_msg('initial state not provided and auto angles-only IOD failed: ' // trim(iod_res%message))
      end if
      if (abs(iod_res%epoch_s) > 1.0e-6_rk) then
        iod_ksg_opt%step_seconds = 60.0_rk
        iod_ksg_opt%order = 14_ik
        iod_ksg_opt%compensated = .true.
        model%include_rtn = .false.
        active_model => model
        call ksg_propagate(iod_res%epoch_s, iod_res%position_m, iod_res%velocity_m_per_s, &
            0.0_rk, ksg_state_cb, iod_ksg_opt, iod_ksg_res)
        nullify(active_model)
        if (.not. iod_ksg_res%valid .or. iod_ksg_res%status /= ksg_status_ok) then
          call fail_msg('auto angles-only IOD succeeded, but propagation back to epoch_utc failed')
        end if
        state(1:3) = iod_ksg_res%final_position
        state(4:6) = iod_ksg_res%final_velocity
      else
        state(1:3) = iod_res%position_m
        state(4:6) = iod_res%velocity_m_per_s
      end if
      write(output_unit, '(A,3(1X,I0),A,ES12.5,A,ES12.5,A,I0)') &
          'AUTO_IOD source=gauss_angles_iod obs_idx=', iod_res%triplet_obs_indices, &
          ' r0_m=', norm2(state(1:3)), ' v0_m_s=', norm2(state(4:6)), &
          ' refine_iters=', iod_res%refine_iterations_used
    end if

    call build_obs_bias_catalog(obs, range_bias_groups, doppler_bias_groups, time_bias_groups, &
        vlbi_clock_groups, gnss_clock_mode, estimate_gnss_amb, bias_cat, &
        azel_bias_groups_opt=azel_bias_groups, azel_bias_prior_sigma_opt=azel_bias_prior_sigma_arcsec, &
        stations_opt=stations)
    epoch_clk = (to_lower_str(trim(adjustl(gnss_clock_mode))) == 'epoch')

    body_off = antenna_body_offset_m
    if (has_gnss .and. gnss_ctx%has_rx_antenna) then
      ! antenna_body_offset_m is CoM -> antenna reference point (ARP); add ANTEX PCO along antenna axes.
      body_off = body_off + rx_pco_if(1) * gnss_rx_x_body + rx_pco_if(2) * gnss_rx_y_body + &
          rx_pco_if(3) * gnss_rx_z_body
    end if
    has_fc_start_s = -1.0_rk
    if (len_trim(forecast_start_utc) > 0) then
      fc_conv = parse_iso_utc_epoch(trim(forecast_start_utc))
      if (.not. fc_conv%has_value) call fail_msg('forecast_start_utc parse failed: ' // trim(forecast_start_utc))
      fc_conv = utc_to_tai(fc_conv%epoch)
      if (.not. fc_conv%has_value) call fail_msg('forecast_start_utc UTC->TAI failed')
      fc_conv = tai_to_tt(fc_conv%epoch)
      if (.not. fc_conv%has_value) call fail_msg('forecast_start_utc TAI->TT failed')
      fc_start_s = ((fc_conv%epoch%jd%part1 - model%tt_start%jd%part1) + &
          (fc_conv%epoch%jd%part2 - model%tt_start%jd%part2)) * 86400.0_rk
      if (fc_start_s < -1.0e-3_rk) call fail_msg('forecast_start_utc cannot precede epoch_utc')
      has_fc_start_s = max(0.0_rk, fc_start_s)
    end if

    call solve_near_earth_batch(model, obs, n_rows, state, trim(attitude_model), body_off, &
        estimate_rtn, estimate_cd, drag_coefficient, rtn_prior_sigma, max_iterations, &
        forecast_days, output_step_seconds, (forecast_days > 0.0_rk), .false., output_prefix, &
        'NEAR_EARTH_OD', 1.0e-3_rk, 1.0e-6_rk, gnss_ctx_opt=gnss_ctx, &
        bias_cat_opt=bias_cat, gnss_epoch_clock_opt=epoch_clk, &
        rtn_seg_seconds_opt=rtn_segment_seconds, gnss_fix_amb_opt=gnss_fix_ambiguities, &
        estimate_cr_opt=estimate_cr, cr_prior_sigma_opt=cr_prior_sigma, &
        forecast_start_s_opt=has_fc_start_s)
  end subroutine run_apsis_slr_od_cli

  subroutine run_apsis_common_slr_cli(crd_path, od_data_dir, output_prefix, warm_start_path, &
      forecast_policy_path, use_nominal_rtn_freq)
    character(len=*), intent(in) :: crd_path, od_data_dir, output_prefix
    character(len=*), intent(in) :: warm_start_path, forecast_policy_path
    logical, intent(in) :: use_nominal_rtn_freq

    ! &auxiliary
    character(len=1024) :: leap_manifest, eop_manifest, gravity_manifest, ocean_tide_manifest
    character(len=1024) :: ephemeris_manifest, constants_manifest, radiation_manifest
    character(len=1024) :: station_manifest, discontinuity_manifest, eccentricity_manifest
    character(len=1024) :: atmosphere_directory, driver_manifest, driver_series
    character(len=1024) :: solar_irradiance_series
    character(len=128) :: solar_irradiance_sha256
    namelist /auxiliary/ leap_manifest, eop_manifest, gravity_manifest, ocean_tide_manifest, &
        ephemeris_manifest, constants_manifest, radiation_manifest, station_manifest, &
        discontinuity_manifest, eccentricity_manifest, atmosphere_directory, driver_manifest, &
        driver_series, solar_irradiance_series, solar_irradiance_sha256

    ! &physical
    character(len=64) :: physical_target_id, attitude_model
    character(len=512) :: physical_version, physical_source, initial_orbit_source
    character(len=256) :: drag_shape_model_id, srp_shape_model_id, slr_range_correction_model_id
    character(len=1024) :: attitude_series_path, attitude_series_sha256
    real(rk) :: attitude_sample_interval_seconds
    real(rk) :: mass_kg, srp_effective_area_m2, earth_radiation_area_m2, drag_area_m2
    real(rk) :: drag_coefficient, reflector_body_offset_m(3), optical_range_correction_m
    real(rk) :: nominal_a_m, nominal_inclination_deg, valid_from_utc_jd, valid_until_utc_jd
    namelist /physical/ physical_target_id, physical_version, physical_source, &
        initial_orbit_source, attitude_model, drag_shape_model_id, srp_shape_model_id, &
        slr_range_correction_model_id, attitude_series_path, attitude_series_sha256, &
        attitude_sample_interval_seconds, mass_kg, srp_effective_area_m2, &
        earth_radiation_area_m2, drag_area_m2, drag_coefficient, reflector_body_offset_m, &
        optical_range_correction_m, nominal_a_m, nominal_inclination_deg, &
        valid_from_utc_jd, valid_until_utc_jd

    ! &warm_start
    character(len=64) :: version, target_id, frame, time_scale, position_unit, velocity_unit
    character(len=64) :: source_kind, availability
    character(len=128) :: source_sha256
    character(len=1024) :: source_path, source_version
    real(rk) :: epoch_tt(2), source_cutoff_tt(2), state_si(6)
    namelist /warm_start/ version, target_id, frame, time_scale, position_unit, &
        velocity_unit, epoch_tt, state_si, source_kind, source_path, source_sha256, &
        source_version, source_cutoff_tt, availability

    ! &forecast_environment
    character(len=128) :: forecast_policy_version
    real(rk) :: forecast_cutoff_utc_jd, maximum_environment_observation_utc_jd
    logical :: historical_availability_verified
    namelist /forecast_environment/ forecast_policy_version, forecast_cutoff_utc_jd, &
        maximum_environment_observation_utc_jd, historical_availability_verified

    type(apsis_near_earth_model_t), target :: model
    type(apsis_slr_station_catalog_t) :: slr_cat
    type(apsis_station_t), allocatable :: stations(:)
    type(apsis_obs_t), allocatable :: obs(:)
    type(spacecraft_parameter_input_t) :: user_sc, cat_sc
    type(spacecraft_parameters_t) :: resolved_sc
    type(epoch_t) :: first_utc, last_utc, first_tt, seed_ep
    real(rk) :: seed_state(6), x_refine(6), mean_drag, span_s, first_jd, last_jd, coarse_rms
    real(rk) :: body_off(3)
    integer(ik) :: u, ios, n_obs, n_rows, i, n_probe
    logical :: ok, exists, use_daily_cd
    character(len=64) :: target_ilrs
    character(len=512) :: aux_path, target_path, msg

    inquire(file=trim(output_prefix) // '.solution.json', exist=exists)
    if (exists) call fail_msg('output already exists: ' // trim(output_prefix) // '.solution.json')

    ! Reset auxiliary namelist variables
    leap_manifest = ''; eop_manifest = ''; gravity_manifest = ''; ocean_tide_manifest = ''
    ephemeris_manifest = ''; constants_manifest = ''; radiation_manifest = ''
    station_manifest = ''; discontinuity_manifest = ''; eccentricity_manifest = ''
    atmosphere_directory = ''; driver_manifest = ''; driver_series = ''
    solar_irradiance_series = ''; solar_irradiance_sha256 = ''

    aux_path = trim(od_data_dir) // '/auxiliary.nml'
    open(newunit=u, file=trim(aux_path), status='old', action='read', iostat=ios)
    if (ios /= 0) call fail_msg('cannot open auxiliary.nml: ' // trim(aux_path))
    read(u, nml=auxiliary, iostat=ios)
    close(u)
    if (ios /= 0) call fail_msg('failed reading &auxiliary namelist')

    ! Load temporary near-Earth model using J2000 placeholder before obs epoch is known
    first_tt = make_epoch(2451545.0_rk, 0.0_rk, time_scale_tt)
    call apsis_near_earth_load_manifests(model, leap_manifest, ephemeris_manifest, &
        constants_manifest, gravity_manifest, ocean_tide_manifest, radiation_manifest, &
        eop_manifest, first_tt, 1000.0_rk, 10.0_rk, 1.0_rk, 10.0_rk, 0_ik, ok)
    if (.not. ok) call fail_msg('near-Earth model manifest load failed')

    call load_slr_monument_catalog(station_manifest, discontinuity_manifest, &
        eccentricity_manifest, slr_cat, ok, msg)
    if (.not. ok) call fail_msg('SLR catalog: ' // trim(msg))

    call load_obs_native_crd(crd_path, slr_cat, 1.0_rk, 0.0_rk, obs, stations, target_ilrs, ok, msg)
    if (.not. ok) call fail_msg('CRD load: ' // trim(msg))
    n_obs = size(obs, kind=ik)
    write(output_unit, '(A,A,A,I0)') 'CRD loaded target=', trim(target_ilrs), ' normal_points=', n_obs

    ! Read targets/<ILRS>.nml
    physical_target_id = ''; physical_version = ''; physical_source = ''; initial_orbit_source = ''
    attitude_model = 'spherical'; drag_shape_model_id = ''; srp_shape_model_id = ''
    slr_range_correction_model_id = ''; attitude_series_path = ''; attitude_series_sha256 = ''
    attitude_sample_interval_seconds = 0.0_rk
    mass_kg = 0.0_rk; srp_effective_area_m2 = 0.0_rk; earth_radiation_area_m2 = 0.0_rk
    drag_area_m2 = 0.0_rk; drag_coefficient = 0.0_rk; reflector_body_offset_m = 0.0_rk
    optical_range_correction_m = 0.0_rk; nominal_a_m = 0.0_rk; nominal_inclination_deg = -1.0_rk
    valid_from_utc_jd = 0.0_rk; valid_until_utc_jd = 0.0_rk

    target_path = trim(od_data_dir) // '/targets/' // trim(target_ilrs) // '.nml'
    open(newunit=u, file=trim(target_path), status='old', action='read', iostat=ios)
    if (ios /= 0) call fail_msg('cannot open target physical file: ' // trim(target_path))
    read(u, nml=physical, iostat=ios)
    close(u)
    if (ios /= 0) call fail_msg('failed reading &physical namelist: ' // trim(target_path))
    if (trim(physical_target_id) /= trim(target_ilrs)) &
        call fail_msg('target physical_target_id mismatch')

    cat_sc%mass_kg = mass_kg
    cat_sc%srp_area_m2 = srp_effective_area_m2
    cat_sc%drag_area_m2 = drag_area_m2
    cat_sc%earth_radiation_area_m2 = earth_radiation_area_m2
    cat_sc%reflectivity = 1.0_rk
    cat_sc%drag_coefficient = drag_coefficient
    cat_sc%source = trim(physical_source)
    resolved_sc = resolve_spacecraft_parameters(user_sc, cat_sc)
    if (.not. resolved_sc%valid) call fail_msg('spacecraft params: ' // trim(resolved_sc%problem))
    call spacecraft_parameter_report(resolved_sc, output_unit, 'SPACECRAFT_PARAMETER ')

    model%mass_kg = resolved_sc%mass_kg%value
    model%srp_area_m2 = resolved_sc%srp_area_m2%value
    model%reflectivity = 1.0_rk
    model%erp_area_m2 = resolved_sc%earth_radiation_area_m2%value
    model%drag_area_m2 = resolved_sc%drag_area_m2%value
    model%drag_coeff = resolved_sc%drag_coefficient%value
    if (len_trim(attitude_series_path) > 0) then
      call apsis_near_earth_load_attitude(model, attitude_series_path, ok)
      if (.not. ok) call fail_msg('attitude table load failed')
    end if
    if (len_trim(srp_shape_model_id) > 0 .or. len_trim(drag_shape_model_id) > 0) then
      call apsis_near_earth_configure_box_wing(model, srp_shape_model_id, drag_shape_model_id, ok)
      if (.not. ok) call fail_msg('box-wing configuration failed')
    end if

    ! Adjust optical range correction (added to computed range => subtracted from com_offset_m)
    do i = 1_ik, n_obs
      obs(i)%com_offset_m = obs(i)%com_offset_m - optical_range_correction_m
    end do

    ! Sort observation epochs first without modifying sta_itrs, then apply tides once.
    do i = 1_ik, n_obs
      obs(i)%t_s = ((obs(i)%tt_epoch%jd%part1 - obs(1)%tt_epoch%jd%part1) + &
                    (obs(i)%tt_epoch%jd%part2 - obs(1)%tt_epoch%jd%part2)) * 86400.0_rk
    end do
    call sort_apsis_obs(obs)
    first_tt = obs(1)%tt_epoch
    model%tt_start = first_tt
    call prepare_obs_kinematics(obs, stations, obs_frame_gcrs, model%eop_table, &
        model%ephemeris%value, first_tt, .true., n_rows)
    span_s = obs(n_obs)%t_s
    first_utc = obs(1)%utc_epoch
    last_utc = obs(n_obs)%utc_epoch
    first_jd = first_utc%jd%part1 + first_utc%jd%part2
    last_jd = last_utc%jd%part1 + last_utc%jd%part2
    if (valid_from_utc_jd > 0.0_rk .and. valid_until_utc_jd > 0.0_rk) then
      if (first_jd < valid_from_utc_jd .or. last_jd >= valid_until_utc_jd) &
          call fail_msg('physical data outside documented validity window')
    end if

    if (len_trim(forecast_policy_path) > 0) then
      forecast_policy_version = ''; forecast_cutoff_utc_jd = 0.0_rk
      maximum_environment_observation_utc_jd = 0.0_rk; historical_availability_verified = .false.
      open(newunit=u, file=trim(forecast_policy_path), status='old', action='read', iostat=ios)
      if (ios /= 0) call fail_msg('cannot open forecast replay policy')
      read(u, nml=forecast_environment, iostat=ios)
      close(u)
      if (ios /= 0) call fail_msg('failed reading &forecast_environment namelist')
      if (trim(forecast_policy_version) /= 'past-only-persistence-v1') &
          call fail_msg('unsupported forecast_policy_version')
      if (abs(forecast_cutoff_utc_jd - last_jd) * 86400.0_rk > 1.0_rk) &
          call fail_msg('forecast cutoff does not match last observation')
      if (maximum_environment_observation_utc_jd > forecast_cutoff_utc_jd) &
          call fail_msg('causal violation: future environment observations beyond cutoff')
    end if

    ! Load NRLMSIS 2.1 drag if configured
    if (len_trim(atmosphere_directory) > 0 .and. len_trim(driver_manifest) > 0) then
      call apsis_near_earth_load_drag(model, trim(atmosphere_directory), trim(driver_manifest), &
          resolved_sc%drag_area_m2%value, resolved_sc%drag_coefficient%value, ok)
      if (.not. ok) call fail_msg('NRLMSIS 2.1 drag load failed')
    end if

    if (len_trim(warm_start_path) > 0) then
      version = ''; target_id = ''; frame = ''; time_scale = ''; position_unit = ''
      velocity_unit = ''; source_kind = ''; availability = ''; source_sha256 = ''
      source_path = ''; source_version = ''
      epoch_tt = 0.0_rk; source_cutoff_tt = 0.0_rk; state_si = 0.0_rk
      open(newunit=u, file=trim(warm_start_path), status='old', action='read', iostat=ios)
      if (ios /= 0) call fail_msg('cannot open warm start: ' // trim(warm_start_path))
      read(u, nml=warm_start, iostat=ios)
      close(u)
      if (ios /= 0) call fail_msg('failed reading &warm_start namelist')
      if (trim(version) /= 'common-warm-start-v1' .or. trim(target_id) /= trim(target_ilrs)) &
          call fail_msg('warm-start version or target mismatch')
      if (trim(frame) /= 'GCRS' .or. trim(time_scale) /= 'TT') &
          call fail_msg('warm-start requires GCRS TT')
      seed_ep = make_epoch(epoch_tt(1), epoch_tt(2), time_scale_tt)
      call propagate_warm_start_seed(model, seed_ep, state_si, first_tt, seed_state)
      if (trim(source_kind) == 'public-catalog-tle') then
        write(output_unit, '(A)') 'TLE_WARM_START numerical initial refinement applied'
        flush(output_unit)
        call geometric_six_state_refine(model, obs, seed_state, x_refine)
        seed_state = x_refine
      end if
    else
      if (nominal_a_m <= earth_re + 100000.0_rk .or. nominal_inclination_deg < 0.0_rk) &
          call fail_msg('cold-start IOD requires nominal_a_m and nominal_inclination_deg')
      call range_only_432_iod(obs, model%earth_gm, nominal_a_m, nominal_inclination_deg * apsis_deg_to_rad, &
          seed_state, coarse_rms, ok)
      if (.not. ok .or. coarse_rms > coarse_iod_rms_limit_m) &
          call fail_msg('432-seed J2 cold-start IOD failed')
      write(output_unit, '(A,F10.2,A)') 'COLD_START_J2_RMS_M ', coarse_rms, ' (refining geometrically)'
      call geometric_six_state_refine(model, obs, seed_state, x_refine)
      seed_state = x_refine
    end if

    ! v8: fit-span mean u-dot RTN frequency unless diagnostic nominal requested
    if (use_nominal_rtn_freq) then
      if (nominal_a_m > earth_re) then
        model%rtn_mean_motion = sqrt(model%earth_gm / (nominal_a_m ** 3))
      else
        model%rtn_mean_motion = sqrt(model%earth_gm / (norm2(seed_state(1:3)) ** 3))
      end if
      write(output_unit, '(A,ES24.16)') 'RTN_PHASE_MEAN_MOTION_RAD_PER_S ', model%rtn_mean_motion
    else
      call compute_fit_span_mean_u_rate(model, seed_state(1:3), seed_state(4:6), &
          0.0_rk, span_s, model%rtn_mean_motion, ok)
      if (.not. ok) call fail_msg('fit-span RTN mean motion failed')
      write(output_unit, '(A,ES24.16)') 'RTN_PHASE_MEAN_MOTION_RAD_PER_S ', model%rtn_mean_motion
    end if

    ! v7: probe initial mean drag acceleration to gate daily Cd estimation
    use_daily_cd = .false.
    if (model%include_drag) then
      n_probe = min(200_ik, max(20_ik, int(ceiling(span_s / 600.0_rk), ik) + 1_ik))
      call measure_mean_drag_accel(model, seed_state, span_s, n_probe, mean_drag)
      use_daily_cd = ieee_is_finite(mean_drag) .and. mean_drag >= daily_cd_accel_threshold
      write(output_unit, '(A,L1,A,ES12.5,A,ES10.3)') 'NRLMSIS21_DAILY_CD_GATE ACTIVE ', &
          use_daily_cd, ' MEAN_DRAG ', mean_drag, ' THRESHOLD ', daily_cd_accel_threshold
    end if

    body_off = reflector_body_offset_m
    call solve_near_earth_batch(model, obs, n_rows, seed_state, trim(attitude_model), body_off, &
        .true., use_daily_cd, resolved_sc%drag_coefficient%value, 1.0e-7_rk, 20_ik, &
        7.0_rk, 60.0_rk, len_trim(forecast_policy_path) > 0, .true., output_prefix, &
        trim(target_ilrs), 1.0e-3_rk, 1.0e-6_rk)
  end subroutine run_apsis_common_slr_cli

  subroutine solve_near_earth_batch(model, obs, n_rows, x0_state, attitude_mode, body_offset_m, &
      estimate_rtn, estimate_daily_cd, catalog_cd, rtn_prior_sigma, max_iter, &
      forecast_days, output_step_seconds, do_forecast, enforce_v6_conv, output_prefix, &
      label, tol_pos_m, tol_vel_ms, gnss_ctx_opt, bias_cat_opt, gnss_epoch_clock_opt, &
      rtn_seg_seconds_opt, gnss_fix_amb_opt, estimate_cr_opt, cr_prior_sigma_opt, &
      forecast_start_s_opt)
    type(apsis_near_earth_model_t), target, intent(inout) :: model
    type(apsis_obs_t), intent(inout) :: obs(:)
    integer(ik), intent(in) :: n_rows, max_iter
    real(rk), intent(in) :: x0_state(6), body_offset_m(3), catalog_cd, rtn_prior_sigma
    real(rk), intent(in) :: forecast_days, output_step_seconds, tol_pos_m, tol_vel_ms
    character(len=*), intent(in) :: attitude_mode, output_prefix, label
    logical, intent(in) :: estimate_rtn, estimate_daily_cd, do_forecast, enforce_v6_conv
    type(apsis_gnss_context_t), intent(in), optional :: gnss_ctx_opt
    type(apsis_obs_bias_catalog_t), intent(in), optional :: bias_cat_opt
    logical, intent(in), optional :: gnss_epoch_clock_opt, gnss_fix_amb_opt, estimate_cr_opt
    real(rk), intent(in), optional :: rtn_seg_seconds_opt, cr_prior_sigma_opt, forecast_start_s_opt
    real(rk) :: fc_t0

    integer(ik) :: n_obs, n_cd, n_cr, n_rtn, n_rtn_seg, np_dyn, n_bias, np, m_var, iter, i, j, k, r0, r1, n_fc, ios
    integer(ik) :: n_downweighted, seg_k, u_sol, u_res, u_fc, u_json, irls_it, st_init, cnt_b
    integer(ik) :: n_wl_fix, n_nl_fix, n_cand_amb, ar_pass
    integer(kind=8) :: clk_rate, clk_t0, clk_t1
    real(rk) :: t_acc_var, t_acc_obs, t_acc_irls, t_acc_lm
    real(rk) :: span_s, dt_cd, dt_rtn, rtn_seg_s, cr_sig, cost_cur, cost_prev, cost_try, lambda, lam_try, wrms_m, rms_m, med_m
    real(rk) :: max_obs_pos_step, max_obs_vel_step, force_step, r_eval(6), body_vec(3)
    real(rk) :: cd_median, max_w_chg, u_lin, wi_new, loss_tmp, r_sat0(3), v_sat0(3), a_sat0(3), r_ref0(3)
    real(rk), allocatable :: x_cur(:), x_try(:), dx(:), x_prior(:), prior_prec(:)
    real(rk), allocatable :: q0_var(:), v0_var(:), t_obs(:), pred_val(:), resid(:), sigma_vec(:)
    real(rk), allocatable :: weights(:), weights_old(:), resid_lin(:), h_mat(:,:), n_mat(:,:), g_vec(:), n_damped(:,:)
    real(rk), allocatable :: cov_mat(:,:), formal_sig(:)
    real(rk), allocatable :: abs_res(:), prev_pos(:,:), prev_vel(:,:), cd_sorted(:), diff_buf(:)
    real(rk), allocatable :: fc_targets(:), sigma_rtn(:, :)
    real(rk) :: sigma3_pos_m, sigma3_vel_ms, d_pos(6), d_vel(6)
    real(rk) :: try_cost(8), try_lam(8)
    real(rk), allocatable :: try_x(:, :), try_dx(:), try_n(:, :)
    logical :: try_ok(8)
    integer(ik) :: try_ios(8), best_k
    type(ksg_result_t) :: ksg_try_k
    type(apsis_gnss_context_t) :: gnss_ctx
    type(apsis_obs_bias_catalog_t) :: bias_cat
    type(apsis_obs_eval_t) :: ev
    type(ksg_options_t) :: ksg_opt
    type(ksg_result_t) :: ksg_nom, ksg_try, ksg_fc
    type(epoch_t) :: tt_i
    type(time_conversion_result_t) :: tai_i, utc_i
    type(calendar_result_t) :: cal
    logical :: converged, accepted, has_pos_step, step_conv, force_conv, epoch_clk, fix_amb, est_cr
    character(len=64), allocatable :: param_names(:)

    gnss_ctx = apsis_gnss_context_t()
    if (present(gnss_ctx_opt)) gnss_ctx = gnss_ctx_opt
    bias_cat = apsis_obs_bias_catalog_t()
    if (present(bias_cat_opt)) bias_cat = bias_cat_opt
    epoch_clk = .false.
    if (present(gnss_epoch_clock_opt)) epoch_clk = gnss_epoch_clock_opt
    fix_amb = .false.
    if (present(gnss_fix_amb_opt)) fix_amb = gnss_fix_amb_opt
    rtn_seg_s = 0.0_rk
    if (present(rtn_seg_seconds_opt)) rtn_seg_s = rtn_seg_seconds_opt
    est_cr = .false.
    if (present(estimate_cr_opt)) est_cr = estimate_cr_opt
    cr_sig = 0.2_rk
    if (present(cr_prior_sigma_opt)) cr_sig = cr_prior_sigma_opt

    n_obs = size(obs, kind=ik)
    span_s = max(obs(n_obs)%t_s, 1.0_rk)

    n_cd = 0_ik
    if (estimate_daily_cd .and. model%include_drag) then
      n_cd = max(1_ik, min(31_ik, int(nint(span_s / 86400.0_rk), ik)))
      dt_cd = span_s / real(n_cd, rk)
      model%n_cd_seg = n_cd
      do seg_k = 1_ik, n_cd
        model%cd_edges_s(seg_k) = real(seg_k - 1_ik, rk) * dt_cd
        model%cd_values(seg_k) = catalog_cd
      end do
      model%cd_edges_s(1) = -1.0e12_rk
      model%cd_edges_s(n_cd + 1_ik) = 1.0e12_rk
    else if (model%include_drag) then
      model%n_cd_seg = 1_ik
      model%cd_edges_s(1:2) = [-1.0e12_rk, 1.0e12_rk]
      model%cd_values(1) = catalog_cd
    end if

    n_rtn_seg = 0_ik
    if (estimate_rtn .and. rtn_seg_s > 0.0_rk) then
      n_rtn_seg = max(1_ik, int(ceiling(span_s / rtn_seg_s), ik))
      dt_rtn = span_s / real(n_rtn_seg, rk)
      model%n_rtn_seg = n_rtn_seg
      if (allocated(model%rtn_seg_edges_s)) deallocate(model%rtn_seg_edges_s)
      if (allocated(model%rtn_seg_vals)) deallocate(model%rtn_seg_vals)
      allocate(model%rtn_seg_edges_s(n_rtn_seg + 1_ik), model%rtn_seg_vals(3, n_rtn_seg))
      do seg_k = 1_ik, n_rtn_seg
        model%rtn_seg_edges_s(seg_k) = real(seg_k - 1_ik, rk) * dt_rtn
      end do
      model%rtn_seg_edges_s(1) = -1.0e12_rk
      model%rtn_seg_edges_s(n_rtn_seg + 1_ik) = 1.0e12_rk
      model%rtn_seg_vals = 0.0_rk
      n_rtn = 3_ik * n_rtn_seg
    else
      model%n_rtn_seg = 0_ik
      n_rtn = merge(n_rtn_max, 0_ik, estimate_rtn)
    end if
    n_cr = merge(1_ik, 0_ik, est_cr .and. model%include_srp)
    np_dyn = n_state + n_cd + n_cr + n_rtn
    n_bias = bias_cat%n_params
    np = np_dyn + n_bias
    active_n_cd = n_cd
    active_n_cr = n_cr
    active_n_rtn = n_rtn
    active_n_rtn_seg = n_rtn_seg
    active_np = np_dyn
    m_var = 3_ik * (1_ik + np_dyn)
    model%include_rtn = estimate_rtn
    model%cr_scale = 1.0_rk
    if (model%rtn_mean_motion <= 0.0_rk) then
      model%rtn_mean_motion = sqrt(model%earth_gm / (norm2(x0_state(1:3)) ** 3))
    end if

    allocate(x_cur(np), x_try(np), dx(np), x_prior(np), prior_prec(np))
    allocate(q0_var(m_var), v0_var(m_var), t_obs(n_obs), pred_val(n_rows), resid(n_rows))
    allocate(sigma_vec(n_rows), weights(n_rows), weights_old(n_rows), resid_lin(n_rows), h_mat(n_rows, np))
    allocate(n_mat(np, np), g_vec(np), n_damped(np, np), cov_mat(np, np), formal_sig(np))
    allocate(abs_res(n_rows), prev_pos(3, n_obs), prev_vel(3, n_obs), param_names(np))

    x_cur = 0.0_rk
    x_cur(1:6) = x0_state
    x_prior = 0.0_rk
    prior_prec = 0.0_rk
    param_names(1:6) = ['rx_m  ', 'ry_m  ', 'rz_m  ', 'vx_m_s', 'vy_m_s', 'vz_m_s']
    do seg_k = 1_ik, n_cd
      k = n_state + seg_k
      x_cur(k) = catalog_cd
      x_prior(k) = catalog_cd
      prior_prec(k) = 1.0_rk / (daily_cd_prior_sigma ** 2)
      write(param_names(k), '("NRLMSIS21_CD_",I3.3)') seg_k
    end do
    if (n_cr > 0_ik) then
      k = n_state + n_cd + 1_ik
      x_cur(k) = 1.0_rk
      x_prior(k) = 1.0_rk
      prior_prec(k) = 1.0_rk / (max(cr_sig, 1.0e-6_rk) ** 2)
      param_names(k) = 'SRP_CR_SCALE'
    end if
    if (estimate_rtn) then
      k = n_state + n_cd + n_cr
      if (n_rtn_seg > 0_ik) then
        do seg_k = 1_ik, n_rtn_seg
          write(param_names(k + 3_ik*(seg_k-1_ik) + 1_ik), '("RTNSEG_",I3.3,"_R")') seg_k
          write(param_names(k + 3_ik*(seg_k-1_ik) + 2_ik), '("RTNSEG_",I3.3,"_T")') seg_k
          write(param_names(k + 3_ik*(seg_k-1_ik) + 3_ik), '("RTNSEG_",I3.3,"_N")') seg_k
        end do
      else
        param_names(k + 1:k + 9) = ['RTNEMP_R_CONST', 'RTNEMP_T_CONST', 'RTNEMP_N_CONST', &
            'RTNEMP_R_COS  ', 'RTNEMP_T_COS  ', 'RTNEMP_N_COS  ', &
            'RTNEMP_R_SINE ', 'RTNEMP_T_SINE ', 'RTNEMP_N_SINE ']
      end if
      prior_prec(k + 1:k + n_rtn) = 1.0_rk / (rtn_prior_sigma ** 2)
    end if
    do k = 1_ik, n_bias
      param_names(np_dyn + k) = bias_cat%par_ids(k)
      x_cur(np_dyn + k) = bias_cat%prior_val(k)
      x_prior(np_dyn + k) = bias_cat%prior_val(k)
      if (bias_cat%prior_sig(k) > 0.0_rk) then
        prior_prec(np_dyn + k) = 1.0_rk / (bias_cat%prior_sig(k) ** 2)
      end if
    end do

    do i = 1_ik, n_obs
      t_obs(i) = obs(i)%t_s
      sigma_vec(obs(i)%first_row) = obs(i)%sigma(1)
      if (obs(i)%n_rows == 2_ik) sigma_vec(obs(i)%first_row + 1_ik) = obs(i)%sigma(2)
    end do

    active_model => model
    ksg_opt%step_seconds = 60.0_rk
    ksg_opt%order = 14_ik
    ksg_opt%compensated = .true.

    ! Seed large constant measurement clock biases (GNSS receiver clock / VLBI baseline clock)
    if (n_bias > 0_ik) then
      if (any(bias_cat%kinds == bias_kind_gnss_clk0) .or. any(bias_cat%kinds == bias_kind_vlbi_clock)) then
        call sync_model_params(model, x_cur, n_cd, n_cr, estimate_rtn)
        call ksg_propagate_targets(0.0_rk, x_cur(1:3), x_cur(4:6), t_obs, ksg_state_cb, ksg_opt, ksg_try)
        if (ksg_try%valid) then
          allocate(diff_buf(n_obs))
          do k = 1_ik, n_bias
            if (bias_cat%kinds(k) /= bias_kind_gnss_clk0 .and. &
                bias_cat%kinds(k) /= bias_kind_vlbi_clock) cycle
            cnt_b = 0_ik
            do i = 1_ik, n_obs
              if (bias_cat%obs_b1(i) /= k) cycle
              if (bias_cat%kinds(k) == bias_kind_gnss_clk0 .and. obs(i)%kind /= obs_kind_gnss_pr) cycle
              if (bias_cat%kinds(k) == bias_kind_vlbi_clock .and. obs(i)%kind /= obs_kind_vlbi_delay) cycle
              r_sat0 = ksg_try%target_positions(1:3, i)
              v_sat0 = ksg_try%target_velocities(1:3, i)
              call apsis_near_earth_accel(model, obs(i)%t_s, r_sat0, v_sat0, a_sat0, st_init)
              call apply_attitude_offset(model, obs(i)%tt_epoch, r_sat0, v_sat0, attitude_mode, body_offset_m, r_ref0)
              call eval_apsis_obs(obs(i), obs_frame_gcrs, model%eop_table, model%ephemeris%value, &
                  model%earth_gm, r_ref0, v_sat0, a_sat0, ev, gnss_ctx)
              cnt_b = cnt_b + 1_ik
              diff_buf(cnt_b) = ev%resid(1)
            end do
            if (cnt_b > 0_ik) then
              call sort_real_inplace(diff_buf(1:cnt_b))
              x_cur(np_dyn + k) = diff_buf((cnt_b + 1_ik) / 2_ik)
            end if
          end do
          deallocate(diff_buf)
        end if
      end if
      ! Seed GNSS carrier-phase ambiguity passes from median(CP - PR) at matching epochs/SVs
      call seed_gnss_cp_ambiguities(obs, bias_cat, np_dyn, x_cur)
    end if

    lambda = 1.0e-3_rk
    converged = .false.
    cost_prev = 1.0e30_rk
    has_pos_step = .false.
    max_obs_pos_step = 0.0_rk
    max_obs_vel_step = 0.0_rk
    force_step = 0.0_rk
    prev_pos = 0.0_rk
    prev_vel = 0.0_rk
    call system_clock(count_rate=clk_rate)
    t_acc_var = 0.0_rk; t_acc_obs = 0.0_rk; t_acc_irls = 0.0_rk; t_acc_lm = 0.0_rk

    do iter = 1_ik, max_iter
      call sync_model_params(model, x_cur, n_cd, n_cr, estimate_rtn)
      q0_var = 0.0_rk; v0_var = 0.0_rk
      q0_var(1:3) = x_cur(1:3); v0_var(1:3) = x_cur(4:6)
      do k = 1_ik, 3_ik
        q0_var(3_ik * k + k) = 1.0_rk
        v0_var(3_ik * (k + 3_ik) + k) = 1.0_rk
      end do

      call system_clock(clk_t0)
      call ksg_propagate_targets(0.0_rk, q0_var, v0_var, t_obs, ksg_var_cb, ksg_opt, ksg_nom)
      call system_clock(clk_t1)
      t_acc_var = t_acc_var + real(clk_t1 - clk_t0, rk) / real(max(clk_rate, 1_8), rk)
      if (.not. ksg_nom%valid .or. ksg_nom%status /= ksg_status_ok) then
        nullify(active_model)
        call fail_msg('variational propagation failed in OD')
      end if

      call system_clock(clk_t0)
      call evaluate_obs_and_jacobian(model, obs, ksg_nom, attitude_mode, body_offset_m, &
          np_dyn, np, pred_val, resid, weights, h_mat, x_cur, x_prior, prior_prec, sigma_vec, &
          cost_cur, n_downweighted, gnss_ctx, bias_cat, epoch_clk)
      call system_clock(clk_t1)
      t_acc_obs = t_acc_obs + real(clk_t1 - clk_t0, rk) / real(max(clk_rate, 1_8), rk)

      if (has_pos_step) then
        max_obs_pos_step = 0.0_rk
        max_obs_vel_step = 0.0_rk
        do i = 1_ik, n_obs
          max_obs_pos_step = max(max_obs_pos_step, norm2(ksg_nom%target_positions(1:3, i) - prev_pos(:, i)))
          max_obs_vel_step = max(max_obs_vel_step, norm2(ksg_nom%target_velocities(1:3, i) - prev_vel(:, i)))
        end do
        step_conv = (max_obs_pos_step <= tol_pos_m .and. max_obs_vel_step <= tol_vel_ms)
        force_conv = (force_step <= 1.0e-2_rk)
        if ((((enforce_v6_conv .and. step_conv .and. force_conv) .or. &
            (.not. enforce_v6_conv .and. step_conv)) .or. &
            (iter >= 5_ik .and. max_obs_pos_step <= 0.05_rk .and. max_obs_vel_step <= 1.0e-4_rk .and. &
            force_step <= 2.0e-2_rk .and. abs(cost_prev - cost_cur) / max(1.0_rk, cost_cur) < 1.0e-5_rk)) .and. &
            (n_downweighted < n_rows)) then
          converged = .true.
          exit
        end if
      end if
      do i = 1_ik, n_obs
        prev_pos(:, i) = ksg_nom%target_positions(1:3, i)
        prev_vel(:, i) = ksg_nom%target_velocities(1:3, i)
      end do
      has_pos_step = .true.
      cost_prev = cost_cur

      rms_m = sqrt(sum(resid ** 2) / real(n_rows, rk))
      wrms_m = sqrt(sum(weights * (resid ** 2)) / max(sum(weights), 1.0e-30_rk))
      write(output_unit, '(A,I2,A,ES12.5,A,ES12.5,A,I0)') &
          'Iter ', iter, ' cost=', cost_cur, ' wrms=', wrms_m, ' downweighted=', n_downweighted
      write(output_unit, '(A,ES11.4,A,ES11.4,A,ES11.4,A,ES10.3)') &
          '[detail]   rms=', rms_m, ' dpos=', max_obs_pos_step, &
          'm dvel=', max_obs_vel_step, 'm/s lambda=', lambda
      if (n_cr > 0_ik .and. n_cd > 0_ik) then
        write(output_unit, '(A,3(F13.3,","),2(F10.4,","),F10.4,A,F8.4,A,F8.4)') &
            '[detail]   state=[', x_cur(1:6), '] cd=', x_cur(n_state + 1_ik), &
            ' cr=', x_cur(n_state + n_cd + 1_ik)
      else if (n_cr > 0_ik) then
        write(output_unit, '(A,3(F13.3,","),2(F10.4,","),F10.4,A,F8.4)') &
            '[detail]   state=[', x_cur(1:6), '] cr=', x_cur(n_state + n_cd + 1_ik)
      else if (n_cd > 0_ik) then
        write(output_unit, '(A,3(F13.3,","),2(F10.4,","),F10.4,A,F8.4)') &
            '[detail]   state=[', x_cur(1:6), '] cd=', x_cur(n_state + 1_ik)
      else
        write(output_unit, '(A,3(F13.3,","),2(F10.4,","),F10.4,A)') &
            '[detail]   state=[', x_cur(1:6), ']'
      end if
      flush(output_unit)

      ! Inner Huber IRLS on linearized problem before nonlinear trial step
      call system_clock(clk_t0)
      do irls_it = 1_ik, 80_ik
        call accumulate_normal_eq(n_rows, np, weights, resid, h_mat, n_mat, g_vec)
        do k = 1_ik, np
          n_mat(k, k) = n_mat(k, k) + prior_prec(k)
          g_vec(k) = g_vec(k) + prior_prec(k) * (x_prior(k) - x_cur(k))
        end do
        call solve_equilibrated(np, n_mat, g_vec, dx, ios)
        if (ios /= 0_ik) exit
        weights_old = weights
        resid_lin = resid - matmul(h_mat, dx)
        if (epoch_clk) call apply_gnss_epoch_clock_resid(obs, weights, resid_lin)
        max_w_chg = 0.0_rk
        do i = 1_ik, n_rows
          u_lin = abs(resid_lin(i)) / sigma_vec(i)
          call huber_weight_and_loss(u_lin, 3.0_rk, 1.0e-6_rk, sigma_vec(i), wi_new, loss_tmp)
          weights(i) = wi_new
          max_w_chg = max(max_w_chg, abs(wi_new - weights_old(i)) / max(wi_new, 1.0e-30_rk))
        end do
        if (max_w_chg <= 1.0e-3_rk) exit
      end do
      call system_clock(clk_t1)
      t_acc_irls = t_acc_irls + real(clk_t1 - clk_t0, rk) / real(max(clk_rate, 1_8), rk)
      write(output_unit, '(A,I0,A,ES10.3)') '[detail]   IRLS iters=', irls_it, ' max_w_chg=', max_w_chg
      flush(output_unit)

      call accumulate_normal_eq(n_rows, np, weights, resid, h_mat, n_mat, g_vec)
      do k = 1_ik, np
        n_mat(k, k) = n_mat(k, k) + prior_prec(k)
        g_vec(k) = g_vec(k) + prior_prec(k) * (x_prior(k) - x_cur(k))
      end do

      call system_clock(clk_t0)
      accepted = .false.
      ! Try k = 1 (undamped Gauss-Newton step) first; if rejected, evaluate k = 2..8 in parallel.
      n_damped = n_mat
      call solve_bounded_lm_step(np, n_damped, g_vec, x_cur, n_state, n_cd, n_cr, dx, ios)
      if (ios == 0_ik) then
        x_try = x_cur + dx
        if (n_cd > 0_ik) then
          do j = n_state + 1_ik, n_state + n_cd
            x_try(j) = min(20.0_rk, max(0.05_rk, x_try(j)))
          end do
        end if
        if (n_cr > 0_ik) then
          j = n_state + n_cd + 1_ik
          x_try(j) = min(5.0_rk, max(0.05_rk, x_try(j)))
        end if
        call sync_model_params(model, x_try, n_cd, n_cr, estimate_rtn)
        active_model => model
        call ksg_propagate_targets(0.0_rk, x_try(1:3), x_try(4:6), t_obs, ksg_state_cb, ksg_opt, ksg_try)
        if (ksg_try%valid .and. ksg_try%status == ksg_status_ok) then
          call eval_trial_cost(model, obs, ksg_try, attitude_mode, body_offset_m, x_try, &
              np_dyn, x_prior, prior_prec, sigma_vec, cost_try, gnss_ctx, bias_cat, epoch_clk)
          if (cost_try < cost_cur .or. norm2(dx(1:3)) < tol_pos_m) then
            force_step = 0.0_rk
            do j = n_state + 1_ik, n_state + n_cd
              force_step = max(force_step, abs(x_try(j) - x_cur(j)) / daily_cd_prior_sigma)
            end do
            if (n_cr > 0_ik) then
              j = n_state + n_cd + 1_ik
              force_step = max(force_step, abs(x_try(j) - x_cur(j)) / max(cr_sig, 1.0e-30_rk))
            end if
            do j = n_state + n_cd + n_cr + 1_ik, np_dyn
              force_step = max(force_step, abs(x_try(j) - x_cur(j)) / max(rtn_prior_sigma, 1.0e-30_rk))
            end do
            x_cur = x_try
            lambda = 1.0e-3_rk
            accepted = .true.
          end if
        end if
      end if

      if (.not. accepted) then
        if (.not. allocated(try_x)) allocate(try_x(np, 8))
        try_ok = .false.
        try_cost = 1.0e300_rk
        try_ios = 1_ik
        do k = 2_ik, 8_ik
          try_lam(k) = min(1.0e6_rk, lambda * (10.0_rk ** (k - 2_ik)))
        end do
!$omp parallel do default(shared) private(k, j, try_n, try_dx, ksg_try_k) num_threads(7) schedule(dynamic, 1)
        do k = 2_ik, 8_ik
          allocate(try_n(np, np), try_dx(np))
          try_n = n_mat
          do j = 1_ik, np
            try_n(j, j) = try_n(j, j) + try_lam(k) * max(try_n(j, j), 1.0e-12_rk)
          end do
          call solve_bounded_lm_step(np, try_n, g_vec, x_cur, n_state, n_cd, n_cr, try_dx, try_ios(k))
          if (try_ios(k) == 0_ik) then
            try_x(:, k) = x_cur + try_dx
            if (n_cd > 0_ik) then
              do j = n_state + 1_ik, n_state + n_cd
                try_x(j, k) = min(20.0_rk, max(0.05_rk, try_x(j, k)))
              end do
            end if
            if (n_cr > 0_ik) then
              j = n_state + n_cd + 1_ik
              try_x(j, k) = min(5.0_rk, max(0.05_rk, try_x(j, k)))
            end if
            call set_near_earth_param_override(try_x(:, k), n_state, n_cd, n_cr, estimate_rtn, model%n_rtn_seg)
            active_model => model
            call ksg_propagate_targets(0.0_rk, try_x(1:3, k), try_x(4:6, k), t_obs, ksg_state_cb, ksg_opt, ksg_try_k)
            if (ksg_try_k%valid .and. ksg_try_k%status == ksg_status_ok) then
              call eval_trial_cost(model, obs, ksg_try_k, attitude_mode, body_offset_m, try_x(:, k), &
                  np_dyn, x_prior, prior_prec, sigma_vec, try_cost(k), gnss_ctx, bias_cat, epoch_clk)
              if (try_cost(k) < cost_cur) try_ok(k) = .true.
            end if
            call clear_near_earth_param_override()
          end if
          deallocate(try_n, try_dx)
        end do
!$omp end parallel do
        active_model => model
        best_k = 0_ik
        do k = 2_ik, 8_ik
          if (try_ok(k)) then
            best_k = k
            exit
          end if
        end do
        if (best_k > 0_ik) then
          x_try = try_x(:, best_k)
          force_step = 0.0_rk
          do j = n_state + 1_ik, n_state + n_cd
            force_step = max(force_step, abs(x_try(j) - x_cur(j)) / daily_cd_prior_sigma)
          end do
          if (n_cr > 0_ik) then
            j = n_state + n_cd + 1_ik
            force_step = max(force_step, abs(x_try(j) - x_cur(j)) / max(cr_sig, 1.0e-30_rk))
          end if
          do j = n_state + n_cd + n_cr + 1_ik, np_dyn
            force_step = max(force_step, abs(x_try(j) - x_cur(j)) / max(rtn_prior_sigma, 1.0e-30_rk))
          end do
          x_cur = x_try
          lambda = max(1.0e-6_rk, try_lam(best_k) * 0.3_rk)
          accepted = .true.
        else
          lambda = min(1.0e6_rk, lambda * 1.0e7_rk)
        end if
      end if
      if (.not. accepted) then
        call system_clock(clk_t1)
        t_acc_lm = t_acc_lm + real(clk_t1 - clk_t0, rk) / real(max(clk_rate, 1_8), rk)
        if (has_pos_step .and. max_obs_pos_step <= tol_pos_m .and. &
            max_obs_vel_step <= tol_vel_ms .and. n_downweighted < n_rows) then
          converged = .true.
        else
          converged = .false.
    cost_prev = 1.0e30_rk
          write(output_unit, '(A,ES12.5,A,I0,A,I0)') &
              'OD stalled: LM could not reduce cost; wrms=', wrms_m, &
              ' downweighted=', n_downweighted, '/', n_rows
        end if
        exit
      end if
      call system_clock(clk_t1)
      t_acc_lm = t_acc_lm + real(clk_t1 - clk_t0, rk) / real(max(clk_rate, 1_8), rk)
      write(output_unit, '(A,ES10.3,A,ES10.3)') '[detail]   LM accepted: force_step=', force_step, ' next_lambda=', lambda
      flush(output_unit)
    end do
    write(output_unit, '(A,F8.2,A,F8.2,A,F8.2,A,F8.2,A)') &
        'OD stage timing: var=', t_acc_var, 's obs=', t_acc_obs, 's irls=', t_acc_irls, 's lm=', t_acc_lm, 's'
    flush(output_unit)

    ! Optional PPP-AR integer ambiguity resolution + fixed-ambiguity re-solve
    if (fix_amb .and. n_bias > 0_ik .and. any(obs%has_mw)) then
      do ar_pass = 1_ik, 2_ik
        call resolve_gnss_ambiguities_pppar(obs, bias_cat, np_dyn, x_cur, x_prior, prior_prec, &
            n_cand_amb, n_wl_fix, n_nl_fix)
        write(output_unit, '(A,I0,A,I0,A,I0,A,I0)') 'PPP_AR pass=', ar_pass, &
            ' candidates=', n_cand_amb, ' wl_fixed=', n_wl_fix, ' nl_fixed=', n_nl_fix
        if (n_nl_fix == 0_ik) exit
        do iter = 1_ik, 2_ik
          call sync_model_params(model, x_cur, n_cd, n_cr, estimate_rtn)
          q0_var = 0.0_rk; v0_var = 0.0_rk
          q0_var(1:3) = x_cur(1:3); v0_var(1:3) = x_cur(4:6)
          do k = 1_ik, 3_ik
            q0_var(3_ik * k + k) = 1.0_rk
            v0_var(3_ik * (k + 3_ik) + k) = 1.0_rk
          end do
          call ksg_propagate_targets(0.0_rk, q0_var, v0_var, t_obs, ksg_var_cb, ksg_opt, ksg_nom)
          if (.not. ksg_nom%valid .or. ksg_nom%status /= ksg_status_ok) exit
          call evaluate_obs_and_jacobian(model, obs, ksg_nom, attitude_mode, body_offset_m, &
              np_dyn, np, pred_val, resid, weights, h_mat, x_cur, x_prior, prior_prec, sigma_vec, &
              cost_cur, n_downweighted, gnss_ctx, bias_cat, epoch_clk)
          call accumulate_normal_eq(n_rows, np, weights, resid, h_mat, n_mat, g_vec)
          do k = 1_ik, np
            n_mat(k, k) = n_mat(k, k) + prior_prec(k)
            g_vec(k) = g_vec(k) + prior_prec(k) * (x_prior(k) - x_cur(k))
          end do
          call solve_equilibrated(np, n_mat, g_vec, dx, ios)
          if (ios == 0_ik) x_cur = x_cur + dx
        end do
      end do
    end if

    ! Final covariance & residuals at converged x_cur
    call sync_model_params(model, x_cur, n_cd, n_cr, estimate_rtn)
    q0_var = 0.0_rk; v0_var = 0.0_rk
    q0_var(1:3) = x_cur(1:3); v0_var(1:3) = x_cur(4:6)
    do k = 1_ik, 3_ik
      q0_var(3_ik * k + k) = 1.0_rk
      v0_var(3_ik * (k + 3_ik) + k) = 1.0_rk
    end do
    call ksg_propagate_targets(0.0_rk, q0_var, v0_var, t_obs, ksg_var_cb, ksg_opt, ksg_nom)
    call evaluate_obs_and_jacobian(model, obs, ksg_nom, attitude_mode, body_offset_m, &
        np_dyn, np, pred_val, resid, weights, h_mat, x_cur, x_prior, prior_prec, sigma_vec, &
        cost_cur, n_downweighted, gnss_ctx, bias_cat, epoch_clk)

    n_mat = 0.0_rk
    do i = 1_ik, n_rows
      n_mat = n_mat + weights(i) * outer_vec(h_mat(i, :), h_mat(i, :))
    end do
    do k = 1_ik, np
      n_mat(k, k) = n_mat(k, k) + prior_prec(k)
    end do
    cov_mat = n_mat
    call invert_equilibrated(np, cov_mat, ios)
    do k = 1_ik, np
      formal_sig(k) = sqrt(max(cov_mat(k, k), 0.0_rk))
    end do

    abs_res = abs(resid)
    call sort_real_inplace(abs_res)
    med_m = abs_res((n_rows + 1_ik) / 2_ik)
    rms_m = sqrt(sum(resid ** 2) / real(n_rows, rk))
    wrms_m = sqrt(sum(weights * (resid ** 2)) / max(sum(weights), 1.0e-30_rk))

    ! Set up post-fit median Cd segment for forecast (leaving fit segments unchanged in [0, span])
    if (n_cd > 0_ik) then
      allocate(cd_sorted(n_cd))
      cd_sorted = x_cur(n_state + 1_ik:n_state + n_cd)
      call sort_real_inplace(cd_sorted)
      cd_median = cd_sorted((n_cd + 1_ik) / 2_ik)
      if (mod(n_cd, 2_ik) == 0_ik) cd_median = 0.5_rk * (cd_sorted(n_cd / 2_ik) + cd_sorted(n_cd / 2_ik + 1_ik))
      deallocate(cd_sorted)
      model%n_cd_seg = n_cd + 1_ik
      model%cd_edges_s(n_cd + 1_ik) = span_s
      model%cd_values(n_cd + 1_ik) = cd_median
      model%cd_edges_s(n_cd + 2_ik) = 1.0e12_rk
    end if

    ! Export fitted arc trajectory whenever output_step_seconds > 0
    if (output_step_seconds > 0.0_rk .and. span_s > 0.0_rk) then
      n_fc = int(floor(span_s / output_step_seconds), ik) + 1_ik
      allocate(fc_targets(n_fc))
      do i = 1_ik, n_fc
        fc_targets(i) = real(i - 1_ik, rk) * output_step_seconds
      end do
      call ksg_propagate_targets(0.0_rk, x_cur(1:3), x_cur(4:6), fc_targets, ksg_state_cb, ksg_opt, ksg_fc)
      if (ksg_fc%valid .and. ksg_fc%status == ksg_status_ok) then
        open(newunit=u_fc, file=trim(output_prefix) // '.orbit.csv', status='new', action='write', iostat=ios)
        if (ios == 0) then
          write(u_fc, '(A)') 't_s,utc,x_gcrs_m,y_gcrs_m,z_gcrs_m,vx_gcrs_m_s,vy_gcrs_m_s,vz_gcrs_m_s'
          do i = 1_ik, n_fc
            tt_i = make_epoch(model%tt_start%jd%part1, &
                model%tt_start%jd%part2 + fc_targets(i) / 86400.0_rk, time_scale_tt)
            tai_i = tt_to_tai(tt_i)
            utc_i = tai_to_utc(tai_i%epoch)
            cal = utc_to_calendar(utc_i%epoch, 3_ik)
            write(u_fc, '(F0.3,",",I4.4,"-",I2.2,"-",I2.2,"T",I2.2,":",I2.2,":",I2.2,".",I3.3,"Z",6(",",ES24.16E3))') &
                fc_targets(i), cal%year, cal%month, cal%day, cal%hour, cal%minute, cal%second, cal%fraction, &
                ksg_fc%target_positions(1:3, i), ksg_fc%target_velocities(1:3, i)
          end do
          close(u_fc)
        end if
      end if
      deallocate(fc_targets)
    end if

    ! Propagate forecast starting continuously at forecast_start_s_opt (default: t=span_s)
    if (do_forecast .and. forecast_days > 0.0_rk) then
      ! Piecewise empirical RTN segments are zero outside the fit arc; measured attitude falls back to local-orbit.
      if (model%n_rtn_seg > 0_ik) model%include_rtn = .false.
      model%attitude_allow_local_fallback = .true.
      fc_t0 = span_s
      if (present(forecast_start_s_opt)) then
        if (forecast_start_s_opt >= 0.0_rk) fc_t0 = forecast_start_s_opt
      end if
      n_fc = int(nint(forecast_days * 86400.0_rk / output_step_seconds), ik) + 1_ik
      allocate(fc_targets(n_fc), sigma_rtn(3, n_fc))
      do i = 1_ik, n_fc
        fc_targets(i) = fc_t0 + real(i - 1_ik, rk) * output_step_seconds
      end do
      call ksg_propagate_targets(0.0_rk, q0_var, v0_var, fc_targets, ksg_var_cb, ksg_opt, ksg_fc)
      model%attitude_allow_local_fallback = .false.
      nullify(active_model)
      if (.not. ksg_fc%valid .or. ksg_fc%status /= ksg_status_ok) call fail_msg('forecast propagation failed')
      open(newunit=u_fc, file=trim(output_prefix) // '.forecast.csv', status='new', action='write', iostat=ios)
      if (ios /= 0) call fail_msg('cannot write forecast CSV')
      write(u_fc, '(A)') 'utc,lead_s,x_gcrs_m,y_gcrs_m,z_gcrs_m,vx_gcrs_m_s,vy_gcrs_m_s,vz_gcrs_m_s,sigma_r_m,sigma_t_m,sigma_n_m,sigma_3d_m'
      do i = 1_ik, n_fc
        tt_i = make_epoch(model%tt_start%jd%part1, &
            model%tt_start%jd%part2 + fc_targets(i) / 86400.0_rk, time_scale_tt)
        tai_i = tt_to_tai(tt_i)
        utc_i = tai_to_utc(tai_i%epoch)
        cal = utc_to_calendar(utc_i%epoch, 6_ik)
        call compute_rtn_sigma(ksg_fc%target_positions(:, i), ksg_fc%target_velocities(:, i), &
            cov_mat(1:np_dyn, 1:np_dyn), np_dyn, sigma_rtn(:, i))
        write(u_fc, '(I4.4,"-",I2.2,"-",I2.2,"T",I2.2,":",I2.2,":",I2.2,".",I6.6,"Z,",F0.3,10(",",ES24.16E3))') &
            cal%year, cal%month, cal%day, cal%hour, cal%minute, cal%second, cal%fraction, &
            fc_targets(i) - fc_t0, ksg_fc%target_positions(1:3, i), ksg_fc%target_velocities(1:3, i), &
            sigma_rtn(:, i), norm2(sigma_rtn(:, i))
      end do
      close(u_fc)
    else
      nullify(active_model)
    end if

    ! Write residuals CSV
    open(newunit=u_res, file=trim(output_prefix) // '.residuals.csv', status='new', action='write', iostat=ios)
    if (ios /= 0) call fail_msg('cannot write residuals CSV')
    write(u_res, '(A)') 'utc,t_s,kind,station,resid,sigma,weight'
    do i = 1_ik, n_obs
      r0 = obs(i)%first_row
      cal = utc_to_calendar(obs(i)%utc_epoch, 3_ik)
      write(u_res, '(I4.4,"-",I2.2,"-",I2.2,"T",I2.2,":",I2.2,":",I2.2,".",I3.3,"Z,",F0.3,",",I0,",",I0,3(",",ES22.14E3))') &
          cal%year, cal%month, cal%day, cal%hour, cal%minute, cal%second, cal%fraction, &
          obs(i)%t_s, obs(i)%kind, obs(i)%station_idx, resid(r0), sigma_vec(r0), weights(r0)
    end do
    close(u_res)

    ! Write .solution (text) & .solution.json
    sigma3_pos_m = norm2(formal_sig(1:3))
    sigma3_vel_ms = norm2(formal_sig(4:6))
    open(newunit=u_sol, file=trim(output_prefix) // '.solution', status='new', action='write', iostat=ios)
    if (ios == 0) then
      write(u_sol, '(A,A)') '# Apsis Near-Earth OD Solution: ', trim(label)
      write(u_sol, '(A,ES24.16)') '# RTN_PHASE_MEAN_MOTION_RAD_PER_S ', model%rtn_mean_motion
      write(u_sol, '(8(ES25.17,1X))') first_jd_p1(model%tt_start), first_jd_p2(model%tt_start), x_cur(1:6)
      write(u_sol, '(A,I0,1X,I0,1X,I0)') '# observations, iterations, downweighted: ', n_obs, iter, n_downweighted
      do k = n_state + 1_ik, np
        write(u_sol, '(A,1X,ES25.17)') trim(param_names(k)), x_cur(k)
      end do
      close(u_sol)
    end if

    open(newunit=u_json, file=trim(output_prefix) // '.solution.json', status='new', action='write', iostat=ios)
    if (ios /= 0) call fail_msg('cannot write solution.json')
    write(u_json, '(A)') '{'
    write(u_json, '(A,A,A)') '  "target": "', trim(label), '",'
    write(u_json, '(A,A,A)') '  "converged": ', trim(merge('true ', 'false', converged)), ','
    write(u_json, '(A,I0,A)') '  "iterations": ', iter, ','
    write(u_json, '(A,I0,A)') '  "n_obs": ', n_obs, ','
    write(u_json, '(A,I0,A)') '  "n_rows": ', n_rows, ','
    write(u_json, '(A,I0,A)') '  "n_downweighted": ', n_downweighted, ','
    write(u_json, '(A,I0,A)') '  "n_cd_segments": ', n_cd, ','
    write(u_json, '(A,ES24.16E3,A)') '  "rms": ', rms_m, ','
    write(u_json, '(A,ES24.16E3,A)') '  "wrms": ', wrms_m, ','
    write(u_json, '(A,ES24.16E3,A)') '  "median_abs_resid": ', med_m, ','
    write(u_json, '(A,ES24.16E3,A)') '  "rtn_mean_motion_rad_per_s": ', model%rtn_mean_motion, ','
    write(u_json, '(A,ES24.16E3,A)') '  "sigma_3d_pos_m": ', sigma3_pos_m, ','
    write(u_json, '(A,ES24.16E3,A)') '  "sigma_3d_vel_m_s": ', sigma3_vel_ms, ','
    write(u_json, '(A,5(ES24.16E3,","),ES24.16E3,A)') '  "state": [', x_cur(1:6), '],'
    write(u_json, '(A,5(ES24.16E3,","),ES24.16E3,A)') '  "formal_sigma": [', formal_sig(1:6), ']'
    if (n_cd > 0_ik) then
      write(u_json, '(A)') '  ,"cd_values": ['
      do seg_k = 1_ik, n_cd
        if (seg_k < n_cd) then
          write(u_json, '(A,ES24.16E3,A)') '    ', x_cur(n_state + seg_k), ','
        else
          write(u_json, '(A,ES24.16E3)') '    ', x_cur(n_state + seg_k)
        end if
      end do
      write(u_json, '(A)') '  ]'
    end if
    if (n_cr > 0_ik) then
      write(u_json, '(A,ES24.16E3)') '  ,"cr_scale": ', x_cur(n_state + n_cd + 1_ik)
    end if
    if (n_bias > 0_ik) then
      write(u_json, '(A)', advance='no') '  ,"bias_names": ['
      do seg_k = 1_ik, n_bias
        write(u_json, '(A,A,A)', advance='no') '"', trim(param_names(np_dyn + seg_k)), '"'
        if (seg_k < n_bias) write(u_json, '(A)', advance='no') ', '
      end do
      write(u_json, '(A)') ']'
      write(u_json, '(A)', advance='no') '  ,"bias_values": ['
      do seg_k = 1_ik, n_bias
        write(u_json, '(ES24.16E3)', advance='no') x_cur(np_dyn + seg_k)
        if (seg_k < n_bias) write(u_json, '(A)', advance='no') ', '
      end do
      write(u_json, '(A)') ']'
      write(u_json, '(A)', advance='no') '  ,"bias_formal_sigma": ['
      do seg_k = 1_ik, n_bias
        write(u_json, '(ES24.16E3)', advance='no') formal_sig(np_dyn + seg_k)
        if (seg_k < n_bias) write(u_json, '(A)', advance='no') ', '
      end do
      write(u_json, '(A)') ']'
    end if
    write(u_json, '(A)', advance='no') '  ,"covariance_params": ['
    do seg_k = 1_ik, np_dyn
      write(u_json, '(A,A,A)', advance='no') '"', trim(param_names(seg_k)), '"'
      if (seg_k < np_dyn) write(u_json, '(A)', advance='no') ', '
    end do
    write(u_json, '(A)') ']'
    write(u_json, '(A)') '  ,"covariance": ['
    do seg_k = 1_ik, np_dyn
      write(u_json, '(A)', advance='no') '    ['
      do k = 1_ik, np_dyn
        write(u_json, '(ES24.16E3)', advance='no') cov_mat(seg_k, k)
        if (k < np_dyn) write(u_json, '(A)', advance='no') ','
      end do
      if (seg_k < np_dyn) then
        write(u_json, '(A)') '],'
      else
        write(u_json, '(A)') ']'
      end if
    end do
    write(u_json, '(A)') '  ]'
    write(u_json, '(A)') '}'
    close(u_json)

    write(output_unit, '(A,I0,A,ES11.4,A,ES11.4,A,ES11.4)') &
        'Apsis Near-Earth OD done iters=', iter, ' wrms=', wrms_m, &
        ' rms=', rms_m, ' med_abs=', med_m
  end subroutine solve_near_earth_batch

  subroutine resolve_gnss_ambiguities_pppar(obs, bias_cat, np_dyn, x_cur, x_prior, prior_prec, &
      n_cand, n_wl, n_nl)
    type(apsis_obs_t), intent(in) :: obs(:)
    type(apsis_obs_bias_catalog_t), intent(in) :: bias_cat
    integer(ik), intent(in) :: np_dyn
    real(rk), intent(inout) :: x_cur(:), x_prior(:), prior_prec(:)
    integer(ik), intent(out) :: n_cand, n_wl, n_nl

    integer(ik) :: n_obs, n_bias, i, b, cnt
    real(rk), allocatable :: mw_sum(:), mw_sum2(:), f1_arr(:), f2_arr(:), mw_mean(:), mw_se(:)
    integer(ik), allocatable :: mw_cnt(:), nw_int(:)
    logical, allocatable :: wl_fixed(:)
    real(rk) :: s_sin, s_cos, b_rx_wl, b_rx_nl, ang, wt, var_mw, nw_f, rw, rn
    real(rk) :: f1, f2, lam_nl, n1_f, fixed_if
    integer(ik) :: n1_int
    real(rk), parameter :: two_pi = 6.28318530717958647692_rk

    n_cand = 0_ik; n_wl = 0_ik; n_nl = 0_ik
    n_obs = size(obs, kind=ik)
    n_bias = bias_cat%n_params
    if (n_bias <= 0_ik) return

    allocate(mw_sum(n_bias), mw_sum2(n_bias), mw_cnt(n_bias), f1_arr(n_bias), f2_arr(n_bias), &
        mw_mean(n_bias), mw_se(n_bias), nw_int(n_bias), wl_fixed(n_bias))
    mw_sum = 0.0_rk; mw_sum2 = 0.0_rk; mw_cnt = 0_ik; f1_arr = 0.0_rk; f2_arr = 0.0_rk
    mw_mean = 0.0_rk; mw_se = 1.0e9_rk; nw_int = 0_ik; wl_fixed = .false.

    do i = 1_ik, n_obs
      if (obs(i)%kind /= obs_kind_gnss_cp .or. .not. obs(i)%has_mw) cycle
      b = bias_cat%obs_b3(i)
      if (b <= 0_ik) cycle
      if (bias_cat%kinds(b) /= bias_kind_gnss_amb) cycle
      mw_cnt(b) = mw_cnt(b) + 1_ik
      mw_sum(b) = mw_sum(b) + obs(i)%mw_cyc
      mw_sum2(b) = mw_sum2(b) + obs(i)%mw_cyc * obs(i)%mw_cyc
      f1_arr(b) = obs(i)%f1_hz
      f2_arr(b) = obs(i)%f2_hz
    end do

    ! 1. Estimate common receiver fractional wide-lane bias via circular mean
    s_sin = 0.0_rk; s_cos = 0.0_rk
    do b = 1_ik, n_bias
      cnt = mw_cnt(b)
      if (cnt < 8_ik) cycle
      mw_mean(b) = mw_sum(b) / real(cnt, rk)
      var_mw = max(0.0_rk, mw_sum2(b) / real(cnt, rk) - mw_mean(b) * mw_mean(b))
      mw_se(b) = sqrt(var_mw / real(cnt - 1_ik, rk))
      if (mw_se(b) > 0.15_rk) cycle
      n_cand = n_cand + 1_ik
      wt = 1.0_rk / max(mw_se(b) * mw_se(b), 1.0e-4_rk)
      ang = two_pi * mw_mean(b)
      s_sin = s_sin + wt * sin(ang)
      s_cos = s_cos + wt * cos(ang)
    end do
    if (n_cand == 0_ik) return
    b_rx_wl = atan2(s_sin, s_cos) / two_pi

    ! 2. Fix wide-lane integers Nw = N1 - N2
    do b = 1_ik, n_bias
      if (mw_cnt(b) < 8_ik .or. mw_se(b) > 0.15_rk) cycle
      nw_f = mw_mean(b) - b_rx_wl
      nw_int(b) = nint(nw_f, kind=ik)
      rw = abs(nw_f - real(nw_int(b), rk))
      if (rw <= 0.25_rk) then
        wl_fixed(b) = .true.
        n_wl = n_wl + 1_ik
      end if
    end do
    if (n_wl == 0_ik) return

    ! 3. Estimate common receiver fractional narrow-lane bias via circular mean
    s_sin = 0.0_rk; s_cos = 0.0_rk
    do b = 1_ik, n_bias
      if (.not. wl_fixed(b)) cycle
      f1 = f1_arr(b); f2 = f2_arr(b)
      if (f1 <= f2 .or. f2 <= 0.0_rk) cycle
      lam_nl = apsis_c_light / (f1 + f2)
      n1_f = x_cur(np_dyn + b) / lam_nl - (f2 / (f1 - f2)) * real(nw_int(b), rk)
      ang = two_pi * n1_f
      wt = real(mw_cnt(b), rk)
      s_sin = s_sin + wt * sin(ang)
      s_cos = s_cos + wt * cos(ang)
    end do
    b_rx_nl = atan2(s_sin, s_cos) / two_pi

    ! 4. Fix narrow-lane integers N1 and constrain B_IF to the fixed integer value
    do b = 1_ik, n_bias
      if (.not. wl_fixed(b)) cycle
      f1 = f1_arr(b); f2 = f2_arr(b)
      if (f1 <= f2 .or. f2 <= 0.0_rk) cycle
      lam_nl = apsis_c_light / (f1 + f2)
      n1_f = x_cur(np_dyn + b) / lam_nl - (f2 / (f1 - f2)) * real(nw_int(b), rk) - b_rx_nl
      n1_int = nint(n1_f, kind=ik)
      rn = abs(n1_f - real(n1_int, rk))
      if (rn <= 0.20_rk) then
        fixed_if = lam_nl * (real(n1_int, rk) + (f2 / (f1 - f2)) * real(nw_int(b), rk) + b_rx_nl)
        x_prior(np_dyn + b) = fixed_if
        x_cur(np_dyn + b) = fixed_if
        prior_prec(np_dyn + b) = 1.0e8_rk
        n_nl = n_nl + 1_ik
      end if
    end do
  end subroutine resolve_gnss_ambiguities_pppar

  subroutine seed_gnss_cp_ambiguities(obs, bias_cat, np_dyn, x_cur)
    type(apsis_obs_t), intent(in) :: obs(:)
    type(apsis_obs_bias_catalog_t), intent(in) :: bias_cat
    integer(ik), intent(in) :: np_dyn
    real(rk), intent(inout) :: x_cur(:)
    integer(ik) :: n_obs, n_bias, i, j, b3
    real(rk), allocatable :: sum_diff(:)
    integer(ik), allocatable :: cnt_diff(:)

    n_obs = size(obs, kind=ik)
    n_bias = bias_cat%n_params
    if (n_bias <= 0_ik) return
    allocate(sum_diff(n_bias), cnt_diff(n_bias))
    sum_diff = 0.0_rk
    cnt_diff = 0_ik
    do i = 1_ik, n_obs
      if (obs(i)%kind /= obs_kind_gnss_cp) cycle
      b3 = bias_cat%obs_b3(i)
      if (b3 <= 0_ik) cycle
      ! Find matching same-epoch, same-SV pseudorange (obs is sorted by t_s)
      do j = i - 1_ik, 1_ik, -1_ik
        if (obs(i)%t_s - obs(j)%t_s > 1.0e-6_rk) exit
        if (obs(j)%kind == obs_kind_gnss_pr .and. &
            trim(obs(j)%gnss_sv_id) == trim(obs(i)%gnss_sv_id)) then
          sum_diff(b3) = sum_diff(b3) + (obs(i)%val(1) - obs(j)%val(1))
          cnt_diff(b3) = cnt_diff(b3) + 1_ik
          exit
        end if
      end do
      do j = i + 1_ik, n_obs
        if (obs(j)%t_s - obs(i)%t_s > 1.0e-6_rk) exit
        if (obs(j)%kind == obs_kind_gnss_pr .and. &
            trim(obs(j)%gnss_sv_id) == trim(obs(i)%gnss_sv_id)) then
          sum_diff(b3) = sum_diff(b3) + (obs(i)%val(1) - obs(j)%val(1))
          cnt_diff(b3) = cnt_diff(b3) + 1_ik
          exit
        end if
      end do
    end do
    do b3 = 1_ik, n_bias
      if (cnt_diff(b3) > 0_ik) x_cur(np_dyn + b3) = sum_diff(b3) / real(cnt_diff(b3), rk)
    end do
    deallocate(sum_diff, cnt_diff)
  end subroutine seed_gnss_cp_ambiguities

  subroutine accumulate_normal_eq(n_rows, np, weights, resid, h_mat, n_mat, g_vec)
    integer(ik), intent(in) :: n_rows, np
    real(rk), intent(in) :: weights(:), resid(:), h_mat(:, :)
    real(rk), intent(out) :: n_mat(:, :), g_vec(:)
    integer(ik) :: i, j, a, b, k_nz, ca, cb
    integer(ik) :: nz(np)
    real(rk) :: wi, h_a

    n_mat = 0.0_rk
    g_vec = 0.0_rk
!$omp parallel do default(shared) private(i,j,a,b,k_nz,ca,cb,wi,h_a,nz) reduction(+:n_mat,g_vec) if(n_rows >= 256)
    do i = 1_ik, n_rows
      wi = weights(i)
      if (wi <= 0.0_rk) cycle
      k_nz = 0_ik
      do j = 1_ik, np
        if (h_mat(i, j) /= 0.0_rk) then
          k_nz = k_nz + 1_ik
          nz(k_nz) = j
        end if
      end do
      do a = 1_ik, k_nz
        ca = nz(a)
        h_a = wi * h_mat(i, ca)
        g_vec(ca) = g_vec(ca) + h_a * resid(i)
        do b = a, k_nz
          cb = nz(b)
          n_mat(ca, cb) = n_mat(ca, cb) + h_a * h_mat(i, cb)
        end do
      end do
    end do
!$omp end parallel do
    do a = 1_ik, np
      do b = a + 1_ik, np
        n_mat(b, a) = n_mat(a, b)
      end do
    end do
  end subroutine accumulate_normal_eq

  pure function first_jd_p1(ep) result(v)
    type(epoch_t), intent(in) :: ep
    real(rk) :: v
    v = ep%jd%part1
  end function first_jd_p1

  pure function first_jd_p2(ep) result(v)
    type(epoch_t), intent(in) :: ep
    real(rk) :: v
    v = ep%jd%part2
  end function first_jd_p2

  subroutine sync_model_params(model, x, n_cd, n_cr, has_rtn)
    type(apsis_near_earth_model_t), intent(inout) :: model
    real(rk), intent(in) :: x(:)
    integer(ik), intent(in) :: n_cd, n_cr
    logical, intent(in) :: has_rtn
    integer(ik) :: s, idx0
    if (n_cd > 0_ik) model%cd_values(1:n_cd) = x(n_state + 1_ik:n_state + n_cd)
    if (n_cr > 0_ik) model%cr_scale = x(n_state + n_cd + 1_ik)
    if (has_rtn) then
      if (model%n_rtn_seg > 0_ik) then
        do s = 1_ik, model%n_rtn_seg
          idx0 = n_state + n_cd + n_cr + 3_ik * (s - 1_ik)
          model%rtn_seg_vals(:, s) = x(idx0 + 1_ik:idx0 + 3_ik)
        end do
      else
        idx0 = n_state + n_cd + n_cr
        model%rtn_params(1:3) = x(idx0 + 1_ik:idx0 + 3_ik)
        model%rtn_params(4:6) = x(idx0 + 4_ik:idx0 + 6_ik)
        model%rtn_params(7:9) = x(idx0 + 7_ik:idx0 + 9_ik)
      end if
    end if
  end subroutine sync_model_params

  subroutine apply_attitude_offset(model, tt_epoch, r_com, v_com, attitude_mode, body_offset_m, &
      r_ref, r_b2g_out)
    type(apsis_near_earth_model_t), intent(in) :: model
    type(epoch_t), intent(in) :: tt_epoch
    real(rk), intent(in) :: r_com(3), v_com(3), body_offset_m(3)
    character(len=*), intent(in) :: attitude_mode
    real(rk), intent(out) :: r_ref(3)
    real(rk), intent(out), optional :: r_b2g_out(3, 3)
    real(rk) :: x(3), y(3), z(3), r_b2g(3, 3)
    logical :: att_ok
    r_ref = r_com
    r_b2g = 0.0_rk
    if (model%use_attitude_table) then
      call evaluate_attitude_table(model%attitude_table, tt_epoch, r_b2g, att_ok)
      if (.not. att_ok) call fail_msg('measured attitude table evaluation failed at obs epoch')
      if (present(r_b2g_out)) r_b2g_out = r_b2g
      if (norm2(body_offset_m) > 0.0_rk) r_ref = r_com + matmul(r_b2g, body_offset_m)
    else if (trim(attitude_mode) == 'nadir-velocity') then
      z = -r_com / norm2(r_com)
      x = v_com - dot_product(v_com, z) * z
      x = x / norm2(x)
      y = cross3_vec(z, x)
      r_b2g(:, 1) = x; r_b2g(:, 2) = y; r_b2g(:, 3) = z
      if (present(r_b2g_out)) r_b2g_out = r_b2g
      if (norm2(body_offset_m) > 0.0_rk) &
          r_ref = r_com + body_offset_m(1) * x + body_offset_m(2) * y + body_offset_m(3) * z
    else if (present(r_b2g_out)) then
      z = -r_com / norm2(r_com)
      x = v_com - dot_product(v_com, z) * z
      x = x / norm2(x)
      y = cross3_vec(z, x)
      r_b2g_out(:, 1) = x; r_b2g_out(:, 2) = y; r_b2g_out(:, 3) = z
    end if
  end subroutine apply_attitude_offset

  subroutine evaluate_obs_and_jacobian(model, obs, ksg_nom, attitude_mode, body_offset_m, &
      np_dyn, np, pred_val, resid, weights, h_mat, x_cur, x_prior, prior_prec, sigma_vec, &
      cost, n_down, gnss_ctx, bias_cat, epoch_clk)
    type(apsis_near_earth_model_t), intent(inout) :: model
    type(apsis_obs_t), intent(inout) :: obs(:)
    type(ksg_result_t), intent(in) :: ksg_nom
    character(len=*), intent(in) :: attitude_mode
    real(rk), intent(in) :: body_offset_m(3), x_cur(:), x_prior(:), prior_prec(:), sigma_vec(:)
    integer(ik), intent(in) :: np_dyn, np
    real(rk), intent(out) :: pred_val(:), resid(:), weights(:), h_mat(:, :), cost
    integer(ik), intent(out) :: n_down
    type(apsis_gnss_context_t), intent(in) :: gnss_ctx
    type(apsis_obs_bias_catalog_t), intent(in) :: bias_cat
    logical, intent(in) :: epoch_clk

    type(apsis_obs_t) :: obs_eval_rec
    type(apsis_obs_eval_t) :: ev
    type(apsis_gnss_windup_state_t) :: wu_state
    real(rk) :: r_sat(3), v_sat(3), a_sat(3), r_ref(3), r_b2g(3, 3), u_norm, wi, loss_i, dr_dp(3), dv_dp(3), tb_s
    real(rk) :: h_bias(2, max(1_ik, bias_cat%n_params))
    real(rk), allocatable :: resid_hub(:), w_inv(:)
    integer(ik) :: i, j, k, r0, r1, st, i0, i1, n_bias, b3
    logical :: has_gnss_cp

    n_bias = bias_cat%n_params
    has_gnss_cp = any(obs%kind == obs_kind_gnss_cp)
    wu_state = apsis_gnss_windup_state_t()
    cost = 0.0_rk
    n_down = 0_ik
    h_mat = 0.0_rk
!$omp parallel do default(shared) private(i,j,k,r_sat,v_sat,a_sat,st,obs_eval_rec,b3,tb_s,r_ref,r_b2g,ev,h_bias,r0,r1,i0,i1,dr_dp,dv_dp,wu_state) schedule(dynamic, 16) if(.not. has_gnss_cp .and. size(obs) >= 32)
    do i = 1_ik, size(obs, kind=ik)
      r_sat = ksg_nom%target_positions(1:3, i)
      v_sat = ksg_nom%target_velocities(1:3, i)
      if (obs(i)%kind >= obs_kind_gnss_pr) then
        a_sat = 0.0_rk
      else
        call apsis_near_earth_accel(model, obs(i)%t_s, r_sat, v_sat, a_sat, st)
      end if
      obs_eval_rec = obs(i)
      if (n_bias > 0_ik) then
        b3 = bias_cat%obs_b3(i)
        if (b3 > 0_ik .and. obs(i)%kind == obs_kind_radec) then
          tb_s = x_cur(np_dyn + b3)
          call shift_radec_obs_time(obs_eval_rec, tb_s, model%eop_table, r_sat, v_sat, a_sat)
        end if
      end if
      call apply_attitude_offset(model, obs_eval_rec%tt_epoch, r_sat, v_sat, attitude_mode, &
          body_offset_m, r_ref, r_b2g)
      call eval_apsis_obs(obs_eval_rec, obs_frame_gcrs, model%eop_table, model%ephemeris%value, &
          model%earth_gm, r_ref, v_sat, a_sat, ev, gnss_ctx, r_b2g, wu_state)
      if (n_bias > 0_ik) then
        call apply_obs_biases(obs_eval_rec, i, bias_cat, x_cur(np_dyn + 1_ik:np), ev, h_bias)
      else
        h_bias = 0.0_rk
      end if
      r0 = obs(i)%first_row
      r1 = r0 + ev%n_rows - 1_ik
      do j = 1_ik, ev%n_rows
        pred_val(r0 + j - 1_ik) = ev%computed(j)
        resid(r0 + j - 1_ik) = ev%resid(j)
        do k = 1_ik, np_dyn
          i0 = 3_ik * k + 1_ik
          i1 = i0 + 2_ik
          dr_dp = ksg_nom%target_positions(i0:i1, i)
          dv_dp = ksg_nom%target_velocities(i0:i1, i)
          h_mat(r0 + j - 1_ik, k) = dot_product(ev%h_r(j, :), dr_dp) + dot_product(ev%h_v(j, :), dv_dp)
        end do
        if (n_bias > 0_ik) h_mat(r0 + j - 1_ik, np_dyn + 1_ik:np) = h_bias(j, 1:n_bias)
      end do
    end do
!$omp end parallel do

    allocate(resid_hub(size(resid)), w_inv(size(resid)))
    resid_hub = resid
    w_inv = 1.0_rk / (sigma_vec * sigma_vec)
    if (epoch_clk) call apply_gnss_epoch_clock_resid(obs, w_inv, resid_hub)
    do r0 = 1_ik, size(resid, kind=ik)
      u_norm = abs(resid_hub(r0)) / sigma_vec(r0)
      call huber_weight_and_loss(u_norm, 3.0_rk, 1.0e-6_rk, sigma_vec(r0), wi, loss_i)
      weights(r0) = wi
      cost = cost + loss_i
      if (wi * (sigma_vec(r0) ** 2) < 1.0_rk - 1.0e-12_rk) n_down = n_down + 1_ik
    end do
    if (epoch_clk) call apply_gnss_epoch_clock_schur(obs, weights, resid, h_mat, np)
    deallocate(resid_hub, w_inv)

    do k = 1_ik, np
      cost = cost + 0.5_rk * prior_prec(k) * ((x_cur(k) - x_prior(k)) ** 2)
    end do
  end subroutine evaluate_obs_and_jacobian

  subroutine eval_trial_cost(model, obs, ksg_try, attitude_mode, body_offset_m, x_try, &
      np_dyn, x_prior, prior_prec, sigma_vec, cost, gnss_ctx, bias_cat, epoch_clk)
    type(apsis_near_earth_model_t), intent(inout) :: model
    type(apsis_obs_t), intent(in) :: obs(:)
    type(ksg_result_t), intent(in) :: ksg_try
    character(len=*), intent(in) :: attitude_mode
    integer(ik), intent(in) :: np_dyn
    real(rk), intent(in) :: body_offset_m(3), x_try(:), x_prior(:), prior_prec(:), sigma_vec(:)
    real(rk), intent(out) :: cost
    type(apsis_gnss_context_t), intent(in) :: gnss_ctx
    type(apsis_obs_bias_catalog_t), intent(in) :: bias_cat
    logical, intent(in) :: epoch_clk

    type(apsis_obs_t) :: obs_eval_rec
    type(apsis_obs_eval_t) :: ev
    type(apsis_gnss_windup_state_t) :: wu_state
    real(rk) :: r_sat(3), v_sat(3), a_sat(3), r_ref(3), r_b2g(3, 3), u_norm, wi, loss_i, tb_s
    real(rk) :: h_dummy(2, max(1_ik, bias_cat%n_params))
    real(rk), allocatable :: resid_tmp(:), w_inv(:)
    integer(ik) :: i, j, k, r0, st, n_bias, np, b3
    logical :: has_gnss_cp

    np = size(x_try, kind=ik)
    n_bias = bias_cat%n_params
    has_gnss_cp = any(obs%kind == obs_kind_gnss_cp)
    allocate(resid_tmp(size(sigma_vec)), w_inv(size(sigma_vec)))
    wu_state = apsis_gnss_windup_state_t()
    cost = 0.0_rk
!$omp parallel do default(shared) private(i,j,r_sat,v_sat,a_sat,st,obs_eval_rec,b3,tb_s,r_ref,r_b2g,ev,h_dummy,r0,wu_state) schedule(dynamic, 16) if(.not. has_gnss_cp .and. size(obs) >= 32)
    do i = 1_ik, size(obs, kind=ik)
      r_sat = ksg_try%target_positions(1:3, i)
      v_sat = ksg_try%target_velocities(1:3, i)
      if (obs(i)%kind >= obs_kind_gnss_pr) then
        a_sat = 0.0_rk
      else
        call apsis_near_earth_accel(model, obs(i)%t_s, r_sat, v_sat, a_sat, st)
      end if
      obs_eval_rec = obs(i)
      if (n_bias > 0_ik) then
        b3 = bias_cat%obs_b3(i)
        if (b3 > 0_ik .and. obs(i)%kind == obs_kind_radec) then
          tb_s = x_try(np_dyn + b3)
          call shift_radec_obs_time(obs_eval_rec, tb_s, model%eop_table, r_sat, v_sat, a_sat)
        end if
      end if
      call apply_attitude_offset(model, obs_eval_rec%tt_epoch, r_sat, v_sat, attitude_mode, &
          body_offset_m, r_ref, r_b2g)
      call eval_apsis_obs(obs_eval_rec, obs_frame_gcrs, model%eop_table, model%ephemeris%value, &
          model%earth_gm, r_ref, v_sat, a_sat, ev, gnss_ctx, r_b2g, wu_state)
      if (n_bias > 0_ik) then
        call apply_obs_biases(obs_eval_rec, i, bias_cat, x_try(np_dyn + 1_ik:np), ev, h_dummy)
      end if
      r0 = obs(i)%first_row
      do j = 1_ik, ev%n_rows
        resid_tmp(r0 + j - 1_ik) = ev%resid(j)
      end do
    end do
!$omp end parallel do
    w_inv = 1.0_rk / (sigma_vec * sigma_vec)
    if (epoch_clk) call apply_gnss_epoch_clock_resid(obs, w_inv, resid_tmp)
    do r0 = 1_ik, size(resid_tmp, kind=ik)
      u_norm = abs(resid_tmp(r0)) / sigma_vec(r0)
      call huber_weight_and_loss(u_norm, 3.0_rk, 1.0e-6_rk, sigma_vec(r0), wi, loss_i)
      cost = cost + loss_i
    end do
    deallocate(resid_tmp, w_inv)
    do k = 1_ik, np
      cost = cost + 0.5_rk * prior_prec(k) * ((x_try(k) - x_prior(k)) ** 2)
    end do
  end subroutine eval_trial_cost

  subroutine propagate_warm_start_seed(model, seed_ep, state_si, first_tt, state_out)
    type(apsis_near_earth_model_t), target, intent(inout) :: model
    type(epoch_t), intent(in) :: seed_ep, first_tt
    real(rk), intent(in) :: state_si(6)
    real(rk), intent(out) :: state_out(6)

    real(rk) :: t_seed
    type(ksg_options_t) :: ksg_opt
    type(ksg_result_t) :: ksg_res
    logical :: saved_rtn

    t_seed = ((seed_ep%jd%part1 - first_tt%jd%part1) + &
              (seed_ep%jd%part2 - first_tt%jd%part2)) * 86400.0_rk
    if (abs(t_seed) <= 1.0e-6_rk) then
      state_out = state_si
      return
    end if
    active_model => model
    saved_rtn = model%include_rtn
    model%include_rtn = .false.
    ksg_opt%step_seconds = 60.0_rk
    ksg_opt%order = 14_ik
    ksg_opt%compensated = .true.
    call ksg_propagate_targets(t_seed, state_si(1:3), state_si(4:6), [0.0_rk], &
        ksg_state_cb, ksg_opt, ksg_res)
    model%include_rtn = saved_rtn
    nullify(active_model)
    if (.not. ksg_res%valid .or. ksg_res%status /= ksg_status_ok) &
        call fail_msg('warm-start seed propagation failed')
    state_out(1:3) = ksg_res%target_positions(1:3, 1)
    state_out(4:6) = ksg_res%target_velocities(1:3, 1)
  end subroutine propagate_warm_start_seed

  subroutine measure_mean_drag_accel(model, state0, span_s, n_samples, mean_drag)
    type(apsis_near_earth_model_t), target, intent(inout) :: model
    real(rk), intent(in) :: state0(6), span_s
    integer(ik), intent(in) :: n_samples
    real(rk), intent(out) :: mean_drag

    type(ksg_options_t) :: ksg_opt
    type(ksg_result_t) :: ksg_res
    real(rk), allocatable :: targets(:)
    real(rk) :: a_tot(3), drag_u(3), acc_sum
    integer(ik) :: i, st
    logical :: saved_rtn

    mean_drag = 0.0_rk
    allocate(targets(n_samples))
    do i = 1_ik, n_samples
      targets(i) = real(i - 1_ik, rk) * span_s / real(max(n_samples - 1_ik, 1_ik), rk)
    end do
    active_model => model
    saved_rtn = model%include_rtn
    model%include_rtn = .false.
    ksg_opt%step_seconds = 60.0_rk
    ksg_opt%order = 14_ik
    ksg_opt%compensated = .true.
    call ksg_propagate_targets(0.0_rk, state0(1:3), state0(4:6), targets, &
        ksg_state_cb, ksg_opt, ksg_res)
    model%include_rtn = saved_rtn
    nullify(active_model)
    if (.not. ksg_res%valid .or. ksg_res%status /= ksg_status_ok) return

    acc_sum = 0.0_rk
    do i = 1_ik, n_samples
      call apsis_near_earth_accel(model, targets(i), ksg_res%target_positions(1:3, i), &
          ksg_res%target_velocities(1:3, i), a_tot, st, drag_unit_out=drag_u)
      acc_sum = acc_sum + model%drag_coeff * norm2(drag_u)
    end do
    mean_drag = acc_sum / real(n_samples, rk)
  end subroutine measure_mean_drag_accel

  subroutine range_only_432_iod(obs, gm, nominal_a_m, nominal_inc_rad, state0, coarse_rms, ok)
    type(apsis_obs_t), intent(in) :: obs(:)
    real(rk), intent(in) :: gm, nominal_a_m, nominal_inc_rad
    real(rk), intent(out) :: state0(6), coarse_rms
    logical, intent(out) :: ok

    integer(ik) :: n, n_sub, step_s, ia, inode, iphase, iter, axis, bt, k, ios
    real(rk), allocatable :: times(:), r_sub(:), obs_r(:), sta(:, :), resid(:), trial(:)
    real(rk), allocatable :: plus(:), minus(:), jac(:, :)
    real(rk) :: p(6), q(6), best(6), nmat(6, 6), rhs(6), delta(6), limit(6)
    real(rk) :: h, lambda, cost, new_cost, best_cost, pos_p(3), pos_m(3)
    logical :: accepted

    ok = .false.; state0 = 0.0_rk; coarse_rms = huge(1.0_rk)
    n = size(obs, kind=ik)
    if (n < 12_ik) return
    step_s = max(1_ik, n / 250_ik)
    n_sub = (n - 1_ik) / step_s + 1_ik
    allocate(times(n_sub), obs_r(n_sub), sta(3, n_sub), resid(n_sub), trial(n_sub))
    allocate(plus(n_sub), minus(n_sub), jac(n_sub, 6))
    do k = 1_ik, n_sub
      ia = 1_ik + (k - 1_ik) * step_s
      times(k) = obs(ia)%t_s
      obs_r(k) = obs(ia)%val(1)
      sta(:, k) = obs(ia)%sta_gcrs
    end do

    best_cost = huge(1.0_rk)
    best = 0.0_rk
    limit = [0.02_rk, 0.02_rk, 0.02_rk, 0.3_rk, 0.3_rk, 0.3_rk]
    h = 1.0e-6_rk

    do ia = -1_ik, 1_ik
      do inode = 0_ik, 11_ik
        do iphase = 0_ik, 11_ik
          p = [nominal_a_m * (1.0_rk + 0.005_rk * ia) / 1.0e6_rk, 0.0_rk, 0.0_rk, &
               nominal_inc_rad, 2.0_rk * apsis_pi * inode / 12.0_rk, 2.0_rk * apsis_pi * iphase / 12.0_rk]
          call iod_res(p, times, obs_r, sta, gm, resid)
          cost = dot_product(resid, resid)
          lambda = 1.0e-3_rk
          do iter = 1_ik, 80_ik
            do axis = 1_ik, 6_ik
              q = p; q(axis) = q(axis) + h; call iod_res(q, times, obs_r, sta, gm, plus)
              q = p; q(axis) = q(axis) - h; call iod_res(q, times, obs_r, sta, gm, minus)
              jac(:, axis) = (plus - minus) / (2.0_rk * h)
            end do
            nmat = matmul(transpose(jac), jac)
            rhs = -matmul(transpose(jac), resid)
            accepted = .false.
            delta = 0.0_rk
            do bt = 1_ik, 8_ik
              do axis = 1_ik, 6_ik
                nmat(axis, axis) = nmat(axis, axis) + lambda * max(nmat(axis, axis), 1.0_rk)
              end do
              call solve_linear_general(6_ik, nmat, rhs, delta, ios)
              if (ios /= 0_ik) exit
              delta = delta / max(1.0_rk, maxval(abs(delta) / limit))
              q = p + delta
              if (abs(q(1)*1.0e6_rk/nominal_a_m - 1.0_rk) <= 0.10_rk .and. &
                  sum(q(2:3)**2) <= 0.01_rk .and. q(4) >= 0.0_rk .and. q(4) <= apsis_pi) then
                call iod_res(q, times, obs_r, sta, gm, trial)
                new_cost = dot_product(trial, trial)
                if (new_cost < cost) then
                  p = q; resid = trial; cost = new_cost
                  lambda = max(1.0e-10_rk, lambda / 3.0_rk)
                  accepted = .true.
                  exit
                end if
              end if
              lambda = lambda * 10.0_rk
            end do
            if (.not. accepted .or. maxval(abs(delta)) < 1.0e-9_rk) exit
          end do
          if (cost < best_cost) then
            best_cost = cost; best = p
          end if
        end do
      end do
    end do

    coarse_rms = 1000.0_rk * sqrt(best_cost / real(n_sub, rk))
    if (coarse_rms <= coarse_iod_rms_limit_m) then
      call j2_pos(best, 0.0_rk, gm, state0(1:3))
      call j2_pos(best, 0.05_rk, gm, pos_p)
      call j2_pos(best, -0.05_rk, gm, pos_m)
      state0(4:6) = (pos_p - pos_m) / 0.1_rk
      ok = .true.
    end if
  end subroutine range_only_432_iod

  subroutine iod_res(p, times, obs_r, sta, gm, r)
    real(rk), intent(in) :: p(6), times(:), obs_r(:), sta(:, :), gm
    real(rk), intent(out) :: r(:)
    real(rk) :: xyz(3)
    integer(ik) :: k
    do k = 1_ik, size(times, kind=ik)
      call j2_pos(p, times(k), gm, xyz)
      r(k) = (norm2(xyz - sta(:, k)) - obs_r(k)) / 1000.0_rk
    end do
  end subroutine iod_res

  pure subroutine j2_pos(p, t, gm, xyz)
    real(rk), intent(in) :: p(6), t, gm
    real(rk), intent(out) :: xyz(3)
    real(rk) :: a, ecc2, nm, rate, om, node, ml, kk, hh, f, beta, c, s, x, y, co, so, ci, si, df
    integer(ik) :: it
    a = p(1) * 1.0e6_rk
    ecc2 = sum(p(2:3) ** 2)
    nm = sqrt(gm / (a ** 3))
    ci = cos(p(4)); si = sin(p(4))
    rate = earth_j2 * nm * (earth_re / (a * (1.0_rk - ecc2))) ** 2
    om = 0.75_rk * rate * (5.0_rk * ci * ci - 1.0_rk) * t
    node = p(5) - 1.5_rk * rate * ci * t
    ml = p(6) + (nm + 0.75_rk * rate * sqrt(1.0_rk - ecc2) * (3.0_rk * ci * ci - 1.0_rk)) * t + om
    kk = p(2) * cos(om) - p(3) * sin(om)
    hh = p(2) * sin(om) + p(3) * cos(om)
    f = modulo(ml, 2.0_rk * apsis_pi)
    do it = 1_ik, 8_ik
      df = (f - kk * sin(f) + hh * cos(f) - modulo(ml, 2.0_rk * apsis_pi)) / &
           (1.0_rk - kk * cos(f) - hh * sin(f))
      f = f - df
      if (abs(df) < 1.0e-13_rk) exit
    end do
    beta = 1.0_rk / (1.0_rk + sqrt(1.0_rk - ecc2))
    c = cos(f); s = sin(f)
    x = a * ((1.0_rk - beta * hh * hh) * c + beta * kk * hh * s - kk)
    y = a * ((1.0_rk - beta * kk * kk) * s + beta * kk * hh * c - hh)
    co = cos(node); so = sin(node)
    xyz = [co * x - so * ci * y, so * x + co * ci * y, si * y]
  end subroutine j2_pos

  subroutine geometric_six_state_refine(model, obs, x0, x_out)
    type(apsis_near_earth_model_t), target, intent(inout) :: model
    type(apsis_obs_t), intent(in) :: obs(:)
    real(rk), intent(in) :: x0(6)
    real(rk), intent(out) :: x_out(6)

    logical :: saved_drag, saved_rtn
    integer(ik) :: n_obs, iter, i, j, k, ios
    real(rk) :: q0_var(21), v0_var(21), r_sat(3), u_vec(3), resid, cost, dx(6)
    real(rk) :: nmat(6, 6), gvec(6), row(6), n_damp(6, 6), t_obs(size(obs))
    type(ksg_options_t) :: ksg_opt
    type(ksg_result_t) :: ksg_res

    saved_drag = model%include_drag
    saved_rtn = model%include_rtn
    model%include_drag = .false.
    model%include_rtn = .false.
    active_n_cd = 0_ik; active_n_rtn = 0_ik; active_np = 6_ik
    active_model => model
    ksg_opt%step_seconds = 60.0_rk; ksg_opt%order = 14_ik; ksg_opt%compensated = .true.
    n_obs = size(obs, kind=ik)
    t_obs = [(obs(i)%t_s, i = 1_ik, n_obs)]
    x_out = x0

    do iter = 1_ik, 20_ik
      q0_var = 0.0_rk; v0_var = 0.0_rk
      q0_var(1:3) = x_out(1:3); v0_var(1:3) = x_out(4:6)
      do k = 1_ik, 3_ik
        q0_var(3_ik * k + k) = 1.0_rk
        v0_var(3_ik * (k + 3_ik) + k) = 1.0_rk
      end do
      call ksg_propagate_targets(0.0_rk, q0_var, v0_var, t_obs, ksg_var_cb, ksg_opt, ksg_res)
      if (.not. ksg_res%valid .or. ksg_res%status /= ksg_status_ok) exit
      nmat = 0.0_rk; gvec = 0.0_rk; cost = 0.0_rk
      do i = 1_ik, n_obs
        r_sat = ksg_res%target_positions(1:3, i)
        u_vec = r_sat - obs(i)%sta_gcrs
        resid = obs(i)%val(1) - norm2(u_vec)
        u_vec = u_vec / max(norm2(u_vec), 1.0_rk)
        do k = 1_ik, 6_ik
          row(k) = dot_product(u_vec, ksg_res%target_positions(3_ik * k + 1_ik:3_ik * k + 3_ik, i))
        end do
        nmat = nmat + 1.0e-6_rk * outer_vec(row, row)
        gvec = gvec + 1.0e-6_rk * resid * row
        cost = cost + resid * resid
      end do
      write(output_unit, '(A,I2,A,ES11.4)') 'INITIAL_REFINEMENT iter ', iter, &
          ' rms_m=', sqrt(cost / real(max(n_obs, 1_ik), rk))
      flush(output_unit)
      call solve_equilibrated(6_ik, nmat, gvec, dx, ios)
      if (ios /= 0_ik) then
        n_damp = nmat
        do j = 1_ik, 6_ik
          n_damp(j, j) = n_damp(j, j) + 1.0e-3_rk * max(n_damp(j, j), 1.0e-12_rk)
        end do
        call solve_equilibrated(6_ik, n_damp, gvec, dx, ios)
      end if
      if (ios /= 0_ik) exit
      x_out = x_out + dx
      if (norm2(dx(1:3)) < 1.0_rk) exit
    end do
    nullify(active_model)
    model%include_drag = saved_drag
    model%include_rtn = saved_rtn
  end subroutine geometric_six_state_refine

  subroutine load_legacy_slr_csv(path, default_com_m, stations, obs)
    character(len=*), intent(in) :: path
    real(rk), intent(in) :: default_com_m
    type(apsis_station_t), allocatable, intent(out) :: stations(:)
    type(apsis_obs_t), allocatable, intent(out) :: obs(:)

    integer(ik) :: u, ios, n, cap, i
    character(len=512) :: line
    character(len=40) :: ustr
    real(rk) :: t_s, range_m, sig_m, sx, sy, sz, phpa, tk, rhp, wl
    type(apsis_obs_t), allocatable :: tmp(:)

    open(newunit=u, file=trim(path), status='old', action='read', iostat=ios)
    if (ios /= 0) call fail_msg('cannot open SLR CSV: ' // trim(path))
    cap = 512_ik; n = 0_ik
    allocate(obs(cap))
    do
      read(u, '(A)', iostat=ios) line
      if (ios /= 0) exit
      if (len_trim(line) == 0 .or. line(1:1) == '#' .or. index(line, 'utc,') == 1) cycle
      read(line, *, iostat=ios) ustr, t_s, range_m, sig_m, sx, sy, sz, phpa, tk, rhp, wl
      if (ios /= 0) cycle
      n = n + 1_ik
      if (n > cap) then
        allocate(tmp(2_ik * cap)); tmp(1:cap) = obs; call move_alloc(tmp, obs); cap = 2_ik * cap
      end if
      obs(n) = apsis_obs_t()
      obs(n)%utc = trim(ustr)
      obs(n)%t_s = t_s
      obs(n)%kind = obs_kind_range
      obs(n)%media = obs_media_optical
      obs(n)%two_way = .true.
      obs(n)%val(1) = range_m
      obs(n)%sigma(1) = sig_m
      obs(n)%sta_itrs = [sx, sy, sz]
      obs(n)%pressure_hpa = phpa
      obs(n)%temp_k = tk
      obs(n)%rh_pct = rhp
      obs(n)%wavelength_nm = wl
      obs(n)%com_offset_m = default_com_m
      obs(n)%station_idx = 0_ik
    end do
    close(u)
    allocate(tmp(n))
    if (n > 0_ik) tmp = obs(1:n)
    call move_alloc(tmp, obs)
    allocate(stations(0))
  end subroutine load_legacy_slr_csv

  pure function outer_vec(a, b) result(m)
    real(rk), intent(in) :: a(:), b(:)
    real(rk) :: m(size(a), size(b))
    integer(ik) :: i, j
    do j = 1_ik, size(b, kind=ik)
      do i = 1_ik, size(a, kind=ik)
        m(i, j) = a(i) * b(j)
      end do
    end do
  end function outer_vec

  subroutine compute_rtn_sigma(r, v, cov_mat, np, sig_rtn)
    real(rk), intent(in) :: r(:), v(:), cov_mat(:, :)
    integer(ik), intent(in) :: np
    real(rk), intent(out) :: sig_rtn(3)
    real(rk) :: r_hat(3), h_vec(3), n_hat(3), t_hat(3), basis(3, 3), g(np), stm(3, np)
    integer(ik) :: k, row, i0, i1

    sig_rtn = 0.0_rk
    r_hat = r(1:3) / max(norm2(r(1:3)), 1.0e-30_rk)
    h_vec = cross3_vec(r(1:3), v(1:3))
    n_hat = h_vec / max(norm2(h_vec), 1.0e-30_rk)
    t_hat = cross3_vec(n_hat, r_hat)
    basis(:, 1) = r_hat; basis(:, 2) = t_hat; basis(:, 3) = n_hat
    do k = 1_ik, np
      i0 = 3_ik * k + 1_ik; i1 = i0 + 2_ik
      if (i1 <= size(r, kind=ik)) then
        stm(:, k) = r(i0:i1)
      else
        stm(:, k) = 0.0_rk
      end if
    end do
    do row = 1_ik, 3_ik
      g = matmul(basis(:, row), stm)
      sig_rtn(row) = sqrt(max(dot_product(g, matmul(cov_mat, g)), 0.0_rk))
    end do
  end subroutine compute_rtn_sigma

  subroutine compute_diag_scales(n, a_in, s)
    integer(ik), intent(in) :: n
    real(rk), intent(in) :: a_in(n, n)
    real(rk), intent(out) :: s(n)
    real(rk) :: row_max
    integer(ik) :: i, j

    do i = 1_ik, n
      if (abs(a_in(i, i)) > 0.0_rk) then
        s(i) = 1.0_rk / sqrt(abs(a_in(i, i)))
      else
        s(i) = 1.0_rk
      end if
    end do
    do i = 1_ik, n
      if (abs(a_in(i, i)) == 0.0_rk) then
        row_max = 0.0_rk
        do j = 1_ik, n
          row_max = max(row_max, abs(a_in(i, j)) * s(j))
        end do
        s(i) = 1.0_rk / max(row_max, 1.0e-30_rk)
      end if
    end do
  end subroutine compute_diag_scales

  subroutine solve_equilibrated(n, a_in, b_in, x, info)
    integer(ik), intent(in) :: n
    real(rk), intent(in) :: a_in(n, n), b_in(n)
    real(rk), intent(out) :: x(n)
    integer(ik), intent(out) :: info
    real(rk) :: s(n), a_eq(n, n), b_eq(n), y(n)
    integer(ik) :: i, j

    call compute_diag_scales(n, a_in, s)
    do j = 1_ik, n
      do i = 1_ik, n
        a_eq(i, j) = s(i) * a_in(i, j) * s(j)
      end do
      b_eq(j) = s(j) * b_in(j)
    end do
    call solve_linear_general(n, a_eq, b_eq, y, info)
    x = s * y
  end subroutine solve_equilibrated

  subroutine invert_equilibrated(n, a, info)
    integer(ik), intent(in) :: n
    real(rk), intent(inout) :: a(n, n)
    integer(ik), intent(out) :: info
    real(rk) :: s(n), a_eq(n, n)
    integer(ik) :: i, j

    call compute_diag_scales(n, a, s)
    do j = 1_ik, n
      do i = 1_ik, n
        a_eq(i, j) = s(i) * a(i, j) * s(j)
      end do
    end do
    call invert_general(n, a_eq, info)
    if (info /= 0_ik) return
    do j = 1_ik, n
      do i = 1_ik, n
        a(i, j) = s(i) * a_eq(i, j) * s(j)
      end do
    end do
  end subroutine invert_equilibrated

  subroutine solve_linear_general(n, a_in, b_in, x, info)
    integer(ik), intent(in) :: n
    real(rk), intent(in) :: a_in(n, n), b_in(n)
    real(rk), intent(out) :: x(n)
    integer(ik), intent(out) :: info
    real(rk) :: a(n, n + 1_ik), tmp(n + 1_ik), factor, pmax
    integer(ik) :: i, j, k, piv

    info = 0_ik; x = 0.0_rk
    a(:, 1:n) = a_in; a(:, n + 1_ik) = b_in
    do k = 1_ik, n
      piv = k; pmax = abs(a(k, k))
      do i = k + 1_ik, n
        if (abs(a(i, k)) > pmax) then
          pmax = abs(a(i, k)); piv = i
        end if
      end do
      if (pmax <= 1.0e-300_rk) then
        info = 1_ik; return
      end if
      if (piv /= k) then
        tmp = a(k, :); a(k, :) = a(piv, :); a(piv, :) = tmp
      end if
      do i = k + 1_ik, n
        factor = a(i, k) / a(k, k)
        a(i, k:n + 1_ik) = a(i, k:n + 1_ik) - factor * a(k, k:n + 1_ik)
      end do
    end do
    do i = n, 1_ik, -1_ik
      x(i) = a(i, n + 1_ik)
      do j = i + 1_ik, n
        x(i) = x(i) - a(i, j) * x(j)
      end do
      x(i) = x(i) / a(i, i)
    end do
  end subroutine solve_linear_general

  subroutine invert_general(n, a, info)
    integer(ik), intent(in) :: n
    real(rk), intent(inout) :: a(n, n)
    integer(ik), intent(out) :: info
    real(rk) :: aug(n, 2_ik * n), tmp(2_ik * n), pmax, diag, factor
    integer(ik) :: i, k, piv

    info = 0_ik; aug = 0.0_rk
    aug(:, 1:n) = a
    do i = 1_ik, n; aug(i, n + i) = 1.0_rk; end do
    do k = 1_ik, n
      piv = k; pmax = abs(aug(k, k))
      do i = k + 1_ik, n
        if (abs(aug(i, k)) > pmax) then
          pmax = abs(aug(i, k)); piv = i
        end if
      end do
      if (pmax <= 1.0e-300_rk) then
        info = 1_ik; return
      end if
      if (piv /= k) then
        tmp = aug(k, :); aug(k, :) = aug(piv, :); aug(piv, :) = tmp
      end if
      diag = aug(k, k)
      aug(k, :) = aug(k, :) / diag
      do i = 1_ik, n
        if (i /= k) then
          factor = aug(i, k)
          aug(i, :) = aug(i, :) - factor * aug(k, :)
        end if
      end do
    end do
    a = aug(:, n + 1_ik:2_ik * n)
  end subroutine invert_general

  subroutine solve_bounded_lm_step(np, n_mat_in, g_in, x_cur, n_state, n_cd, n_cr, dx, ios)
    !! Solve normal equations with active-set projection for bounded Cd and Cr parameters.
    integer(ik), intent(in) :: np, n_state, n_cd, n_cr
    real(rk), intent(in) :: n_mat_in(np, np), g_in(np), x_cur(np)
    real(rk), intent(out) :: dx(np)
    integer(ik), intent(out) :: ios
    real(rk), allocatable :: n_work(:, :), g_work(:)
    logical, allocatable :: pinned(:)
    integer(ik) :: pass_idx, j
    logical :: added

    allocate(n_work(np, np), g_work(np), pinned(np))
    pinned = .false.
    do pass_idx = 1_ik, 3_ik
      n_work = n_mat_in
      g_work = g_in
      do j = 1_ik, np
        if (pinned(j)) then
          n_work(j, :) = 0.0_rk
          n_work(:, j) = 0.0_rk
          n_work(j, j) = 1.0_rk
          g_work(j) = 0.0_rk
        end if
      end do
      call solve_equilibrated(np, n_work, g_work, dx, ios)
      if (ios /= 0_ik) exit
      added = .false.
      if (n_cd > 0_ik) then
        do j = n_state + 1_ik, n_state + n_cd
          if (.not. pinned(j)) then
            if ((x_cur(j) <= 0.05_rk + 1.0e-12_rk .and. dx(j) < 0.0_rk) .or. &
                (x_cur(j) >= 20.0_rk - 1.0e-12_rk .and. dx(j) > 0.0_rk)) then
              pinned(j) = .true.
              added = .true.
            end if
          end if
        end do
      end if
      if (n_cr > 0_ik) then
        j = n_state + n_cd + 1_ik
        if (.not. pinned(j)) then
          if ((x_cur(j) <= 0.05_rk + 1.0e-12_rk .and. dx(j) < 0.0_rk) .or. &
              (x_cur(j) >= 5.0_rk - 1.0e-12_rk .and. dx(j) > 0.0_rk)) then
            pinned(j) = .true.
            added = .true.
          end if
        end if
      end if
      if (.not. added) exit
    end do
    deallocate(n_work, g_work, pinned)
  end subroutine solve_bounded_lm_step

  pure subroutine sort_real_inplace(a)
    real(rk), intent(inout) :: a(:)
    integer(ik) :: i, j
    real(rk) :: key
    do i = 2_ik, size(a, kind=ik)
      key = a(i)
      j = i - 1_ik
      do while (j >= 1_ik)
        if (a(j) <= key) exit
        a(j + 1_ik) = a(j)
        j = j - 1_ik
      end do
      a(j + 1_ik) = key
    end do
  end subroutine sort_real_inplace

  subroutine resolve_data_path(path_str, data_root, is_dir_opt)
    character(len=*), intent(inout) :: path_str
    character(len=*), intent(in) :: data_root
    logical, intent(in), optional :: is_dir_opt
    logical :: is_dir, ex, is_abs
    character(len=1024) :: probe, cand
    integer(ik) :: n_len

    if (len_trim(path_str) == 0 .or. len_trim(data_root) == 0) return
    is_dir = .false.
    if (present(is_dir_opt)) is_dir = is_dir_opt
    probe = trim(path_str)
    if (is_dir) probe = trim(path_str) // '/msis21.parm'
    inquire(file=trim(probe), exist=ex)
    if (ex) return

    n_len = len_trim(path_str)
    is_abs = (path_str(1:1) == '/' .or. path_str(1:1) == '\')
    if (.not. is_abs .and. n_len >= 2) then
      if (path_str(2:2) == ':') is_abs = .true.
    end if
    if (is_abs) return

    cand = trim(data_root) // '/' // trim(path_str)
    probe = trim(cand)
    if (is_dir) probe = trim(cand) // '/msis21.parm'
    inquire(file=trim(probe), exist=ex)
    if (ex) path_str = trim(cand)
  end subroutine resolve_data_path

  subroutine fail_msg(msg)
    character(len=*), intent(in) :: msg
    write(error_unit, '(A)') 'Apsis SLR OD error: ' // trim(msg)
    error stop 1
  end subroutine fail_msg

end module apsis_slr_od
