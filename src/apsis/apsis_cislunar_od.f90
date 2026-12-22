! Cislunar batch orbit determination and forecast module for Apsis.
! Powered by apsis_obs_model (supports RANGE, RANGE_RATE, RADEC, AZEL,
! VLBI_DELAY/DDOR, VLBI_DELAY_RATE, GNSS PR/CP/DOPPLER, and native CCSDS TDM/RINEX 3).
! Features:
!   - Earth-relative BCRS dynamics (DE430/DE442, EIH 1PN, EGM2008+GRGM1200A adaptive degree, Solar J2)
!   - Cannonball or flat-spin spinning-cylinder SRP + optional constant-sun-rtn empirical force
!   - Unified nuisance parameter estimation: range/Doppler/RADEC-time bias, VLBI clk+drift, GNSS clk+amb
!   - Bidirectional (backward + forward) KSG14 variational STM propagation
!   - Levenberg-Marquardt damped Gauss-Newton + Huber 3-sigma IRLS (floor 1e-4)
!   - Formal covariance + forecast RTN 1-sigma propagation + optional strict integer-minute GCRS export
module apsis_cislunar_od
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use, intrinsic :: iso_fortran_env, only: error_unit, output_unit
  use apsis_kinds, only: ik => i32, rk => r64
  use apsis_angles_iod, only: angles_iod_from_apsis_obs, angles_iod_result_t
  use apsis_ksg, only: ksg_options_t, ksg_propagate, ksg_propagate_targets, ksg_result_t, &
      ksg_status_ok, ksg_status_rhs_failed
  use apsis_cislunar, only: apsis_cislunar_accel, apsis_cislunar_initial_state, &
      apsis_cislunar_load, apsis_cislunar_model_t, configure_spinning_cylinder_srp, &
      load_spinning_srp_table, set_spinning_cylinder_axis, export_cislunar_gcrs_csv, sun_rtn_basis
  use apsis_de442_barycentric_kinematics, only: de442_barycentric_kinematics_receipt_t
  use apsis_obs_model, only: append_apsis_obs, apply_gnss_epoch_clock_resid, &
      apply_gnss_epoch_clock_schur, apply_obs_biases, apsis_deg_to_rad, apsis_gnss_context_t, &
      apsis_obs_bias_catalog_t, apsis_obs_eval_t, apsis_obs_t, apsis_station_t, &
      bias_kind_gnss_clk0, bias_kind_vlbi_clock, build_obs_bias_catalog, cross3_vec, &
      eval_apsis_obs, huber_weight_and_loss, load_apsis_gnss_context, load_obs_native_rinex3, &
      load_obs_unified_csv, load_stations_unified_csv, obs_frame_bcrs_rel, obs_kind_azel, &
      obs_kind_gnss_cp, obs_kind_gnss_doppler, obs_kind_gnss_pr, obs_kind_radec, &
      obs_kind_range, obs_kind_range_rate, obs_kind_vlbi_delay, obs_kind_vlbi_delay_rate, &
      parse_iso_utc_epoch, prepare_obs_kinematics, shift_radec_obs_time, to_lower_str, wrap_angle_diff_deg
  use apsis_spacecraft_parameters, only: read_spacecraft_parameter_input, &
      resolve_spacecraft_parameters, spacecraft_parameter_input_t, spacecraft_parameters_t
  use apsis_tdm_parser, only: load_obs_ccsds_tdm
  use apsis_time_service, only: calendar_result_t, tai_to_tt, tai_to_utc, &
      tdb_to_tt_geocentric, time_conversion_result_t, tt_to_tai, tt_to_tdb_geocentric, &
      utc_to_calendar, utc_to_tai
  use apsis_time_types, only: epoch_t, make_epoch, time_scale_tdb, time_scale_tt
  implicit none
  private

  integer(ik), parameter :: n_state = 6_ik
  real(rk), parameter :: huber_k = 3.0_rk, huber_floor = 1.0e-4_rk
  real(rk), parameter :: emp_prior_sigma = 1.0e-6_rk
  real(rk), parameter :: spin_axis_prior_sigma_deg = 60.0_rk

  type(apsis_cislunar_model_t), pointer, save :: active_model => null()
  integer(ik), save :: active_np_dyn = 6_ik, active_idx_srp = 0_ik, active_idx_spin = 0_ik, active_idx_emp = 0_ik

  public :: run_apsis_cislunar_od_cli

contains

  subroutine ksg_state_cb(time, position, velocity, acceleration, status)
    real(rk), intent(in) :: time, position(:), velocity(:)
    real(rk), intent(out) :: acceleration(:)
    integer(ik), intent(out) :: status
    call apsis_cislunar_accel(active_model, time, position(1:3), velocity(1:3), &
        acceleration(1:3), status)
  end subroutine ksg_state_cb

  subroutine ksg_var_cb(time, position, velocity, acceleration, status)
    real(rk), intent(in) :: time, position(:), velocity(:)
    real(rk), intent(out) :: acceleration(:)
    integer(ik), intent(out) :: status
    real(rk) :: r(3), v(3), g_mat(3, 3), u_srp(3), helio(6), basis(3, 3), d_spin(3, 2)
    integer(ik) :: k, i0, i1

    r = position(1:3)
    v = velocity(1:3)
    call apsis_cislunar_accel(active_model, time, r, v, acceleration(1:3), status, &
        srp_unit=u_srp, pos_jacobian=g_mat, heliocentric=helio, srp_axis_deriv=d_spin)
    if (status /= 0_ik) return

    do k = 1_ik, active_np_dyn
      i0 = 3_ik * k + 1_ik
      i1 = i0 + 2_ik
      acceleration(i0:i1) = matmul(g_mat, position(i0:i1))
    end do
    if (active_idx_srp > 0_ik) then
      i0 = 3_ik * active_idx_srp + 1_ik
      i1 = i0 + 2_ik
      acceleration(i0:i1) = acceleration(i0:i1) + u_srp
    end if
    if (active_idx_spin > 0_ik) then
      do k = 0_ik, 1_ik
        i0 = 3_ik * (active_idx_spin + k) + 1_ik
        i1 = i0 + 2_ik
        acceleration(i0:i1) = acceleration(i0:i1) + d_spin(:, k + 1_ik)
      end do
    end if
    if (active_idx_emp > 0_ik) then
      basis = sun_rtn_basis(helio)
      do k = 0_ik, 2_ik
        i0 = 3_ik * (active_idx_emp + k) + 1_ik
        i1 = i0 + 2_ik
        acceleration(i0:i1) = acceleration(i0:i1) + basis(:, k + 1_ik)
      end do
    end if
  end subroutine ksg_var_cb

  subroutine run_apsis_cislunar_od_cli(config_path, output_prefix, data_root, gcrs_output_cli)
    character(len=*), intent(in) :: config_path, output_prefix, data_root
    character(len=*), intent(in), optional :: gcrs_output_cli

    character(len=64) :: epoch_utc = '', state_frame = '', ephemeris = '', srp_mode = ''
    character(len=64) :: cutoff_utc = '', initial_state_cutoff_utc = '', gnss_clock_mode = 'polynomial'
    character(len=24) :: empirical_force = 'none'
    character(len=512) :: eop_manifest = '', observation_file = '', station_file = ''
    character(len=512) :: tdm_file = '', gnss_rinex_file = '', gnss_sp3_file = '', gnss_clk_file = ''
    character(len=512) :: srp_source = '', initial_state_source = '', public_parameter_file = ''
    character(len=512) :: time_bias_groups = '', range_bias_groups = '', doppler_bias_groups = ''
    character(len=512) :: vlbi_clock_groups = '', srp_shape_source = '', srp_table_file = '', gcrs_output_file = ''
    real(rk) :: state(6) = 0.0_rk, forecast_days = 7.0_rk, output_step_seconds = 60.0_rk
    real(rk) :: mass_kg = 0.0_rk, srp_area_m2 = 0.0_rk, srp_reflectivity = 0.0_rk
    real(rk) :: srp_area_to_mass_m2_per_kg = 0.0_rk
    real(rk) :: cylinder_length_m = 0.0_rk, cylinder_diameter_m = 0.0_rk
    real(rk) :: spin_axis_ra_deg = -999.0_rk, spin_axis_dec_deg = -999.0_rk
    real(rk) :: spin_axis_prior_ra_sigma_deg = -1.0_rk, spin_axis_prior_dec_sigma_deg = -1.0_rk
    real(rk) :: srp_specular = -1.0_rk, srp_diffuse = -1.0_rk
    real(rk) :: gnss_sigma_pr_m = 1.0_rk, gnss_sigma_cp_m = 0.01_rk, gnss_sigma_doppler_hz = 0.1_rk
    logical :: initial_state_from_arc_observations = .false., estimate_spin_axis = .false.
    logical :: gnss_ionosphere_free = .true., gnss_use_doppler = .true., estimate_gnss_amb = .true.
    namelist /cislunar_od/ epoch_utc, state_frame, state, ephemeris, srp_mode, empirical_force, &
        time_bias_groups, range_bias_groups, doppler_bias_groups, vlbi_clock_groups, &
        gnss_clock_mode, estimate_gnss_amb, tdm_file, gnss_rinex_file, gnss_sp3_file, &
        gnss_clk_file, gnss_ionosphere_free, gnss_use_doppler, gnss_sigma_pr_m, &
        gnss_sigma_cp_m, gnss_sigma_doppler_hz, cylinder_length_m, cylinder_diameter_m, &
        spin_axis_ra_deg, spin_axis_dec_deg, estimate_spin_axis, srp_specular, srp_diffuse, &
        spin_axis_prior_ra_sigma_deg, spin_axis_prior_dec_sigma_deg, &
        srp_shape_source, srp_table_file, &
        mass_kg, srp_area_m2, srp_area_to_mass_m2_per_kg, srp_reflectivity, srp_source, &
        public_parameter_file, eop_manifest, initial_state_source, initial_state_cutoff_utc, &
        initial_state_from_arc_observations, observation_file, station_file, cutoff_utc, &
        forecast_days, output_step_seconds, gcrs_output_file

    type(apsis_cislunar_model_t), target :: model
    type(apsis_station_t), allocatable :: stations(:)
    type(apsis_obs_t), allocatable :: obs(:), extra_obs(:)
    type(apsis_gnss_context_t) :: gnss_ctx
    type(apsis_obs_bias_catalog_t) :: bias_cat
    type(spacecraft_parameter_input_t) :: sc_user, sc_pub
    type(spacecraft_parameters_t) :: sc_res
    integer(ik), allocatable :: fwd_idx(:), bwd_idx(:)
    real(rk), allocatable :: t_fwd(:), t_bwd(:), resid(:), weights(:), h_mat(:,:)
    real(rk), allocatable :: q0_var(:), v0_var(:), fc_targets(:), computed(:,:)
    real(rk), allocatable :: x_cur(:), x_try(:), dx(:), prior_val(:), prior_sig(:), formal_sig(:)
    real(rk), allocatable :: n_mat(:,:), g_vec(:), n_damped(:,:), cov_mat(:,:), diff_buf(:)
    real(rk) :: pos_cov(3, 3), rtn_cov(3, 3), rtn_basis(3, 3)
    real(rk) :: q0(3), v0(3), cr_am0, cost_cur, cost_try, cost_prev
    real(rk) :: lambda, step_pos, step_vel, t_cut_tdb, t_cut_tt
    real(rk) :: fc_span, r_cut(3), v_cut(3), r_bcrs(3), sig_r, sig_t, sig_n, sig_3d
    real(rk) :: rms_range, rms_rr, rms_radec, rms_azel, rms_vlbi, rms_gnss, t_cutoff_lim, t_init_cut, chi2_val
    character(len=64), allocatable :: par_ids(:)
    character(len=512) :: gcrs_dest, sc_msg, err_msg
    type(de442_barycentric_kinematics_receipt_t) :: earth_i
    type(epoch_t) :: tdb_i, tt_i
    type(time_conversion_result_t) :: conv, tai_i, utc_i
    type(calendar_result_t) :: cal
    type(ksg_options_t) :: ksg_opt
    type(ksg_result_t) :: ksg_fwd, ksg_bwd, ksg_fwd_try, ksg_bwd_try, ksg_fc, ksg_iod
    type(angles_iod_result_t) :: iod_res
    logical :: auto_iod_mode
    integer(ik) :: u_in, u_out, ios, n_obs, n_fwd, n_bwd, n_rows, np_dyn, np_tot, m_var, dof_val
    integer(ik) :: idx_srp, idx_spin, idx_emp, n_bias, iter, i, j, k, n_fc, n_fc_valid, n_back, cnt_b
    logical :: ok, converged, exists, srp_on, cyl_on, spin_on, emp_on, has_gnss, epoch_clk, seed_clocks

    inquire(file=trim(output_prefix) // '.solution.json', exist=exists)
    if (exists) call fail_msg('output already exists: ' // trim(output_prefix) // '.solution.json')
    open(newunit=u_in, file=trim(config_path), status='old', action='read', iostat=ios)
    if (ios /= 0) call fail_msg('cannot open config: ' // trim(config_path))
    read(u_in, nml=cislunar_od, iostat=ios)
    close(u_in)
    if (ios /= 0) call fail_msg('failed reading &cislunar_od namelist')
    auto_iod_mode = all(state == 0.0_rk)
    if (auto_iod_mode) then
      if (len_trim(initial_state_source) == 0) initial_state_source = 'auto_gauss_angles_iod'
      if (len_trim(initial_state_cutoff_utc) == 0) initial_state_cutoff_utc = epoch_utc
      initial_state_from_arc_observations = .true.
    end if
    if (len_trim(initial_state_source) == 0 .or. len_trim(initial_state_cutoff_utc) == 0) &
        call fail_msg('initial_state_source and initial_state_cutoff_utc are required')

    gcrs_dest = trim(gcrs_output_file)
    if (present(gcrs_output_cli)) then
      if (len_trim(gcrs_output_cli) > 0) gcrs_dest = trim(gcrs_output_cli)
    end if

    srp_on = (trim(srp_mode) == 'cannonball')
    cyl_on = (trim(srp_mode) == 'spinning-cylinder')
    spin_on = (cyl_on .and. estimate_spin_axis)
    emp_on = (trim(empirical_force) == 'constant-sun-rtn')
    if (estimate_spin_axis .and. .not. cyl_on) &
        call fail_msg('estimate_spin_axis requires srp_mode = spinning-cylinder')
    if (.not. srp_on .and. .not. cyl_on .and. trim(srp_mode) /= 'off') &
        call fail_msg('invalid srp_mode: ' // trim(srp_mode))

    if (srp_area_to_mass_m2_per_kg > 0.0_rk) then
      cr_am0 = max(srp_reflectivity, 1.0_rk) * srp_area_to_mass_m2_per_kg
    else
      sc_user%mass_kg = mass_kg
      sc_user%srp_area_m2 = srp_area_m2
      sc_user%reflectivity = srp_reflectivity
      sc_user%source = trim(srp_source)
      sc_pub = spacecraft_parameter_input_t()
      if (len_trim(public_parameter_file) > 0) then
        call read_spacecraft_parameter_input(trim(public_parameter_file), sc_pub, ok, sc_msg)
        if (.not. ok) call fail_msg(trim(sc_msg))
      end if
      sc_res = resolve_spacecraft_parameters(sc_user, sc_pub)
      if (.not. sc_res%valid) call fail_msg(trim(sc_res%problem))
      cr_am0 = sc_res%reflectivity%value * (sc_res%srp_area_m2%value / sc_res%mass_kg%value)
    end if

    call apsis_cislunar_load(model, data_root, ephemeris, eop_manifest, epoch_utc, srp_on, cr_am0, ok)
    if (.not. ok) call fail_msg('cislunar model load failed')
    if (cyl_on) then
      if (len_trim(srp_table_file) > 0) then
        call load_spinning_srp_table(model, srp_table_file, mass_kg, &
            spin_axis_ra_deg, spin_axis_dec_deg, 1.0_rk)
      else
        call configure_spinning_cylinder_srp(model, cylinder_length_m, cylinder_diameter_m, mass_kg, &
            spin_axis_ra_deg, spin_axis_dec_deg, srp_specular, srp_diffuse, 1.0_rk)
      end if
    end if
    model%include_empirical = emp_on
    if (.not. auto_iod_mode) then
      call apsis_cislunar_initial_state(model, state_frame, state, q0, v0)
    end if

    if (len_trim(station_file) > 0) then
      call load_stations_unified_csv(station_file, stations)
    else
      allocate(stations(0))
    end if
    allocate(obs(0))
    if (len_trim(observation_file) > 0) then
      call load_obs_unified_csv(observation_file, stations, extra_obs)
      call append_apsis_obs(obs, extra_obs)
    end if
    if (len_trim(tdm_file) > 0) then
      call load_obs_ccsds_tdm(tdm_file, stations, extra_obs, ok, err_msg)
      if (.not. ok) call fail_msg(trim(err_msg))
      call append_apsis_obs(obs, extra_obs)
    end if
    if (len_trim(gnss_rinex_file) > 0) then
      call load_obs_native_rinex3(gnss_rinex_file, gnss_ionosphere_free, gnss_use_doppler, &
          gnss_sigma_pr_m, gnss_sigma_cp_m, gnss_sigma_doppler_hz, extra_obs, ok, err_msg)
      if (.not. ok) call fail_msg(trim(err_msg))
      call append_apsis_obs(obs, extra_obs)
    end if
    n_obs = size(obs, kind=ik)
    if (n_obs < 3_ik) call fail_msg('too few observations')

    has_gnss = any(obs%kind >= obs_kind_gnss_pr)
    gnss_ctx = apsis_gnss_context_t()
    if (has_gnss) then
      call load_apsis_gnss_context(gnss_sp3_file, gnss_clk_file, gnss_ctx, ok, err_msg)
      if (.not. ok) call fail_msg(trim(err_msg))
    end if

    call prepare_obs_kinematics(obs, stations, obs_frame_bcrs_rel, model%eop%table, &
        model%ephemeris%value, model%tdb_start, .false., n_rows)

    if (auto_iod_mode) then
      call angles_iod_from_apsis_obs(obs, n_obs, model%earth_gm, model%eop%table, iod_res, &
          min_radius_m=6378136.3_rk, max_radius_m=2.0e9_rk)
      if (.not. iod_res%valid) then
        call fail_msg('initial state not provided and auto angles-only IOD failed: ' // trim(iod_res%message))
      end if
      if (abs(iod_res%epoch_s) > 1.0e-6_rk) then
        ksg_opt%step_seconds = 60.0_rk
        ksg_opt%order = 14_ik
        ksg_opt%compensated = .true.
        model%include_empirical = .false.
        active_model => model
        call ksg_propagate(iod_res%epoch_s, iod_res%position_m, iod_res%velocity_m_per_s, &
            0.0_rk, ksg_state_cb, ksg_opt, ksg_iod)
        nullify(active_model)
        model%include_empirical = emp_on
        if (.not. ksg_iod%valid .or. ksg_iod%status /= ksg_status_ok) then
          call fail_msg('auto angles-only IOD succeeded, but propagation back to epoch_utc failed')
        end if
        q0 = ksg_iod%final_position
        v0 = ksg_iod%final_velocity
      else
        q0 = iod_res%position_m
        v0 = iod_res%velocity_m_per_s
      end if
      write(output_unit, '(A,3(1X,I0),A,ES12.5,A,ES12.5,A,I0)') &
          'AUTO_IOD source=gauss_angles_iod obs_idx=', iod_res%triplet_obs_indices, &
          ' r0_m=', norm2(q0), ' v0_m_s=', norm2(v0), &
          ' refine_iters=', iod_res%refine_iterations_used
    end if

    ! Causal cutoff checks
    if (len_trim(cutoff_utc) > 0) then
      t_cutoff_lim = utc_to_tdb_offset(model, cutoff_utc)
      if (obs(n_obs)%t_s > t_cutoff_lim + 1.0e-6_rk) &
          call fail_msg('observations contain epochs after cutoff_utc')
    else
      t_cutoff_lim = obs(n_obs)%t_s
    end if
    t_init_cut = utc_to_tdb_offset(model, initial_state_cutoff_utc)
    if (t_init_cut > obs(n_obs)%t_s + 1.0e-6_rk) &
        call fail_msg('initial_state_cutoff_utc is after last observation')
    if (.not. initial_state_from_arc_observations .and. t_init_cut > obs(1)%t_s + 1.0e-6_rk) &
        call fail_msg('initial_state_cutoff_utc is after first observation without initial_state_from_arc_observations')

    call build_obs_bias_catalog(obs, range_bias_groups, doppler_bias_groups, time_bias_groups, &
        vlbi_clock_groups, gnss_clock_mode, estimate_gnss_amb, bias_cat)
    epoch_clk = (to_lower_str(trim(adjustl(gnss_clock_mode))) == 'epoch')

    ! Assemble dynamic + measurement nuisance parameter catalog
    np_dyn = n_state
    idx_srp = 0_ik; idx_spin = 0_ik; idx_emp = 0_ik
    if (srp_on .or. cyl_on) then
      np_dyn = np_dyn + 1_ik; idx_srp = np_dyn
    end if
    if (spin_on) then
      idx_spin = np_dyn + 1_ik
      np_dyn = np_dyn + 2_ik
    end if
    if (emp_on) then
      idx_emp = np_dyn + 1_ik
      np_dyn = np_dyn + 3_ik
    end if
    n_bias = bias_cat%n_params
    np_tot = np_dyn + n_bias

    allocate(par_ids(np_tot), x_cur(np_tot), x_try(np_tot), dx(np_tot), prior_val(np_tot), &
        prior_sig(np_tot), formal_sig(np_tot), n_mat(np_tot, np_tot), g_vec(np_tot), &
        n_damped(np_tot, np_tot), cov_mat(np_tot, np_tot))
    par_ids = ''
    par_ids(1:6) = ['state.rx_m        ', 'state.ry_m        ', 'state.rz_m        ', &
                    'state.vx_m_per_s  ', 'state.vy_m_per_s  ', 'state.vz_m_per_s  ']
    x_cur = 0.0_rk; prior_val = 0.0_rk; prior_sig = 0.0_rk
    x_cur(1:3) = q0; x_cur(4:6) = v0
    if (srp_on) then
      par_ids(idx_srp) = 'srp.cr_area_to_mass_m2_per_kg'
      x_cur(idx_srp) = cr_am0; prior_val(idx_srp) = cr_am0; prior_sig(idx_srp) = max(abs(cr_am0), 1.0e-4_rk)
    else if (cyl_on) then
      par_ids(idx_srp) = 'srp.cylinder_scale'
      x_cur(idx_srp) = 1.0_rk; prior_val(idx_srp) = 1.0_rk; prior_sig(idx_srp) = 1.0_rk
    end if
    if (spin_on) then
      par_ids(idx_spin) = 'srp.spin_axis_ra_deg'
      par_ids(idx_spin + 1_ik) = 'srp.spin_axis_dec_deg'
      x_cur(idx_spin) = spin_axis_ra_deg
      x_cur(idx_spin + 1_ik) = spin_axis_dec_deg
      prior_val(idx_spin) = spin_axis_ra_deg
      prior_val(idx_spin + 1_ik) = spin_axis_dec_deg
      prior_sig(idx_spin) = merge(spin_axis_prior_ra_sigma_deg, spin_axis_prior_sigma_deg, &
          spin_axis_prior_ra_sigma_deg > 0.0_rk)
      prior_sig(idx_spin + 1_ik) = merge(spin_axis_prior_dec_sigma_deg, spin_axis_prior_sigma_deg, &
          spin_axis_prior_dec_sigma_deg > 0.0_rk)
    end if
    if (emp_on) then
      par_ids(idx_emp:idx_emp+2_ik) = ['emp.sun_r_m_s2', 'emp.sun_t_m_s2', 'emp.sun_n_m_s2']
      prior_sig(idx_emp:idx_emp+2_ik) = emp_prior_sigma
    end if
    do j = 1_ik, n_bias
      par_ids(np_dyn + j) = bias_cat%par_ids(j)
      x_cur(np_dyn + j) = bias_cat%prior_val(j)
      prior_val(np_dyn + j) = bias_cat%prior_val(j)
      prior_sig(np_dyn + j) = bias_cat%prior_sig(j)
    end do
    active_np_dyn = np_dyn; active_idx_srp = idx_srp; active_idx_spin = idx_spin; active_idx_emp = idx_emp

    ! Partition observations backward (t < 0) and forward (t >= 0) relative to epoch_utc
    n_bwd = count(obs%t_s < 0.0_rk, kind=ik)
    n_fwd = n_obs - n_bwd
    allocate(bwd_idx(n_bwd), fwd_idx(n_fwd), t_bwd(n_bwd), t_fwd(n_fwd))
    j = 0_ik
    do i = n_bwd, 1_ik, -1_ik
      j = j + 1_ik; bwd_idx(j) = i; t_bwd(j) = obs(i)%t_s
    end do
    do i = 1_ik, n_fwd
      fwd_idx(i) = n_bwd + i; t_fwd(i) = obs(n_bwd + i)%t_s
    end do

    m_var = 3_ik * (1_ik + np_dyn)
    allocate(q0_var(m_var), v0_var(m_var), resid(n_rows), weights(n_rows), h_mat(n_rows, np_tot), &
        computed(2, n_obs))
    ksg_opt%step_seconds = 60.0_rk; ksg_opt%order = 14_ik; ksg_opt%compensated = .true.
    lambda = 1.0e-5_rk; converged = .false.
    active_model => model

    call eval_cislunar_arc(model, x_cur, np_dyn, np_tot, idx_srp, idx_spin, idx_emp, srp_on, cyl_on, &
        spin_on, emp_on, prior_val, prior_sig, obs, bias_cat, gnss_ctx, epoch_clk, bwd_idx, fwd_idx, &
        t_bwd, t_fwd, ksg_opt, q0_var, v0_var, ksg_bwd, ksg_fwd, computed, resid, weights, h_mat, cost_cur)

    seed_clocks = .false.
    if (n_bias > 0_ik) then
      if (any(bias_cat%kinds == bias_kind_gnss_clk0) .or. any(bias_cat%kinds == bias_kind_vlbi_clock)) then
        allocate(diff_buf(n_obs))
        do k = 1_ik, n_bias
          if (bias_cat%kinds(k) /= bias_kind_gnss_clk0 .and. &
              bias_cat%kinds(k) /= bias_kind_vlbi_clock) cycle
          cnt_b = 0_ik
          do i = 1_ik, n_obs
            if (bias_cat%obs_b1(i) /= k) cycle
            if (bias_cat%kinds(k) == bias_kind_gnss_clk0 .and. obs(i)%kind /= obs_kind_gnss_pr) cycle
            if (bias_cat%kinds(k) == bias_kind_vlbi_clock .and. obs(i)%kind /= obs_kind_vlbi_delay) cycle
            cnt_b = cnt_b + 1_ik
            diff_buf(cnt_b) = obs(i)%val(1) - computed(1, i)
          end do
          if (cnt_b > 0_ik) then
            x_cur(np_dyn + k) = sum(diff_buf(1:cnt_b)) / real(cnt_b, rk)
            seed_clocks = .true.
          end if
        end do
        deallocate(diff_buf)
        if (seed_clocks) then
          call eval_cislunar_arc(model, x_cur, np_dyn, np_tot, idx_srp, idx_spin, idx_emp, srp_on, cyl_on, &
              spin_on, emp_on, prior_val, prior_sig, obs, bias_cat, gnss_ctx, epoch_clk, bwd_idx, fwd_idx, &
              t_bwd, t_fwd, ksg_opt, q0_var, v0_var, ksg_bwd, ksg_fwd, computed, resid, weights, h_mat, cost_cur)
        end if
      end if
    end if

    do iter = 1_ik, 30_ik
      n_mat(1:np_tot, 1:np_tot) = 0.0_rk
      g_vec(1:np_tot) = 0.0_rk
      do i = 1_ik, n_rows
        n_mat(1:np_tot, 1:np_tot) = n_mat(1:np_tot, 1:np_tot) + weights(i) * &
            spread(h_mat(i, 1:np_tot), 2, np_tot) * spread(h_mat(i, 1:np_tot), 1, np_tot)
        g_vec(1:np_tot) = g_vec(1:np_tot) + weights(i) * resid(i) * h_mat(i, 1:np_tot)
      end do
      do j = 7_ik, np_tot
        if (prior_sig(j) > 0.0_rk) then
          n_mat(j, j) = n_mat(j, j) + 1.0_rk / (prior_sig(j) ** 2)
          g_vec(j) = g_vec(j) - (x_cur(j) - prior_val(j)) / (prior_sig(j) ** 2)
        end if
      end do

      do n_back = 1_ik, 10_ik
        n_damped(1:np_tot, 1:np_tot) = n_mat(1:np_tot, 1:np_tot)
        do j = 1_ik, np_tot
          n_damped(j, j) = n_damped(j, j) * (1.0_rk + lambda) + lambda * 1.0e-12_rk
        end do
        call solve_spd(n_damped(1:np_tot, 1:np_tot), g_vec(1:np_tot), dx(1:np_tot), ok)
        if (.not. ok) then
          lambda = lambda * 10.0_rk; cycle
        end if
        x_try = x_cur + dx
        if (srp_on .or. cyl_on) x_try(idx_srp) = max(0.0_rk, x_try(idx_srp))
        if (spin_on) x_try(idx_spin + 1_ik) = max(-89.5_rk, min(89.5_rk, x_try(idx_spin + 1_ik)))
        call eval_cislunar_arc(model, x_try, np_dyn, np_tot, idx_srp, idx_spin, idx_emp, srp_on, cyl_on, &
            spin_on, emp_on, prior_val, prior_sig, obs, bias_cat, gnss_ctx, epoch_clk, bwd_idx, fwd_idx, &
            t_bwd, t_fwd, ksg_opt, q0_var, v0_var, ksg_bwd_try, ksg_fwd_try, computed, resid, weights, h_mat, cost_try)
        if (cost_try <= cost_cur) then
          cost_prev = cost_cur; x_cur = x_try; cost_cur = cost_try
          ksg_bwd = ksg_bwd_try; ksg_fwd = ksg_fwd_try
          lambda = max(lambda * 0.2_rk, 1.0e-12_rk)
          exit
        else
          lambda = lambda * 10.0_rk
          cost_prev = cost_cur
        end if
      end do

      step_pos = norm2(dx(1:3)); step_vel = norm2(dx(4:6))
      call compute_rms_by_kind(obs, computed, rms_range, rms_rr, rms_radec, rms_azel, rms_vlbi, rms_gnss)
      write(output_unit, '(A,I2,A,ES10.3,A,ES10.3,A,ES10.3,A,ES10.3)') 'Cislunar OD iter ', iter, &
          ' range_rms_m=', rms_range, ' radec_rms_arcsec=', rms_radec, &
          ' dpos_m=', step_pos, ' dvel=', step_vel
      write(output_unit, '(A,ES12.5,A,ES10.3,A,I0)') &
          '[detail]   cost=', cost_cur, ' lambda=', lambda, ' n_obs=', n_obs
      if (srp_on) then
        write(output_unit, '(A,3(F16.3,","),2(F12.4,","),F12.4,A,ES11.4)') &
            '[detail]   state=[', x_cur(1:6), '] cr_am=', x_cur(idx_srp)
      else if (spin_on) then
        write(output_unit, '(A,3(F16.3,","),2(F12.4,","),F12.4,A,F8.4,A,F7.2,A,F7.2,A)') &
            '[detail]   state=[', x_cur(1:6), '] scale=', x_cur(idx_srp), &
            ' spin=(', modulo(x_cur(idx_spin), 360.0_rk), ',', x_cur(idx_spin + 1_ik), ')'
      else
        write(output_unit, '(A,3(F16.3,","),2(F12.4,","),F12.4,A)') &
            '[detail]   state=[', x_cur(1:6), ']'
      end if
      flush(output_unit)
      if ((step_pos < 1.0e-3_rk .and. step_vel < 1.0e-6_rk) .or. &
          (abs(cost_prev - cost_cur) / max(1.0_rk, cost_cur) < 1.0e-7_rk .and. step_pos < 1.0e-2_rk)) then
        converged = .true.; exit
      end if
    end do

    if (.not. converged) then
      write(error_unit, '(A)') 'Apsis Cislunar OD did not converge (exit 3)'
      stop 3
    end if

    ! Final formal covariance C = (H^T W H + P_0^-1)^-1
    n_mat(1:np_tot, 1:np_tot) = 0.0_rk
    do i = 1_ik, n_rows
      n_mat(1:np_tot, 1:np_tot) = n_mat(1:np_tot, 1:np_tot) + weights(i) * &
          spread(h_mat(i, 1:np_tot), 2, np_tot) * spread(h_mat(i, 1:np_tot), 1, np_tot)
    end do
    do j = 7_ik, np_tot
      if (prior_sig(j) > 0.0_rk) n_mat(j, j) = n_mat(j, j) + 1.0_rk / (prior_sig(j) ** 2)
    end do
    call invert_spd(n_mat(1:np_tot, 1:np_tot), cov_mat(1:np_tot, 1:np_tot), ok)
    if (.not. ok) call fail_msg('covariance inversion failed')
    formal_sig = 0.0_rk
    do j = 1_ik, np_tot; formal_sig(j) = sqrt(max(0.0_rk, cov_mat(j, j))); end do
    chi2_val = sum(weights * resid * resid)
    dof_val = max(1_ik, n_rows - np_tot)

    ! Ensure model parameters match final accepted x_cur before writing & post-OD forecast
    if (srp_on) model%srp_cr_area_over_mass = x_cur(idx_srp)
    if (cyl_on) model%srp_cylinder_scale = x_cur(idx_srp)
    if (spin_on) then
      x_cur(idx_spin) = modulo(x_cur(idx_spin), 360.0_rk)
      call set_spinning_cylinder_axis(model, x_cur(idx_spin), x_cur(idx_spin + 1_ik))
    end if
    if (emp_on) model%emp_sun_rtn = x_cur(idx_emp:idx_emp + 2_ik)

    ! Write solution JSON + residuals CSV
    call write_cislunar_solution_json(output_prefix, epoch_utc, initial_state_cutoff_utc, &
        initial_state_source, srp_mode, empirical_force, par_ids, x_cur, formal_sig, &
        cov_mat, np_tot, n_obs, n_rows, chi2_val, dof_val, rms_range, rms_rr, rms_radec, &
        rms_azel, rms_vlbi, rms_gnss)
    call write_cislunar_residuals_csv(output_prefix, obs, stations, computed)

    ! Post-OD forecast + RTN formal 1-sigma covariance propagation from last observation cutoff
    if (n_fwd > 0_ik) then
      t_cut_tdb = obs(n_obs)%t_s
      r_cut = ksg_fwd%target_positions(1:3, n_fwd)
      v_cut = ksg_fwd%target_velocities(1:3, n_fwd)
      q0_var = ksg_fwd%target_positions(:, n_fwd)
      v0_var = ksg_fwd%target_velocities(:, n_fwd)
    else
      t_cut_tdb = 0.0_rk
      r_cut = x_cur(1:3); v_cut = x_cur(4:6)
    end if
    tdb_i = make_epoch(model%tdb_start%jd%part1, &
        model%tdb_start%jd%part2 + t_cut_tdb / 86400.0_rk, time_scale_tdb)
    conv = tdb_to_tt_geocentric(tdb_i)
    t_cut_tt = ((conv%epoch%jd%part1 - model%tt_start%jd%part1) + &
        (conv%epoch%jd%part2 - model%tt_start%jd%part2)) * 86400.0_rk

    fc_span = forecast_days * 86400.0_rk
    n_fc = int(nint(fc_span / output_step_seconds), ik) + 1_ik
    allocate(fc_targets(n_fc))
    do i = 1_ik, n_fc
      tt_i = make_epoch(model%tt_start%jd%part1, &
          model%tt_start%jd%part2 + (t_cut_tt + real(i - 1_ik, rk) * output_step_seconds) / 86400.0_rk, &
          time_scale_tt)
      conv = tt_to_tdb_geocentric(tt_i)
      fc_targets(i) = ((conv%epoch%jd%part1 - model%tdb_start%jd%part1) + &
          (conv%epoch%jd%part2 - model%tdb_start%jd%part2)) * 86400.0_rk
    end do
    call ksg_propagate_targets(t_cut_tdb, q0_var, v0_var, fc_targets, ksg_var_cb, ksg_opt, ksg_fc)
    if (ksg_fc%valid) then
      n_fc_valid = n_fc
    else if (ksg_fc%status == ksg_status_rhs_failed .and. ksg_fc%completed_targets >= 1_ik) then
      n_fc_valid = ksg_fc%completed_targets
      write(output_unit, '(A,I0,A,I0,A)') &
          'Apsis Cislunar post-OD forecast stopped early (impact or force boundary) after ', &
          n_fc_valid, '/', n_fc, ' points'
      flush(output_unit)
    else
      call fail_msg('post-OD forecast failed')
    end if

    open(newunit=u_out, file=trim(output_prefix) // '.forecast.csv', status='new', action='write')
    write(u_out, '(A)') '# Apsis Cislunar post-OD forecast (KSG14/60s, BCRS + formal RTN sigma)'
    write(u_out, '(A)') 'utc,lead_s,rx_m,ry_m,rz_m,ux_m_s,uy_m_s,uz_m_s,bcrs_x_m,bcrs_y_m,bcrs_z_m,sigma_r_m,sigma_t_m,sigma_n_m,sigma_3d_m'
    do i = 1_ik, n_fc_valid
      tt_i = make_epoch(model%tt_start%jd%part1, &
          model%tt_start%jd%part2 + (t_cut_tt + real(i - 1_ik, rk) * output_step_seconds) / 86400.0_rk, &
          time_scale_tt)
      tai_i = tt_to_tai(tt_i); utc_i = tai_to_utc(tai_i%epoch); cal = utc_to_calendar(utc_i%epoch, 3_ik)
      tdb_i = make_epoch(model%tdb_start%jd%part1, model%tdb_start%jd%part2 + fc_targets(i) / 86400.0_rk, time_scale_tdb)
      earth_i = model%ephemeris%value%earth_kinematics_at(tdb_i)
      r_bcrs = earth_i%position_m + ksg_fc%target_positions(1:3, i)
      call compute_fc_rtn_sigma(ksg_fc%target_positions(:, i), ksg_fc%target_velocities(1:3, i), &
          cov_mat(1:np_dyn, 1:np_dyn), np_dyn, sig_r, sig_t, sig_n, sig_3d)
      write(u_out, '(I4.4,"-",I2.2,"-",I2.2,"T",I2.2,":",I2.2,":",I2.2,".",I3.3,",",F0.3,13(",",ES24.16E3))') &
          cal%year, cal%month, cal%day, cal%hour, cal%minute, cal%second, cal%fraction, &
          real(i - 1_ik, rk) * output_step_seconds, ksg_fc%target_positions(1:3, i), &
          ksg_fc%target_velocities(1:3, i), r_bcrs, sig_r, sig_t, sig_n, sig_3d
    end do
    close(u_out)

    if (len_trim(gcrs_dest) > 0) then
      call export_cislunar_gcrs_csv(model, gcrs_dest, t_cut_tt, output_step_seconds, fc_targets(1:n_fc_valid), &
          ksg_fc%target_positions(1:3, 1:n_fc_valid), ksg_fc%target_velocities(1:3, 1:n_fc_valid))
    end if
    nullify(active_model)
    write(output_unit, '(A,ES10.3,A,ES10.3,A,I0)') 'Apsis Cislunar OD complete: range_rms_m=', &
        rms_range, ' radec_rms_arcsec=', rms_radec, ' forecast_points=', n_fc_valid
  end subroutine run_apsis_cislunar_od_cli

  subroutine eval_cislunar_arc(model, x, np_dyn, np_tot, idx_srp, idx_spin, idx_emp, srp_on, cyl_on, &
      spin_on, emp_on, prior_val, prior_sig, obs, bias_cat, gnss_ctx, epoch_clk, bwd_idx, fwd_idx, &
      t_bwd, t_fwd, ksg_opt, q0_var, v0_var, ksg_bwd, ksg_fwd, computed, resid, weights, h_mat, cost)
    type(apsis_cislunar_model_t), intent(inout) :: model
    real(rk), intent(in) :: x(:), prior_val(:), prior_sig(:), t_bwd(:), t_fwd(:)
    integer(ik), intent(in) :: np_dyn, np_tot, idx_srp, idx_spin, idx_emp
    integer(ik), intent(in) :: bwd_idx(:), fwd_idx(:)
    type(apsis_obs_t), intent(inout) :: obs(:)
    type(apsis_obs_bias_catalog_t), intent(in) :: bias_cat
    type(apsis_gnss_context_t), intent(in) :: gnss_ctx
    logical, intent(in) :: epoch_clk
    type(ksg_options_t), intent(in) :: ksg_opt
    real(rk), intent(inout) :: q0_var(:), v0_var(:)
    type(ksg_result_t), intent(out) :: ksg_bwd, ksg_fwd
    real(rk), intent(out) :: computed(:,:), resid(:), weights(:), h_mat(:,:), cost
    logical, intent(in) :: srp_on, cyl_on, spin_on, emp_on

    integer(ik) :: idx, k, j, obs_i, row_i, n_bwd, n_fwd, i0, acc_status, b3, r_local, n_bias, n_rows
    real(rk) :: r_sat(3), v_sat(3), a_sat(3), phi_r(3, np_dyn), phi_v(3, np_dyn), w_out, loss_out, z, tb_s
    real(rk), allocatable :: h_bias(:,:), sigma_vec(:), resid_hub(:), w_inv(:)
    type(apsis_obs_t) :: obs_eval_rec
    type(apsis_obs_eval_t) :: eval_out

    n_bias = bias_cat%n_params
    n_rows = size(resid, kind=ik)
    allocate(h_bias(2, max(1_ik, n_bias)), sigma_vec(n_rows), resid_hub(n_rows), w_inv(n_rows))

    q0_var = 0.0_rk; v0_var = 0.0_rk
    q0_var(1:3) = x(1:3); v0_var(1:3) = x(4:6)
    do k = 1_ik, 3_ik
      q0_var(3_ik * k + k) = 1.0_rk
      v0_var(3_ik * (k + 3_ik) + k) = 1.0_rk
    end do
    if (srp_on) model%srp_cr_area_over_mass = x(idx_srp)
    if (cyl_on) model%srp_cylinder_scale = x(idx_srp)
    if (spin_on) call set_spinning_cylinder_axis(model, x(idx_spin), x(idx_spin + 1_ik))
    if (emp_on) model%emp_sun_rtn = x(idx_emp:idx_emp + 2_ik)

    n_bwd = size(bwd_idx, kind=ik)
    n_fwd = size(fwd_idx, kind=ik)
    if (n_bwd > 0_ik) then
      call ksg_propagate_targets(0.0_rk, q0_var, v0_var, t_bwd, ksg_var_cb, ksg_opt, ksg_bwd)
      if (.not. ksg_bwd%valid) call fail_msg('backward variational propagation failed')
    end if
    if (n_fwd > 0_ik) then
      call ksg_propagate_targets(0.0_rk, q0_var, v0_var, t_fwd, ksg_var_cb, ksg_opt, ksg_fwd)
      if (.not. ksg_fwd%valid) call fail_msg('forward variational propagation failed')
    end if

    cost = 0.0_rk
    h_mat = 0.0_rk
    do idx = 1_ik, n_bwd + n_fwd
      if (idx <= n_bwd) then
        obs_i = bwd_idx(n_bwd - idx + 1_ik); k = n_bwd - idx + 1_ik
        r_sat = ksg_bwd%target_positions(1:3, k); v_sat = ksg_bwd%target_velocities(1:3, k)
        do j = 1_ik, np_dyn
          i0 = 3_ik * j + 1_ik
          phi_r(:, j) = ksg_bwd%target_positions(i0:i0 + 2_ik, k)
          phi_v(:, j) = ksg_bwd%target_velocities(i0:i0 + 2_ik, k)
        end do
      else
        k = idx - n_bwd; obs_i = fwd_idx(k)
        r_sat = ksg_fwd%target_positions(1:3, k); v_sat = ksg_fwd%target_velocities(1:3, k)
        do j = 1_ik, np_dyn
          i0 = 3_ik * j + 1_ik
          phi_r(:, j) = ksg_fwd%target_positions(i0:i0 + 2_ik, k)
          phi_v(:, j) = ksg_fwd%target_velocities(i0:i0 + 2_ik, k)
        end do
      end if

      call apsis_cislunar_accel(model, obs(obs_i)%t_s, r_sat, v_sat, a_sat, acc_status)
      if (acc_status /= 0_ik) call fail_msg('acceleration failed at obs')

      obs_eval_rec = obs(obs_i)
      if (n_bias > 0_ik) then
        b3 = bias_cat%obs_b3(obs_i)
        if (b3 > 0_ik .and. obs(obs_i)%kind == obs_kind_radec) then
          tb_s = x(np_dyn + b3)
          call shift_radec_obs_time(obs_eval_rec, tb_s, model%eop%table, r_sat, v_sat, a_sat, phi_r, phi_v)
        end if
      end if

      call eval_apsis_obs(obs_eval_rec, obs_frame_bcrs_rel, model%eop%table, &
          model%ephemeris%value, model%earth_gm, r_sat, v_sat, a_sat, eval_out, gnss_ctx)
      if (n_bias > 0_ik) then
        call apply_obs_biases(obs_eval_rec, obs_i, bias_cat, x(np_dyn + 1_ik:np_tot), eval_out, h_bias)
      else
        h_bias = 0.0_rk
      end if
      computed(:, obs_i) = eval_out%computed

      do r_local = 1_ik, obs(obs_i)%n_rows
        row_i = obs(obs_i)%first_row + r_local - 1_ik
        resid(row_i) = eval_out%resid(r_local)
        sigma_vec(row_i) = obs(obs_i)%sigma(r_local)
        do j = 1_ik, np_dyn
          h_mat(row_i, j) = dot_product(eval_out%h_r(r_local, :), phi_r(:, j)) + &
                            dot_product(eval_out%h_v(r_local, :), phi_v(:, j))
        end do
        if (n_bias > 0_ik) h_mat(row_i, np_dyn + 1_ik:np_tot) = h_bias(r_local, 1:n_bias)
      end do
    end do

    resid_hub = resid
    w_inv = 1.0_rk / (sigma_vec * sigma_vec)
    if (epoch_clk) call apply_gnss_epoch_clock_resid(obs, w_inv, resid_hub)
    do row_i = 1_ik, n_rows
      z = abs(resid_hub(row_i)) / sigma_vec(row_i)
      call huber_weight_and_loss(z, huber_k, huber_floor, sigma_vec(row_i), w_out, loss_out)
      weights(row_i) = w_out
      cost = cost + loss_out
    end do
    if (epoch_clk) call apply_gnss_epoch_clock_schur(obs, weights, resid, h_mat, np_tot)
    deallocate(h_bias, sigma_vec, resid_hub, w_inv)

    do j = 7_ik, np_tot
      if (prior_sig(j) > 0.0_rk) cost = cost + 0.5_rk * ((x(j) - prior_val(j)) / prior_sig(j)) ** 2
    end do
  end subroutine eval_cislunar_arc

  subroutine compute_fc_rtn_sigma(q_vec, v_vec, cov, np_dyn, sig_r, sig_t, sig_n, sig_3d)
    real(rk), intent(in) :: q_vec(:), v_vec(3), cov(:,:)
    integer(ik), intent(in) :: np_dyn
    real(rk), intent(out) :: sig_r, sig_t, sig_n, sig_3d
    real(rk) :: phi(3, np_dyn), p_xyz(3, 3), rtn(3, 3), p_rtn(3, 3), h(3), r_u(3), n_u(3), t_u(3)
    integer(ik) :: j, i0
    do j = 1_ik, np_dyn
      i0 = 3_ik * j + 1_ik
      phi(:, j) = q_vec(i0:i0 + 2_ik)
    end do
    p_xyz = matmul(phi, matmul(cov(1:np_dyn, 1:np_dyn), transpose(phi)))
    r_u = q_vec(1:3) / norm2(q_vec(1:3))
    h = cross3_vec(q_vec(1:3), v_vec)
    n_u = h / norm2(h)
    t_u = cross3_vec(n_u, r_u)
    rtn(:, 1) = r_u; rtn(:, 2) = t_u; rtn(:, 3) = n_u
    p_rtn = matmul(transpose(rtn), matmul(p_xyz, rtn))
    sig_r = sqrt(max(0.0_rk, p_rtn(1, 1)))
    sig_t = sqrt(max(0.0_rk, p_rtn(2, 2)))
    sig_n = sqrt(max(0.0_rk, p_rtn(3, 3)))
    sig_3d = sqrt(max(0.0_rk, p_rtn(1, 1) + p_rtn(2, 2) + p_rtn(3, 3)))
  end subroutine compute_fc_rtn_sigma

  subroutine compute_rms_by_kind(obs, computed, r_rng, r_rr, r_ra, r_az, r_vlbi, r_gnss)
    type(apsis_obs_t), intent(in) :: obs(:)
    real(rk), intent(in) :: computed(:,:)
    real(rk), intent(out) :: r_rng, r_rr, r_ra, r_az, r_vlbi, r_gnss
    integer(ik) :: i, nr, nrr, nra, naz, nvl, ngn
    real(rk) :: sr, srr, sra, saz, svl, sgn, d1, d2
    nr = 0; nrr = 0; nra = 0; naz = 0; nvl = 0; ngn = 0
    sr = 0.0_rk; srr = 0.0_rk; sra = 0.0_rk; saz = 0.0_rk; svl = 0.0_rk; sgn = 0.0_rk
    do i = 1_ik, size(obs, kind=ik)
      select case (obs(i)%kind)
      case (obs_kind_range)
        nr = nr + 1; sr = sr + (obs(i)%val(1) - computed(1, i)) ** 2
      case (obs_kind_range_rate)
        nrr = nrr + 1; srr = srr + (obs(i)%val(1) - computed(1, i)) ** 2
      case (obs_kind_radec)
        nra = nra + 2
        d1 = wrap_angle_diff_deg(obs(i)%val(1), computed(1, i)) * cos(obs(i)%val(2) * apsis_deg_to_rad) * 3600.0_rk
        d2 = (obs(i)%val(2) - computed(2, i)) * 3600.0_rk
        sra = sra + d1 * d1 + d2 * d2
      case (obs_kind_azel)
        naz = naz + 2
        d1 = wrap_angle_diff_deg(obs(i)%val(1), computed(1, i)) * cos(obs(i)%val(2) * apsis_deg_to_rad) * 3600.0_rk
        d2 = (obs(i)%val(2) - computed(2, i)) * 3600.0_rk
        saz = saz + d1 * d1 + d2 * d2
      case (obs_kind_vlbi_delay)
        nvl = nvl + 1; svl = svl + (obs(i)%val(1) - computed(1, i)) ** 2
      case (obs_kind_gnss_pr, obs_kind_gnss_cp)
        ngn = ngn + 1; sgn = sgn + (obs(i)%val(1) - computed(1, i)) ** 2
      end select
    end do
    r_rng = merge(sqrt(sr / real(nr, rk)), 0.0_rk, nr > 0)
    r_rr = merge(sqrt(srr / real(nrr, rk)), 0.0_rk, nrr > 0)
    r_ra = merge(sqrt(sra / real(nra, rk)), 0.0_rk, nra > 0)
    r_az = merge(sqrt(saz / real(naz, rk)), 0.0_rk, naz > 0)
    r_vlbi = merge(sqrt(svl / real(nvl, rk)), 0.0_rk, nvl > 0)
    r_gnss = merge(sqrt(sgn / real(ngn, rk)), 0.0_rk, ngn > 0)
  end subroutine compute_rms_by_kind

  real(rk) function utc_to_tdb_offset(model, utc_str) result(t_s)
    type(apsis_cislunar_model_t), intent(in) :: model
    character(len=*), intent(in) :: utc_str
    type(time_conversion_result_t) :: c
    c = parse_iso_utc_epoch(utc_str)
    if (.not. c%has_value) call fail_msg('bad utc: ' // trim(utc_str))
    c = utc_to_tai(c%epoch); c = tai_to_tt(c%epoch); c = tt_to_tdb_geocentric(c%epoch)
    t_s = ((c%epoch%jd%part1 - model%tdb_start%jd%part1) + &
           (c%epoch%jd%part2 - model%tdb_start%jd%part2)) * 86400.0_rk
  end function utc_to_tdb_offset

  subroutine write_cislunar_solution_json(prefix, epoch_utc, init_cut, init_src, srp_mode, emp_mode, &
      par_ids, x, sig, cov, np, n_obs, n_rows, chi2, dof, r_rng, r_rr, r_ra, r_az, r_vlbi, r_gnss)
    character(len=*), intent(in) :: prefix, epoch_utc, init_cut, init_src, srp_mode, emp_mode, par_ids(:)
    real(rk), intent(in) :: x(:), sig(:), cov(:,:), chi2, r_rng, r_rr, r_ra, r_az, r_vlbi, r_gnss
    integer(ik), intent(in) :: np, n_obs, n_rows, dof
    integer(ik) :: u, i, j
    open(newunit=u, file=trim(prefix) // '.solution.json', status='new', action='write')
    write(u, '(A)') '{'
    write(u, '(A)') '  "engine": "apsis-cislunar-od-v1",'
    write(u, '(A,A,A)') '  "epoch_utc": "', trim(epoch_utc), '",'
    write(u, '(A,A,A)') '  "initial_state_cutoff_utc": "', trim(init_cut), '",'
    write(u, '(A,A,A)') '  "initial_state_source": "', trim(init_src), '",'
    write(u, '(A,A,A)') '  "srp_mode": "', trim(srp_mode), '",'
    write(u, '(A,A,A)') '  "empirical_force": "', trim(emp_mode), '",'
    write(u, '(A,I0,A,I0,A,I0,A)') '  "observations": ', n_obs, ', "rows": ', n_rows, ', "dof": ', dof, ','
    write(u, '(A,ES20.12E3,A)') '  "weighted_chi2": ', chi2, ','
    write(u, '(A,ES20.12E3,A,ES20.12E3,A,ES20.12E3,A,ES20.12E3,A)') &
        '  "rms_range_m": ', r_rng, ', "rms_range_rate_m_s": ', r_rr, &
        ', "rms_radec_arcsec": ', r_ra, ', "rms_azel_arcsec": ', r_az, ','
    write(u, '(A,ES20.12E3,A,ES20.12E3,A)') &
        '  "rms_vlbi_delay_s": ', r_vlbi, ', "rms_gnss_m": ', r_gnss, ','
    write(u, '(A)', advance='no') '  "parameter_ids": ['
    do i = 1_ik, np
      write(u, '(A,A,A)', advance='no') '"', trim(par_ids(i)), '"'
      if (i < np) write(u, '(A)', advance='no') ', '
    end do
    write(u, '(A)') '],'
    write(u, '(A)', advance='no') '  "parameters": ['
    do i = 1_ik, np
      write(u, '(ES24.16E3)', advance='no') x(i)
      if (i < np) write(u, '(A)', advance='no') ', '
    end do
    write(u, '(A)') '],'
    write(u, '(A)', advance='no') '  "formal_sigma": ['
    do i = 1_ik, np
      write(u, '(ES24.16E3)', advance='no') sig(i)
      if (i < np) write(u, '(A)', advance='no') ', '
    end do
    write(u, '(A)') '],'
    write(u, '(A)') '  "formal_covariance": ['
    do i = 1_ik, np
      write(u, '(A)', advance='no') '    ['
      do j = 1_ik, np
        write(u, '(ES24.16E3)', advance='no') cov(i, j)
        if (j < np) write(u, '(A)', advance='no') ', '
      end do
      if (i < np) then
        write(u, '(A)') '],'
      else
        write(u, '(A)') ']'
      end if
    end do
    write(u, '(A)') '  ]'
    write(u, '(A)') '}'
    close(u)
  end subroutine write_cislunar_solution_json

  subroutine write_cislunar_residuals_csv(prefix, obs, stations, computed)
    character(len=*), intent(in) :: prefix
    type(apsis_obs_t), intent(in) :: obs(:)
    type(apsis_station_t), intent(in) :: stations(:)
    real(rk), intent(in) :: computed(:,:)
    integer(ik) :: u, i
    character(len=20) :: lbl
    character(len=132) :: sta_lbl
    real(rk) :: r1, r2
    open(newunit=u, file=trim(prefix) // '.residuals.csv', status='new', action='write')
    write(u, '(A)') 'utc,type,station,obs1,comp1,res1,obs2,comp2,res2'
    do i = 1_ik, size(obs, kind=ik)
      select case (obs(i)%kind)
      case (obs_kind_range)
        lbl = 'RANGE'; r1 = obs(i)%val(1) - computed(1, i); r2 = 0.0_rk
      case (obs_kind_range_rate)
        lbl = 'RANGE_RATE'; r1 = obs(i)%val(1) - computed(1, i); r2 = 0.0_rk
      case (obs_kind_radec)
        lbl = 'RADEC'
        r1 = wrap_angle_diff_deg(obs(i)%val(1), computed(1, i)) * cos(obs(i)%val(2) * apsis_deg_to_rad) * 3600.0_rk
        r2 = (obs(i)%val(2) - computed(2, i)) * 3600.0_rk
      case (obs_kind_azel)
        lbl = 'AZEL'
        r1 = wrap_angle_diff_deg(obs(i)%val(1), computed(1, i)) * cos(obs(i)%val(2) * apsis_deg_to_rad) * 3600.0_rk
        r2 = (obs(i)%val(2) - computed(2, i)) * 3600.0_rk
      case (obs_kind_vlbi_delay)
        lbl = merge('DDOR               ', 'VLBI_DELAY         ', obs(i)%is_ddor)
        r1 = obs(i)%val(1) - computed(1, i); r2 = 0.0_rk
      case (obs_kind_vlbi_delay_rate)
        lbl = 'VLBI_DELAY_RATE'; r1 = obs(i)%val(1) - computed(1, i); r2 = 0.0_rk
      case (obs_kind_gnss_pr)
        lbl = 'GNSS_PR'; r1 = obs(i)%val(1) - computed(1, i); r2 = 0.0_rk
      case (obs_kind_gnss_cp)
        lbl = 'GNSS_CP'; r1 = obs(i)%val(1) - computed(1, i); r2 = 0.0_rk
      case (obs_kind_gnss_doppler)
        lbl = 'GNSS_DOPPLER'; r1 = obs(i)%val(1) - computed(1, i); r2 = 0.0_rk
      case default
        lbl = 'OTHER'; r1 = obs(i)%val(1) - computed(1, i); r2 = 0.0_rk
      end select
      if (obs(i)%station_idx > 0_ik .and. obs(i)%station2_idx > 0_ik) then
        sta_lbl = trim(stations(obs(i)%station_idx)%code) // '/' // trim(stations(obs(i)%station2_idx)%code)
      else if (obs(i)%station_idx > 0_ik) then
        sta_lbl = trim(stations(obs(i)%station_idx)%code)
      else
        sta_lbl = trim(obs(i)%gnss_sv_id)
      end if
      write(u, '(A,",",A,",",A,6(",",ES22.14E3))') trim(obs(i)%utc), trim(lbl), &
          trim(sta_lbl), obs(i)%val(1), computed(1, i), r1, &
          obs(i)%val(2), computed(2, i), r2
    end do
    close(u)
  end subroutine write_cislunar_residuals_csv

  pure subroutine solve_spd(a, b, x, ok)
    real(rk), intent(in) :: a(:,:), b(:)
    real(rk), intent(out) :: x(:)
    logical, intent(out) :: ok
    integer(ik) :: n, i, j, k
    real(rk), allocatable :: l(:,:), y(:), d(:), as(:,:), bs(:)
    real(rk) :: s
    n = size(b, kind=ik)
    allocate(l(n, n), y(n), d(n), as(n, n), bs(n))
    l = 0.0_rk; ok = .false.
    do i = 1_ik, n
      d(i) = 1.0_rk / sqrt(max(abs(a(i, i)), 1.0e-300_rk))
    end do
    do i = 1_ik, n
      bs(i) = b(i) * d(i)
      do j = 1_ik, n
        as(i, j) = a(i, j) * d(i) * d(j)
      end do
    end do
    do i = 1_ik, n
      do j = 1_ik, i
        s = as(i, j)
        do k = 1_ik, j - 1_ik; s = s - l(i, k) * l(j, k); end do
        if (i == j) then
          if (s <= 0.0_rk) return
          l(i, j) = sqrt(s)
        else
          l(i, j) = s / l(j, j)
        end if
      end do
    end do
    do i = 1_ik, n
      s = bs(i); do k = 1_ik, i - 1_ik; s = s - l(i, k) * y(k); end do
      y(i) = s / l(i, i)
    end do
    do i = n, 1_ik, -1_ik
      s = y(i); do k = i + 1_ik, n; s = s - l(k, i) * x(k); end do
      x(i) = s / l(i, i)
    end do
    x(1:n) = x(1:n) * d(1:n)
    ok = .true.
  end subroutine solve_spd

  pure subroutine invert_spd(a, inv_a, ok)
    real(rk), intent(in) :: a(:,:)
    real(rk), intent(out) :: inv_a(:,:)
    logical, intent(out) :: ok
    integer(ik) :: n, j
    real(rk), allocatable :: rhs(:), col(:)
    n = size(a, 1, kind=ik); allocate(rhs(n), col(n))
    ok = .true.
    do j = 1_ik, n
      rhs = 0.0_rk; rhs(j) = 1.0_rk
      call solve_spd(a, rhs, col, ok)
      if (.not. ok) return
      inv_a(:, j) = col
    end do
  end subroutine invert_spd

  subroutine fail_msg(msg)
    character(len=*), intent(in) :: msg
    write(error_unit, '(A)') 'Apsis Cislunar OD error: ' // trim(msg)
    error stop 1
  end subroutine fail_msg

end module apsis_cislunar_od
