! Clean-room Near-Earth full-force dynamics and orbit propagation module for Apsis.
! Forces (all from nextgen/src scientific kernels, zero legacy/phase1 dependencies):
! - EGM2008 static Earth gravity (central + adaptive/configured non-spherical harmonics)
! - IERS 2010 solid Earth tide (Step 1 + Step 2)
! - FES2014b ocean tide gravity
! - DE442 Sun, Moon, and planetary third-body perturbations
! - PPN Schwarzschild general relativity (beta = 1, gamma = 1)
! - Cannonball solar radiation pressure with Earth + Moon occultation
! - Uniform Earth radiation pressure (albedo + infrared)
! - Optional 9-parameter RTN empirical acceleration (constant + 1/rev cos/sin)
module apsis_near_earth
  use, intrinsic :: iso_fortran_env, only: error_unit, output_unit
!$ use omp_lib
  use apsis_kinds, only: ik => i32, rk => r64
  use apsis_ksg, only: ksg_options_t, ksg_result_t, ksg_propagate_targets, ksg_status_ok
  use apsis_atmosphere_contract, only: atmosphere_geodetic_point_t, &
      maximum_atmosphere_altitude_m, nrlmsis21_request_t
  use apsis_atmosphere_drag_workflow, only: atmospheric_drag_workflow_result_t, &
      evaluate_nrlmsis21_drag_workflow
  use apsis_atmosphere_driver_series, only: atmosphere_driver_series_result_t, &
      atmosphere_driver_series_t, load_atmosphere_driver_series, &
      make_nrlmsis21_request_from_series
  use apsis_atmosphere_kinematics, only: atmosphere_velocity_result_t, &
      evaluate_atmosphere_velocity
  use apsis_atmospheric_drag, only: cannonball_drag_model_result_t, &
      cannonball_drag_model_t, prepare_cannonball_drag_model
  use apsis_attitude, only: attitude_table_t, evaluate_attitude_table, load_attitude_table
  use apsis_box_wing, only: box_wing_model_t, build_box_wing_preset, &
      evaluate_box_wing_projected_drag_area, evaluate_box_wing_sentman_drag, &
      evaluate_box_wing_srp, local_orbit_body_to_gcrs
  use apsis_de442_barycentric_kinematics, only: de442_barycentric_kinematics_batch_receipt_t, &
      de442_barycentric_kinematics_result_t, load_de442_barycentric_kinematics
  use apsis_de442_spk_type2, only: ephemeris_model_de442
  use apsis_earth_radiation_pressure, only: earth_radiation_model_result_t, &
      earth_radiation_result_t, evaluate_earth_radiation, evaluate_earth_radiation_knocke, &
      make_earth_radiation_model
  use apsis_eop_c04_reader, only: eop_load_result_t, load_iers_c04
  use apsis_eop_finals2000a_reader, only: eop_load_policy_t, finals2000a_load_result_t, &
      load_iers_finals2000a
  use apsis_eop_provider, only: eop_table_t
  use apsis_fes2014b_ocean_tide, only: evaluate_fes2014b_perturbing_gravity_with_options, &
      fes2014b_model_result_t, load_fes2014b_from_manifest
  use apsis_frame_service, only: celestial_to_terrestrial_at_utc, &
      celestial_to_terrestrial_kinematics_at_utc, earth_orientation_result_t, frame_kinematics_t
  use apsis_fundamental_astronomy, only: fa_gc2gd
  use apsis_gravity_evaluation, only: gravity_evaluation_result_t, &
      icgem_gravity_evaluator_result_t, prepare_icgem_gravity_evaluator
  use apsis_icgem_gravity, only: icgem_static_gravity_result_t, load_icgem_static_gravity
  use apsis_leap_second_provider, only: install_leap_second_provider
  use apsis_atmosphere_backend, only: initialize_atmosphere_backend
  use apsis_nrlmsis21_provider, only: nrlmsis21_provider_t
  use apsis_orbit_regime, only: orbit_regime_gravity_minimum_degree, &
      orbit_regime_gravity_tolerance_m_per_s2
  use apsis_pole_tide_gravity, only: evaluate_iers2010_pole_tide_gravity, pole_tide_gravity_result_t
  use apsis_ppn_schwarzschild, only: evaluate_ppn_schwarzschild, ppn_schwarzschild_result_t
  use apsis_solar_occultation, only: evaluate_solar_visibility, solar_visibility_result_t
  use apsis_solar_radiation_pressure, only: evaluate_cannonball_srp, srp_acceleration_result_t
  use apsis_solid_earth_tide_gravity, only: evaluate_iers2010_solid_earth_tide_step12, &
      solid_earth_tide_gravity_result_t, solid_earth_tide_system_tide_free
  use apsis_spacecraft_parameters, only: read_spacecraft_parameter_input, &
      resolve_spacecraft_parameters, spacecraft_parameter_input_t, spacecraft_parameters_t, &
      spacecraft_parameter_report
  use apsis_srp_constants, only: load_srp_constants, srp_constants_result_t
  use apsis_status, only: operation_status_t
  use apsis_time_service, only: calendar_result_t, tai_to_tt, tai_to_utc, &
      time_conversion_result_t, tt_to_tai, tt_to_tdb_geocentric, utc_from_calendar, &
      utc_to_calendar, utc_to_tai
  use apsis_time_types, only: epoch_t, make_epoch, time_scale_tt
  implicit none
  private

  integer(ik), parameter :: body_count = 11_ik, sun_col = 1_ik, earth_col = 4_ik, moon_col = 5_ik
  integer(ik), parameter :: body_ids(body_count) = [10_ik, 199_ik, 299_ik, 399_ik, 301_ik, &
      4_ik, 5_ik, 6_ik, 7_ik, 8_ik, 9_ik]
  real(rk), parameter :: speed_of_light = 299792458.0_rk
  real(rk), parameter :: earth_ref_radius_m = 6378136.3_rk
  real(rk), parameter :: default_bond_albedo = 0.30_rk
  real(rk), parameter :: default_earth_ir_w_per_m2 = 239.7_rk

  type, public :: apsis_near_earth_model_t
    type(de442_barycentric_kinematics_result_t) :: ephemeris
    type(icgem_gravity_evaluator_result_t) :: earth_gravity
    type(fes2014b_model_result_t) :: ocean_tide
    type(srp_constants_result_t) :: srp_const
    type(earth_radiation_model_result_t) :: erp_model
    type(eop_table_t) :: eop_table
    type(epoch_t) :: tt_start
    real(rk) :: earth_gm = 3.986004415e14_rk
    real(rk) :: mass_kg = 406.965_rk
    real(rk) :: srp_area_m2 = 0.282743338823_rk
    real(rk) :: reflectivity = 1.0_rk
    real(rk) :: erp_area_m2 = 0.282743338823_rk
    logical :: include_ocean_tide = .true.
    logical :: include_solid_tide = .true.
    logical :: include_pole_tide = .true.
    logical :: include_srp = .true.
    logical :: include_erp = .true.
    logical :: include_relativity = .true.
    logical :: include_drag = .false.
    type(nrlmsis21_provider_t) :: msis_provider
    type(atmosphere_driver_series_t) :: driver_series
    type(cannonball_drag_model_t) :: drag_unit_model
    real(rk) :: drag_area_m2 = 0.0_rk
    real(rk) :: drag_coeff = 2.2_rk
    real(rk) :: cr_scale = 1.0_rk
    integer(ik) :: n_cd_seg = 0_ik
    real(rk) :: cd_values(32) = 2.2_rk
    real(rk) :: cd_edges_s(33) = 0.0_rk
    ! Optional measured attitude table (SRF-to-GCRS quaternion series, SLERP)
    type(attitude_table_t) :: attitude_table
    logical :: use_attitude_table = .false.
    logical :: attitude_allow_local_fallback = .false.
    ! Optional multi-panel Box-Wing macro-models for SRP and projected drag area
    type(box_wing_model_t) :: srp_box_wing
    type(box_wing_model_t) :: drag_box_wing
    logical :: use_srp_box_wing = .false.
    logical :: use_drag_box_wing = .false.
    logical :: use_sentman_drag = .false.
    real(rk) :: drag_alpha_t = 0.90_rk
    real(rk) :: drag_wall_temp_k = 300.0_rk
    ! Optional 9-parameter RTN empirical acceleration:
    ! (1:3) constant [R, T, N], (4:6) cos(u) [R, T, N], (7:9) sin(u) [R, T, N]
    real(rk) :: rtn_params(9) = 0.0_rk
    real(rk) :: rtn_mean_motion = 0.0_rk
    logical :: include_rtn = .false.
    ! Optional piecewise-constant RTN empirical acceleration segments
    integer(ik) :: n_rtn_seg = 0_ik
    real(rk), allocatable :: rtn_seg_edges_s(:)
    real(rk), allocatable :: rtn_seg_vals(:, :)
    integer(8) :: force_evaluations = 0
  end type apsis_near_earth_model_t

  type(apsis_near_earth_model_t), pointer, save :: active_model => null()
  logical, save :: tls_param_override = .false.
  real(rk), save :: tls_cd_values(32) = 2.2_rk, tls_cr_scale = 1.0_rk, tls_rtn_params(9) = 0.0_rk
  real(rk), save :: tls_rtn_seg_vals(3, 256) = 0.0_rk
!$omp threadprivate(tls_param_override, tls_cd_values, tls_cr_scale, tls_rtn_params, tls_rtn_seg_vals)

  public :: apsis_near_earth_load, apsis_near_earth_load_manifests, apsis_near_earth_load_drag
  public :: apsis_near_earth_configure_box_wing, apsis_near_earth_load_attitude
  public :: apsis_near_earth_accel, compute_fit_span_mean_u_rate, run_apsis_near_earth_cli
  public :: set_near_earth_param_override, clear_near_earth_param_override
  public :: run_apsis_itrs_to_gcrs_cli, run_apsis_moon_track_cli

contains

  subroutine set_near_earth_param_override(x, n_state_in, n_cd, n_cr, has_rtn, n_rtn_seg)
    real(rk), intent(in) :: x(:)
    integer(ik), intent(in) :: n_state_in, n_cd, n_cr, n_rtn_seg
    logical, intent(in) :: has_rtn
    integer(ik) :: s, idx0
    tls_param_override = .true.
    if (n_cd > 0_ik) tls_cd_values(1:n_cd) = x(n_state_in + 1_ik:n_state_in + n_cd)
    if (n_cr > 0_ik) then
      tls_cr_scale = x(n_state_in + n_cd + 1_ik)
    else
      tls_cr_scale = 1.0_rk
    end if
    if (has_rtn) then
      if (n_rtn_seg > 0_ik) then
        do s = 1_ik, min(n_rtn_seg, 256_ik)
          idx0 = n_state_in + n_cd + n_cr + 3_ik * (s - 1_ik)
          tls_rtn_seg_vals(:, s) = x(idx0 + 1_ik:idx0 + 3_ik)
        end do
      else
        idx0 = n_state_in + n_cd + n_cr
        tls_rtn_params(1:9) = x(idx0 + 1_ik:idx0 + 9_ik)
      end if
    end if
  end subroutine set_near_earth_param_override

  subroutine clear_near_earth_param_override()
    tls_param_override = .false.
  end subroutine clear_near_earth_param_override

  subroutine apsis_near_earth_load(model, data_root, eop_manifest, epoch_utc, &
      mass_kg, srp_area_m2, reflectivity, erp_area_m2, gravity_degree, ok)
    type(apsis_near_earth_model_t), intent(out) :: model
    character(len=*), intent(in) :: data_root, eop_manifest, epoch_utc
    real(rk), intent(in) :: mass_kg, srp_area_m2, reflectivity, erp_area_m2
    integer(ik), intent(in) :: gravity_degree
    logical, intent(out) :: ok

    type(operation_status_t) :: st
    type(icgem_static_gravity_result_t) :: earth_raw
    type(eop_load_policy_t) :: eop_policy
    type(finals2000a_load_result_t) :: eop_finals
    type(eop_load_result_t) :: eop_c04
    type(time_conversion_result_t) :: conv
    character(len=:), allocatable :: root

    ok = .false.
    root = trim(data_root)
    st = install_leap_second_provider(root // '/data/time/Leap_Second.manifest')
    if (.not. st%is_ok() .and. index(st%message, 'already configured') == 0) &
        call fail_msg('leap seconds: ' // trim(st%message))

    model%ephemeris = load_de442_barycentric_kinematics( &
        root // '/extern/de442/de442s.full.manifest', &
        root // '/data/ephemerides/DE442.constants.manifest', &
        ephemeris_model=ephemeris_model_de442)
    if (.not. model%ephemeris%has_value) &
        call fail_msg('DE442 ephemeris: ' // trim(model%ephemeris%status%message))

    earth_raw = load_icgem_static_gravity(root // '/data/gravity/EGM2008_TideFree.degree120.manifest')
    if (.not. earth_raw%has_value) &
        call fail_msg('EGM2008: ' // trim(earth_raw%status%message))
    model%earth_gm = earth_raw%value%gm()
    if (gravity_degree > 0_ik) then
      model%earth_gravity = prepare_icgem_gravity_evaluator(earth_raw%value, max_degree=gravity_degree)
    else
      model%earth_gravity = prepare_icgem_gravity_evaluator(earth_raw%value)
    end if
    if (.not. model%earth_gravity%has_value) &
        call fail_msg('EGM2008 evaluator: ' // trim(model%earth_gravity%status%message))
    if (gravity_degree <= 0_ik) then
      call model%earth_gravity%value%configure_adaptive_degree( &
          orbit_regime_gravity_minimum_degree, orbit_regime_gravity_tolerance_m_per_s2, st)
      if (.not. st%is_ok()) call fail_msg('adaptive degree: ' // trim(st%message))
    end if

    model%ocean_tide = load_fes2014b_from_manifest( &
        root // '/data/gravity/FES2014b_without_S1.degree40.POT.manifest')
    if (.not. model%ocean_tide%has_value) &
        call fail_msg('FES2014b: ' // trim(model%ocean_tide%status%message))

    model%srp_const = load_srp_constants(root // '/data/radiation/IAU2015B3_NAIF_PCK00011.manifest')
    if (.not. model%srp_const%has_value) &
        call fail_msg('SRP constants: ' // trim(model%srp_const%status%message))

    model%erp_model = make_earth_radiation_model(model%srp_const%value, &
        default_bond_albedo, default_earth_ir_w_per_m2, 'apsis-uniform-erp-v1')
    if (.not. model%erp_model%has_value) &
        call fail_msg('ERP model: ' // trim(model%erp_model%status%message))

    eop_policy%allow_predicted = .true.
    eop_policy%require_lod = .false.
    eop_policy%require_cip_offsets = .true.
    eop_finals = load_iers_finals2000a(trim(eop_manifest), eop_policy)
    if (eop_finals%has_value) then
      model%eop_table = eop_finals%table
    else
      eop_c04 = load_iers_c04(trim(eop_manifest))
      if (.not. eop_c04%has_value) &
          call fail_msg('EOP (finals2000A/C04): ' // trim(eop_c04%status%message))
      model%eop_table = eop_c04%table
    end if

    conv = parse_iso_utc(epoch_utc)
    if (.not. conv%has_value) call fail_msg('epoch_utc parse failed: ' // trim(epoch_utc))
    conv = utc_to_tai(conv%epoch)
    if (.not. conv%has_value) call fail_msg('UTC->TAI failed')
    conv = tai_to_tt(conv%epoch)
    if (.not. conv%has_value) call fail_msg('TAI->TT failed')
    model%tt_start = conv%epoch

    model%mass_kg = mass_kg
    model%srp_area_m2 = srp_area_m2
    model%reflectivity = reflectivity
    model%erp_area_m2 = erp_area_m2
    ok = .true.
  end subroutine apsis_near_earth_load

  subroutine apsis_near_earth_load_manifests(model, leap_manifest, ephem_manifest, &
      const_manifest, gravity_manifest, ocean_manifest, rad_manifest, eop_manifest, &
      tt_start, mass_kg, srp_area_m2, reflectivity, erp_area_m2, gravity_degree, ok)
    type(apsis_near_earth_model_t), intent(out) :: model
    character(len=*), intent(in) :: leap_manifest, ephem_manifest, const_manifest
    character(len=*), intent(in) :: gravity_manifest, ocean_manifest, rad_manifest, eop_manifest
    type(epoch_t), intent(in) :: tt_start
    real(rk), intent(in) :: mass_kg, srp_area_m2, reflectivity, erp_area_m2
    integer(ik), intent(in) :: gravity_degree
    logical, intent(out) :: ok

    type(operation_status_t) :: st
    type(icgem_static_gravity_result_t) :: earth_raw
    type(eop_load_policy_t) :: eop_policy
    type(finals2000a_load_result_t) :: eop_finals
    type(eop_load_result_t) :: eop_c04

    ok = .false.
    st = install_leap_second_provider(trim(leap_manifest))
    if (.not. st%is_ok() .and. index(st%message, 'already configured') == 0) &
        call fail_msg('leap seconds: ' // trim(st%message))

    model%ephemeris = load_de442_barycentric_kinematics(trim(ephem_manifest), trim(const_manifest), &
        ephemeris_model=ephemeris_model_de442)
    if (.not. model%ephemeris%has_value) &
        call fail_msg('DE442 ephemeris: ' // trim(model%ephemeris%status%message))

    earth_raw = load_icgem_static_gravity(trim(gravity_manifest))
    if (.not. earth_raw%has_value) &
        call fail_msg('EGM2008: ' // trim(earth_raw%status%message))
    model%earth_gm = earth_raw%value%gm()
    if (gravity_degree > 0_ik) then
      model%earth_gravity = prepare_icgem_gravity_evaluator(earth_raw%value, max_degree=gravity_degree)
    else
      model%earth_gravity = prepare_icgem_gravity_evaluator(earth_raw%value)
    end if
    if (.not. model%earth_gravity%has_value) &
        call fail_msg('EGM2008 evaluator: ' // trim(model%earth_gravity%status%message))
    if (gravity_degree <= 0_ik) then
      call model%earth_gravity%value%configure_adaptive_degree( &
          orbit_regime_gravity_minimum_degree, orbit_regime_gravity_tolerance_m_per_s2, st)
      if (.not. st%is_ok()) call fail_msg('adaptive degree: ' // trim(st%message))
    end if

    model%ocean_tide = load_fes2014b_from_manifest(trim(ocean_manifest))
    if (.not. model%ocean_tide%has_value) &
        call fail_msg('FES2014b: ' // trim(model%ocean_tide%status%message))

    model%srp_const = load_srp_constants(trim(rad_manifest))
    if (.not. model%srp_const%has_value) &
        call fail_msg('SRP constants: ' // trim(model%srp_const%status%message))

    model%erp_model = make_earth_radiation_model(model%srp_const%value, &
        default_bond_albedo, default_earth_ir_w_per_m2, 'apsis-uniform-erp-v1')
    if (.not. model%erp_model%has_value) &
        call fail_msg('ERP model: ' // trim(model%erp_model%status%message))

    eop_policy%allow_predicted = .true.
    eop_policy%require_lod = .false.
    eop_policy%require_cip_offsets = .true.
    eop_finals = load_iers_finals2000a(trim(eop_manifest), eop_policy)
    if (eop_finals%has_value) then
      model%eop_table = eop_finals%table
    else
      eop_c04 = load_iers_c04(trim(eop_manifest))
      if (.not. eop_c04%has_value) &
          call fail_msg('EOP (finals2000A/C04): ' // trim(eop_c04%status%message))
      model%eop_table = eop_c04%table
    end if

    model%tt_start = tt_start
    model%mass_kg = mass_kg
    model%srp_area_m2 = srp_area_m2
    model%reflectivity = reflectivity
    model%erp_area_m2 = erp_area_m2
    ok = .true.
  end subroutine apsis_near_earth_load_manifests

  subroutine apsis_near_earth_load_drag(model, atmos_dir, driver_manifest, drag_area_m2, cd0, ok)
    type(apsis_near_earth_model_t), intent(inout) :: model
    character(len=*), intent(in) :: atmos_dir, driver_manifest
    real(rk), intent(in) :: drag_area_m2, cd0
    logical, intent(out) :: ok

    character(len=256) :: backend_msg
    logical :: backend_ok
    type(atmosphere_driver_series_result_t) :: drv_res
    type(cannonball_drag_model_result_t) :: unit_res

    ok = .false.
    if (drag_area_m2 <= 0.0_rk .or. model%mass_kg <= 0.0_rk .or. cd0 <= 0.0_rk) then
      call fail_msg('drag area, mass, and Cd must be positive')
    end if

    call initialize_atmosphere_backend(trim(atmos_dir), model%msis_provider, backend_msg, backend_ok)
    if (.not. backend_ok) call fail_msg(trim(backend_msg))

    drv_res = load_atmosphere_driver_series(trim(driver_manifest), allow_fixture=.false.)
    if (.not. drv_res%has_value) call fail_msg('atmosphere drivers: ' // trim(drv_res%status%message))
    model%driver_series = drv_res%value

    unit_res = prepare_cannonball_drag_model(1.0_rk, drag_area_m2 / model%mass_kg)
    if (.not. unit_res%has_value) call fail_msg('drag model: ' // trim(unit_res%status%message))
    model%drag_unit_model = unit_res%value

    model%drag_area_m2 = drag_area_m2
    model%drag_coeff = cd0
    model%n_cd_seg = 1_ik
    model%cd_values = cd0
    model%cd_edges_s(1) = -1.0e12_rk
    model%cd_edges_s(2) = 1.0e12_rk
    model%include_drag = .true.
    ok = .true.
  end subroutine apsis_near_earth_load_drag

  subroutine apsis_near_earth_configure_box_wing(model, srp_shape_id, drag_shape_id, ok)
    type(apsis_near_earth_model_t), intent(inout) :: model
    character(len=*), intent(in) :: srp_shape_id, drag_shape_id
    logical, intent(out) :: ok
    logical :: sub_ok

    ok = .true.
    model%use_srp_box_wing = .false.
    model%use_drag_box_wing = .false.
    model%use_sentman_drag = .false.

    if (len_trim(srp_shape_id) > 0) then
      call build_box_wing_preset(srp_shape_id, model%mass_kg, model%srp_box_wing, sub_ok)
      if (.not. sub_ok) then
        write(error_unit, '(A,A)') 'ERROR: unknown srp_shape_model_id: ', trim(srp_shape_id)
        ok = .false.
        return
      end if
      model%use_srp_box_wing = .true.
      write(output_unit, '(A,A,A,A)') 'BOX_WING_SRP model=', trim(model%srp_box_wing%model_id), &
          ' source=', trim(model%srp_box_wing%source)
    end if

    if (len_trim(drag_shape_id) > 0) then
      call build_box_wing_preset(drag_shape_id, model%mass_kg, model%drag_box_wing, sub_ok)
      if (.not. sub_ok) then
        write(error_unit, '(A,A)') 'ERROR: unknown drag_shape_model_id: ', trim(drag_shape_id)
        ok = .false.
        return
      end if
      model%use_drag_box_wing = .true.
      model%use_sentman_drag = (trim(drag_shape_id) == 'SENTINEL-3A-SENTMAN-6PLUS2-V1')
      write(output_unit, '(A,A,A,A)') 'BOX_WING_DRAG model=', trim(model%drag_box_wing%model_id), &
          ' source=', trim(model%drag_box_wing%source)
    end if
  end subroutine apsis_near_earth_configure_box_wing

  subroutine apsis_near_earth_load_attitude(model, attitude_path, ok)
    type(apsis_near_earth_model_t), intent(inout) :: model
    character(len=*), intent(in) :: attitude_path
    logical, intent(out) :: ok
    character(len=256) :: err_msg

    ok = .false.
    model%use_attitude_table = .false.
    call load_attitude_table(trim(attitude_path), model%attitude_table, ok, err_msg)
    if (.not. ok) then
      write(error_unit, '(A,A)') 'ERROR: attitude table load failed: ', trim(err_msg)
      return
    end if
    model%use_attitude_table = .true.
    write(output_unit, '(A,I0,A,A,A,A)') 'ATTITUDE_TABLE samples=', &
        model%attitude_table%n_samples, ' scale=', trim(model%attitude_table%epoch_scale), &
        ' source=', trim(attitude_path)
  end subroutine apsis_near_earth_load_attitude

  subroutine apsis_near_earth_accel(model, time_s, r, v, a, status, drag_unit_out, cd_seg_out, &
      pos_jac_out, rtn_seg_out, srp_unit_out)
    type(apsis_near_earth_model_t), intent(inout) :: model
    real(rk), intent(in) :: time_s, r(3), v(3)
    real(rk), intent(out) :: a(3)
    integer(ik), intent(out) :: status
    real(rk), intent(out), optional :: drag_unit_out(3), pos_jac_out(3, 3), srp_unit_out(3)
    integer(ik), intent(out), optional :: cd_seg_out, rtn_seg_out

    type(epoch_t) :: tt, epochs(body_count)
    type(time_conversion_result_t) :: tai, utc, tdb
    type(earth_orientation_result_t) :: orient
    type(frame_kinematics_t) :: kin
    type(gravity_evaluation_result_t) :: earth_grav, ocean_grav
    type(solid_earth_tide_gravity_result_t) :: solid_grav
    type(pole_tide_gravity_result_t) :: pole_grav
    type(de442_barycentric_kinematics_batch_receipt_t) :: states
    type(ppn_schwarzschild_result_t) :: ppn_res
    type(solar_visibility_result_t) :: vis
    type(srp_acceleration_result_t) :: srp_res
    type(earth_radiation_result_t) :: erp_res
    type(nrlmsis21_request_t) :: msis_req
    type(atmosphere_velocity_result_t) :: atm_vel
    type(atmospheric_drag_workflow_result_t) :: drag_wf
    real(rk) :: pos(3, body_count), gm(body_count)
    real(rk) :: r_itrs(3), rot(3, 3), rot_t(3, 3)
    real(rk) :: r_earth(3), r_sun(3), r_moon(3), r_body(3), d_vec(3)
    real(rk) :: tide_bodies_itrs(3, 2), tide_gm(2), occ_pos(3, 2), occ_rad(2)
    real(rk) :: lon_rad, lat_rad, alt_m, cd_active, a_drag_unit(3)
    real(rk) :: r_b2g(3, 3), a_bw_srp(3), a_srp_unit(3), proj_area_m2
    real(rk) :: total_num_dens, mean_mol_mass, a_sentman(3)
    real(rk) :: r_hat(3), n_hat(3), t_hat(3), h_vec(3), phase, a_rtn(3)
    integer(ik) :: j, k, seg_idx, rtn_idx, gd_stat
    logical :: bw_ok, do_par_forces
    logical :: ok_grav, ok_de442, ok_ocean, ok_pole

    status = 1_ik
    if (present(drag_unit_out)) drag_unit_out = 0.0_rk
    if (present(srp_unit_out)) srp_unit_out = 0.0_rk
    if (present(cd_seg_out)) cd_seg_out = 0_ik
    if (present(pos_jac_out)) pos_jac_out = 0.0_rk
    if (present(rtn_seg_out)) rtn_seg_out = 0_ik
!$omp atomic update
    model%force_evaluations = model%force_evaluations + 1
    tt = make_epoch(model%tt_start%jd%part1, model%tt_start%jd%part2 + time_s / 86400.0_rk, &
        time_scale_tt)
    tai = tt_to_tai(tt)
    if (.not. tai%has_value) return
    utc = tai_to_utc(tai%epoch)
    if (.not. utc%has_value) return
    tdb = tt_to_tdb_geocentric(tt)
    if (.not. tdb%has_value) return

    orient = celestial_to_terrestrial_at_utc(utc%epoch, model%eop_table)
    if (.not. orient%has_value) return
    rot = orient%rotation%matrix
    rot_t = transpose(rot)
    r_itrs = matmul(rot, r)

    ok_grav = .false.; ok_de442 = .false.; ok_ocean = .true.; ok_pole = .true.
    do_par_forces = .false.
!$  do_par_forces = (.not. omp_in_parallel()) .and. (model%include_ocean_tide .or. present(pos_jac_out))

!$omp parallel sections if(do_par_forces) num_threads(3) default(shared)
!$omp section
    ! 1. EGM2008 central + non-spherical gravity (position Jacobian computed only for STM calls)
    earth_grav = model%earth_gravity%value%evaluate(r_itrs, &
        include_position_jacobian=present(pos_jac_out))
    ok_grav = earth_grav%has_value

!$omp section
    ! 2. DE442 Sun, Moon, planets third-body perturbations
    epochs = tdb%epoch
    states = model%ephemeris%value%kinematics_batch(body_ids, epochs)
    ok_de442 = states%has_value

!$omp section
    ! 4. FES2014b ocean tide & 4b. Pole tide (independent of DE442 and earth_grav)
    if (model%include_ocean_tide) then
      ocean_grav = evaluate_fes2014b_perturbing_gravity_with_options(model%ocean_tide%value, &
          tt, orient%ut1, r_itrs, .false.)
      ok_ocean = ocean_grav%has_value
    end if
    if (model%include_pole_tide) then
      pole_grav = evaluate_iers2010_pole_tide_gravity(tt, orient%eop%xp_radians, &
          orient%eop%yp_radians, model%earth_gm, earth_ref_radius_m, r_itrs, &
          include_position_jacobian=.false.)
      ok_pole = pole_grav%has_value
    end if
!$omp end parallel sections

    if (.not. ok_grav .or. .not. ok_de442 .or. .not. ok_ocean .or. .not. ok_pole) return
    a = matmul(rot_t, earth_grav%acceleration_itrs_m_per_s2)
    if (present(pos_jac_out)) then
      pos_jac_out = matmul(rot_t, matmul(earth_grav%position_jacobian_itrs_per_s2, rot))
    end if

    do j = 1_ik, body_count
      pos(:, j) = states%values(j)%position_m
      gm(j) = states%values(j)%target_gm_m3_per_s2
    end do
    r_earth = pos(:, earth_col)
    r_sun = pos(:, sun_col) - r_earth
    r_moon = pos(:, moon_col) - r_earth
    do j = 1_ik, body_count
      if (j == earth_col) cycle
      r_body = pos(:, j) - r_earth
      d_vec = r_body - r
      a = a + gm(j) * (d_vec / (norm2(d_vec) ** 3) - r_body / (norm2(r_body) ** 3))
    end do

    ! 3. Solid Earth tide (IERS 2010 Step 1+2)
    if (model%include_solid_tide) then
      tide_bodies_itrs(:, 1) = matmul(rot, r_moon)
      tide_bodies_itrs(:, 2) = matmul(rot, r_sun)
      tide_gm(1) = gm(moon_col)
      tide_gm(2) = gm(sun_col)
      solid_grav = evaluate_iers2010_solid_earth_tide_step12(model%earth_gm, &
          earth_ref_radius_m, tide_bodies_itrs, tide_gm, r_itrs, &
          solid_earth_tide_system_tide_free, tt, orient%ut1, include_position_jacobian=.false.)
      if (.not. solid_grav%status%is_ok()) return
      a = a + matmul(rot_t, solid_grav%acceleration_itrs_m_per_s2)
    end if

    if (model%include_ocean_tide) then
      a = a + matmul(rot_t, ocean_grav%acceleration_itrs_m_per_s2)
    end if

    if (model%include_pole_tide) then
      a = a + matmul(rot_t, pole_grav%acceleration_itrs_m_per_s2)
    end if

    ! 5. PPN Schwarzschild general relativity
    if (model%include_relativity) then
      ppn_res = evaluate_ppn_schwarzschild(r, v, model%earth_gm, 1.0_rk, 1.0_rk, &
          speed_of_light, 'GCRS', 'SI')
      if (.not. ppn_res%status%is_ok()) return
      a = a + ppn_res%acceleration_m_per_s2
    end if

    ! 6. Solar radiation pressure (Box-Wing macro-model or cannonball) with Earth + Moon occultation
    if (model%use_srp_box_wing .or. model%use_drag_box_wing) then
      if (model%use_attitude_table) then
        call evaluate_attitude_table(model%attitude_table, tt, r_b2g, bw_ok)
        if (.not. bw_ok .and. model%attitude_allow_local_fallback) then
          call local_orbit_body_to_gcrs(r, v, r_b2g, bw_ok)
        end if
      else
        call local_orbit_body_to_gcrs(r, v, r_b2g, bw_ok)
      end if
      if (.not. bw_ok) return
    end if
    if (model%include_srp .and. model%mass_kg > 0.0_rk .and. &
        (model%use_srp_box_wing .or. model%srp_area_m2 > 0.0_rk)) then
      occ_pos(:, 1) = 0.0_rk
      occ_pos(:, 2) = r_moon
      occ_rad(1) = model%srp_const%value%earth_radius_m()
      occ_rad(2) = model%srp_const%value%moon_radius_m()
      vis = evaluate_solar_visibility(r, r_sun, model%srp_const%value%solar_radius_m(), &
          occ_pos, occ_rad)
      if (.not. vis%status%is_ok()) return
      if (model%use_srp_box_wing) then
        call evaluate_box_wing_srp(model%srp_box_wing, r, r_sun, r_b2g, vis%visible_fraction, &
            model%srp_const%value%au_m(), model%srp_const%value%pressure_at_au_pa(), a_bw_srp, bw_ok)
        if (.not. bw_ok) return
        a_srp_unit = a_bw_srp
      else
        srp_res = evaluate_cannonball_srp(r, r_sun, vis%visible_fraction, &
            model%srp_const%value, model%reflectivity, model%srp_area_m2 / model%mass_kg)
        if (.not. srp_res%has_value) return
        a_srp_unit = srp_res%acceleration_m_per_s2
      end if
      a = a + merge(tls_cr_scale, model%cr_scale, tls_param_override) * a_srp_unit
      if (present(srp_unit_out)) srp_unit_out = a_srp_unit
    end if

    ! 7. Knocke (1988) latitude/season-dependent Earth radiation pressure (albedo + IR in ITRS)
    if (model%include_erp .and. model%mass_kg > 0.0_rk .and. model%erp_area_m2 > 0.0_rk) then
      erp_res = evaluate_earth_radiation_knocke(model%erp_model%value, r_itrs, matmul(rot, r_sun), &
          utc%epoch%jd%part1 + utc%epoch%jd%part2, model%reflectivity, &
          model%erp_area_m2 / model%mass_kg)
      if (.not. erp_res%status%is_ok()) return
      a = a + matmul(rot_t, erp_res%acceleration_m_per_s2)
    end if

    ! 8. NRLMSIS 2.1 empirical atmospheric drag (with daily piecewise Cd segments)
    if (model%include_drag .and. model%mass_kg > 0.0_rk .and. model%drag_area_m2 > 0.0_rk) then
      if (model%n_cd_seg > 0_ik) then
        seg_idx = model%n_cd_seg
        do k = 1_ik, model%n_cd_seg
          if (time_s < model%cd_edges_s(k + 1_ik) .or. k == model%n_cd_seg) then
            seg_idx = k
            exit
          end if
        end do
        cd_active = merge(tls_cd_values(seg_idx), model%cd_values(seg_idx), tls_param_override)
      else
        seg_idx = 0_ik
        cd_active = model%drag_coeff
      end if

      call fa_gc2gd(2_ik, r_itrs, lon_rad, lat_rad, alt_m, gd_stat)
      if (gd_stat == 0_ik .and. alt_m >= 0.0_rk .and. alt_m <= maximum_atmosphere_altitude_m) then
        msis_req = make_nrlmsis21_request_from_series(model%driver_series, utc%epoch, &
            atmosphere_geodetic_point_t(altitude_m=alt_m, latitude_rad=lat_rad, longitude_rad=lon_rad))
        if (.not. msis_req%has_value) return
        kin = celestial_to_terrestrial_kinematics_at_utc(utc%epoch, model%eop_table)
        if (kin%has_value) then
          atm_vel = evaluate_atmosphere_velocity(kin, r_itrs, [0.0_rk, 0.0_rk, 0.0_rk])
        else
          atm_vel = atmosphere_velocity_result_t()
          atm_vel%has_value = .true.
          atm_vel%velocity_celestial_m_per_s = [-7.2921151467e-5_rk * r(2), &
              7.2921151467e-5_rk * r(1), 0.0_rk]
        end if
        if (.not. atm_vel%has_value) return
        drag_wf = evaluate_nrlmsis21_drag_workflow(model%drag_unit_model, model%msis_provider, &
            msis_req, atm_vel, v)
        if (.not. drag_wf%has_value) return
        a_drag_unit = drag_wf%drag%acceleration_m_per_s2
        if (model%use_sentman_drag) then
          total_num_dens = sum(drag_wf%density%number_density_m3)
          if (total_num_dens > 0.0_rk .and. drag_wf%density%mass_density_kg_m3 > 0.0_rk) then
            mean_mol_mass = drag_wf%density%mass_density_kg_m3 / total_num_dens
          else
            mean_mol_mass = 16.0_rk * 1.6605390666e-27_rk
          end if
          call evaluate_box_wing_sentman_drag(model%drag_box_wing, r, v, &
              atm_vel%velocity_celestial_m_per_s, r_sun, r_b2g, drag_wf%density%mass_density_kg_m3, &
              drag_wf%density%neutral_temperature_K, mean_mol_mass, model%drag_alpha_t, &
              model%drag_wall_temp_k, a_sentman, bw_ok)
          if (.not. bw_ok) return
          a_drag_unit = a_sentman / max(model%drag_coeff, 1.0e-6_rk)
        else if (model%use_drag_box_wing) then
          call evaluate_box_wing_projected_drag_area(model%drag_box_wing, r, v, &
              atm_vel%velocity_celestial_m_per_s, r_sun, r_b2g, proj_area_m2, bw_ok)
          if (.not. bw_ok) return
          a_drag_unit = a_drag_unit * (proj_area_m2 / model%drag_area_m2)
        end if
        a = a + cd_active * a_drag_unit
        if (present(drag_unit_out)) drag_unit_out = a_drag_unit
        if (present(cd_seg_out)) cd_seg_out = seg_idx
      end if
    end if

    ! 9. Optional RTN empirical acceleration (piecewise-constant segments OR global 9-param)
    if (model%include_rtn) then
      r_hat = r / norm2(r)
      h_vec = [r(2)*v(3) - r(3)*v(2), r(3)*v(1) - r(1)*v(3), r(1)*v(2) - r(2)*v(1)]
      n_hat = h_vec / norm2(h_vec)
      t_hat = [n_hat(2)*r_hat(3) - n_hat(3)*r_hat(2), &
               n_hat(3)*r_hat(1) - n_hat(1)*r_hat(3), &
               n_hat(1)*r_hat(2) - n_hat(2)*r_hat(1)]
      if (model%n_rtn_seg > 0_ik) then
        rtn_idx = model%n_rtn_seg
        do k = 1_ik, model%n_rtn_seg
          if (time_s < model%rtn_seg_edges_s(k + 1_ik) .or. k == model%n_rtn_seg) then
            rtn_idx = k
            exit
          end if
        end do
        a_rtn = merge(tls_rtn_seg_vals(:, rtn_idx), model%rtn_seg_vals(:, rtn_idx), tls_param_override .and. rtn_idx <= 256_ik)
        if (present(rtn_seg_out)) rtn_seg_out = rtn_idx
      else
        phase = model%rtn_mean_motion * time_s
        if (tls_param_override) then
          a_rtn = tls_rtn_params(1:3) + tls_rtn_params(4:6) * cos(phase) + &
              tls_rtn_params(7:9) * sin(phase)
        else
          a_rtn = model%rtn_params(1:3) + model%rtn_params(4:6) * cos(phase) + &
              model%rtn_params(7:9) * sin(phase)
        end if
      end if
      a = a + a_rtn(1) * r_hat + a_rtn(2) * t_hat + a_rtn(3) * n_hat
    end if

    status = 0_ik
  end subroutine apsis_near_earth_accel

  subroutine ksg_near_earth_cb(time, position, velocity, acceleration, status)
    real(rk), intent(in) :: time, position(:), velocity(:)
    real(rk), intent(out) :: acceleration(:)
    integer(ik), intent(out) :: status
    call apsis_near_earth_accel(active_model, time, position(1:3), velocity(1:3), &
        acceleration(1:3), status)
  end subroutine ksg_near_earth_cb

  subroutine compute_fit_span_mean_u_rate(model, q0, v0, t0_s, t1_s, u_rate, ok)
    type(apsis_near_earth_model_t), target, intent(inout) :: model
    real(rk), intent(in) :: q0(3), v0(3), t0_s, t1_s
    real(rk), intent(out) :: u_rate
    logical, intent(out) :: ok

    type(apsis_near_earth_model_t), pointer :: prev_active
    type(ksg_options_t) :: ksg_opt
    type(ksg_result_t) :: ksg_res
    real(rk), allocatable :: targets(:)
    real(rk) :: span_s, dt_s, total_du, r_prev(3), r_cur(3), v_cur(3)
    real(rk) :: h_vec(3), h_hat(3), cross_rr(3), du
    integer(ik) :: n_pts, i
    logical :: saved_rtn

    ok = .false.
    u_rate = 0.0_rk
    span_s = t1_s - t0_s
    if (span_s <= 1.0_rk) then
      u_rate = sqrt(model%earth_gm / (norm2(q0) ** 3))
      ok = .true.
      return
    end if

    n_pts = max(12_ik, min(2001_ik, int(ceiling(span_s / 60.0_rk), ik) + 1_ik))
    dt_s = span_s / real(n_pts - 1_ik, rk)
    allocate(targets(n_pts))
    do i = 1_ik, n_pts
      targets(i) = t0_s + real(i - 1_ik, rk) * dt_s
    end do
    targets(n_pts) = t1_s

    prev_active => active_model
    active_model => model
    saved_rtn = model%include_rtn
    model%include_rtn = .false.
    ksg_opt%step_seconds = 60.0_rk
    ksg_opt%order = 14_ik
    ksg_opt%compensated = .true.
    call ksg_propagate_targets(t0_s, q0, v0, targets, ksg_near_earth_cb, ksg_opt, ksg_res)
    model%include_rtn = saved_rtn
    active_model => prev_active
    if (.not. ksg_res%valid .or. ksg_res%status /= ksg_status_ok) return

    total_du = 0.0_rk
    r_prev = ksg_res%target_positions(:, 1)
    do i = 2_ik, n_pts
      r_cur = ksg_res%target_positions(:, i)
      v_cur = ksg_res%target_velocities(:, i)
      h_vec = [r_cur(2)*v_cur(3) - r_cur(3)*v_cur(2), &
               r_cur(3)*v_cur(1) - r_cur(1)*v_cur(3), &
               r_cur(1)*v_cur(2) - r_cur(2)*v_cur(1)]
      h_hat = h_vec / max(norm2(h_vec), 1.0e-30_rk)
      cross_rr = [r_prev(2)*r_cur(3) - r_prev(3)*r_cur(2), &
                  r_prev(3)*r_cur(1) - r_prev(1)*r_cur(3), &
                  r_prev(1)*r_cur(2) - r_prev(2)*r_cur(1)]
      du = atan2(dot_product(h_hat, cross_rr), dot_product(r_prev, r_cur))
      total_du = total_du + du
      r_prev = r_cur
    end do
    u_rate = total_du / span_s
    ok = .true.
  end subroutine compute_fit_span_mean_u_rate

  subroutine run_apsis_near_earth_cli(config_path, output_path, data_root)
    character(len=*), intent(in) :: config_path, output_path, data_root
    character(len=64) :: epoch_utc = ''
    character(len=512) :: eop_manifest = '', spacecraft_catalog = ''
    character(len=512) :: atmos_dir = '', atmos_driver_manifest = '', attitude_series_path = ''
    character(len=256) :: srp_shape_model_id = '', drag_shape_model_id = ''
    real(rk) :: state(6) = 0.0_rk, start_days = 0.0_rk, span_days = 7.0_rk, output_step_seconds = 60.0_rk, step_s = 60.0_rk
    real(rk) :: mass_kg = 0.0_rk, srp_area_m2 = 0.0_rk
    real(rk) :: reflectivity = 0.0_rk, erp_area_m2 = 0.0_rk
    real(rk) :: drag_area_m2 = 0.0_rk, drag_coefficient = 0.0_rk
    integer(ik) :: gravity_degree = 30_ik
    logical :: include_drag = .false., include_pole_tide = .true.
    namelist /near_earth/ epoch_utc, state, start_days, span_days, output_step_seconds, eop_manifest, &
        spacecraft_catalog, mass_kg, srp_area_m2, reflectivity, erp_area_m2, &
        drag_area_m2, drag_coefficient, gravity_degree, include_drag, include_pole_tide, &
        atmos_dir, atmos_driver_manifest, attitude_series_path, srp_shape_model_id, &
        drag_shape_model_id

    type(apsis_near_earth_model_t), target :: model
    type(spacecraft_parameter_input_t) :: user_sc, cat_sc
    type(spacecraft_parameters_t) :: resolved_sc
    type(ksg_options_t) :: ksg_opt
    type(ksg_result_t) :: ksg_res, ksg_bwd
    type(epoch_t) :: tt_i
    type(time_conversion_result_t) :: tai_i, utc_i
    type(calendar_result_t) :: cal
    real(rk), allocatable :: targets(:), t_bwd(:), t_fwd(:), pos_all(:,:), vel_all(:,:)
    integer(ik), allocatable :: bwd_idx(:), fwd_idx(:)
    real(rk) :: span_s, t_start_s, t_end_s
    integer(ik) :: u_in, u_out, ios, n_pts, n_bwd, n_fwd, i_b, i_f, i, k, chk_idx
    logical :: ok, exists
    character(len=256) :: sc_msg

    inquire(file=trim(output_path), exist=exists)
    if (exists) call fail_msg('output file already exists: ' // trim(output_path))
    open(newunit=u_in, file=trim(config_path), status='old', action='read', iostat=ios)
    if (ios /= 0) call fail_msg('cannot open config: ' // trim(config_path))
    read(u_in, nml=near_earth, iostat=ios)
    close(u_in)
    if (ios /= 0) call fail_msg('failed reading &near_earth namelist')

    user_sc%mass_kg = mass_kg
    user_sc%srp_area_m2 = srp_area_m2
    user_sc%drag_area_m2 = drag_area_m2
    user_sc%earth_radiation_area_m2 = erp_area_m2
    user_sc%reflectivity = reflectivity
    user_sc%drag_coefficient = drag_coefficient
    user_sc%source = trim(config_path)
    if (len_trim(spacecraft_catalog) > 0) then
      call read_spacecraft_parameter_input(trim(spacecraft_catalog), cat_sc, ok, sc_msg)
      if (.not. ok) call fail_msg('spacecraft catalog: ' // trim(sc_msg))
    end if
    resolved_sc = resolve_spacecraft_parameters(user_sc, cat_sc)
    if (.not. resolved_sc%valid) call fail_msg('spacecraft parameters: ' // trim(resolved_sc%problem))
    call spacecraft_parameter_report(resolved_sc, output_unit, 'Apsis spacecraft: ')

    call apsis_near_earth_load(model, data_root, eop_manifest, epoch_utc, &
        resolved_sc%mass_kg%value, resolved_sc%srp_area_m2%value, &
        resolved_sc%reflectivity%value, resolved_sc%earth_radiation_area_m2%value, gravity_degree, ok)
    if (.not. ok) call fail_msg('near-Earth model load failed')
    model%include_pole_tide = include_pole_tide
    if (include_drag .or. len_trim(atmos_driver_manifest) > 0) then
      if (len_trim(atmos_dir) == 0) atmos_dir = trim(data_root) // '/extern/nrlmsis21'
      call apsis_near_earth_load_drag(model, trim(atmos_dir), trim(atmos_driver_manifest), &
          resolved_sc%drag_area_m2%value, resolved_sc%drag_coefficient%value, ok)
      if (.not. ok) call fail_msg('near-Earth drag load failed')
    end if
    if (len_trim(attitude_series_path) > 0) then
      call apsis_near_earth_load_attitude(model, attitude_series_path, ok)
      if (.not. ok) call fail_msg('near-Earth attitude load failed')
    end if
    if (len_trim(srp_shape_model_id) > 0 .or. len_trim(drag_shape_model_id) > 0) then
      call apsis_near_earth_configure_box_wing(model, srp_shape_model_id, drag_shape_model_id, ok)
      if (.not. ok) call fail_msg('near-Earth box-wing configuration failed')
    end if

    if (abs(output_step_seconds) <= 0.0_rk) call fail_msg('output_step_seconds must be non-zero')
    t_start_s = start_days * 86400.0_rk
    if (abs(start_days) <= 1.0e-12_rk) then
      step_s = merge(-abs(output_step_seconds), abs(output_step_seconds), &
          span_days < 0.0_rk .or. output_step_seconds < 0.0_rk)
      t_end_s = merge(-abs(span_days), abs(span_days), step_s < 0.0_rk) * 86400.0_rk
    else
      t_end_s = span_days * 86400.0_rk
      step_s = merge(-abs(output_step_seconds), abs(output_step_seconds), &
          t_end_s < t_start_s .or. output_step_seconds < 0.0_rk)
    end if
    span_s = abs(t_end_s - t_start_s)
    n_pts = int(nint(span_s / abs(output_step_seconds)), ik) + 1_ik
    allocate(targets(n_pts), pos_all(3, n_pts), vel_all(3, n_pts))
    do i = 1_ik, n_pts
      targets(i) = t_start_s + real(i - 1_ik, rk) * step_s
    end do

    active_model => model
    ksg_opt%step_seconds = 60.0_rk
    ksg_opt%order = 14_ik
    ksg_opt%compensated = .true.
    write(output_unit, '(A,A,A,F0.3,A,F0.3,A,F0.1,A,I0)') 'Apsis Near-Earth forecast start: epoch=', &
        trim(epoch_utc), ' start_days=', start_days, ' end_days=', t_end_s / 86400.0_rk, &
        ' step_s=', step_s, ' points=', n_pts
    write(output_unit, '(A,I0,A,L1,A,F0.2,A,F0.3,A,F0.3)') '[detail]   grav_deg=', gravity_degree, &
        ' drag=', include_drag, ' mass_kg=', mass_kg, ' cd=', drag_coefficient, ' cr=', reflectivity
    write(output_unit, '(A,3(F16.3,","),2(F12.4,","),F12.4,A)') &
        '[detail]   init_state_gcrs=[', state, ']'
    flush(output_unit)

    n_bwd = count(targets < 0.0_rk, kind=ik)
    n_fwd = n_pts - n_bwd
    ksg_res%accepted_steps = 0_ik
    if (n_bwd > 0_ik) then
      allocate(t_bwd(n_bwd), bwd_idx(n_bwd))
      i_b = 0_ik
      if (step_s >= 0.0_rk) then
        do i = n_pts, 1_ik, -1_ik
          if (targets(i) < 0.0_rk) then
            i_b = i_b + 1_ik; bwd_idx(i_b) = i; t_bwd(i_b) = targets(i)
          end if
        end do
      else
        do i = 1_ik, n_pts
          if (targets(i) < 0.0_rk) then
            i_b = i_b + 1_ik; bwd_idx(i_b) = i; t_bwd(i_b) = targets(i)
          end if
        end do
      end if
      call ksg_propagate_targets(0.0_rk, state(1:3), state(4:6), t_bwd, ksg_near_earth_cb, ksg_opt, ksg_bwd)
      if (.not. ksg_bwd%valid .or. ksg_bwd%status /= ksg_status_ok) call fail_msg('KSG14 backward propagation failed')
      do i_b = 1_ik, n_bwd
        pos_all(:, bwd_idx(i_b)) = ksg_bwd%target_positions(:, i_b)
        vel_all(:, bwd_idx(i_b)) = ksg_bwd%target_velocities(:, i_b)
      end do
      ksg_res%accepted_steps = ksg_res%accepted_steps + ksg_bwd%accepted_steps
    end if
    if (n_fwd > 0_ik) then
      allocate(t_fwd(n_fwd), fwd_idx(n_fwd))
      i_f = 0_ik
      if (step_s >= 0.0_rk) then
        do i = 1_ik, n_pts
          if (targets(i) >= 0.0_rk) then
            i_f = i_f + 1_ik; fwd_idx(i_f) = i; t_fwd(i_f) = targets(i)
          end if
        end do
      else
        do i = n_pts, 1_ik, -1_ik
          if (targets(i) >= 0.0_rk) then
            i_f = i_f + 1_ik; fwd_idx(i_f) = i; t_fwd(i_f) = targets(i)
          end if
        end do
      end if
      call ksg_propagate_targets(0.0_rk, state(1:3), state(4:6), t_fwd, ksg_near_earth_cb, ksg_opt, ksg_res)
      if (.not. ksg_res%valid .or. ksg_res%status /= ksg_status_ok) call fail_msg('KSG14 propagation failed')
      do i_f = 1_ik, n_fwd
        pos_all(:, fwd_idx(i_f)) = ksg_res%target_positions(:, i_f)
        vel_all(:, fwd_idx(i_f)) = ksg_res%target_velocities(:, i_f)
      end do
    end if
    nullify(active_model)
    write(output_unit, '(A,I0,A,I0)') '[detail]   ksg14_stats: accepted_steps=', &
        ksg_res%accepted_steps, ' force_evaluations=', model%force_evaluations
    do k = 0_ik, 4_ik
      chk_idx = max(1_ik, min(n_pts, 1_ik + (k * (n_pts - 1_ik)) / 4_ik))
      if (k > 0_ik .and. chk_idx == 1_ik .and. n_pts == 1_ik) cycle
      write(output_unit, '(A,I0,A,I0,A,F0.1,A,F9.2,A,F7.4)') '[detail]   checkpoint ', &
          chk_idx, '/', n_pts, ' lead_s=', targets(chk_idx), &
          ' alt_km=', (norm2(pos_all(:, chk_idx)) - 6378137.0_rk) / 1000.0_rk, &
          ' v_km_s=', norm2(vel_all(:, chk_idx)) / 1000.0_rk
    end do
    flush(output_unit)

    open(newunit=u_out, file=trim(output_path), status='new', action='write', iostat=ios)
    if (ios /= 0) call fail_msg('cannot create output: ' // trim(output_path))
    write(u_out, '(A)') '# Apsis near-Earth forecast (pure nextgen/src + apsis_ksg, KSG14/60s, GCRS)'
    write(u_out, '(A)') 'utc,lead_s,x_gcrs_m,y_gcrs_m,z_gcrs_m,vx_gcrs_m_s,vy_gcrs_m_s,vz_gcrs_m_s'
    do i = 1_ik, n_pts
      tt_i = make_epoch(model%tt_start%jd%part1, &
          model%tt_start%jd%part2 + targets(i) / 86400.0_rk, time_scale_tt)
      tai_i = tt_to_tai(tt_i)
      utc_i = tai_to_utc(tai_i%epoch)
      cal = utc_to_calendar(utc_i%epoch, 3_ik)
      write(u_out, '(I4.4,"-",I2.2,"-",I2.2,"T",I2.2,":",I2.2,":",I2.2,".",I3.3,",",F0.3,6(",",ES24.16E3))') &
          cal%year, cal%month, cal%day, cal%hour, cal%minute, cal%second, cal%fraction, &
          targets(i), pos_all(:, i), vel_all(:, i)
    end do
    close(u_out)
    write(output_unit, '(A,I0,A,I0)') 'Apsis near-Earth forecast complete: points=', n_pts, &
        ' force_evaluations=', model%force_evaluations
  end subroutine run_apsis_near_earth_cli

  function parse_iso_utc(text) result(conv)
    character(len=*), intent(in) :: text
    type(time_conversion_result_t) :: conv
    integer(ik) :: yr, mo, dy, hr, mn
    real(rk) :: sec
    integer :: io, n_len
    character(len=64) :: clean
    sec = 0.0_rk
    clean = adjustl(text)
    n_len = len_trim(clean)
    if (n_len > 0) then
      if (clean(n_len:n_len) == 'Z' .or. clean(n_len:n_len) == 'z') n_len = n_len - 1
    end if
    read(clean(1:n_len), '(I4,1X,I2,1X,I2,1X,I2,1X,I2,1X)', iostat=io) yr, mo, dy, hr, mn
    if (io == 0 .and. n_len >= 19) read(clean(18:n_len), *, iostat=io) sec
    if (io /= 0 .or. n_len < 19) then
      conv%has_value = .false.
      return
    end if
    conv = utc_from_calendar(yr, mo, dy, hr, mn, sec)
  end function parse_iso_utc

  subroutine run_apsis_itrs_to_gcrs_cli(input_csv, output_csv, eop_manifest, data_root)
    character(len=*), intent(in) :: input_csv, output_csv, eop_manifest, data_root
    type(operation_status_t) :: st
    type(eop_load_policy_t) :: eop_policy
    type(finals2000a_load_result_t) :: eop_finals
    type(eop_load_result_t) :: eop_c04
    type(eop_table_t) :: eop_table
    type(time_conversion_result_t) :: conv
    type(earth_orientation_result_t) :: eop_rot
    character(len=512) :: line
    character(len=64) :: utc_str
    real(rk) :: p_itrs(3), p_gcrs(3)
    integer :: u_in, u_out, ios, c1, c2, c3, n_rows

    st = install_leap_second_provider(trim(data_root) // '/data/time/Leap_Second.manifest')
    if (.not. st%is_ok() .and. index(st%message, 'already configured') == 0) &
        call fail_msg('leap seconds: ' // trim(st%message))

    eop_policy%allow_predicted = .true.
    eop_policy%require_lod = .false.
    eop_policy%require_cip_offsets = .true.
    eop_finals = load_iers_finals2000a(trim(eop_manifest), eop_policy)
    if (eop_finals%has_value) then
      eop_table = eop_finals%table
    else
      eop_c04 = load_iers_c04(trim(eop_manifest))
      if (.not. eop_c04%has_value) &
          call fail_msg('EOP (finals2000A/C04): ' // trim(eop_c04%status%message))
      eop_table = eop_c04%table
    end if

    open(newunit=u_in, file=trim(input_csv), status='old', action='read', iostat=ios)
    if (ios /= 0) call fail_msg('cannot open input CSV: ' // trim(input_csv))
    open(newunit=u_out, file=trim(output_csv), status='replace', action='write', iostat=ios)
    if (ios /= 0) then
      close(u_in)
      call fail_msg('cannot write output CSV: ' // trim(output_csv))
    end if

    write(u_out, '(A)') 'utc,x_gcrs_m,y_gcrs_m,z_gcrs_m'
    n_rows = 0
    do
      read(u_in, '(A)', iostat=ios) line
      if (ios /= 0) exit
      line = adjustl(line)
      if (len_trim(line) == 0) cycle
      if (line(1:1) == '#' .or. index(line, 'utc,') == 1) cycle
      c1 = index(line, ',')
      if (c1 <= 1) cycle
      utc_str = line(1:c1 - 1)
      read(line(c1 + 1:), *, iostat=ios) p_itrs(1), p_itrs(2), p_itrs(3)
      if (ios /= 0) cycle
      conv = parse_iso_utc(trim(utc_str))
      if (.not. conv%has_value) call fail_msg('invalid UTC in ITRS->GCRS CSV: ' // trim(utc_str))
      eop_rot = celestial_to_terrestrial_at_utc(conv%epoch, eop_table)
      if (.not. eop_rot%has_value) call fail_msg('celestial_to_terrestrial failed: ' // trim(eop_rot%status%message))
      p_gcrs = matmul(transpose(eop_rot%rotation%matrix), p_itrs)
      write(u_out, '(A,3(",",ES24.16E3))') trim(utc_str), p_gcrs(1), p_gcrs(2), p_gcrs(3)
      n_rows = n_rows + 1
    end do
    close(u_in)
    close(u_out)
    write(output_unit, '(A,I0)') 'Apsis ITRS->GCRS (IAU 2006/2000A) complete: points=', n_rows
  end subroutine run_apsis_itrs_to_gcrs_cli

  subroutine run_apsis_moon_track_cli(input_csv, output_csv, data_root)
    character(len=*), intent(in) :: input_csv, output_csv, data_root
    type(operation_status_t) :: st
    type(de442_barycentric_kinematics_result_t) :: ephem
    type(de442_barycentric_kinematics_batch_receipt_t) :: states
    type(time_conversion_result_t) :: conv, tdb
    integer(ik), parameter :: em_ids(2) = [399_ik, 301_ik]
    type(epoch_t) :: em_eps(2)
    character(len=512) :: line
    character(len=64) :: utc_str
    real(rk) :: r_moon(3)
    integer :: u_in, u_out, ios, c1, n_rows

    st = install_leap_second_provider(trim(data_root) // '/data/time/Leap_Second.manifest')
    if (.not. st%is_ok() .and. index(st%message, 'already configured') == 0) &
        call fail_msg('leap seconds: ' // trim(st%message))

    ephem = load_de442_barycentric_kinematics( &
        trim(data_root) // '/extern/de442/de442s.full.manifest', &
        trim(data_root) // '/data/ephemerides/DE442.constants.manifest', &
        ephemeris_model=ephemeris_model_de442)
    if (.not. ephem%has_value) call fail_msg('DE442 ephemeris: ' // trim(ephem%status%message))

    open(newunit=u_in, file=trim(input_csv), status='old', action='read', iostat=ios)
    if (ios /= 0) call fail_msg('cannot open input UTC CSV: ' // trim(input_csv))
    open(newunit=u_out, file=trim(output_csv), status='replace', action='write', iostat=ios)
    if (ios /= 0) then
      close(u_in)
      call fail_msg('cannot write Moon output CSV: ' // trim(output_csv))
    end if

    write(u_out, '(A)') 'utc,moon_x_gcrs_m,moon_y_gcrs_m,moon_z_gcrs_m'
    n_rows = 0
    do
      read(u_in, '(A)', iostat=ios) line
      if (ios /= 0) exit
      line = adjustl(line)
      if (len_trim(line) == 0) cycle
      if (line(1:1) == '#' .or. index(line, 'utc') == 1) cycle
      c1 = index(line, ',')
      if (c1 > 1) then
        utc_str = line(1:c1 - 1)
      else
        utc_str = trim(line)
      end if
      conv = parse_iso_utc(trim(utc_str))
      if (.not. conv%has_value) cycle
      conv = utc_to_tai(conv%epoch)
      if (.not. conv%has_value) cycle
      conv = tai_to_tt(conv%epoch)
      if (.not. conv%has_value) cycle
      tdb = tt_to_tdb_geocentric(conv%epoch)
      if (.not. tdb%has_value) cycle
      em_eps = tdb%epoch
      states = ephem%value%kinematics_batch(em_ids, em_eps)
      if (.not. states%has_value) cycle
      r_moon = states%values(2)%position_m - states%values(1)%position_m
      write(u_out, '(A,3(",",ES24.16E3))') trim(utc_str), r_moon(1), r_moon(2), r_moon(3)
      n_rows = n_rows + 1
    end do
    close(u_in)
    close(u_out)
    write(output_unit, '(A,I0)') 'Apsis DE442 Moon GCRS track complete: points=', n_rows
  end subroutine run_apsis_moon_track_cli

  subroutine fail_msg(msg)
    character(len=*), intent(in) :: msg
    write(error_unit, '(A)') 'Apsis error: ' // trim(msg)
    error stop 1
  end subroutine fail_msg

end module apsis_near_earth
