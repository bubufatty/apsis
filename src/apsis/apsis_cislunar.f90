! Standalone cislunar dynamics, forecast, lunar impact locator, and GCRS export for Apsis.
! Depends strictly on apsis core scientific kernels and apsis_ksg.
module apsis_cislunar
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use, intrinsic :: iso_fortran_env, only: error_unit, output_unit
  use apsis_kinds, only: ik => i32, rk => r64
  use apsis_ksg, only: ksg_options_t, ksg_result_t, ksg_propagate_targets, ksg_status_ok, &
      ksg_status_rhs_failed
  use apsis_binary_pck_type2, only: binary_pck_type2_result_t, load_moon_pa_de440_pck, &
      pck_rotation_result_t
  use apsis_de442_barycentric_kinematics, only: de442_barycentric_kinematics_batch_receipt_t, &
      de442_barycentric_kinematics_receipt_t, de442_barycentric_kinematics_result_t, &
      load_de442_barycentric_kinematics
  use apsis_de442_external_metric_potential, only: de442_dsx_coordinates_tdb_to_tt, &
      de442_dsx_local_transform_receipt_t, evaluate_de442_dsx_local_forward, &
      evaluate_de442_dsx_local_inverse
  use apsis_de442_spk_type2, only: ephemeris_model_de430, ephemeris_model_de442
  use apsis_eih_acceleration, only: eih_relative_post_newtonian_acceleration
  use apsis_eop_finals2000a_reader, only: eop_load_policy_t, finals2000a_load_result_t, &
      load_iers_finals2000a
  use apsis_frame_service, only: celestial_to_terrestrial_at_utc, earth_orientation_result_t
  use apsis_gravity_evaluation, only: gravity_evaluation_result_t, &
      icgem_gravity_evaluator_result_t, prepare_icgem_gravity_evaluator
  use apsis_icgem_gravity, only: icgem_static_gravity_result_t, load_icgem_static_gravity
  use apsis_leap_second_provider, only: install_leap_second_provider
  use apsis_lunar_nonspherical_gravity, only: load_grgm1200a_lunar_gravity, &
      lunar_nonspherical_gravity_load_result_t, lunar_nonspherical_gravity_result_t
  use apsis_orbit_regime, only: orbit_regime_gravity_minimum_degree, &
      orbit_regime_gravity_tolerance_m_per_s2
  use apsis_solar_j2, only: evaluate_differential_solar_j2, solar_j2_result_t
  use apsis_solar_occultation, only: evaluate_solar_visibility, solar_visibility_result_t
  use apsis_solar_radiation_pressure, only: evaluate_cannonball_srp, srp_acceleration_result_t
  use apsis_spacecraft_parameters, only: read_spacecraft_parameter_input, &
      resolve_spacecraft_parameters, spacecraft_parameter_input_t, spacecraft_parameters_t, &
      spacecraft_tier_label
  use apsis_srp_constants, only: load_srp_constants, srp_constants_result_t
  use apsis_status, only: operation_status_t
  use apsis_time_service, only: calendar_result_t, tai_to_tt, tai_to_utc, &
      tdb_to_tt_geocentric, time_conversion_result_t, tt_to_tai, tt_to_tdb_geocentric, &
      utc_from_calendar, utc_to_calendar, utc_to_tai
  use apsis_time_types, only: epoch_t, make_epoch, time_scale_tdb, time_scale_tt
  implicit none
  private

  integer(ik), parameter :: body_count = 11_ik, sun_col = 1_ik, earth_col = 4_ik, moon_col = 5_ik
  integer(ik), parameter :: body_ids(body_count) = [10_ik, 199_ik, 299_ik, 399_ik, 301_ik, &
      4_ik, 5_ik, 6_ik, 7_ik, 8_ik, 9_ik]
  real(rk), parameter :: lunar_iau_mean_radius_m = 1.7374e6_rk
  real(rk), parameter :: lunar_ref_sphere_m = 1.738e6_rk
  real(rk), parameter :: pi = acos(-1.0_rk)
  real(rk), parameter :: arcsec_rad = pi / (180.0_rk * 3600.0_rk)

  type, public :: apsis_cislunar_model_t
    type(de442_barycentric_kinematics_result_t) :: ephemeris
    type(icgem_gravity_evaluator_result_t) :: earth_gravity
    type(lunar_nonspherical_gravity_load_result_t) :: lunar_gravity
    type(binary_pck_type2_result_t) :: moon_pck
    type(srp_constants_result_t) :: srp_const
    type(finals2000a_load_result_t) :: eop
    type(epoch_t) :: tdb_start, tt_start
    real(rk) :: earth_gm = 0.0_rk
    real(rk) :: srp_cr_area_over_mass = 0.0_rk
    logical :: srp_enabled = .false.
    ! Spinning-cylinder flat-spin SRP parameters
    logical :: spinning_cylinder = .false.
    real(rk) :: spin_axis(3) = [0.0_rk, 0.0_rk, 1.0_rk]
    real(rk) :: spin_axis_ra_deg = 0.0_rk, spin_axis_dec_deg = 90.0_rk
    real(rk) :: cylinder_mass_kg = 1.0_rk
    real(rk) :: srp_cylinder_scale = 1.0_rk
    real(rk) :: cylinder_cosine(201) = 0.0_rk
    real(rk) :: cylinder_alpha(201) = 0.0_rk
    real(rk) :: cylinder_beta(201) = 0.0_rk
    ! Optional constant Sun-referenced RTN empirical force
    logical :: include_empirical = .false.
    real(rk) :: emp_sun_rtn(3) = 0.0_rk
    integer(8) :: force_evaluations = 0
    integer(8) :: inside_lunar_ref_sphere = 0
    logical :: has_lunar_entry = .false.
    real(rk) :: first_lunar_entry_tdb_s = 0.0_rk
  end type apsis_cislunar_model_t

  type(apsis_cislunar_model_t), pointer, save :: active_model => null()

  public :: apsis_cislunar_load, apsis_cislunar_accel, run_apsis_cislunar_cli
  public :: configure_spinning_cylinder_srp, load_spinning_srp_table, set_spinning_cylinder_axis, apsis_cislunar_initial_state
  public :: export_cislunar_gcrs_csv, sun_rtn_basis

contains

  subroutine apsis_cislunar_load(model, data_root, ephemeris_name, eop_manifest, &
      epoch_utc, srp_enabled, srp_cr_area_over_mass, ok)
    type(apsis_cislunar_model_t), intent(out) :: model
    character(len=*), intent(in) :: data_root, ephemeris_name, eop_manifest, epoch_utc
    logical, intent(in) :: srp_enabled
    real(rk), intent(in) :: srp_cr_area_over_mass
    logical, intent(out) :: ok

    type(operation_status_t) :: st
    type(icgem_static_gravity_result_t) :: earth_raw
    type(eop_load_policy_t) :: eop_policy
    type(time_conversion_result_t) :: conv
    type(de442_barycentric_kinematics_receipt_t) :: earth_state
    integer(ik) :: ephem_id
    character(len=:), allocatable :: root, spk_path, const_path

    ok = .false.
    root = trim(data_root)
    st = install_leap_second_provider(root // '/data/time/Leap_Second.manifest')
    if (.not. st%is_ok() .and. index(st%message, 'already configured') == 0) &
        call fail_msg('leap seconds: ' // trim(st%message))

    ephem_id = merge(ephemeris_model_de430, ephemeris_model_de442, trim(ephemeris_name) == 'DE430')
    if (ephem_id == ephemeris_model_de430) then
      spk_path = root // '/extern/de430/de430.full.manifest'
      const_path = root // '/data/ephemerides/DE430.constants.manifest'
    else
      spk_path = root // '/extern/de442/de442s.full.manifest'
      const_path = root // '/data/ephemerides/DE442.constants.manifest'
    end if
    model%ephemeris = load_de442_barycentric_kinematics(spk_path, const_path, ephemeris_model=ephem_id)
    if (.not. model%ephemeris%has_value) call fail_msg('ephemeris: ' // trim(model%ephemeris%status%message))

    model%lunar_gravity = load_grgm1200a_lunar_gravity(root // '/extern/lunar_gravity/GRGM1200A.manifest')
    if (.not. model%lunar_gravity%has_value) &
        call fail_msg('lunar gravity: ' // trim(model%lunar_gravity%status%message))

    model%moon_pck = load_moon_pa_de440_pck(root // '/extern/lunar_gravity/moon_pa_de440_200625.manifest')
    if (.not. model%moon_pck%has_value) call fail_msg('moon pck: ' // trim(model%moon_pck%status%message))

    model%srp_const = load_srp_constants(root // '/data/radiation/IAU2015B3_NAIF_PCK00011.manifest')
    if (.not. model%srp_const%has_value) call fail_msg('srp constants: ' // trim(model%srp_const%status%message))

    earth_raw = load_icgem_static_gravity(root // '/extern/egm2008/EGM2008_TideFree.degree2190.manifest')
    if (.not. earth_raw%has_value) call fail_msg('earth gravity: ' // trim(earth_raw%status%message))
    model%earth_gravity = prepare_icgem_gravity_evaluator(earth_raw%value)
    if (.not. model%earth_gravity%has_value) &
        call fail_msg('earth evaluator: ' // trim(model%earth_gravity%status%message))
    call model%earth_gravity%value%configure_adaptive_degree( &
        orbit_regime_gravity_minimum_degree, orbit_regime_gravity_tolerance_m_per_s2, st)
    if (.not. st%is_ok()) call fail_msg('adaptive degree: ' // trim(st%message))

    eop_policy%allow_predicted = .true.
    eop_policy%require_lod = .false.
    eop_policy%require_cip_offsets = .true.
    model%eop = load_iers_finals2000a(trim(eop_manifest), eop_policy)
    if (.not. model%eop%has_value) call fail_msg('eop: ' // trim(model%eop%status%message))

    conv = parse_iso_utc(epoch_utc)
    if (.not. conv%has_value) call fail_msg('epoch_utc parse failed: ' // trim(epoch_utc))
    conv = utc_to_tai(conv%epoch)
    if (.not. conv%has_value) call fail_msg('UTC->TAI failed')
    conv = tai_to_tt(conv%epoch)
    if (.not. conv%has_value) call fail_msg('TAI->TT failed')
    model%tt_start = conv%epoch
    conv = tt_to_tdb_geocentric(model%tt_start)
    if (.not. conv%has_value) call fail_msg('TT->TDB failed')
    model%tdb_start = conv%epoch

    earth_state = model%ephemeris%value%earth_kinematics_at(model%tdb_start)
    if (.not. earth_state%has_value) call fail_msg('earth kinematics failed')
    model%earth_gm = earth_state%target_gm_m3_per_s2
    model%srp_enabled = srp_enabled
    model%srp_cr_area_over_mass = srp_cr_area_over_mass
    ok = .true.
  end subroutine apsis_cislunar_load

  subroutine configure_spinning_cylinder_srp(model, length_m, diameter_m, mass_kg, &
      axis_ra_deg, axis_dec_deg, specular, diffuse, scale)
    type(apsis_cislunar_model_t), intent(inout) :: model
    real(rk), intent(in) :: length_m, diameter_m, mass_kg, axis_ra_deg, axis_dec_deg
    real(rk), intent(in) :: specular, diffuse, scale
    integer, parameter :: side_facets = 72, angles = 144
    real(rk) :: e(3), axis(3), w(3), normal(3), force(3), side_area, cap_area
    real(rk) :: sine, mu, gamma, psi
    integer :: i, j, g, cap

    if (min(length_m, diameter_m, mass_kg) <= 0.0_rk .or. specular < 0.0_rk .or. &
        diffuse < 0.0_rk .or. specular + diffuse > 1.0_rk) then
      call fail_msg('invalid spinning-cylinder parameters')
    end if
    side_area = pi * diameter_m * length_m / side_facets
    cap_area = pi * diameter_m ** 2 / 4.0_rk
    do i = 1, 201
      model%cylinder_cosine(i) = -1.0_rk + 2.0_rk * real(i - 1, rk) / 200.0_rk
      sine = sqrt(max(0.0_rk, 1.0_rk - model%cylinder_cosine(i) ** 2))
      e = [sine, 0.0_rk, model%cylinder_cosine(i)]
      force = 0.0_rk
      do j = 1, angles
        psi = (real(j, rk) - 0.5_rk) * 2.0_rk * pi / angles
        axis = [cos(psi), sin(psi), 0.0_rk]
        w = [-sin(psi), cos(psi), 0.0_rk]
        do g = 1, side_facets
          gamma = (real(g, rk) - 0.5_rk) * 2.0_rk * pi / side_facets
          normal = cos(gamma) * [0.0_rk, 0.0_rk, 1.0_rk] + sin(gamma) * w
          call add_facet(normal, side_area)
        end do
        do cap = -1, 1, 2
          call add_facet(real(cap, rk) * axis, cap_area)
        end do
      end do
      force = force / angles
      if (sine > 1.0e-9_rk) then
        model%cylinder_alpha(i) = force(1) / sine
        model%cylinder_beta(i) = force(3) - model%cylinder_alpha(i) * model%cylinder_cosine(i)
      else
        model%cylinder_beta(i) = force(3)
      end if
    end do
    model%cylinder_alpha(1) = model%cylinder_alpha(2)
    model%cylinder_beta(1) = model%cylinder_beta(1) - model%cylinder_alpha(1) * model%cylinder_cosine(1)
    model%cylinder_alpha(201) = model%cylinder_alpha(200)
    model%cylinder_beta(201) = model%cylinder_beta(201) - model%cylinder_alpha(201) * model%cylinder_cosine(201)
    call set_spinning_cylinder_axis(model, axis_ra_deg, axis_dec_deg)
    model%cylinder_mass_kg = mass_kg
    model%srp_cylinder_scale = scale
    model%spinning_cylinder = .true.
  contains
    subroutine add_facet(n, area)
      real(rk), intent(in) :: n(3), area
      mu = dot_product(n, e)
      if (mu > 0.0_rk) force = force + area * mu * ((1.0_rk - specular) * e + &
          2.0_rk * (specular * mu + diffuse / 3.0_rk) * n)
    end subroutine add_facet
  end subroutine configure_spinning_cylinder_srp

  subroutine load_spinning_srp_table(model, table_file, mass_kg, axis_ra_deg, axis_dec_deg, scale)
    type(apsis_cislunar_model_t), intent(inout) :: model
    character(len=*), intent(in) :: table_file
    real(rk), intent(in) :: mass_kg, axis_ra_deg, axis_dec_deg, scale
    character(len=256) :: line, trimmed
    real(rk) :: c_val, a_val, b_val, c_exp
    integer :: u_tab, ios, n_read, k

    if (mass_kg <= 0.0_rk .or. scale <= 0.0_rk) call fail_msg('invalid 3D SRP table mass or scale')
    open(newunit=u_tab, file=trim(table_file), status='old', action='read', iostat=ios)
    if (ios /= 0) call fail_msg('cannot open srp_table_file: ' // trim(table_file))
    n_read = 0
    do
      read(u_tab, '(A)', iostat=ios) line
      if (ios /= 0) exit
      trimmed = adjustl(line)
      if (len_trim(trimmed) == 0) cycle
      if (trimmed(1:1) == '#' .or. trimmed(1:1) == 'c' .or. trimmed(1:1) == 'C') cycle
      do k = 1, len_trim(trimmed)
        if (trimmed(k:k) == ',') trimmed(k:k) = ' '
      end do
      read(trimmed, *, iostat=ios) c_val, a_val, b_val
      if (ios /= 0) cycle
      if (.not. (ieee_is_finite(c_val) .and. ieee_is_finite(a_val) .and. ieee_is_finite(b_val))) then
        close(u_tab)
        call fail_msg('non-finite entry in srp_table_file')
      end if
      n_read = n_read + 1
      if (n_read > 201) then
        close(u_tab)
        call fail_msg('srp_table_file has more than 201 rows')
      end if
      c_exp = -1.0_rk + 2.0_rk * real(n_read - 1, rk) / 200.0_rk
      if (abs(c_val - c_exp) > 1.0e-5_rk) then
        close(u_tab)
        call fail_msg('srp_table_file cosine grid mismatch (expected uniform 201-pt [-1,1])')
      end if
      model%cylinder_cosine(n_read) = c_exp
      model%cylinder_alpha(n_read) = a_val
      model%cylinder_beta(n_read) = b_val
    end do
    close(u_tab)
    if (n_read /= 201) call fail_msg('srp_table_file must contain exactly 201 rows')
    call set_spinning_cylinder_axis(model, axis_ra_deg, axis_dec_deg)
    model%cylinder_mass_kg = mass_kg
    model%srp_cylinder_scale = scale
    model%spinning_cylinder = .true.
  end subroutine load_spinning_srp_table

  pure subroutine set_spinning_cylinder_axis(model, axis_ra_deg, axis_dec_deg)
    type(apsis_cislunar_model_t), intent(inout) :: model
    real(rk), intent(in) :: axis_ra_deg, axis_dec_deg
    real(rk) :: ra_rad, dec_rad
    model%spin_axis_ra_deg = axis_ra_deg
    model%spin_axis_dec_deg = axis_dec_deg
    ra_rad = axis_ra_deg * pi / 180.0_rk
    dec_rad = axis_dec_deg * pi / 180.0_rk
    model%spin_axis = [cos(dec_rad) * cos(ra_rad), cos(dec_rad) * sin(ra_rad), sin(dec_rad)]
  end subroutine set_spinning_cylinder_axis

  pure subroutine spinning_cylinder_coeffs(model, c, alpha, beta, dalpha_dc, dbeta_dc)
    type(apsis_cislunar_model_t), intent(in) :: model
    real(rk), intent(in) :: c
    real(rk), intent(out) :: alpha, beta
    real(rk), intent(out), optional :: dalpha_dc, dbeta_dc
    real(rk) :: pos_c, frac
    integer :: i
    pos_c = (max(-1.0_rk, min(1.0_rk, c)) + 1.0_rk) * 100.0_rk
    i = min(200, int(pos_c) + 1)
    frac = pos_c - real(i - 1, rk)
    alpha = model%cylinder_alpha(i) + frac * (model%cylinder_alpha(i + 1) - model%cylinder_alpha(i))
    beta = model%cylinder_beta(i) + frac * (model%cylinder_beta(i + 1) - model%cylinder_beta(i))
    if (present(dalpha_dc)) dalpha_dc = (model%cylinder_alpha(i + 1) - model%cylinder_alpha(i)) * 100.0_rk
    if (present(dbeta_dc)) dbeta_dc = (model%cylinder_beta(i + 1) - model%cylinder_beta(i)) * 100.0_rk
  end subroutine spinning_cylinder_coeffs

  pure function sun_rtn_basis(helio) result(basis)
    real(rk), intent(in) :: helio(6)
    real(rk) :: basis(3, 3)
    basis(:, 1) = helio(1:3) / norm2(helio(1:3))
    basis(:, 3) = cross3(helio(1:3), helio(4:6))
    basis(:, 3) = basis(:, 3) / norm2(basis(:, 3))
    basis(:, 2) = cross3(basis(:, 3), basis(:, 1))
  end function sun_rtn_basis

  pure function cross3(a, b) result(c)
    real(rk), intent(in) :: a(3), b(3)
    real(rk) :: c(3)
    c = [a(2) * b(3) - a(3) * b(2), a(3) * b(1) - a(1) * b(3), a(1) * b(2) - a(2) * b(1)]
  end function cross3

  subroutine apsis_cislunar_accel(model, time_s, r, v, a, status, srp_unit, pos_jacobian, &
      heliocentric, srp_axis_deriv)
    type(apsis_cislunar_model_t), intent(inout) :: model
    real(rk), intent(in) :: time_s, r(3), v(3)
    real(rk), intent(out) :: a(3)
    integer(ik), intent(out) :: status
    real(rk), intent(out), optional :: srp_unit(3), pos_jacobian(3, 3), heliocentric(6)
    real(rk), intent(out), optional :: srp_axis_deriv(3, 2)

    type(epoch_t) :: tdb, epochs(body_count)
    type(time_conversion_result_t) :: tt, tai, utc
    type(de442_barycentric_kinematics_batch_receipt_t) :: states
    type(earth_orientation_result_t) :: orient
    type(gravity_evaluation_result_t) :: earth_harm
    type(pck_rotation_result_t) :: moon_rot
    type(lunar_nonspherical_gravity_result_t) :: moon_harm
    type(solar_j2_result_t) :: sun_j2
    type(solar_visibility_result_t) :: vis
    type(srp_acceleration_result_t) :: srp_res
    real(rk) :: pos(3, body_count), vel(3, body_count), gm(body_count)
    real(rk) :: r_earth(3), v_earth(3), r_body(3), d_vec(3), d_norm, r_body_norm, r_norm
    real(rk) :: r_sun(3), r_moon(3), occ_pos(3, 2), occ_rad(2), u_srp(3), c_alpha, c_beta
    real(rk) :: d_alpha_dc, d_beta_dc, a0_norm, c_val, ra_rad, dec_rad, deg2rad
    real(rk) :: du_dra(3), du_ddec(3), dc_dra, dc_ddec, d_axis(3, 2)
    real(rk) :: r_eval(3), d_moon_vec(3), d_moon_m
    real(rk) :: g_mat(3, 3), r3, r5, d3, d5, helio(6), cyl_u(3)
    integer(ik) :: j, ii, jj

    status = 1_ik
    model%force_evaluations = model%force_evaluations + 1
    tdb = make_epoch(model%tdb_start%jd%part1, model%tdb_start%jd%part2 + time_s / 86400.0_rk, &
        time_scale_tdb)
    tt = tdb_to_tt_geocentric(tdb)
    if (.not. tt%has_value) return

    epochs = tdb
    states = model%ephemeris%value%kinematics_batch(body_ids, epochs)
    if (.not. states%has_value) return
    do j = 1_ik, body_count
      pos(:, j) = states%values(j)%position_m
      vel(:, j) = states%values(j)%velocity_m_per_s
      gm(j) = states%values(j)%target_gm_m3_per_s2
    end do
    r_earth = pos(:, earth_col)
    v_earth = vel(:, earth_col)
    r_sun = pos(:, sun_col) - r_earth
    r_moon = pos(:, moon_col) - r_earth
    d_moon_vec = r - r_moon
    d_moon_m = norm2(d_moon_vec)
    if (d_moon_m < lunar_ref_sphere_m) then
      model%inside_lunar_ref_sphere = model%inside_lunar_ref_sphere + 1
      if (.not. model%has_lunar_entry .or. time_s < model%first_lunar_entry_tdb_s) then
        model%has_lunar_entry = .true.
        model%first_lunar_entry_tdb_s = time_s
      end if
      if (d_moon_m > 1.0_rk) then
        r_eval = r_moon + ((lunar_ref_sphere_m + 1.0_rk) / d_moon_m) * d_moon_vec
      else
        r_eval = r_moon + [lunar_ref_sphere_m + 1.0_rk, 0.0_rk, 0.0_rk]
      end if
    else
      r_eval = r
    end if
    helio(1:3) = (r_earth + r) - pos(:, sun_col)
    helio(4:6) = (v_earth + v) - vel(:, sun_col)

    ! 1. Earth central gravity
    r_norm = norm2(r)
    a = -model%earth_gm * r / (r_norm ** 3)
    if (present(pos_jacobian)) then
      r3 = r_norm ** 3
      r5 = r3 * r_norm * r_norm
      do jj = 1_ik, 3_ik
        do ii = 1_ik, 3_ik
          g_mat(ii, jj) = 3.0_rk * model%earth_gm * r(ii) * r(jj) / r5
        end do
        g_mat(jj, jj) = g_mat(jj, jj) - model%earth_gm / r3
      end do
    end if

    ! 2. Third-body point masses
    do j = 1_ik, body_count
      if (j == earth_col) cycle
      r_body = pos(:, j) - r_earth
      d_vec = r_body - r
      d_norm = norm2(d_vec)
      r_body_norm = norm2(r_body)
      a = a + gm(j) * (d_vec / (d_norm ** 3) - r_body / (r_body_norm ** 3))
      if (present(pos_jacobian)) then
        d3 = d_norm ** 3
        d5 = d3 * d_norm * d_norm
        do jj = 1_ik, 3_ik
          do ii = 1_ik, 3_ik
            g_mat(ii, jj) = g_mat(ii, jj) + 3.0_rk * gm(j) * d_vec(ii) * d_vec(jj) / d5
          end do
          g_mat(jj, jj) = g_mat(jj, jj) - gm(j) / d3
        end do
      end if
    end do

    ! 3. Solar J2
    sun_j2 = evaluate_differential_solar_j2(r, r_sun, gm(sun_col))
    if (.not. sun_j2%has_value) return
    a = a + sun_j2%acceleration_m_per_s2

    ! 4. Lunar non-spherical gravity (GRGM1200A; radially projected to 1738 km ref sphere when inside)
    moon_rot = model%moon_pck%value%rotation_at(tdb)
    if (.not. moon_rot%has_value) return
    moon_harm = model%lunar_gravity%value%evaluate_differential( &
        r_eval, r_moon, moon_rot%inertial_to_body_fixed, include_position_jacobian=.false.)
    if (.not. moon_harm%has_value) return
    a = a + moon_harm%acceleration_inertial_m_per_s2

    ! 5. Earth non-spherical gravity (EGM2008 adaptive degree)
    tai = tt_to_tai(tt%epoch)
    if (.not. tai%has_value) return
    utc = tai_to_utc(tai%epoch)
    if (.not. utc%has_value) return
    orient = celestial_to_terrestrial_at_utc(utc%epoch, model%eop%table)
    if (.not. orient%has_value) return
    earth_harm = model%earth_gravity%value%evaluate_perturbing(matmul(orient%rotation%matrix, r))
    if (.not. earth_harm%has_value) return
    a = a + matmul(transpose(orient%rotation%matrix), earth_harm%acceleration_itrs_m_per_s2)

    ! 6. SRP (cannonball or spinning-cylinder) with Earth + Moon occultation
    u_srp = 0.0_rk
    d_axis = 0.0_rk
    if (model%srp_enabled .or. model%spinning_cylinder .or. present(srp_unit) .or. &
        present(srp_axis_deriv)) then
      occ_pos(:, 1) = 0.0_rk
      occ_pos(:, 2) = r_moon
      occ_rad(1) = model%srp_const%value%earth_radius_m()
      occ_rad(2) = model%srp_const%value%moon_radius_m()
      vis = evaluate_solar_visibility(r_eval, r_sun, model%srp_const%value%solar_radius_m(), &
          occ_pos, occ_rad)
      if (.not. vis%status%is_ok()) return
      srp_res = evaluate_cannonball_srp(r, r_sun, vis%visible_fraction, &
          model%srp_const%value, 1.0_rk, 1.0_rk)
      if (.not. srp_res%has_value) return
      if (model%spinning_cylinder) then
        cyl_u = 0.0_rk
        a0_norm = norm2(srp_res%acceleration_m_per_s2)
        if (a0_norm > 0.0_rk) then
          c_val = -dot_product(srp_res%acceleration_m_per_s2, model%spin_axis) / a0_norm
          call spinning_cylinder_coeffs(model, c_val, c_alpha, c_beta, d_alpha_dc, d_beta_dc)
          cyl_u = (c_alpha * srp_res%acceleration_m_per_s2 - &
              c_beta * a0_norm * model%spin_axis) / model%cylinder_mass_kg
          if (present(srp_axis_deriv)) then
            deg2rad = pi / 180.0_rk
            ra_rad = model%spin_axis_ra_deg * deg2rad
            dec_rad = model%spin_axis_dec_deg * deg2rad
            du_dra = deg2rad * [-cos(dec_rad) * sin(ra_rad), cos(dec_rad) * cos(ra_rad), 0.0_rk]
            du_ddec = deg2rad * [-sin(dec_rad) * cos(ra_rad), -sin(dec_rad) * sin(ra_rad), cos(dec_rad)]
            dc_dra = -dot_product(srp_res%acceleration_m_per_s2, du_dra) / a0_norm
            dc_ddec = -dot_product(srp_res%acceleration_m_per_s2, du_ddec) / a0_norm
            d_axis(:, 1) = (model%srp_cylinder_scale / model%cylinder_mass_kg) * ( &
                (d_alpha_dc * srp_res%acceleration_m_per_s2 - d_beta_dc * a0_norm * model%spin_axis) * dc_dra - &
                c_beta * a0_norm * du_dra)
            d_axis(:, 2) = (model%srp_cylinder_scale / model%cylinder_mass_kg) * ( &
                (d_alpha_dc * srp_res%acceleration_m_per_s2 - d_beta_dc * a0_norm * model%spin_axis) * dc_ddec - &
                c_beta * a0_norm * du_ddec)
          end if
        end if
        u_srp = cyl_u
        a = a + model%srp_cylinder_scale * u_srp
      else
        u_srp = srp_res%acceleration_m_per_s2
        if (model%srp_enabled .and. model%srp_cr_area_over_mass > 0.0_rk) then
          a = a + model%srp_cr_area_over_mass * u_srp
        end if
      end if
    end if

    ! 7. EIH 1PN relativity
    a = a + eih_relative_post_newtonian_acceleration(r, v, pos, vel, gm, earth_col)

    ! 8. Optional constant Sun-referenced RTN empirical force
    if (model%include_empirical) then
      a = a + matmul(sun_rtn_basis(helio), model%emp_sun_rtn)
    end if

    if (present(srp_unit)) srp_unit = u_srp
    if (present(pos_jacobian)) pos_jacobian = g_mat
    if (present(heliocentric)) heliocentric = helio
    if (present(srp_axis_deriv)) srp_axis_deriv = d_axis
    status = 0_ik
  end subroutine apsis_cislunar_accel

  subroutine apsis_cislunar_initial_state(model, state_frame, state, q0, v0)
    type(apsis_cislunar_model_t), intent(inout) :: model
    character(len=*), intent(in) :: state_frame
    real(rk), intent(in) :: state(6)
    real(rk), intent(out) :: q0(3), v0(3)

    type(de442_barycentric_kinematics_receipt_t) :: earth0
    type(de442_dsx_local_transform_receipt_t) :: dsx_in
    type(epoch_t) :: ev_ep
    real(rk) :: tau, a(3), st_rel(6)
    integer(ik) :: pass, st

    earth0 = model%ephemeris%value%earth_kinematics_at(model%tdb_start)
    if (.not. earth0%has_value) call fail_msg('initial Earth state failed')
    select case (trim(state_frame))
    case ('BCRS')
      q0 = state(1:3) - earth0%position_m
      v0 = state(4:6) - earth0%velocity_m_per_s
    case ('EARTH_RELATIVE_BCRS')
      q0 = state(1:3)
      v0 = state(4:6)
    case ('GCRS')
      tau = 0.0_rk
      do pass = 1_ik, 2_ik
        ev_ep = make_epoch(model%tdb_start%jd%part1, model%tdb_start%jd%part2 - tau / 86400.0_rk, &
            time_scale_tdb)
        dsx_in = evaluate_de442_dsx_local_inverse(model%ephemeris%value, ev_ep, state, &
            coordinate_contract=de442_dsx_coordinates_tdb_to_tt)
        if (.not. dsx_in%has_value) call fail_msg('GCRS->BCRS DSX failed')
        tau = dsx_in%coordinate_time_offset_seconds
      end do
      st_rel = dsx_in%state_relative_bcrs
      call apsis_cislunar_accel(model, -tau, st_rel(1:3), st_rel(4:6), a, st)
      q0 = st_rel(1:3) + st_rel(4:6) * tau + 0.5_rk * a * tau * tau
      v0 = st_rel(4:6) + a * tau
    case default
      call fail_msg('unsupported state_frame: ' // trim(state_frame))
    end select
  end subroutine apsis_cislunar_initial_state

  subroutine export_cislunar_gcrs_csv(model, gcrs_path, t_tt_start_s, output_step_s, tdb_targets, &
      pos_rel, vel_rel)
    type(apsis_cislunar_model_t), intent(inout) :: model
    character(len=*), intent(in) :: gcrs_path
    real(rk), intent(in) :: t_tt_start_s, output_step_s, tdb_targets(:), pos_rel(:,:), vel_rel(:,:)

    integer(ik) :: u_g, i, k, n_pts, ios, st
    real(rk) :: tau, dt, q_ev(3), v_ev(3), a_geo(3), lead_s
    type(epoch_t) :: tt_i, tdb_ev
    type(time_conversion_result_t) :: tai_i, utc_i
    type(calendar_result_t) :: cal
    type(de442_barycentric_kinematics_receipt_t) :: earth_ev
    type(de442_dsx_local_transform_receipt_t) :: dsx_fw
    logical :: exists

    inquire(file=trim(gcrs_path), exist=exists)
    if (exists) call fail_msg('GCRS output file already exists: ' // trim(gcrs_path))
    open(newunit=u_g, file=trim(gcrs_path), status='new', action='write', iostat=ios)
    if (ios /= 0) call fail_msg('cannot create GCRS output: ' // trim(gcrs_path))
    write(u_g, '(A)') '# Apsis Cislunar GCRS ephemeris (strict integer-minute UTC, DSX B1.3 inverted simultaneity)'
    write(u_g, '(A)') 'utc,lead_s,x_gcrs_m,y_gcrs_m,z_gcrs_m,vx_gcrs_m_s,vy_gcrs_m_s,vz_gcrs_m_s'

    n_pts = size(tdb_targets, kind=ik)
    do i = 1_ik, n_pts
      lead_s = real(i - 1_ik, rk) * output_step_s
      tt_i = make_epoch(model%tt_start%jd%part1, &
          model%tt_start%jd%part2 + (t_tt_start_s + lead_s) / 86400.0_rk, time_scale_tt)
      tai_i = tt_to_tai(tt_i)
      utc_i = tai_to_utc(tai_i%epoch)
      cal = utc_to_calendar(utc_i%epoch, 3_ik)

      call apsis_cislunar_accel(model, tdb_targets(i), pos_rel(1:3, i), vel_rel(1:3, i), a_geo, st)
      tau = 0.0_rk
      do k = 1_ik, 4_ik
        dt = -tau
        q_ev = pos_rel(1:3, i) + dt * vel_rel(1:3, i) + 0.5_rk * dt * dt * a_geo
        v_ev = vel_rel(1:3, i) + dt * a_geo
        tdb_ev = make_epoch(model%tdb_start%jd%part1, &
            model%tdb_start%jd%part2 + (tdb_targets(i) + dt) / 86400.0_rk, time_scale_tdb)
        earth_ev = model%ephemeris%value%earth_kinematics_at(tdb_ev)
        if (.not. earth_ev%has_value) call fail_msg('Earth kinematics failed in GCRS export')
        dsx_fw = evaluate_de442_dsx_local_forward(model%ephemeris%value, tdb_ev, &
            [earth_ev%position_m + q_ev, earth_ev%velocity_m_per_s + v_ev], &
            coordinate_contract=de442_dsx_coordinates_tdb_to_tt)
        if (.not. dsx_fw%has_value) call fail_msg('DSX forward failed in GCRS export')
        tau = dsx_fw%coordinate_time_offset_seconds
      end do
      write(u_g, '(I4.4,"-",I2.2,"-",I2.2,"T",I2.2,":",I2.2,":",I2.2,".",I3.3,"Z,",F0.3,6(",",ES24.16E3))') &
          cal%year, cal%month, cal%day, cal%hour, cal%minute, cal%second, cal%fraction, &
          lead_s, dsx_fw%state_gcrs
    end do
    close(u_g)
  end subroutine export_cislunar_gcrs_csv

  subroutine ksg_cislunar_cb(time, position, velocity, acceleration, status)
    real(rk), intent(in) :: time, position(:), velocity(:)
    real(rk), intent(out) :: acceleration(:)
    integer(ik), intent(out) :: status
    call apsis_cislunar_accel(active_model, time, position(1:3), velocity(1:3), &
        acceleration(1:3), status)
  end subroutine ksg_cislunar_cb

  subroutine run_apsis_cislunar_cli(config_path, output_path, data_root, gcrs_output_cli)
    character(len=*), intent(in) :: config_path, output_path, data_root
    character(len=*), intent(in), optional :: gcrs_output_cli

    character(len=64) :: epoch_utc = '', state_frame = '', ephemeris = '', srp_mode = ''
    character(len=512) :: eop_manifest = '', srp_source = '', public_parameter_file = ''
    character(len=512) :: srp_shape_source = '', srp_table_file = '', moon_surface_source = '', gcrs_output_file = ''
    real(rk) :: state(6) = 0.0_rk, start_days = 0.0_rk, span_days = 7.0_rk, output_step_seconds = 60.0_rk
    real(rk) :: mass_kg = 0.0_rk, srp_area_m2 = 0.0_rk, srp_reflectivity = 0.0_rk
    real(rk) :: srp_area_to_mass_m2_per_kg = 0.0_rk, moon_surface_radius_m = 0.0_rk
    real(rk) :: cylinder_length_m = 0.0_rk, cylinder_diameter_m = 0.0_rk
    real(rk) :: spin_axis_ra_deg = -999.0_rk, spin_axis_dec_deg = -999.0_rk
    real(rk) :: srp_specular = -1.0_rk, srp_diffuse = -1.0_rk, srp_cylinder_scale = 0.0_rk
    real(rk) :: emp_sun_rtn(3) = 0.0_rk
    namelist /cislunar/ epoch_utc, state_frame, state, ephemeris, srp_mode, start_days, span_days, &
        output_step_seconds, eop_manifest, mass_kg, srp_area_m2, srp_reflectivity, &
        srp_area_to_mass_m2_per_kg, srp_source, public_parameter_file, &
        cylinder_length_m, cylinder_diameter_m, spin_axis_ra_deg, spin_axis_dec_deg, &
        srp_specular, srp_diffuse, srp_cylinder_scale, srp_shape_source, srp_table_file, &
        emp_sun_rtn, moon_surface_radius_m, moon_surface_source, gcrs_output_file

    type(apsis_cislunar_model_t), target :: model
    type(spacecraft_parameter_input_t) :: sc_user, sc_pub
    type(spacecraft_parameters_t) :: sc_res
    type(de442_barycentric_kinematics_receipt_t) :: earth_i
    type(de442_barycentric_kinematics_batch_receipt_t) :: pair
    type(ksg_options_t) :: ksg_opt, ksg_fine
    type(ksg_result_t) :: ksg_res, ksg_bwd, ksg_sub
    type(epoch_t) :: tdb_i, tt_i, when2(2)
    type(time_conversion_result_t) :: conv, tai_i, utc_i
    type(calendar_result_t) :: cal
    real(rk) :: q0(3), v0(3), cr_am, span_s, step_s, t_start_s, t_end_s, r_bcrs(3), v_bcrs(3), surface_r, moon_d
    real(rk), allocatable :: targets(:), targets_tt(:), t_bwd(:), t_fwd(:), pos_all(:,:), vel_all(:,:), sub_t(:)
    integer(ik), allocatable :: bwd_idx(:), fwd_idx(:)
    character(len=512) :: gcrs_dest, impact_line, sc_msg
    integer(ik) :: u_in, u_out, ios, n_pts, n_pts_valid, n_bwd, n_fwd, i_b, i_f, i, k, chk_idx, n_written, impact_idx
    logical :: ok, exists, srp_on, cyl_on, impacted

    inquire(file=trim(output_path), exist=exists)
    if (exists) call fail_msg('output file already exists: ' // trim(output_path))
    open(newunit=u_in, file=trim(config_path), status='old', action='read', iostat=ios)
    if (ios /= 0) call fail_msg('cannot open config: ' // trim(config_path))
    read(u_in, nml=cislunar, iostat=ios)
    close(u_in)
    if (ios /= 0) call fail_msg('failed reading &cislunar namelist')

    gcrs_dest = trim(gcrs_output_file)
    if (present(gcrs_output_cli)) then
      if (len_trim(gcrs_output_cli) > 0) gcrs_dest = trim(gcrs_output_cli)
    end if

    srp_on = (trim(srp_mode) == 'cannonball')
    cyl_on = (trim(srp_mode) == 'spinning-cylinder')
    if (srp_area_to_mass_m2_per_kg > 0.0_rk) then
      cr_am = srp_reflectivity * srp_area_to_mass_m2_per_kg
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
      cr_am = sc_res%reflectivity%value * (sc_res%srp_area_m2%value / sc_res%mass_kg%value)
    end if

    call apsis_cislunar_load(model, data_root, ephemeris, eop_manifest, epoch_utc, srp_on, cr_am, ok)
    if (.not. ok) call fail_msg('model load failed')
    if (cyl_on) then
      if (len_trim(srp_table_file) > 0) then
        call load_spinning_srp_table(model, srp_table_file, mass_kg, &
            spin_axis_ra_deg, spin_axis_dec_deg, srp_cylinder_scale)
      else
        call configure_spinning_cylinder_srp(model, cylinder_length_m, cylinder_diameter_m, mass_kg, &
            spin_axis_ra_deg, spin_axis_dec_deg, srp_specular, srp_diffuse, srp_cylinder_scale)
      end if
    end if
    if (any(abs(emp_sun_rtn) > 0.0_rk)) then
      model%include_empirical = .true.
      model%emp_sun_rtn = emp_sun_rtn
    end if

    call apsis_cislunar_initial_state(model, state_frame, state, q0, v0)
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
    allocate(targets(n_pts), targets_tt(n_pts), pos_all(3, n_pts), vel_all(3, n_pts))
    do i = 1_ik, n_pts
      targets_tt(i) = t_start_s + real(i - 1_ik, rk) * step_s
      tt_i = make_epoch(model%tt_start%jd%part1, &
          model%tt_start%jd%part2 + targets_tt(i) / 86400.0_rk, &
          time_scale_tt)
      conv = tt_to_tdb_geocentric(tt_i)
      if (.not. conv%has_value) call fail_msg('TT->TDB target conversion failed')
      targets(i) = ((conv%epoch%jd%part1 - model%tdb_start%jd%part1) + &
          (conv%epoch%jd%part2 - model%tdb_start%jd%part2)) * 86400.0_rk
    end do

    active_model => model
    ksg_opt%step_seconds = 60.0_rk
    ksg_opt%order = 14_ik
    ksg_opt%compensated = .true.
    write(output_unit, '(A,A,A,F0.3,A,F0.3,A,F0.1,A,I0)') 'Apsis Cislunar forecast start: epoch=', &
        trim(epoch_utc), ' start_days=', start_days, ' end_days=', t_end_s / 86400.0_rk, &
        ' step_s=', step_s, ' points=', n_pts
    write(output_unit, '(A,A,A,A,A,A,A,ES11.4)') '[detail]   frame=', trim(state_frame), &
        ' ephemeris=', trim(ephemeris), ' srp_mode=', trim(srp_mode), ' cr_am=', cr_am
    write(output_unit, '(A,3(F16.3,","),2(F12.4,","),F12.4,A)') &
        '[detail]   init_state_bcrs_rel=[', q0, v0, ']'
    flush(output_unit)

    n_bwd = count(targets < 0.0_rk, kind=ik)
    n_fwd = n_pts - n_bwd
    n_pts_valid = n_pts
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
      call ksg_propagate_targets(0.0_rk, q0, v0, t_bwd, ksg_cislunar_cb, ksg_opt, ksg_bwd)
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
      call ksg_propagate_targets(0.0_rk, q0, v0, t_fwd, ksg_cislunar_cb, ksg_opt, ksg_res)
      if (ksg_res%valid .and. ksg_res%status == ksg_status_ok) then
        do i_f = 1_ik, n_fwd
          pos_all(:, fwd_idx(i_f)) = ksg_res%target_positions(:, i_f)
          vel_all(:, fwd_idx(i_f)) = ksg_res%target_velocities(:, i_f)
        end do
      else if (ksg_res%status == ksg_status_rhs_failed .and. ksg_res%completed_targets >= 1_ik) then
        do i_f = 1_ik, ksg_res%completed_targets
          pos_all(:, fwd_idx(i_f)) = ksg_res%target_positions(:, i_f)
          vel_all(:, fwd_idx(i_f)) = ksg_res%target_velocities(:, i_f)
        end do
        if (step_s >= 0.0_rk) then
          n_pts_valid = fwd_idx(ksg_res%completed_targets)
        else
          n_pts_valid = n_bwd + ksg_res%completed_targets
        end if
        write(output_unit, '(A,I0,A,I0,A)') &
            'Apsis cislunar forecast stopped early (impact or force boundary) after ', &
            n_pts_valid, '/', n_pts, ' points'
        flush(output_unit)
      else
        call fail_msg('KSG14 propagation failed')
      end if
    end if
    write(output_unit, '(A,I0,A,I0)') '[detail]   ksg14_stats: accepted_steps=', &
        ksg_res%accepted_steps, ' force_evaluations=', model%force_evaluations
    do k = 0_ik, 4_ik
      chk_idx = max(1_ik, min(n_pts_valid, 1_ik + (k * (n_pts_valid - 1_ik)) / 4_ik))
      if (k > 0_ik .and. chk_idx == 1_ik .and. n_pts_valid == 1_ik) cycle
      write(output_unit, '(A,I0,A,I0,A,F0.1,A,F10.2,A,F7.4)') '[detail]   checkpoint ', &
          chk_idx, '/', n_pts_valid, ' tdb_s=', targets(chk_idx), &
          ' r_earth_rel_km=', norm2(pos_all(:, chk_idx)) / 1000.0_rk, &
          ' v_km_s=', norm2(vel_all(:, chk_idx)) / 1000.0_rk
    end do
    flush(output_unit)

    surface_r = merge(moon_surface_radius_m, lunar_iau_mean_radius_m, moon_surface_radius_m > 0.0_rk)
    impacted = .false.; impact_idx = n_pts_valid; impact_line = ''
    open(newunit=u_out, file=trim(output_path), status='new', action='write', iostat=ios)
    if (ios /= 0) call fail_msg('cannot create output: ' // trim(output_path))
    write(u_out, '(A)') '# Apsis cislunar forecast (KSG14/60s, EIH 1PN)'
    write(u_out, '(A)') 'utc,tdb_seconds,x_bcrs_m,y_bcrs_m,z_bcrs_m,vx_bcrs_m_s,vy_bcrs_m_s,vz_bcrs_m_s'
    n_written = 0_ik
    do i = 1_ik, n_pts_valid
      tdb_i = make_epoch(model%tdb_start%jd%part1, &
          model%tdb_start%jd%part2 + targets(i) / 86400.0_rk, time_scale_tdb)
      when2 = tdb_i
      pair = model%ephemeris%value%kinematics_batch([399_ik, 301_ik], when2)
      earth_i = pair%values(1)
      moon_d = norm2(earth_i%position_m + pos_all(:, i) - pair%values(2)%position_m)
      if ((moon_d <= surface_r .or. (model%has_lunar_entry .and. &
          model%first_lunar_entry_tdb_s >= targets(i - 1_ik) .and. &
          model%first_lunar_entry_tdb_s <= targets(i))) .and. i > 1_ik) then
        impacted = .true.
        impact_idx = i - 1_ik
        call locate_lunar_impact(model, targets(i - 1_ik), targets(i), &
            pos_all(:, i - 1_ik), vel_all(:, i - 1_ik), &
            surface_r, moon_surface_source, impact_line)
        write(u_out, '(A)') trim(impact_line)
        write(output_unit, '(A)') trim(impact_line)
        flush(output_unit)
        exit
      end if
      r_bcrs = earth_i%position_m + pos_all(:, i)
      v_bcrs = earth_i%velocity_m_per_s + vel_all(:, i)
      tt_i = make_epoch(model%tt_start%jd%part1, &
          model%tt_start%jd%part2 + targets_tt(i) / 86400.0_rk, time_scale_tt)
      tai_i = tt_to_tai(tt_i)
      utc_i = tai_to_utc(tai_i%epoch)
      cal = utc_to_calendar(utc_i%epoch, 3_ik)
      write(u_out, '(I4.4,"-",I2.2,"-",I2.2,"T",I2.2,":",I2.2,":",I2.2,".",I3.3,",",F0.3,6(",",ES24.16E3))') &
          cal%year, cal%month, cal%day, cal%hour, cal%minute, cal%second, cal%fraction, &
          targets(i), r_bcrs, v_bcrs
      n_written = n_written + 1_ik
    end do
    close(u_out)

    if (len_trim(gcrs_dest) > 0) then
      call export_cislunar_gcrs_csv(model, gcrs_dest, t_start_s, step_s, &
          targets(1:n_written), pos_all(:, 1:n_written), &
          vel_all(:, 1:n_written))
    end if
    nullify(active_model)
    write(output_unit, '(A,I0,A,I0,A,L1)') 'Apsis cislunar forecast complete: points=', n_written, &
        ' force_evaluations=', model%force_evaluations, ' impacted=', impacted
  end subroutine run_apsis_cislunar_cli

  subroutine locate_lunar_impact(model, t0, t1_lim, q0, v0, surf_r, surf_src, impact_line)
    type(apsis_cislunar_model_t), intent(inout) :: model
    real(rk), intent(in) :: t0, t1_lim, q0(3), v0(3), surf_r
    character(len=*), intent(in) :: surf_src
    character(len=*), intent(out) :: impact_line

    integer(ik) :: n_sec, i, iter
    real(rk), allocatable :: ts(:)
    type(ksg_options_t) :: opt_f, opt_c
    type(ksg_result_t) :: res_f, res_c
    real(rk) :: st0(6), st1(6), lo, hi, mid, pos(3), vel(3), fixed(3), lat, lon, ang, t_imp
    real(rk) :: me_to_pa(3, 3), h, ta, tb, t_start, t_end_s, q_start(3), v_start(3), t_coarse(1)
    type(epoch_t) :: when2(2), tdb_imp
    type(de442_barycentric_kinematics_batch_receipt_t) :: pair
    type(pck_rotation_result_t) :: mrot
    type(time_conversion_result_t) :: tt_i, tai_i, utc_i
    type(calendar_result_t) :: cal

    t_start = t0; q_start = q0; v_start = v0
    t_end_s = t1_lim
    if (model%has_lunar_entry) then
      if (model%first_lunar_entry_tdb_s > t0 + 180.0_rk .and. model%first_lunar_entry_tdb_s < t1_lim) then
        t_coarse(1) = model%first_lunar_entry_tdb_s - 120.0_rk
        opt_c%step_seconds = 60.0_rk; opt_c%order = 14_ik; opt_c%compensated = .true.
        call ksg_propagate_targets(t0, q0, v0, t_coarse, ksg_cislunar_cb, opt_c, res_c)
        if (res_c%valid .and. res_c%completed_targets >= 1_ik) then
          t_start = t_coarse(1)
          q_start = res_c%target_positions(:, 1)
          v_start = res_c%target_velocities(:, 1)
        end if
      end if
      t_end_s = min(t1_lim, model%first_lunar_entry_tdb_s + 120.0_rk)
    end if

    n_sec = max(1_ik, int(ceiling(t_end_s - t_start), ik))
    allocate(ts(n_sec))
    do i = 1_ik, n_sec; ts(i) = t_start + real(i, rk); end do
    opt_f%step_seconds = 1.0_rk; opt_f%order = 14_ik; opt_f%compensated = .true.
    call ksg_propagate_targets(t_start, q_start, v_start, ts, ksg_cislunar_cb, opt_f, res_f)
    if (.not. res_f%valid) then
      if (res_f%status == ksg_status_rhs_failed .and. res_f%completed_targets >= 1_ik) then
        n_sec = res_f%completed_targets
      else
        call fail_msg('1s impact search failed')
      end if
    end if

    call moon_rel_at(t_start, q_start, v_start, st0); ta = t_start
    do i = 1_ik, n_sec
      call moon_rel_at(ts(i), res_f%target_positions(:, i), res_f%target_velocities(:, i), st1)
      tb = ts(i)
      if (norm2(st1(1:3)) <= surf_r) exit
      st0 = st1; ta = tb
    end do
    h = tb - ta; lo = 0.0_rk; hi = 1.0_rk
    do iter = 1_ik, 60_ik
      mid = 0.5_rk * (lo + hi)
      call hermite6(st0, st1, h, mid, pos, vel)
      if (norm2(pos) > surf_r) then; lo = mid; else; hi = mid; end if
    end do
    mid = 0.5_rk * (lo + hi)
    call hermite6(st0, st1, h, mid, pos, vel)
    t_imp = ta + mid * h
    tdb_imp = make_epoch(model%tdb_start%jd%part1, model%tdb_start%jd%part2 + t_imp / 86400.0_rk, time_scale_tdb)
    mrot = model%moon_pck%value%rotation_at(tdb_imp)
    me_to_pa = matmul(rot_ax(3, 67.8526_rk * arcsec_rad), &
        matmul(rot_ax(2, 78.6944_rk * arcsec_rad), rot_ax(1, 0.2785_rk * arcsec_rad)))
    fixed = matmul(transpose(me_to_pa), matmul(mrot%inertial_to_body_fixed, pos))
    lat = asin(fixed(3) / norm2(fixed)) * 180.0_rk / pi
    lon = modulo(atan2(fixed(2), fixed(1)) * 180.0_rk / pi, 360.0_rk)
    ang = acos(-dot_product(pos, vel) / (norm2(pos) * norm2(vel))) * 180.0_rk / pi
    tt_i = tdb_to_tt_geocentric(tdb_imp)
    tai_i = tt_to_tai(tt_i%epoch)
    utc_i = tai_to_utc(tai_i%epoch)
    cal = utc_to_calendar(utc_i%epoch, 3_ik)
    write(impact_line, '(A,I4.4,"-",I2.2,"-",I2.2,"T",I2.2,":",I2.2,":",I2.2,".",I3.3,A,F0.3,A,F0.3,A,A,A,F0.4,A,F0.4,A,F0.2,A,F0.2,A,I0)') &
        '# lunar impact UTC ', cal%year, cal%month, cal%day, cal%hour, cal%minute, cal%second, cal%fraction, &
        '; TDB s ', t_imp, '; surface radius m ', surf_r, ' (', trim(merge('IAU mean 1737.4 km', trim(surf_src), len_trim(surf_src)==0)), &
        '); ME DE421 lat ', lat, ' lon ', lon, '; speed m/s ', norm2(vel), '; nadir_deg ', ang, &
        '; inside_1738km_evals ', model%inside_lunar_ref_sphere
  contains
    subroutine moon_rel_at(t_s, q_r, v_r, mr)
      real(rk), intent(in) :: t_s, q_r(3), v_r(3)
      real(rk), intent(out) :: mr(6)
      when2 = make_epoch(model%tdb_start%jd%part1, model%tdb_start%jd%part2 + t_s / 86400.0_rk, time_scale_tdb)
      pair = model%ephemeris%value%kinematics_batch([399_ik, 301_ik], when2)
      mr(1:3) = pair%values(1)%position_m + q_r - pair%values(2)%position_m
      mr(4:6) = pair%values(1)%velocity_m_per_s + v_r - pair%values(2)%velocity_m_per_s
    end subroutine moon_rel_at
  end subroutine locate_lunar_impact

  pure subroutine hermite6(s0, s1, h, f, p, v)
    real(rk), intent(in) :: s0(6), s1(6), h, f
    real(rk), intent(out) :: p(3), v(3)
    real(rk) :: f2, f3
    f2 = f * f; f3 = f2 * f
    p = (2*f3 - 3*f2 + 1)*s0(1:3) + (f3 - 2*f2 + f)*h*s0(4:6) + (-2*f3 + 3*f2)*s1(1:3) + (f3 - f2)*h*s1(4:6)
    v = (6*f2 - 6*f)/h*s0(1:3) + (3*f2 - 4*f + 1)*s0(4:6) + (-6*f2 + 6*f)/h*s1(1:3) + (3*f2 - 2*f)*s1(4:6)
  end subroutine hermite6

  pure function rot_ax(ax, ang) result(m)
    integer, intent(in) :: ax
    real(rk), intent(in) :: ang
    real(rk) :: m(3, 3), c, s
    c = cos(ang); s = sin(ang)
    if (ax == 1) then
      m = reshape([1.0_rk, 0.0_rk, 0.0_rk, 0.0_rk, c, -s, 0.0_rk, s, c], [3, 3])
    else if (ax == 2) then
      m = reshape([c, 0.0_rk, s, 0.0_rk, 1.0_rk, 0.0_rk, -s, 0.0_rk, c], [3, 3])
    else
      m = reshape([c, -s, 0.0_rk, s, c, 0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk], [3, 3])
    end if
  end function rot_ax

  function parse_iso_utc(text) result(conv)
    character(len=*), intent(in) :: text
    type(time_conversion_result_t) :: conv
    integer(ik) :: yr, mo, dy, hr, mn
    real(rk) :: sec
    integer :: io
    sec = 0.0_rk
    read(text, '(I4,1X,I2,1X,I2,1X,I2,1X,I2,1X)', iostat=io) yr, mo, dy, hr, mn
    if (io == 0 .and. len_trim(text) >= 19) read(text(18:len_trim(text)), *, iostat=io) sec
    if (io /= 0 .or. len_trim(text) < 19) then
      conv%has_value = .false.; return
    end if
    conv = utc_from_calendar(yr, mo, dy, hr, mn, sec)
  end function parse_iso_utc

  subroutine fail_msg(msg)
    character(len=*), intent(in) :: msg
    write(error_unit, '(A)') 'Apsis error: ' // trim(msg)
    error stop 1
  end subroutine fail_msg

end module apsis_cislunar
