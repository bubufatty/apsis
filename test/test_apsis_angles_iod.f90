program test_apsis_angles_iod
  use apsis_kinds, only: ik => i32, rk => r64
  use apsis_angles_iod, only: angles_iod_result_t, gauss_angles_iod, &
      iod_status_degenerate_geometry, iod_status_invalid_input, iod_status_ok, &
      radec_to_unit_vector
  implicit none

  real(rk), parameter :: mu_earth = 3.986004415e14_rk
  real(rk), parameter :: pi = 3.1415926535897932384626433832795_rk
  real(rk), parameter :: omega_earth = 7.2921150e-5_rk
  real(rk), parameter :: re_earth = 6378136.3_rk

  ! Test 1: LEO orbit (700 km altitude, inclined 53 deg, 180 s spacing)
  call run_case('LEO', 7078136.3_rk, 0.002_rk, 53.0_rk, 40.0_rk, 20.0_rk, 0.0_rk, &
      [0.0_rk, 180.0_rk, 360.0_rk], 35.0_rk, 110.0_rk, 100.0_rk, 1.0_rk)

  ! Test 2: MEO orbit (GPS-like, a = 26560 km, e = 0.01, 1800 s spacing)
  call run_case('MEO', 26560000.0_rk, 0.01_rk, 55.0_rk, 15.0_rk, 10.0_rk, 0.0_rk, &
      [0.0_rk, 1800.0_rk, 3600.0_rk], 30.0_rk, 105.0_rk, 3.0e5_rk, 50.0_rk)

  ! Test 3: Eccentric HEO orbit (a = 15000 km, e = 0.25, 600 s spacing)
  call run_case('HEO', 15000000.0_rk, 0.25_rk, 63.4_rk, 25.0_rk, 270.0_rk, 30.0_rk, &
      [0.0_rk, 600.0_rk, 1200.0_rk], 40.0_rk, 120.0_rk, 5.0e5_rk, 100.0_rk)

  ! Test 4: GEO orbit (a = 42164 km, 3600 s spacing)
  call run_case('GEO', 42164000.0_rk, 0.0005_rk, 0.1_rk, 0.0_rk, 0.0_rk, 20.0_rk, &
      [0.0_rk, 3600.0_rk, 7200.0_rk], 20.0_rk, 15.0_rk, 1.0e6_rk, 150.0_rk)

  ! Test 5: Degenerate (coplanar LOS) geometry must fail cleanly
  call test_degenerate()

  ! Test 6: Invalid input (non-increasing times) must fail cleanly
  call test_invalid()

  print '(A)', 'PASS test_apsis_angles_iod'

contains

  subroutine run_case(label, a, e, inc_deg, raan_deg, argp_deg, m0_deg, times, &
      sta_lat_deg, sta_lon_deg, pos_tol_m, vel_tol_m_s)
    character(len=*), intent(in) :: label
    real(rk), intent(in) :: a, e, inc_deg, raan_deg, argp_deg, m0_deg
    real(rk), intent(in) :: times(3), sta_lat_deg, sta_lon_deg, pos_tol_m, vel_tol_m_s
    real(rk) :: obs_pos(3, 3), los(3, 3), r_true(3, 3), v_true(3, 3), rho_vec(3)
    real(rk) :: pos_err, vel_err, ra, dec
    type(angles_iod_result_t) :: res
    integer(ik) :: i

    do i = 1_ik, 3_ik
      call kepler_state_3d(a, e, inc_deg, raan_deg, argp_deg, m0_deg, times(i), &
          r_true(:, i), v_true(:, i))
      obs_pos(:, i) = station_position(sta_lat_deg, sta_lon_deg, times(i))
      rho_vec = r_true(:, i) - obs_pos(:, i)
      ra = atan2(rho_vec(2), rho_vec(1))
      dec = asin(rho_vec(3) / norm2(rho_vec))
      los(:, i) = radec_to_unit_vector(ra, dec)
    end do

    call gauss_angles_iod(times, obs_pos, los, mu_earth, res, refine_iterations=25_ik)
    if (.not. res%valid .or. res%status /= iod_status_ok) then
      print '(A,A,I0,A,A)', trim(label), ' FAILED status=', res%status, ' msg=', trim(res%message)
      error stop 'angles IOD case failed'
    end if

    pos_err = norm2(res%position_m - r_true(:, 2))
    vel_err = norm2(res%velocity_m_per_s - v_true(:, 2))
    print '(A,A,ES11.4,A,ES11.4,A,I0,A,I0)', trim(label), ' pos_err(m)=', pos_err, &
        ' vel_err(m/s)=', vel_err, ' roots=', res%root_count, ' ref_iters=', res%refine_iterations_used
    if (pos_err > pos_tol_m .or. vel_err > vel_tol_m_s) then
      error stop 'angles IOD accuracy above tolerance'
    end if
  end subroutine run_case

  subroutine test_degenerate()
    real(rk) :: times(3), obs_pos(3, 3), los(3, 3)
    type(angles_iod_result_t) :: res
    times = [0.0_rk, 60.0_rk, 120.0_rk]
    obs_pos(:, 1) = [re_earth, 0.0_rk, 0.0_rk]
    obs_pos(:, 2) = [re_earth, 0.0_rk, 0.0_rk]
    obs_pos(:, 3) = [re_earth, 0.0_rk, 0.0_rk]
    los(:, 1) = [1.0_rk, 0.0_rk, 0.0_rk]
    los(:, 2) = [cos(0.1_rk), sin(0.1_rk), 0.0_rk]
    los(:, 3) = [cos(0.2_rk), sin(0.2_rk), 0.0_rk]
    call gauss_angles_iod(times, obs_pos, los, mu_earth, res)
    if (res%valid .or. res%status /= iod_status_degenerate_geometry) then
      error stop 'degenerate geometry was not rejected'
    end if
    print '(A)', 'degenerate geometry rejected OK'
  end subroutine test_degenerate

  subroutine test_invalid()
    real(rk) :: times(3), obs_pos(3, 3), los(3, 3)
    type(angles_iod_result_t) :: res
    times = [60.0_rk, 60.0_rk, 120.0_rk]
    obs_pos = 0.0_rk
    los = reshape([1.0_rk, 0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk], [3, 3])
    call gauss_angles_iod(times, obs_pos, los, mu_earth, res)
    if (res%valid .or. res%status /= iod_status_invalid_input) then
      error stop 'invalid times were not rejected'
    end if
    print '(A)', 'invalid input rejected OK'
  end subroutine test_invalid

  pure function station_position(lat_deg, lon_deg, t_s) result(r)
    real(rk), intent(in) :: lat_deg, lon_deg, t_s
    real(rk) :: r(3)
    real(rk) :: lat, theta
    lat = lat_deg * pi / 180.0_rk
    theta = lon_deg * pi / 180.0_rk + omega_earth * t_s
    r(1) = re_earth * cos(lat) * cos(theta)
    r(2) = re_earth * cos(lat) * sin(theta)
    r(3) = re_earth * sin(lat)
  end function station_position

  pure subroutine kepler_state_3d(a, e, inc_deg, raan_deg, argp_deg, m0_deg, t_s, r_eci, v_eci)
    real(rk), intent(in) :: a, e, inc_deg, raan_deg, argp_deg, m0_deg, t_s
    real(rk), intent(out) :: r_eci(3), v_eci(3)
    real(rk) :: d2r, inc, raan, argp, n_mean, m_anom, ea, dea, r_mag, fac
    real(rk) :: r_pqw(3), v_pqw(3)
    real(rk) :: co, so, cw, sw, ci, si, q(3, 3)
    integer(ik) :: it

    d2r = pi / 180.0_rk
    inc = inc_deg * d2r
    raan = raan_deg * d2r
    argp = argp_deg * d2r
    n_mean = sqrt(mu_earth / (a ** 3))
    m_anom = modulo(m0_deg * d2r + n_mean * t_s, 2.0_rk * pi)
    ea = m_anom
    do it = 1_ik, 25_ik
      dea = -(ea - e * sin(ea) - m_anom) / (1.0_rk - e * cos(ea))
      ea = ea + dea
      if (abs(dea) < 1.0e-15_rk) exit
    end do
    r_mag = a * (1.0_rk - e * cos(ea))
    fac = sqrt(mu_earth * a) / r_mag
    r_pqw = [a * (cos(ea) - e), a * sqrt(1.0_rk - e * e) * sin(ea), 0.0_rk]
    v_pqw = [-fac * sin(ea), fac * sqrt(1.0_rk - e * e) * cos(ea), 0.0_rk]

    co = cos(raan); so = sin(raan)
    cw = cos(argp); sw = sin(argp)
    ci = cos(inc);  si = sin(inc)
    q(1, 1) = co * cw - so * sw * ci
    q(1, 2) = -co * sw - so * cw * ci
    q(1, 3) = so * si
    q(2, 1) = so * cw + co * sw * ci
    q(2, 2) = -so * sw + co * cw * ci
    q(2, 3) = -co * si
    q(3, 1) = sw * si
    q(3, 2) = cw * si
    q(3, 3) = ci
    r_eci = matmul(q, r_pqw)
    v_eci = matmul(q, v_pqw)
  end subroutine kepler_state_3d

end program test_apsis_angles_iod
