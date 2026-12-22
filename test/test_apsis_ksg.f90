program test_apsis_ksg
  use apsis_kinds, only: ik => i32, rk => r64
  use apsis_ksg, only: ksg_options_t, ksg_result_t, ksg_propagate, &
      ksg_propagate_targets, ksg_status_ok
  implicit none

  real(rk), parameter :: mu_earth = 3.986004415e14_rk
  real(rk), parameter :: pi = 3.1415926535897932384626433832795_rk
  real(rk) :: a, e, n_mean, span_s, q0(3), v0(3), q_exact(3), v_exact(3)
  real(rk) :: pos_err, vel_err, targets(5), max_interp_err
  type(ksg_options_t) :: opt
  type(ksg_result_t) :: res, res_back
  integer(ik) :: i

  ! Test 1: 7-day LAGEOS-like eccentric Keplerian orbit (a = 12270 km, e = 0.0045)
  a = 12270000.0_rk
  e = 0.0045_rk
  n_mean = sqrt(mu_earth / (a ** 3))
  span_s = 7.0_rk * 86400.0_rk
  call kepler_state(a, e, n_mean, 0.0_rk, q0, v0)
  call kepler_state(a, e, n_mean, span_s, q_exact, v_exact)

  opt%step_seconds = 60.0_rk
  opt%order = 14_ik
  opt%compensated = .true.
  call ksg_propagate(0.0_rk, q0, v0, span_s, two_body_accel, opt, res)
  if (.not. res%valid .or. res%status /= ksg_status_ok) error stop 'forward 7-day failed'

  pos_err = norm2(res%final_position - q_exact)
  vel_err = norm2(res%final_velocity - v_exact)
  print '(A,ES12.4,A,ES12.4,A,I0)', '7d forward pos_err(m)=', pos_err, &
      ' vel_err(m/s)=', vel_err, ' fevals=', res%force_evaluations
  if (pos_err > 1.0e-4_rk .or. vel_err > 1.0e-7_rk) error stop 'forward 7-day accuracy failed'

  ! Test 2: Backward 7-day round-trip back to t = 0
  call ksg_propagate(span_s, res%final_position, res%final_velocity, 0.0_rk, two_body_accel, opt, res_back)
  if (.not. res_back%valid .or. res_back%status /= ksg_status_ok) error stop 'backward 7-day failed'
  pos_err = norm2(res_back%final_position - q0)
  vel_err = norm2(res_back%final_velocity - v0)
  print '(A,ES12.4,A,ES12.4)', '7d roundtrip pos_err(m)=', pos_err, ' vel_err(m/s)=', vel_err
  if (pos_err > 1.0e-4_rk .or. vel_err > 1.0e-7_rk) error stop 'backward roundtrip accuracy failed'

  ! Test 3: Non-grid dense interpolation targets (including inside startup and fractional end)
  targets = [17.5_rk, 412.25_rk, 3600.0_rk, 43219.75_rk, 86413.25_rk]
  call ksg_propagate_targets(0.0_rk, q0, v0, targets, two_body_accel, opt, res)
  if (.not. res%valid .or. res%status /= ksg_status_ok) error stop 'dense target propagation failed'
  max_interp_err = 0.0_rk
  do i = 1_ik, size(targets, kind=ik)
    call kepler_state(a, e, n_mean, targets(i), q_exact, v_exact)
    max_interp_err = max(max_interp_err, norm2(res%target_positions(:, i) - q_exact))
  end do
  print '(A,ES12.4)', 'dense target max_pos_err(m)=', max_interp_err
  if (max_interp_err > 1.0e-5_rk) error stop 'dense interpolation accuracy failed'

  print '(A)', 'PASS test_apsis_ksg'

contains

  subroutine two_body_accel(time, position, velocity, acceleration, status)
    real(rk), intent(in) :: time, position(:), velocity(:)
    real(rk), intent(out) :: acceleration(:)
    integer(ik), intent(out) :: status
    real(rk) :: r2, r3
    if (.false.) print *, time, velocity(1)
    r2 = dot_product(position(1:3), position(1:3))
    r3 = r2 * sqrt(r2)
    acceleration(1:3) = -mu_earth * position(1:3) / r3
    status = 0_ik
  end subroutine two_body_accel

  subroutine kepler_state(semi_major, ecc, mean_motion, t, q, v)
    real(rk), intent(in) :: semi_major, ecc, mean_motion, t
    real(rk), intent(out) :: q(3), v(3)
    real(rk) :: m_anom, ea, dea, r, fac
    integer(ik) :: iter
    m_anom = modulo(mean_motion * t, 2.0_rk * pi)
    ea = m_anom
    do iter = 1_ik, 20_ik
      dea = -(ea - ecc * sin(ea) - m_anom) / (1.0_rk - ecc * cos(ea))
      ea = ea + dea
      if (abs(dea) < 1.0e-15_rk) exit
    end do
    r = semi_major * (1.0_rk - ecc * cos(ea))
    fac = sqrt(mu_earth * semi_major) / r
    q = [semi_major * (cos(ea) - ecc), semi_major * sqrt(1.0_rk - ecc * ecc) * sin(ea), 0.0_rk]
    v = [-fac * sin(ea), fac * sqrt(1.0_rk - ecc * ecc) * cos(ea), 0.0_rk]
  end subroutine kepler_state

end program test_apsis_ksg
