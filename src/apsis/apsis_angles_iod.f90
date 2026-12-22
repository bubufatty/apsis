! Clean-room angles-only Initial Orbit Determination (IOD) module for Apsis.
! Implements Gauss's method with 8th-degree polynomial multi-root search and
! universal-variable f/g extended Gauss refinement with angular residual guard.
! Provides an initial state vector (r2, v2) at the middle observation epoch
! for automatic cold-start batch orbit determination in both near-earth and cislunar regimes.
module apsis_angles_iod
  use apsis_kinds, only: ik => i32, rk => r64
  use apsis_eop_provider, only: eop_table_t
  use apsis_frame_service, only: celestial_to_terrestrial_at_utc, earth_orientation_result_t
  use apsis_obs_model, only: apsis_deg_to_rad, apsis_obs_t, obs_kind_azel, obs_kind_radec
  implicit none
  private

  real(rk), parameter :: default_earth_gm = 3.986004415e14_rk
  real(rk), parameter :: default_earth_radius_m = 6378136.3_rk
  real(rk), parameter :: default_max_radius_m = 1.0e10_rk

  integer(ik), parameter, public :: iod_status_ok = 0_ik
  integer(ik), parameter, public :: iod_status_invalid_input = 1_ik
  integer(ik), parameter, public :: iod_status_degenerate_geometry = 2_ik
  integer(ik), parameter, public :: iod_status_no_positive_root = 3_ik
  integer(ik), parameter, public :: iod_status_no_valid_candidate = 4_ik

  type, public :: angles_iod_result_t
    logical :: valid = .false.
    integer(ik) :: status = iod_status_invalid_input
    character(len=256) :: message = ''
    real(rk) :: epoch_s = 0.0_rk
    real(rk) :: position_m(3) = 0.0_rk
    real(rk) :: velocity_m_per_s(3) = 0.0_rk
    real(rk) :: slant_ranges_m(3) = 0.0_rk
    real(rk) :: radius_m = 0.0_rk
    real(rk) :: speed_m_per_s = 0.0_rk
    real(rk) :: semimajor_axis_m = 0.0_rk
    integer(ik) :: root_count = 0_ik
    integer(ik) :: valid_candidate_count = 0_ik
    integer(ik) :: refine_iterations_used = 0_ik
    logical :: refined = .false.
    integer(ik) :: triplet_obs_indices(3) = 0_ik
  end type angles_iod_result_t

  public :: radec_to_unit_vector, gauss_angles_iod, angles_iod_from_apsis_obs

contains

  pure function radec_to_unit_vector(ra_rad, dec_rad) result(u)
    real(rk), intent(in) :: ra_rad, dec_rad
    real(rk) :: u(3)
    real(rk) :: cd
    cd = cos(dec_rad)
    u(1) = cd * cos(ra_rad)
    u(2) = cd * sin(ra_rad)
    u(3) = sin(dec_rad)
  end function radec_to_unit_vector

  pure function cross3(a, b) result(c)
    real(rk), intent(in) :: a(3), b(3)
    real(rk) :: c(3)
    c(1) = a(2) * b(3) - a(3) * b(2)
    c(2) = a(3) * b(1) - a(1) * b(3)
    c(3) = a(1) * b(2) - a(2) * b(1)
  end function cross3

  pure subroutine stumpff_cs(z, c, s)
    real(rk), intent(in) :: z
    real(rk), intent(out) :: c, s
    real(rk) :: sqz
    if (z > 1.0e-6_rk) then
      sqz = sqrt(z)
      c = (1.0_rk - cos(sqz)) / z
      s = (sqz - sin(sqz)) / (sqz * z)
    else if (z < -1.0e-6_rk) then
      sqz = sqrt(-z)
      c = (cosh(sqz) - 1.0_rk) / (-z)
      s = (sinh(sqz) - sqz) / (sqz * (-z))
    else
      c = 0.5_rk - z / 24.0_rk + (z * z) / 720.0_rk - (z * z * z) / 40320.0_rk
      s = 1.0_rk / 6.0_rk - z / 120.0_rk + (z * z) / 5040.0_rk - (z * z * z) / 362880.0_rk
    end if
  end subroutine stumpff_cs

  pure subroutine universal_fg(r0_vec, v0_vec, dt, mu, f, g, ok)
    real(rk), intent(in) :: r0_vec(3), v0_vec(3), dt, mu
    real(rk), intent(out) :: f, g
    logical, intent(out) :: ok
    real(rk) :: r0, v0_sq, vr0, alpha, chi, z, c, s, sqmu, func, dfunc, dchi
    integer(ik) :: iter

    f = 0.0_rk
    g = 0.0_rk
    ok = .false.
    r0 = norm2(r0_vec)
    if (r0 <= 0.0_rk .or. mu <= 0.0_rk) return
    v0_sq = dot_product(v0_vec, v0_vec)
    vr0 = dot_product(r0_vec, v0_vec) / r0
    alpha = 2.0_rk / r0 - v0_sq / mu
    sqmu = sqrt(mu)

    if (abs(alpha) > 1.0e-12_rk) then
      chi = sqmu * abs(alpha) * dt
      if (alpha < 0.0_rk) then
        chi = sign(1.0_rk, dt) * sqrt(-1.0_rk / alpha) * &
            log(max(1.0e-12_rk, -2.0_rk * mu * alpha * dt / &
            (dot_product(r0_vec, v0_vec) + sign(1.0_rk, dt) * sqrt(-mu / alpha) * (1.0_rk - r0 * alpha))))
      end if
    else
      chi = sqmu * dt / r0
    end if

    do iter = 1_ik, 60_ik
      z = alpha * chi * chi
      if (z > 1.0e6_rk .or. z < -400.0_rk) return
      call stumpff_cs(z, c, s)
      func = (r0 * vr0 / sqmu) * chi * chi * c + (1.0_rk - alpha * r0) * (chi * chi * chi) * s + &
          r0 * chi - sqmu * dt
      dfunc = (r0 * vr0 / sqmu) * chi * (1.0_rk - z * s) + &
          (1.0_rk - alpha * r0) * chi * chi * c + r0
      if (abs(dfunc) <= 1.0e-30_rk) return
      dchi = func / dfunc
      chi = chi - dchi
      if (abs(dchi) <= 1.0e-12_rk * max(1.0_rk, abs(chi))) then
        z = alpha * chi * chi
        call stumpff_cs(z, c, s)
        f = 1.0_rk - (chi * chi / r0) * c
        g = dt - (chi * chi * chi / sqmu) * s
        if (f == f .and. g == g) ok = .true.
        return
      end if
    end do
  end subroutine universal_fg

  pure real(rk) function los_residual_rad(r2_vec, v2_vec, tau1, tau3, r_obs1, r_obs3, l1, l3, mu) result(res)
    real(rk), intent(in) :: r2_vec(3), v2_vec(3), tau1, tau3, r_obs1(3), r_obs3(3), l1(3), l3(3), mu
    real(rk) :: f1, g1, f3, g3, r1(3), r3(3), u1(3), u3(3), n1, n3, c1, c3
    logical :: ok1, ok3
    res = huge(1.0_rk)
    call universal_fg(r2_vec, v2_vec, tau1, mu, f1, g1, ok1)
    call universal_fg(r2_vec, v2_vec, tau3, mu, f3, g3, ok3)
    if (.not. ok1 .or. .not. ok3) return
    r1 = f1 * r2_vec + g1 * v2_vec - r_obs1
    r3 = f3 * r2_vec + g3 * v2_vec - r_obs3
    n1 = norm2(r1)
    n3 = norm2(r3)
    if (n1 <= 0.0_rk .or. n3 <= 0.0_rk) return
    u1 = r1 / n1
    u3 = r3 / n3
    c1 = max(-1.0_rk, min(1.0_rk, dot_product(u1, l1)))
    c3 = max(-1.0_rk, min(1.0_rk, dot_product(u3, l3)))
    res = sqrt(acos(c1) ** 2 + acos(c3) ** 2)
  end function los_residual_rad

  subroutine find_gauss_roots(a_coef, b_coef, c_coef, r_lo, r_hi, roots, n_roots)
    real(rk), intent(in) :: a_coef, b_coef, c_coef, r_lo, r_hi
    real(rk), intent(out) :: roots(8)
    integer(ik), intent(out) :: n_roots

    integer(ik), parameter :: n_grid = 2000_ik
    real(rk) :: scale, an, bn, cn, x_lo, x_hi, log_lo, log_hi
    real(rk) :: x_prev, x_cur, p_prev, p_cur, xa, xb, pa, pb, xm, pm, dp, dx
    integer(ik) :: i, it

    roots = 0.0_rk
    n_roots = 0_ik
    if (r_hi <= r_lo .or. r_lo < 0.0_rk) return

    scale = max(1.0_rk, &
        sqrt(max(0.0_rk, abs(a_coef))), &
        abs(b_coef) ** (1.0_rk / 5.0_rk), &
        abs(c_coef) ** (1.0_rk / 8.0_rk))
    an = a_coef / (scale ** 2)
    bn = b_coef / (scale ** 5)
    cn = c_coef / (scale ** 8)

    x_lo = max(r_lo / scale, 1.0e-6_rk)
    x_hi = max(r_hi / scale, x_lo * 10.0_rk)
    log_lo = log(x_lo)
    log_hi = log(x_hi)

    x_prev = x_lo
    p_prev = poly_val(x_prev, an, bn, cn)
    do i = 1_ik, n_grid
      x_cur = exp(log_lo + (log_hi - log_lo) * real(i, rk) / real(n_grid, rk))
      p_cur = poly_val(x_cur, an, bn, cn)
      if (p_prev == 0.0_rk .or. (p_prev > 0.0_rk .and. p_cur < 0.0_rk) .or. &
          (p_prev < 0.0_rk .and. p_cur > 0.0_rk)) then
        xa = x_prev
        xb = x_cur
        pa = p_prev
        pb = p_cur
        xm = 0.5_rk * (xa + xb)
        do it = 1_ik, 80_ik
          pm = poly_val(xm, an, bn, cn)
          if (abs(pm) <= 1.0e-14_rk .or. abs(xb - xa) <= 1.0e-14_rk * max(1.0_rk, abs(xm))) exit
          if ((pa < 0.0_rk .and. pm < 0.0_rk) .or. (pa > 0.0_rk .and. pm > 0.0_rk)) then
            xa = xm
            pa = pm
          else
            xb = xm
            pb = pm
          end if
          dp = poly_der(xm, an, bn)
          if (abs(dp) > 1.0e-30_rk) then
            dx = pm / dp
            if (xm - dx > xa .and. xm - dx < xb) then
              xm = xm - dx
            else
              xm = 0.5_rk * (xa + xb)
            end if
          else
            xm = 0.5_rk * (xa + xb)
          end if
        end do
        if (xm * scale >= r_lo .and. xm * scale <= r_hi) then
          if (n_roots == 0_ik .or. abs(xm * scale - roots(n_roots)) > 1.0e-6_rk * max(1.0_rk, xm * scale)) then
            if (n_roots < 8_ik) then
              n_roots = n_roots + 1_ik
              roots(n_roots) = xm * scale
            end if
          end if
        end if
      end if
      x_prev = x_cur
      p_prev = p_cur
    end do
  contains
    pure real(rk) function poly_val(x, a, b, c) result(v)
      real(rk), intent(in) :: x, a, b, c
      real(rk) :: x2, x3
      x2 = x * x
      x3 = x2 * x
      v = ((x2 + a) * x3 + b) * x3 + c
    end function poly_val

    pure real(rk) function poly_der(x, a, b) result(v)
      real(rk), intent(in) :: x, a, b
      real(rk) :: x2, x3
      x2 = x * x
      x3 = x2 * x
      v = (8.0_rk * x2 + 6.0_rk * a) * x3 * x2 + 3.0_rk * b * x2
    end function poly_der
  end subroutine find_gauss_roots

  subroutine gauss_angles_iod(times_s, obs_positions_m, los_vectors, mu, result, &
      min_radius_m, max_radius_m, refine_iterations, r_guess_m)
    real(rk), intent(in) :: times_s(3)
    real(rk), intent(in) :: obs_positions_m(3, 3)
    real(rk), intent(in) :: los_vectors(3, 3)
    real(rk), intent(in) :: mu
    type(angles_iod_result_t), intent(out) :: result
    real(rk), intent(in), optional :: min_radius_m, max_radius_m, r_guess_m
    integer(ik), intent(in), optional :: refine_iterations

    real(rk) :: r_min, r_max, r_pref, l_unit(3, 3), l_norm
    real(rk) :: tau1, tau3, tau, p1(3), p2(3), p3(3), d0
    real(rk) :: d(3, 3), a_g, b_g, e_g, r2_obs_sq, a_poly, b_poly, c_poly
    real(rk) :: roots(8), r2_mag, rho1, rho2, rho3, u_val
    real(rk) :: r1_vec(3), r2_vec(3), r3_vec(3), v2_vec(3)
    real(rk) :: f1, g1, f3, g3, denom_fg, c1, c3
    real(rk) :: best_score, score, energy, a_semi, rho1_new, rho2_new, rho3_new
    real(rk) :: d_rho, f1_n, g1_n, f3_n, g3_n
    real(rk) :: best_r2(3), best_v2(3), best_rho(3), ang_res, best_ang_res
    integer(ik) :: n_roots, n_ref, i, j, k, it, ref_used, bad_steps
    logical :: ok1, ok3, has_guess, ref_ok

    result = angles_iod_result_t()
    result%epoch_s = times_s(2)

    r_min = default_earth_radius_m
    if (present(min_radius_m)) r_min = max(0.0_rk, min_radius_m)
    r_max = default_max_radius_m
    if (present(max_radius_m)) r_max = max(r_min + 1.0_rk, max_radius_m)
    n_ref = 20_ik
    if (present(refine_iterations)) n_ref = max(0_ik, refine_iterations)
    has_guess = present(r_guess_m)
    r_pref = 0.0_rk
    if (has_guess) then
      if (r_guess_m > 0.0_rk) then
        r_pref = r_guess_m
      else
        has_guess = .false.
      end if
    end if

    if (mu <= 0.0_rk .or. .not. (times_s(1) < times_s(2) .and. times_s(2) < times_s(3))) then
      result%status = iod_status_invalid_input
      result%message = 'mu must be positive and observation times strictly increasing'
      return
    end if

    do j = 1_ik, 3_ik
      l_norm = norm2(los_vectors(:, j))
      if (l_norm <= 0.0_rk) then
        result%status = iod_status_invalid_input
        result%message = 'zero-length line-of-sight vector'
        return
      end if
      l_unit(:, j) = los_vectors(:, j) / l_norm
    end do

    tau1 = times_s(1) - times_s(2)
    tau3 = times_s(3) - times_s(2)
    tau = tau3 - tau1

    p1 = cross3(l_unit(:, 2), l_unit(:, 3))
    p2 = cross3(l_unit(:, 1), l_unit(:, 3))
    p3 = cross3(l_unit(:, 1), l_unit(:, 2))
    d0 = dot_product(l_unit(:, 1), p1)
    if (abs(d0) < 1.0e-12_rk) then
      result%status = iod_status_degenerate_geometry
      result%message = 'line-of-sight vectors are nearly coplanar (|D0| < 1e-12)'
      return
    end if

    do i = 1_ik, 3_ik
      d(i, 1) = dot_product(obs_positions_m(:, i), p1)
      d(i, 2) = dot_product(obs_positions_m(:, i), p2)
      d(i, 3) = dot_product(obs_positions_m(:, i), p3)
    end do

    a_g = (1.0_rk / d0) * (-d(1, 2) * (tau3 / tau) + d(2, 2) + d(3, 2) * (tau1 / tau))
    b_g = (1.0_rk / (6.0_rk * d0)) * (d(1, 2) * (tau3 * tau3 - tau * tau) * (tau3 / tau) + &
        d(3, 2) * (tau * tau - tau1 * tau1) * (tau1 / tau))
    e_g = dot_product(obs_positions_m(:, 2), l_unit(:, 2))
    r2_obs_sq = dot_product(obs_positions_m(:, 2), obs_positions_m(:, 2))

    a_poly = -(a_g * a_g + 2.0_rk * a_g * e_g + r2_obs_sq)
    b_poly = -2.0_rk * mu * b_g * (a_g + e_g)
    c_poly = -(mu * mu) * (b_g * b_g)

    call find_gauss_roots(a_poly, b_poly, c_poly, r_min, r_max, roots, n_roots)
    result%root_count = n_roots
    if (n_roots == 0_ik) then
      result%status = iod_status_no_positive_root
      result%message = 'no positive real root found in [min_radius_m, max_radius_m]'
      return
    end if

    best_score = huge(1.0_rk)
    do k = 1_ik, n_roots
      r2_mag = roots(k)
      u_val = mu / (r2_mag * r2_mag * r2_mag)
      rho2 = a_g + mu * b_g / (r2_mag * r2_mag * r2_mag)
      rho1 = (1.0_rk / d0) * ((6.0_rk * (d(3, 1) * tau1 / tau3 + d(2, 1) * tau / tau3) * &
          (r2_mag ** 3) + mu * d(3, 1) * (tau * tau - tau1 * tau1) * tau1 / tau3) / &
          (6.0_rk * (r2_mag ** 3) + mu * (tau * tau - tau3 * tau3)) - d(1, 1))
      rho3 = (1.0_rk / d0) * ((6.0_rk * (d(1, 3) * tau3 / tau1 - d(2, 3) * tau / tau1) * &
          (r2_mag ** 3) + mu * d(1, 3) * (tau * tau - tau3 * tau3) * tau3 / tau1) / &
          (6.0_rk * (r2_mag ** 3) + mu * (tau * tau - tau1 * tau1)) - d(3, 3))

      if (rho1 <= 0.0_rk .or. rho2 <= 0.0_rk .or. rho3 <= 0.0_rk) cycle

      r1_vec = obs_positions_m(:, 1) + rho1 * l_unit(:, 1)
      r2_vec = obs_positions_m(:, 2) + rho2 * l_unit(:, 2)
      r3_vec = obs_positions_m(:, 3) + rho3 * l_unit(:, 3)

      f1 = 1.0_rk - 0.5_rk * u_val * tau1 * tau1
      g1 = tau1 - (1.0_rk / 6.0_rk) * u_val * (tau1 ** 3)
      f3 = 1.0_rk - 0.5_rk * u_val * tau3 * tau3
      g3 = tau3 - (1.0_rk / 6.0_rk) * u_val * (tau3 ** 3)
      denom_fg = f1 * g3 - f3 * g1
      if (abs(denom_fg) < 1.0e-18_rk) cycle
      v2_vec = (-f3 * r1_vec + f1 * r3_vec) / denom_fg

      ! Extended Gauss iterative refinement with universal-variable f/g and residual guard
      best_r2 = r2_vec
      best_v2 = v2_vec
      best_rho = [rho1, rho2, rho3]
      best_ang_res = los_residual_rad(r2_vec, v2_vec, tau1, tau3, &
          obs_positions_m(:, 1), obs_positions_m(:, 3), l_unit(:, 1), l_unit(:, 3), mu)
      ref_used = 0_ik
      ref_ok = .false.
      bad_steps = 0_ik
      if (n_ref > 0_ik) then
        do it = 1_ik, n_ref
          call universal_fg(r2_vec, v2_vec, tau1, mu, f1_n, g1_n, ok1)
          call universal_fg(r2_vec, v2_vec, tau3, mu, f3_n, g3_n, ok3)
          if (.not. ok1 .or. .not. ok3) exit
          f1 = 0.5_rk * (f1 + f1_n)
          g1 = 0.5_rk * (g1 + g1_n)
          f3 = 0.5_rk * (f3 + f3_n)
          g3 = 0.5_rk * (g3 + g3_n)
          denom_fg = f1 * g3 - f3 * g1
          if (abs(denom_fg) < 1.0e-18_rk) exit
          c1 = g3 / denom_fg
          c3 = -g1 / denom_fg
          if (abs(c1) < 1.0e-12_rk .or. abs(c3) < 1.0e-12_rk) exit
          rho1_new = (-d(1, 1) + d(2, 1) / c1 - (c3 / c1) * d(3, 1)) / d0
          rho2_new = (-c1 * d(1, 2) + d(2, 2) - c3 * d(3, 2)) / d0
          rho3_new = (-(c1 / c3) * d(1, 3) + d(2, 3) / c3 - d(3, 3)) / d0
          if (rho1_new <= 0.0_rk .or. rho2_new <= 0.0_rk .or. rho3_new <= 0.0_rk) exit
          d_rho = max(abs(rho1_new - rho1), abs(rho2_new - rho2), abs(rho3_new - rho3))
          rho1 = rho1_new
          rho2 = rho2_new
          rho3 = rho3_new
          r1_vec = obs_positions_m(:, 1) + rho1 * l_unit(:, 1)
          r2_vec = obs_positions_m(:, 2) + rho2 * l_unit(:, 2)
          r3_vec = obs_positions_m(:, 3) + rho3 * l_unit(:, 3)
          v2_vec = (-f3 * r1_vec + f1 * r3_vec) / denom_fg
          ang_res = los_residual_rad(r2_vec, v2_vec, tau1, tau3, &
              obs_positions_m(:, 1), obs_positions_m(:, 3), l_unit(:, 1), l_unit(:, 3), mu)
          if (ang_res < best_ang_res) then
            best_ang_res = ang_res
            best_r2 = r2_vec
            best_v2 = v2_vec
            best_rho = [rho1, rho2, rho3]
            bad_steps = 0_ik
            ref_used = it
            if (d_rho < 1.0e-5_rk * max(1.0_rk, rho2)) then
              ref_ok = .true.
              exit
            end if
          else
            bad_steps = bad_steps + 1_ik
            if (bad_steps >= 2_ik .or. ang_res > 2.0_rk * best_ang_res) exit
          end if
        end do
      end if

      r2_vec = best_r2
      v2_vec = best_v2
      rho1 = best_rho(1)
      rho2 = best_rho(2)
      rho3 = best_rho(3)
      r2_mag = norm2(r2_vec)
      if (r2_mag < r_min .or. r2_mag > r_max) cycle
      result%valid_candidate_count = result%valid_candidate_count + 1_ik

      if (has_guess) then
        score = abs(r2_mag - r_pref)
      else
        score = r2_mag
      end if

      if (score < best_score) then
        best_score = score
        result%valid = .true.
        result%status = iod_status_ok
        result%message = 'ok'
        result%position_m = r2_vec
        result%velocity_m_per_s = v2_vec
        result%slant_ranges_m = [rho1, rho2, rho3]
        result%radius_m = r2_mag
        result%speed_m_per_s = norm2(v2_vec)
        energy = 0.5_rk * dot_product(v2_vec, v2_vec) - mu / r2_mag
        if (abs(energy) > 1.0e-12_rk) then
          a_semi = -mu / (2.0_rk * energy)
        else
          a_semi = 0.0_rk
        end if
        result%semimajor_axis_m = a_semi
        result%refine_iterations_used = ref_used
        result%refined = ref_ok
      end if
    end do

    if (.not. result%valid) then
      result%status = iod_status_no_valid_candidate
      result%message = 'roots found, but none yielded positive slant ranges within radius bounds'
    end if
  end subroutine gauss_angles_iod

  subroutine angles_iod_from_apsis_obs(obs, n_obs, mu, eop_table, result, &
      min_radius_m, max_radius_m, refine_iterations, r_guess_m)
    type(apsis_obs_t), intent(in) :: obs(:)
    integer(ik), intent(in) :: n_obs
    real(rk), intent(in) :: mu
    type(eop_table_t), intent(in) :: eop_table
    type(angles_iod_result_t), intent(out) :: result
    real(rk), intent(in), optional :: min_radius_m, max_radius_m, r_guess_m
    integer(ik), intent(in), optional :: refine_iterations

    integer(ik), allocatable :: ang_idx(:)
    integer(ik) :: i, n_ang, k, j, idx3(3), i1_pos, i2_pos, i3_pos, it, anchors(3), ia
    real(rk) :: times3(3), obs_pos3(3, 3), los3(3, 3)
    real(rk) :: az_rad, el_rad, u_enu(3), u_itrs(3), r_min, r_max
    real(rk) :: t_first, t_last, t_mid, best_d, d_cur, dt_targets(6), t_anchor, dt_try, d1, d3
    type(earth_orientation_result_t) :: ori
    type(angles_iod_result_t) :: try_res
    integer(ik) :: n_ref
    logical :: has_guess

    result = angles_iod_result_t()
    n_ang = 0_ik
    do i = 1_ik, n_obs
      if (obs(i)%kind == obs_kind_radec .or. obs(i)%kind == obs_kind_azel) n_ang = n_ang + 1_ik
    end do
    if (n_ang < 3_ik) then
      result%status = iod_status_invalid_input
      result%message = 'fewer than 3 angles-only (RADEC/AZEL) observations available'
      return
    end if

    allocate(ang_idx(n_ang))
    k = 0_ik
    do i = 1_ik, n_obs
      if (obs(i)%kind == obs_kind_radec .or. obs(i)%kind == obs_kind_azel) then
        k = k + 1_ik
        ang_idx(k) = i
      end if
    end do

    ! Choose first, epoch closest to midpoint, and last angle observations (strictly increasing)
    idx3(1) = ang_idx(1)
    idx3(3) = ang_idx(n_ang)
    t_first = obs(idx3(1))%t_s
    t_last = obs(idx3(3))%t_s
    if (t_last <= t_first) then
      result%status = iod_status_invalid_input
      result%message = 'angles-only observations do not span a positive time interval'
      return
    end if
    t_mid = 0.5_rk * (t_first + t_last)
    idx3(2) = 0_ik
    best_d = huge(1.0_rk)
    do k = 2_ik, n_ang - 1_ik
      j = ang_idx(k)
      if (obs(j)%t_s > t_first .and. obs(j)%t_s < t_last) then
        d_cur = abs(obs(j)%t_s - t_mid)
        if (d_cur < best_d) then
          best_d = d_cur
          idx3(2) = j
        end if
      end if
    end do
    if (idx3(2) == 0_ik) then
      result%status = iod_status_invalid_input
      result%message = 'angles-only observations do not contain 3 distinct epochs'
      return
    end if

    r_min = default_earth_radius_m
    if (present(min_radius_m)) r_min = min_radius_m
    r_max = default_max_radius_m
    if (present(max_radius_m)) r_max = max_radius_m
    n_ref = 20_ik
    if (present(refine_iterations)) n_ref = refine_iterations
    has_guess = .false.
    if (present(r_guess_m)) has_guess = (r_guess_m > 0.0_rk)

    ! For short arcs (<= 2 days), try the full-span triplet (first, mid, last) first.
    if ((t_last - t_first) <= 172800.0_rk) then
      call try_triplet(idx3, result)
      if (result%valid) return
    end if

    ! Try shorter symmetric windows (~1d, 2d, 0.5d, 3d, 6h, 4d) around epoch_utc / mid / early anchors.
    dt_targets = [86400.0_rk, 172800.0_rk, 43200.0_rk, 259200.0_rk, 21600.0_rk, 345600.0_rk]
    anchors(1) = max(2_ik, n_ang / 4_ik)
    anchors(2) = max(2_ik, n_ang / 2_ik)
    anchors(3) = max(2_ik, min(n_ang - 1_ik, 1_ik + (n_ang - 2_ik) / 5_ik))
    ! Prefer the observation closest to t_s = 0 (epoch_utc) as first anchor if distinct
    best_d = huge(1.0_rk)
    do k = 2_ik, n_ang - 1_ik
      d_cur = abs(obs(ang_idx(k))%t_s)
      if (d_cur < best_d) then
        best_d = d_cur
        anchors(1) = k
      end if
    end do

    do ia = 1_ik, 3_ik
      i2_pos = anchors(ia)
      t_anchor = obs(ang_idx(i2_pos))%t_s
      do it = 1_ik, size(dt_targets)
        dt_try = dt_targets(it)
        i1_pos = 0_ik; d1 = huge(1.0_rk)
        do k = 1_ik, i2_pos - 1_ik
          d_cur = abs((t_anchor - obs(ang_idx(k))%t_s) - dt_try)
          if (d_cur < d1) then
            d1 = d_cur
            i1_pos = k
          end if
        end do
        i3_pos = 0_ik; d3 = huge(1.0_rk)
        do k = i2_pos + 1_ik, n_ang
          d_cur = abs((obs(ang_idx(k))%t_s - t_anchor) - dt_try)
          if (d_cur < d3) then
            d3 = d_cur
            i3_pos = k
          end if
        end do
        if (i1_pos <= 0_ik .or. i3_pos <= 0_ik) cycle
        if (obs(ang_idx(i2_pos))%t_s - obs(ang_idx(i1_pos))%t_s < 1800.0_rk) cycle
        if (obs(ang_idx(i3_pos))%t_s - obs(ang_idx(i2_pos))%t_s < 1800.0_rk) cycle
        call try_triplet([ang_idx(i1_pos), ang_idx(i2_pos), ang_idx(i3_pos)], try_res)
        if (try_res%valid .and. try_res%speed_m_per_s < 2.5e4_rk) then
          result = try_res
          return
        end if
      end do
    end do

    ! Last resort for long arcs if no short-window triplet succeeded
    if ((t_last - t_first) > 172800.0_rk) then
      call try_triplet(idx3, result)
    end if

  contains

    subroutine try_triplet(t_idx3, out_res)
      integer(ik), intent(in) :: t_idx3(3)
      type(angles_iod_result_t), intent(out) :: out_res
      integer(ik) :: kk, jj
      out_res = angles_iod_result_t()
      do kk = 1_ik, 3_ik
        jj = t_idx3(kk)
        times3(kk) = obs(jj)%t_s
        obs_pos3(:, kk) = obs(jj)%sta_gcrs
        if (obs(jj)%kind == obs_kind_radec) then
          los3(:, kk) = radec_to_unit_vector(obs(jj)%val(1) * apsis_deg_to_rad, &
              obs(jj)%val(2) * apsis_deg_to_rad)
        else
          az_rad = obs(jj)%val(1) * apsis_deg_to_rad
          el_rad = obs(jj)%val(2) * apsis_deg_to_rad
          u_enu = [sin(az_rad) * cos(el_rad), cos(az_rad) * cos(el_rad), sin(el_rad)]
          u_itrs = matmul(obs(jj)%sta_enu_itrs, u_enu)
          ori = celestial_to_terrestrial_at_utc(obs(jj)%utc_epoch, eop_table)
          if (.not. ori%has_value) then
            out_res%status = iod_status_invalid_input
            out_res%message = 'EOP transform failed converting AZEL observation to GCRS'
            return
          end if
          los3(:, kk) = matmul(transpose(ori%rotation%matrix), u_itrs)
        end if
      end do
      if (has_guess) then
        call gauss_angles_iod(times3, obs_pos3, los3, mu, out_res, &
            min_radius_m=r_min, max_radius_m=r_max, refine_iterations=n_ref, r_guess_m=r_guess_m)
      else
        call gauss_angles_iod(times3, obs_pos3, los3, mu, out_res, &
            min_radius_m=r_min, max_radius_m=r_max, refine_iterations=n_ref)
      end if
      out_res%triplet_obs_indices = t_idx3
    end subroutine try_triplet
  end subroutine angles_iod_from_apsis_obs

end module apsis_angles_iod
