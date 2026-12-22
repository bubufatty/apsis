! Clean-room 14th-order fixed-step Adams-Bashforth-Moulton / Stormer-Cowell
! predictor-corrector integrator (PECE) for second-order ODEs:
!   q'' = a(t, q, q')
!
! Mathematical basis:
! - Backward-difference Newton interpolation polynomial of order q <= 14
!   (Shampine & Gordon 1975; Montenbruck & Gill 2000, Ch. 4).
! - Exact quadrature of predictor/corrector and dense-output polynomial basis
!   integrals via 8-point Gauss-Legendre quadrature (exact to degree 15).
! - Machine-precision startup over the initial (q - 1) steps via the
!   repository's independent IAS15 Gauss-Radau integrator.
! - Knuth TwoSum compensated double-word accumulation for q and v to suppress
!   multi-day floating-point rounding drift.
module apsis_ksg
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use apsis_kinds, only: ik => i32, rk => r64
  use apsis_ias15, only: ias15_options_t, ias15_target_result_t, &
      ias15_propagate_targets, ias15_status_ok
  implicit none
  private

  integer(ik), parameter, public :: ksg_status_ok = 0_ik
  integer(ik), parameter, public :: ksg_status_invalid_input = 1_ik
  integer(ik), parameter, public :: ksg_status_rhs_failed = 2_ik
  integer(ik), parameter, public :: ksg_status_startup_failed = 3_ik
  integer(ik), parameter, public :: ksg_status_nonfinite = 4_ik

  integer(ik), parameter :: ksg_max_order = 14_ik

  ! 8-point Gauss-Legendre nodes and weights on [-1, 1] (exact up to degree 15).
  real(rk), parameter :: gl8_x(8) = [ &
      -0.96028985649753623168356086856947_rk, &
      -0.79666647741362673959155393647583_rk, &
      -0.52553240991632898581773904918925_rk, &
      -0.18343464249564980493947614236018_rk, &
       0.18343464249564980493947614236018_rk, &
       0.52553240991632898581773904918925_rk, &
       0.79666647741362673959155393647583_rk, &
       0.96028985649753623168356086856947_rk ]
  real(rk), parameter :: gl8_w(8) = [ &
       0.10122853629037625915253135430996_rk, &
       0.22238103445337447054435599442624_rk, &
       0.31370664587788728733796220198660_rk, &
       0.36268378337836198296515044927719_rk, &
       0.36268378337836198296515044927719_rk, &
       0.31370664587788728733796220198660_rk, &
       0.22238103445337447054435599442624_rk, &
       0.10122853629037625915253135430996_rk ]

  type, public :: ksg_options_t
    real(rk) :: step_seconds = 60.0_rk
    integer(ik) :: order = 14_ik
    logical :: compensated = .true.
    real(rk) :: startup_rtol = 1.0e-13_rk
    real(rk) :: startup_atol = 1.0e-11_rk
  end type ksg_options_t

  type, public :: ksg_result_t
    integer(ik) :: status = ksg_status_invalid_input
    logical :: valid = .false.
    real(rk) :: final_time = 0.0_rk
    real(rk), allocatable :: final_position(:)
    real(rk), allocatable :: final_velocity(:)
    real(rk), allocatable :: target_times(:)
    real(rk), allocatable :: target_positions(:,:)
    real(rk), allocatable :: target_velocities(:,:)
    integer(ik) :: accepted_steps = 0_ik
    integer(ik) :: force_evaluations = 0_ik
    integer(ik) :: completed_targets = 0_ik
  end type ksg_result_t

  abstract interface
    subroutine ksg_acceleration_callback(time, position, velocity, acceleration, status)
      import rk, ik
      real(rk), intent(in) :: time, position(:), velocity(:)
      real(rk), intent(out) :: acceleration(:)
      integer(ik), intent(out) :: status
    end subroutine ksg_acceleration_callback
  end interface

  public :: ksg_propagate, ksg_propagate_targets

contains

  subroutine ksg_propagate(t0, q0, v0, t_end, accel_cb, options, res)
    real(rk), intent(in) :: t0, q0(:), v0(:), t_end
    procedure(ksg_acceleration_callback) :: accel_cb
    type(ksg_options_t), intent(in), optional :: options
    type(ksg_result_t), intent(out) :: res
    real(rk) :: targets(1)

    targets(1) = t_end
    call ksg_propagate_targets(t0, q0, v0, targets, accel_cb, options, res)
  end subroutine ksg_propagate

  subroutine ksg_propagate_targets(t0, q0, v0, target_times, accel_cb, options, res)
    real(rk), intent(in) :: t0, q0(:), v0(:), target_times(:)
    procedure(ksg_acceleration_callback) :: accel_cb
    type(ksg_options_t), intent(in), optional :: options
    type(ksg_result_t), intent(out) :: res

    type(ksg_options_t) :: opt
    integer(ik) :: m, nt, q, dir, n_steps, n_startup, step, j, k, next_target, cb_stat
    real(rk) :: h, t_final, t_curr, t_next, tau, h_rem
    real(rk) :: gam_p(ksg_max_order), gam_c(ksg_max_order)
    real(rk) :: sig_p(ksg_max_order), sig_c(ksg_max_order)
    real(rk) :: g_int(ksg_max_order), big_g_int(ksg_max_order)
    real(rk), allocatable :: q_hi(:), q_lo(:), v_hi(:), v_lo(:)
    real(rk), allocatable :: q_pred(:), v_pred(:), a_pred(:), a_corr(:)
    real(rk), allocatable :: dq(:), dv(:), q_interp(:), v_interp(:)
    real(rk), allocatable :: bdiff(:,:), bdiff_next(:,:), a_hist(:,:)
    real(rk), allocatable :: startup_times(:), y0(:)
    type(ias15_options_t) :: ias_opt
    type(ias15_target_result_t) :: ias_res

    if (present(options)) opt = options
    m = size(q0, kind=ik)
    nt = size(target_times, kind=ik)
    if (m <= 0_ik .or. size(v0, kind=ik) /= m .or. nt <= 0_ik) return
    if (.not. ieee_is_finite(t0) .or. any(.not. ieee_is_finite(q0)) .or. &
        any(.not. ieee_is_finite(v0)) .or. any(.not. ieee_is_finite(target_times))) return
    if (opt%order < 2_ik .or. opt%order > ksg_max_order .or. &
        .not. ieee_is_finite(opt%step_seconds) .or. opt%step_seconds <= 0.0_rk) return

    t_final = target_times(nt)
    if (t_final >= t0) then
      dir = 1_ik
      do j = 1_ik, nt
        if (target_times(j) < t0) return
        if (j > 1_ik) then
          if (target_times(j) < target_times(j - 1_ik)) return
        end if
      end do
    else
      dir = -1_ik
      do j = 1_ik, nt
        if (target_times(j) > t0) return
        if (j > 1_ik) then
          if (target_times(j) > target_times(j - 1_ik)) return
        end if
      end do
    end if

    allocate(res%final_position(m), res%final_velocity(m))
    allocate(res%target_times(nt), res%target_positions(m, nt), res%target_velocities(m, nt))
    res%target_times = target_times

    ! Trivial zero-span case.
    if (t_final == t0) then
      res%final_time = t0
      res%final_position = q0
      res%final_velocity = v0
      do j = 1_ik, nt
        res%target_positions(:, j) = q0
        res%target_velocities(:, j) = v0
      end do
      res%status = ksg_status_ok
      res%valid = .true.
      return
    end if

    q = opt%order
    h = real(dir, rk) * abs(opt%step_seconds)
    n_steps = int(floor(abs(t_final - t0) / abs(h)), ik)

    ! Short spans with fewer than (q - 1) full steps use IAS15 directly.
    if (n_steps < q - 1_ik) then
      allocate(y0(2_ik * m))
      y0(1_ik:m) = q0
      y0(m + 1_ik:2_ik * m) = v0
      ias_opt%relative_tolerance = opt%startup_rtol
      ias_opt%absolute_tolerance = opt%startup_atol
      ias_opt%dense_output = .true.
      call ias15_propagate_targets(accel_cb, t0, target_times, y0, ias_opt, ias_res)
      res%accepted_steps = ias_res%accepted_steps
      res%force_evaluations = ias_res%force_evaluations
      if (.not. ias_res%valid .or. ias_res%status /= ias15_status_ok) then
        res%status = ksg_status_startup_failed
        return
      end if
      res%final_time = ias_res%final_time
      res%final_position = ias_res%final_state(1_ik:m)
      res%final_velocity = ias_res%final_state(m + 1_ik:2_ik * m)
      res%target_positions = ias_res%target_states(1_ik:m, :)
      res%target_velocities = ias_res%target_states(m + 1_ik:2_ik * m, :)
      res%completed_targets = nt
      res%status = ksg_status_ok
      res%valid = .true.
      return
    end if

    call compute_step_coefficients(q, gam_p, gam_c, sig_p, sig_c)

    ! Startup: populate exact states at t0 + k*h for k = 1 .. q-1 using IAS15.
    n_startup = q - 1_ik
    allocate(startup_times(n_startup), y0(2_ik * m))
    do k = 1_ik, n_startup
      startup_times(k) = t0 + real(k, rk) * h
    end do
    y0(1_ik:m) = q0
    y0(m + 1_ik:2_ik * m) = v0
    ias_opt%relative_tolerance = opt%startup_rtol
    ias_opt%absolute_tolerance = opt%startup_atol
    ias_opt%dense_output = .false.
    call ias15_propagate_targets(accel_cb, t0, startup_times, y0, ias_opt, ias_res)
    res%force_evaluations = ias_res%force_evaluations
    if (.not. ias_res%valid .or. ias_res%status /= ias15_status_ok) then
      res%status = ksg_status_startup_failed
      return
    end if

    ! Evaluate accelerations at the q startup grid points t0, t0+h, ..., t0+(q-1)h.
    allocate(a_hist(m, q), bdiff(m, q), bdiff_next(m, q))
    call accel_cb(t0, q0, v0, a_hist(:, 1_ik), cb_stat)
    res%force_evaluations = res%force_evaluations + 1_ik
    if (cb_stat /= 0_ik) then
      res%status = ksg_status_rhs_failed
      return
    end if
    do k = 1_ik, n_startup
      call accel_cb(startup_times(k), ias_res%target_states(1_ik:m, k), &
          ias_res%target_states(m + 1_ik:2_ik * m, k), a_hist(:, k + 1_ik), cb_stat)
      res%force_evaluations = res%force_evaluations + 1_ik
      if (cb_stat /= 0_ik) then
        res%status = ksg_status_rhs_failed
        return
      end if
    end do

    ! Build initial backward-difference table anchored at t_{q-1} = t0 + (q-1)*h.
    bdiff(:, 1_ik) = a_hist(:, q)
    do k = 2_ik, q
      bdiff(:, k) = a_hist(:, q - k + 1_ik)
    end do
    ! Convert stored past values into backward differences nabla^(k-1) a_{q-1}.
    do k = 2_ik, q
      do j = q, k, -1_ik
        bdiff(:, j) = bdiff(:, j - 1_ik) - bdiff(:, j)
      end do
    end do

    ! Record any target_times falling within [t0, t0 + (q-1)*h] using the startup polynomial.
    allocate(q_hi(m), q_lo(m), v_hi(m), v_lo(m))
    allocate(q_pred(m), v_pred(m), a_pred(m), a_corr(m), dq(m), dv(m), q_interp(m), v_interp(m))
    next_target = 1_ik
    do while (next_target <= nt)
      if (dir * (target_times(next_target) - startup_times(n_startup)) > 0.0_rk) exit
      if (target_times(next_target) == t0) then
        res%target_positions(:, next_target) = q0
        res%target_velocities(:, next_target) = v0
      else
        ! Interpolate relative to nearest preceding startup grid point.
        step = int(floor(abs(target_times(next_target) - t0) / abs(h)), ik)
        step = min(max(step, 0_ik), n_startup)
        if (step == 0_ik) then
          q_hi = q0
          v_hi = v0
          t_curr = t0
        else
          q_hi = ias_res%target_states(1_ik:m, step)
          v_hi = ias_res%target_states(m + 1_ik:2_ik * m, step)
          t_curr = startup_times(step)
        end if
        tau = (target_times(next_target) - t_curr) / h
        if (abs(tau) <= 1.0e-14_rk) then
          res%target_positions(:, next_target) = q_hi
          res%target_velocities(:, next_target) = v_hi
        else
          call eval_shifted_basis_integrals(q, real(step - n_startup, rk), tau, g_int, big_g_int)
          v_interp = v_hi + h * matmul(bdiff, g_int(1_ik:q))
          q_interp = q_hi + (tau * h) * v_hi + (h * h) * matmul(bdiff, big_g_int(1_ik:q))
          res%target_positions(:, next_target) = q_interp
          res%target_velocities(:, next_target) = v_interp
        end if
      end if
      res%completed_targets = next_target
      next_target = next_target + 1_ik
    end do

    ! Initialize compensated state at t_{q-1}.
    q_hi = ias_res%target_states(1_ik:m, n_startup)
    q_lo = 0.0_rk
    v_hi = ias_res%target_states(m + 1_ik:2_ik * m, n_startup)
    v_lo = 0.0_rk
    t_curr = startup_times(n_startup)
    res%accepted_steps = n_startup

    ! Main fixed-step PECE loop.
    do step = n_startup + 1_ik, n_steps
      t_next = t0 + real(step, rk) * h

      ! Predict (P).
      v_pred = (v_hi + v_lo) + h * matmul(bdiff, gam_p(1_ik:q))
      q_pred = (q_hi + q_lo) + h * (v_hi + v_lo) + (h * h) * matmul(bdiff, sig_p(1_ik:q))

      ! Evaluate (E).
      call accel_cb(t_next, q_pred, v_pred, a_pred, cb_stat)
      res%force_evaluations = res%force_evaluations + 1_ik
      if (cb_stat /= 0_ik) then
        res%status = ksg_status_rhs_failed
        return
      end if

      ! Build updated backward-difference table at t_next using a_pred.
      call update_backward_differences(q, bdiff, a_pred, bdiff_next)

      ! Correct (C).
      dv = h * matmul(bdiff_next, gam_c(1_ik:q))
      dq = h * (v_hi + v_lo) + (h * h) * matmul(bdiff_next, sig_c(1_ik:q))

      ! Final Evaluate (E) at corrected state for next step's difference table.
      v_pred = (v_hi + v_lo) + dv
      q_pred = (q_hi + q_lo) + dq
      if (any(.not. ieee_is_finite(q_pred)) .or. any(.not. ieee_is_finite(v_pred))) then
        res%status = ksg_status_nonfinite
        return
      end if
      call accel_cb(t_next, q_pred, v_pred, a_corr, cb_stat)
      res%force_evaluations = res%force_evaluations + 1_ik
      if (cb_stat /= 0_ik) then
        res%status = ksg_status_rhs_failed
        return
      end if
      call update_backward_differences(q, bdiff, a_corr, bdiff_next)
      dv = h * matmul(bdiff_next, gam_c(1_ik:q))
      dq = h * (v_hi + v_lo) + (h * h) * matmul(bdiff_next, sig_c(1_ik:q))

      ! Emit any interior targets in (t_curr, t_next] using exact dense polynomial.
      do while (next_target <= nt)
        if (dir * (target_times(next_target) - t_next) > 0.0_rk) exit
        tau = (target_times(next_target) - t_curr) / h
        if (abs(tau - 1.0_rk) <= 1.0e-14_rk) then
          res%target_positions(:, next_target) = (q_hi + q_lo) + dq
          res%target_velocities(:, next_target) = (v_hi + v_lo) + dv
        else
          call eval_shifted_basis_integrals(q, -1.0_rk, tau, g_int, big_g_int)
          res%target_velocities(:, next_target) = (v_hi + v_lo) + h * matmul(bdiff_next, g_int(1_ik:q))
          res%target_positions(:, next_target) = (q_hi + q_lo) + (tau * h) * (v_hi + v_lo) + &
              (h * h) * matmul(bdiff_next, big_g_int(1_ik:q))
        end if
        res%completed_targets = next_target
        next_target = next_target + 1_ik
      end do

      ! Advance compensated state using exact TwoProd for h * v_hi.
      if (opt%compensated) then
        call compensated_add_prod(q_hi, q_lo, h, v_hi)
        call compensated_add(q_hi, q_lo, h * v_lo + (h * h) * matmul(bdiff_next, sig_c(1_ik:q)))
        call compensated_add(v_hi, v_lo, dv)
      else
        q_hi = q_hi + dq
        v_hi = v_hi + dv
      end if
      bdiff = bdiff_next
      t_curr = t_next
      res%accepted_steps = res%accepted_steps + 1_ik
    end do

    ! Handle remaining fractional step (t_curr -> t_final) via dense extrapolation or one final step.
    h_rem = t_final - t_curr
    if (next_target <= nt .and. abs(h_rem) > 0.0_rk) then
      t_next = t_curr + h
      v_pred = (v_hi + v_lo) + h * matmul(bdiff, gam_p(1_ik:q))
      q_pred = (q_hi + q_lo) + h * (v_hi + v_lo) + (h * h) * matmul(bdiff, sig_p(1_ik:q))
      call accel_cb(t_next, q_pred, v_pred, a_pred, cb_stat)
      res%force_evaluations = res%force_evaluations + 1_ik
      if (cb_stat /= 0_ik) then
        res%status = ksg_status_rhs_failed
        return
      end if
      call update_backward_differences(q, bdiff, a_pred, bdiff_next)
      dv = h * matmul(bdiff_next, gam_c(1_ik:q))
      dq = h * (v_hi + v_lo) + (h * h) * matmul(bdiff_next, sig_c(1_ik:q))
      v_pred = (v_hi + v_lo) + dv
      q_pred = (q_hi + q_lo) + dq
      call accel_cb(t_next, q_pred, v_pred, a_corr, cb_stat)
      res%force_evaluations = res%force_evaluations + 1_ik
      if (cb_stat /= 0_ik) then
        res%status = ksg_status_rhs_failed
        return
      end if
      call update_backward_differences(q, bdiff, a_corr, bdiff_next)
      dv = h * matmul(bdiff_next, gam_c(1_ik:q))
      dq = h * (v_hi + v_lo) + (h * h) * matmul(bdiff_next, sig_c(1_ik:q))

      do while (next_target <= nt)
        tau = (target_times(next_target) - t_curr) / h
        call eval_shifted_basis_integrals(q, -1.0_rk, tau, g_int, big_g_int)
        res%target_velocities(:, next_target) = (v_hi + v_lo) + h * matmul(bdiff_next, g_int(1_ik:q))
        res%target_positions(:, next_target) = (q_hi + q_lo) + (tau * h) * (v_hi + v_lo) + &
            (h * h) * matmul(bdiff_next, big_g_int(1_ik:q))
        res%completed_targets = next_target
        next_target = next_target + 1_ik
      end do
      res%accepted_steps = res%accepted_steps + 1_ik
    end if

    res%final_time = t_final
    res%final_position = res%target_positions(:, nt)
    res%final_velocity = res%target_velocities(:, nt)
    res%completed_targets = nt
    res%status = ksg_status_ok
    res%valid = .true.
  end subroutine ksg_propagate_targets

  pure subroutine update_backward_differences(q, bdiff_old, a_new, bdiff_new)
    integer(ik), intent(in) :: q
    real(rk), intent(in) :: bdiff_old(:,:), a_new(:)
    real(rk), intent(out) :: bdiff_new(:,:)
    integer(ik) :: k

    bdiff_new(:, 1_ik) = a_new
    do k = 2_ik, q
      bdiff_new(:, k) = bdiff_new(:, k - 1_ik) - bdiff_old(:, k - 1_ik)
    end do
  end subroutine update_backward_differences

  pure subroutine compute_step_coefficients(q, gam_p, gam_c, sig_p, sig_c)
    integer(ik), intent(in) :: q
    real(rk), intent(out) :: gam_p(:), gam_c(:), sig_p(:), sig_c(:)
    call eval_shifted_basis_integrals(q, 0.0_rk, 1.0_rk, gam_p, sig_p)
    call eval_shifted_basis_integrals(q, -1.0_rk, 1.0_rk, gam_c, sig_c)
  end subroutine compute_step_coefficients

  ! Compute integrals over s in [0, tau] of the backward-difference Newton basis
  ! centered at u = s + shift:
  !   phi_0(u) = 1,  phi_k(u) = u*(u+1)*...*(u+k-1) / k!  (k >= 1)
  !   g(k+1)     = int_0^tau phi_k(s + shift) ds
  !   big_g(k+1) = int_0^tau (tau - s) * phi_k(s + shift) ds
  pure subroutine eval_shifted_basis_integrals(q, shift, tau, g, big_g)
    integer(ik), intent(in) :: q
    real(rk), intent(in) :: shift, tau
    real(rk), intent(out) :: g(:), big_g(:)
    integer(ik) :: i, k
    real(rk) :: half_tau, s, w, u, phi(ksg_max_order)

    g(1_ik:q) = 0.0_rk
    big_g(1_ik:q) = 0.0_rk
    half_tau = 0.5_rk * tau
    do i = 1_ik, 8_ik
      s = half_tau * (gl8_x(i) + 1.0_rk)
      w = half_tau * gl8_w(i)
      u = s + shift
      phi(1_ik) = 1.0_rk
      do k = 2_ik, q
        phi(k) = phi(k - 1_ik) * (u + real(k - 2_ik, rk)) / real(k - 1_ik, rk)
      end do
      g(1_ik:q) = g(1_ik:q) + w * phi(1_ik:q)
      big_g(1_ik:q) = big_g(1_ik:q) + (w * (tau - s)) * phi(1_ik:q)
    end do
  end subroutine eval_shifted_basis_integrals

  ! Knuth TwoSum compensated double-word update: (hi, lo) += delta.
  pure subroutine compensated_add(hi, lo, delta)
    real(rk), intent(inout) :: hi(:), lo(:)
    real(rk), intent(in) :: delta(:)
    integer(ik) :: i
    real(rk) :: s, bb, err, t

    do i = 1_ik, size(hi, kind=ik)
      s = hi(i) + delta(i)
      bb = s - hi(i)
      err = (hi(i) - (s - bb)) + (delta(i) - bb)
      t = lo(i) + err
      hi(i) = s + t
      lo(i) = t - (hi(i) - s)
    end do
  end subroutine compensated_add

  ! Dekker/Veltkamp TwoProd + compensated add: (hi, lo) += alpha * x.
  pure subroutine compensated_add_prod(hi, lo, alpha, x)
    real(rk), intent(inout) :: hi(:), lo(:)
    real(rk), intent(in) :: alpha, x(:)
    real(rk), parameter :: split = 134217729.0_rk ! 2^27 + 1
    integer(ik) :: i
    real(rk) :: ca, a_hi, a_lo, cx, x_hi, x_lo, p_hi, p_lo
    real(rk) :: s, bb, err, t

    ca = split * alpha
    a_hi = ca - (ca - alpha)
    a_lo = alpha - a_hi
    do i = 1_ik, size(hi, kind=ik)
      p_hi = alpha * x(i)
      cx = split * x(i)
      x_hi = cx - (cx - x(i))
      x_lo = x(i) - x_hi
      p_lo = ((a_hi * x_hi - p_hi) + a_hi * x_lo + a_lo * x_hi) + a_lo * x_lo
      s = hi(i) + p_hi
      bb = s - hi(i)
      err = (hi(i) - (s - bb)) + (p_hi - bb) + p_lo
      t = lo(i) + err
      hi(i) = s + t
      lo(i) = t - (hi(i) - s)
    end do
  end subroutine compensated_add_prod

end module apsis_ksg
