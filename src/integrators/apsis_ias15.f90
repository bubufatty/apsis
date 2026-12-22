! Clean-room 15th-order Gauss--Radau (IAS15) integrator for second-order ODEs:
!   q'' = a(t, q, q')
!
! Mathematical basis (implemented solely from the published equations):
! - E. Everhart (1985), "An efficient integrator that uses Gauss-Radau spacings",
!   in Dynamics of Comets: Their Origin and Evolution (IAU Colloq. 83), 185-202.
! - H. Rein & D. S. Spiegel (2015), "IAS15: a fast, adaptive, high-order integrator
!   for gravitational dynamics, accurate to machine precision over a billion orbits",
!   MNRAS 446, 1424-1437 (DOI: 10.1093/mnras/stu2164, arXiv:1409.4779).
!
! All 8-point left Gauss--Radau nodes h(0..7) on [0, 1] and basis conversion
! matrices (Newton divided-difference <-> monomial) are generated directly at
! runtime from the Legendre polynomial equation P_8(2h-1) + P_7(2h-1) = 0; no
! precomputed external coefficient tables are embedded.
module apsis_ias15
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use apsis_kinds, only: ik => i32, rk => r64
  implicit none
  private

  integer(ik), parameter, public :: ias15_status_ok = 0_ik
  integer(ik), parameter, public :: ias15_status_invalid_input = 1_ik
  integer(ik), parameter, public :: ias15_status_rhs_failed = 2_ik
  integer(ik), parameter, public :: ias15_status_stage_not_converged = 3_ik
  integer(ik), parameter, public :: ias15_status_min_step = 4_ik
  integer(ik), parameter, public :: ias15_status_nonfinite = 5_ik
  integer(ik), parameter, public :: ias15_status_max_steps = 6_ik

  integer(ik), parameter :: n_stages = 7_ik
  real(rk), parameter :: pi_val = 3.14159265358979323846264338327950288_rk

  type, public :: ias15_options_t
    real(rk) :: relative_tolerance = 1.0e-12_rk
    real(rk) :: absolute_tolerance = 1.0e-9_rk
    real(rk) :: initial_step = 0.0_rk
    real(rk) :: minimum_step = 1.0e-6_rk
    real(rk) :: maximum_step = 86400.0_rk
    integer(ik) :: maximum_steps = 1000000_ik
    integer(ik) :: maximum_stage_iterations = 12_ik
    real(rk) :: stage_tolerance = 1.0e-13_rk
    real(rk), allocatable :: component_absolute_tolerances(:)
    logical :: dense_output = .false.
    integer(ik) :: error_control_components = 0_ik
  end type ias15_options_t

  type, public :: ias15_target_result_t
    integer(ik) :: status = ias15_status_invalid_input
    logical :: valid = .false.
    integer(ik) :: completed_targets = 0_ik
    real(rk) :: final_time = 0.0_rk
    real(rk), allocatable :: final_state(:)
    real(rk), allocatable :: target_times(:)
    real(rk), allocatable :: target_states(:,:)
    integer(ik) :: accepted_steps = 0_ik
    integer(ik) :: rejected_steps = 0_ik
    integer(ik) :: force_evaluations = 0_ik
    real(rk) :: last_step = 0.0_rk
    integer(ik) :: stage_rejections = 0_ik
    integer(ik) :: error_rejections = 0_ik
    real(rk) :: last_stage_residual = 0.0_rk
    real(rk) :: last_error = 0.0_rk
    real(rk) :: last_attempt_step = 0.0_rk
    integer(ik) :: last_error_component = 0_ik
  end type ias15_target_result_t

  abstract interface
    subroutine ias15_acceleration_callback(time, position, velocity, acceleration, status)
      import rk, ik
      real(rk), intent(in) :: time, position(:), velocity(:)
      real(rk), intent(out) :: acceleration(:)
      integer(ik), intent(out) :: status
    end subroutine ias15_acceleration_callback
  end interface

  public :: ias15_propagate_targets

  ! Runtime-derived Gauss--Radau quadrature tables (initialized on first use).
  logical, save :: radau_ready = .false.
  real(rk), save :: radau_h(0:n_stages) = 0.0_rk
  real(rk), save :: c_mat(n_stages, n_stages) = 0.0_rk
  real(rk), save :: d_mat(n_stages, n_stages) = 0.0_rk

contains

  subroutine legendre_val_der(n, u, val, der)
    !! Evaluate Legendre polynomial P_n(u) and derivative P_n'(u) via Bonnet recurrence.
    integer(ik), intent(in) :: n
    real(rk), intent(in) :: u
    real(rk), intent(out) :: val, der
    real(rk) :: p0, p1, p2
    integer(ik) :: k

    p0 = 1.0_rk
    p1 = u
    if (n == 0_ik) then
      val = p0
      der = 0.0_rk
      return
    end if
    if (n == 1_ik) then
      val = p1
      der = 1.0_rk
      return
    end if
    do k = 2_ik, n
      p2 = ((2.0_rk * real(k, rk) - 1.0_rk) * u * p1 - (real(k, rk) - 1.0_rk) * p0) / real(k, rk)
      p0 = p1
      p1 = p2
    end do
    val = p1
    der = real(n, rk) * (u * p1 - p0) / (u * u - 1.0_rk)
  end subroutine legendre_val_der

  subroutine ensure_radau_tables()
    !! Generate the 8-point left Gauss--Radau nodes h(0..7) on [0, 1] by solving
    !! P_8(2h-1) + P_7(2h-1) = 0, then construct the upper-triangular Newton-to-
    !! monomial matrix C (b = C*g) and its inverse D = C^-1 (g = D*b).
    real(rk) :: u, p7, dp7, p8, dp8, fval, fder, du, tmp
    integer(ik) :: i, j, k, iter, min_idx

    if (radau_ready) return

    radau_h(0) = 0.0_rk
    do k = 1_ik, n_stages
      ! Well-separated initial guesses on (-1, 1) for the 7 interior roots of P_8 + P_7.
      u = -cos(2.0_rk * pi_val * real(n_stages + 1_ik - k, rk) / 15.0_rk)
      do iter = 1_ik, 60_ik
        call legendre_val_der(7_ik, u, p7, dp7)
        call legendre_val_der(8_ik, u, p8, dp8)
        fval = p8 + p7
        fder = dp8 + dp7
        du = -fval / fder
        u = u + du
        if (abs(du) <= 1.0e-15_rk * max(1.0_rk, abs(u))) exit
      end do
      radau_h(k) = 0.5_rk * (u + 1.0_rk)
    end do

    ! Sort interior nodes in strictly ascending order.
    do i = 1_ik, n_stages - 1_ik
      min_idx = i
      do j = i + 1_ik, n_stages
        if (radau_h(j) < radau_h(min_idx)) min_idx = j
      end do
      if (min_idx /= i) then
        tmp = radau_h(i)
        radau_h(i) = radau_h(min_idx)
        radau_h(min_idx) = tmp
      end if
    end do

    ! Column k of C holds the monomial coefficients (powers s^1..s^k) of
    ! prod_{j=0}^{k-1} (s - h_j). Since h_0 = 0, the constant term is always 0.
    c_mat = 0.0_rk
    c_mat(1, 1) = 1.0_rk
    do k = 2_ik, n_stages
      c_mat(1, k) = -radau_h(k - 1) * c_mat(1, k - 1)
      do j = 2_ik, k - 1_ik
        c_mat(j, k) = c_mat(j - 1, k - 1) - radau_h(k - 1) * c_mat(j, k - 1)
      end do
      c_mat(k, k) = 1.0_rk
    end do

    ! Invert unit upper-triangular C via back-substitution to obtain D = C^-1.
    d_mat = 0.0_rk
    do k = 1_ik, n_stages
      d_mat(k, k) = 1.0_rk
      do j = k - 1_ik, 1_ik, -1_ik
        tmp = 0.0_rk
        do i = j + 1_ik, k
          tmp = tmp + c_mat(j, i) * d_mat(i, k)
        end do
        d_mat(j, k) = -tmp
      end do
    end do

    radau_ready = .true.
  end subroutine ensure_radau_tables

  pure subroutine two_sum_scalar(sum_val, inc_val, comp_val)
    !! Knuth-style compensated scalar accumulation.
    real(rk), intent(inout) :: sum_val, comp_val
    real(rk), intent(in) :: inc_val
    real(rk) :: y, t

    y = inc_val - comp_val
    t = sum_val + y
    comp_val = (t - sum_val) - y
    sum_val = t
  end subroutine two_sum_scalar

  pure subroutine two_sum_vector(sum_vec, inc_vec, comp_vec)
    !! Kahan/Neumaier compensated vector accumulation.
    real(rk), intent(inout) :: sum_vec(:), comp_vec(:)
    real(rk), intent(in) :: inc_vec(:)
    real(rk) :: y(size(sum_vec)), t(size(sum_vec))

    y = inc_vec - comp_vec
    t = sum_vec + y
    comp_vec = (t - sum_vec) - y
    sum_vec = t
  end subroutine two_sum_vector

  pure subroutine eval_radau_poly(start_state, a0, b, step, frac, state_out)
    !! Evaluate the 8-stage position/velocity Taylor-Radau polynomial at s = frac.
    real(rk), intent(in) :: start_state(:), a0(:), b(:,:), step, frac
    real(rk), intent(out) :: state_out(:)
    real(rk) :: q_poly(size(a0)), v_poly(size(a0))
    integer(ik) :: m, k

    m = size(a0)
    q_poly = 0.0_rk
    v_poly = 0.0_rk
    do k = n_stages, 1_ik, -1_ik
      q_poly = q_poly * frac + b(k, :) / real((k + 1_ik) * (k + 2_ik), rk)
      v_poly = v_poly * frac + b(k, :) / real(k + 1_ik, rk)
    end do
    q_poly = q_poly * frac + 0.5_rk * a0
    v_poly = v_poly * frac + a0

    state_out(1:m) = start_state(1:m) + step * frac * (start_state(m + 1:) + step * frac * q_poly)
    state_out(m + 1:) = start_state(m + 1:) + step * frac * v_poly
  end subroutine eval_radau_poly

  pure subroutine rescale_b_origin(b, ratio)
    !! Rescale monomial polynomial coefficients b(k) when step changes at same epoch.
    real(rk), intent(inout) :: b(:,:)
    real(rk), intent(in) :: ratio
    real(rk) :: p
    integer(ik) :: k

    p = 1.0_rk
    do k = 1_ik, n_stages
      p = p * ratio
      b(k, :) = b(k, :) * p
    end do
  end subroutine rescale_b_origin

  pure subroutine shift_b_predict(b, ratio)
    !! Shift acceleration polynomial from t to t + h and rescale to next step h_new = ratio * h.
    real(rk), intent(inout) :: b(:,:)
    real(rk), intent(in) :: ratio
    real(rk) :: b_new(n_stages, size(b, 2)), binom, p
    integer(ik) :: j, k

    if (abs(ratio) > 20.0_rk) then
      b = 0.0_rk
      return
    end if

    b_new = 0.0_rk
    p = 1.0_rk
    do j = 1_ik, n_stages
      p = p * ratio
      binom = 1.0_rk
      do k = j, n_stages
        if (k > j) binom = binom * real(k, rk) / real(k - j, rk)
        b_new(j, :) = b_new(j, :) + binom * b(k, :)
      end do
      b_new(j, :) = b_new(j, :) * p
    end do
    b = b_new
  end subroutine shift_b_predict

  subroutine ias15_step(rhs, time, state, step, opt, b, out_state, err_norm, fevals, status, &
      start_accel, stage_res, err_comp)
    procedure(ias15_acceleration_callback) :: rhs
    real(rk), intent(in) :: time, state(:), step
    type(ias15_options_t), intent(in) :: opt
    real(rk), intent(inout) :: b(:,:)
    real(rk), intent(out) :: out_state(:), err_norm
    integer(ik), intent(inout) :: fevals
    integer(ik), intent(out) :: status
    real(rk), intent(out), optional :: start_accel(:), stage_res
    integer(ik), intent(out), optional :: err_comp

    integer(ik) :: m, i, j, k, iter, rs, ec, q_idx, v_idx
    real(rk) :: s, max_delta, scale_a, pc, q_err, v_err, val
    real(rk), allocatable :: q(:), v(:), a0(:), a_s(:), trial_s(:)
    real(rk), allocatable :: g(:,:), old_g(:,:), delta_g(:), atol_vec(:)
    real(rk), allocatable :: dd_buf(:)

    status = ias15_status_invalid_input
    err_norm = huge(1.0_rk)
    m = size(state) / 2_ik
    if (size(state) <= 0_ik .or. mod(size(state), 2_ik) /= 0_ik .or. size(out_state) /= size(state) .or. &
        size(b, 1) /= n_stages .or. size(b, 2) /= m .or. &
        .not. all(ieee_is_finite(state)) .or. .not. ieee_is_finite(time) .or. .not. ieee_is_finite(step) .or. &
        .not. ieee_is_finite(opt%relative_tolerance) .or. opt%relative_tolerance <= 0.0_rk .or. &
        .not. ieee_is_finite(opt%absolute_tolerance) .or. opt%absolute_tolerance <= 0.0_rk .or. &
        .not. ieee_is_finite(opt%stage_tolerance) .or. opt%stage_tolerance <= 0.0_rk .or. &
        opt%maximum_stage_iterations <= 0_ik .or. .not. all(ieee_is_finite(b))) return

    allocate(atol_vec(size(state)))
    if (allocated(opt%component_absolute_tolerances)) then
      if (size(opt%component_absolute_tolerances) /= size(state) .or. &
          .not. all(ieee_is_finite(opt%component_absolute_tolerances)) .or. &
          any(opt%component_absolute_tolerances <= 0.0_rk)) return
      atol_vec = opt%component_absolute_tolerances
    else
      atol_vec = opt%absolute_tolerance
    end if

    allocate(q(m), v(m), a0(m), a_s(m), trial_s(size(state)))
    allocate(g(n_stages, m), old_g(n_stages, m), delta_g(m), dd_buf(m))

    q = state(1:m)
    v = state(m + 1:)

    call rhs(time, q, v, a0, rs)
    fevals = fevals + 1_ik
    if (rs /= 0_ik .or. .not. all(ieee_is_finite(a0))) then
      status = ias15_status_rhs_failed
      return
    end if
    if (present(start_accel)) start_accel = a0

    ! Convert predicted monomial coefficients b to divided-difference coefficients g = D * b.
    g = 0.0_rk
    do i = 1_ik, n_stages
      do j = i, n_stages
        g(i, :) = g(i, :) + d_mat(i, j) * b(j, :)
      end do
    end do

    scale_a = max(1.0_rk, maxval(abs(a0)))
    pc = huge(1.0_rk)

    do iter = 1_ik, opt%maximum_stage_iterations
      old_g = g
      pc = 0.0_rk
      do i = 1_ik, n_stages
        s = radau_h(i)
        call eval_radau_poly(state, a0, b, step, s, trial_s)
        call rhs(time + step * s, trial_s(1:m), trial_s(m + 1:), a_s, rs)
        fevals = fevals + 1_ik
        if (rs /= 0_ik .or. .not. all(ieee_is_finite(a_s))) then
          status = ias15_status_rhs_failed
          return
        end if

        ! Compute Newton divided difference g(i, :) at node radau_h(i).
        dd_buf = (a_s - a0) / (radau_h(i) - radau_h(0))
        do k = 1_ik, i - 1_ik
          dd_buf = (dd_buf - g(k, :)) / (radau_h(i) - radau_h(k))
        end do
        g(i, :) = dd_buf

        delta_g = g(i, :) - old_g(i, :)
        do j = 1_ik, i
          b(j, :) = b(j, :) + c_mat(j, i) * delta_g
        end do

        max_delta = maxval(abs(delta_g))
        pc = max(pc, max_delta / scale_a)
      end do
      if (pc <= opt%stage_tolerance) exit
    end do

    if (present(stage_res)) stage_res = pc
    if (pc > opt%stage_tolerance) then
      status = ias15_status_stage_not_converged
      return
    end if

    call eval_radau_poly(state, a0, b, step, 1.0_rk, out_state)

    ! Estimate local truncation error from the highest-order polynomial term b(7).
    ec = m
    if (opt%error_control_components > 0_ik) ec = min(m, opt%error_control_components)

    q_err = 0.0_rk
    v_err = 0.0_rk
    q_idx = 1_ik
    v_idx = m + 1_ik
    do j = 1_ik, ec
      val = abs(step * step * b(n_stages, j) / 72.0_rk) / &
          (atol_vec(j) + opt%relative_tolerance * max(1.0_rk, abs(out_state(j))))
      if (val > q_err) then
        q_err = val
        q_idx = j
      end if
      val = abs(step * b(n_stages, j) / 8.0_rk) / &
          (atol_vec(m + j) + opt%relative_tolerance * max(1.0_rk, abs(out_state(m + j))))
      if (val > v_err) then
        v_err = val
        v_idx = m + j
      end if
    end do

    if (v_err >= q_err) then
      err_norm = v_err
      if (present(err_comp)) err_comp = v_idx
    else
      err_norm = q_err
      if (present(err_comp)) err_comp = q_idx
    end if

    if (.not. ieee_is_finite(err_norm)) then
      status = ias15_status_nonfinite
      return
    end if
    status = ias15_status_ok
  end subroutine ias15_step

  subroutine ias15_propagate_targets(rhs, t0, target_times, y0, opt, res)
    !! Propagate a second-order ODE system to a strictly monotone sequence of target times.
    procedure(ias15_acceleration_callback) :: rhs
    real(rk), intent(in) :: t0, target_times(:), y0(:)
    type(ias15_options_t), intent(in) :: opt
    type(ias15_target_result_t), intent(out) :: res

    real(rk), allocatable :: y(:), trial(:), delta(:), y_comp(:)
    real(rk), allocatable :: b(:,:), b_save(:,:), step_start(:), step_a0(:)
    real(rk) :: t, t_comp, h, h_new, rem, err_norm, fac, sgn
    real(rk) :: target_t, clip_t, tol, t_old, comp_old, s
    integer(ik) :: n, m, nt, k, st

    call ensure_radau_tables()

    res = ias15_target_result_t()
    n = size(y0)
    nt = size(target_times)
    allocate(res%final_state(max(0_ik, n)))
    allocate(res%target_times(max(0_ik, nt)))
    allocate(res%target_states(max(0_ik, n), max(0_ik, nt)))
    if (n > 0_ik) res%final_state = y0
    if (nt > 0_ik) res%target_times = target_times
    res%final_time = t0

    if (n <= 0_ik .or. mod(n, 2_ik) /= 0_ik .or. nt <= 0_ik .or. &
        .not. all(ieee_is_finite(y0)) .or. .not. ieee_is_finite(t0) .or. &
        .not. all(ieee_is_finite(target_times)) .or. &
        .not. ieee_is_finite(opt%relative_tolerance) .or. opt%relative_tolerance <= 0.0_rk .or. &
        .not. ieee_is_finite(opt%absolute_tolerance) .or. opt%absolute_tolerance <= 0.0_rk .or. &
        .not. ieee_is_finite(opt%initial_step) .or. opt%initial_step < 0.0_rk .or. &
        .not. ieee_is_finite(opt%minimum_step) .or. opt%minimum_step <= 0.0_rk .or. &
        .not. ieee_is_finite(opt%maximum_step) .or. opt%maximum_step < opt%minimum_step .or. &
        opt%maximum_steps <= 0_ik .or. opt%maximum_stage_iterations <= 0_ik .or. &
        .not. ieee_is_finite(opt%stage_tolerance) .or. opt%stage_tolerance <= 0.0_rk .or. &
        opt%error_control_components < 0_ik) return

    if (allocated(opt%component_absolute_tolerances)) then
      if (size(opt%component_absolute_tolerances) /= n .or. &
          .not. all(ieee_is_finite(opt%component_absolute_tolerances)) .or. &
          any(opt%component_absolute_tolerances <= 0.0_rk)) return
    end if

    sgn = sign(1.0_rk, target_times(1) - t0)
    if (target_times(1) == t0) sgn = 1.0_rk
    do k = 1_ik, nt
      if (k > 1_ik) then
        if (sgn * (target_times(k) - target_times(k - 1_ik)) <= 0.0_rk) return
      end if
      if (sgn * (target_times(k) - t0) < 0.0_rk) return
    end do

    m = n / 2_ik
    allocate(y(n), trial(n), delta(n), y_comp(n))
    allocate(b(n_stages, m), b_save(n_stages, m), step_start(n), step_a0(m))
    y = y0
    y_comp = 0.0_rk
    b = 0.0_rk
    t = t0
    t_comp = 0.0_rk

    h = opt%initial_step
    if (h <= 0.0_rk) h = max(opt%minimum_step, abs(target_times(1) - t0) / 100.0_rk)
    h = sgn * min(opt%maximum_step, h)
    tol = max(1.0e-12_rk, abs(h) * 1.0e-12_rk)

    k = 1_ik
    do while (k <= nt)
      target_t = target_times(k)
      rem = (target_t - t) - t_comp
      if (abs(rem) <= tol) then
        t = target_t
        t_comp = 0.0_rk
        res%target_states(:, k) = y + y_comp
        res%completed_targets = k
        res%final_time = target_t
        k = k + 1_ik
        if (k <= nt) h = sgn * min(opt%maximum_step, max(opt%minimum_step, abs(h)))
        cycle
      end if

      clip_t = target_t
      if (opt%dense_output) then
        clip_t = target_times(nt)
        rem = (clip_t - t) - t_comp
      end if

      if (res%accepted_steps + res%rejected_steps >= opt%maximum_steps) then
        res%status = ias15_status_max_steps
        res%final_state = y + y_comp
        res%final_time = t + t_comp
        return
      end if

      if (abs(h) > abs(rem)) then
        call rescale_b_origin(b, rem / h)
        h = rem
      end if

      if (abs(h) < opt%minimum_step .and. abs(rem) > opt%minimum_step * (1.0_rk + 1.0e-12_rk)) then
        res%status = ias15_status_min_step
        res%final_state = y + y_comp
        res%final_time = t + t_comp
        return
      end if

      b_save = b
      res%last_stage_residual = -1.0_rk
      call ias15_step(rhs, t + t_comp, y + y_comp, h, opt, b, trial, err_norm, &
          res%force_evaluations, st, step_a0, res%last_stage_residual, res%last_error_component)
      res%last_error = err_norm
      res%last_attempt_step = h

      if (st /= ias15_status_ok) then
        b = b_save
        if (st == ias15_status_stage_not_converged) then
          res%rejected_steps = res%rejected_steps + 1_ik
          res%stage_rejections = res%stage_rejections + 1_ik
          if (abs(h) <= opt%minimum_step * (1.0_rk + 1.0e-12_rk)) then
            res%status = ias15_status_min_step
            res%final_state = y + y_comp
            res%final_time = t + t_comp
            return
          end if
          h_new = sgn * max(opt%minimum_step, 0.25_rk * abs(h))
          call rescale_b_origin(b, h_new / h)
          h = h_new
          cycle
        end if
        res%status = st
        res%final_state = y + y_comp
        res%final_time = t + t_comp
        return
      end if

      if (err_norm > 1.0_rk .and. abs(h) > opt%minimum_step * (1.0_rk + 1.0e-12_rk)) then
        b = b_save
        res%rejected_steps = res%rejected_steps + 1_ik
        res%error_rejections = res%error_rejections + 1_ik
        fac = max(0.1_rk, 0.9_rk * err_norm**(-1.0_rk / 7.0_rk))
        h_new = sgn * max(opt%minimum_step, min(0.5_rk, fac) * abs(h))
        call rescale_b_origin(b, h_new / h)
        h = h_new
        cycle
      end if

      if (err_norm > 1.0_rk) then
        res%status = ias15_status_min_step
        res%final_state = y + y_comp
        res%final_time = t + t_comp
        return
      end if

      step_start = y + y_comp
      t_old = t
      comp_old = t_comp
      delta = trial - step_start
      call two_sum_vector(y, delta, y_comp)
      call two_sum_scalar(t, h, t_comp)
      if (h == rem) then
        t = clip_t
        t_comp = 0.0_rk
      end if
      res%accepted_steps = res%accepted_steps + 1_ik
      res%last_step = h

      if (opt%dense_output) then
        do while (k < nt)
          if (sgn * ((target_times(k) - t) - t_comp) >= -tol) exit
          s = ((target_times(k) - t_old) - comp_old) / h
          call eval_radau_poly(step_start, step_a0, b, h, s, res%target_states(:, k))
          res%completed_targets = k
          res%final_time = target_times(k)
          k = k + 1_ik
        end do
      end if

      fac = min(5.0_rk, max(0.2_rk, 0.9_rk * max(err_norm, 1.0e-14_rk)**(-1.0_rk / 7.0_rk)))
      h_new = sgn * min(opt%maximum_step, max(opt%minimum_step, abs(h) * fac))
      call shift_b_predict(b, h_new / h)
      h = h_new
      tol = max(1.0e-12_rk, abs(h) * 1.0e-12_rk)
    end do

    res%final_state = y + y_comp
    res%valid = .true.
    res%status = ias15_status_ok
  end subroutine ias15_propagate_targets

end module apsis_ias15
