module apsis_ppn_schwarzschild
  !! First post-Newtonian Schwarzschild correction for Earth-centered GCRS states (IERS TN36 Eq. 10.12).
  use apsis_kinds, only: r64
  use apsis_status, only: operation_status_t, status_invalid_argument, status_ok, &
      status_outside_validity
  implicit none
  private

  character(len=*), parameter, public :: ppn_gcrs_frame = "GCRS"
  character(len=*), parameter, public :: ppn_si_units = "SI"

  type, public :: ppn_schwarzschild_result_t
    real(r64) :: acceleration_m_per_s2(3) = 0.0_r64
    real(r64) :: position_jacobian_s2_per_m(3, 3) = 0.0_r64
    real(r64) :: velocity_jacobian_per_s(3, 3) = 0.0_r64
    real(r64) :: gm_partial_per_m2(3) = 0.0_r64
    real(r64) :: beta_partial_m_per_s2(3) = 0.0_r64
    real(r64) :: gamma_partial_m_per_s2(3) = 0.0_r64
    type(operation_status_t) :: status
    logical :: has_value = .false.
  end type ppn_schwarzschild_result_t

  public :: evaluate_ppn_schwarzschild

contains

  function evaluate_ppn_schwarzschild(position_m, velocity_m_per_s, &
      gm_m3_per_s2, beta, gamma, c_m_per_s, frame_id, unit_system) result(result)
    real(r64), intent(in) :: position_m(3), velocity_m_per_s(3)
    real(r64), intent(in) :: gm_m3_per_s2, beta, gamma, c_m_per_s
    character(len=*), intent(in) :: frame_id, unit_system
    type(ppn_schwarzschild_result_t) :: result
    real(r64) :: r, inv_r, inv_r3, inv_r5, c2, inv_c2, v2, rv
    real(r64) :: q, a_c, b_c, p_c, q_c, corr(3), id(3, 3)
    real(r64) :: dadp(3), dbdp(3), dqdp(3), dadv(3), dbdv(3)

    if (trim(frame_id) /= ppn_gcrs_frame .or. trim(unit_system) /= ppn_si_units .or. &
        gm_m3_per_s2 <= 0.0_r64 .or. c_m_per_s <= 0.0_r64) then
      result%status%code = status_invalid_argument
      result%status%message = "invalid Schwarzschild frame, units, or constants"
      return
    end if
    r = norm2(position_m)
    if (r <= tiny(1.0_r64)) then
      result%status%code = status_outside_validity
      result%status%message = "Schwarzschild radius underflow"
      return
    end if

    inv_r = 1.0_r64 / r
    inv_r3 = inv_r ** 3
    inv_r5 = inv_r3 * inv_r ** 2
    c2 = c_m_per_s * c_m_per_s
    inv_c2 = 1.0_r64 / c2
    v2 = dot_product(velocity_m_per_s, velocity_m_per_s)
    rv = dot_product(position_m, velocity_m_per_s)
    if (v2 >= 0.1_r64 * c2 .or. gm_m3_per_s2 * inv_c2 * inv_r >= 0.1_r64) then
      result%status%code = status_outside_validity
      result%status%message = "Schwarzschild weak-field domain exceeded"
      return
    end if

    p_c = 2.0_r64 * (beta + gamma)
    q_c = 2.0_r64 * (1.0_r64 + gamma)
    q = gm_m3_per_s2 * inv_c2 * inv_r3
    a_c = p_c * gm_m3_per_s2 * inv_r - gamma * v2
    b_c = q_c * rv
    corr = a_c * position_m + b_c * velocity_m_per_s
    result%acceleration_m_per_s2 = q * corr

    id = 0.0_r64; id(1, 1) = 1.0_r64; id(2, 2) = 1.0_r64; id(3, 3) = 1.0_r64
    dadp = -p_c * gm_m3_per_s2 * inv_r3 * position_m
    dbdp = q_c * velocity_m_per_s
    dqdp = -3.0_r64 * gm_m3_per_s2 * inv_c2 * inv_r5 * position_m
    dadv = -2.0_r64 * gamma * velocity_m_per_s
    dbdv = q_c * position_m
    result%position_jacobian_s2_per_m = q * a_c * id + &
        q * outer_prod(position_m, dadp) + q * outer_prod(velocity_m_per_s, dbdp) + &
        outer_prod(corr, dqdp)
    result%velocity_jacobian_per_s = q * b_c * id + &
        q * outer_prod(position_m, dadv) + q * outer_prod(velocity_m_per_s, dbdv)
    result%gm_partial_per_m2 = inv_c2 * inv_r3 * corr + q * p_c * inv_r * position_m
    result%beta_partial_m_per_s2 = q * (2.0_r64 * gm_m3_per_s2 * inv_r) * position_m
    result%gamma_partial_m_per_s2 = q * ((2.0_r64 * gm_m3_per_s2 * inv_r - v2) * position_m + &
        2.0_r64 * rv * velocity_m_per_s)
    result%status%code = status_ok
    result%status%message = "ok"
    result%has_value = .true.
  end function evaluate_ppn_schwarzschild

  pure function outer_prod(u, v) result(m)
    real(r64), intent(in) :: u(3), v(3)
    real(r64) :: m(3, 3)
    integer :: i, j
    do j = 1, 3
      do i = 1, 3
        m(i, j) = u(i) * v(j)
      end do
    end do
  end function outer_prod

end module apsis_ppn_schwarzschild
