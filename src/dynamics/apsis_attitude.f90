! Clean-room measured spacecraft attitude table (SRF-to-GCRS quaternion series)
! with shortest-arc SLERP interpolation and strict coverage-bound enforcement.
!
! Supported text table format (matching prepared Copernicus AUX_PROQUA tables):
!   # epoch_scale=GPS|UTC|TAI|TT  quaternion_order=scalar_first|scalar_last
!   YYYY MM DD hh mm ss.ssssss  q0 q1 q2 q3 [optional columns...]
!
! Rotation convention (Hamilton scalar-first q = [q0, q1, q2, q3]):
!   v_GCRS = R_body_to_gcrs * v_body
module apsis_attitude
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use apsis_kinds, only: ik => i32, rk => r64
  use apsis_fundamental_astronomy, only: fa_cal2jd
  use apsis_time_service, only: tai_to_tt, time_conversion_result_t, utc_from_calendar, utc_to_tai
  use apsis_time_types, only: epoch_t
  implicit none
  private

  type, public :: attitude_table_t
    real(rk) :: jd0_p1 = 0.0_rk
    real(rk) :: jd0_p2 = 0.0_rk
    real(rk), allocatable :: t_s(:)
    real(rk), allocatable :: q(:, :)  ! (4, n) scalar-first unit quaternions [q0, q1, q2, q3]
    integer(ik) :: n_samples = 0_ik
    character(len=16) :: epoch_scale = 'GPS'
    character(len=512) :: source_path = ''
    logical :: initialized = .false.
  end type attitude_table_t

  public :: load_attitude_table
  public :: evaluate_attitude_table
  public :: quat_to_rotmat
  public :: slerp_quat

contains

  subroutine load_attitude_table(path, table, ok, err_msg)
    character(len=*), intent(in) :: path
    type(attitude_table_t), intent(out) :: table
    logical, intent(out) :: ok
    character(len=*), intent(out) :: err_msg

    integer(ik) :: u, ios, n, cap, yr, mo, dy, hr, mn
    real(rk) :: sec, qraw(4), qnrm, tt_p1, tt_p2, dt_s
    real(rk), allocatable :: t_tmp(:), q_tmp(:, :)
    character(len=512) :: line
    character(len=16) :: scale_str
    logical :: scalar_last
    type(time_conversion_result_t) :: c_utc, c_tai, c_tt

    ok = .false.
    err_msg = ''
    scale_str = 'GPS'
    scalar_last = .false.

    open(newunit=u, file=trim(path), status='old', action='read', iostat=ios)
    if (ios /= 0) then
      err_msg = 'cannot open attitude table: ' // trim(path)
      return
    end if

    cap = 1024_ik
    allocate(table%t_s(cap), table%q(4, cap))
    n = 0_ik

    do
      read(u, '(A)', iostat=ios) line
      if (ios /= 0) exit
      line = adjustl(line)
      if (len_trim(line) == 0) cycle
      if (line(1:1) == '#') then
        call parse_header_hint(line, scale_str, scalar_last)
        cycle
      end if

      read(line, *, iostat=ios) yr, mo, dy, hr, mn, sec, qraw(1), qraw(2), qraw(3), qraw(4)
      if (ios /= 0) then
        close(u)
        err_msg = 'invalid attitude record: ' // trim(line)
        return
      end if

      if (scalar_last) qraw = [qraw(4), qraw(1), qraw(2), qraw(3)]
      if (.not. all(ieee_is_finite(qraw))) then
        close(u)
        err_msg = 'non-finite quaternion in attitude table'
        return
      end if
      qnrm = norm2(qraw)
      if (abs(qnrm - 1.0_rk) > 1.0e-2_rk .or. qnrm <= 0.0_rk) then
        close(u)
        err_msg = 'non-unit quaternion in attitude table'
        return
      end if
      qraw = qraw / qnrm

      call calendar_to_tt_jd(yr, mo, dy, hr, mn, sec, trim(scale_str), tt_p1, tt_p2, ok)
      if (.not. ok) then
        close(u)
        err_msg = 'failed converting attitude timestamp to TT'
        return
      end if
      ok = .false.

      if (n == 0_ik) then
        table%jd0_p1 = tt_p1
        table%jd0_p2 = tt_p2
        dt_s = 0.0_rk
      else
        dt_s = ((tt_p1 - table%jd0_p1) + (tt_p2 - table%jd0_p2)) * 86400.0_rk
        if (dt_s <= table%t_s(n)) then
          close(u)
          err_msg = 'attitude table epochs must be strictly increasing'
          return
        end if
      end if

      n = n + 1_ik
      if (n > cap) then
        allocate(t_tmp(2_ik * cap), q_tmp(4, 2_ik * cap))
        t_tmp(1:cap) = table%t_s
        q_tmp(:, 1:cap) = table%q
        call move_alloc(t_tmp, table%t_s)
        call move_alloc(q_tmp, table%q)
        cap = 2_ik * cap
      end if
      table%t_s(n) = dt_s
      table%q(:, n) = qraw
    end do
    close(u)

    if (n < 2_ik) then
      err_msg = 'attitude table requires at least 2 samples'
      return
    end if

    allocate(t_tmp(n), q_tmp(4, n))
    t_tmp = table%t_s(1:n)
    q_tmp = table%q(:, 1:n)
    call move_alloc(t_tmp, table%t_s)
    call move_alloc(q_tmp, table%q)
    table%n_samples = n
    table%epoch_scale = trim(scale_str)
    table%source_path = trim(path)
    table%initialized = .true.
    ok = .true.
  end subroutine load_attitude_table

  pure subroutine evaluate_attitude_table(table, tt_epoch, r_body_to_gcrs, ok)
    type(attitude_table_t), intent(in) :: table
    type(epoch_t), intent(in) :: tt_epoch
    real(rk), intent(out) :: r_body_to_gcrs(3, 3)
    logical, intent(out) :: ok

    real(rk) :: t_q, t_lo, t_hi, frac, q_interp(4)
    integer(ik) :: lo, hi, mid

    ok = .false.
    r_body_to_gcrs = 0.0_rk
    if (.not. table%initialized .or. table%n_samples < 2_ik) return

    t_q = ((tt_epoch%jd%part1 - table%jd0_p1) + (tt_epoch%jd%part2 - table%jd0_p2)) * 86400.0_rk
    if (.not. ieee_is_finite(t_q)) return
    ! Strict bounds check: no physical extrapolation outside attitude table coverage.
    if (t_q < table%t_s(1) - 1.0e-3_rk .or. t_q > table%t_s(table%n_samples) + 1.0e-3_rk) return

    t_q = max(table%t_s(1), min(table%t_s(table%n_samples), t_q))
    lo = 1_ik
    hi = table%n_samples
    do while (hi - lo > 1_ik)
      mid = (lo + hi) / 2_ik
      if (table%t_s(mid) <= t_q) then
        lo = mid
      else
        hi = mid
      end if
    end do

    t_lo = table%t_s(lo)
    t_hi = table%t_s(hi)
    if (t_hi <= t_lo) return
    frac = (t_q - t_lo) / (t_hi - t_lo)
    q_interp = slerp_quat(table%q(:, lo), table%q(:, hi), frac)
    r_body_to_gcrs = quat_to_rotmat(q_interp)
    ok = .true.
  end subroutine evaluate_attitude_table

  pure function slerp_quat(q1, q2, frac) result(q)
    !! Shortest-arc spherical linear interpolation between unit quaternions.
    real(rk), intent(in) :: q1(4), q2(4), frac
    real(rk) :: q(4), qb(4), d, theta, sin_t, w1, w2

    qb = q2
    d = dot_product(q1, qb)
    if (d < 0.0_rk) then
      qb = -qb
      d = -d
    end if
    d = min(1.0_rk, d)
    if (d > 1.0_rk - 1.0e-8_rk) then
      q = (1.0_rk - frac) * q1 + frac * qb
    else
      theta = acos(d)
      sin_t = sin(theta)
      w1 = sin((1.0_rk - frac) * theta) / sin_t
      w2 = sin(frac * theta) / sin_t
      q = w1 * q1 + w2 * qb
    end if
    q = q / norm2(q)
  end function slerp_quat

  pure function quat_to_rotmat(q) result(r)
    !! Hamilton scalar-first unit quaternion q = [q0, q1, q2, q3] -> rotation matrix.
    real(rk), intent(in) :: q(4)
    real(rk) :: r(3, 3)
    real(rk) :: q0, q1, q2, q3

    q0 = q(1); q1 = q(2); q2 = q(3); q3 = q(4)
    r(1, 1) = 1.0_rk - 2.0_rk * (q2 * q2 + q3 * q3)
    r(1, 2) = 2.0_rk * (q1 * q2 - q0 * q3)
    r(1, 3) = 2.0_rk * (q1 * q3 + q0 * q2)
    r(2, 1) = 2.0_rk * (q1 * q2 + q0 * q3)
    r(2, 2) = 1.0_rk - 2.0_rk * (q1 * q1 + q3 * q3)
    r(2, 3) = 2.0_rk * (q2 * q3 - q0 * q1)
    r(3, 1) = 2.0_rk * (q1 * q3 - q0 * q2)
    r(3, 2) = 2.0_rk * (q2 * q3 + q0 * q1)
    r(3, 3) = 1.0_rk - 2.0_rk * (q1 * q1 + q2 * q2)
  end function quat_to_rotmat

  subroutine parse_header_hint(line, scale_str, scalar_last)
    character(len=*), intent(in) :: line
    character(len=*), intent(inout) :: scale_str
    logical, intent(inout) :: scalar_last
    integer :: pos, k

    pos = index(line, 'epoch_scale=')
    if (pos > 0) then
      k = pos + 12
      scale_str = ''
      do while (k <= len_trim(line))
        if (line(k:k) == ' ' .or. line(k:k) == ',') exit
        scale_str = trim(scale_str) // line(k:k)
        k = k + 1
      end do
    end if
    if (index(line, 'quaternion_order=scalar_last') > 0) scalar_last = .true.
    if (index(line, 'quaternion_order=scalar_first') > 0) scalar_last = .false.
  end subroutine parse_header_hint

  subroutine calendar_to_tt_jd(yr, mo, dy, hr, mn, sec, scale_str, tt_p1, tt_p2, ok)
    integer(ik), intent(in) :: yr, mo, dy, hr, mn
    real(rk), intent(in) :: sec
    character(len=*), intent(in) :: scale_str
    real(rk), intent(out) :: tt_p1, tt_p2
    logical, intent(out) :: ok
    type(time_conversion_result_t) :: c_cal, c_tai, c_tt
    real(rk) :: djm0, djm, sod
    integer(ik) :: st

    ok = .false.
    tt_p1 = 0.0_rk; tt_p2 = 0.0_rk

    if (trim(scale_str) == 'UTC') then
      c_cal = utc_from_calendar(yr, mo, dy, hr, mn, sec)
      if (.not. c_cal%has_value) return
      c_tai = utc_to_tai(c_cal%epoch)
      if (.not. c_tai%has_value) return
      c_tt = tai_to_tt(c_tai%epoch)
      if (.not. c_tt%has_value) return
      tt_p1 = c_tt%epoch%jd%part1
      tt_p2 = c_tt%epoch%jd%part2
      ok = .true.
      return
    end if

    call fa_cal2jd(yr, mo, dy, djm0, djm, st)
    if (st /= 0_ik) return
    sod = real(hr, rk) * 3600.0_rk + real(mn, rk) * 60.0_rk + sec

    select case (trim(scale_str))
    case ('GPS')
      tt_p1 = djm0 + djm
      tt_p2 = (sod + 51.184_rk) / 86400.0_rk
      ok = .true.
    case ('TAI')
      tt_p1 = djm0 + djm
      tt_p2 = (sod + 32.184_rk) / 86400.0_rk
      ok = .true.
    case ('TT')
      tt_p1 = djm0 + djm
      tt_p2 = sod / 86400.0_rk
      ok = .true.
    case default
      ok = .false.
    end select
  end subroutine calendar_to_tt_jd

end module apsis_attitude
