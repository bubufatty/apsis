! Clean-room Bias-SINEX 1.00 GNSS Observable-Specific Signal Bias (OSB) loader.
! Parses satellite code and carrier-phase OSB entries (PRN + observable code + validity)
! and converts ns/cyc biases to meters for Melbourne-Wuebbena and PPP-AR.
module apsis_gnss_osb
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use apsis_kinds, only: ik => i32, rk => r64
  use apsis_fundamental_astronomy, only: fa_cal2jd
  implicit none
  private

  real(rk), parameter :: c_light = 299792458.0_rk

  type, public :: gnss_osb_entry_t
    character(len=3) :: sv_id = ''
    character(len=3) :: obs_code = ''
    real(rk) :: valid_from_jd = -1.0e12_rk
    real(rk) :: valid_until_jd = 1.0e12_rk
    real(rk) :: bias_m = 0.0_rk
  end type gnss_osb_entry_t

  type, public :: gnss_osb_catalog_t
    type(gnss_osb_entry_t), allocatable :: entries(:)
    integer(ik) :: n_entries = 0_ik
    logical :: initialized = .false.
  end type gnss_osb_catalog_t

  public :: load_gnss_osb_file
  public :: lookup_gnss_osb_m
  public :: form_melbourne_wubbena_cyc

contains

  subroutine load_gnss_osb_file(path, cat, ok, err_msg)
    character(len=*), intent(in) :: path
    type(gnss_osb_catalog_t), intent(out) :: cat
    logical, intent(out) :: ok
    character(len=*), intent(out) :: err_msg

    integer(ik) :: u, ios, n, cap
    character(len=256) :: line
    character(len=4) :: btype, unit_str
    character(len=4) :: svn
    character(len=3) :: sv_id, obs1, obs2
    character(len=9) :: sta
    character(len=14) :: t_start, t_end
    real(rk) :: val, jd0, jd1
    logical :: in_sol, t_ok
    type(gnss_osb_entry_t), allocatable :: tmp(:)

    ok = .false.
    err_msg = ''
    open(newunit=u, file=trim(path), status='old', action='read', iostat=ios)
    if (ios /= 0) then
      err_msg = 'cannot open OSB file: ' // trim(path)
      return
    end if

    cap = 1024_ik
    allocate(cat%entries(cap))
    n = 0_ik
    in_sol = .false.

    do
      read(u, '(A)', iostat=ios) line
      if (ios /= 0) exit
      if (len_trim(line) == 0) cycle
      if (line(1:1) == '*') cycle
      if (index(line, '+BIAS/SOLUTION') == 1) then
        in_sol = .true.
        cycle
      else if (index(line, '-BIAS/SOLUTION') == 1) then
        exit
      end if
      if (.not. in_sol) cycle
      if (len_trim(line) < 91) cycle

      btype = adjustl(line(2:5))
      if (trim(btype) /= 'OSB') cycle
      svn = adjustl(line(7:10))
      sv_id = adjustl(line(12:14))
      sta = adjustl(line(16:24))
      if (len_trim(sta) > 0) cycle  ! satellite-only biases have blank station field
      if (len_trim(sv_id) < 3) cycle
      obs1 = adjustl(line(26:29))
      obs2 = adjustl(line(31:34))
      if (len_trim(obs2) > 0) cycle  ! pure OSB has blank OBS2
      t_start = adjustl(line(36:49))
      t_end = adjustl(line(51:64))
      unit_str = adjustl(line(66:69))
      read(line(71:91), *, iostat=ios) val
      if (ios /= 0 .or. .not. ieee_is_finite(val)) cycle

      call parse_bia_epoch(t_start, jd0, t_ok)
      if (.not. t_ok) cycle
      call parse_bia_epoch(t_end, jd1, t_ok)
      if (.not. t_ok) cycle

      if (trim(unit_str) == 'ns') then
        val = val * 1.0e-9_rk * c_light
      else if (trim(unit_str) /= 'm') then
        cycle
      end if

      n = n + 1_ik
      if (n > cap) then
        allocate(tmp(2_ik * cap))
        tmp(1:cap) = cat%entries
        call move_alloc(tmp, cat%entries)
        cap = 2_ik * cap
      end if
      cat%entries(n)%sv_id = sv_id
      cat%entries(n)%obs_code = obs1
      cat%entries(n)%valid_from_jd = jd0
      cat%entries(n)%valid_until_jd = jd1
      cat%entries(n)%bias_m = val
    end do
    close(u)

    if (n == 0_ik) then
      err_msg = 'no satellite OSB entries found in ' // trim(path)
      return
    end if
    allocate(tmp(n))
    tmp = cat%entries(1:n)
    call move_alloc(tmp, cat%entries)
    cat%n_entries = n
    cat%initialized = .true.
    ok = .true.
  end subroutine load_gnss_osb_file

  pure subroutine lookup_gnss_osb_m(cat, sv_id, obs_code, jd_utc, bias_m, found)
    type(gnss_osb_catalog_t), intent(in) :: cat
    character(len=*), intent(in) :: sv_id, obs_code
    real(rk), intent(in) :: jd_utc
    real(rk), intent(out) :: bias_m
    logical, intent(out) :: found
    integer(ik) :: i

    found = .false.
    bias_m = 0.0_rk
    if (.not. cat%initialized) return
    do i = 1_ik, cat%n_entries
      if (trim(cat%entries(i)%sv_id) /= trim(sv_id)) cycle
      if (trim(cat%entries(i)%obs_code) /= trim(obs_code)) cycle
      if (jd_utc >= cat%entries(i)%valid_from_jd - 1.0e-6_rk .and. &
          jd_utc <= cat%entries(i)%valid_until_jd + 1.0e-6_rk) then
        bias_m = cat%entries(i)%bias_m
        found = .true.
        return
      end if
    end do
  end subroutine lookup_gnss_osb_m

  pure real(rk) function form_melbourne_wubbena_cyc(l1_m, l2_m, c1_m, c2_m, f1_hz, f2_hz) result(mw_cyc)
    !! Melbourne-Wuebbena combination in wide-lane cycles (lambda_wl = c / (f1 - f2)).
    real(rk), intent(in) :: l1_m, l2_m, c1_m, c2_m, f1_hz, f2_hz
    real(rk) :: lam_wl, l_wl, c_nl

    lam_wl = c_light / (f1_hz - f2_hz)
    l_wl = (f1_hz * l1_m - f2_hz * l2_m) / (f1_hz - f2_hz)
    c_nl = (f1_hz * c1_m + f2_hz * c2_m) / (f1_hz + f2_hz)
    mw_cyc = (l_wl - c_nl) / lam_wl
  end function form_melbourne_wubbena_cyc

  subroutine parse_bia_epoch(text, jd, ok)
    character(len=*), intent(in) :: text
    real(rk), intent(out) :: jd
    logical, intent(out) :: ok
    integer(ik) :: yr, doy, sod, ios, st
    real(rk) :: djm0, djm

    ok = .false.
    jd = 0.0_rk
    read(text, '(I4,1X,I3,1X,I5)', iostat=ios) yr, doy, sod
    if (ios /= 0) return
    call fa_cal2jd(yr, 1_ik, 1_ik, djm0, djm, st)
    if (st /= 0_ik) return
    jd = djm0 + djm + real(doy - 1_ik, rk) + real(sod, rk) / 86400.0_rk
    ok = .true.
  end subroutine parse_bia_epoch

end module apsis_gnss_osb
