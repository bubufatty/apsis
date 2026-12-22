! Clean-room IGS ANTEX 1.4 satellite antenna PCO loader, nominal GNSS
! yaw-steering attitude frame, and Wu et al. (1993) carrier-phase wind-up model.
module apsis_gnss_antex
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use apsis_kinds, only: ik => i32, rk => r64
  use apsis_fundamental_astronomy, only: fa_cal2jd
  implicit none
  private

  real(rk), parameter :: two_pi = 6.28318530717958647692_rk
  real(rk), parameter :: c_light = 299792458.0_rk

  type, public :: gnss_pcv_table_t
    !! Azimuth-independent (NOAZI) phase-center-variation table, uniformly spaced in angle.
    real(rk) :: ang0_deg = 0.0_rk
    real(rk) :: dang_deg = 1.0_rk
    real(rk), allocatable :: v_m(:)
  end type gnss_pcv_table_t

  type, public :: gnss_sv_pco_entry_t
    character(len=3) :: sv_id = ''
    real(rk) :: valid_from_jd = -1.0e12_rk
    real(rk) :: valid_until_jd = 1.0e12_rk
    real(rk) :: pco_f1_m(3) = 0.0_rk  ! satellite body frame [X, Y, Z] (m) for band 1 (e.g. G01)
    real(rk) :: pco_f2_m(3) = 0.0_rk  ! satellite body frame [X, Y, Z] (m) for band 2 (e.g. G02)
    type(gnss_pcv_table_t) :: pcv_f1, pcv_f2  ! nadir-angle PCV (m)
    logical :: has_f1 = .false.
    logical :: has_f2 = .false.
  end type gnss_sv_pco_entry_t

  type, public :: gnss_rx_antenna_t
    !! Receiver antenna PCO [X(north), Y(east), Z(up)] (m) and zenith-angle PCV (m).
    !! The azimuthal PCV grid is deliberately not applied (azimuth sense of a
    !! spacecraft antenna frame is not defined by ANTEX).
    character(len=20) :: antenna_type = ''
    real(rk) :: pco_f1_m(3) = 0.0_rk
    real(rk) :: pco_f2_m(3) = 0.0_rk
    type(gnss_pcv_table_t) :: pcv_f1, pcv_f2
    logical :: initialized = .false.
  end type gnss_rx_antenna_t

  type, public :: gnss_antex_catalog_t
    type(gnss_sv_pco_entry_t), allocatable :: entries(:)
    integer(ik) :: n_entries = 0_ik
    logical :: initialized = .false.
  end type gnss_antex_catalog_t

  public :: load_gnss_antex_satellites
  public :: load_gnss_rx_antenna
  public :: find_gnss_sv_entry
  public :: gnss_sv_pcv_if_m
  public :: gnss_rx_pco_if_m
  public :: gnss_rx_pcv_if_m
  public :: lookup_gnss_sv_pco
  public :: gnss_sv_yaw_attitude_gcrs
  public :: evaluate_phase_windup_cycles
  public :: gnss_if_windup_wavelength_m

contains

  subroutine load_gnss_antex_satellites(path, cat, ok, err_msg)
    character(len=*), intent(in) :: path
    type(gnss_antex_catalog_t), intent(out) :: cat
    logical, intent(out) :: ok
    character(len=*), intent(out) :: err_msg

    integer(ik) :: u, ios, n, cap, yr, mo, dy, hr, mn, st
    real(rk) :: sec, djm0, djm, neu_mm(3), zen1, zen2, dzen
    character(len=4096) :: line
    character(len=20) :: label
    character(len=3) :: sv_id, freq_id
    logical :: in_sat, in_freq
    type(gnss_sv_pco_entry_t) :: cur
    type(gnss_sv_pco_entry_t), allocatable :: tmp(:)

    ok = .false.
    err_msg = ''
    open(newunit=u, file=trim(path), status='old', action='read', iostat=ios)
    if (ios /= 0) then
      err_msg = 'cannot open ANTEX file: ' // trim(path)
      return
    end if

    cap = 256_ik
    allocate(cat%entries(cap))
    n = 0_ik
    in_sat = .false.
    in_freq = .false.
    freq_id = ''

    do
      read(u, '(A)', iostat=ios) line
      if (ios /= 0) exit
      if (len_trim(line) < 9) cycle
      if (in_sat .and. in_freq .and. index(line(1:10), 'NOAZI') > 0) then
        if (freq_id == 'G01') call read_noazi_row(line, zen1, zen2, dzen, cur%pcv_f1)
        if (freq_id == 'G02') call read_noazi_row(line, zen1, zen2, dzen, cur%pcv_f2)
        cycle
      end if
      if (len_trim(line) < 61) cycle
      label = adjustl(line(61:min(len(line), 80)))

      if (index(label, 'START OF ANTENNA') == 1) then
        cur = gnss_sv_pco_entry_t()
        in_sat = .false.
        in_freq = .false.
        zen1 = 0.0_rk; zen2 = 0.0_rk; dzen = 1.0_rk
      else if (index(label, 'ZEN1 / ZEN2 / DZEN') == 1) then
        read(line(1:60), *, iostat=ios) zen1, zen2, dzen
        if (ios /= 0) then
          zen1 = 0.0_rk; zen2 = 0.0_rk; dzen = 1.0_rk
        end if
      else if (index(label, 'TYPE / SERIAL NO') == 1) then
        sv_id = adjustl(line(21:23))
        if (is_gnss_prn(sv_id)) then
          cur%sv_id = sv_id
          in_sat = .true.
        end if
      else if (in_sat .and. index(label, 'VALID FROM') == 1) then
        read(line(1:60), *, iostat=ios) yr, mo, dy, hr, mn, sec
        if (ios == 0) then
          call fa_cal2jd(yr, mo, dy, djm0, djm, st)
          if (st == 0_ik) cur%valid_from_jd = djm0 + djm + (hr * 3600.0_rk + mn * 60.0_rk + sec) / 86400.0_rk
        end if
      else if (in_sat .and. index(label, 'VALID UNTIL') == 1) then
        read(line(1:60), *, iostat=ios) yr, mo, dy, hr, mn, sec
        if (ios == 0) then
          call fa_cal2jd(yr, mo, dy, djm0, djm, st)
          if (st == 0_ik) cur%valid_until_jd = djm0 + djm + (hr * 3600.0_rk + mn * 60.0_rk + sec) / 86400.0_rk
        end if
      else if (in_sat .and. index(label, 'START OF FREQUENCY') == 1) then
        freq_id = adjustl(line(1:10))
        in_freq = .true.
      else if (in_sat .and. in_freq .and. index(label, 'NORTH / EAST / UP') == 1) then
        read(line(1:60), *, iostat=ios) neu_mm(1), neu_mm(2), neu_mm(3)
        if (ios == 0) then
          ! In IGS ANTEX satellite blocks, NORTH/EAST/UP columns store satellite body [X, Y, Z] in mm.
          if (freq_id == 'G01' .or. freq_id == 'E01' .or. freq_id == 'R01' .or. freq_id == 'C01') then
            cur%pco_f1_m = neu_mm * 1.0e-3_rk
            cur%has_f1 = .true.
          else if (freq_id == 'G02' .or. freq_id == 'E05' .or. freq_id == 'R02' .or. freq_id == 'C02') then
            cur%pco_f2_m = neu_mm * 1.0e-3_rk
            cur%has_f2 = .true.
          end if
        end if
      else if (in_sat .and. index(label, 'END OF FREQUENCY') == 1) then
        in_freq = .false.
      else if (in_sat .and. index(label, 'END OF ANTENNA') == 1) then
        if (cur%has_f1) then
          if (.not. cur%has_f2) then
            cur%pco_f2_m = cur%pco_f1_m
            if (allocated(cur%pcv_f1%v_m)) cur%pcv_f2 = cur%pcv_f1
          end if
          n = n + 1_ik
          if (n > cap) then
            allocate(tmp(2_ik * cap))
            tmp(1:cap) = cat%entries
            call move_alloc(tmp, cat%entries)
            cap = 2_ik * cap
          end if
          cat%entries(n) = cur
        end if
        in_sat = .false.
        in_freq = .false.
      end if
    end do
    close(u)

    if (n == 0_ik) then
      err_msg = 'no GNSS satellite antenna entries found in ' // trim(path)
      return
    end if
    allocate(tmp(n))
    tmp = cat%entries(1:n)
    call move_alloc(tmp, cat%entries)
    cat%n_entries = n
    cat%initialized = .true.
    ok = .true.
  end subroutine load_gnss_antex_satellites

  subroutine read_noazi_row(line, zen1, zen2, dzen, tab)
    character(len=*), intent(in) :: line
    real(rk), intent(in) :: zen1, zen2, dzen
    type(gnss_pcv_table_t), intent(inout) :: tab
    integer(ik) :: n, ios
    real(rk), allocatable :: vals(:)

    if (dzen <= 0.0_rk .or. zen2 < zen1) return
    n = nint((zen2 - zen1) / dzen) + 1_ik
    allocate(vals(n))
    read(line(index(line, 'NOAZI') + 5:), *, iostat=ios) vals
    if (ios /= 0) return
    tab%ang0_deg = zen1
    tab%dang_deg = dzen
    if (allocated(tab%v_m)) deallocate(tab%v_m)
    allocate(tab%v_m(n))
    tab%v_m = vals * 1.0e-3_rk
  end subroutine read_noazi_row

  subroutine load_gnss_rx_antenna(path, antenna_type, rx, ok, err_msg)
    !! Load PCO + zenith PCV of one receiver antenna (by ANTEX TYPE, columns 1-20).
    character(len=*), intent(in) :: path, antenna_type
    type(gnss_rx_antenna_t), intent(out) :: rx
    logical, intent(out) :: ok
    character(len=*), intent(out) :: err_msg
    integer(ik) :: u, ios
    real(rk) :: neu_mm(3), zen1, zen2, dzen
    character(len=4096) :: line
    character(len=20) :: label
    character(len=3) :: freq_id
    logical :: in_ant, in_freq

    ok = .false.
    err_msg = ''
    open(newunit=u, file=trim(path), status='old', action='read', iostat=ios)
    if (ios /= 0) then
      err_msg = 'cannot open receiver ANTEX file: ' // trim(path)
      return
    end if
    in_ant = .false.
    in_freq = .false.
    freq_id = ''
    zen1 = 0.0_rk; zen2 = 90.0_rk; dzen = 1.0_rk
    do
      read(u, '(A)', iostat=ios) line
      if (ios /= 0) exit
      if (len_trim(line) < 9) cycle
      if (in_ant .and. in_freq .and. index(line(1:10), 'NOAZI') > 0) then
        if (freq_id == 'G01') call read_noazi_row(line, zen1, zen2, dzen, rx%pcv_f1)
        if (freq_id == 'G02') call read_noazi_row(line, zen1, zen2, dzen, rx%pcv_f2)
        cycle
      end if
      if (len_trim(line) < 61) cycle
      label = adjustl(line(61:min(len(line), 80)))
      if (index(label, 'TYPE / SERIAL NO') == 1) then
        ! Match on the first token of the type field (radome code in columns 17-20 is ignored)
        in_ant = (first_token(line(1:20)) == trim(antenna_type))
        if (in_ant) rx%antenna_type = trim(antenna_type)
        in_freq = .false.
      else if (in_ant .and. index(label, 'ZEN1 / ZEN2 / DZEN') == 1) then
        read(line(1:60), *, iostat=ios) zen1, zen2, dzen
      else if (in_ant .and. index(label, 'START OF FREQUENCY') == 1) then
        freq_id = adjustl(line(1:10))
        in_freq = .true.
      else if (in_ant .and. in_freq .and. index(label, 'NORTH / EAST / UP') == 1) then
        read(line(1:60), *, iostat=ios) neu_mm(1), neu_mm(2), neu_mm(3)
        if (ios == 0) then
          if (freq_id == 'G01') rx%pco_f1_m = neu_mm * 1.0e-3_rk
          if (freq_id == 'G02') rx%pco_f2_m = neu_mm * 1.0e-3_rk
        end if
      else if (in_ant .and. index(label, 'END OF FREQUENCY') == 1) then
        in_freq = .false.
      else if (in_ant .and. index(label, 'END OF ANTENNA') == 1) then
        exit
      end if
    end do
    close(u)
    if (.not. in_ant .or. .not. allocated(rx%pcv_f1%v_m)) then
      err_msg = 'receiver antenna ' // trim(antenna_type) // ' (G01 NOAZI PCV) not found in ' // trim(path)
      return
    end if
    if (.not. allocated(rx%pcv_f2%v_m)) rx%pcv_f2 = rx%pcv_f1
    rx%initialized = .true.
    ok = .true.
  end subroutine load_gnss_rx_antenna

  pure function first_token(s) result(t)
    character(len=*), intent(in) :: s
    character(len=len(s)) :: t
    integer :: n
    t = adjustl(s)
    n = index(t, ' ')
    if (n > 0) t(n:) = ''
  end function first_token

  pure integer(ik) function find_gnss_sv_entry(cat, sv_id, jd_utc) result(idx)
    type(gnss_antex_catalog_t), intent(in) :: cat
    character(len=*), intent(in) :: sv_id
    real(rk), intent(in) :: jd_utc
    integer(ik) :: i
    idx = 0_ik
    if (.not. cat%initialized) return
    do i = 1_ik, cat%n_entries
      if (trim(cat%entries(i)%sv_id) /= trim(sv_id)) cycle
      if (jd_utc >= cat%entries(i)%valid_from_jd - 1.0e-6_rk .and. &
          jd_utc <= cat%entries(i)%valid_until_jd + 1.0e-6_rk) then
        idx = i
        return
      end if
    end do
  end function find_gnss_sv_entry

  pure real(rk) function pcv_interp_m(tab, ang_deg) result(v)
    type(gnss_pcv_table_t), intent(in) :: tab
    real(rk), intent(in) :: ang_deg
    real(rk) :: x
    integer(ik) :: i, n
    v = 0.0_rk
    if (.not. allocated(tab%v_m)) return
    n = size(tab%v_m, kind=ik)
    if (n < 1_ik) return
    x = (ang_deg - tab%ang0_deg) / tab%dang_deg
    if (x <= 0.0_rk) then
      v = tab%v_m(1)
    else if (x >= real(n - 1_ik, rk)) then
      v = tab%v_m(n)
    else
      i = int(floor(x), ik) + 1_ik
      v = tab%v_m(i) + (x - real(i - 1_ik, rk)) * (tab%v_m(i + 1_ik) - tab%v_m(i))
    end if
  end function pcv_interp_m

  pure real(rk) function if_coeff_1() result(a1)
    real(rk), parameter :: f1 = 1575.42e6_rk, f2 = 1227.60e6_rk
    a1 = f1 * f1 / (f1 * f1 - f2 * f2)
  end function if_coeff_1

  pure real(rk) function gnss_sv_pcv_if_m(cat, idx, nadir_rad, ionosphere_free) result(v)
    !! Satellite nadir-angle PCV (m), ionosphere-free combination when requested.
    type(gnss_antex_catalog_t), intent(in) :: cat
    integer(ik), intent(in) :: idx
    real(rk), intent(in) :: nadir_rad
    logical, intent(in) :: ionosphere_free
    real(rk) :: a1, deg
    v = 0.0_rk
    if (idx < 1_ik .or. idx > cat%n_entries) return
    deg = nadir_rad * 180.0_rk / (two_pi / 2.0_rk)
    if (ionosphere_free) then
      a1 = if_coeff_1()
      v = a1 * pcv_interp_m(cat%entries(idx)%pcv_f1, deg) + &
          (1.0_rk - a1) * pcv_interp_m(cat%entries(idx)%pcv_f2, deg)
    else
      v = pcv_interp_m(cat%entries(idx)%pcv_f1, deg)
    end if
  end function gnss_sv_pcv_if_m

  pure function gnss_rx_pco_if_m(rx, ionosphere_free) result(pco)
    type(gnss_rx_antenna_t), intent(in) :: rx
    logical, intent(in) :: ionosphere_free
    real(rk) :: pco(3), a1
    if (ionosphere_free) then
      a1 = if_coeff_1()
      pco = a1 * rx%pco_f1_m + (1.0_rk - a1) * rx%pco_f2_m
    else
      pco = rx%pco_f1_m
    end if
  end function gnss_rx_pco_if_m

  pure real(rk) function gnss_rx_pcv_if_m(rx, zenith_rad, ionosphere_free) result(v)
    type(gnss_rx_antenna_t), intent(in) :: rx
    real(rk), intent(in) :: zenith_rad
    logical, intent(in) :: ionosphere_free
    real(rk) :: a1, deg
    deg = zenith_rad * 180.0_rk / (two_pi / 2.0_rk)
    if (ionosphere_free) then
      a1 = if_coeff_1()
      v = a1 * pcv_interp_m(rx%pcv_f1, deg) + (1.0_rk - a1) * pcv_interp_m(rx%pcv_f2, deg)
    else
      v = pcv_interp_m(rx%pcv_f1, deg)
    end if
  end function gnss_rx_pcv_if_m

  pure subroutine lookup_gnss_sv_pco(cat, sv_id, jd_utc, ionosphere_free, pco_body_m, found)
    type(gnss_antex_catalog_t), intent(in) :: cat
    character(len=*), intent(in) :: sv_id
    real(rk), intent(in) :: jd_utc
    logical, intent(in) :: ionosphere_free
    real(rk), intent(out) :: pco_body_m(3)
    logical, intent(out) :: found

    real(rk), parameter :: f1_gps = 1575.42e6_rk, f2_gps = 1227.60e6_rk
    real(rk) :: a1, a2
    integer(ik) :: i

    found = .false.
    pco_body_m = 0.0_rk
    if (.not. cat%initialized) return

    do i = 1_ik, cat%n_entries
      if (trim(cat%entries(i)%sv_id) /= trim(sv_id)) cycle
      if (jd_utc >= cat%entries(i)%valid_from_jd - 1.0e-6_rk .and. &
          jd_utc <= cat%entries(i)%valid_until_jd + 1.0e-6_rk) then
        if (ionosphere_free .and. cat%entries(i)%has_f2) then
          a1 = (f1_gps * f1_gps) / (f1_gps * f1_gps - f2_gps * f2_gps)
          a2 = -(f2_gps * f2_gps) / (f1_gps * f1_gps - f2_gps * f2_gps)
          pco_body_m = a1 * cat%entries(i)%pco_f1_m + a2 * cat%entries(i)%pco_f2_m
        else
          pco_body_m = cat%entries(i)%pco_f1_m
        end if
        found = .true.
        return
      end if
    end do
  end subroutine lookup_gnss_sv_pco

  pure subroutine gnss_sv_yaw_attitude_gcrs(r_sv_gcrs, r_sun_gcrs, x_hat, y_hat, z_hat, ok)
    !! IGS nominal yaw-steering body frame in GCRS:
    !!   +z_hat = -r_sv / ||r_sv|| (nadir toward Earth center)
    !!   +y_hat = (z_hat x e_sun) / ||z_hat x e_sun|| (solar-panel axis)
    !!   +x_hat = y_hat x z_hat (Sun-illuminated hemisphere)
    real(rk), intent(in) :: r_sv_gcrs(3), r_sun_gcrs(3)
    real(rk), intent(out) :: x_hat(3), y_hat(3), z_hat(3)
    logical, intent(out) :: ok
    real(rk) :: r_nrm, s_vec(3), s_nrm, y_vec(3), y_nrm

    ok = .false.
    x_hat = 0.0_rk; y_hat = 0.0_rk; z_hat = 0.0_rk
    r_nrm = norm2(r_sv_gcrs)
    if (r_nrm <= 1.0_rk) return
    z_hat = -r_sv_gcrs / r_nrm

    s_vec = r_sun_gcrs - r_sv_gcrs
    s_nrm = norm2(s_vec)
    if (s_nrm <= 1.0_rk) return
    s_vec = s_vec / s_nrm

    y_vec = cross3(z_hat, s_vec)
    y_nrm = norm2(y_vec)
    if (y_nrm <= 1.0e-10_rk) return
    y_hat = y_vec / y_nrm
    x_hat = cross3(y_hat, z_hat)
    ok = .true.
  end subroutine gnss_sv_yaw_attitude_gcrs

  pure subroutine evaluate_phase_windup_cycles(k_tx_to_rx, tx_x, tx_y, rx_x, rx_y, &
      has_prev, prev_cycles, windup_cycles)
    !! Wu et al. (1993) RHCP carrier-phase wind-up in continuous cycles.
    !! k_tx_to_rx is the unit propagation vector from transmitter to receiver.
    real(rk), intent(in) :: k_tx_to_rx(3), tx_x(3), tx_y(3), rx_x(3), rx_y(3)
    logical, intent(in) :: has_prev
    real(rk), intent(in) :: prev_cycles
    real(rk), intent(out) :: windup_cycles

    real(rk) :: d_tx(3), d_rx(3), n_tx, n_rx, cos_a, zeta, dphi

    d_tx = tx_x - k_tx_to_rx * dot_product(k_tx_to_rx, tx_x) - cross3(k_tx_to_rx, tx_y)
    d_rx = rx_x - k_tx_to_rx * dot_product(k_tx_to_rx, rx_x) + cross3(k_tx_to_rx, rx_y)
    n_tx = norm2(d_tx)
    n_rx = norm2(d_rx)
    if (n_tx <= 1.0e-12_rk .or. n_rx <= 1.0e-12_rk) then
      windup_cycles = merge(prev_cycles, 0.0_rk, has_prev)
      return
    end if
    cos_a = max(-1.0_rk, min(1.0_rk, dot_product(d_tx, d_rx) / (n_tx * n_rx)))
    zeta = dot_product(k_tx_to_rx, cross3(d_tx, d_rx))
    dphi = sign(1.0_rk, zeta) * acos(cos_a) / two_pi
    if (has_prev) then
      windup_cycles = real(nint(prev_cycles - dphi), rk) + dphi
    else
      windup_cycles = dphi
    end if
  end subroutine evaluate_phase_windup_cycles

  pure real(rk) function gnss_if_windup_wavelength_m(ionosphere_free, carrier_freq_hz)
    logical, intent(in) :: ionosphere_free
    real(rk), intent(in) :: carrier_freq_hz
    real(rk), parameter :: f1_gps = 1575.42e6_rk, f2_gps = 1227.60e6_rk
    if (ionosphere_free) then
      ! Narrow-lane effective wavelength for L1/L2 ionosphere-free combination: c / (f1 + f2)
      gnss_if_windup_wavelength_m = c_light / (f1_gps + f2_gps)
    else if (carrier_freq_hz > 0.0_rk) then
      gnss_if_windup_wavelength_m = c_light / carrier_freq_hz
    else
      gnss_if_windup_wavelength_m = 0.0_rk
    end if
  end function gnss_if_windup_wavelength_m

  pure logical function is_gnss_prn(s)
    character(len=3), intent(in) :: s
    logical :: sys_ok, d1_ok, d2_ok
    sys_ok = (s(1:1) == 'G' .or. s(1:1) == 'E' .or. s(1:1) == 'R' .or. &
              s(1:1) == 'C' .or. s(1:1) == 'J')
    d1_ok = (s(2:2) >= '0' .and. s(2:2) <= '9')
    d2_ok = (s(3:3) >= '0' .and. s(3:3) <= '9')
    is_gnss_prn = sys_ok .and. d1_ok .and. d2_ok
  end function is_gnss_prn

  pure function cross3(a, b) result(c)
    real(rk), intent(in) :: a(3), b(3)
    real(rk) :: c(3)
    c = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1)]
  end function cross3

end module apsis_gnss_antex
