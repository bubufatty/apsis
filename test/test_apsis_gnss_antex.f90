program test_apsis_gnss_antex
  use apsis_kinds, only: ik => i32, rk => r64
  use apsis_gnss_antex, only: evaluate_phase_windup_cycles, find_gnss_sv_entry, &
      gnss_antex_catalog_t, gnss_if_windup_wavelength_m, gnss_rx_antenna_t, gnss_rx_pco_if_m, &
      gnss_rx_pcv_if_m, gnss_sv_pcv_if_m, gnss_sv_yaw_attitude_gcrs, &
      load_gnss_antex_satellites, load_gnss_rx_antenna, lookup_gnss_sv_pco
  implicit none

  real(rk), parameter :: pi = 3.14159265358979323846_rk
  type(gnss_antex_catalog_t) :: cat
  type(gnss_rx_antenna_t) :: rx
  real(rk) :: pco(3), tx_x(3), tx_y(3), tx_z(3), wu1, wu2, lam_nl, a1, pcv
  character(len=256) :: err_msg
  integer :: u
  logical :: ok, found

  ! 1. Minimal synthetic ANTEX satellite block (G01, L1/L2 PCO in mm)
  open(newunit=u, file='test_antex_tmp.atx', status='replace', action='write')
  write(u, '(A)') '                                                            START OF ANTENNA    '
  write(u, '(A)') 'BLOCK IIIA          G01                 G074      2018-109A TYPE / SERIAL NO    '
  write(u, '(A)') '  2018    12    23     0     0    0.0000000                 VALID FROM          '
  write(u, '(A)') '     0.0                                                    DAZI                '
  write(u, '(A)') '     0.0   2.0   1.0                                        ZEN1 / ZEN2 / DZEN  '
  write(u, '(A)') '   G01                                                      START OF FREQUENCY  '
  write(u, '(A)') '     100.00     200.00   1000.00                            NORTH / EAST / UP   '
  write(u, '(A)') '   NOAZI    1.00    2.00    3.00'
  write(u, '(A)') '   G01                                                      END OF FREQUENCY    '
  write(u, '(A)') '   G02                                                      START OF FREQUENCY  '
  write(u, '(A)') '     100.00     200.00   1000.00                            NORTH / EAST / UP   '
  write(u, '(A)') '   NOAZI    0.00    0.00    0.00'
  write(u, '(A)') '   G02                                                      END OF FREQUENCY    '
  write(u, '(A)') '                                                            END OF ANTENNA      '
  write(u, '(A)') '                                                            START OF ANTENNA    '
  write(u, '(A)') 'TESTRX-1A       NONE                                        TYPE / SERIAL NO    '
  write(u, '(A)') '     0.0   2.0   1.0                                        ZEN1 / ZEN2 / DZEN  '
  write(u, '(A)') '   G01                                                      START OF FREQUENCY  '
  write(u, '(A)') '       0.00       0.00     80.00                            NORTH / EAST / UP   '
  write(u, '(A)') '   NOAZI    0.00    4.00    8.00'
  write(u, '(A)') '   G01                                                      END OF FREQUENCY    '
  write(u, '(A)') '   G02                                                      START OF FREQUENCY  '
  write(u, '(A)') '       0.00       0.00     80.00                            NORTH / EAST / UP   '
  write(u, '(A)') '   NOAZI    0.00    4.00    8.00'
  write(u, '(A)') '   G02                                                      END OF FREQUENCY    '
  write(u, '(A)') '                                                            END OF ANTENNA      '
  close(u)

  call load_gnss_antex_satellites('test_antex_tmp.atx', cat, ok, err_msg)
  if (.not. ok) stop 'FAIL: load_gnss_antex_satellites failed'
  call lookup_gnss_sv_pco(cat, 'G01', 2460649.5_rk, .true., pco, found)
  if (.not. found .or. norm2(pco - [0.1_rk, 0.2_rk, 1.0_rk]) > 1.0e-12_rk) then
    stop 'FAIL: ANTEX PCO lookup mismatch'
  end if
  ! Satellite PCV: G01 = 1.5 mm at 0.5 deg, G02 = 0 -> IF = a1 * 1.5 mm
  a1 = (1575.42e6_rk**2) / (1575.42e6_rk**2 - 1227.60e6_rk**2)
  if (find_gnss_sv_entry(cat, 'G01', 2460649.5_rk) /= 1_ik) stop 'FAIL: find_gnss_sv_entry'
  pcv = gnss_sv_pcv_if_m(cat, 1_ik, 0.5_rk * pi / 180.0_rk, .true.)
  if (abs(pcv - a1 * 1.5e-3_rk) > 1.0e-12_rk) stop 'FAIL: satellite IF PCV interpolation'
  pcv = gnss_sv_pcv_if_m(cat, 1_ik, 10.0_rk * pi / 180.0_rk, .false.)
  if (abs(pcv - 3.0e-3_rk) > 1.0e-12_rk) stop 'FAIL: satellite PCV must clamp at table edge'

  ! Receiver antenna: matched by first token of the type field
  call load_gnss_rx_antenna('test_antex_tmp.atx', 'TESTRX-1A', rx, ok, err_msg)
  if (.not. ok) stop 'FAIL: load_gnss_rx_antenna failed'
  pco = gnss_rx_pco_if_m(rx, .true.)
  if (abs(pco(3) - 0.08_rk) > 1.0e-12_rk) stop 'FAIL: receiver PCO mismatch'
  pcv = gnss_rx_pcv_if_m(rx, 1.5_rk * pi / 180.0_rk, .true.)
  if (abs(pcv - 6.0e-3_rk) > 1.0e-12_rk) stop 'FAIL: receiver zenith PCV interpolation'
  open(newunit=u, file='test_antex_tmp.atx', status='old')
  close(u, status='delete')

  ! 2. Nominal GPS yaw-steering attitude basis
  call gnss_sv_yaw_attitude_gcrs([2.656e7_rk, 0.0_rk, 0.0_rk], [0.0_rk, 1.496e11_rk, 0.0_rk], &
      tx_x, tx_y, tx_z, ok)
  if (.not. ok) stop 'FAIL: gnss_sv_yaw_attitude_gcrs failed'
  if (abs(tx_z(1) + 1.0_rk) > 1.0e-12_rk) stop 'FAIL: GPS +Z must point nadir (-r_sv)'
  if (abs(dot_product(tx_x, tx_y)) > 1.0e-12_rk .or. abs(dot_product(tx_x, tx_z)) > 1.0e-12_rk) then
    stop 'FAIL: GPS yaw basis not orthogonal'
  end if

  ! 3. Wu et al. (1993) carrier-phase wind-up: 90-deg receiver rotation about +Z -> 0.25 cycle shift
  ! Transmitter at +Z facing -Z: tx_x=[1,0,0], tx_y=[0,-1,0] (tx_x x tx_y = -Z)
  ! Receiver at origin facing +Z: rx_x=[1,0,0], rx_y=[0,1,0] (rx_x x rx_y = +Z)
  call evaluate_phase_windup_cycles([0.0_rk, 0.0_rk, -1.0_rk], &
      [1.0_rk, 0.0_rk, 0.0_rk], [0.0_rk, -1.0_rk, 0.0_rk], &
      [1.0_rk, 0.0_rk, 0.0_rk], [0.0_rk,  1.0_rk, 0.0_rk], .false., 0.0_rk, wu1)
  call evaluate_phase_windup_cycles([0.0_rk, 0.0_rk, -1.0_rk], &
      [1.0_rk, 0.0_rk, 0.0_rk], [0.0_rk, -1.0_rk, 0.0_rk], &
      [0.0_rk, 1.0_rk, 0.0_rk], [-1.0_rk, 0.0_rk, 0.0_rk], .true., wu1, wu2)
  if (abs(abs(wu2 - wu1) - 0.25_rk) > 1.0e-12_rk) stop 'FAIL: wind-up 90-deg shift /= 0.25 cycle'

  ! 4. Narrow-lane IF wavelength c/(f1+f2) ~= 0.10695 m
  lam_nl = gnss_if_windup_wavelength_m(.true., 1575.42e6_rk)
  if (abs(lam_nl - 299792458.0_rk / (1575.42e6_rk + 1227.60e6_rk)) > 1.0e-12_rk) then
    stop 'FAIL: IF narrow-lane wavelength mismatch'
  end if

  write(*, '(A)') 'PASS: test_apsis_gnss_antex (ANTEX PCO, GPS yaw frame, Wu 1993 wind-up)'
end program test_apsis_gnss_antex
