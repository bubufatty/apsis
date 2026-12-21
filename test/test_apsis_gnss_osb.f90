program test_apsis_gnss_osb
  use apsis_kinds, only: ik => i32, rk => r64
  use apsis_gnss_osb, only: form_melbourne_wubbena_cyc, gnss_osb_catalog_t, &
      load_gnss_osb_file, lookup_gnss_osb_m
  implicit none

  real(rk), parameter :: c_light = 299792458.0_rk
  real(rk), parameter :: f1 = 1575.42e6_rk, f2 = 1227.60e6_rk
  type(gnss_osb_catalog_t) :: cat
  real(rk) :: b_m, mw, lam1, lam2, lam_wl, c1, c2, l1, l2
  character(len=256) :: err_msg
  integer :: u
  logical :: ok, found

  ! 1. Bias-SINEX 1.00 satellite OSB loading and lookup
  open(newunit=u, file='test_osb_tmp.bia', status='replace', action='write')
  write(u, '(A)') '+BIAS/SOLUTION'
  write(u, '(A)') ' OSB  G061 G02           C1W       2024:340:00000 2024:341:00000 ns                -10.0000      0.0000'
  write(u, '(A)') ' OSB  G061 G02           L1W       2024:340:00000 2024:341:00000 ns                  1.0000      0.0000'
  write(u, '(A)') '-BIAS/SOLUTION'
  close(u)

  call load_gnss_osb_file('test_osb_tmp.bia', cat, ok, err_msg)
  if (.not. ok) stop 'FAIL: load_gnss_osb_file failed'
  call lookup_gnss_osb_m(cat, 'G02', 'C1W', 2460649.8_rk, b_m, found)
  if (.not. found .or. abs(b_m + 10.0e-9_rk * c_light) > 1.0e-6_rk) stop 'FAIL: OSB C1W lookup'
  call lookup_gnss_osb_m(cat, 'G02', 'L1W', 2460649.8_rk, b_m, found)
  if (.not. found .or. abs(b_m - 1.0e-9_rk * c_light) > 1.0e-6_rk) stop 'FAIL: OSB L1W lookup'
  open(newunit=u, file='test_osb_tmp.bia', status='old')
  close(u, status='delete')

  ! 2. Melbourne-Wuebbena identity: rho + N1*lam1, rho + N2*lam2 -> Nw = N1 - N2
  lam1 = c_light / f1
  lam2 = c_light / f2
  lam_wl = c_light / (f1 - f2)
  c1 = 2.1e7_rk + 5.0_rk  ! common range + iono delay (cancels in MW)
  c2 = 2.1e7_rk + 5.0_rk * (f1 / f2) ** 2
  l1 = 2.1e7_rk - 5.0_rk + 123.0_rk * lam1
  l2 = 2.1e7_rk - 5.0_rk * (f1 / f2) ** 2 + 106.0_rk * lam2
  mw = form_melbourne_wubbena_cyc(l1, l2, c1, c2, f1, f2)
  if (abs(mw - 17.0_rk) > 1.0e-7_rk) stop 'FAIL: Melbourne-Wuebbena Nw /= 17'

  write(*, '(A)') 'PASS: test_apsis_gnss_osb (Bias-SINEX OSB, Melbourne-Wuebbena Nw)'
end program test_apsis_gnss_osb
