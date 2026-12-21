program test_apsis_attitude
  use apsis_kinds, only: ik => i32, rk => r64
  use apsis_attitude, only: attitude_table_t, evaluate_attitude_table, load_attitude_table, &
      quat_to_rotmat, slerp_quat
  use apsis_time_types, only: epoch_t, make_epoch, time_scale_tt
  implicit none

  real(rk), parameter :: pi = 3.14159265358979323846_rk
  real(rk) :: q1(4), q2(4), qm(4), r(3, 3), eye(3, 3), gram(3, 3), expected_x(3)
  type(attitude_table_t) :: tbl
  type(epoch_t) :: ep_mid, ep_oob
  character(len=256) :: err_msg
  integer :: u
  logical :: ok

  eye = reshape([1.0_rk, 0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk], [3, 3])

  ! 1. Shortest-arc SLERP midpoint between 0 deg and 90 deg about +Z (with sign flip on q2)
  q1 = [1.0_rk, 0.0_rk, 0.0_rk, 0.0_rk]
  q2 = -[cos(pi / 4.0_rk), 0.0_rk, 0.0_rk, sin(pi / 4.0_rk)]  ! antipodal representation of +90 deg
  qm = slerp_quat(q1, q2, 0.5_rk)
  r = quat_to_rotmat(qm)
  gram = matmul(transpose(r), r) - eye
  if (maxval(abs(gram)) > 1.0e-14_rk) stop 'FAIL: SLERP rotation matrix not orthogonal'
  expected_x = [cos(pi / 4.0_rk), sin(pi / 4.0_rk), 0.0_rk]
  if (norm2(r(:, 1) - expected_x) > 1.0e-14_rk) stop 'FAIL: SLERP 45-deg midpoint mismatch'

  ! 2. Table load, midpoint evaluation, and strict out-of-bounds rejection
  open(newunit=u, file='test_att_tmp.txt', status='replace', action='write')
  write(u, '(A)') '# epoch_scale=GPS quaternion_order=scalar_first'
  write(u, '(A,4(1X,ES24.16))') '2024 12 05 00 30 00.000000', q1
  write(u, '(A,4(1X,ES24.16))') '2024 12 05 00 31 00.000000', q2
  close(u)

  call load_attitude_table('test_att_tmp.txt', tbl, ok, err_msg)
  if (.not. ok) stop 'FAIL: load_attitude_table failed'

  ! Midpoint: 2024-12-05 00:30:30 GPS -> TT = jd0 + 30s
  ep_mid = make_epoch(tbl%jd0_p1, tbl%jd0_p2 + 30.0_rk / 86400.0_rk, time_scale_tt)
  call evaluate_attitude_table(tbl, ep_mid, r, ok)
  if (.not. ok) stop 'FAIL: evaluate_attitude_table midpoint failed'
  if (norm2(r(:, 1) - expected_x) > 1.0e-14_rk) stop 'FAIL: table SLERP midpoint mismatch'

  ! Out-of-bounds (+120s > 60s): must reject cleanly
  ep_oob = make_epoch(tbl%jd0_p1, tbl%jd0_p2 + 120.0_rk / 86400.0_rk, time_scale_tt)
  call evaluate_attitude_table(tbl, ep_oob, r, ok)
  if (ok) stop 'FAIL: out-of-bounds attitude query must be rejected'

  open(newunit=u, file='test_att_tmp.txt', status='old')
  close(u, status='delete')

  write(*, '(A)') 'PASS: test_apsis_attitude (SLERP, antipodal sign, table load, bounds gate)'
end program test_apsis_attitude
