program test_apsis_box_wing
  use apsis_kinds, only: ik => i32, rk => r64
  use apsis_box_wing, only: box_wing_model_t, box_wing_panel_t, build_box_wing_preset, &
      evaluate_box_wing_projected_drag_area, evaluate_box_wing_sentman_drag, &
      evaluate_box_wing_srp, local_orbit_body_to_gcrs, prepare_box_wing_model
  implicit none

  real(rk), parameter :: au_m = 1.495978707e11_rk
  real(rk), parameter :: p0_pa = 4.5605e-6_rk
  type(box_wing_panel_t) :: one_panel(1)
  type(box_wing_model_t) :: model, hy2a, s3a
  real(rk) :: r_sat(3), v_sat(3), v_atm(3), r_sun(3), r_b2g(3, 3), eye(3, 3), gram(3, 3)
  real(rk) :: acc(3), expected_mag, area_m2, det, cd_eff
  logical :: ok

  eye = reshape([1.0_rk, 0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk], [3, 3])

  ! 1. Exact analytical single-panel normal-incidence SRP
  one_panel(1)%normal_body = [1.0_rk, 0.0_rk, 0.0_rk]
  one_panel(1)%area_m2 = 10.0_rk
  one_panel(1)%absorptance = 0.2_rk
  one_panel(1)%specular = 0.5_rk
  one_panel(1)%diffuse = 0.3_rk
  call prepare_box_wing_model(one_panel, 1000.0_rk, 'TEST-ONE-PANEL', 'unit-test', model, ok)
  if (.not. ok) stop 'FAIL: prepare_box_wing_model failed'

  r_sat = [0.0_rk, 0.0_rk, 0.0_rk]
  r_sun = [au_m, 0.0_rk, 0.0_rk]
  call evaluate_box_wing_srp(model, r_sat, r_sun, eye, 1.0_rk, au_m, p0_pa, acc, ok)
  if (.not. ok) stop 'FAIL: single-panel SRP evaluation failed'
  expected_mag = p0_pa * (10.0_rk / 1000.0_rk) * (0.2_rk + 2.0_rk * 0.5_rk + (5.0_rk / 3.0_rk) * 0.3_rk)
  if (abs(acc(1) + expected_mag) > 1.0e-18_rk .or. abs(acc(2)) > 1.0e-18_rk .or. &
      abs(acc(3)) > 1.0e-18_rk) then
    stop 'FAIL: single-panel normal-incidence SRP mismatch'
  end if

  ! 2. Eclipse (visible_frac = 0) gives exact zero
  call evaluate_box_wing_srp(model, r_sat, r_sun, eye, 0.0_rk, au_m, p0_pa, acc, ok)
  if (.not. ok .or. norm2(acc) /= 0.0_rk) stop 'FAIL: eclipse SRP non-zero'

  ! 3. Local-orbit frame orthogonality and handedness
  r_sat = [7.349e6_rk, 0.0_rk, 0.0_rk]
  v_sat = [0.0_rk, 7400.0_rk, 1200.0_rk]
  call local_orbit_body_to_gcrs(r_sat, v_sat, r_b2g, ok)
  if (.not. ok) stop 'FAIL: local_orbit_body_to_gcrs failed'
  gram = matmul(transpose(r_b2g), r_b2g) - eye
  if (maxval(abs(gram)) > 1.0e-14_rk) stop 'FAIL: local_orbit_body_to_gcrs not orthogonal'
  det = r_b2g(1,1)*(r_b2g(2,2)*r_b2g(3,3) - r_b2g(2,3)*r_b2g(3,2)) &
      - r_b2g(1,2)*(r_b2g(2,1)*r_b2g(3,3) - r_b2g(2,3)*r_b2g(3,1)) &
      + r_b2g(1,3)*(r_b2g(2,1)*r_b2g(3,2) - r_b2g(2,2)*r_b2g(3,1))
  if (abs(det - 1.0_rk) > 1.0e-14_rk) stop 'FAIL: local_orbit_body_to_gcrs det /= +1'
  if (abs(r_b2g(1, 3) + 1.0_rk) > 1.0e-14_rk) stop 'FAIL: +Z must be nadir (-r_hat)'

  ! 4. HY-2A Rev.19 preset projected drag area checks
  call build_box_wing_preset('HY2A-IDS-CNES-REV19-SIX-FACE-OPTICAL-LOCAL-ORBIT', 1550.0_rk, hy2a, ok)
  if (.not. ok) stop 'FAIL: HY-2A preset build failed'
  v_atm = 0.0_rk
  call evaluate_box_wing_projected_drag_area(hy2a, r_sat, v_sat, v_atm, r_sun, r_b2g, area_m2, ok)
  if (.not. ok .or. abs(area_m2 - 3.21_rk) > 1.0e-12_rk) then
    stop 'FAIL: HY-2A +X projected drag area should be 3.21 m^2'
  end if
  ! 45 deg between +X and +Y in body frame
  call evaluate_box_wing_projected_drag_area(hy2a, [0.0_rk, 0.0_rk, 0.0_rk], &
      [1.0_rk, 1.0_rk, 0.0_rk], [0.0_rk, 0.0_rk, 0.0_rk], r_sun, eye, area_m2, ok)
  if (.not. ok .or. abs(area_m2 - (3.21_rk + 15.79_rk) / sqrt(2.0_rk)) > 1.0e-12_rk) then
    stop 'FAIL: HY-2A 45-deg projected drag area mismatch'
  end if

  ! 5. Sentinel-3A 6+2 preset Sun-tracking solar array check
  call build_box_wing_preset('SENTINEL-3A-MONTENBRUCK-2018-TABLE2-6PLUS2-VISIBLE', 1150.0_rk, s3a, ok)
  if (.not. ok) stop 'FAIL: Sentinel-3A preset build failed'
  ! Sun along +Z (perpendicular to body +Y rotation axis): solar array normal tracks to +Z
  call evaluate_box_wing_projected_drag_area(s3a, [0.0_rk, 0.0_rk, 0.0_rk], &
      [0.0_rk, 0.0_rk, 7500.0_rk], [0.0_rk, 0.0_rk, 0.0_rk], [0.0_rk, 0.0_rk, au_m], eye, area_m2, ok)
  ! +Z bus face (6.10 m^2) + Sun-tracking solar array front facing +Z (10.50 m^2) = 16.60 m^2
  if (.not. ok .or. abs(area_m2 - 16.60_rk) > 1.0e-12_rk) then
    stop 'FAIL: Sentinel-3A Sun-tracking projected drag area mismatch'
  end if

  ! 6. Sentman (1961) flat-plate free-molecular drag + diffuse thermal re-emission
  call evaluate_box_wing_sentman_drag(model, [0.0_rk, 0.0_rk, 0.0_rk], &
      [7500.0_rk, 0.0_rk, 0.0_rk], [0.0_rk, 0.0_rk, 0.0_rk], [au_m, 0.0_rk, 0.0_rk], eye, &
      1.0e-14_rk, 800.0_rk, 16.0_rk * 1.6605390666e-27_rk, 0.90_rk, 300.0_rk, acc, ok)
  if (.not. ok) stop 'FAIL: Sentman flat-plate drag evaluation failed'
  cd_eff = -acc(1) / (0.5_rk * 1.0e-14_rk * 7500.0_rk**2 * (10.0_rk / 1000.0_rk))
  if (cd_eff < 2.1_rk .or. cd_eff > 2.7_rk .or. abs(acc(2)) > 1.0e-22_rk .or. abs(acc(3)) > 1.0e-22_rk) then
    stop 'FAIL: Sentman normal-incidence flat-plate Cd out of physical range'
  end if
  ! Oblique incidence (45 deg): must produce non-zero normal lift/re-emission perpendicular to flow
  call evaluate_box_wing_sentman_drag(model, [0.0_rk, 0.0_rk, 0.0_rk], &
      [7500.0_rk / sqrt(2.0_rk), 7500.0_rk / sqrt(2.0_rk), 0.0_rk], [0.0_rk, 0.0_rk, 0.0_rk], &
      [au_m, 0.0_rk, 0.0_rk], eye, 1.0e-14_rk, 800.0_rk, 16.0_rk * 1.6605390666e-27_rk, &
      0.90_rk, 300.0_rk, acc, ok)
  if (.not. ok .or. abs(acc(1) - acc(2)) < 1.0e-13_rk) then
    stop 'FAIL: Sentman oblique-incidence normal force missing'
  end if

  write(*, '(A)') 'PASS: test_apsis_box_wing (SRP, local-orbit, HY-2A, Sentinel-3A, Sentman GSI)'
end program test_apsis_box_wing
