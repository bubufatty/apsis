! Clean-room multi-panel Box-Wing macro-model for Solar Radiation Pressure (SRP)
! and attitude-dependent projected atmospheric drag area in Apsis.
!
! Physics:
! - Central-ray flat-panel SRP (absorbed + specular + Lambertian diffuse momentum
!   transfer) with optional one-axis Sun-tracking solar array panels.
! - Outward-normal upstream projected area for atmospheric drag:
!   A_proj = sum_i A_i * max(0, n_i · (v_rel / ||v_rel||)).
! - Analytic local-orbit (nadir-velocity) body-to-GCRS frame (+X transverse,
!   +Y opposite orbit normal, +Z nadir).
!
! Presets are strictly data-driven by explicit model_id (never by target name).
module apsis_box_wing
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use apsis_kinds, only: ik => i32, rk => r64
  implicit none
  private

  real(rk), parameter :: two_thirds = 2.0_rk / 3.0_rk
  real(rk), parameter :: norm_floor = 1.0e-12_rk
  real(rk), parameter :: pi_val = acos(-1.0_rk)
  real(rk), parameter :: sqrt_pi_val = sqrt(pi_val)
  real(rk), parameter :: k_boltzmann = 1.380649e-23_rk

  type, public :: box_wing_panel_t
    real(rk) :: normal_body(3) = 0.0_rk
    real(rk) :: area_m2 = 0.0_rk
    real(rk) :: absorptance = 0.0_rk
    real(rk) :: specular = 0.0_rk
    real(rk) :: diffuse = 0.0_rk
    logical :: is_solar_array = .false.
    real(rk) :: solar_axis_body(3) = [0.0_rk, 1.0_rk, 0.0_rk]
  end type box_wing_panel_t

  type, public :: box_wing_model_t
    type(box_wing_panel_t), allocatable :: panels(:)
    real(rk) :: mass_kg = 0.0_rk
    character(len=128) :: model_id = ''
    character(len=256) :: source = ''
    logical :: initialized = .false.
  end type box_wing_model_t

  public :: prepare_box_wing_model
  public :: build_box_wing_preset
  public :: local_orbit_body_to_gcrs
  public :: evaluate_box_wing_srp
  public :: evaluate_box_wing_projected_drag_area
  public :: evaluate_box_wing_sentman_drag

contains

  subroutine prepare_box_wing_model(panels, mass_kg, model_id, source, model, ok)
    type(box_wing_panel_t), intent(in) :: panels(:)
    real(rk), intent(in) :: mass_kg
    character(len=*), intent(in) :: model_id, source
    type(box_wing_model_t), intent(out) :: model
    logical, intent(out) :: ok
    integer(ik) :: i
    real(rk) :: nrm, opt_sum

    ok = .false.
    if (size(panels) == 0 .or. .not. ieee_is_finite(mass_kg) .or. mass_kg <= 0.0_rk) return
    do i = 1_ik, size(panels, kind=ik)
      nrm = norm2(panels(i)%normal_body)
      opt_sum = panels(i)%absorptance + panels(i)%specular + panels(i)%diffuse
      if (.not. all(ieee_is_finite(panels(i)%normal_body)) .or. abs(nrm - 1.0_rk) > 1.0e-9_rk) return
      if (.not. ieee_is_finite(panels(i)%area_m2) .or. panels(i)%area_m2 <= 0.0_rk) return
      if (panels(i)%absorptance < 0.0_rk .or. panels(i)%specular < 0.0_rk .or. &
          panels(i)%diffuse < 0.0_rk .or. opt_sum > 1.015_rk) return
    end do

    allocate(model%panels(size(panels)))
    model%panels = panels
    model%mass_kg = mass_kg
    model%model_id = trim(model_id)
    model%source = trim(source)
    model%initialized = .true.
    ok = .true.
  end subroutine prepare_box_wing_model

  subroutine build_box_wing_preset(model_id, mass_kg, model, ok)
    character(len=*), intent(in) :: model_id
    real(rk), intent(in) :: mass_kg
    type(box_wing_model_t), intent(out) :: model
    logical, intent(out) :: ok
    character(len=128) :: key
    type(box_wing_panel_t), allocatable :: panels(:)

    ok = .false.
    key = to_upper_str(trim(adjustl(model_id)))
    select case (trim(key))
    case ('HY2A-IDS-CNES-REV19-SIX-FACE-OPTICAL-LOCAL-ORBIT', &
          'HY2A-IDS-CNES-REV19-SIX-FACE-PROJECTED-AREA-CANNONBALL', &
          'HY2A-IDS-CNES-REV19-SIX-FACE')
      allocate(panels(6))
      panels(1) = make_panel([ 1.0_rk,  0.0_rk,  0.0_rk],  3.21_rk, 0.03_rk, 0.0_rk, 0.97_rk)
      panels(2) = make_panel([-1.0_rk,  0.0_rk,  0.0_rk],  3.52_rk, 0.03_rk, 0.0_rk, 0.97_rk)
      panels(3) = make_panel([ 0.0_rk,  1.0_rk,  0.0_rk], 15.79_rk, 0.55_rk, 0.0_rk, 0.45_rk)
      panels(4) = make_panel([ 0.0_rk, -1.0_rk,  0.0_rk], 15.80_rk, 0.36_rk, 0.0_rk, 0.64_rk)
      panels(5) = make_panel([ 0.0_rk,  0.0_rk,  1.0_rk],  6.43_rk, 0.04_rk, 0.0_rk, 0.96_rk)
      panels(6) = make_panel([ 0.0_rk,  0.0_rk, -1.0_rk],  6.40_rk, 0.04_rk, 0.0_rk, 0.96_rk)
      call prepare_box_wing_model(panels, mass_kg, trim(key), &
          'IDS/CNES DORISSatelliteModels.pdf Rev.19 HY-2A 6-face local-orbit table', model, ok)

    case ('SENTINEL-3A-MONTENBRUCK-2018-TABLE2-6PLUS2-VISIBLE', &
          'SENTINEL-3A-MONTENBRUCK-2018-OPTICS-ONE-AXIS-ARRAY-CANDIDATE-V1', &
          'SENTINEL-3A-ONE-AXIS-PROJECTED-AREA-CANNONBALL-CANDIDATE-V1', &
          'SENTINEL-3A-SENTMAN-6PLUS2-V1', &
          'SENTINEL-3A-MONTENBRUCK-2018-6PLUS2')
      allocate(panels(8))
      panels(1) = make_panel([ 1.0_rk,  0.0_rk,  0.0_rk],  2.84_rk, 0.85_rk, 0.07_rk, 0.07_rk)
      panels(2) = make_panel([-1.0_rk,  0.0_rk,  0.0_rk],  2.84_rk, 0.84_rk, 0.08_rk, 0.08_rk)
      panels(3) = make_panel([ 0.0_rk,  1.0_rk,  0.0_rk],  5.41_rk, 0.69_rk, 0.26_rk, 0.06_rk)
      panels(4) = make_panel([ 0.0_rk, -1.0_rk,  0.0_rk],  5.41_rk, 0.60_rk, 0.35_rk, 0.05_rk)
      panels(5) = make_panel([ 0.0_rk,  0.0_rk,  1.0_rk],  6.10_rk, 0.75_rk, 0.10_rk, 0.15_rk)
      panels(6) = make_panel([ 0.0_rk,  0.0_rk, -1.0_rk],  6.10_rk, 0.63_rk, 0.31_rk, 0.05_rk)
      ! Solar array front (+X_sa) and back (-X_sa), one-axis Sun-tracking around body +Y
      panels(7) = make_panel([ 1.0_rk,  0.0_rk,  0.0_rk], 10.50_rk, 0.82_rk, 0.18_rk, 0.00_rk, .true.)
      panels(8) = make_panel([-1.0_rk,  0.0_rk,  0.0_rk], 10.50_rk, 0.81_rk, 0.00_rk, 0.19_rk, .true.)
      call prepare_box_wing_model(panels, mass_kg, trim(key), &
          'Montenbruck, Hackel & Jaeggi (2018) DOI 10.1007/s00190-017-1090-2 Table 2 (6+2)', &
          model, ok)

    case default
      ok = .false.
    end select
  end subroutine build_box_wing_preset

  pure subroutine local_orbit_body_to_gcrs(r_gcrs, v_gcrs, r_body_to_gcrs, ok)
    !! IDS/CNES local-orbit (nadir-velocity) frame:
    !! +X = transverse (along-track), +Y = -orbit_normal, +Z = -radial (nadir).
    real(rk), intent(in) :: r_gcrs(3), v_gcrs(3)
    real(rk), intent(out) :: r_body_to_gcrs(3, 3)
    logical, intent(out) :: ok
    real(rk) :: radial(3), transverse(3), orbit_normal(3)
    real(rk) :: rn, tn, nn

    ok = .false.
    r_body_to_gcrs = 0.0_rk
    rn = norm2(r_gcrs)
    if (.not. ieee_is_finite(rn) .or. rn <= norm_floor) return
    radial = r_gcrs / rn

    transverse = v_gcrs - dot_product(v_gcrs, radial) * radial
    tn = norm2(transverse)
    if (.not. ieee_is_finite(tn) .or. tn <= norm_floor) return
    transverse = transverse / tn

    orbit_normal = cross3(radial, transverse)
    nn = norm2(orbit_normal)
    if (.not. ieee_is_finite(nn) .or. nn <= norm_floor) return
    orbit_normal = orbit_normal / nn

    r_body_to_gcrs(:, 1) = transverse
    r_body_to_gcrs(:, 2) = -orbit_normal
    r_body_to_gcrs(:, 3) = -radial
    ok = .true.
  end subroutine local_orbit_body_to_gcrs

  pure subroutine panel_normal_gcrs(panel, r_sat, r_sun, r_body_to_gcrs, n_gcrs, ok)
    type(box_wing_panel_t), intent(in) :: panel
    real(rk), intent(in) :: r_sat(3), r_sun(3), r_body_to_gcrs(3, 3)
    real(rk), intent(out) :: n_gcrs(3)
    logical, intent(out) :: ok
    real(rk) :: s_vec(3), s_hat(3), axis_gcrs(3), proj(3), d_sun, p_norm

    ok = .false.
    if (.not. panel%is_solar_array) then
      n_gcrs = matmul(r_body_to_gcrs, panel%normal_body)
      ok = .true.
      return
    end if

    ! One-axis Sun-tracking solar array rotating around panel%solar_axis_body.
    s_vec = r_sun - r_sat
    d_sun = norm2(s_vec)
    if (d_sun <= norm_floor) return
    s_hat = s_vec / d_sun
    axis_gcrs = matmul(r_body_to_gcrs, panel%solar_axis_body)
    proj = s_hat - dot_product(s_hat, axis_gcrs) * axis_gcrs
    p_norm = norm2(proj)
    if (p_norm <= norm_floor) then
      ! Degenerate Sun along rotation axis: fall back to body +X normal.
      n_gcrs = matmul(r_body_to_gcrs, panel%normal_body)
      ok = .true.
      return
    end if
    proj = proj / p_norm
    ! Sign of normal_body(1) distinguishes front (+1) vs back (-1) of the solar array.
    if (panel%normal_body(1) >= 0.0_rk) then
      n_gcrs = proj
    else
      n_gcrs = -proj
    end if
    ok = .true.
  end subroutine panel_normal_gcrs

  pure subroutine evaluate_box_wing_srp(model, r_sat, r_sun, r_body_to_gcrs, &
      visible_frac, au_m, p0_pa, acc_m_per_s2, ok)
    type(box_wing_model_t), intent(in) :: model
    real(rk), intent(in) :: r_sat(3), r_sun(3), r_body_to_gcrs(3, 3)
    real(rk), intent(in) :: visible_frac, au_m, p0_pa
    real(rk), intent(out) :: acc_m_per_s2(3)
    logical, intent(out) :: ok
    real(rk) :: s_vec(3), d_sun, s_hat(3), photon_dir(3), pressure
    real(rk) :: n_gcrs(3), cos_inc, scale, a_panel(3)
    integer(ik) :: i
    logical :: n_ok

    ok = .false.
    acc_m_per_s2 = 0.0_rk
    if (.not. model%initialized .or. model%mass_kg <= 0.0_rk) return
    if (visible_frac <= 0.0_rk) then
      ok = .true.
      return
    end if

    s_vec = r_sun - r_sat
    d_sun = norm2(s_vec)
    if (.not. ieee_is_finite(d_sun) .or. d_sun <= norm_floor) return
    s_hat = s_vec / d_sun
    photon_dir = -s_hat
    pressure = p0_pa * (au_m / d_sun) ** 2

    do i = 1_ik, size(model%panels, kind=ik)
      call panel_normal_gcrs(model%panels(i), r_sat, r_sun, r_body_to_gcrs, n_gcrs, n_ok)
      if (.not. n_ok) return
      cos_inc = max(0.0_rk, dot_product(n_gcrs, s_hat))
      if (cos_inc <= 0.0_rk) cycle
      scale = visible_frac * pressure * (model%panels(i)%area_m2 / model%mass_kg) * cos_inc
      a_panel = scale * ( &
          model%panels(i)%absorptance * photon_dir &
        - 2.0_rk * model%panels(i)%specular * cos_inc * n_gcrs &
        + model%panels(i)%diffuse * (photon_dir - two_thirds * n_gcrs) )
      acc_m_per_s2 = acc_m_per_s2 + a_panel
    end do
    ok = all(ieee_is_finite(acc_m_per_s2))
  end subroutine evaluate_box_wing_srp

  pure subroutine evaluate_box_wing_projected_drag_area(model, r_sat, v_sat, v_atm, &
      r_sun, r_body_to_gcrs, area_m2, ok)
    type(box_wing_model_t), intent(in) :: model
    real(rk), intent(in) :: r_sat(3), v_sat(3), v_atm(3), r_sun(3), r_body_to_gcrs(3, 3)
    real(rk), intent(out) :: area_m2
    logical, intent(out) :: ok
    real(rk) :: v_rel(3), v_rel_nrm, upstream(3), n_gcrs(3)
    integer(ik) :: i
    logical :: n_ok

    ok = .false.
    area_m2 = 0.0_rk
    if (.not. model%initialized) return
    v_rel = v_sat - v_atm
    v_rel_nrm = norm2(v_rel)
    if (.not. ieee_is_finite(v_rel_nrm) .or. v_rel_nrm <= norm_floor) return
    upstream = v_rel / v_rel_nrm

    do i = 1_ik, size(model%panels, kind=ik)
      call panel_normal_gcrs(model%panels(i), r_sat, r_sun, r_body_to_gcrs, n_gcrs, n_ok)
      if (.not. n_ok) return
      area_m2 = area_m2 + model%panels(i)%area_m2 * max(0.0_rk, dot_product(n_gcrs, upstream))
    end do
    ok = ieee_is_finite(area_m2) .and. area_m2 > 0.0_rk
  end subroutine evaluate_box_wing_projected_drag_area

  pure subroutine evaluate_box_wing_sentman_drag(model, r_sat, v_sat, v_atm, &
      r_sun, r_body_to_gcrs, rho_kg_m3, t_inf_k, mean_mol_mass_kg, alpha_t, &
      t_wall_k, acc_m_per_s2, ok)
    !! Sentman (1961) free-molecular flat-plate gas-surface interaction (GSI)
    !! with diffuse thermal re-emission across all box-wing panels.
    type(box_wing_model_t), intent(in) :: model
    real(rk), intent(in) :: r_sat(3), v_sat(3), v_atm(3), r_sun(3), r_body_to_gcrs(3, 3)
    real(rk), intent(in) :: rho_kg_m3, t_inf_k, mean_mol_mass_kg, alpha_t, t_wall_k
    real(rk), intent(out) :: acc_m_per_s2(3)
    logical, intent(out) :: ok
    real(rk) :: v_rel(3), v_mag, u_rel(3), n_gcrs(3), q_dyn
    real(rk) :: t_env, m_mol, v_th, s, t_kin, t_r, reemit_ratio
    real(rk) :: gamma, x, exp_x2, q_x, p_x, f_panel(3)
    integer(ik) :: i
    logical :: n_ok

    ok = .false.
    acc_m_per_s2 = 0.0_rk
    if (.not. model%initialized .or. rho_kg_m3 < 0.0_rk) return
    v_rel = v_sat - v_atm
    v_mag = norm2(v_rel)
    if (.not. ieee_is_finite(v_mag) .or. v_mag <= norm_floor) return
    if (rho_kg_m3 == 0.0_rk) then
      ok = .true.
      return
    end if

    u_rel = v_rel / v_mag
    q_dyn = 0.5_rk * rho_kg_m3 * v_mag * v_mag
    t_env = max(t_inf_k, 100.0_rk)
    m_mol = max(mean_mol_mass_kg, 1.0e-27_rk)
    v_th = sqrt(2.0_rk * k_boltzmann * t_env / m_mol)
    s = max(v_mag / max(v_th, 1.0_rk), 1.0e-3_rk)
    t_kin = (m_mol * v_mag * v_mag) / (3.0_rk * k_boltzmann)
    t_r = max((1.0_rk - alpha_t) * t_kin + alpha_t * t_wall_k, 1.0_rk)
    reemit_ratio = sqrt(t_r / t_env) / s

    do i = 1_ik, size(model%panels, kind=ik)
      call panel_normal_gcrs(model%panels(i), r_sat, r_sun, r_body_to_gcrs, n_gcrs, n_ok)
      if (.not. n_ok) return
      gamma = dot_product(n_gcrs, u_rel)
      x = s * gamma
      if (x < -6.0_rk) then
        q_x = 0.0_rk
        exp_x2 = 0.0_rk
      else
        q_x = 1.0_rk + erf(x)
        exp_x2 = exp(-x * x)
      end if
      p_x = exp_x2 / sqrt_pi_val + x * q_x
      f_panel = -((0.5_rk / (s * s)) * q_x + 0.5_rk * sqrt_pi_val * (p_x / s) * reemit_ratio) * n_gcrs &
          - (p_x / s) * u_rel
      acc_m_per_s2 = acc_m_per_s2 + (q_dyn * model%panels(i)%area_m2 / model%mass_kg) * f_panel
    end do
    ok = all(ieee_is_finite(acc_m_per_s2))
  end subroutine evaluate_box_wing_sentman_drag

  pure type(box_wing_panel_t) function make_panel(normal, area, alpha, spec, diff, is_sa)
    real(rk), intent(in) :: normal(3), area, alpha, spec, diff
    logical, intent(in), optional :: is_sa
    make_panel%normal_body = normal
    make_panel%area_m2 = area
    make_panel%absorptance = alpha
    make_panel%specular = spec
    make_panel%diffuse = diff
    if (present(is_sa)) make_panel%is_solar_array = is_sa
  end function make_panel

  pure function cross3(a, b) result(c)
    real(rk), intent(in) :: a(3), b(3)
    real(rk) :: c(3)
    c = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1)]
  end function cross3

  pure function to_upper_str(s) result(u)
    character(len=*), intent(in) :: s
    character(len=len(s)) :: u
    integer :: i, ic
    u = s
    do i = 1, len(s)
      ic = iachar(s(i:i))
      if (ic >= iachar('a') .and. ic <= iachar('z')) u(i:i) = achar(ic - 32)
    end do
  end function to_upper_str

end module apsis_box_wing
