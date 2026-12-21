module apsis_solar_occultation
  !! Finite-disk solar visibility for spherical Earth and Moon occultors.
  use apsis_kinds, only: i32, r64
  use apsis_status, only: operation_status_t, status_invalid_argument, status_ok, &
      status_outside_validity
  implicit none
  private

  integer(i32), parameter, public :: solar_visibility_clear = 0_i32
  integer(i32), parameter, public :: solar_visibility_partial = 1_i32
  integer(i32), parameter, public :: solar_visibility_total = 2_i32
  integer(i32), parameter, public :: solar_visibility_annular = 3_i32
  integer(i32), parameter, public :: solar_visibility_combined = 4_i32

  integer, parameter :: maximum_occultors = 2
  integer, parameter :: maximum_intervals = 2 * maximum_occultors
  integer, parameter :: maximum_breaks = 12
  real(r64), parameter :: pi = acos(-1.0_r64)
  real(r64), parameter :: two_pi = 2.0_r64 * pi
  real(r64), parameter :: geometry_tolerance = 64.0_r64 * epsilon(1.0_r64)

  real(r64), parameter :: gl_x(16) = [ &
      0.048307665687738316234812570440502_r64, 0.144471961582796493485186373598811_r64, &
      0.239287362252137074544603209165502_r64, 0.331868602282127649779916805730188_r64, &
      0.421351276130635345364119436172427_r64, 0.506899908932229390023747474377822_r64, &
      0.587715757240762329040745476401826_r64, 0.663044266930215200975115168663238_r64, &
      0.732182118740289680387426665091267_r64, 0.794483795967942406963097298970428_r64, &
      0.849367613732569970133693004967742_r64, 0.896321155766052123965307243719213_r64, &
      0.934906075937739689170919134835409_r64, 0.964762255587506430773811928118274_r64, &
      0.985611511545268335400175044630901_r64, 0.997263861849481563544981128665040_r64]
  real(r64), parameter :: gl_w(16) = [ &
      0.096540088514727800566764830063576_r64, 0.095638720079274859419082002204132_r64, &
      0.093844399080804565639180237668117_r64, 0.091173878695763884712868577111637_r64, &
      0.087652093004403811142771462751802_r64, 0.083311924226946755222199074604348_r64, &
      0.078193895787070306471740918828307_r64, 0.072345794108848506225399356478487_r64, &
      0.065822222776361846837650063706939_r64, 0.058684093478535547145283637300171_r64, &
      0.050998059262376176196163244689522_r64, 0.042835898022226680656878646606126_r64, &
      0.034273862913021433102687732252372_r64, 0.025392065309262059455752589789224_r64, &
      0.016274394730905670605170562206387_r64, 0.007018610009470096600407063738853_r64]

  type, public :: solar_visibility_result_t
    real(r64) :: visible_fraction = 0.0_r64
    real(r64) :: blocked_fraction = 0.0_r64
    real(r64) :: solar_solid_angle_sr = 0.0_r64
    real(r64) :: blocked_solid_angle_sr = 0.0_r64
    real(r64) :: sun_angular_radius_rad = 0.0_r64
    real(r64) :: occulter_angular_radius_rad(maximum_occultors) = 0.0_r64
    real(r64) :: center_separation_rad(maximum_occultors) = 0.0_r64
    integer(i32) :: active_occulter_count = 0_i32
    integer(i32) :: regime = solar_visibility_clear
    type(operation_status_t) :: status
    logical :: has_value = .false.
  end type solar_visibility_result_t

  public :: evaluate_solar_visibility

contains

  function evaluate_solar_visibility(spacecraft_position_m, sun_position_m, &
      sun_radius_m, occulter_positions_m, occulter_radii_m) result(result)
    real(r64), intent(in) :: spacecraft_position_m(3), sun_position_m(3), sun_radius_m
    real(r64), intent(in) :: occulter_positions_m(:, :), occulter_radii_m(:)
    type(solar_visibility_result_t) :: result
    logical :: valid

    if (size(occulter_positions_m, 1) /= 3 .or. &
        size(occulter_positions_m, 2) /= size(occulter_radii_m) .or. &
        size(occulter_radii_m) > maximum_occultors .or. &
        sun_radius_m <= 0.0_r64 .or. any(occulter_radii_m <= 0.0_r64)) then
      result%status%code = status_invalid_argument
      result%status%message = "invalid solar-occultation dimensions or body radii"
      return
    end if

    call evaluate_visibility_kernel(spacecraft_position_m, sun_position_m, &
        sun_radius_m, occulter_positions_m, occulter_radii_m, &
        result%visible_fraction, result%blocked_fraction, &
        result%solar_solid_angle_sr, result%blocked_solid_angle_sr, &
        result%sun_angular_radius_rad, result%occulter_angular_radius_rad, &
        result%center_separation_rad, result%active_occulter_count, result%regime, valid)
    if (.not. valid) then
      result%status%code = status_outside_validity
      result%status%message = "observer inside Sun or occulter"
      return
    end if
    result%status%code = status_ok
    result%status%message = "ok"
    result%has_value = .true.
  end function evaluate_solar_visibility

  pure subroutine evaluate_visibility_kernel(spacecraft_position_m, &
      sun_position_m, sun_radius_m, occulter_positions_m, occulter_radii_m, &
      visible_fraction, blocked_fraction, solar_solid_angle_sr, &
      blocked_solid_angle_sr, sun_angular_radius_rad, &
      occulter_angular_radius_rad, center_separation_rad, &
      active_occulter_count, regime, valid)
    real(r64), intent(in) :: spacecraft_position_m(3), sun_position_m(3), sun_radius_m
    real(r64), intent(in) :: occulter_positions_m(:, :), occulter_radii_m(:)
    real(r64), intent(out) :: visible_fraction, blocked_fraction, solar_solid_angle_sr
    real(r64), intent(out) :: blocked_solid_angle_sr, sun_angular_radius_rad
    real(r64), intent(out) :: occulter_angular_radius_rad(maximum_occultors)
    real(r64), intent(out) :: center_separation_rad(maximum_occultors)
    integer(i32), intent(out) :: active_occulter_count, regime
    logical, intent(out) :: valid
    real(r64) :: sun_vector(3), sun_unit(3), sun_distance, occ_vec(3), occ_dist
    real(r64) :: active_unit(3, maximum_occultors), active_beta(maximum_occultors)
    real(r64) :: active_gamma(maximum_occultors), active_phi(maximum_occultors)
    real(r64) :: e1(3), e2(3), ref(3), breaks(maximum_breaks)
    integer :: break_count, active_count, i

    visible_fraction = 0.0_r64; blocked_fraction = 0.0_r64
    solar_solid_angle_sr = 0.0_r64; blocked_solid_angle_sr = 0.0_r64
    sun_angular_radius_rad = 0.0_r64
    occulter_angular_radius_rad = 0.0_r64; center_separation_rad = 0.0_r64
    active_occulter_count = 0_i32; regime = solar_visibility_clear; valid = .false.

    sun_vector = sun_position_m - spacecraft_position_m
    sun_distance = norm2(sun_vector)
    if (sun_distance <= sun_radius_m) return
    sun_unit = sun_vector / sun_distance
    sun_angular_radius_rad = asin(min(1.0_r64, max(-1.0_r64, sun_radius_m / sun_distance)))
    solar_solid_angle_sr = 4.0_r64 * pi * sin(0.5_r64 * sun_angular_radius_rad)**2

    ref = [1.0_r64, 0.0_r64, 0.0_r64]
    if (abs(sun_unit(1)) > 0.9_r64) ref = [0.0_r64, 1.0_r64, 0.0_r64]
    e1 = ref - dot_product(ref, sun_unit) * sun_unit
    e1 = e1 / norm2(e1)
    e2 = cross_product(sun_unit, e1)

    active_count = 0
    do i = 1, size(occulter_radii_m)
      occ_vec = occulter_positions_m(:, i) - spacecraft_position_m
      occ_dist = norm2(occ_vec)
      if (occ_dist <= occulter_radii_m(i)) return
      occulter_angular_radius_rad(i) = asin(min(1.0_r64, max(-1.0_r64, occulter_radii_m(i) / occ_dist)))
      center_separation_rad(i) = angular_separation(sun_unit, occ_vec / occ_dist)
      if (occ_dist >= sun_distance) cycle
      if (center_separation_rad(i) >= sun_angular_radius_rad + occulter_angular_radius_rad(i)) cycle
      active_count = active_count + 1
      active_unit(:, active_count) = occ_vec / occ_dist
      active_beta(active_count) = occulter_angular_radius_rad(i)
      active_gamma(active_count) = center_separation_rad(i)
      active_phi(active_count) = atan2(dot_product(active_unit(:, active_count), e2), &
          dot_product(active_unit(:, active_count), e1))
    end do

    active_occulter_count = int(active_count, i32)
    if (active_count == 0) then
      visible_fraction = 1.0_r64; regime = solar_visibility_clear; valid = .true.; return
    end if

    break_count = 0
    call add_break(breaks, break_count, 0.0_r64, sun_angular_radius_rad)
    call add_break(breaks, break_count, sun_angular_radius_rad, sun_angular_radius_rad)
    do i = 1, active_count
      call add_break(breaks, break_count, abs(active_gamma(i) - active_beta(i)), sun_angular_radius_rad)
      call add_break(breaks, break_count, active_gamma(i) + active_beta(i), sun_angular_radius_rad)
    end do
    if (active_count == 2) call add_cap_intersection_breaks(sun_unit, active_unit(:, 1), &
        active_beta(1), active_unit(:, 2), active_beta(2), sun_angular_radius_rad, breaks, break_count)
    call sort_breaks(breaks, break_count)

    blocked_solid_angle_sr = integrate_blocked_solid_angle( &
        sun_angular_radius_rad, active_beta, active_gamma, active_phi, active_count, breaks, break_count)
    blocked_solid_angle_sr = min(solar_solid_angle_sr, max(0.0_r64, blocked_solid_angle_sr))
    blocked_fraction = min(1.0_r64, max(0.0_r64, blocked_solid_angle_sr / solar_solid_angle_sr))
    visible_fraction = min(1.0_r64, max(0.0_r64, 1.0_r64 - blocked_fraction))

    if (blocked_fraction <= geometry_tolerance) then
      regime = solar_visibility_clear
    else if (visible_fraction <= geometry_tolerance) then
      visible_fraction = 0.0_r64; blocked_fraction = 1.0_r64
      blocked_solid_angle_sr = solar_solid_angle_sr; regime = solar_visibility_total
    else if (active_count == 2) then
      regime = solar_visibility_combined
    else if (active_beta(1) < sun_angular_radius_rad .and. &
             active_gamma(1) <= sun_angular_radius_rad - active_beta(1)) then
      regime = solar_visibility_annular
    else
      regime = solar_visibility_partial
    end if
    valid = .true.
  end subroutine evaluate_visibility_kernel

  pure real(r64) function integrate_blocked_solid_angle(alpha, beta, gamma, phi, &
      active_count, breaks, break_count)
    real(r64), intent(in) :: alpha, beta(maximum_occultors), gamma(maximum_occultors)
    real(r64), intent(in) :: phi(maximum_occultors), breaks(maximum_breaks)
    integer, intent(in) :: active_count, break_count
    real(r64) :: mid, half_w, theta, tr, contrib
    integer :: iv, node

    integrate_blocked_solid_angle = 0.0_r64
    if (alpha <= 0.0_r64) return
    do iv = 1, break_count - 1
      if (breaks(iv + 1) <= breaks(iv)) cycle
      mid = 0.5_r64 * (breaks(iv + 1) + breaks(iv))
      half_w = 0.5_r64 * (breaks(iv + 1) - breaks(iv))
      contrib = 0.0_r64
      do node = 1, size(gl_x)
        tr = -0.5_r64 * pi * gl_x(node)
        theta = mid + half_w * sin(tr)
        contrib = contrib + gl_w(node) * ring_union_length(theta, beta, gamma, phi, active_count) * sin(theta) * cos(tr)
        tr = 0.5_r64 * pi * gl_x(node)
        theta = mid + half_w * sin(tr)
        contrib = contrib + gl_w(node) * ring_union_length(theta, beta, gamma, phi, active_count) * sin(theta) * cos(tr)
      end do
      integrate_blocked_solid_angle = integrate_blocked_solid_angle + half_w * 0.5_r64 * pi * contrib
    end do
  end function integrate_blocked_solid_angle

  pure real(r64) function ring_union_length(theta, beta, gamma, phi, active_count) result(ulen)
    real(r64), intent(in) :: theta, beta(maximum_occultors), gamma(maximum_occultors)
    real(r64), intent(in) :: phi(maximum_occultors)
    integer, intent(in) :: active_count
    real(r64) :: rs(maximum_intervals), re(maximum_intervals), denom, arg, ha, lo, hi, cur, sw
    integer :: rc, occ, l, r

    ulen = 0.0_r64; rc = 0
    do occ = 1, active_count
      if (gamma(occ) <= geometry_tolerance) then
        if (theta <= beta(occ)) then; ulen = two_pi; return; end if
        cycle
      end if
      denom = sin(theta) * sin(gamma(occ))
      if (abs(denom) <= tiny(1.0_r64)) cycle
      arg = (cos(beta(occ)) - cos(theta) * cos(gamma(occ))) / denom
      if (arg <= -1.0_r64) then; ulen = two_pi; return
      else if (arg >= 1.0_r64) then; cycle
      end if
      ha = acos(arg)
      lo = modulo(phi(occ) - ha, two_pi); hi = modulo(phi(occ) + ha, two_pi)
      if (lo <= hi) then
        rc = rc + 1; rs(rc) = lo; re(rc) = hi
      else
        rc = rc + 1; rs(rc) = 0.0_r64; re(rc) = hi
        rc = rc + 1; rs(rc) = lo; re(rc) = two_pi
      end if
    end do
    if (rc == 0) return

    do l = 1, rc - 1
      do r = l + 1, rc
        if (rs(r) < rs(l)) then
          sw = rs(l); rs(l) = rs(r); rs(r) = sw
          sw = re(l); re(l) = re(r); re(r) = sw
        end if
      end do
    end do
    cur = re(1); ulen = cur - rs(1)
    do l = 2, rc
      if (rs(l) > cur) then
        ulen = ulen + re(l) - rs(l); cur = re(l)
      else if (re(l) > cur) then
        ulen = ulen + re(l) - cur; cur = re(l)
      end if
    end do
  end function ring_union_length

  pure subroutine add_cap_intersection_breaks(sun_unit, u1, b1, u2, b2, alpha, breaks, bc)
    real(r64), intent(in) :: sun_unit(3), u1(3), b1, u2(3), b2, alpha
    real(r64), intent(inout) :: breaks(:)
    integer, intent(inout) :: bc
    real(r64) :: axis(3), an, d, denom, c1, c2, base(3), res, pt(3)
    integer :: sgn

    d = dot_product(u1, u2); denom = 1.0_r64 - d * d
    if (denom <= geometry_tolerance) return
    c1 = (cos(b1) - d * cos(b2)) / denom; c2 = (cos(b2) - d * cos(b1)) / denom
    base = c1 * u1 + c2 * u2
    res = 1.0_r64 - dot_product(base, base)
    if (res < -geometry_tolerance) return
    res = sqrt(max(0.0_r64, res))
    axis = cross_product(u1, u2); an = norm2(axis)
    if (an <= geometry_tolerance) return
    axis = axis / an
    do sgn = -1, 1, 2
      pt = base + real(sgn, r64) * res * axis
      call add_break(breaks, bc, angular_separation(sun_unit, pt), alpha)
    end do
  end subroutine add_cap_intersection_breaks

  pure subroutine add_break(breaks, bc, val, upper)
    real(r64), intent(inout) :: breaks(:)
    integer, intent(inout) :: bc
    real(r64), intent(in) :: val, upper
    real(r64) :: b
    integer :: i
    b = min(upper, max(0.0_r64, val))
    do i = 1, bc
      if (abs(breaks(i) - b) <= geometry_tolerance * max(1.0_r64, upper)) return
    end do
    if (bc < size(breaks)) then; bc = bc + 1; breaks(bc) = b; end if
  end subroutine add_break

  pure subroutine sort_breaks(breaks, bc)
    real(r64), intent(inout) :: breaks(:)
    integer, intent(in) :: bc
    real(r64) :: sw
    integer :: l, r
    do l = 1, bc - 1
      do r = l + 1, bc
        if (breaks(r) < breaks(l)) then; sw = breaks(l); breaks(l) = breaks(r); breaks(r) = sw; end if
      end do
    end do
  end subroutine sort_breaks

  pure real(r64) function angular_separation(a, b)
    real(r64), intent(in) :: a(3), b(3)
    angular_separation = atan2(norm2(cross_product(a, b)), dot_product(a, b))
  end function angular_separation

  pure function cross_product(a, b) result(v)
    real(r64), intent(in) :: a(3), b(3)
    real(r64) :: v(3)
    v = [a(2) * b(3) - a(3) * b(2), a(3) * b(1) - a(1) * b(3), a(1) * b(2) - a(2) * b(1)]
  end function cross_product

end module apsis_solar_occultation
