module apsis_orbit_regime
  !! Frozen orbit-environment rule selecting the dynamics formulation. It reads only a state,
  !! never a target name, and is evaluated once per arc so a solution cannot change frame mid-arc.
  !!   near-Earth: GCRS-based system, unchanged.
  !!   cislunar: Earth-centred translation of BCRS coordinates, TDB time, EIH post-Newtonian terms.
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use apsis_kinds, only: r64
  implicit none
  private

  integer, parameter, public :: orbit_regime_invalid = 0
  integer, parameter, public :: orbit_regime_near_earth = 1
  integer, parameter, public :: orbit_regime_cislunar = 2
  ! Osculating geocentric apogee at or above this value, or an unbound orbit, is cislunar.
  ! Equal to the historical radius of the local GCRS map; geostationary orbits stay near-Earth.
  real(r64), parameter, public :: orbit_regime_cislunar_apogee_m = 5.0e7_r64
  character(len=*), parameter, public :: orbit_regime_rule_version = &
      "osculating-apogee-5e7m-v1"
  ! Cislunar non-spherical gravity: both bodies pick their degree at every evaluation from the
  ! conservative omitted-acceleration bound of the common evaluator, at this one tolerance.
  ! Equal to lunar_adaptive_acceleration_tolerance_m_per_s2.
  integer, parameter, public :: orbit_regime_gravity_minimum_degree = 2
  real(r64), parameter, public :: orbit_regime_gravity_tolerance_m_per_s2 = 1.0e-13_r64
  character(len=*), parameter, public :: orbit_regime_gravity_rule_version = &
      "omitted-bound-1e-13-v1"

  public :: classify_orbit_regime

contains

  pure integer function classify_orbit_regime(position_m, velocity_m_per_s, earth_gm_m3_per_s2) &
      result(regime)
    real(r64), intent(in) :: position_m(3), velocity_m_per_s(3), earth_gm_m3_per_s2
    real(r64) :: radius, specific_energy, semi_major_axis, eccentricity_vector(3), apogee

    regime = orbit_regime_invalid
    if (.not. all(ieee_is_finite(position_m)) .or. .not. all(ieee_is_finite(velocity_m_per_s)) .or. &
        .not. ieee_is_finite(earth_gm_m3_per_s2)) return
    radius = norm2(position_m)
    if (radius <= 0.0_r64 .or. earth_gm_m3_per_s2 <= 0.0_r64) return
    specific_energy = 0.5_r64 * dot_product(velocity_m_per_s, velocity_m_per_s) - &
        earth_gm_m3_per_s2 / radius
    if (specific_energy >= 0.0_r64) then
      regime = orbit_regime_cislunar
      return
    end if
    semi_major_axis = -earth_gm_m3_per_s2 / (2.0_r64 * specific_energy)
    eccentricity_vector = ((dot_product(velocity_m_per_s, velocity_m_per_s) - &
        earth_gm_m3_per_s2 / radius) * position_m - &
        dot_product(position_m, velocity_m_per_s) * velocity_m_per_s) / earth_gm_m3_per_s2
    apogee = semi_major_axis * (1.0_r64 + norm2(eccentricity_vector))
    regime = merge(orbit_regime_cislunar, orbit_regime_near_earth, &
        apogee >= orbit_regime_cislunar_apogee_m)
  end function classify_orbit_regime

end module apsis_orbit_regime
