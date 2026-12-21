module apsis_eih_acceleration
  !! First post-Newtonian point-mass N-body (Einstein-Infeld-Hoffmann) acceleration in BCRS
  !! coordinates, general relativity (PPN beta = gamma = 1), as used to integrate the JPL DE
  !! ephemerides (Newhall, Standish and Williams 1983; Moyer 2003).
  !!
  !! Only the post-Newtonian part is returned: the Newtonian point-mass sum stays with the
  !! ordinary force models, so that one Newtonian term is never counted twice.
  !! Positions, velocities and GM values must share one TDB-compatible ephemeris.
  use apsis_kinds, only: r64
  implicit none
  private

  real(r64), parameter :: speed_of_light_m_per_s = 299792458.0_r64

  public :: eih_post_newtonian_acceleration
  public :: eih_relative_post_newtonian_acceleration
  public :: eih_newtonian_acceleration

contains

  pure function eih_newtonian_acceleration(position, body_position, body_gm, self_index) &
      result(acceleration)
    !! Newtonian point-mass acceleration at position from every body except self_index.
    real(r64), intent(in) :: position(3), body_position(:, :), body_gm(:)
    integer, intent(in) :: self_index
    real(r64) :: acceleration(3)
    real(r64) :: separation(3), distance
    integer :: j

    acceleration = 0.0_r64
    do j = 1, size(body_gm)
      if (j == self_index) cycle
      separation = body_position(:, j) - position
      distance = norm2(separation)
      acceleration = acceleration + body_gm(j) * separation / distance**3
    end do
  end function eih_newtonian_acceleration

  pure function eih_post_newtonian_acceleration(position, velocity, body_position, &
      body_velocity, body_gm, self_index) result(acceleration)
    !! self_index is the target's own column in the body arrays, or 0 for a massless target.
    real(r64), intent(in) :: position(3), velocity(3)
    real(r64), intent(in) :: body_position(:, :), body_velocity(:, :), body_gm(:)
    integer, intent(in) :: self_index
    real(r64) :: acceleration(3)
    real(r64) :: potential_at_target, potential_at_body, bracket, distance, radial_rate
    real(r64) :: separation(3), body_acceleration(3), inverse_c2
    integer :: j, k

    inverse_c2 = 1.0_r64 / speed_of_light_m_per_s**2
    potential_at_target = 0.0_r64
    do k = 1, size(body_gm)
      if (k == self_index) cycle
      potential_at_target = potential_at_target + &
          body_gm(k) / norm2(body_position(:, k) - position)
    end do

    acceleration = 0.0_r64
    do j = 1, size(body_gm)
      if (j == self_index) cycle
      separation = body_position(:, j) - position
      distance = norm2(separation)
      potential_at_body = 0.0_r64
      do k = 1, size(body_gm)
        if (k == j) cycle
        potential_at_body = potential_at_body + &
            body_gm(k) / norm2(body_position(:, k) - body_position(:, j))
      end do
      body_acceleration = eih_newtonian_acceleration(body_position(:, j), body_position, &
          body_gm, j)
      radial_rate = dot_product(-separation, body_velocity(:, j)) / distance
      bracket = -4.0_r64 * potential_at_target - potential_at_body + &
          dot_product(velocity, velocity) + &
          2.0_r64 * dot_product(body_velocity(:, j), body_velocity(:, j)) - &
          4.0_r64 * dot_product(velocity, body_velocity(:, j)) - &
          1.5_r64 * radial_rate**2 + &
          0.5_r64 * dot_product(separation, body_acceleration)
      acceleration = acceleration + inverse_c2 * ( &
          body_gm(j) * separation / distance**3 * bracket + &
          body_gm(j) / distance**3 * dot_product(-separation, &
              4.0_r64 * velocity - 3.0_r64 * body_velocity(:, j)) * &
              (velocity - body_velocity(:, j)) + &
          3.5_r64 * body_gm(j) * body_acceleration / distance)
    end do
  end function eih_post_newtonian_acceleration

  pure function eih_relative_post_newtonian_acceleration(relative_position, relative_velocity, &
      body_position, body_velocity, body_gm, center_index) result(acceleration)
    !! Post-Newtonian acceleration of a massless target relative to the body center_index.
    !! The relative state is target minus centre, in BCRS coordinates.
    real(r64), intent(in) :: relative_position(3), relative_velocity(3)
    real(r64), intent(in) :: body_position(:, :), body_velocity(:, :), body_gm(:)
    integer, intent(in) :: center_index
    real(r64) :: acceleration(3)

    acceleration = eih_post_newtonian_acceleration( &
        body_position(:, center_index) + relative_position, &
        body_velocity(:, center_index) + relative_velocity, &
        body_position, body_velocity, body_gm, 0) - &
        eih_post_newtonian_acceleration(body_position(:, center_index), &
        body_velocity(:, center_index), body_position, body_velocity, body_gm, center_index)
  end function eih_relative_post_newtonian_acceleration

end module apsis_eih_acceleration
