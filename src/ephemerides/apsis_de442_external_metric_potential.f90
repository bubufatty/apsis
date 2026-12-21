module apsis_de442_external_metric_potential
  !! Canonical DE442 external gravitational potential at the geocenter and IAU B1.3 local DSX transform.
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use apsis_de442_barycentric_kinematics, only: &
      de442_barycentric_kinematics_batch_receipt_t, de442_barycentric_kinematics_receipt_t, &
      de442_barycentric_kinematics_t
  use apsis_de442_spk_type2, only: ephemeris_body_earth, ephemeris_body_jupiter_barycenter, &
      ephemeris_body_mars_barycenter, ephemeris_body_mercury, ephemeris_body_moon, &
      ephemeris_body_neptune_barycenter, ephemeris_body_pluto_barycenter, &
      ephemeris_body_saturn_barycenter, ephemeris_body_sun, ephemeris_body_uranus_barycenter, &
      ephemeris_body_venus
  use apsis_kinds, only: i32, r64
  use apsis_status, only: operation_status_t, status_invalid_argument, status_invalid_data, &
      status_missing_data, status_ok, status_outside_validity
  use apsis_time_service, only: coordinate_time_rate_result_t, relativistic_coordinate_time_rate, &
      tdb_to_tcb, time_conversion_result_t
  use apsis_time_types, only: epoch_t, make_epoch, time_scale_tcb, time_scale_tcg, &
      time_scale_tdb, time_scale_tt
  implicit none
  private

  integer, parameter, public :: de442_external_metric_source_count = 10
  integer(i32), parameter, public :: de442_external_metric_source_ids(de442_external_metric_source_count) = [ &
      ephemeris_body_mercury, ephemeris_body_venus, ephemeris_body_mars_barycenter, &
      ephemeris_body_jupiter_barycenter, ephemeris_body_saturn_barycenter, &
      ephemeris_body_uranus_barycenter, ephemeris_body_neptune_barycenter, &
      ephemeris_body_pluto_barycenter, ephemeris_body_sun, ephemeris_body_moon]

  integer(i32), parameter, public :: de442_dsx_coordinates_tcb = 0_i32
  integer(i32), parameter, public :: de442_dsx_coordinates_tdb_to_tt = 1_i32
  real(r64), parameter, public :: de442_dsx_local_speed_of_light_m_per_s = 299792458.0_r64
  real(r64), parameter :: seconds_per_day = 86400.0_r64

  type, public :: de442_dsx_local_transform_receipt_t
    type(epoch_t) :: epoch_tdb
    type(epoch_t) :: epoch_tcb
    type(epoch_t) :: epoch_tcg
    real(r64) :: state_bcrs(6) = 0.0_r64
    real(r64) :: state_gcrs(6) = 0.0_r64
    real(r64) :: state_inverse_bcrs(6) = 0.0_r64
    real(r64) :: state_relative_bcrs(6) = 0.0_r64
    real(r64) :: jacobian_forward(6, 6) = 0.0_r64
    real(r64) :: jacobian_inverse(6, 6) = 0.0_r64
    real(r64) :: tdb_seconds_per_tcb_second = 0.0_r64
    real(r64) :: coordinate_time_offset_seconds = 0.0_r64
    real(r64) :: local_radius_m = 0.0_r64
    real(r64) :: valid_radius_m = huge(1.0_r64)
    integer(i32) :: coordinate_contract = de442_dsx_coordinates_tcb
    type(operation_status_t) :: status
    logical :: has_value = .false.
  end type de442_dsx_local_transform_receipt_t

  type :: dsx_local_context_t
    type(epoch_t) :: epoch_tcb
    real(r64) :: earth_position_m(3) = 0.0_r64
    real(r64) :: earth_velocity_raw_m_per_s(3) = 0.0_r64
    real(r64) :: earth_velocity_m_per_s(3) = 0.0_r64
    real(r64) :: earth_acceleration_m_per_s2(3) = 0.0_r64
    real(r64) :: earth_jerk_m_per_s3(3) = 0.0_r64
    real(r64) :: scalar_potential_m2_per_s2 = 0.0_r64
    real(r64) :: scalar_derivative_m2_per_s3 = 0.0_r64
    real(r64) :: tdb_seconds_per_tcb_second = 0.0_r64
  end type dsx_local_context_t

  public :: evaluate_de442_dsx_local_forward
  public :: evaluate_de442_dsx_local_inverse

contains

  subroutine load_dsx_local_context(provider, epoch_tdb, context, status)
    type(de442_barycentric_kinematics_t), intent(in) :: provider
    type(epoch_t), intent(in) :: epoch_tdb
    type(dsx_local_context_t), intent(out) :: context
    type(operation_status_t), intent(out) :: status
    type(de442_barycentric_kinematics_batch_receipt_t) :: states
    type(de442_barycentric_kinematics_receipt_t) :: earth, src
    type(time_conversion_result_t) :: tcb_result
    type(coordinate_time_rate_result_t) :: rate_result
    type(epoch_t) :: epochs(de442_external_metric_source_count + 1)
    integer(i32) :: targets(de442_external_metric_source_count + 1)
    real(r64) :: rate, rate2, rate3, r_rel(3), v_rel(3), d2, inv_d, inv_d3, mu
    integer :: i

    status%code = status_ok; status%message = "ok"
    context = dsx_local_context_t()
    if (.not. provider%is_initialized() .or. epoch_tdb%scale /= time_scale_tdb) then
      status%code = status_invalid_argument
      status%message = "DSX local transform requires initialized provider and TDB epoch"
      return
    end if

    targets(1) = ephemeris_body_earth
    targets(2:) = de442_external_metric_source_ids
    epochs = epoch_tdb
    states = provider%kinematics_batch(targets, epochs)
    if (.not. states%has_value .or. .not. allocated(states%values)) then
      status = states%status
      if (status%code == status_ok) status%code = status_invalid_data
      return
    end if
    earth = states%values(1)
    if (.not. earth%has_value) then
      status = earth%status; return
    end if

    tcb_result = tdb_to_tcb(epoch_tdb)
    if (.not. tcb_result%has_value) then
      status = tcb_result%status; return
    end if
    rate_result = relativistic_coordinate_time_rate(time_scale_tcb, time_scale_tdb)
    if (.not. rate_result%has_value) then
      status = rate_result%status; return
    end if

    rate = rate_result%target_seconds_per_source_second
    rate2 = rate * rate
    rate3 = rate2 * rate
    context%epoch_tcb = tcb_result%epoch
    context%tdb_seconds_per_tcb_second = rate
    context%earth_position_m = earth%position_m
    context%earth_velocity_raw_m_per_s = earth%velocity_m_per_s
    context%earth_velocity_m_per_s = rate * earth%velocity_m_per_s
    context%earth_acceleration_m_per_s2 = rate2 * earth%acceleration_m_per_s2
    context%earth_jerk_m_per_s3 = rate3 * earth%jerk_m_per_s3

    do i = 1, de442_external_metric_source_count
      src = states%values(i + 1)
      if (.not. src%has_value .or. .not. src%target_gm_has_value) then
        status%code = status_missing_data
        status%message = "DE442 external metric source unavailable"
        return
      end if
      mu = src%target_gm_m3_per_s2
      r_rel = earth%position_m - src%position_m
      v_rel = earth%velocity_m_per_s - src%velocity_m_per_s
      d2 = dot_product(r_rel, r_rel)
      inv_d = 1.0_r64 / sqrt(d2)
      inv_d3 = inv_d / d2
      context%scalar_potential_m2_per_s2 = context%scalar_potential_m2_per_s2 + mu * inv_d
      context%scalar_derivative_m2_per_s3 = context%scalar_derivative_m2_per_s3 - &
          rate * mu * dot_product(r_rel, v_rel) * inv_d3
    end do
  end subroutine load_dsx_local_context

  subroutine dsx_coordinate_scales(context, contract, position_to_map, &
      output_scale, earth_velocity, status)
    type(dsx_local_context_t), intent(in) :: context
    integer(i32), intent(in) :: contract
    real(r64), intent(out) :: position_to_map, output_scale, earth_velocity(3)
    type(operation_status_t), intent(out) :: status
    type(coordinate_time_rate_result_t) :: rate

    status%code = status_ok; status%message = "ok"
    position_to_map = 1.0_r64
    output_scale = 1.0_r64
    earth_velocity = context%earth_velocity_m_per_s
    if (contract == de442_dsx_coordinates_tcb) return
    if (contract == de442_dsx_coordinates_tdb_to_tt) then
      rate = relativistic_coordinate_time_rate(time_scale_tcg, time_scale_tt)
      if (.not. rate%has_value) then
        status = rate%status; return
      end if
      position_to_map = 1.0_r64 / context%tdb_seconds_per_tcb_second
      output_scale = rate%target_seconds_per_source_second
      earth_velocity = context%earth_velocity_raw_m_per_s
    else
      status%code = status_invalid_argument
      status%message = "DSX coordinate contract is not recognised"
    end if
  end subroutine dsx_coordinate_scales

  function evaluate_de442_dsx_local_forward(provider, epoch_tdb, state_bcrs, &
      radius_limit_m, coordinate_contract) result(result)
    type(de442_barycentric_kinematics_t), intent(in) :: provider
    type(epoch_t), intent(in) :: epoch_tdb
    real(r64), intent(in) :: state_bcrs(6)
    real(r64), intent(in), optional :: radius_limit_m
    integer(i32), intent(in), optional :: coordinate_contract
    type(de442_dsx_local_transform_receipt_t) :: result
    real(r64) :: pos_to_map, out_scale, earth_vel(3), limit, map_pos(3), map_vel(3)
    real(r64) :: rel_pos(3), rel_vel(3), state_inv(6), jf(6, 6), ji(6, 6), radius, time_offset
    integer(i32) :: contract
    type(dsx_local_context_t) :: context
    type(operation_status_t) :: status

    result = de442_dsx_local_transform_receipt_t()
    call load_dsx_local_context(provider, epoch_tdb, context, status)
    if (status%code /= status_ok) then
      result%status = status; return
    end if
    contract = de442_dsx_coordinates_tcb
    if (present(coordinate_contract)) contract = coordinate_contract
    limit = huge(1.0_r64)
    if (present(radius_limit_m)) limit = radius_limit_m
    call dsx_coordinate_scales(context, contract, pos_to_map, out_scale, earth_vel, status)
    if (status%code /= status_ok) then
      result%status = status; return
    end if
    rel_pos = pos_to_map * (state_bcrs(1:3) - context%earth_position_m)
    rel_vel = state_bcrs(4:6) - earth_vel
    radius = norm2(rel_pos)
    if (radius > limit) then
      result%status%code = status_outside_validity
      result%status%message = "DSX local BCRS state exceeds requested radius limit"
      return
    end if
    call dsx_forward_state(context, rel_pos, rel_vel, map_pos, map_vel, jf, time_offset)
    call dsx_inverse_state(context, map_pos, map_vel, state_inv(1:3), state_inv(4:6), ji)
    result%state_gcrs(1:3) = out_scale * map_pos
    result%state_gcrs(4:6) = map_vel
    result%state_bcrs = state_bcrs
    result%state_relative_bcrs(1:3) = rel_pos / pos_to_map
    result%state_relative_bcrs(4:6) = rel_vel
    result%state_inverse_bcrs(1:3) = context%earth_position_m + state_inv(1:3) / pos_to_map
    result%state_inverse_bcrs(4:6) = earth_vel + state_inv(4:6)
    call scale_dsx_jacobians(jf, ji, pos_to_map, out_scale)
    result%jacobian_forward = jf
    result%jacobian_inverse = ji
    result%valid_radius_m = limit
    result%coordinate_contract = contract
    result%local_radius_m = radius
    result%coordinate_time_offset_seconds = time_offset
    result%epoch_tdb = epoch_tdb
    result%epoch_tcb = context%epoch_tcb
    result%epoch_tcg = make_epoch(context%epoch_tcb%jd%part1, &
        context%epoch_tcb%jd%part2 + time_offset / seconds_per_day, time_scale_tcg)
    result%epoch_tcg%jd = result%epoch_tcg%jd%normalized()
    result%tdb_seconds_per_tcb_second = context%tdb_seconds_per_tcb_second
    result%status%code = status_ok; result%status%message = "ok"
    result%has_value = all(ieee_is_finite(result%state_gcrs))
  end function evaluate_de442_dsx_local_forward

  function evaluate_de442_dsx_local_inverse(provider, epoch_tdb, state_gcrs, &
      radius_limit_m, coordinate_contract) result(result)
    type(de442_barycentric_kinematics_t), intent(in) :: provider
    type(epoch_t), intent(in) :: epoch_tdb
    real(r64), intent(in) :: state_gcrs(6)
    real(r64), intent(in), optional :: radius_limit_m
    integer(i32), intent(in), optional :: coordinate_contract
    type(de442_dsx_local_transform_receipt_t) :: result
    real(r64) :: pos_to_map, out_scale, earth_vel(3), limit, rel_pos(3), rel_vel(3)
    real(r64) :: fwd_pos(3), fwd_vel(3), inv_pos(3), inv_vel(3), jf(6, 6), ji(6, 6), radius, time_offset
    integer(i32) :: contract
    type(dsx_local_context_t) :: context
    type(operation_status_t) :: status

    result = de442_dsx_local_transform_receipt_t()
    call load_dsx_local_context(provider, epoch_tdb, context, status)
    if (status%code /= status_ok) then
      result%status = status; return
    end if
    contract = de442_dsx_coordinates_tcb
    if (present(coordinate_contract)) contract = coordinate_contract
    limit = huge(1.0_r64)
    if (present(radius_limit_m)) limit = radius_limit_m
    call dsx_coordinate_scales(context, contract, pos_to_map, out_scale, earth_vel, status)
    if (status%code /= status_ok) then
      result%status = status; return
    end if
    rel_pos = state_gcrs(1:3) / out_scale
    rel_vel = state_gcrs(4:6)
    call dsx_inverse_state(context, rel_pos, rel_vel, inv_pos, inv_vel, ji)
    radius = norm2(inv_pos)
    if (radius > limit) then
      result%status%code = status_outside_validity
      result%status%message = "DSX local inverse state exceeds requested radius limit"
      return
    end if
    call dsx_forward_state(context, inv_pos, inv_vel, fwd_pos, fwd_vel, jf, time_offset)
    result%state_bcrs(1:3) = context%earth_position_m + inv_pos / pos_to_map
    result%state_bcrs(4:6) = earth_vel + inv_vel
    result%state_gcrs = state_gcrs
    result%state_inverse_bcrs = result%state_bcrs
    result%state_relative_bcrs(1:3) = inv_pos / pos_to_map
    result%state_relative_bcrs(4:6) = inv_vel
    call scale_dsx_jacobians(jf, ji, pos_to_map, out_scale)
    result%jacobian_forward = jf
    result%jacobian_inverse = ji
    result%valid_radius_m = limit
    result%coordinate_contract = contract
    result%local_radius_m = radius
    result%coordinate_time_offset_seconds = time_offset
    result%epoch_tdb = epoch_tdb
    result%epoch_tcb = context%epoch_tcb
    result%epoch_tcg = make_epoch(context%epoch_tcb%jd%part1, &
        context%epoch_tcb%jd%part2 + time_offset / seconds_per_day, time_scale_tcg)
    result%epoch_tcg%jd = result%epoch_tcg%jd%normalized()
    result%tdb_seconds_per_tcb_second = context%tdb_seconds_per_tcb_second
    result%status%code = status_ok; result%status%message = "ok"
    result%has_value = all(ieee_is_finite(result%state_bcrs))
  end function evaluate_de442_dsx_local_inverse

  pure subroutine scale_dsx_jacobians(forward, inverse, position_to_map, output_scale)
    real(r64), intent(inout) :: forward(6, 6), inverse(6, 6)
    real(r64), intent(in) :: position_to_map, output_scale
    forward(1:3, :) = output_scale * forward(1:3, :)
    forward(:, 1:3) = position_to_map * forward(:, 1:3)
    inverse(1:3, :) = inverse(1:3, :) / position_to_map
    inverse(:, 1:3) = inverse(:, 1:3) / output_scale
  end subroutine scale_dsx_jacobians

  subroutine dsx_forward_state(context, relative_position, relative_velocity, &
      output_position, output_velocity, jacobian, time_offset)
    type(dsx_local_context_t), intent(in) :: context
    real(r64), intent(in) :: relative_position(3), relative_velocity(3)
    real(r64), intent(out) :: output_position(3), output_velocity(3), jacobian(6, 6), time_offset
    real(r64) :: correction(3), correction_rate(3), spatial(3, 3), l_mat(3, 3), d_time, eps

    eps = 1.0_r64 / de442_dsx_local_speed_of_light_m_per_s**2
    call dsx_terms(context, relative_position, relative_velocity, correction, &
        correction_rate, spatial, l_mat, d_time)
    output_position = relative_position + eps * correction
    output_velocity = relative_velocity + eps * (matmul(spatial, relative_velocity) + &
        correction_rate + d_time * relative_velocity)
    jacobian = 0.0_r64
    jacobian(1:3, 1:3) = identity3() + eps * spatial
    jacobian(4:6, 1:3) = eps * l_mat
    jacobian(4:6, 4:6) = identity3() + eps * (spatial + d_time * identity3() + &
        outer_product(relative_velocity, context%earth_velocity_m_per_s))
    time_offset = -eps * dot_product(context%earth_velocity_m_per_s, relative_position)
  end subroutine dsx_forward_state

  subroutine dsx_inverse_state(context, input_position, input_velocity, &
      output_position, output_velocity, jacobian)
    type(dsx_local_context_t), intent(in) :: context
    real(r64), intent(in) :: input_position(3), input_velocity(3)
    real(r64), intent(out) :: output_position(3), output_velocity(3), jacobian(6, 6)
    real(r64) :: correction(3), correction_rate(3), spatial(3, 3), l_mat(3, 3), d_time, eps

    eps = 1.0_r64 / de442_dsx_local_speed_of_light_m_per_s**2
    call dsx_terms(context, input_position, input_velocity, correction, &
        correction_rate, spatial, l_mat, d_time)
    output_position = input_position - eps * correction
    output_velocity = input_velocity - eps * (matmul(spatial, input_velocity) + &
        correction_rate + d_time * input_velocity)
    jacobian = 0.0_r64
    jacobian(1:3, 1:3) = identity3() - eps * spatial
    jacobian(4:6, 1:3) = -eps * l_mat
    jacobian(4:6, 4:6) = identity3() - eps * (spatial + d_time * identity3() + &
        outer_product(input_velocity, context%earth_velocity_m_per_s))
  end subroutine dsx_inverse_state

  subroutine dsx_terms(context, rel_p, rel_v, corr, corr_rate, spatial, l_mat, d_time)
    type(dsx_local_context_t), intent(in) :: context
    real(r64), intent(in) :: rel_p(3), rel_v(3)
    real(r64), intent(out) :: corr(3), corr_rate(3), spatial(3, 3), l_mat(3, 3), d_time
    real(r64) :: vp, ap, jp, r2, alpha, rv, cv
    integer :: r, c

    vp = dot_product(context%earth_velocity_m_per_s, rel_p)
    ap = dot_product(context%earth_acceleration_m_per_s2, rel_p)
    jp = dot_product(context%earth_jerk_m_per_s3, rel_p)
    r2 = dot_product(rel_p, rel_p)
    alpha = 0.5_r64 * dot_product(context%earth_velocity_m_per_s, context%earth_velocity_m_per_s) + &
        context%scalar_potential_m2_per_s2
    d_time = alpha + ap + dot_product(context%earth_velocity_m_per_s, rel_v)
    corr = 0.5_r64 * context%earth_velocity_m_per_s * vp + context%scalar_potential_m2_per_s2 * rel_p + &
        ap * rel_p - 0.5_r64 * context%earth_acceleration_m_per_s2 * r2
    spatial = 0.5_r64 * outer_product(context%earth_velocity_m_per_s, context%earth_velocity_m_per_s) + &
        (context%scalar_potential_m2_per_s2 + ap) * identity3() + &
        outer_product(rel_p, context%earth_acceleration_m_per_s2) - &
        outer_product(context%earth_acceleration_m_per_s2, rel_p)
    corr_rate = 0.5_r64 * context%earth_acceleration_m_per_s2 * vp + &
        0.5_r64 * context%earth_velocity_m_per_s * ap + &
        context%scalar_derivative_m2_per_s3 * rel_p + jp * rel_p - &
        0.5_r64 * context%earth_jerk_m_per_s3 * r2
    do r = 1, 3
      do c = 1, 3
        rv = 0.0_r64
        if (r == c) rv = dot_product(context%earth_acceleration_m_per_s2, rel_v) + &
            context%scalar_derivative_m2_per_s3 + jp
        cv = 2.0_r64 * context%earth_acceleration_m_per_s2(c) * rel_v(r) - &
            context%earth_acceleration_m_per_s2(r) * rel_v(c)
        l_mat(r, c) = cv + rv + 0.5_r64 * context%earth_acceleration_m_per_s2(r) * &
            context%earth_velocity_m_per_s(c) + 0.5_r64 * context%earth_velocity_m_per_s(r) * &
            context%earth_acceleration_m_per_s2(c) + context%earth_jerk_m_per_s3(c) * rel_p(r) - &
            context%earth_acceleration_m_per_s2(r) * rel_p(c)
      end do
    end do
  end subroutine dsx_terms

  pure function identity3() result(m)
    real(r64) :: m(3, 3)
    m = 0.0_r64; m(1, 1) = 1.0_r64; m(2, 2) = 1.0_r64; m(3, 3) = 1.0_r64
  end function identity3

  pure function outer_product(u, v) result(m)
    real(r64), intent(in) :: u(3), v(3)
    real(r64) :: m(3, 3)
    integer :: r, c
    do c = 1, 3
      do r = 1, 3
        m(r, c) = u(r) * v(c)
      end do
    end do
  end function outer_product

end module apsis_de442_external_metric_potential
