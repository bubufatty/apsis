module apsis_atmosphere_kinematics
  !! Transform a terrestrial-frame neutral wind into an inertial atmosphere
  !! velocity using the SOFA-backed frame kinematics service.
  !!
  !! `wind_itrs_m_per_s` is relative to the rotating terrestrial axes.  The
  !! returned inertial velocity therefore contains both Earth co-rotation and
  !! the supplied local neutral wind.  Density models and wind providers are
  !! intentionally separate from this kinematic adapter.
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use apsis_frame_service, only: frame_kinematics_t
  use apsis_kinds, only: r64
  use apsis_status, only: operation_status_t, status_invalid_argument, &
                              status_invalid_data, status_ok
  implicit none
  private

  type, public :: atmosphere_velocity_result_t
    real(r64) :: position_celestial_m(3) = 0.0_r64
    real(r64) :: velocity_celestial_m_per_s(3) = 0.0_r64
    real(r64) :: corotation_velocity_celestial_m_per_s(3) = 0.0_r64
    real(r64) :: wind_velocity_celestial_m_per_s(3) = 0.0_r64
    type(operation_status_t) :: status
    logical :: has_value = .false.
  end type atmosphere_velocity_result_t

  public :: evaluate_atmosphere_velocity

contains

  function evaluate_atmosphere_velocity(kinematics, position_itrs_m, &
      wind_itrs_m_per_s) result(result)
    type(frame_kinematics_t), intent(in) :: kinematics
    real(r64), intent(in) :: position_itrs_m(3)
    real(r64), intent(in) :: wind_itrs_m_per_s(3)
    type(atmosphere_velocity_result_t) :: result
    real(r64) :: position_celestial_m(3)
    real(r64) :: corotation_velocity_celestial_m_per_s(3)
    real(r64) :: wind_velocity_celestial_m_per_s(3)
    logical :: valid

    if (.not. kinematics%has_value) then
      call fail_scalar(result, "frame kinematics are unavailable")
      return
    end if
    if (.not. all(ieee_is_finite(position_itrs_m)) .or. &
        .not. all(ieee_is_finite(wind_itrs_m_per_s)) .or. &
        .not. all(ieee_is_finite(kinematics%rotation)) .or. &
        .not. all(ieee_is_finite(kinematics%rotation_rate))) then
      call fail_scalar(result, "atmosphere kinematics inputs must be finite")
      return
    end if

    call evaluate_one(kinematics%rotation, kinematics%rotation_rate, &
        position_itrs_m, wind_itrs_m_per_s, position_celestial_m, &
        corotation_velocity_celestial_m_per_s, &
        wind_velocity_celestial_m_per_s, result%velocity_celestial_m_per_s, &
        valid)
    if (.not. valid) then
      call fail_scalar(result, &
          "atmosphere velocity produced a non-finite value", &
          status_invalid_data)
      return
    end if

    result%position_celestial_m = position_celestial_m
    result%corotation_velocity_celestial_m_per_s = &
        corotation_velocity_celestial_m_per_s
    result%wind_velocity_celestial_m_per_s = wind_velocity_celestial_m_per_s
    result%status = kinematics%status
    result%has_value = .true.
  end function evaluate_atmosphere_velocity

  pure subroutine evaluate_one(rotation, rotation_rate, position_itrs_m, &
      wind_itrs_m_per_s, position_celestial_m, &
      corotation_velocity_celestial_m_per_s, &
      wind_velocity_celestial_m_per_s, velocity_celestial_m_per_s, valid)
    real(r64), intent(in) :: rotation(3, 3)
    real(r64), intent(in) :: rotation_rate(3, 3)
    real(r64), intent(in) :: position_itrs_m(3)
    real(r64), intent(in) :: wind_itrs_m_per_s(3)
    real(r64), intent(out) :: position_celestial_m(3)
    real(r64), intent(out) :: corotation_velocity_celestial_m_per_s(3)
    real(r64), intent(out) :: wind_velocity_celestial_m_per_s(3)
    real(r64), intent(out) :: velocity_celestial_m_per_s(3)
    logical, intent(out) :: valid

    position_celestial_m = matmul(transpose(rotation), position_itrs_m)
    corotation_velocity_celestial_m_per_s = matmul( &
        transpose(rotation_rate), position_itrs_m)
    wind_velocity_celestial_m_per_s = matmul(transpose(rotation), &
                                             wind_itrs_m_per_s)
    velocity_celestial_m_per_s = corotation_velocity_celestial_m_per_s + &
                                 wind_velocity_celestial_m_per_s
    valid = all(ieee_is_finite(position_celestial_m)) .and. &
            all(ieee_is_finite(corotation_velocity_celestial_m_per_s)) .and. &
            all(ieee_is_finite(wind_velocity_celestial_m_per_s)) .and. &
            all(ieee_is_finite(velocity_celestial_m_per_s))
  end subroutine evaluate_one

  subroutine fail_scalar(result, message, code)
    type(atmosphere_velocity_result_t), intent(inout) :: result
    character(len=*), intent(in) :: message
    integer, intent(in), optional :: code

    result = atmosphere_velocity_result_t()
    result%status%code = status_invalid_argument
    if (present(code)) result%status%code = code
    result%status%message = message
  end subroutine fail_scalar

end module apsis_atmosphere_kinematics
