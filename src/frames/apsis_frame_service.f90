module apsis_frame_service
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use apsis_eop_provider, only: eop_rate_t, eop_record_t, eop_table_t
  use apsis_eop_service, only: corrected_eop_at_utc, &
                                   corrected_eop_kinematics_at_utc, &
                                   corrected_eop_result_t
  use apsis_fundamental_astronomy, only: fa_c2ixys, &
                                              fa_c2tcio, fa_era00, fa_pom00, &
                                              fa_s06, fa_sp00, fa_xys06a
  use apsis_kinds, only: r64
  use apsis_status, only: operation_status_t, status_invalid_argument, &
                              status_invalid_data, status_missing_data, &
                              status_ok, status_outside_validity
  use apsis_time_types, only: epoch_t, make_epoch, time_scale_tt, &
                                  time_scale_ut1
  implicit none
  private

  real(r64), parameter :: seconds_per_day = 86400.0_r64
  real(r64), parameter :: era_turns_per_ut1_day = &
      1.00273781191135448_r64
  real(r64), parameter :: derivative_step_seconds = 0.1_r64

  type, public :: rotation_result_t
    real(r64) :: matrix(3, 3) = 0.0_r64
    type(operation_status_t) :: status
    logical :: has_value = .false.
  end type rotation_result_t

  type, public :: earth_orientation_result_t
    type(rotation_result_t) :: rotation
    type(eop_record_t) :: eop
    type(epoch_t) :: tt
    type(epoch_t) :: ut1
    type(operation_status_t) :: status
    logical :: has_value = .false.
  end type earth_orientation_result_t

  type, public :: frame_kinematics_t
    real(r64) :: rotation(3, 3) = 0.0_r64
    real(r64) :: rotation_rate(3, 3) = 0.0_r64
    type(eop_record_t) :: eop
    type(eop_rate_t) :: eop_rate
    type(epoch_t) :: tt
    type(epoch_t) :: ut1
    type(operation_status_t) :: status
    logical :: has_value = .false.
  end type frame_kinematics_t

  type, public :: cartesian_state_t
    real(r64) :: position_m(3) = 0.0_r64
    real(r64) :: velocity_m_per_s(3) = 0.0_r64
  end type cartesian_state_t

  type, public :: state_transform_result_t
    type(cartesian_state_t) :: value
    type(operation_status_t) :: status
    logical :: has_value = .false.
  end type state_transform_result_t

  public :: celestial_to_terrestrial_at_utc
  public :: celestial_to_terrestrial_kinematics_at_utc
  public :: terrestrial_to_celestial_state

contains

  function celestial_to_terrestrial_corrected( &
      tt, ut1, xp_radians, yp_radians, dx_radians, dy_radians) result(result)
    type(epoch_t), intent(in) :: tt
    type(epoch_t), intent(in) :: ut1
    real(r64), intent(in) :: xp_radians
    real(r64), intent(in) :: yp_radians
    real(r64), intent(in) :: dx_radians
    real(r64), intent(in) :: dy_radians
    type(rotation_result_t) :: result
    real(r64) :: x
    real(r64) :: y
    real(r64) :: s
    real(r64) :: era
    real(r64) :: sp
    real(r64) :: celestial_to_intermediate(3, 3)
    real(r64) :: polar_motion(3, 3)

    if (tt%scale /= time_scale_tt .or. ut1%scale /= time_scale_ut1) then
      result%status%code = status_invalid_argument
      result%status%message = "corrected C2T requires TT and UT1 epochs"
      return
    end if

    call fa_xys06a(tt%jd%part1, tt%jd%part2, x, y, s)
    x = x + dx_radians
    y = y + dy_radians
    s = fa_s06(tt%jd%part1, tt%jd%part2, x, y)
    call fa_c2ixys(x, y, s, celestial_to_intermediate)
    era = fa_era00(ut1%jd%part1, ut1%jd%part2)
    sp = fa_sp00(tt%jd%part1, tt%jd%part2)
    call fa_pom00(xp_radians, yp_radians, sp, polar_motion)
    call fa_c2tcio(celestial_to_intermediate, era, polar_motion, &
                   result%matrix)

    result%status%code = status_ok
    result%status%message = "ok"
    result%has_value = .true.
  end function celestial_to_terrestrial_corrected

  function celestial_to_terrestrial_at_utc(utc, eop_table) result(result)
    type(epoch_t), intent(in) :: utc
    type(eop_table_t), intent(in) :: eop_table
    type(earth_orientation_result_t) :: result
    type(corrected_eop_result_t) :: orientation

    orientation = corrected_eop_at_utc(utc, eop_table)
    if (.not. orientation%has_value) then
      result%status = orientation%status
      return
    end if
    if (.not. orientation%value%has_dx .or. &
        .not. orientation%value%has_dy) then
      result%status%code = status_missing_data
      result%status%message = &
          "corrected Earth orientation requires dX and dY"
      return
    end if

    result%rotation = celestial_to_terrestrial_corrected( &
        orientation%tt, orientation%ut1, &
        orientation%value%xp_radians, orientation%value%yp_radians, &
        orientation%value%dx_radians, orientation%value%dy_radians)
    if (.not. result%rotation%has_value) then
      result%status = result%rotation%status
      return
    end if

    result%eop = orientation%value
    result%tt = orientation%tt
    result%ut1 = orientation%ut1
    result%status = orientation%status
    result%has_value = .true.
  end function celestial_to_terrestrial_at_utc

  function celestial_to_terrestrial_kinematics_at_utc(utc, eop_table) &
      result(result)
    type(epoch_t), intent(in) :: utc
    type(eop_table_t), intent(in) :: eop_table
    type(frame_kinematics_t) :: result
    type(corrected_eop_result_t) :: orientation
    type(rotation_result_t) :: rotation
    type(epoch_t) :: tt_minus
    type(epoch_t) :: tt_plus
    type(eop_record_t) :: eop_minus
    type(eop_record_t) :: eop_plus
    real(r64) :: era
    real(r64) :: era_rate
    real(r64) :: matrix_minus(3, 3)
    real(r64) :: matrix_plus(3, 3)
    real(r64) :: raw_rotation_rate(3, 3)
    real(r64) :: terrestrial_angular_rate(3, 3)

    orientation = corrected_eop_kinematics_at_utc(utc, eop_table)
    if (.not. orientation%has_value) then
      result%status = orientation%status
      return
    end if
    if (.not. orientation%has_rate) then
      result%status%code = status_missing_data
      result%status%message = "corrected EOP rates are unavailable"
      return
    end if
    if (.not. orientation%value%has_dx .or. &
        .not. orientation%value%has_dy) then
      result%status%code = status_missing_data
      result%status%message = &
          "corrected Earth orientation requires dX and dY"
      return
    end if
    rotation = celestial_to_terrestrial_corrected( &
        orientation%tt, orientation%ut1, &
        orientation%value%xp_radians, orientation%value%yp_radians, &
        orientation%value%dx_radians, orientation%value%dy_radians)
    if (.not. rotation%has_value) then
      result%status = rotation%status
      return
    end if
    if (orientation%value%mjd_utc - &
        eop_table%manifest%data%valid_from_mjd <= &
        derivative_step_seconds / seconds_per_day .or. &
        eop_table%manifest%data%valid_until_mjd - &
        orientation%value%mjd_utc <= &
        derivative_step_seconds / seconds_per_day) then
      result%status%code = status_outside_validity
      result%status%message = &
          "Rdot stencil would cross EOP coverage boundary"
      return
    end if
    if (.not. orientation%value%has_lod) then
      result%status%code = status_missing_data
      result%status%message = "frame velocity transformation requires LOD"
      return
    end if
    if (.not. orientation%rate%has_pm_rates .or. &
        .not. orientation%rate%has_cip_rates) then
      result%status%code = status_missing_data
      result%status%message = &
          "frame velocity transformation requires EOP rates"
      return
    end if
    if (.not. ieee_is_finite(orientation%value%lod_seconds) .or. &
        abs(orientation%value%lod_seconds) >= seconds_per_day) then
      result%status%code = status_invalid_argument
      result%status%message = "LOD is outside the physical derivative domain"
      return
    end if

    era = fa_era00(orientation%ut1%jd%part1, orientation%ut1%jd%part2)
    era_rate = 2.0_r64 * acos(-1.0_r64) * &
               era_turns_per_ut1_day / seconds_per_day * &
               (1.0_r64 - orientation%value%lod_seconds / &
                seconds_per_day)
    tt_minus = shift_uniform_epoch(orientation%tt, &
                                   -derivative_step_seconds)
    tt_plus = shift_uniform_epoch(orientation%tt, derivative_step_seconds)
    eop_minus = shifted_eop(orientation%value, orientation%rate, &
                            -derivative_step_seconds)
    eop_plus = shifted_eop(orientation%value, orientation%rate, &
                           derivative_step_seconds)
    call corrected_rotation_at_era(tt_minus, &
        era - era_rate * derivative_step_seconds, eop_minus, matrix_minus)
    call corrected_rotation_at_era(tt_plus, &
        era + era_rate * derivative_step_seconds, eop_plus, matrix_plus)

    result%rotation = rotation%matrix
    raw_rotation_rate = (matrix_plus - matrix_minus) / &
                        (2.0_r64 * derivative_step_seconds)
    terrestrial_angular_rate = matmul( &
        raw_rotation_rate, transpose(result%rotation))
    terrestrial_angular_rate = 0.5_r64 * (terrestrial_angular_rate - &
                                          transpose(terrestrial_angular_rate))
    result%rotation_rate = matmul(terrestrial_angular_rate, result%rotation)
    if (.not. all(ieee_is_finite(result%rotation)) .or. &
        .not. all(ieee_is_finite(result%rotation_rate))) then
      result%status%code = status_invalid_data
      result%status%message = "frame kinematics are not finite"
      return
    end if
    result%eop = orientation%value
    result%eop_rate = orientation%rate
    result%tt = orientation%tt
    result%ut1 = orientation%ut1
    result%status = orientation%status
    result%has_value = .true.
  end function celestial_to_terrestrial_kinematics_at_utc

  function terrestrial_to_celestial_state(kinematics, terrestrial) &
      result(result)
    type(frame_kinematics_t), intent(in) :: kinematics
    type(cartesian_state_t), intent(in) :: terrestrial
    type(state_transform_result_t) :: result

    if (.not. kinematics%has_value .or. &
        .not. kinematics_is_finite(kinematics)) then
      result%status%code = status_invalid_argument
      result%status%message = "frame kinematics are unavailable"
      return
    end if
    if (.not. state_is_finite(terrestrial)) then
      result%status%code = status_invalid_argument
      result%status%message = "terrestrial state is not finite"
      return
    end if

    result%value%position_m = matmul(transpose(kinematics%rotation), &
                                     terrestrial%position_m)
    result%value%velocity_m_per_s = &
        matmul(transpose(kinematics%rotation), &
               terrestrial%velocity_m_per_s) + &
        matmul(transpose(kinematics%rotation_rate), &
               terrestrial%position_m)
    if (.not. state_is_finite(result%value)) then
      result%value%position_m = 0.0_r64
      result%value%velocity_m_per_s = 0.0_r64
      result%status%code = status_invalid_data
      result%status%message = "terrestrial-to-celestial state transform overflowed"
      return
    end if
    result%status = kinematics%status
    result%has_value = .true.
  end function terrestrial_to_celestial_state

  subroutine corrected_rotation_at_era(tt, era, eop, matrix)
    type(epoch_t), intent(in) :: tt
    real(r64), intent(in) :: era
    type(eop_record_t), intent(in) :: eop
    real(r64), intent(out) :: matrix(3, 3)
    real(r64) :: x
    real(r64) :: y
    real(r64) :: s
    real(r64) :: sp
    real(r64) :: celestial_to_intermediate(3, 3)
    real(r64) :: polar_motion(3, 3)

    call fa_xys06a(tt%jd%part1, tt%jd%part2, x, y, s)
    x = x + eop%dx_radians
    y = y + eop%dy_radians
    s = fa_s06(tt%jd%part1, tt%jd%part2, x, y)
    call fa_c2ixys(x, y, s, celestial_to_intermediate)
    sp = fa_sp00(tt%jd%part1, tt%jd%part2)
    call fa_pom00(eop%xp_radians, eop%yp_radians, sp, polar_motion)
    call fa_c2tcio(celestial_to_intermediate, era, polar_motion, matrix)
  end subroutine corrected_rotation_at_era

  pure function shifted_eop(eop, rate, seconds) result(shifted)
    type(eop_record_t), intent(in) :: eop
    type(eop_rate_t), intent(in) :: rate
    real(r64), intent(in) :: seconds
    type(eop_record_t) :: shifted

    shifted = eop
    shifted%xp_radians = eop%xp_radians + &
                         rate%xp_rad_per_second * seconds
    shifted%yp_radians = eop%yp_radians + &
                         rate%yp_rad_per_second * seconds
    shifted%dx_radians = eop%dx_radians + &
                         rate%dx_rad_per_second * seconds
    shifted%dy_radians = eop%dy_radians + &
                         rate%dy_rad_per_second * seconds
  end function shifted_eop

  pure function shift_uniform_epoch(epoch, seconds) result(shifted)
    type(epoch_t), intent(in) :: epoch
    real(r64), intent(in) :: seconds
    type(epoch_t) :: shifted

    shifted = make_epoch(epoch%jd%part1, &
                         epoch%jd%part2 + seconds / seconds_per_day, &
                         epoch%scale)
    shifted%jd = shifted%jd%normalized()
  end function shift_uniform_epoch

  pure logical function state_is_finite(state)
    type(cartesian_state_t), intent(in) :: state

    state_is_finite = all(ieee_is_finite(state%position_m)) .and. &
                      all(ieee_is_finite(state%velocity_m_per_s))
  end function state_is_finite

  pure logical function kinematics_is_finite(kinematics)
    type(frame_kinematics_t), intent(in) :: kinematics

    kinematics_is_finite = &
        all(ieee_is_finite(kinematics%rotation)) .and. &
        all(ieee_is_finite(kinematics%rotation_rate))
  end function kinematics_is_finite

end module apsis_frame_service
