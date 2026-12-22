module apsis_station_service
  use apsis_kinds, only: i32, r64
  use apsis_station_types, only: station_catalog_t, station_estimate_t, &
      station_quality_catalog_velocity, station_segment_t, station_state_result_t
  use apsis_status, only: status_invalid_argument, status_invalid_data, &
      status_missing_data, status_ok, status_outside_validity
  use apsis_time_types, only: epoch_t, time_scale_tt
  implicit none
  private

  real(r64), parameter :: seconds_per_day = 86400.0_r64

  public :: station_state_at_tt

contains

  function station_state_at_tt(catalog, code, point, epoch_tt) result(result)
    type(station_catalog_t), intent(in) :: catalog
    character(len=*), intent(in) :: code, point
    type(epoch_t), intent(in) :: epoch_tt
    type(station_state_result_t) :: result
    type(station_estimate_t) :: estimate
    real(r64) :: elapsed_seconds
    integer :: i, segment_index, matches, estimate_index

    if (len_trim(code) /= 4 .or. len_trim(point) == 0 .or. epoch_tt%scale /= time_scale_tt) then
      call fail(result, status_invalid_argument, "invalid station identifier or epoch scale")
      return
    end if
    if (.not. allocated(catalog%estimates) .or. .not. allocated(catalog%segments)) then
      call fail(result, status_missing_data, "station catalog is not loaded")
      return
    end if

    matches = 0
    segment_index = 0
    do i = 1, size(catalog%segments)
      if (catalog%segments(i)%code /= code .or. catalog%segments(i)%point /= point) cycle
      if (.not. contains_epoch(catalog%segments(i), epoch_tt)) cycle
      matches = matches + 1
      segment_index = i
    end do
    if (matches /= 1) then
      call fail(result, merge(status_outside_validity, status_invalid_data, matches == 0), &
          "no unique station solution valid at requested epoch")
      return
    end if

    estimate_index = catalog%segments(segment_index)%estimate_index
    if (estimate_index < 1 .or. estimate_index > size(catalog%estimates)) then
      call fail(result, status_missing_data, "selected station segment has no coordinate estimate")
      return
    end if
    estimate = catalog%estimates(estimate_index)
    if (.not. estimate%has_catalog_velocity) then
      call fail(result, status_missing_data, "station catalog velocity is absent")
      return
    end if

    elapsed_seconds = epoch_difference_days(epoch_tt, estimate%reference_tt) * seconds_per_day
    result%velocity_m_per_s = estimate%velocity_m_per_s
    result%velocity_quality = station_quality_catalog_velocity
    result%vertical_velocity_modeled = .true.
    result%position_m = estimate%position_m + elapsed_seconds * result%velocity_m_per_s
    result%solution = estimate%solution
    result%domes = estimate%domes
    if (estimate%has_observation_span) then
      result%outside_observation_span = &
          epoch_difference_days(epoch_tt, estimate%observation_start_tt) < 0.0_r64 .or. &
          epoch_difference_days(epoch_tt, estimate%observation_end_tt) > 0.0_r64
    end if
    result%status%code = status_ok
    result%status%message = "ok"
    result%has_value = .true.
  end function station_state_at_tt

  pure logical function contains_epoch(segment, epoch_tt)
    type(station_segment_t), intent(in) :: segment
    type(epoch_t), intent(in) :: epoch_tt

    contains_epoch = .true.
    if (.not. segment%open_start) &
        contains_epoch = epoch_difference_days(epoch_tt, segment%start_tt) >= 0.0_r64
    if (contains_epoch .and. .not. segment%open_end) &
        contains_epoch = epoch_difference_days(epoch_tt, segment%end_tt) < 0.0_r64
  end function contains_epoch

  pure real(r64) function epoch_difference_days(left, right)
    type(epoch_t), intent(in) :: left, right
    epoch_difference_days = (left%jd%part1 - right%jd%part1) + (left%jd%part2 - right%jd%part2)
  end function epoch_difference_days

  subroutine fail(result, code, message)
    type(station_state_result_t), intent(inout) :: result
    integer(i32), intent(in) :: code
    character(len=*), intent(in) :: message
    result%status%code = code
    result%status%message = message
    result%has_value = .false.
  end subroutine fail

end module apsis_station_service
