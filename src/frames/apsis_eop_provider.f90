module apsis_eop_provider
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use apsis_kinds, only: i32, r64
  use apsis_manifest_io, only: eop_manifest_is_complete, eop_manifest_t
  use apsis_status, only: operation_status_t, status_invalid_argument, &
                              status_invalid_data, status_missing_data, &
                              status_ok, status_outside_validity
  use apsis_time_types, only: epoch_t, time_scale_utc
  implicit none
  private

  real(r64), parameter :: mjd_zero = 2400000.5_r64
  real(r64), parameter :: seconds_per_day = 86400.0_r64
  real(r64), parameter :: maximum_eop_gap_days = 1.01_r64
  integer(i32), parameter, public :: eop_quality_missing = 0_i32
  integer(i32), parameter, public :: eop_quality_observed = 1_i32
  integer(i32), parameter, public :: eop_quality_final = 2_i32
  integer(i32), parameter, public :: eop_quality_predicted = 3_i32

  type, public :: eop_record_t
    real(r64) :: mjd_utc = 0.0_r64
    real(r64) :: xp_radians = 0.0_r64
    real(r64) :: yp_radians = 0.0_r64
    real(r64) :: dut1_seconds = 0.0_r64
    real(r64) :: tai_minus_utc_seconds = 0.0_r64
    real(r64) :: dx_radians = 0.0_r64
    real(r64) :: dy_radians = 0.0_r64
    real(r64) :: lod_seconds = 0.0_r64
    real(r64) :: xp_rate_rad_per_day = 0.0_r64
    real(r64) :: yp_rate_rad_per_day = 0.0_r64
    real(r64) :: xp_sigma_radians = 0.0_r64
    real(r64) :: yp_sigma_radians = 0.0_r64
    real(r64) :: dut1_sigma_seconds = 0.0_r64
    real(r64) :: dx_sigma_radians = 0.0_r64
    real(r64) :: dy_sigma_radians = 0.0_r64
    real(r64) :: xp_rate_sigma_rad_per_day = 0.0_r64
    real(r64) :: yp_rate_sigma_rad_per_day = 0.0_r64
    real(r64) :: lod_sigma_seconds = 0.0_r64
    logical :: has_pm_rates = .false.
    logical :: has_lod = .false.
    logical :: has_dx = .false.
    logical :: has_dy = .false.
    integer(i32) :: pm_quality = eop_quality_missing
    integer(i32) :: ut1_quality = eop_quality_missing
    integer(i32) :: cip_quality = eop_quality_missing
    integer(i32) :: lod_quality = eop_quality_missing
    logical :: predicted = .false.
  end type eop_record_t

  type, public :: eop_result_t
    type(eop_record_t) :: value
    type(operation_status_t) :: status
  end type eop_result_t

  type, public :: eop_rate_t
    real(r64) :: xp_rad_per_second = 0.0_r64
    real(r64) :: yp_rad_per_second = 0.0_r64
    real(r64) :: dx_rad_per_second = 0.0_r64
    real(r64) :: dy_rad_per_second = 0.0_r64
    logical :: has_pm_rates = .false.
    logical :: has_cip_rates = .false.
  end type eop_rate_t

  type, public :: eop_kinematic_result_t
    type(eop_record_t) :: value
    type(eop_rate_t) :: rate
    type(operation_status_t) :: status
    logical :: has_value = .false.
  end type eop_kinematic_result_t

  type, public :: eop_table_t
    type(eop_manifest_t) :: manifest
    type(eop_record_t), allocatable :: records(:)
  contains
    procedure :: interpolate => interpolate_eop
    procedure :: sample_kinematics => sample_eop_kinematics
    procedure :: validate => validate_eop_table
  end type eop_table_t

contains

  function validate_eop_table(self) result(status)
    class(eop_table_t), intent(in) :: self
    type(operation_status_t) :: status
    integer :: index

    if (.not. allocated(self%records)) then
      status%code = status_missing_data
      status%message = "EOP records are not allocated"
      return
    end if

    if (size(self%records) < 2) then
      status%code = status_missing_data
      status%message = "at least two EOP records are required"
      return
    end if

    if (.not. eop_manifest_is_complete(self%manifest)) then
      status%code = status_invalid_data
      status%message = "EOP manifest is incomplete"
      return
    end if

    if (trim(self%manifest%data%time_scale) /= "UTC") then
      status%code = status_invalid_data
      status%message = "EOP manifest time scale must be UTC"
      return
    end if

    do index = 1, size(self%records)
      if (.not. record_is_finite(self%records(index))) then
        status%code = status_invalid_data
        status%message = "EOP record contains a non-finite value"
        return
      end if
      if (.not. record_has_valid_quality(self%records(index))) then
        status%code = status_invalid_data
        status%message = "EOP record contains an invalid quality flag"
        return
      end if
      if (.not. record_has_consistent_availability(self%records(index))) then
        status%code = status_invalid_data
        status%message = "EOP record availability and quality disagree"
        return
      end if

      if (index > 1) then
        if (self%records(index)%mjd_utc <= &
            self%records(index - 1)%mjd_utc) then
          status%code = status_invalid_data
          status%message = "EOP epochs must be strictly increasing"
          return
        end if
        if (self%records(index)%mjd_utc - &
            self%records(index - 1)%mjd_utc > maximum_eop_gap_days) then
          status%code = status_invalid_data
          status%message = "EOP record gap exceeds interpolation policy"
          return
        end if
      end if
    end do

    if (abs(self%records(1)%mjd_utc - &
            self%manifest%data%valid_from_mjd) > 1.0e-9_r64 .or. &
        abs(self%records(size(self%records))%mjd_utc - &
            self%manifest%data%valid_until_mjd) > 1.0e-9_r64) then
      status%code = status_invalid_data
      status%message = "EOP records do not match manifest validity"
      return
    end if

    status%code = status_ok
    status%message = "ok"
  end function validate_eop_table

  function interpolate_eop(self, utc) result(result)
    class(eop_table_t), intent(in) :: self
    type(epoch_t), intent(in) :: utc
    type(eop_result_t) :: result
    type(operation_status_t) :: table_status
    real(r64) :: mjd
    real(r64) :: interpolated_dut1
    real(r64) :: interpolated_tai_minus_utc
    real(r64) :: query_tai_minus_utc
    real(r64) :: weight
    integer :: exact_index
    integer :: lower_index

    if (utc%scale /= time_scale_utc) then
      result%status%code = status_invalid_argument
      result%status%message = "EOP interpolation requires a UTC epoch"
      return
    end if

    table_status = self%validate()
    if (.not. table_status%is_ok()) then
      result%status = table_status
      return
    end if

    mjd = (utc%jd%part1 - mjd_zero) + utc%jd%part2
    if (.not. ieee_is_finite(mjd)) then
      result%status%code = status_invalid_argument
      result%status%message = "UTC epoch is not finite"
      return
    end if

    if (mjd < self%records(1)%mjd_utc .or. &
        mjd > self%records(size(self%records))%mjd_utc) then
      result%status%code = status_outside_validity
      result%status%message = "UTC epoch is outside EOP coverage"
      return
    end if

    if (mjd >= self%records(size(self%records))%mjd_utc) then
      result%value = self%records(size(self%records))
      result%status%code = status_ok
      result%status%message = "ok"
      return
    end if

    exact_index = find_exact_record(self%records, mjd)
    if (exact_index > 0) then
      result%value = self%records(exact_index)
      result%status%code = status_ok
      result%status%message = "ok"
      return
    end if

    lower_index = find_lower_record(self%records, mjd)
    weight = (mjd - self%records(lower_index)%mjd_utc) / &
             (self%records(lower_index + 1)%mjd_utc - &
              self%records(lower_index)%mjd_utc)

    result%value%mjd_utc = mjd
    result%value%xp_radians = linear_value( &
        self%records(lower_index)%xp_radians, &
        self%records(lower_index + 1)%xp_radians, weight)
    result%value%yp_radians = linear_value( &
        self%records(lower_index)%yp_radians, &
        self%records(lower_index + 1)%yp_radians, weight)

    ! UT1-UTC contains the opposite of every UTC leap-second step.  Interpolate
    ! the continuous UT1-TAI quantity and restore the stepwise TAI-UTC value
    ! applying at the query epoch.  EOP records are at UTC day boundaries, so
    ! a changed offset in the upper record becomes effective at that boundary.
    ! Evaluate the same UT1-TAI interpolation in a cancellation-resistant
    ! form.  Subtracting roughly 37 seconds at both endpoints and then adding
    ! it back loses several low bits of the sub-second DUT1 value.
    interpolated_dut1 = linear_value( &
        self%records(lower_index)%dut1_seconds, &
        self%records(lower_index + 1)%dut1_seconds, weight)
    interpolated_tai_minus_utc = linear_value( &
        self%records(lower_index)%tai_minus_utc_seconds, &
        self%records(lower_index + 1)%tai_minus_utc_seconds, weight)
    query_tai_minus_utc = &
        self%records(lower_index)%tai_minus_utc_seconds
    result%value%tai_minus_utc_seconds = query_tai_minus_utc
    result%value%dut1_seconds = interpolated_dut1 - &
        (interpolated_tai_minus_utc - query_tai_minus_utc)
    result%value%dx_radians = linear_value( &
        self%records(lower_index)%dx_radians, &
        self%records(lower_index + 1)%dx_radians, weight)
    result%value%dy_radians = linear_value( &
        self%records(lower_index)%dy_radians, &
        self%records(lower_index + 1)%dy_radians, weight)
    result%value%lod_seconds = linear_value( &
        self%records(lower_index)%lod_seconds, &
        self%records(lower_index + 1)%lod_seconds, weight)
    result%value%xp_rate_rad_per_day = linear_value( &
        self%records(lower_index)%xp_rate_rad_per_day, &
        self%records(lower_index + 1)%xp_rate_rad_per_day, weight)
    result%value%yp_rate_rad_per_day = linear_value( &
        self%records(lower_index)%yp_rate_rad_per_day, &
        self%records(lower_index + 1)%yp_rate_rad_per_day, weight)
    result%value%xp_sigma_radians = linear_value( &
        self%records(lower_index)%xp_sigma_radians, &
        self%records(lower_index + 1)%xp_sigma_radians, weight)
    result%value%yp_sigma_radians = linear_value( &
        self%records(lower_index)%yp_sigma_radians, &
        self%records(lower_index + 1)%yp_sigma_radians, weight)
    result%value%dut1_sigma_seconds = linear_value( &
        self%records(lower_index)%dut1_sigma_seconds, &
        self%records(lower_index + 1)%dut1_sigma_seconds, weight)
    result%value%dx_sigma_radians = linear_value( &
        self%records(lower_index)%dx_sigma_radians, &
        self%records(lower_index + 1)%dx_sigma_radians, weight)
    result%value%dy_sigma_radians = linear_value( &
        self%records(lower_index)%dy_sigma_radians, &
        self%records(lower_index + 1)%dy_sigma_radians, weight)
    result%value%xp_rate_sigma_rad_per_day = linear_value( &
        self%records(lower_index)%xp_rate_sigma_rad_per_day, &
        self%records(lower_index + 1)%xp_rate_sigma_rad_per_day, weight)
    result%value%yp_rate_sigma_rad_per_day = linear_value( &
        self%records(lower_index)%yp_rate_sigma_rad_per_day, &
        self%records(lower_index + 1)%yp_rate_sigma_rad_per_day, weight)
    result%value%lod_sigma_seconds = linear_value( &
        self%records(lower_index)%lod_sigma_seconds, &
        self%records(lower_index + 1)%lod_sigma_seconds, weight)
    result%value%has_pm_rates = &
        self%records(lower_index)%has_pm_rates .and. &
        self%records(lower_index + 1)%has_pm_rates
    result%value%has_lod = self%records(lower_index)%has_lod .and. &
                           self%records(lower_index + 1)%has_lod
    result%value%has_dx = self%records(lower_index)%has_dx .and. &
                          self%records(lower_index + 1)%has_dx
    result%value%has_dy = self%records(lower_index)%has_dy .and. &
                          self%records(lower_index + 1)%has_dy
    result%value%pm_quality = conservative_quality( &
        self%records(lower_index)%pm_quality, &
        self%records(lower_index + 1)%pm_quality)
    result%value%ut1_quality = conservative_quality( &
        self%records(lower_index)%ut1_quality, &
        self%records(lower_index + 1)%ut1_quality)
    result%value%cip_quality = conservative_quality( &
        self%records(lower_index)%cip_quality, &
        self%records(lower_index + 1)%cip_quality)
    result%value%lod_quality = conservative_quality( &
        self%records(lower_index)%lod_quality, &
        self%records(lower_index + 1)%lod_quality)
    result%value%predicted = self%records(lower_index)%predicted .or. &
                             self%records(lower_index + 1)%predicted
    result%status%code = status_ok
    result%status%message = "ok"
  end function interpolate_eop

  function sample_eop_kinematics(self, utc) result(result)
    class(eop_table_t), intent(in) :: self
    type(epoch_t), intent(in) :: utc
    type(eop_kinematic_result_t) :: result
    type(eop_result_t) :: interpolated
    real(r64) :: interval_seconds
    real(r64) :: mjd
    integer :: exact_index
    integer :: rate_first
    integer :: rate_last

    interpolated = self%interpolate(utc)
    if (.not. interpolated%status%is_ok()) then
      result%status = interpolated%status
      return
    end if
    result%value = interpolated%value
    mjd = interpolated%value%mjd_utc
    exact_index = find_exact_record(self%records, mjd)

    if (interpolated%value%has_pm_rates) then
      result%rate%xp_rad_per_second = &
          interpolated%value%xp_rate_rad_per_day / seconds_per_day
      result%rate%yp_rad_per_second = &
          interpolated%value%yp_rate_rad_per_day / seconds_per_day
      result%rate%has_pm_rates = .true.
    else
      call select_rate_interval(self%records, exact_index, mjd, &
                                .false., rate_first, rate_last)
      interval_seconds = elapsed_si_seconds( &
          self%records(rate_first), self%records(rate_last))
      if (.not. valid_rate_interval(interval_seconds)) then
        result%status%code = status_invalid_data
        result%status%message = "EOP rate interval is not positive and finite"
        return
      end if
      result%rate%xp_rad_per_second = &
          (self%records(rate_last)%xp_radians - &
           self%records(rate_first)%xp_radians) / interval_seconds
      result%rate%yp_rad_per_second = &
          (self%records(rate_last)%yp_radians - &
           self%records(rate_first)%yp_radians) / interval_seconds
      result%rate%has_pm_rates = .true.
    end if

    call select_rate_interval(self%records, exact_index, mjd, .true., &
                              rate_first, rate_last)
    if (rate_first > 0 .and. rate_last > rate_first) then
      interval_seconds = elapsed_si_seconds( &
          self%records(rate_first), self%records(rate_last))
      if (.not. valid_rate_interval(interval_seconds)) then
        result%status%code = status_invalid_data
        result%status%message = "CIP rate interval is not positive and finite"
        return
      end if
      result%rate%dx_rad_per_second = &
          (self%records(rate_last)%dx_radians - &
           self%records(rate_first)%dx_radians) / interval_seconds
      result%rate%dy_rad_per_second = &
          (self%records(rate_last)%dy_radians - &
           self%records(rate_first)%dy_radians) / interval_seconds
      result%rate%has_cip_rates = .true.
    end if
    if (.not. rates_are_finite(result%rate)) then
      result%status%code = status_invalid_data
      result%status%message = "derived EOP rate is not finite"
      return
    end if

    result%status%code = status_ok
    result%status%message = "ok"
    result%has_value = .true.
  end function sample_eop_kinematics

  pure logical function record_is_finite(record)
    type(eop_record_t), intent(in) :: record

    record_is_finite = ieee_is_finite(record%mjd_utc) .and. &
                       ieee_is_finite(record%xp_radians) .and. &
                       ieee_is_finite(record%yp_radians) .and. &
                       ieee_is_finite(record%dut1_seconds) .and. &
                       ieee_is_finite(record%tai_minus_utc_seconds) .and. &
                       ieee_is_finite(record%dx_radians) .and. &
                       ieee_is_finite(record%dy_radians) .and. &
                       ieee_is_finite(record%lod_seconds) .and. &
                       ieee_is_finite(record%xp_rate_rad_per_day) .and. &
                       ieee_is_finite(record%yp_rate_rad_per_day) .and. &
                       ieee_is_finite(record%xp_sigma_radians) .and. &
                       ieee_is_finite(record%yp_sigma_radians) .and. &
                       ieee_is_finite(record%dut1_sigma_seconds) .and. &
                       ieee_is_finite(record%dx_sigma_radians) .and. &
                       ieee_is_finite(record%dy_sigma_radians) .and. &
                       ieee_is_finite(record%xp_rate_sigma_rad_per_day) .and. &
                       ieee_is_finite(record%yp_rate_sigma_rad_per_day) .and. &
                       ieee_is_finite(record%lod_sigma_seconds)
  end function record_is_finite

  pure logical function record_has_valid_quality(record)
    type(eop_record_t), intent(in) :: record

    record_has_valid_quality = &
        record%pm_quality >= eop_quality_missing .and. &
        record%pm_quality <= eop_quality_predicted .and. &
        record%ut1_quality >= eop_quality_missing .and. &
        record%ut1_quality <= eop_quality_predicted .and. &
        record%cip_quality >= eop_quality_missing .and. &
        record%cip_quality <= eop_quality_predicted .and. &
        record%lod_quality >= eop_quality_missing .and. &
        record%lod_quality <= eop_quality_predicted
  end function record_has_valid_quality

  pure logical function record_has_consistent_availability(record)
    type(eop_record_t), intent(in) :: record
    logical :: has_predicted_component

    has_predicted_component = &
        record%pm_quality == eop_quality_predicted .or. &
        record%ut1_quality == eop_quality_predicted .or. &
        record%cip_quality == eop_quality_predicted .or. &
        record%lod_quality == eop_quality_predicted
    record_has_consistent_availability = &
        record%pm_quality /= eop_quality_missing .and. &
        record%ut1_quality /= eop_quality_missing .and. &
        (record%has_lod .eqv. &
         (record%lod_quality /= eop_quality_missing)) .and. &
        (record%has_dx .eqv. record%has_dy) .and. &
        (record%has_dx .eqv. &
         (record%cip_quality /= eop_quality_missing)) .and. &
        (record%predicted .eqv. has_predicted_component)
    if (.not. record_has_consistent_availability) return

    record_has_consistent_availability = &
        record%xp_sigma_radians >= 0.0_r64 .and. &
        record%yp_sigma_radians >= 0.0_r64 .and. &
        record%dut1_sigma_seconds >= 0.0_r64 .and. &
        record%dx_sigma_radians >= 0.0_r64 .and. &
        record%dy_sigma_radians >= 0.0_r64 .and. &
        record%xp_rate_sigma_rad_per_day >= 0.0_r64 .and. &
        record%yp_rate_sigma_rad_per_day >= 0.0_r64 .and. &
        record%lod_sigma_seconds >= 0.0_r64
    if (.not. record_has_consistent_availability) return

    if (.not. record%has_pm_rates) then
      record_has_consistent_availability = &
          record%xp_rate_rad_per_day == 0.0_r64 .and. &
          record%yp_rate_rad_per_day == 0.0_r64 .and. &
          record%xp_rate_sigma_rad_per_day == 0.0_r64 .and. &
          record%yp_rate_sigma_rad_per_day == 0.0_r64
      if (.not. record_has_consistent_availability) return
    end if

    if (.not. record%has_lod) then
      record_has_consistent_availability = &
          record%lod_seconds == 0.0_r64 .and. &
          record%lod_sigma_seconds == 0.0_r64
      if (.not. record_has_consistent_availability) return
    end if
    if (.not. record%has_dx) then
      record_has_consistent_availability = &
          record%dx_radians == 0.0_r64 .and. &
          record%dy_radians == 0.0_r64 .and. &
          record%dx_sigma_radians == 0.0_r64 .and. &
          record%dy_sigma_radians == 0.0_r64
    end if
  end function record_has_consistent_availability

  pure integer(i32) function conservative_quality(first, second)
    integer(i32), intent(in) :: first
    integer(i32), intent(in) :: second

    if (first == eop_quality_missing .or. &
        second == eop_quality_missing) then
      conservative_quality = eop_quality_missing
    else if (first == eop_quality_predicted .or. &
             second == eop_quality_predicted) then
      conservative_quality = eop_quality_predicted
    else if (first == eop_quality_observed .or. &
             second == eop_quality_observed) then
      conservative_quality = eop_quality_observed
    else
      conservative_quality = eop_quality_final
    end if
  end function conservative_quality

  pure integer function find_exact_record(records, mjd) result(index)
    type(eop_record_t), intent(in) :: records(:)
    real(r64), intent(in) :: mjd
    integer :: high
    integer :: low
    integer :: middle

    index = 0
    low = 1
    high = size(records)
    do while (low <= high)
      middle = (low + high) / 2
      if (abs(mjd - records(middle)%mjd_utc) <= 1.0e-12_r64) then
        index = middle
        return
      else if (mjd < records(middle)%mjd_utc) then
        high = middle - 1
      else
        low = middle + 1
      end if
    end do
  end function find_exact_record

  pure subroutine select_rate_interval(records, exact_index, mjd, &
                                       require_cip, first, last)
    type(eop_record_t), intent(in) :: records(:)
    integer, intent(in) :: exact_index
    real(r64), intent(in) :: mjd
    logical, intent(in) :: require_cip
    integer, intent(out) :: first
    integer, intent(out) :: last
    integer :: lower
    integer :: record_count

    record_count = size(records)
    first = 0
    last = 0
    if (exact_index == 0) then
      lower = find_lower_record(records, mjd)
      if (rate_interval_is_available(records, lower, lower + 1, &
                                     require_cip)) then
        first = lower
        last = lower + 1
      end if
      return
    end if

    if (exact_index > 1 .and. exact_index < record_count) then
      if (rate_interval_is_available(records, exact_index - 1, &
                                     exact_index + 1, require_cip)) then
        first = exact_index - 1
        last = exact_index + 1
        return
      end if
    end if
    if (exact_index > 1) then
      if (rate_interval_is_available(records, exact_index - 1, &
                                     exact_index, require_cip)) then
        first = exact_index - 1
        last = exact_index
        return
      end if
    end if
    if (exact_index < record_count) then
      if (rate_interval_is_available(records, exact_index, &
                                     exact_index + 1, require_cip)) then
        first = exact_index
        last = exact_index + 1
      end if
    end if
  end subroutine select_rate_interval

  pure logical function rate_interval_is_available(records, first, last, &
                                                    require_cip)
    type(eop_record_t), intent(in) :: records(:)
    integer, intent(in) :: first
    integer, intent(in) :: last
    logical, intent(in) :: require_cip

    rate_interval_is_available = first >= 1 .and. last <= size(records) .and. &
                                 last > first
    if (.not. rate_interval_is_available) return
    if (require_cip) then
      rate_interval_is_available = records(first)%has_dx .and. &
                                   records(first)%has_dy .and. &
                                   records(last)%has_dx .and. &
                                   records(last)%has_dy
    end if
  end function rate_interval_is_available

  pure real(r64) function elapsed_si_seconds(first, last)
    type(eop_record_t), intent(in) :: first
    type(eop_record_t), intent(in) :: last

    elapsed_si_seconds = (last%mjd_utc - first%mjd_utc) * &
                         seconds_per_day + &
                         (last%tai_minus_utc_seconds - &
                          first%tai_minus_utc_seconds)
  end function elapsed_si_seconds

  pure logical function valid_rate_interval(seconds)
    real(r64), intent(in) :: seconds

    valid_rate_interval = ieee_is_finite(seconds) .and. seconds > 0.0_r64
  end function valid_rate_interval

  pure logical function rates_are_finite(rate)
    type(eop_rate_t), intent(in) :: rate

    rates_are_finite = ieee_is_finite(rate%xp_rad_per_second) .and. &
                       ieee_is_finite(rate%yp_rad_per_second) .and. &
                       ieee_is_finite(rate%dx_rad_per_second) .and. &
                       ieee_is_finite(rate%dy_rad_per_second)
  end function rates_are_finite

  pure integer function find_lower_record(records, mjd) result(lower_index)
    type(eop_record_t), intent(in) :: records(:)
    real(r64), intent(in) :: mjd
    integer :: low
    integer :: high
    integer :: middle

    low = 1
    high = size(records) - 1
    do
      middle = (low + high) / 2
      if (mjd < records(middle)%mjd_utc) then
        high = middle - 1
      else if (mjd >= records(middle + 1)%mjd_utc) then
        low = middle + 1
      else
        lower_index = middle
        return
      end if
    end do
  end function find_lower_record

  pure real(r64) function linear_value(first, second, weight)
    real(r64), intent(in) :: first
    real(r64), intent(in) :: second
    real(r64), intent(in) :: weight

    linear_value = first + weight * (second - first)
  end function linear_value

end module apsis_eop_provider
