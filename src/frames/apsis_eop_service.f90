module apsis_eop_service
  use apsis_eop_provider, only: eop_kinematic_result_t, eop_rate_t, &
                                    eop_record_t, eop_result_t, eop_table_t
  use apsis_kinds, only: i32, r64
  use apsis_leap_second_provider, only: leap_second_provider_state
  use apsis_manifest_io, only: eop_correction_included, &
                                   eop_correction_removed
  use apsis_status, only: operation_status_t, status_invalid_argument, &
                              status_invalid_data, status_missing_data, &
                              status_ok
  use apsis_subdaily_eop, only: iers2010_ocean_tide_eop, &
                                    subdaily_eop_correction_t, &
                                    subdaily_eop_result_t
  use apsis_tidal_eop, only: iers2010_axial_libration, &
                                 iers2010_polar_motion_libration, &
                                 iers2010_zonal_tide, zonal_tide_result_t
  use apsis_time_service, only: tai_to_tt, time_conversion_result_t, &
                                    utc_to_tai, utc_to_ut1
  use apsis_time_types, only: epoch_t, time_scale_utc
  implicit none
  private

  real(r64), parameter :: jd_minus_mjd = 2400000.5_r64
  real(r64), parameter :: seconds_per_day = 86400.0_r64
  real(r64), parameter :: tt_minus_tai_seconds = 32.184_r64
  real(r64), parameter :: model_rate_step_days = 0.5_r64 / seconds_per_day
  real(r64), parameter :: exact_epoch_tolerance_days = 1.0e-12_r64

  type :: correction_families_t
    type(subdaily_eop_correction_t) :: ocean
    type(subdaily_eop_correction_t) :: polar_libration
    type(subdaily_eop_correction_t) :: axial_libration
    type(subdaily_eop_correction_t) :: zonal
  end type correction_families_t

  type :: correction_families_result_t
    type(correction_families_t) :: value
    type(operation_status_t) :: status
    logical :: has_value = .false.
  end type correction_families_result_t

  type, public :: corrected_eop_result_t
    type(eop_record_t) :: value
    type(eop_rate_t) :: rate
    type(epoch_t) :: tt
    type(epoch_t) :: ut1
    type(operation_status_t) :: status
    logical :: has_value = .false.
    logical :: has_rate = .false.
  end type corrected_eop_result_t

  public :: corrected_eop_at_utc
  public :: corrected_eop_kinematics_at_utc

contains

  function corrected_eop_at_utc(utc, eop_table) result(result)
    type(epoch_t), intent(in) :: utc
    type(eop_table_t), intent(in) :: eop_table
    type(corrected_eop_result_t) :: result

    result = corrected_eop_core(utc, eop_table, .false.)
  end function corrected_eop_at_utc

  function corrected_eop_kinematics_at_utc(utc, eop_table) result(result)
    type(epoch_t), intent(in) :: utc
    type(eop_table_t), intent(in) :: eop_table
    type(corrected_eop_result_t) :: result

    result = corrected_eop_core(utc, eop_table, .true.)
  end function corrected_eop_kinematics_at_utc

  function corrected_eop_core(utc, eop_table, require_rate) result(result)
    type(epoch_t), intent(in) :: utc
    type(eop_table_t), intent(in) :: eop_table
    logical, intent(in) :: require_rate
    type(corrected_eop_result_t) :: result
    type(eop_result_t) :: interpolated
    type(eop_kinematic_result_t) :: sampled
    type(time_conversion_result_t) :: tai
    type(time_conversion_result_t) :: tt
    type(time_conversion_result_t) :: ut1
    type(correction_families_result_t) :: query_corrections
    type(correction_families_result_t) :: lower_corrections
    type(correction_families_result_t) :: upper_corrections
    character(len=64) :: leap_second_sha256
    logical :: leap_seconds_configured
    real(r64) :: leap_valid_from
    real(r64) :: leap_valid_until
    real(r64) :: mjd_tt
    real(r64) :: weight
    integer :: lower_index

    if (utc%scale /= time_scale_utc) then
      call fail(result, status_invalid_argument, &
                "corrected EOP sampling requires a UTC epoch")
      return
    end if

    call leap_second_provider_state(leap_seconds_configured, leap_valid_from, &
                                    leap_valid_until, leap_second_sha256)
    if (.not. leap_seconds_configured) then
      call fail(result, status_missing_data, &
                "leap-second provider must be initialized before EOP sampling")
      return
    end if
    if (.not. allocated(eop_table%manifest%leap_second_sha256)) then
      call fail(result, status_invalid_data, &
                "EOP manifest has no leap-second provenance")
      return
    end if
    if (leap_second_sha256 /= eop_table%manifest%leap_second_sha256) then
      call fail(result, status_invalid_data, &
                "EOP and active leap-second provenance differ")
      return
    end if

    if (require_rate) then
      sampled = eop_table%sample_kinematics(utc)
      if (.not. sampled%has_value) then
        result%status = sampled%status
        return
      end if
      result%value = sampled%value
      result%rate = sampled%rate
    else
      interpolated = eop_table%interpolate(utc)
      if (.not. interpolated%status%is_ok()) then
        result%status = interpolated%status
        return
      end if
      result%value = interpolated%value
    end if

    tai = utc_to_tai(utc)
    if (.not. tai%has_value) then
      result%status = tai%status
      return
    end if
    tt = tai_to_tt(tai%epoch)
    if (.not. tt%has_value) then
      result%status = tt%status
      return
    end if
    mjd_tt = tt%epoch%jd%part1 - jd_minus_mjd + tt%epoch%jd%part2

    call interpolation_context(eop_table%records, result%value%mjd_utc, &
                               lower_index, weight)
    query_corrections = evaluate_correction_families( &
        result%value%mjd_utc, mjd_tt)
    if (.not. query_corrections%has_value) then
      result%status = query_corrections%status
      return
    end if
    lower_corrections = evaluate_correction_families( &
        eop_table%records(lower_index)%mjd_utc, &
        record_mjd_tt(eop_table%records(lower_index)))
    if (.not. lower_corrections%has_value) then
      result%status = lower_corrections%status
      return
    end if
    upper_corrections = evaluate_correction_families( &
        eop_table%records(lower_index + 1)%mjd_utc, &
        record_mjd_tt(eop_table%records(lower_index + 1)))
    if (.not. upper_corrections%has_value) then
      result%status = upper_corrections%status
      return
    end if

    if (.not. correct_record(result%value, query_corrections%value, &
        lower_corrections%value, upper_corrections%value, weight, &
        eop_table)) then
      call fail(result, status_invalid_data, &
                "EOP correction-family state is unsupported")
      return
    end if
    if (require_rate) then
      if (result%value%has_pm_rates) then
        result%rate%xp_rad_per_second = &
            result%value%xp_rate_rad_per_day / seconds_per_day
        result%rate%yp_rad_per_second = &
            result%value%yp_rate_rad_per_day / seconds_per_day
      else
        if (.not. correct_derived_pm_rate( &
            result%rate, result%value%mjd_utc, &
            query_corrections%value, eop_table)) then
          call fail(result, status_invalid_data, &
                    "EOP rate correction-family state is unsupported")
          return
        end if
      end if
      result%has_rate = .true.
    end if

    ut1 = utc_to_ut1(utc, result%value%dut1_seconds)
    if (.not. ut1%has_value) then
      result%status = ut1%status
      return
    end if

    result%tt = tt%epoch
    result%ut1 = ut1%epoch
    result%status%code = status_ok
    result%status%message = "ok"
    result%has_value = .true.
  end function corrected_eop_core

  function evaluate_correction_families(mjd_utc, mjd_tt) result(result)
    real(r64), intent(in) :: mjd_utc
    real(r64), intent(in) :: mjd_tt
    type(correction_families_result_t) :: result
    type(subdaily_eop_result_t) :: ocean
    type(zonal_tide_result_t) :: zonal
    real(r64) :: polar(2)
    real(r64) :: polar_minus(2)
    real(r64) :: polar_plus(2)
    real(r64) :: axial(2)

    ocean = iers2010_ocean_tide_eop(mjd_utc)
    if (.not. ocean%has_value) then
      result%status = ocean%status
      return
    end if
    result%value%ocean = ocean%value

    polar = iers2010_polar_motion_libration(mjd_utc)
    polar_minus = iers2010_polar_motion_libration( &
        mjd_utc - model_rate_step_days)
    polar_plus = iers2010_polar_motion_libration( &
        mjd_utc + model_rate_step_days)
    result%value%polar_libration%xp_radians = polar(1)
    result%value%polar_libration%yp_radians = polar(2)
    result%value%polar_libration%xp_rate_rad_per_second = &
        (polar_plus(1) - polar_minus(1)) / &
        (2.0_r64 * model_rate_step_days * seconds_per_day)
    result%value%polar_libration%yp_rate_rad_per_second = &
        (polar_plus(2) - polar_minus(2)) / &
        (2.0_r64 * model_rate_step_days * seconds_per_day)

    axial = iers2010_axial_libration(mjd_utc)
    result%value%axial_libration%dut1_seconds = axial(1)
    result%value%axial_libration%lod_seconds = axial(2)

    zonal = iers2010_zonal_tide(mjd_tt)
    result%value%zonal%dut1_seconds = zonal%dut1_seconds
    result%value%zonal%lod_seconds = zonal%lod_seconds

    result%status%code = status_ok
    result%status%message = "ok"
    result%has_value = .true.
  end function evaluate_correction_families

  logical function correct_record( &
      record, query, lower, upper, weight, eop_table) result(succeeded)
    type(eop_record_t), intent(inout) :: record
    type(correction_families_t), intent(in) :: query
    type(correction_families_t), intent(in) :: lower
    type(correction_families_t), intent(in) :: upper
    real(r64), intent(in) :: weight
    type(eop_table_t), intent(in) :: eop_table

    succeeded = apply_family_to_record( &
        record, query%ocean, lower%ocean, upper%ocean, weight, &
        eop_table%manifest%ocean_tide_eop_state)
    if (.not. succeeded) return
    succeeded = apply_family_to_record( &
        record, query%polar_libration, lower%polar_libration, &
        upper%polar_libration, weight, &
        eop_table%manifest%polar_libration_eop_state)
    if (.not. succeeded) return
    succeeded = apply_family_to_record( &
        record, query%axial_libration, lower%axial_libration, &
        upper%axial_libration, weight, &
        eop_table%manifest%axial_libration_eop_state)
    if (.not. succeeded) return
    succeeded = apply_family_to_record( &
        record, query%zonal, lower%zonal, upper%zonal, weight, &
        eop_table%manifest%zonal_tide_eop_state)
  end function correct_record

  logical function apply_family_to_record( &
      record, query, lower, upper, weight, state) result(succeeded)
    type(eop_record_t), intent(inout) :: record
    type(subdaily_eop_correction_t), intent(in) :: query
    type(subdaily_eop_correction_t), intent(in) :: lower
    type(subdaily_eop_correction_t), intent(in) :: upper
    real(r64), intent(in) :: weight
    character(len=*), intent(in) :: state
    type(subdaily_eop_correction_t) :: correction

    select case (trim(state))
    case (eop_correction_removed)
      correction = query
    case (eop_correction_included)
      correction = interpolation_residual(query, lower, upper, weight)
    case default
      succeeded = .false.
      return
    end select
    call add_correction_to_record(record, correction)
    succeeded = .true.
  end function apply_family_to_record

  pure function interpolation_residual(query, lower, upper, weight) &
      result(residual)
    type(subdaily_eop_correction_t), intent(in) :: query
    type(subdaily_eop_correction_t), intent(in) :: lower
    type(subdaily_eop_correction_t), intent(in) :: upper
    real(r64), intent(in) :: weight
    type(subdaily_eop_correction_t) :: residual

    residual%xp_radians = query%xp_radians - &
        linear_value(lower%xp_radians, upper%xp_radians, weight)
    residual%yp_radians = query%yp_radians - &
        linear_value(lower%yp_radians, upper%yp_radians, weight)
    residual%dut1_seconds = query%dut1_seconds - &
        linear_value(lower%dut1_seconds, upper%dut1_seconds, weight)
    residual%lod_seconds = query%lod_seconds - &
        linear_value(lower%lod_seconds, upper%lod_seconds, weight)
    residual%xp_rate_rad_per_second = query%xp_rate_rad_per_second - &
        linear_value(lower%xp_rate_rad_per_second, &
                     upper%xp_rate_rad_per_second, weight)
    residual%yp_rate_rad_per_second = query%yp_rate_rad_per_second - &
        linear_value(lower%yp_rate_rad_per_second, &
                     upper%yp_rate_rad_per_second, weight)
    residual%dut1_rate_seconds_per_second = &
        query%dut1_rate_seconds_per_second - &
        linear_value(lower%dut1_rate_seconds_per_second, &
                     upper%dut1_rate_seconds_per_second, weight)
  end function interpolation_residual

  pure subroutine add_correction_to_record(record, correction)
    type(eop_record_t), intent(inout) :: record
    type(subdaily_eop_correction_t), intent(in) :: correction

    record%xp_radians = record%xp_radians + correction%xp_radians
    record%yp_radians = record%yp_radians + correction%yp_radians
    record%dut1_seconds = record%dut1_seconds + correction%dut1_seconds
    if (record%has_lod) then
      record%lod_seconds = record%lod_seconds + correction%lod_seconds
    end if
    if (record%has_pm_rates) then
      record%xp_rate_rad_per_day = record%xp_rate_rad_per_day + &
          correction%xp_rate_rad_per_second * seconds_per_day
      record%yp_rate_rad_per_day = record%yp_rate_rad_per_day + &
          correction%yp_rate_rad_per_second * seconds_per_day
    end if
  end subroutine add_correction_to_record

  logical function correct_derived_pm_rate( &
      rate, mjd_utc, query, eop_table) result(succeeded)
    type(eop_rate_t), intent(inout) :: rate
    real(r64), intent(in) :: mjd_utc
    type(correction_families_t), intent(in) :: query
    type(eop_table_t), intent(in) :: eop_table
    type(correction_families_result_t) :: first
    type(correction_families_result_t) :: last
    real(r64) :: interval_seconds
    integer :: first_index
    integer :: last_index

    call rate_interval(eop_table%records, mjd_utc, first_index, last_index)
    interval_seconds = elapsed_si_seconds( &
        eop_table%records(first_index), eop_table%records(last_index))
    first = evaluate_correction_families( &
        eop_table%records(first_index)%mjd_utc, &
        record_mjd_tt(eop_table%records(first_index)))
    last = evaluate_correction_families( &
        eop_table%records(last_index)%mjd_utc, &
        record_mjd_tt(eop_table%records(last_index)))
    if (.not. first%has_value .or. .not. last%has_value) then
      succeeded = .false.
      return
    end if

    succeeded = apply_family_to_derived_rate( &
        rate, query%ocean, first%value%ocean, last%value%ocean, &
        interval_seconds, eop_table%manifest%ocean_tide_eop_state)
    if (.not. succeeded) return
    succeeded = apply_family_to_derived_rate( &
        rate, query%polar_libration, first%value%polar_libration, &
        last%value%polar_libration, interval_seconds, &
        eop_table%manifest%polar_libration_eop_state)
  end function correct_derived_pm_rate

  logical function apply_family_to_derived_rate( &
      rate, query, first, last, interval_seconds, state) result(succeeded)
    type(eop_rate_t), intent(inout) :: rate
    type(subdaily_eop_correction_t), intent(in) :: query
    type(subdaily_eop_correction_t), intent(in) :: first
    type(subdaily_eop_correction_t), intent(in) :: last
    real(r64), intent(in) :: interval_seconds
    character(len=*), intent(in) :: state
    real(r64) :: xp_adjustment
    real(r64) :: yp_adjustment

    select case (trim(state))
    case (eop_correction_removed)
      xp_adjustment = query%xp_rate_rad_per_second
      yp_adjustment = query%yp_rate_rad_per_second
    case (eop_correction_included)
      xp_adjustment = query%xp_rate_rad_per_second - &
          (last%xp_radians - first%xp_radians) / interval_seconds
      yp_adjustment = query%yp_rate_rad_per_second - &
          (last%yp_radians - first%yp_radians) / interval_seconds
    case default
      succeeded = .false.
      return
    end select
    rate%xp_rad_per_second = rate%xp_rad_per_second + xp_adjustment
    rate%yp_rad_per_second = rate%yp_rad_per_second + yp_adjustment
    succeeded = .true.
  end function apply_family_to_derived_rate

  pure subroutine interpolation_context(records, mjd, lower_index, weight)
    type(eop_record_t), intent(in) :: records(:)
    real(r64), intent(in) :: mjd
    integer, intent(out) :: lower_index
    real(r64), intent(out) :: weight
    integer :: high
    integer :: low
    integer :: middle

    if (mjd >= records(size(records))%mjd_utc - &
        exact_epoch_tolerance_days) then
      lower_index = size(records) - 1
    else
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
          exit
        end if
      end do
    end if
    weight = (mjd - records(lower_index)%mjd_utc) / &
        (records(lower_index + 1)%mjd_utc - records(lower_index)%mjd_utc)
  end subroutine interpolation_context

  pure subroutine rate_interval(records, mjd, first_index, last_index)
    type(eop_record_t), intent(in) :: records(:)
    real(r64), intent(in) :: mjd
    integer, intent(out) :: first_index
    integer, intent(out) :: last_index
    integer :: exact_index
    integer :: lower_index
    real(r64) :: unused_weight

    exact_index = find_exact_record(records, mjd)
    if (exact_index == 0) then
      call interpolation_context(records, mjd, lower_index, unused_weight)
      first_index = lower_index
      last_index = lower_index + 1
    else if (exact_index > 1 .and. exact_index < size(records)) then
      first_index = exact_index - 1
      last_index = exact_index + 1
    else if (exact_index == 1) then
      first_index = 1
      last_index = 2
    else
      first_index = size(records) - 1
      last_index = size(records)
    end if
  end subroutine rate_interval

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
      if (abs(mjd - records(middle)%mjd_utc) <= &
          exact_epoch_tolerance_days) then
        index = middle
        return
      else if (mjd < records(middle)%mjd_utc) then
        high = middle - 1
      else
        low = middle + 1
      end if
    end do
  end function find_exact_record

  pure real(r64) function record_mjd_tt(record)
    type(eop_record_t), intent(in) :: record

    record_mjd_tt = record%mjd_utc + &
        (record%tai_minus_utc_seconds + tt_minus_tai_seconds) / &
        seconds_per_day
  end function record_mjd_tt

  pure real(r64) function elapsed_si_seconds(first, last)
    type(eop_record_t), intent(in) :: first
    type(eop_record_t), intent(in) :: last

    elapsed_si_seconds = (last%mjd_utc - first%mjd_utc) * &
        seconds_per_day + &
        (last%tai_minus_utc_seconds - first%tai_minus_utc_seconds)
  end function elapsed_si_seconds

  pure real(r64) function linear_value(first, second, weight)
    real(r64), intent(in) :: first
    real(r64), intent(in) :: second
    real(r64), intent(in) :: weight

    linear_value = first + weight * (second - first)
  end function linear_value

  subroutine fail(result, code, message)
    type(corrected_eop_result_t), intent(inout) :: result
    integer(i32), intent(in) :: code
    character(len=*), intent(in) :: message

    result%status%code = code
    result%status%message = message
    result%has_value = .false.
    result%has_rate = .false.
  end subroutine fail

end module apsis_eop_service
