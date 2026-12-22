module apsis_time_service
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use apsis_fundamental_astronomy, only: fa_d2dtf, fa_dtdb, fa_dtf2d, &
                                              fa_taitt, fa_taiutc, &
                                              fa_tdbtcb, fa_tdbtt, &
                                              fa_tttai, fa_tttdb, &
                                              fa_utctai, fa_utcut1
  use apsis_kinds, only: i32, r64
  use apsis_leap_second_provider, only: &
      leap_second_provider_state
  use apsis_status, only: operation_status_t, status_invalid_argument, &
                              status_invalid_data, status_ok, &
                              status_missing_data, status_outside_validity
  use apsis_time_types, only: epoch_t, make_epoch, time_scale_tai, &
                                  time_scale_tcb, time_scale_tcg, &
                                  time_scale_tdb, time_scale_tt, &
                                  time_scale_ut1, time_scale_utc
  implicit none
  private

  real(r64), parameter :: iau_lb = 1.550519768e-8_r64
  real(r64), parameter :: iau_lg = 6.969290134e-10_r64

  type, public :: time_conversion_result_t
    type(epoch_t) :: epoch
    type(operation_status_t) :: status
    integer(i32) :: sofa_status = 0_i32
    logical :: has_value = .false.
  end type time_conversion_result_t

  type, public :: coordinate_time_rate_result_t
    !! Exact linear IAU definition rate for TT/TCG or TDB/TCB.
    integer(i32) :: source_scale = 0_i32
    integer(i32) :: target_scale = 0_i32
    real(r64) :: target_seconds_per_source_second = 0.0_r64
    type(operation_status_t) :: status
    logical :: has_value = .false.
  end type coordinate_time_rate_result_t

  type, public :: calendar_result_t
    integer(i32) :: year = 0_i32
    integer(i32) :: month = 0_i32
    integer(i32) :: day = 0_i32
    integer(i32) :: hour = 0_i32
    integer(i32) :: minute = 0_i32
    integer(i32) :: second = 0_i32
    integer(i32) :: fraction = 0_i32
    integer(i32) :: decimal_places = 0_i32
    type(operation_status_t) :: status
    integer(i32) :: sofa_status = 0_i32
    logical :: has_value = .false.
  end type calendar_result_t

  public :: relativistic_coordinate_time_rate
  public :: tdb_to_tcb
  public :: tai_to_tt
  public :: tai_to_utc
  public :: tdb_to_tt_geocentric
  public :: tt_to_tai
  public :: tt_to_tdb_geocentric
  public :: utc_from_calendar
  public :: utc_to_calendar
  public :: utc_to_tai
  public :: utc_to_ut1

contains

  function utc_from_calendar(year, month, day, hour, minute, second) &
      result(result)
    integer(i32), intent(in) :: year
    integer(i32), intent(in) :: month
    integer(i32), intent(in) :: day
    integer(i32), intent(in) :: hour
    integer(i32), intent(in) :: minute
    real(r64), intent(in) :: second
    type(time_conversion_result_t) :: result
    real(r64) :: part1
    real(r64) :: part2
    integer :: raw_status

    if (.not. leap_seconds_ready(result%status)) return
    call fa_dtf2d("UTC", int(year), int(month), int(day), int(hour), &
                  int(minute), second, part1, part2, raw_status)
    result%sofa_status = int(raw_status, i32)
    call map_sofa_status(result, raw_status)
    if (raw_status > 1) then
      result%status%code = status_invalid_data
      result%status%message = "SOFA rejected a UTC time after end of day"
    end if
    if (raw_status == 0) then
      result%epoch = make_epoch(part1, part2, time_scale_utc)
      result%has_value = .true.
    end if
  end function utc_from_calendar

  function utc_to_calendar(utc, decimal_places) result(result)
    type(epoch_t), intent(in) :: utc
    integer(i32), intent(in) :: decimal_places
    type(calendar_result_t) :: result
    integer :: raw_status
    integer :: year
    integer :: month
    integer :: day
    integer :: hmsf(4)

    if (utc%scale /= time_scale_utc) then
      result%status%code = status_invalid_argument
      result%status%message = "expected UTC input epoch"
      return
    end if

    if (decimal_places < 0_i32 .or. decimal_places > 9_i32) then
      result%status%code = status_invalid_argument
      result%status%message = "decimal places must be in [0,9]"
      return
    end if

    if (.not. leap_seconds_ready(result%status)) return
    call fa_d2dtf("UTC", int(decimal_places), utc%jd%part1, &
                  utc%jd%part2, year, month, day, hmsf, raw_status)
    result%sofa_status = int(raw_status, i32)
    call map_calendar_status(result, raw_status)
    if (raw_status == 0) then
      result%year = int(year, i32)
      result%month = int(month, i32)
      result%day = int(day, i32)
      result%hour = int(hmsf(1), i32)
      result%minute = int(hmsf(2), i32)
      result%second = int(hmsf(3), i32)
      result%fraction = int(hmsf(4), i32)
      result%decimal_places = decimal_places
      result%has_value = .true.
    end if
  end function utc_to_calendar

  function tai_to_tt(tai) result(result)
    type(epoch_t), intent(in) :: tai
    type(time_conversion_result_t) :: result
    real(r64) :: part1
    real(r64) :: part2
    integer :: raw_status

    if (tai%scale /= time_scale_tai) then
      call set_invalid_scale(result, "TAI")
      return
    end if

    call fa_taitt(tai%jd%part1, tai%jd%part2, part1, part2, raw_status)
    result%sofa_status = int(raw_status, i32)
    call map_sofa_status(result, raw_status)
    if (raw_status == 0) then
      result%epoch = make_epoch(part1, part2, time_scale_tt)
      result%has_value = .true.
    end if
  end function tai_to_tt

  function tai_to_utc(tai) result(result)
    type(epoch_t), intent(in) :: tai
    type(time_conversion_result_t) :: result
    real(r64) :: part1
    real(r64) :: part2
    integer :: raw_status

    if (tai%scale /= time_scale_tai) then
      call set_invalid_scale(result, "TAI")
      return
    end if

    if (.not. leap_seconds_ready(result%status)) return
    call fa_taiutc(tai%jd%part1, tai%jd%part2, part1, part2, raw_status)
    result%sofa_status = int(raw_status, i32)
    call map_sofa_status(result, raw_status)
    if (raw_status == 0) then
      result%epoch = make_epoch(part1, part2, time_scale_utc)
      result%has_value = .true.
    end if
  end function tai_to_utc

  function tt_to_tai(tt) result(result)
    type(epoch_t), intent(in) :: tt
    type(time_conversion_result_t) :: result
    real(r64) :: part1
    real(r64) :: part2
    integer :: raw_status

    if (tt%scale /= time_scale_tt) then
      call set_invalid_scale(result, "TT")
      return
    end if

    call fa_tttai(tt%jd%part1, tt%jd%part2, part1, part2, raw_status)
    result%sofa_status = int(raw_status, i32)
    call map_sofa_status(result, raw_status)
    if (raw_status == 0) then
      result%epoch = make_epoch(part1, part2, time_scale_tai)
      result%has_value = .true.
    end if
  end function tt_to_tai

  function tt_to_tdb_geocentric(tt) result(result)
    type(epoch_t), intent(in) :: tt
    type(time_conversion_result_t) :: result
    real(r64) :: dtr
    real(r64) :: part1
    real(r64) :: part2
    integer :: raw_status

    if (tt%scale /= time_scale_tt) then
      call set_invalid_scale(result, "TT")
      return
    end if

    if (.not. epoch_is_finite(tt)) then
      call set_nonfinite_epoch(result, "TT")
      return
    end if

    ! Supplying zero geocentric cylindrical coordinates removes the
    ! topocentric Moyer term from SOFA iau_DTDB.  SOFA documents that TT may
    ! be used as the date argument here with no practical loss of accuracy.
    dtr = fa_dtdb(tt%jd%part1, tt%jd%part2, 0.0_r64, 0.0_r64, &
                  0.0_r64, 0.0_r64)
    if (.not. ieee_is_finite(dtr)) then
      result%status%code = status_invalid_data
      result%status%message = "SOFA returned a non-finite TDB-TT model value"
      return
    end if

    call fa_tttdb(tt%jd%part1, tt%jd%part2, dtr, part1, part2, raw_status)
    result%sofa_status = int(raw_status, i32)
    call map_sofa_status(result, raw_status)
    if (raw_status == 0 .and. ieee_is_finite(part1) .and. &
        ieee_is_finite(part2)) then
      result%epoch = make_epoch(part1, part2, time_scale_tdb)
      result%has_value = .true.
    else if (raw_status == 0) then
      result%status%code = status_invalid_data
      result%status%message = "SOFA returned a non-finite TDB epoch"
    end if
  end function tt_to_tdb_geocentric

  function tdb_to_tt_geocentric(tdb) result(result)
    type(epoch_t), intent(in) :: tdb
    type(time_conversion_result_t) :: result
    real(r64) :: dtr
    real(r64) :: part1
    real(r64) :: part2
    integer :: raw_status

    if (tdb%scale /= time_scale_tdb) then
      call set_invalid_scale(result, "TDB")
      return
    end if

    if (.not. epoch_is_finite(tdb)) then
      call set_nonfinite_epoch(result, "TDB")
      return
    end if

    dtr = fa_dtdb(tdb%jd%part1, tdb%jd%part2, 0.0_r64, 0.0_r64, &
                  0.0_r64, 0.0_r64)
    if (.not. ieee_is_finite(dtr)) then
      result%status%code = status_invalid_data
      result%status%message = "SOFA returned a non-finite TDB-TT model value"
      return
    end if

    call fa_tdbtt(tdb%jd%part1, tdb%jd%part2, dtr, part1, part2, raw_status)
    result%sofa_status = int(raw_status, i32)
    call map_sofa_status(result, raw_status)
    if (raw_status == 0 .and. ieee_is_finite(part1) .and. &
        ieee_is_finite(part2)) then
      result%epoch = make_epoch(part1, part2, time_scale_tt)
      result%has_value = .true.
    else if (raw_status == 0) then
      result%status%code = status_invalid_data
      result%status%message = "SOFA returned a non-finite TT epoch"
    end if
  end function tdb_to_tt_geocentric

  function tdb_to_tcb(tdb) result(result)
    !! Canonical IAU 2006 linear TDB-to-TCB definition via SOFA.
    type(epoch_t), intent(in) :: tdb
    type(time_conversion_result_t) :: result
    real(r64) :: part1, part2
    integer :: raw_status

    if (tdb%scale /= time_scale_tdb) then
      call set_invalid_scale(result, "TDB")
      return
    end if
    if (.not. epoch_is_finite(tdb)) then
      call set_nonfinite_epoch(result, "TDB")
      return
    end if
    call fa_tdbtcb(tdb%jd%part1, tdb%jd%part2, part1, part2, raw_status)
    result%sofa_status = int(raw_status, i32)
    call map_sofa_status(result, raw_status)
    if (raw_status == 0 .and. ieee_is_finite(part1) .and. &
        ieee_is_finite(part2)) then
      result%epoch = make_epoch(part1, part2, time_scale_tcb)
      result%has_value = .true.
    else if (raw_status == 0) then
      result%status%code = status_invalid_data
      result%status%message = "SOFA returned a non-finite TCB epoch"
    end if
  end function tdb_to_tcb

  function relativistic_coordinate_time_rate(source_scale, target_scale) &
      result(result)
    !! Exact constant rates implied by IAU 2000 B1.9 and IAU 2006 B3.
    integer(i32), intent(in) :: source_scale, target_scale
    type(coordinate_time_rate_result_t) :: result

    result%source_scale = source_scale
    result%target_scale = target_scale
    select case (source_scale)
    case (time_scale_tcb)
      if (target_scale == time_scale_tdb) then
        result%target_seconds_per_source_second = 1.0_r64 - iau_lb
      else
        call fail_time_rate(result)
        return
      end if
    case (time_scale_tdb)
      if (target_scale == time_scale_tcb) then
        result%target_seconds_per_source_second = 1.0_r64 / &
            (1.0_r64 - iau_lb)
      else
        call fail_time_rate(result)
        return
      end if
    case (time_scale_tcg)
      if (target_scale == time_scale_tt) then
        result%target_seconds_per_source_second = 1.0_r64 - iau_lg
      else
        call fail_time_rate(result)
        return
      end if
    case (time_scale_tt)
      if (target_scale == time_scale_tcg) then
        result%target_seconds_per_source_second = 1.0_r64 / &
            (1.0_r64 - iau_lg)
      else
        call fail_time_rate(result)
        return
      end if
    case default
      call fail_time_rate(result)
      return
    end select
    result%status%code = status_ok
    result%status%message = "ok"
    result%has_value = .true.
  end function relativistic_coordinate_time_rate

  function utc_to_tai(utc) result(result)
    type(epoch_t), intent(in) :: utc
    type(time_conversion_result_t) :: result
    real(r64) :: part1
    real(r64) :: part2
    integer :: raw_status

    if (utc%scale /= time_scale_utc) then
      call set_invalid_scale(result, "UTC")
      return
    end if

    if (.not. leap_seconds_ready(result%status)) return
    call fa_utctai(utc%jd%part1, utc%jd%part2, part1, part2, raw_status)
    result%sofa_status = int(raw_status, i32)
    call map_sofa_status(result, raw_status)
    if (raw_status == 0) then
      result%epoch = make_epoch(part1, part2, time_scale_tai)
      result%has_value = .true.
    end if
  end function utc_to_tai

  function utc_to_ut1(utc, dut1_seconds) result(result)
    type(epoch_t), intent(in) :: utc
    real(r64), intent(in) :: dut1_seconds
    type(time_conversion_result_t) :: result
    real(r64) :: part1
    real(r64) :: part2
    integer :: raw_status

    if (utc%scale /= time_scale_utc) then
      call set_invalid_scale(result, "UTC")
      return
    end if

    if (.not. leap_seconds_ready(result%status)) return
    call fa_utcut1(utc%jd%part1, utc%jd%part2, dut1_seconds, &
                   part1, part2, raw_status)
    result%sofa_status = int(raw_status, i32)
    call map_sofa_status(result, raw_status)
    if (raw_status == 0) then
      result%epoch = make_epoch(part1, part2, time_scale_ut1)
      result%has_value = .true.
    end if
  end function utc_to_ut1

  subroutine set_invalid_scale(result, expected)
    type(time_conversion_result_t), intent(out) :: result
    character(len=*), intent(in) :: expected

    result%status%code = status_invalid_argument
    result%status%message = "expected " // expected // " input epoch"
  end subroutine set_invalid_scale

  subroutine set_nonfinite_epoch(result, expected)
    type(time_conversion_result_t), intent(out) :: result
    character(len=*), intent(in) :: expected

    result%status%code = status_invalid_argument
    result%status%message = expected // " epoch components must be finite"
  end subroutine set_nonfinite_epoch

  subroutine fail_time_rate(result)
    type(coordinate_time_rate_result_t), intent(inout) :: result

    result%target_seconds_per_source_second = 0.0_r64
    result%status%code = status_invalid_argument
    result%status%message = &
        "only TCB-to-TDB, TDB-to-TCB, TCG-to-TT, and TT-to-TCG rates are defined"
    result%has_value = .false.
  end subroutine fail_time_rate

  pure logical function epoch_is_finite(epoch)
    type(epoch_t), intent(in) :: epoch

    epoch_is_finite = ieee_is_finite(epoch%jd%part1) .and. &
                      ieee_is_finite(epoch%jd%part2)
  end function epoch_is_finite

  function leap_seconds_ready(status) result(ready)
    type(operation_status_t), intent(out) :: status
    logical :: ready
    logical :: configured
    real(r64) :: valid_from
    real(r64) :: valid_until
    character(len=64) :: sha256

    call leap_second_provider_state(configured, valid_from, valid_until, &
                                    sha256)
    ready = configured
    if (ready) then
      status%code = status_ok
      status%message = "ok"
    else
      status%code = status_missing_data
      status%message = &
          "leap-second provider must be initialized before UTC operations"
    end if
  end function leap_seconds_ready

  subroutine map_sofa_status(result, raw_status)
    type(time_conversion_result_t), intent(inout) :: result
    integer, intent(in) :: raw_status

    if (raw_status == 0) then
      result%status%code = status_ok
      result%status%message = "ok"
    else if (raw_status > 0) then
      result%status%code = status_outside_validity
      result%status%message = "SOFA warning status"
    else
      result%status%code = status_invalid_data
      result%status%message = "SOFA rejected the supplied epoch"
    end if
  end subroutine map_sofa_status

  subroutine map_calendar_status(result, raw_status)
    type(calendar_result_t), intent(inout) :: result
    integer, intent(in) :: raw_status

    result%sofa_status = int(raw_status, i32)
    if (raw_status == 0) then
      result%status%code = status_ok
      result%status%message = "ok"
    else if (raw_status > 0) then
      result%status%code = status_outside_validity
      result%status%message = "SOFA warning status"
    else
      result%status%code = status_invalid_data
      result%status%message = "SOFA rejected the supplied UTC epoch"
    end if
  end subroutine map_calendar_status

end module apsis_time_service
