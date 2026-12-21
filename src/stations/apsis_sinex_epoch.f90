module apsis_sinex_epoch
  use apsis_kinds, only: i32, r64
  use apsis_status, only: operation_status_t, status_invalid_data, status_ok
  use apsis_time_service, only: tai_to_tt, time_conversion_result_t, &
                                    utc_from_calendar, utc_to_tai
  use apsis_time_types, only: epoch_t
  implicit none
  private

  type, public :: sinex_epoch_result_t
    type(epoch_t) :: utc
    type(epoch_t) :: tt
    type(operation_status_t) :: status
    logical :: has_value = .false.
    logical :: open_bound = .false.
  end type sinex_epoch_result_t

  public :: parse_sinex_epoch

contains

  function parse_sinex_epoch(text, allow_open_bound) result(result)
    character(len=*), intent(in) :: text
    logical, intent(in) :: allow_open_bound
    type(sinex_epoch_result_t) :: result
    type(time_conversion_result_t) :: converted
    integer :: year2
    integer :: year
    integer :: day_of_year
    integer :: seconds_of_day
    integer :: month
    integer :: day
    integer :: hour
    integer :: minute
    integer :: second
    integer :: io_status

    if (.not. valid_syntax(text)) then
      call fail(result, "invalid SINEX epoch syntax")
      return
    end if
    read(text(1:2), "(I2)", iostat=io_status) year2
    if (io_status /= 0) then
      call fail(result, "invalid SINEX year")
      return
    end if
    read(text(4:6), "(I3)", iostat=io_status) day_of_year
    if (io_status /= 0) then
      call fail(result, "invalid SINEX day of year")
      return
    end if
    read(text(8:12), "(I5)", iostat=io_status) seconds_of_day
    if (io_status /= 0) then
      call fail(result, "invalid SINEX seconds of day")
      return
    end if

    if (year2 == 0 .and. day_of_year == 0 .and. seconds_of_day == 0) then
      if (.not. allow_open_bound) then
        call fail(result, "open SINEX epoch is not allowed here")
        return
      end if
      result%status%code = status_ok
      result%status%message = "ok"
      result%open_bound = .true.
      return
    end if

    if (year2 <= 50) then
      year = 2000 + year2
    else
      year = 1900 + year2
    end if
    if (day_of_year < 1 .or. day_of_year > days_in_year(year)) then
      call fail(result, "SINEX day of year is outside calendar year")
      return
    end if
    if (seconds_of_day < 0 .or. seconds_of_day >= 86400) then
      call fail(result, "SINEX seconds of day is outside [0,86400)")
      return
    end if

    call month_day_from_doy(year, day_of_year, month, day)
    hour = seconds_of_day / 3600
    minute = mod(seconds_of_day, 3600) / 60
    second = mod(seconds_of_day, 60)
    converted = utc_from_calendar(int(year, i32), int(month, i32), &
        int(day, i32), int(hour, i32), int(minute, i32), real(second, r64))
    if (.not. converted%has_value) then
      result%status = converted%status
      return
    end if
    result%utc = converted%epoch

    converted = utc_to_tai(result%utc)
    if (.not. converted%has_value) then
      result%status = converted%status
      return
    end if
    converted = tai_to_tt(converted%epoch)
    if (.not. converted%has_value) then
      result%status = converted%status
      return
    end if

    result%tt = converted%epoch
    result%status%code = status_ok
    result%status%message = "ok"
    result%has_value = .true.
  end function parse_sinex_epoch

  pure logical function valid_syntax(text)
    character(len=*), intent(in) :: text

    valid_syntax = len_trim(text) == 12
    if (.not. valid_syntax) return
    valid_syntax = text(3:3) == ":" .and. text(7:7) == ":" .and. &
        verify(text(1:2) // text(4:6) // text(8:12), "0123456789") == 0
  end function valid_syntax

  pure integer function days_in_year(year)
    integer, intent(in) :: year

    days_in_year = 365
    if (mod(year, 4) == 0 .and. &
        (mod(year, 100) /= 0 .or. mod(year, 400) == 0)) then
      days_in_year = 366
    end if
  end function days_in_year

  pure subroutine month_day_from_doy(year, day_of_year, month, day)
    integer, intent(in) :: year
    integer, intent(in) :: day_of_year
    integer, intent(out) :: month
    integer, intent(out) :: day
    integer :: month_lengths(12)
    integer :: remaining

    month_lengths = [31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31]
    if (days_in_year(year) == 366) month_lengths(2) = 29
    remaining = day_of_year
    do month = 1, 12
      if (remaining <= month_lengths(month)) exit
      remaining = remaining - month_lengths(month)
    end do
    day = remaining
  end subroutine month_day_from_doy

  subroutine fail(result, message)
    type(sinex_epoch_result_t), intent(inout) :: result
    character(len=*), intent(in) :: message

    result%status%code = status_invalid_data
    result%status%message = message
    result%has_value = .false.
    result%open_bound = .false.
  end subroutine fail

end module apsis_sinex_epoch
