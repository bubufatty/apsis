module apsis_gnss_clock
  !! RINEX Clock (CLK) satellite-clock intake for PPP.
  !!
  !! Clock samples remain in seconds and are tagged with two-part TT epochs.
  !! Lookup uses linear interpolation only between two bracketing samples of
  !! the same satellite; it never extrapolates or silently returns a nearest
  !! value outside the product validity interval.
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use, intrinsic :: iso_fortran_env, only: iostat_end
  use apsis_kinds, only: i32, r64
  use apsis_status, only: operation_status_t, status_invalid_argument, &
      status_invalid_data, status_missing_data, status_ok
  use apsis_time_service, only: tai_to_tt, time_conversion_result_t, utc_from_calendar
  use apsis_time_types, only: epoch_t, make_epoch, time_scale_tai
  implicit none
  private

  type, public :: gnss_clock_sample_t
    type(epoch_t) :: epoch_tt
    character(len=8) :: satellite_id = ""
    real(r64) :: clock_bias_s = 0.0_r64
    real(r64) :: standard_deviation_s = 0.0_r64
    logical :: valid = .false.
  end type gnss_clock_sample_t

  type, public :: gnss_clock_catalog_t
    type(gnss_clock_sample_t), allocatable :: samples(:)
    character(len=128) :: source = ""
    character(len=8) :: time_system = "GPS"
    integer(i32) :: sample_count = 0_i32
    type(operation_status_t) :: status
    logical :: has_value = .false.
  contains
    procedure, public :: validate => validate_clock_catalog
  end type gnss_clock_catalog_t

  type, public :: gnss_clock_lookup_t
    real(r64) :: clock_bias_s = 0.0_r64
    real(r64) :: clock_drift_s_per_s = 0.0_r64
    real(r64) :: standard_deviation_s = 0.0_r64
    logical :: interpolated = .false.
    logical :: has_value = .false.
    type(operation_status_t) :: status
  end type gnss_clock_lookup_t

  public :: parse_rinex_clock_file
  public :: lookup_gnss_clock

contains

  function parse_rinex_clock_file(path) result(result)
    character(len=*), intent(in) :: path
    type(gnss_clock_catalog_t) :: result
    character(len=512) :: line
    character(len=64) :: token(24)
    integer :: unit, ios, line_number, count, allocation_status
    logical :: header_seen, in_header, parsed
    type(gnss_clock_sample_t) :: sample

    call clear_catalog(result)
    result%source = trim(path)
    open(newunit=unit, file=trim(path), status="old", action="read", iostat=ios)
    if (ios /= 0) then
      call fail_catalog(result, status_missing_data, "cannot open RINEX CLK file")
      return
    end if
    header_seen = .false.; in_header = .true.; line_number = 0
    do
      read(unit, '(A)', iostat=ios) line
      if (ios == iostat_end) exit
      if (ios /= 0) then
        close(unit); call fail_catalog(result, status_invalid_data, "RINEX CLK read failed"); return
      end if
      line_number = line_number + 1
      if (in_header) then
        if (index(line, "RINEX VERSION / TYPE") > 0) header_seen = .true.
        if (index(line, "TIME SYSTEM ID") > 0) then
          call split_words(line(1:max(1,index(line,"TIME SYSTEM ID")-1)), token, count)
          if (count > 0) result%time_system = trim(token(count))
        end if
        if (index(line, "END OF HEADER") > 0) in_header = .false.
        cycle
      end if
      call parse_clock_line(line, result%time_system, sample, parsed)
      if (.not. parsed) cycle
      call append_sample(result%samples, int(result%sample_count), sample, allocation_status)
      if (allocation_status /= 0) then
        close(unit); call fail_catalog(result, status_invalid_data, "RINEX CLK sample allocation failed"); return
      end if
      result%sample_count = result%sample_count + 1_i32
    end do
    close(unit)
    if (result%sample_count > 0_i32 .and. size(result%samples) > int(result%sample_count)) then
      call shrink_samples(result%samples, int(result%sample_count), allocation_status)
      if (allocation_status /= 0) then
        call fail_catalog(result, status_invalid_data, "RINEX CLK sample shrink failed")
        return
      end if
    end if
    if (.not. header_seen .or. result%sample_count == 0) then
      call fail_catalog(result, status_missing_data, "RINEX CLK contains no satellite clock samples")
      return
    end if
    result%status%code = status_ok; result%status%message = "RINEX CLK parsed"; result%has_value = .true.
  end function parse_rinex_clock_file

  function lookup_gnss_clock(catalog, satellite_id, epoch_tt) result(result)
    type(gnss_clock_catalog_t), intent(in) :: catalog
    character(len=*), intent(in) :: satellite_id
    type(epoch_t), intent(in) :: epoch_tt
    type(gnss_clock_lookup_t) :: result
    integer :: i, before, after
    real(r64) :: fraction, dt

    result%status%code = status_invalid_argument; result%status%message = "CLK lookup not initialized"
    if (.not. catalog%has_value .or. len_trim(satellite_id) == 0 .or. &
        .not. epoch_tt%has_known_scale()) return
    before = 0; after = 0
    do i = 1, size(catalog%samples)
      if (.not. catalog%samples(i)%valid .or. trim(catalog%samples(i)%satellite_id) /= trim(satellite_id)) cycle
      if (compare_epochs(catalog%samples(i)%epoch_tt, epoch_tt) <= 0) then
        if (before == 0) then
          before = i
        else if (compare_epochs(catalog%samples(i)%epoch_tt, &
            catalog%samples(before)%epoch_tt) > 0) then
          before = i
        end if
      end if
      if (compare_epochs(catalog%samples(i)%epoch_tt, epoch_tt) >= 0) then
        if (after == 0) then
          after = i
        else if (compare_epochs(catalog%samples(i)%epoch_tt, &
            catalog%samples(after)%epoch_tt) < 0) then
          after = i
        end if
      end if
    end do
    if (before == 0 .or. after == 0) then
      result%status%code = status_missing_data; result%status%message = "CLK query is outside bracketing samples"; return
    end if
    dt = epoch_difference_seconds(catalog%samples(after)%epoch_tt, &
        catalog%samples(before)%epoch_tt)
    if (dt <= 0.0_r64) then
      result%clock_bias_s = catalog%samples(before)%clock_bias_s
      result%clock_drift_s_per_s = 0.0_r64
      result%standard_deviation_s = catalog%samples(before)%standard_deviation_s
      result%interpolated = .false.
    else
      fraction = epoch_difference_seconds(epoch_tt, catalog%samples(before)%epoch_tt) / dt
      result%clock_bias_s = (1.0_r64-fraction)*catalog%samples(before)%clock_bias_s + &
          fraction*catalog%samples(after)%clock_bias_s
      result%clock_drift_s_per_s = &
          (catalog%samples(after)%clock_bias_s - catalog%samples(before)%clock_bias_s) / dt
      result%standard_deviation_s = (1.0_r64-fraction)*catalog%samples(before)%standard_deviation_s + &
          fraction*catalog%samples(after)%standard_deviation_s
      result%interpolated = before /= after
    end if
    result%status%code = status_ok; result%status%message = "CLK interpolated"; result%has_value = .true.
  end function lookup_gnss_clock

  pure integer function compare_epochs(left, right) result(comparison)
    type(epoch_t), intent(in) :: left, right
    type(epoch_t) :: left_normalized, right_normalized

    left_normalized = make_epoch(left%jd%part1, left%jd%part2, left%scale)
    left_normalized%jd = left%jd%normalized()
    right_normalized = make_epoch(right%jd%part1, right%jd%part2, right%scale)
    right_normalized%jd = right%jd%normalized()
    if (left_normalized%jd%part1 < right_normalized%jd%part1) then
      comparison = -1
    else if (left_normalized%jd%part1 > right_normalized%jd%part1) then
      comparison = 1
    else if (left_normalized%jd%part2 < right_normalized%jd%part2) then
      comparison = -1
    else if (left_normalized%jd%part2 > right_normalized%jd%part2) then
      comparison = 1
    else
      comparison = 0
    end if
  end function compare_epochs

  pure real(r64) function epoch_difference_seconds(later, earlier) result(seconds)
    type(epoch_t), intent(in) :: later, earlier
    seconds = ((later%jd%part1 - earlier%jd%part1) + &
        (later%jd%part2 - earlier%jd%part2)) * 86400.0_r64
  end function epoch_difference_seconds

  subroutine parse_clock_line(line, time_system, sample, parsed)
    character(len=*), intent(in) :: line, time_system
    type(gnss_clock_sample_t), intent(out) :: sample
    logical, intent(out) :: parsed
    character(len=64) :: token(24)
    integer :: count, ios, year, month, day, hour, minute, value_count
    real(r64) :: second, bias, standard_deviation, offset
    type(epoch_t) :: utc_epoch, tai_epoch
    type(time_conversion_result_t) :: calendar_result, tt_result

    parsed = .false.; sample = gnss_clock_sample_t()
    call split_words(line, token, count)
    if (count < 10 .or. trim(token(1)) /= "AS") return
    sample%satellite_id = token(2)
    read(token(3),*,iostat=ios) year; if (ios /= 0) return
    read(token(4),*,iostat=ios) month; if (ios /= 0) return
    read(token(5),*,iostat=ios) day; if (ios /= 0) return
    read(token(6),*,iostat=ios) hour; if (ios /= 0) return
    read(token(7),*,iostat=ios) minute; if (ios /= 0) return
    read(token(8),*,iostat=ios) second; if (ios /= 0) return
    read(token(9),*,iostat=ios) value_count; if (ios /= 0 .or. value_count < 1) return
    read(token(10),*,iostat=ios) bias; if (ios /= 0 .or. .not. ieee_is_finite(bias)) return
    standard_deviation = 0.0_r64
    if (count >= 11) read(token(11),*,iostat=ios) standard_deviation
    if (ios /= 0) standard_deviation = 0.0_r64
    calendar_result = utc_from_calendar(int(year,i32), int(month,i32), int(day,i32), &
        int(hour,i32), int(minute,i32), second)
    if (.not. calendar_result%has_value) return
    utc_epoch = calendar_result%epoch
    offset = continuous_time_offset(time_system)
    tai_epoch = make_epoch(utc_epoch%jd%part1, utc_epoch%jd%part2 + offset/86400.0_r64, time_scale_tai)
    tt_result = tai_to_tt(tai_epoch)
    if (.not. tt_result%has_value) return
    sample%epoch_tt = tt_result%epoch
    sample%clock_bias_s = bias
    sample%standard_deviation_s = max(0.0_r64, standard_deviation)
    sample%valid = .true.; parsed = .true.
  end subroutine parse_clock_line

  pure real(r64) function continuous_time_offset(time_system) result(value)
    character(len=*), intent(in) :: time_system
    select case (trim(adjustl(time_system)))
    case ("G", "GPS", "GAL", "QZS"); value = 19.0_r64
    case ("C", "BDT"); value = 5.0_r64
    case default; value = 0.0_r64
    end select
  end function continuous_time_offset

  subroutine split_words(text, tokens, count)
    character(len=*), intent(in) :: text
    character(len=*), intent(out) :: tokens(:)
    integer, intent(out) :: count
    integer :: first, last, cursor, length
    tokens = ""; count = 0; first = 1; last = len_trim(text)
    do while (first <= last)
      do while (first <= last .and. text(first:first) == " "); first = first + 1; end do
      if (first > last) exit
      cursor = first
      do while (cursor <= last .and. text(cursor:cursor) /= " "); cursor = cursor + 1; end do
      count = count + 1; if (count > size(tokens)) exit
      length = min(len(tokens(count)), cursor-first)
      tokens(count)(1:length) = text(first:first+length-1)
      first = cursor + 1
    end do
  end subroutine split_words

  subroutine append_sample(samples, used_count, sample, allocation_status)
    type(gnss_clock_sample_t), allocatable, intent(inout) :: samples(:)
    integer, intent(in) :: used_count
    type(gnss_clock_sample_t), intent(in) :: sample
    integer, intent(out) :: allocation_status
    type(gnss_clock_sample_t), allocatable :: grown(:)
    integer :: capacity
    allocation_status = 0
    if (used_count < 0) then
      allocation_status = 1
      return
    end if
    if (allocated(samples) .and. used_count < size(samples)) then
      samples(used_count + 1) = sample
      return
    end if
    capacity = 1
    if (allocated(samples)) capacity = max(capacity, 2 * size(samples))
    allocate(grown(capacity), stat=allocation_status)
    if (allocation_status /= 0) return
    if (used_count > 0 .and. allocated(samples)) grown(1:used_count) = samples(1:used_count)
    grown(used_count + 1) = sample
    call move_alloc(grown, samples)
  end subroutine append_sample

  subroutine shrink_samples(samples, used_count, allocation_status)
    type(gnss_clock_sample_t), allocatable, intent(inout) :: samples(:)
    integer, intent(in) :: used_count
    integer, intent(out) :: allocation_status
    type(gnss_clock_sample_t), allocatable :: exact(:)
    allocation_status = 0
    if (.not. allocated(samples) .or. used_count < 0 .or. used_count > size(samples)) then
      allocation_status = 1
      return
    end if
    allocate(exact(used_count), stat=allocation_status)
    if (allocation_status /= 0) return
    if (used_count > 0) exact = samples(1:used_count)
    call move_alloc(exact, samples)
  end subroutine shrink_samples

  pure function validate_clock_catalog(self) result(status)
    class(gnss_clock_catalog_t), intent(in) :: self
    type(operation_status_t) :: status
    if (.not. self%has_value .or. self%sample_count <= 0 .or. .not. allocated(self%samples)) then
      status%code = status_invalid_data; status%message = "RINEX CLK catalog is empty or invalid"
    else
      status%code = status_ok; status%message = "ok"
    end if
  end function validate_clock_catalog

  subroutine clear_catalog(result)
    type(gnss_clock_catalog_t), intent(out) :: result
    result%status%code = status_invalid_data; result%status%message = "RINEX CLK catalog is not initialized"
    result%sample_count = 0; result%has_value = .false.; allocate(result%samples(0))
  end subroutine clear_catalog

  subroutine fail_catalog(result, code, message)
    type(gnss_clock_catalog_t), intent(inout) :: result
    integer(i32), intent(in) :: code
    character(len=*), intent(in) :: message
    result%status%code = code; result%status%message = trim(message); result%has_value = .false.
  end subroutine fail_catalog

end module apsis_gnss_clock
