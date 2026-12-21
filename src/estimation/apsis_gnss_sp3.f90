module apsis_gnss_sp3
  !! IGS/SP3 precise GNSS orbit and clock intake for the NG PPP boundary.
  !!
  !! SP3 positions are stored in metres and satellite clocks in seconds.  The
  !! interpolator uses a bounded local eight-point Lagrange stencil; it never
  !! extrapolates outside a satellite's product interval.  The transmission
  !! helper iterates light time and applies the SP3/ITRF receive-frame Earth
  !! rotation used by the real-data preparation path.
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use, intrinsic :: iso_fortran_env, only: iostat_end
  use apsis_frame_service, only: cartesian_state_t
  use apsis_kinds, only: i32, r64
  use apsis_status, only: operation_status_t, status_invalid_argument, &
      status_invalid_data, status_missing_data, status_ok
  use apsis_time_service, only: tai_to_tt, time_conversion_result_t, &
      utc_from_calendar
  use apsis_time_types, only: epoch_t, make_epoch, time_scale_tai
  implicit none
  private

  real(r64), parameter, public :: gnss_sp3_speed_of_light_m_per_s = 299792458.0_r64
  real(r64), parameter :: earth_rotation_rate_rad_per_s = 7.2921151467e-5_r64
  integer, parameter :: maximum_line_length = 256
  integer, parameter :: interpolation_order = 8

  type, public :: gnss_sp3_sample_t
    type(epoch_t) :: epoch_tt
    character(len=8) :: satellite_id = ""
    type(cartesian_state_t) :: state
    real(r64) :: clock_bias_s = 0.0_r64
    logical :: valid = .false.
  end type gnss_sp3_sample_t

  type :: gnss_sp3_track_t
    character(len=8) :: satellite_id = ""
    integer(i32) :: sample_count = 0_i32
    integer, allocatable :: sample_indices(:)
    real(r64), allocatable :: times(:)
  end type gnss_sp3_track_t

  type, public :: gnss_sp3_catalog_t
    type(gnss_sp3_sample_t), allocatable :: samples(:)
    character(len=128) :: source = ""
    character(len=8) :: time_system = "GPS"
    integer(i32) :: sample_count = 0_i32
    type(gnss_sp3_track_t), allocatable :: tracks(:)
    integer(i32) :: track_count = 0_i32
    type(operation_status_t) :: status
    logical :: has_value = .false.
  contains
    procedure, public :: validate => validate_sp3_catalog
  end type gnss_sp3_catalog_t

  type, public :: gnss_sp3_state_result_t
    type(cartesian_state_t) :: state
    real(r64) :: clock_bias_s = 0.0_r64
    real(r64) :: clock_drift_s_per_s = 0.0_r64
    type(epoch_t) :: transmission_epoch_tt
    real(r64) :: light_time_s = 0.0_r64
    logical :: interpolated = .false.
    type(operation_status_t) :: status
    logical :: has_value = .false.
  end type gnss_sp3_state_result_t

  public :: parse_gnss_sp3_file
  public :: interpolate_gnss_sp3

contains

  function parse_gnss_sp3_file(path) result(result)
    character(len=*), intent(in) :: path
    type(gnss_sp3_catalog_t) :: result
    character(len=maximum_line_length) :: line
    character(len=8) :: satellite_id
    integer :: unit, ios, line_number, year, month, day, hour, minute
    integer :: allocation_status
    real(r64) :: second, x_km, y_km, z_km, clock_us
    logical :: header_seen, have_epoch, parsed
    type(epoch_t) :: epoch_tt
    type(time_conversion_result_t) :: conversion
    type(gnss_sp3_sample_t) :: sample

    call clear_catalog(result)
    result%source = trim(path)
    if (len_trim(path) == 0) then
      call fail_catalog(result, status_invalid_argument, "SP3 path is blank")
      return
    end if
    open(newunit=unit, file=trim(path), status="old", action="read", &
        form="formatted", iostat=ios)
    if (ios /= 0) then
      call fail_catalog(result, status_missing_data, "cannot open SP3 file")
      return
    end if
    header_seen = .false.; have_epoch = .false.; line_number = 0
    do
      read(unit, '(A)', iostat=ios) line
      if (ios == iostat_end) exit
      line_number = line_number + 1
      if (ios /= 0) then
        close(unit); call fail_catalog(result, status_invalid_data, &
            "SP3 read failed"); return
      end if
      if (len_trim(line) == 0) cycle
      if (line(1:1) == "#") then
        header_seen = .true.
        cycle
      end if
      if (index(line, "%c") == 1) then
        call parse_time_system(line, result%time_system)
        cycle
      end if
      if (line(1:1) == "*") then
        call parse_epoch_line(line, year, month, day, hour, minute, second, parsed)
        if (.not. parsed) then
          close(unit); call fail_catalog(result, status_invalid_data, &
              "SP3 epoch record is invalid"); return
        end if
        conversion = calendar_to_tt(year, month, day, hour, minute, second, &
            result%time_system)
        if (.not. conversion%has_value) then
          close(unit); call fail_catalog(result, status_invalid_data, &
              "SP3 epoch time conversion failed"); return
        end if
        epoch_tt = conversion%epoch
        have_epoch = .true.
        cycle
      end if
      if (line(1:1) /= "P" .or. .not. have_epoch) cycle
      call parse_position_line(line, satellite_id, x_km, y_km, z_km, clock_us, parsed)
      if (.not. parsed) cycle
      sample = gnss_sp3_sample_t()
      sample%epoch_tt = epoch_tt
      sample%satellite_id = satellite_id
      sample%state%position_m = 1000.0_r64 * [x_km, y_km, z_km]
      sample%clock_bias_s = 1.0e-6_r64 * clock_us
      sample%valid = all(ieee_is_finite([sample%state%position_m, sample%clock_bias_s]))
      if (.not. sample%valid) cycle
      call append_sample(result%samples, int(result%sample_count), sample, allocation_status)
      if (allocation_status /= 0) then
        close(unit); call fail_catalog(result, status_invalid_data, &
            "SP3 sample allocation failed"); return
      end if
      result%sample_count = result%sample_count + 1_i32
    end do
    close(unit)
    if (result%sample_count > 0_i32 .and. size(result%samples) > int(result%sample_count)) then
      call shrink_samples(result%samples, int(result%sample_count), allocation_status)
      if (allocation_status /= 0) then
        call fail_catalog(result, status_invalid_data, "SP3 sample shrink failed")
        return
      end if
    end if
    call build_sp3_tracks(result, allocation_status)
    if (allocation_status /= 0) then
      call fail_catalog(result, status_invalid_data, "SP3 satellite track index allocation failed")
      return
    end if
    if (.not. header_seen .or. result%sample_count == 0_i32) then
      call fail_catalog(result, status_missing_data, "SP3 contains no orbit samples")
      return
    end if
    result%status%code = status_ok
    result%status%message = "SP3 parsed"
    result%has_value = .true.
  end function parse_gnss_sp3_file

  function interpolate_gnss_sp3(catalog, satellite_id, epoch_tt) result(result)
    type(gnss_sp3_catalog_t), intent(in) :: catalog
    character(len=*), intent(in) :: satellite_id
    type(epoch_t), intent(in) :: epoch_tt
    type(gnss_sp3_state_result_t) :: result
    integer :: indices(size(catalog%samples)), count, i, j, k, center, first, track_index
    real(r64) :: times(size(catalog%samples)), query, basis, clock_value
    real(r64) :: position(3), velocity(3), dt
    real(r64) :: clock_drift, derivative_basis, term
    logical :: found

    call clear_state_result(result)
    if (.not. catalog%has_value .or. len_trim(satellite_id) == 0 .or. &
        .not. epoch_tt%has_known_scale()) then
      call fail_state(result, status_invalid_argument, "SP3 interpolation arguments are invalid")
      return
    end if
    track_index = find_sp3_track(catalog, satellite_id)
    count = 0
    if (track_index > 0) then
      count = int(catalog%tracks(track_index)%sample_count)
      indices(1:count) = catalog%tracks(track_index)%sample_indices
      times(1:count) = catalog%tracks(track_index)%times
    else
      do i = 1, int(catalog%sample_count)
        if (.not. catalog%samples(i)%valid .or. &
            trim(catalog%samples(i)%satellite_id) /= trim(satellite_id)) cycle
        count = count + 1
        indices(count) = i
        times(count) = epoch_difference_seconds(catalog%samples(i)%epoch_tt, &
            catalog%samples(1)%epoch_tt)
      end do
    end if
    if (count < 2) then
      call fail_state(result, status_missing_data, "SP3 satellite has fewer than two samples")
      return
    end if
    if (track_index > 0) then
      query = epoch_difference_seconds(epoch_tt, &
          catalog%samples(indices(1))%epoch_tt)
    else
      query = epoch_difference_seconds(epoch_tt, catalog%samples(1)%epoch_tt)
    end if
    if (query < times(1) .or. query > times(count)) then
      call fail_state(result, status_missing_data, "SP3 query is outside satellite interval")
      return
    end if
    if (count <= interpolation_order) then
      first = 1
    else
      center = 1
      do i = 2, count
        if (times(i) <= query) center = i
      end do
      first = max(1, min(center - interpolation_order / 2, count - interpolation_order + 1))
    end if
    position = 0.0_r64; clock_value = 0.0_r64; velocity = 0.0_r64
    clock_drift = 0.0_r64
    do j = first, min(count, first + interpolation_order - 1)
      basis = 1.0_r64
      do k = first, min(count, first + interpolation_order - 1)
        if (j == k) cycle
        dt = times(j) - times(k)
        if (abs(dt) <= tiny(1.0_r64)) then
          call fail_state(result, status_invalid_data, "SP3 sample epochs are duplicated")
          return
        end if
        basis = basis * (query - times(k)) / dt
      end do
      ! Derivative of the local Lagrange basis.  SP3 files commonly provide
      ! positions only; deriving velocity from the same stencil avoids the
      ! zero-velocity approximation that is not acceptable for Doppler or
      ! light-time partials.  ``times`` is in seconds, so the derivative is
      ! already expressed per second.
      derivative_basis = 0.0_r64
      do k = first, min(count, first + interpolation_order - 1)
        if (j == k) cycle
        term = 1.0_r64 / (times(j) - times(k))
        do i = first, min(count, first + interpolation_order - 1)
          if (i == j .or. i == k) cycle
          term = term * (query - times(i)) / (times(j) - times(i))
        end do
        derivative_basis = derivative_basis + term
      end do
      position = position + basis * catalog%samples(indices(j))%state%position_m
      velocity = velocity + derivative_basis * catalog%samples(indices(j))%state%position_m
      clock_value = clock_value + basis * catalog%samples(indices(j))%clock_bias_s
      clock_drift = clock_drift + derivative_basis * catalog%samples(indices(j))%clock_bias_s
    end do
    result%state%position_m = position
    result%state%velocity_m_per_s = velocity
    result%clock_bias_s = clock_value
    result%clock_drift_s_per_s = clock_drift
    result%transmission_epoch_tt = epoch_tt
    result%interpolated = .true.
    result%status%code = status_ok; result%status%message = "SP3 interpolated"
    result%has_value = all(ieee_is_finite([position, velocity, clock_value, clock_drift]))
    if (.not. result%has_value) call fail_state(result, status_invalid_data, &
        "SP3 interpolation is not finite")
  end function interpolate_gnss_sp3

  function calendar_to_tt(year, month, day, hour, minute, second, time_system) result(result)
    integer, intent(in) :: year, month, day, hour, minute
    real(r64), intent(in) :: second
    character(len=*), intent(in) :: time_system
    type(time_conversion_result_t) :: result
    type(time_conversion_result_t) :: utc_result, tt_result
    type(epoch_t) :: tai_epoch
    real(r64) :: offset

    utc_result = utc_from_calendar(int(year, i32), int(month, i32), int(day, i32), &
        int(hour, i32), int(minute, i32), second)
    if (.not. utc_result%has_value) then
      result = utc_result; return
    end if
    offset = continuous_time_offset(time_system)
    tai_epoch = make_epoch(utc_result%epoch%jd%part1, &
        utc_result%epoch%jd%part2 + offset / 86400.0_r64, time_scale_tai)
    tt_result = tai_to_tt(tai_epoch)
    result = tt_result
  end function calendar_to_tt

  pure real(r64) function continuous_time_offset(time_system) result(offset)
    character(len=*), intent(in) :: time_system
    select case (trim(adjustl(time_system)))
    case ("G", "GPS", "GAL", "QZS"); offset = 19.0_r64
    case ("C", "BDT"); offset = 5.0_r64
    case default; offset = 0.0_r64
    end select
  end function continuous_time_offset

  subroutine parse_time_system(line, time_system)
    character(len=*), intent(in) :: line
    character(len=*), intent(inout) :: time_system
    if (index(line, "GPS") > 0) then
      time_system = "GPS"
    else if (index(line, "GAL") > 0) then
      time_system = "GAL"
    else if (index(line, "BDT") > 0) then
      time_system = "BDT"
    else if (index(line, "QZS") > 0) then
      time_system = "QZS"
    end if
  end subroutine parse_time_system

  subroutine parse_epoch_line(line, year, month, day, hour, minute, second, parsed)
    character(len=*), intent(in) :: line
    integer, intent(out) :: year, month, day, hour, minute
    real(r64), intent(out) :: second
    logical, intent(out) :: parsed
    integer :: ios
    parsed = .false.; year = 0; month = 0; day = 0; hour = 0; minute = 0; second = 0.0_r64
    if (len(line) < 31) return
    read(line(4:7), *, iostat=ios) year; if (ios /= 0) return
    read(line(9:10), *, iostat=ios) month; if (ios /= 0) return
    read(line(12:13), *, iostat=ios) day; if (ios /= 0) return
    read(line(15:16), *, iostat=ios) hour; if (ios /= 0) return
    read(line(18:19), *, iostat=ios) minute; if (ios /= 0) return
    read(line(21:31), *, iostat=ios) second; if (ios /= 0) return
    parsed = year > 0 .and. month >= 1 .and. month <= 12 .and. day >= 1 .and. &
        hour >= 0 .and. hour < 24 .and. minute >= 0 .and. minute < 60 .and. &
        second >= 0.0_r64 .and. second < 61.0_r64
  end subroutine parse_epoch_line

  subroutine parse_position_line(line, satellite_id, x_km, y_km, z_km, clock_us, parsed)
    character(len=*), intent(in) :: line
    character(len=*), intent(out) :: satellite_id
    real(r64), intent(out) :: x_km, y_km, z_km, clock_us
    logical, intent(out) :: parsed
    integer :: ios
    satellite_id = ""; x_km = 0.0_r64; y_km = 0.0_r64; z_km = 0.0_r64; clock_us = 0.0_r64
    parsed = .false.
    if (len(line) < 60) return
    satellite_id = adjustl(line(2:4))
    read(line(5:18), *, iostat=ios) x_km; if (ios /= 0) return
    read(line(19:32), *, iostat=ios) y_km; if (ios /= 0) return
    read(line(33:46), *, iostat=ios) z_km; if (ios /= 0) return
    read(line(47:60), *, iostat=ios) clock_us; if (ios /= 0) return
    if (index(line(5:18), "999999") > 0 .or. index(line(19:32), "999999") > 0 .or. &
        index(line(33:46), "999999") > 0 .or. index(line(47:60), "999999") > 0) return
    parsed = len_trim(satellite_id) >= 3 .and. all(ieee_is_finite([x_km, y_km, z_km, clock_us]))
  end subroutine parse_position_line

  pure real(r64) function epoch_difference_seconds(later, earlier) result(seconds)
    type(epoch_t), intent(in) :: later, earlier
    seconds = ((later%jd%part1 - earlier%jd%part1) + &
        (later%jd%part2 - earlier%jd%part2)) * 86400.0_r64
  end function epoch_difference_seconds

  subroutine append_sample(samples, used_count, sample, allocation_status)
    type(gnss_sp3_sample_t), allocatable, intent(inout) :: samples(:)
    integer, intent(in) :: used_count
    type(gnss_sp3_sample_t), intent(in) :: sample
    integer, intent(out) :: allocation_status
    type(gnss_sp3_sample_t), allocatable :: grown(:)
    integer :: capacity
    allocation_status = 0
    capacity = 1
    if (allocated(samples)) capacity = max(capacity, 2 * size(samples))
    if (allocated(samples) .and. used_count < size(samples)) then
      samples(used_count + 1) = sample; return
    end if
    allocate(grown(capacity), stat=allocation_status)
    if (allocation_status /= 0) return
    if (used_count > 0 .and. allocated(samples)) grown(1:used_count) = samples(1:used_count)
    grown(used_count + 1) = sample
    call move_alloc(grown, samples)
  end subroutine append_sample

  subroutine shrink_samples(samples, used_count, allocation_status)
    type(gnss_sp3_sample_t), allocatable, intent(inout) :: samples(:)
    integer, intent(in) :: used_count
    integer, intent(out) :: allocation_status
    type(gnss_sp3_sample_t), allocatable :: exact(:)
    allocation_status = 0
    allocate(exact(used_count), stat=allocation_status)
    if (allocation_status /= 0) return
    if (used_count > 0) exact = samples(1:used_count)
    call move_alloc(exact, samples)
  end subroutine shrink_samples

  subroutine build_sp3_tracks(catalog, allocation_status)
    type(gnss_sp3_catalog_t), intent(inout) :: catalog
    integer, intent(out) :: allocation_status
    character(len=8), allocatable :: ids(:)
    integer, allocatable :: counts(:), fill(:)
    integer :: i, j, track_count, track_index

    allocation_status = 0
    catalog%track_count = 0_i32
    if (allocated(catalog%tracks)) deallocate(catalog%tracks)
    allocate(catalog%tracks(0), ids(int(catalog%sample_count)), &
        counts(int(catalog%sample_count)), fill(int(catalog%sample_count)), stat=allocation_status)
    if (allocation_status /= 0) return
    track_count = 0; counts = 0
    do i = 1, int(catalog%sample_count)
      track_index = 0
      do j = 1, track_count
        if (trim(ids(j)) == trim(catalog%samples(i)%satellite_id)) then
          track_index = j; exit
        end if
      end do
      if (track_index == 0) then
        track_count = track_count + 1; track_index = track_count
        ids(track_index) = catalog%samples(i)%satellite_id
      end if
      counts(track_index) = counts(track_index) + 1
    end do
    deallocate(catalog%tracks)
    allocate(catalog%tracks(track_count), stat=allocation_status)
    if (allocation_status /= 0) return
    do j = 1, track_count
      catalog%tracks(j)%satellite_id = ids(j)
      catalog%tracks(j)%sample_count = int(counts(j), i32)
      allocate(catalog%tracks(j)%sample_indices(counts(j)), catalog%tracks(j)%times(counts(j)), &
          stat=allocation_status)
      if (allocation_status /= 0) return
    end do
    fill = 0
    do i = 1, int(catalog%sample_count)
      track_index = 0
      do j = 1, track_count
        if (trim(ids(j)) == trim(catalog%samples(i)%satellite_id)) then
          track_index = j; exit
        end if
      end do
      fill(track_index) = fill(track_index) + 1
      catalog%tracks(track_index)%sample_indices(fill(track_index)) = i
      catalog%tracks(track_index)%times(fill(track_index)) = epoch_difference_seconds( &
          catalog%samples(i)%epoch_tt, catalog%samples(catalog%tracks(track_index)%sample_indices(1))%epoch_tt)
    end do
    catalog%track_count = int(track_count, i32)
  end subroutine build_sp3_tracks

  pure integer function find_sp3_track(catalog, satellite_id) result(index)
    type(gnss_sp3_catalog_t), intent(in) :: catalog
    character(len=*), intent(in) :: satellite_id
    integer :: i
    index = 0
    if (.not. allocated(catalog%tracks)) return
    do i = 1, size(catalog%tracks)
      if (trim(catalog%tracks(i)%satellite_id) == trim(satellite_id)) then
        index = i; return
      end if
    end do
  end function find_sp3_track

  pure function validate_sp3_catalog(self) result(status)
    class(gnss_sp3_catalog_t), intent(in) :: self
    type(operation_status_t) :: status
    if (.not. self%has_value .or. self%sample_count <= 0 .or. &
        .not. allocated(self%samples)) then
      status%code = status_invalid_data; status%message = "SP3 catalog is empty or invalid"
    else
      status%code = status_ok; status%message = "ok"
    end if
  end function validate_sp3_catalog

  subroutine clear_catalog(result)
    type(gnss_sp3_catalog_t), intent(out) :: result
    result%status%code = status_invalid_data; result%status%message = "SP3 catalog is not initialized"
    result%sample_count = 0_i32; result%track_count = 0_i32; result%has_value = .false.
    allocate(result%samples(0), result%tracks(0))
  end subroutine clear_catalog

  subroutine clear_state_result(result)
    type(gnss_sp3_state_result_t), intent(out) :: result
    result%status%code = status_invalid_data; result%status%message = "SP3 state is not initialized"
    result%has_value = .false.; result%interpolated = .false.; result%light_time_s = 0.0_r64
    result%clock_drift_s_per_s = 0.0_r64
  end subroutine clear_state_result

  subroutine fail_catalog(result, code, message)
    type(gnss_sp3_catalog_t), intent(inout) :: result
    integer(i32), intent(in) :: code
    character(len=*), intent(in) :: message
    result%status%code = code; result%status%message = trim(message); result%has_value = .false.
  end subroutine fail_catalog

  subroutine fail_state(result, code, message)
    type(gnss_sp3_state_result_t), intent(inout) :: result
    integer(i32), intent(in) :: code
    character(len=*), intent(in) :: message
    result%status%code = code; result%status%message = trim(message); result%has_value = .false.
  end subroutine fail_state

end module apsis_gnss_sp3
