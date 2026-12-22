module apsis_itrf_ssc_reader
  use, intrinsic :: iso_fortran_env, only: int8
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use apsis_kinds, only: i32, i64, r64
  use apsis_reference_data_io, only: load_reference_data_manifest_only, &
                                         reference_data_manifest_result_t, &
                                         reference_data_manifest_t
  use apsis_sha256, only: sha256_bytes, sha256_result_t
  use apsis_sinex_epoch, only: parse_sinex_epoch, sinex_epoch_result_t
  use apsis_station_types, only: seconds_per_julian_year, &
                                     station_catalog_t, &
                                     station_catalog_result_t, station_estimate_t, &
                                     station_segment_t
  use apsis_status, only: status_invalid_data, status_ok
  implicit none
  private

  integer, parameter :: component_count = 6

  type :: site_entry_t
    character(len=4) :: code = ""
    character(len=2) :: point = ""
    character(len=9) :: domes = ""
  end type site_entry_t

  type :: observation_entry_t
    character(len=4) :: code = ""
    character(len=2) :: point = ""
    integer(i32) :: solution = 0_i32
    character(len=12) :: start_text = ""
    character(len=12) :: end_text = ""
  end type observation_entry_t

  type :: estimate_builder_t
    character(len=4) :: code = ""
    character(len=2) :: point = ""
    integer(i32) :: solution = 0_i32
    character(len=12) :: reference_text = ""
    real(r64) :: value(component_count) = 0.0_r64
    real(r64) :: sigma(component_count) = 0.0_r64
    logical :: seen(component_count) = .false.
  end type estimate_builder_t

  public :: load_itrf_ssc_catalog

contains

  function load_itrf_ssc_catalog(coordinate_manifest_path, &
      discontinuity_manifest_path) result(result)
    character(len=*), intent(in) :: coordinate_manifest_path
    character(len=*), intent(in) :: discontinuity_manifest_path
    type(station_catalog_result_t) :: result
    type(station_catalog_result_t) :: candidate
    type(reference_data_manifest_result_t) :: coordinates
    type(reference_data_manifest_result_t) :: discontinuities
    type(site_entry_t), allocatable :: sites(:)
    type(observation_entry_t), allocatable :: observations(:)
    type(estimate_builder_t), allocatable :: builders(:)
    integer(int8), allocatable :: coordinate_bytes(:)
    integer(int8), allocatable :: discontinuity_bytes(:)

    coordinates = load_reference_data_manifest_only(coordinate_manifest_path)
    if (.not. coordinates%has_value) then
      result%status = coordinates%status
      return
    end if
    if (trim(coordinates%value%format) /= "itrf-ssc-sinex") then
      call fail(result, "coordinate manifest is not ITRF SSC SINEX")
      return
    end if
    discontinuities = load_reference_data_manifest_only( &
        discontinuity_manifest_path)
    if (.not. discontinuities%has_value) then
      result%status = discontinuities%status
      return
    end if
    if (trim(discontinuities%value%format) /= "sinex-discontinuity") then
      call fail(result, "discontinuity manifest is not SINEX discontinuity")
      return
    end if

    call read_retained_payload(sibling_path(coordinate_manifest_path, &
        coordinates%value%source_filename), coordinates%value, &
        "ITRF SSC", coordinate_bytes, candidate)
    if (.not. candidate%status%is_ok()) then
      call publish_failure(candidate, result)
      return
    end if
    call read_retained_payload(sibling_path(discontinuity_manifest_path, &
        discontinuities%value%source_filename), discontinuities%value, &
        "station discontinuity", discontinuity_bytes, candidate)
    if (.not. candidate%status%is_ok()) then
      call publish_failure(candidate, result)
      return
    end if

    candidate%value%coordinate_manifest = coordinates%value
    candidate%value%discontinuity_manifest = discontinuities%value
    allocate(sites(0), observations(0), builders(0))
    call parse_coordinate_sinex(coordinate_bytes, sites, observations, &
                                builders, candidate)
    if (.not. candidate%status%is_ok()) then
      call publish_failure(candidate, result)
      return
    end if
    call finalize_estimates(sites, observations, builders, candidate)
    if (.not. candidate%status%is_ok()) then
      call publish_failure(candidate, result)
      return
    end if
    call parse_discontinuity_sinex(discontinuity_bytes, candidate)
    if (.not. candidate%status%is_ok()) then
      call publish_failure(candidate, result)
      return
    end if
    call add_implicit_segments(candidate)
    if (.not. candidate%status%is_ok()) then
      call publish_failure(candidate, result)
      return
    end if
    call validate_segments(candidate)
    if (.not. candidate%status%is_ok()) then
      call publish_failure(candidate, result)
      return
    end if

    candidate%status%code = status_ok
    candidate%status%message = "ok"
    candidate%has_value = .true.
    result = candidate
  end function load_itrf_ssc_catalog

  subroutine read_retained_payload(path, manifest, label, bytes, result)
    character(len=*), intent(in) :: path
    type(reference_data_manifest_t), intent(in) :: manifest
    character(len=*), intent(in) :: label
    integer(int8), allocatable, intent(out) :: bytes(:)
    type(station_catalog_result_t), intent(inout) :: result
    integer(int8) :: trailing_byte
    type(sha256_result_t) :: digest
    integer(i64) :: byte_count
    integer :: unit
    integer :: io_status
    integer :: tail_status
    integer :: close_status
    logical :: exists

    inquire(file=path, exist=exists, size=byte_count, iostat=io_status)
    if (io_status /= 0) then
      call fail(result, "cannot inspect " // trim(label) // " payload")
      return
    end if
    if (.not. exists) then
      call fail(result, trim(label) // " payload does not exist")
      return
    end if
    if (byte_count /= manifest%byte_size .or. byte_count <= 0_i64 .or. &
        byte_count > int(huge(0), i64)) then
      call fail(result, trim(label) // " payload size does not match manifest")
      return
    end if
    allocate(bytes(int(byte_count)), stat=io_status)
    if (io_status /= 0) then
      call fail(result, "cannot allocate " // trim(label) // " payload")
      return
    end if
    open(newunit=unit, file=path, access="stream", form="unformatted", &
         status="old", action="read", iostat=io_status)
    if (io_status /= 0) then
      call fail(result, "cannot open " // trim(label) // " payload")
      return
    end if
    read(unit, iostat=io_status) bytes
    read(unit, iostat=tail_status) trailing_byte
    close(unit, iostat=close_status)
    if (io_status /= 0 .or. tail_status >= 0 .or. close_status /= 0) then
      call fail(result, trim(label) // " payload cannot be retained exactly")
      return
    end if
    digest = sha256_bytes(bytes)
    if (.not. digest%has_value) then
      call fail(result, digest%status%message)
      return
    end if
    if (digest%digest /= manifest%sha256) then
      call fail(result, trim(label) // &
          " payload SHA-256 does not match manifest")
      return
    end if
    result%status%code = status_ok
    result%status%message = "ok"
  end subroutine read_retained_payload

  subroutine parse_coordinate_sinex(bytes, sites, observations, builders, result)
    integer(int8), intent(in) :: bytes(:)
    type(site_entry_t), allocatable, intent(inout) :: sites(:)
    type(observation_entry_t), allocatable, intent(inout) :: observations(:)
    type(estimate_builder_t), allocatable, intent(inout) :: builders(:)
    type(station_catalog_result_t), intent(inout) :: result
    character(len=:), allocatable :: text
    character(len=:), allocatable :: retained_line
    character(len=256) :: line
    character(len=64) :: block
    integer :: cursor
    logical :: has_line
    logical :: saw_header
    logical :: saw_footer

    call retained_ascii_text(bytes, "ITRF SSC", text, result)
    if (.not. result%status%is_ok()) return
    block = ""
    saw_header = .false.
    saw_footer = .false.
    cursor = 1
    do
      call next_retained_line(text, cursor, retained_line, has_line)
      if (.not. has_line) exit
      if (len(retained_line) > len(line)) then
        call fail(result, "cannot read ITRF SSC SINEX payload")
        return
      end if
      line = ""
      line = retained_line
      if (len_trim(line) == 0) cycle
      if (.not. saw_header) then
        if (index(line, "%=SNX 2.02 ") /= 1) then
          call fail(result, "ITRF SSC is not SINEX 2.02")
          return
        end if
        saw_header = .true.
        cycle
      end if
      if (line(1:1) == "*") cycle
      if (index(line, "%ENDSNX") == 1) then
        if (len_trim(block) /= 0 .or. saw_footer) then
          call fail(result, "invalid ITRF SSC SINEX footer")
          return
        end if
        saw_footer = .true.
        cycle
      end if
      if (saw_footer) then
        call fail(result, "data follows ITRF SSC SINEX footer")
        return
      end if
      if (line(1:1) == "+") then
        if (len_trim(block) /= 0) then
          call fail(result, "nested ITRF SSC SINEX block")
          return
        end if
        block = trim(line(2:))
        cycle
      end if
      if (line(1:1) == "-") then
        if (trim(line(2:)) /= trim(block)) then
          call fail(result, "mismatched ITRF SSC SINEX block")
          return
        end if
        block = ""
        cycle
      end if
      select case (trim(block))
      case ("SITE/ID")
        call parse_site_line(line, sites, result)
      case ("SOLUTION/EPOCHS")
        call parse_observation_line(line, observations, result)
      case ("SOLUTION/ESTIMATE")
        call parse_estimate_line(line, builders, result)
      case ("")
        call fail(result, "ITRF SSC data occurs outside a SINEX block")
      case default
        continue
      end select
      if (.not. result%status%is_ok()) then
        return
      end if
    end do
    if (.not. saw_header .or. .not. saw_footer .or. len_trim(block) /= 0) then
      call fail(result, "ITRF SSC SINEX is incomplete")
      return
    end if
    result%status%code = status_ok
    result%status%message = "ok"
  end subroutine parse_coordinate_sinex

  subroutine parse_site_line(line, sites, result)
    character(len=*), intent(in) :: line
    type(site_entry_t), allocatable, intent(inout) :: sites(:)
    type(station_catalog_result_t), intent(inout) :: result
    type(site_entry_t) :: entry
    integer :: index

    if (len_trim(line) < 18) then
      call fail(result, "short SITE/ID row")
      return
    end if
    entry%code = line(2:5)
    entry%point = adjustl(line(7:8))
    entry%domes = line(10:18)
    if (verify(entry%code, "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ") /= 0 .or. &
        len_trim(entry%point) == 0 .or. len_trim(entry%domes) /= 9) then
      call fail(result, "malformed SITE/ID row")
      return
    end if
    do index = 1, size(sites)
      if (sites(index)%code == entry%code .and. &
          sites(index)%point == entry%point) then
        call fail(result, "duplicate SITE/ID key")
        return
      end if
    end do
    call append_site(sites, entry)
    result%status%code = status_ok
    result%status%message = "ok"
  end subroutine parse_site_line

  subroutine parse_observation_line(line, observations, result)
    character(len=*), intent(in) :: line
    type(observation_entry_t), allocatable, intent(inout) :: observations(:)
    type(station_catalog_result_t), intent(inout) :: result
    type(observation_entry_t) :: entry
    type(sinex_epoch_result_t) :: parsed
    integer :: index
    integer :: io_status

    if (len_trim(line) < 54) then
      call fail(result, "short SOLUTION/EPOCHS row")
      return
    end if
    entry%code = line(2:5)
    entry%point = adjustl(line(7:8))
    read(line(10:13), *, iostat=io_status) entry%solution
    if (io_status /= 0 .or. line(15:15) /= "C") then
      call fail(result, "malformed SOLUTION/EPOCHS key")
      return
    end if
    entry%start_text = line(17:28)
    entry%end_text = line(30:41)
    parsed = parse_sinex_epoch(entry%start_text, .false.)
    if (.not. parsed%has_value) then
      result%status = parsed%status
      return
    end if
    parsed = parse_sinex_epoch(entry%end_text, .false.)
    if (.not. parsed%has_value) then
      result%status = parsed%status
      return
    end if
    do index = 1, size(observations)
      if (same_key(observations(index)%code, observations(index)%point, &
                   observations(index)%solution, entry%code, entry%point, &
                   entry%solution)) then
        call fail(result, "duplicate SOLUTION/EPOCHS key")
        return
      end if
    end do
    call append_observation(observations, entry)
    result%status%code = status_ok
    result%status%message = "ok"
  end subroutine parse_observation_line

  subroutine parse_estimate_line(line, builders, result)
    character(len=*), intent(in) :: line
    type(estimate_builder_t), allocatable, intent(inout) :: builders(:)
    type(station_catalog_result_t), intent(inout) :: result
    character(len=6) :: parameter
    character(len=4) :: code
    character(len=2) :: point
    character(len=4) :: unit
    character(len=12) :: reference_text
    real(r64) :: value
    real(r64) :: sigma
    integer(i32) :: solution
    integer :: builder_index
    integer :: component
    integer :: io_status

    if (len_trim(line) < 80) then
      call fail(result, "short SOLUTION/ESTIMATE row")
      return
    end if
    parameter = line(8:13)
    code = line(15:18)
    point = adjustl(line(20:21))
    read(line(23:26), *, iostat=io_status) solution
    if (io_status /= 0) then
      call fail(result, "invalid SOLUTION/ESTIMATE solution number")
      return
    end if
    reference_text = line(28:39)
    unit = line(41:44)
    if (line(46:46) /= "2") then
      call fail(result, "ITRF SSC estimate is not unconstrained")
      return
    end if
    read(line(48:68), *, iostat=io_status) value
    if (io_status /= 0) then
      call fail(result, "invalid SOLUTION/ESTIMATE value")
      return
    end if
    read(line(70:80), *, iostat=io_status) sigma
    if (io_status /= 0 .or. .not. ieee_is_finite(value) .or. &
        .not. ieee_is_finite(sigma) .or. sigma < 0.0_r64) then
      call fail(result, "invalid SOLUTION/ESTIMATE value or sigma")
      return
    end if
    component = component_index(parameter)
    if (component == 0) then
      call fail(result, "unsupported SOLUTION/ESTIMATE parameter")
      return
    end if
    if ((component <= 3 .and. trim(unit) /= "m") .or. &
        (component > 3 .and. trim(unit) /= "m/y")) then
      call fail(result, "invalid SOLUTION/ESTIMATE unit")
      return
    end if

    builder_index = find_builder(builders, code, point, solution)
    if (builder_index == 0) then
      call append_builder(builders, code, point, solution, reference_text)
      builder_index = size(builders)
    end if
    if (builders(builder_index)%reference_text /= reference_text .or. &
        builders(builder_index)%seen(component)) then
      call fail(result, "duplicate parameter or mixed reference epoch")
      return
    end if
    builders(builder_index)%value(component) = value
    builders(builder_index)%sigma(component) = sigma
    builders(builder_index)%seen(component) = .true.
    result%status%code = status_ok
    result%status%message = "ok"
  end subroutine parse_estimate_line

  subroutine finalize_estimates(sites, observations, builders, result)
    type(site_entry_t), intent(in) :: sites(:)
    type(observation_entry_t), intent(in) :: observations(:)
    type(estimate_builder_t), intent(in) :: builders(:)
    type(station_catalog_result_t), intent(inout) :: result
    type(sinex_epoch_result_t) :: parsed
    integer :: index
    integer :: site_index
    integer :: observation_index

    if (size(builders) == 0) then
      call fail(result, "ITRF SSC contains no station estimates")
      return
    end if
    allocate(result%value%estimates(size(builders)))
    do index = 1, size(builders)
      if (.not. all(builders(index)%seen(1:3)) .or. &
          (any(builders(index)%seen(4:6)) .and. &
           .not. all(builders(index)%seen(4:6))) .or. &
          builders(index)%reference_text /= "20:001:00000") then
        call fail(result, "station estimate is incomplete or at wrong epoch")
        return
      end if
      site_index = find_site(sites, builders(index)%code, &
                             builders(index)%point)
      observation_index = find_observation(observations, &
          builders(index)%code, builders(index)%point, builders(index)%solution)
      if (site_index == 0 .or. observation_index == 0) then
        call fail(result, "station estimate lacks SITE/ID or SOLUTION/EPOCHS")
        return
      end if
      parsed = parse_sinex_epoch(builders(index)%reference_text, .false.)
      if (.not. parsed%has_value) then
        result%status = parsed%status
        return
      end if
      result%value%estimates(index)%code = builders(index)%code
      result%value%estimates(index)%point = builders(index)%point
      result%value%estimates(index)%domes = sites(site_index)%domes
      result%value%estimates(index)%solution = builders(index)%solution
      result%value%estimates(index)%reference_tt = parsed%tt
      result%value%estimates(index)%position_m = builders(index)%value(1:3)
      result%value%estimates(index)%velocity_m_per_s = &
          builders(index)%value(4:6) / seconds_per_julian_year
      result%value%estimates(index)%has_catalog_velocity = &
          all(builders(index)%seen(4:6))
      result%value%estimates(index)%position_sigma_m = &
          builders(index)%sigma(1:3)
      result%value%estimates(index)%velocity_sigma_m_per_s = &
          builders(index)%sigma(4:6) / seconds_per_julian_year
      parsed = parse_sinex_epoch( &
          observations(observation_index)%start_text, .false.)
      if (.not. parsed%has_value) then
        result%status = parsed%status
        return
      end if
      result%value%estimates(index)%observation_start_tt = parsed%tt
      parsed = parse_sinex_epoch( &
          observations(observation_index)%end_text, .false.)
      if (.not. parsed%has_value) then
        result%status = parsed%status
        return
      end if
      result%value%estimates(index)%observation_end_tt = parsed%tt
      result%value%estimates(index)%has_observation_span = .true.
    end do
    result%status%code = status_ok
    result%status%message = "ok"
  end subroutine finalize_estimates

  subroutine parse_discontinuity_sinex(bytes, result)
    integer(int8), intent(in) :: bytes(:)
    type(station_catalog_result_t), intent(inout) :: result
    character(len=:), allocatable :: text
    character(len=:), allocatable :: retained_line
    character(len=256) :: line
    character(len=64) :: block
    integer :: cursor
    logical :: has_line
    logical :: saw_header
    logical :: saw_footer

    allocate(result%value%segments(0))
    call retained_ascii_text(bytes, "station discontinuity", text, result)
    if (.not. result%status%is_ok()) return
    block = ""
    saw_header = .false.
    saw_footer = .false.
    cursor = 1
    do
      call next_retained_line(text, cursor, retained_line, has_line)
      if (.not. has_line) exit
      if (len(retained_line) > len(line)) then
        call fail(result, "cannot read station discontinuity SINEX")
        return
      end if
      line = ""
      line = retained_line
      if (len_trim(line) == 0) cycle
      if (.not. saw_header) then
        if (index(line, "%=SNX 2.02 ") /= 1) then
          call fail(result, "station discontinuities are not SINEX 2.02")
          return
        end if
        saw_header = .true.
        cycle
      end if
      if (line(1:1) == "*") cycle
      if (index(line, "%ENDSNX") == 1) then
        if (len_trim(block) /= 0 .or. saw_footer) then
          call fail(result, "invalid station discontinuity SINEX footer")
          return
        end if
        saw_footer = .true.
        cycle
      end if
      if (saw_footer) then
        call fail(result, "data follows station discontinuity SINEX footer")
        return
      end if
      if (line(1:1) == "+") then
        if (len_trim(block) /= 0) then
          call fail(result, "nested station discontinuity SINEX block")
          return
        end if
        block = trim(line(2:))
        cycle
      end if
      if (line(1:1) == "-") then
        if (trim(line(2:)) /= trim(block)) then
          call fail(result, "mismatched station discontinuity SINEX block")
          return
        end if
        block = ""
        cycle
      end if
      if (trim(block) == "SOLUTION/DISCONTINUITY") then
        call parse_discontinuity_line(line, result)
      else if (len_trim(block) == 0) then
        call fail(result, "discontinuity data occurs outside a SINEX block")
      end if
      if (.not. result%status%is_ok()) then
        return
      end if
    end do
    if (.not. saw_header .or. .not. saw_footer .or. &
        len_trim(block) /= 0 .or. size(result%value%segments) == 0) then
      call fail(result, "station discontinuity SINEX is incomplete")
      return
    end if
    result%status%code = status_ok
    result%status%message = "ok"
  end subroutine parse_discontinuity_sinex

  subroutine retained_ascii_text(bytes, label, text, result)
    integer(int8), intent(in) :: bytes(:)
    character(len=*), intent(in) :: label
    character(len=:), allocatable, intent(out) :: text
    type(station_catalog_result_t), intent(inout) :: result
    integer :: allocation_status
    integer :: byte_value
    integer :: index_value
    integer :: line_start
    logical :: descriptive_comment

    allocate(character(len=size(bytes)) :: text, stat=allocation_status)
    if (allocation_status /= 0) then
      call fail(result, "cannot allocate retained " // trim(label) // " text")
      return
    end if
    line_start = 1
    do index_value = 1, size(bytes)
      byte_value = iand(int(bytes(index_value), i32), 255_i32)
      descriptive_comment = .false.
      ! Official full discontinuity files include UTF-8 place names after
      ! the ASCII P/V record and " - " separator. Retain those bytes for
      ! provenance; they are not parsed as station keys, epochs or numbers.
      if (trim(label) == "station discontinuity" .and. index_value-line_start >= 46) then
        descriptive_comment = text(line_start:line_start) == " " .and. &
            (text(line_start+42:line_start+42) == "P" .or. &
             text(line_start+42:line_start+42) == "V") .and. &
            text(line_start+43:line_start+45) == " - "
      end if
      if (.not. (byte_value == 9 .or. byte_value == 10 .or. &
          byte_value == 13 .or. (byte_value >= 32 .and. byte_value <= 126) .or. &
          (descriptive_comment .and. byte_value >= 128))) then
        call fail(result, trim(label) // " payload is not strict ASCII")
        return
      end if
      text(index_value:index_value) = achar(byte_value)
      if (byte_value == 10) line_start = index_value + 1
    end do
    result%status%code = status_ok
    result%status%message = "ok"
  end subroutine retained_ascii_text

  subroutine next_retained_line(text, cursor, line, has_line)
    character(len=*), intent(in) :: text
    integer, intent(inout) :: cursor
    character(len=:), allocatable, intent(out) :: line
    logical, intent(out) :: has_line
    integer :: line_end
    integer :: line_start
    integer :: newline

    if (cursor > len(text)) then
      line = ""
      has_line = .false.
      return
    end if
    line_start = cursor
    newline = index(text(line_start:), achar(10))
    if (newline == 0) then
      line_end = len(text)
      cursor = len(text) + 1
    else
      line_end = line_start + newline - 2
      cursor = line_start + newline
    end if
    if (line_end < line_start) then
      line = ""
    else
      line = text(line_start:line_end)
    end if
    if (len(line) > 0) then
      if (line(len(line):len(line)) == achar(13)) then
        if (len(line) == 1) then
          line = ""
        else
          line = line(:len(line) - 1)
        end if
      end if
    end if
    has_line = .true.
  end subroutine next_retained_line

  subroutine parse_discontinuity_line(line, result)
    character(len=*), intent(in) :: line
    type(station_catalog_result_t), intent(inout) :: result
    type(station_segment_t) :: segment
    type(sinex_epoch_result_t) :: parsed_start
    type(sinex_epoch_result_t) :: parsed_end
    character(len=1) :: discontinuity_type
    integer :: io_status

    if (len_trim(line) < 43) then
      call fail(result, "short SOLUTION/DISCONTINUITY row")
      return
    end if
    segment%code = line(2:5)
    segment%point = adjustl(line(7:8))
    read(line(10:13), *, iostat=io_status) segment%solution
    if (io_status /= 0 .or. line(15:15) /= "L") then
      call fail(result, "malformed SLR discontinuity key")
      return
    end if
    parsed_start = parse_sinex_epoch(line(17:28), .true.)
    parsed_end = parse_sinex_epoch(line(30:41), .true.)
    if (.not. parsed_start%status%is_ok()) then
      result%status = parsed_start%status
      return
    end if
    if (.not. parsed_end%status%is_ok()) then
      result%status = parsed_end%status
      return
    end if
    discontinuity_type = line(43:43)
    if (discontinuity_type /= "P" .and. discontinuity_type /= "V") then
      call fail(result, "unsupported discontinuity type")
      return
    end if
    if (discontinuity_type == "V") then
      result%status%code = status_ok
      result%status%message = "ok"
      return
    end if

    segment%open_start = parsed_start%open_bound
    segment%open_end = parsed_end%open_bound
    if (.not. segment%open_start) segment%start_tt = parsed_start%tt
    if (.not. segment%open_end) segment%end_tt = parsed_end%tt
    segment%estimate_index = find_estimate(result, segment%code, &
                                           segment%point, segment%solution)
    call append_segment(result%value%segments, segment)
    result%status%code = status_ok
    result%status%message = "ok"
  end subroutine parse_discontinuity_line

  subroutine add_implicit_segments(result)
    type(station_catalog_result_t), intent(inout) :: result
    type(station_segment_t) :: segment
    integer :: estimate_index
    integer :: peer_count
    integer :: matched_count

    do estimate_index = 1, size(result%value%estimates)
      matched_count = count_segments_for_estimate(result, estimate_index)
      if (matched_count > 1) then
        call fail(result, "station estimate maps to multiple P segments")
        return
      end if
      if (matched_count == 1) cycle
      peer_count = count_estimate_peers(result, &
          result%value%estimates(estimate_index)%code, &
          result%value%estimates(estimate_index)%point)
      if (peer_count /= 1) then
        call fail(result, "unmatched estimate is not an unambiguous singleton")
        return
      end if
      segment%code = result%value%estimates(estimate_index)%code
      segment%point = result%value%estimates(estimate_index)%point
      segment%solution = result%value%estimates(estimate_index)%solution
      segment%open_start = .true.
      segment%open_end = .true.
      segment%estimate_index = int(estimate_index, i32)
      call append_segment(result%value%segments, segment)
    end do
    result%status%code = status_ok
    result%status%message = "ok"
  end subroutine add_implicit_segments

  subroutine validate_segments(result)
    type(station_catalog_result_t), intent(inout) :: result
    integer :: left
    integer :: right
    real(r64) :: left_start
    real(r64) :: left_end
    real(r64) :: right_start
    real(r64) :: right_end

    do left = 1, size(result%value%segments)
      if (.not. result%value%segments(left)%open_start .and. &
          .not. result%value%segments(left)%open_end) then
        if (result%value%segments(left)%start_tt%jd%value() >= &
            result%value%segments(left)%end_tt%jd%value()) then
          call fail(result, "station segment has non-positive duration")
          return
        end if
      end if
      do right = left + 1, size(result%value%segments)
        if (result%value%segments(left)%code /= &
            result%value%segments(right)%code .or. &
            result%value%segments(left)%point /= &
            result%value%segments(right)%point) cycle
        if (result%value%segments(left)%solution == &
            result%value%segments(right)%solution) then
          call fail(result, "duplicate station P segment key")
          return
        end if
        left_start = segment_start(result%value%segments(left))
        left_end = segment_end(result%value%segments(left))
        right_start = segment_start(result%value%segments(right))
        right_end = segment_end(result%value%segments(right))
        if (max(left_start, right_start) < min(left_end, right_end)) then
          call fail(result, "overlapping station P segments")
          return
        end if
      end do
    end do
    result%status%code = status_ok
    result%status%message = "ok"
  end subroutine validate_segments

  pure integer function component_index(parameter)
    character(len=*), intent(in) :: parameter

    select case (trim(parameter))
    case ("STAX")
      component_index = 1
    case ("STAY")
      component_index = 2
    case ("STAZ")
      component_index = 3
    case ("VELX")
      component_index = 4
    case ("VELY")
      component_index = 5
    case ("VELZ")
      component_index = 6
    case default
      component_index = 0
    end select
  end function component_index

  pure integer function find_builder(builders, code, point, solution)
    type(estimate_builder_t), intent(in) :: builders(:)
    character(len=*), intent(in) :: code
    character(len=*), intent(in) :: point
    integer(i32), intent(in) :: solution
    integer :: index

    find_builder = 0
    do index = 1, size(builders)
      if (same_key(builders(index)%code, builders(index)%point, &
                   builders(index)%solution, code, point, solution)) then
        find_builder = index
        return
      end if
    end do
  end function find_builder

  pure integer function find_site(sites, code, point)
    type(site_entry_t), intent(in) :: sites(:)
    character(len=*), intent(in) :: code
    character(len=*), intent(in) :: point
    integer :: index

    find_site = 0
    do index = 1, size(sites)
      if (sites(index)%code == code .and. sites(index)%point == point) then
        find_site = index
        return
      end if
    end do
  end function find_site

  pure integer function find_observation(observations, code, point, solution)
    type(observation_entry_t), intent(in) :: observations(:)
    character(len=*), intent(in) :: code
    character(len=*), intent(in) :: point
    integer(i32), intent(in) :: solution
    integer :: index

    find_observation = 0
    do index = 1, size(observations)
      if (same_key(observations(index)%code, observations(index)%point, &
                   observations(index)%solution, code, point, solution)) then
        find_observation = index
        return
      end if
    end do
  end function find_observation

  pure integer function find_estimate(result, code, point, solution)
    type(station_catalog_result_t), intent(in) :: result
    character(len=*), intent(in) :: code
    character(len=*), intent(in) :: point
    integer(i32), intent(in) :: solution
    integer :: index

    find_estimate = 0
    do index = 1, size(result%value%estimates)
      if (same_key(result%value%estimates(index)%code, &
                   result%value%estimates(index)%point, &
                   result%value%estimates(index)%solution, &
                   code, point, solution)) then
        find_estimate = index
        return
      end if
    end do
  end function find_estimate

  pure integer function count_segments_for_estimate(result, estimate_index)
    type(station_catalog_result_t), intent(in) :: result
    integer, intent(in) :: estimate_index
    integer :: index

    count_segments_for_estimate = 0
    do index = 1, size(result%value%segments)
      if (result%value%segments(index)%estimate_index == estimate_index) then
        count_segments_for_estimate = count_segments_for_estimate + 1
      end if
    end do
  end function count_segments_for_estimate

  pure integer function count_estimate_peers(result, code, point)
    type(station_catalog_result_t), intent(in) :: result
    character(len=*), intent(in) :: code
    character(len=*), intent(in) :: point
    integer :: index

    count_estimate_peers = 0
    do index = 1, size(result%value%estimates)
      if (result%value%estimates(index)%code == code .and. &
          result%value%estimates(index)%point == point) then
        count_estimate_peers = count_estimate_peers + 1
      end if
    end do
  end function count_estimate_peers

  pure logical function same_key(left_code, left_point, left_solution, &
      right_code, right_point, right_solution)
    character(len=*), intent(in) :: left_code
    character(len=*), intent(in) :: left_point
    integer(i32), intent(in) :: left_solution
    character(len=*), intent(in) :: right_code
    character(len=*), intent(in) :: right_point
    integer(i32), intent(in) :: right_solution

    same_key = left_code == right_code .and. left_point == right_point .and. &
               left_solution == right_solution
  end function same_key

  pure real(r64) function segment_start(segment)
    type(station_segment_t), intent(in) :: segment

    if (segment%open_start) then
      segment_start = -huge(0.0_r64)
    else
      segment_start = segment%start_tt%jd%value()
    end if
  end function segment_start

  pure real(r64) function segment_end(segment)
    type(station_segment_t), intent(in) :: segment

    if (segment%open_end) then
      segment_end = huge(0.0_r64)
    else
      segment_end = segment%end_tt%jd%value()
    end if
  end function segment_end

  subroutine append_site(values, value)
    type(site_entry_t), allocatable, intent(inout) :: values(:)
    type(site_entry_t), intent(in) :: value
    type(site_entry_t), allocatable :: extended(:)
    integer :: count

    count = size(values)
    allocate(extended(count + 1))
    if (count > 0) extended(:count) = values
    extended(count + 1) = value
    call move_alloc(extended, values)
  end subroutine append_site

  subroutine append_observation(values, value)
    type(observation_entry_t), allocatable, intent(inout) :: values(:)
    type(observation_entry_t), intent(in) :: value
    type(observation_entry_t), allocatable :: extended(:)
    integer :: count

    count = size(values)
    allocate(extended(count + 1))
    if (count > 0) extended(:count) = values
    extended(count + 1) = value
    call move_alloc(extended, values)
  end subroutine append_observation

  subroutine append_builder(values, code, point, solution, reference_text)
    type(estimate_builder_t), allocatable, intent(inout) :: values(:)
    character(len=*), intent(in) :: code
    character(len=*), intent(in) :: point
    integer(i32), intent(in) :: solution
    character(len=*), intent(in) :: reference_text
    type(estimate_builder_t), allocatable :: extended(:)
    integer :: count

    count = size(values)
    allocate(extended(count + 1))
    if (count > 0) extended(:count) = values
    extended(count + 1)%code = code
    extended(count + 1)%point = point
    extended(count + 1)%solution = solution
    extended(count + 1)%reference_text = reference_text
    call move_alloc(extended, values)
  end subroutine append_builder

  subroutine append_segment(values, value)
    type(station_segment_t), allocatable, intent(inout) :: values(:)
    type(station_segment_t), intent(in) :: value
    type(station_segment_t), allocatable :: extended(:)
    integer :: count

    count = size(values)
    allocate(extended(count + 1))
    if (count > 0) extended(:count) = values
    extended(count + 1) = value
    call move_alloc(extended, values)
  end subroutine append_segment

  pure function sibling_path(manifest_path, filename) result(path)
    character(len=*), intent(in) :: manifest_path
    character(len=*), intent(in) :: filename
    character(len=:), allocatable :: path
    integer :: slash

    slash = max(index(manifest_path, "/", back=.true.), &
                index(manifest_path, "\", back=.true.))
    if (slash > 0) then
      path = manifest_path(:slash) // trim(filename)
    else
      path = trim(filename)
    end if
  end function sibling_path

  subroutine publish_failure(source, result)
    type(station_catalog_result_t), intent(in) :: source
    type(station_catalog_result_t), intent(out) :: result

    result%value = station_catalog_t()
    result%status = source%status
    result%has_value = .false.
  end subroutine publish_failure

  subroutine fail(result, message)
    type(station_catalog_result_t), intent(inout) :: result
    character(len=*), intent(in) :: message

    result%value = station_catalog_t()
    result%status%code = status_invalid_data
    result%status%message = message
    result%has_value = .false.
  end subroutine fail

end module apsis_itrf_ssc_reader
