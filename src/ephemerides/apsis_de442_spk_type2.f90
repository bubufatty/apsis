module apsis_de442_spk_type2
  !! Narrow, read-only DAF/SPK Type-2 reader for the pinned JPL DE442 profile.
  !! It deliberately accepts only little-endian IEEE DAF files with ND=2,
  !! NI=6, frame J2000/ICRF and Type-2 position Chebyshev segments.
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use, intrinsic :: iso_fortran_env, only: int8
  use apsis_kinds, only: i32, i64, r64
  use apsis_reference_data_io, only: load_reference_data_manifest_only, &
                                         reference_data_manifest_result_t, &
                                         reference_data_manifest_t
  use apsis_sha256, only: sha256_bytes, sha256_result_t
  use apsis_status, only: operation_status_t, status_invalid_argument, &
                              status_invalid_data, status_missing_data, status_ok, &
                              status_outside_validity
  use apsis_time_types, only: epoch_t, time_scale_tdb
  implicit none
  private

  character(len=*), parameter :: expected_format = "jpl-de442-spk-type2"
  character(len=*), parameter :: expected_provider = "NASA JPL NAIF"
  character(len=*), parameter :: expected_model = "DE442"
  character(len=*), parameter :: expected_release = "2024-05-13"
  character(len=*), parameter :: expected_conventions = &
      "DAF/SPK; ND=2; NI=6; Type 2; LTL-IEEE; geometric states"
  character(len=*), parameter :: expected_time_scale = "TDB"
  character(len=*), parameter :: expected_frame = "ICRF J2000"
  character(len=*), parameter :: expected_units = "position:m; velocity:m/s"
  character(len=*), parameter :: expected_role = "planetary-lunar-ephemeris"
  character(len=*), parameter :: expected_signal = "geometric-ephemeris-state"
  character(len=*), parameter :: expected_license = "NAIF SPICE rules"
  character(len=*), parameter :: expected_source_uri = &
      "https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets/de442s.bsp"
  character(len=*), parameter :: expected_upstream_sha256 = &
      "54D97562A5B094D298B1B8EAFA5A2E17E3E010CE85E1A366D07F003AD159323C"
  ! Selectable ephemeris binding. DE442 stays the default; DE430 is pinned the same way and
  ! exists for products whose barycentre is the DE430 one (the origins differ by about 116 km).
  integer(i32), parameter, public :: ephemeris_model_de442 = 1_i32
  integer(i32), parameter, public :: ephemeris_model_de430 = 2_i32
  character(len=*), parameter :: de430_format = "jpl-de430-spk-type2"
  character(len=*), parameter :: de430_model = "DE430"
  character(len=*), parameter :: de430_release = "2013-03-29"
  character(len=*), parameter :: de430_source_uri = &
      "https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets/de430.bsp"
  character(len=*), parameter :: de430_sha256 = &
      "6E1B277C5F07135A84950604B83E56B736BE696A7F3560BCDDB1D4AEB944FCA1"
  character(len=*), parameter :: fixture_sha256 = &
      "19CC773C60B966BD1BF47478717F6F77D4439EBE412DCFFD0D8AA709F3244820"
  character(len=*), parameter :: bad_endian_sha256 = &
      "38AD23EEA9D4A5B4B3132133FE4B6E872DC492410FFC49CB2CFC14D703112C28"
  character(len=*), parameter :: bad_type_sha256 = &
      "D6730E44AA05488A9F97B9AABA1E29D0B9F8F189F9BB5E857D69E9CA448B73C6"
  character(len=*), parameter :: daf_id = "DAF/SPK "
  character(len=*), parameter :: daf_little_endian = "LTL-IEEE"
  integer, parameter :: record_bytes = 1024
  integer, parameter :: word_bytes = 8
  integer, parameter :: maximum_segments = 256
  real(r64), parameter :: j2000_jd = 2451545.0_r64
  real(r64), parameter :: seconds_per_day = 86400.0_r64

  integer(i32), parameter, public :: ephemeris_frame_icrf_j2000 = 1_i32
  integer(i32), parameter, public :: ephemeris_body_ssb = 0_i32
  integer(i32), parameter, public :: ephemeris_body_mercury_barycenter = 1_i32
  integer(i32), parameter, public :: ephemeris_body_venus_barycenter = 2_i32
  integer(i32), parameter, public :: ephemeris_body_earth_barycenter = 3_i32
  integer(i32), parameter, public :: ephemeris_body_mars_barycenter = 4_i32
  integer(i32), parameter, public :: ephemeris_body_jupiter_barycenter = 5_i32
  integer(i32), parameter, public :: ephemeris_body_saturn_barycenter = 6_i32
  integer(i32), parameter, public :: ephemeris_body_uranus_barycenter = 7_i32
  integer(i32), parameter, public :: ephemeris_body_neptune_barycenter = 8_i32
  integer(i32), parameter, public :: ephemeris_body_pluto_barycenter = 9_i32
  integer(i32), parameter, public :: ephemeris_body_sun = 10_i32
  integer(i32), parameter, public :: ephemeris_body_mercury = 199_i32
  integer(i32), parameter, public :: ephemeris_body_venus = 299_i32
  integer(i32), parameter, public :: ephemeris_body_moon = 301_i32
  integer(i32), parameter, public :: ephemeris_body_earth = 399_i32
  integer, parameter :: strict_segment_count = 14
  integer(i32), parameter :: strict_segment_targets(strict_segment_count) = [ &
      1_i32, 2_i32, 3_i32, 4_i32, 5_i32, 6_i32, 7_i32, 8_i32, 9_i32, &
      10_i32, 301_i32, 399_i32, 199_i32, 299_i32]
  integer(i32), parameter :: strict_segment_centers(strict_segment_count) = [ &
      0_i32, 0_i32, 0_i32, 0_i32, 0_i32, 0_i32, 0_i32, 0_i32, 0_i32, &
      0_i32, 3_i32, 3_i32, 1_i32, 2_i32]
  ! Legacy compatibility values only.  They are not authenticated by an SPK
  ! manifest and are not the GM source for the joint kinematics receipt.
  real(r64), parameter, public :: de442_gm_sun_m3_per_s2 = &
      1.32712440041253311e20_r64
  real(r64), parameter, public :: de442_gm_moon_m3_per_s2 = &
      4.902800104e12_r64

  type, public :: ephemeris_state_t
    type(epoch_t) :: epoch_tdb
    integer(i32) :: target = 0_i32
    integer(i32) :: center = 0_i32
    integer(i32) :: frame = 0_i32
    character(len=:), allocatable :: model
    character(len=:), allocatable :: payload_sha256
    real(r64) :: position_m(3) = 0.0_r64
    real(r64) :: velocity_m_per_s(3) = 0.0_r64
    real(r64) :: acceleration_m_per_s2(3) = 0.0_r64
    real(r64) :: jerk_m_per_s3(3) = 0.0_r64
    real(r64) :: snap_m_per_s4(3) = 0.0_r64
  end type ephemeris_state_t

  type, public :: ephemeris_state_result_t
    type(ephemeris_state_t) :: value
    type(operation_status_t) :: status
    logical :: has_value = .false.
  end type ephemeris_state_result_t

  type, public :: de442_spk_provenance_t
    character(len=:), allocatable :: provider
    character(len=:), allocatable :: model
    character(len=:), allocatable :: release
    character(len=:), allocatable :: source_uri
    character(len=:), allocatable :: payload_sha256
    character(len=:), allocatable :: upstream_sha256
    logical :: has_value = .false.
  end type de442_spk_provenance_t

  type :: type2_segment_t
    integer(i32) :: target = 0_i32
    integer(i32) :: center = 0_i32
    integer(i32) :: frame = 0_i32
    integer(i64) :: first_address = 0_i64
    integer(i64) :: last_address = 0_i64
    integer(i64) :: record_size = 0_i64
    integer(i64) :: record_count = 0_i64
    integer :: degree = -1
    real(r64) :: start_et_seconds = 0.0_r64
    real(r64) :: end_et_seconds = 0.0_r64
    real(r64) :: initial_et_seconds = 0.0_r64
    real(r64) :: interval_seconds = 0.0_r64
  end type type2_segment_t

  type, public :: de442_spk_type2_t
    private
    type(reference_data_manifest_t) :: manifest
    integer(int8), allocatable :: payload(:)
    type(type2_segment_t), allocatable :: segments(:)
  contains
    procedure, public :: state_at => de442_state_at
    procedure, public :: barycentric_state_at => de442_barycentric_state_at
    procedure, public :: geocentric_state_at => de442_geocentric_state_at
    procedure, public :: segment_count => de442_segment_count
    procedure, public :: is_complete_kernel => de442_is_complete_kernel
    procedure, public :: provenance => de442_provenance
  end type de442_spk_type2_t

  type, public :: de442_spk_type2_result_t
    type(de442_spk_type2_t) :: value
    type(operation_status_t) :: status
    logical :: has_value = .false.
  end type de442_spk_type2_result_t

  public :: load_de442_spk_type2

contains

  function load_de442_spk_type2(manifest_path, ephemeris_model) result(result)
    character(len=*), intent(in) :: manifest_path
    integer(i32), intent(in), optional :: ephemeris_model
    type(de442_spk_type2_result_t) :: result
    integer(i32) :: model
    logical :: pinned
    type(reference_data_manifest_result_t) :: loaded_manifest
    character(len=:), allocatable :: payload_path

    loaded_manifest = load_reference_data_manifest_only(manifest_path)
    if (.not. loaded_manifest%has_value) then
      result%status = loaded_manifest%status
      return
    end if
    model = ephemeris_model_de442
    if (present(ephemeris_model)) model = ephemeris_model
    select case (model)
    case (ephemeris_model_de442)
      pinned = loaded_manifest%value%format == expected_format .and. &
          de442_manifest_is_pinned(loaded_manifest%value)
    case (ephemeris_model_de430)
      pinned = loaded_manifest%value%format == de430_format .and. &
          de430_manifest_is_pinned(loaded_manifest%value)
    case default
      pinned = .false.
    end select
    if (.not. pinned) then
      call fail_load(result, "SPK manifest does not match the selected strict ephemeris profile")
      return
    end if
    result%value%manifest = loaded_manifest%value
    payload_path = sibling_path(manifest_path, &
        loaded_manifest%value%source_filename)
    call read_payload(payload_path, result)
    if (.not. result%has_value) return
    call parse_daf_spk(result)
  end function load_de442_spk_type2

  subroutine read_payload(path, result)
    character(len=*), intent(in) :: path
    type(de442_spk_type2_result_t), intent(inout) :: result
    integer(i64) :: byte_count
    integer :: io_status
    integer :: unit
    type(sha256_result_t) :: digest
    logical :: exists

    inquire(file=path, exist=exists, size=byte_count, iostat=io_status)
    if (io_status /= 0) then
      call fail_load(result, "cannot inspect DE442 SPK payload")
      return
    end if
    if (.not. exists) then
      call fail_load(result, "DE442 SPK payload does not exist")
      return
    end if
    if (byte_count < 3_i64 * int(record_bytes, i64) .or. &
        byte_count > int(huge(0), i64)) then
      call fail_load(result, "DE442 SPK payload size is invalid")
      return
    end if
    allocate(result%value%payload(int(byte_count)), stat=io_status)
    if (io_status /= 0) then
      call fail_load(result, "cannot allocate DE442 SPK payload")
      return
    end if
    open(newunit=unit, file=path, status="old", action="read", &
         access="stream", form="unformatted", iostat=io_status)
    if (io_status /= 0) then
      call fail_load(result, "cannot open DE442 SPK payload")
      return
    end if
    read(unit, iostat=io_status) result%value%payload
    close(unit)
    if (io_status /= 0) then
      call fail_load(result, "cannot read DE442 SPK payload")
      return
    end if
    if (size(result%value%payload, kind=i64) /= result%value%manifest%byte_size) then
      call fail_load(result, &
          "captured DE442 SPK payload size does not match the manifest")
      return
    end if
    digest = sha256_bytes(result%value%payload)
    if (.not. digest%has_value .or. &
        digest%digest /= result%value%manifest%sha256) then
      call fail_load(result, &
          "captured DE442 SPK payload SHA-256 does not match the manifest")
      return
    end if
    result%status%code = status_ok
    result%status%message = "ok"
    result%has_value = .true.
  end subroutine read_payload

  subroutine parse_daf_spk(result)
    type(de442_spk_type2_result_t), intent(inout) :: result
    integer(i64) :: summary_record
    integer(i64) :: next_record
    integer(i64) :: summary_count
    integer(i64) :: summary_index
    integer(i64) :: summary_offset
    integer(i64) :: fward
    integer(i64) :: nd
    integer(i64) :: ni
    integer(i64) :: visited_records(maximum_segments)
    integer :: count
    integer :: visited_count
    logical :: valid

    valid = host_is_little_endian_ieee()
    if (.not. valid) then
      call fail_load(result, "host is not little-endian IEEE binary64")
      return
    end if
    if (bytes_text(result%value%payload, 1_i64, 8) /= daf_id .or. &
        bytes_text(result%value%payload, 89_i64, 8) /= daf_little_endian) then
      call fail_load(result, "SPK is not a little-endian IEEE DAF/SPK file")
      return
    end if
    nd = read_i32_le(result%value%payload, 9_i64, valid)
    ni = read_i32_le(result%value%payload, 13_i64, valid)
    fward = read_i32_le(result%value%payload, 77_i64, valid)
    if (.not. valid .or. nd /= 2_i64 .or. ni /= 6_i64 .or. &
        .not. valid_record_number(fward, size(result%value%payload, kind=i64))) then
      call fail_load(result, "SPK DAF header does not have ND=2, NI=6, and a valid first summary")
      return
    end if

    allocate(result%value%segments(maximum_segments))
    count = 0
    visited_records = 0_i64
    visited_count = 0
    summary_record = fward
    do
      if (.not. valid_record_number(summary_record, size(result%value%payload, kind=i64))) then
        call fail_load(result, "SPK summary record is outside the payload")
        return
      end if
      if (visited_count >= maximum_segments .or. &
          any(visited_records(:visited_count) == summary_record)) then
        call fail_load(result, "SPK summary chain is cyclic")
        return
      end if
      visited_count = visited_count + 1
      visited_records(visited_count) = summary_record
      next_record = integer_from_real(read_f64_le(result%value%payload, &
          record_offset(summary_record), valid), valid)
      if (.not. valid) then
        call fail_load(result, "SPK summary next-record value is invalid")
        return
      end if
      summary_count = integer_from_real(read_f64_le(result%value%payload, &
          record_offset(summary_record) + 16_i64, valid), valid)
      if (.not. valid .or. summary_count < 1_i64 .or. summary_count > 25_i64) then
        call fail_load(result, "SPK summary record has an invalid summary count")
        return
      end if
      do summary_index = 1_i64, summary_count
        summary_offset = record_offset(summary_record) + 24_i64 + &
            (summary_index - 1_i64) * 40_i64
        count = count + 1
        if (count > maximum_segments) then
          call fail_load(result, "SPK has more segments than this strict provider permits")
          return
        end if
        call parse_type2_summary(result%value%payload, summary_offset, &
                                 result%value%segments(count), valid)
        if (.not. valid) then
          call fail_load(result, "SPK segment is not a valid J2000 Type-2 descriptor")
          return
        end if
      end do
      if (next_record == 0_i64) exit
      if (next_record == summary_record .or. &
          .not. valid_record_number(next_record, size(result%value%payload, kind=i64))) then
        call fail_load(result, "SPK summary next-record link is invalid")
        return
      end if
      summary_record = next_record
    end do
    if (count == 0) then
      call fail_load(result, "SPK contains no Type-2 segments")
      return
    end if
    result%value%segments = result%value%segments(:count)
    if (.not. strict_de442_segment_topology(result%value%segments)) then
      call fail_load(result, &
          "SPK does not have the strict one-segment-per-target DE442 topology")
      return
    end if
    result%status%code = status_ok
    result%status%message = "ok"
    result%has_value = .true.
  end subroutine parse_daf_spk

  subroutine parse_type2_summary(payload, offset, segment, valid)
    integer(int8), intent(in) :: payload(:)
    integer(i64), intent(in) :: offset
    type(type2_segment_t), intent(out) :: segment
    logical, intent(out) :: valid
    integer(i64) :: type_code
    integer(i64) :: expected_last
    real(r64) :: raw_record_count

    valid = .false.
    segment%start_et_seconds = read_f64_le(payload, offset, valid)
    if (.not. valid) return
    segment%end_et_seconds = read_f64_le(payload, offset + 8_i64, valid)
    if (.not. valid) return
    segment%target = int(read_i32_le(payload, offset + 16_i64, valid), i32)
    if (.not. valid) return
    segment%center = int(read_i32_le(payload, offset + 20_i64, valid), i32)
    if (.not. valid) return
    segment%frame = int(read_i32_le(payload, offset + 24_i64, valid), i32)
    if (.not. valid) return
    type_code = read_i32_le(payload, offset + 28_i64, valid)
    if (.not. valid) return
    segment%first_address = read_i32_le(payload, offset + 32_i64, valid)
    if (.not. valid) return
    segment%last_address = read_i32_le(payload, offset + 36_i64, valid)
    if (.not. valid .or. segment%frame /= ephemeris_frame_icrf_j2000 .or. &
        type_code /= 2_i64 .or. segment%target == segment%center .or. &
        segment%first_address < 257_i64 .or. &
        segment%last_address < segment%first_address .or. &
        .not. ieee_is_finite(segment%start_et_seconds) .or. &
        .not. ieee_is_finite(segment%end_et_seconds) .or. &
        segment%end_et_seconds < segment%start_et_seconds) then
      valid = .false.
      return
    end if

    segment%initial_et_seconds = read_word(payload, segment%last_address - 3_i64, valid)
    if (.not. valid) return
    segment%interval_seconds = read_word(payload, segment%last_address - 2_i64, valid)
    if (.not. valid) return
    segment%record_size = integer_from_real(read_word(payload, &
        segment%last_address - 1_i64, valid), valid)
    if (.not. valid) return
    raw_record_count = read_word(payload, segment%last_address, valid)
    if (.not. valid) return
    segment%record_count = integer_from_real(raw_record_count, valid)
    if (.not. valid .or. .not. ieee_is_finite(segment%initial_et_seconds) .or. &
        .not. ieee_is_finite(segment%interval_seconds) .or. &
        segment%interval_seconds <= 0.0_r64 .or. segment%record_count < 1_i64 .or. &
        segment%record_size < 5_i64) then
      valid = .false.
      return
    end if
    if (modulo(segment%record_size - 2_i64, 3_i64) /= 0_i64) then
      valid = .false.
      return
    end if
    segment%degree = int((segment%record_size - 2_i64) / 3_i64 - 1_i64)
    if (segment%degree < 0) then
      valid = .false.
      return
    end if
    expected_last = segment%first_address + &
        segment%record_count * segment%record_size + 3_i64
    if (expected_last /= segment%last_address) then
      valid = .false.
      return
    end if
    if (.not. address_in_payload(segment%first_address, payload) .or. &
        .not. address_in_payload(segment%last_address, payload)) then
      valid = .false.
      return
    end if
    valid = .true.
  end subroutine parse_type2_summary

  pure logical function strict_de442_segment_topology(segments)
    !! Both hash-pinned DE442s payloads have one and only one segment for each
    !! declared target, all on the same closed coverage interval.  Enforcing
    !! that measured topology makes inclusive endpoint selection unambiguous;
    !! a future multi-segment kernel requires an explicit priority policy.
    type(type2_segment_t), intent(in) :: segments(:)
    integer :: expected_index, segment_index, matching_index, matches

    strict_de442_segment_topology = .false.
    if (size(segments) /= strict_segment_count) return
    do expected_index = 1, strict_segment_count
      matches = 0
      matching_index = 0
      do segment_index = 1, size(segments)
        if (segments(segment_index)%target == &
            strict_segment_targets(expected_index)) then
          matches = matches + 1
          matching_index = segment_index
        end if
      end do
      if (matches /= 1) return
      if (segments(matching_index)%center /= &
          strict_segment_centers(expected_index)) return
      if (segments(matching_index)%start_et_seconds /= &
          segments(1)%start_et_seconds .or. &
          segments(matching_index)%end_et_seconds /= &
          segments(1)%end_et_seconds) return
    end do
    strict_de442_segment_topology = .true.
  end function strict_de442_segment_topology

  function de442_state_at(self, target, center, epoch_tdb) result(result)
    class(de442_spk_type2_t), intent(in) :: self
    integer(i32), intent(in) :: target
    integer(i32), intent(in) :: center
    type(epoch_t), intent(in) :: epoch_tdb
    type(ephemeris_state_result_t) :: result
    integer :: index
    integer :: matches
    integer :: selected
    real(r64) :: et_seconds

    if (.not. allocated(self%payload) .or. .not. allocated(self%segments)) then
      call fail_state(result, status_missing_data, "DE442 SPK provider is not initialized")
      return
    end if
    if (epoch_tdb%scale /= time_scale_tdb .or. &
        .not. ieee_is_finite(epoch_tdb%jd%part1) .or. &
        .not. ieee_is_finite(epoch_tdb%jd%part2)) then
      call fail_state(result, status_invalid_argument, "DE442 state query requires a finite TDB epoch")
      return
    end if
    et_seconds = (epoch_tdb%jd%part1 - j2000_jd) * seconds_per_day + &
                 epoch_tdb%jd%part2 * seconds_per_day
    if (.not. ieee_is_finite(et_seconds)) then
      call fail_state(result, status_invalid_argument, "DE442 TDB epoch cannot be represented as ET seconds")
      return
    end if
    matches = 0
    selected = 0
    do index = 1, size(self%segments)
      if (self%segments(index)%target == target .and. &
          self%segments(index)%center == center .and. &
          et_seconds >= self%segments(index)%start_et_seconds .and. &
          et_seconds <= self%segments(index)%end_et_seconds) then
        matches = matches + 1
        selected = index
      end if
    end do
    if (matches == 0) then
      call fail_state(result, status_outside_validity, &
          "DE442 has no matching Type-2 segment at this TDB epoch")
      return
    end if
    if (matches /= 1) then
      call fail_state(result, status_invalid_data, &
          "DE442 query matches more than one Type-2 segment")
      return
    end if
    call evaluate_segment(self%payload, self%segments(selected), et_seconds, result)
    if (.not. result%has_value) return
    result%value%epoch_tdb = epoch_tdb
    result%value%target = target
    result%value%center = center
    result%value%frame = ephemeris_frame_icrf_j2000
    result%value%model = self%manifest%model
    result%value%payload_sha256 = self%manifest%sha256
  end function de442_state_at

  function de442_barycentric_state_at(self, target, epoch_tdb) result(result)
    !! Compose an arbitrary in-kernel target along its Type-2 center chain to
    !! the solar-system barycenter.  This is geometric center translation in
    !! ICRF/J2000 axes; it is not a relativistic BCRS-to-GCRS conversion.
    class(de442_spk_type2_t), intent(in) :: self
    integer(i32), intent(in) :: target
    type(epoch_t), intent(in) :: epoch_tdb
    type(ephemeris_state_result_t) :: result
    integer(i32) :: visited(maximum_segments + 1)
    real(r64) :: et_seconds
    integer :: index
    logical :: covered

    if (.not. allocated(self%payload) .or. .not. allocated(self%segments)) then
      call fail_state(result, status_missing_data, &
          "DE442 SPK provider is not initialized")
      return
    end if
    if (epoch_tdb%scale /= time_scale_tdb .or. &
        .not. ieee_is_finite(epoch_tdb%jd%part1) .or. &
        .not. ieee_is_finite(epoch_tdb%jd%part2)) then
      call fail_state(result, status_invalid_argument, &
          "DE442 barycentric query requires a finite TDB epoch")
      return
    end if
    et_seconds = (epoch_tdb%jd%part1 - j2000_jd) * seconds_per_day + &
                 epoch_tdb%jd%part2 * seconds_per_day
    if (.not. ieee_is_finite(et_seconds)) then
      call fail_state(result, status_invalid_argument, &
          "DE442 TDB epoch cannot be represented as ET seconds")
      return
    end if
    covered = .false.
    do index = 1, size(self%segments)
      if (et_seconds >= self%segments(index)%start_et_seconds .and. &
          et_seconds <= self%segments(index)%end_et_seconds) then
        covered = .true.
        exit
      end if
    end do
    if (.not. covered) then
      call fail_state(result, status_outside_validity, &
          "DE442 has no Type-2 coverage at this TDB epoch")
      return
    end if

    visited = 0_i32
    call compose_barycentric_state(self, target, epoch_tdb, et_seconds, &
        visited, 0, result)
  end function de442_barycentric_state_at

  recursive subroutine compose_barycentric_state(self, target, epoch_tdb, &
      et_seconds, visited, depth, result)
    class(de442_spk_type2_t), intent(in) :: self
    integer(i32), intent(in) :: target
    type(epoch_t), intent(in) :: epoch_tdb
    real(r64), intent(in) :: et_seconds
    integer(i32), intent(inout) :: visited(:)
    integer, intent(in) :: depth
    type(ephemeris_state_result_t), intent(out) :: result
    type(ephemeris_state_result_t) :: direct, parent
    integer :: index, matches, selected

    if (target == ephemeris_body_ssb) then
      result%value%epoch_tdb = epoch_tdb
      result%value%target = ephemeris_body_ssb
      result%value%center = ephemeris_body_ssb
      result%value%frame = ephemeris_frame_icrf_j2000
      result%value%model = self%manifest%model
      result%value%payload_sha256 = self%manifest%sha256
      result%status%code = status_ok
      result%status%message = "ok"
      result%has_value = .true.
      return
    end if
    if (depth >= size(visited)) then
      call fail_state(result, status_invalid_data, &
          "DE442 Type-2 center chain exceeds the guarded depth")
      return
    end if
    if (depth > 0) then
      if (any(visited(:depth) == target)) then
        call fail_state(result, status_invalid_data, &
            "DE442 Type-2 center chain is cyclic")
        return
      end if
    end if
    visited(depth + 1) = target

    matches = 0
    selected = 0
    do index = 1, size(self%segments)
      if (self%segments(index)%target == target .and. &
          et_seconds >= self%segments(index)%start_et_seconds .and. &
          et_seconds <= self%segments(index)%end_et_seconds) then
        matches = matches + 1
        selected = index
      end if
    end do
    if (matches == 0) then
      call fail_state(result, status_outside_validity, &
          "DE442 has no segment for the barycentric target at this epoch")
      return
    end if
    if (matches /= 1) then
      call fail_state(result, status_invalid_data, &
          "DE442 barycentric target matches more than one Type-2 segment")
      return
    end if

    direct = self%state_at(target, self%segments(selected)%center, epoch_tdb)
    if (.not. direct%has_value) then
      result = direct
      return
    end if
    call compose_barycentric_state(self, self%segments(selected)%center, &
        epoch_tdb, et_seconds, visited, depth + 1, parent)
    if (.not. parent%has_value) then
      result = parent
      return
    end if

    result = direct
    result%value%position_m = direct%value%position_m + parent%value%position_m
    result%value%velocity_m_per_s = direct%value%velocity_m_per_s + &
                                    parent%value%velocity_m_per_s
    result%value%acceleration_m_per_s2 = &
        direct%value%acceleration_m_per_s2 + parent%value%acceleration_m_per_s2
    result%value%jerk_m_per_s3 = direct%value%jerk_m_per_s3 + &
                                 parent%value%jerk_m_per_s3
    result%value%snap_m_per_s4 = direct%value%snap_m_per_s4 + &
                                 parent%value%snap_m_per_s4
    if (.not. all(ieee_is_finite(result%value%position_m)) .or. &
        .not. all(ieee_is_finite(result%value%velocity_m_per_s)) .or. &
        .not. all(ieee_is_finite(result%value%acceleration_m_per_s2)) .or. &
        .not. all(ieee_is_finite(result%value%jerk_m_per_s3)) .or. &
        .not. all(ieee_is_finite(result%value%snap_m_per_s4))) then
      call fail_state(result, status_invalid_data, &
          "DE442 barycentric Type-2 composition is not finite")
      return
    end if
    result%value%target = target
    result%value%center = ephemeris_body_ssb
  end subroutine compose_barycentric_state

  function de442_geocentric_state_at(self, target, epoch_tdb) result(result)
    !! Compose the DE442 Type-2 tree into a geometric Earth-centered state.
    !!
    !! The returned axes are parallel to ICRF/J2000.  This is a geometric
    !! center translation, not a relativistic BCRS-to-GCRS transformation.
    class(de442_spk_type2_t), intent(in) :: self
    integer(i32), intent(in) :: target
    type(epoch_t), intent(in) :: epoch_tdb
    type(ephemeris_state_result_t) :: result
    type(ephemeris_state_result_t) :: earth_from_emb
    type(ephemeris_state_result_t) :: emb_from_ssb
    type(ephemeris_state_result_t) :: target_component

    select case (target)
    case (ephemeris_body_moon)
      target_component = self%state_at(ephemeris_body_moon, &
          ephemeris_body_earth_barycenter, epoch_tdb)
      if (.not. target_component%has_value) then
        result = target_component
        return
      end if
      earth_from_emb = self%state_at(ephemeris_body_earth, &
          ephemeris_body_earth_barycenter, epoch_tdb)
      if (.not. earth_from_emb%has_value) then
        result = earth_from_emb
        return
      end if
      result%value%position_m = target_component%value%position_m - &
                                earth_from_emb%value%position_m
      result%value%velocity_m_per_s = &
          target_component%value%velocity_m_per_s - &
          earth_from_emb%value%velocity_m_per_s
      result%value%acceleration_m_per_s2 = &
          target_component%value%acceleration_m_per_s2 - &
          earth_from_emb%value%acceleration_m_per_s2
      result%value%jerk_m_per_s3 = target_component%value%jerk_m_per_s3 - &
                                   earth_from_emb%value%jerk_m_per_s3
      result%value%snap_m_per_s4 = target_component%value%snap_m_per_s4 - &
                                   earth_from_emb%value%snap_m_per_s4
    case (ephemeris_body_sun)
      target_component = self%state_at(ephemeris_body_sun, &
          ephemeris_body_ssb, epoch_tdb)
      if (.not. target_component%has_value) then
        result = target_component
        return
      end if
      emb_from_ssb = self%state_at(ephemeris_body_earth_barycenter, &
          ephemeris_body_ssb, epoch_tdb)
      if (.not. emb_from_ssb%has_value) then
        result = emb_from_ssb
        return
      end if
      earth_from_emb = self%state_at(ephemeris_body_earth, &
          ephemeris_body_earth_barycenter, epoch_tdb)
      if (.not. earth_from_emb%has_value) then
        result = earth_from_emb
        return
      end if
      result%value%position_m = target_component%value%position_m - &
          emb_from_ssb%value%position_m - earth_from_emb%value%position_m
      result%value%velocity_m_per_s = &
          target_component%value%velocity_m_per_s - &
          emb_from_ssb%value%velocity_m_per_s - &
          earth_from_emb%value%velocity_m_per_s
      result%value%acceleration_m_per_s2 = &
          target_component%value%acceleration_m_per_s2 - &
          emb_from_ssb%value%acceleration_m_per_s2 - &
          earth_from_emb%value%acceleration_m_per_s2
      result%value%jerk_m_per_s3 = target_component%value%jerk_m_per_s3 - &
          emb_from_ssb%value%jerk_m_per_s3 - &
          earth_from_emb%value%jerk_m_per_s3
      result%value%snap_m_per_s4 = target_component%value%snap_m_per_s4 - &
          emb_from_ssb%value%snap_m_per_s4 - &
          earth_from_emb%value%snap_m_per_s4
    case default
      call fail_state(result, status_invalid_argument, &
          "DE442 geocentric profile supports only Sun and Moon targets")
      return
    end select

    if (.not. all(ieee_is_finite(result%value%position_m)) .or. &
        .not. all(ieee_is_finite(result%value%velocity_m_per_s)) .or. &
        .not. all(ieee_is_finite(result%value%acceleration_m_per_s2)) .or. &
        .not. all(ieee_is_finite(result%value%jerk_m_per_s3)) .or. &
        .not. all(ieee_is_finite(result%value%snap_m_per_s4))) then
      call fail_state(result, status_invalid_data, &
          "DE442 geocentric state composition is not finite")
      return
    end if
    result%value%epoch_tdb = epoch_tdb
    result%value%target = target
    result%value%center = ephemeris_body_earth
    result%value%frame = ephemeris_frame_icrf_j2000
    result%value%model = self%manifest%model
    result%value%payload_sha256 = self%manifest%sha256
    result%status%code = status_ok
    result%status%message = "ok"
    result%has_value = .true.
  end function de442_geocentric_state_at

  subroutine evaluate_segment(payload, segment, et_seconds, result)
    integer(int8), intent(in) :: payload(:)
    type(type2_segment_t), intent(in) :: segment
    real(r64), intent(in) :: et_seconds
    type(ephemeris_state_result_t), intent(inout) :: result
    integer(i64) :: record_index
    integer(i64) :: address
    integer :: component
    logical :: valid
    real(r64) :: midpoint
    real(r64) :: radius
    real(r64) :: tau
    real(r64) :: position_km
    real(r64) :: velocity_km_per_s
    real(r64) :: acceleration_km_per_s2
    real(r64) :: jerk_km_per_s3
    real(r64) :: snap_km_per_s4

    record_index = int(floor((et_seconds - segment%initial_et_seconds) / &
        segment%interval_seconds), i64) + 1_i64
    if (record_index == segment%record_count + 1_i64 .and. &
        et_seconds == segment%end_et_seconds) record_index = segment%record_count
    if (record_index < 1_i64 .or. record_index > segment%record_count) then
      call fail_state(result, status_invalid_data, "DE442 segment record selection is invalid")
      return
    end if
    address = segment%first_address + (record_index - 1_i64) * segment%record_size
    midpoint = read_word(payload, address, valid)
    if (.not. valid) then
      call fail_state(result, status_invalid_data, "DE442 Type-2 record midpoint is invalid")
      return
    end if
    radius = read_word(payload, address + 1_i64, valid)
    if (.not. valid .or. .not. ieee_is_finite(radius) .or. radius <= 0.0_r64) then
      call fail_state(result, status_invalid_data, "DE442 Type-2 record radius is invalid")
      return
    end if
    tau = (et_seconds - midpoint) / radius
    if (.not. ieee_is_finite(tau) .or. abs(tau) > 1.0_r64 + 32.0_r64 * epsilon(1.0_r64)) then
      call fail_state(result, status_invalid_data, "DE442 Type-2 record does not cover query epoch")
      return
    end if
    tau = max(-1.0_r64, min(1.0_r64, tau))
    do component = 1, 3
      call evaluate_chebyshev(payload, address + 2_i64 + &
          int(component - 1, i64) * int(segment%degree + 1, i64), &
          segment%degree, tau, radius, position_km, velocity_km_per_s, &
          acceleration_km_per_s2, jerk_km_per_s3, snap_km_per_s4, valid)
      if (.not. valid) then
        call fail_state(result, status_invalid_data, "DE442 Type-2 coefficients are invalid")
        return
      end if
      result%value%position_m(component) = position_km * 1000.0_r64
      result%value%velocity_m_per_s(component) = velocity_km_per_s * 1000.0_r64
      result%value%acceleration_m_per_s2(component) = &
          acceleration_km_per_s2 * 1000.0_r64
      result%value%jerk_m_per_s3(component) = jerk_km_per_s3 * 1000.0_r64
      result%value%snap_m_per_s4(component) = snap_km_per_s4 * 1000.0_r64
    end do
    if (.not. all(ieee_is_finite(result%value%position_m)) .or. &
        .not. all(ieee_is_finite(result%value%velocity_m_per_s)) .or. &
        .not. all(ieee_is_finite(result%value%acceleration_m_per_s2)) .or. &
        .not. all(ieee_is_finite(result%value%jerk_m_per_s3)) .or. &
        .not. all(ieee_is_finite(result%value%snap_m_per_s4))) then
      call fail_state(result, status_invalid_data, "DE442 Type-2 state is not finite")
      return
    end if
    result%status%code = status_ok
    result%status%message = "ok"
    result%has_value = .true.
  end subroutine evaluate_segment

  subroutine evaluate_chebyshev(payload, first_address, degree, tau, radius, &
                                position, velocity, acceleration, jerk, snap, valid)
    integer(int8), intent(in) :: payload(:)
    integer(i64), intent(in) :: first_address
    integer, intent(in) :: degree
    real(r64), intent(in) :: tau
    real(r64), intent(in) :: radius
    real(r64), intent(out) :: position
    real(r64), intent(out) :: velocity
    real(r64), intent(out) :: acceleration
    real(r64), intent(out) :: jerk
    real(r64), intent(out) :: snap
    logical, intent(out) :: valid
    integer :: order
    real(r64) :: coefficient
    real(r64) :: t_previous
    real(r64) :: t_current
    real(r64) :: t_next
    real(r64) :: derivative_previous
    real(r64) :: derivative_current
    real(r64) :: derivative_next
    real(r64) :: second_derivative_previous
    real(r64) :: second_derivative_current
    real(r64) :: second_derivative_next
    real(r64) :: third_derivative_previous
    real(r64) :: third_derivative_current
    real(r64) :: third_derivative_next
    real(r64) :: fourth_derivative_previous
    real(r64) :: fourth_derivative_current
    real(r64) :: fourth_derivative_next

    valid = .false.
    coefficient = read_word(payload, first_address, valid)
    if (.not. valid) return
    position = coefficient
    velocity = 0.0_r64
    acceleration = 0.0_r64
    jerk = 0.0_r64
    snap = 0.0_r64
    if (degree == 0) then
      valid = ieee_is_finite(position)
      return
    end if
    coefficient = read_word(payload, first_address + 1_i64, valid)
    if (.not. valid) return
    position = position + coefficient * tau
    velocity = coefficient
    t_previous = 1.0_r64
    t_current = tau
    derivative_previous = 0.0_r64
    derivative_current = 1.0_r64
    second_derivative_previous = 0.0_r64
    second_derivative_current = 0.0_r64
    third_derivative_previous = 0.0_r64
    third_derivative_current = 0.0_r64
    fourth_derivative_previous = 0.0_r64
    fourth_derivative_current = 0.0_r64
    do order = 2, degree
      coefficient = read_word(payload, first_address + int(order, i64), valid)
      if (.not. valid) return
      t_next = 2.0_r64 * tau * t_current - t_previous
      derivative_next = 2.0_r64 * t_current + 2.0_r64 * tau * derivative_current - &
          derivative_previous
      second_derivative_next = 4.0_r64 * derivative_current + &
          2.0_r64 * tau * second_derivative_current - &
          second_derivative_previous
      third_derivative_next = 6.0_r64 * second_derivative_current + &
          2.0_r64 * tau * third_derivative_current - &
          third_derivative_previous
      fourth_derivative_next = 8.0_r64 * third_derivative_current + &
          2.0_r64 * tau * fourth_derivative_current - &
          fourth_derivative_previous
      position = position + coefficient * t_next
      velocity = velocity + coefficient * derivative_next
      acceleration = acceleration + coefficient * second_derivative_next
      jerk = jerk + coefficient * third_derivative_next
      snap = snap + coefficient * fourth_derivative_next
      t_previous = t_current
      t_current = t_next
      derivative_previous = derivative_current
      derivative_current = derivative_next
      second_derivative_previous = second_derivative_current
      second_derivative_current = second_derivative_next
      third_derivative_previous = third_derivative_current
      third_derivative_current = third_derivative_next
      fourth_derivative_previous = fourth_derivative_current
      fourth_derivative_current = fourth_derivative_next
    end do
    velocity = velocity / radius
    acceleration = acceleration / radius / radius
    jerk = jerk / radius / radius / radius
    snap = snap / radius / radius / radius / radius
    valid = ieee_is_finite(position) .and. ieee_is_finite(velocity) .and. &
        ieee_is_finite(acceleration) .and. ieee_is_finite(jerk) .and. &
        ieee_is_finite(snap)
  end subroutine evaluate_chebyshev

  pure integer function de442_segment_count(self)
    class(de442_spk_type2_t), intent(in) :: self

    de442_segment_count = 0
    if (allocated(self%segments)) de442_segment_count = size(self%segments)
  end function de442_segment_count

  function de442_provenance(self) result(provenance)
    class(de442_spk_type2_t), intent(in) :: self
    type(de442_spk_provenance_t) :: provenance

    if (.not. allocated(self%payload) .or. &
        .not. allocated(self%manifest%provider) .or. &
        .not. allocated(self%manifest%model) .or. &
        .not. allocated(self%manifest%release) .or. &
        .not. allocated(self%manifest%source_uri) .or. &
        .not. allocated(self%manifest%sha256) .or. &
        .not. allocated(self%manifest%upstream_sha256)) return
    provenance%provider = self%manifest%provider
    provenance%model = self%manifest%model
    provenance%release = self%manifest%release
    provenance%source_uri = self%manifest%source_uri
    provenance%payload_sha256 = self%manifest%sha256
    provenance%upstream_sha256 = self%manifest%upstream_sha256
    provenance%has_value = .true.
  end function de442_provenance

  pure logical function de442_is_complete_kernel(self)
    class(de442_spk_type2_t), intent(in) :: self

    de442_is_complete_kernel = .false.
    if (.not. allocated(self%manifest%sha256)) return
    if (.not. allocated(self%manifest%upstream_sha256)) return
    de442_is_complete_kernel = &
        (self%manifest%sha256 == expected_upstream_sha256 .and. &
         self%manifest%upstream_sha256 == expected_upstream_sha256) .or. &
        (self%manifest%sha256 == de430_sha256 .and. &
         self%manifest%upstream_sha256 == de430_sha256)
  end function de442_is_complete_kernel

  pure logical function de430_manifest_is_pinned(manifest)
    type(reference_data_manifest_t), intent(in) :: manifest

    de430_manifest_is_pinned = .false.
    if (.not. allocated(manifest%provider)) return
    if (.not. allocated(manifest%model)) return
    if (.not. allocated(manifest%release)) return
    if (.not. allocated(manifest%source_uri)) return
    if (.not. allocated(manifest%sha256)) return
    if (.not. allocated(manifest%upstream_sha256)) return
    if (.not. allocated(manifest%conventions)) return
    if (.not. allocated(manifest%time_scale)) return
    if (.not. allocated(manifest%reference_frame)) return
    if (.not. allocated(manifest%units)) return
    if (.not. allocated(manifest%model_role)) return
    if (.not. allocated(manifest%signal_class)) return
    de430_manifest_is_pinned = manifest%provider == expected_provider .and. &
        manifest%model == de430_model .and. &
        manifest%release == de430_release .and. &
        manifest%source_uri == de430_source_uri .and. &
        manifest%sha256 == de430_sha256 .and. &
        manifest%upstream_sha256 == de430_sha256 .and. &
        manifest%conventions == expected_conventions .and. &
        manifest%time_scale == expected_time_scale .and. &
        manifest%reference_frame == expected_frame .and. &
        manifest%units == expected_units .and. &
        manifest%model_role == expected_role .and. &
        manifest%signal_class == expected_signal
  end function de430_manifest_is_pinned

  pure logical function de442_manifest_is_pinned(manifest)
    type(reference_data_manifest_t), intent(in) :: manifest

    de442_manifest_is_pinned = .false.
    if (.not. allocated(manifest%provider)) return
    if (.not. allocated(manifest%model)) return
    if (.not. allocated(manifest%release)) return
    if (.not. allocated(manifest%source_uri)) return
    if (.not. allocated(manifest%sha256)) return
    if (.not. allocated(manifest%upstream_sha256)) return
    if (.not. allocated(manifest%conventions)) return
    if (.not. allocated(manifest%time_scale)) return
    if (.not. allocated(manifest%reference_frame)) return
    if (.not. allocated(manifest%units)) return
    if (.not. allocated(manifest%model_role)) return
    if (.not. allocated(manifest%signal_class)) return
    if (.not. allocated(manifest%license)) return
    de442_manifest_is_pinned = manifest%provider == expected_provider .and. &
        manifest%model == expected_model .and. &
        manifest%release == expected_release .and. &
        manifest%conventions == expected_conventions .and. &
        manifest%time_scale == expected_time_scale .and. &
        manifest%reference_frame == expected_frame .and. &
        manifest%units == expected_units
    if (.not. de442_manifest_is_pinned) return
    de442_manifest_is_pinned = manifest%model_role == expected_role .and. &
        manifest%signal_class == expected_signal .and. &
        manifest%license == expected_license .and. &
        manifest%upstream_sha256 == expected_upstream_sha256 .and. &
        de442_payload_identity_is_pinned(manifest)
  end function de442_manifest_is_pinned

  pure logical function de442_payload_identity_is_pinned(manifest)
    type(reference_data_manifest_t), intent(in) :: manifest

    de442_payload_identity_is_pinned = .false.
    select case (manifest%sha256)
    case (fixture_sha256, expected_upstream_sha256)
      de442_payload_identity_is_pinned = &
          manifest%source_uri == expected_source_uri
    case (bad_endian_sha256, bad_type_sha256)
      de442_payload_identity_is_pinned = manifest%source_uri == &
          "negative-control-derived-from-DE442.type2.fixture.bsp"
    end select
  end function de442_payload_identity_is_pinned

  pure logical function host_is_little_endian_ieee()
    integer(int8) :: one_bytes(8)
    real(r64) :: one

    one_bytes = [0_int8, 0_int8, 0_int8, 0_int8, 0_int8, 0_int8, -16_int8, 63_int8]
    one = transfer(one_bytes, one)
    host_is_little_endian_ieee = ieee_is_finite(one) .and. one == 1.0_r64
  end function host_is_little_endian_ieee

  pure logical function valid_record_number(record, byte_count)
    integer(i64), intent(in) :: record
    integer(i64), intent(in) :: byte_count

    valid_record_number = record >= 1_i64 .and. &
        record_offset(record) + int(record_bytes, i64) - 1_i64 <= byte_count
  end function valid_record_number

  pure integer(i64) function record_offset(record)
    integer(i64), intent(in) :: record

    record_offset = (record - 1_i64) * int(record_bytes, i64) + 1_i64
  end function record_offset

  pure logical function address_in_payload(address, payload)
    integer(i64), intent(in) :: address
    integer(int8), intent(in) :: payload(:)

    address_in_payload = address >= 1_i64 .and. &
        (address - 1_i64) * int(word_bytes, i64) + int(word_bytes, i64) <= &
        size(payload, kind=i64)
  end function address_in_payload

  real(r64) function read_word(payload, address, valid)
    integer(int8), intent(in) :: payload(:)
    integer(i64), intent(in) :: address
    logical, intent(out) :: valid
    integer(i64) :: offset

    valid = address_in_payload(address, payload)
    if (.not. valid) then
      read_word = 0.0_r64
      return
    end if
    offset = (address - 1_i64) * int(word_bytes, i64) + 1_i64
    read_word = read_f64_le(payload, offset, valid)
  end function read_word

  real(r64) function read_f64_le(bytes, offset, valid)
    integer(int8), intent(in) :: bytes(:)
    integer(i64), intent(in) :: offset
    logical, intent(out) :: valid
    integer(int8) :: word(8)
    integer :: first

    valid = offset >= 1_i64 .and. offset + 7_i64 <= size(bytes, kind=i64)
    if (.not. valid) then
      read_f64_le = 0.0_r64
      return
    end if
    first = int(offset)
    word = bytes(first:first + 7)
    read_f64_le = transfer(word, read_f64_le)
    valid = ieee_is_finite(read_f64_le)
  end function read_f64_le

  integer(i64) function read_i32_le(bytes, offset, valid)
    integer(int8), intent(in) :: bytes(:)
    integer(i64), intent(in) :: offset
    logical, intent(out) :: valid
    integer :: first
    integer(i64) :: unsigned

    valid = offset >= 1_i64 .and. offset + 3_i64 <= size(bytes, kind=i64)
    if (.not. valid) then
      read_i32_le = 0_i64
      return
    end if
    first = int(offset)
    unsigned = int(iand(int(bytes(first), i32), 255_i32), i64) + &
        shiftl(int(iand(int(bytes(first + 1), i32), 255_i32), i64), 8) + &
        shiftl(int(iand(int(bytes(first + 2), i32), 255_i32), i64), 16) + &
        shiftl(int(iand(int(bytes(first + 3), i32), 255_i32), i64), 24)
    if (unsigned >= 2147483648_i64) unsigned = unsigned - 4294967296_i64
    read_i32_le = unsigned
  end function read_i32_le

  integer(i64) function integer_from_real(value, valid)
    real(r64), intent(in) :: value
    logical, intent(inout) :: valid

    integer_from_real = 0_i64
    if (.not. valid .or. .not. ieee_is_finite(value) .or. &
        abs(value) > real(huge(0_i64), r64) .or. value /= anint(value)) then
      valid = .false.
      return
    end if
    integer_from_real = int(value, i64)
  end function integer_from_real

  pure function bytes_text(bytes, offset, count) result(text)
    integer(int8), intent(in) :: bytes(:)
    integer(i64), intent(in) :: offset
    integer, intent(in) :: count
    character(len=count) :: text
    integer :: index
    logical :: valid

    valid = offset >= 1_i64 .and. offset + int(count - 1, i64) <= size(bytes, kind=i64)
    if (.not. valid) then
      text = ""
      return
    end if
    do index = 1, count
      text(index:index) = achar(iand(int(bytes(int(offset) + index - 1), i32), 255_i32))
    end do
  end function bytes_text

  pure function sibling_path(manifest_path, filename) result(path)
    character(len=*), intent(in) :: manifest_path
    character(len=*), intent(in) :: filename
    character(len=:), allocatable :: path
    integer :: separator

    separator = scan(trim(manifest_path), "/\", back=.true.)
    if (separator == 0) then
      path = trim(filename)
    else
      path = manifest_path(:separator) // trim(filename)
    end if
  end function sibling_path

  subroutine fail_load(result, message)
    type(de442_spk_type2_result_t), intent(inout) :: result
    character(len=*), intent(in) :: message

    result%value = de442_spk_type2_t()
    result%status%code = status_invalid_data
    result%status%message = message
    result%has_value = .false.
  end subroutine fail_load

  subroutine fail_state(result, code, message)
    type(ephemeris_state_result_t), intent(inout) :: result
    integer, intent(in) :: code
    character(len=*), intent(in) :: message

    result%value = ephemeris_state_t()
    result%status%code = int(code, i32)
    result%status%message = message
    result%has_value = .false.
  end subroutine fail_state

end module apsis_de442_spk_type2
