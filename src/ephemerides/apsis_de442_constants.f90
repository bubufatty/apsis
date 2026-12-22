module apsis_de442_constants
  !! Strict, hash-pinned DE442 planetary/lunar GM profile.
  !!
  !! The trajectory SPK does not authenticate mass parameters.  This module
  !! therefore binds the SI values separately to the official JPL/NAIF DE442
  !! technical-comments document and exposes no caller-selected production GM.
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use, intrinsic :: iso_fortran_env, only: int8
  use apsis_kinds, only: i32, i64, r64
  use apsis_de442_spk_type2, only: ephemeris_model_de430, ephemeris_model_de442
  use apsis_reference_data_io, only: load_reference_data_manifest_only, &
      reference_data_manifest_result_t, reference_data_manifest_t
  use apsis_sha256, only: sha256_bytes, sha256_result_t
  use apsis_status, only: operation_status_t, status_invalid_data, &
                              status_missing_data, status_ok
  implicit none
  private

  integer, parameter, public :: de442_gm_body_count = 14
  character(len=*), parameter :: expected_format = "jpl-de442-gm-constants"
  character(len=*), parameter :: expected_provider = "NASA JPL NAIF"
  character(len=*), parameter :: expected_model = "DE442 GM constants"
  character(len=*), parameter :: expected_release = "2024-05-13"
  character(len=*), parameter :: expected_source_filename = "DE442.constants"
  character(len=*), parameter :: expected_retrieved_utc = "2026-08-09T04:48:41Z"
  integer(i64), parameter :: expected_payload_bytes = 711_i64
  character(len=*), parameter :: expected_source_uri = &
      "https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets/" // &
      "de442_tech-comments.txt"
  character(len=*), parameter :: expected_payload_sha256 = &
      "F8BF339AF9F90A31D5902D4E92FFE8903FCF744A876E544F41766FB0F179C943"
  character(len=*), parameter :: expected_upstream_sha256 = &
      "1722F24A198FE54F8C25AE089CCFD06EFD4BF22092E71DA5D9D410040AF5F666"
  character(len=*), parameter :: expected_conventions = &
      "DE442 technical comments; NAIF body identifiers; GMB for 3; GM3 for 399"
  character(len=*), parameter :: expected_units = "NAIF body id; GM:m3/s2"
  character(len=*), parameter :: expected_policy = &
      "Exact decimal transcription of official KM**3/SEC**2 column; " // &
      "multiplied by 1e9 to SI; explicit target aliases"
  character(len=*), parameter :: expected_signal = &
      "planetary-lunar-mass-parameters"
  character(len=*), parameter :: expected_role = &
      "ephemeris-mass-parameter-profile"
  character(len=*), parameter :: expected_license = "NAIF SPICE rules"
  character(len=*), parameter :: payload_schema = &
      "utopia-de442-gm-constants-v1"
  character(len=*), parameter :: payload_profile = &
      "DE442_TECH_COMMENTS_GM_V1"
  character(len=*), parameter :: payload_units = "m3/s2"

  integer(i32), parameter :: expected_body_ids(de442_gm_body_count) = [ &
      1_i32, 2_i32, 3_i32, 4_i32, 5_i32, 6_i32, 7_i32, 8_i32, 9_i32, &
      10_i32, 199_i32, 299_i32, 301_i32, 399_i32]
  character(len=3), parameter :: expected_symbols(de442_gm_body_count) = [ &
      character(len=3) :: "GM1", "GM2", "GMB", "GM4", "GM5", "GM6", &
      "GM7", "GM8", "GM9", "GMS", "GM1", "GM2", "GMM", "GM3"]
  character(len=3), parameter :: expected_id_tokens(de442_gm_body_count) = [ &
      character(len=3) :: "1", "2", "3", "4", "5", "6", "7", "8", "9", &
      "10", "199", "299", "301", "399"]
  character(len=24), parameter :: expected_gm_tokens(de442_gm_body_count) = [ &
      character(len=24) :: "2.2031868551e13", "3.24858592000e14", &
      "4.03503235648e14", "4.2828375816e13", "1.26712764100000e17", &
      "3.7940584841800e16", "5.794556400000e15", "6.836527100580e15", &
      "9.75500000e11", "1.32712440041253311e20", "2.2031868551e13", &
      "3.24858592000e14", "4.902800104e12", "3.98600435544e14"]
  real(r64), parameter :: expected_gm_m3_per_s2(de442_gm_body_count) = [ &
      2.2031868551e13_r64, 3.24858592000e14_r64, 4.03503235648e14_r64, &
      4.2828375816e13_r64, 1.26712764100000e17_r64, &
      3.7940584841800e16_r64, 5.794556400000e15_r64, &
      6.836527100580e15_r64, 9.75500000e11_r64, &
      1.32712440041253311e20_r64, 2.2031868551e13_r64, &
      3.24858592000e14_r64, 4.902800104e12_r64, 3.98600435544e14_r64]

  character(len=24), parameter :: de430_gm_tokens(de442_gm_body_count) = [ &
      character(len=24) :: "2.2031780000000019e13", &
      "3.2485859200000003e14", &
      "4.0350323550225977e14", &
      "4.2828375214000018e13", &
      "1.2671276480000020e17", &
      "3.7940585200000002e16", &
      "5.7945486000000075e15", &
      "6.8365271005800234e15", &
      "9.7700000000000069e11", &
      "1.3271244004193938e20", &
      "2.2031780000000019e13", &
      "3.2485859200000003e14", &
      "4.9028000661637952e12", &
      "3.9860043543609597e14"]
  real(r64), parameter :: de430_gm_m3_per_s2(de442_gm_body_count) = [ &
      2.2031780000000019e13_r64, &
      3.2485859200000003e14_r64, &
      4.0350323550225977e14_r64, &
      4.2828375214000018e13_r64, &
      1.2671276480000020e17_r64, &
      3.7940585200000002e16_r64, &
      5.7945486000000075e15_r64, &
      6.8365271005800234e15_r64, &
      9.7700000000000069e11_r64, &
      1.3271244004193938e20_r64, &
      2.2031780000000019e13_r64, &
      3.2485859200000003e14_r64, &
      4.9028000661637952e12_r64, &
      3.9860043543609597e14_r64]

  ! Everything that differs between the selectable GM profiles.
  type :: gm_profile_t
    character(len=32) :: format = ""
    character(len=32) :: source_filename = ""
    character(len=32) :: provider = ""
    character(len=32) :: model = ""
    character(len=16) :: release = ""
    character(len=24) :: retrieved_utc = ""
    character(len=96) :: source_uri = ""
    character(len=64) :: payload_sha256 = ""
    character(len=64) :: upstream_sha256 = ""
    character(len=96) :: conventions = ""
    character(len=128) :: policy = ""
    character(len=40) :: license = ""
    character(len=32) :: payload_profile = ""
    integer(i64) :: payload_bytes = 0_i64
    character(len=24) :: gm_tokens(de442_gm_body_count) = ""
    real(r64) :: gm(de442_gm_body_count) = 0.0_r64
    logical :: known = .false.
  end type gm_profile_t

  type, public :: de442_constants_provenance_t
    character(len=:), allocatable :: provider
    character(len=:), allocatable :: model
    character(len=:), allocatable :: release
    character(len=:), allocatable :: source_uri
    character(len=:), allocatable :: payload_sha256
    character(len=:), allocatable :: upstream_sha256
    character(len=:), allocatable :: units
    logical :: has_value = .false.
  end type de442_constants_provenance_t

  type, public :: de442_gm_result_t
    integer(i32) :: body_id = 0_i32
    real(r64) :: gm_m3_per_s2 = 0.0_r64
    character(len=:), allocatable :: source_symbol
    type(operation_status_t) :: status
    logical :: has_value = .false.
  end type de442_gm_result_t

  type, public :: de442_constants_t
    private
    type(reference_data_manifest_t) :: manifest
    integer(i32) :: body_ids(de442_gm_body_count) = 0_i32
    character(len=3) :: source_symbols(de442_gm_body_count) = ""
    real(r64) :: gm_m3_per_s2(de442_gm_body_count) = 0.0_r64
    integer(i32) :: ephemeris_model = ephemeris_model_de442
    logical :: initialized = .false.
  contains
    procedure, public :: gm_for_body => constants_gm_for_body
    procedure, public :: is_initialized => constants_is_initialized
    procedure, public :: provenance => constants_provenance
  end type de442_constants_t

  type, public :: de442_constants_result_t
    type(de442_constants_t) :: value
    type(operation_status_t) :: status
    logical :: has_value = .false.
  end type de442_constants_result_t

  public :: load_de442_constants

contains

  pure function selected_profile(model) result(profile)
    integer(i32), intent(in) :: model
    type(gm_profile_t) :: profile

    select case (model)
    case (ephemeris_model_de442)
      profile%format = expected_format
      profile%source_filename = expected_source_filename
      profile%provider = expected_provider
      profile%model = expected_model
      profile%release = expected_release
      profile%retrieved_utc = expected_retrieved_utc
      profile%source_uri = expected_source_uri
      profile%payload_sha256 = expected_payload_sha256
      profile%upstream_sha256 = expected_upstream_sha256
      profile%conventions = expected_conventions
      profile%policy = expected_policy
      profile%license = expected_license
      profile%payload_profile = payload_profile
      profile%payload_bytes = expected_payload_bytes
      profile%gm_tokens = expected_gm_tokens
      profile%gm = expected_gm_m3_per_s2
      profile%known = .true.
    case (ephemeris_model_de430)
      profile%format = "jpl-de430-gm-constants"
      profile%source_filename = "DE430.constants"
      profile%provider = "NASA JPL"
      profile%model = "DE430 GM constants"
      profile%release = "2013-03-29"
      profile%retrieved_utc = "2026-10-24T04:17:00Z"
      profile%source_uri = "https://ssd.jpl.nasa.gov/ftp/eph/planets/ascii/de430/header.430_572"
      profile%payload_sha256 = "B5DE9F0B33E40264D3EFC2F1B81B31F02C547BD918534381B63A855E6A20FBA1"
      profile%upstream_sha256 = "88372B58E30AC39DC506C38BB7705F023B8E4496BE94E9DFBFBD5B9AB82E386B"
      profile%conventions = "DE430 header constants; NAIF body identifiers; GMB for 3; GM3 and GMM from GMB and EMRAT"
      profile%policy = "Exact decimal conversion of header AU**3/day**2 values with header AU; 17 significant digits"
      profile%license = "NASA JPL public ephemeris data"
      profile%payload_profile = "DE430_JPL_HEADER_GM_V1"
      profile%payload_bytes = 801_i64
      profile%gm_tokens = de430_gm_tokens
      profile%gm = de430_gm_m3_per_s2
      profile%known = .true.
    end select
  end function selected_profile

  function load_de442_constants(manifest_path, ephemeris_model) result(result)
    character(len=*), intent(in) :: manifest_path
    integer(i32), intent(in), optional :: ephemeris_model
    type(de442_constants_result_t) :: result
    type(gm_profile_t) :: profile
    type(reference_data_manifest_result_t) :: loaded_manifest
    character(len=:), allocatable :: payload_path

    loaded_manifest = load_reference_data_manifest_only(manifest_path)
    if (.not. loaded_manifest%has_value) then
      result%status = loaded_manifest%status
      return
    end if
    if (present(ephemeris_model)) result%value%ephemeris_model = ephemeris_model
    profile = selected_profile(result%value%ephemeris_model)
    if (.not. profile%known .or. &
        loaded_manifest%value%format /= trim(profile%format) .or. &
        .not. manifest_is_pinned(loaded_manifest%value, profile)) then
      call fail_load(result, "DE442 constants manifest does not match the strict profile")
      return
    end if

    payload_path = sibling_path(manifest_path, &
        loaded_manifest%value%source_filename)
    call read_constants_payload(payload_path, loaded_manifest%value, result)
    if (.not. result%has_value) return
    result%value%manifest = loaded_manifest%value
    result%value%initialized = .true.
    result%status%code = status_ok
    result%status%message = "ok"
  end function load_de442_constants

  subroutine read_constants_payload(path, manifest, result)
    character(len=*), intent(in) :: path
    type(reference_data_manifest_t), intent(in) :: manifest
    type(de442_constants_result_t), intent(inout) :: result
    integer(int8), allocatable :: bytes(:)
    type(sha256_result_t) :: digest
    integer(i64) :: byte_count
    integer :: unit, io_status
    logical :: exists

    inquire(file=path, exist=exists, size=byte_count, iostat=io_status)
    if (io_status /= 0) then
      call fail_load(result, "cannot inspect DE442 constants payload")
      return
    end if
    if (.not. exists) then
      call fail_load(result, "captured DE442 constants payload does not exist")
      return
    end if
    if (byte_count /= manifest%byte_size .or. byte_count < 1_i64 .or. &
        byte_count > int(huge(0), i64)) then
      call fail_load(result, &
          "captured DE442 constants payload size does not match the manifest")
      return
    end if
    allocate(bytes(int(byte_count)), stat=io_status)
    if (io_status /= 0) then
      call fail_load(result, "cannot allocate DE442 constants payload")
      return
    end if
    open(newunit=unit, file=trim(path), status="old", action="read", &
         access="stream", form="unformatted", iostat=io_status)
    if (io_status /= 0) then
      call fail_load(result, "cannot open DE442 constants payload")
      return
    end if
    read(unit, iostat=io_status) bytes
    close(unit)
    if (io_status /= 0) then
      call fail_load(result, "cannot read DE442 constants payload")
      return
    end if
    digest = sha256_bytes(bytes)
    if (.not. digest%has_value .or. digest%digest /= manifest%sha256) then
      call fail_load(result, &
          "captured DE442 constants payload SHA-256 does not match the manifest")
      return
    end if
    call parse_constants_payload(bytes, result)
  end subroutine read_constants_payload

  subroutine parse_constants_payload(bytes, result)
    integer(int8), intent(in) :: bytes(:)
    type(de442_constants_result_t), intent(inout) :: result
    character(len=:), allocatable :: text, line, key, value
    character(len=:), allocatable :: schema_value, profile_value
    type(gm_profile_t) :: profile
    character(len=:), allocatable :: source_hash_value, units_value
    character(len=:), allocatable :: id_token, symbol_token, gm_token
    integer(i32) :: body_id
    integer :: byte_index, code, position, newline_offset, separator
    integer :: io_status, record_count, declared_count
    real(r64) :: gm
    logical :: valid

    profile = selected_profile(result%value%ephemeris_model)
    allocate(character(len=size(bytes)) :: text)
    do byte_index = 1, size(bytes)
      code = iand(int(bytes(byte_index), i32), 255_i32)
      if (.not. ((code >= 32 .and. code <= 126) .or. code == 9 .or. &
                 code == 10 .or. code == 13)) then
        call fail_load(result, "DE442 constants payload is not strict ASCII text")
        return
      end if
      text(byte_index:byte_index) = achar(code)
    end do

    record_count = 0
    declared_count = -1
    position = 1
    do while (position <= len(text))
      newline_offset = index(text(position:), achar(10))
      if (newline_offset == 0) then
        line = text(position:)
        position = len(text) + 1
      else
        if (newline_offset == 1) then
          line = ""
        else
          line = text(position:position + newline_offset - 2)
        end if
        position = position + newline_offset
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
      line = trim(line)
      if (len(line) == 0) cycle
      if (line(1:1) == "#") cycle
      separator = index(line, "=")
      if (separator <= 1 .or. separator >= len(line)) then
        call fail_load(result, "malformed DE442 constants entry")
        return
      end if
      key = trim(line(:separator - 1))
      value = trim(adjustl(line(separator + 1:)))
      select case (key)
      case ("schema")
        if (allocated(schema_value)) then
          call fail_load(result, "duplicate DE442 constants schema")
          return
        end if
        schema_value = value
      case ("profile")
        if (allocated(profile_value)) then
          call fail_load(result, "duplicate DE442 constants profile")
          return
        end if
        profile_value = value
      case ("source_document_sha256")
        if (allocated(source_hash_value)) then
          call fail_load(result, "duplicate DE442 constants source hash")
          return
        end if
        source_hash_value = value
      case ("units")
        if (allocated(units_value)) then
          call fail_load(result, "duplicate DE442 constants units")
          return
        end if
        units_value = value
      case ("record_count")
        if (declared_count >= 0) then
          call fail_load(result, "duplicate DE442 constants record count")
          return
        end if
        if (value /= "14") then
          call fail_load(result, "invalid DE442 constants record count")
          return
        end if
        declared_count = de442_gm_body_count
      case ("body_gm")
        if (record_count >= de442_gm_body_count) then
          call fail_load(result, "too many DE442 body GM records")
          return
        end if
        call split_exact_three(value, id_token, symbol_token, gm_token, valid)
        if (.not. valid) then
          call fail_load(result, "invalid DE442 body GM record")
          return
        end if
        if (len(symbol_token) /= 3) then
          call fail_load(result, "invalid DE442 body GM record")
          return
        end if
        if (id_token /= trim(expected_id_tokens(record_count + 1)) .or. &
            symbol_token /= expected_symbols(record_count + 1) .or. &
            gm_token /= trim(profile%gm_tokens(record_count + 1))) then
          call fail_load(result, &
              "DE442 body GM tokens do not match the strict profile")
          return
        end if
        body_id = 0_i32
        gm = 0.0_r64
        read(id_token, *, iostat=io_status) body_id
        if (io_status == 0) read(gm_token, *, iostat=io_status) gm
        if (io_status /= 0 .or. .not. ieee_is_finite(gm) .or. gm <= 0.0_r64) then
          call fail_load(result, "invalid DE442 body GM value")
          return
        end if
        record_count = record_count + 1
        if (body_id /= expected_body_ids(record_count) .or. &
            symbol_token /= expected_symbols(record_count) .or. &
            gm /= profile%gm(record_count)) then
          call fail_load(result, &
              "DE442 body GM record does not match the strict profile")
          return
        end if
        result%value%body_ids(record_count) = body_id
        result%value%source_symbols(record_count) = symbol_token
        result%value%gm_m3_per_s2(record_count) = gm
      case default
        call fail_load(result, "unknown DE442 constants entry")
        return
      end select
    end do

    if (.not. allocated(schema_value) .or. .not. allocated(profile_value) .or. &
        .not. allocated(source_hash_value) .or. .not. allocated(units_value)) then
      call fail_load(result, "DE442 constants payload header is incomplete")
      return
    end if
    if (schema_value /= payload_schema .or. profile_value /= trim(profile%payload_profile) .or. &
        source_hash_value /= trim(profile%upstream_sha256) .or. &
        units_value /= payload_units .or. &
        declared_count /= de442_gm_body_count .or. &
        record_count /= de442_gm_body_count) then
      call fail_load(result, &
          "DE442 constants payload does not match the strict profile")
      return
    end if
    result%has_value = .true.
  end subroutine parse_constants_payload

  function constants_gm_for_body(self, body_id) result(result)
    class(de442_constants_t), intent(in) :: self
    integer(i32), intent(in) :: body_id
    type(de442_gm_result_t) :: result
    integer :: index

    result%body_id = body_id
    if (.not. self%initialized) then
      result%status%code = status_missing_data
      result%status%message = "DE442 constants provider is not initialized"
      return
    end if
    do index = 1, de442_gm_body_count
      if (self%body_ids(index) == body_id) then
        result%gm_m3_per_s2 = self%gm_m3_per_s2(index)
        result%source_symbol = self%source_symbols(index)
        result%status%code = status_ok
        result%status%message = "ok"
        result%has_value = .true.
        return
      end if
    end do
    result%status%code = status_missing_data
    if (body_id == 0_i32) then
      result%status%message = "the solar-system barycenter has no target GM by definition"
    else
      result%status%message = "DE442 constants profile has no GM for the requested body"
    end if
  end function constants_gm_for_body

  pure logical function constants_is_initialized(self)
    class(de442_constants_t), intent(in) :: self
    type(gm_profile_t) :: profile

    profile = selected_profile(self%ephemeris_model)
    constants_is_initialized = self%initialized .and. profile%known .and. &
        all(self%body_ids == expected_body_ids) .and. &
        all(self%source_symbols == expected_symbols) .and. &
        all(self%gm_m3_per_s2 == profile%gm)
  end function constants_is_initialized

  function constants_provenance(self) result(provenance)
    class(de442_constants_t), intent(in) :: self
    type(de442_constants_provenance_t) :: provenance

    if (.not. self%initialized) return
    provenance%provider = self%manifest%provider
    provenance%model = self%manifest%model
    provenance%release = self%manifest%release
    provenance%source_uri = self%manifest%source_uri
    provenance%payload_sha256 = self%manifest%sha256
    provenance%upstream_sha256 = self%manifest%upstream_sha256
    provenance%units = self%manifest%units
    provenance%has_value = .true.
  end function constants_provenance

  pure logical function manifest_is_pinned(manifest, profile)
    type(reference_data_manifest_t), intent(in) :: manifest
    type(gm_profile_t), intent(in) :: profile

    manifest_is_pinned = .false.
    if (.not. allocated(manifest%schema) .or. &
        .not. allocated(manifest%format) .or. &
        .not. allocated(manifest%source_filename) .or. &
        .not. allocated(manifest%provider) .or. &
        .not. allocated(manifest%model) .or. &
        .not. allocated(manifest%release) .or. &
        .not. allocated(manifest%retrieved_utc) .or. &
        .not. allocated(manifest%source_uri) .or. &
        .not. allocated(manifest%sha256) .or. &
        .not. allocated(manifest%upstream_sha256) .or. &
        .not. allocated(manifest%conventions) .or. &
        .not. allocated(manifest%time_scale) .or. &
        .not. allocated(manifest%reference_frame) .or. &
        .not. allocated(manifest%units) .or. &
        .not. allocated(manifest%extraction_policy) .or. &
        .not. allocated(manifest%signal_class) .or. &
        .not. allocated(manifest%model_role) .or. &
        .not. allocated(manifest%license)) return
    manifest_is_pinned = &
        (manifest%schema == "apsis-reference-data-manifest-v1" .or. &
         manifest%schema == "utopia-reference-data-manifest-v1") .and. &
        manifest%format == trim(profile%format) .and. &
        manifest%source_filename == trim(profile%source_filename) .and. &
        manifest%provider == trim(profile%provider) .and. &
        manifest%model == trim(profile%model) .and. &
        manifest%release == trim(profile%release) .and. &
        manifest%retrieved_utc == trim(profile%retrieved_utc) .and. &
        manifest%source_uri == trim(profile%source_uri) .and. &
        manifest%byte_size == profile%payload_bytes .and. &
        manifest%sha256 == trim(profile%payload_sha256) .and. &
        manifest%upstream_sha256 == trim(profile%upstream_sha256) .and. &
        manifest%conventions == trim(profile%conventions) .and. &
        manifest%time_scale == "not-applicable" .and. &
        manifest%reference_frame == "not-applicable" .and. &
        manifest%units == expected_units .and. &
        manifest%extraction_policy == trim(profile%policy) .and. &
        manifest%signal_class == expected_signal .and. &
        manifest%model_role == expected_role .and. &
        manifest%license == trim(profile%license) .and. &
        manifest_has_no_extra_fields(manifest)
  end function manifest_is_pinned

  pure logical function manifest_has_no_extra_fields(manifest)
    type(reference_data_manifest_t), intent(in) :: manifest

    manifest_has_no_extra_fields = &
        .not. allocated(manifest%constituent) .and. &
        .not. allocated(manifest%tide_band_policy) .and. &
        .not. allocated(manifest%vector_basis) .and. &
        .not. allocated(manifest%earth_model) .and. &
        .not. allocated(manifest%normalization) .and. &
        .not. allocated(manifest%tide_system) .and. &
        .not. allocated(manifest%argument_convention) .and. &
        .not. allocated(manifest%geocenter_convention) .and. &
        .not. allocated(manifest%solid_earth_response) .and. &
        .not. allocated(manifest%package_sha256) .and. &
        .not. allocated(manifest%decompressed_sha256) .and. &
        .not. allocated(manifest%netcdf_layout) .and. &
        .not. allocated(manifest%longitude_convention) .and. &
        .not. allocated(manifest%latitude_convention) .and. &
        .not. allocated(manifest%wet_mask_policy) .and. &
        .not. allocated(manifest%converter_policy) .and. &
        .not. allocated(manifest%longitude_variable) .and. &
        .not. allocated(manifest%latitude_variable) .and. &
        .not. allocated(manifest%wet_mask_variable) .and. &
        .not. allocated(manifest%elevation_real_variable) .and. &
        .not. allocated(manifest%elevation_imag_variable) .and. &
        .not. allocated(manifest%longitude_dimension) .and. &
        .not. allocated(manifest%latitude_dimension) .and. &
        .not. manifest%has_reference_epoch .and. &
        .not. manifest%has_reference_epoch_mjd .and. &
        .not. manifest%has_maximum_degree .and. &
        .not. manifest%has_maximum_order .and. &
        .not. manifest%has_constituent_count .and. &
        .not. manifest%has_upstream_maximum_degree .and. &
        .not. manifest%has_temporal_maximum_degree .and. &
        .not. manifest%has_upstream_temporal_maximum_degree .and. &
        .not. manifest%has_earth_gravity_constant .and. &
        .not. manifest%has_reference_radius .and. &
        .not. manifest%has_valid_from_mjd .and. &
        .not. manifest%has_valid_until_mjd .and. &
        .not. manifest%has_center_of_mass_correction .and. &
        .not. manifest%center_of_mass_correction_applied
  end function manifest_has_no_extra_fields

  pure subroutine split_exact_three(value, first, second, third, valid)
    character(len=*), intent(in) :: value
    character(len=:), allocatable, intent(out) :: first, second, third
    logical, intent(out) :: valid
    integer :: position

    position = 1
    call take_token(value, position, first, valid)
    if (.not. valid) return
    call take_token(value, position, second, valid)
    if (.not. valid) return
    call take_token(value, position, third, valid)
    if (.not. valid) return
    do while (position <= len(value))
      if (.not. token_separator(value(position:position))) exit
      position = position + 1
    end do
    valid = position > len(value)
  end subroutine split_exact_three

  pure subroutine take_token(value, position, token, valid)
    character(len=*), intent(in) :: value
    integer, intent(inout) :: position
    character(len=:), allocatable, intent(out) :: token
    logical, intent(out) :: valid
    integer :: first

    do while (position <= len(value))
      if (.not. token_separator(value(position:position))) exit
      position = position + 1
    end do
    if (position > len(value)) then
      token = ""
      valid = .false.
      return
    end if
    first = position
    do while (position <= len(value))
      if (token_separator(value(position:position))) exit
      position = position + 1
    end do
    token = value(first:position - 1)
    valid = len(token) > 0
  end subroutine take_token

  pure logical function token_separator(character_value)
    character(len=1), intent(in) :: character_value

    token_separator = character_value == " " .or. character_value == achar(9)
  end function token_separator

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
    type(de442_constants_result_t), intent(inout) :: result
    character(len=*), intent(in) :: message

    result%value = de442_constants_t()
    result%status%code = status_invalid_data
    result%status%message = message
    result%has_value = .false.
  end subroutine fail_load

end module apsis_de442_constants
