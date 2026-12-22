module apsis_icgem_gravity
  !! Strict reader for the pinned WHU-CASM ICGEM static-gravity profile.
  !!
  !! This profile accepts a complete ``errors=formal`` ``gfc`` field in the
  !! exact upstream layout. Time-variable and other legal ICGEM profiles are
  !! deliberately rejected: they require separate, explicit providers.
  use, intrinsic :: iso_fortran_env, only: int8
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use apsis_kinds, only: i32, i64, r64
  use apsis_reference_data_io, only: load_reference_data_manifest_only, &
                                         reference_data_manifest_result_t, &
                                         reference_data_manifest_t
  use apsis_sha256, only: sha256_bytes, sha256_file, sha256_result_t
  use apsis_status, only: operation_status_t, status_invalid_argument, &
                              status_invalid_data, status_missing_data, status_ok
  implicit none
  private

  character(len=*), parameter :: expected_format = "icgem-static-gravity"
  character(len=*), parameter :: expected_model = "WHU-CASM-UGM2025_2159"
  character(len=*), parameter :: expected_release = "2026-06-30"
  character(len=*), parameter :: expected_units = &
      "fully-normalized dimensionless coefficients; GM:m3/s2; radius:m"
  character(len=*), parameter :: expected_normalization = "fully_normalized"
  character(len=*), parameter :: expected_tide_system = "zero_tide"
  character(len=*), parameter :: expected_model_role = "static-high-resolution"
  character(len=*), parameter :: expected_signal_class = &
      "static-external-gravitational-potential"
  integer(i64), parameter :: expected_upstream_maximum_degree = 2190_i64
  real(r64), parameter :: expected_gm_m3_s2 = 3.986004415e14_r64
  real(r64), parameter :: expected_radius_m = 6.3781363e6_r64
  ! These anchor both the small regression extraction and an external full
  ! WHU field to the one published archive.  A syntactically valid manifest
  ! must not be able to relabel a different coefficient set as this model.
  character(len=*), parameter :: expected_whu_payload_sha256 = &
      "9C86E4DA1E67330ECD20C459F760210FDB204A8227673A6B0FD3DE42B2D4A512"
  character(len=*), parameter :: expected_whu_package_sha256 = &
      "6D4D1DDEB08971C726E0CB3EE173A3BDD6604F00252D16A5FC5C8C3635F2CCED"

  character(len=*), parameter :: egm_model = "EGM2008"
  character(len=*), parameter :: egm_release = "2008-03-29"
  character(len=*), parameter :: egm_tide_system = "tide_free"
  character(len=*), parameter :: egm_model_role = "static-historical-reference"
  integer(i64), parameter :: egm_upstream_maximum_degree = 2190_i64
  ! EGM2008 is distributed as a headerless coefficient stream.  Retaining its
  ! raw digest here prevents a valid ICGEM conversion from being relabelled as
  ! EGM2008 merely by changing manifest metadata.
  character(len=*), parameter :: expected_egm_payload_sha256 = &
      "7E448AAC4E1B8E63955890CBCA08286018ECC6D203E074A64BA5BDE21851438A"

  character(len=*), parameter :: cache_schema = &
      "apsis-icgem-binary-cache-v1"
  character(len=*), parameter :: cache_magic = &
      "apsis_ICGEM_CACHE_V1"
  character(len=*), parameter :: cache_suffix = &
      ".apsis-cache-v1.bin"
  character(len=*), parameter :: cache_receipt_suffix = &
      ".apsis-cache-v1.receipt"
  integer(i32), parameter :: cache_endian_marker = int(z'01020304', i32)
  real(r64), parameter :: cache_real_marker = 1.234567890123456_r64
  integer(i64), parameter :: cache_fixed_byte_count = 240_i64

  type :: icgem_binary_cache_receipt_t
    character(len=64) :: source_manifest_sha256 = ""
    character(len=64) :: source_payload_sha256 = ""
    integer(i64) :: source_payload_byte_size = -1_i64
    character(len=256) :: cache_filename = ""
    integer(i64) :: cache_byte_size = -1_i64
    character(len=64) :: cache_sha256 = ""
    integer :: maximum_degree = -1
    integer(i64) :: coefficient_count = -1_i64
  end type icgem_binary_cache_receipt_t

  type, public :: gravity_coefficient_t
    real(r64) :: cbar = 0.0_r64
    real(r64) :: sbar = 0.0_r64
    real(r64) :: sigma_cbar = 0.0_r64
    real(r64) :: sigma_sbar = 0.0_r64
    type(operation_status_t) :: status
    logical :: has_value = .false.
  end type gravity_coefficient_t

  type, public :: icgem_static_gravity_t
    private
    type(reference_data_manifest_t) :: manifest
    character(len=:), allocatable :: header_model_name
    character(len=:), allocatable :: header_tide_system
    integer :: header_max_degree = -1
    real(r64) :: header_gm_m3_s2 = 0.0_r64
    !! The payload header remains immutable provenance.  Estimation may
    !! rebase the dimensional GM multiplying the dimensionless C/S field;
    !! that active value is deliberately stored separately.
    real(r64) :: active_gm_m3_s2 = 0.0_r64
    integer :: active_gm_rebase_count = 0
    real(r64) :: header_reference_radius_m = 0.0_r64
    real(r64), allocatable :: cbar(:)
    real(r64), allocatable :: sbar(:)
    real(r64), allocatable :: sigma_cbar(:)
    real(r64), allocatable :: sigma_sbar(:)
  contains
    procedure, public :: model_name => gravity_model_name
    procedure, public :: max_degree => gravity_max_degree
    procedure, public :: gm => gravity_gm
    procedure, public :: header_gm => gravity_header_gm
    procedure, public :: gm_rebase_count => gravity_gm_rebase_count
    procedure, public :: gm_is_estimated => gravity_gm_is_estimated
    procedure, public :: reference_radius => gravity_reference_radius
    procedure, public :: tide_system => gravity_tide_system
    procedure, public :: coefficient => gravity_coefficient
    procedure, public :: copy_coefficients => gravity_copy_coefficients
  end type icgem_static_gravity_t

  type, public :: icgem_static_gravity_result_t
    type(icgem_static_gravity_t) :: value
    type(operation_status_t) :: status
    type(operation_status_t) :: cache_status
    logical :: has_value = .false.
    logical :: cache_hit = .false.
    logical :: cache_written = .false.
  end type icgem_static_gravity_result_t

  public :: load_icgem_static_gravity

contains

  function load_icgem_static_gravity(manifest_path, cache_mode) result(result)
    character(len=*), intent(in) :: manifest_path
    character(len=*), intent(in), optional :: cache_mode
    type(icgem_static_gravity_result_t) :: result
    type(icgem_static_gravity_result_t) :: candidate
    type(reference_data_manifest_result_t) :: loaded_manifest
    type(sha256_result_t) :: manifest_digest
    type(operation_status_t) :: cache_write_status
    character(len=:), allocatable :: payload_path
    character(len=:), allocatable :: binary_cache_path
    character(len=:), allocatable :: receipt_path
    character(len=16) :: policy

    loaded_manifest = load_reference_data_manifest_only(manifest_path)
    if (.not. loaded_manifest%has_value) then
      result%status = loaded_manifest%status
      return
    end if
    if (trim(loaded_manifest%value%format) /= expected_format .or. &
        .not. gravity_manifest_is_pinned(loaded_manifest%value)) then
      call fail_model(result, "gravity manifest does not match a pinned static-field contract")
      return
    end if

    manifest_digest = sha256_file(manifest_path)
    if (.not. manifest_digest%has_value) then
      result%status = manifest_digest%status
      return
    end if
    payload_path = sibling_path(manifest_path, &
        loaded_manifest%value%source_filename)
    binary_cache_path = payload_path // cache_suffix
    receipt_path = payload_path // cache_receipt_suffix
    policy = icgem_cache_policy()
    if (present(cache_mode)) then
      select case (trim(cache_mode))
      case ("auto", "off", "rebuild")
        policy = trim(cache_mode)
      case default
        call fail_model(result, "ICGEM cache mode must be auto, off, or rebuild", &
            status_invalid_argument)
        return
      end select
    else if (loaded_manifest%value%maximum_degree < 360_i64) then
      policy = "off"
    end if

    if (trim(policy) == "auto") then
      call read_icgem_binary_cache(binary_cache_path, receipt_path, &
          loaded_manifest%value, manifest_digest%digest, candidate)
      if (candidate%has_value) then
        candidate%cache_hit = .true.
        candidate%cache_status%code = status_ok
        candidate%cache_status%message = "ok"
        result = candidate
        return
      end if
      result%cache_status = candidate%status
    end if

    call read_icgem_static_field(payload_path, loaded_manifest%value, candidate)
    result = candidate
    if (.not. result%has_value) return
    if (trim(policy) == "off") then
      result%cache_status%code = status_ok
      result%cache_status%message = "binary coefficient cache disabled"
      return
    end if

    call write_icgem_binary_cache(binary_cache_path, receipt_path, &
        loaded_manifest%value, manifest_digest%digest, result%value, &
        cache_write_status)
    result%cache_status = cache_write_status
    result%cache_written = cache_write_status%code == status_ok
  end function load_icgem_static_gravity

  subroutine read_icgem_static_field(path, manifest, result)
    character(len=*), intent(in) :: path
    type(reference_data_manifest_t), intent(in) :: manifest
    type(icgem_static_gravity_result_t), intent(inout) :: result
    integer(int8), allocatable :: bytes(:)
    integer(int8) :: trailing_byte
    type(sha256_result_t) :: digest
    character(len=1024) :: line
    character(len=:), allocatable :: retained_line
    character(len=64) :: key
    character(len=64) :: record_type
    character(len=:), allocatable :: value
    logical, allocatable :: seen(:)
    logical :: in_header
    logical :: in_data
    logical :: saw_product_type
    logical :: saw_modelname
    logical :: saw_gm
    logical :: saw_radius
    logical :: saw_max_degree
    logical :: saw_errors
    logical :: saw_norm
    logical :: saw_tide_system
    logical :: saw_column_labels
    integer :: io_status
    integer :: tail_status
    integer :: close_status
    integer :: unit
    integer :: cursor
    integer :: degree
    integer :: order
    integer :: packed
    integer(i64) :: coefficient_count
    real(r64) :: cbar
    real(r64) :: sbar
    real(r64) :: sigma_cbar
    real(r64) :: sigma_sbar
    integer(i64) :: byte_count
    logical :: exists
    logical :: has_line

    in_header = .false.
    in_data = .false.
    saw_product_type = .false.
    saw_modelname = .false.
    saw_gm = .false.
    saw_radius = .false.
    saw_max_degree = .false.
    saw_errors = .false.
    saw_norm = .false.
    saw_tide_system = .false.
    saw_column_labels = .false.

    inquire(file=path, exist=exists, size=byte_count, iostat=io_status)
    if (io_status /= 0) then
      call fail_model(result, "cannot inspect ICGEM gravity payload")
      return
    end if
    if (.not. exists) then
      call fail_model(result, "ICGEM gravity payload does not exist", status_missing_data)
      return
    end if
    if (byte_count /= manifest%byte_size .or. byte_count <= 0_i64 .or. &
        byte_count > int(huge(0), i64)) then
      call fail_model(result, "ICGEM gravity payload size does not match manifest")
      return
    end if
    allocate(bytes(int(byte_count)), stat=io_status)
    if (io_status /= 0) then
      call fail_model(result, "cannot allocate retained ICGEM gravity payload")
      return
    end if
    open(newunit=unit, file=path, access="stream", form="unformatted", &
         status="old", action="read", iostat=io_status)
    if (io_status /= 0) then
      call fail_model(result, "cannot open ICGEM gravity payload")
      return
    end if
    read(unit, iostat=io_status) bytes
    read(unit, iostat=tail_status) trailing_byte
    if (io_status /= 0 .or. tail_status >= 0) then
      close(unit)
      call fail_model(result, "ICGEM gravity payload cannot be retained exactly")
      return
    end if
    digest = sha256_bytes(bytes)
    if (.not. digest%has_value) then
      close(unit)
      call fail_model(result, digest%status%message)
      return
    end if
    if (digest%digest /= manifest%sha256) then
      close(unit)
      call fail_model(result, "ICGEM gravity payload SHA-256 does not match manifest")
      return
    end if
    if (.not. retained_bytes_are_ascii(bytes)) then
      close(unit)
      call fail_model(result, "ICGEM gravity payload is not strict ASCII")
      return
    end if

    cursor = 1
    do
      call next_retained_line(bytes, cursor, retained_line, has_line)
      if (.not. has_line) exit
      if (len(retained_line) >= len(line)) then
        close(unit)
        call fail_model(result, "cannot read ICGEM gravity payload")
        return
      end if
      line = ""
      line = retained_line
      key = first_token(line)

      if (.not. in_header) then
        if (trim(key) == "begin_of_head") in_header = .true.
        cycle
      end if

      if (.not. in_data) then
        if (trim(key) == "end_of_head") then
          ! Some official ICGEM products (including the WHU-CASM release)
          ! omit the optional ``norm`` row even though the manifest pins the
          ! coefficient normalization.  Permit that exact, provenance-bound
          ! omission; an unpinned or differently normalized manifest remains
          ! rejected before the payload is opened.
          if (.not. header_is_complete(saw_product_type, saw_modelname, saw_gm, &
              saw_radius, saw_max_degree, saw_errors, &
              saw_norm .or. manifest_normalization_is_pinned(manifest), &
              saw_tide_system)) then
            close(unit)
            call fail_model(result, "ICGEM gravity header is incomplete")
            return
          end if
          if (.not. header_matches_manifest(result%value, manifest)) then
            close(unit)
            call fail_model(result, "ICGEM gravity header does not match manifest")
            return
          end if
          coefficient_count = packed_count(result%value%header_max_degree)
          if (coefficient_count <= 0_i64 .or. coefficient_count > int(huge(0), i64)) then
            close(unit)
            call fail_model(result, "ICGEM maximum degree cannot be allocated")
            return
          end if
          allocate(result%value%cbar(int(coefficient_count)), &
                   result%value%sbar(int(coefficient_count)), &
                   result%value%sigma_cbar(int(coefficient_count)), &
                   result%value%sigma_sbar(int(coefficient_count)), &
                   seen(int(coefficient_count)), stat=io_status)
          if (io_status /= 0) then
            close(unit)
            call fail_model(result, "cannot allocate ICGEM gravity coefficients")
            return
          end if
          result%value%cbar = 0.0_r64
          result%value%sbar = 0.0_r64
          result%value%sigma_cbar = 0.0_r64
          result%value%sigma_sbar = 0.0_r64
          seen = .false.
          in_data = .true.
          cycle
        end if
        if (len_trim(line) == 0) cycle
        value = after_first_token(line)
        select case (trim(key))
        case ("product_type")
          if (saw_product_type .or. trim(value) /= "gravity_field") then
            close(unit)
            call fail_model(result, "invalid ICGEM product_type")
            return
          end if
          saw_product_type = .true.
        case ("modelname")
          if (saw_modelname .or. len_trim(value) == 0) then
            close(unit)
            call fail_model(result, "invalid ICGEM modelname")
            return
          end if
          result%value%header_model_name = trim(value)
          saw_modelname = .true.
        case ("earth_gravity_constant")
          if (saw_gm) then
            close(unit)
            call fail_model(result, "invalid ICGEM earth_gravity_constant")
            return
          end if
          if (.not. read_finite_scalar(value, result%value%header_gm_m3_s2)) then
            close(unit)
            call fail_model(result, "invalid ICGEM earth_gravity_constant")
            return
          end if
          if (result%value%header_gm_m3_s2 <= 0.0_r64) then
            close(unit)
            call fail_model(result, "invalid ICGEM earth_gravity_constant")
            return
          end if
          saw_gm = .true.
        case ("radius")
          if (saw_radius) then
            close(unit)
            call fail_model(result, "invalid ICGEM radius")
            return
          end if
          if (.not. read_finite_scalar(value, &
              result%value%header_reference_radius_m)) then
            close(unit)
            call fail_model(result, "invalid ICGEM radius")
            return
          end if
          if (result%value%header_reference_radius_m <= 0.0_r64) then
            close(unit)
            call fail_model(result, "invalid ICGEM radius")
            return
          end if
          saw_radius = .true.
        case ("max_degree")
          if (saw_max_degree) then
            close(unit)
            call fail_model(result, "invalid ICGEM max_degree")
            return
          end if
          if (.not. read_nonnegative_integer(value, degree)) then
            close(unit)
            call fail_model(result, "invalid ICGEM max_degree")
            return
          end if
          result%value%header_max_degree = degree
          saw_max_degree = .true.
        case ("errors")
          if (saw_errors .or. .not. supported_errors(value)) then
            close(unit)
            call fail_model(result, "invalid ICGEM errors metadata")
            return
          end if
          saw_errors = .true.
        case ("norm")
          if (saw_norm .or. trim(value) /= expected_normalization) then
            close(unit)
            call fail_model(result, "ICGEM norm must be fully_normalized")
            return
          end if
          saw_norm = .true.
        case ("tide_system")
          if (saw_tide_system .or. .not. supported_tide_system(value)) then
            close(unit)
            call fail_model(result, "invalid ICGEM tide_system")
            return
          end if
          result%value%header_tide_system = trim(value)
          saw_tide_system = .true.
        case ("key")
          if (saw_column_labels .or. field_count(line) /= 9) then
            close(unit)
            call fail_model(result, "invalid ICGEM gfc column-label row")
            return
          end if
          saw_column_labels = .true.
        case default
          close(unit)
          call fail_model(result, "unknown ICGEM gravity header row")
          return
        end select
        cycle
      end if

      if (len_trim(line) == 0 .or. trim(key) /= "gfc" .or. &
          field_count(line) /= 7) then
        close(unit)
        call fail_model(result, "ICGEM static field accepts complete gfc rows only")
        return
      end if
      record_type = ""
      read(line, *, iostat=io_status) record_type, degree, order, cbar, sbar, &
          sigma_cbar, sigma_sbar
      if (io_status /= 0) then
        close(unit)
        call fail_model(result, "invalid ICGEM gfc coefficient row")
        return
      end if
      if (trim(record_type) /= "gfc" .or. degree < 0 .or. &
          degree > result%value%header_max_degree .or. order < 0 .or. &
          order > degree) then
        close(unit)
        call fail_model(result, "invalid ICGEM gfc coefficient row")
        return
      end if
      if (.not. ieee_is_finite(cbar) .or. .not. ieee_is_finite(sbar) .or. &
          .not. ieee_is_finite(sigma_cbar) .or. &
          .not. ieee_is_finite(sigma_sbar) .or. sigma_cbar < 0.0_r64 .or. &
          sigma_sbar < 0.0_r64) then
        close(unit)
        call fail_model(result, "invalid ICGEM gfc coefficient row")
        return
      end if
      packed = packed_index(degree, order)
      if (seen(packed)) then
        close(unit)
        call fail_model(result, "duplicate ICGEM gfc coefficient row")
        return
      end if
      result%value%cbar(packed) = cbar
      result%value%sbar(packed) = sbar
      result%value%sigma_cbar(packed) = sigma_cbar
      result%value%sigma_sbar(packed) = sigma_sbar
      seen(packed) = .true.
    end do
    close(unit, iostat=close_status)
    if (close_status /= 0) then
      call fail_model(result, "cannot close retained ICGEM gravity payload")
      return
    end if

    if (.not. in_header .or. .not. in_data) then
      call fail_model(result, "ICGEM gravity payload has no complete header")
      return
    end if
    if (.not. all(seen)) then
      call fail_model(result, "ICGEM gravity field is missing gfc coefficients")
      return
    end if
    if (.not. nearly_equal(result%value%cbar(packed_index(0, 0)), 1.0_r64) .or. &
        .not. nearly_equal(result%value%sbar(packed_index(0, 0)), 0.0_r64)) then
      call fail_model(result, "ICGEM gravity field has invalid C00 or S00")
      return
    end if
    result%value%manifest = manifest
    result%value%active_gm_m3_s2 = result%value%header_gm_m3_s2
    result%value%active_gm_rebase_count = 0
    result%status%code = status_ok
    result%status%message = "ok"
    result%has_value = .true.
  end subroutine read_icgem_static_field

  subroutine read_icgem_binary_cache(path, receipt_path, manifest, &
      source_manifest_sha256, result)
    character(len=*), intent(in) :: path
    character(len=*), intent(in) :: receipt_path
    type(reference_data_manifest_t), intent(in) :: manifest
    character(len=*), intent(in) :: source_manifest_sha256
    type(icgem_static_gravity_result_t), intent(inout) :: result
    type(icgem_binary_cache_receipt_t) :: receipt
    type(operation_status_t) :: receipt_status
    type(sha256_result_t) :: digest
    character(len=32) :: magic
    character(len=64) :: source_sha256
    character(len=64) :: model_name
    character(len=32) :: tide_system
    integer(i32) :: endian_marker
    integer(i32) :: maximum_degree
    integer(i64) :: coefficient_count
    integer(i64) :: source_byte_size
    integer(i64) :: byte_count
    integer(i64) :: expected_byte_count
    integer(int8) :: trailing_byte
    real(r64) :: real_marker
    real(r64) :: gm_m3_s2
    real(r64) :: reference_radius_m
    integer :: unit
    integer :: io_status
    integer :: tail_status
    integer :: close_status
    logical :: exists

    result = icgem_static_gravity_result_t()
    call read_icgem_binary_cache_receipt(receipt_path, receipt, receipt_status)
    if (receipt_status%code /= status_ok) then
      result%status = receipt_status
      return
    end if
    coefficient_count = packed_count(int(manifest%maximum_degree))
    expected_byte_count = cache_fixed_byte_count + 32_i64 * coefficient_count
    if (trim(receipt%source_manifest_sha256) /= &
        trim(source_manifest_sha256) .or. &
        trim(receipt%source_payload_sha256) /= trim(manifest%sha256) .or. &
        receipt%source_payload_byte_size /= manifest%byte_size .or. &
        trim(receipt%cache_filename) /= trim(path_basename(path)) .or. &
        receipt%maximum_degree /= int(manifest%maximum_degree) .or. &
        receipt%coefficient_count /= coefficient_count .or. &
        receipt%cache_byte_size /= expected_byte_count) then
      call fail_model(result, "ICGEM binary cache receipt does not match source manifest")
      return
    end if

    inquire(file=path, exist=exists, size=byte_count, iostat=io_status)
    if (io_status /= 0 .or. .not. exists) then
      call fail_model(result, "ICGEM binary coefficient cache does not exist", &
          status_missing_data)
      return
    end if
    if (byte_count /= receipt%cache_byte_size) then
      call fail_model(result, "ICGEM binary coefficient cache size does not match receipt")
      return
    end if
    digest = sha256_file(path)
    if (.not. digest%has_value) then
      result%status = digest%status
      return
    end if
    if (trim(digest%digest) /= trim(receipt%cache_sha256)) then
      call fail_model(result, "ICGEM binary coefficient cache SHA-256 does not match receipt")
      return
    end if

    allocate(result%value%cbar(int(coefficient_count)), &
        result%value%sbar(int(coefficient_count)), &
        result%value%sigma_cbar(int(coefficient_count)), &
        result%value%sigma_sbar(int(coefficient_count)), stat=io_status)
    if (io_status /= 0) then
      call fail_model(result, "cannot allocate ICGEM binary coefficient cache")
      return
    end if
    open(newunit=unit, file=path, access="stream", form="unformatted", &
        status="old", action="read", iostat=io_status)
    if (io_status /= 0) then
      call fail_model(result, "cannot open ICGEM binary coefficient cache")
      return
    end if
    read(unit, iostat=io_status) magic, endian_marker, real_marker, &
        maximum_degree, coefficient_count, source_byte_size, source_sha256, &
        model_name, tide_system, gm_m3_s2, reference_radius_m, &
        result%value%cbar, result%value%sbar, result%value%sigma_cbar, &
        result%value%sigma_sbar
    read(unit, iostat=tail_status) trailing_byte
    close(unit, iostat=close_status)
    if (io_status /= 0 .or. tail_status >= 0 .or. close_status /= 0) then
      call fail_model(result, "cannot read exact ICGEM binary coefficient cache")
      return
    end if
    if (trim(magic) /= cache_magic .or. endian_marker /= cache_endian_marker .or. &
        real_marker /= cache_real_marker .or. &
        maximum_degree /= int(manifest%maximum_degree) .or. &
        coefficient_count /= packed_count(maximum_degree) .or. &
        source_byte_size /= manifest%byte_size .or. &
        trim(source_sha256) /= trim(manifest%sha256) .or. &
        trim(model_name) /= trim(manifest%model) .or. &
        trim(tide_system) /= trim(manifest%tide_system) .or. &
        .not. nearly_equal(gm_m3_s2, manifest%earth_gravity_constant_m3_s2) .or. &
        .not. nearly_equal(reference_radius_m, manifest%reference_radius_m)) then
      call fail_model(result, "ICGEM binary coefficient cache header is invalid")
      return
    end if
    if (.not. all(ieee_is_finite(result%value%cbar)) .or. &
        .not. all(ieee_is_finite(result%value%sbar)) .or. &
        .not. all(ieee_is_finite(result%value%sigma_cbar)) .or. &
        .not. all(ieee_is_finite(result%value%sigma_sbar)) .or. &
        any(result%value%sigma_cbar < 0.0_r64) .or. &
        any(result%value%sigma_sbar < 0.0_r64) .or. &
        .not. nearly_equal(result%value%cbar(packed_index(0, 0)), 1.0_r64) .or. &
        .not. nearly_equal(result%value%sbar(packed_index(0, 0)), 0.0_r64)) then
      call fail_model(result, "ICGEM binary coefficient cache values are invalid")
      return
    end if

    result%value%manifest = manifest
    result%value%header_model_name = trim(model_name)
    result%value%header_tide_system = trim(tide_system)
    result%value%header_max_degree = maximum_degree
    result%value%header_gm_m3_s2 = gm_m3_s2
    result%value%active_gm_m3_s2 = gm_m3_s2
    result%value%active_gm_rebase_count = 0
    result%value%header_reference_radius_m = reference_radius_m
    result%status%code = status_ok
    result%status%message = "ok"
    result%has_value = .true.
  end subroutine read_icgem_binary_cache

  subroutine write_icgem_binary_cache(path, receipt_path, manifest, &
      source_manifest_sha256, model, status)
    character(len=*), intent(in) :: path
    character(len=*), intent(in) :: receipt_path
    type(reference_data_manifest_t), intent(in) :: manifest
    character(len=*), intent(in) :: source_manifest_sha256
    type(icgem_static_gravity_t), intent(in) :: model
    type(operation_status_t), intent(out) :: status
    type(sha256_result_t) :: digest
    character(len=32) :: magic
    character(len=64) :: source_sha256
    character(len=64) :: model_name
    character(len=32) :: tide_system
    integer(i32) :: endian_marker
    integer(i32) :: maximum_degree
    integer(i64) :: coefficient_count
    integer(i64) :: byte_count
    integer(i64) :: expected_byte_count
    integer :: unit
    integer :: io_status
    integer :: close_status
    logical :: exists

    status%code = status_invalid_data
    status%message = "cannot publish ICGEM binary coefficient cache"
    if (.not. model_is_loaded_for_rebase(model)) return
    magic = cache_magic
    endian_marker = cache_endian_marker
    maximum_degree = model%header_max_degree
    coefficient_count = packed_count(maximum_degree)
    source_sha256 = manifest%sha256
    model_name = model%header_model_name
    tide_system = model%header_tide_system
    expected_byte_count = cache_fixed_byte_count + 32_i64 * coefficient_count

    open(newunit=unit, file=path, access="stream", form="unformatted", &
        status="replace", action="write", iostat=io_status)
    if (io_status /= 0) then
      status%message = "cannot create ICGEM binary coefficient cache"
      return
    end if
    write(unit, iostat=io_status) magic, endian_marker, cache_real_marker, &
        maximum_degree, coefficient_count, manifest%byte_size, source_sha256, &
        model_name, tide_system, model%header_gm_m3_s2, &
        model%header_reference_radius_m, model%cbar, model%sbar, &
        model%sigma_cbar, model%sigma_sbar
    close(unit, iostat=close_status)
    if (io_status /= 0 .or. close_status /= 0) then
      status%message = "cannot write exact ICGEM binary coefficient cache"
      return
    end if
    inquire(file=path, exist=exists, size=byte_count, iostat=io_status)
    if (io_status /= 0 .or. .not. exists .or. &
        byte_count /= expected_byte_count) then
      status%message = "ICGEM binary coefficient cache has unexpected size"
      return
    end if
    digest = sha256_file(path)
    if (.not. digest%has_value) then
      status = digest%status
      return
    end if
    call write_icgem_binary_cache_receipt(receipt_path, &
        source_manifest_sha256, manifest, path_basename(path), byte_count, &
        digest%digest, maximum_degree, coefficient_count, status)
  end subroutine write_icgem_binary_cache

  subroutine read_icgem_binary_cache_receipt(path, receipt, status)
    character(len=*), intent(in) :: path
    type(icgem_binary_cache_receipt_t), intent(out) :: receipt
    type(operation_status_t), intent(out) :: status
    character(len=512) :: value
    character(len=512) :: extra
    integer :: unit
    integer :: io_status
    integer :: close_status
    logical :: exists

    receipt = icgem_binary_cache_receipt_t()
    status%code = status_invalid_data
    status%message = "invalid ICGEM binary cache receipt"
    inquire(file=path, exist=exists, iostat=io_status)
    if (io_status /= 0 .or. .not. exists) then
      status%code = status_missing_data
      status%message = "ICGEM binary cache receipt does not exist"
      return
    end if
    open(newunit=unit, file=path, status="old", action="read", &
        form="formatted", iostat=io_status)
    if (io_status /= 0) return
    call read_receipt_field(unit, "schema", value, io_status)
    if (io_status == 0 .and. trim(value) /= cache_schema) io_status = 1
    if (io_status == 0) call read_receipt_field(unit, &
        "source_manifest_sha256", value, io_status)
    if (io_status == 0) receipt%source_manifest_sha256 = trim(value)
    if (io_status == 0) call read_receipt_field(unit, &
        "source_payload_sha256", value, io_status)
    if (io_status == 0) receipt%source_payload_sha256 = trim(value)
    if (io_status == 0) call read_receipt_field(unit, &
        "source_payload_byte_size", value, io_status)
    if (io_status == 0) read(value, *, iostat=io_status) &
        receipt%source_payload_byte_size
    if (io_status == 0) call read_receipt_field(unit, &
        "cache_filename", value, io_status)
    if (io_status == 0) receipt%cache_filename = trim(value)
    if (io_status == 0) call read_receipt_field(unit, &
        "cache_byte_size", value, io_status)
    if (io_status == 0) read(value, *, iostat=io_status) receipt%cache_byte_size
    if (io_status == 0) call read_receipt_field(unit, &
        "cache_sha256", value, io_status)
    if (io_status == 0) receipt%cache_sha256 = trim(value)
    if (io_status == 0) call read_receipt_field(unit, &
        "maximum_degree", value, io_status)
    if (io_status == 0) read(value, *, iostat=io_status) receipt%maximum_degree
    if (io_status == 0) call read_receipt_field(unit, &
        "coefficient_count", value, io_status)
    if (io_status == 0) read(value, *, iostat=io_status) receipt%coefficient_count
    if (io_status == 0) call read_receipt_field(unit, "encoding", value, io_status)
    if (io_status == 0 .and. trim(value) /= &
        "native-stream-ieee754-binary64") io_status = 1
    if (io_status == 0) call read_receipt_field(unit, "packing", value, io_status)
    if (io_status == 0 .and. trim(value) /= &
        "degree-major-lower-triangle-cbar-sbar-sigmac-sigmas") io_status = 1
    if (io_status == 0) then
      read(unit, "(A)", iostat=io_status) extra
      if (io_status < 0) then
        io_status = 0
      else
        io_status = 1
      end if
    end if
    close(unit, iostat=close_status)
    if (io_status /= 0 .or. close_status /= 0 .or. &
        .not. is_sha256(receipt%source_manifest_sha256) .or. &
        .not. is_sha256(receipt%source_payload_sha256) .or. &
        .not. is_sha256(receipt%cache_sha256) .or. &
        receipt%source_payload_byte_size <= 0_i64 .or. &
        receipt%cache_byte_size <= 0_i64 .or. &
        receipt%maximum_degree < 0 .or. receipt%coefficient_count <= 0_i64 .or. &
        len_trim(receipt%cache_filename) == 0) return
    status%code = status_ok
    status%message = "ok"
  end subroutine read_icgem_binary_cache_receipt

  subroutine write_icgem_binary_cache_receipt(path, source_manifest_sha256, &
      manifest, cache_filename, cache_byte_size, cache_sha256, &
      maximum_degree, coefficient_count, status)
    character(len=*), intent(in) :: path
    character(len=*), intent(in) :: source_manifest_sha256
    type(reference_data_manifest_t), intent(in) :: manifest
    character(len=*), intent(in) :: cache_filename
    integer(i64), intent(in) :: cache_byte_size
    character(len=*), intent(in) :: cache_sha256
    integer, intent(in) :: maximum_degree
    integer(i64), intent(in) :: coefficient_count
    type(operation_status_t), intent(out) :: status
    integer :: unit
    integer :: io_status
    integer :: close_status

    status%code = status_invalid_data
    status%message = "cannot publish ICGEM binary cache receipt"
    open(newunit=unit, file=path, status="replace", action="write", &
        form="formatted", iostat=io_status)
    if (io_status /= 0) return
    write(unit, "(A)", iostat=io_status) "schema=" // cache_schema
    if (io_status == 0) write(unit, "(A)", iostat=io_status) &
        "source_manifest_sha256=" // trim(source_manifest_sha256)
    if (io_status == 0) write(unit, "(A)", iostat=io_status) &
        "source_payload_sha256=" // trim(manifest%sha256)
    if (io_status == 0) write(unit, "(A,I0)", iostat=io_status) &
        "source_payload_byte_size=", manifest%byte_size
    if (io_status == 0) write(unit, "(A)", iostat=io_status) &
        "cache_filename=" // trim(cache_filename)
    if (io_status == 0) write(unit, "(A,I0)", iostat=io_status) &
        "cache_byte_size=", cache_byte_size
    if (io_status == 0) write(unit, "(A)", iostat=io_status) &
        "cache_sha256=" // trim(cache_sha256)
    if (io_status == 0) write(unit, "(A,I0)", iostat=io_status) &
        "maximum_degree=", maximum_degree
    if (io_status == 0) write(unit, "(A,I0)", iostat=io_status) &
        "coefficient_count=", coefficient_count
    if (io_status == 0) write(unit, "(A)", iostat=io_status) &
        "encoding=native-stream-ieee754-binary64"
    if (io_status == 0) write(unit, "(A)", iostat=io_status) &
        "packing=degree-major-lower-triangle-cbar-sbar-sigmac-sigmas"
    close(unit, iostat=close_status)
    if (io_status /= 0 .or. close_status /= 0) return
    status%code = status_ok
    status%message = "ok"
  end subroutine write_icgem_binary_cache_receipt

  subroutine read_receipt_field(unit, expected_key, value, io_status)
    integer, intent(in) :: unit
    character(len=*), intent(in) :: expected_key
    character(len=*), intent(out) :: value
    integer, intent(out) :: io_status
    character(len=1024) :: line
    integer :: separator

    value = ""
    read(unit, "(A)", iostat=io_status) line
    if (io_status /= 0) return
    separator = index(line, "=")
    if (separator <= 1 .or. trim(line(:separator - 1)) /= expected_key) then
      io_status = 1
      return
    end if
    if (separator < len_trim(line)) value = trim(line(separator + 1:))
  end subroutine read_receipt_field

  function icgem_cache_policy() result(policy)
    character(len=16) :: policy
    character(len=64) :: value
    integer :: length_value
    integer :: env_status

    policy = "auto"
    value = ""
    call get_environment_variable("apsis_ICGEM_CACHE", value, &
        length=length_value, status=env_status)
    if (env_status /= 0 .or. length_value <= 0) return
    select case (trim(value(:min(length_value, len(value)))))
    case ("off")
      policy = "off"
    case ("rebuild")
      policy = "rebuild"
    case default
      policy = "auto"
    end select
  end function icgem_cache_policy

  pure logical function is_sha256(value)
    character(len=*), intent(in) :: value
    integer :: index_value
    integer :: code

    is_sha256 = .false.
    if (len_trim(value) /= 64) return
    do index_value = 1, 64
      code = iachar(value(index_value:index_value))
      if (.not. ((code >= iachar("0") .and. code <= iachar("9")) .or. &
          (code >= iachar("A") .and. code <= iachar("F")) .or. &
          (code >= iachar("a") .and. code <= iachar("f")))) return
    end do
    is_sha256 = .true.
  end function is_sha256

  pure function path_basename(path) result(name)
    character(len=*), intent(in) :: path
    character(len=:), allocatable :: name
    integer :: separator

    separator = scan(trim(path), "/\", back=.true.)
    if (separator <= 0) then
      name = trim(path)
    else
      name = trim(path(separator + 1:))
    end if
  end function path_basename

  pure logical function retained_bytes_are_ascii(bytes)
    integer(int8), intent(in) :: bytes(:)
    integer(i32) :: byte_value
    integer :: index_value

    retained_bytes_are_ascii = .false.
    do index_value = 1, size(bytes)
      byte_value = iand(int(bytes(index_value), i32), 255_i32)
      if (.not. (byte_value == 9 .or. byte_value == 10 .or. &
          byte_value == 13 .or. (byte_value >= 32 .and. byte_value <= 126))) return
    end do
    retained_bytes_are_ascii = .true.
  end function retained_bytes_are_ascii

  subroutine next_retained_line(bytes, cursor, line, has_line)
    integer(int8), intent(in) :: bytes(:)
    integer, intent(inout) :: cursor
    character(len=:), allocatable, intent(out) :: line
    logical, intent(out) :: has_line
    integer :: index_value
    integer :: line_end
    integer :: line_start

    if (cursor > size(bytes)) then
      line = ""
      has_line = .false.
      return
    end if
    line_start = cursor
    line_end = size(bytes)
    do index_value = line_start, size(bytes)
      if (iand(int(bytes(index_value), i32), 255_i32) == 10_i32) then
        line_end = index_value - 1
        cursor = index_value + 1
        exit
      end if
    end do
    if (line_end == size(bytes)) cursor = size(bytes) + 1
    if (line_end >= line_start) then
      if (iand(int(bytes(line_end), i32), 255_i32) == 13_i32) line_end = line_end - 1
    end if
    if (line_end < line_start) then
      line = ""
    else
      line = repeat(" ", line_end - line_start + 1)
      do index_value = line_start, line_end
        line(index_value - line_start + 1:index_value - line_start + 1) = &
            achar(iand(int(bytes(index_value), i32), 255_i32))
      end do
    end if
    has_line = .true.
  end subroutine next_retained_line

  pure logical function gravity_manifest_is_pinned(manifest)
    type(reference_data_manifest_t), intent(in) :: manifest

    gravity_manifest_is_pinned = .false.
    if (.not. manifest%is_complete()) return
    if (.not. allocated(manifest%normalization) .or. &
        .not. allocated(manifest%tide_system) .or. &
        .not. allocated(manifest%model_role) .or. &
        .not. allocated(manifest%signal_class)) return
    if (.not. manifest%has_maximum_degree .or. &
        .not. manifest%has_upstream_maximum_degree .or. &
        .not. manifest%has_earth_gravity_constant .or. &
        .not. manifest%has_reference_radius) return
    if (trim(manifest%format) /= expected_format .or. &
        trim(manifest%units) /= expected_units .or. &
        trim(manifest%normalization) /= expected_normalization .or. &
        .not. allocated(manifest%signal_class) .or. &
        trim(manifest%signal_class) /= expected_signal_class .or. &
        manifest%maximum_degree < 0 .or. &
        .not. nearly_equal(manifest%earth_gravity_constant_m3_s2, expected_gm_m3_s2) .or. &
        .not. nearly_equal(manifest%reference_radius_m, expected_radius_m)) return

    select case (trim(manifest%model))
    case (expected_model)
      ! Fortran does not promise short-circuit evaluation of .and.; protect
      ! allocatable provenance strings before trimming them below.
      if (.not. allocated(manifest%package_sha256) .or. &
          .not. allocated(manifest%decompressed_sha256)) return
      gravity_manifest_is_pinned = trim(manifest%release) == expected_release .and. &
          trim(manifest%tide_system) == expected_tide_system .and. &
          trim(manifest%model_role) == expected_model_role .and. &
          manifest%upstream_maximum_degree == expected_upstream_maximum_degree .and. &
          trim(manifest%upstream_sha256) == expected_whu_payload_sha256 .and. &
          trim(manifest%package_sha256) == expected_whu_package_sha256 .and. &
          trim(manifest%decompressed_sha256) == expected_whu_payload_sha256
    case (egm_model)
      if (.not. allocated(manifest%upstream_sha256)) return
      gravity_manifest_is_pinned = trim(manifest%release) == egm_release .and. &
          trim(manifest%tide_system) == egm_tide_system .and. &
          trim(manifest%model_role) == egm_model_role .and. &
          manifest%upstream_maximum_degree == egm_upstream_maximum_degree .and. &
          trim(manifest%upstream_sha256) == expected_egm_payload_sha256
    case default
      gravity_manifest_is_pinned = .false.
    end select
  end function gravity_manifest_is_pinned

  pure logical function manifest_normalization_is_pinned(manifest)
    type(reference_data_manifest_t), intent(in) :: manifest

    manifest_normalization_is_pinned = .false.
    if (.not. allocated(manifest%normalization)) return
    manifest_normalization_is_pinned = trim(manifest%normalization) == expected_normalization
  end function manifest_normalization_is_pinned

  pure logical function header_matches_manifest(model, manifest)
    type(icgem_static_gravity_t), intent(in) :: model
    type(reference_data_manifest_t), intent(in) :: manifest

    header_matches_manifest = .false.
    if (.not. allocated(model%header_model_name) .or. &
        .not. allocated(model%header_tide_system) .or. &
        .not. allocated(manifest%tide_system)) return
    header_matches_manifest = trim(model%header_model_name) == trim(manifest%model) .and. &
        trim(model%header_tide_system) == trim(manifest%tide_system) .and. &
        model%header_max_degree == manifest%maximum_degree .and. &
        nearly_equal(model%header_gm_m3_s2, manifest%earth_gravity_constant_m3_s2) .and. &
        nearly_equal(model%header_reference_radius_m, manifest%reference_radius_m)
  end function header_matches_manifest

  pure logical function header_is_complete(product_type, modelname, gm, radius, &
      max_degree, errors, norm, tide_system)
    logical, intent(in) :: product_type
    logical, intent(in) :: modelname
    logical, intent(in) :: gm
    logical, intent(in) :: radius
    logical, intent(in) :: max_degree
    logical, intent(in) :: errors
    logical, intent(in) :: norm
    logical, intent(in) :: tide_system

    header_is_complete = product_type .and. modelname .and. gm .and. radius .and. &
        max_degree .and. errors .and. norm .and. tide_system
  end function header_is_complete

  pure logical function supported_errors(value)
    character(len=*), intent(in) :: value

    supported_errors = trim(value) == "formal"
  end function supported_errors

  pure logical function supported_tide_system(value)
    character(len=*), intent(in) :: value

    select case (trim(value))
    case ("zero_tide", "tide_free", "mean_tide", "unknown")
      supported_tide_system = .true.
    case default
      supported_tide_system = .false.
    end select
  end function supported_tide_system

  logical function read_finite_scalar(text, value)
    character(len=*), intent(in) :: text
    real(r64), intent(out) :: value
    integer :: io_status

    value = 0.0_r64
    if (field_count(text) /= 1) then
      read_finite_scalar = .false.
      return
    end if
    read(text, *, iostat=io_status) value
    read_finite_scalar = io_status == 0 .and. ieee_is_finite(value)
  end function read_finite_scalar

  logical function read_nonnegative_integer(text, value)
    character(len=*), intent(in) :: text
    integer, intent(out) :: value
    integer :: io_status

    value = -1
    if (field_count(text) /= 1) then
      read_nonnegative_integer = .false.
      return
    end if
    read(text, *, iostat=io_status) value
    read_nonnegative_integer = io_status == 0 .and. value >= 0
  end function read_nonnegative_integer

  pure integer(i64) function packed_count(max_degree)
    integer, intent(in) :: max_degree

    if (max_degree < 0) then
      packed_count = -1_i64
    else
      packed_count = (int(max_degree, i64) + 1_i64) * &
          (int(max_degree, i64) + 2_i64) / 2_i64
    end if
  end function packed_count

  pure integer function packed_index(degree, order)
    integer, intent(in) :: degree
    integer, intent(in) :: order

    packed_index = int(int(degree, i64) * (int(degree, i64) + 1_i64) / 2_i64 + &
                       int(order, i64) + 1_i64)
  end function packed_index

  pure logical function nearly_equal(left, right)
    real(r64), intent(in) :: left
    real(r64), intent(in) :: right

    nearly_equal = ieee_is_finite(left) .and. ieee_is_finite(right) .and. &
        abs(left - right) <= 64.0_r64 * epsilon(1.0_r64) * &
        max(1.0_r64, abs(left), abs(right))
  end function nearly_equal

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

  pure function gravity_model_name(self) result(name)
    class(icgem_static_gravity_t), intent(in) :: self
    character(len=:), allocatable :: name

    if (allocated(self%header_model_name)) then
      name = self%header_model_name
    else
      name = ""
    end if
  end function gravity_model_name

  pure integer function gravity_max_degree(self)
    class(icgem_static_gravity_t), intent(in) :: self

    gravity_max_degree = self%header_max_degree
  end function gravity_max_degree

  pure real(r64) function gravity_gm(self)
    class(icgem_static_gravity_t), intent(in) :: self

    gravity_gm = self%active_gm_m3_s2
  end function gravity_gm

  pure real(r64) function gravity_header_gm(self)
    class(icgem_static_gravity_t), intent(in) :: self

    gravity_header_gm = self%header_gm_m3_s2
  end function gravity_header_gm

  pure integer function gravity_gm_rebase_count(self)
    class(icgem_static_gravity_t), intent(in) :: self

    gravity_gm_rebase_count = self%active_gm_rebase_count
  end function gravity_gm_rebase_count

  pure logical function gravity_gm_is_estimated(self)
    class(icgem_static_gravity_t), intent(in) :: self

    gravity_gm_is_estimated = self%active_gm_rebase_count > 0
  end function gravity_gm_is_estimated

  pure real(r64) function gravity_reference_radius(self)
    class(icgem_static_gravity_t), intent(in) :: self

    gravity_reference_radius = self%header_reference_radius_m
  end function gravity_reference_radius

  pure function gravity_tide_system(self) result(value)
    class(icgem_static_gravity_t), intent(in) :: self
    character(len=:), allocatable :: value

    if (allocated(self%header_tide_system)) then
      value = self%header_tide_system
    else
      value = ""
    end if
  end function gravity_tide_system

  function gravity_coefficient(self, degree, order) result(result)
    class(icgem_static_gravity_t), intent(in) :: self
    integer, intent(in) :: degree
    integer, intent(in) :: order
    type(gravity_coefficient_t) :: result
    integer :: packed

    if (.not. allocated(self%cbar) .or. .not. allocated(self%sbar) .or. &
        .not. allocated(self%sigma_cbar) .or. .not. allocated(self%sigma_sbar)) then
      result%status%code = status_missing_data
      result%status%message = "ICGEM gravity field is not loaded"
      return
    end if
    if (degree < 0 .or. degree > self%header_max_degree .or. order < 0 .or. &
        order > degree) then
      result%status%code = status_invalid_argument
      result%status%message = "ICGEM coefficient degree/order is out of range"
      return
    end if
    packed = packed_index(degree, order)
    result%cbar = self%cbar(packed)
    result%sbar = self%sbar(packed)
    result%sigma_cbar = self%sigma_cbar(packed)
    result%sigma_sbar = self%sigma_sbar(packed)
    result%status%code = status_ok
    result%status%message = "ok"
    result%has_value = .true.
  end function gravity_coefficient

  subroutine gravity_copy_coefficients(self, maximum_degree, maximum_order, &
      cbar, sbar, status)
    class(icgem_static_gravity_t), intent(in) :: self
    integer, intent(in) :: maximum_degree
    integer, intent(in) :: maximum_order
    real(r64), allocatable, intent(out) :: cbar(:)
    real(r64), allocatable, intent(out) :: sbar(:)
    type(operation_status_t), intent(out) :: status
    integer(i64) :: coefficient_count
    integer :: allocation_status
    integer :: degree
    integer :: first
    integer :: last

    if (.not. allocated(self%cbar) .or. .not. allocated(self%sbar)) then
      status%code = status_missing_data
      status%message = "ICGEM gravity field is not loaded"
      return
    end if
    if (maximum_degree < 0 .or. maximum_degree > self%header_max_degree .or. &
        maximum_order < 0 .or. maximum_order > maximum_degree) then
      status%code = status_invalid_argument
      status%message = "ICGEM coefficient-copy truncation is out of range"
      return
    end if
    coefficient_count = packed_count(maximum_degree)
    if (coefficient_count <= 0_i64 .or. &
        coefficient_count > int(huge(0), i64)) then
      status%code = status_invalid_data
      status%message = "ICGEM coefficient-copy size is invalid"
      return
    end if
    allocate(cbar(int(coefficient_count)), sbar(int(coefficient_count)), &
             stat=allocation_status)
    if (allocation_status /= 0) then
      status%code = status_invalid_data
      status%message = "cannot allocate ICGEM coefficient copy"
      return
    end if
    cbar = 0.0_r64
    sbar = 0.0_r64
    do degree = 0, maximum_degree
      first = packed_index(degree, 0)
      last = packed_index(degree, min(degree, maximum_order))
      cbar(first:last) = self%cbar(first:last)
      sbar(first:last) = self%sbar(first:last)
    end do
    status%code = status_ok
    status%message = "ok"
  end subroutine gravity_copy_coefficients

  pure function first_token(line) result(token)
    character(len=*), intent(in) :: line
    character(len=64) :: token
    character(len=:), allocatable :: stripped
    integer :: separator

    token = ""
    stripped = adjustl(line)
    if (len_trim(stripped) == 0) return
    separator = scan(stripped, " " // achar(9))
    if (separator == 0) then
      token = trim(stripped)
    else if (separator > 1) then
      token = stripped(:separator - 1)
    end if
  end function first_token

  pure function after_first_token(line) result(value)
    character(len=*), intent(in) :: line
    character(len=:), allocatable :: value
    character(len=:), allocatable :: stripped
    integer :: separator

    stripped = adjustl(line)
    separator = scan(stripped, " " // achar(9))
    if (separator == 0) then
      value = ""
    else
      value = trim(adjustl(stripped(separator:)))
    end if
  end function after_first_token

  pure integer function field_count(line)
    character(len=*), intent(in) :: line
    logical :: in_field
    integer :: index

    field_count = 0
    in_field = .false.
    do index = 1, len_trim(line)
      if (line(index:index) == " " .or. line(index:index) == achar(9)) then
        in_field = .false.
      else if (.not. in_field) then
        field_count = field_count + 1
        in_field = .true.
      end if
    end do
  end function field_count

  pure logical function model_is_loaded_for_rebase(model)
    type(icgem_static_gravity_t), intent(in) :: model
    integer(i64) :: expected_count

    model_is_loaded_for_rebase = .false.
    if (.not. model%manifest%is_complete()) return
    if (.not. allocated(model%header_model_name) .or. &
        .not. allocated(model%header_tide_system)) return
    if (model%header_max_degree < 0) return
    if (.not. ieee_is_finite(model%header_gm_m3_s2) .or. &
        model%header_gm_m3_s2 <= 0.0_r64 .or. &
        .not. ieee_is_finite(model%active_gm_m3_s2) .or. &
        model%active_gm_m3_s2 <= 0.0_r64 .or. &
        .not. ieee_is_finite(model%header_reference_radius_m) .or. &
        model%header_reference_radius_m <= 0.0_r64 .or. &
        model%active_gm_rebase_count < 0) return
    if (.not. allocated(model%cbar) .or. .not. allocated(model%sbar) .or. &
        .not. allocated(model%sigma_cbar) .or. &
        .not. allocated(model%sigma_sbar)) return
    expected_count = packed_count(model%header_max_degree)
    if (expected_count <= 0_i64 .or. expected_count > int(huge(0), i64)) return
    if (int(size(model%cbar), i64) /= expected_count .or. &
        int(size(model%sbar), i64) /= expected_count .or. &
        int(size(model%sigma_cbar), i64) /= expected_count .or. &
        int(size(model%sigma_sbar), i64) /= expected_count) return
    if (.not. all(ieee_is_finite(model%cbar)) .or. &
        .not. all(ieee_is_finite(model%sbar)) .or. &
        .not. all(ieee_is_finite(model%sigma_cbar)) .or. &
        .not. all(ieee_is_finite(model%sigma_sbar))) return
    if (.not. nearly_equal(model%cbar(packed_index(0, 0)), 1.0_r64) .or. &
        .not. nearly_equal(model%sbar(packed_index(0, 0)), 0.0_r64)) return
    model_is_loaded_for_rebase = .true.
  end function model_is_loaded_for_rebase

  subroutine fail_model(result, message, code)
    type(icgem_static_gravity_result_t), intent(inout) :: result
    character(len=*), intent(in) :: message
    integer, intent(in), optional :: code

    result = icgem_static_gravity_result_t()
    result%status%code = status_invalid_data
    if (present(code)) result%status%code = code
    result%status%message = message
    result%has_value = .false.
  end subroutine fail_model

end module apsis_icgem_gravity
