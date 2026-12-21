module apsis_reference_data_io
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use apsis_kinds, only: i64, r64
  use apsis_sha256, only: sha256_file, sha256_result_t
  use apsis_status, only: operation_status_t, status_invalid_argument, &
                              status_invalid_data, status_missing_data, status_ok
  implicit none
  private

  character(len=*), parameter :: reference_data_schema = &
      "utopia-reference-data-manifest-v1"

  type, public :: reference_data_manifest_t
    character(len=:), allocatable :: schema
    character(len=:), allocatable :: format
    character(len=:), allocatable :: source_filename
    character(len=:), allocatable :: provider
    character(len=:), allocatable :: model
    character(len=:), allocatable :: constituent
    character(len=:), allocatable :: release
    character(len=:), allocatable :: retrieved_utc
    character(len=:), allocatable :: source_uri
    character(len=:), allocatable :: sha256
    character(len=:), allocatable :: upstream_sha256
    character(len=:), allocatable :: conventions
    character(len=:), allocatable :: time_scale
    character(len=:), allocatable :: reference_frame
    character(len=:), allocatable :: units
    character(len=:), allocatable :: extraction_policy
    character(len=:), allocatable :: signal_class
    character(len=:), allocatable :: tide_band_policy
    character(len=:), allocatable :: vector_basis
    character(len=:), allocatable :: earth_model
    character(len=:), allocatable :: license
    character(len=:), allocatable :: normalization
    character(len=:), allocatable :: tide_system
    character(len=:), allocatable :: model_role
    character(len=:), allocatable :: argument_convention
    character(len=:), allocatable :: geocenter_convention
    character(len=:), allocatable :: solid_earth_response
    character(len=:), allocatable :: package_sha256
    character(len=:), allocatable :: decompressed_sha256
    ! Native NetCDF declarations are deliberately kept in the generic
    ! provenance record.  The FES-specific intake profile below is the only
    ! consumer that makes them mandatory; other reference products retain
    ! their existing, smaller manifest schemas.
    character(len=:), allocatable :: netcdf_layout
    character(len=:), allocatable :: longitude_convention
    character(len=:), allocatable :: latitude_convention
    character(len=:), allocatable :: wet_mask_policy
    character(len=:), allocatable :: converter_policy
    character(len=:), allocatable :: longitude_variable
    character(len=:), allocatable :: latitude_variable
    character(len=:), allocatable :: wet_mask_variable
    character(len=:), allocatable :: elevation_real_variable
    character(len=:), allocatable :: elevation_imag_variable
    character(len=:), allocatable :: longitude_dimension
    character(len=:), allocatable :: latitude_dimension
    integer(i64) :: byte_size = -1_i64
    integer(i64) :: maximum_degree = -1_i64
    integer(i64) :: maximum_order = -1_i64
    integer(i64) :: constituent_count = -1_i64
    integer(i64) :: upstream_maximum_degree = -1_i64
    integer(i64) :: temporal_maximum_degree = -1_i64
    integer(i64) :: upstream_temporal_maximum_degree = -1_i64
    real(r64) :: reference_epoch_decimal_year = 0.0_r64
    real(r64) :: reference_epoch_mjd = 0.0_r64
    real(r64) :: earth_gravity_constant_m3_s2 = 0.0_r64
    real(r64) :: reference_radius_m = 0.0_r64
    real(r64) :: valid_from_mjd = 0.0_r64
    real(r64) :: valid_until_mjd = 0.0_r64
    logical :: has_reference_epoch = .false.
    logical :: has_reference_epoch_mjd = .false.
    logical :: has_maximum_degree = .false.
    logical :: has_maximum_order = .false.
    logical :: has_constituent_count = .false.
    logical :: has_upstream_maximum_degree = .false.
    logical :: has_temporal_maximum_degree = .false.
    logical :: has_upstream_temporal_maximum_degree = .false.
    logical :: has_earth_gravity_constant = .false.
    logical :: has_reference_radius = .false.
    logical :: has_valid_from_mjd = .false.
    logical :: has_valid_until_mjd = .false.
    logical :: center_of_mass_correction_applied = .false.
    logical :: has_center_of_mass_correction = .false.
  contains
    procedure :: is_complete
  end type reference_data_manifest_t

  type, public :: verified_reference_data_t
    type(reference_data_manifest_t) :: manifest
    character(len=:), allocatable :: path
  end type verified_reference_data_t

  type, public :: reference_data_result_t
    type(verified_reference_data_t) :: value
    type(operation_status_t) :: status
    logical :: has_value = .false.
  end type reference_data_result_t

  type, public :: reference_data_manifest_result_t
    type(reference_data_manifest_t) :: value
    type(operation_status_t) :: status
    logical :: has_value = .false.
  end type reference_data_manifest_result_t

  public :: load_reference_data_manifest_only
  public :: load_verified_reference_data

contains

  function load_reference_data_manifest_only(manifest_path) result(result)
    !! Parse and validate a manifest without resolving, opening, sizing, or
    !! hashing its sibling payload.  Callers that must choose a controlled
    !! debug/release loader use this preflight boundary before any potentially
    !! very large reference file is touched.
    character(len=*), intent(in) :: manifest_path
    type(reference_data_manifest_result_t) :: result
    type(reference_data_manifest_t) :: manifest

    call read_manifest(manifest_path, manifest, result%status)
    if (.not. result%status%is_ok()) return

    result%value = manifest
    result%status%code = status_ok
    result%status%message = "ok"
    result%has_value = .true.
  end function load_reference_data_manifest_only

  function load_verified_reference_data(manifest_path, expected_format) &
      result(result)
    character(len=*), intent(in) :: manifest_path
    character(len=*), intent(in) :: expected_format
    type(reference_data_result_t) :: result
    type(reference_data_manifest_t) :: manifest
    type(sha256_result_t) :: digest
    character(len=:), allocatable :: data_path
    integer(i64) :: actual_size
    integer :: io_status
    logical :: exists

    call read_manifest(manifest_path, manifest, result%status)
    if (.not. result%status%is_ok()) return

    if (trim(manifest%format) /= trim(expected_format)) then
      call fail(result, status_invalid_data, &
                "reference-data manifest has unexpected format")
      return
    end if

    data_path = resolve_sibling(manifest_path, manifest%source_filename)
    inquire(file=data_path, exist=exists, size=actual_size, iostat=io_status)
    if (io_status /= 0 .or. .not. exists) then
      call fail(result, status_missing_data, &
                "reference-data payload does not exist")
      return
    end if
    if (actual_size /= manifest%byte_size) then
      call fail(result, status_invalid_data, &
                "reference-data payload byte size does not match manifest")
      return
    end if

    digest = sha256_file(data_path)
    if (.not. digest%has_value) then
      result%status = digest%status
      return
    end if
    if (digest%digest /= manifest%sha256) then
      call fail(result, status_invalid_data, &
                "reference-data payload SHA-256 does not match manifest")
      return
    end if

    result%value%manifest = manifest
    result%value%path = data_path
    result%status%code = status_ok
    result%status%message = "ok"
    result%has_value = .true.
  end function load_verified_reference_data

  subroutine read_manifest(path, manifest, status)
    character(len=*), intent(in) :: path
    type(reference_data_manifest_t), intent(out) :: manifest
    type(operation_status_t), intent(out) :: status
    character(len=4096) :: line
    character(len=:), allocatable :: key
    character(len=:), allocatable :: value
    character(len=64) :: seen(64)
    integer :: separator
    integer :: count
    integer :: unit
    integer :: io_status

    if (len_trim(path) == 0) then
      status%code = status_invalid_argument
      status%message = "reference-data manifest path is empty"
      return
    end if

    open(newunit=unit, file=trim(path), status="old", action="read", &
         form="formatted", iostat=io_status)
    if (io_status /= 0) then
      status%code = status_missing_data
      status%message = "cannot open reference-data manifest"
      return
    end if

    count = 0
    seen = ""
    do
      read(unit, "(A)", iostat=io_status) line
      if (io_status < 0) exit
      if (io_status > 0 .or. len_trim(line) == len(line)) then
        close(unit)
        status%code = status_invalid_data
        status%message = "cannot read reference-data manifest"
        return
      end if
      line = adjustl(line)
      if (len_trim(line) == 0 .or. line(1:1) == "#") cycle

      separator = index(line, "=")
      if (separator <= 1 .or. separator >= len_trim(line)) then
        close(unit)
        status%code = status_invalid_data
        status%message = "malformed reference-data manifest entry"
        return
      end if
      key = trim(line(:separator - 1))
      value = trim(adjustl(line(separator + 1:)))
      if (count > 0) then
        if (any(seen(:count) == key)) then
          close(unit)
          status%code = status_invalid_data
          status%message = "duplicate reference-data manifest entry"
          return
        end if
      end if
      if (count == size(seen)) then
        close(unit)
        status%code = status_invalid_data
        status%message = "too many reference-data manifest entries"
        return
      end if
      count = count + 1
      seen(count) = key
      call assign_entry(manifest, key, value, io_status)
      if (io_status /= 0) then
        close(unit)
        status%code = status_invalid_data
        status%message = "invalid or unknown reference-data manifest entry"
        return
      end if
    end do
    close(unit)

    if (.not. manifest%is_complete()) then
      status%code = status_invalid_data
      status%message = "reference-data manifest is incomplete or inconsistent"
      return
    end if
    status%code = status_ok
    status%message = "ok"
  end subroutine read_manifest

  subroutine assign_entry(manifest, key, value, io_status)
    type(reference_data_manifest_t), intent(inout) :: manifest
    character(len=*), intent(in) :: key
    character(len=*), intent(in) :: value
    integer, intent(out) :: io_status

    io_status = 0
    select case (trim(key))
    case ("schema")
      manifest%schema = value
    case ("format")
      manifest%format = value
    case ("source_filename")
      manifest%source_filename = value
    case ("provider")
      manifest%provider = value
    case ("model")
      manifest%model = value
    case ("constituent")
      manifest%constituent = value
    case ("release")
      manifest%release = value
    case ("retrieved_utc")
      manifest%retrieved_utc = value
    case ("source_uri")
      manifest%source_uri = value
    case ("sha256")
      manifest%sha256 = value
    case ("upstream_sha256")
      manifest%upstream_sha256 = value
    case ("conventions")
      manifest%conventions = value
    case ("time_scale")
      manifest%time_scale = value
    case ("reference_frame")
      manifest%reference_frame = value
    case ("units")
      manifest%units = value
    case ("extraction_policy")
      manifest%extraction_policy = value
    case ("signal_class")
      manifest%signal_class = value
    case ("tide_band_policy")
      manifest%tide_band_policy = value
    case ("vector_basis")
      manifest%vector_basis = value
    case ("earth_model")
      manifest%earth_model = value
    case ("license")
      manifest%license = value
    case ("normalization")
      manifest%normalization = value
    case ("tide_system")
      manifest%tide_system = value
    case ("model_role")
      manifest%model_role = value
    case ("argument_convention")
      manifest%argument_convention = value
    case ("geocenter_convention")
      manifest%geocenter_convention = value
    case ("solid_earth_response")
      manifest%solid_earth_response = value
    case ("package_sha256")
      manifest%package_sha256 = value
    case ("decompressed_sha256")
      manifest%decompressed_sha256 = value
    case ("netcdf_layout")
      manifest%netcdf_layout = value
    case ("longitude_convention")
      manifest%longitude_convention = value
    case ("latitude_convention")
      manifest%latitude_convention = value
    case ("wet_mask_policy")
      manifest%wet_mask_policy = value
    case ("converter_policy")
      manifest%converter_policy = value
    case ("longitude_variable")
      manifest%longitude_variable = value
    case ("latitude_variable")
      manifest%latitude_variable = value
    case ("wet_mask_variable")
      manifest%wet_mask_variable = value
    case ("elevation_real_variable")
      manifest%elevation_real_variable = value
    case ("elevation_imag_variable")
      manifest%elevation_imag_variable = value
    case ("longitude_dimension")
      manifest%longitude_dimension = value
    case ("latitude_dimension")
      manifest%latitude_dimension = value
    case ("center_of_mass_correction_applied")
      select case (trim(value))
      case ("true")
        manifest%center_of_mass_correction_applied = .true.
      case ("false")
        manifest%center_of_mass_correction_applied = .false.
      case default
        io_status = 1
        return
      end select
      manifest%has_center_of_mass_correction = .true.
    case ("byte_size")
      if (.not. is_integer_literal(value)) then
        io_status = 1
        return
      end if
      read(value, *, iostat=io_status) manifest%byte_size
    case ("maximum_degree")
      if (.not. is_integer_literal(value)) then
        io_status = 1
        return
      end if
      read(value, *, iostat=io_status) manifest%maximum_degree
      manifest%has_maximum_degree = io_status == 0
    case ("maximum_order")
      if (.not. is_integer_literal(value)) then
        io_status = 1
        return
      end if
      read(value, *, iostat=io_status) manifest%maximum_order
      manifest%has_maximum_order = io_status == 0
    case ("constituent_count")
      if (.not. is_integer_literal(value)) then
        io_status = 1
        return
      end if
      read(value, *, iostat=io_status) manifest%constituent_count
      manifest%has_constituent_count = io_status == 0
    case ("upstream_maximum_degree")
      if (.not. is_integer_literal(value)) then
        io_status = 1
        return
      end if
      read(value, *, iostat=io_status) manifest%upstream_maximum_degree
      manifest%has_upstream_maximum_degree = io_status == 0
    case ("temporal_maximum_degree")
      if (.not. is_integer_literal(value)) then
        io_status = 1
        return
      end if
      read(value, *, iostat=io_status) manifest%temporal_maximum_degree
      manifest%has_temporal_maximum_degree = io_status == 0
    case ("upstream_temporal_maximum_degree")
      if (.not. is_integer_literal(value)) then
        io_status = 1
        return
      end if
      read(value, *, iostat=io_status) manifest%upstream_temporal_maximum_degree
      manifest%has_upstream_temporal_maximum_degree = io_status == 0
    case ("reference_epoch_decimal_year")
      if (.not. is_real_literal(value)) then
        io_status = 1
        return
      end if
      read(value, *, iostat=io_status) manifest%reference_epoch_decimal_year
      manifest%has_reference_epoch = io_status == 0
    case ("reference_epoch_mjd")
      if (.not. is_real_literal(value)) then
        io_status = 1
        return
      end if
      read(value, *, iostat=io_status) manifest%reference_epoch_mjd
      manifest%has_reference_epoch_mjd = io_status == 0
    case ("earth_gravity_constant_m3_s2")
      if (.not. is_real_literal(value)) then
        io_status = 1
        return
      end if
      read(value, *, iostat=io_status) manifest%earth_gravity_constant_m3_s2
      manifest%has_earth_gravity_constant = io_status == 0
    case ("reference_radius_m")
      if (.not. is_real_literal(value)) then
        io_status = 1
        return
      end if
      read(value, *, iostat=io_status) manifest%reference_radius_m
      manifest%has_reference_radius = io_status == 0
    case ("valid_from_mjd")
      if (.not. is_real_literal(value)) then
        io_status = 1
        return
      end if
      read(value, *, iostat=io_status) manifest%valid_from_mjd
      manifest%has_valid_from_mjd = io_status == 0
    case ("valid_until_mjd")
      if (.not. is_real_literal(value)) then
        io_status = 1
        return
      end if
      read(value, *, iostat=io_status) manifest%valid_until_mjd
      manifest%has_valid_until_mjd = io_status == 0
    case default
      io_status = 1
    end select
  end subroutine assign_entry

  pure logical function is_complete(self)
    class(reference_data_manifest_t), intent(in) :: self

    is_complete = .false.
    if (.not. allocated(self%schema) .or. .not. allocated(self%format) .or. &
        .not. allocated(self%source_filename) .or. .not. allocated(self%provider) .or. &
        .not. allocated(self%model) .or. .not. allocated(self%sha256)) return
    is_complete = trim(self%schema) == reference_data_schema .and. &
        len_trim(self%format) > 0 .and. safe_filename(self%source_filename) .and. &
        len_trim(self%provider) > 0 .and. len_trim(self%model) > 0 .and. &
        is_sha256(self%sha256) .and. self%byte_size > 0_i64
    if (self%has_maximum_degree) is_complete = is_complete .and. self%maximum_degree >= 0_i64
    if (self%has_maximum_order .and. self%has_maximum_degree) &
        is_complete = is_complete .and. self%maximum_order >= 0_i64 .and. &
        self%maximum_order <= self%maximum_degree
    if (self%has_earth_gravity_constant) &
        is_complete = is_complete .and. ieee_is_finite(self%earth_gravity_constant_m3_s2) .and. &
        self%earth_gravity_constant_m3_s2 > 0.0_r64
    if (self%has_reference_radius) &
        is_complete = is_complete .and. ieee_is_finite(self%reference_radius_m) .and. &
        self%reference_radius_m > 0.0_r64
  end function is_complete

  pure logical function safe_filename(value)
    character(len=*), intent(in) :: value

    safe_filename = len_trim(value) > 0 .and. index(value, "..") == 0 .and. &
                    index(value, ":") == 0 .and. index(value, "/") == 0 .and. &
                    index(value, "\") == 0
  end function safe_filename

  pure logical function is_sha256(value)
    character(len=*), intent(in) :: value

    is_sha256 = len_trim(value) == 64 .and. &
                verify(trim(value), "0123456789abcdefABCDEF") == 0
  end function is_sha256

  pure logical function is_integer_literal(value)
    character(len=*), intent(in) :: value
    integer :: first

    first = 1
    if (len_trim(value) > 0) then
      if (value(1:1) == "+" .or. value(1:1) == "-") first = 2
    end if
    is_integer_literal = first <= len_trim(value)
    if (.not. is_integer_literal) return
    is_integer_literal = verify(value(first:len_trim(value)), "0123456789") == 0
  end function is_integer_literal

  pure logical function is_real_literal(value)
    character(len=*), intent(in) :: value

    is_real_literal = len_trim(value) > 0 .and. &
                      verify(trim(value), "0123456789+-.eEdD") == 0
  end function is_real_literal

  pure function resolve_sibling(manifest_path, filename) result(path)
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
  end function resolve_sibling

  subroutine fail(result, code, message)
    type(reference_data_result_t), intent(inout) :: result
    integer, intent(in) :: code
    character(len=*), intent(in) :: message

    result%status%code = code
    result%status%message = message
    result%has_value = .false.
  end subroutine fail

end module apsis_reference_data_io
