module apsis_srp_constants
  !! Strict, hash-verified constants profile for the finite-disk SRP model.
  !!
  !! The pressure at one astronomical unit is intentionally derived from the
  !! profile's nominal total solar irradiance and the exact speed of light.
  !! It is not derived from the independently rounded nominal luminosity.
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use, intrinsic :: iso_fortran_env, only: int8, int32
  use apsis_kinds, only: i64, r64
  use apsis_reference_data_io, only: load_reference_data_manifest_only, &
      reference_data_manifest_result_t, reference_data_manifest_t
  use apsis_sha256, only: sha256_bytes, sha256_result_t
  use apsis_status, only: operation_status_t, status_invalid_data, &
                              status_ok
  implicit none
  private

  character(len=*), parameter :: expected_format = &
      "iau-naif-srp-constants"
  character(len=*), parameter :: expected_provider = "IAU and NASA JPL NAIF"
  character(len=*), parameter :: expected_model = &
      "IAU 2015 Resolution B3 and NAIF PCK00011 spherical SRP profile"
  character(len=*), parameter :: expected_release = &
      "IAU-2015-B3+NAIF-PCK00011"
  character(len=*), parameter :: expected_profile = &
      "IAU2015B3_NAIF_PCK00011"
  character(len=*), parameter :: expected_source_uri = &
      "https://www.iau.org/common/Uploaded%20files/" // &
      "IAUGA2015-Resolution-B3-recommended-nominal-conversion.pdf"
  character(len=*), parameter :: expected_upstream_sha256 = &
      "21644E136A12FE301FC29398433A60DCF1E810B85B14934F8B8499956FD8E4A1"
  character(len=*), parameter :: expected_payload_sha256 = &
      "D94B8BD210D637B67E0B302D77D19D7ECF54BE0C777E7D9D87797D19EE14A50D"
  character(len=*), parameter :: expected_pck_source_uri = &
      "https://naif.jpl.nasa.gov/pub/naif/generic_kernels/pck/pck00011.tpc"
  character(len=*), parameter :: expected_pck_sha256 = &
      "3DFF7B1DBECEAA01F25467767D3FA25816051C85D162D1EDF04ACB310EE28BB1"

  real(r64), parameter :: expected_au_m = 149597870700.0_r64
  real(r64), parameter :: expected_c_m_per_s = 299792458.0_r64
  real(r64), parameter :: expected_tsi_w_per_m2 = 1361.0_r64
  real(r64), parameter :: expected_sun_radius_m = 695700000.0_r64
  real(r64), parameter :: expected_earth_radius_m = 6378100.0_r64
  real(r64), parameter :: expected_moon_radius_m = 1737400.0_r64

  type, public :: srp_constants_t
    private
    character(len=:), allocatable :: profile
    character(len=:), allocatable :: pck_source_uri
    character(len=:), allocatable :: pck_sha256
    character(len=:), allocatable :: provider
    character(len=:), allocatable :: model
    character(len=:), allocatable :: release
    character(len=:), allocatable :: payload_sha256
    real(r64) :: astronomical_unit_m = 0.0_r64
    real(r64) :: speed_of_light_m_per_s = 0.0_r64
    real(r64) :: total_solar_irradiance_w_per_m2 = 0.0_r64
    real(r64) :: solar_radiation_pressure_at_au_pa = 0.0_r64
    real(r64) :: sun_radius_m = 0.0_r64
    real(r64) :: earth_occulting_radius_m = 0.0_r64
    real(r64) :: moon_occulting_radius_m = 0.0_r64
  contains
    procedure, public :: is_initialized => constants_is_initialized
    procedure, public :: au_m => constants_au_m
    procedure, public :: light_speed_m_per_s => constants_speed_of_light_m_per_s
    procedure, public :: solar_irradiance_w_per_m2 => &
        constants_total_solar_irradiance_w_per_m2
    procedure, public :: pressure_at_au_pa => constants_pressure_at_au_pa
    procedure, public :: solar_radius_m => constants_solar_radius_m
    procedure, public :: earth_radius_m => constants_earth_radius_m
    procedure, public :: moon_radius_m => constants_moon_radius_m
    procedure, public :: profile_name => constants_profile_name
    procedure, public :: model_name => constants_model_name
    procedure, public :: payload_identity => constants_payload_identity
  end type srp_constants_t

  type, public :: srp_constants_result_t
    type(srp_constants_t) :: value
    type(operation_status_t) :: status
    logical :: has_value = .false.
  end type srp_constants_result_t

  public :: load_srp_constants

contains

  function load_srp_constants(manifest_path) result(result)
    character(len=*), intent(in) :: manifest_path
    type(srp_constants_result_t) :: result
    type(srp_constants_result_t) :: candidate
    type(reference_data_manifest_result_t) :: loaded_manifest
    type(reference_data_manifest_t) :: manifest

    loaded_manifest = load_reference_data_manifest_only(manifest_path)
    if (.not. loaded_manifest%has_value) then
      result%status = loaded_manifest%status
      return
    end if
    manifest = loaded_manifest%value
    if (trim(manifest%format) /= expected_format .or. &
        .not. manifest_is_pinned(manifest)) then
      call fail(result, "SRP constants manifest does not match strict profile")
      return
    end if

    call read_payload(sibling_path(manifest_path, manifest%source_filename), &
        manifest, candidate)
    if (.not. candidate%has_value) then
      result%status = candidate%status
      return
    end if
    if (.not. constants_are_pinned(candidate%value)) then
      call fail(candidate, "SRP constants payload does not match strict profile")
      result%status = candidate%status
      return
    end if

    candidate%value%provider = manifest%provider
    candidate%value%model = manifest%model
    candidate%value%release = manifest%release
    candidate%value%payload_sha256 = manifest%sha256
    candidate%value%solar_radiation_pressure_at_au_pa = &
        candidate%value%total_solar_irradiance_w_per_m2 / &
        candidate%value%speed_of_light_m_per_s
    candidate%status%code = status_ok
    candidate%status%message = "ok"
    candidate%has_value = .true.
    result = candidate
  end function load_srp_constants

  subroutine read_payload(path, manifest, result)
    character(len=*), intent(in) :: path
    type(reference_data_manifest_t), intent(in) :: manifest
    type(srp_constants_result_t), intent(inout) :: result
    integer(int8), allocatable :: bytes(:)
    integer(int8) :: trailing_byte
    type(sha256_result_t) :: digest
    character(len=512) :: line
    character(len=:), allocatable :: retained_line
    character(len=64) :: seen(9)
    character(len=:), allocatable :: key
    character(len=:), allocatable :: value
    integer :: separator
    integer :: count
    integer(i64) :: byte_count
    integer :: cursor
    integer :: unit
    integer :: io_status
    integer :: tail_status
    integer :: close_status
    logical :: exists
    logical :: has_line

    result = srp_constants_result_t()
    inquire(file=path, exist=exists, size=byte_count, iostat=io_status)
    if (io_status /= 0) then
      call fail(result, "cannot inspect SRP constants payload")
      return
    end if
    if (.not. exists) then
      call fail(result, "SRP constants payload does not exist")
      return
    end if
    if (byte_count /= manifest%byte_size .or. byte_count <= 0_i64 .or. &
        byte_count > int(huge(0), i64)) then
      call fail(result, "SRP constants payload size does not match manifest")
      return
    end if
    allocate(bytes(int(byte_count)), stat=io_status)
    if (io_status /= 0) then
      call fail(result, "cannot allocate retained SRP constants payload")
      return
    end if
    open(newunit=unit, file=trim(path), status="old", action="read", &
         access="stream", form="unformatted", iostat=io_status)
    if (io_status /= 0) then
      call fail(result, "cannot open SRP constants payload")
      return
    end if
    read(unit, iostat=io_status) bytes
    read(unit, iostat=tail_status) trailing_byte
    close(unit, iostat=close_status)
    if (io_status /= 0 .or. tail_status >= 0 .or. close_status /= 0) then
      call fail(result, "SRP constants payload cannot be retained exactly")
      return
    end if
    digest = sha256_bytes(bytes)
    if (.not. digest%has_value) then
      call fail(result, digest%status%message)
      return
    end if
    if (digest%digest /= manifest%sha256) then
      call fail(result, "SRP constants payload SHA-256 does not match manifest")
      return
    end if
    if (.not. retained_bytes_are_ascii(bytes)) then
      call fail(result, "SRP constants payload is not strict ASCII")
      return
    end if

    count = 0
    seen = ""
    cursor = 1
    do
      call next_retained_line(bytes, cursor, retained_line, has_line)
      if (.not. has_line) exit
      if (len(retained_line) >= len(line)) then
        call fail(result, "cannot read SRP constants payload")
        return
      end if
      line = ""
      line = retained_line
      if (len_trim(line) == 0 .or. line(1:1) == "#") cycle
      separator = index(line, "=")
      if (separator <= 1 .or. separator >= len_trim(line)) then
        call fail(result, "malformed SRP constants entry")
        return
      end if
      key = trim(line(:separator - 1))
      value = trim(adjustl(line(separator + 1:)))
      if (count > 0) then
        if (any(seen(:count) == key)) then
          call fail(result, "duplicate SRP constants entry")
          return
        end if
      end if
      if (count == size(seen)) then
        call fail(result, "too many SRP constants entries")
        return
      end if
      count = count + 1
      seen(count) = key
      call assign_entry(result%value, key, value, io_status)
      if (io_status /= 0) then
        call fail(result, "invalid or unknown SRP constants entry")
        return
      end if
    end do
    if (count /= size(seen)) then
      call fail(result, "SRP constants payload is incomplete")
      return
    end if
    result%has_value = .true.
  end subroutine read_payload

  pure function sibling_path(manifest_path, filename) result(path)
    character(len=*), intent(in) :: manifest_path
    character(len=*), intent(in) :: filename
    character(len=:), allocatable :: path
    integer :: slash

    slash = max(index(manifest_path, "/", back=.true.), &
        index(manifest_path, achar(92), back=.true.))
    if (slash == 0) then
      path = trim(filename)
    else
      path = manifest_path(:slash) // trim(filename)
    end if
  end function sibling_path

  pure logical function retained_bytes_are_ascii(bytes)
    integer(int8), intent(in) :: bytes(:)
    integer(int32) :: byte_value
    integer :: index_value

    retained_bytes_are_ascii = .false.
    do index_value = 1, size(bytes)
      byte_value = iand(int(bytes(index_value), int32), 255_int32)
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
      if (iand(int(bytes(index_value), int32), 255_int32) == 10_int32) then
        line_end = index_value - 1
        cursor = index_value + 1
        exit
      end if
    end do
    if (line_end == size(bytes)) cursor = size(bytes) + 1
    if (line_end >= line_start) then
      if (iand(int(bytes(line_end), int32), 255_int32) == 13_int32) &
          line_end = line_end - 1
    end if
    if (line_end < line_start) then
      line = ""
    else
      line = repeat(" ", line_end - line_start + 1)
      do index_value = line_start, line_end
        line(index_value - line_start + 1:index_value - line_start + 1) = &
            achar(iand(int(bytes(index_value), int32), 255_int32))
      end do
    end if
    has_line = .true.
  end subroutine next_retained_line

  subroutine assign_entry(constants, key, value, io_status)
    type(srp_constants_t), intent(inout) :: constants
    character(len=*), intent(in) :: key
    character(len=*), intent(in) :: value
    integer, intent(out) :: io_status

    io_status = 0
    select case (trim(key))
    case ("profile")
      constants%profile = value
    case ("pck_source_uri")
      constants%pck_source_uri = value
    case ("pck_sha256")
      constants%pck_sha256 = value
    case ("astronomical_unit_m")
      read(value, *, iostat=io_status) constants%astronomical_unit_m
    case ("speed_of_light_m_per_s")
      read(value, *, iostat=io_status) constants%speed_of_light_m_per_s
    case ("total_solar_irradiance_w_per_m2")
      read(value, *, iostat=io_status) &
          constants%total_solar_irradiance_w_per_m2
    case ("sun_radius_m")
      read(value, *, iostat=io_status) constants%sun_radius_m
    case ("earth_occulting_radius_m")
      read(value, *, iostat=io_status) constants%earth_occulting_radius_m
    case ("moon_occulting_radius_m")
      read(value, *, iostat=io_status) constants%moon_occulting_radius_m
    case default
      io_status = 1
    end select
  end subroutine assign_entry

  pure logical function manifest_is_pinned(manifest)
    type(reference_data_manifest_t), intent(in) :: manifest

    manifest_is_pinned = .false.
    if (.not. manifest%is_complete()) return
    if (.not. allocated(manifest%provider)) return
    if (.not. allocated(manifest%model)) return
    if (.not. allocated(manifest%release)) return
    if (.not. allocated(manifest%source_uri)) return
    if (.not. allocated(manifest%upstream_sha256)) return
    if (.not. allocated(manifest%sha256)) return
    if (.not. allocated(manifest%time_scale)) return
    if (.not. allocated(manifest%model_role)) return
    if (.not. allocated(manifest%signal_class)) return
    if (trim(manifest%provider) /= expected_provider) return
    if (trim(manifest%model) /= expected_model) return
    if (trim(manifest%release) /= expected_release) return
    if (trim(manifest%source_uri) /= expected_source_uri) return
    if (manifest%upstream_sha256 /= expected_upstream_sha256) return
    if (manifest%sha256 /= expected_payload_sha256) return
    if (trim(manifest%time_scale) /= "not-applicable") return
    if (trim(manifest%model_role) /= &
        "solar-radiation-pressure-constants") return
    if (trim(manifest%signal_class) /= &
        "finite-disk-solar-radiation-pressure-constants") return
    manifest_is_pinned = .true.
  end function manifest_is_pinned

  pure logical function constants_are_pinned(constants)
    type(srp_constants_t), intent(in) :: constants

    constants_are_pinned = allocated(constants%profile) .and. &
        allocated(constants%pck_source_uri) .and. &
        allocated(constants%pck_sha256)
    if (.not. constants_are_pinned) return
    constants_are_pinned = trim(constants%profile) == expected_profile .and. &
        trim(constants%pck_source_uri) == expected_pck_source_uri .and. &
        constants%pck_sha256 == expected_pck_sha256 .and. &
        all(ieee_is_finite([constants%astronomical_unit_m, &
            constants%speed_of_light_m_per_s, &
            constants%total_solar_irradiance_w_per_m2, &
            constants%sun_radius_m, constants%earth_occulting_radius_m, &
            constants%moon_occulting_radius_m])) .and. &
        constants%astronomical_unit_m == expected_au_m .and. &
        constants%speed_of_light_m_per_s == expected_c_m_per_s .and. &
        constants%total_solar_irradiance_w_per_m2 == &
            expected_tsi_w_per_m2 .and. &
        constants%sun_radius_m == expected_sun_radius_m .and. &
        constants%earth_occulting_radius_m == expected_earth_radius_m .and. &
        constants%moon_occulting_radius_m == expected_moon_radius_m
  end function constants_are_pinned

  pure logical function constants_is_initialized(self)
    class(srp_constants_t), intent(in) :: self

    constants_is_initialized = .false.
    if (.not. constants_are_pinned(self)) return
    if (.not. allocated(self%provider)) return
    if (.not. allocated(self%model)) return
    if (.not. allocated(self%release)) return
    if (.not. allocated(self%payload_sha256)) return
    if (self%payload_sha256 /= expected_payload_sha256) return
    if (.not. ieee_is_finite( &
        self%solar_radiation_pressure_at_au_pa)) return
    if (self%solar_radiation_pressure_at_au_pa <= 0.0_r64) return
    constants_is_initialized = .true.
  end function constants_is_initialized

  pure real(r64) function constants_au_m(self)
    class(srp_constants_t), intent(in) :: self

    constants_au_m = self%astronomical_unit_m
  end function constants_au_m

  pure real(r64) function constants_pressure_at_au_pa(self)
    class(srp_constants_t), intent(in) :: self

    constants_pressure_at_au_pa = self%solar_radiation_pressure_at_au_pa
  end function constants_pressure_at_au_pa

  pure real(r64) function constants_speed_of_light_m_per_s(self)
    class(srp_constants_t), intent(in) :: self

    constants_speed_of_light_m_per_s = self%speed_of_light_m_per_s
  end function constants_speed_of_light_m_per_s

  pure real(r64) function constants_total_solar_irradiance_w_per_m2(self)
    class(srp_constants_t), intent(in) :: self

    constants_total_solar_irradiance_w_per_m2 = &
        self%total_solar_irradiance_w_per_m2
  end function constants_total_solar_irradiance_w_per_m2

  pure real(r64) function constants_solar_radius_m(self)
    class(srp_constants_t), intent(in) :: self

    constants_solar_radius_m = self%sun_radius_m
  end function constants_solar_radius_m

  pure real(r64) function constants_earth_radius_m(self)
    class(srp_constants_t), intent(in) :: self

    constants_earth_radius_m = self%earth_occulting_radius_m
  end function constants_earth_radius_m

  pure real(r64) function constants_moon_radius_m(self)
    class(srp_constants_t), intent(in) :: self

    constants_moon_radius_m = self%moon_occulting_radius_m
  end function constants_moon_radius_m

  pure function constants_profile_name(self) result(value)
    class(srp_constants_t), intent(in) :: self
    character(len=:), allocatable :: value

    if (allocated(self%profile)) then
      value = self%profile
    else
      value = ""
    end if
  end function constants_profile_name

  pure function constants_model_name(self) result(value)
    class(srp_constants_t), intent(in) :: self
    character(len=:), allocatable :: value

    if (allocated(self%model)) then
      value = self%model
    else
      value = ""
    end if
  end function constants_model_name

  pure function constants_payload_identity(self) result(value)
    class(srp_constants_t), intent(in) :: self
    character(len=:), allocatable :: value

    if (allocated(self%payload_sha256)) then
      value = self%payload_sha256
    else
      value = ""
    end if
  end function constants_payload_identity

  subroutine fail(result, message)
    type(srp_constants_result_t), intent(inout) :: result
    character(len=*), intent(in) :: message

    result%value = srp_constants_t()
    result%has_value = .false.
    result%status%code = status_invalid_data
    result%status%message = message
  end subroutine fail

end module apsis_srp_constants
