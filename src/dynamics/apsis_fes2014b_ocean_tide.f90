module apsis_fes2014b_ocean_tide
  !! FES2014b POT ocean-tide geopotential reader and evaluator.
  !!
  !! The input is the IERS/Orekit ``Cnm-Snm`` POT text format.  Each record
  !! carries the four prograde/retrograde coefficients C+, S+, C-, S- in
  !! units of 1e-11 normalized Stokes coefficients.  At an epoch the
  !! coefficients are synthesized according to IERS Conventions (2010),
  !! equation (6.15), using the SOFA-backed Doodson arguments supplied by
  !! ``apsis_got56_ocean_tide``.
  use, intrinsic :: iso_fortran_env, only: int8, int32
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use apsis_fundamental_astronomy, only: fa_fad03, fa_faf03, fa_fal03, &
      fa_falp03, fa_faom03, fa_gmst06
  use apsis_got56_ocean_tide, only: got56_doodson_beta
  use apsis_gravity_evaluation, only: gravity_evaluation_result_t, &
      evaluate_perturbing_gravity_from_coefficients
  use apsis_kinds, only: i64, r64
  use apsis_reference_data_io, only: load_reference_data_manifest_only, &
      reference_data_manifest_result_t, reference_data_manifest_t
  use apsis_sha256, only: sha256_bytes, sha256_result_t
  use apsis_status, only: operation_status_t, status_invalid_argument, &
      status_invalid_data, status_missing_data, status_ok
  use apsis_time_types, only: epoch_t, time_scale_tt, time_scale_ut1
  implicit none
  private

  real(r64), parameter :: fes_coefficient_scale = 1.0e-11_r64
  real(r64), parameter :: default_gm_m3_per_s2 = 3.986004415e14_r64
  real(r64), parameter :: default_reference_radius_m = 6378136.3_r64
  real(r64), parameter :: pi = acos(-1.0_r64)
  real(r64), parameter :: twopi = 2.0_r64*pi
  real(r64), parameter :: dj00 = 2451545.0_r64
  real(r64), parameter :: days_per_century = 36525.0_r64
  character(len=*), parameter :: expected_header_1 = &
      "Coefficients to compute variations in normalized Stokes coefficients (unit = 10^-11)"
  character(len=*), parameter :: expected_header_3 = &
      "(+ equilibrium Om1/Om2, S1 atmospheric tide NOT included, MSf is from FES2014c)"
  character(len=*), parameter :: expected_header_4 = &
      "Doodson Darw  l   m    DelC+     DelS+     DelC-     DelS-"

  type, public :: fes2014b_doodson_t
    character(len=16) :: code = ""
    character(len=32) :: name = ""
    integer :: multipliers(6) = 0
  end type fes2014b_doodson_t

  type, public :: fes2014b_term_t
    integer :: wave = 0
    integer :: degree = -1
    integer :: order = -1
    real(r64) :: c_plus = 0.0_r64
    real(r64) :: s_plus = 0.0_r64
    real(r64) :: c_minus = 0.0_r64
    real(r64) :: s_minus = 0.0_r64
  end type fes2014b_term_t

  type, public :: fes2014b_model_t
    private
    character(len=32) :: model_name_value = ""
    integer :: maximum_degree = -1
    integer :: maximum_order = -1
    integer :: nwaves = 0
    integer :: nterms = 0
    real(r64) :: gm_m3_per_s2 = default_gm_m3_per_s2
    real(r64) :: reference_radius_m = default_reference_radius_m
    type(fes2014b_doodson_t), allocatable :: waves(:)
    type(fes2014b_term_t), allocatable :: terms(:)
    real(r64), allocatable :: c_synthesis(:,:)
    real(r64), allocatable :: s_synthesis(:,:)
  contains
    procedure, public :: is_initialized => fes_model_is_initialized
    procedure, public :: model_name => fes_model_name
    procedure, public :: max_degree => fes_model_max_degree
    procedure, public :: max_order => fes_model_max_order
    procedure, public :: wave_count => fes_model_wave_count
    procedure, public :: term_count => fes_model_term_count
    procedure, public :: gm => fes_model_gm
    procedure, public :: reference_radius => fes_model_radius
    procedure, public :: wave => fes_model_wave
    procedure, public :: term => fes_model_term
  end type fes2014b_model_t

  type, public :: fes2014b_model_result_t
    type(fes2014b_model_t) :: value
    type(operation_status_t) :: status
    logical :: has_value = .false.
  end type fes2014b_model_result_t

  public :: load_fes2014b_from_manifest
  public :: evaluate_fes2014b_perturbing_gravity_with_options

contains

  function parse_fes2014b_retained(bytes) result(result)
    !! Parse one immutable strict-ASCII FES2014b POT byte image.
    integer(int8), intent(in) :: bytes(:)
    type(fes2014b_model_result_t) :: result
    character(len=4096) :: line
    character(len=:), allocatable :: retained_line
    character(len=64) :: code, name
    real(r64) :: values(4)
    integer :: cursor, ios, line_number, degree, order, max_degree, max_order
    integer :: wave, observed_max_degree, observed_max_order
    integer :: last_wave, packed, allocation_status
    logical :: header_1_seen, header_2_seen, header_3_seen, header_4_seen
    logical :: header_model_ok, data_seen, has_line
    logical, allocatable :: current_wave_seen(:)
    integer :: multipliers(6)

    if (.not. retained_bytes_are_ascii(bytes)) then
      call fail_model(result, status_invalid_data, &
          "FES2014b POT payload is not strict ASCII")
      return
    end if
    result%value%model_name_value = "FES2014b"
    result%value%gm_m3_per_s2 = default_gm_m3_per_s2
    result%value%reference_radius_m = default_reference_radius_m
    allocate(result%value%waves(0), result%value%terms(0), stat=ios)
    if (ios /= 0) then
      call fail_model(result, status_invalid_data, &
          "cannot allocate FES2014b parser arrays")
      return
    end if
    header_1_seen = .false.; header_2_seen = .false.
    header_3_seen = .false.; header_4_seen = .false.
    header_model_ok = .false.; data_seen = .false.
    line_number = 0
    max_degree = -1; max_order = -1
    observed_max_degree = -1; observed_max_order = -1
    last_wave = 0
    cursor = 1
    do
      call next_retained_line(bytes, cursor, retained_line, has_line)
      if (.not. has_line) exit
      line_number = line_number + 1
      if (len(retained_line) >= len(line)) then
        call fail_model(result, status_invalid_data, &
            "FES2014b POT payload line exceeds parser limit")
        return
      end if
      line = ""
      line = retained_line
      line = adjustl(line)
      if (len_trim(line) == 0) cycle
      if (line(1:1) == "#") cycle

      if (.not. header_1_seen) then
        if (trim(line) /= expected_header_1) then
          call fail_model(result, status_invalid_data, &
              "invalid FES2014b POT unit/header line")
          return
        end if
        header_1_seen = .true.
        cycle
      end if
      if (.not. header_2_seen) then
        call parse_model_header(line, max_degree, max_order, header_model_ok)
        if (.not. header_model_ok) then
          call fail_model(result, status_invalid_data, &
              "invalid FES2014b POT model header")
          return
        end if
        allocate(current_wave_seen(fes2014b_packed_count(max_degree)), &
            stat=allocation_status)
        if (allocation_status /= 0) then
          call fail_model(result, status_invalid_data, &
              "cannot allocate FES2014b duplicate-index workspace")
          return
        end if
        current_wave_seen = .false.
        header_2_seen = .true.
        cycle
      end if
      if (.not. header_3_seen) then
        if (trim(line) /= expected_header_3) then
          call fail_model(result, status_invalid_data, &
              "unsupported FES2014b POT tide-band header")
          return
        end if
        header_3_seen = .true.
        cycle
      end if
      if (.not. header_4_seen) then
        if (trim(line) /= expected_header_4) then
          call fail_model(result, status_invalid_data, &
              "invalid FES2014b POT column header")
          return
        end if
        header_4_seen = .true.
        cycle
      end if

      read(line, *, iostat=ios) code, name, degree, order, values
      if (ios /= 0) then
        call fail_model(result, status_invalid_data, &
            "malformed FES2014b POT coefficient record")
        return
      end if
      if (.not. parse_doodson(code, multipliers)) then
        call fail_model(result, status_invalid_data, &
            "invalid FES2014b POT Doodson number")
        return
      end if
      if (degree < 0 .or. degree > max_degree .or. order < 0 .or. &
          order > degree .or. order > max_order .or. &
          .not. all(ieee_is_finite(values))) then
        call fail_model(result, status_invalid_data, &
            "invalid FES2014b POT triangular coefficient record")
        return
      end if
      if (.not. append_or_find_wave(result%value, code, name, multipliers, &
          wave)) then
        call fail_model(result, status_invalid_data, &
            "non-contiguous or duplicate FES2014b POT Doodson wave")
        return
      end if
      if (wave /= last_wave) then
        current_wave_seen = .false.
        last_wave = wave
      end if
      packed = fes2014b_packed_index(degree, order)
      if (current_wave_seen(packed)) then
        call fail_model(result, status_invalid_data, &
            "duplicate FES2014b POT coefficient record")
        return
      end if
      current_wave_seen(packed) = .true.
      if (.not. append_term(result%value, wave, degree, order, values)) then
        call fail_model(result, status_invalid_data, &
            "duplicate or invalid FES2014b POT coefficient record")
        return
      end if
      data_seen = .true.
      observed_max_degree = max(observed_max_degree, degree)
      observed_max_order = max(observed_max_order, order)
    end do

    if (.not. header_1_seen .or. .not. header_2_seen .or. &
        .not. header_3_seen .or. .not. header_4_seen .or. .not. data_seen .or. &
        max_degree < 0 .or. max_order < 0 .or. observed_max_degree /= max_degree .or. &
        observed_max_order /= max_order .or. result%value%nwaves <= 0) then
      call fail_model(result, status_invalid_data, &
          "incomplete FES2014b POT header or triangular data")
      return
    end if
    result%value%maximum_degree = max_degree
    result%value%maximum_order = max_order
    if (.not. validate_global_triangle(result%value)) then
      call fail_model(result, status_invalid_data, &
          "FES2014b POT coefficient support is not a complete triangle")
      return
    end if
    if (.not. prepare_synthesis_workspace(result%value)) then
      call fail_model(result, status_invalid_data, &
          "cannot prepare FES2014b coefficient synthesis workspace")
      return
    end if
    result%status%code = status_ok
    result%status%message = "FES2014b POT payload loaded"
    result%has_value = .true.
  end function parse_fes2014b_retained

  function verify_fes2014b_retained(bytes, manifest) result(result)
    !! Verify and parse the exact retained byte image named by ``manifest``.
    integer(int8), intent(in) :: bytes(:)
    type(reference_data_manifest_t), intent(in) :: manifest
    type(fes2014b_model_result_t) :: result
    type(sha256_result_t) :: digest

    if (.not. manifest%is_complete()) then
      call fail_model(result, status_invalid_data, &
          "FES2014b POT manifest is incomplete")
      return
    end if
    if (.not. allocated(manifest%format)) then
      call fail_model(result, status_invalid_data, &
          "FES2014b POT manifest format is missing")
      return
    end if
    if (trim(manifest%format) /= "fes2014b-pot-ocean-tide") then
      call fail_model(result, status_invalid_data, &
          "FES2014b POT manifest has unexpected format")
      return
    end if
    if (manifest%byte_size <= 0_i64 .or. &
        manifest%byte_size > int(huge(0), i64)) then
      call fail_model(result, status_invalid_data, &
          "FES2014b POT manifest byte size is unsupported")
      return
    end if
    if (size(bytes) /= int(manifest%byte_size)) then
      call fail_model(result, status_invalid_data, &
          "FES2014b POT payload size does not match manifest")
      return
    end if
    digest = sha256_bytes(bytes)
    if (.not. digest%has_value) then
      call fail_model(result, digest%status%code, digest%status%message)
      return
    end if
    if (.not. allocated(manifest%sha256)) then
      call fail_model(result, status_invalid_data, &
          "FES2014b POT manifest SHA-256 is missing")
      return
    end if
    if (digest%digest /= manifest%sha256) then
      call fail_model(result, status_invalid_data, &
          "FES2014b POT payload SHA-256 does not match manifest")
      return
    end if
    if (.not. retained_bytes_are_ascii(bytes)) then
      call fail_model(result, status_invalid_data, &
          "FES2014b POT payload is not strict ASCII")
      return
    end if
    result = parse_fes2014b_retained(bytes)
    if (.not. result%has_value) return
    if (result%value%maximum_degree /= int(manifest%maximum_degree) .or. &
        result%value%maximum_order /= int(manifest%maximum_order) .or. &
        result%value%nwaves /= int(manifest%constituent_count) .or. &
        abs(result%value%gm_m3_per_s2 - &
            manifest%earth_gravity_constant_m3_s2) > 1.0e-3_r64 .or. &
        abs(result%value%reference_radius_m - &
            manifest%reference_radius_m) > 1.0e-6_r64) then
      call fail_model(result, status_invalid_data, &
          "FES2014b POT payload metadata does not match manifest")
      return
    end if
    result%status%code = status_ok
    result%status%message = "verified retained FES2014b POT payload loaded"
  end function verify_fes2014b_retained

  function load_fes2014b_retained(manifest_path, manifest) result(result)
    !! Read the payload once and verify/parse that same immutable byte image.
    character(len=*), intent(in) :: manifest_path
    type(reference_data_manifest_t), intent(in) :: manifest
    type(fes2014b_model_result_t) :: result
    integer(int8), allocatable :: bytes(:)
    type(operation_status_t) :: status

    if (len_trim(manifest_path) == 0) then
      call fail_model(result, status_invalid_argument, &
          "FES2014b POT manifest path is required")
      return
    end if
    if (.not. manifest%is_complete()) then
      call fail_model(result, status_invalid_data, &
          "FES2014b POT manifest is incomplete")
      return
    end if
    if (.not. allocated(manifest%format)) then
      call fail_model(result, status_invalid_data, &
          "FES2014b POT manifest format is missing")
      return
    end if
    if (trim(manifest%format) /= "fes2014b-pot-ocean-tide") then
      call fail_model(result, status_invalid_data, &
          "FES2014b POT manifest has unexpected format")
      return
    end if
    if (.not. allocated(manifest%source_filename)) then
      call fail_model(result, status_invalid_data, &
          "FES2014b POT manifest source filename is missing")
      return
    end if
    call read_retained_payload(sibling_path(manifest_path, &
        manifest%source_filename), bytes, status, manifest%byte_size)
    if (status%code /= status_ok) then
      call fail_model(result, status%code, status%message)
      return
    end if
    result = verify_fes2014b_retained(bytes, manifest)
  end function load_fes2014b_retained

  function load_fes2014b_from_manifest(manifest_path) result(result)
    character(len=*), intent(in) :: manifest_path
    type(fes2014b_model_result_t) :: result
    type(reference_data_manifest_result_t) :: loaded_manifest

    loaded_manifest = load_reference_data_manifest_only(manifest_path)
    if (.not. loaded_manifest%has_value) then
      result%status = loaded_manifest%status
      return
    end if
    result = load_fes2014b_retained(manifest_path, loaded_manifest%value)
  end function load_fes2014b_from_manifest

  function evaluate_fes2014b_perturbing_gravity_with_options(model, epoch_tt, &
      epoch_ut1, position_itrs_m, include_position_jacobian) result(result)
    type(fes2014b_model_t), intent(in) :: model
    type(epoch_t), intent(in) :: epoch_tt
    type(epoch_t), intent(in) :: epoch_ut1
    real(r64), intent(in) :: position_itrs_m(3)
    logical, intent(in) :: include_position_jacobian
    type(gravity_evaluation_result_t) :: result

    if (.not. model%is_initialized()) then
      result%status%code = status_missing_data
      result%status%message = "FES2014b model is not initialized"
      return
    end if
    block
      real(r64) :: beta(6)
      real(r64) :: phase(model%nwaves)
      real(r64) :: cbar(fes2014b_packed_count(model%maximum_degree))
      real(r64) :: sbar(fes2014b_packed_count(model%maximum_degree))
      type(operation_status_t) :: status

      call synthesize_fes2014b_coefficients(model, epoch_tt, epoch_ut1, &
          beta, phase, cbar, sbar, status)
      if (status%code /= status_ok) then
        result%status = status
        return
      end if
      result = evaluate_perturbing_gravity_from_coefficients( &
          model%gm_m3_per_s2, model%reference_radius_m, cbar, sbar, &
          model%maximum_degree, model%maximum_order, position_itrs_m, &
          include_position_jacobian)
    end block
  end function evaluate_fes2014b_perturbing_gravity_with_options

  subroutine synthesize_fes2014b_coefficients(model, epoch_tt, epoch_ut1, &
      beta, phase, cbar, sbar, status)
    type(fes2014b_model_t), intent(in) :: model
    type(epoch_t), intent(in) :: epoch_tt
    type(epoch_t), intent(in) :: epoch_ut1
    real(r64), intent(out) :: beta(6)
    real(r64), intent(out) :: phase(:)
    real(r64), intent(out) :: cbar(:)
    real(r64), intent(out) :: sbar(:)
    type(operation_status_t), intent(out) :: status
    real(r64) :: phase_cosine(size(phase)), phase_sine(size(phase))
    real(r64) :: phase_components(2*size(phase))
    real(r64) :: theta
    real(r64) :: gamma, lunar_anomaly, solar_anomaly, f_argument
    real(r64) :: d_argument, omega_argument, tc
    integer :: wave
    integer :: c_tau, c_s, c_h, c_p, c_nprime, c_ps
    integer :: c_l, c_lprime, c_f, c_d, c_omega

    status = operation_status_t()
    if (.not. model%is_initialized()) then
      status%code = status_missing_data
      status%message = "FES2014b model is not initialized"
      return
    end if
    if (size(phase) /= model%nwaves .or. &
        size(cbar) /= fes2014b_packed_count(model%maximum_degree) .or. &
        size(sbar) /= size(cbar)) then
      status%code = status_invalid_argument
      status%message = "FES2014b coefficient workspace has incompatible shape"
      return
    end if
    call got56_doodson_beta(epoch_tt, epoch_ut1, beta, status)
    if (status%code /= status_ok) return
    ! FES POT phases use the Delaunay arguments of IERS 2010 Eq. 6.15.
    ! beta=(tau,s,h,p,N0,ps) remains available for public diagnostics, while
    ! gamma=GMST+pi is the first Delaunay-form argument of the POT convention.
    tc = (epoch_tt%jd%value() - dj00) / days_per_century
    gamma = modulo(fa_gmst06(epoch_ut1%jd%part1, epoch_ut1%jd%part2, &
        epoch_tt%jd%part1, epoch_tt%jd%part2) + pi, twopi)
    lunar_anomaly = modulo(fa_fal03(tc), twopi)
    solar_anomaly = modulo(fa_falp03(tc), twopi)
    f_argument = modulo(fa_faf03(tc), twopi)
    d_argument = modulo(fa_fad03(tc), twopi)
    omega_argument = modulo(fa_faom03(tc), twopi)
    phase = 0.0_r64
    do wave = 1, model%nwaves
      c_tau = model%waves(wave)%multipliers(1)
      c_s = model%waves(wave)%multipliers(2)
      c_h = model%waves(wave)%multipliers(3)
      c_p = model%waves(wave)%multipliers(4)
      c_nprime = model%waves(wave)%multipliers(5)
      c_ps = model%waves(wave)%multipliers(6)
      c_l = -c_p
      c_lprime = -c_ps
      c_f = -c_tau + c_s + c_h + c_p + c_ps
      c_d = -c_h - c_ps
      c_omega = -c_tau + c_s + c_h + c_p - c_nprime + c_ps
      theta = real(c_tau, r64)*gamma + real(c_l, r64)*lunar_anomaly + &
          real(c_lprime, r64)*solar_anomaly + real(c_f, r64)*f_argument + &
          real(c_d, r64)*d_argument + real(c_omega, r64)*omega_argument
      phase(wave) = modulo(theta, twopi)
      phase_cosine(wave) = cos(phase(wave))
      phase_sine(wave) = sin(phase(wave))
    end do
    phase_components(1:2*model%nwaves:2) = phase_cosine
    phase_components(2:2*model%nwaves:2) = phase_sine
    cbar = matmul(phase_components, model%c_synthesis)
    sbar = matmul(phase_components, model%s_synthesis)
    cbar(fes2014b_packed_index(0, 0)) = &
        1.0_r64 + cbar(fes2014b_packed_index(0, 0))
    if (model%maximum_degree >= 1) then
      cbar(fes2014b_packed_index(1, 0): &
          fes2014b_packed_index(1, 1)) = 0.0_r64
      sbar(fes2014b_packed_index(1, 0): &
          fes2014b_packed_index(1, 1)) = 0.0_r64
    end if
    status%code = status_ok
    status%message = "FES2014b POT coefficients synthesized"
  end subroutine synthesize_fes2014b_coefficients

  pure integer function fes2014b_packed_index(degree, order)
    integer, intent(in) :: degree, order
    fes2014b_packed_index = degree*(degree + 1)/2 + order + 1
  end function fes2014b_packed_index

  pure integer function fes2014b_packed_count(degree)
    integer, intent(in) :: degree
    fes2014b_packed_count = (degree + 1)*(degree + 2)/2
  end function fes2014b_packed_count

  subroutine read_retained_payload(path, bytes, status, expected_byte_count)
    character(len=*), intent(in) :: path
    integer(int8), allocatable, intent(out) :: bytes(:)
    type(operation_status_t), intent(out) :: status
    integer(i64), intent(in), optional :: expected_byte_count
    integer(int8) :: trailing_byte
    integer(i64) :: byte_count
    integer :: unit, io_status, tail_status, close_status
    logical :: exists

    status = operation_status_t()
    inquire(file=path, exist=exists, size=byte_count, iostat=io_status)
    if (io_status /= 0) then
      status%code = status_invalid_data
      status%message = "cannot inspect FES2014b POT payload"
      return
    end if
    if (.not. exists) then
      status%code = status_missing_data
      status%message = "FES2014b POT payload does not exist"
      return
    end if
    if (byte_count <= 0_i64 .or. byte_count > int(huge(0), i64)) then
      status%code = status_invalid_data
      status%message = "FES2014b POT payload has unsupported size"
      return
    end if
    if (present(expected_byte_count)) then
      if (byte_count /= expected_byte_count) then
        status%code = status_invalid_data
        status%message = "FES2014b POT payload size does not match manifest"
        return
      end if
    end if
    allocate(bytes(int(byte_count)), stat=io_status)
    if (io_status /= 0) then
      status%code = status_invalid_data
      status%message = "cannot allocate retained FES2014b POT payload"
      return
    end if
    open(newunit=unit, file=path, access="stream", form="unformatted", &
        status="old", action="read", iostat=io_status)
    if (io_status /= 0) then
      status%code = status_missing_data
      status%message = "cannot open FES2014b POT payload"
      return
    end if
    read(unit, iostat=io_status) bytes
    read(unit, iostat=tail_status) trailing_byte
    close(unit, iostat=close_status)
    if (io_status /= 0 .or. tail_status >= 0 .or. close_status /= 0) then
      status%code = status_invalid_data
      status%message = "FES2014b POT payload cannot be retained exactly"
      return
    end if
    status%code = status_ok
    status%message = "ok"
  end subroutine read_retained_payload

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
          byte_value == 13 .or. &
          (byte_value >= 32 .and. byte_value <= 126))) return
    end do
    retained_bytes_are_ascii = .true.
  end function retained_bytes_are_ascii

  subroutine next_retained_line(bytes, cursor, line, has_line)
    integer(int8), intent(in) :: bytes(:)
    integer, intent(inout) :: cursor
    character(len=:), allocatable, intent(out) :: line
    logical, intent(out) :: has_line
    integer :: index_value, line_end, line_start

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

  subroutine parse_model_header(line, maximum_degree, maximum_order, valid)
    character(len=*), intent(in) :: line
    integer, intent(out) :: maximum_degree, maximum_order
    logical, intent(out) :: valid
    integer :: open_paren, comma, close_paren, ios
    character(len=:), allocatable :: prefix

    maximum_degree = -1; maximum_order = -1; valid = .false.
    prefix = "Ocean tide model: FES2014b up to ("
    if (index(trim(line), prefix) /= 1) return
    open_paren = index(line, "(")
    comma = index(line, ",")
    close_paren = index(line, ")")
    if (open_paren <= 0 .or. comma <= open_paren .or. &
        close_paren <= comma .or. close_paren /= len_trim(line)) return
    read(line(open_paren + 1:comma - 1), *, iostat=ios) maximum_degree
    if (ios /= 0) return
    read(line(comma + 1:close_paren - 1), *, iostat=ios) maximum_order
    if (ios /= 0 .or. maximum_degree < 2 .or. maximum_order < 0 .or. &
        maximum_order > maximum_degree) return
    valid = .true.
  end subroutine parse_model_header

  logical function parse_doodson(text, multipliers)
    character(len=*), intent(in) :: text
    integer, intent(out) :: multipliers(6)
    character(len=:), allocatable :: digits_text
    character(len=1) :: character_digit
    integer :: separator, i, digit, ios

    multipliers = 0
    parse_doodson = .false.
    separator = index(text, ".")
    if (separator == 0) separator = index(text, ",")
    if (separator <= 0 .or. separator /= len_trim(text) - 3 .or. &
        index(text(separator + 1:), ".") > 0 .or. &
        index(text(separator + 1:), ",") > 0) return
    digits_text = trim(text(:separator - 1)) // trim(text(separator + 1:))
    if (len(digits_text) == 5) digits_text = "0" // digits_text
    if (len(digits_text) /= 6) return
    do i = 1, 6
      character_digit = digits_text(i:i)
      read(character_digit, *, iostat=ios) digit
      if (ios /= 0 .or. digit < 0 .or. digit > 9) return
      if (i == 1) then
        multipliers(i) = digit
      else
        multipliers(i) = digit - 5
      end if
    end do
    parse_doodson = .true.
  end function parse_doodson

  logical function append_or_find_wave(model, code, name, multipliers, wave)
    type(fes2014b_model_t), intent(inout) :: model
    character(len=*), intent(in) :: code, name
    integer, intent(in) :: multipliers(6)
    integer, intent(out) :: wave
    type(fes2014b_doodson_t), allocatable :: temporary(:)
    integer :: i, ios

    append_or_find_wave = .false.; wave = 0
    do i = 1, model%nwaves
      if (all(model%waves(i)%multipliers == multipliers)) then
        if (i /= model%nwaves .or. trim(model%waves(i)%name) /= trim(name)) return
        wave = i
        append_or_find_wave = .true.
        return
      end if
    end do
    allocate(temporary(model%nwaves + 1), stat=ios)
    if (ios /= 0) return
    if (model%nwaves > 0) temporary(:model%nwaves) = model%waves
    model%nwaves = model%nwaves + 1
    temporary(model%nwaves)%code = trim(code)
    temporary(model%nwaves)%name = trim(name)
    temporary(model%nwaves)%multipliers = multipliers
    call move_alloc(temporary, model%waves)
    wave = model%nwaves
    append_or_find_wave = .true.
  end function append_or_find_wave

  logical function append_term(model, wave, degree, order, values)
    type(fes2014b_model_t), intent(inout) :: model
    integer, intent(in) :: wave, degree, order
    real(r64), intent(in) :: values(4)
    type(fes2014b_term_t), allocatable :: temporary(:)
    integer :: ios, new_capacity

    append_term = .false.
    if (model%nterms >= size(model%terms)) then
      new_capacity = max(64, 2 * max(1, size(model%terms)))
      allocate(temporary(new_capacity), stat=ios)
      if (ios /= 0) return
      if (model%nterms > 0) temporary(:model%nterms) = &
          model%terms(:model%nterms)
      call move_alloc(temporary, model%terms)
    end if
    model%nterms = model%nterms + 1
    model%terms(model%nterms) = fes2014b_term_t(wave, degree, order, &
        fes_coefficient_scale*values(1), fes_coefficient_scale*values(2), &
        fes_coefficient_scale*values(3), fes_coefficient_scale*values(4))
    append_term = .true.
  end function append_term

  logical function validate_global_triangle(model)
    type(fes2014b_model_t), intent(in) :: model
    logical, allocatable :: seen(:)
    integer :: degree, order, i, packed

    validate_global_triangle = .false.
    if (model%maximum_degree < 0 .or. model%maximum_order < 0) return
    allocate(seen(fes2014b_packed_count(model%maximum_degree)))
    seen = .false.
    do i = 1, model%nterms
      packed = fes2014b_packed_index(model%terms(i)%degree, model%terms(i)%order)
      seen(packed) = .true.
    end do
    do degree = 0, model%maximum_degree
      do order = 0, min(degree, model%maximum_order)
        if (.not. seen(fes2014b_packed_index(degree, order))) return
      end do
    end do
    validate_global_triangle = .true.
  end function validate_global_triangle

  logical function prepare_synthesis_workspace(model)
    type(fes2014b_model_t), intent(inout) :: model
    integer :: component, i, ios, packed

    prepare_synthesis_workspace = .false.
    allocate(model%c_synthesis(2*model%nwaves, &
        fes2014b_packed_count(model%maximum_degree)), &
        model%s_synthesis(2*model%nwaves, &
        fes2014b_packed_count(model%maximum_degree)), stat=ios)
    if (ios /= 0) return
    model%c_synthesis = 0.0_r64
    model%s_synthesis = 0.0_r64
    do i = 1, model%nterms
      component = 2*model%terms(i)%wave - 1
      packed = fes2014b_packed_index(model%terms(i)%degree, &
          model%terms(i)%order)
      model%c_synthesis(component, packed) = &
          model%terms(i)%c_plus + model%terms(i)%c_minus
      model%c_synthesis(component + 1, packed) = &
          model%terms(i)%s_plus + model%terms(i)%s_minus
      model%s_synthesis(component, packed) = &
          model%terms(i)%s_plus - model%terms(i)%s_minus
      model%s_synthesis(component + 1, packed) = &
          -(model%terms(i)%c_plus - model%terms(i)%c_minus)
    end do
    prepare_synthesis_workspace = .true.
  end function prepare_synthesis_workspace

  pure logical function fes_model_is_initialized(self)
    class(fes2014b_model_t), intent(in) :: self
    fes_model_is_initialized = self%maximum_degree >= 0 .and. &
        self%maximum_order >= 0 .and. self%maximum_order <= self%maximum_degree .and. &
        allocated(self%waves) .and. allocated(self%terms) .and. &
        allocated(self%c_synthesis) .and. allocated(self%s_synthesis) .and. &
        self%nwaves > 0 .and. self%nterms > 0
  end function fes_model_is_initialized

  pure function fes_model_name(self) result(name)
    class(fes2014b_model_t), intent(in) :: self
    character(len=:), allocatable :: name
    name = trim(self%model_name_value)
  end function fes_model_name

  pure integer function fes_model_max_degree(self)
    class(fes2014b_model_t), intent(in) :: self
    fes_model_max_degree = self%maximum_degree
  end function fes_model_max_degree

  pure integer function fes_model_max_order(self)
    class(fes2014b_model_t), intent(in) :: self
    fes_model_max_order = self%maximum_order
  end function fes_model_max_order

  pure integer function fes_model_wave_count(self)
    class(fes2014b_model_t), intent(in) :: self
    fes_model_wave_count = self%nwaves
  end function fes_model_wave_count

  pure integer function fes_model_term_count(self)
    class(fes2014b_model_t), intent(in) :: self
    fes_model_term_count = self%nterms
  end function fes_model_term_count

  pure real(r64) function fes_model_gm(self)
    class(fes2014b_model_t), intent(in) :: self
    fes_model_gm = self%gm_m3_per_s2
  end function fes_model_gm

  pure real(r64) function fes_model_radius(self)
    class(fes2014b_model_t), intent(in) :: self
    fes_model_radius = self%reference_radius_m
  end function fes_model_radius

  pure function fes_model_wave(self, index) result(wave)
    class(fes2014b_model_t), intent(in) :: self
    integer, intent(in) :: index
    type(fes2014b_doodson_t) :: wave
    wave = self%waves(index)
  end function fes_model_wave

  pure function fes_model_term(self, index) result(term)
    class(fes2014b_model_t), intent(in) :: self
    integer, intent(in) :: index
    type(fes2014b_term_t) :: term
    term = self%terms(index)
  end function fes_model_term

  subroutine fail_model(result, code, message)
    type(fes2014b_model_result_t), intent(inout) :: result
    integer, intent(in) :: code
    character(len=*), intent(in) :: message
    result = fes2014b_model_result_t()
    result%status%code = code
    result%status%message = trim(message)
    result%has_value = .false.
  end subroutine fail_model

end module apsis_fes2014b_ocean_tide
