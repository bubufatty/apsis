module apsis_binary_pck_type2
  !! Strict little-endian DAF/PCK Type-2 reader for lunar PA orientation.
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use, intrinsic :: iso_fortran_env, only: int8
  use apsis_kinds, only: i32, i64, r64
  use apsis_reference_data_io, only: load_verified_reference_data, &
      reference_data_manifest_t, reference_data_result_t
  use apsis_status, only: operation_status_t, status_invalid_argument, &
      status_invalid_data, status_ok, status_outside_validity
  use apsis_time_types, only: epoch_t, time_scale_tdb
  implicit none
  private

  character(len=*), parameter :: expected_format = "naif-binary-pck-type2"
  character(len=*), parameter :: expected_sha256 = &
      "60CD55AA401EA2EA97360636F567554BFE4E37BB829F901B4460A455DFAF783F"
  character(len=*), parameter :: daf_id = "DAF/PCK "
  character(len=*), parameter :: daf_little_endian = "LTL-IEEE"
  integer, parameter :: record_bytes = 1024
  integer, parameter :: word_bytes = 8
  integer, parameter :: maximum_segments = 16
  integer(i32), parameter, public :: moon_pa_de440_frame_class_id = 31008_i32
  integer(i32), parameter :: j2000_frame_id = 1_i32
  real(r64), parameter :: j2000_jd = 2451545.0_r64
  real(r64), parameter :: seconds_per_day = 86400.0_r64
  real(r64), parameter :: pi = acos(-1.0_r64)

  type :: pck_type2_segment_t
    integer(i32) :: frame_class_id = 0_i32
    integer(i32) :: reference_frame_id = 0_i32
    integer(i64) :: first_address = 0_i64
    integer(i64) :: last_address = 0_i64
    integer(i64) :: record_size = 0_i64
    integer(i64) :: record_count = 0_i64
    integer :: degree = -1
    real(r64) :: start_et_seconds = 0.0_r64
    real(r64) :: end_et_seconds = 0.0_r64
    real(r64) :: initial_et_seconds = 0.0_r64
    real(r64) :: interval_seconds = 0.0_r64
  end type pck_type2_segment_t

  type, public :: pck_rotation_result_t
    real(r64) :: inertial_to_body_fixed(3, 3) = 0.0_r64
    real(r64) :: right_ascension_rad = 0.0_r64
    real(r64) :: declination_rad = 0.0_r64
    real(r64) :: prime_meridian_rad = 0.0_r64
    type(operation_status_t) :: status
    logical :: has_value = .false.
  end type pck_rotation_result_t

  type, public :: binary_pck_type2_t
    private
    type(reference_data_manifest_t) :: manifest
    integer(int8), allocatable :: payload(:)
    type(pck_type2_segment_t), allocatable :: segments(:)
  contains
    procedure, public :: rotation_at => pck_rotation_at
    procedure, public :: segment_count => pck_segment_count
  end type binary_pck_type2_t

  type, public :: binary_pck_type2_result_t
    type(binary_pck_type2_t) :: value
    type(operation_status_t) :: status
    logical :: has_value = .false.
  end type binary_pck_type2_result_t

  public :: load_moon_pa_de440_pck

contains

  function load_moon_pa_de440_pck(manifest_path) result(result)
    character(len=*), intent(in) :: manifest_path
    type(binary_pck_type2_result_t) :: result
    type(reference_data_result_t) :: verified
    integer(i64) :: byte_count
    integer :: io_status
    integer :: unit

    if (len_trim(manifest_path) == 0) then
      call fail_load(result, status_invalid_argument, &
          "binary PCK manifest path is required")
      return
    end if
    verified = load_verified_reference_data(manifest_path, expected_format)
    if (.not. verified%has_value) then
      result%status = verified%status
      return
    end if
    if (.not. allocated(verified%value%manifest%sha256) .or. &
        verified%value%manifest%sha256 /= expected_sha256 .or. &
        verified%value%manifest%upstream_sha256 /= expected_sha256) then
      call fail_load(result, status_invalid_data, &
          "binary PCK manifest does not identify the pinned DE440 kernel")
      return
    end if
    result%value%manifest = verified%value%manifest
    inquire(file=verified%value%path, size=byte_count, iostat=io_status)
    if (io_status /= 0 .or. byte_count < 3_i64 * record_bytes .or. &
        byte_count > int(huge(0), i64)) then
      call fail_load(result, status_invalid_data, "binary PCK size is invalid")
      return
    end if
    allocate(result%value%payload(int(byte_count)), stat=io_status)
    if (io_status /= 0) then
      call fail_load(result, status_invalid_data, &
          "cannot allocate binary PCK payload")
      return
    end if
    unit = -1
    open(newunit=unit, file=verified%value%path, status="old", action="read", &
        access="stream", form="unformatted", iostat=io_status)
    if (io_status == 0) then
      read(unit, iostat=io_status) result%value%payload
      close(unit)
    end if
    if (io_status /= 0) then
      call fail_load(result, status_invalid_data, "cannot read binary PCK")
      return
    end if
    call parse_pck(result)
  end function load_moon_pa_de440_pck

  subroutine parse_pck(result)
    type(binary_pck_type2_result_t), intent(inout) :: result
    integer(i64) :: summary_record
    integer(i64) :: next_record
    integer(i64) :: summary_count
    integer(i64) :: summary_index
    integer(i64) :: summary_offset
    integer(i64) :: fward
    integer(i64) :: nd
    integer(i64) :: ni
    integer :: count
    logical :: valid

    valid = host_is_little_endian_ieee()
    if (.not. valid .or. bytes_text(result%value%payload, 1_i64, 8) /= daf_id .or. &
        bytes_text(result%value%payload, 89_i64, 8) /= daf_little_endian) then
      call fail_load(result, status_invalid_data, &
          "PCK is not a little-endian IEEE DAF/PCK file")
      return
    end if
    nd = read_i32_le(result%value%payload, 9_i64, valid)
    ni = read_i32_le(result%value%payload, 13_i64, valid)
    fward = read_i32_le(result%value%payload, 77_i64, valid)
    if (.not. valid .or. nd /= 2_i64 .or. ni /= 5_i64 .or. &
        .not. valid_record_number(fward, size(result%value%payload, kind=i64))) then
      call fail_load(result, status_invalid_data, &
          "PCK DAF header must have ND=2, NI=5 and a valid summary")
      return
    end if
    allocate(result%value%segments(maximum_segments))
    count = 0
    summary_record = fward
    do
      summary_count = integer_from_real(read_f64_le(result%value%payload, &
          record_offset(summary_record) + 16_i64, valid), valid)
      next_record = integer_from_real(read_f64_le(result%value%payload, &
          record_offset(summary_record), valid), valid)
      if (.not. valid .or. summary_count < 1_i64 .or. &
          summary_count > 25_i64) then
        call fail_load(result, status_invalid_data, &
            "PCK summary record is invalid")
        return
      end if
      do summary_index = 1_i64, summary_count
        count = count + 1
        if (count > maximum_segments) then
          call fail_load(result, status_invalid_data, "PCK has too many segments")
          return
        end if
        summary_offset = record_offset(summary_record) + 24_i64 + &
            (summary_index - 1_i64) * 40_i64
        call parse_segment(result%value%payload, summary_offset, &
            result%value%segments(count), valid)
        if (.not. valid) then
          call fail_load(result, status_invalid_data, &
              "PCK contains an invalid lunar Type-2 segment")
          return
        end if
      end do
      if (next_record == 0_i64) exit
      if (.not. valid_record_number(next_record, &
          size(result%value%payload, kind=i64))) then
        call fail_load(result, status_invalid_data, &
            "PCK summary chain is invalid")
        return
      end if
      summary_record = next_record
    end do
    result%value%segments = result%value%segments(:count)
    result%status%code = status_ok
    result%status%message = "ok"
    result%has_value = .true.
  end subroutine parse_pck

  subroutine parse_segment(payload, offset, segment, valid)
    integer(int8), intent(in) :: payload(:)
    integer(i64), intent(in) :: offset
    type(pck_type2_segment_t), intent(out) :: segment
    logical, intent(out) :: valid
    integer(i64) :: type_code
    integer(i64) :: expected_last

    segment%start_et_seconds = read_f64_le(payload, offset, valid)
    if (.not. valid) return
    segment%end_et_seconds = read_f64_le(payload, offset + 8_i64, valid)
    segment%frame_class_id = int(read_i32_le(payload, offset + 16_i64, valid), i32)
    segment%reference_frame_id = int(read_i32_le(payload, offset + 20_i64, valid), i32)
    type_code = read_i32_le(payload, offset + 24_i64, valid)
    segment%first_address = read_i32_le(payload, offset + 28_i64, valid)
    segment%last_address = read_i32_le(payload, offset + 32_i64, valid)
    if (.not. valid .or. segment%frame_class_id /= moon_pa_de440_frame_class_id .or. &
        segment%reference_frame_id /= j2000_frame_id .or. type_code /= 2_i64 .or. &
        segment%last_address <= segment%first_address) then
      valid = .false.
      return
    end if
    segment%initial_et_seconds = read_word(payload, segment%last_address - 3_i64, valid)
    segment%interval_seconds = read_word(payload, segment%last_address - 2_i64, valid)
    segment%record_size = integer_from_real( &
        read_word(payload, segment%last_address - 1_i64, valid), valid)
    segment%record_count = integer_from_real( &
        read_word(payload, segment%last_address, valid), valid)
    if (.not. valid .or. segment%interval_seconds <= 0.0_r64 .or. &
        segment%record_size < 5_i64 .or. mod(segment%record_size - 2_i64, 3_i64) /= 0_i64 .or. &
        segment%record_count < 1_i64) then
      valid = .false.
      return
    end if
    segment%degree = int((segment%record_size - 2_i64) / 3_i64 - 1_i64)
    expected_last = segment%first_address + &
        segment%record_count * segment%record_size + 4_i64 - 1_i64
    valid = expected_last == segment%last_address .and. segment%degree >= 0
  end subroutine parse_segment

  function pck_rotation_at(self, epoch_tdb) result(result)
    class(binary_pck_type2_t), intent(in) :: self
    type(epoch_t), intent(in) :: epoch_tdb
    type(pck_rotation_result_t) :: result
    real(r64) :: et_seconds
    integer :: index

    if (epoch_tdb%scale /= time_scale_tdb .or. &
        .not. allocated(self%segments) .or. .not. allocated(self%payload)) then
      call fail_rotation(result, status_invalid_argument, &
          "lunar PCK rotation requires an initialized provider and TDB epoch")
      return
    end if
    et_seconds = ((epoch_tdb%jd%part1 - j2000_jd) + epoch_tdb%jd%part2) * &
        seconds_per_day
    do index = size(self%segments), 1, -1
      if (et_seconds >= self%segments(index)%start_et_seconds .and. &
          et_seconds <= self%segments(index)%end_et_seconds) then
        call evaluate_segment(self%payload, self%segments(index), et_seconds, result)
        return
      end if
    end do
    call fail_rotation(result, status_outside_validity, &
        "TDB epoch is outside the lunar PCK coverage")
  end function pck_rotation_at

  subroutine evaluate_segment(payload, segment, et_seconds, result)
    integer(int8), intent(in) :: payload(:)
    type(pck_type2_segment_t), intent(in) :: segment
    real(r64), intent(in) :: et_seconds
    type(pck_rotation_result_t), intent(inout) :: result
    integer(i64) :: record_index
    integer(i64) :: address
    real(r64) :: midpoint
    real(r64) :: radius
    real(r64) :: tau
    real(r64) :: angles(3)
    real(r64) :: r1(3, 3)
    real(r64) :: r3a(3, 3)
    real(r64) :: r3w(3, 3)
    integer :: component
    logical :: valid

    record_index = int(floor((et_seconds - segment%initial_et_seconds) / &
        segment%interval_seconds), i64) + 1_i64
    if (et_seconds == segment%end_et_seconds) record_index = segment%record_count
    if (record_index < 1_i64 .or. record_index > segment%record_count) then
      call fail_rotation(result, status_invalid_data, &
          "lunar PCK record selection is invalid")
      return
    end if
    address = segment%first_address + &
        (record_index - 1_i64) * segment%record_size
    midpoint = read_word(payload, address, valid)
    radius = read_word(payload, address + 1_i64, valid)
    if (.not. valid .or. radius <= 0.0_r64) then
      call fail_rotation(result, status_invalid_data, &
          "lunar PCK record geometry is invalid")
      return
    end if
    tau = (et_seconds - midpoint) / radius
    if (.not. ieee_is_finite(tau) .or. &
        abs(tau) > 1.0_r64 + 32.0_r64 * epsilon(1.0_r64)) then
      call fail_rotation(result, status_invalid_data, &
          "lunar PCK record does not cover the epoch")
      return
    end if
    tau = max(-1.0_r64, min(1.0_r64, tau))
    do component = 1, 3
      call evaluate_chebyshev(payload, address + 2_i64 + &
          int(component - 1, i64) * int(segment%degree + 1, i64), &
          segment%degree, tau, angles(component), valid)
      if (.not. valid) then
        call fail_rotation(result, status_invalid_data, &
            "lunar PCK Chebyshev coefficients are invalid")
        return
      end if
    end do
    ! Binary PCK type-2 segments hold the 3-1-3 Euler angles (phi, theta, psi) of the
    ! inertial-to-body rotation R3(psi) R1(theta) R3(phi) (NAIF PCK Required Reading), not
    ! (RA, Dec, W). The pole is RA = phi - pi/2, Dec = pi/2 - theta. Until 2026-11-10 the angles
    ! were used as (RA, Dec, W), which put the lunar pole near RA -3 deg, Dec 23 deg.
    r3a = rotation_3(angles(1))
    r1 = rotation_1(angles(2))
    r3w = rotation_3(angles(3))
    result%inertial_to_body_fixed = matmul(r3w, matmul(r1, r3a))
    result%right_ascension_rad = angles(1) - 0.5_r64 * pi
    result%declination_rad = 0.5_r64 * pi - angles(2)
    result%prime_meridian_rad = angles(3)
    if (.not. rotation_is_orthonormal(result%inertial_to_body_fixed)) then
      call fail_rotation(result, status_invalid_data, &
          "lunar PCK rotation is not orthonormal")
      return
    end if
    result%status%code = status_ok
    result%status%message = "ok"
    result%has_value = .true.
  end subroutine evaluate_segment

  subroutine evaluate_chebyshev(payload, first_address, degree, tau, value, valid)
    integer(int8), intent(in) :: payload(:)
    integer(i64), intent(in) :: first_address
    integer, intent(in) :: degree
    real(r64), intent(in) :: tau
    real(r64), intent(out) :: value
    logical, intent(out) :: valid
    real(r64) :: t_previous
    real(r64) :: t_current
    real(r64) :: t_next
    real(r64) :: coefficient
    integer :: order

    value = read_word(payload, first_address, valid)
    if (.not. valid .or. degree == 0) return
    coefficient = read_word(payload, first_address + 1_i64, valid)
    if (.not. valid) return
    value = value + coefficient * tau
    t_previous = 1.0_r64
    t_current = tau
    do order = 2, degree
      coefficient = read_word(payload, first_address + int(order, i64), valid)
      if (.not. valid) return
      t_next = 2.0_r64 * tau * t_current - t_previous
      value = value + coefficient * t_next
      t_previous = t_current
      t_current = t_next
    end do
    valid = ieee_is_finite(value)
  end subroutine evaluate_chebyshev

  pure function rotation_1(angle) result(matrix)
    real(r64), intent(in) :: angle
    real(r64) :: matrix(3, 3)
    real(r64) :: c
    real(r64) :: s
    c = cos(angle)
    s = sin(angle)
    matrix = reshape([1.0_r64, 0.0_r64, 0.0_r64, &
        0.0_r64, c, -s, 0.0_r64, s, c], [3, 3])
  end function rotation_1

  pure function rotation_3(angle) result(matrix)
    real(r64), intent(in) :: angle
    real(r64) :: matrix(3, 3)
    real(r64) :: c
    real(r64) :: s
    c = cos(angle)
    s = sin(angle)
    matrix = reshape([c, -s, 0.0_r64, s, c, 0.0_r64, 0.0_r64, &
        0.0_r64, 1.0_r64], [3, 3])
  end function rotation_3

  pure logical function rotation_is_orthonormal(matrix)
    real(r64), intent(in) :: matrix(3, 3)
    real(r64) :: identity(3, 3)
    identity = 0.0_r64
    identity(1, 1) = 1.0_r64
    identity(2, 2) = 1.0_r64
    identity(3, 3) = 1.0_r64
    rotation_is_orthonormal = all(ieee_is_finite(matrix)) .and. &
        maxval(abs(matmul(matrix, transpose(matrix)) - identity)) < 5.0e-14_r64
  end function rotation_is_orthonormal

  pure integer function pck_segment_count(self)
    class(binary_pck_type2_t), intent(in) :: self
    pck_segment_count = 0
    if (allocated(self%segments)) pck_segment_count = size(self%segments)
  end function pck_segment_count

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

  real(r64) function read_word(payload, address, valid)
    integer(int8), intent(in) :: payload(:)
    integer(i64), intent(in) :: address
    logical, intent(out) :: valid
    read_word = read_f64_le(payload, &
        (address - 1_i64) * int(word_bytes, i64) + 1_i64, valid)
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

  function bytes_text(bytes, offset, count) result(text)
    integer(int8), intent(in) :: bytes(:)
    integer(i64), intent(in) :: offset
    integer, intent(in) :: count
    character(len=count) :: text
    integer :: index
    text = ""
    if (offset < 1_i64 .or. offset + count - 1_i64 > size(bytes, kind=i64)) return
    do index = 1, count
      text(index:index) = achar(iand(int(bytes(int(offset) + index - 1), i32), 255_i32))
    end do
  end function bytes_text

  subroutine fail_load(result, code, message)
    type(binary_pck_type2_result_t), intent(inout) :: result
    integer(i32), intent(in) :: code
    character(len=*), intent(in) :: message
    result%status%code = code
    result%status%message = message
    result%has_value = .false.
  end subroutine fail_load

  subroutine fail_rotation(result, code, message)
    type(pck_rotation_result_t), intent(inout) :: result
    integer(i32), intent(in) :: code
    character(len=*), intent(in) :: message
    result%status%code = code
    result%status%message = message
    result%has_value = .false.
  end subroutine fail_rotation

end module apsis_binary_pck_type2
