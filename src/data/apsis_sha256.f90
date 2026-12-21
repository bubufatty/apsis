module apsis_sha256
  use, intrinsic :: iso_fortran_env, only: int8
  use apsis_kinds, only: i32, i64
  use apsis_status, only: operation_status_t, status_invalid_argument, &
                              status_invalid_data, status_missing_data, status_ok
  implicit none
  private

  integer(i64), parameter :: mask32 = int(z'FFFFFFFF', i64)
  integer(i64), parameter :: modulus32 = 4294967296_i64
  integer(i32), parameter :: initial_hash(8) = [ &
      int(z'6A09E667', i32), int(z'BB67AE85', i32), &
      int(z'3C6EF372', i32), int(z'A54FF53A', i32), &
      int(z'510E527F', i32), int(z'9B05688C', i32), &
      int(z'1F83D9AB', i32), int(z'5BE0CD19', i32)]
  integer(i32), parameter :: round_constant(64) = [ &
      int(z'428A2F98', i32), int(z'71374491', i32), &
      int(z'B5C0FBCF', i32), int(z'E9B5DBA5', i32), &
      int(z'3956C25B', i32), int(z'59F111F1', i32), &
      int(z'923F82A4', i32), int(z'AB1C5ED5', i32), &
      int(z'D807AA98', i32), int(z'12835B01', i32), &
      int(z'243185BE', i32), int(z'550C7DC3', i32), &
      int(z'72BE5D74', i32), int(z'80DEB1FE', i32), &
      int(z'9BDC06A7', i32), int(z'C19BF174', i32), &
      int(z'E49B69C1', i32), int(z'EFBE4786', i32), &
      int(z'0FC19DC6', i32), int(z'240CA1CC', i32), &
      int(z'2DE92C6F', i32), int(z'4A7484AA', i32), &
      int(z'5CB0A9DC', i32), int(z'76F988DA', i32), &
      int(z'983E5152', i32), int(z'A831C66D', i32), &
      int(z'B00327C8', i32), int(z'BF597FC7', i32), &
      int(z'C6E00BF3', i32), int(z'D5A79147', i32), &
      int(z'06CA6351', i32), int(z'14292967', i32), &
      int(z'27B70A85', i32), int(z'2E1B2138', i32), &
      int(z'4D2C6DFC', i32), int(z'53380D13', i32), &
      int(z'650A7354', i32), int(z'766A0ABB', i32), &
      int(z'81C2C92E', i32), int(z'92722C85', i32), &
      int(z'A2BFE8A1', i32), int(z'A81A664B', i32), &
      int(z'C24B8B70', i32), int(z'C76C51A3', i32), &
      int(z'D192E819', i32), int(z'D6990624', i32), &
      int(z'F40E3585', i32), int(z'106AA070', i32), &
      int(z'19A4C116', i32), int(z'1E376C08', i32), &
      int(z'2748774C', i32), int(z'34B0BCB5', i32), &
      int(z'391C0CB3', i32), int(z'4ED8AA4A', i32), &
      int(z'5B9CCA4F', i32), int(z'682E6FF3', i32), &
      int(z'748F82EE', i32), int(z'78A5636F', i32), &
      int(z'84C87814', i32), int(z'8CC70208', i32), &
      int(z'90BEFFFA', i32), int(z'A4506CEB', i32), &
      int(z'BEF9A3F7', i32), int(z'C67178F2', i32)]

  type, public :: sha256_result_t
    type(operation_status_t) :: status
    character(len=64) :: digest = repeat('0', 64)
    logical :: has_value = .false.
  end type sha256_result_t

  type :: sha256_context_t
    integer(i32) :: hash(8) = initial_hash
    integer(i32) :: block(64) = 0_i32
    integer :: block_length = 0
    integer(i64) :: byte_count = 0_i64
  end type sha256_context_t

  public :: sha256_bytes, sha256_file

contains

  function sha256_file(filename) result(result)
    character(len=*), intent(in) :: filename
    type(sha256_result_t) :: result

    integer, parameter :: input_buffer_size = 8192
    integer(int8) :: input_buffer(input_buffer_size)
    type(sha256_context_t) :: context
    integer :: input_unit
    integer :: io_status
    integer :: close_status
    integer :: count
    integer(i64) :: file_size
    integer(i64) :: position
    logical :: exists

    if (len_trim(filename) == 0) then
      result%status%code = status_invalid_argument
      result%status%message = 'SHA-256 filename is empty'
      return
    end if

    inquire(file=filename, exist=exists, size=file_size, iostat=io_status)
    if (io_status /= 0 .or. .not. exists) then
      result%status%code = status_missing_data
      result%status%message = 'SHA-256 input file does not exist: ' // &
                              trim(filename)
      return
    end if

    open(newunit=input_unit, file=filename, access='stream', &
         form='unformatted', action='read', status='old', iostat=io_status)
    if (io_status /= 0) then
      result%status%code = status_missing_data
      result%status%message = 'SHA-256 input file cannot be opened: ' // &
                              trim(filename)
      return
    end if

    position = 1_i64
    do while (position <= file_size)
      count = int(min(int(input_buffer_size, i64), file_size - position + 1_i64))
      read(input_unit, pos=position, iostat=io_status) input_buffer(1:count)
      if (io_status /= 0) then
        close(input_unit)
        result%status%code = status_invalid_data
        result%status%message = 'SHA-256 input file could not be read: ' // &
                                trim(filename)
        return
      end if
      call update_bytes(context, input_buffer(1:count))
      position = position + int(count, i64)
    end do

    close(input_unit, iostat=close_status)
    if (close_status /= 0) then
      result%status%code = status_invalid_data
      result%status%message = 'SHA-256 input file could not be closed: ' // &
                              trim(filename)
      return
    end if

    result%digest = finish_digest(context)
    result%status%code = status_ok
    result%status%message = 'ok'
    result%has_value = .true.
  end function sha256_file

  function sha256_bytes(bytes) result(result)
    !! Hash an already captured immutable byte buffer.  Payload consumers use
    !! this boundary when the exact bytes being parsed must be the exact bytes
    !! authenticated by a manifest, without a verify-then-reopen gap.
    integer(int8), intent(in) :: bytes(:)
    type(sha256_result_t) :: result
    type(sha256_context_t) :: context

    call update_bytes(context, bytes)
    result%digest = finish_digest(context)
    result%status%code = status_ok
    result%status%message = 'ok'
    result%has_value = .true.
  end function sha256_bytes

  subroutine update_bytes(context, input)
    type(sha256_context_t), intent(inout) :: context
    integer(int8), intent(in) :: input(:)

    integer :: index

    do index = 1, size(input)
      context%block_length = context%block_length + 1
      context%block(context%block_length) = &
          iand(int(input(index), i32), int(z'FF', i32))
      if (context%block_length == 64) then
        call compress_block(context%hash, context%block)
        context%block_length = 0
      end if
    end do
    context%byte_count = context%byte_count + int(size(input), i64)
  end subroutine update_bytes

  function finish_digest(context) result(digest)
    type(sha256_context_t), intent(inout) :: context
    character(len=64) :: digest

    integer :: index
    integer(i64) :: bit_count

    bit_count = shiftl(context%byte_count, 3)
    context%block_length = context%block_length + 1
    context%block(context%block_length) = int(z'80', i32)

    if (context%block_length > 56) then
      context%block(context%block_length + 1:64) = 0_i32
      call compress_block(context%hash, context%block)
      context%block_length = 0
    end if

    context%block(context%block_length + 1:56) = 0_i32
    do index = 1, 8
      context%block(56 + index) = int( &
          iand(shiftr(bit_count, 8 * (8 - index)), int(z'FF', i64)), i32)
    end do
    call compress_block(context%hash, context%block)

    do index = 1, 8
      write(digest(8 * index - 7:8 * index), '(Z8.8)') context%hash(index)
    end do
  end function finish_digest

  subroutine compress_block(hash, block)
    integer(i32), intent(inout) :: hash(8)
    integer(i32), intent(in) :: block(64)

    integer(i32) :: schedule(64)
    integer(i32) :: a, b, c, d, e, f, g, h
    integer(i32) :: choice, majority
    integer(i32) :: sigma0, sigma1
    integer(i32) :: temporary1, temporary2
    integer :: index

    do index = 1, 16
      schedule(index) = ior( &
          ior(shiftl(block(4 * index - 3), 24), &
              shiftl(block(4 * index - 2), 16)), &
          ior(shiftl(block(4 * index - 1), 8), block(4 * index)))
    end do
    do index = 17, 64
      sigma0 = ieor(ieor(rotate_right(schedule(index - 15), 7), &
                         rotate_right(schedule(index - 15), 18)), &
                    shiftr(schedule(index - 15), 3))
      sigma1 = ieor(ieor(rotate_right(schedule(index - 2), 17), &
                         rotate_right(schedule(index - 2), 19)), &
                    shiftr(schedule(index - 2), 10))
      schedule(index) = add32_4(schedule(index - 16), sigma0, &
                                schedule(index - 7), sigma1)
    end do

    a = hash(1)
    b = hash(2)
    c = hash(3)
    d = hash(4)
    e = hash(5)
    f = hash(6)
    g = hash(7)
    h = hash(8)

    do index = 1, 64
      sigma1 = ieor(ieor(rotate_right(e, 6), rotate_right(e, 11)), &
                    rotate_right(e, 25))
      choice = ieor(iand(e, f), iand(not(e), g))
      temporary1 = add32_5(h, sigma1, choice, round_constant(index), &
                           schedule(index))
      sigma0 = ieor(ieor(rotate_right(a, 2), rotate_right(a, 13)), &
                    rotate_right(a, 22))
      majority = ieor(ieor(iand(a, b), iand(a, c)), iand(b, c))
      temporary2 = add32_2(sigma0, majority)

      h = g
      g = f
      f = e
      e = add32_2(d, temporary1)
      d = c
      c = b
      b = a
      a = add32_2(temporary1, temporary2)
    end do

    hash(1) = add32_2(hash(1), a)
    hash(2) = add32_2(hash(2), b)
    hash(3) = add32_2(hash(3), c)
    hash(4) = add32_2(hash(4), d)
    hash(5) = add32_2(hash(5), e)
    hash(6) = add32_2(hash(6), f)
    hash(7) = add32_2(hash(7), g)
    hash(8) = add32_2(hash(8), h)
  end subroutine compress_block

  pure integer(i32) function rotate_right(value, positions) result(rotated)
    integer(i32), intent(in) :: value
    integer, intent(in) :: positions

    rotated = ior(shiftr(value, positions), shiftl(value, 32 - positions))
  end function rotate_right

  pure integer(i64) function unsigned32(value) result(widened)
    integer(i32), intent(in) :: value

    widened = iand(int(value, i64), mask32)
  end function unsigned32

  pure integer(i32) function add32_2(a, b) result(sum)
    integer(i32), intent(in) :: a, b

    sum = narrow32(unsigned32(a) + unsigned32(b))
  end function add32_2

  pure integer(i32) function add32_4(a, b, c, d) result(sum)
    integer(i32), intent(in) :: a, b, c, d

    sum = narrow32(unsigned32(a) + unsigned32(b) + unsigned32(c) + &
                   unsigned32(d))
  end function add32_4

  pure integer(i32) function add32_5(a, b, c, d, e) result(sum)
    integer(i32), intent(in) :: a, b, c, d, e

    sum = narrow32(unsigned32(a) + unsigned32(b) + unsigned32(c) + &
                   unsigned32(d) + unsigned32(e))
  end function add32_5

  pure integer(i32) function narrow32(value) result(narrowed)
    integer(i64), intent(in) :: value

    integer(i64) :: reduced

    reduced = iand(value, mask32)
    if (reduced > int(huge(0_i32), i64)) reduced = reduced - modulus32
    narrowed = int(reduced, i32)
  end function narrow32

end module apsis_sha256
