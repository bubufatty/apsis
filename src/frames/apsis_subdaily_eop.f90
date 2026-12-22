module apsis_subdaily_eop
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use apsis_kinds, only: r64
  use apsis_status, only: operation_status_t, status_invalid_argument, &
                              status_ok
  implicit none
  private

  integer, parameter :: constituent_count = 71
  real(r64), parameter :: seconds_per_day = 86400.0_r64
  real(r64), parameter :: microarcsecond_to_radian = &
      acos(-1.0_r64) / (180.0_r64 * 3600.0_r64 * 1.0e6_r64)
  real(r64), parameter :: microsecond_to_second = 1.0e-6_r64
  real(r64), parameter :: two_pi = 2.0_r64 * acos(-1.0_r64)
  real(r64), parameter :: mjd_1960 = 37076.5_r64
  real(r64), parameter :: sample_offset_days = 2.0_r64

  character(len=*), parameter, public :: &
      iers_ortho_eop_source_sha256 = &
      "DFD1524B583F2A0F11BAF2F03282D0F5BA5731026AC1FDAFF4AA6E9460995022"
  character(len=*), parameter, public :: iers_ortho_eop_source_uri = &
      "https://iers-conventions.obspm.fr/content/chapter8/software/ORTHO_EOP.F"
  character(len=*), parameter, public :: &
      iers_cnmtx_source_sha256 = &
      "8A29C599275110990E6CE93254995D498EDBCCC523EDB2DE508455736F45FC93"
  character(len=*), parameter, public :: iers_cnmtx_source_uri = &
      "https://iers-conventions.obspm.fr/content/chapter8/software/CNMTX.F"

  real(r64), parameter :: orthotide_weights(12, 3) = reshape([ &
      -6.77832_r64, -14.86323_r64, 0.47884_r64, -1.45303_r64, &
       0.16406_r64,   0.42030_r64, 0.09398_r64, 25.73054_r64, &
      -4.77974_r64,   0.28080_r64, 1.94539_r64, -0.73089_r64, &
      14.86283_r64,  -6.77846_r64, 1.45234_r64,  0.47888_r64, &
      -0.42056_r64,   0.16469_r64, 15.30276_r64, -4.30615_r64, &
       0.07564_r64,   2.28321_r64, -0.45717_r64, -1.62010_r64, &
      -1.76335_r64,   1.03364_r64, -0.27553_r64, 0.34569_r64, &
      -0.12343_r64,  -0.10146_r64, -0.47119_r64, 1.28997_r64, &
      -0.19336_r64,   0.02724_r64, 0.08955_r64, 0.04726_r64], [12, 3])

  real(r64), parameter :: orthogonalization_weights(6, 2) = reshape([ &
      0.0298_r64, 0.1408_r64, 0.0805_r64, 0.6002_r64, 0.3025_r64, &
      0.1517_r64, 0.0200_r64, 0.0905_r64, 0.0638_r64, 0.3476_r64, &
      0.1645_r64, 0.0923_r64], [6, 2])

  real(r64), parameter :: amplitude(constituent_count) = [ &
      -1.94_r64, -1.25_r64, -6.64_r64, -1.51_r64, -8.02_r64, &
      -9.47_r64, -50.20_r64, -1.80_r64, -9.54_r64, 1.52_r64, &
      -49.45_r64, -262.21_r64, 1.70_r64, 3.43_r64, 1.94_r64, &
      1.37_r64, 7.41_r64, 20.62_r64, 4.14_r64, 3.94_r64, &
      -7.14_r64, 1.37_r64, -122.03_r64, 1.02_r64, 2.89_r64, &
      -7.30_r64, 368.78_r64, 50.01_r64, -1.08_r64, 2.93_r64, &
      5.25_r64, 3.95_r64, 20.62_r64, 4.09_r64, 3.42_r64, &
      1.69_r64, 11.29_r64, 7.23_r64, 1.51_r64, 2.16_r64, &
      1.38_r64, 1.80_r64, 4.67_r64, 16.01_r64, 19.32_r64, &
      1.30_r64, -1.02_r64, -4.51_r64, 120.99_r64, 1.13_r64, &
      22.98_r64, 1.06_r64, -1.90_r64, -2.18_r64, -23.58_r64, &
      631.92_r64, 1.92_r64, -4.66_r64, -17.86_r64, 4.47_r64, &
      1.97_r64, 17.20_r64, 294.00_r64, -2.46_r64, -1.02_r64, &
      79.96_r64, 23.83_r64, 2.59_r64, 4.47_r64, 1.95_r64, 1.17_r64]

  real(r64), parameter :: phase(constituent_count) = [ &
      9.0899831_r64, 8.8234208_r64, 12.1189598_r64, 1.4425700_r64, &
      4.7381090_r64, 4.4715466_r64, 7.7670857_r64, -2.9093042_r64, &
      0.3862349_r64, -3.1758666_r64, 0.1196725_r64, 3.4152116_r64, &
      12.8946194_r64, 5.5137686_r64, 6.4441883_r64, -4.2322016_r64, &
      -0.9366625_r64, 8.5427453_r64, 11.8382843_r64, 1.1618945_r64, &
      5.9693878_r64, -1.2032249_r64, 2.0923141_r64, -1.7847596_r64, &
      8.0679449_r64, 0.8953321_r64, 4.1908712_r64, 7.4864102_r64, &
      10.7819493_r64, 0.3137975_r64, 6.2894282_r64, 7.2198478_r64, &
      -0.1610030_r64, 3.1345361_r64, 2.8679737_r64, -4.5128771_r64, &
      4.9665307_r64, 8.2620698_r64, 11.5576089_r64, 0.6146566_r64, &
      3.9101957_r64, 20.6617051_r64, 13.2808543_r64, 16.3098310_r64, &
      8.9289802_r64, 5.0519065_r64, 15.8350306_r64, 8.6624178_r64, &
      11.9579569_r64, 8.0808832_r64, 4.5771061_r64, 0.7000324_r64, &
      14.9869335_r64, 11.4831564_r64, 4.3105437_r64, 7.6060827_r64, &
      3.7290090_r64, 10.6350594_r64, 3.2542086_r64, 12.7336164_r64, &
      16.0291555_r64, 10.1602590_r64, 6.2831853_r64, 2.4061116_r64, &
      5.0862033_r64, 8.3817423_r64, 11.6772814_r64, 14.9728205_r64, &
      4.0298682_r64, 7.3254073_r64, 9.1574019_r64]

  real(r64), parameter :: frequency_rad_per_day(constituent_count) = [ &
      5.18688050_r64, 5.38346657_r64, 5.38439079_r64, 5.41398343_r64, &
      5.41490765_r64, 5.61149372_r64, 5.61241794_r64, 5.64201057_r64, &
      5.64293479_r64, 5.83859664_r64, 5.83952086_r64, 5.84044508_r64, &
      5.84433381_r64, 5.87485066_r64, 6.03795537_r64, 6.06754801_r64, &
      6.06847223_r64, 6.07236095_r64, 6.07328517_r64, 6.10287781_r64, &
      6.24878055_r64, 6.26505830_r64, 6.26598252_r64, 6.28318449_r64, &
      6.28318613_r64, 6.29946388_r64, 6.30038810_r64, 6.30131232_r64, &
      6.30223654_r64, 6.31759007_r64, 6.33479368_r64, 6.49789839_r64, &
      6.52841524_r64, 6.52933946_r64, 6.72592553_r64, 6.75644239_r64, &
      6.76033111_r64, 6.76125533_r64, 6.76217955_r64, 6.98835826_r64, &
      6.98928248_r64, 11.45675174_r64, 11.48726860_r64, &
      11.68477889_r64, 11.71529575_r64, 11.73249771_r64, &
      11.89560406_r64, 11.91188181_r64, 11.91280603_r64, &
      11.93000800_r64, 11.94332289_r64, 11.96052486_r64, &
      12.11031632_r64, 12.12363121_r64, 12.13990896_r64, &
      12.14083318_r64, 12.15803515_r64, 12.33834347_r64, &
      12.36886033_r64, 12.37274905_r64, 12.37367327_r64, &
      12.54916865_r64, 12.56637061_r64, 12.58357258_r64, &
      12.59985198_r64, 12.60077620_r64, 12.60170041_r64, &
      12.60262463_r64, 12.82880334_r64, 12.82972756_r64, &
      13.06071921_r64]

  type, public :: subdaily_eop_correction_t
    real(r64) :: xp_radians = 0.0_r64
    real(r64) :: yp_radians = 0.0_r64
    real(r64) :: dut1_seconds = 0.0_r64
    real(r64) :: lod_seconds = 0.0_r64
    real(r64) :: xp_rate_rad_per_second = 0.0_r64
    real(r64) :: yp_rate_rad_per_second = 0.0_r64
    real(r64) :: dut1_rate_seconds_per_second = 0.0_r64
  end type subdaily_eop_correction_t

  type, public :: subdaily_eop_result_t
    type(subdaily_eop_correction_t) :: value
    type(operation_status_t) :: status
    logical :: has_value = .false.
  end type subdaily_eop_result_t

  public :: iers2010_ocean_tide_eop

contains

  function iers2010_ocean_tide_eop(mjd) result(result)
    real(r64), intent(in) :: mjd
    type(subdaily_eop_result_t) :: result
    real(r64) :: eop_micro(3)
    real(r64) :: eop_rate_micro_per_day(3)
    real(r64) :: h(12)
    real(r64) :: h_rate(12)

    if (.not. ieee_is_finite(mjd)) then
      result%status%code = status_invalid_argument
      result%status%message = "subdaily EOP epoch must be a finite MJD"
      return
    end if

    call apsis_ortho_basis_with_rate(mjd, h, h_rate)
    eop_micro = matmul(transpose(orthotide_weights), h)
    eop_rate_micro_per_day = matmul(transpose(orthotide_weights), h_rate)

    result%value%xp_radians = eop_micro(1) * microarcsecond_to_radian
    result%value%yp_radians = eop_micro(2) * microarcsecond_to_radian
    result%value%dut1_seconds = eop_micro(3) * microsecond_to_second
    result%value%xp_rate_rad_per_second = &
        eop_rate_micro_per_day(1) * microarcsecond_to_radian / seconds_per_day
    result%value%yp_rate_rad_per_second = &
        eop_rate_micro_per_day(2) * microarcsecond_to_radian / seconds_per_day
    result%value%dut1_rate_seconds_per_second = &
        eop_rate_micro_per_day(3) * microsecond_to_second / seconds_per_day
    result%value%lod_seconds = &
        -eop_rate_micro_per_day(3) * microsecond_to_second
    result%status%code = status_ok
    result%status%message = "ok"
    result%has_value = .true.
  end function iers2010_ocean_tide_eop

  pure subroutine apsis_ortho_basis_with_rate(mjd, h, h_rate)
    real(r64), intent(in) :: mjd
    real(r64), intent(out) :: h(12)
    real(r64), intent(out) :: h_rate(12)
    real(r64) :: a(2, -1:1)
    real(r64) :: b(2, -1:1)
    real(r64) :: a_rate(2, -1:1)
    real(r64) :: b_rate(2, -1:1)
    real(r64) :: angle(41)
    real(r64) :: pinm
    real(r64) :: dt60
    integer :: first
    integer :: last
    integer :: m
    integer :: k
    integer :: target

    do m = 1, 2
      if (m == 1) then
        first = 1
        last = 41
        pinm = 0.25_r64 * two_pi
      else
        first = 42
        last = constituent_count
        pinm = 0.0_r64
      end if
      do k = -1, 1
        dt60 = (mjd - real(k, r64) * sample_offset_days) - mjd_1960
        angle(:last - first + 1) = &
            modulo(phase(first:last) - pinm, two_pi) + &
            modulo(frequency_rad_per_day(first:last) * dt60, two_pi)
        a(m, k) = sum(amplitude(first:last) * &
                      cos(angle(:last - first + 1)))
        b(m, k) = -sum(amplitude(first:last) * &
                       sin(angle(:last - first + 1)))
        a_rate(m, k) = -sum(amplitude(first:last) * &
            frequency_rad_per_day(first:last) * &
            sin(angle(:last - first + 1)))
        b_rate(m, k) = -sum(amplitude(first:last) * &
            frequency_rad_per_day(first:last) * &
            cos(angle(:last - first + 1)))
      end do
    end do

    call orthogonalize(a, b)
    call orthogonalize(a_rate, b_rate)
    target = 1
    do m = 1, 2
      do k = -1, 1
        h(target) = a(m, k)
        h(target + 1) = b(m, k)
        h_rate(target) = a_rate(m, k)
        h_rate(target + 1) = b_rate(m, k)
        target = target + 2
      end do
    end do
  end subroutine apsis_ortho_basis_with_rate

  pure subroutine orthogonalize(a, b)
    real(r64), intent(inout) :: a(2, -1:1)
    real(r64), intent(inout) :: b(2, -1:1)
    real(r64) :: p(0:2)
    real(r64) :: q(0:2)
    real(r64) :: a_plus
    real(r64) :: a_minus
    real(r64) :: b_plus
    real(r64) :: b_minus
    integer :: m

    do m = 1, 2
      a_plus = a(m, 1) + a(m, -1)
      a_minus = a(m, 1) - a(m, -1)
      b_plus = b(m, 1) + b(m, -1)
      b_minus = b(m, 1) - b(m, -1)
      p(0) = orthogonalization_weights(1, m) * a(m, 0)
      p(1) = orthogonalization_weights(2, m) * a(m, 0) - &
             orthogonalization_weights(3, m) * a_plus
      p(2) = orthogonalization_weights(4, m) * a(m, 0) - &
             orthogonalization_weights(5, m) * a_plus + &
             orthogonalization_weights(6, m) * b_minus
      q(0) = orthogonalization_weights(1, m) * b(m, 0)
      q(1) = orthogonalization_weights(2, m) * b(m, 0) - &
             orthogonalization_weights(3, m) * b_plus
      q(2) = orthogonalization_weights(4, m) * b(m, 0) - &
             orthogonalization_weights(5, m) * b_plus - &
             orthogonalization_weights(6, m) * a_minus
      a(m, :) = p
      b(m, :) = q
    end do
  end subroutine orthogonalize

! This module is a derived work based on the IERS Conventions (2010)
! ORTHO_EOP.F and CNMTX.F routines.  It differs by using a renamed modern
! Fortran module, kind-safe generic intrinsics, array reductions, explicit SI
! output units, status-bearing results, and analytic first derivatives.
!
! Copyright (C) 2008
! IERS Conventions Center
!
! ==================================
! IERS Conventions Software License
! ==================================
!
! NOTICE TO USER:
!
! BY USING THIS SOFTWARE YOU ACCEPT THE FOLLOWING TERMS AND CONDITIONS
! WHICH APPLY TO ITS USE.
!
! 1. The Software is provided by the IERS Conventions Center ("the
!    Center").
!
! 2. Permission is granted to anyone to use the Software for any
!    purpose, including commercial applications, free of charge,
!    subject to the conditions and restrictions listed below.
!
! 3. You (the user) may adapt the Software and its algorithms for your
!    own purposes and you may distribute the resulting "derived work"
!    to others,provided that the derived work complies with the
!    following requirements:
!
!    a) Your work shall be clearly identified so that it cannot be
!       mistaken for IERS Conventions software and that it has been
!       neither distributed by nor endorsed by the Center.
!
!    b) Your work (including source code) must contain descriptions of
!       how the derived work is based upon and/or differs from the
!       original Software.
!
!    c) The name(s) of all modified routine(s) that you distribute
!       shall be changed.
!
!    d) The origin of the IERS Conventions components of your derived
!       work must not be misrepresented; you must not claim that you
!       wrote the original Software.
!
!    e) The source code must be included for all routine(s) that you
!       distribute.  This notice must be reproduced intact in any
!       source distribution.
!
! 4. In any published work produced by the user and which includes
!    results achieved by using the Software, you shall acknowledge
!    that the Software was used in obtaining those results.
!
! 5. The Software is provided to the user "as is" and the Center makes
!    no warranty as to its use or performance.   The Center does not
!    and cannot warrant the performance or results which the user may
!    obtain by using the Software.  The Center makes no warranties,
!    express or implied, as to non-infringement of third party rights,
!    merchantability, or fitness for any particular purpose.  In no
!    event will the Center be liable to the user for any consequential,
!    incidental, or special damages, including any lost profits or lost
!    savings, even if a Center representative has been advised of such
!    damages, or for any claim by any third party.
!
! Correspondence concerning IERS Conventions software should be
! addressed as follows:
!
!                    Gerard Petit
!    Internet email: gpetit[at]bipm.org
!    Postal address: IERS Conventions Center
!                    Time, frequency and gravimetry section, BIPM
!                    Pavillon de Breteuil
!                    92312 Sevres  FRANCE
!
!    or
!
!                    Brian Luzum
!    Internet email: brian.luzum[at]usno.navy.mil
!    Postal address: IERS Conventions Center
!                    Earth Orientation Department
!                    3450 Massachusetts Ave, NW
!                    Washington, DC 20392

end module apsis_subdaily_eop
