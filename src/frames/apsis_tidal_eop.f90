! Apsis derived work based on the IERS Conventions software routines
! RG_ZONT2, PMSDNUT2, and UTLIBR.  This is not software distributed by or
! endorsed by the IERS Conventions Center.  The original routine names have
! been changed, fixed-form DATA statements are represented by typed parameter
! arrays, array intrinsics replace scalar accumulation loops, and the lunar and
! solar fundamental arguments are evaluated by the bundled IAU SOFA Fortran
! routines.  RG_ZONT2 includes the published 2011-12-20 correction to the sine
! coefficient of the 365.26-day delta-LOD term.
! PMSDNUT2 and UTLIBR retain the single civil-date MJD argument of the official
! Fortran routines; Apsis supplies UTC MJD to that argument.  RG_ZONT2 uses TT.
module apsis_tidal_eop
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use apsis_kinds, only: r64
  use apsis_fundamental_astronomy, only: fa_fad03, fa_faf03, fa_fal03, &
                                              fa_falp03, fa_faom03
  implicit none
  private

  character(len=*), parameter, public :: iers_rg_zont2_source_sha256 = &
      "5AAB78A0BB47F3CCB363A707B9AA6DB8433AACD73038D5E15B631C592BCB9B0F"
  character(len=*), parameter, public :: iers_pmsdnut2_source_sha256 = &
      "0818B58BC2A420E1EB3F951D8A74646E5FE7B5371C9BEB5E89FA37C12DD0D965"
  character(len=*), parameter, public :: iers_utlibr_source_sha256 = &
      "F523335D552AC14B661121A081AD799382312D819853C674BC0102484B5E2406"
  character(len=*), parameter, public :: iers_fundarg_source_sha256 = &
      "18263CBB1289E222E6EE6E59D52BEB343EB77A63ED3212E4F05A4C85D475AE78"
  character(len=*), parameter, public :: iers_rg_zont2_source_uri = &
      "https://iers-conventions.obspm.fr/content/chapter8/software/RG_ZONT2.F"
  character(len=*), parameter, public :: iers_pmsdnut2_source_uri = &
      "https://iers-conventions.obspm.fr/content/chapter5/software/PMSDNUT2.F"
  character(len=*), parameter, public :: iers_utlibr_source_uri = &
      "https://iers-conventions.obspm.fr/content/chapter5/software/UTLIBR.F"

  real(r64), parameter :: pi = acos(-1.0_r64)
  real(r64), parameter :: two_pi = 2.0_r64 * pi
  real(r64), parameter :: seconds_per_day = 86400.0_r64
  real(r64), parameter :: mjd_j2000 = 51544.5_r64
  real(r64), parameter :: days_per_julian_century = 36525.0_r64
  real(r64), parameter :: microsecond_to_second = 1.0e-6_r64
  real(r64), parameter :: microarcsecond_to_radian = &
      pi / (180.0_r64 * 3600.0_r64 * 1.0e6_r64)

  integer, parameter :: zonal_term_count = 62
  integer, parameter :: zonal_multipliers(5, zonal_term_count) = reshape([ &
       1,  0,  2,  2,  2,   2,  0,  2,  0,  1, &
       2,  0,  2,  0,  2,   0,  0,  2,  2,  1, &
       0,  0,  2,  2,  2,   1,  0,  2,  0,  0, &
       1,  0,  2,  0,  1,   1,  0,  2,  0,  2, &
       3,  0,  0,  0,  0,  -1,  0,  2,  2,  1, &
      -1,  0,  2,  2,  2,   1,  0,  0,  2,  0, &
       2,  0,  2, -2,  2,   0,  1,  2,  0,  2, &
       0,  0,  2,  0,  0,   0,  0,  2,  0,  1, &
       0,  0,  2,  0,  2,   2,  0,  0,  0, -1, &
       2,  0,  0,  0,  0,   2,  0,  0,  0,  1, &
       0, -1,  2,  0,  2,   0,  0,  0,  2, -1, &
       0,  0,  0,  2,  0,   0,  0,  0,  2,  1, &
       0, -1,  0,  2,  0,   1,  0,  2, -2,  1, &
       1,  0,  2, -2,  2,   1,  1,  0,  0,  0, &
      -1,  0,  2,  0,  0,  -1,  0,  2,  0,  1, &
      -1,  0,  2,  0,  2,   1,  0,  0,  0, -1, &
       1,  0,  0,  0,  0,   1,  0,  0,  0,  1, &
       0,  0,  0,  1,  0,   1, -1,  0,  0,  0, &
      -1,  0,  0,  2, -1,  -1,  0,  0,  2,  0, &
      -1,  0,  0,  2,  1,   1,  0, -2,  2, -1, &
      -1, -1,  0,  2,  0,   0,  2,  2, -2,  2, &
       0,  1,  2, -2,  1,   0,  1,  2, -2,  2, &
       0,  0,  2, -2,  0,   0,  0,  2, -2,  1, &
       0,  0,  2, -2,  2,   0,  2,  0,  0,  0, &
       2,  0,  0, -2, -1,   2,  0,  0, -2,  0, &
       2,  0,  0, -2,  1,   0, -1,  2, -2,  1, &
       0,  1,  0,  0, -1,   0, -1,  2, -2,  2, &
       0,  1,  0,  0,  0,   0,  1,  0,  0,  1, &
       1,  0,  0, -1,  0,   2,  0, -2,  0,  0, &
      -2,  0,  2,  0,  1,  -1,  1,  0,  1,  0, &
       0,  0,  0,  0,  2,   0,  0,  0,  0,  1], &
      [5, zonal_term_count])

  real(r64), parameter :: zonal_coefficients(6, zonal_term_count) = &
      reshape([ &
      -0.0235_r64, 0.0000_r64,  0.2617_r64, 0.0000_r64, -0.2209_r64, 0.0000_r64, &
      -0.0404_r64, 0.0000_r64,  0.3706_r64, 0.0000_r64, -0.3128_r64, 0.0000_r64, &
      -0.0987_r64, 0.0000_r64,  0.9041_r64, 0.0000_r64, -0.7630_r64, 0.0000_r64, &
      -0.0508_r64, 0.0000_r64,  0.4499_r64, 0.0000_r64, -0.3797_r64, 0.0000_r64, &
      -0.1231_r64, 0.0000_r64,  1.0904_r64, 0.0000_r64, -0.9203_r64, 0.0000_r64, &
      -0.0385_r64, 0.0000_r64,  0.2659_r64, 0.0000_r64, -0.2244_r64, 0.0000_r64, &
      -0.4108_r64, 0.0000_r64,  2.8298_r64, 0.0000_r64, -2.3884_r64, 0.0000_r64, &
      -0.9926_r64, 0.0000_r64,  6.8291_r64, 0.0000_r64, -5.7637_r64, 0.0000_r64, &
      -0.0179_r64, 0.0000_r64,  0.1222_r64, 0.0000_r64, -0.1031_r64, 0.0000_r64, &
      -0.0818_r64, 0.0000_r64,  0.5384_r64, 0.0000_r64, -0.4544_r64, 0.0000_r64, &
      -0.1974_r64, 0.0000_r64,  1.2978_r64, 0.0000_r64, -1.0953_r64, 0.0000_r64, &
      -0.0761_r64, 0.0000_r64,  0.4976_r64, 0.0000_r64, -0.4200_r64, 0.0000_r64, &
       0.0216_r64, 0.0000_r64, -0.1060_r64, 0.0000_r64,  0.0895_r64, 0.0000_r64, &
       0.0254_r64, 0.0000_r64, -0.1211_r64, 0.0000_r64,  0.1022_r64, 0.0000_r64, &
      -0.2989_r64, 0.0000_r64,  1.3804_r64, 0.0000_r64, -1.1650_r64, 0.0000_r64, &
      -3.1873_r64, 0.2010_r64, 14.6890_r64, 0.9266_r64,-12.3974_r64,-0.7820_r64, &
      -7.8468_r64, 0.5320_r64, 36.0910_r64, 2.4469_r64,-30.4606_r64,-2.0652_r64, &
       0.0216_r64, 0.0000_r64, -0.0988_r64, 0.0000_r64,  0.0834_r64, 0.0000_r64, &
      -0.3384_r64, 0.0000_r64,  1.5433_r64, 0.0000_r64, -1.3025_r64, 0.0000_r64, &
       0.0179_r64, 0.0000_r64, -0.0813_r64, 0.0000_r64,  0.0686_r64, 0.0000_r64, &
      -0.0244_r64, 0.0000_r64,  0.1082_r64, 0.0000_r64, -0.0913_r64, 0.0000_r64, &
       0.0470_r64, 0.0000_r64, -0.2004_r64, 0.0000_r64,  0.1692_r64, 0.0000_r64, &
      -0.7341_r64, 0.0000_r64,  3.1240_r64, 0.0000_r64, -2.6367_r64, 0.0000_r64, &
      -0.0526_r64, 0.0000_r64,  0.2235_r64, 0.0000_r64, -0.1886_r64, 0.0000_r64, &
      -0.0508_r64, 0.0000_r64,  0.2073_r64, 0.0000_r64, -0.1749_r64, 0.0000_r64, &
       0.0498_r64, 0.0000_r64, -0.1312_r64, 0.0000_r64,  0.1107_r64, 0.0000_r64, &
       0.1006_r64, 0.0000_r64, -0.2640_r64, 0.0000_r64,  0.2228_r64, 0.0000_r64, &
       0.0395_r64, 0.0000_r64, -0.0968_r64, 0.0000_r64,  0.0817_r64, 0.0000_r64, &
       0.0470_r64, 0.0000_r64, -0.1099_r64, 0.0000_r64,  0.0927_r64, 0.0000_r64, &
       0.1767_r64, 0.0000_r64, -0.4115_r64, 0.0000_r64,  0.3473_r64, 0.0000_r64, &
       0.4352_r64, 0.0000_r64, -1.0093_r64, 0.0000_r64,  0.8519_r64, 0.0000_r64, &
       0.5339_r64, 0.0000_r64, -1.2224_r64, 0.0000_r64,  1.0317_r64, 0.0000_r64, &
      -8.4046_r64, 0.2500_r64, 19.1647_r64, 0.5701_r64,-16.1749_r64,-0.4811_r64, &
       0.5443_r64, 0.0000_r64, -1.2360_r64, 0.0000_r64,  1.0432_r64, 0.0000_r64, &
       0.0470_r64, 0.0000_r64, -0.1000_r64, 0.0000_r64,  0.0844_r64, 0.0000_r64, &
      -0.0555_r64, 0.0000_r64,  0.1169_r64, 0.0000_r64, -0.0987_r64, 0.0000_r64, &
       0.1175_r64, 0.0000_r64, -0.2332_r64, 0.0000_r64,  0.1968_r64, 0.0000_r64, &
      -1.8236_r64, 0.0000_r64,  3.6018_r64, 0.0000_r64, -3.0399_r64, 0.0000_r64, &
       0.1316_r64, 0.0000_r64, -0.2587_r64, 0.0000_r64,  0.2183_r64, 0.0000_r64, &
       0.0179_r64, 0.0000_r64, -0.0344_r64, 0.0000_r64,  0.0290_r64, 0.0000_r64, &
      -0.0855_r64, 0.0000_r64,  0.1542_r64, 0.0000_r64, -0.1302_r64, 0.0000_r64, &
      -0.0573_r64, 0.0000_r64,  0.0395_r64, 0.0000_r64, -0.0333_r64, 0.0000_r64, &
       0.0329_r64, 0.0000_r64, -0.0173_r64, 0.0000_r64,  0.0146_r64, 0.0000_r64, &
      -1.8847_r64, 0.0000_r64,  0.9726_r64, 0.0000_r64, -0.8209_r64, 0.0000_r64, &
       0.2510_r64, 0.0000_r64, -0.0910_r64, 0.0000_r64,  0.0768_r64, 0.0000_r64, &
       1.1703_r64, 0.0000_r64, -0.4135_r64, 0.0000_r64,  0.3490_r64, 0.0000_r64, &
     -49.7174_r64, 0.4330_r64, 17.1056_r64, 0.1490_r64,-14.4370_r64,-0.1257_r64, &
      -0.1936_r64, 0.0000_r64,  0.0666_r64, 0.0000_r64, -0.0562_r64, 0.0000_r64, &
       0.0489_r64, 0.0000_r64, -0.0154_r64, 0.0000_r64,  0.0130_r64, 0.0000_r64, &
      -0.5471_r64, 0.0000_r64,  0.1670_r64, 0.0000_r64, -0.1409_r64, 0.0000_r64, &
       0.0367_r64, 0.0000_r64, -0.0108_r64, 0.0000_r64,  0.0092_r64, 0.0000_r64, &
      -0.0451_r64, 0.0000_r64,  0.0082_r64, 0.0000_r64, -0.0069_r64, 0.0000_r64, &
       0.0921_r64, 0.0000_r64, -0.0167_r64, 0.0000_r64,  0.0141_r64, 0.0000_r64, &
       0.8281_r64, 0.0000_r64, -0.1425_r64, 0.0000_r64,  0.1202_r64, 0.0000_r64, &
     -15.8887_r64, 0.1530_r64,  2.7332_r64, 0.0263_r64, -2.3068_r64,-0.0222_r64, &
      -0.1382_r64, 0.0000_r64,  0.0225_r64, 0.0000_r64, -0.0190_r64, 0.0000_r64, &
       0.0348_r64, 0.0000_r64, -0.0053_r64, 0.0000_r64,  0.0045_r64, 0.0000_r64, &
      -0.1372_r64, 0.0000_r64, -0.0079_r64, 0.0000_r64,  0.0066_r64, 0.0000_r64, &
       0.4211_r64, 0.0000_r64, -0.0203_r64, 0.0000_r64,  0.0171_r64, 0.0000_r64, &
      -0.0404_r64, 0.0000_r64,  0.0008_r64, 0.0000_r64, -0.0007_r64, 0.0000_r64, &
       7.8998_r64, 0.0000_r64,  0.1460_r64, 0.0000_r64, -0.1232_r64, 0.0000_r64, &
   -1617.2681_r64, 0.0000_r64,-14.9471_r64, 0.0000_r64, 12.6153_r64, 0.0000_r64], &
      [6, zonal_term_count])

  integer, parameter :: polar_term_count = 10
  integer, parameter :: polar_multipliers(6, polar_term_count) = reshape([ &
      1, -1, 0, -2,  0, -1,  1, -1, 0, -2,  0, -2, &
      1,  1, 0, -2, -2, -2,  1,  0, 0, -2,  0, -1, &
      1,  0, 0, -2,  0, -2,  1, -1, 0,  0,  0,  0, &
      1,  0, 0, -2,  2, -2,  1,  0, 0,  0,  0,  0, &
      1,  0, 0,  0,  0, -1,  1,  1, 0,  0,  0,  0], &
      [6, polar_term_count])
  real(r64), parameter :: polar_coefficients(4, polar_term_count) = reshape([ &
      -0.4_r64,  0.3_r64, -0.3_r64, -0.4_r64, &
      -2.3_r64,  1.3_r64, -1.3_r64, -2.3_r64, &
      -0.4_r64,  0.3_r64, -0.3_r64, -0.4_r64, &
      -2.1_r64,  1.2_r64, -1.2_r64, -2.1_r64, &
     -11.4_r64,  6.5_r64, -6.5_r64,-11.4_r64, &
       0.8_r64, -0.5_r64,  0.5_r64,  0.8_r64, &
      -4.8_r64,  2.7_r64, -2.7_r64, -4.8_r64, &
      14.3_r64, -8.2_r64,  8.2_r64, 14.3_r64, &
       1.9_r64, -1.1_r64,  1.1_r64,  1.9_r64, &
       0.8_r64, -0.4_r64,  0.4_r64,  0.8_r64], &
      [4, polar_term_count])

  integer, parameter :: axial_term_count = 11
  integer, parameter :: axial_multipliers(6, axial_term_count) = reshape([ &
      2, -2,  0, -2,  0, -2,  2,  0,  0, -2, -2, -2, &
      2, -1,  0, -2,  0, -2,  2,  1,  0, -2, -2, -2, &
      2,  0,  0, -2,  0, -1,  2,  0,  0, -2,  0, -2, &
      2,  1,  0, -2,  0, -2,  2,  0, -1, -2,  2, -2, &
      2,  0,  0, -2,  2, -2,  2,  0,  0,  0,  0,  0, &
      2,  0,  0,  0,  0, -1], [6, axial_term_count])
  real(r64), parameter :: axial_coefficients(4, axial_term_count) = &
      reshape([ &
       0.05_r64, -0.03_r64, -0.3_r64,  -0.6_r64, &
       0.06_r64, -0.03_r64, -0.4_r64,  -0.7_r64, &
       0.35_r64, -0.20_r64, -2.4_r64,  -4.1_r64, &
       0.07_r64, -0.04_r64, -0.5_r64,  -0.8_r64, &
      -0.07_r64,  0.04_r64,  0.5_r64,   0.8_r64, &
       1.75_r64, -1.01_r64,-12.2_r64, -21.3_r64, &
      -0.05_r64,  0.03_r64,  0.3_r64,   0.6_r64, &
       0.04_r64, -0.03_r64, -0.3_r64,  -0.6_r64, &
       0.76_r64, -0.44_r64, -5.5_r64,  -9.6_r64, &
       0.21_r64, -0.12_r64, -1.5_r64,  -2.6_r64, &
       0.06_r64, -0.04_r64, -0.4_r64,  -0.8_r64], &
      [4, axial_term_count])

  type, public :: zonal_tide_result_t
    real(r64) :: dut1_seconds = 0.0_r64
    real(r64) :: lod_seconds = 0.0_r64
    real(r64) :: rotation_rate_rad_per_second = 0.0_r64
  end type zonal_tide_result_t

  public :: iers2010_axial_libration
  public :: iers2010_polar_motion_libration
  public :: iers2010_zonal_tide

contains

  function iers2010_zonal_tide(mjd_tt) result(correction)
    real(r64), intent(in) :: mjd_tt
    type(zonal_tide_result_t) :: correction
    real(r64) :: arguments(5)
    real(r64) :: angle(zonal_term_count)
    real(r64) :: sine(zonal_term_count)
    real(r64) :: cosine(zonal_term_count)
    real(r64) :: centuries

    if (.not. ieee_is_finite(mjd_tt)) return
    centuries = (mjd_tt - mjd_j2000) / days_per_julian_century
    call luni_solar_arguments(centuries, arguments)
    angle = modulo(matmul(transpose(zonal_multipliers), arguments), two_pi)
    sine = sin(angle)
    cosine = cos(angle)
    correction%dut1_seconds = &
        sum(zonal_coefficients(1, :) * sine + &
            zonal_coefficients(2, :) * cosine) * 1.0e-4_r64
    correction%lod_seconds = &
        sum(zonal_coefficients(3, :) * cosine + &
            zonal_coefficients(4, :) * sine) * 1.0e-5_r64
    correction%rotation_rate_rad_per_second = &
        sum(zonal_coefficients(5, :) * cosine + &
            zonal_coefficients(6, :) * sine) * 1.0e-14_r64
  end function iers2010_zonal_tide

  function iers2010_polar_motion_libration(mjd_utc) result(pm_radians)
    real(r64), intent(in) :: mjd_utc
    real(r64) :: pm_radians(2)

    pm_radians = polar_motion_microarcseconds(mjd_utc) * &
                 microarcsecond_to_radian
  end function iers2010_polar_motion_libration

  function iers2010_axial_libration(mjd_utc) result(ut1_lod_seconds)
    real(r64), intent(in) :: mjd_utc
    real(r64) :: ut1_lod_seconds(2)

    ut1_lod_seconds = axial_libration_microseconds(mjd_utc) * &
                      microsecond_to_second
  end function iers2010_axial_libration

  function polar_motion_microarcseconds(mjd_utc) result(pm)
    real(r64), intent(in) :: mjd_utc
    real(r64) :: pm(2)
    real(r64) :: arguments(6)
    real(r64) :: angle(polar_term_count)

    if (.not. ieee_is_finite(mjd_utc)) then
      pm = 0.0_r64
      return
    end if
    call earth_rotation_arguments(mjd_utc, arguments)
    angle = modulo(matmul(transpose(polar_multipliers), arguments), two_pi)
    pm(1) = sum(polar_coefficients(1, :) * sin(angle) + &
                polar_coefficients(2, :) * cos(angle))
    pm(2) = sum(polar_coefficients(3, :) * sin(angle) + &
                polar_coefficients(4, :) * cos(angle))
  end function polar_motion_microarcseconds

  function axial_libration_microseconds(mjd_utc) result(ut1_lod)
    real(r64), intent(in) :: mjd_utc
    real(r64) :: ut1_lod(2)
    real(r64) :: arguments(6)
    real(r64) :: angle(axial_term_count)

    if (.not. ieee_is_finite(mjd_utc)) then
      ut1_lod = 0.0_r64
      return
    end if
    call earth_rotation_arguments(mjd_utc, arguments)
    angle = modulo(matmul(transpose(axial_multipliers), arguments), two_pi)
    ut1_lod(1) = sum(axial_coefficients(1, :) * sin(angle) + &
                     axial_coefficients(2, :) * cos(angle))
    ut1_lod(2) = sum(axial_coefficients(3, :) * sin(angle) + &
                     axial_coefficients(4, :) * cos(angle))
  end function axial_libration_microseconds

  subroutine earth_rotation_arguments(mjd_utc, arguments)
    real(r64), intent(in) :: mjd_utc
    real(r64), intent(out) :: arguments(6)
    real(r64) :: centuries
    real(r64) :: gmst_seconds

    centuries = (mjd_utc - mjd_j2000) / days_per_julian_century
    gmst_seconds = modulo(67310.54841_r64 + centuries * &
        ((8640184.812866_r64 + 3155760000.0_r64) + &
         centuries * (0.093104_r64 - centuries * 0.0000062_r64)), &
        seconds_per_day)
    arguments(1) = modulo(gmst_seconds * two_pi / seconds_per_day + pi, &
                          two_pi)
    call luni_solar_arguments(centuries, arguments(2:6))
  end subroutine earth_rotation_arguments

  subroutine luni_solar_arguments(centuries, arguments)
    real(r64), intent(in) :: centuries
    real(r64), intent(out) :: arguments(5)

    arguments = [fa_fal03(centuries), fa_falp03(centuries), &
                 fa_faf03(centuries), fa_fad03(centuries), &
                 fa_faom03(centuries)]
  end subroutine luni_solar_arguments

end module apsis_tidal_eop

!+----------------------------------------------------------------------
!
!  Copyright (C) 2008
!  IERS Conventions Center
!
!  ==================================
!  IERS Conventions Software License
!  ==================================
!
!  NOTICE TO USER:
!
!  BY USING THIS SOFTWARE YOU ACCEPT THE FOLLOWING TERMS AND CONDITIONS
!  WHICH APPLY TO ITS USE.
!
!  1. The Software is provided by the IERS Conventions Center ("the
!     Center").
!
!  2. Permission is granted to anyone to use the Software for any
!     purpose, including commercial applications, free of charge,
!     subject to the conditions and restrictions listed below.
!
!  3. You (the user) may adapt the Software and its algorithms for your
!     own purposes and you may distribute the resulting "derived work"
!     to others, provided that the derived work complies with the
!     following requirements:
!
!     a) Your work shall be clearly identified so that it cannot be
!        mistaken for IERS Conventions software and that it has been
!        neither distributed by nor endorsed by the Center.
!
!     b) Your work (including source code) must contain descriptions of
!        how the derived work is based upon and/or differs from the
!        original Software.
!
!     c) The name(s) of all modified routine(s) that you distribute
!        shall be changed.
!
!     d) The origin of the IERS Conventions components of your derived
!        work must not be misrepresented; you must not claim that you
!        wrote the original Software.
!
!     e) The source code must be included for all routine(s) that you
!        distribute.  This notice must be reproduced intact in any
!        source distribution.
!
!  4. In any published work produced by the user and which includes
!     results achieved by using the Software, you shall acknowledge
!     that the Software was used in obtaining those results.
!
!  5. The Software is provided to the user "as is" and the Center makes
!     no warranty as to its use or performance.   The Center does not
!     and cannot warrant the performance or results which the user may
!     obtain by using the Software.  The Center makes no warranties,
!     express or implied, as to non-infringement of third party rights,
!     merchantability, or fitness for any particular purpose.  In no
!     event will the Center be liable to the user for any consequential,
!     incidental, or special damages, including any lost profits or lost
!     savings, even if a Center representative has been advised of such
!     damages, or for any claim by any third party.
!
!  Correspondence concerning IERS Conventions software should be
!  addressed as follows:
!
!                     Gerard Petit
!     Internet email: gpetit[at]bipm.org
!     Postal address: IERS Conventions Center
!                     Time, frequency and gravimetry section, BIPM
!                     Pavillon de Breteuil
!                     92312 Sevres  FRANCE
!
!     or
!
!                     Brian Luzum
!     Internet email: brian.luzum[at]usno.navy.mil
!     Postal address: IERS Conventions Center
!                     Earth Orientation Department
!                     3450 Massachusetts Ave, NW
!                     Washington, DC 20392
!
!
!-----------------------------------------------------------------------
