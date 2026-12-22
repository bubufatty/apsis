! This Apsis adapter uses routines supplied by the IAU SOFA Board under
! the SOFA Software License.  It is not software provided by or endorsed by
! the IAU SOFA Board.  It differs from the official software by adding modern
! Fortran explicit interfaces and Apsis-specific fa_* wrappers; it neither
! copies nor modifies the astronomical algorithms in the official routines.
module apsis_fundamental_astronomy
  use apsis_kinds, only: r64
  implicit none
  private

  public :: fa_c2t06a
  public :: fa_c2ixys
  public :: fa_c2tcio
  public :: fa_cal2jd
  public :: fa_dat
  public :: fa_d2dtf
  public :: fa_dtdb
  public :: fa_dtf2d
  public :: fa_era00
  public :: fa_gmst06
  public :: fa_gst06a
  public :: fa_fad03
  public :: fa_faf03
  public :: fa_fal03
  public :: fa_falp03
  public :: fa_faom03
  public :: fa_gc2gd
  public :: fa_gc2gde
  public :: fa_gd2gc
  public :: fa_gd2gce
  public :: fa_jd2cal
  public :: fa_nut80
  public :: fa_pom00
  public :: fa_s06
  public :: fa_sp00
  public :: fa_taitt
  public :: fa_taiutc
  public :: fa_tcbtdb
  public :: fa_tcgtt
  public :: fa_tdbtcb
  public :: fa_tdbtt
  public :: fa_tttai
  public :: fa_tttcg
  public :: fa_tttdb
  public :: fa_utctai
  public :: fa_utcut1
  public :: fa_xys06a

  interface
    subroutine iau_CAL2JD(iy, im, id, djm0, djm, status)
      import :: r64
      integer, intent(in) :: iy
      integer, intent(in) :: im
      integer, intent(in) :: id
      real(r64), intent(out) :: djm0
      real(r64), intent(out) :: djm
      integer, intent(out) :: status
    end subroutine iau_CAL2JD

    subroutine iau_C2IXYS(x, y, s, rc2i)
      import :: r64
      real(r64), intent(in) :: x
      real(r64), intent(in) :: y
      real(r64), intent(in) :: s
      real(r64), intent(out) :: rc2i(3, 3)
    end subroutine iau_C2IXYS

    subroutine iau_C2T06A(tta, ttb, uta, utb, xp, yp, rc2t)
      import :: r64
      real(r64), intent(in) :: tta
      real(r64), intent(in) :: ttb
      real(r64), intent(in) :: uta
      real(r64), intent(in) :: utb
      real(r64), intent(in) :: xp
      real(r64), intent(in) :: yp
      real(r64), intent(out) :: rc2t(3, 3)
    end subroutine iau_C2T06A

    subroutine iau_C2TCIO(rc2i, era, rpom, rc2t)
      import :: r64
      real(r64), intent(in) :: rc2i(3, 3)
      real(r64), intent(in) :: era
      real(r64), intent(in) :: rpom(3, 3)
      real(r64), intent(out) :: rc2t(3, 3)
    end subroutine iau_C2TCIO

    subroutine iau_D2DTF(scale, ndp, d1, d2, iy, im, id, ihmsf, status)
      import :: r64
      character(len=*), intent(in) :: scale
      integer, intent(in) :: ndp
      real(r64), intent(in) :: d1
      real(r64), intent(in) :: d2
      integer, intent(out) :: iy
      integer, intent(out) :: im
      integer, intent(out) :: id
      integer, intent(out) :: ihmsf(4)
      integer, intent(out) :: status
    end subroutine iau_D2DTF

    subroutine iau_DAT(iy, im, id, fd, delta_at, status)
      import :: r64
      integer, intent(in) :: iy
      integer, intent(in) :: im
      integer, intent(in) :: id
      real(r64), intent(in) :: fd
      real(r64), intent(out) :: delta_at
      integer, intent(out) :: status
    end subroutine iau_DAT

    subroutine iau_DTF2D(scale, iy, im, id, ihr, imn, sec, d1, d2, &
                         status)
      import :: r64
      character(len=*), intent(in) :: scale
      integer, intent(in) :: iy
      integer, intent(in) :: im
      integer, intent(in) :: id
      integer, intent(in) :: ihr
      integer, intent(in) :: imn
      real(r64), intent(in) :: sec
      real(r64), intent(out) :: d1
      real(r64), intent(out) :: d2
      integer, intent(out) :: status
    end subroutine iau_DTF2D

    real(r64) function iau_DTDB(date1, date2, ut, elong, u, v)
      import :: r64
      real(r64), intent(in) :: date1
      real(r64), intent(in) :: date2
      real(r64), intent(in) :: ut
      real(r64), intent(in) :: elong
      real(r64), intent(in) :: u
      real(r64), intent(in) :: v
    end function iau_DTDB

    real(r64) function iau_ERA00(dj1, dj2)
      import :: r64
      real(r64), intent(in) :: dj1
      real(r64), intent(in) :: dj2
    end function iau_ERA00

    real(r64) function iau_GMST06(uta, utb, tta, ttb)
      import :: r64
      real(r64), intent(in) :: uta
      real(r64), intent(in) :: utb
      real(r64), intent(in) :: tta
      real(r64), intent(in) :: ttb
    end function iau_GMST06

    real(r64) function iau_GST06A(uta, utb, tta, ttb)
      import :: r64
      real(r64), intent(in) :: uta
      real(r64), intent(in) :: utb
      real(r64), intent(in) :: tta
      real(r64), intent(in) :: ttb
    end function iau_GST06A

    real(r64) function iau_FAD03(t)
      import :: r64
      real(r64), intent(in) :: t
    end function iau_FAD03

    real(r64) function iau_FAF03(t)
      import :: r64
      real(r64), intent(in) :: t
    end function iau_FAF03

    real(r64) function iau_FAL03(t)
      import :: r64
      real(r64), intent(in) :: t
    end function iau_FAL03

    real(r64) function iau_FALP03(t)
      import :: r64
      real(r64), intent(in) :: t
    end function iau_FALP03

    real(r64) function iau_FAOM03(t)
      import :: r64
      real(r64), intent(in) :: t
    end function iau_FAOM03

    subroutine iau_GC2GD(n, xyz, elong, phi, height, status)
      import :: r64
      integer, intent(in) :: n
      real(r64), intent(in) :: xyz(3)
      real(r64), intent(out) :: elong
      real(r64), intent(out) :: phi
      real(r64), intent(out) :: height
      integer, intent(out) :: status
    end subroutine iau_GC2GD

    subroutine iau_GC2GDE(a, f, xyz, elong, phi, height, status)
      import :: r64
      real(r64), intent(in) :: a
      real(r64), intent(in) :: f
      real(r64), intent(in) :: xyz(3)
      real(r64), intent(out) :: elong
      real(r64), intent(out) :: phi
      real(r64), intent(out) :: height
      integer, intent(out) :: status
    end subroutine iau_GC2GDE

    subroutine iau_GD2GC(n, elong, phi, height, xyz, status)
      import :: r64
      integer, intent(in) :: n
      real(r64), intent(in) :: elong
      real(r64), intent(in) :: phi
      real(r64), intent(in) :: height
      real(r64), intent(out) :: xyz(3)
      integer, intent(out) :: status
    end subroutine iau_GD2GC

    subroutine iau_GD2GCE(a, f, elong, phi, height, xyz, status)
      import :: r64
      real(r64), intent(in) :: a
      real(r64), intent(in) :: f
      real(r64), intent(in) :: elong
      real(r64), intent(in) :: phi
      real(r64), intent(in) :: height
      real(r64), intent(out) :: xyz(3)
      integer, intent(out) :: status
    end subroutine iau_GD2GCE

    subroutine iau_JD2CAL(dj1, dj2, iy, im, id, fd, status)
      import :: r64
      real(r64), intent(in) :: dj1
      real(r64), intent(in) :: dj2
      integer, intent(out) :: iy
      integer, intent(out) :: im
      integer, intent(out) :: id
      real(r64), intent(out) :: fd
      integer, intent(out) :: status
    end subroutine iau_JD2CAL

    subroutine iau_POM00(xp, yp, sp, rpom)
      import :: r64
      real(r64), intent(in) :: xp
      real(r64), intent(in) :: yp
      real(r64), intent(in) :: sp
      real(r64), intent(out) :: rpom(3, 3)
    end subroutine iau_POM00

    real(r64) function iau_S06(date1, date2, x, y)
      import :: r64
      real(r64), intent(in) :: date1
      real(r64), intent(in) :: date2
      real(r64), intent(in) :: x
      real(r64), intent(in) :: y
    end function iau_S06

    real(r64) function iau_SP00(date1, date2)
      import :: r64
      real(r64), intent(in) :: date1
      real(r64), intent(in) :: date2
    end function iau_SP00

    subroutine iau_TAITT(tai1, tai2, tt1, tt2, status)
      import :: r64
      real(r64), intent(in) :: tai1
      real(r64), intent(in) :: tai2
      real(r64), intent(out) :: tt1
      real(r64), intent(out) :: tt2
      integer, intent(out) :: status
    end subroutine iau_TAITT

    subroutine iau_TAIUTC(tai1, tai2, utc1, utc2, status)
      import :: r64
      real(r64), intent(in) :: tai1
      real(r64), intent(in) :: tai2
      real(r64), intent(out) :: utc1
      real(r64), intent(out) :: utc2
      integer, intent(out) :: status
    end subroutine iau_TAIUTC

    subroutine iau_TCBTDB(tcb1, tcb2, tdb1, tdb2, status)
      import :: r64
      real(r64), intent(in) :: tcb1
      real(r64), intent(in) :: tcb2
      real(r64), intent(out) :: tdb1
      real(r64), intent(out) :: tdb2
      integer, intent(out) :: status
    end subroutine iau_TCBTDB

    subroutine iau_TCGTT(tcg1, tcg2, tt1, tt2, status)
      import :: r64
      real(r64), intent(in) :: tcg1
      real(r64), intent(in) :: tcg2
      real(r64), intent(out) :: tt1
      real(r64), intent(out) :: tt2
      integer, intent(out) :: status
    end subroutine iau_TCGTT

    subroutine iau_TDBTCB(tdb1, tdb2, tcb1, tcb2, status)
      import :: r64
      real(r64), intent(in) :: tdb1
      real(r64), intent(in) :: tdb2
      real(r64), intent(out) :: tcb1
      real(r64), intent(out) :: tcb2
      integer, intent(out) :: status
    end subroutine iau_TDBTCB

    subroutine iau_TDBTT(tdb1, tdb2, dtr, tt1, tt2, status)
      import :: r64
      real(r64), intent(in) :: tdb1
      real(r64), intent(in) :: tdb2
      real(r64), intent(in) :: dtr
      real(r64), intent(out) :: tt1
      real(r64), intent(out) :: tt2
      integer, intent(out) :: status
    end subroutine iau_TDBTT

    subroutine iau_TTTAI(tt1, tt2, tai1, tai2, status)
      import :: r64
      real(r64), intent(in) :: tt1
      real(r64), intent(in) :: tt2
      real(r64), intent(out) :: tai1
      real(r64), intent(out) :: tai2
      integer, intent(out) :: status
    end subroutine iau_TTTAI

    subroutine iau_TTTCG(tt1, tt2, tcg1, tcg2, status)
      import :: r64
      real(r64), intent(in) :: tt1
      real(r64), intent(in) :: tt2
      real(r64), intent(out) :: tcg1
      real(r64), intent(out) :: tcg2
      integer, intent(out) :: status
    end subroutine iau_TTTCG

    subroutine iau_TTTDB(tt1, tt2, dtr, tdb1, tdb2, status)
      import :: r64
      real(r64), intent(in) :: tt1
      real(r64), intent(in) :: tt2
      real(r64), intent(in) :: dtr
      real(r64), intent(out) :: tdb1
      real(r64), intent(out) :: tdb2
      integer, intent(out) :: status
    end subroutine iau_TTTDB

    subroutine iau_UTCTAI(utc1, utc2, tai1, tai2, status)
      import :: r64
      real(r64), intent(in) :: utc1
      real(r64), intent(in) :: utc2
      real(r64), intent(out) :: tai1
      real(r64), intent(out) :: tai2
      integer, intent(out) :: status
    end subroutine iau_UTCTAI

    subroutine iau_UTCUT1(utc1, utc2, dut1, ut11, ut12, status)
      import :: r64
      real(r64), intent(in) :: utc1
      real(r64), intent(in) :: utc2
      real(r64), intent(in) :: dut1
      real(r64), intent(out) :: ut11
      real(r64), intent(out) :: ut12
      integer, intent(out) :: status
    end subroutine iau_UTCUT1

    subroutine iau_NUT80(date1, date2, dpsi, deps)
      import :: r64
      real(r64), intent(in) :: date1
      real(r64), intent(in) :: date2
      real(r64), intent(out) :: dpsi
      real(r64), intent(out) :: deps
    end subroutine iau_NUT80

    subroutine iau_XYS06A(date1, date2, x, y, s)
      import :: r64
      real(r64), intent(in) :: date1
      real(r64), intent(in) :: date2
      real(r64), intent(out) :: x
      real(r64), intent(out) :: y
      real(r64), intent(out) :: s
    end subroutine iau_XYS06A
  end interface

contains

  subroutine fa_cal2jd(iy, im, id, djm0, djm, status)
    integer, intent(in) :: iy
    integer, intent(in) :: im
    integer, intent(in) :: id
    real(r64), intent(out) :: djm0
    real(r64), intent(out) :: djm
    integer, intent(out) :: status

    call iau_CAL2JD(iy, im, id, djm0, djm, status)
  end subroutine fa_cal2jd

  subroutine fa_c2ixys(x, y, s, rc2i)
    real(r64), intent(in) :: x
    real(r64), intent(in) :: y
    real(r64), intent(in) :: s
    real(r64), intent(out) :: rc2i(3, 3)

    call iau_C2IXYS(x, y, s, rc2i)
  end subroutine fa_c2ixys

  subroutine fa_c2t06a(tta, ttb, uta, utb, xp, yp, rc2t)
    real(r64), intent(in) :: tta
    real(r64), intent(in) :: ttb
    real(r64), intent(in) :: uta
    real(r64), intent(in) :: utb
    real(r64), intent(in) :: xp
    real(r64), intent(in) :: yp
    real(r64), intent(out) :: rc2t(3, 3)

    call iau_C2T06A(tta, ttb, uta, utb, xp, yp, rc2t)
  end subroutine fa_c2t06a

  subroutine fa_c2tcio(rc2i, era, rpom, rc2t)
    real(r64), intent(in) :: rc2i(3, 3)
    real(r64), intent(in) :: era
    real(r64), intent(in) :: rpom(3, 3)
    real(r64), intent(out) :: rc2t(3, 3)

    call iau_C2TCIO(rc2i, era, rpom, rc2t)
  end subroutine fa_c2tcio

  subroutine fa_dat(iy, im, id, fd, delta_at, status)
    integer, intent(in) :: iy
    integer, intent(in) :: im
    integer, intent(in) :: id
    real(r64), intent(in) :: fd
    real(r64), intent(out) :: delta_at
    integer, intent(out) :: status

    call iau_DAT(iy, im, id, fd, delta_at, status)
  end subroutine fa_dat

  subroutine fa_d2dtf(scale, ndp, d1, d2, iy, im, id, ihmsf, status)
    character(len=*), intent(in) :: scale
    integer, intent(in) :: ndp
    real(r64), intent(in) :: d1
    real(r64), intent(in) :: d2
    integer, intent(out) :: iy
    integer, intent(out) :: im
    integer, intent(out) :: id
    integer, intent(out) :: ihmsf(4)
    integer, intent(out) :: status

    call iau_D2DTF(scale, ndp, d1, d2, iy, im, id, ihmsf, status)
  end subroutine fa_d2dtf

  subroutine fa_dtf2d(scale, iy, im, id, ihr, imn, sec, d1, d2, status)
    character(len=*), intent(in) :: scale
    integer, intent(in) :: iy
    integer, intent(in) :: im
    integer, intent(in) :: id
    integer, intent(in) :: ihr
    integer, intent(in) :: imn
    real(r64), intent(in) :: sec
    real(r64), intent(out) :: d1
    real(r64), intent(out) :: d2
    integer, intent(out) :: status

    call iau_DTF2D(scale, iy, im, id, ihr, imn, sec, d1, d2, status)
  end subroutine fa_dtf2d

  real(r64) function fa_dtdb(date1, date2, ut, longitude, u_km, v_km)
    real(r64), intent(in) :: date1
    real(r64), intent(in) :: date2
    real(r64), intent(in) :: ut
    real(r64), intent(in) :: longitude
    real(r64), intent(in) :: u_km
    real(r64), intent(in) :: v_km

    fa_dtdb = iau_DTDB(date1, date2, ut, longitude, u_km, v_km)
  end function fa_dtdb

  real(r64) function fa_era00(dj1, dj2)
    real(r64), intent(in) :: dj1
    real(r64), intent(in) :: dj2

    fa_era00 = iau_ERA00(dj1, dj2)
  end function fa_era00

  real(r64) function fa_gmst06(uta, utb, tta, ttb)
    !! Greenwich mean sidereal time from the SOFA F77 implementation.
    !!
    !! Keeping this wrapper beside the other fundamental-astronomy entry
    !! points prevents tide providers from reconstructing sidereal time with
    !! a legacy polynomial or a private approximation.
    real(r64), intent(in) :: uta
    real(r64), intent(in) :: utb
    real(r64), intent(in) :: tta
    real(r64), intent(in) :: ttb

    fa_gmst06 = iau_GMST06(uta, utb, tta, ttb)
  end function fa_gmst06

  real(r64) function fa_gst06a(uta, utb, tta, ttb)
    !! Greenwich apparent sidereal time from the SOFA IAU 2006/2000A model.
    !!
    !! The UT1 and TT two-part Julian dates are retained separately so the
    !! caller cannot silently substitute an untyped UTC or elapsed epoch.
    real(r64), intent(in) :: uta
    real(r64), intent(in) :: utb
    real(r64), intent(in) :: tta
    real(r64), intent(in) :: ttb

    fa_gst06a = iau_GST06A(uta, utb, tta, ttb)
  end function fa_gst06a

  real(r64) function fa_fad03(t)
    real(r64), intent(in) :: t

    fa_fad03 = iau_FAD03(t)
  end function fa_fad03

  real(r64) function fa_faf03(t)
    real(r64), intent(in) :: t

    fa_faf03 = iau_FAF03(t)
  end function fa_faf03

  real(r64) function fa_fal03(t)
    real(r64), intent(in) :: t

    fa_fal03 = iau_FAL03(t)
  end function fa_fal03

  real(r64) function fa_falp03(t)
    real(r64), intent(in) :: t

    fa_falp03 = iau_FALP03(t)
  end function fa_falp03

  real(r64) function fa_faom03(t)
    real(r64), intent(in) :: t

    fa_faom03 = iau_FAOM03(t)
  end function fa_faom03

  subroutine fa_gc2gd(ellipsoid, xyz, longitude, latitude, height, status)
    integer, intent(in) :: ellipsoid
    real(r64), intent(in) :: xyz(3)
    real(r64), intent(out) :: longitude
    real(r64), intent(out) :: latitude
    real(r64), intent(out) :: height
    integer, intent(out) :: status

    call iau_GC2GD(ellipsoid, xyz, longitude, latitude, height, status)
  end subroutine fa_gc2gd

  subroutine fa_gc2gde(equatorial_radius, flattening, xyz, longitude, latitude, height, status)
    !! Convert geocentric Cartesian coordinates to geodetic coordinates for
    !! an explicit SOFA ellipsoid (iau_GC2GDE).
    real(r64), intent(in) :: equatorial_radius
    real(r64), intent(in) :: flattening
    real(r64), intent(in) :: xyz(3)
    real(r64), intent(out) :: longitude
    real(r64), intent(out) :: latitude
    real(r64), intent(out) :: height
    integer, intent(out) :: status

    call iau_GC2GDE(equatorial_radius, flattening, xyz, longitude, latitude, height, status)
  end subroutine fa_gc2gde

  subroutine fa_gd2gc(ellipsoid, longitude, latitude, height, xyz, status)
    !! Convert geodetic coordinates to geocentric Cartesian coordinates for a
    !! named SOFA ellipsoid (iau_GD2GC).
    integer, intent(in) :: ellipsoid
    real(r64), intent(in) :: longitude
    real(r64), intent(in) :: latitude
    real(r64), intent(in) :: height
    real(r64), intent(out) :: xyz(3)
    integer, intent(out) :: status

    call iau_GD2GC(ellipsoid, longitude, latitude, height, xyz, status)
  end subroutine fa_gd2gc

  subroutine fa_gd2gce(equatorial_radius, flattening, longitude, latitude, height, xyz, status)
    !! Convert geodetic coordinates to geocentric Cartesian coordinates for an
    !! explicit SOFA ellipsoid (iau_GD2GCE).
    real(r64), intent(in) :: equatorial_radius
    real(r64), intent(in) :: flattening
    real(r64), intent(in) :: longitude
    real(r64), intent(in) :: latitude
    real(r64), intent(in) :: height
    real(r64), intent(out) :: xyz(3)
    integer, intent(out) :: status

    call iau_GD2GCE(equatorial_radius, flattening, longitude, latitude, height, xyz, status)
  end subroutine fa_gd2gce

  subroutine fa_jd2cal(dj1, dj2, iy, im, id, fraction_of_day, status)
    real(r64), intent(in) :: dj1
    real(r64), intent(in) :: dj2
    integer, intent(out) :: iy
    integer, intent(out) :: im
    integer, intent(out) :: id
    real(r64), intent(out) :: fraction_of_day
    integer, intent(out) :: status

    call iau_JD2CAL(dj1, dj2, iy, im, id, fraction_of_day, status)
  end subroutine fa_jd2cal

  subroutine fa_pom00(xp, yp, sp, rpom)
    real(r64), intent(in) :: xp
    real(r64), intent(in) :: yp
    real(r64), intent(in) :: sp
    real(r64), intent(out) :: rpom(3, 3)

    call iau_POM00(xp, yp, sp, rpom)
  end subroutine fa_pom00

  real(r64) function fa_s06(date1, date2, x, y)
    real(r64), intent(in) :: date1
    real(r64), intent(in) :: date2
    real(r64), intent(in) :: x
    real(r64), intent(in) :: y

    fa_s06 = iau_S06(date1, date2, x, y)
  end function fa_s06

  real(r64) function fa_sp00(date1, date2)
    real(r64), intent(in) :: date1
    real(r64), intent(in) :: date2

    fa_sp00 = iau_SP00(date1, date2)
  end function fa_sp00

  subroutine fa_taitt(tai1, tai2, tt1, tt2, status)
    real(r64), intent(in) :: tai1
    real(r64), intent(in) :: tai2
    real(r64), intent(out) :: tt1
    real(r64), intent(out) :: tt2
    integer, intent(out) :: status

    call iau_TAITT(tai1, tai2, tt1, tt2, status)
  end subroutine fa_taitt

  subroutine fa_taiutc(tai1, tai2, utc1, utc2, status)
    real(r64), intent(in) :: tai1
    real(r64), intent(in) :: tai2
    real(r64), intent(out) :: utc1
    real(r64), intent(out) :: utc2
    integer, intent(out) :: status

    call iau_TAIUTC(tai1, tai2, utc1, utc2, status)
  end subroutine fa_taiutc

  subroutine fa_tcbtdb(tcb1, tcb2, tdb1, tdb2, status)
    real(r64), intent(in) :: tcb1
    real(r64), intent(in) :: tcb2
    real(r64), intent(out) :: tdb1
    real(r64), intent(out) :: tdb2
    integer, intent(out) :: status

    call iau_TCBTDB(tcb1, tcb2, tdb1, tdb2, status)
  end subroutine fa_tcbtdb

  subroutine fa_tcgtt(tcg1, tcg2, tt1, tt2, status)
    real(r64), intent(in) :: tcg1
    real(r64), intent(in) :: tcg2
    real(r64), intent(out) :: tt1
    real(r64), intent(out) :: tt2
    integer, intent(out) :: status

    call iau_TCGTT(tcg1, tcg2, tt1, tt2, status)
  end subroutine fa_tcgtt

  subroutine fa_tdbtcb(tdb1, tdb2, tcb1, tcb2, status)
    real(r64), intent(in) :: tdb1
    real(r64), intent(in) :: tdb2
    real(r64), intent(out) :: tcb1
    real(r64), intent(out) :: tcb2
    integer, intent(out) :: status

    call iau_TDBTCB(tdb1, tdb2, tcb1, tcb2, status)
  end subroutine fa_tdbtcb

  subroutine fa_tdbtt(tdb1, tdb2, dtr, tt1, tt2, status)
    real(r64), intent(in) :: tdb1
    real(r64), intent(in) :: tdb2
    real(r64), intent(in) :: dtr
    real(r64), intent(out) :: tt1
    real(r64), intent(out) :: tt2
    integer, intent(out) :: status

    call iau_TDBTT(tdb1, tdb2, dtr, tt1, tt2, status)
  end subroutine fa_tdbtt

  subroutine fa_tttai(tt1, tt2, tai1, tai2, status)
    real(r64), intent(in) :: tt1
    real(r64), intent(in) :: tt2
    real(r64), intent(out) :: tai1
    real(r64), intent(out) :: tai2
    integer, intent(out) :: status

    call iau_TTTAI(tt1, tt2, tai1, tai2, status)
  end subroutine fa_tttai

  subroutine fa_tttcg(tt1, tt2, tcg1, tcg2, status)
    real(r64), intent(in) :: tt1
    real(r64), intent(in) :: tt2
    real(r64), intent(out) :: tcg1
    real(r64), intent(out) :: tcg2
    integer, intent(out) :: status

    call iau_TTTCG(tt1, tt2, tcg1, tcg2, status)
  end subroutine fa_tttcg

  subroutine fa_tttdb(tt1, tt2, dtr, tdb1, tdb2, status)
    real(r64), intent(in) :: tt1
    real(r64), intent(in) :: tt2
    real(r64), intent(in) :: dtr
    real(r64), intent(out) :: tdb1
    real(r64), intent(out) :: tdb2
    integer, intent(out) :: status

    call iau_TTTDB(tt1, tt2, dtr, tdb1, tdb2, status)
  end subroutine fa_tttdb

  subroutine fa_utctai(utc1, utc2, tai1, tai2, status)
    real(r64), intent(in) :: utc1
    real(r64), intent(in) :: utc2
    real(r64), intent(out) :: tai1
    real(r64), intent(out) :: tai2
    integer, intent(out) :: status

    call iau_UTCTAI(utc1, utc2, tai1, tai2, status)
  end subroutine fa_utctai

  subroutine fa_utcut1(utc1, utc2, dut1, ut11, ut12, status)
    real(r64), intent(in) :: utc1
    real(r64), intent(in) :: utc2
    real(r64), intent(in) :: dut1
    real(r64), intent(out) :: ut11
    real(r64), intent(out) :: ut12
    integer, intent(out) :: status

    call iau_UTCUT1(utc1, utc2, dut1, ut11, ut12, status)
  end subroutine fa_utcut1

  subroutine fa_nut80(date1, date2, dpsi, deps)
    real(r64), intent(in) :: date1
    real(r64), intent(in) :: date2
    real(r64), intent(out) :: dpsi
    real(r64), intent(out) :: deps

    call iau_NUT80(date1, date2, dpsi, deps)
  end subroutine fa_nut80

  subroutine fa_xys06a(date1, date2, x, y, s)
    real(r64), intent(in) :: date1
    real(r64), intent(in) :: date2
    real(r64), intent(out) :: x
    real(r64), intent(out) :: y
    real(r64), intent(out) :: s

    call iau_XYS06A(date1, date2, x, y, s)
  end subroutine fa_xys06a

end module apsis_fundamental_astronomy
