module apsis_got56_ocean_tide
  !! Six astronomical Doodson arguments beta=(tau,s,h,p,N0,ps) from SOFA fundamentals.
  use apsis_fundamental_astronomy, only: fa_fad03, fa_faf03, fa_fal03, &
      fa_falp03, fa_faom03, fa_gmst06
  use apsis_kinds, only: r64
  use apsis_status, only: operation_status_t, status_invalid_argument, status_ok
  use apsis_time_types, only: epoch_t, time_scale_tt, time_scale_ut1
  implicit none
  private

  real(r64), parameter :: pi = acos(-1.0_r64)
  real(r64), parameter :: twopi = 2.0_r64 * pi
  real(r64), parameter :: dj00 = 2451545.0_r64
  real(r64), parameter :: days_per_century = 36525.0_r64

  public :: got56_doodson_beta

contains

  subroutine got56_doodson_beta(epoch_tt, epoch_ut1, beta, status)
    type(epoch_t), intent(in) :: epoch_tt, epoch_ut1
    real(r64), intent(out) :: beta(6)
    type(operation_status_t), intent(out) :: status
    real(r64) :: t, s, h, p, n0, ps, gmst

    beta = 0.0_r64
    if (epoch_tt%scale /= time_scale_tt .or. epoch_ut1%scale /= time_scale_ut1) then
      status%code = status_invalid_argument
      status%message = "Doodson beta requires TT and UT1 epochs"
      return
    end if
    t = (epoch_tt%jd%value() - dj00) / days_per_century
    s = modulo(fa_faf03(t) + fa_faom03(t), twopi)
    h = modulo(s - fa_fad03(t), twopi)
    p = modulo(s - fa_fal03(t), twopi)
    n0 = modulo(-fa_faom03(t), twopi)
    ps = modulo(h - fa_falp03(t), twopi)
    gmst = fa_gmst06(epoch_ut1%jd%part1, epoch_ut1%jd%part2, &
        epoch_tt%jd%part1, epoch_tt%jd%part2)
    beta = [modulo(gmst + pi - s, twopi), s, h, p, n0, ps]
    status%code = status_ok
    status%message = "ok"
  end subroutine got56_doodson_beta

end module apsis_got56_ocean_tide
