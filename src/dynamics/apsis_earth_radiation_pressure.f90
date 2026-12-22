module apsis_earth_radiation_pressure
  !! Uniform spherical-Earth albedo and outgoing infrared radiation pressure.
  use apsis_kinds, only: i32, r64
  use apsis_srp_constants, only: srp_constants_t
  use apsis_status, only: operation_status_t, status_invalid_argument, &
      status_invalid_data, status_ok, status_outside_validity
  implicit none
  private

  real(r64), parameter :: pi = acos(-1.0_r64)
  real(r64), parameter :: two_pi = 2.0_r64 * pi
  integer, parameter :: positive_gauss_order = 8
  integer, parameter :: longitude_count = 64
  real(r64), parameter :: gauss_mu(positive_gauss_order) = [ &
      0.095012509837637440185319335424958_r64, 0.281603550779258913230460501460496_r64, &
      0.458016777657227386342419442984503_r64, 0.617876244402643748446671764048791_r64, &
      0.755404408355003033895101194847442_r64, 0.865631202387831743880467897712393_r64, &
      0.944575023073232576077988415534608_r64, 0.989400934991649932596154173450332_r64]
  real(r64), parameter :: gauss_weight(positive_gauss_order) = [ &
      0.189450610455068496285396723208283_r64, 0.182603415044923588866763667969219_r64, &
      0.169156519395002538189312079030359_r64, 0.149595988816576732081501730547478_r64, &
      0.124628971255533872052476282192016_r64, 0.095158511682492781809925107602246_r64, &
      0.062253523938647892862843836994377_r64, 0.027152459411754094851780572456018_r64]

  type, public :: earth_radiation_model_t
    private
    real(r64) :: earth_radius_m = 0.0_r64
    real(r64) :: astronomical_unit_m = 0.0_r64
    real(r64) :: solar_irradiance_at_au_w_per_m2 = 0.0_r64
    real(r64) :: speed_of_light_m_per_s = 0.0_r64
    real(r64) :: bond_albedo = 0.0_r64
    real(r64) :: infrared_flux_w_per_m2 = 0.0_r64
    logical :: initialized = .false.
  end type earth_radiation_model_t

  type, public :: earth_radiation_model_result_t
    type(earth_radiation_model_t) :: value
    type(operation_status_t) :: status
    logical :: has_value = .false.
  end type earth_radiation_model_result_t

  type, public :: earth_radiation_result_t
    real(r64) :: acceleration_m_per_s2(3) = 0.0_r64
    real(r64) :: albedo_acceleration_m_per_s2(3) = 0.0_r64
    real(r64) :: infrared_acceleration_m_per_s2(3) = 0.0_r64
    type(operation_status_t) :: status
    logical :: has_value = .false.
  end type earth_radiation_result_t

  public :: make_earth_radiation_model
  public :: evaluate_earth_radiation
  public :: evaluate_earth_radiation_knocke

contains

  function make_earth_radiation_model(constants, bond_albedo, &
      infrared_flux_w_per_m2, model_id) result(result)
    type(srp_constants_t), intent(in) :: constants
    real(r64), intent(in) :: bond_albedo, infrared_flux_w_per_m2
    character(len=*), intent(in) :: model_id
    type(earth_radiation_model_result_t) :: result

    if (.not. constants%is_initialized()) then
      result%status%code = status_invalid_data
      result%status%message = "Earth radiation constants are not initialized"
      return
    end if
    if (bond_albedo < 0.0_r64 .or. bond_albedo > 1.0_r64 .or. &
        infrared_flux_w_per_m2 < 0.0_r64 .or. len_trim(model_id) == 0) then
      result%status%code = status_invalid_argument
      result%status%message = "Earth radiation model parameters are invalid"
      return
    end if
    result%value%earth_radius_m = constants%earth_radius_m()
    result%value%astronomical_unit_m = constants%au_m()
    result%value%solar_irradiance_at_au_w_per_m2 = constants%solar_irradiance_w_per_m2()
    result%value%speed_of_light_m_per_s = constants%light_speed_m_per_s()
    result%value%bond_albedo = bond_albedo
    result%value%infrared_flux_w_per_m2 = infrared_flux_w_per_m2
    result%value%initialized = .true.
    result%status%code = status_ok
    result%status%message = "ok"
    result%has_value = .true.
  end function make_earth_radiation_model

  function evaluate_earth_radiation(model, spacecraft_position_m, sun_position_m, &
      reflectivity_coefficient, area_to_mass_m2_per_kg) result(result)
    type(earth_radiation_model_t), intent(in) :: model
    real(r64), intent(in) :: spacecraft_position_m(3), sun_position_m(3)
    real(r64), intent(in) :: reflectivity_coefficient, area_to_mass_m2_per_kg
    type(earth_radiation_result_t) :: result
    real(r64) :: albedo_flux(3), infrared_flux(3), alb_comp(3), ir_comp(3)
    real(r64) :: mu, eq_r, dA, lon, n_hat(3), p_surf(3), to_sc(3), d_sc, sc_hat(3)
    real(r64) :: cos_em, geom_w, to_sun(3), d_sun, sun_hat(3), cos_in, sol_flux, scale
    integer :: hem, lat_i, lon_i

    if (.not. model%initialized) then
      result%status%code = status_invalid_data
      result%status%message = "Earth radiation model is not initialized"
      return
    end if
    if (reflectivity_coefficient <= 0.0_r64 .or. area_to_mass_m2_per_kg <= 0.0_r64 .or. &
        norm2(spacecraft_position_m) <= model%earth_radius_m .or. &
        norm2(sun_position_m) <= model%earth_radius_m) then
      result%status%code = status_outside_validity
      result%status%message = "Earth radiation inputs outside valid domain"
      return
    end if

    albedo_flux = 0.0_r64; infrared_flux = 0.0_r64
    alb_comp = 0.0_r64; ir_comp = 0.0_r64
    do hem = -1, 1, 2
      do lat_i = 1, positive_gauss_order
        mu = real(hem, r64) * gauss_mu(lat_i)
        eq_r = sqrt(max(0.0_r64, 1.0_r64 - mu * mu))
        dA = model%earth_radius_m**2 * gauss_weight(lat_i) * two_pi / real(longitude_count, r64)
        do lon_i = 0, longitude_count - 1
          lon = two_pi * real(lon_i, r64) / real(longitude_count, r64)
          n_hat = [eq_r * cos(lon), eq_r * sin(lon), mu]
          p_surf = model%earth_radius_m * n_hat
          to_sc = spacecraft_position_m - p_surf
          d_sc = norm2(to_sc)
          sc_hat = to_sc / d_sc
          cos_em = dot_product(n_hat, sc_hat)
          if (cos_em <= 0.0_r64) cycle
          geom_w = cos_em * dA / (pi * d_sc * d_sc)
          call compensated_add(infrared_flux, ir_comp, model%infrared_flux_w_per_m2 * geom_w * sc_hat)

          to_sun = sun_position_m - p_surf
          d_sun = norm2(to_sun)
          sun_hat = to_sun / d_sun
          cos_in = dot_product(n_hat, sun_hat)
          if (cos_in <= 0.0_r64) cycle
          sol_flux = model%solar_irradiance_at_au_w_per_m2 * (model%astronomical_unit_m / d_sun)**2
          call compensated_add(albedo_flux, alb_comp, &
              model%bond_albedo * sol_flux * cos_in * geom_w * sc_hat)
        end do
      end do
    end do

    scale = reflectivity_coefficient * area_to_mass_m2_per_kg / model%speed_of_light_m_per_s
    result%albedo_acceleration_m_per_s2 = scale * albedo_flux
    result%infrared_acceleration_m_per_s2 = scale * infrared_flux
    result%acceleration_m_per_s2 = result%albedo_acceleration_m_per_s2 + &
        result%infrared_acceleration_m_per_s2
    result%status%code = status_ok
    result%status%message = "ok"
    result%has_value = .true.
  end function evaluate_earth_radiation

  function evaluate_earth_radiation_knocke(model, r_itrs_m, r_sun_itrs_m, jd_utc, &
      reflectivity_coefficient, area_to_mass_m2_per_kg) result(result)
    !! Knocke, Ries & Tapley (1988) latitude- and season-dependent Earth albedo and IR
    !! integrated in ITRS over the 16x64 spherical-Earth Gauss-Legendre/longitude grid.
    type(earth_radiation_model_t), intent(in) :: model
    real(r64), intent(in) :: r_itrs_m(3), r_sun_itrs_m(3), jd_utc
    real(r64), intent(in) :: reflectivity_coefficient, area_to_mass_m2_per_kg
    type(earth_radiation_result_t) :: result

    real(r64), parameter :: jd_ref = 2444960.5_r64  ! 1981-12-22 (winter solstice)
    real(r64), parameter :: omega_yr = two_pi / 365.25_r64
    real(r64), parameter :: a0 = 0.34_r64, a1 = 0.10_r64, a2 = 0.29_r64
    real(r64), parameter :: e0 = 232.0_r64, e1 = -24.0_r64, e2 = -46.0_r64
    real(r64) :: albedo_flux(3), infrared_flux(3), alb_comp(3), ir_comp(3)
    real(r64) :: mu, p1, p2, cos_yr, alb_lat, ir_lat, eq_r, dA, lon, n_hat(3), p_surf(3)
    real(r64) :: to_sc(3), d_sc, sc_hat(3), cos_em, geom_w, to_sun(3), d_sun, sun_hat(3)
    real(r64) :: cos_in, sol_flux, scale
    integer :: hem, lat_i, lon_i

    if (.not. model%initialized) then
      result%status%code = status_invalid_data
      result%status%message = "Earth radiation model is not initialized"
      return
    end if
    if (reflectivity_coefficient <= 0.0_r64 .or. area_to_mass_m2_per_kg <= 0.0_r64 .or. &
        norm2(r_itrs_m) <= model%earth_radius_m .or. &
        norm2(r_sun_itrs_m) <= model%earth_radius_m) then
      result%status%code = status_outside_validity
      result%status%message = "Earth radiation inputs outside valid domain"
      return
    end if

    cos_yr = cos(omega_yr * (jd_utc - jd_ref))
    albedo_flux = 0.0_r64; infrared_flux = 0.0_r64
    alb_comp = 0.0_r64; ir_comp = 0.0_r64
    do hem = -1, 1, 2
      do lat_i = 1, positive_gauss_order
        mu = real(hem, r64) * gauss_mu(lat_i)
        p1 = mu
        p2 = 0.5_r64 * (3.0_r64 * mu * mu - 1.0_r64)
        alb_lat = max(0.0_r64, min(1.0_r64, a0 + a1 * cos_yr * p1 + a2 * p2))
        ir_lat = max(0.0_r64, e0 + e1 * cos_yr * p1 + e2 * p2)
        eq_r = sqrt(max(0.0_r64, 1.0_r64 - mu * mu))
        dA = model%earth_radius_m**2 * gauss_weight(lat_i) * two_pi / real(longitude_count, r64)
        do lon_i = 0, longitude_count - 1
          lon = two_pi * real(lon_i, r64) / real(longitude_count, r64)
          n_hat = [eq_r * cos(lon), eq_r * sin(lon), mu]
          p_surf = model%earth_radius_m * n_hat
          to_sc = r_itrs_m - p_surf
          d_sc = norm2(to_sc)
          sc_hat = to_sc / d_sc
          cos_em = dot_product(n_hat, sc_hat)
          if (cos_em <= 0.0_r64) cycle
          geom_w = cos_em * dA / (pi * d_sc * d_sc)
          call compensated_add(infrared_flux, ir_comp, ir_lat * geom_w * sc_hat)

          to_sun = r_sun_itrs_m - p_surf
          d_sun = norm2(to_sun)
          sun_hat = to_sun / d_sun
          cos_in = dot_product(n_hat, sun_hat)
          if (cos_in <= 0.0_r64) cycle
          sol_flux = model%solar_irradiance_at_au_w_per_m2 * (model%astronomical_unit_m / d_sun)**2
          call compensated_add(albedo_flux, alb_comp, &
              alb_lat * sol_flux * cos_in * geom_w * sc_hat)
        end do
      end do
    end do

    scale = reflectivity_coefficient * area_to_mass_m2_per_kg / model%speed_of_light_m_per_s
    result%albedo_acceleration_m_per_s2 = scale * albedo_flux
    result%infrared_acceleration_m_per_s2 = scale * infrared_flux
    result%acceleration_m_per_s2 = result%albedo_acceleration_m_per_s2 + &
        result%infrared_acceleration_m_per_s2
    result%status%code = status_ok
    result%status%message = "ok"
    result%has_value = .true.
  end function evaluate_earth_radiation_knocke

  pure subroutine compensated_add(sum_v, comp, term)
    real(r64), intent(inout) :: sum_v(3), comp(3)
    real(r64), intent(in) :: term(3)
    real(r64) :: y(3), t(3)
    y = term - comp
    t = sum_v + y
    comp = (t - sum_v) - y
    sum_v = t
  end subroutine compensated_add

end module apsis_earth_radiation_pressure
