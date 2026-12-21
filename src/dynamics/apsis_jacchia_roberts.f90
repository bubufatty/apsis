module apsis_jacchia_roberts
  !! Pure Modern Fortran implementation of the Jacchia-Roberts (1971) empirical
  !! thermosphere/exosphere density model (Jacchia 1971 SAO Special Report 332;
  !! Roberts 1971 Celestial Mechanics 4, 368-377).
  !!
  !! MIT-licensed original implementation with no external parameter files and
  !! no mutable global state. Covers 90-2500 km directly and continues smoothly
  !! below 90 km via barometric hydrostatic equilibrium.
  use apsis_atmosphere_contract, only: atmosphere_density_result_t, &
      atmosphere_species_anomalous_o, atmosphere_species_ar, &
      atmosphere_species_h, atmosphere_species_he, atmosphere_species_n, &
      atmosphere_species_n2, atmosphere_species_no, atmosphere_species_o, &
      atmosphere_species_o2, nrlmsis21_request_t
  use apsis_kinds, only: r64
  use apsis_status, only: status_ok
  implicit none
  private

  real(r64), parameter :: pi = acos(-1.0_r64)
  real(r64), parameter :: deg_to_rad = pi / 180.0_r64
  real(r64), parameter :: two_pi = 2.0_r64 * pi
  real(r64), parameter :: g0_m_per_s2 = 9.80665_r64
  real(r64), parameter :: earth_radius_km = 6356.766_r64
  real(r64), parameter :: gas_constant_j_per_kmol_k = 8314.32_r64
  real(r64), parameter :: avogadro_per_kmol = 6.02257e26_r64
  real(r64), parameter :: rho_90_kg_per_m3 = 3.46e-6_r64
  real(r64), parameter :: t_90_k = 183.0_r64
  real(r64), parameter :: m0_kg_per_kmol = 28.960_r64

  ! Molar masses (kg/kmol) for N2, O2, O, Ar, He, H
  real(r64), parameter :: mass_n2 = 28.0134_r64
  real(r64), parameter :: mass_o2 = 31.9988_r64
  real(r64), parameter :: mass_o  = 15.9994_r64
  real(r64), parameter :: mass_ar = 39.948_r64
  real(r64), parameter :: mass_he = 4.0026_r64
  real(r64), parameter :: mass_h  = 1.00797_r64

  ! 8-point Gauss-Legendre nodes and weights on [0, 1]
  real(r64), parameter :: gl_nodes(8) = [ &
      0.019855071751231884_r64, 0.10166676129318663_r64, &
      0.23723379504183550_r64,  0.40828267875217509_r64, &
      0.59171732124782491_r64,  0.76276620495816450_r64, &
      0.89833323870681337_r64,  0.98014492824876812_r64 ]
  real(r64), parameter :: gl_weights(8) = [ &
      0.050614268145188129_r64, 0.11119051722668723_r64, &
      0.15685332293894364_r64,  0.18134189168918099_r64, &
      0.18134189168918099_r64,  0.15685332293894364_r64, &
      0.11119051722668723_r64,  0.050614268145188129_r64 ]

  public :: jacchia_roberts_evaluator

contains

  function jacchia_roberts_evaluator(request) result(density)
    type(nrlmsis21_request_t), intent(in) :: request
    type(atmosphere_density_result_t) :: density

    real(r64) :: z_km, lat_rad, lst_hours
    real(r64) :: d_j2000, solar_dec, tc, tl, t_inf, tx, gx, kp
    real(r64) :: t_local, rho_total
    real(r64) :: n_n2, n_o2, n_o, n_ar, n_he, n_h
    real(r64) :: dlog10_geo, dlog10_sa, dlog10_sl, scale_factor, doy_frac

    density = atmosphere_density_result_t()
    z_km = request%altitude_km
    lat_rad = request%latitude_deg * deg_to_rad
    lst_hours = request%local_apparent_solar_time_hours
    doy_frac = real(request%day_of_year - 1, r64) + request%seconds_of_day / 86400.0_r64
    d_j2000 = real(request%year - 2000, r64) * 365.25_r64 + doy_frac

    solar_dec = solar_declination_rad(d_j2000)
    kp = ap_to_kp(request%ap_daily)

    ! Nighttime minimum global exospheric temperature (Jacchia 1971 Eq. 14)
    tc = 379.0_r64 + 3.24_r64 * request%f107_81_day_sfu + &
         1.3_r64 * (request%f107_previous_day_sfu - request%f107_81_day_sfu)
    tc = max(350.0_r64, tc)

    ! Diurnal variation of exospheric temperature (Jacchia 1971 Eq. 15-17)
    tl = diurnal_exospheric_temp(tc, lat_rad, solar_dec, lst_hours)

    ! Geomagnetic heating in exospheric temperature (Jacchia 1971 Eq. 18)
    t_inf = max(350.0_r64, tl + 28.0_r64 * kp + 0.03_r64 * exp(kp))

    ! Inflection point temperature at 125 km (Jacchia 1971 Eq. 6)
    tx = 371.6678_r64 + 0.0518806_r64 * t_inf - 294.3505_r64 * exp(-0.00216222_r64 * t_inf)
    tx = max(t_90_k + 1.0_r64, min(t_inf - 1.0_r64, tx))
    gx = 1.9_r64 * (tx - t_90_k) / 35.0_r64

    if (z_km < 90.0_r64) then
      call evaluate_below_90km(z_km, t_local, n_n2, n_o2, n_o, n_ar, n_he, n_h)
    else
      call evaluate_above_90km(z_km, t_inf, tx, gx, t_local, n_n2, n_o2, n_o, n_ar, n_he, n_h)
    end if

    ! Geomagnetic density effect below 200 km + seasonal-latitudinal + semiannual
    if (z_km > 90.0_r64) then
      dlog10_geo = (0.012_r64 * kp + 1.2e-5_r64 * exp(kp)) * &
          (1.0_r64 - exp(-0.05_r64 * (z_km - 90.0_r64))) * exp(-0.01_r64 * max(0.0_r64, z_km - 200.0_r64))
      dlog10_sa = semiannual_log10_density(z_km, doy_frac / 365.2422_r64)
      dlog10_sl = seasonal_latitudinal_log10_density(z_km, lat_rad, doy_frac / 365.2422_r64)
      scale_factor = 10.0_r64 ** (dlog10_geo + dlog10_sa + dlog10_sl)
      n_n2 = n_n2 * scale_factor
      n_o2 = n_o2 * scale_factor
      n_o  = n_o  * scale_factor
      n_ar = n_ar * scale_factor
      n_he = n_he * scale_factor
      n_h  = n_h  * scale_factor
    end if

    rho_total = (n_n2 * mass_n2 + n_o2 * mass_o2 + n_o * mass_o + &
                 n_ar * mass_ar + n_he * mass_he + n_h * mass_h) / avogadro_per_kmol

    density%number_density_m3 = 0.0_r64
    density%number_density_m3(atmosphere_species_n2) = n_n2
    density%number_density_m3(atmosphere_species_o2) = n_o2
    density%number_density_m3(atmosphere_species_o)  = n_o
    density%number_density_m3(atmosphere_species_ar) = n_ar
    density%number_density_m3(atmosphere_species_he) = n_he
    density%number_density_m3(atmosphere_species_h)  = n_h
    density%number_density_m3(atmosphere_species_n)  = 0.0_r64
    density%number_density_m3(atmosphere_species_anomalous_o) = 0.0_r64
    density%number_density_m3(atmosphere_species_no) = 0.0_r64
    density%mass_density_kg_m3 = max(0.0_r64, rho_total)
    density%neutral_temperature_K = t_local
    density%exospheric_temperature_K = t_inf
    density%status%code = status_ok
    density%status%message = "ok"
    density%has_value = .true.
  end function jacchia_roberts_evaluator

  pure subroutine evaluate_below_90km(z_km, t_local, n_n2, n_o2, n_o, n_ar, n_he, n_h)
    real(r64), intent(in) :: z_km
    real(r64), intent(out) :: t_local, n_n2, n_o2, n_o, n_ar, n_he, n_h
    real(r64) :: scale_height_km, rho_z, n_total

    t_local = t_90_k + max(0.0_r64, 90.0_r64 - z_km) * 1.1_r64
    scale_height_km = (gas_constant_j_per_kmol_k * t_90_k) / (m0_kg_per_kmol * g0_m_per_s2) / 1000.0_r64
    rho_z = rho_90_kg_per_m3 * exp((90.0_r64 - z_km) / scale_height_km)
    n_total = rho_z * avogadro_per_kmol / m0_kg_per_kmol
    n_n2 = 0.78110_r64 * n_total
    n_o2 = 0.20955_r64 * n_total
    n_ar = 0.00934_r64 * n_total
    n_he = 0.00001289_r64 * n_total
    n_o  = 0.0_r64
    n_h  = 0.0_r64
  end subroutine evaluate_below_90km

  pure subroutine evaluate_above_90km(z_km, t_inf, tx, gx, t_local, n_n2, n_o2, n_o, n_ar, n_he, n_h)
    real(r64), intent(in) :: z_km, t_inf, tx, gx
    real(r64), intent(out) :: t_local, n_n2, n_o2, n_o, n_ar, n_he, n_h

    real(r64) :: z_top, m_90, m_z, rho_100, n_total_100, f_m
    real(r64) :: n100(5), n125(5), nz(5), alphas(5), masses(5)
    real(r64) :: g_125, sigma, zeta, log_t_inf, log10_nh_500, n_h_500, gamma_h, zeta_500
    real(r64) :: t_500, g_500
    integer :: i

    masses = [mass_n2, mass_o2, mass_o, mass_ar, mass_he]
    alphas = [0.0_r64, 0.0_r64, 0.0_r64, 0.0_r64, -0.38_r64]

    ! 1. Integrate total density from 90 km to min(z_km, 100 km)
    z_top = min(z_km, 100.0_r64)
    m_90 = mean_molecular_weight(90.0_r64)
    if (z_top <= 90.0_r64) then
      t_local = t_90_k
      rho_100 = rho_90_kg_per_m3
      m_z = m_90
    else
      t_local = temp_90_to_125(z_top, tx, gx)
      m_z = mean_molecular_weight(z_top)
      rho_100 = rho_90_kg_per_m3 * (t_90_k / t_local) * (m_z / m_90) * &
          exp(-integrate_hydrostatic_90_100(90.0_r64, z_top, tx, gx))
    end if

    n_total_100 = rho_100 * avogadro_per_kmol / m_z
    f_m = m_z / m0_kg_per_kmol
    n100(1) = 0.78110_r64 * f_m * n_total_100
    n100(2) = max(0.0_r64, (0.20955_r64 * f_m - (1.0_r64 - f_m)) * n_total_100)
    n100(3) = max(0.0_r64, 2.0_r64 * (1.0_r64 - f_m) * n_total_100)
    n100(4) = 0.00934_r64 * f_m * n_total_100
    n100(5) = 0.00001289_r64 * f_m * n_total_100

    if (z_km <= 100.0_r64) then
      n_n2 = n100(1); n_o2 = n100(2); n_o = n100(3); n_ar = n100(4); n_he = n100(5); n_h = 0.0_r64
      return
    end if

    ! 2. Diffusive equilibrium from 100 km to min(z_km, 125 km)
    z_top = min(z_km, 125.0_r64)
    t_local = temp_90_to_125(z_top, tx, gx)
    call integrate_species_100_125(100.0_r64, z_top, tx, gx, masses, alphas, n100, n125)
    if (z_km <= 125.0_r64) then
      n_n2 = n125(1); n_o2 = n125(2); n_o = n125(3); n_ar = n125(4); n_he = n125(5); n_h = 0.0_r64
      return
    end if

    ! 3. Exact analytical diffusive equilibrium above 125 km
    g_125 = gravity_m_per_s2(125.0_r64)
    sigma = gx / (t_inf - tx)
    zeta = (z_km - 125.0_r64) * (earth_radius_km + 125.0_r64) / (earth_radius_km + z_km)
    t_local = t_inf - (t_inf - tx) * exp(-sigma * zeta)

    do i = 1, 5
      ! 1000 m/km converts d(zeta) in km to m
      gamma_h = 1000.0_r64 * masses(i) * g_125 / (gas_constant_j_per_kmol_k * sigma * t_inf)
      nz(i) = n125(i) * ((tx / t_local) ** (1.0_r64 + alphas(i) + gamma_h)) * exp(-sigma * gamma_h * zeta)
    end do
    n_n2 = nz(1); n_o2 = nz(2); n_o = nz(3); n_ar = nz(4); n_he = nz(5)

    ! 4. Hydrogen above 500 km (Jacchia 1971 Eq. 11)
    if (z_km >= 500.0_r64) then
      log_t_inf = log10(t_inf)
      log10_nh_500 = 73.13_r64 - 39.40_r64 * log_t_inf + 5.5_r64 * log_t_inf * log_t_inf
      n_h_500 = (10.0_r64 ** log10_nh_500) * 1.0e6_r64
      zeta_500 = (500.0_r64 - 125.0_r64) * (earth_radius_km + 125.0_r64) / (earth_radius_km + 500.0_r64)
      t_500 = t_inf - (t_inf - tx) * exp(-sigma * zeta_500)
      g_500 = gravity_m_per_s2(500.0_r64)
      gamma_h = 1000.0_r64 * mass_h * g_500 / (gas_constant_j_per_kmol_k * sigma * t_inf)
      zeta = (z_km - 500.0_r64) * (earth_radius_km + 500.0_r64) / (earth_radius_km + z_km)
      n_h = n_h_500 * ((t_500 / t_local) ** (1.0_r64 - 0.25_r64 + gamma_h)) * exp(-sigma * gamma_h * zeta)
    else
      n_h = 0.0_r64
    end if
  end subroutine evaluate_above_90km

  pure real(r64) function mean_molecular_weight(z_km) result(m)
    real(r64), intent(in) :: z_km
    real(r64) :: u
    ! Jacchia (1971) Eq. (1) polynomial for 90 <= z <= 105 km
    u = min(max(z_km, 90.0_r64), 105.0_r64) - 100.0_r64
    m = 28.15204_r64 + u * (-0.085586_r64 + u * (1.2840e-4_r64 + &
        u * (-1.0056e-5_r64 + u * (-1.0210e-5_r64 + u * (1.5044e-6_r64 + 9.9826e-8_r64 * u)))))
  end function mean_molecular_weight

  pure real(r64) function temp_90_to_125(z_km, tx, gx) result(t)
    real(r64), intent(in) :: z_km, tx, gx
    real(r64) :: u, dt, c1, c3, c4
    ! Roberts (1971) quartic matching T(90)=183, T'(90)=0, T(125)=Tx, T'(125)=gx, T''(125)=0
    u = z_km - 125.0_r64
    dt = tx - t_90_k
    c1 = gx
    c3 = -1.7_r64 * dt / (35.0_r64 ** 3)
    c4 = -0.8_r64 * dt / (35.0_r64 ** 4)
    t = tx + u * (c1 + u * u * (c3 + c4 * u))
  end function temp_90_to_125

  pure real(r64) function dtemp_90_to_125(z_km, tx, gx) result(dt_dz)
    real(r64), intent(in) :: z_km, tx, gx
    real(r64) :: u, dt, c1, c3, c4
    u = z_km - 125.0_r64
    dt = tx - t_90_k
    c1 = gx
    c3 = -1.7_r64 * dt / (35.0_r64 ** 3)
    c4 = -0.8_r64 * dt / (35.0_r64 ** 4)
    dt_dz = c1 + u * u * (3.0_r64 * c3 + 4.0_r64 * c4 * u)
  end function dtemp_90_to_125

  pure real(r64) function gravity_m_per_s2(z_km) result(g)
    real(r64), intent(in) :: z_km
    real(r64) :: ratio
    ratio = earth_radius_km / (earth_radius_km + z_km)
    g = g0_m_per_s2 * ratio * ratio
  end function gravity_m_per_s2

  pure real(r64) function integrate_hydrostatic_90_100(z0, z1, tx, gx) result(integral)
    real(r64), intent(in) :: z0, z1, tx, gx
    real(r64) :: span, z, t_z, m_z, g_z
    integer :: k

    span = z1 - z0
    integral = 0.0_r64
    do k = 1, 8
      z = z0 + span * gl_nodes(k)
      t_z = temp_90_to_125(z, tx, gx)
      m_z = mean_molecular_weight(z)
      g_z = gravity_m_per_s2(z)
      integral = integral + gl_weights(k) * (1000.0_r64 * m_z * g_z / (gas_constant_j_per_kmol_k * t_z))
    end do
    integral = integral * span
  end function integrate_hydrostatic_90_100

  pure subroutine integrate_species_100_125(z0, z1, tx, gx, masses, alphas, n0, nz)
    real(r64), intent(in) :: z0, z1, tx, gx, masses(5), alphas(5), n0(5)
    real(r64), intent(out) :: nz(5)
    real(r64) :: span, z, t_z, g_z, t_end, integral, inv_h
    integer :: k, i

    span = z1 - z0
    t_end = temp_90_to_125(z1, tx, gx)
    integral = 0.0_r64
    do k = 1, 8
      z = z0 + span * gl_nodes(k)
      t_z = temp_90_to_125(z, tx, gx)
      g_z = gravity_m_per_s2(z)
      integral = integral + gl_weights(k) * (1000.0_r64 * g_z / (gas_constant_j_per_kmol_k * t_z))
    end do
    integral = integral * span
    inv_h = temp_90_to_125(z0, tx, gx) / t_end
    do i = 1, 5
      nz(i) = n0(i) * (inv_h ** (1.0_r64 + alphas(i))) * exp(-masses(i) * integral)
    end do
  end subroutine integrate_species_100_125

  pure real(r64) function solar_declination_rad(days_since_j2000) result(dec)
    real(r64), intent(in) :: days_since_j2000
    real(r64) :: g, l0, lambda, eps
    g = (357.528_r64 + 0.9856003_r64 * days_since_j2000) * deg_to_rad
    l0 = (280.460_r64 + 0.9856474_r64 * days_since_j2000) * deg_to_rad
    lambda = l0 + (1.915_r64 * sin(g) + 0.020_r64 * sin(2.0_r64 * g)) * deg_to_rad
    eps = 23.439_r64 * deg_to_rad
    dec = asin(sin(eps) * sin(lambda))
  end function solar_declination_rad

  pure real(r64) function diurnal_exospheric_temp(tc, lat_rad, dec_rad, lst_hours) result(tl)
    real(r64), intent(in) :: tc, lat_rad, dec_rad, lst_hours
    real(r64), parameter :: beta_lag = -37.0_r64 * deg_to_rad
    real(r64), parameter :: p_amp = 6.0_r64 * deg_to_rad
    real(r64), parameter :: gamma_phase = 43.0_r64 * deg_to_rad
    real(r64), parameter :: r_diurnal = 0.30_r64
    real(r64), parameter :: m_exp = 2.2_r64
    real(r64), parameter :: n_exp = 3.0_r64
    real(r64) :: h_rad, eta, theta, tau, sin_m, cos_m, cos_half_tau

    h_rad = (lst_hours - 12.0_r64) * 15.0_r64 * deg_to_rad
    eta = 0.5_r64 * abs(lat_rad - dec_rad)
    theta = 0.5_r64 * abs(lat_rad + dec_rad)
    tau = h_rad + beta_lag + p_amp * sin(h_rad + gamma_phase)
    sin_m = sin(theta) ** m_exp
    cos_m = cos(eta) ** m_exp
    cos_half_tau = abs(cos(0.5_r64 * tau)) ** n_exp
    tl = tc * (1.0_r64 + r_diurnal * (sin_m + (cos_m - sin_m) * cos_half_tau))
  end function diurnal_exospheric_temp

  pure real(r64) function ap_to_kp(ap) result(kp)
    real(r64), intent(in) :: ap
    real(r64), parameter :: ap_tbl(28) = [ &
        0.0_r64,   2.0_r64,   3.0_r64,   4.0_r64,   5.0_r64,   6.0_r64,   7.0_r64, &
        9.0_r64,  12.0_r64,  15.0_r64,  18.0_r64,  22.0_r64,  27.0_r64,  32.0_r64, &
       39.0_r64,  48.0_r64,  56.0_r64,  67.0_r64,  80.0_r64,  94.0_r64, 111.0_r64, &
      132.0_r64, 154.0_r64, 179.0_r64, 207.0_r64, 236.0_r64, 300.0_r64, 400.0_r64 ]
    real(r64) :: ap_c, kp_low, kp_high
    integer :: i

    ap_c = min(max(ap, 0.0_r64), 400.0_r64)
    if (ap_c <= ap_tbl(1)) then
      kp = 0.0_r64
      return
    end if
    do i = 1, 27
      if (ap_c <= ap_tbl(i + 1)) then
        kp_low = real(i - 1, r64) / 3.0_r64
        kp_high = real(i, r64) / 3.0_r64
        kp = kp_low + (kp_high - kp_low) * (ap_c - ap_tbl(i)) / (ap_tbl(i + 1) - ap_tbl(i))
        return
      end if
    end do
    kp = 9.0_r64
  end function ap_to_kp

  pure real(r64) function semiannual_log10_density(z_km, year_frac) result(dlog10_sa)
    real(r64), intent(in) :: z_km, year_frac
    real(r64) :: z100, f_z, tau, g_t
    ! Jacchia (1971) Eq. (12)-(13)
    z100 = max(0.0_r64, z_km - 90.0_r64) / 100.0_r64
    f_z = (5.876e-7_r64 * (max(0.0_r64, z_km - 90.0_r64) ** 2.331_r64) + 0.06328_r64) * &
          exp(-0.002868_r64 * max(0.0_r64, z_km - 90.0_r64))
    tau = year_frac + 0.09544_r64 * ((0.5_r64 + 0.5_r64 * sin(two_pi * year_frac + 6.035_r64)) ** 1.65_r64 - 0.5_r64)
    g_t = 0.02835_r64 + (0.3817_r64 + 0.17829_r64 * sin(two_pi * tau + 4.137_r64)) * &
          sin(2.0_r64 * two_pi * tau + 4.259_r64)
    dlog10_sa = f_z * g_t
  end function semiannual_log10_density

  pure real(r64) function seasonal_latitudinal_log10_density(z_km, lat_rad, year_frac) result(dlog10_sl)
    real(r64), intent(in) :: z_km, lat_rad, year_frac
    real(r64) :: dz, s
    ! Jacchia (1971) Eq. (22)
    dz = max(0.0_r64, z_km - 90.0_r64)
    s = sin(lat_rad)
    dlog10_sl = 0.014_r64 * dz * exp(-0.0013_r64 * dz * dz) * &
                sin(two_pi * year_frac + 1.72_r64) * s * abs(s)
  end function seasonal_latitudinal_log10_density

end module apsis_jacchia_roberts
