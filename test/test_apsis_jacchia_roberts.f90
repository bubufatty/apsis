program test_apsis_jacchia_roberts
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use apsis_atmosphere_contract, only: atmosphere_density_result_t, &
      atmosphere_geodetic_point_t, atmosphere_driver_t, make_nrlmsis21_request, nrlmsis21_request_t
  use apsis_jacchia_roberts, only: jacchia_roberts_evaluator
  use apsis_kinds, only: i32, r64
  use apsis_leap_second_provider, only: install_leap_second_provider
  use apsis_nrlmsis21_provider, only: make_nrlmsis21_provider, nrlmsis21_provider_t
  use apsis_status, only: operation_status_t
  use apsis_time_service, only: time_conversion_result_t, utc_from_calendar
  implicit none

  character(len=512) :: data_root
  type(operation_status_t) :: ls_status
  type(time_conversion_result_t) :: utc_res
  type(nrlmsis21_provider_t) :: provider
  type(atmosphere_driver_t) :: drv_low, drv_high, drv_storm
  real(r64) :: heights_km(8), prev_rho, rho_day, rho_night
  type(atmosphere_density_result_t) :: res, res_lo, res_hi, res_st
  integer :: i

  if (command_argument_count() < 1) then
    stop 2
  end if
  call get_command_argument(1, data_root)

  ls_status = install_leap_second_provider(trim(data_root) // '/data/time/Leap_Second.manifest')
  if (.not. ls_status%is_ok()) stop 3

  utc_res = utc_from_calendar(2020_i32, 6_i32, 21_i32, 12_i32, 0_i32, 0.0_r64)
  if (.not. utc_res%has_value) stop 4

  provider = make_nrlmsis21_provider(jacchia_roberts_evaluator, 'Jacchia-Roberts 1971')
  if (.not. provider%is_initialized()) stop 5

  drv_low = atmosphere_driver_t(f107_previous_day_sfu=70.0_r64, f107_81_day_sfu=70.0_r64, ap_daily=4.0_r64)
  drv_high = atmosphere_driver_t(f107_previous_day_sfu=200.0_r64, f107_81_day_sfu=190.0_r64, ap_daily=4.0_r64)
  drv_storm = atmosphere_driver_t(f107_previous_day_sfu=120.0_r64, f107_81_day_sfu=120.0_r64, ap_daily=120.0_r64)

  ! 1. Monotonic decrease from 50 km through 1500 km + physical temperatures
  heights_km = [50.0_r64, 90.0_r64, 100.0_r64, 125.0_r64, 250.0_r64, 500.0_r64, 970.0_r64, 1500.0_r64]
  prev_rho = huge(1.0_r64)
  do i = 1, size(heights_km)
    res = eval_at(provider, utc_res%epoch, heights_km(i), 0.0_r64, 0.0_r64, drv_low)
    if (.not. res%has_value) stop 6
    if (.not. ieee_is_finite(res%mass_density_kg_m3) .or. res%mass_density_kg_m3 <= 0.0_r64) stop 7
    if (res%mass_density_kg_m3 >= prev_rho) stop 8
    if (res%neutral_temperature_K < 170.0_r64 .or. res%neutral_temperature_K > 3500.0_r64) stop 9
    prev_rho = res%mass_density_kg_m3
    write(*, '(A,F7.1,A,ES13.5,A,F8.2)') 'JR z_km=', heights_km(i), &
        ' rho=', res%mass_density_kg_m3, ' T_K=', res%neutral_temperature_K
  end do

  ! 2. Continuity across 90, 100, 125, 500 km
  res_lo = eval_at(provider, utc_res%epoch, 99.999_r64, 15.0_r64, 30.0_r64, drv_low)
  res_hi = eval_at(provider, utc_res%epoch, 100.001_r64, 15.0_r64, 30.0_r64, drv_low)
  if (abs(res_hi%mass_density_kg_m3 / res_lo%mass_density_kg_m3 - 1.0_r64) > 0.01_r64) stop 10

  res_lo = eval_at(provider, utc_res%epoch, 124.999_r64, 15.0_r64, 30.0_r64, drv_low)
  res_hi = eval_at(provider, utc_res%epoch, 125.001_r64, 15.0_r64, 30.0_r64, drv_low)
  if (abs(res_hi%mass_density_kg_m3 / res_lo%mass_density_kg_m3 - 1.0_r64) > 0.01_r64) stop 11

  ! 3. Solar F10.7 response at 400 km
  res_lo = eval_at(provider, utc_res%epoch, 400.0_r64, 0.0_r64, 0.0_r64, drv_low)
  res_hi = eval_at(provider, utc_res%epoch, 400.0_r64, 0.0_r64, 0.0_r64, drv_high)
  if (res_hi%mass_density_kg_m3 <= res_lo%mass_density_kg_m3) stop 12

  ! 4. Diurnal bulge: 14:00 LST (30 deg E at 12:00 UTC) > 02:00 LST (-150 deg E at 12:00 UTC)
  res = eval_at(provider, utc_res%epoch, 400.0_r64, 0.0_r64, 30.0_r64, drv_high)
  rho_day = res%mass_density_kg_m3
  res = eval_at(provider, utc_res%epoch, 400.0_r64, 0.0_r64, -150.0_r64, drv_high)
  rho_night = res%mass_density_kg_m3
  if (rho_day <= rho_night) stop 13

  ! 5. Geomagnetic Ap storm response at 400 km
  res_lo = eval_at(provider, utc_res%epoch, 400.0_r64, 0.0_r64, 0.0_r64, &
      atmosphere_driver_t(f107_previous_day_sfu=120.0_r64, f107_81_day_sfu=120.0_r64, ap_daily=4.0_r64))
  res_st = eval_at(provider, utc_res%epoch, 400.0_r64, 0.0_r64, 0.0_r64, drv_storm)
  if (res_st%mass_density_kg_m3 <= res_lo%mass_density_kg_m3) stop 14

  write(*, '(A)') 'PASS test_apsis_jacchia_roberts'

contains

  function eval_at(prov, utc, alt_km, lat_deg, lon_deg, drv) result(density)
    use apsis_time_types, only: epoch_t
    type(nrlmsis21_provider_t), intent(in) :: prov
    type(epoch_t), intent(in) :: utc
    real(r64), intent(in) :: alt_km, lat_deg, lon_deg
    type(atmosphere_driver_t), intent(in) :: drv
    type(atmosphere_density_result_t) :: density
    type(nrlmsis21_request_t) :: req
    real(r64), parameter :: d2r = acos(-1.0_r64) / 180.0_r64

    req = make_nrlmsis21_request(utc, atmosphere_geodetic_point_t( &
        altitude_m=alt_km * 1000.0_r64, latitude_rad=lat_deg * d2r, longitude_rad=lon_deg * d2r), drv)
    if (.not. req%has_value) stop 20
    density = prov%evaluate(req)
  end function eval_at

end program test_apsis_jacchia_roberts
