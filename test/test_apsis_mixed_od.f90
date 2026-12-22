! Closed-loop mixed-sensor Cislunar OD test (RANGE + RANGE_RATE + RADEC + AZEL).
program test_apsis_mixed_od
  use apsis_kinds, only: ik => i32, rk => r64
  use apsis_ksg, only: ksg_options_t, ksg_result_t, ksg_propagate_targets, ksg_status_ok
  use apsis_cislunar, only: apsis_cislunar_accel, apsis_cislunar_load, apsis_cislunar_model_t
  use apsis_cislunar_od, only: run_apsis_cislunar_od_cli
  use apsis_obs_model, only: apsis_obs_eval_t, apsis_obs_t, apsis_station_t, eval_apsis_obs, &
      obs_frame_bcrs_rel, obs_kind_azel, obs_kind_radec, obs_kind_range, obs_kind_range_rate, &
      prepare_obs_kinematics
  use apsis_time_service, only: calendar_result_t, tai_to_utc, time_conversion_result_t, &
      tt_to_tai, tdb_to_tt_geocentric, utc_to_calendar
  use apsis_time_types, only: epoch_t, make_epoch, time_scale_tdb
  implicit none

  character(len=512) :: data_root = 'nextgen', work_dir = '.', eop_manifest, sta_path, obs_path, nml_path, out_prefix
  type(apsis_cislunar_model_t), target :: model
  type(apsis_station_t) :: sta(3)
  integer(ik), parameter :: n_ep = 32_ik
  type(apsis_obs_t) :: obs(4 * n_ep)
  type(apsis_obs_eval_t) :: ev
  real(rk) :: q_true(3), v_true(3), targets(4 * n_ep), a_sat(3), err_pos, err_vel
  real(rk) :: solved(7)
  type(ksg_options_t) :: ksg_opt
  type(ksg_result_t) :: ksg_res
  type(epoch_t) :: tdb_i
  type(time_conversion_result_t) :: tt_i, tai_i, utc_i
  type(calendar_result_t) :: cal
  integer(ik) :: i, j, idx, n_rows, u, st, ios
  character(len=512) :: line
  logical :: ok, exists

  if (command_argument_count() >= 1) call get_command_argument(1, data_root)
  if (command_argument_count() >= 2) call get_command_argument(2, work_dir)
  eop_manifest = trim(data_root) // '/experiments/droa_cislunar_forecast_20261104/eop/finals2000A.20260928.61340-61360.manifest'

  q_true = [-3.920459475146586e8_rk, 1.793803167255402e8_rk, 8.545332451169872e7_rk]
  v_true = [-2.270392992466870e2_rk, -6.329862570770836e2_rk, -3.629161766011994e2_rk]
  call apsis_cislunar_load(model, data_root, 'DE430', eop_manifest, '2026-11-04T00:00:00.000', &
      .true., 1.583101629257081e-2_rk, ok)
  if (.not. ok) error stop 'model load failed'

  sta(1)%code = 'KASHI_SYN'; sta(1)%itrs = [-1294575.46_rk, 4634873.59_rk, 4171506.35_rk]
  sta(2)%code = 'JIAMUSI_SYN'; sta(2)%itrs = [-3023202.04_rk, 3550469.72_rk, 4399726.15_rk]
  sta(3)%code = '327'; sta(3)%itrs = [-2252108.069_rk, 4312467.381_rk, 4111981.710_rk]

  idx = 0_ik
  do i = 1_ik, n_ep
    do j = 1_ik, 4_ik
      idx = idx + 1_ik
      targets(idx) = real(i, rk) * 5400.0_rk
      tdb_i = make_epoch(model%tdb_start%jd%part1, model%tdb_start%jd%part2 + targets(idx) / 86400.0_rk, time_scale_tdb)
      tt_i = tdb_to_tt_geocentric(tdb_i); tai_i = tt_to_tai(tt_i%epoch); utc_i = tai_to_utc(tai_i%epoch)
      cal = utc_to_calendar(utc_i%epoch, 3_ik)
      write(obs(idx)%utc, '(I4.4,"-",I2.2,"-",I2.2,"T",I2.2,":",I2.2,":",I2.2,".",I3.3)') &
          cal%year, cal%month, cal%day, cal%hour, cal%minute, cal%second, cal%fraction
      select case (j)
      case (1_ik)
        obs(idx)%kind = obs_kind_range; obs(idx)%station_idx = 1_ik; obs(idx)%two_way = .true.; obs(idx)%n_rows = 1_ik; obs(idx)%sigma = 1.0_rk
      case (2_ik)
        obs(idx)%kind = obs_kind_range_rate; obs(idx)%station_idx = 2_ik; obs(idx)%two_way = .true.; obs(idx)%n_rows = 1_ik
        obs(idx)%count_time_s = 10.0_rk; obs(idx)%sigma = 1.0e-3_rk
      case (3_ik)
        obs(idx)%kind = obs_kind_radec; obs(idx)%station_idx = 3_ik; obs(idx)%two_way = .false.; obs(idx)%is_gcrs = .false.
        obs(idx)%n_rows = 2_ik; obs(idx)%sigma = 0.5_rk
      case (4_ik)
        obs(idx)%kind = obs_kind_azel; obs(idx)%station_idx = 1_ik; obs(idx)%two_way = .false.; obs(idx)%n_rows = 2_ik
        obs(idx)%sigma = 0.5_rk
      end select
      obs(idx)%sta_itrs = sta(obs(idx)%station_idx)%itrs
    end do
  end do

  call prepare_obs_kinematics(obs, sta, obs_frame_bcrs_rel, model%eop%table, model%ephemeris%value, model%tdb_start, .false., n_rows)
  ksg_opt%step_seconds = 60.0_rk; ksg_opt%order = 14_ik; ksg_opt%compensated = .true.
  call ksg_propagate_targets(0.0_rk, q_true, v_true, obs%t_s, truth_cb, ksg_opt, ksg_res)
  if (.not. ksg_res%valid) error stop 'truth prop failed'

  sta_path = trim(work_dir) // '/mixed_stations.csv'
  obs_path = trim(work_dir) // '/mixed_obs.csv'
  nml_path = trim(work_dir) // '/mixed_od.nml'
  out_prefix = trim(work_dir) // '/mixed_fit'
  inquire(file=trim(out_prefix)//'.solution.json', exist=exists)
  if (exists) error stop 'clean work_dir required for test_apsis_mixed_od'

  open(newunit=u, file=trim(sta_path), status='replace', action='write')
  write(u, '(A)') 'code,x_m,y_m,z_m,source'
  do i = 1_ik, 3_ik
    write(u, '(A,3(",",F16.4),",synthetic")') trim(sta(i)%code), sta(i)%itrs
  end do
  close(u)

  open(newunit=u, file=trim(obs_path), status='replace', action='write')
  write(u, '(A)') 'utc,type,station,value1,value2,sigma1,sigma2,convention,group,p,t,rh,wl,com,count_s'
  do i = 1_ik, size(obs, kind=ik)
    call apsis_cislunar_accel(model, obs(i)%t_s, ksg_res%target_positions(:, i), ksg_res%target_velocities(:, i), a_sat, st)
    call eval_apsis_obs(obs(i), obs_frame_bcrs_rel, model%eop%table, model%ephemeris%value, model%earth_gm, &
        ksg_res%target_positions(:, i), ksg_res%target_velocities(:, i), a_sat, ev)
    select case (obs(i)%kind)
    case (obs_kind_range)
      write(u, '(A,",RANGE,",A,",",ES24.16E3,",,",F6.2,",,two-way,r1,,,,,,")') trim(obs(i)%utc), trim(sta(obs(i)%station_idx)%code), ev%computed(1), obs(i)%sigma(1)
    case (obs_kind_range_rate)
      write(u, '(A,",RANGE_RATE,",A,",",ES24.16E3,",,",ES10.2,", ,two-way,rr1,,,,,,",F6.2)') trim(obs(i)%utc), trim(sta(obs(i)%station_idx)%code), ev%computed(1), obs(i)%sigma(1), obs(i)%count_time_s
    case (obs_kind_radec)
      write(u, '(A,",RADEC,",A,4(",",ES24.16E3),",astrometric,opt1,,,,,,")') trim(obs(i)%utc), trim(sta(obs(i)%station_idx)%code), ev%computed(1), ev%computed(2), obs(i)%sigma(1), obs(i)%sigma(2)
    case (obs_kind_azel)
      write(u, '(A,",AZEL,",A,4(",",ES24.16E3),",topocentric,az1,,,,,,")') trim(obs(i)%utc), trim(sta(obs(i)%station_idx)%code), ev%computed(1), ev%computed(2), obs(i)%sigma(1), obs(i)%sigma(2)
    end select
  end do
  close(u)

  open(newunit=u, file=trim(nml_path), status='replace', action='write')
  write(u, '(A)') '&cislunar_od'
  write(u, '(A)') " epoch_utc='2026-11-04T00:00:00.000'"
  write(u, '(A)') " state_frame='EARTH_RELATIVE_BCRS'"
  write(u, '(A,6(ES24.16E3,A))') ' state=', q_true(1)+5000.0_rk, ', ', q_true(2)-5000.0_rk, ', ', q_true(3)+3000.0_rk, &
      ', ', v_true(1)+0.5_rk, ', ', v_true(2)-0.5_rk, ', ', v_true(3)+0.3_rk, ''
  write(u, '(A)') " ephemeris='DE430'"
  write(u, '(A)') " srp_mode='cannonball'"
  write(u, '(A)') ' srp_area_to_mass_m2_per_kg=1.58310162925708077e-02'
  write(u, '(A)') ' srp_reflectivity=1.0'
  write(u, '(A)') " eop_manifest='" // trim(eop_manifest) // "'"
  write(u, '(A)') " initial_state_source='mixed test'"
  write(u, '(A)') " initial_state_cutoff_utc='2026-11-04T00:00:00.000'"
  write(u, '(A)') " observation_file='" // trim(obs_path) // "'"
  write(u, '(A)') " station_file='" // trim(sta_path) // "'"
  write(u, '(A)') ' forecast_days=0.1'
  write(u, '(A)') ' output_step_seconds=3600.0'
  write(u, '(A)') '/'
  close(u)

  call run_apsis_cislunar_od_cli(nml_path, out_prefix, data_root)
  open(newunit=u, file=trim(out_prefix)//'.solution.json', status='old', action='read')
  do
    read(u, '(A)', iostat=ios) line
    if (ios /= 0) exit
    if (index(line, '"parameters": [') > 0) then
      read(line(index(line, '[') + 1:index(line, ']') - 1), *) solved
      exit
    end if
  end do
  close(u)
  err_pos = norm2(solved(1:3) - q_true)
  err_vel = norm2(solved(4:6) - v_true)
  print '(A,ES10.3,A,ES10.3)', 'Mixed cislunar OD recovered pos_err_m=', err_pos, ' vel_err_m_s=', err_vel
  if (err_pos > 1.0e-2_rk .or. err_vel > 1.0e-5_rk) error stop 'mixed OD recovery failed'
  print '(A)', 'PASS test_apsis_mixed_od'

contains
  subroutine truth_cb(time, position, velocity, acceleration, status)
    real(rk), intent(in) :: time, position(:), velocity(:)
    real(rk), intent(out) :: acceleration(:)
    integer(ik), intent(out) :: status
    call apsis_cislunar_accel(model, time, position(1:3), velocity(1:3), acceleration(1:3), status)
  end subroutine truth_cb
end program test_apsis_mixed_od
