! Closed-loop mixed-sensor Near-Earth GCRS OD test (RANGE + RANGE_RATE + RADEC + AZEL).
program test_apsis_mixed_near_earth
  use apsis_kinds, only: ik => i32, rk => r64
  use apsis_ksg, only: ksg_options_t, ksg_result_t, ksg_propagate_targets
  use apsis_near_earth, only: apsis_near_earth_accel, apsis_near_earth_load, apsis_near_earth_model_t
  use apsis_slr_od, only: run_apsis_slr_od_cli
  use apsis_obs_model, only: apsis_obs_eval_t, apsis_obs_t, apsis_station_t, eval_apsis_obs, &
      obs_frame_gcrs, obs_kind_azel, obs_kind_radec, obs_kind_range, obs_kind_range_rate, &
      prepare_obs_kinematics
  use apsis_time_service, only: calendar_result_t, tai_to_utc, time_conversion_result_t, &
      tt_to_tai, utc_to_calendar
  use apsis_time_types, only: epoch_t, make_epoch, time_scale_tt
  implicit none

  character(len=512) :: data_root = 'nextgen', work_dir = '.', eop_manifest, sta_path, obs_path, nml_path, out_prefix
  type(apsis_near_earth_model_t), target :: model
  type(apsis_station_t) :: sta(3)
  integer(ik), parameter :: n_ep = 24_ik
  type(apsis_obs_t) :: obs(4 * n_ep)
  type(apsis_obs_eval_t) :: ev
  real(rk) :: q_true(3), v_true(3), targets(4 * n_ep), a_sat(3), err_pos, err_vel, solved(6)
  type(ksg_options_t) :: ksg_opt
  type(ksg_result_t) :: ksg_res
  type(epoch_t) :: tt_i
  type(time_conversion_result_t) :: tai_i, utc_i
  type(calendar_result_t) :: cal
  integer(ik) :: i, j, idx, n_rows, u, st, ios
  character(len=512) :: line
  logical :: ok, exists

  if (command_argument_count() >= 1) call get_command_argument(1, data_root)
  if (command_argument_count() >= 2) call get_command_argument(2, work_dir)
  eop_manifest = trim(data_root) // '/experiments/droa_cislunar_forecast_20261104/eop/finals2000A.20260928.61340-61360.manifest'

  q_true = [-4.588709812715679e6_rk, 9.938783141021026e6_rk, 5.465064870093890e6_rk]
  v_true = [2.962691759184323e3_rk, -1.215398883392616e3_rk, 4.735224665098752e3_rk]
  call apsis_near_earth_load(model, data_root, eop_manifest, '2026-11-04T00:00:00.000', &
      406.965_rk, 0.282743338823_rk, 1.0_rk, 0.282743338823_rk, 30_ik, ok)
  if (.not. ok) error stop 'near-Earth model load failed'

  sta(1)%code = 'GRZL_SYN'; sta(1)%itrs = [4194426.35_rk, 1162693.92_rk, 4647246.60_rk]
  sta(2)%code = 'YAR2_SYN'; sta(2)%itrs = [-2389008.15_rk, 5043329.40_rk, -3078524.80_rk]
  sta(3)%code = '327_SYN';  sta(3)%itrs = [-2252108.069_rk, 4312467.381_rk, 4111981.710_rk]

  idx = 0_ik
  do i = 1_ik, n_ep
    do j = 1_ik, 4_ik
      idx = idx + 1_ik
      targets(idx) = real(i, rk) * 1800.0_rk
      tt_i = make_epoch(model%tt_start%jd%part1, model%tt_start%jd%part2 + targets(idx) / 86400.0_rk, time_scale_tt)
      tai_i = tt_to_tai(tt_i); utc_i = tai_to_utc(tai_i%epoch)
      cal = utc_to_calendar(utc_i%epoch, 3_ik)
      write(obs(idx)%utc, '(I4.4,"-",I2.2,"-",I2.2,"T",I2.2,":",I2.2,":",I2.2,".",I3.3)') &
          cal%year, cal%month, cal%day, cal%hour, cal%minute, cal%second, cal%fraction
      select case (j)
      case (1_ik)
        obs(idx)%kind = obs_kind_range; obs(idx)%station_idx = 1_ik; obs(idx)%two_way = .true.; obs(idx)%n_rows = 1_ik; obs(idx)%sigma = 0.05_rk
      case (2_ik)
        obs(idx)%kind = obs_kind_range_rate; obs(idx)%station_idx = 2_ik; obs(idx)%two_way = .true.; obs(idx)%n_rows = 1_ik
        obs(idx)%count_time_s = 10.0_rk; obs(idx)%sigma = 1.0e-3_rk
      case (3_ik)
        obs(idx)%kind = obs_kind_radec; obs(idx)%station_idx = 3_ik; obs(idx)%two_way = .false.; obs(idx)%is_gcrs = .true.
        obs(idx)%n_rows = 2_ik; obs(idx)%sigma = 0.5_rk
      case (4_ik)
        obs(idx)%kind = obs_kind_azel; obs(idx)%station_idx = 1_ik; obs(idx)%two_way = .false.; obs(idx)%n_rows = 2_ik
        obs(idx)%sigma = 0.5_rk
      end select
      obs(idx)%sta_itrs = sta(obs(idx)%station_idx)%itrs
    end do
  end do

  call prepare_obs_kinematics(obs, sta, obs_frame_gcrs, model%eop_table, model%ephemeris%value, model%tt_start, .true., n_rows)
  ksg_opt%step_seconds = 60.0_rk; ksg_opt%order = 14_ik; ksg_opt%compensated = .true.
  call ksg_propagate_targets(0.0_rk, q_true, v_true, obs%t_s, truth_cb, ksg_opt, ksg_res)
  if (.not. ksg_res%valid) then
    print '(A,I0)', 'ksg status=', ksg_res%status
    call apsis_near_earth_accel(model, 0.0_rk, q_true, v_true, a_sat, st)
    print '(A,I0)', 'accel status=', st
    error stop 'truth prop failed'
  end if

  sta_path = trim(work_dir) // '/ne_mixed_stations.csv'
  obs_path = trim(work_dir) // '/ne_mixed_obs.csv'
  nml_path = trim(work_dir) // '/ne_mixed_od.nml'
  out_prefix = trim(work_dir) // '/ne_mixed_fit'
  inquire(file=trim(out_prefix)//'.solution.json', exist=exists)
  if (exists) error stop 'clean work_dir required for test_apsis_mixed_near_earth'

  open(newunit=u, file=trim(sta_path), status='replace', action='write')
  write(u, '(A)') 'code,x_m,y_m,z_m,source'
  do i = 1_ik, 3_ik
    write(u, '(A,3(",",F16.4),",synthetic")') trim(sta(i)%code), sta(i)%itrs
  end do
  close(u)

  open(newunit=u, file=trim(obs_path), status='replace', action='write')
  write(u, '(A)') 'utc,type,station,value1,value2,sigma1,sigma2,convention,group,p,t,rh,wl,com,count_s'
  do i = 1_ik, size(obs, kind=ik)
    call apsis_near_earth_accel(model, obs(i)%t_s, ksg_res%target_positions(:, i), ksg_res%target_velocities(:, i), a_sat, st)
    call eval_apsis_obs(obs(i), obs_frame_gcrs, model%eop_table, model%ephemeris%value, model%earth_gm, &
        ksg_res%target_positions(:, i), ksg_res%target_velocities(:, i), a_sat, ev)
    select case (obs(i)%kind)
    case (obs_kind_range)
      write(u, '(A,",RANGE,",A,",",ES24.16E3,",,",F6.2,",,two-way,r1,,,,,,")') trim(obs(i)%utc), trim(sta(obs(i)%station_idx)%code), ev%computed(1), obs(i)%sigma(1)
    case (obs_kind_range_rate)
      write(u, '(A,",RANGE_RATE,",A,",",ES24.16E3,",,",ES10.2,", ,two-way,rr1,,,,,,",F6.2)') trim(obs(i)%utc), trim(sta(obs(i)%station_idx)%code), ev%computed(1), obs(i)%sigma(1), obs(i)%count_time_s
    case (obs_kind_radec)
      write(u, '(A,",RADEC,",A,4(",",ES24.16E3),",gcrs,opt1,,,,,,")') trim(obs(i)%utc), trim(sta(obs(i)%station_idx)%code), ev%computed(1), ev%computed(2), obs(i)%sigma(1), obs(i)%sigma(2)
    case (obs_kind_azel)
      write(u, '(A,",AZEL,",A,4(",",ES24.16E3),",topocentric,az1,,,,,,")') trim(obs(i)%utc), trim(sta(obs(i)%station_idx)%code), ev%computed(1), ev%computed(2), obs(i)%sigma(1), obs(i)%sigma(2)
    end select
  end do
  close(u)

  open(newunit=u, file=trim(nml_path), status='replace', action='write')
  write(u, '(A)') '&near_earth_od'
  write(u, '(A)') " epoch_utc='2026-11-04T00:00:00.000'"
  write(u, '(A,6(ES24.16E3,A))') ' state=', q_true(1)+500.0_rk, ', ', q_true(2)-500.0_rk, ', ', q_true(3)+300.0_rk, &
      ', ', v_true(1)+0.2_rk, ', ', v_true(2)-0.2_rk, ', ', v_true(3)+0.1_rk, ''
  write(u, '(A)') " eop_manifest='" // trim(eop_manifest) // "'"
  write(u, '(A)') " station_csv='" // trim(sta_path) // "'"
  write(u, '(A)') " observation_csv='" // trim(obs_path) // "'"
  write(u, '(A)') ' gravity_degree=30'
  write(u, '(A)') ' estimate_rtn=.false.'
  write(u, '(A)') ' forecast_days=0.1'
  write(u, '(A)') ' output_step_seconds=3600.0'
  write(u, '(A)') '/'
  close(u)

  call run_apsis_slr_od_cli(nml_path, out_prefix, data_root)
  open(newunit=u, file=trim(out_prefix)//'.solution.json', status='old', action='read')
  do
    read(u, '(A)', iostat=ios) line
    if (ios /= 0) exit
    if (index(line, '"state": [') > 0) then
      read(line(index(line, '[') + 1:index(line, ']') - 1), *) solved
      exit
    end if
  end do
  close(u)
  err_pos = norm2(solved(1:3) - q_true)
  err_vel = norm2(solved(4:6) - v_true)
  print '(A,ES10.3,A,ES10.3)', 'Mixed near-Earth OD recovered pos_err_m=', err_pos, ' vel_err_m_s=', err_vel
  if (err_pos > 1.0e-2_rk .or. err_vel > 1.0e-5_rk) error stop 'mixed near-Earth OD recovery failed'
  print '(A)', 'PASS test_apsis_mixed_near_earth'

contains
  subroutine truth_cb(time, position, velocity, acceleration, status)
    real(rk), intent(in) :: time, position(:), velocity(:)
    real(rk), intent(out) :: acceleration(:)
    integer(ik), intent(out) :: status
    call apsis_near_earth_accel(model, time, position(1:3), velocity(1:3), acceleration(1:3), status)
  end subroutine truth_cb
end program test_apsis_mixed_near_earth
