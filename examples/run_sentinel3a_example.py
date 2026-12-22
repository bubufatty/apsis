"""Self-contained Sentinel-3A 2026-05-20 POD + 6-day causal forecast example inside apsis."""
import argparse
import datetime
import hashlib
import os
import pathlib
import subprocess


def prepare_example(repo_root: pathlib.Path, work_dir: pathlib.Path):
    data_s3a = repo_root / "test" / "data" / "sentinel3a"
    leap_man = repo_root / "data" / "time" / "Leap_Second.manifest"
    poe_prep = repo_root / "tools" / "prepare_sentinel3a_poe.py"
    att_prep = repo_root / "tools" / "prepare_sentinel3a_attitude.py"
    poe_exp = repo_root / "tools" / "export_poe_validation_reference.exe"

    work_dir.mkdir(parents=True, exist_ok=True)

    # 1. Decimate 30s RINEX3 -> 120s (preserving full header through END OF HEADER)
    obs_in = (data_s3a / "2026-05-20" / "prepared_pod_23h_30s" / "s3a_gnss_30s.obs").read_text().splitlines()
    idx = next(i for i, line in enumerate(obs_in) if "END OF HEADER" in line)
    obs_out_lines = obs_in[: idx + 1]
    ep_i, keep = -1, False
    for line in obs_in[idx + 1 :]:
        if line.startswith(">"):
            ep_i += 1
            keep = (ep_i % 4 == 0)
        if keep:
            obs_out_lines.append(line)
    obs_path = work_dir / "s3a_20260520_120s.obs"
    obs_path.write_text("\n".join(obs_out_lines) + "\n", encoding="utf-8")

    # 2. Extract 24h measured attitude quaternion table (30s GPS cadence)
    proqua = next((data_s3a / "2026-05-20" / "attitude").glob("*.DBL"))
    att_path = work_dir / "s3a_20260520_att_30s.txt"
    subprocess.run(
        [
            "python", str(att_prep),
            "--spacecraft", "S3A",
            "--proqua", str(proqua),
            "--start-gps", "2026-05-20T00:00:00",
            "--duration-s", "86400",
            "--cadence-s", "30",
            "--output", str(att_path),
            "--receipt", str(work_dir / "s3a_20260520_att.json"),
        ],
        check=True,
    )

    # 3. Causal GFZ driver slice (cutoff 2026-05-21T00:00Z = MJD 61181.0, persisted to MJD 61189.0)
    drv_dir = work_dir / "drivers"
    drv_dir.mkdir(exist_ok=True)
    src_drv = (data_s3a / "2026-05-20" / "atmosphere" / "gfz_20260520.series").read_text().splitlines()
    hdr_drv = [l for l in src_drv if not l.strip() or l.startswith("#")]
    rows_drv = [l for l in src_drv if l.strip() and not l.startswith("#") and float(l.split()[0]) <= 61181.0 + 1e-9]
    last_parts = rows_drv[-1].split()
    mjd_cur = float(last_parts[0])
    while mjd_cur < 61189.0 - 1e-9:
        mjd_cur += 0.125
        rows_drv.append(f"{mjd_cur:.9f} " + " ".join(last_parts[1:]))
    drv_bytes = ("\n".join(hdr_drv + rows_drv) + "\n").encode("utf-8")
    (drv_dir / "gfz_s3a_20260520_causal.series").write_bytes(drv_bytes)
    drv_sha = hashlib.sha256(drv_bytes).hexdigest().upper()
    man_in = (data_s3a / "2026-05-20" / "atmosphere" / "gfz_20260520.manifest").read_text().splitlines()
    man_out = []
    for l in man_in:
        if l.startswith("source_filename="):
            man_out.append("source_filename=gfz_s3a_20260520_causal.series")
        elif l.startswith("release="):
            man_out.append("release=GFZ 2026-09-12 snapshot (causal cutoff 2026-05-21T00:00Z)")
        elif l.startswith("sha256="):
            man_out.append(f"sha256={drv_sha}")
        elif l.startswith("byte_size="):
            man_out.append(f"byte_size={len(drv_bytes)}")
        elif l.startswith("record_count="):
            man_out.append(f"record_count={len(rows_drv)}")
        else:
            man_out.append(l)
    drv_man = drv_dir / "gfz_s3a_20260520_causal.manifest"
    drv_man.write_bytes(("\n".join(man_out) + "\n").encode("utf-8"))

    # 4. EOP C04 slice covering MJD 61178..61189
    eop_dir = work_dir / "eop"
    eop_dir.mkdir(exist_ok=True)
    eop_tmpl = (data_s3a / "2026-05-20" / "eop" / "eopc04_matched.txt").read_text().splitlines()
    eop_hdr = [l for l in eop_tmpl if not l.strip() or l.startswith("#")]
    eop_raw = (data_s3a / "2026-05-20" / "eop" / "raw" / "eopc04_20u24.1962-now").read_text().splitlines()
    eop_rows = []
    for l in eop_raw:
        if not l.strip() or l.startswith("#"):
            continue
        p = l.split()
        if len(p) >= 5:
            try:
                mjd = float(p[4])
            except ValueError:
                continue
            if 61178.0 <= mjd <= 61189.0:
                eop_rows.append(l)
    eop_bytes = ("\n".join(eop_hdr + eop_rows) + "\n").encode("utf-8")
    (eop_dir / "eopc04_matched.txt").write_bytes(eop_bytes)
    eop_sha = hashlib.sha256(eop_bytes).hexdigest().upper()
    eop_man_in = (data_s3a / "2026-05-20" / "eop" / "eopc04_matched.manifest").read_text().splitlines()
    eop_man_out = []
    for l in eop_man_in:
        if l.startswith("byte_size="):
            eop_man_out.append(f"byte_size={len(eop_bytes)}")
        elif l.startswith("sha256="):
            eop_man_out.append(f"sha256={eop_sha}")
        elif l.startswith("valid_from_mjd="):
            eop_man_out.append("valid_from_mjd=61178.0")
        elif l.startswith("valid_until_mjd="):
            eop_man_out.append("valid_until_mjd=61189.0")
        else:
            eop_man_out.append(l)
    eop_man = eop_dir / "eopc04_matched.manifest"
    eop_man.write_bytes(("\n".join(eop_man_out) + "\n").encode("utf-8"))

    # 5. Export 7-day POE reference (2026-05-20..26) to GCRS TT for offline verification
    ef_rows = []
    for k in range(7):
        day = (datetime.date(2026, 5, 20) + datetime.timedelta(days=k)).isoformat()
        poe_file = next((data_s3a / day / "truth" / "poe").glob("*.EOF"))
        day_txt = work_dir / f"s3a_poe_{day.replace('-', '')}_120s.txt"
        subprocess.run(
            [
                "python", str(poe_prep),
                "--spacecraft", "S3A",
                "--source", str(poe_file),
                "--output", str(day_txt),
                "--receipt", str(work_dir / f"s3a_poe_{day.replace('-', '')}.json"),
                "--start-gps", f"{day}T00:00:00",
                "--duration-s", "86400",
                "--cadence-s", "120",
            ],
            check=True,
        )
        for l in day_txt.read_text().splitlines():
            if l.strip() and not l.startswith("#"):
                ef_rows.append(l)
    ef_path = work_dir / "s3a_poe_20260520_26_ef.txt"
    ef_path.write_text("# merged 2026-05-20..26 120s\n" + "\n".join(ef_rows) + "\n", encoding="utf-8")
    gcrs_csv = work_dir / "s3a_poe_20260520_26_gcrs_tt.csv"
    if gcrs_csv.exists():
        gcrs_csv.unlink()
    subprocess.run([str(poe_exp), str(ef_path), str(eop_man), str(leap_man), str(gcrs_csv)], check=True)

    first_row = next(l for l in gcrs_csv.read_text().splitlines() if l.strip() and not l.startswith("#") and not l.startswith("epoch_tt")).split(",")
    state_str = ", ".join(f"{float(x):.6f}" for x in first_row[2:8])

    # 6. Write runnable &near_earth_od namelist (pure physical Cd + Cr, Sentman GSI, no RTN)
    nml_path = work_dir / "s3a_20260520_sentman.nml"
    nml_content = f"""&near_earth_od
  epoch_utc = '2026-05-19T23:59:42.000Z'
  state = {state_str}
  forecast_days = 6.0
  output_step_seconds = 120.0
  eop_manifest = '{eop_man.as_posix()}'
  gnss_rinex_file = '{obs_path.as_posix()}'
  gnss_sp3_file = '{(data_s3a / "2026-05-20" / "navigation" / "IGS0OPSFIN_20261400000_01D_15M_ORB.SP3").as_posix()}'
  gnss_clk_file = '{(data_s3a / "2026-05-20" / "navigation" / "IGS0OPSFIN_20261400000_01D_30S_CLK.CLK").as_posix()}'
  gnss_antex_file = '{(data_s3a / "2026-05-20" / "navigation" / "igs20_2417.atx").as_posix()}'
  gnss_rx_antex_file = '{(repo_root / "test" / "data" / "sentinel3_common" / "sen20_2412.atx").as_posix()}'
  gnss_rx_antenna_type = 'SEN-3A-GPSB'
  gnss_rx_x_body = 0.0, 1.0, 0.0
  gnss_rx_y_body = 1.0, 0.0, 0.0
  gnss_rx_z_body = 0.0, 0.0, -1.0
  gnss_ionosphere_free = .true.
  gnss_use_doppler = .false.
  gnss_phase_windup = .true.
  gnss_sigma_pr_m = 1.0
  gnss_sigma_cp_m = 0.01
  gnss_clock_mode = 'epoch'
  estimate_gnss_amb = .true.
  mass_kg = 1094.279
  srp_area_m2 = 10.5
  reflectivity = 1.0
  erp_area_m2 = 6.10
  drag_area_m2 = 5.5
  drag_coefficient = 2.2
  srp_shape_model_id = 'SENTINEL-3A-MONTENBRUCK-2018-TABLE2-6PLUS2-VISIBLE'
  drag_shape_model_id = 'SENTINEL-3A-SENTMAN-6PLUS2-V1'
  attitude_series_path = '{att_path.as_posix()}'
  antenna_body_offset_m = 1.36500, -0.01400, -0.80400
  include_drag = .true.
  estimate_cd = .true.
  estimate_cr = .true.
  estimate_rtn = .false.
  atmos_dir = '{(repo_root / "extern" / "nrlmsis21").as_posix()}'
  atmos_driver_manifest = '{drv_man.as_posix()}'
  gravity_degree = 90
  max_iterations = 10
/
"""
    nml_path.write_text(nml_content, encoding="utf-8")
    return nml_path, gcrs_csv


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work-dir", default="build/example_s3a_20260520")
    parser.add_argument("--apsis-exe", default="")
    parser.add_argument("--skip-run", action="store_true")
    args = parser.parse_args()

    repo_root = pathlib.Path(__file__).resolve().parents[1]
    work_dir = pathlib.Path(args.work_dir)
    if not work_dir.is_absolute():
        work_dir = (repo_root / work_dir).resolve()

    nml_path, gcrs_csv = prepare_example(repo_root, work_dir)
    print(f"Prepared example config: {nml_path}")
    print(f"Prepared GCRS TT POE reference: {gcrs_csv}")

    if args.skip_run:
        return

    exe_name = "apsis.exe" if os.name == "nt" else "apsis"
    apsis_exe = pathlib.Path(args.apsis_exe) if args.apsis_exe else (repo_root / "build" / "apsis_gfortran" / exe_name)
    run_receipt = repo_root / "tools" / "run_with_receipt.py"
    eval_py = repo_root / "examples" / "eval_orbit_vs_poe.py"
    out_dir = work_dir / "run_001"
    subprocess.run(
        [
            "python", str(run_receipt),
            "--output", str(out_dir),
            "--input", str(nml_path),
            "--", str(apsis_exe),
            "--od", str(nml_path),
            "--output", str(out_dir / "fit"),
            "--data-root", str(repo_root),
        ],
        check=True,
    )
    subprocess.run(
        ["python", str(eval_py), str(gcrs_csv), str(out_dir / "fit.orbit.csv"), str(out_dir / "fit.forecast.csv")],
        check=True,
    )


if __name__ == "__main__":
    main()
