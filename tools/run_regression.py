"""Run the full compiled Apsis Fortran test suite cleanly from any working tree."""
import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile


def resolve_data_root(explicit):
    if explicit:
        return Path(explicit).resolve()
    env = os.environ.get("APSIS_DATA_ROOT")
    if env:
        return Path(env).resolve()
    repo_root = Path(__file__).resolve().parents[1]
    for candidate in (
        repo_root,
        repo_root / "data",
    ):
        if (candidate / "data" / "time" / "Leap_Second.manifest").exists():
            return candidate.resolve()
    return repo_root


def run_test(name, cmd, cwd):
    print(f"=== Running {name}: {' '.join(cmd)} ===")
    proc = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True, check=False)
    if proc.stdout:
        print(proc.stdout.rstrip())
    if proc.stderr:
        print(proc.stderr.rstrip(), file=sys.stderr)
    if proc.returncode != 0:
        raise RuntimeError(f"{name} failed with exit code {proc.returncode}")
    if "FAIL" in proc.stdout or "FAIL" in proc.stderr:
        raise RuntimeError(f"{name} reported FAIL")
    if "PASS" not in proc.stdout:
        raise RuntimeError(f"{name} did not report PASS")
    print(f"[OK] {name}\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build-dir", default=str(Path(__file__).resolve().parents[1] / "build" / "apsis_gfortran"))
    parser.add_argument("--data-root", help="Root directory containing data/time/Leap_Second.manifest, extern/de430, etc.")
    parser.add_argument("--keep-temp", action="store_true")
    args = parser.parse_args()

    build_dir = Path(args.build_dir).resolve()
    data_root = resolve_data_root(args.data_root)
    if not (data_root / "data" / "time" / "Leap_Second.manifest").exists():
        print(f"ERROR: invalid --data-root ({data_root}): missing data/time/Leap_Second.manifest", file=sys.stderr)
        return 2

    work_dir = Path(tempfile.mkdtemp(prefix="apsis_reg_"))
    try:
        (work_dir / "cislunar").mkdir()
        (work_dir / "near_earth").mkdir()
        (work_dir / "rvg").mkdir()

        exe_suffix = ".exe" if os.name == "nt" else ""
        tests = [
            ("test_apsis_ksg", [str(build_dir / f"test_apsis_ksg{exe_suffix}")]),
            ("test_apsis_box_wing", [str(build_dir / f"test_apsis_box_wing{exe_suffix}")]),
            ("test_apsis_attitude", [str(build_dir / f"test_apsis_attitude{exe_suffix}")]),
            ("test_apsis_gnss_antex", [str(build_dir / f"test_apsis_gnss_antex{exe_suffix}")]),
            ("test_apsis_gnss_osb", [str(build_dir / f"test_apsis_gnss_osb{exe_suffix}")]),
            ("test_apsis_jacchia_roberts", [str(build_dir / f"test_apsis_jacchia_roberts{exe_suffix}"), str(data_root)]),
            ("test_apsis_obs_model", [str(build_dir / f"test_apsis_obs_model{exe_suffix}"), str(data_root)]),
            ("test_apsis_mixed_od", [str(build_dir / f"test_apsis_mixed_od{exe_suffix}"), str(data_root), str(work_dir / "cislunar")]),
            ("test_apsis_mixed_near_earth", [str(build_dir / f"test_apsis_mixed_near_earth{exe_suffix}"), str(data_root), str(work_dir / "near_earth")]),
            ("test_apsis_radio_vlbi_gnss", [str(build_dir / f"test_apsis_radio_vlbi_gnss{exe_suffix}"), str(data_root), str(work_dir / "rvg")]),
        ]
        for name, cmd in tests:
            if not Path(cmd[0]).exists():
                raise FileNotFoundError(f"Missing test binary: {cmd[0]} (build with build_apsis.py --build-tests)")
            run_test(name, cmd, cwd=work_dir)
        print(f"ALL {len(tests)} APSIS REGRESSION TESTS PASSED (data_root={data_root})")
        return 0
    finally:
        if not args.keep_temp:
            shutil.rmtree(work_dir, ignore_errors=True)
        else:
            print(f"Preserved temporary test directory: {work_dir}")


if __name__ == "__main__":
    raise SystemExit(main())
