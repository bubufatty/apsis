#!/usr/bin/env python3
"""One-click cross-platform setup and verification script for Apsis.

Default behavior:
  1. Checks Python >= 3.9 and Fortran toolchain (gfortran, ar).
  2. Always creates/reuses a local .venv (unless --use-system is explicitly set).
  3. Installs all Apsis & WE0913A Python dependencies from requirements.txt into .venv.
  4. Compiles Apsis Fortran executable via tools/build_apsis.py inside .venv (unless --skip-build).
  5. Runs the 4 WE0913A reproducibility verification scripts inside .venv (unless --skip-verify).

Optional flags:
  --use-system   Use the current Python interpreter instead of creating/using .venv.
  --skip-pip     Skip pip install step.
  --fetch-data   Download external ephemeris/lunar-gravity binaries from official NASA URLs.
  --build        (Deprecated alias; Fortran build now runs by default.)
  --skip-build   Skip compiling the Apsis Fortran executable.
  --build-tests  Also compile Fortran regression tests.
  --tests        Run tools/run_regression.py inside .venv (requires data-root).
  --figures      Reproduce WE0913A Figures 1-6 into reproduced_figures/.
  --gui          Launch the Apsis Web GUI inside .venv after setup finishes.
  --skip-verify  Skip the WE0913A verification scripts.
"""
from __future__ import annotations

import argparse
import os
import shutil
import subprocess
import sys
import venv
from pathlib import Path

ROOT = Path(__file__).resolve().parent
VENV_DIR = ROOT / ".venv"
REQ_FILE = ROOT / "requirements.txt"
EXAMPLE_DIR = ROOT / "examples" / "we0913a_spin_srp_od"
VERIFY_SCRIPTS = [
    "scripts/verify_all_paper_tables.py",
    "scripts/reproduce_period_photometry.py",
    "scripts/verify_srp_tables.py",
    "scripts/verify_horizons_benchmark.py",
]


def build_venv_env(py: Path, use_system: bool) -> dict[str, str]:
    env = os.environ.copy()
    if use_system:
        return env
    bin_dir = str(py.parent)
    env["VIRTUAL_ENV"] = str(py.parent.parent)
    env["PATH"] = bin_dir + os.pathsep + env.get("PATH", "")
    # Prevent host conda/python env vars from leaking into .venv subprocesses.
    env.pop("PYTHONHOME", None)
    env.pop("CONDA_PREFIX", None)
    return env


def run(cmd: list[str], cwd: Path = ROOT, env: dict[str, str] | None = None, label: str | None = None) -> None:
    if label:
        print(f"\n==> {label}", flush=True)
    print(f"    $ {' '.join(cmd)}", flush=True)
    res = subprocess.run(cmd, cwd=str(cwd), env=env)
    if res.returncode != 0:
        raise SystemExit(res.returncode)


def ensure_python(use_system: bool) -> Path:
    if use_system:
        print(f"[python] Using active environment (--use-system): {sys.executable}")
        return Path(sys.executable)

    py_path = (
        VENV_DIR / "Scripts" / "python.exe"
        if os.name == "nt"
        else VENV_DIR / "bin" / "python"
    )
    if not py_path.exists():
        print(f"\n==> Creating virtual environment at {VENV_DIR}", flush=True)
        venv.EnvBuilder(with_pip=True).create(VENV_DIR)
    else:
        print(f"[python] Reusing virtual environment: {py_path}")
    return py_path


def install_python_deps(py: Path, env: dict[str, str]) -> None:
    if not REQ_FILE.exists():
        raise SystemExit(f"ERROR: Missing requirements file: {REQ_FILE}")
    run([str(py), "-m", "pip", "install", "--upgrade", "pip"], env=env, label="Upgrading pip in environment")
    run(
        [str(py), "-m", "pip", "install", "-r", str(REQ_FILE)],
        env=env,
        label=f"Installing Python dependencies from {REQ_FILE.name}",
    )


def build_fortran(py: Path, env: dict[str, str], build_tests: bool) -> bool:
    gfortran = shutil.which("gfortran", path=env.get("PATH"))
    ar = shutil.which("ar", path=env.get("PATH"))
    if not gfortran or not ar:
        print(
            "\n[build] Skipping Fortran build: 'gfortran' and/or 'ar' not found on PATH.\n"
            "        Install GCC/gfortran (e.g. MSYS2/MinGW-w64 on Windows, apt/brew on Linux/macOS) "
            "and re-run with --build.",
            flush=True,
        )
        return False

    print(f"[build] Python: {py} | VIRTUAL_ENV={env.get('VIRTUAL_ENV', '<none>')}", flush=True)
    cmd = [str(py), str(ROOT / "tools" / "build_apsis.py"), "--atmosphere", "nrlmsis21"]
    if build_tests:
        cmd.append("--build-tests")
    run(cmd, cwd=ROOT, env=env, label="Building Apsis Fortran engine")
    return True


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--use-system", action="store_true", help="Use current Python instead of creating/using .venv")
    parser.add_argument("--skip-pip", action="store_true", help="Skip pip install step")
    parser.add_argument("--fetch-data", action="store_true", help="Download external DE430/DE442/GRGM1200A/Moon-PA binaries from official NASA URLs")
    parser.add_argument("--build", action="store_true", help="Build Apsis Fortran executable (now enabled by default)")
    parser.add_argument("--skip-build", action="store_true", help="Skip building Apsis Fortran executable")
    parser.add_argument("--build-tests", action="store_true", help="Also build Fortran regression tests")
    parser.add_argument("--tests", action="store_true", help="Run Fortran regression tests if data-root is present")
    parser.add_argument("--figures", action="store_true", help="Generate WE0913A Figures 1-6")
    parser.add_argument("--skip-verify", action="store_true", help="Skip WE0913A verification scripts")
    parser.add_argument("--gui", action="store_true", help="Launch Apsis Web GUI after setup")
    args = parser.parse_args()

    if sys.version_info < (3, 9):
        print(f"ERROR: Python >= 3.9 is required (found {sys.version.split()[0]}).", file=sys.stderr)
        return 1

    print("=" * 68)
    print("Apsis One-Click Deployment & Verification")
    print(f"Repository root: {ROOT}")
    print("=" * 68)

    py = ensure_python(args.use_system)
    env = build_venv_env(py, use_system=args.use_system)
    if not args.skip_pip:
        install_python_deps(py, env=env)

    if args.fetch_data:
        run(
            [str(py), str(ROOT / "tools" / "fetch_data.py"), "--data-root", str(ROOT)],
            cwd=ROOT,
            env=env,
            label="Fetching external scientific data from official providers",
        )

    built = False
    if not args.skip_build or args.build or args.build_tests:
        built = build_fortran(py, env=env, build_tests=args.build_tests)

    if args.tests:
        manifest = ROOT / "data" / "time" / "Leap_Second.manifest"
        if not built and not (ROOT / "build" / "apsis_gfortran").exists():
            print("\n[tests] Skipping regression tests: build directory not found.", flush=True)
        elif not manifest.exists():
            print(
                "\n[tests] Skipping regression tests: external data-root not present "
                "(missing data/time/Leap_Second.manifest).",
                flush=True,
            )
        else:
            run(
                [str(py), str(ROOT / "tools" / "run_regression.py")],
                cwd=ROOT,
                env=env,
                label="Running Apsis regression suite",
            )

    if not args.skip_verify:
        for rel in VERIFY_SCRIPTS:
            script = EXAMPLE_DIR / rel
            if not script.exists():
                raise SystemExit(f"ERROR: Missing verification script: {script}")
            run([str(py), str(script)], cwd=EXAMPLE_DIR, env=env, label=f"Verifying {rel}")

    if args.figures:
        run(
            [str(py), str(EXAMPLE_DIR / "scripts" / "reproduce_paper_figures.py")],
            cwd=EXAMPLE_DIR,
            env=env,
            label="Reproducing WE0913A Figures 1-6",
        )

    print("\n" + "=" * 68)
    print("Deployment completed successfully.")
    print("Next steps:")
    print(f"  - Verify WE0913A tables : cd {EXAMPLE_DIR.relative_to(ROOT)} && \"{py}\" scripts/verify_all_paper_tables.py")
    print(f"  - Reproduce figures     : \"{py}\" deploy.py --figures --skip-pip --skip-verify")
    print(f"  - Fetch NASA data       : \"{py}\" deploy.py --fetch-data --skip-pip --skip-build --skip-verify")
    print(f"  - Build & run 10 tests  : \"{py}\" deploy.py --build-tests --tests --skip-pip --skip-verify")
    print(f"  - Launch Web GUI        : \"{py}\" tools/apsis_gui.py")
    print("=" * 68)

    if args.gui:
        run([str(py), str(ROOT / "tools" / "apsis_gui.py")], cwd=ROOT, env=env, label="Launching Apsis Web GUI")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
