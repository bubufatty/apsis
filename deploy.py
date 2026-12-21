#!/usr/bin/env python3
"""One-click cross-platform setup and verification script for Apsis.

Default behavior:
  1. Checks Python >= 3.9 and optional Fortran toolchain (gfortran, ar).
  2. Creates a local .venv (unless already inside a virtualenv or --use-system is set).
  3. Installs WE0913A Python dependencies (numpy, scipy, matplotlib).
  4. Runs the 4 WE0913A reproducibility verification scripts.

Optional flags:
  --use-system   Use the current Python interpreter instead of creating .venv.
  --build        Compile Apsis Fortran executable via tools/build_apsis.py.
  --build-tests  Also compile Fortran regression tests (implies --build).
  --tests        Run tools/run_regression.py after building (requires data-root).
  --figures      Reproduce WE0913A Figures 1-6 into reproduced_figures/.
  --gui          Launch the Apsis Web GUI after setup finishes.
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
EXAMPLE_DIR = ROOT / "examples" / "we0913a_spin_srp_od"
REQ_FILE = EXAMPLE_DIR / "requirements.txt"
VERIFY_SCRIPTS = [
    "scripts/verify_all_paper_tables.py",
    "scripts/reproduce_period_photometry.py",
    "scripts/verify_srp_tables.py",
    "scripts/verify_horizons_benchmark.py",
]


def run(cmd: list[str], cwd: Path = ROOT, label: str | None = None) -> None:
    if label:
        print(f"\n==> {label}", flush=True)
    print(f"    $ {' '.join(cmd)}", flush=True)
    res = subprocess.run(cmd, cwd=str(cwd))
    if res.returncode != 0:
        raise SystemExit(res.returncode)


def in_virtual_env() -> bool:
    return (
        sys.prefix != sys.base_prefix
        or bool(os.environ.get("CONDA_PREFIX"))
        or bool(os.environ.get("VIRTUAL_ENV"))
    )


def ensure_python(use_system: bool) -> Path:
    if use_system or in_virtual_env():
        print(f"[python] Using active environment: {sys.executable}")
        return Path(sys.executable)

    venv_dir = ROOT / ".venv"
    py_path = (
        venv_dir / "Scripts" / "python.exe"
        if os.name == "nt"
        else venv_dir / "bin" / "python"
    )
    if not py_path.exists():
        print(f"\n==> Creating virtual environment at {venv_dir}", flush=True)
        venv.EnvBuilder(with_pip=True).create(venv_dir)
    else:
        print(f"[python] Reusing existing virtual environment: {py_path}")
    return py_path


def install_python_deps(py: Path) -> None:
    if not REQ_FILE.exists():
        raise SystemExit(f"ERROR: Missing requirements file: {REQ_FILE}")
    run([str(py), "-m", "pip", "install", "--upgrade", "pip"], label="Upgrading pip")
    run([str(py), "-m", "pip", "install", "-r", str(REQ_FILE)], label="Installing WE0913A Python dependencies")


def build_fortran(py: Path, build_tests: bool) -> bool:
    gfortran = shutil.which("gfortran")
    ar = shutil.which("ar")
    if not gfortran or not ar:
        print(
            "\n[build] Skipping Fortran build: 'gfortran' and/or 'ar' not found on PATH.\n"
            "        Install GCC/gfortran (e.g. MSYS2/MinGW-w64 on Windows, apt/brew on Linux/macOS) "
            "and re-run with --build.",
            flush=True,
        )
        return False

    cmd = [str(py), str(ROOT / "tools" / "build_apsis.py"), "--atmosphere", "nrlmsis21"]
    if build_tests:
        cmd.append("--build-tests")
    run(cmd, cwd=ROOT, label="Building Apsis Fortran engine")
    return True


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--use-system", action="store_true", help="Use current Python instead of creating .venv")
    parser.add_argument("--skip-pip", action="store_true", help="Skip pip install step")
    parser.add_argument("--build", action="store_true", help="Build Apsis Fortran executable")
    parser.add_argument("--build-tests", action="store_true", help="Build Fortran regression tests (implies --build)")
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
    if not args.skip_pip:
        install_python_deps(py)

    built = False
    if args.build or args.build_tests:
        built = build_fortran(py, build_tests=args.build_tests)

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
            run([str(py), str(ROOT / "tools" / "run_regression.py")], cwd=ROOT, label="Running Apsis regression suite")

    if not args.skip_verify:
        for rel in VERIFY_SCRIPTS:
            script = EXAMPLE_DIR / rel
            if not script.exists():
                raise SystemExit(f"ERROR: Missing verification script: {script}")
            run([str(py), str(script)], cwd=EXAMPLE_DIR, label=f"Verifying {rel}")

    if args.figures:
        run(
            [str(py), str(EXAMPLE_DIR / "scripts" / "reproduce_paper_figures.py")],
            cwd=EXAMPLE_DIR,
            label="Reproducing WE0913A Figures 1-6",
        )

    print("\n" + "=" * 68)
    print("Deployment completed successfully.")
    print("Next steps:")
    print(f"  - Verify WE0913A tables : cd {EXAMPLE_DIR.relative_to(ROOT)} && \"{py}\" scripts/verify_all_paper_tables.py")
    print(f"  - Reproduce figures     : \"{py}\" deploy.py --figures --skip-pip --skip-verify")
    print(f"  - Build Fortran engine  : \"{py}\" deploy.py --build --skip-pip --skip-verify")
    print(f"  - Launch Web GUI        : \"{py}\" tools/apsis_gui.py")
    print("=" * 68)

    if args.gui:
        run([str(py), str(ROOT / "tools" / "apsis_gui.py")], cwd=ROOT, label="Launching Apsis Web GUI")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
