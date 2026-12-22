#!/usr/bin/env python3
"""Minimal standalone script to verify WE0913A paper tables, photometry, SRP tables, and Horizons benchmark.

Does NOT import or invoke tools/apsis_run.py, deploy.py, or plotting scripts.
For Figures 1-6, run separately: python scripts/reproduce_paper_figures.py
"""
from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SCRIPTS = ROOT / "scripts"


def run_step(script_name: str, extra_args: list[str] | None = None) -> None:
    cmd = [sys.executable, str(SCRIPTS / script_name), *(extra_args or [])]
    print(f"\n==> {script_name}{' ' + ' '.join(extra_args) if extra_args else ''}", flush=True)
    res = subprocess.run(cmd, cwd=str(ROOT))
    if res.returncode != 0:
        raise SystemExit(res.returncode)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--live-horizons", action="store_true", help="Pass --live-horizons to verify_horizons_benchmark.py")
    args = parser.parse_args()

    run_step("verify_all_paper_tables.py")
    run_step("reproduce_period_photometry.py")
    run_step("verify_srp_tables.py")
    run_step("verify_horizons_benchmark.py", ["--live-horizons"] if args.live_horizons else [])

    print("\n[DONE] WE0913A tables and benchmarks verified (plotting is separate: python scripts/reproduce_paper_figures.py).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
