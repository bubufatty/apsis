# Apsis

A clean-room Modern Fortran (Fortran 2008+) precision orbit determination (OD) and ephemeris propagation engine covering **Near-Earth (LEO/MEO/GNSS)** and **Cislunar** regimes.

> **AI Authorship Disclosure**: This engineering codebase (`Apsis`) was written with **Google Gemini** under the direction and verification of the repository maintainers.

> **完整中文教程（Web GUI + 6 行极简 CLI + 全工况指南）**：请阅读 [`docs/USER_GUIDE.md`](docs/USER_GUIDE.md)。

## Key Capabilities
- **Integrators**: 14th-order Adams-Bashforth-Moulton / Stormer-Cowell (`apsis_ksg`) with compensated accumulation, plus 15th-order Gauss-Radau (`apsis_ias15`).
- **Near-Earth Physics (`GCRS`)**: EGM2008 gravity, IERS 2010 solid Earth + pole tide, FES2014b ocean tide, DE430/DE442 third-body, PPN relativity, 6+2 Box-Wing SRP + **Sentman (1961)** free-molecular drag using NRLMSIS 2.1 temperature & species composition, **Knocke (1988)** Earth albedo/IR pressure, and **SLERP** measured attitude tables with nominal yaw-steering fallback.
- **GNSS & Multi-Sensor Observation Model**: Native **RINEX 3** (`PC`/`LC`, epoch-clock Schur elimination), **IGS SP3/CLK**, **IGS ANTEX** satellite/receiver PCO+PCV, **Wu (1993)** phase wind-up, **CODE Bias-SINEX OSB + PPP-AR**, **ILRS CRD v1/v2**, **CCSDS TDM v2.0** (`RANGE`, `RANGE_RATE`, `VLBI_DELAY`, `DDOR`, `RADEC`, `AZEL` with station Az/El bias estimation), and unified CSV.
- **Cislunar Chain (`BCRS_REL`)**: 11-body DE430/DE442, EIH 1PN relativity, EGM2008 + GRGM1200A (DE440 Moon PA), Solar J2, Earth+Moon conical occultation SRP, and integer-minute `GCRS` (`--gcrs-output`) & `BCRS` exports.

## Requirements
- **Python ≥ 3.9** (with `venv` / `pip`). All Python dependencies are listed in [`requirements.txt`](requirements.txt) (`numpy`, `scipy`, `matplotlib`, `astropy`, `pyerfa`, `sgp4`) and installed automatically into `.venv` by `deploy.py`.
- **Fortran Compiler (only needed for `--build` / running OD from scratch)**: `gfortran` + `ar` (binutils) with OpenMP support.
  - **Windows**: MSYS2 / MinGW-w64 UCRT64 (`gfortran`, `ar` on `PATH`).
  - **Linux (Ubuntu/Debian)**: `sudo apt install gfortran binutils python3-venv` (or use the Snap package in [`snap/`](snap/README.md)).
  - **macOS**: `brew install gcc`.
- **External Data (not bundled, only needed for live OD / Fortran regression tests)**: DE430/DE442 ephemeris, EGM2008 / GRGM1200A gravity fields, and IERS leap-second / EOP tables pointed to via `--data-root` or `APSIS_DATA_ROOT`.
- **Optional (3D SRP table rebuild only)**: Blender 4.4+ for re-running BVH ray tracing in `examples/we0913a_spin_srp_od/scripts/blender/`.

## One-Click Deploy & Verify
```bash
# Linux (Snap package — see snap/README.md for build & install)
snapcraft && sudo snap install apsis_0.3.0_*.snap --dangerous
apsis.verify-we0913a

# Python venv deploy (creates .venv, installs root requirements.txt, verifies WE0913A)
./deploy.sh        # Linux / macOS
.\deploy.ps1       # Windows PowerShell
python deploy.py --build
```

## Quick Start: Build, Web GUI, CLI & Regression
```bash
# 1. Build apsis.exe (NRLMSIS 2.1 default) and all 10 test executables
python tools/build_apsis.py --atmosphere nrlmsis21 --build-tests

# 2. Run all 10 compiled Fortran regression tests
python tools/run_regression.py

# 3. Launch the zero-dependency cross-platform Web GUI
python tools/apsis_gui.py

# 4. Or run the 6-line minimal Sentinel-3A GNSS OD + 6-day forecast example from CLI
python tools/apsis_run.py examples/job_s3a_minimal.json --output experiments/s3a_001
```

## Featured Examples
- **WE0913A Spin-Axis-Resolved 3D-SRP Cislunar OD (`examples/we0913a_spin_srp_od/`)**: Full reproducibility package (astrometry, photometry, true-WGS84 dome coordinates, 3D rocket-body meshes, Blender BVH SRP force tables, archived solutions, JPL Horizons benchmarks, and figure/table verification scripts) for *Spin-Axis-Resolved Solar Radiation Pressure Orbit Determination of Lunar Impactor WE0913A*. See [`examples/we0913a_spin_srp_od/README.md`](examples/we0913a_spin_srp_od/README.md).

## License & Provenance
Apsis original code is released under the MIT License (`LICENSE`). See `THIRD_PARTY_NOTICES.md` for bundled scientific libraries (IAU SOFA, Reference LAPACK, NRLMSIS 2.1) and external data notices.
