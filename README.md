<p align="center">
  <img src="assets/apsis-icon-256.png" alt="Apsis icon" width="128" height="128" />
</p>

<h1 align="center">Apsis</h1>

A clean-room Modern Fortran (Fortran 2008+) precision orbit determination (OD) and ephemeris propagation engine covering **Near-Earth (LEO/MEO/GNSS)** and **Cislunar** regimes.

> **AI Authorship Disclosure**: This engineering codebase (`Apsis`) was written with **Google Gemini** under the direction and verification of the repository maintainers.

## Key Capabilities
- **Integrators**: 14th-order Adams-Bashforth-Moulton / Stormer-Cowell (`apsis_ksg`) with compensated accumulation, plus 15th-order Gauss-Radau (`apsis_ias15`).
- **Near-Earth Physics (`GCRS`)**: EGM2008 gravity, IERS 2010 solid Earth + pole tide, FES2014b ocean tide, DE430/DE442 third-body, PPN relativity, 6+2 Box-Wing SRP + **Sentman (1961)** free-molecular drag using NRLMSIS 2.1 temperature & species composition, **Knocke (1988)** Earth albedo/IR pressure, and **SLERP** measured attitude tables with nominal yaw-steering fallback.
- **GNSS & Multi-Sensor Observation Model**: Native **RINEX 3** (`PC`/`LC`, epoch-clock Schur elimination), **IGS SP3/CLK**, **IGS ANTEX** satellite/receiver PCO+PCV, **Wu (1993)** phase wind-up, **CODE Bias-SINEX OSB + PPP-AR**, **ILRS CRD v1/v2**, **CCSDS TDM v2.0** (`RANGE`, `RANGE_RATE`, `VLBI_DELAY`, `DDOR`, `RADEC`, `AZEL` with station Az/El bias estimation), and unified CSV.
- **Cislunar Chain (`BCRS_REL`)**: 11-body DE430/DE442, EIH 1PN relativity, EGM2008 + GRGM1200A (DE440 Moon PA), Solar J2, Earth+Moon conical occultation SRP, and integer-minute `GCRS` (`--gcrs-output`) & `BCRS` exports.

## Requirements
- **Python >= 3.9** (with `venv` / `pip`). All Python dependencies are listed in [`requirements.txt`](requirements.txt) (`numpy`, `scipy`, `matplotlib`, `astropy`, `pyerfa`, `sgp4`) and installed automatically into `.venv` by `deploy.py`.
- **Fortran Compiler (for building `apsis` and running OD from scratch)**: `gfortran` + `ar` (binutils) with OpenMP support.
  - **Windows**: MSYS2 / MinGW-w64 UCRT64 (`gfortran`, `ar` on `PATH`).
  - **Linux (Ubuntu/Debian)**: `sudo apt install gfortran binutils python3-venv` (or use the Snap package in [`snap/`](snap/README.md)).
  - **macOS**: `brew install gcc`.
- **External Data (not bundled; required for live OD and Fortran regression tests)**: DE430/DE442 ephemerides, GRGM1200A lunar gravity field, and DE440 Moon PA PCK. Download them directly from official NASA JPL NAIF / PDS Geosciences servers with `python deploy.py --fetch-data` (verified via SHA-256).
- **Optional (3D SRP table rebuild only)**: Blender 4.4+ for re-running BVH ray tracing in `examples/we0913a_spin_srp_od/scripts/blender/`.

## One-Click Deploy & Verify
```bash
# Linux (Snap package — see snap/README.md for build & install)
snapcraft && sudo snap install apsis_0.3.0_*.snap --dangerous
apsis.verify-we0913a

# Python venv deploy (creates .venv, installs requirements.txt, builds apsis, runs WE0913A verify)
./deploy.sh                                           # Linux / macOS
.\deploy.ps1                                          # Windows PowerShell
python deploy.py --fetch-data --build-tests --tests   # Full setup: download NASA kernels + build + 10 Fortran tests
```

## Quick Start: Build, Web GUI, CLI & Regression
```bash
# 1. Build apsis (apsis.exe on Windows) and all 10 test executables
python tools/build_apsis.py --atmosphere nrlmsis21 --build-tests

# 2. Run all 10 compiled Fortran regression tests
python tools/run_regression.py

# 3. Launch the zero-dependency cross-platform Web GUI
python tools/apsis_gui.py

# 4. Or run the minimal Sentinel-3A GNSS OD + 6-day forecast example from CLI
python tools/apsis_run.py examples/job_s3a_minimal.json --output experiments/s3a_001
```

## Featured Examples

### WE0913A Spin-Axis-Resolved 3D-SRP Cislunar OD (`examples/we0913a_spin_srp_od/`)

Full reproducibility package accompanying *Spin-Axis-Resolved Solar Radiation Pressure Orbit Determination of Lunar Impactor WE0913A* (Shen et al., 2026, submitted to *Advances in Space Research*). See [`examples/we0913a_spin_srp_od/README.md`](examples/we0913a_spin_srp_od/README.md) for directory structure, data schemas, and citations.

#### 1. End-to-End Orbit Determination & Spin-Axis Inversion (from raw observations)
Prerequisites: compiled `apsis` binary and external NASA kernels (`python deploy.py --fetch-data`).
```bash
cd examples/we0913a_spin_srp_od

# Zero Python IOD, zero initial state vector:
#   Step 1: Stage-1 Apsis OD (111 Jan pseudo-MPEC obs, state omitted -> native Fortran Gauss IOD)
#   Step 2: Stage-2 Apsis joint OD (all 296 obs + selected BVH 3D-SRP force table, from Stage-1)
#   Step 3: Export 22-day GCRS ephemeris (phot_ephem.gcrs.csv) and back-compute topocentric
#           range_km, light_time_s, solar phase_deg, t_em, and mag_reduced live for all 209
#           photometric points (use_photometry=true) -> rotational period (P_full = 179.804 s)
# Available models: cannonball | free_cylinder | cz3c_eng | cz3c_eng_therm | falcon9_eng | falcon9_eng_therm
python run_we0913a_od.py --model cz3c_eng
# Outputs: runs/cz3c_eng/stage1.solution.json, fit.solution.json, fit.residuals.csv, fit.forecast.csv, phot_ephem.gcrs.csv
```

#### 2. Standalone Figure Reproduction (Figures 1-6, separate from OD/verification)
```bash
cd examples/we0913a_spin_srp_od
python scripts/reproduce_paper_figures.py
# Outputs PDFs to ./reproduced_figures/
```

#### 3. Zero-Compilation Consistency Verification (archived tables & benchmarks)
```bash
cd examples/we0913a_spin_srp_od
pip install -r requirements.txt
python reproduce_we0913a.py
# Add --live-horizons to also spot-check the live NASA JPL Horizons API
```

Or run each verification script individually:
```bash
# (1) Verify Tables 1, 3, 4, 5, 6 and formal covariance ellipses (v7, N=296)
python scripts/verify_all_paper_tables.py

# (2) Recompute spin period (P_full = 179.804 s) via live Eq. 1 reduction & fore-aft asymmetry
#     (pass --ephemeris runs/cz3c_eng/phot_ephem.gcrs.csv to back-compute range/light-time/phase live)
python scripts/reproduce_period_photometry.py

# (3) Verify Blender BVH 3D-SRP force tables against the analytical spinning cylinder
python scripts/verify_srp_tables.py

# (4) Verify the 4-dome true-WGS84 NASA JPL Horizons benchmark (add --live-horizons for API check)
python scripts/verify_horizons_benchmark.py
```

#### 4. Optional: Rebuild 3D Meshes & Re-Run BVH Ray Tracing (Blender 4.4+)
```bash
cd examples/we0913a_spin_srp_od
blender --background --python scripts/blender/build_cz3c_stage3_blender.py
blender --background --python scripts/blender/convert_falcon9_blender.py
blender --background --python scripts/blender/blender_raytrace_srp_table.py
```

#### 5. Optional: Fetch External NASA Kernels & Run Full Fortran Regression Suite
From the repository root:
```bash
python deploy.py --fetch-data --build-tests --tests
```
`tools/fetch_data.py` downloads `de430.bsp`, `de442s.bsp`, `gggrx_1200a_sha.tab`, and `moon_pa_de440_200625.bpc` directly from NASA JPL NAIF / PDS Geosciences with SHA-256 verification (third-party large binaries are not redistributed in this repository).

#### Key Quantitative Benchmarks (True WGS84 Per-Dome, v7 `N=296`, Xinglong 2.16 m labeled `XL216`)

| Model / Benchmark | chi2 / dof | Spherical Moon LROC | SLDEM2015 DEM LROC |
| :--- | :---: | :---: | :---: |
| Cannonball SRP baseline | 505.27 / 584 | 6.125 km | 5.621 km |
| Constant Sun-RTN empirical | 435.77 / 581 | 8.098 km | 7.534 km |
| Free smooth spin-cylinder (`L/D in [3,6]`) | 436.03-436.14 / 582 | 3.425-3.682 km | 2.948-3.214 km |
| **Closed-loop 3D-SRP (CZ-3C Stage 3, 4 variants)** | 439.23-440.27 / 582 | **1.016-1.381 km** | **0.616-0.907 km** |
| **Closed-loop 3D-SRP (Falcon 9 Stage 2, 4 variants)** | 439.17-440.76 / 582 | **1.406-1.630 km** | **1.497-1.766 km** |
| **Independent `Apsis` validation vs. JPL Horizons** | 2022 CJ5 (`N=244`) | **1.94 m / 1.38 mas** | `<0.02 mas` inter-dome; `0.97 mm` 71 d round-trip |

Data note: `data/we0913a_unified_measurements.csv` is the **single unified raw measurement table** (326 rows selected via `use_astrometry` and `use_photometry` quality flags: 296 astrometric = 111 Bill Gray pseudo-MPEC + 185 domestic Gaia DR3; 209 photometric; includes `filter`, `mag_band`, and `mag_gaia_g`, with station labels `XL216`, `XL60`, `XIAOSUIHE`, `N87`). `data/we0913a_pseudo_mpec_jan2022.csv` also preserves the 111 public Bill Gray (Project Pluto) pseudo-MPEC observations as a standalone archive. Note on reference epochs: archived `results/solutions/*.solution.json` use the full-arc midpoint `2022-01-27T16:34:06.496 UTC`, whereas `run_we0913a_od.py` uses the Jan-arc midpoint `2022-01-18T17:59:46.003 UTC` with native Fortran Gauss IOD (identical physical trajectory, `chi2/dof`, RMS, spin axis, and time bias). A fresh verified receipt against current repository files is stored at `results/receipt_repro_current.json`; earlier `receipt_*.json` files from the pre-publication v6 run (`2026-12-20`) are retained with hash-change notes in [`examples/we0913a_spin_srp_od/README.md`](examples/we0913a_spin_srp_od/README.md).

## License & Provenance
Apsis original code is released under the MIT License (`LICENSE`). See `THIRD_PARTY_NOTICES.md` for bundled scientific libraries (IAU SOFA, Reference LAPACK, NRLMSIS 2.1) and external data notices.
