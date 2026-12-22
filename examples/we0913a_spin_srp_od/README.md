# WE0913A Spin-Axis-Resolved 3D-SRP Orbit Determination — Reproducibility Package

[![License: MIT / CC-BY-4.0](https://img.shields.io/badge/License-MIT%20%2F%20CC--BY--4.0-blue.svg)](LICENSE)

Public data, engineering-PBR 3D rocket-body models, Blender 4.4.3 C++ BVH ray-traced solar radiation pressure (SRP) force tables, archived orbit determination solutions, independent NASA JPL Horizons accuracy benchmarks, and Python verification/reproduction scripts accompanying:

> **Ming Shen\*, Junchi Liu\*, Liang Ge, Chunhai Bai, and Zhenwei Li**  
> *Spin-Axis-Resolved Solar Radiation Pressure Orbit Determination of Lunar Impactor WE0913A*  
> Submitted to *Advances in Space Research* (2026).

---

## Scope & Software Availability Note

- This example directory (`examples/we0913a_spin_srp_od/`) contains **all measurement catalogs, true-WGS84 per-dome station coordinates, 3D rocket-body meshes, 201-point self-shadowed SRP force tables, archived orbit determination solutions/residuals/covariance ellipses, independent JPL Horizons benchmarks, and standalone Python/Blender reproduction scripts** needed to verify every table and figure in the paper.
- The **`Apsis` (`apsis-cislunar-od-v1`)** Fortran engine lives at the root of this repository (see [`../../src/apsis/apsis_cislunar.f90`](../../src/apsis/apsis_cislunar.f90), [`../../src/apsis/apsis_cislunar_od.f90`](../../src/apsis/apsis_cislunar_od.f90), and [`../../tools/build_apsis.py`](../../tools/build_apsis.py)). Large external ephemeris and gravity-field binaries (DE430/DE442, EGM2008, GRGM1200A) are excluded from the repository for size; all `Apsis` verification scripts below run immediately with zero compilation or external data downloads.

---

## Repository Structure

```text
examples/we0913a_spin_srp_od/
├── README.md
├── CITATION.cff
├── LICENSE
├── requirements.txt
├── data/
│   ├── README.md                                  # Detailed schemas & explicit provenance of all 296 obs
│   ├── we0913a_unified_measurements.csv           # SINGLE unified table (326 rows: use_astrometry=true -> 296, use_photometry=true -> 209)
│   ├── we0913a_pseudo_mpec_jan2022.csv            # 111 public Bill Gray (Project Pluto) pseudo-MPEC Jan 15–20 obs
│   ├── stations/
│   │   ├── we0913a_stations_wgs84.csv             # Table 1: True-WGS84 per-dome coordinates (+ MPC sites)
│   │   └── we0913a_stations_legacy_b54.csv        # Legacy Beijing-54 Xinglong coordinates (datum audit)
│   ├── photometry/
│   │   ├── valley_photometry_wgs84_cz3c.json      # Pure observation-domain 3D valley scan (CZ-3C)
│   │   ├── valley_photometry_wgs84_falcon9.json   # Pure observation-domain 3D valley scan (Falcon 9)
│   │   └── raytrace_fit_summary.json              # Unified 4-night 3D ray-traced lightcurve summary
│   └── validation/
│       ├── cj5_4tel_wgs84_obs.csv                 # 244 JPL Horizons obs at the exact 4 Table-1 WGS84 domes
│       ├── apsis_validation_clean.json            # 4-part standalone Apsis accuracy verification summary
│       └── receipt_clean.json                     # Execution receipt
├── models_3d/
│   ├── LICENSE_SPACERADAR_MIT.txt                 # MIT license for Space Radar Falcon 9 base mesh
│   ├── cz3c_stage3/                               # 30-component CZ-3C Stage 3 mesh (19,136 tris: .obj/.stl/.glb/.blend)
│   ├── falcon9_stage2/                            # Space Radar MIT base + engineering-PBR Falcon 9 Stage 2 (16,060 tris)
│   └── srp_tables/                                # 9 exact 201-point Blender BVH spin-averaged (alpha(c), beta(c)) CSVs
├── results/
│   ├── summary_v7_od.json                         # v7 unified Gaia DR3 OD summary (Cannonball, Sun-RTN, Cylinder, 3D-SRP)
│   ├── sldem2015_impacts_v7.json                  # SLDEM2015 lunar DEM impact coordinates & offsets (v7, N=296)
│   ├── covariance_ellipses.json                   # Propagated 7x7 and 9x9 lunar impact formal error ellipses
│   ├── receipt_repro_current.json                 # Fresh verified receipt for run_we0913a_od.py against current repo files
│   ├── receipt_core.json                          # Archived v6 execution receipt (2026-12-20; see Provenance Note below)
│   ├── receipt_closed_loop.json                   # Archived v6 execution receipt (2026-12-20; see Provenance Note below)
│   ├── solutions/                                 # Full Apsis JSON solutions (epoch 2022-01-27T16:34:06.496 UTC)
│   ├── residuals/                                 # Per-observation post-fit astrometric residual CSVs (Table 5, Fig. 2)
│   ├── forecasts/we0913a_48d_gcrs.csv             # 48-day geocentric GCRS trajectory (Fig. 1)
│   └── spin_scan/gc_scan_295.json                 # 1D great-circle chi^2(psi) scan (Fig. 4a)
└── scripts/
    ├── verify_all_paper_tables.py                 # One-command check of Tables 1, 3, 4, 5, 6 & core metrics
    ├── reproduce_period_photometry.py             # Lomb-Scargle + 4-arc Fourier period & asymmetry check
    ├── verify_srp_tables.py                       # Blender BVH SRP tables vs. exact analytical cylinder check
    ├── verify_horizons_benchmark.py               # Standalone JPL Horizons 4-dome benchmark check (+ --live-horizons)
    ├── reproduce_paper_figures.py                 # Reproduces publication Figures 1, 2, 3, 4, 5, and 6
    └── blender/                                   # Blender 4.x scripts to rebuild meshes & re-run BVH ray tracing
```

---

## Quick Start

### A. Real End-to-End Orbit Determination & Spin-Axis Solution (from raw observations)

Requires a compiled `apsis` binary and external NASA kernels (`python deploy.py --fetch-data` from the repo root):

```bash
# Reads data/we0913a_unified_measurements.csv (use_photometry=true -> 209 pts, use_astrometry=true -> 296 obs).
# Python performs NO IOD and passes NO initial state; Apsis runs native Fortran Gauss angles-only IOD
# on the 111 Jan pseudo-MPEC obs (Stage 1), then solves the full 296-obs joint 3D-SRP model (Stage 2).
python run_we0913a_od.py --model cz3c_eng
# Available models: cannonball | free_cylinder | cz3c_eng | cz3c_eng_therm | falcon9_eng | falcon9_eng_therm
```

### B. Zero-Compilation Archived-Result Verification & Separate Plotting

Install the lightweight Python dependencies (`numpy`, `scipy`, `matplotlib`):

```bash
pip install -r requirements.txt
```

Run the calculation / table verification suite (standalone, does **not** use `apsis_run.py` or run plotting):

```bash
python reproduce_we0913a.py
# Add --live-horizons to also spot-check the live NASA JPL Horizons API:
# python reproduce_we0913a.py --live-horizons
```

Generate the paper figures separately (Figures 1–6 into `./reproduced_figures/`):

```bash
python scripts/reproduce_paper_figures.py
```

Or run the individual verification scripts one by one:

```bash
# 1. Verify all manuscript tables (Tables 1, 3, 4, 5, 6) & formal covariance ellipses
python scripts/verify_all_paper_tables.py

# 2. Independently recompute rotational period (P_full = 179.805 s, R^2 = 0.890) & fore-aft asymmetry
python scripts/reproduce_period_photometry.py

# 3. Independently verify Blender BVH 3D SRP force tables against the analytical flat-spin cylinder
python scripts/verify_srp_tables.py

# 4. Verify the 4-dome true-WGS84 NASA JPL Horizons benchmark (add --live-horizons to spot-check live API)
python scripts/verify_horizons_benchmark.py

# 5. Reproduce publication Figures 1–6 into ./reproduced_figures/
python scripts/reproduce_paper_figures.py
```

### Optional: Rebuilding 3D Meshes & Re-Running BVH Ray Tracing in Blender 4.4+

```bash
blender --background --python scripts/blender/build_cz3c_stage3_blender.py
blender --background --python scripts/blender/convert_falcon9_blender.py
blender --background --python scripts/blender/blender_raytrace_srp_table.py
```

---

## Epoch & Receipt Provenance Notes (Audit Reference)

### Reference Epoch Difference
- Archived solutions under `results/solutions/*.solution.json` are referenced to the full-arc midpoint **`2022-01-27T16:34:06.496 UTC`** (`initial_state_source: "apsis_run"`).
- `run_we0913a_od.py` starts from **zero initial state** using native Fortran Gauss angles-only IOD on the January 15–20 `pseudo-MPEC` arc, so its reference epoch is the January-arc midpoint **`2022-01-18T17:59:46.003 UTC`**.
- Both representations describe the exact same physical trajectory and yield identical `chi2 / dof` (`439.2258 / 582` vs. archived `439.2263 / 582`), post-fit RMS (`0.6701"`), spin axis (`RA 44.949° ± 3.192°`, `Dec 48.950° ± 4.535°`), and Xinglong time bias (`18.658 s ± 0.315 s`).

### Archived v6 Receipts vs. Current Verified Receipt
- `results/receipt_repro_current.json` is a fresh execution receipt recorded via `tools/run_with_receipt.py` directly against the **current repository files** (`data/we0913a_unified_measurements.csv`, `data/stations/we0913a_stations_wgs84.csv`, `data/photometry/valley_photometry_wgs84_cz3c.json`, `models_3d/srp_tables/cz3c_eng_preset_srp.csv`).
- The earlier `results/receipt_core.json`, `results/receipt_closed_loop.json`, and `data/validation/receipt_clean.json` are preserved unmodified from the pre-publication **v6 run (`2026-12-20`)** for historical provenance. Their SHA-256 differences relative to the current files are expected and explained by subsequent packaging cleanup:
  1. **`data/stations/we0913a_stations_wgs84.csv`** — Station labels renamed from MPC code `327` → `XL216` and `CHANGCHUN` → `XIAOSUIHE` (identical Cartesian coordinates).
  2. **`data/photometry/valley_photometry_wgs84_cz3c.json` & `valley_photometry_wgs84_falcon9.json`** — Station labels renamed (`CHANGCHUN` → `XIAOSUIHE`, `changchun20220207` → `xiaosuihe20220207`); numerical values unchanged.
  3. **`v4_xl60_strict\cislunar_obs_v4_xl60.csv` → `data/we0913a_unified_measurements.csv`** — Separate astrometry and photometry tables consolidated into a single unified CSV selected via `use_astrometry` / `use_photometry` flags (v7, `N=296` astrometry / `209` photometry).
  4. The 3 Blender BVH 3D-SRP force tables in `receipt_core.json` (`cz3c_eng_preset_srp.csv`, `cz3c_phot_opt_srp.csv`, `falcon9_phot_opt_srp.csv`) are byte-for-byte unchanged and match their original SHA-256 digests.

---

## Data Provenance & Attribution

The 296 quality-screened optical astrometric observations (`use_astrometry=true`) in `data/we0913a_unified_measurements.csv` comprise two clearly labeled components (see [`data/README.md`](data/README.md) for full schemas):

1. **185 domestic four-telescope Gaia DR3 observations (2022 Feb 6–8, acquired and reduced by the authors)**:
   - Xinglong 2.16 m (`XL216`, NAOC): 72 positions (`group = xinglong20220206`)
   - Xinglong 60 cm (`XL60`, NAOC): 52 positions (`group = xinglong20220207`)
   - Xiaosuihe 1.2 m (`XIAOSUIHE`, Changchun Observatory / NAOC): 12 positions (`group = xiaosuihe20220207`)
   - Nanshan 1 m NOWT (`N87`, XAO/NAOC): 49 positions (`group = nanshan_1m20220208`)
2. **111 public optical anchor observations (2022 Jan 15–20, `group = pseudo-MPEC`)**:
   - **Original source**: Public optical astrometry compiled by **Bill Gray (Project Pluto)** in the WE0913A pseudo-MPEC archive (<https://www.projectpluto.com/temp/dscovr.htm>), contributed by nine MPC-coded observatories (`104`, `204`, `718`, `970`, `C95`, `J57`, `J95`, `K19`, `L34`). Also preserved standalone as `data/we0913a_pseudo_mpec_jan2022.csv`. Please cite Gray (2022) and the respective contributing observers when reusing these 111 January positions.
3. **Falcon 9 Stage 2 base 3D mesh**:
   - `models_3d/falcon9_stage2/falcon9-stage2.glb` is redistributed from the open-source **Space Radar** project under the MIT License (`models_3d/LICENSE_SPACERADAR_MIT.txt`), adapted with six aerospace engineering PBR surface classes for symmetric comparison with our Blender-constructed CZ-3C Stage 3 mesh.

---

## Key Quantitative Benchmarks Reproduced by This Package

| Benchmark / Model (True WGS84 Per-Dome, v7 `N=296`) | $\chi^2$ / dof | Sphere LROC | SLDEM2015 DEM LROC |
| :--- | :---: | :---: | :---: |
| Cannonball SRP baseline | 505.27 / 584 | 6.125 km | 5.621 km |
| Constant Sun-RTN empirical | 435.77 / 581 | 8.098 km | 7.534 km |
| Free smooth spin-cylinder ($L/D \in [3,6]$) | 436.03–436.14 / 582 | 3.425–3.682 km | 2.948–3.214 km |
| **Closed-loop 3D-SRP (CZ-3C Stage 3, 4 variants)** | 439.23–440.27 / 582 | **1.016–1.381 km** | **0.616–0.907 km** |
| **Closed-loop 3D-SRP (Falcon 9 Stage 2, 4 variants)** | 439.17–440.76 / 582 | **1.406–1.630 km** | **1.497–1.766 km** |
| **Independent `Apsis` validation vs. JPL Horizons** | 2022 CJ5 ($N=244$) | **1.94 m / 1.38 mas** | `<0.02 mas` inter-dome; `0.97 mm` 71 d round-trip |

---

## Citation

If you use these datasets, 3D rocket-body meshes, SRP force tables, or verification scripts, please cite our paper (see also [`CITATION.cff`](CITATION.cff)):

```bibtex
@article{Shen2026_WE0913A,
  author  = {Shen, Ming and Liu, Junchi and Ge, Liang and Bai, Chunhai and Li, Zhenwei},
  title   = {Spin-Axis-Resolved Solar Radiation Pressure Orbit Determination of Lunar Impactor {WE0913A}},
  journal = {Advances in Space Research},
  year    = {2026},
  note    = {Submitted}
}
```
