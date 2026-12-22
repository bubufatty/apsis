<p align="center">
  <img src="assets/apsis-icon-256.png" alt="Apsis icon" width="128" height="128" />
</p>

<h1 align="center">Apsis</h1>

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
./deploy.sh        # Linux / macOS (creates .venv, installs deps, builds apsis, runs WE0913A verify)
.\deploy.ps1       # Windows PowerShell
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

# 4. Or run the 6-line minimal Sentinel-3A GNSS OD + 6-day forecast example from CLI
python tools/apsis_run.py examples/job_s3a_minimal.json --output experiments/s3a_001
```

## Featured Examples

### WE0913A Spin-Axis-Resolved 3D-SRP Cislunar OD (`examples/we0913a_spin_srp_od/`)

Full reproducibility package accompanying *Spin-Axis-Resolved Solar Radiation Pressure Orbit Determination of Lunar Impactor WE0913A* (Shen et al., 2026, submitted to *Advances in Space Research*). See [`examples/we0913a_spin_srp_od/README.md`](examples/we0913a_spin_srp_od/README.md) for directory structure, data schemas, and citations.

#### 1. 真正从观测数据重新定轨、解算自转轴并预报（调用 `Apsis` 引擎）
前置准备：已编译 `apsis` 并通过 `python deploy.py --fetch-data` 下载外部 NASA 星历/月球重力场。
```bash
cd examples/we0913a_spin_srp_od

# 从统一表出发，零硬编码初值：
#   Step 1: 209 点测光 -> 自转周期
#   Step 2: 1 月 15–20 日 pseudo-MPEC 纯角度 Gauss IOD
#   Step 3: Stage-1 apsis 定轨 (111 条 pseudo-MPEC Cannonball)
#   Step 4: Stage-2 apsis 联合定轨 (全部 296 条观测 + BVH 3D-SRP 力表)
# （可选模型：cannonball | free_cylinder | cz3c_eng | cz3c_eng_therm | falcon9_eng | falcon9_eng_therm）
python run_we0913a_od.py --model cz3c_eng
# 输出：runs/cz3c_eng/fit.solution.json, fit.residuals.csv, fit.forecast.csv
```

#### 2. 独立绘图（Figures 1–6，与计算/定轨脚本完全分离）
```bash
cd examples/we0913a_spin_srp_od
python scripts/reproduce_paper_figures.py
# 输出至 ./reproduced_figures/
```

#### 3. 零编译归档一致性核验（仅核对归档 JSON/CSV 与论文表格）
```bash
cd examples/we0913a_spin_srp_od
pip install -r requirements.txt
python reproduce_we0913a.py
# 加 --live-horizons 可同时实时抽检 NASA JPL Horizons API
```

#### 3. 也可逐项单独运行验证脚本
在 `examples/we0913a_spin_srp_od/` 目录下依次运行：
```bash
# (1) 核验论文 Tables 1, 3, 4, 5, 6 与正式协方差椭圆（v7, N=296）
python scripts/verify_all_paper_tables.py

# (2) 独立复算自转周期 (P_full = 179.805 s, R^2 = 0.890) 与前后不对称性
python scripts/reproduce_period_photometry.py

# (3) 独立核验 Blender BVH 3D-SRP 力表与解析平板自转圆柱体解的一致性
python scripts/verify_srp_tables.py

# (4) 核验 4 望远镜真 WGS84 穹顶坐标下的 NASA JPL Horizons 独立基准
#     加 --live-horizons 可实时抽检 Horizons API
python scripts/verify_horizons_benchmark.py
```

#### 4. 可选：重建三维模型与 BVH 光线追踪 SRP 力表（需 Blender 4.4+）
```bash
cd examples/we0913a_spin_srp_od
blender --background --python scripts/blender/build_cz3c_stage3_blender.py
blender --background --python scripts/blender/convert_falcon9_blender.py
blender --background --python scripts/blender/blender_raytrace_srp_table.py
```

#### 5. 可选：编译 `Apsis` 引擎并获取外部星历/月球重力场
若要从零编译并运行 `Apsis` Fortran 定轨/预报或 10 项回归测试，可在仓库根目录执行：
```bash
python deploy.py --fetch-data --build-tests --tests
```
`tools/fetch_data.py` 会直接从 NASA JPL NAIF / PDS Geosciences 官方源下载 `de430.bsp`、`de442s.bsp`、`gggrx_1200a_sha.tab`、`moon_pa_de440_200625.bpc` 并做 SHA-256 校验（不随仓库再分发第三方大二进制）。

#### 主要复现指标对照（True WGS84 Per-Dome, v7 `N=296`, 无 CF25, 兴隆 2.16 m 为 `XL216`）

| 模型 / 基准 | χ² / dof | 球面月球 LROC 误差 | SLDEM2015 DEM LROC 误差 |
| :--- | :---: | :---: | :---: |
| Cannonball SRP baseline | 505.27 / 584 | 6.125 km | 5.621 km |
| Constant Sun-RTN empirical | 435.77 / 581 | 8.098 km | 7.534 km |
| Free smooth spin-cylinder (`L/D ∈ [3,6]`) | 436.03–436.14 / 582 | 3.425–3.682 km | 2.948–3.214 km |
| **Closed-loop 3D-SRP (CZ-3C Stage 3, 4 variants)** | 439.23–440.27 / 582 | **1.016–1.381 km** | **0.616–0.907 km** |
| **Closed-loop 3D-SRP (Falcon 9 Stage 2, 4 variants)** | 439.17–440.76 / 582 | **1.406–1.630 km** | **1.497–1.766 km** |
| **Independent `Apsis` validation vs. JPL Horizons** | 2022 CJ5 (`N=244`) | **1.94 m / 1.38 mas** | `<0.02 mas` inter-dome; `0.97 mm` 71 d round-trip |

数据目录说明：`data/we0913a_unified_measurements.csv` 为**统一原始测量表**（共 326 行，通过 `use_astrometry` / `use_photometry` 质量标识筛选：天测 `296` 行 = `111` 条 Bill Gray 伪 MPEC + `185` 条国内四台望远镜 Gaia DR3；测光 `209` 行；含 `filter`、`mag_band`、`mag_gaia_g` 字段，不含 `CF25`，兴隆 2.16 m 为 `XL216`）。`data/we0913a_pseudo_mpec_jan2022.csv` 同时保留独立的 111 条 Bill Gray (Project Pluto) 伪 MPEC 原始归档。

## License & Provenance
Apsis original code is released under the MIT License (`LICENSE`). See `THIRD_PARTY_NOTICES.md` for bundled scientific libraries (IAU SOFA, Reference LAPACK, NRLMSIS 2.1) and external data notices.
