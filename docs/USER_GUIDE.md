# Apsis 完整使用指南（Web GUI + 极简 CLI + 全工况教程）

本文档面向第一次接触 `apsis` 的使用者，提供**零第三方依赖 Web 控制台（推荐）**、**6 行极简 CLI 入口**、以及**五大轨道工况（近地 GNSS / SLR / 多源混合 / 地月 Cislunar / 纯预报）**的照葫芦画瓢使用说明。文中所有路径均为相对于 `apsis` 仓库根目录的**相对路径**，不包含任何个人机器绝对路径。

---

## 1. 核心设计原则

1. **两种底层计算模式：`--od`（定轨）与 `--forecast`（纯预报）**
   - `--od`：批处理精密定轨；当 `forecast_days > 0` 时，自动以收敛后的末端状态继续积分导出 `.forecast.csv`。
   - `--forecast`：纯初值外推预报（支持从历史 `fit.solution.json` 一键热启动）。
2. **默认只估计物理参数 $C_d$ 和 $C_r$，默认关闭经验 RTN**
   - 所有正常定轨与预报均默认 `estimate_cd = .true.`、`estimate_cr = .true.`、`estimate_rtn = .false.`。
   - 经验 RTN 仅保留给显式勾选/指定“弧段内拟合诊断”的专项测试；在预报段（`t > span_s`）分段经验力自动归零。
3. **相对路径免配置 + 卫星目录自动填充**
   - 常用卫星质量、Box-Wing/Sentman 几何、分时段天线相位中心与偏心统一维护在 [`data/satellites/catalog.json`](../data/satellites/catalog.json) 中。
   - EOP 定向切片、GFZ 因果空间天气驱动、SP3 边缘裁剪、以及初值 6 维 GCRS 状态（GNSS 工况）均可自动生成。

---

## 2. 编译与回归验证（首次使用运行一次）

### 环境要求
- `gfortran >= 10`（Windows 推荐 MSYS2 UCRT64；Linux/macOS 使用系统 `gfortran`）
- `Python 3.10+`（**仅需标准库，无需安装任何第三方 GUI 或科学计算包**）

### 编译与测试命令
在 `apsis` 仓库根目录下执行：

```bash
# 1) 编译 NRLMSIS 2.1 默认版本主程序 + 全部 10 个测试程序
python tools/build_apsis.py --atmosphere nrlmsis21 --build-tests

# 2) 运行全套 10 项 Fortran 回归测试（自动解析当前仓库为数据根目录）
python tools/run_regression.py
```

（可选）验证 Jacchia-Roberts (`jr`) 大气模型后切回 `nrlmsis21`：
```bash
python tools/build_apsis.py --atmosphere jr --build-tests && python tools/run_regression.py
python tools/build_apsis.py --atmosphere nrlmsis21 --build-tests
```

---

## 3. 方式一：打开可视化 Web GUI（最推荐）

在 `apsis` 仓库根目录下运行：
```bash
python tools/apsis_gui.py
```
浏览器会自动打开 `http://127.0.0.1:8765/`（若在远程服务器运行，加 `--no-browser` 并通过 SSH 端口转发访问）。

### Web 控制台能做什么？
1. **顶部 5 大工况一键切换**：`近地 GNSS` / `近地 SLR (CRD)` / `近地多源混合` / `地月 Cislunar` / `纯预报 Forecast`。
2. **卫星平台下拉自动带出参数**：选择 `SENTINEL-3A`、`SENTINEL-3B`、`HY-2A`、`LAGEOS-1` 等即自动加载对应质量、Sentman/Box-Wing 气动与光压模型、接收机 ANTEX 及分时段偏心。
3. **内置文件/目录浏览弹窗**：点击输入框右侧 `浏览` 按钮即可点选相对路径，无需手敲长路径。
4. **一键加载示例**：切换顶部任意工况 Tab 后点击 `加载当前工况示例`，即可自动填入对应工况的可运行配置与仓库内示例数据路径，再点 `一键运行` 即可看到实时迭代日志、`Cd`/`Cr`/`WRMS` 结果卡片与预报 `sigma_3d_m` 曲线。
5. **物理策略保护**：高级选项默认锁定在“仅估计 `Cd + Cr`（推荐默认）”，只有在显式切换“弧段内诊断”时才开放分段 RTN。

---

## 4. 方式二：6 行极简 CLI（`tools/apsis_run.py`）

对于批处理或自动化脚本，推荐使用统一前端 `tools/apsis_run.py`，支持**全部 5 大工况**的极简 JSON 配置。

### 4.1 工况 1：近地 GNSS 定轨 + 因果预报（自动算初值、自动切 EOP/GFZ）
仓库自带示例 [`examples/job_s3a_minimal.json`](../examples/job_s3a_minimal.json) 只有 6 行有效字段：
```json
{
  "workflow": "gnss_od",
  "satellite_id": "SENTINEL-3A",
  "obs_file": "test/data/sentinel3a/2026-05-20/prepared_pod_23h_30s/s3a_gnss_30s.obs",
  "nav_dir": "test/data/sentinel3a/2026-05-20/navigation",
  "attitude_file": "test/data/sentinel3a/2026-05-20/attitude/S3A_OPER_AUX_PROQUA_POD__20260521T104040_V20260519T235942_20260520T235941.DBL",
  "forecast_days": 6.0
}
```
运行：
```bash
python tools/apsis_run.py examples/job_s3a_minimal.json --output experiments/s3a_001
```
`apsis_run.py` 会自动完成：SP3/CLK/ATX/OSB 扫描匹配 → 裁剪边缘 30 分钟观测 → 用 8 历元二体+J2 拟合伪距 SPP 自动生成 GCRS 初值 → 提取 24h 姿态四元数 → 生成 EOP 与因果 GFZ 空间天气驱动 → 留痕运行 `apsis`（Windows 下为 `apsis.exe`）（实测 Fit Arc `10.92 cm`，Day +1..+4 预报 `2.50 / 7.26 / 5.16 / 11.60 m`）。
> 若手头已有精密初值 `epoch_utc` 和 `state`（或已有 CODE `.BIA` 文件），也可直接写进 JSON 覆盖默认值。

### 4.2 工况 2：近地 SLR 激光测距（ILRS CRD v1/v2）
仓库提供模板 [`examples/job_slr_crd.json`](../examples/job_slr_crd.json)：
```json
{
  "workflow": "slr_crd",
  "satellite_id": "LAGEOS-1",
  "obs_file": "test/data/observations/crd_small.np2",
  "od_data_dir": "data/od"
}
```
> 说明：`test/data/observations/crd_small.np2` 为仓库自带的 2 点 LAGEOS-1 CRD v2 样本。若执行完整 ILRS SLR 定轨，请在 `od_data_dir` 中放入对应的 ILRS 测站坐标目录（TRF）与偏心文件，并在 `data/od/auxiliary.nml` 中配置（可选附加 `"warm_start_file"` 与 `"forecast_policy_file"`）。

### 4.3 工况 3：近地多源混合定轨（`RANGE + RANGE_RATE + RADEC + AZEL` / VLBI）
仓库自带可直接运行的示例 [`examples/job_mixed_near_earth.json`](../examples/job_mixed_near_earth.json)（基于 `examples/data/mixed_ne/` 下的 96 条混合观测）：
```bash
python tools/apsis_run.py examples/job_mixed_near_earth.json --output experiments/ex_mixed_ne
```
实测收敛结果：`converged = true`、`8` 次迭代、`rms = 0.136 m`、`wrms = 0.00385`（同时支持 CCSDS TDM v2.0、测站 `azel_bias_groups` 与 `vlbi_clock_groups`）。

### 4.4 工况 4：地月 / 深空定轨与预报（Cislunar `BCRS_REL`）
仓库自带可直接运行的示例 [`examples/job_cislunar_od.json`](../examples/job_cislunar_od.json)（基于 `examples/data/cislunar/` 下的 128 条混合地月观测 + `DE430`）：
```bash
python tools/apsis_run.py examples/job_cislunar_od.json --output experiments/ex_cislunar
```
实测收敛结果：`observations = 128`、`rms_range_m = 4.95e-7 m`、`rms_radec_arcsec = 3.92e-8"`；默认导出 `BCRS` 结果的同时自动附带严格整分钟 `GCRS` 星历 `fit.gcrs.csv`。

### 4.5 工况 5：纯轨道预报（支持近地 / 地月 & `fit.solution.json` 热启动）
仓库提供两套可直接运行的纯预报示例：
- **近地 6 天预报（Sentinel-3A）**：[`examples/job_forecast_ne.json`](../examples/job_forecast_ne.json)
  ```bash
  python tools/apsis_run.py examples/job_forecast_ne.json --output experiments/ex_forecast_ne
  ```
- **地月 3 天预报（DE430 + 整分钟 GCRS 输出）**：[`examples/job_forecast_cislunar.json`](../examples/job_forecast_cislunar.json)
  ```bash
  python tools/apsis_run.py examples/job_forecast_cislunar.json --output experiments/ex_forecast_cislunar
  ```

若需要从历史定轨解热启动预报，只需在 JSON 中指定 `warm_start_json`（自动读取收敛后的 `state`、`epoch_utc`、`cd_values`、`cr_scale`）：
```json
{
  "workflow": "forecast",
  "regime": "near-earth",
  "satellite_id": "SENTINEL-3A",
  "warm_start_json": "experiments/s3a_001/fit.solution.json",
  "forecast_days": 6.0
}
```

---

## 5. 输出文件与离线真值评估

每次运行后，输出目录下会生成：
- **`fit.solution.json`**：收敛状态、迭代次数、`wrms`、初始历元 GCRS `state`、`formal_sigma`、物理 `cd_values` 与 `cr_scale`。
- **`fit.orbit.csv`**：定轨弧段 GCRS 星历（`t_s, utc, x_gcrs_m, y_gcrs_m, z_gcrs_m, vx_gcrs_m_s, vy_gcrs_m_s, vz_gcrs_m_s`）。
- **`fit.forecast.csv`**（当 `forecast_days > 0`）：预报星历（含协方差映射的 `sigma_r_m, sigma_t_m, sigma_n_m, sigma_3d_m`）。
- **`fit.residuals.csv`**：逐历元观测残差。
- **`run/receipt.json` / `run/stdout.log`**：完整运行计时、命令行、输入 SHA-256 与标准输出日志。

若有参考真值（例如 ESA `AUX_POEORB` 经 `tools/prepare_sentinel3a_poe.py` + `tools/export_poe_validation_reference.exe` 转为 GCRS TT CSV），可直接评估精度：
```bash
python examples/eval_orbit_vs_poe.py <poe_gcrs_tt.csv> <out_dir>/fit.orbit.csv <out_dir>/fit.forecast.csv
```

---

## 6. 进阶：底层原生 Fortran Namelist 与 CLI 说明

若需绕过 `apsis_run.py` 直接调用 `apsis`（Windows 下为 `apsis.exe`，所有相对路径均会自动基于 `--data-root` 解析）：
```bash
# 统一定轨模式（自动或显式指定体制）
build/apsis_gfortran/apsis --od <config.nml> --regime auto --output <out_prefix> --data-root .

# 统一纯预报模式
build/apsis_gfortran/apsis --forecast <config.nml> --regime auto --output <ephemeris.csv> --data-root .
```
完整字段定义可参见 `examples/run_sentinel3a_example.py` 中生成的 `&near_earth_od` 模板，或查看各工况 `apsis_run.py --dry-run` 自动展开生成的 `.nml` 文件。

---

## 7. 常见排查（FAQ）

1. **报错 `atmosphere-driver payload size mismatch`**  
   手动编写 `.series` 时使用了 Windows `CRLF (\r\n)` 换行。请使用 `apsis_run.py` 自动生成，或确保文件为 `LF (\n)` 且 `.manifest` 中 `byte_size` / `sha256` / `record_count` 精确匹配。
2. **报错 `SP3 query is outside satellite interval`**  
   单日 SP3 首尾缺少插值节点。使用 `apsis_run.py` 会自动裁剪观测至 SP3 有效区间内（首尾各留 30 分钟余量）。
3. **报错 `output already exists: ...solution.json`**  
   防覆写保护，请更换新的 `--output` 目录。
4. **如何扩展自定义卫星？**  
   在 [`data/satellites/catalog.json`](../data/satellites/catalog.json) 中复制一段卫星条目，修改 `mass_kg`、面积参数、天线类型与 `antenna_body_offset_m`（`ARP - CoG`）后重启 GUI 即可在下拉框直接选用。
