"""Zero-dependency cross-platform Mission Control Web GUI for Apsis."""
from __future__ import annotations

import argparse
import atexit
import csv
import datetime as dt
import hmac
import http.server
import io
import json
import math
import mimetypes
import os
import pathlib
import platform
import re
import secrets
import shutil
import signal
import socket
import socketserver
import subprocess
import sys
import tempfile
import threading
import time
import urllib.parse
import webbrowser
import zipfile

TOOLS_DIR = pathlib.Path(__file__).resolve().parent
REPO_ROOT = TOOLS_DIR.parents[0]
WEB_DIR = TOOLS_DIR / "web"
SERVER_START_TIME = time.time()
EARTH_RADIUS_M = 6378137.0
ADMIN_TOKEN = ""


def _init_admin_token(cli_token: str = "") -> str:
    token = (cli_token or os.environ.get("APSIS_GUI_ADMIN_TOKEN") or "").strip()
    if token:
        return token
    token_file = pathlib.Path.home() / ".apsis_gui_admin_token"
    try:
        if token_file.exists():
            saved = token_file.read_text(encoding="utf-8").strip()
            if saved:
                return saved
        token = secrets.token_urlsafe(12)
        token_file.write_text(token + "\n", encoding="utf-8")
        try:
            os.chmod(token_file, 0o600)
        except Exception:
            pass
        return token
    except Exception:
        return secrets.token_urlsafe(12)


def _sanitize_client_id(raw: str | None) -> str:
    s = re.sub(r"[^A-Za-z0-9_-]", "", str(raw or "").strip())
    return s[:64]


def _read_run_owner(run_dir: pathlib.Path) -> str:
    owner_file = run_dir / ".apsis_owner.json"
    if not owner_file.exists():
        return ""
    try:
        data = json.loads(owner_file.read_text(encoding="utf-8"))
        return _sanitize_client_id(data.get("client_id"))
    except Exception:
        return ""


def _write_run_owner(run_dir: pathlib.Path, client_id: str) -> None:
    cid = _sanitize_client_id(client_id)
    if not cid:
        return
    try:
        run_dir.mkdir(parents=True, exist_ok=True)
        (run_dir / ".apsis_owner.json").write_text(
            json.dumps({"client_id": cid, "created_at": time.time()}, ensure_ascii=False),
            encoding="utf-8",
        )
    except Exception:
        pass

sys.path.insert(0, str(TOOLS_DIR))
import apsis_run  # noqa: E402

STATE_LOCK = threading.Lock()
CURRENT_RUN = {
    "running": False,
    "pid": None,
    "proc": None,
    "out_dir": "",
    "workflow": "",
    "started_at": None,
    "finished_at": None,
    "logs": [],
    "exit_code": None,
    "error": "",
}


def _terminate_proc_tree(proc: subprocess.Popen | None) -> None:
    """Terminate solver subprocess and all its children (never orphan apsis)."""
    if proc is None or proc.poll() is not None:
        return
    try:
        if os.name == "nt":
            subprocess.run(
                ["taskkill", "/PID", str(proc.pid), "/T", "/F"],
                capture_output=True,
                check=False,
                timeout=3,
            )
        else:
            try:
                pgid = os.getpgid(proc.pid)
                os.killpg(pgid, signal.SIGTERM)
            except ProcessLookupError:
                return
            except Exception:
                proc.terminate()
            try:
                proc.wait(timeout=2.5)
            except subprocess.TimeoutExpired:
                try:
                    os.killpg(os.getpgid(proc.pid), signal.SIGKILL)
                except Exception:
                    proc.kill()
    except Exception:
        try:
            proc.kill()
        except Exception:
            pass


def _cleanup_active_run() -> None:
    with STATE_LOCK:
        proc = CURRENT_RUN.get("proc")
    if proc is not None:
        _terminate_proc_tree(proc)


def append_log(line: str):
    with STATE_LOCK:
        CURRENT_RUN["logs"].append(line.rstrip("\r\n"))
        if len(CURRENT_RUN["logs"]) > 3000:
            CURRENT_RUN["logs"] = CURRENT_RUN["logs"][-3000:]


def validate_job(job: dict) -> str | None:
    if not isinstance(job, dict):
        return "任务配置格式无效"
    wf = job.get("workflow", "")
    if wf in ("gnss_od", "slr_crd", "mixed_near_earth", "cislunar_od"):
        obs = str(job.get("obs_file") or "").strip()
        obs_items = apsis_run.split_multi_paths(obs)
        if not obs_items:
            return "缺少观测文件 (obs_file)：请填写路径、浏览选择、上传文件，或先点击「加载当前工况示例」"
        for item in obs_items:
            obs_path = apsis_run.resolve_input_path(item, REPO_ROOT)
            if not obs_path.exists():
                return f"观测文件不存在：{item}"
    if wf == "gnss_od":
        has_nav = bool(str(job.get("nav_dir") or "").strip())
        has_sp3 = bool(str(job.get("gnss_sp3_file") or "").strip())
        if not has_nav and not has_sp3:
            return "GNSS 定轨需要导航产品目录 (nav_dir) 或 SP3/CLK 文件"
    if wf == "cislunar_od" and not str(job.get("epoch_utc") or "").strip() and not str(job.get("warm_start_json") or "").strip():
        return "缺少初值历元 (epoch_utc) 或热启动解 (warm_start_json)"
    if wf == "forecast":
        has_warm = bool(str(job.get("warm_start_json") or "").strip())
        has_tle = bool(job.get("init_source") == "auto_tle" or (job.get("tle_line1") and job.get("tle_line2")))
        if not has_warm and not has_tle:
            if not str(job.get("epoch_utc") or "").strip():
                return "纯预报需要初值历元 (epoch_utc) 或热启动解 (warm_start_json)"
            st = job.get("state")
            if not isinstance(st, list) or len(st) != 6 or any(x is None or (isinstance(x, float) and math.isnan(x)) for x in st):
                return "纯预报需要 6 维初始状态 [x, y, z, vx, vy, vz]（或提供热启动解 / TLE）"
    return None


def _tail_file_lines(path: pathlib.Path, offset: int) -> tuple[int, list[str]]:
    if not path.exists():
        return offset, []
    try:
        with path.open("rb") as f:
            f.seek(offset)
            chunk = f.read()
        if not chunk:
            return offset, []
        # Only consume up to the last newline so partial lines aren't split mid-UTF8
        last_nl = chunk.rfind(b"\n")
        if last_nl == -1:
            return offset, []
        consumed = chunk[: last_nl + 1]
        lines = consumed.decode("utf-8", errors="replace").splitlines()
        return offset + len(consumed), lines
    except Exception:
        return offset, []


def run_job_thread(job: dict, out_dir: pathlib.Path):
    try:
        append_log(f"[apsis_gui] 正在准备任务目录: {apsis_run.to_posix_rel_or_abs(out_dir, REPO_ROOT)} ...")
        try:
            out_dir.mkdir(parents=True, exist_ok=True)
            (out_dir / "job_config.json").write_text(
                json.dumps(job, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
            )
        except Exception:
            pass
        cmd, nml_path, inputs = apsis_run.build_job(job, REPO_ROOT, out_dir)
        if nml_path:
            append_log(f"[apsis_gui] 已生成配置文件: {apsis_run.to_posix_rel_or_abs(nml_path, REPO_ROOT)}")
            try:
                for nml_ln in nml_path.read_text(encoding="utf-8", errors="ignore").splitlines():
                    if nml_ln.strip():
                        append_log(f"[detail] {nml_ln}")
            except Exception:
                pass
        append_log("[detail] 执行命令: " + " ".join(cmd))

        receipt_dir = out_dir / "run"
        receipt_cmd = [sys.executable, str(TOOLS_DIR / "run_with_receipt.py"), "--output", str(receipt_dir)]
        for inp in inputs:
            receipt_cmd += ["--input", str(inp)]
        receipt_cmd += ["--"] + cmd

        env = os.environ.copy()
        env["GFORTRAN_UNBUFFERED_ALL"] = "y"
        env["PYTHONUNBUFFERED"] = "1"
        env.setdefault("OMP_NUM_THREADS", str(min(16, max(2, os.cpu_count() or 4))))
        env.setdefault("OMP_WAIT_POLICY", "PASSIVE")

        popen_kwargs: dict = {
            "cwd": str(REPO_ROOT),
            "stdout": subprocess.PIPE,
            "stderr": subprocess.STDOUT,
            "text": True,
            "bufsize": 1,
            "env": env,
        }
        if os.name == "nt":
            popen_kwargs["creationflags"] = getattr(subprocess, "CREATE_NEW_PROCESS_GROUP", 0)
        else:
            popen_kwargs["start_new_session"] = True

        proc = subprocess.Popen(receipt_cmd, **popen_kwargs)
        with STATE_LOCK:
            CURRENT_RUN["proc"] = proc
            CURRENT_RUN["pid"] = proc.pid

        append_log("[apsis_gui] 求解器已启动，正在实时读取输出日志...")

        def _drain_proc_stdout():
            if proc.stdout is None:
                return
            for line in proc.stdout:
                append_log(line)

        drain_t = threading.Thread(target=_drain_proc_stdout, daemon=True)
        drain_t.start()

        stdout_log = receipt_dir / "stdout.log"
        stderr_log = receipt_dir / "stderr.log"
        off_out = 0
        off_err = 0

        while proc.poll() is None:
            off_out, lines_out = _tail_file_lines(stdout_log, off_out)
            for ln in lines_out:
                append_log(ln)
            off_err, lines_err = _tail_file_lines(stderr_log, off_err)
            for ln in lines_err:
                append_log(f"[stderr] {ln}")
            time.sleep(0.25)

        drain_t.join(timeout=2.0)
        # Final flush of any remaining bytes without trailing newline
        for path, off, prefix in ((stdout_log, off_out, ""), (stderr_log, off_err, "[stderr] ")):
            if path.exists():
                try:
                    rem = path.read_bytes()[off:].decode("utf-8", errors="replace").splitlines()
                    for ln in rem:
                        append_log(f"{prefix}{ln}")
                except Exception:
                    pass

        rc = proc.wait()
        if rc == 0:
            sol_p = out_dir / "fit.solution.json"
            if sol_p.exists():
                try:
                    sol_d = json.loads(sol_p.read_text(encoding="utf-8"))
                    append_log(
                        f"[detail] 解摘要: n_obs={sol_d.get('n_obs')} downweighted={sol_d.get('n_downweighted')} "
                        f"sigma_3d_pos={sol_d.get('sigma_3d_pos_m')}m sigma_3d_vel={sol_d.get('sigma_3d_vel_m_s')}m/s "
                        f"cr_scale={sol_d.get('cr_scale')}"
                    )
                    if sol_d.get("covariance"):
                        append_log(f"[detail] 协方差矩阵: {len(sol_d['covariance'])}x{len(sol_d['covariance'])} ({', '.join(sol_d.get('covariance_params', []))})")
                except Exception:
                    pass
            res_p = out_dir / "fit.residuals.csv"
            if res_p.exists():
                try:
                    by_st: dict[str, list[float]] = {}
                    with res_p.open("r", encoding="utf-8", errors="ignore") as rf:
                        for row in csv.DictReader(rf):
                            by_st.setdefault(row.get("station", "?"), []).append(float(row["resid"]))
                    if by_st:
                        append_log(f"[detail] 分测站残差统计 ({len(by_st)} 个测站):")
                        for st_k, vals in sorted(by_st.items()):
                            n_v = len(vals)
                            mu = sum(vals) / n_v
                            sd = math.sqrt(sum((v - mu) ** 2 for v in vals) / n_v)
                            mx = max(abs(v) for v in vals)
                            append_log(f"[detail]   station {st_k:>3}: n={n_v:>4}  mean={mu:+.4f}m  std={sd:.4f}m  max={mx:.4f}m")
                except Exception:
                    pass
        if rc == 0 and (out_dir / "fit.forecast.csv").exists():
            sat_id = str(job.get("satellite_id") or "").strip()
            try:
                import fetch_reference_ephemeris
                append_log(f"[apsis_gui] 正在根据目标 ({sat_id or '未知'}) 自动检查并拉取外部事后精密星历...")
                ev = fetch_reference_ephemeris.evaluate_forecast_with_online_reference(out_dir, REPO_ROOT, sat_id)
                if ev.get("ok"):
                    append_log(
                        f"[apsis_gui] 外部参考星历对比完成 ({ev.get('reference_name')}): "
                        f"3D RMS={ev.get('rms_3d_m'):.4f} m (R={ev.get('rms_r_m'):.4f} / "
                        f"T={ev.get('rms_t_m'):.4f} / N={ev.get('rms_n_m'):.4f} m, {ev.get('n_matched')}点)"
                    )
                    ser = ev.get("series") or []
                    if ser:
                        step = max(1, len(ser) // 7)
                        append_log(f"[detail] 外部参考逐日抽样误差 ({ev.get('reference_frame')}):")
                        for pt in ser[::step]:
                            append_log(f"[detail]   day={pt['day']:5.2f}  3D={pt['s3d']:.4f}m  R={pt['sr']:.4f}m  T={pt['st']:.4f}m  N={pt['sn']:.4f}m")
                else:
                    append_log(f"[apsis_gui] {ev.get('error', '未获取到外部事后精密星历，保持协方差外推形式误差 (1σ)')}")
            except Exception as exc_ref:
                append_log(f"[apsis_gui] 外部参考星历自动拉取跳过: {exc_ref}")
        with STATE_LOCK:
            CURRENT_RUN["exit_code"] = rc
            CURRENT_RUN["running"] = False
            CURRENT_RUN["proc"] = None
            CURRENT_RUN["finished_at"] = time.time()
        append_log(f"[apsis_gui] 任务结束，退出码 {rc}")
    except Exception as exc:
        append_log(f"[apsis_gui] ERROR: {exc}")
        with STATE_LOCK:
            CURRENT_RUN["error"] = str(exc)
            CURRENT_RUN["exit_code"] = -1
            CURRENT_RUN["running"] = False
            CURRENT_RUN["proc"] = None
            CURRENT_RUN["finished_at"] = time.time()


def _iter_non_comment_lines(path: pathlib.Path):
    with path.open("r", encoding="utf-8", errors="replace") as f:
        for line in f:
            stripped = line.strip()
            if not stripped or stripped.startswith("#"):
                continue
            yield line


def _pick_first_float(row: dict, keys: list[str], default: float | None = None) -> float | None:
    for k in keys:
        val = row.get(k)
        if val is not None and str(val).strip() != "":
            try:
                return float(val)
            except ValueError:
                continue
    return default


def _parse_orbit_csv(csv_path: pathlib.Path) -> tuple[list[dict], list[dict], dict]:
    sigma_pts: list[dict] = []
    track_pts: list[dict] = []
    summary: dict = {"source_file": csv_path.name, "total_points": 0}
    try:
        reader = csv.DictReader(_iter_non_comment_lines(csv_path))
        rows = list(reader)
        summary["total_points"] = len(rows)
        if not rows:
            return sigma_pts, track_pts, summary

        # Compute global min/max altitude and speed across all rows
        min_r = float("inf")
        max_r = 0.0
        min_v = float("inf")
        max_v = 0.0
        min_day = 0.0
        max_day = 0.0

        track_step = max(1, len(rows) // 4500)
        sigma_step = max(1, len(rows) // 240)
        for idx, row in enumerate(rows):
            x = _pick_first_float(row, ["x_gcrs_m", "x_m", "x_bcrs_m", "rx_m"])
            y = _pick_first_float(row, ["y_gcrs_m", "y_m", "y_bcrs_m", "ry_m"])
            z = _pick_first_float(row, ["z_gcrs_m", "z_m", "z_bcrs_m", "rz_m"])
            vx = _pick_first_float(row, ["vx_gcrs_m_s", "vx_m_s", "vx_bcrs_m_s"])
            vy = _pick_first_float(row, ["vy_gcrs_m_s", "vy_m_s", "vy_bcrs_m_s"])
            vz = _pick_first_float(row, ["vz_gcrs_m_s", "vz_m_s", "vz_bcrs_m_s"])
            lead_s = _pick_first_float(row, ["lead_s", "tdb_seconds", "t_s", "elapsed_s"], 0.0) or 0.0
            day = lead_s / 86400.0
            min_day = min(min_day, day)
            max_day = max(max_day, day)

            r_m = math.sqrt(x * x + y * y + z * z) if (x is not None and y is not None and z is not None) else None
            v_ms = math.sqrt(vx * vx + vy * vy + vz * vz) if (vx is not None and vy is not None and vz is not None) else None
            if r_m is not None:
                min_r = min(min_r, r_m)
                max_r = max(max_r, r_m)
            if v_ms is not None:
                min_v = min(min_v, v_ms)
                max_v = max(max_v, v_ms)

            if (idx % track_step == 0 or idx == len(rows) - 1) and r_m is not None:
                track_pts.append({
                    "utc": (row.get("utc") or row.get("epoch_utc") or "").strip(),
                    "day": round(day, 5),
                    "x_km": round(x / 1000.0, 3),
                    "y_km": round(y / 1000.0, 3),
                    "z_km": round(z / 1000.0, 3),
                    "r_km": round(r_m / 1000.0, 3),
                    "alt_km": round((r_m - EARTH_RADIUS_M) / 1000.0, 3),
                    "speed_kms": round((v_ms or 0.0) / 1000.0, 4),
                })
            if idx % sigma_step == 0 or idx == len(rows) - 1:
                s3d = _pick_first_float(row, ["sigma_3d_m"])
                if s3d is not None:
                    sigma_pts.append({
                        "utc": (row.get("utc") or "").strip(),
                        "day": round(day, 4),
                        "s3d": s3d,
                        "sr": _pick_first_float(row, ["sigma_r_m"], 0.0) or 0.0,
                        "st": _pick_first_float(row, ["sigma_t_m"], 0.0) or 0.0,
                        "sn": _pick_first_float(row, ["sigma_n_m"], 0.0) or 0.0,
                    })

        if min_r < float("inf"):
            summary["periapsis_alt_km"] = round((min_r - EARTH_RADIUS_M) / 1000.0, 2)
            summary["apoapsis_alt_km"] = round((max_r - EARTH_RADIUS_M) / 1000.0, 2)
            summary["min_r_km"] = round(min_r / 1000.0, 2)
            summary["max_r_km"] = round(max_r / 1000.0, 2)
            summary["is_cislunar"] = max_r > 100_000_000.0
        if min_v < float("inf"):
            summary["min_speed_kms"] = round(min_v / 1000.0, 4)
            summary["max_speed_kms"] = round(max_v / 1000.0, 4)
        summary["span_days"] = round(min_day if abs(min_day) > abs(max_day) else max_day, 3)
    except Exception:
        pass
    return sigma_pts, track_pts, summary


def _summarize_solution(sol: dict | None) -> dict | None:
    if not isinstance(sol, dict):
        return None
    out = dict(sol)
    # Keep payload lean when GNSS ambiguity bias arrays have hundreds of entries
    if isinstance(out.get("bias_names"), list) and len(out["bias_names"]) > 24:
        out["bias_count"] = len(out["bias_names"])
        out["bias_names"] = out["bias_names"][:12]
        if isinstance(out.get("bias_values"), list):
            out["bias_values"] = out["bias_values"][:12]
        if isinstance(out.get("bias_formal_sigma"), list):
            out["bias_formal_sigma"] = out["bias_formal_sigma"][:12]
    elif isinstance(out.get("bias_names"), list):
        out["bias_count"] = len(out["bias_names"])
    return out


_ILRS_STATION_NAMES_CACHE: dict[str, str] | None = None


def _get_ilrs_station_names() -> dict[str, str]:
    global _ILRS_STATION_NAMES_CACHE
    if _ILRS_STATION_NAMES_CACHE is not None:
        return _ILRS_STATION_NAMES_CACHE
    names: dict[str, str] = {}
    snx_p = REPO_ROOT / "data" / "itrf" / "slrecc_260527_ILRS_xyz.snx"
    if snx_p.exists():
        try:
            in_id = False
            for ln in snx_p.read_text(encoding="utf-8", errors="ignore").splitlines():
                if ln.startswith("+SITE/ID"):
                    in_id = True
                    continue
                if ln.startswith("-SITE/ID"):
                    break
                if in_id and not ln.startswith("*") and len(ln) >= 32:
                    code = ln[1:5].strip()
                    desc = ln[21:32].strip()
                    if code and desc:
                        names[code] = desc
        except Exception:
            pass
    _ILRS_STATION_NAMES_CACHE = names
    return names


def _extract_target_label(out_dir: pathlib.Path, job_cfg: dict | None = None, sol_obj: dict | None = None) -> str:
    cfg = job_cfg
    if cfg is None:
        cfg_p = out_dir / "job_config.json"
        if cfg_p.exists():
            try:
                cfg = json.loads(cfg_p.read_text(encoding="utf-8"))
            except Exception:
                cfg = None
    if isinstance(cfg, dict):
        sat = str(cfg.get("satellite") or cfg.get("target") or "").strip()
        norad = str(cfg.get("norad_id") or "").strip()
        if sat and norad and norad not in sat:
            return f"{sat} ({norad})"
        if sat:
            return sat
        if norad:
            return f"NORAD {norad}"
        wf = str(cfg.get("workflow") or "").lower()
        if "cislunar" in wf or cfg.get("regime") == "cislunar":
            return "地月目标"

    for nml_name in ("job_near_earth_od.nml", "job_slr_crd.nml", "job_gnss_od.nml", "job_cislunar_od.nml", "job_near_earth_fc.nml", "job_cislunar_fc.nml"):
        nml_p = out_dir / nml_name
        if nml_p.exists():
            try:
                txt = nml_p.read_text(encoding="utf-8", errors="ignore")
                m_sat = re.search(r"satellite\s*=\s*['\"]([^'\"]+)['\"]", txt)
                if m_sat and m_sat.group(1).strip():
                    return m_sat.group(1).strip()
                if "we0913a" in txt.lower():
                    return "WE0913A"
                if "cislunar" in nml_name:
                    return "地月目标"
            except Exception:
                pass

    eval_p = out_dir / "forecast_eval.json"
    if eval_p.exists():
        try:
            ev = json.loads(eval_p.read_text(encoding="utf-8"))
            src = str(ev.get("reference_source") or "").rstrip("/")
            if src:
                seg = src.rsplit("/", 1)[-1].upper()
                if seg:
                    return seg
        except Exception:
            pass

    if isinstance(sol_obj, dict):
        tgt = str(sol_obj.get("target") or "").strip()
        if tgt and tgt not in ("NEAR_EARTH_OD", "CISLUNAR_OD"):
            return tgt
        eng = str(sol_obj.get("engine") or "").lower()
        if "cislunar" in eng:
            return "地月目标"
    return ""


def parse_results(out_dir: pathlib.Path) -> dict:
    res: dict = {
        "out_dir": apsis_run.to_posix_rel_or_abs(out_dir, REPO_ROOT) if out_dir.exists() else "",
        "target_name": "",
        "solution": None,
        "job_config": None,
        "receipt": None,
        "forecast_sigma": [],
        "forecast_error_source": "formal_covariance",
        "forecast_error_note": "无外部事后精密星历，当前显示为协方差外推的形式误差 (1σ formal uncertainty)",
        "external_eval": None,
        "orbit_track": [],
        "moon_track": [],
        "orbit_summary": {},
        "files": [],
        "logs": [],
    }
    if not out_dir.exists() or not out_dir.is_dir():
        return res

    # Solution JSON
    for cand in (out_dir / "fit.solution.json", out_dir / "run" / "fit.solution.json"):
        if cand.exists():
            try:
                sol_obj = _summarize_solution(json.loads(cand.read_text(encoding="utf-8")))
                if isinstance(sol_obj, dict):
                    if not sol_obj.get("epoch_utc") or not sol_obj.get("state_frame"):
                        for nml_name in ("job_cislunar_od.nml", "job_near_earth_od.nml", "job_slr_crd.nml", "job_gnss_od.nml", "job_cislunar_fc.nml", "job_near_earth_fc.nml"):
                            nml_p = out_dir / nml_name
                            if nml_p.exists():
                                txt = nml_p.read_text(encoding="utf-8", errors="ignore")
                                if not sol_obj.get("epoch_utc"):
                                    m_ep = re.search(r"epoch_utc\s*=\s*['\"]([^'\"]+)['\"]", txt)
                                    if m_ep:
                                        sol_obj["epoch_utc"] = m_ep.group(1).strip()
                                if not sol_obj.get("state_frame"):
                                    m_fr = re.search(r"state_frame\s*=\s*['\"]([^'\"]+)['\"]", txt)
                                    if m_fr:
                                        sol_obj["state_frame"] = m_fr.group(1).strip()
                                break
                    if not sol_obj.get("state_frame"):
                        eng = str(sol_obj.get("engine") or "").lower()
                        sol_obj["state_frame"] = "EARTH_RELATIVE_BCRS" if "cislunar" in eng else "GCRS"
                res["solution"] = sol_obj
            except Exception:
                pass
            break

    # Saved GUI job config for one-click sharing & reproduction
    cfg_p = out_dir / "job_config.json"
    if cfg_p.exists():
        try:
            res["job_config"] = json.loads(cfg_p.read_text(encoding="utf-8"))
        except Exception:
            pass

    res["target_name"] = _extract_target_label(out_dir, res.get("job_config"), res.get("solution"))

    # Receipt JSON
    for cand in (out_dir / "run" / "receipt.json", out_dir / "receipt.json"):
        if cand.exists():
            try:
                res["receipt"] = json.loads(cand.read_text(encoding="utf-8"))
            except Exception:
                pass
            break

    # Historical stdout log if available + structured [detail] diagnostics for verbose toggle
    stdout_log = out_dir / "run" / "stdout.log"
    if stdout_log.exists():
        try:
            lines = stdout_log.read_text(encoding="utf-8", errors="replace").splitlines()
            res["logs"] = lines[-1500:]
        except Exception:
            pass
    if res["solution"]:
        sol_d = res["solution"]
        res["logs"].append(
            f"[detail] 解摘要: n_obs={sol_d.get('n_obs')} downweighted={sol_d.get('n_downweighted')} "
            f"sigma_3d_pos={sol_d.get('sigma_3d_pos_m')}m sigma_3d_vel={sol_d.get('sigma_3d_vel_m_s')}m/s "
            f"cr_scale={sol_d.get('cr_scale')}"
        )
        if sol_d.get("covariance"):
            res["logs"].append(
                f"[detail] 协方差矩阵: {len(sol_d['covariance'])}x{len(sol_d['covariance'])} "
                f"({', '.join(sol_d.get('covariance_params', []))})"
            )
    res_p = out_dir / "fit.residuals.csv"
    if res_p.exists():
        try:
            st_labels: dict[str, str] = {}
            st_cands: list[pathlib.Path] = [out_dir / "slr_stations.csv", out_dir / "mixed_stations.csv"]
            for nml_name in ("job_near_earth_od.nml", "job_cislunar_od.nml", "job_slr_crd.nml"):
                nml_p = out_dir / nml_name
                if nml_p.exists():
                    m_st = re.search(r"station_(?:csv|file)\s*=\s*['\"]([^'\"]+)['\"]", nml_p.read_text(encoding="utf-8", errors="ignore"))
                    if m_st:
                        sp = pathlib.Path(m_st.group(1).strip())
                        st_cands.insert(0, sp if sp.is_absolute() else (REPO_ROOT / sp))
            ilrs_names = _get_ilrs_station_names()
            for st_p in st_cands:
                if st_p.exists() and st_p.is_file():
                    with st_p.open("r", encoding="utf-8", errors="ignore") as sf:
                        for idx, srow in enumerate(csv.DictReader(sf), 1):
                            code = str(srow.get("code") or srow.get("station_id") or srow.get("station") or srow.get("id") or srow.get("name") or "").strip()
                            sname = str(srow.get("name") or "").strip()
                            if not sname and code in ilrs_names:
                                sname = ilrs_names[code]
                            if code:
                                st_labels[str(idx)] = f"{code} {sname}" if (sname and sname != code) else code
                    if st_labels:
                        break

            by_st: dict[str, list[float]] = {}
            with res_p.open("r", encoding="utf-8", errors="ignore") as rf:
                for row in csv.DictReader(rf):
                    by_st.setdefault(str(row.get("station", "?")).strip(), []).append(float(row["resid"]))
            if by_st:
                res["logs"].append(f"[detail] 分测站残差统计 ({len(by_st)} 个测站):")
                sorted_st = sorted(
                    by_st.items(),
                    key=lambda kv: (0, int(kv[0])) if kv[0].isdigit() else (1, kv[0]),
                )
                for st_k, vals in sorted_st:
                    n_v = len(vals)
                    mu = sum(vals) / n_v
                    sd = math.sqrt(sum((v - mu) ** 2 for v in vals) / n_v)
                    mx = max(abs(v) for v in vals)
                    st_name = st_labels.get(st_k, "")
                    st_disp = f"{st_k:>2} ({st_name})" if st_name else f"{st_k:>2}"
                    res["logs"].append(f"[detail]   station {st_disp:<22}: n={n_v:>4}  mean={mu:+.4f}m  std={sd:.4f}m  max={mx:.4f}m")
        except Exception:
            pass

    # Orbit & sigma CSVs (prefer geocentric GCRS/Earth-relative over heliocentric BCRS forecast.csv)
    csv_candidates = [
        out_dir / "fit.forecast.csv",
        out_dir / "forecast.gcrs.csv",
        out_dir / "forecast.csv",
        out_dir / "fit.gcrs.csv",
        out_dir / "fit.orbit.csv",
    ]
    chosen_csv = next((p for p in csv_candidates if p.exists() and p.stat().st_size > 0), None)
    if chosen_csv is not None:
        sigma_pts, track_pts, summary = _parse_orbit_csv(chosen_csv)
        res["forecast_sigma"] = sigma_pts
        res["orbit_track"] = track_pts
        res["orbit_summary"] = summary
        if summary.get("is_cislunar") and track_pts:
            moon_csv = out_dir / "moon_track.csv"
            exe = REPO_ROOT / "build" / "apsis_gfortran" / ("apsis.exe" if os.name == "nt" else "apsis")
            need_gen = (not moon_csv.exists()) or (moon_csv.stat().st_mtime < chosen_csv.stat().st_mtime)
            if need_gen and exe.exists():
                try:
                    with tempfile.TemporaryDirectory(prefix="apsis_moon_") as tmp_m:
                        in_utc = pathlib.Path(tmp_m) / "utc_list.csv"
                        in_utc.write_text(
                            "utc\n" + "\n".join(pt["utc"] for pt in track_pts if pt.get("utc")) + "\n",
                            encoding="utf-8",
                        )
                        tmp_moon = pathlib.Path(tmp_m) / "moon_track.csv"
                        subprocess.run(
                            [str(exe), "--moon-track", str(in_utc), "--output", str(tmp_moon), "--data-root", str(REPO_ROOT)],
                            cwd=str(REPO_ROOT),
                            capture_output=True,
                            timeout=30,
                        )
                        if tmp_moon.exists() and tmp_moon.stat().st_size > 0:
                            shutil.copy2(tmp_moon, out_dir / "moon_track.csv.tmp")
                            os.replace(out_dir / "moon_track.csv.tmp", moon_csv)
                except Exception:
                    pass
            if moon_csv.exists():
                try:
                    m_pts = []
                    with moon_csv.open("r", encoding="utf-8", errors="ignore") as mf:
                        for mr in csv.DictReader(mf):
                            m_pts.append({
                                "utc": mr["utc"].strip(),
                                "x_km": round(float(mr["moon_x_gcrs_m"]) / 1000.0, 3),
                                "y_km": round(float(mr["moon_y_gcrs_m"]) / 1000.0, 3),
                                "z_km": round(float(mr["moon_z_gcrs_m"]) / 1000.0, 3),
                            })
                    res["moon_track"] = m_pts
                except Exception:
                    pass

    # Optional external post-processed reference ephemeris evaluation (e.g. POE / CPF / SPF)
    ext_eval_path = out_dir / "forecast_eval.json"
    if ext_eval_path.exists():
        try:
            ext_eval = json.loads(ext_eval_path.read_text(encoding="utf-8"))
            if isinstance(ext_eval, dict):
                res["external_eval"] = ext_eval
                res["forecast_error_source"] = "external_reference"
                ref_name = ext_eval.get("reference_name") or ext_eval.get("reference_file") or "外部事后精密星历"
                res["forecast_error_note"] = f"已与外部事后精密星历 ({ref_name}) 对比"
        except Exception:
            pass

    # List downloadable artifact files (up to depth 2)
    files_list = []
    for p in sorted(out_dir.rglob("*")):
        if not p.is_file():
            continue
        try:
            rel_inside = p.relative_to(out_dir)
            if len(rel_inside.parts) > 2 or any(part.startswith(".") for part in rel_inside.parts):
                continue
            st = p.stat()
            files_list.append({
                "name": rel_inside.as_posix(),
                "path": apsis_run.to_posix_rel_or_abs(p, REPO_ROOT),
                "size": st.st_size,
                "mtime": st.st_mtime,
            })
        except Exception:
            continue
    res["files"] = files_list[:100]
    return res


def list_recent_runs(limit: int = 40, client_id: str = "", is_admin: bool = False) -> list[dict]:
    runs: list[dict] = []
    exp_root = REPO_ROOT / "experiments"
    if not exp_root.exists():
        return runs

    seen: set[pathlib.Path] = set()
    candidates: list[pathlib.Path] = []
    for marker in ("run/receipt.json", "fit.solution.json", "forecast.csv", "fit.forecast.csv"):
        for hit in exp_root.glob(f"*/{marker}"):
            d = hit.parents[1] if marker.startswith("run/") else hit.parent
            if d not in seen:
                seen.add(d)
                candidates.append(d)
        for hit in exp_root.glob(f"*/*/{marker}"):
            d = hit.parents[1] if marker.startswith("run/") else hit.parent
            if d not in seen:
                seen.add(d)
                candidates.append(d)

    for d in candidates:
        try:
            rel_dir = apsis_run.to_posix_rel_or_abs(d, REPO_ROOT)
            mtime = d.stat().st_mtime
            owner_id = _read_run_owner(d)
            is_owner = bool(client_id and owner_id and owner_id == client_id)
            item = {
                "dir": rel_dir,
                "name": d.name,
                "target_name": "",
                "mtime": mtime,
                "mtime_iso": dt.datetime.fromtimestamp(mtime).strftime("%Y-%m-%d %H:%M:%S"),
                "status": "unknown",
                "elapsed_s": None,
                "converged": None,
                "wrms": None,
                "has_orbit": (d / "fit.forecast.csv").exists() or (d / "forecast.csv").exists() or (d / "fit.gcrs.csv").exists(),
                "has_solution": (d / "fit.solution.json").exists(),
                "is_owner": is_owner,
                "can_delete": bool(is_admin or is_owner),
            }
            rcp_path = d / "run" / "receipt.json"
            if rcp_path.exists():
                rcp = json.loads(rcp_path.read_text(encoding="utf-8"))
                rc = rcp.get("exit_code", rcp.get("returncode"))
                item["status"] = "ok" if rc == 0 else "failed"
                item["elapsed_s"] = rcp.get("elapsed_seconds", rcp.get("duration_s"))
                item["mtime"] = max(item["mtime"], rcp_path.stat().st_mtime)
                item["mtime_iso"] = dt.datetime.fromtimestamp(item["mtime"]).strftime("%Y-%m-%d %H:%M:%S")
            sol_path = d / "fit.solution.json"
            if sol_path.exists():
                sol = json.loads(sol_path.read_text(encoding="utf-8"))
                item["converged"] = sol.get("converged", True if sol.get("engine") else None)
                item["wrms"] = sol.get("wrms")
                if item["status"] == "unknown":
                    item["status"] = "ok"
            elif item["has_orbit"] and item["status"] == "unknown":
                item["status"] = "ok"
            item["target_name"] = _extract_target_label(d, None, sol if sol_path.exists() else None)
            runs.append(item)
        except Exception:
            continue

    runs.sort(key=lambda x: x["mtime"], reverse=True)
    return runs[:limit]


def get_system_info() -> dict:
    exe_path = REPO_ROOT / "build" / "apsis_gfortran" / ("apsis.exe" if os.name == "nt" else "apsis")
    backend_file = REPO_ROOT / "build" / "apsis_gfortran" / ".atmosphere_backend"
    backend = backend_file.read_text(encoding="utf-8").strip() if backend_file.exists() else "unknown"
    try:
        usage = shutil.disk_usage(REPO_ROOT)
        disk_free_gb = round(usage.free / (1024 ** 3), 1)
        disk_total_gb = round(usage.total / (1024 ** 3), 1)
    except Exception:
        disk_free_gb = None
        disk_total_gb = None

    return {
        "hostname": socket.gethostname(),
        "platform": f"{platform.system()} {platform.release()} ({platform.machine()})",
        "python": platform.python_version(),
        "cpu_count": os.cpu_count() or 1,
        "repo_root": REPO_ROOT.as_posix(),
        "exe_ready": exe_path.exists(),
        "exe_size_mb": round(exe_path.stat().st_size / (1024 * 1024), 2) if exe_path.exists() else 0.0,
        "atmosphere_backend": backend,
        "disk_free_gb": disk_free_gb,
        "disk_total_gb": disk_total_gb,
        "uptime_s": int(time.time() - SERVER_START_TIME),
    }


def _safe_resolve_inside_repo(rel_or_abs: str) -> pathlib.Path | None:
    try:
        p = apsis_run.resolve_input_path(rel_or_abs, REPO_ROOT).resolve()
        repo_res = REPO_ROOT.resolve()
        if p == repo_res or repo_res in p.parents:
            return p
    except Exception:
        pass
    return None


class ApsisHandler(http.server.BaseHTTPRequestHandler):
    def log_message(self, format, *args):
        return

    def _client_id(self) -> str:
        return _sanitize_client_id(self.headers.get("X-Apsis-Client-Id"))

    def _is_admin(self) -> bool:
        tok = str(self.headers.get("X-Apsis-Admin-Token") or "").strip()
        return bool(ADMIN_TOKEN and tok and hmac.compare_digest(tok, ADMIN_TOKEN))

    def _send_json(self, obj, code=200):
        data = json.dumps(obj, ensure_ascii=False).encode("utf-8")
        self.send_response(code)
        self.send_header("Content-Type", "application/json; charset=utf-8")
        self.send_header("Content-Length", str(len(data)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(data)

    def _send_bytes(self, data: bytes, content_type: str, code=200, extra_headers: dict | None = None):
        self.send_response(code)
        self.send_header("Content-Type", content_type)
        self.send_header("Content-Length", str(len(data)))
        if extra_headers:
            for k, v in extra_headers.items():
                self.send_header(k, v)
        self.end_headers()
        self.wfile.write(data)

    def do_GET(self):
        parsed = urllib.parse.urlparse(self.path)
        path = parsed.path

        # Static web assets
        if path in ("/", "/index.html"):
            self._send_bytes(
                (WEB_DIR / "index.html").read_bytes(),
                "text/html; charset=utf-8",
                extra_headers={"Cache-Control": "no-store, must-revalidate"},
            )
            return
        if path in ("/style.css", "/app.js") or path.startswith("/vendor/"):
            asset = (WEB_DIR / path.lstrip("/")).resolve()
            if (WEB_DIR.resolve() in asset.parents) and asset.exists() and asset.is_file():
                ctype, _ = mimetypes.guess_type(asset.name)
                if path.endswith(".css"):
                    ctype = "text/css; charset=utf-8"
                elif path.endswith(".js"):
                    ctype = "application/javascript; charset=utf-8"
                self._send_bytes(
                    asset.read_bytes(),
                    ctype or "application/octet-stream",
                    extra_headers={"Cache-Control": "no-store, must-revalidate"} if path in ("/style.css", "/app.js") else None,
                )
                return

        if path == "/api/system":
            info = get_system_info()
            info["is_admin"] = self._is_admin()
            self._send_json(info)
            return

        if path == "/api/satellites":
            cat_path = REPO_ROOT / "data" / "satellites" / "catalog.json"
            cat = json.loads(cat_path.read_text(encoding="utf-8")) if cat_path.exists() else {"satellites": {}}
            custom = apsis_run._load_custom_satellite_cache(REPO_ROOT)
            self._send_json({
                "repo_root": REPO_ROOT.as_posix(),
                "satellites": cat.get("satellites", {}),
                "cached_satellites": custom,
            })
            return

        if path == "/api/runs":
            self._send_json({"runs": list_recent_runs(client_id=self._client_id(), is_admin=self._is_admin())})
            return

        if path == "/api/example":
            qs = urllib.parse.parse_qs(parsed.query)
            mode = qs.get("mode", ["gnss_od"])[0]
            regime = qs.get("regime", ["near-earth"])[0]
            example_map = {
                "gnss_od": "examples/job_s3a_minimal.json",
                "slr_crd": "examples/job_slr_crd.json",
                "mixed_near_earth": "examples/job_mixed_near_earth.json",
                "cislunar_od": "examples/job_cislunar_od.json",
                "forecast": "examples/job_forecast_cislunar.json" if regime == "cislunar" else "examples/job_forecast_ne.json",
            }
            rel_path = example_map.get(mode)
            if not rel_path or not (REPO_ROOT / rel_path).exists():
                self._send_json({"error": f"Unknown example for mode={mode}, regime={regime}"}, code=404)
                return
            job = json.loads((REPO_ROOT / rel_path).read_text(encoding="utf-8"))
            self._send_json({"file": rel_path, "job": job})
            return

        if path == "/api/browse":
            qs = urllib.parse.parse_qs(parsed.query)
            rel = qs.get("path", ["."])[0]
            target = (REPO_ROOT / rel).resolve() if not pathlib.Path(rel).is_absolute() else pathlib.Path(rel).resolve()
            if not target.exists() or not target.is_dir():
                target = REPO_ROOT
            items = []
            try:
                if target != target.parent:
                    items.append({"name": "..", "is_dir": True, "size": 0, "path": apsis_run.to_posix_rel_or_abs(target.parent, REPO_ROOT)})
                for entry in sorted(target.iterdir(), key=lambda p: (not p.is_dir(), p.name.lower())):
                    if entry.name.startswith("."):
                        continue
                    try:
                        sz = 0 if entry.is_dir() else entry.stat().st_size
                    except Exception:
                        sz = 0
                    items.append({
                        "name": entry.name,
                        "is_dir": entry.is_dir(),
                        "size": sz,
                        "path": apsis_run.to_posix_rel_or_abs(entry, REPO_ROOT),
                    })
            except Exception as exc:
                self._send_json({"error": str(exc)}, 500)
                return
            self._send_json({"cwd": apsis_run.to_posix_rel_or_abs(target, REPO_ROOT), "items": items})
            return

        if path == "/api/status":
            with STATE_LOCK:
                started = CURRENT_RUN["started_at"]
                finished = CURRENT_RUN["finished_at"]
                elapsed = None
                if started is not None:
                    elapsed = round(((time.time() if CURRENT_RUN["running"] else (finished or time.time())) - started), 2)
                payload = {
                    "running": CURRENT_RUN["running"],
                    "pid": CURRENT_RUN["pid"],
                    "out_dir": CURRENT_RUN["out_dir"],
                    "workflow": CURRENT_RUN["workflow"],
                    "elapsed_s": elapsed,
                    "exit_code": CURRENT_RUN["exit_code"],
                    "error": CURRENT_RUN["error"],
                    "logs": list(CURRENT_RUN["logs"]),
                }
            self._send_json(payload)
            return

        if path == "/api/results":
            qs = urllib.parse.parse_qs(parsed.query)
            out_rel = qs.get("dir", [""])[0] or CURRENT_RUN.get("out_dir", "")
            if not out_rel:
                self._send_json({"solution": None, "forecast_sigma": [], "orbit_track": [], "files": []})
                return
            out_dir = apsis_run.resolve_input_path(out_rel, REPO_ROOT)
            self._send_json(parse_results(out_dir))
            return

        if path == "/api/download":
            qs = urllib.parse.parse_qs(parsed.query)
            rel = qs.get("path", [""])[0]
            target = _safe_resolve_inside_repo(rel)
            if target is None or not target.exists() or not target.is_file():
                self._send_json({"error": "File not found or outside workspace"}, 404)
                return
            ctype, _ = mimetypes.guess_type(target.name)
            data = target.read_bytes()
            self._send_bytes(
                data,
                ctype or "application/octet-stream",
                extra_headers={"Content-Disposition": f'attachment; filename="{target.name}"'},
            )
            return

        if path == "/api/preview":
            qs = urllib.parse.parse_qs(parsed.query)
            rel = qs.get("path", [""])[0]
            target = _safe_resolve_inside_repo(rel)
            if target is None or not target.exists() or not target.is_file():
                self._send_json({"ok": False, "error": "文件不存在或超出工作区"}, 404)
                return
            max_bytes = 256 * 1024
            try:
                size = target.stat().st_size
                with target.open("rb") as f:
                    chunk = f.read(max_bytes)
                truncated = size > max_bytes
                # Reject binary files gently (null bytes in first 2KB)
                if b"\x00" in chunk[:2048]:
                    self._send_json({"ok": False, "error": "二进制文件暂不支持文本预览，请直接下载"}, 400)
                    return
                text = chunk.decode("utf-8", errors="replace")
                self._send_json({
                    "ok": True,
                    "name": target.name,
                    "path": apsis_run.to_posix_rel_or_abs(target, REPO_ROOT),
                    "size": size,
                    "truncated": truncated,
                    "text": text,
                })
            except Exception as exc:
                self._send_json({"ok": False, "error": str(exc)}, 500)
            return

        if path == "/api/download-zip":
            qs = urllib.parse.parse_qs(parsed.query)
            dir_rel = qs.get("dir", [""])[0].strip() or CURRENT_RUN.get("out_dir", "")
            target_dir = _safe_resolve_inside_repo(dir_rel)
            exp_root = (REPO_ROOT / "experiments").resolve()
            if target_dir is None or not target_dir.exists() or not target_dir.is_dir():
                self._send_json({"error": "运行目录不存在"}, 404)
                return
            if exp_root not in target_dir.parents and target_dir != exp_root:
                self._send_json({"error": "仅允许打包 experiments/ 下的运行目录"}, 403)
                return
            buf = io.BytesIO()
            with zipfile.ZipFile(buf, "w", compression=zipfile.ZIP_DEFLATED) as zf:
                for p in sorted(target_dir.rglob("*")):
                    if not p.is_file():
                        continue
                    rel_in = p.relative_to(target_dir)
                    if any(part.startswith(".") for part in rel_in.parts):
                        continue
                    if len(rel_in.parts) > 3:
                        continue
                    zf.write(p, arcname=f"{target_dir.name}/{rel_in.as_posix()}")
            zip_bytes = buf.getvalue()
            zip_name = re.sub(r"[^A-Za-z0-9._-]+", "_", target_dir.name) + "_artifacts.zip"
            self._send_bytes(
                zip_bytes,
                "application/zip",
                extra_headers={"Content-Disposition": f'attachment; filename="{zip_name}"'},
            )
            return

        self._send_json({"error": "Not found"}, 404)

    def do_POST(self):
        parsed = urllib.parse.urlparse(self.path)
        path = parsed.path
        length = int(self.headers.get("Content-Length", "0"))

        if path == "/api/upload":
            raw_name = urllib.parse.unquote(self.headers.get("X-Filename", "upload.dat"))
            safe_name = re.sub(r"[^A-Za-z0-9._-]+", "_", pathlib.Path(raw_name).name).strip("._") or "upload.dat"
            upload_dir = REPO_ROOT / "uploads"
            upload_dir.mkdir(parents=True, exist_ok=True)
            dest = upload_dir / safe_name
            if length > 200 * 1024 * 1024:
                self._send_json({"error": "File exceeds 200 MB limit"}, 413)
                return
            data = self.rfile.read(length) if length > 0 else b""
            dest.write_bytes(data)
            self._send_json({
                "uploaded": True,
                "name": safe_name,
                "size": len(data),
                "path": apsis_run.to_posix_rel_or_abs(dest, REPO_ROOT),
            })
            return

        try:
            body = json.loads(self.rfile.read(length).decode("utf-8")) if length > 0 else {}
        except Exception:
            self._send_json({"ok": False, "error": "请求体不是有效的 JSON"}, 400)
            return

        if path == "/api/admin/auth":
            tok = str(body.get("token") or "").strip()
            if ADMIN_TOKEN and tok and hmac.compare_digest(tok, ADMIN_TOKEN):
                self._send_json({"ok": True, "is_admin": True})
            else:
                self._send_json({"ok": False, "is_admin": False, "error": "管理员口令错误"}, 403)
            return

        if path == "/api/satellite-lookup":
            try:
                q = str(body.get("query") or "").strip()
                refresh = bool(body.get("refresh", False))
                entry = apsis_run.lookup_satellite_online(q, REPO_ROOT, force_refresh=refresh)
                self._send_json({"ok": True, "satellite": entry})
            except Exception as exc:
                self._send_json({"ok": False, "error": str(exc)}, 400)
            return

        if path == "/api/tle-state":
            try:
                l1 = str(body.get("tle_line1") or "").strip()
                l2 = str(body.get("tle_line2") or "").strip()
                epoch_utc = str(body.get("epoch_utc") or "").strip()
                sat_id = str(body.get("satellite_id") or "").strip()
                norad_raw = body.get("norad_id")
                source = "用户手动输入 TLE"
                name = sat_id or "CUSTOM"
                norad_id = None
                fallback_reason = ""

                if not (l1 and l2):
                    prefer_hp = bool(body.get("prefer_high_precision", True))
                    nav_raw = str(body.get("nav_dir") or "").strip()
                    hp_epoch = epoch_utc or dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%S.000Z")
                    fallback_reason = ""
                    if prefer_hp:
                        try:
                            import fetch_reference_ephemeris
                            # 1) GNSS Rapid/Precise SP3 if nav_dir is provided
                            if nav_raw:
                                nav_p = apsis_run.resolve_input_path(nav_raw, REPO_ROOT)
                                sp3_res = fetch_reference_ephemeris.fetch_sp3_gcrs_state(nav_p, sat_id, hp_epoch, REPO_ROOT)
                                if sp3_res.get("ok"):
                                    self._send_json(sp3_res)
                                    return
                                fallback_reason = sp3_res.get("error", "")
                            # 2) ILRS CPF v2 for SLR satellites (match by satellite_id OR norad_id)
                            sat_key = sat_id.strip().upper()
                            norad_key = str(norad_raw).strip() if norad_raw not in (None, "") else ""
                            ilrs_match = sat_key if sat_key in fetch_reference_ephemeris.ILRS_TARGET_MAP else (
                                norad_key if norad_key in fetch_reference_ephemeris.ILRS_TARGET_MAP else ""
                            )
                            if ilrs_match:
                                cpf_res = fetch_reference_ephemeris.fetch_cpf_gcrs_state(ilrs_match, hp_epoch, REPO_ROOT)
                                if cpf_res.get("ok"):
                                    self._send_json(cpf_res)
                                    return
                                fallback_reason = cpf_res.get("error", "")
                        except Exception as exc_hp:
                            fallback_reason = str(exc_hp)
                    if norad_raw not in (None, ""):
                        norad_id = int(str(norad_raw).strip())
                    else:
                        cat_entry = apsis_run.load_satellite_entry(REPO_ROOT, sat_id, "") if sat_id else {}
                        norad_id = cat_entry.get("norad_id") or apsis_run.load_default_norad_ids(REPO_ROOT).get(sat_id.upper())
                    if not norad_id:
                        self._send_json({"ok": False, "error": "请填写 NORAD 编号或选择目录中的已知卫星"}, 400)
                        return
                    name, l1, l2, source = apsis_run.fetch_celestrak_tle(int(norad_id), REPO_ROOT)

                res = apsis_run.tle_to_gcrs_state(l1, l2, target_utc=epoch_utc)
                extra_meta = {"ok": True, "name": name, "norad_id": norad_id, "source": source}
                if not (body.get("tle_line1") and body.get("tle_line2")) and fallback_reason:
                    extra_meta["fallback_reason"] = fallback_reason
                res.update(extra_meta)
                self._send_json(res)
            except Exception as exc:
                self._send_json({"ok": False, "error": str(exc)}, 400)
            return

        if path == "/api/obs-span":
            try:
                obs_raw = str(body.get("obs_file", "")).strip()
                obs_items = apsis_run.split_multi_paths(obs_raw)
                if not obs_items:
                    self._send_json({"ok": False, "error": "缺少 obs_file 参数"}, 400)
                    return
                resolved_paths = [apsis_run.resolve_input_path(p, REPO_ROOT) for p in obs_items]
                res = apsis_run.scan_observation_span([str(p) for p in resolved_paths], str(body.get("mode", "")))
                self._send_json(res, 200 if res.get("ok") else 400)
            except Exception as exc:
                self._send_json({"ok": False, "error": str(exc)}, 400)
            return

        if path == "/api/dry-run":
            try:
                job = body.get("job", {})
                err = validate_job(job)
                if err:
                    self._send_json({"ok": False, "error": err}, 400)
                    return
                with tempfile.TemporaryDirectory(prefix="apsis_dry_") as tmp:
                    tmp_dir = pathlib.Path(tmp)
                    cmd, nml_path, inputs = apsis_run.build_job(job, REPO_ROOT, tmp_dir)
                    nml_text = nml_path.read_text(encoding="utf-8", errors="replace") if (nml_path and nml_path.exists()) else ""
                self._send_json({
                    "ok": True,
                    "command": " ".join(cmd),
                    "nml_name": nml_path.name if nml_path else "",
                    "nml_text": nml_text,
                    "inputs": [str(x) for x in inputs],
                })
            except Exception as exc:
                self._send_json({"ok": False, "error": str(exc)}, 400)
            return

        if path == "/api/run":
            job = body.get("job", {})
            # Never allow a stale previewed state without matching epoch_utc in auto_tle mode
            if job.get("init_source") == "auto_tle" and not str(job.get("epoch_utc") or "").strip():
                job.pop("state", None)
            err = validate_job(job)
            if err:
                self._send_json({"error": err}, 400)
                return
            with STATE_LOCK:
                if CURRENT_RUN["running"]:
                    self._send_json({"error": "已有任务正在运行，请等待完成或先点击停止"}, 409)
                    return
                out_rel = body.get("output_dir", "experiments/gui_run_001")
                out_dir = apsis_run.resolve_input_path(out_rel, REPO_ROOT)
                if (out_dir / "run").exists():
                    base_name = out_dir.name
                    idx = 2
                    while (out_dir.parent / f"{base_name}_{idx}" / "run").exists():
                        idx += 1
                    out_dir = out_dir.parent / f"{base_name}_{idx}"
                CURRENT_RUN.update({
                    "running": True,
                    "pid": None,
                    "proc": None,
                    "out_dir": apsis_run.to_posix_rel_or_abs(out_dir, REPO_ROOT),
                    "workflow": job.get("workflow", ""),
                    "started_at": time.time(),
                    "finished_at": None,
                    "logs": [],
                    "exit_code": None,
                    "error": "",
                })
            _write_run_owner(out_dir, self._client_id())
            t = threading.Thread(target=run_job_thread, args=(job, out_dir), daemon=True)
            t.start()
            self._send_json({"started": True, "out_dir": CURRENT_RUN["out_dir"]})
            return

        if path == "/api/runs/delete":
            dir_rel = str(body.get("dir", "")).strip()
            if not dir_rel:
                self._send_json({"error": "缺少要删除的目录参数 dir"}, 400)
                return
            exp_root = (REPO_ROOT / "experiments").resolve()
            target_dir = (REPO_ROOT / dir_rel).resolve()
            if target_dir == exp_root or exp_root not in target_dir.parents:
                self._send_json({"error": f"仅允许删除 experiments/ 下的计算记录目录: {dir_rel}"}, 400)
                return
            norm_rel = apsis_run.to_posix_rel_or_abs(target_dir, REPO_ROOT)
            is_admin = self._is_admin()
            req_client = self._client_id()
            owner_id = _read_run_owner(target_dir)
            is_owner = bool(req_client and owner_id and owner_id == req_client)
            if not is_admin and not is_owner:
                self._send_json({"error": "权限不足：仅管理员或任务创建者本人可删除该记录"}, 403)
                return
            with STATE_LOCK:
                if CURRENT_RUN["running"] and CURRENT_RUN.get("out_dir") == norm_rel:
                    self._send_json({"error": "该任务正在运行中，请先停止后再删除"}, 409)
                    return
                if not target_dir.exists() or not target_dir.is_dir():
                    self._send_json({"error": f"目录不存在: {norm_rel}"}, 404)
                    return
                shutil.rmtree(target_dir)
                if CURRENT_RUN.get("out_dir") == norm_rel:
                    CURRENT_RUN["out_dir"] = ""
            self._send_json({"deleted": True, "dir": norm_rel})
            return

        if path == "/api/stop":
            with STATE_LOCK:
                proc = CURRENT_RUN.get("proc")
            if proc is not None:
                _terminate_proc_tree(proc)
            append_log("[apsis_gui] Termination requested by user (process group signaled).")
            self._send_json({"stopped": True})
            return

        self._send_json({"error": "Not found"}, 404)


class ReusableTCPServer(socketserver.ThreadingMixIn, http.server.HTTPServer):
    allow_reuse_address = True
    daemon_threads = True


def main():
    global ADMIN_TOKEN
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--host", default="127.0.0.1")
    parser.add_argument("--port", type=int, default=8765)
    parser.add_argument("--no-browser", action="store_true")
    parser.add_argument("--admin-token", default="", help="Admin token for deleting any run")
    args = parser.parse_args()

    ADMIN_TOKEN = _init_admin_token(args.admin_token)
    atexit.register(_cleanup_active_run)
    if hasattr(signal, "SIGTERM"):
        signal.signal(signal.SIGTERM, lambda *_: sys.exit(0))
    with ReusableTCPServer((args.host, args.port), ApsisHandler) as httpd:
        url = f"http://{args.host}:{args.port}/"
        print(f"Apsis Mission Control Web GUI listening at {url} (repo_root={REPO_ROOT})", flush=True)
        print(f"Admin token: {ADMIN_TOKEN}", flush=True)
        is_headless = (args.host == "0.0.0.0") or (os.name != "nt" and not os.environ.get("DISPLAY"))
        if not args.no_browser and not is_headless:
            threading.Timer(0.5, lambda: webbrowser.open(url)).start()
        try:
            httpd.serve_forever()
        except KeyboardInterrupt:
            print("\nShutting down Apsis Web GUI.", flush=True)


if __name__ == "__main__":
    main()
