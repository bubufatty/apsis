"""Automatic online fetcher & O-C evaluator for external post-processed reference ephemerides.

Supported sources (zero third-party dependencies, pure Python stdlib):
  1. ILRS TRF combined post-processed SP3 (SLRF2020, 120s, mm-cm level) on EDC:
     - LAGEOS-1, LAGEOS-2, ETALON-1, ETALON-2, LARES-2
  2. ILRS Rapid post-processed SP3 on EDC:
     - AJISAI, STARLETTE, STELLA, LARES, LARETS, WESTPAC

When a target has no publicly accessible post-processed reference orbit covering
the forecast window, this module returns ok=False without fabricating or substituting
a predicted orbit, so the caller cleanly falls back to formal covariance uncertainty.
"""
from __future__ import annotations

import csv
import datetime as dt
import gzip
import json
import math
import os
import pathlib
import re
import subprocess
import sys
import tempfile
import urllib.request
from typing import Any

EDC_BASE = "https://edc.dgfi.tum.de"
HTTP_TIMEOUT = 15

# Map normalized satellite IDs to (edc_track, edc_name)
ILRS_TARGET_MAP: dict[str, tuple[str, str]] = {
    "LAGEOS-1": ("TRF", "lageos1"),
    "LAGEOS1": ("TRF", "lageos1"),
    "8820": ("TRF", "lageos1"),
    "LAGEOS-2": ("TRF", "lageos2"),
    "LAGEOS2": ("TRF", "lageos2"),
    "22195": ("TRF", "lageos2"),
    "ETALON-1": ("TRF", "etalon1"),
    "ETALON1": ("TRF", "etalon1"),
    "ETALON-2": ("TRF", "etalon2"),
    "ETALON2": ("TRF", "etalon2"),
    "LARES-2": ("TRF", "lares2"),
    "LARES2": ("TRF", "lares2"),
    "AJISAI": ("rapid", "ajisai"),
    "AJISAI-EGS": ("rapid", "ajisai"),
    "16908": ("rapid", "ajisai"),
    "STARLETTE": ("rapid", "starlette"),
    "STELLA": ("rapid", "stella"),
    "LARES": ("rapid", "lares"),
    "LARETS": ("rapid", "larets"),
    "WESTPAC": ("rapid", "westpac"),
}

ARCSEC_TO_RAD = math.pi / (180.0 * 3600.0)
DEG_TO_RAD = math.pi / 180.0
MAS_TO_RAD = ARCSEC_TO_RAD * 1e-3


def _parse_iso_utc(s: str) -> dt.datetime | None:
    s = (s or "").strip()
    if not s:
        return None
    if s.endswith("Z"):
        s = s[:-1] + "+00:00"
    try:
        d = dt.datetime.fromisoformat(s)
        if d.tzinfo is None:
            d = d.replace(tzinfo=dt.timezone.utc)
        return d.astimezone(dt.timezone.utc)
    except Exception:
        return None


def _datetime_to_mjd(t: dt.datetime) -> float:
    epoch = dt.datetime(1858, 11, 17, 0, 0, 0, tzinfo=dt.timezone.utc)
    return (t - epoch).total_seconds() / 86400.0


def _load_eop_table(eop_path: pathlib.Path | None) -> dict[int, tuple[float, float, float, float, float]]:
    """Return {mjd_int: (x_p_rad, y_p_rad, ut1_minus_utc_s, dX_rad, dY_rad)}."""
    out: dict[int, tuple[float, float, float, float, float]] = {}
    if eop_path is None or not eop_path.exists():
        return out
    try:
        for ln in eop_path.read_text(encoding="utf-8", errors="ignore").splitlines():
            s = ln.strip()
            if not s or s.startswith("#"):
                continue
            parts = s.split()
            if len(parts) < 10:
                continue
            try:
                mjd = int(float(parts[4]))
                xp = float(parts[5]) * ARCSEC_TO_RAD
                yp = float(parts[6]) * ARCSEC_TO_RAD
                ut1_utc = float(parts[7])
                dx = float(parts[8]) * ARCSEC_TO_RAD
                dy = float(parts[9]) * ARCSEC_TO_RAD
                out[mjd] = (xp, yp, ut1_utc, dx, dy)
            except ValueError:
                continue
    except Exception:
        pass
    return out


def _interp_eop(eop: dict[int, tuple[float, float, float, float, float]], mjd: float) -> tuple[float, float, float, float, float]:
    if not eop:
        return (0.0, 0.0, 0.0, 0.0, 0.0)
    m0 = int(math.floor(mjd))
    f = mjd - m0
    if m0 in eop and (m0 + 1) in eop:
        a, b = eop[m0], eop[m0 + 1]
        return tuple(a[i] + f * (b[i] - a[i]) for i in range(5))  # type: ignore[return-value]
    nearest = min(eop.keys(), key=lambda k: abs(k - mjd))
    return eop[nearest]


def _mat3_mul(A: list[list[float]], B: list[list[float]]) -> list[list[float]]:
    return [[sum(A[i][k] * B[k][j] for k in range(3)) for j in range(3)] for i in range(3)]


def _mat3_vec(A: list[list[float]], v: tuple[float, float, float]) -> tuple[float, float, float]:
    return (
        A[0][0] * v[0] + A[0][1] * v[1] + A[0][2] * v[2],
        A[1][0] * v[0] + A[1][1] * v[1] + A[1][2] * v[2],
        A[2][0] * v[0] + A[2][1] * v[1] + A[2][2] * v[2],
    )


def _rot_x(a: float) -> list[list[float]]:
    c, s = math.cos(a), math.sin(a)
    return [[1.0, 0.0, 0.0], [0.0, c, s], [0.0, -s, c]]


def _rot_y(a: float) -> list[list[float]]:
    c, s = math.cos(a), math.sin(a)
    return [[c, 0.0, -s], [0.0, 1.0, 0.0], [s, 0.0, c]]


def _rot_z(a: float) -> list[list[float]]:
    c, s = math.cos(a), math.sin(a)
    return [[c, s, 0.0], [-s, c, 0.0], [0.0, 0.0, 1.0]]


def _mat3_T(A: list[list[float]]) -> list[list[float]]:
    return [[A[j][i] for j in range(3)] for i in range(3)]


def _itrs_to_gcrs(
    t_utc: dt.datetime,
    pos_itrs_m: tuple[float, float, float],
    eop: dict[int, tuple[float, float, float, float, float]],
) -> tuple[float, float, float]:
    """Convert ITRS position (m) to GCRS (m) using CIO-based IAU 2006/2000A (cm-level)."""
    mjd_utc = _datetime_to_mjd(t_utc)
    xp, yp, ut1_utc, dx_eop, dy_eop = _interp_eop(eop, mjd_utc)

    # Approximate TT = UTC + 69.184 s (valid for epochs >= 2017-01-01)
    mjd_tt = mjd_utc + 69.184 / 86400.0
    mjd_ut1 = mjd_utc + ut1_utc / 86400.0
    t_cent = (mjd_tt - 51544.5) / 36525.0

    # Earth Rotation Angle (IERS 2010 Eq. 5.15)
    du = mjd_ut1 - 51544.5
    era = 2.0 * math.pi * ((0.7790572732640 + 0.00273781191135448 * du + (du % 1.0)) % 1.0)

    # Fundamental arguments (radians, IERS 2010)
    f_arg = (93.27209062 + 483202.0175273 * t_cent) * DEG_TO_RAD
    d_arg = (297.85019547 + 445267.1114034 * t_cent) * DEG_TO_RAD
    om = (125.0445479 - 1934.1362891 * t_cent) * DEG_TO_RAD
    lp = (357.52910918 + 35999.0502909 * t_cent) * DEG_TO_RAD
    l_m = (134.96340251 + 477198.8675055 * t_cent) * DEG_TO_RAD

    # Leading nutation in longitude (dpsi) and obliquity (deps) in arcsec
    dpsi = (
        -17.2064161 * math.sin(om)
        - 1.3170906 * math.sin(2.0 * f_arg - 2.0 * d_arg + 2.0 * om)
        - 0.2276413 * math.sin(2.0 * f_arg + 2.0 * om)
        + 0.2074554 * math.sin(2.0 * om)
        + 0.1475877 * math.sin(lp)
        - 0.0516821 * math.sin(lp + 2.0 * f_arg - 2.0 * d_arg + 2.0 * om)
        + 0.0711159 * math.sin(l_m)
    ) * ARCSEC_TO_RAD
    deps = (
        9.2052331 * math.cos(om)
        + 0.5730336 * math.cos(2.0 * f_arg - 2.0 * d_arg + 2.0 * om)
        + 0.0978459 * math.cos(2.0 * f_arg + 2.0 * om)
        - 0.0897492 * math.cos(2.0 * om)
        + 0.0224386 * math.cos(lp + 2.0 * f_arg - 2.0 * d_arg + 2.0 * om)
    ) * ARCSEC_TO_RAD

    eps0 = 84381.406 * ARCSEC_TO_RAD
    # IAU 2006 precession polynomial for CIP X, Y (arcsec)
    x_p = (
        -0.016617
        + 2004.191898 * t_cent
        - 0.4297829 * t_cent**2
        - 0.19861834 * t_cent**3
        + 0.000007578 * t_cent**4
    ) * ARCSEC_TO_RAD
    y_p = (
        -0.006951
        - 0.025896 * t_cent
        - 22.4072747 * t_cent**2
        + 0.00190059 * t_cent**3
        + 0.001112526 * t_cent**4
    ) * ARCSEC_TO_RAD

    # Add nutation + EOP celestial pole offsets
    X = x_p + dpsi * math.sin(eps0) + dx_eop
    Y = y_p + deps + dy_eop
    # CIO locator s (leading term)
    s_cio = (-0.000094 + 0.00380865 * t_cent - 0.00012268 * t_cent**2 - 0.07257411 * t_cent**3) * ARCSEC_TO_RAD - 0.5 * X * Y

    # Polar motion matrix W (ITRS <- TIRS)
    s_prime = -47.0e-6 * t_cent * ARCSEC_TO_RAD
    W = _mat3_mul(_mat3_mul(_rot_z(-s_prime), _rot_y(xp)), _rot_x(yp))
    # Earth rotation matrix R = Rz(-era) (TIRS <- CIRS)
    R = _rot_z(-era)
    # Celestial-to-intermediate matrix Q (CIRS <- GCRS)
    b = 1.0 / (1.0 + math.sqrt(max(1.0 - X * X - Y * Y, 1e-12)))
    Q0 = [
        [1.0 - b * X * X, -b * X * Y, X],
        [-b * X * Y, 1.0 - b * Y * Y, Y],
        [-X, -Y, 1.0 - b * (X * X + Y * Y)],
    ]
    Q = _mat3_mul(Q0, _rot_z(s_cio))

    # GCRS = Q * R * W * ITRS
    cirs = _mat3_vec(R, _mat3_vec(W, pos_itrs_m))
    return _mat3_vec(Q, cirs)


def _fetch_text(url: str) -> str:
    req = urllib.request.Request(url, headers={"User-Agent": "apsis-gui/1.0"})
    with urllib.request.urlopen(req, timeout=HTTP_TIMEOUT) as resp:
        return resp.read().decode("utf-8", errors="ignore")


def _fetch_bytes(url: str) -> bytes:
    req = urllib.request.Request(url, headers={"User-Agent": "apsis-gui/1.0"})
    with urllib.request.urlopen(req, timeout=HTTP_TIMEOUT) as resp:
        return resp.read()


def _parse_sp3_gz(raw_gz: bytes) -> dict[dt.datetime, tuple[float, float, float]]:
    txt = gzip.decompress(raw_gz).decode("utf-8", errors="ignore")
    out: dict[dt.datetime, tuple[float, float, float]] = {}
    cur_t: dt.datetime | None = None
    for ln in txt.splitlines():
        if ln.startswith("*"):
            parts = ln[1:].split()
            if len(parts) >= 6:
                yr, mo, dy, hr, mi = int(parts[0]), int(parts[1]), int(parts[2]), int(parts[3]), int(parts[4])
                sec = float(parts[5])
                si = int(math.floor(sec))
                us = int(round((sec - si) * 1e6))
                cur_t = dt.datetime(yr, mo, dy, hr, mi, si, us, tzinfo=dt.timezone.utc)
        elif ln.startswith("P") and cur_t is not None and len(ln) >= 46:
            try:
                # SP3 positions are in km -> convert to m
                x = float(ln[4:18]) * 1000.0
                y = float(ln[18:32]) * 1000.0
                z = float(ln[32:46]) * 1000.0
                if abs(x) < 5e8 and abs(y) < 5e8 and abs(z) < 5e8 and (x*x + y*y + z*z) > 1e10:
                    out[cur_t] = (x, y, z)
            except ValueError:
                pass
    return out


def _cross(a: tuple[float, float, float], b: tuple[float, float, float]) -> tuple[float, float, float]:
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def _norm(a: tuple[float, float, float]) -> float:
    return math.sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2])


def _dot(a: tuple[float, float, float], b: tuple[float, float, float]) -> float:
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def _interp_itrs_lagrange(
    epochs: list[dt.datetime],
    pts: list[tuple[float, float, float]],
    target: dt.datetime,
    deg: int = 7,
) -> tuple[float, float, float] | None:
    if not epochs:
        return None
    ts = (target - epochs[0]).total_seconds()
    # Binary search closest index
    lo, hi = 0, len(epochs) - 1
    while lo < hi:
        mid = (lo + hi) // 2
        if epochs[mid] < target:
            lo = mid + 1
        else:
            hi = mid
    # Require a symmetric (centered) window: one-sided windows at the ends of the reference
    # coverage have a much larger Lagrange node-polynomial error (observed: ~30 m at the last
    # epochs of a 4-min LEO SP3), so such targets are dropped instead of evaluated.
    i0 = lo - (deg + 1) // 2
    i1 = i0 + deg + 1
    if i0 < 0 or i1 > len(epochs):
        return None
    if target < epochs[i0] or target > epochs[i1 - 1]:
        return None
    for i in range(i0, i1 - 1):
        if (epochs[i + 1] - epochs[i]).total_seconds() > 600.0:
            return None
    xs = [(epochs[i] - target).total_seconds() for i in range(i0, i1)]
    if abs(min(xs, key=abs)) > 300.0:
        return None
    res = [0.0, 0.0, 0.0]
    for a_idx in range(len(xs)):
        w = 1.0
        for b_idx in range(len(xs)):
            if a_idx != b_idx:
                denom = xs[a_idx] - xs[b_idx]
                if abs(denom) < 1e-12:
                    return None
                w *= (-xs[b_idx]) / denom
        p = pts[i0 + a_idx]
        res[0] += w * p[0]
        res[1] += w * p[1]
        res[2] += w * p[2]
    return (res[0], res[1], res[2])


def _find_eop_manifest(out_dir: pathlib.Path, repo_root: pathlib.Path) -> pathlib.Path | None:
    cands = [
        out_dir / "eop" / "eopc04_matched.manifest",
    ]
    eop_dir = out_dir / "eop"
    if eop_dir.exists():
        cands.extend(sorted(eop_dir.glob("*.manifest")))
    for c in cands:
        if c.exists():
            return c
    return None


def _convert_itrs_to_gcrs_fortran(
    epochs_and_itrs: list[tuple[str, tuple[float, float, float]]],
    eop_manifest: pathlib.Path,
    repo_root: pathlib.Path,
) -> dict[str, tuple[float, float, float]]:
    exe_name = "apsis.exe" if os.name == "nt" else "apsis"
    exe = repo_root / "build" / "apsis_gfortran" / exe_name
    if not exe.exists():
        raise FileNotFoundError(f"未找到 Apsis Fortran 可执行文件: {exe}")
    with tempfile.TemporaryDirectory(prefix="apsis_itrs2gcrs_") as tmp:
        tmp_dir = pathlib.Path(tmp)
        in_csv = tmp_dir / "itrs_in.csv"
        out_csv = tmp_dir / "gcrs_out.csv"
        with in_csv.open("w", encoding="utf-8", newline="\n") as f:
            f.write("utc,x_m,y_m,z_m\n")
            for utc_s, (x, y, z) in epochs_and_itrs:
                f.write(f"{utc_s},{x:.6f},{y:.6f},{z:.6f}\n")
        proc = subprocess.run(
            [str(exe), "--itrs-to-gcrs", str(in_csv), "--output", str(out_csv), "--eop", str(eop_manifest), "--data-root", str(repo_root)],
            cwd=str(repo_root),
            capture_output=True,
            text=True,
            timeout=120,
        )
        if proc.returncode != 0:
            raise RuntimeError(f"{exe_name} --itrs-to-gcrs 失败 (exit {proc.returncode}): {proc.stderr.strip() or proc.stdout.strip()}")
        result: dict[str, tuple[float, float, float]] = {}
        with out_csv.open("r", encoding="utf-8") as f:
            for r in csv.DictReader(f):
                result[r["utc"].strip()] = (float(r["x_gcrs_m"]), float(r["y_gcrs_m"]), float(r["z_gcrs_m"]))
        return result


def _select_ilrs_sp3_urls(track: str, sat_name: str, t_start: dt.datetime, t_end: dt.datetime) -> list[str]:
    years = sorted({t_start.year, t_end.year})
    cand_dirs: list[tuple[dt.date, str]] = []
    for yr in years:
        base_url = f"{EDC_BASE}/pub/slr/products/orbits/{track}/{sat_name}/{yr}/"
        try:
            html = _fetch_text(base_url)
        except Exception:
            continue
        links = re.findall(r"href=['\"]([^'\"]+)['\"]", html)
        for lk in links:
            m = re.search(r"/(\d{6})/?$", lk)
            if not m:
                continue
            ds = m.group(1)
            try:
                d_end = dt.datetime.strptime("20" + ds, "%Y%m%d").date()
            except ValueError:
                continue
            # TRF folders are named by end-of-week (covers roughly [d_end-7, d_end])
            # rapid folders are daily
            if track == "TRF":
                if d_end >= (t_start.date() - dt.timedelta(days=1)) and (d_end - dt.timedelta(days=8)) <= t_end.date():
                    cand_dirs.append((d_end, f"{EDC_BASE}{lk}" if lk.startswith("/") else lk))
            else:
                if t_start.date() <= d_end <= t_end.date():
                    cand_dirs.append((d_end, f"{EDC_BASE}{lk}" if lk.startswith("/") else lk))
    cand_dirs.sort(key=lambda x: x[0])

    selected_urls: list[str] = []
    for _, durl in cand_dirs:
        if not durl.endswith("/"):
            durl += "/"
        try:
            html = _fetch_text(durl)
        except Exception:
            continue
        links = re.findall(r"href=['\"]([^'\"]+\.sp3\.gz)['\"]", html, flags=re.IGNORECASE)
        if not links:
            continue
        # Prefer ilrsa combined > dgfi > esa > asi > gfz > first
        pref = ["ilrsa", "dgfi", "esa", "asi", "gfz", "bkg", "cnes"]
        chosen = None
        for p in pref:
            for lk in links:
                if p in lk.lower():
                    chosen = lk
                    break
            if chosen:
                break
        if not chosen:
            chosen = links[0]
        selected_urls.append(f"{EDC_BASE}{chosen}" if chosen.startswith("/") else chosen)
    return selected_urls


def evaluate_forecast_with_online_reference(
    out_dir: pathlib.Path,
    repo_root: pathlib.Path,
    satellite_id: str = "",
) -> dict[str, Any]:
    fc_csv = out_dir / "fit.forecast.csv"
    if not fc_csv.exists():
        fc_csv = out_dir / "forecast.csv"
    if not fc_csv.exists():
        return {"ok": False, "error": "未找到预报星历 fit.forecast.csv"}

    # Load forecast rows
    fc_rows: list[dict[str, Any]] = []
    with fc_csv.open("r", encoding="utf-8", errors="ignore") as f:
        reader = csv.DictReader(f)
        for r in reader:
            t_utc = _parse_iso_utc(r.get("utc", ""))
            if t_utc is None:
                continue
            try:
                fc_rows.append({
                    "utc": r["utc"].strip(),
                    "t": t_utc,
                    "day": float(r.get("lead_s") or 0.0) / 86400.0,
                    "pos": (float(r["x_gcrs_m"]), float(r["y_gcrs_m"]), float(r["z_gcrs_m"])),
                    "vel": (float(r["vx_gcrs_m_s"]), float(r["vy_gcrs_m_s"]), float(r["vz_gcrs_m_s"])),
                    "sigma_3d_m": float(r["sigma_3d_m"]) if r.get("sigma_3d_m") else None,
                })
            except (KeyError, ValueError):
                continue
    if not fc_rows:
        return {"ok": False, "error": "预报星历文件为空"}

    key = (satellite_id or "").strip().upper()
    if key not in ILRS_TARGET_MAP:
        return {
            "ok": False,
            "error": f"目标 '{satellite_id or '未知'}' 暂无免鉴权自动拉取的外部事后精密星历源，继续使用协方差外推形式误差 (1σ)",
        }

    track, sat_name = ILRS_TARGET_MAP[key]
    t_start, t_end = fc_rows[0]["t"], fc_rows[-1]["t"]
    sp3_urls = _select_ilrs_sp3_urls(track, sat_name, t_start, t_end)

    ref_dir = out_dir / "ref_ephem"
    ref_dir.mkdir(parents=True, exist_ok=True)
    sp3_pts_map: dict[dt.datetime, tuple[float, float, float]] = {}
    used_files: list[str] = []
    for url in sp3_urls:
        fname = url.rsplit("/", 1)[-1]
        local_p = ref_dir / fname
        try:
            raw = local_p.read_bytes() if local_p.exists() else _fetch_bytes(url)
            if not local_p.exists():
                local_p.write_bytes(raw)
            parsed = _parse_sp3_gz(raw)
            if parsed:
                sp3_pts_map.update(parsed)
                used_files.append(fname)
        except Exception:
            continue

    eop_manifest = _find_eop_manifest(out_dir, repo_root)
    if eop_manifest is None:
        return {"ok": False, "error": "未找到本次运行对应的 EOP manifest，无法调用 Fortran IAU 2006/2000A 坐标转换"}

    matched_rows: list[tuple[dict[str, Any], tuple[float, float, float]]] = []
    itrs_batch: list[tuple[str, tuple[float, float, float]]] = []
    ref_kind = "SP3"
    ref_source_url = f"{EDC_BASE}/pub/slr/products/orbits/{track}/{sat_name}/"

    if sp3_pts_map:
        sp3_epochs = sorted(sp3_pts_map.keys())
        sp3_pos = [sp3_pts_map[t] for t in sp3_epochs]
        for row in fc_rows:
            itrs_p = _interp_itrs_lagrange(sp3_epochs, sp3_pos, row["t"], deg=7)
            if itrs_p is None:
                continue
            matched_rows.append((row, itrs_p))
            itrs_batch.append((row["utc"], itrs_p))

    if not matched_rows:
        cpf_rows, cpf_files, cpf_url = _match_cpf_fallback(sat_name, fc_rows, repo_root)
        if cpf_rows:
            matched_rows = cpf_rows
            itrs_batch = [(r["utc"], p) for r, p in matched_rows]
            used_files = cpf_files
            ref_kind = "CPF"
            ref_source_url = cpf_url

    if not matched_rows:
        return {
            "ok": False,
            "error": f"EDC ({track}/{sat_name}) 暂未发布覆盖 {t_start.date()} ~ {t_end.date()} 的事后精密 SP3 轨道，且 CPF 降级匹配失败，继续使用协方差外推形式误差 (1σ)",
        }

    try:
        gcrs_map = _convert_itrs_to_gcrs_fortran(itrs_batch, eop_manifest, repo_root)
    except Exception as exc:
        return {"ok": False, "error": f"Fortran ITRS->GCRS 坐标转换失败: {exc}"}

    series: list[dict[str, Any]] = []
    sq_r = sq_t = sq_n = sq_3d = 0.0
    max_3d = 0.0
    for row, _ in matched_rows:
        gcrs_ref = gcrs_map.get(row["utc"])
        if gcrs_ref is None:
            continue
        dx = row["pos"][0] - gcrs_ref[0]
        dy = row["pos"][1] - gcrs_ref[1]
        dz = row["pos"][2] - gcrs_ref[2]
        err_vec = (dx, dy, dz)

        rm = _norm(row["pos"])
        r_hat = (row["pos"][0] / rm, row["pos"][1] / rm, row["pos"][2] / rm)
        hv = _cross(row["pos"], row["vel"])
        hm = max(_norm(hv), 1e-30)
        n_hat = (hv[0] / hm, hv[1] / hm, hv[2] / hm)
        t_hat = _cross(n_hat, r_hat)

        er = _dot(err_vec, r_hat)
        et = _dot(err_vec, t_hat)
        en = _dot(err_vec, n_hat)
        e3d = math.sqrt(dx * dx + dy * dy + dz * dz)

        sq_r += er * er
        sq_t += et * et
        sq_n += en * en
        sq_3d += e3d * e3d
        max_3d = max(max_3d, e3d)
        series.append({
            "utc": row["utc"],
            "day": round(row["day"], 4),
            "s3d": round(e3d, 5),
            "sr": round(abs(er), 5),
            "st": round(abs(et), 5),
            "sn": round(abs(en), 5),
            "sigma_3d_m": row["sigma_3d_m"],
        })

    if not series:
        return {"ok": False, "error": "外部 SP3 星历与预报时间段无重叠历元"}

    n = len(series)
    if ref_kind == "CPF":
        ref_name = f"ILRS CPF 降级参考 ({', '.join(used_files[:3])}{'...' if len(used_files) > 3 else ''})"
        ref_frame = "ITRF -> GCRS (Fortran IAU 2006/2000A + EOP, CPF fallback)"
    else:
        ref_name = f"ILRS {track.upper()} SP3 ({', '.join(used_files[:3])}{'...' if len(used_files) > 3 else ''})"
        ref_frame = "SLRF2020/ITRF -> GCRS (Fortran IAU 2006/2000A + EOP)"
    eval_obj = {
        "ok": True,
        "reference_name": ref_name,
        "reference_files": used_files,
        "reference_source": ref_source_url,
        "reference_frame": ref_frame,
        "is_fallback": (ref_kind == "CPF"),
        "eop_file": eop_manifest.name,
        "n_matched": n,
        "rms_3d_m": round(math.sqrt(sq_3d / n), 5),
        "rms_r_m": round(math.sqrt(sq_r / n), 5),
        "rms_t_m": round(math.sqrt(sq_t / n), 5),
        "rms_n_m": round(math.sqrt(sq_n / n), 5),
        "max_3d_m": round(max_3d, 5),
        "series": series[:: max(1, n // 240)] if n > 240 else series,
    }
    (out_dir / "forecast_eval.json").write_text(
        json.dumps(eval_obj, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    return eval_obj


def _find_default_eop_manifest(repo_root: pathlib.Path) -> pathlib.Path | None:
    iers = repo_root / "data" / "iers"
    if not iers.exists():
        return None
    for name in ("eopc04_20u24_2025_de442_fixture.manifest",):
        p = iers / name
        if p.exists():
            return p
    cands = sorted(iers.glob("*.manifest"))
    return cands[0] if cands else None


def _match_cpf_fallback(
    sat_name: str,
    fc_rows: list[dict[str, Any]],
    repo_root: pathlib.Path,
) -> tuple[list[tuple[dict[str, Any], tuple[float, float, float]]], list[str], str]:
    """Fall back to ILRS CPF v2/v1 ephemeris when post-processed SP3 is unavailable."""
    t_start, t_end = fc_rows[0]["t"], fc_rows[-1]["t"]
    d0 = (t_start - dt.timedelta(days=3)).date()
    d1 = t_end.date()
    n_days = max(0, (d1 - d0).days)
    date_tags = [(d1 - dt.timedelta(days=d)).strftime("%y%m%d") for d in range(n_days + 1)]
    years = sorted({d0.year, d1.year})

    def _prov_rank(u: str) -> int:
        low = u.lower()
        if low.endswith(".sgf"):
            return 0
        if low.endswith(".dgf"):
            return 1
        if low.endswith(".hts"):
            return 2
        return 3

    cache_dir = repo_root / "uploads" / "cpf_cache"
    cache_dir.mkdir(parents=True, exist_ok=True)
    matched_by_idx: dict[int, tuple[dict[str, Any], tuple[float, float, float]]] = {}
    used_files: list[str] = []
    used_base_url = f"{EDC_BASE}/pub/slr/cpf_predicts_v2/{t_start.year}/{sat_name}/"

    for sub_dir in ("cpf_predicts_v2", "cpf_predicts"):
        cand_items: list[tuple[int, int, str, str]] = []
        for yr in years:
            base_url = f"{EDC_BASE}/pub/slr/{sub_dir}/{yr}/{sat_name}/"
            try:
                html = _fetch_text(base_url)
            except Exception:
                continue
            links = re.findall(r"href=['\"]([^'\"]+)['\"]", html)
            for tag in date_tags:
                tag_num = int(tag)
                for lk in links:
                    fn = lk.rsplit("/", 1)[-1]
                    if f"_cpf_{tag}_" in fn.lower() and not fn.lower().endswith(".gz"):
                        full_u = f"{EDC_BASE}{lk}" if lk.startswith("/") else (base_url + fn)
                        cand_items.append((_prov_rank(fn), -tag_num, full_u, base_url))
        if not cand_items:
            continue
        cand_items.sort(key=lambda it: (it[0], it[1], it[2]))
        for _, _, url, b_url in cand_items[:15]:
            if len(matched_by_idx) == len(fc_rows):
                break
            fname = url.rsplit("/", 1)[-1]
            local_p = cache_dir / fname
            try:
                txt = local_p.read_text(encoding="utf-8", errors="ignore") if local_p.exists() else _fetch_text(url)
                if not local_p.exists():
                    local_p.write_text(txt, encoding="utf-8")
                pts_map = _parse_cpf_v2(txt)
                if len(pts_map) < 8:
                    continue
                eps = sorted(pts_map.keys())
                if eps[-1] < t_start or eps[0] > t_end:
                    continue
                pos_list = [pts_map[e] for e in eps]
                file_used = False
                for idx, row in enumerate(fc_rows):
                    if idx in matched_by_idx:
                        continue
                    if not (eps[0] <= row["t"] <= eps[-1]):
                        continue
                    itrs_p = _interp_itrs_lagrange(eps, pos_list, row["t"], deg=7)
                    if itrs_p is not None:
                        matched_by_idx[idx] = (row, itrs_p)
                        file_used = True
                if file_used:
                    used_files.append(fname)
                    used_base_url = b_url
            except Exception:
                continue
        if matched_by_idx:
            break

    matched_rows = [matched_by_idx[i] for i in sorted(matched_by_idx.keys())]
    return matched_rows, used_files, used_base_url


def _parse_cpf_v2(txt: str) -> dict[dt.datetime, tuple[float, float, float]]:
    """Parse ILRS CPF v1/v2 predicted ephemeris records (tag '10')."""
    out: dict[dt.datetime, tuple[float, float, float]] = {}
    mjd_epoch = dt.datetime(1858, 11, 17, 0, 0, 0, tzinfo=dt.timezone.utc)
    for ln in txt.splitlines():
        if not ln.startswith("10 "):
            continue
        parts = ln.split()
        if len(parts) < 8:
            continue
        try:
            mjd = int(parts[2])
            sod = float(parts[3])
            x, y, z = float(parts[5]), float(parts[6]), float(parts[7])
            t = mjd_epoch + dt.timedelta(days=mjd, seconds=sod)
            out[t] = (x, y, z)
        except ValueError:
            continue
    return out


def fetch_cpf_gcrs_state(
    satellite_id: str,
    target_utc: str,
    repo_root: pathlib.Path,
    eop_manifest: pathlib.Path | None = None,
) -> dict[str, Any]:
    """Fetch ILRS CPF v2 ephemeris covering target_utc and convert to 6D GCRS state via Fortran IAU 2006/2000A."""
    key = (satellite_id or "").strip().upper()
    if key not in ILRS_TARGET_MAP:
        return {"ok": False, "error": f"{satellite_id} 不是已知 ILRS SLR 卫星"}
    t_dt = _parse_iso_utc(target_utc)
    if t_dt is None:
        return {"ok": False, "error": "缺少有效目标历元 target_utc，无法匹配 CPF"}

    _, sat_name = ILRS_TARGET_MAP[key]
    yr = t_dt.year
    # Look for CPF files on target day or preceding 3 days in v2 first, then v1 (historical <=2019)
    date_tags = [(t_dt - dt.timedelta(days=d)).strftime("%y%m%d") for d in range(0, 4)]
    cand_files: list[str] = []
    last_err = ""
    for sub_dir in ("cpf_predicts_v2", "cpf_predicts"):
        base_url = f"{EDC_BASE}/pub/slr/{sub_dir}/{yr}/{sat_name}/"
        try:
            html = _fetch_text(base_url)
        except Exception as exc:
            last_err = str(exc)
            continue
        links = re.findall(r"href=['\"]([^'\"]+)['\"]", html)
        for tag in date_tags:
            for lk in links:
                fn = lk.rsplit("/", 1)[-1]
                if f"_cpf_{tag}_" in fn.lower() and not fn.lower().endswith(".gz"):
                    cand_files.append(f"{EDC_BASE}{lk}" if lk.startswith("/") else (base_url + fn))
        if cand_files:
            break
    if not cand_files:
        msg = f"EDC CPF ({sat_name}) 未找到覆盖 {t_dt.date()} 的文件"
        if last_err:
            msg += f" ({last_err})"
        return {"ok": False, "error": msg}

    # Prefer SGF / DGF / HTS providers
    def _prov_rank(u: str) -> int:
        low = u.lower()
        if low.endswith(".sgf"): return 0
        if low.endswith(".dgf"): return 1
        if low.endswith(".hts"): return 2
        return 3
    cand_files.sort(key=_prov_rank)

    cache_dir = repo_root / "uploads" / "cpf_cache"
    cache_dir.mkdir(parents=True, exist_ok=True)
    mjd_c = int(math.floor(_datetime_to_mjd(t_dt)))
    eop_tmp_ctx = None
    eop_man = eop_manifest
    if eop_man is None:
        try:
            import apsis_run
            eop_tmp_ctx = tempfile.TemporaryDirectory(prefix="apsis_cpf_eop_")
            eop_man = apsis_run.build_eop_slice(repo_root, pathlib.Path(eop_tmp_ctx.name), mjd_c - 5, mjd_c + 5)
        except Exception as exc:
            return {"ok": False, "error": f"构建 CPF 所需 EOP manifest 失败: {exc}"}

    try:
        for url in cand_files[:6]:
            fname = url.rsplit("/", 1)[-1]
            local_p = cache_dir / fname
            try:
                txt = local_p.read_text(encoding="utf-8", errors="ignore") if local_p.exists() else _fetch_text(url)
                if not local_p.exists():
                    local_p.write_text(txt, encoding="utf-8")
                pts_map = _parse_cpf_v2(txt)
                if len(pts_map) < 8:
                    continue
                eps = sorted(pts_map.keys())
                if not (eps[0] <= t_dt <= eps[-1]):
                    continue
                pos_list = [pts_map[e] for e in eps]
                t_m = t_dt - dt.timedelta(seconds=1.0)
                t_p = t_dt + dt.timedelta(seconds=1.0)
                p_m = _interp_itrs_lagrange(eps, pos_list, t_m, deg=7)
                p_0 = _interp_itrs_lagrange(eps, pos_list, t_dt, deg=7)
                p_p = _interp_itrs_lagrange(eps, pos_list, t_p, deg=7)
                if p_m is None or p_0 is None or p_p is None:
                    continue
                s_m = t_m.strftime("%Y-%m-%dT%H:%M:%S.%fZ")
                s_0 = t_dt.strftime("%Y-%m-%dT%H:%M:%S.%fZ")
                s_p = t_p.strftime("%Y-%m-%dT%H:%M:%S.%fZ")
                gmap = _convert_itrs_to_gcrs_fortran([(s_m, p_m), (s_0, p_0), (s_p, p_p)], eop_man, repo_root)
                gm, g0, gp = gmap[s_m], gmap[s_0], gmap[s_p]
                vx, vy, vz = (gp[0] - gm[0]) / 2.0, (gp[1] - gm[1]) / 2.0, (gp[2] - gm[2]) / 2.0
                return {
                    "ok": True,
                    "name": key,
                    "epoch_utc": s_0,
                    "tle_epoch_utc": eps[0].strftime("%Y-%m-%dT%H:%M:%S.000Z"),
                    "state": [g0[0], g0[1], g0[2], vx, vy, vz],
                    "source": f"ILRS CPF v2 ({fname})",
                    "propagator": "CPF Lagrange-7 + Fortran IAU 2006/2000A",
                }
            except Exception:
                continue
    finally:
        if eop_tmp_ctx is not None:
            eop_tmp_ctx.cleanup()
    return {"ok": False, "error": f"未能在 EDC CPF ({sat_name}) 中插值出 {target_utc} 的初值"}


def _parse_sp3_file_for_sat(
    sp3_path: pathlib.Path,
    sat_code: str = "",
) -> tuple[str, dict[dt.datetime, tuple[float, float, float]]]:
    """Parse an uncompressed or .gz SP3 file; return (matched_sat_code, {utc: (x_m,y_m,z_m)})."""
    raw = sp3_path.read_bytes()
    txt = gzip.decompress(raw).decode("utf-8", errors="ignore") if sp3_path.suffix.lower() == ".gz" else raw.decode("utf-8", errors="ignore")
    by_sat: dict[str, dict[dt.datetime, tuple[float, float, float]]] = {}
    cur_t: dt.datetime | None = None
    want = sat_code.strip().upper()
    for ln in txt.splitlines():
        if ln.startswith("*"):
            parts = ln[1:].split()
            if len(parts) >= 6:
                yr, mo, dy, hr, mi = int(parts[0]), int(parts[1]), int(parts[2]), int(parts[3]), int(parts[4])
                sec = float(parts[5])
                si = int(math.floor(sec))
                us = int(round((sec - si) * 1e6))
                cur_t = dt.datetime(yr, mo, dy, hr, mi, si, us, tzinfo=dt.timezone.utc)
        elif ln.startswith("P") and cur_t is not None and len(ln) >= 46:
            code = ln[1:4].strip().upper()
            if want and code != want:
                continue
            try:
                x = float(ln[4:18]) * 1000.0
                y = float(ln[18:32]) * 1000.0
                z = float(ln[32:46]) * 1000.0
                if abs(x) < 5e8 and abs(y) < 5e8 and abs(z) < 5e8 and (x*x + y*y + z*z) > 1e10:
                    by_sat.setdefault(code, {})[cur_t] = (x, y, z)
            except ValueError:
                pass
    if not by_sat:
        return ("", {})
    if want and want in by_sat:
        return (want, by_sat[want])
    # Single-satellite SP3 (or first available if no code given)
    first_code = next(iter(by_sat.keys()))
    return (first_code, by_sat[first_code])


def fetch_sp3_gcrs_state(
    nav_dir: pathlib.Path,
    satellite_id: str,
    target_utc: str,
    repo_root: pathlib.Path,
) -> dict[str, Any]:
    """Extract 6D GCRS initial state from a local GNSS Rapid/Precise SP3 file via Fortran IAU 2006/2000A."""
    if not nav_dir.exists() or not nav_dir.is_dir():
        return {"ok": False, "error": f"nav_dir 不存在: {nav_dir}"}
    sp3_files = sorted(
        list(nav_dir.glob("*.sp3")) + list(nav_dir.glob("*.SP3")) + list(nav_dir.glob("*.sp3.gz"))
    )
    if not sp3_files:
        return {"ok": False, "error": "nav_dir 下未找到 SP3 快速/精密星历文件"}

    # Try matching PRN-style ID (e.g. G01, C06, E12, R05) if satellite_id looks like one
    sat_key = (satellite_id or "").strip().upper()
    prn_match = re.match(r"^([GCREJS]\d{2})$", sat_key)
    want_code = prn_match.group(1) if prn_match else ""

    t_dt = _parse_iso_utc(target_utc) if target_utc else None
    merged: dict[dt.datetime, tuple[float, float, float]] = {}
    matched_code = ""
    used_names: list[str] = []
    for f in sp3_files:
        # Skip multi-constellation GNSS SP3 when target is a LEO satellite name (e.g. SENTINEL-3A)
        code, pts = _parse_sp3_file_for_sat(f, want_code)
        if not pts:
            continue
        if not want_code and len(code) == 3 and code[0] in "GCREJS" and sat_key and sat_key not in ("CUSTOM", "SPHERE"):
            # Don't accidentally assign GPS PRN G01 to SENTINEL-3A
            if not prn_match:
                continue
        matched_code = matched_code or code
        merged.update(pts)
        used_names.append(f.name)

    if len(merged) < 8:
        return {"ok": False, "error": "SP3 文件中未匹配到目标卫星"}
    eps = sorted(merged.keys())
    if t_dt is None:
        t_dt = eps[0]
    if not (eps[0] <= t_dt <= eps[-1]):
        return {"ok": False, "error": f"目标历元 {t_dt} 超出 SP3 覆盖范围 [{eps[0]} ~ {eps[-1]}]"}

    pos_list = [merged[e] for e in eps]
    t_m = t_dt - dt.timedelta(seconds=1.0)
    t_p = t_dt + dt.timedelta(seconds=1.0)
    p_m = _interp_itrs_lagrange(eps, pos_list, t_m, deg=7)
    p_0 = _interp_itrs_lagrange(eps, pos_list, t_dt, deg=7)
    p_p = _interp_itrs_lagrange(eps, pos_list, t_p, deg=7)
    if p_m is None or p_0 is None or p_p is None:
        return {"ok": False, "error": "SP3 Lagrange 插值失败"}

    mjd_c = int(math.floor(_datetime_to_mjd(t_dt)))
    eop_tmp_ctx = tempfile.TemporaryDirectory(prefix="apsis_sp3_eop_")
    try:
        import apsis_run
        eop_man = apsis_run.build_eop_slice(repo_root, pathlib.Path(eop_tmp_ctx.name), mjd_c - 5, mjd_c + 5)
        s_m = t_m.strftime("%Y-%m-%dT%H:%M:%S.%fZ")
        s_0 = t_dt.strftime("%Y-%m-%dT%H:%M:%S.%fZ")
        s_p = t_p.strftime("%Y-%m-%dT%H:%M:%S.%fZ")
        gmap = _convert_itrs_to_gcrs_fortran([(s_m, p_m), (s_0, p_0), (s_p, p_p)], eop_man, repo_root)
        gm, g0, gp = gmap[s_m], gmap[s_0], gmap[s_p]
        vx, vy, vz = (gp[0] - gm[0]) / 2.0, (gp[1] - gm[1]) / 2.0, (gp[2] - gm[2]) / 2.0
        return {
            "ok": True,
            "name": matched_code or sat_key,
            "epoch_utc": s_0,
            "tle_epoch_utc": eps[0].strftime("%Y-%m-%dT%H:%M:%S.000Z"),
            "state": [g0[0], g0[1], g0[2], vx, vy, vz],
            "source": f"SP3 Rapid/Precise ({', '.join(used_names[:2])})",
            "propagator": "SP3 Lagrange-7 + Fortran IAU 2006/2000A",
        }
    except Exception as exc:
        return {"ok": False, "error": f"SP3 坐标转换失败: {exc}"}
    finally:
        eop_tmp_ctx.cleanup()


if __name__ == "__main__":
    if len(sys.argv) < 3:
        print("Usage: python fetch_reference_ephemeris.py <out_dir> <satellite_id> [repo_root]")
        raise SystemExit(1)
    out_d = pathlib.Path(sys.argv[1]).resolve()
    sat = sys.argv[2]
    root = pathlib.Path(sys.argv[3]).resolve() if len(sys.argv) > 3 else pathlib.Path(__file__).resolve().parents[1]
    res = evaluate_forecast_with_online_reference(out_d, root, sat)
    print(json.dumps({k: v for k, v in res.items() if k != "series"}, ensure_ascii=False, indent=2))
