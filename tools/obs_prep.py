"""Observation format parsers, station-table loaders, and arc preparation for Apsis."""
from __future__ import annotations

import csv
import datetime as dt
import hashlib
import json
import math
import pathlib
import re

from apsis_frames import datetime_to_mjd, itrf_to_gcrs

C_LIGHT = 299792458.0

def load_mixed_stations(repo_root: pathlib.Path | None = None) -> dict[str, tuple[float, float, float, str]]:
    """Load station ITRF XYZ coordinates [m] from data/stations/mixed_stations.csv."""
    root = repo_root if repo_root is not None else pathlib.Path(__file__).resolve().parents[1]
    path = root / "data" / "stations" / "mixed_stations.csv"
    out: dict[str, tuple[float, float, float, str]] = {}
    if not path.exists():
        return out
    with path.open("r", encoding="utf-8", errors="ignore") as f:
        for row in csv.DictReader(f):
            code = (row.get("code") or "").strip().upper()
            if not code:
                continue
            try:
                out[code] = (
                    float(row["x_m"]),
                    float(row["y_m"]),
                    float(row["z_m"]),
                    (row.get("source") or "MIXED-STATIONS-CSV").strip(),
                )
            except (KeyError, ValueError):
                continue
    return out



OMEGA_EARTH = 7.2921151467e-5

def split_multi_paths(raw: str | list[str] | None) -> list[str]:
    """Split comma/semicolon/newline-separated observation file paths."""
    if not raw:
        return []
    if isinstance(raw, list):
        items = raw
    else:
        items = re.split(r"[,;\r\n]+", str(raw))
    return [p.strip() for p in items if p and p.strip()]


def _infer_xdd_station(path: pathlib.Path, fields: list[str], known_codes: tuple[str, ...]) -> str:
    joined = (str(path) + " " + " ".join(fields[:2])).upper()
    for code in known_codes:
        if code in joined:
            return code
    return known_codes[0] if known_codes else "UNKNOWN"


def parse_xdd_records(
    path: pathlib.Path,
    known_codes: tuple[str, ...] = (),
) -> list[tuple[dt.datetime, str, str, float, float, float, float, str, str]]:
    """Parse 150mm optical .xdd file into unified observation tuples."""
    if not known_codes:
        known_codes = tuple(load_mixed_stations(pathlib.Path(__file__).resolve().parents[1]).keys())
    rows = []
    for ln in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        f = ln.split()
        if len(f) < 8:
            continue
        try:
            ep = dt.datetime(int(f[2]), int(f[3]), int(f[4]), tzinfo=dt.timezone.utc) + dt.timedelta(hours=float(f[5]))
            ra_deg = float(f[6])
            dec_deg = float(f[7])
            stn = _infer_xdd_station(path, f, known_codes)
            rows.append((ep, "RADEC", stn, ra_deg, dec_deg, 2.0, 2.0, "topocentric-j2000", "xdd"))
        except ValueError:
            continue
    return rows



def inspect_sp3(sp3_path: pathlib.Path):
    """Return (start_dt, end_dt, sat_positions_m: {sat: [(t_s_from_start, x, y, z, clk_s)]})."""
    epochs = []
    sats = {}
    t0 = None
    cur_t = None
    for line in sp3_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if line.startswith("* "):
            p = line[2:].split()
            y, m, d, h, mi = int(p[0]), int(p[1]), int(p[2]), int(p[3]), int(p[4])
            sec = float(p[5])
            ep = dt.datetime(y, m, d, h, mi, 0, tzinfo=dt.timezone.utc) + dt.timedelta(seconds=sec)
            if t0 is None:
                t0 = ep
            cur_t = (ep - t0).total_seconds()
            epochs.append(ep)
        elif line.startswith("PG") and cur_t is not None:
            sv = line[1:4].strip()
            x = float(line[4:18]) * 1000.0
            y = float(line[18:32]) * 1000.0
            z = float(line[32:46]) * 1000.0
            clk = float(line[46:60]) * 1e-6
            if abs(x) < 1e11 and abs(clk) < 0.9:
                sats.setdefault(sv, []).append((cur_t, x, y, z, clk))
    if not epochs:
        raise RuntimeError(f"No epochs found in SP3 file: {sp3_path}")
    return epochs[0], epochs[-1], sats


def lagrange_sp3(series, t_q: float):
    # 9-point Lagrange interpolation in SP3
    if not series:
        return None
    idx = 0
    for i, item in enumerate(series):
        if item[0] <= t_q:
            idx = i
        else:
            break
    i0 = max(0, min(len(series) - 9, idx - 4))
    i1 = min(len(series), i0 + 9)
    pts = series[i0:i1]
    if len(pts) < 4:
        return None
    x = y = z = c = 0.0
    for i, (ti, xi, yi, zi, ci) in enumerate(pts):
        w = 1.0
        for j, (tj, _, _, _, _) in enumerate(pts):
            if i != j:
                w *= (t_q - tj) / (ti - tj)
        x += w * xi
        y += w * yi
        z += w * zi
        c += w * ci
    return (x, y, z, c)


def solve_3x3(A, b):
    # Gaussian elimination for 4x4 (or nxn)
    n = len(b)
    M = [list(A[i]) + [b[i]] for i in range(n)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(M[r][col]))
        M[col], M[piv] = M[piv], M[col]
        if abs(M[col][col]) < 1e-18:
            return None
        for r in range(col + 1, n):
            f = M[r][col] / M[col][col]
            for c in range(col, n + 1):
                M[r][c] -= f * M[col][c]
    x = [0.0] * n
    for i in range(n - 1, -1, -1):
        s = M[i][n] - sum(M[i][j] * x[j] for j in range(i + 1, n))
        x[i] = s / M[i][i]
    return x


def estimate_itrf_spp(obs_list, sp3_sats, t_sp3_start: dt.datetime, ep_dt: dt.datetime):
    t_q = (ep_dt - t_sp3_start).total_seconds()
    meas = []
    for sv, pr in obs_list:
        pos = lagrange_sp3(sp3_sats.get(sv, []), t_q)
        if pos is not None:
            meas.append((sv, pr, pos))
    if len(meas) < 4:
        return None
    x, y, z, clk_m = 0.0, 0.0, 0.0, 0.0
    for _ in range(8):
        H = []
        v = []
        for sv, pr, (sx, sy, sz, sclk) in meas:
            dx, dy, dz = sx - x, sy - y, sz - z
            rho = math.sqrt(dx * dx + dy * dy + dz * dz)
            if rho < 1.0:
                continue
            # Light-time Sagnac rotation (approx)
            tau = rho / C_LIGHT
            sx_r = sx + OMEGA_EARTH * tau * sy
            sy_r = sy - OMEGA_EARTH * tau * sx
            dx, dy, dz = sx_r - x, sy_r - y, sz - z
            rho = math.sqrt(dx * dx + dy * dy + dz * dz)
            pred = rho + clk_m - C_LIGHT * sclk
            v.append(pr - pred)
            H.append([-dx / rho, -dy / rho, -dz / rho, 1.0])
        if len(H) < 4:
            return None
        HTH = [[sum(H[k][i] * H[k][j] for k in range(len(H))) for j in range(4)] for i in range(4)]
        HTv = [sum(H[k][i] * v[k] for k in range(len(H))) for i in range(4)]
        step = solve_3x3(HTH, HTv)
        if step is None:
            return None
        x += step[0]
        y += step[1]
        z += step[2]
        clk_m += step[3]
        if math.sqrt(sum(s * s for s in step[:3])) < 0.1:
            break
    return (x, y, z)



def itrf_to_gcrs_approx(r_itrf, v_itrf, ep_gps):
    return itrf_to_gcrs(r_itrf, v_itrf, ep_gps)


def refine_kepler_j2_from_spp(spp_samples):
    """Fit 6-state [r0, v0] in GCRS at spp_samples[0][0] using RK4 2-body+J2 to 8 SPP positions."""
    mu = 3.986004415e14
    re = 6378136.3
    j2 = 1.08262668e-3

    def accel(r):
        rn = math.sqrt(r[0] ** 2 + r[1] ** 2 + r[2] ** 2)
        inv_r3 = -mu / (rn ** 3)
        z2_r2 = (r[2] / rn) ** 2
        fac = 1.5 * j2 * mu * (re ** 2) / (rn ** 5)
        return [
            inv_r3 * r[0] + fac * r[0] * (5.0 * z2_r2 - 1.0),
            inv_r3 * r[1] + fac * r[1] * (5.0 * z2_r2 - 1.0),
            inv_r3 * r[2] + fac * r[2] * (5.0 * z2_r2 - 3.0),
        ]

    def prop(x0, t_end):
        x = list(x0)
        n_steps = max(1, int(math.ceil(abs(t_end) / 15.0)))
        h = t_end / n_steps
        for _ in range(n_steps):
            def f(s):
                a = accel(s[:3])
                return s[3:] + a
            k1 = f(x)
            k2 = f([x[i] + 0.5 * h * k1[i] for i in range(6)])
            k3 = f([x[i] + 0.5 * h * k2[i] for i in range(6)])
            k4 = f([x[i] + h * k3[i] for i in range(6)])
            x = [x[i] + (h / 6.0) * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]) for i in range(6)]
        return x

    t0 = spp_samples[0][0]
    r0 = spp_samples[0][1]
    r1 = spp_samples[1][1]
    r2 = spp_samples[2][1]
    dt02 = spp_samples[2][0] - spp_samples[0][0]
    v_init = [(r2[i] - r0[i]) / dt02 for i in range(3)]
    # Start at sample[1] and refine [r, v] to all samples
    t_ref = spp_samples[1][0]
    x = list(r1) + v_init
    eps = [1.0, 1.0, 1.0, 1e-3, 1e-3, 1e-3]
    for _ in range(5):
        H, b = [], []
        for t_k, r_obs in spp_samples:
            dt_k = t_k - t_ref
            x_nom = prop(x, dt_k) if abs(dt_k) > 1e-6 else list(x)
            cols = []
            for j in range(6):
                xp = list(x)
                xp[j] += eps[j]
                x_p = prop(xp, dt_k) if abs(dt_k) > 1e-6 else xp
                cols.append([(x_p[i] - x_nom[i]) / eps[j] for i in range(3)])
            for i in range(3):
                b.append(r_obs[i] - x_nom[i])
                H.append([cols[j][i] for j in range(6)])
        HTH = [[sum(H[k][i] * H[k][j] for k in range(len(H))) for j in range(6)] for i in range(6)]
        HTb = [sum(H[k][i] * b[k] for k in range(len(H))) for i in range(6)]
        dx = solve_3x3(HTH, HTb)
        if dx is None:
            break
        x = [x[i] + dx[i] for i in range(6)]
        if math.sqrt(sum(d * d for d in dx[:3])) < 0.5:
            break
    return t_ref, x


def parse_utc_bound(s: str, is_end: bool = False) -> dt.datetime | None:
    """Parse ISO UTC datetime or YYYY-MM-DD date string into aware UTC datetime."""
    txt = (s or "").strip()
    if not txt:
        return None
    if re.fullmatch(r"\d{4}-\d{2}-\d{2}", txt):
        d = dt.date.fromisoformat(txt)
        if is_end:
            return dt.datetime(d.year, d.month, d.day, 23, 59, 59, 999999, tzinfo=dt.timezone.utc)
        return dt.datetime(d.year, d.month, d.day, 0, 0, 0, tzinfo=dt.timezone.utc)
    val = dt.datetime.fromisoformat(txt.replace("Z", "+00:00"))
    if val.tzinfo is None:
        val = val.replace(tzinfo=dt.timezone.utc)
    return val.astimezone(dt.timezone.utc)


def scan_observation_span(obs_input: str | pathlib.Path | list[str], mode: str = "") -> dict:
    """Scan one or more observation files and return combined UTC span + per-day observation counts."""
    if isinstance(obs_input, pathlib.Path):
        paths = [obs_input]
    else:
        paths = [pathlib.Path(p) for p in split_multi_paths(obs_input)]
    if not paths:
        return {"ok": False, "error": "缺少观测文件路径"}
    for op in paths:
        if not op.exists() or not op.is_file():
            return {"ok": False, "error": f"文件不存在: {op}"}

    daily: dict[str, int] = {}
    first_ep: dt.datetime | None = None
    last_ep: dt.datetime | None = None
    total = 0
    formats: list[str] = []

    def record(ep: dt.datetime) -> None:
        nonlocal first_ep, last_ep, total
        ep_u = ep.astimezone(dt.timezone.utc) if ep.tzinfo else ep.replace(tzinfo=dt.timezone.utc)
        if first_ep is None or ep_u < first_ep:
            first_ep = ep_u
        if last_ep is None or ep_u > last_ep:
            last_ep = ep_u
        key = ep_u.strftime("%Y-%m-%d")
        daily[key] = daily.get(key, 0) + 1
        total += 1

    try:
        for obs_path in paths:
            suffix = obs_path.suffix.lower()
            if suffix == ".xdd":
                formats.append("xdd")
                for row in parse_xdd_records(obs_path):
                    record(row[0])
                continue

            with obs_path.open("r", encoding="utf-8", errors="ignore") as f:
                head_lines = []
                for _ in range(40):
                    ln = f.readline()
                    if not ln:
                        break
                    head_lines.append(ln)
                f.seek(0)

                is_csv = suffix == ".csv" or (head_lines and "utc" in head_lines[0].lower() and "," in head_lines[0])
                is_rinex = any("RINEX VERSION" in h or "END OF HEADER" in h for h in head_lines)
                is_crd = suffix in (".np2", ".crd", ".npt", ".fr") or any(
                    h.startswith(("H1 ", "H2 ", "H3 ", "h1 ", "h2 ", "h3 ")) for h in head_lines
                )

                if is_csv:
                    formats.append("csv")
                    reader = csv.DictReader(f)
                    utc_col = next((c for c in (reader.fieldnames or []) if c.lower() in ("utc", "epoch_utc", "time")), None)
                    if utc_col:
                        for row in reader:
                            raw = (row.get(utc_col) or "").strip()
                            if not raw:
                                continue
                            try:
                                record(dt.datetime.fromisoformat(raw.replace("Z", "+00:00")))
                            except ValueError:
                                pass
                elif is_rinex:
                    formats.append("rinex")
                    for ln in f:
                        if ln.startswith(">"):
                            p = ln[2:].split()
                            if len(p) >= 6:
                                try:
                                    ep = dt.datetime(
                                        int(p[0]), int(p[1]), int(p[2]), int(p[3]), int(p[4]), 0, tzinfo=dt.timezone.utc
                                    ) + dt.timedelta(seconds=float(p[5]))
                                    record(ep)
                                except ValueError:
                                    pass
                elif is_crd:
                    formats.append("crd")
                    cur_date: dt.date | None = None
                    for raw in f:
                        s = raw.strip()
                        if not s:
                            continue
                        parts = s.split()
                        tag = parts[0].upper()
                        if tag == "H4" and len(parts) >= 5:
                            try:
                                cur_date = dt.date(int(parts[2]), int(parts[3]), int(parts[4]))
                            except ValueError:
                                cur_date = None
                        elif tag in ("10", "11") and cur_date is not None and len(parts) >= 3:
                            try:
                                sod = float(parts[1])
                                tof = float(parts[2])
                                if 0.001 < tof < 0.5:
                                    ep = dt.datetime.combine(cur_date, dt.time(0, 0), tzinfo=dt.timezone.utc) + dt.timedelta(seconds=sod)
                                    record(ep)
                            except ValueError:
                                pass
    except Exception as exc:
        return {"ok": False, "error": str(exc)}

    fmt = "+".join(dict.fromkeys(formats)) if formats else "unknown"
    if total == 0 or first_ep is None or last_ep is None:
        return {"ok": False, "error": "未能从观测文件中解析出有效时间范围", "format": fmt}

    return {
        "ok": True,
        "format": fmt,
        "file_count": len(paths),
        "first_utc": first_ep.strftime("%Y-%m-%dT%H:%M:%S.000Z"),
        "last_utc": last_ep.strftime("%Y-%m-%dT%H:%M:%S.000Z"),
        "first_date": first_ep.strftime("%Y-%m-%d"),
        "last_date": last_ep.strftime("%Y-%m-%d"),
        "total_points": total,
        "daily_counts": dict(sorted(daily.items())),
    }


def prepare_rinex3_and_auto_state(
    rinex_in: pathlib.Path,
    sp3_path: pathlib.Path,
    out_dir: pathlib.Path,
    decimate_s: float,
    need_state: bool,
    obs_start_utc: str = "",
    obs_end_utc: str = "",
):
    sp3_start, sp3_end, sp3_sats = inspect_sp3(sp3_path)
    safe_start = sp3_start + dt.timedelta(minutes=30)
    safe_end = sp3_end - dt.timedelta(minutes=30)
    b_start = parse_utc_bound(obs_start_utc, is_end=False)
    b_end = parse_utc_bound(obs_end_utc, is_end=True)
    if b_start and b_start > safe_start:
        safe_start = b_start
    if b_end and b_end < safe_end:
        safe_end = b_end

    lines = rinex_in.read_text(encoding="utf-8", errors="ignore").splitlines()
    hdr_end = next(i for i, l in enumerate(lines) if "END OF HEADER" in l)
    header = lines[: hdr_end + 1]

    # Detect C1C/C1W column index from SYS / # / OBS TYPES
    c1_idx = 0
    for h in header:
        if "SYS / # / OBS TYPES" in h and h.startswith("G"):
            tokens = h[6:58].split()
            # h[6:58] starts with count (e.g. '9'), followed by obs codes
            obs_codes = tokens[1:] if (tokens and tokens[0].isdigit()) else tokens
            for idx_t, tok in enumerate(obs_codes):
                if tok in ("C1C", "C1W"):
                    c1_idx = idx_t
                    break

    epochs = []
    cur_ep = None
    cur_lines = []
    for l in lines[hdr_end + 1 :]:
        if l.startswith(">"):
            if cur_ep is not None:
                epochs.append((cur_ep, cur_lines))
            p = l[2:].split()
            y, m, d, h, mi = int(p[0]), int(p[1]), int(p[2]), int(p[3]), int(p[4])
            sec = float(p[5])
            cur_ep = dt.datetime(y, m, d, h, mi, 0, tzinfo=dt.timezone.utc) + dt.timedelta(seconds=sec)
            cur_lines = [l]
        elif cur_ep is not None:
            cur_lines.append(l)
    if cur_ep is not None:
        epochs.append((cur_ep, cur_lines))

    kept = []
    last_kept = None
    for ep, elines in epochs:
        if ep < safe_start or ep > safe_end:
            continue
        if last_kept is None or (ep - last_kept).total_seconds() >= decimate_s - 0.5:
            kept.append((ep, elines))
            last_kept = ep

    if len(kept) < 3:
        raise RuntimeError(f"Fewer than 3 RINEX epochs inside SP3 safe window [{safe_start}, {safe_end}]")

    trimmed_path = out_dir / "obs_trimmed.obs"
    out_lines = list(header)
    for _, elines in kept:
        out_lines.extend(elines)
    trimmed_path.write_text("\n".join(out_lines) + "\n", encoding="utf-8")

    first_ep_gps = kept[0][0]
    last_ep_gps = kept[-1][0]
    auto_epoch_utc = None
    auto_state = None
    if need_state:
        def extract_pr(elines):
            res = []
            for sline in elines[1:]:
                if not sline.startswith("G"):
                    continue
                sv = sline[:3].strip()
                col0 = 3 + 16 * c1_idx
                fld = sline[col0 : col0 + 14].strip() if len(sline) >= col0 + 14 else ""
                if fld:
                    try:
                        res.append((sv, float(fld)))
                    except ValueError:
                        pass
            return res

        spp_gcrs = []
        for idx_s in range(min(8, len(kept))):
            r_it = estimate_itrf_spp(extract_pr(kept[idx_s][1]), sp3_sats, sp3_start, kept[idx_s][0])
            if r_it is not None:
                g_st = itrf_to_gcrs_approx(r_it, [0.0, 0.0, 0.0], kept[idx_s][0])
                spp_gcrs.append(((kept[idx_s][0] - kept[0][0]).total_seconds(), g_st[:3]))
        if len(spp_gcrs) < 4:
            raise RuntimeError("Automatic SPP initial state failed (fewer than 4 valid GPS epochs)")
        t_ref_off, auto_state = refine_kepler_j2_from_spp(spp_gcrs)
        # Drop kept[0] so obs starts at kept[1] (matching t_ref_off)
        kept = kept[1:]
        out_lines = list(header)
        for _, elines in kept:
            out_lines.extend(elines)
        trimmed_path.write_text("\n".join(out_lines) + "\n", encoding="utf-8")
        first_ep_gps = kept[0][0]
        ep_utc = first_ep_gps - dt.timedelta(seconds=18.0)
        auto_epoch_utc = ep_utc.strftime("%Y-%m-%dT%H:%M:%S.000Z")

    return trimmed_path, first_ep_gps, last_ep_gps, auto_epoch_utc, auto_state


def discover_nav_files(nav_dir: pathlib.Path, obs_date: str):
    sp3 = next(nav_dir.glob("*.SP3"), None) or next(nav_dir.glob("*.sp3"), None)
    clk = next(nav_dir.glob("*.CLK"), None) or next(nav_dir.glob("*.clk"), None)
    atx = next(nav_dir.glob("igs*.atx"), None) or next(nav_dir.glob("*.atx"), None)
    bia = next(nav_dir.glob("*OSB*.BIA"), None) or next(nav_dir.glob("*.BIA"), None)
    return sp3, clk, atx, bia


def parse_sinex_epoch(tag: str, is_end: bool = False) -> dt.datetime:
    if tag == "00:000:00000":
        return dt.datetime(2099, 12, 31, tzinfo=dt.timezone.utc) if is_end else dt.datetime(1950, 1, 1, tzinfo=dt.timezone.utc)
    yy, doy, sod = [int(x) for x in tag.split(":")]
    yr = (1900 + yy) if yy >= 50 else (2000 + yy)
    return dt.datetime(yr, 1, 1, tzinfo=dt.timezone.utc) + dt.timedelta(days=doy - 1, seconds=sod)


def load_itrf_ssc_stations(ssc_path: pathlib.Path, target_year: float) -> dict[str, tuple[float, float, float]]:
    raw: dict[str, dict[str, tuple[int, float]]] = {}
    in_est = False
    for ln in ssc_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if ln.startswith("+SOLUTION/ESTIMATE"):
            in_est = True
            continue
        if ln.startswith("-SOLUTION/ESTIMATE"):
            break
        if not in_est or ln.startswith("*"):
            continue
        parts = ln.split()
        if len(parts) >= 9 and parts[1] in ("STAX", "STAY", "STAZ", "VELX", "VELY", "VELZ"):
            soln = int(parts[4]) if parts[4].isdigit() else 1
            d = raw.setdefault(parts[2], {})
            prev = d.get(parts[1])
            if prev is None or soln >= prev[0]:
                d[parts[1]] = (soln, float(parts[8]))
    dt_yr = target_year - 2020.0
    stations: dict[str, tuple[float, float, float]] = {}
    for code, d in raw.items():
        if "STAX" in d and "STAY" in d and "STAZ" in d:
            stations[code] = (
                d["STAX"][1] + d.get("VELX", (0, 0.0))[1] * dt_yr,
                d["STAY"][1] + d.get("VELY", (0, 0.0))[1] * dt_yr,
                d["STAZ"][1] + d.get("VELZ", (0, 0.0))[1] * dt_yr,
            )
    return stations


def load_ilrs_eccentricities(ecc_path: pathlib.Path, ref_epoch: dt.datetime) -> tuple[dict[str, tuple[float, float, float]], dict[str, tuple[float, float, float]]]:
    by_cdp: dict[str, tuple[float, float, float]] = {}
    by_pad: dict[str, tuple[float, float, float]] = {}
    in_ecc = False
    for ln in ecc_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if ln.startswith("+SITE/ECCENTRICITY"):
            in_ecc = True
            continue
        if ln.startswith("-SITE/ECCENTRICITY"):
            break
        if not in_ecc or ln.startswith("*"):
            continue
        parts = ln.split()
        if len(parts) >= 11 and parts[6] == "XYZ":
            t_start = parse_sinex_epoch(parts[4], is_end=False)
            t_end = parse_sinex_epoch(parts[5], is_end=True)
            if t_start <= ref_epoch <= t_end:
                xyz = (float(parts[7]), float(parts[8]), float(parts[9]))
                by_cdp[parts[10]] = xyz
                by_pad[parts[0]] = xyz
    return by_cdp, by_pad


def prepare_slr_crd_to_csv(
    crd_path: pathlib.Path,
    ssc_path: pathlib.Path,
    ecc_path: pathlib.Path | None,
    out_dir: pathlib.Path,
    epoch_utc_str: str = "",
    sigma_m: float = 0.05,
    align_epoch_if_after_obs: bool = False,
    obs_start_utc: str = "",
    obs_end_utc: str = "",
) -> tuple[pathlib.Path, str, int, int, str]:
    """Parse CRD v1/v2 (.np2/.crd) + ITRF SSC + ILRS eccentricity into unified CSV."""
    c_light = 299792458.0
    ilrs_to_sat = {"7603901": "LAGEOS-1", "9207002": "LAGEOS-2", "8606101": "AJISAI", "1104301": "HY-2A"}
    detected_sat = ""

    raw_passes = []
    cur_pad = ""
    cur_cdp = ""
    cur_date: dt.date | None = None
    cur_wl = 532.08
    cur_met: list[tuple[dt.datetime, float, float, float]] = []
    cur_pts: list[tuple[dt.datetime, float]] = []

    def flush_pass():
        if cur_pts and cur_pad:
            raw_passes.append((cur_pad, cur_cdp, cur_wl, list(cur_met), list(cur_pts)))

    for ln in crd_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        parts = ln.split()
        if not parts:
            continue
        tag = parts[0].upper()
        if tag == "H2" and len(parts) >= 5:
            flush_pass()
            cur_pad = parts[2]
            cur_cdp = f"{cur_pad}{parts[3].zfill(2)}{parts[4].zfill(2)}"
            cur_wl = 532.08
            cur_met, cur_pts = [], []
        elif tag == "H3" and len(parts) >= 3 and not detected_sat:
            detected_sat = ilrs_to_sat.get(parts[2], "")
        elif tag == "H4" and len(parts) >= 8:
            yr, mo, dy = int(parts[2]), int(parts[3]), int(parts[4])
            cur_date = dt.date(yr, mo, dy)
        elif tag == "C0" and len(parts) >= 3:
            try:
                cur_wl = float(parts[2])
            except ValueError:
                pass
        elif tag == "20" and len(parts) >= 5 and cur_date is not None:
            try:
                sod = float(parts[1])
                p_hpa, t_k, rh = float(parts[2]), float(parts[3]), float(parts[4])
                t_obs = dt.datetime.combine(cur_date, dt.time(0, 0), tzinfo=dt.timezone.utc) + dt.timedelta(seconds=sod)
                if 200.0 < p_hpa < 1200.0 and 200.0 < t_k < 350.0:
                    cur_met.append((t_obs, p_hpa, t_k, rh))
            except ValueError:
                pass
        elif tag in ("10", "11") and cur_pad and cur_date is not None and len(parts) >= 3:
            try:
                sod = float(parts[1])
                tof = float(parts[2])
                epoch_event = 2
                if len(parts) >= 5 and parts[4].lstrip("+-").isdigit():
                    epoch_event = int(parts[4])
                rx_shift_s = 0.0 if epoch_event == 0 else (0.5 * tof if epoch_event == 1 else tof)
                t_obs = (
                    dt.datetime.combine(cur_date, dt.time(0, 0), tzinfo=dt.timezone.utc)
                    + dt.timedelta(seconds=sod + rx_shift_s)
                )
                if 0.001 < tof < 0.5:
                    cur_pts.append((t_obs, 0.5 * c_light * tof))
            except ValueError:
                pass
        elif tag == "H8":
            flush_pass()
            cur_pad, cur_met, cur_pts = "", [], []
    flush_pass()

    if not raw_passes:
        raise ValueError(f"No valid CRD normal/full-rate points found in {crd_path}")

    b_start = parse_utc_bound(obs_start_utc, is_end=False)
    b_end = parse_utc_bound(obs_end_utc, is_end=True)
    if b_start or b_end:
        filtered_passes = []
        for pad, cdp, wl, met_list, pts in raw_passes:
            f_pts = [
                pt for pt in pts
                if (b_start is None or pt[0] >= b_start) and (b_end is None or pt[0] <= b_end)
            ]
            if f_pts:
                filtered_passes.append((pad, cdp, wl, met_list, f_pts))
        raw_passes = filtered_passes
        if not raw_passes:
            raise ValueError(
                f"所选观测时间段 [{obs_start_utc or '...'} ~ {obs_end_utc or '...'}] 内没有有效的 SLR 观测数据"
            )

    all_epochs = [pt[0] for p in raw_passes for pt in p[4]]
    first_ep, last_ep = min(all_epochs), max(all_epochs)
    if epoch_utc_str:
        ep_dt = dt.datetime.fromisoformat(epoch_utc_str.replace("Z", "+00:00"))
        if ep_dt.tzinfo is None:
            ep_dt = ep_dt.replace(tzinfo=dt.timezone.utc)
        if ep_dt > first_ep:
            if align_epoch_if_after_obs:
                ep_dt = first_ep
                epoch_utc_str = ep_dt.strftime("%Y-%m-%dT%H:%M:%S.000Z")
            else:
                raise ValueError(
                    f"定轨参考历元 ({ep_dt.isoformat()}) 晚于观测起始时间 ({first_ep.isoformat()})，"
                    "请留空参考历元以自动对齐观测起点"
                )
    else:
        ep_dt = first_ep
        epoch_utc_str = ep_dt.strftime("%Y-%m-%dT%H:%M:%S.000Z")

    target_year = ep_dt.year + (ep_dt.timetuple().tm_yday - 1.0) / 365.25
    stations = load_itrf_ssc_stations(ssc_path, target_year)
    ecc_cdp, ecc_pad = load_ilrs_eccentricities(ecc_path, ep_dt) if (ecc_path and ecc_path.exists()) else ({}, {})

    # Write unified station_csv + observation_csv
    used_pads = sorted({pad for pad, _, _, _, _ in raw_passes if pad in stations})
    if not used_pads:
        raise ValueError(f"No CRD stations matched ITRF station catalog ({ssc_path})")

    stations_csv = out_dir / "slr_stations.csv"
    with stations_csv.open("w", encoding="utf-8", newline="\n") as f:
        f.write("code,x_m,y_m,z_m,source\n")
        for pad in used_pads:
            sx, sy, sz = stations[pad]
            ex, ey, ez = ecc_pad.get(pad, (0.0, 0.0, 0.0))
            f.write(f"{pad},{sx + ex:.6f},{sy + ey:.6f},{sz + ez:.6f},ITRF2020-ILRS\n")

    # Fallback met records across passes of the same station when a single CRD block omits tag '20'
    met_by_pad: dict[str, list[tuple[dt.datetime, float, float, float]]] = {}
    for pad, _, _, met_list, _ in raw_passes:
        if met_list:
            met_by_pad.setdefault(pad, []).extend(met_list)

    rows = []
    for pad, cdp, wl, met_list, pts in raw_passes:
        if pad not in stations:
            continue
        fallback_met = met_list or met_by_pad.get(pad, [])
        for t_obs, rng_m in pts:
            if fallback_met:
                best_m = min(fallback_met, key=lambda m: abs((m[0] - t_obs).total_seconds()))
                p_hpa, t_k, rh = best_m[1], best_m[2], best_m[3]
            else:
                p_hpa, t_k, rh = 1013.25, 288.15, 50.0
            rows.append((t_obs, pad, rng_m, sigma_m, p_hpa, t_k, rh, wl))

    if not rows:
        raise ValueError(f"No CRD points matched ITRF station catalog ({ssc_path})")
    rows.sort(key=lambda r: r[0])

    obs_csv = out_dir / "slr_obs.csv"
    with obs_csv.open("w", encoding="utf-8", newline="\n") as f:
        f.write("utc,type,station,value1,value2,sigma1,sigma2,convention,group,p,t,rh,wl,com,count_s\n")
        for t_obs, pad, rng_m, sig, p_hpa, t_k, rh, wl in rows:
            utc_s = t_obs.strftime("%Y-%m-%dT%H:%M:%S.%f")
            f.write(f"{utc_s},SLR,{pad},{rng_m:.6f},,{sig:.4f},,two-way,slr,{p_hpa:.2f},{t_k:.2f},{rh:.1f},{wl:.2f},,\n")

    mjd0 = int(math.floor(datetime_to_mjd(min(ep_dt, first_ep))))
    mjd_end = int(math.ceil(datetime_to_mjd(last_ep)))
    return obs_csv, stations_csv, epoch_utc_str, mjd0, mjd_end, detected_sat


def prepare_multi_obs_to_csv(
    obs_paths: list[pathlib.Path],
    ssc_path: pathlib.Path,
    ecc_path: pathlib.Path | None,
    user_station_csv: pathlib.Path | None,
    out_dir: pathlib.Path,
    epoch_utc_str: str = "",
    align_epoch_if_after_obs: bool = False,
    obs_start_utc: str = "",
    obs_end_utc: str = "",
) -> tuple[pathlib.Path, pathlib.Path, str, int, int, str, int | None]:
    """Merge multiple .xdd / .np2 / .crd / .csv observation files into unified CSV + station CSV."""
    records: list[tuple[dt.datetime, str, str, str, str, str, str, str, str, str, str, str, str, str, str]] = []
    # (ep_dt, type, station, v1, v2, s1, s2, conv, grp, p, t, rh, wl, com, count_s)
    detected_sat = ""
    detected_norad: int | None = None
    crd_files: list[pathlib.Path] = []

    for op in obs_paths:
        suf = op.suffix.lower()
        if suf == ".xdd":
            for ep, typ, stn, v1, v2, s1, s2, conv, grp in parse_xdd_records(op):
                records.append((ep, typ, stn, f"{v1:.8f}", f"{v2:.8f}", f"{s1:.4f}", f"{s2:.4f}", conv, grp, "", "", "", "", "", ""))
        elif suf in (".np2", ".crd", ".npt", ".fr"):
            crd_files.append(op)
        else:
            # Unified CSV
            with op.open("r", encoding="utf-8", errors="ignore") as f:
                reader = csv.DictReader(f)
                for row in reader:
                    raw_u = (row.get("utc") or "").strip()
                    if not raw_u:
                        continue
                    try:
                        ep = dt.datetime.fromisoformat(raw_u.replace("Z", "+00:00"))
                        if ep.tzinfo is None:
                            ep = ep.replace(tzinfo=dt.timezone.utc)
                    except ValueError:
                        continue
                    records.append((
                        ep,
                        (row.get("type") or "RANGE").strip(),
                        (row.get("station") or "").strip(),
                        (row.get("value1") or "").strip(),
                        (row.get("value2") or "").strip(),
                        (row.get("sigma1") or "").strip(),
                        (row.get("sigma2") or "").strip(),
                        (row.get("convention") or "").strip(),
                        (row.get("group") or "").strip(),
                        (row.get("p") or "").strip(),
                        (row.get("t") or "").strip(),
                        (row.get("rh") or "").strip(),
                        (row.get("wl") or "").strip(),
                        (row.get("com") or "").strip(),
                        (row.get("count_s") or "").strip(),
                    ))

    # Parse any CRD files into unified rows and merge station coordinates from data/stations/mixed_stations.csv
    station_map: dict[str, tuple[float, float, float, str]] = load_mixed_stations(pathlib.Path(__file__).resolve().parents[1])

    if user_station_csv and user_station_csv.exists():
        with user_station_csv.open("r", encoding="utf-8", errors="ignore") as f:
            for row in csv.DictReader(f):
                c = (row.get("code") or "").strip()
                if c:
                    station_map[c] = (
                        float(row["x_m"]),
                        float(row["y_m"]),
                        float(row["z_m"]),
                        (row.get("source") or "USER-CSV").strip(),
                    )

    for idx_c, crd_p in enumerate(crd_files):
        sub_dir = out_dir / f"_crd_tmp_{idx_c}"
        sub_dir.mkdir(parents=True, exist_ok=True)
        c_obs, c_sta, _, _, _, c_sat = prepare_slr_crd_to_csv(
            crd_p, ssc_path, ecc_path, sub_dir, epoch_utc_str="", align_epoch_if_after_obs=True
        )
        if not detected_sat and c_sat:
            detected_sat = c_sat
        with c_sta.open("r", encoding="utf-8", errors="ignore") as f:
            for row in csv.DictReader(f):
                c = (row.get("code") or "").strip()
                if c:
                    station_map[c] = (float(row["x_m"]), float(row["y_m"]), float(row["z_m"]), "ITRF2020-ILRS")
        with c_obs.open("r", encoding="utf-8", errors="ignore") as f:
            for row in csv.DictReader(f):
                ep = dt.datetime.fromisoformat(row["utc"].replace("Z", "+00:00"))
                if ep.tzinfo is None:
                    ep = ep.replace(tzinfo=dt.timezone.utc)
                records.append((
                    ep, row["type"], row["station"], row["value1"], row["value2"],
                    row["sigma1"], row["sigma2"], row["convention"], row["group"],
                    row["p"], row["t"], row["rh"], row["wl"], row["com"], row["count_s"],
                ))

    b_start = parse_utc_bound(obs_start_utc, is_end=False)
    b_end = parse_utc_bound(obs_end_utc, is_end=True)
    if b_start or b_end:
        records = [
            r for r in records
            if (b_start is None or r[0] >= b_start) and (b_end is None or r[0] <= b_end)
        ]

    if not records:
        raise ValueError("所选多源观测文件/时间段内没有有效的观测数据")

    records.sort(key=lambda r: r[0])
    first_ep, last_ep = records[0][0], records[-1][0]

    if epoch_utc_str:
        ep_dt = dt.datetime.fromisoformat(epoch_utc_str.replace("Z", "+00:00"))
        if ep_dt.tzinfo is None:
            ep_dt = ep_dt.replace(tzinfo=dt.timezone.utc)
        if ep_dt > first_ep:
            if align_epoch_if_after_obs:
                ep_dt = first_ep
                epoch_utc_str = ep_dt.strftime("%Y-%m-%dT%H:%M:%S.000Z")
            else:
                raise ValueError(
                    f"定轨参考历元 ({ep_dt.isoformat()}) 晚于观测起始时间 ({first_ep.isoformat()})，"
                    "请留空参考历元以自动对齐观测起点"
                )
    else:
        ep_dt = first_ep
        epoch_utc_str = ep_dt.strftime("%Y-%m-%dT%H:%M:%S.000Z")

    used_stns = sorted({r[2] for r in records if r[2] in station_map})
    if not used_stns:
        raise ValueError("未匹配到任何测站坐标，请提供 station_file 或检查测站代码")

    stations_csv = out_dir / "mixed_stations.csv"
    with stations_csv.open("w", encoding="utf-8", newline="\n") as f:
        f.write("code,x_m,y_m,z_m,source\n")
        for c in used_stns:
            sx, sy, sz, src = station_map[c]
            f.write(f"{c},{sx:.6f},{sy:.6f},{sz:.6f},{src}\n")

    obs_csv = out_dir / "mixed_obs.csv"
    with obs_csv.open("w", encoding="utf-8", newline="\n") as f:
        f.write("utc,type,station,value1,value2,sigma1,sigma2,convention,group,p,t,rh,wl,com,count_s\n")
        for r in records:
            if r[2] not in station_map:
                continue
            utc_s = r[0].strftime("%Y-%m-%dT%H:%M:%S.%f")
            f.write(",".join([utc_s, r[1], r[2], r[3], r[4], r[5], r[6], r[7], r[8], r[9], r[10], r[11], r[12], r[13], r[14]]) + "\n")

    mjd0 = int(math.floor(datetime_to_mjd(min(ep_dt, first_ep))))
    mjd_end = int(math.ceil(datetime_to_mjd(last_ep)))
    return obs_csv, stations_csv, epoch_utc_str, mjd0, mjd_end, detected_sat, detected_norad


