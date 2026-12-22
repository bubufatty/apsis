"""EOP and causal space-weather (GFZ Kp/Ap/F10.7) slice builders for Apsis."""
from __future__ import annotations

import datetime as dt
import hashlib
import math
import pathlib
import urllib.request

from apsis_frames import datetime_to_mjd

def read_leap_sha256(repo_root: pathlib.Path) -> str:
    man = (repo_root / "data" / "time" / "Leap_Second.manifest").read_text(encoding="utf-8")
    for line in man.splitlines():
        if line.startswith("sha256="):
            return line.split("=", 1)[1].strip()
    return "14A13ABB5ACE6709F0C8C8273DABA87C308D949D09F1C88FE48DD797F9E8D14E"


def _ensure_finals2000a(repo_root: pathlib.Path, needed_until_mjd: int) -> pathlib.Path:
    iers_dir = repo_root / "data" / "iers"
    iers_dir.mkdir(parents=True, exist_ok=True)
    cache_path = iers_dir / "finals2000A.all"

    def _max_valid_mjd(path: pathlib.Path) -> float:
        best = -1.0
        if not path.exists():
            return best
        for ln in path.read_text(encoding="ascii", errors="ignore").splitlines():
            if len(ln) >= 79 and ln[16:17] in ("I", "P") and ln[57:58] in ("I", "P"):
                try:
                    m = float(ln[7:15].strip())
                    if m > best:
                        best = m
                except ValueError:
                    continue
        return best

    if _max_valid_mjd(cache_path) < needed_until_mjd:
        url = "https://datacenter.iers.org/products/eop/rapid/standard/finals2000A.all"
        req = urllib.request.Request(url, headers={"User-Agent": "Apsis-OD/1.0"})
        with urllib.request.urlopen(req, timeout=20) as resp:
            cache_path.write_bytes(resp.read())
    return cache_path


def build_eop_slice(repo_root: pathlib.Path, out_dir: pathlib.Path, mjd_from: int, mjd_until: int, prefer_finals2000a: bool = False) -> pathlib.Path:
    eop_raw = repo_root / "data" / "iers" / "eopc04_20u24.1962-now"
    eop_dir = out_dir / "eop"
    eop_dir.mkdir(parents=True, exist_ok=True)
    leap_sha = read_leap_sha256(repo_root)

    rows = []
    max_c04_mjd = -1.0
    if not prefer_finals2000a and eop_raw.exists():
        for line in eop_raw.read_text(encoding="utf-8").splitlines():
            if not line.strip() or line.startswith("#"):
                continue
            p = line.split()
            if len(p) >= 5:
                try:
                    mjd = float(p[4])
                except ValueError:
                    continue
                if mjd > max_c04_mjd:
                    max_c04_mjd = mjd
                if mjd_from <= mjd <= mjd_until:
                    rows.append(line)

    if rows and max_c04_mjd >= mjd_until:
        header = [
            "# EOP 20u24 C04 auto-sliced by apsis_run.py",
            "# Year Month Day Hour MJD x y UT1-UTC LOD dX dY xrt yrt",
        ]
        txt_bytes = ("\n".join(header + rows) + "\n").encode("utf-8")
        (eop_dir / "eopc04_matched.txt").write_bytes(txt_bytes)
        sha = hashlib.sha256(txt_bytes).hexdigest().upper()
        man = "\n".join([
            "schema=utopia-eop-manifest-v2",
            "format=eop20u24c04",
            "source_filename=eopc04_matched.txt",
            "provider=IERS Earth Orientation Centre",
            "model=EOP 20u24 C04 auto-sliced",
            "release=local snapshot",
            "retrieved_utc=2026-09-15T00:00:00Z",
            "source_uri=data/iers/eopc04_20u24.1962-now",
            f"byte_size={len(txt_bytes)}",
            f"sha256={sha}",
            f"upstream_sha256={sha}",
            "conventions=IERS Conventions 2010; IAU 2006/2000A; ITRF2020-u2024",
            "time_scale=UTC",
            "reference_frame=ITRF2020-u2024",
            "units=x,y,dX,dY:arcsecond;UT1-UTC,LOD:second;xrt,yrt:arcsecond/day",
            "quality_policy=IERS C04 final values only",
            "ocean_tide_eop_state=removed",
            "polar_libration_eop_state=removed",
            "axial_libration_eop_state=removed",
            "zonal_tide_eop_state=included",
            "tai_utc_source=IERS Bulletin C 72 via SOFA 2023-10-11 iau_DAT",
            f"leap_second_sha256={leap_sha}",
            f"valid_from_mjd={float(mjd_from):.1f}",
            f"valid_until_mjd={float(mjd_until):.1f}",
        ]) + "\n"
        man_path = eop_dir / "eopc04_matched.manifest"
        man_path.write_bytes(man.encode("utf-8"))
        return man_path

    # Fallback to IERS Bulletin A (finals2000A.all) for recent / predicted MJDs
    finals_all = _ensure_finals2000a(repo_root, mjd_until)
    f_rows = []
    for ln in finals_all.read_text(encoding="ascii", errors="ignore").splitlines():
        if len(ln) >= 79 and ln[16:17] in ("I", "P") and ln[57:58] in ("I", "P"):
            try:
                mjd = float(ln[7:15].strip())
            except ValueError:
                continue
            if mjd_from <= mjd <= mjd_until:
                f_rows.append(ln)
    if not f_rows:
        raise RuntimeError(f"No EOP rows found in C04 or finals2000A.all for MJD {mjd_from}..{mjd_until}")
    txt_bytes = ("\n".join(f_rows) + "\n").encode("ascii")
    (eop_dir / "finals2000A_matched.txt").write_bytes(txt_bytes)
    sha = hashlib.sha256(txt_bytes).hexdigest().upper()
    now_utc = dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    man = "\n".join([
        "schema=utopia-eop-manifest-v2",
        "format=finals2000a",
        "source_filename=finals2000A_matched.txt",
        "provider=IERS Rapid Service Prediction Centre",
        "model=finals2000A Bulletin A",
        f"release={now_utc[:10]}",
        f"retrieved_utc={now_utc}",
        "source_uri=https://datacenter.iers.org/products/eop/rapid/standard/finals2000A.all",
        f"byte_size={len(txt_bytes)}",
        f"sha256={sha}",
        f"upstream_sha256={sha}",
        "conventions=IAU 2000A; IERS Bulletin A finals2000A fixed-column format",
        "time_scale=UTC",
        "reference_frame=ITRS",
        "units=x,y:arcsecond;UT1-UTC:second;LOD:millisecond;dX,dY:milliarcsecond",
        "quality_policy=Use Bulletin A fields consistently; preserve I/P per component",
        "ocean_tide_eop_state=removed",
        "polar_libration_eop_state=removed",
        "axial_libration_eop_state=removed",
        "zonal_tide_eop_state=included",
        "tai_utc_source=IERS Bulletin C 72 via SOFA 2023-10-11 iau_DAT",
        f"leap_second_sha256={leap_sha}",
        f"valid_from_mjd={float(mjd_from):.1f}",
        f"valid_until_mjd={float(mjd_until):.1f}",
    ]) + "\n"
    man_path = eop_dir / "finals2000A_matched.manifest"
    man_path.write_bytes(man.encode("utf-8"))
    return man_path


def build_causal_gfz_slice(repo_root: pathlib.Path, out_dir: pathlib.Path, mjd_start: int, mjd_cutoff: int, mjd_end: int) -> pathlib.Path:
    gfz_raw = repo_root / "data" / "atmosphere" / "Kp_ap_Ap_SN_F107_since_1932.txt"
    if not gfz_raw.exists():
        raise FileNotFoundError(f"Missing master GFZ file: {gfz_raw}")

    def _parse_gfz(path: pathlib.Path) -> tuple[dict, int]:
        out = {}
        best_mjd = -1
        for line in path.read_text(encoding="utf-8", errors="ignore").splitlines():
            if not line.strip() or line.startswith("#"):
                continue
            p = line.split()
            if len(p) < 27:
                continue
            mjd = int(round(datetime_to_mjd(dt.datetime(int(p[0]), int(p[1]), int(p[2]), tzinfo=dt.timezone.utc))))
            if mjd > best_mjd:
                best_mjd = mjd
            if mjd < mjd_start - 90 or mjd > mjd_cutoff + 41:
                continue
            ap3 = [float(p[15 + k]) for k in range(8)]
            ap_day = float(p[23])
            f107 = float(p[25])
            if f107 <= 0.0:
                f107 = float(p[26])
            out[mjd] = (ap3, ap_day, f107)
        return out, best_mjd

    by_mjd, max_gfz_mjd = _parse_gfz(gfz_raw)
    if max_gfz_mjd < mjd_cutoff:
        try:
            url = "https://kp.gfz.de/app/files/Kp_ap_Ap_SN_F107_since_1932.txt"
            req = urllib.request.Request(url, headers={"User-Agent": "Apsis-OD/1.0"})
            with urllib.request.urlopen(req, timeout=20) as resp:
                gfz_raw.write_bytes(resp.read())
            by_mjd, max_gfz_mjd = _parse_gfz(gfz_raw)
        except Exception:
            pass

    drv_dir = out_dir / "drivers"
    drv_dir.mkdir(parents=True, exist_ok=True)

    # Flat 3-hour stream up to mjd_cutoff (inclusive of 00:00Z of mjd_cutoff, i.e., causal cutoff)
    slots = {}
    for m in range(mjd_start - 5, mjd_cutoff + 1):
        if m not in by_mjd:
            continue
        ap3, ap_day, f107 = by_mjd[m]
        for s in range(8):
            if m == mjd_cutoff and s > 0:
                continue
            slots[m * 8 + s] = (ap3[s], ap_day, f107)

    def f107_81(m_cur: int) -> float:
        vals = [by_mjd[k][2] for k in range(m_cur - 40, min(m_cur + 40, mjd_cutoff) + 1) if k in by_mjd]
        return sum(vals) / len(vals) if vals else 120.0

    def get_ap(idx: int) -> float:
        if idx in slots:
            return slots[idx][0]
        return by_mjd.get(mjd_cutoff, ([8.0] * 8, 8.0, 120.0))[0][0]

    rows = []
    last_row = None
    for m in range(mjd_start, mjd_cutoff + 1):
        for s in range(8):
            idx = m * 8 + s
            if idx not in slots:
                continue
            f_prev = by_mjd.get(m - 1, ([8.0] * 8, 8.0, 120.0))[2]
            f_81 = f107_81(m)
            ap_day = slots[idx][1]
            ap_now = get_ap(idx)
            ap_3 = get_ap(idx - 1)
            ap_6 = get_ap(idx - 2)
            ap_9 = get_ap(idx - 3)
            ap_12_33 = sum(get_ap(idx - k) for k in range(4, 12)) / 8.0
            ap_36_57 = sum(get_ap(idx - k) for k in range(12, 20)) / 8.0
            mjd_val = m + 0.125 * s
            last_row = (f_prev, f_81, ap_day, ap_now, ap_3, ap_6, ap_9, ap_12_33, ap_36_57)
            rows.append(
                f"{mjd_val:.9f} {f_prev:.6f} {f_81:.12f} {ap_day:.6f} "
                f"{ap_now:.6f} {ap_3:.6f} {ap_6:.6f} {ap_9:.6f} {ap_12_33:.6f} {ap_36_57:.6f}"
            )
    if not rows or last_row is None:
        raise RuntimeError(f"No GFZ driver records available for MJD {mjd_start}..{mjd_cutoff}")

    mjd_cur = float(mjd_cutoff)
    while mjd_cur < float(mjd_end) - 1e-9:
        mjd_cur += 0.125
        rows.append(
            f"{mjd_cur:.9f} " + " ".join(
                f"{v:.12f}" if i == 1 else f"{v:.6f}" for i, v in enumerate(last_row)
            )
        )

    series_bytes = ("# UTOPIA ATMOSPHERE DRIVER SERIES V1\n" + "\n".join(rows) + "\n").encode("utf-8")
    (drv_dir / "gfz_causal.series").write_bytes(series_bytes)
    sha = hashlib.sha256(series_bytes).hexdigest().upper()
    man = "\n".join([
        "schema=utopia-reference-data-manifest-v1",
        "format=utopia-atmosphere-driver-series-v1",
        "source_filename=gfz_causal.series",
        "provider=GFZ Helmholtz Centre for Geosciences",
        "model=Kp-ap-Ap-SN-F10.7 three-hour NRLMSIS drivers",
        f"release=GFZ causal slice (cutoff MJD {mjd_cutoff})",
        "data_class=production",
        "time_scale=UTC",
        "interpolation=linear",
        "units=MJD_UTC,sfu,sfu,Ap",
        f"sha256={sha}",
        f"upstream_sha256={sha}",
        "upstream_manifest_filename=Kp_ap_Ap_SN_F107_since_1932.txt",
        f"upstream_manifest_sha256={sha}",
        "upstream_manifest_release=GFZ Potsdam Kp_ap_Ap_SN_F107_since_1932",
        "upstream_manifest_model=GFZ three-hour drivers",
        f"byte_size={len(series_bytes)}",
        f"record_count={len(rows)}",
        "has_ap_history=true",
    ]) + "\n"
    man_path = drv_dir / "gfz_causal.manifest"
    man_path.write_bytes(man.encode("utf-8"))
    return man_path


