"""Freeze date-filtered historical inputs and generate common persistence replay inputs.

No reference orbit is accepted. Publication dates of historical reprocessed
products are NOT certified. Full daily products require a conservative one-day
latency. Future rows are discarded before computing any environmental statistic.
"""
import argparse
import datetime as dt
import hashlib
import json
import os
from pathlib import Path
import re
import shutil

from astropy.time import Time
from astropy.utils import iers
import numpy as np

GAP_RULE = "past-gap-fill-v1"
MAX_GAP_DAYS = 10


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest().upper()


def resolve_data_root(explicit):
    if explicit:
        return Path(explicit).resolve()
    env = os.environ.get("APSIS_DATA_ROOT")
    if env:
        return Path(env).resolve()
    repo_root = Path(__file__).resolve().parents[1]
    for candidate in (repo_root, repo_root.parent / "utopia" / "nextgen"):
        if (candidate / "data" / "radiation" / "tsi" / "tcte_tsi_L3_c24h_v05.txt").exists():
            return candidate.resolve()
    return repo_root


def fill_daily(valid, days, last, label):
    """valid: {date: (x, array)} with x the interpolation abscissa; returns rows for `days` and a fill log."""
    known = sorted(d for d in valid if d <= last)
    out, log = {}, []
    for day in days:
        if day in valid:
            out[day] = valid[day]
            continue
        prev = max((d for d in known if d < day), default=None)
        nxt = min((d for d in known if d > day), default=None)
        if prev is None or (day - prev).days > MAX_GAP_DAYS:
            raise ValueError(f"{label}: past gap at {day} exceeds {GAP_RULE} limit")
        if nxt is not None and (nxt - prev).days - 1 <= MAX_GAP_DAYS:
            (x0, v0), (x1, v1) = valid[prev], valid[nxt]
            w = (day - prev).days / (nxt - prev).days
            x = x0 + w * (x1 - x0)
            out[day] = (x, (1.0 - w) * v0 + w * v1)
            log.append(dict(day=str(day), method="linear", left=str(prev), right=str(nxt)))
        elif nxt is None:
            x0, v0 = valid[prev]
            out[day] = (x0 + (day - prev).days, v0.copy())
            log.append(dict(day=str(day), method="persist-last-valid", left=str(prev)))
        else:
            raise ValueError(f"{label}: past gap {prev}..{nxt} exceeds {GAP_RULE} limit")
    return out, log


def gfz_past(text, last, first):
    names = [*(f"ap{k}" for k in range(1, 9)), "Ap", "F10.7obs"]
    valid = [{} for _ in names]
    for line in text.splitlines():
        if not line or line.startswith("#"):
            continue
        f = line.split()
        day = dt.date(*map(int, f[:3]))
        if day > last or day < first - dt.timedelta(days=MAX_GAP_DAYS + 1):
            continue
        if len(f) != 28:
            raise ValueError("GFZ columns")
        vals = [*map(float, f[15:24]), float(f[25])]
        for j, v in enumerate(vals):
            if np.isfinite(v) and v >= 0.0:
                valid[j][day] = (0.0, np.array([v]))
    days = [first + dt.timedelta(days=k) for k in range((last - first).days + 1)]
    rows = {d: [0.0] * len(names) for d in days}
    log = []
    for j, name in enumerate(names):
        filled, lj = fill_daily(valid[j], days, last, f"GFZ {name}")
        for d, (_, v) in filled.items():
            rows[d][j] = float(v[0])
        log += [dict(column=name, **e) for e in lj]
    return rows, log


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cutoff", required=True)
    p.add_argument("--start", required=True)
    p.add_argument("--catalog", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--data-root", type=Path, help="Optional root containing data/ and phase1-derived/ manifests")
    p.add_argument("--gfz-source", type=Path, required=True)
    p.add_argument("--tsi-source", type=Path)
    p.add_argument("--eop-source", type=Path)
    a = p.parse_args()

    iers.conf.auto_download = False
    data_root = resolve_data_root(a.data_root)
    work_root = data_root / "phase1-derived" if (data_root / "phase1-derived").exists() else data_root

    cutoff = dt.datetime.fromisoformat(a.cutoff).replace(tzinfo=dt.timezone.utc)
    start = dt.datetime.fromisoformat(a.start).replace(tzinfo=dt.timezone.utc)
    last = cutoff.date() - dt.timedelta(days=1)
    end = cutoff + dt.timedelta(days=8)
    out = a.output.resolve()
    out.mkdir(parents=True, exist_ok=False)

    gfz = a.gfz_source.resolve()
    rows, gfz_fill = gfz_past(gfz.read_text(encoding="ascii", errors="replace"), last, start.date() - dt.timedelta(days=42))
    lastvals = rows[last]

    def flux(day):
        return rows[day][-1] if day <= last else lastvals[-1]

    def ap(epoch):
        return rows[epoch.date()][epoch.hour // 3] if epoch.date() <= last else lastvals[7]

    epoch = start - dt.timedelta(days=2)
    lines = ["# APSIS ATMOSPHERE DRIVER SERIES V1"]
    while epoch <= end:
        day = epoch.date()
        average = sum(flux(day + dt.timedelta(days=k)) for k in range(-40, 41)) / 81.0
        hist = [ap(epoch - dt.timedelta(hours=3 * k)) for k in range(4)]
        hist += [sum(ap(epoch - dt.timedelta(hours=3 * k)) for k in range(lo, hi)) / 8.0 for lo, hi in ((4, 12), (12, 20))]
        daily = rows[day][8] if day <= last else lastvals[7]
        vals = [Time(epoch).mjd, flux(day - dt.timedelta(days=1)), average, daily, *hist]
        lines.append(" ".join(f"{v:.12f}" for v in vals))
        epoch += dt.timedelta(hours=3)

    series = out / "predicted.series"
    series.write_text("\n".join(lines) + "\n", encoding="ascii")

    original = (a.catalog / "auxiliary.nml").read_text(encoding="ascii", errors="replace")
    paths = dict(re.findall(r"(\w+)\s*=\s*'([^']*)'", original))

    def resolved(key):
        cand = Path(paths[key])
        if cand.is_absolute():
            return cand.resolve()
        if (work_root / cand).exists():
            return (work_root / cand).resolve()
        return (data_root / cand).resolve()

    manifest = resolved("driver_manifest").read_text(encoding="ascii", errors="replace")
    replacements = {
        "source_filename": series.name,
        "provider": "past-only-persistence-v1 historical replay",
        "model": "measured past plus predicted future; NOT future measurements",
        "release": "historical availability unverified",
        "sha256": sha(series),
        "byte_size": str(series.stat().st_size),
        "record_count": str(len(lines) - 1),
    }
    for k, v in replacements.items():
        manifest = re.sub(rf"^{k}=.*$", f"{k}={v}", manifest, flags=re.M)
    (out / "predicted.manifest").write_text(manifest, encoding="ascii")

    tsi = (a.tsi_source or (data_root / "data/radiation/tsi/tcte_tsi_L3_c24h_v05.txt")).resolve()
    end_jd = Time(dt.datetime.combine(last + dt.timedelta(days=1), dt.time(), tzinfo=dt.timezone.utc)).jd
    first_day = (start - dt.timedelta(days=3)).date()
    tvalid = {}
    for line in tsi.read_text(encoding="ascii", errors="replace").splitlines():
        if not line.strip() or line.startswith(";"):
            continue
        c = line.split()
        jd = float(c[2])
        if jd >= end_jd:
            continue
        day = Time(jd, format="jd").datetime.date()
        if day < first_day - dt.timedelta(days=MAX_GAP_DAYS + 1):
            continue
        if int(c[14]) != 0 or float(c[4]) <= 0.0:
            continue
        tvalid[day] = (jd, np.array([float(c[4]), float(c[8])]))

    tdays = [first_day + dt.timedelta(days=k) for k in range((last - first_day).days + 1)]
    tfilled, tsi_fill = fill_daily(tvalid, tdays, last, "TSI")
    ts = [(tfilled[d][0], float(tfilled[d][1][0]), float(tfilled[d][1][1])) for d in tdays]
    if not ts or Time(ts[-1][0], format="jd").datetime.date() != last:
        raise ValueError("last daily TSI missing")
    tsi_last = ts[-1]
    jd = ts[-1][0] + 1.0
    while jd <= Time(end).jd + 1.0:
        ts.append((jd, tsi_last[1], tsi_last[2]))
        jd += 1.0

    payload = ["# APSIS-TSI-1 TT-JD-PARTS W/m2-at-1AU sigma-W/m2"]
    for jd_val, v, s in ts:
        tt = Time(jd_val, format="jd", scale="utc").tt
        payload.append(f"{int(tt.jd1)} {tt.jd2:.17e} {v:.8f} {s:.8f}")
    tsfile = out / "predicted_tsi.series"
    tsfile.write_text("\n".join(payload) + "\n", encoding="ascii")

    em = resolved("eop_manifest")
    emt = em.read_text(encoding="ascii", errors="replace")
    ep = em.parent / re.search(r"^source_filename=(.*)$", emt, re.M)[1]
    ep = (a.eop_source or ep).resolve()

    header, erows = [], []
    for line in ep.read_text(encoding="ascii", errors="replace").splitlines():
        if line.startswith("#"):
            header.append(line)
            continue
        c = line.split()
        if not c:
            continue
        day = dt.date(*map(int, c[:3]))
        if day <= last:
            erows.append((day, np.array(list(map(float, c[4:])))))
    if len(erows) < 2 or erows[-1][0] != last:
        raise ValueError("EOP retained endpoint missing")

    base = erows[-1][1].copy()
    prev = erows[-2][1]
    slope = (base - prev) / (erows[-1][0] - erows[-2][0]).days
    day = last + dt.timedelta(days=1)
    while day <= end.date() + dt.timedelta(days=1):
        v = base.copy()
        lead = (day - last).days
        v[:9] = base[:9] + slope[:9] * lead
        v[6] = slope[1]
        v[7] = slope[2]
        v[8] = -slope[3]
        erows.append((day, v))
        day += dt.timedelta(days=1)

    efile = out / "predicted.eop"
    efile.write_text(
        "\n".join(header + [f"{d.year} {d.month} {d.day} 0 " + " ".join(f"{x:.10f}" for x in v) for d, v in erows]) + "\n",
        encoding="ascii",
    )
    for k, v in {
        "source_filename": efile.name,
        "sha256": sha(efile),
        "byte_size": str(efile.stat().st_size),
        "valid_until_mjd": str(erows[-1][1][0]),
        "quality_policy": "model-generated forecast; all records conservatively predicted",
        "model": "past-only-persistence-v1 EOP linear extrapolation",
    }.items():
        emt = re.sub(rf"^{k}=.*$", f"{k}={v}", emt, flags=re.M)
    (out / "predicted.eop.manifest").write_text(emt, encoding="ascii")

    cat = out / "catalog"
    shutil.copytree(a.catalog, cat)
    updates = {
        "driver_manifest": out / "predicted.manifest",
        "driver_series": series,
        "solar_irradiance_series": tsfile,
        "solar_irradiance_sha256": sha(tsfile),
        "eop_manifest": out / "predicted.eop.manifest",
    }
    for k, v in updates.items():
        original = re.sub(rf"\b{k}\s*=\s*'[^']*'", f"{k}='{str(v).replace(chr(92), '/')}'", original)
    (cat / "auxiliary.nml").write_text(original, encoding="ascii")

    cutoff_jd = Time(cutoff).jd
    max_obs_jd = Time(dt.datetime.combine(last + dt.timedelta(days=1), dt.time(), tzinfo=dt.timezone.utc)).jd
    (out / "forecast.nml").write_text(
        "&forecast_environment\n"
        " forecast_policy_version='past-only-persistence-v1'\n"
        f" forecast_cutoff_utc_jd={cutoff_jd:.12f}\n"
        f" maximum_environment_observation_utc_jd={max_obs_jd:.12f}\n"
        " historical_availability_verified=.false.\n/\n",
        encoding="ascii",
    )

    meta = dict(
        policy="past-only-persistence-v1",
        cutoff_utc=cutoff.isoformat(),
        last_complete_daily_source=str(last),
        historical_availability_verified=False,
        forecast_days=7,
        empirical_extension="unchanged coefficients, original phase epoch",
        atmosphere="F10.7 last daily persistence; centered81 uses predicted future; Ap last completed 3h value persistence with rolling history",
        irradiance="last complete daily TSI persistence at 1AU; input JD interpreted UTC",
        eop="linear from last two retained daily samples; no future measured EOP",
        uncertainty="persistence uncertainty is not represented by copied measurement sigma",
        past_gap_rule=dict(
            version=GAP_RULE,
            max_gap_days=MAX_GAP_DAYS,
            rule="interior gaps linear between nearest valid past days; gaps reaching the last retained day persist the last valid day; filled TSI sigma = linear/persisted neighbour sigma",
            tsi_filled=tsi_fill,
            gfz_filled=gfz_fill,
        ),
        sources={str(x): sha(x) for x in [gfz, tsi, ep, em]},
        outputs={str(x): sha(x) for x in [series, out / "predicted.manifest", tsfile, efile, out / "predicted.eop.manifest"]},
        limitations=[
            "reprocessed past products are retrospective development products; not certified operational replay",
            "no maneuvers or future attitude knowledge; nadir-velocity law retained",
        ],
    )
    (out / "provenance.json").write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(meta, indent=2))


if __name__ == "__main__":
    main()
