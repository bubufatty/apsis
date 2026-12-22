"""Six-state warm start from public catalog two-line elements (source kind: public-catalog-tle).

Among element sets whose release time is not later than the first observation, selects the one
with the latest release time (tie-break: latest epoch). Propagates with SGP4 at the element epoch,
transforms TEME -> PEF (GMST82) -> ITRS (polar motion) -> GCRS (IAU 2006/2000A CIO), and emits
a common-warm-start-v1 Fortran namelist.

Exit codes:
  0: warm-start file written
  3: no admissible element set before first observation
  4: SGP4 propagation error
"""
import argparse
import csv
import datetime as dt
import hashlib
import json
import math
from pathlib import Path
import sys

import erfa
import numpy as np
from sgp4.api import Satrec, WGS72

TT_TAI = 32.184
OMEGA = 7.292115146706979e-5
ARCSEC_TO_RAD = math.pi / 180.0 / 3600.0


def parse_time(text):
    t = dt.datetime.fromisoformat(text.strip().replace("Z", "").replace(" ", "T"))
    return t.replace(tzinfo=None)


def tle_epoch(line1):
    yy = int(line1[18:20])
    doy = float(line1[20:32])
    return dt.datetime(2000 + yy if yy < 57 else 1900 + yy, 1, 1) + dt.timedelta(days=doy - 1.0)


def load_sets(path, norad):
    p = Path(path)
    text = p.read_text(errors="replace")
    sets = []
    if text.lstrip().startswith("["):
        for r in json.loads(text):
            if int(r["NORAD_CAT_ID"]) == norad:
                sets.append(dict(l1=r["TLE_LINE1"], l2=r["TLE_LINE2"], release=parse_time(r["CREATION_DATE"]), release_source="CREATION_DATE"))
    elif not text.startswith("CCSDS") and "TLE_LINE1" in (text.splitlines()[:1] or [""])[0]:
        for r in csv.DictReader(text.splitlines()):
            if int(r["NORAD_CAT_ID"]) == norad:
                sets.append(dict(l1=r["TLE_LINE1"], l2=r["TLE_LINE2"], release=parse_time(r["CREATION_DATE"]), release_source="CREATION_DATE"))
    else:
        lines = [l.rstrip() for l in text.splitlines() if l.strip()]
        for i in range(len(lines) - 1):
            if lines[i].startswith("1 ") and lines[i + 1].startswith("2 ") and int(lines[i][2:7]) == norad:
                sets.append(dict(l1=lines[i], l2=lines[i + 1], release=None, release_source="element epoch (release time unverified)"))
    for s in sets:
        s["epoch"] = tle_epoch(s["l1"])
        if s["release"] is None:
            s["release"] = s["epoch"]
    return sets


def first_crd_epoch(path):
    """Earliest range-record epoch (CRD record 10 or 11); day rollover follows the H4 session start."""
    start = None
    best = None
    for line in Path(path).read_text(errors="replace").splitlines():
        tag = line[:2].strip().lower()
        if tag == "h4":
            f = line.split()
            start = dt.datetime(*map(int, f[2:8]))
        if tag in ("10", "11") and start:
            sec = float(line.split()[1])
            day = dt.datetime(start.year, start.month, start.day)
            if sec < (start - day).total_seconds() - 1.0:
                day += dt.timedelta(days=1)
            e = day + dt.timedelta(seconds=sec)
            best = e if best is None or e < best else best
    if best is None:
        raise ValueError(f"no CRD range records with an H4 session start in {path}")
    return best


def eop_reader(path):
    rows = []
    with Path(path).open(encoding="ascii", errors="replace") as stream:
        for line in stream:
            f = line.split()
            if f and not f[0].startswith("#"):
                rows.append([float(f[4]), *map(float, f[5:10])])
    arr = np.array(rows)
    return lambda mjd: [float(np.interp(mjd, arr[:, 0], arr[:, k])) for k in range(1, 6)]


def teme_to_gcrs(utc, r_teme, v_teme, eop):
    frac = (utc.hour * 3600 + utc.minute * 60 + utc.second + utc.microsecond * 1e-6) / 86400.0
    dat = erfa.dat(utc.year, utc.month, utc.day, frac)
    mjd_utc = (utc - dt.datetime(1858, 11, 17)).total_seconds() / 86400.0
    xp, yp, dut1, dx, dy = eop(mjd_utc)
    jd1 = 2400000.5
    tt2 = mjd_utc + (dat + TT_TAI) / 86400.0
    ut2 = mjd_utc + dut1 / 86400.0
    g = erfa.gmst82(jd1, ut2)
    c, s = math.cos(g), math.sin(g)
    rz = np.array([[c, s, 0.0], [-s, c, 0.0], [0.0, 0.0, 1.0]])
    r_pef = rz @ r_teme
    w = np.array([0.0, 0.0, OMEGA])
    v_pef = rz @ v_teme - np.cross(w, r_pef)
    rpom = erfa.pom00(xp * ARCSEC_TO_RAD, yp * ARCSEC_TO_RAD, erfa.sp00(jd1, tt2))
    r_itrs = rpom @ r_pef
    v_itrs = rpom @ v_pef
    x, y = erfa.xy06(jd1, tt2)
    x += dx * ARCSEC_TO_RAD
    y += dy * ARCSEC_TO_RAD
    rc2t = erfa.c2tcio(erfa.c2ixys(x, y, erfa.s06(jd1, tt2, x, y)), erfa.era00(jd1, ut2), rpom)
    r_g = rc2t.T @ r_itrs
    v_g = rc2t.T @ (v_itrs + np.cross(w, r_itrs))
    tt = (jd1 + mjd_utc) + (dat + TT_TAI) / 86400.0
    return r_g, v_g, tt


def tt_parts(jd):
    whole = math.floor(jd)
    return whole, jd - whole


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tle", required=True)
    parser.add_argument("--norad", type=int, required=True)
    parser.add_argument("--target-id", required=True)
    grp = parser.add_mutually_exclusive_group(required=True)
    grp.add_argument("--first-observation-utc")
    grp.add_argument("--observations", help="CRD file; the first range record sets the cutoff")
    parser.add_argument("--eop", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    first = first_crd_epoch(args.observations) if args.observations else parse_time(args.first_observation_utc)
    sets = load_sets(args.tle, args.norad)
    ok = [s for s in sets if s["release"] <= first and s["epoch"] <= first]
    tle_path = Path(args.tle).resolve()
    rec = dict(
        tool="prepare_tle_warm_start.py",
        rule="latest release not later than first observation",
        tle_file=str(tle_path),
        tle_sha256=hashlib.sha256(tle_path.read_bytes()).hexdigest().upper(),
        sets_for_target=len(sets),
        admissible=len(ok),
        first_observation_utc=first.isoformat(timespec="microseconds"),
    )
    if not ok:
        rec["status"] = "no admissible element set; fall back to observation-only initialization"
        print(json.dumps(rec))
        return 3

    s = max(ok, key=lambda q: (q["release"], q["epoch"]))
    sat = Satrec.twoline2rv(s["l1"], s["l2"], WGS72)
    err, r, v = sat.sgp4(sat.jdsatepoch, sat.jdsatepochF)
    if err:
        rec["status"] = f"SGP4 error {err}"
        print(json.dumps(rec))
        return 4

    eop = eop_reader(args.eop)
    r_g, v_g, tt = teme_to_gcrs(s["epoch"], np.array(r) * 1e3, np.array(v) * 1e3, eop)
    cutoff = max(s["release"], s["epoch"])
    _, _, tt_cut = teme_to_gcrs(cutoff, np.array(r) * 1e3, np.array(v) * 1e3, eop)
    e1, e2 = tt_parts(tt)
    c1, c2 = tt_parts(tt_cut)
    nml = (
        "&WARM_START\n"
        f" VERSION='common-warm-start-v1',\n"
        f" TARGET_ID='{args.target_id}',\n"
        " FRAME='GCRS',\n"
        " TIME_SCALE='TT',\n"
        " POSITION_UNIT='m',\n"
        " VELOCITY_UNIT='m/s',\n"
        f" EPOCH_TT={e1:.1f}, {e2:.17f},\n"
        f" STATE_SI={', '.join(f'{x:.17e}' for x in [*r_g, *v_g])},\n"
        " SOURCE_KIND='public-catalog-tle',\n"
        f" SOURCE_PATH='{str(tle_path).replace(chr(92), '/')}',\n"
        f" SOURCE_SHA256='{rec['tle_sha256']}',\n"
        f" SOURCE_VERSION='SGP4 WGS72 sgp4-python TEME->GCRS; elements epoch {s['epoch'].isoformat()}; release {s['release'].isoformat()} ({s['release_source']})',\n"
        f" SOURCE_CUTOFF_TT={c1:.1f}, {c2:.17f},\n"
        " AVAILABILITY='historical-replay-unverified',\n"
        " /\n"
    )
    out_path = Path(args.output)
    out_path.write_text(nml, encoding="ascii")
    rec.update(
        status="ok",
        element_epoch_utc=s["epoch"].isoformat(),
        release_utc=s["release"].isoformat(),
        release_source=s["release_source"],
        lead_before_first_observation_hours=(first - s["epoch"]).total_seconds() / 3600.0,
        line1=s["l1"],
        line2=s["l2"],
        output=str(out_path.resolve()),
    )
    print(json.dumps(rec))
    return 0


if __name__ == "__main__":
    sys.exit(main())
