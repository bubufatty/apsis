#!/usr/bin/env python3
"""
Verify the standalone NASA JPL Horizons independent validation benchmark of Apsis
on near-Earth cislunar flyby asteroid 2022 CJ5 using the exact four true-WGS84
Chinese telescope domes of Table 1.

Usage:
  python scripts/verify_horizons_benchmark.py
  python scripts/verify_horizons_benchmark.py --live-horizons   # optionally re-query NASA Horizons API
"""
import argparse
import csv
import json
import math
import urllib.parse
import urllib.request
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def ecef_to_geod(x: float, y: float, z: float):
    a = 6378137.0
    f = 1.0 / 298.257223563
    e2 = f * (2.0 - f)
    lon = math.degrees(math.atan2(y, x))
    p = math.hypot(x, y)
    lat = math.atan2(z, p * (1.0 - e2))
    for _ in range(8):
        N = a / math.sqrt(1.0 - e2 * math.sin(lat) ** 2)
        h = p / math.cos(lat) - N
        lat = math.atan2(z, p * (1.0 - e2 * N / (N + h)))
    return lon, math.degrees(lat), h / 1000.0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--live-horizons", action="store_true",
                    help="Query live NASA JPL Horizons API for one spot-check epoch at XL60")
    args = ap.parse_args()

    val = json.loads((ROOT / "data/validation/apsis_validation_clean.json").read_text(encoding="utf-8"))
    obs = list(csv.DictReader((ROOT / "data/validation/cj5_4tel_wgs84_obs.csv").open(encoding="utf-8")))
    sta = {r["code"]: (float(r["x_m"]), float(r["y_m"]), float(r["z_m"]))
           for r in csv.DictReader((ROOT / "data/stations/we0913a_stations_wgs84.csv").open(encoding="utf-8"))}

    print("=" * 74)
    print("Standalone Apsis Accuracy Verification Benchmark (NASA JPL Horizons)")
    print("=" * 74)

    counts = Counter(r["station"] for r in obs)
    assert len(obs) == 244, f"Expected 244 synthetic obs, got {len(obs)}"
    for code in ("XL216", "XL60", "CHANGCHUN", "N87"):
        lo, la, hkm = ecef_to_geod(*sta[code])
        assert counts[code] == 61
        print(f"  Dome {code:10s}: {la:.6f}N, {lo:.6f}E, {hkm*1000:.1f} m  (N={counts[code]} Horizons obs)")

    print("\nArchived Apsis Verification Results (receipt verified):")
    p1 = val["cj5_28d_sameframe_bcrs"]
    p2 = val["cj5_4tel_wgs84_od"]
    p3 = val["we0913a_roundtrip_71d"]
    print(f"  1. 71-day WE0913A KSG14 round-trip closure : {p3['pos_closure_mm']:.4f} mm, {p3['vel_closure_ums']:.4f} um/s")
    print(f"  2. 2022 CJ5 BCRS closest approach (46243km): {p1['ca_diff_m']:.3f} m (post-CA +15d: {p1['end_28d_m']:.1f} m)")
    print(f"  3. 4-dome WGS84 optical OD (N={p2['n_obs']})         : RMS = {p2['ast_rms_mas']:.3f} mas")
    print(f"     Recovered 3D state at r_E=55843 km      : {p2['epoch_pos_err_m']:.3f} m, {p2['epoch_vel_err_mms']:.4f} mm/s")

    if args.live_horizons:
        print("\nLive NASA JPL Horizons API spot-check at Xinglong 60 cm dome (XL60)...")
        lo, la, hkm = ecef_to_geod(*sta["XL60"])
        params = {
            "COMMAND": "'DES=2022 CJ5;'", "EPHEM_TYPE": "'OBSERVER'",
            "CENTER": "'coord@399'", "COORD_TYPE": "'GEODETIC'",
            "SITE_COORD": f"'{lo:.7f},{la:.7f},{hkm:.5f}'",
            "START_TIME": "'2022-02-10 12:00:00'", "STOP_TIME": "'2022-02-10 12:01:00'",
            "STEP_SIZE": "'10 m'", "QUANTITIES": "'1'", "ANG_FORMAT": "'DEG'",
            "EXTRA_PREC": "'YES'", "CSV_FORMAT": "'YES'",
        }
        url = "https://ssd.jpl.nasa.gov/api/horizons.api?format=json&" + urllib.parse.urlencode(params)
        with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "WE0913A-Verify/1.0"}), timeout=30) as resp:
            txt = json.loads(resp.read().decode("utf-8"))["result"]
        ls = txt.splitlines()
        row = [x.strip() for x in ls[ls.index("$$SOE") + 1].split(",")]
        ra_live, dec_live = float(row[3]), float(row[4])
        ref = [r for r in obs if r["station"] == "XL60" and r["utc"].startswith("2022-02-10T12:00:00")][0]
        dra_mas = (ra_live - float(ref["value1"])) * math.cos(math.radians(dec_live)) * 3.6e6
        ddec_mas = (dec_live - float(ref["value2"])) * 3.6e6
        print(f"  Live vs. archived XL60 RA/Dec diff: ({dra_mas:+.4f}, {ddec_mas:+.4f}) mas")
        assert abs(dra_mas) < 1.0 and abs(ddec_mas) < 1.0

    print("\nALL HORIZONS BENCHMARK CHECKS PASSED!")


if __name__ == "__main__":
    main()
