"""Evaluate Apsis .orbit.csv and .forecast.csv against a GCRS TT reference CSV."""
import csv
import datetime as dt
import math
import sys

J2000_UTC = dt.datetime(2000, 1, 1, 12, 0, 0, tzinfo=dt.timezone.utc)
TT_MINUS_UTC_POST_2017_S = 69.184


def load_poe(path):
    poe = {}
    with open(path, "r", encoding="utf-8") as f:
        for row in csv.reader(f):
            if not row or row[0].startswith("#") or row[0].startswith("epoch_"):
                continue
            jd = float(row[0]) + float(row[1])
            key = round((jd - 2460000.0) * 86400.0)
            poe[key] = [float(x) for x in row[2:8]]
    return poe


def utc_iso_to_key(s):
    t = dt.datetime.fromisoformat(s.strip().replace("Z", "+00:00"))
    jd = 2451545.0 + (t - J2000_UTC).total_seconds() / 86400.0 + TT_MINUS_UTC_POST_2017_S / 86400.0
    return round((jd - 2460000.0) * 86400.0)


def rtn_errors(r_ref, v_ref, r_est):
    rn = math.sqrt(sum(x * x for x in r_ref))
    r_hat = [x / rn for x in r_ref]
    hx = r_ref[1] * v_ref[2] - r_ref[2] * v_ref[1]
    hy = r_ref[2] * v_ref[0] - r_ref[0] * v_ref[2]
    hz = r_ref[0] * v_ref[1] - r_ref[1] * v_ref[0]
    hn = math.sqrt(hx * hx + hy * hy + hz * hz)
    n_hat = [hx / hn, hy / hn, hz / hn]
    t_hat = [
        n_hat[1] * r_hat[2] - n_hat[2] * r_hat[1],
        n_hat[2] * r_hat[0] - n_hat[0] * r_hat[2],
        n_hat[0] * r_hat[1] - n_hat[1] * r_hat[0],
    ]
    dr = [r_est[i] - r_ref[i] for i in range(3)]
    return (
        sum(dr[i] * r_hat[i] for i in range(3)),
        sum(dr[i] * t_hat[i] for i in range(3)),
        sum(dr[i] * n_hat[i] for i in range(3)),
    )


def eval_file(poe_map, path, is_forecast=False):
    buckets = {}
    with open(path, "r", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        for row in reader:
            key = utc_iso_to_key(row["utc"])
            if key not in poe_map:
                continue
            r_est = [float(row["x_gcrs_m"]), float(row["y_gcrs_m"]), float(row["z_gcrs_m"])]
            ref = poe_map[key]
            er, et, en = rtn_errors(ref[:3], ref[3:6], r_est)
            e3 = math.sqrt(er * er + et * et + en * en)
            day = int(float(row["lead_s"]) // 86400.0) + 1 if is_forecast else 0
            buckets.setdefault(day, []).append((e3, er, et, en))

    if not buckets:
        print(f"No matched epochs in {path}")
        return

    for day in sorted(buckets):
        items = buckets[day]
        rms3 = math.sqrt(sum(x[0] ** 2 for x in items) / len(items))
        rrtn = [math.sqrt(sum(x[k] ** 2 for x in items) / len(items)) for k in (1, 2, 3)]
        tag = f"Day +{day}" if day > 0 else "Fit Arc"
        print(f"  {tag:8s} (N={len(items):4d}): 3D_RMS={rms3:8.4f} m | RTN=({rrtn[0]:.4f}, {rrtn[1]:.4f}, {rrtn[2]:.4f}) m")


def main():
    if len(sys.argv) < 3:
        print("Usage: python eval_orbit_vs_poe.py <poe_gcrs_tt.csv> <fit.orbit.csv> [fit.forecast.csv ...]")
        raise SystemExit(2)
    poe_map = load_poe(sys.argv[1])
    for arg in sys.argv[2:]:
        print(f"=== {arg} ===")
        eval_file(poe_map, arg, is_forecast=arg.endswith(".forecast.csv"))


if __name__ == "__main__":
    main()
