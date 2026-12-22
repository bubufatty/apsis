"""Frame transformations (TEME/ITRS -> GCRS) and TLE/SGP4 propagation using astropy & sgp4."""
from __future__ import annotations

import datetime as dt
import pathlib
import urllib.request

from astropy import units as u
from astropy.coordinates import CartesianDifferential, CartesianRepresentation, GCRS, ITRS, TEME
from astropy.time import Time
from sgp4.api import Satrec, jday

J2000_UTC = dt.datetime(2000, 1, 1, 12, 0, 0, tzinfo=dt.timezone.utc)


def datetime_to_mjd(t: dt.datetime) -> float:
    return 51544.5 + (t.astimezone(dt.timezone.utc) - J2000_UTC).total_seconds() / 86400.0


def fetch_celestrak_tle(norad_id: int, repo_root: pathlib.Path) -> tuple[str, str, str, str]:
    """Download latest TLE from CelesTrak by NORAD CATNR, with local cache fallback."""
    cache_dir = repo_root / "data" / "tle_cache"
    cache_dir.mkdir(parents=True, exist_ok=True)
    cache_file = cache_dir / f"norad_{int(norad_id)}.tle"
    url = f"https://celestrak.org/NORAD/elements/gp.php?CATNR={int(norad_id)}&FORMAT=TLE"
    try:
        req = urllib.request.Request(url, headers={"User-Agent": "Apsis-OD/1.0"})
        with urllib.request.urlopen(req, timeout=8) as resp:
            text = resp.read().decode("utf-8", errors="replace")
        lines = [ln.strip() for ln in text.splitlines() if ln.strip()]
        if len(lines) >= 2 and any(l.startswith("1 ") for l in lines) and any(l.startswith("2 ") for l in lines):
            l1 = next(l for l in lines if l.startswith("1 "))
            l2 = next(l for l in lines if l.startswith("2 "))
            name = lines[0] if not lines[0].startswith(("1 ", "2 ")) else f"NORAD {norad_id}"
            cache_file.write_text(f"{name}\n{l1}\n{l2}\n", encoding="utf-8")
            return name, l1, l2, f"celestrak:{norad_id}"
    except Exception:
        pass
    if cache_file.exists():
        lines = [ln.strip() for ln in cache_file.read_text(encoding="utf-8").splitlines() if ln.strip()]
        if len(lines) >= 3:
            return lines[0], lines[1], lines[2], f"cache:{cache_file.name}"
    raise RuntimeError(f"无法从 CelesTrak 获取 NORAD {norad_id} 的 TLE，且本地无缓存")


def teme_to_gcrs(r_teme_m: list[float], v_teme_ms: list[float], ep_dt: dt.datetime) -> tuple[list[float], list[float]]:
    """Transform TEME state [m, m/s] to GCRS using Astropy."""
    t = Time(ep_dt.astimezone(dt.timezone.utc), scale="utc")
    rep = CartesianRepresentation(
        x=r_teme_m[0] * u.m,
        y=r_teme_m[1] * u.m,
        z=r_teme_m[2] * u.m,
        differentials=CartesianDifferential(
            d_x=v_teme_ms[0] * (u.m / u.s),
            d_y=v_teme_ms[1] * (u.m / u.s),
            d_z=v_teme_ms[2] * (u.m / u.s),
        ),
    )
    gcrs = TEME(rep, obstime=t).transform_to(GCRS(obstime=t))
    return (
        [float(gcrs.cartesian.x.to_value(u.m)), float(gcrs.cartesian.y.to_value(u.m)), float(gcrs.cartesian.z.to_value(u.m))],
        [float(gcrs.velocity.d_x.to_value(u.m / u.s)), float(gcrs.velocity.d_y.to_value(u.m / u.s)), float(gcrs.velocity.d_z.to_value(u.m / u.s))],
    )


def itrf_to_gcrs(r_itrf_m: list[float], v_itrf_ms: list[float], ep_gps: dt.datetime) -> list[float]:
    """Transform ITRS/ITRF state [m, m/s] at a GPS epoch to GCRS 6-vector using Astropy."""
    # TAI = GPS + 19.0 s (exact fixed offset)
    ep_tai = ep_gps.replace(tzinfo=None) + dt.timedelta(seconds=19.0)
    t = Time(ep_tai, scale="tai")
    rep = CartesianRepresentation(
        x=r_itrf_m[0] * u.m,
        y=r_itrf_m[1] * u.m,
        z=r_itrf_m[2] * u.m,
        differentials=CartesianDifferential(
            d_x=v_itrf_ms[0] * (u.m / u.s),
            d_y=v_itrf_ms[1] * (u.m / u.s),
            d_z=v_itrf_ms[2] * (u.m / u.s),
        ),
    )
    gcrs = ITRS(rep, obstime=t).transform_to(GCRS(obstime=t))
    return [
        float(gcrs.cartesian.x.to_value(u.m)),
        float(gcrs.cartesian.y.to_value(u.m)),
        float(gcrs.cartesian.z.to_value(u.m)),
        float(gcrs.velocity.d_x.to_value(u.m / u.s)),
        float(gcrs.velocity.d_y.to_value(u.m / u.s)),
        float(gcrs.velocity.d_z.to_value(u.m / u.s)),
    ]


def tle_to_gcrs_state(line1: str, line2: str, target_utc: str = "") -> dict:
    """Propagate TLE using the sgp4 library and transform TEME -> GCRS via Astropy."""
    l1, l2 = line1.strip(), line2.strip()
    if not (l1.startswith("1 ") and l2.startswith("2 ")):
        raise ValueError("TLE 必须包含以 '1 ' 和 '2 ' 开头的两行")
    yy = int(l1[18:20])
    doy = float(l1[20:32])
    yr = 2000 + yy if yy < 57 else 1900 + yy
    tle_ep = dt.datetime(yr, 1, 1, tzinfo=dt.timezone.utc) + dt.timedelta(days=doy - 1.0)

    if target_utc:
        ep_dt = dt.datetime.fromisoformat(target_utc.strip().replace("Z", "+00:00"))
        if ep_dt.tzinfo is None:
            ep_dt = ep_dt.replace(tzinfo=dt.timezone.utc)
    else:
        ep_dt = tle_ep
        target_utc = ep_dt.strftime("%Y-%m-%dT%H:%M:%S.000Z")

    sat = Satrec.twoline2rv(l1, l2)
    sec = ep_dt.second + ep_dt.microsecond * 1e-6
    jd, fr = jday(ep_dt.year, ep_dt.month, ep_dt.day, ep_dt.hour, ep_dt.minute, sec)
    err, r_km, v_kms = sat.sgp4(jd, fr)
    if err != 0:
        raise RuntimeError(f"SGP4 propagation failed with error code {err}")

    r_g, v_g = teme_to_gcrs([x * 1000.0 for x in r_km], [x * 1000.0 for x in v_kms], ep_dt)
    tle_age_days = (ep_dt - tle_ep).total_seconds() / 86400.0
    warnings: list[str] = []
    if abs(tle_age_days) > 7.0:
        warnings.append(f"TLE epoch differs from target epoch by {tle_age_days:+.1f} days")
    return {
        "epoch_utc": target_utc,
        "tle_epoch_utc": tle_ep.strftime("%Y-%m-%dT%H:%M:%S.000Z"),
        "tle_age_days": round(tle_age_days, 3),
        "state": [round(x, 4) for x in (r_g + v_g)],
        "line1": l1,
        "line2": l2,
        "propagator": "sgp4+astropy",
        "warning": "; ".join(warnings),
    }
