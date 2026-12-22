#!/usr/bin/env python3
"""Download large external scientific data files directly from official providers.

None of these third-party binaries are redistributed inside the Apsis repository.
Each file is verified against its SHA-256 checksum recorded in extern/*/*.manifest.
"""
from __future__ import annotations

import argparse
import hashlib
import shutil
import sys
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

EXTERNAL_ASSETS = [
    {
        "rel_path": "extern/de430/de430.bsp",
        "url": "https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets/de430.bsp",
        "sha256": "6e1b277c5f07135a84950604b83e56b736be696a7f3560bcddb1d4aeb944fca1",
        "size_mb": 114.2,
        "provider": "NASA JPL NAIF (DE430 planetary ephemeris)",
    },
    {
        "rel_path": "extern/de442/de442s.bsp",
        "url": "https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets/de442s.bsp",
        "sha256": "54d97562a5b094d298b1b8eafa5a2e17e3e010ce85e1a366d07f003ad159323c",
        "size_mb": 31.2,
        "provider": "NASA JPL NAIF (DE442s planetary ephemeris)",
    },
    {
        "rel_path": "extern/lunar_gravity/gggrx_1200a_sha.tab",
        "url": "https://pds-geosciences.wustl.edu/grail/grail-l-lgrs-5-rdr-v1/grail_1001/shadr/gggrx_1200a_sha.tab",
        "sha256": "fa04c3dce9376948ad243f3df74144e2602f12d183ea4d179604ed0a79da7ded",
        "size_mb": 84.0,
        "provider": "NASA GSFC / PDS Geosciences (GRAIL GRGM1200A lunar gravity)",
    },
    {
        "rel_path": "extern/lunar_gravity/moon_pa_de440_200625.bpc",
        "url": "https://naif.jpl.nasa.gov/pub/naif/generic_kernels/pck/moon_pa_de440_200625.bpc",
        "sha256": "60cd55aa401ea2ea97360636f567554bfe4e37bb829f901b4460a455dfaf783f",
        "size_mb": 12.3,
        "provider": "NASA JPL NAIF (DE440 Moon principal-axes PCK)",
    },
]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest().lower()


def download_file(url: str, dest: Path) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(dest.suffix + ".part")
    req = urllib.request.Request(url, headers={"User-Agent": "apsis-fetch-data/0.3"})
    with urllib.request.urlopen(req, timeout=60) as resp, tmp.open("wb") as out:
        total = int(resp.headers.get("Content-Length") or 0)
        done = 0
        last_pct = -1
        while True:
            chunk = resp.read(1024 * 1024)
            if not chunk:
                break
            out.write(chunk)
            done += len(chunk)
            if total > 0:
                pct = int(done * 100 / total)
                if pct >= last_pct + 10 or done == total:
                    print(f"    {pct:3d}% ({done / 1e6:.1f} / {total / 1e6:.1f} MB)", flush=True)
                    last_pct = pct
    shutil.move(str(tmp), str(dest))


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-root", type=Path, default=ROOT, help="Target root directory (default: repo root)")
    parser.add_argument("--check-only", action="store_true", help="Only verify existing files without downloading")
    args = parser.parse_args()

    data_root = args.data_root.resolve()
    missing = 0
    for item in EXTERNAL_ASSETS:
        dest = data_root / item["rel_path"]
        if dest.exists():
            digest = sha256_file(dest)
            if digest == item["sha256"]:
                print(f"[OK] {item['rel_path']} ({item['size_mb']:.1f} MB, SHA-256 verified)")
                continue
            print(f"[WARN] {item['rel_path']} checksum mismatch (got {digest[:12]}...)")
        if args.check_only:
            print(f"[MISSING] {item['rel_path']} ({item['size_mb']:.1f} MB) <- {item['url']}")
            missing += 1
            continue

        print(f"\n==> Downloading {item['provider']}")
        print(f"    {item['url']} -> {dest}")
        download_file(item["url"], dest)
        digest = sha256_file(dest)
        if digest != item["sha256"]:
            print(
                f"ERROR: SHA-256 mismatch for {dest}\n"
                f"  expected: {item['sha256']}\n"
                f"  got     : {digest}",
                file=sys.stderr,
            )
            return 1
        print(f"[OK] {item['rel_path']} verified.")

    egm = data_root / "extern/egm2008/EGM2008_TideFree.degree2190.gfc"
    if egm.exists():
        print("[OK] extern/egm2008/EGM2008_TideFree.degree2190.gfc present.")
    else:
        print(
            "\n[INFO] Optional full degree-2190 EGM2008 not found at:\n"
            f"       {egm}\n"
            "       (The bundled data/gravity/EGM2008_TideFree.degree120.gfc covers LEO/MEO/cislunar.\n"
            "        For degree 2190, download EGM2008 from ICGEM: https://icgem.gfz-potsdam.de/home\n"
            "        or NGA EGM2008 terms and convert to ICGEM 1.0 .gfc format.)"
        )

    return 1 if missing else 0


if __name__ == "__main__":
    raise SystemExit(main())
