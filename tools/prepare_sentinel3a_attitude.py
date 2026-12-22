#!/usr/bin/env python3
"""Extract a deterministic real Sentinel-3 AUX_PROQUA attitude arc.

AUX_PROQUA epochs are GPS calendar epochs.  The quaternion components are
copied without interpolation or renormalisation.  The output records the
CPOD-declared SRF-to-GCRF convention, but deliberately gates lever-arm use on
an independent nadir-orientation check against the real AUX_POEORB orbit.
"""

import argparse
import collections
import datetime as dt
import hashlib
import importlib.util
import json
import math
from pathlib import Path


FETCHER_PATH = Path(__file__).with_name("fetch_sentinel3a_dataset.py")
FETCHER_SPEC = importlib.util.spec_from_file_location(
    "fetch_sentinel3a_dataset", FETCHER_PATH)
FETCHER = importlib.util.module_from_spec(FETCHER_SPEC)
FETCHER_SPEC.loader.exec_module(FETCHER)


def sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def parse_gps_calendar(text):
    value = dt.datetime.fromisoformat(text)
    if value.tzinfo is not None:
        raise ValueError("GPS calendar epoch must not carry a UTC offset or Z")
    return value


def read_records(path, spacecraft="S3A"):
    details = FETCHER._validate_proqua_dbl(path, spacecraft)
    records = []
    with open(path, "rt", encoding="ascii", errors="strict") as handle:
        for line_number, raw_line in enumerate(handle, start=1):
            line = raw_line.strip()
            if not line or line.startswith("#"):
                continue
            fields = line.split()
            if len(fields) != 8:
                raise ValueError(
                    f"invalid AUX_PROQUA body at line {line_number}")
            epoch = FETCHER._parse_proqua_epoch(fields[0], fields[1])
            epoch = epoch.replace(tzinfo=None)
            quaternion = tuple(float(value) for value in fields[2:6])
            records.append((epoch, quaternion, int(fields[6]), fields[7]))
    if len(records) != details["record_count"]:
        raise ValueError("AUX_PROQUA validation/read record count changed")
    return records


def select_arc(records, start_gps, duration_s, cadence_s):
    if duration_s <= 0 or cadence_s <= 0 or duration_s % cadence_s != 0:
        raise ValueError("duration must be a positive multiple of cadence")
    stop_gps = start_gps + dt.timedelta(seconds=duration_s)
    selected = []
    for record in records:
        epoch = record[0]
        if not start_gps <= epoch < stop_gps:
            continue
        offset = (epoch - start_gps).total_seconds()
        cadence_index = round(offset / cadence_s)
        if abs(offset - cadence_index * cadence_s) <= 1.0e-7:
            selected.append(record)
    expected = duration_s // cadence_s
    if len(selected) != expected:
        raise ValueError(
            f"selected {len(selected)} AUX_PROQUA epochs; expected {expected}")
    for index, record in enumerate(selected):
        expected_epoch = start_gps + dt.timedelta(seconds=index * cadence_s)
        if record[0] != expected_epoch:
            raise ValueError("AUX_PROQUA selected arc has an epoch gap")
    return selected


def write_table(path, selected, spacecraft="S3A"):
    lines = [
        f"# schema=utopia-sentinel3{spacecraft[-1].lower()}-attitude-v1",
        "# epoch_scale=GPS quaternion_order=scalar_first frame_from=SRF frame_to=GCRF",
        "# application_gate=verify_nadir_orientation_against_real_AUX_POEORB",
        "# columns=year month day hour minute second q0 q1 q2 q3 attitude_mode source",
    ]
    for epoch, quaternion, mode, source in selected:
        seconds = epoch.second + epoch.microsecond / 1.0e6
        lines.append(
            f"{epoch.year:04d} {epoch.month:02d} {epoch.day:02d} "
            f"{epoch.hour:02d} {epoch.minute:02d} {seconds:09.6f} "
            f"{quaternion[0]:+.16e} {quaternion[1]:+.16e} "
            f"{quaternion[2]:+.16e} {quaternion[3]:+.16e} "
            f"{mode:d} {source}"
        )
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n", encoding="ascii")


def write_receipt(path, source, output, start_gps, duration_s, cadence_s,
                  selected, spacecraft="S3A"):
    missions = {"S3A": "Sentinel-3A", "S3B": "Sentinel-3B"}
    if spacecraft not in missions:
        raise ValueError(f"unsupported spacecraft: {spacecraft}")
    source_counts = collections.Counter(record[3] for record in selected)
    mode_counts = collections.Counter(str(record[2]) for record in selected)
    max_norm_error = max(
        abs(math.sqrt(sum(value * value for value in record[1])) - 1.0)
        for record in selected)
    receipt = {
        "schema": f"utopia-sentinel3{spacecraft[-1].lower()}-attitude-receipt-v1",
        "mission": missions[spacecraft],
        "source": {
            "path": str(source),
            "sha256": sha256(source),
            "product_type": "AUX_PROQUA",
        },
        "selection": {
            "start_gps": start_gps.isoformat(),
            "duration_s": duration_s,
            "cadence_s": cadence_s,
            "epoch_count": len(selected),
            "source_flag_counts": dict(sorted(source_counts.items())),
            "attitude_mode_counts": dict(sorted(mode_counts.items())),
            "maximum_quaternion_norm_error": max_norm_error,
        },
        "semantics": {
            "time_scale": "GPS",
            "quaternion_order": "q0_scalar,q1,q2,q3",
            "declared_rotation": "SRF_to_GCRF",
            "application_gate": (
                "verify_nadir_orientation_against_real_AUX_POEORB_before_"
                "applying_CoG_to_APC_lever_arm"),
        },
        "output": {
            "path": str(output),
            "sha256": sha256(output),
        },
    }
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--spacecraft", choices=("S3A", "S3B"), default="S3A")
    parser.add_argument("--proqua", type=Path, required=True)
    parser.add_argument("--start-gps", required=True)
    parser.add_argument("--duration-s", type=int, required=True)
    parser.add_argument("--cadence-s", type=int, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--receipt", type=Path, required=True)
    args = parser.parse_args()

    start_gps = parse_gps_calendar(args.start_gps)
    selected = select_arc(
        read_records(args.proqua, args.spacecraft), start_gps,
        args.duration_s, args.cadence_s)
    write_table(args.output, selected, args.spacecraft)
    write_receipt(
        args.receipt, args.proqua, args.output, start_gps, args.duration_s,
        args.cadence_s, selected, args.spacecraft)
    print(
        f"{args.spacecraft} real attitude arc prepared: {len(selected)} GPS epochs, "
        f"{args.cadence_s} s cadence")


if __name__ == "__main__":
    main()
