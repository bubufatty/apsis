"""Run an Apsis application/test/build command with a non-overwriting timed receipt.

This is a process recorder, not another orbit solver or a scientific certification gate.
"""
import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import platform
import signal
import subprocess
import time


def utc_now():
    return datetime.now(timezone.utc).isoformat()


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def publish_pending_receipt(pending, destination):
    """Keep the old receipt intact until a bounded, atomic Windows replace succeeds."""
    for attempt in range(12):
        try:
            Path(pending).replace(destination)
            return
        except OSError as error:
            if getattr(error, "winerror", None) not in (5, 32, 33) or attempt == 11:
                raise
            time.sleep(min(0.01 * 2**attempt, 0.25))


def run_recorded(command, output, cwd, inputs=(), timeout=None):
    output = Path(output).resolve()
    # Refuse to overwrite even a failed prior attempt.
    output.mkdir(parents=True, exist_ok=False)
    started = time.perf_counter()
    receipt = {
        "schema": "apsis-process-receipt-1",
        "started_at_utc": utc_now(),
        "command": command,
        "cwd": str(Path(cwd).resolve()),
        "timeout_seconds": timeout,
        "status": "preparing",
        "production_certified": False,
        "timing_scope": "one command including its children; not inferred OD/forecast stage times",
        "host": platform.node(),
        "platform": platform.platform(),
        "inputs": [],
        "input_inventory_complete": False,
        "environment": {
            k: v
            for k, v in os.environ.items()
            if k.startswith("APSIS_")
            or k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS")
        },
    }
    receipt_path = output / "receipt.json"

    def save():
        temp = output / "receipt.pending.json"
        temp.write_text(json.dumps(receipt, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        publish_pending_receipt(temp, receipt_path)

    def _handle_sigterm(signum, frame):
        raise KeyboardInterrupt(f"received signal {signum}")

    if hasattr(signal, "SIGTERM"):
        try:
            signal.signal(signal.SIGTERM, _handle_sigterm)
        except Exception:
            pass

    save()
    child = None
    child_started = None
    try:
        repo = Path(__file__).resolve().parents[1]
        version = subprocess.run(["git", "-C", str(repo), "rev-parse", "HEAD"], capture_output=True, check=False)
        patch = subprocess.run(["git", "-C", str(repo), "diff", "HEAD", "--binary"], capture_output=True, check=False)
        receipt["source"] = {
            "repository": str(repo),
            "head": version.stdout.decode("utf-8", errors="replace").strip() if version.returncode == 0 else None,
            "tracked_diff_sha256": hashlib.sha256(patch.stdout).hexdigest() if patch.returncode == 0 else None,
            "snapshot_complete": False,
            "note": "tracked diff digest excludes untracked files; explicit --input hashes supplement it",
        }
        receipt["recorder_sha256"] = digest(Path(__file__).resolve())
        for source in inputs:
            path = Path(source).resolve()
            receipt["inputs"].append({"path": str(path), "sha256": digest(path)})
        receipt["status"] = "running"
        receipt["preparation_seconds"] = time.perf_counter() - started
        save()
        with (output / "stdout.log").open("wb") as stdout, (output / "stderr.log").open("wb") as stderr:
            child_started = time.perf_counter()
            child = subprocess.Popen(command, cwd=cwd, stdout=stdout, stderr=stderr, shell=False)
            receipt["pid"] = child.pid
            save()
            try:
                code = child.wait(timeout=timeout)
                receipt["returncode"] = code
                receipt["status"] = "succeeded" if code == 0 else "failed"
            except (subprocess.TimeoutExpired, KeyboardInterrupt) as error:
                termination = {"tree_kill_attempted": os.name == "nt"}
                if os.name == "nt":
                    try:
                        tree_result = subprocess.run(
                            ["taskkill", "/PID", str(child.pid), "/T", "/F"],
                            capture_output=True, text=True, check=False, timeout=2
                        )
                        termination["tree_kill_returncode"] = tree_result.returncode
                        if tree_result.stderr.strip():
                            termination["tree_kill_stderr"] = tree_result.stderr.strip()[:512]
                    except subprocess.TimeoutExpired:
                        termination["tree_kill_timeout"] = True
                    except OSError as kill_error:
                        termination["tree_kill_error"] = f"{type(kill_error).__name__}: {kill_error}"
                if child.poll() is None:
                    try:
                        child.kill()
                        termination["parent_kill_fallback"] = True
                    except OSError as kill_error:
                        termination["parent_kill_error"] = f"{type(kill_error).__name__}: {kill_error}"
                try:
                    child.wait(timeout=2)
                    termination["parent_exited"] = True
                except subprocess.TimeoutExpired:
                    termination["parent_exited"] = False
                    receipt["termination"] = termination
                    receipt["status"] = "termination_failed"
                    receipt["termination_error"] = "child process remained alive after bounded termination attempts"
                    receipt["returncode"] = child.poll()
                    code = 125
                else:
                    receipt["termination"] = termination
                    receipt["returncode"] = child.returncode
                    receipt["status"] = "timed_out" if isinstance(error, subprocess.TimeoutExpired) else "interrupted"
                    code = 124 if receipt["status"] == "timed_out" else 130
    except Exception as error:
        receipt["status"] = "launcher_failed"
        receipt["error"] = f"{type(error).__name__}: {error}"
        code = 125
    finally:
        if child_started is not None:
            receipt["command_seconds"] = time.perf_counter() - child_started
        receipt["finished_at_utc"] = utc_now()
        receipt["total_seconds"] = time.perf_counter() - started
        save()
    return code, receipt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True)
    parser.add_argument("--cwd", default=str(Path.cwd()))
    parser.add_argument("--input", action="append", default=[])
    parser.add_argument("--timeout", type=float)
    parser.add_argument("command", nargs=argparse.REMAINDER)
    args = parser.parse_args()
    command = args.command[1:] if args.command[:1] == ["--"] else args.command
    if not command:
        parser.error("a command after -- is required")
    code, receipt = run_recorded(command, args.output, args.cwd, args.input, args.timeout)
    print(f"{receipt['status']}: {receipt['total_seconds']:.3f}s; {Path(args.output).resolve() / 'receipt.json'}")
    raise SystemExit(code)


if __name__ == "__main__":
    main()
