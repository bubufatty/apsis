"""Clean, zero-dependency parallel Fortran builder for Apsis (gfortran release by default)."""
from __future__ import annotations

import argparse
import concurrent.futures
import hashlib
import os
import re
import subprocess
import sys
from pathlib import Path

NEXTGEN = Path(__file__).resolve().parents[1]
MOD_DEF_RE = re.compile(r"^\s*module\s+(?!procedure\b)([a-zA-Z_]\w*)", re.I | re.M)
MOD_USE_RE = re.compile(r"^\s*use(?:\s*,\s*non_intrinsic)?\s*(?:::\s*)?([a-zA-Z_]\w*)", re.I | re.M)


def scan_sources(src_dirs: list[Path], main_file: Path, atmosphere: str) -> list[dict]:
    files: list[Path] = []
    for d in src_dirs:
        if d.exists():
            for p in sorted(d.rglob("*")):
                if p.is_file() and p.suffix.lower() in (".f90", ".f"):
                    rel = p.relative_to(NEXTGEN).as_posix()
                    if atmosphere == "jr":
                        if (
                            "nrlmsis21_official/" in rel
                            or p.name == "apsis_nrlmsis21_official_adapter.f90"
                            or p.name == "apsis_atmosphere_backend_nrlmsis21.f90"
                        ):
                            continue
                    else:
                        if p.name == "apsis_atmosphere_backend_jr.f90":
                            continue
                    files.append(p)
    files.append(main_file)
    sources = []
    for idx, p in enumerate(files):
        text = p.read_text(encoding="utf-8", errors="ignore")
        provides = [m.lower() for m in MOD_DEF_RE.findall(text)]
        uses = [m.lower() for m in MOD_USE_RE.findall(text)]
        sources.append({"id": f"s{idx}", "path": p, "provides": provides, "uses": uses})
    return sources


def build_levels(sources: list[dict]) -> list[list[dict]]:
    mod_to_id = {}
    for s in sources:
        for m in s["provides"]:
            mod_to_id[m] = s["id"]
    by_id = {s["id"]: s for s in sources}
    deps = {}
    for s in sources:
        d = set()
        for m in s["uses"]:
            prov = mod_to_id.get(m)
            if prov and prov != s["id"]:
                d.add(prov)
        deps[s["id"]] = d
    levels, done, rem = [], set(), set(by_id.keys())
    while rem:
        ready = sorted(sid for sid in rem if deps[sid] <= done)
        if not ready:
            raise RuntimeError(f"Unresolved/cyclic deps: {[by_id[r]['path'].name for r in rem]}")
        levels.append([by_id[sid] for sid in ready])
        done.update(ready)
        rem.difference_update(ready)
    return levels, deps


def obj_path_for(p: Path, obj_dir: Path) -> Path:
    rel = str(p.relative_to(NEXTGEN)).replace("\\", "/")
    rel_tag = hashlib.sha1(rel.encode("utf-8")).hexdigest()[:10]
    return obj_dir / f"{rel_tag}_{p.stem}.o"


def probe_flag(compiler: str, flag: str, link_static: bool) -> bool:
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        src = Path(tmp) / "probe.f90"
        exe = Path(tmp) / ("probe.exe" if os.name == "nt" else "probe")
        src.write_text("program p\n!$omp parallel\n!$omp end parallel\nend program p\n", encoding="utf-8")
        cmd = [compiler, "-O3", flag]
        if link_static:
            cmd.append("-static")
        cmd += [str(src), "-o", str(exe)]
        try:
            r = subprocess.run(cmd, capture_output=True, text=True, timeout=15)
            return r.returncode == 0
        except Exception:
            return False


def compile_one(s: dict, obj_dir: Path, mod_dir: Path, compiler: str, dep_dirty: bool, use_omp: bool = False, use_native: bool = False) -> tuple[Path, Path, int, str, str, bool]:
    p: Path = s["path"]
    obj = obj_path_for(p, obj_dir)
    if (not dep_dirty) and obj.exists() and obj.stat().st_mtime >= p.stat().st_mtime:
        return p, obj, 0, "", "", False
    ext = p.suffix.lower()
    flags = ["-O3", "-DDBLE", "-fcoarray=single"]
    if use_native:
        flags.extend(["-march=native", "-ffp-contract=off"])
    if use_omp:
        flags.append("-fopenmp")
    if ext == ".f90":
        flags.append("-ffree-line-length-none")
    cmd = [compiler, "-c", str(p), *flags, "-J", str(mod_dir), "-I", str(mod_dir), "-o", str(obj)]
    res = subprocess.run(cmd, capture_output=True, text=True)
    return p, obj, res.returncode, res.stdout, res.stderr, True


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", type=Path, default=NEXTGEN / "build" / "apsis_gfortran")
    ap.add_argument("--compiler", default="gfortran")
    ap.add_argument("--build-tests", action="store_true")
    ap.add_argument("--portable", action="store_true", help="Disable -march=native for portable binaries")
    ap.add_argument(
        "--atmosphere",
        choices=("jr", "nrlmsis21"),
        default="jr",
        help="Atmosphere density backend: jr (Jacchia-Roberts 1971, MIT, default) or nrlmsis21 (official NRLMSIS 2.1)",
    )
    args = ap.parse_args()

    if args.atmosphere == "nrlmsis21":
        msis_dir = NEXTGEN / "src" / "dynamics" / "nrlmsis21_official"
        if not msis_dir.exists() or not any(msis_dir.glob("*.F90")):
            print(
                f"ERROR: --atmosphere nrlmsis21 selected, but official NRLMSIS 2.1 sources were not found in {msis_dir}",
                file=sys.stderr,
            )
            return 2

    out_dir = args.out_dir.resolve()
    obj_dir = out_dir / "obj"
    mod_dir = out_dir / "mod"
    exe_suffix = ".exe" if os.name == "nt" else ""
    exe_path = out_dir / f"apsis{exe_suffix}"
    backend_stamp = out_dir / ".atmosphere_backend"
    if backend_stamp.exists() and backend_stamp.read_text(encoding="utf-8").strip() != args.atmosphere:
        import shutil
        shutil.rmtree(obj_dir, ignore_errors=True)
        shutil.rmtree(mod_dir, ignore_errors=True)
    obj_dir.mkdir(parents=True, exist_ok=True)
    mod_dir.mkdir(parents=True, exist_ok=True)
    backend_stamp.write_text(args.atmosphere + "\n", encoding="utf-8")

    src_dirs = [
        NEXTGEN / "extern" / "sofa-fpm" / "src",
        NEXTGEN / "extern" / "lapack-reference-spd" / "src",
        NEXTGEN / "src",
    ]
    main_file = NEXTGEN / "app" / "apsis.f90"
    sources = scan_sources(src_dirs, main_file, args.atmosphere)
    levels, deps = build_levels(sources)
    use_omp = probe_flag(args.compiler, "-fopenmp", os.name == "nt")
    use_native = (not args.portable) and probe_flag(args.compiler, "-march=native", os.name == "nt")
    omp_marker = out_dir / ".openmp_flag"
    omp_val = f"omp={'1' if use_omp else '0'};nat={'1' if use_native else '0'};fp=off"
    prev_omp = omp_marker.read_text(encoding="utf-8").strip() if omp_marker.exists() else None
    if prev_omp != omp_val:
        for old_obj in obj_dir.glob("*.o"):
            old_obj.unlink()
        for old_mod in mod_dir.glob("*.mod"):
            old_mod.unlink()
    omp_marker.write_text(omp_val, encoding="utf-8")

    print(
        f"Apsis build ({args.atmosphere}, omp={'on' if use_omp else 'off'}, native={'on' if use_native else 'off'}): {len(sources)} sources across {len(levels)} levels -> {exe_path}",
        flush=True,
    )

    objs = []
    dirty_ids: set[str] = set()
    max_workers = min(16, os.cpu_count() or 8)
    for li, lvl in enumerate(levels):
        print(f"[Level {li}/{len(levels)-1}] {len(lvl)} file(s)", flush=True)
        with concurrent.futures.ThreadPoolExecutor(max_workers=max_workers) as ex:
            fut_map = {
                ex.submit(compile_one, s, obj_dir, mod_dir, args.compiler, bool(deps[s["id"]] & dirty_ids), use_omp, use_native): s["id"]
                for s in lvl
            }
            for fut in concurrent.futures.as_completed(fut_map):
                sid = fut_map[fut]
                p, obj, rc, out, err, compiled = fut.result()
                if rc != 0:
                    print(f"FAILED {p}:", file=sys.stderr)
                    if out: print(out, file=sys.stderr)
                    if err: print(err, file=sys.stderr)
                    return rc
                if compiled:
                    dirty_ids.add(sid)
                objs.append(obj)

    main_obj = obj_path_for(main_file, obj_dir)
    expected_lib_objs = [obj_path_for(s["path"], obj_dir) for s in sources if s["path"] != main_file]
    lib_objs = sorted(expected_lib_objs)
    lib_path = out_dir / "libapsis.a"
    if lib_path.exists():
        lib_path.unlink()
    rsp = out_dir / "lib_objs.rsp"
    rsp.write_text("\n".join(str(o).replace("\\", "/") for o in lib_objs), encoding="utf-8")
    ar_res = subprocess.run(["ar", "rcs", str(lib_path), f"@{rsp}"], capture_output=True, text=True)
    if ar_res.returncode != 0:
        print(ar_res.stderr, file=sys.stderr, flush=True)
        return ar_res.returncode
    link_flags = ["-O3"]
    if use_omp:
        link_flags.append("-fopenmp")
    if os.name == "nt":
        link_flags.append("-static")
    link_cmd = [args.compiler, *link_flags, str(main_obj), str(lib_path), "-o", str(exe_path)]
    print(f"Linking {len(objs)} objects...", flush=True)
    res = subprocess.run(link_cmd, capture_output=True, text=True)
    if res.stdout: print(res.stdout, flush=True)
    if res.stderr: print(res.stderr, file=sys.stderr, flush=True)
    if res.returncode != 0:
        return res.returncode
    print("Built:", exe_path, flush=True)

    if args.build_tests:
        test_dir = NEXTGEN / "test"
        if test_dir.exists():
            for tf in sorted(test_dir.glob("test_*.f90")):
                t_obj = obj_path_for(tf, obj_dir)
                t_exe = out_dir / f"{tf.stem}{exe_suffix}"
                t_flags = ["-O3", "-DDBLE", "-fcoarray=single", "-ffree-line-length-none"]
                if use_native:
                    t_flags.extend(["-march=native", "-ffp-contract=off"])
                if use_omp:
                    t_flags.append("-fopenmp")
                c_cmd = [args.compiler, "-c", str(tf), *t_flags, "-J", str(mod_dir), "-I", str(mod_dir), "-o", str(t_obj)]
                c_res = subprocess.run(c_cmd, capture_output=True, text=True)
                if c_res.returncode != 0:
                    print(f"FAILED test {tf}:\n{c_res.stdout}\n{c_res.stderr}", file=sys.stderr)
                    return c_res.returncode
                l_cmd = [args.compiler, *link_flags, str(t_obj), str(lib_path), "-o", str(t_exe)]
                l_res = subprocess.run(l_cmd, capture_output=True, text=True)
                if l_res.returncode != 0:
                    print(f"FAILED linking test {tf}:\n{l_res.stdout}\n{l_res.stderr}", file=sys.stderr)
                    return l_res.returncode
                print("Built test:", t_exe, flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
