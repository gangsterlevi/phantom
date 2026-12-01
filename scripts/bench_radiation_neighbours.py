#!/usr/bin/env python3
"""Compare neighbour builders on a full dump using an existing Phantom build.

Example (inside a Heian allocation, after building libphantom):
  python3 scripts/bench_radiation_neighbours.py /path/to/sim_00135 \
      --compiler ifx --baseline-ref 546f67b58 --threads 32 64 128 256

Requires an OpenMP build. Only temporary executables and output files are written. The build, input dump,
and simulation directory are read without modification. Timings exclude the
first call, dump reading, tree construction, sorting, and comparison.
"""

import argparse
import hashlib
import json
import os
from pathlib import Path
import resource
import shlex
import statistics
import subprocess
import tempfile


def main():
    repo = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dump", type=Path)
    parser.add_argument("--build", type=Path, default=repo / "build")
    parser.add_argument("--compiler", required=True, help="Compiler used for libphantom, e.g. ifx or gfortran")
    parser.add_argument("--baseline-ref", required=True, help="Git revision containing the old neighbour builder")
    parser.add_argument("--threads", type=int, nargs="+", default=[1, 4])
    parser.add_argument("--repeat", type=int, default=5)
    parser.add_argument("--output", type=Path, help="Also save the results as JSON")
    args = parser.parse_args()
    if args.repeat < 1 or any(n < 1 for n in args.threads):
        parser.error("repeat and thread counts must be positive")

    build = args.build.resolve()
    dump = args.dump.resolve(strict=True)
    library = build.parent / "bin/libphantom.a"
    if not library.is_file():
        parser.error(f"Missing {library}; build libphantom with the simulation's compiler and SETUP first")
    flags = shlex.split((build / ".make_lastfflags").read_text())
    compiler = shlex.split(args.compiler)
    env = dict(os.environ)
    env.setdefault("PHANTOM_DIR", str(repo))
    env.setdefault("OMP_STACKSIZE", "64M")
    env.setdefault("OMP_PLACES", "cores")
    env.setdefault("OMP_PROC_BIND", "close")
    env["OMP_DYNAMIC"] = "FALSE"
    _, hard = resource.getrlimit(resource.RLIMIT_STACK)
    resource.setrlimit(resource.RLIMIT_STACK, (hard, hard))
    source = repo / "src/main/utils_neighcompact.f90"
    baseline = subprocess.check_output(
        ["git", "show", f"{args.baseline_ref}:src/main/utils_neighcompact.f90"], cwd=repo
    )
    report = {
        "dump": str(dump), "compiler": compiler, "flags": flags,
        "baseline_ref": args.baseline_ref,
        "baseline_source_sha256": hashlib.sha256(baseline).hexdigest(),
        "source_sha256": hashlib.sha256(source.read_bytes()).hexdigest(), "results": [],
    }
    expected = None
    with tempfile.TemporaryDirectory(prefix="phantom-neighbours-") as directory:
        root = Path(directory)
        for variant, contents in [("baseline", baseline), ("current", source.read_bytes())]:
            run = root / variant
            run.mkdir()
            (run / source.name).write_bytes(contents)
            commands = [
                [*compiler, *flags, "-I", str(build), "-c", source.name, "-o", "neighbours.o"],
                [*compiler, *flags, "-I", str(build), str(repo / "src/tests/bench_radiation_neighbours.f90"),
                 "neighbours.o", str(library), "-o", "bench"],
            ]
            for command in commands:
                subprocess.run(command, cwd=run, env=env, check=True)
        for threads in args.threads:
            for variant in ["baseline", "current"]:
                run = root / variant
                data = run / "neighbours.bin"
                result = subprocess.run(
                    [str(run / "bench"), str(dump), str(data), str(args.repeat)],
                    cwd=run, env={**env, "OMP_NUM_THREADS": str(threads)},
                    stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                )
                if result.returncode:
                    raise RuntimeError(result.stdout)
                rows = [line.split() for line in result.stdout.splitlines() if line.strip().startswith("BENCH ")]
                if len(rows) != args.repeat + 1:
                    raise RuntimeError(f"Missing benchmark results:\n{result.stdout}")
                if int(rows[-1][1]) != threads:
                    raise RuntimeError(f"Requested {threads} threads but obtained {rows[-1][1]}; check the job allocation")
                with data.open("rb") as stream:
                    checksum = hashlib.sha256()
                    for block in iter(lambda: stream.read(1024 * 1024), b""):
                        checksum.update(block)
                    digest = checksum.hexdigest()
                data.unlink()
                if expected is None:
                    expected = digest
                if digest != expected:
                    raise RuntimeError("Neighbour lists differ; reject this optimisation")
                samples = [float(row[3]) for row in rows[1:]]
                item = {
                    "variant": variant, "threads": threads, "seconds": samples,
                    "median_seconds": statistics.median(samples),
                    "particles": int(rows[-1][4]), "solver_particles": int(rows[-1][5]),
                    "directed_pairs": int(rows[-1][6]), "neighbour_sha256": digest,
                }
                report["results"].append(item)
                print(json.dumps(item), flush=True)
            old, new = report["results"][-2:]
            speedup = old["median_seconds"] / new["median_seconds"]
            print(f"{threads} threads: {speedup:.3f}x neighbour speedup "
                  f"({old['median_seconds']:.4f}s -> {new['median_seconds']:.4f}s)", flush=True)
    if args.output:
        args.output.write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    main()
