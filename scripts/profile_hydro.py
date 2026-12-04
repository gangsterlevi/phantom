#!/usr/bin/env python3
"""Profile density and force on a fixed full dump, without evolving the simulation.

Requires an OpenMP, non-MPI Newtonian gas build (e.g. SETUP=radbinary) and
libphantom.a. Example inside a Heian allocation:
  python3 scripts/profile_hydro.py /path/to/sim_00144 --compiler ifx \
      --threads 64 128 256 --output hydro-profile.json

Temporary copies of density and force receive per-cell timers. Production
sources and the existing build are read without modification. An uninstrumented
executable measures overhead and checks the instrumented results. Each repeat
restores the state saved after startup; it does not measure time integration
or the implicit radiation solve. Startup first converges the dump's densities,
so iteration counts can be lower than during an evolving simulation.
--cache-size changes only the capacity of the temporary candidate-data cache;
all remaining candidates still use direct array reads.
"""

import argparse
from array import array
import hashlib
import json
import math
import os
from pathlib import Path
import re
import resource
import shlex
import shutil
import statistics
import subprocess
import tempfile


def instrument(source, phase, cache_size=None):
    text = source.read_text()
    if cache_size is not None:
        name = "isizecellcache" if phase == 1 else "maxcellcache"
        pattern = r"(integer,\s*parameter\s*::\s*" + name + r"\s*=\s*)[0-9]+"
        text, count = re.subn(pattern, lambda m: m[1] + str(cache_size), text)
        if count != 1:
            raise RuntimeError(f"Cannot identify cache capacity in {source}")
    replacements = [
        (" implicit none\n", " use bench_cell_profile, only:profile_phase_start,profile_cell_start,"
         "profile_cell_end,profile_phase_end\n implicit none\n"),
        (" !$omp do schedule(dynamic,ncellchunk)\n over_cells:",
         f" call profile_phase_start({phase})\n !$omp do schedule(dynamic,ncellchunk)\n over_cells:"),
        ("    if (leaf_is_active(icell) <= 0) cycle over_cells\n",
         "    if (leaf_is_active(icell) <= 0) cycle over_cells\n    call profile_cell_start()\n"),
        (" enddo over_cells\n !$omp enddo\n",
         f"    call profile_cell_end({phase},icell,cell%npcell,nneigh,"
         + ("cell%nits" if phase == 1 else "0")
         + f")\n enddo over_cells\n !$omp enddo nowait\n call profile_phase_end({phase})\n !$omp barrier\n"),
    ]
    for old, new in replacements:
        if text.count(old) < 1 or (old != " implicit none\n" and text.count(old) != 1):
            raise RuntimeError(f"Cannot identify profiling location in {source}: {old!r}")
        text = text.replace(old, new, 1)
    return text


def read_state(path):
    with path.open("rb") as stream:
        header = array("q")
        header.fromfile(stream, 2)
        n, components = header
        if n < 1 or components < 1 or path.stat().st_size != 16 + n * 8 * (3 + components):
            raise RuntimeError("Unexpected state-file layout; native-endian integers and reals are required")
        ids = array("q")
        ids.fromfile(stream, n)
        values = array("d")
        values.fromfile(stream, n * (2 + components))
    if not all(math.isfinite(value) for value in values):
        raise RuntimeError("Nonfinite density or force data; state comparison is unavailable for this dump")
    if len(set(ids)) != n:
        raise RuntimeError("Dump particle IDs are not unique; cannot compare states")
    return n, components, ids, values


def compare_states(reference, actual):
    n, components, ids, values = reference
    nnew, cnew, idsnew, valuesnew = actual
    if (nnew, cnew) != (n, components) or set(idsnew) != set(ids):
        raise RuntimeError("Particle IDs or state dimensions changed")
    order = sorted(range(n), key=ids.__getitem__)
    ordernew = sorted(range(n), key=idsnew.__getitem__)
    errors = {}
    for label, offset, stride, component in [
        ("h", 0, 1, 0), ("rho", n, 1, 0),
        *[(f"force_{j}", 2 * n, components, j) for j in range(components)],
    ]:
        scale = max(abs(values[offset + stride * i + component]) for i in order)
        difference = max(abs(values[offset + stride * i + component]
                             - valuesnew[offset + stride * j + component])
                         for i, j in zip(order, ordernew))
        errors[label] = difference / max(scale, 1.e-30)
    if max(errors.values()) > 1.e-7:
        raise RuntimeError(f"State comparison failed: {errors}")
    return errors


def parse_output(text, repeats):
    phase_names = {4: "tree", 6: "density", 32: "cons2prim", 14: "force"}
    timings, cells, neighbours = [], [], []
    for line in text.splitlines():
        tokens = line.split()
        if not tokens:
            continue
        if tokens[0] == "HYDRO_PROFILE":
            rep, phase = map(int, tokens[1:3])
            timings.append(dict(repeat=rep, phase=phase_names[phase], wall=float(tokens[3]), cpu=float(tokens[4])))
        elif tokens[0] == "CELL_PROFILE":
            cells.append(dict(repeat=int(tokens[1]), phase={1: "density", 2: "force"}[int(tokens[2])],
                              thread=int(tokens[3]), cells=int(tokens[4]), busy=float(tokens[5]),
                              finish=float(tokens[6]), longest_cell=float(tokens[7]), worst_cell=int(tokens[8]),
                              worst_candidates=int(tokens[9]), worst_iterations=int(tokens[10]),
                              worst_particles=int(tokens[11]), max_candidates=int(tokens[12]),
                              max_iterations=int(tokens[13])))
        elif tokens[0] == "NEIGH_PROFILE":
            neighbours.append(dict(repeat=int(tokens[1]), particles=int(tokens[2]),
                                   mean_candidates=float(tokens[3]), mean_neighbours=float(tokens[4]),
                                   max_candidates=int(tokens[5]), max_neighbours=int(tokens[6]),
                                   min_neighbours=int(tokens[7]), density_calculations=int(tokens[8]),
                                   neighbour_entries=int(tokens[9])))
    if len(timings) != 4 * (repeats + 1) or len(neighbours) != repeats + 1:
        raise RuntimeError(f"Missing profiling results:\n{text}")
    summaries = []
    for rep in range(1, repeats + 1):
        for phase in ["density", "force"]:
            rows = [row for row in cells if row["repeat"] == rep and row["phase"] == phase]
            if not rows or not any(row["cells"] for row in rows):
                continue
            finish = max(row["finish"] for row in rows)
            worst = max(rows, key=lambda row: row["longest_cell"])
            summaries.append(dict(repeat=rep, phase=phase, loop_wall=finish,
                                  busy_fraction=sum(row["busy"] for row in rows) / (len(rows) * finish),
                                  earliest_finish=min(row["finish"] for row in rows),
                                  longest_cell=worst["longest_cell"], worst_cell=worst["worst_cell"],
                                  worst_candidates=worst["worst_candidates"],
                                  worst_iterations=worst["worst_iterations"],
                                  worst_particles=worst["worst_particles"]))
    return dict(timings=timings, cells=cells, cell_summary=summaries, neighbours=neighbours,
                median_wall={phase: statistics.median(row["wall"] for row in timings
                                                       if row["phase"] == phase and row["repeat"] > 0)
                             for phase in phase_names.values()})


def main():
    repo = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dump", type=Path)
    parser.add_argument("--infile", type=Path, help="Default: the dump prefix's .in file")
    parser.add_argument("--build", type=Path, default=repo / "build")
    parser.add_argument("--compiler", required=True)
    parser.add_argument("--threads", type=int, nargs="+", default=[1, 4])
    parser.add_argument("--repeat", type=int, default=3)
    parser.add_argument("--bind", choices=["close", "spread"])
    parser.add_argument("--cache-size", type=int, help="Experiment with a larger position cache in temporary sources")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.repeat < 1 or any(n < 1 for n in args.threads) or (args.cache_size is not None and args.cache_size < 1):
        parser.error("Thread counts, repeat and cache capacity must be positive")
    dump = args.dump.resolve(strict=True)
    infile = args.infile or dump.with_name(dump.name.rsplit("_", 1)[0] + ".in")
    template = infile.read_text()
    build = args.build.resolve()
    library = build.parent / "bin/libphantom.a"
    flags = shlex.split((build / ".make_lastfflags").read_text())
    fppflags = shlex.split((build / ".make_lastfppflags").read_text())
    if not any("openmp" in flag for flag in flags):
        parser.error("An OpenMP build is required")
    env = dict(os.environ)
    env.setdefault("PHANTOM_DIR", str(repo))
    env.setdefault("OMP_STACKSIZE", "512M")
    env.setdefault("OMP_PLACES", "cores")
    env.setdefault("OMP_PROC_BIND", "close")
    env["OMP_DYNAMIC"] = "FALSE"
    if args.bind:
        env["OMP_PROC_BIND"] = args.bind
    _, hard = resource.getrlimit(resource.RLIMIT_STACK)
    resource.setrlimit(resource.RLIMIT_STACK, (hard, hard))
    compiler = shlex.split(args.compiler)
    report = dict(dump=str(dump), infile=str(infile), compiler=compiler, flags=flags, fppflags=fppflags,
                  experimental_cache_size=args.cache_size,
                  environment={key: value for key, value in env.items() if key.startswith(("OMP_", "KMP_"))},
                  cpu_affinity=sorted(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else None,
                  slurm={key: env[key] for key in ["SLURM_JOB_ID", "SLURM_NTASKS", "SLURM_CPUS_PER_TASK"]
                         if key in env},
                  sources={name: hashlib.sha256((repo / "src/main" / name).read_bytes()).hexdigest()
                           for name in ["dens.F90", "force.F90", "neigh_kdtree.F90"]}, results=[])
    reference = None
    with tempfile.TemporaryDirectory(prefix="phantom-hydro-") as directory:
        root = Path(directory)
        # Copy the input dump too, so even startup output stays inside this directory.
        shutil.copyfile(dump, root / "snapshot")
        driver = repo / "src/tests/profile_hydro.f90"
        shutil.copyfile(repo / "src/tests/utils_bench_cells.f90", root / "profile_module.f90")
        shutil.copyfile(driver, root / "profile_program.f90")
        commands = [[*compiler, *flags, "-c", "profile_module.f90"]]
        for phase, name in [(1, "dens.F90"), (2, "force.F90")]:
            (root / name).write_text(instrument(repo / "src/main" / name, phase, args.cache_size))
            commands.append([*compiler, *flags, *fppflags, "-I", str(build), "-c", name, "-o", name + ".o"])
        for variant in ["baseline", "instrumented"]:
            objects = [] if variant == "baseline" else ["dens.F90.o", "force.F90.o"]
            commands.append([*compiler, *flags, "-I", str(build), "profile_program.f90", "profile_module.o",
                             *objects, str(library), "-o", variant])
        for command in commands:
            subprocess.run(command, cwd=root, env=env, check=True)
        for threads in args.threads:
            for variant in ["baseline", "instrumented"]:
                run = root / f"{variant}-{threads}"
                run.mkdir()
                text = template
                for key, value in {"logfile": "bench.log", "dumpfile": str(root / "snapshot"), "iverbose": "0"}.items():
                    pattern = r"(?m)^(\s*" + key + r"\s*=\s*)[^!\n]+"
                    text, count = re.subn(pattern, lambda m: m[1] + value + "    ", text)
                    if count != 1:
                        raise RuntimeError(f"Expected one {key} entry in {infile}")
                (run / "bench.in").write_text(text)
                result = subprocess.run([str(root / variant), "bench.in", str(args.repeat), "state.bin"],
                                        cwd=run, env={**env, "OMP_NUM_THREADS": str(threads)},
                                        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
                if result.returncode:
                    raise RuntimeError(result.stdout)
                parsed = parse_output(result.stdout, args.repeat)
                if variant == "instrumented":
                    workers = [row for row in parsed["cells"] if row["repeat"] == 1
                               and row["phase"] == "density" and row["finish"] > 0.]
                    if len(workers) != threads:
                        raise RuntimeError(f"Requested {threads} threads, obtained {len(workers)}; check the allocation")
                state = read_state(run / "state.bin")
                if reference is None:
                    reference = state
                parsed.update(threads=threads, variant=variant, state_errors=compare_states(reference, state))
                report["results"].append(parsed)
                args.output.write_text(json.dumps(report, indent=2) + "\n")
                print(threads, variant, parsed["median_wall"], flush=True)
                if parsed["cell_summary"]:
                    print("Cell summary:", json.dumps(parsed["cell_summary"][-2:]), flush=True)
    print("Results:", args.output)


if __name__ == "__main__":
    main()
