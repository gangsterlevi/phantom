#!/usr/bin/env python3
"""Test distributed retirement, conservation and changing-rank restarts.

First build libphantom with SETUP=radbinary MPI=yes NOWARN=yes. Run with
the matching MPI compiler and launcher. Logs and dumps are temporary unless
--output is supplied. Both DEBUG=yes and optimised builds are supported.
"""
import argparse
import csv
import math
import os
from pathlib import Path
import resource
import shlex
import subprocess
import tempfile


def archive(path):
    with Path(str(path)+'.csv').open() as stream:
        return list(csv.DictReader(stream))


def compare(left, right, exact=False):
    a, b = archive(left), archive(right)
    if len(a) != len(b):
        raise AssertionError(f'Archive counts differ: {left}, {right}')
    for x, y in zip(a, b):
        for key in x:
            if key in ('iorig', 'escape_reason'):
                good = int(x[key]) == int(y[key])
            elif exact:
                good = float(x[key]) == float(y[key])
            elif key == 'e_esc_adjust':
                # Rebuilding the live tree/h can depend on domain partition.
                continue
            else:
                good = math.isclose(float(x[key]), float(y[key]), rel_tol=2e-12, abs_tol=1e-14)
            if not good:
                raise AssertionError(f'{left}, {right}: {key}: {x[key]} != {y[key]}')


def exercise(repo, build, work, args):
    flags = shlex.split((build/'.make_lastfflags').read_text())
    binary = work/'test_particle_escape_mpi'
    env = {**os.environ, 'OMP_NUM_THREADS': str(args.threads),
           'OMP_STACKSIZE': '64M', 'PHANTOM_DIR': str(repo)}
    command = [*shlex.split(args.compiler), *flags, '-I', str(build),
               str(repo/'src/tests/utils_test_particle_escape_mpi.f90'),
               str(repo/'src/tests/test_particle_escape_mpi.f90'),
               str(build.parent/'bin/libphantom.a'), '-o', str(binary)]
    subprocess.run(command, cwd=work, env=env, check=True)

    def run(mode, ranks, source, name):
        target = work/name
        command = [*shlex.split(args.mpiexec), '-n', str(ranks), str(binary),
                   mode, str(source), str(ranks), str(target)]
        log = work/(name+'.log')
        with log.open('w') as stream:
            result = subprocess.run(command, cwd=work, env=env, stdout=stream,
                                    stderr=subprocess.STDOUT, timeout=args.timeout)
        marker = f'PASS: MPI escape {mode} ranks={ranks}'
        if result.returncode or marker not in log.read_text():
            raise RuntimeError(f'{command}\n{log.read_text()}')
        print(marker, flush=True)
        return target

    original = run('make', 1, '-', 'original')
    retired = []
    for ranks in args.ranks:
        result = run('retire', ranks, original, f'retired_{ranks}')
        if retired:
            compare(retired[0], result)
        retired.append(result)
    # Every producer/consumer rank combination; each worker also checks small
    # dumps and restores the full restart without changing any frozen field.
    for ranks, source in zip(args.ranks, retired):
        for readers in args.ranks:
            result = run('roundtrip', readers, source, f'roundtrip_{ranks}_{readers}')
            compare(source, result, exact=True)
        extended = run('extend', ranks, source, f'extended_{ranks}')
        result = run('roundtrip', args.ranks[-1], extended, f'extended_restart_{ranks}')
        compare(extended, result, exact=True)
    for ranks in args.ranks:
        run('duplicate', ranks, retired[0], f'duplicate_{ranks}')
        result = run('empty', ranks, '-', f'empty_{ranks}')
        compare(retired[0], result)
    large = run('huge', args.ranks[-1], '-', 'huge')
    for ranks in args.ranks:
        result = run('hugecheck', ranks, large, f'hugecheck_{ranks}')
        compare(large, result, exact=True)
    print('PASS: distributed escaped-particle regression', flush=True)


def main():
    repo = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--build', type=Path, default=repo/'build')
    parser.add_argument('--compiler', default='mpifort')
    parser.add_argument('--mpiexec', default='mpiexec')
    parser.add_argument('--ranks', type=int, nargs='+', default=[1, 2, 4])
    parser.add_argument('--threads', type=int, default=2)
    parser.add_argument('--timeout', type=float, default=90)
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    if min(args.ranks) < 1 or args.threads < 1:
        parser.error('rank and thread counts must be positive')
    _, hard = resource.getrlimit(resource.RLIMIT_STACK)
    resource.setrlimit(resource.RLIMIT_STACK, (hard, hard))
    if args.output:
        args.output.mkdir(parents=True, exist_ok=True)
        exercise(repo, args.build.resolve(), args.output.resolve(), args)
    else:
        with tempfile.TemporaryDirectory(prefix='phantom-escape-mpi-') as tmp:
            exercise(repo, args.build.resolve(), Path(tmp), args)


if __name__ == '__main__':
    main()
