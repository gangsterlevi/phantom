#!/usr/bin/env python3
"""Test escape cuts, EOS defaults and dump/restart preservation.

Build ``make SYSTEM=gfortran SETUP=radbinary NOWARN=yes libphantom`` first.
Both DEBUG=yes and optimised builds are supported. All fixtures are temporary.
"""
import argparse
import os
from pathlib import Path
import resource
import shlex
import subprocess
import tempfile


def main():
    repo = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--build', type=Path, default=repo/'build')
    parser.add_argument('--compiler', default='gfortran')
    args = parser.parse_args()
    build = args.build.resolve()
    flags = shlex.split((build/'.make_lastfflags').read_text())
    _, hard = resource.getrlimit(resource.RLIMIT_STACK)
    resource.setrlimit(resource.RLIMIT_STACK, (hard, hard))
    env = {**os.environ, 'OMP_NUM_THREADS': '1', 'PHANTOM_DIR': str(repo)}
    with tempfile.TemporaryDirectory(prefix='phantom-escape-') as tmp:
        work = Path(tmp)
        binary = work/'test_particle_escape'
        command = [*shlex.split(args.compiler), *flags, '-I', str(build),
                   str(repo/'src/tests/test_particle_escape.f90'),
                   str(build.parent/'bin/libphantom.a'), '-o', str(binary)]
        subprocess.run(command, cwd=work, env=env, check=True)
        result = subprocess.run([str(binary)], cwd=work, env=env, text=True,
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=90)
        if result.returncode or 'PASS: escape criteria' not in result.stdout:
            raise RuntimeError(result.stdout)
        print(result.stdout.split('PASS:')[-1].strip())
        print('PASS: native escaped-particle regression')


if __name__ == '__main__':
    main()
