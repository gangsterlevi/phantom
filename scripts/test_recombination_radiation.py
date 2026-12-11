#!/usr/bin/env python3
"""Check native implicit EOS coupling, transport, work and failure handling.

Build ``make SYSTEM=gfortran SETUP=radbinary NOWARN=yes libphantom`` first.
Use --output to retain the measurements; otherwise all fixtures are temporary.
"""
import argparse
import csv
import json
import os
from pathlib import Path
import resource
import shlex
import subprocess
import tempfile
import time


def run_checks(repo, build, compiler, work, threads):
    flags = shlex.split((build/'.make_lastfflags').read_text())
    env = {**os.environ, 'OMP_NUM_THREADS': str(threads), 'OMP_STACKSIZE': '64M',
           'PHANTOM_DIR': str(repo)}
    binary = work/'test_recombination_radiation'
    command = [*shlex.split(compiler), *flags, '-I', str(build),
               str(repo/'src/tests/utils_test_recombination_radiation.f90'),
               str(repo/'src/tests/test_recombination_radiation.f90'),
               str(build.parent/'bin/libphantom.a'), '-o', str(binary)]
    with (work/'build.log').open('w') as stream:
        subprocess.run(command, cwd=work, env=env, stdout=stream,
                       stderr=subprocess.STDOUT, check=True)
    start = time.monotonic()
    with (work/'run.log').open('w') as stream:
        subprocess.run([str(binary)], cwd=work, env=env, stdout=stream,
                       stderr=subprocess.STDOUT, timeout=180, check=True)
    seconds = time.monotonic()-start
    rows = list(csv.DictReader((work/'exchange_probe.csv').open()))
    assert len(rows) == 144, f'Incomplete thermal grid: {len(rows)}'
    summary = {'seconds': seconds, 'threads': threads, 'thermal': {}}
    for mode, label in enumerate(('ideal', 'recombination', 'no_latent_energy', 'particle_composition')):
        selected = [row for row in rows if int(row['mode']) == mode]
        failures = sum(int(row['status']) != 0 for row in selected)
        energy = max(abs(float(row['energy_drift_relative'])) for row in selected)
        temperature = max(abs(float(row['T_relative_error'])) for row in selected)
        residual = max(abs(float(row['gas_residual_relative'])) for row in selected)
        summary['thermal'][label] = dict(cases=len(selected), failures=failures,
                                        max_energy_error=energy, max_temperature_error=temperature,
                                        max_gas_residual=residual,
                                        max_iterations=max(int(row['iterations']) for row in selected))
        assert failures == 0, (label, failures)
        assert energy < 1.e-8 and temperature < 1.e-8 and residual < 1.e-8, (label, energy, temperature, residual)
    transport = list(csv.DictReader((work/'transport_probe.csv').open()))
    assert len(transport) == 9, f'Incomplete transport grid: {len(transport)}'
    assert all(int(row['status']) == 0 for row in transport), transport
    summary['transport'] = {
        key: max(abs(float(row[key])) for row in transport)
        for key in ('energy_defect', 'gas_residual', 'radiation_residual')}
    assert max(summary['transport'].values()) < 2.e-8, summary['transport']
    failure_work = work/'failure'
    failure_work.mkdir(exist_ok=True)
    with (work/'failure.log').open('w') as stream:
        failure = subprocess.run([str(binary), 'fail'], cwd=failure_work, env=env,
                                 stdout=stream, stderr=subprocess.STDOUT, timeout=30)
    failure_text = (work/'failure.log').read_text(errors='replace')
    assert failure.returncode == 0, failure_text
    assert 'unfinished energies were not accepted' in failure_text, failure_text
    assert 'PASS: rejected EOS step preserves both energies' in failure_text, failure_text
    summary['failure_rejected'] = True
    (work/'summary.json').write_text(json.dumps(summary, indent=2)+'\n')
    print(json.dumps(summary, indent=2))
    print('PASS: native EOS-coupled radiation regression')


def main():
    repo = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--build', type=Path, default=repo/'build')
    parser.add_argument('--compiler', default='gfortran')
    parser.add_argument('--output', type=Path)
    parser.add_argument('--threads', type=int, default=2)
    args = parser.parse_args()
    _, hard = resource.getrlimit(resource.RLIMIT_STACK)
    resource.setrlimit(resource.RLIMIT_STACK, (hard, hard))
    if args.output:
        work = args.output.resolve()
        work.mkdir(parents=True, exist_ok=True)
        run_checks(repo, args.build.resolve(), args.compiler, work, args.threads)
    else:
        with tempfile.TemporaryDirectory(prefix='phantom-eos-radiation-') as tmp:
            run_checks(repo, args.build.resolve(), args.compiler, Path(tmp), args.threads)


if __name__ == '__main__':
    main()
