#!/usr/bin/env python3
"""Compare accepted implicit energy residuals with a native Phantom .ev budget.

Enable radiation_diagnostics=T, then supply the matching stdout and .ev file.
The bound measures direct algebraic defects on this trajectory; it does not
bound the difference between two nonlinear trajectories after re-running.
"""
import argparse
import json
import math
from pathlib import Path
import re


FIELDS = ('time', 'dt', 'substeps', 'delta', 'gas_work', 'diffusion',
          'radiation_work', 'residual', 'absolute_residual', 'scale')


def read_budgets(path):
    rows = []
    for line in path.read_text(errors='replace').splitlines():
        if not line.startswith('radiation_budget:'):
            continue
        values = [float(value.replace('D', 'E')) for value in line.split(' scale ', 1)[1].split()]
        if len(values) != len(FIELDS):
            raise ValueError('Incomplete radiation budget line')
        row = dict(zip(FIELDS, values))
        if not all(math.isfinite(value) for value in values) or row['dt'] <= 0 or row['substeps'] < 1:
            raise ValueError('Invalid or non-finite radiation budget')
        if row['absolute_residual'] < abs(row['residual'])-1.e-12*row['scale']:
            raise ValueError('Absolute residual is smaller than the signed residual')
        rows.append(row)
    if not rows:
        raise ValueError('No radiation_budget records; enable radiation_diagnostics=T')
    return rows


def read_energies(path):
    lines = path.read_text().splitlines()
    header = next(line for line in lines if line.startswith('#') and '[01' in line)
    names = [name.strip() for name in re.findall(r'\[\s*\d+\s+([^\]]+)\]', header)]
    energy_name = 'etot_acct' if 'etot_acct' in names else 'etot'
    time_col, energy_col = names.index('time'), names.index(energy_name)
    rows = []
    for line in lines:
        if not line.strip() or line.startswith('#'):
            continue
        values = line.split()
        rows.append((float(values[time_col]), float(values[energy_col])))
    return rows, energy_name


def summarize(budgets, energies, energy_name):
    # Match exactly the interval sampled by the native energy file. Reject
    # incomplete logging instead of calling a partial sum a complete bound.
    start, end = energies[0][0], energies[-1][0]
    if end <= start:
        raise ValueError('Need at least two increasing energy measurements')
    atol = max(1.e-8, 1.e-9*max(abs(start), abs(end)))  # native .ev times have limited printed precision
    selected = [row for row in budgets if start+atol < row['time'] <= end+atol]
    if not selected:
        raise ValueError('Energy and radiation intervals do not overlap')
    elapsed = sum(row['dt'] for row in selected)
    if abs(elapsed-(end-start)) > max(atol, 1.e-6*(end-start)):
        raise ValueError('Radiation logging does not cover the full energy interval')
    cursor = start
    for row in selected:
        if abs(row['time']-row['dt']-cursor) > atol:
            raise ValueError('Gap, overlap or reordered radiation intervals')
        cursor = row['time']
    if abs(cursor-end) > atol:
        raise ValueError('Radiation logging does not reach the final energy measurement')
    delta = energies[-1][1]-energies[0][1]
    signed = sum(row['residual'] for row in selected)
    bound = sum(row['absolute_residual'] for row in selected)
    ratio = bound/abs(delta) if delta else None
    return {
        'energy_column': energy_name, 'start': start, 'end': end,
        'accepted_intervals': len(selected), 'max_substeps': max(row['substeps'] for row in selected),
        'energy_change_code': delta, 'solver_residual_code': signed,
        'solver_absolute_bound_code': bound,
        'solver_bound_over_observed_change': ratio,
        'diffusion_sum_code': sum(row['diffusion'] for row in selected),
        'gas_work_code': sum(row['gas_work'] for row in selected),
        'radiation_work_code': sum(row['radiation_work'] for row in selected),
        'change_minus_solver_residual_code': delta-signed,
        'interpretation': ('No resolved total-energy change; inspect the absolute bound and energy-output precision.'
                           if ratio is None else
                           'Direct thermal-solver defects account for at most 1% of this measured change.'
                           if ratio is not None and ratio < 0.01 else
                           'Thermal-solver defects are not excluded; inspect residuals and tighten the solve.'),
        'scope': 'Direct algebraic energy defects on this trajectory; excludes differences between re-run trajectories.',
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stdout', type=Path)
    parser.add_argument('evfile', type=Path)
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    energies, name = read_energies(args.evfile)
    result = summarize(read_budgets(args.stdout), energies, name)
    text = json.dumps(result, indent=2)+'\n'
    if args.output:
        args.output.write_text(text)
    print(text, end='')


if __name__ == '__main__':
    main()
