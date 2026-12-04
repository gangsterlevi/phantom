#!/usr/bin/env python3
"""Compatibility launcher; smoothing diagnostics live in cee-analysis.

Preferred: cd RUN; cee-analysis --phase sim --analysis smoothing
Legacy: python diagnose_smoothing.py RUN --analysis-root /path/to/rad_binary
"""
import argparse
from pathlib import Path
import sys


def main(argv=None):
    parser = argparse.ArgumentParser(add_help=False)
    parser.add_argument('--analysis-root', type=Path, default=Path.home()/'rad_binary')
    args, remaining = parser.parse_known_args(argv)
    root = args.analysis_root.expanduser().resolve()
    if not (root/'analysis/evolution/smoothing.py').is_file():
        parser.error(f'Updated cee-analysis not found in {root}; set --analysis-root to its directory.')
    sys.path.insert(0, str(root))
    from analysis.evolution.smoothing import main as run_smoothing
    return run_smoothing(remaining)


if __name__ == '__main__':
    raise SystemExit(main())
