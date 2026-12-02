"""Compare regenerated scientific outputs with the shipped files.

Author: Anonymous. SPDX-License-Identifier: MIT

usage: python -I -B compare_outputs.py RUN_DIR [--exact]

RUN_DIR is a new directory written by run_checks.py. The eight JSON/CSV result
files are compared with the copies shipped beside this program. Structure,
keys, strings, integers and booleans must match exactly. With --exact every
file, including overlap_floor.pdf, must also be byte-identical (used for the
recorded macOS environment). Without --exact, floating-point numbers may differ
by at most 1e-9 * max(1, |shipped|, |new|), to absorb platform roundoff, and the
regenerated figure is only required to exist and be a PDF. This tolerance is far
below every Monte Carlo standard error and quadrature tolerance in the programs.
Failures raise explicitly, so the comparison also holds under python -O.
"""
import csv
import json
import math
import sys
from pathlib import Path

RESULTS = {
    'verify_observer_overlap': ['overlap_benchmarks.json', 'overlap_floor.pdf'],
    'verify_general_observer': ['general_observer_benchmarks.json'],
    'verify_observer_purity': ['purity_benchmarks.json'],
    'verify_capacity': ['capacity_simulation.csv'],
    'verify_surface_and_thermal': ['surface_and_thermal.json'],
    'verify_four_boundary': ['four_boundary_exact.json'],
    'verify_finite_spikes': ['finite_spike_benchmarks.json'],
    'verify_analytic_benchmarks': ['analytic_benchmarks.json'],
}
REL = 1e-9


class Mismatch(Exception):
    pass


def same(a, b, where):
    if isinstance(a, bool) or isinstance(b, bool) or a is None or b is None:
        if a is not b:
            raise Mismatch(where)
    elif isinstance(a, int) and isinstance(b, int):
        if a != b:
            raise Mismatch(where)
    elif isinstance(a, (int, float)) and isinstance(b, (int, float)):
        if not (math.isfinite(a) and math.isfinite(b)):
            if not (a == b or (math.isnan(a) and math.isnan(b))):
                raise Mismatch(where)
        elif abs(a - b) > REL * max(1.0, abs(a), abs(b)):
            raise Mismatch(f'{where}: {a!r} vs {b!r}')
    elif isinstance(a, dict) and isinstance(b, dict):
        if list(a) != list(b):
            raise Mismatch(f'{where}: keys differ')
        for k in a:
            same(a[k], b[k], f'{where}.{k}')
    elif isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            raise Mismatch(f'{where}: lengths differ')
        for i, (x, y) in enumerate(zip(a, b)):
            same(x, y, f'{where}[{i}]')
    elif type(a) is not type(b) or a != b:
        raise Mismatch(where)


def cell(v):
    try:
        return int(v)
    except ValueError:
        try:
            return float(v)
        except ValueError:
            return v


def main():
    run = Path(sys.argv[1])
    exact = '--exact' in sys.argv[2:]
    package = Path(__file__).resolve().parent
    rows = []
    for program, files in RESULTS.items():
        for name in files:
            new, old = run / program / name, package / name
            if not new.is_file():
                raise Mismatch(f'missing {new}')
            identical = new.read_bytes() == old.read_bytes()
            if exact and not identical:
                raise Mismatch(f'{name}: bytes differ')
            if name.endswith('.json'):
                same(json.loads(old.read_text()), json.loads(new.read_text()), name)
            elif name.endswith('.csv'):
                a = [[cell(v) for v in r] for r in csv.reader(old.read_text().splitlines())]
                b = [[cell(v) for v in r] for r in csv.reader(new.read_text().splitlines())]
                same(a, b, name)
            elif not new.read_bytes().startswith(b'%PDF-'):
                raise Mismatch(f'{name}: not a PDF')
            rows.append(f'{name}: {"byte-identical" if identical else "within tolerance"}')
    print('\n'.join(rows))
    print(('PASS exact' if exact else f'PASS (floats within {REL:g} relative)'), len(rows), 'files')


if __name__ == '__main__':
    try:
        main()
    except Mismatch as error:
        sys.exit(f'Check failed: {error}')
