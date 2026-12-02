"""Run the finite checks sequentially in fresh directories.

Author: Anonymous. SPDX-License-Identifier: MIT
"""
import argparse
import json
import os
from pathlib import Path
import subprocess
import sys
import time

SCRIPTS = ['verify_observer_overlap.py', 'verify_general_observer.py',
           'verify_observer_purity.py', 'verify_capacity.py',
           'verify_surface_and_thermal.py', 'verify_four_boundary.py',
           'verify_finite_spikes.py', 'verify_analytic_benchmarks.py']

# The explicit source path also permits running this driver with python -I.
CHILD = '''import os, resource, runpy, sys, threading
from pathlib import Path
script = Path(sys.argv[1]).resolve()
sys.path.insert(0, str(script.parent))
sys.argv = sys.argv[1:]
stop = threading.Event()
limit = 5500000000 if sys.platform == 'darwin' else 5500000000 // 1024
def monitor():
    while not stop.wait(0.05):
        if resource.getrusage(resource.RUSAGE_SELF).ru_maxrss > limit:
            os._exit(90)
threading.Thread(target=monitor, daemon=True).start()
try:
    runpy.run_path(str(script), run_name='__main__')
finally:
    stop.set()
'''


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out-dir', type=Path, required=True)
    args = parser.parse_args()
    output = args.out_dir.resolve()
    output.mkdir(parents=True, exist_ok=False)
    source = Path(__file__).resolve().parent
    env = os.environ.copy()
    for name in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS',
                 'VECLIB_MAXIMUM_THREADS', 'NUMEXPR_NUM_THREADS'):
        env[name] = '1'
    env['MPLCONFIGDIR'] = str(output / 'matplotlib-cache')
    rows = []
    for name in SCRIPTS:
        command = [sys.executable, '-I', '-B'] + ['-O'] * sys.flags.optimize
        command += ['-c', CHILD, str(source / name), '--out-dir', str(output / Path(name).stem)]
        start = time.monotonic()
        with (output / (name + '.log')).open('w') as log:
            result = subprocess.run(command, env=env, stdout=log, stderr=subprocess.STDOUT)
        row = dict(script=name, exit_code=result.returncode, seconds=time.monotonic()-start)
        rows.append(row)
        print(json.dumps(row), flush=True)
        (output / 'run-summary.json').write_text(json.dumps(rows, indent=2) + '\n')
        if result.returncode:
            raise RuntimeError('Check failed; see ' + str(output / (name + '.log')))


if __name__ == '__main__':
    main()
