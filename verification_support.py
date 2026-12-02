"""Shared output and check accounting for the observer-rule reproductions.

Author: Anonymous. SPDX-License-Identifier: MIT
"""
import argparse
import hashlib
import importlib.metadata
import json
from pathlib import Path
import resource
import sys

_checks = 0


def check(condition, description):
    """An explicit check that remains active under Python -O."""
    global _checks
    _checks += 1
    if not condition:
        raise AssertionError(description)


class VerificationRun:
    def __init__(self, source):
        self.source = Path(source).resolve()
        parser = argparse.ArgumentParser(description=self.source.stem)
        parser.add_argument('--out-dir', type=Path, required=True,
                            help='New directory; existing directories are refused.')
        self.output = parser.parse_args().out_dir.resolve()
        self.output.mkdir(parents=True, exist_ok=False)

    def finish(self):
        check(_checks > 0, 'No checks were executed')
        digest = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
        versions = {}
        for package in ('numpy', 'scipy', 'matplotlib', 'mpmath', 'sympy'):
            try:
                versions[package] = importlib.metadata.version(package)
            except importlib.metadata.PackageNotFoundError:
                pass
        receipt = {
            'author': 'Anonymous', 'script': self.source.name, 'status': 'passed',
            'checks_executed': _checks, 'python': sys.version,
            'optimization_level': sys.flags.optimize, 'packages': versions,
            'command_arguments': sys.argv[1:],
            'source_sha256': {p.name: digest(p) for p in sorted(self.source.parent.glob('*.py'))},
            'output_sha256': {p.name: digest(p) for p in sorted(self.output.iterdir()) if p.is_file()},
            'peak_rss_platform_units': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            'assurance': 'Finite checks and numerical evidence; not a proof certificate.'
        }
        (self.output / 'receipt.json').write_text(json.dumps(receipt, indent=2) + '\n')

