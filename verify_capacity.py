# Author: Anonymous. SPDX-License-Identifier: MIT
"""Finite-size check of the equal-purity example in the uniform-capacity theorem.

Run with one BLAS thread for efficient small matrix multiplications:
OPENBLAS_NUM_THREADS=1 python verify_capacity.py
The Bartlett decomposition draws exactly from the relevant Wishart laws.
"""
from verification_support import VerificationRun, check
import csv
from pathlib import Path
import numpy as np


def wishart_cholesky(rng, k, degrees):
    """Lower Cholesky factor of a Gaussian sample covariance (divisor degrees)."""
    factor = np.tril(rng.normal(size=(k, k)), k=-1)
    np.fill_diagonal(factor, np.sqrt(rng.chisquare(degrees - np.arange(k))))
    return factor / np.sqrt(degrees)


def sample(rng, h):
    """Paired draws share a topology factor; the two observer draws are independent."""
    n, records = h**3, h**4
    spike = (1 + np.sqrt(float(records - 1) * (records / h**2 - 1))) / records
    check(abs(spike**2 + (1 - spike)**2 / (records - 1) - 1 / h**2) < 1e-14, 'abs(spike**2 + (1 - spike)**2 / (records - 1) - 1 / h**2) < 1e-14')
    sector = wishart_cholesky(rng, h, n)
    flat = wishart_cholesky(rng, h, h**2)
    bulk = wishart_cholesky(rng, h, records - 1)
    g = rng.normal(size=h)
    observers = (flat @ flat.T, (1 - spike) * (bulk @ bulk.T) + spike * np.outer(g, g))
    for weights in observers:
        eigenvalues = np.linalg.eigvalsh(sector.T @ weights @ sector)
        lo, hi = eigenvalues[[0, -1]]
        yield [lo, hi, ((hi - lo) / (hi + lo))**2]


def main():
    run = VerificationRun(__file__)
    OUT = run.output
    rng = np.random.default_rng(20261202)
    output = OUT / 'capacity_simulation.csv'
    with output.open('w', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(['k', 'runs', 'spectrum', 'median_min', 'median_max',
                         'median_max_orthogonal_probability', 'q10_probability', 'q90_probability'])
        for h, runs in [(4, 400), (16, 400), (64, 200), (256, 100)]:
            samples = np.array([list(sample(rng, h)) for _ in range(runs)])
            for j, name in enumerate(['flat', 'spiked']):
                medians = np.median(samples[:, j, :], axis=0)
                lower, upper = np.quantile(samples[:, j, 2], [0.1, 0.9])
                writer.writerow([h, runs, name, *medians, lower, upper])
    print(output.read_text(), end='')
    run.finish()


if __name__ == '__main__':
    main()
