# Author: Anonymous. SPDX-License-Identifier: MIT
"""Reproduce the finite-rank overlap benchmarks and figure.

Run with Python 3.11+, NumPy, SciPy, and Matplotlib. The output files are
written in the new directory supplied with --out-dir. No network connection or external data is needed.
"""
from verification_support import VerificationRun, check
from functools import lru_cache
from pathlib import Path
import json
import math

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import quad
from scipy.special import betaln, hyp2f1
from scipy.stats import poisson


SEED = 49119373
QUADRATURE_DIAGNOSTICS = []


@lru_cache(maxsize=None)
def sector_mean(r, n):
    """Positive 3F2 series with an explicit remainder bound for r,n >= 2."""
    if min(r, n) == 1:
        return 1.0
    if r == n == 2:
        return math.log(2)
    a, b = 1 + r / 2, 1 + n / 2
    k = 0
    term = 1.0
    total = 1.0
    while True:
        js = np.arange(k, k + 128, dtype=np.float64)
        block = term * np.cumprod((js + 1) * (js + .5) / ((js + a) * (js + b)))
        total += np.sum(block)
        term = block[-1]
        k += len(block)
        # h_{k+j} <= h_k (k+1)^2/(k+j+1)^2, sum by integral.
        if term * (k + 1) < 2e-13:
            break
    return 1 - (1 - 1/r) * (1 - 1/n) * total


def density_integral(r, n, power=0, stop=1.):
    """Check the displayed density in the supplied rank order, without sorting."""
    if min(r, n) < 2:
        raise ValueError("Rank one has an atom at q=1, no continuous density.")
    c = (r + n) / 2
    log_scale = betaln(.5, c - .5) - betaln(.5, (n - 1) / 2) - betaln(.5, (r - 1) / 2)

    def transformed(theta):
        # q = sin(theta)^2 removes both algebraic endpoint singularities.
        s, z = math.sin(theta), math.cos(theta)
        q = min(s*s, np.nextafter(1., 0.))
        return 2 * math.exp(log_scale) * s**(2*power) * z**(r-2) * hyp2f1(r/2, r/2, c, q)

    value, estimated_error = quad(transformed, 0, math.asin(math.sqrt(stop)), epsabs=2e-10, epsrel=2e-10)
    QUADRATURE_DIAGNOSTICS.append(dict(r=r, n=n, power=power, stop=stop,
                                      estimated_absolute_error=estimated_error))
    return value


def simulate(r, n, sample_count, rng):
    """Draw full random matrices and two independent matter vectors in each trial."""
    parts = []
    for start in range(0, sample_count, 1500):
        count = min(1500, sample_count - start)
        g = rng.standard_normal((count, r, n))
        v = rng.standard_normal((count, n, 2))
        y = g @ v
        uv = np.sum(y[:, :, 0] * y[:, :, 1], axis=1)
        norm = np.sum(y*y, axis=1)
        parts.append(uv**2 / (norm[:, 0] * norm[:, 1]))
    return np.concatenate(parts)


def poisson_values(lam):
    denom = -math.expm1(-lam)
    limit = int(poisson.isf(5e-15, lam))
    ns = np.arange(1, limit + 1)
    mass = poisson.pmf(ns, lam) / denom
    check(poisson.sf(limit, lam) / denom < 1e-13, 'poisson.sf(limit, lam) / denom < 1e-13')
    return ns, mass


def main():
    run = VerificationRun(__file__)
    OUT = run.output
    rng = np.random.default_rng(SEED)
    results = []
    for r, n in [(1, 6), (5, 1), (2, 2), (2, 3), (3, 5), (6, 3), (8, 8)]:
        samples = simulate(r, n, 70000, rng)
        prediction = sector_mean(r, n)
        empirical = samples.mean()
        se = samples.std(ddof=1) / math.sqrt(len(samples))
        item = dict(r=r, n=n, trials=len(samples), numerical_formula_value=prediction,
                    empirical_mean=empirical, standard_error=se)
        check(abs(empirical - prediction) < max(6*se, 1e-13), 'abs(empirical - prediction) < max(6*se, 1e-13)')
        if min(r, n) > 1:
            item['density_mass'] = density_integral(r, n)
            item['density_mean'] = density_integral(r, n, power=1)
            item['density_mean_swapped'] = density_integral(n, r, power=1)
            cdf = density_integral(r, n, stop=.50)
            freq = np.mean(samples <= .50)
            item['analytic_cdf_at_half'] = cdf
            item['empirical_cdf_at_half'] = freq
            check(abs(item['density_mean'] - prediction) < 2e-9, "abs(item['density_mean'] - prediction) < 2e-9")
            check(abs(item['density_mean_swapped'] - item['density_mean']) < 2e-9,
                  'Unsorted density exchange symmetry')
            check(abs(item['density_mass'] - 1) < 2e-9, "abs(item['density_mass'] - 1) < 2e-9")
            check(abs(freq - cdf) < 6*math.sqrt(cdf*(1-cdf)/len(samples)), 'abs(freq - cdf) < 6*math.sqrt(cdf*(1-cdf)/len(samples))')
        results.append(item)

    figure, ax = plt.subplots(figsize=(6.65, 3.65), layout='constrained')
    ranks = np.unique(np.round(np.geomspace(1, 256, 58)).astype(int))
    colours = ['#713B6A', '#AC581A', '#007971']
    mixture = []
    for lam, colour in zip((4,10,32), colours):
        ns, mass = poisson_values(lam)
        floors = np.sum(mass / ns)
        means = [float(np.dot(mass,[sector_mean(int(r),int(n)) for n in ns])) for r in ranks]
        ax.loglog(ranks, means, color=colour, label=fr'$\lambda={lam}$', linewidth=2.25)
        ax.axhline(floors, color=colour, linestyle=(0,(3,3)), linewidth=1.05)
        mixture.append(dict(poisson_mean=lam, zero_sector=math.exp(-lam),
                            conditional_atom_at_one=lam/math.expm1(lam),
                            infinite_rank_floor=floors, rank_256_mean=means[-1]))
    ax.set(xlabel='Observer rank $r$', ylabel='Mean squared overlap', xlim=(1,256), ylim=(.025,1.15))
    ticks = [1,2,4,8,16,32,64,128,256]
    ax.set_xticks(ticks, labels=[str(x) for x in ticks])
    ax.set_yticks([.03,.05,.1,.2,.5,1], labels=['0.03','0.05','0.1','0.2','0.5','1'])
    ax.minorticks_off()
    ax.grid(axis='y',color='#CECAC4',linewidth=.55)
    ax.spines[['right','top']].set_visible(False)
    ax.legend(frameon=False, loc='upper right', ncol=3, columnspacing=.9)
    figure.savefig(OUT / 'overlap_floor.pdf', metadata={'CreationDate': None})
    figure.savefig(OUT / 'overlap_floor.png', dpi=160)
    data = dict(seed=SEED, sector_benchmarks=results, conditioned_poisson=mixture,
                quadrature_diagnostics=QUADRATURE_DIAGNOSTICS,
                numerical_assurance='Floating-point evaluation, not interval-certified digits.')
    (OUT / 'overlap_benchmarks.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
    print(json.dumps(data,indent=2))
    run.finish()


if __name__ == '__main__':
    main()
