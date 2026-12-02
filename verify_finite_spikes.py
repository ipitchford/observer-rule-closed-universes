"""Finite Gaussian examples and exact angle checks for the heavy-weight limit.

Author: Anonymous. SPDX-License-Identifier: MIT
These finite samples illustrate the limit; they do not prove convergence.
"""
from fractions import Fraction
import json
import numpy as np
from verification_support import VerificationRun, check
from verify_capacity import wishart_cholesky


def factor(rng, k, strengths):
    weights = np.asarray(strengths) / k
    check(weights.sum() < 1, 'Positive remaining probability mass')
    bulk = wishart_cholesky(rng, k, k**3)
    rows = rng.normal(size=(len(weights), k))
    return (1-weights.sum())*(bulk @ bulk.T) + (rows.T*weights) @ rows


def main():
    run = VerificationRun(__file__)
    rng = np.random.default_rng(2026120207)
    p_strengths, w_strengths = [1.5, .5], [1., .25]
    # Orthogonal limiting directions: exact rational eigenvalues and angle.
    limiting_eigenvalues = [Fraction(5, 2), Fraction(2), Fraction(3, 2), Fraction(5, 4)]
    M, m = max(limiting_eigenvalues), Fraction(1)
    overlap = ((M-m)/(M+m))**2
    check(overlap == Fraction(9, 49), 'Exact limiting worst probability')
    rows = []
    for k, trials in [(16, 200), (64, 120), (256, 60)]:
        samples = []
        max_angle_residual = 0.
        for _ in range(trials):
            wp = factor(rng, k, p_strengths)
            ww = factor(rng, k, w_strengths)
            vals, vecs = np.linalg.eigh(ww)
            root = (vecs*np.sqrt(vals)) @ vecs.T
            gram = root @ wp @ root
            vals, vecs = np.linalg.eigh(gram)
            lo, hi = vals[0], vals[-1]
            x = (vecs[:, 0]+vecs[:, -1])/np.sqrt(2)
            y = (vecs[:, 0]-vecs[:, -1])/np.sqrt(2)
            actual = float((x @ gram @ y)**2 / ((x @ gram @ x)*(y @ gram @ y)))
            predicted = ((hi-lo)/(hi+lo))**2
            check(lo > 0 and abs(x @ y) < 1e-12, 'Injective Gram and orthogonal witnesses')
            check(abs(actual-predicted) < 1e-12, 'Sharp angle identity for sampled matrix')
            max_angle_residual = max(max_angle_residual, abs(actual-predicted))
            samples.append([lo, hi, predicted])
        samples = np.asarray(samples)
        rows.append(dict(k=k, trials=trials, mean=samples.mean(axis=0).tolist(),
                         standard_errors=(samples.std(axis=0, ddof=1)/np.sqrt(trials)).tolist(),
                         max_angle_identity_residual=max_angle_residual))
    result = dict(seed=2026120207, p_strengths=p_strengths, w_strengths=w_strengths,
                  statistics=['minimum_eigenvalue', 'maximum_eigenvalue', 'worst_probability'],
                  limiting_distinguished_eigenvalues=list(map(str, limiting_eigenvalues)),
                  limiting_minimum='1', limiting_worst_probability=str(overlap),
                  samples=rows, assurance='Finite examples; asymptotic conclusion rests on the proof.')
    (run.output / 'finite_spike_benchmarks.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(result, indent=2))
    run.finish()


if __name__ == '__main__':
    main()
