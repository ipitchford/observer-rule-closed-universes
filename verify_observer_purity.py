# Author: Anonymous. SPDX-License-Identifier: MIT
"""Verify the trace-normalised reference purity and determinant moments."""
from verification_support import VerificationRun, check
from pathlib import Path
import json
import math

import mpmath as mp
import numpy as np


def moment(r, n, u):
    if min(r, n) == 1:
        return 0.
    u = mp.mpf(u)
    factor = mp.mpf(r-1)/(r-1+u) * (n-1)/(n-1+u)
    ans = factor * mp.hyper([u/2, (u+1)/2, 1], [(r+1+u)/2,(n+1+u)/2], 1)
    return float(ans)


def sample(r, n, m, trials, rng):
    purity, determinant, overlap, radial = [], [], [], []
    for start in range(0, trials, 500):
        b = min(trials-start, 500)
        left = rng.standard_normal((b, r, n))
        right = rng.standard_normal((b, n, m))
        y = left @ right
        k = np.swapaxes(y,1,2) @ y
        rho = k / np.trace(k, axis1=1, axis2=2)[:,None,None]
        purity.extend(np.sum(rho*rho, axis=(1,2)))
        if m == 2:
            determinant.extend(2*np.sqrt(np.maximum(np.linalg.det(rho), 0)))
            overlap.extend(k[:,0,1]**2 / (k[:,0,0]*k[:,1,1]))
        else:
            ell = np.linalg.svd(left,compute_uv=False)**2
            v = ell*rng.chisquare(m, size=ell.shape)
            weights = v / v.sum(axis=1)[:,None]
            radial.extend(1/m+(1-1/m)*np.sum(weights**2, axis=1))
    return tuple(map(np.asarray,(purity,determinant,overlap,radial)))


def stats(x):
    return dict(mean=float(np.mean(x)), se=float(np.std(x,ddof=1)/math.sqrt(len(x))))


def main():
    run = VerificationRun(__file__)
    OUT = run.output
    mp.mp.dps = 30
    rng = np.random.default_rng(5727)
    results = []
    for r,n,m in [(2,2,2),(3,5,2),(6,3,2),(1,5,2),(5,1,2),(4,6,4)]:
        purity,det,overlap,radial = sample(r,n,m,50000,rng)
        row = dict(r=r,n=n,m=m,trials=len(purity),empirical_purity=stats(purity))
        if m == 2:
            exact2 = 1-moment(r,n,2)/2
            row['predicted_purity'] = exact2
            check(abs(exact2-purity.mean()) < 6*stats(purity)['se']+1e-13, "abs(exact2-purity.mean()) < 6*stats(purity)['se']+1e-13")
            if min(r,n)>1:
                row['determinant_moments'] = []
                for u in [.5,1,2,3]:
                    ans = moment(r,n,u)
                    empirical = stats(det**u)
                    row['determinant_moments'].append(dict(u=u,numerical_formula_value=ans, **empirical))
                    check(abs(ans-empirical['mean']) < 6*empirical['se'], "abs(ans-empirical['mean']) < 6*empirical['se']")
                identity = stats(1-overlap-det)
                row['orientation_identity_residual'] = identity
                check(abs(identity['mean']) < 6*identity['se'], "abs(identity['mean']) < 6*identity['se']")
        else:
            row['radial_purity'] = stats(radial)
            correction = stats(purity-radial)
            check(abs(correction['mean']) < 6*correction['se'], "abs(correction['mean']) < 6*correction['se']")
        results.append(row)
    output = json.dumps(dict(seed=5727,results=results),indent=2, allow_nan=False)
    (OUT / 'purity_benchmarks.json').write_text(output+'\n')
    print(output)
    run.finish()


if __name__=='__main__':
    main()
