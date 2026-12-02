# Author: Anonymous. SPDX-License-Identifier: MIT
"""Deterministic triple quadrature and independent Gaussian-matrix checks.

Reproduce with Python 3, NumPy and SciPy; write JSON to a new --out-dir.
"""
from verification_support import VerificationRun, check
from pathlib import Path
import json
import math

import numpy as np
from scipy.special import roots_jacobi, roots_legendre


def evaluate_at_angle(t, p, skew, u, v):
    denominator = 1 + 2*p*(u+v) + 4*p**2*(1-t)*u*v
    a = (1+2*p*v*(1-t))/denominator
    b = (1+2*p*u*(1-t))/denominator
    c = math.sqrt(t)/denominator
    answer = np.sum(p*c,axis=-1)**2 + np.sum(p**2*(a*b+c**2),axis=-1)
    for i,j in zip(*np.nonzero(np.triu(skew,1))):
        answer += skew[i,j]**2 * (a[...,i]*b[...,j]+a[...,j]*b[...,i]-2*c[...,i]*c[...,j])
    return answer / np.sqrt(np.prod(denominator,axis=-1))


def quadrature(n, p, skew, order):
    x, weights = roots_legendre(order)
    x = (1+x)/2
    # Squaring x/(1-x) removes half-integer tails for odd real ranks.
    laplace_x = (x/(1-x))**2
    laplace_w = weights * x / (1-x)**3
    u, v = laplace_x[:,None,None], laplace_x[None,:,None]
    product_w = laplace_w[:,None]*laplace_w[None,:]
    y, angular_w = roots_jacobi(order,(n-3)/2,-.5)
    angular_w /= np.sum(angular_w)
    conditional_means = [np.sum(product_w*evaluate_at_angle(t,p,skew,u,v)) for t in (1+y)/2]
    return float(angular_w @ conditional_means)


def direct(n, omega, trials, rng):
    values = []
    r = len(omega)
    for start in range(0,trials,1000):
        count = min(trials-start,1000)
        intermediate = rng.standard_normal((count,r,n))
        matter = rng.standard_normal((count,n,2))
        y = intermediate @ matter
        gram = np.swapaxes(y,1,2) @ omega @ y
        values.extend(abs(gram[:,0,1])**2 / (gram[:,0,0].real*gram[:,1,1].real))
    return np.asarray(values)


def assemble(p, off_diagonals):
    d = np.zeros((len(p),len(p)))
    for i,j,value in off_diagonals:
        d[i,j],d[j,i] = value,-value
    return np.asarray(p), d


def main():
    run = VerificationRun(__file__)
    OUT = run.output
    seed = 2714412
    rng = np.random.default_rng(seed)
    # Preserve the manuscript's baseline separately from the larger validation.
    baseline_rng = np.random.default_rng(seed)
    cases = [
        ('flat real',5,[1/3]*3,[],.4271827540084863),
        ('nonuniform real',5,[.55,.22,.17,.06],[],None),
        ('real part of complex example',6,[.35,.30,.19,.16],[],None),
        ('complex mixed',6,[.35,.30,.19,.16],[(0,1,.22),(2,3,.10)],None),
        ('complex pure',6,[.5,.5],[(0,1,.5)],1.)
    ]
    rows = []
    for name,n,p,entries,known in cases:
        p, d = assemble(p,entries)
        omega = np.diag(p)+1j*d
        check(np.min(np.linalg.eigvalsh(omega))>=-1e-14, 'np.min(np.linalg.eigvalsh(omega))>=-1e-14')
        estimates = [quadrature(n,p,d,q) for q in (32,64,96)]
        baseline = direct(n,omega,120000,baseline_rng)
        baseline_mc = float(baseline.mean())
        baseline_se = float(baseline.std(ddof=1)/np.sqrt(baseline.size))
        check(abs(baseline_mc-estimates[-1]) < 4*baseline_se+2e-8,
              'baseline residual < 4*SE+2e-8')
        trial = direct(n,omega,1000000,rng)
        mc, se = float(trial.mean()),float(trial.std(ddof=1)/np.sqrt(trial.size))
        check(abs(mc-estimates[-1]) < 4*se+2e-8, 'abs(mc-estimates[-1]) < 4*se+2e-8')
        check(abs(estimates[-2]-estimates[-1]) < 2e-5, 'abs(estimates[-2]-estimates[-1]) < 2e-5')
        if known is not None:
            check(abs(estimates[-1]-known) < 2e-6, 'abs(estimates[-1]-known) < 2e-6')
        rows.append(dict(name=name,n=n,real_diagonal=p.tolist(),
                         imaginary_upper_triangle=entries,
                         laplace_orders=[32,64,96],quadrature=estimates,
                         known=known,trials=trial.size,simulated=mc,standard_error=se,
                         baseline=dict(trials=baseline.size,simulated=baseline_mc,
                                       standard_error=baseline_se)))
    text = json.dumps(dict(seed=seed,standard_error_multiplier=4,
                           absolute_tolerance=2e-8,cases=rows),indent=2,allow_nan=False)
    (OUT / 'general_observer_benchmarks.json').write_text(text+'\n')
    print(text)
    run.finish()


if __name__ == '__main__':
    main()
