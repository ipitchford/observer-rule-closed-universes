"""Small analytic identities and numerical constants quoted in the manuscript.

Author: Anonymous. SPDX-License-Identifier: MIT
"""
import json
import mpmath as mp
import sympy as sp
from verification_support import VerificationRun, check
from verify_observer_purity import moment


def main():
    run = VerificationRun(__file__)
    mp.mp.dps = 50
    h = sp.symbols('h', positive=True)
    R = h**4
    a = (1+sp.sqrt((R-1)*(R/h**2-1)))/R
    purity_residual = sp.simplify(a*a+(1-a)**2/(R-1)-1/h**2)
    check(purity_residual == 0, 'Two spectra have exactly equal purity')
    check(sp.limit(h*a, h, sp.oo) == 1, 'Heavy-weight scaling')
    real_mean = 1/(sp.sqrt(sp.Rational(4, 5))+sp.sqrt(sp.Rational(1, 5)))**2
    complex_mean = sp.Rational(9, 25)+sp.Rational(16, 25)/2
    check(sp.simplify(real_mean-sp.Rational(5, 9)) == 0, 'Real-spectrum mean')
    check(complex_mean == sp.Rational(17, 25), 'Complex orientation mean')
    # A separate polar integral evaluates the anisotropic direction moment.
    u = mp.quad(lambda t: 4*mp.cos(t)**2/(4*mp.cos(t)**2+mp.sin(t)**2),
                [0, mp.pi/2])*2/mp.pi
    check(abs(u*u+(1-u)**2-mp.mpf(5)/9) < mp.mpf('1e-40'), 'Polar integral')
    lam = mp.mpf(4)
    floor = (mp.ei(lam)-mp.euler-mp.log(lam))/mp.expm1(lam)
    sum_floor = mp.fsum(lam**n/(n*mp.factorial(n)) for n in range(1, 160))/mp.expm1(lam)
    check(abs(floor-sum_floor) < mp.mpf('1e-45'), 'Poisson sum and Ei evaluation')
    purity22 = 1-moment(2, 2, 2)/2
    check(abs(purity22-float(mp.catalan)) < 2e-15, 'Purity and Catalan benchmark')
    result = dict(equal_purity_symbolic_residual=str(purity_residual),
                  heavy_weight_limit='1', same_purity_worst_probability='1/9',
                  real_orientation_mean='5/9', complex_orientation_mean='17/25',
                  complex_orientation_decimal='0.68', polar_integral_mean=float(u*u+(1-u)**2),
                  poisson_mean=4, infinite_observer_floor=str(floor),
                  reciprocal_poisson_mean='1/4', norm_weighted_floor='1/5',
                  rank2_sector2_overlap=str(mp.log(2)),
                  rank2_sector3_overlap=str(2*(1-mp.log(2))),
                  rank2_sector2_reference_purity=str(mp.catalan),
                  renyi_tail_bound='2**(-J)/(J+1)',
                  assurance='Symbolic identities and floating-point constants, not interval certification.')
    (run.output/'analytic_benchmarks.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(result, indent=2))
    run.finish()


if __name__ == '__main__':
    main()
