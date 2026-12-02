# Author: Anonymous. SPDX-License-Identifier: MIT
"""Algebraic checks of the labelled topology rule and the thermal trace map."""
from verification_support import VerificationRun, check
from fractions import Fraction
from functools import cache
from pathlib import Path
import json
import numpy as np

@cache
def pairings(labels):
    if not labels:
        return 1
    return sum(pairings(labels[1:i] + labels[i + 1:])
               for i in range(1, len(labels)) if labels[0] == labels[i])

def partitions(seq):
    if not seq:
        yield []
        return
    for blocks in partitions(seq[1:]):
        yield [[seq[0]]] + blocks
        for k, block in enumerate(blocks):
            yield blocks[:k] + [[seq[0]] + block] + blocks[k+1:]

def surface_moment(labels, x):
    """Connected weight from Euler characteristic; odd blocks pair to zero."""
    total = Fraction()
    for blocks in partitions(labels):
        product = Fraction(1)
        for block in blocks:
            count = pairings(tuple(i for i, _ in block)) * pairings(tuple(j for _, j in block))
            if not count:
                product = 0
                break
            product *= count * x**(len(block)//2-1) / (1-x)
        total += product
    return total

def check_surfaces():
    x = Fraction(1, 2)
    h = 1/(1-x)
    weights = [Fraction(1,3), Fraction(2,3)]
    s2 = sum(w*w for w in weights)
    cycle = surface_moment(((0,0),(0,1),(1,1),(1,0)), x)
    check(cycle == x*h, 'cycle == x*h')
    raw = Fraction()
    norm_product = Fraction()
    for a, wa in enumerate(weights):
        for b, wb in enumerate(weights):
            raw += wa*wb*surface_moment(((a,0),(a,1),(b,0),(b,1)), x)
            norm_product += wa*wb*surface_moment(((a,0),(a,0),(b,1),(b,1)), x)
    check(raw == h*h*s2 + x*h*(1+2*s2), 'raw == h*h*s2 + x*h*(1+2*s2)')
    check(norm_product == h*h + x*h*(1+2*s2), 'norm_product == h*h + x*h*(1+2*s2)')
    # The univariate moment generating function is independently differentiated.
    import sympy as sp
    s = sp.symbols("s")
    qs = sp.Rational(x.numerator, x.denominator)
    lam = 1/(qs*(1-qs))
    mgf = sp.exp(lam*((1-qs*s*s)**sp.Rational(-1,2) - 1))
    terms = sp.series(mgf, s, 0, 9).removeO()
    repeated = {}
    for order in (2,4,6,8):
        value = surface_moment(((0,0),)*order, x)
        exact = sp.factorial(order)*terms.coeff(s,order)
        check(value == Fraction(int(exact.p), int(exact.q)), 'value == Fraction(int(exact.p), int(exact.q))')
        repeated[order] = str(value)
    return {"x":str(x),"cycle":str(cycle),"squared_cross":str(raw),
            "norm_product":str(norm_product),"equal_label_moments":repeated}

def check_thermal():
    rng = np.random.default_rng(1822)
    energies = np.array([0., .4, 1.2, 1.9])
    d = len(energies)
    basis, indices = [], []
    for j in range(d):
        t = np.zeros((d,d),complex)
        t[j,j] = 1
        basis.append(t)
        indices.append((j,j))
        for k in range(j):
            for phase in (1.,1j):
                t = np.zeros((d,d),complex)
                t[j,k], t[k,j] = phase/np.sqrt(2), np.conj(phase)/np.sqrt(2)
                basis.append(t)
                indices.append((j,k))
    basis=np.asarray(basis)
    check(np.allclose(np.einsum("aij,bji->ab",basis,basis), np.eye(d*d)), 'np.allclose(np.einsum("aij,bji->ab",basis,basis), np.eye(d*d))')
    a = rng.normal(size=(5,d*d))
    b = rng.normal(size=(3,d*d))
    x, y = np.einsum("al,ljk->ajk",a,basis), np.einsum("il,ljk->ijk",b,basis)
    errors={}
    for beta in (0,1.6,8):
        h = np.exp(-beta*energies/2)
        z0 = np.einsum("j,ajk,k,ikj->ai",h,x,h,y)
        c = np.array([h[j]*h[k] for j,k in indices])
        z1 = (a*c) @ b.T
        check(np.allclose(z0, z1, rtol=1e-7, atol=1e-12), 'thermal trace equality')
        errors[beta] = float(np.max(abs(z0-z1)))
    return errors

if __name__ == "__main__":
    run = VerificationRun(__file__)
    OUT = run.output
    result = {"surface":check_surfaces(),"thermal_trace_max_errors":check_thermal()}
    output = json.dumps(result, indent=2)
    (OUT / "surface_and_thermal.json").write_text(output+"\n")
    print(output)
    run.finish()
