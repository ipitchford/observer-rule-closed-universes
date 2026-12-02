# Author: Anonymous. SPDX-License-Identifier: MIT
"""Independent finite enumeration from the stated surface rule.

No manuscript verification script is imported. Boundary labels are ordered pairs
(observer, matter); partitions are connected surface components. For each block
count all pairings of equal labels separately for the two species.
"""
from verification_support import VerificationRun, check
from fractions import Fraction
from collections import defaultdict
import json
import sympy as sp

run = VerificationRun(__file__)

def partitions(items):
    if not items:
        yield ()
        return
    first, *tail = items
    for rest in partitions(tail):
        yield ((first,),) + rest
        for j in range(len(rest)):
            yield rest[:j] + ((first,) + rest[j],) + rest[j+1:]

def pairings(labels):
    if not labels:
        return 1
    return sum(pairings(labels[1:j] + labels[j+1:])
               for j in range(1, len(labels)) if labels[j] == labels[0])

def count(labels):
    out = defaultdict(int)
    for part in partitions(list(range(len(labels)))):
        mult = 1
        for block in part:
            for species in (0, 1):
                mult *= pairings([labels[i][species] for i in block])
        if mult:
            out[tuple(sorted(map(len, part)))] += mult
    return dict(out)

cycle = count([(0,0), (0,1), (1,1), (1,0)])
check(cycle == {(4,): 1}, 'cycle == {(4,): 1}')
p = [Fraction(1,3), Fraction(2,3)]
off, norms = defaultdict(Fraction), defaultdict(Fraction)
for a in range(2):
    for b in range(2):
        for key, c in count([(a,0),(a,1),(b,0),(b,1)]).items():
            off[key] += p[a]*p[b]*c
        for key, c in count([(a,0),(a,0),(b,1),(b,1)]).items():
            norms[key] += p[a]*p[b]*c
s2 = sum(q*q for q in p)
check(dict(off) == {(2,2): s2, (4,): 1+2*s2}, 'dict(off) == {(2,2): s2, (4,): 1+2*s2}')
check(dict(norms) == {(2,2): Fraction(1), (4,): 1+2*s2}, 'dict(norms) == {(2,2): Fraction(1), (4,): 1+2*s2}')
x = Fraction(1,2)
h = 1/(1-x)
correct = x*h
printed = h*h*x*(1+x)
check((correct, printed) == (1,3), '(correct, printed) == (1,3)')
result = {
    'scope': 'finite labelled four-boundary partitions; no all-order numerical claim',
    'cycle_components': {str(k):v for k,v in cycle.items()},
    'weights': list(map(str,p)), 'purity':str(s2),
    'offdiagonal_coefficients': {str(k):str(v) for k,v in off.items()},
    'norm_product_coefficients': {str(k):str(v) for k,v in norms.items()},
    'connected_genus_series_coefficients_x1_to_x6': [1]*6,
    'printed_huz_connected_series_coefficients_x1_to_x6': [2*j-1 for j in range(1,7)],
    'at_x_one_half_connected_weight': str(correct),
    'at_x_one_half_printed_weight': str(printed),
    'status':'PASS'
}

z = sp.symbols('x')
connected = z/(1-z)
printed = z*(1+z)/(1-z)**2
check(sp.cancel(connected*(1-z)**2-z*(1-z)) == 0, 'all-genus normalized coefficient')
check(sp.cancel(printed-connected-2*z*z/(1-z)**2) == 0, 'published discrepancy')
result['symbolic_connected_weight'] = str(connected)
result['symbolic_printed_minus_connected'] = str(sp.factor(printed-connected))
result['connected_genus_series_coefficients_x1_to_x6'] = [
    int(sp.series(connected, z, 0, 7).removeO().coeff(z, j)) for j in range(1, 7)]
result['printed_huz_connected_series_coefficients_x1_to_x6'] = [
    int(sp.series(printed, z, 0, 7).removeO().coeff(z, j)) for j in range(1, 7)]
check(result['connected_genus_series_coefficients_x1_to_x6'] == [1]*6, 'Connected genus coefficients')
check(result['printed_huz_connected_series_coefficients_x1_to_x6'] == [1,3,5,7,9,11], 'Printed genus coefficients')
(run.output / 'four_boundary_exact.json').write_text(json.dumps(result, indent=2)+'\n')
run.finish()
print(json.dumps(result, indent=2))
