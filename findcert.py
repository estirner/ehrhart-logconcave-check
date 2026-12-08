#!/usr/bin/env python3
"""Finds the certificates in cert_d3.json / cert_d4.json with an LP (scipy), then rounds and verifies them exactly.
Usage: python3 -I findcert.py 3   (or 4). check.py verifies the stored certificates with the standard library."""
import sys, itertools, json
sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
from polyl import *
import numpy as np
from scipy.optimize import linprog
d = int(sys.argv[1])
nv = d + 1
V = lambda i: var(nv, i)
one = const(nv, 1)
if d == 3:   # a=h1, b=h2, c=h3 ; region 0<=c<=a, b>=0 (b <= C(a+1,2) only needed for t^0)
    a, b, c = V(0), V(1), V(2)
    slacks = {'1': one, 'a': a, 'b': b, 'c': c, 'a-c': add(a, c, -1)}
    q = add(scal(add(mul(a, a), a), Fr(1, 2)), b, -1)
else:        # a,b,c,e = h1..h4 ; region 0<=e<=a, 0<=c<=b<=C(a+1,2)
    a, b, c, e = V(0), V(1), V(2), V(3)
    slacks = {'1': one, 'a': a, 'b': b, 'c': c, 'e': e, 'a-e': add(a, e, -1), 'b-c': add(b, c, -1)}
    q = add(scal(add(mul(a, a), a), Fr(1, 2)), b, -1)
names = list(slacks)
terms = {}
for x, y in itertools.combinations_with_replacement(names, 2):
    terms[x + '*' + y] = mul(slacks[x], slacks[y])
terms['q'] = q
gc = gap_coeffs(d)
certs = {}
for k in sorted(gc):
    target = gc[k]
    monos = sorted(set(target) | set(m for p in terms.values() for m in p))
    tn = list(terms)
    Aeq = np.array([[float(terms[n].get(m, 0)) for n in tn] for m in monos])
    beq = np.array([float(target.get(m, 0)) for m in monos])
    res = linprog(np.ones(len(tn)), A_eq=Aeq, b_eq=beq, bounds=[(0, None)] * len(tn), method='highs')
    ok = None
    if res.status == 0:
        for D in (1, 2, 4, 8, 12, 16, 24, 48, 72, 144, 288, 576, 1152, 10**6):
            lam = [Fr(v).limit_denominator(D) for v in res.x]
            if min(lam) < 0: continue
            tot = {}
            for l, n in zip(lam, tn):
                if l: tot = add(tot, scal(terms[n], l))
            if tot == target:
                ok = {n: str(l) for l, n in zip(lam, tn) if l}; break
    certs[k] = ok
    print('t^%d' % k, 'certificate' if ok else 'NONE (status %d)' % res.status, ok if ok and len(str(ok)) < 400 else '')
json.dump({str(k): v for k, v in certs.items()}, open('cert_d%d.json' % d, 'w'), indent=1)
