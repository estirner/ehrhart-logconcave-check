"""Tiny exact multivariate polynomials over Q (stdlib). Variables are indexed 0..nv-1."""
from fractions import Fraction as Fr
from math import factorial
def const(nv, c): return {(0,) * nv: Fr(c)} if c else {}
def var(nv, i):
    e = [0] * nv; e[i] = 1; return {tuple(e): Fr(1)}
def add(p, q, s=1):
    r = dict(p)
    for k, v in q.items():
        r[k] = r.get(k, 0) + s * v
        if r[k] == 0: del r[k]
    return r
def mul(p, q):
    r = {}
    for k1, v1 in p.items():
        for k2, v2 in q.items():
            k = tuple(x + y for x, y in zip(k1, k2)); r[k] = r.get(k, 0) + v1 * v2
    return {k: v for k, v in r.items() if v}
def scal(p, c): return {k: c * v for k, v in p.items() if c * v}
def binom_poly(nv, x, d):
    """C(x, d) as a polynomial, x a polynomial."""
    r = const(nv, 1)
    for k in range(d): r = mul(r, add(x, const(nv, k), -1))
    return scal(r, Fr(1, factorial(d)))
def gap_poly(hs, nv, ti, m0):
    """g(m0 + t) = E(m0+t)^2 - E(m0-1+t) E(m0+1+t), with E(x) = sum_i h_i C(x + d - i, d), d = len(hs) - 1.
    hs: polynomials (the h*-entries, hs[0] = 1); t is variable number ti among nv variables."""
    d = len(hs) - 1
    t = var(nv, ti)
    def E(shift):
        x = add(t, const(nv, shift))
        tot = {}
        for i, h in enumerate(hs):
            tot = add(tot, mul(h, binom_poly(nv, add(x, const(nv, d - i)), d)))
        return tot
    return add(mul(E(m0), E(m0)), mul(E(m0 - 1), E(m0 + 1)), -1)
