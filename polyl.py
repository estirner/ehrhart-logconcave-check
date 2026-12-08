"""Tiny exact multivariate polynomials over Q (stdlib). Variables are indexed 0..nv-1."""
from fractions import Fraction as Fr
from math import comb
def P(nv, d=None):
    return {} if d is None else {k: Fr(v) for k, v in d.items() if v}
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
    return scal(r, Fr(1, comb(d, d) * __import__('math').factorial(d)))
def gap_coeffs(d):
    """Variables: h_1..h_d (indices 0..d-1) and t (index d). Returns {k: coefficient of t^k} of
    g(1+t) = E(1+t)^2 - E(t)E(2+t), E(x) = sum_i h_i C(x+d-i, d), h_0 = 1."""
    nv = d + 1
    t = var(nv, d)
    hs = [const(nv, 1)] + [var(nv, i) for i in range(d)]
    def E(shift):
        x = add(t, const(nv, shift))
        tot = {}
        for i, h in enumerate(hs):
            tot = add(tot, mul(h, binom_poly(nv, add(x, const(nv, d - i)), d)))
        return tot
    g = add(mul(E(1), E(1)), mul(E(0), E(2)), -1)
    out = {}
    for k, v in g.items():
        tk = k[d]; mono = k[:d] + (0,)
        out.setdefault(tk, {})[mono] = out.get(tk, {}).get(mono, 0) + v
    return out
