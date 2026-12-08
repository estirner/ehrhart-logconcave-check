#!/usr/bin/env python3
"""Standard-library checks for: Ferroni-Higashitani Conjecture 1.2 (arXiv:2307.10852) -- IDP lattice polytopes have a
log-concave sequence of Ehrhart evaluations E(0), E(1), E(2), ... -- disproved by Ferroni (arXiv:2609.10513, Thm 1.3).

1. Ferroni's counterexamples P_s: the printed values for s = 1000, and the exact range of s where they fail.
2. The integer decomposition property of every Cayley sum of prisms C(A), by an explicit decomposition (run on cases).
3. New: the conjecture holds in dimension <= 4 (exact certificates in cert_d3.json, cert_d4.json); in dimension 3,
   log-concavity is equivalent to E(2) <= E(1)^2. Tested on all C(A) of dimension 3, 4 with entries <= 2.
4. New: the classical h*-inequalities cannot decide dimension 5 (an explicit h*-vector)."""
import json, os, sys
from fractions import Fraction as Fr
from math import comb
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from polyl import add, mul, scal, const, var, gap_coeffs
from prisms import ehrhart, ferroni_P, lattice_points, decompose

here = os.path.dirname(os.path.abspath(__file__))
out = []
say = out.append
say("# check.py output\n")

# ---------------------------------------------------------------- 1. Ferroni's P_s
say("## 1. Ferroni's P_s = C(B_{s,s} + J), dimension 9\n")
A = ferroni_P(1000)
E = [ehrhart(A, k) for k in range(4)]
assert E[1:] == [8096288256, 82112599942290, 1074277139082321920]
assert E[1] * E[3] - E[2] ** 2 == 1955178315558917866776927420
say(f"s = 1000: E(1) = {E[1]}, E(2) = {E[2]}, E(3) = {E[3]} (as printed in arXiv:2609.10513, proof of Thm 1.3)")
say(f"E(1)E(3) - E(2)^2 = {E[1] * E[3] - E[2] ** 2} > 0 (as printed)")

def F(s):
    A = ferroni_P(s)
    e = [ehrhart(A, k) for k in range(4)]
    return e[1] * e[3] - e[2] ** 2

# F is a polynomial in s of degree <= 12 (E(k) has degree <= 2k in s); interpolate exactly on s = 0..12
xs = list(range(13)); ys = [F(s) for s in xs]
coef = [Fr(0)] * 13                       # Newton form -> monomial coefficients
dd = [Fr(y) for y in ys]
for j in range(1, 13):
    for i in range(12, j - 1, -1):
        dd[i] = (dd[i] - dd[i - 1]) / (xs[i] - xs[i - j])
poly = [Fr(0)]
for i in range(12, -1, -1):              # Horner on Newton basis
    poly = [Fr(0)] + poly                 # multiply by s
    for t in range(len(poly) - 1):
        poly[t] -= xs[i] * poly[t + 1]
    poly[0] += dd[i]
while poly and poly[-1] == 0:
    poly.pop()
ev = lambda p, s: sum(c * s ** i for i, c in enumerate(p))
assert all(ev(poly, s) == F(s) for s in range(13, 60))
assert len(poly) - 1 == 9 and poly[-1] == 8 and all(c.denominator == 1 for c in poly)
def shift(p, c):                          # coefficients of p(c + u) in u
    q = list(p)
    for i in range(len(q)):
        for j in range(len(q) - 2, i - 1, -1):
            q[j] += c * q[j + 1]
    return q
assert all(x > 0 for x in shift(poly, 762))
assert all(F(s) <= 0 for s in range(1, 762))
say(f"F(s) = E(1)E(3) - E(2)^2 is a polynomial of degree 9 with leading coefficient 8 (interpolated exactly, checked on s <= 59)")
say("F(762 + u) has only positive coefficients in u, and F(s) <= 0 for 1 <= s <= 761.")
say("So P_s violates log-concavity at m = 2 exactly for s >= 762 (other m are not examined for s <= 761).")

# ---------------------------------------------------------------- 2. IDP of C(A)
say("\n## 2. Integer decomposition property of C(A)\n")
cases = [(ferroni_P(1), (2, 3)), ([[2, 0, 1], [0, 3, 1], [1, 1, 0]], (2, 3, 4)), ([[3, 1], [0, 2], [1, 0], [2, 2]], (2, 3))]
for A, ks in cases:
    for k in ks:
        npts = 0
        for x, b in lattice_points(A, k):
            parts = decompose(A, x, b)
            assert len(parts) == k
            assert all(0 <= p[i] <= A[i][j] for j, p in parts for i in range(len(A)))
            assert tuple(sum(p[i] for _, p in parts) for i in range(len(A))) == tuple(x)
            assert tuple(sum(1 for j, _ in parts if j == jj) for jj in range(len(A[0]))) == tuple(b)
            npts += 1
        assert npts == ehrhart(A, k)
        say(f"A = {A}, k = {k}: all {npts} lattice points of kC(A) split into k lattice points of C(A)")
say("(The splitting is the proof in README.md; here it is run on these cases.)")

# ---------------------------------------------------------------- 3. dimension <= 4
say("\n## 3. Dimension <= 4: g(m) = E(m)^2 - E(m-1)E(m+1) >= 0 for all m >= 1\n")
def check_cert(d, fname, names):
    nv = d + 1
    V = lambda i: var(nv, i)
    one = const(nv, 1)
    a, b = V(0), V(1)
    sl = {'1': one, 'a': a, 'b': b}
    if d == 3:
        c = V(2); sl.update({'c': c, 'a-c': add(a, c, -1)})
    else:
        c, e = V(2), V(3); sl.update({'c': c, 'e': e, 'a-e': add(a, e, -1), 'b-c': add(b, c, -1)})
    q = add(scal(add(mul(a, a), a), Fr(1, 2)), b, -1)
    cert = json.load(open(os.path.join(here, fname)))
    gc = gap_coeffs(d)
    assert sorted(int(k) for k in cert) == sorted(gc)
    for k, terms in cert.items():
        tot = {}
        for name, lam in terms.items():
            lam = Fr(lam)
            assert lam > 0
            term = q if name == 'q' else mul(sl[name.split('*')[0]], sl[name.split('*')[1]])
            tot = add(tot, scal(term, lam))
        assert tot == gc[int(k)], (d, k)
    return len(cert)
n3 = check_cert(3, "cert_d3.json", None)
n4 = check_cert(4, "cert_d4.json", None)
say(f"d = 3, h* = (1, a, b, c): each of the {n3} coefficients of g(1+t) in t is an exact nonnegative combination of")
say("  products of a, b, c, a-c and q = C(a+1,2) - b (cert_d3.json).")
say(f"d = 4, h* = (1, a, b, c, e): each of the {n4} coefficients of g(1+t) is an exact nonnegative combination of")
say("  products of a, b, c, e, a-e, b-c and q = C(a+1,2) - b (cert_d4.json).")
say("Hence g(1+t) >= 0 for every real t >= 0 whenever these quantities are >= 0, i.e. E is log-concave.")

# d = 3: only the t^0 coefficient needs C(a+1,2) - b >= 0, and that coefficient is E(1)^2 - E(2) itself
c3 = json.load(open(os.path.join(here, "cert_d3.json")))
assert all('q' not in c3[k] for k in c3 if k != "0")
nv = 4; a3, b3 = var(nv, 0), var(nv, 1)
E1 = add(const(nv, 4), a3); E2 = add(add(const(nv, 10), scal(a3, 4)), b3)       # E(1) = 4 + a, E(2) = 10 + 4a + b
assert gap_coeffs(3)[0] == add(mul(E1, E1), E2, -1)
say("For d = 3 the certificates of t^1..t^4 do not use C(a+1,2) - b, and the t^0 coefficient is E(1)^2 - E(2).")
say("So a lattice 3-polytope has a log-concave Ehrhart series if and only if E(2) <= E(1)^2.")
# consistency with Ferroni-Higashitani Thm 5.8: a non-IDP 3-polytope with E(1) = 5, E(2) = 26 (values as printed there)
a58, b58 = 5 - 4, 26 - 4 * 5 + 6                                                # h*_1 = E(1) - 4, h*_2 = E(2) - 4E(1) + 6
assert (a58, b58) == (1, 12) and comb(a58 + 1, 2) - b58 == -11 and 5 ** 2 - 26 == -1
say("Consistency: the 3-polytope of Ferroni-Higashitani Thm 5.8 (E(1) = 5, E(2) = 26) has h*_1 = 1, h*_2 = 12, so")
say("  C(a+1,2) - b = -11 < 0 and E(1)^2 - E(2) = -1 < 0: it violates the hypothesis, as it must.")

# test the theorem's inputs on actual polytopes: all C(A) of dimension 3 and 4 with entries in {0, 1, 2}
import itertools
def hstar(Ev, D):
    return [sum((-1) ** j * comb(D + 1, j) * Ev[i - j] for j in range(i + 1)) for i in range(D + 1)]
tested = 0
for D in (3, 4):
    for n in range(1, D + 1):
        cols = D - n + 1
        rows = [r for r in itertools.product(range(3), repeat=cols) if any(r)]
        for A in itertools.product(rows, repeat=n):
            A = [list(r) for r in A]
            Ev = [ehrhart(A, k) for k in range(D + 4)]
            h = hstar(Ev, D)
            assert all(sum(hi * comb(k + D - i, D) for i, hi in enumerate(h)) == Ev[k] for k in range(D + 4))
            assert all(x >= 0 for x in h) and h[D] <= h[1] and h[2] <= comb(h[1] + 1, 2)
            if D == 4:
                assert h[3] <= h[2]
            EE = [sum(hi * comb(k + D - i, D) for i, hi in enumerate(h)) for k in range(62)]
            assert all(EE[m] ** 2 >= EE[m - 1] * EE[m + 1] for m in range(1, 61))
            tested += 1
say(f"Test on {tested} actual IDP polytopes (every C(A) of dimension 3 or 4 with entries in {{0,1,2}}): h* recovered")
say("  from E(0..d+3) fits all of them, satisfies h*_d <= h*_1, h*_3 <= h*_2 (d = 4) and h*_2 <= C(h*_1+1, 2), and")
say("  E(m)^2 >= E(m-1)E(m+1) for 1 <= m <= 60.")

# ---------------------------------------------------------------- 4. dimension 5: the inequalities do not suffice
say("\n## 4. Dimension 5: an h*-vector meeting the classical necessary conditions with non-log-concave E\n")
def mac(a, i):
    if a == 0:
        return 0
    res, k = 0, i
    while a > 0 and k > 0:
        n = k
        while comb(n + 1, k) <= a:
            n += 1
        a -= comb(n, k); res += comb(n + 1, k + 1); k -= 1
    return res
h = [1, 282, 3889, 115455, 0, 0]; d = 5; s = 3
Ev = lambda m: sum(hi * comb(m + d - i, d) for i, hi in enumerate(h) if m + d - i >= d)
assert all(x >= 0 for x in h)
assert all(h[i + 1] <= mac(h[i], i) for i in range(1, d))                   # O-sequence (Macaulay)
assert h[3] == mac(h[2], 2)                                                 # even maximal growth
assert h[1] >= h[d]                                                         # h1 >= hd (interior points)
assert all(sum(h[2:i + 1]) >= sum(h[d - i + 1:d]) for i in range(2, d // 2 + 1))      # Thm 2.3, first bullet
assert all(sum(h[0:i + 1]) <= sum(h[s - i:s + 1]) for i in range(0, s // 2 + 1))      # Stanley
assert all(h[0] + h[1] <= sum(h[max(i - (d - s), 0):i + 1]) for i in range(1, d))     # Stapledon (s <= d-1)
assert all(h[i] >= h[i + 1] for i in range((d + 1) // 2, d))                # second half decreasing
assert all(Ev(i) * Ev(j) >= Ev(i + j) for i in range(1, 15) for j in range(1, 15))
assert all(Ev(k) <= comb(Ev(1) + k - 1, k) for k in range(1, 15))           # k-fold sums of lattice points
assert Ev(2) ** 2 < Ev(1) * Ev(3)
say(f"h* = {tuple(h)}, d = 5: E(1), E(2), E(3) = {Ev(1)}, {Ev(2)}, {Ev(3)}; E(2)^2 < E(1)E(3).")
say("It is an O-sequence and satisfies h1 >= h5, the inequalities of Theorem 2.3 of arXiv:2307.10852 (the s = d family")
say("is vacuous, as s = 3), a decreasing")
say("second half, E(i)E(j) >= E(i+j) and E(k) <= C(E(1)+k-1, k). Whether an IDP polytope has this h*-vector is unknown;")
say("the point is only that these inequalities cannot extend section 3 to dimension 5.")
say("\nAll checks passed.")
print("\n".join(out))
