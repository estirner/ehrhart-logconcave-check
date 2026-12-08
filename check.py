#!/usr/bin/env python3
"""Standard-library checks for: Ferroni-Higashitani Conjecture 1.2 (arXiv:2307.10852) -- IDP lattice polytopes have a
log-concave sequence of Ehrhart evaluations E(0), E(1), E(2), ... -- disproved by Ferroni (arXiv:2609.10513, Thm 1.3).

1. Ferroni's counterexamples P_s: the printed values for s = 1000, and the exact range of s where they fail.
2. The integer decomposition property of every Cayley sum of prisms C(A), by an explicit decomposition (run on cases).
3. In dimension <= 4, a lattice polytope has a log-concave Ehrhart series iff E(2) <= E(1)^2; IDP implies this.
4. Dimension 5: the necessary conditions for IDP used here do not exclude a failure (an explicit h*-vector)."""
import os, sys
from fractions import Fraction as Fr
from math import comb
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from polyl import add, mul, scal, const, var, gap_poly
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

# E(k) is a sum of products of six factors, each linear in s, so deg_s E(k) <= 6 and deg_s F <= 12: interpolate on s = 0..12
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
say("\n## 3. Dimension <= 4: log-concave if and only if E(2) <= E(1)^2\n")
say("Write g(m) = E(m)^2 - E(m-1)E(m+1) and E(m) = sum_i h*_i C(m+d-i, d). Inequalities valid for every lattice")
say("d-polytope: h*_i >= 0; h*_d <= h*_1; for d = 4 also h*_3 <= h*_2 (Ferroni-Higashitani Thm 2.3, i = 2).")
one = lambda nv: const(nv, 1)
checks = []
# d = 1: h* = (1, a)                                  variables a, t
nv = 2; a = var(nv, 0)
checks.append((1, "h* = (1, a)", gap_poly([one(nv), a], nv, 1, 2)))
# d = 2: h* = (1, b + u, b)                           variables u, b, t   (h*_2 <= h*_1)
nv = 3; u, b = var(nv, 0), var(nv, 1)
checks.append((2, "h* = (1, b+u, b)", gap_poly([one(nv), add(b, u), b], nv, 2, 2)))
# d = 3: h* = (1, c + u, b, c)                        variables u, b, c, t (h*_3 <= h*_1)
nv = 4; u, b, c = var(nv, 0), var(nv, 1), var(nv, 2)
checks.append((3, "h* = (1, c+u, b, c)", gap_poly([one(nv), add(c, u), b, c], nv, 3, 2)))
# d = 4: h* = (1, e + u, c + v, c, e)                 variables u, v, c, e, t (h*_4 <= h*_1, h*_3 <= h*_2)
nv = 5; u, v, c, e = var(nv, 0), var(nv, 1), var(nv, 2), var(nv, 3)
checks.append((4, "h* = (1, e+u, c+v, c, e)", gap_poly([one(nv), add(e, u), add(c, v), c, e], nv, 4, 2)))
for d, form, g in checks:
    assert g and min(g.values()) > 0
    const_term = g.get((0,) * len(next(iter(g))), 0)
    assert const_term > 0
    say(f"d = {d}, {form} with all variables >= 0: g(2 + t) expands into {len(g)} monomials in these variables and t,")
    say(f"  every coefficient positive (constant term {const_term}).")
say("So g(m) > 0 for every integer m >= 2 and every lattice polytope of dimension 1 <= d <= 4. As E(0) = 1,")
say("g(1) = E(1)^2 - E(2). Hence, in dimension <= 4 (d = 0 is trivial): E is log-concave <=> E(2) <= E(1)^2.")
say("IDP implies E(2) <= C(E(1)+1, 2) <= E(1)^2, so the conjecture holds in dimension <= 4.")
# d = 2: g(1 + t) is positive too, so every lattice polygon has a log-concave Ehrhart series (FH Thm 5.9)
nv = 3; u, b = var(nv, 0), var(nv, 1)
g = gap_poly([one(nv), add(b, u), b], nv, 2, 1)
assert min(g.values()) > 0
say("d = 2: g(1 + t) also has only positive coefficients, so every lattice polygon is log-concave (FH Thm 5.9).")
# consistency with Ferroni-Higashitani Thm 5.8: a non-IDP 3-polytope with E(1) = 5, E(2) = 26 (values as printed there)
assert 5 ** 2 - 26 == -1
say("Consistency: the 3-polytope of FH Thm 5.8, whose series is not log-concave, has E(1) = 5, E(2) = 26 as printed")
say("  there, so E(1)^2 - E(2) = -1 < 0.")
# sharpness in dimension: FH Thm 5.5, a 5-polytope with h* = (1, 6, 6, 113) (as printed there)
h55 = [1, 6, 6, 113, 0, 0]
E55 = [sum(hi * comb(m + 5 - i, 5) for i, hi in enumerate(h55)) for m in range(4)]
assert E55 == [1, 12, 63, 331] and E55[2] <= E55[1] ** 2 and E55[2] ** 2 < E55[1] * E55[3]
say("Sharpness: the 5-polytope of FH Thm 5.5 has h* = (1, 6, 6, 113), so E(1), E(2), E(3) = 12, 63, 331 (as printed")
say("  there): E(2) <= E(1)^2 but E(2)^2 < E(1)E(3). So the criterion fails in dimension 5 (that polytope is not IDP:")
say("  6 = C(4,2) gives Macaulay bound C(5,3) = 10 < 113 for h*_3).")

# test the inputs on actual polytopes: all C(A) of dimension 3 and 4 with entries in {0, 1, 2}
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
            assert all(x >= 0 for x in h) and h[D] <= h[1] and Ev[2] <= Ev[1] ** 2
            if D == 4:
                assert h[3] <= h[2]
            EE = [sum(hi * comb(k + D - i, D) for i, hi in enumerate(h)) for k in range(62)]
            assert all(EE[m] ** 2 >= EE[m - 1] * EE[m + 1] for m in range(1, 61))
            tested += 1
say(f"Test on actual IDP polytopes: for all {tested} matrices A of dimension n + r in {{3, 4}} with entries in {{0,1,2}},")
say("  the h* recovered from E(0..d+3) fits, satisfies h*_d <= h*_1, h*_3 <= h*_2 (d = 4), E(2) <= E(1)^2, and")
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
assert all(Ev(i) * Ev(j) >= Ev(i + j) for i in range(1, 15) for j in range(1, 15))           # checked for i, j <= 14
assert all(Ev(k) <= comb(Ev(1) + k - 1, k) for k in range(1, 15))           # k-fold sums of lattice points
assert Ev(2) ** 2 < Ev(1) * Ev(3)
say(f"h* = {tuple(h)}, d = 5: E(1), E(2), E(3) = {Ev(1)}, {Ev(2)}, {Ev(3)}; E(2)^2 < E(1)E(3).")
say("It is an O-sequence (Macaulay, necessary for IDP), and satisfies h1 >= h5, the inequalities of Theorem 2.3 of")
say("arXiv:2307.10852 (the s = d family is vacuous, as s = 3), a decreasing second half, E(i)E(j) >= E(i+j) for")
say("i, j <= 14, and E(k) <= C(E(1)+k-1, k) for k <= 14. Whether an IDP polytope has this h*-vector is unknown; the")
say("point is only that these conditions cannot decide the conjecture in dimension 5.")
say("\nAll checks passed.")
print("\n".join(out))
