# check.py output

## 1. Ferroni's P_s = C(B_{s,s} + J), dimension 9

s = 1000: E(1) = 8096288256, E(2) = 82112599942290, E(3) = 1074277139082321920 (as printed in arXiv:2609.10513, proof of Thm 1.3)
E(1)E(3) - E(2)^2 = 1955178315558917866776927420 > 0 (as printed)
F(s) = E(1)E(3) - E(2)^2 is a polynomial of degree 9 with leading coefficient 8 (interpolated exactly, checked on s <= 59)
F(762 + u) has only positive coefficients in u, and F(s) <= 0 for 1 <= s <= 761.
So P_s violates log-concavity at m = 2 exactly for s >= 762 (other m are not examined for s <= 761).

## 2. Integer decomposition property of C(A)

A = [[2, 2, 1, 1], [2, 1, 2, 1], [2, 1, 1, 2], [1, 2, 1, 1], [1, 1, 2, 1], [1, 1, 1, 2]], k = 2: all 25002 lattice points of kC(A) split into k lattice points of C(A)
A = [[2, 2, 1, 1], [2, 1, 2, 1], [2, 1, 1, 2], [1, 2, 1, 1], [1, 1, 2, 1], [1, 1, 1, 2]], k = 3: all 326489 lattice points of kC(A) split into k lattice points of C(A)
A = [[2, 0, 1], [0, 3, 1], [1, 1, 0]], k = 2: all 117 lattice points of kC(A) split into k lattice points of C(A)
A = [[2, 0, 1], [0, 3, 1], [1, 1, 0]], k = 3: all 458 lattice points of kC(A) split into k lattice points of C(A)
A = [[2, 0, 1], [0, 3, 1], [1, 1, 0]], k = 4: all 1338 lattice points of kC(A) split into k lattice points of C(A)
A = [[3, 1], [0, 2], [1, 0], [2, 2]], k = 2: all 330 lattice points of kC(A) split into k lattice points of C(A)
A = [[3, 1], [0, 2], [1, 0], [2, 2]], k = 3: all 1400 lattice points of kC(A) split into k lattice points of C(A)
(The splitting is the proof in README.md; here it is run on these cases.)

## 3. Dimension <= 4: g(m) = E(m)^2 - E(m-1)E(m+1) >= 0 for all m >= 1

d = 3, h* = (1, a, b, c): each of the 5 coefficients of g(1+t) in t is an exact nonnegative combination of
  products of a, b, c, a-c and q = C(a+1,2) - b (cert_d3.json).
d = 4, h* = (1, a, b, c, e): each of the 7 coefficients of g(1+t) is an exact nonnegative combination of
  products of a, b, c, e, a-e, b-c and q = C(a+1,2) - b (cert_d4.json).
Hence g(1+t) >= 0 for every real t >= 0 whenever these quantities are >= 0, i.e. E is log-concave.
For d = 3 the certificates of t^1..t^4 do not use C(a+1,2) - b, and the t^0 coefficient is E(1)^2 - E(2).
So a lattice 3-polytope has a log-concave Ehrhart series if and only if E(2) <= E(1)^2.
Consistency: the 3-polytope of Ferroni-Higashitani Thm 5.8 (E(1) = 5, E(2) = 26) has h*_1 = 1, h*_2 = 12, so
  C(a+1,2) - b = -11 < 0 and E(1)^2 - E(2) = -1 < 0: it violates the hypothesis, as it must.
Test on 1382 actual IDP polytopes (every C(A) of dimension 3 or 4 with entries in {0,1,2}): h* recovered
  from E(0..d+3) fits all of them, satisfies h*_d <= h*_1, h*_3 <= h*_2 (d = 4) and h*_2 <= C(h*_1+1, 2), and
  E(m)^2 >= E(m-1)E(m+1) for 1 <= m <= 60.

## 4. Dimension 5: an h*-vector meeting the classical necessary conditions with non-log-concave E

h* = (1, 282, 3889, 115455, 0, 0), d = 5: E(1), E(2), E(3) = 288, 5602, 144767; E(2)^2 < E(1)E(3).
It is an O-sequence and satisfies h1 >= h5, the inequalities of Theorem 2.3 of arXiv:2307.10852 (the s = d family
is vacuous, as s = 3), a decreasing
second half, E(i)E(j) >= E(i+j) and E(k) <= C(E(1)+k-1, k). Whether an IDP polytope has this h*-vector is unknown;
the point is only that these inequalities cannot extend section 3 to dimension 5.

All checks passed.
