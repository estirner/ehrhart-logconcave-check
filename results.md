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

## 3. Dimension <= 4: log-concave if and only if E(2) <= E(1)^2

Write g(m) = E(m)^2 - E(m-1)E(m+1) and E(m) = sum_i h*_i C(m+d-i, d). Inequalities valid for every lattice
d-polytope: h*_i >= 0; h*_d <= h*_1; for d = 4 also h*_3 <= h*_2 (Ferroni-Higashitani Thm 2.3, i = 2).
d = 1, h* = (1, a) with all variables >= 0: g(2 + t) expands into 3 monomials in these variables and t,
  every coefficient positive (constant term 1).
d = 2, h* = (1, b+u, b) with all variables >= 0: g(2 + t) expands into 18 monomials in these variables and t,
  every coefficient positive (constant term 6).
d = 3, h* = (1, c+u, b, c) with all variables >= 0: g(2 + t) expands into 50 monomials in these variables and t,
  every coefficient positive (constant term 20).
d = 4, h* = (1, e+u, c+v, c, e) with all variables >= 0: g(2 + t) expands into 104 monomials in these variables and t,
  every coefficient positive (constant term 50).
So g(m) > 0 for every integer m >= 2 and every lattice polytope of dimension 1 <= d <= 4. As E(0) = 1,
g(1) = E(1)^2 - E(2). Hence, in dimension <= 4 (d = 0 is trivial): E is log-concave <=> E(2) <= E(1)^2.
IDP implies E(2) <= C(E(1)+1, 2) <= E(1)^2, so the conjecture holds in dimension <= 4.
d = 2: g(1 + t) also has only positive coefficients, so every lattice polygon is log-concave (FH Thm 5.9).
Consistency: the 3-polytope of FH Thm 5.8, whose series is not log-concave, has E(1) = 5, E(2) = 26 as printed
  there, so E(1)^2 - E(2) = -1 < 0.
Sharpness: the 5-polytope of FH Thm 5.5 has h* = (1, 6, 6, 113), so E(1), E(2), E(3) = 12, 63, 331 (as printed
  there): E(2) <= E(1)^2 but E(2)^2 < E(1)E(3). So the criterion fails in dimension 5 (that polytope is not IDP:
  6 = C(4,2) gives Macaulay bound C(5,3) = 10 < 113 for h*_3).
Test on actual IDP polytopes: for all 1382 matrices A of dimension n + r in {3, 4} with entries in {0,1,2},
  the h* recovered from E(0..d+3) fits, satisfies h*_d <= h*_1, h*_3 <= h*_2 (d = 4), E(2) <= E(1)^2, and
  E(m)^2 >= E(m-1)E(m+1) for 1 <= m <= 60.

## 4. Dimension 5: an h*-vector meeting the classical necessary conditions with non-log-concave E

h* = (1, 282, 3889, 115455, 0, 0), d = 5: E(1), E(2), E(3) = 288, 5602, 144767; E(2)^2 < E(1)E(3).
It is an O-sequence (Macaulay, necessary for IDP), and satisfies h1 >= h5, the inequalities of Theorem 2.3 of
arXiv:2307.10852 (the s = d family is vacuous, as s = 3), a decreasing second half, E(i)E(j) >= E(i+j) for
i, j <= 14, and E(k) <= C(E(1)+k-1, k) for k <= 14. Whether an IDP polytope has this h*-vector is unknown; the
point is only that these conditions cannot decide the conjecture in dimension 5.

All checks passed.
