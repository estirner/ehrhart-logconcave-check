#!/usr/bin/env python3
"""Independent check of the counting formula E(k) = sum_b prod_i (1 + sum_j a_ij b_j) for Cayley sums of prisms:
build C(A) from its defining vertices only (conv of D_j x {v_j}), take the facet inequalities from scipy's ConvexHull,
and count lattice points of kC(A) in a bounding box. Needs numpy and scipy."""
import itertools, os, sys
import numpy as np
from scipy.spatial import ConvexHull
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from prisms import ehrhart, ferroni_P

def vertices(A):
    n, D = len(A), len(A[0])
    pts = set()
    for j in range(D):
        v = [0] * (D - 1)
        if j:
            v[j - 1] = 1
        for x in itertools.product(*[(0, A[i][j]) for i in range(n)]):
            pts.add(tuple(x) + tuple(v))
    return np.array(sorted(pts), dtype=float)

def brute(A, k):
    V = vertices(A)
    H = ConvexHull(V)
    eqs = np.unique(np.round(H.equations, 9), axis=0)  # qhull triangulates facets; keep distinct hyperplanes
    n, D = len(A), len(A[0])
    hi = [k * max(A[i]) for i in range(n)] + [k] * (D - 1)
    grids = np.meshgrid(*[np.arange(h + 1) for h in hi], indexing="ij")
    P = np.stack([g.ravel() for g in grids], axis=1).astype(float)
    ok = np.ones(len(P), dtype=bool)
    for row in eqs:                                    # normal . p + offset <= 0 on P, so on kP: normal . p + k offset <= 0
        ok &= P @ row[:-1] + k * row[-1] <= 1e-7
    return int(ok.sum()), len(eqs)

print("# crosscheck.py output\n")
cases = [([[2, 0, 1], [0, 3, 1], [1, 1, 0]], 3), ([[3, 1], [0, 2], [1, 0], [2, 2]], 3), ([[1, 2, 0, 1], [2, 0, 1, 1]], 3),
         ([[2, 1, 1], [1, 2, 1], [1, 1, 2], [3, 0, 1]], 2), (ferroni_P(1), 2)]
for A, K in cases:
    for k in range(1, K + 1):
        (b, nf), f = brute(A, k), ehrhart(A, k)
        assert b == f, (A, k, b, f)
        print(f"A = {A}, k = {k}: {b} lattice points from the convex hull ({nf} facets) = {f} from the formula")
print("\nAll counts agree.")
