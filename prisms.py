"""Cayley sums C(A) of rectangular prisms (Ferroni, arXiv:2609.10513, Section 2), standard library only.

For A = (a_ij) in Z_{>=0}^{n x (d+1)} with no zero row, D_j = prod_i [0, a_ij] and
C(A) = conv( union_j D_j x {v_j} ) in R^{n+d}, v_0 = 0, v_j = e_j.
Since a weighted Minkowski sum of coordinate boxes is a box,
    C(A) = {(x, y) : y in Delta_d, 0 <= x_i <= sum_j a_ij lambda_j(y)},
so the lattice points of k C(A) are counted by
    E(k) = sum over compositions b_0 + ... + b_d = k of prod_i (1 + sum_j a_ij b_j)."""


def compositions(k, parts):
    if parts == 1:
        yield (k,)
        return
    for x in range(k + 1):
        for rest in compositions(k - x, parts - 1):
            yield (x,) + rest


def ehrhart(A, k):
    total = 0
    for b in compositions(k, len(A[0])):
        p = 1
        for row in A:
            p *= 1 + sum(a * bj for a, bj in zip(row, b))
        total += p
    return total


def ferroni_P(s):
    """P_s = C(B_{s,s} + J), Section 5 of arXiv:2609.10513: rows s(e_0 + e_i) + 1 and s e_i + 1, i = 1, 2, 3."""
    B = [(1, 1, 0, 0), (1, 0, 1, 0), (1, 0, 0, 1), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]
    return [[s * x + 1 for x in row] for row in B]


def lattice_points(A, k):
    """All lattice points (x, b) of k C(A), with the base point given by its composition b of k."""
    import itertools
    for b in compositions(k, len(A[0])):
        sides = [sum(a * bj for a, bj in zip(row, b)) for row in A]
        for x in itertools.product(*[range(L + 1) for L in sides]):
            yield x, b


def decompose(A, x, b):
    """Write the lattice point (x, b) of k C(A) as a sum of k lattice points of C(A), each in a layer D_j x {v_j}:
    take b_j copies of the vertex v_j, and split every coordinate x_i greedily into parts 0 <= x_i^(t) <= a_{i,j(t)}."""
    layers = [j for j, bj in enumerate(b) for _ in range(bj)]
    parts = [[0] * len(A) for _ in layers]
    for i, row in enumerate(A):
        rest = x[i]
        for t, j in enumerate(layers):
            take = min(rest, row[j])
            parts[t][i] = take
            rest -= take
        assert rest == 0
    return list(zip(layers, parts))
