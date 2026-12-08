#!/usr/bin/env python3
"""Large-s behaviour of E_{C(sB+J)}(k) for 0/1 patterns B (n rows, D = r+1 columns, no zero row; dim C(B) = n + r).
Row i contributes the factor 1 + k + s*(sum_j B_ij b_j). Hence deg_s E(k) = f(k) := max over compositions b of k
of #rows hit by supp(b), and the leading coefficient is L(k) = sum over b attaining f(k) of
prod_{hit rows} (sum_j B_ij b_j) * (1+k)^(#unhit rows). C(sB+J) fails log-concavity at m for all large s if
f(m-1)+f(m+1) > 2f(m), or if equality holds and L(m-1)L(m+1) > L(m)^2. Second-order ties are reported."""
import itertools, sys
def comps(k, parts):
    if parts == 1: yield (k,); return
    for x in range(k + 1):
        for r in comps(k - x, parts - 1): yield (x,) + r
def fl(rows, D, k):
    n = len(rows); best = -1; L = 0
    for b in comps(k, D):
        hit = [sum(r[j] * b[j] for j in range(D)) for r in rows]
        c = sum(1 for h in hit if h)
        if c > best: best, L = c, 0
        if c == best:
            p = 1
            for h in hit: p *= h if h else (1 + k)
            L += p
    return best, L
def analyse(rows, D):
    FL = [(0, 1)] + [fl(rows, D, k) for k in range(1, D + 2)]
    fails, ties = [], []
    for m in range(1, D + 1):
        (f0, L0), (f1, L1), (f2, L2) = FL[m - 1], FL[m], FL[m + 1]
        if f0 + f2 > 2 * f1 or (f0 + f2 == 2 * f1 and L0 * L2 > L1 * L1): fails.append(m)
        elif f0 + f2 == 2 * f1 and L0 * L2 == L1 * L1: ties.append(m)
    return fails, ties, FL
if __name__ == "__main__":
    maxdim = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    print("# patterns.py output" + chr(10))
    ferroni = ((1, 1, 0, 0), (1, 0, 1, 0), (1, 0, 0, 1), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1))
    fails, ties, FL = analyse(ferroni, 4)
    print(f"Ferroni's pattern B_(1,1) (dimension 9): f = {[x for x, _ in FL]}, asymptotic failure at m = {fails}")
    found = {}; nties = 0; count = 0
    for D in range(1, maxdim + 2):
        rowtypes = [r for r in itertools.product((0, 1), repeat=D) if any(r)]
        for n in range(1, maxdim - D + 2):
            for rows in itertools.combinations_with_replacement(rowtypes, n):
                count += 1
                fails, ties, FL = analyse(rows, D)
                if ties:
                    nties += 1
                    print(f"second-order tie (undecided): rows {rows} at m = {ties}")
                if fails:
                    found.setdefault(n + D - 1, []).append((rows, fails))
    print(f"0/1 patterns B (up to row order) with dim C(B) = n + r <= {maxdim}: {count}")
    print(f"patterns with an undecided second-order tie: {nties}")
    print(f"patterns where C(sB+J) fails log-concavity at some m <= r+1 for all large s: {sum(len(v) for v in found.values())}")
    for dim in sorted(found):
        print(f"  dimension {dim}: {len(found[dim])}, e.g. {found[dim][0]}")
