"""Exact checks for the tree simplices and the eight-dimensional simplex.

1. For N = n+1 leaves, build the tree simplex S_T (balanced split at every node), invert its
   vertex matrix in exact rationals (independent of the recursion in the paper), and check
   max lambda_i = 1, min lambda_i = 2 h_i - 1 over the cube, and xi(S_T) = N + 1 - N/ceil(N/2).
2. For odd n <= 13, check at every vertex x of Q_n that min_i lambda_i(x) = (1-n)/(n+1),
   i.e. every vertex of the cube lies on the boundary of nS.
3. Print t_v for N = 6.
4. Monte Carlo estimate of the volume fraction cut off by each facet for n = 5, 7.
5. The eight-dimensional product simplex: min of each barycentric coordinate over
   [0,1]^2 x [-1,1]^3 x [-1,1]^3 and xi = 225/28.
Standard library only.
"""
from fractions import Fraction as F
from itertools import product
import random


def build_tree(leaves):
    """Nested tuples; balanced split (floor, ceil)."""
    if len(leaves) == 1:
        return leaves[0]
    k = len(leaves) // 2
    return (build_tree(leaves[:k]), build_tree(leaves[k:]))


def leaves_of(t):
    return [t] if not isinstance(t, tuple) else leaves_of(t[0]) + leaves_of(t[1])


def internal_nodes(t, out):
    if isinstance(t, tuple):
        out.append(t)
        internal_nodes(t[0], out)
        internal_nodes(t[1], out)
    return out


def tree_simplex(N):
    L, d = N // 2, N - N // 2
    root = (build_tree(list(range(L))), build_tree(list(range(L, N))))
    h = [F(1, 2 * L)] * L + [F(1, 2 * d)] * d
    nodes = internal_nodes(root, [])
    P = [[None] * len(nodes) for _ in range(N)]
    tvals = []
    for j, v in enumerate(nodes):
        lm, lp = leaves_of(v[0]), leaves_of(v[1])
        wm, wp = sum(h[i] for i in lm), sum(h[i] for i in lp)
        t = F(0) if v is root else (wp - wm) / (1 - wm - wp)
        tvals.append((len(lm), len(lp), t))
        for i in range(N):
            P[i][j] = F(1) if i in lm else F(-1) if i in lp else t
    return P, h, tvals


def solve(A, B):
    """Solve A X = B exactly (A square), Gauss-Jordan."""
    n = len(A)
    M = [A[i][:] + B[i][:] for i in range(n)]
    for c in range(n):
        p = next(r for r in range(c, n) if M[r][c] != 0)
        M[c], M[p] = M[p], M[c]
        pv = M[c][c]
        M[c] = [x / pv for x in M[c]]
        for r in range(n):
            if r != c and M[r][c] != 0:
                f = M[r][c]
                M[r] = [a - f * b for a, b in zip(M[r], M[c])]
    return [row[n:] for row in M]


def bary(P):
    """Rows of the result: lambda_i = coef[i][0] + sum_j coef[i][1+j] x_j."""
    N = len(P)
    # lambda(x) = M^{-1} (1, x), where M has columns (1, p_i)
    M = [[F(1)] * N] + [[P[i][j] for i in range(N)] for j in range(N - 1)]
    I = [[F(int(r == c)) for c in range(N)] for r in range(N)]
    Minv = solve(M, I)
    return Minv  # row i: coefficients of (1, x_1..x_n)


def box_min_max(row, lo, hi):
    c0, a = row[0], row[1:]
    mn = c0 + sum(min(x * l, x * u) for x, l, u in zip(a, lo, hi))
    mx = c0 + sum(max(x * l, x * u) for x, l, u in zip(a, lo, hi))
    return mn, mx


def main():
    print("1. tree simplices")
    for n in range(2, 22):
        N = n + 1
        P, h, _ = tree_simplex(N)
        B = bary(P)
        ok_max = ok_min = True
        worst = F(0)
        for i, row in enumerate(B):
            mn, mx = box_min_max(row, [-1] * n, [1] * n)
            ok_max &= (mx == 1)
            ok_min &= (mn == 2 * h[i] - 1)
            worst = max(worst, -mn)
        xi = 1 + N * worst
        U = N + 1 - F(N, N - N // 2)
        print(f"  n={n:2d} xi={xi} U_n={U} max=1:{ok_max} min=2h-1:{ok_min} match:{xi == U}")
    print("2. every cube vertex on the boundary of nS (odd n)")
    for n in range(3, 14, 2):
        N = n + 1
        P, h, _ = tree_simplex(N)
        B = bary(P)
        target = F(1 - n, N)
        good = 0
        tot = 0
        for x in product((-1, 1), repeat=n):
            m = min(r[0] + sum(a * xi for a, xi in zip(r[1:], x)) for r in B)
            tot += 1
            good += (m == target)
        print(f"  n={n:2d} vertices={tot} on boundary={good}")
    print("3. t_v for N = 6 (left leaves, right leaves, t_v):", tree_simplex(6)[2])
    print("4. facet volume fraction, Monte Carlo (200000 points)")
    rnd = random.Random(1)
    for n in (5, 7):
        N = n + 1
        B = bary(tree_simplex(N)[0])
        Bf = [[float(c) for c in r] for r in B]
        cnt = [0] * N
        T = 200000
        for _ in range(T):
            x = [rnd.uniform(-1, 1) for _ in range(n)]
            for i, r in enumerate(Bf):
                if r[0] + sum(a * xi for a, xi in zip(r[1:], x)) < 0:
                    cnt[i] += 1
        print(f"  n={n} predicted {(N - 2) / (2 * N):.4f} observed {[round(c / T, 4) for c in cnt]}")
    print("5. eight-dimensional product simplex")
    v0, v1, v2 = (F(0), F(0)), (F(1), F(1, 8)), (F(1, 8), F(1))
    U = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
    Z = (0, 0, 0)
    pts = [list(v0) + list(Z) + list(Z)]
    pts += [list(v1) + list(u) + list(Z) for u in U]
    pts += [list(v2) + list(Z) + list(u) for u in U]
    pts = [[F(c) for c in p] for p in pts]
    B = bary(pts)
    lo = [0, 0] + [-1] * 6
    hi = [1, 1] + [1] * 6
    mins = [box_min_max(r, lo, hi)[0] for r in B]
    print("  mins:", [str(m) for m in mins])
    print("  inside box:", all(lo[j] <= p[j] <= hi[j] for p in pts for j in range(8)))
    print("  xi =", 1 + 9 * max(-m for m in mins))


if __name__ == "__main__":
    main()
