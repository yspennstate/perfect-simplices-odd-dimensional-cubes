"""Exact test of each inequality in the dimension-8 small-entry step (proof of Theorem 1.3).

Node sets: the paper's product simplex and random small rational perturbations of it, kept
inside Q_8, for which e = xi(S) - 8 < 1/24 (the case the step treats).  For each one, in exact
rational arithmetic, it asserts
  sum_j delta_j <= e,   h_i >= (2-e)/18,   |sum_i p_ij| <= 9e/(2-e),
  min_i |a_ij| <= (47/38) delta_j,   E|a^j.z| >= s_j * min_m B(9,3;m,8-m) - tau_j,
  ||P|| >= 277/108,
with z uniform over the 84 sign vectors with three entries -1.  It also tests Lemma B(2) on random
rational zero-sum vectors for (N,k) = (9,3) and (10,3).  Python standard library only.
"""
import itertools
import random
from fractions import Fraction as F
from math import comb

N, n = 9, 8


def inverse(M):
    k = len(M)
    A = [row[:] + [F(int(i == j)) for j in range(k)] for i, row in enumerate(M)]
    for c in range(k):
        p = next(r for r in range(c, k) if A[r][c] != 0)
        A[c], A[p] = A[p], A[c]
        piv = A[c][c]
        A[c] = [x / piv for x in A[c]]
        for r in range(k):
            if r != c and A[r][c] != 0:
                f = A[r][c]
                A[r] = [x - f * y for x, y in zip(A[r], A[c])]
    return [row[k:] for row in A]


def B(NN, k, m, l):
    tot = F(0)
    for u in range(m + 1):
        for v in range(l + 1):
            w = k - u - v
            if 0 <= w <= NN - m - l:
                tot += comb(m, u) * comb(l, v) * comb(NN - m - l, w) * abs(F(u, m) - F(v, l))
    return tot / comb(NN, k)


def zs(NN, k):
    for neg in itertools.combinations(range(NN), k):
        yield [(-1 if i in neg else 1) for i in range(NN)]


Z3 = list(zs(9, 3))
ZALL = [list(z) for z in itertools.product((-1, 1), repeat=N)]
BMIN = min(B(9, 3, m, 8 - m) for m in range(1, 8))
assert [F(1, 3) + 8 * B(9, 3, m, 8 - m) for m in range(1, 8)] == \
    [F(13, 3), F(67, 21), F(55, 21), F(55, 21), F(55, 21), F(67, 21), F(13, 3)]


def check(P):
    M = [[F(1)] * N] + [[P[i][j] for i in range(N)] for j in range(n)]
    C = inverse(M)                       # row i: (h_i, a_i1..a_in)
    h = [C[i][0] for i in range(N)]
    a = [[C[i][j + 1] for j in range(n)] for i in range(N)]
    c = max(-(h[i] - sum(abs(x) for x in a[i])) for i in range(N))
    e = N * c - 7
    if not (0 <= e < F(1, 24)):
        return None
    s = [sum(abs(a[i][j]) for i in range(N)) for j in range(n)]
    d = [sj - 1 for sj in s]
    assert all(dj >= 0 for dj in d)
    assert sum(d) <= e
    assert all(hi >= (2 - e) / 18 for hi in h)
    for j in range(n):
        assert abs(sum(P[i][j] for i in range(N))) <= 9 * e / (2 - e)
        tau = min(abs(a[i][j]) for i in range(N))
        assert tau <= F(47, 38) * d[j]
        Ez = sum(abs(sum(a[i][j] * z[i] for i in range(N))) for z in Z3) / len(Z3)
        assert Ez >= s[j] * BMIN - tau
    norm = max(abs(sum(h[i] * z[i] for i in range(N))) +
               sum(abs(sum(a[i][j] * z[i] for i in range(N))) for j in range(n)) for z in ZALL)
    assert norm >= F(277, 108)
    return e, norm


def product_simplex():
    u = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
    sq = lambda x, y: (2 * x - 1, 2 * y - 1)
    v0, v1, v2 = sq(F(0), F(0)), sq(F(1), F(1, 8)), sq(F(1, 8), F(1))
    rows = [list(v0) + [0] * 6]
    rows += [list(v1) + list(uk) + [0] * 3 for uk in u]
    rows += [list(v2) + [0] * 3 + list(uk) for uk in u]
    return [[F(x) for x in r] for r in rows]


def lemma_b_test(rng, NN, k, trials):
    Zk = list(zs(NN, k))
    for _ in range(trials):
        m = rng.randint(1, NN - 1)
        l = rng.randint(1, NN - m)
        idx = list(range(NN)); rng.shuffle(idx)
        Ip, Im = idx[:m], idx[m:m + l]
        pos = [F(rng.randint(0, 20)) for _ in Ip]
        neg = [F(rng.randint(0, 20)) for _ in Im]
        if sum(pos) == 0 or sum(neg) == 0:
            continue
        neg = [x * sum(pos) / sum(neg) for x in neg]
        a = [F(0)] * NN
        for i, x in zip(Ip, pos):
            a[i] = x
        for i, x in zip(Im, neg):
            a[i] = -x
        s = sum(abs(x) for x in a)
        Ez = sum(abs(sum(ai * zi for ai, zi in zip(a, z))) for z in Zk) / len(Zk)
        assert Ez >= s * B(NN, k, m, l), (a, m, l)


def main():
    rng = random.Random(20261128)
    P0 = product_simplex()
    r = check(P0)
    print("product simplex: e =", r[0], " ||P|| =", r[1], float(r[1]))
    tested = 0
    for t in range(400):
        eps = F(1, rng.choice([200, 500, 1000, 5000]))
        P = [[min(F(1), max(F(-1), x + eps * F(rng.randint(-10, 10), 10))) for x in row] for row in P0]
        try:
            r = check(P)
        except StopIteration:
            continue
        if r is not None:
            tested += 1
    print("perturbed node sets with 0 <= e < 1/24 tested, all inequalities held:", tested)
    lemma_b_test(rng, 9, 3, 300)
    lemma_b_test(rng, 10, 3, 300)
    print("Lemma B(2): 600 random zero-sum vectors for (9,3) and (10,3), all held")


if __name__ == "__main__":
    main()
