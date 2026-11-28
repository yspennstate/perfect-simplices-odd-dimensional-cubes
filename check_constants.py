"""Exact checks of the constants used in the paper (standard library only)."""
from fractions import Fraction as F
from math import comb

def R(N):  # E|e_1+...+e_N| for independent uniform signs, by direct summation
    return sum(F(comb(N, k), 2**N) * abs(N - 2*k) for k in range(N + 1))

def R_closed(N):
    return F(N * comb(N - 1, (N - 1) // 2), 2**(N - 1))

def B(N, k, m, l):  # mean of |u/m - v/l| over uniform k-subsets
    tot = F(0)
    for u in range(m + 1):
        for v in range(l + 1):
            w = k - u - v
            if 0 <= w <= N - m - l:
                tot += comb(m, u) * comb(l, v) * comb(N - m - l, w) * abs(F(u, m) - F(v, l))
    return tot / comb(N, k)

def U(n):  # absorption index of the tree simplex
    N = n + 1
    return N + 1 - F(N, -(-N // 2))

for N in range(2, 31):
    assert R(N) == R_closed(N)
    assert R(N + 1) >= R(N)
print("R_N closed form and monotonicity: ok for N = 2..30")
print("R_9..R_15:", [str(R(N)) for N in range(9, 16)])
print("n=8 table 1/3 + 8 B(9,3;m,8-m):", [str(F(1, 3) + 8 * B(9, 3, m, 8 - m)) for m in range(1, 8)])
print("n=9 values 2/5 + 9 B(10,3;m,10-m):", [str(F(2, 5) + 9 * B(10, 3, m, 10 - m)) for m in range(1, 10)])
lb8 = F(55, 21) - F(1, 24) * F(47, 38)
print("n=8: lower bound", lb8, ">", F(277, 108), lb8 > F(277, 108))
print("n=8: gap", 1 + F(9, 2) * (F(277, 108) - 1) - F(225, 28))
print("n=9: gap", 1 + 5 * (F(53, 20) - 1) - U(9))
for n in range(10, 14):
    N = n + 1
    print(f"n={n}: 1+N(R_N-1)/2 - U_n =", 1 + F(N, 2) * (R(N) - 1) - U(n))
print("R_15 > 3:", R(15), R(15) > 3)
print("n=7 equality: 1 + 4*(5/2-1) =", 1 + 4 * (F(5, 2) - 1))
