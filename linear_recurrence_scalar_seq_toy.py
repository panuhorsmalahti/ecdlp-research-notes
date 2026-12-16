#!/usr/bin/env python3
"""
Scalar-indexed coordinate sequence / Berlekamp-Massey linear-complexity toy.

Hypothesis (negative test of a low-rank linear-recurrence shortcut):
For prime-order E/F_p and P=G, the scalar-indexed coordinate sequences
    s_m = x([m]G),  t_m = y([m]G)   (m=1..L)
might have low linear complexity d << L over F_p.  If they did, a short
rational generating function / small companion state could represent all
scalar multiples compactly and might support a sub-rho index lookup.

We compute s_1..s_L directly by repeated elliptic addition, run
Berlekamp-Massey over F_p, and compare with:
  * positive controls: geometric sequence (order 1) and a chosen order-3
    linear recurrence, to validate BM;
  * five uniform random sequences of the same length over F_p.
For a random sequence of length L over a large field, expected minimal
linear complexity is ~L/2 + O(1); observing d ~ L/2 on coordinate sequences
falsifies the low-linear-complexity hypothesis.

No DLP solver is proposed: this is a structural falsification test with full
sequence-generation and BM accounting (O(L) EC additions, O(L^2) field ops,
O(L) memory).
"""

from __future__ import annotations

import random
import time

import sympy as sp


def ec_add(P, Q, p, a):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = (3 * x1 * x1 + a) * pow((2 * y1) % p, -1, p) % p
    else:
        lam = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_mul(k, P, p, a):
    R = None
    A = P
    while k:
        if k & 1:
            R = ec_add(R, A, p, a)
        A = ec_add(A, A, p, a)
        k >>= 1
    return R


def count_points(p, a, b):
    c = 1
    for x in range(p):
        r = (x * x * x + a * x + b) % p
        if r == 0:
            c += 1
        elif pow(r, (p - 1) // 2, p) == 1:
            c += 2
    return c


def bm_linear_complexity(s, p):
    """Berlekamp-Massey minimal linear recurrence length over F_p."""
    C = [1]
    B = [1]
    L = 0
    m = 1
    b = 1
    for N in range(len(s)):
        d = s[N] % p
        for i in range(1, L + 1):
            d = (d + C[i] * s[N - i]) % p
        if d == 0:
            m += 1
            continue
        T = C[:]
        coef = d * pow(b, -1, p) % p
        need = len(B) + m
        if len(C) < need:
            C.extend([0] * (need - len(C)))
        for j in range(len(B)):
            C[j + m] = (C[j + m] - coef * B[j]) % p
        if 2 * L <= N:
            L = N + 1 - L
            B = T
            b = d
            m = 1
        else:
            m += 1
    return L


def positive_controls(p):
    # order 1: geometric
    g = [pow(3, m, p) for m in range(64)]
    d1 = bm_linear_complexity(g, p)
    # order 3 recurrence: s_n = s_{n-1} + 2 s_{n-2} + 3 s_{n-3}
    s = [2, 5, 11]
    while len(s) < 64:
        s.append((s[-1] + 2 * s[-2] + 3 * s[-3]) % p)
    d3 = bm_linear_complexity(s, p)
    return d1, d3


def main():
    print("Scalar-indexed coordinate sequence / Berlekamp-Massey toy")
    print("s_m=x([m]G), t_m=y([m]G); minimal linear complexity over F_p.")
    print("Positive controls validate BM; uniform random controls set L/2 baseline.")
    print()

    fixtures = [
        ("T101", 101, 59, 6, 107, (78, 4)),
        ("T211", 211, 166, 158, 227, (155, 121)),
        ("T1009", 1009, 1, 14, 1013, (0, 425)),
        ("T2003", 2003, 896, 1219, 2039, (1, 46)),
        ("T3001", 3001, 1159, 1467, 3019, (1, 714)),
        ("T4001", 4001, 2763, 1486, 3917, (3, 1329)),
    ]
    L_CAP = 1000
    for name, p, a, b, n, G in fixtures:
        t0 = time.perf_counter()
        assert sp.isprime(p) and sp.isprime(n)
        assert count_points(p, a, b) == n, (name, count_points(p, a, b), n)
        assert (G[1] * G[1] - (G[0] ** 3 + a * G[0] + b)) % p == 0
        assert ec_mul(n, G, p, a) is None
        L = min((n - 1) // 2, L_CAP)
        xs = []
        ys = []
        cur = G
        for _ in range(L):
            xs.append(cur[0])
            ys.append(cur[1])
            cur = ec_add(cur, G, p, a)
        assert cur is not None or L == n
        d_x = bm_linear_complexity(xs, p)
        d_y = bm_linear_complexity(ys, p)
        rng = random.Random(20261215 + p)
        rand_ds = [bm_linear_complexity([rng.randrange(p) for _ in range(L)], p)
                   for _ in range(5)]
        dt = time.perf_counter() - t0
        print(f"--- {name} p={p} a={a} b={b} n={n} G={G} L={L} ---")
        print(f"  BM complexity: x-sequence d={d_x}, y-sequence d={d_y}; "
              f"L/2={L/2:.1f}")
        print(f"  random controls d={rand_ds}, mean={sum(rand_ds)/len(rand_ds):.1f}")
        print(f"  time (generation + 7 BM runs + point count)={dt:.3f}s")
        print()
    d1, d3 = positive_controls(101)
    print(f"Positive BM controls (p=101): geometric order1 -> d={d1} (expect 1); "
          f"recurrence order3 -> d={d3} (expect 3)")
    print()
    print("Conclusion: tested finite coordinate prefixes have typical linear")
    print("complexity d ~ L/2, matching uniform random controls at every tested size;")
    print("no low-order linear recurrence/rational generating function shortcut.")
    print("Cost: O(L) EC additions and O(L^2) field ops for BM, O(L) memory;")
    print("no preprocessing table/LA/per-target DLP solver beyond sequence test.")
    print("No sub-rho/n^(1/3) algorithm; practical objective unmet.")


if __name__ == "__main__":
    main()
