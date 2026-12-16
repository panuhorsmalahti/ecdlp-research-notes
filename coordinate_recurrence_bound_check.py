#!/usr/bin/env python3
"""
Numerical sanity check of the pole/zero bound for translated coordinate
functions on prime-order elliptic curves.

For E/F_p, G order n, and f(P)=sum_{i=0}^d c_i x(P+iG) with c_i in F_p:
the translates x(P+iG) have double poles at distinct points -iG for d<n,
so a nonzero f has at most 2(d+1) zeros on E (all F_p-rational zeros counted
here are a subset).  For y-coordinates the pole order is 3, so at most
3(d+1) zeros.

We scan all P=kG in E(F_p), skip points where any term is a pole, and count
F_p-zeros for random coefficient vectors; compare to the proved bounds.
"""
from __future__ import annotations

import random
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


def count_points(p, a, b):
    c = 1
    for x in range(p):
        r = (x * x * x + a * x + b) % p
        if r == 0:
            c += 1
        elif pow(r, (p - 1) // 2, p) == 1:
            c += 2
    return c


def main():
    fixtures = [
        ("T101", 101, 59, 6, 107, (78, 4)),
        ("T211", 211, 166, 158, 227, (155, 121)),
        ("T1009", 1009, 1, 14, 1013, (0, 425)),
    ]
    rng = random.Random(20261215)
    for name, p, a, b, n, G in fixtures:
        assert sp.isprime(p) and sp.isprime(n)
        assert count_points(p, a, b) == n
        pts = [None] * n
        cur = None
        for k in range(n):
            pts[k] = cur
            cur = G if cur is None else ec_add(cur, G, p, a)
        assert cur is None
        print(f"--- {name} p={p} n={n} ---")
        for d in [1, 2, 3, 5, 10]:
            if d >= n:
                continue
            max_zx = 0
            max_zy = 0
            zero_trials = 0
            for _ in range(50):
                cx = [rng.randrange(1, p) for _ in range(d + 1)]
                cy = [rng.randrange(1, p) for _ in range(d + 1)]
                zx = 0
                zy = 0
                for k in range(n):
                    # f(P)=sum c_i x(P+iG), P=kG; pole if (k+i)%n==0
                    inds = [(k + i) % n for i in range(d + 1)]
                    if any(t == 0 for t in inds):
                        continue
                    fx = sum(cx[i] * pts[inds[i]][0] for i in range(d + 1)) % p
                    fy = sum(cy[i] * pts[inds[i]][1] for i in range(d + 1)) % p
                    if fx == 0:
                        zx += 1
                    if fy == 0:
                        zy += 1
                max_zx = max(max_zx, zx)
                max_zy = max(max_zy, zy)
                zero_trials += 1
            bx = 2 * (d + 1)
            by = 3 * (d + 1)
            print(f"  d={d:2d}: max F_p zeros over {zero_trials} random coeff vectors: "
                  f"x={max_zx} (bound {bx}), y={max_zy} (bound {by})")
        print()


if __name__ == "__main__":
    main()
