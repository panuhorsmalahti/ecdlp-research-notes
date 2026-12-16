#!/usr/bin/env python3
"""
Dinur-Golovnev-style sub-function decomposition: transfer test to EC groups.

Dinur-Golovnev (ICALP 2026 / arXiv:2512.04258) improve 3SUM-Indexing
(preprocess list A, query pair a_i+a_j=y) by splitting modulo two primes p,q~n:
  d = y mod q, y' = y mod p, and sub-functions
  f_d(i) = value mod p of the first pair a_i + a_j == d (mod q).
This relies on a nontrivial ring homomorphism / modular reduction of the
input integers: addition is preserved mod p and mod q.

Part A (positive control, integer model): build the raw sub-function table
for a small integer list and verify that query y reduces to (d,y') and that
inverting the single sub-function f_d recovers a pair summing to y.

Part B (elliptic-curve group test): test whether x-coordinate / y-coordinate
integer reductions mod small primes behave as approximate homomorphisms on
E(F_p): for random valid signed 6-sum decompositions R = sum eps_i P_i,
compare phi(R) mod q with sum eps_i phi(P_i) mod q for phi=x mod q, y mod q.
Any group homomorphism E(F_p)->Z/q is trivial for prime order n and q<n,
so the expected match rate is ~1/q (not 1); measure it.

Part C: full-cost accounting reference - even granted the DG tradeoff on a
list C of size N, SUM_INDEXING_TRADEOFFS_TOY.md shows best total exponent is
still 4/7 (k=3 via 2N pair queries) or 6/11 (k=4 delta=0), never sub-rho.
"""

from __future__ import annotations

import random

FIXTURE = dict(name="T101", p=101, a=59, b=6, n=107, G=(78, 4))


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
        lam = (3 * x1 * x1 + a) * pow(2 * y1 % p, -1, p) % p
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


def point_from_x(x, p, a, b):
    rhs = (x * x * x + a * x + b) % p
    for y in range(p):
        if y * y % p == rhs:
            return (x, y)
    return None


def positive_control():
    print("=" * 78)
    print("(A) Positive control: DG-style modular sub-function decomposition on Z")
    print("=" * 78)
    rng = random.Random(20261215)
    V = [rng.randrange(1, 20) for _ in range(4)]
    C = sorted({x + y for x in V for y in V if x <= y})
    N = len(C)
    q = 101  # > max pair sum, so mod q does not collide distinct sums
    p = 17
    # raw sub-function table f_d(i) = (first c_i+c_j with sum==d mod q) mod p
    f = [[None] * N for _ in range(q)]
    inv = {}
    for i in range(N):
        seen_d = set()
        for j in range(N):
            s = C[i] + C[j]
            d = s % q
            if d not in seen_d:
                seen_d.add(d)
                val = s % p
                f[d][i] = val
                inv.setdefault((d, val), []).append(i)
    # query test on pair sums y=c_a+c_b
    queries = [C[rng.randrange(N)] + C[rng.randrange(N)] for _ in range(50)]
    ok = 0
    for y in queries:
        d, yp = y % q, y % p
        cands = inv.get((d, yp), [])
        found = False
        for i in cands:
            # reconstruct j from f: search j with C[i]+C[j]==y
            if any(C[i] + C[j] == y for j in range(N)):
                found = True
                break
        ok += found
    print(f"V={V}, C={C} (N={N}); choose q={q}>max pair sum, p={p}")
    print(f"raw sub-function table entries q*N={q*N} (O(N^2) raw advice), "
          f"inverse keys={len(inv)}")
    print(f"queries reduced via (y mod q, y mod p), recovered pair: {ok}/{len(queries)}")
    print("Note: the raw table already has O(N^2) space; Dinur-Golovnev compress")
    print("this advice via Fiat-Naor function inversion (accounted in")
    print("SUM_INDEXING_TRADEOFFS_TOY.md).")
    print()


def ec_homomorphism_test():
    print("=" * 78)
    print("(B) EC group E(F_p): do x mod q or y mod q preserve signed sums?")
    print("=" * 78)
    p, a, b, n, G = (FIXTURE[k] for k in ("p", "a", "b", "n", "G"))
    rng = random.Random(20261215)
    pts = [point_from_x(x, p, a, b) for x in range(p) if point_from_x(x, p, a, b)]
    # random factor-base x-orbits/steps: use random points
    for q in [5, 7, 11, 13]:
        match_x = 0
        match_y = 0
        trials = 2000
        qx = q  # mod q
        for _ in range(trials):
            # random signed 6-sum R = sum eps_i P_i
            R = None
            sx = 0
            sy = 0
            for _ in range(6):
                P = pts[rng.randrange(len(pts))]
                eps = rng.choice((1, -1))
                Q = P if eps == 1 else (P[0], (-P[1]) % p)
                R = ec_add(R, Q, p, a)
                if R is not None:
                    pass
                # coordinate sums mod q with signs (for x no sign distinction,
                # so use signed sums of integer x mod q as candidate map)
                sx = (sx + eps * P[0]) % q
                sy = (sy + eps * P[1]) % q
            if R is None:
                continue
            if R[0] % q == sx:
                match_x += 1
            if R[1] % q == sy:
                match_y += 1
        print(f"q={q:2d}: match rate x_mod_q={match_x/trials:.4f} (random 1/q={1/q:.4f}); "
              f"y_mod_q={match_y/trials:.4f}; no nontrivial homomorphism E(F_p)->Z/q "
              f"since n={n} prime, q<n.")
    print()
    print("Conclusion: coordinate reduction mod q is not additive; the DG")
    print("sub-function decomposition cannot be instantiated on E(F_p) or its")
    print("x-coordinate sumset C=V+V via a homomorphism.  In a generic cyclic")
    print("group of prime order n, every homomorphism to Z/q (q<n) is trivial.")
    print()


def main():
    positive_control()
    ec_homomorphism_test()
    print("Full-cost accounting: see SUM_INDEXING_TRADEOFFS_TOY.md - even")
    print("granted the DG k=3/k=4 tradeoff on C, best total exponents are")
    print("4/7 (k=3 via 2N pair queries) / 6/11 (k=4 delta=0); no sub-rho.")


if __name__ == "__main__":
    main()
