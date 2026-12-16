#!/usr/bin/env python3
"""
Representation-size growth of forward sum polynomials R_k(s).

R_k(s) = monic polynomial over F_p whose roots (with multiplicity) are the
x-coordinates of all signed sums of k factor-base x-orbits S (|S|=B).

  R_1(s) = prod_{x in S} (s - x),                    deg = B
  R_2(s) = prod_{x<=y in S} S3(x,y,s) normalized,    deg = B^2  (split algebra)
  R_{k+1}(s) = prod_{y in Roots(R_k)} prod_{x in S} monic_factor(S3(y,x,s)),
               deg ~ 2*B*deg(R_k), so deg(R_k) ~ 2^{k-2} B^k for k>=2.

This is the forward resultant/norm object used by meet-in-the-middle and
iterated-norm membership tests.  At B = n^{1/6}, m = 6, the middle object
R_3 has degree ~2 B^3 = 2 n^{1/2}, already above the n^{1/3} cube-root
budget (and the 3+3 join needs polynomials of this size).  The toy verifies
the degrees/terms and exact root-set agreement with DP-reachable sets.
"""

from __future__ import annotations

import math
import random
import time

FIXTURES = [
    dict(name="T101", p=101, a=59, b=6, n=107, G=(78, 4)),
    dict(name="T67j0", p=67, a=0, b=7, n=79, G=(2, 22)),
]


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


def pick_S(n, G, p, a, B, rng):
    xs = []
    while len(xs) < B:
        s = rng.randrange(1, n)
        P = ec_mul(s, G, p, a)
        if P is not None and P[0] not in xs:
            xs.append(P[0])
    return xs


def f3_coeffs(A, Bv, p, a, b):
    c2 = ((A - Bv) ** 2) % p
    c1 = (-2 * ((A + Bv) * (A * Bv + a) + 2 * b)) % p
    c0 = ((A * Bv - a) ** 2 - 4 * b * (A + Bv)) % p
    return [c0, c1, c2]


def monic_factor(A, Bv, p, a, b, s_name_unused=None):
    c0, c1, c2 = f3_coeffs(A, Bv, p, a, b)
    if c2 % p:
        inv = pow(c2, -1, p)
        return [(c0 * inv) % p, (c1 * inv) % p, 1]
    if c1 % p:
        return [(c0 * pow(c1, -1, p)) % p, 1]
    return [1]


def poly_mul(A, B, p):
    if len(A) == 1 and A[0] == 1:
        return list(B)
    if len(B) == 1 and B[0] == 1:
        return list(A)
    if len(A) > len(B):
        A, B = B, A
    C = [0] * (len(A) + len(B) - 1)
    for i, ai in enumerate(A):
        if ai:
            for j, bj in enumerate(B):
                if bj:
                    C[i + j] = (C[i + j] + ai * bj) % p
    return C


def factor_product(factors, p):
    # product tree to keep intermediate sizes balanced
    if not factors:
        return [1]
    cur = factors
    while len(cur) > 1:
        nxt = []
        for i in range(0, len(cur), 2):
            if i + 1 < len(cur):
                nxt.append(poly_mul(cur[i], cur[i + 1], p))
            else:
                nxt.append(cur[i])
        cur = nxt
    return cur[0]


def roots_fp_poly(coeffs, p):
    """Distinct roots in F_p of a squarefree-ish poly (coeff list low->high).
    Computed via gcd with x^p - x (fast for small p using companion eval)."""
    # simple approach: for small p evaluate at all x in F_p (p <= 211 in toys)
    out = []
    for x in range(p):
        v = 0
        for c in reversed(coeffs):
            v = (v * x + c) % p
        if v == 0:
            out.append(x)
    return out


def reachable_sets(S, max_m, p, a, b):
    R = [set() for _ in range(max_m + 1)]
    R[1] = set(S)
    for k in range(1, max_m):
        nxt = set()
        for A in R[k]:
            for Bv in S:
                c0, c1, c2 = f3_coeffs(A, Bv, p, a, b)
                if c2 % p == 0:
                    if c1 % p:
                        nxt.add((-c0 * pow(c1, -1, p)) % p)
                else:
                    disc = (c1 * c1 - 4 * c2 * c0) % p
                    if disc == 0:
                        nxt.add((-c1 * pow(2 * c2, -1, p)) % p)
                    elif pow(disc, (p - 1) // 2, p) == 1:
                        r = next(t for t in range(p) if t * t % p == disc)
                        inv = pow(2 * c2, -1, p)
                        nxt.add(((-c1 + r) * inv) % p)
                        nxt.add(((-c1 - r) * inv) % p)
        R[k + 1] = nxt
    return R


def main():
    rng = random.Random(20261215)
    print("Forward sum polynomial R_k(s) representation growth (toy)")
    print("deg(R_k) ~ 2^{k-2} B^k for k>=2; roots = x-coords of signed k-sums")
    print()
    for fx in FIXTURES:
        p, a, b, n, G = fx["p"], fx["a"], fx["b"], fx["n"], fx["G"]
        print(f"=== {fx['name']}: p={p}, a={a}, b={b}, n={n} ===")
        for B in [2, 3]:
            S = pick_S(n, G, p, a, B, rng)
            Rreach = reachable_sets(S, 4, p, a, b)
            print(f"  S={S} (B={B}); DP reachable sizes: "
                  + ", ".join(f"k={k}:{len(Rreach[k])}" for k in range(1, 5)))
            # R1
            R = [1]
            for x in S:
                R = poly_mul(R, [(-x) % p, 1], p)
            for k in range(1, 5):
                deg = len(R) - 1
                terms = sum(1 for c in R if c)
                roots = roots_fp_poly(R, p)
                match = set(roots) == Rreach[k]
                print(f"    k={k}: deg={deg:4d} terms={terms:4d} distinct_roots={len(roots):3d} "
                      f"roots_match_DP={match}")
                if k == 4:
                    break
                # build R_{k+1} from defined factors: for k=1 use unordered pairs
                # (with repetition) to get the minimal split pair-sum polynomial;
                # for k>=2 use all (y,x) pairs.
                t0 = time.perf_counter()
                if k == 1:
                    facs = []
                    for i, y in enumerate(S):
                        for x in S[i:]:
                            facs.append(monic_factor(y, x, p, a, b))
                    Rn = factor_product(facs, p)
                else:
                    rootsR = roots
                    facs = []
                    for y in rootsR:
                        for x in S:
                            facs.append(monic_factor(y, x, p, a, b))
                    Rn = factor_product(facs, p)
                dt = time.perf_counter() - t0
                print(f"      -> built next polynomial in {dt:.3f}s "
                      f"(factors={len(facs)})")
                R = Rn
        print()


if __name__ == "__main__":
    main()
