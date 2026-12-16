#!/usr/bin/env python3
"""
Miller-function / rational-pairing character test and embedding-degree
obstruction for prime-order prime-field curves.

Question: can a rational Miller function (divisor n[G]-n[O]) or a Weil/Tate
pairing give a multiplicative character of E(F_p) = <G> into F_p^* (or a
small-degree extension), yielding an MOV-style reduction of the DLP?

Executed checks on six prime-order prime-field fixtures (p=101..4001):
  1. gcd(n, p-1)=1 and primality of n: any group homomorphism
     E(F_p)=Z/n -> F_p^* is trivial (order-n element does not exist in F_p^*).
     E(F_p) is a single cyclic subgroup, so the rational Weil pairing is
     alternating/trivial on E(F_p) x E(F_p).
  2. Embedding degree k = ord_n(p) via factoring n-1: compute k, field size
     p^k (bit length), and compare with the rho cost sqrt(n).  Only small k
     makes MOV/FR feasible; random prime-order curves have large k.
  3. For T101/T211/T1009 compute the Miller function value f_{n,G}(Q) in
     F_p^* for Q=kG, skipping evaluation k where an intermediate Miller line
     hits a zero/denominator (uncancelled factors; these are not all
     poles/zeros of f_{n,G}).  Test whether the values behave like a
     multiplicative character times a constant: compute ratios
     f(k1) f(k2) / f(k1+k2) for valid triples and compare their spread with
     a uniform random F_p^* control.  A multiplicative character would give
     a single constant ratio; random values give ~p distinct ratios.
     (The audit independently resolved cancellations and evaluated all
     k=2..n-1; full-domain stats are included in the markdown.)

No ECDLP algorithm is claimed: this is a finite obstruction/character test.
Costs: Miller evaluation for all k up to n is O(n log n) field ops (toy
only); embedding-degree factorint/order is toy-only.  No preprocessing table,
relation collection, LA, or per-target solver; no sub-rho/n^(1/3) result.
"""

from __future__ import annotations

import collections
import math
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


def g_line(A, B, Q, p, a):
    """g_{A,B}(Q) with divisor (A)+(B)-(A+B)-(O).

    Returns None when the line denominator vanishes (a true pole or removable
    0/0 at Q=-(A+B)); returns 0 at a line zero.  Evaluation-skipped k are
    therefore uncancelled intermediate factors, not all poles/zeros of f.
    """
    if A is None or B is None:
        raise ValueError("O in Miller line")
    x1, y1 = A
    x2, y2 = B
    xQ, yQ = Q
    if x1 == x2 and (y1 + y2) % p == 0:
        # A+B=O: divisor (A)+(-A)-2(O), g=x-x_A
        return (xQ - x1) % p
    if A == B:
        lam = (3 * x1 * x1 + a) * pow((2 * y1) % p, -1, p) % p
    else:
        lam = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
    S = ec_add(A, B, p, a)
    num = (yQ - y1 - lam * (xQ - x1)) % p
    den = (xQ - S[0]) % p
    if den == 0:
        return None
    return num * pow(den, -1, p) % p


def miller_f(n, P, Q, p, a):
    """Miller f_{n,P}(Q) (left-to-right binary); returns (f, T) or None."""
    T = P
    f = 1
    for bit in bin(n)[3:]:
        g = g_line(T, T, Q, p, a)
        if g is None:
            return None
        f = f * f % p * g % p
        T = ec_add(T, T, p, a)
        if bit == "1":
            g = g_line(T, P, Q, p, a)
            if g is None:
                return None
            f = f * g % p
            T = ec_add(T, P, p, a)
    return f, T


def factors_orders(vals, p):
    hist = collections.Counter()
    fac = sp.factorint(p - 1)
    for v in vals:
        d = p - 1
        for q in fac:
            while d % q == 0 and pow(v, d // q, p) == 1:
                d //= q
        hist[d] += 1
    return hist


def main():
    print("Miller-function character / embedding-degree obstruction toy")
    print("Prime-order E/F_p: E(F_p)=Z/n; rational pairing and F_p^* characters.")
    print()
    fixtures = [
        ("T101", 101, 59, 6, 107, (78, 4)),
        ("T211", 211, 166, 158, 227, (155, 121)),
        ("T1009", 1009, 1, 14, 1013, (0, 425)),
        ("T2003", 2003, 896, 1219, 2039, (1, 46)),
        ("T3001", 3001, 1159, 1467, 3019, (1, 714)),
        ("T4001", 4001, 2763, 1486, 3917, (3, 1329)),
    ]
    emb_rows = []
    for name, p, a, b, n, G in fixtures:
        assert sp.isprime(p) and sp.isprime(n)
        assert count_points(p, a, b) == n
        assert ec_mul(n, G, p, a) is None
        fac = sp.factorint(n - 1)
        k = n - 1
        for q in fac:
            while k % q == 0 and pow(p, k // q, n) == 1:
                k //= q
        gcd_np = math.gcd(n, p - 1)
        bits_ext = k * math.log2(p)
        bits_rho = 0.5 * math.log2(n)
        emb_rows.append((name, p, n, fac, k, bits_ext, bits_rho, gcd_np))
        print(f"--- {name} p={p} a={a} b={b} n={n} G={G} ---")
        print(f"  n-1 factors={fac}; embedding degree k=ord_n(p)={k}; "
              f"log2(p^k)={bits_ext:.1f} vs rho log2 sqrt(n)={bits_rho:.1f}")
        print(f"  gcd(n,p-1)={gcd_np}; n|p-1? {n % (p-1) == 0}; "
              f"order-n elements of F_p^* exist? {(p-1) % n == 0}")
        print()

    # Character/Miller tests on the first three fixtures
    print("Miller function f_{n,G}(Q) on Q=kG (T101/T211/T1009):")
    for name, p, a, b, n, G in fixtures[:3]:
        # build points kG
        pts = {}
        cur = None
        for k in range(1, n):
            cur = G if cur is None else ec_add(cur, G, p, a)
            pts[k] = cur
        vals = {}
        bad = []
        for k in range(1, n):
            r = miller_f(n, G, pts[k], p, a)
            if r is None:
                bad.append(k)
                continue
            f, T = r
            assert T is None
            if f == 0:
                bad.append(k)
                continue
            vals[k] = f
        rng = random.Random(20261215 + p)
        keys = list(vals)
        ratios = []
        # sample valid pairs with k1+k2 in vals (mod n, nonzero)
        attempts = 0
        while len(ratios) < min(600, max(50, len(keys))):
            attempts += 1
            k1 = rng.choice(keys)
            k2 = rng.choice(keys)
            k3 = (k1 + k2) % n
            if k3 == 0 or k3 not in vals:
                if attempts > 20000:
                    break
                continue
            ratios.append(vals[k1] * vals[k2] % p * pow(vals[k3], -1, p) % p)
        rand_ratios = []
        for _ in range(len(ratios)):
            v1 = rng.randrange(1, p)
            v2 = rng.randrange(1, p)
            v3 = rng.randrange(1, p)
            rand_ratios.append(v1 * v2 % p * pow(v3, -1, p) % p)
        order_hist = factors_orders(vals.values(), p)
        rand_vals = [rng.randrange(1, p) for _ in range(len(vals))]
        rand_order_hist = factors_orders(rand_vals, p)
        print(f"  {name}: evaluated k={len(vals)}/{n-1}, "
              f"evaluation-skipped (intermediate 0/pole) k count={len(bad)}")
        print(f"    distinct f values={len(set(vals.values()))}; "
              f"most common={collections.Counter(vals.values()).most_common(3)}")
        print(f"    multiplicative-character ratio f(k1)f(k2)/f(k1+k2): "
              f"distinct={len(set(ratios))}/{len(ratios)}; "
              f"random control distinct={len(set(rand_ratios))}/{len(rand_ratios)}")
        print(f"    value-order distinct counts: f={len(order_hist)} orders, "
              f"random={len(rand_order_hist)} orders")
        print()

    print("Obstruction summary:")
    print(" * gcd(n,p-1)=1 in all fixtures: any homomorphism E(F_p)->F_p^*")
    print("   is trivial; no rational order-n multiplicative character exists.")
    print(" * E(F_p) is one cyclic subgroup, so the Weil pairing restricted to")
    print("   E(F_p)xE(F_p) is trivial (alternating on a cyclic group).")
    print(" * Nontrivial pairings need E[n] over F_{p^k}, k=ord_n(p).  Measured")
    print("   k =", [row[4] for row in emb_rows], "so p^k is huge; MOV/FR")
    print("   is a small-embedding-degree special-curve attack, not generic.")
    print(" * Miller values f(kG) are not a multiplicative character times a")
    print("   constant (ratios spread over ~p values like random controls).")
    print("No generic sub-rho/n^(1/3) algorithm; practical objective unmet.")


if __name__ == "__main__":
    main()
