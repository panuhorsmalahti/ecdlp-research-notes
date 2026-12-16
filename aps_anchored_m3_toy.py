#!/usr/bin/env python3
"""
Anchored-target APS m=3 solver (Dec 2026 isogeny-labs lead L1)

Fix the public target Q as the third summand.  Build two labeled factor-base
parts V1,V2 of x-orbits R_i=[u_i]G+[v_i]Q, and solve

    S_3(x1, x2, x(Q)) = 0,   x1 in V1, x2 in V2

using the quadratic formula in x2 for each x1.  For every root x2 in V2 and
every sign pair (eps1,eps2) in {+1,-1}^2, verify eps1*R1+eps2*R2+Q=O by real
EC addition.  An accepted relation gives A*G+B*Q=O; if B != 0 then
alpha = -A/B mod n.

With part size s/2 ~ sqrt(p)/2, the factor-base construction and scan cost
Theta(p^(1/2)) point additions/field operations, matching generic rho.
Tests run on the public prime-order fixtures T101..T24a.
"""

from __future__ import annotations

import math
import random
import time


FIXTURES = [
    ("T101", 101, 59, 6, 107, (78, 4), (28, 28)),
    ("T211", 211, 166, 158, 227, (155, 121), (79, 79)),
    ("T1009", 1009, 1, 14, 1013, (0, 425), (779, 357)),
    ("T16", 65353, 1, 16, 65003, (1, 15165), None),
    ("T20", 550813, 310059, 228047, 550657, (470175, 462863), None),
    ("T24a", 16777199, -3, 31, 16782299, (2, 5412647), None),
]


def legendre(a, p):
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


def sqrt_mod(a, p):
    a %= p
    if a == 0:
        return 0
    if legendre(a, p) != 1:
        return None
    if p % 4 == 3:
        return pow(a, (p + 1) // 4, p)
    q = p - 1
    s = 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while legendre(z, p) != -1:
        z += 1
    m = s
    c = pow(z, q, p)
    t = pow(a, q, p)
    r = pow(a, (q + 1) // 2, p)
    while t != 1:
        i = 1
        tt = t * t % p
        while tt != 1:
            tt = tt * tt % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m = i
        c = b * b % p
        t = t * c % p
        r = r * b % p
    return r


def add(P, Q, p, a):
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


def neg(P, p):
    return None if P is None else (P[0], (-P[1]) % p)


def mul(k, P, p, a):
    R = None
    A = P
    while k:
        if k & 1:
            R = add(R, A, p, a)
        A = add(A, A, p, a)
        k >>= 1
    return R


def s3_root_in_x2(x1, xq, p, a, b):
    # S3(x1, X, xq)=0 viewed as quadratic A X^2 + B X + C =0 in X.
    A = (x1 - xq) ** 2 % p
    B = (-2 * ((x1 + xq) * (x1 * xq + a) + 2 * b)) % p
    C = ((x1 * xq - a) ** 2 - 4 * b * (x1 + xq)) % p
    if A == 0:
        if B == 0:
            return []
        return [(-C * pow(B, -1, p)) % p]
    disc = (B * B - 4 * A * C) % p
    if disc == 0:
        return [(-B * pow((2 * A) % p, -1, p)) % p]
    if legendre(disc, p) != 1:
        return []
    s = sqrt_mod(disc, p)
    inv2A = pow((2 * A) % p, -1, p)
    r1 = ((-B + s) * inv2A) % p
    r2 = ((-B - s) * inv2A) % p
    return [r1] if r1 == r2 else [r1, r2]


def run_fixture(name, p, a, b, n, G, Q_fix, seed=20261215):
    rng = random.Random(seed)
    if Q_fix is None:
        alpha_true = 17
        Q = mul(alpha_true, G, p, a)
    else:
        Q = Q_fix
        # small BSGS for fixture alpha
        m = math.isqrt(n) + 1
        table = {}
        cur = None
        for j in range(m):
            table.setdefault(cur, j)
            cur = add(cur, G, p, a)
        fac = neg(mul(m, G, p, a), p)
        cur = Q
        alpha_true = None
        for i in range(m + 1):
            if cur in table:
                alpha_true = (i * m + table[cur]) % n
                break
            cur = add(cur, fac, p, a)
        assert alpha_true is not None and mul(alpha_true, G, p, a) == Q
    k = max(2, int(math.isqrt(p)) // 2 + 1)
    xq = Q[0]
    attempts = 0
    t0 = time.perf_counter()
    while attempts < 80:
        attempts += 1
        used = set()
        V1, V2 = [], []
        ok = True
        for V in (V1, V2):
            tries = 0
            while len(V) < k and tries < 10000:
                tries += 1
                u = rng.randrange(1, n)
                v = rng.randrange(1, n)
                R = add(mul(u, G, p, a), mul(v, Q, p, a), p, a)
                if R is None or R[0] in used or R[1] == 0:
                    continue
                used.add(R[0])
                V.append((u, v, R))
            if len(V) < k:
                ok = False
                break
        if not ok:
            continue
        x_to_v2 = {R[0]: (u, v, R) for (u, v, R) in V2}
        for (u1, v1, R1) in V1:
            for x2 in s3_root_in_x2(R1[0], xq, p, a, b):
                if x2 not in x_to_v2:
                    continue
                u2, v2, R2 = x_to_v2[x2]
                for s1 in (1, -1):
                    for s2 in (1, -1):
                        P1 = R1 if s1 == 1 else neg(R1, p)
                        P2 = R2 if s2 == 1 else neg(R2, p)
                        S = add(add(P1, P2, p, a), Q, p, a)
                        if S is not None:
                            continue
                        Acoef = (s1 * u1 + s2 * u2) % n
                        Bcoef = (s1 * v1 + s2 * v2 + 1) % n
                        if Bcoef == 0:
                            continue
                        alpha_rec = (-Acoef * pow(Bcoef, -1, n)) % n
                        verified = (mul(alpha_rec, G, p, a) == Q)
                        if verified:
                            return {
                                "name": name, "p": p, "n": n, "k": k,
                                "attempts": attempts, "alpha": alpha_rec,
                                "solved": True, "time": time.perf_counter() - t0,
                            }
    return {"name": name, "p": p, "n": n, "k": k, "attempts": attempts,
            "solved": False, "time": time.perf_counter() - t0}


def main():
    print("Anchored-target APS m=3 solver (fixed Q summand)")
    print("S3(x1,x2,x(Q))=0; two partitions each ~sqrt(p)/2 x-orbits")
    print()
    rows = []
    for args in FIXTURES:
        res = run_fixture(*args)
        rows.append(res)
        print(
            f"{res['name']:5s} p={res['p']:8d} n={res['n']:8d} k={res['k']:4d} "
            f"attempts={res['attempts']:2d} time={res['time']:.3f}s solved={res['solved']}"
        )
    print()
    ok = sum(1 for r in rows if r["solved"])
    print(f"Solved {ok}/{len(rows)} fixtures end-to-end.")
    solved = [r for r in rows if r["solved"]]
    if len(solved) >= 2:
        xs = [math.log(r["p"]) for r in solved]
        ys = [math.log(r["time"]) for r in solved]
        mx = sum(xs) / len(xs); my = sum(ys) / len(ys)
        slope = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)
        print(f"log-log slope of wall time vs p: {slope:.3f}")
    print()
    print("Intended asymptotic cost: factor-base size s~p^(1/2), so base")
    print("construction + quadratic scan ~p^(1/2) operations. At 256 bits")
    print("that is ~2^128 group/field operations, matching generic rho, not")
    print("a practical non-Bernstein O(n^(1/3)) algorithm.")


if __name__ == "__main__":
    main()
