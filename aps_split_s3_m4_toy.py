#!/usr/bin/env python3
"""
APS m=4 split-S_3 pair-root hash join (Dec 2026 isogeny-labs lead L4)

Amadori-Pintore-Sala (APS) single-relation attack with a random labeled
factor base R_i = [u_i]G + [v_i]Q partitioned into four equal parts V1..V4.
For each pair in V1xV2 solve the quadratic S_3(x1,x2,Y)=0 over F_p or F_{p^2}
and hash its root keys; do the same for V3xV4; join equal root keys, verify
signed zero-sums P1+P2+P3+P4=O by real EC addition, and recover
alpha = -A/B mod n from one informative relation A*G + B*Q = O.

This is an exact non-F4 relation finder.  Its pair tables have size
Theta((s/4)^2) = Theta(p^{1/2}/16), so the exponent is generic sqrt(p),
not a cube-root algorithm.  It is tested on public prime-order fixtures from
the Dec 14 isogeny-labs report (T101, T211, T1009, T16, T20, T24a).
"""

from __future__ import annotations

import math
import random
import time


FIXTURES = [
    # id, p, a, b, n, G, Q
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


def point_add(P, Q, p, a):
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


def point_neg(P, p):
    return None if P is None else (P[0], (-P[1]) % p)


def scalar_mul(k, P, p, a):
    R = None
    A = P
    while k:
        if k & 1:
            R = point_add(R, A, p, a)
        A = point_add(A, A, p, a)
        k >>= 1
    return R


def s3_roots(x1, x2, p, a, b, nr):
    """
    Roots of S3(x1,x2,Y)=0 in F_p or F_{p^2}=F_p[u]/(u^2-nr).
    Returns canonical keys: (0, r) for r in F_p, or (c, d) for c+d*u.
    """
    A = (x1 - x2) ** 2 % p
    B = (-2 * ((x1 + x2) * (x1 * x2 + a) + 2 * b)) % p
    C = ((x1 * x2 - a) ** 2 - 4 * b * (x1 + x2)) % p
    if A == 0:
        if B == 0:
            return []
        return [(0, (-C * pow(B, -1, p)) % p)]
    disc = (B * B - 4 * A * C) % p
    inv2A = pow((2 * A) % p, -1, p)
    if disc == 0:
        return [(0, (-B * inv2A) % p)]
    if legendre(disc, p) == 1:
        s = sqrt_mod(disc, p)
        r1 = ((-B + s) * inv2A) % p
        r2 = ((-B - s) * inv2A) % p
        return [(0, r1)] if r1 == r2 else [(0, r1), (0, r2)]
    # non-residue: disc = nr * square; sqrt(disc) = sqrt(disc/nr) * u
    ratio = disc * pow(nr, -1, p) % p
    s = sqrt_mod(ratio, p)
    c = (-B) * inv2A % p
    d = s * inv2A % p
    # roots c +/- d*u
    return [(c, d), (c, (-d) % p)]


def find_point_on_curve(p, a, b, rng):
    while True:
        x = rng.randrange(1, p)
        rhs = (x * x * x + a * x + b) % p
        y = sqrt_mod(rhs, p)
        if y is not None and y != 0:
            return (x, y)


def run_fixture(name, p, a, b, n, G, Q_known, seed=20261215):
    rng = random.Random(seed)
    alpha = rng.randrange(2, n)
    Q = scalar_mul(alpha, G, p, a)
    if Q_known is not None:
        # recover alpha for Q_known fixture by using known values if small p;
        # for T101/T211/T1009 we simply trust Q_known and set Q=Q_known,
        # finding alpha by BSGS only for verification.
        Q = Q_known
        # small BSGS to obtain fixture alpha
        m = math.isqrt(n) + 1
        table = {}
        cur = None
        for j in range(m):
            table.setdefault(cur, j)
            cur = point_add(cur, G, p, a)
        factor = point_neg(scalar_mul(m, G, p, a), p)
        cur = Q
        alpha = None
        for i in range(m + 1):
            if cur in table:
                alpha = (i * m + table[cur]) % n
                break
            cur = point_add(cur, factor, p, a)
        assert alpha is not None and scalar_mul(alpha, G, p, a) == Q
    # choose fixed non-residue
    nr = 2
    while legendre(nr, p) != -1:
        nr += 1
    total_s = int(math.ceil((3 * n) ** 0.25))
    total_s = ((total_s + 3) // 4) * 4
    if total_s < 8:
        total_s = 8
    part = total_s // 4
    attempts = 0
    t0 = time.perf_counter()
    while attempts < 200:
        attempts += 1
        # build 4 disjoint labeled x-orbits
        parts = []
        used_x = set()
        ok = True
        for _ in range(4):
            V = []
            tries = 0
            while len(V) < part and tries < 10000:
                tries += 1
                u = rng.randrange(1, n)
                v = rng.randrange(1, n)
                R = point_add(scalar_mul(u, G, p, a), scalar_mul(v, Q, p, a), p, a)
                if R is None or R[0] in used_x or R[1] == 0:
                    continue
                used_x.add(R[0])
                V.append((u, v, R))
            if len(V) < part:
                ok = False
                break
            parts.append(V)
        if not ok:
            continue
        V1, V2, V3, V4 = parts
        # pair tables: root key -> list of (i,j)
        def pair_table(A, B):
            tab = {}
            for i, (_, _, P1) in enumerate(A):
                for j, (_, _, P2) in enumerate(B):
                    for key in s3_roots(P1[0], P2[0], p, a, b, nr):
                        tab.setdefault(key, []).append((i, j))
            return tab
        tab12 = pair_table(V1, V2)
        tab34 = pair_table(V3, V4)
        # join
        found = None
        for key, L12 in tab12.items():
            if key not in tab34:
                continue
            L34 = tab34[key]
            for (i, j) in L12:
                for (k, l) in L34:
                    pts = [V1[i][2], V2[j][2], V3[k][2], V4[l][2]]
                    # verify all 16 sign patterns
                    for mask in range(16):
                        S = None
                        for t in range(4):
                            Pt = pts[t] if not (mask >> t) & 1 else point_neg(pts[t], p)
                            S = point_add(S, Pt, p, a)
                        if S is None:
                            labels = [V1[i], V2[j], V3[k], V4[l]]
                            sgs = [1 if not (mask >> t) & 1 else -1 for t in range(4)]
                            Acoef = sum(sgs[t] * labels[t][0] for t in range(4)) % n
                            Bcoef = sum(sgs[t] * labels[t][1] for t in range(4)) % n
                            if Bcoef != 0:
                                found = (Acoef, Bcoef)
                                break
                    if found:
                        break
                if found:
                    break
            if found:
                break
        if found:
            Acoef, Bcoef = found
            alpha_rec = (-Acoef * pow(Bcoef, -1, n)) % n
            verified = (scalar_mul(alpha_rec, G, p, a) == Q)
            dt = time.perf_counter() - t0
            return {
                "name": name, "p": p, "n": n, "s": total_s, "part": part,
                "attempts": attempts, "pair_table_entries": len(tab12) + len(tab34),
                "solved": verified, "alpha": alpha_rec,
                "time": dt,
            }
    return {"name": name, "p": p, "n": n, "s": total_s, "part": part,
            "attempts": attempts, "solved": False, "time": time.perf_counter() - t0}


def main():
    print("APS m=4 split-S3 pair-root hash join on public prime-order fixtures")
    print("Random labeled factor base; roots over F_p / F_{p^2}; real EC check")
    print()
    rows = []
    for name, p, a, b, n, G, Q in FIXTURES:
        # Q=None fixture: construct a deterministic random target internally
        if Q is None:
            rng_alpha = random.Random(1000 + p)
            alpha_fix = rng_alpha.randrange(2, n)
            Qfix = scalar_mul(alpha_fix, G, p, a)
        else:
            Qfix = Q
        res = run_fixture(name, p, a, b, n, G, Qfix)
        rows.append(res)
        print(
            f"{name:5s} p={p:8d} n={n:8d} s={res['s']:2d} part={res['part']:2d} "
            f"attempts={res['attempts']:3d} pair_tab={res.get('pair_table_entries',0):5d} "
            f"time={res['time']:.3f}s solved={res['solved']}"
        )
    print()
    ok = sum(1 for r in rows if r["solved"])
    print(f"Solved {ok}/{len(rows)} fixtures end-to-end.")
    # empirical exponents vs n for solved rows
    solved_rows = [r for r in rows if r["solved"]]
    for metric in ["pair_table_entries", "time"]:
        if len(solved_rows) >= 2:
            xs = [math.log(r["n"]) for r in solved_rows]
            ys = [math.log(max(1e-9, r[metric])) for r in solved_rows]
            mx = sum(xs) / len(xs); my = sum(ys) / len(ys)
            slope = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)
            print(f"log-log slope of {metric} vs n: {slope:.3f}")
    print()
    print("256-bit expectation for this baseline: total s ~ (3*2^256)^(1/4) ~ 2^64.3,")
    print("each pair table ~ (s/4)^2 ~ 2^124.3 entries; time/memory ~ p^(1/2).")
    print("This is an exact non-F4 APS m=4 relation finder, not a bounded")
    print("Semaev cube-root oracle or a practical non-Bernstein O(n^(1/3)) attack.")


if __name__ == "__main__":
    main()
