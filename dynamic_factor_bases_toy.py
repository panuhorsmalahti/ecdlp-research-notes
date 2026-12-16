#!/usr/bin/env python3
"""
Exact small-prime toy checks for target-dependent / dynamic factor bases.

Three checks (all exact, tiny prime-order curves, deterministic seeds):
  A. Coverage of target-dependent x-interval factor bases (the B on-curve
     x-orbits nearest to x_R, excluding x_R; and a shifted window after x_R)
     vs fixed random B-subset controls, for signed m-sums (m=2,3).
  B. A target-multiple "dynamic" base S_R = {x([2]R),...,x([B+1]R)}: coverage
     is trivially 1 (R = [3]R - [2]R), but every found decomposition is a
     formal identity in log R: scalar sum = +/-1 mod n, residual alpha
     coefficient 0.
  C. Exact relation-row / unknown-count simulation on T101 (B=3, m=2):
     fixed factor base (B+1 rows solve alpha) vs target-near dynamic base
     vs per-attempt random subset. Tracks distinct point-log unknowns M,
     rank(A), rank([A|b]), alpha determination and verification.

No existing files are modified. This is a negative/accounting toy, not an
ECDLP algorithm and not evidence for any O(n^(1/3)) claim.
"""

from __future__ import annotations

import random
import time


# ---------------------------------------------------------------------------
# tiny prime-field / elliptic-curve helpers
# ---------------------------------------------------------------------------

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


def ec_neg(P, p):
    return None if P is None else (P[0], (-P[1]) % p)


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
    return p + 1 + sum(legendre(x * x * x + a * x + b, p) for x in range(p))


def make_fixture(p, a, b, n, G, alpha=None, Q=None):
    assert count_points(p, a, b) == n, ("order mismatch", p)
    assert ec_mul(n, G, p, a) is None
    if Q is None:
        Q = ec_mul(alpha, G, p, a)
    fx = {"p": p, "a": a, "b": b, "n": n, "G": G, "Q": Q, "alpha": alpha}
    # every x-orbit of the prime-order group: canonical representative = first kG
    orb = {}
    for k in range(1, (n - 1) // 2 + 1):
        P = ec_mul(k, G, p, a)
        if P is not None and P[0] not in orb:
            orb[P[0]] = P
    xs = sorted(orb)
    assert len(xs) == (n - 1) // 2
    fx["orbit_xs"] = xs
    fx["orbit_set"] = set(xs)
    fx["orb"] = orb
    fx["num_x_orbits"] = len(xs)
    return fx


FX = {
    "T101": make_fixture(101, 59, 6, 107, (78, 4), alpha=37),
    "T211": make_fixture(211, 166, 158, 227, (155, 121)),
    "T1009": make_fixture(1009, 1, 14, 1013, (0, 425)),
}


# ---------------------------------------------------------------------------
# exact signed m-sum coverage
# ---------------------------------------------------------------------------

def canonical_points(fx, x_values):
    p, a, b = fx["p"], fx["a"], fx["b"]
    pts = []
    for x in x_values:
        y = sqrt_mod((x * x % p * x + a * x + b) % p, p)
        assert y is not None and y != 0
        pts.append((x, y))
    return pts


def signed_reach(fx, x_values, m):
    """Exact set of x-orbits reachable by signed sum of exactly m terms
    (repetition allowed) from canonical points with x in x_values."""
    p, a = fx["p"], fx["a"]
    pts = canonical_points(fx, x_values)
    states = {None}
    for _ in range(m):
        nxt = set()
        for S in states:
            for x, y in pts:
                nxt.add(ec_add(S, (x, y), p, a))
                nxt.add(ec_add(S, (x, (-y) % p), p, a))
        states = nxt
    return {P[0] for P in states if P is not None}


def coverage(fx, x_values, m):
    return len(signed_reach(fx, x_values, m)) / fx["num_x_orbits"]


def near_excl(T, xs, B):
    return sorted([x for x in xs if x != T], key=lambda x: (abs(x - T), x))[:B]


def window_after(T, orbit_set, p, B):
    out = []
    d = 1
    while len(out) < B and d < p:
        x = (T + d) % p
        if x in orbit_set and x != T:
            out.append(x)
        d += 1
    return out


def experiment_A():
    print("=" * 78)
    print("A. Target-dependent x-interval coverage vs fixed random controls (exact)")
    print("   near_excl = B nearest on-curve x-orbits to x_R (excluding x_R)")
    print("   window_after = first B on-curve x-orbits scanning x_R+1, x_R+2,... mod p")
    print("   random control = fixed random B-subsets, same size B, independent of target")
    print("=" * 78)
    configs = [
        ("T101", (2, 3, 4, 5), (2, 3), 80),
        ("T211", (2, 3, 4), (2, 3), 50),
        ("T1009", (2, 3), (2, 3), 20),
    ]
    all_rows = []
    for name, Bs, ms, nctrl in configs:
        fx = FX[name]
        xs = fx["orbit_xs"]
        orb_set = fx["orbit_set"]
        p = fx["p"]
        rng = random.Random(20261215 + p)
        print(f"\n--- {name}: p={p}, n={fx['n']}, #x-orbits={fx['num_x_orbits']} ---")
        print("B m | fixed_rnd_mean [min,max] | fixed_first | near_excl | window_after")
        for B in Bs:
            for m in ms:
                fcov = [coverage(fx, rng.sample(xs, B), m) for _ in range(nctrl)]
                mean = sum(fcov) / len(fcov)
                first = coverage(fx, xs[:B], m)
                cnt_near = 0
                cnt_win = 0
                for T in xs:
                    S = near_excl(T, xs, B)
                    if T in signed_reach(fx, S, m):
                        cnt_near += 1
                    S2 = window_after(T, orb_set, p, B)
                    if T in signed_reach(fx, S2, m):
                        cnt_win += 1
                near = cnt_near / len(xs)
                win = cnt_win / len(xs)
                all_rows.append((name, B, m, mean, min(fcov), max(fcov),
                                 first, near, win))
                print(f"{B} {m} | {mean:.3f} [{min(fcov):.3f},{max(fcov):.3f}] "
                      f"| {first:.3f} | {near:.3f} | {win:.3f}")
    # summary of any near advantage over random-control max
    adv = [(r[0], r[1], r[2], r[3], r[4], r[6], r[7], r[8]) for r in all_rows]
    n_above_max = sum(1 for r in all_rows if r[7] > r[5] + 1e-12)
    print(f"\nSummary: near_excl exceeds fixed-random maximum in {n_above_max}/{len(all_rows)} rows.")
    print("Any positive gaps are small/constant and m=3 is mostly below controls; no")
    print("scaling escape to sub-rho/cube-root; see Experiment C for unknown-count cost.")


# ---------------------------------------------------------------------------
# B. target-multiple formal-identity factor base
# ---------------------------------------------------------------------------

def find_decomp(fx, R, xlist, m=2):
    """Return (tuple((x, sign)), s in {+1,-1}) with signed sum = s*R, else None."""
    p, a = fx["p"], fx["a"]
    pts = canonical_points(fx, xlist)

    def rec(depth, acc, tup):
        if depth == m:
            if acc == R:
                return tup, 1
            if acc == ec_neg(R, p):
                return tup, -1
            return None
        for x, y in pts:
            for sg in (1, -1):
                P = (x, y if sg == 1 else (-y) % p)
                r = rec(depth + 1, ec_add(acc, P, p, a), tup + ((x, sg),))
                if r is not None:
                    return r
        return None

    return rec(0, None, ())


def experiment_B():
    print("\n" + "=" * 78)
    print("B. Target-multiple factor base S_R={x([2]R),...,x([B+1]R)} (T101)")
    print("   Coverage is trivially 1: R = [3]R - [2]R. Check every found")
    print("   decomposition is a formal identity: scalar_sum == s (mod n), so the")
    print("   coefficient on log R (and hence on alpha) cancels to 0.")
    print("=" * 78)
    fx = FX["T101"]
    p, a, n = fx["p"], fx["a"], fx["n"]
    xs = fx["orbit_xs"]
    for B in (2, 3):
        m = 2
        covered = 0
        checked = 0
        residuals = []
        for xT in xs:
            R = fx["orb"][xT]
            # multiples c=2..B+1, record x -> (c, point)
            x_to_c = {}
            ok = True
            for c in range(2, B + 2):
                Pc = ec_mul(c, R, p, a)
                if Pc is None or Pc[0] in x_to_c:
                    ok = False
                    break
                x_to_c[Pc[0]] = (c, Pc)
            if not ok:
                continue
            S = sorted(x_to_c)
            res = find_decomp(fx, R, S, m)
            if res is None:
                continue
            tup, s = res
            covered += 1
            # verify actual point sum
            acc = None
            scalar_sum = 0
            for x, sg in tup:
                y0 = sqrt_mod((x * x % p * x + a * x + fx["b"]) % p, p)
                P0 = (x, y0)
                Pused = (x, y0 if sg == 1 else (-y0) % p)
                acc = ec_add(acc, Pused, p, a)
                c, Pc = x_to_c[x]
                delta = 1 if Pc == P0 else -1
                assert ec_mul(c, R, p, a) == Pc
                # log(P0) = delta*c*log(R)
                scalar_sum += sg * delta * c
            exp = R if s == 1 else ec_neg(R, p)
            assert acc == exp
            residual = (scalar_sum - s) % n
            residuals.append(residual)
            checked += 1
        print(f"  B={B}, m={m}: reachable {covered}/{len(xs)} x-orbits; "
              f"decompositions checked={checked}; "
              f"max |(scalar_sum - s) mod n| = {max(residuals) if residuals else 'n/a'}; "
              f"all formal (residual 0) = {all(r == 0 for r in residuals)}")


# ---------------------------------------------------------------------------
# C. exact relation-row / unknown-count simulation
# ---------------------------------------------------------------------------

def rref_rank(M, mod):
    if not M:
        return 0, []
    A = [row[:] for row in M]
    nr = len(A)
    nc = len(A[0])
    rank = 0
    pivs = []
    for col in range(nc):
        piv = None
        for r in range(rank, nr):
            if A[r][col] % mod:
                piv = r
                break
        if piv is None:
            continue
        A[rank], A[piv] = A[piv], A[rank]
        inv = pow(A[rank][col], -1, mod)
        A[rank] = [(v * inv) % mod for v in A[rank]]
        for r in range(nr):
            if r != rank and A[r][col] % mod:
                f = A[r][col]
                A[r] = [(A[r][c] - f * A[rank][c]) % mod for c in range(nc)]
        pivs.append(col)
        rank += 1
    return rank, A


def left_null(A, mod):
    """Basis of y with y^T A = 0 (nullspace of A^T)."""
    S = len(A)
    if S == 0:
        return []
    M = len(A[0]) if A else 0
    T = [[A[j][i] % mod for j in range(S)] for i in range(M)]
    nr = len(T)
    nc = S
    rank = 0
    pivs = []
    for col in range(nc):
        piv = None
        for r in range(rank, nr):
            if T[r][col] % mod:
                piv = r
                break
        if piv is None:
            continue
        T[rank], T[piv] = T[piv], T[rank]
        inv = pow(T[rank][col], -1, mod)
        T[rank] = [(v * inv) % mod for v in T[rank]]
        for r in range(nr):
            if r != rank and T[r][col] % mod:
                f = T[r][col]
                T[r] = [(T[r][c] - f * T[rank][c]) % mod for c in range(nc)]
        pivs.append(col)
        rank += 1
    free = [c for c in range(nc) if c not in pivs]
    basis = []
    for fc in free:
        v = [0] * nc
        v[fc] = 1
        for r, pc in enumerate(pivs):
            v[pc] = (-T[r][fc]) % mod
        basis.append(v)
    return basis


def simulate(fx, label, seed, Smax, B=3, m=2, max_attempts=8000):
    rng = random.Random(seed)
    p, a, n = fx["p"], fx["a"], fx["n"]
    G, Q = fx["G"], fx["Q"]
    xs = fx["orbit_xs"]
    fixed_S = xs[:B]
    rows = []          # (coeff dict x->value on canonical point logs, bcoef, rhs)
    pointvars = []
    attempts = 0
    verified = 0
    while len(rows) < Smax and attempts < max_attempts:
        attempts += 1
        aa = rng.randrange(n)
        bb = rng.randrange(n)
        R = ec_add(ec_mul(aa, G, p, a), ec_mul(bb, Q, p, a), p, a)
        if R is None:
            continue
        if label == "fixed":
            S = fixed_S
        elif label == "near":
            S = near_excl(R[0], xs, B)
        elif label == "randtarget":
            pool = [x for x in xs if x != R[0]]
            S = rng.sample(pool, B)
        else:
            raise ValueError(label)
        res = find_decomp(fx, R, S, m)
        if res is None:
            continue
        tup, s = res
        # verify actual signed sum equals s*R
        acc = None
        for x, sg in tup:
            y = sqrt_mod((x * x % p * x + a * x + fx["b"]) % p, p)
            P = (x, y if sg == 1 else (-y) % p)
            acc = ec_add(acc, P, p, a)
        assert acc == (R if s == 1 else ec_neg(R, p))
        verified += 1
        # equation: sum sg*lambda_x = s*a + s*b*alpha
        # rows stored as A lambda - bcol*alpha = rhs
        coeff = {}
        for x, sg in tup:
            coeff[x] = coeff.get(x, 0) + sg
        coeff = {x: v % n for x, v in coeff.items() if v % n}
        for x in coeff:
            if x not in pointvars:
                pointvars.append(x)
        rows.append((coeff, (s * bb) % n, (s * aa) % n))
    idx = {x: i for i, x in enumerate(pointvars)}
    A, bcol, rhs = [], [], []
    for coeff, bc, rh in rows:
        row = [0] * len(pointvars)
        for x, v in coeff.items():
            row[idx[x]] = v
        A.append(row)
        bcol.append(bc)
        rhs.append(rh)
    rA, _ = rref_rank(A, n)
    Ab = [A[i] + [bcol[i]] for i in range(len(A))]
    rAb, _ = rref_rank(Ab, n)
    determined = rAb > rA
    arec = None
    if determined:
        for y in left_null(A, n):
            yb = sum(y[i] * bcol[i] for i in range(len(rows))) % n
            if yb:
                yr = sum(y[i] * rhs[i] for i in range(len(rows))) % n
                arec = (-yr * pow(yb, -1, n)) % n
                break
    return {
        "label": label, "seed": seed, "attempts": attempts,
        "successes": len(rows), "verified": verified,
        "M_used": len(pointvars), "rankA": rA, "rankAb": rAb,
        "determined": determined, "alpha_rec": arec,
        "ok": (arec == fx["alpha"]) if arec is not None else False,
    }


def experiment_C():
    print("\n" + "=" * 78)
    print("C. Exact relation-row / unknown-count simulation (T101, B=3, m=2)")
    print("   fixed: stop after B+1=4 successes; dynamic: stop after 20 successes")
    print("   M_used = distinct point-log unknowns appearing in rows;")
    print("   alpha determined iff rank([A|b]) > rank(A); recover/verify when true.")
    print("=" * 78)
    fx = FX["T101"]
    res_fixed = simulate(fx, "fixed", 999, Smax=4, B=3, m=2)
    print(f"  fixed (S0=first 3 x-orbits): attempts={res_fixed['attempts']} "
          f"succ={res_fixed['successes']} M_used={res_fixed['M_used']} "
          f"rankA={res_fixed['rankA']} rankAb={res_fixed['rankAb']} "
          f"determined={res_fixed['determined']} alpha_rec={res_fixed['alpha_rec']} "
          f"ok={res_fixed['ok']} verified={res_fixed['verified']}")
    seeds = [1, 2, 3, 4, 5, 6, 7, 8]
    for label in ("near", "randtarget"):
        runs = [simulate(fx, label, sd, Smax=20, B=3, m=2) for sd in seeds]
        att = [r["attempts"] for r in runs]
        Mus = [r["M_used"] for r in runs]
        rAs = [r["rankA"] for r in runs]
        rAbs = [r["rankAb"] for r in runs]
        det = sum(1 for r in runs if r["determined"])
        ok = sum(1 for r in runs if r["ok"])
        ver = sum(r["verified"] for r in runs)
        print(f"  {label:9s} 8 seeds, 20 succ each: "
              f"attempts mean={sum(att)/len(att):.1f} range=[{min(att)},{max(att)}]; "
              f"M_used mean={sum(Mus)/len(Mus):.1f} range=[{min(Mus)},{max(Mus)}]; "
              f"rankA mean={sum(rAs)/len(rAs):.1f}; rankAb mean={sum(rAbs)/len(rAbs):.1f}; "
              f"determined={det}/8; alpha_verified={ok}/8; rows_verified={ver}")
    print("  Interpretation: fixed base needs only M_used=B=3 unknowns and 4 rows.")
    print("  Dynamic near bases reuse points locally in this small 53-orbit toy, so")
    print("  M_used grows to ~9-13 and cycles appear after ~20 rows (mean ~97 attempts);")
    print("  per-target random subsets almost always create fresh unknowns (~25-30 at")
    print("  20 rows), so rank(A) stays full or a lucky cycle gives at best finite-small-")
    print("  universe behaviour. Neither shows a scalable route: reliably forcing a")
    print("  left-null alpha combination needs rows comparable to the effective unknown")
    print("  set, and each new factor-base point adds its own unknown log.")


def main():
    t0 = time.perf_counter()
    print("Dynamic / target-dependent factor basis toy (exact, tiny prime-order curves)")
    print("No existing files modified; negative/accounting toy only.")
    for name, fx in FX.items():
        print(f"  {name}: p={fx['p']}, a={fx['a']}, b={fx['b']}, n={fx['n']}, "
              f"alpha={fx['alpha']}, #x-orbits={fx['num_x_orbits']}")
    experiment_A()
    experiment_B()
    experiment_C()
    print(f"\nTotal runtime: {time.perf_counter() - t0:.2f} s")


if __name__ == "__main__":
    main()
