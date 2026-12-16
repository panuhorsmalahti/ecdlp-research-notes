#!/usr/bin/env python3
"""
Structured algebraic factor-base scan for prime-field ECDLP (toy experiment).

Research direction 4: look for unusually decomposable factor bases S of
x-coordinates on prime-field elliptic curves.  The experiment scans structured
coordinate sets S (multiplicative subgroups, Mobius images, Dickson/Chebyshev
fibres, division-polynomial / Lattes pullback fibres, low-degree rational-map
fibres, CM/GLV cosets on j=0 curves, and T_2 torus projections), together with
a random factor-base control and a random-PGL2-encoding control.

For each family and fixed small factor-base size B (B=2..5) it records:
  * natural defining-polynomial degree / number of nonzero terms / exactness
    (does the natural equation have only the B chosen on-curve roots in F_p?);
  * number of terms of the exact vanishing polynomial L_S(z)=prod(z-x);
  * exact signed m-sum coverage of E(F_p) (brute force, m=3 and m=4) versus a
    random factor base of the same B;
  * SymPy lex Groebner timing on the auxiliary-variable S3 chain for m=3/m=4,
    with per-job subprocess timeouts (fixed reachable target);
  * end-to-end direct-table DLP recovery (relation rank and alpha recovery);
  * a proxy total construction cost per independent relation.

All curves are tiny prime-order fixtures (p <= 1009); times are SymPy toy
measurements, not asymptotic extrapolations.  Nothing here is a practical
subexponential / cube-root ECDLP algorithm.

Run:
  python structured_factor_base_scan_toy.py
(Worker mode, used internally:  python structured_factor_base_scan_toy.py --worker JSON)
"""

from __future__ import annotations

import itertools
import json
import math
import os
import queue
import random
import subprocess
import sys
import threading
import time

# ---------------------------------------------------------------------------
# finite-field / elliptic-curve helpers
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


def ec_mul_(k, P, p, a):
    R = None
    A = P
    while k:
        if k & 1:
            R = ec_add(R, A, p, a)
        A = ec_add(A, A, p, a)
        k >>= 1
    return R


def curve_rhs(fx, x):
    p = fx["p"]
    return (x * x % p * x + fx["a"] * x + fx["b"]) % p


def is_oncurve_x(fx, x):
    return legendre(curve_rhs(fx, x), fx["p"]) == 1


def count_points(p, a, b):
    return p + 1 + sum(legendre(x * x * x + a * x + b, p) for x in range(p))


def bsgs_alpha(fx):
    p, a, n = fx["p"], fx["a"], fx["n"]
    G, Q = fx["G"], fx["Q"]
    m = math.isqrt(n) + 1
    tab = {}
    cur = None
    for j in range(m + 1):
        tab.setdefault(cur, j)
        cur = ec_add(cur, G, p, a)
    fac = ec_mul_(n - (m % n), G, p, a)
    cur = Q
    for i in range(m + 1):
        if cur in tab:
            return (i * m + tab[cur]) % n
        cur = ec_add(cur, fac, p, a)
    raise RuntimeError("bsgs failed")


def factorint_small(n):
    out = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            out[d] = out.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        out[n] = out.get(n, 0) + 1
    return out


def primitive_root(p):
    if p == 2:
        return 1
    facs = list(factorint_small(p - 1))
    for g in range(2, p):
        if all(pow(g, (p - 1) // q, p) != 1 for q in facs):
            return g
    raise RuntimeError("no primitive root")


def make_fixtures():
    raw = [
        ("T101", 101, 59, 6, 107, (78, 4), (28, 28), 37),
        ("T211", 211, 166, 158, 227, (155, 121), (79, 79), None),
        ("T1009", 1009, 1, 14, 1013, (0, 425), (779, 357), None),
        ("J0_67", 67, 0, 7, 79, (2, 22), None, 37),
        ("J0_103", 103, 0, 5, 97, (2, 61), None, 37),
        ("J0_109", 109, 0, 11, 127, (1, 11), None, 37),
    ]
    fixtures = {}
    for name, p, a, b, n, G, Q, alpha in raw:
        fx = {"name": name, "p": p, "a": a, "b": b, "n": n,
              "G": G, "Q": Q, "alpha": alpha}
        assert count_points(p, a, b) == n, (name, "order mismatch")
        assert ec_mul_(n, G, p, a) is None
        if Q is None:
            fx["Q"] = ec_mul_(alpha, G, p, a)
        else:
            al = bsgs_alpha(fx)
            assert ec_mul_(al, G, p, a) == Q
            if alpha is not None:
                assert al == alpha, (name, al, alpha)
            fx["alpha"] = al
        # all x-orbits of the prime-order group: reps k=1..(n-1)/2
        xs = []
        seen = set()
        for k in range(1, (n - 1) // 2 + 1):
            P = ec_mul_(k, G, p, a)
            if P is not None and P[0] not in seen:
                seen.add(P[0])
                xs.append(P[0])
        assert len(xs) == (n - 1) // 2, (name, len(xs))
        fx["orbit_xs"] = sorted(xs)
        fx["orbit_set"] = set(xs)
        fx["num_x_orbits"] = len(xs)
        # verify point addition order / S3 identity on a sample
        fixtures[name] = fx
    return fixtures


# ---------------------------------------------------------------------------
# modular polynomial helpers (coefficient lists, low degree first)
# ---------------------------------------------------------------------------


def ptrim(A, p):
    A = [v % p for v in A]
    while len(A) > 1 and A[-1] == 0:
        A.pop()
    return A or [0]


def padd(A, B, p):
    n = max(len(A), len(B))
    C = [0] * n
    for i in range(n):
        C[i] = ((A[i] if i < len(A) else 0) + (B[i] if i < len(B) else 0)) % p
    return ptrim(C, p)


def psub(A, B, p):
    n = max(len(A), len(B))
    C = [0] * n
    for i in range(n):
        C[i] = ((A[i] if i < len(A) else 0) - (B[i] if i < len(B) else 0)) % p
    return ptrim(C, p)


def pscale(A, s, p):
    return ptrim([(v * s) % p for v in A], p)


def pmul(A, B, p):
    C = [0] * (len(A) + len(B) - 1)
    for i, u in enumerate(A):
        if u:
            for j, v in enumerate(B):
                if v:
                    C[i + j] = (C[i + j] + u * v) % p
    return ptrim(C, p)


def ppow(A, k, p):
    R = [1]
    for _ in range(k):
        R = pmul(R, A, p)
    return R


def psub_const(A, c, p):
    B = list(A)
    if len(B) == 0:
        B = [0]
    B[0] = (B[0] - c) % p
    return ptrim(B, p)


def pfrom_roots(roots, p):
    R = [1]
    for r in roots:
        R = pmul(R, [(-r) % p, 1], p)
    return R


def peval(A, x, p):
    s = 0
    for c in reversed(A):
        s = (s * x + c) % p
    return s


def pdegree(A):
    return len(A) - 1 if any(A) else -1


def pnterms(A):
    return sum(1 for c in A if c != 0)


def pdivmod(A, B, p):
    A = ptrim(A, p)
    B = ptrim(B, p)
    if B == [0]:
        raise ZeroDivisionError
    invlead = pow(B[-1], -1, p)
    q = [0] * max(1, len(A) - len(B) + 1)
    r = list(A)
    while len(r) >= len(B) and not (len(r) == 1 and r[0] == 0):
        d = len(r) - len(B)
        coef = r[-1] * invlead % p
        q[d] = coef
        for i in range(len(B)):
            r[d + i] = (r[d + i] - coef * B[i]) % p
        r = ptrim(r, p)
    return ptrim(q, p), ptrim(r, p)


def dickson_poly(n, c, p):
    D0 = [2 % p]
    if n == 0:
        return D0
    D1 = [0, 1 % p]
    for _ in range(2, n + 1):
        D2 = psub(pmul([0, 1], D1, p), pscale(D0, c, p), p)
        D0, D1 = D1, D2
    return D1


def cheb_poly(n, p):
    T0 = [1 % p]
    if n == 0:
        return T0
    T1 = [0, 1 % p]
    for _ in range(2, n + 1):
        T2 = psub(pscale(pmul([0, 1], T1, p), 2, p), T0, p)
        T0, T1 = T1, T2
    return T1


def make_rec(fx, family, chosen, nat_desc, nat_degree, nat_nterms,
             nat_roots_fp, exact_natural, extra=None):
    p = fx["p"]
    L = pfrom_roots(chosen, p)
    rec = {
        "family": family,
        "x_values": sorted(chosen),
        "nat_desc": nat_desc,
        "nat_degree": int(nat_degree),
        "nat_nterms": int(nat_nterms),
        "nat_roots_fp": int(nat_roots_fp),
        "exact_natural": bool(exact_natural),
        "L_coeffs": L,
        "L_nterms": pnterms(L),
    }
    if extra:
        rec.update(extra)
    return rec


# ---------------------------------------------------------------------------
# family constructors
# ---------------------------------------------------------------------------


def get_divisors(n):
    ds = []
    for d in range(1, math.isqrt(n) + 1):
        if n % d == 0:
            ds.append(d)
            if d * d != n:
                ds.append(n // d)
    return sorted(ds)


def fam_mult_subgroup(fx, B):
    p = fx["p"]
    if "primitive_root" not in fx:
        fx["primitive_root"] = primitive_root(p)
    g = fx["primitive_root"]
    kmax = min(p - 1, max(4 * B + 8, 24))
    divs = [k for k in get_divisors(p - 1) if B <= k <= kmax]
    best = None
    best_key = None
    for k in divs:
        h = pow(g, (p - 1) // k, p)
        H = sorted({pow(h, j, p) for j in range(k)})
        on = sorted(x for x in H if x in fx["orbit_set"])
        if len(on) < B:
            continue
        exact = (len(on) == k == B)
        key = (0 if exact else 1, abs(len(on) - B), k)
        if best_key is None or key < best_key or (key == best_key and pnterms([(-1) % p] + [0] * (k - 1) + [1]) < best["nat_nterms"]):
            nat = [(-1) % p] + [0] * (k - 1) + [1]
            best_key = key
            best = (k, H, on, nat, pnterms(nat), exact)
    if best is None:
        return None, f"no subgroup order k in [{B},{kmax}] with >={B} on-curve roots"
    k, H, on, nat, nterms, exact = best
    chosen = on[:B]
    desc = f"F_p^* subgroup H of order {k}, x^{k}=1 ({len(on)} on curve/{k})"
    return make_rec(fx, "mult_subgroup", chosen, desc, k, nterms, k, exact,
                    extra={"nat_poly": nat}), None


def fam_mobius_subgroup(fx, B):
    p = fx["p"]
    if "primitive_root" not in fx:
        fx["primitive_root"] = primitive_root(p)
    g = fx["primitive_root"]
    kmax = min(p - 1, max(4 * B + 8, 24))
    divs = [k for k in get_divisors(p - 1) if B <= k <= kmax]
    best = None
    best_key = None
    for k in divs:
        h = pow(g, (p - 1) // k, p)
        H = sorted({pow(h, j, p) for j in range(k)})
        rng = random.Random(f"{fx['name']}:mobius:{B}:{k}")
        trials = 50
        for _ in range(trials):
            a = rng.randrange(p)
            b = rng.randrange(p)
            c = rng.randrange(p)
            d = rng.randrange(p)
            if (a * d - b * c) % p == 0:
                continue
            vals = []
            ok = True
            for x in H:
                den = (c * x + d) % p
                if den == 0:
                    ok = False
                    break
                vals.append((a * x + b) * pow(den, -1, p) % p)
            if not ok:
                continue
            vals = sorted(set(vals))
            on = [y for y in vals if y in fx["orbit_set"]]
            if len(on) < B:
                continue
            exact = (len(on) == len(vals) == B)
            key = (0 if exact else 1, abs(len(on) - B), k)
            if best_key is not None and key > best_key:
                continue
            # natural polynomial: (b - d*y)^k - (c*y - a)^k = 0
            nat = psub(ppow([b % p, (-d) % p], k, p),
                       ppow([(-a) % p, c % p], k, p), p)
            nat_deg = pdegree(nat)
            nterms = pnterms(nat)
            if best_key is None or key < best_key or nterms < best[0]:
                best_key = key
                best = (nterms, nat_deg, k, (a, b, c, d), vals, on, exact)
    if best is None:
        return None, f"no Mobius image M(H) with >={B} on-curve roots (k<={kmax}, 50 M trials/k)"
    nterms, nat_deg, k, M, vals, on, exact = best
    chosen = on[:B]
    desc = f"M(H), |H|={k}, M=({M[0]}x+{M[1]})/({M[2]}x+{M[3]}), {len(on)} on curve/{len(vals)}"
    nat = psub(ppow([M[1] % p, (-M[3]) % p], k, p),
               ppow([(-M[0]) % p, M[2] % p], k, p), p)
    return make_rec(fx, "mobius_subgroup", chosen, desc, nat_deg, nterms,
                    len(vals), exact,
                    extra={"mobius": M, "nat_poly": nat}), None


def fam_dickson(fx, B):
    p = fx["p"]
    cache = fx.setdefault("_fiber_cache", {})
    NMAX = min(p - 1, max(4 * B + 8, 24))
    best = None
    best_key = None
    for c in (1, 2, 3):
        if c % p == 0:
            continue
        for n in range(2, NMAX + 1):
            key = ("dick", n, c)
            if key not in cache:
                coeff = dickson_poly(n, c, p)
                groups = {}
                for x in range(p):
                    v = peval(coeff, x, p)
                    groups.setdefault(v, []).append(x)
                cache[key] = (coeff, groups)
            coeff, groups = cache[key]
            for d, xs in groups.items():
                on = [x for x in xs if x in fx["orbit_set"]]
                if len(on) < B:
                    continue
                exact = (len(xs) == B and len(on) == B)
                key2 = (0 if exact else 1, abs(len(on) - B), n)
                if best_key is not None and key2 > best_key:
                    continue
                nat = psub_const(coeff, d, p)
                nterms = pnterms(nat)
                if best_key is None or key2 < best_key or nterms < best[0]:
                    best_key = key2
                    best = (nterms, n, c, d, xs, on, pdegree(nat), exact)
    if best is None:
        return None, f"no Dickson fibre D_n(x,c)=d with >={B} on-curve roots (n<={NMAX}, c=1,2,3)"
    nterms, n, c, d, xs, on, nat_deg, exact = best
    chosen = on[:B]
    desc = f"D_{n}(x,{c})={d} ({len(on)} on curve/{len(xs)} F_p roots)"
    nat = psub_const(dickson_poly(n, c, p), d, p)
    return make_rec(fx, "dickson_fiber", chosen, desc, nat_deg, nterms,
                    len(xs), exact, extra={"nat_poly": nat}), None


def fam_chebyshev(fx, B):
    p = fx["p"]
    cache = fx.setdefault("_fiber_cache", {})
    NMAX = min(p - 1, max(4 * B + 8, 24))
    best = None
    best_key = None
    for n in range(2, NMAX + 1):
        key = ("cheb", n, 1)
        if key not in cache:
            coeff = cheb_poly(n, p)
            groups = {}
            for x in range(p):
                v = peval(coeff, x, p)
                groups.setdefault(v, []).append(x)
            cache[key] = (coeff, groups)
        coeff, groups = cache[key]
        for d, xs in groups.items():
            on = [x for x in xs if x in fx["orbit_set"]]
            if len(on) < B:
                continue
            exact = (len(xs) == B and len(on) == B)
            key2 = (0 if exact else 1, abs(len(on) - B), n)
            if best_key is not None and key2 > best_key:
                continue
            nat = psub_const(coeff, d, p)
            nterms = pnterms(nat)
            if best_key is None or key2 < best_key or nterms < best[0]:
                best_key = key2
                best = (nterms, n, d, xs, on, pdegree(nat), exact)
    if best is None:
        return None, f"no Chebyshev fibre T_n(x)=d with >={B} on-curve roots (n<={NMAX})"
    nterms, n, d, xs, on, nat_deg, exact = best
    chosen = on[:B]
    desc = f"T_{n}(x)={d} ({len(on)} on curve/{len(xs)} F_p roots)"
    nat = psub_const(cheb_poly(n, p), d, p)
    return make_rec(fx, "chebyshev_fiber", chosen, desc, nat_deg, nterms,
                    len(xs), exact, extra={"nat_poly": nat}), None


def division_poly_diag(fx):
    p, a, b = fx["p"], fx["a"], fx["b"]
    f = [b % p, a % p, 0, 1 % p]
    # psi_3 = 3x^4 + 6a x^2 + 12b x - a^2
    psi3 = [(-a * a) % p, (12 * b) % p, (6 * a) % p, 0, 3 % p]
    psi3 = ptrim(psi3, p)
    # psi_4 = 4 y g(x), g = x^6 + 5a x^4 + 20b x^3 - 5a^2 x^2 - 4ab x - 8b^2 - a^3
    g = [(-8 * b * b - a ** 3) % p, (-4 * a * b) % p, (-5 * a * a) % p,
         (20 * b) % p, (5 * a) % p, 0, 1 % p]
    g = ptrim(g, p)
    # psi_5 = psi_4 * psi_2^3 - psi_3^3 = 32 f^2 g - psi_3^3
    psi5 = psub(pscale(pmul(pmul(f, f, p), g, p), 32, p),
                ppow(psi3, 3, p), p)
    items = [("psi_3", 3, psi3), ("psi_4/y(g)", 4, g), ("psi_5", 5, psi5)]
    parts = []
    for label, k, poly in items:
        roots = [x for x in range(p) if peval(poly, x, p) == 0]
        on = [x for x in roots if x in fx["orbit_set"]]
        parts.append(f"{label}:deg={pdegree(poly)},F_p_roots={len(roots)},on_E={len(on)}")
    return "division polynomial roots (" + "; ".join(parts) + ")"


def fam_division_poly(fx, B):
    diag = division_poly_diag(fx)
    # On prime-order curves with gcd(k,n)=1 there should be no rational torsion.
    p, a, b = fx["p"], fx["a"], fx["b"]
    f = [b % p, a % p, 0, 1 % p]
    psi3 = ptrim([(-a * a) % p, (12 * b) % p, (6 * a) % p, 0, 3 % p], p)
    g = ptrim([(-8 * b * b - a ** 3) % p, (-4 * a * b) % p, (-5 * a * a) % p,
               (20 * b) % p, (5 * a) % p, 0, 1 % p], p)
    psi5 = psub(pscale(pmul(pmul(f, f, p), g, p), 32, p), ppow(psi3, 3, p), p)
    # union of on-curve roots of psi_3, g, psi_5 (should be tiny/empty)
    on = set()
    for poly in (psi3, g, psi5):
        for x in range(p):
            if peval(poly, x, p) == 0 and x in fx["orbit_set"]:
                on.add(x)
    if len(on) < B:
        return None, diag + f" -> only {len(on)} on-curve torsion x's (<B={B})"
    chosen = sorted(on)[:B]
    return make_rec(fx, "division_poly_torsion", chosen,
                    "union of on-curve psi_k roots (unexpected)", 1, 1,
                    len(on), False), diag


def lattes_maps(fx):
    p, a, b = fx["p"], fx["a"], fx["b"]
    # x(2P) = N2/D2
    N2 = ptrim([(a * a) % p, (-8 * b) % p, (-2 * a) % p, 0, 1], p)
    D2 = ptrim([(4 * b) % p, (4 * a) % p, 0, 4], p)
    # x(3P) = x - psi2*psi4/psi3^2 = (x*psi3^2 - 8*f*g) / psi3^2
    f = ptrim([b % p, a % p, 0, 1], p)
    psi3 = ptrim([(-a * a) % p, (12 * b) % p, (6 * a) % p, 0, 3], p)
    g = ptrim([(-8 * b * b - a ** 3) % p, (-4 * a * b) % p, (-5 * a * a) % p,
               (20 * b) % p, (5 * a) % p, 0, 1], p)
    psi3sq = pmul(psi3, psi3, p)
    P3 = psub(pmul([0, 1], psi3sq, p), pscale(pmul(f, g, p), 8, p), p)
    Q3 = psi3sq
    return [("k=2", N2, D2, 4), ("k=3", P3, Q3, 9)]


def fam_lattes_pullback(fx, B):
    p = fx["p"]
    cache = fx.setdefault("_lattes_cache", {})
    best = None
    best_key = None
    for name, P, Q, deg in lattes_maps(fx):
        key = ("lattes", name)
        if key not in cache:
            groups = {}
            for x in range(p):
                den = peval(Q, x, p)
                if den == 0:
                    continue
                val = peval(P, x, p) * pow(den, -1, p) % p
                groups.setdefault(val, []).append(x)
            info = {}
            for val, xs in groups.items():
                on = [x for x in xs if x in fx["orbit_set"]]
                if on:
                    info[val] = (xs, on)
            cache[key] = (P, Q, deg, info)
        P, Q, deg, info = cache[key]
        # each on-curve target value has exactly one on-curve preimage x-orbit
        # for prime-order curves (multiplication by k is a bijection).
        tvals = sorted(info.keys(), key=lambda t: (len(info[t][0]), t))
        chosen_t = tvals[:B]
        on_union = []
        total_roots = 0
        for t in chosen_t:
            xs, on = info[t]
            total_roots += len(xs)
            on_union.extend(on)
        if len(on_union) < B:
            continue
        exact = (len(on_union) == B and total_roots == B)
        key2 = (0 if exact else 1, abs(len(on_union) - B), deg * len(chosen_t))
        if best_key is not None and key2 > best_key:
            continue
        nat = [1]
        for t in chosen_t:
            nat = pmul(nat, psub(P, pscale(Q, t, p), p), p)
        nterms = pnterms(nat)
        if best_key is None or key2 < best_key or nterms < best[0]:
            best_key = key2
            best = (nterms, name, deg, chosen_t, sorted(set(on_union)),
                    total_roots, pdegree(nat), exact, nat)
    if best is None:
        return None, "no Lattes pullback with >=B on-curve roots"
    nterms, name, deg, chosen_t, on_union, total_roots, nat_deg, exact, nat = best
    chosen = on_union[:B]
    desc = (f"{name} Lattes pullback of {len(chosen_t)} target x's "
            f"(natural deg={nat_deg}, {total_roots} F_p roots)")
    return make_rec(fx, "lattes_pullback", chosen, desc, nat_deg, nterms,
                    total_roots, exact,
                    extra={"lattes_k": name, "nat_poly": nat}), None


def rational_catalog(fx):
    p = fx["p"]
    cat = [
        ("x+1/x", [1, 0, 1], [0, 1], 2),
        ("x+2/x", [2, 0, 1], [0, 1], 2),
        ("(x^2+1)/(x+1)", [1, 0, 1], [1, 1], 2),
        ("(x^2+1)/(x+2)", [1, 0, 1], [2, 1], 2),
        ("(x^2+x+1)/(x+1)", [1, 1, 1], [1, 1], 2),
        ("x^3+x", [0, 1, 0, 1], [1], 3),
        ("x^3+2x+1", [1, 2, 0, 1], [1], 3),
        ("(x^3+2)/(x+1)", [2, 0, 0, 1], [1, 1], 3),
        ("(x^3+x+1)/(x+2)", [1, 1, 0, 1], [2, 1], 3),
    ]
    out = []
    for name, P, Q, deg in cat:
        P = [c % p for c in P]
        Q = [c % p for c in Q]
        if all(c == 0 for c in Q[1:]) and Q[0] == 0:
            continue
        out.append((name, P, Q, deg))
    return out


def fam_rational_fiber(fx, B):
    p = fx["p"]
    cache = fx.setdefault("_rat_cache", {})
    best = None
    best_key = None
    for name, P, Q, deg in rational_catalog(fx):
        key = ("rat", name)
        if key not in cache:
            groups = {}
            for x in range(p):
                den = peval(Q, x, p)
                if den == 0:
                    continue
                val = peval(P, x, p) * pow(den, -1, p) % p
                groups.setdefault(val, []).append(x)
            items = []
            for val, xs in groups.items():
                on = [x for x in xs if x in fx["orbit_set"]]
                if on:
                    items.append((val, xs, on))
            items.sort(key=lambda t: (-len(t[2]), t[0]))
            cache[key] = (P, Q, deg, items[:8])
        P, Q, deg, top = cache[key]
        if not top:
            continue
        for s in range(1, min(len(top), max(B, 2)) + 1):
            for combo in itertools.combinations(range(len(top)), s):
                on_union = []
                total_roots = 0
                for idx in combo:
                    val, xs, on = top[idx]
                    on_union.extend(on)
                    total_roots += len(xs)
                if len(on_union) < B:
                    continue
                exact = (len(on_union) == B and total_roots == B)
                key2 = (0 if exact else 1, abs(len(on_union) - B), deg * s)
                if best_key is not None and key2 > best_key:
                    continue
                # natural poly = prod (P - t Q)
                nat = [1]
                for idx in combo:
                    val = top[idx][0]
                    nat = pmul(nat, psub(P, pscale(Q, val, p), p), p)
                nterms = pnterms(nat)
                if best_key is None or key2 < best_key or nterms < best[0]:
                    best_key = key2
                    tvals = [top[idx][0] for idx in combo]
                    best = (nterms, name, deg, tvals, sorted(set(on_union)),
                            total_roots, pdegree(nat), exact, nat)
    if best is None:
        return None, "no rational-map target set with >=B on-curve roots in catalog"
    nterms, name, deg, tvals, on_union, total_roots, nat_deg, exact, nat = best
    chosen = on_union[:B]
    desc = (f"R={name}, targets {tvals} (deg={deg}, nat_deg={nat_deg}, "
            f"{total_roots} F_p roots)")
    return make_rec(fx, "rational_fiber", chosen, desc, nat_deg, nterms,
                    total_roots, exact, extra={"nat_poly": nat}), None


def fam_cm_glv_j0(fx, B):
    p, a, b, n = fx["p"], fx["a"], fx["b"], fx["n"]
    if a != 0:
        return None, "requires j=0 curve (a=0)"
    if p % 3 != 1:
        return None, "j=0 CM x->zeta*x requires p=1 mod 3"
    # find zeta of order 3
    zeta = None
    for z in range(2, p):
        if pow(z, 3, p) == 1:
            zeta = z
            break
    assert zeta is not None
    cosets = {}
    for x in range(1, p):
        c = pow(x, 3, p)
        cosets.setdefault(c, []).append(x)
    good = []
    for c, xs in cosets.items():
        if (c + b) % p == 0:
            continue
        if legendre((c + b) % p, p) == 1:
            good.append((c, sorted(xs)))
    good.sort()
    r = (B + 2) // 3
    if len(good) < r:
        return None, f"only {len(good)} on-curve <zeta>-cosets, need {r}"
    picked = good[:r]
    union = sorted(x for _, xs in picked for x in xs)
    nat = [1]
    for c, _ in picked:
        nat = pmul(nat, [(-c) % p, 0, 0, 1], p)
    nat_deg = pdegree(nat)
    nterms = pnterms(nat)
    exact = (len(union) == B)  # all roots on curve and exactly B selected
    chosen = union[:B]
    # GLV eigenvalue lambda: phi(x,y)=(zeta*x,y) = [lambda] on E
    gx, gy = fx["G"]
    phiG = ((zeta * gx) % p, gy % p)
    lam = None
    for k in range(1, n):
        if ec_mul_(k, fx["G"], p, a) == phiG:
            lam = k
            break
    assert lam is not None and pow(lam, 3, n) == 1 and lam != 1 % n
    desc = (f"j=0 CM: {r} <zeta>-coset(s) x^3=c, c={[c for c,_ in picked]}, "
            f"zeta={zeta}, lambda={lam} (deg={nat_deg}, {len(union)} on curve)")
    return make_rec(fx, "cm_glv_j0", chosen, desc, nat_deg, nterms,
                    len(union), exact,
                    extra={"cm_cosets": [c for c, _ in picked],
                           "zeta": zeta, "glv_lambda": lam,
                           "nat_poly": nat}), None


def fam_torus_projection(fx, B):
    p = fx["p"]
    # nonsquare d for F_{p^2} = F_p[sqrt(d)]
    d = None
    for cand in range(2, p):
        if legendre(cand, p) == -1:
            d = cand
            break
    assert d is not None

    def fmul(u, v):
        return ((u[0] * v[0] + d * u[1] * v[1]) % p,
                (u[0] * v[1] + u[1] * v[0]) % p)

    def fpow(u, e):
        R = (1, 0)
        A = u
        while e:
            if e & 1:
                R = fmul(R, A)
            A = fmul(A, A)
            e >>= 1
        return R

    def torus_elem(t):
        den = (t * t - d) % p
        if den == 0:
            return None
        inv = pow(den, -1, p)
        return (((t * t + d) * inv) % p, (2 * t * inv) % p)

    divs = [r for r in get_divisors(p + 1) if r >= max(2, B)]
    best = None
    best_key = None
    for r in divs:
        # find element of exact order r in norm-1 torus (order divides p+1)
        v = None
        for t in range(2, min(p, 200)):
            u = torus_elem(t)
            if u is None:
                continue
            cand = fpow(u, (p + 1) // r)
            if cand == (1, 0):
                continue
            ok = True
            for q in factorint_small(r):
                if fpow(cand, r // q) == (1, 0):
                    ok = False
                    break
            if ok:
                v = cand
                break
        if v is None:
            continue
        # projected values a = (u + u^{-1})/2 = a-coordinate
        A = set()
        cur = (1, 0)
        for _ in range(r):
            A.add(cur[0])
            cur = fmul(cur, v)
        A = sorted(A)
        on = [x for x in A if x in fx["orbit_set"]]
        if len(on) < B:
            continue
        exact = (len(on) == len(A) == B)
        key = (0 if exact else 1, abs(len(on) - B), r)
        if best_key is not None and key > best_key:
            continue
        nat = psub_const(cheb_poly(r, p), 1, p)  # T_r(x) - 1
        nterms = pnterms(nat)
        if best_key is None or key < best_key or nterms < best[0]:
            best_key = key
            best = (nterms, r, A, on, pdegree(nat), exact, nat)
    if best is None:
        return None, f"no T_2 torus subgroup r|(p+1) with >={B} on-curve projections"
    nterms, r, A, on, nat_deg, exact, nat = best
    chosen = on[:B]
    desc = (f"T_2 norm-1 torus subgroup r={r} | (p+1), a=(u+u^-1)/2; "
            f"{len(on)} on curve/{len(A)} projected values; nat T_r(x)-1")
    return make_rec(fx, "torus_projection", chosen, desc, nat_deg, nterms,
                    len(A), exact,
                    extra={"torus_r": r, "nat_poly": nat}), None


def fam_random_factor_base(fx, B, seed_tag="random_factor_base"):
    p = fx["p"]
    rng = random.Random(f"{fx['name']}:{seed_tag}:{B}")
    chosen = sorted(rng.sample(fx["orbit_xs"], B))
    L = pfrom_roots(chosen, p)
    desc = f"random {B} x-orbits (seed={seed_tag})"
    return make_rec(fx, "random_factor_base", chosen, desc, B, pnterms(L),
                    B, True, extra={"nat_poly": L})


def fam_random_encoding(fx, B, source):
    p = fx["p"]
    rng = random.Random(f"{fx['name']}:rand_encoding:{B}:{source['family']}")
    src = source["x_values"]
    for _ in range(6000):
        a = rng.randrange(p)
        b = rng.randrange(p)
        c = rng.randrange(p)
        d = rng.randrange(p)
        if (a * d - b * c) % p == 0:
            continue
        imgs = []
        ok = True
        for s in src:
            den = (c * s + d) % p
            if den == 0:
                ok = False
                break
            y = (a * s + b) * pow(den, -1, p) % p
            if y not in fx["orbit_set"]:
                ok = False
                break
            imgs.append(y)
        if ok and len(set(imgs)) == B:
            chosen = sorted(imgs)
            L = pfrom_roots(chosen, p)
            desc = (f"random PGL2({a},{b},{c},{d}) encoding of "
                    f"{source['family']} x-set")
            return make_rec(fx, "random_encoding_control", chosen, desc, B,
                            pnterms(L), B, source["exact_natural"],
                            extra={"encoding_source": source["family"],
                                   "nat_poly": L})
    # extremely unlikely fallback
    r = fam_random_factor_base(fx, B, seed_tag="encoding_fallback")
    r["family"] = "random_encoding_control"
    r["nat_desc"] = "fallback random (PGL2 encoding search failed)"
    return r


STRUCTURED_FUNCS = [
    ("mult_subgroup", fam_mult_subgroup),
    ("mobius_subgroup", fam_mobius_subgroup),
    ("dickson_fiber", fam_dickson),
    ("chebyshev_fiber", fam_chebyshev),
    ("division_poly_torsion", fam_division_poly),
    ("lattes_pullback", fam_lattes_pullback),
    ("rational_fiber", fam_rational_fiber),
    ("cm_glv_j0", fam_cm_glv_j0),
    ("torus_projection", fam_torus_projection),
]

FAMILY_ORDER = [n for n, _ in STRUCTURED_FUNCS] + [
    "random_factor_base", "random_encoding_control"]

CONSTRUCT_CACHE = {}


def construct_all(fx, B, use_cache=True):
    key = (fx["name"], B)
    if use_cache and key in CONSTRUCT_CACHE:
        return CONSTRUCT_CACHE[key]
    recs = {}
    diags = {}
    for name, fn in STRUCTURED_FUNCS:
        try:
            rec, diag = fn(fx, B)
        except Exception as exc:  # keep the scan running
            rec, diag = None, f"ERROR {type(exc).__name__}: {exc}"
        if rec is not None:
            recs[name] = rec
            if diag:
                diags[name] = diag
        else:
            diags[name] = diag or "not constructed"
    # controls
    recs["random_factor_base"] = fam_random_factor_base(fx, B)
    # choose a structured source for the random-encoding control: prefer an
    # exact natural description with fewest terms, else the sparsest record.
    structured = [recs[n] for n in FAMILY_ORDER if n in recs and n not in
                  ("random_factor_base", "random_encoding_control")]
    if structured:
        structured.sort(key=lambda r: (0 if r["exact_natural"] else 1,
                                       r["L_nterms"], r["nat_degree"],
                                       r["family"]))
        src = structured[0]
    else:
        src = recs["random_factor_base"]
    recs["random_encoding_control"] = fam_random_encoding(fx, B, src)
    if use_cache:
        CONSTRUCT_CACHE[key] = (recs, diags)
    return recs, diags


# ---------------------------------------------------------------------------
# exact signed m-sum enumeration and direct-table DLP
# ---------------------------------------------------------------------------


def signed_sum_table(fx, x_values, m):
    """dict: point -> signed tuple ((idx, +/-1), ...) using exactly m summands
    (repetition allowed).  Also returns the set of reachable x-coordinates."""
    p, a = fx["p"], fx["a"]
    pts = []
    for x in x_values:
        y = sqrt_mod(curve_rhs(fx, x), p)
        assert y is not None and y != 0
        pts.append((x, y))
    states = {None: ()}
    for _ in range(m):
        nxt = {}
        for S, tup in states.items():
            for i, (x, y) in enumerate(pts):
                for sg in (1, -1):
                    Q = (x, y if sg == 1 else (-y) % p)
                    R = ec_add(S, Q, p, a)
                    if R not in nxt:
                        nxt[R] = tup + ((i, sg),)
        states = nxt
    reach_x = {P[0] for P in states if P is not None}
    return states, reach_x


def sumset_coverage(fx, x_values, m):
    states, reach_x = signed_sum_table(fx, x_values, m)
    return len(reach_x), len(reach_x) / fx["num_x_orbits"], len(states)


def gauss_solve(rows, ncols, mod):
    A = [[v % mod for v in r] for r in rows]
    nr = len(A)
    rank = 0
    pivots = []
    for col in range(ncols):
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
                fac = A[r][col]
                A[r] = [(A[r][c] - fac * A[rank][c]) % mod
                        for c in range(ncols + 1)]
        pivots.append(col)
        rank += 1
    for r in range(rank, nr):
        if all(A[r][c] == 0 for c in range(ncols)) and A[r][ncols] % mod != 0:
            return None, rank
    if rank < ncols:
        return None, rank
    sol = [0] * ncols
    for r, col in enumerate(pivots):
        sol[col] = A[r][ncols]
    return sol, rank


def dlp_direct(fx, x_values, m, max_attempts=6000, seed_tag="dlp"):
    p, a, n = fx["p"], fx["a"], fx["n"]
    G, Q, alpha = fx["G"], fx["Q"], fx["alpha"]
    B = len(x_values)
    table, reach_x = signed_sum_table(fx, x_values, m)
    rng = random.Random(f"{fx['name']}:{seed_tag}:{B}:{m}")
    rows = []
    attempts = 0
    decomps = 0
    solved = False
    alpha_rec = None
    rank = 0
    t0 = time.perf_counter()
    while attempts < max_attempts and not solved:
        u = rng.randrange(1, n)
        v = rng.randrange(1, n)
        R = ec_add(ec_mul_(u, G, p, a), ec_mul_(v, Q, p, a), p, a)
        attempts += 1
        if R is None or R not in table:
            continue
        tup = table[R]
        decomps += 1
        row = [0] * (B + 2)
        for idx, sg in tup:
            row[idx] = (row[idx] + sg) % n
        row[B] = (-v) % n
        row[B + 1] = u % n
        rows.append(row)
        if len(rows) >= B + 1:
            sol, rank = gauss_solve(rows, B + 1, n)
            if sol is not None:
                cand = sol[B] % n
                if ec_mul_(cand, G, p, a) == Q:
                    alpha_rec = cand
                    solved = (cand == alpha)
                    if solved:
                        break
                else:
                    # wrong/incomplete rows: keep collecting
                    pass
    dt = time.perf_counter() - t0
    return {
        "attempts": attempts, "decomps": decomps, "rows": len(rows),
        "rank": rank, "nvars": B + 1, "solved": solved,
        "alpha_rec": alpha_rec, "time": dt,
        "table_entries": len(table), "reach_x": len(reach_x),
        "coverage": len(reach_x) / fx["num_x_orbits"],
        "p_dec_emp": decomps / attempts if attempts else 0.0,
    }


def dlp_cm_folded(fx, rec, m=3, max_attempts=2000):
    """GLV-folded relation collection for exact CM coset records.
    Unknowns are one log per <zeta>-coset (r) plus alpha, instead of B+1."""
    p, a, n = fx["p"], fx["a"], fx["n"]
    G, Q, alpha = fx["G"], fx["Q"], fx["alpha"]
    zeta = rec["zeta"]
    lam = rec["glv_lambda"]
    coset_cs = list(rec["cm_cosets"])
    r = len(coset_cs)
    xs = rec["x_values"]
    # base point per coset: canonical point at the smallest x in that coset
    base = {}
    for c in coset_cs:
        in_coset = sorted(x for x in xs if pow(x, 3, p) == c)
        base[c] = in_coset[0]
    # map each chosen x to (coset index, coefficient of coset log)
    item_info = []
    for x in xs:
        c = pow(x, 3, p)
        j = coset_cs.index(c)
        x0 = base[c]
        y0 = sqrt_mod(curve_rhs(fx, x0), p)
        # find t with zeta^t * x0 == x
        t = None
        for tt in range(3):
            if pow(zeta, tt, p) * x0 % p == x:
                t = tt
                break
        assert t is not None
        y = sqrt_mod(curve_rhs(fx, x), p)
        sgn = 1 if y == y0 % p else -1
        assert y == y0 % p or y == (-y0) % p
        coeff = (sgn * pow(lam, t, n)) % n
        item_info.append((j, coeff))
    # signed m-sum table
    pts = []
    for x in xs:
        y = sqrt_mod(curve_rhs(fx, x), p)
        pts.append((x, y))
    states = {None: ()}
    for _ in range(m):
        nxt = {}
        for S, tup in states.items():
            for i, (x, y) in enumerate(pts):
                for sg in (1, -1):
                    Qp = (x, y if sg == 1 else (-y) % p)
                    R = ec_add(S, Qp, p, a)
                    if R not in nxt:
                        nxt[R] = tup + ((i, sg),)
        states = nxt
    rng = random.Random(f"{fx['name']}:folded:{r}:{m}")
    rows = []
    attempts = 0
    solved = False
    rank = 0
    alpha_rec = None
    ncols = r + 1
    while attempts < max_attempts and not solved:
        u = rng.randrange(1, n)
        v = rng.randrange(1, n)
        R = ec_add(ec_mul_(u, G, p, a), ec_mul_(v, Q, p, a), p, a)
        attempts += 1
        if R is None or R not in states:
            continue
        tup = states[R]
        row = [0] * (ncols + 1)
        for idx, sg in tup:
            j, coeff = item_info[idx]
            row[j] = (row[j] + sg * coeff) % n
        row[r] = (-v) % n
        row[ncols] = u % n
        rows.append(row)
        if len(rows) >= ncols:
            sol, rank = gauss_solve(rows, ncols, n)
            if sol is not None:
                cand = sol[r] % n
                if ec_mul_(cand, G, p, a) == Q:
                    alpha_rec = cand
                    solved = (cand == alpha)
                    if solved:
                        break
    return {"attempts": attempts, "rows": len(rows), "rank": rank,
            "nvars": ncols, "solved": solved, "alpha_rec": alpha_rec,
            "unknown_cosets": r, "table_entries": len(states)}


# ---------------------------------------------------------------------------
# SymPy S3-chain Groebner worker
# ---------------------------------------------------------------------------


def worker(spec):
    import sympy as sp
    print("READY", flush=True)
    p, a, b, m = spec["p"], spec["a"], spec["b"], spec["m"]
    coeffs = spec["L_coeffs"]  # low-to-high, monic degree B
    tv = spec["target"]
    x = [sp.Symbol(f"x{i}") for i in range(1, m + 1)]
    s = [sp.Symbol(f"s{i}") for i in range(1, m - 1)]

    def S3(A, Bv, C):
        return sp.expand(
            (A - Bv) ** 2 * C ** 2
            - 2 * ((A + Bv) * (A * Bv + a) + 2 * b) * C
            + (A * Bv - a) ** 2
            - 4 * b * (A + Bv)
        )

    def Lp(z):
        return sp.expand(sum(sp.Integer(c % p) * z ** i
                             for i, c in enumerate(coeffs)))

    T = sp.Integer(tv)
    if m == 2:
        eqs = [S3(x[0], x[1], T)]
    elif m == 3:
        eqs = [S3(x[0], x[1], s[0]), S3(s[0], x[2], T)]
    else:
        eqs = [S3(x[0], x[1], s[0]), S3(s[0], x[2], s[1]),
               S3(s[1], x[3], T)]
    eqs += [Lp(xi) for xi in x]
    vars_ = x + s
    t0 = time.perf_counter()
    G = sp.groebner(eqs, *vars_, order="lex", modulus=p)
    dt = time.perf_counter() - t0
    exprs = [g.as_expr() for g in G.polys]
    is_unit = (len(G.polys) == 1 and sp.simplify(exprs[0] - 1) == 0)
    max_deg = 0
    total_terms = 0
    max_terms = 0
    univ = []  # (variable name, degree)
    for e in exprs:
        try:
            P = sp.Poly(e, *vars_, domain=sp.GF(p))
            if P.is_zero:
                continue
            d = P.total_degree()
            nt = len(P.terms())
        except Exception:
            d, nt = 0, 0
        max_deg = max(max_deg, d)
        total_terms += nt
        max_terms = max(max_terms, nt)
        fs = e.free_symbols
        if len(fs) == 1:
            v = next(iter(fs))
            try:
                degv = sp.Poly(e, v, modulus=p).degree()
                univ.append((str(v), int(degv)))
            except Exception:
                pass
    last_name = str(vars_[-1])
    last_degs = [d for nm, d in univ if nm == last_name]
    if last_degs:
        elim_deg = max(last_degs)
    elif univ:
        elim_deg = max(d for _, d in univ)
    else:
        elim_deg = 0
    out = {
        "time": dt, "is_unit": bool(is_unit), "n_polys": len(G.polys),
        "max_deg": int(max_deg), "total_terms": int(total_terms),
        "max_terms": int(max_terms), "elim_deg": int(elim_deg),
        "univ": univ[:6],
    }
    print(json.dumps(out))


def _kill_tree(proc):
    try:
        subprocess.run(["taskkill", "/F", "/T", "/PID", str(proc.pid)],
                       capture_output=True, timeout=10)
    except Exception:
        pass
    try:
        proc.kill()
    except Exception:
        pass


def run_gb_job(spec, timeout=8.0, startup_timeout=120.0):
    """Run one SymPy GB job in a subprocess.  The timeout applies to the GB
    computation after the worker prints READY (so slow SymPy imports under
    machine load are not misclassified as elimination timeouts)."""
    cmd = [sys.executable, os.path.abspath(__file__), "--worker",
           json.dumps(spec)]
    t0 = time.perf_counter()
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE,
                            stderr=subprocess.PIPE, text=True, bufsize=1)
    lines = queue.Queue()

    def reader():
        try:
            for ln in proc.stdout:
                lines.put(ln)
        except Exception:
            pass
        lines.put(None)

    th = threading.Thread(target=reader, daemon=True)
    th.start()
    ready = False
    try:
        while True:
            ln = lines.get(timeout=startup_timeout)
            if ln is None:
                break
            if ln.strip() == "READY":
                ready = True
                break
    except queue.Empty:
        pass
    if not ready:
        _kill_tree(proc)
        try:
            proc.wait(timeout=5)
        except Exception:
            pass
        return {"error": "worker did not become ready (startup timeout)",
                "wall": time.perf_counter() - t0}
    result_line = None
    t_ready = time.perf_counter()
    try:
        while True:
            ln = lines.get(timeout=timeout)
            if ln is None:
                break
            if ln.strip():
                result_line = ln
                break
    except queue.Empty:
        _kill_tree(proc)
        try:
            proc.wait(timeout=5)
        except Exception:
            pass
        return {"timeout": True, "wall": time.perf_counter() - t0,
                "compute_wall": time.perf_counter() - t_ready}
    try:
        proc.wait(timeout=5)
    except Exception:
        _kill_tree(proc)
    wall = time.perf_counter() - t0
    if result_line is None:
        try:
            err = (proc.stderr.read() or "")[-400:]
        except Exception:
            err = ""
        return {"error": "no result line " + err, "wall": wall}
    try:
        out = json.loads(result_line)
    except Exception:
        return {"error": result_line[:300], "wall": wall}
    out["wall"] = wall
    out["compute_wall"] = time.perf_counter() - t_ready
    return out


def reachable_target(fx, x_values, m, seed_tag):
    p, a, b = fx["p"], fx["a"], fx["b"]
    pts = []
    for x in x_values:
        y = sqrt_mod(curve_rhs(fx, x), p)
        pts.append((x, y))
    rng = random.Random(f"{fx['name']}:{seed_tag}:{m}:target")
    for _ in range(20000):
        R = None
        for _ in range(m):
            P = rng.choice(pts)
            if rng.random() < 0.5:
                P = (P[0], (-P[1]) % p)
            R = ec_add(R, P, p, a)
        if R is not None:
            return R[0]
    raise RuntimeError("could not build reachable target")


# ---------------------------------------------------------------------------
# main experiment
# ---------------------------------------------------------------------------


def fmt_t(x):
    if x is None:
        return "n/a"
    return f"{x:.3f}"


def main():
    fixtures = make_fixtures()
    print("=" * 100)
    print("STRUCTURED ALGEBRAIC FACTOR-BASE SCAN (TOY, PRIME-FIELD CURVES)")
    print("=" * 100)
    print("Families: multiplicative subgroup / Mobius image / Dickson fiber /")
    print("Chebyshev fiber / division-poly torsion / Lattes pullback / rational-map")
    print("fiber / j=0 CM-GLV coset / T_2 torus projection + random factor base +")
    print("random-PGL2-encoding control.")
    print("All curves have prime order n = #E(F_p) (cofactor 1), so on-curve x")
    print("orbits are exactly the factor-base x-orbits.")
    print()
    print("Fixtures:")
    print(f"  {'name':7s} {'p':>5s} {'a':>5s} {'b':>5s} {'n':>5s} {'alpha':>6s} {'|X|':>5s}")
    for name, fx in fixtures.items():
        print(f"  {name:7s} {fx['p']:5d} {fx['a']:5d} {fx['b']:5d} "
              f"{fx['n']:5d} {fx['alpha']:6d} {fx['num_x_orbits']:5d}")
    print("  (# x-orbits = (n-1)/2; target Q = alpha*G verified in all fixtures)")
    print()

    # ------------------------------------------------------------------
    # 1. Family construction and defining-polynomial statistics
    # ------------------------------------------------------------------
    print("#" * 100)
    print("SECTION 1. CONSTRUCTION / DEFINING-POLYNOMIAL STATISTICS")
    print("#" * 100)
    print("nat_deg/nat_terms = degree/#nonzero terms of the family's natural")
    print("defining polynomial; exact = natural F_p roots are exactly the B chosen")
    print("on-curve roots; L_terms = #terms of L_S(z)=prod(z-x).")
    print()
    print("--- T101 (p=101,a=59,b=6,n=107), B=2..5 ---")
    print(f"{'B':>2} {'family':24s} {'nat_deg':>7} {'nat_nt':>6} {'nat_Fp':>6} "
          f"{'exact':>5} {'L_nt':>4}  natural description")
    for B in (2, 3, 4, 5):
        recs, diags = construct_all(fixtures["T101"], B)
        for fam in FAMILY_ORDER:
            if fam in recs:
                r = recs[fam]
                print(f"{B:2d} {fam:24s} {r['nat_degree']:7d} {r['nat_nterms']:6d} "
                      f"{r['nat_roots_fp']:6d} {str(r['exact_natural']):>5} "
                      f"{r['L_nterms']:4d}  {r['nat_desc']}")
        for fam in ("division_poly_torsion", "cm_glv_j0"):
            if fam not in recs and fam in diags:
                print(f"{B:2d} {fam:24s}  n/a  [{diags[fam]}]")
        # print other diagnostics briefly once per B
        for fam, dg in diags.items():
            if fam not in ("division_poly_torsion", "cm_glv_j0"):
                print(f"{B:2d} {fam:24s}  diag: {dg[:140]}")
    print()
    print("--- T1009 (p=1009,a=1,b=14,n=1013), B=3 (construction for sumset/DLP) ---")
    recs1009, diags1009 = construct_all(fixtures["T1009"], 3)
    print(f"{'family':24s} {'nat_deg':>7} {'nat_nt':>6} {'nat_Fp':>6} {'exact':>5} "
          f"{'L_nt':>4}  natural description")
    for fam in FAMILY_ORDER:
        if fam in recs1009:
            r = recs1009[fam]
            print(f"{fam:24s} {r['nat_degree']:7d} {r['nat_nterms']:6d} "
                  f"{r['nat_roots_fp']:6d} {str(r['exact_natural']):>5} "
                  f"{r['L_nterms']:4d}  {r['nat_desc'][:80]}")
        elif fam in diags1009:
            print(f"{fam:24s}  n/a  [{diags1009[fam][:120]}]")
    print()
    for name in ("J0_67", "J0_103", "J0_109"):
        fx = fixtures[name]
        recs, diags = construct_all(fx, 3)
        r = recs.get("cm_glv_j0")
        print(f"--- {name} (j=0, p={fx['p']}, b={fx['b']}, n={fx['n']}), B=3: "
              f"CM record nat_deg={r['nat_degree']}, nat_nt={r['nat_nterms']}, "
              f"exact={r['exact_natural']}, L_nt={r['L_nterms']}, lambda={r['glv_lambda']} ---")
    print()

    # ------------------------------------------------------------------
    # 2. Exact signed m-sum coverage (T1009) vs random controls
    # ------------------------------------------------------------------
    print("#" * 100)
    print("SECTION 2. EXACT SIGNED m-SUM COVERAGE ON T1009 (n=1013, |X|=506)")
    print("#" * 100)
    fx1009 = fixtures["T1009"]
    configs = [(2, 3), (3, 3), (4, 3), (5, 3), (2, 4), (3, 4)]
    # random control mean/std over 5 seeds
    rand_ctrl = {}
    for (B, m) in configs:
        covs = []
        for s in range(5):
            r = fam_random_factor_base(fx1009, B, seed_tag=f"ctrl{s}")
            _, cov, _ = sumset_coverage(fx1009, r["x_values"], m)
            covs.append(cov)
        mean = sum(covs) / len(covs)
        std = math.sqrt(sum((v - mean) ** 2 for v in covs) / len(covs))
        rand_ctrl[(B, m)] = (mean, std, covs)
    print("Coverage = fraction of the 506 x-orbits of E(F_p) hit by signed m-sums")
    print("of the B factor-base x-orbits (repetition/signs allowed).")
    print("Entry format: coverage (ratio to random-control mean).")
    print()
    hdr = "family".ljust(24)
    for (B, m) in configs:
        hdr += f"  m{m}B{B}       "
    print(hdr)
    print("random control mean+/-std:".ljust(24) + "".join(
        f"  {rand_ctrl[(B,m)][0]:.3f}+/-{rand_ctrl[(B,m)][1]:.3f}" for (B, m) in configs))
    cover_store = {}
    for fam in FAMILY_ORDER:
        line = f"{fam:24s}"
        any_row = False
        for (B, m) in configs:
            recs, diags = construct_all(fx1009, B)
            if fam not in recs:
                line += "  n/a          "
                continue
            any_row = True
            xv = recs[fam]["x_values"]
            nreach, cov, nstates = sumset_coverage(fx1009, xv, m)
            cover_store[(fam, B, m)] = (nreach, cov, nstates)
            mean, std, _ = rand_ctrl[(B, m)]
            ratio = cov / mean if mean else 0.0
            line += f"  {cov:.3f}({ratio:.2f})"
        print(line)
    print()
    print("Raw reachable x-orbit counts on T1009 (m=3):")
    print(f"{'family':24s} " + " ".join(f"B{B}    " for B in (2, 3, 4, 5)))
    for fam in FAMILY_ORDER:
        line = f"{fam:24s} "
        for B in (2, 3, 4, 5):
            v = cover_store.get((fam, B, 3))
            line += f"{v[0]:5d}  " if v else "  n/a  "
        print(line)
    print()
    print("CM / GLV sumset coverage on j=0 fixtures, B=3 (m=3 and m=4):")
    for name in ("J0_67", "J0_109", "J0_103"):
        fx = fixtures[name]
        recs, _ = construct_all(fx, 3)
        cm = recs["cm_glv_j0"]
        # random mean over 5 seeds
        for m in (3, 4):
            covs = []
            for s in range(5):
                r = fam_random_factor_base(fx, 3, seed_tag=f"ctrl{s}")
                _, cov, _ = sumset_coverage(fx, r["x_values"], m)
                covs.append(cov)
            mean = sum(covs) / len(covs)
            _, cmcov, _ = sumset_coverage(fx, cm["x_values"], m)
            print(f"  {name:6s} m={m}: CM coset coverage={cmcov:.3f} "
                  f"({len(cm['x_values'])} x's) vs random mean={mean:.3f} ratio={cmcov/mean:.2f}")
    print()

    # ------------------------------------------------------------------
    # 3. Groebner chain elimination scan with per-job timeouts
    # ------------------------------------------------------------------
    print("#" * 100)
    print("SECTION 3. S3-CHAIN LEX GROEBNER ELIMINATION (SymPy, per-job timeout)")
    print("#" * 100)
    print("Chain: S3(x1,x2,s1), S3(s1,x3,s2), ... , S3(...,xm,T) plus exact")
    print("L_S(x_i)=0; fixed reachable target T=x(R).  Times are GB-only seconds.")
    print("TO = timeout.  elim_deg = degree of univariate last-variable eliminant;")
    print("terms = total terms in lex basis (sparsity/density proxy).")
    print()
    GB_TIMEOUT = 8.0
    gb_results = {}

    def run_and_store(fx, fam, rec, B, m, timeout=GB_TIMEOUT, tag="exact"):
        tv = reachable_target(fx, rec["x_values"], m, f"{fam}:{B}:{m}:{tag}")
        spec = {"p": fx["p"], "a": fx["a"], "b": fx["b"], "m": m,
                "L_coeffs": rec["L_coeffs"], "target": tv}
        res = run_gb_job(spec, timeout=timeout)
        res["target"] = tv
        res["B"] = B
        res["m"] = m
        gb_results[(fx["name"], fam, B, m, tag)] = res
        return res

    # 3a. T101 B=2,3; m=3,4; all constructed families
    for B in (2, 3):
        recs, _ = construct_all(fixtures["T101"], B)
        for m in (3, 4):
            for fam in FAMILY_ORDER:
                if fam in recs:
                    run_and_store(fixtures["T101"], fam, recs[fam], B, m)

    print("--- T101 (p=101), B=2 and B=3 ---")
    print(f"{'B':>2} {'m':>2} {'family':24s} {'status':>8} {'gb_t':>7} {'wall':>6} "
          f"{'polys':>5} {'maxdeg':>6} {'elimdeg':>7} {'terms':>6} {'maxnt':>5}")
    for B in (2, 3):
        for m in (3, 4):
            for fam in FAMILY_ORDER:
                res = gb_results.get(("T101", fam, B, m, "exact"))
                if res is None:
                    continue
                if res.get("timeout"):
                    print(f"{B:2d} {m:2d} {fam:24s} {'TO':>8} {'n/a':>7} "
                          f"{res['wall']:6.2f}  n/a")
                elif "error" in res:
                    print(f"{B:2d} {m:2d} {fam:24s} {'ERR':>8} {'n/a':>7} "
                          f"{res['wall']:6.2f}  {res['error'][:60]}")
                else:
                    print(f"{B:2d} {m:2d} {fam:24s} {'ok':>8} {res['time']:7.3f} "
                          f"{res['wall']:6.2f} {res['n_polys']:5d} {res['max_deg']:6d} "
                          f"{res['elim_deg']:7d} {res['total_terms']:6d} {res['max_terms']:5d}")
    print()

    # 3b. J0_67 B=3: m=3 all families, m=4 for a subset
    fx67 = fixtures["J0_67"]
    recs67, _ = construct_all(fx67, 3)
    for fam in FAMILY_ORDER:
        if fam in recs67:
            run_and_store(fx67, fam, recs67[fam], 3, 3)
    for fam in ("cm_glv_j0", "random_factor_base", "random_encoding_control",
                "dickson_fiber"):
        if fam in recs67:
            run_and_store(fx67, fam, recs67[fam], 3, 4)
    print("--- J0_67 (j=0, p=67,a=0,b=7,n=79), B=3 ---")
    print(f"{'m':>2} {'family':24s} {'status':>8} {'gb_t':>7} {'wall':>6} "
          f"{'polys':>5} {'maxdeg':>6} {'elimdeg':>7} {'terms':>6} {'maxnt':>5}")
    for m in (3, 4):
        for fam in FAMILY_ORDER:
            res = gb_results.get(("J0_67", fam, 3, m, "exact"))
            if res is None:
                continue
            if res.get("timeout"):
                print(f"{m:2d} {fam:24s} {'TO':>8} {'n/a':>7} {res['wall']:6.2f}  n/a")
            elif "error" in res:
                print(f"{m:2d} {fam:24s} {'ERR':>8} {'n/a':>7} {res['wall']:6.2f}  {res['error'][:60]}")
            else:
                print(f"{m:2d} {fam:24s} {'ok':>8} {res['time']:7.3f} {res['wall']:6.2f} "
                      f"{res['n_polys']:5d} {res['max_deg']:6d} {res['elim_deg']:7d} "
                      f"{res['total_terms']:6d} {res['max_terms']:5d}")
    print()

    # CM on J0_103 and J0_109 B=3 m=3
    for name in ("J0_103", "J0_109"):
        fx = fixtures[name]
        recs, _ = construct_all(fx, 3)
        for fam in ("cm_glv_j0", "random_factor_base", "random_encoding_control"):
            if fam in recs:
                run_and_store(fx, fam, recs[fam], 3, 3)
    print("--- CM-GLV vs controls on J0_103 (p=103,n=97) and J0_109 (p=109,n=127), B=3,m=3 ---")
    for name in ("J0_103", "J0_109"):
        for fam in ("cm_glv_j0", "random_factor_base", "random_encoding_control"):
            res = gb_results.get((name, fam, 3, 3, "exact"))
            if res is None:
                continue
            if res.get("timeout"):
                print(f"{name:6s} {fam:24s} TO > {GB_TIMEOUT}s")
            elif "error" in res:
                print(f"{name:6s} {fam:24s} ERR {res['error'][:60]}")
            else:
                print(f"{name:6s} {fam:24s} gb={res['time']:.3f}s polys={res['n_polys']} "
                      f"maxdeg={res['max_deg']} elimdeg={res['elim_deg']} terms={res['total_terms']}")
    print()

    # 3c. Raw natural equation vs exact L_S (does sparsity/degree survive?)
    print("--- Raw natural equation vs exact L_S on T101, B=3, m=3 (timeout 10s) ---")
    recs3, _ = construct_all(fixtures["T101"], 3)
    raw_candidates = []
    for fam in ("torus_projection", "lattes_pullback", "mult_subgroup",
                "mobius_subgroup", "rational_fiber", "dickson_fiber",
                "chebyshev_fiber"):
        r = recs3.get(fam)
        if r and r.get("nat_poly") is not None and r["nat_degree"] > 3:
            raw_candidates.append((fam, r))
    raw_candidates = raw_candidates[:3]
    if not raw_candidates:
        print("  (no family record with natural degree > B)")
    for fam, r in raw_candidates:
        nat_poly = r["nat_poly"]
        tv = reachable_target(fixtures["T101"], r["x_values"], 3,
                              f"{fam}:{3}:3:raw")
        spec = {"p": fixtures["T101"]["p"], "a": fixtures["T101"]["a"],
                "b": fixtures["T101"]["b"], "m": 3,
                "L_coeffs": nat_poly, "target": tv}
        res = run_gb_job(spec, timeout=10.0)
        exact = gb_results.get(("T101", fam, 3, 3, "exact"))
        exact_s = ("TO" if exact.get("timeout")
                   else (fmt_t(exact.get("time")) + "s"
                         if "error" not in exact else "ERR"))
        if res.get("timeout"):
            raw_s = "TO(>10s)"
        elif "error" in res:
            raw_s = "ERR " + res["error"][:40]
        else:
            raw_s = (f"{res['time']:.3f}s polys={res['n_polys']} "
                     f"maxdeg={res['max_deg']} terms={res['total_terms']}")
        print(f"  {fam}: natural deg={pdegree(nat_poly)}, "
              f"F_p roots={r['nat_roots_fp']}, on-curve roots={len(r['x_values'])}; "
              f"exact L_S(m3)={exact_s}; natural-equation(m3)={raw_s}")
    print()

    # ------------------------------------------------------------------
    # 4. Direct-table DLP recovery
    # ------------------------------------------------------------------
    print("#" * 100)
    print("SECTION 4. DIRECT-TABLE DLP RECOVERY (relation rank and alpha recovery)")
    print("#" * 100)
    dlp_results = {}
    for fname in ("T1009", "T211"):
        fx = fixtures[fname]
        B, m = 3, 3
        recs, _ = construct_all(fx, B)
        for fam in FAMILY_ORDER:
            if fam not in recs:
                continue
            res = dlp_direct(fx, recs[fam]["x_values"], m,
                             seed_tag=f"dlp:{fname}")
            dlp_results[(fname, fam)] = res
        print(f"--- {fname} (p={fx['p']}, n={fx['n']}), B={B}, m={m} ---")
        print(f"{'family':24s} {'attempts':>8} {'decomps':>7} {'rank':>7} "
              f"{'solved':>6} {'time_s':>7} {'p_dec_emp':>9} {'p_coverage':>10}")
        for fam in FAMILY_ORDER:
            res = dlp_results.get((fname, fam))
            if res is None:
                continue
            print(f"{fam:24s} {res['attempts']:8d} {res['decomps']:7d} "
                  f"{str(res['rank'])+'/'+str(res['nvars']):>7s} "
                  f"{str(res['solved']):>6s} {res['time']:7.3f} "
                  f"{res['p_dec_emp']:9.3f} {res['coverage']:10.3f}")
        print()
    # CM j=0 DLP
    print("--- CM-GLV vs random on j=0 fixtures, B=3, m=3 ---")
    for name in ("J0_67", "J0_109", "J0_103"):
        fx = fixtures[name]
        recs, _ = construct_all(fx, 3)
        cm = recs["cm_glv_j0"]
        res = dlp_direct(fx, cm["x_values"], 3, seed_tag=f"dlp:{name}")
        fold = dlp_cm_folded(fx, cm, m=3)
        rr = fam_random_factor_base(fx, 3, seed_tag="dlp_rand")
        resr = dlp_direct(fx, rr["x_values"], 3, seed_tag=f"dlp:{name}")
        print(f"  {name:6s} CM: attempts={res['attempts']} rank={res['rank']}/{res['nvars']} "
              f"solved={res['solved']} cov={res['coverage']:.3f}; "
              f"GLV-folded: rows={fold['rows']} rank={fold['rank']}/{fold['nvars']} "
              f"solved={fold['solved']} (unknowns r={fold['unknown_cosets']}+alpha); "
              f"random: attempts={resr['attempts']} solved={resr['solved']} cov={resr['coverage']:.3f}")
    print()

    # ------------------------------------------------------------------
    # 5. Scoring / total construction cost per independent relation
    # ------------------------------------------------------------------
    print("#" * 100)
    print("SECTION 5. SCORING TABLE (B=3, m=3; T101 elimination on T1009 coverage)")
    print("#" * 100)
    print("p_dec = exact signed 3-sum coverage fraction on T1009 (control for a")
    print("random target).  GB_rel = GB_m3_time / p_dec = proxy seconds per")
    print("accepted relation (ignores defining-poly cost and target generation).")
    print("Direct table build T_m = sum_{j=1..m} (2B)^j group additions = 258 for")
    print("B=3,m=3; direct_rel = T_m/(B+1) + 1/p_dec = amortized group-add proxy")
    print("per independent relation (B+1 relations needed, one hash lookup/target).")
    print()
    print(f"{'family':24s} {'nat_deg/nt':>10} {'exact':>5} {'L_nt':>4} "
          f"{'cov_m3':>7} {'rnd_r':>5} {'GB_m3':>7} {'GB_rel':>8} {'dir_rel':>8} {'DLP':>5}")
    recs3_1009, _ = construct_all(fx1009, 3)
    recs3_101, _ = construct_all(fixtures["T101"], 3)
    T_m = sum((2 * 3) ** j for j in range(1, 4))  # 6+36+216=258
    for fam in FAMILY_ORDER:
        r = recs3_1009.get(fam)
        if r is None:
            continue
        cov = cover_store.get((fam, 3, 3), (0, 0.0, 0))[1]
        mean = rand_ctrl[(3, 3)][0]
        res = gb_results.get(("T101", fam, 3, 3, "exact"))
        gbt = "TO" if (res is None or res.get("timeout")) else f"{res['time']:.3f}"
        if res is not None and not res.get("timeout") and "error" not in res and cov > 0:
            gbrel = f"{res['time'] / cov:.2f}"
        else:
            gbrel = "TO"
        dirrel = f"{T_m / 4 + 1.0 / cov:.1f}" if cov > 0 else "n/a"
        dlp = dlp_results.get(("T1009", fam), {})
        dlpstr = "Y" if dlp.get("solved") else ("N" if dlp else "n/a")
        r101 = recs3_101.get(fam)
        nd = f"{r101['nat_degree']}/{r101['nat_nterms']}" if r101 else "n/a"
        ex = str(r101["exact_natural"]) if r101 else "n/a"
        lnt = r101["L_nterms"] if r101 else 0
        print(f"{fam:24s} {nd:>10} {ex:>5} {lnt:4d} {cov:7.3f} {cov/mean if mean else 0:5.2f} "
              f"{gbt:>7} {gbrel:>8} {dirrel:>8} {dlpstr:>5}")
    print()
    print("CM-GLV scoring on J0_67 (B=3,m=3):")
    cm = recs67["cm_glv_j0"]
    _, cmcov, _ = sumset_coverage(fx67, cm["x_values"], 3)
    cmr = gb_results.get(("J0_67", "cm_glv_j0", 3, 3, "exact"))
    print(f"  nat_deg={cm['nat_degree']} nat_nt={cm['nat_nterms']} exact={cm['exact_natural']} "
          f"L_nt={cm['L_nterms']} cov={cmcov:.3f} "
          f"GB={(cmr['time'] if cmr and not cmr.get('timeout') else None)}s "
          f"GB/relation={(cmr['time']/cmcov if cmr and not cmr.get('timeout') else None)} "
          f"GLV-folded unknowns=1+alpha (vs 3+alpha), solved={dlp_cm_folded(fx67, cm, 3)['solved']}")
    print()

    print("=" * 100)
    print("SUMMARY OF SYMBOLIC VERDICTS (details in STRUCTURED_FACTOR_BASE_SCAN_TOY.md)")
    print("=" * 100)
    verdicts = [
        ("mult_subgroup", "x^k-1 sparse binomial; on-curve intersection ~k/2 splits E/twist; exact L_S degree B is a factor, dense; elimination/sumset generic."),
        ("mobius_subgroup", "(b-dx)^k-(cx-a)^k degree k; birational PGL2 change does not preserve E group law; roots split curve/twist; no gain over random."),
        ("dickson_fiber", "D_n(u+c/u,c)=u^n+(c/u)^n; sparse parity polynomial degree n; generic fibres have ~n/2 curve roots; exact L_S degree B loses sparsity; sumset generic."),
        ("chebyshev_fiber", "T_n(cos)=cos(n theta)=D_n(2x,1)/2; same degree/sparsity mechanism as Dickson; critical fibres have repeated roots and still need QR filter."),
        ("division_poly_torsion", "psi_k degree ~k^2/2; prime-order E(F_p) has no rational k-torsion for gcd(k,n)=1; F_p roots lie off E/twist; no factor base."),
        ("lattes_pullback", "[k] bijective on prime-order E(F_p): pullback of s target x's has exactly s on-curve x's and natural degree k^2*s (4B/9B); worse than generic."),
        ("rational_fiber", "degree-d map fibre has <=d roots; defining degree |T|d>=B; unrelated to E addition; roots split curve/twist; exact L_S dense; sumset generic."),
        ("cm_glv_j0", "j=0 coset x^3=c is entirely on E or twist (since y^2=c+b); exact poly in x^3, B/3+1 terms (only B=3 single coset is 2-term); GLV folds unknowns 3x, constant factors only; no exponent gain."),
        ("torus_projection", "T_2 norm-1 subgroup projection a=(u+u^-1)/2 gives critical Chebyshev fibres T_r(a)=1 (squarefree degree ~r/2); reduces to Chebyshev and needs QR filter."),
        ("random_factor_base", "control: dense L_S degree B, generic signed-m-sum coverage."),
        ("random_encoding_control", "control: random PGL2 image of a structured set; tests invariance of any gain under coordinate change; behaves like random factor base."),
    ]
    for fam, text in verdicts:
        print(f"- {fam}: {text}")
    print()
    print("No family beats the random factor base in sumset coverage or elimination")
    print("degree; exact L_S is always degree B and generically dense, except the")
    print("CM j=0 coset polynomial in x^3 (degree B, B/3+1 terms, asymptotic density 1/3).")
    print("A sparse defining polynomial alone does not reduce Bezout/solution count")
    print("~2^(m-1) B^m or the generic Groebner/resultant cost; no bounded-")
    print("decomposition oracle is obtained.  Toy measurements only.")


if __name__ == "__main__":
    if len(sys.argv) >= 3 and sys.argv[1] == "--worker":
        worker(json.loads(sys.argv[2]))
    else:
        main()
