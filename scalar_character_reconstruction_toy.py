#!/usr/bin/env python3
"""
Priority 7 (restricted-order secondary track): scalar multiplicative-character
reconstruction on small prime-order toy curves.

For a prime-order curve E(F_p)=<G> of order n and a prime ell | (n-1), define
the known-label scalar character exponent

    L_ell([k]G) = log_g(k) mod ell,    k = 1..n-1,

where g is a primitive root of F_n^*.  Equivalently chi_ell([k]G) = k^((n-1)/ell)
mod n = (g^((n-1)/ell))^L in mu_ell: ell=2 is the quadratic Jacobi/Legendre
symbol (k/n); odd ell give higher-order characters.

We test EXACT representability of L_ell in fixed, narrow arithmetic dictionaries
built only from canonical coordinate representatives (x,y in [0,p-1]):
  (R) residue / Jacobi / ell-th power residue symbols mod p and mod n, and small
      prime residue symbols;
  (E) Euclidean-word statistics of (p,x),(p,y),(n,x mod n),(n,y mod n),(x,y);
  (F) integer reciprocity factors and swapped Jacobi symbols;
  (C) the constant feature (affine offsets).
The exact test is linear-span membership over F_ell: does A c = L have a
solution?  This covers ALL products/small combinations of residue symbols
because they add/XOR in exponent space; no feature-family sweep is performed.
Controls: random-label permutations, negation-structure-preserving shuffles,
and positive synthetic targets made representable by construction.  We also
test the multiplicative-decimation covariance identity L([m]P)=L(P)+L(m) on
dictionary features and generator-change coefficient covariance.

Only exact toy diagnostics are performed; no ECDLP speedup is claimed.
"""

from __future__ import annotations

import math
import random
import time
from collections import Counter

import sympy as sp

try:
    import numpy as np
    HAVE_NP = True
except Exception:  # pragma: no cover
    np = None
    HAVE_NP = False


# ----------------------------------------------------------------------------
# Elliptic curve toy arithmetic (same fixtures as hidden_shift_decimation_toy)
# ----------------------------------------------------------------------------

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


def primitive_root(q, prime_divs):
    N = q - 1
    for g in range(2, q):
        if all(pow(g, N // d, q) != 1 for d in prime_divs):
            return g
    raise ValueError("no primitive root")


def character_exp_map(q, ell, primitive):
    """Map each value of mu_ell in F_q^* to its exponent mod ell."""
    base = pow(primitive, (q - 1) // ell, q)
    out = {}
    cur = 1
    for e in range(ell):
        out[cur] = e
        cur = cur * base % q
    assert len(out) == ell and cur == 1
    return out


# ----------------------------------------------------------------------------
# Arithmetic dictionary features
# ----------------------------------------------------------------------------

E_NAMES = ["x", "y", "x+1", "y+1", "x-1", "y-1",
           "x+y", "x-y", "xy", "p-x", "p-y"]
PAIR_NAMES = ["(p,x)", "(p,y)", "(n,x)", "(n,y)", "(max(x,y),min)"]
STAT_NAMES = ["len", "sum", "altsum", "q1", "qlast", "neven", "none"]
SMALL_PRIMES = (3, 5, 7)


def legendre_bit(a, q):
    """0 for +1 / non-unit (trivial convention), 1 for -1."""
    a %= q
    if a == 0:
        return 0
    return 1 if pow(a, (q - 1) // 2, q) == q - 1 else 0


def jacobi_bit(v, u):
    """0 for +1 / undefined-else, 1 for -1; Jacobi(v mod u, u)."""
    if u <= 1 or u % 2 == 0:
        return 0
    js = sp.jacobi_symbol(v % u, u)
    return 1 if js == -1 else 0


def recip_h(u, v):
    if u % 2 == 1 and v % 2 == 1:
        return ((u - 1) // 2) * ((v - 1) // 2)
    return 0


def euclid_stats(U, V):
    if V == 0 or U == 0:
        return [0] * 7
    qs = []
    u, v = U, V
    while v:
        qs.append(u // v)
        u, v = v, u % v
    L = len(qs)
    return [L,
            sum(qs),
            sum(q if i % 2 == 0 else -q for i, q in enumerate(qs)),
            qs[0],
            qs[-1],
            sum(1 for q in qs if q % 2 == 0),
            sum(1 for q in qs if q == 1)]


def feature_names(has_p_symbols):
    names = ["const"]
    names += [f"resn_{e}" for e in E_NAMES]
    if has_p_symbols:
        names += [f"resp_{e}" for e in E_NAMES]
    names += [f"leg{q}_{v}" for q in SMALL_PRIMES for v in ("x", "y")]
    for pn in PAIR_NAMES:
        for sn in STAT_NAMES:
            names.append(f"eu{pn}_{sn}")
    for u in ("x", "y"):
        for v in ("n", "p"):
            names.append(f"recip_h({u},{v})")
    for u in ("x", "y"):
        for v in ("n", "p"):
            names.append(f"swap_jac({v},{u})")
    return names


# ----------------------------------------------------------------------------
# Modular linear algebra: consistency, rank, contradiction prefix, solution
# ----------------------------------------------------------------------------

def solve_mod_np(A, y, ell, want_coeffs=False):
    """Return (consistent, rank_phi, coeffs_or_None). A: N x R, y: N."""
    nrows, R = A.shape
    M = np.empty((nrows, R + 1), dtype=np.int64)
    M[:, :R] = A % ell
    M[:, R] = y % ell
    pivots = []
    r = 0
    for c in range(R):
        if r >= nrows:
            break
        col = M[r:, c]
        nz = np.nonzero(col)[0]
        if len(nz) == 0:
            continue
        i = r + int(nz[0])
        if i != r:
            tmp = M[r].copy()
            M[r] = M[i]
            M[i] = tmp
        inv = pow(int(M[r, c]), -1, ell)
        if inv != 1:
            M[r, c:] = (M[r, c:] * inv) % ell
        if r + 1 < nrows:
            below = M[r + 1:, c]
            idx = np.nonzero(below)[0]
            if len(idx) > 0:
                rows = idx + r + 1
                factors = M[rows, c].copy()
                M[rows, c:] = (M[rows, c:] - factors[:, None] * M[r, c:]) % ell
        pivots.append(c)
        r += 1
    consistent = True if r >= nrows else not bool(np.any(M[r:, R] != 0))
    coeffs = None
    if want_coeffs and consistent:
        coeffs = np.zeros(R, dtype=np.int64)
        for idx in range(r - 1, -1, -1):
            c = pivots[idx]
            rhs = int(M[idx, R])
            if c + 1 < R:
                s = int(np.dot(M[idx, c + 1:R], coeffs[c + 1:R]) % ell)
                rhs = (rhs - s) % ell
            coeffs[c] = rhs % ell
    return consistent, r, coeffs


def solve_mod_py(A, y, ell, want_coeffs=False):
    """Pure-Python fallback for small matrices."""
    nrows = len(A)
    R = len(A[0]) if nrows else 0
    M = [[int(v) % ell for v in row] + [int(y[i]) % ell]
         for i, row in enumerate(A)]
    pivots = []
    r = 0
    for c in range(R):
        if r >= nrows:
            break
        piv = None
        for i in range(r, nrows):
            if M[i][c] % ell:
                piv = i
                break
        if piv is None:
            continue
        if piv != r:
            M[r], M[piv] = M[piv], M[r]
        inv = pow(M[r][c], -1, ell)
        prow = [(v * inv) % ell for v in M[r]]
        M[r] = prow
        for i in range(r + 1, nrows):
            fac = M[i][c] % ell
            if fac:
                Mi = M[i]
                for j in range(c, R + 1):
                    Mi[j] = (Mi[j] - fac * prow[j]) % ell
        pivots.append(c)
        r += 1
    consistent = all(M[i][R] % ell == 0 for i in range(r, nrows))
    coeffs = None
    if want_coeffs and consistent:
        coeffs = [0] * R
        for idx in range(r - 1, -1, -1):
            c = pivots[idx]
            rhs = M[idx][R]
            for j in range(c + 1, R):
                rhs = (rhs - M[idx][j] * coeffs[j]) % ell
            coeffs[c] = rhs % ell
    return consistent, r, coeffs


def solve_mod(A, y, ell, want_coeffs=False):
    if HAVE_NP:
        return solve_mod_np(A, y, ell, want_coeffs)
    return solve_mod_py(A.tolist() if HAVE_NP else A,
                        y.tolist() if HAVE_NP else y, ell, want_coeffs)


def first_inconsistency(A, y, ell):
    """Minimal prefix length M whose equations are inconsistent; None if all."""
    nrows = A.shape[0] if HAVE_NP else len(A)
    prev = 0
    M = min(nrows, 8)
    while True:
        Asub = A[:M]
        ysub = y[:M]
        cons, _, _ = solve_mod(Asub, ysub, ell, False)
        if not cons:
            lo, hi = prev + 1, M
            while lo < hi:
                mid = (lo + hi) // 2
                c2, _, _ = solve_mod(A[:mid], y[:mid], ell, False)
                if c2:
                    lo = mid + 1
                else:
                    hi = mid
            return lo
        prev = M
        if M == nrows:
            return None
        M = min(nrows, 2 * M)


def single_feature_affine(A, y, ell):
    """Does L = a*phi_j + b hold exactly for any feature column j?"""
    N = A.shape[0] if HAVE_NP else len(A)
    R = A.shape[1] if HAVE_NP else len(A[0])
    hits = []
    for j in range(R):
        col = A[:, j] if HAVE_NP else [row[j] for row in A]
        if HAVE_NP:
            vals = col.tolist()
            ys = y.tolist()
        else:
            vals = list(col)
            ys = list(y)
        mp = {}
        ok = True
        for u, v in zip(vals, ys):
            if u in mp:
                if mp[u] != v:
                    ok = False
                    break
            else:
                mp[u] = v
        if not ok:
            continue
        if len(mp) == 1:
            # constant target only
            if len(set(ys)) == 1:
                hits.append(j)
            continue
        items = list(mp.items())
        u1, v1 = items[0]
        u2, v2 = items[1]
        du = (u2 - u1) % ell
        if du == 0:
            continue
        a = ((v2 - v1) * pow(du, -1, ell)) % ell
        b = (v1 - a * u1) % ell
        if all((a * u + b) % ell == v for u, v in items):
            hits.append(j)
    return hits


# ----------------------------------------------------------------------------
# Main experiment
# ----------------------------------------------------------------------------

def main():
    t_start = time.perf_counter()
    print("Priority 7 restricted-order toy: scalar multiplicative-character reconstruction")
    print("Exact linear-span tests over F_ell for ell | (n-1); affine constant column included.")
    print("Dictionary: residue/Jacobi/ell-th symbols + Euclidean stats + reciprocity factors.")
    print()

    fixtures = [
        ("T101", 101, 59, 6, 107, (78, 4)),
        ("T211", 211, 166, 158, 227, (155, 121)),
        ("T1009", 1009, 1, 14, 1013, (0, 425)),
        ("T2003", 2003, 896, 1219, 2039, (1, 46)),
        ("T3001", 3001, 1159, 1467, 3019, (1, 714)),
        ("T4001", 4001, 2763, 1486, 3917, (3, 1329)),
    ]

    CTRL_RANDOM = 12
    CTRL_NEG = 6
    CTRL_CORR = 200
    all_rows = []

    for name, p, ca, cb, n, G in fixtures:
        t_fix = time.perf_counter()
        assert sp.isprime(p) and sp.isprime(n)
        assert count_points(p, ca, cb) == n
        assert (G[1] * G[1] - (G[0] ** 3 + ca * G[0] + cb)) % p == 0
        assert ec_mul(n, G, p, ca) is None
        N = n - 1
        fac = sp.factorint(N)
        primes = sorted(fac.keys())
        g = primitive_root(n, primes)

        # Point table pts[k] = [k]G, k=1..n-1 (by +G).
        pts = [None] * n
        cur = None
        for k in range(1, n):
            cur = ec_add(cur, G, p, ca)
            assert cur is not None
            pts[k] = cur
        assert ec_add(cur, G, p, ca) is None
        assert len(set(pts[1:])) == N

        # e_of_k[k] = log_g(k) mod N.
        e_of_k = [0] * n
        cur = 1
        for e in range(N):
            e_of_k[cur] = e
            cur = cur * g % n
        assert cur == 1 and len(set(e_of_k[1:])) == N

        # Raw coordinate-only statistics per point k=1..N.
        raw = []
        for k in range(1, n):
            x, y = pts[k]
            E = [x, y, (x + 1) % p, (y + 1) % p, (x - 1) % p,
                 (y - 1) % p, (x + y) % p, (x - y) % p, (x * y) % p,
                 (p - x) % p, (p - y) % p]
            eu = [euclid_stats(p, x), euclid_stats(p, y),
                  euclid_stats(n, x % n), euclid_stats(n, y % n),
                  euclid_stats(max(x, y), min(x, y))]
            hpairs = [(x, n), (y, n), (x, p), (y, p)]
            h = [recip_h(u, v) for u, v in hpairs]
            sw = [jacobi_bit(v, u) for u, v in hpairs]
            sm = [legendre_bit(x, 3), legendre_bit(x, 5), legendre_bit(x, 7),
                  legendre_bit(y, 3), legendre_bit(y, 5), legendre_bit(y, 7)]
            raw.append((E, eu, h, sw, sm))

        fac_str = "*".join(f"{q}^{a}" if a > 1 else str(q)
                           for q, a in sorted(fac.items()))
        n23 = n ** (2.0 / 3.0)
        print(f"=== {name}: p={p} a={ca} b={cb} n={n} N={N}={fac_str}; "
              f"g={g}; n^(2/3)={n23:.1f} ===")

        for ell in primes:
            feats = []
            has_p = (p - 1) % ell == 0
            # ell-th power residue exponent maps
            map_n = character_exp_map(n, ell, g)
            if has_p:
                hp = primitive_root(p, sorted(sp.factorint(p - 1).keys()))
                map_p = character_exp_map(p, ell, hp)
            else:
                map_p = None
            expN = N // ell
            expp = (p - 1) // ell

            for E, eu, h, sw, sm in raw:
                row = [1]
                for a in E:  # residue symbols mod n
                    a_mod = a % n
                    if a_mod == 0:
                        row.append(0)
                    else:
                        row.append(map_n[pow(a_mod, expN, n)])
                if has_p:  # residue symbols mod p (ell | p-1)
                    for a in E:
                        a_mod = a % p
                        if a_mod == 0:
                            row.append(0)
                        else:
                            row.append(map_p[pow(a_mod, expp, p)])
                row.extend(sm)
                for st in eu:
                    for s in st:
                        row.append(s % ell)
                for hv in h:
                    row.append(hv % ell)
                row.extend(sw)
                feats.append(row)

            y_list = [e_of_k[k] % ell for k in range(1, n)]
            if HAVE_NP:
                A = np.array(feats, dtype=np.int64) % ell
                y = np.array(y_list, dtype=np.int64) % ell
            else:
                A = [[v % ell for v in r] for r in feats]
                y = [v % ell for v in y_list]
            nrows, R = (A.shape if HAVE_NP else (len(A), len(A[0])))
            names = feature_names(has_p)
            assert len(names) == R
            names = [nm[:28] for nm in names]

            # Exact representability of the real target.
            cons, rank_phi, coeffs = solve_mod(A, y, ell, True)
            contra = first_inconsistency(A, y, ell)
            support = int(np.count_nonzero(coeffs)) if (cons and HAVE_NP) else \
                (sum(1 for v in coeffs if v) if coeffs else None)
            sf_hits = single_feature_affine(A, y, ell)
            sf_hits_nc = [j for j in sf_hits if j != 0]

            # check target covariance properties (positive, must be exact)
            e_of_k_arr = e_of_k
            deltas = {m: e_of_k_arr[m] % ell for m in (2, 3, 5)}
            # target covariance L(mk)=L(k)+L(m)
            target_cov_ok = all(
                (y_list[(m * k) % n - 1] - y_list[k - 1]) % ell == deltas[m]
                for m in (2, 3, 5) for k in range(1, n))

            # Feature covariance fraction for multiplier 2 and 3.
            # Constant / degenerate columns are excluded; a random-row-permutation
            # null calibrates the max-over-dictionary baseline (binary features
            # have a ~1/2 baseline when delta=0, not 1/ell).
            COV_NULL = 20
            cov = {}
            if HAVE_NP:
                ks = np.arange(1, n, dtype=np.int64)
                varying = [j for j in range(1, R) if len(set(A[:, j].tolist())) > 1]
                rng_cov = np.random.default_rng(20261215 + 977 * p + ell)
                for m in (2, 3):
                    perm = (m * ks) % n
                    A0 = A[:, varying]
                    A_sh = A0[perm - 1, :]
                    frac = (((A_sh - A0) % ell) == deltas[m]).mean(axis=0)
                    jbest = int(np.argmax(frac))
                    real_cov = float(frac[jbest])
                    best_name = names[varying[jbest]]
                    null_cov = []
                    for _ in range(COV_NULL):
                        pr = rng_cov.permutation(N)
                        fr = (((A0[pr, :] - A0) % ell) == deltas[m]).mean(axis=0)
                        null_cov.append(float(fr.max()))
                    na = np.array(null_cov)
                    pv = (1 + int(np.sum(na >= real_cov))) / (1 + len(na))
                    cov[m] = (real_cov, best_name, float(na.mean()),
                              float(np.percentile(na, 95)), float(na.max()), pv)
            else:
                for m in (2, 3):
                    best = (-1.0, "", 0.0, 0.0, 0.0, 1.0)
                    for j in range(1, R):
                        cnt = sum(1 for k in range(1, n)
                                  if (A[(m * k) % n - 1][j] - A[k - 1][j]) % ell == deltas[m])
                        fr = cnt / N
                        if fr > best[0]:
                            best = (fr, names[j], 0.0, 0.0, 0.0, 1.0)
                    cov[m] = best

            # Positive synthetic: L_syn = 1 + col_resn_x + col_resn_y.
            if HAVE_NP:
                y_syn = (1 + A[:, 1] + A[:, 2]) % ell
            else:
                y_syn = [(1 + r[1] + r[2]) % ell for r in A]
            syn_cons, syn_rank, syn_coeffs = solve_mod(A, y_syn, ell, True)
            syn_support = int(np.count_nonzero(syn_coeffs)) if (syn_cons and HAVE_NP) else \
                (sum(1 for v in syn_coeffs if v) if syn_coeffs else None)
            if HAVE_NP and syn_cons:
                pred = (A @ syn_coeffs) % ell
                syn_verify = bool(np.all(pred == y_syn))
            else:
                syn_verify = bool(syn_cons)
            # positive single-feature synthetic y_syn1 = col_resn_x
            y_syn1 = (A[:, 1].copy() if HAVE_NP else [r[1] for r in A])
            syn1_hits = single_feature_affine(A, y_syn1, ell)
            # positive generator-change coefficient covariance: y_syn' = y_syn + 5*1
            shift_s = 5 % ell
            y_syn_shift = (y_syn + shift_s) % ell
            s_cons, _, s_coeffs = solve_mod(A, y_syn_shift, ell, True)
            syn_cov_pass = False
            if syn_cons and s_cons and HAVE_NP:
                syn_cov_pass = bool(np.all(s_coeffs[1:] == syn_coeffs[1:]) and
                                    (int((s_coeffs[0] - syn_coeffs[0]) % ell) == shift_s))
            # real target under one generator decimation (span membership invariant)
            y_gen_shift = (y - shift_s) % ell if HAVE_NP else [(v - shift_s) % ell for v in y]
            gs_cons, _, _ = solve_mod(A, y_gen_shift, ell, False)

            # Random-label controls.
            rng = np.random.default_rng(20261215 + 131 * p + ell) if HAVE_NP \
                else random.Random(20261215 + 131 * p + ell)
            rand_cons = 0
            rand_contra = []
            for _ in range(CTRL_RANDOM):
                if HAVE_NP:
                    yp = rng.permutation(y)
                else:
                    yp = list(y)
                    rng.shuffle(yp)
                cs = first_inconsistency(A, yp, ell)
                if cs is None:
                    rand_cons += 1
                else:
                    rand_contra.append(cs)
            # Negation-structure-preserving controls.
            neg_contra = []
            neg_cons = 0
            delta_neg = e_of_k[n - 1] % ell
            Lpairs = N // 2
            base_vals = y_list[:Lpairs]
            for _ in range(CTRL_NEG):
                if HAVE_NP:
                    shuf = rng.permutation(np.array(base_vals, dtype=np.int64))
                    yneg = np.empty(N, dtype=np.int64)
                    yneg[:Lpairs] = shuf
                    yneg[Lpairs:] = (shuf[::-1] + delta_neg) % ell
                    # NOTE: row index k-1; counterpart row (n-k)-1
                    # for k=1..Lpairs maps to indices n-2 down to Lpairs.
                else:
                    shuf = list(base_vals)
                    rng.shuffle(shuf)
                    yneg = [0] * N
                    for idx, bv in enumerate(shuf):
                        yneg[idx] = bv
                        yneg[n - (idx + 1) - 1] = (bv + delta_neg) % ell
                cs = first_inconsistency(A, yneg, ell)
                if cs is None:
                    neg_cons += 1
                else:
                    neg_contra.append(cs)

            # Quadratic-only single-feature correlation and null.
            corr_info = None
            if ell == 2 and HAVE_NP:
                As = 1 - 2 * A  # +1 for 0, -1 for 1
                ys = 1 - 2 * y
                corr = np.abs(As.T @ ys) / N
                best_j = int(np.argmax(corr))
                best_corr = float(corr[best_j])
                null_max = []
                for _ in range(CTRL_CORR):
                    yp = rng.permutation(ys)
                    cc = np.abs(As.T @ yp) / N
                    null_max.append(float(cc.max()))
                null_max_arr = np.array(null_max)
                pval = (1 + int(np.sum(null_max_arr >= best_corr))) / (1 + CTRL_CORR)
                corr_info = (best_corr, names[best_j], float(null_max_arr.mean()),
                             float(np.percentile(null_max_arr, 95)),
                             float(null_max_arr.max()), pval)

            rmed = float(np.median(rand_contra)) if rand_contra else None
            rmean = float(np.mean(rand_contra)) if rand_contra else None
            nmed = float(np.median(neg_contra)) if neg_contra else None
            enum_cost = N / ell
            qualifies = ell >= n23

            all_rows.append(dict(
                fix=name, n=n, ell=ell, R=R, rank_phi=rank_phi, cons=bool(cons),
                contra=contra, support=support, sf=len(sf_hits_nc),
                cov2=cov[2][0], cov2_name=cov[2][1], cov2_p=cov[2][5],
                cov3=cov[3][0], cov3_p=cov[3][5],
                syn_cons=bool(syn_cons), syn_support=syn_support,
                syn_verify=syn_verify, syn1=len(syn1_hits), syn_cov=syn_cov_pass,
                rand_cons=rand_cons, rmean=rmean, rmed=rmed,
                neg_cons=neg_cons, nmed=nmed,
                corr=corr_info, enum_cost=enum_cost, qualifies=qualifies,
                target_cov_ok=target_cov_ok, gs_cons=bool(gs_cons),
                t=(time.perf_counter() - t_fix)))

            line = (f"  ell={ell:4d} R={R:2d} rankPhi={rank_phi:2d} "
                    f"exact={str(bool(cons)):5s} contra={str(contra):>4s} "
                    f"sf_affine={len(sf_hits_nc)} | "
                    f"pos: exact={str(bool(syn_cons)):5s} supp={syn_support} "
                    f"verify={syn_verify} sf1={len(syn1_hits)} cov={syn_cov_pass} | "
                    f"ctl_rand: incons={CTRL_RANDOM - rand_cons}/{CTRL_RANDOM} "
                    f"med={rmed} | ctl_neg: incons={CTRL_NEG - neg_cons}/{CTRL_NEG} "
                    f"med={nmed} | cov2={cov[2][0]:.3f}[{cov[2][1]}] "
                    f"(null95={cov[2][3]:.3f},p={cov[2][5]:.3f}) "
                    f"cov3={cov[3][0]:.3f}(null95={cov[3][3]:.3f},p={cov[3][5]:.3f}) "
                    f"target_cov={target_cov_ok} "
                    f"gen_shift_exact={bool(gs_cons)} | enum=(n-1)/ell={enum_cost:.1f} "
                    f"ell>=n^(2/3):{qualifies}")
            print(line)

            if corr_info is not None:
                bc, bn, nm, n95, nmx, pv = corr_info
                print(f"    quadratic corr: best |corr|={bc:.4f} on {bn}; "
                      f"random-label max|corr| over {CTRL_RANDOM and CTRL_CORR} perms: "
                      f"mean={nm:.4f}, 95%={n95:.4f}, max={nmx:.4f}, emp_p={pv:.4f}")
        print(f"  fixture time={time.perf_counter() - t_fix:.2f}s")
        print()

    # Summary
    print("Summary across all fixture/order pairs:")
    print(f"  pairs={len(all_rows)}; exact dictionary representations (real labels): "
          f"{sum(1 for r in all_rows if r['cons'])}/{len(all_rows)}")
    print(f"  single-feature affine exact hits (real labels): "
          f"{sum(1 for r in all_rows if r['sf'] > 0)}/{len(all_rows)}")
    print(f"  positive synthetic combo exact+verified: "
          f"{sum(1 for r in all_rows if r['syn_cons'] and r['syn_verify'])}/{len(all_rows)}; "
          f"max synthetic support={max(r['syn_support'] or 0 for r in all_rows)}")
    print(f"  positive single-feature synthetic detected: "
          f"{sum(1 for r in all_rows if r['syn1'] > 0)}/{len(all_rows)}")
    print(f"  positive generator-change coefficient covariance passes: "
          f"{sum(1 for r in all_rows if r['syn_cov'])}/{len(all_rows)}")
    print(f"  real target not in span on all {len(all_rows)} pairs; "
          f"generator-decimated target also not in span on all: "
          f"{sum(1 for r in all_rows if not r['gs_cons'])}/{len(all_rows)}")
    print(f"  target multiplicative covariance L(mP)=L(P)+L(m) holds all pairs: "
          f"{sum(1 for r in all_rows if r['target_cov_ok'])}/{len(all_rows)}")
    print(f"  random-label controls ever consistent: "
          f"{sum(r['rand_cons'] for r in all_rows)}/{CTRL_RANDOM * len(all_rows)}")
    print(f"  negation-preserving controls ever consistent: "
          f"{sum(r['neg_cons'] for r in all_rows)}/{CTRL_NEG * len(all_rows)}")
    contra_real = [r['contra'] for r in all_rows if r['contra'] is not None]
    print(f"  contradiction sample (real): min={min(contra_real)} "
          f"median={sorted(contra_real)[len(contra_real)//2]} max={max(contra_real)}; "
          f"vs random-control median-of-medians="
          f"{sorted(r['rmed'] for r in all_rows if r['rmed'] is not None)[len(all_rows)//2]:.1f}")
    print(f"  feature covariance max fractions: cov2 max over pairs="
          f"{max(r['cov2'] for r in all_rows):.3f}, cov3 max="
          f"{max(r['cov3'] for r in all_rows):.3f} (true-character positive=1.000); "
          f"nominal p<0.05: {sum((r['cov2_p'] < 0.05) for r in all_rows)}/15 cov2, "
          f"{sum((r['cov3_p'] < 0.05) for r in all_rows)}/15 cov3")
    print(f"  orders satisfying ell>=n^(2/3) (direct enumeration condition): "
          f"{sum(1 for r in all_rows if r['qualifies'])}/{len(all_rows)} pairs, "
          f"yet 0 exact representations at any order")
    print(f"  total wall time: {time.perf_counter() - t_start:.2f}s")

    # Check any unexpected positive
    for r in all_rows:
        assert not r['cons'], f"unexpected exact representation {r}"
        assert r['syn_cons'] and r['syn_verify'], f"positive synthetic failed {r}"
        assert r['syn1'] > 0, f"positive single feature failed {r}"
        assert r['syn_cov'], f"positive covariance failed {r}"
        assert r['rand_cons'] == 0 and r['neg_cons'] == 0
        assert r['target_cov_ok'] and not r['gs_cons']


if __name__ == "__main__":
    main()
