#!/usr/bin/env python3
"""
Exact small-field diagnostics for Direction 2 (sparse rational agreement).

No existing files are modified.  This script performs exhaustive / exact
linear-algebra (list-decoding) searches over L(D[O]) and full Rat_D on small
ordinary prime-field curves, exact random-label permutation controls, the
inversion-symmetric family f(P)+f(-P)=n (including the p=23 audit
counterexample), and divisor/higher-order statistics.  All labels are known;
nothing here is an ECDLP algorithm or a construction with hidden-free cost.
"""
from __future__ import annotations

import itertools
import math
import time
from math import comb

import numpy as np
import sympy as sp

SEED = 20261215
RNG = np.random.default_rng(SEED)

FIXTURES = [
    # name, p, a, b, n, G  (short Weierstrass y^2 = x^3 + a x + b, #E = n prime)
    ("E11_13", 11, 1, 6, 13, (2, 4)),
    ("E13_19", 13, 0, 2, 19, (1, 4)),
    ("E17_23", 17, 3, 5, 23, (1, 3)),
    ("E19_23", 19, 2, 9, 23, (0, 3)),
    ("E23_31", 23, 19, 9, 31, (0, 20)),   # audit inversion counterexample fixture
]


# ---------------------------------------------------------------------------
# Elliptic curve / fixture utilities
# ---------------------------------------------------------------------------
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
        lam = (3 * x1 * x1 + a) * pow(int((2 * y1) % p), -1, p) % p
    else:
        lam = (y2 - y1) * pow(int((x2 - x1) % p), -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return int(x3), int(y3)


def count_points(p, a, b):
    c = 1
    for x in range(p):
        r = (x * x * x + a * x + b) % p
        if r == 0:
            c += 1
        elif pow(r, (p - 1) // 2, p) == 1:
            c += 2
    return c


def build_fixture(fx):
    name, p, a, b, n, G = fx
    assert sp.isprime(p) and sp.isprime(n)
    assert (4 * a ** 3 + 27 * b ** 2) % p != 0
    assert (G[1] ** 2 - (G[0] ** 3 + a * G[0] + b)) % p == 0
    assert count_points(p, a, b) == n
    pts = [None] * n
    cur = None
    for k in range(n):
        pts[k] = cur
        cur = G if cur is None else ec_add(cur, G, p, a)
    assert cur is None and G is not None and G[1] != 0
    xs = np.array([pts[k][0] for k in range(1, n)], dtype=np.int64)
    ys = np.array([pts[k][1] for k in range(1, n)], dtype=np.int64)
    labs = np.arange(1, n, dtype=np.int64) % p
    labs_full = np.arange(0, n, dtype=np.int64) % p
    return name, p, a, b, n, G, pts, xs, ys, labs, labs_full


def proj_vectors(p, m):
    """All projective points of P^{m-1}(F_p), first nonzero coord = 1."""
    arr = []
    for i in range(m):
        rem = m - i - 1
        if rem == 0:
            v = np.zeros((1, m), dtype=np.int64)
            v[0, i] = 1
            arr.append(v)
            continue
        grids = np.meshgrid(*([np.arange(p, dtype=np.int64)] * rem), indexing="ij")
        flat = np.stack([g.ravel() for g in grids], axis=1)
        v = np.zeros((flat.shape[0], m), dtype=np.int64)
        v[:, i] = 1
        v[:, i + 1:] = flat
        arr.append(v)
    return np.vstack(arr)


def binom_tail(N, p, k):
    q = 1.0 / p
    tot = 0.0
    for j in range(k, N + 1):
        tot += comb(N, j) * (q ** j) * ((1.0 - q) ** (N - j))
    return tot


def union_bound_threshold(M, N, p, target=1.0):
    k = 0
    while k <= N and M * binom_tail(N, p, k) >= target:
        k += 1
    return k


# ---------------------------------------------------------------------------
# L(D[O]) basis and exhaustive search
# ---------------------------------------------------------------------------
def basis_L(D, xs, ys, p):
    cols, orders, types = [], [], []
    for i in range(D // 2 + 1):
        if 2 * i <= D:
            col = np.ones_like(xs) if i == 0 else (xs ** i) % p
            cols.append(col)
            orders.append(2 * i)
            types.append(("x", i))
    for i in range((D - 3) // 2 + 1 if D >= 3 else 0):
        if 2 * i + 3 <= D:
            cols.append((ys * (xs ** i)) % p)
            orders.append(2 * i + 3)
            types.append(("y", i))
    B = np.array(cols, dtype=np.int64).T
    assert B.shape[1] == D
    return B, orders, types


def exhaustive_L(D, xs, ys, labs, p, chunk=200000):
    B, orders, types = basis_L(D, xs, ys, p)
    N = len(labs)
    best, bestc = -1, None
    it = itertools.product(range(p), repeat=D)
    while True:
        block = list(itertools.islice(it, chunk))
        if not block:
            break
        C = np.array(block, dtype=np.int64)
        vals = (C @ B.T) % p
        cnt = (vals == labs[None, :]).sum(axis=1)
        i = int(cnt.argmax())
        if int(cnt[i]) > best:
            best = int(cnt[i])
            bestc = tuple(int(v) for v in C[i])
    return best, bestc, B, orders, types


def inv_matrix(M, p):
    d = M.shape[0]
    A = np.concatenate([M % p, np.eye(d, dtype=np.int64)], axis=1)
    for col in range(d):
        piv = None
        for r in range(col, d):
            if A[r, col] % p:
                piv = r
                break
        if piv is None:
            return None
        if piv != col:
            A[[col, piv]] = A[[piv, col]]
        inv = pow(int(A[col, col] % p), -1, p)
        A[col] = (A[col] * inv) % p
        for r in range(d):
            if r != col and A[r, col] % p:
                A[r] = (A[r] - A[r, col] * A[col]) % p
    return A[:, d:].astype(np.int64)


def precompute_L_decoder(B, p, D):
    N = B.shape[0]
    subs = np.array(list(itertools.combinations(range(N), D)), dtype=np.int64)
    invs, keeps = [], []
    for s in subs:
        inv = inv_matrix(B[s], p)
        if inv is not None:
            invs.append(inv)
            keeps.append(s)
    return np.array(invs, dtype=np.int64), np.array(keeps, dtype=np.int64)


def decode_L_max(B, p, invs, keeps, labs_perm):
    rhs = labs_perm[keeps]
    c = np.einsum("sij,sj->si", invs, rhs) % p
    vals = np.einsum("nd,sd->sn", B, c) % p
    cnt = (vals == labs_perm[None, :]).sum(axis=1)
    return int(cnt.max())


def permutation_null_L(B, labs, p, D, invs, keeps, trials):
    vals = []
    for _ in range(trials):
        lp = labs.copy()
        RNG.shuffle(lp)
        vals.append(decode_L_max(B, p, invs, keeps, lp))
    arr = np.array(vals, dtype=np.int64)
    return arr


# ---------------------------------------------------------------------------
# Full Rat_2: all degree <= 2 functions (translated x, Mobius) including O
# ---------------------------------------------------------------------------
def full_rat2_data(p):
    C = proj_vectors(p, 4)
    det = (C[:, 0] * C[:, 3] - C[:, 1] * C[:, 2]) % p
    Cn = C[det != 0]
    return C, Cn


def full_rat2_max(p, pts, xs_full, labs_full, Cn):
    xs_full = np.asarray(xs_full, dtype=np.int64)
    n = len(pts)
    const_count = np.bincount(labs_full, minlength=p)
    best = int(const_count.max())
    best_info = ("const", int(const_count.argmax()))
    for q in range(n):
        js = (np.arange(n, dtype=np.int64) - q) % n
        mask = (js == 0)
        Z0 = np.where(mask, 1, xs_full[js])
        Z1 = np.where(mask, 0, 1)
        V = np.empty((n, 4), dtype=np.int64)
        V[:, 0] = Z0
        V[:, 1] = Z1
        V[:, 2] = (-labs_full * Z0) % p
        V[:, 3] = (-labs_full * Z1) % p
        bs, bi = -1, None
        for st in range(0, len(Cn), 30000):
            cc = Cn[st:st + 30000]
            cnt = (((cc @ V.T) % p) == 0).sum(axis=1)
            i = int(cnt.argmax())
            if int(cnt[i]) > bs:
                bs = int(cnt[i])
                bi = st + i
        if bs > best:
            best = bs
            best_info = (q, tuple(int(v) for v in Cn[bi]))
    return best, best_info


def full_rat2_null(p, pts, xs_full, labs_full, Cn, trials):
    out = []
    for _ in range(trials):
        lp = labs_full.copy()
        RNG.shuffle(lp)
        out.append(full_rat2_max(p, pts, xs_full, lp, Cn)[0])
    return np.array(out, dtype=np.int64)


def full_rat2_eval(q, c, pts, xs_full, p):
    n = len(pts)
    a, b, cc, d = [int(v) for v in c]
    out = []
    for k in range(n):
        j = (k - q) % n
        if j == 0:
            Z0, Z1 = 1, 0
        else:
            Z0, Z1 = int(xs_full[j]), 1
        A = (a * Z0 + b * Z1) % p
        B = (cc * Z0 + d * Z1) % p
        if B == 0:
            out.append(None)
        else:
            out.append((A * pow(B, -1, p)) % p)
    return out


# ---------------------------------------------------------------------------
# Full Rat_3: D=3 classes L((D-1)O+S), exact evaluation of ratios
# ---------------------------------------------------------------------------
def series_y_at(P, p, a, b, length=10):
    xP, yP = P
    xser = [xP, 1] + [0] * (length - 2)

    def mul(u, v):
        w = [0] * length
        for i in range(length):
            if u[i]:
                for j in range(length - i):
                    w[i + j] = (w[i + j] + int(u[i]) * int(v[j])) % p
        return w

    x2 = mul(xser, xser)
    x3 = mul(x2, xser)
    rhs = [0] * length
    for i in range(length):
        rhs[i] = (x3[i] + a * xser[i] + (b if i == 0 else 0)) % p
    ys = [0] * length
    ys[0] = yP
    inv2 = pow(int((2 * yP) % p), -1, p)
    for nn in range(1, length):
        s = sum(ys[i] * ys[nn - i] for i in range(1, nn)) % p
        ys[nn] = ((rhs[nn] - s) * inv2) % p
    return ys


def eval_poly_xy_series(coeffs, xser, yser, p, length):
    def mul(u, v):
        w = [0] * length
        for i in range(length):
            if u[i]:
                for j in range(length - i):
                    w[i + j] = (w[i + j] + int(u[i]) * int(v[j])) % p
        return w

    out = [0] * length
    maxi = max([ij[0] for ij in coeffs] or [0])
    xpows = [[1] + [0] * (length - 1)]
    for _ in range(maxi):
        xpows.append(mul(xpows[-1], xser))
    for (i, j), c0 in coeffs.items():
        if c0 % p == 0:
            continue
        base = xpows[i]
        if j == 1:
            base = mul(base, yser)
        for tt in range(length):
            out[tt] = (out[tt] + c0 * base[tt]) % p
    return out


def trunc_order_ratio(serA, serB, p):
    def lead(s):
        for i, v in enumerate(s):
            if int(v) % p:
                return i, int(v) % p
        return None

    la, lb = lead(serA), lead(serB)
    if la is None or lb is None:
        return None
    oa, ca = la
    ob, cb = lb
    if oa > ob:
        return 0
    if oa < ob:
        return None
    return (ca * pow(cb, -1, p)) % p


def exact_eval_D3(q, c, pts, p, a, b, n):
    qidx = q % n
    S = pts[qidx]

    def poly_from_basis(co):
        co = [int(v) for v in co]
        d = {}
        if qidx == 0:
            d[(0, 0)] = co[0] % p
            d[(1, 0)] = co[1] % p
            d[(0, 1)] = co[2] % p
        else:
            xS, yS = S
            d[(0, 0)] = (-co[0] * xS + co[2] * yS) % p
            d[(1, 0)] = (co[0] - co[1] * xS) % p
            d[(2, 0)] = co[1] % p
            d[(0, 1)] = co[2] % p
        return {k: v % p for k, v in d.items() if v % p}

    dA = poly_from_basis(c[:3])
    dB = poly_from_basis(c[3:])

    def ordO(d):
        if not d:
            return -1
        return max(2 * i + 3 * j for (i, j) in d)

    ordA, ordB = ordO(dA), ordO(dB)
    ag = []
    for k in range(n):
        lab = k % p
        if k == 0:
            if not dB:
                val = None
            elif not dA:
                val = 0
            elif ordA < ordB:
                val = 0
            elif ordA > ordB:
                val = None
            else:
                m = ordA

                def leadcoef(d):
                    s = 0
                    for (i, j), co in d.items():
                        if 2 * i + 3 * j == m:
                            s = (s + co * ((-1) ** j)) % p
                    return s

                ca, cb = leadcoef(dA), leadcoef(dB)
                val = None if cb == 0 else (ca * pow(cb, -1, p)) % p
        else:
            x, y = pts[k]

            def ev(d):
                return sum(co * pow(int(x), i, p) * pow(int(y), j, p)
                           for (i, j), co in d.items()) % p

            va, vb = ev(dA), ev(dB)
            if vb != 0:
                val = (va * pow(vb, -1, p)) % p
            elif va != 0:
                val = None
            else:
                yser = series_y_at((x, y), p, a, b, length=10)
                xser = [x, 1] + [0] * 8
                sa = eval_poly_xy_series(dA, xser, yser, p, 10)
                sb = eval_poly_xy_series(dB, xser, yser, p, 10)
                val = trunc_order_ratio(sa, sb, p)
        if val is not None and val == lab:
            ag.append(k)
    return ag


def full_rat3_exact(p, a, b, n, pts, xs_full, ys_full, C=None, return_candidates=False):
    """Exact max over all D=3 classes and projective pairs (A,B), including O.

    The class point S=pts[q] is not representable by one linear form, so the
    linear count excludes S; exact_eval_D3 resolves S, O and any common zeros.
    We retain all candidates within 3 of the class maximum (common-zero
    overcount is <= degree 3), which guarantees the exact maximum is found.
    """
    if C is None:
        C = proj_vectors(p, 6)
    Bnonzero = np.any(C[:, 3:6] != 0, axis=1)
    best_exact = -1
    best_info = None
    class_maxima = []
    for q in range(n):
        V = []
        for k in range(1, n):
            if q != 0 and k == q:
                continue
            x, y = pts[k]
            l = k % p
            if q == 0:
                bv = [1, x, y]
            else:
                if x == xs_full[q]:
                    h = (-(3 * xs_full[q] * xs_full[q] + a) *
                         pow(int((2 * ys_full[q]) % p), -1, p)) % p
                else:
                    h = ((y + ys_full[q]) * pow(int((x - xs_full[q]) % p), -1, p)) % p
                bv = [1, x, h]
            V.append(bv + [(-l * v) % p for v in bv])
        V = np.array(V, dtype=np.int64)
        orders = np.array([0, 2, 3]) if q == 0 else np.array([0, 2, 1])
        kept = []
        cur_max = -1
        for st in range(0, len(C), 50000):
            cc = C[st:st + 50000]
            Bnz = Bnonzero[st:st + 50000]
            lin = (((cc @ V.T) % p) == 0).sum(axis=1)
            lin = np.where(Bnz, lin, -1)
            ordA = np.full(len(cc), -1, dtype=np.int64)
            ordB = np.full(len(cc), -1, dtype=np.int64)
            for j in range(3):
                mA = cc[:, j] != 0
                mB = cc[:, 3 + j] != 0
                ordA[mA] = np.maximum(ordA[mA], orders[j])
                ordB[mB] = np.maximum(ordB[mB], orders[j])
            est = lin + (ordA < ordB).astype(np.int64)
            cm = int(est.max())
            if cm > cur_max:
                cur_max = cm
            thresh = cur_max - 3
            sel = np.nonzero(est >= thresh)[0]
            for i in sel:
                kept.append((int(est[i]), tuple(int(v) for v in C[st + int(i)])))
            if len(kept) > 200:
                kept = [it for it in kept if it[0] >= cur_max - 3]
        kept = [it for it in kept if it[0] >= cur_max - 3]
        class_maxima.append(cur_max)
        # evaluate descending by estimated count (exact <= est+1, exact >= est-3)
        kept.sort(key=lambda z: -z[0])
        local_best = -1
        for estv, c in kept:
            if estv < local_best:
                # cannot strictly beat local_best? exact <= est+1; if est+1 <= local_best break
                if estv + 1 <= local_best and estv < cur_max:
                    continue
            ag = exact_eval_D3(q, c, pts, p, a, b, n)
            if len(ag) > local_best:
                local_best = len(ag)
            if len(ag) > best_exact:
                best_exact = len(ag)
                best_info = (q, c, ag)
        # no need to keep class list
    return best_exact, best_info, C


# ---------------------------------------------------------------------------
# Higher-order / divisor / symmetry diagnostics
# ---------------------------------------------------------------------------
def agreement_set_full(name, p, a, b, n, pts, xs, ys, labs, D, c, kind):
    if kind == "L":
        B, orders, types = basis_L(D, xs, ys, p)
        vals = (B @ np.array(c, dtype=np.int64)) % p
        return [k for k in range(1, n) if vals[k - 1] == labs[k - 1]]
    raise ValueError(kind)


def divisor_stats(A, n, D):
    Aset = set(A)
    K = len(A)
    r = {}
    rplus = {}
    rminus = {}
    for h in range(1, n):
        rp = 0
        rm = 0
        for k in Aset:
            if k + h < n:
                if k + h in Aset:
                    rp += 1
            else:
                if (k + h - n) in Aset:
                    rm += 1
        rp_total = rp + rm
        if rp_total:
            r[h] = rp_total
            rplus[h] = rp
            rminus[h] = rm
    maxr = max(r.values()) if r else 0
    sat4 = sum(1 for v in r.values() if v == 4 * D)
    sat2p = sum(1 for h, v in rplus.items() if v == 2 * D)
    sat2m = sum(1 for h, v in rminus.items() if v == 2 * D)
    energy = K * K + sum(v * v for v in r.values())
    assert maxr <= 4 * D, (maxr, D)
    return dict(K=K, maxr=maxr, sat4=sat4, sat2p=sat2p, sat2m=sat2m,
                energy=energy, r=r, rplus=rplus, rminus=rminus)


def odd_symmetric_max(p, n, xs, ys, labs, D):
    c0 = (n * pow(2, -1, p)) % p
    best, bestpar = -1, None
    if D == 3:
        for aa in range(p):
            vals = (aa * ys + c0) % p
            cnt = int((vals == labs).sum())
            if cnt > best:
                best, bestpar = cnt, (aa,)
    elif D == 5:
        for aa in range(p):
            base = (aa * ys + c0) % p
            for bb in range(p):
                vals = (base + bb * xs * ys) % p
                cnt = int((vals == labs).sum())
                if cnt > best:
                    best, bestpar = cnt, (aa, bb)
    return best, bestpar, c0


def equivariant_null(p, n, xs, ys, D, c0, trials=200):
    m = (n - 1) // 2
    rep = list(range(1, m + 1))
    comp = [n - k for k in rep]
    out = []
    for _ in range(trials):
        vals = list(rep)
        RNG.shuffle(vals)
        flips = RNG.integers(0, 2, size=m)
        labp = np.zeros(n - 1, dtype=np.int64)
        for j in range(m):
            u = int(vals[j]) % p
            if flips[j]:
                labp[rep[j] - 1] = (n - u) % p
                labp[comp[j] - 1] = u % p
            else:
                labp[rep[j] - 1] = u % p
                labp[comp[j] - 1] = (n - u) % p
        # exhaustive max in symmetric family
        best = -1
        if D == 3:
            for aa in range(p):
                cnt = int(((aa * ys + c0) % p == labp).sum())
                if cnt > best:
                    best = cnt
        else:
            for aa in range(p):
                base = (aa * ys + c0) % p
                for bb in range(p):
                    cnt = int(((base + bb * xs * ys) % p == labp).sum())
                    if cnt > best:
                        best = cnt
        out.append(best)
    return np.array(out, dtype=np.int64)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    t_start = time.time()
    print("Exact sparse rational agreement diagnostics (small ordinary curves)")
    print(f"seed={SEED}; numpy={np.__version__}; sympy={sp.__version__}")
    print()

    # ---- fixtures & validation ----
    fixtures = []
    for fx in FIXTURES:
        data = build_fixture(fx)
        fixtures.append(data)
        name, p, a, b, n, G, pts, xs, ys, labs, labs_full = data
        print(f"fixture {name}: p={p} a={a} b={b} #E=n={n} G={G} "
              f"(validated prime, nonsingular, order n)")
    print()

    # =====================================================================
    print("=" * 78)
    print("SECTION 1. Exact exhaustive L(D[O]) maxima and random baselines")
    print("=" * 78)
    L_results = {}
    null_trials_map = {2: 80, 3: 50, 4: 25, 5: 12}
    for data in fixtures:
        name, p, a, b, n, G, pts, xs, ys, labs, labs_full = data
        print(f"\n{name} (p={p}, n={n})")
        print(" D  | maxK true | best coeffs | M=p^D | UB threshold(k: M*tail<1) "
              "| perm null mean/q95/max | p_perm")
        for D in range(2, 6):
            if p ** D > 7_000_000:
                continue
            t = time.time()
            bestK, bestc, B, orders, types = exhaustive_L(D, xs, ys, labs, p)
            M = p ** D
            k_ub = union_bound_threshold(M, len(labs), p, 1.0)
            p_txt, n_txt = "", ""
            null_line = "not run"
            if D <= 4 or (D == 5 and len(labs) <= 22):
                invs, keeps = precompute_L_decoder(B, p, D)
                # sanity: arrangement max on true labels equals exhaustive max
                dec_true = decode_L_max(B, p, invs, keeps, labs)
                assert dec_true == bestK, (name, D, dec_true, bestK)
                arr = permutation_null_L(B, labs, p, D, invs, keeps,
                                         null_trials_map[D])
                pval = (1 + int((arr >= bestK).sum())) / (1 + len(arr))
                null_line = f"{arr.mean():.2f}/{np.quantile(arr,0.95):.1f}/{arr.max()} | {pval:.3f}"
            print(f" {D}  | {bestK:9d} | {str(bestc):20s} | {M:7d} | {k_ub:3d} | {null_line} ({time.time()-t:.2f}s)")
            L_results[(name, D)] = dict(bestK=bestK, coeffs=bestc, orders=orders,
                                        types=types, k_ub=k_ub)
    print()

    # =====================================================================
    print("=" * 78)
    print("SECTION 2. Exact full Rat_2 maxima (all degree<=2 functions, incl O)")
    print("=" * 78)
    Rat2_results = {}
    for data in fixtures:
        name, p, a, b, n, G, pts, xs, ys, labs, labs_full = data
        C, Cn = full_rat2_data(p)
        xs_full = [0] + [int(pts[j][0]) for j in range(1, n)]
        t = time.time()
        bestK, info = full_rat2_max(p, pts, xs_full, labs_full, Cn)
        M = n * (p ** 3)
        k_ub = union_bound_threshold(M, n, p, 1.0)
        trials = 40 if p <= 19 else 30
        arr = full_rat2_null(p, pts, xs_full, labs_full, Cn, trials)
        pval = (1 + int((arr >= bestK).sum())) / (1 + len(arr))
        print(f"{name}: maxK={bestK} info={info} | M~n p^3={M} | UB thresh={k_ub} | "
              f"perm null mean={arr.mean():.2f} q95={np.quantile(arr,0.95):.1f} "
              f"max={arr.max()} p={pval:.3f} ({time.time()-t:.2f}s)")
        Rat2_results[name] = (bestK, info)
    print()

    # =====================================================================
    print("=" * 78)
    print("SECTION 3. Exact full Rat_3 maxima for p=11,13,17 (incl O, exact eval)")
    print("=" * 78)
    Rat3_results = {}
    for data in fixtures:
        name, p, a, b, n, G, pts, xs, ys, labs, labs_full = data
        if p not in (11, 13, 17):
            continue
        xs_full = np.array([0] + [int(pts[j][0]) for j in range(1, n)], dtype=np.int64)
        ys_full = np.array([0] + [int(pts[j][1]) for j in range(1, n)], dtype=np.int64)
        t = time.time()
        bestK, info, C = full_rat3_exact(p, a, b, n, pts, xs_full, ys_full)
        q, c, ag = info
        M = n * (p ** 5)
        k_ub = union_bound_threshold(M, n, p, 1.0)
        print(f"{name}: exact maxK={bestK} q={q} c={c} A={ag} | M~n p^5={M} | "
              f"UB thresh={k_ub} ({time.time()-t:.2f}s)")
        Rat3_results[name] = (bestK, q, c, ag)
        if p == 11:
            # exact permutation control on full Rat_3 (smallest fixture)
            trials = 12
            arr = []
            t2 = time.time()
            for _ in range(trials):
                lp = labs_full.copy()
                RNG.shuffle(lp)
                bK, _, _ = full_rat3_exact(p, a, b, n, pts, xs_full, ys_full,
                                           C=C)
                arr.append(bK)
            arr = np.array(arr, dtype=np.int64)
            pval = (1 + int((arr >= bestK).sum())) / (1 + len(arr))
            print(f"  {name} full Rat_3 permutation control ({trials} perms, {time.time()-t2:.2f}s): "
                  f"null vals={arr.tolist()} mean={arr.mean():.2f} max={arr.max()} p={pval:.3f}")
    print()

    # =====================================================================
    print("=" * 78)
    print("SECTION 4. Inversion/reflection identity F=f(P)+f(-P)-n and equivariant controls")
    print("=" * 78)
    sym_results = {}
    for data in fixtures:
        name, p, a, b, n, G, pts, xs, ys, labs, labs_full = data
        b3, par3, c0 = odd_symmetric_max(p, n, xs, ys, labs, 3)
        b5, par5, _ = odd_symmetric_max(p, n, xs, ys, labs, 5)
        n3 = equivariant_null(p, n, xs, ys, 3, c0, trials=500)
        n5 = equivariant_null(p, n, xs, ys, 5, c0, trials=300)
        p3 = (1 + int((n3 >= b3).sum())) / (1 + len(n3))
        p5 = (1 + int((n5 >= b5).sum())) / (1 + len(n5))
        print(f"{name}: c0=n/2 mod p={c0}; D3 odd+c maxK={b3} par={par3} "
              f"equiv-null mean={n3.mean():.2f} q95={np.quantile(n3,0.95):.1f} max={n3.max()} p={p3:.3f};")
        print(f"        D5 odd+c maxK={b5} par={par5} equiv-null mean={n5.mean():.2f} "
              f"q95={np.quantile(n5,0.95):.1f} max={n5.max()} p={p5:.3f}")
        sym_results[name] = (b3, p3, b5, p5)
    # explicit audit counterexample p=23, f=y+4, D=3
    data = [d for d in fixtures if d[0] == "E23_31"][0]
    name, p, a, b, n, G, pts, xs, ys, labs, labs_full = data
    c = (4, 0, 1)  # basis [1,x,y]
    B, orders, types = basis_L(3, xs, ys, p)
    vals = (B @ np.array(c, dtype=np.int64)) % p
    A = [int(k) for k in range(1, n) if vals[k - 1] == labs[k - 1]]
    negA = sorted({(-k) % n for k in A})
    print(f"\nAudit counterexample check on {name}: f=y+4, D=3, K={len(A)}, "
          f"A={A}, -A={negA}, A=-A? {A == negA}, |A cap -A|={len(set(A)&set(negA))} > 2D=6")
    print("Check F(P)=y(P)+4 + y(-P)+4 - n = 2*4 - 31 = -23 = 0 mod 23 identically: "
          f"{(2*4 - 31) % p == 0}")
    # count inversion-symmetric odd+c0 subspace maxima / ties with general L(D)
    print("\nInversion-identity subspace f=odd+c0: subspace max vs general L(D) max:")
    ties = []
    for data in fixtures:
        name, p, a, b, n, G, pts, xs, ys, labs, labs_full = data
        c0 = (n * pow(2, -1, p)) % p
        for D in range(2, 6):
            rec = L_results.get((name, D))
            if rec is None:
                continue
            B, orders, types = basis_L(D, xs, ys, p)
            odd_indices = [j for j, t in enumerate(types) if t[0] == "y"]
            best_sym = -1
            for pars in itertools.product(range(p), repeat=len(odd_indices)):
                cc = np.zeros(D, dtype=np.int64)
                cc[0] = c0
                for j, val in zip(odd_indices, pars):
                    cc[j] = val
                cnt = int((((B @ cc) % p) == labs).sum())
                if cnt > best_sym:
                    best_sym = cnt
            tag = ""
            if best_sym == rec["bestK"]:
                tag = " TIES general max"
                ties.append((name, D, best_sym))
            print(f"  {name} L({D}): odd+c0 max={best_sym}, general max={rec['bestK']}{tag}")
    print("  ties:", ties if ties else "(none)")
    print()

    # =====================================================================
    print("=" * 78)
    print("SECTION 5. Divisor, energy, saturation / Abel checks on exact best functions")
    print("=" * 78)
    sample_cells = [("E11_13", 3), ("E13_19", 5), ("E17_23", 5),
                    ("E23_31", 3), ("E23_31", 5)]
    for name, D in sample_cells:
        rec = L_results.get((name, D))
        if rec is None:
            continue
        data = [d for d in fixtures if d[0] == name][0]
        _, p, a, b, n, G, pts, xs, ys, labs, labs_full = data
        c = rec["coeffs"]
        A = agreement_set_full(name, p, a, b, n, pts, xs, ys, labs, D, c, "L")
        st = divisor_stats(A, n, D)
        # actual pole degree at O (basis orders")
        B, orders, types = basis_L(D, xs, ys, p)
        d_act = max((orders[j] for j in range(D) if c[j] % p != 0), default=0)
        # check Abel congruence on any saturated branch (relative to max 2D)
        sat_branches = st["sat2p"] + st["sat2m"]
        print(f"{name} L({D}) best coeffs={c}: K={st['K']} actual_pole_deg={d_act} "
              f"max_r(h)={st['maxr']} (bound 4D={4*D}) sat r=4D:{st['sat4']} "
              f"sat branch=2D:{sat_branches} energy={st['energy']} "
              f"K^4/n={st['K']**4/n:.1f} (bound (4D+1)K^2={(4*D+1)*st['K']**2})")
        # verify r+ and r- recomputation satisfies total K(K-1)
        assert sum(st["r"].values()) == st["K"] * (st["K"] - 1)
        # Abel congruence check if a branch attains full 2D (for L(D[O]) pole at O)
        for h, rp in st["rplus"].items():
            if rp == 2 * D:
                Bset = [k for k in A if k + h < n and k + h in set(A)]
                assert sum(Bset) % n == (-D * h) % n, (name, D, h, sum(Bset) % n, (-D * h) % n)
        for h, rm in st["rminus"].items():
            if rm == 2 * D:
                Bset = [k for k in A if k + h >= n and k + h - n in set(A)]
                assert sum(Bset) % n == (-D * h) % n, (name, D, h, sum(Bset) % n, (-D * h) % n)
    print()

    print("=" * 78)
    print("SECTION 6. Random-label union-bound thresholds vs exact maxima summary")
    print("=" * 78)
    print("Curve    D | exact L(D) max | UB thresh L(D) | exact Rat_D max | UB thresh Rat_D")
    for data in fixtures:
        name, p, a, b, n, G, pts, xs, ys, labs, labs_full = data
        for D in range(2, 6):
            if (name, D) not in L_results:
                continue
            rec = L_results[(name, D)]
            rat_txt, ub_txt = "-", "-"
            if D == 2:
                rat_txt = str(Rat2_results[name][0])
                ub_txt = str(union_bound_threshold(n * p ** 3, n, p, 1.0))
            elif D == 3 and name in Rat3_results:
                rat_txt = str(Rat3_results[name][0])
                ub_txt = str(union_bound_threshold(n * p ** 5, n, p, 1.0))
            print(f"{name:7s} {D} | {rec['bestK']:14d} | {rec['k_ub']:15d} | "
                  f"{rat_txt:15s} | {ub_txt:15s}")
    print()
    print(f"Total elapsed: {time.time() - t_start:.2f}s")


if __name__ == "__main__":
    main()
