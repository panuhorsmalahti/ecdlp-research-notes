#!/usr/bin/env python3
"""
Scalar-bit error processes and entropy-rate decoding: small-field diagnostic.

Ordinary prime-field ECDLP, known-label toy diagnostic only (Codex Next Ideas 3,
Priority 1).  For Q = [k]G, b = ceil(log2 n), j = 0..b-1:
    d_j(k) = floor(2 * frac(2^j k / n)) = 1[2^j k mod n >= n/2]
    z_j(k) = h([2^j]Q)
    e_j(k) = d_j(k) XOR z_j(k)

Preregistered cheap integer observations h (22 total):
  * coordinate comparison bits: x_hi, y_hi, x_gt_y, xy_carry
  * selected canonical binary digits: x_top, y_top, x_mid, y_mid, x_low, y_low
  * Euclidean quotient/length parities: (p,x) len/q1/qsum, (p,y) len/q1/qsum,
    (max(x,y),min(x,y)) len/qsum
  * pre/post-doubling comparisons: x(P)<x(2P), y(P)<y(2P),
    top-bit flips of x and y from P to 2P

For each fixture and observation we measure:
  * H(e_j) (position-marginal entropy averaged over j);
  * plug-in empirical H(e_j | last m bits), m=1..5, pooled over j>=m;
  * held-out cross-entropy of the same context models (50/50 scalar split,
    Jeffreys-smoothed counts fitted on train, evaluated on test);
  * held-out enumeration rank of the true length-b error sequence among all
    2^b binary strings under the order-m context model (m=1,2,3), compared
    with cycle-preserving controls:
        - cyc_shift: independent random cyclic rotation of h within each
          doubling cycle of scalar indices k -> 2k mod n;
        - cyc_shuf: independent random permutation of h within each cycle;
        - rand_gen: random generator relabeling h(a) -> h(c*a mod n).
  * a positive synthetic planted control: independent balanced Markov error
    trajectories with flip probability 0.05 (H(e_j|e_{j-1}) = H_2(0.05)).

No existing workspace file is modified.  No O(n^(1/3)) or ECDLP claim.
"""

from __future__ import annotations

import math
import random
import time
from collections import OrderedDict

import numpy as np
import sympy as sp

SEED = 20261215

# Existing workspace prime-order fixtures (from complex_frequency_phase_toy.py)
FIXTURES = [
    ("T101",   101,   59,    6,    107,    (78, 4)),
    ("T211",   211,   166,   158,  227,    (155, 121)),
    ("T1009",  1009,  1,     14,   1013,   (0, 425)),
    ("T2003",  2003,  896,   1219, 2039,   (1, 46)),
    ("T3001",  3001,  1159,  1467, 3019,   (1, 714)),
    ("T4001",  4001,  2763,  1486, 3917,   (3, 1329)),
    ("T8009",  8009,  5261,  6208, 7963,   (5320, 2450)),
    ("T16001", 16001, 14820, 1030, 16193,  (8432, 280)),
    ("T32003", 32003, 12196, 23534, 31699, (27568, 21375)),
    ("T64007", 64007, 51914, 49057, 64153, (40094, 9109)),
]

OBS_NAMES = [
    "x_hi", "y_hi", "x_gt_y", "xy_carry",
    "x_top", "y_top", "x_mid", "y_mid", "x_low", "y_low",
    "eucl_px_len", "eucl_px_q1", "eucl_px_qsum",
    "eucl_py_len", "eucl_py_q1", "eucl_py_qsum",
    "eucl_xy_len", "eucl_xy_qsum",
    "pre_x_order", "pre_y_order", "pre_x_topflip", "pre_y_topflip",
]

RANK_ORDERS = (1, 2, 3)
MAX_ENT_ORDER = 5
PLANT_FLIP = 0.05


# ---------------------------------------------------------------------------
# Elliptic curve arithmetic (short Weierstrass y^2 = x^3 + a x + b mod p)
# ---------------------------------------------------------------------------
def ec_add(P, Q, p, a):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2 and (y1 + y2) % p == 0:
        return None
    if P == Q:
        lam = (3 * x1 * x1 + a) % p * pow((2 * y1) % p, p - 2, p) % p
    else:
        lam = (y2 - y1) % p * pow((x2 - x1) % p, p - 2, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_mul(k, P, p, a):
    R = None
    Q = P
    while k > 0:
        if k & 1:
            R = ec_add(R, Q, p, a)
        Q = ec_add(Q, Q, p, a)
        k >>= 1
    return R


def build_orbit(p, a, G, n):
    """x[a], y[a] for P_a = [a]G, a=1..n-1; index 0 = sentinel (O)."""
    xs = np.zeros(n, dtype=np.int64)
    ys = np.zeros(n, dtype=np.int64)
    P = G
    for k in range(1, n):
        xs[k], ys[k] = P
        P = ec_add(P, G, p, a)
    assert P is None
    return xs, ys


def doubling_cycles(n):
    """Cycles of the doubling permutation k -> 2k mod n on k=1..n-1."""
    visited = np.zeros(n, dtype=bool)
    cycles = []
    for s in range(1, n):
        if not visited[s]:
            cyc = []
            cur = s
            while not visited[cur]:
                visited[cur] = True
                cyc.append(cur)
                cur = (2 * cur) % n
            cycles.append(cyc)
    return cycles


# ---------------------------------------------------------------------------
# Preregistered observations
# ---------------------------------------------------------------------------
def euclid_stats(u, v):
    """(length parity, first quotient parity, quotient-sum parity) for (u,v)."""
    if v <= 0:
        return (0, 0, 0)
    a, b = u, v
    L = 0
    qsum = 0
    q1 = 0
    while b:
        q, r = divmod(a, b)
        if L == 0:
            q1 = q
        L += 1
        qsum += q
        a, b = b, r
    return (L & 1, q1 & 1, qsum & 1)


def build_observations(p, n, xs, ys):
    """Return OrderedDict name -> uint8 array hpoint of length n."""
    b_p = (p - 1).bit_length()
    top = b_p - 1
    mid = b_p // 2

    x = xs[1:]
    y = ys[1:]

    arrs = OrderedDict()
    arrs["x_hi"] = ((2 * x) >= (p + 1)).astype(np.uint8)
    arrs["y_hi"] = ((2 * y) >= (p + 1)).astype(np.uint8)
    arrs["x_gt_y"] = (x > y).astype(np.uint8)
    arrs["xy_carry"] = (x + y >= p).astype(np.uint8)
    arrs["x_top"] = ((x >> top) & 1).astype(np.uint8)
    arrs["y_top"] = ((y >> top) & 1).astype(np.uint8)
    arrs["x_mid"] = ((x >> mid) & 1).astype(np.uint8)
    arrs["y_mid"] = ((y >> mid) & 1).astype(np.uint8)
    arrs["x_low"] = (x & 1).astype(np.uint8)
    arrs["y_low"] = (y & 1).astype(np.uint8)

    # Euclidean quotient/length parity features (point index a=1..n-1)
    e_px_len = np.zeros(n - 1, dtype=np.uint8)
    e_px_q1 = np.zeros(n - 1, dtype=np.uint8)
    e_px_qsum = np.zeros(n - 1, dtype=np.uint8)
    e_py_len = np.zeros(n - 1, dtype=np.uint8)
    e_py_q1 = np.zeros(n - 1, dtype=np.uint8)
    e_py_qsum = np.zeros(n - 1, dtype=np.uint8)
    e_xy_len = np.zeros(n - 1, dtype=np.uint8)
    e_xy_qsum = np.zeros(n - 1, dtype=np.uint8)
    xs_l = xs.tolist()
    ys_l = ys.tolist()
    for a in range(1, n):
        xv = xs_l[a]
        yv = ys_l[a]
        L1, q1, qs = euclid_stats(p, xv)
        e_px_len[a - 1] = L1
        e_px_q1[a - 1] = q1
        e_px_qsum[a - 1] = qs
        L2, q2, qs2 = euclid_stats(p, yv)
        e_py_len[a - 1] = L2
        e_py_q1[a - 1] = q2
        e_py_qsum[a - 1] = qs2
        u, v = (xv, yv) if xv >= yv else (yv, xv)
        L3, _, qs3 = euclid_stats(u, v)
        e_xy_len[a - 1] = L3
        e_xy_qsum[a - 1] = qs3
    arrs["eucl_px_len"] = e_px_len
    arrs["eucl_px_q1"] = e_px_q1
    arrs["eucl_px_qsum"] = e_px_qsum
    arrs["eucl_py_len"] = e_py_len
    arrs["eucl_py_q1"] = e_py_q1
    arrs["eucl_py_qsum"] = e_py_qsum
    arrs["eucl_xy_len"] = e_xy_len
    arrs["eucl_xy_qsum"] = e_xy_qsum

    # Pre/post-doubling comparisons: P_a vs P_{2a mod n}, a=1..n-1
    idx2 = (2 * np.arange(n, dtype=np.int64)) % n
    x1 = xs[idx2[1:]]
    y1 = ys[idx2[1:]]
    arrs["pre_x_order"] = (xs[1:] < x1).astype(np.uint8)
    arrs["pre_y_order"] = (ys[1:] < y1).astype(np.uint8)
    xt0 = ((xs[1:] >> top) & 1).astype(np.uint8)
    xt1 = ((x1 >> top) & 1).astype(np.uint8)
    yt0 = ((ys[1:] >> top) & 1).astype(np.uint8)
    yt1 = ((y1 >> top) & 1).astype(np.uint8)
    arrs["pre_x_topflip"] = xt0 ^ xt1
    arrs["pre_y_topflip"] = yt0 ^ yt1

    assert list(arrs.keys()) == OBS_NAMES
    out = OrderedDict()
    for name in OBS_NAMES:
        h = np.zeros(n, dtype=np.uint8)
        h[1:] = arrs[name]
        out[name] = h
    return out


# ---------------------------------------------------------------------------
# Entropy / held-out conditional entropy / enumeration rank
# ---------------------------------------------------------------------------
def bin_entropy(p):
    p = np.asarray(p, dtype=float)
    out = np.zeros_like(p)
    m = (p > 0.0) & (p < 1.0)
    out[m] = -p[m] * np.log2(p[m]) - (1.0 - p[m]) * np.log2(1.0 - p[m])
    return out


def cond_entropy_from_counts(cnt):
    cnt = cnt.astype(np.float64)
    rs = cnt.sum(axis=1)
    total = rs.sum()
    if total <= 0:
        return 0.0
    rs_safe = np.where(rs > 0, rs, 1.0)[:, None]
    with np.errstate(divide="ignore", invalid="ignore"):
        terms = np.where(cnt > 0, cnt * np.log2(cnt / rs_safe), 0.0)
    return float(-terms.sum() / total)


def exact_context_matrix(E, m):
    """Contexts for j=m..b-1 using the preceding m bits (most recent bit LSB)."""
    N, b = E.shape
    cols = b - m
    if m == 0:
        return np.zeros((N, cols), dtype=np.int32)
    ctx = np.zeros((N, cols), dtype=np.int32)
    for t in range(1, m + 1):
        ctx |= E[:, m - t:b - t].astype(np.int32) << (t - 1)
    return ctx


def conditional_stats(E, train_idx, test_idx):
    """Marginal H, plug-in conditional H, held-out cross entropy for m=0..max."""
    N, b = E.shape
    max_m = min(MAX_ENT_ORDER, b - 1)
    p_marg = E.mean(axis=0, dtype=np.float64)
    H_marg = float(np.mean(bin_entropy(p_marg)))
    bias = float(np.mean(np.abs(p_marg - 0.5)))
    H_emp = []
    H_ho = []
    for m in range(0, max_m + 1):
        ctx_all = exact_context_matrix(E, m)
        bits_all = E[:, m:]
        # full empirical counts
        flat = (ctx_all.reshape(-1).astype(np.int64) * 2
                + bits_all.reshape(-1).astype(np.int64))
        cnt_full = np.bincount(flat, minlength=(1 << (m + 1))).reshape(-1, 2)
        H_emp.append(cond_entropy_from_counts(cnt_full))
        # train / held-out
        ctx_tr = ctx_all[train_idx].reshape(-1).astype(np.int64)
        bits_tr = bits_all[train_idx].reshape(-1).astype(np.int64)
        cnt_tr = np.bincount(ctx_tr * 2 + bits_tr,
                             minlength=(1 << (m + 1))).reshape(-1, 2)
        p_cond = (cnt_tr.astype(np.float64) + 0.5) / (
            cnt_tr.sum(axis=1, keepdims=True).astype(np.float64) + 1.0)
        ctx_te = ctx_all[test_idx].reshape(-1).astype(np.int64)
        bits_te = bits_all[test_idx].reshape(-1).astype(np.int64)
        probs = p_cond[ctx_te, bits_te]
        H_ho.append(float(-np.mean(np.log2(probs))))
    return dict(H_marg=H_marg, bias=bias, H_emp=H_emp, H_ho=H_ho)


class RankModel:
    """Precomputed feature matrix for ranking all 2^b error strings."""

    def __init__(self, b, m):
        self.b = b
        self.m = m
        self.rows = 1 << b
        cols = 2 * ((1 << (m + 1)) - 1)
        rows = self.rows
        idx_vals = np.arange(rows, dtype=np.int64)
        bits = np.empty((rows, b), dtype=np.uint8)
        for j in range(b):
            bits[:, j] = ((idx_vals >> (b - 1 - j)) & 1).astype(np.uint8)
        F = np.zeros((rows, cols), dtype=np.float64)
        row_idx = np.arange(rows)
        for j in range(b):
            l = m if j >= m else j
            ctx = np.zeros(rows, dtype=np.int64)
            for t in range(1, l + 1):
                ctx |= bits[:, j - t].astype(np.int64) << (t - 1)
            col = 2 * ((1 << l) - 1) + 2 * ctx + bits[:, j].astype(np.int64)
            F[row_idx, col] += 1.0
        self.F = F

    def theta_from_evidence(self, E_tr):
        """Log2 transition probabilities with Jeffreys smoothing on train rows."""
        b = self.b
        m = self.m
        Ntr = E_tr.shape[0]
        cols = 2 * ((1 << (m + 1)) - 1)
        theta = np.empty(cols, dtype=np.float64)
        # l < m: single position j=l
        for l in range(0, m):
            if l == 0:
                ctx = np.zeros(Ntr, dtype=np.int64)
            else:
                ctx = np.zeros(Ntr, dtype=np.int64)
                for t in range(1, l + 1):
                    ctx |= E_tr[:, l - t].astype(np.int64) << (t - 1)
            bits = E_tr[:, l].astype(np.int64)
            cnt = np.bincount(ctx * 2 + bits,
                              minlength=(1 << (l + 1))).reshape(-1, 2)
            p = (cnt.astype(np.float64) + 0.5) / (
                cnt.sum(axis=1, keepdims=True).astype(np.float64) + 1.0)
            off = 2 * ((1 << l) - 1)
            theta[off:off + 2 * (1 << l)] = np.log2(p).reshape(-1)
        # l == m: pooled over j=m..b-1
        l = m
        ctx = np.zeros((Ntr, b - m), dtype=np.int64)
        for t in range(1, m + 1):
            ctx |= E_tr[:, m - t:b - t].astype(np.int64) << (t - 1)
        bits = E_tr[:, m:].astype(np.int64)
        flat = ctx.reshape(-1) * 2 + bits.reshape(-1)
        cnt = np.bincount(flat, minlength=(1 << (m + 1))).reshape(-1, 2)
        p = (cnt.astype(np.float64) + 0.5) / (
            cnt.sum(axis=1, keepdims=True).astype(np.float64) + 1.0)
        off = 2 * ((1 << l) - 1)
        theta[off:off + 2 * (1 << l)] = np.log2(p).reshape(-1)
        return theta

    def rank_of_true(self, E_te):
        raise NotImplementedError

    def ranks_for_theta(self, theta):
        sc = np.round(self.F @ theta, 12)
        order = np.argsort(-sc, kind="mergesort")
        ss = sc[order]
        changes = np.flatnonzero(np.r_[True, ss[1:] != ss[:-1]])
        ends = np.r_[changes[1:], len(ss)]
        mid = (changes + ends + 1).astype(np.float64) / 2.0
        mid_sorted = np.repeat(mid, ends - changes)
        rank_by_idx = np.empty(self.rows, dtype=np.float64)
        rank_by_idx[order] = mid_sorted
        return rank_by_idx


def pack_true_indices(E_te):
    N, b = E_te.shape
    idx = np.zeros(N, dtype=np.int64)
    for j in range(b):
        idx = (idx << 1) | E_te[:, j].astype(np.int64)
    return idx


def analyze_dataset(E, train_idx, test_idx, rank_models, true_test_idx):
    res = conditional_stats(E, train_idx, test_idx)
    for m, model in rank_models.items():
        theta = model.theta_from_evidence(E[train_idx])
        rank_by_idx = model.ranks_for_theta(theta)
        ranks = rank_by_idx[true_test_idx]
        norm = float(model.rows)
        res[f"rank_mean_{m}"] = float(ranks.mean() / norm)
        res[f"rank_med_{m}"] = float(np.median(ranks) / norm)
        res[f"rank_log2mean_{m}"] = float(np.mean(np.log2(ranks)))
    return res


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    t0 = time.time()
    print("=" * 112)
    print("SCALAR-BIT ERROR PROCESSES AND ENTROPY-RATE DECODING - small-field diagnostic")
    print("Ordinary prime-field curves, prime n, G generator; known-label diagnostics only.")
    print("d_j(k)=floor(2*frac(2^j k/n)); z_j=h([2^j]Q); e_j=d_j XOR z_j; b=ceil(log2 n).")
    print("No O(n^(1/3)) or ECDLP claim; tests preregistered cheap observations and controls.")
    print("=" * 112)

    results = OrderedDict()   # fixture -> list of rows
    plant_rows = []
    fixture_meta = []

    print("\n[A] Fixtures, doubling-permutation cycle structure, b")
    print("  " + f"{'fixture':>8} {'p':>7} {'n':>7} {'b':>3} {'ord_n(2)':>9} "
          f"{'#cycles':>8} {'train':>7} {'test':>7} {'states_m5':>10}")
    for name, p, a, bcoef, n, G in FIXTURES:
        assert sp.isprime(p) and sp.isprime(n)
        assert (4 * pow(a, 3, p) + 27 * pow(bcoef, 2, p)) % p != 0
        assert ec_mul(n, G, p, a) is None
        b = int(math.ceil(math.log2(n)))
        assert (1 << (b - 1)) < n < (1 << b)
        cycles = doubling_cycles(n)
        ord2 = len(cycles[0])
        assert all(len(c) == ord2 for c in cycles)
        assert len(cycles) * ord2 == n - 1
        N = n - 1
        n_train = N // 2
        rng_split = np.random.default_rng(SEED + 9000 + len(fixture_meta))
        perm = rng_split.permutation(N)
        train_idx = perm[:n_train]
        test_idx = perm[n_train:]
        fixture_meta.append(dict(name=name, p=p, a=a, bcoef=bcoef, n=n, G=G,
                                 b=b, ord2=ord2, ncycles=len(cycles),
                                 cycles=cycles, xs=None, ys=None,
                                 train_idx=train_idx, test_idx=test_idx))
        print(f"  {name:>8} {p:7d} {n:7d} {b:3d} {ord2:9d} {len(cycles):8d} "
              f"{n_train:7d} {len(test_idx):7d} {1 << MAX_ENT_ORDER:10d}")

    print(f"\n  Preregistered observation family ({len(OBS_NAMES)} observations):")
    print("    " + ", ".join(OBS_NAMES))
    print("  Controls: cyc_shift (rotate h within each doubling cycle),")
    print("            cyc_shuf (random permutation of h within each cycle),")
    print("            rand_gen (random generator relabeling h(a)->h(c*a mod n)).")
    print("  Ranking models: order m=1,2,3 context with shorter-history backoff;")
    print("  rank compared with uniform midrank 2^(b-1)/2^b = 0.5 (normalized).")

    all_rows = []
    for fi, meta in enumerate(fixture_meta):
        name = meta["name"]
        p = meta["p"]
        a = meta["a"]
        n = meta["n"]
        b = meta["b"]
        G = meta["G"]
        train_idx = meta["train_idx"]
        test_idx = meta["test_idx"]
        xs, ys = build_orbit(p, a, G, n)
        N = n - 1

        # doubling-scalar index matrix K[k,j] = 2^j k mod n
        K = np.empty((n, b), dtype=np.int64)
        K[:, 0] = np.arange(n, dtype=np.int64)
        for j in range(1, b):
            K[:, j] = (2 * K[:, j - 1]) % n
        d = (K >= ((n + 1) // 2)).astype(np.uint8)
        d_nz = d[1:]

        rank_models = {m: RankModel(b, m) for m in RANK_ORDERS}
        true_idx_all = pack_true_indices(d[1:])  # placeholder shape only
        # true index is recomputed from each error matrix below
        hobs = build_observations(p, n, xs, ys)

        rowset = []
        for oi, obs_name in enumerate(OBS_NAMES):
            h = hobs[obs_name]
            rng = random.Random(SEED * 17 + fi * 10007 + oi * 1009 + 3)
            # --- cycle-preserving controls on the point function h ---
            h_shift = np.zeros_like(h)
            h_shuf = np.zeros_like(h)
            for cyc in meta["cycles"]:
                L = len(cyc)
                arr = np.array(cyc, dtype=np.int64)
                r = rng.randrange(L)
                h_shift[arr] = h[arr[(np.arange(L) + r) % L]]
                np_rng = np.random.default_rng(SEED + fi * 1000003 + oi * 911 + 17)
                perm_cyc = np_rng.permutation(L)
                h_shuf[arr] = h[arr[perm_cyc]]
            c = rng.randrange(2, n) if n > 2 else 1
            idx_gen = (c * np.arange(1, n, dtype=np.int64)) % n
            h_gen = np.zeros_like(h)
            h_gen[1:] = h[idx_gen]

            variants = [("real", h), ("cyc_shift", h_shift),
                        ("cyc_shuf", h_shuf), ("rand_gen", h_gen)]
            for vname, hv in variants:
                E = d_nz ^ hv[K[1:]]
                true_idx_te = pack_true_indices(E[test_idx])
                res = analyze_dataset(E, train_idx, test_idx, rank_models,
                                      true_idx_te)
                row = dict(fixture=name, n=n, b=b, obs=obs_name, variant=vname,
                           **res)
                rowset.append(row)
                all_rows.append(row)
        results[name] = rowset

        # --- positive synthetic planted control: balanced Markov flip p=0.05 ---
        rngp = np.random.default_rng(SEED * 29 + fi * 313 + 7)
        E_plant = np.empty((N, b), dtype=np.uint8)
        E_plant[:, 0] = rngp.integers(0, 2, size=N, dtype=np.uint8)
        for j in range(1, b):
            flips = rngp.random(N) < PLANT_FLIP
            E_plant[:, j] = E_plant[:, j - 1] ^ flips.astype(np.uint8)
        true_idx_te = pack_true_indices(E_plant[test_idx])
        res_p = analyze_dataset(E_plant, train_idx, test_idx, rank_models,
                                true_idx_te)
        # exact theoretical values for the planted Markov chain
        h2 = -(PLANT_FLIP * math.log2(PLANT_FLIP)
               + (1 - PLANT_FLIP) * math.log2(1 - PLANT_FLIP))
        res_p["H_theory_cond1"] = h2
        plant_rows.append(dict(fixture=name, n=n, b=b, **res_p))
        print(f"  ... fixture {name} done ({time.time() - t0:.2f} s)", flush=True)

    # ------------------------------------------------------------------
    # Summaries
    # ------------------------------------------------------------------
    def agg(vals):
        arr = np.array(vals, dtype=float)
        return (float(np.min(arr)), float(np.median(arr)), float(np.max(arr)),
                float(np.mean(arr)))

    print("\n" + "=" * 112)
    print("[B] Entropy and conditional entropy summary over all fixture x observation cells")
    print("    H_marg = avg_j H(e_j); H_emp_m = plug-in H(e_j|last m bits);")
    print("    H_ho_m = held-out cross-entropy (train/test 50/50, Jeffreys smoothing).")
    print("  " + f"{'variant':>10} {'metric':>12} {'min':>8} {'median':>8} "
          f"{'max':>8} {'mean':>8}")
    for vname in ["real", "cyc_shift", "cyc_shuf", "rand_gen"]:
        rows = [r for r in all_rows if r["variant"] == vname]
        for label, getter in [
            ("H_marg", lambda r: r["H_marg"]),
            ("H_emp_1", lambda r: r["H_emp"][1]),
            ("H_emp_2", lambda r: r["H_emp"][2]),
            ("H_emp_3", lambda r: r["H_emp"][3]),
            ("H_emp_4", lambda r: r["H_emp"][4]),
            ("H_emp_5", lambda r: r["H_emp"][5]),
            ("H_ho_1", lambda r: r["H_ho"][1]),
            ("H_ho_2", lambda r: r["H_ho"][2]),
            ("H_ho_3", lambda r: r["H_ho"][3]),
        ]:
            mn, md, mx, mean = agg([getter(r) for r in rows])
            print(f"  {vname:>10} {label:>12} {mn:8.4f} {md:8.4f} "
                  f"{mx:8.4f} {mean:8.4f}")

    print("\n[C] Held-out enumeration rank summary (normalized by 2^b; uniform=0.5)")
    print("  " + f"{'variant':>10} {'order':>6} {'min':>9} {'median':>9} "
          f"{'max':>9} {'mean':>9} {'state_count':>11}")
    for vname in ["real", "cyc_shift", "cyc_shuf", "rand_gen"]:
        rows = [r for r in all_rows if r["variant"] == vname]
        for m in RANK_ORDERS:
            vals = [r[f"rank_mean_{m}"] for r in rows]
            mn, md, mx, mean = agg(vals)
            print(f"  {vname:>10} {m:6d} {mn:9.5f} {md:9.5f} "
                  f"{mx:9.5f} {mean:9.5f} {1 << m:11d}")

    print("\n[C2] Per-fixture mean over all 22 observations: real vs all controls")
    print("  " + f"{'fixture':>8} {'n':>7} {'b':>3} {'group':>7} {'H_marg':>7} "
          f"{'Hc1':>7} {'Hc2':>7} {'Hc3':>7} {'Hc5':>7} {'Hho2':>7} "
          f"{'r1':>7} {'r2':>7} {'r3':>7}")
    for fi, meta in enumerate(fixture_meta):
        fname = meta["name"]
        for grp in ["real", "controls"]:
            if grp == "real":
                rr = [r for r in all_rows
                      if r["fixture"] == fname and r["variant"] == "real"]
            else:
                rr = [r for r in all_rows
                      if r["fixture"] == fname and r["variant"] != "real"]
            def av_idx(key, idx):
                return float(np.mean([r[key][idx] for r in rr]))
            print(f"  {fname:>8} {meta['n']:7d} {meta['b']:3d} {grp:>7} "
                  f"{float(np.mean([r['H_marg'] for r in rr])):7.4f} "
                  f"{av_idx('H_emp', 1):7.4f} {av_idx('H_emp', 2):7.4f} "
                  f"{av_idx('H_emp', 3):7.4f} {av_idx('H_emp', 5):7.4f} "
                  f"{av_idx('H_ho', 2):7.4f} "
                  f"{float(np.mean([r['rank_mean_1'] for r in rr])):7.4f} "
                  f"{float(np.mean([r['rank_mean_2'] for r in rr])):7.4f} "
                  f"{float(np.mean([r['rank_mean_3'] for r in rr])):7.4f}")

    print("\n[D] Per-observation summary (median across the 10 fixtures)")
    print("    H_marg, H_emp_1/2/3, H_ho_2, rank ratios m=1,2,3 for real;")
    print("    control median rank ratio m=2 over all 3 control types.")
    print("  " + f"{'observation':>16} {'H_marg':>7} {'Hc1':>7} {'Hc2':>7} "
          f"{'Hc3':>7} {'Hho2':>7} {'r1':>7} {'r2':>7} {'r3':>7} "
          f"{'ctl_r2':>8}")
    for obs in OBS_NAMES:
        rr = [r for r in all_rows if r["obs"] == obs and r["variant"] == "real"]
        cc = [r for r in all_rows if r["obs"] == obs and r["variant"] != "real"]
        med = lambda key, rows=rr: float(np.median([r[key] for r in rows]))
        med_idx = lambda key, idx, rows=rr: float(
            np.median([r[key][idx] for r in rows]))
        print(f"  {obs:>16} {med('H_marg'):7.4f} {med_idx('H_emp', 1):7.4f} "
              f"{med_idx('H_emp', 2):7.4f} {med_idx('H_emp', 3):7.4f} "
              f"{med_idx('H_ho', 2):7.4f} {med('rank_mean_1'):7.4f} "
              f"{med('rank_mean_2'):7.4f} {med('rank_mean_3'):7.4f} "
              f"{float(np.median([r['rank_mean_2'] for r in cc])):8.4f}")

    print("\n[E] Selected fixture detail (representative observations), real / controls")
    print("  " + f"{'fixture':>8} {'obs':>16} {'variant':>10} {'H_marg':>7} "
          f"{'Hc1':>7} {'Hc2':>7} {'Hc3':>7} {'Hho2':>7} {'r1':>8} "
          f"{'r2':>8} {'r3':>8}")
    selected_fixtures = ["T101", "T1009", "T8009", "T64007"]
    selected_obs = ["x_hi", "x_top", "eucl_px_len", "pre_x_order"]
    for r in all_rows:
        if r["fixture"] in selected_fixtures and r["obs"] in selected_obs:
            print(f"  {r['fixture']:>8} {r['obs']:>16} {r['variant']:>10} "
                  f"{r['H_marg']:7.4f} {r['H_emp'][1]:7.4f} "
                  f"{r['H_emp'][2]:7.4f} {r['H_emp'][3]:7.4f} "
                  f"{r['H_ho'][2]:7.4f} {r['rank_mean_1']:8.5f} "
                  f"{r['rank_mean_2']:8.5f} {r['rank_mean_3']:8.5f}")

    print("\n[F] Positive synthetic planted control (balanced Markov flip 0.05)")
    print("    theory H(e_j|e_{j-1}) = H_2(0.05) = %.4f bits" %
          (-(PLANT_FLIP * math.log2(PLANT_FLIP)
             + (1 - PLANT_FLIP) * math.log2(1 - PLANT_FLIP))))
    print("  " + f"{'fixture':>8} {'n':>7} {'b':>3} {'H_marg':>7} {'Hc1':>7} "
          f"{'Hc2':>7} {'Hho1':>7} {'Hho2':>7} {'r1':>9} {'r2':>9} {'r3':>9}")
    for r in plant_rows:
        print(f"  {r['fixture']:>8} {r['n']:7d} {r['b']:3d} "
              f"{r['H_marg']:7.4f} {r['H_emp'][1]:7.4f} "
              f"{r['H_emp'][2]:7.4f} {r['H_ho'][1]:7.4f} "
              f"{r['H_ho'][2]:7.4f} {r['rank_mean_1']:9.5f} "
              f"{r['rank_mean_2']:9.5f} {r['rank_mean_3']:9.5f}")

    print("\n[G] Detailed per-fixture/observation/variant records (full table)")
    hdr = (f"{'fixture':>8} {'n':>7} {'b':>3} {'obs':>16} {'variant':>10} "
           f"{'H_marg':>7} {'Hc0':>7} {'Hc1':>7} {'Hc2':>7} {'Hc3':>7} "
           f"{'Hc4':>7} {'Hc5':>7} {'Hh1':>7} {'Hh2':>7} {'Hh3':>7} "
           f"{'r1':>8} {'r2':>8} {'r3':>8}")
    print("  " + hdr)
    for r in all_rows:
        print(f"  {r['fixture']:>8} {r['n']:7d} {r['b']:3d} {r['obs']:>16} "
              f"{r['variant']:>10} {r['H_marg']:7.4f} "
              f"{r['H_emp'][0]:7.4f} {r['H_emp'][1]:7.4f} "
              f"{r['H_emp'][2]:7.4f} {r['H_emp'][3]:7.4f} "
              f"{r['H_emp'][4]:7.4f} {r['H_emp'][5]:7.4f} "
              f"{r['H_ho'][1]:7.4f} {r['H_ho'][2]:7.4f} {r['H_ho'][3]:7.4f} "
              f"{r['rank_mean_1']:8.5f} {r['rank_mean_2']:8.5f} "
              f"{r['rank_mean_3']:8.5f}")

    print("\n[H] Verdict / stopping-rule summary")
    real_ho2 = [r["H_ho"][2] for r in all_rows if r["variant"] == "real"]
    real_rank2 = [r["rank_mean_2"] for r in all_rows if r["variant"] == "real"]
    ctrl_rank2 = [r["rank_mean_2"] for r in all_rows if r["variant"] != "real"]
    plant_rank1 = [r["rank_mean_1"] for r in plant_rows]
    pair_r2 = []
    pair_ho2 = []
    for meta in fixture_meta:
        fname = meta["name"]
        for obs in OBS_NAMES:
            rr = [r for r in all_rows
                  if r["fixture"] == fname and r["obs"] == obs]
            real = [r for r in rr if r["variant"] == "real"][0]
            ctrls = [r for r in rr if r["variant"] != "real"]
            pair_r2.append(real["rank_mean_2"]
                           - float(np.median([r["rank_mean_2"] for r in ctrls])))
            pair_ho2.append(real["H_ho"][2]
                            - float(np.median([r["H_ho"][2] for r in ctrls])))
    print(f"  Real cells: {len(real_ho2)} (10 fixtures x {len(OBS_NAMES)} observations).")
    print(f"  Held-out H(e_j|e_{j-1},e_{j-2}) real: min/median/max = "
          f"{min(real_ho2):.4f}/{float(np.median(real_ho2)):.4f}/{max(real_ho2):.4f} bits.")
    print(f"  Held-out rank ratio (order 2) real: min/median/max = "
          f"{min(real_rank2):.5f}/{float(np.median(real_rank2)):.5f}/{max(real_rank2):.5f}.")
    print(f"  Held-out rank ratio (order 2) controls: min/median/max = "
          f"{min(ctrl_rank2):.5f}/{float(np.median(ctrl_rank2)):.5f}/{max(ctrl_rank2):.5f}.")
    print(f"  Positive planted Markov control order-1 rank ratio: min/median/max = "
          f"{min(plant_rank1):.5f}/{float(np.median(plant_rank1)):.5f}/{max(plant_rank1):.5f}.")
    print(f"  Paired real - median(control): rank2 mean {np.mean(pair_r2):+.5f}, "
          f"median {np.median(pair_r2):+.5f}, real-better fraction "
          f"{np.mean(np.array(pair_r2) < 0):.3f}; H_ho2 mean {np.mean(pair_ho2):+.5f}, "
          f"real-lower fraction {np.mean(np.array(pair_ho2) < 0):.3f}.")
    print(f"  Runtime: {time.time() - t0:.2f} s")


if __name__ == "__main__":
    main()
