#!/usr/bin/env python3
"""
Multiscale coordinate metrics and scalar localization on ordinary prime-order toy curves.

Known-label diagnostic only (full toy orbit enumerated to obtain labels).
No existing files are modified.  No O(n^(1/3)) algorithm is claimed.

Metrics (all prespecified, computed from canonical integer coordinate encodings):
  bin_y, bin_xy      binary-prefix trie distance on y / (x+y)
  cf_y, cf_xy        continued-fraction / Stern-Brocot quotient-run tree distance
  quot10_xy          base-10 repeated integer-quotient digit trie distance on x,y
  abs_xy             |dx| + |dy| on canonical representatives
  mix                mean of the six component distances after division by
                     each component's median random-pair distance
Controls:
  - 3 random generators G' = u^{-1} G (multiplicative decimation of scalar labels)
  - random label permutations
  - negation-compatible random label permutations
  - negation-compatible random coordinate encodings (same point set / labels)
  - positive planted monotone scalar-ordered coordinate encoding

Diagnostics (all known-label):
  * nearest-neighbour hidden circular scalar distances d_G (tie-averaged)
  * distortion at scalar scales n^1/4, n^1/3, n^1/2, n^2/3:
      Dist(R) = median d_C(pair) / median d_C(random pair), d_G(pair) in 1..R
      recall(R) = fraction of hidden R-ball inside coordinate m-ball, m=2R+1
      ballrad(R) = median max hidden distance in coordinate m-ball, / n
  * r=8 scalar-interval hierarchy (known-label diagnostic): per-level retention
    of the correct child for top-w child anchors, joint full-path success s(w),
    minimal w for 0.5/0.9 success, leaf-region count w^depth.

Run: python multiscale_metric.py
"""

from __future__ import annotations

import math
import sys
import time
from collections import defaultdict

import numpy as np

FIXTURES = [
    # name, p, a, b, n, G (affine, order n)
    ("T101", 101, 59, 6, 107, (78, 4)),
    ("T211", 211, 166, 158, 227, (155, 121)),
    ("T1009", 1009, 1, 14, 1013, (0, 425)),
    ("T2003", 2003, 896, 1219, 2039, (1, 46)),
    ("T3001", 3001, 1159, 1467, 3019, (1, 714)),
    ("T4001", 4001, 2763, 1486, 3917, (3, 1329)),
]
ALPHAS = [(1, 4), (1, 3), (1, 2), (2, 3)]
ALPHA_NAMES = ["n14", "n13", "n12", "n23"]
HIER_R = 8
N_ANCHORS = 160
N_GEN = 3
N_PERM = 3
N_PERMNEG = 3
# random encodings: 2 for smaller fixtures, 1 for the two largest (runtime cap)
N_RANDENC_SMALL = 2
N_RANDENC_LARGE = 1
SMALL_LIMIT = 2040
PAIR_SAMPLE = 100000
SEED = 20261215

COMPONENTS = ["bin_y", "bin_xy", "cf_y", "cf_xy", "quot10_xy", "abs_xy"]
METRICS = COMPONENTS + ["mix"]


# ----------------------------------------------------------------------------
# Elliptic curve arithmetic / fixtures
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


def build_orbit(p, a, b, n, G):
    pts = [None]
    P = None
    for _ in range(1, n):
        P = ec_add(P, G, p, a)
        pts.append(P)
    assert len(set(pts)) == n
    assert ec_add(P, G, p, a) is None
    # curve membership for all affine points
    for X, Y in pts[1:]:
        assert (Y * Y - (X * X * X + a * X + b)) % p == 0
    return pts


def true_coords(pts, p):
    n = len(pts)
    x = np.empty(n, dtype=np.int64)
    y = np.empty(n, dtype=np.int64)
    x[0] = p
    y[0] = p
    for k in range(1, n):
        x[k], y[k] = pts[k]
    return x, y


# ----------------------------------------------------------------------------
# Metrics
# ----------------------------------------------------------------------------
def bin_bl_lut(p):
    b = int(p).bit_length()
    size = 1 << b
    lut = np.array([i.bit_length() for i in range(size)], dtype=np.int16)
    return b, lut


def bin_dist(coords, p, lut):
    u = np.asarray(coords, dtype=np.int32)
    xor = np.bitwise_xor(u[:, None], u[None, :])
    return (2 * np.take(lut, xor)).astype(np.float32)


def pack_decimal(u, p):
    w = len(str(p))
    assert w <= 4, "nibble packing assumes <=4 decimal digits (p<=9999)"
    u = np.asarray(u, dtype=np.int64)
    code = np.zeros_like(u)
    for j in range(w):
        pw = 10 ** (w - 1 - j)
        dig = (u // pw) % 10
        code |= dig << (4 * (w - 1 - j))
    return w, code.astype(np.int32)


def quot10_dist(coords, code_x, code_y, w, bl10):
    cx = np.asarray(code_x, dtype=np.int32)
    cy = np.asarray(code_y, dtype=np.int32)
    xor_x = np.bitwise_xor(cx[:, None], cx[None, :])
    xor_y = np.bitwise_xor(cy[:, None], cy[None, :])
    lx = np.take(bl10, xor_x)
    ly = np.take(bl10, xor_y)
    nx = (lx + 3) // 4
    ny = (ly + 3) // 4
    return (2 * (nx + ny)).astype(np.float32)


def abs_dist(x, y):
    x = np.asarray(x, dtype=np.int64)
    y = np.asarray(y, dtype=np.int64)
    dx = np.abs(x[:, None] - x[None, :])
    dy = np.abs(y[:, None] - y[None, :])
    return (dx + dy).astype(np.float32)


def cf_word_tokens(u, p):
    """Tokens/weights for rational u/p in the Stern-Brocot quotient-run tree.
    symbol 0 = padding, 1 = special u=0, 2 = special u=p, >=3 = quotient+2.
    weight of symbol >=3 is the quotient; specials have weight 1."""
    if u == 0:
        return [(1, 1)]
    if u == p:
        return [(2, 1)]
    a, b = p, int(u)
    out = []
    while b:
        q, r = divmod(a, b)
        out.append((q + 2, q))
        a, b = b, r
    return out


def cf_encode(coords, p, lmax=None):
    n = len(coords)
    toks = [cf_word_tokens(int(u), p) for u in coords]
    if lmax is None:
        lmax = max(len(t) for t in toks)
    sym = np.zeros((n, lmax), dtype=np.int32)
    val = np.zeros((n, lmax), dtype=np.int32)
    depth = np.zeros(n, dtype=np.int32)
    for i, t in enumerate(toks):
        for j, (s, v) in enumerate(t):
            sym[i, j] = s
            val[i, j] = v
            depth[i] += v
    return sym, val, depth, lmax


def cf_dist(sym, val, depth, lmax, block=256):
    n = sym.shape[0]
    D = np.empty((n, n), dtype=np.float32)
    for s in range(0, n, block):
        sb = sym[s:s + block]
        vb = val[s:s + block]
        B = sb.shape[0]
        lcp = np.zeros((B, n), dtype=np.int32)
        active = np.ones((B, n), dtype=bool)
        for t in range(lmax):
            sa = sb[:, t][:, None]
            sbv = sym[None, :, t]
            va = vb[:, t][:, None]
            vbv = val[None, :, t]
            eq = active & (sa > 0) & (sa == sbv)
            if np.any(eq):
                lcp += np.where(eq, vbv, 0)
            both_norm = active & (sa > 2) & (sbv > 2) & (sa != sbv)
            if np.any(both_norm):
                lcp += np.where(both_norm, np.minimum(va, vbv), 0)
            active = eq
        db = depth[s:s + block].astype(np.int32)[:, None] + depth.astype(np.int32)[None, :] - 2 * lcp
        D[s:s + block] = db.astype(np.float32)
    return D


# ----------------------------------------------------------------------------
# Labelings / descriptors
# ----------------------------------------------------------------------------
def circ_dist(a, b, n):
    d = np.abs(a - b)
    return np.minimum(d, n - d)


def make_descriptor(name, L, n, anchors, Rlist):
    L = np.asarray(L, dtype=np.int32)
    assert np.array_equal(np.sort(L), np.arange(n))
    pos = np.empty(n, dtype=np.int32)
    pos[L] = np.arange(n, dtype=np.int32)
    La = L[anchors]
    hd_anchor = circ_dist(La[:, None], L[None, :], n).astype(np.uint16)
    pair_idx = []
    ball_idx = []
    for R in Rlist:
        d = np.arange(1, R + 1, dtype=np.int32)
        plus = pos[(La[:, None] + d[None, :]) % n]
        minus = pos[(La[:, None] - d[None, :]) % n]
        pidx = np.concatenate([plus, minus], axis=1)
        pair_idx.append(pidx.astype(np.int32))
        bidx = np.concatenate([anchors[:, None].astype(np.int32), plus, minus], axis=1)
        ball_idx.append(bidx.astype(np.int32))
    return dict(name=name, L=L, pos=pos, hd_anchor=hd_anchor,
                pair_idx=pair_idx, ball_idx=ball_idx)


def make_labelings(n, anchors, Rlist, seed):
    rng = np.random.default_rng(seed)
    descs = {}
    descs["true"] = make_descriptor("true", np.arange(n), n, anchors, Rlist)
    # generator changes: L[k] = k*u mod n  (G' = u^{-1} G)
    us = []
    while len(us) < N_GEN:
        u = int(rng.integers(2, n - 1))
        if u not in us:
            us.append(u)
    for j, u in enumerate(us, 1):
        L = (np.arange(n) * u) % n
        descs[f"gen{j}"] = make_descriptor(f"gen{j}", L, n, anchors, Rlist)
    # uniform random label permutations
    for j in range(1, N_PERM + 1):
        L = rng.permutation(n)
        descs[f"perm{j}"] = make_descriptor(f"perm{j}", L, n, anchors, Rlist)
    # negation-compatible random label permutations
    half = (n - 1) // 2
    for j in range(1, N_PERMNEG + 1):
        L = np.zeros(n, dtype=np.int64)
        a_vals = rng.permutation(half) + 1
        for idx, k in enumerate(range(1, half + 1)):
            a = int(a_vals[idx])
            if rng.integers(0, 2):
                L[k] = a
                L[n - k] = n - a
            else:
                L[k] = n - a
                L[n - k] = a
        # negation compatibility check: L[-k] == -L[k] mod n
        for k in range(1, half + 1):
            assert (L[n - k] + L[k]) % n == 0
        descs[f"permneg{j}"] = make_descriptor(f"permneg{j}", L, n, anchors, Rlist)
    meta = dict(us=us, groups={
        "true": ["true"],
        "gen": [f"gen{j}" for j in range(1, N_GEN + 1)],
        "perm": [f"perm{j}" for j in range(1, N_PERM + 1)],
        "permneg": [f"permneg{j}" for j in range(1, N_PERMNEG + 1)],
    })
    return descs, meta


def random_neg_encoding(p, n, rng):
    """Random coordinate encoding with x(-P)=x(P), y(-P)=p-y(P), O=(p,p)."""
    x = np.empty(n, dtype=np.int64)
    y = np.empty(n, dtype=np.int64)
    x[0] = p
    y[0] = p
    half = (n - 1) // 2
    xs = rng.choice(p, size=half, replace=False)
    for idx, k in enumerate(range(1, half + 1)):
        xv = int(xs[idx])
        yv = int(rng.integers(1, p))
        if rng.integers(0, 2):
            y1, y2 = yv, p - yv
        else:
            y1, y2 = p - yv, yv
        x[k] = xv
        x[n - k] = xv
        y[k] = y1
        y[n - k] = y2
    # verify negation-compatible
    for k in range(1, half + 1):
        assert x[n - k] == x[k] and (y[n - k] + y[k]) % p == 0
    return x, y


def planted_encoding(p, n):
    """Positive control: monotone scalar-ordered coordinate encoding."""
    k = np.arange(n, dtype=np.int64)
    v = 1 + (k * (p - 1)) // (n - 1)
    assert np.all(np.diff(v) >= 0) and v[0] >= 1 and v[-1] <= p
    return v.copy(), v.copy()


# ----------------------------------------------------------------------------
# Diagnostics
# ----------------------------------------------------------------------------
def evaluate_hierarchy(D, desc, n, r=HIER_R):
    labels = desc["L"]
    pos = desc["pos"]
    rows = np.arange(n, dtype=np.int32)
    lo = np.zeros(n, dtype=np.int64)
    hi = np.full(n, n, dtype=np.int64)
    joint = np.ones((n, r), dtype=bool)
    level_ret = []
    level_active = []
    js = np.arange(r + 1, dtype=np.int64)
    while True:
        width = hi - lo
        active = width > 1
        na = int(active.sum())
        if na == 0:
            break
        b = lo[:, None] + (js[None, :] * width[:, None]) // r  # n x (r+1)
        nonempty = b[:, 1:] > b[:, :-1]  # n x r
        mid = (b[:, :-1] + b[:, 1:] - 1) // 2
        mid_clipped = np.clip(mid, 0, n - 1)
        anchor_points = np.where(nonempty, pos[mid_clipped], 0).astype(np.int32)
        dists = D[rows[:, None], anchor_points]  # n x r
        dists = np.where(nonempty, dists, np.inf).astype(np.float64)
        # true child index = number of internal boundaries <= Lk
        tc = (b[:, 1:-1] <= labels[:, None]).sum(axis=1)
        tc = np.clip(tc, 0, r - 1)
        dist_true = dists[rows, tc]
        sd = np.sort(dists, axis=1)
        retained = dist_true[:, None] <= sd[:, :r]  # n x r, w = col+1
        # only active rows update joint; inactive already reached singleton
        joint[active] &= retained[active]
        level_ret.append((retained[active].mean(axis=0)).copy())
        level_active.append(na)
        # descend into true child
        new_lo = b[rows, tc]
        new_hi = b[rows, tc + 1]
        lo = np.where(active, new_lo, lo)
        hi = np.where(active, new_hi, hi)
    joint_s = joint.mean(axis=0)
    # sanity: w=r always retains all (threshold max) -> joint 1
    assert abs(joint_s[-1] - 1.0) < 1e-12
    minw50 = next((w for w in range(1, r + 1) if joint_s[w - 1] >= 0.5), r + 1)
    minw90 = next((w for w in range(1, r + 1) if joint_s[w - 1] >= 0.9), r + 1)
    return dict(depth=len(level_ret),
                level_ret1=[float(x[0]) for x in level_ret],
                level_ret2=[float(x[1]) for x in level_ret],
                level_active=level_active,
                joint=[float(x) for x in joint_s],
                minw50=int(minw50), minw90=int(minw90))


def evaluate_metric(D, desc_list, anchors, Rlist, mlist, scale_norm, n, want_hier=True):
    """D: n x n symmetric distance with zero diagonal. Returns per-label summary."""
    D = np.asarray(D, dtype=np.float32)
    # basic checks (cheap)
    assert np.all(D >= 0.0)
    assert float(np.max(np.abs(np.diag(D)))) == 0.0
    # symmetry check (cheap on rows sample if large; exact on all)
    assert np.array_equal(D, D.T)
    # NN excluding self (tie-averaged hidden distance)
    np.fill_diagonal(D, np.inf)
    dmin = D.min(axis=1)
    mask = D == dmin[:, None]
    cnt = mask.sum(axis=1).astype(np.float64)
    rows, cols = np.nonzero(mask)
    np.fill_diagonal(D, 0.0)
    # anchors submatrix and coordinate m-ball thresholds/masks
    sub = np.ascontiguousarray(D[anchors])
    A = sub.shape[0]
    thrs = []
    bmasks = []
    for m in mlist:
        k = min(m, n) - 1
        if k <= 0:
            thr = np.zeros(A, dtype=np.float32)
        else:
            thr = np.partition(sub, k, axis=1)[:, k]
        thrs.append(thr)
        bmasks.append(sub <= thr[:, None])
    out = {}
    D_rows = D
    for desc in desc_list:
        L = desc["L"]
        # NN hidden distance
        hd_ties = circ_dist(L[rows], L[cols], n).astype(np.float64)
        sums = np.bincount(rows, weights=hd_ties, minlength=n)
        nn_stat = sums / cnt
        nn_med = float(np.median(nn_stat)) / n
        nn_mean = float(np.mean(nn_stat)) / n
        nn_q90 = float(np.quantile(nn_stat, 0.9)) / n
        nn_frac = [float((nn_stat <= R).mean()) for R in Rlist]
        # distortion at scalar scales
        dist_ratio = []
        for s_idx, R in enumerate(Rlist):
            pidx = desc["pair_idx"][s_idx]
            vals = np.take_along_axis(sub, pidx, axis=1)
            dist_ratio.append(float(np.median(vals)) / scale_norm)
        # recall and ball hidden scalar radius
        recall = []
        ballrad = []
        hd_anchor = desc["hd_anchor"]
        for s_idx in range(len(Rlist)):
            bidx = desc["ball_idx"][s_idx]
            vals = np.take_along_axis(sub, bidx, axis=1)
            recall.append(float((vals <= thrs[s_idx][:, None]).mean()))
            mx = np.where(bmasks[s_idx], hd_anchor, 0).max(axis=1).astype(np.float64)
            ballrad.append(float(np.median(mx)) / n)
        rec = dict(name=desc["name"], nn_med=nn_med, nn_mean=nn_mean,
                   nn_q90=nn_q90, nn_frac=nn_frac, dist=dist_ratio,
                   recall=recall, ballrad=ballrad)
        if want_hier:
            rec["hier"] = evaluate_hierarchy(D_rows, desc, n)
        out[desc["name"]] = rec
    return out


# ----------------------------------------------------------------------------
# One coordinate encoding: build all metrics and run diagnostics
# ----------------------------------------------------------------------------
def barrier(*args):
    pass


def run_encoding(tag, x, y, n, p, desc_map, eval_names, anchors, Rlist, mlist,
                 pair_i, pair_j, want_hier=True):
    # LUTs
    b, bl_lut = bin_bl_lut(p)
    w10, code_x = pack_decimal(x, p)
    w10y, code_y = pack_decimal(y, p)
    assert w10 == w10y
    bl10 = np.array([i.bit_length() for i in range(1 << (4 * w10))], dtype=np.int16)
    # cf encodings (shared lmax for x and y)
    sym_x, val_x, dep_x, lx = cf_encode(x, p)
    sym_y, val_y, dep_y, ly = cf_encode(y, p)
    lmax = max(lx, ly)
    sym_x, val_x, dep_x, _ = cf_encode(x, p, lmax)
    sym_y, val_y, dep_y, _ = cf_encode(y, p, lmax)

    desc_list = [desc_map[name] for name in eval_names]
    results = {}
    mix_acc = np.zeros((n, n), dtype=np.float32)

    def process_metric(name, D):
        assert np.array_equal(D, D.T)
        assert float(np.max(np.abs(np.diag(D)))) == 0.0
        scale = float(np.median(D[pair_i, pair_j]))
        if scale <= 0:
            scale = 1.0
        if name in COMPONENTS:
            mix_acc[:] += D / np.float32(scale)
        res = evaluate_metric(D, desc_list, anchors, Rlist, mlist, scale, n, want_hier=want_hier)
        results[name] = dict(scale=scale, label_res=res)

    t0 = time.time()
    # binary y
    Dy = bin_dist(y, p, bl_lut)
    Dxy = Dy + bin_dist(x, p, bl_lut)
    process_metric("bin_y", Dy)
    process_metric("bin_xy", Dxy)
    del Dy, Dxy
    # continued fraction y
    Dcfy = cf_dist(sym_y, val_y, dep_y, lmax)
    process_metric("cf_y", Dcfy)
    # cf x then cf_xy = cf_y + cf_x (Dcfy reused as accumulator after push)
    Dcfx = cf_dist(sym_x, val_x, dep_x, lmax)
    Dcfy += Dcfx
    del Dcfx
    process_metric("cf_xy", Dcfy)
    del Dcfy
    # decimal quotient digits
    D10 = quot10_dist(x, code_x, code_y, w10, bl10)
    process_metric("quot10_xy", D10)
    del D10
    # abs
    Dabs = abs_dist(x, y)
    process_metric("abs_xy", Dabs)
    del Dabs
    # mix
    Dmix = mix_acc / np.float32(len(COMPONENTS))
    del mix_acc
    assert np.array_equal(Dmix, Dmix.T)
    assert float(np.max(np.abs(np.diag(Dmix)))) == 0.0
    scale_mix = float(np.median(Dmix[pair_i, pair_j]))
    res_mix = evaluate_metric(Dmix, desc_list, anchors, Rlist, mlist, scale_mix, n, want_hier=want_hier)
    results["mix"] = dict(scale=scale_mix, label_res=res_mix)
    del Dmix
    elapsed = time.time() - t0
    return results, elapsed


# ----------------------------------------------------------------------------
# Formatting / aggregation helpers
# ----------------------------------------------------------------------------
def fmt_vec(v, nd=4):
    return "[" + ",".join(f"{x:.{nd}f}" for x in v) + "]"


def stat_row(rec, n):
    return dict(
        nn_med=rec["nn_med"], nn_mean=rec["nn_mean"], nn_q90=rec["nn_q90"],
        nn_frac=rec["nn_frac"], dist=rec["dist"], recall=rec["recall"],
        ballrad=rec["ballrad"],
        hier_ret1=rec["hier"]["level_ret1"],
        hier_ret1_avg=float(np.mean(rec["hier"]["level_ret1"])),
        hier_joint=rec["hier"]["joint"],
        hier_joint1=rec["hier"]["joint"][0],
        hier_minw50=rec["hier"]["minw50"],
        hier_minw90=rec["hier"]["minw90"],
        hier_depth=rec["hier"]["depth"],
        leaf_w50=int(rec["hier"]["minw50"] ** rec["hier"]["depth"]),
        leaf_w90=int(rec["hier"]["minw90"] ** rec["hier"]["depth"]),
    )


def print_row(prefix, fixture_name, metric, sr, scales_desc=None):
    parts = [prefix, fixture_name, metric]
    parts.append(f"nn_med={sr['nn_med']:.4f}")
    parts.append(f"nn_mean={sr['nn_mean']:.4f}")
    parts.append(f"nn_q90={sr['nn_q90']:.4f}")
    parts.append("nn_frac=" + fmt_vec(sr["nn_frac"], 5))
    parts.append("dist=" + fmt_vec(sr["dist"], 4))
    parts.append("recall=" + fmt_vec(sr["recall"], 4))
    parts.append("ballrad=" + fmt_vec(sr["ballrad"], 4))
    parts.append("hier_ret1=" + fmt_vec(sr["hier_ret1"], 4))
    parts.append(f"hier_ret1_avg={sr['hier_ret1_avg']:.4f}")
    parts.append(f"hier_joint1={sr['hier_joint1']:.5f}")
    parts.append("hier_joint=" + fmt_vec(sr["hier_joint"], 4))
    parts.append(f"minw50={sr['hier_minw50']}")
    parts.append(f"minw90={sr['hier_minw90']}")
    parts.append(f"leaf50={sr['leaf_w50']}")
    parts.append(f"leaf90={sr['leaf_w90']}")
    parts.append(f"depth={sr['hier_depth']}")
    return " ".join(parts)


def main():
    t_start = time.time()
    out_lines = []
    agg = defaultdict(list)  # key (metric, field) -> list of values

    def emit(s=""):
        print(s)
        out_lines.append(s)

    emit("# Multiscale coordinate metrics / scalar localization -- known-label toy diagnostics")
    emit(f"# seed={SEED} anchors={N_ANCHORS} hier_r={HIER_R} alphas={ALPHAS}")
    emit("# fields: nn_* hidden NN distance / n; dist=median scalar-pair coordinate dist / median random-pair dist;")
    emit("# recall=hidden R-ball fraction inside coordinate m-ball; ballrad=coordinate m-ball hidden radius / n;")
    emit("# hier_ret1=per-level correct-child retention top-1; hier_joint=s(w) top-w joint full-path success;")
    emit("# minw50/minw90=min w in 1..8 for joint success>=.5/.9; leaf=w^depth.")
    emit()

    all_fixture_data = {}
    for fix_idx, (fname, p, a, b, n, G) in enumerate(FIXTURES):
        tf = time.time()
        pts = build_orbit(p, a, b, n, G)
        x, y = true_coords(pts, p)
        rng_f = np.random.default_rng(SEED + 1000 * (fix_idx + 1))
        Rlist = [int(math.ceil(n ** (al / de))) for al, de in ALPHAS]
        mlist = [min(n, 2 * R + 1) for R in Rlist]
        anchors = np.sort(rng_f.choice(n, size=min(n, N_ANCHORS), replace=False)).astype(np.int32)
        # fixed label-free random pair sample for median distance normalization
        pair_i = rng_f.integers(0, n, size=PAIR_SAMPLE).astype(np.int32)
        off = rng_f.integers(1, n, size=PAIR_SAMPLE).astype(np.int32)
        pair_j = ((pair_i + off) % n).astype(np.int32)

        desc_map, meta = make_labelings(n, anchors, Rlist, SEED + 77 * (fix_idx + 1))
        all_names = list(desc_map.keys())

        # point sets / encodings to run
        xr_list = []
        nr = N_RANDENC_SMALL if n < SMALL_LIMIT else N_RANDENC_LARGE
        for j in range(nr):
            xr, yr = random_neg_encoding(p, n, rng_f)
            xr_list.append((xr, yr))
        xp, yp = planted_encoding(p, n)

        # true encoding: all labelings
        emit(f"## FIXTURE {fname} p={p} a={a} b={b} n={n} G={G} scales_R={Rlist} m={mlist} "
             f"hier_depth={math.ceil(math.log(n, HIER_R))} anchors={len(anchors)}")
        emit(f"# generators changed: u={meta['us']} (G'=u^-1 G); labelings={all_names}")
        true_res, dt_true = run_encoding("true", x, y, n, p, desc_map, all_names,
                                         anchors, Rlist, mlist, pair_i, pair_j, want_hier=True)
        # random negative encodings: true labeling only (plus permgen? no)
        rand_results = []
        for j, (xr, yr) in enumerate(xr_list, 1):
            rr, dt_r = run_encoding(f"rand{j}", xr, yr, n, p, desc_map, ["true", "perm1"],
                                    anchors, Rlist, mlist, pair_i, pair_j, want_hier=True)
            rand_results.append(rr)
            emit(f"# timing {fname} true={dt_true:.2f}s rand{j}={dt_r:.2f}s")
        # planted positive encoding: true + perm1 + gen1 controls
        plant_names = ["true", "perm1", "gen1"]
        plant_res, dt_p = run_encoding("planted", xp, yp, n, p, desc_map, plant_names,
                                       anchors, Rlist, mlist, pair_i, pair_j, want_hier=True)
        emit(f"# timing {fname} planted={dt_p:.2f}s fixture_total={time.time()-tf:.2f}s")

        # store fixture data
        fx = dict(p=p, n=n, Rlist=Rlist, mlist=mlist, meta=meta,
                  true=true_res, rand=rand_results, planted=plant_res,
                  names=all_names)
        all_fixture_data[fname] = fx

        # --- print TRUTH rows (true labeling) ---
        for metric in METRICS:
            rec = true_res[metric]["label_res"]["true"]
            sr = stat_row(rec, n)
            emit(print_row("TRUTH", fname, metric, sr))
        # --- print NULL LABEL aggregate rows: gen/perm/permneg summaries ---
        for metric in METRICS:
            lr = true_res[metric]["label_res"]
            for grp in ["gen", "perm", "permneg"]:
                names = meta["groups"][grp]
                rows = [stat_row(lr[nm], n) for nm in names]
                # aggregate: median over labelings for each scalar field; combine vectors by mean
                def med(key):
                    return float(np.median([r[key] for r in rows]))
                vec_keys = ["nn_frac", "dist", "recall", "ballrad", "hier_joint"]
                agg_sr = dict(
                    nn_med=med("nn_med"), nn_mean=med("nn_mean"), nn_q90=med("nn_q90"),
                    hier_ret1_avg=med("hier_ret1_avg"), hier_joint1=med("hier_joint1"),
                    hier_minw50=int(np.median([r["hier_minw50"] for r in rows])),
                    hier_minw90=int(np.median([r["hier_minw90"] for r in rows])),
                    hier_depth=rows[0]["hier_depth"],
                    leaf_w50=int(np.median([r["leaf_w50"] for r in rows])),
                    leaf_w90=int(np.median([r["leaf_w90"] for r in rows])),
                )
                for k in vec_keys:
                    agg_sr[k] = list(np.mean([r[k] for r in rows], axis=0))
                # hier_ret1 variable length -> mean list
                Lmax = max(len(r["hier_ret1"]) for r in rows)
                agg_sr["hier_ret1"] = list(np.mean([r["hier_ret1"] + [1.0] * (Lmax - len(r["hier_ret1"])) for r in rows], axis=0))
                emit(print_row(f"NULL_{grp.upper()}", fname, metric, agg_sr))
        # --- print RANDENC rows (mean over random encodings, true labeling) ---
        for metric in METRICS:
            rows = [stat_row(rr[metric]["label_res"]["true"], n) for rr in rand_results]
            def mean_key(key):
                return float(np.mean([r[key] for r in rows]))
            agg_sr = dict(
                nn_med=mean_key("nn_med"), nn_mean=mean_key("nn_mean"), nn_q90=mean_key("nn_q90"),
                hier_ret1_avg=mean_key("hier_ret1_avg"), hier_joint1=mean_key("hier_joint1"),
                hier_minw50=int(np.median([r["hier_minw50"] for r in rows])),
                hier_minw90=int(np.median([r["hier_minw90"] for r in rows])),
                hier_depth=rows[0]["hier_depth"],
                leaf_w50=int(np.median([r["leaf_w50"] for r in rows])),
                leaf_w90=int(np.median([r["leaf_w90"] for r in rows])),
            )
            for k in ["nn_frac", "dist", "recall", "ballrad", "hier_joint"]:
                agg_sr[k] = list(np.mean([r[k] for r in rows], axis=0))
            Lmax = max(len(r["hier_ret1"]) for r in rows)
            agg_sr["hier_ret1"] = list(np.mean([r["hier_ret1"] + [1.0] * (Lmax - len(r["hier_ret1"])) for r in rows], axis=0))
            emit(print_row("NULL_RANDENC", fname, metric, agg_sr))
        # --- print PLANTED rows true + perm1/gen1 collapse ---
        for metric in METRICS:
            rec = plant_res[metric]["label_res"]["true"]
            sr = stat_row(rec, n)
            emit(print_row("PLANTED", fname, metric, sr))
        for metric in METRICS:
            for nm in ["perm1", "gen1"]:
                rec = plant_res[metric]["label_res"][nm]
                emit(print_row(f"PLANTED_{nm.upper()}", fname, metric, stat_row(rec, n)))
        emit()

    # ------------------------------------------------------------------
    # Aggregate summary across fixtures/metrics
    # ------------------------------------------------------------------
    emit("## AGGREGATE SUMMARY")
    # For each metric, averages over fixtures for true, controls, planted
    def get_val(res, metric, nm, key, idx=None):
        r = res[metric]["label_res"][nm]
        sr = stat_row(r, 1)
        v = sr[key]
        if idx is not None:
            return v[idx]
        return v

    for grp_label, grp_source in [("TRUTH", "true"), ("NULL_LABEL_ALL", "null_label"),
                                  ("NULL_GEN", "gen"), ("NULL_PERM", "perm"),
                                  ("NULL_PERMNEG", "permneg"), ("NULL_RANDENC", "randenc"),
                                  ("PLANTED", "planted")]:
        emit(f"### GROUP {grp_label}")
        for metric in METRICS:
            vals = defaultdict(list)
            for fname, fx in all_fixture_data.items():
                n = fx["n"]
                if grp_source == "true":
                    recs = [fx["true"][metric]["label_res"]["true"]]
                elif grp_source == "planted":
                    recs = [fx["planted"][metric]["label_res"]["true"]]
                elif grp_source == "randenc":
                    recs = [rr[metric]["label_res"]["true"] for rr in fx["rand"]]
                else:
                    if grp_source == "null_label":
                        names = [nm for nm in fx["names"] if nm != "true"]
                    else:
                        names = fx["meta"]["groups"][grp_source]
                    recs = [fx["true"][metric]["label_res"][nm] for nm in names]
                srs = [stat_row(r, n) for r in recs]
                for key in ["nn_med", "nn_mean", "nn_q90", "hier_ret1_avg", "hier_joint1"]:
                    vals[key].append(float(np.mean([s[key] for s in srs])))
                for key in ["nn_frac", "dist", "recall", "ballrad", "hier_joint"]:
                    vals[key].append(np.mean([s[key] for s in srs], axis=0))
                for key in ["hier_minw90", "hier_minw50", "leaf_w90"]:
                    vals[key].append(float(np.mean([s[key] for s in srs])))
            def mvec(key):
                return np.mean(np.array(vals[key]), axis=0)
            emit(f"AGG {grp_label} {metric} nn_med={np.mean(vals['nn_med']):.4f} "
                 f"nn_mean={np.mean(vals['nn_mean']):.4f} nn_q90={np.mean(vals['nn_q90']):.4f} "
                 f"nn_frac={fmt_vec(mvec('nn_frac'), 5)} dist={fmt_vec(mvec('dist'), 4)} "
                 f"recall={fmt_vec(mvec('recall'), 4)} ballrad={fmt_vec(mvec('ballrad'), 4)} "
                 f"hier_ret1_avg={np.mean(vals['hier_ret1_avg']):.4f} "
                 f"hier_joint1={np.mean(vals['hier_joint1']):.5f} "
                 f"hier_joint={fmt_vec(mvec('hier_joint'), 4)} "
                 f"minw50={np.mean(vals['hier_minw50']):.2f} "
                 f"minw90={np.mean(vals['hier_minw90']):.2f} "
                 f"leaf90={np.mean(vals['leaf_w90']):.1f}")

    # detection comparisons: true vs all label controls; count cases true beats all controls
    emit("## DETECTION / STABILITY COUNTS")
    n_cases = 0
    cnt_nn_below_all = 0
    cnt_dist_below_all = {s: 0 for s in range(4)}
    cnt_recall_above_all = {s: 0 for s in range(4)}
    cnt_hier_above_all = 0
    plant_cases = 0
    plant_nn_below_all = 0
    plant_hier_above_all = 0
    for fname, fx in all_fixture_data.items():
        n = fx["n"]
        for metric in METRICS:
            lr = fx["true"][metric]["label_res"]
            tn = stat_row(lr["true"], n)
            null_names = [nm for nm in fx["names"] if nm != "true"]
            nulls = [stat_row(lr[nm], n) for nm in null_names]
            n_cases += 1
            if all(tn["nn_med"] < s["nn_med"] for s in nulls):
                cnt_nn_below_all += 1
            for s_i in range(4):
                if all(tn["dist"][s_i] < s["dist"][s_i] for s in nulls):
                    cnt_dist_below_all[s_i] += 1
                if all(tn["recall"][s_i] > s["recall"][s_i] for s in nulls):
                    cnt_recall_above_all[s_i] += 1
            if all(tn["hier_joint1"] > s["hier_joint1"] for s in nulls):
                cnt_hier_above_all += 1
            # positive control
            plr = fx["planted"][metric]["label_res"]
            ptn = stat_row(plr["true"], n)
            pnull = [stat_row(plr[nm], n) for nm in ["perm1", "gen1"]]
            plant_cases += 1
            if all(ptn["nn_med"] < s["nn_med"] for s in pnull):
                plant_nn_below_all += 1
            if all(ptn["hier_joint1"] > s["hier_joint1"] for s in pnull):
                plant_hier_above_all += 1
    emit(f"CASES metric_x_fixture={n_cases} null_label_labelings_per_case={N_GEN+N_PERM+N_PERMNEG} "
         f"chance_expected_per_stat={n_cases/(1+N_GEN+N_PERM+N_PERMNEG):.1f} "
         f"true_beats_all_label_controls: nn_med={cnt_nn_below_all} "
         f"dist={[cnt_dist_below_all[s] for s in range(4)]} "
         f"recall={[cnt_recall_above_all[s] for s in range(4)]} "
         f"hier_joint1={cnt_hier_above_all}")
    emit(f"PLANTED_CASES={plant_cases} planted_beats_perm1_gen1: nn_med={plant_nn_below_all} "
         f"hier_joint1={plant_hier_above_all}")

    # generator stability: for every fixture/metric compare true statistic with 3 gen labelings
    # report ratio ranges for nn_med, dist[n12], recall[n12], hier_joint1
    emit("## GENERATOR STABILITY RATIOS (true vs gen changes; also true vs perm controls)")
    for grp in ["gen", "perm", "permneg"]:
        ratios = defaultdict(list)
        for fname, fx in all_fixture_data.items():
            n = fx["n"]
            for metric in METRICS:
                lr = fx["true"][metric]["label_res"]
                tn = stat_row(lr["true"], n)
                for nm in fx["meta"]["groups"][grp]:
                    sn = stat_row(lr[nm], n)
                    ratios["nn_med"].append(sn["nn_med"] / tn["nn_med"])
                    ratios["dist_n12"].append(sn["dist"][2] / tn["dist"][2])
                    ratios["recall_n12"].append(sn["recall"][2] / max(tn["recall"][2], 1e-12))
                    ratios["hier_joint1"].append(sn["hier_joint1"] / max(tn["hier_joint1"], 1e-12))
        def rngs(key):
            a = np.array(ratios[key])
            return f"{a.min():.3f}..{a.max():.3f} (med {np.median(a):.3f})"
        emit(f"RATIO {grp} nn_med={rngs('nn_med')} dist_n12={rngs('dist_n12')} "
             f"recall_n12={rngs('recall_n12')} hier_joint1={rngs('hier_joint1')}")

    # generator stability: count generator labelings that fall within label-perm control range
    emit(f"TOTAL_RUNTIME {time.time()-t_start:.2f}s")

    out_path = "multiscale_metric_output.txt"
    with open(out_path, "w", encoding="utf-8") as fh:
        fh.write("\n".join(out_lines) + "\n")
    print(f"[wrote {out_path}]")


if __name__ == "__main__":
    main()
