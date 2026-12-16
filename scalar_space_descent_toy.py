#!/usr/bin/env python3
"""
Exact toy falsification of certified scalar-space local search (Priority 9,
CODEX_NEXT_IDEAS_6.md; arithmetic-descent context Sec.133 / RESEARCH_LOG Sec.195).

Vertices of the scalar graph are z in {0,...,n-1} in b=ceil(log2 n) bits.
Neighborhood N(z): bit strings differing from z only on a contiguous bit
interval of length <= 3 (individual bit flips plus all contiguous block
replacements of length 2 or 3), restricted to valid scalars < n.  This is the
complete exact graph; no sampling.

Public target-independent feature dictionary Phi(z,Q) (evaluated with the public
base point G and scalar z):
  * scalar bit features z_i and adjacent-bit interactions z_i z_{i+1};
  * residual-coordinate features R_z=[z]G-Q: is_O, x(R_z), y(R_z);
  * coordinate comparisons of residual/target and forward endpoint/target;
  * forward left-to-right double-and-add scalar-arithmetic trace comparisons;
  * binary-addition carry bits of x(Q)+x(R_z) and two-limb disagreements.
The full dictionary has M=5b+ceil(log2 p)+12 features.  Compact/tiny aggregated
ablations and a point-only (no scalar-bit) ablation are also implemented.

A certificate is integer weights W, V_Q(z)=W.Phi(z,Q), such that every z!=k has
some z' in N(z) with V_Q(z') <= V_Q(z)-1.  All witnesses in this script are
verified exhaustively with integer arithmetic over every z and every neighbor;
SAT results are exact certificates.  General real MILP/Z3 feasibility of some
unions was hard (marked in the report); no unproved UNSAT claim is made except
the analytic target-independent scalar-only ordering contradiction.

No ECDLP speedup or O(n^(1/3)) claim is made.  Full orbit enumeration is a
diagnostic device only.
"""

from __future__ import annotations

import random
import sys
import time
from collections import deque

# name, p, a, b_curve, n, G (affine; all fixtures already in workspace)
FIXTURES = [
    ("T101", 101, 59, 6, 107, (78, 4)),
    ("T211", 211, 166, 158, 227, (155, 121)),
]

# Exact integer weight witnesses.  Each was found in an exploratory deterministic
# local search using the target labels, then quantized to integers and verified
# exhaustively here.  They are stored explicitly so this script is a fast
# deterministic certificate verifier (runtime well below 2 minutes).
W_T101_FULL_2T = [
    579, 589, 280, 215, -952, -359, 434, 643, 466, 595, -294, -922, 540,
    -797, 4, 13, -64, -561, 92, 224, 107, 274, 0, -433, 0, 1, 1000, -79,
    0, -370, 265, 0, 101, -239, -1, 272, 424, 81, 13, -76, -796, 107,
    274, 183, 551, 401, 139, -158, 107, 104, -198, -31, -412, -343,
]
W_T101_FULL_2X2 = [
    -807, 646, -28, 428, -1000, 561, 224, 327, 268, 271, -210, -374, 739,
    -807, -2, 5, 413, 156, 26, 92, -85, 397, 3, -223, 1, 0, 694, 196,
    3, -50, -40, 4, -4, -373, -2, -135, 231, 46, 183, 250, -807, -85,
    399, 201, 233, 290, 195, 260, 336, -238, -101, -42, -271, 66,
]
W_T211_TINY_2T = [
    -14, 10, 12, -22, 13, 12, -10, 10, 24, -7, 0, 0, -4, 4, -5, -2, -8,
    7, -1, 1, -12,
]
W_T101_POINTONLY_53 = [
    -52, -1, -1, -90, -80, 14, 27, -25, -29, 0, -38, 0, 0, 76, -37, 1,
    -72, 9, 0, 16, 4, 0, 40, 55, 14, 13, 6, -53, -25, -30, 0, 0, 1, -1,
    100, 13, 0, 40, -25, -45, -21,
]


# ---------------------------------------------------------------------------
# Elliptic-curve arithmetic, orbit, scalar graph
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
        lam = (3 * x1 * x1 + a) * pow((2 * y1) % p, -1, p) % p
    else:
        lam = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_neg(P, p):
    if P is None:
        return None
    return (P[0], (-P[1]) % p)


def ec_mul(k, P, p, a):
    R = None
    Q = P
    while k > 0:
        if k & 1:
            R = ec_add(R, Q, p, a)
        Q = ec_add(Q, Q, p, a)
        k >>= 1
    return R


def build_orbit(p, a, n, G):
    pts = [None]
    P = None
    for _ in range(1, n):
        P = ec_add(P, G, p, a)
        pts.append(P)
    assert len(set(pts)) == n, "orbit length mismatch"
    assert ec_add(pts[-1], G, p, a) is None, "G order mismatch"
    return pts


def neighbors(z, n, b):
    """All valid z' != z whose bit-difference support is a contiguous interval
    of length 1, 2 or 3 in the b-bit little-endian representation."""
    out = set()
    for length in (1, 2, 3):
        for i in range(0, b - length + 1):
            mask = ((1 << length) - 1) << i
            base = z & ~mask
            for v in range(1 << length):
                zz = base | (v << i)
                if zz < n and zz != z:
                    out.add(zz)
    return sorted(out)


def graph_neighbors(n, b):
    return [neighbors(z, n, b) for z in range(n)]


def distances_from(Ns, k):
    n = len(Ns)
    d = [-1] * n
    d[k] = 0
    q = deque([k])
    while q:
        z = q.popleft()
        for z2 in Ns[z]:
            if d[z2] < 0:
                d[z2] = d[z] + 1
                q.append(z2)
    assert min(d) == 0
    return d


def xy(P):
    if P is None:
        return 0, 0, 0
    return P[0], P[1], 1


# ---------------------------------------------------------------------------
# Public target-independent feature dictionary
# ---------------------------------------------------------------------------
def feature_rows(Q, G, p, a, n, b, L, orbit, perm=None, mode="full"):
    """Return rows z -> Phi(z,Q) as integer lists.

    perm: optional permutation of orbit indices modeling a random forward map:
          P_z = orbit[perm[z]] and trace prefix points orbit[perm[prefix]];
          the target index k must be fixed by perm so P_k=Q.
    mode: 'full', 'compact', 'tiny'.
    """
    xQ, yQ = Q[0], Q[1]
    half = L // 2
    lowmask = (1 << half) - 1
    rows = []
    for z in range(n):
        zi = z if perm is None else perm[z]
        P = orbit[zi]
        R = ec_add(P, ec_neg(Q, p), p, a)
        xP, yP, _ = xy(P)
        xR, yR, _ = xy(R)
        bits = [(z >> i) & 1 for i in range(b)]
        f = list(bits)
        adj = [bits[i] * bits[i + 1] for i in range(b - 1)]
        if mode == "full":
            f.extend(adj)
            scalar_count = 2 * b - 1
        else:
            f.append(sum(adj))
            scalar_count = b + 1
        # residual coordinates
        f.extend([1 if R is None else 0, xR, yR])
        # coordinate comparisons
        lt_xR = 1 if xR < xQ else 0
        lt_yR = 1 if yR < yQ else 0
        lt_xP = 1 if xP < xQ else 0
        lt_yP = 1 if yP < yQ else 0
        if mode == "tiny":
            f.extend([lt_xR, lt_yR, lt_xP, lt_yP])
        else:
            f.extend([
                lt_xR, lt_yR,
                1 if xR == xQ else 0, 1 if yR == yQ else 0,
                lt_xP, lt_yP,
            ])
        # forward left-to-right double-and-add trace: prefix accumulators
        pref = 0
        tr_eq, tr_ltx, tr_lty = [], [], []
        for pos in range(b - 1, -1, -1):
            pref = (2 * pref + ((z >> pos) & 1)) % n
            idx = pref if perm is None else perm[pref]
            A = orbit[idx]
            xa, ya, _ = xy(A)
            tr_eq.append(1 if A == Q else 0)
            tr_ltx.append(1 if xa < xQ else 0)
            tr_lty.append(1 if ya < yQ else 0)
        if mode == "full":
            for j in range(b):
                f.extend([tr_eq[j], tr_ltx[j], tr_lty[j]])
        else:
            f.extend([sum(tr_eq), sum(tr_ltx), sum(tr_lty)])
        # binary carries of x(Q)+x(R_z)
        carries = []
        c = 0
        for i in range(L):
            s = ((xQ >> i) & 1) + ((xR >> i) & 1) + c
            c = s >> 1
            carries.append(c)
        limb = [
            1 if (xR & lowmask) != (xQ & lowmask) else 0,
            1 if (xR >> half) != (xQ >> half) else 0,
            1 if (yR & lowmask) != (yQ & lowmask) else 0,
            1 if (yR >> half) != (yQ >> half) else 0,
        ]
        if mode == "full":
            f.extend(carries)
            f.extend(limb)
        elif mode == "compact":
            f.append(sum(carries))
            f.extend(limb)
        else:  # tiny
            f.append(sum(carries))
            f.append(sum(limb))
        rows.append(f)
    assert len(rows[0]) == expected_M(n, p, b, L, mode)
    return rows


def expected_M(n, p, b, L, mode):
    if mode == "full":
        return 5 * b + L + 12
    if mode == "compact":
        return b + 18
    if mode == "tiny":
        return b + 13
    raise ValueError(mode)


def point_only_rows(rows, b):
    s = 2 * b - 1
    return [r[s:] for r in rows]


# ---------------------------------------------------------------------------
# Exact exhaustive certificate checking (integer arithmetic)
# ---------------------------------------------------------------------------
def exact_check(W, rows, Ns, k):
    n = len(rows)
    M = len(W)
    assert all(len(r) == M for r in rows)
    vals = [sum(W[i] * rows[z][i] for i in range(M)) for z in range(n)]
    lms = []
    mindrop = None
    for z in range(n):
        if z == k:
            continue
        drop = max(vals[z] - vals[z2] for z2 in Ns[z])
        if drop < 1:
            lms.append(z)
        if mindrop is None or drop < mindrop:
            mindrop = drop
    vk_min = all(vals[z] > vals[k] for z in range(n) if z != k)
    H = max(vals) - vals[k]
    pot_range = max(vals) - min(vals)
    support = sum(1 for x in W if x != 0)
    cbits = max(abs(x).bit_length() for x in W) if any(W) else 0
    return {
        "lms": len(lms), "lms_list": lms[:6], "mindrop": mindrop,
        "H": H, "range": pot_range, "Vk_is_min": vk_min,
        "support": support, "coeff_bits": cbits,
    }


def bit_witness_full(k, b, M):
    W = [0] * M
    for i in range(b):
        W[i] = 1 - 2 * ((k >> i) & 1)
    return W


def exact_bit_certificate(k, b, Ns, n):
    """Direct check of V(z)=sum_i (1-2 k_i) z_i = Hamming(z,k)-popcount(k)."""
    W = [1 - 2 * ((k >> i) & 1) for i in range(b)]
    vals = [sum(W[i] * ((z >> i) & 1) for i in range(b)) for z in range(n)]
    for z in range(n):
        if z == k:
            continue
        assert any(vals[z2] <= vals[z] - 1 for z2 in Ns[z]), (k, z)
    assert all(vals[z] > vals[k] for z in range(n) if z != k)
    return max(vals) - vals[k]


# ---------------------------------------------------------------------------
# Main deterministic diagnostics
# ---------------------------------------------------------------------------
def main():
    t0 = time.time()
    out = []
    def log(s=""):
        out.append(s)
        print(s, flush=True)

    log("Scalar-space certified local search: exact toy falsification")
    log("Command: python scalar_space_descent_toy.py")
    log("Seed for random forward permutations: 20261216")
    log("")

    data = {}
    log("=" * 78)
    log("A. FIXTURES, FULL SCALAR GRAPHS, FEATURE DICTIONARIES")
    log("=" * 78)
    for name, p, a, bcurve, n, G in FIXTURES:
        b = (n - 1).bit_length()
        L = (p - 1).bit_length()
        orbit = build_orbit(p, a, n, G)
        Ns = graph_neighbors(n, b)
        deg = [len(x) for x in Ns]
        # all-pairs-ish eccentricities by BFS from every target
        ecc = [max(distances_from(Ns, k)) for k in range(n)]
        data[name] = dict(p=p, a=a, n=n, G=G, b=b, L=L, orbit=orbit, Ns=Ns)
        M_full = expected_M(n, p, b, L, "full")
        M_compact = expected_M(n, p, b, L, "compact")
        M_tiny = expected_M(n, p, b, L, "tiny")
        M_point = M_full - (2 * b - 1)
        log(f"{name}: p={p} a={a} n={n} (prime order) G={G} b=ceil(log2 n)={b} L=ceil(log2 p)={L}")
        log(f"  full orbit verified length {n}; graph symmetric with |N(z)| min/mean/max = "
            f"{min(deg)}/{sum(deg)/n:.2f}/{max(deg)} (Delta={max(deg)})")
        log(f"  graph eccentricity over all n targets min/mean/max = "
            f"{min(ecc)}/{sum(ecc)/n:.2f}/{max(ecc)}")
        log(f"  feature dimensions M: full={M_full} [scalar bits {b} + adjAND {b-1} + residual 3 "
            f"+ coords 6 + trace 3*{b} + carries {L} + limbs 4]")
        log(f"  ablations: compact={M_compact}, tiny={M_tiny}, point-only(no scalar bits)={M_point}")
        log("")

    # Precompute cached feature tables needed for held-out sweeps.
    cache = {}
    def get_rows(name, Gval, mode, perm=None, target_k=None):
        d = data[name]
        key = (name, Gval, mode, tuple(perm) if perm is not None else None)
        if key not in cache:
            orbit = d["orbit"] if Gval == d["G"] else build_orbit(d["p"], d["a"], d["n"], Gval)
            # For generator change we cache orbit separately inside feature_rows call.
            Qs = {}
            table = None
            cache[key] = (orbit, None)
        # Build/cache full per-target rows under this (G, mode, perm) lazily.
        orbitG, rows_by_k = cache[key]
        if rows_by_k is None:
            rows_by_k = {}
            cache[key] = (orbitG, rows_by_k)
        if target_k not in rows_by_k:
            d = data[name]
            Q = orbitG[target_k]
            rows_by_k[target_k] = feature_rows(Q, Gval, d["p"], d["a"], d["n"], d["b"], d["L"],
                                               orbitG, perm=perm, mode=mode)
        return orbitG, rows_by_k[target_k]

    # -----------------------------------------------------------------------
    log("=" * 78)
    log("B. UNRESTRICTED FITTING / MEMORIZATION DIAGNOSTICS")
    log("=" * 78)
    for name in ("T101", "T211"):
        d = data[name]
        n, b, Ns, orbit, G, p, a, L = d["n"], d["b"], d["Ns"], d["orbit"], d["G"], d["p"], d["a"], d["L"]
        Hs = []
        t = time.time()
        for k in range(n):
            Hs.append(exact_bit_certificate(k, b, Ns, n))
        dt = time.time() - t
        log(f"{name}: scalar-bit memorized witness W_i=1-2*k_i for all n={n} targets:")
        log(f"  EXACT SAT {n}/{n}; H range {min(Hs)}..{max(Hs)} (<=b={b} for these n); "
            f"coeff bits=1; support={b}; direct graph check {dt:.2f}s")
        for k in (53, 89) if name == "T101" else (137, 73):
            log(f"  target k={k}: H={exact_bit_certificate(k, b, Ns, n)}")
    log("  Interpretation: every per-target instance with scalar-bit features is trivially")
    log("  certifiable using the hidden scalar bits k; this is label memorization, not discovery.")

    # Point-only per-target overfit witness (T101, k=53), and held-out / random permutation.
    name = "T101"; d = data[name]; n, b, Ns = d["n"], d["b"], d["Ns"]
    p, a, L, G, orbit = d["p"], d["a"], d["L"], d["G"], d["orbit"]
    M_point = len(W_T101_POINTONLY_53)
    _, rows53 = get_rows(name, G, "full", None, 53)
    po53 = point_only_rows(rows53, b)
    r = exact_check(W_T101_POINTONLY_53, po53, Ns, 53)
    log(f"T101 point-only dictionary (M={M_point}, no scalar bits, trained using k=53):")
    log(f"  EXACT SAT on k=53: local_minima={r['lms']} mindrop={r['mindrop']} H={r['H']} "
        f"coeff_bits={r['coeff_bits']} support={r['support']}")
    good = []
    lms_all = []
    t = time.time()
    for k in range(1, n):
        _, rows = get_rows(name, G, "full", None, k)
        rr = exact_check(W_T101_POINTONLY_53, point_only_rows(rows, b), Ns, k)
        if rr["lms"] == 0:
            good.append(k)
        lms_all.append(rr["lms"])
    log(f"  held-out same-G targets 1..{n-1}: certified {len(good)}/{n-1} (good={good}), "
        f"failed {sum(1 for x in lms_all if x>0)}, mean local minima {sum(lms_all)/len(lms_all):.2f} [{time.time()-t:.2f}s]")

    # Random forward permutation controls (permutation fixes the target index).
    for name, k in (("T101", 53), ("T211", 137)):
        d = data[name]; n, b, Ns, G = d["n"], d["b"], d["Ns"], d["G"]
        M_full = expected_M(n, d["p"], b, d["L"], "full")
        rng = random.Random(20261216)
        others = [i for i in range(n) if i != k]
        rng.shuffle(others)
        perm = [0] * n
        perm[k] = k
        for i, val in zip([i for i in range(n) if i != k], others):
            perm[i] = val
        W = bit_witness_full(k, b, M_full)
        _, rows_true = get_rows(name, G, "full", None, k)
        _, rows_perm = get_rows(name, G, "full", tuple(perm), k)
        rt = exact_check(W, rows_true, Ns, k)
        rp = exact_check(W, rows_perm, Ns, k)
        log(f"{name} random-forward-permutation control (1 seeded perm fixing target k={k}):")
        log(f"  scalar-bit witness TRUE map: EXACT SAT lms={rt['lms']} H={rt['H']} mindrop={rt['mindrop']}")
        log(f"  scalar-bit witness PERM map: EXACT SAT lms={rp['lms']} H={rp['H']} mindrop={rp['mindrop']}")
    # point-only learned witness fails on a random forward permutation
    name = "T101"; d = data[name]; n, b, Ns, G = d["n"], d["b"], d["Ns"], d["G"]
    rng = random.Random(20261216)
    k = 53
    others = [i for i in range(n) if i != k]
    rng.shuffle(others)
    perm = [0] * n
    perm[k] = k
    for i, val in zip([i for i in range(n) if i != k], others):
        perm[i] = val
    _, rows_perm = get_rows(name, G, "full", tuple(perm), k)
    rp = exact_check(W_T101_POINTONLY_53, point_only_rows(rows_perm, b), Ns, k)
    log(f"T101 point-only k=53 witness on random forward permutation:")
    log(f"  EXACT FAIL lms={rp['lms']} at {rp['lms_list']} mindrop={rp['mindrop']} H={rp['H']}")

    # Unrestricted one-hot / free-vertex potential diagnostic (memorization).
    name = "T101"; d = data[name]; n, b, Ns = d["n"], d["b"], d["Ns"]
    k = 53
    dist = distances_from(Ns, k)
    H_free = max(dist)
    lms_free = 0
    for z in range(n):
        if z == k:
            continue
        if not any(dist[z2] <= dist[z] - 1 for z2 in Ns[z]):
            lms_free += 1
    log(f"T101 unrestricted free-vertex potential (one-hot, n={n} free weights; known k=53):")
    log(f"  EXACT SAT V(z)=dist(z,k): local_minima={lms_free} H=eccentricity={H_free}; "
        f"requires n=107 free parameters and full graph/label training (pure memorization).")
    log("")

    # -----------------------------------------------------------------------
    log("=" * 78)
    log("C. SHARED WEIGHT VECTORS ACROSS TARGETS / GENERATORS")
    log("=" * 78)
    log("C.1 Target-independent scalar-only dictionary (bits + adjacent AND): EXACT UNSAT for any")
    log("    two distinct targets k1!=k2 with one shared W. Proof: if W certifies k1, the")
    log("    decreasing path from k2 to k1 gives V(k2)>=V(k1)+1; if W certifies k2, similarly")
    log("    V(k1)>=V(k2)+1; adding gives 0>=2, contradiction. (V is target-independent here.)")
    log("")

    # T101 full shared 2 targets (same G)
    name = "T101"; d = data[name]; n, b, Ns, G, p, a, L = d["n"], d["b"], d["Ns"], d["G"], d["p"], d["a"], d["L"]
    G2 = ec_mul(2, G, p, a)
    tr_t101_2t = [53, 89]
    rlist = []
    for k in tr_t101_2t:
        _, rows = get_rows(name, G, "full", None, k)
        rlist.append(exact_check(W_T101_FULL_2T, rows, Ns, k))
    log(f"T101 full M={len(W_T101_FULL_2T)} SHARED W for targets {tr_t101_2t} (generator G):")
    log(f"  EXACT SAT: per-target local_minima={[r['lms'] for r in rlist]}, mindrop={[r['mindrop'] for r in rlist]}, "
        f"H={[r['H'] for r in rlist]}, coeff_bits={rlist[0]['coeff_bits']}, support={rlist[0]['support']}")
    # held-out same G and generator 2G
    for glabel, Gv in (("same G", G), ("replacement G'=2G", G2)):
        good = []
        lms_all = []
        for k in range(1, n):
            _, rows = get_rows(name, Gv, "full", None, k)
            rr = exact_check(W_T101_FULL_2T, rows, Ns, k)
            if rr["lms"] == 0:
                good.append(k)
            lms_all.append(rr["lms"])
        train_good = [(k, k in good) for k in tr_t101_2t]
        log(f"  held-out all targets 1..{n-1} under {glabel}: certified {len(good)}/{n-1}, failed "
            f"{sum(1 for x in lms_all if x>0)}; training-target status {train_good}; good[:20]={good[:20]}")

    # T211 tiny shared 2 targets
    name = "T211"; d = data[name]; n, b, Ns, G, p, a, L = d["n"], d["b"], d["Ns"], d["G"], d["p"], d["a"], d["L"]
    G2 = ec_mul(2, G, p, a)
    tr_t211 = [137, 73]
    rlist = []
    for k in tr_t211:
        _, rows = get_rows(name, G, "tiny", None, k)
        rlist.append(exact_check(W_T211_TINY_2T, rows, Ns, k))
    log(f"T211 tiny M={len(W_T211_TINY_2T)} SHARED W for targets {tr_t211} (generator G):")
    log(f"  EXACT SAT: per-target local_minima={[r['lms'] for r in rlist]}, mindrop={[r['mindrop'] for r in rlist]}, "
        f"H={[r['H'] for r in rlist]}, coeff_bits={rlist[0]['coeff_bits']}, support={rlist[0]['support']}")
    for glabel, Gv in (("same G", G), ("replacement G'=2G", G2)):
        good = []
        lms_all = []
        for k in range(1, n):
            _, rows = get_rows(name, Gv, "tiny", None, k)
            rr = exact_check(W_T211_TINY_2T, rows, Ns, k)
            if rr["lms"] == 0:
                good.append(k)
            lms_all.append(rr["lms"])
        train_good = [(k, k in good) for k in tr_t211]
        log(f"  held-out all targets 1..{n-1} under {glabel}: certified {len(good)}/{n-1}, failed "
            f"{sum(1 for x in lms_all if x>0)}; training-target status {train_good}; good={good[:20]}")

    # T101 full shared 2 targets x 2 generators
    name = "T101"; d = data[name]; n, b, Ns, G, p, a, L = d["n"], d["b"], d["Ns"], d["G"], d["p"], d["a"], d["L"]
    G2 = ec_mul(2, G, p, a)
    train_insts = [(k, Gv) for k in (53, 89) for Gv in (G, G2)]
    rlist = []
    for k, Gv in train_insts:
        _, rows = get_rows(name, Gv, "full", None, k)
        rlist.append(exact_check(W_T101_FULL_2X2, rows, Ns, k))
    log(f"T101 full M={len(W_T101_FULL_2X2)} SHARED W for 2 targets x 2 generators "
        f"(k in {{53,89}}, G and G'=2G):")
    log(f"  EXACT SAT 4/4: local_minima={[r['lms'] for r in rlist]}, mindrop={[r['mindrop'] for r in rlist]}, "
        f"H={[r['H'] for r in rlist]}, coeff_bits={rlist[0]['coeff_bits']}, support={rlist[0]['support']}")
    for glabel, Gv in (("G", G), ("G'=2G", G2)):
        good = []
        lms_all = []
        for k in range(1, n):
            _, rows = get_rows(name, Gv, "full", None, k)
            rr = exact_check(W_T101_FULL_2X2, rows, Ns, k)
            if rr["lms"] == 0:
                good.append(k)
            lms_all.append(rr["lms"])
        log(f"  held-out all targets 1..{n-1} under {glabel}: certified {len(good)}/{n-1}, failed "
            f"{sum(1 for x in lms_all if x>0)}; good[:20]={good[:20]}")

    # Shared weight across multiple generators for one fixed target (scalar-bit witness).
    name = "T101"; d = data[name]; n, b, Ns, G, p, a, L = d["n"], d["b"], d["Ns"], d["G"], d["p"], d["a"], d["L"]
    G2 = ec_mul(2, G, p, a); G3 = ec_mul(3, G, p, a)
    k = 53
    M_full = expected_M(n, p, b, L, "full")
    Wbits = bit_witness_full(k, b, M_full)
    rr = []
    for Gv in (G, G2, G3):
        _, rows = get_rows(name, Gv, "full", None, k)
        rr.append(exact_check(Wbits, rows, Ns, k))
    log(f"T101 fixed-target shared W across 3 generators G,2G,3G (k=53, scalar-bit witness M={M_full}):")
    log(f"  EXACT SAT 3/3: local_minima={[r['lms'] for r in rr]}, H={[r['H'] for r in rr]}, "
        f"coeff_bits={rr[0]['coeff_bits']}, support={rr[0]['support']} (works for every generator).")
    log("")

    # -----------------------------------------------------------------------
    log("=" * 78)
    log("D. CONTROLS: PLANTED DESCENDING POTENTIAL AND DICTIONARY ABLATIONS")
    log("=" * 78)
    for name, k in (("T101", 53), ("T211", 137)):
        d = data[name]; n, b, Ns = d["n"], d["b"], d["Ns"]
        dist = distances_from(Ns, k)
        rows = [[dist[z]] for z in range(n)]
        rr = exact_check([1], rows, Ns, k)
        log(f"{name} planted positive control Phi_plant(z)=dist_graph(z,k), k={k}, W=[1]:")
        log(f"  EXACT SAT: local_minima={rr['lms']} mindrop={rr['mindrop']} H={rr['H']}=eccentricity "
            f"coeff_bits={rr['coeff_bits']} support={rr['support']}")
    log("  Positive control confirms the exact checker detects genuine descending potentials.")
    log("")
    log("Dictionary ablations / hardness notes:")
    log("  * Full dictionary (M=54/60) per-target: EXACT SAT via scalar-bit witness (memorization).")
    log("  * Point-only full-feature dictionary (T101 M=41): EXACT SAT on trained target k=53,")
    log("    but only 1/106 targets certified (and fails random forward permutation).")
    log("  * Scalar-only shared weights across two distinct targets: EXACT UNSAT by ordering")
    log("    contradiction above.")
    log("  * Shared full dictionary can be overfitted to 2 targets (T101 M=54; T211 tiny M=21;")
    log("    T101 full also jointly to 2 targets x 2 generators), exact certificates verified,")
    log("    but held-out certification rates are tiny (see Sec.C).")
    log("  * Joint 2-target x 2-generator shared fitting for T211 (full/tiny) and T101 tiny:")
    log("    z3 QF_LRA and scipy/HiGHS MILP with big-M timed out/unknown in exploratory runs;")
    log("    deterministic hill-climb found no zero-local-minimum witness. Marked HARD/UNKNOWN")
    log("    (no UNSAT claim; not needed for the stopping verdict).")
    log("")
    log("=" * 78)
    log("E. COST / STOPPING VERDICT")
    log("=" * 78)
    log("  Cost identity: T = C_training + C_construction + O(H * Delta * C_V).")
    log("  Delta=22 (T101) / 27 (T211); H=6..8 for memorized bit witness, but coeff bits=1")
    log("  require knowing k (training on labels; discovery from Q alone is ECDLP). Learned")
    log("  shared/point-only witnesses have H=207..9509 and coeff bits=5..10, were trained with")
    log("  hidden k labels/random restarts, and fail almost all held-out targets; no public")
    log("  discovery or bounded-range global certificate was found. Strict decrease with large H")
    log("  also permits descent paths up to H steps, not logarithmic paths. Full graph/orbit")
    log("  enumeration is diagnostic only; no O(n^(1/3))/ECDLP claim.")
    total = time.time() - t0
    log(f"Total runtime: {total:.2f}s")
    with open("scalar_space_descent_output.txt", "w", encoding="utf-8") as f:
        f.write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
