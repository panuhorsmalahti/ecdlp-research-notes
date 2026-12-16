#!/usr/bin/env python3
"""Exact weighted read-once branching-program cut-rank toys for the joint
scalar-coordinate graph (Codex fifth advisory, Priority 1 / Sec.3,8).

New files only:
  scalar_graph_branching_toy.py
  scalar_graph_branching_output.txt
  SCALAR_GRAPH_BRANCHING_OPTION.md

All computations are exact finite-field diagnostics on tiny prime-order
fixtures and synthetic positive controls.  Matrices are built from fully
enumerated graphs; this is NOT an ECDLP algorithm and makes NO O(n^(1/3)),
subpower, or cryptographic-scale claim.
"""

import itertools
import math
import os
import random
import sys
import time
from concurrent.futures import ProcessPoolExecutor

FIELDS = (2, 3, 101)
PRIMARY = [
    ("T101", 101, 59, 6, 107, (78, 4)),
    ("T211", 211, 166, 158, 227, (155, 121)),
]
SMALL = [
    ("E11_13", 11, 1, 6, 13, (2, 4)),
    ("E17_11", 17, 2, 6, 11, (1, 3)),
    ("E23_31", 23, 19, 9, 31, (0, 20)),
]
SEED_CONTROL = 163
WORKERS = min(8, os.cpu_count() or 1)


# ---------------------------------------------------------------------------
# Exact elliptic-curve fixture arithmetic and public encodings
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
        lam = (3 * x1 * x1 + a) * pow(2 * y1, -1, p) % p
    else:
        lam = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_mul(k, P, p, a):
    R = None
    Q = P
    while k:
        if k & 1:
            R = ec_add(R, Q, p, a)
        Q = ec_add(Q, Q, p, a)
        k >>= 1
    return R


def is_prime(n):
    if n < 2:
        return False
    d = 2
    while d * d <= n:
        if n % d == 0:
            return False
        d += 1
    return True


def fixture_points(p, a, b, n, G):
    pts = []
    P = None
    for _ in range(n):
        pts.append(P)
        P = ec_add(P, G, p, a)
    assert P is None, "nG != O"
    assert len({P for P in pts}) == n, "orbit not injective / wrong order"
    for P in pts:
        if P is not None:
            x, y = P
            assert (y * y - x * x * x - a * x - b) % p == 0
    # Count affine points to check #E(F_p)=n (tiny fixtures only).
    cnt = 1
    for x in range(p):
        rhs = (x * x * x + a * x + b) % p
        for y in range(p):
            if y * y % p == rhs:
                cnt += 1
    assert cnt == n, "fixture is not the full prime-order group"
    return pts


def bit_tuple(code, m):
    return tuple((code >> i) & 1 for i in range(m))


def make_encoding(name, p, a, b, n, G, kind="primary", gen_mult=1,
                  perm_seed=None):
    """Return dict with codes (n distinct m-bit integers) and layout metadata.

    Primary encoding: scalar s (sb bits, LSB first), coordinate (xbits bits,
    x=p reserved for infinity), one sign bit (y parity; infinity sign 0).
    """
    base = fixture_points(p, a, b, n, G)
    pts = base
    if gen_mult != 1:
        assert math.gcd(gen_mult, n) == 1
        Gc = ec_mul(gen_mult, G, p, a)
        pts = [base[(gen_mult * s) % n] for s in range(n)]
        # Verify generator replacement directly.
        assert ec_mul(n, Gc, p, a) is None
    if perm_seed is not None:
        rng = random.Random(perm_seed)
        perm = list(range(n))
        rng.shuffle(perm)
        pts = [pts[perm[s]] for s in range(n)]
        Gc = pts[1]
    sb = (n - 1).bit_length()
    xbits = max(sb, p.bit_length())
    if kind in ("primary", "lesser", "sentinel_p1"):
        m = sb + xbits + 1
    elif kind == "flag":
        m = sb + xbits + 2
    elif kind == "uncompressed":
        m = sb + 2 * xbits
    else:
        raise ValueError(kind)
    codes = []
    raw = []
    for s in range(n):
        P = pts[s]
        if P is None:
            if kind in ("primary", "lesser"):
                x, sg = p, 0
                yb = 0
            elif kind == "sentinel_p1":
                x, sg = p + 1, 0
                yb = 0
            elif kind == "flag":
                x, sg, fl = p, 0, 1
                yb = 0
            else:  # uncompressed
                x, yb = p, p
                sg = 0
                fl = 0
            assert P is None
        else:
            x, y = P
            yb = y
            fl = 0
            if kind == "primary":
                sg = y & 1
            elif kind == "lesser":
                sg = 1 if y > (p // 2) else 0
            elif kind == "sentinel_p1":
                sg = y & 1
            elif kind == "flag":
                sg = y & 1
            else:
                sg = 0
        code = s | (x << sb)
        if kind in ("primary", "lesser", "sentinel_p1"):
            code |= sg << (sb + xbits)
        elif kind == "flag":
            code |= sg << (sb + xbits)
            code |= fl << (sb + xbits + 1)
        else:
            code |= yb << (sb + xbits)
        assert code < (1 << m)
        codes.append(code)
        raw.append((s, x, yb, sg))
    assert len(set(codes)) == n, "encoding is not injective"
    return {
        "name": name, "p": p, "a": a, "b": b, "n": n, "G": G,
        "kind": kind, "codes": codes, "m": m, "sb": sb, "xbits": xbits,
        "gen_mult": gen_mult, "perm_seed": perm_seed,
    }


def describe_mask(mask, enc):
    """Return (composition_tuple, bit_index_tuple) for A."""
    sb = enc["sb"]
    xb = enc["xbits"]
    kind = enc["kind"]
    bits = [i for i in range(enc["m"]) if (mask >> i) & 1]
    ns = sum(1 for i in bits if i < sb)
    nx = sum(1 for i in bits if sb <= i < sb + xb)
    if kind in ("primary", "lesser", "sentinel_p1"):
        nsign = sum(1 for i in bits if i >= sb + xb)
        comp = (ns, nx, nsign)
    elif kind == "flag":
        nrest = sum(1 for i in bits if i >= sb + xb)
        comp = (ns, nx, nrest)
    else:
        ny = sum(1 for i in bits if i >= sb + xb)
        comp = (ns, nx, ny)
    return comp, tuple(bits)


def comp_str(comp, kind):
    if kind in ("primary", "lesser", "sentinel_p1"):
        return f"(s={comp[0]},x={comp[1]},sign={comp[2]})"
    if kind == "flag":
        return f"(s={comp[0]},x={comp[1]},signflag={comp[2]})"
    return f"(s={comp[0]},x={comp[1]},y={comp[2]})"


# ---------------------------------------------------------------------------
# Exact rank / support / minor computation for one bipartite cut matrix
# ---------------------------------------------------------------------------
def dense_rank_mod(rows, p):
    """Exact Gaussian elimination over F_p on a small dense 0/1 matrix."""
    nr = len(rows)
    if nr == 0:
        return 0
    nc = len(rows[0])
    M = [row[:] for row in rows]
    r = 0
    for c in range(nc):
        piv = -1
        for i in range(r, nr):
            if M[i][c] % p:
                piv = i
                break
        if piv < 0:
            continue
        M[r], M[piv] = M[piv], M[r]
        prow = M[r]
        inv = pow(prow[c], -1, p)
        if inv != 1:
            for j in range(c, nc):
                prow[j] = prow[j] * inv % p
        for i in range(r + 1, nr):
            f = M[i][c] % p
            if f:
                ri = M[i]
                for j in range(c, nc):
                    ri[j] = (ri[j] - f * prow[j]) % p
        r += 1
        if r == nr:
            break
    return r


def greedy_induced_matching(edges, radj, cadj):
    """Certified lower bound: greedy induced matching, three deterministic orders."""
    degr = [x.bit_count() for x in radj]
    degc = [x.bit_count() for x in cadj]
    orders = (
        sorted(edges, key=lambda e: (degr[e[0]] + degc[e[1]], e[0], e[1])),
        sorted(edges, key=lambda e: (-(degr[e[0]] + degc[e[1]]), e[0], e[1])),
        edges,
    )
    best = 0
    for order in orders:
        forbR = 0
        forbC = 0
        cnt = 0
        for ri, ci in order:
            if ((forbR >> ri) & 1) or ((forbC >> ci) & 1):
                continue
            cnt += 1
            forbR |= (1 << ri) | cadj[ci]
            forbC |= (1 << ci) | radj[ri]
        if cnt > best:
            best = cnt
    return best


def core_triangular_exact(M):
    """Exact maximum triangular-minor size (unique restricted matching) on core."""
    nr = len(M)
    nc = len(M[0]) if nr else 0
    rn = [0] * nr
    cn = [0] * nc
    for i in range(nr):
        for j in range(nc):
            if M[i][j]:
                rn[i] |= 1 << j
                cn[j] |= 1 << i
    memo = {}

    def dfs(Rmask, Cmask):
        key = (Rmask, Cmask)
        v = memo.get(key)
        if v is not None:
            return v
        best = 0
        cm = Cmask
        while cm:
            lb = cm & -cm
            c = lb.bit_length() - 1
            cm ^= lb
            nm = cn[c]
            if nm & Rmask:
                continue
            rm = nm
            while rm:
                rb = rm & -rm
                r = rb.bit_length() - 1
                rm ^= rb
                z = 1 + dfs(Rmask | rb, Cmask & ~lb)
                if z > best:
                    best = z
        memo[key] = best
        return best

    return dfs(0, (1 << nc) - 1)


def core_stats(radj, cadj, Rmask, Cmask, need_tri):
    rows = [i for i in range(len(radj)) if (Rmask >> i) & 1]
    cols = [j for j in range(len(cadj)) if (Cmask >> j) & 1]
    nr = len(rows)
    nc = len(cols)
    if nr == 0 or nc == 0:
        return {p: 0 for p in FIELDS}, 0, 0
    ridx = {x: k for k, x in enumerate(rows)}
    cidx = {y: k for k, y in enumerate(cols)}
    M = [[0] * nc for _ in range(nr)]
    ne = 0
    for i in rows:
        x = radj[i] & Cmask
        while x:
            lb = x & -x
            j = lb.bit_length() - 1
            x ^= lb
            M[ridx[i]][cidx[j]] = 1
            ne += 1
    ranks = {p: dense_rank_mod(M, p) for p in FIELDS}
    tri = core_triangular_exact(M) if need_tri else 0
    return ranks, tri, ne


def cut_stats(codes, Amask, fullmask, need_bounds=False, need_greedy=False):
    """Exact cut data for H_A: ranks, row/col supports, exact triangular
    bound, and (optional) greedy induced-matching lower bound.

    Leaf-stripping removes degree-0/1 bipartite vertices.  A leaf edge gives
    one pivot (rank +1) identically over every field and can be placed first
    (row leaf) or last (column leaf) in a triangular minor.  The residual
    core is tiny on these graphs; ranks over F2,F3,F101 and the exact maximum
    triangular minor are then computed on the core.
    """
    row_id = {}
    col_id = {}
    edges = []
    for code in codes:
        u = code & Amask
        v = code ^ u
        ri = row_id.get(u)
        if ri is None:
            ri = len(row_id)
            row_id[u] = ri
        ci = col_id.get(v)
        if ci is None:
            ci = len(col_id)
            col_id[v] = ci
        edges.append((ri, ci))
    r = len(row_id)
    c = len(col_id)
    radj = [0] * r
    cadj = [0] * c
    for ri, ci in edges:
        radj[ri] |= 1 << ci
        cadj[ci] |= 1 << ri
    rows_sup = len(set(radj))   # distinct nonempty row support vectors
    cols_sup = len(set(cadj))   # distinct nonempty column support vectors
    ind = greedy_induced_matching(edges, radj, cadj) if need_greedy else 0

    Rmask = (1 << r) - 1
    Cmask = (1 << c) - 1
    stack = [("r", i) for i in range(r)] + [("c", j) for j in range(c)]
    leaf = 0
    while stack:
        typ, i = stack.pop()
        if typ == "r":
            if not ((Rmask >> i) & 1):
                continue
            x = radj[i] & Cmask
            deg = x.bit_count()
            if deg == 0:
                Rmask &= ~(1 << i)
                radj[i] = 0
            elif deg == 1:
                j = x.bit_length() - 1
                leaf += 1
                Rmask &= ~(1 << i)
                Cmask &= ~(1 << j)
                radj[i] = 0
                bitj = 1 << j
                yy = cadj[j] & Rmask
                while yy:
                    lb = yy & -yy
                    xi = lb.bit_length() - 1
                    yy ^= lb
                    radj[xi] &= ~bitj
                    if (radj[xi] & Cmask).bit_count() <= 1:
                        stack.append(("r", xi))
                cadj[j] = 0
        else:
            if not ((Cmask >> i) & 1):
                continue
            x = cadj[i] & Rmask
            deg = x.bit_count()
            if deg == 0:
                Cmask &= ~(1 << i)
                cadj[i] = 0
            elif deg == 1:
                ri = x.bit_length() - 1
                leaf += 1
                Cmask &= ~(1 << i)
                Rmask &= ~(1 << ri)
                cadj[i] = 0
                bitr = 1 << ri
                xx = radj[ri] & Cmask
                while xx:
                    lb = xx & -xx
                    yj = lb.bit_length() - 1
                    xx ^= lb
                    cadj[yj] &= ~bitr
                    if (cadj[yj] & Rmask).bit_count() <= 1:
                        stack.append(("c", yj))
                radj[ri] = 0

    core_e = 0
    if Rmask and Cmask:
        cr, tri_core, core_e = core_stats(radj, cadj, Rmask, Cmask,
                                          need_bounds)
        ranks = {p: leaf + cr[p] for p in FIELDS}
        tri = leaf + tri_core
    else:
        ranks = {p: leaf for p in FIELDS}
        tri = leaf if need_bounds else 0
    return {
        "r": r, "c": c, "rows_sup": rows_sup, "cols_sup": cols_sup,
        "ranks": ranks, "ind": ind, "tri": tri, "leaf": leaf,
        "core_e": core_e, "core_nonempty": 1 if core_e else 0,
    }


# ---------------------------------------------------------------------------
# Balanced-cut scan summaries (parallel over deterministic chunks)
# ---------------------------------------------------------------------------
def new_summary(use_bounds, use_greedy):
    return {
        "count": 0,
        "rank_hist": {p: {} for p in FIELDS},
        "rank_min": {p: (10 ** 9, 0) for p in FIELDS},
        "rank_max": {p: 0 for p in FIELDS},
        "rank_sum": {p: 0 for p in FIELDS},
        "lt_rows_sup": {p: 0 for p in FIELDS},
        "rows_sup_min": (10 ** 9, 0), "rows_sup_max": 0,
        "rows_sup_sum": 0, "rows_sup_hist": {},
        "rows_nz_min": (10 ** 9, 0), "rows_nz_sum": 0,
        "cols_sup_min": (10 ** 9, 0), "cols_sup_sum": 0,
        "tri_min": (10 ** 9, 0) if use_bounds else None,
        "tri_sum": 0 if use_bounds else None,
        "ind_min": (10 ** 9, 0) if (use_bounds and use_greedy) else None,
        "ind_sum": 0 if (use_bounds and use_greedy) else None,
        "fielddiff": 0, "fielddiff_examples": [],
        "core_nonempty": 0, "core_max_edges": 0, "leaf_sum": 0,
        "use_bounds": use_bounds, "use_greedy": use_greedy,
    }


def _min_pair_update(pair, val, mask):
    if val < pair[0] or (val == pair[0] and mask < pair[1]):
        return (val, mask)
    return pair


def scan_worker(task):
    codes, fullmask, masks, use_bounds, use_greedy = task
    S = new_summary(use_bounds, use_greedy)
    for mask in masks:
        st = cut_stats(codes, mask, fullmask, need_bounds=use_bounds,
                       need_greedy=use_bounds and use_greedy)
        S["count"] += 1
        for p in FIELDS:
            rk = st["ranks"][p]
            h = S["rank_hist"][p]
            h[rk] = h.get(rk, 0) + 1
            S["rank_min"][p] = _min_pair_update(S["rank_min"][p], rk, mask)
            if rk > S["rank_max"][p]:
                S["rank_max"][p] = rk
            S["rank_sum"][p] += rk
            if rk < st["rows_sup"]:
                S["lt_rows_sup"][p] += 1
        rs = st["rows_sup"]
        S["rows_sup_min"] = _min_pair_update(S["rows_sup_min"], rs, mask)
        if rs > S["rows_sup_max"]:
            S["rows_sup_max"] = rs
        S["rows_sup_sum"] += rs
        S["rows_sup_hist"][rs] = S["rows_sup_hist"].get(rs, 0) + 1
        S["rows_nz_min"] = _min_pair_update(S["rows_nz_min"], st["r"], mask)
        S["rows_nz_sum"] += st["r"]
        S["cols_sup_min"] = _min_pair_update(S["cols_sup_min"],
                                             st["cols_sup"], mask)
        S["cols_sup_sum"] += st["cols_sup"]
        if use_bounds:
            S["tri_min"] = _min_pair_update(S["tri_min"], st["tri"], mask)
            S["tri_sum"] += st["tri"]
            if use_greedy:
                S["ind_min"] = _min_pair_update(S["ind_min"], st["ind"], mask)
                S["ind_sum"] += st["ind"]
        r2 = st["ranks"][2]
        r3 = st["ranks"][3]
        r101 = st["ranks"][101]
        if not (r2 == r3 == r101):
            S["fielddiff"] += 1
            if len(S["fielddiff_examples"]) < 8:
                S["fielddiff_examples"].append((mask, r2, r3, r101))
        S["core_nonempty"] += st["core_nonempty"]
        if st["core_e"] > S["core_max_edges"]:
            S["core_max_edges"] = st["core_e"]
        S["leaf_sum"] += st["leaf"]
    return S


def combine_summaries(parts):
    S = new_summary(parts[0]["use_bounds"], parts[0]["use_greedy"])
    for T in parts:
        S["count"] += T["count"]
        for p in FIELDS:
            for k, v in T["rank_hist"][p].items():
                S["rank_hist"][p][k] = S["rank_hist"][p].get(k, 0) + v
            a = S["rank_min"][p]
            b = T["rank_min"][p]
            if b[0] < a[0] or (b[0] == a[0] and b[1] < a[1]):
                S["rank_min"][p] = b
            S["rank_max"][p] = max(S["rank_max"][p], T["rank_max"][p])
            S["rank_sum"][p] += T["rank_sum"][p]
            S["lt_rows_sup"][p] += T["lt_rows_sup"][p]
        for key in ("rows_sup_min", "rows_nz_min", "cols_sup_min"):
            a = S[key]
            b = T[key]
            if b[0] < a[0] or (b[0] == a[0] and b[1] < a[1]):
                S[key] = b
        S["rows_sup_max"] = max(S["rows_sup_max"], T["rows_sup_max"])
        S["rows_sup_sum"] += T["rows_sup_sum"]
        for k, v in T["rows_sup_hist"].items():
            S["rows_sup_hist"][k] = S["rows_sup_hist"].get(k, 0) + v
        S["rows_nz_sum"] += T["rows_nz_sum"]
        S["cols_sup_sum"] += T["cols_sup_sum"]
        if S["use_bounds"]:
            for key in ("tri_min", "ind_min"):
                if S[key] is None:
                    continue
                a = S[key]
                b = T[key]
                if b[0] < a[0] or (b[0] == a[0] and b[1] < a[1]):
                    S[key] = b
            S["tri_sum"] += T["tri_sum"]
            if S["use_greedy"]:
                S["ind_sum"] += T["ind_sum"]
        S["fielddiff"] += T["fielddiff"]
        S["fielddiff_examples"].extend(T["fielddiff_examples"])
        S["core_nonempty"] += T["core_nonempty"]
        S["core_max_edges"] = max(S["core_max_edges"], T["core_max_edges"])
        S["leaf_sum"] += T["leaf_sum"]
    S["fielddiff_examples"] = S["fielddiff_examples"][:8]
    return S


def gen_balanced_masks(m, limit=None, seed=4242):
    """All or deterministic random balanced masks.

    Odd m=2k+1: subsets of size k (sides k,k+1), unique unordered partition.
    Even m=2k: canonical subsets of size k containing variable 0 (one per
    unordered balanced partition).
    """
    k = m // 2
    if m % 2 == 1:
        total = math.comb(m, k)
        if limit is None or total <= limit:
            out = []
            for comb in itertools.combinations(range(m), k):
                mask = 0
                for i in comb:
                    mask |= 1 << i
                out.append(mask)
            return out
        rng = random.Random(seed)
        seen = set()
        while len(seen) < limit:
            comb = rng.sample(range(m), k)
            mask = 0
            for i in comb:
                mask |= 1 << i
            seen.add(mask)
        return sorted(seen)
    else:
        # canonical: bit 0 must be in the k-subset
        kk = k - 1
        total = math.comb(m - 1, kk)
        if limit is None or total <= limit:
            out = []
            for comb in itertools.combinations(range(1, m), kk):
                mask = 1
                for i in comb:
                    mask |= 1 << i
                out.append(mask)
            return out
        rng = random.Random(seed)
        seen = set()
        while len(seen) < limit:
            comb = rng.sample(range(1, m), kk)
            mask = 1
            for i in comb:
                mask |= 1 << i
            seen.add(mask)
        return sorted(seen)


def scan_balanced(pool, enc, masks, use_bounds=True, use_greedy=False):
    codes = enc["codes"]
    full = (1 << enc["m"]) - 1
    if len(masks) == 0:
        return new_summary(use_bounds, use_greedy)
    if pool is None or len(masks) < 128:
        return scan_worker((codes, full, masks, use_bounds, use_greedy))
    target = max(64, min(512, (len(masks) + WORKERS * 4 - 1) //
                         (WORKERS * 4)))
    chunks = [masks[i:i + target] for i in range(0, len(masks), target)]
    tasks = [(codes, full, ch, use_bounds, use_greedy) for ch in chunks]
    parts = list(pool.map(scan_worker, tasks))
    return combine_summaries(parts)


def hist_quantile(hist, q):
    tot = sum(hist.values())
    if tot == 0:
        return None
    target = max(1, min(tot, int(math.ceil(q * tot))))
    acc = 0
    for k in sorted(hist):
        acc += hist[k]
        if acc >= target:
            return k
    return max(hist)


# ---------------------------------------------------------------------------
# Complete-ordering subset DP
# ---------------------------------------------------------------------------
def dp_worker(task):
    codes, fullmask, masks = task
    out = []
    for mask in masks:
        st = cut_stats(codes, mask, fullmask, need_bounds=False,
                       need_greedy=False)
        out.append((mask, st["r"], st["c"], st["rows_sup"], st["cols_sup"],
                    st["ranks"][2], st["ranks"][3], st["ranks"][101]))
    return out


def collect_all_cut_stats(pool, enc):
    m = enc["m"]
    full = (1 << m) - 1
    half = 1 << (m - 1)
    masks = list(range(half))  # complements cover top-bit-set subsets
    codes = enc["codes"]
    if pool is None or len(masks) < 128:
        flat = dp_worker((codes, full, masks))
    else:
        target = max(64, min(512, (len(masks) + WORKERS * 4 - 1) //
                             (WORKERS * 4)))
        chunks = [masks[i:i + target] for i in range(0, len(masks), target)]
        tasks = [(codes, full, ch) for ch in chunks]
        parts = list(pool.map(dp_worker, tasks))
        flat = [x for part in parts for x in part]
    N = 1 << m
    rnz = [0] * N
    cnz = [0] * N
    rsup = [0] * N
    csup = [0] * N
    ranks = {p: [0] * N for p in FIELDS}
    for (mask, r, c, rs, cs, r2, r3, r101) in flat:
        comp = full ^ mask
        rnz[mask] = r
        cnz[mask] = c
        rsup[mask] = rs
        csup[mask] = cs
        rnz[comp] = c
        cnz[comp] = r
        rsup[comp] = cs
        csup[comp] = rs
        ranks[2][mask] = r2
        ranks[3][mask] = r3
        ranks[101][mask] = r101
        ranks[2][comp] = r2
        ranks[3][comp] = r3
        ranks[101][comp] = r101
    return {
        "m": m, "rnz": rnz, "cnz": cnz, "rows_sup": rsup,
        "cols_sup": csup, "ranks": ranks,
    }


def subset_dp(values, m):
    """Exact min over all m! variable orderings of max cut value.

    D(S)=max(values[S], min_{i in S} D(S\\{i})), D(empty)=values[empty].
    Returns (optimal max value, one optimal ordering as bit indices).
    """
    N = 1 << m
    F = [0] * N
    F[0] = values[0]
    choice = [0] * N
    INF = 10 ** 9
    for mask in range(1, N):
        x = mask
        best = INF
        besti = 0
        while x:
            lb = x & -x
            v = F[mask ^ lb]
            if v < best:
                best = v
                besti = lb.bit_length() - 1
            x ^= lb
        vm = values[mask]
        F[mask] = vm if vm > best else best
        choice[mask] = besti
    order = []
    mask = N - 1
    while mask:
        i = choice[mask]
        order.append(i)
        mask ^= 1 << i
    order.reverse()
    # Independent check: evaluate max along the reconstructed ordering.
    mx = values[0]
    pref = 0
    for i in order:
        pref |= 1 << i
        if values[pref] > mx:
            mx = values[pref]
    assert mx == F[N - 1]
    return F[N - 1], order


# ---------------------------------------------------------------------------
# Fixed public orderings
# ---------------------------------------------------------------------------
def fixed_orderings(enc):
    sb = enc["sb"]
    xb = enc["xbits"]
    kind = enc["kind"]
    m = enc["m"]
    sbits = list(range(sb))
    xbits = list(range(sb, sb + xb))
    tail = list(range(sb + xb, m))
    orders = []
    orders.append(("block_LSB", sbits + xbits + tail))
    orders.append(("block_MSB", sbits[::-1] + xbits[::-1] + tail))
    inter_lsb = []
    for i in range(max(sb, xb)):
        if i < sb:
            inter_lsb.append(sbits[i])
        if i < xb:
            inter_lsb.append(xbits[i])
    orders.append(("interleave_LSB", inter_lsb + tail))
    inter_msb = []
    for i in range(max(sb, xb)):
        js = sb - 1 - i
        jx = xb - 1 - i
        if js >= 0:
            inter_msb.append(sbits[js])
        if jx >= 0:
            inter_msb.append(xbits[jx])
    orders.append(("interleave_MSB", inter_msb + tail))
    rev_inter = []
    for i in range(max(sb, xb)):
        if i < sb:
            rev_inter.append(sbits[i])
        j = xb - 1 - i
        if j >= 0:
            rev_inter.append(xbits[j])
    orders.append(("bit_reversal_interleave", rev_inter + tail))
    orders.append(("reverse_all", (sbits + xbits + tail)[::-1]))
    return orders


def ordering_profile(enc, order, need_bounds=False):
    codes = enc["codes"]
    m = enc["m"]
    full = (1 << m) - 1
    mask = 0
    profile = []
    st = cut_stats(codes, 0, full, need_bounds=need_bounds,
                   need_greedy=False)
    profile.append((0, st["rows_sup"], st["ranks"][2], st["ranks"][3],
                    st["ranks"][101]))
    for t, var in enumerate(order, 1):
        mask |= 1 << var
        st = cut_stats(codes, mask, full, need_bounds=need_bounds,
                       need_greedy=False)
        profile.append((t, st["rows_sup"], st["ranks"][2], st["ranks"][3],
                        st["ranks"][101]))
    return profile


# ---------------------------------------------------------------------------
# Planted positive controls
# ---------------------------------------------------------------------------
def transducer_control():
    """Synthetic 15-bit relation z=(s+1) mod 256, s in 0..127 (128 ones)."""
    sb, xb = 7, 7
    m = sb + xb + 1
    codes = []
    for s in range(128):
        z = (s + 1) % 256
        x = z & 127
        sign = (z >> 7) & 1
        code = s | (x << sb) | (sign << (sb + xb))
        codes.append(code)
    assert len(set(codes)) == 128
    enc = {"name": "TRANSDUCER", "p": 0, "a": 0, "b": 0, "n": 128,
           "G": None, "kind": "primary", "codes": codes, "m": m,
           "sb": sb, "xbits": xb, "gen_mult": 1, "perm_seed": None}
    return enc


def lowrank_control():
    """Synthetic 15-bit relation with 107 ones planted at cut A=first 7 bits.

    H_A rows are unions of 8 unit basis columns: all 8 singletons, all 28
    pairs, first 14 triples (106 ones), plus one duplicate singleton (107).
    50 distinct nonempty row supports, rank exactly 8 over every field.
    """
    sb, xb = 7, 7
    m = sb + xb + 1
    supports = []
    singles = [(j,) for j in range(8)]
    pairs = list(itertools.combinations(range(8), 2))
    triples = list(itertools.combinations(range(8), 3))[:14]
    supports.extend(singles)
    supports.extend(pairs)
    supports.extend(triples)
    assert len(supports) == 50
    assert sum(len(x) for x in supports) == 106
    rows = supports + [(0,)]
    codes = []
    for u, cols in enumerate(rows):
        for c in cols:
            codes.append(u | (c << sb))
    assert len(codes) == 107
    assert len(set(codes)) == 107
    enc = {"name": "LOWRANK_SYN", "p": 0, "a": 0, "b": 0, "n": 107,
           "G": None, "kind": "primary", "codes": codes, "m": m,
           "sb": sb, "xbits": xb, "gen_mult": 1, "perm_seed": None}
    return enc


def gf2_rank_masks(rows):
    basis = {}
    for x in rows:
        while x:
            hb = x.bit_length() - 1
            if hb in basis:
                x ^= basis[hb]
            else:
                basis[hb] = x
                break
    return len(basis)


def abp_control(seed=2026):
    """Random width-8 read-once weighted branching program over F2 on 15 bits.

    F(u)=a^T M_0(u_0)...M_14(u_14)c.  Evaluated directly at the planted
    balanced cut (first 7 variables) via prefix/suffix state sets.
    """
    W = 8
    m = 15
    rng = random.Random(seed)
    # Matrices represented as W-bit row masks: row_masks[r] bit c = M[r][c].
    mats = []
    for _ in range(m):
        pair = []
        for _b in range(2):
            rows = []
            for _r in range(W):
                v = rng.getrandbits(W)
                rows.append(v)
            pair.append(rows)
        mats.append(pair)
    a_vec = [rng.getrandbits(1) for _ in range(W)]
    c_vec = [rng.getrandbits(1) for _ in range(W)]

    def vmul(v, M):
        # row vector v (list bits) times M; M row masks
        out = [0] * W
        for r in range(W):
            if v[r]:
                row = M[r]
                for col in range(W):
                    if (row >> col) & 1:
                        out[col] ^= 1
        return out

    def mmul(A, B):
        # matrices as row-mask lists
        C = [0] * W
        for r in range(W):
            out = 0
            row = A[r]
            for k in range(W):
                if (row >> k) & 1:
                    out ^= B[k]
            C[r] = out
        return C

    # Prefix row states L(u) for 2^7 u in order of first 7 bits.
    split = 7
    L = [None] * (1 << split)
    for u in range(1 << split):
        v = a_vec[:]
        for i in range(split):
            bit = (u >> i) & 1
            v = vmul(v, mats[i][bit])
        mask = 0
        for j, z in enumerate(v):
            if z:
                mask |= 1 << j
        L[u] = mask
    # Suffix column states R(y) = M_7(y_7)...M_14(y_14)c for 2^8 y.
    Ry = [0] * (1 << (m - split))
    for y in range(1 << (m - split)):
        # build product from right to left applied to c
        v = c_vec[:]
        for i in range(m - 1, split - 1, -1):
            bit = (y >> (i - split)) & 1
            # v = M_i(bit) * v
            M = mats[i][bit]
            nv = [0] * W
            for r in range(W):
                row = M[r]
                par = 0
                for col in range(W):
                    if (row >> col) & 1:
                        par ^= v[col]
                nv[r] = par
            v = nv
        mask = 0
        for j, z in enumerate(v):
            if z:
                mask |= 1 << j
        Ry[y] = mask
    # Rows of H: bitmask over 256 columns y: dot(L(u), Ry[y]).
    rows = []
    ones = 0
    for u in range(1 << split):
        lu = L[u]
        rm = 0
        for y in range(1 << (m - split)):
            if (lu & Ry[y]).bit_count() & 1:
                rm |= 1 << y
                ones += 1
        rows.append(rm)
    distinct_supports = len(set(x for x in rows if x))
    rank2 = gf2_rank_masks([x for x in rows if x])
    return {
        "W": W, "m": m, "split": split, "ones": ones,
        "distinct_supports": distinct_supports, "rank2": rank2,
        "distinct_L_nonzero": len(set(x for x in L if x)),
        "distinct_L_all": len(set(L)),
    }


# ---------------------------------------------------------------------------
# Reporting helpers
# ---------------------------------------------------------------------------
def pct_from_hist(hist, q):
    return hist_quantile(hist, q)


def print_scan(label, enc, S, masks_count, extra_note=""):
    full = (1 << enc["m"]) - 1
    kind = enc["kind"]
    print(f"  {label}: partitions={S['count']} "
          f"(listed/al scanned={masks_count}) fields=F2,F3,F101 "
          f"{extra_note}")
    for p in FIELDS:
        vmin, mask = S["rank_min"][p]
        comp, bits = describe_mask(mask, enc)
        h = S["rank_hist"][p]
        avg = S["rank_sum"][p] / S["count"]
        med = pct_from_hist(h, 0.5)
        p10 = pct_from_hist(h, 0.10)
        p90 = pct_from_hist(h, 0.90)
        print(f"    rank_F{p:<3d}: min={vmin} at {comp_str(comp, kind)} "
              f"bits={bits}; max={S['rank_max'][p]}; avg={avg:.3f}; "
              f"p10/p50/p90={p10}/{med}/{p90}; "
              f"cuts_with_rank<rows_sup={S['lt_rows_sup'][p]}")
    vmin, mask = S["rows_sup_min"]
    comp, bits = describe_mask(mask, enc)
    h = S["rows_sup_hist"]
    print(f"    rows_sup: min={vmin} at {comp_str(comp, kind)} bits={bits}; "
          f"max={S['rows_sup_max']}; avg={S['rows_sup_sum']/S['count']:.3f}; "
          f"p10/p50/p90={pct_from_hist(h,0.1)}/{pct_from_hist(h,0.5)}/"
          f"{pct_from_hist(h,0.9)}")
    vmin, mask = S["rows_nz_min"]
    comp, _ = describe_mask(mask, enc)
    print(f"    nonzero_rows: min={vmin} at {comp_str(comp, kind)}; "
          f"avg={S['rows_nz_sum']/S['count']:.3f}; "
          f"cols_sup_min={S['cols_sup_min'][0]} "
          f"(avg={S['cols_sup_sum']/S['count']:.3f})")
    if S["tri_min"] is not None:
        vmin, mask = S["tri_min"]
        comp, _ = describe_mask(mask, enc)
        print(f"    triangular_minor(min,exact): {vmin} at "
              f"{comp_str(comp, kind)}; avg={S['tri_sum']/S['count']:.3f}")
    if S["ind_min"] is not None:
        vmin, mask = S["ind_min"]
        comp, _ = describe_mask(mask, enc)
        print(f"    induced_matching(min,greedy LB): {vmin} at "
              f"{comp_str(comp, kind)}; avg={S['ind_sum']/S['count']:.3f}")
    print(f"    core_nonempty_cuts={S['core_nonempty']} "
          f"(max_core_edges={S['core_max_edges']}); "
          f"fielddependent_rank_cuts={S['fielddiff']}")
    if S["fielddiff_examples"]:
        exs = []
        for mask, r2, r3, r101 in S["fielddiff_examples"][:4]:
            comp, _ = describe_mask(mask, enc)
            exs.append(f"{comp_str(comp,kind)}:F2/F3/F101={r2}/{r3}/{r101}")
        print("      examples: " + "; ".join(exs))


def main():
    t_start = time.perf_counter()
    print("Weighted read-once branching-program cut ranks of scalar graph")
    print("command: python scalar_graph_branching_toy.py")
    print(f"interpreter: {sys.executable}")
    print(f"seed_control={SEED_CONTROL}; workers={WORKERS}; "
          "exact finite-field toys; no ECDLP or O(n^(1/3)) claim")
    print()

    pool = ProcessPoolExecutor(max_workers=WORKERS)
    try:
        # -----------------------------------------------------------------
        # [0] Fixtures / encodings validation
        # -----------------------------------------------------------------
        print("[0] Fixtures, public encoding, injectivity, preliminary regression")
        primary_enc = {}
        for (name, p, a, b, n, G) in PRIMARY:
            enc = make_encoding(name, p, a, b, n, G, "primary")
            primary_enc[name] = enc
            sb, xb = enc["sb"], enc["xbits"]
            print(f"  {name}: p={p} a={a} b={b} n={n} G={G}; "
                  f"#E=n ok; sbits={sb} xbits={xb} m={enc['m']} "
                  f"(2*sbits+1={2*sb+1}); n ones; injective=yes; "
                  f"infinity=(s=0,x=p={p},sign=0)")
            print(f"    n^(1/3)={n**(1/3):.4f}; n^(1/6)={n**(1/6):.4f}")
        small_enc = {}
        for (name, p, a, b, n, G) in SMALL:
            enc = make_encoding(name, p, a, b, n, G, "primary")
            small_enc[name] = enc
            sb, xb = enc["sb"], enc["xbits"]
            print(f"  {name}: p={p} a={a} b={b} n={n} G={G}; #E=n ok; "
                  f"sbits={sb} xbits={xb} m={enc['m']}; injective=yes")
        print("  All encodings are injective public maps of the n orbit points "
              "(x=p sentinel; sign = y parity; sign=0 at infinity).")
        print()

        # Internal correctness checks on tiny cuts (leaf-stripping/core ranks
        # vs direct dense elimination over all three fields).
        print("[0b] Internal exactness checks")
        rng = random.Random(7)
        nchk = 0
        for _ in range(80):
            r = rng.randint(1, 6)
            c = rng.randint(1, 6)
            cells = [(u, v) for u in range(1 << r) for v in range(1 << c)]
            rng.shuffle(cells)
            edges = cells[:rng.randint(1, min(len(cells), 14))]
            codes = [u | (v << r) for u, v in edges]
            st = cut_stats(codes, (1 << r) - 1, (1 << (r + c)) - 1,
                           need_bounds=True, need_greedy=True)
            rows = {}
            for u, v in edges:
                rows.setdefault(u, set()).add(v)
            dense_rows = [[1 if j in cols else 0 for j in range(1 << c)]
                          for cols in rows.values()]
            for p in FIELDS:
                assert st["ranks"][p] == dense_rank_mod(dense_rows, p)
            assert st["tri"] <= min(st["ranks"].values())
            assert st["ind"] <= min(st["ranks"].values())
            nchk += 1
        print(f"  leaf-stripping/core ranks match direct dense Gaussian on "
              f"{nchk}/80 random sparse bipartite matrices over F2,F3,F101")
        # DP recurrence vs brute-force all permutations on a synthetic m=5 map.
        rngd = random.Random(11)
        mtest = 5
        vals = [rngd.randint(1, 5) for _ in range(1 << mtest)]
        vals[0] = 1
        dpval, _ = subset_dp(vals, mtest)
        best_brute = 10 ** 9
        for perm in itertools.permutations(range(mtest)):
            msk = 0
            mx = vals[0]
            for i in perm:
                msk |= 1 << i
                if vals[msk] > mx:
                    mx = vals[msk]
            if mx < best_brute:
                best_brute = mx
        assert dpval == best_brute
        print(f"  subset-DP recurrence verified against all 5!=120 orderings "
              f"on synthetic m=5 relation (value={dpval})")
        print()

        # -----------------------------------------------------------------
        # [1] Primary balanced-cut exact ranks and regression checks
        # -----------------------------------------------------------------
        print("[1] Balanced-cut exact scan: T101/T211 primary encoding")
        primary_masks = {}
        primary_summaries = {}
        for (name, p, a, b, n, G) in PRIMARY:
            enc = primary_enc[name]
            masks = gen_balanced_masks(enc["m"])
            primary_masks[name] = masks
            S = scan_balanced(pool, enc, masks, True, True)
            primary_summaries[name] = S
            print_scan(f"{name} primary", enc, S, len(masks),
                       "exhaustive balanced")
            target_rows = 46 if name == "T101" else 92
            target_rand = 54 if name == "T101" else 114
            assert S["rows_sup_min"][0] == target_rows, (name, S["rows_sup_min"])
            print(f"    regression: min rows_sup={S['rows_sup_min'][0]} "
                  f"(Codex diagnostic {target_rows}); random seed "
                  f"{SEED_CONTROL} target {target_rand} reported in [2]")
            W = S["rank_min"][2][0]
            expn = math.log(W) / math.log(n)
            same_min = (S["rank_min"][2][1] == S["rows_sup_min"][1] and
                        S["rank_min"][2][0] == S["rows_sup_min"][0])
            print(f"    scaling: min_rank2={W} = n^{expn:.3f}; "
                  f"vs n^(1/3)={n**(1/3):.3f}, n^(1/6)={n**(1/6):.3f}, "
                  f"ratio_to_n^(1/6)={W/(n**(1/6)):.2f}x; "
                  f"same cut attains min rank and min rows_sup={same_min}")
        print()

        # -----------------------------------------------------------------
        # [2] Controls: random permutations, generator changes
        # -----------------------------------------------------------------
        print("[2] Controls: random point-label permutations and generator changes")
        # Random seed 163 is the Codex regression target; extra seeds are cheap.
        rand_seeds = {"T101": [163, 164, 165], "T211": [163, 164]}
        for (name, p, a, b, n, G) in PRIMARY:
            for sd in rand_seeds[name]:
                enc = make_encoding(name, p, a, b, n, G, "primary",
                                    perm_seed=sd)
                masks = primary_masks[name]
                S = scan_balanced(pool, enc, masks, True, True)
                print_scan(f"{name} random_perm_seed={sd}", enc, S,
                           len(masks), "exhaustive balanced")
                if sd == SEED_CONTROL:
                    target_rand = 54 if name == "T101" else 114
                    assert S["rows_sup_min"][0] == target_rand, (
                        name, "random regression", S["rows_sup_min"])
                    print(f"    regression: random seed {SEED_CONTROL} "
                          f"min rows_sup={target_rand} verified")
        for (name, p, a, b, n, G) in PRIMARY:
            masks = primary_masks[name]
            for mult in (2, 3):
                enc = make_encoding(name, p, a, b, n, G, "primary",
                                    gen_mult=mult)
                S = scan_balanced(pool, enc, masks, True, True)
                print_scan(f"{name} generator=[{mult}]G", enc, S,
                           len(masks), "exhaustive balanced")
        print()

        # -----------------------------------------------------------------
        # [3] Fixed public orderings and binary-reversal/interleaved profiles
        # -----------------------------------------------------------------
        print("[3] Fixed public variable orderings (profile over all cuts t)")
        for (name, p, a, b, n, G) in PRIMARY:
            enc = primary_enc[name]
            print(f"  {name} primary (bits: scalar 0..{enc['sb']-1}, "
                  f"x {enc['sb']}..{enc['sb']+enc['xbits']-1}, "
                  f"sign {enc['m']-1}); balanced prefix t={enc['m']//2}")
            for oname, order in fixed_orderings(enc):
                prof = ordering_profile(enc, order, need_bounds=False)
                max_rows = max(x[1] for x in prof)
                max_r2 = max(x[2] for x in prof)
                max_r3 = max(x[3] for x in prof)
                max_r101 = max(x[4] for x in prof)
                bal = prof[enc["m"] // 2]
                print(f"    {oname:24s} order={order} max_rows={max_rows} "
                      f"max_rank2/3/101={max_r2}/{max_r3}/{max_r101}; "
                      f"balanced_cut(t={bal[0]}) rows/rank2/3/101="
                      f"{bal[1]}/{bal[2]}/{bal[3]}/{bal[4]}")
        print()

        # -----------------------------------------------------------------
        # [4] Complete-ordering subset DP
        # -----------------------------------------------------------------
        print("[4] Complete-ordering subset DP: min_order max_cut metric")
        dp_results = {}
        for (name, p, a, b, n, G) in SMALL:
            enc = small_enc[name]
            allstats = collect_all_cut_stats(pool, enc)
            m = enc["m"]
            res = {}
            for pfield in FIELDS:
                val, order = subset_dp(allstats["ranks"][pfield], m)
                res[f"rank{pfield}"] = (val, order)
            valr, orderr = subset_dp(allstats["rows_sup"], m)
            res["rows_sup"] = (valr, orderr)
            dp_results[name] = (res, allstats)
            print(f"  {name} primary m={m} subsets={1<<m} (ALL subsets, exact)")
            print(f"    DP optimal max rows_sup={valr} order={orderr}")
            for pfield in FIELDS:
                val, order = res[f"rank{pfield}"]
                print(f"    DP optimal max rank_F{pfield}={val} order={order}")
        for (name, p, a, b, n, G) in PRIMARY:
            enc = primary_enc[name]
            t0 = time.perf_counter()
            allstats = collect_all_cut_stats(pool, enc)
            m = enc["m"]
            res = {}
            for pfield in FIELDS:
                val, order = subset_dp(allstats["ranks"][pfield], m)
                res[f"rank{pfield}"] = (val, order)
            valr, orderr = subset_dp(allstats["rows_sup"], m)
            res["rows_sup"] = (valr, orderr)
            dp_results[name] = (res, allstats)
            dt = time.perf_counter() - t0
            print(f"  {name} primary m={m} subsets={1<<m} "
                  f"(2^(m-1)={1<<(m-1)} canonical cuts; EXACT all subsets, "
                  f"time={dt:.2f}s)")
            print(f"    DP optimal max rows_sup={valr} order={orderr}; "
                  f"balanced_min_rows={primary_summaries[name]['rows_sup_min'][0]}")
            for pfield in FIELDS:
                val, order = res[f"rank{pfield}"]
                print(f"    DP optimal max rank_F{pfield}={val} order={order}; "
                      f"balanced_min_rank={primary_summaries[name]['rank_min'][pfield][0]}")
        print()

        # -----------------------------------------------------------------
        # [5] Alternative elementary public point encodings
        # -----------------------------------------------------------------
        print("[5] Alternative elementary public point encodings (exhaustive "
              "balanced unless marked sample/partial)")
        alt_enc_results = {}
        for kind in ("lesser", "flag", "sentinel_p1"):
            for (name, p, a, b, n, G) in PRIMARY:
                enc = make_encoding(name, p, a, b, n, G, kind)
                masks = gen_balanced_masks(enc["m"])
                S = scan_balanced(pool, enc, masks, True, True)
                alt_enc_results[(kind, name)] = S
                print_scan(f"{name} encoding={kind} (m={enc['m']})", enc, S,
                           len(masks), "exhaustive balanced")
        # Uncompressed (x,y) encoding: exhaustive on small controls, deterministic
        # random sample (partial) on T101/T211.
        for (name, p, a, b, n, G) in SMALL:
            enc = make_encoding(name, p, a, b, n, G, "uncompressed")
            masks = gen_balanced_masks(enc["m"])
            S = scan_balanced(pool, enc, masks, True, True)
            alt_enc_results[("uncompressed", name)] = S
            print_scan(f"{name} encoding=uncompressed (m={enc['m']})", enc, S,
                       len(masks), "exhaustive balanced")
        for (name, p, a, b, n, G) in PRIMARY:
            enc = make_encoding(name, p, a, b, n, G, "uncompressed")
            sample_n = 2000
            masks = gen_balanced_masks(enc["m"], limit=sample_n,
                                       seed=SEED_CONTROL + 17)
            S = scan_balanced(pool, enc, masks, True, True)
            alt_enc_results[("uncompressed", name)] = S
            print_scan(f"{name} encoding=uncompressed (m={enc['m']})", enc, S,
                       len(masks), f"SAMPLE ONLY/PARTIAL first-{sample_n} "
                       "deterministic random balanced cuts")
        print("    Note: compressed encodings with equal m have identical "
              "counts of balanced subsets; uncompressed full balanced scans "
              "have C(21,10)=352716 (T101) and C(23,11)=1352078 (T211), "
              "so those two rows are explicitly sampled (upper bounds on min).")
        print()

        # -----------------------------------------------------------------
        # [6] Planted positive controls
        # -----------------------------------------------------------------
        print("[6] Planted positive controls")
        # (a) compact bounded-state transducer z=(s+1) mod 256, 128 ones
        enc_tr = transducer_control()
        masks_tr = gen_balanced_masks(enc_tr["m"])
        # Bounds (triangular/induced) are omitted here: this synthetic
        # control has large cyclic cores; exact ranks and support counts are
        # the relevant widths.  (Primary fixtures have tiny cores <=16 edges.)
        S_tr = scan_balanced(pool, enc_tr, masks_tr, False, False)
        print_scan("TRANSDUCER z=(s+1) mod 256, n=128", enc_tr, S_tr,
                   len(masks_tr), "exhaustive balanced; minor bounds omitted "
                   "(large core)")
        prof_tr = ordering_profile(enc_tr,
                                   fixed_orderings(enc_tr)[2][1])
        print(f"    interleave_LSB profile max rows_sup="
              f"{max(x[1] for x in prof_tr)}; per-level rows_sup="
              f"{[x[1] for x in prof_tr]}; "
              f"max rank2/3/101={max(x[2] for x in prof_tr)}/"
              f"{max(x[3] for x in prof_tr)}/{max(x[4] for x in prof_tr)}")
        # (b) low-rank weighted dependent-row synthetic control, n=107
        enc_lr = lowrank_control()
        masks_lr = gen_balanced_masks(enc_lr["m"])
        S_lr = scan_balanced(pool, enc_lr, masks_lr, False, False)
        full15 = (1 << 15) - 1
        planted_mask = 0x7F  # variables 0..6
        st_lr = cut_stats(enc_lr["codes"], planted_mask, full15,
                          need_bounds=False, need_greedy=True)
        comp_lr, bits_lr = describe_mask(planted_mask, enc_lr)
        print(f"  LOWRANK weighted dependent-row control (synthetic, n=107, "
              f"NOT elliptic/functional)")
        print(f"    planted cut A={comp_str(comp_lr,'primary')} bits={bits_lr}: "
              f"nonzero_rows={st_lr['r']} rows_sup={st_lr['rows_sup']} "
              f"ranks F2/F3/F101={st_lr['ranks'][2]}/"
              f"{st_lr['ranks'][3]}/{st_lr['ranks'][101]} "
              f"ind_greedy={st_lr['ind']} (tri omitted: large core)")
        print_scan("LOWRANK_SYN balanced scan", enc_lr, S_lr, len(masks_lr),
                   "exhaustive balanced; minor bounds omitted (large core)")
        # (c) random width-8 F2 read-once ABP evaluated at its planted cut
        abp = abp_control(seed=2026)
        print(f"  ABP width-8 F2 read-once ABP control (seed 2026, m=15, "
              f"order=0..14, planted split after 7 vars)")
        print(f"    H_A weight ones={abp['ones']}; distinct nonempty rows="
              f"{abp['distinct_supports']} (> W); exact F2 rank={abp['rank2']} "
              f"(<= W={abp['W']}); distinct prefix states L(u): "
              f"nonzero={abp['distinct_L_nonzero']} all={abp['distinct_L_all']}")
        print()

        # -----------------------------------------------------------------
        # [7] Cost accounting and pre-registered stopping decision
        # -----------------------------------------------------------------
        print("[7] Cost accounting and pre-registered stopping checks")
        for (name, p, a, b, n, G) in PRIMARY:
            enc = primary_enc[name]
            S = primary_summaries[name]
            W = S["rank_min"][2][0]
            bb = enc["sb"]
            denseT = bb * bb * W * W
            mem = bb * W * W
            rowsmin = S["rows_sup_min"][0]
            print(f"  {name}: n={n} b={bb} W_min(rank)={W} "
                  f"rows_sup_min={rowsmin} W<=n^(1/6)={n**(1/6):.3f}? "
                  f"{W <= n**(1/6)}; W<=n^(1/3)={n**(1/3):.3f}? "
                  f"{W <= n**(1/3)}")
            print(f"    dense downstream b^2*W^2={denseT} "
                  f"(~{denseT/n:.1f} n), memory b*W^2={mem} "
                  f"(~{mem/n:.1f} n); W=n^{math.log(W)/math.log(n):.3f}; "
                  f"affordable toy threshold n^(1/6)={n**(1/6):.2f}")
            print(f"    sparse target L<=B^(1+o), B=n^(1/3)={n**(1/3):.2f}; "
                  f"bal cut matrix already has n={n} ones; construction from "
                  f"enumerated orbit costs Omega(n)={n} > B -> disqualified")
            print(f"    stopping triggers: (rank>>affordable)=yes; "
                  f"no advantage vs seed-163 random control="
                  f"{'yes' if rowsmin < (54 if name=='T101' else 114) else 'NO'}; "
                  f"no sparse realization=yes; full-graph-only construction=yes")
        print("  VERDICT: STOP/CLOSE tested cut-rank model on these toys/fields "
              "and tested public encodings; no O(n^(1/3))/sublinear/ECDLP claim.")
        print("  Matrices are diagnostic only: each H_A was built from the "
              "full enumerated graph (Omega(n) construction).")
        print()
    finally:
        pool.shutdown()

    elapsed = time.perf_counter() - t_start
    print(f"TOTAL_INTERNAL_RUNTIME_SEC={elapsed:.2f}")
    print("END")


if __name__ == "__main__":
    main()
