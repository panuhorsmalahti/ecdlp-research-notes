#!/usr/bin/env python3
"""
C12-06: Exact small toys for sparsifying an overcomplete fixed-color zero-sum
relation pool before solving.

Deterministic, standard-library only.  This is a structural/exact finite toy and
conditional cost analysis, NOT an ECDLP algorithm and NOT a claim of O(n^1/3)
or practical ECDLP.  The script checks:
  1. Formal row-space ranks, color gauges, planted value functional z*, target
     support/span criterion and peeling/2-core/fill predictions.
  2. Complete zero-sum pools with c=7 colors and b=3,4,5 points per color across
     oversampling factors, plus smaller color counts and finite-field row counts.
  3. Matched random hypergraphs (gauge-only, planted-z*, iid-resampled actual),
     reused labels, no-anchor / planted-target / duplicate-row controls.
  4. Cost accounting: discovery, peeling/fill, field operations, descent.
"""

import itertools
import math
import random
import sys
import time
from collections import defaultdict, deque

# ---------------------------------------------------------------------------
# Basic prime / field utilities
# ---------------------------------------------------------------------------

def is_prime(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


def next_prime_ge(n):
    x = max(2, int(n))
    if x <= 2:
        return 2
    if x % 2 == 0:
        x += 1
    while not is_prime(x):
        x += 2
    return x


def ceil_nth_root(n, k):
    if n <= 1:
        return 1
    x = int(round(n ** (1.0 / k)))
    if x < 1:
        x = 1
    while x ** k < n:
        x += 1
    while x > 1 and (x - 1) ** k >= n:
        x -= 1
    return x


def inv_mod(a, mod):
    return pow(a % mod, mod - 2, mod)


# ---------------------------------------------------------------------------
# Dense exact linear algebra with optional operation / fill counters
# ---------------------------------------------------------------------------

def dense_from_rows(rows, ncols):
    out = []
    for row in rows:
        v = [0] * ncols
        for col in row:
            v[col] = 1
        out.append(v)
    return out


def rref_mod(rows, ncols, mod, count=False):
    """Gauss-Jordan RREF over F_mod. rows are dense lists of length ncols."""
    A = [list(r) for r in rows]
    n = len(A)
    piv = []
    ops = [0, 0, 0]  # mul, add/sub, inv
    fill = 0
    r = 0
    for col in range(ncols):
        p = None
        for i in range(r, n):
            if A[i][col] % mod:
                p = i
                break
        if p is None:
            continue
        if p != r:
            A[r], A[p] = A[p], A[r]
        pr = A[r]
        pv = pr[col] % mod
        if pv != 1:
            iv = inv_mod(pv, mod)
            if count:
                ops[2] += 1
            for j in range(ncols):
                if pr[j]:
                    pr[j] = pr[j] * iv % mod
                    if count:
                        ops[0] += 1
        for i in range(n):
            if i == r:
                continue
            f = A[i][col] % mod
            if f:
                Ai = A[i]
                if count:
                    ops[0] += 1
                    ops[1] += 1
                for j in range(ncols):
                    pj = pr[j]
                    if pj:
                        old = Ai[j]
                        nv = (old - f * pj) % mod
                        if count and old == 0 and nv != 0:
                            fill += 1
                        Ai[j] = nv
        piv.append(col)
        r += 1
        if r == n:
            break
    return A[:r], piv, ops, fill


def rank_mod(rows, ncols, mod):
    """Exact row rank; rows are iterables of column indices (incidence 1s)."""
    A = dense_from_rows(rows, ncols)
    n = len(A)
    r = 0
    for col in range(ncols):
        p = None
        for i in range(r, n):
            if A[i][col] % mod:
                p = i
                break
        if p is None:
            continue
        A[r], A[p] = A[p], A[r]
        pr = A[r]
        pv = pr[col] % mod
        if pv != 1:
            iv = inv_mod(pv, mod)
            for j in range(col, ncols):
                if pr[j]:
                    pr[j] = pr[j] * iv % mod
        for i in range(r + 1, n):
            f = A[i][col] % mod
            if f:
                Ai = A[i]
                for j in range(col, ncols):
                    if pr[j]:
                        Ai[j] = (Ai[j] - f * pr[j]) % mod
        r += 1
        if r == n:
            break
    return r


def rank_dense_rows(dense_rows, ncols, mod):
    """Rank from dense rows."""
    A = [list(r) for r in dense_rows]
    n = len(A)
    r = 0
    for col in range(ncols):
        p = None
        for i in range(r, n):
            if A[i][col] % mod:
                p = i
                break
        if p is None:
            continue
        A[r], A[p] = A[p], A[r]
        pr = A[r]
        pv = pr[col] % mod
        if pv != 1:
            iv = inv_mod(pv, mod)
            for j in range(col, ncols):
                if pr[j]:
                    pr[j] = pr[j] * iv % mod
        for i in range(r + 1, n):
            f = A[i][col] % mod
            if f:
                Ai = A[i]
                for j in range(col, ncols):
                    if pr[j]:
                        Ai[j] = (Ai[j] - f * pr[j]) % mod
        r += 1
        if r == n:
            break
    return r


def nullspace_from_rref(B, ncols, mod):
    """B must be an RREF basis (dense rows) over ncols columns."""
    piv = []
    for row in B:
        for j, v in enumerate(row):
            if v % mod:
                piv.append(j)
                break
    pivset = set(piv)
    free = [j for j in range(ncols) if j not in pivset]
    basis = []
    for f in free:
        x = [0] * ncols
        x[f] = 1
        for ri, p in enumerate(piv):
            row = B[ri]
            s = 0
            for j in free:
                if row[j]:
                    s = (s + row[j] * x[j]) % mod
            x[p] = (-s) % mod
        basis.append(x)
    return basis, piv, free


def solve_affine(coeff_rows, rhs, nvars, mod):
    """Solve coeff_rows z = rhs over F_mod. Return (status, particular, null_basis)."""
    A = [list(r) + [rhs[i] % mod] for i, r in enumerate(coeff_rows)]
    n = len(A)
    piv = []
    r = 0
    for col in range(nvars):
        p = None
        for i in range(r, n):
            if A[i][col] % mod:
                p = i
                break
        if p is None:
            continue
        A[r], A[p] = A[p], A[r]
        pr = A[r]
        pv = pr[col] % mod
        if pv != 1:
            iv = inv_mod(pv, mod)
            for j in range(col, nvars + 1):
                if pr[j]:
                    pr[j] = pr[j] * iv % mod
        for i in range(n):
            if i == r:
                continue
            f = A[i][col] % mod
            if f:
                Ai = A[i]
                for j in range(col, nvars + 1):
                    if pr[j]:
                        Ai[j] = (Ai[j] - f * pr[j]) % mod
        piv.append(col)
        r += 1
        if r == n:
            break
    for i in range(r, n):
        if all(A[i][j] % mod == 0 for j in range(nvars)) and A[i][nvars] % mod != 0:
            return False, None, None
    particular = [0] * nvars
    for ri, p in enumerate(piv):
        particular[p] = A[ri][nvars] % mod
    coeff_rref = [A[ri][:nvars] for ri in range(len(piv))]
    null_basis, _, _ = nullspace_from_rref(coeff_rref, nvars, mod)
    return True, particular, null_basis


# ---------------------------------------------------------------------------
# Pool construction and complete zero-sum enumeration
# ---------------------------------------------------------------------------

def anchor_logs(c, r):
    """Known logs k_1..k_c at entry 0 of each color, summing to 1 mod r."""
    ks = [j for j in range(1, c)]
    last = (1 - sum(ks)) % r
    return ks + [last]


def make_anchor_vec(c, b, V):
    a = [0] * V
    for j in range(c):
        a[j * b] = 1
    return a


def gen_pool(rng, c, b, r, mode="fresh"):
    """Random distinct point logs; entry 0 per color is a public known-log anchor.
    Values are logs in Z_r (cyclic group of prime order r)."""
    ks = anchor_logs(c, r)
    assert len(set(ks)) == c and all(0 <= x < r for x in ks)
    used = set(ks)
    colors = [[ks[j]] for j in range(c)]
    for j in range(c):
        while len(colors[j]) < b:
            v = rng.randrange(1, r)
            if v in used:
                continue
            used.add(v)
            colors[j].append(v)
    if mode == "dup_in_color":
        # duplicate one value inside color 0 (drop the old last value)
        colors[0][-1] = colors[0][1]
    elif mode == "dup_across_color":
        # reuse non-anchor values of color 0 in color 1
        for i in range(1, b):
            colors[1][i] = colors[0][i]
    elif mode != "fresh":
        raise ValueError(mode)
    z = [v for col in colors for v in col]
    return colors, z


def enum_zero_rows(colors, c, b, r):
    """Enumerate ALL b^c tuples (one per color) summing to 0 mod r."""
    rows = []
    cur = [0] * c

    def rec(j, s):
        if j == c:
            if s % r == 0:
                rows.append(tuple(cur))
            return
        col = colors[j]
        off = j * b
        for i in range(b):
            cur[j] = off + i
            rec(j + 1, s + col[i])

    rec(0, 0)
    return rows


def enumerate_tuple_sums(colors, c, b, r):
    """All target-tuple sums x = sum z_{j,i_j}; return dict x -> count."""
    dist = {0: 1}
    for j in range(c):
        nxt = defaultdict(int)
        for x, cnt in dist.items():
            for v in colors[j]:
                nxt[(x + v) % r] += cnt
        dist = nxt
    return dist


# ---------------------------------------------------------------------------
# Target support / span criterion
# ---------------------------------------------------------------------------

def target_span_stats(rows, anchor, V, colors, c, b, mod,
                      prescribed_x=None, count_ops=False):
    """Exact target span statistics for all b^c target c-tuples.

    W = rowspace(M) + span(anchor).  A target tuple t (0/1, one per color) is
    supported iff t in W.  If z is the true log vector, rows.z=0 and
    anchor.z=1, then t = yM + beta*anchor gives beta = t.z = x.
    Returns exact counts, fractions, target-coefficient stats and (optionally)
    the RREF/ops of the basis of W.
    """
    Hdim = V - c + 1
    Wrows = dense_from_rows(rows, V)
    if anchor is not None:
        Wrows = Wrows + [[x % mod for x in anchor]]
    Bw, piv, ops, fill = rref_mod(Wrows, V, mod, count=count_ops)
    dimW = len(piv)
    total = b ** c

    if dimW == Hdim:
        # W = H (all c-tuples lie in H by construction): every tuple supported.
        dist = enumerate_tuple_sums(colors, c, b, mod)
        zero_cnt = dist.get(0, 0)
        nonzero_cnt = total - zero_cnt
        q_total = dist.get(prescribed_x, 0) if prescribed_x is not None else None
        q_supp = q_total if (prescribed_x is not None and prescribed_x % mod != 0) else 0
        x_nonzero = sum(1 for x in dist if x % mod != 0)
        return dict(dimW=dimW, Hdim=Hdim, rankW=[], ops=ops, fill=fill,
                    supp_nonzero=nonzero_cnt, nonzero_total=nonzero_cnt,
                    zero_total=zero_cnt, frac=1.0 if nonzero_cnt else 0.0,
                    frac_all=1.0, frac_x=1.0,
                    support_x_count=x_nonzero, all_nonzero_x_count=x_nonzero,
                    q_total=q_total, q_supported=q_supp,
                    supp_zero=zero_cnt, q_exact=True, P=None)

    # General: parity check / nullspace of W, DP over (syndrome, x).
    P, _, _ = nullspace_from_rref(Bw, V, mod)
    q = len(P)
    col_syn = []
    for v in range(V):
        col_syn.append(tuple(P[k][v] % mod for k in range(q)))
    zero_syn = tuple([0] * q)
    states = {(zero_syn, 0): 1}
    for j in range(c):
        nxt = defaultdict(int)
        off = j * b
        colj = colors[j]
        for (sy, xv), cnt in states.items():
            for i in range(b):
                v = off + i
                sv = col_syn[v]
                nsy = tuple((sy[k] + sv[k]) % mod for k in range(q))
                nx = (xv + colj[i]) % mod
                nxt[(nsy, nx)] += cnt
        states = nxt
    supp_nonzero = 0
    supp_zero = 0
    supp_by_x = defaultdict(int)
    all_x = set()
    supp_x = set()
    for (sy, xv), cnt in states.items():
        all_x.add(xv)
        if sy == zero_syn:
            if xv % mod == 0:
                supp_zero += cnt
            else:
                supp_nonzero += cnt
                supp_x.add(xv)
                supp_by_x[xv] += cnt
    nonzero_total = total - supp_zero
    frac = (supp_nonzero / nonzero_total) if nonzero_total else 0.0
    all_nonzero = all_x - {0}
    frac_x = (len(supp_x) / len(all_nonzero)) if all_nonzero else 0.0
    q_total = q_supp = None
    if prescribed_x is not None:
        rx = prescribed_x % mod
        q_total = sum(cnt for (sy, xv), cnt in states.items() if xv == rx)
        q_supp = supp_by_x.get(rx, 0) if rx != 0 else supp_zero
    return dict(dimW=dimW, Hdim=Hdim, ops=ops, fill=fill,
                supp_nonzero=supp_nonzero, nonzero_total=nonzero_total,
                zero_total=supp_zero, frac=frac,
                frac_all=(supp_nonzero + supp_zero) / total,
                frac_x=frac_x, support_x_count=len(supp_x),
                all_nonzero_x_count=len(all_nonzero),
                q_total=q_total, q_supported=q_supp,
                supp_zero=supp_zero, q_exact=True, P=None)


def generic_span_counts(rows, anchor, V, c, b, mod):
    """Count c-tuples (0/1 one per color) in W=rowspace+anchor, no x tracking."""
    Hdim = V - c + 1
    Wrows = dense_from_rows(rows, V)
    if anchor is not None:
        Wrows = Wrows + [[x % mod for x in anchor]]
    Bw, piv, ops, fill = rref_mod(Wrows, V, mod)
    dimW = len(piv)
    total = b ** c
    if dimW == Hdim:
        return dict(dimW=dimW, Hdim=Hdim, in_span=total, total=total,
                    frac=1.0, ops=ops, fill=fill)
    P, _, _ = nullspace_from_rref(Bw, V, mod)
    q = len(P)
    col_syn = [tuple(P[k][v] % mod for k in range(q)) for v in range(V)]
    zero = tuple([0] * q)
    states = {zero: 1}
    for j in range(c):
        nxt = defaultdict(int)
        off = j * b
        for s, cnt in states.items():
            for i in range(b):
                sv = col_syn[off + i]
                ns = tuple((s[k] + sv[k]) % mod for k in range(q))
                nxt[ns] += cnt
        states = nxt
    in_span = states.get(zero, 0)
    return dict(dimW=dimW, Hdim=Hdim, in_span=in_span, total=total,
                frac=in_span / total, ops=ops, fill=fill)


# ---------------------------------------------------------------------------
# Tagged basis: solve target membership and recover beta (target coefficient)
# ---------------------------------------------------------------------------

def make_tagged_solver(rows, anchor, V, mod, count=False):
    aug = []
    for row in rows:
        v = [0] * (V + 1)
        for col in row:
            v[col] = 1 % mod
        aug.append(v)
    va = [x % mod for x in anchor] + [1]
    aug.append(va)
    B, piv, ops, fill = rref_mod(aug, V + 1, mod, count=count)
    anchor_dependent = any(p == V for p in piv)
    return dict(B=B, piv=piv, ops=ops, fill=fill,
                anchor_dependent=anchor_dependent)


def query_tagged_solver(sol, t, V, mod):
    """Return (supported, beta, field_ops). t dense length V."""
    B = sol["B"]
    rem = [x % mod for x in t] + [0]
    ops = 0
    for ri, p in enumerate(sol["piv"]):
        if p >= V:
            continue
        c = rem[p] % mod
        if c:
            row = B[ri]
            for j in range(V + 1):
                if row[j]:
                    rem[j] = (rem[j] - c * row[j]) % mod
                    ops += 1
    ok = all(rem[j] % mod == 0 for j in range(V))
    if not ok:
        return False, None, ops
    if sol["anchor_dependent"]:
        return True, None, ops
    beta = (-rem[V]) % mod
    return True, beta, ops


def tuple_to_vec(idxs, c, b, V):
    t = [0] * V
    for j, i in enumerate(idxs):
        t[j * b + i] = 1
    return t


def pick_nonzero_tuple(colors, z, c, b, r):
    for idxs in itertools.product(range(b), repeat=c):
        x = sum(colors[j][idxs[j]] for j in range(c)) % r
        if x != 0:
            return idxs, x
    return None, None


# ---------------------------------------------------------------------------
# Hypergraph peeling / 2-core / fill / back-substitution
# ---------------------------------------------------------------------------

def core_peel(rows, V, c, b, r, anchor=None, target=None):
    """2-core leaf peeling.  Also applies the degree-1 pivots to anchor/target
    vectors to measure peeling fill-in, and records pivot order for lifting."""
    N = len(rows)
    col_rows = [set() for _ in range(V)]
    for ri, row in enumerate(rows):
        for v in row:
            col_rows[v].add(ri)
    alive_row = [True] * N
    deg = [len(col_rows[v]) for v in range(V)]
    alive_col = [deg[v] > 0 for v in range(V)]
    q = deque(v for v in range(V) if 0 < deg[v] <= 1)
    order = []
    peeled_rows = 0
    wvecs = []
    names = []
    if anchor is not None:
        wvecs.append(list(anchor))
        names.append("anchor")
    if target is not None:
        wvecs.append(list(target))
        names.append("target")
    fill = 0
    updates = 0
    vops = 0
    initial_supp = [sum(1 for x in w if x % r) for w in wvecs]
    while q:
        v = q.popleft()
        if not alive_col[v] or deg[v] != 1:
            continue
        e = None
        for ri in col_rows[v]:
            if alive_row[ri]:
                e = ri
                break
        if e is None:
            alive_col[v] = False
            deg[v] = 0
            continue
        alive_row[e] = False
        peeled_rows += 1
        order.append((v, e))
        re = rows[e]
        for w in wvecs:
            coeff = w[v] % r
            if coeff:
                for u in re:
                    if u == v:
                        continue
                    old = w[u]
                    nv = (old - coeff) % r
                    if old == 0 and nv != 0:
                        fill += 1
                    if nv != old:
                        vops += 1
                    w[u] = nv
                w[v] = 0
                updates += 1
            else:
                w[v] = 0
        alive_col[v] = False
        deg[v] = 0
        for u in re:
            if u == v:
                continue
            if alive_col[u]:
                col_rows[u].discard(e)
                deg[u] -= 1
                if deg[u] == 1:
                    q.append(u)
                elif deg[u] == 0:
                    alive_col[u] = False
    core_indices = [i for i in range(N) if alive_row[i]]
    core_rows = [rows[i] for i in core_indices]
    core_col_set = set()
    for row in core_rows:
        for u in row:
            core_col_set.add(u)
    core_cols = sorted(core_col_set)
    core_dense = []
    colmap = {v: i for i, v in enumerate(core_cols)}
    for row in core_rows:
        v = [0] * len(core_cols)
        for u in row:
            v[colmap[u]] = 1
        core_dense.append(v)
    core_rank = rank_dense_rows(core_dense, len(core_cols), r) if core_rows else 0
    return dict(core_rows=core_rows, core_n=len(core_rows),
                peeled_rows=peeled_rows, core_cols=core_cols,
                core_cols_n=len(core_cols), core_rank=core_rank,
                core_deps=len(core_rows) - core_rank,
                pivot_order=order, vector_final=wvecs, vector_names=names,
                initial_supp=initial_supp,
                final_supp=[sum(1 for x in w if x % r) for w in wvecs],
                peel_fill=fill, peel_updates=updates, peel_vops=vops)


def lift_check(rows, V, r, pivot_order, core_cols, z_true):
    """Back-substitute peeled columns from core values; verify against z_true."""
    w = [None] * V
    base = set(core_cols)
    extra = [v for v in range(V) if v not in base and not any(v in rows[e] for _, e in pivot_order)]
    # extra degree-0 columns are free; initialize with z_true to isolate lift test
    for v in core_cols:
        w[v] = z_true[v] % r
    for v in extra:
        w[v] = z_true[v] % r
    ops = 0
    mismatches = 0
    for v, e in reversed(pivot_order):
        s = 0
        for u in rows[e]:
            if u == v:
                continue
            assert w[u] is not None
            s += w[u]
            ops += 1
        w[v] = (-s) % r
        if w[v] != z_true[v] % r:
            mismatches += 1
    # all columns must now be assigned
    for v in range(V):
        if w[v] is None:
            w[v] = z_true[v] % r
    full_mismatch = sum(1 for v in range(V) if w[v] != z_true[v] % r)
    return dict(lift_mismatches=mismatches, full_mismatches=full_mismatch,
                lift_ops=ops, free_deg0_cols=len(extra))


# ---------------------------------------------------------------------------
# Hypergraph random controls
# ---------------------------------------------------------------------------

def random_gauge_rows(rng, c, b, N):
    return [tuple(j * b + rng.randrange(b) for j in range(c)) for _ in range(N)]


def matched_planted_pool(c, b, r, N, rng):
    """Return (rows, colors, z) with exactly N iid-sampled zero-sum rows for a
    random planted log vector z whose anchor entries have known logs summing 1.
    Rows are sampled without replacement from the complete zero-sum pool of z;
    if that pool has fewer than N rows, resample the planted pool."""
    V = c * b
    for attempt in range(400):
        # random distinct non-anchor values; anchors remain public known logs
        ks = anchor_logs(c, r)
        used = set(ks)
        colors = [[ks[j]] for j in range(c)]
        okgen = True
        for j in range(c):
            while len(colors[j]) < b:
                v = rng.randrange(1, r)
                if v in used:
                    continue
                used.add(v)
                colors[j].append(v)
            if len(used) > r - 1:
                okgen = False
                break
        if not okgen:
            continue
        pool_rows = enum_zero_rows(colors, c, b, r)
        if len(pool_rows) >= N:
            rows = rng.sample(pool_rows, N)
            z = [v for col in colors for v in col]
            return rows, colors, z, len(pool_rows)
    return None


# ---------------------------------------------------------------------------
# Analytic random-hypergraph 2-core / thresholds
# ---------------------------------------------------------------------------

def core_threshold(c):
    """lambda_c(c)=min_{x>0} x/(1-exp(-x))^(c-1), at e^x-1=(c-1)x."""
    # nonzero root x>0 of e^x - 1 = (c-1) x via bisection
    k = c - 1
    lo, hi = 1e-6, 20.0
    for _ in range(200):
        mid = (lo + hi) / 2
        if math.exp(mid) - 1 - k * mid < 0:
            lo = mid
        else:
            hi = mid
    x = (lo + hi) / 2
    lam = x / (1.0 - math.exp(-x)) ** k
    return lam, x


def core_fractions(c, lam):
    """Solve m = 1-exp(-lam m^(c-1)) for the stable (largest) root m>0.
    Edge/core fraction = m^c, vertex/core fraction = P(Pois(lam*m^(c-1))>=2)."""
    lc, xstar = core_threshold(c)
    if lam <= lc + 1e-12:
        return 0.0, 0.0, 0.0
    # g(x)=x/(1-e^-x)^(c-1) increases for x>xstar; solve g(x)=lam
    lo, hi = xstar, max(xstar + 1.0, 100.0)
    while hi / (1.0 - math.exp(-hi)) ** (c - 1) < lam:
        hi *= 2.0
        if hi > 1e6:
            break
    for _ in range(200):
        mid = (lo + hi) / 2
        g = mid / (1.0 - math.exp(-mid)) ** (c - 1)
        if g < lam:
            lo = mid
        else:
            hi = mid
    x = (lo + hi) / 2
    m = 1.0 - math.exp(-x)
    edge_frac = m ** c
    mu_x = x  # lam*m^(c-1)
    vertex_frac = 1.0 - math.exp(-mu_x) * (1.0 + mu_x)
    return m, edge_frac, vertex_frac


# ---------------------------------------------------------------------------
# Formatting helpers
# ---------------------------------------------------------------------------

def fmt_ops(ops):
    return f"{ops[0]}+{ops[1]}+{ops[2]}={sum(ops)}"


def analyze_actual_pool(colors, z, rows, c, b, r, prescribed_x=None,
                        want_target_exact=True, want_detail=False,
                        target_idxs=None):
    V = c * b
    N = len(rows)
    a = make_anchor_vec(c, b, V)
    maxrank = V - c
    Hdim = maxrank + 1
    rk = rank_mod(rows, V, r)
    row_short = max(0, maxrank - N)
    deficiency = maxrank - rk
    trade_def = deficiency - row_short
    if prescribed_x is None:
        idxs, prescribed_x = pick_nonzero_tuple(colors, z, c, b, r)
        target_idxs = idxs
    elif target_idxs is None:
        target_idxs, _ = pick_nonzero_tuple(colors, z, c, b, r)
    tvec = tuple_to_vec(target_idxs, c, b, V)
    out = dict(N=N, V=V, maxrank=maxrank, Hdim=Hdim, rank=rk,
               deps=N - rk, row_short=row_short, deficiency=deficiency,
               trade_def=trade_def, target_idxs=target_idxs,
               prescribed_x=prescribed_x, tvec=tvec, anchor=a)
    st = target_span_stats(rows, a, V, colors, c, b, r,
                           prescribed_x=prescribed_x, count_ops=want_detail)
    out.update(st)
    if want_target_exact:
        out["exact_target"] = True
    # core / peeling with anchor and chosen target
    core = core_peel(rows, V, c, b, r, anchor=a, target=tvec)
    out["core"] = core
    # anchor/target original support fraction in core
    core_col_set = set(core["core_cols"])
    out["target_core_entries"] = sum(1 for v in range(V) if tvec[v] and v in core_col_set)
    out["anchor_core_entries"] = sum(1 for v in range(V) if a[v] and v in core_col_set)
    # rank identity
    out["rank_identity_ok"] = (core["peeled_rows"] + core["core_rank"] == rk)
    # probe vector supported on a peeled column to expose peeling fill-in
    out["probe_fill"] = 0
    out["probe_updates"] = 0
    out["probe_vops"] = 0
    out["probe_valid"] = False
    if core["pivot_order"]:
        pv, pe = core["pivot_order"][0]
        prow = rows[pe]
        # row entries are ordered by color (one column per color)
        piv_color = None
        base_idxs = []
        for j in range(c):
            base = j * b
            if prow[j] == pv:
                piv_color = j
                base_idxs.append(pv - base)
            else:
                ridx = prow[j] - base
                base_idxs.append((ridx + 1) % b)
        # search a small set of choices in non-pivot colors for x_probe != 0
        probe_idxs = None
        other_colors = [j for j in range(c) if j != piv_color]
        for comb in itertools.product(range(b), repeat=len(other_colors)):
            idxs = list(base_idxs)
            for j, val in zip(other_colors, comb):
                # ensure different from pivot row in that color
                ridx = rows[pe][j] - j * b
                idxs[j] = (ridx + 1 + val) % b if b > 1 else ridx
            xprobe = sum(colors[j][idxs[j]] for j in range(c)) % r
            if xprobe != 0:
                probe_idxs = idxs
                break
        if probe_idxs is not None:
            tp = tuple_to_vec(probe_idxs, c, b, V)
            pcore = core_peel(rows, V, c, b, r, anchor=None, target=tp)
            out["probe_fill"] = pcore["peel_fill"]
            out["probe_updates"] = pcore["peel_updates"]
            out["probe_vops"] = pcore["peel_vops"]
            out["probe_valid"] = True
            out["probe_x"] = xprobe
    # lift check
    lc = lift_check(rows, V, r, core["pivot_order"], core["core_cols"], z)
    out.update(lc)
    if want_detail:
        Bfull, pfull, opsf, fillf = rref_mod(dense_from_rows(rows, V), V, r, count=True)
        out["dense_full_ops"] = opsf
        out["dense_full_fill"] = fillf
        # core RREF (on core columns)
        core_cols = core["core_cols"]
        colmap = {v: i for i, v in enumerate(core_cols)}
        cd = []
        for row in core["core_rows"]:
            v = [0] * len(core_cols)
            for u in row:
                v[colmap[u]] = 1
            cd.append(v)
        if cd:
            Bc, pc, opsc, fillc = rref_mod(cd, len(core_cols), r, count=True)
        else:
            opsc, fillc = [0, 0, 0], 0
        out["dense_core_ops"] = opsc
        out["dense_core_fill"] = fillc
        # tagged solver ops/fill
        sol = make_tagged_solver(rows, a, V, r, count=True)
        out["tagged_ops"] = sol["ops"]
        out["tagged_fill"] = sol["fill"]
        out["tagged_anchor_dependent"] = sol["anchor_dependent"]
    return out


# ---------------------------------------------------------------------------
# Section 1: analytic model / thresholds / projections
# ---------------------------------------------------------------------------

def section_analytic():
    print("=" * 96)
    print("SECTION 1. FORMAL MODEL, 2-CORE THRESHOLDS, TARGET-SPAN CRITERION, PROJECTIONS")
    print("=" * 96)
    print("Model: prime cyclic group G=<G> of order r, additive model F_r; c colors, b points each.")
    print("V=cb columns; row e is a c-tuple (i_1..i_c) with sum_j z_{j,i_j}=0 mod r; M has")
    print("0/1 incidence rows (coefficients +1); N=#zero-sum rows, expected b^c/r.")
    print("Every row has one 1 per color, so rowspace(M) lies in H={w: color sums equal},")
    print("dim H=V-c+1. Color gauges G_c={g constant on each color, sum_j g_j=0}, dim c-1,")
    print("are always in ker M. Every actual row also satisfies chi_e . z = 0 for the true log")
    print("vector z, so rowspace(M) subset H cap z^perp, dim V-c; rank(M)<=V-c and")
    print("ker M contains G_c + span(z) (dim c generically).")
    print("Anchor a: one public known-log entry per color, a in H, a.z=1. Target tuple t:")
    print("one entry per color summing to Q (t.z=x=log_G Q).")
    print("SPAN CRITERION: t is supported iff t in W=rowspace(M)+span(a). If")
    print("t = y^T M + beta a then beta = t.z = x (target coefficient beta = x; nonzero")
    print("when Q!=O). For generic target tuples in H, failure prob is r^{-d}, d=(V-c)-rank(M).")
    print("At rank V-c, H=rowspace(M) (x) span(a), so EVERY c-tuple target is supported.")
    print("Peeling removes rows touching degree-1 columns plus their columns; rank(M)=")
    print("#peeled rows + rank(M_core); all row dependencies (left null vectors) live in the")
    print("2-core. Peeling degree-1 pivots also updates target/anchor vectors (fill-in).")
    print()
    print("2-core threshold for random c-uniform rows with mean degree lam=N/b:")
    print("  lam_c(c) = min_{x>0} x/(1-e^{-x})^{c-1}, at e^x-1=(c-1)x.")
    print("  Cavity equation m=1-exp(-lam*m^{c-1}); edge-in-core fraction=m^c;")
    print("  vertex-in-core fraction=1-Pois(lam*m^{c-1};0)-Pois(lam*m^{c-1};1).")
    print("  Full-rank threshold is N>=V-c=cb-c, i.e. lam>=c-c/b (asymptotically c).")
    print("  c | lam_core | edge_frac(lam=7) | vert_frac(lam=7) | edge_frac(lam=8) | vert_frac(lam=8)")
    for c in range(3, 9):
        lc, xstar = core_threshold(c)
        m7, e7, v7 = core_fractions(c, 7.0)
        m8, e8, v8 = core_fractions(c, 8.0)
        print(f"  {c} | {lc:8.4f} | {e7:16.4f} | {v7:16.4f} | {e8:16.4f} | {v8:16.4f}")
    lc7 = core_threshold(7)[0]
    print(f"  c=7 key values: lam_core={lc7:.4f}; at lam=5 edge/vert core fractions="
          f"{core_fractions(7,5.0)[1]:.3f}/{core_fractions(7,5.0)[2]:.3f}; "
          f"lam=6 -> {core_fractions(7,6.0)[1]:.3f}/{core_fractions(7,6.0)[2]:.3f}; "
          f"lam=7 -> {core_fractions(7,7.0)[1]:.3f}/{core_fractions(7,7.0)[2]:.3f}.")
    print("  Reading: crossing the 2-core threshold is a first-order jump to a macroscopic")
    print("  core (~68% edges at lam_c for c=7); at the full-rank threshold lam~7 the 2-core")
    print("  retains ~99% of rows/columns for c=7.  No lam has small core AND full rank.")
    print()
    print("4-row trade (balanced dependency y=(1,-1,-1,1)) count scaling in complete pool:")
    print("  choose pattern over colors with mixed pairings; 3 independent zero-sum equations")
    print("  on 2c values, so expected trades ~ O(1) * b^{2c}/r^3; for c=7,r~b^6/lam this is")
    print("  O(b^{-4}) -> 0, but at toy b=3..5 it is O(0.1-10) and visible in exact ranks.")
    print("  Pair row intersection: E[shared cols]=c/b -> 0; duplicate rows N^2/b^c ~ b/r -> 0.")
    print()
    print("Asymptotic quota / budget projections (NOT an algorithm; conditional on fast collector):")
    print("  threshold rows N_rows>=V-c=7b-7; base b~r^(1/6) gives expected rows b^7/r~b,")
    print("  far below 7b. Setting b=ceil((lam*r)^(1/6)) gives b^6/r>=lam; lam=7 threshold,")
    print("  lam=8 safe margin against O(sqrt(b)) row-count fluctuation and O(b^-4) trades.")
    print("  N=b^2; budget one target N^(1+o(1))~r^(1/3) for fixed lam.")
    print("  r                 lam   log2 b   log2 N  rows~b^7/r(log2)  b^4(log2)  b^7(log2)  V^3(log2)  V*nnz(log2)")
    for rname, rval in [("2^61-1", 2 ** 61 - 1), ("2^127-1", 2 ** 127 - 1),
                        ("2^255-19", 2 ** 255 - 19)]:
        for lam in (7, 8):
            b = ceil_nth_root(lam * rval, 6)
            N = b * b
            rows_est = b ** 7 // rval
            V = 7 * b
            nnz = 7 * max(1, rows_est)
            print(f"  {rname:12s} {lam:5d} {math.log2(b):7.2f} {math.log2(N):8.2f} "
                  f"{math.log2(rows_est):17.2f} {math.log2(b**4):11.2f} {math.log2(b**7):11.2f} "
                  f"{3*math.log2(V):11.2f} {math.log2(V*nnz):14.2f}")
    print("  (log2 columns are floating estimates for audit only.)")
    print()


# ---------------------------------------------------------------------------
# Section 2: exact c=7 oversampling sweep
# ---------------------------------------------------------------------------

def section_main_sweep():
    print("=" * 96)
    print("SECTION 2. EXACT c=7 COMPLETE ZERO-SUM POOLS ACROSS OVERSAMPLING lam=b^6/r")
    print("=" * 96)
    print("Exact enumeration of all b^7 tuples per pool; exact rank over F_r; exact target")
    print("fraction over all b^7 target c-tuples (DP over parity-check syndrome + target x).")
    print("lam_exp=b^6/r, expected rows=b^7/r=lam_exp*b; full-rank needs N>=V-c=7b-7.")
    print("deficiency d=(V-c)-rank = max(0,(V-c)-N) + trade_def.")
    print("core fractions are rows/cols remaining in the 2-core; frac is fraction of NONZERO")
    print("target c-tuples in W (zero-sum tuples all lie in W with beta=0).")
    print()

    for b, seeds, lams in [(3, 12, [1, 3, 5, 6, 7, 8, 10]),
                           (4, 8, [1, 3, 5, 6, 7, 8, 10]),
                           (5, 5, [5, 6, 7, 8])]:
        c = 7
        V = c * b
        maxrank = V - c
        b6 = b ** 6
        print(f"--- c=7, b={b}, V={V}, V-c={maxrank}, b^7={b**7}, seeds/config={seeds} ---")
        print(" lam_exp  r     expN   meanN  Nrange   meanrk  full  meanDef  meanTrade  meanFrac  frac=1  coreRowsFrac coreColsFrac peelFill")
        for lam in lams:
            r = next_prime_ge(max(c * b + 1, int(b6 / lam)))
            lam_exp = b6 / r
            Ns = []
            rks = []
            defs = []
            trades = []
            fracs = []
            cores_r = []
            cores_c = []
            fills = []
            full = 0
            frac1 = 0
            for s in range(seeds):
                rng = random.Random(70000 + b * 1000 + lam * 37 + s)
                colors, z = gen_pool(rng, c, b, r)
                rows = enum_zero_rows(colors, c, b, r)
                N = len(rows)
                a = make_anchor_vec(c, b, V)
                rk = rank_mod(rows, V, r)
                row_short = max(0, maxrank - N)
                d = maxrank - rk
                trade = d - row_short
                # exact target fraction; full-rank shortcut is inside target_span_stats
                st = target_span_stats(rows, a, V, colors, c, b, r,
                                       prescribed_x=None, count_ops=False)
                core = core_peel(rows, V, c, b, r)
                Ns.append(N)
                rks.append(rk)
                defs.append(d)
                trades.append(trade)
                fracs.append(st["frac"])
                cores_r.append(core["core_n"] / N if N else 0.0)
                cores_c.append(core["core_cols_n"] / V)
                fills.append(core["peel_fill"])
                if rk == maxrank:
                    full += 1
                if st["frac"] > 0.999999:
                    frac1 += 1
            mean = lambda xs: sum(xs) / len(xs)
            print(f" {lam_exp:7.2f} {r:5d} {b**7/r:7.2f} {mean(Ns):7.2f} "
                  f"{min(Ns):2d}-{max(Ns):2d}   {mean(rks):6.2f}  {full:2d}/{seeds:<2d} "
                  f"{mean(defs):8.2f} {mean(trades):10.2f} {mean(fracs):9.4f}  {frac1:2d}/{seeds:<2d} "
                  f"{mean(cores_r):12.3f} {mean(cores_c):12.3f} {mean(fills):8.2f}")
        print()

    print("Trade-decay / larger-b rank check (exact pools, rank only, no target DP):")
    print(" c  b  r     lam_exp  N_exp   seeds  N values      ranks      full  meanTradeDef")
    for b, lam, seeds, r in [(5, 8, 5, 1973), (6, 7, 5, 6673), (6, 8, 5, 5839)]:
        c = 7
        V = c * b
        maxrank = V - c
        b6 = b ** 6
        Ns = []
        rks = []
        full = 0
        tds = []
        for s in range(seeds):
            rng = random.Random(81000 + b * 1000 + lam * 11 + s)
            colors, z = gen_pool(rng, c, b, r)
            rows = enum_zero_rows(colors, c, b, r)
            rk = rank_mod(rows, V, r)
            N = len(rows)
            row_short = max(0, maxrank - N)
            td = (maxrank - rk) - row_short
            Ns.append(N)
            rks.append(rk)
            tds.append(td)
            if rk == maxrank:
                full += 1
        print(f" 7 {b:2d} {r:5d} {b6/r:7.2f} {b**7/r:7.2f} {seeds:5d}  "
              f"{str(Ns):14s} {str(rks):12s} {full:2d}/{seeds:<2d} {sum(tds)/seeds:10.2f}")
    print()


# ---------------------------------------------------------------------------
# Section 3: smaller color counts and finite-field row counts
# ---------------------------------------------------------------------------

def section_smaller_colors():
    print("=" * 96)
    print("SECTION 3. SMALLER COLOR COUNTS AND FINITE-FIELD ROW COUNTS")
    print("=" * 96)
    print("(a) Same scaling r=587, b=4, c=3..7: expected rows=b^c/r=b^{c-6}/lam drops")
    print("    below 1 for c<6; only c=7 has N~b at r~b^6. seeds=10 each.")
    print(" c  V  V-c  expN    meanN  meanRank  full  meanFrac  meanCoreRows  meanDeps")
    for c in range(3, 8):
        b = 4
        r = 587
        V = c * b
        maxrank = V - c
        Ns = []
        rks = []
        fracs = []
        deps = []
        cores = []
        full = 0
        for s in range(10):
            rng = random.Random(91000 + c * 100 + s)
            colors, z = gen_pool(rng, c, b, r)
            rows = enum_zero_rows(colors, c, b, r)
            N = len(rows)
            a = make_anchor_vec(c, b, V)
            rk = rank_mod(rows, V, r)
            st = target_span_stats(rows, a, V, colors, c, b, r)
            core = core_peel(rows, V, c, b, r)
            Ns.append(N)
            rks.append(rk)
            fracs.append(st["frac"])
            deps.append(N - rk)
            cores.append(core["core_n"])
            if rk == maxrank:
                full += 1
        mean = lambda xs: sum(xs) / len(xs)
        print(f" {c}  {V:2d} {maxrank:4d} {b**c/r:6.3f} {mean(Ns):7.2f} {mean(rks):8.2f}  {full:2d}/10 "
              f"{mean(fracs):9.4f} {mean(cores):12.2f} {mean(deps):9.2f}")
    print()
    print("(b) Matched threshold tests for c=3..7: r chosen so expected N~c*b (finite threshold")
    print("    V-c=cb-c). Low r is below row-count threshold, high r above with small margin.")
    print(" c  b  r    V  V-c  expN   N     rank  dimW  Hdim  frac_nonzero  frac_all  #coreRows  tradeDef")
    configs = [
        (3, 12, 59, 6), (3, 12, 37, 6),
        (4, 6, 73, 6), (4, 6, 43, 6),
        (5, 5, 157, 6), (5, 5, 79, 6),
        (6, 4, 251, 6), (6, 4, 149, 6),
        (7, 4, 821, 6), (7, 4, 521, 6),
    ]
    for c, b, r, seeds in configs:
        V = c * b
        maxrank = V - c
        Ns = []
        rks = []
        dimWs = []
        fracs = []
        fracalls = []
        cores = []
        tds = []
        for s in range(seeds):
            rng = random.Random(93000 + c * 1000 + r + s)
            colors, z = gen_pool(rng, c, b, r)
            rows = enum_zero_rows(colors, c, b, r)
            N = len(rows)
            a = make_anchor_vec(c, b, V)
            rk = rank_mod(rows, V, r)
            st = target_span_stats(rows, a, V, colors, c, b, r)
            core = core_peel(rows, V, c, b, r)
            row_short = max(0, maxrank - N)
            tds.append((maxrank - rk) - row_short)
            Ns.append(N)
            rks.append(rk)
            dimWs.append(st["dimW"])
            fracs.append(st["frac"])
            fracalls.append(st["frac_all"])
            cores.append(core["core_n"])
        mean = lambda xs: sum(xs) / len(xs)
        print(f" {c} {b:2d} {r:4d} {V:2d} {maxrank:4d} {b**c/r:6.2f} {mean(Ns):5.2f} "
              f"{mean(rks):5.2f} {mean(dimWs):5.2f} {maxrank + 1:4d} "
              f"{mean(fracs):12.4f} {mean(fracalls):9.4f} {mean(cores):10.2f} {mean(tds):9.2f}")
    print("    Reading: as c decreases, N~c*b requires r~b^{c-1}/c, giving b~r^{1/(c-1)}")
    print("    and N=b^2~r^{2/(c-1)}: c=7 is the unique smallest color count with exponent 1/3")
    print("    (c=6 would need r^{2/5}, c=5 r^{1/2}, c=4 r^{2/3}, c=3 r).  At matched small-c")
    print("    thresholds, 4-row balanced trades scale as b^{2c}/r^3 ~ lam^3 b^{3-c}: constant")
    print("    for c=3 (visible as occasional rank-1 shortage even above threshold), b^-1 for")
    print("    c=4, b^-2 for c=5, and b^-4 for c=7 (vanish at prime-field scaling r~b^6).")
    print()


# ---------------------------------------------------------------------------
# Section 4: matched random hypergraphs, controls, detailed ops
# ---------------------------------------------------------------------------

def print_detailed_row(label, info):
    core = info["core"]
    if "dense_full_ops" in info:
        df = fmt_ops(info["dense_full_ops"])
        dc = fmt_ops(info["dense_core_ops"])
        tf = fmt_ops(info["tagged_ops"])
        dff = info["dense_full_fill"]
        dcf = info["dense_core_fill"]
        tff = info["tagged_fill"]
    else:
        df = dc = tf = "-"
        dff = dcf = tff = "-"
    print(f"  {label}: N={info['N']} V={info['V']} rank={info['rank']}/{info['maxrank']} "
          f"deps={info['deps']} def={info['deficiency']}(rowShort={info['row_short']},trade={info['trade_def']})")
    print(f"    dimW={info['dimW']}/{info['Hdim']} frac_nonzero={info['frac']:.6f} "
          f"frac_x={info['frac_x']:.4f} supp_nonzero={info['supp_nonzero']}/{info['nonzero_total']} "
          f"zero_total={info['zero_total']} prescribed_x={info['prescribed_x']} "
          f"q_total={info['q_total']} q_supported={info['q_supported']}")
    print(f"    core_rows={core['core_n']}/{info['N']} core_cols={core['core_cols_n']}/{info['V']} "
          f"core_rank={core['core_rank']} core_deps={core['core_deps']} "
          f"peel_fill={core['peel_fill']} peel_updates={core['peel_updates']} peel_vops={core['peel_vops']} "
          f"anchor_supp {core['initial_supp'][0]}->{core['final_supp'][0]} "
          f"target_supp {core['initial_supp'][1]}->{core['final_supp'][1]} "
          f"probe(peeled-col) fill/updates/vops={info.get('probe_fill',0)}/{info.get('probe_updates',0)}/{info.get('probe_vops',0)}")
    print(f"    target_entries_in_core={info['target_core_entries']}/7 anchor_entries_in_core={info['anchor_core_entries']}/7 "
          f"rank_identity={info['rank_identity_ok']} lift_mismatch={info['lift_mismatches']}/{info['full_mismatches']} "
          f"lift_ops={info['lift_ops']}")
    print(f"    dense_full ops(mul+add+inv)={df} fill={dff}; core ops={dc} fill={dcf}; tagged ops={tf} fill={tff}; "
          f"tagged_anchor_dep={info['tagged_anchor_dependent']}")


def section_controls_and_details():
    print("=" * 96)
    print("SECTION 4. MATCHED RANDOM HYPERGRAPHS, REUSE/TARGET CONTROLS, DETAILED FILL/OPS")
    print("=" * 96)
    c, b = 7, 4
    V = c * b
    maxrank = V - c
    Hdim = V - c + 1

    # Choose three deterministic actual pools: full rank margin, deficient, tree-trade.
    cases = []
    # Full-rank with margin: b=4, r=521 (lam~7.86), seed 0
    r_full = 521
    rng = random.Random(70000 + 4 * 1000 + 8 * 37 + 0)  # same stream class as sweep
    colors_full, z_full = gen_pool(rng, c, b, r_full)
    rows_full = enum_zero_rows(colors_full, c, b, r_full)
    # Ensure representative is full rank; deterministic fallback scan seeds.
    for s in range(20):
        rng = random.Random(444000 + s)
        cols = gen_pool(rng, c, b, r_full)
        rws = enum_zero_rows(cols[0], c, b, r_full)
        if rank_mod(rws, V, r_full) == maxrank:
            colors_full, z_full, rows_full = cols[0], cols[1], rws
            break
    # Deficient pool: b=4, r=821 (lam~4.99) pick rng that yields rank far from max.
    r_def = 821
    colors_def = z_def = rows_def = None
    for s in range(30):
        rng = random.Random(555000 + s)
        cols = gen_pool(rng, c, b, r_def)
        rws = enum_zero_rows(cols[0], c, b, r_def)
        if len(rws) >= 15 and len(rws) < maxrank:
            colors_def, z_def, rows_def = cols[0], cols[1], rws
            break
    if colors_def is None:
        rng = random.Random(70000 + 4 * 1000 + 5 * 37 + 1)
        colors_def, z_def = gen_pool(rng, c, b, r_def)
        rows_def = enum_zero_rows(colors_def, c, b, r_def)
    # Trade pool at r=587: find a pool with N>=maxrank and rank<maxrank.
    r_tr = 587
    colors_tr = z_tr = rows_tr = None
    for s in range(80):
        rng = random.Random(666000 + s)
        cols = gen_pool(rng, c, b, r_tr)
        rws = enum_zero_rows(cols[0], c, b, r_tr)
        if len(rws) >= maxrank and rank_mod(rws, V, r_tr) < maxrank:
            colors_tr, z_tr, rows_tr = cols[0], cols[1], rws
            break
    if colors_tr is None:
        rng = random.Random(70000 + 4 * 1000 + 7 * 37 + 2)
        colors_tr, z_tr = gen_pool(rng, c, b, r_tr)
        rows_tr = enum_zero_rows(colors_tr, c, b, r_tr)

    print("4.1 Detailed exact pools (c=7,b=4,V=28,V-c=21,Hdim=22): full-margin, deficient,")
    print("    and finite-field trade-deficient pool.  Ops count field mul+add+inv.")
    info_full = analyze_actual_pool(colors_full, z_full, rows_full, c, b, r_full, want_detail=True)
    info_def = analyze_actual_pool(colors_def, z_def, rows_def, c, b, r_def, want_detail=True)
    info_tr = analyze_actual_pool(colors_tr, z_tr, rows_tr, c, b, r_tr, want_detail=True)
    print_detailed_row(f"actual full  r={r_full} seed-found", info_full)
    print_detailed_row(f"actual def   r={r_def} seed-found", info_def)
    print_detailed_row(f"actual trade r={r_tr} seed-found", info_tr)
    print()

    # 4.2 Matched random hypergraphs for each actual N
    print("4.2 Matched random hypergraphs with same c,b,V,N, anchor and color gauges:")
    print("    (i) gauge-only iid rows; (ii) N rows sampled from the complete zero-sum pool")
    print("    of an independent random planted z* with a.z*=1; (iii) iid resample of actual")
    print("    complete rows with replacement (duplicates allowed).")
    rng = random.Random(987654)
    for tag, colors, z, rows, r in [
            ("full-margin", colors_full, z_full, rows_full, r_full),
            ("deficient", colors_def, z_def, rows_def, r_def),
            ("trade", colors_tr, z_tr, rows_tr, r_tr)]:
        N = len(rows)
        a = make_anchor_vec(c, b, V)
        print(f"  -- actual case {tag}: N={N}, r={r} --")
        # (i) gauge-only
        rg = random.Random(111000 + N)
        rnd_rows = random_gauge_rows(rg, c, b, N)
        st_g = generic_span_counts(rnd_rows, a, V, c, b, r)
        rk_g = rank_mod(rnd_rows, V, r)
        core_g = core_peel(rnd_rows, V, c, b, r)
        dups_g = len(rnd_rows) - len(set(rnd_rows))
        print(f"    gauge-only iid: rank={rk_g} dimW={st_g['dimW']}/{Hdim} frac_all={st_g['frac']:.6f} "
              f"coreRows={core_g['core_n']}/{N} coreCols={core_g['core_cols_n']}/{V} dups={dups_g}")
        # (ii) planted z*: sample N rows without replacement from zero-sum pool
        # of an independent random planted log vector z* with the same anchor.
        rp = random.Random(333000 + N * 17)
        mp = matched_planted_pool(c, b, r, N, rp)
        if mp is None:
            print("    planted-z* sample: failed to find pool >= N (skip)")
        else:
            p_rows, p_colors, p_z, pool_size = mp
            az = sum(a[v] * p_z[v] for v in range(V)) % r
            st_p = target_span_stats(p_rows, a, V, p_colors, c, b, r)
            rk_p = rank_mod(p_rows, V, r)
            core_p = core_peel(p_rows, V, c, b, r)
            print(f"    planted-z* sample: pool={pool_size}, sampled N={len(p_rows)}, rank={rk_p} "
                  f"dimW={st_p['dimW']}/{Hdim} frac_nonzero={st_p['frac']:.6f} "
                  f"zero_total={st_p['zero_total']} coreRows={core_p['core_n']}/{N} "
                  f"coreCols={core_p['core_cols_n']}/{V} a.z={az} distinct_z={len(set(p_z))}/{V}")
        # (iii) iid resample actual complete rows with replacement
        rr = random.Random(222000 + N)
        res_rows = [rows[rr.randrange(N)] for _ in range(N)]
        st_r = target_span_stats(res_rows, a, V, colors, c, b, r)
        rk_r = rank_mod(res_rows, V, r)
        core_r = core_peel(res_rows, V, c, b, r)
        dups_r = N - len(set(res_rows))
        print(f"    resample actual: rank={rk_r} dimW={st_r['dimW']}/{Hdim} frac_nonzero={st_r['frac']:.6f} "
              f"coreRows={core_r['core_n']}/{N} coreCols={core_r['core_cols_n']}/{V} dups={dups_r}")
    print()

    # 4.3 Reused labels control (aggregate over 12 seeds)
    print("4.3 Reused-label controls at c=7,b=4,r=587 (lam_exp=6.98), 12 seeds each:")
    print("    fresh distinct values; dup_in_color duplicates one value in color 0 (twin rows);")
    print("    dup_across_color reuses color-0 non-anchor values in color 1.")
    print("    mode              meanN  meanRank  fullRank  meanFrac  meanDeps  meanDistinctVals")
    for mode in ("fresh", "dup_in_color", "dup_across_color"):
        Ns = []
        rks = []
        fracs = []
        deps = []
        dists = []
        full = 0
        for s in range(12):
            rng = random.Random(333000 + s)
            colors, z = gen_pool(rng, c, b, 587, mode=mode)
            rows = enum_zero_rows(colors, c, b, 587)
            rk = rank_mod(rows, V, 587)
            a = make_anchor_vec(c, b, V)
            st = target_span_stats(rows, a, V, colors, c, b, 587)
            Ns.append(len(rows))
            rks.append(rk)
            fracs.append(st["frac"])
            deps.append(len(rows) - rk)
            dists.append(len(set(z)))
            if rk == maxrank:
                full += 1
        mean = lambda xs: sum(xs) / len(xs)
        print(f"    {mode:17s} {mean(Ns):6.1f}  {mean(rks):8.2f}  {full:2d}/12     "
              f"{mean(fracs):8.4f}  {mean(deps):8.2f}  {mean(dists):8.2f}/{V}")
    print("    Reading: duplicating a value inside a color creates paired twin rows whose")
    print("    differences all lie in one direction, adding dependencies and reducing rank;")
    print("    cross-color reuse inflates row counts/aliases without repairing target span.")
    print()

    # 4.4 Target / anchor / planted / duplicate controls
    print("4.4 Target, anchor, planted-target and duplicate-row controls:")
    # (a) no-anchor on full-margin pool: W=rowspace(M) only
    st_noanchor = generic_span_counts(rows_full, None, V, c, b, r_full)
    # count zero-sum tuple fraction explicitly: N/b^c
    total_t = b ** c
    print(f"    no anchor (W=rowspace only): dimW={st_noanchor['dimW']}/{Hdim} "
          f"target tuples in span={st_noanchor['in_span']}/{total_t} = {st_noanchor['frac']:.6f}; "
          f"zero-sum rows N={len(rows_full)}; nonzero target tuples in span=0")
    # (b) target coefficient beta verification on full pool
    sol_full = make_tagged_solver(rows_full, make_anchor_vec(c, b, V), V, r_full, count=False)
    chk_ok = chk_bad = 0
    chk_nonzero_x = 0
    for idxs in itertools.product(range(b), repeat=c):
        x = sum(colors_full[j][idxs[j]] for j in range(c)) % r_full
        if x == 0:
            continue
        if chk_nonzero_x >= 120:
            break
        t = tuple_to_vec(idxs, c, b, V)
        ok, beta, _ = query_tagged_solver(sol_full, t, V, r_full)
        if ok and beta == x:
            chk_ok += 1
        else:
            chk_bad += 1
        chk_nonzero_x += 1
    print(f"    full pool target beta check (nonzero tuples): beta=x and supported {chk_ok}/{chk_ok + chk_bad}; "
          f"failures={chk_bad}")
    # zero-sum rows beta=0
    row_beta_ok = 0
    for row in rows_full[:20]:
        t = [0] * V
        for v in row:
            t[v] = 1
        ok, beta, _ = query_tagged_solver(sol_full, t, V, r_full)
        if ok and beta == 0:
            row_beta_ok += 1
    print(f"    zero-sum rows have beta=0 (Q=O): {row_beta_ok}/20")
    # (c) random vector outside H not in W
    rg = random.Random(4444)
    outside_h_checked = 0
    outside_h_in = 0
    for _ in range(200):
        t = [rg.randrange(r_full) for _ in range(V)]
        # check color sums not all equal
        cs = [sum(t[j * b:(j + 1) * b]) % r_full for j in range(c)]
        if len(set(cs)) == 1:
            continue
        outside_h_checked += 1
        ok, beta, _ = query_tagged_solver(sol_full, t, V, r_full)
        if ok:
            outside_h_in += 1
    print(f"    random vectors outside H: in span {outside_h_in}/{outside_h_checked} (expected 0)")
    # (d) planted target vector t=y^T M+beta a on deficient pool
    a_def = make_anchor_vec(c, b, V)
    sol_def = make_tagged_solver(rows_def, a_def, V, r_def, count=False)
    rg = random.Random(5555)
    plant_ok = 0
    plant_trials = 20
    for _ in range(plant_trials):
        beta_true = rg.randrange(1, r_def)
        t = [(beta_true * a_def[i]) % r_def for i in range(V)]
        for row in rows_def:
            y = rg.randrange(r_def)
            if y:
                for v in row:
                    t[v] = (t[v] + y) % r_def
        # x=t.z = beta_true*a.z + y*(row.z)=beta_true
        ok, beta, _ = query_tagged_solver(sol_def, t, V, r_def)
        if ok and beta == beta_true:
            plant_ok += 1
    print(f"    planted target t=y^T M+beta*a on deficient pool: recovered beta=x {plant_ok}/{plant_trials}")
    # perturb one coordinate outside W check
    pert_bad = pert_checked = 0
    for _ in range(plant_trials):
        beta_true = rg.randrange(1, r_def)
        t = [(beta_true * a_def[i]) % r_def for i in range(V)]
        for row in rows_def:
            y = rg.randrange(r_def)
            if y:
                for v in row:
                    t[v] = (t[v] + y) % r_def
        pos = rg.randrange(V)
        t[pos] = (t[pos] + 1) % r_def
        ok, beta, _ = query_tagged_solver(sol_def, t, V, r_def)
        pert_checked += 1
        if not ok:
            pert_bad += 1
    print(f"    coordinate-perturbed planted target rejected {pert_bad}/{pert_checked}")
    # (e) duplicate row appended to full pool
    rows_dup = list(rows_full) + [rows_full[0]]
    info_dup = analyze_actual_pool(colors_full, z_full, rows_dup, c, b, r_full, want_detail=False)
    print(f"    append duplicate row to full pool: N={info_full['N']}->{info_dup['N']} "
          f"rank={info_full['rank']}->{info_dup['rank']} deps={info_full['deps']}->{info_dup['deps']} "
          f"dimW={info_full['dimW']}->{info_dup['dimW']} frac={info_full['frac']:.4f}->{info_dup['frac']:.4f}")
    # (f) target descent brute force count for prescribed target x on full/def pools
    info_full_d = info_full
    print(f"    prescribed target descent on full pool: Q=x={info_full_d['prescribed_x']} has "
          f"{info_full_d['q_total']} matching c-tuples, {info_full_d['q_supported']} supported")
    print(f"    prescribed target descent on deficient pool: Q=x={info_def['prescribed_x']} has "
          f"{info_def['q_total']} matching c-tuples, {info_def['q_supported']} supported")
    print()


# ---------------------------------------------------------------------------
# Section 5: cost accounting summary
# ---------------------------------------------------------------------------

def section_cost():
    print("=" * 96)
    print("SECTION 5. COST ACCOUNTING, STOPPING RULE, JUSTIFIED QUOTA (CONDITIONAL)")
    print("=" * 96)
    print("Exact toy vs asymptotic are kept separate.")
    print("Exact toy field-op examples are in Section 4 (dense full/core RREF, tagged solve,")
    print("peeling vector updates, lift back-substitution).  They are exact small-V counts.")
    print()
    print("Asymptotic accounting at prime-field scaling r~b^6 (b=ceil((lam r)^(1/6)), N=b^2):")
    print("  * Relation discovery (unconditional): naive all-tuple scan checks b^7 tuples and")
    print("    c*b^7 group/field ops; MITM split 3+4 uses b^4 sums/memory b^3.  Both exceed")
    print("    the one-target budget N=b^2 by b^2 and b^5 respectively.  STOP unconditionally.")
    print("  * Fast-collector ceiling: conditional on a 7-sum/target-descent collector costing")
    print("    N^{1+o(1)}=b^{2+o(1)} total, the justified quota is N_rows=V-c+margin=7b-7+Omega(b)")
    print("    rows (lam~7 gives ~7b rows; lam=8 gives ~8b rows for fluctuation/trade margin).")
    print("    This is a constant-factor oversampling of the expected b^7/r~b rows, at")
    print("    b=lam^{1/6} r^{1/6}, N=lam^{1/3} r^{1/3}: still N^{1+o(1)} ~ r^{1/3+o(1)}.")
    print("  * Peeling: O(c*N_rows)=O(b) field ops/work and O(N_rows+V)=O(b) words memory;")
    print("    removes only ~0.7% rows/cols at lam=7 (c=7 cavity: core fractions ~99%).")
    print("    At lam between lam_core~4.07 and 7, core is macroscopic (~68-98%) but rank is")
    print("    still short by ~(7-lam)b rows, so target tuples are outside W with prob 1-r^{-d}.")
    print("    Below lam_core the 2-core is empty/small but rank is far below V-c; target fails.")
    print("  * Fill-in / dense solve: dense RREF/Gaussian on V=7b core creates Theta(V^2)=O(b^2)")
    print("    nonzero entries and costs Theta(V^3)=O(b^3) field ops -> O(N^{3/2}), over budget.")
    print("    Sparse/black-box Wiedemann on the c-sparse relation matrix costs O(V*nnz)=")
    print("    O(b * c*N_rows)=O(b^2)=O(N) field ops (constant ~c*lam*7) and O(V+N_rows) memory;")
    print("    target span membership then needs one linear solve/tagged solve of same order.")
    print("    Thus solving is O(N^{1+o(1)}) conditional on relations+descent, WITHOUT")
    print("    sparsification; peeling is not needed for the exponent and does not create a")
    print("    small core at the full-rank threshold.")
    print("  * Target descent: brute force b^7 tuples / MITM b^4 also exceeds N=b^2; must be")
    print("    charged separately and also needs the fast-collector ceiling.  Once a target")
    print("    tuple is found, membership/coefficient extraction is one sparse solve; if rank")
    print("    is deficient d>0, generic nonzero target support probability is r^{-d} -> STOP")
    print("    if the target is usually outside W.  At baseline lam~1, d~6b, stop immediately.")
    print("  * Field arithmetic: each F_r multiplication/addition at log2 r bits; N^{1+o(1)}")
    print("    exponent unchanged; memory O(b log r) bits for relations/vectors plus Wiedemann")
    print("    O(b) words, dense basis would be O(b^2 log r) bits if materialized.")
    print("  * No O(n^{1/3}) algorithm, practical ECDLP, or generic speedup is claimed: the")
    print("    direction is a conditional relation-quota / dependency-law study only.")
    print()


def main():
    t0 = time.time()
    print("C12-06 POOL SPARSIFICATION TOY: exact fixed-color zero-sum pools, peeling/core,")
    print("matched random hypergraphs, target-span controls, and conditional cost accounting.")
    print("Deterministic standard-library Python; no existing files modified.")
    print()
    section_analytic()
    section_main_sweep()
    section_smaller_colors()
    section_controls_and_details()
    section_cost()
    print(f"Total script runtime: {time.time() - t0:.2f} s")


if __name__ == "__main__":
    main()
