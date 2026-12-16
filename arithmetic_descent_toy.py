#!/usr/bin/env python3
"""
Arithmetic descent with bounded branching -- diagnostic on ordinary prime-order
toy curves (Priority 3 of CODEX_NEXT_IDEAS_3.md).

Graph: vertices are all n points P=[k]G.  Four public local moves
    +G : k -> k+1,   -G : k -> k-1,   2P : k -> 2k,   -P : k -> -k  (mod n).
Each move has an exactly tracked affine scalar effect k -> m*k + c mod n.

Heights (publicly computable from canonical affine integers x,y in [0,p-1];
O has height 0 unless stated): Euclidean termination lengths, continued-
fraction quotient / proper-convergent size, gcd statistics, distances to
simple integer sets (squares, powers of two, multiples of 16), binary run
structure and popcount.  All are evaluated in integer arithmetic only.

Terminal set (known discrete logs): T = {[t]G : 0 <= t < L}, L = 8.
Descent uses ONLY strict height decreases and membership in T.  Scalar
effects are tracked along the path and used only to reconstruct the
candidate scalar, which is verified by an independent scalar multiplication.

Metrics per height/curve:
  * fraction of directed edges that strictly descend; local-minimum fraction
    and steepest-descent greedy basins (with T absorbing);
  * fraction of vertices from which a strictly descending path reaches T;
  * greedy trapped fraction and random-descending-walk trap probability;
  * descending-reachable set size, numbers of descending paths (capped);
  * depth-first bounded-branching search with a work cap: verified recovery
    fraction s, examined vertices per attempt E, and E/s.

Controls:
  * random reassignment of the same height multiset across vertices
    (preserves ties and graph), many permutations, z-scores / percentiles;
  * positive planted-height control h(v)=directed graph distance(v,T).

No full graph is used by the search itself; full-orbit enumeration and
bitsets are diagnostic only.  No ECDLP speedup or O(n^(1/3)) claim is made.
"""

from __future__ import annotations

import math
import random
import statistics
import sys
import time
from collections import Counter, deque

SEED = 20261215
L = 8                      # |terminal set|
CAP_PATHS = 10**18         # saturation for descending path counts
DFS_CAP = 512              # vertex-expansion cap for one search attempt

# name, p, a, b, n, G (affine, order n) -- public fixtures already in workspace
FIXTURES = [
    ("T101",   101,   59,   6,    107,   (78, 4)),
    ("T211",   211,   166,  158,  227,   (155, 121)),
    ("T1009",  1009,  1,    14,   1013,  (0, 425)),
    ("T2003",  2003,  896,  1219, 2039,  (1, 46)),
    ("T3001",  3001,  1159, 1467, 3019,  (1, 714)),
    ("T4001",  4001,  2763, 1486, 3917,  (3, 1329)),
    ("T8009",  8009,  5261, 6208, 7963,  (5320, 2450)),
    ("T16001", 16001, 14820, 1030, 16193, (8432, 280)),
]

MOVE_NAMES = ["+G", "-G", "2P", "-P"]
INF = 10**9


# ---------------------------------------------------------------------------
# Elliptic-curve arithmetic and fixtures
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
    """Independent double-and-add scalar multiplication."""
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
    assert len(set(pts)) == n, "orbit does not have order n"
    assert ec_add(pts[-1], G, p, a) is None, "G has order != n"
    return pts


def verify_moves(pts, p, a, G, n):
    """Check every point-level move equals the scalar-index move."""
    Gneg = ec_neg(G, p)
    checks = 0
    # all vertices for n <= 4001, deterministic sample for the two larger ones
    ks = range(n) if n <= 4001 else sorted(set(
        list(range(0, 64)) + [(i * 7919) % n for i in range(128)]
    ))
    for k in ks:
        P = pts[k]
        assert ec_add(P, G, p, a) == pts[(k + 1) % n]
        assert ec_add(P, Gneg, p, a) == pts[(k - 1) % n]
        assert ec_add(P, P, p, a) == pts[(2 * k) % n]
        assert ec_neg(P, p) == pts[(-k) % n]
        checks += 4
    return checks


# ---------------------------------------------------------------------------
# Height functions (integer arithmetic on canonical affine representatives)
# ---------------------------------------------------------------------------
def euc_steps(a, b):
    """Number of Euclidean divisions until remainder zero (0 if b==0)."""
    s = 0
    while b:
        a, b = b, a % b
        s += 1
    return s


def cf_stats(p, x):
    """(max partial quotient, bit length of largest proper convergent
    denominator) for the simple continued fraction of p/x, x>0."""
    if x == 0:
        return 0, 0
    a, b = p, x
    maxq = 0
    km2, km1 = 1, 0            # k_{-2}, k_{-1}
    max_proper = 1
    while b:
        q = a // b
        a, b = b, a % b
        if q > maxq:
            maxq = q
        k = q * km1 + km2
        km2, km1 = km1, k
        if k < x and k > max_proper:
            max_proper = k
    return maxq, max_proper.bit_length()


def dist_pow2(x):
    """Distance of x to {0,1,2,4,8,...}."""
    if x == 0:
        return 0
    powers = [0]
    q = 1
    while q <= 2 * x:
        powers.append(q)
        q <<= 1
    return min(abs(x - q) for q in powers)


def binary_runs(x):
    if x == 0:
        return 0, 0
    s = bin(x)[2:]
    runs = 1 + sum(1 for i in range(1, len(s)) if s[i] != s[i - 1])
    maxrun = 0
    cur = 0
    for ch in s:
        if ch == "1":
            cur += 1
            if cur > maxrun:
                maxrun = cur
        else:
            cur = 0
    return runs, maxrun


HEIGHT_NAMES = [
    "euc_len", "euc_len_xy", "cf_max_quot", "conv_bits",
    "gcd_xy", "gcd_x_pm1", "gcd_xpy_pm1",
    "dist_sq", "dist_pow2", "sdist_mod16",
    "bit_runs", "max_one_run", "popcount",
]
HEIGHT_CATEGORY = {
    "euc_len": "Euclidean length of (p,x)",
    "euc_len_xy": "Euclidean length of (max(x,y),min(x,y))",
    "cf_max_quot": "max partial quotient of p/x",
    "conv_bits": "bit length of largest proper convergent denominator of p/x",
    "gcd_xy": "gcd(x,y)",
    "gcd_x_pm1": "gcd(x,p-1)",
    "gcd_xpy_pm1": "gcd(x+y,p-1)",
    "dist_sq": "distance from x to nearest square",
    "dist_pow2": "distance from x to {0,1,2,4,8,...}",
    "sdist_mod16": "signed distance from x to nearest multiple of 16",
    "bit_runs": "number of binary runs of x",
    "max_one_run": "longest binary run of ones in x",
    "popcount": "binary Hamming weight of x",
}


def point_heights(P, p):
    """Vector of all 13 integer heights for point P (None=O -> all 0)."""
    if P is None:
        return [0] * len(HEIGHT_NAMES)
    x, y = P
    mq, cb = cf_stats(p, x)
    m = math.isqrt(x)
    ds = min(x - m * m, (m + 1) * (m + 1) - x)
    dp = dist_pow2(x)
    r = x % 16
    sm = r if r <= 7 else r - 16
    runs, maxrun = binary_runs(x)
    return [
        euc_steps(p, x),
        euc_steps(max(x, y), min(x, y)),
        mq,
        cb,
        math.gcd(x, y),
        math.gcd(x, p - 1),
        math.gcd(x + y, p - 1),
        ds,
        dp,
        sm,
        runs,
        maxrun,
        x.bit_count(),
    ]


def build_heights(pts, p):
    rows = [point_heights(P, p) for P in pts]
    return [[rows[v][j] for v in range(len(pts))] for j in range(len(HEIGHT_NAMES))]


# ---------------------------------------------------------------------------
# Graph diagnostics
# ---------------------------------------------------------------------------
def build_neighbors(n):
    return [((k + 1) % n, (k - 1) % n, (2 * k) % n, (-k) % n) for k in range(n)]


def terminal_distances(n, nb, T):
    """Directed shortest-path distance from every vertex to T (BFS on the
    reverse graph; incoming edges u -> v satisfy move(u)=v)."""
    inv2 = (n + 1) // 2
    dist = [-1] * n
    dq = deque()
    for t in T:
        dist[t] = 0
        dq.append(t)
    while dq:
        v = dq.popleft()
        dv = dist[v] + 1
        for u in ((v - 1) % n, (v + 1) % n, (v * inv2) % n, (-v) % n):
            if dist[u] < 0:
                dist[u] = dv
                dq.append(u)
    assert all(d >= 0 for d in dist), "graph not reaching T"
    return dist


def analyze(h, nb, isT, n):
    """Exact landscape, reachability and path metrics for one height array."""
    r = 4
    lower = [None] * n
    desc_edges = 0
    lm_count = 0
    for v in range(n):
        hv = h[v]
        nv = nb[v]
        lv = []
        for m in range(r):
            if h[nv[m]] < hv:
                lv.append(m)
        lv = tuple(lv)
        lower[v] = lv
        desc_edges += len(lv)
        if not lv:
            lm_count += 1
    desc_edge_frac = desc_edges / (r * n)
    lm_frac = lm_count / n

    order = sorted(range(n), key=h.__getitem__)

    # Greedy steepest descent with absorbing terminals T.
    dest = [0] * n
    gdepth = [0] * n
    for v in order:
        if isT[v]:
            dest[v] = v
        else:
            lv = lower[v]
            if lv:
                # lowest neighbour; ties broken by fixed public move order
                best_m = lv[0]
                best_h = h[nb[v][best_m]]
                for m in lv[1:]:
                    hu = h[nb[v][m]]
                    if hu < best_h:
                        best_h = hu
                        best_m = m
                u = nb[v][best_m]
                dest[v] = dest[u]
                gdepth[v] = gdepth[u] + 1
            else:
                dest[v] = v
                gdepth[v] = 0
    basin_counter = Counter(dest)
    trapped_basins = {d: c for d, c in basin_counter.items() if not isT[d]}
    greedy_success_count = sum(c for d, c in basin_counter.items() if isT[d])
    greedy_trapped_frac = 1.0 - greedy_success_count / n
    max_basin_frac = max(basin_counter.values()) / n
    max_trapped_basin_frac = (max(trapped_basins.values()) / n) if trapped_basins else 0.0
    greedy_work_mean = sum(gdepth) / n
    greedy_work_median = statistics.median(gdepth)

    # Descending DAG DP (T absorbing; ascending height order).
    T_mask = 0
    for t in range(n):
        if isT[t]:
            T_mask |= 1 << t
    Rbits = [0] * n
    dd = [INF] * n
    cntAll = [0] * n
    cntT = [0] * n
    pT = [0.0] * n        # probability uniform random descending walk hits T
    for v in order:
        if isT[v]:
            Rbits[v] = 1 << v
            dd[v] = 0
            cntAll[v] = 1
            cntT[v] = 1
            pT[v] = 1.0
        else:
            lv = lower[v]
            bits = 1 << v
            d = INF
            ca = 0
            ct = 0
            pv = 0.0
            for m in lv:
                u = nb[v][m]
                bits |= Rbits[u]
                du = dd[u] + 1
                if du < d:
                    d = du
                ca += cntAll[u]
                if ca > CAP_PATHS:
                    ca = CAP_PATHS
                ct += cntT[u]
                if ct > CAP_PATHS:
                    ct = CAP_PATHS
                pv += pT[u]
            Rbits[v] = bits
            dd[v] = d
            if lv:
                cntAll[v] = ca
                cntT[v] = ct
                pT[v] = pv / len(lv)
            else:
                cntAll[v] = 1
                cntT[v] = 0
                pT[v] = 0.0

    rsizes = [Rbits[v].bit_count() for v in range(n)]
    reach_flags = [dd[v] < INF for v in range(n)]
    reach_count = sum(reach_flags)
    # consistency of independent reachability characterizations
    assert reach_count == sum(1 for v in range(n) if (Rbits[v] & T_mask) != 0)
    assert reach_count == sum(1 for v in range(n) if cntT[v] > 0)
    finite_dd = [dd[v] for v in range(n) if dd[v] < INF]
    randwalk_trap_frac = 1.0 - sum(pT) / n

    log2_all = [math.log2(c) for c in cntAll]
    log2_T1 = [math.log2(c + 1) for c in cntT]
    reach_logT = [math.log2(cntT[v]) for v in range(n) if cntT[v] > 0]

    m = {
        "desc_edge_frac": desc_edge_frac,
        "lm_count": lm_count,
        "lm_frac": lm_frac,
        "greedy_success_frac": greedy_success_count / n,
        "greedy_trapped_frac": greedy_trapped_frac,
        "greedy_work_mean": greedy_work_mean,
        "greedy_work_median": greedy_work_median,
        "n_basins": len(basin_counter),
        "n_trapped_basins": len(trapped_basins),
        "max_basin_frac": max_basin_frac,
        "max_trapped_basin_frac": max_trapped_basin_frac,
        "reach_T_count": reach_count,
        "reach_T_frac": reach_count / n,
        "desc_dist_mean": sum(finite_dd) / len(finite_dd),
        "desc_dist_median": statistics.median(finite_dd),
        "desc_dist_max": max(finite_dd),
        "r_size_mean": sum(rsizes) / n,
        "r_size_median": statistics.median(rsizes),
        "r_size_max": max(rsizes),
        "r_size_mean_frac": sum(rsizes) / (n * n),
        "randwalk_trap_frac": randwalk_trap_frac,
        "log2_cntAll_mean": sum(log2_all) / n,
        "log2_cntAll_median": statistics.median(log2_all),
        "log2_cntAll_max": max(log2_all),
        "log2_cntT_mean_all": sum(log2_T1) / n,
        "log2_cntT_median_reach": statistics.median(reach_logT),
        "log2_cntT_max": max(reach_logT),
    }
    return m, lower


# replaced per-curve before analyze calls (avoids passing another argument)
T_set_check = set()


def descending_dfs(start, h, nb, lower, isT, n, cap=DFS_CAP):
    """Depth-first search following ONLY strict height decreases, expanding
    lower neighbours in fixed public move order.  T membership stops search.
    Tracks cumulative affine scalar effect k_cur = a*k_start + b (mod n).
    Returns (success, candidate_k_start, examined, cap_hit, terminal_vertex)."""
    if isT[start]:
        return True, start, 0, False, start
    visited = {start}
    # frame: [v, a, b, lower_moves, next_index]
    stack = [[start, 1, 0, lower[start], 0]]
    examined = 1
    while stack:
        fr = stack[-1]
        v, a, b, moves, idx = fr
        if idx >= len(moves):
            stack.pop()
            continue
        m = moves[idx]
        fr[4] = idx + 1
        u = nb[v][m]
        if u in visited:
            continue
        if m == 0:              # +G
            na, nb_ = a, (b + 1) % n
        elif m == 1:            # -G
            na, nb_ = a, (b - 1) % n
        elif m == 2:            # 2P
            na, nb_ = (2 * a) % n, (2 * b) % n
        else:                   # -P
            na, nb_ = (-a) % n, (-b) % n
        if isT[u]:
            # terminal vertex u = [u]G, u in 0..L-1, so scalar is u
            inva = pow(na, -1, n)
            cand = (inva * (u - nb_)) % n
            return True, cand, examined, False, u
        visited.add(u)
        if examined >= cap:
            return False, None, examined, True, None
        examined += 1
        stack.append([u, na, nb_, lower[u], 0])
    return False, None, examined, False, None


def run_dfs_all_starts(h, nb, lower, isT, pts, start_list, p, a, G, n,
                       true_scalar=None, verify_all=True):
    """Run descending_dfs from each start; verify every recovered scalar with
    independent ec_mul.  Returns aggregate statistics and a list of successes."""
    success = 0
    verified = 0
    cap_hits = 0
    total_exam = 0
    exam_list = []
    failures = 0
    for idx in start_list:
        ok, cand, examined, cap_hit, term = descending_dfs(idx, h, nb, lower, isT, n)
        total_exam += examined
        exam_list.append(examined)
        if cap_hit:
            cap_hits += 1
        if ok:
            success += 1
            if verify_all:
                Q = pts[idx]
                assert ec_mul(cand, G, p, a) == Q, "recovery verification failed"
                if true_scalar is not None:
                    assert cand == true_scalar[idx], "recovered wrong scalar"
                verified += 1
        else:
            failures += 1
    N = len(start_list)
    mean_exam = total_exam / N
    s = success / N
    return {
        "N": N,
        "success": success,
        "success_frac": s,
        "verified": verified,
        "failures": failures,
        "cap_hits": cap_hits,
        "exam_mean": mean_exam,
        "exam_median": statistics.median(exam_list),
        "exam_max": max(exam_list),
        "exam_per_success": (mean_exam / s) if s > 0 else float("inf"),
    }


# ---------------------------------------------------------------------------
# Output helpers
# ---------------------------------------------------------------------------
def fmt(x, nd=4):
    if isinstance(x, int):
        return str(x)
    return f"{x:.{nd}f}"


def zcell(obs, arr, nd=4, pct=False):
    """obs / mean+-sd (z) string; arr = list of control values."""
    mu = statistics.mean(arr)
    sd = statistics.stdev(arr) if len(arr) > 1 else 0.0
    z = (obs - mu) / sd if sd > 0 else (0.0 if obs == mu else float("inf"))
    if pct:
        return f"{obs*100:.2f}/{mu*100:.2f}({z:+.2f})"
    return f"{obs:.{nd}f}/{mu:.{nd}f}({z:+.2f})"


def zscore(obs, arr):
    mu = statistics.mean(arr)
    sd = statistics.stdev(arr) if len(arr) > 1 else 0.0
    if sd == 0:
        return 0.0 if obs == mu else (float("inf") if obs > mu else -float("inf"))
    return (obs - mu) / sd


def control_count(n):
    if n <= 250:
        return 80
    if n <= 1100:
        return 60
    if n <= 2100:
        return 50
    if n <= 3100:
        return 40
    if n <= 4000:
        return 36
    if n <= 8000:
        return 24
    return 14


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    global T_set_check
    t_global = time.time()
    out = []
    def P(s=""):
        out.append(s)
        print(s)

    P("ARITHMETIC DESCENT WITH BOUNDED BRANCHING -- TOY DIAGNOSTIC")
    P("=" * 78)
    P(f"seed={SEED}  L={L}  DFS_CAP={DFS_CAP}  path_count_cap={CAP_PATHS}")
    P(f"python={sys.version.split()[0]}")
    P("Moves: " + ", ".join(MOVE_NAMES) +
      "   (scalar maps k+1, k-1, 2k, -k mod n)")
    P("Terminal set: T = {[t]G : 0 <= t < L} (known small scalars).")
    P("Heights: 13 public integer-arithmetic functions of canonical (x,y); O->0.")
    P()

    # ---------------- heights definition table on T1009 -------------------
    # (built inside curve loop; definition table printed once using T1009)
    # We first collect all curve data below.

    curves = []
    for (name, p, a, b, n, G) in FIXTURES:
        pts = build_orbit(p, a, n, G)
        nb = build_neighbors(n)
        T = list(range(L))
        isT = [False] * n
        for t in T:
            isT[t] = True
        T_set_check = set(T)
        gdist = terminal_distances(n, nb, T)
        checks = verify_moves(pts, p, a, G, n)
        # terminal points check
        for t in T:
            assert pts[t] == ec_mul(t, G, p, a)
        hs = build_heights(pts, p)
        curves.append({
            "name": name, "p": p, "a": a, "b": b, "n": n, "G": G,
            "pts": pts, "nb": nb, "T": T, "isT": isT, "gdist": gdist,
            "checks": checks, "hs": hs,
        })

    P("1. FIXTURES, GROUP LAW / SCALAR-EFFECT VERIFICATION, GRAPH EXPANSION")
    P("-" * 78)
    P(f"{'curve':7} {'p':>6} {'a':>6} {'b':>6} {'n':>6} {'ceil(log2 n)':>12} "
      f"{'sqrt(n)':>8} {'n^(1/3)':>8}")
    for c in curves:
        n = c["n"]
        P(f"{c['name']:7} {c['p']:6d} {c['a']:6d} {c['b']:6d} {n:6d} "
          f"{math.ceil(math.log2(n)):12d} {math.sqrt(n):8.2f} {n ** (1/3):8.2f}")
    P()
    P("Point-level move identities verified (all vertices for n<=4001, sample "
      "for larger):")
    for c in curves:
        P(f"  {c['name']:7} n={c['n']:6d}  {c['checks']:7d} identity checks passed "
          f"(+G,-G,2P,-P vs k+1,k-1,2k,-k; independent ec_mul on T)")
    P()
    P("Directed graph distance to T (graph-only, independent of height; "
      "planted height control):")
    P(f"{'curve':7} {'mean':>7} {'median':>7} {'max':>4}  distance histogram (d:count)")
    for c in curves:
        d = c["gdist"]
        hist = Counter(d)
        hs_ = " ".join(f"{k}:{hist[k]}" for k in sorted(hist))
        P(f"{c['name']:7} {sum(d)/len(d):7.2f} {statistics.median(d):7.1f} {max(d):4d}  {hs_}")
    P()

    # heights definition/tie table on T1009
    P("2. HEIGHT DEFINITIONS AND VALUE MULTIPLICITY (on T1009, n=1013; O->0)")
    P("-" * 78)
    P(f"{'height':14} {'category/definition':58} {'distinct':>8} {'maxmult%':>8}")
    c1009 = next(c for c in curves if c["name"] == "T1009")
    for j, hname in enumerate(HEIGHT_NAMES):
        h = c1009["hs"][j]
        cnt = Counter(h)
        mult = max(cnt.values()) / len(h) * 100
        P(f"{hname:14} {HEIGHT_CATEGORY[hname]:58} {len(cnt):8d} {mult:8.2f}")
    P()

    # ---------------- main per-curve evaluation ---------------------------
    metric_keys = [
        "desc_edge_frac", "lm_frac", "reach_T_frac", "greedy_trapped_frac",
        "randwalk_trap_frac", "r_size_mean", "r_size_median",
        "log2_cntAll_median", "log2_cntT_mean_all", "log2_cntT_median_reach",
        "greedy_work_mean", "max_basin_frac", "max_trapped_basin_frac",
        "greedy_success_frac", "desc_dist_mean",
    ]
    all_rows = []   # for aggregate: (curve, height, obs, nullmean, nullsd, z per key)
    dfs_rows = []
    planted_rows = []

    P("3. PER-CURVE RESULTS: OBSERVED ARITHMETIC HEIGHTS vs RANDOM REASSIGNED "
      "HEIGHTS")
    P("-" * 78)
    P("Each cell: observed / null_mean (z); null = permutations of the SAME")
    P("height multiset across vertices.  descE=strict-descending edge fraction;")
    P("lm=local-minimum fraction; reachT=frac with a strictly descending path to T;")
    P("grTrap=greedy trapped fraction (T absorbing); rwTrap=random descending walk")
    P("trap probability; Rmean=mean descending-reachable set size;")
    P("logP=median log2(#descending paths to a local minimum/T, capped 1e18).")
    P("DFS: all-start depth-first descending search, cap=%d; verified recoveries" % DFS_CAP)
    P("checked with independent [cand]G=Q.")
    P()

    for c in curves:
        name, n = c["name"], c["n"]
        nb, isT, gdist, hs, pts = c["nb"], c["isT"], c["gdist"], c["hs"], c["pts"]
        p, a, G = c["p"], c["a"], c["G"]
        C = control_count(n)
        starts = list(range(n))
        true_scalar = list(range(n))
        P(f"### {name}  n={n}  b={math.ceil(math.log2(n))}  L={L}  "
          f"controls={C}  DFS_CAP={DFS_CAP}")

        # Planted positive control h = directed graph distance to T.
        m_pl, lower_pl = analyze(gdist, nb, isT, n)
        dfs_pl = run_dfs_all_starts(gdist, nb, lower_pl, isT, pts, starts, p, a, G, n,
                                    true_scalar=true_scalar, verify_all=True)
        # exact positive-control assertions
        assert m_pl["lm_count"] == L, "planted local minima != L"
        assert m_pl["greedy_trapped_frac"] == 0.0
        assert m_pl["reach_T_count"] == n
        assert m_pl["randwalk_trap_frac"] == 0.0
        assert dfs_pl["success"] == n and dfs_pl["verified"] == n and dfs_pl["cap_hits"] == 0
        assert abs(m_pl["desc_dist_mean"] - sum(gdist) / n) < 1e-12
        planted_rows.append((name, m_pl, dfs_pl))

        for j, hname in enumerate(HEIGHT_NAMES):
            h = hs[j]
            m_obs, lower_obs = analyze(h, nb, isT, n)
            dfs_obs = run_dfs_all_starts(h, nb, lower_obs, isT, pts, starts, p, a, G, n,
                                         true_scalar=true_scalar, verify_all=True)
            if dfs_obs["cap_hits"] == 0:
                assert dfs_obs["success"] == m_obs["reach_T_count"], (
                    f"DFS reach mismatch {name} {hname}")

            # random reassigned-height controls (deterministic seed)
            name_code = sum((i + 1) * ord(ch) for i, ch in enumerate(name))
            rng = random.Random((SEED * 1000003) ^ (name_code * 7919) ^ (j * 9176 + n))
            control_metrics = {k: [] for k in metric_keys}
            dfs_null = None
            for ci in range(C):
                hc = h.copy()
                rng.shuffle(hc)
                mc, lower_c = analyze(hc, nb, isT, n)
                for k in metric_keys:
                    control_metrics[k].append(mc[k])
                if ci == 0:
                    # actual DFS on one random reassignment for search-work control
                    dfs_null = run_dfs_all_starts(hc, nb, lower_c, isT, pts, starts,
                                                  p, a, G, n,
                                                  true_scalar=true_scalar, verify_all=False)
            zs = {k: zscore(m_obs[k], control_metrics[k]) for k in metric_keys}
            all_rows.append({
                "curve": name, "n": n, "height": hname, "obs": m_obs,
                "null": {k: (statistics.mean(control_metrics[k]),
                             statistics.stdev(control_metrics[k]))
                         for k in metric_keys},
                "z": zs,
            })
            dfs_rows.append({
                "curve": name, "n": n, "height": hname,
                "dfs": dfs_obs, "dfs_null": dfs_null,
                "reach_null_mean": statistics.mean(control_metrics["reach_T_frac"]),
                "E_over_s_null_proxy": (statistics.mean(control_metrics["r_size_mean"]) /
                                        statistics.mean(control_metrics["reach_T_frac"])
                                        if statistics.mean(control_metrics["reach_T_frac"]) > 0
                                        else float("inf")),
            })

            P(f"{hname:13} descE {zcell(m_obs['desc_edge_frac'], control_metrics['desc_edge_frac'])}"
              f"  lm {zcell(m_obs['lm_frac'], control_metrics['lm_frac'])} [#{m_obs['lm_count']}]"
              f"  reachT {zcell(m_obs['reach_T_frac'], control_metrics['reach_T_frac'], pct=True)}"
              f" [cnt {m_obs['reach_T_count']:5d} vs {statistics.mean(control_metrics['reach_T_frac'])*n:6.1f}]")
            P(f"{'':13} grTrap {zcell(m_obs['greedy_trapped_frac'], control_metrics['greedy_trapped_frac'])}"
              f"  rwTrap {zcell(m_obs['randwalk_trap_frac'], control_metrics['randwalk_trap_frac'])}"
              f"  Rmean {zcell(m_obs['r_size_mean'], control_metrics['r_size_mean'], nd=2)}"
              f"  logP {zcell(m_obs['log2_cntAll_median'], control_metrics['log2_cntAll_median'], nd=2)}")
            P(f"{'':13} basins trapped={m_obs['n_trapped_basins']}/{m_obs['n_basins']} "
              f"maxBasin% {m_obs['max_basin_frac']*100:.2f}/{statistics.mean(control_metrics['max_basin_frac'])*100:.2f}"
              f" maxTrapBasin% {m_obs['max_trapped_basin_frac']*100:.2f}/{statistics.mean(control_metrics['max_trapped_basin_frac'])*100:.2f}"
              f" descDist(mean/med/max) {m_obs['desc_dist_mean']:.2f}/{m_obs['desc_dist_median']:.1f}/{m_obs['desc_dist_max']} "
              f"(null mean {statistics.mean(control_metrics['desc_dist_mean']):.2f})"
              f" TpathLog {m_obs['log2_cntT_mean_all']:.2f}/{statistics.mean(control_metrics['log2_cntT_mean_all']):.2f}")
            # Search row
            P(f"{'':13} greedyWork={m_obs['greedy_work_mean']:.2f} (null {statistics.mean(control_metrics['greedy_work_mean']):.2f}) "
              f"DFS s={dfs_obs['success_frac']*100:6.2f}% "
              f"(verified {dfs_obs['verified']}/{dfs_obs['success']}, "
              f"capHits {dfs_obs['cap_hits']}) "
              f"E={dfs_obs['exam_mean']:.2f} E/s={dfs_obs['exam_per_success']:.1f} | "
              f"oneDraw nullDFS s={dfs_null['success_frac']*100:6.2f}% E={dfs_null['exam_mean']:.2f} "
              f"E/s={dfs_null['exam_per_success']:.1f} (proxy {dfs_rows[-1]['E_over_s_null_proxy']:.1f})")
        # planted control lines
        P(f"  [planted h=dist(v,T)] descE={m_pl['desc_edge_frac']:.4f} "
          f"lm={m_pl['lm_count']}/{n} ({m_pl['lm_frac']*100:.2f}%) "
          f"reachT=100.00% greedyTrap={m_pl['greedy_trapped_frac']:.3f} "
          f"rwTrap={m_pl['randwalk_trap_frac']:.3f} Rmean={m_pl['r_size_mean']:.2f} "
          f"DFS s={dfs_pl['success_frac']*100:.2f}% verified={dfs_pl['verified']}/{n} "
          f"E={dfs_pl['exam_mean']:.2f} E/s={dfs_pl['exam_per_success']:.2f}")
        P()

    # ---------------- aggregate summary -----------------------------------
    P("4. AGGREGATE OVER CURVES AND HEIGHTS")
    P("-" * 78)
    P("For each metric and height family: median z over curves (range), and")
    P("number of curves with z>+2 (observed exceeds random reassignment) / z<-2.")
    P("z is vs the same-multiset permutation null.")
    agg_keys = [
        "desc_edge_frac", "lm_frac", "reach_T_frac", "greedy_trapped_frac",
        "randwalk_trap_frac", "r_size_mean", "r_size_median",
        "log2_cntAll_median", "log2_cntT_mean_all", "log2_cntT_median_reach",
        "greedy_work_mean", "max_basin_frac", "max_trapped_basin_frac",
    ]
    n_curves = len(curves)
    def znum(z):
        return f"{z:8.2f}" if math.isfinite(z) else "     n/a"

    P(f"{'height':13} {'metric':24} {'medianZ':>8} {'minZ':>8} {'maxZ':>8} {'#>+2':>5} {'#<-2':>5} {'#nonfin':>7}")
    for hname in HEIGHT_NAMES:
        rows_h = [r for r in all_rows if r["height"] == hname]
        for k in agg_keys:
            zs = [r["z"][k] for r in rows_h]
            fin = [z for z in zs if math.isfinite(z)]
            pos = sum(1 for z in zs if z > 2)
            neg = sum(1 for z in zs if z < -2)
            nonfin = len(zs) - len(fin)
            med = statistics.median(fin) if fin else float("nan")
            lo = min(fin) if fin else float("nan")
            hi = max(fin) if fin else float("nan")
            P(f"{hname:13} {k:24} {znum(med)} {znum(lo)} {znum(hi)} {pos:5d} {neg:5d} {nonfin:7d}")
        P()

    P("Summary over the %d heights x %d curves = %d observed tests per metric:" %
      (len(HEIGHT_NAMES), n_curves, len(HEIGHT_NAMES) * n_curves))
    P("(median/range over finite z; nonfinite z = zero-variance null with observed != null)")
    for k in ["desc_edge_frac", "lm_frac", "reach_T_frac", "greedy_trapped_frac",
              "randwalk_trap_frac", "r_size_mean", "log2_cntT_mean_all",
              "max_trapped_basin_frac"]:
        zs = [r["z"][k] for r in all_rows]
        fin = [z for z in zs if math.isfinite(z)]
        pos = sum(1 for z in zs if z > 2)
        neg = sum(1 for z in zs if z < -2)
        nonfin = len(zs) - len(fin)
        med = statistics.median(fin) if fin else float("nan")
        lo = min(fin) if fin else float("nan")
        hi = max(fin) if fin else float("nan")
        P(f"  {k:24} medianZ={med:+6.2f}  range=[{lo:+6.2f},{hi:+6.2f}]  "
          f"#z>+2={pos:3d}  #z<-2={neg:3d}  #nonfinite={nonfin}")

    P()
    P("5. TERMINAL-REACH ENRICHMENT AND SEARCH COST")
    P("-" * 78)
    P("reachT_count observed vs null mean for every height/curve; ratio obs/null")
    P("and z.  (A useful descent would show reachT_count >> L and >> null.)")
    ratios = []
    for r in all_rows:
        obs_cnt = r["obs"]["reach_T_count"]
        null_cnt = r["null"]["reach_T_frac"][0] * r["n"]
        ratio = obs_cnt / null_cnt if null_cnt > 0 else float("inf")
        ratios.append((ratio, obs_cnt / L, r["z"]["reach_T_frac"], r["curve"], r["height"],
                       obs_cnt, null_cnt))
    ratios.sort(reverse=True)
    P("largest 15 observed/null reachT ratios among %d tests:" % len(ratios))
    for (ratio, overL, z, cname, hname, obs_cnt, null_cnt) in ratios[:15]:
        P(f"  {cname:7} {hname:13} count={obs_cnt:5d} (={overL:5.2f}*L)  null={null_cnt:6.1f}  "
          f"ratio={ratio:5.2f}  z={z:+.2f}")
    P("smallest 5 ratios:")
    for (ratio, overL, z, cname, hname, obs_cnt, null_cnt) in ratios[-5:]:
        P(f"  {cname:7} {hname:13} count={obs_cnt:5d} (={overL:5.2f}*L)  null={null_cnt:6.1f}  "
          f"ratio={ratio:5.2f}  z={z:+.2f}")
    P()
    P("Observed reachT_count distribution: " +
      str(Counter(r["obs"]["reach_T_count"] for r in all_rows).most_common(12)))
    P("Null reachT_count (rounded mean) range: " +
      f"{min(r['null']['reach_T_frac'][0]*r['n'] for r in all_rows):.1f} .. "
      f"{max(r['null']['reach_T_frac'][0]*r['n'] for r in all_rows):.1f}")
    P("L = %d" % L)
    P()

    # DFS vs cost scaling
    P("DFS search work (all-start simulation; attempts = uniform random starts;")
    P("E = mean examined nonterminal vertices per attempt; s = verified fraction;")
    P("E/s = mean examined vertices per recovered scalar; height cost factor r*D")
    P("not included in E).")
    P(f"{'curve':7} {'n':>6} {'height':13} {'DFS_s%':>7} {'E':>7} {'E/s':>9} "
      f"{'null_s%':>8} {'null_E':>7} {'null_E/s':>9} {'sqrt(n)':>8}")
    for dr in dfs_rows:
        # print representative heights to keep output compact: euc_len, dist_sq,
        # bit_runs, plus any with s > 2*null s (none expected)
        if dr["height"] not in ("euc_len", "euc_len_xy", "conv_bits", "gcd_xy",
                                "dist_sq", "dist_pow2", "bit_runs", "popcount"):
            continue
        d = dr["dfs"]
        dn = dr["dfs_null"]
        P(f"{dr['curve']:7} {dr['n']:6d} {dr['height']:13} {d['success_frac']*100:7.2f} "
          f"{d['exam_mean']:7.2f} {d['exam_per_success']:9.1f} "
          f"{dn['success_frac']*100:8.2f} {dn['exam_mean']:7.2f} "
          f"{dn['exam_per_success']:9.1f} {math.sqrt(dr['n']):8.2f}")
    P()
    P("Planted positive control (h = directed graph distance to T):")
    P(f"{'curve':7} {'n':>6} {'s%':>7} {'verified':>12} {'E':>7} {'E/s':>8} {'sqrt(n)':>8}")
    for (cname, mp, dp) in planted_rows:
        n_ = next(c["n"] for c in curves if c["name"] == cname)
        P(f"{cname:7} {n_:6d} {dp['success_frac']*100:7.2f} "
          f"{str(dp['verified'])+'/'+str(n_):>12} {dp['exam_mean']:7.2f} "
          f"{dp['exam_per_success']:8.2f} {math.sqrt(n_):8.2f}")
    P()

    # positive control z-like contrast
    P("Planted-control metrics vs arithmetic/random ranges (all curves):")
    P(f"  planted lm_frac: {min(r[1]['lm_frac'] for r in planted_rows)*100:.2f}% .. "
      f"{max(r[1]['lm_frac'] for r in planted_rows)*100:.2f}%  (random-null ranges "
      f"{min(r['null']['lm_frac'][0] for r in all_rows)*100:.1f}% .. "
      f"{max(r['null']['lm_frac'][0] for r in all_rows)*100:.1f}%)")
    P(f"  planted reachT_frac: 1.0000 on all curves (observed arithmetic max "
      f"{max(r['obs']['reach_T_frac'] for r in all_rows):.4f})")
    P(f"  planted greedy/rw trap: 0/0 on all curves (observed arithmetic min "
      f"greedyTrap {min(r['obs']['greedy_trapped_frac'] for r in all_rows):.4f}, "
      f"min rwTrap {min(r['obs']['randwalk_trap_frac'] for r in all_rows):.4f})")
    P(f"  planted DFS s=1, verified n/n all curves; E/s range "
      f"{min(dp['exam_per_success'] for _,_,dp in planted_rows):.2f} .. "
      f"{max(dp['exam_per_success'] for _,_,dp in planted_rows):.2f}")
    P()

    P("6. CHECKS / ASSERTIONS")
    P("-" * 78)
    P("All assertions passed:")
    P("  * every fixture orbit has exact size n and [n]G=O; terminal points match;")
    P("  * point-level +G,-G,2P,-P equals scalar maps k+1,k-1,2k,-k on all/sampled vertices;")
    P("  * reachability via bitsets, descending distance and path counts agree;")
    P("  * DFS success count equals reach_T_count when cap not hit; every")
    P("    recovered scalar checked by independent ec_mul(k,G)==Q and equals")
    P("    the true start scalar in the all-start simulation;")
    P("  * planted height has exactly L local minima, reach 1, zero traps, DFS")
    P("    recovers and verifies all n scalars on every curve.")
    P(f"Total runtime: {time.time()-t_global:.2f} s")
    P("=" * 78)

    return "\n".join(out) + "\n"


if __name__ == "__main__":
    txt = main()
    with open("arithmetic_descent_output.txt", "w", encoding="utf-8") as f:
        f.write(txt)
