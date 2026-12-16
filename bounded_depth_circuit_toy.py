#!/usr/bin/env python3
"""
Idea 17: exact tiny synthesis/truth-table tests for bounded-depth circuits
computing scalar predicates / target predicates from point coordinates.

Deterministic, stdlib (+ optional scipy HiGHS MILP for exact set cover; a
pure-Python exact branch-and-bound fallback is included and cross-checks are
reported).  No O(n^(1/3)) / ECDLP algorithm claim is made.

Models
------
Model P (point -> predicate): inputs are the 2B bits of affine coordinates
(x(P), y(P)) of P=[k]G, k=1..n-1.  Predicates: scalar bits (k>>j)&1,
balanced prefix [k < (n+1)//2], target equality [P=G].  The zero-extension
sets the function to 0 on all bit strings not encoding an affine point of
<G>; promise-only quantities only require correctness on the n-1 valid points.

Model S (verification / target predicate): inputs are the b bits of scalar s
(0<=s<2^b) and the 2B coordinate bits of Q; output 1 iff 1<=s<=n-1 and
Q=[s]G (zero-extension).  This is the graph-of-scalar-multiplication predicate.

Exact quantities computed for each predicate (m=2B <= 8):
  * DNF size / CNF size (depth-2 AND/OR with negated literals, zero-extension):
    exact minimum set cover by monochromatic subcubes / prime implicants.
  * decision-tree depth (zero-extension total, and promise-only).
  * De Morgan formula leaf size on the promise set (off-promise don't-care):
    exact DP over all 2^(n-1) Boolean functions on the valid point set.
  * F2 multilinear promise degree (exact linear algebra) and zero-extended
    ANF degree / ANF sparsity.
  * XOR-AND depth-2 size: exact min up to 4 terms via meet-in-the-middle for
    m=6; exact min up to 2 terms for m=8; ANF monomial count is the exact
    positive-monomial (no-negation) XOR-AND size for every m.
  * Model S: exact min DNF = n-1 (proved and verified pair-hull test),
    fooling-set check, ANF degree/weight.
"""

import heapq
import math
import random
import time
from functools import lru_cache

try:
    import numpy as np
    from scipy.optimize import milp, LinearConstraint, Bounds
    from scipy.sparse import csc_matrix
    HAVE_SCIPY = True
except Exception:
    HAVE_SCIPY = False

# ---------------------------------------------------------------------------
# Fixtures: prime-order curves y^2 = x^3 + a x + b mod p, #E(F_p)=n prime
# name, p, a, b, n, G, expected b=ceil(log2 n)
# ---------------------------------------------------------------------------
FIXTURE_SPECS = [
    ("F5",  5,  4, 2,  3, (3, 1), 2),
    ("F7a", 7,  1, 1,  5, (0, 1), 3),
    ("F7b", 7,  0, 5,  7, (3, 2), 3),
    ("F11", 11, 1, 5, 11, (0, 4), 4),
    ("F13", 13, 1, 6, 13, (2, 4), 4),
]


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
        lam = ((3 * x1 * x1 + a) * pow((2 * y1) % p, -1, p)) % p
    else:
        lam = ((y2 - y1) * pow((x2 - x1) % p, -1, p)) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def affine_points(p, a, b):
    pts = []
    for x in range(p):
        rhs = (x * x * x + a * x + b) % p
        for y in range(p):
            if y * y % p == rhs:
                pts.append((x, y))
    return pts


def build_fixture(name, p, a, bc, n, G, b_expected):
    pts_aff = affine_points(p, a, bc)
    assert 1 + len(pts_aff) == n, (name, len(pts_aff), n)
    assert len(set(pts_aff)) == n - 1
    # enumerate kG, k=1..n-1; verify it is the whole affine group and order n
    pts = []  # (k, x, y)
    cur = None
    for k in range(1, n):
        cur = ec_add(cur, G, p, a)
        assert cur is not None, (name, k)
        pts.append((k, cur[0], cur[1]))
    assert len({(x, y) for _, x, y in pts}) == n - 1
    assert ec_add(cur, G, p, a) is None
    B = p.bit_length()
    b = n.bit_length() - 1
    if (1 << b) < n:
        b += 1
    assert b == b_expected, (name, b, b_expected)
    return dict(name=name, p=p, a=a, bc=bc, n=n, G=G, B=B, b=b, pts=pts)


# ---------------------------------------------------------------------------
# Truth tables, monomial basis, ANF, promise degree
# ---------------------------------------------------------------------------
def anf_transform(tt, m):
    """In-place Möbius transform copy; returns ANF coefficient list."""
    a = tt[:]
    N = 1 << m
    for i in range(m):
        step = 1 << i
        for mask in range(N):
            if mask & step:
                a[mask] ^= a[mask ^ step]
    return a


def anf_stats(tt, m):
    a = anf_transform(tt, m)
    deg = 0
    weight = 0
    for mask, v in enumerate(a):
        if v:
            weight += 1
            pc = mask.bit_count()
            if pc > deg:
                deg = pc
    return deg, weight


def var_columns(fixture):
    """Coordinate-bit column vectors on the n-1 valid affine points (bit j = k-1)."""
    B = fixture["B"]
    pts = fixture["pts"]
    npts = len(pts)
    cols = []
    for i in range(B):
        v = 0
        for j, (_, x, _) in enumerate(pts):
            if (x >> i) & 1:
                v |= 1 << j
        cols.append(v)
    for i in range(B):
        v = 0
        for j, (_, _, y) in enumerate(pts):
            if (y >> i) & 1:
                v |= 1 << j
        cols.append(v)
    assert len(cols) == 2 * B
    return cols, npts


def build_monomial_bases(m, cols, npts):
    """basis_by_degree[d] = F2 basis of evaluations of monomials of degree <= d."""
    by_size = [[] for _ in range(m + 1)]
    for S in range(1 << m):
        v = (1 << npts) - 1
        x = S
        while x:
            bit = x & -x
            i = bit.bit_length() - 1
            v &= cols[i]
            x ^= bit
        by_size[S.bit_count()].append(v)

    def add(basis, v):
        while v:
            p = v.bit_length() - 1
            if p in basis:
                v ^= basis[p]
            else:
                basis[p] = v
                return

    bases = []
    basis = {}
    for d in range(m + 1):
        for v in by_size[d]:
            add(basis, v)
        bases.append(dict(basis))
    return bases


def in_span(v, basis):
    while v:
        p = v.bit_length() - 1
        if p in basis:
            v ^= basis[p]
        else:
            return False
    return True


def promise_degree(vec, bases, m):
    for d in range(m + 1):
        if in_span(vec, bases[d]):
            return d
    return m


# ---------------------------------------------------------------------------
# Exact De Morgan formula leaf size on promise set via DP over 2^npts states
# ---------------------------------------------------------------------------
def formula_leaf_costs(cols, npts):
    """Exact min NNF De Morgan formula leaf count (literal/constant leaves =1)
    for every Boolean function on the npts valid points.  cols are the m input
    generator vectors; negated literals and constants are base cost 1."""
    full = (1 << npts) - 1
    S = 1 << npts
    INF = 10 ** 9
    cost = [INF] * S
    heap = []
    base = {0, full}
    for g in cols:
        base.add(g)
        base.add(full ^ g)
    for b in base:
        if cost[b] > 1:
            cost[b] = 1
            heapq.heappush(heap, (1, b))
    finalized = []
    while heap:
        c, x = heapq.heappop(heap)
        if cost[x] != c:
            continue
        for y in finalized:
            nc = c + cost[y]
            a = x & y
            if cost[a] > nc:
                cost[a] = nc
                heapq.heappush(heap, (nc, a))
            b = x | y
            if cost[b] > nc:
                cost[b] = nc
                heapq.heappush(heap, (nc, b))
        finalized.append(x)
        if len(finalized) == S:
            break
    assert len(finalized) == S, (len(finalized), S)
    return cost


# ---------------------------------------------------------------------------
# Exact subcube enumeration / depth-2 DNF/CNF / decision trees
# ---------------------------------------------------------------------------
def prime_subcubes(tt, m, val):
    """All inclusion-maximal monochromatic subcubes of value val.
    Returns list of (point_mask over N cube points, fixed_mask, base)."""
    N = 1 << m
    full = N - 1
    cands = []
    for fixed in range(N):
        free = full ^ fixed
        sub = fixed
        while True:
            base = sub
            if tt[base] == val:
                ok = True
                s = free
                while True:
                    if tt[base | s] != val:
                        ok = False
                        break
                    if s == 0:
                        break
                    s = (s - 1) & free
                if ok:
                    # maximality: freeing any fixed bit must break monochromaticity
                    prime = True
                    fm = fixed
                    while fm:
                        bit = fm & -fm
                        nf = fixed ^ bit
                        b2 = base & ~bit
                        nfree = full ^ nf
                        ok2 = True
                        s2 = nfree
                        while True:
                            if tt[b2 | s2] != val:
                                ok2 = False
                                break
                            if s2 == 0:
                                break
                            s2 = (s2 - 1) & nfree
                        if ok2:
                            prime = False
                            break
                        fm ^= bit
                    if prime:
                        pm = 0
                        s = free
                        while True:
                            pm |= 1 << (base | s)
                            if s == 0:
                                break
                            s = (s - 1) & free
                        cands.append((pm, fixed, base))
            if sub == 0:
                break
            sub = (sub - 1) & fixed
    return cands


def _dedupe_dominated(universe_mask, cand_masks):
    seen = set()
    tmp = []
    for cm in cand_masks:
        cm2 = cm & universe_mask
        if cm2 and cm2 not in seen:
            seen.add(cm2)
            tmp.append(cm2)
    tmp.sort(key=lambda x: -x.bit_count())
    keep = []
    for cm in tmp:
        dominated = False
        for km in keep:
            if cm | km == km:
                dominated = True
                break
        if not dominated:
            keep.append(cm)
    return keep


def exact_cover_py(universe_mask, cands):
    """Pure-Python exact minimum set cover by branch-and-bound."""
    cands = _dedupe_dominated(universe_mask, cands)
    rem = universe_mask
    greedy = 0
    while rem:
        cm = max(cands, key=lambda c: (c & rem).bit_count())
        rem &= ~cm
        greedy += 1
    best = [greedy]
    memo = {}
    nodes = [0]

    def rec(rem, chosen):
        if rem == 0:
            if chosen < best[0]:
                best[0] = chosen
            return
        if chosen >= best[0]:
            return
        old = memo.get(rem)
        if old is not None and old <= chosen:
            return
        memo[rem] = chosen
        nodes[0] += 1
        maxcov = 0
        for cm in cands:
            c = (cm & rem).bit_count()
            if c > maxcov:
                maxcov = c
        lb = (rem.bit_count() + maxcov - 1) // maxcov
        if chosen + lb >= best[0]:
            return
        best_bit = None
        best_opts = None
        best_key = None
        r = rem
        while r:
            bit = r & -r
            opts = [cm for cm in cands if cm & bit]
            key = (len(opts), -sum((cm & rem).bit_count() for cm in opts))
            if best_key is None or key < best_key:
                best_key = key
                best_bit = bit
                best_opts = opts
                if len(opts) == 1:
                    break
            r ^= bit
        opts = sorted(best_opts, key=lambda c: -(c & rem).bit_count())
        for cm in opts:
            rec(rem & ~cm, chosen + 1)

    rec(universe_mask, 0)
    return best[0], nodes[0]


def exact_cover_milp(universe_mask, cands):
    cands = _dedupe_dominated(universe_mask, cands)
    present = {}
    rows = []
    cols = []
    data = []
    for j, cm in enumerate(cands):
        r = cm
        while r:
            bit = r & -r
            pt = bit.bit_length() - 1
            r ^= bit
            if pt not in present:
                present[pt] = len(present)
            rows.append(present[pt])
            cols.append(j)
            data.append(1.0)
    # every universe point must be covered by at least one candidate
    if len(present) != universe_mask.bit_count():
        raise RuntimeError("uncovered universe point in exact_cover")
    A = csc_matrix(
        (np.array(data), (np.array(rows), np.array(cols))),
        shape=(len(present), len(cands)),
    )
    res = milp(
        c=np.ones(len(cands)),
        integrality=np.ones(len(cands)),
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(A, lb=np.ones(len(present)), ub=np.inf),
        options={"presolve": True},
    )
    if not res.success:
        raise RuntimeError("MILP set cover failed: " + str(res.message))
    return int(round(res.fun)), len(cands)


CROSSCHECK = {"count": 0, "mismatch": 0}


def exact_cover(universe_mask, cand_masks, crosscheck=False):
    if HAVE_SCIPY and universe_mask.bit_count() > 8:
        ans, _ = exact_cover_milp(universe_mask, cand_masks)
        if crosscheck:
            ans_py, _ = exact_cover_py(universe_mask, cand_masks)
            CROSSCHECK["count"] += 1
            if ans_py != ans:
                CROSSCHECK["mismatch"] += 1
                raise AssertionError(("cover mismatch", ans, ans_py))
        return ans
    ans, _ = exact_cover_py(universe_mask, cand_masks)
    return ans


def cube_decision_tree_depth(tt, m):
    """Exact minimum decision-tree depth for the total truth table tt."""
    N = 1 << m
    full = N - 1

    @lru_cache(maxsize=None)
    def dt(fixed, base):
        free = full ^ fixed
        v = tt[base]
        const = True
        s = free
        while True:
            if tt[base | s] != v:
                const = False
                break
            if s == 0:
                break
            s = (s - 1) & free
        if const:
            return 0
        best = 10 ** 9
        fm = free
        while fm:
            bit = fm & -fm
            d0 = dt(fixed | bit, base)
            d1 = dt(fixed | bit, base | bit)
            val = 1 + max(d0, d1)
            if val < best:
                best = val
            fm ^= bit
        return best

    return dt(0, 0)


def promise_decision_tree_depth(vec, cols, npts):
    full = (1 << npts) - 1
    m = len(cols)
    memo = {}

    def dt(mask):
        if mask == 0:
            return 0
        if (mask & vec) == 0 or (mask & vec) == mask:
            return 0
        if mask in memo:
            return memo[mask]
        best = 10 ** 9
        for i in range(m):
            m1 = mask & cols[i]
            m0 = mask & (full ^ cols[i])
            if m0 == 0 or m1 == 0:
                continue
            val = 1 + max(dt(m0), dt(m1))
            if val < best:
                best = val
        memo[mask] = best
        return best

    return dt(full)


# ---------------------------------------------------------------------------
# XOR-AND depth 2 (XOR of conjunctions of literals = XOR of subcube indicators)
# ---------------------------------------------------------------------------
def subcube_vectors(m):
    """Truth-table vectors (as ints over 2^m points) of all 3^m subcubes."""
    N = 1 << m
    full = N - 1
    vecs = []
    for fixed in range(N):
        free = full ^ fixed
        sub = fixed
        while True:
            base = sub
            v = 0
            s = free
            while True:
                v |= 1 << (base | s)
                if s == 0:
                    break
                s = (s - 1) & free
            vecs.append(v)
            if sub == 0:
                break
            sub = (sub - 1) & fixed
    return vecs


class XorAndOracle:
    """Exact small-size XOR-AND tests.

    m=6: 729 subcubes; exact min up to 4 terms by meet-in-the-middle.
    m=8: 6561 subcubes; exact min up to 2 terms (single scan), else '>2'.
    """

    def __init__(self, m):
        self.m = m
        self.vecs = subcube_vectors(m)
        self.vset = set(self.vecs)
        self.pairs = None
        if m == 6:
            pair = {}
            L = len(self.vecs)
            for i in range(L):
                vi = self.vecs[i]
                for j in range(i + 1, L):
                    x = vi ^ self.vecs[j]
                    if x not in pair:
                        pair[x] = (i, j)
            self.pairs = pair

    def min_size(self, t):
        if t == 0:
            return 0
        if t in self.vset:
            return 1
        for v in self.vecs:
            if (t ^ v) in self.vset:
                return 2
        if self.m == 6:
            for v in self.vecs:
                if (t ^ v) in self.pairs:
                    return 3
            P = self.pairs
            for x in P:
                if (t ^ x) in P:
                    return 4
            return ">4"
        return ">2"


def tt_to_int(tt):
    v = 0
    for i, bit in enumerate(tt):
        if bit:
            v |= 1 << i
    return v


# ---------------------------------------------------------------------------
# Main analysis
# ---------------------------------------------------------------------------
def main():
    T0 = time.time()
    print("Bounded-depth circuit exact toy (Idea 17)")
    print("Date: 16 Dec 2026; deterministic; Python stdlib" +
          (" + scipy HiGHS MILP (with pure-Python fallback/cross-checks)" if HAVE_SCIPY else " (pure-Python exact set cover)"))
    print("Runtime target < 120 s; all arithmetic exact.\n")

    fixtures = [build_fixture(*spec) for spec in FIXTURE_SPECS]

    # Precompute per-fixture structures
    for fx in fixtures:
        fx["cols"], fx["npts"] = var_columns(fx)
        fx["m"] = 2 * fx["B"]
        fx["valid_idx"] = [
            (x | (y << fx["B"])) for _, x, y in fx["pts"]
        ]
        fx["bases"] = build_monomial_bases(fx["m"], fx["cols"], fx["npts"])
        fx["formula_costs"] = formula_leaf_costs(fx["cols"], fx["npts"])
        fx["n_aff"] = fx["n"] - 1

    xor_oracles = {6: XorAndOracle(6), 8: XorAndOracle(8)}

    # ------------------------------------------------------------------
    # Fixture table
    # ------------------------------------------------------------------
    print("=== 1. Prime-order toy fixtures (subgroup <G> = E(F_p)) ===")
    print("fx   p   a  b  n   B  b  G       #affine  G order  valid bits m=2B")
    for fx in fixtures:
        print(f"{fx['name']:4s} {fx['p']:2d}  {fx['a']:2d} {fx['bc']:2d} {fx['n']:2d}  "
              f"{fx['B']:2d} {fx['b']:2d} {str(fx['G']):7s} {fx['n_aff']:7d}  "
              f"{fx['n']:7d}  {fx['m']:10d}")
    print()

    # ------------------------------------------------------------------
    # Metric computation with cache per fixture label vector
    # ------------------------------------------------------------------
    metric_cache = {}

    def compute_metrics(fx, labels):
        """labels: list of 0/1 length n_pts indexed by k-1 (zero-extended)."""
        tt = [0] * (1 << fx["m"])
        for j, idx in enumerate(fx["valid_idx"]):
            tt[idx] = labels[j]
        return compute_metrics_tt(fx, tt, cache_key=(fx["name"], "zeroext"))

    def compute_metrics_tt(fx, tt, cache_key=None):
        """Exact metrics for a total truth table tt on 2^m inputs.
        Promise quantities use labels tt[valid_idx] on the n-1 affine subgroup
        points; zero-extension quantities use the full tt."""
        m = fx["m"]
        npts = fx["npts"]
        vec = 0
        for j, idx in enumerate(fx["valid_idx"]):
            if tt[idx]:
                vec |= 1 << j
        key = (cache_key, vec) if cache_key is not None else None
        if key is not None and key in metric_cache:
            return metric_cache[key]
        labels = [(vec >> j) & 1 for j in range(npts)]
        # ANF zero-extension
        anf_deg, anf_wt = anf_stats(tt, m)
        # promise degree
        pdeg = promise_degree(vec, fx["bases"], m)
        # prime cubes
        N = 1 << m
        ones_mask = tt_to_int(tt)
        all_mask = (1 << N) - 1
        zeros_mask = all_mask ^ ones_mask
        dnf_cands = prime_subcubes(tt, m, 1)
        cnf_cands = prime_subcubes(tt, m, 0)
        dnf = exact_cover(ones_mask, [pm for pm, _, _ in dnf_cands],
                          crosscheck=(m == 6 and len(dnf_cands) <= 40))
        cnf = exact_cover(zeros_mask, [pm for pm, _, _ in cnf_cands],
                          crosscheck=(m == 6 and len(cnf_cands) <= 40))
        dt_tot = cube_decision_tree_depth(tt, m)
        dt_prom = promise_decision_tree_depth(vec, fx["cols"], npts)
        # formula leaves
        fleaves = fx["formula_costs"][vec]
        # XOR-AND
        oracle = xor_oracles[m]
        xa = oracle.min_size(tt_to_int(tt))
        res = dict(
            vec=vec, labels=list(labels), tt=tt,
            ones=sum(labels), n_ones_cube=ones_mask.bit_count(),
            dnf=dnf, cnf=cnf, dt_total=dt_tot, dt_promise=dt_prom,
            formula_leaves=fleaves, formula_gates=fleaves - 1,
            deg_promise=pdeg, anf_deg=anf_deg, anf_weight=anf_wt,
            xor_and=xa, n_dnf_cands=len(dnf_cands),
            n_cnf_cands=len(cnf_cands),
        )
        metric_cache[key] = res
        return res

    # Predicate families per fixture
    def predicates(fx):
        n = fx["n"]
        b = fx["b"]
        pts = fx["pts"]
        out = []
        for j in range(b):
            out.append((f"bit{j}", [((k >> j) & 1) for k, _, _ in pts]))
        t = (n + 1) // 2
        out.append((f"k<{t}", [1 if k < t else 0 for k, _, _ in pts]))
        out.append(("P=G", [1 if k == 1 else 0 for k, _, _ in pts]))
        return out

    K_CONTROLS = 16

    actual_results = {}
    control_results = {}
    print("=== 2. Model P: exact metrics on zero-extended truth tables ===")
    print("Columns: ones=#1 on promise; DNF/CNF=depth-2 exact min terms/clauses;")
    print("DTtot/DTprom=decision-tree depth (zero-ext/promise); form=De Morgan")
    print("formula leaf size (promise, off-promise don't care); degProm=F2 promise")
    print("degree; ANFdeg/ANFwt=zero-extension ANF degree/weight; xorAND=exact min")
    print("XOR-of-ANDs (m=6: exact up to 4, '>4'=not <=4; m=8: exact up to 2,")
    print("'>2'=not <=2; ANFwt is the exact positive-monomial XOR-AND weight).")
    print()
    hdr = (f"{'fx':4s} {'pred':6s} {'ones':>4s} {'DNF':>4s} {'CNF':>4s} "
           f"{'DTtot':>5s} {'DTprom':>6s} {'form':>4s} {'degProm':>7s} "
           f"{'ANFdeg':>6s} {'ANFwt':>5s} {'xorAND':>6s}")
    print(hdr)
    print("-" * len(hdr))
    for fi, fx in enumerate(fixtures):
        for pi, (pname, labels) in enumerate(predicates(fx)):
            res = compute_metrics(fx, labels)
            actual_results[(fx["name"], pname)] = res
            print(f"{fx['name']:4s} {pname:6s} {res['ones']:4d} {res['dnf']:4d} "
                  f"{res['cnf']:4d} {res['dt_total']:5d} {res['dt_promise']:6d} "
                  f"{res['formula_leaves']:4d} {res['deg_promise']:7d} "
                  f"{res['anf_deg']:6d} {res['anf_weight']:5d} "
                  f"{str(res['xor_and']):>6s}")
    print()

    # ------------------------------------------------------------------
    # Positive synthesis controls on full-cube truth tables
    # ------------------------------------------------------------------
    print("=== 2b. Positive synthesis controls (full-cube Boolean functions of coordinate bits) ===")
    print("Expected zero-extension exact values:")
    print("  x0:             DNF=1 CNF=1 DTtot=1 ANFdeg=1 ANFwt=1 xorAND=1 (oracle=1)")
    print("  x0 AND y0:      DNF=1 CNF=2 DTtot=2 ANFdeg=2 ANFwt=1 xorAND=1 (oracle=1)")
    print("  x0 XOR y0:      DNF=2 CNF=2 DTtot=2 ANFdeg=1 ANFwt=2 xorAND=2 (oracle=1)")
    print("fx   ctrl          DNF CNF DTtot degProm ANFdeg ANFwt xorAND formLeaves")
    for fx in fixtures:
        m = fx["m"]
        N = 1 << m
        B = fx["B"]
        controls = [
            ("x0", [(z & 1) for z in range(N)],
             dict(dnf=1, cnf=1, dt_total=1, anf_deg=1, anf_weight=1, xor_and=1)),
            ("x0ANDy0", [((z & 1) & ((z >> B) & 1)) for z in range(N)],
             dict(dnf=1, cnf=2, dt_total=2, anf_deg=2, anf_weight=1, xor_and=1)),
            ("x0XORy0", [((z & 1) ^ ((z >> B) & 1)) for z in range(N)],
             dict(dnf=2, cnf=2, dt_total=2, anf_deg=1, anf_weight=2, xor_and=2)),
        ]
        for cname, tt_c, exp in controls:
            rc = compute_metrics_tt(fx, tt_c, cache_key=(fx["name"], "pos", cname))
            for k, v in exp.items():
                assert rc[k] == v, (fx["name"], cname, k, rc[k], v)
            print(f"{fx['name']:4s} {cname:12s} {rc['dnf']:4d} {rc['cnf']:4d} "
                  f"{rc['dt_total']:5d} {rc['deg_promise']:7d} {rc['anf_deg']:6d} "
                  f"{rc['anf_weight']:5d} {str(rc['xor_and']):>6s} "
                  f"{rc['formula_leaves']:10d}")
    print("All positive-control expectations asserted (pipeline detects planted small circuits).\n")

    # ------------------------------------------------------------------
    # Random function controls (permute labels on the valid point set)
    # ------------------------------------------------------------------
    print(f"=== 3. Random-label controls on the same valid point set ({K_CONTROLS} permutations/predicate) ===")
    print("Each control preserves the number of 1-labels on the n-1 valid points;")
    print("format: actual [control min / median / max].")
    print()
    ctrl_header = (f"{'fx':4s} {'pred':6s} | {'form':>17s} | {'DNF':>13s} | "
                   f"{'CNF':>15s} | {'degProm':>13s} | {'ANFdeg':>11s} | {'ANFwt':>17s}")
    print(ctrl_header)
    print("-" * len(ctrl_header))

    # choose representative predicates for control table
    rep_names = set()
    for fx in fixtures:
        preds = predicates(fx)
        rep_names.add(preds[0][0])  # bit0
        if fx["b"] >= 3:
            rep_names.add(preds[1][0])  # bit1
        rep_names.add(f"k<{(fx['n'] + 1) // 2}")
        rep_names.add("P=G")

    def fmt_actual_ctrl(actual, arr):
        arr = sorted(arr)
        med = arr[len(arr) // 2]
        return f"{actual} [{arr[0]}/{med}/{arr[-1]}]"

    for fi, fx in enumerate(fixtures):
        preds = predicates(fx)
        for pi, (pname, labels) in enumerate(preds):
            # compute controls for every predicate (needed also for aggregate stats)
            rng = random.Random(20261216 + 1000 * fi + 37 * pi)
            ctrls = []
            for _ in range(K_CONTROLS):
                perm = list(labels)
                rng.shuffle(perm)
                ctrls.append(compute_metrics(fx, perm))
            control_results[(fx["name"], pname)] = ctrls
            if pname not in rep_names:
                continue
            act = actual_results[(fx["name"], pname)]
            row = (
                f"{fx['name']:4s} {pname:6s} | "
                f"{fmt_actual_ctrl(act['formula_leaves'], [c['formula_leaves'] for c in ctrls]):>17s} | "
                f"{fmt_actual_ctrl(act['dnf'], [c['dnf'] for c in ctrls]):>13s} | "
                f"{fmt_actual_ctrl(act['cnf'], [c['cnf'] for c in ctrls]):>15s} | "
                f"{fmt_actual_ctrl(act['deg_promise'], [c['deg_promise'] for c in ctrls]):>13s} | "
                f"{fmt_actual_ctrl(act['anf_deg'], [c['anf_deg'] for c in ctrls]):>11s} | "
                f"{fmt_actual_ctrl(act['anf_weight'], [c['anf_weight'] for c in ctrls]):>17s}"
            )
            print(row)
    print()

    # Aggregated scalar-bit controls (all scalar bits, all fixtures)
    print("Scalar-bit control summary over all bits/fixtures (actual vs control ranges):")
    for key in ["formula_leaves", "dnf", "cnf", "deg_promise", "anf_deg", "anf_weight"]:
        act_vals = []
        ctrl_vals = []
        for fx in fixtures:
            for pname, _ in predicates(fx):
                if pname.startswith("bit"):
                    act_vals.append(actual_results[(fx["name"], pname)][key])
                    ctrl_vals += [c[key] for c in control_results[(fx["name"], pname)]]
        print(f"  {key:14s}: actual range [{min(act_vals)},{max(act_vals)}] "
              f"mean {sum(act_vals)/len(act_vals):.3f}; controls "
              f"[{min(ctrl_vals)},{max(ctrl_vals)}] mean {sum(ctrl_vals)/len(ctrl_vals):.3f}")
    print()

    # Control ranks: higher fraction means actual metric is larger (harder/bigger)
    print("Control ranks (fraction of controls with metric <= actual; higher = actual larger/harder):")
    for key in ["formula_leaves", "dnf", "cnf", "deg_promise"]:
        vals = []
        for fx in fixtures:
            for pname, _ in predicates(fx):
                act = actual_results[(fx["name"], pname)][key]
                ctrls = [c[key] for c in control_results[(fx["name"], pname)]]
                vals.append(sum(1 for c in ctrls if c <= act) / len(ctrls))
        print(f"  {key:14s}: mean fraction<=actual {sum(vals)/len(vals):.3f} "
              f"(min {min(vals):.2f}, max {max(vals):.2f})")
    print()

    # ------------------------------------------------------------------
    # Generator-relabeling controls for bit0 (u -> LSB(u k mod n))
    # ------------------------------------------------------------------
    print("=== 4. Generator-relabeling controls for bit0: labels_u(k)=LSB(u*k mod n) ===")
    for fi, fx in enumerate(fixtures):
        n = fx["n"]
        rows = []
        for u in range(1, n):
            labels_u = [((u * k) % n) & 1 for k, _, _ in fx["pts"]]
            r = compute_metrics(fx, labels_u)
            rows.append((u, r))
        def rng(key):
            arr = [r[key] for _, r in rows]
            return f"{min(arr)}..{max(arr)}"
        act = actual_results[(fx["name"], "bit0")]
        print(f"  {fx['name']:4s} n={n:2d}: bit0 actual form={act['formula_leaves']} "
              f"DNF={act['dnf']} CNF={act['cnf']} degProm={act['deg_promise']} "
              f"ANFdeg={act['anf_deg']} ANFwt={act['anf_weight']} | "
              f"u=1..{n-1} ranges: form {rng('formula_leaves')}, DNF {rng('dnf')}, "
              f"CNF {rng('cnf')}, degProm {rng('deg_promise')}, "
              f"ANFdeg {rng('anf_deg')}, ANFwt {rng('anf_weight')}")
    print()

    # ------------------------------------------------------------------
    # Growth summary for bit0 and prefix/target across b
    # ------------------------------------------------------------------
    print("=== 5. Size growth summary with b (bit0 / LSB) ===")
    print("fx   b  B  n   m   ones  DNF CNF DTtot DTprom form degProm ANFdeg ANFwt xorAND")
    for fx in fixtures:
        r = actual_results[(fx["name"], "bit0")]
        print(f"{fx['name']:4s} {fx['b']:2d} {fx['B']:2d} {fx['n']:2d} {fx['m']:3d} "
              f"{r['ones']:5d} {r['dnf']:4d} {r['cnf']:3d} {r['dt_total']:5d} "
              f"{r['dt_promise']:6d} {r['formula_leaves']:4d} {r['deg_promise']:7d} "
              f"{r['anf_deg']:6d} {r['anf_weight']:5d} {str(r['xor_and']):>6s}")
    print("Note: b<=4 gives only 5 fixtures; values show exact finite growth, not an")
    print("asymptotic exponent. No extrapolation to cryptographic b is claimed.\n")

    # ------------------------------------------------------------------
    # Model S target-verification predicate
    # ------------------------------------------------------------------
    print("=== 6. Model S: target verification [1<=s<=n-1 and Q=[s]G] ===")
    print("Inputs: b scalar bits s + 2B coordinate bits of Q; zero-extended truth table.")
    print("fx   b  B  mS  #cube   #ones  minDNF=n-1  DNFenum  log2(n-1)  commUpper=b  ANFdeg ANFwt  pairHullOK")
    modelS_results = {}
    for fx in fixtures:
        b = fx["b"]
        B = fx["B"]
        n = fx["n"]
        mS = b + 2 * B
        NS = 1 << mS
        ttS = [0] * NS
        ones_idx = []
        for k, x, y in fx["pts"]:
            idx = k | (x << b) | (y << (b + B))
            ttS[idx] = 1
            ones_idx.append(idx)
        assert len(ones_idx) == n - 1
        assert sum(ttS) == n - 1
        # pair-hull / fooling checks: every pair of 1-inputs has a 0 hybrid
        ok = True
        s_mask = (1 << b) - 1
        for i in range(len(ones_idx)):
            for j in range(i + 1, len(ones_idx)):
                ai, aj = ones_idx[i], ones_idx[j]
                # hybrid: scalar bits of ai, target bits of aj
                z = (ai & s_mask) | (aj & ~s_mask)
                if ttS[z] != 0:
                    ok = False
                # hybrid the other way
                z2 = (aj & s_mask) | (ai & ~s_mask)
                if ttS[z2] != 0:
                    ok = False
        assert ok
        dnf_enum = None
        if mS <= 9:
            candsS = prime_subcubes(ttS, mS, 1)
            dnf_enum = exact_cover(tt_to_int(ttS), [pm for pm, _, _ in candsS],
                                   crosscheck=False)
            assert dnf_enum == n - 1
        degS, wtS = anf_stats(ttS, mS)
        modelS_results[fx["name"]] = dict(
            mS=mS, NS=NS, ones=n - 1, min_dnf=n - 1, dnf_enum=dnf_enum,
            log_fool=math.log2(n - 1), comm_upper=b, anf_deg=degS,
            anf_wt=wtS, pair_ok=ok, ttS=ttS, ones_idx=ones_idx,
        )
        dnf_enum_s = str(dnf_enum) if dnf_enum is not None else "-"
        print(f"{fx['name']:4s} {b:2d} {B:2d} {mS:3d} {NS:6d} {n-1:6d} "
              f"{n-1:10d}  {dnf_enum_s:>7s}  {math.log2(n-1):9.4f}  {b:11d}  "
              f"{degS:6d} {wtS:5d}  {str(ok):>8s}")
    print("minDNF=n-1: each 1-input is isolated (any two 1-inputs' subcube hull")
    print("contains the 0-hybrid taking scalar bits of one and target bits of the other),")
    print("and one full minterm per 1-input achieves n-1.  The n-1 1-inputs are a")
    print("1-fooling set, so deterministic communication >= log2(n-1).\n")

    # ------------------------------------------------------------------
    # Theory checks / numerical bounds
    # ------------------------------------------------------------------
    print("=== 7. Theoretical bound checks and finite numbers ===")
    print("Arithmetic circuit degree/pole bound: any rational F_p-arithmetic circuit in")
    print("inputs x,y computing a nonconstant 0/1 predicate on the n-1 affine points of")
    print("<G> has numerator/denominator degree D0 >= (n-1)/6; hence:")
    print("  fanin-2: depth >= log2((n-1)/6), size >= log2((n-1)/6)")
    print("  unbounded-fanin depth d size s: s^d >= (n-1)/6")
    print("  formula leaf size L >= (n-1)/6")
    print()
    print("(For n<=7, (n-1)/6 <= 1: the finite lower bound is trivial; the asymptotic")
    print("statement is b - O(1) as n->infinity.)")
    print("fx   n   D_lb=(n-1)/6  max(0,log2(D_lb))  b   ceiling_D_lb")
    for fx in fixtures:
        n = fx["n"]
        Dlb = (n - 1) / 6.0
        print(f"{fx['name']:4s} {n:2d}   {Dlb:12.4f}  {max(0.0, math.log2(Dlb)):18.4f} {fx['b']:2d}   {math.ceil(Dlb):12d}")
    print()

    print("LSB zero-extension DNF/communication bound checks:")
    print("fx   n  M=(n-1)/2  #distinct_y_fooling  log2(fool)  ceil((n-1)/6)  DNF_min  trivial_upper_M")
    for fx in fixtures:
        n = fx["n"]
        odd_pts = [(x, y) for k, x, y in fx["pts"] if (k & 1)]
        M = len(odd_pts)
        assert M == (n - 1) // 2
        # select one 1-point per distinct y -> fooling set F
        sel = {}
        for x, y in odd_pts:
            if y not in sel:
                sel[y] = (x, y)
        F = list(sel.values())
        # verify fooling property against zero-extended LSB truth table
        tt_lsb = actual_results[(fx["name"], "bit0")]["tt"]
        B = fx["B"]
        fool_ok = True
        for i in range(len(F)):
            for j in range(len(F)):
                if i == j:
                    continue
                x1, y1 = F[i]
                x2, y2 = F[j]
                # one cross must be 0; check both for safety on every pair
                if tt_lsb[x1 | (y2 << B)] != 0 and tt_lsb[x2 | (y1 << B)] != 0:
                    fool_ok = False
        assert fool_ok
        dnf_act = actual_results[(fx["name"], "bit0")]["dnf"]
        lower = math.ceil((n - 1) / 6)
        assert lower <= len(F) <= M
        assert lower <= dnf_act <= M
        print(f"{fx['name']:4s} {n:2d} {M:10d} {len(F):20d} {math.log2(len(F)):11.4f} "
              f"{lower:14d} {dnf_act:8d} {M:17d}")
    print()

    # Promise-degree random-labeling dimension threshold
    print("F2 polynomial-dimension thresholds (random labeling existence bound):")
    print("m=2B, R(m,d)=sum_{i<=d} C(m,i); dim threshold d_min with R(m,d)>=n_pts")
    print("fx   m  n_pts  d_dim  R(m,d_dim)  R(m,d_dim-1)  actual bit0 degProm  actual range all preds")
    for fx in fixtures:
        m = fx["m"]
        npts = fx["npts"]

        def R(d):
            if d < 0:
                return 0
            return sum(math.comb(m, i) for i in range(0, min(d, m) + 1))

        d_dim = 0
        while R(d_dim) < npts:
            d_dim += 1
        act_degs = [actual_results[(fx["name"], p)]["deg_promise"]
                    for p, _ in predicates(fx)]
        print(f"{fx['name']:4s} {m:2d} {npts:6d} {d_dim:6d} {R(d_dim):10d} "
              f"{R(d_dim-1):12d} {actual_results[(fx['name'],'bit0')]['deg_promise']:20d} "
              f"[{min(act_degs)},{max(act_degs)}]")
    alpha = 0.110028
    print(f"Asymptotic entropy threshold: for m=2b, R(m,d)~2^(m H(d/m)); H(alpha)=1/2 at")
    print(f"alpha~{alpha:.6f}, so a random labeling needs d/m >= alpha, i.e. d >= ~{2*alpha:.4f} b.")
    print("This is an existence/average statement for random labelings, not a proof")
    print("about the actual ECDLP predicate.\n")

    # Final timing and crosscheck summary
    elapsed = time.time() - T0
    print("=== 8. Reproducibility summary ===")
    print(f"Fixtures: {len(fixtures)}; predicates per fixture: " +
          ", ".join(f"{fx['name']}:{len(predicates(fx))}" for fx in fixtures))
    print(f"Controls per predicate: {K_CONTROLS}; total metric labelings: {len(metric_cache)}")
    print(f"Set-cover MILP/Python cross-checks: {CROSSCHECK['count']} (mismatches {CROSSCHECK['mismatch']})")
    print(f"Scipy MILP available: {HAVE_SCIPY}")
    print(f"Total runtime: {elapsed:.2f} s")
    print("VERDICT: exact finite synthesis/control diagnostics and restricted lower")
    print("bounds only. No Boolean-circuit lower bound for the actual ECDLP predicate")
    print("and no O(n^(1/3)) or ECDLP algorithm claim.")


if __name__ == "__main__":
    main()
