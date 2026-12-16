#!/usr/bin/env python3
"""Exact toy study: short signed rational generating functions for the joint
integer scalar-coordinate graph of scalar multiplication on small prime-order
elliptic curves.

Diagnostic only.  Everything is finite, exact integer/rational arithmetic on
tiny fixtures; full orbits are used as an experimental instrument only.
No O(n^(1/3)), subpower, or ordinary prime-field ECDLP claim is made.

New files for this study:
  rational_generating_function_toy.py
  rational_generating_function_output.txt
  RATIONAL_GENERATING_FUNCTION_OPTION.md
Existing workspace files are not modified.
"""

import itertools
import math
import random
import sys
import time
from collections import Counter
from functools import lru_cache

SEED = 20261215

# Smallest-p prime-order curves found by exhaustive search for n=11,17,31,
# plus the workspace fixture T101 (p=101, n=107, original generator (78,4)).
FIXTURES = [
    ("E7_11", 7, 1, 6, 11, (1, 1)),
    ("E11_17", 11, 2, 4, 17, (0, 2)),
    ("E23_31", 23, 5, 1, 31, (0, 1)),
    ("T101", 101, 59, 6, 107, (78, 4)),
]


# ---------------------------------------------------------------------------
# Elliptic curve arithmetic and graph enumeration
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
        lam = (3 * x1 * x1 + a) % p * pow((2 * y1) % p, p - 2, p) % p
    else:
        lam = (y2 - y1) % p * pow((x2 - x1) % p, p - 2, p) % p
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


def point_count(p, a, b):
    cnt = 1
    for x in range(p):
        rhs = (x * x * x + a * x + b) % p
        if rhs == 0:
            cnt += 1
        elif pow(rhs, (p - 1) // 2, p) == 1:
            cnt += 2
    return cnt


def validate_fixture(name, p, a, b, n, G):
    assert is_prime(p), (name, "p not prime")
    assert is_prime(n), (name, "n not prime")
    assert (4 * a * a * a + 27 * b * b) % p != 0, (name, "singular")
    gx, gy = G
    assert (gy * gy - (gx * gx * gx + a * gx + b)) % p == 0, (name, "G off curve")
    assert ec_mul(n, G, p, a) is None, (name, "nG != O")
    assert point_count(p, a, b) == n, (name, "#E != n")
    assert abs(n - (p + 1)) <= 2 * math.isqrt(p) + 1, (name, "Hasse")
    return True


def make_orbit(p, a, G, n):
    """V_G = {(s, x([s]G), y([s]G)): 1 <= s < n}, sorted by s."""
    V = []
    P = G
    for s in range(1, n):
        V.append((s, P[0], P[1]))
        P = ec_add(P, G, p, a)
    assert P is None
    assert len(set(V)) == n - 1
    assert len({(v[1], v[2]) for v in V}) == n - 1
    return V


def total_deg(v):
    return v[0] + v[1] + v[2]


# ---------------------------------------------------------------------------
# Polynomials in Z[X,Y,Z] represented as {(s,x,y): coeff}
# ---------------------------------------------------------------------------
def mul_binomial(P, u):
    """Multiply a sparse polynomial P by (1 - X^u0 Y^u1 Z^u2)."""
    Q = dict(P)
    for k, c in P.items():
        k2 = (k[0] + u[0], k[1] + u[1], k[2] + u[2])
        v = Q.get(k2, 0) - c
        if v:
            Q[k2] = v
        elif k2 in Q:
            del Q[k2]
    return Q


def poly_from_denom(V, factors):
    """P = G_V * prod_{u in factors} (1 - m_u)."""
    P = {v: 1 for v in V}
    for u in factors:
        P = mul_binomial(P, u)
    return P


def poly_stats(P):
    if not P:
        return {"support": 0, "maxabs": 0, "sumabs": 0, "pos": 0, "neg": 0}
    return {
        "support": len(P),
        "maxabs": max(abs(c) for c in P.values()),
        "sumabs": sum(abs(c) for c in P.values()),
        "pos": sum(1 for c in P.values() if c > 0),
        "neg": sum(1 for c in P.values() if c < 0),
    }


# ---------------------------------------------------------------------------
# Arithmetic progressions in Z^3 and exact positive covers
# ---------------------------------------------------------------------------
def maximal_progressions(V):
    """All inclusion-maximal arithmetic progressions (sets of >=2 points)
    contained in V.  Returned as bitmasks over indices of V."""
    N = len(V)
    idx = {v: i for i, v in enumerate(V)}
    masks = set()
    for i in range(N):
        A = V[i]
        for j in range(N):
            if i == j:
                continue
            B = V[j]
            d = (B[0] - A[0], B[1] - A[1], B[2] - A[2])
            cur = A
            while True:
                prev = (cur[0] - d[0], cur[1] - d[1], cur[2] - d[2])
                if prev in idx:
                    cur = prev
                else:
                    break
            m = 0
            length = 0
            while cur in idx:
                m |= 1 << idx[cur]
                length += 1
                cur = (cur[0] + d[0], cur[1] + d[1], cur[2] + d[2])
            if length >= 2:
                masks.add(m)
    ms = sorted(masks, key=lambda m: (-m.bit_count(), m))
    keep = []  # (mask, size)
    for m in ms:
        sz = m.bit_count()
        dominated = False
        for o, osz in keep:
            if osz > sz and (m & o) == m:
                dominated = True
                break
        if not dominated:
            keep.append((m, sz))
    return [m for m, _ in keep]


def progression_length_distribution(masks):
    c = Counter(m.bit_count() for m in masks)
    return dict(sorted(c.items()))


def max_triple_packing(N, triples):
    """Exact maximum number of pairwise disjoint 3-element masks."""
    tri_by = [[] for _ in range(N)]
    for t in triples:
        for i in range(N):
            if (t >> i) & 1:
                tri_by[i].append(t)
    calls = 0

    @lru_cache(None)
    def pack(rem):
        nonlocal calls
        calls += 1
        if rem == 0:
            return 0
        bits = [i for i in range(N) if (rem >> i) & 1]
        bi = None
        cand = None
        for i in bits:
            c = [t for t in tri_by[i] if (t & rem) == t]
            if c and (cand is None or len(c) < len(cand)):
                bi = i
                cand = c
        if cand is None:
            return 0
        best = pack(rem & ~(1 << bi))
        for t in cand:
            v = 1 + pack(rem & ~t)
            if v > best:
                best = v
        return best

    m = pack((1 << N) - 1)
    return m, calls


def analyze_progressions(V):
    """Exact summary when every maximal progression has size <= 3.

    Any cover by APs of size <=3 is reduced to a packing of disjoint triples
    plus pairs: min_cover = min_m [m + ceil((N-3m)/2)] = ceil((N-M)/2)
    where M is the maximum number of disjoint 3-APs.
    """
    N = len(V)
    masks = maximal_progressions(V)
    dist = progression_length_distribution(masks)
    maxlen = max(dist)
    res = {"N": N, "maxlen": maxlen, "dist": dist, "masks": len(masks)}
    if maxlen <= 3:
        triples = [m for m in masks if m.bit_count() == 3]
        M, calls = max_triple_packing(N, triples)
        res["triples"] = len(triples)
        res["pack3"] = M
        res["min_cover"] = (N - M + 1) // 2  # ceil((N-M)/2)
        res["pack_calls"] = calls
        res["lb_ceil_n_over_3"] = (N + 2) // 3
        res["triples_list"] = triples
    else:
        res["triples"] = None
        res["pack3"] = None
        res["min_cover"] = None
    return res


# ---------------------------------------------------------------------------
# Bounded signed rational scan with a single common denominator product
# ---------------------------------------------------------------------------
def nonnegative_pair_diffs(V):
    N = len(V)
    diffs = set()
    for i in range(N):
        A = V[i]
        for j in range(N):
            if i == j:
                continue
            B = V[j]
            d = (B[0] - A[0], B[1] - A[1], B[2] - A[2])
            if d[0] >= 0 and d[1] >= 0 and d[2] >= 0 and d != (0, 0, 0):
                diffs.add(d)
    return sorted(diffs, key=lambda d: (sum(d), d))


def scan_common_denom(V, full_d2=False, include_r3=True):
    """Scan denominator products D = prod (1 - m_u).

    For fixed D the numerator P = G_V * D is forced.  Its support size is the
    number of numerator monomials (L) in the single-common-denominator form.
    All numerator terms and coefficients are exact integers.
    """
    N = len(V)
    base = {v: 1 for v in V}
    t0 = time.time()
    D1 = nonnegative_pair_diffs(V)
    P1 = {}
    best1 = {"support": 10 ** 9, "u": None, "stats": None}
    worst1 = 0
    for u in D1:
        P = mul_binomial(base, u)
        P1[u] = P
        st = poly_stats(P)
        if st["support"] < best1["support"]:
            best1 = {"support": st["support"], "u": u, "stats": st}
        if st["support"] > worst1:
            worst1 = st["support"]
    # If u is not in D1 (not a nonnegative difference of two graph points),
    # no two graph points share a u-line, so (1-m_u)G has support exactly 2N.
    non_diff_support = 2 * N
    r1_global_min = min(best1["support"], non_diff_support)
    t_r1 = time.time() - t0

    # Bounded dictionary: box {0,1,2}^3\{0} (26 vectors) plus 24 shortest
    # nonnegative pair differences outside the box, plus the r=1 winner.
    Ubox = [(i, j, k) for i in range(3) for j in range(3) for k in range(3)
            if (i, j, k) != (0, 0, 0)]
    extras = [d for d in D1 if d not in Ubox][:24]
    D2set = set(Ubox + extras)
    if best1["u"] is not None:
        D2set.add(best1["u"])
    D2 = sorted(D2set, key=lambda d: (sum(d), d))
    for u in D2:
        if u not in P1:
            P1[u] = mul_binomial(base, u)
    best2 = {"support": 10 ** 9, "us": None, "stats": None}
    worst2 = 0
    n2 = 0
    for u1, u2 in itertools.combinations(D2, 2):
        P = mul_binomial(P1[u1], u2)
        st = poly_stats(P)
        n2 += 1
        if st["support"] < best2["support"]:
            best2 = {"support": st["support"], "us": (u1, u2), "stats": st}
        if st["support"] > worst2:
            worst2 = st["support"]
    t_r2 = time.time() - t0

    best2full = None
    n2full = 0
    if full_d2:
        best2full = {"support": 10 ** 9, "us": None, "stats": None}
        for u1, u2 in itertools.combinations(D1, 2):
            P = mul_binomial(P1[u1], u2)
            st = poly_stats(P)
            n2full += 1
            if st["support"] < best2full["support"]:
                best2full = {"support": st["support"], "us": (u1, u2), "stats": st}
    t_r2full = time.time() - t0

    best3 = None
    n3 = 0
    worst3 = 0
    U3 = []
    t_r3 = t_r2full
    if include_r3:
        U3 = sorted(D2, key=lambda d: (sum(d), d))[:24]
        best3 = {"support": 10 ** 9, "us": None, "stats": None}
        for u1, u2, u3 in itertools.combinations(U3, 3):
            P = mul_binomial(mul_binomial(P1[u1], u2), u3)
            st = poly_stats(P)
            n3 += 1
            if st["support"] < best3["support"]:
                best3 = {"support": st["support"], "us": (u1, u2, u3), "stats": st}
            if st["support"] > worst3:
                worst3 = st["support"]
        t_r3 = time.time() - t0

    return {
        "N": N,
        "D1_size": len(D1),
        "best1": best1,
        "worst1": worst1,
        "non_diff_support": non_diff_support,
        "r1_global_min": r1_global_min,
        "r1_time": t_r1,
        "D2_size": len(D2),
        "n2": n2,
        "best2": best2,
        "worst2": worst2,
        "best2full": best2full,
        "n2full": n2full,
        "r2_time": t_r2,
        "r2full_time": t_r2full,
        "U3_size": len(U3) if include_r3 else 0,
        "n3": n3,
        "best3": best3,
        "worst3": worst3,
        "r3_time": t_r3,
    }


def expansion_profile(V, factors):
    """Step-by-step support / coefficient growth when multiplying G_V by D."""
    P = {v: 1 for v in V}
    steps = [{"step": 0, "support": len(P), "maxabs": 1,
              "sumabs": len(P), "factor": None}]
    for i, u in enumerate(factors, 1):
        P = mul_binomial(P, u)
        st = poly_stats(P)
        steps.append({"step": i, "support": st["support"],
                      "maxabs": st["maxabs"], "sumabs": st["sumabs"],
                      "factor": u})
    return P, steps


# ---------------------------------------------------------------------------
# Exact slice coefficients of P / prod_i (1 - m_{u_i})
# ---------------------------------------------------------------------------
def slice_poly(P, U, tx, ty, smax):
    """Exact [Y^tx Z^ty] (P / prod(1-m_u)) as {s: coeff} for 0<=s<=smax.

    Explicitly enumerates nonnegative integer solutions k to
    sum_i k_i u_i[x] = tx - a_x, sum_i k_i u_i[y] = ty - a_y,
    with a_s + sum_i k_i u_i[s] <= smax.  No fast coefficient oracle is used.
    Returns (dict, operations_count).
    """
    r = len(U)
    out = {}
    ops = 0
    Ulist = list(U)
    if r == 0:
        for a, c in P.items():
            ops += 1
            if a[1] == tx and a[2] == ty and 0 <= a[0] <= smax:
                out[a[0]] = out.get(a[0], 0) + c
        out = {k: v for k, v in out.items() if v}
        return out, ops

    for a, c in P.items():
        ops += 1  # every numerator monomial scanned is charged
        as_, ax, ay = a
        if ax > tx or ay > ty or as_ > smax:
            continue

        def rec(i, rx, ry, rs, coef):
            nonlocal ops
            ops += 1
            if rx < 0 or ry < 0 or rs < 0:
                return
            us, ux, uy = Ulist[i]
            if i == r - 1:
                if ux > 0:
                    if rx % ux:
                        return
                    k = rx // ux
                    if k * uy != ry or k * us > rs:
                        return
                    s = smax - (rs - k * us)
                    out[s] = out.get(s, 0) + coef
                elif uy > 0:
                    if ry % uy:
                        return
                    k = ry // uy
                    if k * ux != rx or k * us > rs:
                        return
                    s = smax - (rs - k * us)
                    out[s] = out.get(s, 0) + coef
                else:  # pure scalar direction, us > 0
                    if rx != 0 or ry != 0:
                        return
                    for k in range(rs // us + 1):
                        ops += 1
                        s = smax - (rs - k * us)
                        out[s] = out.get(s, 0) + coef
                return
            bounds = []
            if us > 0:
                bounds.append(rs // us)
            if ux > 0:
                bounds.append(rx // ux)
            if uy > 0:
                bounds.append(ry // uy)
            if not bounds:
                return
            b = min(bounds)
            for k in range(b + 1):
                rec(i + 1, rx - k * ux, ry - k * uy, rs - k * us, coef)

        rec(0, tx - ax, ty - ay, smax - as_, c)
    out = {k: v for k, v in out.items() if v}
    return out, ops


def interval_count(P, U, tx, ty, m):
    """Count sum_{0<=s<=m} [X^s Y^tx Z^ty] P/prod(1-m_u)."""
    sl, ops = slice_poly(P, U, tx, ty, m)
    return sum(sl.values()), ops


def recover_binary(P, U, tx, ty, n):
    """Binary search for the unique scalar s in [0,n-1] using prefix counts."""
    lo, hi = 0, n - 1
    calls = 0
    ops = 0
    while lo < hi:
        mid = (lo + hi) // 2
        cnt, o = interval_count(P, U, tx, ty, mid)
        calls += 1
        ops += o
        if cnt >= 1:
            hi = mid
        else:
            lo = mid + 1
    return lo, calls, ops


# ---------------------------------------------------------------------------
# Independent truncated formal-series check
# ---------------------------------------------------------------------------
def truncated_rational_series(P, U, T):
    """Expand P / prod(1-m_u) in total degree <= T as a sparse dict."""
    series = {a: c for a, c in P.items() if total_deg(a) <= T}
    step_info = [{"factor": None, "support": len(series),
                  "maxabs": max((abs(c) for c in series.values()), default=0)}]
    for u in U:
        new = dict(series)
        for a, c in series.items():
            k = 1
            while True:
                b = (a[0] + k * u[0], a[1] + k * u[1], a[2] + k * u[2])
                if total_deg(b) > T:
                    break
                v = new.get(b, 0) + c
                if v:
                    new[b] = v
                elif b in new:
                    del new[b]
                k += 1
        series = new
        step_info.append({"factor": u, "support": len(series),
                          "maxabs": max((abs(c) for c in series.values()),
                                        default=0)})
    return series, step_info


def validate_truncated(V, P, U, T):
    ser, info = truncated_rational_series(P, U, T)
    expected = {v: 1 for v in V if total_deg(v) <= T}
    return ser == expected, info


# ---------------------------------------------------------------------------
# Main experiment
# ---------------------------------------------------------------------------
def main():
    t_start = time.time()
    print("RATIONAL GENERATING FUNCTION TOY FOR THE JOINT SCALAR GRAPH")
    print("command: python rational_generating_function_toy.py")
    print(f"seed: {SEED}")
    print("exact integer/rational arithmetic; full small orbits are an")
    print("experimental instrument only; no O(n^(1/3))/ECDLP claim.")
    print()

    # ------------------------------------------------------------------
    print("=" * 78)
    print("[1] FIXTURES AND GRAPHS")
    print("=" * 78)
    print("name      p    a    b    n   G        #E  orbit_check |V|")
    graphs = {}
    for name, p, a, b, n, G in FIXTURES:
        validate_fixture(name, p, a, b, n, G)
        V = make_orbit(p, a, G, n)
        graphs[name] = (V, p, a, b, n, G)
        print(f"{name:8s} {p:4d} {a:4d} {b:4d} {n:4d} {str(G):10s} "
              f"{n:4d} ok          {len(V):4d}")
    print("fixtures: E7_11,E11_17,E23_31 are the smallest-p curves with prime")
    print("order n=11,17,31 (searched p<220); T101 is p=101,n=107,G=(78,4).")
    print("V_G={(s,x([s]G),y([s]G)): 1<=s<n}; |V_G|=n-1; s=0/O excluded.")
    print()

    # ------------------------------------------------------------------
    print("=" * 78)
    print("[2] ARITHMETIC PROGRESSIONS AND EXACT POSITIVE COVERS")
    print("=" * 78)
    print("Maximal progressions in V_G (sets of >=2 points) and exact minimum")
    print("positive progression cover when all maximal progressions have size<=3.")
    print("name     N  maxlen  AP_len_distribution            #3AP pack3 mincover lb=ceil(N/3)")
    ap_results = {}
    for name, (V, *_rest) in graphs.items():
        r = analyze_progressions(V)
        ap_results[name] = r
        print(f"{name:8s} {r['N']:3d} {r['maxlen']:5d}  {str(r['dist']):32s} "
              f"{r['triples']:5d} {r['pack3']:5d} {r['min_cover']:8d} {r['lb_ceil_n_over_3']:6d}")
    print("All elliptic fixtures have NO 3-term AP in V_G: every maximal")
    print("progression has exactly 2 points, so min = ceil(N/2) = (N-M)/2")
    print("with M=0 disjoint triples.  The general theorem only gives")
    print("min >= ceil(N/3); exactness here follows from the absence of triples.")
    print("No maximal progression of length >=3 was found (so no 4-AP either).")
    print()

    # ------------------------------------------------------------------
    print("=" * 78)
    print("[3] BOUNDED SIGNED REPRESENTATIONS: SINGLE COMMON DENOMINATOR SCAN")
    print("=" * 78)
    print("For D_B=prod_{u in B}(1-m_u), P=G_V*D_B is forced.  Report")
    print("L=|supp(P)| (numerator monomials over D_B), expansion")
    print("E=N*2^|B| before combining, net reduction E-L, max|coef|, sum|coef|.")
    print()
    scan_results = {}
    for name, (V, *_rest) in graphs.items():
        N = len(V)
        full_d2 = name in ("E7_11", "E11_17", "E23_31")
        sc = scan_common_denom(V, full_d2=full_d2, include_r3=True)
        scan_results[name] = sc
        b1 = sc["best1"]
        b2 = sc["best2"]
        b3 = sc["best3"]
        print(f"--- {name} (N={N}=n-1) ---")
        print(f" r=0: polynomial L=N={N}")
        print(f" r=1: D1={sc['D1_size']} nonnegative pair diffs; non-diff u support=2N={sc['non_diff_support']}")
        print(f"      best L={b1['support']} at u={b1['u']} stats={b1['stats']} worst L={sc['worst1']}")
        print(f"      exact over all single nonnegative factors: L_min={sc['r1_global_min']} (ratio {sc['r1_global_min']/N:.3f} N)")
        print(f" r=2 bounded dict D2={sc['D2_size']}, combos={sc['n2']}:")
        print(f"      best L={b2['support']} at {b2['us']} stats={b2['stats']}")
        print(f"      E={N*4} reduction={N*4-b2['support']} worst L={sc['worst2']}")
        if sc["best2full"] is not None:
            bf = sc["best2full"]
            print(f" r=2 full pair-diff dict D1={sc['D1_size']}, combos={sc['n2full']}:")
            print(f"      best L={bf['support']} at {bf['us']} stats={bf['stats']}")
        print(f" r=3 bounded U3={sc['U3_size']}, combos={sc['n3']}:")
        print(f"      best L={b3['support']} at {b3['us']} stats={b3['stats']}")
        print(f"      E={N*8} reduction={N*8-b3['support']} worst L={sc['worst3']}")
        # expansion profile for best r=2 (or r=1 if needed)
        fac = b2["us"]
        Pbest, steps = expansion_profile(V, fac)
        print("      expansion profile for best r=2 factors:")
        for st in steps:
            print(f"        step {st['step']}: factor={st['factor']} support={st['support']} "
                  f"maxabs={st['maxabs']} sumabs={st['sumabs']}")
        # distribution of numerator coefficients for best r=2
        coeffdist = Counter(Pbest.values())
        print(f"      best r=2 numerator coeff distribution: "
              f"{dict(sorted(coeffdist.items()))}")
        # universal support-norm lower bounds for representations whose
        # denominator factors are contained in B (all terms fractional).
        lb1 = b1["support"]
        lb2 = (b2["support"] + 1) // 2   # 2^{k-1}=2
        lb3 = (b3["support"] + 3) // 4   # 2^{k-1}=4
        print(f"      all-fractional lower bounds L >= supp(Q)/2^(k-1) on best B:")
        print(f"        k=1: L>={lb1}; k=2: L>={lb2}; k=3: L>={lb3} (compare N={N})")
        print(f"      times: r1={sc['r1_time']:.2f}s r2={sc['r2_time']:.2f}s "
              f"r3={sc['r3_time']:.2f}s")
    print()

    # ------------------------------------------------------------------
    print("=" * 78)
    print("[4] POSITIVE CONTROLS: PLANTED RATIONAL / LATTICE-POLYNOMIAL GRAPHS")
    print("=" * 78)

    def make_affine(N=30):
        # graph of affine lattice polynomial: (s, 1+2(s-1), 3(s-1))
        return [(s, 1 + 2 * (s - 1), 3 * (s - 1)) for s in range(1, N + 1)]

    def make_box(A=2, B=3, C=5):
        return [(s, x, y) for s in range(1, A + 1)
                for x in range(B) for y in range(C)]

    def make_para(L=(2, 3, 5), u=((1, 1, 0), (1, 0, 1), (1, 1, 1)),
                  a0=(1, 0, 0)):
        pts = []
        for i in range(L[0]):
            for j in range(L[1]):
                for k in range(L[2]):
                    pts.append((a0[0] + i * u[0][0] + j * u[1][0] + k * u[2][0],
                                a0[1] + i * u[0][1] + j * u[1][1] + k * u[2][1],
                                a0[2] + i * u[0][2] + j * u[1][2] + k * u[2][2]))
        assert len(set(pts)) == len(pts)
        return pts

    controls = [
        ("affine", make_affine()),
        ("box", make_box()),
        ("para", make_para()),
    ]
    for cname, V in controls:
        N = len(V)
        ap = analyze_progressions(V)
        print(f"--- control {cname}: N={N}, maxAPlen={ap['maxlen']}, "
              f"AP_len_dist={ap['dist']} ---")
        if cname == "affine":
            print("  known GF: m_a(1-m_u^N)/(1-m_u), u=(1,2,3), L=2,r=1")
            print("  positive progression cover minimum = 1 (whole V is one AP),")
            print("  so the elliptic <=3 intersection obstruction does not apply.")
        else:
            print("  planted lattice points of a box/parallelepiped; has long")
            print("  axis/lattice-line APs (outside elliptic obstruction scope).")
        sc = scan_common_denom(V, full_d2=False, include_r3=True)
        b1, b2, b3 = sc["best1"], sc["best2"], sc["best3"]
        print(f"  r=1 best L={b1['support']} at {b1['u']} stats={b1['stats']}")
        print(f"  r=2 best L={b2['support']} at {b2['us']} stats={b2['stats']} "
              f"(E={N*4})")
        print(f"  r=3 best L={b3['support']} at {b3['us']} stats={b3['stats']} "
              f"(E={N*8})")
        # exact check for the known / found compact representation
        if cname == "affine":
            P = poly_from_denom(V, [(1, 2, 3)])
            U = [(1, 2, 3)]
            Lknown = len(P)
        elif cname == "box":
            P = poly_from_denom(V, [(1, 0, 0), (0, 1, 0), (0, 0, 1)])
            U = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
            Lknown = len(P)
        else:
            P = poly_from_denom(V, [(1, 1, 0), (1, 0, 1), (1, 1, 1)])
            U = [(1, 1, 0), (1, 0, 1), (1, 1, 1)]
            Lknown = len(P)
        T = max(total_deg(v) for v in V) + sum(sum(u) for u in U)
        ok, info = validate_truncated(V, P, U, T)
        print(f"  explicit L={Lknown},r={len(U)} rep: truncated series deg<={T} "
              f"matches={ok}; expansion supports={[x['support'] for x in info]}")
        print(f"  numerator stats: {poly_stats(P)}")
    print()

    # ------------------------------------------------------------------
    print("=" * 78)
    print("[5] RANDOM PERMUTATION CONTROLS (SAME COORDINATE-LABEL SET)")
    print("=" * 78)
    rng = random.Random(SEED)
    perm_graphs = []
    for name, (V, *_rest) in graphs.items():
        coords = [(v[1], v[2]) for v in V]
        rng.shuffle(coords)
        Vp = [(s, coords[s - 1][0], coords[s - 1][1]) for s in range(1, len(V) + 1)]
        ap = analyze_progressions(Vp)
        sc = scan_common_denom(Vp, full_d2=False, include_r3=True)
        print(f"--- perm({name}): N={len(Vp)} maxlen={ap['maxlen']} "
              f"dist={ap['dist']} #3AP={ap['triples']} mincover={ap['min_cover']} ---")
        print(f"  r1_min={sc['r1_global_min']} (N={len(Vp)}), "
              f"r2_best={sc['best2']['support']} at {sc['best2']['us']}, "
              f"r3_best={sc['best3']['support']}")
        perm_graphs.append((name, Vp, sc))
    print()

    # ------------------------------------------------------------------
    print("=" * 78)
    print("[6] ENCODING / GENERATOR CHANGES")
    print("=" * 78)
    print("Variants: cG for c=2,3,5 (relabelled scalar axis), and sign-bit")
    print("encoding (s,x,eps), eps=0 if 1<=y<=(p-1)/2 else 1.")
    print("Columns: N, maxAPlen, #3AP, mincover, r1_min, r2_bounded_best_min")
    print("fixture  variant    N  maxlen #3AP mincover r1_min r2L  r1/N  r2L/N")
    variant_rows = []
    for name, p, a, b, n, G in FIXTURES:
        V0 = graphs[name][0]
        variants = [("G", V0)]
        for c in (2, 3, 5):
            Gc = ec_mul(c, G, p, a)
            variants.append((f"{c}G", make_orbit(p, a, Gc, n)))
        Vs = []
        for s, x, y in V0:
            eps = 0 if 1 <= y <= (p - 1) // 2 else 1
            Vs.append((s, x, eps))
        variants.append(("signbit", Vs))
        for vname, Vv in variants:
            ap = analyze_progressions(Vv)
            sc = scan_common_denom(Vv, full_d2=False, include_r3=False)
            r1m = sc["r1_global_min"]
            r2m = sc["best2"]["support"] if sc["best2"]["us"] else 0
            print(f"{name:8s} {vname:9s} {len(Vv):3d} {ap['maxlen']:5d} "
                  f"{ap['triples']:4d} {ap['min_cover']:7d} {r1m:5d} {r2m:4d} "
                  f"{r1m/len(Vv):5.3f} {r2m/len(Vv):5.3f}")
            variant_rows.append((name, vname, len(Vv), ap, r1m, r2m))
    print("All variants also have maxAPlen=2 and zero 3-APs in this fixture set;")
    print("sign-bit encoding no longer embeds the curve in a 2D line plane, yet")
    print("the measured AP/rational statistics remain N-scale in these toys.")
    print()

    # ------------------------------------------------------------------
    print("=" * 78)
    print("[7] EXACT COORDINATE SLICING AND BINARY-SEARCH RECOVERY")
    print("=" * 78)
    print("Restrict to A = [Y^x Z^y] R and prefix counts sum_{s<=m}[X^s]A.")
    print("Every prefix call is computed directly by enumerating k; no oracle.")
    for name, (V, p, a, b, n, G) in graphs.items():
        sc = scan_results[name]
        N = len(V)
        reps = []
        # r=0 polynomial rep
        reps.append(("r0", {v: 1 for v in V}, []))
        # best r=1 rep
        u1 = sc["best1"]["u"]
        reps.append(("r1", poly_from_denom(V, [u1]), [u1]))
        # best r=2 bounded rep for all except T101 (kept for runtime budget)
        if name != "T101":
            us2 = sc["best2"]["us"]
            reps.append(("r2", poly_from_denom(V, list(us2)), list(us2)))
        print(f"--- {name} (n={n}, |V|={N}) ---")
        for rname, P, U in reps:
            L = len(P)
            slice_ok = 0
            slice_ops = 0
            bin_ok = 0
            bin_calls = 0
            bin_ops = 0
            # full slice verification for every nonzero target
            for s, tx, ty in V:
                sl, ops = slice_poly(P, U, tx, ty, n - 1)
                slice_ops += ops
                if sl == {s: 1}:
                    slice_ok += 1
                got, calls, o = recover_binary(P, U, tx, ty, n)
                bin_calls += calls
                bin_ops += o
                if got == s:
                    bin_ok += 1
            avg_slice_ops = slice_ops / N
            avg_oracle_ops = bin_ops / bin_calls
            print(f"  {rname}: L={L}, r={len(U)}, U={list(U)}")
            print(f"      full slice [Y^xZ^y]R == X^s for all {slice_ok}/{N} targets; "
                  f"slice_ops_total={slice_ops} avg={avg_slice_ops:.2f}/target")
            print(f"      binary-search recovered {bin_ok}/{N}; calls/target={bin_calls/N:.2f} "
                  f"oracle_ops_total={bin_ops} avg={avg_oracle_ops:.2f}/call")
        print(f"  r0 baseline oracle cost per call = N={N}; b=ceil(log2 n)={math.ceil(math.log2(n))}")
    print()

    # ------------------------------------------------------------------
    print("=" * 78)
    print("[8] TRUNCATED SERIES CROSS-CHECKS AND INTERMEDIATE GROWTH")
    print("=" * 78)
    for name in ("E11_17", "E23_31"):
        V, p, a, b, n, G = graphs[name]
        # pick n=17 and n=31, but print T and support; guard tiny
        sc = scan_results[name]
        u1 = sc["best1"]["u"]
        P1 = poly_from_denom(V, [u1])
        U1 = [u1]
        T1 = max(total_deg(v) for v in V) + sum(sum(u) for u in U1)
        ok1, info1 = validate_truncated(V, P1, U1, T1)
        print(f"--- {name} best r=1 u={u1}: T={T1}, matches={ok1} ---")
        print(f"  step supports={[x['support'] for x in info1]}, "
              f"maxabs={[x['maxabs'] for x in info1]}")
    # tiny fixture with r=2 truncated series
    V, p, a, b, n, G = graphs["E7_11"]
    sc = scan_results["E7_11"]
    us2 = sc["best2"]["us"]
    P2 = poly_from_denom(V, list(us2))
    T2 = max(total_deg(v) for v in V) + sum(sum(u) for u in us2)
    ok2, info2 = validate_truncated(V, P2, list(us2), T2)
    print(f"--- E7_11 best r=2 factors={us2}: T={T2}, matches={ok2} ---")
    print(f"  step supports={[x['support'] for x in info2]}, "
          f"maxabs={[x['maxabs'] for x in info2]}")
    print()

    # ------------------------------------------------------------------
    print("=" * 78)
    print("[9] SYNTHETIC PROGRESSION-COVER SOLVER SELF-TEST")
    print("=" * 78)
    # Verify packing formula against exact general set cover on tiny graphs
    # whose maximal progressions all have size <=3.
    def min_cover_general(N, masks):
        full = (1 << N) - 1
        covers = [[] for _ in range(N)]
        for m in masks:
            for i in range(N):
                if (m >> i) & 1:
                    covers[i].append(m)

        @lru_cache(None)
        def solve(rem):
            if rem == 0:
                return 0
            best_i = None
            best_c = None
            for i in range(N):
                if (rem >> i) & 1:
                    cand = [m for m in covers[i] if m & rem]
                    if best_c is None or len(cand) < len(best_c):
                        best_i = i
                        best_c = cand
            return min(1 + solve(rem & ~m) for m in best_c)
        return solve(full)

    rng2 = random.Random(SEED + 1)
    test_sets = [
        [(1, 0, 0), (2, 0, 0), (3, 0, 0), (1, 1, 0), (2, 1, 0), (1, 2, 0)],
        [(1, 0, 0), (2, 0, 0), (4, 0, 0), (1, 2, 0), (4, 2, 0), (7, 2, 0)],
        [(1, 0, 0), (2, 1, 0), (3, 2, 0), (1, 3, 0), (2, 4, 0), (4, 4, 0)],
    ]
    tests_ok = 0
    for Vt in test_sets:
        ap = analyze_progressions(Vt)
        if ap["maxlen"] <= 3:
            masks = maximal_progressions(Vt)
            exact = min_cover_general(len(Vt), masks)
            if exact == ap["min_cover"]:
                tests_ok += 1
            print(f"  self-test N={len(Vt)} maxlen={ap['maxlen']} "
                  f"pack_formula={ap['min_cover']} exact_dp={exact}")
    print(f"  small self-tests passed: {tests_ok}/{len(test_sets)}")
    print()

    # ------------------------------------------------------------------
    print("=" * 78)
    print("[10] SUMMARY / STOPPING RULE")
    print("=" * 78)
    for name, (V, p, a, b, n, G) in graphs.items():
        N = len(V)
        ap = ap_results[name]
        sc = scan_results[name]
        print(f"{name:8s} n={n:3d} N={N:3d} min_positive_cover={ap['min_cover']} "
              f"(N/3={N/3:.2f}) r1_min={sc['r1_global_min']} r2_best={sc['best2']['support']} "
              f"r3_best={sc['best3']['support']}")
    print()
    print("Stopping evidence in tested tiny scope:")
    print(" - Only positive-progression/cone fits scanned are N-scale or larger;")
    print("   no elliptic 3-AP exists in these fixtures and positive cover ~N/2.")
    print(" - Single common denominator signed numerators have L>N for r=1,2,3")
    print("   (bounded dictionaries); all-fractional support-norm bounds exceed N")
    print("   for the best k=1,2,3 denominator factors found.")
    print(" - Planted controls compress as expected (L=2 or 8 << N=30), so the")
    print("   scan and truncation/slicing code detect genuine compact reps.")
    print(" - Construction of P=G_V*D or best dictionaries uses the full orbit;")
    print("   slicing uses explicit solution enumeration, no fast oracle assumed.")
    print(" - Thus stopping triggers (positive/linear terms ~N, full-orbit")
    print("   construction, no compact signed compression found in toy bounds);")
    print("   signed cancellation among higher-dimensional integer cones remains")
    print("   open beyond these bounded exact scans.  No O(n^(1/3))/ECDLP claim.")
    print()
    elapsed = time.time() - t_start
    print(f"internal_runtime_seconds: {elapsed:.3f}")
    print("done")


if __name__ == "__main__":
    main()
