#!/usr/bin/env python3
"""
Deterministic finite regression checks for the adaptive-comparison bound

    P_success <= M/n + L D/n + L(2 sqrt(p)+1) D B^(h+r) sqrt(M)/n,
    B = 4 + 2 log p,   L = 2^h.

The checks are exact-or-floating finite identities on tiny F_p, Z_n and tiny
elliptic curves.  They support, but do not replace, the proof audit in
ADAPTIVE_COMPARISON_BOUND_VERIFY.md.

No existing files are read or modified.  Standard library only.
"""

import cmath
import math
import time

TWO_PI = 2.0 * math.pi
T0 = time.perf_counter()


def phase(fraction):
    """exp(2*pi*i*fraction)."""
    return cmath.exp(1j * TWO_PI * fraction)


# ---------------------------------------------------------------------------
# Tiny elliptic-curve arithmetic (short Weierstrass over prime F_p, p > 3)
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
        lam = (3 * x1 * x1 + a) * pow(2 * y1, -1, p) % p
    else:
        lam = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_mul(P, k, p, a):
    R = None
    A = P
    while k > 0:
        if k & 1:
            R = ec_add(R, A, p, a)
        A = ec_add(A, A, p, a)
        k >>= 1
    return R


def ec_points(p, a, b):
    pts = [None]
    for x in range(p):
        rhs = (x * x * x + a * x + b) % p
        for y in range(p):
            if (y * y - rhs) % p == 0:
                pts.append((x, y))
    return pts


# Five tiny ordinary prime-field prime-order fixtures used in prior workspace
# rational-agreement diagnostics, plus one curve with a proper subgroup.
FIXTURES = [
    ("E11_13", 11, 1, 6, 13, (2, 4)),
    ("E13_19", 13, 0, 2, 19, (1, 4)),
    ("E17_23", 17, 3, 5, 23, (1, 3)),
    ("E19_23", 19, 2, 9, 23, (0, 3)),
    ("E23_31", 23, 19, 9, 31, (0, 20)),
]


def validate_fixtures():
    print("=" * 78)
    print("0. Fixtures and finite-model sanity")
    print("=" * 78)
    for name, p, a, b, n, G in FIXTURES:
        pts = ec_points(p, a, b)
        assert len(pts) == n, (name, len(pts), n)
        assert ec_mul(G, n, p, a) is None
        orbit = [ec_mul(G, k, p, a) for k in range(n)]
        assert len(set(orbit)) == n
        print(f"  {name}: p={p}, n={n}, #E(F_p)={len(pts)}, G={G}, [n]G=O, "
              f"order(G)={n}: OK")

    # Proper prime-order subgroup example: E: y^2 = x^3 + x + 1 over F_5,
    # #E(F_5)=9, G=(2,1) of order 3, H=<G> is proper.
    p, a, b = 5, 1, 1
    pts = ec_points(p, a, b)
    assert len(pts) == 9
    G = (2, 1)
    assert ec_mul(G, 3, p, a) is None and G is not None
    print(f"  E5_9_subgroup: p={p}, #E(F_p)={len(pts)}, G={G} has order 3 "
          f"(proper subgroup H of order n=3): OK")


# ---------------------------------------------------------------------------
# 1. Fourier coefficients and l1 bounds for interval indicators on F_p
# ---------------------------------------------------------------------------

def interval_coeffs(p, lo, hi, complement=False):
    """Additive Fourier coefficients of 1_[lo,hi] (canonical reps) or complement.

    Returns list c[alpha], alpha=0..p-1, so that
        f(x) = sum_alpha c[alpha] exp(2*pi*i*alpha*x/p).
    """
    coeffs = []
    for alpha in range(p):
        s = 0j
        for x in range(lo, hi + 1):
            s += phase(-alpha * x / p)
        coeffs.append(s / p)
    if complement:
        coeffs[0] = 1.0 - coeffs[0]
        for alpha in range(1, p):
            coeffs[alpha] = -coeffs[alpha]
    return coeffs


def reconstruct_check(p, coeffs, indicator):
    maxerr = 0.0
    for x in range(p):
        val = 0j
        for alpha, c in enumerate(coeffs):
            val += c * phase(alpha * x / p)
        maxerr = max(maxerr, abs(val - indicator(x)))
    return maxerr


def check_interval_bounds():
    print()
    print("=" * 78)
    print("1. Interval-indicator Fourier expansion and l1 constant on F_p")
    print("=" * 78)
    primes = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 101]
    global_max_ratio = 0.0
    global_max_l1 = 0.0
    global_max_err = 0.0
    for p in primes:
        intervals = []
        if p <= 29:
            for lo in range(p):
                for hi in range(lo, p):
                    intervals.append((lo, hi))
        else:
            # deterministic representative set including empty/full/singletons
            candidates = [
                (0, 0), (0, p - 1), (0, 1), (0, p // 2), (1, p - 1),
                (p // 2, p // 2), (2, p - 3), (p // 3, 2 * p // 3),
                (p - 2, p - 1), (p // 4, p // 4 + 7),
            ]
            intervals = [(lo, hi) for lo, hi in candidates if 0 <= lo <= hi < p]
        max_l1 = 0.0
        max_err = 0.0
        for lo, hi in intervals:
            for comp in (False, True):
                c = interval_coeffs(p, lo, hi, complement=comp)
                if comp:
                    ind = lambda x, lo=lo, hi=hi: 0.0 if lo <= x <= hi else 1.0
                else:
                    ind = lambda x, lo=lo, hi=hi: 1.0 if lo <= x <= hi else 0.0
                err = reconstruct_check(p, c, ind)
                max_err = max(max_err, err)
                l1 = sum(abs(v) for v in c)
                max_l1 = max(max_l1, l1)
        bound = 2.0 + math.log(p)
        assert max_err < 1e-10, (p, max_err)
        assert max_l1 <= bound + 1e-10, (p, max_l1, bound)
        B = 4.0 + 2.0 * math.log(p)
        assert max_l1 < B
        global_max_l1 = max(global_max_l1, max_l1)
        global_max_err = max(global_max_err, max_err)
        global_max_ratio = max(global_max_ratio, max_l1 / bound)
        ntests = len(intervals) * 2
        print(f"  p={p:3d}: intervals(+complements) tested={ntests:4d}, "
              f"max l1={max_l1:.6f} <= 2+ln p={bound:.6f} < B={B:.6f}; "
              f"max recon err={max_err:.2e}")
    print(f"  Overall: max l1={global_max_l1:.6f}, max err={global_max_err:.2e}, "
          f"max l1/(2+ln p)={global_max_ratio:.6f} (all pass)")
    print("  Bound used in proof: l1(interval or complement) <= 2 + ln p < B.")


# ---------------------------------------------------------------------------
# 2. Canonical-lift (ramp) Fourier expansion and l1 bound
# ---------------------------------------------------------------------------

def lift_coeffs(p, n, a):
    """Fourier coeffs on additive F_p of x -> exp(2*pi*i*a*x/n), x=0..p-1."""
    coeffs = []
    for beta in range(p):
        s = 0j
        for x in range(p):
            s += phase(a * x / n - beta * x / p)
        coeffs.append(s / p)
    return coeffs


def check_lift_bounds():
    print()
    print("=" * 78)
    print("2. Canonical-lift factor x -> exp(2*pi*i*a*x/n) on F_p: Fourier l1")
    print("=" * 78)
    pairs = [
        (2, 3), (3, 2), (5, 7), (7, 5), (11, 13), (13, 19),
        (17, 23), (19, 23), (23, 31), (11, 11), (101, 107),
    ]
    overall = 0.0
    for p, n in pairs:
        if p <= 31 and n <= 31:
            alist = list(range(1, n))
        else:
            alist = [a for a in [1, 2, 3, 7, 17, 50, n - 1] if 1 <= a < n]
            alist = sorted(set(alist))
        max_l1 = 0.0
        max_err = 0.0
        for a in alist:
            c = lift_coeffs(p, n, a)
            # reconstruction
            for x in range(p):
                val = 0j
                for beta, cb in enumerate(c):
                    val += cb * phase(beta * x / p)
                target = phase(a * x / n)
                max_err = max(max_err, abs(val - target))
            l1 = sum(abs(v) for v in c)
            max_l1 = max(max_l1, l1)
        B = 4.0 + 2.0 * math.log(p)
        if p == n:
            assert max_l1 <= 1.0 + 1e-9, (p, n, max_l1)
            note = "p=n: single additive character, l1=1"
        else:
            bound = 3.0 + 2.0 * math.log(p)
            assert max_l1 <= bound + 1e-9, (p, n, max_l1, bound)
            note = f"max l1={max_l1:.6f} <= 3+2ln p={bound:.6f} < B={B:.6f}"
        assert max_err < 1e-9, (p, n, max_err)
        overall = max(overall, max_l1)
        print(f"  (p,n)=({p:3d},{n:3d}): tested a count={len(alist):2d}, "
              f"recon err={max_err:.1e}; {note}")
    print(f"  Overall max l1 over tested lift factors = {overall:.6f} "
          f"(proof bound 3+2ln p < B for p!=n; l1=1 for p=n).")


# ---------------------------------------------------------------------------
# 3. Z_n Fourier expansion, Parseval and Cauchy-Schwarz
# ---------------------------------------------------------------------------

def candidate_set(n, M, kind=0):
    if M <= 0:
        return []
    if kind == 0:
        # deterministic sparse-looking set via quadratic map modulo n
        vals = []
        i = 0
        while len(vals) < M:
            v = (3 * i * i + 5 * i + 1) % n
            if v not in vals:
                vals.append(v)
            i += 1
            if i > 10 * n + 10:
                for v in range(n):
                    if v not in vals:
                        vals.append(v)
                        if len(vals) == M:
                            break
                break
        return vals[:M]
    if kind == 1:
        return list(range(M))
    raise ValueError(kind)


def check_zn_fourier():
    print()
    print("=" * 78)
    print("3. Normalized Fourier expansion on Z_n, Parseval and Cauchy-Schwarz")
    print("=" * 78)
    max_parseval_err = 0.0
    max_recon_err = 0.0
    max_cs_ratio = 0.0
    npairs = 0
    for n in [5, 7, 11, 13, 17, 19, 23, 31, 107]:
        Ms = sorted(set([1, max(1, n // 3), max(1, n // 2)]))
        for M in Ms:
            for kind in (0, 1):
                C = candidate_set(n, M, kind)
                if len(set(C)) != len(C):
                    C = list(dict.fromkeys(C))
                Mc = len(C)
                Cset = set(C)
                W = [sum(phase(-xi * a / n) for a in C) for xi in range(n)]
                parseval_err = abs(sum(abs(w) ** 2 for w in W) - n * Mc)
                recon_err = 0.0
                for r in range(n):
                    val = sum(W[xi] * phase(xi * r / n) for xi in range(n)) / n
                    target = 1.0 if r in Cset else 0.0
                    recon_err = max(recon_err, abs(val - target))
                assert parseval_err < 1e-8, (n, C, parseval_err)
                assert recon_err < 1e-8, (n, C, recon_err)
                # Synthetic Cauchy-Schwarz check: |T(xi)| <= C0 for xi!=0.
                C0 = 1.7
                T = [0j] + [C0 * phase((xi * xi + 3 * xi + 1) / 7.0)
                             for xi in range(1, n)]
                lhs = abs(sum(W[xi] * T[xi] for xi in range(1, n)))
                rhs = n * C0 * math.sqrt(Mc)
                assert lhs <= rhs + 1e-8, (n, Mc, lhs, rhs)
                max_cs_ratio = max(max_cs_ratio, lhs / rhs)
                max_parseval_err = max(max_parseval_err, parseval_err)
                max_recon_err = max(max_recon_err, recon_err)
                npairs += 1
    print(f"  {npairs} deterministic (n,C) pairs over n in "
          f"[5,7,11,13,17,19,23,31,107]:")
    print(f"    max |sum_xi |W(xi)|^2 - n|C|| = {max_parseval_err:.2e}")
    print(f"    max reconstruction error of 1_C = {max_recon_err:.2e}")
    print(f"    max CS ratio |sum_(xi!=0) W T| / (n*C0*sqrt(|C|)) = "
          f"{max_cs_ratio:.6f} <= 1")


# ---------------------------------------------------------------------------
# 4. Kohel-Shparlinski character-sum bound on tiny curves
# ---------------------------------------------------------------------------

def make_ep_table(p):
    return [[phase(alpha * v / p) for v in range(p)] for alpha in range(p)]


def make_en_table(n):
    return [[phase(xi * k / n) for k in range(n)] for xi in range(n)]


def ks_test_function(name, p, n, values, D, en, ep, max_ratio_holder):
    """values[k] in F_p or None (pole), k=0..n-1; D=deg(f)_infty."""
    assert D < p
    worst = 0.0
    worst_tuple = None
    for xi in range(n):
        for alpha in range(1, p):
            S = 0j
            row_ep = ep[alpha]
            row_en = en[xi]
            for k, v in enumerate(values):
                if v is not None:
                    S += row_en[k] * row_ep[v]
            aS = abs(S)
            bound = 2.0 * D * math.sqrt(p)
            assert aS <= bound + 1e-7, (name, D, xi, alpha, aS, bound)
            ratio = aS / bound if bound > 0 else 0.0
            if ratio > worst:
                worst = ratio
                worst_tuple = (xi, alpha, aS)
    max_ratio_holder[0] = max(max_ratio_holder[0], worst)
    return worst, worst_tuple


def check_ks():
    print()
    print("=" * 78)
    print("4. Kohel-Shparlinski character-sum bound on tiny curves/groups")
    print("=" * 78)
    max_ratio = [0.0]
    total_functions = 0
    for name, p, a, b, n, G in FIXTURES:
        pts = [ec_mul(G, k, p, a) for k in range(n)]
        en = make_en_table(n)
        ep = make_ep_table(p)
        # Coordinate functions x (D=2), y (D=3)
        xvals = [None if P is None else P[0] for P in pts]
        yvals = [None if P is None else P[1] for P in pts]
        ks_test_function(f"{name}:x", p, n, xvals, 2, en, ep, max_ratio)
        ks_test_function(f"{name}:y", p, n, yvals, 3, en, ep, max_ratio)
        total_functions += 2
        # All nonconstant linear combinations u*x + v*y (D=2 if v=0 else 3)
        for u in range(p):
            for v in range(p):
                if u == 0 and v == 0:
                    continue
                vals = []
                for k in range(n):
                    if pts[k] is None:
                        vals.append(None)
                    else:
                        xk, yk = pts[k]
                        vals.append((u * xk + v * yk) % p)
                D = 3 if v != 0 else 2
                ks_test_function(f"{name}:{u}x+{v}y", p, n, vals, D,
                                 en, ep, max_ratio)
                total_functions += 1
        # Rational functions 1/(x-t), pole degree 2, including non-O poles
        for t in range(p):
            vals = []
            for k in range(n):
                if pts[k] is None:
                    vals.append(None)
                else:
                    den = (pts[k][0] - t) % p
                    if den == 0:
                        vals.append(None)
                    else:
                        vals.append(pow(den, -1, p))
            ks_test_function(f"{name}:1/(x-{t})", p, n, vals, 2,
                             en, ep, max_ratio)
            total_functions += 1
        # A couple of higher-degree (D=4) functions at O only
        vals = [None if P is None else (P[0] * P[0]) % p for P in pts]
        ks_test_function(f"{name}:x^2", p, n, vals, 4, en, ep, max_ratio)
        total_functions += 1
        if 4 < p:
            vals = []
            for P in pts:
                if P is None:
                    vals.append(None)
                else:
                    vals.append((P[0] * P[0] + P[1]) % p)
            ks_test_function(f"{name}:x^2+y", p, n, vals, 4, en, ep, max_ratio)
            total_functions += 1
        # Constant function: KS not applicable (D=0), but our proof's
        # constant-combination handling is that for xi!=0 the full sum is 0.
        c = 1 % p
        max_const_nontriv = 0.0
        const_trivial = None
        for xi in range(n):
            for alpha in range(1, p):
                S = sum(en[xi][k] * ep[alpha][c] for k in range(n))
                if xi == 0:
                    const_trivial = abs(S)
                else:
                    max_const_nontriv = max(max_const_nontriv, abs(S))
        assert max_const_nontriv < 1e-8
        assert abs(const_trivial - n) < 1e-8
        print(f"  {name}: tested x, y, all 120 nonconstant ux+vy, 11 functions "
              f"1/(x-t), x^2, x^2+y; max |S|/(2D sqrt p)={max_ratio[0]:.6f} "
              f"on this curve")
        print(f"    constant f: |S(xi=0)|={const_trivial:.1f}=n (not KS; "
              f"xi=0 handled by main term), max |S(xi!=0)|="
              f"{max_const_nontriv:.1e} (exact zero as used)")
    # Proper subgroup H order 3 inside E(F_5) of order 9
    p, a, b, n = 5, 1, 1, 3
    G = (2, 1)
    pts = [ec_mul(G, k, p, a) for k in range(n)]
    en = make_en_table(n)
    ep = make_ep_table(p)
    xvals = [None if P is None else P[0] for P in pts]
    yvals = [None if P is None else P[1] for P in pts]
    r1, t1 = ks_test_function("E5_subgroup:x", p, n, xvals, 2, en, ep, max_ratio)
    r2, t2 = ks_test_function("E5_subgroup:y", p, n, yvals, 3, en, ep, max_ratio)
    total_functions += 2
    print(f"  Proper subgroup H=< (2,1)> of order n=3 in E(F_5), #E=9: "
          f"x ratio={r1:.6f}, y ratio={r2:.6f}; all xi in Z_3, alpha!=0 pass.")
    print(f"  Total nonconstant function/curve/groups tests: {total_functions}; "
          f"overall max |S|/(2D sqrt p)={max_ratio[0]:.6f} <= 1.")


# ---------------------------------------------------------------------------
# 5. Exact toy decision trees / lifted outputs on E(F_11), n=13
# ---------------------------------------------------------------------------

def coeffs_of_outcome(p, lo, hi, outcome_positive):
    """Indicator of interval [lo,hi] (positive) or its complement."""
    return interval_coeffs(p, lo, hi, complement=not outcome_positive)


def mode_candidate_set(residuals, M):
    """Choose a fixed residual set of size M maximizing captured count,
    deterministic tie-break by residual value."""
    counts = {}
    for r in residuals:
        counts[r] = counts.get(r, 0) + 1
    items = sorted(counts.items(), key=lambda kv: (-kv[1], kv[0]))
    return sorted([r for r, _ in items[:M]])


def check_toy_trees():
    print()
    print("=" * 78)
    print("5. Exact toy decision trees and lifted outputs on E11_13 (p=11, n=13)")
    print("=" * 78)
    p, a, b, n, G = 11, 1, 6, 13, (2, 4)
    pts = [ec_mul(G, k, p, a) for k in range(n)]
    xval = [None if P is None else P[0] for P in pts]
    yval = [None if P is None else P[1] for P in pts]
    en = make_en_table(n)
    ep = make_ep_table(p)
    B = 4.0 + 2.0 * math.log(p)

    def report_config(title, h, r, M, D, successful_good, bad_count,
                      leaf_counts, leaf_degrees):
        L = 2 ** h
        C_thm = (2.0 * math.sqrt(p) + 1.0) * D * (B ** (h + r))
        good_bound = M + L * C_thm * math.sqrt(M)
        count_bound = good_bound + L * D
        prob_bound = count_bound / n
        assert successful_good <= good_bound + 1e-7, (
            title, successful_good, good_bound)
        assert bad_count <= L * D, (title, bad_count, L * D)
        assert (successful_good + bad_count) / n <= prob_bound + 1e-12
        print(f"  {title}")
        print(f"    h={h}, L={L}, r={r}, M={M}, D={D}, D<p={D < p}, "
              f"B={B:.6f}, (2sqrt p+1)D B^(h+r)={C_thm:.4f}")
        print(f"    exact good-success count={successful_good}, "
              f"good bound M+L*C*sqrt(M)={good_bound:.4f}; "
              f"exact bad count={bad_count} <= LD={L * D}; "
              f"count<= {count_bound:.4f}, P<={prob_bound:.6f}")
        print(f"    leaf good inputs={leaf_counts}, path degrees={leaf_degrees}: OK")

    # Config A: h=0, r=0, fixed candidate set of size 2.
    M = 2
    C = {0, 3}
    succ = sum(1 for k in range(n) if k in C)
    assert succ == 2
    report_config("Config A: h=0, r=0, fixed residual set C={0,3}",
                  0, 0, M, 0, succ, 0, [n], [0])

    # Config B: h=0, r=1, output k = c0 + c1*lift(x(P)) + a.
    # f_out=x has pole at O (D=2); bad={0}.  M=2.
    c0, c1 = 1, 4
    M = 2
    D = 2
    residuals = []
    for k in range(n):
        if xval[k] is not None:
            R = (k - c0 - c1 * xval[k]) % n
            residuals.append(R)
    C = mode_candidate_set(residuals, M)
    succ = 0
    residuals_by_leaf = []
    for k in range(n):
        if xval[k] is None:
            continue
        R = (k - c0 - c1 * xval[k]) % n
        residuals_by_leaf.append(R)
        if R in C:
            succ += 1
    report_config("Config B: h=0, r=1, output c0+c1*lift(x), f_out=x",
                  0, 1, M, D, succ, 1, [n - 1], [D])

    # Config C: h=1, r=0, root test lift(x(P)) in [0,4] vs complement,
    # fixed candidate set size 2 per leaf (maximizing count for test).
    h, r, M = 1, 0, 2
    D = 2
    L = 2
    leaves = [[] for _ in range(L)]
    for k in range(n):
        if xval[k] is None:
            continue
        leaf = 0 if xval[k] <= 4 else 1
        leaves[leaf].append(k)
    succ = 0
    for leaf in range(L):
        counts = {k: 1 for k in leaves[leaf]}
        items = sorted(counts.items(), key=lambda kv: (-kv[1], kv[0]))
        C_leaf = {k for k, _ in items[:M]}
        succ += sum(1 for k in leaves[leaf] if k in C_leaf)
    report_config("Config C: h=1, r=0, test lift(x)<=4, fixed leaf candidate sets",
                  h, r, M, D, succ, 1, [len(v) for v in leaves], [D, D])

    # Config D: h=1, r=1, M=2; root test lift(x) in [0,4], output
    # c0 + c1*lift(y(P)) + residual a.  D = deg(x)+deg(y)=2+3=5 < p.
    c0, c1 = 2, 3
    h, r, M = 1, 1, 2
    D = 5
    L = 2
    leaves = [[] for _ in range(L)]
    bad = 0
    for k in range(n):
        if xval[k] is None or yval[k] is None:
            bad += 1
            continue
        leaf = 0 if xval[k] <= 4 else 1
        leaves[leaf].append(k)
    succ = 0
    leaf_C = []
    for leaf in range(L):
        residuals = []
        Rmap = {}
        for k in leaves[leaf]:
            R = (k - c0 - c1 * yval[k]) % n
            residuals.append(R)
            Rmap[k] = R
        C_leaf = mode_candidate_set(residuals, M)
        leaf_C.append(C_leaf)
        succ += sum(1 for k in leaves[leaf] if Rmap[k] in set(C_leaf))
    assert bad == 1
    report_config("Config D: h=1, r=1, test lift(x)<=4, output c0+c1*lift(y)",
                  h, r, M, D, succ, bad, [len(v) for v in leaves], [D, D])

    # Exact Fourier-expansion identity for Config D, leaves 0 and 1,
    # every xi in Z_n, by direct sum over all p^(h+r)=11^2 frequency pairs.
    # This verifies: product of interval indicator and lift factor, canonical
    # lift DFT, leaf g_ell expansion, and the zero-pole restriction.
    I_lo, I_hi = 0, 4
    # coefficients a_leaf(alpha), b_xi(beta)
    a_leaf = [
        coeffs_of_outcome(p, I_lo, I_hi, True),   # leaf 0: interval
        coeffs_of_outcome(p, I_lo, I_hi, False),  # leaf 1: complement
    ]
    # precompute inner[xi][alpha][beta] = sum_{k=1}^{12} e_n(xi k) e_p(alpha x_k + beta y_k)
    inner = {}
    for xi in range(n):
        mat = [[0j] * p for _ in range(p)]
        for alpha in range(p):
            for beta in range(p):
                s = 0j
                for k in range(1, n):  # k=0 is O, excluded pole for x,y
                    s += en[xi][k] * phase((alpha * xval[k] + beta * yval[k]) / p)
                mat[alpha][beta] = s
        inner[xi] = mat
    max_identity_err = 0.0
    max_T = 0.0
    max_l1_prod_ratio = 0.0
    for leaf in range(2):
        for xi in range(n):
            # b_xi(beta) for function x -> e_n(-xi*c1*x)
            bcoef = lift_coeffs(p, n, (-xi * c1) % n)
            # direct T
            T_direct = 0j
            for k in leaves[leaf]:
                R = (k - c0 - c1 * yval[k]) % n
                T_direct += phase(xi * R / n)
            # expanded T: e_n(-xi*c0) sum_{alpha,beta} a_leaf(leaf)[alpha] bcoef[beta] inner
            T_exp = 0j
            for alpha in range(p):
                ca = a_leaf[leaf][alpha]
                if ca == 0:
                    continue
                for beta in range(p):
                    cb = bcoef[beta]
                    if cb == 0:
                        continue
                    T_exp += ca * cb * inner[xi][alpha][beta]
            T_exp *= phase((-xi * c0) / n)
            max_identity_err = max(max_identity_err, abs(T_direct - T_exp))
            max_T = max(max_T, abs(T_direct))
            l1prod = (sum(abs(v) for v in a_leaf[leaf]) *
                      sum(abs(v) for v in bcoef))
            max_l1_prod_ratio = max(max_l1_prod_ratio, l1prod / (B ** (h + r)))
    assert max_identity_err < 1e-9, max_identity_err
    assert max_T <= (2.0 * math.sqrt(p) + 1.0) * D * (B ** (h + r)) + 1e-7
    assert max_l1_prod_ratio <= 1.0 + 1e-9
    print(f"  Config D full Fourier identity (both leaves, all xi, p^2=121 tuples):")
    print(f"    max |T_direct(xi) - T_expanded(xi)| = {max_identity_err:.2e}")
    print(f"    max |T_leaf(xi)| = {max_T:.4f} <= (2sqrt p+1)D B^2 = "
          f"{(2*math.sqrt(p)+1)*D*B*B:.4f}")
    print(f"    max (l1(interval)*l1(lift))/B^(h+r) = {max_l1_prod_ratio:.6f} <= 1")

    # Config E: h=2, r=1, adaptive depth-2 tree:
    # root test lift(x)<=4; if x<=4 test lift(y)<=5, else test lift(y)<=7.
    # Output at each leaf c0 + c1*lift(x) + residual, M=2.
    # Path D = 2 (x test) + 3 (y test) + 2 (output x) = 7 < p=11.
    h, r, M = 2, 1, 2
    D = 7
    L = 4
    c0, c1 = 5, 2
    bad = 0
    leaves = [[] for _ in range(L)]
    for k in range(n):
        if xval[k] is None or yval[k] is None:
            bad += 1
            continue
        root = 0 if xval[k] <= 4 else 1
        if root == 0:
            child = 0 if yval[k] <= 5 else 1
            leaf = 0 + child  # leaves 0,1
        else:
            child = 0 if yval[k] <= 7 else 1
            leaf = 2 + child  # leaves 2,3
        leaves[leaf].append(k)
    succ = 0
    for leaf in range(L):
        Rmap = {}
        residuals = []
        for k in leaves[leaf]:
            R = (k - c0 - c1 * xval[k]) % n
            Rmap[k] = R
            residuals.append(R)
        C_leaf = set(mode_candidate_set(residuals, M))
        succ += sum(1 for k in leaves[leaf] if Rmap[k] in C_leaf)
    assert bad == 1
    report_config("Config E: h=2, r=1, adaptive x then y thresholds, output lift(x)",
                  h, r, M, D, succ, bad, [len(v) for v in leaves],
                  [D] * 4)
    print("  Note: on n=13 the numerical RHS is far above 1 because the error "
          "term has the constant (2sqrt p+1) D B^(h+r); these toy checks verify "
          "the proof's intermediate identities/inequalities, not tightness.")


# ---------------------------------------------------------------------------
# 6. Consequence algebra and asymptotic parameter examples
# ---------------------------------------------------------------------------

def check_consequence_algebra():
    print()
    print("=" * 78)
    print("6. Consequence algebra and parameter scaling")
    print("=" * 78)
    print("  Write E0 = L D B^(h+r), sqrt(p)=n^(1/2+eps_p), "
          "sqrt(M)=n^(1/3+eps_M), E0=n^(eps_E):")
    print("    main term / n = E0*(2sqrt p+1)*sqrt(M)/n")
    print("                  = n^(-1/6) * n^(eps_p+eps_M+eps_E+o(1)).")
    print("    M/n = n^(-1/3+o(1)); LD/n <= E0/n = n^(-1+o(1)).")
    print("    Hence E0=n^o(1), M<=n^(2/3+o(1)), p=n^(1+o(1))"
          " => P_success<=n^(-1/6+o(1)).")
    print("  Algebraic exponent for main term: 1/2 + 1/3 - 1 = -1/6. OK")
    # Verify exponent arithmetic exactly with Fraction.
    from fractions import Fraction
    exp_main = Fraction(1, 2) + Fraction(1, 3) - 1
    assert exp_main == Fraction(-1, 6)
    exp_M = Fraction(2, 3) - 1
    assert exp_M == Fraction(-1, 3) and exp_M <= exp_main
    print(f"  Exact rational exponent check: main={exp_main}, M/n={exp_M}; "
          f"{exp_M} <= {exp_main}. OK")

    # Illustrative finite-n parameter choices satisfying the hypotheses
    # eventually (asymptotic o(1) statements are about n -> infinity).
    for log10n in (100, 10000):
        ln_n = log10n * math.log(10)
        ln_ln_n = math.log(ln_n)
        # h = r = floor(sqrt(ln n / ln ln n)), D = ceil(exp(sqrt(ln n)))
        h = max(1, int(math.sqrt(ln_n / ln_ln_n)))
        r = h
        D = math.ceil(math.exp(math.sqrt(ln_n)))
        L = 2 ** h
        Bapprox = 4.0 + 2.0 * ln_n  # log p ~ log n
        log_E = math.log(L) + math.log(D) + (h + r) * math.log(Bapprox)
        log_L = math.log(L)
        print(f"  Example n=10^{log10n} (p~n): h=r={h}, L=2^h={L}, "
              f"D~exp(sqrt(ln n))={D:.3e}; ln(L)/ln(n)={log_L/ln_n:.4f}, "
              f"ln(D)/ln(n)={math.log(D)/ln_n:.4f}, "
              f"ln(E0)/ln(n)={log_E/ln_n:.4f}; "
              f"bound exponent -1/6+ln(E0)/ln(n)="
              f"{-1/6 + log_E/ln_n:.4f}")
    print("  Nontrivial regime: h+r=o(log n/log log n), D=n^o(1), "
          "L=2^h => E0=n^o(1).")
    print("  Consequence needs p=n^(1+o(1)); automatic if #E(F_p)=n is prime "
          "(Hasse), not automatic if n is only a small prime-order subgroup.")


def main():
    validate_fixtures()
    check_interval_bounds()
    check_lift_bounds()
    check_zn_fourier()
    check_ks()
    check_toy_trees()
    check_consequence_algebra()
    elapsed = time.perf_counter() - T0
    print()
    print("=" * 78)
    print(f"ALL DETERMINISTIC CHECKS PASSED (runtime {elapsed:.3f} s)")
    print("=" * 78)


if __name__ == "__main__":
    main()
