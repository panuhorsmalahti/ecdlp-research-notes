#!/usr/bin/env python3
"""
Degree-branching frontier for the verified adaptive-coordinate bound

    P_success <= M/n + L D/n + L (2 sqrt(p)+1) D B^(h+r) sqrt(M) / n,
    L = 2^h,  B = 4 + 2 ln p,  D < p,  p = n^(1+o(1)).

Deterministic, standard library only.  Produces exact rational exponent scans,
constant/log checks, finite-n threshold tables, finite Fourier l1 checks,
toy-curve bound checks, and BSGS/rho/trivial-enumeration comparisons.

No existing workspace file is read or modified.
No O(n^(1/3)) or ECDLP claim is made.
"""

import cmath
import math
import time
from fractions import Fraction as F

T0 = time.perf_counter()
TWO_PI = 2.0 * math.pi


def phase(frac):
    return cmath.exp(1j * TWO_PI * frac)


def fs(x):
    """Format Fraction/int/None compactly."""
    if x is None:
        return "none"
    if isinstance(x, F):
        return str(x.numerator) if x.denominator == 1 else f"{x.numerator}/{x.denominator}"
    return str(x)


def hdr(title):
    print()
    print("=" * 88)
    print(title)
    print("=" * 88)


# ---------------------------------------------------------------------------
# Exact rational exponent scan for the frontier
# ---------------------------------------------------------------------------

def exact_frontier_scan():
    hdr("1. Exact rational exponent frontier scan (c in [0,1], s in [0,1/2])")
    print("Definitions:  M=n^c,  K0=L D B^(h+r)=n^s,  Kfull=(2 sqrt(p)+1) K0;")
    print("p=n^(1+o(1)); exponents (ignoring o(1) and constants):")
    print("  e_M   = c - 1                 (M/n term)")
    print("  e_D   = lambda - 1 <= s - 1   (LD/n term; lambda=log_n(LD)<=s)")
    print("  e_K   = s + c/2 - 1/2         (main KS term)")
    print("  delta_bg(c,s) = -e_K = 1/2 - s - c/2  (guaranteed success exponent).")
    print("  excluded for P<=n^(-delta): c + 2s <= 1 - 2 delta")
    print("  constant-success excluded:  c + 2s < 1")

    cs = [F(k, 12) for k in range(13)]          # 0 .. 1
    ss = [F(k, 24) for k in range(13)]          # 0 .. 1/2
    checks = 0
    eq_m = []
    for c in cs:
        for s in ss:
            eM = c - 1
            eD = s - 1
            eK = s + c / 2 - F(1, 2)
            dBG = F(1, 2) - s - c / 2
            assert eK >= eM and eK >= eD, (c, s, eK, eM, eD)
            assert eK == -dBG
            assert (dBG > 0) == (c + 2 * s < 1)
            for delta in (F(1, 24), F(1, 12), F(1, 6), F(1, 4)):
                assert (dBG >= delta) == (c + 2 * s <= 1 - 2 * delta)
                # threshold s* = 1/2 - c/2 - delta
                assert (s <= F(1, 2) - c / 2 - delta) == (c + 2 * s <= 1 - 2 * delta)
            # balance point c_bal = 1 + 2s solves eM=eK; delta_bg there = -2s
            cbal = 1 + 2 * s
            assert cbal - 1 == s + cbal / 2 - F(1, 2)
            assert F(1, 2) - s - cbal / 2 == -2 * s
            if eK == eM:
                eq_m.append((c, s))
            checks += 1
    print(f"Exact grid checks passed: {len(cs)} x {len(ss)} = {checks} points.")
    print(f"Points with e_K=e_M: {[(fs(c),fs(s)) for c,s in eq_m]} "
          "(expected only (c,s)=(1,0) on grid)")

    # Boundary table by c
    print()
    print("Table 1. Boundary s_*(c,delta) = (1 - c - 2 delta)/2 "
          "(max s for target exponent delta; none if negative).")
    print("For constant success replace delta by 0+ (strict): s < (1-c)/2.")
    targs = [F(1, 6), F(1, 12), F(1, 24)]
    crows = [F(0), F(1, 12), F(1, 6), F(1, 4), F(1, 3), F(1, 2),
             F(2, 3), F(3, 4), F(5, 6), F(11, 12), F(1)]
    print(f"{'c':>7} | {'s_const=(1-c)/2':>16} | {'s*(d=1/6)':>10} | "
          f"{'s*(d=1/12)':>11} | {'s*(d=1/24)':>11} | {'delta_bg at s=0':>15}")
    print("-" * 88)
    for c in crows:
        sc = (1 - c) / 2
        vals = []
        for d in targs:
            v = (1 - c - 2 * d) / 2
            vals.append(fs(v) if v >= 0 else "none")
        print(f"{fs(c):>7} | {fs(sc):>16} | {vals[0]:>10} | {vals[1]:>11} | "
              f"{vals[2]:>11} | {fs(sc):>15}")

    # Excluded region by s
    print()
    print("Table 2. Excluded c-region for each s: constant success c < 1-2s;")
    print("target delta: c <= 1-2s-2delta (equality gives n^(-delta+o(1))).")
    srows = [F(0), F(1, 24), F(1, 12), F(1, 6), F(1, 4), F(1, 3), F(5, 12), F(1, 2)]
    print(f"{'s':>6} | {'constant success':>18} | {'delta=1/6':>18} | "
          f"{'delta=1/12':>18} | {'delta=1/24':>18}")
    print("-" * 88)

    def region(cmax, strict=False):
        if cmax < 0:
            return "none"
        if cmax == 0:
            return "c=0 (o(1))"
        return ("c < " if strict else "c <= ") + fs(cmax)

    for s in srows:
        print(f"{fs(s):>6} | {region(1-2*s, True):>18} | "
              f"{region(1-2*s-F(1,3)):>18} | {region(1-2*s-F(1,6)):>18} | "
              f"{region(1-2*s-F(1,12)):>18}")

    # Candidate M regimes
    print()
    print("Table 3. Candidate-size regimes M=n^c: max s for constant success,")
    print("guaranteed exponent at s=0, and max s for target delta=1/6 and 1/12.")
    mrows = [(F(0), "M=1"), (F(1, 4), "n^1/4"), (F(1, 3), "n^1/3"),
             (F(1, 2), "n^1/2"), (F(2, 3), "n^2/3"), (F(3, 4), "n^3/4"),
             (F(5, 6), "n^5/6 (eps=1/6)"), (F(11, 12), "n^(1-1/12)"),
             (F(99, 100), "n^(1-1/100)"), (F(1), "M=n (trivial)")]
    print(f"{'c':>8} | {'candidate M':>16} | {'s_const':>8} | {'delta_bg(s=0)':>13} | "
          f"{'s*(d=1/6)':>9} | {'s*(d=1/12)':>10}")
    print("-" * 88)
    for c, desc in mrows:
        sc = (1 - c) / 2
        s16 = F(1, 2) - c / 2 - F(1, 6)
        s12 = F(1, 2) - c / 2 - F(1, 12)
        print(f"{fs(c):>8} | {desc:>16} | {fs(sc):>8} | {fs(sc):>13} | "
              f"{(fs(s16) if s16 >= 0 else 'none'):>9} | "
              f"{(fs(s12) if s12 >= 0 else 'none'):>10}")

    # Optimizing over M / balancing table
    print()
    print("Table 4. Balance point M_bal: e_M=e_K => c_bal=1+2s,")
    print("M_bal=n^(1+2s), P_bal exponent=2s.  Best bound over M: M=1,")
    print("delta_max(s)=1/2-s.  Also c_max(s,delta=1/6)=1-2s-1/3.")
    print(f"{'s':>6} | {'c_bal':>7} | {'P_bal exp':>9} | {'delta_max(s)':>12} | "
          f"{'c_max(d=1/6)':>12} | {'c_max(d=1/12)':>13}")
    print("-" * 88)
    for s in srows:
        print(f"{fs(s):>6} | {fs(1+2*s):>7} | {fs(2*s):>9} | {fs(F(1,2)-s):>12} | "
              f"{region(1-2*s-F(1,3)).replace('c <= ','').replace('c < ','<'):>12} | "
              f"{region(1-2*s-F(1,6)).replace('c <= ','').replace('c < ','<'):>13}")


# ---------------------------------------------------------------------------
# Constants B and natural-log checks
# ---------------------------------------------------------------------------

def constant_tables():
    hdr("2. Constants B=4+2 ln p, Fourier l1 bounds, and natural-log scaling")
    primes = [2, 3, 5, 7, 11, 13, 101, 1009, 10007, 1000003, 1000000007]
    print("Check B > 3+2 ln p > 2+ln p for every prime (natural logs).")
    print(f"{'p':>11} | {'ln p':>10} | {'B':>11} | {'2+ln p':>10} | "
          f"{'3+2ln p':>11} | {'B-(3+2lnp)':>10} | {'lnB/lnlnp':>10}")
    print("-" * 88)
    for p in primes:
        lp = math.log(p)
        B = 4.0 + 2.0 * lp
        b_int = 2.0 + lp
        b_lift = 3.0 + 2.0 * lp
        assert b_int < b_lift < B
        ratio = math.log(B) / math.log(lp) if lp > 1.0 else float("nan")
        print(f"{p:>11} | {lp:>10.6f} | {B:>11.6f} | {b_int:>10.6f} | "
              f"{b_lift:>11.6f} | {B-b_lift:>10.6f} | {ratio:>10.6f}")
    print("Asymptotically ln B = ln(4+2 ln p) = ln ln p + ln 2 + o(1) ~ ln ln n,")
    print("so log_n B -> 0 like ln ln n / ln n; B itself grows like 2 ln n.")

    print()
    print("Table 5. Finite-n natural-log threshold for h+r = floor(alpha*ln n/ln ln n),")
    print("D=1, p=n.  s_exact = [h ln2 + (h+r) ln B]/ln n.  Split h=t,r=0 (L=2^t)")
    print("vs h=0,r=t (L=1) shows the finite-n L contribution.")
    nvals = [10**6, 10**12, 10**18, 10**24, 10**36, 10**48]
    print(f"{'n':>6} | {'ln n':>8} | {'ln n/lnln n':>11} | {'lnB/lnln n':>10} | "
          f"{'t(a=1/6)':>8} | {'s_h(t)':>8} | {'s_r(t)':>8} | "
          f"{'t_max(c=2/3,d=0)':>16} | {'t_asym':>7}")
    print("-" * 100)
    for n in nvals:
        lnn = math.log(n)
        lnln = math.log(lnn)
        ratio = lnn / lnln
        Bn = 4.0 + 2.0 * lnn
        lnB = math.log(Bn)
        t = int(ratio / 6.0)
        s_h = (t * math.log(2.0) + t * lnB) / lnn
        s_r = (t * lnB) / lnn
        # exact threshold for c=2/3, delta=0, D=1, split h=t,r=0
        tmax = int(math.floor((lnn / 6.0) / (math.log(2.0) + lnB)))
        tasym = int(math.floor(ratio / 6.0))
        print(f"1e{int(round(math.log10(n))):<5} | {lnn:>8.2f} | {ratio:>11.4f} | "
              f"{lnB/lnln:>10.4f} | {t:>8d} | {s_h:>8.4f} | {s_r:>8.4f} | "
              f"{tmax:>16d} | {tasym:>7d}")
    print("Finite-n correction: lnB/lnln n = 1 + ln2/lnln n + o(1/lnln n) > 1, so")
    print("t=floor(alpha ln n/lnln n) often has s_exact > alpha; at n=1e12 the")
    print("h+r=1, c=2/3, D=1 point is already slightly beyond the asymptotic boundary.")
    print("As n grows, s_exact -> alpha and the boundary s=alpha is recovered.")

    print()
    print("Table 6. Linear h+r: t=ceil(beta ln n), D=1, h=t,r=0 (p=n).")
    print("s_exact = t(ln2+lnB)/ln n = beta(lnB+ln2) -> theta(log log n).")
    print(f"{'n':>6} | {'ln n':>8} | {'s(t=0.1 ln n)':>14} | {'s(t=1.0 ln n)':>14} | "
          f"{'2s>=1 (vacuous even c=0)?':>26}")
    print("-" * 88)
    for n in nvals:
        lnn = math.log(n)
        Bn = 4.0 + 2.0 * lnn
        per_step = math.log(2.0) + math.log(Bn)
        t1 = max(1, int(math.ceil(0.1 * lnn)))
        t2 = max(1, int(math.ceil(1.0 * lnn)))
        s1 = t1 * per_step / lnn
        s2 = t2 * per_step / lnn
        print(f"1e{int(round(math.log10(n))):<5} | {lnn:>8.2f} | {s1:>14.4f} | "
              f"{s2:>14.4f} | {str(2.0*s1 >= 1.0):>22}")
    print("Once 2s>=1 even M=1 (c=0) is not excluded; s grows like beta loglog n.")

    print()
    print("Table 7. B-sharpness sensitivity at n=1e12, c=2/3, delta=0, D=1, h=t,r=0:")
    n = 10**12
    lnn = math.log(n)
    for label, Bn in [("B=4+2 ln n (proof)", 4.0 + 2.0 * lnn),
                      ("B'=3+2 ln n (lift)", 3.0 + 2.0 * lnn),
                      ("B''=2+ln n (p=n interval only)", 2.0 + lnn)]:
        per = math.log(2.0) + math.log(Bn)
        tmax = int(math.floor((lnn / 6.0) / per))
        s1 = per / lnn
        print(f"  {label:32s}: lnB={math.log(Bn):.4f}, s(t=1)={s1:.4f}, "
              f"t_max(c=2/3,d=0)={tmax}, boundary asymptotic t*={lnn/(6*math.log(lnn)):.4f}")


# ---------------------------------------------------------------------------
# Small EC arithmetic and Fourier-l1 finite checks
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


def ec_neg(P, p):
    return None if P is None else (P[0], (-P[1]) % p)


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


FIXTURES = [
    ("E11_13", 11, 1, 6, 13, (2, 4)),
    ("E13_19", 13, 0, 2, 19, (1, 4)),
    ("E17_23", 17, 3, 5, 23, (1, 3)),
    ("E19_23", 19, 2, 9, 23, (0, 3)),
    ("E23_31", 23, 19, 9, 31, (0, 20)),
]


def interval_coeffs(p, lo, hi, complement=False):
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


def lift_coeffs(p, n, a):
    coeffs = []
    for beta in range(p):
        s = 0j
        for x in range(p):
            s += phase(a * x / n - beta * x / p)
        coeffs.append(s / p)
    return coeffs


def fourier_constant_checks():
    hdr("3. Finite Fourier l1 checks on tiny primes (interval and lift factors)")
    primes = [2, 3, 5, 7, 11, 13, 17, 19, 23]
    gmax = 0.0
    for p in primes:
        B = 4.0 + 2.0 * math.log(p)
        bound = 2.0 + math.log(p)
        mx = 0.0
        ntests = 0
        for lo in range(p):
            for hi in range(lo, p):
                for comp in (False, True):
                    cc = interval_coeffs(p, lo, hi, complement=comp)
                    l1 = sum(abs(v) for v in cc)
                    assert l1 <= bound + 1e-9, (p, lo, hi, comp, l1, bound)
                    assert l1 < B
                    mx = max(mx, l1)
                    ntests += 1
        gmax = max(gmax, mx)
        print(f"  p={p:2d}: all {ntests:4d} intervals/complements max l1="
              f"{mx:.6f} <= 2+ln p={bound:.6f} < B={B:.6f}")
    print(f"  Global max interval l1={gmax:.6f}: all pass.")

    pairs = [(2, 3), (3, 2), (5, 7), (7, 5), (11, 13), (13, 19),
             (17, 23), (19, 23), (23, 31), (11, 11)]
    gmax_lift = 0.0
    for p, n in pairs:
        B = 4.0 + 2.0 * math.log(p)
        bound = 3.0 + 2.0 * math.log(p)
        mx = 0.0
        for a in range(1, n):
            cc = lift_coeffs(p, n, a)
            l1 = sum(abs(v) for v in cc)
            if p == n:
                assert l1 <= 1.0 + 1e-9, (p, n, a, l1)
            else:
                assert l1 <= bound + 1e-9, (p, n, a, l1, bound)
                assert l1 < B
            mx = max(mx, l1)
        gmax_lift = max(gmax_lift, mx)
        tag = "p=n: l1=1" if p == n else f"<=3+2lnp={bound:.6f}<B={B:.6f}"
        print(f"  lift (p,n)=({p:2d},{n:2d}), all a=1..n-1: max l1={mx:.6f}; {tag}")
    print(f"  Global max lift l1={gmax_lift:.6f}: all pass; no hidden p-power factor.")


# ---------------------------------------------------------------------------
# Full bound formula checks on toy curves and synthetic large n
# ---------------------------------------------------------------------------

def terms_full(p, n, h, D, r, M):
    B = 4.0 + 2.0 * math.log(p)
    L = 2 ** h
    t1 = M / n
    t2 = L * D / n
    t3 = L * (2.0 * math.sqrt(p) + 1.0) * D * (B ** (h + r)) * math.sqrt(M) / n
    return t1, t2, t3, L, B


def valid_toy_checks():
    hdr("4. Full formula checks: valid toy trees, fixture relation p~n, large-n constants")
    print("Fixtures (prime-order #E(F_p)=n; Hasse |p-n|<=2 sqrt(n)+1):")
    print(f"{'name':>7} | {'p':>3} | {'n':>3} | {'p/n':>8} | {'|p-n|':>5} | {'2sqrt(n)+1':>10}")
    print("-" * 60)
    for name, p, a, b, n, G in FIXTURES:
        pts = ec_points(p, a, b)
        assert len(pts) == n
        assert ec_mul(G, n, p, a) is None
        orbit = [ec_mul(G, k, p, a) for k in range(n)]
        assert len(set(orbit)) == n
        hasse = 2.0 * math.sqrt(n) + 1.0
        assert abs(p - n) <= hasse + 1e-9
        print(f"{name:>7} | {p:>3d} | {n:>3d} | {p/n:>8.4f} | {abs(p-n):>5d} | {hasse:>10.4f}")
    print("In all fixtures p=n^(1+o(1)); Hasse forces p/n->1 for prime #E(F_p)=n,")
    print("whereas a proper prime-order subgroup need not satisfy p=n^(1+o(1)).")

    # Single-leaf fixed candidate set equality case
    p, a, b, n, G = 11, 1, 6, 13, (2, 4)
    h, D, r, M = 0, 0, 0, 3
    t1, t2, t3, L, B = terms_full(p, n, h, D, r, M)
    rhs = t1 + t2 + t3
    actual = 3 / n   # fixed C={0,1,2}, success count exactly 3
    assert abs(actual - rhs) < 1e-15
    print()
    print(f"Single leaf, fixed C={{0,1,2}} on E11_13: h={h},D={D},r={r},M={M},")
    print(f"  terms M/n={t1:.6f}, LD/n={t2:.6f}, main={t3:.6f}, RHS={rhs:.6f};")
    print(f"  actual P=3/13={actual:.6f}; equality (bound valid, zero-frequency term only).")

    # Valid depth-1 tree on E11_13: test canonical x(P)<=4, leaf sets {0,1},{2,3}
    orbit = [ec_mul(G, k, p, a) for k in range(n)]
    C = [{0, 1}, {2, 3}]
    h, D, r, M = 1, 2, 0, 2
    succ = 0
    good = 0
    bad = 0
    for k, P in enumerate(orbit):
        if P is None:       # pole of x at O
            bad += 1
            # Algorithm still produces a leaf/residual; count any success separately.
            continue
        good += 1
        leaf = 0 if P[0] <= 4 else 1
        if k in C[leaf]:
            succ += 1
    t1, t2, t3, L, B = terms_full(p, n, h, D, r, M)
    rhs = t1 + t2 + t3
    assert bad <= D
    print()
    print("Valid depth-1 tree on E11_13: test x(P)<=4 (deg_inf x=2), leaves C0={0,1},")
    print(f"  C1={{2,3}}, h=1,L=2,D=2,r=0,M=2; good inputs={good}, pole inputs={bad}<=D=2,")
    print(f"  successes on good inputs={succ}; terms: M/n={t1:.6f}, LD/n={t2:.6f},")
    print(f"  main={t3:.6f}, RHS={rhs:.6f}; actual good-input P={succ/n:.6f} <= RHS.")
    print("  Note D includes output degrees; LD/n uses D directly (not B^(h+r)); M/n is")
    print("  not LM/n.  Tiny n makes the +1/(2sqrt(p)+1) constants dominate (RHS>1).")

    # Synthetic large-n evaluation of the exact formula
    print()
    print("Synthetic exact-formula evaluation at n=p=10^60 (not a claimed algorithm;")
    print("checks factors/constants against asymptotic n^(-delta_bg)).")
    n = 10 ** 60
    ln_n = math.log(n)
    B = 4.0 + 2.0 * math.log(n)
    print(f"B=4+2 ln n={B:.4f}, ln B={math.log(B):.6f}")
    rows = [
        (0, 0, 1, 0.0),
        (0, 0, 1, 2.0 / 3.0),
        (0, 1, 1, 2.0 / 3.0),
        (1, 1, 1, 2.0 / 3.0),
        (0, 2, 1, 2.0 / 3.0),
        (0, 2, 1, 1.0 / 2.0),
        (0, 2, 1, 0.99),
        (0, 3, 1, 2.0 / 3.0),
    ]
    print(f"{'h':>2} {'r':>2} {'c':>5} | {'s_exact':>8} | {'delta_bg':>8} | "
          f"{'M/n':>9} | {'LD/n':>8} | {'RHS(cap1)':>10} | {'2 n^-delta':>10} | {'ratio':>6}")
    print("-" * 90)
    for h, r, D, c in rows:
        M = int(round(n ** c))
        t1, t2, t3, L, B = terms_full(n, n, h, D, r, M)
        rhs = min(1.0, t1 + t2 + t3)  # cap for display if vacuous
        L0 = 2 ** h
        s_exact = (h * math.log(2.0) + math.log(D) + (h + r) * math.log(B)) / ln_n
        delta_bg = 0.5 - s_exact - c / 2.0
        pred = 2.0 * (n ** (-delta_bg)) if delta_bg > 0 else float("inf")
        ratio = t3 / pred if delta_bg > 0 else float("nan")
        print(f"{h:>2d} {r:>2d} {c:>5.2f} | {s_exact:>8.4f} | {delta_bg:>8.4f} | "
              f"{t1:>9.2e} | {t2:>8.2e} | {min(1.0,t1+t2+t3):>10.4g} | "
              f"{(f'{pred:.3e}' if delta_bg>0 else 'vacuous'):>10} | "
              f"{(f'{ratio:.5f}' if delta_bg>0 else '-'):>6}")
    print("For non-vacuous rows main = (2+1/sqrt(n)) n^(-delta_bg) (ratio -> 1), confirming")
    print("that (2 sqrt(p)+1), sqrt(M), and B^(h+r) are placed with no extra/missing factor.")


# ---------------------------------------------------------------------------
# Candidate algorithms: trivial enumeration, BSGS, Pollard rho
# ---------------------------------------------------------------------------

def bsgs(G, Q, p, a, n):
    m = math.isqrt(n) + 1
    table = {}
    cur = None
    baby_adds = 0
    for j in range(m):
        if cur not in table:
            table[cur] = j
        cur = ec_add(cur, G, p, a)
        baby_adds += 1
    neg_mG = ec_neg(ec_mul(G, m, p, a), p)
    cur = Q
    giant_adds = 0
    for i in range(m + 1):
        giant_adds += 1
        if cur in table:
            k = (i * m + table[cur]) % n
            if ec_mul(G, k, p, a) == Q:
                return k, m, baby_adds, giant_adds
        cur = ec_add(cur, neg_mG, p, a)
    return None, m, baby_adds, giant_adds


def pollard_rho(G, Q, p, a, n, max_steps=50000):
    GQ = ec_add(G, Q, p, a)
    P = ec_mul(G, 2 % n, p, a) if n > 2 else None
    c = 2 % n
    d = 0
    seen = {}
    steps = 0
    while steps < max_steps:
        if P in seen:
            c0, d0 = seen[P]
            num = (c0 - c) % n
            den = (d - d0) % n
            if den != 0:
                k = (num * pow(den, -1, n)) % n
                if ec_mul(G, k, p, a) == Q:
                    return k, steps, True
        else:
            seen[P] = (c, d)
        r = 0 if P is None else (P[0] % 3)
        if r == 0:
            P = ec_add(P, G, p, a)
            c = (c + 1) % n
        elif r == 1:
            P = ec_add(P, Q, p, a)
            d = (d + 1) % n
        else:
            P = ec_add(P, GQ, p, a)
            c = (c + 1) % n
            d = (d + 1) % n
        steps += 1
    return None, steps, False


def ceil_log2(x):
    h = 0
    while (1 << h) < x:
        h += 1
    return h


def candidate_algorithm_checks():
    hdr("5. Candidate algorithms vs the bound (BSGS, Pollard rho, trivial enumeration)")
    print("Actual toy runs (deterministic; k=7 or smaller nonzero):")
    print(f"{'fixture':>7} | {'n':>3} | {'m=floor(sqrt n)+1':>17} | {'BSGS baby':>9} | "
          f"{'BSGS giant':>10} | {'BSGS k':>6} | {'rho steps':>9} | {'rho k':>5}")
    print("-" * 92)
    results = {}
    for name, p, a, b, n, G in FIXTURES:
        k_true = 7 % n
        if k_true == 0:
            k_true = 3 % n
        Q = ec_mul(G, k_true, p, a)
        kb, m, baby, giant = bsgs(G, Q, p, a, n)
        kr, rsteps, rok = pollard_rho(G, Q, p, a, n)
        assert kb == k_true
        assert kr is not None and kr == k_true, (name, kr, k_true)
        results[name] = (p, a, b, n, G, m, kb, baby, giant, kr, rsteps)
        print(f"{name:>7} | {n:>3d} | {m:>17d} | {baby:>9d} | {giant:>10d} | "
              f"{kb:>6d} | {rsteps:>9d} | {kr:>5d}")
    print("Both BSGS and rho succeed on all fixtures; their cost is ~O(sqrt n) group ops.")

    print()
    print("Embeddings into the comparison-tree model and the resulting RHS:")
    print("(RHS(h,D,r,M) = M/n + 2^h D/n + 2^h(2sqrt(p)+1)D B^(h+r) sqrt(M)/n)")
    print(f"{'fixture':>7} | {'embedding':>34} | {'h':>2} | {'D':>2} | {'M':>4} | "
          f"{'RHS':>12} | {'P_alg':>5}")
    print("-" * 92)
    for name in ["E11_13", "E13_19", "E17_23", "E19_23", "E23_31"]:
        p, a, b, n, G, m, kb, baby, giant, kr, rsteps = results[name]
        B = 4.0 + 2.0 * math.log(p)
        embeds = [
            ("trivial enum (fixed C=Z_n)", 0, 0, 0, n, 1.0),
            ("BSGS naive single-leaf M=m [INVALID]", 0, 0, 0, m, 1.0),
            ("BSGS tree L>=m, D=1, M=m", ceil_log2(m), 1, 0, m, 1.0),
            ("BSGS/rho depth L>=n, D=1, M=1", ceil_log2(n), 1, 0, 1, 1.0),
        ]
        for label, h, D, r, M, Palg in embeds:
            t1, t2, t3, L, _ = terms_full(p, n, h, D, r, M)
            rhs = t1 + t2 + t3
            if "INVALID" in label:
                assert rhs < Palg   # would-be violation; model hypothesis fails
                note = "INVALID"
            else:
                assert rhs >= Palg - 1e-9, (name, label, rhs, Palg)
                note = f"{rhs:.4g}"
            print(f"{name:>7} | {label:>34} | {h:>2d} | {D:>2d} | {M:>4d} | "
                  f"{note:>12} | {Palg:>5.1f}")
    print("Model-valid embeddings all have RHS>=1 (trivial), hence no violation.")
    print("The 'INVALID' naive BSGS row has RHS=m/n<1 while BSGS succeeds with P=1:")
    print("it fails the model because its candidate set depends on Q/coordinates and on")
    print("table lookup, not on a fixed leaf residual set C_l plus affine lifts.")
    print("A full-depth tree needs L~n leaves (LD/n>=1) and/or h~log n makes B^h")
    print("super-polynomial; a depth-(1/2)log2 n tree is already killed by B^h.")

    print()
    print("Toy counterexample to UNRESTRICTED nonlinear/coordinate-dependent leaf output:")
    p, a, b, n, G = 11, 1, 6, 13, (2, 4)
    # Exhaustive lookup table Phi(P_k)=k is a coordinate-dependent generator.
    lookup = {ec_mul(G, k, p, a): k for k in range(n)}
    success = sum(1 for k in range(n) if lookup[ec_mul(G, k, p, a)] == k)
    h, D, r, M = 0, 0, 0, 1
    t1, t2, t3, L, B = terms_full(p, n, h, D, r, M)
    rhs = t1 + t2 + t3
    print(f"E11_13: Phi(P)=DL_table(P), one leaf, M=1, h=D=r=0: success={success}/{n}, "
          f"P=1 > RHS={rhs:.6f}=M/n.")
    print("This is outside the verified model (C_l must be fixed; outputs only affine lifts).")
    print("It shows any extension to unrestricted Phi is FALSE without restricting/charging")
    print("the description/evaluation cost of the coordinate-dependent generator.")


def main():
    exact_frontier_scan()
    constant_tables()
    fourier_constant_checks()
    valid_toy_checks()
    candidate_algorithm_checks()
    hdr("6. Summary of deterministic checks")
    print("All assertions passed: exact exponent/region identities; B/log inequalities;")
    print("finite Fourier l1 norms; toy model-valid embeddings have RHS>=1; invalid BSGS")
    print("embedding and lookup-table counterexample correctly flagged outside model.")
    elapsed = time.perf_counter() - T0
    print(f"Runtime (script timer): {elapsed:.3f} s")
    print("No existing workspace file was modified.  No O(n^(1/3))/ECDLP claim.")


if __name__ == "__main__":
    main()
