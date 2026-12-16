#!/usr/bin/env python3
"""
Deterministic finite checks for extensions of the adaptive-comparison bound:

    baseline: P_success <= M/n + L D/n
                         + L(2 sqrt(p)+1) D B^(h+r) sqrt(M)/n,
              B = 4 + 2 ln p, L = 2^h.

Companion to ADAPTIVE_BOUND_EXTENSIONS_OPTION.md.  Standard library only.
The script does three things:
  1. Exact diagnostics of where the proof steps fail for nonlinear lifts,
     coordinate-dependent candidate sets, multiple sets and growing
     degree / depth.
  2. Exact finite verification of the algebra/Fourier/inequality components
     of the rigorous partial extensions proved in the markdown note.
  3. Exact rational-exponent bookkeeping for the resulting parameter regimes.

No existing workspace file is read or modified.  Floating point identities on
tiny objects are regression checks, not substitutes for proofs.
"""

import cmath
import math
import time
from fractions import Fraction

TWO_PI = 2.0 * math.pi
T0 = time.perf_counter()


def phase(fraction):
    return cmath.exp(1j * TWO_PI * fraction)


# ---------------------------------------------------------------------------
# Tiny elliptic-curve arithmetic over prime F_p (short Weierstrass)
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


def is_prime(n):
    if n < 2:
        return False
    d = 2
    while d * d <= n:
        if n % d == 0:
            return False
        d += 1
    return True


# Fixtures:
#  E11_13      : p=11 < n=13 (prime order #E=n), used for nonlinear lifts,
#                lookups, multi-set/equation toys, deep x-sorting tree.
#  E13_13_eq   : p=n=13 (prime order #E=n), used for equal-prime rational
#                residual extension.
#  E23_19_lt   : p=23 > n=19 (prime order #E=n), used for high-degree
#                rational interpolation encoding k.
FIXTURES = [
    ("E11_13", 11, 1, 6, 13, (2, 4)),
    ("E13_13_eq", 13, 1, 6, 13, (2, 4)),
    ("E23_19_19", 23, 1, 19, 19, (2, 11)),
]


def make_phase_tables(p, n):
    ep = [[phase((alpha * v) / p) for v in range(p)] for alpha in range(p)]
    en = [[phase((xi * k) / n) for k in range(n)] for xi in range(n)]
    return ep, en


def orbit_xy(p, a, b, n, G):
    pts = [ec_mul(G, k, p, a) for k in range(n)]
    xv = [None if P is None else P[0] for P in pts]
    yv = [None if P is None else P[1] for P in pts]
    return pts, xv, yv


# ---------------------------------------------------------------------------
# Fourier utilities
# ---------------------------------------------------------------------------

def dft_univ_coeffs(p, vals):
    """Additive Fourier coeffs on F_p: f(u)=sum_beta c[beta] e_p(beta u)."""
    roots = [phase(-t / p) for t in range(p)]
    coeffs = []
    for beta in range(p):
        acc = 0j
        for u, vu in enumerate(vals):
            acc += vu * roots[(beta * u) % p]
        coeffs.append(acc / p)
    return coeffs


def dft_fp2_support_coeffs(p, support):
    """Fourier coeffs on F_p^2 of a function supported on support={(x,y):val}."""
    ep = [[phase((alpha * v) / p) for v in range(p)] for alpha in range(p)]
    n2 = p * p
    coeffs = {}
    for alpha in range(p):
        rowa = ep[alpha]
        for beta in range(p):
            rowb = ep[beta]
            acc = 0j
            for (x, y), val in support.items():
                acc += val * rowb[(-y) % p] * rowa[(-x) % p]
            coeffs[(alpha, beta)] = acc / n2
    return coeffs


def dft_zn_coeffs(n, vals):
    roots = [phase(-t / n) for t in range(n)]
    coeffs = []
    for eta in range(n):
        acc = 0j
        for k, vk in enumerate(vals):
            acc += vk * roots[(eta * k) % n]
        coeffs.append(acc / n)
    return coeffs


def report_fixtures():
    print("=" * 78)
    print("0. Fixtures and sanity")
    print("=" * 78)
    for name, p, a, b, n, G in FIXTURES:
        pts = ec_points(p, a, b)
        assert len(pts) == n and is_prime(n), (name, len(pts), n)
        assert ec_mul(G, n, p, a) is None
        orb = [ec_mul(G, k, p, a) for k in range(n)]
        assert len(set(orb)) == n
        print(f"  {name}: p={p}, a={a}, b={b}, n={n}, #E(F_p)={len(pts)}, "
              f"G={G}, order={n}, p/n relation="
              f"{'p=n' if p == n else ('p>n' if p > n else 'p<n')}: OK")
    print("  Note: E11_13 is also the fixture E11_13 of the baseline audit;")
    print("  E13_13_eq and E23_19_19 are new small prime-order fixtures.")


# ---------------------------------------------------------------------------
# 1. Failure diagnostics and model-level counterexamples
# ---------------------------------------------------------------------------

def check_carry_and_chirp():
    print()
    print("=" * 78)
    print("1. Failure diagnostics for nonlinear lifts / coordinate-dependent sets")
    print("=" * 78)

    # 1A. Product of lifts is not the lift of a rational function if p != n.
    p, n = 11, 13
    name, _, a, b, _, G = FIXTURES[0]
    pts, xv, yv = orbit_xy(p, a, b, n, G)
    mism_xy = []
    mism_xx = []
    for k in range(1, n):
        x, y = xv[k], yv[k]
        lhs = (x * y) % n
        rhs = ((x * y) % p)  # canonical lift of f1*f2 mod p
        if lhs != rhs:
            mism_xy.append((k, x, y, lhs, rhs))
        lhs2 = (x * x) % n
        rhs2 = (x * x) % p
        if lhs2 != rhs2:
            mism_xx.append((k, x, lhs2, rhs2))
    print("1A. Carry/non-homomorphism of canonical lifts (E11_13, p=11, n=13)")
    print("    lift(x*y mod p) vs (lift x)*(lift y) mod n:")
    print(f"    mismatches on affine orbit (x,y): {len(mism_xy)}/12; "
          f"on (x,x): {len(mism_xx)}/12")
    for row in mism_xy[:3]:
        k, x, y, lhs, rhs = row
        print(f"      k={k:2d}: x={x}, y={y}: (x*y mod 13)={lhs}, "
              f"lift((x*y) mod 11)={rhs}")
    assert len(mism_xy) > 0
    lhs = (7 * 8) % 13
    rhs = (7 * 8) % 11
    print(f"    pure-integer illustration: (7*8 mod 13)={lhs} != "
          f"lift((7*8 mod 11))={rhs}")
    print("  => nonlinear monomials in lifts mod n are not rational functions")
    print("     in F_p(E); the KS inner sum e_p(g(P)) step has no low-degree g.")

    # 1B. Fourier l1 on F_p: linear canonical-lift character vs nonlinear chirp.
    print()
    print("1B. Fourier l1 on F_p: linear lift e_n(a*u) vs quadratic chirp "
          "e_n(a*u^2)")
    pairs = [(11, 13), (101, 107), (503, 509), (1009, 1013)]
    for p, n in pairs:
        assert is_prime(p) and is_prime(n) and p != n
        B = 4.0 + 2.0 * math.log(p)
        en_root = [phase(t / n) for t in range(n)]
        # linear ramp, sample a=1,3,7 (within Z_n)
        max_lin = 0.0
        for aa in [1, 3, 7]:
            vals = [en_root[(aa * u) % n] for u in range(p)]
            c = dft_univ_coeffs(p, vals)
            max_lin = max(max_lin, sum(abs(v) for v in c))
        # nonlinear chirp h(u)=u^2 mod n, a=1
        vals = [en_root[(u * u) % n] for u in range(p)]
        c = dft_univ_coeffs(p, vals)
        l1_q = sum(abs(v) for v in c)
        # reconstruction check at a few points (full for small p)
        err = 0.0
        check_u = list(range(p)) if p <= 101 else [0, 1, 2, 7, p // 2, p - 1]
        for u in check_u:
            s = sum(c[beta] * phase((beta * u) / p) for beta in range(p))
            err = max(err, abs(s - vals[u]))
        assert err < 1e-8, (p, n, err)
        assert max_lin <= 3.0 + 2.0 * math.log(p) + 1e-9
        assert l1_q <= math.sqrt(p) + 1e-8
        print(f"  (p,n)=({p:4d},{n:4d}): linear max l1={max_lin:7.4f} "
              f"<=3+2ln p={3.0 + 2.0 * math.log(p):7.4f} < B={B:7.4f}; "
              f"chirp l1={l1_q:8.4f} <=sqrt(p)={math.sqrt(p):8.4f}, "
              f"l1/B={l1_q / B:6.3f}, l1/sqrt(p)={l1_q / math.sqrt(p):6.4f}, "
              f"recon err={err:.1e}")
        if p >= 503:
            assert l1_q > B, (p, n, l1_q, B)
    print("  => for linear characters the canonical-lift l1 is O(log p); for")
    print("     a generic nonlinear function of a lift it is Theta(sqrt(p))")
    print("     (l1/sqrt(p) ~ 0.90-0.94 here), exceeding B once p >= 503.")

    # 1C. Model-level counterexamples if candidate generation is unrestricted.
    print()
    print("1C. Model-level failure of the fixed-residual formula when arbitrary")
    print("    coordinate-dependent / nonlinear lookup candidates are allowed")
    name, p, a, b, n, G = FIXTURES[0]
    pts, xv, yv = orbit_xy(p, a, b, n, G)
    # lookup S(P_k)={k}, M=1, h=D=r=0
    success_lookup = sum(1 for k in range(n) if k in {k})
    rhs_baseline = (1 / n)  # M/n with M=1, h=D=r=0
    print(f"  (i) E11_13, leaf S(P_k)={{k}} (non-uniform lookup function of "
          f"(x,y)), M=1, h=D=r=0:")
    print(f"      success={success_lookup}/{n} = 1.0, baseline formula "
          f"RHS=1/n={rhs_baseline:.5f}")
    assert success_lookup == n

    # x-value lookup: x identifies {k,n-k}; table h(x)=min(k,n-k).
    uniq = {}
    for k in range(1, n):
        uniq[xv[k]] = min(k, n - k)
    success_x = 0
    for k in range(1, n):
        j = uniq[xv[k]]
        S = {j, n - j}
        if k in S:
            success_x += 1
    B = 4.0 + 2.0 * math.log(p)
    rhs_x = (2 / n) + (2.0 / n) + (2.0 * math.sqrt(p) + 1.0) * 2.0 * B * math.sqrt(2) / n
    print(f"  (ii) E11_13, univariate lookup h(lift x) with S(P)="
          f"{{h(lift x), n-h(lift x)}}, M=2, h_tree=0, deg(x)=2, r=1:")
    print(f"      success={success_x}/{n} = {success_x / n:.5f}; "
          f"toy B-model RHS={rhs_x:.4f} (trivial at tiny p=11)")
    assert success_x == n - 1
    print("      asymptotic arithmetic check (not a curve computation): "
          "p=n=10^6, D=2, r=1, M=2")
    p_big = 10 ** 6
    B_big = 4.0 + 2.0 * math.log(p_big)
    rhs_big = 2 / p_big + 2 / p_big + (2 * math.sqrt(p_big) + 1) * 2 * B_big * math.sqrt(2) / p_big
    print(f"      B_model RHS = M/n + LD/n + (2 sqrt(p)+1) D B^r sqrt(M)/n "
          f"= {rhs_big:.5f} < 1")
    assert rhs_big < 1.0
    print("  => without restricting the complexity/description of candidate")
    print("     generation, no n^-c bound of this form can hold.  These are")
    print("     non-uniform model counterexamples, NOT claimed algorithms.")
    print("     The lookup table itself has size ~n and is not charged.")


# ---------------------------------------------------------------------------
# 2. Rigorous partial extensions: finite toy verification
# ---------------------------------------------------------------------------

def check_equal_prime_rational():
    print()
    print("=" * 78)
    print("2A. Extension: equal-prime p=n, arbitrary rational residual g(P)")
    print("    Model: success iff k - g(P_k) in fixed C (|C|<=M).")
    print("    Bound: M/n + L D/n + L(2 sqrt(p)+1) D B^h sqrt(M)/n,")
    print("           D=max_leaf(path degree + deg_inf(g_leaf)) < p.")
    print("=" * 78)
    name, p, a, b, n, G = FIXTURES[1]  # p=n=13
    assert p == n
    pts, xv, yv = orbit_xy(p, a, b, n, G)
    B = 4.0 + 2.0 * math.log(p)
    ep, en = make_phase_tables(p, n)

    # h=0 leaf, g(P)=x(P)^2 mod p, D_out=4, fixed residual set C of size M=2
    # chosen deterministically as the two most frequent residuals on good k.
    gvals = [None if xv[k] is None else (xv[k] * xv[k]) % p for k in range(n)]
    D_out = 4
    M = 2
    assert D_out < p
    good = [k for k in range(n) if gvals[k] is not None]
    freq = {}
    for k in good:
        r = (k - gvals[k]) % n
        freq[r] = freq.get(r, 0) + 1
    C_fixed = sorted(sorted(freq.items(), key=lambda kv: (-kv[1], kv[0]))[:M])
    C_set = {r for r, _ in C_fixed}
    success = [k for k in good if (k - gvals[k]) % n in C_set]
    # exact T(xi) for all xi != 0
    Tmax = 0.0
    for xi in range(1, n):
        T = sum(phase((xi * (k - gvals[k])) / n) for k in good)
        Tmax = max(Tmax, abs(T))
    C_KS = (2.0 * math.sqrt(p) + 1.0) * D_out
    assert Tmax <= C_KS + 1e-9, (Tmax, C_KS)
    rhs_count = M + D_out + (2.0 * math.sqrt(p) + 1.0) * D_out * 1.0 * math.sqrt(M)
    rhs_prob = rhs_count / n
    assert len(success) / n <= rhs_prob + 1e-12 and len(success) > 0
    print(f"  {name} (p=n=13), h=0, g(P)=x^2 (nonlinear polynomial in F_p), "
          f"deg_inf={D_out}, M=2, fixed C={sorted(C_set)}:")
    print(f"    success count={len(success)}/{n}; max|T(xi)|={Tmax:.4f} "
          f"<= (2sqrt(p)+1)D={C_KS:.4f}; RHS prob={rhs_prob:.4f} (trivial "
          f"for toy p=13)")

    # h=1 adaptive interval on canonical x, same rational residual, D=2+4=6
    # leaf '+' if lift(x)<=4, '-' otherwise.  O is bad/pole.
    threshold = 4
    leaves = {"+": [], "-": []}
    for k in good:
        leaves["+" if xv[k] <= threshold else "-"].append(k)
    h = 1
    L = 2
    Dtot = 2 + D_out
    assert Dtot < p
    total_success = 0
    maxT = 0.0
    for key, ks in leaves.items():
        succ = [k for k in ks if (k - gvals[k]) % n in C_set]
        total_success += len(succ)
        for xi in range(1, n):
            T = sum(phase((xi * (k - gvals[k])) / n) for k in ks)
            maxT = max(maxT, abs(T))
    C_KS1 = (2.0 * math.sqrt(p) + 1.0) * Dtot
    assert maxT <= C_KS1 + 1e-9, (maxT, C_KS1)
    rhs_count1 = M + L * Dtot + L * (2.0 * math.sqrt(p) + 1.0) * Dtot * B * math.sqrt(M)
    rhs_prob1 = rhs_count1 / n
    assert total_success / n <= rhs_prob1 + 1e-12
    print(f"    h=1 interval lift(x)<=4: leaf sizes={len(leaves['+'])}+"
          f"{len(leaves['-'])}, success={total_success}/{n}, "
          f"max|T_leaf(xi)|={maxT:.4f} <= (2sqrt(p)+1)D={C_KS1:.4f}, "
          f"RHS prob={rhs_prob1:.4f} (trivial at toy size)")
    print("  Note: p=n turns field arithmetic into Z_n arithmetic; arbitrary")
    print("  rational expressions (polynomials, rational functions) are")
    print("  absorbed into a single g, at degree cost D.")


def check_univariate_nonlinear_lift():
    print()
    print("=" * 78)
    print("2B. Extension: arbitrary univariate h(lift f(P)), p != n")
    print("    Phase expansion l1 <= sqrt(p); bound")
    print("    M/n + L D/n + L B^h sqrt(p)(2 sqrt(p)+1) D sqrt(M)/n.")
    print("=" * 78)
    name, p, a, b, n, G = FIXTURES[0]  # p=11, n=13
    pts, xv, yv = orbit_xy(p, a, b, n, G)
    B = 4.0 + 2.0 * math.log(p)
    good = [k for k in range(n) if xv[k] is not None]
    hfun = lambda u: (u * u) % n
    xi = 1
    # Phi on F_p: u -> e_n(-h(u))
    vals = [phase((-hfun(u)) / n) for u in range(p)]
    coeffs = dft_univ_coeffs(p, vals)
    l1_Phi = sum(abs(v) for v in coeffs)
    err = 0.0
    for u in range(p):
        rec = sum(coeffs[beta] * phase((beta * u) / p) for beta in range(p))
        err = max(err, abs(rec - vals[u]))
    assert err < 1e-9
    assert l1_Phi <= math.sqrt(p) + 1e-9
    # exact T vs expanded T
    T_exact = sum(phase((xi * (k - hfun(xv[k]))) / n) for k in good)
    # Lt1 leftover
    T_exp = 0j
    for beta, cb in enumerate(coeffs):
        inner = sum(phase((xi * k) / n) * phase((beta * xv[k]) / p) for k in good)
        T_exp += cb * inner
    assert abs(T_exact - T_exp) < 1e-9, (T_exact, T_exp)
    D = 2  # deg_inf(x)
    C_phi = math.sqrt(p) * (2.0 * math.sqrt(p) + 1.0) * D
    assert abs(T_exact) <= C_phi + 1e-9
    success = [k for k in good if (k - hfun(xv[k])) % n == 0]
    rhs_prob = (1 + D + math.sqrt(p) * (2.0 * math.sqrt(p) + 1.0) * D) / n
    assert len(success) / n <= rhs_prob + 1e-12
    print(f"  {name} (p=11,n=13), f=x (D=2), h(u)=u^2 mod 13, xi=1:")
    print(f"    Phi l1={l1_Phi:.4f} <= sqrt(p)={math.sqrt(p):.4f}; "
          f"reconstruction err={err:.1e}; exact vs expanded T err="
          f"{abs(T_exact - T_exp):.1e}")
    print(f"    |T|={abs(T_exact):.4f} <= sqrt(p)(2sqrt(p)+1)D={C_phi:.4f}; "
          f"success={len(success)}/12; RHS prob={rhs_prob:.4f} (toy >1)")
    print("  Asymptotic loss: with Lambda=sqrt(p), M=1 the main term is")
    print("  n^{o(1)} p/n = n^{o(1)} (no saving); at M=n^(2/3) it is n^{1/3}.")


def check_coordinate_nonlinear():
    print()
    print("=" * 78)
    print("2C. Extension: arbitrary coordinate/lifted-value function H(P)")
    print("    Phase Fourier support on H gives l1 <= sqrt(n) in F_p^2 (or")
    print("    F_p^r); bound M/n + L D/n + L B^h sqrt(n)(2sqrt(p)+1)D sqrt(M)/n.")
    print("=" * 78)
    name, p, a, b, n, G = FIXTURES[0]
    pts, xv, yv = orbit_xy(p, a, b, n, G)
    good = [k for k in range(n) if xv[k] is not None and yv[k] is not None]
    xi = 1
    Hval = {k: (xv[k] * yv[k]) % n for k in good}
    support = {}
    for k in good:
        support[(xv[k], yv[k])] = phase((-Hval[k]) / n)
    coeffs = dft_fp2_support_coeffs(p, support)
    l1 = sum(abs(v) for v in coeffs.values())
    err = 0.0
    for (x, y), val in support.items():
        rec = sum(c * phase((alpha * x + beta * y) / p)
                  for (alpha, beta), c in coeffs.items())
        err = max(err, abs(rec - val))
    assert err < 1e-9
    assert l1 <= math.sqrt(len(good)) + 1e-8, (l1, math.sqrt(len(good)))
    T_exact = sum(phase((xi * k) / n) * support[(xv[k], yv[k])] for k in good)
    T_exp = 0j
    for (alpha, beta), c in coeffs.items():
        inner = sum(phase((xi * k) / n) * phase((alpha * xv[k] + beta * yv[k]) / p)
                    for k in good)
        T_exp += c * inner
    assert abs(T_exact - T_exp) < 1e-9
    D = 5  # deg_inf(x)+deg_inf(y)=2+3
    C_phi = math.sqrt(n) * (2.0 * math.sqrt(p) + 1.0) * D
    assert abs(T_exact) <= C_phi + 1e-8
    success = [k for k in good if (k - Hval[k]) % n == 0]
    rhs_prob = (1 + D + math.sqrt(n) * (2.0 * math.sqrt(p) + 1.0) * D) / n
    assert len(success) / n <= rhs_prob + 1e-12
    print(f"  {name} (p=11,n=13), H(P)=lift(x)*lift(y) mod 13 (nonlinear "
          f"combination of two lifts), r=2, xi=1:")
    print(f"    F_p^2 Fourier support size={len(support)}, coeff count="
          f"{len(coeffs)}, l1={l1:.4f} <= sqrt(n)={math.sqrt(n):.4f}; "
          f"recon err={err:.1e}")
    print(f"    exact vs expanded T err={abs(T_exact - T_exp):.1e}; "
          f"|T|={abs(T_exact):.4f} <= sqrt(n)(2sqrt(p)+1)*5={C_phi:.4f}; "
          f"success={len(success)}/12; RHS prob={rhs_prob:.4f}")
    print("  The F_p^r expansion works for ANY h(lift f_1,...,lift f_r) (and")
    print("  for any function of (x,y)) but costs Lambda=sqrt(n)~sqrt(p),")
    print("  making the final bound non-decaying (M=1) or growing (M>1).")


def check_multi_sets_variable_lists():
    print()
    print("=" * 78)
    print("2D. Extension: J centers/sets per leaf; variable candidate lists")
    print("=" * 78)
    name, p, a, b, n, G = FIXTURES[0]
    pts, xv, yv = orbit_xy(p, a, b, n, G)
    B = 4.0 + 2.0 * math.log(p)
    good = [k for k in range(n) if xv[k] is not None and yv[k] is not None]
    xlift = {k: xv[k] % n for k in good}
    ylift = {k: yv[k] % n for k in good}
    # J=2 sets, M=1 each, r=1, h=0.
    # Per-set D_j = path degree + output degree: D_1=2 (x), D_2=3 (y).
    # Leaf pole budgets: D_bad=2+3=5, D_max=max(D_1,D_2)=3.
    J, M = 2, 1
    D_bad = 5
    D_max = 3
    maxT1 = 0.0
    maxT2 = 0.0
    for xi in range(1, n):
        T1 = sum(phase((xi * (k - xlift[k])) / n) for k in good)
        T2 = sum(phase((xi * (k - ylift[k])) / n) for k in good)
        maxT1 = max(maxT1, abs(T1))
        maxT2 = max(maxT2, abs(T2))
    C1 = (2.0 * math.sqrt(p) + 1.0) * 2 * B
    C2 = (2.0 * math.sqrt(p) + 1.0) * 3 * B
    assert maxT1 <= C1 + 1e-8 and maxT2 <= C2 + 1e-8
    success = [k for k in good if k in (xlift[k], ylift[k])]
    rhs_count = J * M + D_bad + J * (2.0 * math.sqrt(p) + 1.0) * D_max * B * math.sqrt(M)
    rhs_prob = rhs_count / n
    assert len(success) / n <= rhs_prob + 1e-12
    print(f"  {name}, J=2 sets: S1={{lift x}}, S2={{lift y}}, M=1 each, "
          f"h=0,r=1,D_bad={D_bad},D_max={D_max}:")
    print(f"    per-set max|T_j(xi)|=({maxT1:.3f},{maxT2:.3f}) <= "
          f"(2sqrt(p)+1)D_j B=({C1:.3f},{C2:.3f}); success={len(success)}/12; "
          f"J-union RHS prob={rhs_prob:.3f} (toy >1)")
    # Coalesced fixed-shift sets around the same center x: M'=2, J=1, D=2
    Mco = 2
    Dco = 2
    succ_co = [k for k in good if (k - xlift[k]) % n in (0, 1)]
    rhs_co_count = Mco + Dco + (2.0 * math.sqrt(p) + 1.0) * Dco * B * math.sqrt(Mco)
    rhs_co_prob = rhs_co_count / n
    assert len(succ_co) / n <= rhs_co_prob + 1e-12
    print(f"    coalesced constant-shift residual x+{{0,1}}: M'=2,J=1,D=2, "
          f"success={len(succ_co)}/12, RHS prob={rhs_co_prob:.3f} "
          f"(sqrt(M') vs J*sqrt(M) saving)")
    # Variable non-affine candidate list S(P)={lift x, lift y}, union bound
    Mlist = 2
    D_K = 3       # max single candidate degree max(2,3)
    D_bad = 5     # sum of degrees at leaf
    rhs_list_count = Mlist + D_bad + Mlist * (2.0 * math.sqrt(p) + 1.0) * D_K * B
    rhs_list_prob = rhs_list_count / n
    assert len(success) / n <= rhs_list_prob + 1e-12
    print(f"    variable list S(P)={{lift x, lift y}} (M=2, D_K=3, D_bad=5):")
    print(f"      success={len(success)}/12; union-bound RHS prob="
          f"{rhs_list_prob:.3f} (linear M loss; toy >1)")
    print("  Asymptotic: J-union factor J; variable-list factor M replaces")
    print("  sqrt(M); fixed-shift sets coalesce to one residual set size JM.")


def check_equation_roots():
    print()
    print("=" * 78)
    print("2E. Candidate sets defined by equations F(k,P)=0")
    print("=" * 78)
    name, p, a, b, n, G = FIXTURES[0]
    pts, xv, yv = orbit_xy(p, a, b, n, G)
    B = 4.0 + 2.0 * math.log(p)
    good = [k for k in range(n) if xv[k] is not None and yv[k] is not None]
    # k^2 = lift x(P_k) mod n
    succ = [k for k in good if (k * k - xv[k]) % n == 0]
    # Fourier expansion in k of e_n(xi*k^2), xi=1
    vals_k = [phase((k * k) / n) for k in range(n)]
    ck = dft_zn_coeffs(n, vals_k)
    l1k = sum(abs(v) for v in ck)
    err_k = 0.0
    for k in range(n):
        rec = sum(ck[eta] * phase((eta * k) / n) for eta in range(n))
        err_k = max(err_k, abs(rec - vals_k[k]))
    assert err_k < 1e-9 and l1k <= math.sqrt(n) + 1e-9
    # lift Fourier expansion of Phi(u)=e_n(-u) on F_p
    phi_vals = [phase((-u) / n) for u in range(p)]
    cphi = dft_univ_coeffs(p, phi_vals)
    l1phi = sum(abs(v) for v in cphi)
    assert l1phi <= B + 1e-9
    # verify exact Fourier identity for T(xi=1)
    T_exact = sum(phase((k * k - xv[k]) / n) for k in good)
    T_exp = 0j
    for eta, c in enumerate(ck):
        inner = 0j
        for beta, cb in enumerate(cphi):
            s = sum(phase((eta * k) / n) * phase((beta * xv[k]) / p) for k in good)
            inner += cb * s
        T_exp += c * inner
    assert abs(T_exact - T_exp) < 1e-8
    Lam = l1phi
    h = 0
    D = 2
    crude_bound_prob = (1.0 / n) + (B ** h) * Lam * (
        math.sqrt(n) + (2.0 * math.sqrt(p) + 1.0) * D / math.sqrt(n))
    print(f"  {name}, Q(k)=k^2 mod 13, H(P)=lift x(P):")
    print(f"    exact solutions k in [1..12]: {succ} (count {len(succ)})")
    print(f"    k-chirp Fourier l1={l1k:.4f} <= sqrt(n)={math.sqrt(n):.4f}; "
          f"recon err={err_k:.1e}")
    print(f"    lift l1={l1phi:.4f} <= B={B:.4f}; exact vs expanded T err="
          f"{abs(T_exact - T_exp):.1e}")
    print(f"    crude bound P <= 1/n + B^h Lambda[sqrt(n)+(2sqrt(p)+1)D/sqrt(n)]"
          f" = {crude_bound_prob:.3f} (>=1, vacuous)")
    assert crude_bound_prob >= 1.0
    # factored roots (k-lift x)(k-lift y)=0 equals union of two candidates
    succ_fact = [k for k in good if ((k - xv[k]) % n == 0 or (k - yv[k]) % n == 0)]
    assert set(succ_fact) == {k for k in good if k in (xv[k] % n, yv[k] % n)}
    print(f"    factored equation (k-lift x)(k-lift y)=0: count "
          f"{len(succ_fact)} (same as J=2 variable union bound in 2D)")
    print("  Nonlinear-in-k equations need a character sum of e_n(xi*k^2) mixed")
    print("  with E(F_p) additive characters; the k-Fourier l1 costs sqrt(n),")
    print("  which already makes the crude bound vacuous.  Factored linear")
    print("  roots reduce to the M-candidate union bound.")


def check_deep_tree():
    print()
    print("=" * 78)
    print("2F. Deep comparison tree using only x-intervals (explicit model")
    print("    algorithm achieving success 1 - 1/n; bound becomes vacuous)")
    print("=" * 78)
    name, p, a, b, n, G = FIXTURES[0]
    pts, xv, yv = orbit_xy(p, a, b, n, G)
    B = 4.0 + 2.0 * math.log(p)
    uniq = {}
    for k in range(1, n):
        uniq[xv[k]] = min(k, n - k)
    items = sorted(uniq.items())  # (x value, representative j in 1..(n-1)/2)
    assert len(items) == (n - 1) // 2
    assert sorted(j for _, j in items) == list(range(1, (n + 1) // 2))

    def build(lo, hi):
        if lo == hi:
            return ("leaf", items[lo][1])
        mid = (lo + hi) // 2
        return ("node", items[mid][0], build(lo, mid), build(mid + 1, hi))

    root = build(0, len(items) - 1)

    def classify(node, xval):
        depth = 0
        while node[0] == "node":
            t = node[1]
            node = node[2] if xval <= t else node[3]
            depth += 1
        return node[1], depth

    h = 0
    # depth of the built tree
    def max_depth(node):
        if node[0] == "leaf":
            return 0
        return 1 + max(max_depth(node[2]), max_depth(node[3]))
    real_depth = max_depth(root)
    h = real_depth  # pad to full depth h with dummy degree-0 tests; L=2^h
    L = 2 ** h
    D_bound = 2 * h  # each real x comparison has pole degree 2; dummy deg 0
    M = 2
    success = 0
    depths = []
    for k in range(1, n):
        j, dep = classify(root, xv[k])
        depths.append(dep)
        C = {j, n - j}
        if k in C:
            success += 1
    assert success == n - 1
    assert max(depths) <= h
    rhs_count = M + L * D_bound + L * (2.0 * math.sqrt(p) + 1.0) * D_bound * (
        B ** h) * math.sqrt(M)
    rhs_prob = rhs_count / n
    assert success / n <= rhs_prob and rhs_prob >= 1.0
    print(f"  {name} (p=11,n=13): {len(items)} distinct x-values on affine orbit,")
    print(f"    tree depth h={h}, L={L}, D_bound={D_bound}, r=0, M=2;")
    print(f"    k=1..12 all classified into leaf C={{j,n-j}} containing k: "
          f"success={success}/{n}={success / n:.5f}; k=0 is a pole/bad input.")
    print(f"    baseline RHS prob={rhs_prob:.1f} >=1 (vacuous; LD/n="
          f"{L * D_bound / n:.2f}>=1); no contradiction, but no lower bound.")
    print("  Asymptotically h=ceil(log2((n-1)/2))~log2 n, L~n/2, D~2h,")
    print("  success=1-O(1/n), while LD/n~2h and B^h=n^{Theta(log log n)}.")
    print("  Thus the depth hypothesis LDB^(h+r)=n^{o(1)} is essential for")
    print("  any constant-success exclusion even for degree-2 comparisons.")


def monomial_basis(m):
    terms = []
    for j in (0, 1):
        max_i = (m - 3 * j) // 2
        for i in range(max_i + 1):
            terms.append((i, j))
    return terms


def solve_mod_p(A, b, p):
    m = len(A)
    c = len(A[0]) if m else 0
    M = [[v % p for v in row] + [b[i] % p] for i, row in enumerate(A)]
    row = 0
    pivots = []
    for col in range(c):
        piv = None
        for r in range(row, m):
            if M[r][col] % p != 0:
                piv = r
                break
        if piv is None:
            continue
        M[row], M[piv] = M[piv], M[row]
        inv = pow(M[row][col], -1, p)
        M[row] = [(v * inv) % p for v in M[row]]
        for r in range(m):
            if r != row and M[r][col] % p != 0:
                f = M[r][col] % p
                M[r] = [(M[r][j] - f * M[row][j]) % p for j in range(c + 1)]
        pivots.append(col)
        row += 1
        if row == m:
            break
    for r in range(row, m):
        if all(M[r][j] % p == 0 for j in range(c)) and M[r][c] % p != 0:
            return None
    sol = [0] * c
    for r, col in enumerate(pivots):
        sol[col] = M[r][c] % p
    return sol


def check_interpolation():
    print()
    print("=" * 78)
    print("2G. Growing rational degree: interpolation residual g(P) encoding k")
    print("    (fresh p>n fixture E23_19_19; h=0, r=1, M=1, D=O(n))")
    print("=" * 78)
    name, p, a, b, n, G = FIXTURES[2]  # p=23, n=19
    assert p > n
    pts, xv, yv = orbit_xy(p, a, b, n, G)
    B = 4.0 + 2.0 * math.log(p)
    good = [k for k in range(1, n) if xv[k] is not None]
    m = n + 1
    terms = monomial_basis(m)
    assert len(terms) == m, (len(terms), m)
    A = []
    rhs = []
    for k in good:
        x, y = xv[k], yv[k]
        row = []
        for i, j in terms:
            val = pow(x, i, p)
            if j == 1:
                val = (val * y) % p
            row.append(val)
        A.append(row)
        rhs.append(k % p)
    sol = solve_mod_p(A, rhs, p)
    assert sol is not None
    # verify interpolation values
    maxerr = 0
    deg_actual = 0
    for (i, j), coeff in zip(terms, sol):
        if coeff % p != 0:
            deg_actual = max(deg_actual, 2 * i + 3 * j)
    for k in good:
        x, y = xv[k], yv[k]
        val = 0
        for (i, j), coeff in zip(terms, sol):
            term = pow(x, i, p)
            if j == 1:
                term = (term * y) % p
            val = (val + coeff * term) % p
        maxerr = max(maxerr, abs(val - k % p))
    assert maxerr == 0
    D_out = deg_actual
    assert D_out <= m and D_out < p, (D_out, m, p)
    # original baseline bound with h=0,r=1,M=1,C={0},D=max(0,D_out)
    rhs_count = 1 + D_out + (2.0 * math.sqrt(p) + 1.0) * D_out * (B ** 1) * 1.0
    rhs_prob = rhs_count / n
    success_count = len(good)  # all k=1..n-1; k=0 bad (pole at O)
    assert success_count / n <= rhs_prob and rhs_prob >= 1.0
    print(f"  {name} (p=23 > n=19), L(mO) basis dim={len(terms)} for m=n+1="
          f"{m}; interpolation of k mod p at P_1..P_18 succeeded, maxerr="
          f"{maxerr}")
    print(f"    actual pole degree D={D_out} <= m={m} < p={p}; nonzeros="
          f"{sum(1 for c in sol if c % p != 0)}/{len(sol)}")
    print(f"    output candidate {{lift g(P)}} has M=1,r=1,h=0,D={D_out}: "
          f"success={success_count}/{n}={success_count / n:.5f} (k=0 pole)")
    print(f"    baseline RHS prob={rhs_prob:.2f} (>=1 from LD/n="
          f"{D_out / n:.3f}); theorem true but vacuous.")
    print("  This is an ordinary algorithm in the ORIGINAL linear-lift model")
    print("  with growing D=Theta(n).  It confirms that D=n^{o(1)} (or the")
    print("  weaker D < n/(2sqrt(p)B)) is needed for a nontrivial exclusion.")


def check_exponents():
    print()
    print("=" * 78)
    print("2H. Parameter/consequence exponent algebra (exact fractions)")
    print("=" * 78)
    # p=n^{1+o(1)}, ignoring n^{o(1)} factors
    base = Fraction(1, 2) + Fraction(1, 3) - 1
    print(f"  baseline (M=n^(2/3), main sqrt(p)sqrt(M)/n): "
          f"1/2+1/3-1 = {base}")
    alpha = Fraction(1, 6)
    print(f"  J-union (J=n^alpha, M=n^(2/3)): alpha+1/2+1/3-1 = alpha-1/6; "
          f"at alpha=1/6 -> {alpha + Fraction(1, 2) + Fraction(1, 3) - 1}; "
          f"decays iff alpha<1/6")
    for beta in [Fraction(1, 2), Fraction(2, 3)]:
        exp_list = beta + Fraction(1, 2) - 1
        print(f"  variable non-affine list (M=n^beta): M*sqrt(p)/n exponent = "
              f"beta-1/2; at beta={beta} -> {exp_list}")
    for beta in [Fraction(0), Fraction(2, 3)]:
        exp_nl = Fraction(1, 2) + Fraction(1, 2) + beta / 2 - 1
        note = "M=1: constant n^{o(1)}, no saving" if beta == 0 else "vacuous"
        print(f"  arbitrary nonlinear/coordinate (Lambda=sqrt(n), M=n^beta): "
              f"1/2+1/2+beta/2-1; beta={beta} -> {exp_nl} ({note})")
    print("  Deep tree: h~log2 n, L~n/2, success 1-O(1/n), LD/n~2h -> infinity.")
    print("  Interpolation: D=Theta(n), LD/n>1; RHS>=1.")
    print("  No exponent here is an ECDLP / O(n^(1/3)) algorithmic claim.")


def main():
    report_fixtures()
    check_carry_and_chirp()
    check_equal_prime_rational()
    check_univariate_nonlinear_lift()
    check_coordinate_nonlinear()
    check_multi_sets_variable_lists()
    check_equation_roots()
    check_deep_tree()
    check_interpolation()
    check_exponents()
    elapsed = time.perf_counter() - T0
    print()
    print("=" * 78)
    print(f"ALL CHECKS PASSED. Deterministic runtime: {elapsed:.3f} s")
    print("=" * 78)


if __name__ == "__main__":
    main()
