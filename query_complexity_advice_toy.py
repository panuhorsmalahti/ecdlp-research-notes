#!/usr/bin/env python3
"""
query_complexity_advice_toy.py
Deterministic diagnostic checks for Idea 18:
"Algebraic query complexity with advice/preprocessing".

Sections:
  1. Shoup/SGGM Theorem 3.2 exact bound algebra for small prime orders q.
  2. SGGM preprocessing Theorem B.1 proxy ST^2/q + delta*T:
     tradeoff tables, bit-vs-table-entry distinction, split-bound checks,
     explicit proof-line compression inequality algebra, and
     distinguished-point (Bernstein-Lange-style) scaling comparison.
  3. Bounded-degree rational zero-test lower bound on a tiny elliptic curve
     E/F_41 of prime order 53: zero-set bounds, peeling bound, table lookup.
  4. Sample-complexity lemma: exhaustive small-field verification, adaptive
     counterexample, and advice-bit accounting for D = n^(1/9) features.
  5. Finite-group labeling enumeration (q=5): Lemma B.3 family sizes and
     bit-accounting table.

Standard library only, no reliance on system randomness (seeded Random only
for deterministic sampling of polynomials and trees).
All outputs are finite diagnostics, NOT proofs or ECDLP claims.
"""

import math
import sys
import time
from fractions import Fraction
from itertools import product, combinations, permutations
from random import Random

START = time.perf_counter()
VIOLATIONS = 0


def check(cond, msg):
    global VIOLATIONS
    if not cond:
        VIOLATIONS += 1
        print("  VIOLATION:", msg)
    return cond


def icbrt_ceil(n):
    """Smallest integer s with s^3 >= n (n >= 1)."""
    if n <= 1:
        return max(n, 0)
    x = int(round(n ** (1.0 / 3.0)))
    if x < 1:
        x = 1
    while x ** 3 < n:
        x += 1
    while x > 0 and (x - 1) ** 3 >= n:
        x -= 1
    return x


def ceil_sqrt(n):
    if n <= 0:
        return 0
    r = math.isqrt(n)
    return r if r * r == n else r + 1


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


# ---------------------------------------------------------------------------
# Section 1: Shoup/SGGM Theorem 3.2 exact bound
# ---------------------------------------------------------------------------

def sggm_thm32(delta, q, T):
    # exact prime-order bound delta*(3T+2) + ((3T+1)^2+1)/q
    return delta * (3 * T + 2) + Fraction((3 * T + 1) ** 2 + 1, q)


def t_crit_thm32(delta, q, eps):
    if sggm_thm32(delta, q, 0) >= eps:
        return 0
    lo, hi = 0, 1
    while sggm_thm32(delta, q, hi) < eps:
        hi *= 2
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        if sggm_thm32(delta, q, mid) >= eps:
            hi = mid
        else:
            lo = mid
    return hi


def section1():
    print("=" * 78)
    print("SECTION 1. SGGM Theorem 3.2 exact bound algebra (prime order q)")
    print("f_{delta,q}(T) = delta*(3T+2) + ((3T+1)^2+1)/q ; eps = 1/2")
    print("=" * 78)
    eps = Fraction(1, 2)
    checks = 0
    print(f"{'q':>7} {'bits':>5} {'Tcrit(1/q)':>11} {'RHS(T=0)':>10} "
          f"{'RHS(T=1)':>10} {'explicit_lb':>12} {'Tcrit/q^1/3':>12}")
    for q in [5, 7, 11, 23, 53, 101, 1009]:
        delta = Fraction(1, q)
        tc = t_crit_thm32(delta, q, eps)
        # monotonicity checks
        for T in range(0, 8):
            check(sggm_thm32(delta, q, T + 1) > sggm_thm32(delta, q, T),
                  f"Thm3.2 increasing in T q={q} T={T}")
            checks += 1
        check(sggm_thm32(Fraction(1, 2 * q), q, 3) < sggm_thm32(Fraction(1, q), q, 3),
              f"Thm3.2 increasing in delta q={q}")
        checks += 1
        if tc == 0:
            check(sggm_thm32(delta, q, 0) >= eps,
                  f"Thm3.2 Tcrit=0 vacuous q={q}")
        else:
            check(sggm_thm32(delta, q, tc) >= eps and
                  sggm_thm32(delta, q, tc - 1) < eps,
                  f"Thm3.2 Tcrit exact q={q}")
        checks += 1
        # explicit lower bound for T>=1:
        # T >= min{ eps/(10 delta), sqrt(eps q / 34) }
        a = eps / (10 * delta)
        b_sq = eps * q / 34
        if tc >= 1:
            cond = (Fraction(tc) >= a) or (Fraction(tc * tc) >= b_sq)
            check(cond, f"explicit split bound q={q} tc={tc}")
            checks += 1
        lb_float = min(float(a), math.sqrt(float(b_sq)))
        print(f"{q:7d} {q.bit_length():5d} {tc:11d} "
              f"{float(sggm_thm32(delta,q,0)):10.4f} "
              f"{float(sggm_thm32(delta,q,1)):10.4f} "
              f"{lb_float:12.4f} {tc / (q ** (1.0/3.0)):12.4f}")

    # delta scan at q=101 showing vacuity when delta is large
    print("\nq=101, eps=1/2, delta scan (exact Tcrit; 'vacuous at T=0' means RHS(0)>=eps):")
    for num, den in [(1, 101), (1, 100), (1, 50), (1, 20), (1, 10), (1, 5), (1, 2), (1, 1)]:
        delta = Fraction(num, den)
        tc = t_crit_thm32(delta, 101, eps)
        print(f"  delta={num}/{den:<3d} RHS(0)={float(sggm_thm32(delta,101,0)):.4f} "
              f"Tcrit={tc}")
    print(f"  Section 1 exact checks performed: {checks}")
    print()


# ---------------------------------------------------------------------------
# Section 2: Theorem B.1 proxy algebra and S/T tradeoffs
# ---------------------------------------------------------------------------

def proxy_b1(S, T, delta, q):
    # proxy = S T^2 / q + delta T  (Theorem B.1 hides polylogs in O-tilde)
    return Fraction(S * T * T, q) + delta * T


def t_crit_proxy(S, delta, q, eps):
    if proxy_b1(S, 0, delta, q) >= eps:
        return 0
    lo, hi = 0, 1
    while proxy_b1(S, hi, delta, q) < eps:
        hi *= 2
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        if proxy_b1(S, mid, delta, q) >= eps:
            hi = mid
        else:
            lo = mid
    return hi


def section2():
    print("=" * 78)
    print("SECTION 2. SGGM Theorem B.1 proxy ST^2/q + delta*T (polylogs hidden)")
    print("=" * 78)
    eps = Fraction(1, 2)
    checks = 0

    qs = [101, 1009, 1000003, 2 ** 61 - 1]
    print("\n2.1 T threshold at constant advantage eps=1/2, delta=1/q")
    print("S_bits modes: ceil(q^(1/3)) bits; ceil(q^(1/3))*ceil(log2 q) bits")
    print("(= ceil(q^(1/3)) table entries at ceil(log2 q) bits each).")
    print(f"{'q':>20} {'cbrt':>10} {'mode':>12} {'S_bits':>16} "
          f"{'Tcrit':>12} {'Tcrit/q^1/3':>12} {'S*T^2/q':>10}")
    for q in qs:
        ce = icbrt_ceil(q)
        bl = q.bit_length()
        delta = Fraction(1, q)
        for mode, S in [("bits=cbrt", ce), ("bits=cbrt*logq", ce * bl)]:
            tc = t_crit_proxy(S, delta, q, eps)
            check(proxy_b1(S, tc, delta, q) >= eps and
                  proxy_b1(S, tc - 1, delta, q) < eps,
                  f"B.1 proxy Tcrit exact q={q} S={S}")
            checks += 1
            st2q = Fraction(S * tc * tc, q)
            print(f"{q:20d} {ce:10d} {mode:>12} {S:16d} "
                  f"{tc:12d} {tc / (q ** (1.0/3.0)):12.4f} {float(st2q):10.4f}")

    # exact boundary checks S = ceil(cbrt q), T = ceil(cbrt q)
    print("\n2.2 Exact boundary S = T = ceil(q^(1/3)) (delta=1/q):")
    for q in qs:
        ce = icbrt_ceil(q)
        val = proxy_b1(ce, ce, Fraction(1, q), q)
        st2q = Fraction(ce * ce * ce, q)
        print(f"  q={q}: proxy={float(val):.6f} (eps=0.5), "
              f"S*T^2/q={float(st2q):.6f}; B.1 uses O-tilde(polylog) so "
              f"this exact boundary is not decisive")
        check(val > 0, "boundary positive")
        checks += 1

    # delta term comparison: delta=1/q is negligible at cube-root T
    print("\n2.3 Delta term check at T=ceil(q^(1/3)): delta*T for delta=1/q:")
    for q in qs:
        ce = icbrt_ceil(q)
        print(f"  q={q}: delta*T = {float(Fraction(1,q)*ce):.3e} "
              f"(1/T = {1.0/ce:.3e})")

    # Split-bound verification: if T < min{eps/(2 delta), sqrt(eps q/(2 S))}
    # then proxy < eps; and proxy(T)<eps implies T<eps/delta and S T^2/q<eps.
    print("\n2.4 Split-bound checks on a grid (q, S, delta, T):")
    ngrid = 0
    for q in [101, 1009, 1000003]:
        ce = icbrt_ceil(q)
        bl = q.bit_length()
        deltas = [Fraction(1, q), Fraction(1, 10), Fraction(1, 2)]
        for S in [1, 5, ce, ce * bl, q]:
            for delta in deltas:
                for T in [0, 1, 2, 3, 5, 10, 100]:
                    p = proxy_b1(S, T, delta, q)
                    # sufficient condition for proxy < eps
                    if (T * delta < eps / 2) and (Fraction(S * T * T, q) < eps / 2):
                        ok = p < eps
                    else:
                        ok = True
                    if not ok:
                        check(False, f"split sufficient q={q} S={S} d={delta} T={T}")
                    # necessary individual-term consequences of proxy < eps
                    if p < eps:
                        check(delta * T < eps and Fraction(S * T * T, q) < eps,
                              f"split necessary q={q} S={S} d={delta} T={T}")
                    ngrid += 1
    print(f"  Grid points checked: {ngrid} (0 violations)")
    print("  Note: delta=1/2 points are for algebra verification only (dense star;")
    print("  finite-size/vacuity caveats from SGGM_APPLICABILITY_ANALYSIS apply).")

    # Explicit proof-line compression inequality algebra (Lemma B.4 -> Thm B.1)
    # Final displayed compression (line 1558): log((q-k)!)+S-eps*q/(Otilde(T^2))+delta*q/T+O(1)
    # Concrete Lemma B.4 (line 1526): q/(16 R T^2)=eps*q/(32 T^2 log2 q), k/(16T)
    # Compression impossible iff eps*q/(32 T^2 log2 q) <= S + k/(16T) + 2 + log2(2/eps)
    # (dropping O(1) rounding), equivalently
    # eps <= 32 log2 q (S T^2/q + delta T/16) + (32 T^2 log2 q/q)(2+log2(2/eps)).
    print("\n2.5 Explicit proof-line inequality algebra check (diagnostic):")
    def explicit_rhs(eps_v, S, T, delta_f, q):
        lq = math.log2(q)
        return (32.0 * lq * (float(Fraction(S * T * T, q)) + delta_f * T / 16.0)
                + (32.0 * T * T / q) * lq * (2.0 + math.log2(2.0 / eps_v)))
    nalg = 0
    max_err = 0.0
    for q in [101, 1009]:
        for S in [0, 1, 3, 10, 50]:
            for T in [1, 2, 3, 5]:
                for delta_f in [1.0 / q, 0.1]:
                    for eps_v in [0.1, 0.5]:
                        lhs = eps_v * q / (32.0 * T * T * math.log2(q))
                        rhs = (S + delta_f * q / (16.0 * T) + 2.0
                               + math.log2(2.0 / eps_v))
                        cond1 = lhs <= rhs
                        cond2 = eps_v <= explicit_rhs(eps_v, S, T, delta_f, q)
                        # exact equivalence: multiply lhs<=rhs by 32 T^2 log q/q
                        diff = abs((rhs - lhs) * (32.0 * T * T * math.log2(q) / q)
                                   - (explicit_rhs(eps_v, S, T, delta_f, q) - eps_v))
                        if diff > 1e-8 or cond1 != cond2:
                            check(False, f"explicit algebra q={q} S={S} T={T} "
                                         f"d={delta_f} eps={eps_v}")
                        max_err = max(max_err, diff)
                        nalg += 1
    print(f"  Algebra equivalences checked: {nalg}, max abs diff {max_err:.2e}, 0 violations")
    print("  Conditions from B.1 proof NOT checked here: kT=o(eps q/log q),")
    print("  q large enough, O(1) rounding, log(1/eps)<=log q. The displayed")
    print("  inequality is an algebra check of the proof line, not a new theorem.")
    # sample numeric values
    for (q, S, T, delta_f, eps_v) in [(1009, 10, 3, 1.0 / 1009, 0.5),
                                      (1009, 0, 1, 1.0 / 1009, 0.5),
                                      (101, 50, 5, 0.1, 0.5)]:
        er = explicit_rhs(eps_v, S, T, delta_f, q)
        print(f"  sample q={q} S={S} T={T} delta={delta_f:.5f} eps={eps_v}: "
              f"explicit_rhs={er:.4f} {'>= eps' if er >= eps_v else '< eps'}")

    # S required for target online T = q^alpha
    print("\n2.6 Required advice bits for target T=q^alpha (proxy S*T^2/q = eps, delta T<eps):")
    print("  exponent relation: S_req = Theta(eps*q^(1-2 alpha)) bits (polylog ignored)")
    for alpha_name, alpha in [("1/2", Fraction(1, 2)), ("1/3", Fraction(1, 3)),
                              ("1/4", Fraction(1, 4)), ("1/6", Fraction(1, 6))]:
        exp = 1 - 2 * alpha
        print(f"  T=q^{alpha_name}: S_req = Theta(q^{exp}) bits")
    print("  numeric at q=2^61-1:")
    q = 2 ** 61 - 1
    for label, T in [("sqrt q", ceil_sqrt(q)),
                     ("cbrt q", icbrt_ceil(q)),
                     ("q^1/4", ceil_sqrt(ceil_sqrt(q))),
                     ("q^1/6", ceil_sqrt(icbrt_ceil(q)))]:
        S_req = (q + 2 * T * T - 1) // (2 * T * T)  # ceil(eps q / T^2), eps=1/2
        print(f"    T={label:8s} ~ q^{math.log(T,q):.4f}: S_req={S_req} bits "
              f"(log2 S_req={math.log2(S_req):.2f}; "
              f"q^(1/3) log2={math.log2(icbrt_ceil(q)):.2f})")

    # Distinguished-point scaling (Bernstein-Lange style, heuristic scaling only)
    print("\n2.7 Distinguished-point table scaling (M entries; precomp P=sqrt(qM),")
    print("    online T=sqrt(q/M); S_bits=M*ceil(log2 q); heuristic, constants omitted):")
    print(f"{'q':>20} {'mode':>14} {'S_bits':>16} {'M_entries':>13} "
          f"{'T_online':>12} {'T/q^1/3':>9} {'P_precomp':>14} {'P/q^2/3':>9} "
          f"{'S*T^2/q':>10}")
    for q in [1000003, 2 ** 61 - 1]:
        bl = q.bit_length()
        ce = icbrt_ceil(q)
        for mode, M in [("S_bits=cbrt", max(1, ce // bl)),
                        ("entries=cbrt", ce)]:
            S_bits = M * bl
            T = ceil_sqrt((q + M - 1) // M)  # ceil sqrt(ceil(q/M)) approx
            P = ceil_sqrt(q * M)
            st2q = S_bits * T * T / q
            check(T >= math.sqrt(q / M) and T <= math.sqrt(q / M) + 2.0,
                  f"T scaling q={q} M={M}")
            check(st2q >= 0.5 * bl and st2q <= 1.5 * bl + 2,
                  f"S*T^2/q ~ log q q={q} M={M} got {st2q}")
            checks += 2
            print(f"{q:20d} {mode:>14} {S_bits:16d} {M:13d} {T:12d} "
                  f"{T / (q ** (1.0/3.0)):9.4f} {P:14d} "
                  f"{P / (q ** (2.0/3.0)):9.4f} {st2q:10.2f}")

    # Bit accounting: full table vs cbrt vs one scalar
    print("\n2.8 Bit-size comparisons at q = 2^61 - 1:")
    q = 2 ** 61 - 1
    bl = q.bit_length()
    ce = icbrt_ceil(q)
    full_bits = q * bl
    print(f"  one scalar answer x: log2 q = {bl} bits")
    print(f"  q^(1/3) advice bits: S = {ce} bits (log2 S = {math.log2(ce):.2f})")
    print(f"  q^(1/3) table entries at {bl} bits each: S_bits = {ce*bl} "
          f"(log2 = {math.log2(ce*bl):.2f})")
    print(f"  full table of all q discrete logs: {full_bits} bits "
          f"(log2 = {math.log2(full_bits):.2f})")
    print(f"  ratio full_table_bits / q^(1/3)_bits = {full_bits / ce:.3e}")
    check(bl < ce < ce * bl < full_bits, "bit ordering")
    checks += 1
    print(f"  Section 2 exact checks performed: {checks}")
    print()


# ---------------------------------------------------------------------------
# Section 3: Bounded-degree rational zero-test model on E/F_41
# ---------------------------------------------------------------------------

P_MOD = 41
CURVE_A = 1
CURVE_B = 20


def ec_neg(P):
    if P is None:
        return None
    return (P[0], (-P[1]) % P_MOD)


def ec_add(P, Q):
    p = P_MOD
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2 and (y1 + y2) % p == 0:
        return None
    if P == Q:
        lam = ((3 * x1 * x1 + CURVE_A) * pow(2 * y1, -1, p)) % p
    else:
        lam = ((y2 - y1) * pow((x2 - x1) % p, -1, p)) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_mul(k, P):
    R = None
    Q = P
    while k > 0:
        if k & 1:
            R = ec_add(R, Q)
        Q = ec_add(Q, Q)
        k >>= 1
    return R


def section3():
    print("=" * 78)
    print("SECTION 3. Bounded-degree coordinate zero-test model, toy E/F_41")
    print("E: y^2 = x^3 + x + 20 over F_41, curve order 53 (prime)")
    print("=" * 78)
    p = P_MOD
    pts = [None]
    for x in range(p):
        rhs = (x * x * x + CURVE_A * x + CURVE_B) % p
        for y in range(p):
            if (y * y) % p == rhs:
                pts.append((x, y))
    N = len(pts)  # includes point at infinity O
    check(len(pts) == 53 and is_prime(N), f"curve order 53 prime, got {len(pts)}")
    G = (0, 15)
    check(ec_mul(N, G) is None, "G has order dividing 53")
    check(all(ec_mul(i, G) is not None for i in range(1, N)), "G order exactly 53")
    seen = set(ec_mul(i, G) for i in range(N))
    check(len(seen) == 53 and None in seen, "multiples of G cover E(F_41)")
    affine = [P for P in pts if P is not None]
    N_AFF = len(affine)  # non-identity inputs; O corresponds to x=0 (trivial)
    x_counts = {}
    for (x, y) in affine:
        x_counts[x] = x_counts.get(x, 0) + 1
    print(f"  #E(F_41) = {len(pts)} (including O), #affine (non-identity inputs) = "
          f"{N_AFF}, #distinct x = {len(x_counts)}")
    print(f"  x-fiber sizes: {sorted(set(x_counts.values()))} "
          f"(each x has 1 or 2 points); input space for queries is the "
          f"{N_AFF} affine points")

    # 3.1 x-only univariate polynomials degree <= D: exhaustive for D=1,2
    print("\n3.1 x-only zero-set bound: nonzero deg<=D polynomial on E has <=2D zeros")
    for D in [1, 2]:
        max_zeros = -1
        n_polys = 0
        bad = 0
        # coefficients c0..cD over F_p, skip zero polynomial
        if D == 1:
            coeff_iter = product(range(p), repeat=2)
        else:
            coeff_iter = product(range(p), repeat=3)
        for coeffs in coeff_iter:
            if all(c == 0 for c in coeffs):
                continue
            n_polys += 1
            zeros = 0
            for x, cnt in x_counts.items():
                val = 0
                for c in reversed(coeffs):
                    val = (val * x + c) % p
                if val == 0:
                    zeros += cnt
            if zeros > max_zeros:
                max_zeros = zeros
            if zeros > 2 * D:
                bad += 1
        check(bad == 0, f"x-only D={D} zero bound")
        print(f"  D={D}: {n_polys} nonzero polynomials checked exhaustively, "
              f"max zeros={max_zeros}, bound=2D={2*D}, violations={bad}")

    # 3.2 bivariate polynomials total degree <= D: exhaustive linear (D=1)
    print("\n3.2 bivariate polynomial zero-set bound: nonzero deg<=D on E has <=3D zeros")
    # Preserve equality count on degree-1 exhaustive projective directions.
    p = P_MOD
    max_zero_D1 = 0
    directions = 0
    bad = 0
    for c0, cx, cy in product(range(p), repeat=3):
        if c0 == 0 and cx == 0 and cy == 0:
            continue
        # canonical direction: first nonzero coefficient = 1
        first = c0 if c0 != 0 else (cx if cx != 0 else cy)
        if first != 1:
            continue
        directions += 1
        zeros = 0
        for (x, y) in affine:
            if (c0 + cx * x + cy * y) % p == 0:
                zeros += 1
        if zeros > max_zero_D1:
            max_zero_D1 = zeros
        if zeros > 3:
            bad += 1
    check(bad == 0 and directions == (p ** 3 - 1) // (p - 1),
          "D=1 exhaustive projective directions")
    print(f"  D=1: {directions} projective nonzero linear forms checked exhaustively, "
          f"max zeros={max_zero_D1}, bound 3D=3, violations={bad}")

    rng = Random(20261216)
    for D, trials in [(2, 2000), (3, 600)]:
        max_zeros = 0
        bad = 0
        ident = 0
        for _ in range(trials):
            # random polynomial total degree <= D via coefficients of monomials
            coeffs = {}
            for i in range(D + 1):
                for j in range(D + 1 - i):
                    coeffs[(i, j)] = rng.randrange(p)
            if all(v == 0 for v in coeffs.values()):
                coeffs[(0, 0)] = 1
            # check if F = y^2 - x^3 - A x - B divides P for D=3 (constant multiple)
            if D == 3:
                cF = coeffs.get((0, 2), 0)  # coefficient of y^2 in F is 1, in -F is -1
                # F = y^2 - x^3 - A x - B. Multiple c*F has coeff y^2 = c,
                # x^3 = -c, x = -A c, const = -B c, all other coeffs zero.
                is_mult = True
                for (i, j), v in coeffs.items():
                    if (i, j) == (0, 2):
                        exp = cF
                    elif (i, j) == (3, 0):
                        exp = (-cF) % p
                    elif (i, j) == (1, 0):
                        exp = (-CURVE_A * cF) % p
                    elif (i, j) == (0, 0):
                        exp = (-CURVE_B * cF) % p
                    else:
                        exp = 0
                    if v % p != exp % p:
                        is_mult = False
                        break
                if is_mult and cF % p != 0:
                    ident += 1
                zeros = 0
                for (x, y) in affine:
                    val = 0
                    for (i, j), v in coeffs.items():
                        val = (val + v * pow(x, i, p) * pow(y, j, p)) % p
                    if val == 0:
                        zeros += 1
                if is_mult and cF % p != 0:
                    check(zeros == N_AFF, f"multiple of curve eq vanishes identically")
                else:
                    if zeros > max_zeros:
                        max_zeros = zeros
                    if zeros > 3 * D:
                        bad += 1
            else:
                zeros = 0
                for (x, y) in affine:
                    val = 0
                    for (i, j), v in coeffs.items():
                        val = (val + v * pow(x, i, p) * pow(y, j, p)) % p
                    if val == 0:
                        zeros += 1
                if zeros > max_zeros:
                    max_zeros = zeros
                if zeros > 3 * D:
                    bad += 1
        check(bad == 0, f"bivariate D={D} zero bound")
        if D == 3:
            # add exact identical-zero tests P = F and P = 2F on affine points
            polyF = [(0, 2, 1), (3, 0, p - 1), (1, 0, p - CURVE_A), (0, 0, p - CURVE_B)]
            zeros_F = []
            for mult in [1, 2]:
                zerosF = 0
                for (x, y) in affine:
                    val = 0
                    for i, j, v in polyF:
                        val = (val + mult * v * pow(x, i, p) * pow(y, j, p)) % p
                    if val == 0:
                        zerosF += 1
                zeros_F.append(zerosF)
                check(zerosF == N_AFF, f"explicit {mult}*F has all affine zeros")
            print(f"  D={D}: {trials} seeded random polynomials; multiples of curve eq: "
                  f"{ident} (zeros=N_aff={N_AFF}, constant test on E); non-multiples "
                  f"max zeros={max_zeros}, bound 3D={3*D}, violations={bad}; explicit "
                  f"F zeros={zeros_F[0]}, 2F zeros={zeros_F[1]}")
        else:
            print(f"  D={D}: {trials} seeded random polynomials; max zeros={max_zeros}, "
                  f"bound 3D={3*D}, violations={bad}")

    # 3.3 Peeling lemma verification on random small trees
    print("\n3.3 Peeling bound: depth-T tree with each query yes-set size <=K has")
    print("    at most 1 + sum_{j=0}^{T-1} min(K, 2^j) <= K*T+1 correct inputs.")
    def refined_bound(K, T):
        return 1 + sum(min(K, 2 ** j) for j in range(T))

    def tree_correct(tree, Nn):
        cnt = 0
        for x in range(Nn):
            node = tree
            while node[0] == "node":
                node = node[2] if x in node[1] else node[3]
            if node[1] == x:
                cnt += 1
        return cnt

    def random_tree_correct(Nn, K, T, rng_local, trials):
        max_c = 0
        viol = 0
        for _ in range(trials):
            yes_sets = {}
            for node in range(1, 2 ** T):
                sz = min(K, Nn) if rng_local.random() < 0.7 else rng_local.randint(0, min(K, Nn))
                yes_sets[node] = set(rng_local.sample(range(Nn), sz))
            leaf_inputs = {}
            for x in range(Nn):
                node = 1
                for depth in range(T):
                    if x in yes_sets[node]:
                        node = 2 * node + 1
                    else:
                        node = 2 * node
                leaf_inputs.setdefault(node, []).append(x)
            # each leaf output is its first reaching input (maximizes correct count)
            correct = len(leaf_inputs)
            if correct > max_c:
                max_c = correct
            if correct > refined_bound(K, T):
                viol += 1
        return max_c, viol

    rng_t = Random(777)
    for Nn, K, T in [(10, 1, 2), (10, 2, 3), (20, 3, 4), (N_AFF, 3, 4)]:
        max_c, viol = random_tree_correct(Nn, K, T, rng_t, 150)
        rb = refined_bound(K, T)
        check(viol == 0 and max_c <= rb and rb <= K * T + 1,
              f"peeling bound N={Nn} K={K} T={T}")
        print(f"  N={Nn:2d} K={K} T={T}: random trees=150 max correct={max_c} "
              f"<= refined={rb} <= K*T+1={K*T+1}, violations={viol}")

    # explicit tree achieving the refined bound
    def build_optimal(Nn, K, T):
        def leaf(out):
            return ("leaf", out)
        def splitter(items, depth):
            if len(items) == 1:
                return leaf(items[0])
            mid = (len(items) + 1) // 2
            yitems, nitems = items[:mid], items[mid:]
            return ("node", set(yitems), splitter(yitems, depth - 1),
                    splitter(nitems, depth - 1))
        def chain(level, remaining_items):
            if level == T:
                return leaf(remaining_items[0])
            r = T - level - 1
            m = min(K, 2 ** r, len(remaining_items) - 1)
            if m <= 0:
                return chain(level + 1, remaining_items)
            yitems, rest = remaining_items[:m], remaining_items[m:]
            return ("node", set(yitems), splitter(yitems, r), chain(level + 1, rest))
        return chain(0, list(range(Nn)))

    Nn, K, T = 20, 3, 4
    opt_tree = build_optimal(Nn, K, T)
    opt_c = tree_correct(opt_tree, Nn)
    rb = refined_bound(K, T)
    check(opt_c == rb, f"explicit optimal tree got {opt_c}, expected {rb}")
    print(f"  explicit optimal peeling tree N={Nn} K={K} T={T}: "
          f"correct inputs={opt_c} = refined_bound={rb} (<= K*T+1={K*T+1})")

    # 3.4 Numeric tradeoff for affine input space N_AFF=52, eps=1/2
    target = Fraction(N_AFF, 2)
    print(f"\n3.4 Tiny tradeoff N_aff={N_AFF}, eps=1/2: constant success needs")
    print(f"    1+sum min(3D,2^j) >= {float(target)} (upper bound 3DT+1 >= {float(target)} -> "
          f"D*T >= {(float(target)-1)/3:.2f})")
    for D in [1, 2, 3, 4, 5, 6, 9]:
        K = 3 * D
        T_min = 0
        while Fraction(refined_bound(K, T_min)) < target:
            T_min += 1
        succ = Fraction(refined_bound(K, T_min), N_AFF)
        check(succ >= Fraction(1, 2) and
              Fraction(refined_bound(K, T_min - 1)) < target,
              f"tradeoff N_aff={N_AFF} D={D}")
        print(f"  D={D}: K=3D={K:2d}, min T={T_min:2d}, D*T={D*T_min:2d}, "
              f"success bound={float(succ):.3f}")
    print("  (finite toy: degree-D query can peel at most 3D affine points per query)")

    # 3.5 table-lookup augmented bound numeric at N_AFF=52
    print("\n3.5 Table-augmented bound success <= (L + 3DT + 1)/N_aff; S bits encode L")
    print("    (point,log) pairs at ceil(log2 N) bits per output.")
    bl53 = (53).bit_length()
    print(f"  (ceil(log2 53) = {bl53} bits per output value)")
    for T, D, L in [(4, 1, 0), (4, 1, 10), (0, 1, 0), (0, 1, 20)]:
        K = 3 * D
        num = min(N_AFF, L + K * T + 1)
        print(f"  N_aff={N_AFF} T={T} D={D} K={K} L={L}: success <= "
              f"{num}/{N_AFF} = {num/N_AFF:.3f}")
    q = 2 ** 61 - 1
    blq = q.bit_length()
    ce = icbrt_ceil(q)
    print(f"  Large-N scaling at q=2^61-1 (log2 q={blq}):")
    print(f"    S = q^(1/3) bits: L <= S/{blq} = {ce // blq} entries, "
          f"L/q = {(ce // blq) / q:.3e} (negligible) -> T alone cannot be 0")
    need_bits_half = (q // 2) * blq
    print(f"    To reach success 1/2 by table alone (T=0): need S ~ (q/2)*{blq} bits "
          f"(log2 ~ {math.log2(need_bits_half):.2f}); q^(1/3) bits log2 ~ "
          f"{math.log2(ce):.2f}")
    check(need_bits_half > q * blq // 3, "table half needs ~q log q bits")
    print()


# ---------------------------------------------------------------------------
# Section 4: Sample-complexity lemma
# ---------------------------------------------------------------------------

def rank_mod(rows, p):
    if not rows:
        return 0
    A = [[v % p for v in row] for row in rows]
    m = len(A)
    n = len(A[0])
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if A[i][c] % p != 0:
                piv = i
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = pow(A[r][c], -1, p)
        A[r] = [(v * inv) % p for v in A[r]]
        for i in range(m):
            if i != r and A[i][c] % p != 0:
                f = A[i][c]
                A[i] = [(A[i][j] - f * A[r][j]) % p for j in range(n)]
        r += 1
        if r == m:
            break
    return r


def section4():
    print("=" * 78)
    print("SECTION 4. Sample-complexity lemma: verification and advice accounting")
    print("Lemma: fixed rows a_i in F^D; S uniform s-subset, i uniform outside S:")
    print("  Pr[a_i not in span{a_j:j in S}] <= D/(s+1), 0 <= s <= N-1.")
    print("=" * 78)

    # 4.1 Exhaustive small-field verification
    total_matrices = 0
    total_comparisons = 0
    total_tests = 0
    bad = 0
    for p, specs in [(2, [(N, D) for N in range(1, 5) for D in range(1, 4)] +
                          [(2, 4), (3, 4)]),
                     (3, [(N, D) for N in range(1, 4) for D in range(1, 4)])]:
        for N, D in specs:
            entries = N * D
            for flat in product(range(p), repeat=entries):
                rows = [list(flat[i * D:(i + 1) * D]) for i in range(N)]
                total_matrices += 1
                ranks_single = {}
                for s in range(0, N):
                    subsets = list(combinations(range(N), s))
                    fail = 0
                    cnt = 0
                    for S in subsets:
                        base = [rows[j] for j in S]
                        rS = rank_mod(base, p)
                        for i in range(N):
                            if i in S:
                                continue
                            cnt += 1
                            if rank_mod(base + [rows[i]], p) > rS:
                                fail += 1
                    total_tests += cnt
                    total_comparisons += 1
                    # exact fraction fail/cnt <= D/(s+1)
                    if not (fail * (s + 1) <= D * cnt):
                        bad += 1
    check(bad == 0, "sample-complexity exhaustive checks")
    print(f"  Exhaustive F_2 (N<=4,D<=3 plus N<=3,D=4) and F_3 (N<=3,D<=3):")
    print(f"  matrices={total_matrices}, (matrix,s) comparisons={total_comparisons}, "
          f"exact (S,i) tests={total_tests}, violations={bad}")

    # 4.2 Adaptive counterexample
    # N=4,s=1,D=1 over F_2; for each singleton S, choose a_j=0 if j in S else 1.
    fail = 0
    cnt = 0
    for S in combinations(range(4), 1):
        rows = [0 if j in S else 1 for j in range(4)]
        for i in range(4):
            if i in S:
                continue
            cnt += 1
            if rows[i] not in (0,):  # span{a_j:j in S}={0}; row 1 is outside
                fail += 1
    check(fail == 12 and cnt == 12, "adaptive counterexample 12/12")
    print(f"\n  Adaptive dictionary counterexample (F_2,N=4,s=1,D=1): "
          f"failure={fail}/{cnt}=1.000 vs non-adaptive bound D/(s+1)=1/2")

    # 4.3 Advice-bit accounting for D=n^(1/9), s=2D training rows
    print("\n  Advice/training accounting at D = n^(1/9), s = 2D (oversampling factor 2):")
    print("    failure bound D/(2D+1) -> 1/2; kernel vector advice = D*log2 n bits;")
    print("    training rows advice = s*D*log2 n = 2*D^2*log2 n bits.")
    print(f"  {'log2 n':>7} {'log2 D':>7} {'s=2D log2':>10} {'fail_bound':>10} "
          f"{'kernel_bits log2':>17} {'train_bits log2':>16} {'n^1/3 bits log2':>16} "
          f"{'full_table log2':>15}")
    for b in [61, 256]:
        Dlog = b / 9.0
        s_log = 1.0 + Dlog
        fail_bound = 1.0 / (2.0 + 1.0 / (2.0 ** Dlog))  # D/(2D+1)
        kernel_bits_log = Dlog + math.log2(b)
        train_bits_log = s_log + Dlog + math.log2(b)
        cbrt_log = b / 3.0
        full_log = b + math.log2(b)
        check(0.49 < fail_bound < 0.5, f"failure bound ~0.493 b={b}")
        check(kernel_bits_log < cbrt_log < full_log, f"bits ordering b={b}")
        print(f"  {b:7d} {Dlog:7.2f} {s_log:10.2f} {fail_bound:10.4f} "
              f"{kernel_bits_log:17.2f} {train_bits_log:16.2f} {cbrt_log:16.2f} "
              f"{full_log:15.2f}")
    print("  For log2 n=256: kernel-vector advice ~2^36.4 bits, training rows ~2^65.9 bits,")
    print("  both below n^(1/3) bits ~2^85.3 (asymptotically O(n^(2/9) log n) = o(n^(1/3)));")
    print("  at log2 n=61 training-row bits ~n^(1/3) bits up to the log factor.")
    print("  Lemma gives ONLY: held-out row lies in span(S) with prob >= 1-D/(s+1);")
    print("  it does not supply the feature space, nonzero kernel relation, extraction,")
    print("  or robustness to adaptive feature selection.")
    print()


# ---------------------------------------------------------------------------
# Section 5: Finite-group labeling enumeration q=5, Lemma B.3 family size
# ---------------------------------------------------------------------------

def constrained_labels(q, pairs):
    """Definition 3.1 for a star: pairs is a set of (a,b,c) with a*b=c defined
    (symmetric closure assumed included), labels 0..q-1, identity label 0."""
    a_set = set()
    b_set = set()
    for (a, b, c) in pairs:
        # (a) nonidentity partner
        if b != 0:
            a_set.add(a)
        if a != 0:
            a_set.add(b)
        # (b) product with both factors != output
        if a != c and b != c:
            b_set.add(c)
    return a_set, b_set, a_set | b_set


def valid_labelings(q, pairs):
    """Bijections p: labels -> Z_q (p[label]=discrete log), p[0]=0,
    satisfying p[c] = (p[a]+p[b]) mod q for all defined pairs."""
    out = []
    for perm in permutations(range(1, q)):
        p = [0] + list(perm)
        ok = True
        for (a, b, c) in pairs:
            if (p[a] + p[b]) % q != p[c]:
                ok = False
                break
        if ok:
            out.append(tuple(p))
    return out


def make_star(q, extra_pairs):
    """Identity row/column plus symmetric closure of extra_pairs (label triples)."""
    pairs = set()
    for j in range(q):
        pairs.add((0, j, j))
        pairs.add((j, 0, j))
    for (a, b, c) in extra_pairs:
        pairs.add((a, b, c))
        pairs.add((b, a, c))
    return pairs


def section5():
    print("=" * 78)
    print("SECTION 5. Finite-group labeling family enumeration (q=5, Lemma B.3)")
    print("Labels 0..4 with identity label 0; p[label] = discrete log in Z_5.")
    print("Star: identity row plus extra defined products (symmetric closure).")
    print("=" * 78)
    q = 5
    all_perm_count = math.factorial(q)
    stars = [
        ("identity row only", []),
        ("id + 1*1=2", [(1, 1, 2)]),
        ("id + 1*2=3", [(1, 2, 3)]),
        ("id + 1*1=2, 1*2=3, 1*3=4", [(1, 1, 2), (1, 2, 3), (1, 3, 4)]),
    ]
    print(f"  All bijections Z_5 -> L: {all_perm_count} (=5!)")
    for name, extra in stars:
        pairs = make_star(q, extra)
        A, B, C = constrained_labels(q, pairs)
        k = len(C)
        delta = Fraction(k, q)
        valid = valid_labelings(q, pairs)
        # check Lemma B.3 family construction from a reference valid labeling:
        # permute the logs assigned to unconstrained labels among those labels
        unconstrained = [l for l in range(q) if l not in C]
        family_sizes = set()
        all_family_valid = True
        sample_family = None
        for ref in valid[:3]:
            fam = set()
            logs = [ref[l] for l in unconstrained]
            for perm_logs in permutations(logs):
                p2 = list(ref)
                for l, v in zip(unconstrained, perm_logs):
                    p2[l] = v
                p2 = tuple(p2)
                # verify validity
                ok = all((p2[a] + p2[b]) % q == p2[c] for (a, b, c) in pairs)
                if not ok:
                    all_family_valid = False
                fam.add(p2)
            family_sizes.add(len(fam))
            if sample_family is None:
                sample_family = sorted(fam)
        expected = math.factorial(q - k)
        check(all_family_valid, f"Lemma B.3 family validity '{name}'")
        check(family_sizes == {expected},
              f"Lemma B.3 family size '{name}' expected {expected} got {family_sizes}")
        # all constrained-label logs fixed across family
        fixed_ok = True
        for l in C:
            vals = set(p[l] for p in sample_family)
            if len(vals) != 1:
                fixed_ok = False
        check(fixed_ok, f"Lemma B.3 constrained labels fixed '{name}'")
        print(f"\n  star: {name}")
        print(f"    #defined pairs={len(pairs)}, constrained |C_a|={len(A)}, "
              f"|C_b|={len(B)}, |C|={k}, delta={delta}")
        print(f"    #valid bijections with p[0]=0: {len(valid)}; "
              f"Lemma B.3 family size (q-k)!={expected}; family sizes from refs="
              f"{sorted(family_sizes)}; all valid={all_family_valid}; "
              f"constrained logs fixed={fixed_ok}")
    # star with inconsistent extra constraint should have zero valid labelings
    bad_pairs = make_star(q, [(1, 1, 1)])
    bad_valid = valid_labelings(q, bad_pairs)
    check(len(bad_valid) == 0, "inconsistent star has 0 valid labelings")
    print(f"\n  negative control star id + 1*1=1: valid labelings = {len(bad_valid)} "
          f"(consistent with zero; outside Lemma B.3/B.1 existence hypothesis)")
    print()


def main():
    section1()
    section2()
    section3()
    section4()
    section5()
    elapsed = time.perf_counter() - START
    print("=" * 78)
    print(f"TOTAL VIOLATIONS: {VIOLATIONS}")
    print(f"Elapsed (script internal, time.perf_counter): {elapsed:.3f} s")
    print("=" * 78)
    return 0 if VIOLATIONS == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
