#!/usr/bin/env python3
"""
Split pair-sum algebra / norm zero-divisor test for m=6 (toy experiment).

Idea (fresh algebraic hypothesis, related to direction 1):
  S = factor-base x-coordinates, |S|=B.
  R2(Y) = product_{s in S} S3(s,s,Y) * product_{s<t} S3(s,t,Y)
        = monic polynomial of degree B^2 whose roots are all x-coordinates
          of signed sums/differences of pairs of factor-base x-orbits.
  Since every factor splits over F_p, A = F_p[Y]/(R2) is isomorphic to
  F_p^N with N = B^2.

For a target x-coordinate T, define the norm element
  H_T(Y1,Y2) = prod_{alpha: R2(alpha)=0} S4(Y1,Y2,alpha,T)
in F_p[Y1,Y2].  Then
  exists 6-term decomposition of T into factor-base x-orbits
  <=> exists y1,y2 in Roots(R2) with H_T(y1,y2)=0
  <=> H_T is a zero divisor (has a zero coordinate) in A (x) A.

The naive test materializes H_T as a bivariate polynomial (or evaluates it
on N^2 pairs).  This toy measures:
  * coefficient count / degree of R2 (size N = B^2),
  * coefficient count / bidegree of H_T (expected Theta(N^2) = Theta(B^4)),
  * time to build them,
  * exact agreement of the zero-divisor test with brute-force 6-sum
    reachability on T101 (p=101, n=107).

If the required cost exponent in B is >= 2 for the per-target test, the
hypothesis fails the m=6, O(B^{1+o(1)}) target (total n^{1/3}).
"""

from __future__ import annotations

import math
import random
import time
import warnings

import sympy as sp

warnings.filterwarnings("ignore")


FIXTURE = dict(name="T101", p=101, a=59, b=6, n=107, G=(78, 4), Q=(28, 28))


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
        lam = (3 * x1 * x1 + a) * pow(2 * y1 % p, -1, p) % p
    else:
        lam = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_mul(k, P, p, a):
    R = None
    A = P
    while k:
        if k & 1:
            R = ec_add(R, A, p, a)
        A = ec_add(A, A, p, a)
        k >>= 1
    return R


def point_from_x(x, p, a, b):
    rhs = (x * x * x + a * x + b) % p
    for y in range(p):
        if y * y % p == rhs:
            return (x, y)
    return None


def pick_S(n, G, p, a, B, rng):
    xs = []
    while len(xs) < B:
        s = rng.randrange(1, n)
        P = ec_mul(s, G, p, a)
        if P is not None and P[0] not in xs:
            xs.append(P[0])
    return xs


# --------------------------------------------------------------------------
# univariate polynomial helpers over F_p (coefficients low->high)
# --------------------------------------------------------------------------


def upoly_mul(A, B, p):
    C = [0] * (len(A) + len(B) - 1)
    for i, ai in enumerate(A):
        if ai:
            for j, bj in enumerate(B):
                C[i + j] = (C[i + j] + ai * bj) % p
    return C


def upoly_roots(A, p):
    """Roots in F_p of a squarefree split polynomial given by coeff list."""
    # use sympy factor list over GF(p) for reliability on tiny degrees
    z = sp.Symbol("z")
    expr = sum(sp.Integer(c) * z ** i for i, c in enumerate(A))
    _, facs = sp.factor_list(expr, modulus=p)
    roots = []
    for fac, mult in facs:
        poly = sp.Poly(fac, z, modulus=p)
        if poly.degree() == 1:
            c0 = int(poly.coeff_monomial(1))
            r = (-c0) % p
            roots.extend([r] * mult)
    return sorted(roots)


def f3_coeffs(A, Bv, p, a, b):
    """Return f3(A,Bv,C) as polynomial in C (coeffs c2,c1,c0) over F_p."""
    # (A-B)^2 C^2 - 2[(A+B)(AB+a)+2b] C + (AB-a)^2 - 4b(A+B)
    c2 = ((A - Bv) ** 2) % p
    c1 = (-2 * ((A + Bv) * (A * Bv + a) + 2 * b)) % p
    c0 = ((A * Bv - a) ** 2 - 4 * b * (A + Bv)) % p
    return [c0, c1, c2]


def quad_roots_fp(coeffs, p):
    """Roots in F_p of c0 + c1 x + c2 x^2 (with c2 != 0)."""
    c0, c1, c2 = coeffs
    if c2 % p == 0:
        if c1 % p == 0:
            return []
        return [(-c0 * pow(c1, -1, p)) % p]
    disc = (c1 * c1 - 4 * c2 * c0) % p
    if disc == 0:
        return [(-c1 * pow(2 * c2, -1, p)) % p]
    if pow(disc, (p - 1) // 2, p) != 1:
        return []
    # p = 3 mod 4 for p=101? 101 = 1 mod 4; use sympy sqrt_mod
    r = sp.sqrt_mod(disc, p)
    if r is None:
        return []
    inv = pow(2 * c2, -1, p)
    return sorted({((-c1 + r) * inv) % p, ((-c1 - r) * inv) % p})


def reachable_x_sets(S, max_m, p, a, b):
    """R[k] = set of x-coords of signed sums of k factor-base x-orbits."""
    R = [set() for _ in range(max_m + 1)]
    R[1] = set(S)
    for k in range(1, max_m):
        nxt = set()
        for A in R[k]:
            for Bv in S:
                for r in quad_roots_fp(f3_coeffs(A, Bv, p, a, b), p):
                    nxt.add(r)
        R[k + 1] = nxt
    return R


# --------------------------------------------------------------------------
# bivariate polynomials over F_p: dict {(i,j): coeff}
# --------------------------------------------------------------------------


def bivar_mul(A, B, p):
    if not A or not B:
        return {}
    C = {}
    for (i, j), ai in A.items():
        if ai == 0:
            continue
        for (k, l), bk in B.items():
            if bk:
                key = (i + k, j + l)
                C[key] = (C.get(key, 0) + ai * bk) % p
    return {k: v for k, v in C.items() if v % p}


def bivar_add(A, B, p):
    C = dict(A)
    for k, v in B.items():
        C[k] = (C.get(k, 0) + v) % p
    return {k: v for k, v in C.items() if v % p}


def bivar_scale(A, c, p):
    c %= p
    if c == 0:
        return {}
    return {k: (v * c) % p for k, v in A.items() if (v * c) % p}


def bivar_eval(A, y1, y2, p):
    # evaluate by nested Horner on dense max degrees (small)
    if not A:
        return 0
    d1 = max(i for i, j in A)
    d2 = max(j for i, j in A)
    total = 0
    # precompute powers
    pow1 = [1] * (d1 + 2)
    for i in range(1, d1 + 2):
        pow1[i] = pow1[i - 1] * y1 % p
    pow2 = [1] * (d2 + 2)
    for j in range(1, d2 + 2):
        pow2[j] = pow2[j - 1] * y2 % p
    for (i, j), c in A.items():
        total = (total + c * pow1[i] % p * pow2[j]) % p
    return total


# --------------------------------------------------------------------------
# f4 = Res_U(f3(X1,X2,U), f3(U,X3,X4)) via quadratic resultant formula
# --------------------------------------------------------------------------


def quad_res_vectors(a2, a1, a0, b2, b1, b0, p):
    """Resultant of a2 U^2+a1 U+a0 and b2 U^2+b1 U+b0: returns (R2,R1,R0)
    as polynomials in remaining variables? Here we instead build f4(O) via
    sympy with integer coefficients once, then substitute mod p."""
    raise NotImplementedError


def build_f4_symbolic(a, b):
    X1, X2, X3, X4, U = sp.symbols("X1 X2 X3 X4 U")
    F = lambda A, Bv, C: sp.expand(
        (A - Bv) ** 2 * C ** 2
        - 2 * ((A + Bv) * (A * Bv + a) + 2 * b) * C
        + (A * Bv - a) ** 2
        - 4 * b * (A + Bv)
    )
    f_left = sp.Poly(F(X1, X2, U), U)
    # coefficients in U: a2 U^2 + a1 U + a0
    a2, a1, a0 = [f_left.coeff_monomial(U ** k) for k in (2, 1, 0)]
    f_right = sp.Poly(F(U, X3, X4), U)
    b2, b1, b0 = [f_right.coeff_monomial(U ** k) for k in (2, 1, 0)]
    # Res of two quadratics in U
    R = sp.expand((a2 * b0 - a0 * b2) ** 2 - (a2 * b1 - a1 * b2) * (a1 * b0 - a0 * b1))
    return R, (X1, X2, X3, X4)


def f4_bivar_at(f4_expr, Xs, alpha, T, Y1, Y2, p):
    X1, X2, X3, X4 = Xs
    e = sp.expand(f4_expr.subs({X1: Y1, X2: Y2, X3: alpha, X4: T}))
    # convert to dict (i,j) -> coeff mod p in Y1,Y2
    poly = sp.Poly(e, Y1, Y2, modulus=p)
    out = {}
    for (i, j), c in poly.terms():
        cc = int(c) % p
        if cc:
            out[(i, j)] = cc
    return out


def build_R2(S, p, a, b, z):
    """Return R2 coeff list (low->high) and roots."""
    poly = [1]  # constant 1
    deg_expected = 0
    for i, s in enumerate(S):
        for t in S[i:]:
            c = f3_coeffs(s, t, p, a, b)  # in Y
            if s == t:
                # c2=0, linear factor c0 + c1 Y
                fac = [c[0], c[1]]
                deg_expected += 1 if (c[1] % p) else 0
            else:
                fac = [c[0], c[1], c[2]]
                # make monic
                inv = pow(fac[-1], -1, p)
                fac = [(x * inv) % p for x in fac]
                deg_expected += 2
            poly = upoly_mul(poly, fac, p)
    return poly, deg_expected


def main():
    fx = FIXTURE
    p, a, b, n = fx["p"], fx["a"], fx["b"], fx["n"]
    G, Q = fx["G"], fx["Q"]
    rng = random.Random(20261215)

    print("Split pair-sum algebra / norm zero-divisor test for m=6 (toy)")
    print(f"Curve {fx['name']}: p={p}, a={a}, b={b}, n={n}, G={G}, Q={Q}")
    print("R2(Y) degree N=B^2; A=F_p[Y]/(R2) split;")
    print("H_T(Y1,Y2)=prod_{alpha in Roots(R2)} f4(Y1,Y2,alpha,T)")
    print()

    Y1, Y2, z = sp.symbols("Y1 Y2 z")
    f4_expr, Xs = build_f4_symbolic(a, b)
    print("Built symbolic S4(X1,X2,X3,X4)=Res_U(S3(X1,X2,U),S3(U,X3,X4)).")
    # quick degree sanity
    pf4 = sp.Poly(f4_expr, *Xs)
    print("  S4 total degree:", pf4.total_degree(),
          " per-variable degrees:", [sp.Poly(f4_expr, v).degree() for v in Xs])
    print()

    # ------------------------------------------------------------------
    # 1. Scaling of R2 and H_T sizes/time over B
    # ------------------------------------------------------------------
    print("=== 1. Representation-size scaling (target T = x(Q)) ===")
    T = Q[0]  # x-coordinate of Q (generic target)
    # choose S randomly (random multiples of G with distinct x-coordinates)
    S_pool = pick_S(n, G, p, a, 5, rng)
    print("  S_pool (5 random distinct x-orbit representatives):", S_pool)
    scale_rows = []
    for B in [2, 3, 4, 5]:
        S = S_pool[:B]
        t0 = time.perf_counter()
        R2, dexp = build_R2(S, p, a, b, z)
        tR2 = time.perf_counter() - t0
        roots = upoly_roots(R2, p)
        N = len(R2) - 1
        distinct_roots = sorted(set(roots))
        # direct 2-sum roots check (with multiplicity collisions allowed)
        Rreach = reachable_x_sets(S, 2, p, a, b)[2]
        roots_match = set(roots) == Rreach
        squarefree = len(roots) == len(distinct_roots)
        # build H_T
        t0 = time.perf_counter()
        H = {(0, 0): 1}
        for alpha in roots:
            fac = f4_bivar_at(f4_expr, Xs, alpha, T, Y1, Y2, p)
            H = bivar_mul(H, fac, p)
            if not H:
                break
        tH = time.perf_counter() - t0
        nterms = len(H)
        maxdeg = max((i for i, j in H), default=0)
        maxdeg2 = max((j for i, j in H), default=0)
        # zero-divisor naive test: evaluate on all N^2 pairs
        t0 = time.perf_counter()
        zero_pairs = sum(
            1 for y1 in roots for y2 in roots if bivar_eval(H, y1, y2, p) == 0
        )
        t_test = time.perf_counter() - t0
        scale_rows.append((B, N, nterms, maxdeg, maxdeg2, tR2, tH, t_test, roots_match,
                           squarefree, len(distinct_roots)))
        print(f"  B={B} N={N:2d} R2roots_total={len(roots):2d} distinct={len(distinct_roots):2d} "
              f"roots_match={roots_match} squarefree={squarefree} "
              f"R2_terms={sum(1 for c in R2 if c):2d} R2_t={tR2:.3f}s | "
              f"H_terms={nterms:4d} (N^2={N*N:3d}, (4N+1)^2={(4*N+1)**2:4d}) "
              f"bideg=({maxdeg},{maxdeg2}) H_t={tH:.3f}s test_t={t_test:.3f}s "
              f"zero_pairs={zero_pairs}")
    print()

    # fit slopes of H_terms and H_t vs B
    def fit(xs, ys):
        lx = [math.log(x) for x in xs]
        ly = [math.log(y) for y in ys]
        mx = sum(lx) / len(lx)
        my = sum(ly) / len(ly)
        return sum((x - mx) * (y - my) for x, y in zip(lx, ly)) / sum((x - mx) ** 2 for x in lx)

    Bs = [r[0] for r in scale_rows]
    terms = [r[2] for r in scale_rows]
    times = [r[6] for r in scale_rows]
    test_times = [r[7] for r in scale_rows]
    print(f"  log-log slope of H_terms vs B:   {fit(Bs, terms):.3f} (expected ~4)")
    print(f"  log-log slope of test_time vs B: {fit(Bs, test_times):.3f} "
          f"(noisy at tiny sizes; evaluations counted = N^2 = B^4)")
    print(f"  log-log slope of H_time vs B:    {fit(Bs, times):.3f} "
          f"(wall time; dominated at small B by symbolic substitution cost)")
    print("  Note: R2 is not always squarefree because pair sums collide mod p;")
    print("  the product H_T is over roots with multiplicity, and the equivalence")
    print("  test still holds (it only needs the distinct roots).")
    print()

    # ------------------------------------------------------------------
    # 2. Equivalence test on T101, B=3: zero-divisor <=> 6-sum reachable
    # ------------------------------------------------------------------
    print("=== 2. Equivalence: H_T zero coordinate <=> T reachable by 6-sum ===")
    B = 3
    S = S_pool[:B]
    R2, _ = build_R2(S, p, a, b, z)
    roots = upoly_roots(R2, p)
    R = reachable_x_sets(S, 6, p, a, b)
    R6 = R[6]
    print(f"  B={B} S={S} |R2roots|={len(roots)} |R6|={len(R6)} out of n={n}")
    # pick 4 reachable targets from R6 and 4 non-reachable targets from F_p
    reach_targets = sorted(rng.sample(sorted(R6), min(4, len(R6))))
    nonreach_pool = [t for t in range(p) if t not in R6]
    rand_targets = rng.sample(nonreach_pool, 4)
    all_ok = True
    for label, Tlist, truth in [("reachable", reach_targets, True),
                                ("non-reachable", rand_targets, False)]:
        for Tt in Tlist:
            H = {(0, 0): 1}
            for alpha in roots:
                H = bivar_mul(H, f4_bivar_at(f4_expr, Xs, alpha, Tt, Y1, Y2, p), p)
            zp = [(y1, y2) for y1 in roots for y2 in roots
                  if bivar_eval(H, y1, y2, p) == 0]
            pred = len(zp) > 0
            ok = pred == truth
            all_ok = all_ok and ok
            print(f"  {label:14s} T={Tt:3d}: zero_pairs={len(zp):2d} pred={pred} truth={truth} ok={ok}")
    print(f"  all equivalence checks passed: {all_ok}")
    print()

    print("=== Interpretation ===")
    print("- R2 has degree N=B^2 and O(B^2) terms; building it fits the B^2=np^{1/3}")
    print("  budget at B=n^{1/6} (for m=6).")
    print("- H_T has Theta(N^2)=Theta(B^4) coefficients and the naive zero-divisor")
    print("  test evaluates N^2 pairs; per-target exponent is 4 in B (or 2 in N),")
    print("  far above the required O(B^{1+o(1)}) per-target test for total n^{1/3}.")
    print("- Equivalence is exact: zero coordinate <=> signed 6-sum reachability.")
    print("- Needed breakthrough: structured unit/zero-divisor test in A (x) A")
    print("  (a 3SUM-Indexing-like problem on N=B^2 pair sums) in time ~N^{1/2+o(1)}")
    print("  = B^{1+o(1)} without listing N^2 coordinates; no such method known.")


if __name__ == "__main__":
    main()
