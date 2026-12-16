#!/usr/bin/env python3
"""
Structured alternatives for the split pair-sum norm zero-divisor bottleneck.

Setup (same as split_algebra_norm_m6_toy.py):
  S = factor-base x-coordinates, |S| = B.
  R2(Y) = prod_{s<=t in S} S3(s,t,Y) (monic), degree N = B^2,
  C = roots of R2 (x-coordinates of signed pair sums of S).
  S4(X1,X2,X3,X4) = Res_U(S3(X1,X2,U), S3(X3,X4,U)).
  H_T(Y1,Y2) = prod_{c in C} S4(Y1,Y2,c,T), bidegree (4N,4N).
  T is 6-decomposable <=> H_T(a,b)=0 for some a,b in C.

This script tests three genuinely algebraic alternatives to building/evaluating
the dense bivariate H_T, and records exact operation-count proxies:

  (A) WEDGE / TERNARY COMPRESSION.
      With v(X,Y) = (A,B,C) the coefficients of S3(X,Y,U) as a quadratic in U,
      S4(a,b,c,T) = Q( v(a,b) wedge v(c,T) ),
      Q(W20,W21,W10) = W20^2 - W21*W10.
      Hence H_T(a,b) = P_T(v(a,b)) where P_T is a homogeneous ternary form of
      degree 2N in three variables.  Its monomial count is C(2N+2,2) ~ 2N^2,
      about 8x smaller than the bivariate (4N+1)^2 ~ 16N^2 coefficient grid.
      Exponent is unchanged (Theta(N^2) coefficients; grid test Theta(N^2)).

  (B) SCALAR NESTED NORM / PRODUCT TREE (no bivariate materialization).
      For each a in C, build P_a(b) = prod_{c in C} S4(a,b,c,T) in F_p[b]
      (degree <=4N) by a product tree of N quartics, then test
      f(a) = prod_{b in C} P_a(b) = Res_b(R2(b), P_a(b)).
      f(a)=0 iff there is a witness with first coordinate a.  Building all
      f(a) costs O(N^2 log^2 N) field ops with fast poly mult/remainder trees
      (O(N^3) schoolbook at toy sizes) and O(N) memory instead of O(N^2).
      Exponent remains B^4; no per-query exponent gain.

  (C) BLOCK FACTORIZATION / 2-SUM REDUCTION.
      R2(Y)=prod_{blocks (s_i,s_j)} S3(s_i,s_j,Y).  For a root c of a block,
      S4(a,b,c,T)=0 <=> S3(U,a,b)=0 for some root U of S3(c,T,.), so the test
      becomes at most 2N 2SUM membership queries U in C (+) C on C.  With a
      hash table of C each query costs Theta(N); total Theta(N^2), no gain.
      (Early exit for reachable targets is only a constant expected-factor
      saving; non-reachable targets require all queries.)

Also prints a conditional-lower-bound summary (6SUM / 3SUM-Indexing): the
generic 3+3 meet-in-the-middle on S already gives B^3 = N^{3/2} time per target
(below N^2) without R2, and under the 6SUM conjecture no algorithm with
O(N)=O(B^2) preprocessing can have per-target o(B^3) time; hence no total
o(n^{2/3}) with this preprocessing budget.

Self-contained: stdlib only.  Runtime bounded < ~10 s on the stated fixtures.
"""

from __future__ import annotations

import math
import random
import time

FIXTURES = [
    # name, p, a, b, n, G, Q
    ("T101", 101, 59, 6, 107, (78, 4), (28, 28)),
    ("T211", 211, 166, 158, 227, (155, 121), (79, 79)),
    ("T1009", 1009, 1, 14, 1013, (0, 425), (779, 357)),
]

# Same 5-element T101 pool used in split_algebra_norm_m6_toy.py
T101_S_POOL = [85, 73, 81, 94, 40]


# ---------------------------------------------------------------------------
# elliptic curve arithmetic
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


def ec_mul(k, P, p, a):
    R = None
    A = P
    while k:
        if k & 1:
            R = ec_add(R, A, p, a)
        A = ec_add(A, A, p, a)
        k >>= 1
    return R


def pick_S(B, n, G, p, a, seed=20261215):
    rng = random.Random(seed)
    xs = []
    while len(xs) < B:
        s = rng.randrange(1, n)
        P = ec_mul(s, G, p, a)
        if P is not None and P[0] not in xs:
            xs.append(P[0])
    return xs


def curve_xorbits(p, a, b, sm):
    """All x-coordinates of affine points on E(F_p) (y^2=x^3+ax+b)."""
    return {x for x in range(p) if (x * x * x + a * x + b) % p in sm}


# ---------------------------------------------------------------------------
# degree-2 Semaev S3 and finite-field roots
# ---------------------------------------------------------------------------


def f3_coeffs(A, Bv, p, a, b):
    """Coefficients (c0,c1,c2) of S3(A,Bv,C) as a quadratic in C."""
    c2 = ((A - Bv) ** 2) % p
    c1 = (-2 * ((A + Bv) * (A * Bv + a) + 2 * b)) % p
    # NOTE: (A*Bv - a)^2 - 4*b*(A+Bv), with a the curve coefficient
    c0 = ((A * Bv - a) ** 2 - 4 * b * (A + Bv)) % p
    return c0, c1, c2


def make_sqrt_map(p):
    sm = {}
    for y in range(p):
        sm[(y * y) % p] = y
    return sm


def quad_roots(c0, c1, c2, p, sm):
    """Roots in F_p of c0+c1*x+c2*x^2 (returned without multiplicity)."""
    c0 %= p
    c1 %= p
    c2 %= p
    if c2 == 0:
        if c1 == 0:
            return []
        return [(-c0 * pow(c1, -1, p)) % p]
    disc = (c1 * c1 - 4 * c2 * c0) % p
    if disc not in sm:
        return []
    if disc == 0:
        return [(-c1 * pow(2 * c2, -1, p)) % p]
    r = sm[disc]
    inv = pow(2 * c2, -1, p)
    return sorted({((-c1 + r) * inv) % p, ((-c1 - r) * inv) % p})


# ---------------------------------------------------------------------------
# univariate polynomials (coeffs low -> high)
# ---------------------------------------------------------------------------


def poly_trim(A, p):
    A = [x % p for x in A]
    while len(A) > 1 and A[-1] == 0:
        A.pop()
    return A


def poly_mul(A, B, p):
    if not A or not B:
        return [0]
    C = [0] * (len(A) + len(B) - 1)
    for i, ai in enumerate(A):
        if ai:
            for j, bj in enumerate(B):
                if bj:
                    C[i + j] = (C[i + j] + ai * bj) % p
    return poly_trim(C, p)


def poly_eval(A, x, p):
    r = 0
    for c in reversed(A):
        r = (r * x + c) % p
    return r


def poly_product(polys, p):
    cur = [poly_trim(P, p) for P in polys]
    if not cur:
        return [1]
    while len(cur) > 1:
        nxt = []
        for i in range(0, len(cur) - 1, 2):
            nxt.append(poly_mul(cur[i], cur[i + 1], p))
        if len(cur) % 2:
            nxt.append(cur[-1])
        cur = nxt
    return cur[0]


# ---------------------------------------------------------------------------
# R2 blocks and roots
# ---------------------------------------------------------------------------


def build_blocks_and_R2(S, p, a, b, sm):
    """Return R2 coeffs, roots-with-multiplicity (len B^2), root blocks."""
    R2 = [1]
    roots = []
    blocks = []
    for i, s in enumerate(S):
        for t in S[i:]:
            c0, c1, c2 = f3_coeffs(s, t, p, a, b)
            rts = quad_roots(c0, c1, c2, p, sm)
            if s == t:
                # c2 == 0: linear factor c0 + c1*Y (one root)
                if c1 % p == 0:
                    raise RuntimeError("degenerate S3(s,s,.)")
                fac = [(c0 * pow(c1, -1, p)) % p, 1]
                if len(rts) == 0:
                    raise RuntimeError("missing root for S3(s,s,.)")
                blk = [rts[0]]
            else:
                if c2 % p == 0:
                    raise RuntimeError("degenerate quadratic S3(s,t,.)")
                inv = pow(c2, -1, p)
                fac = [(c0 * inv) % p, (c1 * inv) % p, 1]
                if len(rts) == 1:  # double root: keep multiplicity for R2
                    rts = [rts[0], rts[0]]
                if len(rts) != 2:
                    raise RuntimeError("S3(s,t,.) did not split")
                blk = rts
            R2 = poly_mul(R2, fac, p)
            roots.extend(rts)
            blocks.append(blk)
    N = len(S) ** 2
    if len(R2) - 1 != N or len(roots) != N:
        raise RuntimeError(f"R2 degree/root mismatch: {len(R2)-1}, {len(roots)}, {N}")
    for r in roots:
        if poly_eval(R2, r, p) != 0:
            raise RuntimeError("root check failed")
    return R2, roots, blocks


# ---------------------------------------------------------------------------
# wedge quadratic form / ternary compression
# ---------------------------------------------------------------------------


def v_coeffs(X, Y, p, a, b):
    """v(X,Y)=(A,B,C), coefficients of S3(X,Y,U) in descending powers of U."""
    c0, c1, c2 = f3_coeffs(X, Y, p, a, b)
    return c2, c1, c0


def qform(u, p):
    """Sparse homogeneous quadratic q(W,u)=Q(W wedge u) in W=(A,B,C)."""
    A2, B2, C2 = u
    q = {
        (2, 0, 0): (C2 * C2) % p,
        (1, 1, 0): (-B2 * C2) % p,
        (1, 0, 1): (B2 * B2 - 2 * A2 * C2) % p,
        (0, 2, 0): (A2 * C2) % p,
        (0, 1, 1): (-A2 * B2) % p,
        (0, 0, 2): (A2 * A2) % p,
    }
    return {k: val for k, val in q.items() if val % p}


def qeval(qd, W, p):
    A, Bv, C = W
    return (
        qd.get((2, 0, 0), 0) * A * A
        + qd.get((1, 1, 0), 0) * A * Bv
        + qd.get((1, 0, 1), 0) * A * C
        + qd.get((0, 2, 0), 0) * Bv * Bv
        + qd.get((0, 1, 1), 0) * Bv * C
        + qd.get((0, 0, 2), 0) * C * C
    ) % p


def direct_s4(a, b, c, T, p, curve_a, curve_b):
    """Res_U(S3(a,b,U), S3(c,T,U)) via the quadratic resultant formula."""
    a0, a1, a2 = f3_coeffs(a, b, p, curve_a, curve_b)
    b0, b1, b2 = f3_coeffs(c, T, p, curve_a, curve_b)
    w20 = (a2 * b0 - a0 * b2) % p
    w21 = (a2 * b1 - a1 * b2) % p
    w10 = (a1 * b0 - a0 * b1) % p
    return (w20 * w20 - w21 * w10) % p


def q_from_s4(a, b, c, T, p, curve_a, curve_b):
    return qeval(qform(v_coeffs(c, T, p, curve_a, curve_b), p),
                 v_coeffs(a, b, p, curve_a, curve_b), p)


def ternary_mul(P, Q, p):
    R = {}
    for (i, j, k), v in P.items():
        if not v:
            continue
        for (x, y, z), w in Q.items():
            if not w:
                continue
            key = (i + x, j + y, k + z)
            R[key] = (R.get(key, 0) + v * w) % p
    return {k: v for k, v in R.items() if v}


def ternary_product(vecs, p):
    polys = [qform(u, p) for u in vecs]
    while len(polys) > 1:
        nxt = []
        for i in range(0, len(polys) - 1, 2):
            nxt.append(ternary_mul(polys[i], polys[i + 1], p))
        if len(polys) % 2:
            nxt.append(polys[-1])
        polys = nxt
    return polys[0]


def build_P_ternary(roots, T, p, curve_a, curve_b):
    vecs = [v_coeffs(c, T, p, curve_a, curve_b) for c in roots]
    return ternary_product(vecs, p)


def eval_ternary(P, W, p, D=None):
    if D is None:
        D = max(sum(k) for k in P)
    m0 = max((i for i, j, k in P), default=0)
    m1 = max((j for i, j, k in P), default=0)
    m2 = max((k for i, j, k in P), default=0)
    p0 = [1] * (m0 + 1)
    p1 = [1] * (m1 + 1)
    p2 = [1] * (m2 + 1)
    for i in range(1, m0 + 1):
        p0[i] = (p0[i - 1] * W[0]) % p
    for i in range(1, m1 + 1):
        p1[i] = (p1[i - 1] * W[1]) % p
    for i in range(1, m2 + 1):
        p2[i] = (p2[i - 1] * W[2]) % p
    s = 0
    for (i, j, k), coeff in P.items():
        s += coeff * p0[i] * p1[j] * p2[k]
    return s % p


def ternary_grid_test(P, roots_distinct, p, curve_a, curve_b):
    zp = 0
    pairs = 0
    for a in roots_distinct:
        for bb in roots_distinct:
            pairs += 1
            W = v_coeffs(a, bb, p, curve_a, curve_b)
            if eval_ternary(P, W, p) == 0:
                zp += 1
    return zp > 0, zp, pairs


# ---------------------------------------------------------------------------
# scalar nested norm test
# ---------------------------------------------------------------------------


def lagrange_matrix_5(p):
    """L[i][j] such that for deg<=4 poly y, coeff_i = sum_j L[i][j]*y(j)."""
    L = [[0] * 5 for _ in range(5)]
    for j in range(5):
        poly = [1]
        denom = 1
        for k in range(5):
            if k == j:
                continue
            poly = poly_mul(poly, [(-k) % p, 1], p)
            denom = (denom * (j - k)) % p
        invd = pow(denom, -1, p)
        for i in range(len(poly)):
            L[i][j] = (poly[i] * invd) % p
    return L


def quartic_coeffs(a, c, T, p, curve_a, curve_b, L):
    """Coefficients in b of S4(a,b,c,T), degree <=4, via interpolation."""
    qd = qform(v_coeffs(c, T, p, curve_a, curve_b), p)
    ys = [qeval(qd, v_coeffs(a, b0, p, curve_a, curve_b), p) for b0 in range(5)]
    coeff = [0] * 5
    for i in range(5):
        s = 0
        for j in range(5):
            s += L[i][j] * ys[j]
        coeff[i] = s % p
    return poly_trim(coeff, p)


def scalar_norm_test(T, roots, roots_distinct, p, curve_a, curve_b, L):
    """
    For each a in roots_distinct:
      P_a(b) = prod_{c in roots} S4(a,b,c,T)   (degree <= 4N)
      f(a)   = prod_{b in roots_distinct} P_a(b)
    f(a)=0 iff a is a zero coordinate of the reduced test.
    """
    zero_a = 0
    quartic_count = 0
    poly_mult_count = 0
    eval_points = 0
    max_deg = 0
    for a in roots_distinct:
        quartics = []
        for c in roots:
            quartics.append(quartic_coeffs(a, c, T, p, curve_a, curve_b, L))
            quartic_count += 1
        P_a = poly_product(quartics, p)
        poly_mult_count += len(quartics) - 1
        max_deg = max(max_deg, len(P_a) - 1)
        # product of evaluations at b in roots_distinct
        prod = 1
        hit = False
        for bb in roots_distinct:
            eval_points += 1
            val = poly_eval(P_a, bb, p)
            if val == 0:
                hit = True
                break
            prod = (prod * val) % p
        if hit or prod == 0:
            zero_a += 1
    return zero_a > 0, zero_a, quartic_count, poly_mult_count, eval_points, max_deg


# ---------------------------------------------------------------------------
# block factorization / 2-SUM reduction test
# ---------------------------------------------------------------------------


def block_2sum_test(T, blocks, roots_distinct, p, curve_a, curve_b, sm):
    """
    Test T reachable via blocks:
      for each c root of each S3 block, roots U of S3(c,T,.),
      2SUM query: exists b,c' in C with S3(U,b,c')=0.
    """
    Cset = set(roots_distinct)
    U_queries = 0
    pair_checks = 0
    hit = False
    for blk in blocks:
        for c in blk:
            c0, c1, c2 = f3_coeffs(c, T, p, curve_a, curve_b)
            for U in quad_roots(c0, c1, c2, p, sm):
                U_queries += 1
                found = False
                for bv in roots_distinct:
                    pair_checks += 1
                    d0, d1, d2 = f3_coeffs(U, bv, p, curve_a, curve_b)
                    for cc in quad_roots(d0, d1, d2, p, sm):
                        if cc in Cset:
                            found = True
                            break
                    if found:
                        break
                if found:
                    hit = True
                    break
            if hit:
                break
        if hit:
            break
    return hit, U_queries, pair_checks


# ---------------------------------------------------------------------------
# brute 6-sum reachability
# ---------------------------------------------------------------------------


def reachable_sets(S, max_m, p, a, b, sm):
    R = [set() for _ in range(max_m + 1)]
    R[1] = set(S)
    for k in range(1, max_m):
        nxt = set()
        for A in R[k]:
            for Bv in S:
                c0, c1, c2 = f3_coeffs(A, Bv, p, a, b)
                for r in quad_roots(c0, c1, c2, p, sm):
                    nxt.add(r)
        R[k + 1] = nxt
    return R


# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------


def fit_slope(xs, ys):
    lx = [math.log(x) for x in xs]
    ly = [math.log(y) for y in ys]
    mx = sum(lx) / len(lx)
    my = sum(ly) / len(ly)
    num = sum((x - mx) * (y - my) for x, y in zip(lx, ly))
    den = sum((x - mx) ** 2 for x in lx)
    return num / den


def main():
    print("Structured alternatives for the split pair-sum norm zero-divisor bottleneck")
    print("(No generic matrix-rank / naive-grid / query-scaling benchmark here.)")
    print()

    # ------------------------------------------------------------------
    # 0. Sanity: wedge identity S4(a,b,c,T) = Q(v(a,b) wedge v(c,T))
    # ------------------------------------------------------------------
    name, p, a, b, n, G, Q = FIXTURES[0]
    rng = random.Random(12345)
    ok_wedge = True
    examples = []
    for _ in range(8):
        a0, b0, c0, T0 = [rng.randrange(p) for _ in range(4)]
        r1 = direct_s4(a0, b0, c0, T0, p, a, b)
        r2 = q_from_s4(a0, b0, c0, T0, p, a, b)
        ok_wedge = ok_wedge and (r1 == r2)
        if len(examples) < 3:
            examples.append((a0, b0, c0, T0, r1, r2))
    print("=== 0. Wedge identity sanity (T101) ===")
    print("  S4(a,b,c,T) == Q(v(a,b) wedge v(c,T)) on 8/8 random points:",
          ok_wedge, "(examples:", examples, ")")
    print("  v(X,Y)=(A,B,C)=(c2,c1,c0) of S3(X,Y,U);")
    print("  Q(W20,W21,W10)=W20^2-W21*W10.  Identity is exact over F_p.")
    print()

    # ------------------------------------------------------------------
    # 1. Representation/build scaling on T101 B=2..5 (same pool as split toy)
    # ------------------------------------------------------------------
    print("=== 1. Ternary wedge compression scaling (T101, S_pool="
          + str(T101_S_POOL) + ", T=x(Q)=28) ===")
    print("  B |  N | dist | P_terms | max C(2N+2,2) | H_bivar_theo (4N+1)^2 |"
          " P/H | P_build_s | scalar_s | scalar_zero_a | scalar_quartics")
    sm = make_sqrt_map(p)
    L = lagrange_matrix_5(p)
    rows = []
    T = Q[0]
    for B in [2, 3, 4, 5]:
        S = T101_S_POOL[:B]
        t0 = time.perf_counter()
        R2, roots, blocks = build_blocks_and_R2(S, p, a, b, sm)
        roots_distinct = sorted(set(roots))
        t0 = time.perf_counter()
        Ptern = build_P_ternary(roots, T, p, a, b)
        t_tern = time.perf_counter() - t0
        N = len(R2) - 1
        nterms = len(Ptern)
        maxt = (2 * N + 2) * (2 * N + 1) // 2
        htheo = (4 * N + 1) ** 2
        t0 = time.perf_counter()
        pred_s, zero_a, qc, pmc, ep, md = scalar_norm_test(
            T, roots, roots_distinct, p, a, b, L)
        t_scalar = time.perf_counter() - t0
        rows.append((B, N, nterms))
        print(f"  {B} | {N:2d} | {len(roots_distinct):4d} | {nterms:7d} |"
              f" {maxt:12d} | {htheo:21d} | {nterms/htheo:5.3f} |"
              f" {t_tern:9.4f} | {t_scalar:8.4f} | {zero_a:13d} | {qc:15d}")
    Bs = [r[0] for r in rows]
    terms = [r[2] for r in rows]
    print(f"  log-log slope of P_terms vs B: {fit_slope(Bs, terms):.3f} "
          "(degree 2N in 3 vars => slope 4 in B, coefficient ~2 vs ~16)")
    print("  Note: P_T has ~2N^2 coefficients (~8x smaller than H_T's ~16N^2),")
    print("        but both are Theta(N^2)=Theta(B^4); grid test is Theta(N^2) points.")
    print("        Scalar test is exact here; it uses O(N) space and schoolbook")
    print("        poly arithmetic (toy work ~N^3); fast model is O(N^2 log^2 N).")
    print()

    # ------------------------------------------------------------------
    # 2. Exact equivalence on T101 / T211 / T1009 at B=3
    # ------------------------------------------------------------------
    print("=== 2. Exact equivalence on T101 / T211 / T1009, B=3 ===")
    print("  (ternary grid test, scalar nested norm, block 2SUM reduction vs brute R6)")
    print("  fixture |  S | |R6| / |xorbits| | target type | T | truth |"
          " tern(zp/pairs) | scalar(zero_a) | block(Uq,pairs) | ok")
    all_ok = True
    total_targets = 0
    total_reach = 0
    total_zp_reach = []
    for (name, p, a, b, n, G, Q) in FIXTURES:
        sm = make_sqrt_map(p)
        L = lagrange_matrix_5(p)
        S = pick_S(3, n, G, p, a, seed=20261215)
        R2, roots, blocks = build_blocks_and_R2(S, p, a, b, sm)
        roots_distinct = sorted(set(roots))
        N = len(R2) - 1
        R = reachable_sets(S, 6, p, a, b, sm)
        R6 = R[6]
        xorb = curve_xorbits(p, a, b, sm)
        reach_pool = sorted(R6 & xorb)
        non_pool = sorted(xorb - R6)
        rngf = random.Random(20261215 + p)
        reach_targets = rngf.sample(reach_pool, min(4, len(reach_pool)))
        non_targets = rngf.sample(non_pool, min(4, len(non_pool)))
        cases = [("reach", t, True) for t in reach_targets] + [
            ("non", t, False) for t in non_targets
        ]
        print(f"  {name} | {S} | {len(R6)} / {len(xorb)}")
        for label, Tt, truth in cases:
            total_targets += 1
            Ptern = build_P_ternary(roots, Tt, p, a, b)
            pred_t, zp, pairs = ternary_grid_test(Ptern, roots_distinct, p, a, b)
            pred_s, zero_a, qc, pmc, ep, md = scalar_norm_test(
                Tt, roots, roots_distinct, p, a, b, L)
            pred_b, Uq, pchk = block_2sum_test(
                Tt, blocks, roots_distinct, p, a, b, sm)
            ok = (pred_t == truth) and (pred_s == truth) and (pred_b == truth)
            all_ok = all_ok and ok
            if truth:
                total_reach += 1
                total_zp_reach.append(zp)
            print(f"  {name:6s} | | | | {label:5s} | {Tt:4d} | {str(truth):5s} |"
                  f" {str(pred_t):5s} {zp:2d}/{pairs:2d} |"
                  f" {str(pred_s):5s} {zero_a:2d} |"
                  f" {str(pred_b):5s} {Uq:2d},{pchk:3d} | {ok}")
    print(f"  ALL equivalence checks passed: {all_ok} "
          f"({total_targets} targets; {total_reach} reachable)")
    if total_zp_reach:
        print(f"  reachable-target ternary zero pairs: min={min(total_zp_reach)}, "
              f"max={max(total_zp_reach)} (toy finite-size dense regime)")
    print()

    # ------------------------------------------------------------------
    # 3. Summary / verdicts
    # ------------------------------------------------------------------
    print("=== 3. Verdicts ===")
    print("- Wedge identity exact; ternary compression gives ~8x smaller")
    print("  representation (~2N^2 vs ~16N^2 coefficients) but same Theta(N^2)=B^4")
    print("  exponent, same Theta(N^2) grid points; no algorithmic exponent gain.")
    print("- Scalar nested norm (product tree + resultant) is exact, uses O(N)")
    print("  space instead of O(N^2), but all N first coordinates cost")
    print("  O(N^2 log^2 N) with fast poly arithmetic (toy schoolbook O(N^3));")
    print("  same B^4 exponent, no sub-N^2 per-query algorithm.")
    print("- Block factorization is exact and reduces the test to <=2N 2SUM")
    print("  membership queries on C; each query Theta(N) with a hash table =>")
    print("  Theta(N^2)=B^4 total; early exit does not change worst-case exponent.")
    print("- Generic non-algebraic 3+3 MITM on S already gives B^3=N^{3/2} time")
    print("  per target (below N^2) with O(B^3) table (or on-the-fly), total B^4=n^{2/3};")
    print("  under the 6SUM conjecture no algorithm with O(N)=B^2 preprocessing can")
    print("  have per-target o(B^3), hence no total o(n^{2/3}) at this preproc budget")
    print("  and certainly not the target n^{1/3}=B^2.  Exact 3SUM-Indexing")
    print("  tradeoffs (space N, query Omega(N) conjectured) are consistent.")
    print("- Verdict: all structured algebraic candidates fail to beat N^2 per")
    print("  target; the precise breakthrough needed is a sub-B^3 single-query")
    print("  6SUM algorithm (or an O(B^3) per-target / sub-B^4 total tradeoff),")
    print("  which would refute the 6SUM conjecture and is not provided here.")


if __name__ == "__main__":
    main()
