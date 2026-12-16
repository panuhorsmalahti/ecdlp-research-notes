#!/usr/bin/env python3
"""
Wedge/ternary multipoint & root-intersection scaling toy (m=6 split pair-sum algebra).

This is NOT a line-by-line incidence / factorization benchmark (that is done
separately in wedge_line_incidence_toy.py).  It implements and measures two
concrete exact query routes suggested by the wedge compression

    S4(a,b,c,T) = Q(v(a,b) wedge v(c,T)),
    P_T(W) = prod_{c in C} Q(W wedge v(c,T))   (homog. ternary, degree 2N),

using fast polynomial multiplication via Kronecker substitution (Python big
ints) as a stand-in for FFT/Toom polynomial arithmetic M(n):

  (1) TENSOR-GRID ROUTE.
      - Build the compressed homogeneous ternary form P_T (dehomogenised to
        a bivariate polynomial of total degree 2M) by a fast product tree and
        report its exact support size (~2M^2 vs ~16M^2 for dense H_T).
      - Build H_T(a,b) = prod_{c in C} S4(a,b,c,T) directly by a fast
        bivariate product tree (bidegree 4M,4M).
      - Reduce H_T modulo R2(a), R2(b) in each variable (fast univariate
        remainder), obtaining an M x M coefficient matrix in A (x) A.
      - Evaluate on the grid C x C by 2M fast univariate multipoint
        evaluations (tensor remainder trees): O(M^2 log^2 M) field ops.
      - Also measure the naive dense P_T term-by-term evaluation cost
        O(M^4) (small M only) to contrast the exponents.

  (2) ROOT-INTERSECTION GCD ROUTE (new exact algebraic candidate).
      Let R_T(U) = prod_{c in C} S3(c,T,U), degree <= 2M, whose roots are
      C (+) T (the 2M signed sums of c in C with T).  Let
      R_C(U) = prod_{(a,b) in C x C} S3(a,b,U), degree <= 2 M^2, whose roots
      are C (+) C.  Then
          T is 6-decomposable <=> gcd(R_T, R_C mod R_T) != 1.
      R_C mod R_T is computed in O(M) memory by streaming over a in C:
      for each a, build P_a(U)=prod_{b in C} S3(a,b,U) (product tree of M
      quadratics), reduce mod R_T and multiply into an accumulator mod R_T.
      Total cost O(M^2 log^2 M) field ops, O(M) memory, no M x M grid.

Both routes are checked for exact agreement with brute-force signed 6-sum
reachability on T101/T211/T1009 at B=3 (reachable and non-reachable targets),
and against each other at larger toy sizes.

Self-contained; stdlib only.  Bounded runtime (< ~3 minutes on these fixtures).
"""

from __future__ import annotations

import math
import random
import sys
import time

FIXTURES = [
    # name, p, a, b, n, G, Q
    ("T101", 101, 59, 6, 107, (78, 4), (28, 28)),
    ("T211", 211, 166, 158, 227, (155, 121), (79, 79)),
    ("T1009", 1009, 1, 14, 1013, (0, 425), (779, 357)),
]
T101_S_POOL = [85, 73, 81, 94, 40]

STATS = {"mul_calls": 0, "mul_work": 0, "mod_calls": 0, "biv_mul_calls": 0}


def reset_stats():
    for k in STATS:
        STATS[k] = 0


# ---------------------------------------------------------------------------
# EC / Semaev helpers (same conventions as the earlier toys)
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


def f3_coeffs(A, Bv, p, a, b):
    """Coefficients (c0,c1,c2) of S3(A,Bv,C) as a quadratic in C."""
    c2 = ((A - Bv) ** 2) % p
    c1 = (-2 * ((A + Bv) * (A * Bv + a) + 2 * b)) % p
    c0 = ((A * Bv - a) ** 2 - 4 * b * (A + Bv)) % p
    return c0, c1, c2


def make_sqrt_map(p):
    sm = {}
    for y in range(p):
        sm[(y * y) % p] = y
    return sm


def quad_roots(c0, c1, c2, p, sm):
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


def build_roots(S, p, a, b, sm):
    roots = []
    for i, s in enumerate(S):
        for t in S[i:]:
            c0, c1, c2 = f3_coeffs(s, t, p, a, b)
            rts = quad_roots(c0, c1, c2, p, sm)
            if s == t:
                if not rts:
                    raise RuntimeError("missing root for S3(s,s,.)")
                roots.append(rts[0])
            else:
                if len(rts) == 1:
                    rts = [rts[0], rts[0]]
                if len(rts) != 2:
                    raise RuntimeError("S3(s,t,.) did not split")
                roots.extend(rts)
    return roots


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


def curve_xorbits(p, a, b, sm):
    return {x for x in range(p) if (x * x * x + a * x + b) % p in sm}


def direct_s4(a, b, c, T, p, ac, bc):
    a0, a1, a2 = f3_coeffs(a, b, p, ac, bc)
    b0, b1, b2 = f3_coeffs(c, T, p, ac, bc)
    w20 = (a2 * b0 - a0 * b2) % p
    w21 = (a2 * b1 - a1 * b2) % p
    w10 = (a1 * b0 - a0 * b1) % p
    return (w20 * w20 - w21 * w10) % p


def v_coeffs(X, Y, p, a, b):
    c0, c1, c2 = f3_coeffs(X, Y, p, a, b)
    return c2, c1, c0


# ---------------------------------------------------------------------------
# Fast polynomial multiplication over F_p via Kronecker substitution
# ---------------------------------------------------------------------------


def ptrim(A):
    while len(A) > 1 and A[-1] == 0:
        A.pop()
    return A


def poly_add(A, B, p):
    n = max(len(A), len(B))
    C = [0] * n
    for i in range(n):
        C[i] = ((A[i] if i < len(A) else 0) + (B[i] if i < len(B) else 0)) % p
    return ptrim(C)


def poly_sub(A, B, p):
    n = max(len(A), len(B))
    C = [0] * n
    for i in range(n):
        C[i] = ((A[i] if i < len(A) else 0) - (B[i] if i < len(B) else 0)) % p
    return ptrim(C)


def poly_pad(A, n):
    if len(A) < n:
        return A + [0] * (n - len(A))
    return A


def poly_mul(A, B, p):
    """Fast univariate convolution mod p (Kronecker big-int substitution)."""
    A = [x % p for x in A]
    B = [x % p for x in B]
    if (len(A) == 1 and A[0] == 0) or (len(B) == 1 and B[0] == 0):
        return [0]
    la, lb = len(A), len(B)
    STATS["mul_calls"] += 1
    STATS["mul_work"] += la * lb
    if la * lb <= 64:
        C = [0] * (la + lb - 1)
        for i, ai in enumerate(A):
            if ai:
                for j, bj in enumerate(B):
                    if bj:
                        C[i + j] = (C[i + j] + ai * bj) % p
        return ptrim(C)
    bound = min(la, lb) * (p - 1) * (p - 1)
    nb = max(1, (bound.bit_length() + 7) // 8)
    out_len = la + lb - 1
    ba = bytearray(la * nb)
    bb = bytearray(lb * nb)
    for i, x in enumerate(A):
        if x:
            ba[i * nb:(i + 1) * nb] = int(x).to_bytes(nb, "little")
    for i, x in enumerate(B):
        if x:
            bb[i * nb:(i + 1) * nb] = int(x).to_bytes(nb, "little")
    ia = int.from_bytes(ba, "little")
    ib = int.from_bytes(bb, "little")
    prod = ia * ib
    raw = prod.to_bytes(out_len * nb, "little")
    C = [0] * out_len
    for i in range(out_len):
        C[i] = int.from_bytes(raw[i * nb:(i + 1) * nb], "little") % p
    return ptrim(C)


def poly_inv_series(f, n, p):
    """Inverse of f mod x^n (f[0] != 0)."""
    g = [pow(f[0], -1, p)]
    m = 1
    while m < n:
        m2 = min(2 * m, n)
        fg = poly_pad(poly_mul(f[:m2], g, p), m2)[:m2]
        t = [0] * m2
        t[0] = (2 - fg[0]) % p
        for i in range(1, m2):
            t[i] = (-fg[i]) % p
        g = poly_pad(poly_mul(g, t, p), m2)[:m2]
        m = m2
    return g


def poly_mod_naive(A, B, p):
    if len(B) == 1:
        return [0]
    A = ptrim(list(A))
    inv = pow(B[-1], -1, p)
    while len(A) >= len(B) and not (len(A) == 1 and A[0] == 0):
        coef = A[-1] * inv % p
        shift = len(A) - len(B)
        if coef:
            for i, bi in enumerate(B):
                A[shift + i] = (A[shift + i] - coef * bi) % p
        ptrim(A)
        if len(A) == 1 and A[0] == 0:
            break
    return ptrim(A)


def poly_mod(A, B, p):
    """Fast remainder A mod B over F_p."""
    A = ptrim([x % p for x in A])
    B = ptrim([x % p for x in B])
    if len(B) == 1:
        return [0]
    if len(A) < len(B):
        return A
    STATS["mod_calls"] += 1
    if len(A) * len(B) <= 256:
        return poly_mod_naive(A, B, p)
    k = len(A) - len(B) + 1
    inv_revB = poly_inv_series(list(reversed(B)), k, p)
    q_rev = poly_pad(poly_mul(list(reversed(A))[:k], inv_revB, p), k)[:k]
    Q = ptrim(list(reversed(q_rev)))
    R = poly_sub(A, poly_mul(B, Q, p), p)
    # numerical check / safety: R should have degree < deg B
    if len(R) >= len(B):
        R = poly_mod_naive(R, B, p)
    return R


def poly_gcd(A, B, p):
    A = ptrim([x % p for x in A])
    B = ptrim([x % p for x in B])
    while not (len(B) == 1 and B[0] == 0):
        A, B = B, poly_mod(A, B, p)
    if A == [0]:
        return [0]
    inv = pow(A[-1], -1, p)
    return [(x * inv) % p for x in A]


def poly_product_tree(polys, p):
    cur = [ptrim([x % p for x in P]) for P in polys]
    if not cur:
        return [1]
    while len(cur) > 1:
        nxt = []
        for i in range(0, len(cur), 2):
            if i + 1 < len(cur):
                nxt.append(poly_mul(cur[i], cur[i + 1], p))
            else:
                nxt.append(cur[i])
        cur = nxt
    return cur[0]


def poly_zero_pad(A, n):
    return poly_pad(A, n)


# ---------------------------------------------------------------------------
# Bivariate dense polynomials over F_p via Kronecker substitution
# rows[i][j] = coeff of a^i b^j
# ---------------------------------------------------------------------------


def bivar_normalize(rows, p):
    rows = [[x % p for x in row] for row in rows if row]
    if not rows:
        return [[0]]
    ncols = max(len(r) for r in rows)
    for r in rows:
        if len(r) < ncols:
            r.extend([0] * (ncols - len(r)))
    # trim trailing zero columns
    while ncols > 1 and all(r[ncols - 1] == 0 for r in rows):
        ncols -= 1
    for r in rows:
        del r[ncols:]
    # trim trailing zero rows (keep at least one row)
    while len(rows) > 1 and all(x == 0 for x in rows[-1]):
        rows.pop()
    return rows


def bivar_mul(A, B, p):
    """Fast bivariate convolution mod p via 2D Kronecker substitution."""
    A = bivar_normalize(A, p)
    B = bivar_normalize(B, p)
    if (len(A) == 1 and len(A[0]) == 1 and A[0][0] == 0) or (
        len(B) == 1 and len(B[0]) == 1 and B[0][0] == 0
    ):
        return [[0]]
    ra, ca = len(A), len(A[0])
    rb, cb = len(B), len(B[0])
    STATS["biv_mul_calls"] += 1
    if ra * ca * rb * cb <= 256:
        C = [[0] * (ca + cb - 1) for _ in range(ra + rb - 1)]
        for i in range(ra):
            for j in range(ca):
                aij = A[i][j]
                if aij:
                    for x in range(rb):
                        for y in range(cb):
                            bij = B[x][y]
                            if bij:
                                C[i + x][j + y] = (
                                    C[i + x][j + y] + aij * bij
                                ) % p
        return bivar_normalize(C, p)
    S = ca + cb - 1
    rout = ra + rb - 1
    bound = min(ra * ca, rb * cb) * (p - 1) * (p - 1)
    nb = max(1, (bound.bit_length() + 7) // 8)
    ba = bytearray(rout * S * nb)
    bb = bytearray(rout * S * nb)
    for i in range(ra):
        base = i * S
        for j in range(ca):
            x = A[i][j]
            if x:
                pos = (base + j) * nb
                ba[pos:pos + nb] = int(x).to_bytes(nb, "little")
    for i in range(rb):
        base = i * S
        for j in range(cb):
            x = B[i][j]
            if x:
                pos = (base + j) * nb
                bb[pos:pos + nb] = int(x).to_bytes(nb, "little")
    ia = int.from_bytes(ba, "little")
    ib = int.from_bytes(bb, "little")
    prod = ia * ib
    raw = prod.to_bytes(rout * S * nb, "little")
    C = [[0] * S for _ in range(rout)]
    for i in range(rout):
        base = i * S * nb
        row = C[i]
        for j in range(S):
            pos = base + j * nb
            row[j] = int.from_bytes(raw[pos:pos + nb], "little") % p
    return bivar_normalize(C, p)


def bivar_product_tree(factors, p):
    cur = [bivar_normalize(F, p) for F in factors]
    if not cur:
        return [[1]]
    while len(cur) > 1:
        nxt = []
        for i in range(0, len(cur), 2):
            if i + 1 < len(cur):
                nxt.append(bivar_mul(cur[i], cur[i + 1], p))
            else:
                nxt.append(cur[i])
        cur = nxt
    return cur[0]


def bivar_term_count(rows):
    return sum(1 for row in rows for x in row if x % 1 != 0 or True)  # placeholder


def bivar_nonzero_terms(rows):
    return sum(1 for row in rows for x in row if x)


# ---------------------------------------------------------------------------
# v(a,b) and S4(a,b,c,T) as bivariate polynomials in (a,b)
# ---------------------------------------------------------------------------


def bivar_sparse_mul(P, Q, p):
    R = {}
    for (i, j), x in P.items():
        if not x:
            continue
        for (k, l), y in Q.items():
            if y:
                key = (i + k, j + l)
                R[key] = (R.get(key, 0) + x * y) % p
    return {k: v for k, v in R.items() if v}


def bivar_sparse_add_scaled(dst, src, c, p):
    c %= p
    if not c:
        return dst
    for k, v in src.items():
        nv = (dst.get(k, 0) + c * v) % p
        if nv:
            dst[k] = nv
        elif k in dst:
            del dst[k]
    return dst


def v_bivar_dicts(p, ac, bc):
    """Return dicts for A(a,b), B(a,b), C(a,b) = components of v(a,b)."""
    A = {}
    for key, val in {((2, 0)): 1, ((1, 1)): -2, ((0, 2)): 1}.items():
        if val % p:
            A[key] = val % p
    B = {}
    terms = {
        (2, 1): -2, (1, 2): -2,
        (1, 0): -2 * ac, (0, 1): -2 * ac, (0, 0): -4 * bc,
    }
    for key, val in terms.items():
        if val % p:
            B[key] = val % p
    C = {}
    terms = {
        (2, 2): 1, (1, 1): -2 * ac,
        (0, 0): ac * ac, (1, 0): -4 * bc, (0, 1): -4 * bc,
    }
    for key, val in terms.items():
        if val % p:
            C[key] = val % p
    return A, B, C


def dict_to_bivar_rows(d, p):
    if not d:
        return [[0]]
    ra = max(i for i, j in d) + 1
    cb = max(j for i, j in d) + 1
    rows = [[0] * cb for _ in range(ra)]
    for (i, j), x in d.items():
        rows[i][j] = x % p
    return bivar_normalize(rows, p)


def s4_bivar_factor(c, T, p, ac, bc):
    """Dense bivariate polynomial S4(a,b,c,T) in (a,b), degree <= (4,4)."""
    A, B, C = v_bivar_dicts(p, ac, bc)
    Au, Bu, Cu = v_coeffs(c, T, p, ac, bc)
    q_coeffs = {
        "AA": (Cu * Cu) % p,
        "AB": (-Bu * Cu) % p,
        "AC": (Bu * Bu - 2 * Au * Cu) % p,
        "BB": (Au * Cu) % p,
        "BC": (-Au * Bu) % p,
        "CC": (Au * Au) % p,
    }
    # products
    AA = bivar_sparse_mul(A, A, p)
    AB = bivar_sparse_mul(A, B, p)
    AC = bivar_sparse_mul(A, C, p)
    BB = bivar_sparse_mul(B, B, p)
    BC = bivar_sparse_mul(B, C, p)
    CC = bivar_sparse_mul(C, C, p)
    out = {}
    for key, poly in [("AA", AA), ("AB", AB), ("AC", AC),
                      ("BB", BB), ("BC", BC), ("CC", CC)]:
        bivar_sparse_add_scaled(out, poly, q_coeffs[key], p)
    return dict_to_bivar_rows(out, p)


def build_H_fast(roots_c, T, p, ac, bc):
    factors = [s4_bivar_factor(c, T, p, ac, bc) for c in roots_c]
    return bivar_product_tree(factors, p)


def qfactor_dehomog_rows(u, p):
    """Dehomogenised q_u(W0,W1,W2) at W2=1, as dense bivariate rows."""
    Au, Bu, Cu = u
    rows = [[0] * 3 for _ in range(3)]
    rows[2][0] = (Cu * Cu) % p
    rows[1][1] = (-Bu * Cu) % p
    rows[1][0] = (Bu * Bu - 2 * Au * Cu) % p
    rows[0][2] = (Au * Cu) % p
    rows[0][1] = (-Au * Bu) % p
    rows[0][0] = (Au * Au) % p
    return bivar_normalize(rows, p)


def build_P_ternary_fast(roots_c, T, p, ac, bc, D):
    """Build P_T(W0,W1,W2) homogeneous degree D=2M, return dehomog rows."""
    factors = [qfactor_dehomog_rows(v_coeffs(c, T, p, ac, bc), p)
               for c in roots_c]
    return bivar_product_tree(factors, p)


def eval_P_homog(rows, D, W, p, terms=None):
    """Evaluate homogeneous P(W) from dehomog rows[i][j] = coeff W0^i W1^j W2^(D-i-j)."""
    W0, W1, W2 = W
    if terms is None:
        terms = [(i, j, rows[i][j]) for i in range(len(rows))
                 for j in range(len(rows[i])) if rows[i][j]]
    m0 = max((i for i, j, _ in terms), default=0)
    m1 = max((j for i, j, _ in terms), default=0)
    p0 = [1] * (m0 + 1)
    p1 = [1] * (m1 + 1)
    for i in range(1, m0 + 1):
        p0[i] = p0[i - 1] * W0 % p
    for j in range(1, m1 + 1):
        p1[j] = p1[j - 1] * W1 % p
    # powers of W2 needed up to D
    pw2 = [1] * (D + 1)
    for k in range(1, D + 1):
        pw2[k] = pw2[k - 1] * W2 % p
    s = 0
    for i, j, c in terms:
        s += c * p0[i] % p * p1[j] % p * pw2[D - i - j] % p
    return s % p


# ---------------------------------------------------------------------------
# Fast multipoint evaluation (product tree + remainder tree)
# ---------------------------------------------------------------------------


class MPNode:
    __slots__ = ("poly", "left", "right", "idx")

    def __init__(self, poly, left=None, right=None, idx=None):
        self.poly = poly
        self.left = left
        self.right = right
        self.idx = idx


def mp_build(points, p, lo=0, hi=None):
    if hi is None:
        hi = len(points)
    if hi - lo == 1:
        return MPNode([(-points[lo]) % p, 1], idx=lo)
    mid = (lo + hi) // 2
    L = mp_build(points, p, lo, mid)
    R = mp_build(points, p, mid, hi)
    return MPNode(poly_mul(L.poly, R.poly, p), L, R)


def mp_eval(poly, node, p, out):
    rem = poly_mod(poly, node.poly, p)
    if node.idx is not None:
        out[node.idx] = rem[0] if rem else 0
        return
    mp_eval(rem, node.left, p, out)
    mp_eval(rem, node.right, p, out)


def mp_eval_poly(poly, root, p, npts):
    out = [0] * npts
    mp_eval(poly, root, p, out)
    return out


# ---------------------------------------------------------------------------
# Reduction modulo R2 in each variable + tensor multipoint grid evaluation
# ---------------------------------------------------------------------------


def build_monic_from_roots(roots, p):
    return poly_product_tree([[(-r) % p, 1] for r in roots], p)


def reduce_H_tensor(Hraw, R2d, M, p):
    """Reduce Hraw(a,b) mod R2d(a), R2d(b) -> M x M coeff matrix C[i][j]."""
    rows = len(Hraw)
    red_b = []
    for i in range(rows):
        rem = poly_mod(Hraw[i], R2d, p)
        red_b.append(poly_pad(rem, M))
    C = [[0] * M for _ in range(M)]
    for j in range(M):
        col = [red_b[i][j] for i in range(rows)]
        rem = poly_pad(poly_mod(col, R2d, p), M)
        for i in range(M):
            C[i][j] = rem[i]
    return C


def tensor_grid_eval(Cmat, roots, mp_root, p):
    """Evaluate Cmat(a,b) on roots x roots via 2M univariate multipoint evals."""
    M = len(roots)
    # evaluate in a: each column j gives poly in a
    V = [[0] * M for _ in range(M)]
    for j in range(M):
        col = [Cmat[i][j] for i in range(M)]
        vals = mp_eval_poly(col, mp_root, p, M)
        for i in range(M):
            V[i][j] = vals[i]
    # evaluate in b: each row i gives poly in b
    grid = [[0] * M for _ in range(M)]
    for i in range(M):
        grid[i] = mp_eval_poly(V[i], mp_root, p, M)
    return grid


# ---------------------------------------------------------------------------
# Root-intersection GCD route
# ---------------------------------------------------------------------------


def build_RT(roots, T, p, ac, bc):
    factors = []
    for c in roots:
        c0, c1, c2 = f3_coeffs(c, T, p, ac, bc)
        factors.append(ptrim([c0, c1, c2]))
    RT = poly_product_tree(factors, p)
    if RT != [0] and len(RT) > 1:
        inv = pow(RT[-1], -1, p)
        RT = [(x * inv) % p for x in RT]
    return RT


def gcd_route(roots, T, p, ac, bc, count_work=True):
    """Exact test via gcd(R_T(U), R_C(U) mod R_T(U)); streaming O(M) memory."""
    M = len(roots)
    RT = build_RT(roots, T, p, ac, bc)
    acc = [1]
    row_mults = 0
    row_mods = 0
    row_evals = 0
    for a in roots:
        row_evals += 1
        factors = []
        for b in roots:
            c0, c1, c2 = f3_coeffs(a, b, p, ac, bc)
            factors.append(ptrim([c0, c1, c2]))
        Pa = poly_product_tree(factors, p)
        row_mults += len(factors) - 1
        Pa_mod = poly_mod(Pa, RT, p)
        row_mods += 1
        acc = poly_mod(poly_mul(acc, Pa_mod, p), RT, p)
        if acc == [0]:
            # product is divisible by R_T: every root of R_T is a common root
            break
    G = poly_gcd(acc, RT, p)
    deg = len(G) - 1 if G != [0] else -1
    hit = (G != [1]) and (not (len(G) == 1))
    return hit, deg, dict(deg_RT=len(RT) - 1, row_evals=row_evals,
                          row_factor_mults=row_mults, row_mods=row_mods)


# ---------------------------------------------------------------------------
# Brute-force reachability / direct checks
# ---------------------------------------------------------------------------


def homogenize_check(Prows, D, A, B, C, p):
    return eval_P_homog(Prows, D, (A, B, C), p)


def direct_P_grid_time(Prows, D, roots, p, ac, bc, max_terms=None):
    """Naive dense P_T term-by-term evaluation on the M^2 grid (no multipoint)."""
    terms = [(i, j, Prows[i][j]) for i in range(len(Prows))
             for j in range(len(Prows[i])) if Prows[i][j]]
    M = len(roots)
    t0 = time.perf_counter()
    zp = 0
    pairs = 0
    for a in roots:
        for b in roots:
            W = v_coeffs(a, b, p, ac, bc)
            pairs += 1
            if eval_P_homog(Prows, D, W, p, terms) == 0:
                zp += 1
    return zp > 0, zp, pairs, len(terms), time.perf_counter() - t0


def fit_slope(xs, ys):
    lx = [math.log(x) for x in xs]
    ly = [math.log(y) for y in ys]
    mx = sum(lx) / len(lx)
    my = sum(ly) / len(ly)
    num = sum((x - mx) * (y - my) for x, y in zip(lx, ly))
    den = sum((x - mx) ** 2 for x in lx)
    return num / den


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------


def main():
    t_start = time.perf_counter()
    print("Wedge/ternary multipoint & root-intersection scaling toy")
    print("(fast poly mult via Kronecker big-int substitution; no line-by-line "
          "incidence benchmark)")
    print("P_T(W)=prod_{c in C} Q(W wedge v(c,T)), deg 2M in 3 variables; "
          "grid C x C size M^2")
    print()

    # ------------------------------------------------------------------
    # 0. Sanity checks: bivariate S4 factor, P_T(v(a,b)) == H_T(a,b)
    # ------------------------------------------------------------------
    name, p, ac, bc, n, G, Q = FIXTURES[0]
    rng = random.Random(777)
    sm = make_sqrt_map(p)
    ok_s4 = True
    for _ in range(12):
        aa, bb, cc, TT = [rng.randrange(p) for _ in range(4)]
        F = dict_to_bivar_rows(
            {(i, j): 0 for i in range(1) for j in range(1)}, p)
        # evaluate sparse bivar factor via direct sum
        rows = s4_bivar_factor(cc, TT, p, ac, bc)
        val = 0
        for i in range(len(rows)):
            for j in range(len(rows[i])):
                val = (val + rows[i][j] * pow(aa, i, p) * pow(bb, j, p)) % p
        ref = direct_s4(aa, bb, cc, TT, p, ac, bc)
        ok_s4 = ok_s4 and (val == ref)
    print("=== 0. Sanity ===")
    print("  bivariate S4(a,b,c,T) factor matches quadratic resultant on 12/12 "
          "random points:", ok_s4)

    # wedge/P_T identity on random roots at B=3 T101
    S = pick_S(3, n, G, p, ac, seed=20261215)
    roots = build_roots(S, p, ac, bc, sm)
    roots_d = sorted(set(roots))
    Ttest = Q[0]
    Prows = build_P_ternary_fast(roots_d, Ttest, p, ac, bc, 2 * len(roots_d))
    Hrows = build_H_fast(roots_d, Ttest, p, ac, bc)
    ok_pt = True
    termsP = [(i, j, Prows[i][j]) for i in range(len(Prows))
              for j in range(len(Prows[i])) if Prows[i][j]]
    for _ in range(12):
        aa, bb = rng.randrange(p), rng.randrange(p)
        W = v_coeffs(aa, bb, p, ac, bc)
        vp = eval_P_homog(Prows, 2 * len(roots_d), W, p, termsP)
        # evaluate H at (aa,bb)
        vh = 0
        for i in range(len(Hrows)):
            pi = pow(aa, i, p)
            for j in range(len(Hrows[i])):
                vh = (vh + Hrows[i][j] * pi % p * pow(bb, j, p)) % p
        ok_pt = ok_pt and (vp == vh)
    print("  P_T(v(a,b)) == H_T(a,b) on 12/12 random (a,b) (T101 B=3):", ok_pt)
    print()

    # ------------------------------------------------------------------
    # 1. Exact equivalence on T101 / T211 / T1009 at B=3
    # ------------------------------------------------------------------
    print("=== 1. Exact equivalence vs brute signed 6-sum reachability, "
          "B=3 ===")
    print("  route A = P_T dense eval + H_T fast multipoint grid test; "
          "route B = gcd(R_T, R_C mod R_T)")
    all_ok = True
    total_targets = 0
    total_reach = 0
    for (name, p, ac, bc, n, G, Q) in FIXTURES:
        sm = make_sqrt_map(p)
        S = pick_S(3, n, G, p, ac, seed=20261215)
        roots = build_roots(S, p, ac, bc, sm)
        roots_d = sorted(set(roots))
        M = len(roots_d)
        R2d = build_monic_from_roots(roots_d, p)
        mp_root = mp_build(roots_d, p)
        R = reachable_sets(S, 6, p, ac, bc, sm)
        R6 = R[6]
        xorb = curve_xorbits(p, ac, bc, sm)
        reach_pool = sorted(R6 & xorb)
        non_pool = sorted(xorb - R6)
        rngf = random.Random(20261215 + p)
        reach_targets = rngf.sample(reach_pool, min(3, len(reach_pool)))
        non_targets = rngf.sample(non_pool, min(3, len(non_pool)))
        cases = [("reach", t, True) for t in reach_targets] + [
            ("non", t, False) for t in non_targets
        ]
        print(f"  {name}: p={p} S={S} N_deg={len(roots)} M_distinct={M} "
              f"|R6|={len(R6)}/{len(xorb)}")
        for label, Tt, truth in cases:
            total_targets += 1
            Prows = build_P_ternary_fast(roots_d, Tt, p, ac, bc, 2 * M)
            termsP = [(i, j, Prows[i][j]) for i in range(len(Prows))
                      for j in range(len(Prows[i])) if Prows[i][j]]
            # Route A1: dense P_T term eval (tiny grid)
            predP, zp, pairs, nt, _ = direct_P_grid_time(
                Prows, 2 * M, roots_d, p, ac, bc)
            # Route A2: H_T build + reduce + tensor multipoint
            Hrows = build_H_fast(roots_d, Tt, p, ac, bc)
            Cmat = reduce_H_tensor(Hrows, R2d, M, p)
            grid = tensor_grid_eval(Cmat, roots_d, mp_root, p)
            zg = sum(1 for row in grid for x in row if x == 0)
            predT = zg > 0
            # Route B: root-intersection gcd
            predG, gdeg, ginfo = gcd_route(roots_d, Tt, p, ac, bc)
            ok = (predP == truth) and (predT == truth) and (predG == truth) \
                and (predP == predT == predG)
            all_ok = all_ok and ok
            if truth:
                total_reach += 1
            print(f"    {label:5s} T={Tt:4d} truth={str(truth):5s} "
                  f"Pgrid={str(predP):5s}(zp={zp:2d}) Hgrid={str(predT):5s}"
                  f"(zp={zg:2d}) GCD={str(predG):5s}(deg={gdeg:2d}) ok={ok}")
    print(f"  ALL equivalence checks passed: {all_ok} "
          f"({total_targets} targets; {total_reach} reachable)")
    print()

    # ------------------------------------------------------------------
    # 2. Scaling benchmark on T1009 (B=2..6), non-saturating p=1009
    # ------------------------------------------------------------------
    print("=== 2. Scaling benchmark (T1009, p=1009, T=x(Q)=779) ===")
    name, p, ac, bc, n, G, Q = FIXTURES[2]
    sm = make_sqrt_map(p)
    Tt = Q[0]
    rows_out = []
    maxB = 6
    for B in range(2, maxB + 1):
        S = pick_S(B, n, G, p, ac, seed=20261215)
        roots = build_roots(S, p, ac, bc, sm)
        roots_d = sorted(set(roots))
        M = len(roots_d)
        N = B * B
        R2d = build_monic_from_roots(roots_d, p)
        mp_root = mp_build(roots_d, p)

        # P_T build (homogeneous ternary compressed form, dehomogenised)
        reset_stats()
        t0 = time.perf_counter()
        Prows = build_P_ternary_fast(roots_d, Tt, p, ac, bc, 2 * M)
        tP = time.perf_counter() - t0
        P_terms = bivar_nonzero_terms(Prows)
        P_max = (2 * M + 2) * (2 * M + 1) // 2
        P_stats = dict(STATS)

        # H_T build (bivariate uncompressed)
        reset_stats()
        t0 = time.perf_counter()
        Hrows = build_H_fast(roots_d, Tt, p, ac, bc)
        tH = time.perf_counter() - t0
        H_terms = bivar_nonzero_terms(Hrows)
        H_max = (4 * M + 1) ** 2
        H_dims = (len(Hrows), len(Hrows[0]))
        H_stats = dict(STATS)

        # reduce mod R2(a), R2(b)
        reset_stats()
        t0 = time.perf_counter()
        Cmat = reduce_H_tensor(Hrows, R2d, M, p)
        tRed = time.perf_counter() - t0
        red_stats = dict(STATS)

        # tensor multipoint grid evaluation
        reset_stats()
        t0 = time.perf_counter()
        grid = tensor_grid_eval(Cmat, roots_d, mp_root, p)
        tEval = time.perf_counter() - t0
        eval_stats = dict(STATS)
        zg = sum(1 for row in grid for x in row if x == 0)
        hitH = zg > 0

        # GCD route
        reset_stats()
        t0 = time.perf_counter()
        hitG, gdeg, ginfo = gcd_route(roots_d, Tt, p, ac, bc)
        tG = time.perf_counter() - t0
        gcd_stats = dict(STATS)
        agree = (hitH == hitG)

        # direct dense P_T evaluation on grid (only for small M)
        if M <= 20:
            hitP, zp, pairs, nt, tDirect = direct_P_grid_time(
                Prows, 2 * M, roots_d, p, ac, bc)
            direct_str = f"{tDirect:.4f}({nt*M*M})"
        else:
            direct_str = "skipped(limit M<=20)"

        rows_out.append(dict(
            B=B, N=N, M=M, P_terms=P_terms, P_max=P_max,
            H_terms=H_terms, H_max=H_max, P_build=tP, H_build=tH,
            P_bwork=P_stats["mul_work"] + P_stats["biv_mul_calls"],
            H_bwork=H_stats["mul_work"] + H_stats["biv_mul_calls"],
            red=tRed, eval=tEval, gcd=tG, hitH=hitH, hitG=hitG,
            gdeg=gdeg, zg=zg, agree=agree, direct=direct_str,
            gcd_rows=ginfo["row_evals"],
        ))
        print(f"  B={B} N={N:2d} M={M:2d} | P_terms={P_terms:5d}/"
              f"{P_max:5d} H_terms={H_terms:5d}/{H_max:5d} "
              f"P/H={P_terms/H_max:.3f} | P_build={tP:.4f}s "
              f"H_build={tH:.4f}s red={tRed:.4f}s eval={tEval:.4f}s "
              f"gcd={tG:.4f}s | direct_P={direct_str} | "
              f"hitH={hitH} hitG={hitG} agree={agree} zg={zg} gdeg={gdeg}")
    print()

    # scaling slopes (only rows with M>=4 etc; noisy at toy sizes)
    Ms = [r["M"] for r in rows_out]
    print("Scaling summary (vs M = distinct roots; asymptotic M ~ N = B^2):")
    print("  B | N | M | P_terms | H_terms | P_build | H_build | red | "
          "eval | gcd | direct_term_evals")
    for r in rows_out:
        print(f"  {r['B']} | {r['N']:2d} | {r['M']:2d} | {r['P_terms']:5d} | "
              f"{r['H_terms']:6d} | {r['P_build']:.4f} | {r['H_build']:.4f} | "
              f"{r['red']:.4f} | {r['eval']:.4f} | {r['gcd']:.4f} | "
              f"{r['direct']}")
    try:
        sl_terms = fit_slope(Ms, [r["P_terms"] for r in rows_out])
        sl_h = fit_slope(Ms, [r["H_terms"] for r in rows_out])
        sl_P = fit_slope(Ms, [r["P_build"] for r in rows_out])
        sl_H = fit_slope(Ms, [r["H_build"] for r in rows_out])
        sl_ev = fit_slope(Ms, [r["eval"] for r in rows_out])
        sl_g = fit_slope(Ms, [r["gcd"] for r in rows_out])
        print(f"  log-log slopes vs M: P_terms={sl_terms:.2f} (asymp 2), "
              f"H_terms={sl_h:.2f} (2), P_build={sl_P:.2f}, H_build={sl_H:.2f}, "
              f"eval={sl_ev:.2f}, gcd={sl_g:.2f} (asymp 2 + logs)")
    except Exception as e:
        print("  slope fit skipped:", e)
    print("  Note: P_terms ~2M^2 vs H_terms ~16M^2 (constant ~8x); both build/"
          "query exponents are ~M^2 = N^2 = B^4.  Direct dense P_T term-by-"
          "term grid evaluation is M^4 (term_evals = P_terms*M^2), the "
          "exponent the fast tensor multipoint route removes (down to "
          "M^2 log^2 M).  Neither route is sub-M^2.")
    print()

    # ------------------------------------------------------------------
    # 3. Space-time / preprocessing summary numbers
    # ------------------------------------------------------------------
    print("=== 3. Work-model comparison (field ops, M(n)=n log n) ===")
    print("  - P_T build: O(M^2 log M) [2M^2 coeffs]; schoolbook sequential "
          "O(M^3), balanced-schoolbook O(M^4).")
    print("  - H_T build: O(M^2 log M) [16M^2 coeffs]; reduce mod R2(a),R2(b): "
          "O(M^2 log M); grid tensor multipoint: 2M evals x O(M log^2 M) = "
          "O(M^2 log^2 M).")
    print("  - GCD route: M row products of M quadratics + mods/accumulate "
          "mod R_T: O(M^2 log^2 M) field ops, O(M) memory (no M x M grid).")
    print("  - Direct dense P_T term evaluation on grid: Theta(M^4) field ops.")
    print("  - All exact routes above remain Theta-tilde(M^2)=Theta-tilde(N^2)="
          "Theta-tilde(B^4) per target.")
    print(f"  Total runtime: {time.perf_counter() - t_start:.2f}s")


if __name__ == "__main__":
    main()
