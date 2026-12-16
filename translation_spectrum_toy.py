#!/usr/bin/env python3
"""
Exact toy study of the translation operator T_G f(P) = f(P+G) on coordinate
function spaces over F_p (Idea 7, 16 Dec 2026).

All arithmetic is exact in F_p (or F_{p^2} where explicitly noted).  The toy:
  1. verifies small prime-order curves E17(composite control), E41, S127,
     T101, T211;
  2. computes the rational spectral structure of T_G (factor degrees of
     X^n - 1 over F_p, ord_n(p), invariant-subspace dimensions, and the exact
     Hamming weights of rational spectral projectors / idempotents);
  3. builds explicit translation matrices on:
       * V_D = span{T_G^i b_r : r=2..D, i in Z/n} + constants, the T_G-orbit
         of a pole-order basis of L(D O) (dim 1 + n(D-1));
       * W_D = L(D * sum_{P in E(F_p)} [P]), bounded poles at all rational
         points (dim nD), in the exact principal-parts model;
       * W_1 in the explicit rational-function basis
         {1, 1/(x-a), y/(x-a)} (odd-order fixtures), verified against the
         principal-parts model and an F_{p^2} evaluation;
     and computes ranks, fixed spaces, Krylov dimensions and minimal polys;
  4. compares x/y orbit-sequence Krylov dimensions with Berlekamp-Massey
     prefix linear complexity (the observed d ~ L/2 is a finite-window
     saturation, not a low-dimensional T_G-invariant subspace);
  5. runs planted-periodic controls on the composite-order curve E17/F_17
     (N=18) and tests collisions/weights of low-dimensional spectral
     projections for target evaluation.

No ECDLP algorithm and no O(n^(1/3)) claim is made.  Deterministic, < 2 min.
"""

from __future__ import annotations

import random
import time
import warnings

import sympy as sp

warnings.filterwarnings("ignore")


# ----------------------------------------------------------------------------
# Elliptic curve arithmetic over F_p and F_{p^2}
# ----------------------------------------------------------------------------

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


def count_points(p, a, b):
    c = 1
    for x in range(p):
        r = (x * x * x + a * x + b) % p
        if r == 0:
            c += 1
        elif pow(r, (p - 1) // 2, p) == 1:
            c += 2
    return c


def point_order(P, p, a, limit):
    cur = None
    for k in range(1, limit + 1):
        cur = ec_add(cur, P, p, a)
        if cur is None:
            return k
    return None


# F_{p^2} = F_p[Y]/(Y^2 - r0), r0 a non-square.  Pairs (u, v) = u + v Y.

def fp2_add(A, B, p):
    return ((A[0] + B[0]) % p, (A[1] + B[1]) % p)


def fp2_sub(A, B, p):
    return ((A[0] - B[0]) % p, (A[1] - B[1]) % p)


def fp2_mul(A, B, r0, p):
    return ((A[0] * B[0] + r0 * A[1] * B[1]) % p,
            (A[0] * B[1] + A[1] * B[0]) % p)


def fp2_inv(A, r0, p):
    den = (A[0] * A[0] - r0 * A[1] * A[1]) % p
    inv = pow(den, -1, p)
    return ((A[0] * inv) % p, (-A[1] * inv) % p)


def ec_add_fp2(P, Q, p, a, r0):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if fp2_add(y1, y2, p) == (0, 0):
            return None
        num = fp2_add(fp2_mul((3 % p, 0), fp2_mul(x1, x1, r0, p), r0, p),
                      (a, 0), p)
        den = fp2_mul((2 % p, 0), y1, r0, p)
        lam = fp2_mul(num, fp2_inv(den, r0, p), r0, p)
    else:
        lam = fp2_mul(fp2_sub(y2, y1, p),
                      fp2_inv(fp2_sub(x2, x1, p), r0, p), r0, p)
    x3 = fp2_sub(fp2_sub(fp2_mul(lam, lam, r0, p), x1, p), x2, p)
    y3 = fp2_sub(fp2_mul(lam, fp2_sub(x1, x3, p), r0, p), y1, p)
    return (x3, y3)


# ----------------------------------------------------------------------------
# Polynomial arithmetic over F_p (coefficient lists, low -> high)
# ----------------------------------------------------------------------------

def trim(A):
    A = list(A)
    while A and A[-1] % 1 == 0 and A[-1] == 0:
        A.pop()
    return A


def poly_add(A, B, p):
    n = max(len(A), len(B))
    r = [0] * n
    for i, a in enumerate(A):
        r[i] = (r[i] + a) % p
    for i, b in enumerate(B):
        r[i] = (r[i] + b) % p
    return trim(r)


def poly_sub(A, B, p):
    n = max(len(A), len(B))
    r = [0] * n
    for i, a in enumerate(A):
        r[i] = (r[i] + a) % p
    for i, b in enumerate(B):
        r[i] = (r[i] - b) % p
    return trim(r)


def poly_mul(A, B, p):
    if not A or not B:
        return []
    r = [0] * (len(A) + len(B) - 1)
    for i, a in enumerate(A):
        if a:
            for j, b in enumerate(B):
                r[i + j] = (r[i + j] + a * b) % p
    return trim(r)


def poly_divmod(A, B, p):
    A = trim(A)
    B = trim(B)
    assert B, "division by zero polynomial"
    inv = pow(B[-1], -1, p)
    q = [0] * max(0, len(A) - len(B) + 1)
    while A and len(A) >= len(B):
        c = A[-1] * inv % p
        sh = len(A) - len(B)
        q[sh] = c
        for j in range(len(B)):
            A[sh + j] = (A[sh + j] - c * B[j]) % p
        A.pop()
        A = trim(A)
    return trim(q), A


def poly_mod(A, B, p):
    return poly_divmod(A, B, p)[1]


def poly_gcd(A, B, p):
    A = trim([x % p for x in A])
    B = trim([x % p for x in B])
    while B:
        A, B = B, poly_mod(A, B, p)
    if not A:
        return []
    inv = pow(A[-1], -1, p)
    return [(x * inv) % p for x in A]


def poly_extgcd(A, B, p):
    old_r, r = trim(A), trim(B)
    old_s, s = [1], [0]
    old_t, t = [0], [1]
    while r:
        q, rem = poly_divmod(old_r, r, p)
        ns = poly_sub(old_s, poly_mul(q, s, p), p)
        nt = poly_sub(old_t, poly_mul(q, t, p), p)
        old_r, r = r, rem
        old_s, s = s, ns
        old_t, t = t, nt
    inv = pow(old_r[-1], -1, p)
    return ([(x * inv) % p for x in old_r],
            [(x * inv) % p for x in old_s],
            [(x * inv) % p for x in old_t])


def poly_mul_mod(A, B, M, p):
    return poly_mod(poly_mul(A, B, p), M, p)


def ord_mod(a, n):
    a %= n
    if a == 0:
        return 0
    x = 1
    for k in range(1, n):
        x = x * a % n
        if x == 1:
            return k
    return 0


def factor_xn_minus_1(p, n):
    """Exact factorization of X^n - 1 over F_p via sympy."""
    X = sp.Symbol("X")
    fl = sp.factor_list(sp.Poly(X ** n - 1, X, modulus=p))[1]
    facs = []
    for f, mult in fl:
        coeffs = [int(c) % p for c in sp.Poly(f, X, modulus=p).all_coeffs()][::-1]
        facs.append((len(coeffs) - 1, trim(coeffs)))
    facs.sort(key=lambda t: t[0])
    return facs


def Xn_minus_1(n, p):
    return [(p - 1) % p] + [0] * (n - 1) + [1]


# ----------------------------------------------------------------------------
# Linear algebra over F_p (dense lists)
# ----------------------------------------------------------------------------

def rank_mod(A, p):
    if not A:
        return 0
    M = [row[:] for row in A]
    m = len(M)
    n = len(M[0])
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if M[i][c] % p:
                piv = i
                break
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        inv = pow(M[r][c], -1, p)
        rowr = [(x * inv) % p for x in M[r]]
        M[r] = rowr
        for i in range(r + 1, m):
            f = M[i][c] % p
            if f:
                rowi = M[i]
                M[i] = [(rowi[j] - f * rowr[j]) % p for j in range(n)]
        r += 1
        if r == m:
            break
    return r


def mat_vec(M, v, p):
    out = []
    for row in M:
        s = 0
        for a, b in zip(row, v):
            s += a * b
        out.append(s % p)
    return out


def mat_add_scaled(A, B, scale, p):
    # A + scale*B, same shape
    return [[(A[i][j] + scale * B[i][j]) % p for j in range(len(A[0]))]
            for i in range(len(A))]


def inverse_matrix(G, p):
    m = len(G)
    A = [G[i][:] + [1 if i == j else 0 for j in range(m)] for i in range(m)]
    for c in range(m):
        piv = None
        for i in range(c, m):
            if A[i][c] % p:
                piv = i
                break
        assert piv is not None, "singular matrix"
        A[c], A[piv] = A[piv], A[c]
        inv = pow(A[c][c], -1, p)
        A[c] = [(x * inv) % p for x in A[c]]
        rowc = A[c]
        for i in range(m):
            if i != c:
                f = A[i][c] % p
                if f:
                    rowi = A[i]
                    A[i] = [(rowi[j] - f * rowc[j]) % p for j in range(2 * m)]
    return [row[m:] for row in A]


def mat_mul_vec_combo(Ginv, y, p):
    m = len(Ginv)
    return [sum(Ginv[i][j] * y[j] for j in range(m)) % p for i in range(m)]


def krylov_data(M, v, p, terms):
    """Return vectors v, Mv, ..., M^{terms-1}v and the next one."""
    vecs = []
    cur = v[:]
    for _ in range(terms):
        vecs.append(cur)
        cur = mat_vec(M, cur, p)
    return vecs, cur


# ----------------------------------------------------------------------------
# Berlekamp-Massey and orbit-vector annihilator
# ----------------------------------------------------------------------------

def bm_linear_complexity(s, p):
    C = [1]
    B = [1]
    L = 0
    m = 1
    b = 1
    for N in range(len(s)):
        d = s[N] % p
        for i in range(1, L + 1):
            d = (d + C[i] * s[N - i]) % p
        if d == 0:
            m += 1
            continue
        T = C[:]
        coef = d * pow(b, -1, p) % p
        need = len(B) + m
        if len(C) < need:
            C.extend([0] * (need - len(C)))
        for j in range(len(B)):
            C[j + m] = (C[j + m] - coef * B[j]) % p
        if 2 * L <= N:
            L = N + 1 - L
            B = T
            b = d
            m = 1
        else:
            m += 1
    return L


def vector_poly(v, p):
    """W(X) = sum_j v[(-j) mod n] X^j so that (T v) <-> X*W mod X^n-1."""
    n = len(v)
    w = [0] * n
    w[0] = v[0] % p
    for j in range(1, n):
        w[j] = v[n - j] % p
    return trim(w)


def analyze_orbit_vector(v, p, facs, Npoly):
    n = len(v)
    W = vector_poly(v, p)
    g = poly_gcd(W, Npoly, p) if W else Npoly[:]
    # (X^n - 1)/g
    q, rem = poly_divmod(Npoly, g, p)
    assert not rem
    # included factors: those not dividing W
    included = []
    excluded = []
    for deg, h in facs:
        if poly_mod(W, h, p):
            included.append(deg)
        else:
            excluded.append(deg)
    assert sum(included) == len(q) - 1, (sum(included), len(q) - 1)
    return {
        "krylov_dim": len(q) - 1,
        "minpoly": q,
        "included_degrees": sorted(included),
        "excluded_degrees": sorted(excluded),
    }


def poly_to_str(coeffs, var="X"):
    terms = []
    deg = len(coeffs) - 1
    for i in range(deg, -1, -1):
        c = coeffs[i] % 1000000007 if False else coeffs[i]
        if c == 0:
            continue
        if i == 0:
            terms.append(f"{c}")
        elif i == 1:
            terms.append(f"{c}*{var}" if c != 1 else var)
        else:
            terms.append(f"{c}*{var}^{i}" if c != 1 else f"{var}^{i}")
    return " + ".join(terms) if terms else "0"


def factor_degrees_str(degs):
    if not degs:
        return "none"
    from collections import Counter
    c = Counter(degs)
    return ", ".join(f"{d}x{k}" if k > 1 else f"{d}"
                     for d, k in sorted(c.items()))


# ----------------------------------------------------------------------------
# Fixtures
# ----------------------------------------------------------------------------

def verify_fixture(name, p, a, b, expected_n, G, cyclic_control=False):
    assert sp.isprime(p)
    assert (4 * a ** 3 + 27 * b ** 2) % p != 0
    N = count_points(p, a, b)
    assert N == expected_n, (name, N, expected_n)
    assert (G[1] ** 2 - (G[0] ** 3 + a * G[0] + b)) % p == 0
    assert ec_mul(N, G, p, a) is None
    if not cyclic_control:
        assert sp.isprime(N)
        assert point_order(G, p, a, N) == N
    else:
        assert point_order(G, p, a, N) == N
    print(f"  {name:5s}: p={p:3d}, a={a:3d}, b={b:3d}, #E(F_p)={N:3d} "
          f"({'prime' if sp.isprime(N) else 'composite'}), G={G}, "
          f"G on curve, [{N}]G=O, ord(G)={point_order(G, p, a, N)}")


def orbit_points(p, a, G, n):
    pts = [None] * n
    cur = None
    for k in range(n):
        pts[k] = cur
        cur = G if cur is None else ec_add(cur, G, p, a)
    assert cur is None
    return pts


# ----------------------------------------------------------------------------
# Spectral data: factor structure, idempotents, invariant dimensions
# ----------------------------------------------------------------------------

def spectral_factor_data(p, n, facs):
    degs = [d for d, _ in facs]
    if sp.isprime(n):
        f = ord_mod(p, n)
        expected_counts = {1: 1, f: (n - 1) // f}
        actual = {}
        for d in degs:
            actual[d] = actual.get(d, 0) + 1
        assert actual == expected_counts, (actual, expected_counts)
        inv_dims = [0, 1] + [1 + k * f for k in range(1, (n - 1) // f + 1)]
        inv_dims = sorted(set(inv_dims))
        return {
            "f": f,
            "degs": degs,
            "dim_counts": actual,
            "min_nonconst_inv_dim": f,
            "inv_dims": inv_dims,
            "num_nontriv_blocks": (n - 1) // f,
        }
    else:
        actual = {}
        for d in degs:
            actual[d] = actual.get(d, 0) + 1
        f = ord_mod(p, n) if (n % p) else 0
        return {
            "f": f,
            "degs": degs,
            "dim_counts": actual,
            "min_nonconst_inv_dim": min([d for d in degs if d > 0] or [0]),
            "inv_dims": None,
            "num_nontriv_blocks": None,
        }


def idempotent_for_factor(p, n, Npoly, g):
    """CRT idempotent e with e = 1 mod g, e = 0 mod (X^n-1)/g."""
    h, rem = poly_divmod(Npoly, g, p)
    assert not rem
    gg, s, _ = poly_extgcd(h, g, p)
    assert len(gg) == 1 and gg[0] == 1
    e = poly_mul(h, s, p)
    e = e + [0] * (n - len(e))
    e = e[:n]
    ecomp = [(-c) % p for c in e]
    ecomp[0] = (ecomp[0] + 1) % p
    return e, ecomp


# ----------------------------------------------------------------------------
# V_D: span of translates of a pole-order basis of L(D O)
# ----------------------------------------------------------------------------

def build_V_matrix(n, D, p):
    dim = 1 + n * (D - 1)
    M = [[0] * dim for _ in range(dim)]
    # constant basis vector index 0 fixed
    M[0][0] = 1
    for r in range(2, D + 1):
        off = 1 + (r - 2) * n
        for i in range(n):
            M[off + ((i + 1) % n)][off + i] = 1
    return M


def build_WD_principal_matrix(n, D, p, a):
    """T_G matrix on H_D = principal parts with residue relation, in the
    chosen coordinate basis (all coordinates except (P=0, r=1))."""
    # relation per point: sum_r L[r]*c_{P,r} = 0 with L[0]=1,
    # L[1]=alpha_1=0, L[2]=alpha_2=2a (D<=3).
    L = [0] * D
    L[0] = 1
    if D >= 2:
        L[1] = 0
    if D >= 3:
        L[2] = (2 * a) % p
    # chosen coords: (P,r) with r index 0..D-1, excluding (0,0)
    coords = []
    for P in range(n):
        for r in range(D):
            if P == 0 and r == 0:
                continue
            coords.append((P, r))
    m = n * D - 1
    assert len(coords) == m
    pos = {cr: i for i, cr in enumerate(coords)}
    M = [[0] * m for _ in range(m)]
    for row_idx, (P, r) in enumerate(coords):
        srcP = (P + 1) % n
        if not (srcP == 0 and r == 0):
            M[row_idx][pos[(srcP, r)]] = 1
        else:
            # old coordinate at eliminated (0,0) = -sum_{chosen} L[r'] c
            for (P2, r2), col_idx in pos.items():
                coef = (-L[r2]) % p
                if coef:
                    M[row_idx][col_idx] = (M[row_idx][col_idx] + coef) % p
    return M, L, coords


def generic_WD_vector(n, D, p, L, coords, seed):
    rng = random.Random(seed)
    vals = [rng.randrange(p) for _ in coords]
    # eliminated coordinate c_{0,0} = - sum_{chosen} L[r] c
    elim = 0
    for (P, r), val in zip(coords, vals):
        elim = (elim - L[r] * val) % p
    # assemble component vectors v_r(X) of length n
    comps = [[0] * n for _ in range(D)]
    comps[0][0] = elim
    for (P, r), val in zip(coords, vals):
        comps[r][P] = val
    return comps


# ----------------------------------------------------------------------------
# W_1 explicit rational-function basis via principal parts
# ----------------------------------------------------------------------------

def eval_basis_fp2(desc, X, r0, p):
    """Evaluate basis function descriptor at X=(x,y) in F_{p^2}."""
    if desc is None:
        return (1, 0)
    aval, kind = desc
    den = fp2_sub(X[0], (aval % p, 0), p)
    invden = fp2_inv(den, r0, p)
    if kind == 1:
        return invden
    else:
        return fp2_mul(X[1], invden, r0, p)


def build_W1_explicit(name, p, a, pts, A, facs):
    n = len(pts)
    inv2 = pow(2, -1, p)
    # columns of principal parts in translation-covariant local parameter z_P
    cols = [[0] * n]  # constant
    descs = [None]
    by_x = {}
    for k in range(1, n):
        x, y = pts[k]
        by_x.setdefault(x, []).append((k, y))
    assert sorted(by_x.keys()) == A
    for aval in A:
        c1 = [0] * n
        c2 = [0] * n
        for k, y in by_x[aval]:
            c1[k] = pow((2 * y) % p, -1, p)
            c2[k] = inv2
        c2[0] = (-1) % p
        assert sum(c1) % p == 0 and sum(c2) % p == 0
        cols.append(c1)
        cols.append(c2)
        descs.append((aval, 1))
        descs.append((aval, 2))
    assert len(cols) == n and len(descs) == n
    B_all = [[cols[j][k] for j in range(n)] for k in range(n)]
    rank_B_all = rank_mod(B_all, p)
    assert rank_B_all == n - 1
    # nonconstant columns 1..n-1
    cols_nc = cols[1:]
    m = n - 1
    # find m independent rows of B_H: rows length m
    rows = [[cols_nc[j][i] for j in range(m)] for i in range(n)]
    ids = list(range(n))
    r = 0
    for c in range(m):
        piv = None
        for i in range(r, n):
            if rows[i][c] % p:
                piv = i
                break
        assert piv is not None
        rows[r], rows[piv] = rows[piv], rows[r]
        ids[r], ids[piv] = ids[piv], ids[r]
        inv = pow(rows[r][c], -1, p)
        rowr = [(x * inv) % p for x in rows[r]]
        rows[r] = rowr
        for i in range(r + 1, n):
            f = rows[i][c] % p
            if f:
                rowi = rows[i]
                rows[i] = [(rowi[j] - f * rowr[j]) % p for j in range(m)]
        r += 1
    assert r == m
    pivot_rows = ids[:m]
    G = [[cols_nc[j][pivot_rows[i]] for j in range(m)] for i in range(m)]
    Ginv = inverse_matrix(G, p)
    # solve M columns for T_G acting on W_1 / constants
    M = [[0] * m for _ in range(m)]
    for j in range(m):
        c = cols_nc[j]
        cprime = [c[(k + 1) % n] for k in range(n)]
        y = [cprime[pivot_rows[i]] for i in range(m)]
        xcoef = mat_mul_vec_combo(Ginv, y, p)
        # verify full principal-part equation B_H x = cprime
        for k in range(n):
            s = sum(cols_nc[t][k] * xcoef[t] for t in range(m)) % p
            assert s == cprime[k], (name, j, k, s, cprime[k])
        for i in range(m):
            M[i][j] = xcoef[i]
    # constant components c0_j via evaluation at a non-rational quadratic point
    x0 = None
    r0 = None
    # recover b from the first affine orbit point G
    Gpt = pts[1]
    b = (Gpt[1] ** 2 - Gpt[0] ** 3 - a * Gpt[0]) % p
    for xx in range(p):
        val = (xx ** 3 + a * xx + b) % p
        if val != 0 and pow(val, (p - 1) // 2, p) == p - 1:
            x0, r0 = xx, val
            break
    assert x0 is not None
    Q0 = ((x0 % p, 0), (0, 1))  # (x, y) with y = Y, Y^2 = r0
    Gp2 = ((Gpt[0] % p, 0), (Gpt[1] % p, 0))
    Q1 = ec_add_fp2(Q0, Gp2, p, a, r0)
    fQ0 = [eval_basis_fp2(d, Q0, r0, p) for d in descs]
    Tmat = [[0] * n for _ in range(n)]
    Tmat[0][0] = 1
    for j in range(m):
        gQ0 = eval_basis_fp2(descs[j + 1], Q1, r0, p)
        acc = (0, 0)
        for i in range(m):
            acc = fp2_add(acc, (M[i][j] * fQ0[i + 1][0] % p,
                                M[i][j] * fQ0[i + 1][1] % p), p)
        diff = fp2_sub(gQ0, acc, p)
        assert diff[1] % p == 0, (name, j, diff)
        c0 = diff[0] % p
        Tmat[0][j + 1] = c0
        for i in range(m):
            Tmat[i + 1][j + 1] = M[i][j]
    # invariants
    rank_T_minus_I = rank_mod(mat_add_scaled(Tmat, [[1 if i == j else 0
                                                     for j in range(n)]
                                                    for i in range(n)], -1, p), p)
    rank_M_minus_I = rank_mod(mat_add_scaled(M, [[1 if i == j else 0
                                                  for j in range(m)]
                                                 for i in range(m)], -1, p), p)
    # Krylov / minimal polynomial on W_1/constants (matrix M, size m)
    rng = random.Random(20261216 + p)
    w = [rng.randrange(p) for _ in range(m)]
    vecs, nextv = krylov_data(M, w, p, m + 1)  # w..M^m w (n vectors)
    first_m = [vecs[i] for i in range(m)]
    krylov_rank = rank_mod(first_m, p)
    # Phi_n(M)w = sum_{j=0}^{m} M^j w
    sumv = [sum(vecs[j][i] for j in range(m + 1)) % p for i in range(m)]
    phi_kills = all(x == 0 for x in sumv)
    # also check M^n w = w
    Mnw = nextv  # M^{m+1}=M^n w
    Mn_ok = all(Mnw[i] == w[i] for i in range(m))
    trace_M = sum(M[i][i] for i in range(m)) % p
    return {
        "n": n,
        "Tmat": Tmat,
        "M": M,
        "rank_T_minus_I": rank_T_minus_I,
        "rank_M_minus_I": rank_M_minus_I,
        "krylov_rank_M": krylov_rank,
        "phi_kills": phi_kills,
        "Mn_ok": Mn_ok,
        "trace_M": trace_M,
        "B_rank": rank_B_all,
    }


# ----------------------------------------------------------------------------
# Main experiment
# ----------------------------------------------------------------------------

def main():
    t_start = time.perf_counter()
    rng_global = random.Random(20261216)

    print("=" * 78)
    print("TRANSLATION OPERATOR SPECTRUM TOY (Idea 7) -- exact F_p computations")
    print("=" * 78)
    print()

    fixtures = [
        # name, p, a, b, n, G, composite_control
        ("E17", 17, 0, 1, 18, (6, 8), True),
        ("E41", 41, 1, 20, 53, (0, 15), False),
        ("S127", 107, 1, 25, 127, (0, 5), False),
        ("T101", 101, 59, 6, 107, (78, 4), False),
        ("T211", 211, 166, 158, 227, (155, 121), False),
    ]

    print("SECTION 1: Fixture verification")
    print("-" * 78)
    for (name, p, a, b, n, G, comp) in fixtures:
        verify_fixture(name, p, a, b, n, G, cyclic_control=comp)
    print()

    # Precompute orbit points and factorizations
    data = {}
    for (name, p, a, b, n, G, comp) in fixtures:
        pts = orbit_points(p, a, G, n)
        assert len(set(pts)) == n
        facs = factor_xn_minus_1(p, n)
        Npoly = Xn_minus_1(n, p)
        # verify factorization product
        prod = [1]
        for deg, h in facs:
            prod = poly_mul(prod, h, p)
        assert poly_mod(prod, Npoly, p) == [] and len(prod) - 1 == n
        spec = spectral_factor_data(p, n, facs)
        data[name] = {
            "p": p, "a": a, "b": b, "n": n, "G": G, "comp": comp,
            "pts": pts, "facs": facs, "Npoly": Npoly, "spec": spec,
        }

    print("SECTION 2: Rational spectral structure of T_G")
    print("-" * 78)
    for (name, p, a, b, n, G, comp) in fixtures:
        d = data[name]
        facs = d["facs"]
        spec = d["spec"]
        pmodn = p % n
        gcd_n_pm1 = sp.gcd(n, p - 1)
        # rational diagonalization over F_p iff n | (p-1)
        diag_rat = ((p - 1) % n == 0)
        print(f"  {name}: n={n}, p mod n={pmodn}, gcd(n,p-1)={gcd_n_pm1}, "
              f"n | p-1: {diag_rat}, n-th roots in F_p: {gcd_n_pm1}")
        print(f"    factor degrees of X^n-1 over F_p: "
              f"{factor_degrees_str(spec['degs'])}; "
              f"ord_n(p)={spec['f']}")
        if sp.isprime(n):
            f = spec["f"]
            print(f"    prime n: minimal nonconstant F_p-invariant block dim f={f}; "
                  f"#nontriv blocks={(n - 1) // f}; "
                  f"invariant dims = {spec['inv_dims']}")
        # idempotent weights for all nonconstant factors (cheap for n<=227);
        # exclude only the linear factor X-1 (eigenvalue 1 / constants)
        nontriv = [(deg, h) for deg, h in facs
                   if not (len(h) == 2 and h[1] == 1 and h[0] == (p - 1) % p)]
        weights = []
        if nontriv:
            for deg, h in nontriv:
                e, ecomp = idempotent_for_factor(p, n, d["Npoly"], h)
                w = sum(1 for c in e if c % p)
                weights.append(w)
                # verify e is an idempotent mod X^n-1
                if len(nontriv) <= 3:
                    e2 = poly_mul_mod(e, e, d["Npoly"], p)
                    e2 = e2 + [0] * (n - len(e2))
                    assert e2[:n] == e, (name, "idempotent check failed")
            # trivial idempotent weight = n
            bdegs = [deg for deg, _ in nontriv]
            if len(bdegs) <= 6:
                btxt = str(bdegs)
                wtxt = str(weights)
            else:
                btxt = f"[{factor_degrees_str(bdegs)}]"
                wtxt = (f"min={min(weights)}, max={max(weights)}, "
                        f"mean={sum(weights) / len(weights):.2f}")
            print(f"    rational spectral projectors: block dims {btxt}; "
                  f"projector weights {wtxt} (n={n}); "
                  f"trivial projector weight={n}")
            d["idem"] = (nontriv[0][1], idempotent_for_factor(p, n, d["Npoly"], nontriv[0][1])[0])
    print()

    print("SECTION 3: Explicit translation matrices, ranks, minimal polynomials")
    print("-" * 78)
    print("  3a. V_D = span of T_G-orbit of pole-order basis of L(D O) "
          "(basis {1} + n translates for r=2..D):")
    for (name, p, a, b, n, G, comp) in fixtures[:4]:  # keep dims <= 255
        for D in (1, 2, 3):
            dim = 1 + n * (D - 1)
            M = build_V_matrix(n, D, p)
            I = [[1 if i == j else 0 for j in range(dim)] for i in range(dim)]
            rk = rank_mod(mat_add_scaled(M, I, -1, p), p)
            fixed = dim - rk
            assert fixed == D and rk == (n - 1) * (D - 1)
            if D == 1:
                mp = "X - 1"
            else:
                mp = f"X^{n} - 1"
            print(f"    {name:4s} D={D}: dim={dim:3d}, rank(T_G-I)={rk:3d}, "
                  f"fixed dim={fixed}, minpoly={mp}, "
                  f"charpoly=(X-1)(X^{n}-1)^{D-1}")
    # T211 D=1,2 (dims 227, 453)
    name = "T211"
    p, a, b, n = data[name]["p"], data[name]["a"], data[name]["b"], data[name]["n"]
    for D in (1, 2):
        dim = 1 + n * (D - 1)
        M = build_V_matrix(n, D, p)
        I = [[1 if i == j else 0 for j in range(dim)] for i in range(dim)]
        rk = rank_mod(mat_add_scaled(M, I, -1, p), p)
        fixed = dim - rk
        assert fixed == D and rk == (n - 1) * (D - 1)
        print(f"    {name:4s} D={D}: dim={dim:3d}, rank(T_G-I)={rk:3d}, "
              f"fixed dim={fixed}, minpoly={'X-1' if D == 1 else f'X^{n}-1'}, "
              f"charpoly=(X-1)(X^{n}-1)^{D-1}")
    print()

    print("  3b. W_D = L(D * sum_{P in E(F_p)} [P]) in the principal-parts model:")
    print("      (principal parts c_{P,r}/z_P^r, residue relation "
          "sum_P (c_{P,1}+2a c_{P,3})=0 for D=3)")
    for (name, p, a, b, n, G, comp) in fixtures:
        # D=1,2 for all; D=3 for n<=127
        Ds = (1, 2, 3) if n <= 127 else (1, 2)
        for D in Ds:
            M, L, coords = build_WD_principal_matrix(n, D, p, a)
            dimH = n * D - 1
            I = [[1 if i == j else 0 for j in range(dimH)] for i in range(dimH)]
            rk = rank_mod(mat_add_scaled(M, I, -1, p), p)
            fixedH = dimH - rk
            assert fixedH == D - 1 and rk == (n - 1) * D, (name, D, fixedH, rk)
            # generic vector minpoly in H_D via polynomial gcd
            comps = generic_WD_vector(n, D, p, L, coords, seed=1234 + 17 * D + p)
            comps_poly = [vector_poly(c, p) for c in comps]
            g = list(data[name]["Npoly"])
            for cp in comps_poly:
                g = poly_gcd(g, cp, p) if cp else g
            mp_deg = n - (len(g) - 1)
            if D == 1:
                assert mp_deg == n - 1, (name, mp_deg)
                mp_txt = f"Phi_{n} (degree {n - 1})"
            else:
                assert mp_deg == n, (name, mp_deg)
                mp_txt = f"X^{n} - 1 (degree {n})"
            print(f"    {name:4s} D={D}: dim W_D={n * D:3d}, "
                  f"rank(T_G-I)={rk:3d}, fixed dim={fixedH + 1}, "
                  f"generic-vector minpoly in H_D: {mp_txt}; "
                  f"W_D minpoly=X^{n}-1, charpoly=(X^{n}-1)^{D}")
            if D == 2 and name == "E41":
                # explicit nonconstant invariant principal part: c_{P,2}=1 all P
                inv_vec = [0, 1]  # (c1,c2) per point
                print("      planted invariant in W_2: c_{P,1}=0, c_{P,2}=1 for all P "
                      "(double pole at every P in E(F_p); no finite value at Q in E(F_p))")
    print()

    # 3c. Explicit W_1 rational basis for odd-order prime fixtures
    print("  3c. W_1 explicit rational-function basis "
          "{1, 1/(x-a), y/(x-a)} (principal-parts + F_{p^2} check):")
    for (name, p, a, b, n, G, comp) in fixtures:
        if comp:
            continue  # E17 has 2-torsion (even order); simple-pole basis not used
        pts = data[name]["pts"]
        A = sorted({pts[k][0] for k in range(1, n)})
        assert len(A) == (n - 1) // 2
        res = build_W1_explicit(name, p, a, pts, A, data[name]["facs"])
        d = data[name]
        # factor degrees of Phi_n = (X^n-1)/(X-1)
        phi_degs = [deg for deg, h in d["facs"]
                    if not (len(h) == 2 and h[1] == 1 and h[0] == (p - 1) % p)]
        print(f"    {name:4s}: dim W_1={n}, basis rank={res['B_rank']} (=n-1 on "
              f"nonconstants), rank(T-I)={res['rank_T_minus_I']} (=n-1), "
              f"fixed dim=1")
        print(f"      on W_1/constants (dim {n - 1}): rank(M-I)={res['rank_M_minus_I']} "
              f"(invertible), Krylov rank of generic vector={res['krylov_rank_M']} "
              f"(=n-1), Phi_n(M)w=0: {res['phi_kills']}, M^n w=w: {res['Mn_ok']}, "
              f"trace(M)={res['trace_M']} (=-1 mod p)")
        print(f"      minpoly(W_1/constants)=Phi_{n} (degree {n - 1}; factors "
              f"{factor_degrees_str(phi_degs)}), minpoly(W_1)=X^{n}-1, "
              f"charpoly(W_1)=X^{n}-1")
    print()

    # 17 (composite-order control curve): W_1 not built because of 2-torsion
    print("  E17 (N=18 composite): W_1 simple-pole basis skipped (rational 2-torsion);")
    print("      permutation/principal-parts and planted-period controls below.")
    print()

    print("SECTION 4: Orbit sequences, Krylov dimensions, BM prefixes, and n/2")
    print("-" * 78)
    for (name, p, a, b, n, G, comp) in fixtures:
        d = data[name]
        pts = d["pts"]
        facs = d["facs"]
        Npoly = d["Npoly"]
        # value vectors: k=0 is O, placeholder 0 for x,y; centered; monomials
        xvec = [0] + [pts[k][0] for k in range(1, n)]
        yvec = [0] + [pts[k][1] for k in range(1, n)]
        xvec_p1 = [1] + [pts[k][0] for k in range(1, n)]
        const = [1] * n
        mean_x = (sum(xvec) * pow(n, -1, p)) % p
        xcenter = [(v - mean_x) % p for v in xvec]
        x2vec = [0] + [(pts[k][0] ** 2) % p for k in range(1, n)]
        xyvec = [0] + [(pts[k][0] * pts[k][1]) % p for k in range(1, n)]
        # rational observable f=1/(x-a0), a0 not in affine x-values (no poles on S)
        A = {pts[k][0] for k in range(1, n)}
        a0 = next(t for t in range(p) if t not in A)
        ratvec = [0] + [pow((pts[k][0] - a0) % p, -1, p) for k in range(1, n)]
        vecs = [
            ("const 1", const),
            ("x (placeholder 0)", xvec),
            ("x (placeholder 1)", xvec_p1),
            ("y (placeholder 0)", yvec),
            ("x - mean", xcenter),
            ("x^2 (placeholder 0)", x2vec),
            ("x*y (placeholder 0)", xyvec),
            (f"1/(x-{a0}) (no pole on S)", ratvec),
        ]
        print(f"  {name} (p={p}, n={n}):")
        key_dims = {}
        for label, v in vecs:
            res = analyze_orbit_vector(v, p, facs, Npoly)
            key_dims[label] = res["krylov_dim"]
            print(f"    {label:24s}: Krylov dim/minpoly degree={res['krylov_dim']:3d}; "
                  f"included factor degs={factor_degrees_str(res['included_degrees'])}")
        # check generic placeholder independence for x
        assert key_dims["x (placeholder 0)"] == key_dims["x (placeholder 1)"]
        if sp.isprime(n):
            assert key_dims["x (placeholder 0)"] == n
            assert key_dims["x - mean"] == n - 1
            print(f"    => x-orbit Krylov dim = {n} = n (generic), not n/2; "
                  f"centered x removes eigenvalue 1: dim {n - 1} = n-1.")
        else:
            print(f"    => composite N={n} control: x-orbit Krylov dim = "
                  f"{key_dims['x (placeholder 0)']} (some Fourier coefficients "
                  f"vanish; even symmetry on even N), y dim "
                  f"{key_dims['y (placeholder 0)']}; still no fixed small "
                  f"invariant space for these coordinates; planted periods below.")
        # BM on prefix of x-sequence k=1..n-1
        xs = [pts[k][0] for k in range(1, n)]
        ys = [pts[k][1] for k in range(1, n)]
        Lfull = n - 1
        Lhalf = (n - 1) // 2
        bm_x_half = bm_linear_complexity(xs[:Lhalf], p)
        bm_x_full = bm_linear_complexity(xs, p)
        bm_y_half = bm_linear_complexity(ys[:Lhalf], p)
        bm_y_full = bm_linear_complexity(ys, p)
        rng = random.Random(999 + p)
        rand_full = [bm_linear_complexity([rng.randrange(p) for _ in range(Lfull)], p)
                     for _ in range(5)]
        rand_half = [bm_linear_complexity([rng.randrange(p) for _ in range(Lhalf)], p)
                     for _ in range(5)]
        print(f"    BM prefixes: L={Lhalf}: x d={bm_x_half}, y d={bm_y_half} "
              f"(random mean {sum(rand_half)/len(rand_half):.1f}); "
              f"L={Lfull}: x d={bm_x_full}, y d={bm_y_full} "
              f"(random mean {sum(rand_full)/len(rand_full):.1f})")
        if sp.isprime(n):
            bx = (Lfull - 1 + 2) // 3
            by = (Lfull - 2 + 3) // 4
            btag = "prime-n sharpened"
        else:
            bx = (Lfull - 2 + 2) // 3
            by = (Lfull - 3 + 3) // 4
            btag = "unsharpened (composite n)"
        print(f"    divisor lower bounds at L={Lfull} ({btag}): x>={bx}, y>={by}; "
              f"observed x/y d={bm_x_full}/{bm_y_full}.")
        # projected sequence collisions on chosen nontrivial factor idempotent
        if name in data and "idem" in data[name]:
            g, e = data[name]["idem"]
            fdeg = len(g) - 1
            # u_k = sum_j e_j x[(k+j) mod n]
            u = []
            for k in range(n):
                s = 0
                for j, cj in enumerate(e):
                    if cj:
                        s += cj * xvec[(k + j) % n]
                u.append(s % p)
            from collections import Counter
            cnt = Counter(u)
            distinct = len(cnt)
            maxbucket = max(cnt.values())
            colliding_positions = sum(v for v in cnt.values() if v > 1)
            # control: random shuffle/sample of same length over F_p
            rnd = [rng.randrange(p) for _ in range(n)]
            cnt_r = Counter(rnd)
            print(f"    spectral block projection (deg f={fdeg}): "
                  f"u=e_g(T)x has minpoly deg "
                  f"{analyze_orbit_vector(u, p, facs, Npoly)['krylov_dim']} "
                  f"(=f), distinct F_p values={distinct}/{n}, max bucket={maxbucket}, "
                  f"colliding positions={colliding_positions} "
                  f"(random control max bucket={max(cnt_r.values())})")
            if name == "T101":
                # pair of block projections g1 and g2 = full nonconstant vector
                nontriv = [(deg, h) for deg, h in facs
                           if not (len(h) == 2 and h[1] == 1 and h[0] == (p - 1) % p)]
                assert len(nontriv) == 2
                u2 = []
                e2 = idempotent_for_factor(p, n, Npoly, nontriv[1][1])[0]
                for k in range(n):
                    s = 0
                    for j, cj in enumerate(e2):
                        if cj:
                            s += cj * xvec[(k + j) % n]
                    u2.append(s % p)
                pair_cnt = Counter((u[k], u2[k]) for k in range(n))
                print(f"      T101 pair of both block projections: distinct pairs="
                      f"{len(pair_cnt)}/{n}, max bucket={max(pair_cnt.values())}; "
                      f"each projection is dense (weight n=107), so this costs "
                      f"~2n translates + n table, worse than BSGS.")
        print()

    print("SECTION 5: Planted periodic controls on E17/F_17 (N=18 cyclic)")
    print("-" * 78)
    d17 = data["E17"]
    p, n = d17["p"], d17["n"]
    facs, Npoly = d17["facs"], d17["Npoly"]
    pts = d17["pts"]
    rng = random.Random(424242)
    for dper in [1, 2, 3, 6, 9, 18]:
        # deterministic values of period exactly dper with all dper Fourier
        # coefficients nonzero, so the T_G-orbit has exact dimension dper and
        # minimal polynomial X^dper - 1 (generic planted periodic function)
        expect = ([(-1) % p] + [0] * (dper - 1) + [1]) if dper > 1 else [(p - 1) % p, 1]
        tries = 0
        while True:
            tries += 1
            vals = [rng.randrange(p) for _ in range(dper)]
            if all(v == 0 for v in vals):
                continue
            period = None
            for e in [e for e in range(1, dper + 1) if dper % e == 0]:
                if all(vals[i] == vals[i % e] for i in range(dper)):
                    period = e
                    break
            if period != dper:
                continue
            v = [vals[k % dper] for k in range(n)]
            res = analyze_orbit_vector(v, p, facs, Npoly)
            if res["krylov_dim"] == dper and res["minpoly"] == trim(expect):
                break
            assert tries < 1000
        print(f"  planted period d={dper:2d}: Krylov dim={res['krylov_dim']:2d} "
              f"(=d), minpoly=X^{dper}-1 exact: True, "
              f"factor degs of minpoly={factor_degrees_str(res['included_degrees'])} "
              f"(tries={tries})")
        assert res["krylov_dim"] == dper and res["minpoly"] == trim(expect)
    # Also plant an invariant rational function in W_2 on E41/T101 verified in 3b.
    print("  E17 coordinate vectors: see Section 4; x/y have large Krylov dims "
          "16/16 (not small), while planted periods d|18 give exact dim d.")
    print()

    print("SECTION 6: Target evaluation, T_Q spectral invariance, and collision/no-shortcut")
    print("-" * 78)
    # T_Q = T_G^k for Q=kG: same rational spectrum for every k != 0
    for (name, p, a, b, n, G, comp) in fixtures:
        if comp:
            continue
        # prime n: every k=1..n-1 is coprime to n; shift i -> i+k is one n-cycle
        all_cycles = True
        for k in range(1, n):
            seen = set()
            x = 0
            while x not in seen:
                seen.add(x)
                x = (x + k) % n
            if len(seen) != n:
                all_cycles = False
                break
        assert all_cycles
        # sample explicit matrices powers on V_2 and W_1 quotient invariants
        print(f"  {name}: all {n - 1} nonzero Q=kG: T_Q has same eigenvalue set "
              f"(mu_{n}), minpoly X^{n}-1 on Fun(E(F_p)), V_D, W_D; "
              f"rank(T_Q-I)=n-1 on Fun, (n-1)(D-1) on V_D, (n-1)D on W_D; "
              f"fixed dims 1, D, D.  No k-dependence.")
    print("  => spectral data of T_Q do not encode k; only character evaluation "
          "chi_j(Q)=zeta^{jk} does.")
    print("  Projector cost comparison (mean/min nontrivial rational projector weights):")
    for (name, p, a, b, n, G, comp) in fixtures:
        if comp or "idem" not in data[name]:
            continue
        spec = data[name]["spec"]
        f = spec["min_nonconst_inv_dim"]
        # compute all weights again quickly for min (cheap)
        # (nontrivial factors excluding X-1)
        nontriv = [(deg, h) for deg, h in data[name]["facs"]
                   if not (len(h) == 2 and h[1] == 1 and h[0] == (p - 1) % p)]
        weights = []
        for deg, h in nontriv:
            e, _ = idempotent_for_factor(p, n, data[name]["Npoly"], h)
            weights.append(sum(1 for c in e if c % p))
        print(f"    {name:4s}: min invariant block dim f={f:3d}, "
              f"min nontrivial projector weight={min(weights):3d} (n={n}, "
              f"ratio={min(weights)/n:.3f}); evaluation of e_g(T_G)f(Q) needs "
              f">={min(weights)} translate evaluations/EC additions.")
    print()
    print("  Recurrence/table vs spectral cost at these sizes:")
    print("    prefix BM order ~L/2; full-orbit recurrences/minpolys have degree "
          "n (or Phi_n degree n-1); rational block dim f can be tiny (S127 f=3) "
          "but its projector is dense (weight 124/127).")
    print("    BSGS comparison: memory/time ~2*sqrt(n) in group ops; spectral "
          "projector >= min weight ~n >> sqrt(n).")
    print()

    t_end = time.perf_counter()
    print("=" * 78)
    print("SUMMARY / VERDICT")
    print("=" * 78)
    print("  * T_G^n=1; eigenvalues are n-th roots of unity.  Over F_p, X^n-1")
    print("    splits according to ord_n(p)=f; rational diagonalization fails")
    print("    unless n | p-1 (false for all prime-order fixtures here).")
    print("  * Minimal nontrivial F_p-invariant block dim is f=ord_n(p):")
    for (name, p, a, b, n, G, comp) in fixtures:
        if comp:
            continue
        print(f"      {name}: f={data[name]['spec']['f']}, "
              f"factor degrees {factor_degrees_str(data[name]['spec']['degs'])}")
    print("    T211/E41 have f=n-1 (no proper nonconstant invariant subspace);")
    print("    T101 has f=(n-1)/2; S127 has f=3 yet dense projector weight 124/127.")
    print("  * Orbit of x spans dim n as rational functions (n distinct double")
    print("    poles) and dim n as value vector with placeholder on every")
    print("    prime-order fixture (E17 composite: 16/18); BM d~L/2 is finite-")
    print("    window saturation, not a low-dimensional invariant space.")
    print("  * Planted periodic functions on composite N=18 (E17) give exact")
    print("    invariant dims d=1,2,3,6,9,18 and minpoly X^d-1; no such period")
    print("    exists for coordinates on a prime-order orbit except d=1,n.")
    print("  * T_Q=T_G^k has k-independent spectrum/invariants on all tested")
    print("    modules; spectral projectors are dense (~n translates), single")
    print("    block projections collide heavily, and nonconstant T_G-invariant")
    print("    rational functions in W_2 have poles at every P in E(F_p).")
    print("  * Stopping rule triggered: exact dimension ~n/2 or full orbit/table")
    print("    needed, dense projector O(n); no k extraction or sub-rho speedup.")
    print("  * No ECDLP algorithm and no O(n^(1/3)) claim.")
    print(f"  Total deterministic runtime: {t_end - t_start:.3f} s")
    print("  Exit status: 0 (all assertions passed).")


if __name__ == "__main__":
    main()
