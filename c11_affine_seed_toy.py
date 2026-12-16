#!/usr/bin/env python3
"""
c11_affine_seed_toy.py

Deterministic exact-integer/rational toy investigation for C11-13:
"Derive a fully charged affine seed algorithm for the MachineFi lattice reduction".

What is implemented (all exact; no floating point in any decision):
  1. Normalization of rational (F,G,c) to integral lattice basis B=q0*F,
     integral positive-definite metric D=g0*G, and integral shift t=2*q0*c.
  2. Exact rational LLL (delta=3/4) on the coefficient Gram matrix.
  3. Zhang prefix-LLL/Voronoi construction of the parity list A(Lambda)
     (one shortest vector in every nonzero class of Lambda/2Lambda, plus negatives),
     using the scale cascade and 3^rank descent bound from zhang_tex/gaussian.tex.
  4. Exact affine seed CV query for shift t via the same prefix list and Voronoi
     descent (no bounding-box oracle).
  5. Proposed mod-3 coset Dijkstra from the seed, recovering all half-translates
     and all tied minimizers (bucketed by coefficient parity).
  6. Independent exact reference: sphere enumeration (Fincke-Pohst, exact Fractions)
     in a certified ball around the continuous minimum, returning every tied
     minimizer per parity and every shortest vector per mod-2 class.
  7. Full operation counters and proved-vs-empirical exponential-base ledger.

Tests ranks 2..8 with Euclidean, tie-rich/adversarial (B=2I, D_r roots / hex),
and nearly singular metrics, plus rank-4 rational normalization test.
No ECDLP, O(n^(1/3)), practical-attack, or leading-constant claim is made.
"""

import sys
import time
import math
import heapq
from fractions import Fraction
from array import array

T_START = time.time()
def sec():
    return time.time() - T_START

# ---------------------------------------------------------------------------
# exact rational / integer helpers
# ---------------------------------------------------------------------------

def floor_frac(x):
    return x.numerator // x.denominator

def ceil_frac(x):
    return -((-x.numerator) // x.denominator)

def round_frac(x):
    # nearest integer, ties toward +infinity: floor(x+1/2)
    return (2 * x.numerator + x.denominator) // (2 * x.denominator)

def ceil_sqrt_int(n):
    if n <= 0:
        return 0
    m = math.isqrt(n)
    if m * m < n:
        m += 1
    return m

def ceil_sqrt_frac(x):
    # x >= 0 Fraction; smallest integer m with m*m >= x
    if x <= 0:
        return 0
    num, den = x.numerator, x.denominator
    m = math.isqrt(num // den)
    while m * m * den < num:
        m += 1
    return m

def lcm(a, b):
    if a == 0 or b == 0:
        return 0
    return abs(a // math.gcd(a, b) * b)

def det_int(M):
    # exact determinant via Fraction elimination (small matrices)
    n = len(M)
    A = [[Fraction(x) for x in row] for row in M]
    det = Fraction(1)
    for i in range(n):
        piv = None
        for r in range(i, n):
            if A[r][i] != 0:
                piv = r
                break
        if piv is None:
            return 0
        if piv != i:
            A[i], A[piv] = A[piv], A[i]
            det = -det
        pv = A[i][i]
        det *= pv
        for r in range(i + 1, n):
            if A[r][i] != 0:
                fac = A[r][i] / pv
                for c in range(i, n):
                    A[r][c] -= fac * A[i][c]
    assert det.denominator == 1
    return det.numerator

def inv_frac(M):
    # Gauss-Jordan inverse over Fraction; returns (inverse, det)
    n = len(M)
    A = [[Fraction(M[i][j]) for j in range(n)] + [Fraction(1 if i == j else 0) for j in range(n)]
         for i in range(n)]
    det = Fraction(1)
    for i in range(n):
        piv = None
        for r in range(i, n):
            if A[r][i] != 0:
                piv = r
                break
        if piv is None:
            raise ValueError("singular matrix")
        if piv != i:
            A[i], A[piv] = A[piv], A[i]
            det = -det
        pv = A[i][i]
        det *= pv
        invpv = 1 / pv
        for c in range(2 * n):
            A[i][c] *= invpv
        for r in range(n):
            if r != i and A[r][i] != 0:
                fac = A[r][i]
                for c in range(2 * n):
                    A[r][c] -= fac * A[i][c]
    P = [row[n:] for row in A]
    return P, det

def mat_vec(M, v):
    return [sum(M[i][j] * v[j] for j in range(len(v))) for i in range(len(M))]

def mat_mul(A, B):
    n = len(A); m = len(B[0]); k = len(B)
    return [[sum(A[i][t] * B[t][j] for t in range(k)) for j in range(m)] for i in range(n)]

def transpose(A):
    return [list(row) for row in zip(*A)]

def cols_of(A):
    return [tuple(A[i][j] for i in range(len(A))) for j in range(len(A[0]))]

def dot(a, b):
    return sum(x * y for x, y in zip(a, b))

def inner_D(D, x, y):
    # x^T D y
    r = len(x)
    s = 0
    for i in range(r):
        xi = x[i]
        if xi:
            Di = D[i]
            s += xi * sum(Di[j] * y[j] for j in range(r))
    return s

def norm_D(D, x):
    return inner_D(D, x, x)

def D_times_vec(D, v):
    r = len(v)
    return tuple(sum(D[i][j] * v[j] for j in range(r)) for i in range(r))

def is_pos_def_integer(D):
    # Sylvester criterion via exact rational LDL / leading principal minors
    r = len(D)
    A = [[Fraction(x) for x in row] for row in D]
    for i in range(r):
        # pivot without row swaps for PD leading minors
        if A[i][i] <= 0:
            return False
        for j in range(i + 1, r):
            fac = A[j][i] / A[i][i]
            for k in range(i + 1, r):
                A[j][k] -= fac * A[i][k]
            A[j][i] = Fraction(0)
    return True

def max_bitlen_int_matrix(M):
    return max((abs(x).bit_length() for row in M for x in row), default=0)

def max_bitlen_vec(v):
    return max((abs(x).bit_length() for x in v), default=0)

# ---------------------------------------------------------------------------
# Normalization rational -> integral
# ---------------------------------------------------------------------------

def normalize_instance(F, G, c):
    """
    F,G,c are matrices/vectors of Fractions (or ints).
    q0 clears denominators of F/2 and c; B = q0 F integral, c'=q0 c integral.
    g0 clears denominators of G; D = g0 G integral.
    y = 2 q0 x = t + B z with t = 2 c' = 2 q0 c (even integral), z parity = half-translate.
    Returns B,D,t,q0,g0 and diagnostics.
    """
    r = len(F)
    F = [[Fraction(F[i][j]) for j in range(r)] for i in range(r)]
    G = [[Fraction(G[i][j]) for j in range(r)] for i in range(r)]
    c = [Fraction(x) for x in c]
    q0 = 1
    for i in range(r):
        for j in range(r):
            x = F[i][j] / 2
            q0 = lcm(q0, x.denominator)
    for x in c:
        q0 = lcm(q0, x.denominator)
    g0 = 1
    for i in range(r):
        for j in range(r):
            g0 = lcm(g0, G[i][j].denominator)
    B = [[int(q0 * F[i][j]) for j in range(r)] for i in range(r)]
    D = [[int(g0 * G[i][j]) for j in range(r)] for i in range(r)]
    cred = [int(q0 * x) for x in c]
    t = [2 * x for x in cred]
    # verify exact integrality
    for i in range(r):
        for j in range(r):
            assert Fraction(B[i][j], q0) == F[i][j]
            assert Fraction(D[i][j], g0) == G[i][j]
    for i in range(r):
        assert Fraction(cred[i], q0) == c[i]
    return B, D, t, q0, g0

# ---------------------------------------------------------------------------
# Exact LLL (delta=3/4) on integer coefficient Gram matrix
# ---------------------------------------------------------------------------

def gram_schmidt(H):
    r = len(H)
    mu = [[Fraction(0)] * r for _ in range(r)]
    hsq = [Fraction(0)] * r
    for i in range(r):
        for j in range(i):
            num = Fraction(H[i][j])
            for k in range(j):
                num -= mu[i][k] * mu[j][k] * hsq[k]
            mu[i][j] = num / hsq[j]
        val = Fraction(H[i][i])
        for j in range(i):
            val -= mu[i][j] * mu[i][j] * hsq[j]
        if val <= 0:
            raise ValueError("Gram not positive definite in GS")
        hsq[i] = val
    return mu, hsq

def lll_reduce(H, delta=Fraction(3, 4)):
    r = len(H)
    Hr = [row[:] for row in H]
    U = [[1 if i == j else 0 for j in range(r)] for i in range(r)]
    stats = {'loops': 0, 'size_red': 0, 'swaps': 0}

    def col_sub(M, k, j, q):
        for i in range(len(M)):
            M[i][k] -= q * M[i][j]

    def row_sub(M, k, j, q):
        for c in range(len(M[k])):
            M[k][c] -= q * M[j][c]

    def swap_cols(M, a, b):
        for i in range(len(M)):
            M[i][a], M[i][b] = M[i][b], M[i][a]

    def swap_rows(M, a, b):
        M[a], M[b] = M[b], M[a]

    k = 1
    while k < r:
        stats['loops'] += 1
        mu, hsq = gram_schmidt(Hr)
        # full backward size reduction of column k
        for j in range(k - 1, -1, -1):
            q = round_frac(mu[k][j])
            if q != 0:
                col_sub(Hr, k, j, q)
                row_sub(Hr, k, j, q)
                col_sub(U, k, j, q)
                stats['size_red'] += 1
        mu, hsq = gram_schmidt(Hr)
        if hsq[k] >= (delta - mu[k][k - 1] * mu[k][k - 1]) * hsq[k - 1]:
            k += 1
        else:
            swap_cols(Hr, k, k - 1)
            swap_rows(Hr, k, k - 1)
            swap_cols(U, k, k - 1)
            stats['swaps'] += 1
            k = max(k - 1, 1)

    # final cleanup: size reduce all columns in increasing column order, restart if changed
    changed = True
    while changed:
        changed = False
        mu, hsq = gram_schmidt(Hr)
        for i in range(1, r):
            for j in range(i - 1, -1, -1):
                q = round_frac(mu[i][j])
                if q != 0:
                    col_sub(Hr, i, j, q)
                    row_sub(Hr, i, j, q)
                    col_sub(U, i, j, q)
                    stats['size_red'] += 1
                    changed = True
                    mu, hsq = gram_schmidt(Hr)

    # verify reducedness, positivity, unimodularity, and the half-length property
    mu, hsq = gram_schmidt(Hr)
    for i in range(1, r):
        for j in range(i):
            assert abs(mu[i][j]) <= Fraction(1, 2)
        assert hsq[i] >= hsq[i - 1] / 2
    du = det_int(U)
    assert abs(du) == 1
    return Hr, U, mu, hsq, stats

# ---------------------------------------------------------------------------
# Prefix-LLL / Voronoi parity list construction (exact)
# ---------------------------------------------------------------------------

def norm_coeff(H, coeff):
    r = len(coeff)
    s = 0
    for i in range(r):
        ci = coeff[i]
        if ci:
            Hi = H[i]
            s += ci * sum(Hi[j] * coeff[j] for j in range(r))
    return s

def build_parity_list(B_cols, D, U, Hred, r):
    """
    Construct A(Lambda) = list of (one shortest vector in every nonzero class of
    Lambda/2Lambda and its negative) using Zhang's prefix-LLL recursion.

    Entries returned for full A_r:
      dict with 'u' (reduced coeff vector), 'z' (original coeff vector = U u),
      'amb' (ambient vector B z), 'norm2', 'g' where g[q]=<B_red e_q, amb>_D .
    Intermediate level lists use (u, g, norm2) entries for + and -.
    """
    assert r >= 1
    # reduced ambient basis columns: B_red = B * U
    bred = []
    for j in range(r):
        col = [0] * r
        for t in range(r):
            uj = U[t][j]
            if uj:
                Bt = B_cols[t]
                for i in range(r):
                    col[i] += uj * Bt[i]
        bred.append(tuple(col))

    # precompute D*bred_cols for inner products
    Dbred = [D_times_vec(D, b) for b in bred]

    # precompute full norm of each reduced basis column
    hdiag = [norm_coeff(Hred, tuple(1 if q == j else 0 for q in range(r))) for j in range(r)]

    level_stats = []
    # level 1: classes {(1,0,...)}; shortest +- b_1
    u1 = tuple(1 if q == 0 else 0 for q in range(r))
    g1 = tuple(dot(Dbred[q], bred[0]) for q in range(r))
    A_entries = [(u1, g1, hdiag[0]), (tuple(-x for x in u1), tuple(-x for x in g1), hdiag[0])]
    level_stats.append(dict(level=1, K=1, classes=1, queries=0, scales=0, descents=0,
                            checks=0, ties=0, list_size=len(A_entries)))

    H = Hred
    for i in range(2, r + 1):
        K = math.isqrt((1 << i) - 1)
        st = dict(level=i, K=K, classes=(1 << i) - 1, queries=0, scales=0,
                  descents=0, checks=0, ties=0, list_size=0)
        new_entries = []
        # precompute w vectors for lower parity patterns lazily via loop
        for eps in range(1, 1 << i):
            lastbit = (eps >> (i - 1)) & 1
            low = eps & ((1 << (i - 1)) - 1)
            # w = sum_{j<i-1} bit_j * b_j ; target coeff has low bits and k at i-1
            w_coeff = [0] * r
            for j in range(i - 1):
                if (low >> j) & 1:
                    w_coeff[j] = 1
            # target for each k: k*b_i + w
            best_nm = None
            best_coeff = None
            ties_here = 0
            for k in range(-K, K + 1):
                if (k & 1) != lastbit:
                    continue
                st['queries'] += 1
                coeff = w_coeff[:]
                coeff[i - 1] = k
                nm = norm_coeff(H, coeff)
                # start scale from Zhang's condition 2^j >= 2||t||+1
                root = ceil_sqrt_frac(Fraction(nm))
                jscale = 0
                while (1 << jscale) < 2 * root + 1:
                    jscale += 1
                cur = coeff[:]
                for s in range(jscale, -1, -1):
                    st['scales'] += 1
                    while True:
                        viol = None
                        thr = 1 << s
                        # scan current list (early exit on a violating vector)
                        for (u, g, nr) in A_entries:
                            st['checks'] += 1
                            # <y, a>_D where y = B_red cur ; g[q]=<B_red e_q, a>_D
                            ip = 0
                            for q in range(r):
                                cq = cur[q]
                                if cq:
                                    ip += cq * g[q]
                            if ip > thr * nr:
                                viol = (u, 1 << (s + 1))
                                break
                        if viol is None:
                            break
                        u, fac = viol
                        for q in range(r):
                            cur[q] -= fac * u[q]
                        st['descents'] += 1
                nm_final = norm_coeff(H, cur)
                if best_nm is None or nm_final < best_nm:
                    best_nm = nm_final
                    best_coeff = tuple(cur)
                    ties_here = 1
                elif nm_final == best_nm:
                    ties_here += 1
            st['ties'] += 1 if ties_here > 1 else 0
            # store + and - shortest vector for this class
            uplus = best_coeff
            uminus = tuple(-x for x in uplus)
            # ambient vector for uplus
            amb = [0] * r
            for j in range(i):
                uj = uplus[j]
                if uj:
                    bj = bred[j]
                    for q in range(r):
                        amb[q] += uj * bj[q]
            amb = tuple(amb)
            gplus = tuple(inner_D(D, bred[q], amb) for q in range(r))
            gminus = tuple(-x for x in gplus)
            new_entries.append((uplus, gplus, best_nm))
            new_entries.append((uminus, gminus, best_nm))
        A_entries = new_entries
        st['list_size'] = len(A_entries)
        level_stats.append(st)

    # Convert final A entries to original coefficient vectors z = U u and ambient vectors
    A_final = []
    for (u, g, nr) in A_entries:
        z = mat_vec(U, list(u))
        amb = [0] * r
        for t in range(r):
            zt = z[t]
            if zt:
                Bt = B_cols[t]
                for q in range(r):
                    amb[q] += zt * Bt[q]
        amb = tuple(amb)
        # verify norm agreement
        assert norm_coeff(Hred, u) == norm_D(D, amb)
        A_final.append(dict(u=u, z=tuple(z), amb=amb, norm2=nr, g=g))
    return A_final, level_stats, bred, Dbred

# ---------------------------------------------------------------------------
# Affine seed closest-vector query (Zhang Voronoi descent / scale cascade)
# ---------------------------------------------------------------------------

def cv_seed_descent(t_vec, H, b, tDt, A_edges, r):
    """
    Find z minimizing f(z)=||t + B z||_D^2 = z^T H z + 2 b^T z + tDt,
    using the parity list A_edges (each with z edge coeff, H a, norm_a).
    Returns (z_seed, min_norm2, stats).
    """
    stats = dict(scales=0, descents=0, checks=0)
    # precompute b_dot_a for each edge
    epre = []
    for e in A_edges:
        a = e['z']; Ha = e['Hz']
        bda = sum(b[q] * a[q] for q in range(r))
        epre.append((a, Ha, e['norm2'], bda))
    root = ceil_sqrt_frac(Fraction(tDt))
    jscale = 0
    while (1 << jscale) < 2 * root + 1:
        jscale += 1
    z = [0] * r
    for s in range(jscale, -1, -1):
        stats['scales'] += 1
        while True:
            viol = None
            two_s = 1 << s
            for (a, Ha, nr, bda) in epre:
                stats['checks'] += 1
                ip = bda
                for q in range(r):
                    zq = z[q]
                    if zq:
                        ip += zq * Ha[q]
                if 2 * ip > two_s * nr:
                    viol = (a, two_s)
                    break
            if viol is None:
                break
            a, fac = viol
            for q in range(r):
                z[q] -= fac * a[q]
            stats['descents'] += 1
    zt = tuple(z)
    # exact objective value
    val = tDt + 2 * sum(b[q] * zt[q] for q in range(r)) + sum(zt[q] * sum(H[q][j] * zt[j] for j in range(r)) for q in range(r))
    return zt, val, stats

# ---------------------------------------------------------------------------
# Exact reference: sphere enumeration around continuous minimum
# ---------------------------------------------------------------------------

def parity_candidate_bound(H, b, tDt, r):
    """
    For each coefficient parity a in {0,1}^r, find the best among the nearest
    parity-constrained integer vectors to the continuous minimizer z* = -H^{-1} b.
    Returns R2 = max_a (candidate objective), and candidate z per parity.
    Certified upper bound on every parity minimum.
    """
    Hinv, _ = inv_frac(H)
    zstar = [-sum(Hinv[i][j] * b[j] for j in range(r)) for i in range(r)]
    percoord = []
    for j in range(r):
        t = zstar[j]
        fl = floor_frac(t)
        # collect nearest integer of each parity (even/odd) with ties
        opts = {}
        for p in (0, 1):
            bestdist = None
            bestvals = []
            # search a generous neighborhood around floor(t)
            for k in range(fl - 4, fl + 6):
                if (k & 1) != p:
                    continue
                dist = abs(Fraction(k) - t)
                if bestdist is None or dist < bestdist:
                    bestdist = dist
                    bestvals = [k]
                elif dist == bestdist:
                    bestvals.append(k)
            opts[p] = bestvals
        percoord.append(opts)
    R2 = None
    cand = {}
    for a_int in range(1 << r):
        bits = [(a_int >> j) & 1 for j in range(r)]
        choices = [percoord[j][bits[j]] for j in range(r)]
        # cartesian product size <= 2^r (<=256 at r=8)
        bestval = None
        bestz = None
        for combo in _product_lists(choices):
            z = list(combo)
            val = tDt + 2 * sum(b[j] * z[j] for j in range(r)) + norm_coeff(H, z)
            if bestval is None or val < bestval:
                bestval = val
                bestz = tuple(z)
        # exact coordinate descent by +-2 (preserves parity); reduces R2 for
        # coupled / nearly singular metrics without changing exactness (any
        # valid parity vector gives a certified upper bound on that parity min).
        z = list(bestz)
        Hz = [sum(H[i][j] * z[j] for j in range(r)) for i in range(r)]
        val = bestval
        for _sweep in range(30):
            improved = False
            for j in range(r):
                Hjj = H[j][j]
                bj = b[j]
                best_d = 0
                best_newval = val
                for dz in (-2, 2):
                    newval = val + dz * (2 * Hz[j] + dz * Hjj) + 2 * bj * dz
                    if newval < best_newval:
                        best_newval = newval
                        best_d = dz
                if best_d != 0:
                    dz = best_d
                    z[j] += dz
                    for i in range(r):
                        Hz[i] += dz * H[i][j]
                    val = best_newval
                    improved = True
            if not improved:
                break
        bestval = val
        bestz = tuple(z)
        cand[a_int] = (bestval, bestz)
        if R2 is None or bestval > R2:
            R2 = bestval
    return R2, cand

def _product_lists(lists):
    if not lists:
        yield ()
        return
    first, rest = lists[0], lists[1:]
    for x in first:
        for tail in _product_lists(rest):
            yield (x,) + tail

def sphere_enumerate(Hred, mu, hsq, U, B_cols, D, t_vec, R2, r):
    """
    Exact Fincke-Pohst enumeration of all u in Z^r with
    ||t + B U u||_D^2 <= R2, using exact Fraction Gram-Schmidt on Hred.
    Returns list of (z_original, amb, norm2) for every lattice point in the ball.
    """
    Hinv, _ = inv_frac(Hred)
    # reduced basis columns bred = B U
    bred = []
    for j in range(r):
        col = [0] * r
        for t in range(r):
            uj = U[t][j]
            if uj:
                Bt = B_cols[t]
                for i in range(r):
                    col[i] += uj * Bt[i]
        bred.append(tuple(col))
    # b_red[j] = <bred_j, t>_D
    bred_db = [inner_D(D, bred[j], t_vec) for j in range(r)]
    tDt = norm_D(D, t_vec)
    # continuous minimizer u* = -Hred^{-1} b_red
    ustar = [-sum(Hinv[i][j] * bred_db[j] for j in range(r)) for i in range(r)]
    # constant c* = tDt - b_red^T Hinv b_red
    Hinv_b = [sum(Hinv[i][j] * bred_db[j] for j in range(r)) for i in range(r)]
    cstar = Fraction(tDt) - sum(Fraction(bred_db[i]) * Hinv_b[i] for i in range(r))
    budget0 = Fraction(R2) - cstar
    if budget0 < 0:
        return [], 0
    uvals = [0] * r
    out = []
    nodes = [0]

    def rec(i, acc):
        nodes[0] += 1
        if i < 0:
            # verify exact integer objective
            u = tuple(uvals)
            z = mat_vec(U, list(u))
            amb = [t_vec[q] + sum(B_cols[t][q] * z[t] for t in range(r)) for q in range(r)]
            nm = norm_D(D, amb)
            if nm <= R2:
                # cross-check with Fraction acc
                out.append((tuple(z), tuple(amb), nm))
            return
        # S_i = sum_{j>i} mu[j][i]*(u_j - u*_j)
        S = Fraction(0)
        for j in range(i + 1, r):
            S += mu[j][i] * (Fraction(uvals[j]) - ustar[j])
        center = ustar[i] - S
        rem = budget0 - acc
        if rem < 0:
            return
        val = rem / hsq[i]
        rad = ceil_sqrt_frac(val)
        fl = floor_frac(center)
        lo = fl - rad - 1
        hi = fl + rad + 1
        for ui in range(lo, hi + 1):
            q = Fraction(ui) - center
            term = hsq[i] * q * q
            if acc + term <= budget0:
                uvals[i] = ui
                rec(i - 1, acc + term)

    rec(r - 1, Fraction(0))
    return out, nodes[0]

def build_reference(H_orig, U, Hred, mu, hsq, B_cols, D, t_vec, r):
    """
    Exact reference for a fixed shift t_vec:
    returns parity minima dict:
      parity_int -> {'norm': min_norm2, 'zs': sorted list of z tuples achieving it}
    and diagnostics (R2, points, nodes).
    """
    # compute b_orig = B^T D t for original-coordinate continuous bound
    # Note parity_candidate_bound works in original coefficient space with H_orig.
    bt = [sum(B_cols[j][q] * sum(D[q][l] * t_vec[l] for l in range(r)) for q in range(r)) for j in range(r)]
    tDt = norm_D(D, t_vec)
    R2, cand = parity_candidate_bound(H_orig, bt, tDt, r)
    pts, nodes = sphere_enumerate(Hred, mu, hsq, U, B_cols, D, t_vec, R2, r)
    par = {}
    for z, amb, nm in pts:
        a_int = 0
        for j in range(r):
            if z[j] & 1:
                a_int |= (1 << j)
        if a_int not in par or nm < par[a_int]['norm']:
            par[a_int] = {'norm': nm, 'zs': [z]}
        elif nm == par[a_int]['norm']:
            par[a_int]['zs'].append(z)
    for a in par:
        par[a]['zs'] = sorted(set(par[a]['zs']))
    return par, dict(R2=R2, points=len(pts), nodes=nodes)

# ---------------------------------------------------------------------------
# Mod-3 coset Dijkstra
# ---------------------------------------------------------------------------

def make_transition_builder(r):
    pow3 = [1]
    for _ in range(r):
        pow3.append(pow3[-1] * 3)
    Ncos = pow3[r]
    cache = {}

    def build(a_mod3):
        key = tuple(a_mod3)
        if key in cache:
            return cache[key]
        t = [0]
        base = 1
        for i in range(r):
            delta = a_mod3[i]
            nt = []
            for h in range(3):
                nh = (h + delta) % 3
                off = nh * base
                nt.extend([off + x for x in t])
            t = nt
            base *= 3
        arr = array('H', t) if Ncos <= 65536 else array('I', t)
        cache[key] = arr
        return arr

    return Ncos, pow3, build

def coset_index(z, pow3, r):
    idx = 0
    for q in range(r):
        idx += (z[q] % 3) * pow3[q]
    return idx

def build_edges_for_metric(A_final, H, r):
    edges = []
    for e in A_final:
        z = e['z']
        Hz = tuple(sum(H[i][j] * z[j] for j in range(r)) for i in range(r))
        nr = sum(z[i] * Hz[i] for i in range(r))
        assert nr == e['norm2']
        edges.append(dict(z=z, Hz=Hz, norm2=nr))
    return edges

def run_dijkstra(r, H, b, tDt, edges, seed_z, seed_norm):
    Ncos, pow3, build_trans = make_transition_builder(r)
    trans_edges = []
    for e in edges:
        a = e['z']
        a3 = [x % 3 for x in a]
        const = e['norm2'] + 2 * sum(b[q] * a[q] for q in range(r))
        trans = build_trans(a3)
        trans_edges.append((a, e['Hz'], const, trans))
    best_norm = [None] * Ncos
    best_z = [None] * Ncos
    settled = bytearray(Ncos)
    stats = dict(nodes=Ncos, settled=0, relax=0, pushes=0, updates=0,
                 stale=0, dup_settled=0, dup_nonimprove=0,
                 relax_edges_scanned=0, max_pq=0)
    z0 = tuple(seed_z)
    c0 = coset_index(z0, pow3, r)
    best_norm[c0] = seed_norm
    best_z[c0] = z0
    pq = [(seed_norm, c0)]
    stats['pushes'] += 1
    # parity buckets collected when settled
    P = 1 << r
    bucket_norm = [None] * P
    bucket_zs = [[] for _ in range(P)]
    while pq:
        if len(pq) > stats['max_pq']:
            stats['max_pq'] = len(pq)
        nm, c = heapq.heappop(pq)
        if settled[c]:
            stats['stale'] += 1
            continue
        if best_norm[c] != nm:
            stats['stale'] += 1
            continue
        settled[c] = 1
        stats['settled'] += 1
        zc = best_z[c]
        # parity bucket
        ap = 0
        for q in range(r):
            if zc[q] & 1:
                ap |= (1 << q)
        if bucket_norm[ap] is None or nm < bucket_norm[ap]:
            bucket_norm[ap] = nm
            bucket_zs[ap] = [zc]
        elif nm == bucket_norm[ap]:
            bucket_zs[ap].append(zc)
        # relax all edges
        for (a, Hz, const, trans) in trans_edges:
            stats['relax'] += 1
            cn = trans[c]
            if settled[cn]:
                stats['dup_settled'] += 1
                continue
            delta = const
            for q in range(r):
                zq = zc[q]
                if zq:
                    delta += 2 * Hz[q] * zq
            nmn = nm + delta
            old = best_norm[cn]
            if old is None or nmn < old:
                best_norm[cn] = nmn
                best_z[cn] = tuple(zc[q] + a[q] for q in range(r))
                heapq.heappush(pq, (nmn, cn))
                stats['pushes'] += 1
                stats['updates'] += 1
            else:
                stats['dup_nonimprove'] += 1
    buckets = {}
    for ap in range(P):
        if bucket_norm[ap] is not None:
            buckets[ap] = (bucket_norm[ap], sorted(set(bucket_zs[ap])))
    return buckets, stats, best_norm, best_z, settled

# ---------------------------------------------------------------------------
# Case generation
# ---------------------------------------------------------------------------

def identity(r):
    return [[1 if i == j else 0 for j in range(r)] for i in range(r)]

def diag(vals):
    r = len(vals)
    return [[vals[i] if i == j else 0 for j in range(r)] for i in range(r)]

def dr_basis(r):
    # D_r = {x in Z^r : sum x even}, chain basis with all columns norm^2 = 2
    # b_i = e_i - e_{i+1} (i=0..r-2), b_{r-1} = e_{r-2} + e_{r-1}
    B = [[0] * r for _ in range(r)]
    for j in range(r - 1):
        B[j][j] = 1
        B[j + 1][j] = -1
    # last column e_{r-2}+e_{r-1}
    B[r - 2][r - 1] = 1
    B[r - 1][r - 1] = 1
    return B

def near_singular_block(N):
    return [[N, N], [N, N + 1]]

def make_direct_instance(r, kind):
    """Return (B,D,t_c) integral direct instance, or None."""
    if kind == 'Z':
        # unimodular Euclidean lattice, nontrivial affine coefficient shift e1
        t = [0] * r
        t[0] = 1
        return identity(r), identity(r), t
    if kind == '2I':
        # deep-hole/adversarial translation: 2I lattice, shift 5*ones.
        # Since 5 = 1 + 2*2, this has the same parity minima as shift ones
        # (2^r tied global minima, one in every parity class), while the far
        # target ||t||^2 = 25 r exercises the CV scale cascade / descent.
        B = diag([2] * r)
        t = [5] * r
        return B, identity(r), t
    if kind == 'Droot':
        if r == 2:
            # hexagonal A2 metric on Z^2 (Gram [[2,1],[1,2]]), t=e1
            return identity(2), [[2, 1], [1, 2]], [1, 0]
        B = dr_basis(r)
        t = [0] * r
        t[0] = 1  # odd-sum vector not in D_r: non-lattice affine coset
        return B, identity(r), t
    if kind == 'Near':
        N_by_r = {2: 49, 3: 25, 4: 16, 5: 9, 6: 9, 7: 9, 8: 4}
        N = N_by_r[r]
        B = diag([2] + [1] * (r - 1))
        D = [[0] * r for _ in range(r)]
        blk = near_singular_block(N)
        for i in range(2):
            for j in range(2):
                D[i][j] = blk[i][j]
        for i in range(2, r):
            D[i][i] = 1
        t = [0] * r
        t[0] = 1
        return B, D, t
    raise ValueError(kind)

# ---------------------------------------------------------------------------
# One full case evaluation
# ---------------------------------------------------------------------------

def evaluate_normalized_case(r, name, B, D, t_c):
    t_case = time.time()
    assert len(B) == r and len(D) == r and len(t_c) == r
    assert is_pos_def_integer(D)
    B_cols = cols_of(B)
    # H in original coefficient space
    DB = [[sum(D[i][k] * B[k][j] for k in range(r)) for j in range(r)] for i in range(r)]
    H_orig = [[sum(B_cols[i][k] * DB[k][j] for k in range(r)) for j in range(r)] for i in range(r)]
    # verify symmetry / PD
    Hred, U, mu, hsq, lll_stats = lll_reduce(H_orig)
    # build parity list via Zhang prefix-LLL/Voronoi
    A_final, level_stats, bred, Dbred = build_parity_list(B_cols, D, U, Hred, r)
    assert len(A_final) == 2 * ((1 << r) - 1)
    edges = build_edges_for_metric(A_final, H_orig, r)
    # bit lengths
    bits = dict(
        B=max_bitlen_int_matrix(B), D=max_bitlen_int_matrix(D),
        H=max_bitlen_int_matrix(H_orig), Hred=max_bitlen_int_matrix(Hred),
        U=max_bitlen_int_matrix(U), A_z=max(max_bitlen_vec(e['z']) for e in A_final),
        A_amb=max(max_bitlen_vec(e['amb']) for e in A_final),
        t_c=max_bitlen_vec(t_c),
    )
    # costs
    pref_tot = dict(queries=0, scales=0, descents=0, checks=0, ties=0)
    for st in level_stats:
        for k in ('queries', 'scales', 'descents', 'checks', 'ties'):
            pref_tot[k] += st[k]
    # reference and algorithms for both shifts
    shifts = [('h=0', [0] * r), ('h=c', list(t_c))]
    shift_results = []
    ref_h0 = None
    for sname, t_vec in shifts:
        # b = B^T D t ; tDt
        Dt = [sum(D[i][j] * t_vec[j] for j in range(r)) for i in range(r)]
        b = [sum(B_cols[j][k] * Dt[k] for k in range(r)) for j in range(r)]
        tDt = sum(t_vec[i] * Dt[i] for i in range(r))
        # exact reference
        ref_par, ref_diag = build_reference(H_orig, U, Hred, mu, hsq, B_cols, D, t_vec, r)
        if sname == 'h=0':
            ref_h0 = ref_par
        # seed
        if sname == 'h=0':
            seed_z = tuple([0] * r)
            seed_norm = 0
            seed_stats = dict(scales=0, descents=0, checks=0)
        else:
            seed_z, seed_norm, seed_stats = cv_seed_descent(t_vec, H_orig, b, tDt, edges, r)
        # Dijkstra
        buckets, dstats, best_norm, best_z, settled = run_dijkstra(r, H_orig, b, tDt, edges, seed_z, seed_norm)
        # verify against exact reference
        ref_buckets = {a: (d['norm'], d['zs']) for a, d in ref_par.items()}
        all_par = set(range(1 << r))
        missing_par = sorted(all_par - set(ref_buckets.keys()))
        # Note: reference ball includes all minimizers; every parity must appear
        # (for h=0 and any shift, each parity has finite minimizer with norm<=R2).
        dijk_par = set(buckets.keys())
        mism = []
        if missing_par:
            mism.append(('ref_missing_parities', missing_par[:4]))
        if dijk_par != all_par:
            mism.append(('dijk_parities', sorted(all_par - dijk_par)[:4]))
        ties_total = 0
        for a in sorted(all_par):
            if a not in ref_buckets or a not in buckets:
                continue
            rn, rzs = ref_buckets[a]
            dn, dzs = buckets[a]
            ties_total += len(rzs)
            if rn != dn:
                mism.append(('norm', a, rn, dn))
            elif sorted(rzs) != sorted(dzs):
                mism.append(('ties_set', a, len(rzs), len(dzs)))
        # verify 2V inequalities of every recovered tied minimizer against A
        # |<y, B a>| <= ||B a||^2 for all a in A ; y=t+B z
        twoV_viol = 0
        recovered_ties = 0
        for a, (dn, dzs) in buckets.items():
            for z in dzs:
                recovered_ties += 1
                for e in edges:
                    # <y,B a> = b·a + z·(H a)
                    a_z = e['z']; Ha = e['Hz']
                    ip = sum(b[q] * a_z[q] for q in range(r)) + sum(z[q] * Ha[q] for q in range(r))
                    if abs(ip) > e['norm2']:
                        twoV_viol += 1
        # verify uniqueness inequality for basis perturbations: ||y-3 B e_j||^2 > ||y||^2
        uniq_viol = 0
        for a, (dn, dzs) in buckets.items():
            for z in dzs:
                # y norm2 = dn
                for j in range(r):
                    # ||y - 3 B e_j||^2 = dn - 6 <y, B e_j> + 9 ||B e_j||^2
                    col = B_cols[j]
                    colD = D_times_vec(D, col)
                    y = [t_vec[q] + sum(B_cols[t][q] * z[t] for t in range(r)) for q in range(r)]
                    ip = dot(y, colD)
                    nr = dot(col, colD)
                    if dn - 6 * ip + 9 * nr <= dn:
                        uniq_viol += 1
        # check seed is exact global minimizer: seed_norm == min over ref parities
        global_min_ref = min(d['norm'] for d in ref_par.values())
        if seed_norm != global_min_ref:
            mism.append(('seed_not_global', seed_norm, global_min_ref))
        shift_results.append(dict(
            shift=sname, t_vec=t_vec, t_bitlen=max_bitlen_vec(t_vec),
            ref=dict(R2=ref_diag['R2'], points=ref_diag['points'], nodes=ref_diag['nodes'],
                     parities=len(ref_par), tied_total=sum(len(d['zs']) for d in ref_par.values()),
                     global_min=global_min_ref),
            seed=dict(z=seed_z, norm=seed_norm, **seed_stats),
            dijkstra=dstats,
            verify=dict(mismatches=len(mism), first_mismatch=mism[0] if mism else None,
                        tied_found=recovered_ties, ties_ref=sum(len(v[1]) for v in ref_buckets.values()),
                        twoV_viol=twoV_viol, uniq_viol=uniq_viol,
                        buckets=len(buckets)),
        ))
    # verify A(Lambda) shortest norms against the h=0 exact reference (A = parity minima for t=0)
    ref0 = ref_h0
    A_norms = {}
    for e in A_final:
        a_int = 0
        z = e['z']
        for j in range(r):
            if z[j] & 1:
                a_int |= (1 << j)
        if a_int == 0:
            # shouldn't happen for nonzero class; but sign doesn't change parity
            A_norms['bad_zero'] = True
        if a_int not in A_norms or e['norm2'] < A_norms[a_int]:
            A_norms[a_int] = e['norm2']
    A_ref_ok = True
    A_mism = []
    for a_int in range(1, 1 << r):
        rn = ref0[a_int]['norm']
        an = A_norms.get(a_int)
        if an != rn:
            A_ref_ok = False
            A_mism.append((a_int, rn, an))
    elapsed = time.time() - t_case
    return dict(name=name, rank=r, B=B, D=D, t_c=t_c, bits=bits,
                lll=lll_stats, prefix_levels=level_stats, prefix_stats=pref_tot,
                A_size=len(A_final), A_ref_ok=A_ref_ok, A_mism=A_mism[:3],
                shifts=shift_results, elapsed=elapsed)

# ---------------------------------------------------------------------------
# Rational normalization test case (rank 4)
# ---------------------------------------------------------------------------

def rational_case_rank4():
    # F = (1/2) * D4 chain basis ; G = (1/2) I_4 ; c = (1/4) e1
    # F/2 has denominator 4 -> q0=4 ; c denom 4 -> q0=4
    # B = q0 F = 2 * D4basis ; g0=2 -> D = I_4 ; t = 2*q0*c = 2 e1
    r = 4
    Bd = dr_basis(r)
    F = [[Fraction(Bd[i][j], 2) for j in range(r)] for i in range(r)]
    G = [[Fraction(1, 2) if i == j else Fraction(0) for j in range(r)] for i in range(r)]
    c = [Fraction(1, 4), Fraction(0), Fraction(0), Fraction(0)]
    B, D, t, q0, g0 = normalize_instance(F, G, c)
    assert q0 == 4 and g0 == 2
    assert B == [[2 * Bd[i][j] for j in range(r)] for i in range(r)]
    assert D == identity(r)
    assert t == [2, 0, 0, 0]
    return B, D, t, q0, g0

# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    print("=" * 88)
    print("c11_affine_seed_toy.py -- C11-13 affine seeds, parity Voronoi list and mod-3 Dijkstra")
    print("Exact integer/rational arithmetic; deterministic; no ECDLP/O(n^(1/3)) claim.")
    print("=" * 88)
    print(f"Runtime starts at t=0.00s\n")

    cases_plan = []
    for r in (2, 3, 4, 5, 6, 7, 8):
        kinds = ['Z', '2I', 'Droot', 'Near']
        if r == 8:
            # keep deterministic runtime comfortably < 2 min; all four categories still occur
            kinds = ['2I', 'Droot', 'Near']
        for kind in kinds:
            B, D, t = make_direct_instance(r, kind)
            cname = {
                'Z': f'r{r}_Z_unimod',
                '2I': f'r{r}_2I_deep',
                'Droot': f'r{r}_Droot_hex' if r == 2 else f'r{r}_Droot',
                'Near': f'r{r}_near_sing',
            }[kind]
            cases_plan.append((r, cname, B, D, t))
    # explicit rational normalization case at rank 4
    Br, Dr, tr, q0r, g0r = rational_case_rank4()
    cases_plan.append((4, 'r4_rational_norm', Br, Dr, tr))

    print("PART 1. Deterministic exact test battery")
    print("-" * 88)
    print("Float-free exact arithmetic; each case runs both h=0 and h=c shifts.")
    print("Reference: exact Fincke-Pohst sphere enumeration in certified radius R^2.")
    print("Methods: rational LLL -> Zhang prefix parity list A -> seed CV -> mod-3 Dijkstra.")
    print()

    results = []
    for (r, cname, B, D, t) in cases_plan:
        res = evaluate_normalized_case(r, cname, B, D, t)
        results.append(res)
        print(f"[CASE] {cname}  rank={r}  elapsed={res['elapsed']:.2f}s")
        print(f"  B rows={B}  D rows={D}  t_c={t}")
        print(f"  bitlen: B={res['bits']['B']} D={res['bits']['D']} H={res['bits']['H']} "
              f"Hred={res['bits']['Hred']} U={res['bits']['U']} A_z={res['bits']['A_z']} "
              f"A_amb={res['bits']['A_amb']} t_c={res['bits']['t_c']}")
        print(f"  LLL: loops={res['lll']['loops']} swaps={res['lll']['swaps']} "
              f"size_red={res['lll']['size_red']}; |A|={res['A_size']} A_ref_ok={res['A_ref_ok']}")
        print("  Prefix levels (level: classes queries scales descents checks ties list_size):")
        for st in res['prefix_levels']:
            print(f"    {st['level']}: {st['classes']:4d} {st['queries']:6d} {st['scales']:6d} "
                  f"{st['descents']:6d} {st['checks']:9d} {st['ties']:4d} {st['list_size']:4d}")
        ps = res['prefix_stats']
        print(f"  Prefix totals: queries={ps['queries']} scales={ps['scales']} "
              f"descents={ps['descents']} checks={ps['checks']} tie_classes={ps['ties']}")
        for sr in res['shifts']:
            sd = sr['seed']; dk = sr['dijkstra']; vf = sr['verify']; rf = sr['ref']
            print(f"  SHIFT {sr['shift']} t={sr['t_vec']} (bits={sr['t_bitlen']}):")
            print(f"    reference: R2={rf['R2']} points={rf['points']} enum_nodes={rf['nodes']} "
                  f"parities={rf['parities']} ties_ref={rf['tied_total']} global_min={rf['global_min']}")
            print(f"    seed: z={sd['z']} norm={sd['norm']} scales={sd['scales']} "
                  f"descents={sd['descents']} checks={sd['checks']}")
            print(f"    dijkstra: nodes={dk['nodes']} settled={dk['settled']} relax={dk['relax']} "
                  f"pushes={dk['pushes']} updates={dk['updates']} stale={dk['stale']} "
                  f"dup_settled={dk['dup_settled']} dup_nonimprove={dk['dup_nonimprove']} "
                  f"max_pq={dk['max_pq']}")
            print(f"    verify: mismatches={vf['mismatches']} tied_found={vf['tied_found']} "
                  f"ties_ref={vf['ties_ref']} twoV_viol={vf['twoV_viol']} uniq_viol={vf['uniq_viol']} "
                  f"buckets={vf['buckets']} first={vf['first_mismatch']}")
            if vf['mismatches'] or not res['A_ref_ok'] or vf['twoV_viol'] or vf['uniq_viol']:
                print("    *** VERIFICATION FAILURE ***")
        print()

    print("=" * 88)
    print("PART 2. Proved vs empirical exponential bases and full cost ledger")
    print("=" * 88)
    print("Symbols: r = lattice rank (r=2s in MachineFi Theorem 2(ii)).")
    print("Proved conditional (given A(Lambda) and one seed per shift h in {0,c}):")
    print("  Dijkstra nodes 3^r, edges |A|=2(2^r-1)<2^{r+1}.")
    print("  Relaxations < 2*3^r*2^r = 2*6^r; heap ops O(log 3^r)=O(r) comparisons;")
    print("  space O(3^r) coset records; output tied minimizers <= 2*3^r (one per coset/h);")
    print("  arithmetic on polynomial bit length => O(6^r * poly(L)) time, O(3^r * poly(L)) space.")
    print("  One seed CV query per shift h=c0: <= 3^r descents/scale * |A|<2^{r+1} scans")
    print("  * O(L) scales = O(6^r * poly(L)), still same base 6; h=0 seed is z=0.")
    print("Proved upper bound for building A(Lambda) from scratch by Zhang prefix-LLL/Voronoi:")
    print("  Q_i <= 2^i*(2^{i/2}+1) targets at prefix i; each target CV query in rank i-1")
    print("  uses <=3^{i-1} descents/scale * |A_{i-1}|<2^i entries/scan * O(L) scales.")
    print("  Total <= O(L * sum_i 2^i*2^{i/2}*3^{i-1}*2^i) = O(L * (6*2^{3/2})^r)")
    print("  = O(L * 16.970563^r) = O(L * 2^{4.084963 r}) > 6^r = 2^{2.584963 r}.")
    print("Empirical counts below are actual operations on deterministic small exact cases;")
    print("they are not a proof of a lower bound or of an asymptotic constant.")
    print()
    print("Per-rank empirical totals (sum over cases at that rank):")
    print("  rank cases prefix_queries prefix_descents prefix_checks dijkstra_relax dijkstra_pushes elapsed_s")
    by_rank = {}
    for res in results:
        r = res['rank']
        d = by_rank.setdefault(r, dict(cases=0, pq=0, pd=0, pc=0, dr=0, dp=0, el=0.0, prefix_bound=0.0))
        d['cases'] += 1
        d['pq'] += res['prefix_stats']['queries']
        d['pd'] += res['prefix_stats']['descents']
        d['pc'] += res['prefix_stats']['checks']
        for sr in res['shifts']:
            d['dr'] += sr['dijkstra']['relax']
            d['dp'] += sr['dijkstra']['pushes']
        d['el'] += res['elapsed']
    prev = None
    for r in sorted(by_rank):
        d = by_rank[r]
        # proved prefix bound log2 for this rank (without scales/constants): log2(6*2^1.5 * r)
        log2_pref_bound = r * (math.log2(6.0) + 1.5)
        log2_claim = r * math.log2(6.0)
        print(f"  {r:4d} {d['cases']:5d} {d['pq']:14d} {d['pd']:16d} {d['pc']:13d} "
              f"{d['dr']:14d} {d['dp']:15d} {d['el']:9.2f}")
        print(f"       proved: prefix_bound=2^{log2_pref_bound:.3f} > claimed 6^r=2^{log2_claim:.3f}; "
              f"conditional Dijkstra+seed=O*(6^r)=O*(2^{log2_claim:.3f}), space O*(3^r)=O*(2^{r*math.log2(3):.3f})")
        if prev is not None:
            dr = by_rank[prev]
            def avg_ratio(a, b, ca, cb):
                # ratio of per-case averages (case counts differ: rank4 has an
                # extra rational case, rank8 has 3 rather than 4 cases)
                if a <= 0 or b <= 0:
                    return "n/a"
                return f"{((a / ca) / (b / cb)):.3f}"
            print(f"       empirical per-case-avg ratio rank {r}/{prev}: "
                  f"prefix_queries={avg_ratio(d['pq'],dr['pq'],d['cases'],dr['cases'])} "
                  f"prefix_descents={avg_ratio(d['pd'],dr['pd'],d['cases'],dr['cases'])} "
                  f"prefix_checks={avg_ratio(d['pc'],dr['pc'],d['cases'],dr['cases'])} "
                  f"dijkstra_relax={avg_ratio(d['dr'],dr['dr'],d['cases'],dr['cases'])}")
        prev = r
    print()
    print("Totals:")
    tot_q = sum(res['prefix_stats']['queries'] for res in results)
    tot_d = sum(res['prefix_stats']['descents'] for res in results)
    tot_c = sum(res['prefix_stats']['checks'] for res in results)
    tot_relax = sum(sr['dijkstra']['relax'] for res in results for sr in res['shifts'])
    tot_settled = sum(sr['dijkstra']['settled'] for res in results for sr in res['shifts'])
    tot_ties = sum(sr['verify']['tied_found'] for res in results for sr in res['shifts'])
    tot_refpts = sum(sr['ref']['points'] for res in results for sr in res['shifts'])
    print(f"  cases={len(results)}  prefix_queries={tot_q}  prefix_descents={tot_d}  "
          f"prefix_checks={tot_c}")
    print(f"  dijkstra_settled={tot_settled}  dijkstra_relax={tot_relax}  "
          f"tied_minima_found={tot_ties}  reference_points={tot_refpts}")
    failures = 0
    for res in results:
        if not res['A_ref_ok']:
            failures += 1
        for sr in res['shifts']:
            if sr['verify']['mismatches'] or sr['verify']['twoV_viol'] or sr['verify']['uniq_viol']:
                failures += 1
    print(f"  verification failures={failures}")

    print()
    print("=" * 88)
    print("PART 3. Rational normalization test and stopping-rule verdict")
    print("=" * 88)
    print("Rational test F=(1/2)*D4_chain, G=(1/2)I4, c=(1/4)e1:")
    print("  q0=4 (clears F/2,c), g0=2 (clears G); normalized B=2*D4_chain, D=I4, t=2e1.")
    print("  Result row above verifies exact agreement of normalized algorithm/reference.")
    print()
    print("Stopping rule (C11-13):")
    print("  - Affine seeds share preprocessing: one LLL + one parity list A(Lambda) + prefix")
    print("    hierarchy + one global seed CV for h=c0 (+ known seed 0 for h=0) + mod-3")
    print("    Dijkstra per shift; no multiplicative per-translate full CVP cost.")
    print("  - Conditional on A(Lambda) and seed supplied, all 2*2^r half-translates and all")
    print("    tied minimizers are recovered with proved time O*(6^r) and space O*(3^r).")
    print("  - From scratch, the known Zhang prefix-LLL/Voronoi construction of A(Lambda) has")
    print("    proved upper bound O*(16.9706^r)=O*(2^{4.085 r}), which EXCEEDS the claimed")
    print("    6^r = 2^{2.585 r} budget, and no sharing theorem reducing it below 6^r is known.")
    print("  - Therefore STOP the unconditional fully-charged O*(6^{2s}) complexity claim.")
    print("    Algebraic coset-collapse validity and mod-3 uniqueness are unaffected.")
    print("  - No O(n^(1/3)), practical ECDLP, or leading-constant claim is made.")
    print()
    print("=" * 88)
    print(f"ALL DONE. Deterministic total runtime: {sec():.2f}s")
    print("=" * 88)

if __name__ == '__main__':
    main()
