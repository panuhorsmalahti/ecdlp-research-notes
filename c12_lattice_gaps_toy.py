#!/usr/bin/env python3
"""
c12_lattice_gaps_toy.py

Deterministic exact-integer/rational toy investigation for C12-21:
"Galactic -- exploit gaps between successive lattice minima" (MachineFi affine
seed / parity Voronoi preprocessing).

What is implemented (all decisions exact, no floating point):
  1. Exact rational LLL (delta=3/4), Zhang prefix-LLL/Voronoi parity list
     A(Lambda) and mod-3 coset Dijkstra (the C11-13 baseline).
  2. Certified gap test for a primitive rank-k short-vector sublattice split
     H_red = [[A,C],[C^T,E]], Schur complement S = E - C^T A^{-1} C,
     T_q = q^2/4 * sum GS(A) (q=2), exact lower bound on lambda_1(S)^2 via
     exact LLL of the cleared-denominator projected Gram matrix.
  3. Projection/lifting algorithm: projected parity problem on the Schur
     complement (recursively split if another certified gap exists, otherwise
     solved by a lower-rank prefix/Voronoi+dijkstra leaf); for every projected
     parity class enumerate all y with O(y) <= O_min + alpha*T_q (exact
     Fincke-Pohst), then lift each candidate by exact enumeration of inner
     coset minimisers over x = a_S + 2u within the Babai covering bound.
  4. Independent exhaustive reference (Fincke-Pohst sphere enumeration in a
     certified radius) returning every parity minimum and every tied minimiser.
  5. Full operation ledger: gap certification LLLs, basis changes, projected
     classes, candidate/lifting checks, inner enumeration, leaf prefix
     recursion and Dijkstra heaps, comparison with full-rank C11-13 prefix
     Voronoi bound (6*2^{3/2})^r > 6^r.

Tests ranks 2,4,6,8 on block-diagonal clear gaps, sheared clear gaps, actual
small Hexagon window lattices (gap and generic), nearly-equal/no-gap diagonal,
tie-rich Z^r, plus one rank-4 rational-shift adversarial coset where lifting
only projected minimisers misses the true winner.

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
    return (2 * x.numerator + x.denominator) // (2 * x.denominator)

def ceil_sqrt_int(n):
    if n <= 0:
        return 0
    m = math.isqrt(n)
    if m * m < n:
        m += 1
    return m

def ceil_sqrt_frac(x):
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

def transpose(A):
    return [list(row) for row in zip(*A)]

def cols_of(A):
    return [tuple(A[i][j] for i in range(len(A))) for j in range(len(A[0]))]

def dot(a, b):
    return sum(x * y for x, y in zip(a, b))

def inner_D(D, x, y):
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

def max_bitlen_int_matrix(M):
    return max((abs(x).bit_length() for row in M for x in row), default=0)

def max_bitlen_vec(v):
    return max((abs(x).bit_length() for x in v), default=0)

def mat_key(M):
    return tuple(tuple(x for x in row) for row in M)

def identity(r):
    return [[1 if i == j else 0 for j in range(r)] for i in range(r)]

def diag(vals):
    r = len(vals)
    return [[vals[i] if i == j else 0 for j in range(r)] for i in range(r)]

def block_diag(blocks):
    n = sum(len(b) for b in blocks)
    M = [[0] * n for _ in range(n)]
    off = 0
    for b in blocks:
        k = len(b)
        for i in range(k):
            for j in range(k):
                M[off + i][off + j] = b[i][j]
        off += k
    return M

# ---------------------------------------------------------------------------
# exact LLL (delta=3/4) on integer coefficient Gram matrix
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

    mu, hsq = gram_schmidt(Hr)
    for i in range(1, r):
        for j in range(i):
            assert abs(mu[i][j]) <= Fraction(1, 2)
        assert hsq[i] >= hsq[i - 1] / 2
    assert abs(det_int(U)) == 1
    return Hr, U, mu, hsq, stats

LLL_CACHE = {}

def get_lll(H):
    key = mat_key(H)
    if key in LLL_CACHE:
        return LLL_CACHE[key]
    Hr, U, mu, hsq, stats = lll_reduce(H)
    Uinv = inv_frac(U)[0]
    Uinv_int = [[int(x) for x in row] for row in Uinv]
    for row in Uinv:
        for x in row:
            assert x.denominator == 1
    d = dict(Hred=Hr, U=U, Uinv=Uinv_int, mu=mu, hsq=hsq, stats=stats, r=len(H))
    d['UinvT'] = transpose(Uinv_int)
    LLL_CACHE[key] = d
    return d

# ---------------------------------------------------------------------------
# Prefix-LLL / Voronoi parity list A(Lambda) (exact, C11-13 baseline)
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
    Dbred = [D_times_vec(D, b) for b in bred]
    hdiag = [norm_coeff(Hred, tuple(1 if q == j else 0 for q in range(r))) for j in range(r)]

    level_stats = []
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
        for eps in range(1, 1 << i):
            lastbit = (eps >> (i - 1)) & 1
            low = eps & ((1 << (i - 1)) - 1)
            w_coeff = [0] * r
            for j in range(i - 1):
                if (low >> j) & 1:
                    w_coeff[j] = 1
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
                        for (u, g, nr) in A_entries:
                            st['checks'] += 1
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
            uplus = best_coeff
            uminus = tuple(-x for x in uplus)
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
        assert norm_coeff(Hred, u) == norm_D(D, amb)
        A_final.append(dict(u=u, z=tuple(z), amb=amb, norm2=nr, g=g))
    return A_final, level_stats, bred, Dbred

def build_transition(r, a_mod3, Ncos):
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
    return array('H', t) if Ncos <= 65536 else array('I', t)

LEAF_CACHE = {}

def get_leaf_data(H):
    key = mat_key(H)
    if key in LEAF_CACHE:
        return LEAF_CACHE[key]
    r = len(H)
    lll = get_lll(H)
    Hred, U, mu, hsq = lll['Hred'], lll['U'], lll['mu'], lll['hsq']
    B_cols = [tuple(1 if i == j else 0 for i in range(r)) for j in range(r)]
    A_final, level_stats, bred, Dbred = build_parity_list(B_cols, H, U, Hred, r)
    assert len(A_final) == 2 * ((1 << r) - 1)
    pref_tot = dict(queries=0, scales=0, descents=0, checks=0, ties=0, levels=len(level_stats))
    for st in level_stats:
        for k in ('queries', 'scales', 'descents', 'checks', 'ties'):
            pref_tot[k] += st[k]
    full_edges = []
    for e in A_final:
        z = e['z']
        Hz = tuple(sum(H[i][j] * z[j] for j in range(r)) for i in range(r))
        nr = sum(z[i] * Hz[i] for i in range(r))
        assert nr == e['norm2']
        full_edges.append(dict(z=z, Hz=Hz, norm2=nr))
    Ncos = 3 ** r
    pos_edges = []
    # entries are appended in +/- pairs for each mod-2 class
    for idx in range(0, len(A_final), 2):
        ep = full_edges[idx]
        em = full_edges[idx + 1]
        assert ep['norm2'] == em['norm2']
        assert tuple(-x for x in ep['z']) == em['z']
        z = ep['z']; Hz = ep['Hz']; nr = ep['norm2']
        tp = build_transition(r, [x % 3 for x in z], Ncos)
        tm = build_transition(r, [(-x) % 3 for x in z], Ncos)
        pos_edges.append(dict(z=z, Hz=Hz, norm2=nr, trans_plus=tp, trans_minus=tm))
    d = dict(H=H, r=r, lll=lll, A_final=A_final, level_stats=level_stats,
             pref_tot=pref_tot, full_edges=full_edges, pos_edges=pos_edges,
             Ncos=Ncos, trans_entries=2 * len(pos_edges) * Ncos,
             A_z_bit=max((max_bitlen_vec(e['z']) for e in A_final), default=0))
    LEAF_CACHE[key] = d
    return d

# ---------------------------------------------------------------------------
# Affine seed CV query (Zhang descent) and mod-3 Dijkstra (optimised +/- edges)
# ---------------------------------------------------------------------------

def cv_seed_descent(H, b, tDt, A_edges, r):
    stats = dict(scales=0, descents=0, checks=0)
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
    val = tDt + 2 * sum(b[q] * zt[q] for q in range(r)) + norm_coeff(H, zt)
    return zt, val, stats

def parity_int(vec):
    a = 0
    for j, x in enumerate(vec):
        if x & 1:
            a |= (1 << j)
    return a

def run_dijkstra_opt(r, H, b, tDt, pos_edges, Ncos, seed_z, seed_norm):
    pow3 = [1]
    for _ in range(r):
        pow3.append(pow3[-1] * 3)
    best_norm = [None] * Ncos
    best_z = [None] * Ncos
    settled = bytearray(Ncos)
    stats = dict(nodes=Ncos, settled=0, relax=0, pushes=0, updates=0,
                 stale=0, dup_settled=0, dup_nonimprove=0, max_pq=0)
    # precompute plus constants for this shift
    pdata = []
    for e in pos_edges:
        z = e['z']; Hz = e['Hz']; nr = e['norm2']
        bdot = sum(b[q] * z[q] for q in range(r))
        const_plus = nr + 2 * bdot
        pdata.append((z, Hz, nr, const_plus, e['trans_plus'], e['trans_minus']))
    c0 = 0
    for q in range(r):
        c0 += (seed_z[q] % 3) * pow3[q]
    best_norm[c0] = seed_norm
    best_z[c0] = tuple(seed_z)
    pq = [(seed_norm, c0)]
    stats['pushes'] += 1
    P = 1 << r
    bucket_norm = [None] * P
    bucket_zs = [[] for _ in range(P)]
    rng = range(r)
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
        ap = parity_int(zc)
        if bucket_norm[ap] is None or nm < bucket_norm[ap]:
            bucket_norm[ap] = nm
            bucket_zs[ap] = [zc]
        elif nm == bucket_norm[ap]:
            bucket_zs[ap].append(zc)
        for (a, Hz, nr, const_plus, tp, tm) in pdata:
            stats['relax'] += 2
            dplus = const_plus
            for q in rng:
                zq = zc[q]
                if zq:
                    dplus += 2 * Hz[q] * zq
            dminus = 2 * nr - dplus
            # plus edge: zc + a
            cn = tp[c]
            if settled[cn]:
                stats['dup_settled'] += 1
            else:
                nmn = nm + dplus
                old = best_norm[cn]
                if old is None or nmn < old:
                    best_norm[cn] = nmn
                    best_z[cn] = tuple(zc[q] + a[q] for q in rng)
                    heapq.heappush(pq, (nmn, cn))
                    stats['pushes'] += 1
                    stats['updates'] += 1
                else:
                    stats['dup_nonimprove'] += 1
            # minus edge: zc - a
            cn = tm[c]
            if settled[cn]:
                stats['dup_settled'] += 1
            else:
                nmn = nm + dminus
                old = best_norm[cn]
                if old is None or nmn < old:
                    best_norm[cn] = nmn
                    best_z[cn] = tuple(zc[q] - a[q] for q in rng)
                    heapq.heappush(pq, (nmn, cn))
                    stats['pushes'] += 1
                    stats['updates'] += 1
                else:
                    stats['dup_nonimprove'] += 1
    buckets = {}
    for ap in range(P):
        if bucket_norm[ap] is not None:
            buckets[ap] = (bucket_norm[ap], sorted(set(bucket_zs[ap])))
    return buckets, stats

def new_shift_stats():
    return dict(
        seed_scales=0, seed_descents=0, seed_checks=0,
        dijk_nodes=0, dijk_settled=0, dijk_relax=0, dijk_pushes=0,
        dijk_updates=0, dijk_stale=0, dijk_dup_settled=0,
        dijk_dup_nonimprove=0, dijk_max_pq=0,
        split_exec_nodes=0, proj_classes=0, proj_enum_nodes=0,
        proj_candidates=0, proj_min_ties=0, near_candidates=0,
        lift_checks=0, inner_enum_nodes=0, inner_points=0,
        winner_fail_classes=0, tie_miss_classes=0, near_used_classes=0,
        max_candidates_per_class=0,
    )

def add_shift_stats(dst, src):
    for k in dst:
        dst[k] += src.get(k, 0)

def quad_H(H, b, tDt, u):
    r = len(u)
    val = tDt
    for i in range(r):
        ui = u[i]
        if ui:
            val += 2 * b[i] * ui
            Hi = H[i]
            val += ui * sum(Hi[j] * u[j] for j in range(r))
    return val

def run_leaf(leaf_data, H, b, tDt):
    r = leaf_data['r']
    st = new_shift_stats()
    if all(x == 0 for x in b):
        seed_z = tuple([0] * r)
        seed_norm = tDt
        seed_stats = dict(scales=0, descents=0, checks=0)
    else:
        seed_z, seed_norm, seed_stats = cv_seed_descent(H, b, tDt, leaf_data['full_edges'], r)
    buckets, dstats = run_dijkstra_opt(r, H, b, tDt, leaf_data['pos_edges'],
                                       leaf_data['Ncos'], seed_z, seed_norm)
    st['seed_scales'] = seed_stats['scales']
    st['seed_descents'] = seed_stats['descents']
    st['seed_checks'] = seed_stats['checks']
    st['dijk_nodes'] = dstats['nodes']
    st['dijk_settled'] = dstats['settled']
    st['dijk_relax'] = dstats['relax']
    st['dijk_pushes'] = dstats['pushes']
    st['dijk_updates'] = dstats['updates']
    st['dijk_stale'] = dstats['stale']
    st['dijk_dup_settled'] = dstats['dup_settled']
    st['dijk_dup_nonimprove'] = dstats['dup_nonimprove']
    st['dijk_max_pq'] = dstats['max_pq']
    return buckets, st

# ---------------------------------------------------------------------------
# Exact Fincke-Pohst enumeration around a rational center
# ---------------------------------------------------------------------------

def enum_centered(Hred, mu, hsq, center, bound):
    """
    Enumerate all integer u in Z^d with
        (u-center)^T Hred (u-center) <= bound
    where Hred's Gram-Schmidt data is (mu, hsq).  Exact Fractions.
    Returns (list of tuples u, node_count).
    """
    d = len(Hred)
    if bound < 0:
        return [], 0
    uvals = [0] * d
    out = []
    nodes = [0]

    def rec(i, acc):
        nodes[0] += 1
        if i < 0:
            out.append(tuple(uvals))
            return
        S = Fraction(0)
        for j in range(i + 1, d):
            S += mu[j][i] * (Fraction(uvals[j]) - center[j])
        c = center[i] - S
        rem = bound - acc
        if rem < 0:
            return
        val = rem / hsq[i]
        rad = ceil_sqrt_frac(val)
        fl = floor_frac(c)
        lo = fl - rad - 1
        hi = fl + rad + 2
        for ui in range(lo, hi):
            q = Fraction(ui) - c
            term = hsq[i] * q * q
            if acc + term <= bound:
                uvals[i] = ui
                rec(i - 1, acc + term)

    rec(d - 1, Fraction(0))
    return out, nodes[0]

# ---------------------------------------------------------------------------
# Certified gap plan and projection/lifting execution
# ---------------------------------------------------------------------------

GAP_FACTOR = 4   # certified condition: Lproj > GAP_FACTOR * max(Uk, T_q)

def schur_data(Hred, k):
    r = len(Hred)
    m = r - k
    A = [[Fraction(Hred[i][j]) for j in range(k)] for i in range(k)]
    C = [[Fraction(Hred[i][k + j]) for j in range(m)] for i in range(k)]
    E = [[Fraction(Hred[k + i][k + j]) for j in range(m)] for i in range(m)]
    Ainv = inv_frac(A)[0]
    # C^T Ainv C (m x m)
    CA = [[sum(C[a][i] * Ainv[a][b] for a in range(k)) for b in range(k)] for i in range(m)]
    S = [[E[i][j] - sum(CA[i][b] * C[b][j] for b in range(k)) for j in range(m)]
         for i in range(m)]
    return A, C, E, Ainv, S

def zero_preproc():
    return dict(
        plan_lll_calls=0, plan_lll_loops=0, plan_lll_swaps=0, plan_lll_size_red=0,
        gap_tests=0, gap_lll_calls=0, gap_lll_loops=0, gap_lll_swaps=0,
        gap_lll_size_red=0, splits=0, height=0, leaf_count=0,
        leaf_ranks=[], leaf_A_sizes=[], leaf_levels=0,
        pref_queries=0, pref_scales=0, pref_descents=0, pref_checks=0, pref_ties=0,
        trans_entries=0,
    )

def add_preproc(dst, src):
    for k in ('plan_lll_calls', 'plan_lll_loops', 'plan_lll_swaps', 'plan_lll_size_red',
              'gap_tests', 'gap_lll_calls', 'gap_lll_loops', 'gap_lll_swaps',
              'gap_lll_size_red', 'splits', 'leaf_count', 'leaf_levels',
              'pref_queries', 'pref_scales', 'pref_descents', 'pref_checks',
              'pref_ties', 'trans_entries'):
        dst[k] += src.get(k, 0)
    dst['leaf_ranks'] = dst.get('leaf_ranks', []) + list(src.get('leaf_ranks', []))
    dst['leaf_A_sizes'] = dst.get('leaf_A_sizes', []) + list(src.get('leaf_A_sizes', []))

PLAN_CACHE = {}

def build_plan(H, depth=0):
    key = mat_key(H)
    # cache by H only (gap threshold fixed; plan independent of shift)
    if key in PLAN_CACHE and depth == 0:
        return PLAN_CACHE[key]
    r = len(H)
    lll = get_lll(H)
    Hred = lll['Hred']; U = lll['U']; mu = lll['mu']; hsq = lll['hsq']
    pre = zero_preproc()
    pre['plan_lll_calls'] = 1
    pre['plan_lll_loops'] = lll['stats']['loops']
    pre['plan_lll_swaps'] = lll['stats']['swaps']
    pre['plan_lll_size_red'] = lll['stats']['size_red']
    gap_records = []
    best = None
    if r >= 2:
        for k in range(1, r):
            A, C, E, Ainv, S = schur_data(Hred, k)
            L = 1
            for row in S:
                for x in row:
                    L = lcm(L, Fraction(x).denominator)
            S0 = [[int(Fraction(S[i][j]) * L) for j in range(r - k)] for i in range(r - k)]
            slll = get_lll(S0)
            pre['gap_tests'] += 1
            pre['gap_lll_calls'] += 1
            pre['gap_lll_loops'] += slll['stats']['loops']
            pre['gap_lll_swaps'] += slll['stats']['swaps']
            pre['gap_lll_size_red'] += slll['stats']['size_red']
            Lproj = min(slll['hsq']) / L
            Uk = max(Fraction(Hred[i][i]) for i in range(k))
            T2 = sum(hsq[:k])   # q=2: T_q = q^2/4 * sum hsq_A = sum hsq_A
            ratio = Lproj / max(Uk, T2)
            passes = (Lproj > GAP_FACTOR * Uk) and (Lproj > GAP_FACTOR * T2)
            rec = dict(k=k, Lproj=Lproj, Uk=Uk, T2=T2, ratio=ratio,
                       genuine=(Lproj > Uk), passes=passes)
            gap_records.append(rec)
            if passes and (best is None or ratio > best['ratio']):
                best = dict(rec=rec, k=k, A=A, C=C, E=E, Ainv=Ainv, S=S, L=L, S0=S0)
    if best is None:
        leaf_data = get_leaf_data(H)
        pt = leaf_data['pref_tot']
        pre['leaf_count'] = 1
        pre['leaf_ranks'] = [r]
        pre['leaf_A_sizes'] = [len(leaf_data['A_final'])]
        pre['leaf_levels'] = pt['levels']
        pre['pref_queries'] = pt['queries']
        pre['pref_scales'] = pt['scales']
        pre['pref_descents'] = pt['descents']
        pre['pref_checks'] = pt['checks']
        pre['pref_ties'] = pt['ties']
        pre['trans_entries'] = leaf_data['trans_entries']
        plan = dict(kind='leaf', r=r, H=H, lll=lll, leaf_data=leaf_data,
                    preproc=pre, gap_records=gap_records, depth=depth, height=0,
                    best_gap_ratio=max((g['ratio'] for g in gap_records), default=Fraction(0)),
                    raw_strict_gaps=sum(1 for g in gap_records if g['genuine']))
        if depth == 0:
            PLAN_CACHE[key] = plan
        return plan
    # split plan
    k = best['k']; m = r - k
    A = best['A']; C = best['C']; E = best['E']; Ainv = best['Ainv']
    S = best['S']; L = best['L']; S0 = best['S0']
    g = 0
    for row in S0:
        for x in row:
            g = math.gcd(g, abs(int(x)))
    assert g > 0
    # H_p = (L/g) * S is integral primitive; same positive scaling for b_p
    alpha = Fraction(L, g)
    H_p = [[int(x) // g for x in row] for row in S0]
    H_p_inv = inv_frac(H_p)[0]
    child = build_plan(H_p, depth + 1)
    add_preproc(pre, child['preproc'])
    pre['splits'] += 1
    pre['height'] = 1 + child['height']
    plan = dict(kind='split', r=r, H=H, lll=lll, k=k, m=m,
                A=A, C=C, E=E, Ainv=Ainv, S=S, L=L, S0=S0,
                alpha=alpha, H_p=H_p, H_p_inv=H_p_inv, T2=best['rec']['T2'],
                ratio=best['rec']['ratio'], Lproj=best['rec']['Lproj'],
                Uk=best['rec']['Uk'], child=child, preproc=pre,
                gap_records=gap_records, depth=depth,
                height=1 + child['height'],
                best_gap_ratio=best['rec']['ratio'],
                raw_strict_gaps=sum(1 for g in gap_records if g['genuine']))
    if depth == 0:
        PLAN_CACHE[key] = plan
    return plan

def plan_summary(plan, indent='    '):
    lines = []
    if plan['kind'] == 'leaf':
        p = plan['preproc']
        lines.append(f"{indent}leaf rank={plan['r']} |A|={plan['leaf_data']['A_final'].__len__()} "
                     f"prefix(q/scl/desc/chk/ties)={p['pref_queries']}/{p['pref_scales']}/"
                     f"{p['pref_descents']}/{p['pref_checks']}/{p['pref_ties']} "
                     f"best_gap_ratio={float(plan['best_gap_ratio']):.3f} "
                     f"raw_strict={plan['raw_strict_gaps']}/{len(plan['gap_records'])}")
    else:
        lines.append(f"{indent}split k={plan['k']} m={plan['m']} "
                     f"Lproj={float(plan['Lproj']):.4g} Uk={float(plan['Uk']):.4g} "
                     f"T2={float(plan['T2']):.4g} cert_ratio={float(plan['ratio']):.3f} "
                     f"alpha={plan['alpha']} H_p={plan['H_p']}")
        lines.extend(plan_summary(plan['child'], indent + '  '))
    return lines

def run_plan(plan, H, b, tDt):
    """
    Solve all 2^r parity classes of Q(u)=u^T H u+2b^T u+tDt in the input
    coordinates of plan/H.  Returns (result dict, per-shift stats, diagnostics)
    where result[parity_int] = (min_value, sorted list of tied coefficient tuples).
    """
    r = plan['r']
    if plan['kind'] == 'leaf':
        res, st = run_leaf(plan['leaf_data'], H, b, tDt)
        return res, st, dict(kind='leaf')
    k = plan['k']; m = plan['m']
    lll = plan['lll']; Hred = lll['Hred']; U = lll['U']; Uinv = lll['Uinv']
    mu = lll['mu']; hsq = lll['hsq']
    # reduced linear term b_red = U^T b
    b_red = [sum(U[i][j] * b[i] for i in range(r)) for j in range(r)]
    bS = b_red[:k]
    bT = b_red[k:]
    C = plan['C']; Ainv = plan['Ainv']; A = plan['A']; alpha = plan['alpha']
    H_p = plan['H_p']; H_p_inv = plan['H_p_inv']
    # tilde_b = b_T - C^T Ainv b_S
    Ainv_bS = [sum(Ainv[i][j] * bS[j] for j in range(k)) for i in range(k)]
    tilde_b = [bT[i] - sum(C[a][i] * Ainv_bS[a] for a in range(k)) for i in range(m)]
    b_p = [alpha * x for x in tilde_b]
    tDt_p = sum(b_p[i] * sum(H_p_inv[i][j] * b_p[j] for j in range(m)) for i in range(m))
    child = plan['child']
    proj_res, st, child_diag = run_plan(child, H_p, b_p, tDt_p)
    T_scaled = alpha * plan['T2']
    # child top LLL data for candidate enumeration in child's reduced coordinates
    clll = child['lll']
    Hred_c = clll['Hred']; U_c = clll['U']; Uinv_c = clll['Uinv']
    mu_c = clll['mu']; hsq_c = clll['hsq']
    m_c = m
    b_w = [sum(U_c[i][j] * b_p[i] for i in range(m_c)) for j in range(m_c)]
    Hred_c_inv = inv_frac(Hred_c)[0]
    w_c = [-sum(Hred_c_inv[i][j] * b_w[j] for j in range(m_c)) for i in range(m_c)]
    # inner data
    muA = [row[:k] for row in mu[:k]]
    hsqA = hsq[:k]
    rho_bound = sum(hsqA) / 4   # (1/4) sum hsq_A = T_2 / 4
    # accumulators
    own_proj_classes = 0
    own_proj_enum_nodes = 0
    own_proj_candidates = 0
    own_proj_min_ties = 0
    own_near_candidates = 0
    own_lift_checks = 0
    own_inner_nodes = 0
    own_inner_points = 0
    own_winner_fail = 0
    own_tie_miss = 0
    own_near_used = 0
    own_max_cand = 0
    examples = []
    reduced_results = {}
    # precompute projected parity -> child tie sets
    for ap in range(1 << m_c):
        if ap not in proj_res:
            raise RuntimeError("projected parity class missing")
        O_min, ties_y = proj_res[ap]
        ties_y = [tuple(y) for y in ties_y]
        tie_set = set(ties_y)
        R2 = O_min + T_scaled
        # parity transform ap (y coords) -> w parity (child reduced coords)
        ap_bits = [(ap >> j) & 1 for j in range(m_c)]
        c_w = [sum(Uinv_c[i][j] * ap_bits[j] for j in range(m_c)) % 2 for i in range(m_c)]
        t_center = [(w_c[i] - c_w[i]) / 2 for i in range(m_c)]
        pts_t, nodes = enum_centered(Hred_c, mu_c, hsq_c, t_center, R2 / 4)
        own_proj_enum_nodes += nodes
        own_proj_classes += 1
        cand_set = {}
        for tvec in pts_t:
            w = [c_w[i] + 2 * tvec[i] for i in range(m_c)]
            y = tuple(mat_vec(U_c, w))
            if y in cand_set:
                continue
            Oy = quad_H(H_p, b_p, tDt_p, y)
            if Oy <= R2:
                cand_set[y] = Oy
        # all projected minimisers must appear in the candidate set
        for y in ties_y:
            if y not in cand_set:
                raise RuntimeError("projected minimiser missing from candidate sublevel")
        cand_list = sorted(cand_set.keys())
        n_cand = len(cand_list)
        own_proj_candidates += n_cand
        own_proj_min_ties += len(ties_y)
        near_cnt = sum(1 for y in cand_list if y not in tie_set)
        own_near_candidates += near_cnt
        if n_cand > own_max_cand:
            own_max_cand = n_cand
        for aS in range(1 << k):
            aS_vec = [(aS >> i) & 1 for i in range(k)]
            best_val = None
            best_pairs = []
            pw_val = None
            pw_pairs = []
            for y in cand_list:
                Cy = [sum(C[i][j] * y[j] for j in range(m)) for i in range(k)]
                rhs = [Cy[i] + bS[i] for i in range(k)]
                mu_y = [-sum(Ainv[i][j] * rhs[j] for j in range(k)) for i in range(k)]
                v0 = [(mu_y[i] - aS_vec[i]) / 2 for i in range(k)]
                inner_pts, inodes = enum_centered(A, muA, hsqA, v0, rho_bound)
                own_lift_checks += 1
                own_inner_nodes += inodes
                own_inner_points += len(inner_pts)
                if not inner_pts:
                    raise RuntimeError("empty inner enumeration (Babai bound violation)")
                best_d = None
                xs = []
                for u in inner_pts:
                    # exact inner quadratic (u-v0)^T A (u-v0)
                    du = sum((u[i] - v0[i]) * sum(A[i][j] * (u[j] - v0[j]) for j in range(k))
                             for i in range(k))
                    d = 4 * du
                    if best_d is None or d < best_d:
                        best_d = d; xs = [u]
                    elif d == best_d:
                        xs.append(u)
                for u in xs:
                    x = [aS_vec[i] + 2 * u[i] for i in range(k)]
                    u_red = tuple(x) + tuple(y)
                    val = quad_H(Hred, b_red, tDt, u_red)
                    if best_val is None or val < best_val:
                        best_val = val; best_pairs = [u_red]
                    elif val == best_val:
                        best_pairs.append(u_red)
                    if y in tie_set:
                        if pw_val is None or val < pw_val:
                            pw_val = val; pw_pairs = [u_red]
                        elif val == pw_val:
                            pw_pairs.append(u_red)
            # classify projected-winner-only vs full lifting
            if pw_val is None or pw_val != best_val:
                own_winner_fail += 1
                if len(examples) < 3:
                    examples.append(('winner_fail', aS, ap, best_val, pw_val,
                                     best_pairs[:2], pw_pairs[:2]))
            elif sorted(pw_pairs) != sorted(best_pairs):
                own_tie_miss += 1
                if len(examples) < 3:
                    examples.append(('tie_miss', aS, ap, best_val, len(pw_pairs),
                                     len(best_pairs), best_pairs[:3]))
            if any(tuple(p[k:]) not in tie_set for p in best_pairs):
                own_near_used += 1
            reduced_results[(aS, ap)] = (best_val, sorted(set(best_pairs)))
    # map reduced coords back to input coords using node top LLL U
    result = {}
    for (aS, ap), (val, pairs_red) in reduced_results.items():
        zs = []
        for u_red in pairs_red:
            z = tuple(mat_vec(U, list(u_red)))
            zs.append(z)
        p_int = parity_int(zs[0])
        for z in zs:
            assert parity_int(z) == p_int
        if p_int in result:
            # should not happen for unimodular U mod 2
            raise RuntimeError("duplicate input parity class after mapping")
        result[p_int] = (val, sorted(set(zs)))
    if len(result) != (1 << r):
        raise RuntimeError("split result missing parity classes")
    # aggregate stats
    st2 = new_shift_stats()
    add_shift_stats(st2, st)   # child per-shift stats
    st2['split_exec_nodes'] += 1
    st2['proj_classes'] += own_proj_classes
    st2['proj_enum_nodes'] += own_proj_enum_nodes
    st2['proj_candidates'] += own_proj_candidates
    st2['proj_min_ties'] += own_proj_min_ties
    st2['near_candidates'] += own_near_candidates
    st2['lift_checks'] += own_lift_checks
    st2['inner_enum_nodes'] += own_inner_nodes
    st2['inner_points'] += own_inner_points
    st2['winner_fail_classes'] += own_winner_fail
    st2['tie_miss_classes'] += own_tie_miss
    st2['near_used_classes'] += own_near_used
    st2['max_candidates_per_class'] = max(st2['max_candidates_per_class'], own_max_cand)
    diag = dict(kind='split', k=k, m=m, proj_classes=own_proj_classes,
                candidates=own_proj_candidates, lift_checks=own_lift_checks,
                max_cand=own_max_cand, winner_fail=own_winner_fail,
                tie_miss=own_tie_miss, near_used=own_near_used,
                examples=examples, child=child_diag)
    return result, st2, diag

# ---------------------------------------------------------------------------
# Exact independent reference: sphere enumeration (Fincke-Pohst)
# ---------------------------------------------------------------------------

def _product_lists(lists):
    if not lists:
        yield ()
        return
    first, rest = lists[0], lists[1:]
    for x in first:
        for tail in _product_lists(rest):
            yield (x,) + tail

def parity_candidate_bound(H, b, tDt, r):
    Hinv, _ = inv_frac(H)
    zstar = [-sum(Hinv[i][j] * b[j] for j in range(r)) for i in range(r)]
    percoord = []
    for j in range(r):
        t = zstar[j]
        fl = floor_frac(t)
        opts = {}
        for p in (0, 1):
            bestdist = None
            bestvals = []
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
        bestval = None
        bestz = None
        for combo in _product_lists(choices):
            z = list(combo)
            val = tDt + 2 * sum(b[j] * z[j] for j in range(r)) + norm_coeff(H, z)
            if bestval is None or val < bestval:
                bestval = val
                bestz = tuple(z)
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
        cand[a_int] = (val, tuple(z))
        if R2 is None or val > R2:
            R2 = val
    return R2, cand

def sphere_enumerate(Hred, mu, hsq, U, B_cols, D, t_vec, R2, r):
    Hinv, _ = inv_frac(Hred)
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
    bred_db = [inner_D(D, bred[j], t_vec) for j in range(r)]
    tDt = norm_D(D, t_vec)
    ustar = [-sum(Hinv[i][j] * bred_db[j] for j in range(r)) for i in range(r)]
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
            u = tuple(uvals)
            z = mat_vec(U, list(u))
            amb = [t_vec[q] + sum(B_cols[t][q] * z[t] for t in range(r)) for q in range(r)]
            nm = norm_D(D, amb)
            if nm <= R2:
                out.append((tuple(z), tuple(amb), nm))
            return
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

def build_reference(H_orig, lll, B_cols, D, t_vec, r):
    """
    Exact independent reference, tightened per parity: for each parity class
    a, parity_candidate_bound supplies a certified upper bound R_a on the
    class minimum (an actually attained value).  We enumerate all points of
    parity a with objective <= R_a in reduced coordinates (Fincke-Pohst on
    the parity-scaled lattice) and return the exact minimum and all ties.
    This is still exhaustive for every parity class, but avoids using one
    global max_a R_a ball for all parities.
    """
    U = lll['U']; Uinv = lll['Uinv']; Hred = lll['Hred']
    mu = lll['mu']; hsq = lll['hsq']
    Dt = [sum(D[i][j] * t_vec[j] for j in range(r)) for i in range(r)]
    b_orig = [sum(B_cols[j][k] * Dt[k] for k in range(r)) for j in range(r)]
    tDt = sum(t_vec[i] * Dt[i] for i in range(r))
    R2max, cand = parity_candidate_bound(H_orig, b_orig, tDt, r)
    b_red = [sum(U[i][j] * b_orig[i] for i in range(r)) for j in range(r)]
    Hinv, _ = inv_frac(Hred)
    ustar = [-sum(Hinv[i][j] * b_red[j] for j in range(r)) for i in range(r)]
    cstar = Fraction(tDt) - sum(Fraction(b_red[i]) * (-ustar[i]) for i in range(r))
    par = {}
    total_points = 0
    total_nodes = 0
    for a_int in range(1 << r):
        R_a, cand_z = cand[a_int]
        a_bits = [(a_int >> j) & 1 for j in range(r)]
        c_vec = [sum(Uinv[i][j] * a_bits[j] for j in range(r)) % 2 for i in range(r)]
        t_center = [(ustar[i] - c_vec[i]) / 2 for i in range(r)]
        bound = (Fraction(R_a) - cstar) / 4
        pts_t, nodes = enum_centered(Hred, mu, hsq, t_center, bound)
        total_nodes += nodes
        best_nm = None
        best_zs = []
        for t in pts_t:
            u = [c_vec[i] + 2 * t[i] for i in range(r)]
            z = tuple(mat_vec(U, u))
            nm = quad_H(H_orig, b_orig, tDt, z)
            if nm > R_a:
                continue
            total_points += 1
            if best_nm is None or nm < best_nm:
                best_nm = nm; best_zs = [z]
            elif nm == best_nm:
                best_zs.append(z)
        if best_nm is None:
            raise RuntimeError("reference parity class empty (bound failure)")
        par[a_int] = {'norm': best_nm, 'zs': sorted(set(best_zs))}
    return par, dict(R2=R2max, points=total_points, nodes=total_nodes,
                     global_min=min(d['norm'] for d in par.values()))

# ---------------------------------------------------------------------------
# Case generation (direct integral model or explicit rational shift test)
# ---------------------------------------------------------------------------

def make_case(r, cat):
    if cat == 'block_gap':
        if r == 2:
            H = [[1, 0], [0, 25]]
        else:
            A2 = [[2, 1], [1, 2]]
            longb = diag([25] * (r - 2))
            H = block_diag([A2, longb])
        B = identity(r); D = H; t_c = [1] * r
        return H, B, D, t_c
    if cat == 'sheared_gap':
        if r == 2:
            H = [[2, 1], [1, 50]]
            t_c = [1, 1]
        else:
            k = 2; m = r - k
            A = [[2, 1], [1, 2]]
            C = [[0] * m for _ in range(k)]
            C[0][0] = 1
            C[1][1] = 1
            E = diag([25] * m)
            H = [[0] * r for _ in range(r)]
            for i in range(k):
                for j in range(k):
                    H[i][j] = A[i][j]
            for i in range(k):
                for j in range(m):
                    H[i][k + j] = C[i][j]
                    H[k + j][i] = C[i][j]
            for i in range(m):
                for j in range(m):
                    H[k + i][k + j] = E[i][j]
            t_c = [1] + [0] * (r - 1)
        B = identity(r); D = H
        return H, B, D, t_c
    if cat == 'window_gap':
        d = r // 2
        sx = [Fraction(1)] * d
        sy = [Fraction(5)] * d
        A = [[0] * d for _ in range(d)]
        for i in range(d):
            A[i][(i + 1) % d] = 1
        Q = 1
        F = [[Fraction(0)] * r for _ in range(r)]
        for i in range(d):
            F[i][i] = sx[i]
            for j in range(d):
                F[d + i][j] = -sy[i] * A[j][i]
                F[d + i][d + j] = sy[i] if i == j else Fraction(0)
        B = [[int(Q * F[i][j]) for j in range(r)] for i in range(r)]
        D = identity(r)
        t_c = [1] * r
        return H_from_BD(B, D), B, D, t_c
    if cat == 'window_generic':
        d = r // 2
        if d == 1:
            sx = [Fraction(1)]
            sy = [Fraction(6, 5)]
        elif d == 2:
            sx = [Fraction(1), Fraction(4, 5)]
            sy = [Fraction(6, 5), Fraction(9, 10)]
        elif d == 3:
            sx = [Fraction(1), Fraction(9, 10), Fraction(4, 5)]
            sy = [Fraction(6, 5), Fraction(11, 10), Fraction(13, 10)]
        else:
            sx = [Fraction(1), Fraction(19, 20), Fraction(9, 10), Fraction(17, 20)]
            sy = [Fraction(24, 20), Fraction(23, 20), Fraction(22, 20), Fraction(21, 20)]
        Q = 1
        for x in sx + sy:
            Q = lcm(Q, x.denominator)
        A = [[0] * d for _ in range(d)]
        for i in range(d):
            A[i][(i + 1) % d] = 1
        F = [[Fraction(0)] * r for _ in range(r)]
        for i in range(d):
            F[i][i] = sx[i]
            for j in range(d):
                F[d + i][j] = -sy[i] * A[j][i]
                F[d + i][d + j] = sy[i] if i == j else Fraction(0)
        B = [[int(Q * F[i][j]) for j in range(r)] for i in range(r)]
        D = identity(r)
        t_c = [1] * r
        return H_from_BD(B, D), B, D, t_c
    if cat == 'nogap':
        vals = [4, 5, 6, 7, 8, 9, 10, 11][:r]
        H = diag(vals)
        B = identity(r); D = H; t_c = [1] + [0] * (r - 1)
        return H, B, D, t_c
    if cat == 'tie_rich':
        H = identity(r); B = identity(r); D = identity(r)
        t_c = [1] + [0] * (r - 1)
        return H, B, D, t_c
    raise ValueError(cat)

def H_from_BD(B, D):
    r = len(B)
    Bc = cols_of(B)
    DB = [[sum(D[i][k] * B[k][j] for k in range(r)) for j in range(r)] for i in range(r)]
    return [[sum(Bc[i][k] * DB[k][j] for k in range(r)) for j in range(r)] for i in range(r)]

def make_adv_case_rank4():
    # sheared k=2 lattice, rational shift chosen so the unique projected
    # minimiser y=(-1,1) is beaten after lifting by near candidate y=(-1,-1).
    H = [[2, 1, 1, 0], [1, 2, 0, 1], [1, 0, 25, 0], [0, 1, 0, 25]]
    r = 4
    lll = get_lll(H)
    U = lll['U']; Uinv = lll['Uinv']
    # desired reduced linear term b_red = (bS, bT) with tb=(1/10,1/20)
    # bS=(2,-1), baseline C^T Ainv bS=(-1,-1), so bT=(-9/10,-19/20)
    b_red = [Fraction(2), Fraction(-1), Fraction(-9, 10), Fraction(-19, 20)]
    # b_orig = U^{-T} b_red
    UinvT = transpose(Uinv)
    b_orig = [sum(UinvT[i][j] * b_red[j] for j in range(r)) for i in range(r)]
    Hinv = inv_frac(H)[0]
    t_c = [sum(Hinv[i][j] * b_orig[j] for j in range(r)) for i in range(r)]
    B = identity(r); D = H
    return H, B, D, t_c

# ---------------------------------------------------------------------------
# One case evaluation
# ---------------------------------------------------------------------------

def check_results_against_ref(results, ref_par, r):
    all_par = set(range(1 << r))
    mism = []
    if set(results.keys()) != all_par:
        mism.append(('missing_parities', sorted(all_par - set(results.keys()))[:4]))
    ties = 0
    tied_found = 0
    for a in sorted(all_par):
        if a not in results or a not in ref_par:
            continue
        rn = ref_par[a]['norm']; rzs = ref_par[a]['zs']
        dn, dzs = results[a]
        ties += len(rzs); tied_found += len(dzs)
        if rn != dn:
            mism.append(('norm', a, rn, dn))
        elif sorted(rzs) != sorted(dzs):
            mism.append(('ties', a, len(rzs), len(dzs)))
    return dict(mismatches=len(mism), first=mism[0] if mism else None,
                ties_ref=ties, tied_found=tied_found)

def eval_case(r, name, cat, H, B, D, t_c, collect):
    t_case = time.time()
    B_cols = cols_of(B)
    lll = get_lll(H)
    leaf = get_leaf_data(H)
    # baseline preprocessing ledger
    base_pre = dict(
        lll_loops=lll['stats']['loops'], lll_swaps=lll['stats']['swaps'],
        lll_size_red=lll['stats']['size_red'],
        pref=dict(leaf['pref_tot']), A_size=len(leaf['A_final']),
        A_z_bit=leaf['A_z_bit'], trans_entries=leaf['trans_entries'],
        levels=[(st['level'], st['queries'], st['scales'], st['descents'], st['checks'], st['ties'])
                for st in leaf['level_stats']],
    )
    # proposed gap plan preprocessing
    plan = build_plan(H)
    plan_pre = plan['preproc']
    # shifts: keep integers when the input shift is integral (faster heap keys)
    t_frac = [Fraction(x) for x in t_c]
    shifts = [('h=0', [0] * r), ('h=c', t_c if all(isinstance(x, int) for x in t_c) else t_frac)]
    shift_rows = []
    total_stats_base = new_shift_stats()
    total_stats_gap = new_shift_stats()
    adv_examples = []
    for sname, t_vec in shifts:
        Dt = [sum(D[i][j] * t_vec[j] for j in range(r)) for i in range(r)]
        b = [sum(B_cols[j][k] * Dt[k] for k in range(r)) for j in range(r)]
        tDt = sum(t_vec[i] * Dt[i] for i in range(r))
        # independent reference
        ref_par, ref_diag = build_reference(H, lll, B_cols, D, t_vec, r)
        # baseline full-rank leaf (shared A for both shifts)
        base_res, base_st = run_leaf(leaf, H, b, tDt)
        base_check = check_results_against_ref(base_res, ref_par, r)
        add_shift_stats(total_stats_base, base_st)
        # proposed gap algorithm; if root plan is leaf, it is exactly the baseline leaf
        if plan['kind'] == 'leaf':
            gap_res, gap_st, gap_diag = base_res, dict(base_st), dict(kind='leaf_fallback')
        else:
            gap_res, gap_st, gap_diag = run_plan(plan, H, b, tDt)
        gap_check = check_results_against_ref(gap_res, ref_par, r)
        # also compare gap result to baseline result exactly
        gb_mism = 0
        if plan['kind'] != 'leaf':
            for a in range(1 << r):
                if a not in base_res or a not in gap_res:
                    gb_mism += 1
                elif base_res[a][0] != gap_res[a][0] or sorted(base_res[a][1]) != sorted(gap_res[a][1]):
                    gb_mism += 1
        add_shift_stats(total_stats_gap, gap_st)
        if gap_diag.get('examples'):
            for ex in gap_diag['examples']:
                if len(adv_examples) < 5:
                    adv_examples.append(dict(shift=sname, ex=ex))
        shift_rows.append(dict(
            shift=sname, t_bits=max_bitlen_vec([int(x) if isinstance(x, int) else x for x in t_vec]) if all(isinstance(x, int) for x in t_vec) else 'rational',
            ref=ref_diag, base=base_st, base_check=base_check,
            gap=gap_st, gap_check=gap_check, gap_diag=gap_diag,
            gap_vs_base_mism=gb_mism,
        ))
    row = dict(r=r, name=name, cat=cat, elapsed=time.time(), H=H, B=B, D=D, t_c=t_c,
               base_pre=base_pre, plan_pre=plan_pre, plan_tree=plan_summary(plan),
               plan_kind=plan['kind'], plan_ratio=float(plan['best_gap_ratio']),
               plan_raw_strict=plan['raw_strict_gaps'],
               gap_records=plan['gap_records'] if plan['kind'] == 'split' else plan['gap_records'],
               shifts=shift_rows, adv_examples=adv_examples,
               total_base=total_stats_base, total_gap=total_stats_gap)
    collect.append(row)
    return row

# ---------------------------------------------------------------------------
# Output
# ---------------------------------------------------------------------------

def fmt_num(x):
    if isinstance(x, Fraction):
        if x.denominator == 1:
            return str(x.numerator)
        return f"{float(x):.4g}"
    return str(x)

def print_case(row, idx, total):
    r = row['r']
    print(f"[CASE] r{r}_{row['name']}  rank={r}  category={row['cat']}  elapsed={sec():.2f}s")
    H = row['H']; B = row['B']; D = row['D']
    print(f"  H rows={H}")
    print(f"  B rows={B}  D rows={D}  t_c={row['t_c']}")
    print(f"  bitlen: B={max_bitlen_int_matrix(B)} D={max_bitlen_int_matrix(D)} H={max_bitlen_int_matrix(H)}")
    p = row['base_pre']
    print(f"  baseline preprocessing: LLL(loops/swaps/size_red)={p['lll_loops']}/{p['lll_swaps']}/{p['lll_size_red']} "
          f"|A|={p['A_size']} A_z_bit={p['A_z_bit']} trans_entries={p['trans_entries']}")
    print(f"  baseline prefix totals: queries={p['pref']['queries']} scales={p['pref']['scales']} "
          f"descents={p['pref']['descents']} checks={p['pref']['checks']} ties={p['pref']['ties']}")
    gp = row['plan_pre']
    print(f"  gap plan preprocessing: kind={row['plan_kind']} gap_tests={gp['gap_tests']} "
          f"gap_lll_calls={gp['gap_lll_calls']} (loops={gp['gap_lll_loops']} swaps={gp['gap_lll_swaps']} size_red={gp['gap_lll_size_red']}) "
          f"splits={gp['splits']} height={gp['height']} leaf_ranks={gp['leaf_ranks']} leaf_A_sizes={gp['leaf_A_sizes']}")
    print(f"  gap plan LLL total (plan nodes): calls={gp['plan_lll_calls']} loops={gp['plan_lll_loops']} "
          f"swaps={gp['plan_lll_swaps']} size_red={gp['plan_lll_size_red']}  "
          f"leaf prefix(q/scl/desc/chk/ties)={gp['pref_queries']}/{gp['pref_scales']}/{gp['pref_descents']}/{gp['pref_checks']}/{gp['pref_ties']} "
          f"trans_entries={gp['trans_entries']}")
    for line in row['plan_tree']:
        print(line)
    # gap tests detail (all ranks tested; show passing / best)
    if row['plan_kind'] == 'split':
        gr = row['gap_records']
        print("  certified gap split: " + ", ".join(
            f"k={g['k']}: ratio={float(g['ratio']):.3f} Lproj={float(g['Lproj']):.4g} "
            f"Uk={float(g['Uk']):.4g} T2={float(g['T2']):.4g} pass={g['passes']}"
            for g in gr if g['passes']))
    else:
        print(f"  no certified split (best certified ratio={row['plan_ratio']:.3f} < {GAP_FACTOR}; "
              f"raw strict gaps={row['plan_raw_strict']})")
    for sh in row['shifts']:
        ref = sh['ref']; bc = sh['base_check']; gc = sh['gap_check']
        print(f"  SHIFT {sh['shift']} (shift representation={sh['t_bits']}):")
        print(f"    reference: points={ref['points']} nodes={ref['nodes']} R2={fmt_num(ref['R2'])} "
              f"global_min={fmt_num(ref['global_min'])} parities={len(range(1 << r))} ties_ref={bc['ties_ref']}")
        bs = sh['base']
        print(f"    baseline: seed(scl/desc/chk)={bs['seed_scales']}/{bs['seed_descents']}/{bs['seed_checks']} "
              f"dijk(nodes/settled/relax/pushes/stale/max_pq)={bs['dijk_nodes']}/{bs['dijk_settled']}/{bs['dijk_relax']}/"
              f"{bs['dijk_pushes']}/{bs['dijk_stale']}/{bs['dijk_max_pq']}  "
              f"verify(mism/tied_found)={bc['mismatches']}/{bc['tied_found']}")
        gs = sh['gap']
        extra = ""
        if sh['gap_diag'].get('kind') == 'leaf_fallback':
            extra = " [leaf fallback = baseline leaf]"
        print(f"    gap+proj: split_nodes={gs['split_exec_nodes']} proj_classes={gs['proj_classes']} "
              f"proj_enum_nodes={gs['proj_enum_nodes']} proj_candidates={gs['proj_candidates']} "
              f"proj_min_ties={gs['proj_min_ties']} near_cands={gs['near_candidates']} max_cand/class={gs['max_candidates_per_class']} "
              f"lift_checks={gs['lift_checks']} inner(nodes/pts)={gs['inner_enum_nodes']}/{gs['inner_points']} "
              f"leaf seed(scl/desc/chk)={gs['seed_scales']}/{gs['seed_descents']}/{gs['seed_checks']} "
              f"leaf dijk(nodes/settled/relax/pushes/stale/max_pq)={gs['dijk_nodes']}/{gs['dijk_settled']}/{gs['dijk_relax']}/"
              f"{gs['dijk_pushes']}/{gs['dijk_stale']}/{gs['dijk_max_pq']}{extra}")
        print(f"      verify_gap(mism/tied_found/twoV?)={gc['mismatches']}/{gc['tied_found']} "
              f"gap_vs_baseline_mism={sh['gap_vs_base_mism']} "
              f"proj_winner_fail={gs['winner_fail_classes']} tie_miss={gs['tie_miss_classes']} "
              f"near_candidate_used={gs['near_used_classes']}")
        if sh['gap_diag'].get('examples'):
            for ex in sh['gap_diag']['examples'][:2]:
                print(f"      adversarial example: {ex}")
    if row['adv_examples']:
        print(f"  recorded adversarial cosets: {len(row['adv_examples'])} (first shown above)")

def main():
    rank_arg = None
    if len(sys.argv) > 1:
        rank_arg = [int(x) for x in sys.argv[1].split(',')]
    ranks = rank_arg if rank_arg else [2, 4, 6, 8]
    cats = ['block_gap', 'sheared_gap', 'window_gap', 'window_generic', 'nogap', 'tie_rich']
    print("=" * 88)
    print("c12_lattice_gaps_toy.py -- C12-21 certified successive-minima gaps for MachineFi affine seed")
    print("Exact integer/rational arithmetic; deterministic; no ECDLP/O(n^(1/3)) claim.")
    print("=" * 88)
    print(f"Runtime starts at t=0.00s; GAP_FACTOR={GAP_FACTOR} (certified iff Lproj > {GAP_FACTOR}*max(Uk,T2))")
    print()
    rows = []
    for r in ranks:
        print(f"--- RANK r={r} (MachineFi Gaussian dimension s={r//2}) ---")
        for cat in cats:
            H, B, D, t_c = make_case(r, cat)
            row = eval_case(r, cat, cat, H, B, D, t_c, rows)
            print_case(row, len(rows), 0)
            print()
        if r == 4 and 4 in ranks:
            H, B, D, t_c = make_adv_case_rank4()
            row = eval_case(r, 'adv_shift', 'adversarial_shift', H, B, D, t_c, rows)
            print_case(row, len(rows), 0)
            print()
    # ================= summary tables =================
    print("=" * 88)
    print("SUMMARY TABLE (one row per case; totals over both shifts)")
    print("=" * 88)
    hdr = ("case", "rank", "plan", "leaf_r", "base_pref_q", "base_pref_chk", "gap_pref_q",
           "gap_pref_chk", "base_relax", "gap_relax", "proj_cls", "lift_chk",
           "win_fail", "tie_miss", "base_fail", "gap_fail")
    print(f"{hdr[0]:<18} {hdr[1]:>4} {hdr[2]:>6} {hdr[3]:>7} {hdr[4]:>10} {hdr[5]:>12} "
          f"{hdr[6]:>10} {hdr[7]:>11} {hdr[8]:>10} {hdr[9]:>10} {hdr[10]:>8} {hdr[11]:>8} "
          f"{hdr[12]:>8} {hdr[13]:>8} {hdr[14]:>8} {hdr[15]:>8}")
    tot = dict(base_pref_q=0, base_pref_chk=0, gap_pref_q=0, gap_pref_chk=0,
               base_relax=0, gap_relax=0, proj_cls=0, lift_chk=0, win_fail=0,
               tie_miss=0, base_fail=0, gap_fail=0, gap_tests=0, gap_cert_splits=0)
    per_rank = {}
    for row in rows:
        bp = row['base_pre']['pref']; gp = row['plan_pre']
        bs = row['total_base']; gs = row['total_gap']
        bfail = sum(sh['base_check']['mismatches'] for sh in row['shifts'])
        gfail = sum(sh['gap_check']['mismatches'] for sh in row['shifts'])
        plan_s = 'split' if row['plan_kind'] == 'split' else 'leaf'
        leaf_r = row['plan_pre']['leaf_ranks']
        line = (f"{row['name']:<18} {row['r']:>4} {plan_s:>6} {str(leaf_r):>7} "
                f"{bp['queries']:>10} {bp['checks']:>12} {gp['pref_queries']:>10} "
                f"{gp['pref_checks']:>11} {bs['dijk_relax']:>10} {gs['dijk_relax']:>10} "
                f"{gs['proj_classes']:>8} {gs['lift_checks']:>8} {gs['winner_fail_classes']:>8} "
                f"{gs['tie_miss_classes']:>8} {bfail:>8} {gfail:>8}")
        print(line)
        tot['base_pref_q'] += bp['queries']; tot['base_pref_chk'] += bp['checks']
        tot['gap_pref_q'] += gp['pref_queries']; tot['gap_pref_chk'] += gp['pref_checks']
        tot['base_relax'] += bs['dijk_relax']; tot['gap_relax'] += gs['dijk_relax']
        tot['proj_cls'] += gs['proj_classes']; tot['lift_chk'] += gs['lift_checks']
        tot['win_fail'] += gs['winner_fail_classes']; tot['tie_miss'] += gs['tie_miss_classes']
        tot['base_fail'] += bfail; tot['gap_fail'] += gfail
        tot['gap_tests'] += gp['gap_tests']
        tot['gap_cert_splits'] += gp['splits']
        pr = per_rank.setdefault(row['r'], dict(cases=0, split_cases=0, base_pref_chk=0, gap_pref_chk=0,
                                                base_relax=0, gap_relax=0, proj_cls=0, lift_chk=0,
                                                win_fail=0, tie_miss=0))
        pr['cases'] += 1; pr['split_cases'] += 1 if row['plan_kind'] == 'split' else 0
        pr['base_pref_chk'] += bp['checks']; pr['gap_pref_chk'] += gp['pref_checks']
        pr['base_relax'] += bs['dijk_relax']; pr['gap_relax'] += gs['dijk_relax']
        pr['proj_cls'] += gs['proj_classes']; pr['lift_chk'] += gs['lift_checks']
        pr['win_fail'] += gs['winner_fail_classes']; pr['tie_miss'] += gs['tie_miss_classes']
    print()
    print("TOTALS:", {k: tot[k] for k in ('base_pref_q', 'base_pref_chk', 'gap_pref_q',
                                           'gap_pref_chk', 'base_relax', 'gap_relax',
                                           'proj_cls', 'lift_chk', 'win_fail', 'tie_miss',
                                           'base_fail', 'gap_fail', 'gap_tests', 'gap_cert_splits')})
    print()
    print("=" * 88)
    print("COST ACCOUNTING / PROVED BOUNDS / STOPPING RULE")
    print("=" * 88)
    import math as _m
    prefbase = 6.0 * (2.0 ** 1.5)
    print(f"Baseline proved Zhang prefix bound: (6*2^(3/2))^r = {prefbase:.6f}^r = 2^({_m.log2(prefbase):.6f} r)")
    print(f"Conditional Dijkstra+seed bound given A(Lambda): 6^r = 2^({_m.log2(6):.6f} r); prefix bound > 6^r all r>=1.")
    print(f"Gap certification criterion: Lproj > {GAP_FACTOR}*max(Uk,T2), exact rational; T2=sum GS(A), q=2;")
    print("  T2 is the Babai covering-radius-squared bound for parity-2 inner cosets; projection bound")
    print("  R(y*)-R_min <= T2 is exact without any gap; the gap makes projected candidate sets small.")
    print("Per-rank empirical and bound comparison:")
    for r in sorted(per_rank):
        pr = per_rank[r]
        b = prefbase ** r
        # best (smallest max leaf rank) among split plans at this rank
        leaf_ranks = [row['plan_pre']['leaf_ranks'] for row in rows
                      if row['r'] == r and row['plan_kind'] == 'split' and row['plan_pre']['leaf_ranks']]
        maxleaf = min((max(lr) for lr in leaf_ranks), default=None)
        worst_leaf = max((max(lr) for lr in leaf_ranks), default=None)
        print(f"  rank {r}: cases={pr['cases']} split_cases={pr['split_cases']}; empirical "
              f"base_pref_chk={pr['base_pref_chk']} gap_pref_chk={pr['gap_pref_chk']} "
              f"base_relax={pr['base_relax']} gap_relax={pr['gap_relax']} proj_classes={pr['proj_cls']} "
              f"lift_checks={pr['lift_chk']} winner_fail={pr['win_fail']} tie_miss={pr['tie_miss']}")
        print(f"    proved baseline prefix 16.9706^{r} = 2^{_m.log2(b):.3f}; 6^{r} = 2^{r*_m.log2(6):.3f}")
        if maxleaf is not None:
            print(f"    split plans at rank {r}: best max leaf rank={maxleaf} "
                  f"(prefix bound 16.9706^{maxleaf}=2^{maxleaf*_m.log2(prefbase):.3f}); "
                  f"worst leaf rank={worst_leaf}")
    print()
    print("Stopping / verdict:")
    print(" 1. Certified gaps (Lproj > 4*max(Uk,T2)) exist on block_gap, sheared_gap and window_gap;")
    print("    sheared_gap exhibits projected-winner failures (tie misses and, on the rational-shift")
    print("    rank-4 adversarial coset, a strict winner failure), so projection-bound candidate")
    print("    enumeration + lifting is not optional and is charged in full.")
    print(" 2. Generic window lattices (window_generic) have comparable successive minima (ratios well")
    print("    below the certified threshold) so no certified split is produced; gap certification cost")
    print("    is still charged but the plan falls back to the full-rank prefix leaf (exactly baseline).")
    print("    nogap and tie_rich likewise have no certified split.")
    print(" 3. On low-rank splits k=1,2 the preprocessing prefix rank drops to r-k; this is a restricted")
    print("    factor (16.97)^k saving in the proved prefix bound (and actual small-rank counts). With")
    print("    fixed k the base stays 16.9706 > 6, so 16.97^(r-k) exceeds 6^r for large enough r (already")
    print("    at r>=6 for k=2: r6 leaf4=2^16.34>6^6=2^15.51; r8 leaf6=2^24.51>6^8=2^20.68).")
    print("    Large-rank splits (window_gap k=r/2: 16.9706^(r/2)=2^(2.042r) < 6^r) do cross below 6^r,")
    print("    but only for lattices actually possessing such a certified gap; no generic replacement is proved.")
    print(" 4. STOP unconditional gap-replacement claim: generic window lattices show no genuine useful")
    print("    gap and prefix preparation still dominates; keep only the restricted-rank structured")
    print("    improvement and exact projection/lifting statement. No O(n^(1/3)) or practical ECDLP claim.")
    print()
    print(f"ALL DONE. deterministic total runtime: {sec():.2f}s")

if __name__ == '__main__':
    main()
