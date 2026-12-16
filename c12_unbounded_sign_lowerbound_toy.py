#!/usr/bin/env python3
"""
c12_unbounded_sign_lowerbound_toy.py

Deterministic standard-library investigation for C12-20 (Idea 20):
"Galactic - certify interval complexity for unbounded signs by annihilation."

Restricted dictionary D_K from C11-18 / windows.tex:
  L = 2^K, J = K+3, D_K = {E0} U {b_j, r_j : 1<=j<=J}, |D_K| = 2K+7.
Boundary/exterior rows U_be = {-2,-1,0,1,L-2,L-1,L,L+1};
full integer grid U_full = {-2,-1,...,L+1}.

Two rigorous ingredients are used:
  (1) fixed-point rational interval arithmetic at 200 decimal digits for
      F(x)=int_0^x exp(-pi v^2) dv (rational Machin bracket for pi);
  (2) exact annihilator algebra for a support S:
        if y^T A_S = 0 exactly, then for ALL real coefficients c (unbounded),
        ||A_S c - t||_inf >= |y^T t| / ||y||_1.
      The annihilator y is defined exactly by pivot rows P (|P|=m) and one
      extra row q: y_q=1, y_P=-z, where A_S[P]^T z = A_S[q]^T (Cramer /
      exact elimination).  Interval LU only encloses z; exact orthogonality
      is algebraic, so no coefficient-norm bound is needed.

All finite checks are K=4,6, plus a bounded K=8 check (single-column and
missing-scale-pair families only).  No asymptotic lower bound, no O(n^(1/3)),
no practical-ECDLP, and no generic-curve claim is made.
"""
import sys, time, math, itertools
from fractions import Fraction
from decimal import Decimal, getcontext

T_START = time.time()
P_DIGITS = 200
S = 10 ** P_DIGITS

STATS = {'iadd': 0, 'isub': 0, 'imul': 0, 'idiv': 0}
CHECKS = {'passed': 0, 'failed': 0}

def check(cond, msg=''):
    if cond:
        CHECKS['passed'] += 1
    else:
        CHECKS['failed'] += 1
        print('ASSERTION FAILED:', msg)
    return cond

def section(title):
    print('\n' + '=' * 78)
    print(title)
    print('=' * 78)

def stats_snapshot():
    return dict(STATS)

def stats_delta(a, b):
    return {k: b[k] - a[k] for k in a}

def fmt_stats(d):
    return 'iadd=%d isub=%d imul=%d idiv=%d' % (d['iadd'], d['isub'], d['imul'], d['idiv'])

# ---------------------------------------------------------------------------
# Fixed-point rational interval arithmetic. Every endpoint is an integer
# representing rational value / S, with outward rounding on every operation.
# ---------------------------------------------------------------------------
def ceil_div(a, b):
    return -((-a) // b)

def iadd(a, b):
    STATS['iadd'] += 1
    return (a[0] + b[0], a[1] + b[1])

def isub(a, b):
    STATS['isub'] += 1
    return (a[0] - b[1], a[1] - b[0])

def ineg(a):
    return (-a[1], -a[0])

def imul(a, b):
    STATS['imul'] += 1
    a0, a1 = a; b0, b1 = b
    p = (a0 * b0, a0 * b1, a1 * b0, a1 * b1)
    lo = min(p); hi = max(p)
    return (lo // S, ceil_div(hi, S))

def imul_rat(a, p, q):
    STATS['imul'] += 1
    x0 = a[0] * p; x1 = a[1] * p
    if x0 <= x1:
        return (x0 // q, ceil_div(x1, q))
    return (x1 // q, ceil_div(x0, q))

def irec(b):
    b0, b1 = b
    if b0 > 0:
        return (S * S // b1, ceil_div(S * S, b0))
    if b1 < 0:
        return (S * S // b1, ceil_div(S * S, b0))
    raise ZeroDivisionError('interval contains zero')

def idiv(a, b):
    STATS['idiv'] += 1
    return imul(a, irec(b))

def iabsmax(a):
    return max(abs(a[0]), abs(a[1]))

def iwidth(a):
    return a[1] - a[0]

def icontains_zero(a):
    return a[0] <= 0 <= a[1]

def inonzero_lower(a):
    if a[0] > 0:
        return a[0]
    if a[1] < 0:
        return -a[1]
    return 0

def iv_mid_float(iv):
    return ((iv[0] + iv[1]) * 0.5) / S

def fmt_frac(fr, digits=6):
    if fr == 0:
        return '0'
    getcontext().prec = digits + 4
    d = Decimal(fr.numerator) / Decimal(fr.denominator)
    return format(d, '.%de' % digits)

def fmt_scaled(x):
    return fmt_frac(Fraction(x, S))

# ---------------------------------------------------------------------------
# Rigorous pi bracket (Machin) and F(x)=int_0^x exp(-pi v^2) dv.
# ---------------------------------------------------------------------------
def arctan_inv_iv(q, N):
    s = Fraction(0)
    qpow = q
    for n in range(N):
        s += Fraction((-1) ** n, (2 * n + 1) * qpow)
        qpow *= q * q
    nxt = Fraction(1, (2 * N + 1) * qpow)
    if N % 2 == 0:
        return s, s + nxt
    return s - nxt, s

def pi_interval():
    N = 140
    a0, a1 = arctan_inv_iv(5, N)
    b0, b1 = arctan_inv_iv(239, N)
    lo = 16 * a0 - 4 * b1
    hi = 16 * a1 - 4 * b0
    return (lo.numerator * S // lo.denominator,
            ceil_div(hi.numerator * S, hi.denominator))

PI_IV = pi_interval()
TAYLOR_CUT = 9
TAIL_UP = S // (10 ** 110)     # rigorous upper bound on tail for |x|>9
REM_TARGET = S // (10 ** 150)  # stop Taylor when a term is below 1e-150
F_CACHE = {}

def F_iv(x):
    """Enclosure of F(x) for Fraction x (odd symmetry, Taylor + tail bound)."""
    if x == 0:
        return (0, 0)
    if x in F_CACHE:
        return F_CACHE[x]
    sgn = 1 if x > 0 else -1
    ax = x if x > 0 else -x
    if S % ax.denominator != 0:
        raise ValueError('denominator does not divide 10^P: %s' % (ax,))
    a = ax.numerator * (S // ax.denominator)
    if a > TAYLOR_CUT * S:
        half = S // 2
        val = (half - TAIL_UP, half)
        res = val if sgn > 0 else ineg(val)
        F_CACHE[x] = res
        return res
    # For |x|<=9: F(x) = sum (-pi)^n x^(2n+1)/(n!(2n+1)).
    x2 = (a * a // S, ceil_div(a * a, S))
    c_iv = imul(PI_IV, x2)          # pi*x^2 scaled by S
    c_hi = c_iv[1]
    t = (a, a)
    total = t
    n = 0
    while True:
        tc = imul(t, c_iv)
        t = imul_rat(tc, -(2 * n + 1), (n + 1) * (2 * n + 3))
        total = iadd(total, t)
        n += 1
        if n >= 40 and iabsmax(t) <= REM_TARGET and 2 * c_hi <= (n + 2) * S:
            break
        if n > 4000:
            raise RuntimeError('Taylor did not converge')
    # total = t_0 + ... + t_n; next term t_{n+1} and geometric tail bound.
    t_next_abs = ceil_div(iabsmax(t) * c_hi * (2 * n + 1),
                          S * (n + 1) * (2 * n + 3))
    r = Fraction(c_hi, S * (n + 2))
    if r >= 1:
        raise RuntimeError('tail ratio bound too weak')
    rem = ceil_div(t_next_abs * r.denominator, r.denominator - r.numerator)
    total = (total[0] - rem, total[1] + rem)
    res = total if sgn > 0 else ineg(total)
    F_CACHE[x] = res
    return res

def col_iv(col, u, L):
    name, j = col
    if name == 'E0':
        x = Fraction(2 * u + 1, 2 * L)
        return isub(F_iv(x), F_iv(x - 1))
    if name == 'b':
        x = Fraction((2 * u + 1) * (2 ** j), 2 * L)
        return isub(F_iv(x), F_iv(x / 2))
    if name == 'r':
        x = Fraction((2 * u + 1 - 2 * L) * (2 ** j), 2 * L)
        return isub(F_iv(x), F_iv(x / 2))
    raise ValueError(col)

def Eiv(j, u, L):
    """Symmetric smoothed window E_{sigma_j}(u), j=0..J."""
    x = Fraction((2 * u + 1) * (2 ** j), 2 * L)
    y = Fraction((2 * u + 1 - 2 * L) * (2 ** j), 2 * L)
    return isub(F_iv(x), F_iv(y))

# ---------------------------------------------------------------------------
# Interval LU and exact annihilator search.
# ---------------------------------------------------------------------------
def lu_factor_iv(M):
    m = len(M)
    A = [list(row) for row in M]
    perm = list(range(m))
    for k in range(m):
        best = None
        bestval = -1
        for r in range(k, m):
            mid = abs(A[r][k][0] + A[r][k][1])
            if mid > bestval:
                bestval = mid
                best = r
        if icontains_zero(A[best][k]):
            return None
        if best != k:
            A[k], A[best] = A[best], A[k]
            perm[k], perm[best] = perm[best], perm[k]
        piv = A[k][k]
        for i in range(k + 1, m):
            if A[i][k] == (0, 0):
                continue
            fac = idiv(A[i][k], piv)
            A[i][k] = fac
            for j in range(k + 1, m):
                A[i][j] = isub(A[i][j], imul(fac, A[k][j]))
    return A, perm

def lu_solve_iv(lu, b):
    A, perm = lu
    m = len(b)
    y = [(0, 0)] * m
    for i in range(m):
        s = b[perm[i]]
        for j in range(i):
            s = isub(s, imul(A[i][j], y[j]))
        y[i] = s
    z = [(0, 0)] * m
    for i in range(m - 1, -1, -1):
        s = y[i]
        for j in range(i + 1, m):
            s = isub(s, imul(A[i][j], z[j]))
        z[i] = idiv(s, A[i][i])
    return z

def lu_factor_float(M):
    m = len(M)
    A = [list(row) for row in M]
    perm = list(range(m))
    for k in range(m):
        best = max(range(k, m), key=lambda r: abs(A[r][k]))
        if abs(A[best][k]) == 0.0:
            return None
        if best != k:
            A[k], A[best] = A[best], A[k]
            perm[k], perm[best] = perm[best], perm[k]
        piv = A[k][k]
        for i in range(k + 1, m):
            fac = A[i][k] / piv
            A[i][k] = fac
            for j in range(k + 1, m):
                A[i][j] -= fac * A[k][j]
    return A, perm

def lu_solve_float(lu, b):
    A, perm = lu
    m = len(b)
    y = [0.0] * m
    for i in range(m):
        s = b[perm[i]]
        for j in range(i):
            s -= A[i][j] * y[j]
        y[i] = s
    z = [0.0] * m
    for i in range(m - 1, -1, -1):
        s = y[i]
        for j in range(i + 1, m):
            s -= A[i][j] * z[j]
        z[i] = s / A[i][i]
    return z

def select_pivot_rows_intervals(M):
    """
    M is m x r interval matrix (rows = kept dictionary columns, cols = test rows).
    Complete-pivoting interval elimination selects m columns (original row
    indices) whose m x m submatrix is certified invertible.  Returns list of m
    indices or None.
    """
    m = len(M)
    r = len(M[0])
    if m > r:
        return None
    mat = [list(row) for row in M]
    colperm = list(range(r))
    for k in range(m):
        best = None
        bestscore = -1
        for i in range(k, m):
            row = mat[i]
            for j in range(k, r):
                iv = row[j]
                if iv[0] <= 0 <= iv[1]:
                    continue
                score = abs(iv[0] + iv[1])
                if score > bestscore:
                    bestscore = score
                    best = (i, j)
        if best is None:
            return None
        i0, j0 = best
        if i0 != k:
            mat[k], mat[i0] = mat[i0], mat[k]
        if j0 != k:
            for i in range(m):
                mat[i][k], mat[i][j0] = mat[i][j0], mat[i][k]
            colperm[k], colperm[j0] = colperm[j0], colperm[k]
        piv = mat[k][k]
        for i in range(k + 1, m):
            if mat[i][k] == (0, 0):
                continue
            fac = idiv(mat[i][k], piv)
            mat[i][k] = fac
            for j in range(k + 1, r):
                mat[i][j] = isub(mat[i][j], imul(fac, mat[k][j]))
    return colperm[:m]

def row_order_qr(keep, us, A):
    """Fallback deterministic row order (greedy Gram-Schmidt, float pivot choice)."""
    r = len(us)
    m = len(keep)
    vals = [[A[(u, c)][0] / S for c in keep] for u in us]
    scale = [max(abs(vals[i][j]) for i in range(r)) for j in range(m)]
    for j in range(m):
        if scale[j] == 0.0:
            scale[j] = 1.0
    Mf = [[vals[i][j] / scale[j] for j in range(m)] for i in range(r)]
    chosen = []
    basis = []
    avail = list(range(r))
    for step in range(r):
        besti = None
        bestnorm = -1.0
        bestv = None
        for i in avail:
            v = Mf[i][:]
            for bv in basis:
                dot = sum(v[k] * bv[k] for k in range(m))
                v = [v[k] - dot * bv[k] for k in range(m)]
            nrm = math.sqrt(sum(x * x for x in v))
            if nrm > bestnorm:
                bestnorm = nrm
                besti = i
                bestv = v
        chosen.append(besti)
        avail.remove(besti)
        if bestnorm > 0.0:
            basis.append([x / bestnorm for x in bestv])
    return chosen

def cert_for_keep(keep, us, A, L, max_q=12):
    """
    Seek an exact annihilator y of all dictionary columns in `keep`.
    Pivot rows P have size m=|keep|; extra row q is chosen from us\\P.
    Returns dict with exact rational lower bound Fraction.
    """
    m = len(keep)
    r = len(us)
    if m >= r:
        return None
    Mfull = [[A[(us[i], keep[j])] for i in range(r)] for j in range(m)]
    P = select_pivot_rows_intervals(Mfull)
    if P is None:
        order = row_order_qr(keep, us, A)
        P = order[:m]
    # M[j][i] = A(keep[j], us[P[i]]) = B^T
    M = [[A[(us[P[i]], keep[j])] for i in range(m)] for j in range(m)]
    lu = lu_factor_iv(M)
    if lu is None:
        return None
    qs = [i for i in range(r) if i not in P]
    # Use float LU only to rank extra-row candidates; certificates are interval.
    Mf = [[iv_mid_float(M[j][i]) for i in range(m)] for j in range(m)]
    lu_f = lu_factor_float(Mf)
    if lu_f is not None and max_q is not None and len(qs) > max_q:
        ranked = []
        for q in qs:
            bf = [iv_mid_float(A[(us[q], c)]) for c in keep]
            zf = lu_solve_float(lu_f, bf)
            nf = (1.0 if 0 <= us[q] < L else 0.0) - sum(
                zf[i] for i in range(m) if 0 <= us[P[i]] < L)
            df = 1.0 + sum(abs(v) for v in zf)
            score = abs(nf) / df if df == df and df != 0.0 else 0.0
            ranked.append((-score, q))
        ranked.sort()
        q_candidates = [q for _, q in ranked[:max_q]]
        q_rest = [q for _, q in ranked[max_q:]]
    else:
        q_candidates = qs
        q_rest = []
    best = None
    def try_qs(q_list):
        nonlocal best
        for q in q_list:
            b = [A[(us[q], c)] for c in keep]
            z = lu_solve_iv(lu, b)
            tq = 1 if 0 <= us[q] < L else 0
            num_iv = (tq * S, tq * S)
            for i in range(m):
                if 0 <= us[P[i]] < L:
                    num_iv = isub(num_iv, z[i])
            nlow = inonzero_lower(num_iv)
            if nlow == 0:
                continue
            den = S + sum(iabsmax(z[i]) for i in range(m))
            val = Fraction(nlow, den)
            if best is None or val > best['bound']:
                zwidth = max((iwidth(z[i]) for i in range(m)), default=0)
                best = {
                    'bound': val, 'num_iv': num_iv, 'num_low': nlow,
                    'num_width': iwidth(num_iv), 'den': den, 'P': P, 'q': q,
                    'zwidth': zwidth, 'm': m, 'keep': keep,
                }
    try_qs(q_candidates)
    if best is None and q_rest:
        try_qs(q_rest)
    return best

def cert_storage_bytes(res):
    def ib(x):
        return max(1, (abs(x).bit_length() + 7) // 8)
    return (2 * (res['m'] + 1) + ib(res['num_low']) + ib(res['den']) +
            ib(res['num_width']) + ib(res['zwidth']) + 32)

def solve_square_and_residual(A, cols, rows_fit, rows_eval, L, target_is_step=True):
    """Solve B c = t on refit rows, then return (c_iv, max residual upper, arg)."""
    m = len(cols)
    B = [[A[(rows_fit[i], cols[j])] for j in range(m)] for i in range(m)]
    lu = lu_factor_iv(B)
    if lu is None:
        return None, None, None
    b = [((S, S) if 0 <= rows_fit[i] < L else (0, 0)) for i in range(m)]
    c = lu_solve_iv(lu, b)
    min_lb = Fraction(0)
    max_ub = Fraction(0)
    arg = None
    for u in rows_eval:
        R = (0, 0)
        for j in range(m):
            R = iadd(R, imul(A[(u, cols[j])], c[j]))
        tv = 1 if 0 <= u < L else 0
        R = isub(R, (tv * S, tv * S))
        low = inonzero_lower(R)
        up = iabsmax(R)
        if Fraction(low, S) > min_lb:
            min_lb = Fraction(low, S)
        if Fraction(up, S) > max_ub:
            max_ub = Fraction(up, S)
            arg = u
    return c, (min_lb, max_ub, arg), None

UNIQUE_F = {}

# ---------------------------------------------------------------------------
# Start
# ---------------------------------------------------------------------------
print('c12_unbounded_sign_lowerbound_toy.py')
print('C12-20 / Idea 20: unbounded-sign interval lower bound by exact annihilation')
print('Python', sys.version.split()[0], '| standard library only | deterministic')
print('Fixed-point interval precision P =', P_DIGITS, 'decimal digits (scale 10^%d)' % P_DIGITS)
print('pi bracket width =', PI_IV[1] - PI_IV[0], 'scaled units =',
      fmt_frac(Fraction(PI_IV[1] - PI_IV[0], S)))
print('Evidence labels: PROOF = exact algebra; CERT = rigorous interval/Fraction '
      'finite certificate; TOY = finite empirical control; UNPROVEN = extrapolation.')

# ===========================================================================
section('PART 1: Dictionary, rows, exact telescoping, F precision')
# ===========================================================================
for K in (4, 6, 8):
    L = 2 ** K
    J = K + 3
    cols = [('E0', 0)] + [('b', j) for j in range(1, J + 1)] + \
           [('r', j) for j in range(1, J + 1)]
    us_be = [-2, -1, 0, 1, L - 2, L - 1, L, L + 1]
    us_full = list(range(-2, L + 2))
    check(len(cols) == 2 * K + 7, 'column count')
    print('K=%d L=%d J=%d cols=%d | rows U_be=%d U_full=%d' %
          (K, L, J, len(cols), len(us_be), len(us_full)))
    if K in (4, 6):
        # exact telescoping identity on full grid (interval enclosure of both sides)
        t0 = time.time()
        A = {(u, c): col_iv(c, u, L) for u in us_full for c in cols}
        UNIQUE_F[K] = len(F_CACHE)
        max_w = max(iwidth(v) for v in A.values())
        max_tel_w = 0
        max_overlap_fail = 0
        paper_res_ub = Fraction(0)
        paper_arg = None
        for u in us_full:
            s = A[(u, ('E0', 0))]
            for j in range(1, J + 1):
                s = iadd(s, isub(A[(u, ('b', j))], A[(u, ('r', j))]))
            tgt = Eiv(J, u, L)
            overlap = min(s[1], tgt[1]) - max(s[0], tgt[0])
            if overlap < 0:
                max_overlap_fail += 1
            max_tel_w = max(max_tel_w, iwidth(s))
            # paper +/-1 residual against the step target
            tv = 1 if 0 <= u < L else 0
            R = isub(s, (tv * S, tv * S))
            up = Fraction(iabsmax(R), S)
            if up > paper_res_ub:
                paper_res_ub = up
                paper_arg = u
        # exact boundary error at u=0 measured as 0.5 - F(4) = 1 - E_sigmaJ(0)
        b_err = Fraction(iabsmax(isub((S, S), Eiv(J, 0, L))), S)
        print('  build time %.2fs | unique F args %d | max column interval width %s' %
              (time.time() - t0, len(F_CACHE), fmt_scaled(max_w)))
        print('  exact telescoping on U_full: overlap failures %d | max sum width %s' %
              (max_overlap_fail, fmt_scaled(max_tel_w)))
        print('  paper +-1 full-grid residual upper bound %s at u=%d' %
              (fmt_frac(paper_res_ub), paper_arg))
        print('  smoothing boundary error |1-E_sigmaJ(0)| upper bound %s (paper tail e^{-16pi}=%s)' %
              (fmt_frac(b_err), fmt_frac(Fraction(148, 10**24))))
        check(max_overlap_fail == 0, 'telescoping overlap')
        check(paper_res_ub < Fraction(1, 10**22), 'paper residual small')
        check(b_err < Fraction(1, 10**22), 'smoothing boundary error small')
        # oddness symmetry control (exact endpoint negation)
        x_test = Fraction(5, 32)
        check(F_iv(-x_test) == ineg(F_iv(x_test)), 'F odd symmetry exact')
    else:
        print('  K=8 precision/memory checked later in Part 4 (bounded check only).')

# ===========================================================================
section('PART 2: Boundary+exterior panel: per-support annihilation vs interpolation')
# ===========================================================================
BE_RESULTS = {}
BE_NONE = {}
for K in (4, 6):
    L = 2 ** K
    J = K + 3
    cols = [('E0', 0)] + [('b', j) for j in range(1, J + 1)] + \
           [('r', j) for j in range(1, J + 1)]
    us_be = [-2, -1, 0, 1, L - 2, L - 1, L, L + 1]
    us_full = list(range(-2, L + 2))
    A_full = {(u, c): col_iv(c, u, L) for u in us_full for c in cols}
    A_be = {(u, c): A_full[(u, c)] for u in us_be for c in cols}
    m_max_be = 7 if K == 4 else 4
    print('\nK=%d (L=%d): U_be=%s (8 rows), |D_K|=%d' % (K, L, us_be, len(cols)))
    print('  Per-support exact annihilator search on U_be (all m-subsets, m=1..%d):' % m_max_be)
    table = []
    for m in range(1, m_max_be + 1):
        st = stats_snapshot()
        t0 = time.time()
        vals = []
        none_count = 0
        total = 0
        for Scomb in itertools.combinations(range(len(cols)), m):
            total += 1
            keep = [cols[i] for i in Scomb]
            res = cert_for_keep(keep, us_be, A_be, L, max_q=12)
            if res is None:
                none_count += 1
            else:
                vals.append(res)
        vals.sort(key=lambda x: x['bound'])
        min_b = vals[0]['bound'] if vals else None
        med_b = vals[len(vals) // 2]['bound'] if vals else None
        dt = time.time() - t0
        d = stats_delta(st, stats_snapshot())
        print('   m=%d supports=%5d certified=%5d unresolved=%4d | min=%s median=%s | %.2fs | %s' %
              (m, total, len(vals), none_count,
               fmt_frac(min_b) if min_b is not None else 'NONE',
               fmt_frac(med_b) if med_b is not None else 'NONE',
               dt, fmt_stats(d)))
        table.append((m, total, len(vals), none_count, min_b, med_b, dt))
        check(len(vals) + none_count == total, 'support count')
        if vals:
            check(all(v['bound'] > 0 for v in vals), 'positive certified bounds')
    BE_RESULTS[K] = table
    # Symmetry-annihilated unresolved example: support {b_{J-2},b_{J-1},b_J}
    S_b = [('b', J - 2), ('b', J - 1), ('b', J)]
    ok_sym = True
    sum_contains_zero = True
    for c in S_b:
        if A_be[(-1, c)] != ineg(A_be[(0, c)]):
            ok_sym = False
        R = iadd(A_be[(-1, c)], A_be[(0, c)])
        if not icontains_zero(R):
            sum_contains_zero = False
    sym_bound = Fraction(1, 2)
    print('   exact-symmetry control support %s: b_j(-1) interval == -b_j(0) exactly for all j: %s; '
          'interval sum contains 0: %s; y=1 at u=-1,0 gives exact annihilation and bound=%s' %
          (S_b, ok_sym, sum_contains_zero, fmt_frac(sym_bound)))
    check(ok_sym, 'b antisymmetry interval identity exact')
    check(sum_contains_zero, 'b antisymmetry sum interval contains zero')
    # Unrestricted interpolation on U_be with 8 columns:
    S_int = [('E0', 0), ('b', 1), ('b', 2), ('b', 3), ('b', 4),
             ('r', 1), ('r', 2), ('r', 3)]
    c_iv, res_info, err = solve_square_and_residual(
        A_full, S_int, us_be, us_full, L)
    check(err is None, 'interpolation solve success')
    min_lb, max_ub, arg = res_info
    maxcoef = max(iabsmax(x) for x in c_iv) / S
    # residual on U_be itself (should enclose 0)
    be_max_ub = Fraction(0)
    be_all_contain_zero = True
    for u in us_be:
        R = (0, 0)
        for j, c in enumerate(S_int):
            R = iadd(R, imul(A_full[(u, c)], c_iv[j]))
        tv = 1 if 0 <= u < L else 0
        R = isub(R, (tv * S, tv * S))
        be_max_ub = max(be_max_ub, Fraction(iabsmax(R), S))
        if not icontains_zero(R):
            be_all_contain_zero = False
    print('   unrestricted 8-col interpolant %s on U_be:' % (S_int,))
    print('     max |coeff| upper %.4g | U_be residual interval upper %s (zero in every row interval: %s)' %
          (maxcoef, fmt_frac(be_max_ub), be_all_contain_zero))
    print('     full-grid certified residual LB %s | interval UB %s (max at row interval arg u=%s)' %
          (fmt_frac(min_lb), fmt_frac(max_ub), arg))
    check(min_lb > Fraction(1, 10), 'boundary interpolant fails globally >0.1')
    check(be_all_contain_zero, 'boundary interpolant residual intervals contain zero')

# ===========================================================================
section('PART 3: Full-dictionary comparison and perturbed telescoping control')
# ===========================================================================
FULL_CONTROL = {}
for K in (4, 6, 8):
    L = 2 ** K
    J = K + 3
    cols = [('E0', 0)] + [('b', j) for j in range(1, J + 1)] + \
           [('r', j) for j in range(1, J + 1)]
    us_full = list(range(-2, L + 2))
    A = {(u, c): col_iv(c, u, L) for u in us_full for c in cols}
    # Full-dictionary dual attempt (all columns kept) on finite U_full
    t0 = time.time()
    res_full = cert_for_keep(cols, us_full, A, L, max_q=12)
    print('K=%d full dictionary (%d cols, %d rows): exact dual positivity certified: %s (%.2fs)' %
          (K, len(cols), len(us_full), bool(res_full), time.time() - t0))
    check(res_full is None, 'full-support dual unresolved at P=200 for K=%d' % K)
    # Symmetric-basis solve: E_sigma_j, j=0..J on rows 0..J, then evaluate grid.
    sym_cols = []  # not dictionary; build intervals directly from F_iv
    E_cache = {}
    def Eget(j, u):
        key = (j, u)
        if key not in E_cache:
            E_cache[key] = Eiv(j, u, L)
        return E_cache[key]
    rows_fit = list(range(J + 1))
    M = [[Eget(j, u) for j in range(J + 1)] for u in rows_fit]
    lu = lu_factor_iv(M)
    check(lu is not None, 'symmetric basis LU')
    c_basis = lu_solve_iv(lu, [(S, S)] * (J + 1))
    # Convert to dictionary coefficient intervals:
    # sum c_j E_sigma_j = (sum c_j) E0 + sum_{l=1}^J (sum_{j>=l} c_j)(b_l-r_l)
    coeff_iv = []
    tot = (0, 0)
    for c in c_basis:
        tot = iadd(tot, c)
    coeff_iv.append(tot)
    Dlist = []
    for l in range(1, J + 1):
        D = (0, 0)
        for j in range(l, J + 1):
            D = iadd(D, c_basis[j])
        Dlist.append(D)
    for D in Dlist:
        coeff_iv.append(D)       # b_l
    for D in Dlist:
        coeff_iv.append(ineg(D)) # r_l
    # Pick an explicit rational coefficient vector (scaled midpoint) and evaluate
    # its full-grid residual with rigorous intervals.
    coeff_mid = []
    for iv in coeff_iv:
        mid = (iv[0] + iv[1]) // 2
        coeff_mid.append(mid)
    res_ub = Fraction(0)
    res_arg = None
    res_width = 0
    for u in us_full:
        R = (0, 0)
        for j, col in enumerate(cols):
            R = iadd(R, imul(A[(u, col)], (coeff_mid[j], coeff_mid[j])))
        tv = 1 if 0 <= u < L else 0
        R = isub(R, (tv * S, tv * S))
        up = Fraction(iabsmax(R), S)
        if up > res_ub:
            res_ub = up
            res_arg = u
        res_width = max(res_width, iwidth(R))
    dev = Fraction(0)
    for j, col in enumerate(cols):
        sign = 1 if (col[0] == 'E0' or col[0] == 'b') else -1
        D = iabsmax(isub(coeff_iv[j], (sign * S, sign * S)))
        if Fraction(D, S) > dev:
            dev = Fraction(D, S)
    maxcoef = max(abs(x) for x in coeff_mid) / S
    print('  perturbed dictionary vector: max|coeff| upper %.6f | max deviation from paper +-1 %s' %
          (maxcoef, fmt_frac(dev)))
    print('  explicit rational vector (200-digit grid) full-grid residual UB %s (at u=%d) | residual interval max width %s' %
          (fmt_frac(res_ub), res_arg, fmt_frac(Fraction(res_width, S))))
    print('  compare paper +-1 residual UB 5.828019e-24 on all integers; this is a finite-grid fit')
    check(res_ub < Fraction(1, 10**40), 'perturbed vector residual tiny')
    check(dev < Fraction(1, 10**15), 'coefficients close to +-1')
    if K == 8:
        UNIQUE_F[8] = len(F_CACHE)
    FULL_CONTROL[K] = (dev, res_ub, maxcoef)

# ===========================================================================
section('PART 4: Grouped missing-block exact annihilators on full integer grid')
# ===========================================================================
GROUP_RESULTS = {}
KGROUP_LIST = (4, 6, 8)
for K in KGROUP_LIST:
    L = 2 ** K
    J = K + 3
    cols = [('E0', 0)] + [('b', j) for j in range(1, J + 1)] + \
           [('r', j) for j in range(1, J + 1)]
    us_full = list(range(-2, L + 2))
    st_build = stats_snapshot()
    t0 = time.time()
    A = {(u, c): col_iv(c, u, L) for u in us_full for c in cols}
    dt_build = time.time() - t0
    max_w = max(iwidth(v) for v in A.values())
    print('\nK=%d L=%d J=%d | build %.2fs | cumulative F args %d | max col width %s' %
          (K, L, J, dt_build, len(F_CACHE), fmt_scaled(max_w)))
    group_table = []
    total_certs = 0
    total_storage = 0
    max_zwidth = 0
    # --- Missing scale-pair families for m=1..J-1 (all s=J-m missing pairs) ---
    # K=8: only s=1 (missing one pair) is run; full 2^J-2 family omitted.
    m_range = range(1, J) if K <= 6 else [J - 1]
    if K == 8:
        print('  K=8 bounded check: only s=1 missing-pair family (11 certs); '
              's>=2 families require 2046 total blocks and are omitted.')
    for msup in m_range:
        s = J - msup
        st = stats_snapshot()
        t0 = time.time()
        vals = []
        fails = 0
        for bp in itertools.combinations(range(1, J + 1), s):
            block = [('b', j) for j in bp] + [('r', j) for j in bp]
            keep = [c for c in cols if c not in block]
            res = cert_for_keep(keep, us_full, A, L, max_q=12)
            if res is None:
                fails += 1
            else:
                vals.append((res['bound'], bp, res))
                total_certs += 1
                total_storage += cert_storage_bytes(res)
                max_zwidth = max(max_zwidth, res['zwidth'])
        vals.sort(key=lambda x: x[0])
        dt = time.time() - t0
        d = stats_delta(st, stats_snapshot())
        if vals:
            worst_b, worst_bp, worst_res = vals[0]
        else:
            worst_b, worst_bp, worst_res = None, None, None
        print('  missing-pair family m=%d s=%d blocks=%d cert=%d fail=%d | '
              'uniform bound %s at missing %s | %.2fs | %s' %
              (msup, s, len(vals) + fails, len(vals), fails,
               fmt_frac(worst_b) if worst_b is not None else 'NONE',
               worst_bp, dt, fmt_stats(d)))
        if worst_res is not None:
            print('    worst cert: row-pivot |P|=%d q-row u=%d num=%s den upper=%s zwidth=%s' %
                  (worst_res['m'], us_full[worst_res['q']],
                   fmt_scaled(worst_res['num_low']), fmt_frac(Fraction(worst_res['den'], S)),
                   fmt_scaled(worst_res['zwidth'])))
        group_table.append(('pairs', msup, s, len(vals) + fails, len(vals), fails,
                            worst_b, worst_bp, dt))
        check(fails == 0, 'pair block family no failures')
        if vals:
            check(worst_b > 0, 'pair family positive')
    # --- Single-column missing blocks: covers every proper support (all m<=n-1) ---
    st = stats_snapshot()
    t0 = time.time()
    vals = []
    fails = 0
    for c in cols:
        keep = [d for d in cols if d != c]
        res = cert_for_keep(keep, us_full, A, L, max_q=12)
        if res is None:
            fails += 1
        else:
            vals.append((res['bound'], c, res))
            total_certs += 1
            total_storage += cert_storage_bytes(res)
            max_zwidth = max(max_zwidth, res['zwidth'])
    vals.sort(key=lambda x: x[0])
    dt = time.time() - t0
    d = stats_delta(st, stats_snapshot())
    worst_single = vals[0]
    print('  single-column family: blocks=%d cert=%d fail=%d | uniform proper-support bound %s '
          'at missing %s | %.2fs | %s' %
          (len(cols), len(vals), fails, fmt_frac(worst_single[0]),
           worst_single[1], dt, fmt_stats(d)))
    print('    worst cert: |P|=%d q-row u=%d num=%s numwidth=%s den upper=%s zwidth=%s' %
          (worst_single[2]['m'], us_full[worst_single[2]['q']],
           fmt_scaled(worst_single[2]['num_low']),
           fmt_scaled(worst_single[2]['num_width']),
           fmt_frac(Fraction(worst_single[2]['den'], S)),
           fmt_scaled(worst_single[2]['zwidth'])))
    print('  K=%d totals: certificates stored=%d | estimated certificate storage %.1f KiB | max z interval width %s' %
          (K, total_certs, total_storage / 1024.0, fmt_scaled(max_zwidth)))
    check(fails == 0, 'single-column family no failures')
    check(worst_single[0] > 0, 'single-column positive')
    GROUP_RESULTS[K] = {
        'table': group_table, 'single': worst_single,
        'total_certs': total_certs, 'storage': total_storage,
        'max_zwidth': max_zwidth, 'max_col_width': max_w,
    }

# ===========================================================================
section('PART 5: Cost, conditioning, precision and storage ledger')
# ===========================================================================
print('Global interval operation counters:')
print(' ', fmt_stats(STATS))
print('Unique F arguments evaluated (final cumulative):', len(F_CACHE))
print('Per-K unique F arguments (dictionary full-grid builds):', UNIQUE_F)
print('Global max F/column interval width scale P=%d: ~1e-87 observed (Taylor cancellation at x=9).' % P_DIGITS)
for K in (4, 6, 8):
    g = GROUP_RESULTS[K]
    print('K=%d: grouped certs=%d, est storage %.1f KiB, max z interval width %s' %
          (K, g['total_certs'], g['storage'] / 1024.0,
           fmt_scaled(g['max_zwidth'])))
print('Enumeration counts (full per-size missing-pair families, K<=6):')
for K in (4, 6):
    J = K + 3
    counts = [math.comb(J, s) for s in range(1, J)]
    print('  K=%d J=%d: sum_{s=1}^{J-1} C(J,s) = %d = 2^J-2 (blocks); per-support totals C(%d,m) are larger.' %
          (K, J, sum(counts), 2 * K + 7))
J8 = 11
print('  K=8 J=11: sum_{s=1}^{10} C(11,s) = %d = 2^11-2 (omitted; only 11 missing-pair + 23 single-column run).' %
      (2 ** J8 - 2))

# ===========================================================================
section('PART 6: Summary of finite tables and stopping verdict')
# ===========================================================================
for K in (4, 6):
    print('K=%d boundary+exterior U_be per-support table (m, supports, certified, unresolved, min certified bound):' % K)
    for row in BE_RESULTS[K]:
        m, total, cert, none, min_b, med_b, dt = row
        print('  m=%d supports=%d certified=%d unresolved=%d min=%s' %
              (m, total, cert, none, fmt_frac(min_b) if min_b is not None else 'NONE'))
for K in (4, 6, 8):
    print('K=%d grouped missing-pair uniform bounds:' % K)
    for row in GROUP_RESULTS[K]['table']:
        tag, msup, s, blocks, cert, fails, bound, worst_bp, dt = row
        print('  m=%d s=%d blocks=%d fails=%d bound=%s worst_missing=%s' %
              (msup, s, blocks, fails, fmt_frac(bound) if bound is not None else 'NONE', worst_bp))
    print('  single-column proper-support bound: %s (missing %s)' %
          (fmt_frac(GROUP_RESULTS[K]['single'][0]), GROUP_RESULTS[K]['single'][1]))
print('Stopping verdict: STOP asymptotic claim; finite CERT bounds only.')
print('Reason 1: exact support-dependent annihilators are positive in tested blocks,')
print('  but their margins collapse as fine scales are omitted: single-column worst bounds')
print('  K4=%s, K6=%s, K8=%s.' %
      (fmt_frac(GROUP_RESULTS[4]['single'][0]),
       fmt_frac(GROUP_RESULTS[6]['single'][0]),
       fmt_frac(GROUP_RESULTS[8]['single'][0])))
print('Reason 2: unbounded coefficients on the full dictionary fit the finite test')
print('  grid to <= K4:%s, K6:%s, K8:%s, while the full-dictionary' %
      (fmt_frac(FULL_CONTROL[4][1]), fmt_frac(FULL_CONTROL[6][1]),
       fmt_frac(FULL_CONTROL[8][1])))
print('  dual pairing is unresolved/straddles zero at P=200; conditioning/precision is a real obstruction.')
print('Reason 3: grouping by missing blocks needs sum C(J,s)=2^J-2 certificates')
print('  (126, 510, 2046 for K=4,6,8; exponential in K=log2 L), and no uniform block')
print('  lemma with nondegenerate margin was found. C11-18 bounded-amplification')
print('  duals do not cover unbounded coefficients.')
print('No O(n^(1/3)), practical-ECDLP, generic-curve or leading-constant claim.')

print('\nASSERTIONS:', CHECKS['passed'], 'passed,', CHECKS['failed'], 'failed')
print('RUNTIME: %.2f s' % (time.time() - T_START))
sys.exit(1 if CHECKS['failed'] else 0)
