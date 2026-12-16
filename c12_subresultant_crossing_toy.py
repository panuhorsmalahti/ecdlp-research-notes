#!/usr/bin/env python3
"""C12-02: Can a shear + low-order subresultant recover persistent triple
crossings of dual lines without expanding the quadratic product/discriminant?

Deterministic Python 3 stdlib only.  Exact arithmetic over F_1009 and Q
(Fraction).  No external libraries, no randomness outside fixed-seed fixtures.

Objects tested
--------------
Dual lines y = m_i x + c_i.
    P(x,y) = prod_i (y - m_i x - c_i)
    Disc_y P(x) = Res_y(P, P_y) (up to sign) = D_pair(x)^2
    D_pair(x) = prod_{i<j} ((m_i-m_j)x + (c_i-c_j))
    Sres_1(P, P_y) = a1(x) y + a0(x)   (canonical first subresultant)

At a specialization x0, Sres_1(x0,y) vanishes identically iff
deg gcd(P(x0,.), P_y(x0,.)) >= 2, i.e. iff the projection x0 has total
root-multiplicity excess >= 2 (a triple concurrence, or two disjoint double
crossings sharing the projected x-coordinate, or worse).  Therefore the
roots of gcd(a1, a0) are precisely the candidate projected coordinates.
The canonical Sres_1 is computed from its Sylvester-minor determinants,
interpolated at consecutive x-points, without enumerating the C(N,2) pair
differences; direct pair products/enumeration are used only as ground truth
and as the baseline.

The script measures exact degrees, coefficient access and field-operation
counts, applies three shears x' = x + t y along the same fixtures, tracks
crossing trajectories x(t) = x0 + t y0, tests chart failures, duplicate /
parallel / degenerate lines, and recovers/validates six-term relations on a
small elliptic-curve fixture.  No asymptotic O(n^(1/3)) or ECDLP claim is
made: the measured degree growth of Sres_1 is quadratic in the number of
lines, triggering the direction's stopping rule.
"""

from collections import Counter, defaultdict
from fractions import Fraction
import random
import time

START = time.perf_counter()

P_FIELD = 1009          # prime field for exact main toy
T_SHEARS = (0, 1, 2)    # x' = x + t y, y' = y


# ===========================================================================
# Operation counters
# ===========================================================================

class Stats:
    __slots__ = ("mul", "add", "sub", "inv", "special")

    def __init__(self):
        self.mul = 0
        self.add = 0
        self.sub = 0
        self.inv = 0
        self.special = 0

    def total(self):
        return self.mul + self.add + self.sub + self.inv

    def as_dict(self):
        return {"mul": self.mul, "add": self.add, "sub": self.sub,
                "inv": self.inv, "total": self.total()}

    def add_stats(self, other):
        self.mul += other.mul
        self.add += other.add
        self.sub += other.sub
        self.inv += other.inv
        self.special += other.special


def fmt_stats(st):
    return "mul=%d add=%d sub=%d inv=%d total=%d" % (
        st.mul, st.add, st.sub, st.inv, st.total())


# ===========================================================================
# F_p univariate polynomials in x (or any one variable), low -> high
# ===========================================================================

def modinv(a, p):
    a %= p
    if a == 0:
        raise ZeroDivisionError("zero inverse mod %d" % p)
    return pow(a, p - 2, p)


def p_trim(a):
    while a and a[-1] == 0:
        a.pop()
    return a


def p_add(a, b, p, st):
    if not a:
        return b[:]
    if not b:
        return a[:]
    n = max(len(a), len(b))
    res = [0] * n
    la, lb = len(a), len(b)
    for i in range(n):
        av = a[i] if i < la else 0
        bv = b[i] if i < lb else 0
        res[i] = (av + bv) % p
    st.add += n
    return p_trim(res)


def p_sub(a, b, p, st):
    if not b:
        return a[:]
    if not a:
        res = [(-x) % p for x in b]
        st.mul += len(b)
        return p_trim(res)
    n = max(len(a), len(b))
    res = [0] * n
    la, lb = len(a), len(b)
    for i in range(n):
        av = a[i] if i < la else 0
        bv = b[i] if i < lb else 0
        res[i] = (av - bv) % p
    st.sub += n
    return p_trim(res)


def p_mul(a, b, p, st):
    if not a or not b:
        return []
    la, lb = len(a), len(b)
    res = [0] * (la + lb - 1)
    for i, ai in enumerate(a):
        if ai:
            st.mul += lb
            st.add += lb
            for j, bj in enumerate(b):
                if bj:
                    res[i + j] = (res[i + j] + ai * bj) % p
    return p_trim(res)


def p_scale(a, s, p, st):
    s %= p
    if not a or s == 0:
        return []
    if s == 1:
        return a[:]
    st.mul += len(a)
    return p_trim([(x * s) % p for x in a])


def p_divmod(a, b, p, st):
    """Exact polynomial division over F_p. Returns (q, r)."""
    a = p_trim(a[:])
    b = p_trim(b[:])
    if not b:
        raise ZeroDivisionError("poly division by zero")
    db = len(b) - 1
    if len(a) - 1 < db:
        return [], a
    lc_inv = modinv(b[-1], p)
    st.inv += 1
    q = [0] * (len(a) - len(b) + 1)
    while a and len(a) - 1 >= db:
        shift = len(a) - 1 - db
        coeff = (a[-1] * lc_inv) % p
        st.mul += 1
        q[shift] = coeff
        # subtract coeff * x^shift * b
        for j in range(db + 1):
            a[j + shift] = (a[j + shift] - coeff * b[j]) % p
        st.mul += db + 1
        st.sub += db + 1
        p_trim(a)
    return p_trim(q), p_trim(a)


def p_monic(a, p, st):
    a = p_trim(a[:])
    if not a:
        return []
    lc = a[-1] % p
    if lc == 1:
        return a
    inv = modinv(lc, p)
    st.inv += 1
    st.mul += len(a)
    return p_trim([(x * inv) % p for x in a])


def p_gcd(a, b, p, st):
    a = p_trim(a[:])
    b = p_trim(b[:])
    while b:
        _, r = p_divmod(a, b, p, st)
        a, b = b, r
    return p_monic(a, p, st)


def p_deriv(a, p, st):
    if len(a) <= 1:
        return []
    res = [(i * a[i]) % p for i in range(1, len(a))]
    st.mul += len(a) - 1
    return p_trim(res)


def p_eval(a, x, p, st):
    if not a:
        return 0
    acc = a[-1] % p
    for i in range(len(a) - 2, -1, -1):
        acc = (acc * x + a[i]) % p
        st.mul += 1
        st.add += 1
    return acc


def p_equal(a, b):
    return p_trim(a[:]) == p_trim(b[:])


# ===========================================================================
# Interpolation at consecutive nodes 0,1,...,n-1 and modular determinant
# ===========================================================================

def interpolate_consecutive(ys, p, st):
    """Interpolate polynomial through (0,ys[0]),...,(n-1,ys[n-1]) over F_p."""
    n = len(ys)
    if n == 0:
        return []
    if n >= p:
        raise ValueError("need n < p for consecutive-node interpolation")
    d = [y % p for y in ys]
    # divided differences on consecutive nodes: denominator at stage j is j
    for j in range(1, n):
        invj = modinv(j, p)
        st.inv += 1
        for i in range(n - 1, j - 1, -1):
            d[i] = ((d[i] - d[i - 1]) * invj) % p
            st.sub += 1
            st.mul += 1
    # convert Newton basis prod_{m<k}(x-m) to monomial coefficients
    res = [0] * n
    basis = [1]
    for k in range(n):
        ck = d[k]
        if ck:
            st.mul += len(basis)
            st.add += len(basis)
            for i, bv in enumerate(basis):
                res[i] = (res[i] + ck * bv) % p
        if k < n - 1:
            basis = p_mul(basis, [(-k) % p, 1], p, st)
    return p_trim(res)


def det_mod(mat, p, st):
    """Determinant by Gaussian elimination over F_p (row pivoting)."""
    n = len(mat)
    det = 1
    sign = 1
    for k in range(n):
        piv_row = k
        while piv_row < n and mat[piv_row][k] % p == 0:
            piv_row += 1
        if piv_row == n:
            return 0
        if piv_row != k:
            mat[k], mat[piv_row] = mat[piv_row], mat[k]
            sign = -sign
        rowk = mat[k]
        piv = rowk[k] % p
        det = (det * piv) % p
        st.mul += 1
        invp = modinv(piv, p)
        st.inv += 1
        w = n - k - 1
        for i in range(k + 1, n):
            rowi = mat[i]
            aik = rowi[k] % p
            if aik:
                factor = (aik * invp) % p
                st.mul += 1
                for j in range(k + 1, n):
                    rowi[j] = (rowi[j] - factor * rowk[j]) % p
                st.mul += w
                st.sub += w
                rowi[k] = 0
    if sign < 0:
        det = (-det) % p
    return det


# ===========================================================================
# Dense line product, derivative, resultant, discriminant, square root
# ===========================================================================

def build_P_dense(lines, p, st):
    """Return coeffs[i] = poly_x coefficient of y^i in prod(y - m x - c)."""
    coeffs = [[1]]
    for line in lines:
        m, c = line[0], line[1]
        if m is None:
            raise ValueError("vertical line in y=m x+c chart")
        lin = [(-c) % p, (-m) % p]   # -(m x + c)
        new = [[] for _ in range(len(coeffs) + 1)]
        for i, poly in enumerate(coeffs):
            # y * poly contributes to y^(i+1)
            new[i + 1] = p_add(new[i + 1], poly, p, st)
            # -(m x+c) * poly contributes to y^i
            prod = p_mul(poly, lin, p, st)
            new[i] = p_add(new[i], prod, p, st)
        coeffs = new
    return coeffs


def dense_monomial_count(coeffs):
    return sum(len(poly) for poly in coeffs)


def eval_P_coeffs(coeffs, x, p, st):
    return [p_eval(poly, x, p, st) for poly in coeffs]


def deriv_y_values(vals, p, st):
    """Numeric y-derivative of polynomial given by coefficients vals[0..N]."""
    out = [((i + 1) * vals[i + 1]) % p for i in range(len(vals) - 1)]
    st.mul += max(0, len(vals) - 1)
    return p_trim(out)


def numeric_sylvester_resultant(f, g, p, st):
    """Resultant of numeric (in y) polynomials f,g via Sylvester determinant."""
    f = p_trim(f[:])
    g = p_trim(g[:])
    if not f or not g:
        return 0
    m = len(f) - 1
    n = len(g) - 1
    if m == 0:
        # Res(constant a, g) = a^(deg g)
        return pow(f[0], n, p)
    if n == 0:
        return pow(g[0], m, p)
    size = m + n
    mat = [[0] * size for _ in range(size)]
    # f-block: n rows, row r corresponds to y^(n-1-r) f, col c -> f[m+r-c]
    for r in range(n):
        row = mat[r]
        for c in range(size):
            idx = m + r - c
            if 0 <= idx <= m:
                row[c] = f[idx] % p
    # g-block: m rows, row t corresponds to y^(m-1-t) g, col c -> g[n+t-c]
    for t in range(m):
        row = mat[n + t]
        for c in range(size):
            idx = n + t - c
            if 0 <= idx <= n:
                row[c] = g[idx] % p
    return det_mod(mat, p, st)


def disc_interp(coeffs, N, p, st):
    """Disc_y P as polynomial in x via evaluation/interpolation of Res_y."""
    deg_disc = N * (N - 1)
    ns = deg_disc + 1
    ys = []
    for x0 in range(ns):
        fv = eval_P_coeffs(coeffs, x0, p, st)
        gv = deriv_y_values(fv, p, st)
        res = numeric_sylvester_resultant(fv, gv, p, st)
        ys.append(res)
    disc = interpolate_consecutive(ys, p, st)
    if (N * (N - 1) // 2) % 2 == 1:
        disc = [(-c) % p for c in disc]
        disc = p_trim(disc)
    return disc, ns


def poly_sqrt(disc, p, st):
    """Polynomial square root of an exact square over F_p (leading-root branch)."""
    disc = p_trim(disc[:])
    if not disc:
        return None, "Disc is the zero polynomial (duplicate/coincident line?)"
    deg = len(disc) - 1
    if deg % 2 == 1:
        return None, "odd degree"
    m = deg // 2
    lead = disc[-1] % p
    s = None
    tries = 0
    for cand in range(p):
        tries += 1
        if (cand * cand) % p == lead:
            s = cand
            break
    st.mul += tries
    if s is None:
        return None, "leading coefficient not a square"
    if s == 0:
        return None, "zero leading coefficient"
    d = [0] * (m + 1)
    d[m] = s
    inv2s = modinv((2 * s) % p, p)
    st.inv += 1
    for k in range(m - 1, -1, -1):
        target_idx = m + k
        cval = disc[target_idx] if target_idx < len(disc) else 0
        acc = 0
        cnt = 0
        for i in range(k + 1, m):
            j = m + k - i
            if k + 1 <= j <= m - 1:
                acc = (acc + d[i] * d[j]) % p
                cnt += 1
        st.mul += cnt
        st.add += cnt
        d[k] = ((cval - acc) * inv2s) % p
        st.sub += 1
        st.mul += 1
    d = p_trim(d)
    chk = p_mul(d, d, p, st)
    if not p_equal(chk, disc):
        return None, "computed sqrt does not square to Disc"
    return d, "ok"


def direct_pair_D(lines, p, st):
    """D_pair(x) = prod_{i<j} ((m_i-m_j)x + (c_i-c_j)). Ground truth."""
    N = len(lines)
    D = [1]
    for i in range(N):
        mi, ci = lines[i][0], lines[i][1]
        for j in range(i + 1, N):
            mj, cj = lines[j][0], lines[j][1]
            dm = (mi - mj) % p
            dc = (ci - cj) % p
            st.sub += 2
            D = p_mul(D, [dc, dm], p, st)
    return p_trim(D)


# ===========================================================================
# Direct pair enumeration baseline and incidence checks
# ===========================================================================

def intersection_x_y(li, lj, p, st):
    mi, ci = li[0], li[1]
    mj, cj = lj[0], lj[1]
    dm = (mi - mj) % p
    if dm == 0:
        return None
    st.sub += 1
    inv = modinv(dm, p)
    st.inv += 1
    x = ((cj - ci) * inv) % p
    st.sub += 1
    st.mul += 1
    y = (mi * x + ci) % p
    st.mul += 1
    st.add += 1
    return x, y


def enumerate_crossings(lines, p, st=None):
    """Direct O(N^2) pair enumeration baseline."""
    N = len(lines)
    points = defaultdict(set)
    parallel = []
    pair_count = 0
    for i in range(N):
        mi, ci = lines[i][0], lines[i][1]
        for j in range(i + 1, N):
            pair_count += 1
            mj, cj = lines[j][0], lines[j][1]
            dm = (mi - mj) % p
            if dm == 0:
                parallel.append((i, j, (ci - cj) % p == 0))
                if st:
                    st.sub += 1
                continue
            if st:
                st.sub += 2
                inv = modinv(dm, p)
                st.inv += 1
                x = ((cj - ci) * inv) % p
                st.mul += 1
                y = (mi * x + ci) % p
                st.mul += 1
                st.add += 1
            else:
                inv = modinv(dm, p)
                x = ((cj - ci) * inv) % p
                y = (mi * x + ci) % p
            key = (x, y)
            points[key].add(i)
            points[key].add(j)
    triples = []
    for (x, y), idxs in points.items():
        if len(idxs) >= 3:
            triples.append(((x, y), sorted(idxs)))
    triples.sort()
    xmap = defaultdict(set)
    for (x, y) in points:
        xmap[x].add(y)
    coincident_x = {x: sorted(ys) for x, ys in xmap.items() if len(ys) >= 2}
    return {
        "pair_count": pair_count,
        "n_points": len(points),
        "points": points,
        "parallel": parallel,
        "triples": triples,
        "coincident_x": coincident_x,
        "x_crossing_set": sorted(xmap.keys()),
    }


def verify_incidence(lines, x0, p, st):
    vals = []
    for i, line in enumerate(lines):
        yv = (line[0] * x0 + line[1]) % p
        st.mul += 1
        st.add += 1
        vals.append((yv, i))
    groups = defaultdict(list)
    for yv, i in vals:
        groups[yv].append(i)
    return {y: idxs for y, idxs in groups.items() if len(idxs) >= 2}


def lift_candidate(coeffs, lines, x0, p, st):
    """Specialized gcd reconstruction + root lifting + direct incidence check."""
    fv = eval_P_coeffs(coeffs, x0, p, st)
    dv = deriv_y_values(fv, p, st)
    gy = p_gcd(fv, dv, p, st)
    deg_g = len(gy) - 1 if gy else -1
    roots_y = p_roots_and_mults(gy, p, st)
    groups = verify_incidence(lines, x0, p, st)
    return {
        "x": x0,
        "gcd_y_deg": deg_g,
        "gcd_y": gy,
        "lifted_roots_y": roots_y,
        "incidence_groups": groups,
        "triple_groups": {y: idxs for y, idxs in groups.items() if len(idxs) >= 3},
    }


# ===========================================================================
# First subresultant Sres_1(P, P_y) = a1(x) y + a0(x)
# ===========================================================================

def sres1_interp(coeffs, N, p, st):
    """Canonical Sres_1 via Sylvester minors at consecutive x, interpolated.

    For f = P (deg_y N), g = P_y (deg_y N-1), kept rows of the Sylvester
    matrix are the first N-2 f-block rows and first N-1 g-block rows
    (r = 2N-3 rows).  With columns indexed from the highest power,
        a1 = det(columns 0..r-1),
        a0 = det(columns 0..r-2 plus column r).
    Degree bounds in x: deg a1 <= (N-1)(N-2), deg a0 <= (N-1)(N-2)+1.
    """
    d1 = (N - 1) * (N - 2)
    d0 = d1 + 1
    ns = d0 + 1                      # = (N-1)(N-2)+2 samples
    r = 2 * N - 3                    # determinant size
    full_cols = 2 * N - 1
    ys1 = []
    ys0 = []
    for x0 in range(ns):
        fv = eval_P_coeffs(coeffs, x0, p, st)
        gv = deriv_y_values(fv, p, st)
        if len(fv) < N + 1:
            fv = fv + [0] * (N + 1 - len(fv))
        if len(gv) < N:
            gv = gv + [0] * (N - len(gv))
        rows = []
        # f-block top rows r_idx=0..N-3: col c -> fv[N + r_idx - c]
        for r_idx in range(N - 2):
            row = [0] * full_cols
            for c in range(full_cols):
                idx = N + r_idx - c
                if 0 <= idx <= N:
                    row[c] = fv[idx]
            rows.append(row)
        # g-block top rows t=0..N-2: col c -> gv[N-1+t-c]
        for t in range(N - 1):
            row = [0] * full_cols
            for c in range(full_cols):
                idx = N - 1 + t - c
                if 0 <= idx <= N - 1:
                    row[c] = gv[idx]
            rows.append(row)
        # leading coefficient y^1: columns 0..r-1
        A1 = [row[:r] for row in rows]
        # constant coefficient: columns 0..r-2 plus column r
        A0 = [row[:r - 1] + [row[r]] for row in rows]
        ys1.append(det_mod(A1, p, st))
        ys0.append(det_mod(A0, p, st))
    a1 = interpolate_consecutive(ys1, p, st)
    a0 = interpolate_consecutive(ys0, p, st)
    return a1, a0, ns, r


def euclid_last_linear(fv, gv, p, st):
    """Last nonzero degree <=1 remainder in Euclidean PRS of fv,gv over F_p[y]."""
    a = p_trim(fv[:])
    b = p_trim(gv[:])
    last_lin = None
    while b:
        _, r = p_divmod(a, b, p, st)
        if len(r) - 1 == 1:
            last_lin = r
        a, b = b, r
    return last_lin


def check_sres_ratio(coeffs, a1, a0, N, p, st, x0):
    """At generic numeric x0, verify a0/a1 equals the linear PRS remainder root."""
    fv = eval_P_coeffs(coeffs, x0, p, st)
    gv = deriv_y_values(fv, p, st)
    lin = euclid_last_linear(fv, gv, p, st)
    if lin is None:
        return None
    u, v = lin[0], lin[1]  # linear = v*y + u
    val1 = p_eval(a1, x0, p, st)
    val0 = p_eval(a0, x0, p, st)
    # roots: -val0/val1 vs -u/v  => val0*v == val1*u
    lhs = (val0 * v) % p
    rhs = (val1 * u) % p
    st.mul += 2
    return lhs == rhs


# ===========================================================================
# Root finding / candidate handling
# ===========================================================================

def p_roots_and_mults(poly, p, st):
    """All roots in F_p with multiplicities (scan + exact division)."""
    poly = p_trim(poly[:])
    deg = len(poly) - 1
    if deg <= 0:
        return []
    work = poly[:]
    roots = []
    for x in range(p):
        val = p_eval(work, x, p, st)
        if val != 0:
            continue
        # synthetic division repeatedly by (X - x)
        mult = 0
        while True:
            q, r = p_divmod(work, [(-x) % p, 1], p, st)
            if r:
                break
            work = q
            mult += 1
            if not work:
                break
        roots.append((x, mult))
        if len(work) <= 1:
            break
    return roots


def apply_shear(lines, t, p, st):
    """(x,y) -> (x' = x + t y, y' = y). Line y=m x+c -> y'=m' x'+c'."""
    new_lines = []
    bad = []
    for idx, line in enumerate(lines):
        m, c = line[0], line[1]
        if m is None:
            bad.append(idx)
            new_lines.append(line)
            continue
        den = (1 + t * m) % p
        st.mul += 1
        st.add += 1
        if den == 0:
            bad.append(idx)
            new_lines.append(line)
            continue
        inv = modinv(den, p)
        st.inv += 1
        m2 = (m * inv) % p
        c2 = (c * inv) % p
        st.mul += 2
        meta = line[2] if len(line) > 2 else None
        new_lines.append((m2, c2, meta))
    return new_lines, (len(bad) == 0), bad


def forbidden_shear_values(lines, p):
    bad = set()
    for line in lines:
        m = line[0]
        if m is None:
            continue
        if m % p != 0:
            bad.add((-modinv(m, p)) % p)
    return bad


def chart_report(lines, p):
    """Pre-flight chart check for y = m x + c representation."""
    vertical = []
    finite = []
    for idx, line in enumerate(lines):
        m = line[0]
        if m is None:
            vertical.append(idx)
        else:
            finite.append(idx)
    dup = []
    parallel = []
    n = len(finite)
    for ai in range(n):
        i = finite[ai]
        mi, ci = lines[i][0] % p, lines[i][1] % p
        for aj in range(ai + 1, n):
            j = finite[aj]
            mj, cj = lines[j][0] % p, lines[j][1] % p
            if mi == mj:
                if ci == cj:
                    dup.append((i, j))
                else:
                    parallel.append((i, j))
    return {
        "vertical": vertical,
        "duplicate_pairs": dup,
        "parallel_pairs": parallel,
        "good": (not vertical and not dup and not parallel),
    }


def match_persistent_candidates(cand_lists, shears, p):
    """Fit affine x(t)=alpha+beta*t through candidate lists at 3 distinct shears."""
    if any(not lst for lst in cand_lists):
        return []
    t0, t1 = shears[0], shears[1]
    inv_dt = modinv((t1 - t0) % p, p)
    out = []
    rest = list(zip(shears[2:], cand_lists[2:]))
    for x0 in cand_lists[0]:
        for x1 in cand_lists[1]:
            beta = ((x1 - x0) * inv_dt) % p
            alpha = (x0 - beta * t0) % p
            ok = True
            for t, lst in rest:
                if ((alpha + beta * t) % p) not in lst:
                    ok = False
                    break
            if ok:
                out.append((alpha, beta))
    return sorted(set(out))


# ===========================================================================
# Elliptic curve toy over F_1009
# ===========================================================================

EC_P = 1009
EC_A = 1
EC_B = 14
EC_R = 1013          # prime order of E(F_1009): y^2 = x^3 + x + 14
EC_W = 731           # toy secret scalar w: Q = w G


def ec_neg(pt, p):
    if pt is None:
        return None
    return (pt[0], (-pt[1]) % p)


def ec_add(Pt, Qt, p, a):
    if Pt is None:
        return Qt
    if Qt is None:
        return Pt
    x1, y1 = Pt
    x2, y2 = Qt
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        # doubling
        num = (3 * x1 * x1 + a) % p
        den = (2 * y1) % p
        if den == 0:
            return None
        lam = (num * modinv(den, p)) % p
    else:
        lam = ((y2 - y1) * modinv((x2 - x1) % p, p)) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_mul(k, Pt, p, a):
    k %= EC_R
    result = None
    addend = Pt
    while k:
        if k & 1:
            result = ec_add(result, addend, p, a)
        addend = ec_add(addend, addend, p, a)
        k >>= 1
    return result


def ec_enumerate_points(p, a, b):
    sq = defaultdict(list)
    for y in range(p):
        sq[(y * y) % p].append(y)
    pts = [None]
    for x in range(p):
        rhs = (x * x * x + a * x + b) % p
        for y in sq.get(rhs, []):
            pts.append((x, y))
    return pts


_EC_PTS = ec_enumerate_points(EC_P, EC_A, EC_B)
_EC_G = None
for _pt in _EC_PTS:
    if _pt is not None and _pt[0] > 0:
        _EC_G = _pt
        break
assert len(_EC_PTS) == EC_R and ec_mul(EC_R, _EC_G, EC_P, EC_A) is None


def point_from_label(label, w=EC_W):
    s = (label[0] + label[1] * w) % EC_R
    return ec_mul(s, _EC_G, EC_P, EC_A)


def scalar_of_label(label, w=EC_W):
    return (label[0] + label[1] * w) % EC_R


def rand_label(rng):
    return (rng.randrange(EC_R), rng.randrange(EC_R))


def build_curve_fixture_from_labels(colors):
    """colors: dict color -> list of 3 labels.  Return lines with metadata."""
    points = {}
    for col, labels in colors.items():
        pts = [point_from_label(lbl) for lbl in labels]
        if any(pt is None for pt in pts):
            return None, "list point at infinity"
        points[col] = pts
    allpts = [pt for col in colors for pt in points[col]]
    if len(set(allpts)) != len(allpts):
        return None, "list points collide"
    lines = []
    pairs = ((0, 1), (0, 2), (1, 2))
    for col in ("A", "B", "C"):
        labels = colors[col]
        pts = points[col]
        for (i, j) in pairs:
            R = ec_add(pts[i], pts[j], EC_P, EC_A)
            if R is None:
                return None, "pair sum at infinity"
            lbl_sum = ((labels[i][0] + labels[j][0]) % EC_R,
                       (labels[i][1] + labels[j][1]) % EC_R)
            m = R[0] % EC_P
            c = (-R[1]) % EC_P
            meta = {
                "color": col,
                "pair": (i, j),
                "labels": (labels[i], labels[j]),
                "label_sum": lbl_sum,
                "point": R,
            }
            lines.append((m, c, meta))
    if len(set((ln[0], ln[1]) for ln in lines)) != len(lines):
        return None, "duplicate dual line"
    return lines, "ok"


def fixture_shear_profile(lines, shears, p):
    """Check chart/generic conditions across shears using direct enumeration."""
    prof = []
    for t in shears:
        st0 = Stats()
        Lt, ok, bad = apply_shear(lines, t, p, st0)
        if not ok:
            return None
        en = enumerate_crossings(Lt, p)
        if en["parallel"]:
            return None
        prof.append({
            "t": t,
            "n_points": en["n_points"],
            "triples": [(pt, idxs) for pt, idxs in en["triples"]],
            "coincident_x": en["coincident_x"],
            "en": en,
        })
    return prof


def check_triple_geometry(lines, pair_indices, p):
    """Return triple point and verify all pairs_indices lines pass through it."""
    i0, j0 = pair_indices[0], pair_indices[1]
    pt = intersection_x_y(lines[i0], lines[j0], p, Stats())
    if pt is None:
        return None
    x0, y0 = pt
    for idx in pair_indices:
        m, c = lines[idx][0], lines[idx][1]
        if (m * x0 + c) % p != y0:
            return None
    return pt


# ===========================================================================
# Fixture builders (fixed seeds, deterministic retries)
# ===========================================================================

def make_planted_triple(seed=1202, zero_target=False, max_attempts=5000):
    """Elliptic fixture with one planted cross-color six-term relation."""
    for att in range(max_attempts):
        rng = random.Random(seed * 100003 + att)
        if zero_target:
            def lab():
                return (rng.randrange(1, EC_R), 0)
        else:
            def lab():
                return rand_label(rng)
        A = [lab() for _ in range(3)]
        B = [lab() for _ in range(3)]
        C0 = lab()
        # plant pair (A0,A1), (B0,B1), (C0,C1) summing to O
        s_known = (scalar_of_label(A[0]) + scalar_of_label(A[1]) +
                   scalar_of_label(B[0]) + scalar_of_label(B[1]) +
                   scalar_of_label(C0)) % EC_R
        target_s = (-s_known) % EC_R
        if zero_target:
            c1 = 0
            a1 = target_s
        else:
            c1 = rng.randrange(EC_R)
            a1 = (target_s - c1 * EC_W) % EC_R
        C1 = (a1, c1)
        C2 = lab()
        C = [C0, C1, C2]
        # total six-term coefficients for planted pair
        six = [A[0], A[1], B[0], B[1], C0, C1]
        A_tot = sum(z[0] for z in six) % EC_R
        C_tot = sum(z[1] for z in six) % EC_R
        assert (A_tot + C_tot * EC_W) % EC_R == 0
        if zero_target:
            if C_tot != 0 or A_tot != 0:
                continue
        else:
            if C_tot == 0:
                continue
        lines, msg = build_curve_fixture_from_labels({"A": A, "B": B, "C": C})
        if lines is None:
            continue
        cr = chart_report(lines, EC_P)
        if not cr["good"]:
            continue
        bad_t = forbidden_shear_values(lines, EC_P)
        if any(t in bad_t for t in T_SHEARS):
            continue
        prof = fixture_shear_profile(lines, T_SHEARS, EC_P)
        if prof is None:
            continue
        # line indices: A pairs 0,1,2 (01,02,12); B 3,4,5; C 6,7,8
        triple_idx = [0, 3, 6]  # A(0,1), B(0,1), C(0,1)
        ok = True
        for pr in prof:
            if len(pr["triples"]) != 1:
                ok = False
                break
            if pr["triples"][0][1] != triple_idx:
                ok = False
                break
            if pr["coincident_x"]:
                ok = False
                break
        if not ok:
            continue
        x0, y0 = check_triple_geometry(lines, triple_idx, EC_P)
        # also track an ordinary crossing (lines 1 and 4)
        m1, c1v = lines[1][0], lines[1][1]
        m4, c4v = lines[4][0], lines[4][1]
        xo = ((c4v - c1v) * modinv((m1 - m4) % EC_P, EC_P)) % EC_P
        yo = (m1 * xo + c1v) % EC_P
        return {
            "name": "zero_target_cross" if zero_target else "planted_triple",
            "kind": "elliptic",
            "lines": lines,
            "colors": {"A": A, "B": B, "C": C},
            "attempts": att + 1,
            "expected_triple_idx": triple_idx,
            "triple_point": (x0, y0),
            "tracked": [
                {"label": "planted triple", "pair": (0, 3), "point": (x0, y0),
                 "line_indices": triple_idx},
                {"label": "ordinary crossing", "pair": (1, 4), "point": (xo, yo),
                 "line_indices": [1, 4]},
            ],
            "six_labels": six,
            "six_A_total": A_tot,
            "six_C_total": C_tot,
        }
    raise RuntimeError("failed to build planted fixture")


def make_generic_elliptic(seed=1203, max_attempts=5000):
    for att in range(max_attempts):
        rng = random.Random(seed * 100003 + att)
        colors = {col: [rand_label(rng) for _ in range(3)] for col in ("A", "B", "C")}
        lines, msg = build_curve_fixture_from_labels(colors)
        if lines is None:
            continue
        cr = chart_report(lines, EC_P)
        if not cr["good"]:
            continue
        bad_t = forbidden_shear_values(lines, EC_P)
        if any(t in bad_t for t in T_SHEARS):
            continue
        prof = fixture_shear_profile(lines, T_SHEARS, EC_P)
        if prof is None:
            continue
        ok = True
        for pr in prof:
            if pr["triples"] or pr["coincident_x"] or pr["n_points"] != 36:
                ok = False
                break
        if not ok:
            continue
        # tracked ordinary crossings
        tracked = []
        for pair in [(0, 4), (1, 5)]:
            i, j = pair
            mi, ci = lines[i][0], lines[i][1]
            mj, cj = lines[j][0], lines[j][1]
            xo = ((cj - ci) * modinv((mi - mj) % EC_P, EC_P)) % EC_P
            yo = (mi * xo + ci) % EC_P
            tracked.append({"label": "ordinary crossing %s" % (pair,),
                            "pair": pair, "point": (xo, yo), "line_indices": list(pair)})
        return {
            "name": "generic_arrangement",
            "kind": "elliptic",
            "lines": lines,
            "colors": colors,
            "attempts": att + 1,
            "expected_triple_idx": None,
            "triple_point": None,
            "tracked": tracked,
            "six_labels": None,
            "six_A_total": None,
            "six_C_total": None,
        }
    raise RuntimeError("failed to build generic fixture")


def make_monochrome_triple(seed=1204, max_attempts=5000):
    for att in range(max_attempts):
        rng = random.Random(seed * 100003 + att)
        A0 = rand_label(rng)
        A1 = rand_label(rng)
        s2 = (-(scalar_of_label(A0) + scalar_of_label(A1))) % EC_R
        c2 = rng.randrange(EC_R)
        a2 = (s2 - c2 * EC_W) % EC_R
        A2 = (a2, c2)
        A = [A0, A1, A2]
        B = [rand_label(rng) for _ in range(3)]
        C = [rand_label(rng) for _ in range(3)]
        lines, msg = build_curve_fixture_from_labels({"A": A, "B": B, "C": C})
        if lines is None:
            continue
        cr = chart_report(lines, EC_P)
        if not cr["good"]:
            continue
        bad_t = forbidden_shear_values(lines, EC_P)
        if any(t in bad_t for t in T_SHEARS):
            continue
        prof = fixture_shear_profile(lines, T_SHEARS, EC_P)
        if prof is None:
            continue
        triple_idx = [0, 1, 2]  # all three A-pairs
        ok = True
        for pr in prof:
            if len(pr["triples"]) != 1 or pr["triples"][0][1] != triple_idx:
                ok = False
                break
            if pr["coincident_x"]:
                ok = False
                break
        if not ok:
            continue
        pt = check_triple_geometry(lines, triple_idx, EC_P)
        return {
            "name": "monochrome_triple",
            "kind": "elliptic",
            "lines": lines,
            "colors": {"A": A, "B": B, "C": C},
            "attempts": att + 1,
            "expected_triple_idx": triple_idx,
            "triple_point": pt,
            "tracked": [
                {"label": "monochrome triple", "pair": (0, 1), "point": pt,
                 "line_indices": triple_idx},
            ],
            "six_labels": None,
            "six_A_total": None,
            "six_C_total": None,
        }
    raise RuntimeError("failed to build monochrome fixture")


def make_equal_projection_fixture(seed=1205, max_attempts=20000):
    """Abstract F_p arrangement: two disjoint pairs cross at x=0, y=1 and y=2."""
    p = P_FIELD
    base = [
        (3 % p, 1 % p, None),           # y = 3x + 1   } meet at (0,1)
        ((-3) % p, 1 % p, None),        # y = -3x + 1  }
        (5 % p, 2 % p, None),           # y = 5x + 2   } meet at (0,2)
        ((-5) % p, 2 % p, None),        # y = -5x + 2  }
    ]
    tracked = [
        {"label": "disjoint crossing 1", "pair": (0, 1), "point": (0, 1),
         "line_indices": [0, 1]},
        {"label": "disjoint crossing 2", "pair": (2, 3), "point": (0, 2),
         "line_indices": [2, 3]},
    ]
    fixed_slopes = {ln[0] for ln in base}
    for att in range(max_attempts):
        rng = random.Random(seed * 100003 + att)
        lines = list(base)
        used_slopes = set(fixed_slopes)
        while len(lines) < 9:
            m = rng.randrange(1, p)
            c = rng.randrange(0, p)
            if m in used_slopes or m in (0, (-1) % p, (-modinv(2, p)) % p):
                continue
            used_slopes.add(m)
            lines.append((m, c, None))
        cr = chart_report(lines, p)
        if not cr["good"]:
            continue
        bad_t = forbidden_shear_values(lines, p)
        if any(t in bad_t for t in T_SHEARS):
            continue
        prof = fixture_shear_profile(lines, T_SHEARS, p)
        if prof is None:
            continue
        # t=0: no triples; exactly coincident x=0 with ys [1,2]
        p0 = prof[0]
        if p0["triples"]:
            continue
        if p0["coincident_x"] != {0: [1, 2]}:
            continue
        # t=1,2: no triples, no coincident projections
        ok = True
        for pr in prof[1:]:
            if pr["triples"] or pr["coincident_x"]:
                ok = False
                break
        if not ok:
            continue
        return {
            "name": "equal_projection_disjoint",
            "kind": "abstract",
            "lines": lines,
            "colors": None,
            "attempts": att + 1,
            "expected_triple_idx": None,
            "triple_point": None,
            "tracked": tracked,
            "six_labels": None,
            "six_A_total": None,
            "six_C_total": None,
        }
    raise RuntimeError("failed to build equal-projection fixture")


# ===========================================================================
# Analysis of a good-chart fixture along three shears
# ===========================================================================

def analyze_fixture(fixture, p, shears=T_SHEARS, verbose=True):
    lines0 = fixture["lines"]
    N = len(lines0)
    name = fixture["name"]
    out = {"name": name, "N": N, "shears": []}
    if verbose:
        print("\n" + "=" * 78)
        print("FIXTURE: %s   (N=%d lines, attempts=%d, kind=%s)" % (
            name, N, fixture["attempts"], fixture["kind"]))
        print("=" * 78)
        cr = chart_report(lines0, p)
        print("  chart pre-flight: good=%s vertical=%s duplicate_pairs=%s parallel_pairs=%s" % (
            cr["good"], cr["vertical"], cr["duplicate_pairs"], cr["parallel_pairs"]))
        bad_t = sorted(forbidden_shear_values(lines0, p))
        print("  forbidden shear values (1+t*m_i=0): %d value(s); T=%s safe=%s" % (
            len(bad_t), list(shears), all(t not in bad_t for t in shears)))
        if fixture["tracked"]:
            print("  tracked crossings (ground truth): " + "; ".join(
                "%s at (%d,%d) via lines%s" % (tr["label"], tr["point"][0], tr["point"][1],
                                               tr["line_indices"])
                for tr in fixture["tracked"]))

    for t in shears:
        st_sh = Stats()
        Lt, ok, bad = apply_shear(lines0, t, p, st_sh)
        assert ok, "shear %d unexpectedly hit chart failure %s" % (t, bad)
        # tracked trajectories x(t)=x0+t*y0, y(t)=y0
        track_rows = []
        for tr in fixture["tracked"]:
            i, j = tr["pair"]
            mi, ci = Lt[i][0], Lt[i][1]
            mj, cj = Lt[j][0], Lt[j][1]
            got_x = ((cj - ci) * modinv((mi - mj) % p, p)) % p
            got_y = (mi * got_x + ci) % p
            x0, y0 = tr["point"]
            exp_x = (x0 + t * y0) % p
            exp_y = y0 % p
            track_rows.append({
                "label": tr["label"], "expected": (exp_x, exp_y),
                "observed": (got_x, got_y),
                "match": (got_x == exp_x and got_y == exp_y),
            })

        # ---- Sres_1 route ------------------------------------------------
        st_p_s = Stats()
        coeffs_s = build_P_dense(Lt, p, st_p_s)
        P_mon = dense_monomial_count(coeffs_s)
        st_sr = Stats()
        a1, a0, ns, rsize = sres1_interp(coeffs_s, N, p, st_sr)
        deg_a1 = len(a1) - 1 if a1 else -1
        deg_a0 = len(a0) - 1 if a0 else -1
        coeffs_sres1 = (len(a1) if a1 else 0) + (len(a0) if a0 else 0)
        st_content = Stats()
        g_sr = p_gcd(a1, a0, p, st_content)
        deg_g_sr = len(g_sr) - 1 if g_sr else -1
        roots_sr = p_roots_and_mults(g_sr, p, st_content)
        cand_x_sr = sorted(r for r, _ in roots_sr)
        # lift candidates
        st_lift = Stats()
        lifts = []
        for x0 in cand_x_sr:
            lifts.append(lift_candidate(coeffs_s, Lt, x0, p, st_lift))
        # ratio check at a generic point
        st_chk = Stats()
        xchk = ns + 13
        if xchk >= p:
            xchk = 7
        ratio_ok = check_sres_ratio(coeffs_s, a1, a0, N, p, st_chk, xchk)

        # ---- Dense discriminant / square-root / gcd route ---------------
        st_dense = Stats()
        st_p_d = Stats()
        coeffs_d = build_P_dense(Lt, p, st_p_d)
        st_disc = Stats()
        disc, ns_disc = disc_interp(coeffs_d, N, p, st_disc)
        st_sqrt = Stats()
        D_sqrt, sqrt_msg = poly_sqrt(disc, p, st_sqrt)
        st_dgcd = Stats()
        if D_sqrt is not None:
            Dp = p_deriv(D_sqrt, p, st_dgcd)
            h = p_gcd(D_sqrt, Dp, p, st_dgcd)
            deg_h = len(h) - 1 if h else -1
            h_roots = p_roots_and_mults(h, p, st_dgcd)
            h_x = sorted(r for r, _ in h_roots)
        else:
            deg_h = -1
            h_roots = []
            h_x = []
        st_dense.add_stats(st_p_d)
        st_dense.add_stats(st_disc)
        st_dense.add_stats(st_sqrt)
        st_dense.add_stats(st_dgcd)

        # ---- direct pair baseline + ground truth ------------------------
        st_pair = Stats()
        D_pair = direct_pair_D(Lt, p, st_pair)
        D_pair_sq = p_mul(D_pair, D_pair, p, Stats())
        en = enumerate_crossings(Lt, p, st_pair)
        disc_ok = p_equal(disc, D_pair_sq) or (
            p_trim(disc[:]) == p_trim([(-x) % p for x in D_pair_sq]))
        # check exact equality (sign should already be fixed)
        disc_exact = p_equal(disc, D_pair_sq)
        sqrt_matches_pair = (D_sqrt is not None and (
            p_equal(D_sqrt, D_pair) or
            p_equal(D_sqrt, [(-x) % p for x in D_pair])))
        # note: D_pair may have leading coefficient not monic; sqrt branch
        # chooses first root of leading coeff^2; compare up to scalar sign.
        if D_sqrt is not None and D_pair:
            # verify root sets by checking D_sqrt proportional to D_pair
            # (both square to same disc, so one of +-D_pair if domains)
            pass

        # ---- compare candidate sets -------------------------------------
        roots_match_disc = (cand_x_sr == h_x)
        # verify specialization gcd degree at candidates and at x=9 (if not candidate)
        lift_ok = True
        for lf in lifts:
            if lf["gcd_y_deg"] < 2:
                lift_ok = False
        # persisted across 3 shears computed after loop

        row = {
            "t": t,
            "shear_stats": st_sh.as_dict(),
            "track": track_rows,
            "P_monomials": P_mon,
            "a1_deg": deg_a1, "a0_deg": deg_a0,
            "sres1_coeffs": coeffs_sres1,
            "sres_samples": ns, "sres_det_size": rsize,
            "sres_ops_buildP": st_p_s.as_dict(),
            "sres_ops_sres": st_sr.as_dict(),
            "sres_ops_total": (lambda a, b: {k: a[k] + b[k] for k in a})(
                st_p_s.as_dict(), st_sr.as_dict()),
            "content_deg": deg_g_sr,
            "content_roots": roots_sr,
            "cand_x": cand_x_sr,
            "lift": lifts,
            "lift_ops": st_lift.as_dict(),
            "content_gcd_ops": st_content.as_dict(),
            "ratio_ok": ratio_ok,
            "disc_deg": len(disc) - 1 if disc else -1,
            "disc_coeffs": len(disc) if disc else 0,
            "disc_samples": ns_disc,
            "disc_ops": st_dense.as_dict(),
            "disc_p_ops": st_p_d.as_dict(),
            "disc_interp_ops": st_disc.as_dict(),
            "sqrt_ops": st_sqrt.as_dict(),
            "D_sqrt_deg": len(D_sqrt) - 1 if D_sqrt else -1,
            "sqrt_msg": sqrt_msg,
            "D_pair_deg": len(D_pair) - 1 if D_pair else -1,
            "D_pair_coeffs": len(D_pair) if D_pair else 0,
            "disc_exact_match_D_pair_sq": disc_exact,
            "sqrt_D_matches_D_pair": sqrt_matches_pair,
            "h_deg": deg_h, "h_roots": h_roots, "h_x": h_x,
            "dense_dgcd_ops": st_dgcd.as_dict(),
            "pair_ops_total": st_pair.as_dict(),
            "pair_count": en["pair_count"],
            "n_points": en["n_points"],
            "triples_direct": en["triples"],
            "coincident_x_direct": en["coincident_x"],
            "roots_match_disc": roots_match_disc,
            "lift_ok": lift_ok,
            "lifted_triples": [
                {"x": lf["x"],
                 "triples": {y: idxs for y, idxs in lf["triple_groups"].items()},
                 "groups": lf["incidence_groups"]}
                for lf in lifts
            ],
        }
        out["shears"].append(row)

    # ---- persistence across 3 shears ------------------------------------
    cand_lists = [row["cand_x"] for row in out["shears"]]
    persisted = match_persistent_candidates(cand_lists, shears, p)
    out["cand_lists"] = cand_lists
    out["persisted_xy"] = persisted
    # validate persisted trajectories against incidence at each shear
    persisted_valid = []
    for (alpha, beta) in persisted:
        valid = True
        hits = []
        for row in out["shears"]:
            t = row["t"]
            xt = (alpha + beta * t) % p
            triple_at = None
            for tr in row["lifted_triples"]:
                if tr["x"] == xt and beta in tr["triples"]:
                    triple_at = tr["triples"][beta]
            if triple_at is None:
                valid = False
            hits.append((t, xt, triple_at))
        persisted_valid.append({"alpha": alpha, "beta": beta, "valid": valid, "hits": hits})
    out["persisted_valid"] = persisted_valid
    out["single_shear_candidates"] = [len(lst) for lst in cand_lists]

    # ---- classify persisted triples / recover relation ------------------
    classifications = []
    for pv in persisted_valid:
        if not pv["valid"]:
            classifications.append({"trajectory": (pv["alpha"], pv["beta"]),
                                    "class": "invalid_persisted", "detail": "no triple incidence"})
            continue
        # use t=0 triple line indices
        t0_row = out["shears"][0]
        xt0 = pv["alpha"]
        triple_idxs = None
        for lf in t0_row["lift"]:
            if lf["x"] == xt0 and pv["beta"] in lf["triple_groups"]:
                triple_idxs = lf["triple_groups"][pv["beta"]]
        if triple_idxs is None:
            classifications.append({"trajectory": (pv["alpha"], pv["beta"]),
                                    "class": "invalid_persisted"})
            continue
        metas = [lines0[i][2] for i in triple_idxs]
        if any(mt is None for mt in metas):
            classifications.append({"trajectory": (pv["alpha"], pv["beta"]),
                                    "class": "abstract_triple", "line_indices": triple_idxs})
            continue
        cols = [mt["color"] for mt in metas]
        colors_set = sorted(set(cols))
        info = {
            "trajectory": (pv["alpha"], pv["beta"]),
            "point": (pv["alpha"], pv["beta"]),
            "line_indices": triple_idxs,
            "colors": cols,
            "color_set": colors_set,
        }
        if len(colors_set) == 1:
            info["class"] = "monochrome_triple_rejected"
        elif len(colors_set) == 3:
            # cross-color six-term relation
            six = []
            for mt in metas:
                six.extend(mt["labels"])
            A_tot = sum(z[0] for z in six) % EC_R
            C_tot = sum(z[1] for z in six) % EC_R
            pts_sum = None
            for mt in metas:
                pts_sum = ec_add(pts_sum, mt["point"], EC_P, EC_A)
            # primal collinearity line y = x* X - y*
            xstar, ystar = pv["alpha"], pv["beta"]
            collinear_ok = all(
                (mt["point"][1] - (xstar * mt["point"][0] - ystar)) % EC_P == 0
                for mt in metas)
            info.update({
                "six_labels": six,
                "A_total_mod_r": A_tot,
                "C_total_mod_r": C_tot,
                "point_sum_is_O": pts_sum is None,
                "relation_holds": (A_tot + C_tot * EC_W) % EC_R == 0,
                "primal_collinearity_ok": collinear_ok,
            })
            if C_tot == 0:
                info["class"] = "cross_color_zero_target_discarded"
            else:
                w_pred = ((-A_tot) * modinv(C_tot, EC_R)) % EC_R
                info["class"] = "cross_color_valid"
                info["recovered_w"] = w_pred
                info["w_matches_secret"] = (w_pred == EC_W)
        else:
            info["class"] = "partial_color_triple"
        classifications.append(info)
    out["classifications"] = classifications

    if verbose:
        print("  shear / trajectory tracking:")
        for row, tr in zip(out["shears"], shears):
            for tk in row["track"]:
                print("    t=%d %-20s expected=(%d,%d) observed=(%d,%d) match=%s" % (
                    row["t"], tk["label"], tk["expected"][0], tk["expected"][1],
                    tk["observed"][0], tk["observed"][1], tk["match"]))
        print("  per-shear algebra:")
        for row in out["shears"]:
            print("    t=%d" % row["t"])
            print("      shear itself: ops[%s]" % fmt_stats_dict(row["shear_stats"]))
            print("      dense P: monomials=%d, ops[%s]" % (
                row["P_monomials"], fmt_stats_dict(row["sres_ops_buildP"])))
            print("      Sres_1: deg_y1_coeff=%d deg_const_coeff=%d total_coeffs=%d "
                  "samples=%d det_size=%d" % (
                      row["a1_deg"], row["a0_deg"], row["sres1_coeffs"],
                      row["sres_samples"], row["sres_det_size"]))
            print("        ops(sres minors+interp)=[%s]; content_gcd=[%s]; lift=[%s]" % (
                fmt_stats_dict(row["sres_ops_sres"]),
                fmt_stats_dict(row["content_gcd_ops"]),
                fmt_stats_dict(row["lift_ops"])))
            print("        Sres content: deg=%d roots=%s" % (
                row["content_deg"], row["content_roots"]))
            print("        ratio check at generic x: %s" % row["ratio_ok"])
            for lf in row["lift"]:
                print("        lifted x=%d: deg gcd_y=%d roots_y=%s incidence_groups=%s triple_groups=%s" % (
                    lf["x"], lf["gcd_y_deg"], lf["lifted_roots_y"],
                    {y: idxs for y, idxs in lf["incidence_groups"].items()},
                    lf["triple_groups"]))
            print("      Disc route: deg Disc=%d coeffs=%d samples=%d ops=[%s]" % (
                row["disc_deg"], row["disc_coeffs"], row["disc_samples"],
                fmt_stats_dict(row["disc_ops"])))
            print("        sqrt: %s, deg D=%d (D_pair deg=%d), sqrt matches pair=%s, "
                  "Disc==D_pair^2=%s" % (
                      row["sqrt_msg"], row["D_sqrt_deg"], row["D_pair_deg"],
                      row["sqrt_D_matches_D_pair"], row["disc_exact_match_D_pair_sq"]))
            print("        gcd(D,D'): deg=%d roots=%s; Sres roots == Disc-sqrt-gcd roots: %s" % (
                row["h_deg"], row["h_roots"], row["roots_match_disc"]))
            print("      direct baseline: pairs=%d ops=[%s]; triples=%s; coincident_x=%s" % (
                row["pair_count"], fmt_stats_dict(row["pair_ops_total"]),
                [(pt, idxs) for pt, idxs in row["triples_direct"]],
                row["coincident_x_direct"]))
        print("  single-shear Sres candidate counts at t=%s: %s" % (
            list(shears), out["single_shear_candidates"]))
        print("  persisted affine trajectories (alpha=x(0), beta=y): %s" % (
            [(a, b) for a, b in persisted]))
        for cls in classifications:
            print("  classification: %s" % (cls,))
    return out


def fmt_stats_dict(d):
    return "mul=%d add=%d sub=%d inv=%d total=%d" % (
        d["mul"], d["add"], d["sub"], d["inv"], d["total"])


# ===========================================================================
# Rational exact fixture and near-chart control
# ===========================================================================

def q_trim(a):
    while a and a[-1] == 0:
        a.pop()
    return a


def q_add(a, b, st):
    if not a:
        return b[:]
    if not b:
        return a[:]
    n = max(len(a), len(b))
    res = [Fraction(0)] * n
    for i in range(n):
        av = a[i] if i < len(a) else Fraction(0)
        bv = b[i] if i < len(b) else Fraction(0)
        res[i] = av + bv
    st.add += n
    return q_trim(res)


def q_sub(a, b, st):
    if not b:
        return a[:]
    n = max(len(a), len(b))
    res = [Fraction(0)] * n
    for i in range(n):
        av = a[i] if i < len(a) else Fraction(0)
        bv = b[i] if i < len(b) else Fraction(0)
        res[i] = av - bv
    st.sub += n
    return q_trim(res)


def q_mul(a, b, st):
    if not a or not b:
        return []
    la, lb = len(a), len(b)
    res = [Fraction(0)] * (la + lb - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                if bj:
                    res[i + j] += ai * bj
                    st.mul += 1
                    st.add += 1
    return q_trim(res)


def q_scale(a, s, st):
    if not a or s == 0:
        return []
    st.mul += len(a)
    return q_trim([x * s for x in a])


def q_divmod(a, b, st):
    a = q_trim(a[:])
    b = q_trim(b[:])
    if not b:
        raise ZeroDivisionError("Q poly division by zero")
    db = len(b) - 1
    if len(a) - 1 < db:
        return [], a
    q = [Fraction(0)] * (len(a) - len(b) + 1)
    while a and len(a) - 1 >= db:
        shift = len(a) - 1 - db
        coeff = a[-1] / b[-1]
        st.inv += 1
        st.mul += 1
        q[shift] = coeff
        for j in range(db + 1):
            a[j + shift] -= coeff * b[j]
            st.mul += 1
            st.sub += 1
        q_trim(a)
    return q_trim(q), q_trim(a)


def q_monic(a, st):
    a = q_trim(a[:])
    if not a:
        return []
    lc = a[-1]
    if lc == 1:
        return a
    st.inv += 1
    st.mul += len(a)
    return q_trim([x / lc for x in a])


def q_gcd(a, b, st):
    a = q_trim(a[:])
    b = q_trim(b[:])
    while b:
        _, r = q_divmod(a, b, st)
        a, b = b, r
    return q_monic(a, st)


def q_deriv(a, st):
    if len(a) <= 1:
        return []
    res = [a[i] * i for i in range(1, len(a))]
    st.mul += len(a) - 1
    return q_trim(res)


def q_eval(a, x, st):
    if not a:
        return Fraction(0)
    acc = a[-1]
    for i in range(len(a) - 2, -1, -1):
        acc = acc * x + a[i]
        st.mul += 1
        st.add += 1
    return acc


def q_interpolate_consecutive(ys, st):
    n = len(ys)
    d = [Fraction(y) for y in ys]
    for j in range(1, n):
        for i in range(n - 1, j - 1, -1):
            d[i] = (d[i] - d[i - 1]) / j
            st.sub += 1
            st.mul += 1
            st.inv += 1
    res = [Fraction(0)] * n
    basis = [Fraction(1)]
    for k in range(n):
        ck = d[k]
        if ck:
            for i, bv in enumerate(basis):
                res[i] += ck * bv
                st.mul += 1
                st.add += 1
        if k < n - 1:
            new_basis = [Fraction(0)] * (len(basis) + 1)
            for i, bv in enumerate(basis):
                new_basis[i] += -k * bv
                new_basis[i + 1] += bv
                st.mul += 1
                st.add += 1
            basis = q_trim(new_basis)
    return q_trim(res)


def q_det(mat, st):
    n = len(mat)
    det = Fraction(1)
    sign = 1
    for k in range(n):
        piv = k
        while piv < n and mat[piv][k] == 0:
            piv += 1
        if piv == n:
            return Fraction(0)
        if piv != k:
            mat[k], mat[piv] = mat[piv], mat[k]
            sign = -sign
        rowk = mat[k]
        pv = rowk[k]
        det *= pv
        st.mul += 1
        w = n - k - 1
        for i in range(k + 1, n):
            rowi = mat[i]
            if rowi[k] != 0:
                fac = rowi[k] / pv
                st.inv += 1
                st.mul += 1
                for j in range(k + 1, n):
                    rowi[j] -= fac * rowk[j]
                    st.mul += 1
                    st.sub += 1
                rowi[k] = Fraction(0)
    return det if sign > 0 else -det


def q_build_P_dense(lines, st):
    coeffs = [[Fraction(1)]]
    for line in lines:
        m, c = line[0], line[1]
        lin = [-c, -m]
        new = [[] for _ in range(len(coeffs) + 1)]
        for i, poly in enumerate(coeffs):
            new[i + 1] = q_add(new[i + 1], poly, st)
            new[i] = q_add(new[i], q_mul(poly, lin, st), st)
        coeffs = new
    return coeffs


def q_eval_P_coeffs(coeffs, x, st):
    return [q_eval(poly, x, st) for poly in coeffs]


def q_resultant_numeric(f, g, st):
    f = q_trim(f[:])
    g = q_trim(g[:])
    if not f or not g:
        return Fraction(0)
    m, n = len(f) - 1, len(g) - 1
    if m == 0:
        return f[0] ** n
    if n == 0:
        return g[0] ** m
    size = m + n
    mat = [[Fraction(0)] * size for _ in range(size)]
    for r in range(n):
        for c in range(size):
            idx = m + r - c
            if 0 <= idx <= m:
                mat[r][c] = f[idx]
    for t in range(m):
        for c in range(size):
            idx = n + t - c
            if 0 <= idx <= n:
                mat[n + t][c] = g[idx]
    return q_det(mat, st)


def q_disc_interp(coeffs, N, st):
    deg_disc = N * (N - 1)
    ns = deg_disc + 1
    ys = []
    for x0 in range(ns):
        fv = q_eval_P_coeffs(coeffs, Fraction(x0), st)
        gv = [fv[i] * i for i in range(1, len(fv))]
        st.mul += max(0, len(fv) - 1)
        gv = q_trim(gv)
        res = q_resultant_numeric(fv, gv, st)
        ys.append(res)
    disc = q_interpolate_consecutive(ys, st)
    if (N * (N - 1) // 2) % 2 == 1:
        disc = [-c for c in disc]
    return q_trim(disc), ns


def q_sres1_interp(coeffs, N, st):
    d1 = (N - 1) * (N - 2)
    d0 = d1 + 1
    ns = d0 + 1
    r = 2 * N - 3
    full_cols = 2 * N - 1
    ys1, ys0 = [], []
    for x0 in range(ns):
        fv = q_eval_P_coeffs(coeffs, Fraction(x0), st)
        gv = [fv[i] * i for i in range(1, len(fv))]
        st.mul += max(0, len(fv) - 1)
        gv = q_trim(gv)
        while len(fv) < N + 1:
            fv.append(Fraction(0))
        while len(gv) < N:
            gv.append(Fraction(0))
        rows = []
        for r_idx in range(N - 2):
            row = [Fraction(0)] * full_cols
            for c in range(full_cols):
                idx = N + r_idx - c
                if 0 <= idx <= N:
                    row[c] = fv[idx]
            rows.append(row)
        for t in range(N - 1):
            row = [Fraction(0)] * full_cols
            for c in range(full_cols):
                idx = N - 1 + t - c
                if 0 <= idx <= N - 1:
                    row[c] = gv[idx]
            rows.append(row)
        A1 = [row[:r] for row in rows]
        A0 = [row[:r - 1] + [row[r]] for row in rows]
        ys1.append(q_det(A1, st))
        ys0.append(q_det(A0, st))
    a1 = q_interpolate_consecutive(ys1, st)
    a0 = q_interpolate_consecutive(ys0, st)
    return a1, a0, ns, r


def q_pair_data(lines, st):
    N = len(lines)
    points = defaultdict(set)
    xs_all = []
    for i in range(N):
        mi, ci = lines[i][0], lines[i][1]
        for j in range(i + 1, N):
            mj, cj = lines[j][0], lines[j][1]
            dm = mi - mj
            if dm == 0:
                continue
            x = (cj - ci) / dm
            y = mi * x + ci
            st.sub += 2
            st.inv += 1
            st.mul += 2
            st.add += 1
            points[(x, y)].add(i)
            points[(x, y)].add(j)
            xs_all.append(x)
    triples = sorted([(pt, sorted(idxs)) for pt, idxs in points.items()
                      if len(idxs) >= 3])
    # D_pair
    D = [Fraction(1)]
    for i in range(N):
        mi, ci = lines[i][0], lines[i][1]
        for j in range(i + 1, N):
            mj, cj = lines[j][0], lines[j][1]
            D = q_mul(D, [ci - cj, mi - mj], st)
    return points, triples, q_trim(D), sorted(set(xs_all))


def q_roots_from_candidates(g, candidates, st):
    g = q_trim(g[:])
    roots = []
    work = g[:]
    for r in candidates:
        val = q_eval(work, r, st)
        if val != 0:
            continue
        mult = 0
        while True:
            q, rem = q_divmod(work, [-r, Fraction(1)], st)
            if rem:
                break
            work = q
            mult += 1
            if not work:
                break
        roots.append((r, mult))
    rem_deg = len(work) - 1 if work else -1
    return roots, rem_deg


def run_rational_fixture():
    print("\n" + "=" * 78)
    print("EXACT RATIONAL FIXTURE (Q, Fraction): N=5, planted triple at (1,1)")
    print("=" * 78)
    lines = [
        (Fraction(1), Fraction(0), None),     # y = x
        (Fraction(2), Fraction(-1), None),    # y = 2x - 1
        (Fraction(3), Fraction(-2), None),    # y = 3x - 2   } all meet (1,1)
        (Fraction(5), Fraction(3), None),     # y = 5x + 3
        (Fraction(7), Fraction(-10), None),   # y = 7x - 10
    ]
    p = P_FIELD
    N = len(lines)
    # check rational chart/shears trivially
    res = {"N": N, "shears": []}
    for t in T_SHEARS:
        st = Stats()
        Lt = []
        bad = []
        for ln in lines:
            m, c = ln[0], ln[1]
            den = 1 + Fraction(t) * m
            if den == 0:
                bad.append(ln)
                continue
            Lt.append((m / den, c / den, None))
            st.mul += 3
            st.add += 1
            st.inv += 1
        assert not bad
        # tracked triple trajectory
        mi, ci = Lt[0][0], Lt[0][1]
        mj, cj = Lt[1][0], Lt[1][1]
        got_x = (cj - ci) / (mi - mj)
        got_y = mi * got_x + ci
        exp = (Fraction(1 + t), Fraction(1))
        # Sres_1 route
        st_p = Stats()
        coeffs = q_build_P_dense(Lt, st_p)
        st_sr = Stats()
        a1, a0, ns, rsize = q_sres1_interp(coeffs, N, st_sr)
        st_g = Stats()
        g = q_gcd(a1, a0, st_g)
        # pair data ground truth
        st_pair = Stats()
        points, triples, D_pair, xs_cross = q_pair_data(Lt, st_pair)
        roots_g, rem_g = q_roots_from_candidates(g, xs_cross, st_g)
        # Disc route
        st_d = Stats()
        disc, ns_d = q_disc_interp(coeffs, N, st_d)
        D_pair_sq = q_mul(D_pair, D_pair, Stats())
        disc_ok = (disc == D_pair_sq)
        h = q_gcd(D_pair, q_deriv(D_pair, st_d), st_d)
        roots_h, rem_h = q_roots_from_candidates(h, xs_cross, st_d)
        # lift via direct incidence/w = y values
        lift = []
        for xr, mult in roots_g:
            # lines through xr grouped by y
            groups = defaultdict(list)
            for i, ln in enumerate(Lt):
                groups[ln[0] * xr + ln[1]].append(i)
            tg = {yv: idxs for yv, idxs in groups.items() if len(idxs) >= 3}
            lift.append({"x": xr, "mult_in_content": mult, "triple_groups": tg})
        row = {
            "t": t, "observed": (got_x, got_y), "expected": exp,
            "match": (got_x == exp[0] and got_y == exp[1]),
            "deg_a1": len(a1) - 1, "deg_a0": len(a0) - 1,
            "sres_samples": ns, "sres_det_size": rsize,
            "content_deg": len(g) - 1, "content_roots": roots_g,
            "content_rem_deg": rem_g,
            "P_monomials": sum(len(poly) for poly in coeffs),
            "sres_ops": {"buildP": st_p.as_dict(), "sres": st_sr.as_dict(),
                         "total": {k: st_p.as_dict()[k] + st_sr.as_dict()[k]
                                   for k in st_p.as_dict()}},
            "gcd_ops": st_g.as_dict(),
            "disc_deg": len(disc) - 1, "disc_samples": ns_d,
            "disc_ops": st_d.as_dict(), "disc_eq_Dpair_sq": disc_ok,
            "D_pair_deg": len(D_pair) - 1,
            "h_deg": len(h) - 1, "h_roots": roots_h, "h_rem_deg": rem_h,
            "triples_direct": [(pt, idxs) for pt, idxs in triples],
            "lift": lift,
            "pair_ops": st_pair.as_dict(),
            "lit_x": xs_cross,
        }
        # check roots sets agree
        row["roots_match_disc"] = (sorted(r for r, _ in roots_g) == sorted(r for r, _ in roots_h))
        res["shears"].append(row)
        print("  t=%d triple trajectory expected=(%s,%s) observed=(%s,%s) match=%s" % (
            t, exp[0], exp[1], got_x, got_y, row["match"]))
        print("    Sres_1: deg a1=%d, deg a0=%d, coeffs=%d, samples=%d, det_size=%d" % (
            row["deg_a1"], row["deg_a0"], (row["deg_a1"] + 1) + (row["deg_a0"] + 1),
            ns, rsize))
        print("      ops total=[%s]" % fmt_stats_dict(row["sres_ops"]["total"]))
        print("      content gcd deg=%d roots=%s (unfactored deg=%s)" % (
            row["content_deg"], row["content_roots"], row["content_rem_deg"]))
        print("      lift: %s" % row["lift"])
        print("    Disc route: deg=%d samples=%d, Disc==D_pair^2: %s, "
              "D_pair deg=%d, gcd(D,D') deg=%d roots=%s" % (
                  row["disc_deg"], row["disc_samples"], row["disc_eq_Dpair_sq"],
                  row["D_pair_deg"], row["h_deg"], row["h_roots"]))
        print("      ops total=[%s]; direct pair ops=[%s]" % (
            fmt_stats_dict(row["disc_ops"]), fmt_stats_dict(row["pair_ops"])))
        print("      Sres content roots == D-sqrt-gcd roots: %s" % row["roots_match_disc"])
    # persistence
    cand_lists = [[r for r, _ in row["content_roots"]] for row in res["shears"]]
    # rational persistence: t=0,1,2 consecutive; use Fraction arithmetic
    persisted = []
    if all(cand_lists):
        for x0 in cand_lists[0]:
            for x1 in cand_lists[1]:
                beta = x1 - x0
                alpha = x0
                if all((alpha + beta * tt) in cand_lists[idx]
                       for idx, tt in enumerate(T_SHEARS[2:], start=2)):
                    persisted.append((alpha, beta))
    persisted = sorted(set(persisted))
    res["persisted"] = persisted
    print("  single-shear candidate lists: %s" % cand_lists)
    print("  persisted trajectories: %s" % persisted)
    return res


def run_degenerate_and_chart_tests(p, planted):
    print("\n" + "=" * 78)
    print("CHART FAILURES, DEGENERATE / DUPLICATE / PARALLEL LINES, NEAR-CHART")
    print("=" * 78)

    # 1. Duplicate line fixture (N=4): triple point (1,1) plus duplicate line
    dup_lines = [
        (1, 0, None),       # y = x
        (2, p - 1, None),   # y = 2x - 1
        (p - 1, 2, None),   # y = -x + 2
        (1, 0, None),       # duplicate of line 0
    ]
    cr = chart_report(dup_lines, p)
    print("[duplicate lines] chart pre-flight: good=%s duplicate_pairs=%s parallel_pairs=%s" % (
        cr["good"], cr["duplicate_pairs"], cr["parallel_pairs"]))
    st = Stats()
    coeffs = build_P_dense(dup_lines, p, st)
    disc, ns = disc_interp(coeffs, 4, p, Stats())
    Dsqrt, msg = poly_sqrt(disc, p, Stats())
    en = enumerate_crossings(dup_lines, p, Stats())
    print("  dense P monomials=%d; Disc deg=%d (zero=%s); poly_sqrt: %s" % (
        dense_monomial_count(coeffs), len(disc) - 1 if disc else -1,
        not disc, msg))
    print("  direct enumeration: points=%s; triples(>=3 lines)=%s; parallel/coincident pairs=%s" % (
        {pt: sorted(idxs) for pt, idxs in en["points"].items()},
        [(pt, idxs) for pt, idxs in en["triples"]], en["parallel"]))
    st_s = Stats()
    a1, a0, ns_s, rs = sres1_interp(coeffs, 4, p, st_s)
    g = p_gcd(a1, a0, p, st_s)
    roots = p_roots_and_mults(g, p, st_s)
    print("  Sres_1: deg a1=%d deg a0=%d samples=%d det_size=%d; content gcd deg=%d roots=%s" % (
        len(a1) - 1 if a1 else -1, len(a0) - 1 if a0 else -1, ns_s, rs,
        len(g) - 1 if g else -1, roots))
    for xr, _ in roots:
        lift = lift_candidate(coeffs, dup_lines, xr, p, Stats())
        print("    lifted x=%d: deg gcd_y=%d roots_y=%s incidence groups=%s" % (
            xr, lift["gcd_y_deg"], lift["lifted_roots_y"],
            {y: idxs for y, idxs in lift["incidence_groups"].items()}))
    print("  verdict: dense discriminant is identically zero (sqrt fails); input validation")
    print("           flags duplicate line pair; direct incidence gives 4 lines incl. duplicate.")

    # 2. Parallel lines (N=4): only nonparallel triple-free crossing pattern
    par_lines = [
        (1, 0, None), (1, 1, None),       # parallel pair, crossing at infinity
        (2, 3, None), (p - 1, 5, None),
    ]
    cr = chart_report(par_lines, p)
    print("[parallel lines] chart pre-flight: good=%s parallel_pairs=%s" % (
        cr["good"], cr["parallel_pairs"]))
    st = Stats()
    coeffs = build_P_dense(par_lines, p, st)
    disc, ns = disc_interp(coeffs, 4, p, Stats())
    Dpair = direct_pair_D(par_lines, p, Stats())
    print("  N=4, generic Disc degree bound=12; measured Disc deg=%d; D_pair deg=%d (bound 6); "
          "Disc==D_pair^2: %s" % (len(disc) - 1 if disc else -1, len(Dpair) - 1,
                                  p_equal(disc, p_mul(Dpair, Dpair, p, Stats()))))
    en = enumerate_crossings(par_lines, p, Stats())
    print("  direct enumeration: pair_count=%d, parallel/coincident pairs=%s, triples=%s" % (
        en["pair_count"], en["parallel"], en["triples"]))
    print("  verdict: chart pre-flight flags parallel pair; dense degrees drop; crossing at infinity.")

    # 3. Vertical input line
    vert_lines = [(1, 0, None), (None, 3, None), (2, p - 1, None)]
    cr = chart_report(vert_lines, p)
    print("[vertical input line] chart pre-flight: good=%s vertical=%s duplicate=%s parallel=%s" % (
        cr["good"], cr["vertical"], cr["duplicate_pairs"], cr["parallel_pairs"]))
    try:
        build_P_dense(vert_lines, p, Stats())
        print("  ERROR: build_P_dense accepted vertical line")
    except ValueError as exc:
        print("  dense product rejected: %s" % exc)
    print("  verdict: vertical line fails y=m x+c chart; detected in pre-flight / builder.")

    # 4. Shear-induced vertical line on the planted fixture
    lines0 = planted["lines"]
    bad_t_map = {}
    for idx, ln in enumerate(lines0):
        m = ln[0]
        if m % p != 0:
            tb = (-modinv(m, p)) % p
            bad_t_map.setdefault(tb, []).append(idx)
    print("[shear-induced vertical] fixture=%s: %d distinct forbidden shear values for %d lines; "
          "T=%s safe=%s" % (
              planted["name"], len(bad_t_map), len(lines0), list(T_SHEARS),
              all(t not in bad_t_map for t in T_SHEARS)))
    # pick a forbidden t and identify a line
    tb = sorted(bad_t_map.keys())[0]
    idxs = bad_t_map[tb]
    Lt, ok, bad = apply_shear(lines0, tb, p, Stats())
    print("  example bad t=%d makes lines%s vertical: apply_shear ok=%s bad=%s; "
          "check 1+t*m=0: %s" % (
              tb, idxs, ok, bad,
              [(1 + tb * lines0[i][0]) % p for i in idxs]))

    # 5. Rational near-chart blow-up
    M = Fraction(10000)
    lines_q = [(M, Fraction(1)), (Fraction(1), Fraction(0)), (Fraction(2), Fraction(-1))]
    tq = -Fraction(1, M) + Fraction(1, M * M)
    print("[rational near-chart] line y=%s x + 1; shear t=%s" % (M, tq))
    for (m, c) in lines_q[:1]:
        den = 1 + tq * m
        m2 = m / den
        c2 = c / den
        print("  denominator 1+t*m = %s; transformed slope m'=%s, c'=%s" % (den, m2, c2))
        print("  coefficient bit lengths: |m|=%d -> |m'|=%d; |c|=%d -> |c'|=%d "
              "(slope magnitude factor=%s)" % (
                  m.numerator.bit_length(), m2.numerator.bit_length(),
                  c.numerator.bit_length(), c2.numerator.bit_length(),
                  abs(m2 / m)))
    crq = chart_report([(None, Fraction(3))], p)
    print("  exact vertical rational line x=3: chart pre-flight good=%s vertical=%s" % (
        crq["good"], crq["vertical"]))
    print("  verdict: exact bad shear detected by pre-flight; rational near-chart causes")
    print("           exact coefficient-height blow-up (finite but denominators small).")


# ===========================================================================
# Scaling table: degrees / coefficient access / operation counts
# ===========================================================================

def make_generic_abstract_lines(N, seed, p):
    """Generic finite-field lines, no parallel, no triple at t=0 (best effort)."""
    for att in range(500):
        rng = random.Random(seed * 100003 + att)
        slopes = []
        used = set()
        while len(slopes) < N:
            m = rng.randrange(1, p)
            if m in used:
                continue
            used.add(m)
            slopes.append(m)
        lines = [(m, rng.randrange(0, p), None) for m in slopes]
        en = enumerate_crossings(lines, p)
        if en["parallel"] or en["triples"]:
            continue
        return lines, att + 1
    raise RuntimeError("abstract lines build failed")


def scaling_table(p, max_N=16):
    print("\n" + "=" * 78)
    print("SCALING TABLE (exact measurements over F_%d, generic abstract lines, t=0)" % p)
    print("=" * 78)
    Ns = [4, 5, 6, 7, 8, 9, 10, 12, 16, 20, 24]
    Ns = [n for n in Ns if n <= max_N]
    hdr = ("%3s | %8s %8s | %8s %8s | %8s %8s %8s | %6s %5s | %10s %10s %10s | %7s"
           % ("N", "P_mon", "pairs", "Disc_c", "D_c", "a1_deg", "a0_deg", "Sres_c",
              "samp", "det", "ops_P", "ops_Disc", "ops_Sres", "time_s"))
    print(hdr)
    print("-" * len(hdr))
    rows = []
    for N in Ns:
        t0 = time.perf_counter()
        lines, att = make_generic_abstract_lines(N, 5000 + N, p)
        # dense P
        st_p = Stats()
        coeffs = build_P_dense(lines, p, st_p)
        P_mon = dense_monomial_count(coeffs)
        # Disc
        st_d = Stats()
        disc, ns_d = disc_interp(coeffs, N, p, st_d)
        # Sres_1
        st_s = Stats()
        a1, a0, ns_s, rsize = sres1_interp(coeffs, N, p, st_s)
        # direct pair product D_pair (measured coefficient count)
        st_dp = Stats()
        D_pair = direct_pair_D(lines, p, st_dp)
        elapsed = time.perf_counter() - t0
        deg_a1 = len(a1) - 1 if a1 else -1
        deg_a0 = len(a0) - 1 if a0 else -1
        sres_coeffs = (len(a1) if a1 else 0) + (len(a0) if a0 else 0)
        pairs = N * (N - 1) // 2
        disc_coeffs = len(disc) if disc else 0
        D_coeffs = len(D_pair) if D_pair else 0
        print("%3d | %8d %8d | %8d %8d | %8d %8d %8d | %6d %5d | %10d %10d %10d | %7.3f" % (
            N, P_mon, pairs, disc_coeffs, D_coeffs,
            deg_a1, deg_a0, sres_coeffs, ns_s, rsize,
            st_p.total(), st_d.total(), st_s.total(), elapsed))
        rows.append({
            "N": N, "P_mon": P_mon, "pairs": pairs, "Disc_c": disc_coeffs,
            "D_c": D_coeffs, "a1_deg": deg_a1, "a0_deg": deg_a0,
            "Sres_c": sres_coeffs, "samples": ns_s, "det": rsize,
            "ops_P": st_p.total(), "ops_Disc": st_d.total(), "ops_Sres": st_s.total(),
            "time": elapsed,
            "formula_a1": (N - 1) * (N - 2), "formula_a0": (N - 1) * (N - 2) + 1,
            "formula_Disc_c": N * (N - 1) + 1,
            "formula_Sres_c": 2 * (N - 1) * (N - 2) + 3,
        })
    return rows


def analytic_scaling_extrapolation():
    print("\n" + "=" * 78)
    print("DEGREE / COEFFICIENT / BUDGET FORMULAS (symbolic; verified on table above)")
    print("=" * 78)
    print("For N dual lines in y=m x+c chart:")
    print("  dense P monomials    = (N+1)(N+2)/2                 = Theta(N^2)")
    print("  direct pair checks   = C(N,2) = N(N-1)/2             = Theta(N^2)")
    print("  Disc_y P coefficients= N(N-1)+1                      = Theta(N^2)")
    print("  D=sqrt(Disc) coeffs  = C(N,2)+1 = N(N-1)/2+1         = Theta(N^2)")
    print("  Sres_1 degs in x     = (N-1)(N-2) and (N-1)(N-2)+1")
    print("  Sres_1 coefficients  = 2(N-1)(N-2)+3                 = Theta(N^2)")
    print("  Sres_1 samples       = (N-1)(N-2)+2                  = Theta(N^2)")
    print("  Sres_1 det size      = 2N-3                          = Theta(N)")
    print("At N ~ b^2 ~ r^(1/3) (three colors give ~3*C(b,2) ~ 1.5 b^2 lines):")
    print("  quadratic-in-N work  ~ N^2 ~ r^(2/3), not N^(1+o(1)) ~ r^(1/3+o(1)).")
    print("  No O(n^(1/3)) or practical ECDLP claim is made.")


# ===========================================================================
# Main
# ===========================================================================

def main():
    print("C12-02 subresultant crossing toy (exact F_%d and Q)" % P_FIELD)
    print("elliptic curve E: y^2 = x^3 + %d x + %d over F_%d; #E = %d (prime); "
          "G=%s; toy secret w=%d" % (EC_A, EC_B, EC_P, EC_R, _EC_G, EC_W))
    print("shears T = %s: (x,y) -> (x'=x+t*y, y'=y)" % (list(T_SHEARS),))

    # Build fixtures
    planted = make_planted_triple(seed=1202, zero_target=False)
    generic = make_generic_elliptic(seed=1203)
    equal_proj = make_equal_projection_fixture(seed=1205)
    monochrome = make_monochrome_triple(seed=1204)
    zero_target = make_planted_triple(seed=1206, zero_target=True)

    fixtures = [planted, generic, equal_proj, monochrome, zero_target]
    results = []
    for fx in fixtures:
        results.append(analyze_fixture(fx, P_FIELD, T_SHEARS, verbose=True))

    # Rational exact fixture
    rat = run_rational_fixture()

    # Degenerate / chart tests
    run_degenerate_and_chart_tests(P_FIELD, planted)

    # Scaling table
    scaling_rows = scaling_table(P_FIELD, max_N=24)
    analytic_scaling_extrapolation()

    # Summary checks
    print("\n" + "=" * 78)
    print("SUMMARY OF EXACT CHECKS")
    print("=" * 78)
    for res, fx in zip(results, fixtures):
        print("  %-26s N=%d: single-shear cand counts=%s, persisted xy=%s, classes=%s" % (
            res["name"], res["N"], res["single_shear_candidates"],
            res["persisted_xy"],
            [c.get("class") for c in res["classifications"]]))
        # verify all exact invariants on each shear
        all_ok = True
        for row in res["shears"]:
            if not row["disc_exact_match_D_pair_sq"]:
                all_ok = False
            if not row["roots_match_disc"]:
                all_ok = False
            if not all(tk["match"] for tk in row["track"]):
                all_ok = False
            if row["ratio_ok"] is False:
                all_ok = False
            if not row["lift_ok"] and row["cand_x"]:
                all_ok = False
        print("    invariants (Disc==D_pair^2, Sres roots==D-gcd roots, trajectories, ratio, lift): %s" % all_ok)
    print("  rational fixture persisted trajectories: %s" % (rat["persisted"],))
    print("  scaling formula checks: a1_deg==(N-1)(N-2), a0_deg==(N-1)(N-2)+1, "
          "Sres_c==2(N-1)(N-2)+3, Disc_c==N(N-1)+1, P_mon==(N+1)(N+2)/2, "
          "D_c==N(N-1)/2+1 for all table N: %s" % (
              all(r["a1_deg"] == r["formula_a1"] and r["a0_deg"] == r["formula_a0"]
                  and r["Sres_c"] == r["formula_Sres_c"]
                  and r["Disc_c"] == r["formula_Disc_c"]
                  and r["P_mon"] == (r["N"] + 1) * (r["N"] + 2) // 2
                  and r["D_c"] == r["N"] * (r["N"] - 1) // 2 + 1
                  for r in scaling_rows),))
    # highlights
    Ntest = results[0]["N"]
    print("  N=%d comparison (one shear): dense P=%d monomials, direct pairs=%d, "
          "Disc=%d coeffs, D=%d coeffs, Sres_1=%d coeffs" % (
              Ntest, results[0]["shears"][0]["P_monomials"],
              results[0]["shears"][0]["pair_count"],
              results[0]["shears"][0]["disc_coeffs"],
              results[0]["shears"][0]["D_pair_coeffs"],
              results[0]["shears"][0]["sres1_coeffs"]))
    elapsed = time.perf_counter() - START
    print("\nruntime_seconds = %.4f" % elapsed)


if __name__ == "__main__":
    main()
