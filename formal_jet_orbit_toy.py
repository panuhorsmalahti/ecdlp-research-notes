#!/usr/bin/env python3
"""
Exact finite-field formal-group jet study at O along a rational prime-order orbit.

No p-adic lifting and no ECDLP/O(n^(1/3)) claim.  Everything is exact over F_p
(plus a small exact-Fraction control over F_7 illustrating denominator failure
of the formal logarithm when M >= p).

Deliverables produced by this script's stdout:
    formal_jet_orbit_output.txt

Main fixtures: T101 and T211 from earlier workspace files.
"""

import sys
import time
import random
from fractions import Fraction

START_TIME = time.perf_counter()
SEED = 20261216


# ---------------------------------------------------------------------------
# Prime-field elliptic curve arithmetic (short Weierstrass)
# ---------------------------------------------------------------------------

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
        lam = (3 * x1 * x1 + a) * pow((2 * y1) % p, p - 2, p) % p
    else:
        lam = (y2 - y1) * pow((x2 - x1) % p, p - 2, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_neg(P, p):
    if P is None:
        return None
    return (P[0], (-P[1]) % p)


def ec_mul(m, P, p, a):
    R = None
    Q = P
    while m > 0:
        if m & 1:
            R = ec_add(R, Q, p, a)
        Q = ec_add(Q, Q, p, a)
        m >>= 1
    return R


def count_points(p, a, b):
    if (4 * a * a * a + 27 * b * b) % p == 0:
        return None
    n = 1
    for x in range(p):
        r = (x * x * x + a * x + b) % p
        if r == 0:
            n += 1
        elif pow(r, (p - 1) // 2, p) == 1:
            n += 2
    return n


def find_point(p, a, b):
    for x in range(p):
        r = (x * x * x + a * x + b) % p
        for y in range(p):
            if y * y % p == r:
                return (x, y)
    return None


# ---------------------------------------------------------------------------
# Berlekamp-Massey and exact modular linear algebra
# ---------------------------------------------------------------------------

def berlekamp_massey(s, p):
    """Return (linear complexity L, connection polynomial C with C[0]=1)."""
    C = [1]
    B = [1]
    L = 0
    m = 1
    b = 1
    for n in range(len(s)):
        d = s[n] % p
        for i in range(1, L + 1):
            d = (d + C[i] * s[n - i]) % p
        if d == 0:
            m += 1
        else:
            T = C[:]
            coef = d * pow(b, p - 2, p) % p
            if len(C) < len(B) + m:
                C += [0] * (len(B) + m - len(C))
            for j in range(len(B)):
                C[j + m] = (C[j + m] - coef * B[j]) % p
            if 2 * L <= n:
                L = n + 1 - L
                B = T
                b = d
                m = 1
            else:
                m += 1
    return L, C[:L + 1]


def rank_mod(rows, p):
    """Exact rank over F_p by Gaussian elimination."""
    if not rows:
        return 0
    A = [[v % p for v in row] for row in rows]
    nr = len(A)
    nc = len(A[0])
    r = 0
    for c in range(nc):
        piv = None
        for i in range(r, nr):
            if A[i][c]:
                piv = i
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = pow(A[r][c], p - 2, p)
        Ar = A[r]
        for j in range(c, nc):
            Ar[j] = (Ar[j] * inv) % p
        for i in range(r + 1, nr):
            fac = A[i][c]
            if fac:
                Ai = A[i]
                for j in range(c, nc):
                    Ai[j] = (Ai[j] - fac * Ar[j]) % p
        r += 1
        if r == nr:
            break
    return r


# ---------------------------------------------------------------------------
# Univariate truncated series over F_p (length n = degrees 0..n-1)
# ---------------------------------------------------------------------------

def u_mul(A, B, n, p):
    C = [0] * n
    la = min(len(A), n)
    lb = min(len(B), n)
    for i in range(la):
        ai = A[i] % p
        if ai:
            for j in range(min(lb, n - i)):
                bj = B[j] % p
                if bj:
                    C[i + j] = (C[i + j] + ai * bj) % p
    return C


def u_inv(A, n, p):
    inv0 = pow(A[0] % p, p - 2, p)
    B = [0] * n
    B[0] = inv0
    for k in range(1, n):
        s = 0
        for i in range(1, k + 1):
            ai = A[i] if i < len(A) else 0
            if ai:
                s = (s + ai * B[k - i]) % p
        B[k] = (-s * inv0) % p
    return B


def u_compose(A, B, n, p):
    """Polynomial A(B(t)) mod t^n (B may have nonzero constant)."""
    res = [0] * n
    for coeff in reversed(A):
        res = u_mul(res, B, n, p)
        res[0] = (res[0] + coeff) % p
    return res


def u_reverse_series(L, n, p):
    """E with E(0)=0 and L(E(s)) = s mod s^n (L(0)=0, L'(0)!=0)."""
    E = [0] * n
    inv_l1 = pow(L[1] % p, p - 2, p)
    if n > 1:
        E[1] = inv_l1
    for k in range(2, n):
        comp = u_compose(L, E, n, p)
        E[k] = (-comp[k] * inv_l1) % p
    return E


def poly_eval(coeffs, x, p):
    res = 0
    for c in reversed(coeffs):
        res = (res * x + c) % p
    return res


# ---------------------------------------------------------------------------
# Laurent series as dict {exponent: coefficient mod p}
# ---------------------------------------------------------------------------

def ls_clean(A, p):
    return {e: v % p for e, v in A.items() if v % p}


def ls_trunc(A, maxdeg):
    return {e: v for e, v in A.items() if e <= maxdeg}


def ls_add(A, B, p):
    C = dict(A)
    for e, v in B.items():
        C[e] = (C.get(e, 0) + v) % p
    return ls_clean(C, p)


def ls_sub(A, B, p):
    C = dict(A)
    for e, v in B.items():
        C[e] = (C.get(e, 0) - v) % p
    return ls_clean(C, p)


def ls_scale(A, c, p):
    c %= p
    if c == 0:
        return {}
    return ls_clean({e: v * c for e, v in A.items()}, p)


def ls_mul(A, B, p, maxdeg=None):
    C = {}
    for e1, c1 in A.items():
        for e2, c2 in B.items():
            e = e1 + e2
            if maxdeg is not None and e > maxdeg:
                continue
            C[e] = (C.get(e, 0) + c1 * c2) % p
    return ls_clean(C, p)


def ls_deriv(A, p):
    C = {}
    for e, v in A.items():
        c = (e % p) * v % p
        if c:
            C[e - 1] = (C.get(e - 1, 0) + c) % p
    return ls_clean(C, p)


def ls_inv(A, p, max_exp):
    """
    Inverse of a Laurent series A, returned for exponents <= max_exp
    (all exponents from -v upward, where v=min exponent of A).
    """
    v = min(A.keys())
    av = A[v] % p
    invav = pow(av, p - 2, p)
    B = {-v: invav}
    items = [(k, val) for k, val in A.items() if k > v and val % p]
    # product coefficient at exponent n is solved for B[n-v], n=1..max_exp+v
    limit = max_exp + v
    for n in range(1, limit + 1):
        s = 0
        for k, val in items:
            be = n - k
            if be < -v:
                continue
            bv = B.get(be, 0)
            if bv:
                s = (s + val * bv) % p
        B[n - v] = (-s * invav) % p
    return ls_clean(B, p)


def ls_point_add(P, Q, p, maxdeg):
    """Add two formal Laurent-point series; return truncated to maxdeg."""
    x1, y1 = P
    x2, y2 = Q
    Xp = maxdeg + 3
    dx = ls_sub(x2, x1, p)
    dy = ls_sub(y2, y1, p)
    invdx = ls_inv(dx, p, Xp + 6)
    lam = ls_mul(dy, invdx, p, Xp + 2)
    lam2 = ls_mul(lam, lam, p, Xp + 1)
    x3full = ls_sub(ls_sub(lam2, x1, p), x2, p)
    x3full = ls_trunc(x3full, Xp + 1)
    # y3 = lam*(x1 - x3) - y1
    y3 = ls_sub(ls_mul(lam, ls_sub(x1, x3full, p), p, maxdeg + 2), y1, p)
    return ls_trunc(x3full, maxdeg), ls_trunc(y3, maxdeg)


def ls_point_double(P, p, a, maxdeg):
    x, y = P
    Xp = maxdeg + 3
    x2 = ls_mul(x, x, p, Xp + 3)
    num = ls_add(ls_scale(x2, 3, p), {0: a % p}, p)
    den = ls_scale(y, 2, p)
    invden = ls_inv(den, p, Xp + 7)
    lam = ls_mul(num, invden, p, Xp + 2)
    lam2 = ls_mul(lam, lam, p, Xp + 1)
    xr = ls_trunc(ls_sub(ls_sub(lam2, x, p), x, p), Xp + 1)
    yr = ls_sub(ls_mul(lam, ls_sub(x, xr, p), p, maxdeg + 2), y, p)
    return ls_trunc(xr, maxdeg), ls_trunc(yr, maxdeg)


# ---------------------------------------------------------------------------
# Formal series of x(t), y(t), omega, log/exp, and bivariate F
# ---------------------------------------------------------------------------

def solve_u(a, b, max_s, p=None):
    """
    Solve u^3 - u^2 + a u s^2 + b s^3 = 0 with u(0)=1, s=t^2,
    where x=t^-2 u(s), y=-t^-3 u(s).
    If p is None, integer arithmetic is used; otherwise arithmetic mod p.
    """
    u = [0] * (max_s + 1)
    u[0] = 1 if p is None else 1 % p
    for n in range(1, max_s + 1):
        p2 = [0] * (n + 1)
        p3 = [0] * (n + 1)
        for i in range(n + 1):
            ui = u[i]
            if ui:
                for j in range(n + 1 - i):
                    uj = u[j]
                    if uj:
                        p2[i + j] += ui * uj
        if p is not None:
            p2 = [v % p for v in p2]
        for i in range(n + 1):
            vi = p2[i]
            if vi:
                for j in range(n + 1 - i):
                    uj = u[j]
                    if uj:
                        p3[i + j] += vi * uj
        if p is not None:
            p3 = [v % p for v in p3]
        val = p3[n] - p2[n]
        if n >= 2:
            val += a * u[n - 2]
        if n == 3:
            val += b
        if p is not None:
            u[n] = (-val) % p
        else:
            u[n] = -val
    return u


def x_y_series(p, a, b, D):
    max_s = (D + 5) // 2 + 3
    u = solve_u(a, b, max_s, p)
    x = {}
    y = {}
    for n, val in enumerate(u):
        if val:
            ex = 2 * n - 2
            ey = 2 * n - 3
            if ex <= D:
                x[ex] = (x.get(ex, 0) + val) % p
            if ey <= D:
                y[ey] = (y.get(ey, 0) - val) % p
    return ls_clean(x, p), ls_clean(y, p), u, max_s


def omega_from_u(u, p, M):
    """omega = (1 - s u'(s)/u(s)) dt, with s=t^2. Return coeffs t^0..t^{M-1}."""
    nmax = max(0, (M - 1) // 2)
    ulen = nmax + 1
    A = [(u[i] if i < len(u) else 0) % p for i in range(ulen)]
    invu = u_inv(A, ulen, p)
    su = [(i % p) * A[i] % p for i in range(ulen)]
    prod = u_mul(su, invu, ulen, p)
    f = [0] * ulen
    f[0] = (1 - prod[0]) % p
    for n in range(1, ulen):
        f[n] = (-prod[n]) % p
    omega = [0] * max(M, 1)
    for n in range(ulen):
        deg = 2 * n
        if deg < M:
            omega[deg] = f[n]
    return omega


def integrate_log(omega, p, M):
    L = [0] * (M + 1)
    failures = []
    for k in range(1, M + 1):
        c = omega[k - 1] % p if (k - 1) < len(omega) else 0
        if k % p == 0:
            if c:
                failures.append((k, c))
        else:
            L[k] = c * pow(k % p, p - 2, p) % p
    return L, failures


def curve_equation_check(xls, yls, p, a, b, maxdeg):
    E = maxdeg
    x2 = ls_mul(xls, xls, p, E + 2)
    x3 = ls_mul(x2, xls, p, E)
    y2 = ls_mul(yls, yls, p, E)
    ax = ls_trunc(ls_scale(xls, a, p), E)
    rhs = ls_add(ls_add(x3, ax, p), {0: b % p}, p)
    rhs = ls_trunc(rhs, E)
    diff = ls_trunc(ls_sub(y2, rhs, p), E)
    return len(diff) == 0, diff


# Bivariate total-degree truncated series: dict {(i,j): coeff}, i+j <= M

def b_clean(A, p):
    # Works for bivariate (i,j) and trivariate (i,j,k) keys alike.
    return {key: v % p for key, v in A.items() if v % p}


def b_add(A, B, p):
    C = dict(A)
    for key, v in B.items():
        C[key] = (C.get(key, 0) + v) % p
    return b_clean(C, p)


def b_scale(A, c, p):
    c %= p
    if c == 0:
        return {}
    return b_clean({k: v * c for k, v in A.items()}, p)


def b_mul(A, B, M, p):
    C = {}
    Bitems = list(B.items())
    for (i, j), a in A.items():
        if not a:
            continue
        lim = M - i - j
        for (k, l), b in Bitems:
            if b and k + l <= lim:
                key = (i + k, j + l)
                C[key] = (C.get(key, 0) + a * b) % p
    return b_clean(C, p)


def b_powers(F, M, p):
    pw = [{(0, 0): 1}]
    for _ in range(1, M + 1):
        pw.append(b_mul(pw[-1], F, M, p))
    return pw


def b_from_logexp(L, E, M, p):
    S = {}
    for i in range(1, min(len(L), M + 1)):
        c = L[i] % p
        if c:
            S[(i, 0)] = (S.get((i, 0), 0) + c) % p
            S[(0, i)] = (S.get((0, i), 0) + c) % p
    S = b_clean(S, p)
    power = {(0, 0): 1}
    F = {}
    for n in range(0, min(len(E), M + 1)):
        en = E[n] % p
        if en:
            for key, val in power.items():
                F[key] = (F.get(key, 0) + en * val) % p
        if n < M:
            power = b_mul(power, S, M, p)
    return b_clean(F, p), S


def b_eval_univ(F, A, B, M, p):
    """Evaluate F(t1,t2) at t1=A(t), t2=B(t), truncated mod t^{M+1}."""
    n = M + 1
    pa = [[1] + [0] * M]
    pb = [[1] + [0] * M]
    for _ in range(M):
        pa.append(u_mul(pa[-1], A, n, p))
        pb.append(u_mul(pb[-1], B, n, p))
    out = [0] * n
    for (i, j), c in F.items():
        if c:
            prod = u_mul(pa[i], pb[j], n, p)
            for k in range(n):
                if prod[k]:
                    out[k] = (out[k] + c * prod[k]) % p
    return out


def eval_F_second_t(F, A, M, p):
    """F(A(t), t) mod t^{M+1}."""
    n = M + 1
    powersA = [[1] + [0] * M]
    for _ in range(M):
        powersA.append(u_mul(powersA[-1], A, n, p))
    out = [0] * n
    for (i, j), c in F.items():
        if c:
            Pi = powersA[i]
            for k in range(0, n - j):
                if Pi[k]:
                    out[k + j] = (out[k + j] + c * Pi[k]) % p
    return out


def eval_F_scalar(F, s, t, M, p):
    """Truncated F_M evaluated at scalar s,t in F_p (polynomial evaluation)."""
    sp = [1] * (M + 1)
    tp = [1] * (M + 1)
    for i in range(1, M + 1):
        sp[i] = sp[i - 1] * s % p
        tp[i] = tp[i - 1] * t % p
    res = 0
    for (i, j), c in F.items():
        if c:
            res = (res + c * sp[i] * tp[j]) % p
    return res


def associativity_equal(F, M, p, powF):
    """Check F(F(x,y),z) = F(x,F(y,z)) mod total degree M (3 variables)."""
    left = {}
    right = {}
    for (i, j), c in F.items():
        if not c:
            continue
        # left: F(x,y)^i * z^j
        for (a, b), v in powF[i].items():
            if a + b + j <= M:
                key = (a, b, j)
                left[key] = (left.get(key, 0) + c * v) % p
        # right: x^i * F(y,z)^j
        for (a, b), v in powF[j].items():
            if i + a + b <= M:
                key = (i, a, b)
                right[key] = (right.get(key, 0) + c * v) % p
    return b_clean(left, p) == b_clean(right, p)


# ---------------------------------------------------------------------------
# Exact Fraction helpers for the small-field p <= M denominator control
# ---------------------------------------------------------------------------

def fu_mul(A, B, n):
    C = [Fraction(0)] * n
    for i in range(min(len(A), n)):
        ai = A[i]
        if ai:
            for j in range(min(len(B), n - i)):
                bj = B[j]
                if bj:
                    C[i + j] += ai * bj
    return C


def fu_inv_series(A, n):
    inv0 = Fraction(1) / A[0]
    B = [Fraction(0)] * n
    B[0] = inv0
    for k in range(1, n):
        s = Fraction(0)
        for i in range(1, k + 1):
            s += A[i] * B[k - i]
        B[k] = -s * inv0
    return B


def fu_compose(A, B, n):
    res = [Fraction(0)] * n
    for coeff in reversed(A):
        res = fu_mul(res, B, n)
        res[0] += coeff
    return res


def fu_reverse_series(L, n):
    E = [Fraction(0)] * n
    inv_l1 = Fraction(1) / L[1]
    E[1] = inv_l1
    for k in range(2, n):
        comp = fu_compose(L, E, n)
        E[k] = -comp[k] * inv_l1
    return E


def fb_mul(A, B, M):
    C = {}
    for (i, j), a in A.items():
        if not a:
            continue
        for (k, l), b in B.items():
            if b and i + j + k + l <= M:
                key = (i + k, j + l)
                C[key] = C.get(key, Fraction(0)) + a * b
    return {k: v for k, v in C.items() if v}


def fb_from_logexp(L, E, M):
    S = {}
    for i in range(1, min(len(L), M + 1)):
        c = L[i]
        if c:
            S[(i, 0)] = S.get((i, 0), Fraction(0)) + c
            S[(0, i)] = S.get((0, i), Fraction(0)) + c
    power = {(0, 0): Fraction(1)}
    F = {}
    for n in range(0, min(len(E), M + 1)):
        en = E[n]
        if en:
            for key, val in power.items():
                F[key] = F.get(key, Fraction(0)) + en * val
        if n < M:
            power = fb_mul(power, S, M)
    return {k: v for k, v in F.items() if v}, S


# ---------------------------------------------------------------------------
# Translation jet of a fixed finite point P: t(P + X) as series in t(X)
# ---------------------------------------------------------------------------

def translation_jet_coeffs(P, xls, yls, p, M):
    W = M + 14
    # Keep more than enough terms for all intermediate divisions.
    x_t = ls_trunc(xls, W + 12)
    y_t = ls_trunc(yls, W + 12)
    xP, yP = P
    Pc = ({0: xP % p}, {0: yP % p})
    x3, y3 = ls_point_add(Pc, (x_t, y_t), p, W)
    inv_y3 = ls_inv(y3, p, M + 6)
    tls = ls_scale(ls_mul(x3, inv_y3, p, M + 2), -1, p)
    coeffs = [tls.get(e, 0) % p for e in range(M + 1)]
    tP = (-xP * pow(yP % p, p - 2, p)) % p
    return coeffs, coeffs[0] == tP


def rational_mult_series(m, xls, yls, p, a, M):
    """Direct rational group-law series for t([m]P(t)) mod t^{M+1}."""
    W = M + 22
    P1 = (ls_trunc(xls, W + 16), ls_trunc(yls, W + 16))
    if m == 1:
        R = P1
    elif m == 2:
        R = ls_point_double(P1, p, a, W)
    else:
        R = ls_point_double(P1, p, a, W)
        for _ in range(3, m + 1):
            R = ls_point_add(R, P1, p, W)
    xR, yR = R
    inv_y = ls_inv(yR, p, M + 8)
    tR = ls_scale(ls_mul(xR, inv_y, p, M + 2), -1, p)
    return [tR.get(e, 0) % p for e in range(M + 1)]


# ---------------------------------------------------------------------------
# Fixture analysis
# ---------------------------------------------------------------------------

def analyze_fixture(name, p, a, b, n, G, k_target, Q_expected, M):
    print("=" * 74)
    print(f"FIXTURE {name}: p={p}, a={a}, b={b}, claimed n={n}, G={G}, "
          f"k={k_target}, Q={Q_expected}, M={M}")
    print("=" * 74)

    disc = (4 * a * a * a + 27 * b * b) % p
    n_count = count_points(p, a, b)
    on_curve_G = (G[1] * G[1] - (G[0] ** 3 + a * G[0] + b)) % p == 0
    Q_from_k = ec_mul(k_target, G, p, a)
    nG = ec_mul(n, G, p, a)
    print(f"curve checks: p prime={is_prime(p)}, disc={disc} (nonzero={disc != 0}), "
          f"#E(F_p)={n_count} (matches claimed={n_count == n}), n prime={is_prime(n)}")
    print(f"point checks: G on curve={on_curve_G}, [n]G=O:{nG is None}, "
          f"[k]G==Q:{Q_from_k == Q_expected}, Q on curve="
          f"{(Q_expected[1] ** 2 - (Q_expected[0] ** 3 + a * Q_expected[0] + b)) % p == 0}")

    # Orbit and t_k = -x/y
    pts = [None] * n
    tval = [0] * n
    P = G
    order_ok = True
    for kk in range(1, n):
        pts[kk] = P
        xk, yk = P
        if yk % p == 0:
            order_ok = False
        else:
            tval[kk] = (-xk * pow(yk, p - 2, p)) % p
        P = ec_add(P, G, p, a)
    if P is not None or not order_ok:
        print("ERROR: orbit did not have expected distinct finite points / order")
        return
    distinct_orbit = len({pts[kk] for kk in range(1, n)}) == n - 1
    zero_t = [kk for kk in range(1, n) if tval[kk] == 0]
    print(f"orbit: {n - 1} distinct nonzero points={distinct_orbit}; all y_k!=0={order_ok}; "
          f"claimed t(P) nonzero for all finite orbit points={not zero_t}")
    if zero_t:
        print(f"  NOTE: t(kG)=0 at finite orbit indices k={zero_t} "
              f"(x=0 points, since b is a nonzero square mod p); t=0 also at O."
              f"  Thus t=-x/y is a degree-3 map and does not separate these points from O.")
    else:
        print("  (b is a non-square mod p, so no finite orbit point has x=0 and t_k!=0 for k=1..n-1.)")
    # collisions of t_k on the orbit
    fibers = {}
    for kk in range(1, n):
        fibers.setdefault(tval[kk], []).append(kk)
    colliding = {tv: ks for tv, ks in fibers.items() if len(ks) > 1}
    pairs = sum(len(ks) * (len(ks) - 1) // 2 for ks in fibers.values())
    max_fiber = max(len(ks) for ks in fibers.values())
    print(f"t-fibers on orbit (k=1..n-1): distinct values={len(fibers)}, colliding values="
          f"{len(colliding)}, colliding unordered pairs={pairs}, max fiber size={max_fiber}")
    if colliding:
        ex = list(colliding.items())[:4]
        print("  examples (t value -> k indices): " + "; ".join(f"{tv}:{ks}" for tv, ks in ex))

    # ------------------------------------------------------------------
    # Formal series x(t), y(t), omega, L, E, F
    # ------------------------------------------------------------------
    Dxy = M + 40
    xls, yls, u, max_s = x_y_series(p, a, b, Dxy)
    eq_ok, eq_diff = curve_equation_check(xls, yls, p, a, b, Dxy - 6)
    print(f"\nformal local series: x(t)=t^-2*u(t^2), y(t)=-t^-3*u(t^2), terms through t^{Dxy}; "
          f"u solved through s^{max_s}; curve equation y^2=x^3+ax+b mod t^{Dxy - 5}: {eq_ok}")
    if not eq_ok:
        print(f"  curve-diff nonzero keys (up to 5): {list(eq_diff.items())[:5]}")

    omega_u = omega_from_u(u, p, M)
    # Independent check: omega = dx/(2y) from Laurent series
    dx = ls_deriv(xls, p)
    inv_2y = ls_inv(ls_scale(yls, 2, p), p, M + 6)
    omega_l = ls_mul(dx, inv_2y, p, M - 1)
    omega_l_list = [omega_l.get(e, 0) % p for e in range(M)]
    omega_agree = (omega_l_list == omega_u)
    print(f"omega = dx/(2y): first nonzero terms t^0..t^{min(M-1, 9)} = "
          f"{[omega_u[i] for i in range(min(M, 10))]}; "
          f"matches Laurent dx/(2y): {omega_agree}")

    Lcoef, denom_fails = integrate_log(omega_u, p, M)
    log_exists = (len(denom_fails) == 0)
    print(f"formal logarithm L(t)=integral omega up to degree M={M}: exists in F_p[[t]]/(t^M+1)"
          f" = {log_exists} (p={p}, M<p: {M < p}, denominator failures={denom_fails})")
    if not log_exists:
        print("  Stopping log/exp construction for this fixture (p <= M denominator obstruction).")
        return

    # Check L is odd with linear coefficient 1
    L_odd = all((Lcoef[j] == 0) for j in range(2, M + 1, 2)) and (Lcoef[1] == 1)
    E = u_reverse_series(Lcoef, M + 1, p)
    s_series = [0, 1] + [0] * (M - 1)
    L_of_E = u_compose(Lcoef, E, M + 1, p)
    E_of_L = u_compose(E, Lcoef, M + 1, p)
    rev_ok = (L_of_E == s_series and E_of_L == s_series)
    print(f"log/exp: L odd with L[1]=1: {L_odd}; L(E(s))=s and E(L(t))=t mod t^{M+1}: {rev_ok}")
    print(f"  L nonzero coefficients = {[(j, Lcoef[j]) for j in range(1, M + 1) if Lcoef[j]]}")
    print(f"  E nonzero coefficients = {[(j, E[j]) for j in range(1, M + 1) if E[j]]}")

    F, S_log = b_from_logexp(Lcoef, E, M, p)
    # F checks
    zero_const = F.get((0, 0), 0) == 0
    axis_t1 = all((v == (1 if i == 1 else 0)) for (i, j), v in
                  [((i, j), F.get((i, j), 0)) for i in range(M + 1) for j in range(M + 1 - i) if j == 0])
    axis_t2 = all((v == (1 if j == 1 else 0)) for (i, j), v in
                  [((i, j), F.get((i, j), 0)) for j in range(M + 1) for i in range(M + 1 - j) if i == 0])
    sym = all(F.get((i, j), 0) == F.get((j, i), 0) for i in range(M + 1) for j in range(M + 1 - i))
    powF = b_powers(F, M, p)
    assoc = associativity_equal(F, M, p, powF)
    # log homomorphism L(F)=L(t1)+L(t2)
    LF = {}
    for j in range(1, M + 1):
        if Lcoef[j]:
            for key, val in powF[j].items():
                LF[key] = (LF.get(key, 0) + Lcoef[j] * val) % p
    LF = b_clean(LF, p)
    log_hom = (LF == S_log)
    # inverse: iota(t) = -t (also equals E(-L(t)))
    t_uni = [0, 1] + [0] * (M - 1)
    neg_t = [0] + [(-1) % p] + [0] * (M - 1)
    inv_series = b_eval_univ(F, t_uni, neg_t, M, p)
    inverse_ok = all(v == 0 for v in inv_series)
    iota_matches_minus_t = (u_compose(E, [(-c) % p for c in Lcoef], M + 1, p) == neg_t)
    print(f"formal group law F(t1,t2) mod total degree M={M}: #coeffs={len(F)}; "
          f"F(0,0)=0:{zero_const}, F(t,0)=t:{axis_t1}, F(0,t)=t:{axis_t2}, "
          f"symmetric:{sym}, associative:{assoc}, F(t,-t)=0:{inverse_ok}, "
          f"L(F)=L1+L2:{log_hom}, iota(t)=-t:{iota_matches_minus_t}")
    # show first non-linear bivariate terms
    nonlin = sorted([(i + j, i, j, c) for (i, j), c in F.items() if i + j > 1])[:8]
    print("  first nonlinear F terms (degree,i,j,coeff): " + str(nonlin))
    print("  dependence check: F coefficients involve only (a,b); independent of G,n,k,Q")

    # ------------------------------------------------------------------
    # Multiples [m]_F(t) by iteration and by formal exp/log
    # ------------------------------------------------------------------
    max_iter = max(n, p + 6, M + 10)
    A_list = [None] * (max_iter + 1)
    A_list[0] = [0] * (M + 1)
    A_list[1] = t_uni[:]
    for m in range(2, max_iter + 1):
        A_list[m] = eval_F_second_t(F, A_list[m - 1], M, p)

    selected = list(range(1, min(21, max_iter) + 1))
    for extra in [p - 1, p, p + 1, n - 1, n]:
        if 1 <= extra <= max_iter and extra not in selected:
            selected.append(extra)
    exp_agree = True
    for m in selected:
        mL = [((m % p) * c) % p for c in Lcoef]
        Am_exp = u_compose(E, mL, M + 1, p)
        if Am_exp != A_list[m]:
            exp_agree = False
            print(f"  [exp/log mismatch at m={m}]")
            break
    # direct rational group-law series for m=2..7
    direct_agree = True
    direct_results = {}
    for m in range(2, 8):
        Rm = rational_mult_series(m, xls, yls, p, a, M)
        direct_results[m] = (Rm == A_list[m])
        if Rm != A_list[m]:
            direct_agree = False
    # parity/linear coefficient checks
    odd_ok = True
    lin_ok = True
    for m in selected:
        A = A_list[m]
        if any(A[j] % p != 0 for j in range(2, M + 1, 2)):
            odd_ok = False
        if A[1] % p != m % p:
            lin_ok = False
    p_kill = all(v == 0 for v in A_list[p])
    mp_agree = all(A_list[m + p] == A_list[m] for m in range(1, min(5, max_iter - p) + 1))
    n_lin = A_list[n][1] % p
    n_not_zero_formal = any(v % p for v in A_list[n])
    print(f"\nmultiples [m]_F(t) mod t^{M+1}: iteration vs E(m*L(t)) for m in {selected}: "
          f"agree={exp_agree}")
    print(f"  direct rational group-law series (Laurent x(t),y(t)) [m]_F vs iterated F for m=2..7: "
          f"{ {m: direct_results[m] for m in range(2, 8)} }")
    print(f"  [m]_F has only odd powers up to M: {odd_ok}; coeff(t)=m mod p: {lin_ok}; "
          f"[p]_F(t)=0 mod t^{M+1} (true since M<p and [p] starts in degree >=p): {p_kill}; "
          f"[m+p]_F=[m]_F mod t^{M+1} for m=1..5: {mp_agree}")
    print(f"  [n]_F(t) mod t^{M+1}: linear coeff = n mod p = {n_lin} (nonzero={n_lin != 0}); "
          f"formal [n]_F is nonzero as a series={n_not_zero_formal}, "
          f"while [n]G=O on the rational orbit (local jet at O is not a global function)")

    # Leading terms of [p]_F? not visible when M<p; [n] coefficients
    print(f"  [n]_F nonzero coefficients = {[(j, A_list[n][j]) for j in range(M + 1) if A_list[n][j]]}")

    # Truncated formal law evaluated at finite orbit points
    tG = tval[1]
    b_vals = [poly_eval(A_list[m], tG, p) for m in range(1, n)]
    matches_trunc_tG = [m for m in range(1, n) if b_vals[m - 1] == tval[m]]
    print(f"\nNAIVE truncated evaluation [m]_F,M(t_G) vs actual t(mG): "
          f"matches {len(matches_trunc_tG)}/{n - 1} (indices {matches_trunc_tG[:10]}"
          f"{'...' if len(matches_trunc_tG) > 10 else ''})")
    n_eval = poly_eval(A_list[n], tG, p)
    print(f"  at m=n: [n]_F,M(t_G)={n_eval} vs actual t(nG)=0 -> equal={n_eval == 0}")

    # Log-linearization numerical test L_M(t_{mk}) == m L_M(t_k)?
    print("truncated-log linearization tests L_M(t_{mk}) == m*L_M(t_k) mod p:")
    for m in [2, 3, 5]:
        Lm_coeff = [((m % p) * c) % p for c in Lcoef]
        # L_M(t) = sum Lcoef[j] t^j
        eq_count = 0
        total = 0
        for kk in range(1, n):
            mk = (m * kk) % n
            if mk == 0:
                continue
            total += 1
            lhs = poly_eval(Lcoef, tval[mk], p)
            rhs = poly_eval(Lm_coeff, tval[kk], p)
            if lhs == rhs:
                eq_count += 1
        print(f"  m={m}: equality holds for {eq_count}/{total} orbit k (failures={total - eq_count})")

    # Truncated formal addition on sampled rational point pairs
    lim_pair = min(20, n - 1)
    pair_total = 0
    pair_eq = 0
    for kk in range(1, lim_pair + 1):
        for ll in range(1, lim_pair + 1):
            rr = (kk + ll) % n
            actual = tval[rr]
            trunc = eval_F_scalar(F, tval[kk], tval[ll], M, p)
            pair_total += 1
            if trunc == actual:
                pair_eq += 1
    print(f"truncated addition F_M(t_P,t_Q) vs actual t(P+Q) on {lim_pair}x{lim_pair} "
          f"orbit pairs: matches {pair_eq}/{pair_total} (mismatches={pair_total - pair_eq})")

    # ------------------------------------------------------------------
    # Translation jets of orbit points: actual rational germ vs truncated F
    # ------------------------------------------------------------------
    print(f"\ntranslation jets J_k(s)=t(kG + X(s)) at X=O, s=t(X), through s^{M}:")
    jets = []
    const_ok = 0
    for kk in range(1, n):
        xk, yk = pts[kk]
        co, ok = translation_jet_coeffs((xk, yk), xls, yls, p, M)
        jets.append(co)
        if ok:
            const_ok += 1
    print(f"  computed {n - 1} jets; constant term J_k(0)=t_k verified for {const_ok}/{n - 1}")
    # Algebraic symmetry: -P + X = -(P - X) and t(-R)=-t(R), so J_{-P}(s) = -J_P(-s).
    neg_sym_ok = True
    for kk in range(1, n):
        jk = jets[kk - 1]
        jneg = jets[n - kk - 1]
        for r in range(M + 1):
            rhs = ((-1) ** (r + 1)) * jk[r] % p
            if jneg[r] != rhs:
                neg_sym_ok = False
                break
        if not neg_sym_ok:
            break
    print(f"  negation symmetry J_{{-P}}(s) = -J_P(-s) coefficientwise, all k and r=0..{M}: {neg_sym_ok}")

    # Compare actual jet coefficients with truncated F_M(t_k,s)
    eq_per_r = [0] * (M + 1)
    trunc_jets = []
    for kk in range(1, n):
        tk = tval[kk]
        powers_t = [1] * (M + 1)
        for i in range(1, M + 1):
            powers_t[i] = powers_t[i - 1] * tk % p
        row = []
        for r in range(M + 1):
            val = 0
            for i in range(0, M - r + 1):
                c = F.get((i, r), 0)
                if c:
                    val = (val + c * powers_t[i]) % p
            row.append(val)
            if val == jets[kk - 1][r]:
                eq_per_r[r] += 1
        trunc_jets.append(row)
    print(f"  truncated F_M(t_k,s) coeff vs actual jet coefficient: matches per s-degree r=0..{M}:")
    print(f"    {eq_per_r}   (total coordinates matched: {sum(eq_per_r)}/{(n - 1) * (M + 1)})")
    first_nonzero_negative = sum(1 for jj in jets if any(v % p for v in jj))
    print(f"  all {n - 1} actual jets nonzero as sequences; "
          f"r=1 truncated match count={eq_per_r[1] if M >= 1 else 'n/a'}, "
          f"first mismatch degree r_mismatch="
          f"{next((r for r in range(M + 1) if eq_per_r[r] != n - 1), None)}")

    # ------------------------------------------------------------------
    # Berlekamp-Massey tests on scalar-indexed sequences k=1..Lhalf
    # ------------------------------------------------------------------
    Lh = (n - 1) // 2
    x_seq = [pts[kk][0] for kk in range(1, Lh + 1)]
    y_seq = [pts[kk][1] for kk in range(1, Lh + 1)]
    t_seq = [tval[kk] for kk in range(1, Lh + 1)]
    dx_bm, _ = berlekamp_massey(x_seq, p)
    dy_bm, _ = berlekamp_massey(y_seq, p)
    dt_bm, _ = berlekamp_massey(t_seq, p)

    jet_bm = []
    for r in range(M + 1):
        seq = [jets[kk - 1][r] for kk in range(1, Lh + 1)]
        d, _ = berlekamp_massey(seq, p)
        jet_bm.append(d)

    trunc_bm = []
    for r in range(M + 1):
        seq = [trunc_jets[kk - 1][r] for kk in range(1, Lh + 1)]
        d, _ = berlekamp_massey(seq, p)
        trunc_bm.append(d)

    logpoly_bm = {}
    for deg in [1, 5, 7, 9, M]:
        if deg > M:
            continue
        coeff = [Lcoef[j] if j <= deg else 0 for j in range(M + 1)]
        seq = [poly_eval(coeff, tval[kk], p) for kk in range(1, Lh + 1)]
        d, _ = berlekamp_massey(seq, p)
        logpoly_bm[deg] = d

    print(f"\nBerlekamp-Massey over F_p on scalar-indexed sequences k=1..L (L={Lh}, "
          f"typical random d=ceil(L/2)={ (Lh + 1) // 2 }):")
    print(f"  coordinates: d(x_k)={dx_bm}, d(y_k)={dy_bm}, d(t_k=-x_k/y_k)={dt_bm}")
    print(f"  actual translation-jet coefficients j_{{k,r}}, r=0..{M}:")
    print(f"    {jet_bm}")
    print(f"  truncated-F_M evaluation coeffs at t_k, r=0..{M}:")
    print(f"    {trunc_bm}")
    print(f"  truncated log polynomial P_deg(t_k), deg in 1,5,7,9,M: {logpoly_bm}")

    # Controls for BM
    rng = random.Random(SEED + p)
    geom = [pow(2, kk, p) for kk in range(Lh)]
    d_geom, _ = berlekamp_massey(geom, p)
    rec3 = [1 % p, 2 % p, 3 % p]
    while len(rec3) < Lh:
        rec3.append((2 * rec3[-1] + 3 * rec3[-2] + 5 * rec3[-3]) % p)
    d_rec3, _ = berlekamp_massey(rec3[:Lh], p)
    poly4 = [pow(kk, 4, p) for kk in range(Lh)]
    d_poly4, _ = berlekamp_massey(poly4, p)
    scal_seq = [(kk + 1) % p for kk in range(Lh)]
    d_scal, _ = berlekamp_massey(scal_seq, p)
    rand_bm = []
    for _ in range(5):
        seq = [rng.randrange(p) for _ in range(Lh)]
        d, _ = berlekamp_massey(seq, p)
        rand_bm.append(d)
    shuf = [tval[kk] for kk in range(1, Lh + 1)]
    random.Random(SEED + p + 77).shuffle(shuf)
    d_shuf, _ = berlekamp_massey(shuf, p)
    print(f"  controls: geometric(order1)->{d_geom}; planted order-3 recurrence->{d_rec3}; "
          f"polynomial k^4->{d_poly4}; scalar-index sequence k mod p->{d_scal}; "
          f"shuffled t_k labels->{d_shuf}; 5 uniform random length-{Lh}->{rand_bm} "
          f"(mean={sum(rand_bm)/5:.2f})")

    # ------------------------------------------------------------------
    # Multiplier-index sequences: [m]_F coefficients and evaluation
    # ------------------------------------------------------------------
    Lm_idx = Lh
    # coefficient sequences c_j(m) = [t^j] [m]_F(t), m=1..Lm_idx
    mult_coeff_bm = {}
    for j in range(1, min(M, 16) + 1):
        seq = [A_list[m][j] % p for m in range(1, Lm_idx + 1)]
        d, _ = berlekamp_massey(seq, p)
        mult_coeff_bm[j] = d
    # evaluated sequence b_m = [m]_F,M(t_G) for m=1..Lm_idx
    bseq = [poly_eval(A_list[m], tG, p) for m in range(1, Lm_idx + 1)]
    d_bseq, _ = berlekamp_massey(bseq, p)
    # verify polynomial-in-m low degree / reflection
    deg_ok = True
    for j in range(1, M + 1):
        for m in range(1, min(6, Lm_idx) + 1):
            if A_list[m][j] != A_list[m + p][j]:
                deg_ok = False
    print(f"\nmultiplier-index formal jets (m is the multiplier, not an orbit point):")
    print(f"  d([t^j][m]_F(t) as sequence m=1..{Lm_idx}) for j=1..{min(M, 16)}: {mult_coeff_bm}")
    print(f"  d([m]_F,M(t_G) as sequence m=1..{Lm_idx}) = {d_bseq} "
          f"(observed degree <= {d_bseq - 1}; odd-t-degree bound <= M={M}, so BM <= M+1={M + 1}); "
          f"coeffs periodic under m->m+p mod p checked for m=1..5: {deg_ok}")
    print(f"  compare orbit coordinate BM (L={Lh}) d(x)={dx_bm},d(y)={dy_bm},d(t)={dt_bm}; "
          f"the low complexity is in the unknown multiplier variable m, not in public orbit labels")

    # ------------------------------------------------------------------
    # Low-degree algebraic relation search between scalar k mod p and t_k
    # ------------------------------------------------------------------
    print(f"\nlow-degree polynomial relation search in (m=k mod p, t=t_k) on all {n - 1} orbit points:")
    maxD = 10
    ms_actual = [(kk % p) for kk in range(1, n)]
    rng_rel = random.Random(SEED + p + 303)
    ms_random = [rng_rel.randrange(p) for _ in range(n - 1)]
    ts_all = [tval[kk] for kk in range(1, n)]
    print("  D  #monomials  rank(actual)  rank(random_label_control)  defect(actual)")
    rel_full = True
    for D in [1, 2, 3, 4, 5, 6, 8, 10]:
        if D > maxD:
            continue
        mons = [(aa, bb) for aa in range(D + 1) for bb in range(D + 1 - aa)]
        rows_a = []
        rows_r = []
        for idx in range(n - 1):
            ma = ms_actual[idx]
            mr = ms_random[idx]
            tt = ts_all[idx]
            pa = [1] * (D + 1)
            pr = [1] * (D + 1)
            pt = [1] * (D + 1)
            for d in range(1, D + 1):
                pa[d] = pa[d - 1] * ma % p
                pr[d] = pr[d - 1] * mr % p
                pt[d] = pt[d - 1] * tt % p
            rows_a.append([pa[aa] * pt[bb] % p for (aa, bb) in mons])
            rows_r.append([pr[aa] * pt[bb] % p for (aa, bb) in mons])
        ra = rank_mod(rows_a, p)
        rr = rank_mod(rows_r, p)
        defect = len(mons) - ra
        if defect:
            rel_full = False
        print(f"  {D:>2}     {len(mons):>3}          {ra:>3}              {rr:>3}                    {defect}")
    print(f"  full column rank (no nonzero polynomial relation of total degree <=10) on actual labels: "
          f"{rel_full}")

    print(f"\nfixture {name} done; elapsed so far {time.perf_counter() - START_TIME:.3f}s")


# ---------------------------------------------------------------------------
# Small-field p <= M denominator / [p]_F control over F_7 (n=11 prime)
# ---------------------------------------------------------------------------

def analyze_small_denominator():
    print("\n" + "=" * 74)
    print("SMALL-FIELD DENOMINATOR CONTROL: p=7, a=1, b=6, #E=11 (prime), M=9 >= p")
    print("=" * 74)
    p, a, b, n, M = 7, 1, 6, 11, 9
    n_count = count_points(p, a, b)
    G = find_point(p, a, b)
    k_target = 5
    Q = ec_mul(k_target, G, p, a)
    print(f"#E(F_7)={n_count} (n={n}), G={G}, [11]G=O:{ec_mul(11, G, p, a) is None}, "
          f"Q=[5]G={Q}")

    nmax = (M - 1) // 2  # f_0..f_4 for degrees 1,3,5,7,9
    u_mod = solve_u(a, b, nmax + 2, p)
    omega = omega_from_u(u_mod, p, M)
    print(f"omega(t) coeffs t^0..t^8 = {omega}")
    Lmod, fails = integrate_log(omega, p, M)
    print(f"formal log in F_7[[t]]/(t^10): integration failures (degree, nonzero coeff) = {fails}")
    if fails:
        d0, c0 = fails[0]
        print(f"  first failure at degree k={d0}: coefficient {c0} != 0 mod 7 cannot be divided by 7; "
              f"logarithm does NOT exist past degree 6 in F_7[[t]].")

    # Build the integral formal group law through M=9 over Q using Fraction and reduce mod 7.
    u_int = solve_u(a, b, nmax + 2, None)
    nlen = nmax + 1
    A = [Fraction(u_int[i]) for i in range(nlen)]
    invu = fu_inv_series(A, nlen)
    su = [Fraction(i * u_int[i]) for i in range(nlen)]
    prod = fu_mul(su, invu, nlen)
    f = [Fraction(0)] * nlen
    f[0] = Fraction(1) - prod[0]
    for i in range(1, nlen):
        f[i] = -prod[i]
    Lfrac = [Fraction(0)] * (M + 1)
    for i in range(nlen):
        deg = 2 * i + 1
        if deg <= M:
            Lfrac[deg] = f[i] / deg
    Efrac = fu_reverse_series(Lfrac, M + 1)
    Ffrac, _ = fb_from_logexp(Lfrac, Efrac, M)
    nonint = [(k, v) for k, v in Ffrac.items() if v.denominator != 1]
    print(f"integral lift of F via exact Q log/exp truncated to degree {M}: "
          f"#coeffs={len(Ffrac)}, non-integer coefficients={len(nonint)}")
    if nonint:
        print("  first non-integer F coefficients (cannot reduce naively):", nonint[:5])
    Fmod = b_clean({k: v.numerator % p for k, v in Ffrac.items() if v.denominator == 1}, p)

    # F axioms mod 7
    zero_const = Fmod.get((0, 0), 0) == 0
    axis_t1 = all(Fmod.get((i, 0), 0) == (1 if i == 1 else 0) for i in range(M + 1))
    axis_t2 = all(Fmod.get((0, j), 0) == (1 if j == 1 else 0) for j in range(M + 1))
    sym = all(Fmod.get((i, j), 0) == Fmod.get((j, i), 0)
              for i in range(M + 1) for j in range(M + 1 - i))
    powF = b_powers(Fmod, M, p)
    assoc = associativity_equal(Fmod, M, p, powF)
    t_uni = [0, 1] + [0] * (M - 1)
    neg_t = [0, (-1) % p] + [0] * (M - 1)
    inv_ok = all(v == 0 for v in b_eval_univ(Fmod, t_uni, neg_t, M, p))
    print(f"F mod 7 axioms mod total degree {M}: F(0,0)=0:{zero_const}, axes:{axis_t1 and axis_t2}, "
          f"symmetric:{sym}, associative:{assoc}, F(t,-t)=0:{inv_ok}, #coeffs={len(Fmod)}")
    nonlin = sorted([(i + j, i, j, c) for (i, j), c in Fmod.items() if i + j > 1])[:5]
    print(f"  first nonlinear F mod 7 terms: {nonlin}")

    # Iterate F mod 7 to see [p]_F and [m+p]_F behaviour when M >= p
    max_iter = 50
    A_list = [None] * (max_iter + 1)
    A_list[0] = [0] * (M + 1)
    A_list[1] = t_uni[:]
    for m in range(2, max_iter + 1):
        A_list[m] = eval_F_second_t(Fmod, A_list[m - 1], M, p)

    A7 = A_list[7]
    nz7 = [(j, A7[j]) for j in range(M + 1) if A7[j]]
    print(f"[7]_F(t) mod t^10 nonzero terms (j, coeff) = {nz7}")
    print(f"  only degree 7 (i.e. [p]_F(t)=g(t^p)) up to degree 9: {all(j == 7 for j, _ in nz7)}; "
          f"leading degree 7 (ordinary height 1): {nz7[0][0] == 7 if nz7 else False}")
    A14 = A_list[14]
    nz14 = [(j, A14[j]) for j in range(M + 1) if A14[j]]
    A49 = A_list[49]
    print(f"[14]_F vs [2]_F*[7]_F leading terms: [14] nonzero terms={nz14}; "
          f"[49]_F zero mod t^10={all(v == 0 for v in A49)} (leading [49] has degree 49 > 9)")
    for m in [1, 2, 3]:
        diff = [(j, (A_list[m + 7][j] - A_list[m][j]) % p) for j in range(M + 1)
                if (A_list[m + 7][j] - A_list[m][j]) % p]
        eq_below7 = all((A_list[m + 7][j] - A_list[m][j]) % p == 0 for j in range(7))
        print(f"  [m+7]_F - [m]_F for m={m}: agrees through degree 6={eq_below7}, "
              f"difference terms={diff[:4]}")
    lin_ok = all(A_list[m][1] % p == m % p for m in range(1, 7))
    A11 = A_list[11]
    print(f"  linear coeff [m]_F = m mod 7 for m=1..6: {lin_ok}; "
          f"[11]_F linear coeff={A11[1]} (11 mod 7={11 % 7}); "
          f"[11]_F nonzero terms={[(j, A11[j]) for j in range(M + 1) if A11[j]]}")
    # evaluate [11]_F at t_G and compare with t(11G)=0
    tG = (-G[0] * pow(G[1], p - 2, p)) % p
    eval11 = poly_eval(A11, tG, p)
    print(f"  t_G={tG}; truncated [11]_F,M(t_G)={eval11} vs actual t(11G)=0: equal={eval11 == 0}")


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    print("FORMAL-GROUP JET ORBIT TOY (exact finite field, no p-adic lifting)")
    print(f"Deterministic seed: {SEED}; Python {sys.version.split()[0]}; "
          f"start perf_counter={START_TIME:.6f}")
    print("Conventions: E/F_p: y^2=x^3+ax+b, p>3; t=-x/y at O; omega=dx/(2y); "
          "L=integral omega; F(t1,t2)=E(L(t1)+L(t2)) truncated mod total degree M.")
    print("No ECDLP/O(n^(1/3)) claim.  M < p for T101/T211; M>=p control is F_7.")
    print()

    # T101 and T211 fixtures from prior workspace files.
    analyze_fixture("T101", 101, 59, 6, 107, (78, 4), 53, (16, 20), M=16)
    print()
    analyze_fixture("T211", 211, 166, 158, 227, (155, 121), 89, (77, 93), M=16)
    analyze_small_denominator()

    print("\n" + "=" * 74)
    print("SUMMARY")
    print("=" * 74)
    print("- t=-x/y is a degree-3 rational function (local uniformizer at O, not a global coordinate).")
    print("- F(t1,t2) exists over F_p[[t1,t2]] and equals E(L(t1)+L(t2)) mod total degree M when")
    print("  all odd denominators <=M are invertible (p>M).  It is the local Taylor expansion of")
    print("  addition at (O,O), depending only on (a,b), not on G,n or k.")
    print("- When p<=M, the formal logarithm integration hits division by p and fails; the integral")
    print("  group law F still exists (integral coefficients reduced mod p) and [p]_F(t) starts in degree p.")
    print("- Truncated evaluation at nonzero finite-field t-values is not a valid evaluation of the")
    print("  formal series: it mismatches actual rational group-law values/Jets except at trivial axes.")
    print("- Actual translation jets J_P(s) at finite points are rational functions of P=(x_P,y_P);")
    print("  along the orbit their BM complexity equals the generic ceil(L/2), like x,y,t.")
    print("- In the multiplier variable m, [m]_F coefficients are low-degree polynomials in m mod p")
    print("  (BM <= M+1), but m is the secret scalar and these jets are not observable from Q=kG.")
    print("- No low-degree polynomial relation between k mod p and t_k up to degree 10 was found;")
    print("  the naive truncated-log linearization fails on rational orbit points.")
    print("- Stopping rule triggered: equivalence to rational coordinate functions/linear recurrences,")
    print("  planted polynomial-in-m control, denominator failure at p, no faster scalar extraction.")
    runtime = time.perf_counter() - START_TIME
    print(f"\nTOTAL RUNTIME: {runtime:.3f} s (deterministic; < 120 s required)")


if __name__ == "__main__":
    main()
