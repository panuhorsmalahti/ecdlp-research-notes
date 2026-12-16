#!/usr/bin/env python3
"""
c11_multiatom_moment_toy.py

Deterministic, finite exact toy diagnostics for C11-11:
bounded multi-atom moment reconstruction in an order-search ball containing
t distinct represented solution integers u_i with aggregate weights a_i.

This is a FINITE ALGEBRA / FINITE-NET DIAGNOSTIC.  It implements:
  * exact rank-one elliptic-net weights Omega(v) (validated on Example 3.3);
  * actual order-search balls with genuine Omega weights on small curves;
  * exact Hankel/Prony and Berlekamp-Massey reconstruction over F_p;
  * residue lifting to a bounded integer interval and point/membership checks;
  * degeneracy and negative controls (M0=0, zero weights, p | multiplicity,
    coincident residues mod p, false support sizes, repeated roots, fallback).

It does NOT implement Zhang's Sections 5--8 theta/Gaussian evaluator.  Every
moment below is an exact finite sum over digit vectors or over the explicit
atoms of a finite ball.  No ECDLP, practical speedup, or O(n^(1/3)) claim is
made.

Run:  python c11_multiatom_moment_toy.py
"""

import math
import time
from collections import Counter

_T0 = time.perf_counter()
_ASSERTIONS = 0
_TESTS_RUN = 0
_TESTS_PASS = 0
_TESTS_FAIL = 0


def check(cond, msg=""):
    global _ASSERTIONS, _TESTS_RUN, _TESTS_PASS, _TESTS_FAIL
    _ASSERTIONS += 1
    _TESTS_RUN += 1
    if cond:
        _TESTS_PASS += 1
    else:
        _TESTS_FAIL += 1
        raise AssertionError(msg)


def section(title):
    print()
    print("=" * 78)
    print(title)
    print("=" * 78)


def sub(title):
    print()
    print("-- " + title)


# ---------------------------------------------------------------------------
# Small elliptic-curve arithmetic and rank-one elliptic net (short Weierstrass)
# ---------------------------------------------------------------------------

def ec_add(P, Q, A, p):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2 and (y1 + y2) % p == 0:
        return None
    if P == Q:
        lam = (3 * x1 * x1 + A) % p * pow((2 * y1) % p, -1, p) % p
    else:
        lam = (y2 - y1) % p * pow((x2 - x1) % p, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_mul(k, P, A, p):
    if k < 0:
        P = (P[0], (-P[1]) % p)
        k = -k
    R = None
    Q = P
    while k > 0:
        if k & 1:
            R = ec_add(R, Q, A, p)
        Q = ec_add(Q, Q, A, p)
        k >>= 1
    return R


class PrimeNet:
    """Rank-one net W_n = psi_n(P), n>=1, with W_0=0, W_{-n}=-W_n."""

    def __init__(self, p, A, B, x, y):
        self.p = p
        self.A = A % p
        self.B = B % p
        self.x = x % p
        self.y = y % p
        self.Z = (2 * self.y) % p
        self.F = (self.Z * self.Z) % p
        self.P = {1: 1 % p, 2: 1 % p}
        x2 = self.x * self.x % p
        x3 = x2 * self.x % p
        x4 = x2 * x2 % p
        x6 = x3 * x3 % p
        a2 = self.A * self.A % p
        b2 = self.B * self.B % p
        self.P[3] = (3 * x4 + 6 * self.A * x2 + 12 * self.B * self.x - a2) % p
        self.P[4] = (2 * x6 + 10 * self.A * x4 + 40 * self.B * x3
                     - 10 * a2 * x2 - 8 * self.A * self.B * self.x
                     - 16 * b2 - 2 * a2 * self.A) % p
        self.maxn = 4

    def ensure(self, N):
        p = self.p
        P = self.P
        F2 = self.F * self.F % p
        maxn = self.maxn
        while maxn < N:
            n = maxn + 1
            if n & 1:
                k = (n - 1) // 2
                if k >= 2:
                    pk = P[k]
                    pk3 = pk * pk % p * pk % p
                    pk1 = P[k + 1]
                    pk13 = pk1 * pk1 % p * pk1 % p
                    if k % 2 == 0:
                        val = (F2 * P[k + 2] % p * pk3 - P[k - 1] * pk13) % p
                    else:
                        val = (P[k + 2] * pk3 - F2 * P[k - 1] % p * pk13) % p
                    P[n] = val
            else:
                k = n // 2
                if k >= 3:
                    pk = P[k]
                    t1 = P[k + 2] * P[k - 1] % p * P[k - 1] % p
                    t2 = P[k - 2] * P[k + 1] % p * P[k + 1] % p
                    P[n] = pk * (t1 - t2) % p
            maxn = n
        self.maxn = maxn

    def W(self, n):
        if n == 0:
            return 0
        if n < 0:
            return (-self.W(-n)) % self.p
        self.ensure(n)
        if n % 2 == 0:
            return self.Z * self.P[n] % self.p
        return self.P[n]

    def X(self, v):
        p = self.p
        Wv = self.W(v)
        return (self.x * Wv * Wv - self.W(v + 1) * self.W(v - 1)) % p

    def C(self, b, v):
        p = self.p
        Wv = self.W(v)
        if Wv != 0:
            return self.W(b * v) * pow(Wv, -1, p) % p
        lb = (b * b - 1) // 2
        return (b % p) * pow(self.X(v), lb, p) % p


def omega_prime(net, chain, v):
    p = net.p
    t = len(chain) - 1
    total = 0
    for j in range(t):
        b = chain[j + 1] - chain[j]
        term = net.C(b, v)
        term = term * net.W((chain[j + 1] + chain[j]) * v + 2) % p
        for h in range(t + 1):
            if h != j and h != j + 1:
                wh = net.W(chain[h] * v + 1)
                term = term * wh % p * wh % p
        total = (total + term) % p
    return total


# ---------------------------------------------------------------------------
# F_{3^4} = F_81 tables and rank-one net (for the p | multiplicity control)
# ---------------------------------------------------------------------------

def _poly_mul3(a, b, modpoly):
    res = [0] * 7
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                res[i + j] = (res[i + j] + ai * bj) % 3
    for k in range(6, 3, -1):
        c = res[k]
        if c:
            for j in range(5):
                res[k - 4 + j] = (res[k - 4 + j] - c * modpoly[j]) % 3
    return tuple(res[:4])


def _to_trits(x):
    return tuple((x // (3 ** i)) % 3 for i in range(4))


def _from_trits(p):
    return sum(p[i] * (3 ** i) for i in range(4))


class GF81:
    def __init__(self):
        self.modpoly = (1, 0, 1, 1, 1)
        self.add = [[0] * 81 for _ in range(81)]
        self.mul = [[0] * 81 for _ in range(81)]
        self.neg = [0] * 81
        self.inv = [0] * 81
        self.one = 1
        for x in range(81):
            px = _to_trits(x)
            self.neg[x] = _from_trits(tuple((-c) % 3 for c in px))
            for y in range(81):
                py = _to_trits(y)
                self.add[x][y] = _from_trits(tuple((px[i] + py[i]) % 3 for i in range(4)))
                self.mul[x][y] = _from_trits(_poly_mul3(px, py, self.modpoly))
        for x in range(1, 81):
            for y in range(1, 81):
                if self.mul[x][y] == 1:
                    self.inv[x] = y
                    break

    def from_int(self, k):
        return k % 3


class GF81Net:
    def __init__(self, fld, A, B, x, y):
        self.fld = fld
        self.A = A
        self.B = B
        self.x = x
        self.y = y
        add, mul, neg = fld.add, fld.mul, fld.neg
        fi = fld.from_int
        self.Z = add[y][y]
        self.F = mul[self.Z][self.Z]
        x2 = mul[x][x]
        x3 = mul[x2][x]
        x4 = mul[x2][x2]
        x6 = mul[x3][x3]
        a2 = mul[A][A]
        b2 = mul[B][B]
        a3 = mul[a2][A]
        P3 = neg[a2]  # char 3: 3x^4+6Ax^2+12Bx-A^2 = -A^2
        def smul(k, v):
            return mul[fi(k)][v]
        P4 = 0
        for coef, val in ((2, x6), (10, mul[A][x4]), (40, mul[B][x3]),
                          (-10, mul[a2][x2]), (-8, mul[mul[A][B]][x]),
                          (-16, b2), (-2, a3)):
            P4 = add[P4][smul(coef, val)]
        self.P = {1: fld.one, 2: fld.one, 3: P3, 4: P4}
        self.maxn = 4

    def ensure(self, N):
        fld = self.fld
        add, mul, neg = fld.add, fld.mul, fld.neg
        P = self.P
        F = self.F
        F2 = mul[F][F]
        maxn = self.maxn
        while maxn < N:
            n = maxn + 1
            if n & 1:
                k = (n - 1) // 2
                if k >= 2:
                    pk = P[k]
                    pk3 = mul[mul[pk][pk]][pk]
                    pk1 = P[k + 1]
                    pk13 = mul[mul[pk1][pk1]][pk1]
                    if k % 2 == 0:
                        left = mul[mul[F2][P[k + 2]]][pk3]
                        right = mul[P[k - 1]][pk13]
                    else:
                        left = mul[P[k + 2]][pk3]
                        right = mul[mul[F2][P[k - 1]]][pk13]
                    P[n] = add[left][neg[right]]
            else:
                k = n // 2
                if k >= 3:
                    pk = P[k]
                    t1 = mul[mul[P[k + 2]][P[k - 1]]][P[k - 1]]
                    t2 = mul[mul[P[k - 2]][P[k + 1]]][P[k + 1]]
                    P[n] = mul[pk][add[t1][neg[t2]]]
            maxn = n
        self.maxn = maxn

    def W(self, n):
        if n == 0:
            return 0
        if n < 0:
            return self.fld.neg[self.W(-n)]
        self.ensure(n)
        if n % 2 == 0:
            return self.fld.mul[self.Z][self.P[n]]
        return self.P[n]

    def X(self, v):
        fld = self.fld
        add, mul, neg = fld.add, fld.mul, fld.neg
        Wv = self.W(v)
        return add[mul[self.x][mul[Wv][Wv]]][neg[mul[self.W(v + 1)][self.W(v - 1)]]]

    def pow(self, a, e):
        fld = self.fld
        res = fld.one
        base = a
        while e > 0:
            if e & 1:
                res = fld.mul[res][base]
            base = fld.mul[base][base]
            e >>= 1
        return res

    def C(self, b, v):
        fld = self.fld
        Wv = self.W(v)
        if Wv != 0:
            return fld.mul[self.W(b * v)][fld.inv[Wv]]
        lb = (b * b - 1) // 2
        return fld.mul[fld.from_int(b)][self.pow(self.X(v), lb)]


def omega_gf81(net, chain, v):
    fld = net.fld
    add, mul = fld.add, fld.mul
    t = len(chain) - 1
    total = 0
    for j in range(t):
        b = chain[j + 1] - chain[j]
        term = net.C(b, v)
        term = mul[term][net.W((chain[j + 1] + chain[j]) * v + 2)]
        for h in range(t + 1):
            if h != j and h != j + 1:
                wh = net.W(chain[h] * v + 1)
                term = mul[term][mul[wh][wh]]
        total = add[total][term]
    return total


def gf81_curve_add(fld, P, Q, A):
    if P is None:
        return Q
    if Q is None:
        return P
    add, mul, neg, inv = fld.add, fld.mul, fld.neg, fld.inv
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2 and add[y1][y2] == 0:
        return None
    if P == Q:
        num = A
        den = mul[fld.from_int(2)][y1]
    else:
        num = add[y2][neg[y1]]
        den = add[x2][neg[x1]]
    if den == 0:
        return None
    lam = mul[num][inv[den]]
    x3 = add[add[mul[lam][lam]][neg[x1]]][neg[x2]]
    y3 = add[mul[lam][add[x1][neg[x3]]]][neg[y1]]
    return (x3, y3)


# ---------------------------------------------------------------------------
# Digit balls: exact representations, enumeration, counts, interval bound
# ---------------------------------------------------------------------------

def val_digits(B, digits):
    s = 0
    pw = 1
    for x in digits:
        s += pw * x
        pw *= B
    return s


def max_abs_val(B, k, J):
    # Cauchy-Schwarz bound on |sum_{j<k} B^j x_j| for ||x||^2 <= J.
    return math.isqrt(J * sum(B ** (2 * j) for j in range(k)))


def reps_for_t(B, k, t, J, cap=None):
    out = []

    def rec(j, trem, Jrem, pref):
        if cap is not None and len(out) >= cap:
            return
        if j == k:
            if trem == 0:
                out.append((tuple(pref), J - Jrem))
            return
        R = math.isqrt(Jrem)
        start = -R + ((trem + R) % B)
        for x in range(start, R + 1, B):
            rec(j + 1, (trem - x) // B, Jrem - x * x, pref + [x])

    rec(0, t, J, [])
    out.sort(key=lambda z: (z[1], z[0]))
    return out


def has_rep(B, k, t, J):
    found = [False]

    def rec(j, trem, Jrem):
        if found[0]:
            return
        if j == k:
            if trem == 0:
                found[0] = True
            return
        R = math.isqrt(Jrem)
        start = -R + ((trem + R) % B)
        for x in range(start, R + 1, B):
            rec(j + 1, (trem - x) // B, Jrem - x * x)
            if found[0]:
                return

    rec(0, t, J)
    return found[0]


def enumerate_ball_digits(B, k, J):
    out = []

    def rec(j, Jrem, pref, part):
        if j == k:
            out.append((tuple(pref), part))
            return
        R = math.isqrt(Jrem)
        pw = B ** j
        for x in range(-R, R + 1):
            rec(j + 1, Jrem - x * x, pref + [x], part + pw * x)

    rec(0, J, [], 0)
    return out


def count_ball_vectors(B, k, J):
    # Independent count via DP over squared norms.
    dp = {0: 1}
    for _ in range(k):
        nd = {}
        for s, c in dp.items():
            R = math.isqrt(J - s)
            for x in range(-R, R + 1):
                ns = s + x * x
                nd[ns] = nd.get(ns, 0) + c
        dp = nd
    return sum(dp.values())


# ---------------------------------------------------------------------------
# Polynomial arithmetic mod p, linear algebra, Berlekamp-Massey
# ---------------------------------------------------------------------------

def poly_trim(a, p):
    a = [x % p for x in a]
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a if a else [0]


def poly_is_zero(a, p):
    a = poly_trim(a, p)
    return len(a) == 1 and a[0] == 0


def poly_deg(a, p):
    a = poly_trim(a, p)
    return -1 if (len(a) == 1 and a[0] == 0) else len(a) - 1


def poly_add(a, b, p):
    n = max(len(a), len(b))
    c = [((a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)) % p for i in range(n)]
    return poly_trim(c, p)


def poly_sub(a, b, p):
    n = max(len(a), len(b))
    c = [((a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0)) % p for i in range(n)]
    return poly_trim(c, p)


def poly_mul(a, b, p):
    if poly_is_zero(a, p) or poly_is_zero(b, p):
        return [0]
    c = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                if bj:
                    c[i + j] = (c[i + j] + ai * bj) % p
    return poly_trim(c, p)


def poly_divmod(a, b, p):
    a = poly_trim(a, p)
    b = poly_trim(b, p)
    if poly_is_zero(b, p):
        raise ZeroDivisionError("polynomial division by zero")
    if poly_deg(a, p) < poly_deg(b, p):
        return [0], a
    q = [0] * (poly_deg(a, p) - poly_deg(b, p) + 1)
    inv_lc = pow(b[-1], -1, p)
    while not poly_is_zero(a, p) and poly_deg(a, p) >= poly_deg(b, p):
        shift = poly_deg(a, p) - poly_deg(b, p)
        coef = a[-1] * inv_lc % p
        q[shift] = coef
        for i, bi in enumerate(b):
            a[i + shift] = (a[i + shift] - coef * bi) % p
        a = poly_trim(a, p)
    return poly_trim(q, p), a


def poly_mod(a, b, p):
    return poly_divmod(a, b, p)[1]


def poly_monic(a, p):
    a = poly_trim(a, p)
    if poly_is_zero(a, p):
        return [0]
    inv = pow(a[-1], -1, p)
    return [(c * inv) % p for c in a]


def poly_gcd(a, b, p):
    a = poly_trim(a, p)
    b = poly_trim(b, p)
    while not poly_is_zero(b, p):
        a, b = b, poly_mod(a, b, p)
    return poly_monic(a, p)


def poly_deriv(a, p):
    a = poly_trim(a, p)
    if len(a) <= 1:
        return [0]
    return poly_trim([(i * a[i]) % p for i in range(1, len(a))], p)


def poly_eval(a, x, p):
    res = 0
    for c in reversed(a):
        res = (res * x + c) % p
    return res


def poly_from_roots(roots, p):
    P = [1]
    for r in roots:
        P = poly_mul(P, [(-r) % p, 1], p)
    return P


def det_square(A, p):
    n = len(A)
    if n == 0:
        return 1
    M = [[x % p for x in row] for row in A]
    det = 1
    for col in range(n):
        piv = None
        for i in range(col, n):
            if M[i][col] % p:
                piv = i
                break
        if piv is None:
            return 0
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
            det = (-det) % p
        pv = M[col][col] % p
        det = det * pv % p
        invpv = pow(pv, -1, p)
        for i in range(col + 1, n):
            if M[i][col] % p:
                f = M[i][col] * invpv % p
                for j in range(col, n):
                    M[i][j] = (M[i][j] - f * M[col][j]) % p
    return det % p


def solve_linear(A, b, p):
    """Gauss-Jordan over F_p.  Returns status, solution, rank, augmented rank."""
    n = len(A)
    m = len(A[0]) if n else 0
    aug = [[A[i][j] % p for j in range(m)] + [b[i] % p] for i in range(n)]
    rank = 0
    pivcols = []
    for col in range(m):
        piv = None
        for i in range(rank, n):
            if aug[i][col] % p:
                piv = i
                break
        if piv is None:
            continue
        aug[rank], aug[piv] = aug[piv], aug[rank]
        invpv = pow(aug[rank][col], -1, p)
        for j in range(col, m + 1):
            aug[rank][j] = aug[rank][j] * invpv % p
        for i in range(n):
            if i != rank and aug[i][col] % p:
                f = aug[i][col] % p
                for j in range(col, m + 1):
                    aug[i][j] = (aug[i][j] - f * aug[rank][j]) % p
        pivcols.append(col)
        rank += 1
        if rank == n:
            break
    inconsistent = False
    for i in range(rank, n):
        if all(aug[i][j] % p == 0 for j in range(m)) and aug[i][m] % p != 0:
            inconsistent = True
            break
    rank_aug = rank + (1 if inconsistent else 0)
    if inconsistent:
        return {"status": "inconsistent", "sol": None, "rank": rank, "rank_aug": rank_aug}
    sol = [0] * m
    for r, col in enumerate(pivcols):
        sol[col] = aug[r][m] % p
    status = "unique" if rank == m else "underdetermined"
    return {"status": status, "sol": sol, "rank": rank, "rank_aug": rank_aug}


def berlekamp_massey(s, p):
    """Returns (L, C) with C=[1,c1,...,cL] padded to length L+1.
    Recurrence: s[n] + sum_{i=1}^L c_i s[n-i] = 0 for n >= L.
    C[L] may be 0 when the span L includes a zero-root transient."""
    C = [1]
    B = [1]
    L = 0
    m = 1
    b = 1
    for n in range(len(s)):
        d = s[n] % p
        for i in range(1, L + 1):
            if i < len(C):
                d = (d + C[i] * s[n - i]) % p
        if d == 0:
            m += 1
        else:
            T = C[:]
            coef = d * pow(b, -1, p) % p
            need = len(B) + m
            if len(C) < need:
                C += [0] * (need - len(C))
            for j in range(len(B)):
                C[j + m] = (C[j + m] - coef * B[j]) % p
            if 2 * L <= n:
                L = n + 1 - L
                B = T
                b = d
                m = 1
            else:
                m += 1
    if len(C) < L + 1:
        C += [0] * (L + 1 - len(C))
    return L, [c % p for c in C[:L + 1]]


def recurrence_residuals(s, C, p):
    L = len(C) - 1
    out = []
    for n in range(L, len(s)):
        val = s[n] % p
        for i in range(1, L + 1):
            val = (val + C[i] * s[n - i]) % p
        out.append(val)
    return out


def fixed_hankel_analysis(M, t, p):
    """Solve H_t c = -b using the first 2t moments; report residuals on all M."""
    out = {}
    if t <= 0:
        return {"t": t, "status": "t<=0", "det": None, "P_asc": None,
                "c": None, "residuals_extra": []}
    use = M[:2 * t]
    if len(use) < 2 * t:
        return {"t": t, "status": "insufficient_moments", "det": None,
                "P_asc": None, "c": None, "residuals_extra": []}
    H = [[M[i + j] % p for j in range(t)] for i in range(t)]
    b = [M[t + i] % p for i in range(t)]
    det = det_square(H, p)
    res = solve_linear(H, [(-x) % p for x in b], p)
    out.update({"t": t, "det": det, "H": H, "rhs_b": b, "solve": res})
    if det != 0 and res["status"] == "unique":
        c = res["sol"]
        P = poly_trim(c + [1], p)
        resid = []
        for j in range(0, len(M) - t):
            val = M[j + t] % p
            for k in range(t):
                val = (val + c[k] * M[j + k]) % p
            resid.append(val)
        out["status"] = "unique"
        out["c"] = c
        out["P_asc"] = P
        out["residuals_all"] = resid
        out["residuals_extra"] = resid[t:]
    else:
        out["status"] = "singular"
        out["c"] = None
        out["P_asc"] = None
        out["residuals_extra"] = []
    return out


def squarefree_analysis(P, p):
    P = poly_trim(P, p)
    d = poly_deg(P, p)
    if d <= 0:
        return {"degree": d, "derivative": [0], "gcd_degree": 0,
                "squarefree": True, "inseparable": False, "gcd": [1]}
    der = poly_deriv(P, p)
    inseparable = poly_is_zero(der, p)
    g = poly_gcd(P, der, p) if not inseparable else poly_monic(P, p)
    return {"degree": d, "derivative": der, "gcd_degree": poly_deg(g, p),
            "squarefree": poly_deg(g, p) == 0, "inseparable": inseparable, "gcd": g}


def roots_with_multiplicity(P, p):
    Q = poly_trim(P, p)
    roots = []
    if poly_deg(Q, p) <= 0:
        return roots, poly_deg(Q, p)
    for r in range(p):
        mult = 0
        while poly_deg(Q, p) >= 1 and poly_eval(Q, r, p) == 0:
            Q, rem = poly_divmod(Q, [(-r) % p, 1], p)
            assert poly_is_zero(rem, p)
            mult += 1
        if mult:
            roots.append((r, mult))
    return roots, poly_deg(Q, p)


def weights_from_roots(roots, M, p):
    L = len(roots)
    V = [[pow(r, j, p) for r in roots] for j in range(L)]
    res = solve_linear(V, [M[j] % p for j in range(L)], p)
    return {"V": V, "solve": res}


def bm_analysis(M, p):
    L, C = berlekamp_massey(M, p)
    resid = recurrence_residuals(M, C, p)
    P = [1] if L == 0 else poly_trim(list(reversed(C)), p)
    return {"M": M, "L": L, "C": C, "P_asc": P,
            "recurrence_ok": all(x == 0 for x in resid),
            "residuals": resid, "C_trailing": C[L] if L >= 0 else None}


def analyze_field_model(M, p, prefix_len=None):
    """Berlekamp-Massey + squarefree + roots in F_p + weights + fit check."""
    s = M[:prefix_len] if prefix_len is not None else M
    bm = bm_analysis(s, p)
    L = bm["L"]
    P = bm["P_asc"]
    sq = squarefree_analysis(P, p)
    roots_mult, remdeg = roots_with_multiplicity(P, p)
    roots = [r for r, mu in roots_mult]
    out = {"M": s, "bm": bm, "L": L, "P_asc": P, "squarefree": sq,
           "roots_mult": roots_mult, "roots": roots, "unsplit_degree": remdeg,
           "weights": None, "weight_solve": None, "model_ok": False,
           "zero_weight_roots": []}
    if L == 0:
        out["model_ok"] = all(x % p == 0 for x in s)
        out["weights"] = []
        return out
    if not sq["squarefree"] or remdeg != 0 or len(roots) != L:
        return out
    wr = weights_from_roots(roots, s, p)
    out["weight_solve"] = wr
    if wr["solve"]["status"] != "unique":
        return out
    weights = wr["solve"]["sol"]
    out["weights"] = weights
    out["zero_weight_roots"] = [roots[i] for i, w in enumerate(weights) if w % p == 0]
    # Fit all moments supplied in s.
    model_ok = True
    # (p must be a prime field modulus; no free prefix argument is inferred.)
    for j, Mj in enumerate(s):
        pred = 0
        for r, w in zip(roots, weights):
            pred = (pred + w * pow(r, j, p)) % p
        if pred != Mj % p:
            model_ok = False
            break
    out["model_ok"] = model_ok
    return out


def predicted_moment(roots, weights, j, p):
    val = 0
    for r, w in zip(roots, weights):
        val = (val + w * pow(r, j, p)) % p
    return val


# ---------------------------------------------------------------------------
# Lifting residues to bounded integers and final point / ball verification
# ---------------------------------------------------------------------------

def verify_candidate(n, C, B, k, J, r, P0, A, prime):
    rep = has_rep(B, k, n - C, J)
    point_ok = (ec_mul(n, P0, A, prime) is None)
    # Keep an explicit consistency check that the order is r (prime-to-p toy).
    order_multiple = (n % r == 0)
    return {"n": n, "represented": rep, "point_ok": point_ok,
            "order_multiple": order_multiple,
            "verified": bool(rep and point_ok and order_multiple and n > 0)}


def lift_and_verify(roots, lo, hi, p, C, B, k, J, r, P0, A, prime):
    candidates = []
    verified = []
    for r0 in roots:
        n = lo + ((r0 - lo) % p)
        while n <= hi:
            rec = verify_candidate(n, C, B, k, J, r, P0, A, prime)
            rec["root"] = r0
            candidates.append(rec)
            if rec["verified"]:
                verified.append(n)
            n += p
    return {"candidates": candidates, "verified": verified,
            "n_candidates": len(candidates),
            "n_verified": len(verified),
            "n_rejected": len(candidates) - len(verified)}


def ballot_atoms(B, k, J, C, r, omega_fn, p, m_for_field=None):
    """Explicit solution integers in one digit ball with aggregate weights."""
    maxv = max_abs_val(B, k, J)
    att = []
    for i in range(max(0, (C - maxv) // r - 1), (C + maxv) // r + 2):
        u = i * r
        t = u - C
        reps = reps_for_t(B, k, t, J)
        if reps:
            m = len(reps)
            w = omega_fn(u)
            a = (m * w) % p
            att.append({"u": u, "i": i, "t": t, "m": m, "reps": reps,
                        "omega": w, "a": a, "weights_for_field": a})
    return att, maxv


def direct_ball_moments(B, k, J, C, omega_fn, p, nmom):
    """Direct sum over all digit vectors in the ball (no atom grouping)."""
    vecs = enumerate_ball_digits(B, k, J)
    cache = {}
    M = [0] * nmom
    nonzero_vectors = 0
    for digits, v in vecs:
        u = C + v
        if u not in cache:
            cache[u] = omega_fn(u)
        w = cache[u]
        if w:
            nonzero_vectors += 1
            um = u % p
            pw = 1
            for j in range(nmom):
                M[j] = (M[j] + w * pw) % p
                pw = pw * um % p
    return M, len(vecs), nonzero_vectors, len(cache)


def atoms_expected_moments(atoms, p, nmom, field_mul=None):
    M = [0] * nmom
    if field_mul is None:
        for j in range(nmom):
            val = 0
            for at in atoms:
                val = (val + at["a"] * pow(at["u"] % p, j, p)) % p
            M[j] = val
    return M


# ---------------------------------------------------------------------------
# Discovery protocol and call ledger (toy evaluator-call count only)
# ---------------------------------------------------------------------------

class MomentOracle:
    """Caches exact moments from the explicit atom list; counts evaluator calls.
    M_0 is an unweighted ball sum; M_j (j>=1) is a weighted moment call."""

    def __init__(self, atoms, p):
        self.atoms = atoms
        self.p = p
        self.cache = {}
        self.unweighted_calls = 0
        self.weighted_calls = 0

    def get(self, j):
        if j in self.cache:
            return self.cache[j]
        val = 0
        for at in self.atoms:
            val = (val + at["a"] * pow(at["u"] % self.p, j, self.p)) % self.p
        self.cache[j] = val
        if j == 0:
            self.unweighted_calls += 1
        else:
            self.weighted_calls += 1
        return val

    @property
    def total_calls(self):
        return self.unweighted_calls + self.weighted_calls


def try_guess(oracle, guess, ctx, confirmation=True):
    """Attempt reconstruction with assumed support guess.
    Returns dict with success flag and diagnostic counts."""
    p = ctx["p"]
    M = [oracle.get(j) for j in range(2 * guess)]
    fixed = fixed_hankel_analysis(M, guess, p)
    model = analyze_field_model(M, p)
    res = {"guess": guess, "M": M, "fixed": fixed, "model": model,
           "roots": model["roots"], "weights": model["weights"],
           "L": model["L"], "verified": [], "accepted": False,
           "reason": ""}
    if model["L"] == 0:
        res["reason"] = "zero_sequence_no_visible_atoms"
        return res
    if model["L"] > guess:
        res["reason"] = "bm_span_exceeds_guess"
        return res
    if not model["squarefree"]["squarefree"]:
        res["reason"] = "non_squarefree_repeated_root"
        return res
    if model["unsplit_degree"] != 0 or len(model["roots"]) != model["L"]:
        res["reason"] = "non_split_or_wrong_root_count"
        return res
    if model["weights"] is None or model["zero_weight_roots"]:
        res["reason"] = "zero_weight_or_singular_vandermonde"
        return res
    if not model["model_ok"]:
        res["reason"] = "model_fit_failed_on_2t_moments"
        return res
    lo = ctx["C"] - ctx["maxv"]
    hi = ctx["C"] + ctx["maxv"]
    lv = lift_and_verify(model["roots"], lo, hi, p, ctx["C"], ctx["B"],
                         ctx["k"], ctx["J"], ctx["r"], ctx["P0"],
                         ctx["A"], ctx["Bcurve"])
    res["lift"] = lv
    res["verified"] = lv["verified"]
    if not lv["verified"]:
        res["reason"] = "lifted_candidates_failed_point_or_membership"
        return res
    if confirmation:
        jconf = 2 * guess
        actual = oracle.get(jconf)
        pred = predicted_moment(model["roots"], model["weights"], jconf, p)
        res["confirm_j"] = jconf
        res["confirm_actual"] = actual
        res["confirm_pred"] = pred
        res["confirmation_ok"] = (actual == pred)
        if actual != pred:
            res["reason"] = "confirmation_moment_mismatch"
            return res
    res["accepted"] = True
    res["reason"] = "accepted"
    return res


def discovery_ledger(name, atoms, p, ctx, true_t):
    out = {}
    # Oracle t: certified upper bound t >= T, no confirmation needed.
    o1 = MomentOracle(atoms, p)
    Ms = [o1.get(j) for j in range(2 * true_t)]
    model = analyze_field_model(Ms, p)
    lo = ctx["C"] - ctx["maxv"]
    hi = ctx["C"] + ctx["maxv"]
    lv = lift_and_verify(model["roots"], lo, hi, p, ctx["C"], ctx["B"],
                         ctx["k"], ctx["J"], ctx["r"], ctx["P0"],
                         ctx["A"], ctx["Bcurve"])
    out["oracle_t"] = {"calls": o1.total_calls,
                       "unweighted": o1.unweighted_calls,
                       "weighted": o1.weighted_calls,
                       "L": model["L"], "verified": sorted(lv["verified"]),
                       "n_candidates": lv["n_candidates"]}
    # Linear guesses 1,2,3,... up to true_t.
    o2 = MomentOracle(atoms, p)
    attempts = []
    chosen = None
    for guess in range(1, true_t + 1):
        r = try_guess(o2, guess, ctx, confirmation=True)
        attempts.append(r)
        if r["accepted"]:
            chosen = r
            break
    out["linear"] = {"calls": o2.total_calls, "unweighted": o2.unweighted_calls,
                     "weighted": o2.weighted_calls,
                     "attempts": [(a["guess"], a["L"], a["reason"],
                                   len(a["verified"])) for a in attempts],
                     "chosen_guess": chosen["guess"] if chosen else None,
                     "chosen_L": chosen["L"] if chosen else None,
                     "verified": sorted(chosen["verified"]) if chosen else []}
    # Doubling guesses 1,2,4,8,... up to >= true_t.
    o3 = MomentOracle(atoms, p)
    guesses = []
    g = 1
    while g < true_t:
        guesses.append(g)
        g *= 2
    guesses.append(g)
    attempts3 = []
    chosen3 = None
    for guess in guesses:
        r = try_guess(o3, guess, ctx, confirmation=True)
        attempts3.append(r)
        if r["accepted"]:
            chosen3 = r
            break
    out["doubling"] = {"guesses": guesses, "calls": o3.total_calls,
                       "unweighted": o3.unweighted_calls,
                       "weighted": o3.weighted_calls,
                       "attempts": [(a["guess"], a["L"], a["reason"],
                                     len(a["verified"])) for a in attempts3],
                       "chosen_guess": chosen3["guess"] if chosen3 else None,
                       "chosen_L": chosen3["L"] if chosen3 else None,
                       "verified": sorted(chosen3["verified"]) if chosen3 else []}
    return out


# ===========================================================================
# MAIN
# ===========================================================================

print("C11-11 bounded multi-atom moment reconstruction: finite exact toy diagnostics")
print("Deterministic stdlib-only script. No theta/Gaussian evaluator, no ECDLP or")
print("O(n^(1/3)) claim. Finite algebra/finite-net checks only.")

# ---------------------------------------------------------------------------
section("1. EXACT FIELD ALGEBRA: HANKEL / BERLEKAMP-MASSEY DEGENERACY CONTROLS")
# ---------------------------------------------------------------------------

p = 101

sub("1.1 Generic distinct nonzero weights, t=1..5 (synthetic algebra)")
# Deterministic test data mod 101.
cases = [
    ([7], [13]),
    ([4, 25], [5, 8]),
    ([4, 25, 46], [5, 8, 56]),
    ([3, 17, 44, 80], [11, 19, 23, 29]),
    ([2, 9, 21, 55, 97], [3, 5, 7, 13, 31]),
]
for T, (roots, weights) in zip(range(1, 6), cases):
    roots = [r % p for r in roots]
    weights = [a % p for a in weights]
    check(len(set(roots)) == T and all(a != 0 for a in weights))
    M = [sum(a * pow(r, j, p) for r, a in zip(roots, weights)) % p
         for j in range(2 * T)]
    fx = fixed_hankel_analysis(M, T, p)
    bm = bm_analysis(M, p)
    Pexp = poly_from_roots(roots, p)
    # determinant formula det H_T = prod(a_i) * prod_{i<l}(u_l-u_i)^2
    vand = 1
    for i in range(T):
        for l in range(i + 1, T):
            vand = vand * (roots[l] - roots[i]) ** 2 % p
    det_formula = vand
    for a in weights:
        det_formula = det_formula * a % p
    check(fx["det"] == det_formula, f"det formula T={T}")
    check(fx["status"] == "unique" and fx["P_asc"] == Pexp, f"Hankel P T={T}")
    check(bm["L"] == T and bm["P_asc"] == Pexp, f"BM P T={T}")
    check(bm["recurrence_ok"], f"BM recurrence T={T}")
    model = analyze_field_model(M, p)
    check(model["model_ok"] and model["squarefree"]["squarefree"])
    check(model["roots"] == sorted(roots) and
          [model["weights"][model["roots"].index(r)] for r in roots] == weights)
print(f"  t=1..5: det H_t formula and Hankel/BM reconstruction exact on {len(cases)} cases.")

sub("1.2 Cancelling zeroth moment M0=0 (t=2 synthetic)")
# roots +1,-1 weights 1,-1 -> M0=0
roots_c = [1, p - 1]
weights_c = [1, p - 1]
M_c = [sum(a * pow(r, j, p) for r, a in zip(roots_c, weights_c)) % p for j in range(4)]
check(M_c[0] == 0 and M_c == [0, 2, 0, 2])
fx_c = fixed_hankel_analysis(M_c, 2, p)
bm_c = analyze_field_model(M_c, p)
check(fx_c["det"] == (-4) % p and fx_c["det"] != 0)
check(fx_c["P_asc"] == poly_from_roots(roots_c, p))
check(bm_c["L"] == 2 and bm_c["P_asc"] == poly_from_roots(roots_c, p))
check(sorted(bm_c["roots"]) == [1, p - 1])
print(f"  M=[0,2,0,2]: M0=0, H2 det={fx_c['det']} (=-4 mod {p}), P={fx_c['P_asc']} recovered.")
print("  A naive formula dividing by M0 fails; Hankel/BM do not divide by M0.")

sub("1.3 Zero-root atom: c0=0, BM trailing coefficient C_L=0")
# roots 0 and 2, weights 1,1 -> P=X(X-2)=X^2-2X, c0=0
roots_z = [0, 2]
weights_z = [1, 1]
M_z = [sum(a * pow(r, j, p) for r, a in zip(roots_z, weights_z)) % p for j in range(6)]
fx_z = fixed_hankel_analysis(M_z, 2, p)
bm_z = analyze_field_model(M_z, p)
Pz = poly_from_roots(roots_z, p)
check(Pz == [0, p - 2, 1])
check(fx_z["det"] == 4 and fx_z["P_asc"] == Pz)
check(bm_z["L"] == 2 and bm_z["bm"]["C"][2] == 0 and bm_z["P_asc"] == Pz)
check(sorted(bm_z["roots"]) == [0, 2] and bm_z["model_ok"])
wr_z = weights_from_roots([0, 2], M_z[:2], p)
check(wr_z["solve"]["sol"] == [1, 1])  # 0^0=1 handled
print(f"  M={M_z[:4]}: H2 det=4, P={fx_z['P_asc']} (constant term 0),")
print(f"  BM L={bm_z['L']} C={bm_z['bm']['C']} (C_L=0 retained), weights={wr_z['solve']['sol']}.")

sub("1.4 Zero weights and extraneous roots")
# True atoms: only (root 2, weight 3); artificial root 5 has zero weight.
M_zw = [3 * pow(2, j, p) % p for j in range(4)]
fx_zw = fixed_hankel_analysis(M_zw, 2, p)
bm_zw = analyze_field_model(M_zw, p)
check(fx_zw["status"] == "singular" and fx_zw["det"] == 0)
check(bm_zw["L"] == 1 and bm_zw["roots"] == [2] and bm_zw["weights"] == [3])
# Nonminimal annihilator (X-2)(X-5); V solve gives weight 0 at root 5.
wr_ext = weights_from_roots([2, 5], [M_zw[0], M_zw[1]], p)
check(wr_ext["solve"]["sol"] == [3, 0])
print(f"  True support 1 (root 2, weight 3), assumed t=2: H2 det=0; BM L=1 root=2 weight=3.")
print(f"  Nonminimal P=(X-2)(X-5) gives Vandermonde weights {wr_ext['solve']['sol']} -> zero weight detected.")

sub("1.5 Repeated roots: confluent moments and p-th-power inseparable factor")
# Confluent sequence M_j=(1+2j) 3^j mod 101 -> characteristic P=(X-3)^2
sc = [((1 + 2 * j) * pow(3, j, p)) % p for j in range(8)]
bm_con = bm_analysis(sc, p)
sq_con = squarefree_analysis(bm_con["P_asc"], p)
exp_con = poly_from_roots([3, 3], p)
check(bm_con["L"] == 2 and bm_con["P_asc"] == exp_con)
check(not sq_con["squarefree"] and sq_con["gcd_degree"] == 1)
# Cannot represent (X-3)^2 as pure distinct-root atoms:
check(not analyze_field_model(sc, p)["squarefree"]["squarefree"])
# p-th power over F_3: (X-1)^3 = X^3-1 has derivative 0 and root multiplicity 3.
p3 = 3
Pp = poly_from_roots([1, 1, 1], p3)
sq_p = squarefree_analysis(Pp, p3)
rm_p, rem_p = roots_with_multiplicity(Pp, p3)
check(Pp == [2, 0, 0, 1] and poly_is_zero(poly_deriv(Pp, p3), p3))
check(sq_p["inseparable"] and sq_p["gcd_degree"] == 3 and not sq_p["squarefree"])
check(rm_p == [(1, 3)] and rem_p == 0)
print(f"  Confluent M={sc[:4]}: BM L=2 P={bm_con['P_asc']}=(X-3)^2; gcd(P,P') degree 1 -> reject.")
print(f"  F_3: P=X^3-1=(X-1)^3, derivative 0, gcd degree 3, root multiplicity 3 (p | mult) -> reject.")

sub("1.6 False assumed support size (synthetic and exact controls)")
# True T=2 roots 4,25 weights 5,8 mod 101.
roots_f = [4, 25]
weights_f = [5, 8]
M_f = [sum(a * pow(r, j, p) for r, a in zip(roots_f, weights_f)) % p for j in range(8)]
# Assumed t=1 on first 2 moments: invertible H1 yields a spurious root.
fx_small = fixed_hankel_analysis(M_f[:2], 1, p)
bm_small = bm_analysis(M_f[:2], p)
check(fx_small["det"] != 0 and bm_small["L"] == 1)
# Confirmation M2 mismatch:
spur_root = (-fx_small["c"][0]) % p
check(spur_root not in roots_f)
check((M_f[2] - spur_root * M_f[1]) % p != 0)
# A degree-1 model fitted to only M0,M1 necessarily matches those 2 moments;
# the extra confirmation moment M2 rejects it:
check(analyze_field_model(M_f[:2], p)["model_ok"])
check((spur_root * M_f[1]) % p != M_f[2])
# Assumed t=2,3 too large: H_t singular; BM recovers L=2.
for tg in (3, 4):
    fx_big = fixed_hankel_analysis(M_f[:2 * tg], tg, p)
    bm_big = analyze_field_model(M_f[:2 * tg], p)
    check(fx_big["status"] == "singular" and fx_big["det"] == 0)
    check(bm_big["L"] == 2 and bm_big["P_asc"] == poly_from_roots(roots_f, p))
    check(sorted(bm_big["roots"]) == [4, 25] and bm_big["weights"] == [5, 8])
# False small with M0=0: T=2 roots +-1 weights 1,-1, assume t=1 on [0,-2].
fx_m0small = fixed_hankel_analysis(M_c[:2], 1, p)
bm_m0small = bm_analysis(M_c[:2], p)
check(fx_m0small["status"] == "singular")
check(bm_m0small["L"] > 1)  # BM span exceeds assumed t=1
# Corrupted finite prefix [0,0,0,1], assumed t=2: BM span L=4 > t.
M_corr = [0, 0, 0, 1]
fx_corr = fixed_hankel_analysis(M_corr, 2, p)
bm_corr_alg = analyze_field_model(M_corr, p)
check(fx_corr["status"] == "singular" and bm_corr_alg["L"] == 4 and bm_corr_alg["L"] > 2)
print(f"  True t=2, assumed 1: H1=[13] nonzero, spurious root {spur_root}; M2 residual nonzero.")
print(f"  True t=2, assumed 3/4: H_t det=0; BM returns L=2, P={poly_from_roots(roots_f, p)}.")
print(f"  M0=0 t=1 on 2 moments: H1=0 singular; BM L=2 > 1 -> reject.")
print(f"  Corrupt [0,0,0,1] t=2: H2 singular; BM L=4 > 2 -> reject/fallback.")

# ---------------------------------------------------------------------------
section("2. GENUINE OMEGA WEIGHTS AND ACTUAL ORDER-SEARCH BALL FIXTURES")
# ---------------------------------------------------------------------------

sub("2.1 Example 3.3 net validation (p=13, order 9)")
net13 = PrimeNet(13, 1, 1, 4, 2)
chain13 = [0, 1, 4, 9]
om13 = [omega_prime(net13, chain13, i) for i in range(19)]
check(om13[0] == 10 and om13[9] == 4 and om13[18] == 12)
check(all(om13[i] == 0 for i in range(1, 9)))
# term values at i=1: (12,9,5) sum 0
terms_i1 = []
for j in range(3):
    b = chain13[j + 1] - chain13[j]
    term = net13.C(b, 1) * net13.W((chain13[j + 1] + chain13[j]) * 1 + 2) % 13
    for h in range(4):
        if h != j and h != j + 1:
            wh = net13.W(chain13[h] * 1 + 1)
            term = term * wh * wh % 13
    terms_i1.append(term)
check(terms_i1 == [12, 9, 5] and sum(terms_i1) % 13 == 0)
print(f"  Omega(0)={om13[0]}, Omega(9)={om13[9]}, Omega(18)={om13[18]};")
print(f"  Omega(1..8)=0; terms at i=1 are {terms_i1}, sum 0 mod 13.")

sub("2.2 Main curve p=101, E: y^2=x^3+x+1, P=(0,1), order r=21")
p_main = 101
A_main = 1
B_main = 1
P_main = (0, 1)
r_main = 21
check(ec_mul(r_main, P_main, A_main, p_main) is None)
check(ec_mul(7, P_main, A_main, p_main) is not None)
check(ec_mul(3, P_main, A_main, p_main) is not None)
net101 = PrimeNet(p_main, A_main, B_main, P_main[0], P_main[1])
chain101 = [0, 1, 4, r_main]
check(all((chain101[i + 1] - chain101[i]) % 2 == 1 for i in range(3)))
check(r_main % p_main != 0)
_om101_cache = {}


def omega101(u):
    if u not in _om101_cache:
        _om101_cache[u] = omega_prime(net101, chain101, u)
    return _om101_cache[u]


# Verify support criterion on sample non-solutions and solution multiples.
sample_nonsol = [1, 2, 20, 22, 100, 4199, 4220]
check(all(omega101(v) == 0 for v in sample_nonsol))
sample_sol = [21 * i for i in (1, 2, 6, 11, 200, 205)]
check(all(omega101(v) != 0 for v in sample_sol))
print(f"  Verified order r=21, chain [0,1,4,21] (odd differences [1,3,17]).")
print(f"  Sample Omega(non-solutions)={[omega101(v) for v in sample_nonsol]};")
print(f"  Sample Omega(i*21, i=1,2,6,11,200,205)={[omega101(v) for v in sample_sol]}.")

# Fixture specs on p=101 curve; F1009 separately.
specs101 = [
    ("F1_singleton", 125, 3, 1, [126]),
    ("F2_t2", 125, 3, 2, [105, 126]),
    ("F3_t3", 125, 3, 6, [105, 126, 147]),
    ("F4_t4", 250, 3, 6, [231, 252, 273, 294]),
    ("F_M0_t3", 4250, 3, 5, [4200, 4221, 4305]),
]

fixtures = {}
print("\n  Genuine p=101 ball fixtures (all multiplicities m_i=1, weights pairwise distinct):")
for name, C, k, J, expected_u in specs101:
    atoms, maxv = ballot_atoms(5, k, J, C, r_main, omega101, p_main)
    us = [a["u"] for a in atoms]
    check(us == expected_u, f"{name} solution integers {us}")
    check(all(a["m"] == 1 for a in atoms))
    check(all(a["a"] != 0 and a["a"] == a["omega"] for a in atoms))
    check(len(set(a["a"] for a in atoms)) == len(atoms))
    check(all(a["u"] % r_main == 0 for a in atoms))
    # Direct enumeration of the ball and direct moments.
    nmom = 2 * len(atoms)
    Md, nvec, nzvec, ndistinct = direct_ball_moments(5, k, J, C, omega101, p_main, nmom)
    Ma = atoms_expected_moments(atoms, p_main, nmom)
    check(Md == Ma, f"{name} direct moments match atom moments")
    check(nvec == count_ball_vectors(5, k, J))
    check(nzvec == sum(a["m"] for a in atoms))
    rec = {"name": name, "p": p_main, "C": C, "B": 5, "k": k, "J": J,
           "maxv": maxv, "atoms": atoms, "nmom": nmom, "M": Ma,
           "nvec": nvec, "nzvec": nzvec, "r": r_main, "T": len(atoms),
           "curve": (p_main, A_main, B_main, P_main)}
    fixtures[name] = rec
    desc = ", ".join(f"u={a['u']}(i={a['i']},m={a['m']},Omega={a['omega']},a={a['a']})"
                     for a in atoms)
    print(f"  {name}: C={C}, k={k}, J={J}, |ball|={nvec}, max|val|={maxv}")
    print(f"    {desc}; M[0..{nmom-1}]={Ma}")
    if name == "F_M0_t3":
        check(sum(a["a"] for a in atoms) % p_main == 0)
        print("    M0 = sum a_i = 0 mod 101 (genuine-ball cancelling zeroth moment).")

# C10-1 extended fixture p=1009, r=517, C=625,k=4,J=16 (two solutions, m=(3,1)).
sub("2.3 C10-1 extended fixture p=1009, r=517, C=625, k=4, J=16")
p_1009 = 1009
net1009 = PrimeNet(p_1009, 1, 1, 0, 1)
chain1009 = [0, 1, 4, 517]
check(ec_mul(517, (0, 1), 1, p_1009) is None)
_om1009_cache = {}


def omega1009(u):
    if u not in _om1009_cache:
        _om1009_cache[u] = omega_prime(net1009, chain1009, u)
    return _om1009_cache[u]


atoms1009, maxv1009 = ballot_atoms(5, 4, 16, 625, 517, omega1009, p_1009)
check([a["u"] for a in atoms1009] == [517, 1034])
check([a["m"] for a in atoms1009] == [3, 1])
check([a["omega"] for a in atoms1009] == [396, 935])
check([a["a"] for a in atoms1009] == [(3 * 396) % 1009, 935])
check(len(set(a["a"] for a in atoms1009)) == 2)
check(omega1009(1) == 0 and omega1009(17) == 0 and omega1009(516) == 0)
nmom1009 = 4
Md1009, nvec1009, nzvec1009, ndist1009 = direct_ball_moments(
    5, 4, 16, 625, omega1009, p_1009, nmom1009)
Ma1009 = atoms_expected_moments(atoms1009, p_1009, nmom1009)
check(Md1009 == Ma1009)
check(nvec1009 == 1281 and nzvec1009 == 4)
fixtures["F1009_C10_1_t2"] = {
    "name": "F1009_C10_1_t2", "p": p_1009, "C": 625, "B": 5, "k": 4,
    "J": 16, "maxv": maxv1009, "atoms": atoms1009, "nmom": nmom1009,
    "M": Ma1009, "nvec": nvec1009, "nzvec": nzvec1009, "r": 517, "T": 2,
    "curve": (p_1009, 1, 1, (0, 1)),
}
print(f"  C=625,k=4,J=16: |ball|={nvec1009}, solutions u=517 (m=3,Omega=396,a=179),")
print(f"    u=1034 (m=1,Omega=935,a=935); nonzero vectors={nzvec1009}; M={Ma1009}.")

# Coincident-residue ball on Example 3.3 net p=13, r=9, B=5, k=4, J=3, C=375.
sub("2.4 Coincident residues mod p: genuine ball on Example 3.3 (p=13, r=9)")
atoms13, maxv13 = ballot_atoms(5, 4, 3, 375, 9, lambda u: omega_prime(net13, chain13, u), 13)
# ballot_atoms multiplies m*omega mod p; here all m=1.
us13 = [a["u"] for a in atoms13]
check(len(atoms13) == 8)
check(us13 == [225, 270, 351, 369, 396, 405, 495, 504])
check(all(a["m"] == 1 for a in atoms13))
# Coincident pair: indices 30 and 56 (u=270 and 504), both 10 mod 13.
check(270 % 13 == 504 % 13 == 10)
check(omega_prime(net13, chain13, 270) == 10 and
      omega_prime(net13, chain13, 504) == 12)
# Check direct moments for up to field support 7 (14 moments) by enumeration.
Md13, nvec13, nzvec13, _ = direct_ball_moments(
    5, 4, 3, 375, lambda u: omega_prime(net13, chain13, u), 13, 16)
Ma13 = atoms_expected_moments(atoms13, 13, 16)
check(Md13 == Ma13 and nvec13 == count_ball_vectors(5, 4, 3) and nzvec13 == 8)
fixtures["F13_coincident"] = {
    "name": "F13_coincident", "p": 13, "C": 375, "B": 5, "k": 4, "J": 3,
    "maxv": maxv13, "atoms": atoms13, "nmom": 16, "M": Ma13,
    "nvec": nvec13, "nzvec": nzvec13, "r": 9, "T": 8, "T_field": 7,
    "curve": (13, 1, 1, (4, 2)),
}
print(f"  C=375,k=4,J=3: |ball|={nvec13}; 8 solution integers:")
print("   ", [(a["u"], a["omega"]) for a in atoms13])
print(f"  Coincident mod 13: u=270 and u=504 both ==10 mod 13 (weights 10+12=22==9 mod 13).")
print(f"  Field residues of all 8 integers: {sorted(set(a['u']%13 for a in atoms13))} (7 distinct).")

# F_81 p=3 multiplicity-divisible control ball.
sub("2.5 Multiplicity divisible by characteristic p: F_81 ball (p=3, r=91)")
fld = GF81()
A81 = 1
B81 = 9  # alpha^2 label
# In GF81 encoding, trit tuple (c0,c1,c2,c3) -> int c0+3c1+9c2+27c3.
# alpha = (0,1,0,0) -> 3; alpha^2 = (0,0,1,0) -> 9.
P81 = (0, 3)
# Verify order 91 by repeated addition with GF81 curve group law.
R = None
ord_found = None
for i in range(1, 120):
    R = gf81_curve_add(fld, R, P81, A81)
    if R is None:
        ord_found = i
        break
check(ord_found == 91)
fnet = GF81Net(fld, A81, B81, P81[0], P81[1])
fchain = [0, 91]
om_f = omega_gf81(fnet, fchain, ord_found)
check(om_f == 46)
# Non-solutions zero:
check(all(omega_gf81(fnet, fchain, v) == 0 for v in (1, 2, 5, 7, 90, 92)))
# Ball B=5,k=2,J=29,C=86: t=5 -> 3 representations of u=91.
reps_f = reps_for_t(5, 2, 5, 29)
check([(r[0], r[1]) for r in reps_f] ==
      [((0, 1), 1), ((5, 0), 25), ((-5, 2), 29)])
check(len(reps_f) == 3)
# Direct F_81 ball sum: count vectors, sum Omega(C+val) in F_81.
addf, mulf = fld.add, fld.mul
ball_sum_f = 0
nvec_f = 0
for digits, v in enumerate_ball_digits(5, 2, 29):
    nvec_f += 1
    w = omega_gf81(fnet, fchain, 86 + v)
    ball_sum_f = addf[ball_sum_f][w]
check(nvec_f == count_ball_vectors(5, 2, 29))
check(ball_sum_f == 0)
check(fld.mul[fld.from_int(3)][om_f] == 0)
sphere_sum_f = omega_gf81(fnet, fchain, 91)
check(sphere_sum_f == 46)
print(f"  F_81: E: y^2=x^3+x+alpha^2, P=(0,alpha) order 91, chain [0,91].")
print(f"  Omega(91)={om_f} != 0 in F_81; B=5,k=2,J=29,C=86 has m=3 reps of t=5.")
print(f"  |ball|={nvec_f}, ball sum = 3*{om_f} = 0 in F_81; sphere J=1 sum = {sphere_sum_f} != 0.")
print("  All moments M_j = u^j * 3*Omega(91) vanish in F_81; visible support is empty.")

# ---------------------------------------------------------------------------
section("3. MULTI-ATOM RECONSTRUCTION ON GENUINE BALL MOMENTS")
# ---------------------------------------------------------------------------

sub("3.1 Exact reconstruction, lifting and point verification per fixture")
recon_results = {}
for name in ["F2_t2", "F3_t3", "F4_t4", "F_M0_t3", "F1009_C10_1_t2", "F13_coincident"]:
    fx = fixtures[name]
    p = fx["p"]
    Tint = fx["T"]
    Tfield = fx.get("T_field", Tint)
    M = fx["M"]
    # Fixed Hankel at integer support Tint and field support Tfield.
    fx_int = fixed_hankel_analysis(M, Tint, p)
    fx_field = fixed_hankel_analysis(M, Tfield, p)
    bm = analyze_field_model(M[:2 * Tfield] if Tfield < Tint else M, p)
    # If Tfield<Tint, M has 16 terms; BM on first 2*Tfield=14 should recover 7;
    # analyze on all 16 also fine.  Use first 2*Tfield for the claimed-cost run.
    if Tfield < Tint:
        bm = analyze_field_model(M[:2 * Tfield], p)
    # Model exactness and root/weight identity.
    roots_exp = sorted(set(a["u"] % p for a in fx["atoms"]))
    check(bm["L"] == Tfield and bm["roots"] == roots_exp, f"{name} BM roots")
    check(bm["model_ok"] and bm["squarefree"]["squarefree"], f"{name} BM model")
    check(fx_int["status"] == ("unique" if Tfield == Tint else "singular"),
          f"{name} fixed H_Tint status")
    if Tfield == Tint:
        check(fx_int["det"] != 0 and fx_int["P_asc"] == poly_from_roots(roots_exp, p))
    else:
        check(fx_int["det"] == 0)
        check(fx_field["status"] == "unique" and fx_field["det"] != 0)
        check(fx_field["P_asc"] == poly_from_roots(roots_exp, p))
    # Check weights equal the aggregate weights (merged for coincident residue).
    agg = {}
    for a in fx["atoms"]:
        r = a["u"] % p
        agg[r] = (agg.get(r, 0) + a["a"]) % p
    check(all(w != 0 for w in bm["weights"]))
    got = {r: w for r, w in zip(bm["roots"], bm["weights"])}
    check(got == agg, f"{name} aggregate weights {got} vs {agg}")
    # Lift and verify.
    lo = fx["C"] - fx["maxv"]
    hi = fx["C"] + fx["maxv"]
    lv = lift_and_verify(roots_exp, lo, hi, p, fx["C"], fx["B"], fx["k"],
                         fx["J"], fx["r"], fx["curve"][3], fx["curve"][1],
                         fx["curve"][0])
    check(sorted(lv["verified"]) == sorted(a["u"] for a in fx["atoms"]),
          f"{name} lifted verified")
    check(lv["n_verified"] == Tint)
    recon_results[name] = {"fixed_int": fx_int, "fixed_field": fx_field,
                           "bm": bm, "lift": lv, "agg": agg, "roots": roots_exp,
                           "interval": (lo, hi)}
    print(f"  {name} (p={p}, T_int={Tint}, T_field={Tfield}):")
    print(f"    H_t at t={Tint}: det={fx_int['det']}, status={fx_int['status']};"
          f" at t={Tfield}: det={fx_field['det']}")
    print(f"    BM L={bm['L']}, P_asc={bm['P_asc']}, roots={bm['roots']}")
    print(f"    weights={bm['weights']} (aggregate)")
    print(f"    lift interval=[{lo},{hi}]: candidates={lv['n_candidates']},"
          f" verified={lv['n_verified']} -> {sorted(lv['verified'])}")

# Explicit M0=0 check on genuine F_M0 fixture.
fxm = fixtures["F_M0_t3"]
rm = recon_results["F_M0_t3"]
check(fxm["M"][0] == 0 and rm["fixed_int"]["det"] != 0)
check(rm["bm"]["L"] == 3 and rm["lift"]["n_verified"] == 3)
print("  M0-cancelling genuine ball F_M0_t3: M0=0 yet H3 det="
      f"{rm['fixed_int']['det']} != 0; all 3 atoms reconstructed and verified.")

# Coincident-residue lift detail.
lc = recon_results["F13_coincident"]["lift"]
cand10 = [c for c in lc["candidates"] if c["root"] == 10]
ver10 = sorted(c["n"] for c in cand10 if c["verified"])
check(ver10 == [270, 504])
check(len([c for c in lc["candidates"] if c["verified"]]) == 8)
print(f"  F13 coincident root 10: {len(cand10)} lifted candidates in interval,"
      f" verified {ver10}; total verified 8.")
# All candidate counts summary.
for name, rr in recon_results.items():
    pass

sub("3.2 Relative to C10-1 weighted-average extraction")
for name in ["F2_t2", "F3_t3", "F4_t4", "F_M0_t3", "F1009_C10_1_t2", "F13_coincident"]:
    fx = fixtures[name]
    p = fx["p"]
    M0, M1 = fx["M"][0], fx["M"][1]
    solres = set(a["u"] % p for a in fx["atoms"])
    if M0 != 0:
        ratio = M1 * pow(M0, -1, p) % p
        equals_sol = ratio in solres
        if name in ("F2_t2", "F3_t3", "F4_t4", "F1009_C10_1_t2"):
            check(not equals_sol, f"{name} weighted average unexpectedly a root")
        if name == "F13_coincident":
            # Weighted average accidentally equals residue 6 (u=396 mod 13),
            # but the ball has 8 solution integers and the average says nothing
            # about the other 7; lifting root 6 still needs all-candidate checks.
            check(equals_sol and ratio == 6 and 396 % 13 == 6)
        print(f"  {name}: F=M0={M0}, G=M1={M1}, G/F={ratio}; equals a solution residue? {equals_sol}")
    else:
        print(f"  {name}: F=M0=0, G=M1={M1}; C10-1 G/F is UNDEFINED (0 not invertible).")
        check(name == "F_M0_t3")

sub("3.3 False assumed support sizes on genuine fixtures")
false_t_tests = []
# F2 true t=2: assume 1 (spurious), assume 3 (too large -> BM L=2)
fx2 = fixtures["F2_t2"]
M2 = fx2["M"]
# Need extra moments for assume 3: use oracle atoms to get M4,M5.
or2 = MomentOracle(fx2["atoms"], fx2["p"])
M2_ext = [or2.get(j) for j in range(6)]
ctx2 = {"p": 101, "C": 125, "B": 5, "k": 3, "J": 2, "maxv": fx2["maxv"],
        "r": 21, "P0": (0, 1), "A": 1, "Bcurve": 101}
a1 = try_guess(MomentOracle(fx2["atoms"], 101), 1, ctx2, confirmation=True)
check(not a1["accepted"] and a1["fixed"]["det"] != 0)
a3 = try_guess(MomentOracle(fx2["atoms"], 101), 3, ctx2, confirmation=False)
check(a3["accepted"] and a3["L"] == 2 and a3["fixed"]["status"] == "singular")
print(f"  F2 t=2, guess 1: fixed det={a1['fixed']['det']} (spurious degree-1),"
      f" reason={a1['reason']}, verified={a1['verified']}; reject/escalate.")
print(f"  F2 t=2, guess 3: fixed det={a3['fixed']['det']} singular, BM L={a3['L']},"
      f" verified={sorted(a3['verified'])} -> accepted with L<t_guess.")
false_t_tests.extend([("F2_guess1", a1), ("F2_guess3", a3)])

# F3 true t=3: guesses 1,2,4 with moments provided on demand.
fx3 = fixtures["F3_t3"]
ctx3 = {"p": 101, "C": 125, "B": 5, "k": 3, "J": 6, "maxv": fx3["maxv"],
        "r": 21, "P0": (0, 1), "A": 1, "Bcurve": 101}
for g in (1, 2):
    o = MomentOracle(fx3["atoms"], 101)
    ag = try_guess(o, g, ctx3, confirmation=True)
    check(not ag["accepted"])
    print(f"  F3 t=3, guess {g}: fixed det={ag['fixed']['det']}, BM L={ag['L']},"
          f" reason={ag['reason']}, verified={sorted(ag['verified'])}; reject/escalate.")
    false_t_tests.append((f"F3_guess{g}", ag))
o4 = MomentOracle(fx3["atoms"], 101)
ag4 = try_guess(o4, 4, ctx3, confirmation=False)
check(ag4["accepted"] and ag4["L"] == 3 and ag4["fixed"]["status"] == "singular")
print(f"  F3 t=3, guess 4: fixed det={ag4['fixed']['det']} singular, BM L={ag4['L']},"
      f" verified={sorted(ag4['verified'])} -> accepted with L<t_guess.")
false_t_tests.append(("F3_guess4", ag4))

# F4 true t=4: guesses 2,3 fail; guess 5 succeeds with L=4.
fx4 = fixtures["F4_t4"]
ctx4 = {"p": 101, "C": 250, "B": 5, "k": 3, "J": 6, "maxv": fx4["maxv"],
        "r": 21, "P0": (0, 1), "A": 1, "Bcurve": 101}
for g in (2, 3):
    o = MomentOracle(fx4["atoms"], 101)
    ag = try_guess(o, g, ctx4, confirmation=True)
    check(not ag["accepted"])
    print(f"  F4 t=4, guess {g}: fixed det={ag['fixed']['det']}, BM L={ag['L']},"
          f" reason={ag['reason']}, verified={sorted(ag['verified'])}; reject/escalate.")
    false_t_tests.append((f"F4_guess{g}", ag))
o5 = MomentOracle(fx4["atoms"], 101)
ag5 = try_guess(o5, 5, ctx4, confirmation=False)
check(ag5["accepted"] and ag5["L"] == 4 and ag5["fixed"]["status"] == "singular")
print(f"  F4 t=4, guess 5: fixed det={ag5['fixed']['det']} singular, BM L={ag5['L']},"
      f" verified={sorted(ag5['verified'])} -> accepted with L<t_guess.")
false_t_tests.append(("F4_guess5", ag5))

# F13 coincident ball: assume integer t=8 -> BM L=7; lift recovers 8 integers.
fxc = fixtures["F13_coincident"]
ctx13 = {"p": 13, "C": 375, "B": 5, "k": 4, "J": 3, "maxv": fxc["maxv"],
         "r": 9, "P0": (4, 2), "A": 1, "Bcurve": 13}
# Need 16 moments for guess8; MomentOracle can generate.
o13 = MomentOracle(fxc["atoms"], 13)
ag13 = try_guess(o13, 8, ctx13, confirmation=False)
check(ag13["accepted"] and ag13["L"] == 7 and ag13["fixed"]["status"] == "singular")
check(sorted(ag13["verified"]) == sorted(a["u"] for a in fxc["atoms"]))
print(f"  F13 integer t=8, guess 8: fixed det={ag13['fixed']['det']} (0); BM L={ag13['L']},"
      f" lift verified {len(ag13['verified'])} integers -> {sorted(ag13['verified'])}.")

sub("3.4 Zero-moment, invisible-atom and fallback controls")
# (a) Ball with no solution: p=101, C=125,k=3,J=0 -> only C=125 (not multiple 21).
M_empty, nvec_e, nz_e, _ = direct_ball_moments(5, 3, 0, 125, omega101, 101, 4)
check(nvec_e == 1 and nz_e == 0 and all(x == 0 for x in M_empty))
bm_empty = analyze_field_model(M_empty, 101)
check(bm_empty["L"] == 0 and bm_empty["roots"] == [] and bm_empty["model_ok"])
# (b) Corrupted moment prefix.
bm_corr = analyze_field_model([0, 0, 0, 1], 101)
check(bm_corr["L"] == 4 and bm_corr["L"] > 2)
# (c) Representability-gap / membership rejection.
v_105 = verify_candidate(105, 125, 5, 3, 1, 21, (0, 1), 1, 101)
v_126 = verify_candidate(126, 125, 5, 3, 1, 21, (0, 1), 1, 101)
check(v_105["point_ok"] and v_105["order_multiple"] and not v_105["represented"]
      and not v_105["verified"])
check(v_126["verified"])
# (d) Point rejection: u=125 is represented (center, norm 0) but is not a
# multiple of r=21, so [125]P != O even though membership holds.
v_125 = verify_candidate(125, 125, 5, 3, 2, 21, (0, 1), 1, 101)
check(v_125["represented"] and not v_125["point_ok"]
      and not v_125["order_multiple"] and not v_125["verified"])
# (e) F_81 invisible atom control already verified in section 2.5.
print(f"  Empty/no-solution ball: M={M_empty}, BM L=0 -> no visible atoms.")
print(f"  Corrupt moments [0,0,0,1]: BM L=4 > t=2 -> reject/fallback.")
print(f"  u=105: point_ok={v_105['point_ok']}, order_multiple={v_105['order_multiple']},"
      f" represented={v_105['represented']} -> rejected by ball-membership check.")
print(f"  u=126: represented={v_126['represented']}, verified={v_126['verified']}.")
print(f"  u=125 (represented center, non-solution): point_ok={v_125['point_ok']},"
      f" order_multiple={v_125['order_multiple']} -> rejected by point check.")
print("  F_81 p|m ball produces the same all-zero moment signature as no solution:")
print("    moments alone cannot distinguish; fallback to sphere/prefix works (sphere sum=46).")

sub("3.5 Discovery protocols and evaluator-call ledger (toy moment counts)")
ctx_map = {
    "F2_t2": {"p": 101, "C": 125, "B": 5, "k": 3, "J": 2, "maxv": fixtures["F2_t2"]["maxv"],
              "r": 21, "P0": (0, 1), "A": 1, "Bcurve": 101},
    "F3_t3": {"p": 101, "C": 125, "B": 5, "k": 3, "J": 6, "maxv": fixtures["F3_t3"]["maxv"],
              "r": 21, "P0": (0, 1), "A": 1, "Bcurve": 101},
    "F4_t4": {"p": 101, "C": 250, "B": 5, "k": 3, "J": 6, "maxv": fixtures["F4_t4"]["maxv"],
              "r": 21, "P0": (0, 1), "A": 1, "Bcurve": 101},
    "F1009_C10_1_t2": {"p": 1009, "C": 625, "B": 5, "k": 4, "J": 16,
                       "maxv": fixtures["F1009_C10_1_t2"]["maxv"], "r": 517,
                       "P0": (0, 1), "A": 1, "Bcurve": 1009},
}
ledger = {}
for name, ctx in ctx_map.items():
    fx = fixtures[name]
    led = discovery_ledger(name, fx["atoms"], fx["p"], ctx, fx["T"])
    ledger[name] = led
    check(led["oracle_t"]["verified"] == sorted(a["u"] for a in fx["atoms"]))
    check(led["linear"]["verified"] == sorted(a["u"] for a in fx["atoms"]))
    check(led["doubling"]["verified"] == sorted(a["u"] for a in fx["atoms"]))
    print(f"  {name} (T={fx['T']}):")
    print(f"    certified t: calls={led['oracle_t']['calls']}"
          f" (1 unweighted + {led['oracle_t']['weighted']} weighted),"
          f" L={led['oracle_t']['L']}, verified={led['oracle_t']['verified']}")
    print(f"    linear guesses: attempts={led['linear']['attempts']},"
          f" calls={led['linear']['calls']} (unw={led['linear']['unweighted']},"
          f" w={led['linear']['weighted']}), chosen_guess={led['linear']['chosen_guess']}")
    print(f"    doubling guesses: guesses={led['doubling']['guesses']},"
          f" attempts={led['doubling']['attempts']}, calls={led['doubling']['calls']}"
          f" (unw={led['doubling']['unweighted']}, w={led['doubling']['weighted']}),"
          f" chosen_guess={led['doubling']['chosen_guess']}")

# ---------------------------------------------------------------------------
section("4. TOY QUERY/COST COMPARISONS AND CANDIDATE COUNTS")
# ---------------------------------------------------------------------------

sub("4.1 Multi-atom vs weighted average vs singleton subdivision (toy counts)")
print("  multi calls = 2*T_field total evaluator calls (M0 unweighted + 2*T_field-1 weighted);")
print("  prefix bound = k*(2*floor(sqrt(J))+1); oracle isolated = 2*T_int calls.")
print("  Fixture            T/Tf  |ball| multi calls  prefix bound  J+1 sphere scan  oracle isolated(2T)  avg calls")
for name in ["F2_t2", "F3_t3", "F4_t4", "F_M0_t3", "F1009_C10_1_t2", "F13_coincident"]:
    fx = fixtures[name]
    T = fx["T"]
    Tf = fx.get("T_field", T)
    calls_multi = 2 * Tf
    prefix_bound = fx["k"] * (2 * math.isqrt(fx["J"]) + 1)
    sphere_scan = fx["J"] + 1
    print(f"  {name:18s} {T:2d}/{Tf:<2d} {fx['nvec']:6d} {calls_multi:11d}"
          f" {prefix_bound:13d} {sphere_scan:16d} {2*T:20d} {2:10d}")
    check(calls_multi == 2 * Tf)
# Candidate counts from lifting.
print("\n  Lifting candidate counts (interval width vs p):")
for name, rr in recon_results.items():
    fx = fixtures[name]
    lo, hi = rr["interval"]
    width = hi - lo + 1
    lv = rr["lift"]
    print(f"  {name:19s}: interval=[{lo},{hi}] width={width}, p={fx['p']}, "
          f"roots={len(rr['roots'])}, candidates={lv['n_candidates']}, "
          f"verified={lv['n_verified']}, rejected={lv['n_rejected']}")
    if width < fx["p"]:
        check(lv["n_candidates"] == len(rr["roots"]))
    else:
        check(lv["n_candidates"] >= len(rr["roots"]))

sub("4.2 Summary of exact algebra/toy pass counts")
print(f"  Tracked assertions passed: {_ASSERTIONS}")
print(f"  check() calls: run={_TESTS_RUN}, pass={_TESTS_PASS}, fail={_TESTS_FAIL}")
print("  Fixtures: F1 singleton, F2/F3/F4 t=2/3/4, F_M0 t=3 M0=0,")
print("            F1009 C10-1 t=2 m=(3,1), F13 coincident t=8(integer)/7(field),")
print("            F81 p|m invisible atom.")
print("  Degeneracy/negative controls: M0=0, root 0/c_L=0, zero weight/extraneous root,")
print("            repeated/confluent root, p-th-power inseparable factor, false t")
print("            too small/large, non-split/corrupt moments, membership/point rejects,")
print("            zero-moment fallback, discovery ledgers.")
print("  Finite field-algebra/finite-net toy only; no theta/Gaussian evaluator, no ECDLP claim.")
print(f"Deterministic total runtime: {time.perf_counter() - _T0:.3f} s")
