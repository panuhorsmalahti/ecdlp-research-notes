#!/usr/bin/env python3
"""
Independent adversarial audit checks for GLV_SQRT6_RECHECK.md.

Standard library only.  Does not modify any existing file.
Checks:
  * exact CM algebra for ordinary j=0 and j=1728 curves (orientation by
    differential A+B*beta == 0 mod p, norm/trace, J relations, annihilation);
  * exhaustive/selected elliptic-net covariance and generalized Ward gate
    support on rank-2 and dependent rank-4 paired columns;
  * signs/order, negative steps, v=0 quotient, scalar-search slice;
  * parameter/cost optimization and Zhang-parameter inequalities;
  * rerun of the submitted toy and the toy's rank-2 orientation defect.
"""

import itertools
import math
import os
import subprocess
import sys
import time

PASS = 0
FAIL = 0
T0 = time.time()


def check(cond, msg):
    global PASS, FAIL
    if cond:
        PASS += 1
    else:
        FAIL += 1
        print("FAIL:", msg)
        raise AssertionError(msg)


def section(title):
    print("\n" + "=" * 78)
    print(title)
    print("=" * 78)


# ---------------------------------------------------------------------------
# Basic finite-field elliptic curve arithmetic (short Weierstrass y^2=x^3+Ax+B)
# ---------------------------------------------------------------------------

def inv(a, p):
    return pow(a % p, p - 2, p)


def det_mod(mat, p):
    n = len(mat)
    a = [row[:] for row in mat]
    res = 1
    for i in range(n):
        piv = None
        for r in range(i, n):
            if a[r][i] % p:
                piv = r
                break
        if piv is None:
            return 0
        if piv != i:
            a[i], a[piv] = a[piv], a[i]
            res = (-res) % p
        res = res * a[i][i] % p
        iv = inv(a[i][i], p)
        for r in range(i + 1, n):
            if a[r][i] % p:
                fac = a[r][i] * iv % p
                for c in range(i, n):
                    a[r][c] = (a[r][c] - fac * a[i][c]) % p
    return res % p


def eta_series(x, y, eps, m, p, A, B):
    Nw = [(x * x * x + A * x + B) % p, (3 * x * x + A) % p, (3 * x) % p, 1]
    b = [0] * m
    b[0] = y % p if eps == 1 else (-y) % p
    Z = 2 * y % p
    E = Z * Z % p
    invE = inv(E, p)
    for h in range(1, m):
        s = 0
        for j in range(1, h):
            s = (s + b[j] * b[h - j]) % p
        nh = Nw[h] if h < len(Nw) else 0
        b[h] = (eps * Z * invE * (nh - s)) % p
    return b


def poly_mul(a, b, p):
    c = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    c[i + j] = (c[i + j] + x * y) % p
    return c


def poly_trim(a, p):
    while len(a) > 1 and a[-1] % p == 0:
        a.pop()
    return a


def poly_sub(a, b, p):
    n = max(len(a), len(b))
    c = [((a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0)) % p
         for i in range(n)]
    return poly_trim(c, p)


def poly_pow(a, e, p):
    r = [1]
    while e:
        if e & 1:
            r = poly_mul(r, a, p)
        a = poly_mul(a, a, p)
        e >>= 1
    return r


def basis_list(u):
    arr = []
    for a in range(u + 1):
        arr.append((2 * a, a, False))
        arr.append((2 * a + 3, a, True))
    arr.sort()
    return [(a, h) for _, a, h in arr[:u]]


def f_series(power_x, has_y, x, b, m, p):
    base = [0] * m
    for k in range(min(m, power_x + 1)):
        base[k] = math.comb(power_x, k) * pow(x, power_x - k, p) % p
    if not has_y:
        return base
    res = [0] * m
    for i in range(m):
        if base[i]:
            for j in range(m - i):
                res[i + j] = (res[i + j] + base[i] * b[j]) % p
    return res


def net_W_raw(v, pts, p, A, B):
    """Confluent determinant net of Zhang nets.tex Lemma 3.1."""
    if all(t == 0 for t in v):
        return 0
    v = list(v)
    active = [i for i, t in enumerate(v) if t != 0]
    u = sum(abs(v[i]) for i in active)
    Hsum = 0
    sign = 1
    rows = []
    factors_num = 1
    for idx, i in enumerate(active):
        m = abs(v[i])
        eps = 1 if v[i] > 0 else -1
        x, y = pts[i]
        Z = 2 * y % p
        h = m * (m - 1) // 2
        Hsum += h
        factors_num = factors_num * pow((-eps * Z) % p, h, p) % p
        s_after = sum(abs(v[j]) for j in active[idx + 1:])
        e = m * u + m * s_after
        if eps == -1 and e % 2 == 1:
            sign = -sign
        b = eta_series(x, y, eps, m, p, A, B)
        bak = basis_list(u)
        series = [f_series(a, hy, x, b, m, p) for (a, hy) in bak]
        for hh in range(m):
            rows.append([series[j][hh] for j in range(u)])
    denom = 1
    for ai in range(len(active)):
        i = active[ai]
        mi = abs(v[i])
        ei = 1 if v[i] > 0 else -1
        xi = pts[i][0]
        for aj in range(ai + 1, len(active)):
            j = active[aj]
            mj = abs(v[j])
            ej = 1 if v[j] > 0 else -1
            xj = pts[j][0]
            if ei == ej:
                denom = denom * pow((xj - xi) % p, mi * mj, p) % p
    if Hsum % 2 == 1:
        sign = -sign
    D = det_mod(rows, p)
    if D == 0:
        return 0
    check(denom % p != 0, "x collision in net evaluation")
    val = D * factors_num % p * inv(denom, p) % p
    if sign == -1:
        val = (-val) % p
    return val


def ec_add(P, Q, p, A):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2 and (y1 + y2) % p == 0:
        return None
    if P == Q:
        if y1 % p == 0:
            return None
        lam = (3 * x1 * x1 + A) * inv(2 * y1, p) % p
    else:
        lam = (y2 - y1) * inv((x2 - x1) % p, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_mul(n, P, p, A):
    if n < 0:
        if P is None:
            return None
        return ec_mul(-n, (P[0], (-P[1]) % p), p, A)
    R = None
    Q = P
    while n:
        if n & 1:
            R = ec_add(R, Q, p, A)
        Q = ec_add(Q, Q, p, A)
        n >>= 1
    return R


def affine_points(p, A, B):
    pts = []
    for x in range(p):
        rhs = (x * x * x + A * x + B) % p
        for y in range(p):
            if y * y % p == rhs:
                pts.append((x, y))
    return pts


def point_order(P, p, A):
    Q = None
    for n in range(1, p * p + 10):
        Q = ec_add(Q, P, p, A)
        if Q is None:
            return n
    raise RuntimeError("order not found")


# ---------------------------------------------------------------------------
# Confluent quotient C_{b,v} and regularized Ward gate
# ---------------------------------------------------------------------------

def psi_odd_poly(b, p, A, B):
    F = [B % p, A % p, 0, 1]
    P3 = [(-A * A) % p, (12 * B) % p, (6 * A) % p, 0, 3]
    P4 = [(-8 * B * B - A ** 3) % p, (-4 * A * B) % p, (-5 * A * A) % p,
          (20 * B) % p, (5 * A) % p, 0, 2]
    P = {1: [1], 2: [1], 3: P3, 4: P4}

    def get(n):
        if n in P:
            return P[n]
        if n % 2 == 1:
            k = (n - 1) // 2
            eps = 1 if k % 2 == 0 else 0
            t1 = poly_mul(get(k + 2), poly_pow(get(k), 3, p), p)
            t2 = poly_mul(get(k - 1), poly_pow(get(k + 1), 3, p), p)
            F2 = poly_pow(F, 2, p)
            if eps:
                t1 = poly_mul(F2, t1, p)
            else:
                t2 = poly_mul(F2, t2, p)
            res = poly_sub(t1, t2, p)
        else:
            k = n // 2
            t1 = poly_mul(get(k + 2), poly_pow(get(k - 1), 2, p), p)
            t2 = poly_mul(get(k - 2), poly_pow(get(k + 1), 2, p), p)
            res = poly_mul(get(k), poly_sub(t1, t2, p), p)
        P[n] = poly_trim(res, p)
        return P[n]

    return get(b)


def C_regular(b, v, C):
    check(b > 0 and b % 2 == 1, "C_regular requires positive odd b")
    if b == 1:
        return 1
    p = C.p
    psi = psi_odd_poly(b, p, C.A, C.B)
    lb = (b * b - 1) // 2
    wv = C.W(v)
    x1 = C.pts[0][0]
    vpe = list(v); vpe[0] += 1
    vme = list(v); vme[0] -= 1
    X = (x1 * wv * wv - C.W(vpe) * C.W(vme)) % p
    w2 = wv * wv % p
    res = 0
    for j, c in enumerate(psi):
        if j > lb:
            break
        res = (res + c * pow(X, j, p) * pow(w2, lb - j, p)) % p
    return res


def digit_terms(n, Y):
    sign = 1 if n >= 0 else -1
    m = abs(n)
    terms = []
    j = 0
    while m:
        c = m % Y
        m //= Y
        if c:
            if c % 2 == 0:
                terms.append((sign * (c - 1), j))
                terms.append((sign, j))
            else:
                terms.append((sign * c, j))
        j += 1
    return terms


def build_steps(a0, b0, Y, order=None):
    steps = []
    for d, j in digit_terms(a0, Y):
        steps.append(('I', d, j))
    for d, j in digit_terms(b0, Y):
        steps.append(('J', d, j))
    if order is not None:
        steps = [steps[i] for i in order]
    prefs = [(0, 0)]
    aa = bb = 0
    for typ, d, j in steps:
        val = d * (Y ** j)
        if typ == 'I':
            aa += val
        else:
            bb += val
        prefs.append((aa, bb))
    check(prefs[-1] == (a0, b0), "chain endpoint mismatch")
    return steps, prefs


class Curve:
    def __init__(self, p, A, B, kind):
        self.p, self.A, self.B, self.kind = p, A, B, kind
        self.Wcache = {}
        if kind == 'j0':
            roots = [x for x in range(p) if (x * x + x + 1) % p == 0]
            check(len(roots) == 2, "two cube roots of unity")
            self.beta = roots[0]
            check((self.beta ** 2 + self.beta + 1) % p == 0, "beta polynomial")
            self.diff = self.beta
            self.phi = lambda R: (self.beta * R[0] % p, R[1]) if R else None
            self.Jpair = lambda x: (-x[1], x[0] - x[1])
            self.J2_relation = 'J^2+J+I=0'
        else:
            roots = [x for x in range(p) if (x * x + 1) % p == 0]
            check(len(roots) == 2, "two square roots of -1")
            self.i = roots[0]
            check((self.i ** 2 + 1) % p == 0, "i polynomial")
            self.diff = self.i
            self.phi = lambda R: ((-R[0]) % p, (self.i * R[1]) % p) if R else None
            self.Jpair = lambda x: (-x[1], x[0])
            self.J2_relation = 'J^2+I=0'

    def W(self, v):
        v = tuple(v)
        if v not in self.Wcache:
            self.Wcache[v] = net_W_raw(v, self.pts, self.p, self.A, self.B)
        return self.Wcache[v]

    @staticmethod
    def addv(u, w):
        return tuple(a + b for a, b in zip(u, w))

    def J(self, v):
        if len(v) == 2:
            return self.Jpair(v)
        a = self.Jpair(v[:2])
        b = self.Jpair(v[2:])
        return (a[0], a[1], b[0], b[1])

    def Tvec(self, ab, v):
        aa, bb = ab
        Jv = self.J(v)
        return tuple(aa * x + bb * y for x, y in zip(v, Jv))

    def pointR(self, v):
        R = None
        for c, Rj in zip(v, self.pts):
            R = ec_add(R, ec_mul(c, Rj, self.p, self.A), self.p, self.A)
        return R


def make_MJ(C):
    s = len(C.pts)
    tcols = []
    for i in range(s):
        e = [0] * s
        e[i] = 1
        tcols.append(C.J(tuple(e)))
    Wt = [C.W(t) for t in tcols]
    Wpair = {}
    for i in range(s):
        for j in range(i + 1, s):
            Wpair[(i, j)] = C.W(C.addv(tcols[i], tcols[j]))

    def M_J(w):
        p = C.p
        S = sum(w)
        val = 1
        for i in range(s):
            Ai = 2 * w[i] * w[i] - w[i] * S
            val = val * pow(Wt[i], Ai % (p - 1), p) % p
        for i in range(s):
            for j in range(i + 1, s):
                val = val * pow(Wpair[(i, j)], (w[i] * w[j]) % (p - 1), p) % p
        Dv = (3 * sum(x * x for x in w) - S * S) // 2
        val = val * pow(C.diff, (1 - Dv) % (p - 1), p) % p
        return val

    return M_J, Wt, Wpair


def gate(C, steps, prefs, M_J, v, Y):
    s = len(C.pts)
    t = len(steps)
    e1 = tuple([1] + [0] * (s - 1))
    e2 = tuple([2] + [0] * (s - 1))
    pvals = []
    for ab in prefs:
        idx = C.addv(C.Tvec(ab, v), e1)
        pvals.append(C.W(idx) ** 2 % C.p)
    omega = 0
    for j, (typ, d, place) in enumerate(steps):
        sgn = 1 if d > 0 else -1
        actual = abs(d) * (Y ** place)
        Qv = sgn * C_regular(actual, v, C) % C.p
        if typ == 'J':
            dj = d * (Y ** place)
            w = tuple(dj * x for x in v)
            Qv = Qv * M_J(w) % C.p
        Tj, Tj1 = prefs[j], prefs[j + 1]
        sumab = (Tj[0] + Tj1[0], Tj[1] + Tj1[1])
        svec = C.addv(C.Tvec(sumab, v), e2)
        wsum = C.W(svec)
        prod = 1
        for h in range(t + 1):
            if h != j and h != j + 1:
                prod = prod * pvals[h] % C.p
        omega = (omega + Qv * wsum % C.p * prod) % C.p
    return omega, C.W(v), pvals


# ---------------------------------------------------------------------------
# CM coefficient extraction
# ---------------------------------------------------------------------------

def cm_coeffs_j0(p, t, beta):
    val = 4 * p - t * t
    check(val % 3 == 0, "4p-t^2 divisible by 3")
    B2 = val // 3
    B = math.isqrt(B2)
    check(B * B == B2, "4p-t^2=3B^2 exact")
    cands = []
    for Bc in (B, -B):
        if (t + Bc) % 2 == 0:
            Ac = (t + Bc) // 2
            if Ac * Ac - Ac * Bc + Bc * Bc == p:
                cands.append((Ac, Bc))
    check(len(cands) == 2, "two conjugate j=0 Frobenius candidates")
    ori = [ab for ab in cands if (ab[0] + ab[1] * beta) % p == 0]
    check(len(ori) == 1, "unique differential orientation j=0")
    return ori[0]


def cm_coeffs_j1728(p, t, ii):
    check(t % 2 == 0, "j=1728 trace even")
    A = t // 2
    B2 = p - A * A
    B = math.isqrt(B2)
    check(B * B == B2, "p-t^2/4=B^2 exact")
    cands = [(A, B), (A, -B)]
    ori = [ab for ab in cands if (ab[0] + ab[1] * ii) % p == 0]
    check(len(ori) == 1, "unique differential orientation j=1728")
    return ori[0]


# ---------------------------------------------------------------------------
# Part 1: exact CM algebra
# ---------------------------------------------------------------------------

J0_CASES = [
    # name, p, b, P, Q, expected #E
    ("j0 p7 b3", 7, 3, (1, 2), (6, 3), 13),
    ("j0 p13 b2", 13, 2, (1, 4), (2, 7), 19),
    ("j0 p19 b2", 19, 2, (4, 3), (18, 18), 13),
    ("j0 p31 b3", 31, 3, (1, 2), (16, 10), 43),
]

J1728_CASES = [
    # name, p, a (coefficient of x), P, Q, expected #E
    ("j1728 p5 a3", 5, 3, (2, 2), (1, 3), 10),
    ("j1728 p13 a1", 13, 1, (2, 6), (9, 7), 20),
    ("j1728 p17 a2", 17, 2, (3, 4), (9, 4), 20),
]


def part1_cm():
    section("PART 1: EXACT CM ALGEBRA / ORIENTATION / ANNIHILATION")
    records = []
    for name, p, b, P, Q, Nexp in J0_CASES:
        C = Curve(p, 0, b, 'j0')
        allpts = affine_points(p, 0, b)
        N = len(allpts) + 1
        check(N == Nexp, name + " #E")
        t = p + 1 - N
        A, B = cm_coeffs_j0(p, t, C.beta)
        check(A * A - A * B + B * B == p, name + " norm")
        check(2 * A - B == t, name + " trace")
        check((A + B * C.beta) % p == 0, name + " Frobenius differential zero")
        # conjugate is not the p-Frobenius
        A2, B2 = A - B, -B
        check(A2 * A2 - A2 * B2 + B2 * B2 == p and 2 * A2 - B2 == t, name + " conjugate")
        check((A2 + B2 * C.beta) % p != 0, name + " conjugate differential nonzero")
        # J relation on 2x2 integer matrix
        def Jmat(v):
            return C.Jpair(v)
        for e in [(1, 0), (0, 1)]:
            JJ = Jmat(Jmat(e))
            JpJpe = tuple(JJ[k] + Jmat(e)[k] + e[k] for k in range(2))
            check(JpJpe == (0, 0), name + " J^2+J+I=0")
        detT = (A - 1) * (A - 1) - (A - 1) * B + B * B
        check(detT == N, name + " det(T)=#E")
        check(((A - 1) + B * C.beta) % p == p - 1, name + " T differential -1")
        # T=pi-1 kills every affine point
        killed = 0
        for R in allpts:
            R2 = ec_add(ec_mul(A - 1, R, p, 0), ec_mul(B, C.phi(R), p, 0), p, 0)
            if R2 is None:
                killed += 1
        check(killed == len(allpts), name + " T kills all E(Fp)")
        records.append((name, C, allpts, (A, B), P, Q, N))
        print(f"{name}: #E={N}, t={t}, beta={C.beta}, pi=({A})+({B})phi, "
              f"T=({A-1})+({B})phi, all {len(allpts)} rational points killed")
    for name, p, a, P, Q, Nexp in J1728_CASES:
        C = Curve(p, a, 0, 'j1728')
        allpts = affine_points(p, a, 0)
        N = len(allpts) + 1
        check(N == Nexp, name + " #E")
        t = p + 1 - N
        A, B = cm_coeffs_j1728(p, t, C.i)
        check(A * A + B * B == p, name + " norm")
        check(2 * A == t, name + " trace")
        check((A + B * C.i) % p == 0, name + " Frobenius differential zero")
        A2, B2 = A, -B
        check(A2 * A2 + B2 * B2 == p and 2 * A2 == t, name + " conjugate")
        check((A2 + B2 * C.i) % p != 0, name + " conjugate differential nonzero")
        for e in [(1, 0), (0, 1)]:
            JJ = C.Jpair(C.Jpair(e))
            check(tuple(JJ[k] + e[k] for k in range(2)) == (0, 0), name + " J^2+I=0")
        detT = (A - 1) * (A - 1) + B * B
        check(detT == N, name + " det(T)=#E")
        check(((A - 1) + B * C.i) % p == p - 1, name + " T differential -1")
        killed = 0
        for R in allpts:
            R2 = ec_add(ec_mul(A - 1, R, p, a), ec_mul(B, C.phi(R), p, a), p, a)
            if R2 is None:
                killed += 1
        check(killed == len(allpts), name + " T kills all E(Fp)")
        records.append((name, C, allpts, (A, B), P, Q, N))
        print(f"{name}: #E={N}, t={t}, i={C.i}, pi=({A})+({B})phi, "
              f"T=({A-1})+({B})phi, all {len(allpts)} rational points killed")

    # secp256k1 arithmetic sanity (prime-order j=0 core)
    p = 2 ** 256 - 2 ** 32 - 977
    r = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141
    t = p + 1 - r
    m0 = -0xe4437ed6010e88286f547fa90abfe4c3
    m1 = 0x3086d221a7d46bcde86c90e49284eb15
    beta_a = 0x7AE96A2B657C07106E64479EAC3434E99CF0497512F58995C1396C28719501EE
    beta = beta_a * beta_a % p
    # pi = (m1-m0+1) + (-m0) phi
    A = m1 - m0 + 1
    B = -m0
    check((A * A - A * B + B * B - p) % p == 0, "secp pi norm p")
    check(2 * A - B == t, "secp pi trace t")
    check((A + B * beta) % p == 0, "secp Frobenius differential orientation")
    check((beta * beta + beta + 1) % p == 0, "secp beta order 3")
    check(A.bit_length() <= 129 and abs(B).bit_length() <= 128 - 0,
          "secp coefficient bit lengths")
    print(f"secp256k1: pi=({A.bit_length()}b)+({abs(B).bit_length()}b)phi, "
          f"norm/trace/differential orientation verified (n=259, n/2=129.5)")
    return records


# ---------------------------------------------------------------------------
# Part 2: rank-2 / rank-4 net and gate support
# ---------------------------------------------------------------------------

def prepare_curve_case(kind, p, Acur, Bcur, P, Q, Nexp):
    C = Curve(p, Acur, Bcur, kind)
    allpts = affine_points(p, Acur, Bcur)
    N = len(allpts) + 1
    check(N == Nexp, "curve order")
    t = p + 1 - N
    if kind == 'j0':
        A, B = cm_coeffs_j0(p, t, C.beta)
    else:
        A, B = cm_coeffs_j1728(p, t, C.i)
    a0, b0 = A - 1, B
    cols = [P, C.phi(P)]
    if Q is not None:
        cols += [Q, C.phi(Q)]
    C.pts = cols
    check(len(set(pt[0] for pt in cols)) == len(cols), "distinct x columns")
    check(all(pt[1] != 0 for pt in cols), "nonzero y columns")
    # T kills all columns
    for R in cols:
        check(ec_add(ec_mul(a0, R, p, Acur), ec_mul(b0, C.phi(R), p, Acur), p, Acur) is None,
              "T kills column")
    MJ, Wt, Wpair = make_MJ(C)
    check(all(w != 0 for w in Wt), "fixed W_t bases nonzero")
    check(all(w != 0 for w in Wpair.values()), "fixed pair bases nonzero")
    return C, (A, B), MJ, Wt, Wpair


def run_rank2_case(name, kind, p, Acur, Bcur, P, Nexp, Y=3, Rzero=5, Rgate=4,
                   reverse=False):
    C, (A, B), MJ, Wt, Wpair = prepare_curve_case(kind, p, Acur, Bcur, P, None, Nexp)
    a0, b0 = A - 1, B
    # covariance [-4,4]^2
    badcov = 0
    totcov = 0
    for v in itertools.product(range(-4, 5), repeat=2):
        totcov += 1
        if C.W(C.J(v)) != MJ(v) * C.W(v) % p:
            badcov += 1
    check(badcov == 0, name + " rank2 covariance")
    # zero equivalence over [-Rzero,Rzero]^2
    badz = 0
    sols = 0
    totz = 0
    for v in itertools.product(range(-Rzero, Rzero + 1), repeat=2):
        if all(x == 0 for x in v):
            continue
        totz += 1
        isO = C.pointR(v) is None
        if isO:
            sols += 1
        if (C.W(v) == 0) != isO:
            badz += 1
    check(badz == 0, name + " rank2 zero equivalence")
    steps, prefs = build_steps(a0, b0, Y)
    if reverse:
        steps, prefs = build_steps(a0, b0, Y, list(range(len(steps)))[::-1])
    # gate grid
    badg = 0
    solg = 0
    pzero = 0
    wsumzero = 0
    v0omega = None
    for v in itertools.product(range(-Rgate, Rgate + 1), repeat=2):
        om, wv, pvals = gate(C, steps, prefs, MJ, v, Y)
        isO = C.pointR(v) is None
        if isO:
            solg += 1
            if wv != 0 or om == 0:
                badg += 1
            if any(pp == 0 for pp in pvals):
                pzero += 1
        else:
            if om != 0:
                badg += 1
        if v == (0, 0):
            v0omega = om
        # intermediate W_{(T_{j+1}+T_j)v+2e} nonzero at solutions checked in gate
    check(badg == 0, name + " rank2 gate support")
    check(pzero == 0, name + " rank2 intermediate p_h nonzero at solutions")
    Z1 = 2 * C.pts[0][1] % p
    check(v0omega == (-Z1) % p, name + " rank2 v=0 quotient limit = -Z1")
    print(f"{name}: cov {totcov}/{totcov}, zero-eq {totz} vecs/{sols} sols, "
          f"gate {((2*Rgate+1)**2)} vecs/{solg} sols, steps={steps}, "
          f"Omega(0)={v0omega}=-Z1")
    return (totcov, totz, sols, (2 * Rgate + 1) ** 2, solg)


def run_rank4_case(name, kind, p, Acur, Bcur, P, Q, Nexp, Y=3, Rzero=3,
                   Rgate=2, reverse=False):
    t_start = time.time()
    C, (A, B), MJ, Wt, Wpair = prepare_curve_case(kind, p, Acur, Bcur, P, Q, Nexp)
    a0, b0 = A - 1, B
    # covariance over [-2,2]^4
    badcov = 0
    totcov = 0
    for v in itertools.product(range(-2, 3), repeat=4):
        totcov += 1
        if C.W(C.J(v)) != MJ(v) * C.W(v) % p:
            badcov += 1
    check(badcov == 0, name + " rank4 covariance")
    # zero equivalence over [-Rzero,Rzero]^4
    badz = 0
    sols = 0
    totz = 0
    for v in itertools.product(range(-Rzero, Rzero + 1), repeat=4):
        if all(x == 0 for x in v):
            continue
        totz += 1
        isO = C.pointR(v) is None
        if isO:
            sols += 1
        if (C.W(v) == 0) != isO:
            badz += 1
    check(badz == 0, name + " rank4 zero equivalence")
    steps, prefs = build_steps(a0, b0, Y)
    if reverse:
        steps, prefs = build_steps(a0, b0, Y, list(range(len(steps)))[::-1])
    badg = 0
    solg = 0
    pzero = 0
    wsumzero = 0
    v0omega = None
    scalar_sol_omega = None
    scalar_nonsol_omega = None
    for v in itertools.product(range(-Rgate, Rgate + 1), repeat=4):
        om, wv, pvals = gate(C, steps, prefs, MJ, v, Y)
        isO = C.pointR(v) is None
        if isO:
            solg += 1
            if wv != 0 or om == 0:
                badg += 1
            if any(pp == 0 for pp in pvals):
                pzero += 1
        else:
            if om != 0:
                badg += 1
        if v == (0, 0, 0, 0):
            v0omega = om
        if v == (2, 0, -1, 0):
            scalar_sol_omega = (om, wv, isO)
        if v == (1, 0, -1, 0):
            scalar_nonsol_omega = (om, wv, isO)
    check(badg == 0, name + " rank4 gate support")
    check(pzero == 0, name + " rank4 intermediate p_h nonzero at solutions")
    Z1 = 2 * C.pts[0][1] % p
    check(v0omega == (-Z1) % p, name + " rank4 v=0 quotient limit = -Z1")
    # scalar-search slice: Q=2P in all chosen cases, so (2,0,-1,0) is solution
    if Rgate >= 2:
        check(scalar_sol_omega is not None and scalar_sol_omega[2] and
              scalar_sol_omega[0] != 0 and scalar_sol_omega[1] == 0,
              name + " scalar slice solution support")
        check(scalar_nonsol_omega is not None and
              (not scalar_nonsol_omega[2]) and scalar_nonsol_omega[0] == 0,
              name + " scalar slice nonsolution")
    dt = time.time() - t_start
    scalar_txt = ("none (grid excludes x=2)" if scalar_sol_omega is None
                  else f"({scalar_sol_omega[0]},W={scalar_sol_omega[1]})")
    print(f"{name}: cov {totcov}/{totcov}, zero-eq {totz} vecs/{sols} sols, "
          f"gate {(2*Rgate+1)**4} vecs/{solg} sols, steps={steps}, "
          f"Omega(0)={v0omega}=-Z1, scalar(2,0,-1,0)={scalar_txt}, "
          f"Wcache={len(C.Wcache)}, {dt:.2f}s")
    return (totcov, totz, sols, (2 * Rgate + 1) ** 4, solg)


def part2_nets():
    section("PART 2: EXHAUSTIVE NET COVARIANCE / GENERALIZED GATE SUPPORT")
    print("Rank-2 paired columns (P,phi(P)):")
    r2sum = [0, 0, 0, 0, 0]
    r2cases = [
        ("j0 p7 ord13", 'j0', 7, 0, 3, (1, 2), 13),
        ("j0 p13 ord19", 'j0', 13, 0, 2, (1, 4), 19),
        ("j0 p19 ord13", 'j0', 19, 0, 2, (4, 3), 13),
        ("j0 p31 ord43", 'j0', 31, 0, 3, (1, 2), 43),
        ("j1728 p5 ord5", 'j1728', 5, 3, 0, (1, 2), 10),
        ("j1728 p13 ord5-subgroup", 'j1728', 13, 1, 0, (9, 7), 20),
        ("j1728 p17 ord5-subgroup", 'j1728', 17, 2, 0, (9, 4), 20),
    ]
    for nm, kind, p, Ac, Bc, P, Nexp in r2cases:
        vals = run_rank2_case(nm, kind, p, Ac, Bc, P, Nexp)
        for i in range(5):
            r2sum[i] += vals[i]
    # reverse-order/negative-order check on one rank2 case
    run_rank2_case("j0 p13 reversed-chain", 'j0', 13, 0, 2, (1, 4), 19,
                   Rzero=3, Rgate=3, reverse=True)
    print(f"Rank-2 totals: covariance {sum([81]*len(r2cases))}, zero-eq grids checked, "
          f"gate solutions {r2sum[4]} all supported.")

    print("\nRank-4 paired columns (P,phi(P),Q,phi(Q)), Q=2P in all cases:")
    r4sum = [0, 0, 0, 0, 0]
    r4cases = [
        ("j0 p7 ord13", 'j0', 7, 0, 3, (1, 2), (6, 3), 13, 2),
        ("j0 p13 ord19", 'j0', 13, 0, 2, (1, 4), (2, 7), 19, 2),
        ("j0 p19 ord13", 'j0', 19, 0, 2, (4, 3), (18, 18), 13, 2),
        ("j0 p31 ord43", 'j0', 31, 0, 3, (1, 2), (16, 10), 43, 2),
        ("j1728 p5 order10", 'j1728', 5, 3, 0, (2, 2), (1, 3), 10, 2),
        ("j1728 p13 order10", 'j1728', 13, 1, 0, (2, 6), (9, 7), 20, 2),
        ("j1728 p17 order10", 'j1728', 17, 2, 0, (3, 4), (9, 4), 20, 2),
    ]
    for nm, kind, p, Ac, Bc, P, Q, Nexp, Rg in r4cases:
        vals = run_rank4_case(nm, kind, p, Ac, Bc, P, Q, Nexp, Y=3,
                              Rzero=3 if p != 31 else 2, Rgate=Rg)
        for i in range(5):
            r4sum[i] += vals[i]
    # reversed order on a rank4 case with 4 steps
    run_rank4_case("j0 p13 reversed-chain", 'j0', 13, 0, 2, (1, 4), (2, 7), 19,
                   Y=3, Rzero=2, Rgate=1, reverse=True)
    print(f"Rank-4 totals over 7 cases: covariance {r4sum[0]}/{r4sum[0]}, "
          f"zero-eq vectors {r4sum[1]} with {r4sum[2]} solutions, "
          f"gate vectors {r4sum[3]} with {r4sum[4]} solutions, all exact.")
    print("No extra net zeros, no missing gate solutions, no rank-4 dependency failure found.")


# ---------------------------------------------------------------------------
# Part 3: parameters, optimization, toy rerun and defects
# ---------------------------------------------------------------------------

def zhang_params(n, c):
    L = math.ceil(math.log2(n))
    a = math.ceil(math.sqrt(n))
    k = math.isqrt((c * n + L - 1) // L)
    while k * k * L < c * n:
        k += 1
    while k > 0 and (k - 1) * (k - 1) * L >= c * n:
        k -= 1
    d = k
    g = (a + d - 1) // d
    s = (n + 2 * a - 1) // (2 * a)
    logB = 2 * s + math.log2(1.0 + 2.0 ** (-2 * s))
    logY = g * logB
    X = math.sqrt(n * L)
    return dict(n=n, L=L, a=a, d=d, g=g, s=s, logB=logB, logY=logY, X=X)


def part3_cost_and_toy():
    section("PART 3: COST DERIVATION / PARAMETER INEQUALITIES / TOY AUDIT")
    s12 = math.sqrt(12.0)
    s6 = math.sqrt(6.0)
    s24 = math.sqrt(24.0)
    # exact calculus checks
    check(abs((6 / s12 + s12 / 2) - s12) < 1e-14, "baseline optimum")
    check(abs((6 / s24 + s24 / 4) - s6) < 1e-14, "improved optimum")
    check(10 / s24 < s6, "outer inactive at alpha=sqrt24")
    check(abs(10 / s12 - 5 / math.sqrt(3)) < 1e-14, "baseline outer")
    print(f"Optimization: baseline min sqrt12={s12:.9f} at alpha=sqrt12; "
          f"improved min sqrt6={s6:.9f} at alpha=sqrt24={s24:.9f}; "
          f"outer 10/sqrt24={10/s24:.9f} < sqrt6 (slack {s6-10/s24:.9f})")

    print("\nFinite parameter checks (d chosen by c=24; c=12 baseline for comparison):")
    for n in (256, 259, 4099, 16384, 10 ** 6):
        b = zhang_params(n, 12)
        m = zhang_params(n, 24)
        for tag, z in (("d12", b), ("d24", m)):
            gd = z['g'] * z['d']
            check(gd >= z['a'] and gd < z['a'] + z['d'], f"{tag} gd range n={n}")
            check(z['logY'] + 1e-9 >= n / z['d'], f"{tag} logY>=n/d n={n}")
            # h1 bound from coefficient bits <=(n-1)/2 and logY
            h1 = math.ceil(((n - 1) / 2.0) / z['logY'])
            check(h1 <= math.ceil(z['d'] / 2.0) + 1, f"{tag} h1<=d/2+O(1) n={n}")
            # outer/local finite normalized logs (own alpha)
            alpha = z['d'] / math.sqrt(n / z['L'])
            # Note: for c=24 alpha->sqrt24; finite d/a can exceed 1
        h1m = math.ceil(((n - 1) / 2.0) / m['logY'])
        Zbits = 2 * m['s']  # A_rad exponent
        print(f" n={n:7d}: L={m['L']:2d}, a={m['a']:6d}, d24={m['d']:5d}, "
              f"g={m['g']:2d}, gd={m['g']*m['d']:6d}, logY={m['logY']:9.4f}, "
              f"n/d={n/m['d']:9.4f}, h1_bound={h1m:4d} <= ceil(d/2)={math.ceil(m['d']/2)}")
        check(m['logB'] > n / m['a'] - 1e-12, "logB > n/a (B^a>2^n)")
        check(m['s'] == (n + 2 * m['a'] - 1) // (2 * m['a']), "A_rad exponent")
    # asymptotic ratios
    print("\nAsymptotic regimes (algebraic choices, double logs):")
    for exponent in (24, 32, 40, 64):
        n = 2 ** exponent
        L = exponent
        d = math.ceil(math.sqrt(24 * n / L))
        a = math.ceil(math.sqrt(n))
        g = (a + d - 1) // d
        alpha = d / math.sqrt(n / L)
        print(f" n=2^{exponent}: alpha=d/sqrt(n/log2n)={alpha:.6f}, d/a={d/a:.6f}, "
              f"g={g}, gd/a={g*d/a:.6f}")
    # alpha limit table
    print("Normalized objective table:")
    for alpha in (2.0, s12, s24, 6.0):
        base = max(10 / alpha, 6 / alpha + alpha / 2)
        imp = max(10 / alpha, 6 / alpha + alpha / 4)
        print(f"  alpha={alpha:.6f}: baseline={base:.6f}, improved={imp:.6f}")
        check(imp >= s6 - 1e-12, "improved objective >= sqrt6")
        check(base >= s12 - 1e-12, "baseline objective >= sqrt12")

    # d=ceil sqrt(24n/ceil log2 n): verify step function not violating concentration
    # coefficients bit bound tests on live curves and secp
    for nm, p, b, P, Q, N in J0_CASES:
        C = Curve(p, 0, b, 'j0')
        allpts = affine_points(p, 0, b)
        t = p + 1 - len(allpts) - 1
        A, B = cm_coeffs_j0(p, t, C.beta)
        n = 3 + math.ceil(math.log2(p))
        check(max(abs(A - 1), abs(B)) < 2 ** ((n - 1) / 2 + 1e-9),
              nm + " CM coefficient half-bit bound")
    print("CM coefficient bit bound max(|A-1|,|B|) < 2^{(n-1)/2}: verified on test curves and secp.")

    # Toy rerun
    here = os.path.dirname(os.path.abspath(__file__))
    toy = os.path.join(here, "glv_sqrt6_recheck_toy.py")
    if os.path.exists(toy):
        res = subprocess.run([sys.executable, toy], capture_output=True, text=True,
                             cwd=here, timeout=60)
        check(res.returncode == 0, "submitted toy exits 0")
        check("ALL TOY ASSERTIONS PASSED" in res.stdout, "submitted toy assertion marker")
        print("\nSubmitted toy rerun: exit 0, contains 'ALL TOY ASSERTIONS PASSED'.")
    else:
        print("\nSubmitted toy not found; rerun skipped.")

    # Inspect the toy rank-2 orientation defect
    p7 = 7
    beta7 = 2
    toy_pi = (-1, 2)
    toy_T = (-2, 2)
    actual_pi = (-3, -2)
    actual_T = (-4, -2)
    check((toy_pi[0] + toy_pi[1] * beta7) % 7 == 3, "toy pi differential 3")
    check((actual_pi[0] + actual_pi[1] * beta7) % 7 == 0, "actual pi differential 0")
    check((toy_T[0] + toy_T[1] * beta7) % 7 == 2, "toy T differential 2 !=0")
    check((actual_T[0] + actual_T[1] * beta7) % 7 == -1 % 7, "actual T differential -1")
    check(point_order((1, 3), 7, 0) == 6 and (7 - 1) % 6 == 0,
          "toy P order 6 divides p-1")
    check((-4 - 3 * 3) % 13 == 0, "toy rank-4 Frobenius orientation correct")
    check(actual_pi[0] ** 2 - actual_pi[0] * actual_pi[1] + actual_pi[1] ** 2 == 7,
          "actual pi norm 7")
    check(2 * actual_pi[0] - actual_pi[1] == -4, "actual pi trace -4")
    print("\nToy rank-2 defect: E/F7 beta=2, submitted toy uses pi=(-1,2), but "
          "A+B*beta=3 !=0 mod7.")
    print("  Actual F7-Frobenius is pi=(-3,-2) (differential 0); toy T=(-2,2)=V-1 "
          "has differential 2.")
    print("  Toy P=(1,3) has order 6; 6 | (p-1), so V-1 also annihilates P,phi(P), "
          "and the gate checks remain algebraically valid for a separable annihilator.")
    print("  Toy rank-4 orientation pi=(-4,-3) at p=13,beta=3 IS the actual Frobenius "
          "(-4-9=-13=0).")

    # Toy rank4 selected 10 vs exhaustive found in Part 2
    print("Toy rank-4 tested only 10 selected vectors; Part 2 exhaustively tests "
          "625 vectors per each of 7 curves (81 for reversed-chain checks) with 0 failures.")


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    print("INDEPENDENT ADVERSARIAL AUDIT OF GLV_SQRT6_RECHECK.md")
    print("Standard-library finite-field checks; no existing files modified.")
    part1_cm()
    part2_nets()
    part3_cost_and_toy()
    section("FINAL AUDIT CHECK SUMMARY")
    print(f"Assertions passed: {PASS}; failed: {FAIL}; elapsed {time.time()-T0:.2f}s")
    print("Core j=0 / j=1728 CM matrix-gate support and Ward chain: VERIFIED.")
    print("Corrections required in write-up: (i) orient by differential A+B*beta=0 mod p, "
          "not a single point test in general;")
    print("(ii) fix toy rank-2 Frobenius label; (iii) use scalar Zhang index (x,0,-1,0) "
          "rather than unproved 2-coordinate isolation;")
    print("(iv) state admissibility/nonzero fixed bases and restrict general fixed-CM "
          "extension to conditional;")
    print("final asymptotic bound sqrt(6) follows only through intervals <=d/2+O(1), "
          "with all h0=O(d), Y-powers, K,N, Y^4 frequencies and D* factors unchanged.")
    if FAIL:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
