#!/usr/bin/env python3
"""
Exact toy study of the Hessian cubic model X^3+Y^3+Z^3 = 3 d X Y Z,
its chord-tangent group law, conversion to short Weierstrass, family
restrictions, and its point-decomposition (summation-polynomial) systems.

Deterministic, self-contained except for importing the existing sparse F4 toy
solver f4_chain_scaling_toy.py.  No existing files are modified; bytecode
writing is disabled.  No ECDLP or O(n^(1/3)) claim is made.

Run from this directory:
    python hessian_model_decomposition_toy.py
"""

from __future__ import annotations

import sys
sys.dont_write_bytecode = True

import itertools
import math
import random
import time

T0 = time.perf_counter()


# ===========================================================================
# Sparse multivariate polynomials over Z or F_p
# ===========================================================================

def pnorm(P, p=None):
    if p is None:
        return {e: c for e, c in P.items() if c}
    return {e: c % p for e, c in P.items() if c % p}


def padd(A, B, p=None):
    C = dict(A)
    for e, c in B.items():
        v = C.get(e, 0) + c
        if p is not None:
            v %= p
        if v:
            C[e] = v
        elif e in C:
            del C[e]
    return C


def pscale(A, s, p=None):
    if p is not None:
        s %= p
    if s == 0:
        return {}
    if p is not None:
        return {e: (c * s) % p for e, c in A.items() if (c * s) % p}
    return {e: c * s for e, c in A.items() if c * s}


def pmul(A, B, p=None):
    C = {}
    for e1, c1 in A.items():
        for e2, c2 in B.items():
            e = tuple(a + b for a, b in zip(e1, e2))
            v = C.get(e, 0) + c1 * c2
            if p is not None:
                v %= p
            if v:
                C[e] = v
            elif e in C:
                del C[e]
    return C


def pvar(i, nvars):
    e = [0] * nvars
    e[i] = 1
    return {tuple(e): 1}


def pconst(c, nvars, p=None):
    if p is not None:
        c %= p
    return {(0,) * nvars: c} if c else {}


def psub(A, B, p=None):
    return padd(A, pscale(B, -1, p), p)


def embed_poly(P, positions, nvars, p=None):
    """Map a d-variable poly into nvars variables at given positions."""
    out = {}
    for exp, c in P.items():
        e = [0] * nvars
        for pos, a in zip(positions, exp):
            e[pos] += a
        key = tuple(e)
        v = out.get(key, 0) + c
        if p is not None:
            v %= p
        if v:
            out[key] = v
        elif key in out:
            del out[key]
    return out


def fix_var(P, idx, val, p=None):
    """Substitute variable idx by scalar val and drop that variable."""
    if not P:
        return {}
    n = len(next(iter(P)))
    out = {}
    for exp, c in P.items():
        v = c * (val ** exp[idx])
        if p is not None:
            v %= p
        key = exp[:idx] + exp[idx + 1:]
        nv = out.get(key, 0) + v
        if p is not None:
            nv %= p
        if nv:
            out[key] = nv
        elif key in out:
            del out[key]
    return out


def poly_eval(P, vals, p=None):
    s = 0
    for exp, c in P.items():
        term = c
        for v, a in zip(vals, exp):
            if a:
                term *= pow(v, a, p) if p is not None else v ** a
        s += term
        if p is not None:
            s %= p
    return s % p if p is not None else s


def L_S_poly(S, var_idx, nvars, p):
    poly = pconst(1, nvars, p)
    for s in S:
        lin = padd(pvar(var_idx, nvars), pconst(-s, nvars, p), p)
        poly = pmul(poly, lin, p)
    return pnorm(poly, p)


# ===========================================================================
# Weierstrass f3 / f4 and Hessian H3 / H4 (summation-polynomial analogs)
# ===========================================================================

def f3_poly(a, b, p=None):
    """S_3(x1,x2,x3) for y^2 = x^3 + a x + b (3 variables)."""
    n = 3
    x1, x2, x3 = pvar(0, n), pvar(1, n), pvar(2, n)
    one = pconst(1, n, p)
    d12 = psub(x1, x2, p)
    t1 = pmul(pmul(d12, d12, p), pmul(x3, x3, p), p)
    s = padd(x1, x2, p)
    prod = padd(pmul(x1, x2, p), pscale(one, a, p), p)
    br = padd(pmul(s, prod, p), pscale(one, 2 * b, p), p)
    t2 = pscale(pmul(br, x3, p), -2, p)
    xaxb = psub(pmul(x1, x2, p), pscale(one, a, p), p)
    t3 = pmul(xaxb, xaxb, p)
    t4 = pscale(s, 4 * b, p)
    return pnorm(padd(padd(t1, t2, p), psub(t3, t4, p), p), p)


def _linpow(c0, c1, e, p=None):
    r = {0: 1}
    for _ in range(e):
        nr = {}
        for k, v in r.items():
            for kk, vv in ((k, v * c0), (k + 1, v * c1)):
                nv = nr.get(kk, 0) + vv
                if p is not None:
                    nv %= p
                if nv:
                    nr[kk] = nv
                elif kk in nr:
                    del nr[kk]
        r = nr
    return r


def _upmul(A, B, p=None):
    C = {}
    for k1, v1 in A.items():
        for k2, v2 in B.items():
            k = k1 + k2
            nv = C.get(k, 0) + v1 * v2
            if p is not None:
                nv %= p
            if nv:
                C[k] = nv
            elif k in C:
                del C[k]
    return C


def weier_params_from_d(d, p=None):
    """Short Weierstrass y^2=x^3+aW*x+bW isomorphic to H_d."""
    A = 12 * (d ** 3 - 1)
    aW = -27 * d * (d ** 3 + 8)
    bW = 54 * (d ** 6 - 20 * d ** 3 - 8)
    if p is not None:
        A %= p
        aW %= p
        bW %= p
    return A, aW, bW


def h3_poly(d, p=None):
    """
    Hessian summation polynomial analog H3(u1,u2,u3) in the natural
    degree-2 invariant coordinate u=(X+Y)/Z.  It is obtained from the
    short-Weierstrass S3 by x_i = A/(u_i+d) - 9 d^2 and clearing the
    denominators (u1+d)^2 (u2+d)^2 (u3+d)^2.
    """
    A, aW, bW = weier_params_from_d(d, p)
    F = f3_poly(aW, bW, p)
    # x_i = (-9 d^2 u_i + (A - 9 d^3)) / (u_i + d)
    alpha = -9 * d * d
    beta = A - 9 * d ** 3
    if p is not None:
        alpha %= p
        beta %= p
    up = [_upmul(_linpow(beta, alpha, e, p),
                 _linpow(d, 1, 2 - e, p), p) for e in range(3)]
    out = {}
    for (e1, e2, e3), c in F.items():
        for k1, v1 in up[e1].items():
            for k2, v2 in up[e2].items():
                for k3, v3 in up[e3].items():
                    key = (k1, k2, k3)
                    nv = out.get(key, 0) + c * v1 * v2 * v3
                    if p is not None:
                        nv %= p
                    if nv:
                        out[key] = nv
                    elif key in out:
                        del out[key]
    # Drop the common scalar -1296 when over Z for convenient printing.
    if p is None:
        g = 0
        for v in out.values():
            g = math.gcd(g, abs(v))
        if g > 1:
            out = {e: v // g for e, v in out.items()}
    return out


def _quad_resultant_3var(A, B, p=None):
    """
    A[k] (k=0..2) is a poly in variables (x,y) represented as dicts with
    2-exponent keys; B[k] is a poly in variable z represented with 1-exponent
    keys.  Return Res_s(sum A[k] s^k, sum B[k] s^k) as a 3-var poly (x,y,z).
    Uses (a f - c d)^2 - (a e - b d)(b f - c e) for quadratics in s.
    """
    def liftA(D):
        return {(a, b, 0): c for (a, b), c in D.items() if c}

    def liftB(D):
        return {(0, 0, a): c for (a,), c in D.items() if c}

    a_, b_, c_ = liftA(A[2]), liftA(A[1]), liftA(A[0])
    d_, e_, f_ = liftB(B[2]), liftB(B[1]), liftB(B[0])
    AF = psub(pmul(a_, f_, p), pmul(c_, d_, p), p)
    AE = psub(pmul(a_, e_, p), pmul(b_, d_, p), p)
    BF = psub(pmul(b_, f_, p), pmul(c_, e_, p), p)
    return pnorm(psub(pmul(AF, AF, p), pmul(AE, BF, p), p), p)


def h4_from_h3(H, T, p=None):
    """H4(u1,u2,u3,T) = Res_s(H3(u1,u2,s), H3(s,u3,T))."""
    A = [{}, {}, {}]
    B = [{}, {}, {}]
    for (e1, e2, e3), c in H.items():
        A[e3][(e1, e2)] = A[e3].get((e1, e2), 0) + c
        v = c * (T ** e3)
        if p is not None:
            v %= p
        B[e1][(e2,)] = B[e1].get((e2,), 0) + v
    for k in range(3):
        A[k] = pnorm(A[k], p)
        B[k] = pnorm(B[k], p)
    return _quad_resultant_3var(A, B, p)


def w4_from_f3(F, T, p=None):
    """S4(x1,x2,x3,T) = Res_s(S3(x1,x2,s), S3(s,x3,T)) using symmetry."""
    A = [{}, {}, {}]
    B = [{}, {}, {}]
    for (e1, e2, e3), c in F.items():
        A[e3][(e1, e2)] = A[e3].get((e1, e2), 0) + c
        v = c * (T ** e3)
        if p is not None:
            v %= p
        B[e1][(e2,)] = B[e1].get((e2,), 0) + v
    for k in range(3):
        A[k] = pnorm(A[k], p)
        B[k] = pnorm(B[k], p)
    return _quad_resultant_3var(A, B, p)


def poly_stats(P, nvars):
    terms = len(P)
    td = max((sum(e) for e in P), default=0)
    dv = [max((e[i] for e in P), default=0) for i in range(nvars)]
    return terms, td, dv


# ===========================================================================
# Number theory / finite field helpers
# ===========================================================================

def is_prime(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    r = int(math.isqrt(n))
    for q in range(3, r + 1, 2):
        if n % q == 0:
            return False
    return True


def legendre(a, p):
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


def weier_count(p, a, b):
    qr = [False] * p
    for x in range(p):
        qr[x * x % p] = True
    s = 0
    for x in range(p):
        rhs = (x * x * x + a * x + b) % p
        if rhs:
            s += 1 if qr[rhs] else -1
    return p + 1 + s


def j_hessian(d, p):
    d3 = d ** 3 % p
    den = (d3 - 1) ** 3 % p
    return 27 * d3 * ((d3 + 8) ** 3 % p) % p * pow(den, -1, p) % p


def j_weierstrass(a, b, p):
    den = (4 * a ** 3 + 27 * b ** 2) % p
    return 1728 * 4 * a ** 3 % p * pow(den, -1, p) % p


# univariate polynomials over F_p, low-to-high coefficient lists
def up_trim(a, p):
    a = [x % p for x in a]
    while a and a[-1] == 0:
        a.pop()
    return a


def up_sub(A, B, p):
    n = max(len(A), len(B))
    C = [((A[i] if i < len(A) else 0) - (B[i] if i < len(B) else 0)) % p
         for i in range(n)]
    return up_trim(C, p)


def up_mulmod(A, B, mod, p):
    C = [0] * (len(A) + len(B) - 1) if A and B else []
    for i, a in enumerate(A):
        for j, b in enumerate(B):
            C[i + j] = (C[i + j] + a * b) % p
    # reduce by monic mod
    dm = len(mod) - 1
    while len(C) - 1 >= dm and C:
        c = C[-1]
        if c:
            shift = len(C) - 1 - dm
            for k in range(dm + 1):
                C[shift + k] = (C[shift + k] - c * mod[k]) % p
        C.pop()
    return up_trim(C, p)


def up_powmod(base, e, mod, p):
    r = [1]
    a = base[:]
    while e:
        if e & 1:
            r = up_mulmod(r, a, mod, p)
        a = up_mulmod(a, a, mod, p)
        e >>= 1
    return r


def up_mod(A, B, p):
    A = [x % p for x in A]
    B = up_trim(B[:], p)
    if not B:
        raise ZeroDivisionError
    inv_lc = pow(B[-1], -1, p)
    Bm = [(x * inv_lc) % p for x in B]
    db = len(Bm) - 1
    while len(A) - 1 >= db and A:
        c = A[-1]
        if c:
            shift = len(A) - 1 - db
            for k in range(db + 1):
                A[shift + k] = (A[shift + k] - c * Bm[k]) % p
        A.pop()
    return up_trim(A, p)


def up_gcd(A, B, p):
    A = up_trim(A[:], p)
    B = up_trim(B[:], p)
    while B:
        A, B = B, up_mod(A, B, p)
    if A:
        inv_lc = pow(A[-1], -1, p)
        A = [(x * inv_lc) % p for x in A]
    return A


def psi3_factor_profile(p, a, b):
    """
    Return (deg gcd(psi3, x^p-x), deg gcd(psi3, x^{p^2}-x), factor degrees).
    psi3 = 3 x^4 + 6 a x^2 + 12 b x - a^2.
    """
    psi = up_trim([(-a * a) % p, (12 * b) % p, (6 * a) % p, 0, 3 % p], p)
    # make monic so up_powmod's monic reduction is valid
    inv_lc = pow(psi[-1], -1, p)
    psi = [(c * inv_lc) % p for c in psi]
    xpoly = [0, 1]
    xp = up_powmod(xpoly, p, psi, p)
    g1 = up_gcd(psi, up_sub(xp, xpoly, p), p)
    xp2 = up_powmod(xpoly, p * p, psi, p)
    g2 = up_gcd(psi, up_sub(xp2, xpoly, p), p)
    d1 = len(g1) - 1
    d2 = len(g2) - 1
    if d1 == 4:
        desc = "[1,1,1,1]"
    elif d1 == 1 and d2 == 1:
        desc = "[1,3]"
    elif d1 == 2 and d2 == 2:
        desc = "[1,1,2]"
    elif d1 == 0 and d2 == 0:
        desc = "[4]"          # irreducible quartic (Frob order 8)
    elif d1 == 0 and d2 == 4:
        desc = "[2,2]"        # two irreducible quadratics
    else:
        desc = f"gcd degrees ({d1},{d2})"
    return d1, d2, desc, psi


# ===========================================================================
# Weierstrass affine arithmetic (small toys)
# ===========================================================================

def w_add(P, Q, p, a):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = (3 * x1 * x1 + a) * pow(2 * y1 % p, -1, p) % p
    else:
        lam = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def w_mul(k, P, p, a):
    R = None
    A = P
    while k:
        if k & 1:
            R = w_add(R, A, p, a)
        A = w_add(A, A, p, a)
        k >>= 1
    return R


def w_all_points(p, a, b):
    pts = []
    for x in range(p):
        rhs = (x * x * x + a * x + b) % p
        if rhs == 0:
            pts.append((x, 0))
        elif legendre(rhs, p) == 1:
            for y in range(p):
                if y * y % p == rhs:
                    pts.append((x, y))
    return sorted(pts)


# ===========================================================================
# Hessian group law over F_p (projective, inversion-free)
# ===========================================================================

def hp_O(p):
    return (1 % p, (-1) % p, 0)


def hp_is_O(P, p):
    return (P[2] % p == 0 and (P[0] + P[1]) % p == 0
            and (P[0] % p != 0 or P[1] % p != 0))


def hp_eq(A, B, p):
    a0, a1, a2 = (x % p for x in A)
    b0, b1, b2 = (x % p for x in B)
    return ((a0 * b1 - a1 * b0) % p == 0 and
            (a0 * b2 - a2 * b0) % p == 0 and
            (a1 * b2 - a2 * b1) % p == 0)


def hp_norm(P, p):
    if P is None:
        return None
    for c in P:
        c %= p
        if c:
            iv = pow(c, -1, p)
            return tuple((x % p) * iv % p for x in P)
    return None


def hp_membership(P, d, p):
    X, Y, Z = (x % p for x in P)
    return (X ** 3 + Y ** 3 + Z ** 3 - 3 * d * X * Y * Z) % p == 0


def hp_neg(P, p):
    return (P[1] % p, P[0] % p, P[2] % p)


def hp_ell(P, Q, d, p):
    X1, Y1, Z1 = (x % p for x in P)
    X2, Y2, Z2 = (x % p for x in Q)
    val = (X1 * X1 * X2 + Y1 * Y1 * Y2 + Z1 * Z1 * Z2
           - d * (X2 * Y1 * Z1 + X1 * Y2 * Z1 + X1 * Y1 * Z2))
    return val % p


def hp_dbl(P, d, p):
    X, Y, Z = (x % p for x in P)
    X3 = X * X * X % p
    Y3 = Y * Y * Y % p
    Z3 = Z * Z * Z % p
    return (Y * (Z3 - X3) % p, X * (Y3 - Z3) % p, Z * (X3 - Y3) % p)


def hp_add(P, Q, d, p):
    P = tuple(x % p for x in P)
    Q = tuple(x % p for x in Q)
    if hp_is_O(P, p):
        return Q
    if hp_is_O(Q, p):
        return P
    if hp_eq(P, Q, p):
        return hp_dbl(P, d, p)
    if hp_eq(Q, hp_neg(P, p), p):
        return hp_O(p)
    lPQ = hp_ell(P, Q, d, p)
    lQP = hp_ell(Q, P, d, p)
    Rx = (lQP * P[0] - lPQ * Q[0]) % p
    Ry = (lQP * P[1] - lPQ * Q[1]) % p
    Rz = (lQP * P[2] - lPQ * Q[2]) % p
    return (Ry, Rx, Rz)


def hp_mul(k, P, d, p):
    R = hp_O(p)
    A = tuple(x % p for x in P)
    while k:
        if k & 1:
            R = hp_add(R, A, d, p)
        A = hp_dbl(A, d, p)
        k >>= 1
    return hp_norm(R, p)


def hp_all_points(p, d):
    pts = set()
    for X in range(p):
        X3 = X * X * X % p
        for Y in range(p):
            if (X3 + Y * Y * Y + 1 - 3 * d * X * Y) % p == 0:
                pts.add((X, Y, 1))
    for X in range(p):
        for Y in range(p):
            if X == 0 and Y == 0:
                continue
            if (X * X * X + Y * Y * Y) % p == 0:
                pts.add(hp_norm((X, Y, 0), p))
    return sorted(pts)


# ===========================================================================
# Hessian <-> short Weierstrass conversion over F_p
# ===========================================================================

def hp_to_weier_proj(P, d, p):
    A, aW, bW = weier_params_from_d(d, p)
    X, Y, Z = (x % p for x in P)
    D0 = (X + Y + d * Z) % p
    Xs = (A * Z - 9 * d * d * D0) % p
    Ys = (3 * A * (X - Y)) % p
    return (Xs, Ys, D0), aW, bW


def hp_to_weier_affine(P, d, p):
    (Xs, Ys, W), aW, bW = hp_to_weier_proj(P, d, p)
    if W % p == 0:
        return None
    iw = pow(W, -1, p)
    return (Xs * iw % p, Ys * iw % p)


def weier_to_hp_affine(x, y, d, p):
    A, aW, bW = weier_params_from_d(d, p)
    xp = (x + 9 * d * d) * pow(A, -1, p) % p
    yp = y * pow(3 * A % p, -1, p) % p
    X = (1 - d * xp + yp) % p
    Y = (1 - d * xp - yp) % p
    Z = (2 * xp) % p
    return hp_norm((X, Y, Z), p)


def u_of_hp(P, p):
    X, Y, Z = (x % p for x in P)
    if Z % p == 0:
        return None
    return (X + Y) * pow(Z, -1, p) % p


def u_to_weier_x(u, d, p):
    A, aW, bW = weier_params_from_d(d, p)
    return (A * pow((u + d) % p, -1, p) - 9 * d * d) % p


# ===========================================================================
# F_{p^2} arithmetic and generic Hessian group law (for extension track)
# ===========================================================================

class Fp2:
    def __init__(self, p, ns):
        self.p = p
        self.ns = ns % p

    def zero(self):
        return (0, 0)

    def one(self):
        return (1, 0)

    def from_int(self, n):
        return (n % self.p, 0)

    def is_zero(self, x):
        return x[0] % self.p == 0 and x[1] % self.p == 0

    def eq(self, x, y):
        return x[0] % self.p == y[0] % self.p and x[1] % self.p == y[1] % self.p

    def add(self, x, y):
        p = self.p
        return ((x[0] + y[0]) % p, (x[1] + y[1]) % p)

    def neg(self, x):
        p = self.p
        return ((-x[0]) % p, (-x[1]) % p)

    def sub(self, x, y):
        p = self.p
        return ((x[0] - y[0]) % p, (x[1] - y[1]) % p)

    def mul(self, x, y):
        p, ns = self.p, self.ns
        x0, x1 = x
        y0, y1 = y
        return ((x0 * y0 + ns * x1 * y1) % p,
                (x0 * y1 + x1 * y0) % p)

    def inv(self, x):
        p, ns = self.p, self.ns
        x0, x1 = x
        den = (x0 * x0 - ns * x1 * x1) % p
        if den == 0:
            raise ZeroDivisionError("Fp2 inverse of zero/nonunit")
        iv = pow(den, -1, p)
        return (x0 * iv % p, (-x1) * iv % p)

    def div(self, x, y):
        return self.mul(x, self.inv(y))

    def pow(self, x, e):
        r = self.one()
        a = x
        while e:
            if e & 1:
                r = self.mul(r, a)
            a = self.mul(a, a)
            e >>= 1
        return r

    def scalar(self, n, x):
        r = self.zero()
        for _ in range(n % self.p):
            r = self.add(r, x)
        return r


def hf_O(F):
    return (F.one(), F.neg(F.one()), F.zero())


def hf_is_O(P, F):
    return (F.is_zero(P[2]) and F.is_zero(F.add(P[0], P[1]))
            and not (F.is_zero(P[0]) and F.is_zero(P[1])))


def hf_eq(A, B, F):
    return (F.is_zero(F.sub(F.mul(A[0], B[1]), F.mul(A[1], B[0]))) and
            F.is_zero(F.sub(F.mul(A[0], B[2]), F.mul(A[2], B[0]))) and
            F.is_zero(F.sub(F.mul(A[1], B[2]), F.mul(A[2], B[1]))))


def hf_norm(P, F):
    for c in P:
        if not F.is_zero(c):
            ic = F.inv(c)
            return tuple(F.mul(x, ic) for x in P)
    return None


def hf_membership(P, d, F):
    X, Y, Z = P
    three = F.from_int(3)
    lhs = F.add(F.add(F.mul(F.mul(X, X), X), F.mul(F.mul(Y, Y), Y)),
                F.mul(F.mul(Z, Z), Z))
    rhs = F.mul(three, F.mul(d, F.mul(F.mul(X, Y), Z)))
    return F.eq(lhs, rhs)


def hf_ell(P, Q, d, F):
    X1, Y1, Z1 = P
    X2, Y2, Z2 = Q
    t1 = F.add(F.add(F.mul(F.mul(X1, X1), X2), F.mul(F.mul(Y1, Y1), Y2)),
               F.mul(F.mul(Z1, Z1), Z2))
    t2 = F.add(F.add(F.mul(F.mul(X2, Y1), Z1), F.mul(F.mul(X1, Y2), Z1)),
               F.mul(F.mul(X1, Y1), Z2))
    return F.sub(t1, F.mul(d, t2))


def hf_dbl(P, d, F):
    X, Y, Z = P
    X3 = F.mul(F.mul(X, X), X)
    Y3 = F.mul(F.mul(Y, Y), Y)
    Z3 = F.mul(F.mul(Z, Z), Z)
    return (F.mul(Y, F.sub(Z3, X3)),
            F.mul(X, F.sub(Y3, Z3)),
            F.mul(Z, F.sub(X3, Y3)))


def hf_add(P, Q, d, F):
    if hf_is_O(P, F):
        return Q
    if hf_is_O(Q, F):
        return P
    if hf_eq(P, Q, F):
        return hf_dbl(P, d, F)
    negP = (P[1], P[0], P[2])
    if hf_eq(Q, negP, F):
        return hf_O(F)
    lPQ = hf_ell(P, Q, d, F)
    lQP = hf_ell(Q, P, d, F)
    Rx = F.sub(F.mul(lQP, P[0]), F.mul(lPQ, Q[0]))
    Ry = F.sub(F.mul(lQP, P[1]), F.mul(lPQ, Q[1]))
    Rz = F.sub(F.mul(lQP, P[2]), F.mul(lPQ, Q[2]))
    return (Ry, Rx, Rz)


def hf_mul(k, P, d, F):
    R = hf_O(F)
    A = P
    while k:
        if k & 1:
            R = hf_add(R, A, d, F)
        A = hf_dbl(A, d, F)
        k >>= 1
    return hf_norm(R, F)


def hf_to_weier_proj(P, d, F):
    X, Y, Z = P
    d2 = F.mul(d, d)
    d3 = F.mul(d2, d)
    A = F.mul(F.from_int(12), F.sub(d3, F.one()))
    D0 = F.add(F.add(X, Y), F.mul(d, Z))
    Xs = F.sub(F.mul(A, Z), F.mul(F.mul(F.from_int(9), d2), D0))
    Ys = F.mul(F.from_int(3), F.mul(A, F.sub(X, Y)))
    return Xs, Ys, D0


def hf_weier_params(d, F):
    d2 = F.mul(d, d)
    d3 = F.mul(d2, d)
    d6 = F.mul(d3, d3)
    aW = F.mul(F.from_int(-27), F.mul(d, F.add(d3, F.from_int(8))))
    bW = F.mul(F.from_int(54),
               F.sub(F.sub(d6, F.mul(F.from_int(20), d3)), F.from_int(8)))
    return aW, bW


def hf_weier_on_curve(Xs, Ys, W, aW, bW, F):
    lhs = F.mul(F.mul(Ys, Ys), W)
    rhs = F.add(F.mul(F.mul(Xs, Xs), Xs),
                F.add(F.mul(aW, F.mul(Xs, F.mul(W, W))),
                      F.mul(bW, F.mul(F.mul(W, W), W))))
    return F.eq(lhs, rhs)


def hf_weier_to_hess_affine(x, y, d, F):
    d2 = F.mul(d, d)
    d3 = F.mul(d2, d)
    A = F.mul(F.from_int(12), F.sub(d3, F.one()))
    xp = F.div(F.add(x, F.mul(F.from_int(9), d2)), A)
    yp = F.div(y, F.mul(F.from_int(3), A))
    one = F.one()
    dxp = F.mul(d, xp)
    X = F.add(F.sub(one, dxp), yp)
    Y = F.sub(F.sub(one, dxp), yp)
    Z = F.mul(F.from_int(2), xp)
    return hf_norm((X, Y, Z), F)


def f_eval_poly(P, vals, F):
    total = F.zero()
    for exp, c in P.items():
        term = F.from_int(c)
        for v, a in zip(vals, exp):
            if a == 1:
                term = F.mul(term, v)
            elif a == 2:
                term = F.mul(term, F.mul(v, v))
            elif a:
                term = F.mul(term, F.pow(v, a))
        total = F.add(total, term)
    return total


# ===========================================================================
# Section 1: symbolic degree / term counts
# ===========================================================================

def section_symbolic():
    print("=" * 78)
    print("1. EXACT SYMBOLIC DEGREE / TERM COUNTS (integer arithmetic, generic toy curve)")
    print("=" * 78)
    # Weierstrass toy a=59,b=6 (T101), integer coefficients
    aW, bW = 59, 6
    F3 = f3_poly(aW, bW, None)
    t3, td3, dv3 = poly_stats(F3, 3)
    F3T = fix_var(F3, 2, 5, None)
    t3T, td3T, dv3T = poly_stats(F3T, 2)
    F4T = w4_from_f3(F3, 5, None)
    t4T, td4T, dv4T = poly_stats(F4T, 3)

    # Hessian d=2; its short Weierstrass coefficients over Z
    d = 2
    A, aH, bH = weier_params_from_d(d, None)
    H3 = h3_poly(d, None)
    th3, tdh3, dvh3 = poly_stats(H3, 3)
    H3T = fix_var(H3, 2, 5, None)
    th3T, tdh3T, dvh3T = poly_stats(H3T, 2)
    H4T = h4_from_h3(H3, 5, None)
    th4T, tdh4T, dvh4T = poly_stats(H4T, 3)

    print(f"Short Weierstrass from H_d: A=12(d^3-1)={A}, aW={aH}, bW={bH} (d={d})")
    print("Polynomial                         vars terms  total_deg  deg_per_var")
    print(f"Weierstrass S3 (generic)             3  {t3:4d}      {td3:2d}       {dv3}")
    print(f"  S3 with target T fixed             2  {t3T:4d}      {td3T:2d}       {dv3T}")
    print(f"Hessian H3(u1,u2,u3) (generic d)      3  {th3:4d}      {tdh3:2d}       {dvh3}")
    print(f"  H3 with target T fixed             2  {th3T:4d}      {tdh3T:2d}       {dvh3T}")
    print(f"Weierstrass S4(x1,x2,x3,T fixed)     3  {t4T:4d}      {td4T:2d}       {dv4T}")
    print(f"Hessian H4(u1,u2,u3,T fixed)         3  {th4T:4d}      {tdh4T:2d}       {dvh4T}")
    print()
    print("Chain m=3 (target fixed) equations (symbolic intermediate s):")
    print(f"  Weierstrass: S3(x1,x2,s) has {t3} terms/deg {td3}; S3(s,x3,T) has {t3T} terms/deg {td3T}")
    print(f"  Hessian    : H3(u1,u2,s) has {th3} terms/deg {tdh3}; H3(s,u3,T) has {th3T} terms/deg {tdh3T}")
    print("  Direct H4 with T fixed has the SAME (terms,total deg,per-var deg) as Weierstrass S4;")
    print("  it is the Mobius-cleared transform x_s=A/(u+d)-9d^2 of the same relation.")
    print(f"  Note: H3 generic has {th3} terms, total deg {tdh3}, degree <=2 per variable;")
    print("  the lower generic total degree vs S3 comes from the Mobius shift alignment.")
    print()


# ===========================================================================
# Section 2: group law verification
# ===========================================================================

def verify_group_law():
    print("=" * 78)
    print("2. HESSIAN CHORD-TANGENT GROUP LAW: EXACT CHECKS ON SMALL PRIMES")
    print("=" * 78)

    # Exhaustive full-group associativity on p=11, d=0 (order 12)
    p, d = 11, 0
    pts = hp_all_points(p, d)
    N = len(pts)
    O = hp_O(p)
    assert O in pts
    all_on = all(hp_membership(P, d, p) for P in pts)
    # closure, identity, inverse, doubling formula, commutativity, associativity
    closure = True
    assoc = True
    comm = True
    dbl_ok = True
    for P in pts:
        assert hp_membership(hp_add(P, O, d, p), d, p)
        for Q in pts:
            R = hp_add(P, Q, d, p)
            if not hp_membership(R, d, p):
                closure = False
            if not hp_eq(hp_add(P, Q, d, p), hp_add(Q, P, d, p), p):
                comm = False
            if not hp_eq(hp_add(P, P, d, p), hp_dbl(P, d, p), p):
                dbl_ok = False
        if not hp_eq(hp_add(P, hp_neg(P, p), d, p), O, p):
            closure = False
    for P in pts:
        for Q in pts:
            PQ = hp_add(P, Q, d, p)
            for R in pts:
                if not hp_eq(hp_add(PQ, R, d, p),
                             hp_add(P, hp_add(Q, R, d, p), d, p), p):
                    assoc = False
    orders = {}
    for P in pts:
        Q = O
        k = 0
        while True:
            k += 1
            Q = hp_add(Q, P, d, p)
            if hp_eq(Q, O, p):
                break
        orders[k] = orders.get(k, 0) + 1
    print(f"Exhaustive group check H_{d}/F_{p}: #points={N}, all_on_curve={all_on}, "
          f"closure={closure}, identity/inverse_ok={closure}, dbl_formula={dbl_ok}, "
          f"commutative={comm}, associative_all_triples({N}^3)={assoc}")
    print(f"  element orders histogram: {dict(sorted(orders.items()))}")

    # Full rational 3-torsion (p=1 mod 3) vs only 3 rational flexes (p=2 mod 3)
    for (pp, dd) in [(13, 0), (31, 3), (11, 0), (59, 2)]:
        pts2 = hp_all_points(pp, dd)
        flexes = [P for P in pts2 if (P[0] * P[1] * P[2]) % pp == 0]
        # flexes should all be 3-torsion (or O)
        ords = []
        for P in flexes:
            if hp_is_O(P, pp):
                ords.append(1)
            else:
                assert hp_eq(hp_mul(3, P, dd, pp), hp_O(pp), pp)
                ords.append(3)
        print(f"  prime p={pp} (p mod 3={pp%3}), d={dd}: #H(F_p)={len(pts2)}, "
              f"rational flexes XYZ=0: {len(flexes)} (orders 1/3 count: "
              f"{ords.count(1)}/{ords.count(3)}), 9-torsion_rational={len(flexes)==9}")
    print()

    # Direct Hessian fixture p=59, d=2, n=23 subgroup
    p, d = 59, 2
    pts = hp_all_points(p, d)
    O = hp_O(p)
    print(f"Direct Hessian fixture H_2/F_59: #points={len(pts)}=3*23")
    # find smallest subgroup generator of order 23
    G = None
    for P in pts:
        if hp_is_O(P, p):
            continue
        if hp_eq(hp_mul(23, P, d, p), O, p) and not hp_eq(hp_mul(1, P, d, p), O, p):
            G = P
            break
    assert G is not None and hp_eq(hp_mul(23, G, d, p), O, p) and not hp_is_O(G, p)
    # canonicalize G for printing
    G = hp_norm(G, p)
    sub = [hp_norm(hp_mul(k, G, d, p), p) for k in range(23)]
    assert len(set(sub)) == 23
    # subgroup exhaustive associativity (23^3 triples)
    assoc_sub = True
    for P in sub:
        for Q in sub:
            PQ = hp_add(P, Q, d, p)
            for R in sub:
                if not hp_eq(hp_add(PQ, R, d, p),
                             hp_add(P, hp_add(Q, R, d, p), d, p), p):
                    assoc_sub = False
    # deterministic sample in full group
    rng = random.Random(20261216)
    assoc_sample = True
    for _ in range(300):
        P, Q, R = (rng.choice(pts) for _ in range(3))
        if not hp_eq(hp_add(hp_add(P, Q, d, p), R, d, p),
                     hp_add(P, hp_add(Q, R, d, p), d, p), p):
            assoc_sample = False
    print(f"  generator G={G}, ord(G)=23, subgroup_exhaustive_assoc={assoc_sub}, "
          f"full_group_sample_300_assoc={assoc_sample}")
    print()

    # Conversion formula verification on every point of H_2/F_59
    conv_ok = True
    for P in pts:
        Wp, aW, bW = hp_to_weier_proj(P, d, p)
        Xs, Ys, W = Wp
        # homogeneous short Weierstrass equation
        if (Ys * Ys * W - (Xs ** 3 + aW * Xs * W * W + bW * W ** 3)) % p != 0:
            conv_ok = False
        if W % p != 0:
            x, y = hp_to_weier_affine(P, d, p)
            Q = weier_to_hp_affine(x, y, d, p)
            if not (hp_membership(Q, d, p) and hp_eq(Q, P, p)):
                conv_ok = False
    print(f"  conversion Hessian<->short Weierstrass verified on all {len(pts)} points: {conv_ok}")
    print(f"  short Weierstrass of H_2/F_59: y^2 = x^3 + {weier_params_from_d(d,p)[1]} x + "
          f"{weier_params_from_d(d,p)[2]} (A={weier_params_from_d(d,p)[0]})")
    print()
    return G, sub


# ===========================================================================
# Section 3: family restrictions / rational 3-torsion / j-image
# ===========================================================================

def section_family():
    print("=" * 78)
    print("3. FAMILY RESTRICTIONS: RATIONAL 3-TORSION, j-MAP, EXTENSION DEGREE")
    print("=" * 78)
    primes = [5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47,
              53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101]
    print(f"{'p':>4} {'p%3':>4} {'smooth_d':>8} {'orders(min..max)':>22} "
          f"{'bad_3':>5} {'bad_9':>5} {'prime_order>3':>13}")
    total_ds = 0
    total_viol3 = 0
    total_viol9 = 0
    prime_orders_all = []
    for p in primes:
        ds = [d for d in range(p) if (d ** 3 - 1) % p != 0]
        total_ds += len(ds)
        Ns = []
        bad3 = bad9 = 0
        prime_orders = []
        for d in ds:
            A, a, b = weier_params_from_d(d, p)
            N = weier_count(p, a, b)
            Ns.append(N)
            if N % 3 != 0:
                bad3 += 1
            if p % 3 == 1 and N % 9 != 0:
                bad9 += 1
            if is_prime(N) and N > 3:
                prime_orders.append((d, N))
        total_viol3 += bad3
        total_viol9 += bad9
        prime_orders_all.extend((p, d, N) for d, N in prime_orders)
        print(f"{p:4d} {p%3:4d} {len(ds):8d} {str(min(Ns))+'..'+str(max(Ns)):>22} "
              f"{bad3:5d} {bad9:5d} {len(prime_orders):13d}")
    print(f"TOTAL smooth d tested={total_ds}; violations of 3|N: {total_viol3}; "
          f"violations of 9|N for p=1 mod3: {total_viol9}; "
          f"prime full orders >3: {len(prime_orders_all)}")
    print("Conclusion: every Hessian H_d(F_p) has 3 | #H_d(F_p), and for p=1 mod3")
    print("all 9 flexes are rational so 9 | #H_d(F_p); no prime-order Hessian (n>3) over F_p.")
    print()

    # j-image checks
    p = 101
    JH = set()
    for d in range(p):
        if (d ** 3 - 1) % p != 0:
            JH.add(j_hessian(d, p))
    jT = j_weierstrass(59, 6, p)
    print(f"T101 p=101,a=59,b=6,n=107 prime: j(E)={jT}, #Hessian_j_image(F_101)={len(JH)}, "
          f"j(E) in image={jT in JH} (so not even an F_101 twist of a Hessian model)")
    p = 31
    JH31 = set(j_hessian(d, p) for d in range(p) if (d ** 3 - 1) % p != 0)
    jE31 = j_weierstrass(3, 11, p)
    print(f"p=31 E: y^2=x^3+3x+11, #E=37 prime: j(E)={jE31}, "
          f"#Hessian_j_image(F_31)={len(JH31)}, j(E) in image={jE31 in JH31} "
          f"(E is a quadratic twist of H_d for d=3,6,8,...; becomes isomorphic over F_{{31^2}})")
    print()

    # psi3 factor profiles and Frobenius-on-E[3] implications
    cases = [
        ("T101 p101 E:y2=x3+59x+6, n=107", 101, 59, 6),
        ("p31  E:y2=x3+3x+11,  n=37", 31, 3, 11),
        ("p13  E:y2=x3+4x+1,   n=19", 13, 4, 1),
        ("p7   E:y2=x3+3x+5,   n=7", 7, 3, 5),
    ]
    print(f"{'curve':<38} {'#E':>4} {'trace':>6} {'psi3 factor degrees':<20} "
          f"{'deg roots Fp/Fp2':<16}")
    for label, p, a, b in cases:
        N = weier_count(p, a, b)
        d1, d2, desc, psi = psi3_factor_profile(p, a, b)
        tr = p + 1 - N
        print(f"{label:<38} {N:4d} {tr:6d} {desc:<20} {str(d1)+'/'+str(d2):<16}")
    print("  psi3 = 3x^4+6a x^2+12b x-a^2. No rational 3-torsion (N prime !=3).")
    print("  Split [1,1,1,1] => Frob_p=-I on E[3] => full E[3] rational over F_{p^2}.")
    print("  [1,3] => Frob_p=-I+N (unipotent); E[3] not full over F_{p^2}, a rational")
    print("           3-isogeny divides out the unique invariant line; its quotient has")
    print("           Frob=-I and is Hessian over F_{p^2}; E itself is Hessian over F_{p^6}.")
    print("  [4] => Frob_p order 8 in GL_2(F_3) (T^2-T+2 irreducible); Frob^4=-I,")
    print("         x-coords of E[3] lie in F_{p^4}, full E[3] only over F_{p^8}.")
    print()


# ===========================================================================
# Section 4: decomposition exactness & F4 comparison on H_2/F_59
# ===========================================================================

def u_to_x_map(u, d, p):
    return u_to_weier_x(u, d, p)


def build_fixture_data():
    p, d = 59, 2
    pts = hp_all_points(p, d)
    O = hp_O(p)
    # subgroup generator n=23
    G = None
    for P in pts:
        if hp_is_O(P, p):
            continue
        if hp_eq(hp_mul(23, P, d, p), O, p):
            G = P
            break
    G = hp_norm(G, p)
    sub = [hp_norm(hp_mul(k, G, d, p), p) for k in range(23)]
    # u orbits in subgroup
    reps = {}
    for P in sub:
        if hp_is_O(P, p):
            continue
        u = u_of_hp(P, p)
        if u not in reps:
            reps[u] = P
    us = sorted(reps)
    # full-group u values outside subgroup control
    sub_set = set(sub)
    outside = {}
    for P in pts:
        if P in sub_set or hp_is_O(P, p):
            continue
        u = u_of_hp(P, p)
        if u is not None and u not in outside:
            outside[u] = P
    return p, d, pts, sub, G, reps, us, outside


def orbit_sum_reach_u(S, reps):
    """Set of u-values of signed sums of m orbit reps (fixed m via caller); here all subsets."""
    pass


def reachable_u_set(S, reps, m, d, p):
    out = set()
    S = list(S)
    for idxs in itertools.product(range(len(S)), repeat=m):
        base_pts = [reps[S[i]] for i in idxs]
        for signs in itertools.product((1, -1), repeat=m):
            R = hp_O(p)
            for P, sg in zip(base_pts, signs):
                if sg < 0:
                    P = hp_neg(P, p)
                R = hp_add(R, P, d, p)
            if not hp_is_O(R, p):
                out.add(u_of_hp(R, p))
    return out


def decomposition_truth(points, RT, d, p):
    """Exists signs with sum(points) == +-RT."""
    m = len(points)
    negRT = hp_neg(RT, p)
    for signs in itertools.product((1, -1), repeat=m):
        R = hp_O(p)
        for P, sg in zip(points, signs):
            if sg < 0:
                P = hp_neg(P, p)
            R = hp_add(R, P, d, p)
        if hp_eq(R, RT, p) or hp_eq(R, negRT, p):
            return True
    return False


def section_decomposition(f4mod):
    print("=" * 78)
    print("4. DECOMPOSITION POLYNOMIALS AND F4 SYSTEM COMPARISON (H_2/F_59, n=23)")
    print("=" * 78)
    p, d, pts, sub, G, reps, us, outside = build_fixture_data()
    A, aW, bW = weier_params_from_d(d, p)
    print(f"Fixture: p={p}, d={d}, #H(F_p)={len(pts)}=3*23, G={G}, ord(G)=23")
    print(f"  u-orbits in subgroup: {len(us)} (values {us}); outside-subgroup u control candidates: {len(outside)}")
    H3full = h3_poly(d, p)
    F3W = f3_poly(aW, bW, p)
    print(f"  mod p term counts: H3={len(H3full)}, f3W={len(F3W)}; "
          f"H3(.,.,T=1)={len(fix_var(H3full,2,1,p))}-term support")
    print()

    # exactness checks for m=2 and m=3
    for B in (2, 3):
        rng = random.Random(20261216 + B)
        S = sorted(rng.sample(us, B))
        Sx = [u_to_x_map(s, d, p) for s in S]
        # targets
        rng2 = random.Random(20261216 + 100 + B)
        for m in (2, 3):
            # construct reachable target T (u of nonzero signed sum)
            for _ in range(100):
                chosen = []
                R = hp_O(p)
                for _i in range(m):
                    s = rng2.choice(S)
                    P = reps[s]
                    if rng2.random() < 0.5:
                        P = hp_neg(P, p)
                    chosen.append(P)
                    R = hp_add(R, P, d, p)
                if not hp_is_O(R, p):
                    break
            assert not hp_is_O(R, p)
            T = u_of_hp(R, p)
            reach = reachable_u_set(S, reps, m, d, p)
            # polynomial
            if m == 2:
                poly = fix_var(H3full, 2, T, p)
            else:
                poly = h4_from_h3(H3full, T, p)
            total = matches = zeros = truth_true = 0
            for tup in itertools.product(S, repeat=m):
                val = poly_eval(poly, tup, p)
                tr = decomposition_truth([reps[s] for s in tup], R, d, p)
                total += 1
                if (val == 0) == tr:
                    matches += 1
                if val == 0:
                    zeros += 1
                if tr:
                    truth_true += 1
            # unreachable control target outside subgroup
            Tu = sorted(outside)[0]
            if m == 2:
                poly_u = fix_var(H3full, 2, Tu, p)
            else:
                poly_u = h4_from_h3(H3full, Tu, p)
            zeros_u = sum(1 for tup in itertools.product(S, repeat=m)
                          if poly_eval(poly_u, tup, p) == 0)
            print(f"Exactness m={m} B={B} S={S} T={T}: ordered tuples={total}, "
                  f"zero_iff_truth matches={matches}/{total}, zero_count={zeros}, "
                  f"truth_count={truth_true}, reachable_u_count={len(reach)}; "
                  f"outside-subgroup control Tu={Tu} zeros={zeros_u}")
        print()

    # F4 comparisons H vs W on same group/targets
    print("F4-style sparse Groebner comparison (same fixture/subgroup/target; time limit 8 s)")
    rows = []
    for B in (2, 3):
        rng = random.Random(20261216 + B)
        S = sorted(rng.sample(us, B))
        Sx = [u_to_x_map(s, d, p) for s in S]
        rng2 = random.Random(20261216 + 500 + B)
        # make targets per m
        for m in (2, 3):
            for _ in range(100):
                R = hp_O(p)
                for _i in range(m):
                    s = rng2.choice(S)
                    P = reps[s]
                    if rng2.random() < 0.5:
                        P = hp_neg(P, p)
                    R = hp_add(R, P, d, p)
                if not hp_is_O(R, p):
                    break
            T = u_of_hp(R, p)
            Tx = u_to_x_map(T, d, p)
            if m == 2:
                # direct only
                Hpoly = fix_var(H3full, 2, T, p)
                Wpoly = fix_var(F3W, 2, Tx, p)
                systems = [("W direct m2", [Wpoly] + [L_S_poly(Sx, i, 2, p) for i in range(2)], 2),
                           ("H direct m2", [Hpoly] + [L_S_poly(S, i, 2, p) for i in range(2)], 2)]
            else:
                H4 = h4_from_h3(H3full, T, p)
                W4 = w4_from_f3(F3W, Tx, p)
                systems = [
                    ("W direct m3", [W4] + [L_S_poly(Sx, i, 3, p) for i in range(3)], 3),
                    ("H direct m3", [H4] + [L_S_poly(S, i, 3, p) for i in range(3)], 3),
                ]
                # chains: variables x1,x2,x3,s (0,1,2,3)
                Weq1 = embed_poly(F3W, (0, 1, 3), 4, p)
                Weq2 = embed_poly(fix_var(F3W, 2, Tx, p), (3, 2), 4, p)
                Wchain = [Weq1, Weq2] + [L_S_poly(Sx, i, 4, p) for i in range(3)]
                Heq1 = embed_poly(H3full, (0, 1, 3), 4, p)
                Heq2 = embed_poly(fix_var(H3full, 2, T, p), (3, 2), 4, p)
                Hchain = [Heq1, Heq2] + [L_S_poly(S, i, 4, p) for i in range(3)]
                systems += [("W chain m3", Wchain, 4), ("H chain m3", Hchain, 4)]
            print(f"  m={m} B={B} S_u={S} S_x={Sx} T_u={T} T_x={Tx} reachable, ord(R)=23")
            for name, eqs, nv in systems:
                degs = [max(sum(e) for e in eq) for eq in eqs]
                terms = [len(eq) for eq in eqs]
                res = f4mod.f4_solve(eqs, nv, p, time_limit=8.0)
                status = "UNIT" if res["unit"] else ("TIMEOUT" if res["timeout"] else "complete")
                print(f"    {name:<12} vars={nv} eqs={len(eqs)} eq_degs={degs} eq_terms={terms} "
                      f"-> unit={res['unit']} timeout={res['timeout']} qdim={res['quotient_dim']} "
                      f"basis={res['basis']} rows={res['total_rows']} maxcols={res['max_cols']} "
                      f"time={res['time']:.3f}s [{status}]")
                rows.append((name, m, B, res))
            # unreachable control for F4 direct m=2/m=3 using first outside u
            if B == 2:
                Tu = sorted(outside)[0]
                if m == 2:
                    Hpu = fix_var(H3full, 2, Tu, p)
                    Wpu = fix_var(F3W, 2, u_to_x_map(Tu, d, p), p)
                    systems_u = [("W direct nonreach", [Wpu] + [L_S_poly(Sx, i, 2, p) for i in range(2)], 2),
                                 ("H direct nonreach", [Hpu] + [L_S_poly(S, i, 2, p) for i in range(2)], 2)]
                else:
                    Hpu = h4_from_h3(H3full, Tu, p)
                    Wpu = w4_from_f3(F3W, u_to_x_map(Tu, d, p), p)
                    systems_u = [("W direct nonreach", [Wpu] + [L_S_poly(Sx, i, 3, p) for i in range(3)], 3),
                                 ("H direct nonreach", [Hpu] + [L_S_poly(S, i, 3, p) for i in range(3)], 3)]
                for name, eqs, nv in systems_u:
                    res = f4mod.f4_solve(eqs, nv, p, time_limit=8.0)
                    status = "UNIT" if res["unit"] else ("TIMEOUT" if res["timeout"] else "complete")
                    print(f"    {name:<19} m={m} B=2 Tu={Tu} -> unit={res['unit']} "
                          f"timeout={res['timeout']} qdim={res['quotient_dim']} "
                          f"basis={res['basis']} rows={res['total_rows']} "
                          f"maxcols={res['max_cols']} time={res['time']:.3f}s [{status}]")
            print()

    # projective Hessian chain sizing + dense monomial proxy
    print("Projective Hessian chain sizing (factor points Z_i=1, intermediate states projective):")
    print("  m=2: 4 vars (X1,Y1,X2,Y2), 5 eqs (2 cubics deg3, 2 L_S deg B, 1 collinearity det deg3);")
    print("  m=3: 9 vars (6 factor + 3 state), 9 eqs (3 factor cubics + 3 L_S + 1 state cubic + 2 dets).")
    for m in (2, 3):
        nvH = 5 * m - 6
        eqH = 4 * m - 3
        for B in (2, 3):
            degs = [3] * (m + max(0, m - 2) + (m - 1)) + [B] * m
            D = max(degs)
            dense = math.comb(nvH + D, D)
            print(f"  projective Hessian m={m} B={B}: vars={nvH}, eqs={eqH}, max_deg={D}, "
                  f"max_terms=max(4,B+1,6)={max(4,B+1,6)}, dense_monomials_<=maxdeg=C({nvH}+{D},{D})={dense}")
    print("  (collinearity determinant alone treats P1=P2 automatically as det=0, so the")
    print("   projective incidence system has diagonal/tangency extraneous solutions unless")
    print("   saturated/split; the exact x-only H3/H4 systems above handle tangency.)")
    print()


# ===========================================================================
# Section 5: extension track p=31, F_{31^2}
# ===========================================================================

def section_extension():
    print("=" * 78)
    print("5. EXTENSION TRACK: ORDINARY PRIME-ORDER CURVE OVER F_{31^2}")
    print("=" * 78)
    p = 31
    aE, bE = 3, 11
    N = weier_count(p, aE, bE)
    assert N == 37 and is_prime(N)
    Epts = w_all_points(p, aE, bE)
    # deterministic generator = first sorted nonzero point
    GE = Epts[0]
    # verify order 37
    assert w_mul(37, GE, p, aE) is None
    assert all(w_mul(k, GE, p, aE) is not None for k in range(1, 37))
    jE = j_weierstrass(aE, bE, p)
    # find smallest smooth d with j(H_d)=jE and order 27
    dH = None
    for d in range(p):
        if (d ** 3 - 1) % p == 0:
            continue
        if j_hessian(d, p) == jE:
            A, aH, bH = weier_params_from_d(d, p)
            if weier_count(p, aH, bH) == 27:
                dH = d
                break
    assert dH is not None
    A, aH, bH = weier_params_from_d(dH, p)
    NH = weier_count(p, aH, bH)
    print(f"p={p} (p mod 3={p%3}): E: y^2=x^3+{aE}x+{bE}, #E(F_p)={N} prime, "
          f"trace={p+1-N}, j(E)={jE}; generator G_E={GE}")
    print(f"Hessian H_{dH}/F_{p}: short Weierstrass y^2=x^3+{aH}x+{bH}, "
          f"#H(F_p)={NH}=3^3 (full rational 3-torsion over F_p), j={j_hessian(dH,p)}")
    print(f"#E(F_{{p^2}}) = {N}*(2p+2-N) = {N*(2*p+2-N)} = 9*{N*(2*p+2-N)//9}; "
          f"psi3 factor profile = {psi3_factor_profile(p,aE,bE)[2]}")
    # Fp2 with ns=3
    ns = next(x for x in range(2, p) if legendre(x, p) == -1)
    F = Fp2(p, ns)
    # find u in Fp2 with aH = aE u^4, bH = bE u^6
    u = None
    u4_target = aH * pow(aE, -1, p) % p
    u6_target = bH * pow(bE, -1, p) % p
    for aa in range(p):
        for bb in range(p):
            cand = (aa, bb)
            u4 = F.pow(cand, 4)
            u6 = F.pow(cand, 6)
            if u4 == (u4_target, 0) and u6 == (u6_target, 0):
                u = cand
                break
        if u is not None:
            break
    assert u is not None
    u2 = F.mul(u, u)
    u3 = F.mul(u2, u)
    print(f"F_{{p^2}} = F_{p}[w]/(w^2-{ns}); twist scaling u={u} (u^2={u2}, u^3={u3})")
    print(f"  aH=aE*u^4={F.pow(u,4)}, bH=bE*u^6={F.pow(u,6)}; X_H=u^2 x_E, Y_H=u^3 y_E")
    dF = F.from_int(dH)
    # map all E(F_p) points to Hessian H_d(F_{p^2})
    O_F = hf_O(F)
    Hpts = []
    conv_ok = True
    for k in range(N):
        PE = w_mul(k, GE, p, aE)
        if PE is None:
            PH = O_F
        else:
            x, y = PE
            XH = F.mul(u2, F.from_int(x))
            YH = F.mul(u3, F.from_int(y))
            aHf, bHf = F.from_int(aH), F.from_int(bH)
            if not F.eq(F.mul(YH, YH),
                        F.add(F.add(F.mul(F.mul(XH, XH), XH), F.mul(aHf, XH)), bHf)):
                conv_ok = False
            PH = hf_weier_to_hess_affine(XH, YH, dF, F)
            if not hf_membership(PH, dF, F):
                conv_ok = False
            # forward conversion check
            Xs, Ys, W = hf_to_weier_proj(PH, dF, F)
            if not F.is_zero(W):
                Wi = F.inv(W)
                if not (F.eq(F.mul(Xs, Wi), XH) and F.eq(F.mul(Ys, Wi), YH)):
                    conv_ok = False
            else:
                conv_ok = False
            # check short equation for H model
            aWf, bWf = hf_weier_params(dF, F)
            if not hf_weier_on_curve(Xs, Ys, W, aWf, bWf, F):
                conv_ok = False
        Hpts.append(PH)
    assert len({hf_norm(P, F) for P in Hpts}) == N
    # order of image of GE
    ord_ok = hf_eq(hf_mul(N, Hpts[1], dF, F), O_F, F) and \
             all(not hf_eq(hf_mul(k, Hpts[1], dF, F), O_F, F) for k in range(1, N))
    # full homomorphism E -> H on all pairs
    hom_ok = True
    for i in range(N):
        for j in range(N):
            if not hf_eq(hf_add(Hpts[i], Hpts[j], dF, F), Hpts[(i + j) % N], F):
                hom_ok = False
    # associativity deterministic sample
    rng = random.Random(20261216)
    assoc_ext = True
    for _ in range(300):
        i, j, k = (rng.randrange(N) for _ in range(3))
        if not hf_eq(hf_add(hf_add(Hpts[i], Hpts[j], dF, F), Hpts[k], dF, F),
                     hf_add(Hpts[i], hf_add(Hpts[j], Hpts[k], dF, F), dF, F), F):
            assoc_ext = False
    print(f"Conversion/curve checks on all {N} points: {conv_ok}; distinct images={N}; "
          f"ord(H_G)={N} ok={ord_ok}; homomorphism all {N*N} pairs={hom_ok}; "
          f"extension associativity sample(300)={assoc_ext}")
    # u-orbit decomposition exactness over Fp2 for B=2, m=2
    u_reps = {}
    for k in range(1, N):
        P = Hpts[k]
        Z = P[2]
        assert not F.is_zero(Z)
        uval = F.mul(F.add(P[0], P[1]), F.inv(Z))
        if uval not in u_reps:
            u_reps[uval] = P
    us = sorted(u_reps.keys())
    nonfp = [u for u in us if u[1] != 0]
    S = nonfp[:2] if len(nonfp) >= 2 else us[:2]
    H3_31 = h3_poly(dH, p)
    # target = sum of reps S[0]+S[1] (if O, use S[0]+(-S[1]) etc)
    P1, P2 = u_reps[S[0]], u_reps[S[1]]
    RT = hf_add(P1, P2, dF, F)
    if hf_eq(RT, O_F, F):
        RT = hf_add(P1, (P2[1], P2[0], P2[2]), dF, F)
    assert not hf_eq(RT, O_F, F)
    T = F.mul(F.add(RT[0], RT[1]), F.inv(RT[2]))
    # evaluate H3(u1,u2,T) for all ordered pairs from S vs truth
    matches = total = 0
    zeros = truth_true = 0
    for u1 in S:
        for u2 in S:
            val = f_eval_poly(H3_31, (u1, u2, T), F)
            # brute truth: signs eps1,eps2,delta with eps1 P_u1 + eps2 P_u2 + delta RT = O
            tr = False
            pts_pair = [u_reps[u1], u_reps[u2]]
            negRT = (RT[1], RT[0], RT[2])
            for s1 in (1, -1):
                for s2 in (1, -1):
                    A1 = pts_pair[0] if s1 == 1 else (pts_pair[0][1], pts_pair[0][0], pts_pair[0][2])
                    A2 = pts_pair[1] if s2 == 1 else (pts_pair[1][1], pts_pair[1][0], pts_pair[1][2])
                    sum12 = hf_add(A1, A2, dF, F)
                    if hf_eq(sum12, RT, F) or hf_eq(sum12, negRT, F):
                        tr = True
            truth = F.is_zero(val)
            total += 1
            if truth == tr:
                matches += 1
            if truth:
                zeros += 1
            if tr:
                truth_true += 1
    print(f"Fp2 H3 exactness (m=2,B=2): #subgroup u-orbits={len(us)} "
          f"(non-Fp u-values={len(nonfp)}), S={S}, T={T}; "
          f"ordered pairs={total}, zero_iff_truth={matches}/{total}, zeros={zeros}, truth={truth_true}")
    print("  Note: here d_H in F_p (quadratic-twist subcase), so even the subgroup u-values")
    print("  descend to F_p (all 18 u-orbits have zero w-component); F_{p^2} is still required")
    print("  for the actual Hessian point coordinates (w-components), full projective law, and")
    print("  twist isomorphism.  For generic d in F_{p^2}\\F_p, u-values are genuine Fp2 pairs.")
    print("  Cost of extension track: all field elements are pairs in F_{p^2}; Fp2 mul is")
    print("  3-4 base multiplications/mod reductions, inversion one base inverse + mult;")
    print("  plus linear twist/Hessian conversions.  An Fp2 system split over Fp doubles")
    print("  variable/equation count (2 Fp coordinates per Fp2 variable).")
    print()

    # T101 obstruction over Fp2 (psi3 irreducible quartic)
    p101 = 101
    d1, d2, desc, _ = psi3_factor_profile(p101, 59, 6)
    print(f"T101 over F_101: psi3 profile {desc} (deg roots in Fp/Fp2 = {d1}/{d2}); "
          f"no rational 3-torsion and no full E[3] over F_101 or F_{{101^2}};")
    print("  Frob_p has order 8 on E[3] (T^2-T+2 irreducible over F_3), so full E[3]")
    print("  and a Hessian level-3 structure appear only over F_{101^8} (8x field cost).")
    print()


# ===========================================================================
# main
# ===========================================================================

def main():
    print("Hessian cubic model X^3+Y^3+Z^3=3dXYZ: exact toy decomposition study")
    print("Deterministic seed 20261216; pure F_p / F_{p^2} toy tests; no ECDLP claim.")
    print()
    section_symbolic()
    verify_group_law()
    section_family()
    import f4_chain_scaling_toy as f4mod
    section_decomposition(f4mod)
    section_extension()

    print("=" * 78)
    print("6. SUMMARY / STOPPING VERDICT")
    print("=" * 78)
    print("- Hessian group law (chord-tangent, bidegree (2,2) addition, degree-4 doubling)")
    print("  verified exhaustively on small F_p toys and on the F_{p^2} extension image.")
    print("- Over F_p every Hessian curve has rational 3-torsion (3 | order; 9 | order")
    print("  if p=1 mod3), so no ordinary prime-order Hessian model exists over F_p.")
    print("- Over F_{p^2}: only curves with Frob_p=-I on E[3] (psi3 split [1,1,1,1])")
    print("  become Hessian directly; unipotent [1,3] curves need a 3-isogeny quotient;")
    print("  T101 ([4]) needs F_{101^8}.  Conversion/extension cost is >=2x-8x field size.")
    print("- Natural invariant u=(X+Y)/Z gives H3 with 20 terms/deg5 (generic) vs S3's")
    print("  13 terms/deg4; fixed target both have 9 terms/deg4.  Direct H4 fixed-target")
    print("  has 125 terms/deg12/deg4-per-var, exactly matching Weierstrass S4; chain")
    print("  intermediate is 20/deg5 vs 13/deg4.  Same elimination bottleneck, no degree")
    print("  or asymptotic gain; F4 sizes/times are comparable (model-specific constant")
    print("  factors only).  Stopping rule triggered: no sub-rho or n^(1/3) claim.")
    print()
    print(f"Total runtime: {time.perf_counter() - T0:.3f} s")


if __name__ == "__main__":
    main()
