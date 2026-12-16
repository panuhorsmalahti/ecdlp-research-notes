#!/usr/bin/env python3
"""
c11_quotient_precision_toy.py

Deterministic exact tests for C11-07: can quotient factors and ordinary-net
factors use different truncation precisions via t-adic valuations / geometric
index ranges?

All arithmetic is exact: rational series over Q for generic controls, and
exact truncated series over small finite fields / Z/9Z, Z/25Z. No floating
point arithmetic is used anywhere in the checks.

Deliverable companion: C11_QUOTIENT_PRECISION_OPTION.md
"""

import sys
import math
import time
from fractions import Fraction

T_START = time.perf_counter()

# ----------------------------------------------------------------------------
# Assertion tracking
# ----------------------------------------------------------------------------
N_PASS = 0
N_FAIL = 0
FAIL_MSGS = []


def check(cond, msg=""):
    global N_PASS, N_FAIL
    if cond:
        N_PASS += 1
    else:
        N_FAIL += 1
        FAIL_MSGS.append(msg)
        print(f"  [FAIL] {msg}")


def section(title):
    print("\n" + "=" * 78)
    print(title)
    print("=" * 78)


# ----------------------------------------------------------------------------
# Coefficient rings: prime fields F_p, rationals Q, and Z/mZ
# ----------------------------------------------------------------------------
class Ring:
    def __init__(self, p=None, mod=None, name=None):
        self.q = (p is None and mod is None)
        self.p = p
        self.mod = mod if mod is not None else p
        self.name = name or (f"F_{p}" if p is not None else (f"Z/{mod}Z" if mod is not None else "Q"))
        self._theta_cache = {}
        self._j_cache = {}

    def el(self, x):
        if self.q:
            return Fraction(x)
        return int(x) % self.mod

    def inv(self, a):
        if self.q:
            if a == 0:
                raise ZeroDivisionError("Q inverse of 0")
            return Fraction(1, 1) / a
        a = a % self.mod
        g = math.gcd(a, self.mod)
        if g != 1:
            raise ZeroDivisionError(f"nonunit {a} mod {self.mod}")
        return pow(a, -1, self.mod)

    def is_zero(self, a):
        return a == 0


# ----------------------------------------------------------------------------
# Truncated series operations: lists c[0..K], c[i] = coeff of t^i
# ----------------------------------------------------------------------------
def s_zero(K, R):
    return [R.el(0)] * (K + 1)


def s_one(K, R):
    out = [R.el(0)] * (K + 1)
    if K >= 0:
        out[0] = R.el(1)
    return out


def s_const(K, R, c):
    out = [R.el(0)] * (K + 1)
    out[0] = R.el(c)
    return out


def s_t(K, R):
    out = [R.el(0)] * (K + 1)
    if K >= 1:
        out[1] = R.el(1)
    return out


def s_add(a, b, R):
    return [R.el(x + y) for x, y in zip(a, b)]


def s_sub(a, b, R):
    return [R.el(x - y) for x, y in zip(a, b)]


def s_neg(a, R):
    return [R.el(-x) for x in a]


def s_scale(a, c, R):
    c = R.el(c)
    return [R.el(x * c) for x in a]


def s_mul(a, b, K, R):
    out = [R.el(0)] * (K + 1)
    n = min(K, len(a) - 1) if a else -1
    m = min(K, len(b) - 1) if b else -1
    if n < 0 or m < 0:
        return out
    for i in range(n + 1):
        ai = a[i]
        if ai == 0:
            continue
        maxj = min(m, K - i)
        for j in range(maxj + 1):
            bj = b[j]
            if bj != 0:
                out[i + j] = R.el(out[i + j] + ai * bj)
    return out


def s_shift(a, shift, K, R):
    """t^shift * a, shift >= 0; truncate to degree K."""
    out = [R.el(0)] * (K + 1)
    if shift > K:
        return out
    for i in range(K + 1 - shift):
        if i < len(a):
            out[i + shift] = a[i]
    return out


def s_inv(a, K, R):
    """Inverse of a series with invertible constant coefficient."""
    if len(a) == 0 or a[0] == 0:
        raise ZeroDivisionError("s_inv: zero constant term")
    if not R.q and math.gcd(a[0] % R.mod, R.mod) != 1:
        raise ZeroDivisionError("s_inv: nonunit constant term")
    out = [R.el(0)] * (K + 1)
    inv0 = R.inv(a[0])
    out[0] = inv0
    for n in range(1, K + 1):
        acc = R.el(0)
        for i in range(1, n + 1):
            if i < len(a) and a[i] != 0:
                acc = R.el(acc + a[i] * out[n - i])
        out[n] = R.el(-inv0 * acc)
    return out


def s_pow_unit(a, n, K, R):
    """Integer power of a unit series (n can be negative)."""
    if n == 0:
        return s_one(K, R)
    if n < 0:
        a = s_inv(a, K, R)
        n = -n
    res = s_one(K, R)
    base = a[:K + 1] + [R.el(0)] * max(0, K + 1 - len(a))
    e = n
    while e > 0:
        if e & 1:
            res = s_mul(res, base, K, R)
        e >>= 1
        if e:
            base = s_mul(base, base, K, R)
    return res


def s_val(a):
    """t-adic valuation in truncated ring; len(a) means zero mod t^{K+1}."""
    for i, c in enumerate(a):
        if c != 0:
            return i
    return len(a)


def s_val_str(a, K):
    v = s_val(a)
    if v > K:
        return f">={K+1}(zero mod t^{K+1})"
    return str(v)


def s_lead(a):
    """(valuation, first nonzero coefficient), or None for zero mod t^{K+1}."""
    v = s_val(a)
    if v >= len(a):
        return None
    return (v, a[v])


def s_is_zero(a):
    return all(c == 0 for c in a)


def s_eq(a, b):
    return len(a) == len(b) and all(x == y for x, y in zip(a, b))


def s_degree(a):
    d = -1
    for i, c in enumerate(a):
        if c != 0:
            d = i
    return d


def s_from_pairs(pairs, K, R):
    out = [R.el(0)] * (K + 1)
    for i, c in pairs:
        if 0 <= i <= K:
            out[i] = R.el(out[i] + R.el(c))
    return out


# ----------------------------------------------------------------------------
# Zhang Tate-theta factor formulas (official TeX tate.tex, eqs. tatenet/tatequot)
# ----------------------------------------------------------------------------
def make_lambda(K, R):
    """Lambda(t) = prod_{a>=1} (1-t^a)^3 mod t^{K+1}."""
    one = s_one(K, R)
    res = one
    for a in range(1, K + 1):
        fac = one[:]
        fac[a] = R.el(fac[a] - 1)
        fac2 = s_mul(fac, fac, K, R)
        fac3 = s_mul(fac2, fac, K, R)
        res = s_mul(res, fac3, K, R)
    return res


def theta_series(Z, K, R):
    """Th(Z,t) = sum_{l in Z} (-1)^l t^{T_l} Z^l, T_l=l(l-1)/2."""
    if R.name in ("Q",) or R.p is not None or R.mod is not None:
        pass
    key = (R.p, R.mod, tuple(Z))
    cache = R._theta_cache
    if key in cache:
        return cache[key][:]
    Lmax = int((1 + math.isqrt(1 + 8 * K)) // 2) + 2
    res = s_zero(K, R)
    Zinv = None
    for l in range(-Lmax, Lmax + 1):
        T = l * (l - 1) // 2
        if T > K:
            continue
        if l >= 0:
            Zl = s_pow_unit(Z, l, K, R) if l > 0 else s_one(K, R)
        else:
            if Zinv is None:
                Zinv = s_inv(Z, K, R)
            Zl = s_pow_unit(Zinv, -l, K, R)
        sign = -1 if (l & 1) else 1
        for i in range(K + 1 - T):
            c = Zl[i]
            if c != 0:
                res[i + T] = R.el(res[i + T] + sign * c)
    cache[key] = res[:]
    return res


def J_theta(Z, K, R):
    """J(Z,t)=Th(Z,t)/(1-Z)=prod_{a>=1}(1-t^a)(1-t^a Z)(1-t^a Z^{-1})."""
    key = (R.p, R.mod, tuple(Z))
    cache = R._j_cache
    if key in cache:
        return cache[key][:]
    Zinv = s_inv(Z, K, R)
    one = s_one(K, R)
    res = one
    for a in range(1, K + 1):
        # (1 - t^a)
        f1 = [R.el(0)] * (K + 1)
        f1[0] = R.el(1)
        f1[a] = R.el(-1)
        res = s_mul(res, f1, K, R)
        # (1 - t^a Z)
        f2 = [R.el(0)] * (K + 1)
        f2[0] = R.el(1)
        for i in range(K + 1 - a):
            f2[i + a] = R.el(f2[i + a] - Z[i])
        res = s_mul(res, f2, K, R)
        # (1 - t^a Z^{-1})
        f3 = [R.el(0)] * (K + 1)
        f3[0] = R.el(1)
        for i in range(K + 1 - a):
            f3[i + a] = R.el(f3[i + a] - Zinv[i])
        res = s_mul(res, f3, K, R)
    cache[key] = res[:]
    return res


def HH_b(Z, b, K, R):
    """HH_b(Z,t)=Th(Z^b,t)/Th(Z,t) (regular at Z=1)
       = (1+Z+...+Z^{b-1}) J(Z^b,t) J(Z,t)^{-1}."""
    if b == 1:
        return s_one(K, R)
    Qb = s_zero(K, R)
    power = s_one(K, R)
    for j in range(b):
        Qb = s_add(Qb, power, R)
        if j + 1 < b:
            power = s_mul(power, Z, K, R)
    Zb = s_pow_unit(Z, b, K, R)
    Jb = J_theta(Zb, K, R)
    JZ = J_theta(Z, K, R)
    return s_mul(s_mul(Qb, Jb, K, R), s_inv(JZ, K, R), K, R)


def tri(n):
    """T_n = n(n-1)/2 for all integers n (>=0)."""
    return n * (n - 1) // 2


class TateNet:
    """Truncated Tate-series realization of W_v and C_{b,v} (tate.tex)."""
    def __init__(self, Us, gamma, K, R):
        self.Us = [u[:K + 1] for u in Us]
        self.s = len(Us)
        self.gamma = gamma[:K + 1]
        self.K = K
        self.R = R
        self.Lam = make_lambda(K, R)
        self.GLam = s_mul(self.gamma, self.Lam, K, R)
        self._W = {}
        self._C = {}
        self._G = {}
        self._Z = {}
        self._theta_U = []
        for u in self.Us:
            self._theta_U.append(theta_series(u, K, R))
        self._theta_pair = {}
        for i in range(self.s):
            for j in range(i + 1, self.s):
                Uij = s_mul(self.Us[i], self.Us[j], K, R)
                self._theta_pair[(i, j)] = theta_series(Uij, K, R)

    def A(self, v):
        sv = sum(v)
        return [2 * v[j] * v[j] - v[j] * sv for j in range(self.s)]

    def D(self, v):
        s = self.s
        A = self.A(v)
        D = sum(A)
        for i in range(s):
            for j in range(i + 1, s):
                D += v[i] * v[j]
        return D

    def Z(self, v):
        key = tuple(v)
        if key in self._Z:
            return self._Z[key]
        z = s_one(self.K, self.R)
        for j in range(self.s):
            if v[j] != 0:
                z = s_mul(z, s_pow_unit(self.Us[j], v[j], self.K, self.R), self.K, self.R)
        self._Z[key] = z
        return z

    def G(self, v):
        key = tuple(v)
        if key in self._G:
            return self._G[key]
        K, R = self.K, self.R
        A = self.A(v)
        G = s_one(K, R)
        for j in range(self.s):
            if A[j] != 0:
                G = s_mul(G, s_pow_unit(self._theta_U[j], A[j], K, R), K, R)
        for i in range(self.s):
            for j in range(i + 1, self.s):
                e = v[i] * v[j]
                if e != 0:
                    G = s_mul(G, s_pow_unit(self._theta_pair[(i, j)], e, K, R), K, R)
        self._G[key] = G
        return G

    def W(self, v):
        key = tuple(v)
        if key in self._W:
            return self._W[key]
        K, R = self.K, self.R
        v = tuple(v)
        D = self.D(v)
        # (gamma Lambda)^(D-1)
        out = s_pow_unit(self.GLam, D - 1, K, R)
        # prod U_j^{T_{v_j}}
        for j in range(self.s):
            tv = tri(v[j])
            if tv != 0:
                out = s_mul(out, s_pow_unit(self.Us[j], tv, K, R), K, R)
        # (G_v*)^{-1}
        G = self.G(v)
        out = s_mul(out, s_inv(G, K, R), K, R)
        # Th(Z_v*, t)
        Z = self.Z(v)
        Th = theta_series(Z, K, R)
        out = s_mul(out, Th, K, R)
        self._W[key] = out
        return out

    def C(self, b, v):
        """C_{b,v} for positive odd b; signed convention for b<0."""
        if b < 0:
            return s_neg(self.C(-b, v), self.R)
        if b == 1:
            return s_one(self.K, self.R)
        key = (b, tuple(v))
        if key in self._C:
            return self._C[key]
        K, R = self.K, self.R
        v = tuple(v)
        D = self.D(v)
        out = s_pow_unit(self.GLam, (b * b - 1) * D, K, R)
        for j in range(self.s):
            e = tri(b * v[j]) - tri(v[j])
            if e != 0:
                out = s_mul(out, s_pow_unit(self.Us[j], e, K, R), K, R)
        G = self.G(v)
        out = s_mul(out, s_pow_unit(G, 1 - b * b, K, R), K, R)
        Z = self.Z(v)
        HH = HH_b(Z, b, K, R)
        out = s_mul(out, HH, K, R)
        self._C[key] = out
        return out


# ----------------------------------------------------------------------------
# Vector helpers
# ----------------------------------------------------------------------------
def vadd(u, v):
    return tuple(a + b for a, b in zip(u, v))


def vscalar(c, v):
    return tuple(c * a for a in v)


def vaxpy(c, v, d, w):
    return tuple(c * a + d * b for a, b in zip(v, w))


def evec(s):
    return tuple([1] + [0] * (s - 1))


def zero_vec(s):
    return tuple([0] * s)


# ----------------------------------------------------------------------------
# Genuine chain evaluation: Proposition 3.2 / signed chain
# ----------------------------------------------------------------------------
def chain_omega_terms(net, A, bsteps, v, signed=False):
    """Return list of (term_series, C_bv, Wmid, [squared W factors]) for
       Omega(v) = sum_j C_{b_j,v} W_{(A_{j+1}+A_j)v+2e} prod_{h!=j,j+1} W_{A_h v+e}^2.
    """
    K, R = net.K, net.R
    s = net.s
    e = evec(s)
    t = len(bsteps)
    ps = []
    for h in range(t + 1):
        ps.append(net.W(vadd(vscalar(A[h], v), e)))
    terms = []
    for j in range(t):
        b = bsteps[j]
        Cbv = net.C(b, v)  # TateNet.C implements signed convention for b<0
        mid = net.W(vadd(vscalar(A[j + 1] + A[j], v), tuple(2 * x for x in e)))
        prod = s_one(K, R)
        facs = []
        for h in range(t + 1):
            if h == j or h == j + 1:
                continue
            sq = s_mul(ps[h], ps[h], K, R)
            facs.append((h, sq))
            prod = s_mul(prod, sq, K, R)
        term = s_mul(s_mul(Cbv, mid, K, R), prod, K, R)
        terms.append((term, Cbv, mid, facs, ps[j], ps[j + 1]))
    return terms, ps


def chain_rhs(net, A, v):
    K, R = net.K, net.R
    s = net.s
    e = evec(s)
    t = len(A) - 1
    M = A[-1]
    CM = net.C(M, v)
    mid = net.W(vadd(vscalar(M, v), tuple(2 * x for x in e)))
    prod = s_one(K, R)
    facs = []
    for h in range(1, t):
        ph = net.W(vadd(vscalar(A[h], v), e))
        sq = s_mul(ph, ph, K, R)
        facs.append((h, sq))
        prod = s_mul(prod, sq, K, R)
    rhs = s_mul(s_mul(CM, mid, K, R), prod, K, R)
    return rhs, CM, mid, facs


def chain_sum(net, A, bsteps, v):
    terms, ps = chain_omega_terms(net, A, bsteps, v)
    K, R = net.K, net.R
    tot = s_zero(K, R)
    for item in terms:
        tot = s_add(tot, item[0], R)
    return tot, terms


# ----------------------------------------------------------------------------
# Product precision allocation helpers
# ----------------------------------------------------------------------------
def precision_alloc(vals, K):
    """M_i = K - sum_{j != i} vals[j]."""
    V = sum(vals)
    return [K - (V - v) for v in vals]


def truncated_series_product(factors, Ms, K, R):
    prod = s_one(K, R)
    for f, M in zip(factors, Ms):
        g = [R.el(0)] * (K + 1)
        if M >= 0:
            for i in range(min(K, M) + 1):
                g[i] = f[i]
        prod = s_mul(prod, g, K, R)
    return prod


def laurent_mul(fa, fb, K, R):
    """Laurent series dict/list with integer exponents; return dict exponent->coeff."""
    out = {}
    for i, a in fa.items():
        if a == 0:
            continue
        for j, b in fb.items():
            if b == 0:
                continue
            n = i + j
            if n <= K:
                out[n] = R.el(out.get(n, R.el(0)) + a * b)
    return {n: c for n, c in out.items() if c != 0}


def laurent_trunc(f, v, M, R):
    """Keep terms with v <= n <= M."""
    if M < v:
        return {}
    return {n: c for n, c in f.items() if v <= n <= M and c != 0}


# ----------------------------------------------------------------------------
# TEST 1: Theta / quotient factor identities and generic constant controls
# ----------------------------------------------------------------------------
def test_theta_identities():
    section("1. THETA / QUOTIENT FACTOR IDENTITIES AND GENERIC CONSTANT CONTROLS")
    K = 12
    R = Ring(p=101)
    u = 3  # 3 not +-1 mod 101
    # U(t) = 3(1 + 2t)
    U = [R.el(0)] * (K + 1)
    U[0] = R.el(u)
    U[1] = R.el(2 * u)
    # theta transformations
    Z = U
    Zinv = s_inv(Z, K, R)
    ThZ = theta_series(Z, K, R)
    ThZi = theta_series(Zinv, K, R)
    lhs = ThZi
    rhs = s_neg(s_mul(Zinv, ThZ, K, R), R)
    check(s_eq(lhs, rhs), "theta inversion Th(Z^-1) = -Z^-1 Th(Z) mod t^{K+1}")
    # Th(1,t)=0
    one_s = s_one(K, R)
    check(s_is_zero(theta_series(one_s, K, R)), "Th(1,t)=0 mod t^{K+1}")
    # HH_b(1,t)=b
    for b in (3, 5, 7):
        hh = HH_b(one_s, b, K, R)
        check(hh[0] == R.el(b) and all(c == 0 for c in hh[1:]),
              f"HH_{b}(1,t)=b identically mod t^{K+1}")
    # HH_b = Q_b(Z) J(Z^b)/J(Z) matches Th(Z^b)/Th(Z) when Z(0)!=1
    for b in (3, 5):
        Zb = s_pow_unit(Z, b, K, R)
        ThZb = theta_series(Zb, K, R)
        direct = s_mul(ThZb, s_inv(ThZ, K, R), K, R)
        viaJ = HH_b(Z, b, K, R)
        check(s_eq(direct, viaJ), f"HH_{b} triple-product formula = Th(Z^b)/Th(Z)")

    # Generic rational branch controls (exact over Q), small K
    KQ = 8
    RQ = Ring()
    uQ = 2
    UQ = [RQ.el(0)] * (KQ + 1)
    UQ[0] = RQ.el(uQ)
    UQ[1] = RQ.el(1 * uQ)
    gQ = [RQ.el(0)] * (KQ + 1)
    gQ[0] = RQ.el(1)
    gQ[1] = RQ.el(1)
    netQ = TateNet([UQ], gQ, KQ, RQ)
    print("\nGeneric rational branch (s=1, u=2, U(t)=2(1+t), gamma=1+t, K=8):")
    for v in [1, 2, 3]:
        Wv = netQ.W((v,))
        C3 = netQ.C(3, (v,))
        C5 = netQ.C(5, (v,))
        print(f"  v={v}: ord(W_v)={s_val_str(Wv, KQ)}, W_v[0]={Wv[0]}; "
              f"ord(C_3v)={s_val_str(C3, KQ)}, C_3v[0]={C3[0]}; "
              f"ord(C_5v)={s_val_str(C5, KQ)}, C_5v[0]={C5[0]}")
        check(s_val(Wv) == 0 and Wv[0] != 0, f"Q generic ord(W_{v})=0")
        check(s_val(C3) == 0 and C3[0] != 0, f"Q generic ord(C_3,{v})=0")
        check(s_val(C5) == 0 and C5[0] != 0, f"Q generic ord(C_5,{v})=0")
        # identity W_{bv}=W_v C_{b,v}
        for b in (3, 5):
            Wbv = netQ.W((b * v,))
            prod = s_mul(Wv, netQ.C(b, (v,)), KQ, RQ)
            check(s_eq(Wbv, prod), f"Q identity W_{b*v}=W_v*C_{b,v}, v={v}, b={b}")
    # theta constant controls
    Zgen = netQ.Z((1,))
    th0 = theta_series(Zgen, KQ, RQ)
    print(f"  Generic theta control: Z(0)={Zgen[0]}, [t^0]Th={th0[0]} (nonzero = 1-Z0)")
    check(th0[0] == 1 - Zgen[0] and th0[0] != 0, "generic theta constant = 1-Z(0) nonzero")
    for b in (3, 5):
        HH0 = HH_b(Zgen, b, KQ, RQ)
        q0 = sum(Zgen[0] ** j for j in range(b))
        print(f"  Generic HH_{b} control: [t^0]HH_{b}={HH0[0]} = 1+Z0+...+Z0^{b-1}={q0}")
        check(HH0[0] == q0 and HH0[0] != 0, f"generic HH_{b} constant nonzero")

    # Identity checks over F_101 generic branch, higher K
    print("\nGeneric F_101 branch (s=1, u=3, U=3(1+2t), K=12):")
    g = [R.el(0)] * (K + 1)
    g[0] = R.el(1)
    g[1] = R.el(1)
    net = TateNet([U], g, K, R)
    # W_{e}=1, W_0=0, W_{-v}=-W_v, C_{1,v}=1
    check(s_eq(net.W((1,)), s_one(K, R)), "W_e=1 identically on Tate series")
    check(s_is_zero(net.W((0,))), "W_0=0 identically on Tate series")
    for v in [1, 2, 3, 4, 5, 12]:
        Wv = net.W((v,))
        Wneg = net.W((-v,))
        check(s_eq(Wneg, s_neg(Wv, R)), f"W_{{-v}}=-W_v v={v}")
        check(s_eq(net.C(1, (v,)), s_one(K, R)), f"C_1,{v}=1")
        if v != 0:
            check(s_eq(net.C(3, (v,)), net.C(3, (-v,))), f"C_3,{v}=C_3,{-v} (even in v)")
            # composition C_{bc,v}=C_{b,cv} C_{c,v}
            lhs = net.C(15, (v,))
            rhs = s_mul(net.C(3, (5 * v,)), net.C(5, (v,)), K, R)
            check(s_eq(lhs, rhs), f"composition C_15,{v}=C_3,5v * C_5,{v}")
    for v in [1, 2, 3, 4]:
        Wv = net.W((v,))
        for b in (3, 5):
            Wbv = net.W((b * v,))
            prod = s_mul(Wv, net.C(b, (v,)), K, R)
            check(s_eq(Wbv, prod), f"F101 W_{b*v}=W_v*C_{b,v} v={v}")
    print("  All theta/quotient factor identities pass over F_101 to t^{13}.")

    # Rank-3 generic rational branch: v-configurations from rank-3 fixtures
    KQ2 = 6
    RQ2 = Ring()
    us = [2, 3, 5]
    UsQ = []
    for j, uj in enumerate(us):
        Uj = [RQ2.el(0)] * (KQ2 + 1)
        Uj[0] = RQ2.el(uj)
        Uj[1] = RQ2.el((j + 1) * uj)
        UsQ.append(Uj)
    gQ2 = [RQ2.el(0)] * (KQ2 + 1)
    gQ2[0] = RQ2.el(1)
    gQ2[1] = RQ2.el(1)
    netQ3 = TateNet(UsQ, gQ2, KQ2, RQ2)
    print("\nRank-3 generic rational branch (u=(2,3,5), K=6):")
    vs3 = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 0), (1, 1, 1),
           (2, 1, 1), (1, 1, -1), (2, -1, 0)]
    for v in vs3:
        Wv = netQ3.W(v)
        C3 = netQ3.C(3, v)
        C5 = netQ3.C(5, v)
        print(f"  v={v}: ord(W_v)={s_val_str(Wv, KQ2)}, ord(C_3v)={s_val_str(C3, KQ2)}, "
              f"ord(C_5v)={s_val_str(C5, KQ2)}")
        check(s_val(Wv) == 0 and s_val(C3) == 0 and s_val(C5) == 0,
              f"rank3 generic rational valuations zero for v={v}")
        for b in (3, 5):
            Wbv = netQ3.W(vscalar(b, v))
            prod = s_mul(Wv, netQ3.C(b, v), KQ2, RQ2)
            check(s_eq(Wbv, prod), f"rank3 Q W_{b}v=W_v C_bv v={v},b={b}")
    # paired branch (U_j -> U_j^{-1}) exact identities
    UsQinv = [s_inv(Uj, KQ2, RQ2) for Uj in UsQ]
    netQ3m = TateNet(UsQinv, gQ2, KQ2, RQ2)
    for v in vs3:
        D = netQ3.D(v)
        sign = RQ2.el(-1 if ((1 - D) & 1) else 1)
        lhs = netQ3m.W(v)
        rhs = s_scale(netQ3.W(v), sign, RQ2)
        check(s_eq(lhs, rhs),
              f"paired-branch W_v(U^-1)=(-1)^(1-D_v)W_v(U), v={v}, D={D}")
        for b in (3, 5):
            check(s_eq(netQ3m.C(b, v), netQ3.C(b, v)),
                  f"paired-branch C_{b},{v} invariant")
    print("  Rank-3 paired-branch (U -> U^{-1}) identities pass (W sign, C invariant).")
    return


# ----------------------------------------------------------------------------
# TEST 2: Support branches and quotient b-torsion branches
# ----------------------------------------------------------------------------
def test_support_and_torsion():
    section("2. SUPPORT BRANCHES (W_v VANISHING) VS QUOTIENT b-TORSION BRANCHES")
    K = 12
    # (a) F_13, u=2 has order 12; v=12 gives Z(0)=1, W_12 positive valuation
    R = Ring(p=13)
    u = 2
    U = [R.el(0)] * (K + 1)
    U[0] = R.el(u)
    U[1] = R.el(u)
    g = [R.el(0)] * (K + 1)
    g[0] = R.el(1)
    g[1] = R.el(1)
    net = TateNet([U], g, K, R)
    print("\nF_13, u=2 (order 12), U(t)=2(1+t), K=12:")
    v = 12
    Wv = net.W((v,))
    C3 = net.C(3, (v,))
    C5 = net.C(5, (v,))
    print(f"  SUPPORT v=12 (u^v=1): ord(W_12)={s_val_str(Wv, K)}, ord(C_3,12)={s_val_str(C3, K)}, "
          f"ord(C_5,12)={s_val_str(C5, K)}")
    print(f"    first nonzero coeffs: W_12 leading={s_lead(Wv)}, "
          f"C_3,12 leading={s_lead(C3)}, C_5,12 leading={s_lead(C5)}")
    check(s_val(Wv) == 1, "support branch F13 u=2 v=12: ord(W_12)=1")
    check(s_val(C3) == 0 and s_val(C5) == 0,
          "support branch: quotient valuations stay 0 at Z=1")
    # endpoint identity C_{b,v}(0)=b X_v(0)^{l_b}, X_v(0)=-W_{v+e}(0)W_{v-e}(0)
    for b in (3, 5):
        Wp = net.W((v + 1,))
        Wm = net.W((v - 1,))
        X0 = R.el(-Wp[0] * Wm[0])
        lb = (b * b - 1) // 2
        rhs = R.el(b * pow(X0, lb, 13))
        Cbv = net.C(b, (v,))
        print(f"  endpoint identity b={b}: C(0)={Cbv[0]}, b*X0^l_b={rhs}, X0={X0}")
        check(Cbv[0] == rhs, f"endpoint identity C_{b},12(0)=b X^l_b")
    # W_{b v} valuation equals ord(W_v)+ord(C_bv)
    for b in (3, 5):
        Wbv = net.W((b * v,))
        Cbv = net.C(b, (v,))
        print(f"  b={b}: ord(W_{b}v)={s_val_str(Wbv, K)} = ord(W_v)+ord(C_bv)="
              f"{s_val_str(Wv,K)}+{s_val_str(Cbv,K)}")
        check(s_val(Wbv) == s_val(Wv) + s_val(Cbv),
              f"valuation additivity W_{b}v=W_v C_bv at support v=12,b={b}")

    # generic nearby v=11: all zero
    for vv in (1, 2, 4, 6, 11):
        Wvv = net.W((vv,))
        C3v = net.C(3, (vv,))
        C5v = net.C(5, (vv,))
        # vv=4 has u^4=3, a nontrivial cube root -> C3 positive
        print(f"  v={vv}: Z(0)={2**vv % 13}, ord(W)={s_val_str(Wvv,K)}, "
              f"ord(C3)={s_val_str(C3v,K)}, ord(C5)={s_val_str(C5v,K)}")
    check(s_val(net.W((1,))) == 0 and s_val(net.C(3, (1,))) == 0,
          "v=1 generic branch all zero")

    # (b) Quotient b-torsion branch: F13 u=2, v=4 => Z(0)=3 primitive cube root
    print("\nF_13, u=2, v=4 (Z(0)=2^4=3 is primitive cube root):")
    v = 4
    Wv = net.W((v,))
    C3 = net.C(3, (v,))
    C5 = net.C(5, (v,))
    print(f"  QUOTIENT TORSION v=4: ord(W_4)={s_val_str(Wv,K)}, "
          f"ord(C_3,4)={s_val_str(C3,K)}, ord(C_5,4)={s_val_str(C5,K)}")
    print(f"    first nonzero coeffs: W_4 leading={s_lead(Wv)}, "
          f"C_3,4 leading={s_lead(C3)}, C_5,4 leading={s_lead(C5)}")
    check(s_val(Wv) == 0, "v=4: W_4 has nonzero constant term")
    check(s_val(C3) == 1, "v=4: C_3,4 has valuation 1 (nontrivial cube root)")
    check(s_val(C5) == 0, "v=4: C_5,4 has valuation 0 (3^5 != 1)")
    W12 = net.W((12,))
    check(s_val(W12) == s_val(Wv) + s_val(C3),
          "v=4: ord(W_12)=ord(W_4)+ord(C_3,4)=1")

    # tuned U(t)=2(1+t^2): Z^3-1=(1+t^2)^12-1 has valuation 2
    U2 = [R.el(0)] * (K + 1)
    U2[0] = R.el(2)
    U2[2] = R.el(2)
    net2 = TateNet([U2], g, K, R)
    print("  Tuned tangent U(t)=2(1+t^2), v=4:")
    print(f"    ord(W_4)={s_val_str(net2.W((4,)),K)}, "
          f"ord(C_3,4)={s_val_str(net2.C(3,(4,)),K)}, "
          f"C_3,4 leading={s_lead(net2.C(3,(4,)))}")
    check(s_val(net2.W((4,))) == 0 and s_val(net2.C(3, (4,))) == 2,
          "tuned quotient tangency gives ord(C_3,4)=2, ord(W_4)=0")

    # (c) F_11, u=3 order 5, v=1, b=5 nontrivial 5th root
    R11 = Ring(p=11)
    U11 = [R11.el(0)] * (K + 1)
    U11[0] = R11.el(3)
    U11[1] = R11.el(3)
    net11 = TateNet([U11], g, K, R11)
    print("\nF_11, u=3 (order 5), U=3(1+t), v=1, K=12:")
    W1 = net11.W((1,))
    C5 = net11.C(5, (1,))
    C3 = net11.C(3, (1,))
    print(f"  ord(W_1)={s_val_str(W1,K)}, ord(C_5,1)={s_val_str(C5,K)}, "
          f"ord(C_3,1)={s_val_str(C3,K)}")
    print(f"    first nonzero coeffs: W_1 leading={s_lead(W1)}, "
          f"C_5,1 leading={s_lead(C5)}, C_3,1 leading={s_lead(C3)}")
    check(s_val(W1) == 0, "F11 v=1: ord(W_1)=0")
    check(s_val(C5) == 1, "F11 v=1: ord(C_5,1)=1 (3 is primitive 5th root)")
    check(s_val(C3) == 0, "F11 v=1: ord(C_3,1)=0")
    check(s_val(net11.W((5,))) == 1 and s_val(net11.W((1,))) + s_val(C5) == 1,
          "F11: W_5=W_1 C_5,1 valuation 1")

    # (d) rank-3 support with exact cancellation of first derivative (F_101)
    R101 = Ring(p=101)
    us = [2, 3, 6]  # u1*u2/u3 = 1; distinct up to inversion, none +-1
    def make_unit(u, coeffs, K, R):
        out = [R.el(0)] * (K + 1)
        # u * (1 + sum coeffs[k] t^k)
        base = [R.el(0)] * (K + 1)
        base[0] = R.el(1)
        for deg, c in enumerate(coeffs, start=1):
            if deg <= K:
                base[deg] = R.el(c)
        return s_scale(base, u, R)
    Us_generic = [make_unit(us[0], [1], K, R101),
                  make_unit(us[1], [1], K, R101),
                  make_unit(us[2], [1], K, R101)]
    Us_tuned = [make_unit(us[0], [1], K, R101),
                make_unit(us[1], [1], K, R101),
                make_unit(us[2], [2], K, R101)]
    g101 = [R101.el(0)] * (K + 1)
    g101[0] = R101.el(1)
    g101[1] = R101.el(1)
    net101g = TateNet(Us_generic, g101, K, R101)
    net101t = TateNet(Us_tuned, g101, K, R101)
    v = (1, 1, -1)
    Wg = net101g.W(v)
    Wt = net101t.W(v)
    print("\nF_101 rank-3 support u=(2,3,6), v=(1,1,-1), Z(0)=1:")
    print(f"  untuned a=(1,1,1): ord(W_v)={s_val_str(Wg,K)}, "
          f"ord(C_3,v)={s_val_str(net101g.C(3,v),K)}")
    print(f"  tuned   a=(1,1,2): ord(W_v)={s_val_str(Wt,K)}, "
          f"ord(C_3,v)={s_val_str(net101t.C(3,v),K)}")
    check(s_val(Wg) == 1, "rank3 support untuned: ord(W_v)=1")
    check(s_val(Wt) == 2, "rank3 support tuned: ord(W_v)=2")
    for netx in (net101g, net101t):
        for b in (3, 5):
            check(s_val(netx.C(b, v)) == 0, f"rank3 support quotient C_{b},v val=0")
            Wp = netx.W(vadd(v, evec(3)))
            Wm = netx.W(vadd(v, vscalar(-1, evec(3))))  # v - e
            X0 = R101.el(-Wp[0] * Wm[0])
            lb = (b * b - 1) // 2
            check(netx.C(b, v)[0] == R101.el(b * pow(X0, lb, 101)),
                  f"rank3 support endpoint identity b={b}")
    return


# ----------------------------------------------------------------------------
# TEST 3: Paired branches (negation) on special support/torsion branches
# ----------------------------------------------------------------------------
def test_paired_branches():
    section("3. PAIRED BRANCHES (U -> U^{-1}) ON SUPPORT / TORSION BRANCHES")
    K = 12
    for p, u, vs, bs in [(13, 2, [1, 2, 4, 12], [3, 5]),
                         (11, 3, [1, 2, 5], [3, 5]),
                         (19, 4, [1, 8, 9], [3, 5])]:
        R = Ring(p=p)
        U = [R.el(0)] * (K + 1)
        U[0] = R.el(u)
        U[1] = R.el(u)
        g = [R.el(0)] * (K + 1)
        g[0] = R.el(1)
        g[1] = R.el(1)
        netp = TateNet([U], g, K, R)
        netm = TateNet([s_inv(U, K, R)], g, K, R)
        print(f"\nF_{p}, u={u}, paired branches U(t) and U(t)^-1:")
        for v in vs:
            D = netp.D((v,))
            sign = R.el(-1 if ((1 - D) & 1) else 1)
            Wp = netp.W((v,))
            Wm = netm.W((v,))
            expected = s_scale(Wp, sign, R)
            check(s_eq(Wm, expected),
                  f"F{p} paired W_{v}: W(U^-1)=(-1)^(1-D)W(U), D={D}")
            check(s_val(Wm) == s_val(Wp),
                  f"F{p} paired W_{v}: valuations agree ({s_val_str(Wp,K)})")
            for b in bs:
                Cp = netp.C(b, (v,))
                Cm = netm.C(b, (v,))
                check(s_eq(Cm, Cp), f"F{p} paired C_{b},{v} invariant")
                check(s_val(Cm) == s_val(Cp),
                      f"F{p} paired C_{b},{v} valuations agree")
            print(f"  v={v}: D_v={D}, sign={int(sign)}, "
                  f"ord(W_v)={s_val_str(Wp,K)}, ord(C_3)={s_val_str(netp.C(3,(v,)),K)}, "
                  f"ord(C_5)={s_val_str(netp.C(5,(v,)),K)}")
    return


# ----------------------------------------------------------------------------
# TEST 4: Genuine chain summands (rank 1,2,3; Example 3.3; signed chain)
# ----------------------------------------------------------------------------
def fmt_vals(vals, K):
    return "(" + ",".join(s_val_str(x, K) for x in vals) + ")"


def test_chain_rank1():
    section("4. GENUINE CHAIN SUMMANDS: RANK-1 EXAMPLE 3.3 AND SIGNED CHAIN")
    K = 12
    p = 19
    R = Ring(p=p)
    u = 4  # order 9 mod 19
    U = [R.el(0)] * (K + 1)
    U[0] = R.el(u)
    U[1] = R.el(u)
    g = [R.el(0)] * (K + 1)
    g[0] = R.el(1)
    g[1] = R.el(1)
    net = TateNet([U], g, K, R)
    A = [0, 1, 4, 9]
    bsteps = [1, 3, 5]
    print(f"\nRank-1 Example 3.3 chain A={A}, b={bsteps}, F_{p}, u=4 (order 9), K={K}")
    print("  v | term vals (j=0..t-1) | Omega val | RHS factor vals [C_Mv, W_Mv+2, W_Ah v+1^2..] | RHS val | identity")
    for v in [0, 1, 2, 8, 9, 11, 17]:
        vt = (v,)
        omega, terms = chain_sum(net, A, bsteps, vt)
        rhs, CM, mid, facs = chain_rhs(net, A, vt)
        tvals = [t[0] for t in terms]
        rvals = [CM, mid] + [sq for _, sq in facs]
        same = s_eq(omega, rhs)
        check(same, f"rank1 Example3.3 chain identity Omega=RHS v={v}")
        print(f"  {v:2d} | {fmt_vals(tvals,K):17s} | {s_val_str(omega,K):9s} | "
              f"{fmt_vals(rvals,K):39s} | {s_val_str(rhs,K):7s} | {same}")
        # individual C and W factors in terms: record valuations separately
        cvals = [s_val(t[1]) for t in terms]
        wmid = [s_val(t[2]) for t in terms]
        # print details for endpoint cases
        if v in (1, 8, 9, 11, 17):
            print(f"       C_b,v vals={fmt_vals([t[1] for t in terms],K)}, "
                  f"W_mid vals={fmt_vals([t[2] for t in terms],K)}")
            if v == 8:
                check(s_val(terms[0][0]) == 0 and s_val(terms[1][0]) == 0
                      and s_val(terms[2][0]) == 2,
                      "v=8 before-combination term vals (0,0,2)")
                check(s_val(omega) == 3 and s_val(rhs) == 3,
                      "v=8 after-combination Omega val=3=RHS val")
                print(f"       Endpoint v=8: ord(W_9)=1, W_9 leading={s_lead(net.W((9,)))};")
                print(f"       before vals (0,0,2) -> after sum val 3; "
                      f"Omega leading={s_lead(omega)}, RHS leading={s_lead(rhs)}, "
                      f"coeffs equal={s_lead(omega)==s_lead(rhs)}.")
            if v == 1:
                check(all(s_val(t[0]) == 0 for t in terms),
                      "v=1 all individual terms val 0")
                check(s_val(omega) == 1 and s_val(rhs) == 1,
                      "v=1 sum val 1 = RHS val (exact constant cancellation)")
            if v == 11:
                # v=11 gives A2*v+e = 4*11+1 = 45 = 0 mod 9: term j=0 has W_45^2.
                check(s_val(net.W((A[2] * v + 1,))) == 1,
                      "v=11 factor W_{A2*v+e}=W_45 vanishes with val 1")
                check(s_val(terms[0][0]) == 2 and s_val(terms[1][0]) == 0
                      and s_val(terms[2][0]) == 0,
                      "v=11 before-combination term vals (2,0,0)")
                check(s_val(omega) == 3 and s_val(rhs) == 3,
                      "v=11 after-combination Omega val=3=RHS val")
            if v == 17:
                # v=17 = 8 mod 9 gives A1*v+e = 18 = 0 mod 9, mid index 155.
                check(s_val(net.W((A[1] * v + 1,))) == 1,
                      "v=17 endpoint factor W_{A1*v+e}=W_18 vanishes with val 1")
                check(s_val(terms[0][0]) == 0 and s_val(terms[1][0]) == 0
                      and s_val(terms[2][0]) == 2,
                      "v=17 before-combination term vals (0,0,2)")
                check(s_val(omega) == 3 and s_val(rhs) == 3,
                      "v=17 after-combination Omega val=3=RHS val")
        if v == 0:
            check(s_is_zero(net.W((0,))), "v=0 W_0 identically zero")
            check(s_val(omega) == 0 and s_val(rhs) == 0,
                  "v=0 Omega=RHS nonzero unit-level val 0")

    # Endpoint factors for v=17 (v=8 mod 9) and v=8
    print(f"\n  v=8:  W_9  has ord {s_val_str(net.W((9,)), K)}; "
          f"v=17: W_18 has ord {s_val_str(net.W((18,)), K)}")

    # Signed chain M=9 base-5 recoding: digits [-1,-3,1], steps [-1,-15,25]
    print("\nSigned chain M=9 base-5 recoding: A=[0,-1,-16,9], b=[-1,-15,25]")
    A_s = [0, -1, -16, 9]
    b_s = [-1, -15, 25]
    for v in [0, 1, 8, 9]:
        vt = (v,)
        omega, terms = chain_sum(net, A_s, b_s, vt)
        rhs, CM, mid, facs = chain_rhs(net, A_s, vt)
        tvals = [t[0] for t in terms]
        same = s_eq(omega, rhs)
        check(same, f"signed chain identity Omega=RHS v={v}")
        print(f"  v={v}: term vals={fmt_vals(tvals,K)}, Omega val={s_val_str(omega,K)}, "
              f"RHS val={s_val_str(rhs,K)}, identity={same}")
        if v == 1:
            check(s_is_zero(omega), "signed chain v=1: two surviving terms cancel to 0 mod t^13")
            check(s_is_zero(rhs), "signed chain v=1: RHS has W_0^2=0 identically")
            check(s_val(terms[0][0]) == 0 and s_val(terms[1][0]) == 0
                  and s_is_zero(terms[2][0]),
                  "signed chain v=1: nonzero terms val 0, third term zero (W_0^2)")
            print("    v=1 has A1*v+e=(-1)*1+1=0 => W_0=0; partial-zero immunity:")
            print("    two nonzero val-0 terms cancel identically; RHS contains W_0^2=0.")
        if v == 8:
            check(s_val(omega) == s_val(rhs),
                  "signed chain v=8 sum valuation equals RHS")
            check(s_lead(omega) == s_lead(rhs),
                  "signed chain v=8 sum leading coefficient equals RHS leading")
            print(f"    signed chain v=8 leading: Omega={s_lead(omega)}, RHS={s_lead(rhs)}")
    return


def test_chain_rank2_rank3():
    section("5. GENUINE CHAIN SUMMANDS: RANK-2 AND RANK-3 NODAL CHARACTER REDUCTION")
    K = 10
    p = 19
    R = Ring(p=p)
    g = [R.el(0)] * (K + 1)
    g[0] = R.el(1)
    g[1] = R.el(1)
    A = [0, 1, 4, 9]
    bsteps = [1, 3, 5]
    # rank2: nodal character s = v1 + 2 v2 (u1=4, u2=4^2=16)
    us2 = [4, 16]
    Us2 = []
    for uj in us2:
        Uj = [R.el(0)] * (K + 1)
        Uj[0] = R.el(uj)
        Uj[1] = R.el(uj)
        Us2.append(Uj)
    net2 = TateNet(Us2, g, K, R)
    print(f"\nRank-2 F_{p} u=(4,16), A={A}, b={bsteps}, K={K}")
    print("  v      | s=v1+2v2 mod9 | term vals | Omega val | RHS val | identity")
    vs2 = [(1, 0), (2, 0), (0, 2), (1, 1), (2, 3), (0, 4), (1, 4), (0, 3)]
    for v in vs2:
        s_char = (v[0] + 2 * v[1]) % 9
        omega, terms = chain_sum(net2, A, bsteps, v)
        rhs, CM, mid, facs = chain_rhs(net2, A, v)
        same = s_eq(omega, rhs)
        check(same, f"rank2 chain identity v={v}")
        tvals = [t[0] for t in terms]
        print(f"  {str(v):10s} | {s_char:2d} | {fmt_vals(tvals,K):10s} | "
              f"{s_val_str(omega,K):9s} | {s_val_str(rhs,K):7s} | {same}")
        # compare with rank1 v = representative with same s? valuation pattern
    # endpoint v=(0,4): s=8 => A1*v+e character 1*8+1=9=0 mod9
    v = (0, 4)
    Wshift = net2.W(vadd(v, evec(2)))
    print(f"  rank2 endpoint v=(0,4): shifted factor W_(1,4) has ord {s_val_str(Wshift,K)}; "
          f"Omega ord {s_val_str(chain_sum(net2,A,bsteps,v)[0],K)}, "
          f"RHS ord {s_val_str(chain_rhs(net2,A,v)[0],K)}")
    check(s_val(Wshift) == 1, "rank2 endpoint shifted W_(1,4) val 1")
    check(s_val(chain_sum(net2, A, bsteps, v)[0]) == 3,
          "rank2 endpoint Omega val 3 (cancellation across terms)")
    check(s_val(chain_rhs(net2, A, v)[0]) == 3, "rank2 endpoint RHS val 3")

    # rank3: u=(4,16,9) = 4^{1,2,4}; character s=v1+2v2+4v3 mod9
    us3 = [4, 16, 9]
    Us3 = []
    for uj in us3:
        Uj = [R.el(0)] * (K + 1)
        Uj[0] = R.el(uj)
        Uj[1] = R.el(uj)
        Us3.append(Uj)
    net3 = TateNet(Us3, g, K, R)
    print(f"\nRank-3 F_{p} u=(4,16,9)=4^(1,2,4), A={A}, b={bsteps}, K={K}")
    print("  v         | s=v1+2v2+4v3 mod9 | term vals | Omega val | RHS val | identity")
    vs3 = [(1, 0, 0), (2, 0, 0), (0, 0, 2), (1, 1, 1), (1, 0, 1), (0, 1, 1), (0, 0, 1)]
    for v in vs3:
        s_char = (v[0] + 2 * v[1] + 4 * v[2]) % 9
        omega, terms = chain_sum(net3, A, bsteps, v)
        rhs, CM, mid, facs = chain_rhs(net3, A, v)
        same = s_eq(omega, rhs)
        check(same, f"rank3 chain identity v={v}")
        tvals = [t[0] for t in terms]
        print(f"  {str(v):12s} | {s_char:2d} | {fmt_vals(tvals,K):10s} | "
              f"{s_val_str(omega,K):9s} | {s_val_str(rhs,K):7s} | {same}")
    v = (0, 0, 2)  # s=8, A1*s+1=9=0 mod9
    Wshift = net3.W(vadd(v, evec(3)))
    check(s_val(Wshift) == 1, "rank3 endpoint shifted W_(0,0,2)+e val 1")
    check(s_val(chain_sum(net3, A, bsteps, v)[0]) == 3,
          "rank3 endpoint Omega val 3")
    check(s_val(chain_rhs(net3, A, v)[0]) == 3, "rank3 endpoint RHS val 3")
    print("  Rank-2/3 factor valuations depend only on the nodal character s=v1+2v2(+4v3) mod9:")
    print("  U_j all in the order-9 subgroup, so Z_v(0)=4^s. Same (0,0,2)->3 pattern.")
    return


# ----------------------------------------------------------------------------
# TEST 6: Product truncation precision allocation identities (rings, Q, mod)
# ----------------------------------------------------------------------------
def random_like_series(K, R, v, seed=0):
    """Deterministic nonzero series with exact valuation v (v>=0)."""
    out = [R.el(0)] * (K + 1)
    if v > K:
        return out
    # deterministic coefficients
    out[v] = R.el(1 + (seed % 3))
    for i in range(v + 1, K + 1):
        out[i] = R.el((i * (i + seed + 1) + seed * seed + 2) % (R.mod if not R.q else 97))
    if R.q:
        out[v] = Fraction(1 + (seed % 3))
        for i in range(v + 1, K + 1):
            out[i] = Fraction((i + seed) % 5 - 2)
    return out


def test_precision_allocation():
    section("6. PRODUCT PRECISION ALLOCATION: EXACT IDENTITIES AND COUNTEREXAMPLES")
    # (a) nonnegative valuations over F_101
    K = 10
    R = Ring(p=101)
    print("\n(a) Nonnegative valuations over F_101, K=10")
    cases = [[0, 0, 0], [1, 2, 0, 3], [2, 0, 0], [3, 4], [1, 1, 1]]
    for ci, vals in enumerate(cases):
        factors = [random_like_series(K, R, v, seed=10 * ci + i) for i, v in enumerate(vals)]
        full = s_one(K, R)
        for f in factors:
            full = s_mul(full, f, K, R)
        Ms = precision_alloc(vals, K)
        rec = truncated_series_product(factors, Ms, K, R)
        ok = s_eq(full, rec)
        check(ok, f"precision allocation exact for vals={vals}, M={Ms}")
        # common K reconstruction
        recK = truncated_series_product(factors, [K] * len(factors), K, R)
        check(s_eq(full, recK), f"common-K exact vals={vals}")
        print(f"  vals={vals}: V={sum(vals)}, M_i={Ms}, exact={ok}, "
              f"precisions saved={[K - m for m in Ms]}")
        # under-truncation by one on a factor with M_i > v_i must fail somewhere
        if any(Ms[i] > vals[i] for i in range(len(vals))):
            # choose first factor i with saving, reduce M_i by 1
            i = next(i for i in range(len(vals)) if Ms[i] > vals[i])
            Ms_bad = Ms[:]
            Ms_bad[i] -= 1
            bad = truncated_series_product(factors, Ms_bad, K, R)
            if vals == [0, 0, 0]:
                continue
            # It can fail only if the coefficient at M_i and min others is nonzero;
            # check and report; construct guaranteed failure separately below.
        # check productivity when all M_i < v_i -> full product zero mod t^{K+1}
        if sum(vals) > K:
            check(s_is_zero(full), f"sum vals={sum(vals)}>K gives zero product mod t^{{K+1}}")
            check(s_is_zero(rec), f"all factors truncated to zero still gives zero")
    # guaranteed sharp counterexample for under-truncation by one
    print("\n  Sharpness test: F1=t (val 1), F2=1+3t^4+7t^5 (val 0), K=5")
    # vals=[1,0], K=5 => M1=5, M2=4. Product degree 5 needs F2[4] (with F1[1]); reducing F2 to 3 fails.
    f1 = s_from_pairs([(1, 1)], 5, R)  # t
    f2 = s_from_pairs([(0, 1), (4, 3), (5, 7)], 5, R)
    full = s_mul(f1, f2, 5, R)
    ok_M = truncated_series_product([f1, f2], [5, 4], 5, R)
    bad_M = truncated_series_product([f1, f2], [5, 3], 5, R)
    check(s_eq(full, ok_M) and not s_eq(full, bad_M),
          "M_i formula sharp: reducing unit factor by 1 loses t^5 coeff")
    print(f"    full={full}, M=[5,4] gives {ok_M}, M=[5,3] gives {bad_M} (differs).")
    check(full[5] != 0 and bad_M[5] == 0,
          "under-truncation loses coefficient at exact degree K=5")

    # (b) Zero valuations no saving
    print("\n(b) Zero valuations: no saving (generic all-middle case)")
    vals0 = [0] * 5
    Ms0 = precision_alloc(vals0, 1000)
    print(f"  5 factors with vals={vals0}, K=1000 => M_i={Ms0}")
    check(all(M == 1000 for M in Ms0), "zero valuations give M_i=K for every factor")

    # (c) Negative valuations (Laurent series) over Q
    print("\n(c) Negative valuations over Q: precision M_i=K-sum_{j!=i}v_j INCREASES")
    RQ = Ring()
    K = 5
    # F1 = t^-2 + 1 + t, v1=-2; F2 = t + 2t^2 + 3t^3 + 4t^4 + 5t^5 + 6t^6 + 7t^7, v2=1
    # F3 = 1 - t + 2t^2, v3=0
    f1 = { -2: Fraction(1), 0: Fraction(1), 1: Fraction(1), 2: Fraction(1), 3: Fraction(1),
           4: Fraction(1), 5: Fraction(1), 6: Fraction(1), 7: Fraction(1) }
    f2 = { i: Fraction(i + 1) for i in range(1, 8) }
    f3 = { 0: Fraction(1), 1: Fraction(-1), 2: Fraction(2), 3: Fraction(1), 4: Fraction(1),
           5: Fraction(1), 6: Fraction(1), 7: Fraction(1) }
    vals = [-2, 1, 0]
    V = sum(vals)
    Ms = precision_alloc(vals, K)
    print(f"  Laurent factors vals={vals}, K={K} => V={V}, M_i={Ms}")
    check(Ms == [5 - (1 + 0), 5 - (-2 + 0), 5 - (-2 + 1)], "negative valuation M_i formula")
    check(Ms == [4, 7, 6], "M_i=[4,7,6] for vals=[-2,1,0],K=5")
    # full product terms up to degree K
    prod = {}
    for f in (f1, f2, f3):
        prod = laurent_mul(prod, f, K, RQ) if prod else dict(f)
    # Wait first assignment: compute directly
    prod = f1
    prod = laurent_mul(prod, f2, K, RQ)
    prod = laurent_mul(prod, f3, K, RQ)
    # truncated factors with M_i
    tfactors = [laurent_trunc(f, v, M, RQ) for f, v, M in zip((f1, f2, f3), vals, Ms)]
    rec = tfactors[0]
    rec = laurent_mul(rec, tfactors[1], K, RQ)
    rec = laurent_mul(rec, tfactors[2], K, RQ)
    # compare terms degree <=K (values may include degree <=K only; terms >K discarded)
    def dict_le(d, K):
        return {n: c for n, c in d.items() if n <= K and c != 0}
    full_le = dict_le(prod, K)
    rec_le = dict_le(rec, K)
    check(full_le == rec_le, "Laurent product agrees through degree K with M_i=[4,7,6]")
    # common-K truncation (all factors to degree K) fails
    tK = [laurent_trunc(f, v, K, RQ) for f, v in zip((f1, f2, f3), vals)]
    recK = laurent_mul(laurent_mul(tK[0], tK[1], K, RQ), tK[2], K, RQ)
    recK_le = dict_le(recK, K)
    diff = {n: (full_le.get(n, Fraction(0)) - recK_le.get(n, Fraction(0)))
            for n in range(-3, K + 1) if full_le.get(n, 0) != recK_le.get(n, 0)}
    print(f"  Common-K truncation differs at exponents/coeffs: {diff}")
    check(len(diff) > 0, "negative-valuation example: common-K truncation fails")
    print("  (F1 has t^-2 so F2 coeff at t^7 and F3 at t^6 are needed for degree 5.)")

    # (d) Zero-divisor ring Z/9Z and Z/25Z
    print("\n(d) Zero-divisor rings Z/9Z and Z/25Z: lower-bound valuation lemma still exact")
    for mod in (9, 25):
        Rm = Ring(mod=mod)
        K = 7
        # v=[1,0,2]; leading coeffs may be zero divisors (3 mod 9 / 5 mod25)
        f1 = [0] * (K + 1)
        f1[1] = 3 % mod
        f1[2] = 1 % mod
        f1[4] = (mod - 1) % mod
        f2 = [0] * (K + 1)
        f2[0] = 2 % mod
        f2[1] = 3 % mod
        f2[5] = 1 % mod
        f3 = [0] * (K + 1)
        f3[2] = 1 % mod
        f3[3] = 1 % mod
        f3[6] = 2 % mod
        vals = [1, 0, 2]
        full = s_mul(s_mul(f1, f2, K, Rm), f3, K, Rm)
        Ms = precision_alloc(vals, K)
        rec = truncated_series_product([f1, f2, f3], Ms, K, Rm)
        ok = s_eq(full, rec)
        check(ok, f"Z/{mod}Z lower-bound valuation allocation exact M={Ms}")
        print(f"  Z/{mod}Z vals={vals}, M={Ms}: exact={ok}; full={full}")
        # under-truncate f2 by 1 (M=5 ->4) from K=7, vals [1,0,2]: M2=7-(1+2)=4
        # Actually Ms = [7-(0+2)=5, 7-(1+2)=4, 7-(1+0)=6]
        check(Ms == [5, 4, 6], f"Z/{mod}Z Ms=[5,4,6]")
        bad = truncated_series_product([f1, f2, f3], [5, 3, 6], K, Rm)
        # difference at degree 7? f1(t^1)*f2(t^5? no) ... f2[4] with f1[1] f2? f3[2] total 7:
        # f1[1]*f2[4]? f2[4]=0 in our f2; adjust f2[4] to nonzero to make sharp
        f2[4] = 1 % mod
        full2 = s_mul(s_mul(f1, f2, K, Rm), f3, K, Rm)
        rec2 = truncated_series_product([f1, f2, f3], Ms, K, Rm)
        bad2 = truncated_series_product([f1, f2, f3], [5, 3, 6], K, Rm)
        check(s_eq(full2, rec2) and not s_eq(full2, bad2),
              f"Z/{mod}Z sharp under-truncation difference")
        print(f"    with f2[4] nonzero: M exact={s_eq(full2,rec2)}, M2-1 fails={not s_eq(full2,bad2)}")

    # (e) Actual genuine factor products, common-K vs factorwise
    print("\n(e) Actual chain-factor product: common-K vs factorwise precision")
    K = 12
    R = Ring(p=19)
    u = 4
    U = [R.el(0)] * (K + 1)
    U[0] = R.el(u)
    U[1] = R.el(u)
    g = [R.el(0)] * (K + 1)
    g[0] = R.el(1)
    g[1] = R.el(1)
    net = TateNet([U], g, K, R)
    # Product RHS of Example 3.3 at v=8: C_{9,8} * W_{74} * W_{33}^2 * W_{9}^2
    v = 8
    CM = net.C(9, (v,))
    W74 = net.W((9 * v + 2,))
    W33 = net.W((4 * v + 1,))
    W9 = net.W((1 * v + 1,))
    W33sq = s_mul(W33, W33, K, R)
    W9sq = s_mul(W9, W9, K, R)
    factors = [CM, W74, W33sq, W9sq]
    labels = ["C_9,8", "W_74", "W_33^2", "W_9^2"]
    vals = [s_val(f) for f in factors]
    Ms = precision_alloc(vals, K)
    full = s_one(K, R)
    for f in factors:
        full = s_mul(full, f, K, R)
    rec = truncated_series_product(factors, Ms, K, R)
    recK = truncated_series_product(factors, [K] * len(factors), K, R)
    print(f"  K={K}, factors={labels}")
    print(f"  valuations={vals}, total V={sum(vals)}, M_i={Ms}, saved coeffs={[K-m for m in Ms]}")
    print(f"  exact product = common-K = factorwise: {s_eq(full, recK) and s_eq(full, rec)}")
    check(s_eq(full, recK) and s_eq(full, rec), "actual chain-factor product exact")
    check(vals == [1, 0, 0, 2], "actual chain-factor valuations [1,0,0,2]")
    check(Ms == [10, 9, 9, 11], "actual chain-factor precisions [10,9,9,11]")
    # Compare with RHS/Omega series from chain to tie it to genuine summand
    rhs, _, _, _ = chain_rhs(net, [0, 1, 4, 9], (v,))
    check(s_eq(full, rhs), "product equals chain RHS series")
    return


def test_two_factor_support():
    section("6f. TWO-FACTOR SUPPORT PRODUCT (F_13, u=2, v=12): W_12*C_3,12=W_36")
    K = 12
    R = Ring(p=13)
    u = 2
    U = [R.el(0)] * (K + 1)
    U[0] = R.el(u)
    U[1] = R.el(u)
    g = [R.el(0)] * (K + 1)
    g[0] = R.el(1)
    g[1] = R.el(1)
    net = TateNet([U], g, K, R)
    v = 12
    W12 = net.W((v,))
    C3 = net.C(3, (v,))
    W36 = net.W((36,))
    vals = [s_val(W12), s_val(C3)]
    Ms = precision_alloc(vals, K)
    rec = truncated_series_product([W12, C3], Ms, K, R)
    rec_bad = truncated_series_product([W12, C3], [K, K - 2], K, R)
    print(f"  F_13 u=2 v=12: ord(W_12)={vals[0]}, ord(C_3,12)={vals[1]}, "
          f"M={Ms} (K={K})")
    print(f"  factorwise exact={s_eq(W36, rec)}; "
          f"under-truncating C to K-2 fails={not s_eq(W36, rec_bad)}")
    check(vals == [1, 0], "F13 support W_12*C_3,12 vals=[1,0]")
    check(Ms == [K, K - 1], "F13 support precision [12,11]")
    check(s_eq(W36, rec), "F13 W_12*C_3,12 factorwise exact mod t^13")
    check(not s_eq(W36, rec_bad), "F13 W_12*C_3,12 under-truncation by one fails")
    # scaling check: if same support tangency gives W_12 val m>1 via U=2(1+t^m)?
    for m in (1, 2, 3):
        Um = [R.el(0)] * (K + 1)
        Um[0] = R.el(2)
        if m <= K:
            Um[m] = R.el(2)
        netm = TateNet([Um], g, K, R)
        Wm = netm.W((12,))
        Cm = netm.C(3, (12,))
        vals_m = [s_val(Wm), s_val(Cm)]
        Ms_m = precision_alloc(vals_m, K)
        full_m = s_mul(Wm, Cm, K, R)
        rec_m = truncated_series_product([Wm, Cm], Ms_m, K, R)
        check(s_val(Wm) == m and s_val(Cm) == 0 and Ms_m == [K, K - m]
              and s_eq(full_m, rec_m),
              f"tangency order m={m}: vals [m,0], M=[K,K-m], exact")
        print(f"  tangency U=2(1+t^{m}): vals={vals_m}, M={Ms_m}, exact={s_eq(full_m,rec_m)}")
    return


# ----------------------------------------------------------------------------
# TEST 7: Cost accounting on paper parameters (exact integer calculations)
# ----------------------------------------------------------------------------
def test_cost_accounting():
    section("7. COST ACCOUNTING: LEVELS, FREQUENCY EXPONENT, PARAMETER SCALES")
    # Paper parameter rules (search.tex eq parameters), exact integers for small n
    print("Paper parameters (search.tex): a=ceil(sqrt n), d=ceil(sqrt(12n/ceil(log2 n))), g=ceil(a/d),")
    print("A_rad=2^ceil(n/(2a)), B=A_rad^2+1, Y=B^g, K>=max(4Y^2,128 s^2(e0+1)).")
    print("Number of low-level tables <=2g+2, N_f<=SM (B^2 n^{O(1)})^{2g}<=SM Y^4.")
    print("Generic all-middle group: every factor valuation 0 => M_i=K, zero saving.")
    for n in (64, 128, 256):
        a = math.isqrt(n)
        if a * a < n:
            a += 1
        log2n = math.ceil(math.log2(n))
        d = math.isqrt((12 * n + log2n - 1) // log2n)
        while d * d * log2n < 12 * n:
            d += 1
        g = (a + d - 1) // d
        Arad = 1 << ((n + 2 * a - 1) // (2 * a))
        B = Arad * Arad + 1
        Y = B ** g
        K0 = 4 * Y * Y
        # max number of factors in a summand (unsigned chain: h0<=4d-1, h1<=d)
        max_factors = 5 * d - 1
        V_if_all_simple = max_factors  # if every factor had simple zero (hypothetical)
        # To shave one base-B digit from k-range proportional to K, need roughly
        # K' <= K/B, i.e., V >= K(1-1/B); compare V_if_all_simple/K.
        ratio = V_if_all_simple / K0
        # Hypothetical frequency exponent delta in N_f=Y^{4-delta}: leading const sqrt(2*(6-delta))
        print(f"  n={n:3d}: a={a}, d={d}, g={g}, B={B if B < 10**12 else '~2^'+str(B.bit_length())}, "
              f"max_factors~{max_factors}, K_min=4Y^2, V/K_min={ratio:.3e}")
    print("  Because V/K = O(d/Y^2)=2^{-Theta(sqrt(n log n))}, one base-B digit cannot")
    print("  be removed uniformly; delta=0, leading constant sqrt(12) unchanged.")
    print("  Speculative map only (not realized): N_f exponent delta would change the")
    print("  local coefficient 6 to 6-delta, giving min_alpha((6-delta)/alpha+alpha/2)=sqrt(2(6-delta)):")
    for delta in (0, 0.5, 1, 2, 4):
        print(f"    delta={delta}: hypothetical leading constant sqrt(2*(6-delta)) = "
              f"{math.sqrt(2*(6-delta)):.6f}")
    # tiny toy level count illustration
    print("\nTiny toy k-range level count (B=5), showing boundary effect only at toy K:")
    B = 5
    for Ktoy, Vtoy in [(12, 0), (12, 3), (100, 3), (1000, 5)]:
        def lvl(Kx):
            # middle j=0, bound |k| <= 1 + 2K
            C = 1 + 2 * Kx
            m = 0
            p = 1
            while p < 2 * C + 1:
                p *= B
                m += 1
            return m
        print(f"  K={Ktoy}, V={Vtoy}: levels(K)={lvl(Ktoy)}, levels(K-V)={lvl(Ktoy - Vtoy)}")
    return


# ----------------------------------------------------------------------------
# MAIN
# ----------------------------------------------------------------------------
def main():
    print("C11-07 quotient vs ordinary-net precision: exact toy tests")
    print("Exact arithmetic: Q, F_p, Z/9Z, Z/25Z; truncated series mod t^{K+1}.")
    test_theta_identities()
    test_support_and_torsion()
    test_paired_branches()
    test_chain_rank1()
    test_chain_rank2_rank3()
    test_precision_allocation()
    test_two_factor_support()
    test_cost_accounting()

    section("SUMMARY")
    print(f"Assertions passed: {N_PASS}")
    print(f"Assertions failed: {N_FAIL}")
    if FAIL_MSGS:
        print("Failures:")
        for m in FAIL_MSGS:
            print("  -", m)
    print("\nExact valuation findings (summary):")
    print("1. Generic branch: ord_t(W_v)=0 and ord_t(C_{b,v})=0 for every relevant")
    print("   nonzero index v (theta constant 1-Z_v(0)!=0; HH_b constant Q_b(Z_v(0))!=0).")
    print("2. Support branch Z_v(0)=1: ord(W_v)>=1 (typically 1; tangencies tunable),")
    print("   while ord(C_{b,v})=0 and C_{b,v}(0)=b X_v(0)^{l_b} != 0.")
    print("3. Quotient b-torsion branch Z_v(0)^b=1, Z_v(0)!=1 (requires nontrivial")
    print("   b-th root of unity in k^*, i.e. gcd(b,p-1)>1): ord(C_{b,v})>=1,")
    print("   while ord(W_v)=0. For prime-field k with gcd(b,p-1)=1, ord(C)=0 always.")
    print("4. Paired branches U->U^{-1}: W_v flips by (-1)^{1-D_v}, C_{b,v} invariant;")
    print("   valuations identical. No positive valuation is created by pairing.")
    print("5. Genuine chain combinations (Example 3.3, signed chain, rank 2/3) satisfy")
    print("   Omega=RHS to t^{K+1}; individual terms can have val 0 while exact")
    print("   cancellations raise the summed valuation (e.g. (0,0,2)->3), but this is")
    print("   a sum-level identity on special support strata, not a generic factor")
    print("   valuation and not uniform in the all-middle configuration.")
    print("6. Factorwise product precision M_i=K-sum_{j!=i} nu_j is exact for arbitrary")
    print("   integer nu_i (zero/negative included; negative increases required depth).")
    print("   Generic all-middle: nu_i=0 => M_i=K; even if all factors vanished simply,")
    print("   sum nu_i=O(d) << K=Omega(Y^2), changing no base-B digit level / N_f~Y^4.")
    print("\nVerdict: STOP straightforward precision-allocation proposal (C11-07 rule).")
    elapsed = time.perf_counter() - T_START
    print(f"Runtime: {elapsed:.3f} s")
    return 0 if N_FAIL == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
