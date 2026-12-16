#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
c11_finite_order_cancellation_toy.py -- C11-29

Exact study of vanishing Gaussian sums detected by finite-order affine
lattice actions phi(z) = U z + t (orders 3, 4, 6 and mixed order 6 beyond
involutions).

Deterministic.  Every vanishing/cancellation decision uses exact rational
(Fraction) arithmetic.  mpmath is used only for independent high-precision
finite-sum controls.  No O(n^(1/3)) / practical-ECDLP claim is made.
"""

import sys
import time
import math
import cmath
import itertools
from fractions import Fraction as Fr

try:
    import mpmath as mp
    mp.mp.dps = 80
except Exception as exc:  # pragma: no cover
    raise RuntimeError("mpmath required for controls") from exc

T0 = time.perf_counter()


# ===========================================================================
# 0. Exact rational polynomial and matrix utilities
# ===========================================================================

class Poly:
    """Quadratic polynomial in s variables over Q (monomial keys sorted tuples)."""
    __slots__ = ("s", "terms")

    def __init__(self, s, terms=None):
        self.s = s
        self.terms = {}
        if terms:
            for k, v in terms.items():
                v = Fr(v)
                if v:
                    self.terms[tuple(sorted(k))] = v

    @staticmethod
    def const(s, c):
        return Poly(s, {(): Fr(c)})

    @staticmethod
    def lin(s, i, c):
        return Poly(s, {(i,): Fr(c)})

    @staticmethod
    def sq(s, i, c):
        return Poly(s, {(i, i): Fr(c)})

    @staticmethod
    def cross(s, i, j, c):
        assert i != j
        return Poly(s, {tuple(sorted((i, j))): Fr(c)})

    def get(self, key):
        return self.terms.get(tuple(sorted(key)), Fr(0))

    def is_zero(self):
        return not self.terms

    def __add__(self, other):
        if not isinstance(other, Poly):
            other = Poly.const(self.s, other)
        assert self.s == other.s
        out = Poly(self.s, dict(self.terms))
        for k, v in other.terms.items():
            nv = out.terms.get(k, Fr(0)) + v
            if nv:
                out.terms[k] = nv
            else:
                out.terms.pop(k, None)
        return out

    def __neg__(self):
        return Poly(self.s, {k: -v for k, v in self.terms.items()})

    def __sub__(self, other):
        if not isinstance(other, Poly):
            other = Poly.const(self.s, other)
        return self + (-other)

    def __mul__(self, scalar):
        if isinstance(scalar, Poly):
            raise TypeError("Poly*Poly not used")
        scalar = Fr(scalar)
        if scalar == 0:
            return Poly(self.s)
        return Poly(self.s, {k: v * scalar for k, v in self.terms.items()})

    __rmul__ = __mul__

    def eval(self, z):
        tot = Fr(0)
        for key, coef in self.terms.items():
            if len(key) == 0:
                m = Fr(1)
            elif len(key) == 1:
                m = Fr(z[key[0]])
            elif key[0] == key[1]:
                m = Fr(z[key[0]]) ** 2
            else:
                m = Fr(z[key[0]]) * Fr(z[key[1]])
            tot += coef * m
        return tot


def poly_from_affine_square(s, vec, const):
    """Exact square of affine form sum_i vec[i] z_i + const."""
    cv = [Fr(x) for x in vec]
    cc = Fr(const)
    terms = {(): cc * cc}
    for i in range(s):
        if cv[i]:
            terms[(i,)] = terms.get((i,), Fr(0)) + 2 * cc * cv[i]
            terms[(i, i)] = terms.get((i, i), Fr(0)) + cv[i] * cv[i]
    for i in range(s):
        for j in range(i + 1, s):
            if cv[i] and cv[j]:
                terms[(i, j)] = terms.get((i, j), Fr(0)) + 2 * cv[i] * cv[j]
    return Poly(s, terms)


def square_poly_affine(p):
    """Square of a polynomial of degree <=1 (const + linear)."""
    s = p.s
    c = p.get(())
    lin = [p.get((i,)) for i in range(s)]
    out = {(): c * c}
    for i in range(s):
        if lin[i]:
            out[(i,)] = out.get((i,), Fr(0)) + 2 * c * lin[i]
            out[(i, i)] = out.get((i, i), Fr(0)) + lin[i] * lin[i]
    for i in range(s):
        for j in range(i + 1, s):
            if lin[i] and lin[j]:
                out[(i, j)] = out.get((i, j), Fr(0)) + 2 * lin[i] * lin[j]
    return Poly(s, out)


def compose_affine(poly, U, t):
    """Return poly(U z + t). U is s x s rows, t length s."""
    s = poly.s
    assert len(U) == s and all(len(row) == s for row in U)
    assert len(t) == s
    affines = []
    for i in range(s):
        affines.append(([Fr(x) for x in U[i]], Fr(t[i])))

    def amul(a, b):
        av, ac = a
        bv, bc = b
        d = {(): ac * bc}
        for i in range(s):
            v = ac * bv[i] + bc * av[i]
            if v:
                d[(i,)] = d.get((i,), Fr(0)) + v
        for i in range(s):
            if not av[i]:
                continue
            for j in range(s):
                if not bv[j]:
                    continue
                key = (i, j) if i <= j else (j, i)
                d[key] = d.get(key, Fr(0)) + av[i] * bv[j]
        return d

    out = {}

    def add(key, val):
        if val:
            nv = out.get(key, Fr(0)) + val
            if nv:
                out[key] = nv
            else:
                out.pop(key, None)

    for key, coef in poly.terms.items():
        if len(key) == 0:
            add((), coef)
        elif len(key) == 1:
            av, ac = affines[key[0]]
            add((), coef * ac)
            for i in range(s):
                if av[i]:
                    add((i,), coef * av[i])
        elif key[0] == key[1]:
            for k, v in amul(affines[key[0]], affines[key[0]]).items():
                add(k, coef * v)
        else:
            for k, v in amul(affines[key[0]], affines[key[1]]).items():
                add(k, coef * v)
    return Poly(s, out)


def quadratic_matrix_and_linear(poly):
    """Symmetric A and linear b with poly(z) = z^T A z + b^T z + const."""
    s = poly.s
    A = [[Fr(0) for _ in range(s)] for _ in range(s)]
    b = [Fr(0) for _ in range(s)]
    for key, v in poly.terms.items():
        if len(key) == 0:
            continue
        if len(key) == 1:
            b[key[0]] += v
        elif key[0] == key[1]:
            A[key[0]][key[0]] += v
        else:
            half = v / 2
            A[key[0]][key[1]] += half
            A[key[1]][key[0]] += half
    return A, b


def constant_mod_one(poly):
    """
    Exact remainder r in [0,1) such that poly(z) == r (mod 1) for all z in Z^s,
    or None if poly(z) is not constant modulo 1 on Z^s.
    Criterion: cross coeffs integral; 2*square integral; linear+square integral.
    """
    s = poly.s
    for key, v in poly.terms.items():
        if len(key) == 2 and key[0] != key[1] and v.denominator != 1:
            return None
    for i in range(s):
        sq = poly.get((i, i))
        li = poly.get((i,))
        if (2 * sq).denominator != 1:
            return None
        if (li + sq).denominator != 1:
            return None
    c = poly.get(())
    return Fr(c.numerator % c.denominator, c.denominator)


def is_integer_valued(poly):
    return constant_mod_one(poly) == 0


def solve_linear_exact(M, rhs):
    """Solve M x = rhs over Fraction. Returns None if singular."""
    n = len(M)
    a = [[Fr(M[i][j]) for j in range(n)] + [Fr(rhs[i])] for i in range(n)]
    for col in range(n):
        piv = None
        for r in range(col, n):
            if a[r][col] != 0:
                piv = r
                break
        if piv is None:
            return None
        a[col], a[piv] = a[piv], a[col]
        pv = a[col][col]
        for j in range(col, n + 1):
            a[col][j] /= pv
        for r in range(n):
            if r == col:
                continue
            fac = a[r][col]
            if fac:
                for j in range(col, n + 1):
                    a[r][j] -= fac * a[col][j]
    return [a[i][n] for i in range(n)]


def matmul(A, B):
    n = len(A)
    k = len(B)
    m = len(B[0])
    return [[sum(Fr(A[i][l]) * Fr(B[l][j]) for l in range(k)) for j in range(m)]
            for i in range(n)]


def matpow(A, e):
    n = len(A)
    R = [[Fr(1 if i == j else 0) for j in range(n)] for i in range(n)]
    for _ in range(e):
        R = matmul(R, A)
    return R


def transpose(A):
    return [list(r) for r in zip(*A)]


def is_identity(A):
    n = len(A)
    return all(Fr(A[i][j]) == (1 if i == j else 0) for i in range(n) for j in range(n))


def det_matrix(A):
    n = len(A)
    if n == 0:
        return Fr(1)
    M = [[Fr(x) for x in row] for row in A]
    det = Fr(1)
    for col in range(n):
        piv = None
        for r in range(col, n):
            if M[r][col] != 0:
                piv = r
                break
        if piv is None:
            return Fr(0)
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
            det = -det
        det *= M[col][col]
        pv = M[col][col]
        for r in range(col + 1, n):
            fac = M[r][col] / pv
            if fac:
                for j in range(col, n):
                    M[r][j] -= fac * M[col][j]
    return det


def inverse_matrix(A):
    n = len(A)
    M = [[Fr(A[i][j]) for j in range(n)] +
         [Fr(1 if i == j else 0) for j in range(n)] for i in range(n)]
    for col in range(n):
        piv = None
        for r in range(col, n):
            if M[r][col] != 0:
                piv = r
                break
        if piv is None:
            return None
        M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        M[col] = [x / pv for x in M[col]]
        for r in range(n):
            if r != col and M[r][col] != 0:
                fac = M[r][col]
                M[r] = [M[r][j] - fac * M[col][j] for j in range(2 * n)]
    return [row[n:] for row in M]


def matrix_order(U, max_order=24):
    n = len(U)
    P = [[Fr(1 if i == j else 0) for j in range(n)] for i in range(n)]
    for k in range(1, max_order + 1):
        P = matmul(P, U)
        if is_identity(P):
            return k
    return None


def apply_affine_int(U, t, z):
    s = len(z)
    return tuple(sum(int(U[i][j]) * int(z[j]) for j in range(s)) + int(t[i])
                 for i in range(s))


def affine_map_order(U, t, max_order=24):
    """Return exact order of phi(z)=Uz+t (U^m=I and geometric sum t=0)."""
    s = len(U)
    P = [[Fr(1 if i == j else 0) for j in range(s)] for i in range(s)]
    tt = [Fr(0)] * s
    for k in range(1, max_order + 1):
        tt = [sum(Fr(U[i][j]) * tt[j] for j in range(s)) + Fr(t[i]) for i in range(s)]
        P = matmul(U, P)
        if is_identity(P) and all(x == 0 for x in tt):
            return k
    return None


def fixed_point(U, t):
    """Solve (I-U)c=t over Q; None if singular."""
    s = len(U)
    M = [[(1 if i == j else 0) - Fr(U[i][j]) for j in range(s)] for i in range(s)]
    return solve_linear_exact(M, [Fr(x) for x in t])


def centered_form(A, c):
    """Exact polynomial (z-c)^T A (z-c)."""
    s = len(c)
    terms = {}
    for i in range(s):
        for j in range(s):
            val = Fr(A[i][j])
            if i == j:
                terms[(i, i)] = terms.get((i, i), Fr(0)) + val
            elif i < j:
                terms[(i, j)] = terms.get((i, j), Fr(0)) + 2 * val
    Ac = [sum(Fr(A[i][j]) * Fr(c[j]) for j in range(s)) for i in range(s)]
    for i in range(s):
        terms[(i,)] = terms.get((i,), Fr(0)) - 2 * Ac[i]
    terms[()] = sum(Fr(c[i]) * Ac[i] for i in range(s))
    return Poly(s, terms)


def compact_poly(poly):
    return {k: str(v) for k, v in sorted(poly.terms.items())}


# ===========================================================================
# 1. Exact binary-form automorphism enumeration and block constructions
# ===========================================================================

def enumerate_binary_aut(A):
    """Enumerate all U in GL_2(Z) with U^T A U = A, exactly by column norms."""
    A = [[Fr(A[i][j]) for j in range(2)] for i in range(2)]
    detA = A[0][0] * A[1][1] - A[0][1] * A[1][0]
    assert detA > 0
    inv = [[A[1][1] / detA, -A[0][1] / detA],
           [-A[1][0] / detA, A[0][0] / detA]]

    def vecs_for(q):
        bound0 = int(math.floor(math.sqrt(float(q * inv[0][0])))) + 1
        bound1 = int(math.floor(math.sqrt(float(q * inv[1][1])))) + 1
        res = []
        for x in range(-bound0, bound0 + 1):
            for y in range(-bound1, bound1 + 1):
                v = [Fr(x), Fr(y)]
                val = sum(v[i] * A[i][j] * v[j] for i in range(2) for j in range(2))
                if val == q:
                    res.append((x, y))
        return res

    c0s = vecs_for(A[0][0])
    c1s = vecs_for(A[1][1])
    out = []
    for c0 in c0s:
        for c1 in c1s:
            ip = sum(Fr(c0[i]) * A[i][j] * Fr(c1[j]) for i in range(2) for j in range(2))
            if ip != A[0][1]:
                continue
            U = [[Fr(c0[0]), Fr(c1[0])], [Fr(c0[1]), Fr(c1[1])]]
            if abs(det_matrix(U)) != 1:
                continue
            if matmul(matmul(transpose(U), A), U) == A:
                out.append(U)
    # deterministic canonical order by integer entries
    out.sort(key=lambda M: tuple(int(M[i][j]) for i in range(2) for j in range(2)))
    return out


def signed_permutations(n):
    out = []
    for perm in itertools.permutations(range(n)):
        for signs in itertools.product([1, -1], repeat=n):
            U = [[Fr(0)] * n for _ in range(n)]
            for i in range(n):
                U[i][perm[i]] = Fr(signs[i])
            out.append(U)
    out.sort(key=lambda M: tuple(int(M[i][j]) for i in range(n) for j in range(n)))
    return out


def order_distribution(mats):
    dist = {}
    orders = []
    for U in mats:
        o = matrix_order(U)
        orders.append(o)
        dist[o] = dist.get(o, 0) + 1
    return dict(sorted(dist.items())), orders


def embed_blocks(blocks, s):
    U = [[Fr(0)] * s for _ in range(s)]
    for idxs, loc in blocks:
        for a, ia in enumerate(idxs):
            for b, ib in enumerate(idxs):
                U[ia][ib] = Fr(loc[a][b])
    return U


def format_matrix_int(U):
    return [[int(Fr(x)) for x in row] for row in U]


# ===========================================================================
# 2. Exact interval canonicalization and amplitude checks
# ===========================================================================

def ceil_div(a, b):
    # b > 0 integer
    return -((-a) // b)


def canonical_interval(interval):
    """
    Canonical descriptor for indicator 1_{I}(p(z)) on z in Z^s, where
    p(z)=vec.z + const is integral affine and I=[a,a+L) or [a,inf).
    Returns hashable tuple:
      ('const', bool), ('false',), ('fin', v0, lo, L), ('ge', v0, A), ('le', v0, B)
    with v0 primitive integer vector, first nonzero positive.
    """
    vec, const, a, L = interval
    vi = [int(Fr(x)) for x in vec]
    ci = int(Fr(const))
    ai = int(a)
    if L is not None:
        L = int(L)
        if L <= 0:
            return ('false',)
    if all(x == 0 for x in vi):
        if L is None:
            inside = (ci >= ai)
        else:
            inside = (ai <= ci < ai + L)
        return ('const', inside)
    g = 0
    for x in vi:
        g = math.gcd(g, abs(x))
    first = next(x for x in vi if x != 0)
    sign = 1 if first > 0 else -1
    v0 = tuple(sign * x // g for x in vi)
    if L is None:
        if sign == 1:
            # g q + ci >= ai  -> q >= ceil((ai-ci)/g)
            return ('ge', v0, ceil_div(ai - ci, g))
        else:
            # -g q + ci >= ai -> q <= floor((ci-ai)/g)
            return ('le', v0, (ci - ai) // g)
    if sign == 1:
        # ai <= g q + ci <= ai+L-1
        lo = ceil_div(ai - ci, g)
        hi = (ai + L - 1 - ci) // g
        if hi < lo:
            return ('false',)
        return ('fin', v0, lo, hi - lo + 1)
    else:
        # ai <= -g q + ci <= ai+L-1  -> ci-ai-L+1 <= g q <= ci-ai
        lo = ceil_div(ci - ai - L + 1, g)
        hi = (ci - ai) // g
        if hi < lo:
            return ('false',)
        return ('fin', v0, lo, hi - lo + 1)


def transform_interval(interval, U, t):
    vec, const, a, L = interval
    s = len(vec)
    vec2 = [Fr(0)] * s
    for i in range(s):
        pi = Fr(vec[i])
        if pi == 0:
            continue
        for j in range(s):
            vec2[j] += pi * Fr(U[i][j])
    const2 = Fr(const) + sum(Fr(vec[i]) * Fr(t[i]) for i in range(s))
    return (tuple(int(x) for x in vec2), int(const2), a, L)


def check_interval_product_invariance(intervals, U, t):
    """Exact multiset equality of canonical interval indicators under phi."""
    if not intervals:
        return True, [], []
    orig = [canonical_interval(iv) for iv in intervals]
    mapped = [canonical_interval(transform_interval(iv, U, t)) for iv in intervals]
    # product is empty if any factor false; handle constant factors via multiset
    ok = sorted(orig, key=str) == sorted(mapped, key=str)
    return ok, orig, mapped


def poly_terms_key(poly):
    return tuple(sorted((k, v.numerator, v.denominator) for k, v in poly.terms.items()))


def check_table_amplitude_invariance(tables, U, t):
    if not tables:
        return True

    def tkey(J, m, vals):
        vals = tuple((Fr(v).numerator, Fr(v).denominator) for v in vals)
        return (poly_terms_key(J), int(m), vals)

    remaining = [tkey(tab["J"], tab["m"], tab["vals"]) for tab in tables]
    for tab in tables:
        Jc = compose_affine(tab["J"], U, t)
        key = tkey(Jc, tab["m"], tab["vals"])
        if key in remaining:
            remaining.remove(key)
        else:
            return False
    return not remaining


# ===========================================================================
# 3. General finite-order detector for a single affine action
# ===========================================================================

def analyze_finite_order(U, gauss, phase=None, intervals=None, tables=None,
                         parity=None, allowed_orders=(3, 4, 6)):
    """
    Exact symbolic test for phi(z)=U z+t with finite matrix order in
    allowed_orders (or any finite order if allowed_orders=None).

    Conditions tested:
      * U^T A_G U = A_G (metric invariance), exact;
      * affine shift t solved by 2 U^T A_G t = b - U^T b; integral t;
      * G(phi(z))-G(z) == 0 exactly and phi has finite affine order;
      * interval/table amplitude invariance;
      * phase difference (plus optional parity/amplitude character theta)
        constant mod 1 with nonzero remainder => S=e(c)S, S=0.
    """
    s = gauss.s
    U = [[Fr(x) for x in row] for row in U]
    order = matrix_order(U)
    res = {"U": U, "order": order}
    if order is None or (allowed_orders is not None and order not in allowed_orders):
        res.update({"eligible": False, "ok": False, "reason": "order_not_selected"})
        return res
    res["eligible"] = True
    A, b = quadratic_matrix_and_linear(gauss)
    # metric invariance
    quad_ok = (matmul(matmul(transpose(U), A), U) == A)
    res["metric_invariant"] = quad_ok
    if not quad_ok:
        res.update({"ok": False, "reason": "gauss_metric_not_invariant"})
        return res
    # 2 U^T A t = b - U^T b
    Ut = transpose(U)
    M = [[2 * sum(Ut[i][k] * A[k][j] for k in range(s)) for j in range(s)]
         for i in range(s)]
    rhs = [b[i] - sum(Ut[i][k] * b[k] for k in range(s)) for i in range(s)]
    t = solve_linear_exact(M, rhs)
    if t is None:
        res.update({"ok": False, "reason": "singular_shift_system"})
        return res
    res["t"] = t
    res["t_integral"] = all(x.denominator == 1 for x in t)
    if not res["t_integral"]:
        res.update({"ok": False, "reason": "center_not_integral"})
        return res
    gdiff = compose_affine(gauss, U, t) - gauss
    res["gauss_invariant"] = gdiff.is_zero()
    if not res["gauss_invariant"]:
        res.update({"ok": False, "reason": "gauss_not_invariant_constant_term"})
        return res
    aord = affine_map_order(U, t)
    res["affine_order"] = aord
    res["affine_order_ok"] = (aord == order)
    # amplitude intervals
    dom_ok, _, _ = check_interval_product_invariance(intervals or [], U, t)
    res["intervals_invariant"] = dom_ok
    # amplitude tables
    tab_ok = check_table_amplitude_invariance(tables or [], U, t)
    res["tables_invariant"] = tab_ok
    # phase + parity character
    phase_rem = None
    if phase is not None:
        dp = compose_affine(phase, U, t) - phase
        if parity is not None:
            dp = dp + (compose_affine(parity, U, t) - parity) * Fr(1, 2)
        phase_rem = constant_mod_one(dp)
    res["phase_rem"] = phase_rem
    res["phase_nonzero"] = (phase_rem is not None and phase_rem != 0)
    if phase_rem is not None and phase_rem != 0:
        res["order_consistent"] = ((order * phase_rem).denominator == 1)
    else:
        res["order_consistent"] = True
    res["ok"] = bool(res["gauss_invariant"] and res["affine_order_ok"] and
                     dom_ok and tab_ok and res["phase_nonzero"])
    if res["ok"]:
        res["reason"] = "vanishes_by_finite_order_orbit_character"
    elif not dom_ok:
        res["reason"] = "amplitude_interval_not_invariant"
    elif not tab_ok:
        res["reason"] = "amplitude_table_not_invariant"
    elif phase is None:
        res["reason"] = "no_phase_given"
    elif phase_rem is None:
        res["reason"] = "phase_difference_not_constant_mod1"
    elif phase_rem == 0:
        res["reason"] = "trivial_orbit_multiplier"
    else:
        res["reason"] = "not_vanishing"
    return res


# ===========================================================================
# 4. PhaseFamily: fast exact frequency-group checker
# ===========================================================================

def lcm_int(a, b):
    return a // math.gcd(a, b) * b


class PhaseFamily:
    """
    P_freq(z) = sum_k (freq_k/den_k) base_polys[k](z).
    For a candidate phi, precompute integer matrix M[k][monomial] and common
    denominator Den so the phase difference coefficients are
    sum_k freq_k * M[k][mon] / Den.
    """
    def __init__(self, base_polys, denoms):
        self.s = base_polys[0].s
        self.base_polys = base_polys
        self.denoms = [int(d) for d in denoms]
        self.nk = len(base_polys)
        s = self.s
        self.monomials = [()] + [(i,) for i in range(s)] + [(i, i) for i in range(s)]
        for i in range(s):
            for j in range(i + 1, s):
                self.monomials.append((i, j))
        self.monom_idx = {m: idx for idx, m in enumerate(self.monomials)}
        self.const_idx = 0
        self.lin_idx = [self.monom_idx[(i,)] for i in range(s)]
        self.sq_idx = [self.monom_idx[(i, i)] for i in range(s)]
        self.cross_idx = [self.monom_idx[(i, j)] for i in range(s)
                          for j in range(i + 1, s)]

    def precompute_candidate(self, U, t):
        Dpolys = [compose_affine(P, U, t) - P for P in self.base_polys]
        Den = 1
        for k, D in enumerate(Dpolys):
            for v in D.terms.values():
                Den = lcm_int(Den, self.denoms[k] * v.denominator)
        M = []
        for k, D in enumerate(Dpolys):
            row = [0] * len(self.monomials)
            scale = Fr(Den, self.denoms[k])
            for key, v in D.terms.items():
                val = v * scale
                assert val.denominator == 1
                row[self.monom_idx[key]] += val.numerator
            M.append(row)
        origin_zero = all(M[k][self.const_idx] == 0 for k in range(self.nk))
        return {"M": M, "Den": Den, "origin_zero": origin_zero, "Dpolys": Dpolys}

    def const_rem_nonzero(self, N, Den):
        """Exact test that polynomial with coeffs N/Den is const mod1 nonzero.
        Returns None if not constant mod1, else bool (remainder != 0)."""
        for idx in self.cross_idx:
            if N[idx] % Den != 0:
                return None
        for i in range(self.s):
            sq = N[self.sq_idx[i]]
            li = N[self.lin_idx[i]]
            if (2 * sq) % Den != 0:
                return None
            if (li + sq) % Den != 0:
                return None
        return (N[self.const_idx] % Den) != 0

    def combined_numerators(self, pre, freqs):
        N = [0] * len(self.monomials)
        for k, fk in enumerate(freqs):
            if not fk:
                continue
            row = pre["M"][k]
            for idx, val in enumerate(row):
                if val:
                    N[idx] += fk * val
        return N

    def const_rem_nonzero_for_freqs(self, pre, freqs):
        return self.const_rem_nonzero(self.combined_numerators(pre, freqs), pre["Den"])


# ===========================================================================
# 5. Finite numeric / exact orbit helpers
# ===========================================================================

def numeric_sum_points(gauss, phase, points, parity=None, mp_dps=70):
    old = mp.mp.dps
    mp.mp.dps = mp_dps
    try:
        total = mp.mpc(0)
        for z in points:
            qval = gauss.eval(z)
            term = mp.e ** (-mp.pi * mp.mpf(qval.numerator) / qval.denominator)
            if phase is not None:
                pval = phase.eval(z)
                if pval:
                    ang = 2 * mp.pi * mp.mpf(pval.numerator) / pval.denominator
                    term *= mp.e ** (1j * ang)
            if parity is not None:
                sig = parity.eval(z)
                assert sig.denominator == 1
                if int(sig) % 2:
                    term = -term
            total += term
        return total
    finally:
        mp.mp.dps = old


def exact_orbit_certificate(gauss, phase, U, t, points, parity=None,
                            expected_order=None):
    """
    Exact finite-set orbit certificate for a finite-order action:
    points is invariant; on every orbit, Q is equal, phase increment is
    constant c mod 1 with c != 0, and orbit length L satisfies L*c = 0 mod 1.
    Returns orbit counts by length, bad count, and exact equality flags.
    """
    s = gauss.s
    ptset = set(tuple(int(x) for x in z) for z in points)
    seen = set()
    sizes = {}
    bad = 0
    total_orbits = 0
    increment_set = set()
    for z in sorted(ptset):
        if z in seen:
            continue
        orb = []
        cur = z
        while cur not in orb:
            orb.append(cur)
            cur = apply_affine_int(U, t, cur)
            if cur not in ptset:
                bad += 1
                break
        if cur != z:
            bad += 1
            continue
        # verify each point met once (loop closes)
        L = len(orb)
        if expected_order is not None and expected_order % L != 0:
            bad += 1
        seen.update(orb)
        total_orbits += 1
        sizes[L] = sizes.get(L, 0) + 1
        if L == 1 and phase is not None:
            # fixed point: increment must be 0, so a nonzero phase rem fails
            pass
        incs = []
        for w in orb:
            wf = apply_affine_int(U, t, w)
            if gauss.eval(wf) != gauss.eval(w):
                bad += 1
            if phase is not None:
                diff = phase.eval(wf) - phase.eval(w)
                if parity is not None:
                    diff += Fr(int(parity.eval(wf) - parity.eval(w)), 2)
                rem = Fr(diff.numerator % diff.denominator, diff.denominator)
                incs.append(rem)
                increment_set.add(rem)
        if phase is not None:
            c = incs[0]
            if any(x != c for x in incs):
                bad += 1
            if c == 0:
                bad += 1
            elif (L * c).denominator != 1:
                bad += 1
        else:
            if gauss.eval(z) != gauss.eval(z):
                bad += 1
    return {
        "orbits": total_orbits,
        "sizes": dict(sorted(sizes.items())),
        "bad": bad,
        "points": len(ptset),
        "increments": sorted(str(x) for x in increment_set),
        "ok": bad == 0,
    }


# ===========================================================================
# 6. Frequency weights (as in C10-E19)
# ===========================================================================

def table_fourier_l1(vals, m, Lprime, P_f=2.0):
    ws = []
    for b in range(Lprime):
        acc = 0j
        for j in range(m + 1):
            a = float(vals[j])
            if a == 0.0:
                continue
            acc += a * math.exp(math.pi * P_f * j / (m + 1)) * \
                   cmath.exp(-2j * math.pi * b * j / Lprime)
        ws.append(acc / Lprime)
    nz = sum(1 for w in ws if abs(w) > 1e-15 * max(1.0, max(abs(x) for x in ws)))
    l1 = sum(abs(w) for w in ws)
    return ws, nz, l1


def dft_aux_weights(ell, f=2):
    L = ell - 1
    powers = []
    val = 1 % ell
    for _ in range(L):
        powers.append(val)
        val = (val * f) % ell
    cs = []
    for t in range(L):
        acc = 0j
        for r in range(L):
            acc += powers[r] * cmath.exp(-2j * math.pi * t * r / L)
        cs.append(acc / L)
    return powers, cs


def dft_weights(vals):
    N = len(vals)
    out = []
    for t in range(N):
        acc = 0j
        for r in range(N):
            acc += vals[r] * cmath.exp(-2j * math.pi * t * r / N)
        out.append(acc / N)
    return out


# ===========================================================================
# PART A. Exact finite-order affine actions, matrices, conjugacy, sums
# ===========================================================================

def run_part_A():
    print("=" * 78)
    print("PART A. Exact finite-order affine actions: orders 3, 4, 6")
    print("=" * 78)

    A_sq = [[Fr(1), Fr(0)], [Fr(0), Fr(1)]]
    A_hex = [[Fr(2), Fr(1)], [Fr(1), Fr(2)]]
    A_hex_minus = [[Fr(2), Fr(-1)], [Fr(-1), Fr(2)]]
    U4 = [[Fr(0), Fr(-1)], [Fr(1), Fr(0)]]
    U6 = [[Fr(0), Fr(-1)], [Fr(1), Fr(1)]]
    U3 = matpow(U6, 2)

    print("\nA1. Exact rotations preserving binary quadratic forms")
    for name, U, A, m in [("U4 square/Gaussian", U4, A_sq, 4),
                          ("U6 hexagonal/Eisenstein", U6, A_hex, 6),
                          ("U3 = U6^2 hexagonal/Eisenstein", U3, A_hex, 3)]:
        o = matrix_order(U)
        preserve = (matmul(matmul(transpose(U), A), U) == A)
        print("  %-32s U=%-24s order=%d det=%s U^T A U=A: %s" %
              (name, str(format_matrix_int(U)), o, det_matrix(U), preserve))
        assert o == m and preserve and det_matrix(U) == 1
    print("  U3 = U6^2 =", format_matrix_int(U3), "; U6^3 = -I; U3^2 = U3^{-1}.")

    # conjugacy checks
    S_sq = [[Fr(1), Fr(0)], [Fr(0), Fr(-1)]]
    S_swap = [[Fr(0), Fr(1)], [Fr(1), Fr(0)]]
    c1 = (matmul(matmul(S_sq, U4), S_sq) == matpow(U4, 3))
    c2 = (matmul(matmul(S_swap, U6), S_swap) == matpow(U6, 5))
    c3 = (matmul(matmul(S_swap, U3), S_swap) == matpow(U3, 2))
    c4 = (matmul(matmul(transpose(S_swap), A_hex), S_swap) == A_hex)
    c5 = (matmul(matmul(transpose(S_sq), A_sq), S_sq) == A_sq)
    print("\nA2. Integral conjugacy checks")
    print("  S_sq=diag(1,-1): preserves I: %s; S_sq U4 S_sq = U4^{-1}: %s" % (c5, c1))
    print("  S_swap=[[0,1],[1,0]]: preserves Ahex: %s; S_swap U6 S_swap = U6^{-1}: %s; "
          "S_swap U3 S_swap = U3^{-1}: %s" % (c4, c2, c3))
    assert c1 and c2 and c3 and c4 and c5

    # full Aut(G) enumeration for binary forms / generic rational metrics
    print("\nA3. Exact binary automorphism groups Aut(A) = {U in GL_2(Z): U^T A U=A}")
    test_forms = [
        ("I (square/Gaussian, disc -4)", A_sq, "square"),
        ("[[2,1],[1,2]] (hexagonal, disc -3)", A_hex, "hex"),
        ("[[2,-1],[-1,2]] (hexagonal, disc -3)", A_hex_minus, "hex"),
        ("[[5,-2],[-2,1]] (shell lattice, disc -4)", [[Fr(5), Fr(-2)], [Fr(-2), Fr(1)]], "shell"),
        ("diag(1,2) (generic diagonal)", [[Fr(1), Fr(0)], [Fr(0), Fr(2)]], "generic"),
        ("[[2,1/2],[1/2,2]] (generic rational)", [[Fr(2), Fr(1, 2)], [Fr(1, 2), Fr(2)]], "generic"),
        ("[[3,1],[1,2]] (generic rational)", [[Fr(3), Fr(1)], [Fr(1), Fr(2)]], "generic"),
        ("[[2,1/3],[1/3,3]] (generic rational)", [[Fr(2), Fr(1, 3)], [Fr(1, 3), Fr(3)]], "generic"),
    ]
    aut_groups = {}
    for label, A, kind in test_forms:
        aut = enumerate_binary_aut(A)
        dist, _ = order_distribution(aut)
        aut_groups[label] = (A, aut, dist)
        n3 = dist.get(3, 0) + dist.get(6, 0)
        n4 = dist.get(4, 0)
        print("  %-42s |Aut|=%2d orders=%s  #order3/6=%d #order4=%d" %
              (label, len(aut), dist, n3, n4))
    assert len(aut_groups["I (square/Gaussian, disc -4)"][1]) == 8
    assert len(aut_groups["[[2,1],[1,2]] (hexagonal, disc -3)"][1]) == 12
    assert len(aut_groups["[[5,-2],[-2,1]] (shell lattice, disc -4)"][1]) == 8
    # all generic forms have only elements of order 1 or 2
    for label, (A, aut, dist) in aut_groups.items():
        if "generic" in label:
            assert all(o in (1, 2) for o in dist), (label, dist)

    # shell lattice conjugation to square form and U_L
    P_sh = [[Fr(1), Fr(0)], [Fr(-2), Fr(1)]]       # x -> y = P_sh x
    Pinv_sh = [[Fr(1), Fr(0)], [Fr(2), Fr(1)]]
    A_shell = [[Fr(5), Fr(-2)], [Fr(-2), Fr(1)]]
    conjugate_shell = matmul(matmul(transpose(Pinv_sh), A_shell), Pinv_sh)
    U_L = matmul(matmul(Pinv_sh, U4), P_sh)
    print("\n  Shell lattice change y=P x, P=[[1,0],[-2,1]]: "
          "P^{-T} A_shell P^{-1} = %s" % format_matrix_int(conjugate_shell))
    print("  Conjugated rotation U_L = P^{-1} U4 P = %s, order=%d, preserves A_shell: %s" %
          (format_matrix_int(U_L), matrix_order(U_L),
           matmul(matmul(transpose(U_L), A_shell), U_L) == A_shell))
    assert conjugate_shell == A_sq
    assert matrix_order(U_L) == 4
    assert matmul(matmul(transpose(U_L), A_shell), U_L) == A_shell

    # affine shift / fixed-point coset table
    print("\nA4. Affine shifts t in Z^2 and integral fixed points (coset counts)")
    for name, U in [("U3 (order 3)", U3), ("U4 (order 4)", U4), ("U6 (order 6)", U6)]:
        Iminus = [[(1 if i == j else 0) - Fr(U[i][j]) for j in range(2)] for i in range(2)]
        detIm = det_matrix(Iminus)
        index = abs(int(detIm))
        int_fixed = 0
        total = 0
        affine_ok = True
        for t1 in range(index):
            for t2 in range(index):
                t = [Fr(t1), Fr(t2)]
                c = fixed_point(U, t)
                total += 1
                if c is not None and all(x.denominator == 1 for x in c):
                    int_fixed += 1
                if affine_map_order(U, t) != matrix_order(U):
                    affine_ok = False
        frac = Fr(int_fixed, total)
        print("  %-14s det(I-U)=%d index=%d; t in {0..index-1}^2: integral-fixed %d/%d = %s; "
              "fixed-point-free fraction=%s; all affine orders=%d: %s" %
              (name, int(detIm), index, int_fixed, total, frac, 1 - frac,
               matrix_order(U), affine_ok))
        assert affine_ok
        if name.startswith("U3"):
            assert frac == Fr(1, 3)
        if name.startswith("U4"):
            assert frac == Fr(1, 2)
        if name.startswith("U6"):
            assert frac == Fr(1, 1)
    print("  Structural obstruction: every integral shift t for 2D U6 has an integral fixed")
    print("  lattice point (det(I-U6)=1), so for a global constant phase difference")
    print("  P(phi)-P == c mod 1, evaluating at the fixed point forces c=0.  For U3 only")
    print("  2/3 of shifts and for U4 only 1/2 of shifts are fixed-point-free.")

    # --------------------------------------------------------------
    # A5. Exact constructed cancellations H3, S4, M6
    # --------------------------------------------------------------
    print("\nA5. Exact finite-order cancellation examples and orbit certificates")
    # H3: order 3, hex center (1/3,1/3)
    c3 = [Fr(1, 3), Fr(1, 3)]
    t3 = [Fr(1), Fr(0)]
    Q3 = centered_form(A_hex, c3)
    P3 = Poly(2, {(0,): Fr(1, 3), (1,): Fr(2, 3)})
    # S4: order 4, square center (1/2,1/2)
    c4 = [Fr(1, 2), Fr(1, 2)]
    t4 = [Fr(1), Fr(0)]
    Q4 = centered_form(A_sq, c4)
    P4 = Poly(2, {(0, 1): Fr(1, 2), (0,): Fr(1, 4), (1,): Fr(3, 4)})
    # M6: order 6 in 3D, diag(U3,-1), center (1/3,1/3,1/2)
    U6_3 = [[Fr(-1), Fr(-1), Fr(0)], [Fr(1), Fr(0), Fr(0)], [Fr(0), Fr(0), Fr(-1)]]
    t6 = [Fr(1), Fr(0), Fr(1)]
    A6 = [[Fr(2), Fr(1), Fr(0)], [Fr(1), Fr(2), Fr(0)], [Fr(0), Fr(0), Fr(2)]]
    c6 = [Fr(1, 3), Fr(1, 3), Fr(1, 2)]
    Q6 = centered_form(A6, c6)
    P6 = Poly(3, {(0,): Fr(1, 3), (1,): Fr(2, 3), (2,): Fr(1, 2)})

    examples = [
        ("H3 order3 hex center (1/3,1/3)", U3, t3, Q3, P3, c3, 3),
        ("S4 order4 square center (1/2,1/2)", U4, t4, Q4, P4, c4, 4),
        ("M6 order6 3D mixed Phi3+Phi2", U6_3, t6, Q6, P6, c6, 6),
    ]
    cert_results = {}
    for name, U, t, Q, P, c, m in examples:
        o = matrix_order(U)
        aord = affine_map_order(U, t)
        fp = fixed_point(U, t)
        ginv = (compose_affine(Q, U, t) - Q).is_zero()
        dP = compose_affine(P, U, t) - P
        rem = constant_mod_one(dP)
        print("  %s:" % name)
        print("    U=%s t=%s center=%s" % (format_matrix_int(U), [int(x) for x in t],
                                           [str(x) for x in fp]))
        print("    matrix order=%d affine order=%d Q(phi)=Q: %s" % (o, aord, ginv))
        print("    P(phi)-P terms=%s; remainder=%s; multiplier e(%s)" %
              (compact_poly(dP), rem, rem))
        assert o == m and aord == m and ginv
        assert rem is not None and rem != 0 and (m * rem).denominator == 1
        assert fp == c and any(x.denominator != 1 for x in fp)
        cert_results[name] = rem

    # exact orbit certificates on finite invariant supports
    print("\nA6. Exact finite-orbit certificates and high-precision sums")
    # H3 triangle a=-1: z1>=-1,z2>=-1,z1+z2<=2 (15 pts)
    tri_a = -1
    tri_pts = [(x, y) for x in range(-4, 5) for y in range(-4, 5)
               if x >= tri_a and y >= tri_a and x + y <= 1 - tri_a]
    tri_ivs = [((1, 0), 0, tri_a, None), ((0, 1), 0, tri_a, None),
               ((-1, -1), 0, tri_a - 1, None)]
    # S4 square [0,2)^2 in z coords (4 pts)
    sq_pts = [(x, y) for x in range(0, 2) for y in range(0, 2)]
    sq_ivs = [((1, 0), 0, 0, 2), ((0, 1), 0, 0, 2)]
    # M6 triangle a=0 (3 pts) x z3 in {0,1} (total 6 pts) and a=-1 (15x2=30 pts)
    tri0_pts = [(x, y) for x in range(-2, 4) for y in range(-2, 4)
                if x >= 0 and y >= 0 and x + y <= 1]
    m6_pts_small = [(x, y, z) for (x, y) in tri0_pts for z in (0, 1)]
    m6_pts_30 = [(x, y, z) for (x, y) in tri_pts for z in (0, 1)]
    m6_ivs = [((1, 0, 0), 0, 0, None), ((0, 1, 0), 0, 0, None),
              ((-1, -1, 0), 0, -1, None), ((0, 0, 1), 0, 0, 2)]

    cases = [
        ("H3 triangle a=-1 (15 pts)", Q3, P3, U3, t3, tri_pts, tri_ivs, 3),
        ("S4 square [0,2)^2 (4 pts)", Q4, P4, U4, t4, sq_pts, sq_ivs, 4),
        ("M6 triangle a=0 x [0,2) (6 pts)", Q6, P6, U6_3, t6, m6_pts_small, m6_ivs, 6),
        ("M6 triangle a=-1 x [0,2) (30 pts)", Q6, P6, U6_3, t6, m6_pts_30, m6_ivs, 6),
    ]
    for label, Q, P, U, t, pts, ivs, m in cases:
        cert = exact_orbit_certificate(Q, P, U, t, pts, expected_order=m)
        ok_iv, orig, mapped = check_interval_product_invariance(ivs, U, t)
        val = numeric_sum_points(Q, P, pts, mp_dps=70)
        print("  %-34s points=%3d orbits=%2d sizes=%s increments=%s bad=%d cert_ok=%s" %
              (label, cert["points"], cert["orbits"], cert["sizes"],
               cert["increments"], cert["bad"], cert["ok"]))
        print("    interval product invariant=%s; |numeric sum|=%.3e" %
              (ok_iv, abs(val)))
        assert cert["ok"] and ok_iv and abs(val) < mp.mpf("1e-60")

    # controls for H3
    print("\nA7. Controls (trivial multiplier, broken metric, broken amplitude, shifted domain)")
    # trivial phase P=0 on H3 triangle
    val0 = numeric_sum_points(Q3, None, tri_pts, mp_dps=70)
    print("  H3 trivial multiplier P=0 on triangle: |sum|=%.6f (nonzero)" % abs(val0))
    # broken metric H3: A_b=[[2,1/2],[1/2,2]], centered at c3
    A_b3 = [[Fr(2), Fr(1, 2)], [Fr(1, 2), Fr(2)]]
    Q3_b = centered_form(A_b3, c3)
    val_m = numeric_sum_points(Q3_b, P3, tri_pts, mp_dps=70)
    print("  H3 broken metric A_b=[[2,1/2],[1/2,2]] centered at c3: Q(phi)=Q? %s; "
          "|sum|=%.6e (nonzero)" %
          ((compose_affine(Q3_b, U3, t3) - Q3_b).is_zero(), abs(val_m)))
    # broken interval H3: z1>=-1,z2>=0,z1+z2<=2
    bad_pts = [(x, y) for x in range(-4, 5) for y in range(-4, 5)
               if x >= -1 and y >= 0 and x + y <= 2]
    bad_ivs = [((1, 0), 0, -1, None), ((0, 1), 0, 0, None), ((-1, -1), 0, -2, None)]
    val_biv = numeric_sum_points(Q3, P3, bad_pts, mp_dps=70)
    ok_biv, _, _ = check_interval_product_invariance(bad_ivs, U3, t3)
    print("  H3 broken interval (z2>=0): pts=%d interval_invariant=%s |sum|=%.6e (nonzero)" %
          (len(bad_pts), ok_biv, abs(val_biv)))
    # shifted box domain H3: z1 in [1,3), z2 in [0,2) (not invariant under phi)
    shift_pts = [(x, y) for x in range(1, 3) for y in range(0, 2)]
    shift_ivs = [((1, 0), 0, 1, 2), ((0, 1), 0, 0, 2)]
    ok_sh, _, _ = check_interval_product_invariance(shift_ivs, U3, t3)
    val_sh = numeric_sum_points(Q3, P3, shift_pts, mp_dps=70)
    print("  H3 shifted box (z1 in [1,3), z2 in [0,2)): pts=%d interval_invariant=%s "
          "|sum|=%.6e (nonzero)" % (len(shift_pts), ok_sh, abs(val_sh)))
    assert not ok_biv and abs(val_biv) > mp.mpf("1e-9")
    assert not ok_sh and abs(val_sh) > mp.mpf("1e-9")
    assert abs(val0) > mp.mpf("0.1") and abs(val_m) > mp.mpf("1e-9")

    # controls for S4: trivial P=0, broken interval [0,3)x[0,2), shifted [1,3)x[0,2)
    val_s0 = numeric_sum_points(Q4, None, sq_pts, mp_dps=70)
    bad_sq_pts = [(x, y) for x in range(0, 3) for y in range(0, 2)]
    bad_sq_ivs = [((1, 0), 0, 0, 3), ((0, 1), 0, 0, 2)]
    ok_bsq, _, _ = check_interval_product_invariance(bad_sq_ivs, U4, t4)
    val_bsq = numeric_sum_points(Q4, P4, bad_sq_pts, mp_dps=70)
    sh_sq_pts = [(x, y) for x in range(1, 3) for y in range(0, 2)]
    sh_sq_ivs = [((1, 0), 0, 1, 2), ((0, 1), 0, 0, 2)]
    ok_ssq, _, _ = check_interval_product_invariance(sh_sq_ivs, U4, t4)
    val_ssq = numeric_sum_points(Q4, P4, sh_sq_pts, mp_dps=70)
    print("  S4 trivial P=0 on square: |sum|=%.6f (nonzero)" % abs(val_s0))
    print("  S4 broken interval [0,3)x[0,2): pts=%d invariant=%s |sum|=%.6e" %
          (len(bad_sq_pts), ok_bsq, abs(val_bsq)))
    print("  S4 shifted interval [1,3)x[0,2): pts=%d invariant=%s |sum|=%.6e" %
          (len(sh_sq_pts), ok_ssq, abs(val_ssq)))
    assert abs(val_s0) > mp.mpf("0.1")
    assert not ok_bsq and abs(val_bsq) > mp.mpf("1e-9")
    assert not ok_ssq and abs(val_ssq) > mp.mpf("1e-9")

    # controls for M6: trivial P=0, broken triangle and z3 slice [0,1)
    val_m0 = numeric_sum_points(Q6, None, m6_pts_30, mp_dps=70)
    # Break both the hex triangle (z2>=0 instead of z2>=-1) and the z3 pair
    # (only z3=0), so neither phi nor the subgroup phi^3 (z3 -> 1-z3) cancels.
    bad_m6_pts = [(x, y, 0) for x in range(-4, 5) for y in range(0, 5)
                  if x >= -1 and x + y <= 2]
    bad_m6_ivs = [((1, 0, 0), 0, -1, None), ((0, 1, 0), 0, 0, None),
                  ((-1, -1, 0), 0, -2, None), ((0, 0, 1), 0, 0, 1)]
    ok_bm6, _, _ = check_interval_product_invariance(bad_m6_ivs, U6_3, t6)
    val_bm6 = numeric_sum_points(Q6, P6, bad_m6_pts, mp_dps=70)
    print("  M6 trivial P=0 on 30 pts: |sum|=%.6f (nonzero)" % abs(val_m0))
    print("  M6 broken interval (z2>=0, z3=0 slice): pts=%d invariant=%s |sum|=%.6e" %
          (len(bad_m6_pts), ok_bm6, abs(val_bm6)))
    assert abs(val_m0) > mp.mpf("0.1")
    assert not ok_bm6 and abs(val_bm6) > mp.mpf("1e-9")

    # orbit-character table orders 3,4,6
    print("\nA8. Orbit-character sums 1 + lambda + ... + lambda^{d-1}")
    lam_cases = [(3, Fr(1, 3)), (3, Fr(2, 3)), (4, Fr(1, 4)), (4, Fr(1, 2)),
                 (6, Fr(1, 6)), (6, Fr(5, 6)), (6, Fr(1, 3))]
    for m, c in lam_cases:
        zs = []
        for d in range(1, m + 1):
            zero = (c != 0 and (d * c).denominator == 1)
            zs.append("d=%d:%s" % (d, "0" if zero else "NZ"))
        print("  m=%d lambda=e(%s): %s" % (m, c, " ".join(zs)))

    return cert_results


# ===========================================================================
# PART B. Detector on C10-E19 fixtures F1, F2, F3
# ===========================================================================

def build_f1():
    s = 3
    J0 = Poly.sq(s, 0, 1) + Poly.sq(s, 1, 1)
    J1 = Poly.sq(s, 2, 1)
    P_f = Fr(2)
    gauss = J0 * Fr(P_f, 2) + J1 * Fr(P_f, 3)  # (2/2)=1, (2/3)
    lpoly = Poly(s, {(0,): Fr(1), (1,): Fr(2), (2,): Fr(5)})
    l2 = square_poly_affine(lpoly)
    T_l = (l2 - lpoly) * Fr(1, 2)
    E_theta = T_l + lpoly * Fr(2)
    assert is_integer_valued(E_theta)
    base = [E_theta, J0, J1]
    denoms = [4, 32, 48]
    return s, gauss, base, denoms, J0, J1, E_theta


def run_part_B_F1():
    print("\nB1. F1 ordinary-theta digit family (s=3; C10-E19 fixture)")
    s, gauss, base, denoms, J0, J1, E_theta = build_f1()
    A, b = quadratic_matrix_and_linear(gauss)
    # block Aut: D4 on (v,w) times sign on z
    aut_sq = enumerate_binary_aut([[Fr(1), Fr(0)], [Fr(0), Fr(1)]])
    cands = []
    for Ub in aut_sq:
        for sg in [1, -1]:
            U = embed_blocks([([0, 1], Ub), ([2], [[Fr(sg)]])], 3)
            cands.append(U)
    dist, orders = order_distribution(cands)
    print("  G=diag(1,1,2/3) (homogeneous): |Aut(G)|=%d order distribution=%s" %
          (len(cands), dist))
    elig = [(U, o) for U, o in zip(cands, orders) if o in (3, 4, 6)]
    print("  order-3/4/6 candidates: %d (all order 4; no order 3/6 in D4 x C2)" % len(elig))
    pf = PhaseFamily(base, denoms)
    t_total = time.perf_counter()
    passes = 0
    candidates_with_t = 0
    origin_zero_all = True
    L0, L1 = 32, 48
    n_groups = 4 * L0 * L1
    for U, o in elig:
        r = analyze_finite_order(U, gauss, None)
        assert r["eligible"] and r["metric_invariant"] and r["t_integral"]
        t = r["t"]
        if any(x != 0 for x in t):
            candidates_with_t += 1
        assert r["affine_order_ok"] and r["gauss_invariant"]
        pre = pf.precompute_candidate(U, t)
        if not pre["origin_zero"]:
            origin_zero_all = False
        for tf in range(4):
            for b0 in range(L0):
                for b1 in range(L1):
                    N = pf.combined_numerators(pre, (tf, b0, b1))
                    if pf.const_rem_nonzero(N, pre["Den"]):
                        passes += 1
    # weights
    w0, nz0, l1_0 = table_fourier_l1((1, 1), 1, L0, 2.0)
    w1, nz1, l1_1 = table_fourier_l1((1, 1, 1), 2, L1, 2.0)
    _, cfreq = dft_aux_weights(5, 2)
    l1_f = sum(abs(c) for c in cfreq)
    total_w = l1_f * l1_0 * l1_1
    print("  frequency groups=%d; outer L1 weight total=%.6e" % (n_groups, total_w))
    print("  all eligible candidates have t=0: %s; origin_zero(D_k(0)=0) for all: %s" %
          (candidates_with_t == 0, origin_zero_all))
    print("  literal phase constant-remainder passes (candidate x group): %d" % passes)
    print("  vanishing groups=0/%d (0.0000%%); L1-weight fraction=0.000000%%" % n_groups)
    print("  structural reason: G homogeneous => t=0 for every metric automorphism;")
    print("    origin z=0 is fixed, so P(phi(0))-P(0)=0 forces c=0 (trivial multiplier).")
    assert passes == 0 and origin_zero_all and candidates_with_t == 0
    # broken/generic F1 metric control: distinct coefficients -> only order-2 sign flips
    A_gen = [[Fr(1), Fr(0), Fr(0)], [Fr(0), Fr(3, 2), Fr(0)], [Fr(0), Fr(0), Fr(2, 3)]]
    # block sizes 1,1,1 distinct -> signed permutations on 1 coord each = 2^3, all order<=2
    n_gen = 2 ** 3
    print("  broken/generic F1 metric diag(1,3/2,2/3): block-diagonal Aut=%d (2^3 sign flips), "
          "order-3/4/6 candidates=0 -> vanishing groups=0 (0%%)" % n_gen)
    return {"groups": n_groups, "weight": total_w, "passes": passes,
            "dist": dist, "eligible": len(elig)}


def build_f2_blocks():
    # F2 Gaussian G=(2/3)J0+J1+2J2 in variables [u,wL,zL,vw0,ww0,vw1,ww1,zw]
    s = 8
    J0 = Poly(s, {(): Fr(1), (0,): Fr(4), (2,): Fr(-2),
                  (0, 0): Fr(4), (2, 2): Fr(1), (0, 2): Fr(-4),
                  (1, 1): Fr(1), (3, 3): Fr(1), (4, 4): Fr(1)})
    J1 = Poly.sq(s, 5, 1) + Poly.sq(s, 6, 1)
    J2 = Poly.sq(s, 2, 1) + Poly.sq(s, 7, 1)
    gauss = J0 * Fr(2, 3) + J1 + J2 * Fr(2, 1)
    # l = 1 + u + wL + 2 zL
    lt = Poly(s, {(0,): Fr(1), (1,): Fr(1), (2,): Fr(2), (): Fr(1)})
    l2 = square_poly_affine(lt)
    T_l = (l2 - lt) * Fr(1, 2)
    E_theta = T_l + lt * Fr(2)
    assert is_integer_valued(E_theta) and is_integer_valued(J0)
    assert is_integer_valued(J1) and is_integer_valued(J2)
    base = [E_theta, J0, J1, J2]
    denoms = [4, 72, 48, 24]
    # slope interval k = w - 3 l >= 0; w = vw0+2 ww0 +5(vw1+2 ww1+5 zw)
    wpoly = Poly(s, {(3,): Fr(1), (4,): Fr(2), (5,): Fr(5),
                     (6,): Fr(10), (7,): Fr(25)})
    kpoly = wpoly - lt * Fr(3)
    kvec = tuple(int(kpoly.get((i,))) for i in range(s))
    kconst = int(kpoly.get(()))
    interval = [(kvec, kconst, 0, None)]
    return s, gauss, base, denoms, J0, J1, J2, E_theta, interval, (kvec, kconst)


def run_part_B_F2():
    print("\nB2. F2 first-difference quotient family (s=8; C10-E19 fixture)")
    t_f2_start = time.perf_counter()
    s, gauss, base, denoms, J0, J1, J2, E_theta, interval, kinfo = build_f2_blocks()
    A, b = quadratic_matrix_and_linear(gauss)
    assert [str(x) for x in b] == ['8/3', '0', '-4/3', '0', '0', '0', '0', '0']
    print("  slope interval k>=0: vec=%s const=%d; G linear b=(8/3,0,-4/3,0,...)" %
          (kinfo[0], kinfo[1]))

    # exact block automorphism product
    t_enum0 = time.perf_counter()
    aut_hex = enumerate_binary_aut([[Fr(2), Fr(-1)], [Fr(-1), Fr(2)]])
    sp3 = signed_permutations(3)
    sp2 = signed_permutations(2)
    ord_hex = [matrix_order(U) for U in aut_hex]
    ord_sp3 = [matrix_order(U) for U in sp3]
    ord_sp2 = [matrix_order(U) for U in sp2]
    order_counts_all = {}
    elig = []  # (U as tuple ints, order)
    total_aut = 0
    for ih, Uh in enumerate(aut_hex):
        oh = ord_hex[ih]
        for i3, U3b in enumerate(sp3):
            o3 = ord_sp3[i3]
            for i2, U2b in enumerate(sp2):
                o2 = ord_sp2[i2]
                for sg, osg in [(1, 1), (-1, 2)]:
                    U = embed_blocks([([0, 2], Uh), ([1, 3, 4], U3b),
                                      ([5, 6], U2b), ([7], [[Fr(sg)]])], 8)
                    Ui = tuple(tuple(int(Fr(x)) for x in row) for row in U)
                    o = 1
                    for oo in (oh, o3, o2, osg):
                        o = o * oo // math.gcd(o, oo)
                    order_counts_all[o] = order_counts_all.get(o, 0) + 1
                    total_aut += 1
                    if o in (3, 4, 6):
                        elig.append((Ui, o))
    order_counts_all = dict(sorted(order_counts_all.items()))
    t_enum = time.perf_counter() - t_enum0
    print("  |Aut(G)|=%d = |D6|*|B3|*|D4|*|C2| = 12*48*8*2; order distribution=%s (%.3fs)" %
          (total_aut, order_counts_all, t_enum))
    assert total_aut == 9216

    # affine shift solve for order 3/4/6 candidates using block support of b
    t_solve0 = time.perf_counter()
    A_loc = [[Fr(8, 3), Fr(-4, 3)], [Fr(-4, 3), Fr(8, 3)]]
    A_loc_inv = inverse_matrix(A_loc)
    b_loc = [Fr(8, 3), Fr(-4, 3)]
    # verify local formula against generic analyzer on one candidate
    def solve_t_f2(Ui):
        # local block indices 0,2; U local rows:
        u00, u02 = Fr(Ui[0][0]), Fr(Ui[0][2])
        u20, u22 = Fr(Ui[2][0]), Fr(Ui[2][2])
        d = u00 * u22 - u02 * u20
        assert abs(d) == 1
        # y = U^{-T} b = (U^{-1})^T b; U^{-1} = [[u22,-u02],[-u20,u00]]/d
        # U^{-T} = [[u22,-u20],[-u02,u00]]/d
        y0 = (u22 * b_loc[0] - u20 * b_loc[1]) / d
        y1 = (-u02 * b_loc[0] + u00 * b_loc[1]) / d
        diff = [y0 - b_loc[0], y1 - b_loc[1]]
        t0 = Fr(1, 2) * (A_loc_inv[0][0] * diff[0] + A_loc_inv[0][1] * diff[1])
        t1 = Fr(1, 2) * (A_loc_inv[1][0] * diff[0] + A_loc_inv[1][1] * diff[1])
        return t0, t1

    integ_by_order = {3: 0, 4: 0, 6: 0}
    total_by_order = {3: 0, 4: 0, 6: 0}
    integral_cands = []  # (Ui,o,t full Fr list)
    t_values_seen = set()
    for Ui, o in elig:
        total_by_order[o] += 1
        t0, t1 = solve_t_f2(Ui)
        if t0.denominator == 1 and t1.denominator == 1:
            integ_by_order[o] += 1
            t = [Fr(0)] * 8
            t[0] = t0
            t[2] = t1
            integral_cands.append((Ui, o, t))
            t_values_seen.add((int(t0), int(t1)))
    t_solve = time.perf_counter() - t_solve0
    print("  order-3/4/6 candidates total=%d; integral-t by order=%s; total integral-t=%d (%.3fs)" %
          (sum(total_by_order.values()), {k: (total_by_order[k], integ_by_order[k]) for k in (3, 4, 6)},
           len(integral_cands), t_solve))
    print("  integral t values (in hex coordinates (u,zL)): %s" %
          sorted(t_values_seen))
    assert {k: (total_by_order[k], integ_by_order[k]) for k in (3, 4, 6)} == \
        {3: (26, 8), 4: (2176, 1088), 6: (3238, 760)}
    # verify generic analyzer and G invariance on all integral-t candidates
    t_verify0 = time.perf_counter()
    sample_bad = 0
    for idx, (Ui, o, t) in enumerate(integral_cands):
        gd = compose_affine(gauss, Ui, t) - gauss
        if not gd.is_zero():
            sample_bad += 1
    # compare local formula to generic analyzer for a few candidates
    for Ui, o, t in integral_cands[:3] + integral_cands[-3:]:
        r = analyze_finite_order(Ui, gauss, None)
        assert r["eligible"] and r["metric_invariant"] and r["t_integral"]
        assert r["t"] == t and r["gauss_invariant"] and r["affine_order_ok"]
    t_verify = time.perf_counter() - t_verify0
    print("  exact G(phi)=G check over all %d integral-t candidates: bad=%d (%.3fs)" %
          (len(integral_cands), sample_bad, t_verify))
    assert sample_bad == 0

    # interval invariance
    t_int0 = time.perf_counter()
    interval_ok = 0
    for Ui, o, t in integral_cands:
        ok, _, _ = check_interval_product_invariance(interval, Ui, t)
        if ok:
            interval_ok += 1
    t_int = time.perf_counter() - t_int0
    print("  interval k>=0 invariant among integral-t order-3/4/6 candidates: %d/%d (%.3fs)" %
          (interval_ok, len(integral_cands), t_int))
    print("  => with the actual interval: vanishing groups=0/331776 (0.0000%), "
          "L1-weight fraction=0.000000%")
    assert interval_ok == 0

    # phase analysis without interval
    t_ph0 = time.perf_counter()
    D_J_nonzero = 0
    tf_pass_cands = {0: 0, 1: 0, 2: 0, 3: 0}
    pass_rems = {0: set(), 1: set(), 2: set(), 3: set()}
    pass_profiles = {}
    pass_examples = []
    for Ui, o, t in integral_cands:
        Ds = [compose_affine(P, Ui, t) - P for P in base]
        for D in Ds[1:]:
            if not D.is_zero():
                D_J_nonzero += 1
        DE = Ds[0]
        for tf in range(4):
            rem = constant_mod_one(DE * Fr(tf, 4))
            if rem is not None and rem != 0:
                tf_pass_cands[tf] += 1
                pass_rems[tf].add(str(rem))
                assert (o * rem).denominator == 1
                key = (tf, poly_terms_key(DE))
                pass_profiles.setdefault(key, []).append((Ui, o, t))
                if len(pass_examples) < 3 and tf == 1:
                    pass_examples.append((o, rem, tuple(int(x) for x in t)))
    t_ph = time.perf_counter() - t_ph0
    passing_tfs = sorted(tf for tf in range(4) if tf_pass_cands[tf] > 0)
    print("  phase difference D_J0=D_J1=D_J2=0 for all integral-t candidates: %s" %
          (D_J_nonzero == 0))
    print("  candidates passing nonzero constant remainder by tf: %s; remainders=%s; "
          "passing tfs=%s (%.3fs)" %
          ({tf: tf_pass_cands[tf] for tf in range(4)},
           {tf: sorted(pass_rems[tf]) for tf in passing_tfs}, passing_tfs, t_ph))
    print("  distinct passing (tf, D_E) profiles=%d; sample passing (order,rem,t)=%s" %
          (len(pass_profiles), pass_examples))
    assert D_J_nonzero == 0
    assert passing_tfs == [1, 3]

    # literal loop over all 331,776 frequency groups for passing profiles
    t_lit0 = time.perf_counter()
    L0, L1, L2 = 72, 48, 24
    n_groups = 4 * L0 * L1 * L2
    w0, nz0, l1_0 = table_fourier_l1((1, 0, 1), 2, L0, 2.0)
    w1, nz1, l1_1 = table_fourier_l1((1, 1), 1, L1, 2.0)
    w2, nz2, l1_2 = table_fourier_l1((1,), 0, L2, 2.0)
    _, cfreq = dft_aux_weights(5, 2)
    l1_f = sum(abs(c) for c in cfreq)
    total_w = l1_f * l1_0 * l1_1 * l1_2
    pf = PhaseFamily(base, denoms)
    # build one representative precompute for each passing (tf, D_E) profile (up to J zeros)
    profile_reps = []
    for (tf, Dkey), items in sorted(pass_profiles.items(), key=lambda kv: str(kv[0])):
        Ui, o, t = items[0]
        pre = pf.precompute_candidate(Ui, t)
        profile_reps.append((tf, pre))
    vanish_groups = 0
    vanish_w = 0.0
    pass_tf_axis = [0, 0, 0, 0]
    for tf in range(4):
        for b0 in range(L0):
            for b1 in range(L1):
                for b2 in range(L2):
                    vanished = False
                    for ptf, pre in profile_reps:
                        if ptf != tf:
                            continue
                        if pf.const_rem_nonzero_for_freqs(pre, (tf, b0, b1, b2)):
                            vanished = True
                            break
                    if vanished:
                        vanish_groups += 1
                        pass_tf_axis[tf] += 1
                        vanish_w += abs(cfreq[tf] * w0[b0] * w1[b1] * w2[b2])
    t_lit = time.perf_counter() - t_lit0
    print("  WITHOUT interval (control): literal loop vanishing groups=%d/%d (%.4f%%), "
          "L1-weight fraction=%.6f%% (%.3fs)" %
          (vanish_groups, n_groups, 100.0 * vanish_groups / n_groups,
           100.0 * vanish_w / total_w, t_lit))
    print("  passing counts by tf axis=%s; total L1 weight=%.6e" %
          (pass_tf_axis, total_w))
    assert vanish_groups == 165888
    assert abs(100.0 * vanish_w / total_w - 38.742589) < 1e-4

    # generic rational metric control (block-generic perturbation of F2)
    A_gen_bin = [[Fr(8, 3), Fr(-1)], [Fr(-1), Fr(3, 2)]]
    aut_gen = enumerate_binary_aut(A_gen_bin)
    dist_gen, _ = order_distribution(aut_gen)
    print("  broken/generic metric control: generic hex block A_gen=[[8/3,-1],[-1,3/2]] "
          "has |Aut|=%d orders=%s; with 6 distinct 1-D coefficients block-diagonal "
          "candidate group=%d (2^%d), all order<=2 -> order-3/4/6 candidates=0, "
          "vanishing groups=0 (0%%)" %
          (len(aut_gen), dist_gen, len(aut_gen) * 2 ** 6, 6 + int(len(aut_gen) == 2)))
    assert all(o in (1, 2) for o in dist_gen)

    t_total_f2 = time.perf_counter() - t_f2_start
    print("  F2 stage time total=%.3fs" % t_total_f2)
    return {"groups": n_groups, "weight": total_w, "dist": order_counts_all,
            "integral": {k: (total_by_order[k], integ_by_order[k]) for k in (3, 4, 6)},
            "interval_ok": interval_ok, "lit_groups": vanish_groups,
            "lit_frac": vanish_groups / n_groups, "lit_weight_frac": vanish_w / total_w,
            "tf_pass": tf_pass_cands}


def run_part_B_F3():
    print("\nB3. F3 windows.tex smoothed endpoint family (s=1; C10-E19 fixture)")
    s = 1
    # GL_1(Z) = {1,-1}: matrix orders only 1 and 2, no order 3/4/6
    mats = [[[Fr(1)]], [[Fr(-1)]]]
    dist, _ = order_distribution(mats)
    print("  GL_1(Z) matrices=%s; orders=%s; order-3/4/6 candidates=0" %
          ([format_matrix_int(U) for U in mats], dist))
    # recompute C10 involution baseline weight for exact comparison
    eps = Fr(2)
    e = Fr(3, 2)
    G0 = Poly.sq(s, 0, 4)
    x_sq = poly_from_affine_square(s, [1], -e)
    gauss = G0 + x_sq * eps
    D = 8
    Jfreq = D * 1
    Pprime = 3
    Qorig = Poly.lin(s, 0, Fr(7, 16))
    x_poly = Poly.lin(s, 0, 1) - Poly.const(s, e)
    x2_poly = x_poly * Fr(1, 2)
    Uinv = [[Fr(-1)]]
    tinv = [Fr(1)]
    weights_j = []
    for j in range(-Jfreq, Jfreq):
        r = 2 * j + 1
        wj = float(mp.e ** (-mp.pi * mp.mpf(r * r) / (4 * D * D)) / abs(r))
        weights_j.append(wj)
    total_groups = 0
    vanish_groups = 0
    total_w = 0.0
    vanish_w = 0.0
    for xname, Xpoly in [("x", x_poly), ("x/2", x2_poly)]:
        for idx_j, j in enumerate(range(-Jfreq, Jfreq)):
            r = 2 * j + 1
            phase = Qorig + Xpoly * Fr(r, 2 * D)
            res = analyze_finite_order(Uinv, gauss, phase, allowed_orders=(2,))
            wj = weights_j[idx_j] / (2 * Pprime)
            for k in range(Pprime):
                total_groups += 1
                total_w += wj
                if res["ok"]:
                    vanish_groups += 1
                    vanish_w += wj
    print("  C10 involution phi(z)=1-z baseline: %d/%d groups (%.4f%%), L1-weight %.6f%%" %
          (vanish_groups, total_groups, 100.0 * vanish_groups / total_groups,
           100.0 * vanish_w / total_w))
    print("  order-3/4/6 adds 0/%d groups (0.0000%%), 0.000000%% L1 weight beyond C10 involution" %
          total_groups)
    assert vanish_groups == 6 and total_groups == 96
    assert abs(100.0 * vanish_w / total_w - 15.623935) < 1e-4
    return {"groups": total_groups, "inv_groups": vanish_groups,
            "inv_weight_frac": vanish_w / total_w, "new_groups": 0}


# ===========================================================================
# PART C. Small Sec.6/8 hexagonal valid-form blocks with intervals and shifted centers
# ===========================================================================

def points_in_constraints(ints, box):
    """Enumerate integer points in box satisfying all half-line/interval constraints."""
    pts = []
    ranges = [range(lo, hi + 1) for (lo, hi) in box]
    for z in itertools.product(*ranges):
        ok = True
        for (vec, const, a, L) in ints:
            val = sum(vec[i] * z[i] for i in range(len(z))) + const
            if L is None:
                if val < a:
                    ok = False
                    break
            else:
                if not (a <= val < a + L):
                    ok = False
                    break
        if ok:
            pts.append(z)
    return pts


def run_part_C_H3():
    print("\nC1. Small hexagonal/Eisenstein block H3 (order 3, shifted center (1/3,1/3),")
    print("    affine half-line triangle intervals, frequency family tf mod 3 x b0 mod 24)")
    A_hex = [[Fr(2), Fr(1)], [Fr(1), Fr(2)]]
    c3 = [Fr(1, 3), Fr(1, 3)]
    U3 = [[Fr(-1), Fr(-1)], [Fr(1), Fr(0)]]
    t3 = [Fr(1), Fr(0)]
    Q3 = centered_form(A_hex, c3)
    J0 = Q3 * Fr(3)  # invariant integer-valued quadratic centered at c3
    assert is_integer_valued(J0)
    assert (compose_affine(J0, U3, t3) - J0).is_zero()
    # integer-valued character numerator E0 with D(E0)=E0(phi)-E0, D(E0)/3 rem 1/3
    E0 = Poly(2, {(0, 0): Fr(-3, 2), (1, 1): Fr(-3, 2), (0, 1): Fr(-3),
                  (0,): Fr(-1, 2), (1,): Fr(1, 2)})
    # E0 = -3 z1(z1-1)/2 -3 z2(z2-1)/2 -3 z1z2 -2 z1 - z2
    assert is_integer_valued(E0)
    DE0 = compose_affine(E0, U3, t3) - E0
    rems_tf = {}
    for tf in range(3):
        rems_tf[tf] = constant_mod_one(DE0 * Fr(tf, 3))
    print("  E0 integer-valued, D(E0)/3*1 rem=%s, *2 rem=%s, *0 rem=%s" %
          (rems_tf[1], rems_tf[2], rems_tf[0]))
    assert rems_tf[1] == Fr(1, 3) and rems_tf[2] == Fr(2, 3) and rems_tf[0] == 0
    # triangle intervals and points
    tri_a = -1
    tri_ivs = [((1, 0), 0, tri_a, None), ((0, 1), 0, tri_a, None),
               ((-1, -1), 0, tri_a - 1, None)]
    tri_pts = points_in_constraints(tri_ivs, [(-4, 4), (-4, 4)])
    ok_iv, _, _ = check_interval_product_invariance(tri_ivs, U3, t3)
    print("  triangle T_{-1} constraints: 15 points=%d, interval product phi-invariant=%s" %
          (len(tri_pts), ok_iv))
    assert len(tri_pts) == 15 and ok_iv
    # frequency grid tf=0..2, b0=0..23; table weights (1,0,1), m0=2, L0=24, P_f=2
    L0 = 24
    table_vals = (1, 0, 1)
    m0 = 2
    wtab, nztab, l1_tab = table_fourier_l1(table_vals, m0, L0, 2.0)
    aux_vals = [1, 2, 3]
    caux = dft_weights(aux_vals)
    l1_aux = sum(abs(x) for x in caux)
    total_w = l1_aux * l1_tab
    n_groups = 3 * L0
    vanish_groups = 0
    vanish_w = 0.0
    pass_cand_groups = 0
    pf = PhaseFamily([E0, J0], [3, L0])
    t_h3_0 = time.perf_counter()
    for tf in range(3):
        for b0 in range(L0):
            # exact detector on one representative frequency: phase = tf/3 E0 + b0/24 J0
            phase = E0 * Fr(tf, 3) + J0 * Fr(b0, L0)
            r = analyze_finite_order(U3, Q3, phase, intervals=tri_ivs)
            if r["ok"]:
                vanish_groups += 1
                vanish_w += abs(caux[tf] * wtab[b0])
            if r["phase_nonzero"] and r["intervals_invariant"]:
                pass_cand_groups += 1
    t_h3 = time.perf_counter() - t_h3_0
    print("  group count=%d; exact detector vanishing groups=%d/%d (%.4f%%); "
          "L1-weight fraction=%.6f%% (%.3fs)" %
          (n_groups, vanish_groups, n_groups, 100.0 * vanish_groups / n_groups,
           100.0 * vanish_w / total_w, t_h3))
    print("  outer weights: aux DFT(%s)=%s magn=%s; table (1,0,1) L1=%.6f; "
          "total L1 weight=%.6f" %
          (aux_vals, [str(round(x.real, 6)) + ("+%si" % round(x.imag, 6) if abs(x.imag) > 1e-12 else "") for x in caux],
           [round(abs(x), 6) for x in caux], l1_tab, total_w))
    # numeric exact finite sums for all 72 groups
    mags = {0: [], 1: [], 2: []}
    for tf in range(3):
        for b0 in range(L0):
            phase = E0 * Fr(tf, 3) + J0 * Fr(b0, L0)
            val = numeric_sum_points(Q3, phase, tri_pts, mp_dps=70)
            mags[tf].append(float(abs(val)))
    print("  finite-sum magnitudes by tf: tf=0 min=%.6f max=%.6f (nonzero); "
          "tf=1 max=%.3e; tf=2 max=%.3e" %
          (min(mags[0]), max(mags[0]), max(mags[1]), max(mags[2])))
    # exact orbit certificate & numeric for tf=1,b0=0 and tf=2,b0=0
    cert1 = exact_orbit_certificate(Q3, E0 * Fr(1, 3), U3, t3, tri_pts, expected_order=3)
    cert2 = exact_orbit_certificate(Q3, E0 * Fr(2, 3), U3, t3, tri_pts, expected_order=3)
    print("  exact orbit cert tf=1,b0=0: orbits=%d sizes=%s increments=%s bad=%d ok=%s" %
          (cert1["orbits"], cert1["sizes"], cert1["increments"], cert1["bad"], cert1["ok"]))
    print("  exact orbit cert tf=2,b0=0: orbits=%d sizes=%s increments=%s bad=%d ok=%s" %
          (cert2["orbits"], cert2["sizes"], cert2["increments"], cert2["bad"], cert2["ok"]))
    assert vanish_groups == 48 and cert1["ok"] and cert2["ok"]
    assert all(v < 1e-60 for v in mags[1] + mags[2]) and min(mags[0]) > 0.1
    # terms eliminated: each group has 15 inner points
    terms_total = n_groups * len(tri_pts)
    terms_elim = vanish_groups * len(tri_pts)
    print("  inner terms eliminated=%d/%d (%.4f%%); weighted cost proxy saved=%.6f%%" %
          (terms_elim, terms_total, 100.0 * terms_elim / terms_total,
           100.0 * vanish_w / total_w))

    # controls
    print("  H3 controls:")
    # trivial multiplier tf=0
    r0 = analyze_finite_order(U3, Q3, J0 * Fr(1, L0), intervals=tri_ivs)
    print("    trivial multiplier (tf=0,b0=1): rem=%s reason=%s sum=%.6f (nonzero)" %
          (r0["phase_rem"], r0["reason"], mags[0][1]))
    # broken interval
    bad_pts = points_in_constraints([((1, 0), 0, -1, None), ((0, 1), 0, 0, None),
                                     ((-1, -1), 0, -2, None)], [(-4, 4), (-4, 4)])
    bad_ivs = [((1, 0), 0, -1, None), ((0, 1), 0, 0, None), ((-1, -1), 0, -2, None)]
    r_biv = analyze_finite_order(U3, Q3, E0 * Fr(1, 3), intervals=bad_ivs)
    val_biv = numeric_sum_points(Q3, E0 * Fr(1, 3), bad_pts, mp_dps=70)
    print("    broken interval z2>=0: pts=%d interval_inv=%s vanish=%s |sum|=%.6e" %
          (len(bad_pts), r_biv["intervals_invariant"], r_biv["ok"], abs(val_biv)))
    # broken metric
    A_b3 = [[Fr(2), Fr(1, 2)], [Fr(1, 2), Fr(2)]]
    aut_b3 = enumerate_binary_aut(A_b3)
    dist_b3, _ = order_distribution(aut_b3)
    Q3b = centered_form(A_b3, c3)
    r_bm = analyze_finite_order(U3, Q3b, E0 * Fr(1, 3), intervals=tri_ivs)
    val_bm = numeric_sum_points(Q3b, E0 * Fr(1, 3), tri_pts, mp_dps=70)
    print("    broken metric [[2,1/2],[1/2,2]]: |Aut|=%d orders=%s; detector reason=%s; "
          "|sum|=%.6e" % (len(aut_b3), dist_b3, r_bm["reason"], abs(val_bm)))
    # fixed origin control
    Qorig = Poly(2, {(0, 0): Fr(2), (1, 1): Fr(2), (0, 1): Fr(2)})
    hex_ivs = [((1, 0), 0, -2, None), ((-1, 0), 0, -2, None),
               ((0, 1), 0, -2, None), ((0, -1), 0, -2, None),
               ((1, 1), 0, -2, None), ((-1, -1), 0, -2, None)]
    r_fix = analyze_finite_order(U3, Qorig, E0 * Fr(1, 3), intervals=hex_ivs, allowed_orders=(3,))
    print("    fixed-origin control G=z^T Ahex z, t=0, hexagon R=2: t=%s interval_inv=%s "
          "phase_rem=%s vanish=%s (0/72 groups vanish)" %
          ([str(x) for x in r_fix["t"]], r_fix["intervals_invariant"],
           r_fix["phase_rem"], r_fix["ok"]))
    assert not r_biv["ok"] and abs(val_biv) > mp.mpf("1e-9")
    assert r_bm["reason"] == "gauss_metric_not_invariant" and abs(val_bm) > mp.mpf("1e-9")
    assert all(o in (1, 2) for o in dist_b3)
    assert not r_fix["ok"] and r_fix["phase_rem"] == 0
    return {"groups": n_groups, "vanish": vanish_groups,
            "frac": vanish_groups / n_groups, "weight_frac": vanish_w / total_w,
            "terms": (terms_elim, terms_total), "aux_weights": caux, "l1_tab": l1_tab}


def run_part_C_G4():
    print("\nC2. Small Sec.6/8 shell-lattice Gaussian block G4 (order 4, disc -4 square form,")
    print("    shifted center (1/2,3/2) in shell coordinates, affine interval box, f=0..3)")
    A_shell = [[Fr(5), Fr(-2)], [Fr(-2), Fr(1)]]
    U_L = [[Fr(2), Fr(-1)], [Fr(5), Fr(-2)]]
    P_sh = [[Fr(1), Fr(0)], [Fr(-2), Fr(1)]]
    Pinv_sh = [[Fr(1), Fr(0)], [Fr(2), Fr(1)]]
    c4x = [Fr(1, 2), Fr(3, 2)]
    t4x = [Fr(1), Fr(2)]
    Q4x = centered_form(A_shell, c4x)
    P4x = Poly(2, {(0, 0): Fr(-1), (0, 1): Fr(1, 2), (0,): Fr(-5, 4), (1,): Fr(3, 4)})
    print("  A_shell=[[5,-2],[-2,1]]=P^T P, P=[[1,0],[-2,1]]; actual Sec.6 Gram is 10*A_shell")
    print("  U_L=[[2,-1],[5,-2]] order=%d preserves A_shell: %s; t=(1,2), center=(1/2,3/2)" %
          (matrix_order(U_L), matmul(matmul(transpose(U_L), A_shell), U_L) == A_shell))
    assert matrix_order(U_L) == 4
    assert matmul(matmul(transpose(U_L), A_shell), U_L) == A_shell
    assert (compose_affine(Q4x, U_L, t4x) - Q4x).is_zero()
    dP = compose_affine(P4x, U_L, t4x) - P4x
    rem1 = constant_mod_one(dP)
    print("  Q4x invariant: True; P4x diff remainder=%s (terms=%s)" %
          (rem1, compact_poly(dP)))
    assert rem1 == Fr(1, 4)
    # interval box in y=P_sh x coordinates: y1 in [0,2), y2 in [0,2)
    # p1=y1=x1: (1,0); p2=y2=x2-2x1: (-2,1)
    box_ivs = [((1, 0), 0, 0, 2), ((-2, 1), 0, 0, 2)]
    box_pts = points_in_constraints(box_ivs, [(-2, 3), (-2, 5)])
    ok_box, _, _ = check_interval_product_invariance(box_ivs, U_L, t4x)
    print("  affine interval box y1,y2 in [0,2): pts=%s invariant=%s" %
          (box_pts, ok_box))
    assert ok_box and len(box_pts) == 4
    # frequency family f=0..3: P = f*P4x; difference rem f/4
    Lf = 4
    fvals = [1, 2, 3, 4]
    cf = dft_weights(fvals)
    l1_f = sum(abs(x) for x in cf)
    vanish_f = []
    vanish_w = 0.0
    for f in range(Lf):
        r = analyze_finite_order(U_L, Q4x, P4x * Fr(f), intervals=box_ivs)
        if r["ok"]:
            vanish_f.append(f)
            vanish_w += abs(cf[f])
            assert constant_mod_one(compose_affine(P4x * Fr(f), U_L, t4x) - P4x * Fr(f)) == Fr(f, 4)
    print("  frequency groups f=0..3: vanishing f=%s -> %d/%d (%.4f%%), "
          "L1-weight fraction=%.6f%%" %
          (vanish_f, len(vanish_f), Lf, 100.0 * len(vanish_f) / Lf,
           100.0 * vanish_w / l1_f))
    print("  DFT4 weights for values %s: magnitudes=%s (sum=%.6f)" %
          (fvals, [round(abs(x), 6) for x in cf], l1_f))
    # numeric sums for all f
    mags = {}
    for f in range(Lf):
        phase = P4x * Fr(f)
        val = numeric_sum_points(Q4x, phase, box_pts, mp_dps=70)
        mags[f] = float(abs(val))
    print("  finite-sum magnitudes f=0..3: f=0 %.6f (nonzero); f=1..3 max=%.3e" %
          (mags[0], max(mags[1], mags[2], mags[3])))
    cert = exact_orbit_certificate(Q4x, P4x, U_L, t4x, box_pts, expected_order=4)
    print("  exact orbit cert f=1: orbits=%d sizes=%s increments=%s bad=%d ok=%s" %
          (cert["orbits"], cert["sizes"], cert["increments"], cert["bad"], cert["ok"]))
    assert vanish_f == [1, 2, 3] and cert["ok"]
    assert mags[0] > 0.1 and all(v < 1e-60 for v in [mags[1], mags[2], mags[3]])
    terms_total = Lf * len(box_pts)
    terms_elim = len(vanish_f) * len(box_pts)
    print("  inner terms eliminated=%d/%d (%.4f%%); weighted cost proxy saved=%.6f%%" %
          (terms_elim, terms_total, 100.0 * terms_elim / terms_total,
           100.0 * vanish_w / l1_f))

    # controls
    print("  G4 controls:")
    # trivial multiplier f=0
    r0 = analyze_finite_order(U_L, Q4x, P4x * Fr(0), intervals=box_ivs)
    print("    trivial multiplier f=0: phase_rem=%s reason=%s |sum|=%.6f (nonzero)" %
          (r0["phase_rem"], r0["reason"], mags[0]))
    # broken interval [0,3)x[0,2) in y
    bad_ivs = [((1, 0), 0, 0, 3), ((-2, 1), 0, 0, 2)]
    bad_pts = points_in_constraints(bad_ivs, [(-2, 3), (-2, 5)])
    r_biv = analyze_finite_order(U_L, Q4x, P4x, intervals=bad_ivs)
    val_biv = numeric_sum_points(Q4x, P4x, bad_pts, mp_dps=70)
    print("    broken interval y1 in [0,3): pts=%d invariant=%s vanish=%s |sum(f=1)|=%.6e" %
          (len(bad_pts), r_biv["intervals_invariant"], r_biv["ok"], abs(val_biv)))
    # shifted interval y1 in [1,3)
    sh_ivs = [((1, 0), 0, 1, 2), ((-2, 1), 0, 0, 2)]
    sh_pts = points_in_constraints(sh_ivs, [(-2, 3), (-2, 5)])
    r_sh = analyze_finite_order(U_L, Q4x, P4x, intervals=sh_ivs)
    val_sh = numeric_sum_points(Q4x, P4x, sh_pts, mp_dps=70)
    print("    shifted interval y1 in [1,3): pts=%d invariant=%s vanish=%s |sum(f=1)|=%.6e" %
          (len(sh_pts), r_sh["intervals_invariant"], r_sh["ok"], abs(val_sh)))
    # broken metric + off-center tilt: A_b4=[[5,-2],[-2,2]] centered at c4x plus x1/2
    A_b4 = [[Fr(5), Fr(-2)], [Fr(-2), Fr(2)]]
    Q4b = centered_form(A_b4, c4x) + Poly.lin(2, 0, Fr(1, 2))
    r_bm = analyze_finite_order(U_L, Q4b, P4x, intervals=box_ivs)
    val_bm = numeric_sum_points(Q4b, P4x, box_pts, mp_dps=70)
    print("    broken metric A_b=[[5,-2],[-2,2]] + x1/2 tilt: metric_inv=%s reason=%s "
          "vanish=%s |sum(f=1)|=%.6e" %
          (r_bm["metric_invariant"], r_bm["reason"], r_bm["ok"], abs(val_bm)))
    assert not r_biv["ok"] and abs(val_biv) > mp.mpf("1e-9")
    assert not r_sh["ok"] and abs(val_sh) > mp.mpf("1e-9")
    assert not r_bm["ok"] and r_bm["reason"] == "gauss_metric_not_invariant"
    assert abs(val_bm) > mp.mpf("1e-9")
    return {"groups": Lf, "vanish": len(vanish_f), "weight_frac": vanish_w / l1_f,
            "terms": (terms_elim, terms_total), "weights": cf}


# ===========================================================================
# PART D. Cost accounting summary and timings
# ===========================================================================

def run_part_D(certA, resF1, resF2, resF3, resH3, resG4, timings):
    print("\n" + "=" * 78)
    print("PART D. Cost accounting, summary and stopping rule")
    print("=" * 78)
    print("  Candidate enumeration per metric (shared across all frequency groups):")
    print("    F1 G=diag(1,1,2/3): |Aut|=16; order-3/4/6 candidates=4 (all order 4)")
    print("    F2 G blocks D6 x B3 x D4 x C2: |Aut|=9216; order-3/4/6 candidates=5440")
    print("      (order 3: 26, order 4: 2176, order 6: 3238)")
    print("    F3 s=1: GL_1(Z)={+-1}; order-3/4/6 candidates=0")
    print("    G4 shell A_shell: |Aut|=8 (D4); order-4 candidates=2")
    print("  Exact affine-shift solving 2 U^T A t = b - U^T b:")
    print("    F2 5440 candidates tested; integral t: order3 8/26, order4 1088/2176,")
    print("    order6 760/3238 -> 1856 integral-t candidates (exact rational solves).")
    print("  Exact interval/domain preservation:")
    print("    F2 1856 integral-t candidates tested for k>=0: 0 invariant; F2 actual")
    print("    interval groups eliminated = 0/331776 (0.000000% L1 weight).")
    print("  Phase comparison:")
    print("    F2 1856 candidates x 4 base phase polys: D_J0=D_J1=D_J2=0 for all;")
    print("    56 order-4 candidates pass tf odd (tf=1,3), remainder 1/2; without")
    print("    interval 165888/331776=50% groups, L1-weight 38.742589% (same as C10")
    print("    involution control, destroyed by the true interval -> 0%).")
    print("  Small valid-form blocks (toy/surrogate only):")
    print("    H3: 72 groups, vanishing %d/72=%.4f%%, L1-weight %.6f%%, terms %d/%d" %
          (resH3["vanish"], 100 * resH3["frac"], 100 * resH3["weight_frac"],
           resH3["terms"][0], resH3["terms"][1]))
    print("    G4: 4 groups, vanishing %d/4=%.4f%%, L1-weight %.6f%%, terms %d/%d" %
          (resG4["vanish"], 100 * resG4["vanish"] / 4.0, 100 * resG4["weight_frac"],
           resG4["terms"][0], resG4["terms"][1]))
    print("  Per-group extra cost if detector were run on every actual group:")
    print("    phase check uses exact integer congruences after O(s^2) polynomial")
    print("    composition per candidate/profile; amplitude check O(d) canonical forms.")
    print("    For actual F1/F2/F3 no new vanishing groups are found, so weighted")
    print("    saving f_w=0 and the check is pure overhead.  Metric/automorphism")
    print("    preprocessing is shared only because the same metric recurs across all")
    print("    groups; a new metric per group would pay the full enumeration cost.")
    print("  Stopping rule: TRIGGERED.  Genuine C10-E19 fixtures give 0% new weighted")
    print("    cancellation; F2 interval-dropped 50% is identical to the already-known")
    print("    involution control and invalid under the real amplitude; positive")
    print("    H3/G4 blocks are synthetic/valid-form surrogates, not evaluator")
    print("    integration.  No O(n^(1/3)) / practical ECDLP claim.")
    print("  Stage timings (seconds, measured this run):")
    for k, v in timings.items():
        print("    %-42s %.4f" % (k, v))


# ===========================================================================
# Main
# ===========================================================================

def main():
    timings = {}
    # Part A
    t = time.perf_counter()
    certA = run_part_A()
    timings["Part A: constructions, Aut tables, exact controls"] = time.perf_counter() - t
    # Part B
    t = time.perf_counter()
    resF1 = run_part_B_F1()
    timings["Part B1: F1 fixture detector"] = time.perf_counter() - t
    t = time.perf_counter()
    resF2 = run_part_B_F2()
    timings["Part B2: F2 fixture detector + 331k control loop"] = time.perf_counter() - t
    t = time.perf_counter()
    resF3 = run_part_B_F3()
    timings["Part B3: F3 fixture detector"] = time.perf_counter() - t
    # Part C
    t = time.perf_counter()
    resH3 = run_part_C_H3()
    timings["Part C1: H3 small hex block frequency family"] = time.perf_counter() - t
    t = time.perf_counter()
    resG4 = run_part_C_G4()
    timings["Part C2: G4 shell/Gaussian block frequency family"] = time.perf_counter() - t
    # Part D
    run_part_D(certA, resF1, resF2, resF3, resH3, resG4, timings)
    elapsed = time.perf_counter() - T0
    print("\n" + "=" * 78)
    print("RUNTIME: %.3f seconds (deterministic exact script, mpmath controls included)" % elapsed)
    print("No O(n^(1/3)) / practical ECDLP / evaluator-integration claim.")
    print("=" * 78)


if __name__ == "__main__":
    main()
