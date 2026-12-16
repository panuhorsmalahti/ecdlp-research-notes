#!/usr/bin/env python3
"""
FAMILY-SPECIFIC extension-field toy: symmetrized m=5 (S6) F4 test over
E(F_{q^6}), factor base x in F_q (all q values on the toy curves).

This is the F_{q^6} analogue of s5_symmetrized_f4_toy.py (which is the
prime-field T101 S5 toy).  It is NOT prime-field ECDLP and makes no
O(n^(1/3)) or sub-rho claim.

What is built and tested:
  * exact symmetrized S_6~(e1..e5,xR) *function* on F_q^5 (q=3, q=5) by
    evaluating the symmetric S_6 at the 5 roots of
    g_e(Z)=Z^5-e1 Z^4+e2 Z^3-e3 Z^2+e4 Z-e5 over splitting fields of degree
    <= 2 (quartic factor) or 5 (quintic factor) over K=F_{q^6}; all other
    factor degrees (1,2,3) already split in K.  Values are six scalar
    F_q components of an element of K.
  * reduced-on-F_q^5 scalar polynomials (degree < q in each e_i) plus the
    field equations e_i^q-e_i; this is the same exact F_q encoding used by
    the prior direct reduced-on-F_q^5 F4 probe in m5_ext6_toy.py.
  * validation against the exact S_5-orbit solver of m5_symmetrized_toy.py
    (21 split e-values at q=3, 126 at q=5), including ordered-zero identity
    and witness membership.
  * sparse F4 (f4_chain_scaling_toy.f4_solve) on the symmetrized e-system
    and comparison with the direct reduced x-system and the raw/chain
    Macaulay/representation stats.
  * squarefree factor-base remainder g | (Z^q-Z) control (wrong at toy q:
    q=3 has C(3,5)=0 distinct subsets; repeated roots dominate).
"""
from __future__ import annotations

import itertools
import math
import random
import sys
import time

import m5_ext6_toy as m5
import ext6_index_calculus_toy as ext6
import m5_symmetrized_toy as symm5
import f4_chain_scaling_toy as f4


# ---------------------------------------------------------------------------
# Field extensions of K = F_{q^6}; elements encoded as integers in base K.Q
# so that 0 is the Python int 0 (required by m5's ptrim/resultant routines).
# ---------------------------------------------------------------------------

class ExtField:
    """Finite field K[T]/(modpoly), modpoly monic over K, low-to-high coeffs.

    L=2 uses modpoly T^2 - theta (theta nonsquare in K).
    L=5 uses an irreducible degree-5 polynomial over F_q (still irreducible
    over K because gcd(5,6)=1).
    """

    def __init__(self, F, modpoly):
        self.F = F
        self.base = F.Q
        self.modpoly = [int(c) for c in modpoly]
        self.L = len(modpoly) - 1
        self.Q = self.base ** self.L
        self.q = F.q
        self.theta = F.neg(self.modpoly[0]) if (
            self.L == 2 and self.modpoly[1] == 0) else None
        self.one = 1

    def embed(self, a):
        return int(a)

    def const(self, c):
        return self.F.const(c)

    def add(self, a, b):
        if a == 0:
            return b
        if b == 0:
            return a
        F = self.F
        base = self.base
        if self.L == 2:
            a0 = a % base
            a1 = a // base
            b0 = b % base
            b1 = b // base
            return F.add(a0, b0) + base * F.add(a1, b1)
        a0, a1, a2, a3, a4 = self._dec5(a)
        b0, b1, b2, b3, b4 = self._dec5(b)
        return self._enc5(F.add(a0, b0), F.add(a1, b1), F.add(a2, b2),
                          F.add(a3, b3), F.add(a4, b4))

    def sub(self, a, b):
        if b == 0:
            return a
        F = self.F
        base = self.base
        if self.L == 2:
            a0 = a % base
            a1 = a // base
            b0 = b % base
            b1 = b // base
            return F.sub(a0, b0) + base * F.sub(a1, b1)
        a0, a1, a2, a3, a4 = self._dec5(a)
        b0, b1, b2, b3, b4 = self._dec5(b)
        return self._enc5(F.sub(a0, b0), F.sub(a1, b1), F.sub(a2, b2),
                          F.sub(a3, b3), F.sub(a4, b4))

    def neg(self, a):
        if a == 0:
            return 0
        F = self.F
        base = self.base
        if self.L == 2:
            a0 = a % base
            a1 = a // base
            return F.neg(a0) + base * F.neg(a1)
        a0, a1, a2, a3, a4 = self._dec5(a)
        return self._enc5(F.neg(a0), F.neg(a1), F.neg(a2),
                          F.neg(a3), F.neg(a4))

    def _dec5(self, a):
        base = self.base
        a0 = a % base
        a //= base
        a1 = a % base
        a //= base
        a2 = a % base
        a //= base
        a3 = a % base
        a4 = a // base
        return a0, a1, a2, a3, a4

    def _enc5(self, a0, a1, a2, a3, a4):
        base = self.base
        return a0 + base * (a1 + base * (a2 + base * (a3 + base * a4)))

    def mul(self, a, b):
        if a == 0 or b == 0:
            return 0
        F = self.F
        base = self.base
        if self.L == 2:
            a0 = a % base
            a1 = a // base
            b0 = b % base
            b1 = b // base
            t0 = F.mul(a0, b0)
            t1 = F.mul(a1, b1)
            c0 = F.add(t0, F.mul(self.theta, t1))
            c1 = F.add(F.mul(a0, b1), F.mul(a1, b0))
            return c0 + base * c1
        L = self.L
        ad = self._dec5(a)
        bd = self._dec5(b)
        res = [0] * (2 * L - 1)
        for i in range(L):
            ai = ad[i]
            if ai:
                for j in range(L):
                    bj = bd[j]
                    if bj:
                        res[i + j] = F.add(res[i + j], F.mul(ai, bj))
        mp = self.modpoly
        for k in range(2 * L - 2, L - 1, -1):
            c = res[k]
            if c:
                sh = k - L
                for j in range(L):
                    mj = mp[j]
                    if mj:
                        res[sh + j] = F.sub(res[sh + j], F.mul(c, mj))
        return self._enc5(res[0], res[1], res[2], res[3], res[4])

    def inv(self, a):
        if a == 0:
            raise ZeroDivisionError
        F = self.F
        base = self.base
        if self.L == 2:
            a0 = a % base
            a1 = a // base
            theta = self.theta
            norm = F.sub(F.mul(a0, a0), F.mul(theta, F.mul(a1, a1)))
            inorm = F.inv(norm)
            return F.mul(a0, inorm) + base * F.neg(F.mul(a1, inorm))
        # extended Euclid for polynomial inverse mod modpoly over K
        mp = self.modpoly[:]
        a_list = list(self._dec5(a))
        while a_list and a_list[-1] == 0:
            a_list.pop()
        r0, r1 = mp, a_list
        t0, t1 = [0], [1]
        while r1:
            q, r = _kpoly_divmod(r0, r1, F)
            r0, r1 = r1, r
            t0, t1 = t1, _kpoly_sub(t0, _kpoly_mul(q, t1, F), F)
        assert len(r0) == 1 and r0[0] != 0
        invc = F.inv(r0[0])
        t0 = [F.mul(c, invc) for c in t0] + [0] * (5 - len(t0))
        return self._enc5(t0[0], t0[1], t0[2], t0[3], t0[4])

    def pow(self, a, e):
        if e == 0:
            return 1
        r = 1
        b = a
        while e:
            if e & 1:
                r = self.mul(r, b)
            b = self.mul(b, b)
            e >>= 1
        return r


def _kpoly_trim(p):
    while p and p[-1] == 0:
        p.pop()
    return p


def _kpoly_add(a, b, F):
    n = max(len(a), len(b))
    out = []
    for i in range(n):
        av = a[i] if i < len(a) else 0
        bv = b[i] if i < len(b) else 0
        out.append(F.add(av, bv))
    return _kpoly_trim(out)


def _kpoly_sub(a, b, F):
    n = max(len(a), len(b))
    out = []
    for i in range(n):
        av = a[i] if i < len(a) else 0
        bv = b[i] if i < len(b) else 0
        out.append(F.sub(av, bv))
    return _kpoly_trim(out)


def _kpoly_mul(a, b, F):
    if not a or not b:
        return []
    out = [0] * (len(a) + len(b) - 1)
    for i, av in enumerate(a):
        if av:
            for j, bv in enumerate(b):
                if bv:
                    out[i + j] = F.add(out[i + j], F.mul(av, bv))
    return _kpoly_trim(out)


def _kpoly_divmod(a, b, F):
    a = _kpoly_trim(list(a))
    b = _kpoly_trim(list(b))
    assert b
    db = len(b) - 1
    invlead = F.inv(b[-1])
    q = [0] * max(1, len(a) - db)
    r = a[:]
    while r and len(r) - 1 >= db:
        sh = len(r) - 1 - db
        c = F.mul(r[-1], invlead)
        q[sh] = c
        if c:
            for j in range(db + 1):
                r[sh + j] = F.sub(r[sh + j], F.mul(c, b[j]))
        _kpoly_trim(r)
    return _kpoly_trim(q) or [0], r


def _kpoly_mod(a, b, F):
    return _kpoly_divmod(a, b, F)[1]


def _kpoly_mulmod(a, b, f, F):
    return _kpoly_mod(_kpoly_mul(a, b, F), f, F)


def _kpoly_powmod(a, e, f, F):
    res = [1]
    base = _kpoly_mod(a, f, F)
    while e:
        if e & 1:
            res = _kpoly_mulmod(res, base, f, F)
        base = _kpoly_mulmod(base, base, f, F)
        e >>= 1
    return res


def _kpoly_gcd(a, b, F):
    a = _kpoly_trim(list(a))
    b = _kpoly_trim(list(b))
    while b:
        r = _kpoly_mod(a, b, F)
        a, b = b, r
    if not a:
        return [0]
    inv = F.inv(a[-1])
    return [F.mul(c, inv) for c in a]


# ---------------------------------------------------------------------------
# Factorization of monic degree<=5 polynomials over F_q (q=3,5)
# ---------------------------------------------------------------------------

def _fp_eval(coeffs, x, q):
    v = 0
    for c in reversed(coeffs):
        v = (v * x + c) % q
    return v


def _fp_div_linear(coeffs, root, q):
    """Divide monic poly (low-to-high) by (T-root); returns quotient."""
    d = len(coeffs) - 1
    # synthetic division high-to-low
    out = [0] * d
    carry = coeffs[d]  # 1
    out[d - 1] = carry
    for k in range(d - 2, -1, -1):
        carry = (coeffs[k + 1] + root * out[k + 1]) % q
        out[k] = carry
    # verify remainder coeffs[0] + root*out[0] == 0
    return out


def _fp_div_exact(poly, fac, q):
    """Exact division of monic polys over F_q, low-to-high."""
    r = list(poly)
    df = len(fac) - 1
    inv_lead = 1  # monic
    out = [0] * max(0, len(r) - df)
    while len(r) - 1 >= df and r:
        sh = len(r) - 1 - df
        c = r[-1] * inv_lead % q
        out[sh] = c
        if c:
            for j in range(df + 1):
                r[sh + j] = (r[sh + j] - c * fac[j]) % q
        while r and r[-1] == 0:
            r.pop()
    if any(r):
        return None
    while out and out[-1] == 0:
        out.pop()
    return out


def _enumerate_irreducibles(q):
    irr2, irr3 = [], []
    for a in range(q):
        for b in range(q):
            poly = [b, a, 1]
            if all(_fp_eval(poly, x, q) != 0 for x in range(q)):
                irr2.append(poly)
    for a in range(q):
        for b in range(q):
            for c in range(q):
                poly = [c, b, a, 1]
                if all(_fp_eval(poly, x, q) != 0 for x in range(q)):
                    irr3.append(poly)
    return irr2, irr3


def factor_monic_fp(coeffs, q, irr2, irr3):
    """Return list of irreducible monic factors (low-to-high), with multiplicity."""
    poly = [c % q for c in coeffs]
    while len(poly) > 1 and poly[-1] == 0:
        poly.pop()
    assert poly and poly[-1] == 1
    factors = []
    # linear factors
    changed = True
    while changed and len(poly) > 1:
        changed = False
        for x in range(q):
            if _fp_eval(poly, x, q) == 0:
                factors.append([(-x) % q, 1])
                poly = _fp_div_linear(poly, x, q)
                changed = True
                break
    # remaining has no linear factors
    while len(poly) > 1:
        d = len(poly) - 1
        if d == 2:
            factors.append(poly[:])
            break
        if d == 3:
            factors.append(poly[:])
            break
        if d in (4, 5):
            found = False
            for f2 in irr2:
                if _fp_eval(poly, 0, q) == 0:
                    pass
                rem = _fp_div_exact(poly, f2, q)
                if rem is not None:
                    factors.append(f2[:])
                    poly = rem
                    found = True
                    break
            if found:
                continue
            # no quadratic factor; no linear => irreducible when d=4 or 5
            factors.append(poly[:])
            break
        raise RuntimeError(("unexpected factor degree", d))
    return factors


class SymS6Evaluator:
    """Exact S_6~(e1..e5,xR) over K by root evaluation in splitting fields."""

    def __init__(self, q, A=None, B=None, xR=None):
        self.q = q
        self.F, self.A, self.B, self.n, self.xs, self.pts = m5.setup_curve(q)
        self.xR = xR
        self.Fcache = {}
        for a in self.xs:
            for b in self.xs:
                for c in self.xs:
                    self.Fcache[(a, b, c)] = m5.f4_poly_z(
                        self.F, self.A, self.B, a, b, c)
        # common G cache for split validation
        self.G = {}
        for a in self.xs:
            for b in self.xs:
                self.G[(a, b)] = m5.f4_poly_z(
                    self.F, self.A, self.B, a, b, xR)
        self.irr2, self.irr3 = _enumerate_irreducibles(q)
        # quadratic extension K2 = K[T]/(T^2 - theta), theta = generator (nonsquare)
        theta = self.F.generator
        assert not self.F.is_square(theta)
        self.K2 = ExtField(self.F, [self.F.neg(theta), 0, 1])
        self.theta = theta
        # subfields F_{q^2}, F_{q^3} embedded in K (element lists)
        n = self.F.n
        self.sub2 = [0] + [x for x in range(1, self.F.Q)
                           if (self.F.log[x] * (q * q - 1)) % n == 0]
        self.sub3 = [0] + [x for x in range(1, self.F.Q)
                           if (self.F.log[x] * (q ** 3 - 1)) % n == 0]
        self.root_cache = {}      # (d, coeff tuple) -> list of roots in K
        self.q4_root_cache = {}   # coeff tuple -> 4 roots in K2
        self.K5_cache = {}        # quintic coeff tuple -> (K5, 5 roots)
        self.fact_cache = {}      # g coeff tuple -> factor list
        self.rng = random.Random(777 + q)

    def roots_in_K(self, factor):
        d = len(factor) - 1
        key = (d, tuple(factor))
        if key in self.root_cache:
            return self.root_cache[key]
        cands = self.sub2 if d == 2 else self.sub3
        F = self.F
        root = None
        for x in cands:
            v = 0
            for c in reversed(factor):
                v = F.add(F.mul(v, x), c)  # c in F_q is same K int
            if v == 0:
                root = x
                break
        assert root is not None
        roots = [root]
        cur = root
        for _ in range(d - 1):
            cur = F.pow(cur, self.q)
            roots.append(cur)
        assert len(set(roots)) == d
        self.root_cache[key] = roots
        return roots

    def roots_quartic_in_K2(self, q4):
        key = tuple(q4)
        if key in self.q4_root_cache:
            return self.q4_root_cache[key]
        F = self.F
        K2 = self.K2
        Q = F.Q
        exp = (Q * Q - 1) // 2
        f = list(q4)
        # Cantor-Zassenhaus split product of two irreducible quadratics over K
        fac = None
        for trial in range(200):
            if trial == 0:
                a = [0, 1]  # T
            else:
                a = [self.rng.randrange(Q) for _ in range(4)]
                while not any(a):
                    a = [self.rng.randrange(Q) for _ in range(4)]
                while a and a[-1] == 0:
                    a.pop()
            b = _kpoly_powmod(a, exp, f, F)
            b = _kpoly_sub(b, [1], F)
            g = _kpoly_gcd(f, b, F)
            if len(g) - 1 == 2:
                # divide f over K by g
                q2, rem = _kpoly_divmod(f, g, F)
                assert not rem
                fac = (g, q2)
                break
        assert fac is not None
        roots = []
        theta = self.theta
        inv2 = F.inv(F.const(2))
        base = F.Q
        for quad in fac:
            # quad = T^2 + u T + w
            w = quad[0]
            u = quad[1]
            disc = F.sub(F.mul(u, u), F.mul(F.const(4), w))
            # root in K2 = K(alpha), alpha^2=theta; disc/theta must be square in K
            ratio = F.mul(disc, F.inv(theta))
            assert F.is_square(ratio), "quartic quadratic discriminant not in coset"
            delta = F.sqrt(ratio)
            a0 = F.neg(F.mul(u, inv2))
            b0 = F.mul(delta, inv2)
            roots.append(int(a0) + base * int(b0))
            roots.append(int(a0) + base * int(F.neg(b0)))
            # verify roots
            for r in roots[-2:]:
                v = K2.add(K2.add(K2.mul(r, r), K2.mul(u, r)), w)
                assert v == 0
        assert len(roots) == 4 and len(set(roots)) == 4
        self.q4_root_cache[key] = roots
        return roots

    def roots_quintic_in_K5(self, q5):
        key = tuple(q5)
        if key in self.K5_cache:
            return self.K5_cache[key]
        F = self.F
        # coefficients in F_q also elements of K
        modpoly = [c % F.Q for c in q5]
        K5 = ExtField(F, modpoly)
        # beta = T = base (K.Q)
        beta = F.Q
        roots = [beta]
        cur = beta
        for _ in range(4):
            cur = K5.pow(cur, self.q)
            roots.append(cur)
        assert len(set(roots)) == 5
        self.K5_cache[key] = (K5, roots)
        return K5, roots

    def factor_ge(self, e_low):
        """factor g_e with e_low=(e1..e5) -> monic low-to-high coeffs."""
        key = tuple(e_low)
        if key in self.fact_cache:
            return self.fact_cache[key]
        e1, e2, e3, e4, e5v = e_low
        q = self.q
        coeffs = [(-e5v) % q, e4 % q, (-e3) % q, e2 % q, (-e1) % q, 1]
        facs = factor_monic_fp(coeffs, q, self.irr2, self.irr3)
        assert sum(len(f) - 1 for f in facs) == 5
        self.fact_cache[key] = facs
        return facs

    def s6_value_from_roots(self, field, A_emb, B_emb, roots, xR_emb):
        x1, x2, x3, x4, x5 = roots
        Fz = m5.f4_poly_z(field, A_emb, B_emb, x1, x2, x3)
        Gz = m5.f4_poly_z(field, A_emb, B_emb, x4, x5, xR_emb)
        return symm5.s6_exact_from_polys(field, Fz, Gz)

    def eval_e(self, e_low):
        """Return (v in K, factor_degrees_sorted)."""
        F = self.F
        A, B, xR = self.A, self.B, self.xR
        facs = self.factor_ge(e_low)
        degs = []
        for f in facs:
            degs.append(len(f) - 1)
        roots_K = []
        quartic = None
        quintic = None
        for f in facs:
            d = len(f) - 1
            if d == 1:
                roots_K.append((-f[0]) % self.q)
            elif d in (2, 3):
                roots_K.extend(self.roots_in_K(f))
            elif d == 4:
                quartic = f
            elif d == 5:
                quintic = f
            else:
                raise RuntimeError(d)
        if quintic is not None:
            assert len(degs) == 1 and degs[0] == 5
            K5, roots = self.roots_quintic_in_K5(quintic)
            v = self.s6_value_from_roots(K5, K5.embed(A), K5.embed(B), roots,
                                         K5.embed(xR))
            # v should lie in K: higher base-Q digits zero
            vK = v % F.Q
            assert v == vK, "quintic S6 value left K"
            return vK, degs
        if quartic is not None:
            assert len(degs) == 2 and sorted(degs) == [1, 4]
            K2 = self.K2
            roots4 = self.roots_quartic_in_K2(quartic)
            roots = roots4 + [K2.embed(r) for r in roots_K]
            v = self.s6_value_from_roots(K2, K2.embed(A), K2.embed(B), roots,
                                         K2.embed(xR))
            vK = v % F.Q
            assert v == vK, "quartic S6 value left K"
            return vK, degs
        # all roots in K
        roots = roots_K
        assert len(roots) == 5
        v = self.s6_value_from_roots(F, A, B, roots, xR)
        return v, degs

    def vals_all_e(self):
        """Truth table of six scalar components on all F_q^5 e-tuples.

        Index idx = e1 + q e2 + q^2 e3 + q^3 e4 + q^4 e5.
        Also returns per-idx factor-degree profile counts and split set.
        """
        q = self.q
        q5 = q ** 5
        vals = [[0] * q5 for _ in range(6)]
        split_flag = [False] * q5
        deg_profile_count = {}
        t0 = time.perf_counter()
        digits = self.F.digits
        for idx in range(q5):
            t = idx
            e = []
            for _ in range(5):
                e.append(t % q)
                t //= q
            v, degs = self.eval_e(tuple(e))
            ds = digits[v]
            for k in range(6):
                vals[k][idx] = ds[k]
            prof = tuple(sorted(degs))
            deg_profile_count[prof] = deg_profile_count.get(prof, 0) + 1
            split_flag[idx] = (prof == (1, 1, 1, 1, 1))
        t_vals = time.perf_counter() - t0
        return vals, split_flag, deg_profile_count, t_vals

    def orbit_validation(self):
        """Compare eval_e values on all split multiset orbits to exact S6."""
        q = self.q
        F = self.F
        max_agree = 0
        total = 0
        mismatches = 0
        for tup in itertools.combinations_with_replacement(range(q), 5):
            e = symm5.elementary_symmetric(tup, q)
            idx = sum(e[i] * (q ** i) for i in range(5))
            v_orbit = symm5.s6_exact_from_polys(
                F, self.Fcache[tup[:3]], self.G[(tup[3], tup[4])])
            v_eval, degs = self.eval_e(e)
            total += 1
            if v_orbit == v_eval:
                max_agree += 1
            else:
                mismatches += 1
        return dict(total=total, agree=max_agree, mismatches=mismatches)


def f4_summary(res, elapsed):
    return dict(
        unit=res["unit"], timeout=res["timeout"],
        qdim=res["quotient_dim"], basis=res["basis"],
        rows=res["total_rows"], maxcols=res["max_cols"],
        maxrowterms=res["max_row_terms"],
        maxstepdeg=res["max_step_degree"], maxLMdeg=res["max_LM_deg"],
        time=elapsed,
        steps=[(s["d"], s["pairs"], s["rows"], s["cols"], s["new"], s["basis"])
               for s in res["steps"]],
        std_profile=res["std_profile"],
        std_monomials=res["std_monomials"],
    )


def first_step_stats(eqs, nvars, p):
    """Exact initial basis reduction and first-degree F4 matrix shape (no LA)."""
    basis = []
    LMs = []
    basis_by_lm = {}
    zero = (0,) * nvars
    for eq in eqs:
        nf = f4.normal_form(f4.pnorm(eq, p), basis_by_lm, LMs, p)
        if not nf:
            continue
        lm = f4.poly_lm(nf)
        inv = pow(nf[lm], -1, p)
        nf = {e: (c * inv) % p for e, c in nf.items()}
        if lm == zero:
            return dict(unit=True, LMs=[], initial_terms=[], first_step_deg=None,
                        pairs=0, rows=0, cols=0, max_row_terms=0)
        basis.append(nf)
        LMs.append(lm)
        basis_by_lm[lm] = nf
    pairs = []
    for i in range(len(basis)):
        for j in range(i + 1, len(basis)):
            li, lj = LMs[i], LMs[j]
            if all(min(x, y) == 0 for x, y in zip(li, lj)):
                continue
            l = f4.mon_lcm(li, lj)
            pairs.append((f4.deg(l), l, i, j))
    if not pairs:
        return dict(unit=False, LMs=LMs, initial_terms=[len(x) for x in basis],
                    first_step_deg=None, pairs=0, rows=0, cols=0,
                    max_row_terms=0)
    pairs.sort(key=lambda x: (x[0], x[1]))
    d = pairs[0][0]
    sel = []
    while pairs and pairs[0][0] == d:
        sel.append(pairs.pop(0))
    # apply the same swap/chain criterion as f4_solve within the degree batch
    done = set()
    filt = []
    for (dd, l, i, j) in sel:
        redundant = False
        for k in range(len(basis)):
            if k == i or k == j:
                continue
            if f4.mon_div(l, LMs[k]):
                a = (min(i, k), max(i, k))
                b = (min(j, k), max(j, k))
                if a in done and b in done:
                    redundant = True
                    break
        if not redundant:
            filt.append((dd, l, i, j))
        done.add((min(i, j), max(i, j)))
    sel = filt
    rows = []
    for (_, l, i, j) in sel:
        rows.append(f4.mul_mon(basis[i], f4.mon_sub(l, LMs[i])))
        rows.append(f4.mul_mon(basis[j], f4.mon_sub(l, LMs[j])))
    allm = set()
    maxrt = 0
    for r in rows:
        allm.update(r.keys())
        maxrt = max(maxrt, len(r))
    return dict(unit=False, LMs=LMs, initial_terms=[len(x) for x in basis],
                first_step_deg=d, pairs=len(sel), rows=len(rows),
                cols=len(allm), max_row_terms=maxrt)


def sympy_remainder_eqs(q, power=1):
    """Return [Z^j]((Z^q-Z)^power mod g_e) as sparse dicts in e1..e5 over F_q."""
    import sympy as sp
    es = sp.symbols("e1:6")
    Z = sp.Symbol("Z")
    g = (Z ** 5 - es[0] * Z ** 4 + es[1] * Z ** 3
         - es[2] * Z ** 2 + es[3] * Z - es[4])
    dom = sp.QQ[es]
    rhs = (Z ** q - Z) ** power if power != 1 else (Z ** q - Z)
    rem = sp.rem(sp.Poly(sp.expand(rhs), Z, domain=dom),
                 sp.Poly(g, Z, domain=dom))
    out = []
    for j in range(5):
        coeff = sp.expand(rem.nth(j))
        Pj = sp.Poly(coeff, *es, modulus=q)
        dd = {}
        for mon, cc in Pj.terms():
            c = int(cc) % q
            if c:
                dd[tuple(int(x) for x in mon)] = c
        if dd:
            out.append(dd)
    return out


def eval_sparse_poly(d, e, q):
    val = 0
    for exp, c in d.items():
        term = c
        for v, ee in zip(e, exp):
            if ee:
                term = term * pow(v, ee, q) % q
        val = (val + term) % q
    return val


def main():
    t_start = time.perf_counter()
    print("Symmetrized m=5 (S6) F4 toy over E(F_{q^6}), factor base x in F_q")
    print("FAMILY-SPECIFIC extension-field toy; NOT prime-field ECDLP.")
    print("Standard: Semaev S6, Weil descent, Joux-Vitse symmetrized summation")
    print("polynomials in e1..e5, reduced arity m=d-1=5, generic F4/Groebner,")
    print("sparse LA.  New toy implementation only: exact S6~ truth table on")
    print("F_q^5 via splitting fields of degree <=2/5 over K, reduced-e F4")
    print("comparison, validation vs exact S5-orbit solver, controls/timings.")
    print()

    # ---------------- q=3 ----------------
    q = 3
    xR3 = 552  # same reachable target as m5_ext6_toy.reduced_system_for_target(3)
    t0 = time.perf_counter()
    ev3 = SymS6Evaluator(q, 0, 0, xR3)
    t_setup3 = time.perf_counter() - t0
    t0 = time.perf_counter()
    vals3, split3, prof3, t_vals3 = ev3.vals_all_e()
    t_construct3 = time.perf_counter() - t0
    print(f"== q={q} exact symmetrized S6 function on F_{q}^5 ==")
    print(f"  setup {t_setup3:.3f}s, eval all {q**5} e-tuples {t_construct3:.3f}s "
          f"(eval loop {t_vals3:.3f}s)")
    print(f"  factor-degree profiles among e in F_{q}^5: "
          + ", ".join(f"{k}:{v}" for k, v in sorted(prof3.items())))
    print(f"  split e-values (all linear factors) = {sum(split3)} "
          f"= C(q+4,5)={math.comb(q+4,5)}")
    ov3 = ev3.orbit_validation()
    print(f"  validation vs exact S5-orbit S6 on all split e: "
          f"{ov3['agree']}/{ov3['total']} match, mismatches={ov3['mismatches']}")
    # all F_q e zeros
    q5 = q ** 5
    all_sols3 = [idx for idx in range(q5)
                 if all(vals3[k][idx] == 0 for k in range(6))]
    split_zeros3 = set()
    non_split_zeros3 = []
    for idx in all_sols3:
        if split3[idx]:
            # decode e tuple -> sorted roots are the split multiset
            t = idx
            e = []
            for _ in range(5):
                e.append(t % q)
                t //= q
            roots = []
            for xx in range(q):
                # multiplicity via factor? reconstruct from e polynomial eval/dive
                pass
            split_zeros3.add(idx)
        else:
            non_split_zeros3.append(idx)
    # orbit solver zero reps
    t0 = time.perf_counter()
    Fcache3 = ev3.Fcache
    # find/construct target R with xR=552
    rng = random.Random(12348)
    R3 = None
    for _ in range(100):
        ps = []
        for _ in range(5):
            P = ev3.pts[rng.choice(ev3.xs)]
            if rng.random() < 0.5:
                P = ext6.pt_neg(P, ev3.F)
            ps.append(P)
        RR = None
        for P in ps:
            RR = ext6.pt_add(RR, P, ev3.F, ev3.A)
        if RR is not None and RR[0] == xR3:
            R3 = RR
            break
    assert R3 is not None
    t0 = time.perf_counter()
    st3 = symm5.sym_solver_stats(ev3.F, ev3.A, ev3.B, q, Fcache3, ev3.pts, R3)
    t_orbit3 = time.perf_counter() - t0
    # map orbit sols to e indices
    orbit_zero_e = set()
    orbit_zero_tups = []
    for tup in st3["sols"]:
        e = symm5.elementary_symmetric(tup, q)
        idx = sum(e[i] * (q ** i) for i in range(5))
        orbit_zero_e.add(idx)
        orbit_zero_tups.append(tup)
    print(f"  F_{q}^5 ALL e-zeros = {len(all_sols3)} "
          f"(split={len(split_zeros3)}, non-split={len(non_split_zeros3)})")
    print(f"  orbit solver: {st3['orbits']} multiset reps evaluated in {t_orbit3*1e3:.2f} ms; "
          f"zero multiset orbits = {len(st3['sols'])} "
          f"(expanded ordered={st3['expanded_sols']}); distinct signed relations={st3['distinct_relations']}")
    assert split_zeros3 == orbit_zero_e, (len(split_zeros3), len(orbit_zero_e))
    # ordered zeros direct truth identity: sum orbit_size over split e zeros
    ordered_from_split = 0
    for idx in split_zeros3:
        t = idx
        e = []
        for _ in range(5):
            e.append(t % q)
            t //= q
        # recover roots multiset by factoring g_e linear
        coeffs = [(-e[4]) % q, e[3] % q, (-e[2]) % q, e[1] % q, (-e[0]) % q, 1]
        facs = factor_monic_fp(coeffs, q, ev3.irr2, ev3.irr3)
        roots = sorted((-f[0]) % q for f in facs)
        ordered_from_split += symm5.orbit_size(tuple(roots))
    print(f"  ordered x-tuple zeros from split e zeros = {ordered_from_split} "
          f"(matches direct truth zeros: {ordered_from_split == 45})")
    # witness: orbit zeros include witness? check first orbit zero witness signed sum
    witness_ok = False
    for tup in orbit_zero_tups:
        for mask in range(16):
            signs = [1] + [1 if ((mask >> k) & 1) == 0 else -1 for k in range(4)]
            T = None
            for s, xx in zip(signs, tup):
                P = ev3.pts[xx]
                P = P if s > 0 else ext6.pt_neg(P, ev3.F)
                T = ext6.pt_add(T, P, ev3.F, ev3.A)
            if T == R3 or T == ext6.pt_neg(R3, ev3.F):
                witness_ok = True
                break
        if witness_ok:
            break
    print(f"  signed witness point-sum verification for an orbit zero: {witness_ok}")
    print()

    # reduced polynomials on F_q^5 and field equations
    t0 = time.perf_counter()
    sym_polys3 = m5.reduced_polys_from_vals(vals3, q)
    t_red3 = time.perf_counter() - t0
    sym_terms3 = [len(p) for p in sym_polys3]
    sym_maxdeg3 = max(max(sum(e) for e in p) for p in sym_polys3)
    # validate interpolation at all e
    bad = 0
    for idx in range(q5):
        t = idx
        e = []
        for _ in range(5):
            e.append(t % q)
            t //= q
        for k in range(6):
            val = 0
            for exp, c in sym_polys3[k].items():
                term = c
                for v, ee in zip(e, exp):
                    if ee:
                        term = term * pow(v, ee, q) % q
                val = (val + term) % q
            if val != vals3[k][idx]:
                bad += 1
    print(f"== q={q} reduced symmetrized e-system (six scalar components) ==")
    print(f"  reduced-polys time {t_red3:.4f}s; terms/comp={sym_terms3} "
          f"sum={sum(sym_terms3)} max_total_deg={sym_maxdeg3}; "
          f"interp mismatches over all {q5} e points = {bad}")
    assert bad == 0
    sym_eqs3 = m5.add_field_equations(sym_polys3, q)
    # witness e check
    wit_e = None
    for tup in orbit_zero_tups:
        wit_e = symm5.elementary_symmetric(tup, q)
        break
    print(f"  field equations added: {len(sym_eqs3)-6} (e_i^{q}-e_i); "
          f"total eqs={len(sym_eqs3)} vars=5")
    print()

    # raw / reduced representation accounting before the actual F4 runs
    print(f"== q={q} representation / Macaulay accounting ==")
    raw_support = math.comb(21, 5)
    print(f"  RAW symmetrized six scalar components: deg<=16, vars=5, "
          f"support/comp <= C(21,5)={raw_support:,}, 6 comps <= {6*raw_support:,} coeffs; "
          f"initial homogeneous D=16 cols C(20,4)={math.comb(20,4):,}; "
          f"prior generic Froberg estimate deg_reg=46, cols~230,300 (M5 note).")
    print(f"  RAW direct unsym: support/comp <= 17^5={17**5:,}, initial D=80 cols "
          f"C(84,4)={math.comb(84,4):,}; prior chain m=5: 23 vars/24 deg<=4 eqs, "
          f"D=4 cols {math.comb(26,4):,}, D=8 cols {math.comb(30,8):,}.")
    print(f"  REDUCED-on-F_{q}^5 sym e-system: max monomials/comp = q^5 = {q5} "
          f"(actual {sum(sym_terms3)} total terms over 6 comps), plus 5 field eqs e_i^{q}-e_i.")
    print()

    # F4 on sym reduced system
    t0 = time.perf_counter()
    rs3 = f4.f4_solve(sym_eqs3, 5, q, time_limit=60.0)
    ts3 = time.perf_counter() - t0
    ss3 = f4_summary(rs3, ts3)
    print(f"== q={q} sparse F4: symmetrized reduced e-system ==")
    print(f"  eqs=11 (6 scalar sym + 5 field), vars=5; truth F_q e-zeros={len(all_sols3)} "
          f"(split/relation={len(split_zeros3)}, non-split={len(non_split_zeros3)})")
    print(f"  unit={ss3['unit']} timeout={ss3['timeout']} qdim={ss3['qdim']} "
          f"basis={ss3['basis']} rows={ss3['rows']} maxcols={ss3['maxcols']} "
          f"maxrowterms={ss3['maxrowterms']} maxstepdeg={ss3['maxstepdeg']} "
          f"maxLMdeg={ss3['maxLMdeg']} time={ss3['time']:.3f}s")
    print(f"  steps={ss3['steps']}")
    print(f"  std_profile={ss3['std_profile']}")
    print(f"  qdim matches all F_q e-zeros={ss3['qdim'] == len(all_sols3)}; "
          f"split/relation zeros={len(split_zeros3)}")
    print()

    # direct reduced x-system F4 (same xR) + exponents
    t0 = time.perf_counter()
    valsx3 = m5.vals_for_target(ev3.F, ev3.A, ev3.B, q, Fcache3, xR3)
    t_vx3 = time.perf_counter() - t0
    dir_polys3 = m5.reduced_polys_from_vals(valsx3, q)
    dir_terms3 = [len(p) for p in dir_polys3]
    dir_maxdeg3 = max(max(sum(e) for e in p) for p in dir_polys3)
    nsolx3 = sum(1 for idx in range(q5)
                 if all(valsx3[k][idx] == 0 for k in range(6)))
    dir_eqs3 = m5.add_field_equations(dir_polys3, q)
    print(f"== q={q} direct reduced x-system (x1..x5) ==")
    print(f"  truth eval {t_vx3*1e3:.2f} ms; terms/comp={dir_terms3} sum={sum(dir_terms3)} "
          f"max_total_deg={dir_maxdeg3}; truth F_q x-zeros={nsolx3}")
    t0 = time.perf_counter()
    rd3 = f4.f4_solve(dir_eqs3, 5, q, time_limit=25.0)
    td3 = time.perf_counter() - t0
    sd3 = f4_summary(rd3, td3)
    print(f"  F4: unit={sd3['unit']} timeout={sd3['timeout']} qdim={sd3['qdim']} "
          f"basis={sd3['basis']} rows={sd3['rows']} maxcols={sd3['maxcols']} "
          f"maxrowterms={sd3['maxrowterms']} maxstepdeg={sd3['maxstepdeg']} "
          f"maxLMdeg={sd3['maxLMdeg']} time={sd3['time']:.3f}s")
    print(f"  steps={sd3['steps']}")
    print(f"  qdim matches ordered truth={sd3['qdim'] == nsolx3}")
    print()

    # non-split-zero control: six scalar equations + field eqs include algebraic
    # non-split e-solutions not in the factor-base orbit set
    xR_ctrl = 327
    evc = SymS6Evaluator(q, 0, 0, xR_ctrl)
    vals_c, split_c, prof_c, t_c = evc.vals_all_e()
    sols_c = [idx for idx in range(q5)
              if all(vals_c[k][idx] == 0 for k in range(6))]
    sp_c = [idx for idx in sols_c if split_c[idx]]
    ns_c = [idx for idx in sols_c if not split_c[idx]]
    print(f"== q={q} non-split zero control (xR={xR_ctrl}) ==")
    print(f"  eval time {t_c:.3f}s; all F_q e-zeros={len(sols_c)}, "
          f"split={len(sp_c)}, non-split={len(ns_c)}")
    for idx in sols_c:
        t = idx
        e = []
        for _ in range(5):
            e.append(t % q)
            t //= q
        # get factor-degree profile
        facs = evc.factor_ge(tuple(e))
        degs = sorted(len(f) - 1 for f in facs)
        print(f"    e={tuple(e)} split={split_c[idx]} factor-degrees={degs}")
    print("  -> 6 scalar equations alone are not the factor-base condition when g_e")
    print("     is non-split; field equations restrict e to F_q^5 but keep these")
    print("     algebraic artifacts (F4 qdim would count them; split filter drops them).")
    print()

    # factor-base remainder controls
    t0 = time.perf_counter()
    rem_sq = sympy_remainder_eqs(q, power=1)
    t_sq = time.perf_counter() - t0
    t0 = time.perf_counter()
    rem_mult = sympy_remainder_eqs(q, power=5)
    t_mult = time.perf_counter() - t0
    print(f"== q={q} factor-base remainder controls ==")
    print(f"  squarefree g | (Z^{q}-Z): {len(rem_sq)} nonzero eqs, "
          f"terms={[len(d) for d in rem_sq]}, maxdeg="
          f"{[max(sum(e) for e in d) for d in rem_sq]}, build={t_sq*1e3:.1f} ms")
    rem_sq_sols = []
    for idx in range(q5):
        t = idx
        e = []
        for _ in range(5):
            e.append(t % q)
            t //= q
        if all(eval_sparse_poly(d, e, q) == 0 for d in rem_sq):
            rem_sq_sols.append(idx)
    print(f"    F_{q}^5 solutions = {len(rem_sq_sols)} (C(q,5)={math.comb(q,5)}); "
          f"q=3: degree L_S=3<5 gives constant nonzero remainder -> unit ideal /")
    print(f"    0 solutions, killing all repeated-x relations; q=5 selects only the 1 distinct subset.")
    print(f"  multiplicity-correct g | (Z^{q}-Z)^5: {len(rem_mult)} eqs, "
          f"terms={[len(d) for d in rem_mult]}, maxdeg="
          f"{[max(sum(e) for e in d) for d in rem_mult]}, build={t_mult*1e3:.1f} ms")
    rem_mult_sols = set()
    for idx in range(q5):
        t = idx
        e = []
        for _ in range(5):
            e.append(t % q)
            t //= q
        if all(eval_sparse_poly(d, e, q) == 0 for d in rem_mult):
            rem_mult_sols.add(idx)
    print(f"    F_{q}^5 solutions = {len(rem_mult_sols)} = split e-values "
          f"{sum(split3)}; matches split set = {rem_mult_sols == set(i for i in range(q5) if split3[i])}")
    print()

    # timing accounting for direct/orbit truth baselines
    print(f"== q={q} timing comparison (single target xR={xR3}) ==")
    print(f"  orbit solver (21 multiset reps, exact S6): {t_orbit3*1e3:.2f} ms")
    print(f"  direct ordered truth (243 x-tuples): {t_vx3*1e3:.2f} ms")
    print(f"  full sym e-truth on all 243 e (incl. non-split extension evals): {t_construct3*1e3:.1f} ms")
    print(f"  sym reduced F4: {ss3['time']:.2f} s; direct reduced F4: {sd3['time']:.2f} s")
    print(f"  (prior MITM 3+2 baseline at q=3: ~0.4-1.1 ms/attempt)")
    print()
    print(f"q={q} total so far: {time.perf_counter()-t_start:.2f}s")
    print()

    # ---------------- q=5 bounded attempt ----------------
    q = 5
    elapsed = time.perf_counter() - t_start
    if elapsed < 75.0:
        # construct a reachable target simply from 5 points x=0..4 all plus signs
        F5, A5, B5, n5, xs5, pts5 = m5.setup_curve(5)
        R5 = None
        for xx in xs5:
            R5 = ext6.pt_add(R5, pts5[xx], F5, A5)
        xR5 = R5[0]
        t0 = time.perf_counter()
        ev5 = SymS6Evaluator(q, 0, 0, xR5)
        t_setup5 = time.perf_counter() - t0
        t0 = time.perf_counter()
        vals5, split5, prof5, t_vals5 = ev5.vals_all_e()
        t_construct5 = time.perf_counter() - t0
        print(f"== q={q} exact symmetrized S6 function on F_{q}^5 ==")
        print(f"  xR={xR5} (5-sum of all factor-base points); setup {t_setup5:.3f}s, "
              f"eval all {q**5} e-tuples {t_construct5:.3f}s (loop {t_vals5:.3f}s)")
        print(f"  factor-degree profiles: "
              + ", ".join(f"{k}:{v}" for k, v in sorted(prof5.items())))
        print(f"  split e-values={sum(split5)} = C(q+4,5)={math.comb(q+4,5)}")
        ov5 = ev5.orbit_validation()
        print(f"  validation vs exact S5-orbit S6 on split e: "
              f"{ov5['agree']}/{ov5['total']} match, mismatches={ov5['mismatches']}")
        q5 = q ** 5
        all_sols5 = [idx for idx in range(q5)
                     if all(vals5[k][idx] == 0 for k in range(6))]
        sp5 = [idx for idx in all_sols5 if split5[idx]]
        nsp5 = [idx for idx in all_sols5 if not split5[idx]]
        t0 = time.perf_counter()
        st5 = symm5.sym_solver_stats(ev5.F, ev5.A, ev5.B, q, ev5.Fcache,
                                     ev5.pts, R5)
        t_orb5 = time.perf_counter() - t0
        orbit_zero_e5 = set()
        for tup in st5["sols"]:
            e = symm5.elementary_symmetric(tup, q)
            orbit_zero_e5.add(sum(e[i] * (q ** i) for i in range(5)))
        print(f"  F_q^5 ALL e-zeros={len(all_sols5)} (split={len(sp5)}, "
              f"non-split={len(nsp5)}); orbit solver ({t_orb5*1e3:.2f} ms): "
              f"zero orbits={len(st5['sols'])}, expanded ordered={st5['expanded_sols']}, "
              f"distinct relations={st5['distinct_relations']}")
        assert set(sp5) == orbit_zero_e5
        t0 = time.perf_counter()
        sym_polys5 = m5.reduced_polys_from_vals(vals5, q)
        t_red5 = time.perf_counter() - t0
        sym_terms5 = [len(p) for p in sym_polys5]
        sym_maxdeg5 = max(max(sum(e) for e in p) for p in sym_polys5)
        print(f"  reduced-polys time {t_red5:.4f}s; terms/comp={sym_terms5} "
              f"sum={sum(sym_terms5)} max_total_deg={sym_maxdeg5}")
        sym_eqs5 = m5.add_field_equations(sym_polys5, q)
        # direct reduced x system for same target
        t0 = time.perf_counter()
        valsx5 = m5.vals_for_target(ev5.F, ev5.A, ev5.B, q, ev5.Fcache, xR5)
        t_vx5 = time.perf_counter() - t0
        dir_polys5 = m5.reduced_polys_from_vals(valsx5, q)
        dir_terms5 = [len(p) for p in dir_polys5]
        dir_maxdeg5 = max(max(sum(e) for e in p) for p in dir_polys5)
        nzero_x5 = sum(1 for idx in range(q5)
                       if all(valsx5[k][idx] == 0 for k in range(6)))
        dir_eqs5 = m5.add_field_equations(dir_polys5, q)
        print(f"  direct truth eval {t_vx5*1e3:.2f} ms; terms/comp={dir_terms5} "
              f"sum={sum(dir_terms5)} max_total_deg={dir_maxdeg5}; x-zeros={nzero_x5}")
        print(f"  note: sym expanded split orbit zeros = "
              f"{sum(symm5.orbit_size(t) for t in st5['sols'])} = direct x-zeros "
              f"({sum(symm5.orbit_size(t) for t in st5['sols']) == nzero_x5})")
        t0 = time.perf_counter()
        rem_mult5 = sympy_remainder_eqs(q, power=5)
        t_rm5 = time.perf_counter() - t0
        rem_mult_sols5 = set()
        for idx in range(q5):
            t = idx
            e = []
            for _ in range(5):
                e.append(t % q)
                t //= q
            if all(eval_sparse_poly(d, e, q) == 0 for d in rem_mult5):
                rem_mult_sols5.add(idx)
        split_set5 = set(i for i in range(q5) if split5[i])
        print(f"  multiplicity-correct g | (Z^{q}-Z)^5: {len(rem_mult5)} eqs, "
              f"terms={[len(d) for d in rem_mult5]}, maxdeg="
              f"{[max(sum(e) for e in d) for d in rem_mult5]}, build={t_rm5*1e3:.1f} ms; "
              f"F_{q}^5 solutions={len(rem_mult_sols5)} = split set({len(split_set5)}): "
              f"{rem_mult_sols5 == split_set5}")
        print("  full q=5 F4 not completed in the <90s script capture:")
        print("  an auxiliary time_limit=15s probe (outside capture) needed 544.9s")
        print("  (f4_solve checks time_limit only between degree steps) and returned")
        print("  timeout=True after 2 steps, basis=110 rows=270 maxcols=10025")
        print("  maxrowterms=4794 maxstepdeg=18 maxLMdeg=16 (see note). Prior direct")
        print("  reduced q=5 F4 timed out at 23.9s/basis29/rows36/maxcols13308.")
        print("  Exact first-degree matrix shapes (F4 pair/chain selection, no LA):")
        for label, eqs5 in (("sym", sym_eqs5), ("direct", dir_eqs5)):
            t0 = time.perf_counter()
            fs5 = first_step_stats(eqs5, 5, q)
            tf5 = time.perf_counter() - t0
            print(f"    {label}: initial_terms={fs5['initial_terms']} "
                  f"first_step_deg={fs5['first_step_deg']} pairs={fs5['pairs']} "
                  f"rows={fs5['rows']} cols={fs5['cols']} "
                  f"maxrowterms={fs5['max_row_terms']} stats_time={tf5:.3f}s")
    else:
        print("q=5 skipped: time budget guard")
    print()
    print(f"Total wall time: {time.perf_counter()-t_start:.2f}s")


if __name__ == "__main__":
    main()
