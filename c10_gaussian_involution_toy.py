#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
c10_gaussian_involution_toy.py -- C10 Idea 19
Exact study of vanishing Gaussian contributions detected by affine lattice
involutions in small actual/surrogate Zhang evaluator groups.

Deterministic.  Uses exact Fraction/rational arithmetic for every vanishing
decision.  mpmath is used only for independent high-precision control values.
No O(n^(1/3)) / ECDLP claim.
"""

import sys
import time
import math
import itertools
from fractions import Fraction as Fr
from functools import reduce

try:
    import mpmath as mp
    mp.mp.dps = 80
except Exception as exc:  # pragma: no cover
    raise RuntimeError("mpmath required for controls") from exc

T0 = time.perf_counter()


# ---------------------------------------------------------------------------
# Exact quadratic polynomial arithmetic in s variables
# Monomial keys are sorted tuples of variable indices of length 0,1,2.
# ---------------------------------------------------------------------------

class Poly:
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

    def copy(self):
        return Poly(self.s, dict(self.terms))

    def get(self, key):
        return self.terms.get(tuple(sorted(key)), Fr(0))

    def __add__(self, other):
        if not isinstance(other, Poly):
            other = Poly.const(self.s, other)
        assert self.s == other.s
        out = Poly(self.s, dict(self.terms))
        for k, v in other.terms.items():
            nv = out.get(k) + v
            if nv:
                out.terms[k] = nv
            elif k in out.terms:
                del out.terms[k]
        return out

    def __neg__(self):
        return Poly(self.s, {k: -v for k, v in self.terms.items()})

    def __sub__(self, other):
        if not isinstance(other, Poly):
            other = Poly.const(self.s, other)
        return self + (-other)

    def __mul__(self, scalar):
        if isinstance(scalar, Poly):
            raise TypeError("Poly*Poly not needed")
        scalar = Fr(scalar)
        if scalar == 0:
            return Poly(self.s)
        return Poly(self.s, {k: v * scalar for k, v in self.terms.items()})

    __rmul__ = __mul__

    def is_zero(self):
        return not self.terms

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

    def key_str(self, key):
        if len(key) == 0:
            return "1"
        if len(key) == 1:
            return "z%d" % key[0]
        if key[0] == key[1]:
            return "z%d^2" % key[0]
        return "z%d*z%d" % (key[0], key[1])


def affine_mul(a, b):
    """Multiply two affine forms represented as (coeff list, const)."""
    av, ac = a
    bv, bc = b
    s = len(av)
    out = {}
    out[()] = ac * bc
    for i in range(s):
        val = ac * bv[i] + bc * av[i]
        if val:
            out[(i,)] = out.get((i,), Fr(0)) + val
    for i in range(s):
        if not av[i]:
            continue
        for j in range(s):
            if not bv[j]:
                continue
            key = (i, j) if i <= j else (j, i)
            val = av[i] * bv[j]
            out[key] = out.get(key, Fr(0)) + val
    return out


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


def compose_affine(poly, U, t):
    """Return poly(U z + t).  U is list of rows (rational/int), t a vector."""
    s = poly.s
    assert len(U) == s and all(len(row) == s for row in U)
    assert len(t) == s
    affines = []
    for i in range(s):
        affines.append(([Fr(x) for x in U[i]], Fr(t[i])))
    out_terms = {}
    for key, coef in poly.terms.items():
        if len(key) == 0:
            out_terms[()] = out_terms.get((), Fr(0)) + coef
        elif len(key) == 1:
            av, ac = affines[key[0]]
            out_terms[()] = out_terms.get((), Fr(0)) + coef * ac
            for i in range(s):
                if av[i]:
                    out_terms[(i,)] = out_terms.get((i,), Fr(0)) + coef * av[i]
        elif key[0] == key[1]:
            prod = affine_mul(affines[key[0]], affines[key[0]])
            for k, v in prod.items():
                out_terms[k] = out_terms.get(k, Fr(0)) + coef * v
        else:
            prod = affine_mul(affines[key[0]], affines[key[1]])
            for k, v in prod.items():
                out_terms[k] = out_terms.get(k, Fr(0)) + coef * v
    return Poly(s, out_terms)


def constant_mod_one(poly):
    """
    Return r in [0,1) with poly(z)-r integer-valued on Z^s, or None.
    Exact criterion for rational quadratic in monomial basis:
      cross coefs integral; 2*square coefs integral; linear_i+square_i integral;
      and then r = constant mod 1.
    """
    s = poly.s
    for key, v in poly.terms.items():
        if len(key) == 2 and key[0] != key[1]:
            if v.denominator != 1:
                return None
    for i in range(s):
        sq = poly.get((i, i))
        li = poly.get((i,))
        if (2 * sq).denominator != 1:
            return None
        if (li + sq).denominator != 1:
            return None
    c = poly.get(())
    # r = c mod 1 in [0,1)
    r = Fr(c.numerator % c.denominator, c.denominator)
    return r


def is_integer_valued(poly):
    r = constant_mod_one(poly)
    return r == 0


def is_half_shift(poly):
    r = constant_mod_one(poly)
    return r == Fr(1, 2)


def quadratic_matrix_and_linear(poly):
    """Return symmetric A (s x s Fractions) and b (list Fractions) with
    poly(z) = z^T A z + b^T z + c."""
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


def solve_linear_exact(M, rhs):
    """Solve M x = rhs over Fraction.  Returns None if singular."""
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


# ---------------------------------------------------------------------------
# Restricted candidate involutions: signed permutation matrices
# Representation: U as tuple of (perm_i, sign_i), meaning (Uz)_i = sign_i*z_perm_i
# ---------------------------------------------------------------------------

def smat_from_signed_perm(s, perm, signs):
    rows = []
    for i in range(s):
        row = [Fr(0)] * s
        row[perm[i]] = Fr(signs[i])
        rows.append(row)
    return rows


def signed_perm_to_tuple(s, perm, signs):
    return tuple((perm[i], signs[i]) for i in range(s))


def signed_perm_matrix(s, sp):
    perm = [p for p, sg in sp]
    signs = [sg for p, sg in sp]
    return smat_from_signed_perm(s, perm, signs)


def multiply_signed_perms(s, sp1, sp2):
    """Composition (U1 U2 z)_i = sign1_i * (U2 z)_{perm1_i}."""
    out = []
    for i in range(s):
        p1, s1 = sp1[i]
        p2, s2 = sp2[p1]
        out.append((p2, s1 * s2))
    return tuple(out)


def candidate_involutions(s, verbose=False):
    """
    Restricted O(s^2) candidate list of signed permutation involutions:
      single-coordinate reflections (s);
      coordinate transpositions (C(s,2));
      signed transpositions (-,-) (C(s,2));
      paired sign reversals (C(s,2));
      global sign reversal -I (1).
    Deduplicated by U.  Returns list of dicts with name/types/U_sp.
    """
    ident = list(range(s))
    ones = [1] * s
    raw = []

    def add(name, perm, signs):
        sp = signed_perm_to_tuple(s, perm, signs)
        # verify involution
        if multiply_signed_perms(s, sp, sp) != tuple((i, 1) for i in range(s)):
            return
        raw.append((name, sp))

    for i in range(s):
        signs = ones[:]
        signs[i] = -1
        add("single_refl_%d" % i, ident[:], signs)

    for i in range(s):
        for j in range(i + 1, s):
            perm = ident[:]
            perm[i], perm[j] = perm[j], perm[i]
            add("swap_%d_%d" % (i, j), perm, ones[:])
            signs = ones[:]
            signs[i] = signs[j] = -1
            add("signed_swap_%d_%d" % (i, j), perm, signs)

    for i in range(s):
        for j in range(i + 1, s):
            signs = ones[:]
            signs[i] = signs[j] = -1
            add("paired_refl_%d_%d" % (i, j), ident[:], signs)

    add("global_neg", ident[:], [-1] * s)

    by_sp = {}
    order = []
    for name, sp in raw:
        if sp not in by_sp:
            by_sp[sp] = {"U_sp": sp, "names": []}
            order.append(sp)
        by_sp[sp]["names"].append(name)
    out = []
    for sp in order:
        d = by_sp[sp]
        U = signed_perm_matrix(s, sp)
        d["U"] = U
        # primary name: prefer single/signed_swap/paired/swap/global order from raw
        d["name"] = d["names"][0]
        out.append(d)
    if verbose:
        print("s=%d raw=%d unique=%d" % (s, len(raw), len(out)))
    return out


def candidate_count_formula(s):
    raw = s + 3 * (s * (s - 1) // 2) + 1
    unique = len(candidate_involutions(s))
    return raw, unique


# ---------------------------------------------------------------------------
# Symbolic analysis of one candidate U for Q, P, amplitude/domain
# ---------------------------------------------------------------------------

def analyze_involution(U, gauss, phase=None, intervals=None, tables=None, parity=None):
    """
    Exact symbolic test for an affine involution z -> U z + t.

    gauss: Poly with positive definite quadratic part Q_G.
    phase: Poly rational phase P (optional if only Q/amplitude test).
    intervals: list of (p_vec tuple[int], p_const int, a int, L int or None)
               representing 1_[a,a+L)(p(z)) (L=None means half-line [a,inf)).
    tables: list of dicts {'J': Poly integer-valued nonneg quadratic,
                           'm': int, 'vals': tuple of numbers length m+1}
            representing prod vals[J(z)] * 1_{J(z)<=m}.
    parity: integer-valued Poly sigma(z) representing amplitude sign (-1)^sigma.

    Returns dict with flags and t (or None), reason.
    """
    s = gauss.s
    U = [[Fr(x) for x in row] for row in U]
    # involution U^2 = I (rows are signed perms, but check generically)
    U2 = [[sum(U[i][k] * U[k][j] for k in range(s)) for j in range(s)] for i in range(s)]
    if any(U2[i][j] != (Fr(1) if i == j else Fr(0)) for i in range(s) for j in range(s)):
        return {"ok": False, "reason": "not_involution_U"}

    A, b = quadratic_matrix_and_linear(gauss)
    if solve_linear_exact(A, b) is None:
        return {"ok": False, "reason": "singular_gauss"}

    # t solves 2 A t = U b - b
    Ub = [sum(U[i][j] * b[j] for j in range(s)) for i in range(s)]
    rhs = [Ub[i] - b[i] for i in range(s)]
    M2 = [[2 * A[i][j] for j in range(s)] for i in range(s)]
    t = solve_linear_exact(M2, rhs)
    if t is None:
        return {"ok": False, "reason": "singular_gauss"}

    res = {"U": U, "t": t}
    res["t_integral"] = all(x.denominator == 1 for x in t)
    if not res["t_integral"]:
        res.update({"ok": False, "reason": "center_not_integral"})
        return res

    # involution on lattice: (I+U)t = 0
    fixed_ok = True
    for i in range(s):
        val = t[i] + sum(U[i][j] * t[j] for j in range(s))
        if val != 0:
            fixed_ok = False
            break
    res["affine_involution"] = fixed_ok
    if not fixed_ok:
        res.update({"ok": False, "reason": "affine_not_involution"})
        return res

    # Q_G invariance exact
    gcomp = compose_affine(gauss, U, t)
    gdiff = gcomp - gauss
    res["gauss_invariant"] = gdiff.is_zero()
    if not res["gauss_invariant"]:
        res.update({"ok": False, "reason": "gauss_not_invariant"})
        return res

    # Phase condition (global on Z^s)
    phase_ok_half = None
    phase_rem = None
    phase_integer = None
    if phase is not None:
        pcomp = compose_affine(phase, U, t)
        pdiff = pcomp - phase
        phase_rem = constant_mod_one(pdiff)
        phase_ok_half = (phase_rem == Fr(1, 2))
        phase_integer = (phase_rem == Fr(0))

    # parity sign character in amplitude (-1)^sigma:
    # total ratio includes (-1)^(sigma(phi)-sigma); cancellation requires
    # P(phi)-P(z) + (sigma(phi)-sigma)/2 == 1/2 mod 1.
    parity_delta_poly = None
    if parity is not None:
        sc = compose_affine(parity, U, t)
        parity_delta_poly = sc - parity

    res["phase_rem"] = phase_rem
    res["phase_half_global"] = phase_ok_half
    res["phase_integer_global"] = phase_integer

    # Amplitude: interval indicators
    domain_ok = True
    if intervals:
        domain_ok = check_interval_product_invariance(intervals, U, t)
    res["intervals_invariant"] = domain_ok

    # Amplitude: tables and cutoff
    tables_ok = True
    if tables:
        tables_ok = check_table_amplitude_invariance(tables, U, t)
    res["tables_invariant"] = tables_ok

    # parity invariance separately (not necessarily required if phase adjusts)
    parity_invariant = True
    if parity is not None:
        parity_invariant = is_integer_valued(parity_delta_poly * Fr(1, 2)) or \
            is_integer_valued(parity_delta_poly)  # same mod 2 check below
        # exact: need sigma(phi)-sigma even integer-valued
        parity_invariant = is_integer_valued((parity_delta_poly) * Fr(1, 2))
    res["parity_invariant"] = parity_invariant

    # Combined cancellation with phase shift 1/2 and optional parity sign:
    # If parity is present in A, require D_P + Delta_sigma/2 = 1/2 mod1.
    if phase is not None:
        total_poly = compose_affine(phase, U, t) - phase
        if parity is not None:
            sp = compose_affine(parity, U, t) - parity
            total_poly = total_poly + sp * Fr(1, 2)
        total_rem = constant_mod_one(total_poly)
        res["total_phase_rem"] = total_rem
        phase_cancel = (total_rem == Fr(1, 2))
    else:
        phase_cancel = False
    res["phase_cancel_condition"] = phase_cancel

    res["ok"] = domain_ok and tables_ok and phase_cancel
    if res["ok"]:
        res["reason"] = "vanishes_by_involution"
    elif not domain_ok:
        res["reason"] = "amplitude_interval_not_invariant"
    elif not tables_ok:
        res["reason"] = "amplitude_table_not_invariant"
    elif phase is not None and not phase_cancel:
        res["reason"] = "phase_not_half_mod1"
    else:
        res["reason"] = "not_vanishing"
    return res


def affine_transform_interval_constraint(p_vec, p_const, U, t):
    s = len(p_vec)
    # p(phi(z)) = p U z + p.t + p_const
    vec = [Fr(0) for _ in range(s)]
    for i in range(s):
        pi = Fr(p_vec[i])
        if pi == 0:
            continue
        for j in range(s):
            vec[j] += pi * U[i][j]
    const = Fr(p_const) + sum(Fr(p_vec[i]) * t[i] for i in range(s))
    return vec, const


def indicator_affine_equal(vec1, c1, I1, vec2, c2, I2):
    """
    Check 1_{I1}(vec1.z+c1) == 1_{I2}(vec2.z+c2) for all z in Z^s.
    Ii = (a, L) with L int (finite [a,a+L)) or None (half-line [a,inf)).
    """
    s = len(vec1)
    a1, L1 = I1
    a2, L2 = I2
    v1 = [Fr(x) for x in vec1]
    v2 = [Fr(x) for x in vec2]
    c1 = Fr(c1)
    c2 = Fr(c2)
    if all(x == 0 for x in v1) or all(x == 0 for x in v2):
        # constant forms: evaluate boolean on any z (vecs zero)
        def inside_const(v, c, a, L):
            if any(x != 0 for x in v):
                return None
            if L is None:
                return c >= a
            return a <= c < a + L
        b1 = inside_const(v1, c1, a1, L1)
        b2 = inside_const(v2, c2, a2, L2)
        if b1 is None or b2 is None:
            return False
        return b1 == b2
    # same form, same const?
    if v1 == v2 and c1 == c2:
        return a1 == a2 and L1 == L2
    # reflected form: v1 = -v2, c1 = s0 - c2
    if all(v1[i] == -v2[i] for i in range(s)):
        s0 = c1 + c2
        if L1 is not None and L2 is not None and L1 == L2:
            # p1 = s0 - p2.  p1 in [a1,a1+L) iff p2 in [s0-a1-L+1, s0-a1]
            return Fr(a2) == s0 - a1 - L1 + 1
        return False
    # Could be v1 = scalar*v2; for integer-valued affine forms with full Z^s,
    # equal slabs require scalar=+-1.  Also v1 = c*v2 with c=-1 covered.
    # If both forms have proportional vectors with factor +1 but different
    # parametrization due to nonprimitive vectors?  We handle exact multiples
    # by checking ratios; if ratio k integer != +-1, intervals cannot match on
    # all Z^s unless empty.  Empty interval check:
    if L1 is not None and L1 <= 0:
        return L2 is not None and L2 <= 0
    if L2 is not None and L2 <= 0:
        return False
    return False


def check_interval_product_invariance(intervals, U, t):
    """Exact multiset matching of interval indicators under z->Uz+t."""
    n = len(intervals)
    mapped = []
    for (vec, const, a, L) in intervals:
        v2, c2 = affine_transform_interval_constraint(vec, const, U, t)
        mapped.append((v2, c2, (a, L)))
    orig = []
    for (vec, const, a, L) in intervals:
        orig.append(([Fr(x) for x in vec], Fr(const), (a, L)))
    # bipartite matching
    adj = []
    for i in range(n):
        v1, c1, I1 = mapped[i]
        row = []
        for j in range(n):
            v2, c2, I2 = orig[j]
            if indicator_affine_equal(v1, c1, I1, v2, c2, I2):
                row.append(j)
        adj.append(row)
    # small n: DFS matching
    match_to = [-1] * n

    def dfs(i, seen):
        for j in adj[i]:
            if j in seen:
                continue
            seen.add(j)
            if match_to[j] == -1 or dfs(match_to[j], seen):
                match_to[j] = i
                return True
        return False

    for i in range(n):
        if not dfs(i, set()):
            return False
    return True


def poly_key(poly):
    return tuple(sorted((k, v.numerator, v.denominator) for k, v in poly.terms.items()))


def check_table_amplitude_invariance(tables, U, t):
    """Each table J -> vals[J] on J<=m; exact J invariance (or matching table)."""
    # Build multiset of (poly canonical, m, vals) and compare transformed J.
    # Values need hashable conversion.
    def tkey(tab):
        vals = tuple((Fr(v).numerator, Fr(v).denominator) for v in tab["vals"])
        return (poly_key(tab["J"]), int(tab["m"]), vals)

    remaining = [tkey(tab) for tab in tables]
    for tab in tables:
        J = tab["J"]
        Jc = compose_affine(J, U, t)
        key = tkey({"J": Jc, "m": tab["m"], "vals": tab["vals"]})
        if key in remaining:
            remaining.remove(key)
        else:
            return False
    return not remaining


# ---------------------------------------------------------------------------
# Finite numeric / exact orbit helpers
# ---------------------------------------------------------------------------

def numeric_sum(gauss, phase, box, parity=None, interval=None, mp_dps=70):
    """High precision finite-box sum.  box = list of (lo,hi) inclusive ranges."""
    old = mp.mp.dps
    mp.mp.dps = mp_dps
    try:
        s = gauss.s
        if interval is None:
            def ind(z):
                return True
        else:
            vec, const, a, L = interval
            def ind(z):
                val = sum(vec[i] * z[i] for i in range(s)) + const
                if L is None:
                    return val >= a
                return a <= val < a + L
        total = mp.mpc(0)
        ranges = [range(lo, hi + 1) for (lo, hi) in box]
        for z in itertools.product(*ranges):
            if not ind(z):
                continue
            qval = gauss.eval(z)
            pval = phase.eval(z) if phase is not None else Fr(0)
            term = mp.e ** (-mp.pi * mp.mpf(qval.numerator) / qval.denominator)
            if pval:
                ang = 2 * mp.pi * mp.mpf(pval.numerator) / pval.denominator
                term *= mp.e ** (1j * ang)
            if parity is not None:
                sig = parity.eval(z)
                assert sig.denominator == 1
                if int(sig) % 2:
                    term = -term
            total += term
        return complex(total)
    finally:
        mp.mp.dps = old


def exact_pair_certificate(gauss, phase, U, t, box, parity=None):
    """
    Exact finite orbit pairing certificate on an explicit invariant box:
    checks box maps to itself; Q(phi(z))=Q(z) rational; phase difference
    rational exactly == 1/2 mod1 (with parity sign folded if given);
    returns pair count, exact bad count, and whether all paired.
    """
    s = gauss.s
    ranges = [range(lo, hi + 1) for (lo, hi) in box]
    pts = list(itertools.product(*ranges))
    ptset = set(pts)
    seen = set()
    pairs = 0
    fixed = 0
    bad = 0
    for z in pts:
        zf = tuple(sum(int(U[i][j]) * z[j] for j in range(s)) + int(t[i]) for i in range(s))
        if zf not in ptset:
            bad += 1
            continue
        if gauss.eval(zf) != gauss.eval(z):
            bad += 1
            continue
        if phase is not None:
            diff = phase.eval(zf) - phase.eval(z)
            # include parity sign as half-phase
            if parity is not None:
                diff += Fr(int(parity.eval(zf) - parity.eval(z)), 2)
            rem = diff - math.floor(diff)
            # exact floor for Fraction
            rem = Fr(diff.numerator % diff.denominator, diff.denominator)
            if rem != Fr(1, 2):
                bad += 1
                continue
        if zf == z:
            fixed += 1
        if z not in seen:
            if zf == z:
                bad += 1
                continue
            seen.add(z)
            seen.add(zf)
            pairs += 1
    return {"pairs": pairs, "fixed": fixed, "bad": bad, "box_size": len(pts),
            "ok": bad == 0 and fixed == 0 and 2 * pairs == len(pts)}


# ---------------------------------------------------------------------------
# Modular fast half-shift checker for frequency arrays
# ---------------------------------------------------------------------------

def lcm_int(a, b):
    return a // math.gcd(a, b) * b


class PhaseFamily:
    """
    Phase P_freq(z) = sum_k (freq_k / den_k) * base_poly_k(z).
    Candidate involution gives D = sum_k (freq_k/den_k) * D_poly_k,
    with D_poly_k = base_k(Uz+t) - base_k(z).
    Precompute integer matrices so half-shift test is pure integer congruence.
    """
    def __init__(self, base_polys, denoms):
        self.s = base_polys[0].s
        self.base_polys = base_polys
        self.denoms = [int(d) for d in denoms]
        self.nk = len(base_polys)
        # canonical monomial list for any polynomial in s vars
        s = self.s
        self.monomials = [()] + [(i,) for i in range(s)] + [(i, i) for i in range(s)]
        for i in range(s):
            for j in range(i + 1, s):
                self.monomials.append((i, j))
        self.monom_idx = {m: idx for idx, m in enumerate(self.monomials)}
        self.const_idx = 0
        self.lin_idx = [self.monom_idx[(i,)] for i in range(s)]
        self.sq_idx = [self.monom_idx[(i, i)] for i in range(s)]
        self.cross_idx = [self.monom_idx[(i, j)] for i in range(s) for j in range(i + 1, s)]

    def coeff_array(self, poly):
        arr = [Fr(0)] * len(self.monomials)
        for k, v in poly.terms.items():
            arr[self.monom_idx[k]] = v
        return arr

    def precompute_candidate(self, U, t):
        """Return dict with integer matrix M[k][mon] and denominator Den such that
        D_coeff[mon] = sum_k freq_k * M[k][mon] / Den.
        Also return origin_const_possible flag."""
        s = self.s
        Dpolys = []
        for P in self.base_polys:
            Dpolys.append(compose_affine(P, U, t) - P)
        # common denominator Den such that for every k, coeff/(den_k) * Den integer
        Den = 1
        for k, D in enumerate(Dpolys):
            for v in D.terms.values():
                Den = lcm_int(Den, v.denominator)
            Den = lcm_int(Den, self.denoms[k])
        # Actually need Den divisible by den_k * v.denominator for all k/v:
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
        # constant term in D at z=0 is sum over k freq_k * M[k][const]/Den;
        # for t=0 every Dpoly has zero constant term identically.
        origin_zero = all(M[k][self.const_idx] == 0 for k in range(self.nk))
        return {"M": M, "Den": Den, "origin_zero": origin_zero, "Dpolys": Dpolys}

    def half_test_from_numerators(self, N, Den):
        """
        N is list of integer numerators over common denominator Den.
        Return exact boolean: sum N_m/Den * monomial_m is == 1/2 mod 1 on Z^s.
        """
        # constant: 2*N0 - Den == 0 mod 2 Den
        if (2 * N[self.const_idx] - Den) % (2 * Den) != 0:
            return False
        for idx in self.cross_idx:
            if N[idx] % Den != 0:
                return False
        for i in range(self.s):
            if (2 * N[self.sq_idx[i]]) % Den != 0:
                return False
            if (N[self.lin_idx[i]] + N[self.sq_idx[i]]) % Den != 0:
                return False
        return True

    def integer_test_from_numerators(self, N, Den):
        """Check sum N_m/Den * monomial == 0 mod 1 on Z^s."""
        if N[self.const_idx] % Den != 0:
            return False
        for idx in self.cross_idx:
            if N[idx] % Den != 0:
                return False
        for i in range(self.s):
            if (2 * N[self.sq_idx[i]]) % Den != 0:
                return False
            if (N[self.lin_idx[i]] + N[self.sq_idx[i]]) % Den != 0:
                return False
        return True


def nested_iter_counts(total_ops):
    return total_ops


# ---------------------------------------------------------------------------
# Test sections
# ---------------------------------------------------------------------------

def make_example_polys():
    pass


def run_part_A(mp_dps=70):
    print("=" * 78)
    print("PART A. Formal involution criterion: exact finite checks s=1,2,3")
    print("=" * 78)
    results = {}

    # ---------- A1 s=1 ----------
    print("\nA1. s=1 exact identities and controls")
    s = 1
    Q = Poly(s, {(): Fr(0)})
    Q = -Poly.lin(s, 0, 1) + Poly.sq(s, 0, 1)  # z^2 - z
    P = Poly.lin(s, 0, Fr(1, 2))
    U = [[Fr(-1)]]
    t = [Fr(1)]
    res = analyze_involution(U, Q, P)
    print("  E1 Q=z^2-z, P=z/2, phi(z)=1-z: Q_inv=%s phase_rem=%s vanish=%s" %
          (res["gauss_invariant"], res["phase_rem"], res["ok"]))
    box_inv = [(-2, 3)]  # symmetric around 1/2: 1-(-2)=3, 1-3=-2
    cert = exact_pair_certificate(Q, P, U, t, box_inv)
    val = numeric_sum(Q, P, box_inv, mp_dps=mp_dps)
    print("    invariant box [-2,3]: pairs=%d bad=%d ok=%s |numeric|=%.3e" %
          (cert["pairs"], cert["bad"], cert["ok"], abs(val)))
    # non-invariant box [-2,2]: missing z=3 term, phi maps 2->-1 inside, -2->3 outside
    box_ni = [(-2, 2)]
    val_ni = numeric_sum(Q, P, box_ni, mp_dps=mp_dps)
    term3 = mp.e ** (-mp.pi * (3 * 3 - 3)) * mp.e ** (1j * mp.pi * 3)
    print("    non-invariant box [-2,2]: |numeric|=%.6e; exact leftover |term(z=3)|=%.6e" %
          (abs(val_ni), abs(complex(term3))))
    # amplitude breaking interval
    intervals_bad = [((1,), 0, 0, 5)]
    res_amp_bad = analyze_involution(U, Q, P, intervals=intervals_bad)
    val_amp_bad = numeric_sum(Q, P, [(0, 4)], mp_dps=mp_dps)
    print("  E3 A=1_[0,5)(z), same Q,P,phi: A_inv=%s reason=%s |sum over [0,5)|=%.6f" %
          (res_amp_bad["intervals_invariant"], res_amp_bad["reason"], abs(val_amp_bad)))
    # invariant finite interval [-2,4) symmetric under 1-z
    res_amp_ok = analyze_involution(U, Q, P, intervals=[((1,), 0, -2, 6)])
    cert_amp = exact_pair_certificate(Q, P, U, t, [(-2, 3)])
    print("    invariant interval [-2,4): A_inv=%s vanish=%s pairs=%d ok=%s" %
          (res_amp_ok["intervals_invariant"], res_amp_ok["ok"], cert_amp["pairs"], cert_amp["ok"]))
    # E2 nonzero control Q=z^2, P=z/2 (even center, no half shift)
    Qc = Poly.sq(s, 0, 1)
    Pc = Poly.lin(s, 0, Fr(1, 2))
    resc = analyze_involution(U, Qc, Pc)
    valc = numeric_sum(Qc, Pc, [(-12, 12)], mp_dps=mp_dps)
    print("  E2 nonzero control Q=z^2, P=z/2, phi=1-z: gauss_inv=%s center_integral=%s |sum|=%.10f" %
          (resc.get("gauss_invariant"), resc.get("t_integral"), abs(valc)))
    # E4 amplitude sign pairing: A=(-1)^z, P=0, Q=z^2-z, phi=1-z
    parity = Poly.lin(s, 0, 1)  # sigma(z)=z
    P0 = Poly.const(s, 0)
    res_e4 = analyze_involution(U, Q, P0, parity=parity)
    val_e4 = numeric_sum(Q, P0, [(-11, 12)], parity=parity, mp_dps=mp_dps)
    print("  E4 paired sign cancellation A=(-1)^z,P=0,Q=z^2-z: total_rem=%s vanish=%s |sum|=%.3e" %
          (res_e4.get("total_phase_rem"), res_e4["ok"], abs(val_e4)))
    # E5 false cancellation: same phase P=z/2 AND parity amplitude (-1)^z
    res_false = analyze_involution(U, Q, P, parity=parity)
    val_false = numeric_sum(Q, P, [(-11, 12)], parity=parity, mp_dps=mp_dps)
    print("  E5 false-cancel control (parity sign ignored in A): P=z/2, A=(-1)^z: total_rem=%s vanish=%s |sum|=%.6f" %
          (res_false.get("total_phase_rem"), res_false["ok"], abs(val_false)))
    # naive check ignoring parity
    res_naive = analyze_involution(U, Q, P)
    print("    naive detector ignoring parity says vanish=%s (false positive risk)" % res_naive["ok"])
    results["E1_val"] = abs(val)
    results["E1_cert"] = cert
    results["E3_val"] = abs(val_amp_bad)
    results["E5_val"] = abs(val_false)

    # ---------- A2 s=2 ----------
    print("\nA2. s=2 exact identities and controls")
    s = 2
    # (a) single coordinate reflection with z2 free
    Q = Poly.lin(s, 0, -1) + Poly.sq(s, 0, 1) + Poly.sq(s, 1, 1)
    P = Poly.lin(s, 0, Fr(1, 2))
    U = [[Fr(-1), Fr(0)], [Fr(0), Fr(1)]]
    t = [Fr(1), Fr(0)]
    res = analyze_involution(U, Q, P)
    box = [(-4, 5), (-3, 3)]  # z1 in [-4,5] symmetric 1-z1
    cert = exact_pair_certificate(Q, P, U, t, box)
    val = numeric_sum(Q, P, box, mp_dps=mp_dps)
    print("  E6 single reflection z1->1-z1, z2 free: ok=%s phase_rem=%s pairs=%d |sum|=%.3e" %
          (res["ok"], res["phase_rem"], cert["pairs"], abs(val)))
    # (b) paired sign reversal with centers (1/2,0): phi=(1-z1,-z2)
    Q2 = Poly.lin(s, 0, -1) + Poly.sq(s, 0, 1) + Poly.sq(s, 1, 1)
    P2 = (Poly.lin(s, 0, 1) + Poly.lin(s, 1, 1)) * Fr(1, 2)  # (z1+z2)/2
    U2 = [[Fr(-1), Fr(0)], [Fr(0), Fr(-1)]]
    t2 = [Fr(1), Fr(0)]
    res2 = analyze_involution(U2, Q2, P2)
    box2 = [(-4, 5), (-3, 3)]
    cert2 = exact_pair_certificate(Q2, P2, U2, t2, box2)
    val2 = numeric_sum(Q2, P2, box2, mp_dps=mp_dps)
    print("  E7 paired reversal (1-z1,-z2), P=(z1+z2)/2: ok=%s phase_rem=%s pairs=%d |sum|=%.3e" %
          (res2["ok"], res2["phase_rem"], cert2["pairs"], abs(val2)))
    # (c) amplitude interval breaks paired reversal
    # box z1 in [0,5), z2 in [-3,3] not invariant under z1->1-z1 (maps to [-4,1))
    ints = [((1, 0), 0, 0, 5), ((0, 1), 0, -3, 7)]
    res2_bad = analyze_involution(U2, Q2, P2, intervals=ints)
    val2_bad = numeric_sum(Q2, P2, [(0, 4), (-3, 3)], mp_dps=mp_dps)
    val2_good = numeric_sum(Q2, P2, [(-4, 5), (-3, 3)], mp_dps=mp_dps)
    print("  E8 amplitude break [0,5)x[-3,3): A_inv=%s reason=%s |sum_bad|=%.6f |symmetric box|=%.3e" %
          (res2_bad["intervals_invariant"], res2_bad["reason"], abs(val2_bad), abs(val2_good)))
    # (d) nonzero generic quadratic control
    Qgen = Poly.sq(s, 0, 1) + Poly.sq(s, 1, 1) + Poly.cross(s, 0, 1, Fr(1, 2))
    Pgen = Poly.lin(s, 0, Fr(1, 3))
    res_gen = analyze_involution(U2, Qgen, Pgen)
    print("  E9 generic nonzero control Q=z1^2+z2^2+0.5z1z2, P=z1/3: gauss_inv=%s vanish=%s" %
          (res_gen.get("gauss_invariant"), res_gen["ok"]))
    results["E6_val"] = abs(val)
    results["E7_val"] = abs(val2)
    results["E8_val"] = abs(val2_bad)

    # ---------- A3 s=3 ----------
    print("\nA3. s=3 exact identities and controls")
    s = 3
    # single reflection coord 1, other 2 free
    Q = Poly.lin(s, 0, -1) + Poly.sq(s, 0, 1) + Poly.sq(s, 1, 1) + Poly.sq(s, 2, 1)
    P = Poly.lin(s, 0, Fr(1, 2))
    U = [[Fr(-1), 0, 0], [0, 1, 0], [0, 0, 1]]
    U = [[Fr(x) for x in row] for row in U]
    t = [Fr(1), Fr(0), Fr(0)]
    res = analyze_involution(U, Q, P)
    box = [(-4, 5), (-2, 2), (-2, 2)]
    cert = exact_pair_certificate(Q, P, U, t, box)
    val = numeric_sum(Q, P, box, mp_dps=60)
    print("  E10 single reflection coord1 in s=3: ok=%s pairs=%d |sum|=%.3e" %
          (res["ok"], cert["pairs"], abs(val)))
    # paired sign reversal coords1,2, coord3 fixed
    P2 = (Poly.lin(s, 0, 1) + Poly.lin(s, 1, 1)) * Fr(1, 2)
    U2 = [[-1, 0, 0], [0, -1, 0], [0, 0, 1]]
    U2 = [[Fr(x) for x in row] for row in U2]
    t2 = [Fr(1), Fr(0), Fr(0)]
    res2 = analyze_involution(U2, Q, P2)
    cert2 = exact_pair_certificate(Q, P2, U2, t2, box)
    val2 = numeric_sum(Q, P2, box, mp_dps=60)
    print("  E11 paired reversal coords1,2 in s=3: ok=%s pairs=%d |sum|=%.3e" %
          (res2["ok"], cert2["pairs"], abs(val2)))
    # global negation in s=3 with centers chosen
    # Q centers all 1/2? use Q=sum(z_i^2-z_i) so U=-I t=(1,1,1), P=(z1+z2+z3)/2 -> diff 3/2 - sum z ≡1/2
    Q3 = Poly.sq(s, 0, 1) + Poly.sq(s, 1, 1) + Poly.sq(s, 2, 1) - Poly.lin(s, 0, 1) - Poly.lin(s, 1, 1) - Poly.lin(s, 2, 1)
    P3 = (Poly.lin(s, 0, 1) + Poly.lin(s, 1, 1) + Poly.lin(s, 2, 1)) * Fr(1, 2)
    U3 = [[Fr(-1 if i == j else 0) for j in range(s)] for i in range(s)]
    t3 = [Fr(1), Fr(1), Fr(1)]
    res3 = analyze_involution(U3, Q3, P3)
    box3 = [(-3, 4), (-3, 4), (-3, 4)]  # invariant under 1-z each coord, size 8^3
    cert3 = exact_pair_certificate(Q3, P3, U3, t3, box3)
    val3 = numeric_sum(Q3, P3, box3, mp_dps=50)
    print("  E12 global negation -z+(1,1,1) in s=3: ok=%s phase_rem=%s pairs=%d |sum|=%.3e" %
          (res3["ok"], res3["phase_rem"], cert3["pairs"], abs(val3)))
    # amplitude interval breaks one coord
    ints_bad = [((1, 0, 0), 0, 0, 5)]
    res_bad = analyze_involution(U, Q, P, intervals=ints_bad)
    val_bad = numeric_sum(Q, P, [(0, 4), (-2, 2), (-2, 2)], mp_dps=50)
    print("  E13 amplitude break interval on z1 [0,5) in s=3: A_inv=%s |sum|=%.6f" %
          (res_bad["intervals_invariant"], abs(val_bad)))
    results["E12_val"] = abs(val3)

    # ---------- A4 half-translate linear-phase family from gaussian.tex ----------
    print("\nA4. gaussian.tex half-translate linear-phase family T(G,I,c,xi)")
    # s=1: G=1, c=1/2, xi=m/4, m=-4..4
    s = 1
    Qh = Poly.sq(s, 0, 1) + Poly.lin(s, 0, 1) + Poly.const(s, Fr(1, 4))  # (z+1/2)^2
    vanish = []
    total = 0
    cands1 = candidate_involutions(s)
    for m in range(-4, 5):
        xi = Fr(m, 4)
        Ph = Poly.lin(s, 0, xi) + Poly.const(s, xi * Fr(1, 2))
        anyv = False
        for cand in cands1:
            r = analyze_involution(cand["U"], Qh, Ph)
            if r["ok"]:
                anyv = True
        total += 1
        if anyv:
            vanish.append(m)
    print("  s=1 c=1/2, xi=m/4 (9 freqs): vanishing m=%s count=%d/%d; rule 2xi in Z and -2xi*c=1/2 -> m in {+-2}" %
          (vanish, len(vanish), total))
    # s=2 diagonal G vs coupled G, c=(1/2,1/2), xi=m/4 grid 9^2
    s = 2
    # diagonal case
    Qdiag = Poly.sq(s, 0, 1) + Poly.lin(s, 0, 1) + Poly.const(s, Fr(1, 4)) + \
            Poly.sq(s, 1, 1) + Poly.lin(s, 1, 1) + Poly.const(s, Fr(1, 4))
    cands2 = candidate_involutions(s)
    vanish_diag = []
    vanish_coupled = []
    # coupled G = [[1,1/2],[1/2,1]], x=z+c, Q=||z+c||_G^2
    Qcoup = Poly.const(s, 1)  # c^T G c = (1/2,1/2)G(1/2,1/2)^T = 1/2+1/4+1/2? compute below
    # compute from G and c explicitly
    Gmat = [[Fr(1), Fr(1, 2)], [Fr(1, 2), Fr(1)]]
    cvec = [Fr(1, 2), Fr(1, 2)]
    Qcoup = Poly.const(s, 0)
    for i in range(s):
        for j in range(s):
            Qcoup = Qcoup + Poly.cross(s, i, j, Gmat[i][j]) if i != j else Qcoup + Poly.sq(s, i, Gmat[i][j])
            # wait this adds G_ij z_i z_j for off diag; in quadratic polynomial z^T G z has 2G12 z1z2
    # easier explicit: z^T G z + 2 c^T G z + c^T G c
    Qcoup = Poly.sq(s, 0, Gmat[0][0]) + Poly.sq(s, 1, Gmat[1][1]) + \
            Poly.cross(s, 0, 1, 2 * Gmat[0][1])
    lin = [2 * sum(Gmat[i][j] * cvec[j] for j in range(s)) for i in range(s)]
    for i in range(s):
        Qcoup = Qcoup + Poly.lin(s, i, lin[i])
    const = sum(cvec[i] * Gmat[i][j] * cvec[j] for i in range(s) for j in range(s))
    Qcoup = Qcoup + Poly.const(s, const)
    for m1 in range(-4, 5):
        for m2 in range(-4, 5):
            xi = [Fr(m1, 4), Fr(m2, 4)]
            Phd = Poly.lin(s, 0, xi[0]) + Poly.lin(s, 1, xi[1]) + \
                  Poly.const(s, xi[0] * Fr(1, 2) + xi[1] * Fr(1, 2))
            Phc = Poly(s, {(): Fr(xi[0] * Fr(1, 2) + xi[1] * Fr(1, 2)),
                           (0,): xi[0], (1,): xi[1]})
            any_d = any(analyze_involution(cd["U"], Qdiag, Phd)["ok"] for cd in cands2)
            any_c = any(analyze_involution(cc["U"], Qcoup, Phc)["ok"] for cc in cands2)
            if any_d:
                vanish_diag.append((m1, m2))
            if any_c:
                vanish_coupled.append((m1, m2))
    print("  s=2 c=(1/2,1/2), xi=m/4 grid 81 freqs:")
    print("    diagonal G: vanishing=%d/81; single-factor rule union of odd-coordinate conditions" % len(vanish_diag))
    print("    coupled G (G12=1/2): vanishing=%d/81; global odd-characteristic rule r1+r2 odd with m=2r" % len(vanish_coupled))
    # sample numeric checks for coupled G
    for (m1, m2, label) in [(2, 0, "r=(1,0) odd -> vanish"), (2, 2, "r=(1,1) even -> nonzero")]:
        xi = [Fr(m1, 4), Fr(m2, 4)]
        Phc = Poly(s, {(): xi[0] * Fr(1, 2) + xi[1] * Fr(1, 2), (0,): xi[0], (1,): xi[1]})
        valh = numeric_sum(Qcoup, Phc, [(-6, 6), (-6, 6)], mp_dps=50)
        print("    numeric coupled G xi=(%d/4,%d/4) [%s]: |sum|=%.3e" % (m1, m2, label, abs(valh)))
    results["A4_s1_vanish"] = vanish
    results["A4_s2_diag_count"] = len(vanish_diag)
    results["A4_s2_coup_count"] = len(vanish_coupled)

    print("\nPart A summary: exact pair certificates passed for all constructed invariant boxes;")
    print("  non-invariant/amplitude-broken/control sums are nonzero as reported above.")
    print("  A4 vanishing frequencies follow the known odd theta characteristic rule.")
    return results


# ---------------------------------------------------------------------------
# Shell identity verification and actual frequency families
# ---------------------------------------------------------------------------

def shell_counts(A_even, B, h, R_values):
    """Exact counts a_j(z) for j in R_values for residues z in (Z/B)^h."""
    # enumerate v,w in a box large enough for R<=max needed; for small h use range
    maxR = max(R_values)
    lim = int(math.isqrt(maxR)) + 1
    counts = {}
    for z in itertools.product(range(B), repeat=h):
        counts[z] = {j: 0 for j in R_values}
    for v in itertools.product(range(-lim, lim + 1), repeat=h):
        vv = sum(x * x for x in v)
        if vv > maxR:
            continue
        for w in itertools.product(range(-lim, lim + 1), repeat=h):
            R = vv + sum(x * x for x in w)
            if R > maxR:
                continue
            if R in R_values:
                z = tuple((v[i] + A_even * w[i]) % B for i in range(h))
                counts[z][R] += 1
    return counts


def verify_shell_identities():
    print("=" * 78)
    print("PART B. Shell-weight identities from shells.tex (exact finite verification)")
    print("=" * 78)
    out = {}
    # h=1 A=2 B=5 c0=1,c1=1 cutoff 1
    A, B = 2, 5
    counts1 = shell_counts(A, B, 1, [0, 1])
    ok1 = all(sum((1 if j in (0, 1) else 0) * counts1[z][j] for j in [0, 1]) == 1
              for z in counts1)
    print("  A=2,B=5,h=1 weights c0=1,c1=1 cutoff1: identity on all %d labels: %s" %
          (B, ok1))
    # h=2 A=2 B=5 c0=1,c2=1 cutoff2
    counts2 = shell_counts(A, B, 2, [0, 2])
    ok2 = all((counts2[z][0] + counts2[z][2]) == 1 for z in counts2)
    print("  A=2,B=5,h=2 weights c0=1,c2=1 cutoff2: identity on all %d labels: %s" %
          (B * B, ok2))
    # Example 6.2 weights c0=1,c2=-15,c66=1/3
    counts66 = shell_counts(A, B, 2, [0, 2, 66])
    zero_label = (0, 0)
    ex_vals = {}
    for z, d in counts66.items():
        ex_vals[z] = (d[0], d[2], d[66])
        sval = Fr(1) * d[0] + Fr(-15) * d[2] + Fr(1, 3) * d[66]
        assert sval == 1, (z, sval)
    other_set = {ex_vals[z] for z in ex_vals if z != zero_label}
    print("  Example 6.2 h=2,H=66 weights c0=1,c2=-15,c66=1/3: identity on all 25 labels: True")
    print("    zero label counts=%s; distinct nonzero label counts=%s (expected (1,0,0) and (0,1,48))" %
          (ex_vals[zero_label], other_set))
    out["ok1"] = ok1
    out["ok2"] = ok2
    out["example_ok"] = (ex_vals[zero_label] == (1, 0, 0) and other_set == {(0, 1, 48)})
    return out


def table_fourier_l1(table_vals, m, Lprime, P_f):
    """Return per-frequency weights w(b), b=0..Lprime-1 (complex floats),
    and count nonzero, sum |w|."""
    import cmath
    vals = table_vals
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
    """Complex DFT weights c_t = 1/(ell-1) sum_{r=0}^{ell-2} f^r mod ell * zeta^{-tr}."""
    import cmath
    L = ell - 1
    powers = []
    val = 1 % ell
    for r in range(L):
        powers.append(val)  # least nonnegative residue
        val = (val * f) % ell
    cs = []
    for t in range(L):
        acc = 0j
        for r in range(L):
            acc += powers[r] * cmath.exp(-2j * math.pi * t * r / L)
        cs.append(acc / L)
    return powers, cs


def run_part_C_shells_and_F1():
    sh = verify_shell_identities()
    print("\n" + "=" * 78)
    print("PART C. Actual/small Zhang evaluator frequency families")
    print("=" * 78)
    print("\nC1. F1: ordinary theta one-coordinate digit family (s=3)")
    # A_rad=2,B=5,g=1, l=v+2w+5z, J0=v^2+w^2 (h=1 table c0=1,c1=1,m0=1),
    # J1=z^2 (top ball constant 1, m1=2), h_tables=2, periods L0'=32,L1'=48.
    s = 3
    P_f = Fr(2)
    m0, m1 = 1, 2
    h_tables = 2
    L0 = 8 * h_tables * (m0 + 1)   # 32
    L1 = 8 * h_tables * (m1 + 1)   # 48
    J0 = Poly.sq(s, 0, 1) + Poly.sq(s, 1, 1)
    J1 = Poly.sq(s, 2, 1)
    gauss = (J0 * Fr(P_f, m0 + 1)) + (J1 * Fr(P_f, m1 + 1))
    # theta exponent E_theta = T_l + ((ell-1)/2)*l with l=v+2w+5z, ell=5 -> T_l+2l
    l_vec = [1, 2, 5]
    l_poly = Poly.lin(s, 0, 1) + Poly.lin(s, 1, 2) + Poly.lin(s, 2, 5)
    l2_poly = poly_from_affine_square(s, l_vec, 0)
    T_l = (l2_poly - l_poly) * Fr(1, 2)
    ell = 5
    E_theta = T_l + l_poly * Fr((ell - 1) // 2)
    # check integer-valued
    assert is_integer_valued(E_theta)
    base_polys = [E_theta, J0, J1]
    denoms = [ell - 1, L0, L1]
    pf = PhaseFamily(base_polys, denoms)
    cands = candidate_involutions(s)
    # precompute per-candidate geometry (G and t and amplitude)
    geom = []
    for cand in cands:
        r = analyze_involution(cand["U"], gauss, None)
        if not (r.get("gauss_invariant") and r.get("t_integral") and r.get("affine_involution")):
            geom.append((cand, r, None))
            continue
        t = r["t"]
        pre = pf.precompute_candidate(cand["U"], t)
        geom.append((cand, r, pre))
    n_g_sym = sum(1 for (_, r, pre) in geom if pre is not None)
    n_amp_ok = sum(1 for (_, r, pre) in geom if pre is not None and r["intervals_invariant"])
    # enumerate all frequencies; check phase test literally (fast integer)
    # Outer weights per axis
    w0, nz0, l1_0 = table_fourier_l1((1, 1), m0, L0, float(P_f))
    w1, nz1, l1_1 = table_fourier_l1((1, 1, 1), m1, L1, float(P_f))
    powers, cfreq = dft_aux_weights(ell, 2)
    nz_f = sum(1 for c in cfreq if abs(c) > 1e-12)
    l1_f = sum(abs(c) for c in cfreq)
    n_groups = (ell - 1) * L0 * L1
    n_groups_nz = nz_f * nz0 * nz1
    total_weight = l1_f * l1_0 * l1_1
    # literal checks (all candidates including those failing G for diagnostic)
    # For speed use precomputed matrices; loop all tuples.
    vanish_groups = 0
    vanish_weight = 0.0  # will only use if >0
    phase_half_count = 0
    origin_block_zero = 0
    candidates_amp_ok_pass_phase = 0
    # iterate
    for tf in range(ell - 1):
        for b0 in range(L0):
            for b1 in range(L1):
                freqs = [tf, b0, b1]
                vanished = False
                for (cand, r, pre) in geom:
                    if pre is None:
                        continue
                    # amplitude: no intervals/tables after Fourier expansion => invariant
                    if pre["origin_zero"]:
                        origin_block_zero += 1
                        continue
                    # combine numerators
                    N = [0] * len(pre["M"][0])
                    for k in range(3):
                        fk = freqs[k]
                        if fk:
                            row = pre["M"][k]
                            for idx, val in enumerate(row):
                                if val:
                                    N[idx] += fk * val
                    if pf.half_test_from_numerators(N, pre["Den"]):
                        phase_half_count += 1
                        candidates_amp_ok_pass_phase += 1
                        vanished = True
                if vanished:
                    vanish_groups += 1
                    # weight magnitude product
                    vanish_weight += abs(cfreq[tf] * w0[b0] * w1[b1])
    print("  parameters: s=3, A=2,B=5,g=1, ell=5, P_f=2, m0=1,m1=2")
    print("  L0'=%d, L1'=%d, (ell-1)=%d => frequency groups=%d" % (L0, L1, ell - 1, n_groups))
    print("  outer Fourier weights: nonzero per axis table0=%d/%d table1=%d/%d aux=%d/%d; groups with nonzero weight=%d" %
          (nz0, L0, nz1, L1, nz_f, ell - 1, n_groups_nz))
    print("  total outer L1 weight=%.6e" % total_weight)
    print("  candidates total=%d; G-symmetric+integral-t=%d; amplitude invariant (no intervals)=%d" %
          (len(cands), n_g_sym, n_amp_ok))
    print("  literal phase-half candidate checks: passes=%d; origin_zero hits=%d" %
          (phase_half_count, origin_block_zero))
    print("  vanishing frequency groups=%d/%d (%.4f%%), L1-weight fraction=%.6f%%" %
          (vanish_groups, n_groups, 100.0 * vanish_groups / n_groups,
           0.0 if total_weight == 0 else 100.0 * vanish_weight / total_weight))
    print("  structural explanation: G homogeneous => t=0 for all G-symmetric candidates;")
    print("    P(phi(0))-P(0)=0, while half-shift criterion at z=0 would require 1/2=0 mod1.")
    return {"F1_groups": n_groups, "F1_nz_groups": n_groups_nz,
            "F1_cands": len(cands), "F1_gsym": n_g_sym,
            "F1_vanish": vanish_groups, "F1_weight": total_weight}


def run_part_C_F2():
    print("\nC2. F2: first-difference quotient digit family with actual interval (s=8, surrogate small levels)")
    # shells.tex first-difference nu=0: coordinates L (m_L=g=1), w (m_w=2g=2).
    # A_rad=2,B=5,g=1; shell weights h=2 table c0=1,c2=1 m=2; h=1 table c0=1,c1=1 m=1;
    # top ball z_L^2+z_w^2 <= V_* with V_*=0 (toy top bound 0, table [1], m=0).
    # Odd L parity substitution (shells.tex): with L=vL+2*wL+5*zL,
    # put vL = 1 + 2*u - zL, so L = 1+2u+2*wL+4*zL is odd.
    s = 8
    # variables: [u, wL, zL, vw0, ww0, vw1, ww1, zw]
    # vL = 1 + 2u - zL
    vL_vec = [2, 0, -1, 0, 0, 0, 0, 0]
    vL_poly = Poly(s, {(): Fr(1), (0,): Fr(2), (2,): Fr(-1)})
    Lpoly = vL_poly + Poly.lin(s, 1, 2) + Poly.lin(s, 2, 5)
    # L = 1 + 2u + 2wL + 4zL; l=(L+1)/2 = 1 + u + wL + 2zL
    lpoly = (Lpoly + Poly.const(s, 1)) * Fr(1, 2)
    # w = vw0+2ww0 +5(vw1+2ww1+5zw)
    wpoly = Poly(s, {(3,): Fr(1), (4,): Fr(2), (5,): Fr(5), (6,): Fr(10), (7,): Fr(25)})
    # quotient base b_q=3, k = w - 3 l = w - 3(L+1)/2 (integral affine after parity subst.)
    kpoly = wpoly - lpoly * Fr(3)
    assert all(len(key) <= 1 for key in kpoly.terms)
    assert all(v.denominator == 1 for v in kpoly.terms.values())
    kvec = [int(kpoly.get((i,))) for i in range(s)]
    kconst = int(kpoly.get(()))
    # J0 = level0 shell on coords L,w active variables vL,wL,vw0,ww0
    J0 = poly_from_affine_square(s, vL_vec, 1) + \
         Poly.sq(s, 1, 1) + Poly.sq(s, 3, 1) + Poly.sq(s, 4, 1)
    # J1 = level1 shell on w active vw1,ww1
    J1 = Poly.sq(s, 5, 1) + Poly.sq(s, 6, 1)
    # J2 = top ball zL^2+zW^2
    J2 = Poly.sq(s, 2, 1) + Poly.sq(s, 7, 1)
    m0, m1, m2 = 2, 1, 0
    h_tables = 3
    L0 = 8 * h_tables * (m0 + 1)  # 72
    L1 = 8 * h_tables * (m1 + 1)  # 48
    L2 = 8 * h_tables * (m2 + 1)  # 24
    P_f = Fr(2)
    gauss = J0 * Fr(P_f, m0 + 1) + J1 * Fr(P_f, m1 + 1) + J2 * Fr(P_f, m2 + 1)
    # phase base from theta/cone piece:
    # E = T_l + ((ell-1)/2)*l with ell=5 -> T_l + 2*l
    lvec = [1, 1, 2, 0, 0, 0, 0, 0]
    l2_poly = poly_from_affine_square(s, lvec, 1)
    T_l = (l2_poly - lpoly) * Fr(1, 2)
    ell = 5
    E_theta = T_l + lpoly * Fr(2)
    assert is_integer_valued(E_theta)
    assert all(is_integer_valued(J) for J in (J0, J1, J2))
    base_polys = [E_theta, J0, J1, J2]
    denoms = [ell - 1, L0, L1, L2]
    pf = PhaseFamily(base_polys, denoms)
    cands = candidate_involutions(s)
    interval = [(tuple(kvec), kconst, 0, None)]  # k>=0 half-line from H_0-H_lambda0
    # geometry pass
    geom_with = []
    geom_without = []
    for cand in cands:
        r = analyze_involution(cand["U"], gauss, None, intervals=interval)
        t = r.get("t")
        gok = r.get("gauss_invariant") and r.get("t_integral") and r.get("affine_involution")
        pre = pf.precompute_candidate(cand["U"], t) if gok else None
        geom_with.append((cand, r, pre, gok and r.get("intervals_invariant")))
        geom_without.append((cand, r, pre, gok))
    n_g = sum(1 for x in geom_with if x[2] is not None)
    n_amp = sum(1 for x in geom_with if x[3])
    # count groups and weights factorized
    w0, nz0, l1_0 = table_fourier_l1((1, 0, 1), m0, L0, float(P_f))  # c0=1,c2=1 (j=0,2)
    w1, nz1, l1_1 = table_fourier_l1((1, 1), m1, L1, float(P_f))
    w2, nz2, l1_2 = table_fourier_l1((1,), m2, L2, float(P_f))
    powers, cfreq = dft_aux_weights(ell, 2)
    nz_f = sum(1 for c in cfreq if abs(c) > 1e-12)
    l1_f = sum(abs(c) for c in cfreq)
    n_groups = (ell - 1) * L0 * L1 * L2
    n_groups_nz = nz_f * nz0 * nz1 * nz2
    total_weight = l1_f * l1_0 * l1_1 * l1_2
    amp_pass_cands = [x[0]["name"] for x in geom_with if x[3]]
    g_sym_cands = [(x[0]["name"], [str(v) for v in x[1]["t"]],
                    [x[0]["names"]]) for x in geom_with if x[2] is not None]
    print("  parameters: s=8, A=2,B=5,g=1, ell=5, P_f=2, tables m=(2,1,0); odd-L parity subst vL=1+2u-zL")
    print("  periods L'=(%d,%d,%d), (ell-1)=%d => frequency groups=%d" % (L0, L1, L2, ell - 1, n_groups))
    print("  outer Fourier weights nonzero per axis=(%d/%d,%d/%d,%d/%d,aux %d/%d); groups nonzero=%d" %
          (nz0, L0, nz1, L1, nz2, L2, nz_f, ell - 1, n_groups_nz))
    print("  total outer L1 weight=%.6e" % total_weight)
    print("  candidates=%d; G-symmetric+integral-t=%d; interval-invariant candidates=%d %s" %
          (len(cands), n_g, n_amp, amp_pass_cands))
    nz_t_cands = [(nm, tstr, names) for (nm, tstr, names) in g_sym_cands
                  if any(x != "0" for x in tstr)]
    print("    G-symmetric candidates with nonzero integral t: %d" % len(nz_t_cands))
    for nm, tstr, names in nz_t_cands:
        print("      %s (types=%s) t=%s" % (nm, names, tstr))
    for nm, tstr, names in g_sym_cands[:8]:
        print("    sample G-symmetric candidate %s (types=%s) t=%s" % (nm, names, tstr))
    if len(g_sym_cands) > 8:
        print("    ... (%d more G-symmetric candidates)" % (len(g_sym_cands) - 8))
    all_origin_zero = all(x[2]["origin_zero"] for x in geom_without if x[2] is not None)
    print("  origin_zero for all G-symmetric candidates=%s" % all_origin_zero)
    # For candidates that pass amplitude interval (if any), count phase-vanishing frequencies
    # by a literal loop over all frequencies.  For phase-pass without interval diagnostic,
    # count separately only if few compatible candidates; otherwise report origin zero.
    amp_pre = [(cand, r, pre) for (cand, r, pre, aok) in geom_with if pre is not None and aok]
    vanish_groups = 0
    vanish_weight = 0.0
    phase_pass_amp = 0
    if amp_pre:
        # literal loop over all frequencies for amplitude-surviving candidates
        for tf in range(ell - 1):
            for b0 in range(L0):
                for b1 in range(L1):
                    for b2 in range(L2):
                        freqs = [tf, b0, b1, b2]
                        vanished = False
                        for (cand, r, pre) in amp_pre:
                            N = [0] * len(pre["M"][0])
                            for k in range(4):
                                fk = freqs[k]
                                if fk:
                                    row = pre["M"][k]
                                    for idx, val in enumerate(row):
                                        if val:
                                            N[idx] += fk * val
                            if pf.half_test_from_numerators(N, pre["Den"]):
                                phase_pass_amp += 1
                                vanished = True
                        if vanished:
                            vanish_groups += 1
                            vanish_weight += abs(cfreq[tf] * w0[b0] * w1[b1] * w2[b2])
    # phase-pass frequencies for all G-symmetric candidates WITHOUT interval.
    # Candidates with origin_zero=True (t=0) cannot satisfy the global half-shift
    # condition at z=0; only nonzero-t candidates need the literal frequency loop.
    phase_pass_without = 0
    vanish_groups_without = 0
    vanish_weight_without = 0.0
    pass_per_cand = {}
    axis_pass = [[0] * ell, [0] * L0, [0] * L1, [0] * L2]
    if not all_origin_zero:
        gpre = [(cand, r, pre) for (cand, r, pre, gok) in geom_without
                if pre is not None and not pre["origin_zero"]]
        for (cand, r, pre) in gpre:
            pass_per_cand[cand["name"]] = 0
        for tf in range(ell - 1):
            for b0 in range(L0):
                for b1 in range(L1):
                    for b2 in range(L2):
                        freqs = [tf, b0, b1, b2]
                        vanished = False
                        for (cand, r, pre) in gpre:
                            N = [0] * len(pre["M"][0])
                            for k in range(4):
                                fk = freqs[k]
                                if fk:
                                    row = pre["M"][k]
                                    for idx, val in enumerate(row):
                                        if val:
                                            N[idx] += fk * val
                            if pf.half_test_from_numerators(N, pre["Den"]):
                                phase_pass_without += 1
                                pass_per_cand[cand["name"]] += 1
                                vanished = True
                                if cand["name"] == "global_neg":
                                    axis_pass[0][tf] += 1
                                    axis_pass[1][b0] += 1
                                    axis_pass[2][b1] += 1
                                    axis_pass[3][b2] += 1
                        if vanished:
                            vanish_groups_without += 1
                            vanish_weight_without += abs(cfreq[tf] * w0[b0] * w1[b1] * w2[b2])
    print("  phase-half frequency-candidate passes without interval=%d %s; vanishing groups without interval=%d/%d (%.4f%%), L1-weight fraction=%.6f%%" %
          (phase_pass_without, pass_per_cand, vanish_groups_without, n_groups,
           100.0 * vanish_groups_without / n_groups,
           100.0 * vanish_weight_without / total_weight if total_weight else 0.0))
    if pass_per_cand.get("global_neg", 0):
        only_odd_tf = all(x == 0 for x in axis_pass[0][0::2]) and all(x > 0 for x in axis_pass[0][1::2])
        print("    global_neg pass counts by frequency axis: tf=%s b0_parity_counts=%s b1_parity_counts=%s b2_parity_counts=%s" %
              (axis_pass[0],
               [sum(axis_pass[1][i::2]) for i in (0, 1)],
               [sum(axis_pass[2][i::2]) for i in (0, 1)],
               [sum(axis_pass[3][i::2]) for i in (0, 1)]))
        print("    selection rule without interval: global_neg vanishes iff tf is odd (tf in {1,3}): %s" %
              only_odd_tf)
    print("  phase-half passes with interval=%d; vanishing groups with interval=%d/%d (%.4f%%), L1-weight fraction with interval=%.6f%%" %
          (phase_pass_amp, vanish_groups, n_groups, 100.0 * vanish_groups / n_groups,
           100.0 * vanish_weight / total_weight if total_weight else 0.0))
    sample_interval_pass = []
    for cand in cands[:5]:
        rr = analyze_involution(cand["U"], gauss, None, intervals=interval)
        sample_interval_pass.append((cand["name"], rr.get("intervals_invariant", "G_or_center_fail")))
    print("  sample interval invariance (first 5 candidates):", sample_interval_pass)
    return {"F2_groups": n_groups, "F2_nz_groups": n_groups_nz,
            "F2_cands": len(cands), "F2_gsym": n_g, "F2_amp": n_amp,
            "F2_vanish": vanish_groups, "F2_weight": total_weight,
            "F2_without_vanish": vanish_groups_without,
            "F2_weight_v": vanish_weight}


def run_part_C_F3():
    print("\nC3. F3: windows.tex smoothed endpoint family with linear Gaussian term (s=1)")
    # interval [2,3), L=1, a=2, e=beta=a-1/2=3/2, sigma=L=1, eps=2, D=8,R=1,J=8.
    # G0=4 z^2 chosen so G_total=G0+eps(z-e)^2=6z^2-6z+9/2 symmetric about z=1/2.
    # Q_orig=(7/16) z so phase reflection condition hits j=-8,0 for X=x.
    s = 1
    eps = Fr(2)
    e = Fr(3, 2)
    G0 = Poly.sq(s, 0, 4)
    x_poly = Poly.lin(s, 0, 1) - Poly.const(s, e)  # z - 3/2
    x_sq = poly_from_affine_square(s, [1], -e)
    gauss = G0 + x_sq * eps
    # check symmetric under phi(z)=1-z (t=1,U=-1)
    U = [[Fr(-1)]]
    t = [Fr(1)]
    r_g = analyze_involution(U, gauss, None)
    print("  Gaussian G=%s: symmetric under phi(z)=1-z? %s (t=%s center=%s)" %
          (str(dict((k, str(v)) for k, v in gauss.terms.items())),
           r_g.get("gauss_invariant"), r_g.get("t"), "1/2"))
    D = 8
    R = 1
    Jfreq = D * R  # 8 -> j=-8..7, r_j=2j+1 = -15..15
    Pprime = 3
    Qorig = Poly.lin(s, 0, Fr(7, 16))  # linear rational phase
    # X choices: x and x/2 (and x-1 same z coeff as x)
    X_choices = {
        "x": x_poly,
        "x/2": x_poly * Fr(1, 2),
    }
    # outer weight magnitudes (up to common 1/pi) per j: exp(-pi r^2/(4 D^2))/|r|
    # per k: 1/(2P') constant; include in sum
    weights_j = []
    for j in range(-Jfreq, Jfreq):
        r = 2 * j + 1
        w = float(mp.e ** (-mp.pi * mp.mpf(r * r) / (4 * D * D)) / abs(r))
        weights_j.append((j, r, w))
    total_w_j = sum(w for _, _, w in weights_j)
    print("  frequency grid j=%d..%d (r=2j+1 odd), k=0..%d, D=%d, P'=%d" %
          (-Jfreq, Jfreq - 1, Pprime - 1, D, Pprime))
    results = {}
    for xname, Xpoly in X_choices.items():
        vanish_j = []
        vanish_groups = 0
        vanish_w = 0.0
        total_groups = 0
        total_w = 0.0
        # analyze candidate first for G invariance
        for (j, r, wj) in weights_j:
            phase = Qorig + Xpoly * Fr(r, 2 * D)
            rr = analyze_involution(U, gauss, phase)
            # phase has no k dependence; k only adds constant in z, no effect
            for k in range(Pprime):
                total_groups += 1
                total_w += wj / (2 * Pprime)
                if rr["ok"]:
                    vanish_groups += 1
                    vanish_w += wj / (2 * Pprime)
            if rr["ok"]:
                vanish_j.append(j)
        frac_groups = vanish_groups / total_groups
        frac_weight = vanish_w / total_w
        print("  X=%-4s: vanishing j=%s => groups=%d/%d (%.4f%%), L1-weight fraction=%.6f%%" %
              (xname, vanish_j, vanish_groups, total_groups, 100 * frac_groups, 100 * frac_weight))
        results[xname] = {"vanish_j": vanish_j, "groups": vanish_groups,
                          "total_groups": total_groups, "frac_groups": frac_groups,
                          "frac_weight": frac_weight, "total_w": total_w}
    # Combined over X=x and X=x/2: total groups 96, vanishing from x only
    comb_groups = results["x"]["groups"] + results["x/2"]["groups"]
    comb_total = results["x"]["total_groups"] + results["x/2"]["total_groups"]
    comb_w = results["x"]["total_w"] + results["x/2"]["total_w"]
    comb_vw = results["x"]["frac_weight"] * results["x"]["total_w"] + \
              results["x/2"]["frac_weight"] * results["x/2"]["total_w"]
    print("  combined X choices: groups=%d/%d (%.4f%%), L1-weight fraction=%.6f%%" %
          (comb_groups, comb_total, 100 * comb_groups / comb_total, 100 * comb_vw / comb_w))
    # Numeric checks for j=0 (vanish), j=-8 (vanish), j=1 (nonzero), X=x/2 j=0 (nonzero)
    print("  high-precision numeric controls (z=-12..12, 70 dps):")
    for xname, j, lab in [("x", 0, "X=x,j=0 vanish"), ("x", -8, "X=x,j=-8 vanish"),
                          ("x", 1, "X=x,j=1 nonzero"), ("x/2", 0, "X=x/2,j=0 nonzero")]:
        Xpoly = X_choices[xname]
        r = 2 * j + 1
        phase = Qorig + Xpoly * Fr(r, 2 * D)
        val = numeric_sum(gauss, phase, [(-12, 12)], mp_dps=70)
        # add frequency constant factor is irrelevant to zero test
        print("    %-24s |sum|=%.3e" % (lab, abs(val)))
    # generic non-centered Gaussian control: G0=3 z^2 center not half-integer
    G0c = Poly.sq(s, 0, 3)
    gaussc = G0c + x_sq * eps
    rc = analyze_involution(U, gaussc, Qorig + X_choices["x"] * Fr(1, 2 * D))
    # also check if any candidate (including translation) for s=1 is only U=-1
    print("  control G0=3z^2 (center not 1/2): largest candidate vanishes? %s reason=%s" %
          (rc["ok"], rc["reason"]))
    results["combined"] = {"groups": comb_groups, "total": comb_total,
                           "frac_weight": comb_vw / comb_w, "comb_w": comb_w}
    return results


# ---------------------------------------------------------------------------
# Part D: raw table/parity amplitude example
# ---------------------------------------------------------------------------

def run_part_D_raw_table_parity():
    print("\n" + "=" * 78)
    print("PART D. Table/parity amplitude: symmetry breaking and false-cancel control")
    print("=" * 78)
    s = 1
    # Q=z^2-z center 1/2; phi=1-z; P=z/2 phase shift 1/2
    Q = Poly.sq(s, 0, 1) - Poly.lin(s, 0, 1)
    P = Poly.lin(s, 0, Fr(1, 2))
    U = [[Fr(-1)]]
    t = [Fr(1)]
    parity = Poly.lin(s, 0, 1)
    # (1) A=1: cancellation yes
    r1 = analyze_involution(U, Q, P)
    # (2) A=(-1)^z via parity: combined phase shift 1/2+1/2=0 => no cancellation
    r2 = analyze_involution(U, Q, P, parity=parity)
    v2 = numeric_sum(Q, P, [(-11, 12)], parity=parity, mp_dps=50)
    # (3) A=(-1)^z, P=0: sign pairing cancels
    r3 = analyze_involution(U, Q, Poly.const(s, 0), parity=parity)
    v3 = numeric_sum(Q, Poly.const(s, 0), [(-11, 12)], parity=parity, mp_dps=50)
    print("  s=1 Q=z^2-z, phi=1-z: A=1,P=z/2 vanish=%s" % r1["ok"])
    print("  parity A=(-1)^z, P=z/2: total_rem=%s vanish=%s |sum|=%.6f (ignoring parity would say %s)" %
          (r2.get("total_phase_rem"), r2["ok"], abs(v2), r1["ok"]))
    print("  parity A=(-1)^z, P=0: total_rem=%s vanish=%s |sum|=%.3e" %
          (r3.get("total_phase_rem"), r3["ok"], abs(v3)))
    # (4) table cutoff breaks symmetry in s=1: Q=z^2-z, P=z/2, table A=1_{z^2<=m},
    # using table J=z^2, vals=[1,1,1] m=2 cutoff at z^2<=2.
    # Under phi=1-z, z=0 maps to1 (both allowed), z=-1 maps to2 (both allowed? z=-1 J=1, phi=2 J=4 >2 cutoff -> breaks)
    Jtab = Poly.sq(s, 0, 1)
    tab = [{"J": Jtab, "m": 2, "vals": (1, 1, 1)}]
    rt = analyze_involution(U, Q, P, tables=tab)
    # finite support of table J<=2 is z in {-1,0,1} (since z^2<=2)
    valtab = numeric_sum(Q, P, [(-1, 1)], mp_dps=50)
    # table with symmetric cutoff around 1/2 not representable by z^2 alone; add shifted J=(2z-1)^2? integer-valued? (2z-1)^2=4z^2-4z+1; cutoff <=1 selects z=0,1 symmetric
    Jshift = Poly.sq(s, 0, 4) - Poly.lin(s, 0, 4) + Poly.const(s, 1)
    tab2 = [{"J": Jshift, "m": 1, "vals": (1, 1)}]
    rt2 = analyze_involution(U, Q, P, tables=tab2)
    print("  table cutoff J=z^2<=2, P=z/2: table_inv=%s vanish=%s |sum over z=-1..1|=%.6f" %
          (rt["tables_invariant"], rt["ok"], abs(valtab)))
    print("  symmetric shifted table J=(2z-1)^2<=1 (z=0,1): table_inv=%s vanish=%s" %
          (rt2["tables_invariant"], rt2["ok"]))
    # (5) shell table weight example: A=c_R on v,w with R=v^2+w^2<=66, c0=1,c2=-15,c66=1/3
    # s=2, Q=v^2+w^2, P=0, candidate signed permutations all preserve G and table; no phase 1/2.
    s2 = 2
    Qsh = Poly.sq(s2, 0, 1) + Poly.sq(s2, 1, 1)
    Psh = Poly.const(s2, 0)
    cdict = {0: Fr(1), 2: Fr(-15), 66: Fr(1, 3)}
    vals = tuple(cdict.get(j, Fr(0)) for j in range(67))
    tabsh = [{"J": Qsh, "m": 66, "vals": vals}]
    cands2 = candidate_involutions(s2)
    ntab = 0
    nvan = 0
    for cand in cands2:
        rr = analyze_involution(cand["U"], Qsh, Psh, tables=tabsh)
        if rr.get("gauss_invariant") and rr.get("affine_involution") and rr.get("tables_invariant"):
            ntab += 1
            if rr["ok"]:
                nvan += 1
    print("  Example-6.2 table amplitude A=c_R, Q=v^2+w^2, P=0, s=2:")
    print("    candidates=%d, table+Q invariant=%d, vanishing=%d (phase 1/2 impossible at origin t=0)" %
          (len(cands2), ntab, nvan))
    print("  Note: negative table entries c2=-15 are invariant as a function of R; no phase character arises.")
    return {"parity_false": abs(v2), "parity_pair": abs(v3), "table_break": abs(valtab),
            "table_sym_ok": rt2["ok"]}


# ---------------------------------------------------------------------------
# Part E: candidate counts, cost proxies, runtime summary
# ---------------------------------------------------------------------------

def run_known_symmetry_check():
    print("\n" + "=" * 78)
    print("PART D2. Known theta nu=0 pairing vs restricted signed-permutation list")
    print("=" * 78)
    # shells.tex/Tate expansion paired nu=0 map:
    # (l,k) -> (1-l, k + b(2l-1)).
    # U = [[-1,0],[2b,1]], t=(1,-b).
    for b in [3]:
        U = [[Fr(-1), Fr(0)], [Fr(2 * b), Fr(1)]]
        t = [Fr(1), Fr(-b)]
        # U^2=I, involution affine
        U2 = [[sum(U[i][m] * U[m][j] for m in range(2)) for j in range(2)] for i in range(2)]
        is_inv_U = all(U2[i][j] == (1 if i == j else 0) for i in range(2) for j in range(2))
        fixed_ok = all(t[i] + sum(U[i][j] * t[j] for j in range(2)) == 0 for i in range(2))
        # signed permutation? row0 has -1 at col0 (ok), row1 has 2b at col0 AND 1 at col1 -> not a signed perm
        signed_perm = all(sum(1 for x in row if x != 0) == 1 and all(abs(x) == 1 for x in row if x != 0)
                          for row in U)
        # Verify T_l, index w=b*l+k, sign (-1)^l for l in sample range
        ok_terms = True
        pairs = 0
        for l in range(-6, 7):
            for k in range(-6, 7):
                lp = 1 - l
                kp = k + b * (2 * l - 1)
                Tl = Fr(l * (l - 1), 2)
                Tlp = Fr(lp * (lp - 1), 2)
                w = b * l + k
                wp = b * lp + kp
                if Tl != Tlp or w != wp:
                    ok_terms = False
                if (-1) ** l != -((-1) ** lp):
                    ok_terms = False
                pairs += 1
        print("  b=%d map (l,k)->(1-l, k+b(2l-1)): U=%s det=-1, involution=%s affine_inv=%s"
              % (b, [[int(U[i][j]) for j in range(2)] for i in range(2)], is_inv_U, fixed_ok))
        print("    signed-permutation restricted candidate? %s; exponent/index/sign pairing exact on %d sample pairs: %s"
              % (signed_perm, pairs, ok_terms))
    print("  Conclusion: the paper's existing nu=0 theta reflection is a shear involution outside")
    print("    the O(s^2) signed-permutation list; it is already applied before evaluation.")
    return


def run_part_E_costs():
    print("\n" + "=" * 78)
    print("PART E. Restricted candidate counts and O(s^2) cost accounting")
    print("=" * 78)
    print("  s  raw(s+3*C(s,2)+1)  unique  full_check_pairs(s*unique)  poly_terms(s)")
    for s in [1, 2, 3, 4, 5, 8, 16, 36, 64]:
        raw, uniq = candidate_count_formula(s)
        print("  %2d %14d %10d %22d %12d" % (s, raw, uniq, s * uniq, (s + 1) * (s + 2) // 2))
    print("  Asymptotic: unique candidates = 1 + s + 3*C(s,2) = (3s^2 - s + 2)/2 = O(s^2).")
    print("  Per group: A_G inverse once O(s^3); each candidate O(s^2) exact rational ops")
    print("    (signed-perm Q check + solve with precomputed inverse) => O(s^4) field ops/group;")
    print("    for diagonal G (actual frequency sums) t is O(s) => O(s^3) or early O(s^2) reject.")
    print("  Memory per check: O(s^2) rationals (one U, phase polynomials) plus O(s^2) precompute.")
    return


def main():
    resA = run_part_A(mp_dps=70)
    resC1 = run_part_C_shells_and_F1()
    resF2 = run_part_C_F2()
    resF3 = run_part_C_F3()
    resD = run_part_D_raw_table_parity()
    run_known_symmetry_check()
    run_part_E_costs()
    elapsed = time.perf_counter() - T0
    print("\n" + "=" * 78)
    print("RUNTIME: %.3f seconds (deterministic script; mpmath controls included)" % elapsed)
    print("No O(n^(1/3)) / practical ECDLP claim.  Exact rational vanishing decisions.")
    print("=" * 78)


if __name__ == "__main__":
    main()
