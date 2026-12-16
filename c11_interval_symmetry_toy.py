#!/usr/bin/env python3
"""
c11_interval_symmetry_toy.py -- C11-14 interval-scale permutation symmetry.

Exact rational/integer toy for Zhang TeX (arithmetic.tex, windows.tex, shells.tex,
tate.tex, nets.tex, lifting.tex):
  * extracts colored quadratic interval systems (Gaussian G, rational phase Q,
    parity sigma, affine intervals/offsets, shell tables, scale colour sets);
  * computes exact lattice+slot automorphism groups for small genuine fixtures
    (Example 3.3 chain, Example 6.2 shells, F1/F2 groups from C10) and artificial
    symmetric controls with symmetry breakers;
  * tests orbit enumeration, multiplicities, canonicalisation, representative
    evaluation and exact orbit-weighted sums;
  * tests auxiliary-prime specialization (weight collisions modulo ell, phase
    modulo ell-1, Gaussian drop in exact integer sum (8.3));
  * accounts costs and reports runtime.

Only exact Fractions/ints are used for algebra.  All results are finite toy
statements; no O(n^(1/3)) or ECDLP claim is made.
"""

import itertools
import math
import sys
import time
from fractions import Fraction
from functools import lru_cache

T0 = time.perf_counter()
ASSERTIONS = 0
FAILED = 0


def check(cond, msg=""):
    global ASSERTIONS, FAILED
    ASSERTIONS += 1
    if not cond:
        FAILED += 1
        print("  [FAIL]", msg)
    return bool(cond)


# ---------------------------------------------------------------------------
# Exact degree <= 2 polynomials in s variables over Q
# Monomial keys: (), (i,), (i,j) with i <= j (monomial coefficient directly).
# ---------------------------------------------------------------------------

class Poly:
    __slots__ = ("s", "t")

    def __init__(self, s, terms=None):
        self.s = int(s)
        d = {}
        if terms:
            for k, v in terms.items():
                f = Fraction(v)
                if f:
                    if len(k) == 2 and k[0] > k[1]:
                        k = (k[1], k[0])
                    d[k] = d.get(k, Fraction(0)) + f
                    if not d[k]:
                        del d[k]
        self.t = d

    @staticmethod
    def const(s, c):
        return Poly(s, {(): Fraction(c)})

    @staticmethod
    def lin(s, i, c):
        return Poly(s, {(i,): Fraction(c)})

    @staticmethod
    def sq(s, i, c=1):
        return Poly(s, {(i, i): Fraction(c)})

    @staticmethod
    def cross(s, i, j, c=1):
        assert i != j
        return Poly(s, {(i, j): Fraction(c)})

    def copy(self):
        return Poly(self.s, dict(self.t))

    def is_zero(self):
        return not self.t

    def __eq__(self, other):
        if not isinstance(other, Poly):
            return False
        return self.s == other.s and self.t == other.t

    def __add__(self, other):
        if not isinstance(other, Poly):
            other = Poly.const(self.s, other)
        assert self.s == other.s
        d = dict(self.t)
        for k, v in other.t.items():
            d[k] = d.get(k, Fraction(0)) + v
            if not d[k]:
                del d[k]
        return Poly(self.s, d)

    def __sub__(self, other):
        if not isinstance(other, Poly):
            other = Poly.const(self.s, other)
        assert self.s == other.s
        d = dict(self.t)
        for k, v in other.t.items():
            d[k] = d.get(k, Fraction(0)) - v
            if not d[k]:
                del d[k]
        return Poly(self.s, d)

    def __neg__(self):
        return Poly(self.s, {k: -v for k, v in self.t.items()})

    def scale(self, c):
        c = Fraction(c)
        if not c:
            return Poly(self.s)
        return Poly(self.s, {k: v * c for k, v in self.t.items()})

    def __mul__(self, other):
        if not isinstance(other, Poly):
            return self.scale(other)
        assert self.s == other.s
        s = self.s
        d = {}
        for k1, v1 in self.t.items():
            for k2, v2 in other.t.items():
                idx = list(k1) + list(k2)
                if len(idx) > 2:
                    raise ValueError("degree > 2")
                idx.sort()
                key = tuple(idx)
                d[key] = d.get(key, Fraction(0)) + v1 * v2
                if not d[key]:
                    del d[key]
        return Poly(s, d)

    def eval(self, z):
        tot = Fraction(0)
        for k, v in self.t.items():
            mon = Fraction(1)
            for i in k:
                mon *= z[i]
            tot += v * mon
        return tot

    def coeff(self, key):
        if len(key) == 2 and key[0] > key[1]:
            key = (key[1], key[0])
        return self.t.get(key, Fraction(0))

    def is_integer_valued(self):
        """For degree <= 2: R(Z^s) subset Z iff finite-difference conditions."""
        for k, v in self.t.items():
            if len(k) == 0:
                if v.denominator != 1:
                    return False
            elif len(k) == 1:
                pass
            elif k[0] == k[1]:
                if (2 * v).denominator != 1:
                    return False
            else:
                if v.denominator != 1:
                    return False
        for i in range(self.s):
            qii = self.coeff((i, i))
            li = self.coeff((i,))
            if (li + qii).denominator != 1:
                return False
        return True

    def values_on_nodes(self):
        """Values at 0, e_i, 2e_i, e_i+e_j (finite-difference determining set)."""
        s = self.s
        zero = [Fraction(0)] * s
        vals_zero = self.eval(zero)
        vals = [vals_zero]
        e = []
        for i in range(s):
            ei = [Fraction(0)] * s
            ei[i] = Fraction(1)
            e.append(ei)
            vals.append(self.eval(ei))
        for i in range(s):
            two = [Fraction(0)] * s
            two[i] = Fraction(2)
            vals.append(self.eval(two))
        for i in range(s):
            for j in range(i + 1, s):
                v = list(e[i])
                v[j] = Fraction(1)
                vals.append(self.eval(v))
        return vals

    def divisible_on_lattice(self, M):
        """True iff P(z) == 0 mod M for all z in Z^s (degree <= 2, P integer-valued)."""
        if not self.is_integer_valued():
            return False
        M = int(M)
        for val in self.values_on_nodes():
            if val.denominator != 1 or val.numerator % M != 0:
                return False
        return True

    def compose_affine(self, U, t):
        """Return P(U z + t).  U is s x s (rows old vars, cols new vars)."""
        s = self.s
        if len(t) != s or len(U) != s:
            raise ValueError("bad affine map")
        # affine polynomials for old coordinates x_i = t_i + sum_j U_ij z_j
        aff = []
        for i in range(s):
            terms = {}
            if t[i]:
                terms[()] = Fraction(t[i])
            for j in range(s):
                if U[i][j]:
                    terms[(j,)] = Fraction(U[i][j])
            aff.append(Poly(s, terms))
        out = Poly(s)
        c0 = self.coeff(())
        if c0:
            out = out + Poly.const(s, c0)
        for k, v in self.t.items():
            if len(k) == 1:
                out = out + aff[k[0]].scale(v)
            elif len(k) == 2:
                out = out + (aff[k[0]] * aff[k[1]]).scale(v)
        return out

    def max_bitlen(self):
        mb = 1
        for v in self.t.values():
            mb = max(mb, abs(v.numerator).bit_length(), v.denominator.bit_length())
        return mb

    def __repr__(self):
        return "Poly(%d,%s)" % (self.s, {k: str(v) for k, v in sorted(self.t.items())})


def quadratic_part(poly):
    return Poly(poly.s, {k: v for k, v in poly.t.items() if len(k) == 2})


def poly_key(poly):
    return tuple(sorted(poly.t.items()))


def solve_linear_frac(M, rhs):
    """Exact solve square rational linear system; returns None if singular/inconsistent."""
    n = len(M)
    A = [[Fraction(M[i][j]) for j in range(n)] + [Fraction(rhs[i])] for i in range(n)]
    for col in range(n):
        piv = None
        for r in range(col, n):
            if A[r][col] != 0:
                piv = r
                break
        if piv is None:
            return None
        A[col], A[piv] = A[piv], A[col]
        pv = A[col][col]
        A[col] = [x / pv for x in A[col]]
        for r in range(n):
            if r != col and A[r][col] != 0:
                f = A[r][col]
                A[r] = [A[r][j] - f * A[col][j] for j in range(n + 1)]
    return [A[i][n] for i in range(n)]


def gauss_linear_system(poly):
    """G(z)=z^T A z + l^T z + c; return symmetric A, linear l, const c."""
    s = poly.s
    A = [[Fraction(0)] * s for _ in range(s)]
    l = [Fraction(0)] * s
    for i in range(s):
        l[i] = poly.coeff((i,))
        A[i][i] = poly.coeff((i, i))
        for j in range(i + 1, s):
            A[i][j] = poly.coeff((i, j)) / 2
            A[j][i] = A[i][j]
    return A, l, poly.coeff(())


def mat_vec(M, v):
    return [sum(M[i][j] * v[j] for j in range(len(v))) for i in range(len(M))]


def mat_mul(A, B):
    n = len(A)
    m = len(B[0])
    k = len(B)
    return [[sum(A[i][r] * B[r][j] for r in range(k)) for j in range(m)] for i in range(n)]


def transpose(A):
    return [list(r) for r in zip(*A)]


def is_integral_matrix(U):
    return all(Fraction(x).denominator == 1 for row in U for x in row)


def mat_equal(A, B):
    return len(A) == len(B) and all(A[i] == B[i] for i in range(len(A)))


# ---------------------------------------------------------------------------
# Exact integral isometry enumeration for a positive definite Gram matrix
# ---------------------------------------------------------------------------

def ldl_decomposition(M):
    """M symmetric positive definite rational; return L lower unit, D diag."""
    n = len(M)
    L = [[Fraction(0)] * n for _ in range(n)]
    D = [Fraction(0)] * n
    for i in range(n):
        L[i][i] = Fraction(1)
    for i in range(n):
        val = Fraction(M[i][i])
        for k in range(i):
            val -= L[i][k] * L[i][k] * D[k]
        if val <= 0:
            raise ValueError("not positive definite")
        D[i] = val
        for j in range(i + 1, n):
            val2 = Fraction(M[j][i])
            for k in range(i):
                val2 -= L[j][k] * L[i][k] * D[k]
            L[j][i] = val2 / D[i]
    # verify
    for i in range(n):
        for j in range(n):
            val = sum(L[i][k] * D[k] * L[j][k] for k in range(n))
            assert val == Fraction(M[i][j]), ("LDL fail", i, j)
    return L, D


def floor_sqrt_frac(R):
    """floor(sqrt(R)) for nonnegative Fraction R."""
    if R < 0:
        return -1
    fl = R.numerator // R.denominator
    return math.isqrt(fl)


def floor_frac(x):
    return x.numerator // x.denominator


def ceil_frac(x):
    return -((-x.numerator) // x.denominator)


def vectors_with_norm(M, N, max_count=200000):
    """All integer vectors v with v^T M v == N (M positive definite integer/rational).
    Exact Fincke-Pohst via rational LDL. Returns None if cap exceeded."""
    s = len(M)
    Mf = [[Fraction(x) for x in row] for row in M]
    L, D = ldl_decomposition(Mf)
    N = Fraction(N)
    res = []
    v = [0] * s
    aborted = [False]

    def rec(idx, accum):
        if aborted[0]:
            return
        if idx < 0:
            if accum == N:
                res.append(tuple(v))
                if len(res) > max_count:
                    aborted[0] = True
            return
        c = Fraction(0)
        for k in range(idx + 1, s):
            if L[k][idx]:
                c += L[k][idx] * v[k]
        rem = N - accum
        if rem < 0:
            return
        R = rem / D[idx]
        if R < 0:
            return
        sq = floor_sqrt_frac(R)
        # |v_idx + c| <= sqrt(R); use integer bounds from exact rational inequalities:
        vmin = ceil_frac(-Fraction(sq) - c) - 1
        vmax = floor_frac(Fraction(sq) - c) + 1
        # tighten exactly (v+c)^2 <= R using integer comparisons
        while vmin <= vmax and (Fraction(vmin) + c) ** 2 > R:
            vmin += 1
        while vmax >= vmin and (Fraction(vmax) + c) ** 2 > R:
            vmax -= 1
        for val in range(vmin, vmax + 1):
            z = Fraction(val) + c
            newacc = accum + D[idx] * z * z
            if newacc <= N:
                v[idx] = val
                rec(idx - 1, newacc)
                if aborted[0]:
                    return

    rec(s - 1, Fraction(0))
    if aborted[0]:
        return None
    return res


def integral_isometries_of_G(G_poly, max_count=200000):
    """All integer U with U^T A U = A for G's quadratic matrix A (columns u_k)."""
    s = G_poly.s
    A, _, _ = gauss_linear_system(G_poly)
    # scale to integer symmetric matrix
    D = 1
    for i in range(s):
        for j in range(s):
            D = D * A[i][j].denominator // math.gcd(D, A[i][j].denominator)
    M = [[int(A[i][j] * D) for j in range(s)] for i in range(s)]
    ci = [vectors_with_norm(M, M[i][i], max_count=max_count) for i in range(s)]
    if any(c is None for c in ci):
        return None, "vector cap"
    cols = []
    used = [False] * s

    def rec(k, chosen):
        if k == s:
            # U row i col j = chosen[j][i]
            U = tuple(tuple(chosen[j][i] for j in range(s)) for i in range(s))
            cols.append(U)
            return
        for v in ci[k]:
            ok = True
            for j in range(k):
                dot = sum(v[a] * M[a][b] * chosen[j][b] for a in range(s) for b in range(s))
                if dot != M[j][k]:
                    ok = False
                    break
            if ok:
                chosen.append(v)
                rec(k + 1, chosen)
                chosen.pop()

    rec(0, [])
    # dedup
    cols = sorted(set(cols))
    return [list(map(list, U)) for U in cols], "ok"


def full_signed_perms(s):
    out = []
    for perm in itertools.permutations(range(s)):
        for signs in itertools.product((1, -1), repeat=s):
            U = [[0] * s for _ in range(s)]
            for i in range(s):
                U[i][perm[i]] = signs[i]
            out.append(U)
    return out


def block_perms_and_signs(blocks, s, allow_block_sign=True):
    """blocks: list of tuple variable indices, permuted in all orders.
    Optionally also allow independent sign flip of an entire block."""
    m = len(blocks)
    out = []
    sign_choices = list(itertools.product((1, -1), repeat=m)) if allow_block_sign else [tuple([1] * m)]
    for perm in itertools.permutations(range(m)):
        for signs in sign_choices:
            U = [[0] * s for _ in range(s)]
            for src_b, tgt_b in enumerate(perm):
                sg = signs[src_b]
                for r in range(len(blocks[tgt_b])):
                    U[blocks[tgt_b][r]][blocks[src_b][r]] = sg
            out.append(U)
    # deduplicate
    uniq = []
    seen = set()
    for U in out:
        key = tuple(tuple(r) for r in U)
        if key not in seen:
            seen.add(key)
            uniq.append(U)
    return uniq


# ---------------------------------------------------------------------------
# Colored interval system data
# ---------------------------------------------------------------------------

def ceil_log2_frac(x):
    """ceil(log2(x)) for positive Fraction x."""
    assert x > 0
    n, d = x.numerator, x.denominator
    # find k with 2^(k-1) < n/d <= 2^k
    k = 0
    if n >= d:
        while (1 << k) * d < n:
            k += 1
    else:
        while (1 << k) * n < d:
            k -= 1
        if (1 << k) * n == d:
            return k
        return k
    # now 2^(k-1) < n/d <= 2^k (for k>=1 or exact)
    return k


def make_color_specs(a, b, A0=2):
    """Zhang windows.tex Sec. 9.2 scale colours for a finite interval [a,b)."""
    L = b - a
    twoA0L = Fraction(2) * Fraction(A0) * Fraction(L)
    J = ceil_log2_frac(twoA0L)
    specs = [("coarse", Fraction(L), Fraction(a) - Fraction(1, 2), 1)]
    for j in range(1, J + 1):
        sigma = Fraction(L, 2 ** j)
        specs.append(("L", j, sigma, Fraction(a) - Fraction(1, 2), 1))
        specs.append(("R", j, sigma, Fraction(a + L) - Fraction(1, 2), -1))
    return J, tuple(specs)


class Slot:
    """One affine interval coordinate p(z) in [a,b) with outer sign and metadata."""
    def __init__(self, p_vec, p_const, a, b, A0=2, outer_sign=1, attrs=(), name=""):
        self.s = len(p_vec)
        self.p_vec = tuple(Fraction(x) for x in p_vec)
        self.p_const = Fraction(p_const)
        self.a = int(a)
        self.b = None if b is None else int(b)
        self.outer_sign = int(outer_sign)
        self.attrs = tuple(attrs)
        self.name = name
        self.A0 = A0
        if self.b is not None:
            self.L = self.b - self.a
            self.J, self.colors = make_color_specs(self.a, self.b, A0)
            self.q_full = len(self.colors)
        else:
            self.L = None
            self.J = None
            self.colors = ()
            self.q_full = 0

    def poly(self):
        terms = {}
        if self.p_const:
            terms[()] = self.p_const
        for i, v in enumerate(self.p_vec):
            if v:
                terms[(i,)] = v
        return Poly(self.s, terms)

    def key(self):
        return (self.p_vec, self.p_const, self.a, self.b, self.outer_sign, self.attrs)


class Table:
    def __init__(self, Jpoly, m, weights, Dden=1, M0=None, name=""):
        self.J = Jpoly
        self.m = int(m)
        self.weights = tuple(Fraction(x) for x in weights)
        assert len(self.weights) == m + 1
        self.D = int(Dden)
        # Toy convention: M0=None means the cleared integer D*c_j is already
        # the representative in [0,M0) (e.g. M0 larger than all |D c_j|).
        self.M0 = None if M0 is None else int(M0)
        self.name = name

    def cleared(self):
        # exact integer representatives D * c_j
        nums = []
        for w in self.weights:
            assert (w * self.D).denominator == 1, (w, self.D)
            nums.append(int(w * self.D))
        return tuple(nums)

    def aux_residues(self, ell):
        """((D c_j mod M0) mod ell) from arithmetic.tex eq:integer."""
        nums = self.cleared()
        M0 = self.M0
        ell = int(ell)
        if M0 is None:
            return tuple(x % ell for x in nums)
        return tuple((x % M0) % ell for x in nums)


class System:
    def __init__(self, name, s, G, Q, parity, slots, tables, P_aux=None, note="", ambient=None):
        self.name = name
        self.s = s
        self.G = G
        self.Q = Q
        self.parity = parity
        self.slots = list(slots)
        self.tables = list(tables)
        if P_aux is None:
            # clear denominator of Q; require integer-valued numerator
            D = 1
            for v in Q.t.values():
                D = D * v.denominator // math.gcd(D, v.denominator)
            P_aux = Q.scale(D)
        self.P_aux = P_aux
        self.note = note
        self.ambient = ambient

    def d(self):
        return len(self.slots)


# ---------------------------------------------------------------------------
# Translation forced by Gaussian, and full colored-data invariance
# ---------------------------------------------------------------------------

def solve_translation(G, U):
    """Unique rational t with linear part of G(Uz+t)-G(z) zero."""
    A, l, c = gauss_linear_system(G)
    s = G.s
    UT = transpose(U)
    # linear equations: 2 U^T A t = l - U^T l
    UA = mat_mul(UT, A)
    rhs_l = mat_vec(UT, l)
    rhs = [l[i] - rhs_l[i] for i in range(s)]
    Mlin = [[2 * UA[i][j] for j in range(s)] for i in range(s)]
    t = solve_linear_frac(Mlin, rhs)
    return t


def transformed_slots(slots, U, t):
    out = []
    for sl in slots:
        p = sl.poly().compose_affine(U, t)
        out.append((p, sl))
    return out


def slot_match_kind(src_poly, src_slot, tgt_slot):
    # direct colored interval match (orientation preserving); reflection of a
    # finite indicator is a different coloured scale datum and is not included.
    if src_poly != tgt_slot.poly():
        return False
    if src_slot.a != tgt_slot.a or src_slot.b != tgt_slot.b:
        return False
    if src_slot.outer_sign != tgt_slot.outer_sign:
        return False
    if src_slot.attrs != tgt_slot.attrs:
        return False
    if src_slot.colors != tgt_slot.colors:
        return False
    if src_slot.A0 != tgt_slot.A0:
        return False
    return True


def allowed_slot_permutations(system, U, t):
    """All permutations pi (tuple target index for each source slot) matching data."""
    slots = system.slots
    d = len(slots)
    if d == 0:
        return [()]
    trans = transformed_slots(slots, U, t)
    allowed = []
    for i, (p, sl) in enumerate(trans):
        row = [j for j in range(d) if slot_match_kind(p, sl, slots[j])]
        allowed.append(row)
    perms = []

    def rec(i, used, cur):
        if i == d:
            perms.append(tuple(cur))
            return
        for j in allowed[i]:
            if j not in used:
                cur.append(j)
                rec(i + 1, used | {j}, cur)
                cur.pop()

    rec(0, set(), [])
    return perms


def tables_match(system, U, t, ell=None):
    tabs = system.tables
    if not tabs:
        return True, ()
    trans = []
    for tab in tabs:
        Jp = tab.J.compose_affine(U, t)
        if ell is None:
            key = (poly_key(Jp), tab.m, tab.weights)
        else:
            key = (poly_key(Jp), tab.m, tab.aux_residues(ell))
        trans.append(key)
    if ell is None:
        orig = [(poly_key(tab.J), tab.m, tab.weights) for tab in tabs]
    else:
        orig = [(poly_key(tab.J), tab.m, tab.aux_residues(ell)) for tab in tabs]
    return sorted(trans, key=repr) == sorted(orig, key=repr), trans


def check_lattice_map(system, U, t, ell=None):
    """Check all colored data for (U,t).  ell None = analytic rational data;
    ell odd prime = auxiliary-prime specialization of exact sum (8.3)."""
    s = system.s
    # integral unimodular? quadratic check ensures for pre-spec; explicit det for aux
    if ell is None:
        if system.G.compose_affine(U, t) != system.G:
            return False, None
    else:
        # must be a bijection of the lattice: integer unimodular
        if not is_integral_matrix(U):
            return False, None
        # det +/-1
        det = 1
        # exact determinant via Bareiss or simple Fraction elimination
        M = [[Fraction(x) for x in row] for row in U]
        n = len(M)
        detv = Fraction(1)
        for col in range(n):
            piv = None
            for r in range(col, n):
                if M[r][col] != 0:
                    piv = r
                    break
            if piv is None:
                return False, None
            if piv != col:
                M[col], M[piv] = M[piv], M[col]
                detv = -detv
            pv = M[col][col]
            detv *= pv
            M[col] = [x / pv for x in M[col]]
            for r in range(col + 1, n):
                f = M[r][col]
                if f:
                    M[r] = [M[r][j] - f * M[col][j] for j in range(n)]
        if abs(detv) != 1:
            return False, None
    # phase
    if ell is None:
        qdiff = system.Q.compose_affine(U, t) - system.Q
        if not qdiff.is_integer_valued():
            return False, None
    else:
        pdiff = system.P_aux.compose_affine(U, t) - system.P_aux
        if not pdiff.divisible_on_lattice(ell - 1):
            return False, None
    # parity even
    sdiff = system.parity.compose_affine(U, t) - system.parity
    if not sdiff.divisible_on_lattice(2):
        return False, None
    # tables
    ok_t, _ = tables_match(system, U, t, ell=ell)
    if not ok_t:
        return False, None
    # slots
    perms = allowed_slot_permutations(system, U, t)
    if not perms:
        return False, None
    return True, perms


def compute_automorphisms(system, candidate_Us, ell=None, max_group=200000):
    """Return list of dicts {U,t,pi} for all maps in candidate_Us preserving data."""
    out = []
    for U in candidate_Us:
        if ell is None:
            if quadratic_part(system.G.compose_affine(U, [Fraction(0)] * system.s)) != quadratic_part(system.G):
                continue
        t = solve_translation(system.G, U) if ell is None else [Fraction(0)] * system.s
        if ell is not None:
            # Without Gaussian, translation is not forced by G.  In the exact
            # finite sum, translations can still be symmetries; for toy tests we
            # restrict to t=0 unless BFS over small t is requested separately.
            pass
        if t is None or any(x.denominator != 1 for x in t):
            continue
        ti = [int(x) for x in t]
        ok, perms = check_lattice_map(system, U, ti, ell=ell)
        if not ok:
            continue
        for pi in perms:
            out.append({"U": [list(row) for row in U], "t": tuple(ti), "pi": pi})
            if len(out) > max_group:
                return out, "group cap"
    return out, "ok"


# ---------------------------------------------------------------------------
# Orbit analysis on slot permutations
# ---------------------------------------------------------------------------

def compose_perm(p, q):
    """p after q: (p o q)[i] = p[q[i]] for slot permutations source->target."""
    return tuple(p[q[i]] for i in range(len(p)))


def induced_slot_group(autos, d):
    if d == 0:
        return [()]
    return sorted(set(tuple(a["pi"]) for a in autos))


def group_closure(perms):
    perms = set(tuple(p) for p in perms)
    n = len(next(iter(perms)))
    ident = tuple(range(n))
    perms.add(ident)
    changed = True
    while changed:
        changed = False
        for p in list(perms):
            for q in list(perms):
                r = compose_perm(p, q)
                if r not in perms:
                    perms.add(r)
                    changed = True
    return sorted(perms)


def act_on_assignment(perm, assignment):
    # source slot i maps to target slot perm[i]; color index unchanged
    out = [None] * len(assignment)
    for i, j in enumerate(perm):
        out[j] = assignment[i]
    return tuple(out)


def orbit_data(group, q_list, max_assignments=300000):
    """Exact orbits of group on product(colors_i).  Returns dict with counts."""
    d = len(q_list)
    total = 1
    for q in q_list:
        total *= q
    if total > max_assignments:
        return None
    all_assign = list(itertools.product(*[range(q) for q in q_list]))
    index = {a: i for i, a in enumerate(all_assign)}
    seen = [False] * total
    orbits = []
    for a in all_assign:
        if seen[index[a]]:
            continue
        orb = set()
        for h in group:
            b = act_on_assignment(h, a)
            orb.add(b)
        for b in orb:
            seen[index[b]] = True
        rep = min(orb)
        orbits.append({"rep": rep, "size": len(orb), "members": sorted(orb)})
    return {"total": total, "orbits": orbits, "count": len(orbits)}


def burnside_count(group, q_list):
    total = 0
    n = len(group)
    for h in group:
        seen = [False] * len(q_list)
        prod = 1
        for i in range(len(q_list)):
            if not seen[i]:
                # cycle length
                j = i
                cyc = []
                while not seen[j]:
                    seen[j] = True
                    cyc.append(j)
                    j = h[j]
                # all slots in cycle must have same q for a valid color perm
                qs = {q_list[x] for x in cyc}
                assert len(qs) == 1, "cycle mixes different color sets"
                prod *= q_list[i]
        total += prod
    assert total % n == 0
    return total // n


# ---------------------------------------------------------------------------
# Exact finite-support surrogate evaluation for representative/orbit identity
# Quadratic-algebraic phase in Q(i) and rational amplitude.
# ---------------------------------------------------------------------------

class Qi:
    __slots__ = ("a", "b")

    def __init__(self, a, b=0):
        self.a = Fraction(a)
        self.b = Fraction(b)

    def __add__(self, o):
        return Qi(self.a + o.a, self.b + o.b)

    def __sub__(self, o):
        return Qi(self.a - o.a, self.b - o.b)

    def __mul__(self, o):
        return Qi(self.a * o.a - self.b * o.b, self.a * o.b + self.b * o.a)

    def scale(self, c):
        c = Fraction(c)
        return Qi(self.a * c, self.b * c)

    def __eq__(self, o):
        return isinstance(o, Qi) and self.a == o.a and self.b == o.b

    def __repr__(self):
        return "Qi(%s,%s)" % (self.a, self.b)


def i_pow_mod4(p):
    """i^p for integer p (p mod 4)."""
    r = p % 4
    return [Qi(1, 0), Qi(0, 1), Qi(-1, 0), Qi(0, -1)][r]


def rational_phase_i(poly, z):
    """e^{2 pi i Q(z)} when 4 Q(z) is an integer; return in Q(i)."""
    val = poly.eval(z) * 4
    assert val.denominator == 1, val
    return i_pow_mod4(val.numerator)


def make_exact_eval_system(m=3, J=3):
    """Small symmetric control with m slots, z_i in finite support, exact phase."""
    s = m
    # G = (1/2) sum z_i^2 ; Q = (1/4) sum z_i^2 -> e(Q)=i^{sum z_i^2}
    G = Poly(s)
    Q = Poly(s)
    for i in range(s):
        G = G + Poly.sq(s, i, Fraction(1, 2))
        Q = Q + Poly.sq(s, i, Fraction(1, 4))
    slots = []
    for i in range(s):
        vec = [0] * s
        vec[i] = 1
        slots.append(Slot(vec, 0, 0, 2, A0=2, name="slot%d" % i))
    sys = System("exact_sym_m%d" % m, s, G, Q, Poly(s), slots, [])
    # define J artificial scale kernels sigma_c=1/(c+1), endpoint shift e_c=c/2
    scale_colors = [{"sigma": Fraction(1, c + 1), "e": Fraction(c, 2), "sign": 1} for c in range(J)]
    return sys, scale_colors


def sum_sq_terms(s, indices, coeff=1, const=0):
    p = Poly.const(s, const)
    for i in indices:
        p = p + Poly.sq(s, i, coeff)
    return p


def one_vars_poly(s, vec, const=0):
    terms = {}
    if const:
        terms[()] = Fraction(const)
    for i, v in enumerate(vec):
        if v:
            terms[(i,)] = Fraction(v)
    return Poly(s, terms)


def theta_E(s, il, inu, ik):
    """T_l + T_{nu+1} + nu*k for independent variables l,nu,k."""
    l = Poly.lin(s, il, 1)
    nu = Poly.lin(s, inu, 1)
    k = Poly.lin(s, ik, 1)
    Tl = (l * l - l) * Fraction(1, 2)
    Tnu1 = (nu * nu + nu) * Fraction(1, 2)
    return Tl + Tnu1 + nu * k


# ---------------------------------------------------------------------------
# Genuine fixtures
# ---------------------------------------------------------------------------

def shell_rows_h1(A, H):
    """Rows a_j(z) for h=1, z in (Z/B)."""
    B = A * A + 1
    rows = [[0] * (H + 1) for _ in range(B)]
    R = math.isqrt(H)
    for v in range(-R, R + 1):
        for w in range(-R, R + 1):
            j = v * v + w * w
            if j <= H:
                rows[(v + A * w) % B][j] += 1
    return rows


def shell_rows_ex62(H=66):
    """Exact rows a_j(z) for A=2,B=5,h=2, z in (Z/5)^2, j<=H."""
    A = 2
    B = 5
    R = math.isqrt(H)
    from collections import Counter
    sc = Counter()
    for v in range(-R, R + 1):
        for w in range(-R, R + 1):
            rr = v * v + w * w
            if rr <= H:
                sc[((v + A * w) % B, rr)] += 1
    rows = [[0] * (H + 1) for _ in range(B * B)]
    items = list(sc.items())
    for (r1, s1), c1 in items:
        for (r2, s2), c2 in items:
            if s1 + s2 <= H:
                rows[r1 * B + r2][s1 + s2] += c1 * c2
    return rows


def fixture_ex62_shell(H=66):
    s = 4
    Jsh = sum_sq_terms(s, range(4), 1)
    weights = [Fraction(0)] * (H + 1)
    weights[0] = Fraction(1)
    weights[2] = Fraction(-15)
    weights[66] = Fraction(1, 3)
    tab = Table(Jsh, H, tuple(weights), Dden=3, name="Ex6.2 h=2")
    return System("G1_Ex62_shell", s, Jsh, Poly(s), Poly(s), [], [tab],
                  note="Example 6.2 shell level A=2,B=5,h=2,H=66; no intervals")


def fixture_F1():
    s = 3
    v, w, z = 0, 1, 2
    J0 = sum_sq_terms(s, [v, w], 1)
    J1 = Poly.sq(s, z, 1)
    l = one_vars_poly(s, [1, 2, 5], 0)
    Tl = (l * l - l) * Fraction(1, 2)
    Q = Tl.scale(Fraction(1, 4))
    parity = l.copy()
    G = J0 + J1.scale(Fraction(2, 3))
    tabs = [Table(J0, 1, (1, 1), Dden=1, name="h=1 shell cutoff1"),
            Table(J1, 2, (1, 1, 1), Dden=1, name="top ball cutoff2")]
    return System("G2_F1_theta", s, G, Q, parity, [], tabs, P_aux=Tl,
                  note="C10 F1 ordinary theta s=3 A=2,B=5,g=1,ell=5; Q=T_l/4, parity=l")


def fixture_F2():
    s = 8
    # vars: u,wL,zL,vw0,ww0,vw1,ww1,zw
    vL_vec = [2, 0, -1, 0, 0, 0, 0, 0]
    vL = one_vars_poly(s, vL_vec, 1)
    J0 = vL * vL + Poly.sq(s, 1, 1) + Poly.sq(s, 3, 1) + Poly.sq(s, 4, 1)
    J1 = Poly.sq(s, 5, 1) + Poly.sq(s, 6, 1)
    J2 = Poly.sq(s, 2, 1) + Poly.sq(s, 7, 1)
    lvec = [1, 1, 2, 0, 0, 0, 0, 0]
    l = one_vars_poly(s, lvec, 1)
    Tl = (l * l - l) * Fraction(1, 2)
    Q = Tl.scale(Fraction(1, 4))
    parity = l.copy()
    G = J0.scale(Fraction(2, 3)) + J1.scale(Fraction(1)) + J2.scale(Fraction(2))
    tabs = [Table(J0, 2, (1, 0, 1), Dden=1, name="level0"),
            Table(J1, 1, (1, 1), Dden=1, name="level1"),
            Table(J2, 0, (1,), Dden=1, name="top")]
    k_vec = [-3, -3, -6, 1, 2, 5, 10, 25]
    k_const = -3
    slot = Slot(k_vec, k_const, 0, None, A0=2, outer_sign=1, name="k>=0")
    return System("G3_F2_firstdiff", s, G, Q, parity, [slot], tabs, P_aux=Tl,
                  note="C10 F2 first-difference s=8 A=2,B=5,g=1,ell=5; interval k>=0")


def fixture_chain(blocks=3, symmetric=False, break_kind=None):
    """Equal-block chain group from Example 3.3 A=(0,1,4,9), b=(1,3,5).
    Each block b has variables (l,nu,k); interval 40*nu-2*k-1 in [0,10)."""
    t = blocks
    s = 3 * t
    A_pts = (0, 1, 4, 9)
    if symmetric:
        bsteps = tuple([1] * t)
        colcoeffs = tuple([1] * t)
        slopes = tuple([0] * t)
        offsets = tuple([-1] * t)
    else:
        bsteps = (1, 3, 5)[:t]
        # powers of Y=5 modulo phase denominator 16: 1,5,9
        colcoeffs = tuple(pow(5, h, 16) for h in range(t))
        slopes = tuple([0] * t)
        offsets = tuple([-1] * t)
    if break_kind == "Y_phase":
        bsteps = tuple([1] * t); colcoeffs = (1, 5, 9)[:t]
    elif break_kind == "branch_step":
        bsteps = (1, 3, 5)[:t]; colcoeffs = tuple([1] * t)
    elif break_kind == "offset":
        offsets = tuple([-1 + 2 * h for h in range(t)])
    elif break_kind == "column_G":
        colcoeffs = tuple([1] * t)
    G = Poly(s)
    Qnum = Poly(s)
    parity = Poly(s)
    slots = []
    K = 5
    Bbase = 5
    for b in range(t):
        il, inu, ik = 3 * b, 3 * b + 1, 3 * b + 2
        G = G + sum_sq_terms(s, [il, inu, ik], Fraction(1, 2))
        if break_kind == "column_G":
            G = G + sum_sq_terms(s, [il, inu, ik], Fraction(5 ** b - 1, 2))
        E = theta_E(s, il, inu, ik)
        qb = Poly.lin(s, il, 1).scale(bsteps[b]) + Poly.lin(s, ik, 1)
        Qnum = Qnum + E + qb.scale(colcoeffs[b])
        parity = parity + Poly.lin(s, il, 1) + Poly.lin(s, inu, 1)
        pvec = [0] * s
        pvec[inu] = 8 * K
        pvec[ik] = -2 * (Bbase ** (2 * slopes[b]))
        slots.append(Slot(pvec, offsets[b], 0, 10, A0=2, outer_sign=1,
                          name="chain%d" % b))
    Q = Qnum.scale(Fraction(1, 16))
    return System("G4_chain_%s%s" % ("sym" if symmetric else "genuine", ("_" + break_kind) if break_kind else ""),
                  s, G, Q, parity, slots, [], P_aux=Qnum,
                  note="Example 3.3 chain A=(0,1,4,9), b=(1,3,5), equal 3-var blocks, D=16")


def fixture_shell_specialization(ell=5):
    """Two-block h=1 shell tables T1=(1,1,0), T2=T1+ell*(0,-1,1).
    Both are exact solutions for A=2,B=5,h=1,H=2; congruent mod ell only."""
    s = 4
    J0 = sum_sq_terms(s, [0, 1], 1)
    J1 = sum_sq_terms(s, [2, 3], 1)
    G = (J0 + J1).scale(Fraction(1, 2))
    H = 2
    T1 = (Fraction(1), Fraction(1), Fraction(0))
    T2 = (Fraction(1), Fraction(1 - ell), Fraction(ell))
    tabs = [Table(J0, H, T1, Dden=1, name="block0 T1"),
            Table(J1, H, T2, Dden=1, name="block1 T2")]
    p0 = [1, 2, 0, 0]
    p1 = [0, 0, 1, 2]
    slots = [Slot(p0, 0, 0, 3, A0=2, outer_sign=1, name="b0"),
             Slot(p1, 0, 0, 3, A0=2, outer_sign=1, name="b1")]
    return System("G5_shell_aux", s, G, Poly(s), Poly(s), slots, tabs, P_aux=Poly(s),
                  note="genuine h=1 shell pairs T1,T2 congruent modulo ell=%d" % ell)


# ---------------------------------------------------------------------------
# Artificial symmetric controls and breakers
# ---------------------------------------------------------------------------

def sym_control(m=3, variant="sym"):
    s = m
    G = sum_sq_terms(s, range(s), Fraction(1, 2))
    Q = Poly(s)
    parity = Poly(s)
    slots = []
    for i in range(s):
        vec = [0] * s
        vec[i] = 1
        slots.append(Slot(vec, 0, 0, 2, A0=2, outer_sign=1, name="slot%d" % i))
    tabs = []
    if variant == "Y_phase":
        # distinct powers of Y=5 modulo 16 in linear phase
        cs = [1, 5, 9, 13, 1, 5][:m]
        for i in range(m):
            Q = Q + Poly.lin(s, i, Fraction(cs[i], 16))
    elif variant == "branch_linear_G":
        cs = [1, 2, 4, 8][:m]
        for i in range(m):
            G = G + Poly.lin(s, i, Fraction(cs[i], 1))
    elif variant == "branch_parity":
        parity = Poly.lin(s, 0, 1)
    elif variant == "offset_one":
        slots[2] = Slot(slots[2].p_vec, 0, 1, 3, A0=2, outer_sign=1, name="slot2")
    elif variant == "offset_all":
        for i in range(m):
            slots[i] = Slot(slots[i].p_vec, 0, i, i + 2, A0=2, outer_sign=1, name="slot%d" % i)
    elif variant == "sign_one":
        p = slots[2].p_vec
        slots[2] = Slot(p, 0, 0, 2, A0=2, outer_sign=-1, name="slot2")
    elif variant == "column_attrs":
        cols = [1, 5, 25, 125][:m]
        for i in range(m):
            sl = slots[i]
            slots[i] = Slot(sl.p_vec, 0, 0, 2, A0=2, outer_sign=1,
                            attrs=(("col", cols[i]),), name=sl.name)
    elif variant == "G_coeff":
        G = Poly(s)
        cols = [1, 5, 25, 125][:m]
        for i in range(m):
            G = G + Poly.sq(s, i, Fraction(cols[i], 2))
    elif variant == "shell_weight_one":
        for i in range(m):
            Ji = Poly.sq(s, i, 1)
            wts = (Fraction(1), Fraction(1), Fraction(1)) if i != 2 else (Fraction(1), Fraction(2), Fraction(1))
            tabs.append(Table(Ji, 2, wts, Dden=1, name="tab%d" % i))
    elif variant == "partial_sign_two":
        assert m == 4
        for i, sg in enumerate((1, 1, -1, -1)):
            sl = slots[i]
            slots[i] = Slot(sl.p_vec, 0, 0, 2, A0=2, outer_sign=sg, name=sl.name)
    elif variant != "sym":
        raise ValueError(variant)
    return System("C_%s_m%d" % (variant, m), s, G, Q, parity, slots, tabs)


def analyze_system(system, candidate_Us, ell=None, label="", verbose=True):
    t_start = time.perf_counter()
    autos, status = compute_automorphisms(system, candidate_Us, ell=ell)
    dt = time.perf_counter() - t_start
    d = system.d()
    H = induced_slot_group(autos, d)
    Hc = group_closure(H) if d > 0 else [()]
    closed = (H == Hc)
    if verbose:
        print("  %-34s ell=%-4s s=%d slots=%d tables=%d |amb|=%d aut=%d |H|=%-3d closed=%s %.3fs" %
              (label or system.name, str(ell), system.s, d, len(system.tables),
               len(candidate_Us), len(autos), len(H), closed, dt))
    return {"autos": autos, "H": H, "d": d, "status": status, "time": dt,
            "closed": closed, "label": label or system.name, "ell": ell}


def print_group_summary(res):
    H = res["H"]
    if res["d"] == 0:
        print("      slot group: trivial (no intervals); lattice automorphisms=%d" % len(res["autos"]))
    else:
        # describe cycle types of slot permutations
        from collections import Counter
        ct = Counter()
        for p in H:
            seen = [False] * len(p)
            cyc = []
            for i in range(len(p)):
                if not seen[i]:
                    j = i; l = 0
                    while not seen[j]:
                        seen[j] = True; j = p[j]; l += 1
                    cyc.append(l)
            ct[tuple(sorted(cyc))] += 1
        print("      slot group order %d, cycle types %s" % (len(H), dict(ct)))


def eval_assignment_surrogate(sys, scale_colors, assignment, box_limit=1):
    """Exact finite-support surrogate sum over all integer z in support of intervals.
    Support of [0,2) on each slot z_i is z_i in {0,1}.  Amplitude:
      prod_i 1/(1+x_i(z)^2) with x_i=(p_i(z)-e_{i,c})/sigma_{i,c}
      times 1/(1+G_rerun?) ; phase = e^{2 pi i Q(z)} in Q(i).
    This is an algebraic surrogate for the analytic Gaussian kernel; the
    equivariance/orbit algebra tested is identical.
    """
    s = sys.s
    ranges = []
    for sl in sys.slots:
        # integer z_i such that p_i(z) in [a,b); p=z_i here
        ranges.append(range(sl.a, sl.b))
    total = Qi(0, 0)
    for z in itertools.product(*ranges):
        amp = Fraction(1)
        for sl, c in zip(sys.slots, assignment):
            p = sum(sl.p_vec[i] * z[i] for i in range(s)) + sl.p_const
            sc = scale_colors[c]
            x = (p - sc["e"]) / sc["sigma"]
            amp *= Fraction(1, 1) / (1 + x * x)
            amp *= sc["sign"]
        # Gaussian-like rational factor symmetric under coordinate perms
        gval = Fraction(0)
        for i in range(s):
            gval += z[i] * z[i]
        amp *= Fraction(1, 1) / (1 + gval)
        ph = rational_phase_i(sys.Q, z)
        total = total + ph.scale(amp)
    return total


def summarize_tables_ex62(H=66):
    print("=" * 78)
    print("PART A. Exact shell tables, null relation and auxiliary-prime reductions")
    print("=" * 78)
    t0 = time.perf_counter()
    # h=1 A=2,B=5,H=2
    rows1 = shell_rows_h1(2, 2)
    print("  h=1 A=2,B=5,H=2 shell rows for residues mod 5:")
    for z, r in enumerate(rows1):
        print("    z=%d: %s" % (z, r))
    T1 = (Fraction(1), Fraction(1), Fraction(0))
    ok1 = all(sum(T1[j] * r[j] for j in range(3)) == 1 for r in rows1)
    relation = (0, -1, 1)
    okrel = all(sum(relation[j] * r[j] for j in range(3)) == 0 for r in rows1)
    print("    T1=(1,1,0) valid for all 5 labels: %s; null relation (0,-1,1): %s" % (ok1, okrel))
    check(ok1 and okrel, "h1 shell table / relation")
    ell0 = 5
    T2 = tuple(T1[j] + ell0 * relation[j] for j in range(3))
    ok2 = all(sum(T2[j] * r[j] for j in range(3)) == 1 for r in rows1)
    same_mod = all((T1[j] - T2[j]).denominator == 1 and (T1[j] - T2[j]).numerator % ell0 == 0
                   for j in range(3))
    print("    ell=%d: T2=T1+ell*(0,-1,1)=%s valid=%s, congruent mod ell=%s, T1!=T2=%s" %
          (ell0, tuple(str(x) for x in T2), ok2, same_mod, T1 != T2))
    check(ok2 and same_mod and T1 != T2, "h1 T2 valid congruent alternative")

    # h=2 Ex6.2
    rows2 = shell_rows_ex62(H)
    zero = (rows2[0][0], rows2[0][2], rows2[0][66])
    others = set((rows2[z][0], rows2[z][2], rows2[z][66]) for z in range(1, 25))
    w = {0: Fraction(1), 2: Fraction(-15), 66: Fraction(1, 3)}
    okex = all(sum(w.get(j, Fraction(0)) * rows2[z][j] for j in range(H + 1)) == 1
               for z in range(25))
    print("  Example 6.2 A=2,B=5,h=2,H=66: identity on 25 labels=%s; zero counts=%s; nonzero set=%s" %
          (okex, zero, others))
    check(okex and zero == (1, 0, 0) and others == {(0, 1, 48)}, "Ex6.2 counts")
    # integer null relation r=(0,2,-2,1,0,...)
    r = [0] * (H + 1)
    r[1], r[2], r[3] = 2, -2, 1
    okrel2 = all(sum(r[j] * rows2[z][j] for j in range(H + 1)) == 0 for z in range(25))
    print("  Example 6.2 null relation r=(0,2,-2,1,0,...) annihilates all 25 rows: %s" % okrel2)
    check(okrel2, "Ex6.2 null relation")
    T2e = [Fraction(0)] * (H + 1)
    for j in range(H + 1):
        T2e[j] = w.get(j, Fraction(0)) + ell0 * r[j]
    okex2 = all(sum(T2e[j] * rows2[z][j] for j in range(H + 1)) == 1 for z in range(25))
    same_mod2 = all((T2e[j] - w.get(j, Fraction(0))).denominator == 1 and
                    (T2e[j] - w.get(j, Fraction(0))).numerator % ell0 == 0 for j in range(H + 1))
    print("    alternative valid rational shell table T2e=T1+%d*r (ell=5): valid=%s, congruent mod5=%s, differs=%s" %
          (ell0, okex2, same_mod2, T2e != [w.get(j, Fraction(0)) for j in range(H + 1)]))
    check(okex2 and same_mod2, "Ex6.2 T2e valid congruent mod5")
    # cleared residues mod odd primes for Ex6.2 table D=3
    D = 3
    cleared = [int(D * w.get(j, Fraction(0))) for j in range(H + 1)]
    print("  Example 6.2 cleared weights D=3: nonzero entries (j,val)=",
          [(j, cleared[j]) for j in range(H + 1) if cleared[j]])
    nz_cleared = [x for x in cleared if x]
    for ell in [3, 5, 7, 11, 13, 17]:
        residues = [x % ell for x in nz_cleared]
        nz_res = sorted(set(x for x in residues if x != 0))
        print("    ell=%2d nonzero cleared weights mod ell=%s; distinct nonzero residues=%s; zero-reduced=%d/3" %
              (ell, residues, nz_res, sum(1 for x in residues if x == 0)))
    # differences gcd: no odd prime makes nonzero entries collide
    diffs = [abs(cleared[0] - cleared[66]), abs(cleared[2] - cleared[66]), abs(cleared[0] - cleared[2])]
    g = 0
    for x in diffs:
        g = math.gcd(g, x)
    print("    pairwise |cleared differences| = %s, gcd=%d -> no odd prime collision among nonzero weights" %
          (diffs, g))
    check(g == 2, "no odd-prime collision for Ex6.2 weights")
    print("  Part A time: %.4fs" % (time.perf_counter() - t0))


def part_b_genuine():
    print("\n" + "=" * 78)
    print("PART B. Genuine fixtures: exact automorphism groups")
    print("=" * 78)
    results = {}
    t0 = time.perf_counter()
    # G1 Ex6.2 shell
    sys1 = fixture_ex62_shell()
    U1 = full_signed_perms(4)
    r1 = analyze_system(sys1, U1, label="G1_Ex62_shell")
    print_group_summary(r1)
    check(len(r1["autos"]) == 384, "G1 Ex6.2 shell aut=384")
    results["G1"] = r1
    # integral isometry cross-check
    t_iso = time.perf_counter()
    iso, st = integral_isometries_of_G(sys1.G)
    print("    integral Aut(G) via LDL enumeration: count=%s status=%s time=%.3fs" %
          (len(iso) if iso is not None else None, st, time.perf_counter() - t_iso))
    check(iso is not None and len(iso) == 384, "G1 integral Aut(I4)=384")

    # G2 F1
    sys2 = fixture_F1()
    U2 = full_signed_perms(3)
    r2 = analyze_system(sys2, U2, label="G2_F1_theta")
    print_group_summary(r2)
    results["G2"] = r2
    # cross-check integral isometry of G2
    iso2, st2 = integral_isometries_of_G(sys2.G)
    print("    integral Aut(G) count=%s status=%s" % (len(iso2) if iso2 is not None else None, st2))

    # G3 F2
    sys3 = fixture_F2()
    t_iso3 = time.perf_counter()
    iso3, st3 = integral_isometries_of_G(sys3.G, max_count=50000)
    print("    G3 integral Aut(G) via LDL: count=%s status=%s time=%.3fs" %
          (len(iso3) if iso3 is not None else None, st3, time.perf_counter() - t_iso3))
    if iso3 is not None and len(iso3) <= 50000:
        U3 = iso3
        r3 = analyze_system(sys3, U3, label="G3_F2_firstdiff(full Aut(G))")
        print_group_summary(r3)
        results["G3"] = r3
        print("    G3 total time including integral Aut(G): %.3fs" %
              (time.perf_counter() - t_iso3))
        check(len(r3["autos"]) == 1, "G3 F2 full-data aut=1")
    else:
        print("    G3 full Aut(G) too large/unavailable")
        r3 = None
        results["G3"] = {"H": [()], "d": 1, "autos": [], "time": 0, "closed": True, "label": "G3"}
        check(False, "G3 full Aut enumeration unavailable")

    # G4 chain genuine & symmetric
    blocks = [(0, 1, 2), (3, 4, 5), (6, 7, 8)]
    Uchain = block_perms_and_signs(blocks, 9, allow_block_sign=True)
    print("  chain ambient block group |Gamma|=S3 blocks x block signs = %d" % len(Uchain))
    for kind, sym in [("genuine", False), ("sym", True)]:
        sysc = fixture_chain(3, symmetric=sym)
        rc = analyze_system(sysc, Uchain, label="G4_chain_%s" % kind)
        print_group_summary(rc)
        results["G4_" + kind] = rc
    check(len(results["G4_genuine"]["H"]) == 1, "G4 genuine chain induced slot group trivial")
    check(len(results["G4_sym"]["H"]) == 6, "G4 symmetric chain S3")
    # chain breaker controls
    for bk in ["Y_phase", "branch_step", "offset", "column_G"]:
        sysb = fixture_chain(3, symmetric=False, break_kind=bk)
        rb = analyze_system(sysb, Uchain, label="G4_break_%s" % bk)
        results["G4_break_" + bk] = rb
    print("  (chain breaker groups) " + ", ".join(
        "%s:|H|=%d" % (k.replace("G4_break_", ""), len(results[k]["H"]))
        for k in ["G4_break_Y_phase", "G4_break_branch_step", "G4_break_offset", "G4_break_column_G"]))

    # G5 shell auxiliary specialization
    sys5 = fixture_shell_specialization(ell=5)
    U5 = full_signed_perms(4)
    r5pre = analyze_system(sys5, U5, label="G5_shell_aux")
    print_group_summary(r5pre)
    r5ell5 = analyze_system(sys5, U5, ell=5, label="G5_shell_aux")
    print_group_summary(r5ell5)
    r5ell7 = analyze_system(sys5, U5, ell=7, label="G5_shell_aux")
    print_group_summary(r5ell7)
    results["G5_pre"] = r5pre
    results["G5_ell5"] = r5ell5
    results["G5_ell7"] = r5ell7
    # F1 auxiliary specialization at ell=5,7
    for ell in [5, 7, 13]:
        ra = analyze_system(sys2, U2, ell=ell, label="G2_F1_theta_aux")
        results["G2_ell%d" % ell] = ra
    # Control: Gaussian drop at auxiliary prime exact sum (8.3)
    sys_g = sym_control(3, "G_coeff")
    Ug = full_signed_perms(3)
    rg_pre = analyze_system(sys_g, Ug, label="C_G_coeff")
    rg_aux = analyze_system(sys_g, Ug, ell=5, label="C_G_coeff_aux")
    print_group_summary(rg_aux)
    print("    Gaussian-drop control: pre-spec aut=%d, aux ell=5 aut=%d (interval/phase/tables symmetric)" %
          (len(rg_pre["autos"]), len(rg_aux["autos"])))
    results["C_G_coeff_pre"] = rg_pre
    results["C_G_coeff_aux5"] = rg_aux
    check(len(rg_pre["autos"]) == 1 and len(rg_aux["autos"]) == 6,
          "Gaussian drop enlarges auxiliary group to S3")
    print("  Part B time: %.4fs" % (time.perf_counter() - t0))
    return results, {"U2": U2, "U5": U5, "Uchain": Uchain}


def part_c_controls():
    print("\n" + "=" * 78)
    print("PART C. Artificial symmetric controls and symmetry breakers")
    print("=" * 78)
    results = {}
    t0 = time.perf_counter()
    # symmetric m=3, m=4
    for m in [2, 3, 4]:
        sys = sym_control(m, "sym")
        U = full_signed_perms(m)
        r = analyze_system(sys, U, label="C_sym_m%d" % m)
        print_group_summary(r)
        results["sym_m%d" % m] = r
    variants = ["Y_phase", "branch_linear_G", "branch_parity", "offset_one",
                "offset_all", "sign_one", "column_attrs", "G_coeff",
                "shell_weight_one"]
    for var in variants:
        sys = sym_control(3, var)
        U = full_signed_perms(3)
        r = analyze_system(sys, U, label="C_%s" % var)
        print_group_summary(r)
        results[var] = r
    sys = sym_control(4, "partial_sign_two")
    r = analyze_system(sys, full_signed_perms(4), label="C_partial_sign_two_m4")
    print_group_summary(r)
    results["partial_sign_two_m4"] = r
    # Breaker orbit-count summary at q=3 colours per slot
    print("  Breaker effect on scale-assignment orbits (q=3 colours per slot, d=3):")
    print("    %-22s %-6s %-10s %-10s %-8s" % ("control", "|H|", "q^d", "orbits", "factor"))
    order = [("sym", results["sym_m3"]), ("Y_phase", results["Y_phase"]),
             ("branch_linear_G", results["branch_linear_G"]),
             ("branch_parity", results["branch_parity"]),
             ("offset_one", results["offset_one"]), ("offset_all", results["offset_all"]),
             ("sign_one", results["sign_one"]), ("column_attrs", results["column_attrs"]),
             ("G_coeff", results["G_coeff"]), ("shell_weight_one", results["shell_weight_one"])]
    for nm, rr in order:
        G = group_closure(rr["H"])
        od = orbit_data(G, [3, 3, 3])
        nd = 3 ** 3
        print("    %-22s %-6d %-10d %-10d %-8.4f" %
              (nm, len(G), nd, od["count"], nd / od["count"]))
        check(od["count"] == burnside_count(G, [3, 3, 3]), "breaker orbit " + nm)
    G4 = group_closure(results["partial_sign_two_m4"]["H"])
    od4 = orbit_data(G4, [3, 3, 3, 3])
    print("    %-22s %-6d %-10d %-10d %-8.4f" %
          ("partial_sign_two_m4", len(G4), 3 ** 4, od4["count"], 3 ** 4 / od4["count"]))
    print("  Part C time: %.4fs" % (time.perf_counter() - t0))
    return results


def part_d_orbits(genuine_results, control_results):
    print("\n" + "=" * 78)
    print("PART D. Orbit enumeration, histograms, canonicalisation, representative evaluation")
    print("=" * 78)
    t0 = time.perf_counter()
    # Symmetric class histograms
    print("  Symmetric class of m identical intervals, q=J scale colours:")
    print("    %-3s %-3s %-12s %-12s %-10s %-10s %-8s %-8s" %
          ("J", "m", "J^m", "C(J+m-1,m)", "reduction", "enumerated", "Burnside", "sum_sizes"))
    total_rows = 0
    t_orbit_enum = 0.0
    t_canon = 0.0
    for (J, m) in [(2, 2), (3, 2), (4, 2), (5, 3), (2, 3), (3, 3), (4, 3), (2, 4), (3, 4), (2, 5), (3, 5), (4, 4)]:
        q_list = [J] * m
        G = list(itertools.permutations(range(m)))
        # enumerate only small; for larger use Burnside
        if J ** m <= 5000:
            ta = time.perf_counter()
            od = orbit_data(G, q_list)
            t_orbit_enum += time.perf_counter() - ta
            enum_count = od["count"]
            sum_sizes = sum(o["size"] for o in od["orbits"])
            ta = time.perf_counter()
            # canonicalization check
            can_ok = all(o["rep"] == min(o["members"]) for o in od["orbits"])
            mult_ok = True
            for o in od["orbits"]:
                counts = {}
                for x in o["rep"]:
                    counts[x] = counts.get(x, 0) + 1
                mult = math.factorial(m)
                for c in counts.values():
                    mult //= math.factorial(c)
                if mult != o["size"]:
                    mult_ok = False
            t_canon += time.perf_counter() - ta
            check(can_ok and mult_ok and sum_sizes == J ** m, "orbit canonical/multiplicity")
        else:
            enum_count = None
            sum_sizes = None
        bs = burnside_count(G, q_list)
        hist = math.comb(J + m - 1, m)
        check(bs == hist, "Burnside == stars-and-bars J=%d m=%d" % (J, m))
        if enum_count is not None:
            check(enum_count == hist, "enumerated orbits == stars-and-bars")
        red = Fraction(J ** m, hist)
        print("    %-3d %-3d %-12d %-12d %-10s %-10s %-8d %-8s" %
              (J, m, J ** m, hist, "%.4f" % float(red), str(enum_count), bs, str(sum_sizes)))
        total_rows += 1
    # Full Sec. 9.2 colours q=1+2J
    print("  Full windows Sec. 9.2 colours q=1+2J (coarse + 2J endpoint/scale choices):")
    for (J, m) in [(2, 3), (2, 4), (3, 3)]:
        q = 1 + 2 * J
        naive = q ** m
        hist = math.comb(q + m - 1, m)
        print("    J=%d q=%d m=%d: q^m=%d hist=%d reduction=%.4f" %
              (J, q, m, naive, hist, naive / hist))
        check(hist < naive, "full color histogram reduction")

    # Action examples for different groups
    print("  Orbit counts for q=3 colours under subgroup actions:")
    examples = [
        ("S3 on 3 slots", 3, list(itertools.permutations(range(3)))),
        ("S2(on 2)+id on 3 slots", 3, [(0, 1, 2), (1, 0, 2)]),
        ("S2 x S2 on 4 slots", 4, [(0, 1, 2, 3), (1, 0, 2, 3), (0, 1, 3, 2), (1, 0, 3, 2)]),
        ("identity on 3 slots", 3, [(0, 1, 2)]),
        ("S4 on 4 slots", 4, list(itertools.permutations(range(4)))),
    ]
    for name, d, H in examples:
        G = group_closure(H)
        q = 3
        bs = burnside_count(G, [q] * d)
        od = orbit_data(G, [q] * d)
        print("    %-26s |H|=%-3d q^d=%-4d orbits=%-4d (Burnside %d) sizes=%s" %
              (name, len(G), q ** d, od["count"], bs,
               sorted(set(o["size"] for o in od["orbits"]))))
        check(od["count"] == bs and sum(o["size"] for o in od["orbits"]) == q ** d,
              "subgroup orbit count")

    # Genuine vs symmetric chain orbit counts for J_sub=6 (slot L=10,A0=2 -> full J=6)
    print("  Induced genuine/control groups on actual small J values:")
    # chain slots q=6 (J=ceil log2(2*2*10)=6), use scale choices subset of size J
    chain_cases = [
        ("G4_chain_genuine", genuine_results["G4_genuine"], 6),
        ("G4_chain_sym", genuine_results["G4_sym"], 6),
        ("G5_pre", genuine_results["G5_pre"], 4),
        ("G5_ell5", genuine_results["G5_ell5"], 4),
        ("G5_ell7", genuine_results["G5_ell7"], 4),
    ]
    for label, res, q in chain_cases:
        d = res["d"]
        H = res["H"] if res["H"] else [()]
        G = group_closure(H) if d > 0 else [()]
        if d == 0:
            continue
        q_list = [q] * d
        bs = burnside_count(G, q_list)
        if q ** d <= 5000:
            od = orbit_data(G, q_list)
            enumc = od["count"]
            check(enumc == bs, "induced group orbit count " + label)
        else:
            enumc = None
        print("    %-18s d=%d |H|=%d q=%d: q^d=%d orbits=%d factor=%.4f enum=%s" %
              (label, d, len(G), q, q ** d, bs, (q ** d) / bs, str(enumc)))

    # Exact representative equality / orbit-weighted sum check m=3,J=3
    print("  Exact surrogate finite-sum orbit test (m=3, q=3, support {0,1}^3, phase in Q(i)):")
    sys_eval, scale_colors = make_exact_eval_system(3, 3)
    G3 = list(itertools.permutations(range(3)))
    od = orbit_data(G3, [3, 3, 3])
    vals = {}
    t_rep_eval = time.perf_counter()
    for a in itertools.product(range(3), repeat=3):
        vals[a] = eval_assignment_surrogate(sys_eval, scale_colors, a)
        # each individual term is nonzero complex rational
    t_full_eval = time.perf_counter() - t_rep_eval
    t_rep_eval = 0.0
    ta = time.perf_counter()
    for o in od["orbits"]:
        _ = eval_assignment_surrogate(sys_eval, scale_colors, o["rep"])
    t_rep_eval = time.perf_counter() - ta
    print("    measured eval all 27 assignments=%.5fs; representative-only 10 reps=%.5fs (ratio %.2f)" %
          (t_full_eval, t_rep_eval, t_full_eval / max(t_rep_eval, 1e-12)))
    orbit_equal = True
    for o in od["orbits"]:
        v0 = vals[o["rep"]]
        for b in o["members"]:
            if vals[b] != v0:
                orbit_equal = False
    full_sum = Qi(0, 0)
    for a, v in vals.items():
        full_sum = full_sum + v
    orbit_sum = Qi(0, 0)
    for o in od["orbits"]:
        orbit_sum = orbit_sum + vals[o["rep"]].scale(o["size"])
    print("    27 assignments, %d orbits; values equal within every orbit=%s" %
          (od["count"], orbit_equal))
    print("    full sum = %s" % full_sum)
    print("    orbit-weighted representative sum = %s" % orbit_sum)
    check(orbit_equal, "representative evaluation equal within orbits")
    check(full_sum == orbit_sum, "orbit-weighted sum equals full sum")
    # representative canonicalisation sample
    reps = sorted(set(o["rep"] for o in od["orbits"]))
    print("    canonical reps (%d): %s" % (len(reps), reps))
    print("    orbit sizes for m=3,q=3: %s (multiplicity = |orbit|)" %
          sorted(o["size"] for o in od["orbits"]))
    check(reps == sorted(o["rep"] for o in od["orbits"]), "unique canonical reps")
    print("  measured Part D sub-costs: orbit_enum=%.5fs canonical+multiplicity=%.5fs exact-eval all=%.5fs reps=%.5fs" %
          (t_orbit_enum, t_canon, t_full_eval, t_rep_eval))
    print("  Part D time: %.4fs" % (time.perf_counter() - t0))


def part_e_cost(genuine_results=None):
    print("\n" + "=" * 78)
    print("PART E. Cost accounting and runtime summary")
    print("=" * 78)
    # explicit micro-cost measurements
    print("  Explicit measured toy stage costs:")
    tp = time.perf_counter()
    _ = shell_rows_ex62(66)
    _ = shell_rows_h1(2, 2)
    sys_pre, _ = (fixture_ex62_shell(), None)
    _ = make_color_specs(0, 2, 2)
    t_pre = time.perf_counter() - tp
    print("    preprocessing (shell tables + slot colour specs): %.5fs" % t_pre)
    t_disc = []
    for m in [3, 4]:
        U = full_signed_perms(m)
        ta = time.perf_counter()
        analyze_system(sym_control(m, "sym"), U, label="cost_sym_m%d" % m, verbose=False)
        t_disc.append((m, len(U), time.perf_counter() - ta))
    for m, nU, dt in t_disc:
        print("    automorphism discovery sym_m%d: %d ambient maps checked, %.5fs" % (m, nU, dt))
    # orbit enum + canonicalisation benchmark m=4,q=4
    ta = time.perf_counter()
    od4 = orbit_data(list(itertools.permutations(range(4))), [4, 4, 4, 4])
    t_enum = time.perf_counter() - ta
    ta = time.perf_counter()
    for o in od4["orbits"]:
        _ = min(o["members"])
        counts = {}
        for x in o["rep"]:
            counts[x] = counts.get(x, 0) + 1
        mult = math.factorial(4)
        for c in counts.values():
            mult //= math.factorial(c)
        _ = mult
    t_can = time.perf_counter() - ta
    print("    orbit enumeration m=4,q=4: %d assignments -> %d orbits, %.5fs" %
          (4 ** 4, od4["count"], t_enum))
    print("    canonicalisation/multiplicity m=4,q=4: %d orbits, %.5fs" %
          (od4["count"], t_can))
    ta = time.perf_counter()
    _ = eval_assignment_surrogate(*make_exact_eval_system(3, 3), (0, 0, 0))
    t_eval = time.perf_counter() - ta
    print("    one exact surrogate representative evaluation (m=3): %.5fs" % t_eval)
    if genuine_results:
        for key in ["G5_pre", "G5_ell5", "G5_ell7"]:
            rr = genuine_results[key]
            print("    G5 auxiliary specialization %-6s: aut=%d, |H|=%d, discovery=%.4fs" %
                  (key, len(rr["autos"]), len(rr["H"]), rr["time"]))
    # cost table for histogram reduction vs naive J^m
    print("  Naive scale assignments J^m vs orbit histogram C(J+m-1,m):")
    for (J, m) in [(4, 3), (8, 3), (8, 4), (16, 4), (32, 4), (8, 8), (16, 8)]:
        naive = J ** m
        hist = math.comb(J + m - 1, m)
        print("    J=%-3d m=%-2d J^m=%-18d hist=%-18d log2 ratio=%.2f" %
              (J, m, naive, hist, math.log2(naive / hist)))
    print("  Asymptotic context (toy arithmetic only, not a claim):")
    print("    For bounded orbit size B, #orbits >= q^m/B so log2 saving <= log2 B.")
    print("    For full S_m and J~X_n, m~d: log2 C(J+m-1,m) = m log2(e(1+J/m)) - O(log m)")
    print("      = O(d log log n) = o(X_n) because log2 J ~ (1/2)log2 n and")
    print("      log2 d ~ (1/2)log2 n - O(log log n); this is conditional on genuine S_m.")
    print("  Measured total runtime so far: %.4fs" % (time.perf_counter() - T0))


def main():
    summarize_tables_ex62()
    genuine, cand = part_b_genuine()
    controls = part_c_controls()
    part_d_orbits(genuine, controls)
    part_e_cost(genuine)
    print("\n" + "=" * 78)
    print("SUMMARY: assertions=%d failed=%d runtime=%.4fs" %
          (ASSERTIONS, FAILED, time.perf_counter() - T0))
    print("=" * 78)
    if FAILED:
        sys.exit(1)


if __name__ == "__main__":
    main()
