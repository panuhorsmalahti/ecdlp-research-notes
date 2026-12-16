"""Prototype for the C10 weighted first-moment (linear amplitude) evaluator.

Stdlib only; deterministic; exact rational/Gaussian/cyclotomic arithmetic.

Contents
--------
1. Exact Gaussian-rational arithmetic and multivariate polynomial integration.
2. Exact augmented face-moment recurrence for
       I_j(F) = int_{[0,1]^l} p_F(x)^j / j! dx
       J_j(F) = int_{[0,1]^l} r_F(x) p_F(x)^j / j! dx,
   r_F affine, compared with direct integration and with the derivative of
   exact unweighted moments under p -> p + lambda r (dual numbers).
3. Scaled denominator checks: U = lcm(1..2N+1), U' = lcm(1..2N+2),
   ratio in {1,2}, equality iff N+1 is a power of two; final weighted
   denominator divides U'^s S^(N+1) N!.
4. Exact cyclotomic Fourier inversion of the weighted auxiliary-prime box
   sum, analytic t=0 term, conjugate paired frequencies, negative controls.
5. Prime-field digit-box / CRT pipeline: weighted box sums via Fourier
   inversion modulo auxiliary primes, CRT recovery of the exact lifted
   integers Z, Z_S, recovery H(M), S(M) mod q and the C10-5 first-moment
   logarithm formula, with nonmember and proper-subgroup controls.
6. Direct C10-5 formula audit in F_5, F_7, F_16, F_25.
7. Overhead / error-margin accounting and row-count measurements.

No complexity/ECDLP claims are made by this script.
"""

from __future__ import annotations

import sys
import time
from fractions import Fraction
from itertools import product
from math import factorial, gcd, lcm, log2, ceil

# ===========================================================================
# 1. Exact Gaussian rationals G = Q(i)
# ===========================================================================

class G:
    """Exact Gaussian rational a + b i."""

    __slots__ = ("re", "im")

    def __init__(self, re=0, im=0):
        self.re = re if isinstance(re, Fraction) else Fraction(re)
        self.im = im if isinstance(im, Fraction) else Fraction(im)

    @staticmethod
    def wrap(x):
        if isinstance(x, G):
            return x
        if isinstance(x, (int, Fraction)):
            return G(x, 0)
        raise TypeError(f"cannot convert {type(x)!r} to G")

    def __add__(self, other):
        o = G.wrap(other)
        return G(self.re + o.re, self.im + o.im)

    __radd__ = __add__

    def __sub__(self, other):
        o = G.wrap(other)
        return G(self.re - o.re, self.im - o.im)

    def __rsub__(self, other):
        o = G.wrap(other)
        return G(o.re - self.re, o.im - self.im)

    def __neg__(self):
        return G(-self.re, -self.im)

    def __mul__(self, other):
        o = G.wrap(other)
        return G(self.re * o.re - self.im * o.im,
                 self.re * o.im + self.im * o.re)

    __rmul__ = __mul__

    def __truediv__(self, other):
        o = G.wrap(other)
        den = o.re * o.re + o.im * o.im
        if den == 0:
            raise ZeroDivisionError("division by zero in Q(i)")
        return G((self.re * o.re + self.im * o.im) / den,
                 (self.im * o.re - self.re * o.im) / den)

    def __rtruediv__(self, other):
        return G.wrap(other) / self

    def __pow__(self, n):
        if not isinstance(n, int) or n < 0:
            raise ValueError("G power needs nonnegative integer")
        result = G(1, 0)
        base = self
        while n:
            if n & 1:
                result = result * base
            base = base * base
            n >>= 1
        return result

    def is_zero(self):
        return self.re == 0 and self.im == 0

    def __bool__(self):
        return not self.is_zero()

    def __eq__(self, other):
        if isinstance(other, G):
            return self.re == other.re and self.im == other.im
        if isinstance(other, (int, Fraction)):
            return self.re == other and self.im == 0
        return NotImplemented

    def __hash__(self):
        return hash((self.re, self.im))

    def __repr__(self):
        return f"G({self.re},{self.im})"


ZERO_G = G(0, 0)
ONE_G = G(1, 0)


class D:
    """Dual numbers v + eps*d over Q(i), eps^2 = 0 (derivative wrt lambda)."""

    __slots__ = ("v", "d")

    def __init__(self, v, d=0):
        self.v = v if isinstance(v, G) else G(v)
        self.d = d if isinstance(d, G) else G(d)

    @staticmethod
    def wrap(x):
        if isinstance(x, D):
            return x
        if isinstance(x, G):
            return D(x, ZERO_G)
        if isinstance(x, (int, Fraction)):
            return D(G(x), ZERO_G)
        raise TypeError(f"cannot convert {type(x)!r} to D")

    def __add__(self, other):
        o = D.wrap(other)
        return D(self.v + o.v, self.d + o.d)

    __radd__ = __add__

    def __sub__(self, other):
        o = D.wrap(other)
        return D(self.v - o.v, self.d - o.d)

    def __rsub__(self, other):
        o = D.wrap(other)
        return D(o.v - self.v, o.d - self.d)

    def __neg__(self):
        return D(-self.v, -self.d)

    def __mul__(self, other):
        o = D.wrap(other)
        return D(self.v * o.v, self.d * o.v + self.v * o.d)

    __rmul__ = __mul__

    def __truediv__(self, other):
        o = D.wrap(other)
        # (v + eps d) / (w + eps e)
        w2 = o.v * o.v
        return D(self.v / o.v,
                 (self.d * o.v - self.v * o.d) / w2)

    def __rtruediv__(self, other):
        return D.wrap(other) / self

    def __pow__(self, n):
        if not isinstance(n, int) or n < 0:
            raise ValueError("D power needs nonnegative integer")
        result = D(G(1), ZERO_G)
        base = self
        while n:
            if n & 1:
                result = result * base
            base = base * base
            n >>= 1
        return result

    def is_zero(self):
        return self.v.is_zero() and self.d.is_zero()

    def __eq__(self, other):
        if isinstance(other, D):
            return self.v == other.v and self.d == other.d
        if isinstance(other, (int, Fraction, G)):
            return self.v == other and self.d.is_zero()
        return NotImplemented

    def __repr__(self):
        return f"D({self.v!r},{self.d!r})"


ZERO_D = D(ZERO_G, ZERO_G)


# ===========================================================================
# 2. Direct exact polynomial integration on the unit cube
# ===========================================================================

def poly_clean(p):
    return {e: c for e, c in p.items() if not c.is_zero()}


def poly_add(p, q, scale=ONE_G):
    out = dict(p)
    sc = G.wrap(scale)
    for e, c in q.items():
        v = out.get(e, ZERO_G) + sc * c
        if v.is_zero():
            out.pop(e, None)
        else:
            out[e] = v
    return out


def poly_mul(p, q):
    out = {}
    for e1, c1 in p.items():
        for e2, c2 in q.items():
            e = tuple(a + b for a, b in zip(e1, e2))
            v = out.get(e, ZERO_G) + c1 * c2
            if v.is_zero():
                out.pop(e, None)
            else:
                out[e] = v
    return out


def poly_pow(p, n):
    s = len(next(iter(p))) if p else 0
    result = {(0,) * s: ONE_G}
    base = dict(p)
    while n:
        if n & 1:
            result = poly_mul(result, base)
        base = poly_mul(base, base)
        n >>= 1
    return result


def affine_poly(r0, rvec, s):
    r0 = G.wrap(r0)
    p = {}
    if not r0.is_zero():
        p[(0,) * s] = r0
    for i, ri in enumerate(rvec):
        ri = G.wrap(ri)
        if not ri.is_zero():
            e = [0] * s
            e[i] = 1
            p[tuple(e)] = ri
    return p


def quad_poly(A, b, c, s):
    """p(x) = x^T A x + b^T x + c for symmetric A (bilinear, no conj)."""
    p = {}
    c = G.wrap(c)
    if not c.is_zero():
        p[(0,) * s] = c
    for i in range(s):
        bi = G.wrap(b[i])
        if not bi.is_zero():
            e = [0] * s
            e[i] = 1
            p[tuple(e)] = p.get(tuple(e), ZERO_G) + bi
        aii = G.wrap(A[i][i])
        if not aii.is_zero():
            e = [0] * s
            e[i] = 2
            p[tuple(e)] = p.get(tuple(e), ZERO_G) + aii
        for j in range(i + 1, s):
            aij = G.wrap(A[i][j])
            if not aij.is_zero():
                e = [0] * s
                e[i] = 1
                e[j] = 1
                p[tuple(e)] = p.get(tuple(e), ZERO_G) + 2 * aij
    return poly_clean(p)


def integrate_poly_unit(p, s):
    total = ZERO_G
    for e, c in p.items():
        denom = 1
        for d in e:
            denom *= d + 1
        total = total + c / denom
    return total


def direct_I(s, A, b, c, j):
    p = quad_poly(A, b, c, s)
    if j == 0:
        return ONE_G
    pj = poly_pow(p, j)
    return integrate_poly_unit(pj, s) / factorial(j)


def direct_J(s, A, b, c, r0, rvec, j):
    p = quad_poly(A, b, c, s)
    w = affine_poly(r0, rvec, s)
    if j == 0:
        return integrate_poly_unit(w, s)
    pj = poly_pow(p, j)
    wj = poly_mul(w, pj)
    return integrate_poly_unit(wj, s) / factorial(j)


# ===========================================================================
# 3. Generic exact linear algebra and face recurrences over G (and D)
# ===========================================================================

def rref_solve(M, rhs, zero):
    """Solve M x = rhs over a field/ring with exact division.

    Returns one solution (free variables set to zero) or None if inconsistent.
    """
    n = len(M)
    m = len(M[0]) if n else 0
    aug = [list(M[i]) + [rhs[i]] for i in range(n)]
    piv_cols = []
    row = 0
    for col in range(m):
        piv = None
        for r in range(row, n):
            if not aug[r][col].is_zero():
                piv = r
                break
        if piv is None:
            continue
        aug[row], aug[piv] = aug[piv], aug[row]
        pv = aug[row][col]
        for j in range(col, m + 1):
            aug[row][j] = aug[row][j] / pv
        for r in range(n):
            if r != row and not aug[r][col].is_zero():
                fac = aug[r][col]
                for j in range(col, m + 1):
                    aug[r][j] = aug[r][j] - fac * aug[row][j]
        piv_cols.append(col)
        row += 1
        if row == n:
            break
    for r in range(row, n):
        if all(aug[r][c].is_zero() for c in range(m)) and not aug[r][m].is_zero():
            return None
    x = [zero for _ in range(m)]
    for r, col in enumerate(piv_cols):
        x[col] = aug[r][m]
    return x


def nullspace_basis(M, zero):
    """Basis of the right nullspace of square matrix M over a field."""
    n = len(M)
    m = len(M[0]) if n else 0
    aug = [list(M[i]) for i in range(n)]
    piv_cols = []
    row = 0
    for col in range(m):
        piv = None
        for r in range(row, n):
            if not aug[r][col].is_zero():
                piv = r
                break
        if piv is None:
            continue
        aug[row], aug[piv] = aug[piv], aug[row]
        pv = aug[row][col]
        for j in range(col, m):
            aug[row][j] = aug[row][j] / pv
        for r in range(n):
            if r != row and not aug[r][col].is_zero():
                fac = aug[r][col]
                for j in range(col, m):
                    aug[r][j] = aug[r][j] - fac * aug[row][j]
        piv_cols.append(col)
        row += 1
        if row == n:
            break
    free_cols = [c for c in range(m) if c not in piv_cols]
    basis = []
    for fc in free_cols:
        v = [zero for _ in range(m)]
        v[fc] = M[0][0] * 0 + 1  # field one in the same ring
        for r, pc in enumerate(piv_cols):
            v[pc] = -aug[r][fc]
        basis.append(v)
    return basis


def face_data(A, b, c, r0, rvec, face):
    """Restrict p and affine weight r to a face (free entries are -1)."""
    s = len(face)
    free = [i for i, side in enumerate(face) if side == -1]
    fixed = [(i, side) for i, side in enumerate(face) if side != -1]
    zero = A[0][0] * 0
    if not free:
        # constant value and weight at the vertex
        val = c
        for i, side in fixed:
            val = val + b[i] * side
            for j, side2 in fixed:
                val = val + A[i][j] * (side * side2)
        wval = r0
        for i, side in fixed:
            wval = wval + rvec[i] * side
        return [], [], val, wval, []
    AF = [[A[i][j] for j in free] for i in free]
    bF = []
    for i in free:
        bi = b[i]
        for j, side in fixed:
            bi = bi + 2 * A[i][j] * side
        bF.append(bi)
    cF = c
    for i, side in fixed:
        cF = cF + b[i] * side
        for j, side2 in fixed:
            cF = cF + A[i][j] * (side * side2)
    r0F = r0
    for i, side in fixed:
        r0F = r0F + rvec[i] * side
    rvecF = [rvec[i] for i in free]
    return free, AF, bF, cF, r0F, rvecF


def unweighted_moments(s, A, b, c, N, zero, stats=None):
    """Exact unweighted face moments I_0..I_N at the root face.

    Works over G or D coefficient rings.  Standard order limit
    K_l = N + s - l on faces of dimension l.
    """
    if stats is not None:
        for k in ("faces", "rows_I_standard", "child_terms", "divs_image"):
            stats.setdefault(k, 0)
    cache = {}

    def rec(face):
        if face in cache:
            return cache[face]
        l = sum(1 for x in face if x == -1)
        K = N + s - l
        if l == 0:
            _, _, val, _, _ = face_data(A, b, c, zero, [zero] * s, face)
            rows = []
            cur = zero * 0 + 1
            for j in range(K + 1):
                if j == 0:
                    cur = zero * 0 + 1
                else:
                    cur = cur * val / j
                rows.append(cur)
            cache[face] = rows
            if stats is not None:
                stats["faces"] += 1
                stats["rows_I_standard"] += K + 1
            return rows
        _, AF, bF, cF, _, _ = face_data(A, b, c, zero, [zero] * s, face)
        # children, one per free coordinate and side
        children = {}
        free_coords = [i for i, x in enumerate(face) if x == -1]
        for i in free_coords:
            for side in (0, 1):
                child_face = face[:i] + (side,) + face[i + 1:]
                children[(i, side)] = rec(child_face)
        # solve 2 A z = b
        twoA = [[AF[i][j] * 2 for j in range(l)] for i in range(l)]
        zsol = rref_solve(twoA, bF, zero)
        rows = [zero] * (K + 1)
        if zsol is not None:
            fcoef = cF * 2
            for i in range(l):
                fcoef = fcoef - zsol[i] * bF[i]
            for j in range(K + 1):
                acc = zero * 0
                for i in free_coords:
                    pos = children[(i, 1)][j]
                    neg = children[(i, 0)][j]
                    idx = free_coords.index(i)
                    acc = acc + pos + zsol[idx] * (pos - neg)
                    if stats is not None:
                        stats["child_terms"] += 2
                if j > 0:
                    acc = acc + fcoef * rows[j - 1]
                rows[j] = acc / (l + 2 * j)
                if stats is not None:
                    stats["divs_image"] += 1
        else:
            # kernel branch: find v with A v = 0, b^T v = 1
            basis = nullspace_basis(AF, zero)
            v = None
            for cand in basis:
                dot = zero * 0
                for i in range(l):
                    dot = dot + bF[i] * cand[i]
                if not dot.is_zero():
                    v = [cand[i] / dot for i in range(l)]
                    break
            if v is None:
                raise ArithmeticError("neither image nor kernel branch available")
            for j in range(K + 1):
                acc = zero * 0
                for i in free_coords:
                    idx = free_coords.index(i)
                    pos = children[(i, 1)][j + 1]
                    neg = children[(i, 0)][j + 1]
                    acc = acc + v[idx] * (pos - neg)
                    if stats is not None:
                        stats["child_terms"] += 2
                rows[j] = acc
        cache[face] = rows
        if stats is not None:
            stats["faces"] += 1
            stats["rows_I_standard"] += K + 1
        return rows

    return rec((-1,) * s)


def weighted_moments(s, A, b, c, r0, rvec, N, stats=None):
    """Augmented exact face moments I_0..I_N and J_0..J_N at the root.

    I has one extra order on every face (to supply kernel-parent I_{j+1});
    J has the standard K_l+1 rows.
    """
    if stats is not None:
        for k in ("faces", "rows_I_standard", "rows_I_extended", "rows_J",
                  "child_terms", "divs_image_I", "divs_image_J",
                  "rows_J_extra_sources"):
            stats.setdefault(k, 0)
    cache = {}

    def rec(face):
        if face in cache:
            return cache[face]
        l = sum(1 for x in face if x == -1)
        K = N + s - l  # max J order and standard max I order
        zero = ZERO_G
        if l == 0:
            _, _, val, wval, _ = face_data(A, b, c, r0, rvec, face)
            I = []
            cur = ONE_G
            for j in range(K + 2):
                if j == 0:
                    cur = ONE_G
                else:
                    cur = cur * val / j
                I.append(cur)
            J = [wval * I[j] for j in range(K + 1)]
            cache[face] = (I, J)
            if stats is not None:
                stats["faces"] += 1
                stats["rows_I_standard"] += K + 1
                stats["rows_I_extended"] += K + 2
                stats["rows_J"] += K + 1
            return I, J
        free, AF, bF, cF, r0F, rvecF = face_data(A, b, c, r0, rvec, face)
        children = {}
        for i in free:
            for side in (0, 1):
                child_face = face[:i] + (side,) + face[i + 1:]
                children[(i, side)] = rec(child_face)
        twoA = [[AF[i][j] * 2 for j in range(l)] for i in range(l)]
        zsol = rref_solve(twoA, bF, ZERO_G)
        idx_of = {coord: idx for idx, coord in enumerate(free)}
        I = [ZERO_G] * (K + 2)
        J = [ZERO_G] * (K + 1)
        if zsol is not None:
            fcoef = 2 * cF
            for i in range(l):
                fcoef = fcoef - zsol[i] * bF[i]
            rdotz = ZERO_G
            for i in range(l):
                rdotz = rdotz + rvecF[i] * zsol[i]
            wsource = r0F - rdotz
            # extended I rows 0..K+1
            for j in range(K + 2):
                acc = ZERO_G
                for coord in free:
                    idx = idx_of[coord]
                    pos = children[(coord, 1)][0][j]
                    neg = children[(coord, 0)][0][j]
                    acc = acc + pos + zsol[idx] * (pos - neg)
                    if stats is not None:
                        stats["child_terms"] += 2
                if j > 0:
                    acc = acc + fcoef * I[j - 1]
                I[j] = acc / (l + 2 * j)
                if stats is not None:
                    stats["divs_image_I"] += 1
            # weighted J rows 0..K
            for j in range(K + 1):
                acc = ZERO_G
                for coord in free:
                    idx = idx_of[coord]
                    pos = children[(coord, 1)][1][j]
                    neg = children[(coord, 0)][1][j]
                    acc = acc + pos + zsol[idx] * (pos - neg)
                    if stats is not None:
                        stats["child_terms"] += 2
                if j > 0:
                    acc = acc + fcoef * J[j - 1]
                acc = acc + wsource * I[j]
                J[j] = acc / (l + 1 + 2 * j)
                if stats is not None:
                    stats["divs_image_J"] += 1
                    stats["rows_J_extra_sources"] += 2
        else:
            basis = nullspace_basis(AF, ZERO_G)
            v = None
            for cand in basis:
                dot = ZERO_G
                for i in range(l):
                    dot = dot + bF[i] * cand[i]
                if not dot.is_zero():
                    v = [cand[i] / dot for i in range(l)]
                    break
            if v is None:
                raise ArithmeticError("neither image nor kernel branch available")
            for j in range(K + 2):
                acc = ZERO_G
                for coord in free:
                    idx = idx_of[coord]
                    pos = children[(coord, 1)][0][j + 1]
                    neg = children[(coord, 0)][0][j + 1]
                    acc = acc + v[idx] * (pos - neg)
                    if stats is not None:
                        stats["child_terms"] += 2
                I[j] = acc
            rdotv = ZERO_G
            for i in range(l):
                rdotv = rdotv + rvecF[i] * v[i]
            for j in range(K + 1):
                acc = ZERO_G
                for coord in free:
                    idx = idx_of[coord]
                    pos = children[(coord, 1)][1][j + 1]
                    neg = children[(coord, 0)][1][j + 1]
                    acc = acc + v[idx] * (pos - neg)
                    if stats is not None:
                        stats["child_terms"] += 2
                J[j] = acc - rdotv * I[j + 1]
                if stats is not None:
                    stats["rows_J_extra_sources"] += 1
        cache[face] = (I, J)
        if stats is not None:
            stats["faces"] += 1
            stats["rows_I_standard"] += K + 1
            stats["rows_I_extended"] += K + 2
            stats["rows_J"] += K + 1
        return I, J

    I, J = rec((-1,) * s)
    return I[: N + 1], J


# ===========================================================================
# 4. Cyclotomic arithmetic in Z[zeta_m] and Fourier inversion
# ===========================================================================

def poly_trim(a):
    while a and a[-1] == 0:
        a.pop()
    return a


def poly_div_exact_monic(a, b):
    """Exact quotient a / b for monic integer polynomial b (low->high)."""
    a = list(a)
    db = len(b) - 1
    if db < 0 or b[-1] != 1:
        raise ValueError("divisor must be monic")
    q = [0] * max(0, len(a) - len(b) + 1)
    while len(a) >= len(b):
        c = a[-1]
        shift = len(a) - len(b)
        q[shift] = c
        if c:
            for i in range(len(b)):
                a[shift + i] -= c * b[i]
        while a and a[-1] == 0:
            a.pop()
    if a:
        raise ArithmeticError("non-exact polynomial division")
    return poly_trim(q)


_cyclo_cache = {}


def cyclotomic(m):
    if m in _cyclo_cache:
        return _cyclo_cache[m]
    poly = [-1] + [0] * (m - 1) + [1]  # X^m - 1
    for d in range(1, m):
        if m % d == 0:
            poly = poly_div_exact_monic(poly, cyclotomic(d))
    _cyclo_cache[m] = poly
    return poly


def rmod(a, phi):
    d = len(phi) - 1
    a = list(a)
    while len(a) < d:
        a.append(0)
    while len(a) > d:
        c = a.pop()
        if c:
            off = len(a) - d
            for i in range(d):
                a[off + i] -= c * phi[i]
    return tuple(a[:d])


def rzero(deg):
    return (0,) * deg


def rconst(n, deg):
    if deg == 0:
        return ()
    v = [0] * deg
    v[0] = n
    return tuple(v)


def radd(a, b):
    return tuple(x + y for x, y in zip(a, b))


def rsub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def rscale(a, k):
    return tuple(x * k for x in a)


def rmul(a, b, phi):
    d = len(phi) - 1
    conv = [0] * (2 * d - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    conv[i + j] += x * y
    return rmod(conv, phi)


def r_is_zero(a):
    return all(x == 0 for x in a)


def r_is_constant_int(a):
    if not a:
        return True, 0
    if any(x != 0 for x in a[1:]):
        return False, None
    return True, a[0]


def rdiv_exact_int(a, m):
    for x in a:
        if x % m != 0:
            raise AssertionError(("not divisible by", m, a))
    return tuple(x // m for x in a)


def rconj_from_zpow(a, m, zpow):
    """Conjugation zeta -> zeta^{-1} on a = sum a_k zeta^k."""
    deg = len(a)
    out = rzero(deg)
    for k, coeff in enumerate(a):
        if coeff:
            out = radd(out, rscale(zpow[(-k) % m], coeff))
    return out


def primitive_root(ell):
    phi = ell - 1
    facs = []
    n = phi
    d = 2
    while d * d <= n:
        if n % d == 0:
            facs.append(d)
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        facs.append(n)
    for w in range(2, ell):
        ok = True
        for q in facs:
            if pow(w, phi // q, ell) == 1:
                ok = False
                break
        if ok:
            return w
    raise ArithmeticError("primitive root not found")


class PrimeFourier:
    """Precomputed cyclotomic DFT data for one auxiliary prime ell."""

    def __init__(self, ell):
        self.ell = ell
        self.kappa = ell - 1
        self.w = primitive_root(ell)
        self.w_pows = [pow(self.w, u, ell) for u in range(self.kappa)]
        self.logs = {self.w_pows[u]: u for u in range(self.kappa)}
        self.phi = cyclotomic(self.kappa)
        self.deg = len(self.phi) - 1
        zeta = rmod([0, 1], self.phi)
        self.zpow = [rconst(1, self.deg)]
        for _ in range(1, self.kappa):
            self.zpow.append(rmul(self.zpow[-1], zeta, self.phi))
        # least-nonnegative representative table f_u = [w^u]_ell
        self.F = []
        for t in range(self.kappa):
            acc = rzero(self.deg)
            for u, fu in enumerate(self.w_pows):
                acc = radd(acc, rscale(self.zpow[(-t * u) % self.kappa], fu))
            self.F.append(acc)
        self.F0 = sum(self.w_pows)  # ell*(ell-1)/2
        self.max_degree = self.deg

    def point_log(self, value):
        v = value % self.ell
        if v == 0:
            return None
        return self.logs[v]

    def box_S(self, intervals, alpha, beta, d, weighted):
        """Return S_t (or S_t^(1)) for t=0..kappa-1 in Z[zeta]."""
        S = [rzero(self.deg) for _ in range(self.kappa)]
        for x in product(*(range(lo, hi) for lo, hi in intervals[:d])):
            ix = sum(x[a] * (self.radix ** a) for a in range(d)) if weighted else 0
            for y in product(*(range(lo, hi) for lo, hi in intervals[d:])):
                P = 0
                for a in range(d):
                    xa = x[a]
                    if xa:
                        row = alpha[a]
                        for b in range(d):
                            P += xa * y[b] * row[b]
                for b in range(d):
                    P += y[b] * beta[b]
                P %= self.kappa
                if weighted:
                    for t in range(self.kappa):
                        if ix:
                            S[t] = radd(S[t], rscale(self.zpow[(t * P) % self.kappa], ix))
                else:
                    for t in range(self.kappa):
                        S[t] = radd(S[t], self.zpow[(t * P) % self.kappa])
        return S

    def invert_full(self, S):
        acc = rzero(self.deg)
        for t in range(self.kappa):
            if not r_is_zero(self.F[t]) and not r_is_zero(S[t]):
                acc = radd(acc, rmul(self.F[t], S[t], self.phi))
        out = rdiv_exact_int(acc, self.kappa)
        ok, val = r_is_constant_int(out)
        if not ok:
            raise AssertionError("full inversion is not a constant integer")
        return val

    def invert_paired(self, S, drop_t0=False, bad_no_conj=False, bad_minus=False):
        """Conjugate-paired positive-frequency inversion.

        Uses F_{kappa-t} = conj(F_t), S_{kappa-t} = conj(S_t),
        t=0 analytic, self-conjugate t=kappa/2 once.
        """
        deg = self.deg
        acc = rzero(deg)
        if not drop_t0:
            S0 = S[0]
            ok, val0 = r_is_constant_int(S0)
            if not ok:
                raise AssertionError("S_0 not constant")
            acc = radd(acc, rscale(S0, self.F0))
        half = self.kappa // 2
        for t in range(1, half):
            prod = rmul(self.F[t], S[t], self.phi)
            if bad_no_conj:
                pair = rscale(prod, 2)
            elif bad_minus:
                pair = rsub(prod, rconj_from_zpow(prod, self.kappa, self.zpow))
            else:
                pair = radd(prod, rconj_from_zpow(prod, self.kappa, self.zpow))
            acc = radd(acc, pair)
        # t = kappa/2 is self-conjugate: F and S are real
        t = half
        prod = rmul(self.F[t], S[t], self.phi)
        if bad_no_conj:
            # double self mode too -> wrong
            acc = radd(acc, rscale(prod, 2))
        else:
            acc = radd(acc, prod)
        if bad_no_conj or bad_minus:
            # try exact division; mismatch checked by caller
            try:
                out = rdiv_exact_int(acc, self.kappa)
                ok, val = r_is_constant_int(out)
                return val if ok else None
            except AssertionError:
                return None
        out = rdiv_exact_int(acc, self.kappa)
        ok, val = r_is_constant_int(out)
        if not ok:
            raise AssertionError("paired inversion is not a constant integer")
        return val


# ===========================================================================
# 5. Finite-field helpers (prime fields and extension fields F16, F25)
# ===========================================================================

def digit_boxes(U, B, d):
    """Decompose {x in [0,B)^d : sum B^a x_a < U} into boxes (lo,hi)^d."""
    if U <= 0:
        return []
    if U >= B ** d:
        return [tuple((0, B) for _ in range(d))]
    digits = [(U // (B ** a)) % B for a in range(d)]
    boxes = []
    for a in range(d - 1, -1, -1):
        ua = digits[a]
        if ua > 0:
            box = []
            for j in range(d):
                if j > a:
                    box.append((digits[j], digits[j] + 1))
                elif j == a:
                    box.append((0, ua))
                else:
                    box.append((0, B))
            boxes.append(tuple(box))
    return boxes


def box2d(bx, by):
    return tuple(bx) + tuple(by)


def digits_from_index(i, B, d):
    return tuple((i // (B ** a)) % B for a in range(d))


def index_from_digits(x, B):
    return sum(x[a] * (B ** a) for a in range(len(x)))


def primes_upto_list(limit=500):
    primes = []
    for n in range(2, limit + 1):
        ok = True
        for p in primes:
            if p * p > n:
                break
            if n % p == 0:
                ok = False
                break
        if ok:
            primes.append(n)
    return primes


ALL_PRIMES = primes_upto_list(1000)


def crt_step(r, P, a, m):
    # r mod P, a mod m, gcd(P,m)=1
    k = ((a - r) % m) * pow(P % m, -1, m) % m
    r = r + P * k
    P *= m
    return r, P


# Extension fields for direct formula audit

def gf_mul(a, b, p, mod):
    """Multiply polynomials mod p and monic mod (low->high), a,b tuples."""
    m = len(mod) - 1
    if m == 1:
        return ((a[0] * b[0]) % p,)
    conv = [0] * (2 * m - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    conv[i + j] += x * y
    conv = [x % p for x in conv]
    while len(conv) > m:
        c = conv.pop()
        if c:
            off = len(conv) - m
            for i in range(m):
                conv[off + i] = (conv[off + i] - c * mod[i]) % p
    while len(conv) < m:
        conv.append(0)
    return tuple(conv[:m])


def gf_elements(p, m):
    return list(product(range(p), repeat=m))


def audit_formula_field(name, p, mod):
    m = len(mod) - 1
    q = p ** m
    M = q - 1
    zero = (0,) * m
    one = (1,) + (0,) * (m - 1)
    elems = [e for e in gf_elements(p, m) if e != zero]
    stats = dict(cases=0, members=0, nonmembers=0, identity=0,
                 proper=0, r_gt_p=0, x_ge_p=0)
    for g in elems:
        powers = []
        cur = one
        while True:
            powers.append(cur)
            cur = gf_mul(cur, g, p, mod)
            if cur == one:
                break
        r = len(powers)
        pos = {val: idx for idx, val in enumerate(powers)}
        for h in elems:
            stats["cases"] += 1
            if h not in pos:
                stats["nonmembers"] += 1
                continue
            stats["members"] += 1
            x = pos[h]
            c = M // r
            H = c
            S = sum(x + k * r for k in range(c))
            assert S == c * x + r * c * (c - 1) // 2
            assert 0 <= x < r
            if h == one:
                stats["identity"] += 1
                assert x == 0
                assert S == r * c * (c - 1) // 2
                assert M // c == r  # order from identity count
            if c > 1:
                stats["proper"] += 1
            if r > p:
                stats["r_gt_p"] += 1
            if x >= p:
                stats["x_ge_p"] += 1
            exact = (S - r * (c * (c - 1) // 2)) // c
            assert exact == x
            x_rec = (pow(c, -1, q) * ((S - r * (c * (c - 1) // 2)) % q)) % q
            assert x_rec == x
            # mod-p reduction cannot distinguish when r>p; record only
            assert x_rec % p == x % p
    return stats


def prime_field_pipeline(q, g, h, B, d, verbose=False):
    """Full prime-field (m=1) toy: Fourier box sums -> CRT -> H,S -> x.

    For m=1 the reconstruction remark sets A=1, c=Z and reconstructs the
    integer lifted polynomial sum by CRT from Z mod r.  Here Z and Z_S are
    the explicit lifted integer sums over the digit boxes.
    """
    M = q - 1
    # Field powers
    powers = [pow(g, i, q) for i in range(M)]
    idxs = [i for i, v in enumerate(powers) if v == h]
    H_exact = len(idxs)
    S_exact = sum(idxs)
    # Prefix digit boxes for i < M and j < M
    xb = digit_boxes(M, B, d)
    yb = digit_boxes(M, B, d)
    boxes = [box2d(bx, by) for bx in xb for by in yb]
    # Bases as lifted integers in [1,q-1]
    h_inv = pow(h, q - 2, q)
    U = [[pow(g, B ** (a + b), q) for b in range(d)] for a in range(d)]
    V = [pow(h_inv, B ** b, q) for b in range(d)]
    # Exact lifted integer sums over boxes (for verification and bound)
    Z_exact = 0
    ZS_exact = 0
    for box in boxes:
        for x in product(*(range(lo, hi) for lo, hi in box[:d])):
            ix = index_from_digits(x, B)
            for y in product(*(range(lo, hi) for lo, hi in box[d:])):
                term = 1
                for a in range(d):
                    for b in range(d):
                        if x[a] and y[b]:
                            term *= U[a][b] ** (x[a] * y[b])
                for b in range(d):
                    if y[b]:
                        term *= V[b] ** y[b]
                Z_exact += term
                ZS_exact += ix * term
    # Analytic height bound from inputs (valid, no CRT shortcuts)
    term_max = 1
    for a in range(d):
        for b in range(d):
            term_max *= max(1, U[a][b]) ** ((B - 1) ** 2)
    for b in range(d):
        term_max *= max(1, V[b]) ** (B - 1)
    naive_bound = (M * M) * max(1, M - 1) * term_max
    assert Z_exact <= naive_bound and ZS_exact <= naive_bound
    # CRT stopping uses the input-only height bound naive_bound (analogous
    # to the paper's height H), not the exact reference sums Z_exact/ZS_exact.
    bound = naive_bound
    P = 1
    rZ = 0
    rZS = 0
    primes_used = []
    for ell in ALL_PRIMES:
        if ell == 2 or ell == q:
            continue
        bases = [U[a][b] for a in range(d) for b in range(d)] + V
        if any(bv % ell == 0 for bv in bases):
            continue
        if P > 2 * bound:
            break
        pf = PrimeFourier(ell)
        alpha = [[pf.point_log(U[a][b]) for b in range(d)] for a in range(d)]
        beta = [pf.point_log(V[b]) for b in range(d)]
        if any(v is None for row in alpha for v in row) or any(v is None for v in beta):
            continue
        pf.radix = B  # used by box_S for i(x)
        z_mod = 0
        zs_mod = 0
        for box in boxes:
            S0 = pf.box_S(box, alpha, beta, d, weighted=False)
            S1 = pf.box_S(box, alpha, beta, d, weighted=True)
            c0 = pf.invert_full(S0) % ell
            c1 = pf.invert_full(S1) % ell
            z_mod = (z_mod + c0) % ell
            zs_mod = (zs_mod + c1) % ell
        assert z_mod == Z_exact % ell
        assert zs_mod == ZS_exact % ell
        invP = pow(P % ell, -1, ell)
        k0 = ((z_mod - rZ) % ell) * invP % ell
        k1 = ((zs_mod - rZS) % ell) * invP % ell
        rZ += P * k0
        rZS += P * k1
        P *= ell
        primes_used.append(ell)
    assert P > 2 * bound
    # centered reconstruction (residues are nonnegative here)
    Z_rec = rZ if rZ <= P // 2 else rZ - P
    ZS_rec = rZS if rZS <= P // 2 else rZS - P
    assert Z_rec == Z_exact
    assert ZS_rec == ZS_exact
    H_modq = (-Z_rec) % q
    S_modq = (-ZS_rec) % q
    assert H_modq == H_exact  # H <= M < q
    assert S_modq == S_exact % q
    if H_exact == 0:
        assert idxs == []
        assert S_modq == 0
        recovered = None
    else:
        c = H_modq
        r = M // c
        assert c == H_exact and c * r == M
        x = (pow(c, -1, q) * ((S_modq - (r * (c * (c - 1) // 2)) % q) % q)) % q
        assert 0 <= x < r
        assert x == idxs[0]
        assert idxs == [x + k * r for k in range(c)]
        recovered = x
    return dict(recovered=recovered, H=H_exact, S=S_exact, S_modq=S_modq,
                primes=primes_used, P_bits=P.bit_length(),
                Z_bits=max(1, ZS_rec.bit_length()),
                naive_bound_bits=naive_bound.bit_length(), boxes=len(boxes))


# ===========================================================================
# 6. Tests
# ===========================================================================

def assert_eq_g(x, y, msg=""):
    if not (x == y):
        raise AssertionError(f"{msg}: {x!r} != {y!r}")


def test_moment_recurrence(log):
    log("=" * 72)
    log("TEST 1: augmented weighted moment recurrence vs direct integration")
    log("=" * 72)
    cases = []

    # 1D nonsingular
    cases.append(dict(
        name="1D nonsingular complex",
        s=1,
        A=[[G(1, 1)]],
        b=[G(Fraction(1, 2), -1)],
        c=G(Fraction(1, 3), Fraction(1, 2)),
        r0=G(Fraction(1, 5)),
        rvec=[G(Fraction(2, 3))],
        N=4,
    ))
    # 1D affine (kernel branch)
    cases.append(dict(
        name="1D affine/kernel",
        s=1,
        A=[[G(0)]],
        b=[G(1, -1)],
        c=G(Fraction(1, 2), Fraction(1, 3)),
        r0=G(Fraction(2, 3)),
        rvec=[G(Fraction(-1, 2))],
        N=4,
    ))
    # 2D nonsingular complex symmetric
    cases.append(dict(
        name="2D nonsingular complex",
        s=2,
        A=[[G(1, 1), G(Fraction(1, 2))],
           [G(Fraction(1, 2)), G(2, -1)]],
        b=[G(Fraction(1, 3), 1), G(1, Fraction(-1, 4))],
        c=G(Fraction(1, 2), Fraction(1, 5)),
        r0=G(Fraction(1, 7), Fraction(-1, 3)),
        rvec=[G(Fraction(2, 5)), G(Fraction(-3, 4))],
        N=3,
    ))
    # 2D singular, image branch: A = diag(1+i, 0), b in im A
    cases.append(dict(
        name="2D singular/image branch",
        s=2,
        A=[[G(1, 1), G(0)],
           [G(0), G(0)]],
        b=[G(Fraction(1, 2), -1), G(0)],
        c=G(Fraction(1, 3), Fraction(1, 2)),
        r0=G(Fraction(1, 4)),
        rvec=[G(Fraction(1, 2)), G(Fraction(2, 3))],
        N=3,
    ))
    # 2D singular, kernel branch: A = diag(1,0), b=(0,b2)
    cases.append(dict(
        name="2D singular/kernel branch",
        s=2,
        A=[[G(1, 1), G(0)],
           [G(0), G(0)]],
        b=[G(0), G(Fraction(1, 2), Fraction(1, 3))],
        c=G(Fraction(1, 4), Fraction(-1, 2)),
        r0=G(Fraction(1, 6)),
        rvec=[G(Fraction(1, 3)), G(Fraction(-2, 5))],
        N=3,
    ))
    # 2D A=0 affine general (kernel branch, nullity 2)
    cases.append(dict(
        name="2D affine/kernel nullity 2",
        s=2,
        A=[[G(0), G(0)], [G(0), G(0)]],
        b=[G(1, Fraction(1, 2)), G(Fraction(-1, 3), 1)],
        c=G(Fraction(2, 3), Fraction(1, 5)),
        r0=G(Fraction(1, 2), Fraction(1, 7)),
        rvec=[G(Fraction(3, 4)), G(Fraction(-1, 5))],
        N=3,
    ))
    # 3D mixed singular: A=diag(1+i,0,0), b has image and kernel parts
    cases.append(dict(
        name="3D singular mixed (rank 1)",
        s=3,
        A=[[G(1, 1), G(0), G(0)],
           [G(0), G(0), G(0)],
           [G(0), G(0), G(0)]],
        b=[G(Fraction(1, 2), 0), G(0, Fraction(1, 2)), G(Fraction(1, 3), Fraction(-1, 4))],
        c=G(Fraction(1, 2), Fraction(1, 3)),
        r0=G(Fraction(1, 5)),
        rvec=[G(Fraction(1, 2)), G(Fraction(1, 3)), G(Fraction(-1, 4))],
        N=2,
    ))

    total_checks = 0
    for case in cases:
        s = case["s"]
        A, b, c = case["A"], case["b"], case["c"]
        r0, rvec, N = case["r0"], case["rvec"], case["N"]
        stats = {}
        I_rec, J_rec = weighted_moments(s, A, b, c, r0, rvec, N, stats=stats)
        for j in range(N + 1):
            I_dir = direct_I(s, A, b, c, j)
            J_dir = direct_J(s, A, b, c, r0, rvec, j)
            assert_eq_g(I_rec[j], I_dir, f"{case['name']} I_{j}")
            assert_eq_g(J_rec[j], J_dir, f"{case['name']} J_{j}")
            total_checks += 2
        # Unweighted recurrence and dual derivative check where A is
        # invertible (fixed image branch under perturbation).
        I_unw = unweighted_moments(s, A, b, c, N, ZERO_G)
        for j in range(N + 1):
            assert_eq_g(I_unw[j], I_rec[j], f"{case['name']} unweighted I_{j}")
            total_checks += 1
        # Dual derivative test on nonsingular A only (A invertible).
        if case["name"].startswith("1D nonsingular") or case["name"].startswith("2D nonsingular"):
            bD = [D(b[i], rvec[i]) for i in range(s)]
            cD = D(c, r0)
            AD = [[D(A[i][j], ZERO_G) for j in range(s)] for i in range(s)]
            ID = unweighted_moments(s, AD, bD, cD, N + 1, ZERO_D)
            for j in range(N + 1):
                # derivative of I_{j+1}(lambda) at 0 equals J_j
                assert_eq_g(ID[j + 1].d, J_rec[j], f"{case['name']} dual dI_{j+1}/dlam = J_{j}")
                total_checks += 1
        log(f"  PASS {case['name']}: s={s}, N={N}, I/J rows match direct"
            f" (faces={stats['faces']}, I_rows={stats['rows_I_extended']},"
            f" J_rows={stats['rows_J']})")
    log(f"  total exact recurrence assertions: {total_checks}")
    return total_checks


def test_face_taylor_external_amplitude(log):
    log("=" * 72)
    log("TEST 2: face-split Taylor integral, external amplitude, dual derivative")
    log("=" * 72)
    checks = 0
    # A small rational quadratic cell in 2D with affine digit weight.
    s = 2
    A = [[G(Fraction(-1, 2), 1), G(Fraction(1, 3))],
         [G(Fraction(1, 3)), G(Fraction(-2, 3), Fraction(-1, 2))]]
    b = [G(Fraction(1, 4), -1), G(Fraction(2, 5), Fraction(1, 3))]
    c = G(Fraction(1, 6), Fraction(1, 4))
    # Digit weight after affine parameterization x_a = low_a + len_a * u_a
    # of a 2D digit box: lows=(2,1), side lengths=(3,2), radix B=4,
    # i(x) = x_0 + B*x_1 = (2 + 4*1) + 3*u_0 + (4*2)*u_1.
    r0 = G(6)
    rvec = [G(3), G(8)]
    N = 5
    C = G(Fraction(2, 3), Fraction(-5, 4))
    I, J = weighted_moments(s, A, b, c, r0, rvec, N)
    # Direct Taylor integral of r(x) E_N(p(x)) and unweighted E_N(p)
    T_dir = ZERO_G
    U_dir = ZERO_G
    for j in range(N + 1):
        U_dir = U_dir + direct_I(s, A, b, c, j)
        T_dir = T_dir + direct_J(s, A, b, c, r0, rvec, j)
    T_rec = sum(J, ZERO_G)
    U_rec = sum(I, ZERO_G)
    assert_eq_g(T_rec, T_dir, "weighted Taylor integral")
    assert_eq_g(U_rec, U_dir, "unweighted Taylor integral")
    assert_eq_g(C * T_rec, C * T_dir, "external amplitude product")
    assert_eq_g(C * T_rec, sum((C * Jj for Jj in J), ZERO_G), "amplitude linearity")
    checks += 4
    # Dual-number differentiation of unweighted I_{N+1}(lambda) = int (p+lambda r)^{N+1}/(N+1)!
    # gives derivative sum_j J_j = int r E_N(p) at lambda=0.
    AD = [[D(A[i][j], ZERO_G) for j in range(s)] for i in range(s)]
    bD = [D(b[i], rvec[i]) for i in range(s)]
    cD = D(c, r0)
    ID = unweighted_moments(s, AD, bD, cD, N + 1, ZERO_D)
    dual_deriv_sum = sum((ID[j + 1].d for j in range(N + 1)), ZERO_G)
    assert_eq_g(dual_deriv_sum, T_dir, "derivative of exact Taylor moments = weighted")
    checks += 1
    # Each J_j equals derivative of I_{j+1}(lambda) at 0
    for j in range(N + 1):
        assert_eq_g(ID[j + 1].d, J[j], f"dual derivative order {j}")
        checks += 1
    # Face-split dimension check: root I/J rows are built from 3^s faces
    stats = {}
    weighted_moments(s, A, b, c, r0, rvec, N, stats=stats)
    assert stats["faces"] == 3 ** s
    log(f"  PASS 2D cell N={N}: direct weighted Taylor={T_rec}, C*T={C*T_rec}")
    log(f"  dual derivative of I_(N+1)(lambda) matches weighted integral;"
        f" faces={stats['faces']}=3^{s}")
    log(f"  exact assertions: {checks}")
    return checks


def test_denominators(log):
    log("=" * 72)
    log("TEST 3: denominator bounds U vs U'=lcm(1..2N+2), scaled recurrence")
    log("=" * 72)
    # Ratio U'/U for N=1..4096; equality ratio 2 iff N+1 power of two.
    count_two = 0
    count_one = 0
    exceptions = 0
    U = 1
    kmax = 1  # lcm(1) = 1
    for N in range(1, 4097):
        while kmax < 2 * N + 1:
            kmax += 1
            U = lcm(U, kmax)
        Up = lcm(U, 2 * N + 2)
        ratio = Up // U
        assert ratio in (1, 2)
        is_pow2 = (N + 1) & N == 0
        if ratio == 2:
            count_two += 1
            if not is_pow2:
                exceptions += 1
        else:
            count_one += 1
            if is_pow2:
                exceptions += 1
    assert exceptions == 0
    log(f"  N=1..4096: U'/U=1 for {count_one} values, =2 for {count_two} values;"
        f" ratio 2 iff N+1 is a power of two: PASS (0 exceptions)")

    # Exact weighted and unweighted final denominator divisibility.
    s = 2
    S = 6  # common denominator of p's real/imag coefficients
    A = [[G(Fraction(-1, S), Fraction(2, S)), G(Fraction(1, S), Fraction(-1, S))],
         [G(Fraction(1, S), Fraction(-1, S)), G(Fraction(-3, S), Fraction(1, S))]]
    b = [G(Fraction(2, S), Fraction(-1, S)), G(Fraction(-1, S), Fraction(3, S))]
    c = G(Fraction(1, S), Fraction(-2, S))
    r0 = G(Fraction(4, S))
    rvec = [G(Fraction(0, S)), G(Fraction(1, S))]  # weight in Q/S, denominator S
    rvec[0] = G(Fraction(0, S))
    # Use an affine weight with numerator integers / S:
    rvec = [G(Fraction(1, S)), G(Fraction(3, S))]
    checks = 0
    for N in range(0, 7):
        U = 1
        for k in range(1, 2 * N + 2):
            U = lcm(U, k)
        Up = lcm(U, 2 * N + 2)
        I, J = weighted_moments(s, A, b, c, r0, rvec, N)
        for j in range(N + 1):
            # Check claims against direct exact values
            assert_eq_g(I[j], direct_I(s, A, b, c, j))
            assert_eq_g(J[j], direct_J(s, A, b, c, r0, rvec, j))
            # J_j denominator divides Up^s * S^(j+1) * j!
            denJ = lcm(J[j].re.denominator, J[j].im.denominator)
            modJ = Up ** s * S ** (j + 1) * factorial(j)
            assert modJ % denJ == 0, (N, j, denJ, modJ)
            # I_j denominator divides U^s * S^j * j!
            denI = lcm(I[j].re.denominator, I[j].im.denominator)
            modI = U ** s * S ** j * factorial(j)
            assert modI % denI == 0, (N, j, denI, modI)
            checks += 2
        # Taylor sum weighted denominator divides Up^s * S^(N+1) * N!
        T = sum(J, ZERO_G)
        denT = lcm(T.re.denominator, T.im.denominator)
        modT = Up ** s * S ** (N + 1) * factorial(N)
        assert modT % denT == 0
        checks += 1
    log(f"  rational p with common denominator S={S}, affine weight denominator S:")
    log(f"  {checks} denominator assertions PASS for N=0..6, s=2")
    # Scaled recurrence identity check on a 1D image-branch face:
    # multiplying the J recurrence by S^j j! yields
    #   (l+1+2j) Jtilde_j = boundary_J + j*S*f*Jtilde_{j-1}
    #                       + (r0 - r^T z) Itilde_j,
    # with f = 2c - z^T b, boundary_J = sum_i [Jtilde_+ + z_i(...)].
    N1 = 4
    a1 = G(Fraction(-1, S), Fraction(1, S))
    b1 = G(Fraction(2, S), Fraction(-1, S))
    c1 = G(Fraction(1, S), Fraction(2, S))
    r0_1 = G(Fraction(2, S))
    r1_1 = [G(Fraction(3, S))]
    I1, J1 = weighted_moments(1, [[a1]], [b1], c1, r0_1, r1_1, N1)
    z1 = b1 / (2 * a1)
    f1 = 2 * c1 - z1 * b1
    w1 = r0_1 - r1_1[0] * z1
    p0 = c1
    p1 = a1 + b1 + c1
    for j in range(N1 + 1):
        It = I1[j] * (S ** j) * factorial(j)
        Jt = J1[j] * (S ** j) * factorial(j)
        # boundary scaled J_+ + z*(J_+ - J_-)
        wp = r0_1 + r1_1[0]
        wm = r0_1
        Jp = wp * (p1 ** j) / factorial(j) * (S ** j) * factorial(j)
        Jm = wm * (p0 ** j) / factorial(j) * (S ** j) * factorial(j)
        boundary = Jp + z1 * (Jp - Jm)
        prev = (J1[j - 1] * (S ** (j - 1)) * factorial(j - 1)) if j > 0 else ZERO_G
        rhs = boundary + (j * S * f1 * prev if j > 0 else ZERO_G) + w1 * It
        assert_eq_g((1 + 1 + 2 * j) * Jt, rhs, f"scaled recurrence j={j}")
        checks += 1
    log(f"  scaled recurrence identity verified exactly for 1D image branch, N={N1}")
    return checks


def test_error_margins(log):
    log("=" * 72)
    log("TEST 4: weighted absolute-error and Fourier-product margins")
    log("=" * 72)
    # Sample parameters satisfying b >= n and lambda = b + D*ceil(log2 mu)
    rows = []
    for n, D in [(8, 2), (16, 4), (32, 6), (64, 8), (128, 8)]:
        b = n + 8  # represents n + ceil(log2 r) with r modest
        mu = 128 * (b + 1)
        lam = b + D * ceil(log2(mu))
        # Exponents of error bounds (base 2):
        # smoothing: q*2^{-26b} <= 2^{n-26b}
        e_smooth = n - 26 * b
        # omitted tails: q*2^{-100 lambda} <= 2^{n-100 lambda}
        e_tail = n - 100 * lam
        # weighted Taylor remainder budget multiplier q: gain n bits
        # Fourier product: |F_t|<=2^{2b}, weighted eval abs err <=2^{n-20b}
        # plus F_t error 2^{-20b} times |S_t^(1)|<=q|B|<=2^{3n}
        # bound numerator errors: 2^{2b+n-20b}=2^{n-18b}; 2^{-20b+3n}
        # combined times 2: exponent 1 + max(n-18b, 3n-20b)
        e_prod = 1 + max(n - 18 * b, 3 * n - 20 * b)
        assert e_smooth < -20 * b
        assert e_tail < -20 * b
        assert e_prod < -1  # < 1/2
        rows.append((n, D, b, lam, e_smooth, e_tail, e_prod))
    log("  n   D    b   lambda   log2(q*smooth)  log2(q*tail)  log2(prod_err)")
    for n, D, b, lam, es, et, ep in rows:
        log(f" {n:3d} {D:3d} {b:4d} {lam:7d} {es:15d} {et:14d} {ep:13d}")
    log("  all weighted margins strictly below 2^-20b and product error < 1/2: PASS")
    log("  (weight q<=2^n multiplies every unweighted error; margins have >=5b slack)")
    return len(rows)


def test_weighted_fourier_box(log):
    log("=" * 72)
    log("TEST 5: exact weighted Fourier inversion on prime-field digit boxes")
    log("=" * 72)
    checks = 0
    # Use a few actual prime-field digit boxes: F7 (B=3,d=2) full and prefix.
    # Also synthetic parameters in F11/F13 boxes.
    configs = [
        ("F7 full q=7 g=2 h=4 B=3 d=2 M=6", 7, 2, 4, 3, 2, 6),
        ("F7 prefix U=5 q=7 g=2 h=4 B=3 d=2", 7, 2, 4, 3, 2, 5),
        ("F11 full q=11 g=2 h=5 B=4 d=2 M=10", 11, 2, 5, 4, 2, 10),
        ("F13 full q=13 g=2 h=7 B=4 d=2 M=12", 13, 2, 7, 4, 2, 12),
    ]
    for label, q, g, h, B, d, U in configs:
        M = q - 1
        xb = digit_boxes(U, B, d)
        yb = digit_boxes(M, B, d)
        boxes = [box2d(bx, by) for bx in xb for by in yb]
        h_inv = pow(h, q - 2, q)
        Ubase = [[pow(g, B ** (a + b), q) for b in range(d)] for a in range(d)]
        Vbase = [pow(h_inv, B ** b, q) for b in range(d)]
        # pick a few auxiliary primes
        used = 0
        for ell in ALL_PRIMES:
            if ell <= 5 or ell == q:
                continue
            bases = [Ubase[a][b] for a in range(d) for b in range(d)] + Vbase
            if any(v % ell == 0 for v in bases):
                continue
            pf = PrimeFourier(ell)
            pf.radix = B
            alpha = [[pf.point_log(Ubase[a][b]) for b in range(d)] for a in range(d)]
            beta = [pf.point_log(Vbase[b]) for b in range(d)]
            for box in boxes:
                S0 = pf.box_S(box, alpha, beta, d, weighted=False)
                S1 = pf.box_S(box, alpha, beta, d, weighted=True)
                # Direct exact integer sums over points
                D0 = 0
                D1 = 0
                S0_analytic = 0
                for x in product(*(range(lo, hi) for lo, hi in box[:d])):
                    ix = index_from_digits(x, B)
                    for y in product(*(range(lo, hi) for lo, hi in box[d:])):
                        P = 0
                        for a in range(d):
                            for b in range(d):
                                if x[a] and y[b]:
                                    P += x[a] * y[b] * alpha[a][b]
                        for b in range(d):
                            if y[b]:
                                P += y[b] * beta[b]
                        P %= pf.kappa
                        fu = pf.w_pows[P]
                        D0 += fu
                        D1 += ix * fu
                        S0_analytic += ix
                # Direct box integer sums must reduce consistently mod ell
                # Full and paired inversion both exact
                assert pf.invert_full(S0) == D0
                assert pf.invert_full(S1) == D1
                assert pf.invert_paired(S0) == D0
                assert pf.invert_paired(S1) == D1
                # t=0 analytic weighted/free box sums
                ok, val0 = r_is_constant_int(S1[0])
                assert ok and val0 == S0_analytic
                checks += 5
                # Negative controls
                # (a) wrong weight scaling: use 2*S1 -> 2*D1 != D1 (if D1>0)
                if D1 != 0:
                    S1_bad = [rscale(v, 2) for v in S1]
                    assert pf.invert_full(S1_bad) == 2 * D1 != D1
                    checks += 1
                # (a2) weight shifted by +1: S1+S0 gives D1+D0; unweighted S0
                #      in the weighted target gives D0, both wrong unless equal
                box_size2 = 1
                for lo, hi in box:
                    box_size2 *= hi - lo
                if D1 != D0:
                    S_plus = [radd(S1[t], S0[t]) for t in range(pf.kappa)]
                    assert pf.invert_full(S_plus) == D1 + D0 != D1
                    assert pf.invert_full(S0) == D0 != D1
                    checks += 2
                # (a3) wrong radix/digit scaling on multi-digit boxes:
                #      weight is linear, so scale S1 by 3 -> 3*D1 != D1
                if d >= 2 and D1 != 0:
                    S_scale = [rscale(v, 3) for v in S1]
                    assert pf.invert_full(S_scale) == 3 * D1 != D1
                    checks += 1
                # (b) drop t=0 term from paired inversion
                if S0_analytic > 0:
                    val_drop = pf.invert_paired(S1, drop_t0=True)
                    assert val_drop != D1
                    checks += 1
                    # replace t=0 weighted sum by unweighted |box|
                    box_size = 1
                    for lo, hi in box:
                        box_size *= hi - lo
                    # replace t=0 weighted sum by unweighted |box| where distinct
                    if S0_analytic != box_size:
                        bad_val = None
                        try:
                            S1_bad0 = list(S1)
                            S1_bad0[0] = rconst(box_size, pf.deg)
                            bad_val = pf.invert_paired(S1_bad0)
                        except AssertionError:
                            bad_val = None
                        assert bad_val != D1
                        checks += 1
                # (c) conjugate sign controls: no conjugation / minus instead of plus
                bad1 = pf.invert_paired(S1, bad_no_conj=True)
                bad2 = pf.invert_paired(S1, bad_minus=True)
                assert bad1 != D1 and bad2 != D1
                checks += 2
            used += 1
            if used >= 2:
                break
        log(f"  PASS {label}: boxes={len(boxes)}, auxiliary primes tested={used}"
            f" (exact full/paired/t=0 and negative controls)")
    # All prefixes U=1..M for F5 and F7: every box's weighted/unweighted
    # Fourier inversion equals the direct weighted/unweighted box sum.
    prefix_checks = 0
    for (q, g, h, B, d, M, ell) in [(5, 2, 1, 2, 2, 4, 7),
                                    (7, 2, 4, 3, 2, 6, 11)]:
        h_inv = pow(h, q - 2, q)
        Ubase = [[pow(g, B ** (a + b), q) for b in range(d)] for a in range(d)]
        Vbase = [pow(h_inv, B ** b, q) for b in range(d)]
        pf = PrimeFourier(ell)
        pf.radix = B
        alpha = [[pf.point_log(Ubase[a][b]) for b in range(d)] for a in range(d)]
        beta = [pf.point_log(Vbase[b]) for b in range(d)]
        for U in range(1, M + 1):
            xb = digit_boxes(U, B, d)
            yb = digit_boxes(M, B, d)
            for bx in xb:
                for by in yb:
                    box = box2d(bx, by)
                    S0 = pf.box_S(box, alpha, beta, d, weighted=False)
                    S1 = pf.box_S(box, alpha, beta, d, weighted=True)
                    D0 = 0
                    D1 = 0
                    for x in product(*(range(lo, hi) for lo, hi in box[:d])):
                        ix = index_from_digits(x, B)
                        for y in product(*(range(lo, hi) for lo, hi in box[d:])):
                            P = 0
                            for a in range(d):
                                for b in range(d):
                                    if x[a] and y[b]:
                                        P += x[a] * y[b] * alpha[a][b]
                            for b in range(d):
                                if y[b]:
                                    P += y[b] * beta[b]
                            fu = pf.w_pows[P % pf.kappa]
                            D0 += fu
                            D1 += ix * fu
                    assert pf.invert_paired(S0) == D0
                    assert pf.invert_paired(S1) == D1
                    prefix_checks += 2
    log(f"  all prefixes F5(1..4) and F7(1..6) per-box paired inversion:"
        f" {prefix_checks} checks PASS")
    checks += prefix_checks
    log(f"  total Fourier assertions: {checks}")
    return checks


def test_prime_field_pipeline(log):
    log("=" * 72)
    log("TEST 6: weighted Fourier boxes -> CRT -> first-moment recovery (prime fields)")
    log("=" * 72)
    checks = 0
    # Exhaustive F5: q=5, M=4, B=2, d=2
    tot = dict(cases=0, members=0, nonmembers=0, identity=0, proper=0)
    max_primes = 0
    for g in range(1, 5):
        for h in range(1, 5):
            res = prime_field_pipeline(5, g, h, 2, 2)
            order = None
            powers = [pow(g, i, 5) for i in range(4)]
            order = sum(1 for i in range(1, 5) if pow(g, i, 5) == 1)  # not used
            r = 1
            cur = g % 5
            while cur != 1:
                cur = (cur * g) % 5
                r += 1
            c = 4 // r
            tot["cases"] += 1
            if res["H"] == 0:
                tot["nonmembers"] += 1
                assert res["recovered"] is None
            else:
                tot["members"] += 1
                if h == 1:
                    tot["identity"] += 1
                if c > 1:
                    tot["proper"] += 1
                assert res["recovered"] == next(i for i in range(r) if pow(g, i, 5) == h)
            max_primes = max(max_primes, len(res["primes"]))
            checks += 1
    log(f"  F5 exhaustive (q=5, B=2, d=2): {tot}, max primes/pair={max_primes},"
        f" {checks} pairs PASS")

    # Exhaustive F7: q=7, M=6, B=3, d=2
    tot7 = dict(cases=0, members=0, nonmembers=0, identity=0, proper=0)
    max_primes7 = 0
    bits = []
    for g in range(1, 7):
        # order of g
        r = 1
        cur = g % 7
        while cur != 1:
            cur = (cur * g) % 7
            r += 1
        c = 6 // r
        for h in range(1, 7):
            res = prime_field_pipeline(7, g, h, 3, 2)
            tot7["cases"] += 1
            if res["H"] == 0:
                tot7["nonmembers"] += 1
                assert res["recovered"] is None
            else:
                tot7["members"] += 1
                if h == 1:
                    tot7["identity"] += 1
                if c > 1:
                    tot7["proper"] += 1
                assert res["recovered"] == next(i for i in range(r) if pow(g, i, 7) == h)
            max_primes7 = max(max_primes7, len(res["primes"]))
            bits.append((res["P_bits"], res["Z_bits"], res["naive_bound_bits"]))
            checks += 1
    log(f"  F7 exhaustive (q=7, B=3, d=2): {tot7}, max primes/pair={max_primes7},"
        f" {checks} total pairs PASS")
    log(f"  F7 CRT/reconstruction bits over pairs: P_bits in"
        f" [{min(b[0] for b in bits)},{max(b[0] for b in bits)}],"
        f" Z_S_bits in [{min(b[1] for b in bits)},{max(b[1] for b in bits)}],"
        f" naive_height_bits in [{min(b[2] for b in bits)},{max(b[2] for b in bits)}]")
    log("  F7/F5 CRT recovered exact lifted integer Z_S before reducing mod q;"
        " both H and weighted S used one shared prime scan per pair.")

    # Extension fields: direct C10-5 formula audit (F16, F25)
    stats16 = audit_formula_field("F16", 2, [1, 1, 0, 0, 1])  # x^4 + x + 1
    stats25 = audit_formula_field("F25", 5, [2, 0, 1])        # x^2 + 2
    log(f"  F16 x^4+x+1 direct formula audit: {stats16}")
    log(f"  F25 x^2+2 direct formula audit:   {stats25}")
    log("  Extension fields: mod-p data alone fails for"
        f" {stats16['x_ge_p']} (F16) and {stats25['x_ge_p']} (F25) member pairs"
        " with x>=p; the formula needs the characteristic-q scalar.")
    log("  Note: weighted Fourier+CRT pipe is instantiated for prime fields"
        " (m=1, A=1, c=Z); extension-ring Teichmuller/LLL layer is untested here.")
    return checks


def test_overhead_counts(log):
    log("=" * 72)
    log("TEST 7: measured row counts for the augmented face recurrence")
    log("=" * 72)
    # Compare standard unweighted I rows vs augmented I_ext + J rows.
    s = 2
    A = [[G(-1), G(Fraction(1, 2))], [G(Fraction(1, 2)), G(-1)]]
    b = [G(Fraction(1, 3)), G(Fraction(1, 4))]
    c = G(Fraction(1, 2))
    r0 = G(1)
    rvec = [G(1), G(3)]
    log("  s=2 nonsingular; faces=3^2=9; standard I rows per face K_l+1,")
    log("  augmented = I_ext (K_l+2) + J (K_l+1) = 2K_l+3.")
    log("    N   std_I_rows  aug_I_rows  aug_J_rows  total_aug  ratio_aug/std")
    for N in [2, 4, 8, 16, 32]:
        st_u = {}
        unweighted_moments(s, A, b, c, N, ZERO_G, stats=st_u)
        st_w = {}
        weighted_moments(s, A, b, c, r0, rvec, N, stats=st_w)
        std = st_u["rows_I_standard"]
        augI = st_w["rows_I_extended"]
        augJ = st_w["rows_J"]
        ratio = (augI + augJ) / std
        log(f"  {N:4d} {std:11d} {augI:11d} {augJ:11d} {augI+augJ:10d} {ratio:14.4f}")
        # Formula check: augmented total = 2*std + 1 extra I row per face
        assert augI + augJ == 2 * std + st_w["faces"]
    log("  Streaming (two-layer) slots: unweighted 2*3^s; augmented 4*3^s")
    log("  (I_h, I_{h+1}, J_{h-1}, J_h), independent of N; ~2x slots.")
    log("  Per-face arithmetic is ~2x rows plus O(1) extra scalar sources per")
    log("  order; no new face table, no new lattice, no new frequency.")
    return 1


def main(argv=None):
    t0 = time.perf_counter()
    lines = []

    def log(msg=""):
        lines.append(str(msg))

    log("C10 weighted first-moment (linear amplitude) evaluator prototype")
    log("Exact rational/Gaussian/cyclotomic arithmetic, stdlib only, deterministic.")
    log("No O(n^(1/3)) or ECDLP claims; toy tests only.")
    log("")
    try:
        total = 0
        for test in (test_moment_recurrence,
                     test_face_taylor_external_amplitude,
                     test_denominators,
                     test_error_margins,
                     test_weighted_fourier_box,
                     test_prime_field_pipeline,
                     test_overhead_counts):
            ts = time.perf_counter()
            total += test(log)
            log(f"  [section time: {time.perf_counter() - ts:.3f} s]")
        elapsed = time.perf_counter() - t0
        log("")
        log("=" * 72)
        log(f"ALL TESTS PASSED; total assertion count tracked >= {total}")
        log(f"wall-clock runtime: {elapsed:.4f} s")
        log("=" * 72)
        text = "\n".join(lines)
        print(text)
        return 0
    except Exception:
        elapsed = time.perf_counter() - t0
        lines.append(f"FAILED after {elapsed:.4f} s")
        print("\n".join(lines))
        raise


if __name__ == "__main__":
    sys.exit(main())
