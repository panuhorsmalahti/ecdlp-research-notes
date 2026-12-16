#!/usr/bin/env python3
"""
Incidence geometry on the Weierstrass cubic:
conics, pencils, residual divisors, and large-prime elimination on toy curves.

Question: can pencils/nets/families of conics (or higher-degree curves)
produce a dense hypergraph of useful ECDLP relations faster than random
sampling / generic MITM?

Mathematical setup:
  E: y^2 = x^3 + a x + b over F_p, prime order n.
  A plane conic restricted to E is a function in L(6O):
      f(x,y) = A(x) + y B(x),  deg A <= 3, deg B <= 1,
  (the 6-dimensional space with pole orders (0,2,4,6,3,5) at O).
  Its intersection divisor has degree 6 and sums to O in E.
  A pencil of conics through 4 fixed base points is a P^1 of conics; its
  residual degree-2 divisors sweep the complete linear system |2O| for the
  fixed sum S = -(sum of the 4 base points), i.e. ALL unordered pairs
  {X, S-X} on E.  Rational parameters lambda in P^1(F_p) biject with
  F_p-rational residual degree-2 divisors: ~n/2 split pairs and
  (p+1-n/2) inert conjugate pairs.

What this script measures:
  (1) conic arithmetic and divisor-sum = O verification over the
      algebraic closure (extension-field sum over irreducible factors);
  (2) k=4 conic pencils: complete enumeration of lambda in F_p, splitting
      counts, distinct residual pairs, collisions, exact match with the
      tautological pair set {X, S-X};
  (3) large-prime elimination in the "k F-points + (6-k) large primes"
      hypergraph, compared with (i) a random cyclic-group matching control,
      (ii) a random hypergraph with same edge/vertex counts;
  (4) pencils through k=1,2,3,4 factor-base points and splitting
      probabilities vs 1/(6-k)! and vs random (non-pencil) conics through
      k points;
  (5) degree-3 curves (cubics): random divisor verification, random
      splitting distribution vs S_9, and cubic pencils through 7 base
      points (residual degree 2) which reproduce the same matching.

Only these files are created: incidence_geometry_toy.py,
incidence_geometry_output.txt, INCIDENCE_GEOMETRY_TOY.md.
"""

from __future__ import annotations

import math
import random
import time


FIXTURES = [
    ("T101", 101, 59, 6, 107, (78, 4), (28, 28)),
    ("T211", 211, 166, 158, 227, (155, 121), (79, 79)),
    ("T1009", 1009, 1, 14, 1013, (0, 425), (779, 357)),
    ("T16", 65353, 1, 16, 65003, (1, 15165), None),
    ("T20", 550813, 310059, 228047, 550657, (470175, 462863), None),
]

SEED = 20261215


class Degenerate(Exception):
    pass


class NotSplitResidual(Exception):
    """Vertical-line component gives a conjugate point pair over F_p."""
    pass


# ---------------------------------------------------------------------------
# Elliptic curve arithmetic
# ---------------------------------------------------------------------------

def point_add(P, Q, p, a):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = (3 * x1 * x1 + a) * pow((2 * y1) % p, -1, p) % p
    else:
        lam = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def point_neg(P, p):
    return None if P is None else (P[0], (-P[1]) % p)


def scalar_mul(k, P, p, a):
    R = None
    A = P
    while k:
        if k & 1:
            R = point_add(R, A, p, a)
        A = point_add(A, A, p, a)
        k >>= 1
    return R


def enumerate_affine_points(p, a, b):
    pts = []
    for x in range(p):
        rhs = (x * x * x + a * x + b) % p
        if rhs == 0:
            pts.append((x, 0))
        elif pow(rhs, (p - 1) // 2, p) == 1:
            y = sqrt_mod(rhs, p)
            pts.append((x, y))
            pts.append((x, (-y) % p))
    return pts


def bsgs_alpha(G, Q, n, p, a):
    m = math.isqrt(n) + 1
    tab = {}
    cur = None
    for j in range(m):
        tab.setdefault(cur, j)
        cur = point_add(cur, G, p, a)
    factor = point_neg(scalar_mul(m, G, p, a), p)
    cur = Q
    for i in range(m + 1):
        if cur in tab:
            return (i * m + tab[cur]) % n
        cur = point_add(cur, factor, p, a)
    raise RuntimeError("bsgs failed")


# ---------------------------------------------------------------------------
# Polynomials over F_p, low -> high
# ---------------------------------------------------------------------------

def ptrim(f, p):
    f = [c % p for c in f]
    while len(f) > 1 and f[-1] == 0:
        f.pop()
    return f


def poly_add(a, b, p):
    m = max(len(a), len(b))
    return ptrim([((a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)) % p
                  for i in range(m)], p)


def poly_sub(a, b, p):
    m = max(len(a), len(b))
    return ptrim([((a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0)) % p
                  for i in range(m)], p)


def poly_mul(a, b, p):
    a = ptrim(a, p)
    b = ptrim(b, p)
    if (len(a) == 1 and a[0] == 0) or (len(b) == 1 and b[0] == 0):
        return [0]
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    r[i + j] = (r[i + j] + x * y) % p
    return ptrim(r, p)


def poly_divmod(a, b, p):
    a = ptrim(a, p)
    b = ptrim(b, p)
    if len(b) == 1 and b[0] == 0:
        raise ZeroDivisionError("poly division by zero")
    if len(a) < len(b):
        return [0], a
    inv = pow(b[-1], -1, p)
    q = [0] * (len(a) - len(b) + 1)
    r = a[:]
    db = len(b) - 1
    while len(r) - 1 >= db and not (len(r) == 1 and r[0] == 0):
        d = len(r) - len(b)
        coef = r[-1] * inv % p
        q[d] = coef
        if coef:
            for i, c in enumerate(b):
                r[d + i] = (r[d + i] - coef * c) % p
        r = ptrim(r, p)
    return ptrim(q, p), r


def poly_monic(f, p):
    f = ptrim(f, p)
    if len(f) == 1 and f[0] == 0:
        return f
    inv = pow(f[-1], -1, p)
    return [(c * inv) % p for c in f]


def poly_gcd(a, b, p):
    a = ptrim(a, p)
    b = ptrim(b, p)
    while not (len(b) == 1 and b[0] == 0):
        _, r = poly_divmod(a, b, p)
        a, b = b, r
    return poly_monic(a, p)


def poly_powmod(base, exp, modpoly, p):
    modpoly = ptrim(modpoly, p)
    if len(modpoly) == 1:
        return [0]
    res = [1]
    base = poly_divmod(base, modpoly, p)[1]
    e = exp
    while e:
        if e & 1:
            res = poly_divmod(poly_mul(res, base, p), modpoly, p)[1]
        e >>= 1
        if e:
            base = poly_divmod(poly_mul(base, base, p), modpoly, p)[1]
    return ptrim(res, p)


def poly_eval(f, x, p):
    r = 0
    for c in reversed(f):
        r = (r * x + c) % p
    return r


def poly_div_linear(f, r, p):
    """Divide f by (x - r); return (quotient, remainder)."""
    f = ptrim(f, p)
    if len(f) == 1:
        return [0], f[0] % p
    d = len(f) - 1
    q = [0] * d
    q[d - 1] = f[d] % p
    for k in range(d - 1, 0, -1):
        q[k - 1] = (f[k] + r * q[k]) % p
    rem = (f[0] + r * q[0]) % p
    return ptrim(q, p), rem


def order_root(f, r, p):
    f = ptrim(f, p)
    if len(f) == 1 and f[0] == 0:
        return 10 ** 9
    cnt = 0
    cur = f[:]
    while poly_eval(cur, r, p) == 0:
        cur, _ = poly_div_linear(cur, r, p)
        cnt += 1
        if len(cur) == 1 and cur[0] == 0:
            return 10 ** 9
    return cnt


_SQRT_CACHE = {}


def sqrt_mod(a, p):
    """Tonelli-Shanks; returns a square root or None."""
    a %= p
    if a == 0:
        return 0
    if pow(a, (p - 1) // 2, p) != 1:
        return None
    if p % 4 == 3:
        return pow(a, (p + 1) // 4, p)
    if p not in _SQRT_CACHE:
        q, s = p - 1, 0
        while q % 2 == 0:
            q //= 2
            s += 1
        z = 2
        while pow(z, (p - 1) // 2, p) != p - 1:
            z += 1
        _SQRT_CACHE[p] = (q, s, z)
    q, s, z = _SQRT_CACHE[p]
    m, c, t, r = s, pow(z, q, p), pow(a, q, p), pow(a, (q + 1) // 2, p)
    while t != 1:
        i, tt = 1, t * t % p
        while tt != 1:
            tt = tt * tt % p
            i += 1
            if i == m:
                return None
        b = pow(c, 1 << (m - i - 1), p)
        m, c, t, r = i, b * b % p, t * b * b % p, r * b % p
    return r


def sqrt_mod_residue(a, p):
    """Square root of a known nonzero quadratic residue."""
    if p % 4 == 3:
        return pow(a, (p + 1) // 4, p)
    if p not in _SQRT_CACHE:
        q, s = p - 1, 0
        while q % 2 == 0:
            q //= 2
            s += 1
        z = 2
        while pow(z, (p - 1) // 2, p) != p - 1:
            z += 1
        _SQRT_CACHE[p] = (q, s, z)
    q, s, z = _SQRT_CACHE[p]
    m, c, t, r = s, pow(z, q, p), pow(a, q, p), pow(a, (q + 1) // 2, p)
    while t != 1:
        i, tt = 1, t * t % p
        while tt != 1:
            tt = tt * tt % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m, c, t, r = i, b * b % p, t * b * b % p, r * b % p
    return r


def split_linear_factors(g, p, rng):
    """g monic squarefree, product of linear factors over F_p."""
    g = poly_monic(g, p)
    dg = len(g) - 1
    if dg == 1:
        return [(-g[0] * pow(g[1], -1, p)) % p]
    for attempt in range(40):
        c = rng.randrange(1, p)
        t = poly_powmod([c, 1], (p - 1) // 2, g, p)
        t = poly_sub(t, [1], p)
        gg = poly_gcd(g, t, p)
        dgg = len(gg) - 1
        if 0 < dgg < dg:
            q, _ = poly_divmod(g, gg, p)
            return split_linear_factors(gg, p, rng) + split_linear_factors(q, p, rng)
    # deterministic fallback (small p)
    roots = [x for x in range(p) if poly_eval(g, x, p) == 0]
    return roots


def poly_roots(f, p, rng):
    """Return ([(root, multiplicity)], leftover_degree)."""
    f = ptrim(f, p)
    if len(f) == 1:
        return [], 0
    degf = len(f) - 1
    # gcd(f, x^p - x) is product of distinct F_p linear factors
    h = poly_powmod([0, 1], p, f, p)
    h = poly_sub(h, [0, 1], p)
    g = poly_gcd(f, h, p)
    s = len(g) - 1
    if s == 0:
        return [], degf
    roots = split_linear_factors(g, p, rng)
    out = []
    used = 0
    for r in sorted(set(roots)):
        cur = f[:]
        mult = 0
        while poly_eval(cur, r, p) == 0:
            cur, _ = poly_div_linear(cur, r, p)
            mult += 1
        out.append((r, mult))
        used += mult
    return out, degf - used


def equal_degree_split(h, d, p, rng):
    """h monic squarefree, product of irreducibles all of degree d."""
    h = poly_monic(h, p)
    dh = len(h) - 1
    if dh == d:
        return [h]
    for attempt in range(80):
        a = ptrim([rng.randrange(p) for _ in range(dh)], p)
        if len(a) - 1 <= 0:
            continue
        b = poly_powmod(a, (p ** d - 1) // 2, h, p)
        b = poly_sub(b, [1], p)
        g = poly_gcd(h, b, p)
        dg = len(g) - 1
        if 0 < dg < dh:
            q, _ = poly_divmod(h, g, p)
            return equal_degree_split(g, d, p, rng) + equal_degree_split(q, d, p, rng)
    # fallback: try deterministic shifts
    for c in range(1, p):
        a = [c, 1]
        b = poly_powmod(a, (p ** d - 1) // 2, h, p)
        b = poly_sub(b, [1], p)
        g = poly_gcd(h, b, p)
        dg = len(g) - 1
        if 0 < dg < dh:
            q, _ = poly_divmod(h, g, p)
            return equal_degree_split(g, d, p, rng) + equal_degree_split(q, d, p, rng)
    raise RuntimeError("equal_degree_split failed")


def factor_monic_squarefree(f, p, rng):
    """Factor monic squarefree f into monic irreducibles."""
    f = poly_monic(f, p)
    rem = f
    res = []
    d = 1
    while len(rem) - 1 >= 2 * d:
        xpd = poly_powmod([0, 1], p ** d, rem, p)
        h = poly_gcd(rem, poly_sub(xpd, [0, 1], p), p)
        dh = len(h) - 1
        if dh > 0:
            res.extend(equal_degree_split(h, d, p, rng))
            rem, _ = poly_divmod(rem, h, p)
            rem = poly_monic(rem, p)
        d += 1
    if len(rem) - 1 > 0:
        res.append(poly_monic(rem, p))
    return res


# ---------------------------------------------------------------------------
# Dense linear algebra over F_mod
# ---------------------------------------------------------------------------

def rref_null(rows, mod):
    """rows: list of rows (m x n). Return (rank, basis of right nullspace)."""
    if not rows:
        return 0, []
    A = [[v % mod for v in r] for r in rows]
    m = len(A)
    n = len(A[0])
    pivots = []
    rank = 0
    for col in range(n):
        pr = None
        for r in range(rank, m):
            if A[r][col] % mod:
                pr = r
                break
        if pr is None:
            continue
        A[rank], A[pr] = A[pr], A[rank]
        inv = pow(A[rank][col], -1, mod)
        A[rank] = [(v * inv) % mod for v in A[rank]]
        for r in range(m):
            if r != rank and A[r][col] % mod:
                f = A[r][col]
                Ar = A[r]
                Ap = A[rank]
                A[r] = [(Ar[c] - f * Ap[c]) % mod for c in range(n)]
        pivots.append(col)
        rank += 1
    pivot_set = set(pivots)
    free = [c for c in range(n) if c not in pivot_set]
    basis = []
    for fc in free:
        v = [0] * n
        v[fc] = 1
        for r, pc in enumerate(pivots):
            v[pc] = (-A[r][fc]) % mod
        basis.append(v)
    return rank, basis


# ---------------------------------------------------------------------------
# Plane-curve families on E: L(3d O), basis x^i and y x^j
#   d=2: conics (dim 6,  f=A deg<=3 + y B deg<=1)
#   d=3: cubics (dim 9,  f=A deg<=4 + y B deg<=3)
# ---------------------------------------------------------------------------

def curve_dims(d):
    return (3 * d) // 2, (3 * d - 3) // 2


def curve_feats(P, d, p):
    da, db = curve_dims(d)
    x, y = P
    row = []
    cur = 1
    for _ in range(da + 1):
        row.append(cur)
        cur = cur * x % p
    cur = 1
    for _ in range(db + 1):
        row.append(y * cur % p)
        cur = cur * x % p
    return row


def curve_basis(points, d, p):
    dim = 3 * d
    if not points:
        return [[1 if j == i else 0 for j in range(dim)] for i in range(dim)]
    rows = [curve_feats(P, d, p) for P in points]
    _, basis = rref_null(rows, p)
    assert len(basis) == dim - len(points), (len(basis), d, len(points))
    return basis


def curve_intersection_poly(c, d, a, b, p):
    da, db = curve_dims(d)
    A = c[:da + 1]
    B = c[da + 1:]
    AA = poly_mul(A, A, p)
    C = [b % p, a % p, 0, 1 % p]
    BB = poly_mul(C, poly_mul(B, B, p), p)
    return ptrim(poly_sub(AA, BB, p), p)


def make_curve(c, d):
    da, db = curve_dims(d)
    return c[:da + 1], c[da + 1:]


def map_residual_from_roots(c, d, roots_mult, baseF_points, Rdeg, p, a, b):
    """
    Given rational roots (x, mult_in_quotient) of R / prod_{P in baseF}(x-x_P),
    map them to residual intersection points of the curve with E.
    Returns list of (point_or_None, multiplicity), including O.
    """
    A, B = make_curve(c, d)
    base_by_x = {}
    for P in baseF_points:
        base_by_x.setdefault(P[0], []).append(P)
    res = []
    for (r, mq) in roots_mult:
        Av = poly_eval(A, r, p)
        Bv = poly_eval(B, r, p)
        if Bv != 0:
            y = (-Av * pow(Bv, -1, p)) % p
            res.append(((r, y), mq))
            continue
        if Av != 0:
            raise Degenerate("R root with B=0, A!=0")
        oA = order_root(A, r, p)
        oB = order_root(B, r, p)
        q = min(oA, oB)
        A1 = A[:]
        for _ in range(q):
            A1, rem = poly_div_linear(A1, r, p)
            assert rem == 0
        B1 = B[:]
        for _ in range(q):
            B1, rem = poly_div_linear(B1, r, p)
            assert rem == 0
        A1v = 0 if (len(A1) == 1 and A1[0] == 0) else poly_eval(A1, r, p)
        B1v = 0 if (len(B1) == 1 and B1[0] == 0) else poly_eval(B1, r, p)
        Cr = (r * r * r + a * r + b) % p
        base_here = base_by_x.get(r, [])
        total_here = 0
        if Cr == 0:
            # single 2-torsion point; quotient multiplicity is residual mult
            if mq > 0:
                res.append(((r, 0), mq))
                total_here = mq
        else:
            y = sqrt_mod(Cr, p)
            if y is None:
                # both points over x=r are conjugate over F_{p^2}: the
                # x-polynomial splits but the point divisor does not.
                raise NotSplitResidual(f"vertical conjugate pair at x={r}")
            Hplus = (A1v + y * B1v) % p
            Hminus = (A1v - y * B1v) % p
            # orders at P+ = (r,y) and P- = (r,-y)
            if Hplus != 0 and Hminus != 0:
                ord_plus = q
                ord_minus = q
            else:
                # one branch has higher tangency; multiplicity k is the order
                # of r in D(x)=A1^2 - C B1^2 (the other branch factor is nonzero)
                Cpoly = [b % p, a % p, 0, 1 % p]
                Dpoly = poly_sub(poly_mul(A1, A1, p),
                                 poly_mul(Cpoly, poly_mul(B1, B1, p), p), p)
                k = order_root(Dpoly, r, p)
                if k < 1:
                    raise RuntimeError("expected higher tangency root")
                if Hplus == 0:
                    ord_plus = q + k
                    ord_minus = q
                else:
                    ord_plus = q
                    ord_minus = q + k
            mp, mm = ord_plus, ord_minus
            for P in base_here:
                if P[1] % p == y:
                    mp -= 1
                elif P[1] % p == (-y) % p:
                    mm -= 1
                else:
                    raise RuntimeError("base point mismatch")
            if mp < 0 or mm < 0:
                raise RuntimeError("negative residual mult")
            if mp > 0:
                res.append(((r, y), mp))
                total_here += mp
            if mm > 0:
                res.append(((r, (-y) % p), mm))
                total_here += mm
        if total_here != mq:
            raise Degenerate(f"mult mismatch {total_here} vs {mq}")
    Om = 3 * d - Rdeg
    if Om > 0:
        res.append((None, Om))
    return res


def divisor_sum(res, p, a):
    S = None
    for P, m in res:
        if P is None:
            continue
        for _ in range(m):
            S = point_add(S, P, p, a)
    return S


def divisor_degree(res):
    return sum(m for _, m in res)


# ---------------------------------------------------------------------------
# Extension field arithmetic F_p[x]/(g), for algebraic-closure verification
# ---------------------------------------------------------------------------

class ExtField:
    def __init__(self, g, p):
        self.g = poly_monic(g, p)
        self.d = len(self.g) - 1
        self.p = p

    def zero(self):
        return tuple([0] * self.d)

    def one(self):
        return tuple([1] + [0] * (self.d - 1))

    def const(self, c):
        return tuple([c % self.p] + [0] * (self.d - 1))

    def is_zero(self, a):
        return all(x == 0 for x in a)

    def add(self, a, b):
        return tuple((x + y) % self.p for x, y in zip(a, b))

    def sub(self, a, b):
        return tuple((x - y) % self.p for x, y in zip(a, b))

    def neg(self, a):
        return tuple((-x) % self.p for x in a)

    def mul(self, a, b):
        prod = poly_mul(list(a), list(b), self.p)
        rem = poly_divmod(prod, self.g, self.p)[1]
        rem = rem + [0] * (self.d - len(rem))
        return tuple(rem[:self.d])

    def inv(self, a):
        r0 = self.g[:]
        r1 = ptrim(list(a), self.p)
        t0, t1 = [0], [1]
        while not (len(r1) == 1 and r1[0] == 0):
            q, r = poly_divmod(r0, r1, self.p)
            r0, r1 = r1, r
            t0, t1 = t1, poly_divmod(poly_sub(t0, poly_mul(q, t1, self.p), self.p),
                                     self.g, self.p)[1]
        if len(r0) != 1 or r0[0] == 0:
            raise ZeroDivisionError
        invc = pow(r0[0], -1, self.p)
        out = [(c * invc) % self.p for c in t0]
        out += [0] * (self.d - len(out))
        return tuple(out[:self.d])

    def pow(self, a, e):
        res = self.one()
        base = a
        while e:
            if e & 1:
                res = self.mul(res, base)
            e >>= 1
            if e:
                base = self.mul(base, base)
        return res

    def eval_poly(self, f, x):
        res = self.zero()
        for c in reversed(f):
            res = self.add(self.mul(res, x), self.const(c))
        return res


def ext_point_add(P, Q, F, a, b):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if F.is_zero(F.add(y1, y2)):
            return None
        num = F.add(F.mul(F.const(3), F.mul(x1, x1)), F.const(a))
        den = F.mul(F.const(2), y1)
        lam = F.mul(num, F.inv(den))
    else:
        lam = F.mul(F.sub(y2, y1), F.inv(F.sub(x2, x1)))
    x3 = F.sub(F.sub(F.mul(lam, lam), x1), x2)
    y3 = F.sub(F.mul(lam, F.sub(x1, x3)), y1)
    return (x3, y3)


def verify_divisor_sum_over_closure(c, d, Rpoly, p, a, b, rng):
    """
    Factor R=A^2-CB^2 into monic irreducibles over F_p (R squarefree) and
    sum all intersection points in E(F_{p^deg}) for each factor; assert O.
    Returns list of irreducible degrees.
    """
    R = poly_monic(Rpoly, p)
    degR = len(R) - 1
    if degR == 0:
        return []
    # squarefree check
    deriv = [(i * R[i]) % p for i in range(1, len(R))]
    g = poly_gcd(R, deriv, p)
    if len(g) - 1 > 0:
        raise Degenerate("R not squarefree")
    factors = factor_monic_squarefree(R, p, rng)
    A, B = make_curve(c, d)
    total = None
    degs = []
    for fac in factors:
        dd = len(fac) - 1
        degs.append(dd)
        if dd == 1:
            r = (-fac[0] * pow(fac[1], -1, p)) % p
            Av = poly_eval(A, r, p)
            Bv = poly_eval(B, r, p)
            if Bv == 0:
                raise Degenerate("B=0 at simple factor")
            y = (-Av * pow(Bv, -1, p)) % p
            total = point_add(total, (r, y), p, a)
            continue
        F = ExtField(fac, p)
        x = tuple([0, 1] + [0] * (dd - 2))
        # Frobenius conjugates: X, X^p, X^{p^2}, ... in F_p[X]/(fac)
        xp_list = poly_powmod([0, 1], p, fac, p)
        xp_list += [0] * (dd - len(xp_list))
        xp = tuple(xp_list[:dd])
        conj = x
        pts_sum = None
        for _ in range(dd):
            Av = F.eval_poly(A, conj)
            Bv = F.eval_poly(B, conj)
            if F.is_zero(Bv):
                raise Degenerate("B=0 at extension root")
            yv = F.neg(F.mul(Av, F.inv(Bv)))
            pts_sum = ext_point_add(pts_sum, (conj, yv), F, a, b)
            # compose conj with Frobenius: conj(X) -> conj(xp)
            val = F.zero()
            for cc in reversed(conj):
                val = F.add(F.mul(val, xp), F.const(cc))
            conj = val
        # pts_sum lies in E(F_p): coordinates constant
        if pts_sum is not None:
            xs, ys = pts_sum
            if any(xs[1:]) or any(ys[1:]):
                # still in F_p? Frobenius invariant => constants
                raise RuntimeError("factor sum not Frobenius invariant")
            total = point_add(total, (xs[0], ys[0]), p, a)
    if total is not None:
        raise AssertionError(f"divisor sum != O: {total}")
    return degs


# ---------------------------------------------------------------------------
# Fast special case: pencil of conics (or cubics) through m=3d-2 base points
# residual degree 2; complete enumeration of lambda in P^1(F_p) = F_p U {inf}
# ---------------------------------------------------------------------------

def make_sqrt_residue(p):
    if p % 4 == 3:
        e = (p + 1) // 4
        return lambda a: pow(a, e, p)
    # Tonelli-Shanks cached
    q, s = p - 1, 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    c0 = pow(z, q, p)

    def root(a):
        m, c, t, r = s, c0, pow(a, q, p), pow(a, (q + 1) // 2, p)
        while t != 1:
            i, tt = 1, t * t % p
            while tt != 1:
                tt = tt * tt % p
                i += 1
            b = pow(c, 1 << (m - i - 1), p)
            m, c, t, r = i, b * b % p, t * b * b % p, r * b % p
        return r
    return root


def enumerate_residual_pair_pencil(base_points, d, p, a, b, factor_base_set=None,
                                  verify=True):
    """
    Pencil of degree-d plane curves (d=2 conics: basis L(6O), m=4 base points;
    d=3 cubics: basis L(9O), m=7 base points) through m=3d-2 base points.
    Residual divisor relative to all base points has degree 2.
    Enumerates all lambda in F_p U {inf}, classifies the residual pair.
    Returns dict with counts, edges, verification.
    """
    m = len(base_points)
    assert m == 3 * d - 2
    basis = curve_basis(base_points, d, p)
    assert len(basis) == 2
    f0, f1 = basis
    # product of (x - x_i)
    Pbase = [1]
    for P in base_points:
        Pbase = poly_mul(Pbase, [(-P[0]) % p, 1], p)
    xmap = {P[0]: P for P in base_points}
    S = None
    for P in base_points:
        S = point_add(S, P, p, a)
    sqrt_res = make_sqrt_residue(p)
    stats = {"split2": 0, "double": 0, "linear": 0, "O2": 0, "inert": 0,
             "other": 0}
    edges = []          # (lambda, canonical residual tuple)
    residual_set = set()
    collisions = 0
    pure_F = 0
    touch_F = 0
    t0 = time.perf_counter()
    for lam in list(range(p)) + [None]:
        if lam is None:
            c = f1
        else:
            c = [(f0[k] + lam * f1[k]) % p for k in range(len(f0))]
        if not any(c):
            continue
        R = curve_intersection_poly(c, d, a, b, p)
        Rdeg = len(R) - 1
        Q, rem = poly_divmod(R, Pbase, p)
        if not (len(rem) == 1 and rem[0] == 0):
            raise AssertionError("base divisor does not divide intersection")
        Q = ptrim(Q, p)
        degq = len(Q) - 1
        # build roots with mult from quadratic (or lower) Q
        roots = []
        split = False
        if degq == 0:
            split = True
            stats["O2"] += 1
        elif degq == 1:
            r0 = (-Q[0] * pow(Q[1], -1, p)) % p
            roots = [(r0, 1)]
            split = True
            stats["linear"] += 1
        elif degq == 2:
            c0, c1, c2 = Q[0], Q[1], Q[2]
            disc = (c1 * c1 - 4 * c2 * c0) % p
            if disc == 0:
                r0 = (-c1 * pow((2 * c2) % p, -1, p)) % p
                roots = [(r0, 2)]
                split = True
                stats["double"] += 1
            else:
                leg = pow(disc, (p - 1) // 2, p)
                if leg != 1:
                    stats["inert"] += 1
                    split = False
                else:
                    sq = sqrt_res(disc)
                    inv = pow((2 * c2) % p, -1, p)
                    r1 = ((-c1 + sq) * inv) % p
                    r2 = ((-c1 - sq) * inv) % p
                    roots = [(r1, 1), (r2, 1)]
                    split = True
        else:
            raise AssertionError("quotient degree > 2")
        if not split:
            continue
        res = map_residual_from_roots(c, d, roots, base_points, Rdeg, p, a, b)
        if divisor_degree(res) != 2:
            raise AssertionError(f"residual degree {divisor_degree(res)}")
        if verify:
            tsum = divisor_sum(res, p, a)
            if tsum != point_neg(S, p):
                raise AssertionError(
                    f"residual pair does not sum to -S: lam={lam} roots={roots} "
                    f"res={res} sum={tsum} -S={point_neg(S, p)} Qdeg={degq}")
        # canonical multiset sorted: finite points sorted, None last
        flat = []
        for P, mu in res:
            flat.extend([P] * mu)
        flat.sort(key=lambda z: (z is None, z))
        key = tuple(flat)
        if key in residual_set:
            collisions += 1
        residual_set.add(key)
        edges.append((lam, key))
        # factor-base incidence (if factor_base_set given)
        if factor_base_set is not None:
            inF = sum(1 for z in flat if z is not None and z in factor_base_set)
            if inF > 0:
                touch_F += 1
            if inF == 2:
                pure_F += 1
    # above stats split2 not incremented; recompute from edges categories:
    # classify edges by shape
    split2 = sum(1 for _, key in edges if key[0] is not None and key[1] is not None
                 and key[0] != key[1])
    stats["split2"] = split2
    dt = time.perf_counter() - t0
    # direct pair set {X, S-X} for all affine X plus O?  X in E(F_p) including O
    return {
        "lam_total": p + 1,
        "stats": stats,
        "edges": edges,
        "n_edges": len(edges),
        "distinct_residual": len(residual_set),
        "collisions": collisions,
        "pure_F": pure_F,
        "touch_F": touch_F,
        "S": S,
        "time": dt,
        "basis": basis,
    }


# ---------------------------------------------------------------------------
# General conic pencil through k < 4 factor-base points
# ---------------------------------------------------------------------------

def build_generic_pencil_through_k(factor_points, p, a, b, rng, d=2):
    """
    Random pencil {f0 + lambda f1, f1} inside the linear system of degree-d
    plane curves through k factor points on E.

    Note: two plane conics through k E-points still intersect in 4 plane
    points, but the other 4-k intersection points are generically OFF the
    curve E.  Restricted to E, the pencil has base divisor just the k given
    points (and O additionally if both conics pass through O), so the moving
    residual divisor has degree 6-k (for conics).
    """
    k = len(factor_points)
    basis = curve_basis(factor_points, d, p)
    dim = len(basis)
    assert dim == 3 * d - k
    da, db = curve_dims(d)
    for _trial in range(400):
        co0 = [rng.randrange(p) for _ in range(dim)]
        co1 = [rng.randrange(p) for _ in range(dim)]
        f0 = [sum(co0[i] * basis[i][j] for i in range(dim)) % p
              for j in range(len(basis[0]))]
        f1 = [sum(co1[i] * basis[i][j] for i in range(dim)) % p
              for j in range(len(basis[0]))]
        if not any(f0) or not any(f1):
            continue
        if not rank_two(f0, f1, p):
            continue
        A0, B0 = make_curve(f0, d)
        A1, B1 = make_curve(f1, d)
        if A0[da] % p == 0 and A1[da] % p == 0:
            continue  # both pass through O: O is an extra fixed base point
        return {"k": k, "f0": f0, "f1": f1,
                "factor_points": list(factor_points)}
    raise RuntimeError("could not build generic pencil")


def rank_two(f, g, p):
    """True iff f,g are linearly independent over F_p."""
    if not any(f) or not any(g):
        return False
    # find first nonzero coord in f; check g not scalar multiple
    i0 = next(i for i, v in enumerate(f) if v % p)
    if g[i0] % p == 0:
        return True
    lam = (g[i0] * pow(f[i0], -1, p)) % p
    return any((g[j] - lam * f[j]) % p != 0 for j in range(len(f)))


def enumerate_generic_pencil_splitting(pencil, p, a, b, factor_base_set=None):
    """
    Enumerate lambda in F_p U {inf} for a generic pencil through k factor
    points.  Counts fully split residual divisors of degree 6-k.
    """
    factor_points = pencil["factor_points"]
    k = len(factor_points)
    d = 2
    f0, f1 = pencil["f0"], pencil["f1"]
    Qbase = [1]
    for P in factor_points:
        Qbase = poly_mul(Qbase, [(-P[0]) % p, 1], p)
    residual_set = set()
    collisions = 0
    n_edges = 0
    split_full = 0
    pure_F = 0
    touch_F = 0
    Sk = None
    for P in factor_points:
        Sk = point_add(Sk, P, p, a)
    negSk = point_neg(Sk, p)
    degenerate = 0
    for lam in list(range(p)) + [None]:
        if lam is None:
            c = f1
        else:
            c = [(f0[j] + lam * f1[j]) % p for j in range(len(f0))]
        if not any(c):
            continue
        R = curve_intersection_poly(c, d, a, b, p)
        Rdeg = len(R) - 1
        Q, rem = poly_divmod(R, Qbase, p)
        if not (len(rem) == 1 and rem[0] == 0):
            raise AssertionError("factor base divisor not dividing")
        Q = ptrim(Q, p)
        degq = len(Q) - 1
        roots, leftover = poly_roots(Q, p, _rng_global)
        if leftover != 0:
            continue
        if sum(mu for _, mu in roots) != degq:
            continue
        try:
            res = map_residual_from_roots(c, d, roots, factor_points, Rdeg, p, a, b)
        except Degenerate:
            degenerate += 1
            continue
        except NotSplitResidual:
            continue
        if divisor_degree(res) != 6 - k:
            raise AssertionError(f"residual degree {divisor_degree(res)} != {6-k}")
        if divisor_sum(res, p, a) != negSk:
            raise AssertionError("relation sum != O")
        flat = []
        for P, mu in res:
            flat.extend([P] * mu)
        flat.sort(key=lambda z: (z is None, z))
        key = tuple(flat)
        if key in residual_set:
            collisions += 1
        residual_set.add(key)
        n_edges += 1
        split_full += 1
        if factor_base_set is not None:
            inF = sum(1 for z in flat if z is not None and z in factor_base_set)
            if inF > 0:
                touch_F += 1
            if inF == 6 - k:
                pure_F += 1
    return {"lam_total": p + 1, "n_edges": n_edges, "split_full": split_full,
            "distinct_residual": len(residual_set), "collisions": collisions,
            "enumerated": True, "pure_F": pure_F, "touch_F": touch_F,
            "degenerate": degenerate}


_rng_global = random.Random(SEED + 7)


# ---------------------------------------------------------------------------
# Hypergraph builder and large-prime elimination
# ---------------------------------------------------------------------------

def build_hypergraph_from_edges(edges, factor_base, lp_universe, n):
    """
    edges: list of (quad_indices_list_or_points, residual_points_multiset)
      where residual may include None (O) or factor-base points.
    Returns LP incidence matrix M (V_LP x E) and F-label vectors Fvec (E x B).
    """
    Fidx = {P: i for i, P in enumerate(factor_base)}
    Fset = set(factor_base)
    LPidx = {P: i for i, P in enumerate(lp_universe)}
    V = len(lp_universe)
    B = len(factor_base)
    E = len(edges)
    M = [[0] * E for _ in range(V)]
    Fvec = []
    for e, (quad_pts, res) in enumerate(edges):
        fv = [0] * B
        for P in quad_pts:
            if P in Fidx:
                fv[Fidx[P]] = (fv[Fidx[P]] + 1) % n
        for P in res:
            if P is None:
                continue
            if P in Fset:
                fv[Fidx[P]] = (fv[Fidx[P]] + 1) % n
            elif P in LPidx:
                v = LPidx[P]
                M[v][e] = (M[v][e] + 1) % n
            else:
                raise KeyError("point neither F nor LP")
        Fvec.append(fv)
    return M, Fvec


def analyze_hypergraph(M, Fvec, B, n, F_logs=None, G_index=None, Q_index=None,
                       G_point=None, Q_point=None, p=None, a=None):
    rankL, null = rref_null(M, n)
    frows = []
    for c in null:
        fr = [0] * B
        for e, ce in enumerate(c):
            if ce:
                fv = Fvec[e]
                for j in range(B):
                    fr[j] = (fr[j] + ce * fv[j]) % n
        if any(fr):
            frows.append(fr)
    if frows:
        img_dim, _ = rref_null(frows, n)
    else:
        img_dim = 0
    true_ok = None
    if F_logs is not None:
        true_ok = all(sum(row[j] * F_logs[j] for j in range(B)) % n == 0
                      for row in frows)
    solved = None
    rec_alpha = None
    if frows and img_dim == B - 1 and G_index is not None and Q_index is not None:
        _, nb = rref_null(frows, n)
        if nb:
            vec = nb[0]
            if vec[G_index] != 0:
                inv = pow(vec[G_index], -1, n)
                vec = [(x * inv) % n for x in vec]
                rec_alpha = vec[Q_index]
                solved = (scalar_mul(rec_alpha, G_point, p, a) == Q_point)
    return {
        "E": len(M[0]) if M else 0, "V": len(M),
        "rankL": rankL, "nullity": len(null), "imgF": img_dim,
        "true_ok": true_ok, "solved": solved, "alpha": rec_alpha,
        "n_frows": len(frows), "frows": frows,
    }


def cyclic_matching_edges(n, Flogs, quads_idx, include_quad_labels=True):
    """
    Random cyclic group Z/n control.  Vertices are all residues 0..n-1
    (0 = O).  Flogs: distinct nonzero logs of factor base.  For each quad
    (indices into Flogs), S = -sum(logs) mod n, and all pairs {x, S-x}
    (with loop double multiplicity) form the matching.  Returns edges as
    (quad_logs_or_indices, residual_logs_multiset).
    """
    Fset = set(Flogs)
    edges = []
    for qi, qidx in enumerate(quads_idx):
        S = (-sum(Flogs[j] for j in qidx)) % n
        quad_logs = [Flogs[j] for j in qidx]
        seen = set()
        for x in range(n):
            y = (S - x) % n
            key = (x, y) if x <= y else (y, x)
            if key in seen:
                continue
            seen.add(key)
            if x == y:
                res = (x, x)
            else:
                res = (x, y)
            edges.append((qi, quad_logs, res))
    return edges


# ---------------------------------------------------------------------------
# Main experiments
# ---------------------------------------------------------------------------

def prep_fixture(fix):
    name, p, a, b, n, G, Q = fix
    if Q is None:
        alpha = 17
        Q = scalar_mul(alpha, G, p, a)
    else:
        alpha = bsgs_alpha(G, Q, n, p, a)
    pts = enumerate_affine_points(p, a, b)
    assert len(pts) == n - 1, (name, len(pts), n)
    assert scalar_mul(n, G, p, a) is None
    assert scalar_mul(alpha, G, p, a) == Q
    logs = {}
    cur = None
    for k in range(n):
        logs[cur] = k
        cur = point_add(cur, G, p, a)
    assert len(logs) == n
    return {"name": name, "p": p, "a": a, "b": b, "n": n, "G": G, "Q": Q,
            "alpha": alpha, "pts": pts, "logs": logs}


def sample_factor_base(fx, B, rng, include_GQ=True):
    pts = fx["pts"]
    by_x = {}
    for P in pts:
        by_x.setdefault(P[0], []).append(P)
    xs = list(by_x.keys())
    rng.shuffle(xs)
    F = []
    used_pts = set()

    def add_point_fixed(P):
        if P is None:
            return
        if P[0] not in [X[0] for X in F]:
            F.append(P)
            used_pts.add(P)

    if include_GQ:
        add_point_fixed(fx["G"])
        add_point_fixed(fx["Q"])
    for x in xs:
        if len(F) >= B:
            break
        choices = by_x[x]
        P = choices[rng.randrange(len(choices))]
        if x in [X[0] for X in F]:
            continue
        F.append(P)
    assert len(F) == B
    return F


def quad_ok(Q, fx):
    p, a, n = fx["p"], fx["a"], fx["n"]
    if len({P[0] for P in Q}) != 4:
        return False
    for i in range(4):
        S3 = None
        for j in range(4):
            if j != i:
                S3 = point_add(S3, Q[j], p, a)
        if S3 is None:
            return False
    S4 = None
    for P in Q:
        S4 = point_add(S4, P, p, a)
    if S4 is None:
        return False
    return True


def pick_quads(F, count, fx, rng):
    quads = []
    seen = set()
    tries = 0
    while len(quads) < count and tries < 10000:
        tries += 1
        idx = tuple(sorted(rng.sample(range(len(F)), 4)))
        if idx in seen:
            continue
        Q = [F[i] for i in idx]
        if not quad_ok(Q, fx):
            continue
        seen.add(idx)
        quads.append((idx, Q))
    if len(quads) < count:
        raise RuntimeError("could not pick quads")
    return quads


def canonical_residual_from_edges(edges):
    s = set()
    for lam, key in edges:
        s.add(key)
    return s


def main():
    t_start = time.perf_counter()
    rng = random.Random(SEED)
    print("=" * 78)
    print("Incidence geometry toy experiment: conic/cubic pencils on toy ECDLP curves")
    print("=" * 78)
    print()
    print("[0] Fixtures (alpha solved via BSGS for display)")
    fixtures = {}
    for fix in FIXTURES:
        fx = prep_fixture(fix)
        fixtures[fx["name"]] = fx
        print(f"{fx['name']:5s} p={fx['p']:6d} a={fx['a']:6d} b={fx['b']:6d} "
              f"n={fx['n']:6d} #E(Fp)={len(fx['pts'])+1:6d} "
              f"G={fx['G']} Q={fx['Q']} alpha={fx['alpha']}")
    print()

    # =====================================================================
    print("=" * 78)
    print("[1] Conic arithmetic and divisor-sum verification")
    print("=" * 78)
    print("Curve family L(6O): f = A(x) + y B(x), deg A <= 3, deg B <= 1.")
    print("Intersection polynomial: R(x) = A(x)^2 - (x^3 + a x + b) B(x)^2.")
    print("For each random squarefree conic, R is factored into irreducibles;")
    print("each irreducible factor's conjugates are summed over F_{p^deg}")
    print("using extension-field EC arithmetic; the total must be O, and")
    print("finite zeros + O multiplicity must total 6.")
    print()

    for fname in ("T101", "T211", "T1009"):
        fx = fixtures[fname]
        p, a, b = fx["p"], fx["a"], fx["b"]
        n_ver = 24 if fname != "T1009" else 12
        degree_hist = {}
        verified = 0
        attempts = 0
        while verified < n_ver and attempts < n_ver * 10:
            attempts += 1
            c = [rng.randrange(p) for _ in range(6)]
            if not any(c):
                continue
            R = curve_intersection_poly(c, 2, a, b, p)
            if len(R) - 1 != 6:
                continue
            deriv = [(i * R[i]) % p for i in range(1, len(R))]
            if len(poly_gcd(R, deriv, p)) - 1 > 0:
                continue
            try:
                degs = verify_divisor_sum_over_closure(c, 2, R, p, a, b, rng)
            except Degenerate:
                continue
            verified += 1
            for dd in degs:
                degree_hist[dd] = degree_hist.get(dd, 0) + 1
        print(f"{fname:5s} extension-sum verified={verified}/{verified} "
              f"(sampled {attempts}); irreducible factor degree histogram={dict(sorted(degree_hist.items()))}")

    print()
    print("Random split-conic / random polynomial splitting control (all 6 points rational):")
    print("Sampling random squarefree conics and random monic degree-6 polynomials;")
    print("'full split' means all 6 intersection points / all 6 roots lie in F_p.")
    for fname, N in (("T101", 3000), ("T211", 3000), ("T1009", 900)):
        fx = fixtures[fname]
        p, a, b, n = fx["p"], fx["a"], fx["b"], fx["n"]
        split_conic = 0
        split_poly = 0
        sqf = 0
        attempts = 0
        while sqf < N and attempts < N * 5:
            attempts += 1
            c = [rng.randrange(p) for _ in range(6)]
            if not any(c):
                continue
            R = curve_intersection_poly(c, 2, a, b, p)
            if len(R) - 1 != 6:
                continue
            deriv = [(i * R[i]) % p for i in range(1, len(R))]
            if len(poly_gcd(R, deriv, p)) - 1 > 0:
                continue
            sqf += 1
            roots, leftover = poly_roots(R, p, rng)
            if leftover == 0 and sum(mu for _, mu in roots) == 6:
                split_conic += 1
        for _ in range(N):
            f = [rng.randrange(p) for _ in range(6)] + [1]
            roots, leftover = poly_roots(f, p, rng)
            if leftover == 0 and sum(mu for _, mu in roots) == 6:
                split_poly += 1
        print(f"{fname:5s} N={N}: conic_full_split={split_conic} "
              f"(freq={split_conic/N:.5f}), random_poly_full_split={split_poly} "
              f"(freq={split_poly/N:.5f}); 1/6!={1/720:.5f}")
    print()

    # =====================================================================
    print("=" * 78)
    print("[2] k=4 conic pencils: complete lambda enumeration and structure")
    print("=" * 78)
    print("Pencil through 4 factor-base points: p+1 parameters lambda in P^1(F_p).")
    print("Residual pair is the degree-2 divisor residual to the 4 base points.")
    print("Categories: split2 (2 distinct rational pts), double (2P), linear (P+O),")
    print("O2 (2O), inert (conjugate pair in F_{p^2}).")
    print()

    k4_results = {}
    for fname in ("T101", "T211", "T1009", "T16", "T20"):
        fx = fixtures[fname]
        p, a, b, n = fx["p"], fx["a"], fx["b"], fx["n"]
        F = sample_factor_base(fx, 6, rng, include_GQ=True)
        Fset = set(F)
        quad = pick_quads(F, 1, fx, rng)[0][1]
        res = enumerate_residual_pair_pencil(quad, 2, p, a, b,
                                             factor_base_set=Fset, verify=True)
        S = res["S"]
        Tsum = point_neg(S, p)  # residual pairs satisfy X + Y = -S
        # direct group pair set {X, Tsum - X} for X in E(F_p) (including O)
        direct_rational = set()
        all_group = [None] + fx["pts"]
        for X in all_group:
            Y = point_add(Tsum, point_neg(X, p), p, a)
            pair = tuple(sorted([X, Y], key=lambda z: (z is None, z)))
            direct_rational.add(pair)
        pencil_set = set(key for _, key in res["edges"])
        matches = (pencil_set == direct_rational)
        st = res["stats"]
        # count exact categories from edges
        cat_split2 = 0
        cat_double = 0
        cat_linear = 0
        cat_O2 = 0
        for lam, key in res["edges"]:
            a0, a1 = key
            if a0 is None and a1 is None:
                cat_O2 += 1
            elif a0 is None or a1 is None:
                cat_linear += 1
            elif a0 == a1:
                cat_double += 1
            else:
                cat_split2 += 1
        inert = res["lam_total"] - res["n_edges"]
        print(f"{fname:5s} p={p:6d} n={n:6d} S={S} lam_total={res['lam_total']:6d}")
        print(f"      rational={(res['n_edges']):6d} split2={cat_split2:6d} "
              f"double={cat_double} linear={cat_linear} O2={cat_O2} inert={inert:6d}")
        print(f"      distinct_residual={res['distinct_residual']:6d} "
              f"collisions={res['collisions']} "
              f"matches_direct_pairs={matches} "
              f"direct_pair_count={len(direct_rational)} "
              f"pure_F_edges={res['pure_F']} touch_F_edges={res['touch_F']} "
              f"time={res['time']:.3f}s")
        k4_results[fname] = {"fx": fx, "F": F, "res": res, "S": S,
                             "direct": direct_rational}

    print()
    print("Structural check: pencil rational residual pairs vs {(n+1)/2} direct pairs {X,S-X}:")
    for fname in ("T101", "T211", "T1009", "T16", "T20"):
        r = k4_results[fname]
        fx = r["fx"]
        n = fx["n"]
        print(f"  {fname:5s}: rational_edges={r['res']['n_edges']} "
              f"(n+1)/2={(n+1)//2} equal={r['res']['n_edges'] == (n+1)//2} "
              f"distinct_pairs={r['res']['distinct_residual']} "
              f"pencil_minus_direct={len(set(k for _,k in r['res']['edges']) - r['direct'])}")
    print()

    # =====================================================================
    print("=" * 78)
    print("[3] Large-prime elimination in the k=4 hypergraph (T101, T211)")
    print("=" * 78)
    print("Hypergraph vertices: B factor-base points + V_LP large primes")
    print("(all affine points outside F; O is identity and dropped).")
    print("Each split pencil edge: 4 F-points (the quad) + 2 residual LP points.")
    print("Eliminate LP columns by row-reducing the LP-incidence matrix; the")
    print("image of its kernel in F_n^B gives independent relations among F logs.")
    print()

    elimination_results = {}
    for fname in ("T101", "T211"):
        fx = fixtures[fname]
        p, a, b, n = fx["p"], fx["a"], fx["b"], fx["n"]
        Bsz = 6
        F = sample_factor_base(fx, Bsz, rng, include_GQ=True)
        Fset = set(F)
        Fidx = {P: i for i, P in enumerate(F)}
        logsF = [fx["logs"][P] for P in F]
        lp_universe = [P for P in fx["pts"] if P not in Fset]
        quads = pick_quads(F, 3, fx, rng)
        print(f"--- {fname}: p={p} n={n} B={Bsz} F={F} logs={logsF} ---")
        all_edges_by_q = []
        for M in (1, 2, 3):
            # build edges from first M quads
            edges_quad = []
            for qi in range(M):
                qidx, Q = quads[qi]
                pres = enumerate_residual_pair_pencil(Q, 2, p, a, b,
                                                      factor_base_set=Fset, verify=True)
                for lam, key in pres["edges"]:
                    edges_quad.append((Q, list(key)))
            # keep only M-quad edge set each time (rebuild cost small)
            Mmat, Fvec = build_hypergraph_from_edges(edges_quad, F, lp_universe, n)
            an = analyze_hypergraph(Mmat, Fvec, Bsz, n, F_logs=logsF,
                                    G_index=0, Q_index=1, G_point=fx["G"],
                                    Q_point=fx["Q"], p=p, a=a)
            evals = M * (p + 1)
            print(f"  M={M}: evals={evals:4d} E={an['E']:4d} V_LP={an['V']:4d} "
                  f"rankL={an['rankL']:4d} nullity={an['nullity']:3d} "
                  f"imgF={an['imgF']}/{Bsz-1} true={an['true_ok']} "
                  f"solved={an['solved']} alpha={an['alpha']} "
                  f"rel/eval={an['imgF']/evals:.4f}")
            if M == 2:
                elimination_results[fname] = {
                    "fx": fx, "F": F, "quads": quads[:2], "E": an["E"],
                    "V": an["V"], "an": an, "logsF": logsF,
                }
        # controls for M=2
        M = 2
        qidx_pair = [quads[0][0], quads[1][0]]
        # (a) random cyclic group control: random distinct nonzero logs, same quads
        ctrl = None
        for _try in range(5):
            rng_c = random.Random(SEED + 500 + len(fname))
            Flogs_rand = rng_c.sample(range(1, n), Bsz)
            # use same quad index patterns
            edges_c = cyclic_matching_edges(n, Flogs_rand, qidx_pair)
            Fset_c = set(Flogs_rand)
            lp_c = [x for x in range(n) if x not in Fset_c and x != 0]
            lp_map = {x: i for i, x in enumerate(lp_c)}
            Vc = len(lp_c)
            Ec = len(edges_c)
            Mc = [[0] * Ec for _ in range(Vc)]
            Fv_c = []
            for e, (qi, quad_logs, res_logs) in enumerate(edges_c):
                fv = [0] * Bsz
                for j in qidx_pair[qi]:
                    fv[j] = (fv[j] + 1) % n
                for x in res_logs:
                    if x in Fset_c:
                        j = Flogs_rand.index(x)
                        fv[j] = (fv[j] + 1) % n
                    elif x != 0:
                        Mc[lp_map[x]][e] = (Mc[lp_map[x]][e] + 1) % n
                Fv_c.append(fv)
            anc = analyze_hypergraph(Mc, Fv_c, Bsz, n, F_logs=Flogs_rand)
            ctrl = (Ec, Vc, anc)
            break
        Ec, Vc, anc = ctrl
        print(f"  control cyclic-group matching (M=2, random logs): "
              f"E={Ec} V_LP={Vc} rankL={anc['rankL']} nullity={anc['nullity']} "
              f"imgF={anc['imgF']}/{Bsz-1} true={anc['true_ok']}")

        # (b) random 2-uniform hypergraph same E,V,B: random LP pairs, fixed quads
        r = elimination_results[fname]
        E0, V0 = r["E"], r["V"]
        rng_h = random.Random(SEED + 900 + len(fname))
        Mrh = [[0] * E0 for _ in range(V0)]
        Frh = []
        for e in range(E0):
            qi = e % 2
            for _ in range(2):
                v = rng_h.randrange(V0)
                Mrh[v][e] = (Mrh[v][e] + 1) % n
            fv = [0] * Bsz
            for j in qidx_pair[qi]:
                fv[j] = (fv[j] + 1) % n
            Frh.append(fv)
        anrh = analyze_hypergraph(Mrh, Frh, Bsz, n, F_logs=logsF)
        print(f"  control random 2-LP hypergraph same E,V (fixed quads): "
              f"E={E0} V_LP={V0} rankL={anrh['rankL']} nullity={anrh['nullity']} "
              f"imgF={anrh['imgF']}/{Bsz-1} true={anrh['true_ok']}")

        # (c) random 2-LP hypergraph with random F-labels (4 random F points)
        rng_h2 = random.Random(SEED + 1300 + len(fname))
        Mrh2 = [[0] * E0 for _ in range(V0)]
        Frh2 = []
        for e in range(E0):
            for _ in range(2):
                v = rng_h2.randrange(V0)
                Mrh2[v][e] = (Mrh2[v][e] + 1) % n
            fv = [0] * Bsz
            for _ in range(4):
                j = rng_h2.randrange(Bsz)
                fv[j] = (fv[j] + 1) % n
            Frh2.append(fv)
        anrh2 = analyze_hypergraph(Mrh2, Frh2, Bsz, n, F_logs=logsF)
        print(f"  control random 2-LP hypergraph same E,V (random F labels): "
              f"E={E0} V_LP={V0} rankL={anrh2['rankL']} nullity={anrh2['nullity']} "
              f"imgF={anrh2['imgF']}/{Bsz-1} true={anrh2['true_ok']}")
        print()

    # =====================================================================
    print("=" * 78)
    print("[4] Pencils through k=1,2,3,4 factor-base points: splitting")
    print("=" * 78)
    print("Generic random pencil in the linear system of conics through k")
    print("factor-base points.  Restricted to E, the base locus is the k factor")
    print("points (the other 4-k plane intersection points of two conics are")
    print("generically off E).  The moving residual divisor has degree 6-k;")
    print("lambda is enumerated in P^1(F_p), and a parameter is fully split")
    print("when all 6-k residual points are rational.")
    print()

    pencil_k_summary = {}
    for fname in ("T101", "T211", "T1009"):
        fx = fixtures[fname]
        p, a, b, n = fx["p"], fx["a"], fx["b"], fx["n"]
        F = sample_factor_base(fx, 6, rng, include_GQ=True)
        Fset = set(F)
        n_penc = 4 if fname != "T1009" else 2
        print(f"--- {fname}: p={p} n={n} B=6, {n_penc} random pencils per k ---")
        for k in (1, 2, 3, 4):
            tot_lam = 0
            tot_split = 0
            tot_distinct = 0
            tot_coll = 0
            for pi in range(n_penc):
                if k == 4:
                    q = pick_quads(F, 1, fx, rng)[0][1]
                    pres = enumerate_residual_pair_pencil(q, 2, p, a, b,
                                                          factor_base_set=Fset,
                                                          verify=True)
                    tot_lam += pres["lam_total"]
                    tot_split += pres["n_edges"]
                    tot_distinct += pres["distinct_residual"]
                    tot_coll += pres["collisions"]
                else:
                    fp = rng.sample(F, k)
                    pen = build_generic_pencil_through_k(fp, p, a, b, rng, d=2)
                    out = enumerate_generic_pencil_splitting(pen, p, a, b,
                                                             factor_base_set=Fset)
                    tot_lam += out["lam_total"]
                    tot_split += out["split_full"]
                    tot_distinct += out["distinct_residual"]
                    tot_coll += out["collisions"]
            dres = 6 - k
            inv_fact = 1.0 / math.factorial(dres)
            frac = tot_split / tot_lam if tot_lam else 0.0
            pencil_k_summary[(fname, k)] = {
                "lam": tot_lam, "split": tot_split, "frac": frac,
                "n_penc": n_penc, "distinct": tot_distinct, "coll": tot_coll,
            }
            print(f"  k={k}: pencils={n_penc} lambda_total={tot_lam:5d} "
                  f"full_split={tot_split:5d} freq={frac:.5f} "
                  f"vs 1/{dres}!={inv_fact:.5f} "
                  f"distinct_res={tot_distinct:5d} collisions={tot_coll}")
        print()

    # =====================================================================
    print("=" * 78)
    print("[5] Random (non-pencil) conics through k factor-base points")
    print("=" * 78)
    print("Each sample is a uniformly random conic in the (6-k)-dimensional")
    print("linear system through k fixed factor-base points; its residual")
    print("divisor to those k points has degree 6-k.  Full splitting probability")
    print("should be ~1/(6-k)! (Galois group S_{6-k}).")
    print("The projective parameter space has |P^{5-k}(F_p)| points; collisions")
    print("here are repeated samples of the same projective conic (for fixed k")
    print("base points the residual divisor uniquely determines the conic, so")
    print("distinct conics never share a residual divisor).  For k=4 the linear")
    print("system is a pencil P^1 (size p+1), so repeated draws are frequent.")
    print()

    random_conic_summary = {}
    for fname in ("T101", "T211", "T1009"):
        fx = fixtures[fname]
        p, a, b, n = fx["p"], fx["a"], fx["b"], fx["n"]
        F = sample_factor_base(fx, 6, rng, include_GQ=True)
        N = 2500 if fname != "T1009" else 700
        print(f"--- {fname}: p={p} n={n} N={N} samples per k ---")
        for k in (0, 1, 2, 3, 4):
            fp = F[:k]
            basis = curve_basis(fp, 2, p)
            dim = len(basis)
            Qbase = [1]
            for P in fp:
                Qbase = poly_mul(Qbase, [(-P[0]) % p, 1], p)
            split_full = 0
            deg_rows = 0
            collisions = 0
            res_set = set()
            degenerate = 0
            Sk = None
            for P in fp:
                Sk = point_add(Sk, P, p, a)
            negSk = point_neg(Sk, p)
            for _ in range(N):
                while True:
                    co = [rng.randrange(p) for _ in range(dim)]
                    if any(co):
                        break
                c = [sum(co[i] * basis[i][j] for i in range(dim)) % p
                     for j in range(len(basis[0]))]
                if not any(c):
                    continue
                R = curve_intersection_poly(c, 2, a, b, p)
                Rdeg = len(R) - 1
                Q, rem = poly_divmod(R, Qbase, p)
                if not (len(rem) == 1 and rem[0] == 0):
                    degenerate += 1
                    continue
                Q = ptrim(Q, p)
                degq = len(Q) - 1
                if degq != 6 - k:
                    # pole order deficit: O in residual; still fine if shorter
                    pass
                roots, leftover = poly_roots(Q, p, rng)
                deg_rows += degq
                if leftover != 0 or sum(mu for _, mu in roots) != degq:
                    continue
                try:
                    res = map_residual_from_roots(c, 2, roots, fp, Rdeg, p, a, b)
                except Degenerate:
                    degenerate += 1
                    continue
                except NotSplitResidual:
                    continue
                if divisor_degree(res) != 6 - k:
                    raise AssertionError("residual degree mismatch")
                if divisor_sum(res, p, a) != negSk:
                    raise AssertionError("relation sum != O")
                flat = []
                for P, mu in res:
                    flat.extend([P] * mu)
                flat.sort(key=lambda z: (z is None, z))
                key = tuple(flat)
                if key in res_set:
                    collisions += 1
                res_set.add(key)
                split_full += 1
            dres = 6 - k
            inv_fact = 1.0 / math.factorial(dres)
            freq = split_full / N
            space_size = (p ** (6 - k) - 1) // (p - 1)
            random_conic_summary[(fname, k)] = {
                "N": N, "split": split_full, "freq": freq,
                "expected": N * inv_fact,
            }
            print(f"  k={k} d={dres}: N={N} full_split={split_full} "
                  f"freq={freq:.5f} expected_freq=1/{dres}!={inv_fact:.5f} "
                  f"expected_count={N*inv_fact:.2f} distinct_res={len(res_set)} "
                  f"collisions={collisions} projective_space={space_size} "
                  f"degenerate={degenerate}")
        print()

    print("Comparison: pencil full-split frequency vs random-conic full-split frequency")
    print("(both should be ~1/(6-k)!; ratio ~1 means the pencil imposes no")
    print("additional splitting bias beyond being a random conic through k points)")
    for fname in ("T101", "T211"):
        for k in (1, 2, 3, 4):
            pk = pencil_k_summary[(fname, k)]
            rc = random_conic_summary[(fname, k)]
            ratio = pk["frac"] / rc["freq"] if rc["freq"] > 0 else float("inf")
            print(f"  {fname} k={k}: pencil_freq={pk['frac']:.5f} "
                  f"random_conic_freq={rc['freq']:.5f} ratio={ratio:.2f} "
                  f"(1/{6-k}!={1.0/math.factorial(6-k):.5f})")
    print()

    # =====================================================================
    print("=" * 78)
    print("[6] Hypergraph elimination for k=1,2,3,4 pencils (T101, T211)")
    print("=" * 78)
    print("Each k uses M random pencils through k factor-base points.")
    print("Only fully split parameters become edges in the")
    print("'k F-points + (6-k) large primes' hypergraph; LPs are then eliminated.")
    print()

    for fname in ("T101", "T211"):
        fx = fixtures[fname]
        p, a, b, n = fx["p"], fx["a"], fx["b"], fx["n"]
        Bsz = 6
        F = sample_factor_base(fx, Bsz, rng, include_GQ=True)
        Fset = set(F)
        logsF = [fx["logs"][P] for P in F]
        lp_universe = [P for P in fx["pts"] if P not in Fset]
        print(f"--- {fname}: p={p} n={n} B={Bsz} ---")
        for k in (4, 3, 2, 1):
            M_values = (2, 3, 8) if k == 3 else (2, 3)
            for M in M_values:
                edges = []
                evals = 0
                for _pi in range(M):
                    if k == 4:
                        q = pick_quads(F, 1, fx, rng)[0][1]
                        pres = enumerate_residual_pair_pencil(q, 2, p, a, b,
                                                              factor_base_set=Fset,
                                                              verify=False)
                        evals += pres["lam_total"]
                        for lam, key in pres["edges"]:
                            edges.append((list(q), list(key)))
                    else:
                        fp = rng.sample(F, k)
                        pen = build_generic_pencil_through_k(fp, p, a, b, rng, d=2)
                        f0, f1 = pen["f0"], pen["f1"]
                        Qbase = [1]
                        for P in fp:
                            Qbase = poly_mul(Qbase, [(-P[0]) % p, 1], p)
                        evals += p + 1
                        for lam in list(range(p)) + [None]:
                            c = f1 if lam is None else [(f0[j] + lam * f1[j]) % p
                                                        for j in range(len(f0))]
                            if not any(c):
                                continue
                            R = curve_intersection_poly(c, 2, a, b, p)
                            Rdeg = len(R) - 1
                            Q, rem = poly_divmod(R, Qbase, p)
                            if not (len(rem) == 1 and rem[0] == 0):
                                continue
                            Q = ptrim(Q, p)
                            degq = len(Q) - 1
                            roots, leftover = poly_roots(Q, p, rng)
                            if leftover != 0 or sum(mu for _, mu in roots) != degq:
                                continue
                            try:
                                res = map_residual_from_roots(c, 2, roots, fp,
                                                              Rdeg, p, a, b)
                            except (Degenerate, NotSplitResidual):
                                continue
                            if divisor_degree(res) != 6 - k:
                                raise AssertionError("degree mismatch")
                            flat = []
                            for P, mu in res:
                                flat.extend([P] * mu)
                            flat.sort(key=lambda z: (z is None, z))
                            edges.append((list(fp), flat))
                if not edges:
                    print(f"  k={k} M={M}: pencils_used={M} evals={evals:4d} "
                          f"E=0 (no fully split edges; need >V_LP edges for cycles)")
                    continue
                Mmat, Fvec = build_hypergraph_from_edges(edges, F, lp_universe, n)
                an = analyze_hypergraph(Mmat, Fvec, Bsz, n, F_logs=logsF,
                                        G_index=0, Q_index=1, G_point=fx["G"],
                                        Q_point=fx["Q"], p=p, a=a)
                print(f"  k={k} M={M}: pencils_used={M} "
                      f"evals={evals:4d} E={an['E']:4d} V_LP={an['V']:4d} "
                      f"rankL={an['rankL']:4d} nullity={an['nullity']:3d} "
                      f"imgF={an['imgF']}/{Bsz-1} true={an['true_ok']} "
                      f"solved={an['solved']} rel/eval={an['imgF']/max(1,evals):.4f}")
        print()

    # =====================================================================
    print("=" * 78)
    print("[7] Degree-3 curves (cubics) and higher-degree comparison")
    print("=" * 78)
    print("Plane cubics restricted to E span L(9O), dim 9:")
    print("  f = A(x)+yB(x), deg A <= 4, deg B <= 3; R=A^2-CB^2 deg <= 9.")
    print("Generic cubic meets E in 9 points summing to O; splitting prob ~1/9!.")
    print()

    # (a) extension-field divisor sum verification on random cubics
    for fname in ("T101", "T211", "T1009"):
        fx = fixtures[fname]
        p, a, b = fx["p"], fx["a"], fx["b"]
        n_ver = 8 if fname != "T1009" else 4
        verified = 0
        degree_hist = {}
        attempts = 0
        while verified < n_ver and attempts < n_ver * 20:
            attempts += 1
            c = [rng.randrange(p) for _ in range(9)]
            if not any(c):
                continue
            R = curve_intersection_poly(c, 3, a, b, p)
            if len(R) - 1 != 9:
                continue
            deriv = [(i * R[i]) % p for i in range(1, len(R))]
            if len(poly_gcd(R, deriv, p)) - 1 > 0:
                continue
            try:
                degs = verify_divisor_sum_over_closure(c, 3, R, p, a, b, rng)
            except Degenerate:
                continue
            verified += 1
            for dd in degs:
                degree_hist[dd] = degree_hist.get(dd, 0) + 1
        print(f"{fname:5s} random cubics extension-sum verified={verified}/{verified} "
              f"(sampled {attempts}); factor-degree histogram={dict(sorted(degree_hist.items()))}")

    print()
    print("Random cubic splitting distribution vs random permutation S_9:")
    print("For squarefree degree-9 polynomial, K=# rational roots has")
    print("P(K=k)=C(9,k) D_{9-k}/9! (D_m = derangements).")
    der = [1, 0]
    for i in range(2, 10):
        der.append((i - 1) * (der[i - 1] + der[i - 2]))
    fact9 = math.factorial(9)
    theory = []
    for k in range(10):
        theory.append(math.comb(9, k) * der[9 - k] / fact9)
    print("  theory: " + " ".join(f"P(K={k})={theory[k]:.4f}" for k in (0, 1, 2, 3)))
    for fname, N in (("T101", 500), ("T211", 500), ("T1009", 200)):
        fx = fixtures[fname]
        p, a, b = fx["p"], fx["a"], fx["b"]
        counts = [0] * 10
        sqf = 0
        full_split = 0
        attempts = 0
        while sqf < N and attempts < N * 6:
            attempts += 1
            c = [rng.randrange(p) for _ in range(9)]
            if not any(c):
                continue
            R = curve_intersection_poly(c, 3, a, b, p)
            if len(R) - 1 != 9:
                continue
            deriv = [(i * R[i]) % p for i in range(1, len(R))]
            if len(poly_gcd(R, deriv, p)) - 1 > 0:
                continue
            sqf += 1
            roots, leftover = poly_roots(R, p, rng)
            K = sum(mu for _, mu in roots)
            counts[K] += 1
            if leftover == 0 and K == 9:
                full_split += 1
        meanK = sum(k * counts[k] for k in range(10)) / max(1, sqf)
        print(f"  {fname:5s} N={sqf}: mean K={meanK:.3f} (theory 1.000); "
              f"freq K=0:{counts[0]/max(1,sqf):.3f}(th {theory[0]:.3f}) "
              f"K=1:{counts[1]/max(1,sqf):.3f}(th {theory[1]:.3f}) "
              f"K=2:{counts[2]/max(1,sqf):.3f}(th {theory[2]:.3f}) "
              f"K>=3:{sum(counts[3:])/max(1,sqf):.3f}(th {sum(theory[3:]):.3f}) "
              f"full_split={full_split} (expected {sqf/fact9:.5f})")
    print()

    # (b) cubic pencil through 7 base points (residual degree 2)
    print("Cubic pencil through 7 base points (3d-2 = 7): residual degree 2,")
    print("same matching as conic k=4 but each edge carries 7 F-points + 2 LP.")
    cubic_k7 = {}
    for fname in ("T101", "T211", "T1009"):
        fx = fixtures[fname]
        p, a, b, n = fx["p"], fx["a"], fx["b"], fx["n"]
        F = sample_factor_base(fx, 8, rng, include_GQ=True)
        base7 = F[:7]
        if len({P[0] for P in base7}) != 7:
            base7 = sample_factor_base(fx, 8, rng, include_GQ=True)[:7]
        res = enumerate_residual_pair_pencil(base7, 3, p, a, b,
                                             factor_base_set=set(F), verify=True)
        S = res["S"]
        Tsum = point_neg(S, p)
        direct = set()
        for X in [None] + fx["pts"]:
            Y = point_add(Tsum, point_neg(X, p), p, a)
            pair = tuple(sorted([X, Y], key=lambda z: (z is None, z)))
            direct.add(pair)
        pset = set(key for _, key in res["edges"])
        print(f"  {fname:5s} p={p:5d} n={n:5d} lam_total={res['lam_total']:5d} "
              f"rational={res['n_edges']:5d} distinct={res['distinct_residual']:5d} "
              f"collisions={res['collisions']} direct_pairs={len(direct)} "
              f"match={pset == direct} pure_F_edges={res['pure_F']} "
              f"touch_F_edges={res['touch_F']} time={res['time']:.3f}s")
        cubic_k7[fname] = res
    print()

    # =====================================================================
    print("=" * 78)
    print("[8] Cost-model summary and comparison with generic baselines")
    print("=" * 78)
    print("Measured conic-pencil elimination (k=4, B=6, M=2):")
    for fname in ("T101", "T211"):
        r = elimination_results[fname]
        an = r["an"]
        n = r["fx"]["n"]
        p = r["fx"]["p"]
        print(f"  {fname:5s}: n={n:5d} sqrt(n)~{math.sqrt(n):6.2f}  "
              f"lambda_evals={2*(p+1):5d}  E={an['E']:4d}  imgF={an['imgF']}  "
              f"solved={an['solved']}  evals/sqrt(n)={2*(p+1)/math.sqrt(n):.1f}")
    print()
    print("Analytic scaling (group order n, p ~ n, factor base B=n^beta):")
    print("- k=4 pencil through 4 F-points: one pencil costs p+1=O(n) conic")
    print("  evaluations and yields ~(n+1)/2 rational split edges (matching on")
    print("  all n group points) with 4 F + 2 LP each.")
    print("- For M=2 pencils, E~n edges on V_LP~n-B-1 LP vertices; LP-incidence")
    print("  nullity is ~B (path/cycle space), and the image in F_n^B has")
    print("  dimension B-1 (all true relations among the B factor-base logs).")
    print("  Relation collection + graph linear algebra = O(n B) field ops,")
    print("  BxB final linear algebra O(B^3); with B=O(1) this is O(n) total.")
    print("  Exponent 1.0, worse than Pollard rho / full j-sum n^(1/2+o(1)).")
    print("- To get LP elimination one needs E > rank(M_LP) = Omega(V_LP);")
    print("  restricting to a window W of V0 large primes gives only")
    print("  ~V0^2/(2n) edges per pencil, needing M ~ n/V0 pencils, and")
    print("  M*V0 = Omega(n) point evaluations.  No sublinear regime.")
    print("- k<4 pencils: restricted to E, the base locus is just the k factor")
    print("  points (the other 4-k plane intersection points of two conics are")
    print("  off E generically).  Residual degree is 6-k and splits with")
    print("  probability ~1/(6-k)! (measured, matching random conics).  Each")
    print("  pencil yields only ~p/(6-k)! edges of size k F + (6-k) LP, so")
    print("  reaching E > V_LP ~ n needs ~(6-k)! pencils: cost ~(6-k)! * n")
    print("  evaluations, a larger constant than k=4, with more LPs per edge.")
    print("- Degree-d plane curves: a pencil with 3d-2 base points has residual")
    print("  degree 2 and reduces to the same |2O| pair matching (3d-2 F + 2 LP),")
    print("  still O(n) per pencil (cubic k=7 measured identical to conic k=4).")
    print("  A generic degree-d pencil has splitting probability 1/(3d)! and")
    print("  gives only ~n/(3d)! split edges.  Sampling degree-d curves through")
    print("  k points has splitting prob 1/(3d-k)! and projective parameter")
    print("  space size ~p^(3d-k-1); collecting Omega(n) edges costs")
    print("  Omega(n*(3d-k)!) curve evaluations, still Omega(n), never sublinear.")
    print("- Why O(n) is the barrier: large-prime elimination needs E > rank(M_LP),")
    print("  and V_LP = n-B-1 ~ n unless the factor base is almost the whole group.")
    print("  Each edge costs at least one curve evaluation, so total work is")
    print("  Omega(n) for any conic/curve family that feeds rational vertices")
    print("  from the full group.  Pollard rho already achieves O(n^(1/2)).")
    print("- Non-generic content: k=4 pencil rational edges are exactly the abstract")
    print("  cyclic-group matching X <-> T-X (T = -sum base points) on all n group")
    print("  elements; the conic pencil is an algebraic parametrization of that")
    print("  matching.  Relative to a uniform random 2-LP hypergraph with E~n, the")
    print("  matching union is connected (translation by S1-S2 has order n in a")
    print("  prime-order group), giving rank=V and nullity~B instead of a")
    print("  disconnected random graph; that connectivity is a generic cyclic-group")
    print("  property reproduced exactly by the random cyclic-group control.")
    print("  It yields a valid O(n) DLP relation-collection algorithm (solved")
    print("  T101/T211 with B=6, M=2), but n evaluations is worse than rho's sqrt(n).")
    print("- Every k=4 pencil edge is the tautological group identity")
    print("  F1+F2+F3+F4 + X + (S-X) = O with X arbitrary: the conic pencil is")
    print("  an algebraic enumeration of the abstract cyclic-group matching")
    print("  X <-> S-X.  The random cyclic-group control reproduces the same")
    print("  incidence ranks and relation count.")
    print()
    print(f"Total runtime: {time.perf_counter() - t_start:.2f}s")


if __name__ == "__main__":
    main()
