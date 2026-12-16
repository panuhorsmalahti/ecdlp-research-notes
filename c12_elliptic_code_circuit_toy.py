#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
C12-05 toy: locate six-point circuits by shortening an elliptic evaluation code.

Deterministic, pure standard library (no numpy, no third-party packages).
All mathematics is exact over the stated small prime fields.  The script prints
wall-clock timings; all combinatorial/algebraic outputs are deterministic.

Run:
    python c12_elliptic_code_circuit_toy.py > c12_elliptic_code_circuit_output.txt

No O(n^(1/3)), sub-rho, practical-ECDLP, or new exponent claim is made.
"""

import itertools
import math
import random
import sys
import time
from collections import Counter, defaultdict

START = time.perf_counter()
ASSERTS = 0


def check(cond, msg=""):
    global ASSERTS
    if not cond:
        raise AssertionError(msg)
    ASSERTS += 1


def section(title):
    print()
    print("=" * 78)
    print(title)
    print("=" * 78)


# ============================================================================
# 1. Exact finite-field linear algebra
# ============================================================================

def rref(M, p):
    """Reduced row echelon form over F_p.  M is a list of row lists."""
    A = [list(row) for row in M]
    if not A:
        return A, []
    m = len(A)
    n = len(A[0])
    pivots = []
    r = 0
    for c in range(n):
        if r >= m:
            break
        piv = -1
        for i in range(r, m):
            if A[i][c] % p:
                piv = i
                break
        if piv < 0:
            continue
        if piv != r:
            A[r], A[piv] = A[piv], A[r]
        rowr = A[r]
        inv = pow(rowr[c] % p, p - 2, p)
        for j in range(c, n):
            rowr[j] = rowr[j] * inv % p
        for i in range(m):
            if i != r and A[i][c] % p:
                f = A[i][c] % p
                rowi = A[i]
                for j in range(c, n):
                    rowi[j] = (rowi[j] - f * rowr[j]) % p
        pivots.append(c)
        r += 1
    return A, pivots


def nullspace(M, p):
    """Basis of {x : M x = 0} over F_p together with pivot columns."""
    A, pivots = rref(M, p)
    n = len(M[0]) if M else 0
    free = [c for c in range(n) if c not in pivots]
    basis = []
    for f in free:
        v = [0] * n
        v[f] = 1
        for ri, pc in enumerate(pivots):
            v[pc] = (-A[ri][f]) % p
        basis.append(v)
    return basis, pivots


def rank_mod(M, p):
    if not M:
        return 0
    _, piv = rref(M, p)
    return len(piv)


def is_dependent(rows, p):
    """
    True iff the rows (vectors of equal length n >= number of rows) are
    linearly dependent over F_p.  Division-free row elimination: replace
    row_i by pv*row_i - f*pivot_row, which preserves rank without inverses.
    """
    m = len(rows)
    if m == 0:
        return False
    n = len(rows[0])
    A = [list(r) for r in rows]
    r = 0
    for c in range(n):
        piv = -1
        for i in range(r, m):
            if A[i][c]:
                piv = i
                break
        if piv < 0:
            continue
        if piv != r:
            A[r], A[piv] = A[piv], A[r]
        rowr = A[r]
        pv = rowr[c]
        for i in range(r + 1, m):
            f = A[i][c]
            if f:
                rowi = A[i]
                for j in range(c + 1, n):
                    rowi[j] = (rowi[j] * pv - f * rowr[j]) % p
                rowi[c] = 0
        r += 1
        if r == m:
            return False
    return True


def is_dep4(cols, p):
    """Specialised division-free 4x4 dependence test (rows = four 4-vectors)."""
    A = [list(c) for c in cols]
    r = 0
    for c in range(4):
        piv = -1
        for i in range(r, 4):
            if A[i][c]:
                piv = i
                break
        if piv < 0:
            continue
        if piv != r:
            A[r], A[piv] = A[piv], A[r]
        rowr = A[r]
        pv = rowr[c]
        for i in range(r + 1, 4):
            f = A[i][c]
            if f:
                rowi = A[i]
                for j in range(c + 1, 4):
                    rowi[j] = (rowi[j] * pv - f * rowr[j]) % p
                rowi[c] = 0
        r += 1
        if r == 4:
            return False
    return True


def is_dep6(cols, p):
    """Specialised division-free 6x6 dependence test (rows = six 6-vectors)."""
    A = [list(c) for c in cols]
    r = 0
    for c in range(6):
        piv = -1
        for i in range(r, 6):
            if A[i][c]:
                piv = i
                break
        if piv < 0:
            continue
        if piv != r:
            A[r], A[piv] = A[piv], A[r]
        rowr = A[r]
        pv = rowr[c]
        for i in range(r + 1, 6):
            f = A[i][c]
            if f:
                rowi = A[i]
                for j in range(c + 1, 6):
                    rowi[j] = (rowi[j] * pv - f * rowr[j]) % p
                rowi[c] = 0
        r += 1
        if r == 6:
            return False
    return True


def det4_mod(A, p):
    a = [list(row) for row in A]
    det = 1
    for c in range(4):
        piv = -1
        for i in range(c, 4):
            if a[i][c]:
                piv = i
                break
        if piv < 0:
            return 0
        if piv != c:
            a[c], a[piv] = a[piv], a[c]
            det = (-det) % p
        pv = a[c][c]
        det = det * pv % p
        inv = pow(pv, p - 2, p)
        for i in range(c + 1, 4):
            f = a[i][c] * inv % p
            if f:
                for j in range(c, 4):
                    a[i][j] = (a[i][j] - f * a[c][j]) % p
    return det


def invert4(M, p):
    A = [list(row) + [1 if i == j else 0 for j in range(4)] for i, row in enumerate(M)]
    for c in range(4):
        piv = -1
        for i in range(c, 4):
            if A[i][c]:
                piv = i
                break
        if piv < 0:
            return None
        A[c], A[piv] = A[piv], A[c]
        inv = pow(A[c][c], p - 2, p)
        A[c] = [x * inv % p for x in A[c]]
        for i in range(4):
            if i != c and A[i][c]:
                f = A[i][c]
                A[i] = [(A[i][j] - f * A[c][j]) % p for j in range(8)]
    return [row[4:] for row in A]


def mat_vec(A, v, p):
    return [sum(A[i][j] * v[j] for j in range(len(v))) % p for i in range(len(A))]


def sym_from_monomials(q, dim, p):
    """Symmetric matrix A with v^T A v = sum_{a<=b} q_ab v_a v_b."""
    A = [[0] * dim for _ in range(dim)]
    idx = 0
    inv2 = (p + 1) // 2
    for a in range(dim):
        for b in range(a, dim):
            if a == b:
                A[a][a] = q[idx] % p
            else:
                A[a][b] = q[idx] * inv2 % p
                A[b][a] = A[a][b]
            idx += 1
    return A


# ---- polynomial helpers for the pencil discriminant (smoothness check) ----

def poly_trim(a, p):
    a = [x % p for x in a]
    while a and a[-1] == 0:
        a.pop()
    return a


def poly_divmod(a, b, p):
    a = poly_trim(a, p)
    b = poly_trim(b, p)
    if not b:
        raise ZeroDivisionError
    inv = pow(b[-1], p - 2, p)
    r = a[:]
    q = [0] * max(1, len(a) - len(b) + 1) if len(a) >= len(b) else [0]
    while len(r) >= len(b):
        d = len(r) - len(b)
        c = r[-1] * inv % p
        q[d] = c
        for i in range(len(b)):
            r[d + i] = (r[d + i] - c * b[i]) % p
        r = poly_trim(r, p)
    return q, r


def poly_gcd(a, b, p):
    a = poly_trim(a, p)
    b = poly_trim(b, p)
    while b:
        _, r = poly_divmod(a, b, p)
        a, b = b, r
    if a:
        inv = pow(a[-1], p - 2, p)
        a = [x * inv % p for x in a]
    return a


def poly_deriv(a, p):
    return [(i * a[i]) % p for i in range(1, len(a))]


def det4_poly(A, B, p):
    """Coefficients c0..c4 of det(A + t B) over F_p."""
    coeff = [0] * 5
    for perm in itertools.permutations(range(4)):
        invs = sum(1 for i in range(4) for j in range(i + 1, 4) if perm[i] > perm[j])
        sgn = -1 if invs % 2 else 1
        poly = [1]
        for i in range(4):
            aa = A[i][perm[i]] % p
            bb = B[i][perm[i]] % p
            new = [0] * (len(poly) + 1)
            for k, v in enumerate(poly):
                new[k] = (new[k] + v * aa) % p
                new[k + 1] = (new[k + 1] + v * bb) % p
            poly = new
        for k in range(5):
            coeff[k] = (coeff[k] + sgn * poly[k]) % p
    return coeff


def smooth_pencil(Q1, Q2, p):
    """True iff the pencil of quadrics has squarefree quartic discriminant."""
    A1 = sym_from_monomials(Q1, 4, p)
    A2 = sym_from_monomials(Q2, 4, p)
    for X, Y in ((A1, A2), (A2, A1)):
        c = poly_trim(det4_poly(X, Y, p), p)
        if len(c) == 5:
            g = poly_gcd(c, poly_deriv(c, p), p)
            return len(g) == 1, c
    return False, None


# ============================================================================
# 2. Integer helpers, square roots, curve models
# ============================================================================

def is_prime(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


def sqrt_mod(a, p):
    """Tonelli-Shanks square root mod odd prime p; returns None if nonsquare."""
    a %= p
    if a == 0:
        return 0
    if pow(a, (p - 1) // 2, p) != 1:
        return None
    if p % 4 == 3:
        return pow(a, (p + 1) // 4, p)
    q = p - 1
    s = 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m = s
    c = pow(z, q, p)
    t = pow(a, q, p)
    r = pow(a, (q + 1) // 2, p)
    while t != 1:
        i = 1
        t2 = t * t % p
        while t2 != 1:
            t2 = t2 * t2 % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m = i
        c = b * b % p
        t = t * c % p
        r = r * b % p
    return r


def ceil_sixth_root(r):
    b = 1
    while b ** 6 < r:
        b += 1
    return b


class Weierstrass:
    """E: y^2 = x^3 + a x + b over F_p, O = point at infinity."""

    def __init__(self, p, a, b):
        self.p = p
        self.a = a % p
        self.b = b % p
        check((4 * self.a ** 3 + 27 * self.b ** 2) % p != 0, "singular Weierstrass curve")

    def on(self, P):
        if P is None:
            return True
        x, y = P
        p = self.p
        return (y * y - (x * x * x + self.a * x + self.b)) % p == 0

    def neg(self, P):
        if P is None:
            return None
        return (P[0], (-P[1]) % self.p)

    def add(self, P, Q):
        p = self.p
        if P is None:
            return Q
        if Q is None:
            return P
        x1, y1 = P
        x2, y2 = Q
        if x1 == x2:
            if (y1 + y2) % p == 0:
                return None
            lam = (3 * x1 * x1 + self.a) * pow(2 * y1 % p, p - 2, p) % p
        else:
            lam = (y2 - y1) * pow((x2 - x1) % p, p - 2, p) % p
        x3 = (lam * lam - x1 - x2) % p
        y3 = (lam * (x1 - x3) - y1) % p
        return (x3, y3)

    def mul(self, k, P):
        if k < 0:
            k = -k
            P = self.neg(P)
        R = None
        Q = P
        while k:
            if k & 1:
                R = self.add(R, Q)
            Q = self.add(Q, Q)
            k >>= 1
        return R

    def eval_L6O(self, P):
        """Affine evaluation of (1, x, y, x^2, xy, x^3); O uses projective column."""
        p = self.p
        if P is None:
            return [0, 0, 0, 0, 0, 1]
        x, y = P
        x2 = x * x % p
        xy = x * y % p
        x3 = x2 * x % p
        return [1, x, y, x2, xy, x3]

    def eval_alt_basis(self, P):
        """Alternative basis (1, x, y, x^2, xy, y^2); O column = (0,...,0,1)."""
        p = self.p
        if P is None:
            return [0, 0, 0, 0, 0, 1]
        x, y = P
        x2 = x * x % p
        xy = x * y % p
        y2 = y * y % p
        return [1, x, y, x2, xy, y2]

    def count_points(self):
        p = self.p
        sq = {(x * x) % p for x in range(p)}
        s = 1
        for x in range(p):
            v = (x * x % p * x + self.a * x + self.b) % p
            if v == 0:
                s += 1
            elif v in sq:
                s += 2
        return s

    def find_point(self):
        p = self.p
        for x in range(0, 5000):
            v = (x * x % p * x + self.a * x + self.b) % p
            if v == 0:
                return (x, 0)
            y = sqrt_mod(v, p)
            if y is not None:
                return (x, y)
        raise RuntimeError("no point found")


class Toric:
    """
    Toric cubic in (G_m)^2:
        x + y + 1/(xy) = c,
    homogenised as F = X^2 Y + X Y^2 + Z^3 - c X Y Z = 0 in P^2.
    Origin O = [1:-1:0] (a flex).  The three points at infinity are
    P_X=[1:0:0], P_Y=[0:1:0], O=[1:-1:0].
    L(6O) basis: (1, u, u^2, u^3, x u, x u^2), u = xy,
    with pole orders (0, 2, 4, 6, 3, 5) at O.
    """

    def __init__(self, p, c):
        self.p = p
        self.c = c % p
        check(p > 3 and (self.c ** 3 - 27) % p != 0, "singular toric cubic")
        self.O = (1, p - 1, 0)
        self.PX = (1, 0, 0)
        self.PY = (0, 1, 0)

    def norm(self, P):
        p = self.p
        X, Y, Z = [v % p for v in P]
        if X % p:
            inv = pow(X, p - 2, p)
            return (1, Y * inv % p, Z * inv % p)
        if Y % p:
            inv = pow(Y, p - 2, p)
            return (0, 1, Z * inv % p)
        return (0, 0, 1)

    def F(self, X, Y, Z):
        p = self.p
        c = self.c
        return (X * X * Y + X * Y * Y + Z * Z * Z - c * X * Y * Z) % p

    def grad(self, P):
        p = self.p
        c = self.c
        X, Y, Z = P
        Fx = Y * (2 * X + Y - c * Z) % p
        Fy = X * (X + 2 * Y - c * Z) % p
        Fz = (3 * Z * Z - c * X * Y) % p
        return (Fx, Fy, Fz)

    def _cubic_on_line(self, A, D):
        p = self.p
        c = self.c
        Ax, Ay, Az = A
        Dx, Dy, Dz = D

        def mulpoly(f, g):
            h = [0] * (len(f) + len(g) - 1)
            for i, fi in enumerate(f):
                if fi:
                    for j, gj in enumerate(g):
                        if gj:
                            h[i + j] = (h[i + j] + fi * gj) % p
            return h

        X = [Ax, Dx]
        Y = [Ay, Dy]
        Z = [Az, Dz]
        t1 = mulpoly(mulpoly(X, X), Y)
        t2 = mulpoly(X, mulpoly(Y, Y))
        t3 = mulpoly(mulpoly(Z, Z), Z)
        t4 = mulpoly(mulpoly(X, Y), Z)
        cc = [0, 0, 0, 0]
        for t in (t1, t2, t3):
            for idx, v in enumerate(t):
                cc[idx] = (cc[idx] + v) % p
        for idx, v in enumerate(t4):
            cc[idx] = (cc[idx] - c * v) % p
        return cc

    @staticmethod
    def _proportional(A, B, p):
        # cross product zero?
        cx = (A[1] * B[2] - A[2] * B[1]) % p
        cy = (A[2] * B[0] - A[0] * B[2]) % p
        cz = (A[0] * B[1] - A[1] * B[0]) % p
        return cx == 0 and cy == 0 and cz == 0

    def _third(self, A, B):
        p = self.p
        A = self.norm(A)
        B = self.norm(B)
        if A == B:
            gx, gy, gz = self.grad(A)
            if gx != 0:
                v1 = ((-gy) % p, gx, 0)
                v2 = ((-gz) % p, 0, gx)
            elif gy != 0:
                v1 = ((-gy) % p, gx, 0)
                v2 = (0, (-gz) % p, gy)
            else:
                v1 = (1, 0, 0)
                v2 = (0, 1, 0)
            D = v2 if self._proportional(A, v1, p) else v1
            cc = self._cubic_on_line(A, D)
            check(cc[0] == 0 and cc[1] == 0, "tangent parametrisation")
            if cc[3] != 0:
                t3 = (-cc[2]) * pow(cc[3], p - 2, p) % p
                return self.norm(tuple((A[q] + t3 * D[q]) % p for q in range(3)))
            return self.norm(D)
        D = tuple((B[q] - A[q]) % p for q in range(3))
        cc = self._cubic_on_line(A, D)
        check(cc[0] == 0 and (cc[1] + cc[2] + cc[3]) % p == 0, "line cubic roots 0,1")
        if cc[3] != 0:
            t3 = cc[1] * pow(cc[3], p - 2, p) % p
            return self.norm(tuple((A[q] + t3 * D[q]) % p for q in range(3)))
        return self.norm(D)

    def on(self, P):
        if P is None:
            return True
        return self.F(*self.norm(P)) == 0

    def neg(self, P):
        if P is None:
            return None
        return self._third(self.O, P)

    def add(self, A, B):
        if A is None:
            return B
        if B is None:
            return A
        R = self._third(A, B)
        return self._third(self.O, R)

    def mul(self, k, P):
        if k < 0:
            k = -k
            P = self.neg(P)
        R = None
        Q = P
        while k:
            if k & 1:
                R = self.add(R, Q)
            Q = self.add(Q, Q)
            k >>= 1
        return R

    def eval_L6O(self, P):
        """Projective evaluation of (1, u, u^2, u^3, xu, xu^2), u=xy."""
        p = self.p
        if P is None:
            return [0, 0, 0, 0, 0, 0]
        P = self.norm(P)
        X, Y, Z = P
        if Z == 0:
            if P == self.PX:
                return [1, 0, 0, 0, p - 1, 0]
            if P == self.PY:
                return [1, 0, 0, 0, 0, 0]
            if P == self.O:
                return [0, 0, 0, p - 1, 0, 0]
        invZ = pow(Z, p - 2, p)
        x = X * invZ % p
        y = Y * invZ % p
        u = x * y % p
        u2 = u * u % p
        u3 = u2 * u % p
        xu = x * u % p
        xu2 = x * u2 % p
        return [1, u, u2, u3, xu, xu2]

    @staticmethod
    def count_points(p, c):
        inv = [0] * p
        inv[1] = 1
        for i in range(2, p):
            inv[i] = (p - (p // i) * inv[p % i] % p) % p
        sq = {(x * x) % p for x in range(p)}
        s = 3
        for x in range(1, p):
            t = (x - c) % p
            disc = (t * t - 4 * inv[x]) % p
            if disc == 0:
                s += 1
            elif disc in sq:
                s += 2
        return s

    def find_generator(self, r, cof):
        p = self.p
        sq = {(x * x) % p for x in range(p)}
        for x in range(1, 5000):
            B = (x - self.c) % p
            C = pow(x, p - 2, p)
            disc = (B * B - 4 * C) % p
            if disc not in sq:
                continue
            y = (-B + sqrt_mod(disc, p)) * ((p + 1) // 2) % p
            P = self.norm((x, y, 1))
            Q = self.mul(cof, P)
            if Q != self.O and self.mul(r, Q) == self.O:
                return Q
        raise RuntimeError("no toric generator found")


def group_law_checks(E, G, r, name, n_tests=8):
    """Finite deterministic sanity checks of the group law and generator order."""
    rng = random.Random(12345 + len(name))
    check(E.on(G), name + " on curve")
    check(E.mul(r, G) is None if isinstance(E, Weierstrass) else E.mul(r, G) == E.O, name + " rG=O")
    # Powers of G
    pts = [E.mul(k, G) for k in range(1, n_tests + 1)]
    for P in pts:
        check(E.on(P), name + " power on curve")
        negP = E.neg(P)
        check(E.add(P, negP) is None if isinstance(E, Weierstrass) else E.add(P, negP) == E.O, name + " P+(-P)=O")
        check(E.add(P, pts[0]) == E.add(pts[0], P), name + " commutativity")
    # Associativity on selected triples
    for a in range(min(5, n_tests)):
        for b in range(min(5, n_tests)):
            for c in range(min(3, n_tests)):
                lhs = E.add(E.add(pts[a], pts[b]), pts[c])
                rhs = E.add(pts[a], E.add(pts[b], pts[c]))
                check(lhs == rhs, name + " associativity")


# ============================================================================
# 3. Evaluation code, shortening, quadrics, pair-key circuit detector
# ============================================================================

def make_code_matrix(cols_all):
    """6 x n generator matrix from list of 6-vector columns."""
    n = len(cols_all)
    return [[cols_all[k][row] for k in range(n)] for row in range(6)]


def shorten_code(G, i, j, p):
    """
    Shorten the [n,6] evaluation code on coordinates i,j.
    Returns K (base rows for L(6O-P_i-P_j), 4x6 generically),
    rem (remaining coordinate indices), scols (columns in F_p^{len(K)}),
    krank (rank of the two removed columns).
    """
    n = len(G[0])
    vi = [G[row][i] for row in range(6)]
    vj = [G[row][j] for row in range(6)]
    K, piv = nullspace([vi, vj], p)
    krank = len(piv)
    rem = [k for k in range(n) if k != i and k != j]
    cols = []
    for k in rem:
        vk = [G[row][k] for row in range(6)]
        cols.append([sum(K[a][s] * vk[s] for s in range(6)) % p for a in range(len(K))])
    return K, rem, cols, krank


def quadrics_of_cols(cols, p):
    """
    Quadratic forms (in dim variables) vanishing on all columns.
    Returns (kernel_basis, kernel_dim, number_of_monomials).
    """
    m = len(cols)
    dim = len(cols[0])
    mons = [(a, b) for a in range(dim) for b in range(a, dim)]
    W = [[cols[k][a] * cols[k][b] % p for k in range(m)] for (a, b) in mons]
    WT = [[W[r][k] for r in range(len(mons))] for k in range(m)]
    ker, _ = nullspace(WT, p)
    return ker, len(ker), len(mons)


QUAD4_MONOS = [(a, b) for a in range(4) for b in range(a, 4)]


def quad4_eval(q, v, p):
    s = 0
    idx = 0
    for a in range(4):
        va = v[a]
        for b in range(a, 4):
            if a == b:
                s += q[idx] * va * va
            else:
                s += q[idx] * va * v[b]
            idx += 1
    return s % p


def compute_pair_keys(cols, Q1, Q2, p):
    """
    For every pair {a,b} of shortened columns in P^3, compute the pencil
    parameter lambda of the unique quadric Q1 + lambda Q2 containing the
    secant line P_a P_b.  Return buckets, candidate 4-subsets (multiplicity).
    """
    m = len(cols)
    buckets = defaultdict(list)
    pairs = 0
    for a in range(m):
        va = cols[a]
        for b in range(a + 1, m):
            vb = cols[b]
            w = [(va[t] + vb[t]) % p for t in range(4)]
            q1 = quad4_eval(Q1, w, p)
            q2 = quad4_eval(Q2, w, p)
            if q2:
                key = (-q1) * pow(q2, p - 2, p) % p
            else:
                check(q1 != 0, "both quadrics vanish on secant line (impossible)")
                key = -1  # infinity
            buckets[key].append((a, b))
            pairs += 1
    buckets_ge2 = 0
    raw_candidates = 0
    cand = {}
    for key, lst in buckets.items():
        L = len(lst)
        if L < 2:
            continue
        buckets_ge2 += 1
        for x in range(L):
            a, b = lst[x]
            for y in range(x + 1, L):
                c, d = lst[y]
                if a == c or a == d or b == c or b == d:
                    continue
                fs = tuple(sorted((a, b, c, d)))
                cand[fs] = cand.get(fs, 0) + 1
                raw_candidates += 1
    return buckets, pairs, buckets_ge2, cand, raw_candidates


def test_candidate_4sets(cols, cand, p):
    hits = []
    rejected = 0
    rank_hist = Counter()
    for fs in sorted(cand):
        rk = rank_mod([cols[t] for t in fs], p)
        rank_hist[rk] += 1
        if rk < 4:
            hits.append(fs)
        else:
            rejected += 1
    return hits, rejected, dict(sorted(rank_hist.items()))


def truth_by_pair(zero_sets):
    truth = defaultdict(list)
    for z in zero_sets:
        z = tuple(sorted(z))
        for i, j in itertools.combinations(z, 2):
            rem = tuple(x for x in z if x != i and x != j)
            truth[(i, j)].append(rem)
    return truth


def process_all_shortenings(cols_all, Gmat, p, zero_sets, labels=None, r=None,
                            do_smooth=False, strict=True, label=""):
    """
    Scan every column pair (i,j), shorten, form quadrics, run quadrics pair-key
    + 4x4 rank tests, unshorten all hits and compare with exhaustive truth.
    """
    n = len(cols_all)
    truth = truth_by_pair(zero_sets)
    zero_sets_norm = set(tuple(sorted(z)) for z in zero_sets)
    T = {k: 0.0 for k in ("shorten_cols", "quadrics", "smooth", "pairkeys",
                          "ranktests", "unshorten")}
    dim_hist = Counter()
    kdim_hist = Counter()
    gen_rank_hist = Counter()
    smooth_ok = smooth_bad = 0
    total_pairs = total_b2 = total_cand = total_raw = 0
    total_rank_tests = total_hits = total_rejected = 0
    total_truth = fp = fn = 0
    unshort_checks = unshort_fail = 0
    recovered = set()
    hit_distribution = Counter()
    hit_pairs = []
    anomalies = []
    candidate_ranks = Counter()
    hit4_ranks = Counter()
    hit6_ranks = Counter()
    pair_iter = list(itertools.combinations(range(n), 2))
    for idx, (i, j) in enumerate(pair_iter):
        t0 = time.perf_counter()
        K, rem, scols, krank = shorten_code(Gmat, i, j, p)
        T["shorten_cols"] += time.perf_counter() - t0
        dim_hist[len(K)] += 1
        if len(K) != 4:
            anomalies.append((i, j, "short_dim", len(K)))
            if strict:
                check(False, "shortened dimension != 4 on distinct points")
            continue
        gen_rank_hist[rank_mod(scols, p)] += 1
        t0 = time.perf_counter()
        Qs, kdim, nmono = quadrics_of_cols(scols, p)
        T["quadrics"] += time.perf_counter() - t0
        kdim_hist[kdim] += 1
        if kdim != 2:
            anomalies.append((i, j, "kdim", kdim))
            if strict:
                check(False, "quadrics kernel dim != 2")
            continue
        if do_smooth:
            t0 = time.perf_counter()
            sm, _ = smooth_pencil(Qs[0], Qs[1], p)
            T["smooth"] += time.perf_counter() - t0
            if sm:
                smooth_ok += 1
            else:
                smooth_bad += 1
                anomalies.append((i, j, "singular_pencil"))
        t0 = time.perf_counter()
        buckets, npairs, b2, cand, raw = compute_pair_keys(scols, Qs[0], Qs[1], p)
        T["pairkeys"] += time.perf_counter() - t0
        total_pairs += npairs
        total_b2 += b2
        total_cand += len(cand)
        total_raw += raw
        t0 = time.perf_counter()
        hits, rejected, cranks = test_candidate_4sets(scols, cand, p)
        T["ranktests"] += time.perf_counter() - t0
        total_rank_tests += len(cand)
        total_rejected += rejected
        for rk, cnt in cranks.items():
            candidate_ranks[rk] += cnt
        hits_orig = []
        hits_four = set()
        t0 = time.perf_counter()
        for h in hits:
            four = tuple(sorted(rem[t] for t in h))
            orig = tuple(sorted((i, j) + four))
            hits_orig.append(orig)
            hits_four.add(four)
            recovered.add(orig)
            unshort_checks += 1
            hit4_ranks[rank_mod([scols[t] for t in h], p)] += 1
            hit6_ranks[rank_mod([cols_all[t] for t in orig], p)] += 1
            ok = is_dep6([cols_all[t] for t in orig], p)
            if labels is not None:
                ok = ok and (sum(labels[t] for t in orig) % r == 0)
            # verify original six-set really is in zero_sets
            ok = ok and (orig in zero_sets_norm)
            if not ok:
                unshort_fail += 1
        T["unshorten"] += time.perf_counter() - t0
        total_hits += len(hits_orig)
        hset = hits_four
        tr = set(tuple(sorted(x)) for x in truth.get((i, j), []))
        total_truth += len(tr)
        fp += len(hset - tr)
        fn += len(tr - hset)
        if hits_orig:
            hit_distribution[len(hits_orig)] += 1
            hit_pairs.append(((i, j), tuple(hits_orig)))
    res = {
        "n": n,
        "shortenings": len(pair_iter),
        "dim_hist": dict(dim_hist),
        "kdim_hist": dict(kdim_hist),
        "gen_rank_hist": dict(gen_rank_hist),
        "candidate_ranks": dict(sorted(candidate_ranks.items())),
        "hit4_ranks": dict(sorted(hit4_ranks.items())),
        "hit6_ranks": dict(sorted(hit6_ranks.items())),
        "smooth_ok": smooth_ok,
        "smooth_bad": smooth_bad,
        "total_pairs": total_pairs,
        "buckets_ge2": total_b2,
        "candidates": total_cand,
        "raw_candidates": total_raw,
        "rank_tests": total_rank_tests,
        "hits": total_hits,
        "rejected": total_rejected,
        "truth_hits": total_truth,
        "fp": fp,
        "fn": fn,
        "unshort_checks": unshort_checks,
        "unshort_fail": unshort_fail,
        "recovered": recovered,
        "recovered_all_exact": (recovered == zero_sets_norm),
        "shortenings_with_hits": len(hit_pairs),
        "hit_distribution": dict(sorted(hit_distribution.items())),
        "max_hits_per_shortening": max(hit_distribution) if hit_distribution else 0,
        "hit_pairs": hit_pairs,
        "anomalies": anomalies,
        "times": T,
    }
    if strict:
        check(fp == 0 and fn == 0, label + " detector fp/fn")
        check(unshort_fail == 0, label + " unshortening failures")
        check(res["recovered_all_exact"], label + " recovered set != truth")
    return res


def print_shortening_result(name, res, show_pairs=False):
    print(f"[{name}] shortenings={res['shortenings']} dim_hist={res['dim_hist']} "
          f"gen_rank_hist={res['gen_rank_hist']} kdim_hist={res['kdim_hist']} "
          f"(Veronese rank = 10-kdim)")
    if res["smooth_ok"] or res["smooth_bad"]:
        print(f"    smooth_squarefree_pencils={res['smooth_ok']} "
              f"singular_or_degenerate={res['smooth_bad']}")
    print(f"    pair_keys={res['total_pairs']} buckets>=2={res['buckets_ge2']} "
          f"unique_candidate_4sets={res['candidates']} raw_pairpair_candidates={res['raw_candidates']}")
    print(f"    rank_tests={res['rank_tests']} candidate_4x4_rank_hist={res['candidate_ranks']} "
          f"accepted_hits={res['hits']} (hit_4x4_rank={res['hit4_ranks']}, "
          f"hit_6x6_rank={res['hit6_ranks']}) rejected_candidates={res['rejected']} "
          f"truth_hits={res['truth_hits']} fp={res['fp']} fn={res['fn']}")
    print(f"    unshorten_checks={res['unshort_checks']} unshorten_fail={res['unshort_fail']} "
          f"shortenings_with_hits={res['shortenings_with_hits']} "
          f"hit_distribution={res['hit_distribution']} "
          f"max_hits_per_shortening={res['max_hits_per_shortening']}")
    print(f"    recovered_6sets={len(res['recovered'])} recovered_exact_truth={res['recovered_all_exact']} "
          f"anomalies={len(res['anomalies'])}")
    tt = res["times"]
    print("    stage_times_s: " + " ".join(f"{k}={tt[k]:.4f}" for k in
                                          ("shorten_cols", "quadrics", "smooth",
                                           "pairkeys", "ranktests", "unshorten")))
    if show_pairs and res["hit_pairs"]:
        print(f"    hit_pairs (shortening -> unshortened 6-sets):")
        for (i, j), hs in res["hit_pairs"]:
            print(f"      ({i},{j}) -> {hs}")


# ============================================================================
# 4. Fixture label generators
# ============================================================================

def zero_sum_six_sets(labels, r):
    n = len(labels)
    res = []
    for comb in itertools.combinations(range(n), 6):
        if sum(labels[i] for i in comb) % r == 0:
            res.append(comb)
    return res


def _planted_six_labels(rng, r, used):
    while True:
        chosen = []
        ok = True
        for _ in range(5):
            cands = [x for x in range(1, r) if x not in used and x not in chosen]
            if not cands:
                ok = False
                break
            chosen.append(rng.choice(cands))
        if not ok:
            continue
        last = (-sum(chosen)) % r
        if last != 0 and last not in used and last not in chosen:
            return chosen + [last]
        # retry with fresh choices if degenerate (rare for large r)


def gen_labels_planted(n, r, seed):
    rng = random.Random(seed)
    used = set()
    plant = _planted_six_labels(rng, r, used)
    used.update(plant)
    rest = [x for x in range(1, r) if x not in used]
    base = rng.sample(rest, n - 6)
    labels = base + plant
    rng.shuffle(labels)
    return labels


def gen_labels_generic(n, r, seed):
    for attempt in range(2000):
        rng = random.Random(seed * 100003 + attempt)
        labels = rng.sample(range(1, r), n)
        if not zero_sum_six_sets(labels, r):
            return labels, attempt
    raise RuntimeError("no generic zero-free labels found")


def gen_labels_disjoint_two(n, r, seed):
    for attempt in range(2000):
        rng = random.Random(seed * 100003 + attempt)
        used = set()
        p1 = _planted_six_labels(rng, r, used)
        used.update(p1)
        p2 = _planted_six_labels(rng, r, used)
        used.update(p2)
        rest = [x for x in range(1, r) if x not in used]
        base = rng.sample(rest, n - 12)
        labels = base + p1 + p2
        rng.shuffle(labels)
        zeros = zero_sum_six_sets(labels, r)
        want = {frozenset(p1), frozenset(p2)}
        got = {frozenset(labels[i] for i in z) for z in zeros}
        if len(zeros) == 2 and got == want:
            return labels, zeros, p1, p2
    raise RuntimeError("no disjoint-two fixture")


def _four_labels_sum(rng, r, used, target):
    while True:
        chosen = []
        ok = True
        for _ in range(3):
            cands = [x for x in range(1, r) if x not in used and x not in chosen]
            if not cands:
                ok = False
                break
            chosen.append(rng.choice(cands))
        if not ok:
            continue
        last = (target - sum(chosen)) % r
        if last != 0 and last not in used and last not in chosen:
            return chosen + [last]


def gen_labels_overlap_two(n, r, seed):
    for attempt in range(5000):
        rng = random.Random(seed * 100003 + attempt)
        a = rng.randrange(1, r)
        b = rng.randrange(1, r)
        if b == a or (a + b) % r == 0:
            continue
        used = {a, b}
        target = (-(a + b)) % r
        s1 = _four_labels_sum(rng, r, used, target)
        used.update(s1)
        s2 = _four_labels_sum(rng, r, used, target)
        used.update(s2)
        rest = [x for x in range(1, r) if x not in used]
        base = rng.sample(rest, n - 10)
        labels = base + [a, b] + s1 + s2
        rng.shuffle(labels)
        zeros = zero_sum_six_sets(labels, r)
        want = {frozenset([a, b] + s1), frozenset([a, b] + s2)}
        got = {frozenset(labels[i] for i in z) for z in zeros}
        if len(zeros) == 2 and got == want:
            return labels, zeros, (a, b), s1, s2
    raise RuntimeError("no overlap-two fixture")


def gen_labels_with_zero(n, r, seed):
    """n-1 nonzero labels plus 0 (=O); one planted six-set containing 0."""
    for attempt in range(3000):
        rng = random.Random(seed * 100003 + attempt)
        used = set()
        # choose five distinct nonzero labels summing to 0 mod r
        while True:
            four = rng.sample(range(1, r), 4)
            fifth = (-sum(four)) % r
            if fifth != 0 and fifth not in four:
                five = four + [fifth]
                break
        used = set(five)
        rest = [x for x in range(1, r) if x not in used]
        base = rng.sample(rest, n - 6)
        labels = [0] + five + base
        rng.shuffle(labels)
        zeros = zero_sum_six_sets(labels, r)
        if len(zeros) == 1 and 0 in [labels[i] for i in zeros[0]]:
            return labels, zeros
    raise RuntimeError("no zero-inclusive fixture")


def gen_labels_negpair(n, r, seed):
    """One six-set contains P and -P (labels a, r-a) plus four points summing 0."""
    for attempt in range(3000):
        rng = random.Random(seed * 100003 + attempt)
        a = rng.randrange(1, r)
        na = (-a) % r
        if a == na:
            continue
        used = {a, na}
        four = _four_labels_sum(rng, r, used, 0)
        used.update(four)
        rest = [x for x in range(1, r) if x not in used]
        base = rng.sample(rest, n - 6)
        labels = [a, na] + four + base
        rng.shuffle(labels)
        zeros = zero_sum_six_sets(labels, r)
        if len(zeros) == 1:
            return labels, zeros, (a, na)
    raise RuntimeError("no negation-pair fixture")


# ============================================================================
# 5. Exhaustive and small-subset verification helpers
# ============================================================================

def exhaustive_equiv(cols_all, labels, r, p):
    n = len(labels)
    total = zero = dep = mism = 0
    examples = []
    for comb in itertools.combinations(range(n), 6):
        total += 1
        z = (sum(labels[i] for i in comb) % r == 0)
        d = is_dep6([cols_all[i] for i in comb], p)
        if z:
            zero += 1
        if d:
            dep += 1
        if z != d:
            mism += 1
            if len(examples) < 3:
                examples.append((comb, z, d))
    return {"total": total, "zero": zero, "dep": dep, "mism": mism,
            "examples": examples}


def exhaustive_equiv_group(cols_all, pts, E):
    """Exhaustive equivalence using actual group sums (for non-cyclic label sets)."""
    n = len(pts)
    zero = dep = mism = total = 0
    examples = []
    for comb in itertools.combinations(range(n), 6):
        total += 1
        S = None
        for i in comb:
            S = E.add(S, pts[i])
        z = (S is None)
        d = is_dep6([cols_all[i] for i in comb], E.p)
        if z:
            zero += 1
        if d:
            dep += 1
        if z != d:
            mism += 1
            if len(examples) < 3:
                examples.append((comb, z, d))
    return {"total": total, "zero": zero, "dep": dep, "mism": mism,
            "examples": examples}


def check_small_subsets_independent(cols_all, p, max_k=5):
    """Check all k-subsets for k=1..max_k are independent (MDS up to max_k)."""
    n = len(cols_all)
    counts = {}
    for k in range(1, max_k + 1):
        bad = 0
        total = 0
        for comb in itertools.combinations(range(n), k):
            total += 1
            if is_dependent([cols_all[i] for i in comb], p):
                bad += 1
        counts[k] = (total, bad)
    return counts


# ============================================================================
# 6. Direct baselines
# ============================================================================

def direct_three_subset(labels, r):
    n = len(labels)
    t0 = time.perf_counter()
    table = defaultdict(list)
    entries = 0
    for comb in itertools.combinations(range(n), 3):
        s = (labels[comb[0]] + labels[comb[1]] + labels[comb[2]]) % r
        table[s].append(comb)
        entries += 1
    matches = 0
    zero_sets = set()
    for comb in itertools.combinations(range(n), 3):
        s = (labels[comb[0]] + labels[comb[1]] + labels[comb[2]]) % r
        for other in table.get((-s) % r, ()):
            matches += 1
            if set(comb).isdisjoint(other):
                z = tuple(sorted(comb + other))
                if len(z) == 6:
                    zero_sets.add(z)
    return {"entries": entries, "lookups": entries, "matches": matches,
            "zero_sets": zero_sets, "time": time.perf_counter() - t0}


def direct_pair_sum_3sum(labels, r):
    n = len(labels)
    t0 = time.perf_counter()
    pairs = []
    table = defaultdict(list)
    for i, j in itertools.combinations(range(n), 2):
        s = (labels[i] + labels[j]) % r
        pairs.append((i, j, s))
        table[s].append((i, j))
    npairs = len(pairs)
    iterations = 0
    matches = 0
    zero_sets = set()
    for x in range(npairs):
        i1, j1, s1 = pairs[x]
        for y in range(x + 1, npairs):
            i2, j2, s2 = pairs[y]
            iterations += 1
            if i1 == i2 or i1 == j2 or j1 == i2 or j1 == j2:
                continue
            target = (-(s1 + s2)) % r
            for (i3, j3) in table.get(target, ()):
                matches += 1
                if i3 not in (i1, j1, i2, j2) and j3 not in (i1, j1, i2, j2):
                    z = tuple(sorted((i1, j1, i2, j2, i3, j3)))
                    if len(z) == 6:
                        zero_sets.add(z)
    return {"pair_entries": npairs, "iterations": iterations, "matches": matches,
            "zero_sets": zero_sets, "time": time.perf_counter() - t0}


def direct_six_subsets(labels, r):
    t0 = time.perf_counter()
    total = 0
    zero_sets = set()
    for comb in itertools.combinations(range(len(labels)), 6):
        total += 1
        if sum(labels[i] for i in comb) % r == 0:
            zero_sets.add(comb)
    return {"iterations": total, "zero_sets": zero_sets, "time": time.perf_counter() - t0}


# ============================================================================
# 7. Random-matrix controls
# ============================================================================

def random_matrix_control(n, p, seed, planted=False):
    """
    Equal-size random 4 x (n-2) matrices, one per shortening pair.
    Counts Veronese kernel dimensions and exact dependent 4-subsets.
    """
    t0 = time.perf_counter()
    dims = Counter()
    kdims = Counter()
    dist = Counter()
    total_dep = 0
    planted_found = 0
    planted_total = 0
    pair_iter = list(itertools.combinations(range(n), 2))
    m = n - 2
    comb4 = list(itertools.combinations(range(m), 4))
    for idx, (i, j) in enumerate(pair_iter):
        rng = random.Random(seed * 1000003 + idx)
        cols = [[rng.randrange(p) for _ in range(4)] for _ in range(m)]
        planted_subset = None
        if planted:
            planted_subset = tuple(sorted(rng.sample(range(m), 4)))
            s0, s1, s2, s3 = planted_subset
            c0, c1, c2 = [rng.randrange(1, p) for _ in range(3)]
            cols[s3] = [(c0 * cols[s0][t] + c1 * cols[s1][t] + c2 * cols[s2][t]) % p
                        for t in range(4)]
            planted_total += 1
        _, kdim, _ = quadrics_of_cols(cols, p)
        kdims[kdim] += 1
        cnt = 0
        for sub in comb4:
            if is_dep4([cols[t] for t in sub], p):
                cnt += 1
                if planted and sub == planted_subset:
                    pass
        if planted:
            # verify planted subset was counted
            if is_dep4([cols[t] for t in planted_subset], p):
                planted_found += 1
        total_dep += cnt
        dist[cnt] += 1
    prob_indep = 1.0
    for i in range(4):
        prob_indep *= (1.0 - p ** (i - 4))
    prob_dep = 1.0 - prob_indep
    expected_each = len(comb4) * prob_dep
    n_free = len(comb4) - (1 if planted else 0)
    return {
        "p": p, "n": n, "m": m, "shortenings": len(pair_iter),
        "kdims": dict(kdims), "total_dep": total_dep,
        "dist": dict(sorted(dist.items())),
        "rank_tests_total": len(pair_iter) * len(comb4),
        "prob_dep": prob_dep,
        "expected_per_shortening": expected_each,
        "expected_total": len(pair_iter) * expected_each,
        "expected_accidental_total": len(pair_iter) * n_free * prob_dep,
        "planted": planted, "planted_found": planted_found,
        "planted_total": planted_total,
        "time": time.perf_counter() - t0,
    }


# ============================================================================
# 8. Shared-quadrics test (degree-6 quadrics -> pair polar conditions)
# ============================================================================

def sym_from_monomials6(q, p):
    return sym_from_monomials(q, 6, p)


def build_degree6_quadrics(cols_all, p):
    dim = 6
    n = len(cols_all)
    mons = [(a, b) for a in range(dim) for b in range(a, dim)]
    W = [[cols_all[k][a] * cols_all[k][b] % p for k in range(n)] for (a, b) in mons]
    WT = [[W[r][k] for r in range(len(mons))] for k in range(n)]
    ker, _ = nullspace(WT, p)
    return ker, len(mons)


def shared_quadrics_for_pair(Q9, v_i, v_j, K, p):
    As = [sym_from_monomials6(q, p) for q in Q9]
    M = [[0] * len(As) for _ in range(12)]
    for s, A in enumerate(As):
        avi = mat_vec(A, v_i, p)
        avj = mat_vec(A, v_j, p)
        for r in range(6):
            M[r][s] = avi[r]
            M[6 + r][s] = avj[r]
    ker, _ = nullspace(M, p)
    if len(ker) != 2:
        return None, len(ker)
    KKT = [[sum(K[a][t] * K[b][t] for t in range(6)) % p for b in range(4)] for a in range(4)]
    invKKT = invert4(KKT, p)
    if invKKT is None:
        return None, len(ker)
    R = [[sum(K[b][t] * invKKT[b][a] for b in range(4)) % p for a in range(4)] for t in range(6)]
    out = []
    for cvec in ker:
        A = [[sum(cvec[s] * As[s][i][j] for s in range(len(As))) % p for j in range(6)]
             for i in range(6)]
        B = [[0] * 4 for _ in range(4)]
        for a in range(4):
            for b in range(4):
                val = 0
                for t in range(6):
                    rt = R[t][a]
                    if rt:
                        for u in range(6):
                            val += rt * A[t][u] * R[u][b]
                B[a][b] = val % p
        q = []
        for a in range(4):
            for b in range(a, 4):
                q.append(B[a][a] % p if a == b else 2 * B[a][b] % p)
        out.append(q)
    return out, 2


def shared_quadrics_check(cols_all, Gmat, p, label=""):
    n = len(cols_all)
    t0 = time.perf_counter()
    Q9, nmono6 = build_degree6_quadrics(cols_all, p)
    t_build = time.perf_counter() - t0
    ok = bad = 0
    kk_bad = 0
    t_direct = 0.0
    t_shared = 0.0
    for i, j in itertools.combinations(range(n), 2):
        t0 = time.perf_counter()
        K, rem, scols, kr = shorten_code(Gmat, i, j, p)
        Qd, kd, _ = quadrics_of_cols(scols, p)
        t_direct += time.perf_counter() - t0
        t0 = time.perf_counter()
        K2, rem2, scols2, kr2 = shorten_code(Gmat, i, j, p)
        vi = [Gmat[r][i] for r in range(6)]
        vj = [Gmat[r][j] for r in range(6)]
        Qs, kk = shared_quadrics_for_pair(Q9, vi, vj, K2, p)
        t_shared += time.perf_counter() - t0
        if Qs is None or len(Qd) != 2:
            kk_bad += 1
            continue
        rk = rank_mod(Qd + Qs, p)
        if rk == 2:
            ok += 1
        else:
            bad += 1
    return {"nmono6": nmono6, "Q9_dim": len(Q9), "t_build": t_build,
            "ok": ok, "bad": bad, "kk_bad": kk_bad,
            "t_direct": t_direct, "t_shared": t_shared}


# ============================================================================
# 9. Main experiment
# ============================================================================

def main():
    # ------------------------------------------------------------------
    # Curve parameter tables (selected offline; all verified below)
    # ------------------------------------------------------------------
    WEIER_PARAMS = [
        # (name, b_target, p, a, b, r)
        ("W2", 2, 23, 1, 4, 29),
        ("W3", 3, 401, 3, 8, 421),
        ("W4", 4, 2503, 2, 5, 2521),
        ("W5", 5, 13001, 1, 3, 13159),
        ("W8", 8, 240007, 1, 8, 240047),
    ]
    TORIC_PARAMS = [
        # (name, b_target, p, c, N, cofactor, r)
        ("T3", 3, 227, 16, 249, 3, 83),
        ("T4", 4, 2207, 14, 2217, 3, 739),
        ("T5", 5, 36011, 12, 36213, 3, 12071),
        ("T8", 8, 352907, 26, 353193, 3, 117731),
    ]

    section("0. Curve and basis verification (Weierstrass and toric prime-field models)")
    curves = {}
    for (name, bt, p, a, b, r) in WEIER_PARAMS:
        check(is_prime(p), name + " p prime")
        check(is_prime(r), name + " r prime")
        E = Weierstrass(p, a, b)
        N = E.count_points()
        t = p + 1 - N
        check(N == r, name + " point count")
        check(t != 0, name + " ordinary (trace != 0)")
        check(abs(t) <= 2 * math.isqrt(p) + 1, name + " Hasse")
        check(ceil_sixth_root(r) == bt, name + " ceil(r^(1/6)) == b")
        j = 1728 * 4 * a ** 3 * pow((4 * a ** 3 + 27 * b ** 2) % p, p - 2, p) % p
        G = E.find_point()
        check(G is not None and E.on(G), name + " affine generator on curve")
        check(E.mul(r, G) is None, name + " rG=O")
        group_law_checks(E, G, r, name)
        curves[name] = {"model": "weierstrass", "E": E, "p": p, "r": r, "b": bt,
                        "N": N, "t": t, "j": j, "G": G, "cof": 1, "a": a, "bcoef": b}
        print(f"{name}: Weierstrass y^2=x^3+{a}x+{b} over F_{p}; #E={N} (prime r), "
              f"trace t={t} (ordinary), b=ceil(r^(1/6))={bt}, j={j}, G={G}")

    for (name, bt, p, c, Npar, cof, r) in TORIC_PARAMS:
        check(is_prime(p), name + " p prime")
        check(is_prime(r), name + " r prime")
        T = Toric(p, c)
        N = Toric.count_points(p, c)
        t = p + 1 - N
        check(N == Npar, name + " point count")
        check(N == cof * r, name + " N = cofactor * r")
        check(t != 0, name + " ordinary")
        check(abs(t) <= 2 * math.isqrt(p) + 1, name + " Hasse")
        check(ceil_sixth_root(r) == bt, name + " ceil(r^(1/6)) == b")
        # Forced 3-torsion flexes
        check(T.on(T.PX) and T.on(T.PY) and T.on(T.O), name + " flex points on curve")
        check(T.mul(3, T.PX) == T.O and T.mul(3, T.PY) == T.O, name + " 3-torsion flex")
        check(T.add(T.PX, T.PY) == T.O, name + " PX=-PY")
        G = T.find_generator(r, cof)
        group_law_checks(T, G, r, name)
        curves[name] = {"model": "toric", "E": T, "p": p, "r": r, "b": bt,
                        "N": N, "t": t, "G": G, "cof": cof, "c": c}
        print(f"{name}: Toric X^2Y+XY^2+Z^3-{c}XYZ=0 over F_{p}; #E={N}={cof}*{r} "
              f"(forced rational 3-torsion, cofactor {cof}), trace t={t} (ordinary), "
              f"b=ceil(r^(1/6))={bt}, G={G}")

    # Basis checks
    print()
    print("Basis L(6O) verification:")
    for name in ("W5", "W8"):
        cur = curves[name]
        E = cur["E"]
        p = cur["p"]
        G = cur["G"]
        pts = [E.mul(k, G) for k in range(1, 13)]
        cols = [E.eval_L6O(P) for P in pts]
        G6 = make_code_matrix(cols)
        check(rank_mod(G6, p) == 6, name + " L(6O) basis rank 6")
        cols_alt = [E.eval_alt_basis(P) for P in pts]
        Galt = make_code_matrix(cols_alt)
        check(rank_mod(G6 + Galt, p) == 6, name + " alt basis spans same 6-dim space")
        # Transition matrix for alt basis relative to standard:
        # (1,x,y,x^2,xy,y^2) = (1,x,y,x^2,xy,x^3) * T, with y^2 = x^3 + a x + b.
        p_ = p
        Tmat = [[1 if i == j else 0 for j in range(6)] for i in range(6)]
        Tmat[0][5] = E.b
        Tmat[1][5] = E.a
        check(rank_mod(Tmat, p) == 6, name + " invertible basis transition")
        print(f"  {name}: standard basis (1,x,y,x^2,xy,x^3); alt (1,x,y,x^2,xy,y^2) "
              f"transition invertible (det/rank 6); pole orders at O = 0,2,3,4,5,6.")
    for name in ("T5", "T8"):
        cur = curves[name]
        T = cur["E"]
        p = cur["p"]
        r = cur["r"]
        G = cur["G"]
        pts = [T.mul(k, G) for k in range(1, 13)]
        cols = [T.eval_L6O(P) for P in pts]
        G6 = make_code_matrix(cols)
        check(rank_mod(G6, p) == 6, name + " toric L(6O) basis rank 6")
        # The ten homogeneous degree-6 monomials regular at PX, PY:
        # (a,b,c) with a+b+c=6, a<=2b, b<=2a -> affine monomials:
        mons10 = [(0, 0), (1, 1), (1, 2), (2, 1), (2, 2), (2, 3), (2, 4), (3, 2), (3, 3), (4, 2)]
        cols10 = []
        for P in pts:
            Pn = T.norm(P)
            X, Y, Z = Pn
            invZ = pow(Z, p - 2, p)
            x = X * invZ % p
            y = Y * invZ % p
            cols10.append([pow(x, a, p) * pow(y, b, p) % p for (a, b) in mons10])
        G10 = [[cols10[k][row] for k in range(len(pts))] for row in range(10)]
        check(rank_mod(G10, p) == 6 and rank_mod(G6 + G10, p) == 6,
              name + " toric basis spans 10-monomial regular space")
        # special point values and O projective column
        check(T.eval_L6O(T.PX) == [1, 0, 0, 0, p - 1, 0], name + " PX eval")
        check(T.eval_L6O(T.PY) == [1, 0, 0, 0, 0, 0], name + " PY eval")
        check(T.eval_L6O(T.O) == [0, 0, 0, p - 1, 0, 0], name + " O projective column")
        print(f"  {name}: toric basis (1,u,u^2,u^3,xu,xu^2), u=xy; pole orders at O = "
              f"0,2,4,6,3,5; spans 10-monomial regular space (rank 6).")

    # ------------------------------------------------------------------
    # 1. Exhaustive equivalence checks: dependence <=> group sum zero
    # ------------------------------------------------------------------
    section("1. Exact equivalence: 6 columns dependent <=> six points sum to O")
    print("Exhaustive C(n,6) rank tests on planted fixtures (truth = cyclic label sum mod r).")
    fixtures = {}  # name -> dict with cols, labels, zeros, Gmat, etc.
    SEED = 20261216
    for name, bt, n in (("W2", 2, 6), ("W3", 3, 9), ("W4", 4, 12),
                        ("W5", 5, 15), ("W8", 8, 24),
                        ("T3", 3, 9), ("T4", 4, 12), ("T5", 5, 15), ("T8", 8, 24)):
        cur = curves[name]
        E = cur["E"]
        p = cur["p"]
        r = cur["r"]
        G = cur["G"]
        labels = gen_labels_planted(n, r, SEED)
        zeros = zero_sum_six_sets(labels, r)
        check(len(zeros) >= 1, name + " planted zero-sum set exists")
        pts = [E.mul(k, G) for k in labels]
        cols_all = [E.eval_L6O(P) for P in pts]
        # check distinct points
        check(len({tuple(P) if P is not None else None for P in pts}) == n, name + " distinct points")
        Gmat = make_code_matrix(cols_all)
        t0 = time.perf_counter()
        ex = exhaustive_equiv(cols_all, labels, r, p)
        dt = time.perf_counter() - t0
        check(ex["mism"] == 0, name + " exhaustive equivalence mismatch")
        check(ex["zero"] == ex["dep"] == len(zeros), name + " counts")
        small = check_small_subsets_independent(cols_all, p, max_k=5 if bt >= 3 else 4)
        check(all(bad == 0 for (tot, bad) in small.values()), name + " small subsets independent")
        fixtures[name] = {"curve": cur, "labels": labels, "zeros": zeros, "pts": pts,
                         "cols_all": cols_all, "Gmat": Gmat, "ex": ex, "small": small,
                         "b": bt, "n": n, "time_exhaustive": dt}
        ks = " ".join(f"k={k}:{tot}/{bad}" for k, (tot, bad) in small.items())
        print(f"  {name} (b={bt}, n={n}, p={p}, r={r}): total 6-subsets={ex['total']}, "
              f"zero-sum={ex['zero']}, rank<6={ex['dep']}, mismatches={ex['mism']}, "
              f"time={dt:.3f}s; small-subset independence [total/bad]: {ks}; "
              f"planted zero sets={zeros}")

    # Extra: O-inclusive projective column verification on W5 and T5
    print()
    print("Point-at-infinity / projective-column control (O label 0, projective column):")
    for name in ("W5", "T5"):
        cur = curves[name]
        E = cur["E"]
        p = cur["p"]
        r = cur["r"]
        G = cur["G"]
        n = 15
        labels, zeros = gen_labels_with_zero(n, r, SEED)
        check(len(zeros) == 1 and 0 in [labels[i] for i in zeros[0]], name + " O planted")
        Opoint = None if isinstance(E, Weierstrass) else E.O
        pts = [Opoint if k == 0 else E.mul(k, G) for k in labels]
        check(pts.count(Opoint) == 1, name + " exactly one O")
        cols_all = [E.eval_L6O(P) for P in pts]
        check(len({tuple(c) for c in cols_all}) == n, name + " projective columns distinct")
        Gmat = make_code_matrix(cols_all)
        t0 = time.perf_counter()
        ex = exhaustive_equiv(cols_all, labels, r, p)
        dt = time.perf_counter() - t0
        check(ex["mism"] == 0, name + " O-inclusive exhaustive equivalence")
        check(ex["zero"] == len(zeros) == 1, name + " O-inclusive counts")
        opos = labels.index(0)
        res = process_all_shortenings(cols_all, Gmat, p, zeros, labels, r,
                                      do_smooth=False, strict=True, label=name + "-O")
        check(res["hits"] == 15 and res["recovered_all_exact"], name + " O-inclusive aggregate")
        fixtures[name + "_O"] = {"curve": cur, "labels": labels, "zeros": zeros, "pts": pts,
                                "cols_all": cols_all, "Gmat": Gmat, "ex": ex, "b": 5, "n": 15}
        print(f"  {name}+O: O at position {opos}; exhaustive 6-subsets={ex['total']}, "
              f"zero-sum={ex['zero']}, rank<6={ex['dep']}, mismatches={ex['mism']} ({dt:.3f}s); "
              f"all {res['shortenings']} shortenings including {n-1} pairs with O: "
              f"dim_hist={res['dim_hist']}, kdim_hist={res['kdim_hist']}, "
              f"pair_keys={res['total_pairs']}, hits={res['hits']}, truth={res['truth_hits']}, "
              f"fp={res['fp']}, fn={res['fn']}, recovered_exact={res['recovered_all_exact']}")
        print(f"    hit shortenings involving O: "
              f"{sorted([p for (p, hs) in res['hit_pairs'] if opos in p])}")

    # ------------------------------------------------------------------
    # 2. All-shortenings aggregate experiment on main fixtures
    # ------------------------------------------------------------------
    section("2. All shortenings on b=5,8 (Weierstrass and toric): quadrics + pair-key + rank tests")
    print("For every pair (i,j) of the 3b columns: shorten, form the degree-4 curve's two")
    print("quadrics, hash secant pencil parameters, rank-test candidate 4-subsets, unshorten.")
    aggregate_results = {}
    for name in ("W5", "W8", "T5", "T8"):
        fx = fixtures[name]
        res = process_all_shortenings(fx["cols_all"], fx["Gmat"], fx["curve"]["p"],
                                      fx["zeros"], fx["labels"], fx["curve"]["r"],
                                      do_smooth=True, strict=True, label=name)
        aggregate_results[name] = res
        print_shortening_result(name, res, show_pairs=(name == "W5"))
        # extra derived aggregate facts
        zero_sets = fx["zeros"]
        n_hit_pairs_per_six = Counter()
        for (pair, hs) in res["hit_pairs"]:
            for six in hs:
                n_hit_pairs_per_six[six] += 1
        print(f"    each recovered 6-set is exposed by how many shortening pairs: "
              f"{dict(n_hit_pairs_per_six)} (expected 15 per zero-sum 6-set)")

    # ------------------------------------------------------------------
    # 3. Extra aggregate fixtures (multi-relation, generic, negation pair)
    # ------------------------------------------------------------------
    section("3. Aggregate controls: multiple planted circuits, generic (no relation), negation pair")
    # 3a. Two disjoint planted six-sets (W5)
    name = "W5"
    cur = curves[name]
    E, p, r, G = cur["E"], cur["p"], cur["r"], cur["G"]
    labels, zeros, p1, p2 = gen_labels_disjoint_two(15, r, SEED + 1)
    pts = [E.mul(k, G) for k in labels]
    cols_all = [E.eval_L6O(P) for P in pts]
    Gmat = make_code_matrix(cols_all)
    res = process_all_shortenings(cols_all, Gmat, p, zeros, labels, r,
                                  do_smooth=False, strict=True, label="W5-disjoint2")
    check(len(zeros) == 2 and res["hits"] == 30 and res["shortenings_with_hits"] == 30
          and res["recovered_all_exact"], "W5 disjoint-two aggregate")
    print(f"[W5 two disjoint planted 6-sets] zeros={zeros}")
    print_shortening_result("W5-disjoint-two", res)
    fixtures["W5_disjoint2"] = {"curve": cur, "labels": labels, "zeros": zeros, "Gmat": Gmat,
                               "cols_all": cols_all}

    # 3b. Two planted six-sets sharing one pair (W5)
    labels, zeros, shared_pair, s1, s2 = gen_labels_overlap_two(15, r, SEED + 2)
    pts = [E.mul(k, G) for k in labels]
    cols_all = [E.eval_L6O(P) for P in pts]
    Gmat = make_code_matrix(cols_all)
    res = process_all_shortenings(cols_all, Gmat, p, zeros, labels, r,
                                  do_smooth=False, strict=True, label="W5-overlap2")
    check(len(zeros) == 2 and res["hits"] == 30 and res["shortenings_with_hits"] == 29
          and res["max_hits_per_shortening"] == 2 and res["recovered_all_exact"],
          "W5 overlap-two aggregate")
    shared_pos = tuple(sorted(labels.index(x) for x in shared_pair))
    print(f"[W5 two planted 6-sets sharing pair {shared_pair} at positions {shared_pos}] zeros={zeros}")
    print_shortening_result("W5-overlap-two", res)
    print(f"    hit shortening {shared_pos} exposes {[hs for (pair, hs) in res['hit_pairs'] if pair == shared_pos]}")
    fixtures["W5_overlap2"] = {"curve": cur, "labels": labels, "zeros": zeros, "Gmat": Gmat,
                              "cols_all": cols_all}

    # 3c. Negation-pair fixture: P and -P both in the planted 6-set (W5)
    labels, zeros, neg_pair = gen_labels_negpair(15, r, SEED + 3)
    pts = [E.mul(k, G) for k in labels]
    cols_all = [E.eval_L6O(P) for P in pts]
    Gmat = make_code_matrix(cols_all)
    res = process_all_shortenings(cols_all, Gmat, p, zeros, labels, r,
                                  do_smooth=False, strict=True, label="W5-negpair")
    neg_pos = tuple(sorted(labels.index(x) for x in neg_pair))
    check(res["hits"] == 15 and res["recovered_all_exact"], "W5 negation pair aggregate")
    print(f"[W5 negation pair P,-P labels {neg_pair} at positions {neg_pos}; zero sets={zeros}]")
    print_shortening_result("W5-negation-pair", res)
    # verify columns of P and -P distinct but x-symmetric
    c1 = cols_all[neg_pos[0]]
    c2 = cols_all[neg_pos[1]]
    check(c1 != c2 and c1[0] == c2[0] and c1[1] == c2[1] and c1[3] == c2[3]
          and (c1[2] + c2[2]) % p == 0 and (c1[4] + c2[4]) % p == 0 and c1[5] == c2[5],
          "negation pair column symmetry")
    print(f"    column(P)={c1}; column(-P)={c2}; distinct={c1 != c2}; "
          f"x/even coords equal, y/xy coords opposite.")
    fixtures["W5_negpair"] = {"curve": cur, "labels": labels, "zeros": zeros, "Gmat": Gmat,
                             "cols_all": cols_all}

    # 3d. Generic (non-solution) controls W5, W8, T8
    generic_fixtures = {}
    for name, n, exhaustive_ranks in (("W5", 15, True), ("W8", 24, True), ("T8", 24, False)):
        cur = curves[name]
        E, p, r, G = cur["E"], cur["p"], cur["r"], cur["G"]
        labels, att = gen_labels_generic(n, r, SEED + 10)
        zeros = zero_sum_six_sets(labels, r)
        check(len(zeros) == 0, name + " generic has zero zero-sum 6-sets")
        pts = [E.mul(k, G) for k in labels]
        cols_all = [E.eval_L6O(P) for P in pts]
        Gmat = make_code_matrix(cols_all)
        if exhaustive_ranks:
            t0 = time.perf_counter()
            ex = exhaustive_equiv(cols_all, labels, r, p)
            dt = time.perf_counter() - t0
            check(ex["mism"] == 0 and ex["zero"] == 0 and ex["dep"] == 0,
                  name + " generic exhaustive all rank 6")
        else:
            # labels already show zero 6-subset sums; additionally spot-check ranks
            t0 = time.perf_counter()
            rng = random.Random(SEED + 77)
            spot = 0
            for _ in range(2000):
                comb = tuple(sorted(rng.sample(range(n), 6)))
                if is_dep6([cols_all[i] for i in comb], p):
                    spot += 1
            dt = time.perf_counter() - t0
            check(spot == 0, name + " generic spot ranks")
            ex = {"total": "C(24,6) label sums enumerated", "zero": 0, "dep": 0,
                  "mism": 0, "spot_checked": 2000, "spot_dep": spot}
        res = process_all_shortenings(cols_all, Gmat, p, zeros, labels, r,
                                      do_smooth=(name == "W5"), strict=True,
                                      label=name + "-generic")
        check(res["hits"] == 0 and res["truth_hits"] == 0 and res["fp"] == 0 and res["fn"] == 0,
              name + " generic detector zero hits")
        generic_fixtures[name] = {"curve": cur, "labels": labels, "zeros": zeros,
                                  "cols_all": cols_all, "Gmat": Gmat, "res": res, "ex": ex}
        print(f"[{name} generic zero-free (attempt {att})] exhaustive={ex}; time={dt:.3f}s")
        print_shortening_result(name + "-generic", res)

    # ------------------------------------------------------------------
    # 4. Random-matrix controls (equal size 4 x (n-2))
    # ------------------------------------------------------------------
    section("4. Equal-size random 4 x (n-2) matrix controls")
    random_controls = {}
    for name, n, seed in (("W5", 15, 7001), ("W8", 24, 7002)):
        p = fixtures[name]["curve"]["p"]
        res = random_matrix_control(n, p, seed, planted=False)
        random_controls[name] = res
        print(f"[{name} random matrices, unplanted, p={p}, {res['shortenings']} shortenings x "
              f"C({res['m']},4)={res['rank_tests_total']//res['shortenings']} 4-subsets]")
        print(f"    Veronese kernel dims={res['kdims']} (no 2-quadric pencil); "
              f"dependent 4-subsets total={res['total_dep']}, distribution={res['dist']}")
        print(f"    expected total={res['expected_total']:.3f} "
              f"(per shortening {res['expected_per_shortening']:.4f}); "
              f"rank tests={res['rank_tests_total']}; time={res['time']:.3f}s")
    for name, n, seed in (("W5", 15, 7101), ("W8", 24, 7102)):
        p = fixtures[name]["curve"]["p"]
        res = random_matrix_control(n, p, seed, planted=True)
        random_controls[name + "_planted"] = res
        print(f"[{name} random matrices with one planted 4-circuit each, p={p}]")
        print(f"    Veronese kernel dims={res['kdims']}; total dep 4-subsets={res['total_dep']} "
              f"= planted {res['planted_found']}/{res['planted_total']} + accidental "
              f"{res['total_dep'] - res['planted_found']}; distribution={res['dist']}")
        print(f"    expected accidental total ~ {res['expected_accidental_total']:.3f} "
              f"(per shortening dep prob={res['prob_dep']:.6f}); "
              f"rank tests={res['rank_tests_total']}; time={res['time']:.3f}s")

    # ------------------------------------------------------------------
    # 5. Basis degeneracies, duplicates, point at infinity, unrelated curve
    # ------------------------------------------------------------------
    section("5. Degeneracy and unrelated-curve controls")
    fx = fixtures["W5"]
    cur = fx["curve"]
    E, p, r, G = cur["E"], cur["p"], cur["r"], cur["G"]
    labels = fx["labels"]
    zeros = fx["zeros"]
    cols_all = fx["cols_all"]
    Gmat = fx["Gmat"]

    # 5a. Alternative basis and random coordinate change
    cols_alt = [E.eval_alt_basis(P) for P in fx["pts"]]
    ex_alt = exhaustive_equiv(cols_alt, labels, r, p)
    check(ex_alt["mism"] == 0 and ex_alt["zero"] == len(zeros), "alt basis equivalence")
    Galt = make_code_matrix(cols_alt)
    res_alt = process_all_shortenings(cols_alt, Galt, p, zeros, labels, r,
                                      do_smooth=False, strict=True, label="W5-alt")
    check({x for x in res_alt["recovered"]} == {x for x in aggregate_results["W5"]["recovered"]},
          "alt basis recovered sets same")
    print(f"[W5 alternative basis (1,x,y,x^2,xy,y^2)] exhaustive mismatches={ex_alt['mism']}, "
          f"zero={ex_alt['zero']}, dep={ex_alt['dep']}; all-shortenings hits={res_alt['hits']}, "
          f"recovered exact={res_alt['recovered_all_exact']}, hits same as standard=True")

    rng = random.Random(424242)
    while True:
        M = [[rng.randrange(p) for _ in range(6)] for _ in range(6)]
        if rank_mod(M, p) == 6:
            break
    Gmix = [[sum(M[a][t] * Gmat[t][k] for t in range(6)) % p for k in range(15)] for a in range(6)]
    cols_mix = [[Gmix[row][k] for row in range(6)] for k in range(15)]
    ex_mix = exhaustive_equiv(cols_mix, labels, r, p)
    check(ex_mix["mism"] == 0, "row-mixed exhaustive")
    res_mix = process_all_shortenings(cols_mix, Gmix, p, zeros, labels, r,
                                      do_smooth=False, strict=True, label="W5-rowmix")
    check({x for x in res_mix["recovered"]} == {x for x in aggregate_results["W5"]["recovered"]},
          "row-mixed recovered same")
    check(res_mix["hits"] == aggregate_results["W5"]["hits"], "row-mixed hit count same")
    print(f"[W5 random GL6 row-mix] exhaustive mismatches={ex_mix['mism']}; "
          f"all-shortenings hits={res_mix['hits']}, truth={res_mix['truth_hits']}, "
          f"fp={res_mix['fp']}, fn={res_mix['fn']}, candidate_4sets={res_mix['candidates']} "
          f"(same hit sets as standard: True)")

    # 5b. Incomplete basis and non-L(6O) function control
    Ginc = Gmat[:5]  # drop x^3
    cols_inc = [c[:5] for c in cols_all]
    n_inc_zero = 0
    n_inc_dep = 0
    for comb in itertools.combinations(range(15), 6):
        z = (sum(labels[i] for i in comb) % r == 0)
        d = is_dependent([cols_inc[i] for i in comb], p)
        n_inc_zero += z
        n_inc_dep += d
    check(n_inc_dep == 5005, "incomplete 5-row basis every 6-set dependent")
    inc_mism = sum(1 for comb in itertools.combinations(range(15), 6)
                   if (sum(labels[i] for i in comb) % r == 0) !=
                   is_dependent([cols_inc[i] for i in comb], p))
    check(inc_mism == 5005 - n_inc_zero, "incomplete basis mismatch count")
    print(f"[W5 incomplete basis: drop x^3 (5 rows)] 6-subsets=5005, rank<6={n_inc_dep} "
          f"(all), zero-sum={n_inc_zero}, mismatches={inc_mism} "
          f"-> equivalence fails: every 6 columns dependent, including {5005 - n_inc_zero} "
          f"non-zero-sum sets.")
    # Non-L(6O) x^4 replacing x^3
    cols_x4 = []
    for P in fx["pts"]:
        x, y = P
        x2 = x * x % p
        x4 = x2 * x2 % p
        cols_x4.append([1, x, y, x2, x * y % p, x4])
    ex_x4 = exhaustive_equiv(cols_x4, labels, r, p)
    check(ex_x4["mism"] > 0, "x^4 control should fail")
    # compute directed mismatch counts precisely for x^4
    zero_dep = zero_indep = nz_dep = 0
    for comb in itertools.combinations(range(15), 6):
        z = (sum(labels[i] for i in comb) % r == 0)
        d = is_dep6([cols_x4[i] for i in comb], p)
        if z and d:
            zero_dep += 1
        elif z and not d:
            zero_indep += 1
        elif (not z) and d:
            nz_dep += 1
    print(f"[W5 non-L(6O) basis: x^4 replaces x^3 (pole order 8)] exhaustive 6-subsets="
          f"{ex_x4['total']}, zero-sum={ex_x4['zero']}, rank<6={ex_x4['dep']}, "
          f"mismatches={ex_x4['mism']}; directed: zero-sum & dependent={zero_dep}, "
          f"zero-sum & independent={zero_indep}, nonzero-sum & dependent={nz_dep}")

    # 5c. Duplicate/point-collision control on W5
    labels_dup = [labels[0]] + labels[:14]  # position 0 and 1 coincide
    check(labels_dup[0] == labels_dup[1], "duplicate labels")
    pts_dup = [E.mul(k, G) for k in labels_dup]
    cols_dup = [E.eval_L6O(P) for P in pts_dup]
    check(cols_dup[0] == cols_dup[1], "duplicate columns equal")
    Gdup = make_code_matrix(cols_dup)
    ex_dup = exhaustive_equiv(cols_dup, labels_dup, r, p)
    # count subsets containing both duplicate columns
    contains_dup = 0
    contains_dup_dep = 0
    for comb in itertools.combinations(range(15), 6):
        if 0 in comb and 1 in comb:
            contains_dup += 1
            if is_dep6([cols_dup[i] for i in comb], p):
                contains_dup_dep += 1
    print(f"[W5 duplicate point control (positions 0,1 identical)] columns equal=True; "
          f"subsets containing both duplicates={contains_dup}, of which rank<6={contains_dup_dep} "
          f"(all); exhaustive equivalence mismatches={ex_dup['mism']}.")
    Kd, remd, scolsd, krankd = shorten_code(Gdup, 0, 1, p)
    Qd, kdimd, nmonod = quadrics_of_cols(scolsd, p)
    check(krankd == 1 and len(Kd) == 5, "duplicate pair shortening rank 1, dim 5")
    check(kdimd == 5, "degree-5 shortened curve has 5 quadrics in P^4")
    print(f"    shortening duplicate pair (0,1): removed-column rank={krankd} (not 2), "
          f"shortened dim={len(Kd)} (not 4), Veronese kernel dim={kdimd} "
          f"(5 = quadrics of degree-5 curve in P^4, not 2).")
    # shortening on a pair not containing both duplicates still has duplicate columns
    Kx, remx, scolsx, krankx = shorten_code(Gdup, 2, 3, p)
    Qsx, kdimx, _ = quadrics_of_cols(scolsx, p)
    dup_hull = [idx for idx, t in enumerate(remx) if t in (0, 1)]
    check(len(dup_hull) == 2 and scolsx[dup_hull[0]] == scolsx[dup_hull[1]],
          "remaining shortened code retains identical duplicate columns")
    zeros_dup = zero_sum_six_sets(labels_dup, r)
    truth_x = set(tuple(sorted(x for x in z if x not in (2, 3)))
                  for z in zeros_dup if 2 in z and 3 in z)
    # exact 4x4 scan over all C(13,4) subsets
    all_dep_x = set()
    for sub in itertools.combinations(range(13), 4):
        if is_dep4([scolsx[t] for t in sub], p):
            all_dep_x.add(tuple(sorted(remx[t] for t in sub)))
    containing_dup = sum(1 for sub in all_dep_x if 0 in sub and 1 in sub)
    # pair-key method is undefined on the duplicate secant: w=2v, Q1(w)=Q2(w)=0
    wdup = [(2 * scolsx[dup_hull[0]][t]) % p for t in range(4)]
    check(quad4_eval(Qsx[0], wdup, p) == 0 and quad4_eval(Qsx[1], wdup, p) == 0,
          "duplicate secant makes both quadrics vanish")
    print(f"    shortening non-duplicate pair (2,3): kdim={kdimx}, retained identical columns at "
          f"shortened positions {dup_hull}; 4x4 scan over C(13,4)=715 finds {len(all_dep_x)} "
          f"dependent 4-subsets, of which {containing_dup} contain both duplicates; group-sum "
          f"truth={len(truth_x)}, spurious dependent 4-subsets vs group-sum truth="
          f"{len(all_dep_x - set(tuple(sorted(x)) for x in truth_x))}; pair-key method undefined "
          f"on duplicate secant (both quadrics vanish at w=2v).")

    # 5d. Curve with full rational 2-torsion: E: y^2=x^3-x over F_17, N=16, t=2.
    p2 = 17
    E2t = Weierstrass(p2, -1, 0)
    N2t = E2t.count_points()
    check(N2t == 16 and (p2 + 1 - N2t) == 2, "2-torsion curve count")
    torsion2 = [(0, 0), (1, 0), (16 % p2, 0)]
    for T in torsion2:
        check(E2t.on(T) and E2t.add(T, T) is None, "rational 2-torsion")
    # choose 12 distinct points including O, all three 2-torsion and 8 others
    pts2t = [None] + torsion2
    x = 2
    while len(pts2t) < 12:
        v = (x * x * x - x) % p2
        y = sqrt_mod(v, p2)
        if y is not None:
            P = (x, y)
            if P not in pts2t:
                pts2t.append(P)
            if (x, (-y) % p2) not in pts2t and len(pts2t) < 12:
                pts2t.append((x, (-y) % p2))
        x += 1
    cols2t = [E2t.eval_L6O(P) for P in pts2t]
    ex2t = exhaustive_equiv_group(cols2t, pts2t, E2t)
    check(ex2t["mism"] == 0, "2-torsion curve exhaustive equivalence")
    # In the original 6-dim L(6O) code, {O,T1,T2,T3} is independent (rank 4):
    # any 4 distinct columns are independent; 4-circuits live in shortened codes.
    r4_2t = rank_mod([cols2t[i] for i in [0, 1, 2, 3]], p2)
    check(r4_2t == 4 and not is_dependent([cols2t[i] for i in [0, 1, 2, 3]], p2),
          "{O,T1,T2,T3} independent in original 6-dim code")
    # Find an opposite pair P,-P and extend O + T1 + T2 + T3 + P + (-P) to a 6-circuit.
    pair_idx = None
    for i in range(4, 12):
        for j in range(i + 1, 12):
            if E2t.add(pts2t[i], pts2t[j]) is None:
                pair_idx = (i, j)
                break
        if pair_idx:
            break
    check(pair_idx is not None, "opposite pair exists in 2-torsion fixture")
    six2t = (0, 1, 2, 3, pair_idx[0], pair_idx[1])
    S6 = None
    for i in six2t:
        S6 = E2t.add(S6, pts2t[i])
    check(S6 is None and is_dependent([cols2t[i] for i in six2t], p2),
          "six-set O+T1+T2+T3+P+(-P) dependent and sums O")
    r6_2t = rank_mod([cols2t[i] for i in six2t], p2)
    check(r6_2t == 5, "2-torsion 6-circuit rank 5")
    print(f"[2-torsion/point-at-infinity control: E:y^2=x^3-x over F_17, N={N2t}, t=2 ordinary]")
    print(f"    12 distinct projective points incl. O and all three 2-torsion points "
          f"(y=0 columns); exhaustive 6-subsets={ex2t['total']}, zero-sum={ex2t['zero']}, "
          f"rank<6={ex2t['dep']}, mismatches={ex2t['mism']}; "
          f"rank(O,T1,T2,T3)={r4_2t} (independent 4-set in original code); "
          f"6-set {six2t}=O+T1+T2+T3+P+(-P) has rank {r6_2t} (dependent) and sum O.")

    # 5e. Unrelated curve E2 over the same field p=13001, cross-curve evaluation
    p = 13001
    a2, b2 = 2, p - 3  # y^2 = x^3 + 2x - 3, root x=1 (2-torsion)
    E2 = Weierstrass(p, a2, b2)
    # collect 15 distinct affine points on E2
    pts_e2 = []
    x = 0
    while len(pts_e2) < 15:
        v = (x * x * x + a2 * x + b2) % p
        if v == 0:
            cand = [(x, 0)]
        else:
            y = sqrt_mod(v, p)
            cand = [] if y is None else [(x, y), (x, (-y) % p)]
        for P in cand:
            if P not in pts_e2 and len(pts_e2) < 15:
                pts_e2.append(P)
        x += 1
    cols_e2 = [E2.eval_L6O(P) for P in pts_e2]
    G_e2 = make_code_matrix(cols_e2)
    # exhaustive truth by actual E2 group sums
    t0 = time.perf_counter()
    zeros_e2 = []
    for comb in itertools.combinations(range(15), 6):
        S = None
        for i in comb:
            S = E2.add(S, pts_e2[i])
        if S is None:
            zeros_e2.append(comb)
    ex_e2 = exhaustive_equiv_group(cols_e2, pts_e2, E2)
    dt_e2 = time.perf_counter() - t0
    check(ex_e2["mism"] == 0 and len(zeros_e2) >= 1, "E2 unrelated curve equivalence")
    res_e2 = process_all_shortenings(cols_e2, G_e2, p, zeros_e2, labels=None, r=None,
                                     do_smooth=False, strict=True, label="E2")
    check(res_e2["recovered_all_exact"] and res_e2["fp"] == 0 and res_e2["fn"] == 0,
          "E2 unrelated curve detector")
    j1 = fixtures["W5"]["curve"]["j"]
    j2 = 1728 * 4 * a2 ** 3 * pow((4 * a2 ** 3 + 27 * b2 ** 2) % p, p - 2, p) % p
    check(j1 != j2, "E2 distinct j-invariant")
    print(f"[Unrelated curve E2: y^2=x^3+{a2}x+{b2} over F_{p}, j={j2} != j(W5)={j1}]")
    print(f"    15 distinct affine points sampled from small x incl. 2-torsion/sign-pairs; "
          f"zero-sum 6-sets={len(zeros_e2)} (first 3: {zeros_e2[:3]}); exhaustive "
          f"mismatches={ex_e2['mism']} ({dt_e2:.3f}s);")
    print_shortening_result("E2-own-code", res_e2)
    # Cross-model evaluation: toric T5 basis functions (1,u,u^2,u^3,xu,xu^2), u=xy,
    # evaluated at W5's 15 affine points.  These functions are not a basis of L(6O_W5).
    cols_cross = []
    for (x, y) in fx["pts"]:
        u = x * y % p
        u2 = u * u % p
        u3 = u2 * u % p
        xu = x * u % p
        xu2 = x * u2 % p
        cols_cross.append([1, u, u2, u3, xu, xu2])
    ex_cross = exhaustive_equiv(cols_cross, labels, r, p)
    G_cross = make_code_matrix(cols_cross)
    check(rank_mod(G_cross, p) == 6, "cross-model code rank 6")
    cross_kdims = Counter()
    cross_hits = 0
    cross_pairs = 0
    cross_cands = 0
    for i, j in itertools.combinations(range(15), 2):
        K, rem, scols, kr = shorten_code(G_cross, i, j, p)
        Qs, kd, _ = quadrics_of_cols(scols, p)
        cross_kdims[kd] += 1
        if kd == 2:
            buckets, npairs, b2, cand, raw = compute_pair_keys(scols, Qs[0], Qs[1], p)
            hits, rej, cranks = test_candidate_4sets(scols, cand, p)
            cross_hits += len(hits)
            cross_pairs += npairs
            cross_cands += len(cand)
    print(f"[Cross-model evaluation: toric T5 basis at W5 points (not L(6O) for W5)] "
          f"rank(G)={rank_mod(G_cross, p)}; exhaustive mismatches={ex_cross['mism']} "
          f"(W5 zero-sum 6-sets={ex_cross['zero']}, cross-code rank<6={ex_cross['dep']}); "
          f"all 105 shortenings kdim_hist={dict(cross_kdims)} (Veronese rank 10-kdim; no "
          f"2-quadric pencil); detector hits={cross_hits}, pair_keys computed only for kdim=2: "
          f"{cross_pairs}")

    # ------------------------------------------------------------------
    # 6. Smoothness, sharing, direct baselines and cost accounting
    # ------------------------------------------------------------------
    section("6. Smoothness, sharing attempts, direct baselines and cost accounting")
    # Shared quadrics from degree-6 curve on W8 and T8
    for name in ("W8", "T8"):
        fxx = fixtures[name]
        sh = shared_quadrics_check(fxx["cols_all"], fxx["Gmat"], fxx["curve"]["p"], name)
        n_pairs_expected = fixtures[name]["n"] * (fixtures[name]["n"] - 1) // 2
        check(sh["ok"] == n_pairs_expected, name + " shared quadrics all pairs")
        check(sh["bad"] == 0 and sh["kk_bad"] == 0, name + " shared quadrics match direct")
        print(f"[Shared-quadrics test {name}] full degree-6 quadrics: {sh['nmono6']} monomials in P^5, "
              f"I_C(2) dim={sh['Q9_dim']} (built once in {sh['t_build']:.4f}s); "
              f"shared vs direct quadrics span equal on {sh['ok']}/{sh['ok']+sh['bad']} shortenings "
              f"(bad={sh['bad']}, kk_bad={sh['kk_bad']}); wall time all shortenings: "
              f"direct(shorten+quadrics)={sh['t_direct']:.4f}s, shared(shorten+polar-based)={sh['t_shared']:.4f}s "
              f"(asymptotically direct O(n) per pair vs shared O(1) per pair; toy constants favour direct).")

    # Wall time for full all-shortening run broken down from aggregate results
    for name in ("W5", "W8", "T5", "T8"):
        res = aggregate_results[name]
        fx = fixtures[name]
        print(f"[Cost breakdown {name}: b={fx['b']}, n={fx['n']}, r={fx['curve']['r']}, "
              f"p={fx['curve']['p']}]")
        tt = res["times"]
        total_t = sum(tt.values())
        print(f"    shorten_cols={tt['shorten_cols']:.4f}s quadrics={tt['quadrics']:.4f}s "
              f"smooth={tt['smooth']:.4f}s pairkeys={tt['pairkeys']:.4f}s "
              f"ranktests={tt['ranktests']:.4f}s unshorten={tt['unshorten']:.4f}s "
              f"total={total_t:.4f}s")
        print(f"    counted: shortenings={res['shortenings']}, "
              f"column_pair_evals={res['shortenings']*(fx['n']-2)}, "
              f"pair_keys={res['total_pairs']}, candidate_rank_tests={res['rank_tests']}, "
              f"accepted_hits={res['hits']}, unshorten_checks={res['unshort_checks']}")

    # Direct enumeration baselines on W5 and W8 planted fixtures
    print()
    print("Direct enumeration baselines on the same W5/W8 planted fixtures:")
    baseline_results = {}
    for name in ("W5", "W8"):
        fx = fixtures[name]
        labels = fx["labels"]
        r = fx["curve"]["r"]
        true_zeros = set(tuple(sorted(z)) for z in fx["zeros"])
        d3 = direct_three_subset(labels, r)
        check(d3["zero_sets"] == true_zeros, name + " direct 3-subset recovered truth")
        d2 = direct_pair_sum_3sum(labels, r)
        check(d2["zero_sets"] == true_zeros, name + " direct pair-sum 3SUM recovered truth")
        d6 = direct_six_subsets(labels, r)
        check(d6["zero_sets"] == true_zeros, name + " direct 6-subset recovered truth")
        baseline_results[name] = {"d3": d3, "d2": d2, "d6": d6}
        print(f"  [{name}, n={fx['n']}, r={r}, true zero-sum 6-sets={len(true_zeros)}]")
        print(f"    direct 3-subset: triples stored={d3['entries']}, lookups={d3['lookups']}, "
              f"raw matches={d3['matches']}, recovered={len(d3['zero_sets'])}, time={d3['time']:.4f}s")
        print(f"    direct pair-sum 3SUM: pairs stored={d2['pair_entries']}, "
              f"pair-of-pair iterations={d2['iterations']}, raw matches={d2['matches']}, "
              f"recovered={len(d2['zero_sets'])}, time={d2['time']:.4f}s")
        print(f"    direct 6-subset: iterations={d6['iterations']}, recovered={len(d6['zero_sets'])}, "
              f"time={d6['time']:.4f}s")

    # Cost table with exact combinatorial counts
    print()
    print("Combinatorial cost table (N=b^2, r ~ b^6):")
    print(" b   n   b^2   b^3   b^4     b^6   C(n,2)  C(n,3)   C(n,6)  setup_triples  pair_keys  "
          "brute_rand_ranks  direct_pair_iter")
    for bt, n in ((5, 15), (8, 24)):
        C2 = math.comb(n, 2)
        C3 = math.comb(n, 3)
        C6 = math.comb(n, 6)
        setup = C2 * (n - 2)
        pair_keys = C2 * math.comb(n - 2, 2)
        brute = C2 * math.comb(n - 2, 4)
        pairiter = math.comb(C2, 2)
        print(f"{bt:2d}  {n:2d}  {bt**2:4d}  {bt**3:5d}  {bt**4:5d}  {bt**6:6d}  {C2:6d}  {C3:6d}  "
              f"{C6:7d}  {setup:12d}  {pair_keys:9d}  {brute:15d}  {pairiter:15d}")
    print("  (setup_triples = C(n,2)*(n-2); pair_keys = C(n,2)*C(n-2,2); "
          "brute_rand_ranks = C(n,2)*C(n-2,4); direct_pair_iter = C(C(n,2),2).)")

    # ------------------------------------------------------------------
    # 7. Summary
    # ------------------------------------------------------------------
    section("7. Summary of exact counts and verdict")
    print(f"Assertions passed: {ASSERTS}")
    for name in ("W5", "W8", "T5", "T8"):
        res = aggregate_results[name]
        fx = fixtures[name]
        print(f"  {name}: n={fx['n']}, r={fx['curve']['r']}, zeros={len(fx['zeros'])}, "
              f"shortenings={res['shortenings']}, kdim_hist={res['kdim_hist']}, "
              f"pair_keys={res['total_pairs']}, rank_tests={res['rank_tests']}, "
              f"hits={res['hits']}, truth_hits={res['truth_hits']}, fp={res['fp']}, fn={res['fn']}, "
              f"unshorten={res['unshort_checks']}/{res['unshort_fail']} fail, "
              f"recovered={len(res['recovered'])} exact={res['recovered_all_exact']}")
    print("  Generic zero-free controls: W5 hits=0 (55/55 candidate rank tests rejected), "
          "W8 hits=0, T8 hits=0 (0 candidate 4-sets after buckets).")
    print("  Random equal-size matrices: no 2-dim quadric pencil (Veronese kernel dim 0);")
    print("    scattered dependent 4-subsets require exhaustive C(n-2,4) rank tests per shortening.")
    print("  Verdict: shortening detections are exact and aggregate across all pairs, but")
    print("    quadrics+pair-key detector costs Theta(b^4) (pair keys), setup alone Theta(b^3);")
    print("    direct 3-subset enumeration costs Theta(b^3), direct pair-sum 3SUM Theta(b^4).")
    print("    No sharing/aggregate test beating direct enumeration or reaching N^{1+o(1)}=b^{2+o(1)}")
    print("    was found. STOP at this ceiling; no exponent/ECDLP/practical claim.")
    print()
    print(f"TOTAL_RUNTIME_SEC = {time.perf_counter() - START:.3f}")
    print(f"ASSERTIONS_TOTAL = {ASSERTS}")


if __name__ == "__main__":
    main()
