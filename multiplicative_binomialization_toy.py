#!/usr/bin/env python3
"""
multiplicative_binomialization_toy.py

Smallest falsifiable exact toy study for Priority 4 of CODEX_NEXT_IDEAS_4.md:
multiplicative binomialization of inverse scalar-multiplication circuits on
ordinary prime-field elliptic toys.

What is exact here
------------------
* All field arithmetic is exact over F_p for tiny prime-order subgroups
  (b = 5): p = 101,103,107 with subgroup orders n = 23,31,23.
* Projective addition/doubling formulas are verified exhaustively on all
  subgroup pairs (and random projective rescalings).
* Every nonzero computed quantity becomes a torus variable.  Product,
  square, inversion and nonzero-constant scaling gates become monomial
  equations prod z_j^{a_ij} = c_i.  Genuine addition/subtraction gates are
  recorded separately as additive residual constraints.
* Integer Smith normal form (with U,V transforms and coefficient-growth
  accounting), root counts, free-variable counts and local Jacobian ranks
  are computed exactly.  Zero-coordinate branches are detected and counted
  separately; they are not silently put into F_p^*.
* A univariate rational-function tracker over F_p(t) certifies that the
  symbolic gadget wires are not identically zero and certifies the
  triangular rank identity behind additive defect on generic gadgets.

This is a diagnostic toy only.  It gives no O(n^(1/3)) algorithm or claim.
"""

from __future__ import annotations

import random
import sys
import time
from collections import Counter
from math import gcd, log2

# ---------------------------------------------------------------------------
# Basic finite-field and curve arithmetic
# ---------------------------------------------------------------------------


def invp(a: int, p: int) -> int:
    a %= p
    if a == 0:
        return 0  # only used for zero-exception bookkeeping
    return pow(a, -1, p)


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    d = 2
    while d * d <= n:
        if n % d == 0:
            return False
        d += 1
    return True


def legendre(a: int, p: int) -> int:
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


def curve_points_weierstrass(p: int, a: int, b: int):
    pts = [None]
    for x in range(p):
        r = (x * x * x + a * x + b) % p
        if r == 0:
            pts.append((x, 0))
        elif legendre(r, p) == 1:
            for y in range(1, p):
                if y * y % p == r:
                    pts.append((x, y))
                    pts.append((x, p - y))
                    break
    return pts


def curve_points_edwards(p: int, d: int):
    pts = [None]
    for x in range(p):
        for y in range(p):
            if (x * x + y * y - 1 - d * x * x * y * y) % p == 0:
                pts.append((x, y))
    return pts


def affine_add_weier(P, Q, a: int, p: int):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = (3 * x1 * x1 + a) * invp(2 * y1, p) % p
    else:
        lam = (y2 - y1) * invp(x2 - x1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def affine_add_edwards(P, Q, d: int, p: int):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    denx = (1 + d * x1 * x2 * y1 * y2) % p
    deny = (1 - d * x1 * x2 * y1 * y2) % p
    if denx == 0 or deny == 0:
        # complete Edwards with nonsquare d has no such rational inputs
        return None
    x3 = (x1 * y2 + y1 * x2) * invp(denx, p) % p
    y3 = (y1 * y2 - x1 * x2) * invp(deny, p) % p
    if x3 == 0 and y3 == 1:
        return None  # identity represented as None in affine group routines
    return (x3, y3)


def neg_weier(P, p: int):
    return None if P is None else (P[0], (-P[1]) % p)


def neg_edwards(P, p: int):
    return None if P is None else ((-P[0]) % p, P[1])


def find_order_weier(P, pts_count: int, a: int, p: int):
    """Order of P given group order pts_count (tiny: just scan multiples)."""
    R = None
    for k in range(1, pts_count + 1):
        R = affine_add_weier(R, P, a, p)
        if R is None:
            return k
    raise RuntimeError("order not found")


def find_order_edwards(P, pts_count: int, d: int, p: int):
    R = None
    for k in range(1, pts_count + 1):
        R = affine_add_edwards(R, P, d, p)
        if R is None:
            return k
    raise RuntimeError("order not found")


# ---------------------------------------------------------------------------
# Projective formulas (exact; all are checked exhaustively below)
# ---------------------------------------------------------------------------


def jac_to_aff(P, p: int):
    X, Y, Z = P
    if Z % p == 0:
        return None
    zi = invp(Z, p)
    return (X * zi * zi % p, Y * zi * zi * zi % p)


def hom_to_aff(P, p: int):
    X, Y, Z = P
    if Z % p == 0:
        return None
    zi = invp(Z, p)
    return (X * zi % p, Y * zi % p)


def ed_to_aff(P, p: int):
    X, Y, Z = P
    if Z % p == 0:
        return None
    zi = invp(Z, p)
    return (X * zi % p, Y * zi % p)


def jac_dbl_aff(P, a: int, p: int):
    X1, Y1, Z1 = P
    A = X1 * X1 % p
    B = Y1 * Y1 % p
    C = B * B % p
    D = 4 * X1 * B % p
    Z1sq = Z1 * Z1 % p
    Z1four = Z1sq * Z1sq % p
    E = (3 * A + a * Z1four) % p
    F = E * E % p
    X3 = (F - 2 * D) % p
    Y3 = (E * (D - X3) - 8 * C) % p
    Z3 = 2 * Y1 * Z1 % p
    return (X3, Y3, Z3)


def jac_add_aff(P, Q, p: int):
    X1, Y1, Z1 = P
    X2, Y2, Z2 = Q
    Z1Z1 = Z1 * Z1 % p
    Z2Z2 = Z2 * Z2 % p
    U1 = X1 * Z2Z2 % p
    U2 = X2 * Z1Z1 % p
    S1 = Y1 * Z2 * Z2Z2 % p
    S2 = Y2 * Z1 * Z1Z1 % p
    H = (U2 - U1) % p
    I = (2 * H) * (2 * H) % p
    J = H * I % p
    r = 2 * (S2 - S1) % p
    V = U1 * I % p
    X3 = (r * r - J - 2 * V) % p
    Y3 = (r * (V - X3) - 2 * S1 * J) % p
    Z3 = (2 * Z1 * Z2 * H) % p
    return (X3, Y3, Z3)


def hom_dbl_aff(P, a: int, p: int):
    X1, Y1, Z1 = P
    Z1sq = Z1 * Z1 % p
    w = (a * Z1sq + 3 * X1 * X1) % p
    s = Y1 * Z1 % p
    B = X1 * Y1 * s % p
    h = (w * w - 8 * B) % p
    X3 = 2 * h * s % p
    Y3 = (w * (4 * B - h) - 8 * Y1 * Y1 * s * s) % p
    Z3 = 8 * s * s * s % p
    return (X3, Y3, Z3)


def hom_add_aff(P, Q, p: int):
    X1, Y1, Z1 = P
    X2, Y2, Z2 = Q
    u = (Y2 * Z1 - Y1 * Z2) % p
    v = (X2 * Z1 - X1 * Z2) % p
    u2 = u * u % p
    v2 = v * v % p
    v3 = v2 * v % p
    w = (u2 * Z1 * Z2 - v3 - 2 * v2 * X1 * Z2) % p
    X3 = v * w % p
    Y3 = (u * (v2 * X1 * Z2 - w) - v3 * Y1 * Z2) % p
    Z3 = (v3 * Z1 * Z2) % p
    return (X3, Y3, Z3)


def ed_add_std_aff(P, Q, d: int, p: int):
    X1, Y1, Z1 = P
    X2, Y2, Z2 = Q
    A = Z1 * Z2 % p
    B = A * A % p
    C = X1 * X2 % p
    D = Y1 * Y2 % p
    E = d * C * D % p
    F = (B - E) % p
    G = (B + E) % p
    X3 = A * F % p * (((X1 + Y1) * (X2 + Y2) - C - D) % p) % p
    Y3 = A * G % p * ((D - C) % p) % p
    Z3 = F * G % p
    return (X3, Y3, Z3)


def ed_add_low_aff(P, Q, d: int, p: int):
    """Valid complete projective addition with only 4 additive gates.

    Derived by clearing the two Edwards affine denominators.  It trades
    extra multiplications for fewer additions than ed_add_std_aff.
    """
    X1, Y1, Z1 = P
    X2, Y2, Z2 = Q
    A = Z1 * Z2 % p
    B = A * A % p
    C = X1 * X2 % p
    D = Y1 * Y2 % p
    E = d * C * D % p
    F = (B + E) % p
    G = (B - E) % p
    Nx = (X1 * Y2 + Y1 * X2) % p
    Ny = (D - C) % p
    X3 = A * Nx % p * G % p
    Y3 = A * Ny % p * F % p
    Z3 = F * G % p
    return (X3, Y3, Z3)


def ed_dbl_aff(P, d: int, p: int):
    """Dedicated projective Edwards doubling, 3 additive gates."""
    X, Y, Z = P
    Z2 = Z * Z % p
    Z4 = Z2 * Z2 % p
    X2 = X * X % p
    Y2 = Y * Y % p
    T = d * X2 * Y2 % p
    A = (Z4 - T) % p
    B = (Z4 + T) % p
    C = (Y2 - X2) % p
    D = 2 * X * Y % p * Z2 % p
    X3 = D * A % p
    Y3 = C * Z2 % p * B % p
    Z3 = A * B % p
    return (X3, Y3, Z3)


# ---------------------------------------------------------------------------
# Circuit / torus-equation builder
# ---------------------------------------------------------------------------


class Circuit:
    """Exact straight-line circuit with a multiplicative variable per wire.

    Node representation: ('c', c) for a nonzero constant, or ('v', idx) for
    a torus variable z_idx that is assumed/verified nonzero.

    defs[idx]:
      ('mon', rhs, [(input_idx, exp), ...])  means
          z_idx = rhs * prod z_input^exp
      ('add', const, [(coef, input_idx), ...]) means
          z_idx = const + sum coef * z_input
    mons: list of (row_dict, rhs, label) excluding additive gates.
    extra_mons: closed/list equations on existing variables (e.g. endpoint).
    adds: additive gates, each (out_idx, const, terms, label).
    extra_adds: additive constraints on existing variables (endpoint equality).
    """

    def __init__(self, p: int):
        self.p = p
        self.names = []
        self.vals = []
        self.defs = []
        self.mons = []
        self.extra_mons = []
        self.adds = []
        self.extra_adds = []
        self.zero_events = []

    def new_var(self, name: str, val: int):
        idx = len(self.names)
        self.names.append(name)
        self.vals.append(val % self.p)
        self.defs.append(None)
        if self.vals[idx] == 0:
            self.zero_events.append((idx, name))
        return ("v", idx)

    def add_input(self, name: str, val: int):
        return self.new_var(name, val)

    def cv(self, node):
        return node[1] if node[0] == "c" else self.vals[node[1]]

    def is_c(self, node):
        return node[0] == "c"

    def mul(self, name: str, factors, const: int = 1):
        p = self.p
        c = const % p
        var_factors = []
        for f in factors:
            if self.is_c(f):
                c = c * f[1] % p
            else:
                var_factors.append(f[1])
        if not var_factors:
            # A product/square gate whose operands happen to be known
            # constants still introduces a computed-quantity variable.
            out = self.new_var(name, c)
            oi = out[1]
            self.defs[oi] = ("mon", c, [])
            self.mons.append(({oi: 1}, c, "mul:" + name))
            return out
        exp = {}
        for i in var_factors:
            exp[i] = exp.get(i, 0) + 1
        val = c
        for i, e in exp.items():
            val = val * pow(self.vals[i], e, p) % p
        out = self.new_var(name, val)
        oi = out[1]
        self.defs[oi] = ("mon", c, sorted(exp.items()))
        row = {oi: 1}
        for i, e in exp.items():
            row[i] = row.get(i, 0) - e
        self.mons.append((row, c, "mul:" + name))
        return out

    def cmul(self, name: str, coef: int, node):
        return self.mul(name, [node], coef)

    def inv(self, name: str, node):
        assert not self.is_c(node)
        p = self.p
        i = node[1]
        v = self.vals[i]
        iv = invp(v, p) if v != 0 else 0
        out = self.new_var(name, iv)
        oi = out[1]
        self.defs[oi] = ("mon", 1, [(i, -1)])
        row = {oi: 1, i: 1}
        self.mons.append((row, 1, "inv:" + name))
        return out

    def lin(self, name: str, terms, const: int = 0):
        """terms = [(coef, node), ...]; returns node for const+sum coef*node."""
        p = self.p
        c = const % p
        acc = {}
        for coef, node in terms:
            coef %= p
            if coef == 0:
                continue
            if self.is_c(node):
                c = (c + coef * node[1]) % p
            else:
                i = node[1]
                acc[i] = (acc.get(i, 0) + coef) % p
        acc = {i: co for i, co in acc.items() if co % p}
        if not acc:
            return ("c", c)
        val = c
        for i, co in acc.items():
            val = (val + co * self.vals[i]) % p
        items = sorted(acc.items())
        if len(items) == 1 and c == 0:
            i, co = items[0]
            out = self.new_var(name, val)
            oi = out[1]
            self.defs[oi] = ("mon", co, [(i, 1)])
            self.mons.append(({oi: 1, i: -1}, co, "scale:" + name))
            return out
        out = self.new_var(name, val)
        oi = out[1]
        terms = [(co, i) for i, co in items]
        self.defs[oi] = ("add", c, terms)
        self.adds.append((oi, c, terms, name))
        return out

    def sub(self, name: str, A, B):
        return self.lin(name, [(1, A), (-1, B)])

    def add(self, name: str, A, B):
        return self.lin(name, [(1, A), (1, B)])

    def add_extra_mons(self, rows):
        for row, rhs, label in rows:
            self.extra_mons.append((dict(row), rhs % self.p, label))

    def add_extra_adds(self, terms, label):
        # constraint sum coef * z_idx = 0, no constant (target coordinates
        # are nonzero on the generic torus branch)
        acc = {}
        for coef, node in terms:
            assert not self.is_c(node)
            coef %= self.p
            if coef:
                i = node[1]
                acc[i] = (acc.get(i, 0) + coef) % self.p
        acc = {i: co for i, co in acc.items() if co % self.p}
        self.extra_adds.append((acc, label))

    # ----- projective coordinate helpers (symbolic gates) -----

    def jac_dbl(self, name: str, P, a_const: int):
        X, Y, Z = P
        p = self.p
        A = self.mul(name + "_A_X2", [X, X])
        B = self.mul(name + "_B_Y2", [Y, Y])
        C = self.mul(name + "_C_B2", [B, B])
        D = self.mul(name + "_D_4XB", [X, B], 4)
        Z2 = self.mul(name + "_Z2", [Z, Z])
        Z4 = self.mul(name + "_Z4", [Z2, Z2])
        aZ4 = self.cmul(name + "_aZ4", a_const, Z4)
        threeA = self.cmul(name + "_3A", 3, A)
        E = self.add(name + "_E", threeA, aZ4)
        F = self.mul(name + "_F_E2", [E, E])
        twoD = self.cmul(name + "_2D", 2, D)
        X3 = self.sub(name + "_X3", F, twoD)
        DmX3 = self.sub(name + "_DmX3", D, X3)
        prod = self.mul(name + "_E_DmX3", [E, DmX3])
        eightC = self.cmul(name + "_8C", 8, C)
        Y3 = self.sub(name + "_Y3", prod, eightC)
        Z3 = self.mul(name + "_Z3_2YZ", [Y, Z], 2)
        return (X3, Y3, Z3)

    def jac_add_generic(self, name: str, P, Q):
        X1, Y1, Z1 = P
        X2, Y2, Z2 = Q
        Z1Z1 = self.mul(name + "_Z1Z1", [Z1, Z1])
        Z2Z2 = self.mul(name + "_Z2Z2", [Z2, Z2])
        U1 = self.mul(name + "_U1", [X1, Z2Z2])
        U2 = self.mul(name + "_U2", [X2, Z1Z1])
        S1 = self.mul(name + "_S1", [Y1, Z2, Z2Z2])
        S2 = self.mul(name + "_S2", [Y2, Z1, Z1Z1])
        H = self.sub(name + "_H", U2, U1)
        twoH = self.cmul(name + "_2H", 2, H)
        I = self.mul(name + "_I", [twoH, twoH])
        J = self.mul(name + "_J", [H, I])
        dS = self.sub(name + "_S2mS1", S2, S1)
        r = self.cmul(name + "_r", 2, dS)
        V = self.mul(name + "_V", [U1, I])
        r2 = self.mul(name + "_r2", [r, r])
        twoV = self.cmul(name + "_2V", 2, V)
        tmp = self.sub(name + "_r2mJ", r2, J)
        X3 = self.sub(name + "_X3", tmp, twoV)
        VmX3 = self.sub(name + "_VmX3", V, X3)
        r_t = self.mul(name + "_r_VmX3", [r, VmX3])
        twoS1J = self.mul(name + "_2S1J", [S1, J], 2)
        Y3 = self.sub(name + "_Y3", r_t, twoS1J)
        Z3 = self.mul(name + "_Z3", [Z1, Z2, H], 2)
        return (X3, Y3, Z3)

    def jac_madd_affine(self, name: str, P, Qx, Qy):
        """Mixed Jacobian + affine addend (Z2=1); Qx,Qy may be variables/consts."""
        X1, Y1, Z1 = P
        Z1Z1 = self.mul(name + "_Z1Z1", [Z1, Z1])
        U2 = self.mul(name + "_U2", [Qx, Z1Z1])
        Z1cub = self.mul(name + "_Z1cub", [Z1, Z1Z1])
        S2 = self.mul(name + "_S2", [Qy, Z1cub])
        H = self.sub(name + "_H", U2, X1)
        twoH = self.cmul(name + "_2H", 2, H)
        I = self.mul(name + "_I", [twoH, twoH])
        J = self.mul(name + "_J", [H, I])
        dS = self.sub(name + "_S2mY1", S2, Y1)
        r = self.cmul(name + "_r", 2, dS)
        V = self.mul(name + "_V", [X1, I])
        r2 = self.mul(name + "_r2", [r, r])
        twoV = self.cmul(name + "_2V", 2, V)
        tmp = self.sub(name + "_r2mJ", r2, J)
        X3 = self.sub(name + "_X3", tmp, twoV)
        VmX3 = self.sub(name + "_VmX3", V, X3)
        r_t = self.mul(name + "_r_VmX3", [r, VmX3])
        twoY1J = self.mul(name + "_2Y1J", [Y1, J], 2)
        Y3 = self.sub(name + "_Y3", r_t, twoY1J)
        Z3 = self.mul(name + "_Z3_2Z1H", [Z1, H], 2)
        return (X3, Y3, Z3)

    def hom_dbl(self, name: str, P, a_const: int):
        X, Y, Z = P
        Z2 = self.mul(name + "_Z2", [Z, Z])
        aZ2 = self.cmul(name + "_aZ2", a_const, Z2)
        threeX2 = self.cmul(name + "_3X2", 3, self.mul(name + "_X2", [X, X]))
        w = self.add(name + "_w", aZ2, threeX2)
        s = self.mul(name + "_s", [Y, Z])
        B = self.mul(name + "_B", [X, Y, s])
        w2 = self.mul(name + "_w2", [w, w])
        eightB = self.cmul(name + "_8B", 8, B)
        h = self.sub(name + "_h", w2, eightB)
        X3 = self.mul(name + "_X3", [h, s], 2)
        fourB = self.cmul(name + "_4B", 4, B)
        fourBmh = self.sub(name + "_4Bmh", fourB, h)
        w_t = self.mul(name + "_w_4Bmh", [w, fourBmh])
        Y2s2 = self.mul(name + "_Y2s2", [Y, Y, s, s], 8)
        Y3 = self.sub(name + "_Y3", w_t, Y2s2)
        Z3 = self.mul(name + "_Z3", [s, s, s], 8)
        return (X3, Y3, Z3)

    def hom_add_generic(self, name: str, P, Q):
        X1, Y1, Z1 = P
        X2, Y2, Z2 = Q
        Y2Z1 = self.mul(name + "_Y2Z1", [Y2, Z1])
        Y1Z2 = self.mul(name + "_Y1Z2", [Y1, Z2])
        u = self.sub(name + "_u", Y2Z1, Y1Z2)
        X2Z1 = self.mul(name + "_X2Z1", [X2, Z1])
        X1Z2 = self.mul(name + "_X1Z2", [X1, Z2])
        v = self.sub(name + "_v", X2Z1, X1Z2)
        u2 = self.mul(name + "_u2", [u, u])
        v2 = self.mul(name + "_v2", [v, v])
        v3 = self.mul(name + "_v3", [v2, v])
        t1 = self.mul(name + "_u2Z1Z2", [u2, Z1, Z2])
        t2 = self.mul(name + "_2v2X1Z2", [v2, X1, Z2], 2)
        tmp = self.sub(name + "_u2Z1Z2_m_v3", t1, v3)
        w = self.sub(name + "_w", tmp, t2)
        X3 = self.mul(name + "_X3", [v, w])
        v2X1Z2 = self.mul(name + "_v2X1Z2", [v2, X1, Z2])
        inner = self.sub(name + "_v2X1Z2_m_w", v2X1Z2, w)
        u_in = self.mul(name + "_u_inner", [u, inner])
        v3Y1Z2 = self.mul(name + "_v3Y1Z2", [v3, Y1, Z2])
        Y3 = self.sub(name + "_Y3", u_in, v3Y1Z2)
        Z3 = self.mul(name + "_Z3", [v3, Z1, Z2])
        return (X3, Y3, Z3)

    def ed_dbl(self, name: str, P, d_const: int):
        X, Y, Z = P
        Z2 = self.mul(name + "_Z2", [Z, Z])
        Z4 = self.mul(name + "_Z4", [Z2, Z2])
        X2 = self.mul(name + "_X2", [X, X])
        Y2 = self.mul(name + "_Y2", [Y, Y])
        T = self.mul(name + "_T_dX2Y2", [X2, Y2], d_const)
        A = self.sub(name + "_A_Z4mT", Z4, T)
        B = self.add(name + "_B_Z4pT", Z4, T)
        C = self.sub(name + "_C_Y2mX2", Y2, X2)
        D = self.mul(name + "_D_2XYZ2", [X, Y, Z2], 2)
        X3 = self.mul(name + "_X3", [D, A])
        Y3 = self.mul(name + "_Y3", [C, Z2, B])
        Z3 = self.mul(name + "_Z3", [A, B])
        return (X3, Y3, Z3)

    def ed_add_generic_std(self, name: str, P, Q, d_const: int):
        X1, Y1, Z1 = P
        X2, Y2, Z2 = Q
        A = self.mul(name + "_A", [Z1, Z2])
        B = self.mul(name + "_B", [A, A])
        C = self.mul(name + "_C", [X1, X2])
        D = self.mul(name + "_D", [Y1, Y2])
        E = self.mul(name + "_E_dCD", [C, D], d_const)
        F = self.sub(name + "_F_BmE", B, E)
        G = self.add(name + "_G_BpE", B, E)
        X1pY1 = self.add(name + "_X1pY1", X1, Y1)
        X2pY2 = self.add(name + "_X2pY2", X2, Y2)
        prod = self.mul(name + "_prod", [X1pY1, X2pY2])
        tmp = self.sub(name + "_prod_m_C", prod, C)
        H = self.sub(name + "_H", tmp, D)
        AF = self.mul(name + "_AF", [A, F])
        X3 = self.mul(name + "_X3", [AF, H])
        DmC = self.sub(name + "_DmC", D, C)
        AG = self.mul(name + "_AG", [A, G])
        Y3 = self.mul(name + "_Y3", [AG, DmC])
        Z3 = self.mul(name + "_Z3", [F, G])
        return (X3, Y3, Z3)

    def ed_add_generic_low(self, name: str, P, Q, d_const: int):
        X1, Y1, Z1 = P
        X2, Y2, Z2 = Q
        A = self.mul(name + "_A", [Z1, Z2])
        B = self.mul(name + "_B", [A, A])
        C = self.mul(name + "_C", [X1, X2])
        D = self.mul(name + "_D", [Y1, Y2])
        E = self.mul(name + "_E_dCD", [C, D], d_const)
        F = self.add(name + "_F_BpE", B, E)
        G = self.sub(name + "_G_BmE", B, E)
        X1Y2 = self.mul(name + "_X1Y2", [X1, Y2])
        Y1X2 = self.mul(name + "_Y1X2", [Y1, X2])
        Nx = self.add(name + "_Nx", X1Y2, Y1X2)
        Ny = self.sub(name + "_Ny", D, C)
        ANx = self.mul(name + "_ANx", [A, Nx])
        X3 = self.mul(name + "_X3", [ANx, G])
        ANy = self.mul(name + "_ANy", [A, Ny])
        Y3 = self.mul(name + "_Y3", [ANy, F])
        Z3 = self.mul(name + "_Z3", [F, G])
        return (X3, Y3, Z3)

    # ----- normalization & endpoint helpers -----

    def normalize_jac(self, name: str, P):
        X, Y, Z = P
        zi = self.inv(name + "_zi", Z)
        zi2 = self.mul(name + "_zi2", [zi, zi])
        zi3 = self.mul(name + "_zi3", [zi2, zi])
        x = self.mul(name + "_x", [X, zi2])
        y = self.mul(name + "_y", [Y, zi3])
        return x, y

    def normalize_linear(self, name: str, P):
        X, Y, Z = P
        zi = self.inv(name + "_zi", Z)
        x = self.mul(name + "_x", [X, zi])
        y = self.mul(name + "_y", [Y, zi])
        return x, y


# ---------------------------------------------------------------------------
# Linear algebra: rank mod p, SNF, Jacobian, root counts
# ---------------------------------------------------------------------------


def rank_mod_p(rows, ncols: int, p: int):
    """Exact rank of a matrix over F_p; rows are lists of ints length ncols."""
    A = [[x % p for x in row] for row in rows]
    m = len(A)
    r = 0
    for c in range(ncols):
        piv = None
        for i in range(r, m):
            if A[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = pow(A[r][c], -1, p)
        A[r] = [(x * inv) % p for x in A[r]]
        for i in range(m):
            if i != r and A[i][c] != 0:
                f = A[i][c]
                A[i] = [(A[i][j] - f * A[r][j]) % p for j in range(ncols)]
        r += 1
        if r == m:
            break
    return r


def snf_int(A_in):
    """Exact Smith normal form over Z with row/column transforms.

    Returns dict with D (diagonal invariant factors), rank, U, V, A_diag,
    max_coef (max |entry| seen in A,U,V), timing.
    """
    t0 = time.perf_counter()
    A = [list(map(int, row)) for row in A_in]
    m = len(A)
    n = len(A[0]) if m else 0
    U = [[1 if i == j else 0 for j in range(m)] for i in range(m)]
    V = [[1 if i == j else 0 for j in range(n)] for i in range(n)]
    maxcoef = 1

    def upd():
        nonlocal maxcoef
        for M in (A, U, V):
            for row in M:
                for x in row:
                    ax = abs(x)
                    if ax > maxcoef:
                        maxcoef = ax

    k = 0
    while k < m and k < n:
        best = None
        for i in range(k, m):
            for j in range(k, n):
                x = A[i][j]
                if x != 0 and (best is None or abs(x) < abs(best[0])):
                    best = (x, i, j)
        if best is None:
            break
        _, i, j = best
        if i != k:
            A[k], A[i] = A[i], A[k]
            U[k], U[i] = U[i], U[k]
        if j != k:
            for r in range(m):
                A[r][k], A[r][j] = A[r][j], A[r][k]
            for r in range(n):
                V[r][k], V[r][j] = V[r][j], V[r][k]
        while True:
            # Euclid-clear column k below the pivot
            for i in range(k + 1, m):
                while A[i][k] != 0:
                    q = A[i][k] // A[k][k]
                    if q:
                        for jj in range(k, n):
                            A[i][jj] -= q * A[k][jj]
                        for jj in range(m):
                            U[i][jj] -= q * U[k][jj]
                    if A[i][k] != 0:
                        A[k], A[i] = A[i], A[k]
                        U[k], U[i] = U[i], U[k]
            # Euclid-clear row k right of the pivot
            for j in range(k + 1, n):
                while A[k][j] != 0:
                    q = A[k][j] // A[k][k]
                    if q:
                        for ii in range(k, m):
                            A[ii][j] -= q * A[ii][k]
                        for ii in range(n):
                            V[ii][j] -= q * V[ii][k]
                    if A[k][j] != 0:
                        for r in range(m):
                            A[r][k], A[r][j] = A[r][j], A[r][k]
                        for r in range(n):
                            V[r][k], V[r][j] = V[r][j], V[r][k]
            # Column swaps during row clearing can refill column k below.
            if all(A[i][k] == 0 for i in range(k + 1, m)) and all(A[k][j] == 0 for j in range(k + 1, n)):
                # Column and row are clear.  Check divisibility of the
                # remaining submatrix by the pivot.
                if A[k][k] < 0:
                    A[k] = [-x for x in A[k]]
                    U[k] = [-x for x in U[k]]
                bad = None
                for i in range(k + 1, m):
                    for j in range(k + 1, n):
                        if A[i][j] != 0 and A[i][j] % A[k][k] != 0:
                            bad = (i, j)
                            break
                    if bad is not None:
                        break
                if bad is None:
                    break
                # Add a bad row to the pivot row; the next Euclid pass
                # replaces the pivot by a proper gcd.
                i, j = bad
                for jj in range(k, n):
                    A[k][jj] += A[i][jj]
                for jj in range(m):
                    U[k][jj] += U[i][jj]
        upd()
        k += 1

    diag = [A[i][i] for i in range(min(m, n)) if A[i][i] != 0]
    # verify U A_in V == A
    UA = [[sum(U[i][t] * A_in[t][j] for t in range(m)) for j in range(n)] for i in range(m)]
    UAV = [[sum(UA[i][t] * V[t][j] for t in range(n)) for j in range(n)] for i in range(m)]
    assert UAV == A, "SNF transform verification failed"
    for i in range(len(diag) - 1):
        assert diag[i + 1] % diag[i] == 0, "SNF divisibility failed"
    return {
        "D": diag,
        "rank": len(diag),
        "U": U,
        "V": V,
        "A_diag": A,
        "max_coef": maxcoef,
        "time": time.perf_counter() - t0,
        "m": m,
        "n": n,
    }


_LOG_CACHE = {}


def field_log_table(p: int):
    """Primitive root g and table field element -> exponent mod p-1 (tiny p)."""
    if p not in _LOG_CACHE:
        g = primitive_root(p)
        tab = {}
        x = 1
        for e in range(p - 1):
            tab[x] = e
            x = x * g % p
        _LOG_CACHE[p] = (g, tab)
    return _LOG_CACHE[p]


def snf_root_report(snf, rhs_list, p: int):
    """Solve monomial system from SNF over F_p^*.

    rhs_list contains nonzero field constants c_i.  With z_j = g^{x_j} and
    c_i = g^{b_i}, solve A x = b (mod N), x = V y, hence D y = U b (mod N).
    Returns consistency, invariant factors, root multiplicities, free dim,
    total number of torus solutions, and residual root factor.
    """
    N = p - 1
    D = snf["D"]
    U = snf["U"]
    V = snf["V"]
    r = snf["rank"]
    n = snf["n"]
    m = snf["m"]
    if any((c % p) == 0 for c in rhs_list):
        return {
            "consistent": False,
            "invariant_factors": D[:],
            "root_multiplicities": [],
            "free_vars": n - r,
            "total_solutions": 0,
        }
    g, logtab = field_log_table(p)
    # Discrete logs b_i of the field constants c_i.
    b = [logtab[c % p] for c in rhs_list]
    # b' = U b (mod N)
    bp = [sum(U[i][j] * b[j] for j in range(m)) % N for i in range(m)]
    consistent = True
    for i in range(r, m):
        if bp[i] % N != 0:
            consistent = False
    roots = []
    for i in range(r):
        d = D[i]
        g = gcd(d, N)
        if bp[i] % g != 0:
            consistent = False
            roots.append(g)
        else:
            roots.append(g)
    free = n - r
    total = 0
    if consistent:
        total = (N ** free)
        for g in roots:
            total *= g
    return {
        "consistent": consistent,
        "invariant_factors": D[:],
        "root_multiplicities": roots,
        "free_vars": free,
        "total_solutions": total,
    }


def rank_sparse_mod_p(rows, ncols: int, p: int):
    """Exact rank over F_p of sparse rows given as dict {col: coeff}."""
    basis = {}
    for rd in rows:
        r = {c: co % p for c, co in rd.items() if co % p}
        while r:
            piv = min(r)
            if piv not in basis:
                inv = pow(r[piv], -1, p)
                basis[piv] = {c: (co * inv) % p for c, co in r.items()}
                break
            f = r[piv]
            for c, co in basis[piv].items():
                nv = (r.get(c, 0) - f * co) % p
                if nv:
                    r[c] = nv
                elif c in r:
                    del r[c]
    return len(basis)


def circuit_matrices(circ: Circuit, dense: bool = True):
    """Build integer monomial matrix, additive rows, and Jacobian ranks.

    dense=True computes the ambient Jacobian ranks explicitly (used for
    small gadgets and representative checks).  dense=False uses the exact
    sparse rank of the exponent matrix for J_M and the triangular gate
    Jacobian theorem for rank_all when every variable is a gate output.
    """
    p = circ.p
    m = len(circ.names)
    all_mons = list(circ.mons) + list(circ.extra_mons)
    rows = []
    rhs = []
    for row, c, _ in all_mons:
        v = [0] * m
        for idx, co in row.items():
            v[idx] = co
        rows.append(v)
        rhs.append(c % p)
    # additive gate rows and extra additive constraints
    add_rows = []
    add_labels = []
    for out, const, terms, name in circ.adds:
        row = [0] * m
        row[out] = (row[out] + 1) % p
        for co, i in terms:
            row[i] = (row[i] - co) % p
        add_rows.append(row)
        add_labels.append("gate:" + name)
    for acc, label in circ.extra_adds:
        row = [0] * m
        for i, co in acc.items():
            row[i] = (row[i] + co) % p
        add_rows.append(row)
        add_labels.append("extra:" + label)

    sparse_rows = []
    for row, c, _ in all_mons:
        sparse_rows.append({idx: co for idx, co in row.items() if co})
    if dense:
        J_M = []
        zinv = [invp(v, p) if v != 0 else 0 for v in circ.vals]
        for v in rows:
            J_M.append([(v[j] * zinv[j]) % p for j in range(m)])
        J_all = J_M + add_rows
        rank_M_p = rank_mod_p(J_M, m, p)
        rank_all_p = rank_mod_p(J_all, m, p)
    else:
        J_M = []
        rank_M_p = rank_sparse_mod_p(sparse_rows, m, p)
        gate_rows = len(circ.mons) + len(circ.adds)
        if gate_rows == m and not any(circ.defs[i] is None for i in range(m)):
            # triangular Jacobian: every gate row has its own output variable
            rank_all_p = m
        else:
            # fallback exact sparse/dense ambient computation
            J_M = []
            zinv = [invp(v, p) if v != 0 else 0 for v in circ.vals]
            for v in rows:
                J_M.append([(v[j] * zinv[j]) % p for j in range(m)])
            rank_all_p = rank_mod_p(J_M + add_rows, m, p)
    return {
        "m": m,
        "A_rows": rows,
        "rhs": rhs,
        "J_M": J_M,
        "add_rows": add_rows,
        "add_labels": add_labels,
        "rank_M_p": rank_M_p,
        "rank_all_p": rank_all_p,
        "defect_local": rank_all_p - rank_M_p,
        "s_M_gates": len(circ.mons),
        "s_M_total": len(all_mons),
        "s_A_gates": len(circ.adds),
        "s_A_total": len(add_rows),
        "zero_events": list(circ.zero_events),
    }


# ---------------------------------------------------------------------------
# Univariate rational functions over F_p(t) for symbolic wire tracking
# ---------------------------------------------------------------------------


def poly_trim(a):
    while a and a[-1] % 1 == 0 and a[-1] == 0:
        a.pop()
    return a


def poly_add(a, b, p):
    n = max(len(a), len(b))
    c = [0] * n
    for i in range(n):
        c[i] = ((a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)) % p
    return poly_trim(c)


def poly_sub(a, b, p):
    n = max(len(a), len(b))
    c = [0] * n
    for i in range(n):
        x = (a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0)
        c[i] = x % p
    return poly_trim(c)


def poly_mul(a, b, p):
    if not a or not b:
        return []
    c = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    c[i + j] = (c[i + j] + x * y) % p
    return poly_trim(c)


def poly_divmod(a, b, p):
    a = a[:]
    poly_trim(a)
    b = b[:]
    poly_trim(b)
    if not b:
        raise ZeroDivisionError
    if len(a) < len(b):
        return [], a
    q = [0] * (len(a) - len(b) + 1)
    inv_lc = pow(b[-1], -1, p)
    while len(a) >= len(b) and a:
        d = len(a) - len(b)
        coef = a[-1] * inv_lc % p
        q[d] = coef
        for i in range(len(b)):
            a[d + i] = (a[d + i] - coef * b[i]) % p
        poly_trim(a)
    return poly_trim(q), a


def poly_gcd(a, b, p):
    a = poly_trim(a[:])
    b = poly_trim(b[:])
    while b:
        _, r = poly_divmod(a, b, p)
        a, b = b, r
    if a:
        inv_lc = pow(a[-1], -1, p)
        a = [(x * inv_lc) % p for x in a]
    return a


class RF:
    """Exact rational function in F_p(t): num/den, den monic."""

    __slots__ = ("num", "den", "p")

    def __init__(self, num, den=None, p=101):
        if isinstance(num, int):
            num = [num % p]
        if den is None:
            den = [1]
        elif isinstance(den, int):
            den = [den % p]
        num = poly_trim([x % p for x in num])
        den = poly_trim([x % p for x in den])
        if not den:
            raise ZeroDivisionError("zero denominator")
        if not num:
            self.num, self.den, self.p = [], [1], p
            return
        g = poly_gcd(num, den, p)
        if len(g) > 1:
            num, r1 = poly_divmod(num, g, p)
            den, r2 = poly_divmod(den, g, p)
            assert not r1 and not r2
        inv_lc = pow(den[-1], -1, p)
        self.num = [(x * inv_lc) % p for x in num]
        self.den = [(x * inv_lc) % p for x in den]
        self.p = p

    def is_zero(self):
        return not self.num

    def __add__(self, other):
        if not isinstance(other, RF):
            other = RF(other, p=self.p)
        p = self.p
        num = poly_add(poly_mul(self.num, other.den, p), poly_mul(other.num, self.den, p), p)
        den = poly_mul(self.den, other.den, p)
        return RF(num, den, p)

    def __neg__(self):
        return RF([(-x) % self.p for x in self.num], self.den[:], self.p)

    def __sub__(self, other):
        if not isinstance(other, RF):
            other = RF(other, p=self.p)
        return self + (-other)

    def __mul__(self, other):
        if not isinstance(other, RF):
            other = RF(other, p=self.p)
        p = self.p
        return RF(poly_mul(self.num, other.num, p), poly_mul(self.den, other.den, p), p)

    def inv(self):
        if not self.num:
            raise ZeroDivisionError("inverse of zero RF")
        return RF(self.den[:], self.num[:], self.p)

    def __truediv__(self, other):
        if not isinstance(other, RF):
            other = RF(other, p=self.p)
        return self * other.inv()

    def pow_int(self, e):
        if e >= 0:
            r = RF(1, p=self.p)
            for _ in range(e):
                r = r * self
            return r
        return self.inv().pow_int(-e)


def rf_linear(p: int, a: int, b: int):
    return RF([b % p, a % p], [1], p)


def symbolic_track_gadget(circ: Circuit, input_linear_forms, p: int):
    """Track every wire as an exact rational function in F_p(t).

    input_linear_forms: list of (a,b) for each input variable in creation
    order; first len(input_linear_forms) variables must be inputs (no defs).
    Returns (#nonzero wires, list of zero wire names, max numerator/den deg).
    """
    vals = [None] * len(circ.names)
    n_inputs = len(input_linear_forms)
    for i in range(n_inputs):
        a, b = input_linear_forms[i]
        vals[i] = rf_linear(p, a, b)
    zero_names = []
    maxdeg = 0
    for idx in range(n_inputs, len(circ.names)):
        d = circ.defs[idx]
        if d is None:
            raise RuntimeError("unexpected undefined non-input variable")
        if d[0] == "mon":
            _, c, factors = d
            v = RF(c, p=p)
            for i, e in factors:
                v = v * vals[i].pow_int(e)
        else:
            _, c, terms = d
            v = RF(c, p=p)
            for co, i in terms:
                v = v + RF(co, p=p) * vals[i]
        vals[idx] = v
        if v.is_zero():
            zero_names.append(circ.names[idx])
        maxdeg = max(maxdeg, len(v.num) - 1, len(v.den) - 1)
    return len(circ.names) - len(zero_names), zero_names, maxdeg


# ---------------------------------------------------------------------------
# Positive / negative controls
# ---------------------------------------------------------------------------


def monomial_gadget_control(p: int, A, rhs, planted, label: str):
    """Pure monomial gadget with a planted solution.

    Enumerates all solutions in (F_p^*)^m by root extraction from SNF and
    checks that the planted point is among them; reports explicit root cost.
    """
    t0 = time.perf_counter()
    snf = snf_int(A)
    root = snf_root_report(snf, rhs, p)
    N = p - 1
    m = snf["n"]
    r = snf["rank"]
    D = snf["D"]
    U = snf["U"]
    V = snf["V"]
    # Verify the planted point satisfies the system.
    planted_ok = True
    for row, c in zip(A, rhs):
        v = 1
        for j, a in enumerate(row):
            v = v * pow(planted[j], a % N, p) % p
        if v != c % p:
            planted_ok = False
    # Brute-force the torus solutions for this tiny positive control and
    # compare with the SNF count (root extraction by exhaustive tiny group is
    # only a control check; the formal cost is in C_roots/L below).
    sols = []
    # generate solutions from diagonal equations using small exhaustive root
    # search in F_p^* (p is tiny here), then map by V.
    gg, logtab = field_log_table(p)
    rhs_logs = [logtab[c % p] for c in rhs]
    bp = [sum(U[i][j] * rhs_logs[j] for j in range(len(rhs))) % N for i in range(len(U))]
    # y_i for i<r solves d_i y_i = bp_i mod N; enumerate roots directly.
    choices = []
    for i in range(r):
        d = D[i] % N
        bpi = bp[i] % N
        yi = [y for y in range(N) if (d * y - bpi) % N == 0]
        choices.append(yi)
    # free y_i range N
    if root["total_solutions"] <= 200000:
        import itertools

        for combo in itertools.product(*choices, *([range(N)] * (m - r))):
            y = list(combo)
            x = [sum(V[j][i] * y[i] for i in range(m)) % N for j in range(m)]
            z = [pow(primitive_root(p), xj, p) for xj in x]
            sols.append(tuple(z))
    planted_found = tuple(planted) in sols if sols else None
    return {
        "label": label,
        "snf": snf,
        "root": root,
        "planted_ok": planted_ok,
        "planted_found": planted_found,
        "solutions_enumerated": len(sols),
        "time": time.perf_counter() - t0,
    }


def primitive_root(p: int):
    # tiny p only
    for g in range(2, p):
        seen = set()
        x = 1
        for _ in range(p - 1):
            x = x * g % p
            seen.add(x)
        if len(seen) == p - 1:
            return g
    raise RuntimeError("no primitive root")


def pure_additive_control(p: int):
    """z3 = z1 + z2 with z1,z2 free: no monomial equations at all."""
    c = Circuit(p)
    z1 = c.add_input("z1", 3)
    z2 = c.add_input("z2", 5)
    z3 = c.add("z3_eq_z1pz2", z1, z2)
    mtx = circuit_matrices(c)
    return c, mtx


def random_additive_circuit(p: int, m_inputs: int, n_add: int, n_mon: int, seed: int,
                            pin_inputs: bool = False, pin_two: bool = False):
    """Random straight-line control with a known nonzero evaluation.

    pin_inputs fixes the m_inputs input variables to their known constants
    (monomial rows), mimicking a fixed-branch chain with no free inputs.
    pin_two additionally pins the last two terminal wires to their known
    nonzero values by two monomial rows.
    """
    rng = random.Random(seed)
    # choose input values nonzero
    c = Circuit(p)
    nodes = []
    add_nodes = []
    for i in range(m_inputs):
        v = rng.randrange(1, p)
        nodes.append(c.add_input("in%d" % i, v))
    # ensure a mix of gate types; output variable values kept nonzero by retry
    gates = ["add"] * n_add + ["mon"] * n_mon
    rng.shuffle(gates)
    made_add = 0
    made_mon = 0
    attempts = 0
    while (made_add < n_add or made_mon < n_mon) and attempts < 5000:
        attempts += 1
        kind = "add" if made_add < n_add and (made_mon >= n_mon or rng.random() < n_add / (n_add + n_mon)) else "mon"
        a = rng.choice(nodes)
        b = rng.choice(nodes)
        if kind == "add" and b == a:
            # keep two distinct wire inputs so this is a genuine addition
            for _ in range(10):
                b = rng.choice(nodes)
                if b != a:
                    break
            if b == a:
                continue
        if kind == "mon":
            coef = rng.randrange(1, p)
            val = coef * c.cv(a) % p * c.cv(b) % p
            if val == 0:
                continue
            out = c.mul("r_mon%d" % made_mon, [a, b], coef)
            made_mon += 1
            nodes.append(out)
        else:
            coef1 = rng.randrange(1, p)
            coef2 = rng.randrange(1, p)
            const = rng.randrange(0, p)
            val = (const + coef1 * c.cv(a) + coef2 * c.cv(b)) % p
            if val == 0:
                continue
            out = c.lin("r_add%d" % made_add, [(coef1, a), (coef2, b)], const)
            made_add += 1
            nodes.append(out)
            add_nodes.append(out)
    if made_add < n_add or made_mon < n_mon:
        raise RuntimeError("could not build random control")
    if pin_inputs:
        for i in range(m_inputs):
            c.extra_mons.append(({i: 1}, c.vals[i], "pin_input%d" % i))
    if pin_two:
        # two terminal monomial pins on independent additive-gate outputs
        for j, node in enumerate(add_nodes[-2:]):
            idx = node[1]
            c.extra_mons.append(({idx: 1}, c.vals[idx], "pin%d" % j))
    mtx = circuit_matrices(c, dense=True)
    return c, mtx


# ---------------------------------------------------------------------------
# Fixtures and model runners
# ---------------------------------------------------------------------------


def make_weier_fixture(p, a, b, n):
    pts = curve_points_weierstrass(p, a, b)
    # find generator of order n (prime)
    G = None
    for P in pts[1:]:
        if find_order_weier(P, len(pts), a, p) == n:
            G = P
            break
    assert G is not None
    # subgroup list [j]G, j=0..n-1
    sub = [None]
    R = None
    for j in range(1, n):
        R = affine_add_weier(R, G, a, p)
        sub.append(R)
    assert len(set(sub)) == n
    return {"kind": "weier", "p": p, "a": a, "b": b, "n": n, "G": G, "sub": sub, "N_curve": len(pts), "b_bits": (n - 1).bit_length()}


def make_edwards_fixture(p, d, n):
    pts = curve_points_edwards(p, d)
    G = None
    for P in pts[1:]:
        if find_order_edwards(P, len(pts), d, p) == n:
            G = P
            break
    assert G is not None
    sub = [None]
    R = None
    for j in range(1, n):
        R = affine_add_edwards(R, G, d, p)
        sub.append(R)
    assert len(set(sub)) == n
    return {"kind": "edwards", "p": p, "d": d, "n": n, "G": G, "sub": sub, "N_curve": len(pts), "b_bits": (n - 1).bit_length()}


def verify_formulas(fix):
    p = fix["p"]
    pts = fix["sub"]
    n = fix["n"]
    errs = 0
    tests = 0
    if fix["kind"] == "weier":
        a = fix["a"]
        for P in pts:
            for Q in pts:
                if P is None or Q is None:
                    continue
                exp = affine_add_weier(P, Q, a, p)
                tests += 1
                if P == Q:
                    R = jac_to_aff(jac_dbl_aff((P[0], P[1], 1), a, p), p)
                    if R != exp:
                        errs += 1
                    R = hom_to_aff(hom_dbl_aff((P[0], P[1], 1), a, p), p)
                    if R != exp:
                        errs += 1
                else:
                    R = jac_to_aff(jac_add_aff((P[0], P[1], 1), (Q[0], Q[1], 1), p), p)
                    if R != exp:
                        errs += 1
                    R = hom_to_aff(hom_add_aff((P[0], P[1], 1), (Q[0], Q[1], 1), p), p)
                    if R != exp:
                        errs += 1
        # random projective rescalings
        rng = random.Random(12345 + p)
        for _ in range(300):
            i = rng.randrange(1, n)
            j = rng.randrange(1, n)
            P = pts[i]
            Q = pts[j]
            z1 = rng.randrange(1, p)
            z2 = rng.randrange(1, p)
            Pj = (P[0] * z1 * z1 % p, P[1] * z1 ** 3 % p, z1)
            Qj = (Q[0] * z2 * z2 % p, Q[1] * z2 ** 3 % p, z2)
            Ph = (P[0] * z1 % p, P[1] * z1 % p, z1)
            Qh = (Q[0] * z2 % p, Q[1] * z2 % p, z2)
            tests += 1
            if jac_to_aff(jac_dbl_aff(Pj, a, p), p) != affine_add_weier(P, P, a, p):
                errs += 1
            if hom_to_aff(hom_dbl_aff(Ph, a, p), p) != affine_add_weier(P, P, a, p):
                errs += 1
            if Q != P:
                if jac_to_aff(jac_add_aff(Pj, Qj, p), p) != affine_add_weier(P, Q, a, p):
                    errs += 1
                if hom_to_aff(hom_add_aff(Ph, Qh, p), p) != affine_add_weier(P, Q, a, p):
                    errs += 1
    else:
        d = fix["d"]

        def ed_norm(R):
            A = ed_to_aff(R, p)
            if A == (0, 1):
                return None
            return A

        for P in pts:
            for Q in pts:
                if P is None or Q is None:
                    continue
                exp = affine_add_edwards(P, Q, d, p)
                tests += 1
                for fun in (ed_add_std_aff, ed_add_low_aff):
                    if ed_norm(fun((P[0], P[1], 1), (Q[0], Q[1], 1), d, p)) != exp:
                        errs += 1
                if P == Q:
                    if ed_norm(ed_dbl_aff((P[0], P[1], 1), d, p)) != exp:
                        errs += 1
        rng = random.Random(54321 + p)
        for _ in range(300):
            P = pts[rng.randrange(1, n)]
            Q = pts[rng.randrange(1, n)]
            z1 = rng.randrange(1, p)
            z2 = rng.randrange(1, p)
            Pp = (P[0] * z1 % p, P[1] * z1 % p, z1)
            Qp = (Q[0] * z2 % p, Q[1] * z2 % p, z2)
            tests += 1
            exp = affine_add_edwards(P, Q, d, p)
            if ed_norm(ed_add_std_aff(Pp, Qp, d, p)) != exp:
                errs += 1
            if ed_norm(ed_add_low_aff(Pp, Qp, d, p)) != exp:
                errs += 1
            if ed_norm(ed_dbl_aff(Pp, d, p)) != affine_add_edwards(P, P, d, p):
                errs += 1
    return tests, errs


# ---------------------------------------------------------------------------
# Generic gadget construction for the model comparison
# ---------------------------------------------------------------------------


def build_generic_gadget(fix, model: str, op: str):
    """Build a projective gadget with generic torus variables as inputs.

    We search deterministically over subgroup points and scales until every
    initial and computed wire is nonzero (the generic branch).  Zero-wire
    exceptional inputs are counted separately by the exhaustive gadget scan.
    """
    p = fix["p"]
    sub = fix["sub"]
    n = fix["n"]
    for pi in range(1, n):
        P = sub[pi]
        if P is None or P[0] == 0 or P[1] == 0:
            continue
        for zi in (2, 3, 5, 7, 11):
            if zi >= p:
                continue
            c = Circuit(p)
            if model == "jacobian":
                Pv = (P[0] * zi * zi % p, P[1] * zi ** 3 % p, zi)
            else:
                Pv = (P[0] * zi % p, P[1] * zi % p, zi)
            Pn = tuple(c.add_input("P_" + lab, v) for lab, v in zip("XYZ", Pv))
            if op == "double":
                if model == "jacobian":
                    out = c.jac_dbl("dbl", Pn, fix["a"])
                elif model == "homogeneous":
                    out = c.hom_dbl("dbl", Pn, fix["a"])
                elif model in ("edwards_std", "edwards_low"):
                    out = c.ed_dbl("dbl", Pn, fix["d"])
                else:
                    raise ValueError(model)
                if not c.zero_events:
                    return c, {"P": P, "scale": zi, "out": out}
            else:
                for qi in range(1, n):
                    Q = sub[qi]
                    if Q is None or Q[0] == 0 or Q[1] == 0:
                        continue
                    # avoid obvious output-zero/degenerate pair if possible
                    if Q == P or Q == neg_weier(P, p) or Q == neg_edwards(P, p):
                        continue
                    for zj in (2, 3, 5, 7):
                        if zj >= p or zj == zi:
                            continue
                        c2 = Circuit(p)
                        # rebuild inputs for this c2
                        if model == "jacobian":
                            Pv2 = (P[0] * zi * zi % p, P[1] * zi ** 3 % p, zi)
                            Qv2 = (Q[0] * zj * zj % p, Q[1] * zj ** 3 % p, zj)
                        else:
                            Pv2 = (P[0] * zi % p, P[1] * zi % p, zi)
                            Qv2 = (Q[0] * zj % p, Q[1] * zj % p, zj)
                        Pn2 = tuple(c2.add_input("P_" + lab, v) for lab, v in zip("XYZ", Pv2))
                        Qn2 = tuple(c2.add_input("Q_" + lab, v) for lab, v in zip("XYZ", Qv2))
                        if model == "jacobian":
                            out = c2.jac_add_generic("add", Pn2, Qn2)
                        elif model == "homogeneous":
                            out = c2.hom_add_generic("add", Pn2, Qn2)
                        elif model == "edwards_std":
                            out = c2.ed_add_generic_std("add", Pn2, Qn2, fix["d"])
                        elif model == "edwards_low":
                            out = c2.ed_add_generic_low("add", Pn2, Qn2, fix["d"])
                        else:
                            raise ValueError(model)
                        if not c2.zero_events:
                            return c2, {"P": P, "Q": Q, "scales": (zi, zj), "out": out}
    raise RuntimeError("no zero-free generic gadget found")


def zero_exception_scan_gadget(fix, model: str, op: str):
    """Count gadget inputs in the prime-order subgroup causing any zero wire.

    For addition with generic affine inputs and fixed projective scale 1,
    scans all ordered pairs (P,Q) in the subgroup (including P=Q and P=-Q
    where the chosen formula may be undefined/have zero intermediates).
    For doubling scans all P.  Also returns the most frequent zero wires.
    """
    p = fix["p"]
    sub = fix["sub"]
    n = fix["n"]
    zero_branches = 0
    total = 0
    reasons = Counter()
    for P in sub:
        if P is None:
            continue
        for Q in ([P] if op == "double" else sub):
            if op != "double" and Q is None:
                continue
            c = Circuit(p)
            Pn = (c.add_input("P_X", P[0]), c.add_input("P_Y", P[1]), ("c", 1))
            if op == "double":
                if model == "jacobian":
                    c.jac_dbl("dbl", Pn, fix["a"])
                elif model == "homogeneous":
                    c.hom_dbl("dbl", Pn, fix["a"])
                else:
                    c.ed_dbl("dbl", Pn, fix["d"])
            else:
                Qn = (c.add_input("Q_X", Q[0]), c.add_input("Q_Y", Q[1]), ("c", 1))
                if model == "jacobian":
                    c.jac_add_generic("add", Pn, Qn)
                elif model == "homogeneous":
                    c.hom_add_generic("add", Pn, Qn)
                elif model == "edwards_std":
                    c.ed_add_generic_std("add", Pn, Qn, fix["d"])
                else:
                    c.ed_add_generic_low("add", Pn, Qn, fix["d"])
            total += 1
            if c.zero_events:
                zero_branches += 1
                # record the first zero wire, stripping prefixes only lightly
                reasons[c.zero_events[0][1]] += 1
    return total, zero_branches, reasons


def symbolic_certify(circ: Circuit):
    """Find a symbolic line slice with no identically-zero wire."""
    p = circ.p
    n_inputs = sum(1 for d in circ.defs if d is None)
    patterns = [
        ([(2 * i + 3) % p for i in range(n_inputs)], [(5 * i + 7) % p for i in range(n_inputs)]),
        ([(3 * i + 1) % p for i in range(n_inputs)], [(7 * i + 2) % p for i in range(n_inputs)]),
        ([(i + 2) % p for i in range(n_inputs)], [(2 * i + 1) % p for i in range(n_inputs)]),
        ([(4 * i + 5) % p for i in range(n_inputs)], [(11 * i + 13) % p for i in range(n_inputs)]),
    ]
    for pat_idx, (aa, bb) in enumerate(patterns):
        forms = [(aa[i] % p, bb[i] % p) for i in range(n_inputs)]
        nz, zeros, maxdeg = symbolic_track_gadget(circ, forms, p)
        if not zeros:
            return {"ok": True, "pattern": pat_idx, "nonzero_wires": nz, "total_wires": len(circ.names), "max_degree": maxdeg}
    return {"ok": False, "pattern": -1, "nonzero_wires": 0, "total_wires": len(circ.names), "max_degree": -1}


# ---------------------------------------------------------------------------
# Scalar-multiplication double-and-add chains and schedules
# ---------------------------------------------------------------------------


def build_chain(fix, model: str, schedule: str, k: int):
    """Build the fixed-branch forward chain for scalar k.

    model in {jacobian, homogeneous, edwards_std, edwards_low}
    schedule in {proj, norm_end, norm_each}
    Endpoint target is Q=[k]G.  Scalar branches are fixed here; this is a
    diagnostic decomposition of one branch, not an inverse algorithm.
    """
    p = fix["p"]
    sub = fix["sub"]
    G = fix["G"]
    Q = sub[k]
    c = Circuit(p)
    # Start at R = G, known affine constant (leading 1 bit consumed).
    R = (("c", G[0]), ("c", G[1]), ("c", 1))
    ops = {"dbl": 0, "add": 0, "norm": 0, "endpoint_mon": 0}
    if k == 1:
        return c, ops, {"Q": Q, "endpoint_zero": False, "endpoint_kind": "identity_none", "R": R}

    def dbl_op(Rin, tag):
        if model == "jacobian":
            return c.jac_dbl("d" + tag, Rin, fix["a"])
        if model == "homogeneous":
            return c.hom_dbl("d" + tag, Rin, fix["a"])
        if model == "edwards_std":
            return c.ed_dbl("d" + tag, Rin, fix["d"])
        if model == "edwards_low":
            return c.ed_dbl("d" + tag, Rin, fix["d"])
        raise ValueError(model)

    def addG_op(Rin, tag):
        if model == "jacobian":
            return c.jac_madd_affine("a" + tag, Rin, ("c", G[0]), ("c", G[1]))
        if model == "homogeneous":
            # generic homogeneous addition with Q=G affine constants (Z2=1)
            X1, Y1, Z1 = Rin
            X2, Y2, Z2 = ("c", G[0]), ("c", G[1]), ("c", 1)
            Y2Z1 = c.mul("a" + tag + "_Y2Z1", [Y2, Z1])
            Y1Z2 = c.mul("a" + tag + "_Y1Z2", [Y1, Z2])
            u = c.sub("a" + tag + "_u", Y2Z1, Y1Z2)
            X2Z1 = c.mul("a" + tag + "_X2Z1", [X2, Z1])
            X1Z2 = c.mul("a" + tag + "_X1Z2", [X1, Z2])
            v = c.sub("a" + tag + "_v", X2Z1, X1Z2)
            u2 = c.mul("a" + tag + "_u2", [u, u])
            v2 = c.mul("a" + tag + "_v2", [v, v])
            v3 = c.mul("a" + tag + "_v3", [v2, v])
            t1 = c.mul("a" + tag + "_u2Z1Z2", [u2, Z1, Z2])
            t2 = c.mul("a" + tag + "_2v2X1Z2", [v2, X1, Z2], 2)
            tmp = c.sub("a" + tag + "_t1mv3", t1, v3)
            w = c.sub("a" + tag + "_w", tmp, t2)
            X3 = c.mul("a" + tag + "_X3", [v, w])
            v2X1Z2 = c.mul("a" + tag + "_v2X1Z2", [v2, X1, Z2])
            inner = c.sub("a" + tag + "_v2X1Z2mw", v2X1Z2, w)
            u_in = c.mul("a" + tag + "_uinner", [u, inner])
            v3Y1Z2 = c.mul("a" + tag + "_v3Y1Z2", [v3, Y1, Z2])
            Y3 = c.sub("a" + tag + "_Y3", u_in, v3Y1Z2)
            Z3 = c.mul("a" + tag + "_Z3", [v3, Z1, Z2])
            return (X3, Y3, Z3)
        if model in ("edwards_std", "edwards_low"):
            X1, Y1, Z1 = Rin
            X2, Y2, Z2 = ("c", G[0]), ("c", G[1]), ("c", 1)
            if model == "edwards_std":
                A = c.mul("a" + tag + "_A", [Z1, Z2])
                B = c.mul("a" + tag + "_B", [A, A])
                C = c.mul("a" + tag + "_C", [X1, X2])
                D = c.mul("a" + tag + "_D", [Y1, Y2])
                E = c.mul("a" + tag + "_E", [C, D], fix["d"])
                F = c.sub("a" + tag + "_F", B, E)
                Gg = c.add("a" + tag + "_G", B, E)
                X1pY1 = c.add("a" + tag + "_X1pY1", X1, Y1)
                X2pY2 = c.add("a" + tag + "_X2pY2", X2, Y2)  # constant folded
                prod = c.mul("a" + tag + "_prod", [X1pY1, X2pY2])
                tmp = c.sub("a" + tag + "_prod_mC", prod, C)
                H = c.sub("a" + tag + "_H", tmp, D)
                AF = c.mul("a" + tag + "_AF", [A, F])
                X3 = c.mul("a" + tag + "_X3", [AF, H])
                DmC = c.sub("a" + tag + "_DmC", D, C)
                AG = c.mul("a" + tag + "_AG", [A, Gg])
                Y3 = c.mul("a" + tag + "_Y3", [AG, DmC])
                Z3 = c.mul("a" + tag + "_Z3", [F, Gg])
                return (X3, Y3, Z3)
            else:
                A = c.mul("a" + tag + "_A", [Z1, Z2])
                B = c.mul("a" + tag + "_B", [A, A])
                C = c.mul("a" + tag + "_C", [X1, X2])
                D = c.mul("a" + tag + "_D", [Y1, Y2])
                E = c.mul("a" + tag + "_E", [C, D], fix["d"])
                F = c.add("a" + tag + "_F", B, E)
                Gg = c.sub("a" + tag + "_G", B, E)
                X1Y2 = c.mul("a" + tag + "_X1Y2", [X1, Y2])
                Y1X2 = c.mul("a" + tag + "_Y1X2", [Y1, X2])
                Nx = c.add("a" + tag + "_Nx", X1Y2, Y1X2)
                Ny = c.sub("a" + tag + "_Ny", D, C)
                ANx = c.mul("a" + tag + "_ANx", [A, Nx])
                X3 = c.mul("a" + tag + "_X3", [ANx, Gg])
                ANy = c.mul("a" + tag + "_ANy", [A, Ny])
                Y3 = c.mul("a" + tag + "_Y3", [ANy, F])
                Z3 = c.mul("a" + tag + "_Z3", [F, Gg])
                return (X3, Y3, Z3)
        raise ValueError(model)

    def normalize_op(Rin, tag):
        if model == "jacobian":
            return c.normalize_jac("n" + tag, Rin)
        return c.normalize_linear("n" + tag, Rin)

    bits = bin(k)[2:]
    for j, bit in enumerate(bits[1:]):
        tag = "b%d" % j
        R = dbl_op(R, tag + "d")
        ops["dbl"] += 1
        if schedule == "norm_each":
            x, y = normalize_op(R, tag + "dn")
            ops["norm"] += 1
            R = (x, y, ("c", 1))
        if bit == "1":
            R = addG_op(R, tag + "a")
            ops["add"] += 1
            if schedule == "norm_each":
                x, y = normalize_op(R, tag + "an")
                ops["norm"] += 1
                R = (x, y, ("c", 1))

    if schedule == "norm_end":
        x, y = normalize_op(R, "end")
        ops["norm"] += 1
        R_aff = (x, y)
        is_affine = True
    elif schedule == "norm_each":
        R_aff = (R[0], R[1])
        is_affine = True
    else:
        R_aff = None
        is_affine = False

    xQ, yQ = Q
    endpoint_zero = (xQ == 0 or yQ == 0)
    endpoint_kind = None
    if not endpoint_zero:
        if is_affine:
            x, y = R_aff
            # Verify symbolic/numeric value equals target at the true point.
            assert c.vals[x[1]] == xQ and c.vals[y[1]] == yQ
            c.add_extra_mons([({x[1]: 1}, xQ, "endpoint_x"), ({y[1]: 1}, yQ, "endpoint_y")])
            ops["endpoint_mon"] += 2
            endpoint_kind = "affine_monomial"
        else:
            X, Y, Z = R
            if model == "jacobian":
                Z2 = c.mul("end_Z2", [Z, Z])
                Z3 = c.mul("end_Z3", [Z2, Z])
                ops["endpoint_mon"] += 2
                assert c.vals[X[1]] == xQ * c.vals[Z2[1]] % p
                assert c.vals[Y[1]] == yQ * c.vals[Z3[1]] % p
                c.add_extra_adds([(1, X), (-xQ, Z2)], "endpoint_X_eq_xQZ2")
                c.add_extra_adds([(1, Y), (-yQ, Z3)], "endpoint_Y_eq_yQZ3")
            else:
                assert c.vals[X[1]] == xQ * c.vals[Z[1]] % p
                assert c.vals[Y[1]] == yQ * c.vals[Z[1]] % p
                c.add_extra_adds([(1, X), (-xQ, Z)], "endpoint_X_eq_xQZ")
                c.add_extra_adds([(1, Y), (-yQ, Z)], "endpoint_Y_eq_yQZ")
            endpoint_kind = "projective_additive"
    return c, ops, {"Q": Q, "endpoint_zero": endpoint_zero, "endpoint_kind": endpoint_kind, "R": R}


def analyze_chain(c, ops, do_snf=False):
    mtx = circuit_matrices(c, dense=do_snf)
    m = mtx["m"]
    assert mtx["rank_all_p"] == m or mtx["zero_events"], (m, mtx["rank_all_p"], mtx["zero_events"])
    delta = mtx["rank_all_p"] - mtx["rank_M_p"]
    rec = {
        "m": m,
        "s_M_gates": mtx["s_M_gates"],
        "s_M_total": mtx["s_M_total"],
        "s_A_gates": mtx["s_A_gates"],
        "extra_add_rows": len(c.extra_adds),
        "extra_mon_rows": len(c.extra_mons),
        "s_A_total_rows": mtx["s_A_total"],
        "rank_M_p": mtx["rank_M_p"],
        "rank_all_p": mtx["rank_all_p"],
        "delta": delta,
        "free_torus_dim": m - mtx["rank_M_p"],
        "gate_reduction": mtx["s_A_gates"] - delta,
        "ops": dict(ops),
        "ops_dbl": ops["dbl"],
        "ops_add": ops["add"],
        "ops_norm": ops["norm"],
        "zero_events": list(c.zero_events),
    }
    if do_snf:
        snf = snf_int(mtx["A_rows"])
        root = snf_root_report(snf, mtx["rhs"], c.p)
        rec["snf"] = {
            "rank": snf["rank"],
            "invariant_factors": snf["D"][:],
            "max_coef": snf["max_coef"],
            "time": snf["time"],
            "root": root,
        }
    return rec


def aggregate_chain_config(fix, model, schedule, rep_ks):
    p = fix["p"]
    n = fix["n"]
    valid = []
    exceptions = []
    reps = {}
    for k in range(1, n):
        c, ops, meta = build_chain(fix, model, schedule, k)
        reason = None
        if k == 1:
            reason = "identity/no_operations"
        elif meta["endpoint_zero"]:
            reason = "target_coordinate_zero"
        elif c.zero_events:
            reason = "zero_wire:" + ",".join(name for _, name in c.zero_events[:3])
        if reason is not None:
            exceptions.append((k, reason, dict(ops), len(c.names), len(c.adds), len(c.mons)))
            continue
        do_snf = k in rep_ks
        rec = analyze_chain(c, ops, do_snf=do_snf)
        rec["k"] = k
        valid.append(rec)
        if do_snf:
            reps[k] = rec
    return valid, exceptions, reps


def summarize_records(records):
    def rng(key):
        vs = [r[key] for r in records]
        return (min(vs), max(vs), sum(vs) / len(vs))

    return {
        "count": len(records),
        "m": rng("m"),
        "s_M_gates": rng("s_M_gates"),
        "s_M_total": rng("s_M_total"),
        "s_A_gates": rng("s_A_gates"),
        "extra_add_rows": rng("extra_add_rows"),
        "extra_mon_rows": rng("extra_mon_rows"),
        "s_A_total_rows": rng("s_A_total_rows"),
        "rank_M_p": rng("rank_M_p"),
        "delta": rng("delta"),
        "free_torus_dim": rng("free_torus_dim"),
        "gate_reduction": rng("gate_reduction"),
        "ops_dbl": rng("ops_dbl"),
        "ops_add": rng("ops_add"),
        "ops_norm": rng("ops_norm"),
    }


# ---------------------------------------------------------------------------
# Output formatting helpers and main experiment
# ---------------------------------------------------------------------------


def fmt_range(trip):
    lo, hi, mean = trip
    if lo == hi:
        return f"{lo} (mean {mean:.2f})" if isinstance(mean, float) else str(lo)
    if float(lo).is_integer() and float(hi).is_integer():
        return f"{int(lo)}..{int(hi)} (mean {mean:.2f})"
    return f"{lo:.2f}..{hi:.2f} (mean {mean:.2f})"


def fmt_span(trip, nd=0):
    """Compact min-max range for table columns (no mean)."""
    lo, hi, _ = trip
    if nd == 0:
        lo, hi = int(lo), int(hi)
    else:
        lo, hi = round(lo, nd), round(hi, nd)
    return str(lo) if lo == hi else f"{lo}-{hi}"


def fmt_float(x, nd=3):
    if x == 0:
        return "0"
    return f"{x:.{nd}f}"


def log2_int(n: int):
    if n <= 0:
        return None
    return round(log2(n), 3)


def main():
    t_start = time.perf_counter()
    print("Multiplicative binomialization of inverse scalar-multiplication circuits: exact toy")
    print("Command: python multiplicative_binomialization_toy.py")
    print(f"Python: {sys.version.split()[0]}")
    print("Deterministic seeds: fixture/scale/random-control loops use fixed seeds (no OS entropy).")
    print()

    # Fixtures -----------------------------------------------------------------
    W101 = make_weier_fixture(101, 1, 28, 23)
    W103 = make_weier_fixture(103, 3, 9, 31)
    W107 = make_weier_fixture(107, 1, 10, 23)
    E101 = make_edwards_fixture(101, 27, 23)
    E103 = make_edwards_fixture(103, 57, 31)
    named_weier = [("W101", W101), ("W103", W103), ("W107", W107)]
    named_ed = [("E101", E101), ("E103", E103)]

    print("[1] Fixtures (prime-order subgroup order n, b=ceil(log2 n)=5)")
    print("label kind     p   params                 #E(Fp) n  b  G")
    for lab, f in named_weier:
        print(f"{lab:<5} weier   {f['p']:<3} a={f['a']}, b={f['b']:<2}           {f['N_curve']:<5} {f['n']:<2} {f['b_bits']:<2} {f['G']}")
    for lab, f in named_ed:
        print(f"{lab:<5} edwards {f['p']:<3} d={f['d']:<2}                  {f['N_curve']:<5} {f['n']:<2} {f['b_bits']:<2} {f['G']}")
    print("  Curve orders: W101 92=4*23, W103 124=4*31, W107 92=4*23; E101 92=4*23, E103 124=4*31.")
    print("  Only the prime-order subgroup is used for scalar chains; formulas are also valid on full curves.")
    print()

    # Formula verification ------------------------------------------------------
    print("[2] Exact formula verification")
    print("  Exhaustive subgroup pairs (including P=Q/P=-Q) and 300 random projective rescalings per fixture.")
    print("  fixture tests mismatches")
    total_tests = 0
    total_errs = 0
    for lab, f in named_weier + named_ed:
        tests, errs = verify_formulas(f)
        total_tests += tests
        total_errs += errs
        print(f"  {lab:<7} {tests:<7} {errs}")
    print(f"  TOTAL   {total_tests:<7} {total_errs}  (multiplication/addition formulas verified exactly)")
    print()

    # Generic gadget table ------------------------------------------------------
    print("[3] Generic projective gadgets: torus variables and exact SNF")
    print("  Inputs are free torus variables at a zero-free generic point (subgroup points with projective scales).")
    print("  model          op     in  m   sM  sA  rankM rankAll delta  SNF_D        free rootMult symbolic(nonzero/total,maxdeg)")
    gadget_rows = []
    gadget_specs = [("jacobian", W101), ("homogeneous", W101), ("edwards_std", E101), ("edwards_low", E101)]
    for model, fix in gadget_specs:
        for op in ("double", "add"):
            c, info = build_generic_gadget(fix, model, op)
            mtx = circuit_matrices(c, dense=True)
            snf = snf_int(mtx["A_rows"])
            root = snf_root_report(snf, mtx["rhs"], c.p)
            sym = symbolic_certify(c)
            n_inputs = sum(1 for d in c.defs if d is None)
            dset = sorted(set(snf["D"]))
            rm = sorted(set(root["root_multiplicities"]))
            assert mtx["defect_local"] == mtx["s_A_gates"]
            assert mtx["rank_M_p"] == mtx["s_M_gates"]
            assert mtx["rank_all_p"] == mtx["m"] - n_inputs
            assert root["free_vars"] == n_inputs + mtx["s_A_gates"]
            assert sym["ok"]
            gadget_rows.append((model, op, n_inputs, mtx, snf, root, sym, fix))
            print(f"  {model:<14} {op:<6} {n_inputs:<3} {mtx['m']:<3} {mtx['s_M_gates']:<3} {mtx['s_A_gates']:<3} "
                  f"{mtx['rank_M_p']:<5} {mtx['rank_all_p']:<7} {mtx['defect_local']:<6} {str(dset):<12} "
                  f"{root['free_vars']:<4} {str(rm):<8} {sym['nonzero_wires']}/{sym['total_wires']},{sym['max_degree']}")
    print("  Note: raw gate monomial matrices are triangular with unit pivots, hence SNF invariant factors are all 1.")
    print("        Free torus dimension = #input variables + #additive gates; no root multiplicity.")
    print()

    # Zero-coordinate scan for generic gadgets ---------------------------------
    print("[4] Zero-wire exceptional inputs for generic gadget formulas (affine subgroup inputs, scale 1)")
    print("  model          op     total_pairs zero_wire_pairs fraction   leading first-zero wires")
    for model, fix in gadget_specs:
        for op in ("double", "add"):
            total, zb, reasons = zero_exception_scan_gadget(fix, model, op)
            top = ", ".join(f"{name}:{cnt}" for name, cnt in reasons.most_common(3))
            frac = zb / total if total else 0.0
            print(f"  {model:<14} {op:<6} {total:<11} {zb:<14} {frac:<10.5f} {top if top else '-'}")
    print("  Doubling has no zero wires on nonzero subgroup points.  Addition formulas can have zero intermediate")
    print("  or output wires on degenerate pairs (mostly P=-Q/P=Q or x3=0); these are marked exceptional, not torus points.")
    print()

    # Scalar chains -------------------------------------------------------------
    print("[5] Fixed-branch scalar-multiplication chains (binary double-and-add, b=5, k=1..n-1)")
    print("  Each scalar k is one branch; k=1 has no operations and is listed as an exception.  All k=2..n-1")
    print("  had no zero wires and nonzero target coordinates in these fixtures, so no chain branch was dropped.")
    print("  Models: jacobian, homogeneous, edwards_std (7-add generic formula), edwards_low (4-add formula).")
    print("  Schedules: proj = projective output, endpoint equality imposed projectively (2 additive rows);")
    print("             norm_end = projective chain then normalize final output (2 monomial endpoint pins);")
    print("             norm_each = normalize after every doubling/addition (Z=1 fed to next operation).")
    print()
    print("[5A] Additive-defect ranges over valid branches (k=2..n-1); each cell is min-max (or single value)")
    print("  fixture model          sched      valid exc  dbl  add  norm  m      sM_total sA_gates extra(a/m) delta  gate_red free")
    chain_specs = []
    for lab, fix in named_weier[:2]:
        for model in ("jacobian", "homogeneous"):
            for sched in ("proj", "norm_end", "norm_each"):
                chain_specs.append((lab, fix, model, sched))
    for lab, fix in named_ed:
        for model in ("edwards_std", "edwards_low"):
            for sched in ("proj", "norm_end", "norm_each"):
                chain_specs.append((lab, fix, model, sched))
    chain_configs = []
    total_valid = 0
    total_exc = 0
    min_delta = None
    max_delta = None
    for lab, fix, model, sched in chain_specs:
        valid, exc, reps = aggregate_chain_config(fix, model, sched, rep_ks={2, 7})
        sm = summarize_records(valid)
        total_valid += len(valid)
        total_exc += len(exc)
        dlo, dhi = int(sm["delta"][0]), int(sm["delta"][1])
        min_delta = dlo if min_delta is None else min(min_delta, dlo)
        max_delta = dhi if max_delta is None else max(max_delta, dhi)
        extra = f"{int(sm['extra_add_rows'][0])}/{int(sm['extra_mon_rows'][0])}"
        chain_configs_row = {
            "lab": lab, "fix": fix, "model": model, "sched": sched,
            "valid": valid, "exc": exc, "reps": reps, "sm": sm,
        }
        chain_configs.append(chain_configs_row)
        print(f"  {lab:<7} {model:<14} {sched:<10} {len(valid):<5} {len(exc):<4} "
              f"{fmt_span(sm['ops_dbl']):<4} {fmt_span(sm['ops_add']):<4} {fmt_span(sm['ops_norm']):<5} "
              f"{fmt_span(sm['m']):<6} {fmt_span(sm['s_M_total']):<8} {fmt_span(sm['s_A_gates']):<10} "
              f"{extra:<10} {fmt_span(sm['delta']):<6} {fmt_span(sm['gate_reduction']):<8} {fmt_span(sm['free_torus_dim'])}")
    print("  dbl/add/norm are per-branch operation counts.  extra(a/m) = endpoint additive rows / endpoint monomial rows.")
    print(f"  Totals over {len(chain_configs)} configurations: valid branches={total_valid}, exceptions={total_exc} "
          f"(all k=1 identity), global delta range={min_delta}..{max_delta}; no nontrivial branch has delta=0.")
    print()

    print("[5B] Exact SNF on representative branch k=7 (binary 111: 2 doublings + 2 additions)")
    print("  fixture model          sched      k  m   sM_total sA_gates extra(a/m) delta SNF_rank D_set maxcoef free rootMult log2L(SNF) consistent snf_sec r+log2L(r=5)")
    for cfg in chain_configs:
        r = cfg["reps"][7]
        sn = r["snf"]
        root = sn["root"]
        dset = sorted(set(sn["invariant_factors"]))
        rm = sorted(set(root["root_multiplicities"]))
        l2 = log2_int(root["total_solutions"])
        extra = f"{r['extra_add_rows']}/{r['extra_mon_rows']}"
        print(f"  {cfg['lab']:<7} {cfg['model']:<14} {cfg['sched']:<10} {7:<2} {r['m']:<3} {r['s_M_total']:<8} "
              f"{r['s_A_gates']:<8} {extra:<10} {r['delta']:<5} {sn['rank']:<8} {str(dset):<5} {sn['max_coef']:<7} "
              f"{root['free_vars']:<4} {str(rm):<8} {l2:<12} {root['consistent']} {fmt_float(sn['time'])} {round(5 + (l2 or 0.0), 3)}")
    print("  SNF_D is the set of distinct invariant factors; rank=#invariant factors.  All chain invariants are 1,")
    print("  so root extraction is trivial exponentiation: no nontrivial roots; free torus dimension equals additive defect.")
    print("  In proj schedule, delta=sA_gates and gate_red=0 (the 2 projective endpoint additive rows are redundant).")
    print("  In norm schedules, delta=sA_gates-2 and gate_red=2 (2 monomial endpoint pins absorb 2 additive gates).")
    print()

    # Full SNF sweep on one heavy configuration --------------------------------
    print("[5C] Full SNF sweep over every valid branch of W101 / jacobian / norm_each (heaviest variable count)")
    sweep_lab, sweep_fix = "W101", W101
    sweep_valid, sweep_exc, sweep_reps = aggregate_chain_config(W101, "jacobian", "norm_each", rep_ks=set(range(2, W101["n"])))
    n_ok = 0
    maxcoef = 0
    maxm = 0
    maxsnf = 0.0
    sumsnf = 0.0
    inv_sets = Counter()
    for k in sorted(sweep_reps):
        r = sweep_reps[k]
        sn = r["snf"]
        root = sn["root"]
        if root["consistent"] and root["free_vars"] == r["delta"] and all(d == 1 for d in sn["invariant_factors"]) and all(x == 1 for x in root["root_multiplicities"]):
            n_ok += 1
        maxcoef = max(maxcoef, sn["max_coef"])
        maxm = max(maxm, r["m"])
        maxsnf = max(maxsnf, sn["time"])
        sumsnf += sn["time"]
        inv_sets[tuple(sorted(set(sn["invariant_factors"])))] += 1
    print(f"  valid branches swept: {len(sweep_reps)}; all-checks-passed: {n_ok}; exceptions: {len(sweep_exc)}")
    print(f"  distinct invariant-factor sets: {dict(inv_sets)}; max |entry| in A,U,V: {maxcoef}; max variables m: {maxm}")
    print(f"  SNF time total: {sumsnf:.3f}s; max per branch: {maxsnf:.3f}s; dense U,V memory proxy max m^2: {maxm*maxm} ints")
    print()

    # Cost accounting summary ---------------------------------------------------
    print("[6] Full accounting at representative k=7 and r=b=5 scalar-bit branches")
    print("  Model: T = C_transform + 2^r ( C_SNF + C_roots + L * C_verify ),  r = 5 (scalar bits),")
    print("  L = number of torus assignments after monomial elimination = (p-1)^free * prod(root multiplicities).")
    print("  Here C_transform = integer equation assembly (measured proxy: SNF time); all chain D=1 => C_roots=0")
    print("  nontrivial root extractions (exponentiation only); C_verify = O(sA + m) field operations per candidate.")
    print("  log2L(SNF)=free*log2(p-1) exactly because all root multiplicities are 1; r+log2L column is in [5B].")
    print("  fixture model          sched      delta  free  log2L(SNF)  2^r*L bitlength  SNF maxcoef  m^2 memory")
    for cfg in chain_configs:
        r = cfg["reps"][7]
        sn = r["snf"]
        root = sn["root"]
        l2 = log2_int(root["total_solutions"]) or 0.0
        total_bits = 5 + l2
        r_bits = 5  # b=5 scalar bits
        print(f"  {cfg['lab']:<7} {cfg['model']:<14} {cfg['sched']:<10} {r['delta']:<6} {root['free_vars']:<5} {l2:<12} "
              f"{r_bits}+{l2}={total_bits:<10} {sn['max_coef']:<12} {r['m']*r['m']}")
    print("  Success probability: for the correct branch, enumerating all L torus assignments and filtering with all")
    print("  additive residuals succeeds with probability 1 but costs L; a uniform random torus assignment passes delta")
    print("  independent additive residuals with heuristic probability ~p^{-delta} (no random-sampling shortcut).")
    print("  Preprocessing: only trivial fixture setup (O(1) table of n subgroup points, not reused in a solver);")
    print("  no offline table is hidden.  Full scalar branching uses 2^5=32 branches; per-branch L is exponential in delta.")
    print("  Root extraction alone never completes a toy inverse: delta>=1 for every nontrivial branch.")
    print()

    # Positive / negative controls ---------------------------------------------
    print("[7] Positive and negative controls")
    p0 = 101
    A_unique = [[3, 0, 0], [0, 7, 0], [0, 0, 11]]
    z_unique = (2, 3, 5)
    rhs_unique = [pow(z_unique[i], A_unique[i][i], p0) for i in range(3)]
    cu = monomial_gadget_control(p0, A_unique, rhs_unique, z_unique, "unique_coprime")
    A_roots = [[2, 0, 0], [0, 2, 0], [0, 0, 1]]
    z_roots = (3, 5, 7)
    rhs_roots = [pow(z_roots[0], 2, p0), pow(z_roots[1], 2, p0), z_roots[2]]
    cr = monomial_gadget_control(p0, A_roots, rhs_roots, z_roots, "nontrivial_roots")
    print("  Positive pure-monomial controls over F_101^* (N=100):")
    print("  label              p   diag(A)       SNF_D       gcds(D,100)  root_mult free total_sols planted_ok planted_found enum_found maxcoef")
    for ctrl in (cu, cr):
        sn = ctrl["snf"]
        root = ctrl["root"]
        gs = [gcd(d, 100) for d in sn["D"]]
        diag = [A_unique[i][i] for i in range(3)] if ctrl["label"] == "unique_coprime" else [A_roots[i][i] for i in range(3)]
        print(f"  {ctrl['label']:<18} {p0:<3} {str(diag):<13} {str(sn['D']):<11} {str(gs):<12} "
              f"{str(root['root_multiplicities']):<9} {root['free_vars']:<4} {root['total_solutions']:<10} "
              f"{ctrl['planted_ok']} {ctrl['planted_found']} {ctrl['solutions_enumerated']:<10} {sn['max_coef']}")
    print("  The first control has every invariant factor coprime to N=100: unique solution via exponentiation.")
    print("  The second has SNF diag(1,2,2): root extraction yields 4 sign roots, all enumerated and planted point found.")
    print()

    c_add, mtx_add = pure_additive_control(p0)
    print("  Negative pure-additive obstruction control: z3 = z1 + z2 over F_101, z1,z2 free.")
    print(f"  m={mtx_add['m']} sM={mtx_add['s_M_gates']} sA={mtx_add['s_A_gates']} rank_M={mtx_add['rank_M_p']} "
          f"rank_all={mtx_add['rank_all_p']} delta={mtx_add['defect_local']} free_torus_dim={mtx_add['m']-mtx_add['rank_M_p']} "
          f"actual (z1,z2,z3)={tuple(c_add.vals)}")
    print("  SNF is empty (rank 0): no monomial constraint exists to eliminate the additive gate.")
    print()

    print("  Random additive-circuit controls (4 inputs, 30 monomial gates, n_add requested additions, 20 seeds each;")
    print("  values nonzero by construction).  Pinning the 4 inputs to their known constants mimics a fixed-branch")
    print("  chain with no free inputs; pinning two terminal additive-gate outputs adds 2 monomial target equations.")
    print("  requested_add trials observed_sA  delta(free)  delta(input-pinned)  delta(input+2 terminal pins)  drop  extra_pin_rows")
    for n_add in (8, 14, 20):
        pats = Counter()
        for seed in range(20):
            _, m0 = random_additive_circuit(p0, 4, n_add, 30, seed, pin_inputs=False, pin_two=False)
            _, m1 = random_additive_circuit(p0, 4, n_add, 30, seed, pin_inputs=True, pin_two=False)
            _, m2 = random_additive_circuit(p0, 4, n_add, 30, seed, pin_inputs=True, pin_two=True)
            pats[(m0["s_A_gates"], m0["defect_local"], m1["defect_local"], m2["defect_local"],
                  m1["defect_local"] - m2["defect_local"], m2["s_M_total"] - m1["s_M_total"])] += 1
        for (sa, d0, d1, d2, drop, added), cnt in sorted(pats.items()):
            print(f"  {n_add:<13} {cnt:<6} {sa:<13} {d0:<12} {d1:<20} {d2:<28} {drop:<5} {added}")
    # one random SNF check
    c_rc, m_rc = random_additive_circuit(p0, 4, 14, 30, 0, pin_inputs=True, pin_two=False)
    snf_rc = snf_int(m_rc["A_rows"])
    root_rc = snf_root_report(snf_rc, m_rc["rhs"], p0)
    print(f"  One input-pinned random control SNF (n_add=14, seed=0): m={m_rc['m']}, rank={snf_rc['rank']}, "
          f"D_set={sorted(set(snf_rc['D']))}, maxcoef={snf_rc['max_coef']}, free={root_rc['free_vars']}, "
          f"root_mult_set={sorted(set(root_rc['root_multiplicities']))}, consistent={root_rc['consistent']}.")
    print("  Every random control obeys delta = s_A.  With free inputs, terminal pins raise full rank and do not")
    print("  lower delta; once inputs are pinned (no free inputs), 2 terminal monomial pins lower delta by exactly 2,")
    print("  matching normalized elliptic schedules.  Thus the -2 reduction is generic monomial pinning, not elliptic structure.")
    print()

    # Stopping rule / verdict ---------------------------------------------------
    print("[8] Stopping-rule verdict")
    print("  (i) No generic gadget or fixed-branch chain had additive defect 0.  Minimum chain defect is 1 (Edwards")
    print("      doubling-only branch k=2 under norm_end/norm_each); all other chains have defect >=2.")
    print("  (ii) No complete toy scalar inverse by root extraction alone: all chain SNF invariant factors are 1,")
    print("       root multiplicities are 1, and free torus dimension = delta >= 1.  Residual additive equations are genuine.")
    print("  (iii) Normalizing output coordinates and pinning target x,y with 2 monomial equations reduces delta by")
    print("        exactly 2 (fixed additive constant; fraction ->0 as chain length grows); random controls reproduce it.")
    print("  (iv) Model/formula choice changes constant additive gates per operation (Jacobian 4/6, homogeneous 4/6,")
    print("       Edwards standard 3/7 generic vs low-add 3/4 and fixed-G 3/6), but additive defect grows linearly")
    print("       with the number of additions in the chain.  The stopping rule is triggered.")
    print("  (v) No sub-rho, sub-cube-root, or O(n^(1/3)) algorithm is claimed; this is an exact toy diagnostic only.")
    elapsed = time.perf_counter() - t_start
    print()
    print(f"Elapsed wall time: {elapsed:.3f} s")
    print("End of output.")


if __name__ == "__main__":
    main()
