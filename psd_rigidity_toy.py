#!/usr/bin/env python3
"""
PSD rigidity toy study -- Priority 5 of CODEX_NEXT_IDEAS_6.md.

Smallest exact falsifiable study of unique inverse recovery through
positive-semidefinite / Gram rigidity for tiny Boolean arithmetic gadgets
and pinned tiny circuits.

Scope / warning
---------------
This is a finite exact-rational feasibility/uniqueness study.  It does NOT
claim an O(n^(1/3)) algorithm, an ECDLP break, or that the toy matrices scale
to cryptographic instances.  All matrices are at most D=9 (matrix dimension
n_wires+1); the main gadget table has D<=5.  Every reported PSD test,
constraint check, alternative completion and dual stress certificate is
checked with exact Python Fractions (no floating-point verdicts).

Formulation
-----------
One reference vector v_0 and Boolean wires v_1,...,v_n are represented by
their Gram matrix G (D=n+1, G symmetric, G >= 0 PSD).  For a Boolean
assignment x in {0,1}^n the rank-one target is G(x)=[1;x][1;x]^T.

Affine constraints A(G)=a:
  * G_00 = 1;
  * Boolean/idempotence: G_ii = G_0i for every wire i;
  * gates (linear in G):
      AND  z=x&y :  G_0z = G_xy
      XOR  z=x^y :  G_0z = G_0x + G_0y - 2 G_xy
      OR   z=x|y :  G_0z = G_0x + G_0y - G_xy
      NOT  z=1-x :  G_0z = G_00 - G_0x
      MUX  z=a+s(b-a): G_0z = G_0a + G_sb - G_sa
  * pins G_0i = b (b in {0,1}).

For PSD G the substitution x_i=G_0i and S_ii=x_i(1-x_i),
S_ij=G_ij-x_i*x_j gives the exact bijection
    G = [[1, x^T],[x, x x^T + S]],   S >= 0,   x in [0,1]^n.
On rank-one G, x is Boolean and S=0.

Dual stress certificate
-----------------------
Given feasible targets G* and Omega = A*(y) = sum_k y_k C_k, if Omega >= 0
and <Omega,G*>=0 then every feasible G satisfies <Omega,G>=<y,a>=0; PSD
forces Omega G = 0, hence range(G) subset ker(Omega).  A kernel-dimension-1
stress therefore proves the rank-one target is the unique PSD completion.

Exact tests used
----------------
  * psd_rank_exact: rational LDL^T with zero-pivot row check;
  * exhaustive enumeration of all 2^n rank-one PSD completions (all rank-one
    PSD G with G_00=1 and G_ii=G_0i are Boolean, so this is exhaustive);
  * exact rational alternative completions (x,S) lifted to G, with exact
    constraint and PSD checks;
  * exact nullspace computation of the residual dual stress space
    annihilating all known feasible ranges (witnesses and alternatives);
  * deterministic exact bounded search for a rational PSD stress, plus
    explicit precomputed stress-matrix hints for two D>=6 instances (FA_11
    hint was found by approximate eigensolver exploration then rounded and
    SCALED TO AN EXACT INTEGER MATRIX; both hints are verified exactly here,
    not trusted numerically);
  * primal lower bound: every stress annihilates all feasible ranges, so its
    kernel dimension is at least the span dimension of exhibited feasible
    ranges; matching PSD stress gives exact minimum kernel dimension.

Run:  python psd_rigidity_toy.py > psd_rigidity_output.txt
"""

from __future__ import annotations

import itertools
import random
import time
from fractions import Fraction

# ---------------------------------------------------------------------------
# Exact linear algebra
# ---------------------------------------------------------------------------


def pairs(D):
    return [(i, j) for i in range(D) for j in range(i, D)]


def rref(rows, ncols):
    """Exact RREF over Fraction.  Returns (row-reduced rows, pivot columns)."""
    A = [[Fraction(x) for x in row] for row in rows]
    m = len(A)
    pivots = []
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
        pv = A[r][c]
        A[r] = [v / pv for v in A[r]]
        for i in range(m):
            if i != r and A[i][c] != 0:
                f = A[i][c]
                Ai = A[i]
                Ar = A[r]
                A[i] = [Ai[j] - f * Ar[j] for j in range(ncols)]
        pivots.append(c)
        r += 1
        if r == m:
            break
    return A, pivots


def nullspace(rows, ncols):
    """Basis of {x : rows * x = 0} over Fraction."""
    A, pivots = rref(rows, ncols)
    pivset = set(pivots)
    free = [c for c in range(ncols) if c not in pivset]
    basis = []
    for fc in free:
        v = [Fraction(0)] * ncols
        v[fc] = Fraction(1)
        for i, pc in enumerate(pivots):
            v[pc] = -A[i][fc]
        basis.append(v)
    return len(pivots), basis


def row_space_basis(vectors, ncols):
    """Independent basis of the row space of vectors (each length ncols)."""
    if not vectors:
        return []
    A, pivots = rref(vectors, ncols)
    return [A[i] for i in range(len(pivots))]


def vector_rank(vectors):
    if not vectors:
        return 0
    ncols = len(vectors[0])
    A, pivots = rref(vectors, ncols)
    return len(pivots)


def matrix_rank(M):
    return vector_rank(M)


def psd_rank(M):
    """Exact PSD test and rank via rational LDL^T without pivoting.

    For a symmetric matrix, Gaussian congruence elimination yields pivots.
    The matrix is PSD iff every pivot is >=0 and whenever a diagonal pivot is
    zero the remaining row/column entries are zero.  Returns (is_psd, rank).
    """
    n = len(M)
    A = [[Fraction(M[i][j]) for j in range(n)] for i in range(n)]
    rank = 0
    for k in range(n):
        if A[k][k] < 0:
            return False, None
        if A[k][k] == 0:
            for j in range(k + 1, n):
                if A[k][j] != 0:
                    return False, None
            continue
        rank += 1
        piv = A[k][k]
        for i in range(k + 1, n):
            if A[i][k] != 0:
                f = A[i][k] / piv
                for j in range(k + 1, n):
                    A[i][j] -= f * A[k][j]
    return True, rank


def mat_mul(A, B):
    n = len(A)
    m = len(B[0])
    klen = len(B)
    return [[sum(A[i][k] * B[k][j] for k in range(klen)) for j in range(m)] for i in range(n)]


def is_zero_matrix(A):
    return all(v == 0 for row in A for v in row)


def is_symmetric(A):
    n = len(A)
    return all(A[i][j] == A[j][i] for i in range(n) for j in range(i + 1, n))


def dict_to_matrix(D, d):
    M = [[Fraction(0)] * D for _ in range(D)]
    for (i, j), c in d.items():
        if i == j:
            M[i][i] += Fraction(c)
        else:
            M[i][j] += Fraction(c)
            M[j][i] += Fraction(c)
    return M


def sym_full_matrix(D, d):
    """Full symmetric matrix C with <C,G>_F = sum_{(i,j) in d} c_ij G_ij."""
    C = [[Fraction(0)] * D for _ in range(D)]
    for (i, j), c in d.items():
        c = Fraction(c)
        if i == j:
            C[i][i] += c
        else:
            C[i][j] += c / 2
            C[j][i] += c / 2
    return C


def constraint_span_y(Cm, Omega, D):
    """Find y with sum_k y_k Cm[k] = Omega exactly, or return None."""
    m = len(Cm)
    P = pairs(D)
    rows = []
    rhs = []
    for (i, j) in P:
        rows.append([Cm[k][0][i][j] for k in range(m)])
        rhs.append(Omega[i][j])
    # Solve rows * y = rhs.  RREF on augmented matrix.
    aug = [row + [rhs[t]] for t, row in enumerate(rows)]
    A, pivots = rref(aug, m + 1)
    # inconsistency if pivot in last column
    if m in pivots:
        return None
    y = [Fraction(0)] * m
    for i, pc in enumerate(pivots):
        if pc < m:
            y[pc] = A[i][m]
    # verify
    for (i, j) in P:
        val = sum(y[k] * Cm[k][0][i][j] for k in range(m))
        if val != Omega[i][j]:
            return None
    return y


# ---------------------------------------------------------------------------
# Exact bit lengths and formatting
# ---------------------------------------------------------------------------


def int_bits(a):
    return abs(a).bit_length()


def frac_bits(x):
    x = Fraction(x)
    return max(int_bits(x.numerator), int_bits(x.denominator))


def matrix_bits(M):
    return max((frac_bits(v) for row in M for v in row), default=0)


def constraints_bits(cons):
    b = 0
    for d, rhs in cons:
        for c in d.values():
            b = max(b, frac_bits(c))
        b = max(b, frac_bits(rhs))
    return b


def fmt(x):
    x = Fraction(x)
    return str(x.numerator) if x.denominator == 1 else f"{x.numerator}/{x.denominator}"


def fmt_vec(v):
    return "[" + ", ".join(fmt(x) for x in v) + "]"


def fmt_matrix(M):
    lines = []
    for row in M:
        lines.append("    [" + ", ".join(fmt(x) for x in row) + "]")
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# Boolean Gram instance builder
# ---------------------------------------------------------------------------


class Circuit:
    def __init__(self, name):
        self.name = name
        self.wires = []
        self.ops = []
        self.pins = []
        self.cons = []

    def add_wire(self, w):
        if w not in self.wires:
            self.wires.append(w)

    def and_(self, z, x, y):
        self.ops.append(("and", z, x, y))
        for w in (z, x, y):
            self.add_wire(w)

    def xor_(self, z, x, y):
        self.ops.append(("xor", z, x, y))
        for w in (z, x, y):
            self.add_wire(w)

    def or_(self, z, x, y):
        self.ops.append(("or", z, x, y))
        for w in (z, x, y):
            self.add_wire(w)

    def mux_(self, z, a, b, s):
        self.ops.append(("mux", z, a, b, s))
        for w in (z, a, b, s):
            self.add_wire(w)

    def not_(self, z, x):
        self.ops.append(("not", z, x))
        for w in (z, x):
            self.add_wire(w)

    def pin(self, w, val):
        self.pins.append((w, val))
        self.add_wire(w)

    def build(self):
        D = 1 + len(self.wires)
        self.D = D
        idx = {w: i + 1 for i, w in enumerate(self.wires)}
        cons = []

        def add(d, rhs=0):
            dd = {}
            for (i, j), c in d.items():
                if i > j:
                    i, j = j, i
                dd[(i, j)] = dd.get((i, j), Fraction(0)) + Fraction(c)
            dd = {k: v for k, v in dd.items() if v != 0}
            cons.append((dd, Fraction(rhs)))

        add({(0, 0): 1}, 1)
        for w in self.wires:
            i = idx[w]
            add({(i, i): 1, (0, i): -1}, 0)
        for op in self.ops:
            kind = op[0]
            if kind == "and":
                _, z, x, y = op
                zi, xi, yi = idx[z], idx[x], idx[y]
                add({(0, zi): 1, (xi, yi): -1}, 0)
            elif kind == "xor":
                _, z, x, y = op
                zi, xi, yi = idx[z], idx[x], idx[y]
                add({(0, zi): 1, (0, xi): -1, (0, yi): -1, (xi, yi): 2}, 0)
            elif kind == "or":
                _, z, x, y = op
                zi, xi, yi = idx[z], idx[x], idx[y]
                add({(0, zi): 1, (0, xi): -1, (0, yi): -1, (xi, yi): 1}, 0)
            elif kind == "mux":
                _, z, a, b, s = op
                zi, ai, bi, si = idx[z], idx[a], idx[b], idx[s]
                add({(0, zi): 1, (0, ai): -1, (si, bi): -1, (si, ai): 1}, 0)
            elif kind == "not":
                _, z, x = op
                zi, xi = idx[z], idx[x]
                add({(0, zi): 1, (0, xi): 1, (0, 0): -1}, 0)
        for w, val in self.pins:
            i = idx[w]
            add({(0, i): 1}, val)
        self.cons = cons
        return self

    def rank1_gram(self, assign):
        v = [Fraction(1)] + [Fraction(assign[w]) for w in self.wires]
        return [[v[i] * v[j] for j in range(self.D)] for i in range(self.D)]

    def satisfies(self, assign):
        G = self.rank1_gram(assign)
        for d, rhs in self.cons:
            val = sum(c * G[i][j] for (i, j), c in d.items())
            if val != rhs:
                return False
        return True

    def boolean_witnesses(self):
        out = []
        n = len(self.wires)
        for bits in itertools.product((0, 1), repeat=n):
            assign = dict(zip(self.wires, bits))
            if self.satisfies(assign):
                out.append(assign)
        return out


def gram_from_xS(D, wires, xdict, Sdict):
    """Lift fractional x in [0,1]^n and covariance S to G."""
    n = len(wires)
    idx = {w: i + 1 for i, w in enumerate(wires)}
    x = [Fraction(xdict[w]) for w in wires]
    S = [[Fraction(0)] * n for _ in range(n)]
    for i in range(n):
        S[i][i] = x[i] * (1 - x[i])
    for (w1, w2), v in Sdict.items():
        i, j = idx[w1] - 1, idx[w2] - 1
        S[i][j] += Fraction(v)
        S[j][i] += Fraction(v)
    G = [[Fraction(0)] * D for _ in range(D)]
    G[0][0] = Fraction(1)
    for i in range(n):
        G[0][i + 1] = G[i + 1][0] = x[i]
    for i in range(n):
        for j in range(n):
            G[i + 1][j + 1] = x[i] * x[j] + S[i][j]
    return G


# ---------------------------------------------------------------------------
# Problem container and constraints
# ---------------------------------------------------------------------------


class Problem:
    def __init__(self, name, family, D, cons, wires, targets, alts, r_bool_enum,
                 stress_hints=(), note=""):
        self.name = name
        self.family = family
        self.D = D
        self.cons = [(dict(d), Fraction(rhs)) for d, rhs in cons]
        self.wires = list(wires)
        self.targets = targets          # list of (label, Gram matrix)
        self.alts = alts                # list of (label, Gram matrix)
        self.r_bool_enum = r_bool_enum  # ceil(log2(#rank-one completions)) or metadata
        self.stress_hints = list(stress_hints)
        self.note = note


def check_constraints(cons, G):
    bad = 0
    for d, rhs in cons:
        val = sum(c * G[i][j] for (i, j), c in d.items())
        if val != rhs:
            bad += 1
    return bad == 0


def make_boolean_problem(name, family, builder_fn, alt_specs, r_bool_enum,
                         stress_hints=(), note=""):
    C = Circuit(name)
    builder_fn(C)
    C.build()
    D = C.D
    witnesses = C.boolean_witnesses()
    targets = []
    for w in witnesses:
        lab = "bool:" + "".join(str(w[x]) for x in C.wires)
        targets.append((lab, C.rank1_gram(w)))
    alts = []
    for lab, xdict, Sdict in alt_specs:
        G = gram_from_xS(D, C.wires, xdict, Sdict)
        alts.append((lab, G))
    return Problem(name, family, D, C.cons, C.wires, targets, alts, r_bool_enum,
                   stress_hints=stress_hints, note=note)


# --- Controls (general Gram matrices, not Boolean circuits) ----------------


def make_control_problems():
    probs = []
    # CT1: equilateral triangle simplex, all entries fixed; rank 2.
    D = 3
    Gsim = [[Fraction(1), Fraction(-1, 2), Fraction(-1, 2)],
            [Fraction(-1, 2), Fraction(1), Fraction(-1, 2)],
            [Fraction(-1, 2), Fraction(-1, 2), Fraction(1)]]
    cons = []
    for i in range(D):
        cons.append(({(i, i): 1}, 1))
    for i in range(D):
        for j in range(i + 1, D):
            cons.append(({(i, j): 1}, Fraction(-1, 2)))
    probs.append(Problem("CTRL_simplex3", "control_positive",
                         D, cons, [], [("simplex_G", Gsim)], [], 0,
                         note="all 6 entries pinned; unique rank-2 Gram; dual kernel dim=rank G=2"))

    # CT2: rank-2 boundary Gram unique while two entries are not pinned.
    D = 3
    Gbd = [[Fraction(1), 0, 0], [0, Fraction(1), 0], [0, 0, Fraction(0)]]
    cons = [({(0, 0): 1}, 1), ({(1, 1): 1}, 1), ({(2, 2): 1}, 0), ({(0, 1): 1}, 0)]
    probs.append(Problem("CTRL_boundary_unique3", "control_positive",
                         D, cons, [], [("known_G_rank2", Gbd)], [], 0,
                         note="G02,G12 free; G22=0 plus PSD forces row/col 2 zero; unique"))

    # CT3: deliberately flexible 2x2 with fixed diagonal and free off-diagonal.
    D = 2
    Gj = [[Fraction(1), Fraction(1)], [Fraction(1), Fraction(1)]]
    Gid = [[Fraction(1), Fraction(0)], [Fraction(0), Fraction(1)]]
    cons = [({(0, 0): 1}, 1), ({(1, 1): 1}, 1)]
    probs.append(Problem("CTRL_flexible2", "control_flexible",
                         D, cons, [], [("J_rank1", Gj)], [("identity_rank2", Gid)], 0,
                         note="diag fixed to 1, offdiag free; I_2 is a rank-2 rational completion"))
    return probs


# --- Boolean gadget and circuit problems -----------------------------------


def build_problems():
    probs = []

    # AND free
    def and_free(C):
        C.and_("z", "x", "y")
    probs.append(make_boolean_problem(
        "AND_free", "gadget", and_free,
        [("frac_half_rank2",
          {"z": Fraction(1, 2), "x": Fraction(1, 2), "y": Fraction(1, 2)},
          {("x", "y"): Fraction(1, 4), ("z", "x"): Fraction(1, 4), ("z", "y"): Fraction(1, 4)})],
        2))

    # AND pin z=1 (unique inverse)
    def and_z1(C):
        C.and_("z", "x", "y")
        C.pin("z", 1)
    probs.append(make_boolean_problem("AND_pin_z1", "gadget", and_z1, [], 0))

    # AND pin z=0
    def and_z0(C):
        C.and_("z", "x", "y")
        C.pin("z", 0)
    probs.append(make_boolean_problem(
        "AND_pin_z0", "gadget", and_z0,
        [("frac_half_rank2",
          {"z": 0, "x": Fraction(1, 2), "y": Fraction(1, 2)},
          {("x", "y"): Fraction(-1, 4)})],
        2))

    # XOR free
    def xor_free(C):
        C.xor_("z", "x", "y")
    probs.append(make_boolean_problem(
        "XOR_free", "gadget", xor_free,
        [("frac_half_rank4",
          {"z": Fraction(1, 2), "x": Fraction(1, 2), "y": Fraction(1, 2)},
          {("x", "y"): 0})],
        2))

    # XOR pin z=1
    def xor_z1(C):
        C.xor_("z", "x", "y")
        C.pin("z", 1)
    probs.append(make_boolean_problem(
        "XOR_pin_z1", "gadget", xor_z1,
        [("frac_half_rank2",
          {"z": 1, "x": Fraction(1, 2), "y": Fraction(1, 2)},
          {("x", "y"): Fraction(-1, 4)})],
        1))

    # XOR pin z=0
    def xor_z0(C):
        C.xor_("z", "x", "y")
        C.pin("z", 0)
    probs.append(make_boolean_problem(
        "XOR_pin_z0", "gadget", xor_z0,
        [("frac_half_rank2",
          {"z": 0, "x": Fraction(1, 2), "y": Fraction(1, 2)},
          {("x", "y"): Fraction(1, 4)})],
        1))

    # XOR pin x=1,y=0 (unique)
    # Exact kernel-1 integer stress hint from deterministic rational search.
    XOR_XY_HINT = [
        [12, -5, -7, 5],
        [-5, 5, 0, 0],
        [-7, 0, 7, -5],
        [5, 0, -5, 4],
    ]

    def xor_xy(C):
        C.xor_("z", "x", "y")
        C.pin("x", 1)
        C.pin("y", 0)
    probs.append(make_boolean_problem("XOR_pin_x1_y0", "gadget", xor_xy, [], 0,
                                      stress_hints=[XOR_XY_HINT]))

    # MUX free
    def mux_free(C):
        C.mux_("z", "a", "b", "s")
    probs.append(make_boolean_problem(
        "MUX_free", "gadget", mux_free,
        [("frac_half_rank5",
          {"z": Fraction(1, 2), "a": Fraction(1, 2), "b": Fraction(1, 2), "s": Fraction(1, 2)},
          {})],
        3))

    # MUX pin s=0,z=1
    def mux_s0_z1(C):
        C.mux_("z", "a", "b", "s")
        C.pin("s", 0)
        C.pin("z", 1)
    probs.append(make_boolean_problem(
        "MUX_pin_s0_z1", "gadget", mux_s0_z1,
        [("frac_b_half_rank2",
          {"z": 1, "a": 1, "b": Fraction(1, 2), "s": 0},
          {})],
        1))

    # MUX forward fully pinned a=1,b=0,s=1
    def mux_fwd(C):
        C.mux_("z", "a", "b", "s")
        C.pin("a", 1)
        C.pin("b", 0)
        C.pin("s", 1)
    probs.append(make_boolean_problem("MUX_forward_a1b0s1", "gadget", mux_fwd, [], 0))

    # Half-adder free
    def ha_free(C):
        C.xor_("s", "a", "b")
        C.and_("c", "a", "b")
    probs.append(make_boolean_problem(
        "HA_free", "adder", ha_free,
        [("frac_a_b_half_c_quarter_rank5",
          {"s": Fraction(1, 2), "a": Fraction(1, 2), "b": Fraction(1, 2), "c": Fraction(1, 4)},
          {("a", "b"): 0})],
        2))

    # Half-adder pin c=1 (unique inverse from carry)
    def ha_c1(C):
        C.xor_("s", "a", "b")
        C.and_("c", "a", "b")
        C.pin("c", 1)
    probs.append(make_boolean_problem("HA_pin_c1", "adder", ha_c1, [], 0))

    # Half-adder pin s=1,c=0
    def ha_s1c0(C):
        C.xor_("s", "a", "b")
        C.and_("c", "a", "b")
        C.pin("s", 1)
        C.pin("c", 0)
    probs.append(make_boolean_problem(
        "HA_pin_s1_c0", "adder", ha_s1c0,
        [("frac_a_b_half_rank2",
          {"s": 1, "a": Fraction(1, 2), "b": Fraction(1, 2), "c": 0},
          {("a", "b"): Fraction(-1, 4)})],
        1))

    # Half-adder forward a=b=1
    def ha_fwd(C):
        C.xor_("s", "a", "b")
        C.and_("c", "a", "b")
        C.pin("a", 1)
        C.pin("b", 1)
    probs.append(make_boolean_problem("HA_forward_a1b1", "adder", ha_fwd, [], 0))

    # Fixed-seed random pin controls on the half-adder (sampled from Python
    # random.Random(20261216), recorded explicitly for determinism).
    def mk_ha_pins(pinlist):
        def fn(C):
            C.xor_("s", "a", "b")
            C.and_("c", "a", "b")
            for w, v in pinlist:
                C.pin(w, v)
        return fn
    for nm, pinlist, rbe in [
        ("RAND_HA_pin_a1s0", [("a", 1), ("s", 0)], 0),
        ("RAND_HA_pin_b1c0", [("b", 1), ("c", 0)], 0),
        ("RAND_HA_pin_a1s1", [("a", 1), ("s", 1)], 0),
        ("RAND_HA_pin_s1", [("s", 1)], 1),
    ]:
        probs.append(make_boolean_problem(nm, "random_pin_control",
                                          mk_ha_pins(pinlist), [], rbe,
                                          note="fixed-seed random pin control on half-adder"))

    # Full adder pins s=1, cout=1 (wires: t,a,b,u,v,cin,s,cout)
    # Precomputed exact integer stress hint (approximate eigensolver discovery,
    # rounded/scaled, then exactly verified in this script).
    FA11_HINT = [
        [156, -14, -2, -2, -2, -3, -18, -124, -8],
        [-14, 12, 0, 0, 0, 0, 14, 0, 0],
        [-2, 0, 2, 0, 0, 0, 0, 0, 0],
        [-2, 0, 0, 2, 0, 0, 0, 0, 0],
        [-2, 0, 0, 0, 2, 3, 0, 0, 0],
        [-3, 0, 0, 0, 3, 8, 0, 0, 0],
        [-18, 14, 0, 0, 0, 0, 18, 0, 0],
        [-124, 0, 0, 0, 0, 0, 0, 124, 0],
        [-8, 0, 0, 0, 0, 0, 0, 0, 8],
    ]

    def full_adder(C):
        C.xor_("t", "a", "b")
        C.and_("u", "a", "b")
        C.and_("v", "t", "cin")
        C.xor_("s", "t", "cin")
        C.or_("cout", "u", "v")

    def fa_11(C):
        full_adder(C)
        C.pin("s", 1)
        C.pin("cout", 1)
    probs.append(make_boolean_problem("FA_pin_s1_cout1", "adder", fa_11, [], 0,
                                      stress_hints=[FA11_HINT],
                                      note="hint stress from approximate discovery; exact verified"))

    # Complete pinned tiny circuit 1: 2-bit add-1, unique Boolean and PSD.
    # Wire order: s0, x0, s1, x1, c1; pins s0=0,s1=1.
    # Precomputed exact integer stress hint from rational search + scaling.
    ADD1_HINT = [
        [8, 0, -5, -3, -2, 0],
        [0, 2, 0, 0, 0, 0],
        [-5, 0, 5, 0, 2, 0],
        [-3, 0, 0, 3, 0, 0],
        [-2, 0, 2, 0, 1, 0],
        [0, 0, 0, 0, 0, 2],
    ]

    def circ_add1(C):
        C.not_("s0", "x0")
        C.xor_("s1", "x1", "x0")
        C.and_("c1", "x1", "x0")
        C.pin("s0", 0)
        C.pin("s1", 1)
    probs.append(make_boolean_problem("CIRC_add1_2bit", "circuit", circ_add1, [], 0,
                                      stress_hints=[ADD1_HINT],
                                      note="x0,x1 unknown; output pins determine both; unique Boolean and PSD"))

    # Complete pinned tiny circuit 2: XOR+NOT+AND selection, unique Boolean,
    # but explicit rank-2 fractional PSD completion exists.
    def circ_sel(C):
        C.xor_("z", "x", "y")
        C.not_("n", "y")
        C.and_("w", "x", "n")
        C.pin("z", 1)
        C.pin("w", 0)
    probs.append(make_boolean_problem(
        "CIRC_sel_unique_bool_flex", "circuit", circ_sel,
        [("frac_half_rank2",
          {"z": 1, "x": Fraction(1, 2), "y": Fraction(1, 2), "n": Fraction(1, 2), "w": 0},
          {("x", "y"): Fraction(-1, 4), ("x", "n"): Fraction(-1, 4), ("y", "n"): Fraction(1, 4)})],
        0,
        note="unique Boolean witness but non-unique PSD completion: stopping-rule instance"))

    probs.extend(make_control_problems())
    return probs


# ---------------------------------------------------------------------------
# Dual stress space and exact search
# ---------------------------------------------------------------------------


def full_constraint_mats(cons, D):
    return [(sym_full_matrix(D, d), rhs) for d, rhs in cons]


def dual_space_annihilating(Cm, vecs, D):
    """Matrices Omega = sum y_k C_k annihilating all vectors in vecs.

    Returns (Omega_basis, y_basis, dim_y_solution, dim_Omega_space).
    Only independent nonzero Omega matrices are kept.
    """
    m = len(Cm)
    rows = []
    for w in vecs:
        for i in range(D):
            rows.append([sum(Cm[k][0][i][j] * w[j] for j in range(D)) for k in range(m)])
    rank_y, y_sol = nullspace(rows, m)
    omega_basis = []
    y_basis = []
    flats = []
    for y in y_sol:
        O = [[sum(y[k] * Cm[k][0][i][j] for k in range(m)) for j in range(D)] for i in range(D)]
        if is_zero_matrix(O):
            continue
        flat = [O[i][j] for (i, j) in pairs(D)]
        if vector_rank(flats + [flat]) > len(flats):
            flats.append(flat)
            omega_basis.append(O)
            y_basis.append(y)
    return omega_basis, y_basis, len(y_sol), rank_y


def reduced_face_affine_dim(Cm, Omega, D):
    """Dimension of affine space of symmetric G supported on K=ker(Omega).

    Any feasible G with Omega G=0 has range(G) subset K=ker(Omega), so
    G = U H U^T with H symmetric k x k (k=dim K).  Returns (k, rank_H, dim_H,
    unique_flag, Kbasis).
    """
    rankO, Kbasis = nullspace(Omega, D)
    k = len(Kbasis)
    Hpairs = pairs(k)
    Nk = len(Hpairs)
    rows = []
    for (C, rhs) in Cm:
        row = []
        for (a, b) in Hpairs:
            ua = Kbasis[a]
            ub = Kbasis[b]
            val = sum(ua[i] * C[i][j] * ub[j] for i in range(D) for j in range(D))
            if a != b:
                val *= 2
            row.append(val)
        rows.append(row + [rhs])
    A, piv = rref(rows, Nk + 1)
    # consistency: G* is feasible, so augmented system is consistent.
    # rank of coefficient part:
    coeff_piv = [p for p in piv if p < Nk]
    dim_H = Nk - len(coeff_piv)
    return k, len(coeff_piv), dim_H, (dim_H == 0), Kbasis


def combine_mats(basis, coeff):
    if not basis:
        return []
    D = len(basis[0])
    p = len(basis)
    return [[sum(coeff[k] * basis[k][i][j] for k in range(p)) for j in range(D)] for i in range(D)]


def coeff_candidates(p, seed):
    """Deterministic small integer coefficient candidates (scaled covers Q)."""
    cands = []
    seen = set()

    def add(t):
        if all(c == 0 for c in t):
            return
        # normalize up to POSITIVE scaling for dedup only; sign is kept because
        # PSD is not invariant under Omega -> -Omega.
        g = 0
        for c in t:
            g = abs(c) if g == 0 else __import__("math").gcd(g, abs(c))
        if g > 1:
            t = tuple(c // g for c in t)
        if t not in seen:
            seen.add(t)
            cands.append(t)

    if p == 0:
        return []
    if p <= 3:
        R = 4
        for t in itertools.product(range(-R, R + 1), repeat=p):
            add(t)
    elif p == 4:
        R = 2
        for t in itertools.product(range(-R, R + 1), repeat=p):
            add(t)
    elif p == 5:
        for t in itertools.product((-1, 0, 1), repeat=p):
            add(t)
    rng = random.Random(seed)
    for _ in range(4000):
        t = tuple(rng.randint(-6, 6) for _ in range(p))
        add(t)
    return cands


def max_rank_upper_over_span(basis, D):
    """Exact upper bound on rank of any matrix in the linear span of basis.

    For p<=3 we evaluate at the grid {0,...,D}^p.  Any (r+1)-minor (if it were
    nonzero) has degree <= r+1 <= D in each variable and must vanish on a grid
    of D+1 values per variable only if it is identically zero (Combinatorial
    Nullstellensatz / degree bound).  Hence the maximum rank observed on the
    grid equals the maximum rank over the whole span.  For p>3 we return the
    trivial bound D.
    """
    p = len(basis)
    if p == 0:
        return 0
    if p > 3:
        return D
    vals = list(range(0, D + 1))
    best = 0
    for coeff in itertools.product(vals, repeat=p):
        if all(c == 0 for c in coeff):
            continue
        O = combine_mats(basis, [Fraction(c) for c in coeff])
        rk = matrix_rank(O)
        if rk > best:
            best = rk
    return best


def find_stress(Cm, Omega_basis, y_basis, hints, D, lb_kernel, seed):
    """Search for PSD stress Omega in the annihilating dual space.

    Returns dict with best stress (minimum kernel dimension found), source.
    Zero matrix is always feasible (PSD) and has kernel dimension D.
    """
    zero = [[Fraction(0)] * D for _ in range(D)]
    best = {"kd": D, "rank": 0, "Omega": zero, "source": "zero_trivial"}
    if lb_kernel >= D:
        return best

    # 1) direct stress-matrix hints
    for hi, H in enumerate(hints):
        H = [[Fraction(v) for v in row] for row in H]
        if len(H) != D or not is_symmetric(H):
            continue
        ok, rk = psd_rank(H)
        if ok:
            kd = D - rk
            if kd < best["kd"]:
                best = {"kd": kd, "rank": rk, "Omega": H, "source": f"hint{hi}"}
            if best["kd"] == lb_kernel:
                return best

    # 2) deterministic small coefficient search
    for ci, coeff in enumerate(coeff_candidates(len(Omega_basis), seed)):
        O = combine_mats(Omega_basis, [Fraction(c) for c in coeff])
        ok, rk = psd_rank(O)
        if ok:
            kd = D - rk
            if kd < best["kd"]:
                best = {"kd": kd, "rank": rk, "Omega": O,
                        "source": f"coeff:{list(coeff)}"}
                if best["kd"] == lb_kernel:
                    return best
    return best


# ---------------------------------------------------------------------------
# Analysis
# ---------------------------------------------------------------------------


def analyze_problem(P):
    D = P.D
    t0 = time.perf_counter()
    Cm = full_constraint_mats(P.cons, D)
    m = len(P.cons)
    N = len(pairs(D))
    # affine rank
    A = []
    b = []
    pair_index = {p: i for i, p in enumerate(pairs(D))}
    for d, rhs in P.cons:
        row = [Fraction(0)] * N
        for (i, j), c in d.items():
            row[pair_index[(i, j)]] += c
        A.append(row)
        b.append(rhs)
    _, pivA = rref(A, N)
    rankA = len(pivA)
    affdim = N - rankA

    # verify targets and alternatives
    target_ranks = []
    for lab, G in P.targets:
        assert is_symmetric(G), (P.name, lab, "target not symmetric")
        assert check_constraints(P.cons, G), (P.name, lab, "target violates constraints")
        ok, rk = psd_rank(G)
        assert ok, (P.name, lab, "target not PSD")
        target_ranks.append((lab, rk))

    alt_info = []
    for lab, G in P.alts:
        okc = check_constraints(P.cons, G)
        okp, rk = psd_rank(G)
        assert is_symmetric(G)
        # an alternative must actually differ from all targets
        differs = all(G != T for _, T in P.targets)
        assert okc, (P.name, lab, "alternative violates constraints")
        assert okp, (P.name, lab, "alternative not PSD")
        assert differs, (P.name, lab, "alternative equals a target")
        alt_info.append({"label": lab, "rank": rk, "G": G})

    # span of ranges of all known feasible completions
    range_vecs = []
    for lab, G in P.targets:
        cols = [[G[i][j] for i in range(D)] for j in range(D)]
        range_vecs.extend(cols)
    for ai in alt_info:
        G = ai["G"]
        cols = [[G[i][j] for i in range(D)] for j in range(D)]
        range_vecs.extend(cols)
    rbasis = row_space_basis(range_vecs, D)
    k_span = len(rbasis)

    # residual dual stress space annihilating all known feasible ranges
    Om_basis, y_basis, dim_y_sol, rank_y = dual_space_annihilating(Cm, rbasis, D)
    # (dim of matrix space = len(Om_basis); dim_y_sol can be larger only if
    #  there are linear dependencies among the constraint matrices)
    # Any matrix in the dual space has rank <= dual_rank_ub, so any PSD stress
    # has kernel dimension >= D - dual_rank_ub.  Together with k_span:
    dual_rank_ub = max_rank_upper_over_span(Om_basis, D)
    lb_dual = D - dual_rank_ub
    lb_kernel = max(k_span, lb_dual)
    stress = find_stress(Cm, Om_basis, y_basis, P.stress_hints, D, lb_kernel,
                         seed=20261216 + D * 97 + m * 13)
    best_kd = stress["kd"]
    exact_kd = (best_kd == lb_kernel)
    min_kd = best_kd if exact_kd else None

    Omega = stress["Omega"]
    has_nonzero_stress = not is_zero_matrix(Omega)
    y_sol = None
    stress_annihilates = True
    if has_nonzero_stress:
        y_sol = constraint_span_y(Cm, Omega, D)
        assert y_sol is not None, (P.name, "stress not in constraint span")
        # independent exact checks: PSD, Omega*target=0 for all known G
        okp, rk = psd_rank(Omega)
        assert okp and rk == stress["rank"]
        for lab, G in P.targets:
            OG = mat_mul(Omega, G)
            assert is_zero_matrix(OG), (P.name, "stress does not annihilate target", lab)
        for ai in alt_info:
            OG = mat_mul(Omega, ai["G"])
            assert is_zero_matrix(OG), (P.name, "stress does not annihilate alt")
        # verify y reconstruction
        rec = [[sum(y_sol[k] * Cm[k][0][i][j] for k in range(m)) for j in range(D)] for i in range(D)]
        assert rec == Omega
    else:
        assert k_span == D or stress["source"] == "zero_trivial"
        # if k_span == D, primal span forces every dual stress to be zero.

    # uniqueness verdict
    has_alt = len(alt_info) > 0
    multi_bool = len(P.targets) > 1
    reduced_info = None
    if has_nonzero_stress:
        reduced_info = reduced_face_affine_dim(Cm, Omega, D)
    if has_nonzero_stress and stress["rank"] == D - 1:
        # kernel dimension 1 cert
        unique_psd = True
        verdict = "UNIQUE PSD COMPLETION (exact kernel-1 stress certificate)"
    elif (has_nonzero_stress and reduced_info is not None and reduced_info[3]
          and not has_alt and not multi_bool):
        # kernel dimension k>1, but affine constraints restricted to Sym(K)
        # have dimension 0, so G* is still the unique PSD completion in that face
        unique_psd = True
        verdict = (f"UNIQUE PSD COMPLETION (stress face K dim {reduced_info[0]}; "
                   f"reduced affine dim {reduced_info[2]} on Sym(K))")
    else:
        unique_psd = False
        if has_alt or multi_bool:
            reasons = []
            if multi_bool:
                reasons.append(f"{len(P.targets)} rank-one completions")
            if has_alt:
                reasons.append("explicit fractional/higher-rank alternative")
            verdict = "NOT UNIQUE (" + "; ".join(reasons) + ")"
        elif has_nonzero_stress:
            verdict = "UNRESOLVED (stress kernel>1; no alternative found)"
        else:
            verdict = "UNRESOLVED (no nonzero stress and no alternative found)"

    # if only one target and no alt and no nonzero stress but k_span==D, cannot
    # happen for rank-one target (k_span=1), so guard anyway.

    elapsed = time.perf_counter() - t0
    bits = {
        "constraints": constraints_bits(P.cons),
        "alt": max((matrix_bits(ai["G"]) for ai in alt_info), default=0),
        "stress": matrix_bits(Omega) if has_nonzero_stress else 0,
        "y": max((frac_bits(v) for v in y_sol), default=0) if y_sol else 0,
    }
    return {
        "P": P, "D": D, "m": m, "N": N, "rankA": rankA, "affdim": affdim,
        "num_bool": len(P.targets), "target_ranks": target_ranks,
        "alt_info": alt_info, "k_span": k_span, "Om_dim": len(Om_basis),
        "dual_rank_ub": dual_rank_ub, "lb_dual": lb_dual,
        "dim_y_sol": dim_y_sol, "rank_y": rank_y, "lb_kernel": lb_kernel,
        "stress": stress, "best_kd": best_kd, "exact_kd": exact_kd,
        "min_kd": min_kd, "has_nonzero_stress": has_nonzero_stress,
        "y_sol": y_sol, "unique_psd": unique_psd, "verdict": verdict,
        "reduced_info": reduced_info, "bits": bits, "elapsed": elapsed,
    }


# ---------------------------------------------------------------------------
# Self-tests and main
# ---------------------------------------------------------------------------


def selftests():
    print("Section 0. Exact-algebra self-tests")
    print("-" * 78)
    tests = [
        ([[1, 0], [0, 1]], True, 2),
        ([[1, 1], [1, 1]], True, 1),
        ([[1, 2], [2, 1]], False, None),
        ([[1, 0, 0], [0, 0, 0], [0, 0, 2]], True, 2),
        ([[1, 0, 1], [0, 0, 0], [1, 0, 1]], True, 1),
        ([[0, 1], [1, 0]], False, None),
        ([[Fraction(1), Fraction(1, 2)], [Fraction(1, 2), Fraction(1)]], True, 2),
        ([[Fraction(1), Fraction(1, 2)], [Fraction(1, 2), Fraction(1, 2)]], True, 2),
        ([[Fraction(1), Fraction(1, 2)], [Fraction(1, 2), Fraction(0)]], False, None),
        ([[2, -1, 0], [-1, 2, -1], [0, -1, 2]], True, 3),
        ([[0, 0, 0], [0, 0, 0], [0, 0, 0]], True, 0),
    ]
    for idx, (M, want_ok, want_rk) in enumerate(tests):
        ok, rk = psd_rank(M)
        assert ok == want_ok and rk == want_rk, (idx, ok, rk, want_ok, want_rk)
    print(f"  exact LDL PSD/rank tests: {len(tests)}/{len(tests)} passed")

    # nullspace / RREF sanity
    rows = [[1, 2, 3], [2, 4, 6], [0, 1, 1]]
    rank, ns = nullspace(rows, 3)
    assert rank == 2 and len(ns) == 1
    v = ns[0]
    assert all(sum(r[i] * v[i] for i in range(3)) == 0 for r in rows)
    rb = row_space_basis([[1, 2, 3], [2, 4, 6], [0, 1, 1]], 3)
    assert len(rb) == 2
    print("  exact RREF/nullspace/row-space tests: 2/2 passed")

    # rank-one Boolean witness self-check on free gadgets: compare to truth tables
    def direct(fn, inputs):
        out = []
        for bits in itertools.product((0, 1), repeat=len(inputs)):
            a = dict(zip(inputs, bits))
            out.append((a, fn(a)))
        return out

    C = Circuit("selftest_and"); C.and_("z", "x", "y"); C.build()
    w = C.boolean_witnesses()
    assert len(w) == 4 and all(x["z"] == x["x"] * x["y"] for x in w)
    C = Circuit("selftest_xor"); C.xor_("z", "x", "y"); C.build()
    w = C.boolean_witnesses()
    assert len(w) == 4 and all(x["z"] == (x["x"] ^ x["y"]) for x in w)
    C = Circuit("selftest_ha"); C.xor_("s", "a", "b"); C.and_("c", "a", "b"); C.build()
    w = C.boolean_witnesses()
    assert len(w) == 4 and all((x["s"], x["c"]) == (x["a"] ^ x["b"], x["a"] & x["b"]) for x in w)
    C = Circuit("selftest_mux"); C.mux_("z", "a", "b", "s"); C.build()
    w = C.boolean_witnesses()
    assert len(w) == 8 and all(x["z"] == (x["b"] if x["s"] else x["a"]) for x in w)
    print("  rank-one Boolean truth-table checks (AND/XOR/HA/MUX): passed")
    print()


def main():
    t_start = time.perf_counter()
    print("PSD rigidity toy study (Priority 5, CODEX_NEXT_IDEAS_6.md)")
    print("=" * 78)
    print("Command: python psd_rigidity_toy.py")
    print("Exact arithmetic: Python fractions.Fraction; no float PSD verdicts.")
    print("Scope: finite toy instances, D<=9 (main gadget table D<=5).")
    print("No O(n^(1/3)) algorithm, no ECDLP claim; see option document.")
    print()
    selftests()

    problems = build_problems()
    results = []
    for P in problems:
        results.append(analyze_problem(P))

    # ------------------------------------------------------------------
    # Section 1: per-instance summaries
    # ------------------------------------------------------------------
    print("Section 1. Per-instance exact results")
    print("-" * 78)
    for R in results:
        P = R["P"]
        print(f"[{P.name}] family={P.family} D={R['D']} wires={P.wires if P.wires else '[]'}")
        print(f"  constraints m={R['m']}  symmetric vars N={R['N']}  rank(A)={R['rankA']}  affine_dim={R['affdim']}")
        print(f"  rank-one/Boolean completions={R['num_bool']}  r_bool_enum={P.r_bool_enum} (2^r={2 ** P.r_bool_enum})")
        if R["num_bool"] <= 8:
            print("  target labels=" + ", ".join(lab for lab, _ in P.targets))
        print(f"  span dim of known feasible ranges k_span={R['k_span']}  (primal lower bound on stress kernel dim)")
        print(f"  residual dual space annihilating known ranges: dim_Omega={R['Om_dim']}, dim_y_solution={R['dim_y_sol']}, rank_y_eqs={R['rank_y']}")
        print(f"  max rank upper bound over residual dual span={R['dual_rank_ub']} -> dual kernel lower bound={R['lb_dual']}")
        st = R["stress"]
        if R["has_nonzero_stress"]:
            print(f"  exact PSD stress: found source={st['source']} rank={st['rank']} kernel_dim={st['kd']}")
            print(f"  stress in constraint span: yes (y multipliers length {R['m']}, verified sum y_k C_k = Omega)")
            print(f"  stress annihilates all targets/alts: yes")
        else:
            print(f"  exact PSD stress: only trivial Omega=0 (no nonzero stress found; k_span=D={R['D']})")
            print(f"  kernel_dim of Omega=0 is D={R['D']}")
        if R["exact_kd"]:
            print(f"  minimum stress kernel dimension = {R['min_kd']} (exact: lower bound max(k_span,dual_rank_bound) matches stress)")
        else:
            print(f"  minimum stress kernel dimension: bounds {R['lb_kernel']} <= min_kdim <= {R['best_kd']} (not fully matched)")
        if R["reduced_info"] is not None:
            kk, rkH, dimH, uniq, _ = R["reduced_info"]
            print(f"  stress face reduction: dim K=ker(Omega)={kk}, rank constraints on Sym(K)={rkH}, reduced affine dim={dimH}")
        for ai in R["alt_info"]:
            print(f"  alternative {ai['label']}: exact constraints=yes PSD=yes rank={ai['rank']}")
        print(f"  bit lengths: constraints={R['bits']['constraints']} alt={R['bits']['alt']} stress={R['bits']['stress']} y={R['bits']['y']}")
        print(f"  verdict: {R['verdict']}")
        if P.note:
            print(f"  note: {P.note}")
        print()

    # ------------------------------------------------------------------
    # Section 2: exact alternative PSD completions
    # ------------------------------------------------------------------
    print("Section 2. Exact alternative PSD completions (all entries rational)")
    print("-" * 78)
    for R in results:
        P = R["P"]
        for ai in R["alt_info"]:
            print(f"[{P.name}] alternative {ai['label']} rank={ai['rank']} (wires={P.wires})")
            print(fmt_matrix(ai["G"]))
            print()

    # ------------------------------------------------------------------
    # Section 3: exact rational dual stress certificates
    # ------------------------------------------------------------------
    print("Section 3. Exact rational dual stress certificates (PSD Omega in span of constraints)")
    print("-" * 78)
    for R in results:
        P = R["P"]
        if R["has_nonzero_stress"]:
            st = R["stress"]
            print(f"[{P.name}] source={st['source']} rank={st['rank']} kernel_dim={st['kd']} y_bits={R['bits']['y']} stress_bits={R['bits']['stress']}")
            print("  y multipliers = " + fmt_vec(R["y_sol"]))
            print(fmt_matrix(st["Omega"]))
            print()

    # ------------------------------------------------------------------
    # Section 4: cost/precision table
    # ------------------------------------------------------------------
    print("Section 4. Size, precision, and Boolean-enumeration cost table")
    print("-" * 78)
    hdr = ("name", "D", "n", "m", "rankA", "affdim", "#bool", "r_bool", "k_span", "min_kdim", "stress_rank", "alt_rank", "bits(c/a/s/y)")
    print(f"{hdr[0]:<26}{hdr[1]:>3}{hdr[2]:>3}{hdr[3]:>4}{hdr[4]:>6}{hdr[5]:>7}{hdr[6]:>6}{hdr[7]:>7}{hdr[8]:>7}{hdr[9]:>9}{hdr[10]:>12}{hdr[11]:>9}  {hdr[12]}")
    for R in results:
        P = R["P"]
        n_wires = len(P.wires)
        min_k = str(R["min_kd"]) if R["exact_kd"] else f"[{R['lb_kernel']},{R['best_kd']}]"
        stress_rank = str(R["stress"]["rank"]) if R["has_nonzero_stress"] else "0(triv)"
        alt_rank = ",".join(str(ai["rank"]) for ai in R["alt_info"]) if R["alt_info"] else "-"
        b = R["bits"]
        bitstr = f"{b['constraints']}/{b['alt']}/{b['stress']}/{b['y']}"
        print(f"{P.name:<26}{R['D']:>3}{n_wires:>3}{R['m']:>4}{R['rankA']:>6}{R['affdim']:>7}{R['num_bool']:>6}{P.r_bool_enum:>7}{R['k_span']:>7}{min_k:>9}{stress_rank:>12}{alt_rank:>9}  {bitstr}")
    print()
    print("Column meanings: "
          "relaxation D=n_wires+1; symmetric vars N=D(D+1)/2; r_bool=ceil(log2(#rank-one completions)) "
          "enumeration exponent; bits(c/a/s/y)=max numerator/denominator bit length of constraint data, "
          "alternative matrix, stress matrix, certificate y.  For zero stress bits=0.")
    print()
    print("Section 5. Accounting mapping (toy measurement; no asymptotic claim)")
    print("-" * 78)
    total_problem_time = sum(R["elapsed"] for R in results)
    print(f"  sum of per-instance exact analysis time = {total_problem_time:.3f} s")
    print("  C_formulation: build m affine constraints on N symmetric entries; sizes D,n,m,rankA above.")
    print("  C_dual       : nullspace of dual equations in m unknowns plus rational stress search (dim_Omega above).")
    print("  C_PSD        : exact LDL PSD/rank checks on D x D rational matrices (no floating solver).")
    print("  C_cert       : exact y multipliers/stress verification; bit lengths in bits(s/y) above.")
    print("  C_recovery   : exact rational alternative/witness extraction; if r_bool Boolean params remain,")
    print("                 add 2^r_bool enumeration (r_bool column); PSD face freedom is continuous when")
    print("                 an alternative exists, so Boolean enumeration alone does not remove it.")
    print("  Stopping rule: persistent flexible completions in pinned circuits trigger stop (see CIRC_sel).")
    elapsed = time.perf_counter() - t_start
    print(f"\nruntime_internal_sec = {elapsed:.6f}")


if __name__ == "__main__":
    main()
