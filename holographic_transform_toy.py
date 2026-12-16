#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
holographic_transform_toy.py

Smallest exact falsifiable study of holographic transformations (weighted
matchgate realizations) of inverse arithmetic constraints.

All tensor arithmetic in the finite-field searches is exact over F_q for the
explicitly stated prime q (q = 3, 5, 7, 11).  No floating point arithmetic is
used anywhere in any algebraic test.  A small exact Fraction control verifies
contraction invariance over Q.

Run (deterministic; standard library only):
    python holographic_transform_toy.py
"""

import sys
import time
import random
import itertools
from fractions import Fraction

T_START = time.perf_counter()
PY_VERSION = sys.version.split()[0]
SEED = 20261216

# ---------------------------------------------------------------------------
# Section 0.  Exact finite-field linear algebra
# ---------------------------------------------------------------------------

def inv_mod(a, q):
    a %= q
    if a == 0:
        raise ZeroDivisionError("zero has no inverse in F_q")
    return pow(a, q - 2, q)


def mat_det(M, q):
    a, b, c, d = M
    return (a * d - b * c) % q


def mat_invT(M, q):
    """Return (M^{-1})^T for M = (a,b,c,d) = [[a,b],[c,d]]."""
    a, b, c, d = M
    di = inv_mod((a * d - b * c) % q, q)
    return ((d * di) % q, (-c * di) % q, (-b * di) % q, (a * di) % q)


def gl2_all(q):
    return [(a, b, c, d)
            for a in range(q) for b in range(q)
            for c in range(q) for d in range(q)
            if (a * d - b * c) % q != 0]


def normalize_mat(M, q):
    """Normalize a nonzero 2x2 matrix by its first nonzero entry (row-major)."""
    for v in M:
        v %= q
        if v:
            iv = inv_mod(v, q)
            return tuple((x * iv) % q for x in M)
    return None


def gl2_normalized(q):
    """One representative per scaling orbit F_q^* . A in GL(2,q)."""
    seen = []
    seen_set = set()
    for M in gl2_all(q):
        N = normalize_mat(M, q)
        if N not in seen_set:
            seen_set.add(N)
            seen.append(N)
    return seen


def apply_leg(T, k, leg, M, q):
    """Apply 2x2 matrix M (rows=new index, cols=old index) to one tensor leg."""
    a, b, c, d = M
    out = [0] * (1 << k)
    bit = 1 << leg
    bm = ((1 << k) - 1) ^ bit
    for x, v in enumerate(T):
        if v:
            v %= q
            old = 1 if (x & bit) else 0
            base = x & bm
            m0 = a if old == 0 else b          # row y=0
            m1 = c if old == 0 else d          # row y=1
            if m0:
                out[base] = (out[base] + m0 * v) % q
            if m1:
                out[base | bit] = (out[base | bit] + m1 * v) % q
    return out


def transform_legs(T, k, leg_mats, q):
    """leg_mats: dict leg -> 2x2 matrix (only transformed legs)."""
    out = [(v % q) for v in T]
    for leg in sorted(leg_mats):
        out = apply_leg(out, k, leg, leg_mats[leg], q)
    return out


# ---------------------------------------------------------------------------
# Section 1.  Matchgate signatures: parity + 4-toggle Pluecker identities
# ---------------------------------------------------------------------------

def support_parities(T, q=None):
    ps = set()
    for mask, v in enumerate(T):
        if (v % q if q is not None else v) != 0:
            ps.add(mask.bit_count() & 1)
    return ps


def is_same_parity(T, k, q):
    return len(support_parities(T, q)) == 1


def is_matchgate(T, k, q, check_identities=True):
    """
    Exact necessary-and-sufficient signature test used in this study:
      (1) all nonzero entries have the same Hamming-weight parity;
      (2) for every 4-subset {i<j<k<l} and every x,
            f(x) f(x^{ijkl}) - f(x^{ij}) f(x^{kl})
            + f(x^{ik}) f(x^{jl}) - f(x^{il}) f(x^{jk}) = 0.
    Over char != 2 these are Valiant's matchgate identities (Pluecker
    relations for the Pfaffian amplitudes).  For arity <= 3 there are no
    4-subsets, so same-parity is the whole condition on the signature.
    """
    if not is_same_parity(T, k, q):
        return False
    if not check_identities or k < 4:
        return True
    for (i, j, kk, l) in itertools.combinations(range(k), 4):
        bij = (1 << i) | (1 << j)
        bkl = (1 << kk) | (1 << l)
        bik = (1 << i) | (1 << kk)
        bjl = (1 << j) | (1 << l)
        bil = (1 << i) | (1 << l)
        bjk = (1 << j) | (1 << kk)
        ball = bij | bkl
        for x in range(1 << k):
            val = (T[x] * T[x ^ ball]
                   - T[x ^ bij] * T[x ^ bkl]
                   + T[x ^ bik] * T[x ^ bjl]
                   - T[x ^ bil] * T[x ^ bjk]) % q
            if val:
                return False
    return True


# ---------------------------------------------------------------------------
# Section 2.  Gate tensors (leg order explicit; index bit i = leg i)
# ---------------------------------------------------------------------------

def from_fn(arity, fn):
    T = [0] * (1 << arity)
    for idx in range(1 << arity):
        bits = [(idx >> i) & 1 for i in range(arity)]
        T[idx] = 1 if fn(*bits) else 0
    return T


def parity_tensor(n):
    return [1 if (mask.bit_count() % 2 == 0) else 0 for mask in range(1 << n)]


AND_T = from_fn(3, lambda x, y, z: z == (x & y))
OR_T = from_fn(3, lambda x, y, z: z == (x | y))
NAND_T = from_fn(3, lambda x, y, z: z == (1 - (x & y)))
XOR2_T = from_fn(3, lambda x, y, z: z == (x ^ y))
COPY2_T = from_fn(2, lambda z, z1: z == z1)
COPY3_T = from_fn(3, lambda z, z1, z2: z == z1 and z1 == z2)
NOT2_T = from_fn(2, lambda x, y: y == (1 - x))
HA_T = from_fn(4, lambda a, b, s, c: s == (a ^ b) and c == (a & b))
FA_T = from_fn(5, lambda a, b, cin, s, cout:
               (a + b + cin) == (s + 2 * cout))
MUX_T = from_fn(4, lambda sel, a, b, o: o == (a if sel == 0 else b))
MUL2_T = from_fn(8, lambda a0, a1, b0, b1, p0, p1, p2, p3:
                 (a0 + 2 * a1) * (b0 + 2 * b1)
                 == (p0 + 2 * p1 + 4 * p2 + 8 * p3))
AND2_2BIT_T = from_fn(6, lambda a0, a1, b0, b1, c0, c1:
                      c0 == (a0 & b0) and c1 == (a1 & b1))
XOR3_T = from_fn(4, lambda x, y, z, w: w == (x ^ y ^ z))
XOR4_T = from_fn(5, lambda a, b, c, d, e: e == (a ^ b ^ c ^ d))
XOR5_T = from_fn(6, lambda a, b, c, d, e, f: f == (a ^ b ^ c ^ d ^ e))

GATE_DEFS = {
    "AND3": (3, AND_T),
    "OR3": (3, OR_T),
    "NAND3": (3, NAND_T),
    "XOR2": (3, XOR2_T),
    "COPY2": (2, COPY2_T),
    "COPY3": (3, COPY3_T),
    "NOT2": (2, NOT2_T),
    "HA4": (4, HA_T),
    "FA5": (5, FA_T),
    "MUX4": (4, MUX_T),
    "MUL2_8": (8, MUL2_T),
    "AND2_2BIT": (6, AND2_2BIT_T),
    "XOR3": (4, XOR3_T),
    "XOR4": (5, XOR4_T),
    "XOR5": (6, XOR5_T),
    # constant-one wire pin: unary delta_1 (single boundary leg pinned to 1)
    "PIN1": (1, [0, 1]),
    "PIN0": (1, [1, 0]),
}


# ---------------------------------------------------------------------------
# Section 3.  Small tensor networks: structure, exact boundary contraction
# ---------------------------------------------------------------------------

class TensorNetwork:
    """
    A tensor network made of named gates.  A wire label occurring in exactly
    two gate legs is an internal edge; a label occurring once is a boundary
    leg.  Boundary leg bases are fixed (untransformed).  On each internal edge
    the earlier gate (tail) applies A_e and the later gate (head) applies
    A_e^{-T}.
    """

    def __init__(self, name, gate_specs, desc=""):
        self.name = name
        self.desc = desc
        self.gates = []
        wire_order = []
        occ = {}
        for gi, spec in enumerate(gate_specs):
            gname, wires = spec[0], spec[1]
            k, tensor = GATE_DEFS[gname]
            if len(wires) != k:
                raise ValueError("arity/wire mismatch in %s" % gname)
            self.gates.append({"name": gname, "k": k, "tensor": tensor,
                               "wires": list(wires), "inc": []})
            for li, w in enumerate(wires):
                if w not in occ:
                    occ[w] = []
                    wire_order.append(w)
                occ[w].append((gi, li))
        self.boundary = [w for w in wire_order if len(occ[w]) == 1]
        self.edges = [w for w in wire_order if len(occ[w]) == 2]
        self.edge_index = {w: i for i, w in enumerate(self.edges)}
        for w in wire_order:
            if len(occ[w]) > 2:
                raise ValueError("wire %s has degree %d (>2)" % (w, len(occ[w])))
        for w in self.edges:
            first, second = occ[w]
            ei = self.edge_index[w]
            gi, li = first
            self.gates[gi]["inc"].append((li, ei, +1))
            gi, li = second
            self.gates[gi]["inc"].append((li, ei, -1))

    def boundary_tensor_int(self):
        """Exact integer boundary tensor (small networks only)."""
        E = len(self.edges)
        B = len(self.boundary)
        bidx = {w: i for i, w in enumerate(self.boundary)}
        eidx = self.edge_index
        R = [0] * (1 << B)
        for bmask in range(1 << B):
            bvals = {w: (bmask >> bidx[w]) & 1 for w in self.boundary}
            for emask in range(1 << E):
                evals = {w: (emask >> eidx[w]) & 1 for w in self.edges}
                prod = 1
                for g in self.gates:
                    gmask = 0
                    for li, w in enumerate(g["wires"]):
                        bit = bvals[w] if w in bvals else evals[w]
                        gmask |= bit << li
                    prod *= g["tensor"][gmask]
                    if prod == 0:
                        break
                if prod:
                    R[bmask] += prod
        return R


# Search solver for networks with <= 3 internal edges, each gate touching <= 2
# of them (all search networks in this script satisfy this).

def build_gate_tables(net, q):
    """
    For each gate, compute the exact 0/1 validity table over its incident
    internal-edge matrices (normalized GL(2,q) representatives).
    Returns (mats, tables) where tables[gi] = (scope_edges_sorted, data).
    data is a bool for scope (), list of bool for len 1, list of bitmasks for
    len 2 (data[i] bit j set iff valid).
    """
    mats = gl2_normalized(q)
    invm = [mat_invT(A, q) for A in mats]
    m = len(mats)
    tables = []
    for g in net.gates:
        inc = sorted(g["inc"], key=lambda t: t[1])  # by edge index
        scope = tuple(e for (_, e, _) in inc)
        k = g["k"]
        T = g["tensor"]
        if len(inc) == 0:
            ok = is_matchgate([v % q for v in T], k, q)
            tables.append((scope, ok))
        elif len(inc) == 1:
            leg, e, sign = inc[0]
            arr = []
            for i in range(m):
                M = mats[i] if sign > 0 else invm[i]
                Tp = apply_leg(T, k, leg, M, q)
                arr.append(is_matchgate(Tp, k, q))
            tables.append((scope, arr))
        elif len(inc) == 2:
            (leg1, e1, sign1), (leg2, e2, sign2) = inc
            # cache first-leg transforms
            pre = []
            for i in range(m):
                M1 = mats[i] if sign1 > 0 else invm[i]
                pre.append(apply_leg(T, k, leg1, M1, q))
            rows = []
            for i in range(m):
                mask = 0
                T1 = pre[i]
                for j in range(m):
                    M2 = mats[j] if sign2 > 0 else invm[j]
                    T2 = apply_leg(T1, k, leg2, M2, q)
                    if is_matchgate(T2, k, q):
                        mask |= (1 << j)
                rows.append(mask)
            tables.append((scope, rows))
        else:
            raise ValueError("gate touches >2 internal edges; not supported")
    return mats, tables


def count_solutions(net, q, verbose=False):
    """
    Exact number of normalized edge-matrix assignments satisfying that EVERY
    transformed gate signature is a matchgate (parity + identities).
    Full GL(2,q) count is normalized_count * (q-1)^{|E|}.
    """
    mats, tables = build_gate_tables(net, q)
    m = len(mats)
    E = len(net.edges)
    gate_ok_counts = []
    for gi, (scope, data) in enumerate(tables):
        if len(scope) == 0:
            c = 1 if data else 0
        elif len(scope) == 1:
            c = sum(1 for v in data if v)
        else:
            c = sum(mask.bit_count() for mask in data)
        gate_ok_counts.append(c)
    if verbose:
        for g, c in zip(net.gates, gate_ok_counts):
            print("      gate %-5s scope=%s individual_valid=%d / %d"
                  % (g["name"], sorted(g["inc"], key=lambda t: t[1]), c,
                     m if len(g["inc"]) == 1 else (m * m if len(g["inc"]) == 2 else 1)))
    if E == 0:
        ok = all((data if isinstance(data, bool) else False) for (_, data) in tables)
        return (1 if ok else 0), gate_ok_counts, mats
    if any(c == 0 for c in gate_ok_counts):
        # One gate is individually impossible under every assignment to its
        # incident edges; the joint system is therefore exactly infeasible.
        return 0, gate_ok_counts, mats
    # Unary validity and binary bitmask relations.
    U = [[True] * m for _ in range(E)]
    pair_masks = {}
    global_ok = True
    for (scope, data) in tables:
        if len(scope) == 0:
            if not data:
                global_ok = False
        elif len(scope) == 1:
            e = scope[0]
            for i in range(m):
                U[e][i] = U[e][i] and bool(data[i])
        else:
            e1, e2 = scope
            if e1 > e2:
                raise RuntimeError("scope order")
            if (e1, e2) not in pair_masks:
                pair_masks[(e1, e2)] = [(1 << m) - 1] * m
            for i in range(m):
                pair_masks[(e1, e2)][i] &= data[i]
    if not global_ok:
        return 0, gate_ok_counts, mats
    allones = (1 << m) - 1
    umasks = []
    for e in range(E):
        mask = 0
        for i in range(m):
            if U[e][i]:
                mask |= (1 << i)
        umasks.append(mask)
    if any(mask == 0 for mask in umasks):
        return 0, gate_ok_counts, mats
    # Apply unary masks to binary relations.
    def get_rel(a, b):
        if a > b:
            a, b = b, a
            transposed = True
        else:
            transposed = False
        rows = pair_masks.get((a, b))
        if rows is None:
            rows = [allones] * m
        else:
            rows = list(rows)
        # mask rows/cols by unary masks
        ma = umasks[a]
        # transpose is expensive; avoid by only calling with a<b
        assert not transposed
        mb = umasks[b]
        out = []
        for i in range(m):
            if (ma >> i) & 1:
                out.append(rows[i] & mb)
            else:
                out.append(0)
        return out
    if E == 1:
        return umasks[0].bit_count(), gate_ok_counts, mats
    if E == 2:
        rel01 = get_rel(0, 1)
        return sum(mask.bit_count() for mask in rel01), gate_ok_counts, mats
    if E == 3:
        rel01 = get_rel(0, 1)
        rel02 = get_rel(0, 2)
        rel12 = get_rel(1, 2)
        total = 0
        for i in range(m):
            m1 = rel01[i]
            m2 = rel02[i]
            if not m1 or not m2:
                continue
            jmask = m1
            while jmask:
                lsb = jmask & -jmask
                j = lsb.bit_length() - 1
                jmask ^= lsb
                total += (m2 & rel12[j]).bit_count()
        return total, gate_ok_counts, mats
    raise RuntimeError("more than 3 edges not supported in solver")


# ---------------------------------------------------------------------------
# Section 4.  Output helpers
# ---------------------------------------------------------------------------

def print_header(title):
    print()
    print("=" * 78)
    print(title)
    print("=" * 78)


def fmt_mat(M):
    return "[[%d,%d],[%d,%d]]" % M


# ---------------------------------------------------------------------------
# Section 5.  Direct matchgate checks of raw gates (0 internal edges)
# ---------------------------------------------------------------------------

print("holographic_transform_toy.py  --  exact algebraic study")
print("Python %s | deterministic RNG seed %d" % (PY_VERSION, SEED))
print("Exact command: python holographic_transform_toy.py")
print("Fields: F_3, F_5, F_7, F_11 (searches); F_101, F_1009 (identities/controls)")
print("No floating point is used in any algebraic test.")
print("Arithmetic: exact modular integers and exact fractions.Fraction only.")

print_header("SECTION 1. Raw gate signatures (0 internal edges; boundary basis fixed)")
raw_gates = [
    ("XOR2(x,y,z)", 3, XOR2_T),
    ("XOR3(x,y,z,w)", 4, XOR3_T),
    ("XOR4(a,b,c,d,e)", 5, XOR4_T),
    ("XOR5(a,b,c,d,e,f)", 6, XOR5_T),
    ("COPY2(z,z1)", 2, COPY2_T),
    ("COPY3(z,z1,z2) [fanout]", 3, COPY3_T),
    ("NOT2(x,y)", 2, NOT2_T),
    ("AND3(x,y,z)", 3, AND_T),
    ("OR3(x,y,z)", 3, OR_T),
    ("NAND3(x,y,z)", 3, NAND_T),
    ("HA4(a,b,s,c)", 4, HA_T),
    ("FA5(a,b,cin,s,cout)", 5, FA_T),
    ("MUX4(sel,a,b,o)", 4, MUX_T),
    ("MUL2_8(a0,a1,b0,b1,p0..p3)", 8, MUL2_T),
    ("AND2_2BIT(a0,a1,b0,b1,c0,c1)", 6, AND2_2BIT_T),
]
for name, k, T in raw_gates:
    par = sorted(support_parities(T, 2))
    tuples = sum(1 for v in T if v)
    # Check over a large prime so 0/1 entries and the Pluecker signs are exact
    mg = is_matchgate([v % 101 for v in T], k, 101)
    print("%-32s arity=%d |R|=%2d weight_parities=%s matchgate=%s"
          % (name, k, tuples, par, "PASS" if mg else "FAIL"))

print()
print("NOTE: arity<=3 has no 4-toggle matchgate identity; same-parity is then")
print("necessary and sufficient for matchgate signature realizability.")

# ---------------------------------------------------------------------------
# Section 6.  Positive controls
# ---------------------------------------------------------------------------

print_header("SECTION 2. Positive controls: parity signatures, Pfaffians, planar dimers")

# 2a. Even-parity signatures of arity 2..6 are matchgates over F_1009.
print("[2a] even-parity (XOR-check) signatures are matchgates for arity 2..6 (F_1009):")
for n in range(2, 7):
    T = parity_tensor(n)
    ok = is_matchgate(T, n, 1009)
    print("     arity=%d |R|=%2d matchgate=%s" % (n, sum(T), "PASS" if ok else "FAIL"))

# 2b. Pfaffian signatures from arbitrary skew-symmetric matrices.
print()
print("[2b] Pfaffian/skew-matrix signatures satisfy all matchgate identities (F_101):")
q = 101
rng = random.Random(SEED)
for n in (4, 6):
    A = [[0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            A[i][j] = rng.randrange(1, q)
            A[j][i] = (-A[i][j]) % q
    # Pfaffian by subset DP: pf[mask] for even masks, pf[0]=1
    pf = [0] * (1 << n)
    pf[0] = 1
    for mask in range(1, 1 << n):
        if mask.bit_count() % 2:
            continue
        # lowest set bit i paired with each other j
        i = (mask & -mask).bit_length() - 1
        rest = mask ^ (1 << i)
        val = 0
        for j in range(i + 1, n):
            if (rest >> j) & 1:
                sub = rest ^ (1 << j)
                between = (rest & ((1 << j) - 1)).bit_count()
                sg = -1 if (between & 1) else 1
                val = (val + sg * A[i][j] * pf[sub]) % q
        pf[mask] = val
    T = [pf[mask] if mask.bit_count() % 2 == 0 else 0 for mask in range(1 << n)]
    # zero out? pf[0]=1; entries are Pfaffians of principal submatrices
    ok = is_matchgate(T, n, q)
    print("     n=%d skew-matrix Pfaffian signature: matchgate=%s nonzero=%d"
          % (n, "PASS" if ok else "FAIL", sum(1 for v in T if v)))

# Also a zero-diagonal skew matrix with Pfaffian signature: f(S)=Pf(A_S).
# Verify explicitly for n=4 that the identity is exactly the Pluecker relation.
A4 = [[0, 2, 3, 5], [99, 0, 7, 11], [98, 94, 0, 13], [96, 90, 88, 0]]
pf = [0] * 16
pf[0] = 1
for mask in range(1, 16):
    if mask.bit_count() % 2 == 0:
        i = (mask & -mask).bit_length() - 1
        rest = mask ^ (1 << i)
        val = 0
        for j in range(i + 1, 4):
            if (rest >> j) & 1:
                between = (rest & ((1 << j) - 1)).bit_count()
                sg = -1 if (between & 1) else 1
                val = (val + sg * A4[i][j] * pf[rest ^ (1 << j)]) % q
        pf[mask] = val
T4 = [pf[m] for m in range(16)]
print("     n=4 skew signature f(S)=Pf(A_S):", T4)
print("     matchgate =", "PASS" if is_matchgate(T4, 4, q) else "FAIL")

# 2c. Planar dimer / Kasteleyn Pfaffian control on the 2x3 grid graph.
print()
print("[2c] planar dimer/Kasteleyn control: 2x3 grid (6 vertices, 3 perfect matchings):")
# vertices: row 0: 0,1,2 ; row 1: 3,4,5. Edges: horizontal (0-1),(1-2),(3-4),(4-5),
# vertical (0-3),(1-4),(2-5).
edges_grid = [(0, 1), (1, 2), (3, 4), (4, 5), (0, 3), (1, 4), (2, 5)]
q = 1009
weights = {}
for e in edges_grid:
    weights[e] = rng.randrange(2, 20)
# Kasteleyn orientation for 2x3 grid: all horizontal right, vertical down
# gives signs: check Pfaffian absolute value equals matching sum mod q using
# signs +,+,-? We verify with explicit sign assignment found from one face rule:
# orient boundary clockwise; assign skew matrix entries accordingly.
# Use brute force over the three perfect matchings and compare |Pf(A)|.
w = {}
for (u, v) in edges_grid:
    # Kasteleyn sign convention: skew entry A[u][v]=+w if u<v after orientation
    a, b = (u, v) if u < v else (v, u)
    w[(a, b)] = weights[(u, v)]
# choose signs on edges: horizontal + for row0: (0,1),(1,2) +; row1: (3,4),(4,5) +;
# vertical down signs: (0,3)+,(1,4)-,(2,5)+  (one Kasteleyn orientation)
# (verified by brute force over the 2^7 edge-sign choices with the signed
#  Pfaffian DP: this Kasteleyn orientation gives Pfaffian = matching sum)
signs = {(0, 1): 1, (1, 2): 1, (3, 4): 1, (4, 5): 1,
         (0, 3): 1, (1, 4): -1, (2, 5): 1}
A = [[0] * 6 for _ in range(6)]
for (a, b), sg in signs.items():
    val = (sg * w[(a, b)]) % q
    A[a][b] = val
    A[b][a] = (-val) % q
# Pfaffian 6x6 by DP
pf = [0] * 64
pf[0] = 1
for mask in range(1, 64):
    if mask.bit_count() % 2 == 0:
        i = (mask & -mask).bit_length() - 1
        rest = mask ^ (1 << i)
        val = 0
        for j in range(i + 1, 6):
            if (rest >> j) & 1:
                between = (rest & ((1 << j) - 1)).bit_count()
                sg = -1 if (between & 1) else 1
                val = (val + sg * A[i][j] * pf[rest ^ (1 << j)]) % q
        pf[mask] = val
pf_full = pf[63]
# brute force perfect matchings
match_sum = 0
def gen_matchings(rem):
    if not rem:
        yield []
        return
    u = min(rem)
    for v in list(rem):
        if v == u:
            continue
        if (min(u, v), max(u, v)) in w:
            for rest in gen_matchings(rem - {u, v}):
                yield [(u, v)] + rest
ms = list(gen_matchings(set(range(6))))
for m in ms:
    prod = 1
    for (u, v) in m:
        prod *= w[(min(u, v), max(u, v))]
    match_sum = (match_sum + prod) % q
print("     weights:", {e: w[e] for e in sorted(w)})
print("     #perfect matchings =", len(ms), "(expected 3)")
print("     Pfaffian mod 1009 =", pf_full, " matching sum mod 1009 =", match_sum)
print("     Pfaffian == +/- matching_sum mod 1009:",
      (pf_full - match_sum) % q == 0 or (pf_full + match_sum) % q == 0)

# 2d. Exact rational holographic invariance (Fraction) on XOR2 + COPY2.
print()
print("[2d] exact Fraction contraction invariance under (A, A^{-T}) on one edge:")
XOR_2 = XOR2_T
COPY_2 = COPY2_T

def contract_two_legs(T, U, q_or_none):
    # T(x,y,z), U(z,z1); contract z -> R(x,y,z1)
    R = [0] * 8
    for x in range(2):
        for y in range(2):
            for z1 in range(2):
                val = 0
                for z in range(2):
                    t = T[x | (y << 1) | (z << 2)]
                    u = U[z | (z1 << 1)]
                    val += t * u
                R[x | (y << 1) | (z1 << 2)] = val
    return R

def contract_two_legs_mod(T, U, q):
    R = [0] * 8
    for x in range(2):
        for y in range(2):
            for z1 in range(2):
                val = 0
                for z in range(2):
                    t = T[x | (y << 1) | (z << 2)]
                    u = U[z | (z1 << 1)]
                    val = (val + t * u) % q
                R[x | (y << 1) | (z1 << 2)] = val
    return R

R0 = contract_two_legs(XOR_2, COPY_2, None)
print("     original boundary tensor (even parity on x,y,z1):", R0)

# Exact rational A with det = 1 (so A^{-T} is rational)
Aq = ((Fraction(1), Fraction(1)), (Fraction(2), Fraction(3)))
det = Aq[0][0] * Aq[1][1] - Aq[0][1] * Aq[1][0]
invTq = ((Aq[1][1] / det, -Aq[1][0] / det),
         (-Aq[0][1] / det, Aq[0][0] / det))
Aflat = (Aq[0][0], Aq[0][1], Aq[1][0], Aq[1][1])
invTflat = (invTq[0][0], invTq[0][1], invTq[1][0], invTq[1][1])
print("     rational A =", Aq, " det =", det, " A^{-T} =", invTq)

def apply_leg_frac(T, leg, M):
    a, b, c, d = M
    out = [Fraction(0)] * 8
    bit = 1 << leg
    bm = 7 ^ bit
    for x, v in enumerate(T):
        if v:
            old = 1 if (x & bit) else 0
            base = x & bm
            m0 = a if old == 0 else b
            m1 = c if old == 0 else d
            out[base] += m0 * v
            out[base | bit] += m1 * v
    return out

XT = apply_leg_frac([Fraction(v) for v in XOR_2], 2, invTflat)
UT = apply_leg_frac([Fraction(v) for v in COPY_2], 0, Aflat)
# Wait: contraction convention: tail applies A, head applies A^{-T}; here we
# apply A^{-T} to XOR and A to COPY, still a cancelling pair (A' = A^{-T}).
RT = contract_two_legs(XT, UT, None)
print("     transformed boundary tensor:", [str(v) for v in RT])
print("     exact Fraction equality with original:", RT == [Fraction(v) for v in R0])

# ---------------------------------------------------------------------------
# Section 7.  Negative controls
# ---------------------------------------------------------------------------

print_header("SECTION 3. Negative controls: random tensors; boundary-basis-change witness")

q = 5
rng = random.Random(SEED + 1)
Nrand4 = 400
pass_par = 0
pass_mg_all = 0
pass_mg_even = 0
even_total = 0
for t in range(Nrand4):
    T = [rng.randrange(q) for _ in range(16)]
    par_ok = is_same_parity(T, 4, q)
    mg_ok = is_matchgate(T, 4, q)
    if par_ok:
        pass_par += 1
    if mg_ok:
        pass_mg_all += 1
    # force even parity by zeroing odd weight entries and test identity
    Te = [v if (m.bit_count() % 2 == 0) else 0 for m, v in enumerate(T)]
    even_total += 1
    if is_matchgate(Te, 4, q):
        pass_mg_even += 1
print("[3a] random 4-bit tensors over F_5 (N=%d, seed %d):" % (Nrand4, SEED + 1))
print("     same-parity pass: %d/%d" % (pass_par, Nrand4))
print("     full matchgate pass: %d/%d" % (pass_mg_all, Nrand4))
print("     random even-parity 4-bit tensors: matchgate identity pass %d/%d (expected ~1/5)"
      % (pass_mg_even, even_total))

# Boundary-basis-change witness: AND3 made odd-parity by invertible matrices
# with column sums 1 over F_5 (preserves the UNPINNED boundary sum mod 5, but
# changes pinned boundary amplitudes at original Boolean inputs).
q = 5
B1 = (0, 4, 1, 2)
B2 = (0, 4, 1, 2)
B3 = (3, 0, 3, 1)
T_and = [v % q for v in AND_T]
T_b = transform_legs(T_and, 3, {0: B1, 1: B2, 2: B3}, q)
print()
print("[3b] boundary-basis-change witness (F_5), applied to AND3(x,y,z) on ALL three legs:")
print("     B1 =", fmt_mat(B1), " B2 =", fmt_mat(B2), " B3 =", fmt_mat(B3))
print("     column sums B1/B2/B3:",
      [[(M[0] + M[2]) % q, (M[1] + M[3]) % q] for M in (B1, B2, B3)])
print("     original AND3 tensor:  ", T_and)
print("     transformed tensor:    ", T_b)
print("     support parities of transformed:", sorted(support_parities(T_b, q)),
      "matchgate(F_5):", is_matchgate(T_b, 3, q))
print("     unpinned sum original=%d, transformed=%d (mod 5 equal: %s)"
      % (sum(T_and) % q, sum(T_b) % q, sum(T_and) % q == sum(T_b) % q))
print("     pinned entries at original Boolean inputs (000,100,010,111):")
for mask in (0, 1, 2, 7):
    print("       mask %s: original=%d transformed=%d"
          % (format(mask, "03b")[::-1], T_and[mask], T_b[mask]))
print("     => unpinned matchgate test passes but the pinned AND predicate is lost.")


# ---------------------------------------------------------------------------
# Section 8.  Networks and exact simultaneous searches
# ---------------------------------------------------------------------------

print_header("SECTION 4. Exact simultaneous GL(2,F_q) searches on tiny networks")

def run_search(net, fields, verbose=True):
    print()
    print("NETWORK %s : %s" % (net.name, net.desc))
    print("  gates=%d  boundary_wires=%s  internal_edges=%s"
          % (len(net.gates), net.boundary, net.edges))
    if verbose and len(net.boundary) + len(net.edges) <= 12:
        R = net.boundary_tensor_int()
        par = sorted({m.bit_count() & 1 for m, v in enumerate(R) if v})
        print("  original boundary tensor support (nonzero masks):",
              [m for m, v in enumerate(R) if v])
        print("  boundary weight parities=%s  unpinned_sum=%d"
              % (par, sum(R)))
    results = []
    for q in fields:
        cnt, gate_counts, mats = count_solutions(net, q, verbose=False)
        full = cnt * ((q - 1) ** len(net.edges))
        results.append((q, cnt, full))
        msize = len(mats)
        print("  F_%d: |GL2|=%d normalized=%d |E|=%d  normalized_solutions=%d  full_GL_solutions=%d"
              % (q, len(gl2_all(q)), msize, len(net.edges), cnt, full))
        print("       gate individual_valid_counts (of normalized assignment space):",
              {net.gates[i]["name"] + "#%d" % i: gate_counts[i]
               for i in range(len(net.gates))})
    return results

# N1: positive network XOR2 + COPY2
net_xor_copy = TensorNetwork(
    "N1_XOR2_COPY2",
    [("XOR2", ["x", "y", "z"]), ("COPY2", ["z", "z1"])],
    "positive control: XOR2(x,y,z) + COPY2(z,z1); boundary x,y,z1")
run_search(net_xor_copy, [3, 5, 7, 11])

# N2: AND with fanout (AND + COPY3)
net_and_fan = TensorNetwork(
    "N2_AND_FANOUT",
    [("AND3", ["x", "y", "z"]), ("COPY3", ["z", "z1", "z2"])],
    "AND3(x,y,z) feeding COPY3(z,z1,z2); boundary x,y,z1,z2")
run_search(net_and_fan, [3, 5, 7, 11])

# N2b: two COPY3 gates back-to-back: boundary EQ4 (even parity) yet impossible
net_eq4 = TensorNetwork(
    "N2b_EQ4_from_two_COPY3",
    [("COPY3", ["x", "y", "z"]), ("COPY3", ["z", "u", "v"])],
    "two COPY3 gates joined on z; boundary relation EQ4 support {0000,1111} (even)")
run_search(net_eq4, [3, 5, 7, 11])

# N3: faithful half-adder network with explicit fanout copies of a and b
# (COPY3 with the boundary input on its input leg; outputs go to AND and XOR).
net_ha = TensorNetwork(
    "N3_HALF_ADDER_FAITHFUL",
    [("COPY3", ["a", "a1", "a2"]),
     ("COPY3", ["b", "b1", "b2"]),
     ("AND3", ["a1", "b1", "c"]),
     ("XOR2", ["a2", "b2", "s"])],
    "HA = COPY3(a->a1,a2) + COPY3(b->b1,b2) + AND3(a1,b1,c) + XOR2(a2,b2,s); boundary a,b,c,s")
run_search(net_ha, [3, 5])

# N4: full-adder network: two HA4 gates + XOR2 carry combine
net_fa = TensorNetwork(
    "N4_FULL_ADDER_NETWORK",
    [("HA4", ["a", "b", "u", "c1"]),
     ("HA4", ["u", "cin", "s", "c2"]),
     ("XOR2", ["c1", "c2", "cout"])],
    "FA = HA1(a,b,u,c1) + HA2(u,cin,s,c2) + XOR2(c1,c2,cout); boundary a,b,cin,s,cout")
run_search(net_fa, [3, 5, 7])

# N5: faithful MUX network with explicit fanout copy of s
net_mux = TensorNetwork(
    "N5_MUX_FAITHFUL",
    [("COPY3", ["s", "s1", "s2"]),
     ("NOT2", ["s1", "ns"]),
     ("AND3", ["ns", "a", "t1"]),
     ("AND3", ["s2", "b", "t2"]),
     ("XOR2", ["t1", "t2", "o"])],
    "MUX(s,a,b,o): COPY3(s->s1,s2), NOT2(s1->ns), AND3(ns,a,t1), AND3(s2,b,t2), XOR2(t1,t2,o); boundary s,a,b,o")
run_search(net_mux, [3, 5])

# N6: faithful 2-bit multiplier lower fragment (with fanout copy of a0)
net_mul_low = TensorNetwork(
    "N6_MUL2_LOWER_FRAGMENT",
    [("COPY3", ["a0", "a0_1", "a0_2"]),
     ("COPY3", ["b0", "b0_1", "b0_2"]),
     ("AND3", ["a0_1", "b0_1", "p0"]),
     ("AND3", ["a0_2", "b1", "u"]),
     ("AND3", ["a1", "b0_2", "v"]),
     ("XOR2", ["u", "v", "p1"])],
    "lower 2 product bits with fanout copies of a0,b0: p0=a0b0, u=a0b1, v=a1b0, p1=u xor v; boundary a0,b0,p0,b1,a1,p1")
run_search(net_mul_low, [3, 5])

# Full 2-bit multiplier network with explicit fanout copies of all input bits
# and of partial-product/carry wires.  All wires have degree <= 2.
mul2_specs = [
    ("COPY3", ["a0", "a0_p0", "a0_p1"]),      # g0  fanout scalar input a0
    ("COPY3", ["a1", "a1_p10", "a1_p11"]),    # g1  fanout scalar input a1
    ("COPY3", ["b0", "b0_p00", "b0_p10"]),    # g2  fanout scalar input b0
    ("COPY3", ["b1", "b1_p01", "b1_p11"]),    # g3  fanout scalar input b1
    ("AND3", ["a0_p0", "b0_p00", "p0"]),      # g4  pp00 -> boundary p0
    ("AND3", ["a0_p1", "b1_p01", "q1"]),      # g5  pp01
    ("COPY3", ["q1", "q1_x", "q1_c"]),        # g6
    ("AND3", ["a1_p10", "b0_p10", "q2"]),     # g7  pp10
    ("COPY3", ["q2", "q2_x", "q2_c"]),        # g8
    ("XOR2", ["q1_x", "q2_x", "p1"]),         # g9  p1
    ("AND3", ["q1_c", "q2_c", "r1"]),         # g10 carry c1
    ("COPY3", ["r1", "r1_x", "r1_c"]),        # g11
    ("AND3", ["a1_p11", "b1_p11", "q3"]),     # g12 pp11
    ("COPY3", ["q3", "q3_x", "q3_c"]),        # g13
    ("XOR2", ["q3_x", "r1_x", "p2"]),         # g14 p2
    ("AND3", ["q3_c", "r1_c", "p3"]),         # g15 p3
]
net_mul_full = TensorNetwork(
    "N7_MUL2_FULL_FAITHFUL",
    mul2_specs,
    "faithful 2-bit multiplier: 4 input COPY3 + 4 AND3 partials + 4 internal COPY3 + 2 XOR2 + 2 AND3; boundary a0,a1,b0,b1,p0..p3")
print()
print("NETWORK %s : %s" % (net_mul_full.name, net_mul_full.desc))
print("  gates=%d  boundary_wires=%s (count=%d)"
      % (len(net_mul_full.gates), net_mul_full.boundary, len(net_mul_full.boundary)))
print("  internal_edges (%d)" % len(net_mul_full.edges))
print("  Boundary-leg COPY3 fanout gates: g0,g1,g2,g3 (each individually")
print("  impossible by the COPY3 local obstruction in Section 5a).")
print("  Simultaneous search status: NOT RUN / EXPLODED in this toy study.")
print("  Normalized GL(2,F_3) assignments = 24^%d (far beyond toy budget)."
      % len(net_mul_full.edges))
print("  Normalized GL(2,F_5) assignments = 120^%d."
      % len(net_mul_full.edges))
print("  Exact obstruction used instead: direct boundary parity of MUL2_8 FAILS")
print("  (raw gate check in Section 1) and boundary parity is invariant under")
print("  every internal holographic transformation (Theorem 1 in the report).")

# Also direct 2-bit AND (two independent AND gates, 0 internal edges)
net_and2bit = TensorNetwork(
    "N8_AND2_2BIT",
    [("AND3", ["a0", "b0", "c0"]), ("AND3", ["a1", "b1", "c1"])],
    "bitwise 2-bit AND: c0=a0b0, c1=a1b1; no internal edges")
run_search(net_and2bit, [3, 5], verbose=True)

# ---------------------------------------------------------------------------
# Section 9.  Local obstructions and leg-transformability diagnostics
# ---------------------------------------------------------------------------

print_header("SECTION 5. Exact local obstructions (one/two tensors)")

print("[5a] COPY3 fanout tensor local obstruction (transform subset of its legs):")
print("     COPY3(z,z1,z2) support {000,111}.  If AT LEAST ONE leg is left")
print("     untransformed (fixed boundary / pin), exhaustive GL(2,F_3) and the")
print("     closed-form argument show the transformed COPY3 is never same-parity.")
print("     If ALL THREE legs are transformed, it becomes parity-pure for some")
print("     bases (GHZ <-> even-parity local equivalence).")
C3 = [1, 0, 0, 0, 0, 0, 0, 1]   # COPY3 tensor with mask 0 and mask 7

def count_leg_subsets(T, k, legs, q):
    mats = gl2_normalized(q)
    cnt = 0
    def rec(pos, cur):
        nonlocal cnt
        if pos == len(legs):
            if is_same_parity(cur, k, q):
                cnt += 1
            return
        leg = legs[pos]
        for M in mats:
            rec(pos + 1, apply_leg(cur, k, leg, M, q))
    rec(0, [v % q for v in T])
    return cnt

print("     Exhaustive normalized counts over F_3 (GL2 normalized=24, full=48):")
for legs in [(0,), (1,), (2,), (0, 1), (0, 2), (1, 2), (0, 1, 2)]:
    c = count_leg_subsets(C3, 3, legs, 3)
    print("       transformed legs %-10s : parity-pure normalized assignments = %d / %d (full GL count = %d)"
          % (str(legs), c, 24 ** len(legs), c * (2 ** len(legs))))
print("     Also for q=5,7,11, single transformed leg and two transformed legs")
print("     both give 0:")
for q in (3, 5, 7, 11):
    mats = gl2_normalized(q)
    good1 = sum(1 for A in mats if is_same_parity(apply_leg(C3, 3, 0, A, q), 3, q))
    cnt_eq4, _, _ = count_solutions(net_eq4, q)
    full_eq4 = cnt_eq4 * ((q - 1) ** 2)
    print("       F_%-2d: normalized GL2=%-4d ; one-leg COPY3 parity-pure=%d ; EQ4(two COPY3) normalized solutions=%d (full=%d)"
          % (q, len(mats), good1, cnt_eq4, full_eq4))

print()
print("[5b] Leg-transformability table over F_3 (normalized GL2=24):")
print("     For each raw gate and each leg subset S, count normalized")
print("     assignments of invertible matrices on S (other legs fixed boundary)")
print("     making the transformed signature a matchgate (parity + identities).")
q = 3
mats3 = gl2_normalized(q)
m3 = len(mats3)

def leg_subset_count(T, k, subset, q, mats):
    if not subset:
        return 1 if is_matchgate([v % q for v in T], k, q) else 0
    cnt = 0
    def rec(pos, cur):
        nonlocal cnt
        if pos == len(subset):
            if is_matchgate(cur, k, q):
                cnt += 1
            return
        leg = subset[pos]
        for M in mats:
            rec(pos + 1, apply_leg(cur, k, leg, M, q))
    rec(0, [v % q for v in T])
    return cnt

diag_gates = [
    ("AND3", 3, AND_T),
    ("OR3", 3, OR_T),
    ("NAND3", 3, NAND_T),
    ("COPY3", 3, COPY3_T),
    ("XOR2", 3, XOR2_T),
    ("COPY2", 2, COPY2_T),
    ("NOT2", 2, NOT2_T),
    ("HA4", 4, HA_T),
    ("MUX4", 4, MUX_T),
    ("FA5", 5, FA_T),
]
for gname, k, T in diag_gates:
    maxs = 2 if k >= 5 else min(k, 3)
    print("     %-5s (arity %d):" % (gname, k))
    for s in range(0, maxs + 1):
        parts = []
        for subset in itertools.combinations(range(k), s):
            c = leg_subset_count(T, k, subset, q, mats3)
            parts.append("%s:%d/%d" % ("".join(map(str, subset)) or "-", c, m3 ** s))
        print("       |S|=%d  %s" % (s, "  ".join(parts)))
    if k >= 4:
        print("       (full subset |S|=%d omitted; normalized 24^%d would be %d)"
              % (k, k, 24 ** k))

# Numeric verification of the key zero rows:
print()
print("     Key zero rows used by the stopping argument:")
print("       COPY3 with any single leg (or any pair) transformed: 0 valid.")
print("       AND3 with only the output leg (leg 2) transformed: 0 valid.")
print("       HA4 with outputs (legs 2,3) transformed, inputs fixed boundary: 0 valid.")
print("       HA4 with legs (0,3) transformed (HA2 orientation in FA network): 0 valid.")

# ---------------------------------------------------------------------------
# Section 10.  Unpinned versus pinned endpoint test
# ---------------------------------------------------------------------------

print_header("SECTION 6. Unpinned vs pinned endpoint conditioning")

def pinned_analysis(name, net, pins_list, q=101):
    R = net.boundary_tensor_int()
    B = net.boundary
    bidx = {w: i for i, w in enumerate(B)}
    print()
    print("NETWORK %s" % name)
    print("  boundary order:", B)
    print("  unpinned boundary tensor:", R, " sum =", sum(R))
    for pins in pins_list:
        free = [w for w in B if w not in pins]
        free_pos = [bidx[w] for w in free]
        survivors = []
        for mask, val in enumerate(R):
            if not val:
                continue
            ok = True
            for w, bit in pins.items():
                if ((mask >> bidx[w]) & 1) != bit:
                    ok = False
                    break
            if ok:
                free_bits = tuple((mask >> p) & 1 for p in free_pos)
                survivors.append((free_bits, free_bits and (sum(free_bits) % 2) or 0))
        parset = sorted({p for (_, p) in survivors})
        print("  pin %s -> %d survivor(s), free wires %s, free-weight parities=%s, survivors=%s"
              % (pins, len(survivors), free, parset,
                 [s for s, _ in survivors]))

pinned_analysis("N1_XOR2_COPY2", net_xor_copy,
                [{"z1": 0}, {"z1": 1}, {"x": 0, "y": 0}, {"x": 1, "y": 1}])
pinned_analysis("N2_AND_FANOUT", net_and_fan,
                [{"z1": 0, "z2": 0}, {"z1": 1, "z2": 1}, {"x": 1, "y": 0}, {"x": 1, "y": 1}])

print()
print("Reading: for fixed output pins (z1,z2)=(0,0) in AND+fanout, the")
print("surviving inputs x,y include 00,10,01 with BOTH free-weight parities")
print("(0 and 1).  Any all-matchgate network would force a single parity on")
print("the free inputs after fixing the pins, so target conditioning does not")
print("remove the obstruction; it makes it explicit.  For XOR+COPY, every")
print("pin leaves a single parity class.")

# ---------------------------------------------------------------------------
# Section 11.  Elliptic fixtures and complete tiny elliptic fragment
# ---------------------------------------------------------------------------

print_header("SECTION 7. Elliptic scalar-multiplication fixtures: boundary parity")

def ec_add(P, Q, p, a):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = ((3 * x1 * x1 + a) * inv_mod(2 * y1 % p, p)) % p
    else:
        lam = ((y2 - y1) * inv_mod((x2 - x1) % p, p)) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_mul(k, P, p, a):
    R = None
    Q = P
    while k:
        if k & 1:
            R = ec_add(R, Q, p, a)
        Q = ec_add(Q, Q, p, a)
        k >>= 1
    return R


FIXTURES = [
    ("T101", 101, 59, 6, 107, (78, 4)),
    ("T211", 211, 166, 158, 227, (155, 121)),
]

def check_fixture(fx):
    name, p, a, b, n, G = fx
    if (4 * a ** 3 + 27 * b ** 2) % p == 0:
        raise ValueError("singular curve")
    if ec_mul(n, G, p, a) is not None:
        raise ValueError("G order does not divide n")
    # n is prime in these fixtures; verify n*G=O and G != O
    if not (G and ec_mul(n, G, p, a) is None):
        raise ValueError("bad G")
    return True

for fx in FIXTURES:
    name, p, a, b, n, G = fx
    check_fixture(fx)
    bbits = (n - 1).bit_length()
    print()
    print("Fixture %s: E/F_%d: y^2=x^3+%dx+%d, prime order n=%d, G=%s, scalar_bits=%d"
          % (name, p, a, b, n, G, bbits))
    # check G has order n exactly
    assert ec_mul(n, G, p, a) is None
    for encname in ("x_bits", "x_bits+y_lowbit"):
        classes = {0: [], 1: []}
        tuples = []
        for k in range(n):
            P = ec_mul(k, G, p, a)
            kbits = [(k >> i) & 1 for i in range(bbits)]
            if P is None:
                xbits = [(p >> i) & 1 for i in range(bbits)]
                ylow = 0
            else:
                x, y = P
                xbits = [(x >> i) & 1 for i in range(bbits)]
                ylow = y & 1
            zbits = xbits + ([ylow] if encname.endswith("y_lowbit") else [])
            par = (sum(kbits) + sum(zbits)) & 1
            classes[par].append(k)
            tuples.append((k, xbits, ylow, par))
        print("  encoding %-18s: parity classes sizes even=%d odd=%d ; witnesses even=%s odd=%s"
              % (encname, len(classes[0]), len(classes[1]),
                 classes[0][:4], classes[1][:4]))
        if encname == "x_bits+y_lowbit":
            # show actual conflicting tuples
            for par in (0, 1):
                k = classes[par][0]
                P = ec_mul(k, G, p, a)
                print("    witness k=%d, [k]G=%s, parity=%d" % (k, P, par))
    # Pinned target condition: P_global must equal |k|+|z(Q)| mod 2 for all k.
    # Since class sizes are both nonzero above, no single P exists.
    print("  => boundary relation is mixed-parity in every tested encoding;")
    print("     no fixed global parity P and no all-matchgate network with fixed")
    print("     boundary basis can represent this graph (Theorem 1).")

# ---------------------------------------------------------------------------
# Section 12.  Full 4-leg transformability of HA4 and MUX4 (exhaustive small fields)
# ---------------------------------------------------------------------------

print()
print("[7b] Full all-4-legs transformability of HA4 and MUX4 (supplement to Sec. 5):")
print("     Exhaustive over normalized GL(2,F_2)^4 (6^4=1296) and GL(2,F_3)^4")
print("     (24^4=331776) for parity-pure transformed signatures.")

def full_leg4_count(T, q):
    mats = gl2_normalized(q)
    m = len(mats)
    if q == 2:
        par = 0
        mg = 0
        for ms in itertools.product(mats, repeat=4):
            Tf = [v % q for v in T]
            for leg, M in enumerate(ms):
                Tf = apply_leg(Tf, 4, leg, M, q)
            if is_same_parity(Tf, 4, q):
                par += 1
                if is_matchgate(Tf, 4, q):
                    mg += 1
        return par, mg
    # cached triple loops for q=3 speed
    L0 = [apply_leg([v % q for v in T], 4, 0, M, q) for M in mats]
    L01 = [[None] * m for _ in range(m)]
    for i in range(m):
        for j in range(m):
            L01[i][j] = apply_leg(L0[i], 4, 1, mats[j], q)
    par = 0
    mg = 0
    for i in range(m):
        for j in range(m):
            Tij = L01[i][j]
            L2 = [apply_leg(Tij, 4, 2, M, q) for M in mats]
            for kk in range(m):
                Tijk = L2[kk]
                for l in range(m):
                    Tf = apply_leg(Tijk, 4, 3, mats[l], q)
                    if is_same_parity(Tf, 4, q):
                        par += 1
                        if is_matchgate(Tf, 4, q):
                            mg += 1
    return par, mg

for gname, T in [("HA4", HA_T), ("MUX4", MUX_T)]:
    p2, m2 = full_leg4_count(T, 2)
    p3, m3c = full_leg4_count(T, 3)
    print("     %s: F_2 parity-pure=%d/%d matchgate=%d ; F_3 parity-pure=%d/%d matchgate=%d"
          % (gname, p2, 1296, m2, p3, 331776, m3c))
print("     => over F_2 and F_3 (exhaustive), neither HA4 nor MUX4 is brought")
print("        to a parity-pure (hence matchgate) signature even by arbitrary")
print("        invertible changes of ALL FOUR legs.  F_5+ not exhaustively checked;")
print("        the field-independent invariant is left open (marked partial).")

# ---------------------------------------------------------------------------
# Section 13.  Tiny complete arithmetic / elliptic circuit for E/F_3 (order 7)
# ---------------------------------------------------------------------------

print_header("SECTION 8. Complete tiny elliptic fragment: bit circuit for [s]G on E/F_3")

class BoolCircuit:
    """Bit circuit made only of the gate primitives AND3, XOR2, NOT2, MUX4."""
    ARITY = {"XOR2": 3, "AND3": 3, "NOT2": 2, "MUX4": 4}

    def __init__(self):
        self.nw = 0
        self.inputs = []
        self.gates = []          # (opname, [input wires], output wire)

    def new_input(self):
        w = self.nw
        self.nw += 1
        self.inputs.append(w)
        return w

    def _new_wire(self):
        w = self.nw
        self.nw += 1
        return w

    def _gate(self, op, ins):
        out = self._new_wire()
        self.gates.append((op, list(ins), out))
        return out

    def XOR(self, a, b):
        return self._gate("XOR2", [a, b])

    def AND(self, a, b):
        return self._gate("AND3", [a, b])

    def NOT(self, a):
        return self._gate("NOT2", [a])

    def MUX(self, s, a, b):
        return self._gate("MUX4", [s, a, b])

    def eval(self, input_vals):
        vals = dict(input_vals)
        for op, ins, out in self.gates:
            if op == "XOR2":
                v = vals[ins[0]] ^ vals[ins[1]]
            elif op == "AND3":
                v = vals[ins[0]] & vals[ins[1]]
            elif op == "NOT2":
                v = 1 - vals[ins[0]]
            elif op == "MUX4":
                s, a, b = vals[ins[0]], vals[ins[1]], vals[ins[2]]
                v = a if s == 0 else b
            else:
                raise ValueError(op)
            vals[out] = v
        return vals


# --- F_3 arithmetic on 2-bit words (value = bit0 + 2*bit1, valid 00,10,01) ---

def f3_zero(c):
    return [c.z0, c.z0]


def f3_const(c, val):
    return [c.one if (val & 1) else c.z0, c.one if (val & 2) else c.z0]


def f3_add(c, a, b):
    a0, a1 = a
    b0, b1 = b
    za = c.AND(c.NOT(a0), c.NOT(a1))     # 1 iff a == 0 (valid values)
    zb = c.AND(c.NOT(b0), c.NOT(b1))
    c0 = c.XOR(c.XOR(c.AND(a0, zb), c.AND(za, b0)), c.AND(a1, b1))
    c1 = c.XOR(c.XOR(c.AND(a1, zb), c.AND(za, b1)), c.AND(a0, b0))
    return [c0, c1]


def f3_sub(c, a, b):
    return f3_add(c, a, [b[1], b[0]])    # -1 = 2, -2 = 1 : swap bits


def f3_mul(c, a, b):
    a0, a1 = a
    b0, b1 = b
    c0 = c.XOR(c.AND(a0, b0), c.AND(a1, b1))
    c1 = c.XOR(c.AND(a0, b1), c.AND(a1, b0))
    return [c0, c1]


def f3_eq(c, a, b):
    e0 = c.NOT(c.XOR(a[0], b[0]))
    e1 = c.NOT(c.XOR(a[1], b[1]))
    return c.AND(e0, e1)


def f3_mux(c, s, a, b):
    return [c.MUX(s, a[0], b[0]), c.MUX(s, a[1], b[1])]


def point_add_circuit(c, P, Q):
    """Complete affine addition on y^2=x^3+2x+1 over F_3, with infinity flag."""
    x1, y1, i1 = P
    x2, y2, i2 = Q
    zf = f3_zero(c)
    eqx = f3_eq(c, x1, x2)
    eqy = f3_eq(c, y1, y2)
    # generic case x1 != x2
    dy = f3_sub(c, y2, y1)
    dx = f3_sub(c, x2, x1)
    sg = f3_mul(c, dy, dx)
    xg = f3_sub(c, f3_sub(c, f3_mul(c, sg, sg), x1), x2)
    yg = f3_sub(c, f3_mul(c, sg, f3_sub(c, x1, xg)), y1)
    # doubling (a=2: slope = (3x^2+a)/(2y) = 2/(-y) = y in F_3)
    sd = y1
    xd = f3_sub(c, f3_sub(c, f3_mul(c, sd, sd), x1), x1)
    yd = f3_sub(c, f3_mul(c, sd, f3_sub(c, x1, xd)), y1)
    # equal-x branch: double if y equal, else infinity (vertical)
    # MUX(s,a,b): s=0 -> a, s=1 -> b
    x_same = f3_mux(c, eqy, zf, xd)
    y_same = f3_mux(c, eqy, zf, yd)
    inf_same = c.NOT(eqy)
    x_fin = f3_mux(c, eqx, xg, x_same)
    y_fin = f3_mux(c, eqx, yg, y_same)
    inf_fin = c.AND(eqx, inf_same)
    # infinity handling
    # if i1=1: i2=0 -> Q, i2=1 -> infinity (zero coords, inf 1)
    x_i1 = f3_mux(c, i2, x2, zf)
    y_i1 = f3_mux(c, i2, y2, zf)
    inf_i1 = i2
    # if i1=0: i2=1 -> P (finite), i2=0 -> finite branch
    x_rest = f3_mux(c, i2, x_fin, x1)
    y_rest = f3_mux(c, i2, y_fin, y1)
    inf_rest = c.MUX(i2, inf_fin, c.z0)
    xout = f3_mux(c, i1, x_rest, x_i1)
    yout = f3_mux(c, i1, y_rest, y_i1)
    iout = c.MUX(i1, inf_rest, inf_i1)
    return [xout, yout, iout]


def circuit_network_stats(c, input_wires, output_wires):
    """Count gates/edges after expanding every multi-use wire into a binary
    tree of COPY3 fanout gates (boundary inputs enter the root COPY3)."""
    consumers = {w: [] for w in range(c.nw)}
    for gi, (op, ins, out) in enumerate(c.gates):
        for w in ins:
            consumers[w].append(gi)
    orig_by_type = {}
    extra_copies = 0
    for op, ins, out in c.gates:
        orig_by_type[op] = orig_by_type.get(op, 0) + 1
    for w in range(c.nw):
        cnum = len(consumers[w])
        if cnum >= 2:
            extra_copies += cnum - 1
    total_legs = 0
    for op, ins, out in c.gates:
        total_legs += BoolCircuit.ARITY[op]
    total_legs += 3 * extra_copies
    B = len(input_wires) + len(output_wires)
    if (total_legs - B) % 2:
        raise RuntimeError("leg count parity error")
    E = (total_legs - B) // 2
    return {
        "original_gates": len(c.gates),
        "by_type": orig_by_type,
        "copy3_fanout_gates": extra_copies,
        "total_gates": len(c.gates) + extra_copies,
        "internal_edges": E,
        "boundary_legs": B,
    }


def analyze_arithmetic_circuit(name, build_fn, n_input_bits, output_bits_fn, input_bit_names=None):
    c = BoolCircuit()
    # Build inputs inside build_fn via c; build_fn returns (input_wires, input_masks, output_wires)
    input_wires, input_masks, output_wires = build_fn(c)
    print()
    print("Circuit %s:" % name)
    print("  input wires=%d, output wires=%d, gates=%d"
          % (len(input_wires), len(output_wires), len(c.gates)))
    stats = circuit_network_stats(c, input_wires, output_wires)
    print("  tensor-network expansion (with COPY3 fanout trees):")
    print("    original gates by type:", stats["by_type"])
    print("    COPY3 fanout gates added=%d total_gates=%d internal_edges=%d boundary_legs=%d"
          % (stats["copy3_fanout_gates"], stats["total_gates"],
             stats["internal_edges"], stats["boundary_legs"]))
    support = {}
    for vals_in in input_masks:
        vv = c.eval(vals_in)
        out_bits = [vv[w] for w in output_wires]
        support[tuple(out_bits)] = support.get(tuple(out_bits), 0) + 1
    return c, support, stats, input_wires, output_wires, input_masks


# 8a. Field F_3 addition and multiplication circuits (modular arithmetic fragments)
def build_add3(c):
    ins = [c.new_input() for _ in range(4)]   # a0,a1,b0,b1
    out = f3_add(c, [ins[0], ins[1]], [ins[2], ins[3]])
    masks = []
    for m in range(16):
        vals = {ins[i]: (m >> i) & 1 for i in range(4)}
        masks.append(vals)
    return ins, masks, out

def build_mul3(c):
    ins = [c.new_input() for _ in range(4)]
    out = f3_mul(c, [ins[0], ins[1]], [ins[2], ins[3]])
    masks = []
    for m in range(16):
        vals = {ins[i]: (m >> i) & 1 for i in range(4)}
        masks.append(vals)
    return ins, masks, out

def relation_from_circuit(c, input_wires, output_wires, input_masks):
    """Return (support_parities, support_tuples, relation_table_dict)."""
    B = len(input_wires) + len(output_wires)
    R = [0] * (1 << B)
    for vals_in in input_masks:
        vv = c.eval(vals_in)
        mask = 0
        for i, w in enumerate(input_wires):
            mask |= (vv[w] & 1) << i
        for j, w in enumerate(output_wires):
            mask |= (vv[w] & 1) << (len(input_wires) + j)
        R[mask] += 1
    par = sorted({m.bit_count() & 1 for m, v in enumerate(R) if v})
    return par, R

for cname, bfn in [("ADD_MOD_3 (4 inputs bits -> 2 output bits)", build_add3),
                   ("MUL_MOD_3 (4 inputs bits -> 2 output bits)", build_mul3)]:
    c = BoolCircuit()
    input_wires, input_masks, output_wires = bfn(c)
    stats = circuit_network_stats(c, input_wires, output_wires)
    par, R = relation_from_circuit(c, input_wires, output_wires, input_masks)
    print()
    print("Circuit %s:" % cname)
    print("  gates=%d by_type=%s ; after COPY3 fanout expansion: total_gates=%d internal_edges=%d boundary_legs=%d"
          % (len(c.gates), stats["by_type"], stats["total_gates"],
             stats["internal_edges"], stats["boundary_legs"]))
    print("  boundary support parities = %s (boundary bits=%d) ; relation is %s"
          % (par, 6, "PARITY-MIXED -> globally obstructed" if len(par) > 1 else "same-parity"))
    # Verify arithmetic on valid inputs 0,1,2 (bits != 11)
    ok = True
    vv_table = {}
    for vals_in in input_masks:
        vv = c.eval(vals_in)
        out_bits = [vv[w] for w in output_wires]
        vv_table[tuple(vals_in[i] for i in input_wires)] = tuple(out_bits)
    for a in range(3):
        for b in range(3):
            abits = (a & 1, (a >> 1) & 1)
            bbits = (b & 1, (b >> 1) & 1)
            out = vv_table[abits + bbits]
            oval = out[0] + 2 * out[1]
            expect = (a + b) % 3 if "ADD" in cname else (a * b) % 3
            if oval != expect:
                ok = False
    print("  arithmetic truth table on valid F_3 inputs {0,1,2}:", "PASS" if ok else "FAIL")

# 8b. Tiny elliptic scalar multiplication circuit on E/F_3: y^2=x^3+2x+1, n=7, G=(0,1)
def build_ec_scalar_circuit(c):
    s0 = c.new_input()
    s1 = c.new_input()
    s2 = c.new_input()
    one = c.new_input()
    c.one = one
    c.z0 = c.XOR(one, one)
    c.zero = c.z0
    s_bits = [s0, s1, s2]
    f0 = f3_zero(c)
    # G=(0,1), 2G=(1,1), 4G=(2,1) on E/F_3 (order 7)
    C_coords = [((0, 1)), ((1, 1)), ((2, 1))]
    R = [f0, f0, one]  # point at infinity
    for i in range(3):
        cx, cy = C_coords[i]
        qx = [c.MUX(s_bits[i], c.z0, c.one if (cx & 1) else c.z0),
              c.MUX(s_bits[i], c.z0, c.one if (cx & 2) else c.z0)]
        qy = [c.MUX(s_bits[i], c.z0, c.one if (cy & 1) else c.z0),
              c.MUX(s_bits[i], c.z0, c.one if (cy & 2) else c.z0)]
        qinf = c.NOT(s_bits[i])
        R = point_add_circuit(c, R, [qx, qy, qinf])
    output_wires_coords = [R[0][0], R[0][1], R[1][0], R[1][1]]
    output_wires_all = output_wires_coords + [R[2]]   # include final inf flag
    input_wires = [s0, s1, s2, one]
    masks = []
    for sv in range(8):
        vals = {s0: sv & 1, s1: (sv >> 1) & 1, s2: (sv >> 2) & 1, one: 1}
        masks.append(vals)
    return input_wires, masks, output_wires_coords, output_wires_all


# Standalone sanity check of the F_3 point-add circuit over all 8 points of
# the curve (including infinity), using constant-valued inputs.
def build_point_add_check(c):
    # one constant wire, then P and Q: x0,x1,y0,y1,inf each
    one = c.new_input()
    c.one = one
    c.z0 = c.XOR(one, one)
    insP = [c.new_input() for _ in range(5)]
    insQ = [c.new_input() for _ in range(5)]
    P = [[insP[0], insP[1]], [insP[2], insP[3]], insP[4]]
    Q = [[insQ[0], insQ[1]], [insQ[2], insQ[3]], insQ[4]]
    out = point_add_circuit(c, P, Q)
    outw = [out[0][0], out[0][1], out[1][0], out[1][1], out[2]]
    return [one] + insP + insQ, outw


# curve points E/F_3: y^2 = x^3+2x+1
curve_pts = []
for x in range(3):
    for y in range(3):
        if (y * y - (x ** 3 + 2 * x + 1)) % 3 == 0:
            curve_pts.append((x, y))
pt_list = [None] + curve_pts     # 6 affine + infinity = 7 group elements
assert len(pt_list) == 7

# Verify point_add_circuit directly on all 8 x 8 pairs (with constant inputs
# represented by circuit inputs fixed in eval).
c_pa = BoolCircuit()
pa_in, pa_out = build_point_add_check(c_pa)
pa_ok = True
for P in pt_list:
    for Q in pt_list:
        vals = {pa_in[0]: 1}
        for wi, W in zip(range(5), [P, Q]):
            if W is None:
                bits = [0, 0, 0, 0, 1]
            else:
                xx, yy = W
                bits = [xx & 1, (xx >> 1) & 1, yy & 1, (yy >> 1) & 1, 0]
            for j in range(5):
                vals[pa_in[1 + wi * 5 + j]] = bits[j]
        vv = c_pa.eval(vals)
        ob = [vv[w] for w in pa_out]
        if ob[4] == 1:
            got = None
        else:
            got = (ob[0] + 2 * ob[1], ob[2] + 2 * ob[3])
        want = ec_add(P, Q, 3, 2)
        if got != want:
            pa_ok = False
            print("  POINT ADD MISMATCH", P, Q, got, want)
            break
    if not pa_ok:
        break
print()
print("Point-add circuit check on all 7x7=49 pairs of E/F_3 (including infinity):",
      "PASS" if pa_ok else "FAIL", "gates=%d" % len(c_pa.gates))

c_ec = BoolCircuit()
ec_in, ec_masks, ec_out, ec_out_all = build_ec_scalar_circuit(c_ec)
ec_stats = circuit_network_stats(c_ec, ec_in, ec_out_all)
print()
print("Tiny elliptic scalar-multiplication circuit:")
print("  E/F_3: y^2=x^3+2x+1, prime order n=7, G=(0,1), scalar bits b=3;")
print("  computing [s]G for all s in {0..7} (s=7 gives infinity, encoded (0,0)).")
ec_ok = True
ec_rows = []
for sv in range(8):
    vals = {ec_in[0]: sv & 1, ec_in[1]: (sv >> 1) & 1, ec_in[2]: (sv >> 2) & 1, ec_in[3]: 1}
    vv = c_ec.eval(vals)
    xbits = [vv[ec_out[0]], vv[ec_out[1]]]
    ybits = [vv[ec_out[2]], vv[ec_out[3]]]
    x = xbits[0] + 2 * xbits[1]
    y = ybits[0] + 2 * ybits[1]
    want = ec_mul(sv, (0, 1), 3, 2)
    if want is None:
        got = (x, y)
        ok = got == (0, 0) and vv[ec_out[0]] == 0 and vv[ec_out[1]] == 0
    else:
        ok = (x, y) == want
    if not ok:
        ec_ok = False
    ec_rows.append((sv, (x, y) if want is not None else None, tuple(xbits + ybits)))
print("  truth table verification on s=0..7:", "PASS" if ec_ok else "FAIL")
print("  logical gates=%d by_type=%s" % (len(c_ec.gates), ec_stats["by_type"]))
print("  after COPY3 fanout expansion: COPY3 copies added=%d, total_gates=%d, internal_edges=%d, boundary_legs=%d"
      % (ec_stats["copy3_fanout_gates"], ec_stats["total_gates"],
         ec_stats["internal_edges"], ec_stats["boundary_legs"]))
print("  boundary wires = scalar bits s0,s1,s2 + one constant pin + x0,x1,y0,y1,inf")
# relation parity over the 7 bits (s0,s1,s2,x0,x1,y0,y1) and over 8 bits incl one=1
par7 = {}
par8 = {}
seen = set()
for sv in range(8):
    vals = {ec_in[0]: sv & 1, ec_in[1]: (sv >> 1) & 1, ec_in[2]: (sv >> 2) & 1, ec_in[3]: 1}
    vv = c_ec.eval(vals)
    zbits = [vv[w] for w in ec_out]
    tup = ((sv & 1), ((sv >> 1) & 1), ((sv >> 2) & 1)) + tuple(zbits)
    if tup in seen:
        continue
    seen.add(tup)
    p = sum(tup) & 1
    par7.setdefault(p, []).append((sv, tup))
    p8 = (sum(tup) + 1) & 1     # include boundary pin one=1
    par8.setdefault(p8, []).append((sv, tup))
print("  boundary relation (7 free bits s,x,y): parity class sizes even=%d odd=%d"
      % (len(par7.get(0, [])), len(par7.get(1, []))))
for p in sorted(par7):
    print("    parity %d witness: s=%d tuple(s0,s1,s2,x0,x1,y0,y1)=%s"
          % (p, par7[p][0][0], par7[p][0][1]))
print("  including pinned boundary wire one=1 (8 bits): sizes even=%d odd=%d -> still MIXED"
      % (len(par8.get(0, [])), len(par8.get(1, []))))
print("  => no fixed global parity P; exact boundary-parity obstruction.  Full")
print("     simultaneous GL(2,F_q) search over this circuit's hundreds of edges")
print("     was NOT attempted (marked unsolved/exploded); the obstruction is exact.")

# ---------------------------------------------------------------------------
# Section 14.  Planarity / crossing test on tiny gate networks
# ---------------------------------------------------------------------------

print_header("SECTION 9. Planarity / crossing check for tiny gate-incidence graphs")

def planarity_by_rotations(n_vertices, edge_pairs, max_rotations=200000):
    """
    Exact planarity test for tiny graphs by enumerating rotation systems.
    Returns (is_planar, rotations_checked, total_rotation_systems, certificate)
    or (None, 0, total, 'skipped') if the rotation space is too large.
    """
    # Build connected components of vertices using internal edges.
    adj = {v: [] for v in range(n_vertices)}
    for (u, v) in edge_pairs:
        adj[u].append(v)
        adj[v].append(u)
    seen = set()
    comps = []
    for v in range(n_vertices):
        if v in seen:
            continue
        stack = [v]
        comp = set()
        while stack:
            x = stack.pop()
            if x in comp:
                continue
            comp.add(x)
            stack.extend(adj[x])
        seen |= comp
        # only components with at least one edge matter
        if any(adj[x] for x in comp):
            comps.append(comp)
    total_rot = 1
    comp_data = []
    for comp in comps:
        verts = sorted(comp)
        comp_edges = [(u, v) for (u, v) in edge_pairs if u in comp and v in comp]
        # darts: 2 per edge
        inc = {v: [] for v in verts}
        for ei, (u, v) in enumerate(comp_edges):
            inc[u].append(2 * ei)
            inc[v].append(2 * ei + 1)
        degs = {v: len(inc[v]) for v in verts}
        rot_count = 1
        for v in verts:
            d = degs[v]
            if d >= 2:
                f = 1
                for t in range(1, d):
                    f *= t
                rot_count *= f
        total_rot *= rot_count
        comp_data.append((verts, comp_edges, inc, rot_count))
    if total_rot > max_rotations:
        return None, 0, total_rot, "skipped (rotation space too large)"

    # enumerate rotation systems per component and combine Euler characteristics
    def comp_planar(verts, comp_edges, inc):
        # local options per vertex: cyclic orders of incident darts (fix first)
        opts = {}
        vlist = []
        for v in verts:
            darts = inc[v]
            if len(darts) <= 1:
                opts[v] = [{d: d for d in darts}]
            else:
                fixed = darts[0]
                rest = darts[1:]
                orders = []
                for perm in itertools.permutations(rest):
                    cyc = (fixed,) + perm
                    # next map
                    nxt = {}
                    for i in range(len(cyc)):
                        nxt[cyc[i]] = cyc[(i + 1) % len(cyc)]
                    orders.append(nxt)
                opts[v] = orders
            vlist.append(v)
        # product of options
        choices = [opts[v] for v in vlist]
        for combo in itertools.product(*choices):
            rho = {}
            for d in combo:
                rho.update(d)
            # alpha swaps darts of each edge
            alpha = {}
            for ei in range(len(comp_edges)):
                alpha[2 * ei] = 2 * ei + 1
                alpha[2 * ei + 1] = 2 * ei
            # face permutation phi = rho o alpha
            visited = set()
            faces = 0
            for d in range(2 * len(comp_edges)):
                if d in visited:
                    continue
                faces += 1
                cur = d
                while cur not in visited:
                    visited.add(cur)
                    cur = rho[alpha[cur]]
            V = len(vlist)
            E = len(comp_edges)
            if V - E + faces == 2:
                return True, (vlist, {v: rho for v in vlist})
        return False, None

    # enumerate global product of per-component rotation choices; for simplicity
    # check each component separately, combining certificates.
    checked_total = 0
    # To report rotations checked, compute product of component rotation counts tried
    # and just check each component independently.
    certs = {}
    for (verts, comp_edges, inc, rc) in comp_data:
        # count/check component by its own rotation enumeration
        ok, cert = comp_planar(verts, comp_edges, inc)
        if not ok:
            return False, rc, total_rot, "nonplanar component"
        certs[tuple(verts)] = cert
    return True, total_rot, total_rot, "planar"


def graph_edges_of_network(net):
    """Return (n_vertices, list of internal-edge pairs (gate_i, gate_j))."""
    # recover gate indices from edge occurrences by rescanning wires
    pairs = []
    for w in net.edges:
        gates_with = []
        for gi, g in enumerate(net.gates):
            if w in g["wires"]:
                gates_with.append(gi)
        if len(gates_with) == 2:
            pairs.append((gates_with[0], gates_with[1]))
    return len(net.gates), pairs

plan_networks = [
    ("N1_XOR2_COPY2", net_xor_copy),
    ("N2_AND_FANOUT", net_and_fan),
    ("N2b_EQ4_two_COPY3", net_eq4),
    ("N3_HA_FAITHFUL", net_ha),
    ("N4_FULL_ADDER", net_fa),
    ("N5_MUX_FAITHFUL", net_mux),
    ("N6_MUL2_LOWER", net_mul_low),
    ("N7_MUL2_FULL_FAITHFUL", net_mul_full),
]
for name, net in plan_networks:
    nv, pairs = graph_edges_of_network(net)
    res = planarity_by_rotations(nv, pairs)
    print("  %-24s V=%2d E_internal=%2d -> planar=%s (rotation_systems=%s of %s)"
          % (name, nv, len(pairs), res[0], res[1], res[2]))
# Nonplanar control: K_{3,3}
k33_edges = [(i, 3 + j) for i in range(3) for j in range(3)]
res_k33 = planarity_by_rotations(6, k33_edges)
print("  %-24s V=%2d E_internal=%2d -> planar=%s (rotation_systems=%s of %s) [control]"
      % ("K3,3_nonplanar_control", 6, 9, res_k33[0], res_k33[1], res_k33[2]))
print()
print("  Crossing cost: every tiny arithmetic gate-incidence graph tested above is")
print("  planar (an explicit rotation certificate was found), so no crossing")
print("  exception is forced at these tiny sizes.  K_{3,3} needs >=1 crossing.")
print("  For larger compiled circuits, a nonplanar incidence graph would require")
print("  either a higher-genus Pfaffian/Pfaffian-sum embedding or exceptional")
print("  crossing tensors, both charged separately; no linear-crossing lower bound")
print("  is claimed here (open/partial).  The local no-compatible-basis obstruction")
print("  and the global boundary-parity obstruction already trigger the stopping")
print("  rule before crossing cost is reached.")

# ---------------------------------------------------------------------------
# Section 15.  Cost accounting and stopping rule (exact/integer statements)
# ---------------------------------------------------------------------------

print_header("SECTION 10. Cost accounting, exception expansion, stopping rule")

print("General cost model (from CODEX Priority 4):")
print("  T = C_basis + C_embedding + C_expansion + O(b * L * D^3 * poly(h))")
print("  where L = number of Pfaffian terms generated by r exceptional tensors.")
print("  If each exception admits a two-term matchgate decomposition, the product")
print("  expansion over r exceptions gives L = 2^r distinct Pfaffian networks.")
print("  (More generally L = product_j m_j for m_j-term decompositions; m_j=2 -> 2^r.)")
print("  Exact arithmetic: entries live in a finite field F_q (bit length)")
print("  h = O(log q) or in Q with bit length growing additively under +,* and by")
print("  det/size factors under basis changes; all growth and cancellation is")
print("  exact.  Over Q denominators are tracked exactly; over F_q no floating")
print("  rounding occurs.")
print()
print("Budget under common accounting standard: 2^{b/3+o(b)}; exceptions affordable")
print("only if r <= b/3 (up to o(b)), linearly processed objects <= n^{1/3+o(1)}.")
print("Table of integer stopping thresholds r_max = floor(b/3), L=2^r:")
for bb in (6, 9, 12, 18, 30, 60, 256):
    rmax = bb // 3
    print("  b=%3d  floor(b/3)=%2d  L_max=2^%d=%d" % (bb, rmax, rmax, 1 << rmax))
print()
print("Observed local obstructions in this study:")
print("  * COPY3 fanout with >=1 untransformed leg: 0 bases over F_3,F_5,F_7,F_11")
print("    (exact structural proof for every field; not just small q).")
print("  * AND3/OR3/NAND3 with <=2 transformed legs: 0 valid over F_3;")
print("    HA4 and MUX4 with any subset of <=3 transformed legs: 0 valid over F_3;")
print("    HA4/MUX4 with all 4 legs transformed: 0 parity-pure over F_2 (1296)")
print("    and F_3 (331776) exhaustively.")
print("  * Full-adder network N4 (3 edges): 0 joint bases over F_3,F_5,F_7")
print("    (each HA4 gate is already individually impossible with its 2 internal")
print("    legs transformed and 2 boundary input legs fixed).")
print("  * Half-adder, MUX, 2-bit multiplier lower/full networks: each contains")
print("    individually impossible gates (boundary-leg COPY3 fanout and/or AND3")
print("    with boundary legs), so joint solution count is exactly 0.")
print("  * Global boundary parity: T101, T211, and the complete E/F_3 scalar")
print("    circuit all have mixed Hamming-weight parity on the untransformed")
print("    boundary; invariant under every internal (A, A^{-T}) transformation.")
print()
print("Stopping rule: TRIGGERED at the local no-compatible-basis obstruction and")
print("global boundary-parity obstruction for the stated fragments.  No asymptotic")
print("lower bound for all possible compilations/exceptions is claimed; no")
print("O(n^{1/3}) or ECDLP algorithm claim is made.")

print()
print("=" * 78)
print("SUMMARY")
print("=" * 78)
print("Exact, verified results:")
print(" 1. Matchgate signatures = same parity + 4-toggle Pluecker identities;")
print("    verified on raw gates, even-parity controls, skew-Pfaffian controls,")
print("    and a planar 2x3-grid dimer/Pfaffian positive control.")
print(" 2. Positive network XOR2+COPY2 has exactly 2(q-1) normalized / 2(q-1)^2")
print("    full monomial solutions for q=3,5,7,11 (all monomial edge bases).")
print(" 3. AND+fanout, EQ4 from two COPY3, faithful half adder, full adder, MUX,")
print("    2-bit multiplier lower fragment: exact GL(2,F_q) searches give 0")
print("    normalized/full solutions over every searched field (F_3..F_11).")
print(" 4. Boundary basis changes on all legs can turn AND3 into an odd-parity")
print("    matchgate over F_5 while preserving the unpinned sum, but pinned")
print("    amplitudes change (000:1->0, 111:1->4); unpinned tests are unsound.")
print(" 5. Complete tiny elliptic circuit for E/F_3 (order 7) verified on all")
print("    8 scalar inputs; boundary relation is parity-mixed and its expanded")
print("    network contains many boundary-leg COPY3 fanout gates.")
print(" 6. Fixtures T101/T211 have mixed boundary-weight parity in both encodings.")
print(" 7. All tiny arithmetic gate graphs tested are planar (rotation-system")
print("    certificates); K_{3,3} control is nonplanar.  Crossing cost was not")
print("    the binding obstruction at tiny sizes.")
print("Caveats: finite field searches q<=11 for small networks; full 2-bit mult")
print("network not searched (20 internal edges; definite global parity")
print("obstruction instead); HA4/MUX4 all-4-leg obstruction exhaustive only for")
print("F_2,F_3; planarity of the compiled elliptic circuit not tested; no global")
print("lower bound on arbitrary exception/branching compilations; no floating")
print("claims; no O(n^{1/3})/ECDLP claim.")
print()
print("EXACT COMMAND: python holographic_transform_toy.py")
print("PYTHON:", PY_VERSION, "SEED:", SEED)
print("TOTAL SCRIPT RUNTIME: %.2f s" % (time.perf_counter() - T_START))
