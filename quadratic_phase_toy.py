#!/usr/bin/env python3
"""Smallest exact falsifiable toy for quadratic-phase elimination of inverse witnesses.

Deterministic, standard-library-only.  The script builds tiny Boolean circuits
with quadratic gate constraints C_i(s,z)=0, lifts them with Boolean multipliers
lambda_i, forms the cubic phase hypergraph, computes the exact minimum variable
assignment set r (minimum vertex cover), and evaluates the signed sum exactly
by GF(2) quadratic-form elimination.  Every evaluated instance is checked
against exhaustive truth-table / witness counts.

Run: python quadratic_phase_toy.py
"""

import sys
import time
from fractions import Fraction

CONST0 = -1
CONST1 = -2


# ---------------------------------------------------------------------------
# Boolean ANF helpers
# ---------------------------------------------------------------------------

def _toggle(s, m):
    if m in s:
        s.remove(m)
    else:
        s.add(m)


def poly_xor(a, b):
    out = set(a)
    for m in b:
        _toggle(out, m)
    return out


def poly_mul(a, b):
    """Multiply two Boolean ANF polynomials (multilinear: x_i^2 = x_i)."""
    out = set()
    for ma in a:
        for mb in b:
            _toggle(out, ma | mb)
    return out


# ---------------------------------------------------------------------------
# Circuit construction by quadratic gate constraints
# ---------------------------------------------------------------------------

class Circuit:
    def __init__(self):
        self.n = 0
        self.names = []
        self.constraints = []   # list[set[int]]; monomial bitmasks
        self.meta = []          # list[dict]
        self.and_records = []   # (constraint_index, out_var, in_u, in_v)
        self.inputs = []
        self.outputs = []

    def new_var(self, name=None):
        v = self.n
        self.n += 1
        self.names.append(name or f"v{v}")
        return v

    def add_constraint(self, masks, meta=None):
        C = set()
        for m in masks:
            _toggle(C, m)
        if not C:
            # identically-zero constraint C=0; dropping it also drops its
            # summed multiplier and the 2^{-1} normalisation, leaving the sum.
            return None
        idx = len(self.constraints)
        self.constraints.append(C)
        self.meta.append(meta or {})
        return idx

    def add_and(self, u, v, name=None):
        if u == CONST0 or v == CONST0:
            return CONST0
        if u == CONST1:
            return v
        if v == CONST1:
            return u
        if u == v:
            return u
        w = self.new_var(name)
        c = {1 << w, (1 << u) | (1 << v)}
        idx = self.add_constraint(c, {"kind": "AND", "out": w, "ins": (u, v)})
        self.and_records.append((idx, w, u, v))
        return w

    def add_not(self, u, name=None):
        if u == CONST0:
            return CONST1
        if u == CONST1:
            return CONST0
        w = self.new_var(name)
        self.add_constraint({1 << w, 1 << u, 0}, {"kind": "NOT"})
        return w

    def add_xor(self, u, v, name=None):
        if u == CONST0:
            return v
        if v == CONST0:
            return u
        if u == CONST1:
            return self.add_not(v, name)
        if v == CONST1:
            return self.add_not(u, name)
        if u == v:
            return CONST0
        w = self.new_var(name)
        self.add_constraint({1 << w, 1 << u, 1 << v}, {"kind": "XOR"})
        return w

    def add_majority(self, a, b, c, style="majority", name=None):
        vals = [a, b, c]
        consts = [x for x in vals if x < 0]
        vars_ = [x for x in vals if x >= 0]

        if not vars_:
            ones = sum(1 for x in vals if x == CONST1)
            return CONST1 if ones >= 2 else CONST0
        if len(vars_) == 1:
            v = vars_[0]
            ones = sum(1 for x in vals if x == CONST1)
            if ones >= 2:
                return CONST1
            if ones == 0:
                return CONST0
            return v
        if len(vars_) == 2:
            u, v = vars_
            cval = 1 if consts[0] == CONST1 else 0
            if cval == 0:
                return self.add_and(u, v, name)
            # OR(u,v) = u + v + uv
            if style == "majority":
                w = self.new_var(name)
                self.add_constraint({1 << w, 1 << u, 1 << v,
                                     (1 << u) | (1 << v)},
                                    {"kind": "MAJ2"})
                return w
            uv = self.add_and(u, v, name)
            return self.add_xor(self.add_xor(u, v, name), uv, name)

        # all three are variables
        if style == "majority":
            w = self.new_var(name)
            self.add_constraint({1 << w, (1 << a) | (1 << b),
                                 (1 << a) | (1 << c),
                                 (1 << b) | (1 << c)},
                                {"kind": "MAJ3", "out": w, "ins": (a, b, c)})
            return w
        # style == "andgate": three AND gates and XORs
        u = self.add_and(a, b, name)
        v = self.add_and(a, c, name)
        t = self.add_and(b, c, name)
        return self.add_xor(self.add_xor(u, v, name), t, name)

    def add_full_adder(self, a, b, c, style="majority", name=None):
        s = self.add_xor(self.add_xor(a, b, name), c, name)
        carry = self.add_majority(a, b, c, style=style, name=name)
        return s, carry


def add_vectors_trunc(circ, X, Y, width, style="majority"):
    cin = CONST0
    out = []
    for i in range(width):
        a = X[i] if i < len(X) else CONST0
        b = Y[i] if i < len(Y) else CONST0
        s, cout = circ.add_full_adder(a, b, cin, style=style,
                                      name=f"add{i}")
        out.append(s)
        cin = cout
    return out


def build_truncated_multiplier(w, style="majority", mod_pow2=True):
    """w-bit x w-bit multiplier with output (a*b) mod 2^w (low w bits)."""
    circ = Circuit()
    a = [circ.new_var(f"a{i}") for i in range(w)]
    b = [circ.new_var(f"b{i}") for i in range(w)]
    circ.inputs = a + b
    p = [[None] * w for _ in range(w)]
    for i in range(w):
        for j in range(w):
            if i + j < w:
                p[i][j] = circ.add_and(a[i], b[j], f"p{i}{j}")
    acc = [CONST0] * w
    for i in range(w):
        row = [CONST0] * w
        for j in range(w):
            if i + j < w:
                row[i + j] = p[i][j]
        if all(x == CONST0 for x in row):
            continue
        if all(x == CONST0 for x in acc):
            acc = row
        else:
            acc = add_vectors_trunc(circ, acc, row, w, style=style)
    circ.outputs = acc
    return circ


def make_redundant(circ, mode):
    """Return a new circuit with redundant constraint encoding of each AND."""
    import copy
    c2 = copy.deepcopy(circ)
    additions = []
    for (idx, w, u, v) in circ.and_records:
        if mode == "dup":
            additions.append(set(circ.constraints[idx]))
        elif mode == "red3":
            # z=xy together with z=zx and z=zy is an exact encoding of z=x AND y.
            additions.append({1 << w, (1 << w) | (1 << u)})
            additions.append({1 << w, (1 << w) | (1 << v)})
        else:
            raise ValueError(mode)
    for C in additions:
        c2.add_constraint(C, {"kind": "REDUNDANT"})
    return c2


# ---------------------------------------------------------------------------
# Phase polynomial and cubic hypergraph
# ---------------------------------------------------------------------------

def build_phase(n_vars, constraints):
    """Return (phase_set_of_masks, N_total, M_multipliers, lambda_start)."""
    M = len(constraints)
    phase = set()
    lstart = n_vars
    for i, C in enumerate(constraints):
        lam = 1 << (lstart + i)
        for m in C:
            pm = m | lam
            _toggle(phase, pm)
    return phase, n_vars + M, M, lstart


def cubic_edges(phase):
    edges = set()
    for m in phase:
        d = m.bit_count()
        if d == 3:
            bits = []
            mm = m
            while mm:
                b = (mm & -mm).bit_length() - 1
                bits.append(b)
                mm &= mm - 1
            edges.add(tuple(sorted(bits)))
        elif d > 3:
            raise ValueError(f"phase degree {d} > 3")
    return sorted(edges)


# ---------------------------------------------------------------------------
# Exact minimum vertex cover of a small hypergraph
# ---------------------------------------------------------------------------

def min_vertex_cover(edges, time_limit=None):
    """Exact minimum hitting set (vertex cover) for a small hypergraph.

    All edges have size <= 3.  Returns (size, sorted_cover, nodes).
    Deterministic branch-and-bound with greedy packing lower bound and
    greedy upper bound, plus connected-component splitting.
    """
    edges = sorted(set(tuple(sorted(e)) for e in edges))
    if not edges:
        return 0, [], 1

    # component splitting (incidence connectivity)
    parent = {}

    def find(x):
        parent.setdefault(x, x)
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[rb] = ra

    for e in edges:
        for v in e[1:]:
            union(e[0], v)
    comps = {}
    for e in edges:
        comps.setdefault(find(e[0]), []).append(e)

    if len(comps) > 1:
        total_size = 0
        total_cover = []
        nodes = 0
        for _, ce in sorted(comps.items()):
            s, cov, nd = min_vertex_cover(ce, time_limit=time_limit)
            total_size += s
            total_cover.extend(cov)
            nodes += nd
        return total_size, sorted(total_cover), nodes

    # one connected component: bitmask cover search
    n_edges = len(edges)
    full = (1 << n_edges) - 1
    verts = sorted({v for e in edges for v in e})
    cov = {}
    for v in verts:
        mask = 0
        for i, e in enumerate(edges):
            if v in e:
                mask |= (1 << i)
        cov[v] = mask
    edge_vars = [list(e) for e in edges]
    edge_vmasks = []
    for e in edges:
        vm = 0
        for v in e:
            vm |= (1 << verts.index(v))
        edge_vmasks.append(vm)
    vindex = {v: i for i, v in enumerate(verts)}

    # greedy upper bound
    rem = full
    greedy_sel = []
    while rem:
        v = max(verts, key=lambda x: ((cov[x] & rem).bit_count(), -x))
        greedy_sel.append(v)
        rem &= ~cov[v]
    best_size = len(greedy_sel)

    # quick greedy packing lower bound (global)
    def greedy_packing(rem, used_vmask=0, order=None):
        cnt = 0
        used = used_vmask
        it = range(n_edges) if order is None else order
        for idx in it:
            if (rem >> idx) & 1:
                em = edge_vmasks[idx]
                if (used & em) == 0:
                    used |= em
                    cnt += 1
        return cnt

    # order edges by degree sum ascending/descending heuristics for packing
    orders = [list(range(n_edges)),
              sorted(range(n_edges), key=lambda i: (
                  sum(cov[v].bit_count() for v in edge_vars[i]), i)),
              sorted(range(n_edges), key=lambda i: (
                  -sum(cov[v].bit_count() for v in edge_vars[i]), i))]

    def packing_lb(rem, used):
        return max(greedy_packing(rem, used, o) for o in orders)

    # vertex coverage count per edge; choose branch edge with small max
    order_edges = sorted(range(n_edges), key=lambda i: (
        min(cov[v].bit_count() for v in edge_vars[i]),
        sum(cov[v].bit_count() for v in edge_vars[i]), i))

    nodes = 0
    best = list(greedy_sel)

    def dfs(rem, chosen, limit, used):
        nonlocal best, best_size, nodes
        nodes += 1
        if rem == 0:
            if len(chosen) < best_size:
                best_size = len(chosen)
                best = list(chosen)
            return True
        if len(chosen) + packing_lb(rem, used) > limit:
            return False
        if len(chosen) >= limit:
            return False
        # pick an uncovered edge with fewest total active options; all 3
        pick = None
        for i in order_edges:
            if (rem >> i) & 1:
                pick = i
                break
        # branch on its vertices, descending coverage of remaining edges
        vs = sorted(edge_vars[pick], key=lambda v: (
            -((cov[v] & rem).bit_count()), v))
        for v in vs:
            newrem = rem & ~cov[v]
            chosen.append(v)
            if dfs(newrem, chosen, limit, used | (1 << vindex[v])):
                chosen.pop()
                return True
            chosen.pop()
        return False

    # iterative deepening from packing lower bound to greedy upper bound
    lb0 = packing_lb(full, 0)
    found = None
    for lim in range(lb0, best_size + 1):
        nodes = 0
        if dfs(full, [], lim, 0):
            found = list(best)
            break
    if found is None:
        found = list(best)
    # re-verify cover
    cover_set = set(found)
    for e in edges:
        assert any(v in cover_set for v in e), "invalid cover"
    return len(found), sorted(found), nodes


def greedy_disjoint_packing(edges):
    """Deterministic greedy vertex-disjoint edge packing (valid lower bound)."""
    used = set()
    chosen = []
    for e in sorted(set(tuple(sorted(e)) for e in edges)):
        if all(v not in used for v in e):
            chosen.append(e)
            used.update(e)
    return chosen


# ---------------------------------------------------------------------------
# Exact quadratic Gauss sum over GF(2)
# ---------------------------------------------------------------------------

def eval_quadratic_gauss_sum(poly, n):
    """Exact sum over x in F_2^n of (-1)^{P(x)}.

    P is an ANF set of masks of degree <= 2 on variables 0..n-1.
    Returns a Python int (0 or +/- 2^t), exact.
    """
    c = 0
    b_mask = 0
    A = [0] * n
    for m in poly:
        d = m.bit_count()
        if d == 0:
            c ^= 1
        elif d == 1:
            i = m.bit_length() - 1
            b_mask ^= (1 << i)
        elif d == 2:
            lo = m & -m
            i = lo.bit_length() - 1
            j = (m ^ lo).bit_length() - 1
            A[i] ^= (1 << j)
            A[j] ^= (1 << i)
        else:
            raise ValueError("non-quadratic polynomial passed to Gauss sum")

    # Nullspace of A (rows are equations A_ij v_j = 0).
    rows = A[:]
    pivots = []
    r = 0
    for col in range(n):
        piv = None
        for i in range(r, n):
            if (rows[i] >> col) & 1:
                piv = i
                break
        if piv is None:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        for i in range(n):
            if i != r and ((rows[i] >> col) & 1):
                rows[i] ^= rows[r]
        pivots.append(col)
        r += 1
    pivot_set = set(pivots)
    free_cols = [j for j in range(n) if j not in pivot_set]
    # RREF rows: for each pivot row ri (pivot col pivots[ri]),
    # v[piv] = sum_{free f in row} v[f].
    kernel = []
    for f in free_cols:
        v = 1 << f
        for ri, pcol in enumerate(pivots):
            if (rows[ri] >> f) & 1:
                v |= (1 << pcol)
        kernel.append(v)

    # Evaluate q(v) = sum_{i<j} A_ij v_i v_j (mod 2).
    def qval(v):
        val = 0
        mm = v
        while mm:
            lo = mm & -mm
            i = lo.bit_length() - 1
            # neighbors j > i in v
            higher = v & ~((1 << (i + 1)) - 1)
            val ^= ((A[i] & higher).bit_count() & 1)
            mm ^= lo
        return val

    def Qval(v):
        return qval(v) ^ ((b_mask & v).bit_count() & 1)

    # Sum vanishes unless Q(x+v)=Q(x) for every kernel vector v.
    for kv in kernel:
        if Qval(kv) != 0:
            return 0

    kdim = len(kernel)
    # complement W = span of unit vectors at pivot columns
    W = [1 << pcol for pcol in pivots]

    def B(u, v):
        # u^T A v mod2
        val = 0
        mm = u
        while mm:
            lo = mm & -mm
            i = lo.bit_length() - 1
            val ^= ((A[i] & v).bit_count() & 1)
            mm ^= lo
        return val & 1

    # symplectic Gram-Schmidt on W
    remaining = W[:]
    pairs = []
    while remaining:
        e = remaining.pop()
        fidx = None
        for idx, w in enumerate(remaining):
            if B(e, w):
                fidx = idx
                break
        if fidx is None:
            raise RuntimeError("alternating form degeneracy on complement")
        f = remaining.pop(fidx)
        pairs.append((e, f))
        newrem = []
        for v in remaining:
            a = B(v, f)
            b = B(v, e)
            if a:
                v ^= e
            if b:
                v ^= f
            newrem.append(v)
        remaining = newrem

    neg = 0
    for e, f in pairs:
        if Qval(e) == 1 and Qval(f) == 1:
            neg ^= 1
    # r = rank = n - kdim is even; exponent = kdim + r/2
    assert (n - kdim) % 2 == 0
    exp = kdim + (n - kdim) // 2
    val = 1 << exp
    if c ^ neg:
        val = -val
    return val


# ---------------------------------------------------------------------------
# Signed sum via minimum cubic cover + exact quadratic Gauss sums
# ---------------------------------------------------------------------------

def evaluate_phase_with_cover(phase, N, M, cover):
    """Exact 2^{-M} sum over all phase variables, branching over assignments
    to `cover` and using exact GF(2) Gauss elimination on each branch.
    Returns (Fraction total, nonzero_branch_count, branch_count)."""
    cover = sorted(cover)
    r = len(cover)
    base_masks = list(phase)
    total = Fraction(0, 1)
    nonzero_branches = 0
    branch_terms = 0
    for bits in range(1 << r):
        fixed = {}
        for j, v in enumerate(cover):
            fixed[v] = (bits >> j) & 1
        # substitute fixed variables into ANF
        newpoly = set()
        for m in base_masks:
            val = 1
            nm = m
            for v, b in fixed.items():
                if (nm >> v) & 1:
                    if b == 0:
                        val = 0
                        break
                    nm ^= (1 << v)
            if val:
                _toggle(newpoly, nm)
        # compress remaining variable ids
        rem_vars = [v for v in range(N) if v not in fixed]
        old_to_new = {v: i for i, v in enumerate(rem_vars)}
        poly = set()
        for m in newpoly:
            nm = 0
            mm = m
            while mm:
                lo = mm & -mm
                v = lo.bit_length() - 1
                nm |= (1 << old_to_new[v])
                mm ^= lo
            _toggle(poly, nm)
        val = eval_quadratic_gauss_sum(poly, len(rem_vars))
        branch_terms += 1
        if val:
            nonzero_branches += 1
        total += Fraction(val, 1 << M)
    return total, nonzero_branches, branch_terms


def signed_sum_quadratic_phase(n_vars, constraints, cover=None):
    """Compute 2^{-M} sum_{all vars} (-1)^{phase} exactly by branching on
    a minimum cover of the cubic hypergraph and Gauss elimination on each
    branch.  Returns dict with exact Fraction result and diagnostics."""
    phase, N, M, lstart = build_phase(n_vars, constraints)
    edges = cubic_edges(phase)
    if cover is None:
        r, cover, nodes = min_vertex_cover(edges)
    else:
        cover = sorted(cover)
        r = len(cover)
        nodes = 0
    result, nonzero_branches, branch_terms = evaluate_phase_with_cover(
        phase, N, M, cover)
    return {
        "value": result,
        "N": N,
        "M": M,
        "cubic_terms": len(edges),
        "r": r,
        "cover": cover,
        "branches": branch_terms,
        "nonzero_branches": nonzero_branches,
        "nodes": nodes,
    }


# ---------------------------------------------------------------------------
# Brute-force reference / exhaustive witness counts
# ---------------------------------------------------------------------------

def brute_quadratic_gauss_sum(poly, n):
    tot = 0
    for mask in range(1 << n):
        val = 0
        for m in poly:
            if (mask & m) == m:
                val ^= 1
        tot += -1 if val else 1
    return tot


def eval_circuit(circ, xbits):
    """Evaluate deterministic circuit (XOR/AND/MAJ constraints) on input bits."""
    # Compute forward with gate semantics from circuit meta/constraints.
    # We evaluate using the circuit construction order, not by solving.
    # Wires are created with constraints in order; we derive values by
    # replaying the gate metadata (AND/XOR/NOT/MAJ).
    vals = {}
    for i, v in enumerate(circ.inputs):
        vals[v] = xbits[i]
    # Walk constraints in creation order; each defining gate introduces an out.
    # For MAJ3 meta includes out; for XOR/NOT/AND also meta in add functions.
    # (We reconstruct via meta where output variable is identifiable.)
    for idx, C in enumerate(circ.constraints):
        meta = circ.meta[idx]
        kind = meta.get("kind")
        if kind == "AND":
            vals[meta["out"]] = vals[meta["ins"][0]] & vals[meta["ins"][1]]
        elif kind == "XOR":
            # out is the unique variable in C with index not in inputs? find
            # by stored order: XOR constraints are {out, u, v}
            vars_ = _monomial_vars_of(C)
            out = None
            # choose variable not yet assigned
            for v in vars_:
                if v not in vals:
                    out = v
                    break
            if out is None:
                # all assigned: check consistency
                continue
            others = [v for v in vars_ if v != out]
            val = 0
            for v in others:
                val ^= vals[v]
            if 0 in C:
                val ^= 1
            vals[out] = val
        elif kind == "NOT":
            vars_ = _monomial_vars_of(C)
            out = None
            for v in vars_:
                if v not in vals:
                    out = v
                    break
            if out is None:
                continue
            others = [v for v in vars_ if v != out]
            val = 1
            for v in others:
                val ^= vals[v]
            vals[out] = val
        elif kind == "MAJ3":
            a, b, c = meta["ins"]
            vals[meta["out"]] = 1 if (vals[a] + vals[b] + vals[c]) >= 2 else 0
        elif kind == "MAJ2":
            vars_ = _monomial_vars_of(C)
            out = None
            for v in vars_:
                if v not in vals:
                    out = v
                    break
            if out is None:
                continue
            others = [v for v in vars_ if v != out]
            # OR of two variables
            vals[out] = 1 if (vals[others[0]] | vals[others[1]]) else 0
    return vals


def _monomial_vars_of(C):
    out = []
    for m in C:
        mm = m
        while mm:
            lo = mm & -mm
            out.append(lo.bit_length() - 1)
            mm ^= lo
    return sorted(set(out))


def count_outputs_exhaustive(circ, out_vars):
    """Enumerate all input assignments; for each, unique gate witness values
    are computed; return Counter of output tuples and scalar-index map."""
    from collections import Counter
    cnt = Counter()
    table = {}
    b = len(circ.inputs)
    for x in range(1 << b):
        bits = [(x >> i) & 1 for i in range(b)]
        vals = eval_circuit(circ, bits)
        out = tuple(0 if ov == CONST0 else (1 if ov == CONST1 else vals[ov])
                    for ov in out_vars)
        cnt[out] += 1
        table.setdefault(out, []).append(x)
    return cnt, table


def count_with_constraints_exhaustive(circ, out_vars, fixed_out=None,
                                      fixed_input_bits=None):
    """Exhaustive count of inputs satisfying optional output equality and
    optional fixed input-bit prefix (dict input_pos->bit)."""
    b = len(circ.inputs)
    total = 0
    for x in range(1 << b):
        bits = [(x >> i) & 1 for i in range(b)]
        if fixed_input_bits:
            okpref = True
            for pos, bit in fixed_input_bits.items():
                if bits[pos] != bit:
                    okpref = False
                    break
            if not okpref:
                continue
        vals = eval_circuit(circ, bits)
        out = tuple(0 if ov == CONST0 else (1 if ov == CONST1 else vals[ov])
                    for ov in out_vars)
        if fixed_out is not None:
            if out != tuple(fixed_out):
                continue
        total += 1
    return total


# ---------------------------------------------------------------------------
# Target / prefix constraints helpers
# ---------------------------------------------------------------------------

def add_output_constraints(constraints, out_vars, target):
    cs = [set(c) for c in constraints]
    for ov, bit in zip(out_vars, target):
        if ov == CONST0:
            if bit != 0:
                cs.append({0})  # C=1 constant: infeasible
        elif ov == CONST1:
            if bit != 1:
                cs.append({0})
        else:
            C = {1 << ov}
            if bit:
                C.add(0)  # x + 1 = 0
            cs.append(C)
    return cs


def add_input_prefix_constraints(constraints, input_vars, prefix):
    cs = [set(c) for c in constraints]
    for pos, bit in prefix.items():
        iv = input_vars[pos]
        C = {1 << iv}
        if bit:
            C.add(0)
        cs.append(C)
    return cs


# ---------------------------------------------------------------------------
# Main experiment
# ---------------------------------------------------------------------------

def main():
    t0 = time.time()
    print("=" * 76)
    print("QUADRATIC-PHASE ELIMINATION TOY (Priority 9)")
    print("=" * 76)
    print("Python:", sys.version.split()[0])

    # ---- sanity checks of exact Gauss elimination against brute force ----
    print("\n[1] Exact quadratic Gauss-sum engine sanity checks")
    import random
    rng = random.Random(20261215)
    checked = 0
    for n in range(1, 8):
        for _ in range(30):
            poly = set()
            for i in range(n):
                if rng.randrange(2):
                    _toggle(poly, 1 << i)
            for i in range(n):
                for j in range(i + 1, n):
                    if rng.randrange(2):
                        _toggle(poly, (1 << i) | (1 << j))
            if rng.randrange(2):
                _toggle(poly, 0)
            fast = eval_quadratic_gauss_sum(poly, n)
            slow = brute_quadratic_gauss_sum(poly, n)
            assert fast == slow, (n, poly, fast, slow)
            checked += 1
    # single AND-gate indicator formula direct check over all x,y,z,lambda
    C = {1 << 2, (1 << 0) | (1 << 1)}  # z + xy
    # z=0,v0,v1 ; lambda index3 => N=4
    phase = set()
    for m in C:
        _toggle(phase, m | (1 << 3))
    lams = 0
    for x in range(2):
        for y in range(2):
            for z in range(2):
                s = 0
                for lam in range(2):
                    val = ((z ^ (x & y)) & lam)
                    s += -1 if val else 1
                lams += s
    assert lams == 4 * 2  # sum over lam = 2*1_{z=xy}; 4 valid over x,y,z
    print(f"  random quadratic GF(2) Gauss sums vs brute: {checked}/{checked} exact")
    print("  single AND indicator formula 2^{-1} sum_lambda (-1)^{lambda(z+xy)}: exact")

    # exactness of the hypergraph minimum vertex cover solver on small instances
    rng2 = random.Random(20261216)
    vc_checked = 0
    for _ in range(80):
        nv = rng2.randint(3, 7)
        ne = rng2.randint(1, 7)
        es = set()
        for __ in range(ne):
            es.add(tuple(sorted(rng2.sample(range(nv), 3))))
        es = sorted(es)
        rv, cv, nd = min_vertex_cover(es)
        allv = sorted({v for e in es for v in e})
        brute = len(allv) + 1
        for mask in range(1 << len(allv)):
            cnt = mask.bit_count()
            if cnt >= brute:
                continue
            S = {allv[i] for i in range(len(allv)) if (mask >> i) & 1}
            if all(any(v in S for v in e) for e in es):
                brute = cnt
        assert rv == brute
        assert all(any(v in set(cv) for v in e) for e in es)
        vc_checked += 1
    print(f"  hypergraph min vertex cover vs brute force: {vc_checked}/{vc_checked} exact")

    # ---- positive control: affine circuit r=0 ----
    print("\n[2] Positive control: affine (XOR/NOT only) circuit")
    aff = Circuit()
    xin = [aff.new_var(f"x{i}") for i in range(4)]
    aff.inputs = xin
    # invertible affine map on 4 bits: y0=x0+x1, y1=x1+x2+1, y2=x2+x3, y3=x3
    y0 = aff.add_xor(xin[0], xin[1], "y0")
    y1 = aff.add_xor(aff.add_xor(xin[1], xin[2], "t1"), CONST1, "y1")
    y2 = aff.add_xor(xin[2], xin[3], "y2")
    y3 = xin[3]
    aff.outputs = [y0, y1, y2, y3]
    base = aff.constraints
    phase, N, M, ls = build_phase(aff.n, base)
    edges = cubic_edges(phase)
    r, cover, nodes = min_vertex_cover(edges)
    res = signed_sum_quadratic_phase(aff.n, base, cover=cover)
    cnts, tab = count_outputs_exhaustive(aff, aff.outputs)
    all_ok = all(v == 1 for v in cnts.values()) and len(cnts) == 16 and res["value"] == 16
    print(f"  circuit vars={aff.n}, constraints={M}, phase N={N}, cubic terms={len(edges)}, r={r}")
    print(f"  unspecialized signed sum = {res['value']} (expected 16); exhaustive outputs all unique: {all_ok}")
    # fix all 4 output bits to a target; count should be 1
    tgt = (1, 0, 1, 1)
    cs = add_output_constraints(base, aff.outputs, tgt)
    res2 = signed_sum_quadratic_phase(aff.n, cs)
    ex2 = count_with_constraints_exhaustive(aff, aff.outputs, fixed_out=tgt)
    assert res2["value"] == ex2 == 1
    print(f"  target {tgt}: Gauss count={res2['value']}, exhaustive={ex2}, cubic={res2['cubic_terms']}, r={res2['r']}")

    # ---- arithmetic multiplier encodings ----
    print("\n[3] Tiny truncated modular multipliers (mod 2^w)")
    variants = []
    for w in [2, 3, 4]:
        for style, label in [("majority", "std_majority"),
                             ("andgate", "andgate_carry")]:
            circ = build_truncated_multiplier(w, style=style)
            variants.append((w, label, circ))
        circ = build_truncated_multiplier(w, style="majority")
        variants.append((w, "redundant3", make_redundant(circ, "red3")))
        variants.append((w, "duplicate", make_redundant(circ, "dup")))
    print(f"{'w':>2} {'encoding':<16} {'vars':>4} {'cons':>4} {'N':>4} {'cubic':>5} {'r':>2} {'pack':>4} {'branches':>8}")
    hyper_results = {}
    for w, label, circ in variants:
        base = circ.constraints
        phase, N, M, ls = build_phase(circ.n, base)
        edges = cubic_edges(phase)
        r, cover, nodes = min_vertex_cover(edges)
        pack = greedy_disjoint_packing(edges)
        hyper_results[(w, label)] = (circ, r, cover, pack)
        print(f"{w:>2} {label:<16} {circ.n:>4} {M:>4} {N:>4} {len(edges):>5} {r:>2} {len(pack):>4} {1 << r:>8}")

    print("\n  Explicit vertex-disjoint AND-term lower bound (standard majority):")
    print("  each anti-diagonal partial product p(i,w-1-i)=a_i AND b_(w-1-i) yields")
    print("  cubic term lambda_{p} a_i b_(w-1-i); these w terms are pairwise variable-disjoint.")
    for w in [2, 3, 4]:
        circ = hyper_results[(w, "std_majority")][0]
        phase, N, M, ls = build_phase(circ.n, circ.constraints)
        ph_edges = set(cubic_edges(phase))
        match = []
        for i in range(w):
            j = w - 1 - i
            found = None
            for (idx, outv, u, v) in circ.and_records:
                if {u, v} == {i, w + j}:
                    found = (idx, outv, u, v)
                    break
            assert found is not None
            idx, outv, u, v = found
            e = tuple(sorted((circ.n + idx, u, v)))
            assert e in ph_edges, (w, i, e)
            match.append(frozenset(e))
        used = set()
        for e in match:
            assert not (used & e), "matching edges not disjoint"
            used |= e
        assert len(match) == w
        print(f"    w={w}: certified disjoint AND edges = {w}  =>  r >= {w}  "
              f"(exact measured r={hyper_results[(w, 'std_majority')][1]})")

    # ---- exact verification on small multipliers ----
    print("\n[4] Exhaustive verification of signed sums on multiplier instances")
    verify_cases = []
    for w in [2, 3]:
        for label in ["std_majority", "andgate_carry", "redundant3", "duplicate"]:
            circ, r, cover, pack = hyper_results[(w, label)]
            verify_cases.append((w, label, circ))
    # plus w=4 standard only if branch count manageable
    circ4, r4, cov4, pk4 = hyper_results[(4, "std_majority")]
    if (1 << r4) <= 4096:
        verify_cases.append((4, "std_majority", circ4))

    ver_lines = []
    for w, label, circ in verify_cases:
        out_vars = circ.outputs
        # (a) output LSB target-bit restriction: count inputs with lsb of product = 1
        tbit = 1
        cs = add_output_constraints(circ.constraints, [out_vars[0]], (tbit,))
        res = signed_sum_quadratic_phase(circ.n, cs)
        ex = count_with_constraints_exhaustive(circ, out_vars)  # placeholder
        # exhaustive count with output bit
        ex = 0
        for x in range(1 << len(circ.inputs)):
            bits = [(x >> i) & 1 for i in range(len(circ.inputs))]
            vals = eval_circuit(circ, bits)
            ov = out_vars[0]
            valbit = 0 if ov == CONST0 else (1 if ov == CONST1 else vals[ov])
            if valbit == tbit:
                ex += 1
        assert res["value"] == ex, (w, label, "lsb", res["value"], ex)
        ver_lines.append((w, label, "out_bit0=1", ex, res))
        # (b) full output target = 0 mod 2^w (always reachable; count = 2^w? pairs with product 0 mod 2^w)
        target = tuple([0] * w)
        cs = add_output_constraints(circ.constraints, out_vars, target)
        res = signed_sum_quadratic_phase(circ.n, cs)
        ex = count_with_constraints_exhaustive(circ, out_vars, fixed_out=target)
        assert res["value"] == ex, (w, label, "target0", res["value"], ex)
        ver_lines.append((w, label, "full_output=0", ex, res))
        # (c) full output target = 1..maybe one nontrivial target 1
        target = tuple([1] + [0] * (w - 1))
        cs = add_output_constraints(circ.constraints, out_vars, target)
        res = signed_sum_quadratic_phase(circ.n, cs)
        ex = count_with_constraints_exhaustive(circ, out_vars, fixed_out=target)
        assert res["value"] == ex, (w, label, "target1", res["value"], ex)
        ver_lines.append((w, label, "full_output=1", ex, res))

    print(f"{'w':>2} {'encoding':<16} {'restriction':<15} {'exh':>4} {'gauss':>6} {'N':>4} {'cubic':>5} {'r':>2} {'branches':>8} {'nz':>5}")
    for w, label, restr, ex, res in ver_lines:
        print(f"{w:>2} {label:<16} {restr:<15} {ex:>4} {str(res['value']):>6} {res['N']:>4} "
              f"{res['cubic_terms']:>5} {res['r']:>2} {res['branches']:>8} {res['nonzero_branches']:>5}")

    # ---- wire elimination ----
    print("\n[5] Wire elimination of linear-XOR wires (degree<=2 preserved)")

    def eliminate_linear_wires(circ, keep_out, keep_in):
        constraints = [set(c) for c in circ.constraints]
        n = circ.n
        keep = set(keep_out) | set(keep_in)
        # map current ids -> original ids for tracking kept variables
        # We renumber masks; track positions of kept vars dynamically.
        cur_keep = set(keep)
        changed = True
        while changed:
            changed = False
            for idx, C in enumerate(constraints):
                if len(C) == 0:
                    continue
                if not all(m.bit_count() <= 1 for m in C):
                    continue
                cand = None
                for m in C:
                    if m != 0:
                        v = m.bit_length() - 1
                        if v not in cur_keep:
                            cand = v
                            break
                if cand is None:
                    continue
                v = cand
                E = set()
                for m in C:
                    mm = m ^ (1 << v) if ((m >> v) & 1) else m
                    if mm in E:
                        E.remove(mm)
                    else:
                        E.add(mm)
                newcons = []
                for j, C2 in enumerate(constraints):
                    if j == idx:
                        continue
                    if any((m >> v) & 1 for m in C2):
                        C3 = set()
                        for m in C2:
                            if (m >> v) & 1:
                                rest = m ^ (1 << v)
                                for em in E:
                                    _toggle(C3, em | rest)
                            else:
                                _toggle(C3, m)
                        C2 = C3
                    if C2:
                        newcons.append(C2)
                def renum(m):
                    low = m & ((1 << v) - 1)
                    high = m >> (v + 1)
                    return low | (high << v)
                newcons = [{renum(m) for m in C2} for C2 in newcons]
                newcons = [C2 for C2 in newcons if C2]
                cur_keep = {x - 1 if x > v else x for x in cur_keep if x != v}
                constraints = newcons
                n -= 1
                changed = True
                break
        return constraints, n, cur_keep

    def elim_with_labels(circ, keep_out, keep_in):
        """Eliminate non-kept linear-XOR wires by affine substitution.

        Every constraint remains degree <= 2, so the multiplier phase stays
        degree <= 3.  Returns (constraints, n_vars, old_to_new_kept_map).
        """
        constraints = [set(c) for c in circ.constraints]
        n = circ.n
        labels = list(range(n))      # current id -> original circuit id
        keep_orig = set(keep_out) | set(keep_in)
        changed = True
        while changed:
            changed = False
            for idx, C in enumerate(constraints):
                if not all(m.bit_count() <= 1 for m in C):
                    continue
                cand = None
                for m in C:
                    if m != 0:
                        v = m.bit_length() - 1
                        if labels[v] not in keep_orig:
                            cand = v
                            break
                if cand is None:
                    continue
                v = cand
                # linear C = x_v + R; solve x_v = R (term x_v is dropped)
                E = set()
                for m in C:
                    if m == (1 << v):
                        continue
                    _toggle(E, m)
                newcons = []
                for j, C2 in enumerate(constraints):
                    if j == idx:
                        continue
                    if any((m >> v) & 1 for m in C2):
                        C3 = set()
                        for m in C2:
                            if (m >> v) & 1:
                                rest = m ^ (1 << v)
                                for em in E:
                                    _toggle(C3, em | rest)
                            else:
                                _toggle(C3, m)
                        C2 = C3
                    if C2:
                        newcons.append(C2)
                def renum(m):
                    low = m & ((1 << v) - 1)
                    high = m >> (v + 1)
                    return low | (high << v)
                newcons = [{renum(m) for m in C2} for C2 in newcons]
                newcons = [C2 for C2 in newcons if C2]
                labels.pop(v)
                constraints = newcons
                n -= 1
                changed = True
                break
        old_to_new = {orig: newid for newid, orig in enumerate(labels)}
        return constraints, n, old_to_new

    for w in [2, 3, 4]:
        circ = build_truncated_multiplier(w, style="majority")
        cons_e, n_e, old2new = elim_with_labels(
            circ, [v for v in circ.outputs if v >= 0], circ.inputs)
        phase, N, M, ls = build_phase(n_e, cons_e)
        edges = cubic_edges(phase)
        r, cover, nodes = min_vertex_cover(edges)
        print(f"  w={w}: vars {circ.n}->{n_e}, cons {len(circ.constraints)}->{M}, "
              f"phase N={N}, cubic {len(edges)}, r={r}, pack={len(greedy_disjoint_packing(edges))}")
        # verify target 0 (and LSB bit) on w=2,3 if manageable
        if w <= 3:
            out_e = [old2new[v] if v >= 0 else v for v in circ.outputs]
            in_e = [old2new[v] for v in circ.inputs]
            target = tuple([0] * w)
            cs = add_output_constraints(cons_e, out_e, target)
            res = signed_sum_quadratic_phase(n_e, cs, cover=None)
            ex = count_with_constraints_exhaustive(circ, circ.outputs, fixed_out=target)
            assert res["value"] == ex, (w, "wireelim", res["value"], ex)
            print(f"        target0: gauss={res['value']} exhaustive={ex} (N={res['N']}, r={res['r']})")
        if w == 4 and r <= 12:
            out_e = [old2new[v] if v >= 0 else v for v in circ.outputs]
            target = tuple([0] * w)
            cs = add_output_constraints(cons_e, out_e, target)
            res = signed_sum_quadratic_phase(n_e, cs, cover=None)
            ex = count_with_constraints_exhaustive(circ, circ.outputs, fixed_out=target)
            assert res["value"] == ex, (w, "wireelim4", res["value"], ex)
            print(f"        target0: gauss={res['value']} exhaustive={ex} (N={res['N']}, r={res['r']})")

    # ---- linear substitutions on the standard multiplier phase ----
    print("\n[6] Linear variable substitutions (invertible affine changes)")

    def substitute_phase_linear(phase, N, mapping):
        """mapping: old var -> ANF set of masks (linear/constant) in same
        variable index set.  Invertible on its support; returns new phase."""
        out = set()
        for m in phase:
            # multiply the mapped linear forms for vars in m
            poly = {0}
            mm = m
            while mm:
                lo = mm & -mm
                v = lo.bit_length() - 1
                poly = poly_mul(poly, mapping[v])
                mm ^= lo
                if not poly:
                    break
            for t in poly:
                _toggle(out, t)
        maxdeg = max((t.bit_count() for t in out), default=0)
        if maxdeg > 3:
            raise ValueError(f"substitution increased degree to {maxdeg}")
        return out

    def make_input_mix_mapping(N, orig_n, circ, w, which=("a", "b")):
        # map old variables to new variables in same slots; triangular invertible
        mapping = {i: {1 << i} for i in range(N)}
        for prefix in which:
            base = 0 if prefix == "a" else w
            # old var (base+i) = new (base+i) + new (base+i-1) for i>=1
            for i in range(1, w):
                old = base + i
                mapping[old] = {1 << old, 1 << (old - 1)}
        return mapping

    def make_lambda_mix_mapping(N, orig_n, M, step=1):
        # new basis of multipliers: old lambda_i = new lambda_i + new lambda_{i+step}
        # for i where i+step<M, a simple invertible upper-triangular shear
        # (this mapping is invertible because it is I + shift^step on F2^M,
        # not always invertible if shift^step cycles; restrict to disjoint pairs)
        mapping = {i: {1 << i} for i in range(N)}
        lstart = orig_n
        for i in range(0, M - step, 2 * step):
            # swap/shear on pair (i, i+step): old_i = new_i + new_j, old_j=new_j
            mapping[lstart + i] = {1 << (lstart + i), 1 << (lstart + i + step)}
        return mapping

    for w in [2, 3, 4]:
        circ, r0, cov0, pack0 = hyper_results[(w, "std_majority")]
        base = circ.constraints
        phase, N, M, ls = build_phase(circ.n, base)
        # input mix both operands
        for which in [("a",), ("b",), ("a", "b")]:
            mp = make_input_mix_mapping(N, circ.n, circ, w, which)
            ph2 = substitute_phase_linear(phase, N, mp)
            edges2 = cubic_edges(ph2)
            r2, cov2, nd2 = min_vertex_cover(edges2)
            pk2 = greedy_disjoint_packing(edges2)
            print(f"  w={w} input_mix{which}: cubic {len(cubic_edges(phase))}->{len(edges2)}, "
                  f"r {r0}->{r2}, pack {len(pack0)}->{len(pk2)}")
            if w == 2:
                ev, _, _ = evaluate_phase_with_cover(ph2, N, M, cov2)
                assert ev == Fraction(1 << (2 * w), 1)
                print(f"        exact substituted signed sum={ev} (matches unsubstituted 2^{2 * w})")
        # multiplier pair shear
        mp = make_lambda_mix_mapping(N, circ.n, M, step=1)
        ph2 = substitute_phase_linear(phase, N, mp)
        edges2 = cubic_edges(ph2)
        r2, cov2, nd2 = min_vertex_cover(edges2)
        pk2 = greedy_disjoint_packing(edges2)
        print(f"  w={w} lambda_pair_shear: cubic {len(cubic_edges(phase))}->{len(edges2)}, "
              f"r {r0}->{r2}, pack {len(pack0)}->{len(pk2)}")
        if w == 2:
            ev, _, _ = evaluate_phase_with_cover(ph2, N, M, cov2)
            assert ev == Fraction(1 << (2 * w), 1)
            print(f"        exact substituted signed sum={ev} (matches unsubstituted 2^{2 * w})")

    # ---- elliptic toys ----
    print("\n[7] Tiny elliptic toys: scalar multiplication map on E(F_p), order 7 and 11")

    def ec_add(P, Q, p, a):
        if P is None:
            return Q
        if Q is None:
            return P
        x1, y1 = P
        x2, y2 = Q
        if (x1 - x2) % p == 0 and (y1 + y2) % p == 0:
            return None
        if P != Q:
            lam = ((y2 - y1) * pow((x2 - x1) % p, -1, p)) % p
        else:
            lam = ((3 * x1 * x1 + a) * pow((2 * y1) % p, -1, p)) % p
        x3 = (lam * lam - x1 - x2) % p
        y3 = (lam * (x1 - x3) - y1) % p
        return (x3, y3)

    def run_elliptic_case(tag, p, a, b, n_in):
        pts = [None]
        for x in range(p):
            for y in range(p):
                if (y * y - (x * x * x + a * x + b)) % p == 0:
                    pts.append((x, y))
        n = len(pts)
        assert n % 2 == 1
        G = None
        for P in pts[1:]:
            cur = P
            mults = [None, P]
            for k in range(2, n + 1):
                cur = ec_add(cur, P, p, a)
                mults.append(cur)
            if len(set(mults[:n])) == n:
                G = P
                break
        assert G is not None
        multiples = [None]
        cur = G
        for k in range(1, n):
            multiples.append(cur)
            cur = ec_add(cur, G, p, a)
        order_map = {P: i for i, P in enumerate(multiples)}
        assert order_map[None] == 0 and len(order_map) == n
        n_out = (n - 1).bit_length()

        def scalar_forward(k):
            return order_map[multiples[k % n]]

        # Exact ANF synthesis of the truth table of the forward scalar map
        # using only AND/XOR gates with quadratic gate constraints.
        anf_bits = []
        for outbit in range(n_out):
            f = [((scalar_forward(k) >> outbit) & 1) for k in range(1 << n_in)]
            coeff = f[:]
            for i in range(n_in):
                for mask in range(1 << n_in):
                    if mask & (1 << i):
                        coeff[mask] ^= coeff[mask ^ (1 << i)]
            anf_bits.append({mask for mask, c in enumerate(coeff) if c})
        ell = Circuit()
        xin = [ell.new_var(f"k{i}") for i in range(n_in)]
        ell.inputs = xin
        mon_cache = {}

        def synth_monomial(mask):
            if mask == 0:
                return CONST1
            if mask in mon_cache:
                return mon_cache[mask]
            bits = [i for i in range(n_in) if (mask >> i) & 1]
            if len(bits) == 1:
                sig = xin[bits[0]]
            else:
                sig = xin[bits[0]]
                for bpos in bits[1:]:
                    sig = ell.add_and(sig, xin[bpos], f"m{mask}_{bpos}")
            mon_cache[mask] = sig
            return sig

        out_vars = []
        for ob in range(n_out):
            sig = CONST0
            for mask in sorted(anf_bits[ob]):
                sig = ell.add_xor(sig, synth_monomial(mask), f"o{ob}_{mask}")
            out_vars.append(sig)
        ell.outputs = out_vars
        phase, N, M, ls = build_phase(ell.n, ell.constraints)
        edges = cubic_edges(phase)
        r_ell, cover_ell, nodes_ell = min_vertex_cover(edges)
        pack_ell = greedy_disjoint_packing(edges)
        cnts, tab = count_outputs_exhaustive(ell, ell.outputs)
        print(f"\n  [{tag}] E/F_{p}: y^2=x^3+{a}x+{b}, #E={n}, G={G}, "
              f"scalar bits={n_in}, point-index bits={n_out}")
        print(f"    truth table k->index: {[scalar_forward(k) for k in range(1 << n_in)]}")
        print(f"    circuit vars={ell.n}, constraints={len(ell.constraints)}, "
              f"AND gates={len(ell.and_records)}, phase N={N}")
        print(f"    cubic terms={len(edges)}, r={r_ell}, greedy disjoint pack={len(pack_ell)}, "
              f"branches={1 << r_ell}")
        print(f"    exhaustive output-index counts: "
              f"{ {k: v for k, v in sorted(cnts.items())} }")
        unique_ks = [k for k in range(n) if cnts[tuple((scalar_forward(k) >> i) & 1
                                                       for i in range(n_out))] == 1]
        print(f"    unique-preimage targets among k in 0..{n-1}: {unique_ks}")
        # Verify full-target count (1 for unique targets) and a 2-bit scalar
        # prefix count for every unique target.
        for k in unique_ks:
            target_idx = scalar_forward(k)
            target = tuple((target_idx >> i) & 1 for i in range(n_out))
            base_cs = add_output_constraints(ell.constraints, ell.outputs, target)
            res = signed_sum_quadratic_phase(ell.n, base_cs)
            ex = count_with_constraints_exhaustive(ell, ell.outputs, fixed_out=target)
            assert res["value"] == ex == 1, (tag, k, res["value"], ex)
            prefix = {0: k & 1, 1: (k >> 1) & 1}
            cs2 = add_input_prefix_constraints(base_cs, ell.inputs, prefix)
            res2 = signed_sum_quadratic_phase(ell.n, cs2)
            ex2 = count_with_constraints_exhaustive(ell, ell.outputs, fixed_out=target,
                                                    fixed_input_bits=prefix)
            assert res2["value"] == ex2, (tag, k, res2["value"], ex2)
            print(f"      k={k} Qidx={target_idx}: full-target={res['value']} (exh {ex}); "
                  f"prefix s0s1=({prefix[0]},{prefix[1]})={res2['value']} (exh {ex2}) "
                  f"[r={res2['r']}]")
        # All scalar prefixes for one unique target: exactly one prefix gives 1.
        k = unique_ks[len(unique_ks) // 2]
        target_idx = scalar_forward(k)
        target = tuple((target_idx >> i) & 1 for i in range(n_out))
        base_cs = add_output_constraints(ell.constraints, ell.outputs, target)
        ones = []
        maxr = r_ell
        for prefix_val in range(1 << n_in):
            prefix = {i: (prefix_val >> i) & 1 for i in range(n_in)}
            cs2 = add_input_prefix_constraints(base_cs, ell.inputs, prefix)
            res2 = signed_sum_quadratic_phase(ell.n, cs2)
            ex2 = count_with_constraints_exhaustive(ell, ell.outputs, fixed_out=target,
                                                    fixed_input_bits=prefix)
            assert res2["value"] == ex2
            maxr = max(maxr, res2["r"])
            if res2["value"] == 1:
                ones.append(prefix_val)
        assert ones == [k], (tag, ones, k)
        print(f"    all {1 << n_in} full scalar prefixes for k={k}: exact 1 only at "
              f"prefix {k:0{n_in}b}, 0 elsewhere (verified); max r={maxr}")

    run_elliptic_case("elliptic-7", 3, 2, 1, 3)
    run_elliptic_case("elliptic-11", 7, 1, 6, 4)

    # ---- cost accounting / runtime summary ----
    elapsed = time.time() - t0
    print("\n" + "=" * 76)
    print("SUMMARY")
    print("=" * 76)
    print(f"total runtime: {elapsed:.3f} s")
    # print explicit packing certificate for standard w=4 multiplier
    circ4, r4, cov4, pack4 = hyper_results[(4, "std_majority")]
    print(f"standard w=4 multiplier: vars={circ4.n}, constraints={len(circ4.constraints)}, "
          f"r={r4}, greedy disjoint packing={len(pack4)}")
    print("all exact Gauss sums matched exhaustive witness counts in every verified instance")


if __name__ == "__main__":
    main()
