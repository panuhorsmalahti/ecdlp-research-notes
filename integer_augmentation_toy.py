#!/usr/bin/env python3
"""
Smallest exact falsifiable study of integer augmentation using short kernel
moves (Graver / conformally minimal moves) for tiny arithmetic circuits.

Scope and warning
-----------------
This is a finite, exact-integer diagnostic study for Priority 6 of
CODEX_NEXT_IDEAS_6.md (and the accounting standard in its Sec. 3).
It does NOT claim an O(n^(1/3)) algorithm, an ECDLP break, or a polynomial
solver for inverse arithmetic.  Every number is an exact Python integer.

Formulation used throughout
---------------------------
For a fixture we build an integer matrix A in Z^{m x N} and a right-hand
side b_Q, so that the arithmetic constraints are

    A z = b_Q,      l <= z <= u,      z in Z^N,

where z contains bit, carry, quotient and gate variables.  Bounds include
the target pins (l_i = u_i = target bit/value).  The lattice fibre is

    F_Q = { z in Z^N : A z = b_Q }.

For any z in F_Q the total box violation is

    V(z) = sum_i [ max(0, l_i - z_i) + max(0, z_i - u_i) ],

a separable convex integer-valued function.  Bounded feasibility is exactly
V(z)=0; if no bounded point exists the global optimum is V* = min_{F_Q} V > 0.

A kernel move is g in ker_Z(A) = { g in Z^N : A g = 0 }.  The conformal
order is g <=_c h iff g_i h_i >= 0 and |g_i| <= |h_i| for every i.  The
Graver basis G(A) is the finite set of nonzero conformally minimal elements
of ker_Z(A) (centrally symmetric).  A move g is applicable at z with step
alpha >= 1 by z -> z + alpha g; it improves if V(z + alpha g) < V(z).
A local minimum for a move set M is a point z in F_Q with no g in M and
alpha >= 1 such that V(z + alpha g) < V(z).

For full G(A), separable-convex Graver augmentation is exact: every
non-global point has an improving Graver move (so local minima are global).
The experiment asks what happens with short moves M_s = {g in G(A):
support(g) <= s}, and whether the Graver basis itself is small/short.

Exact Graver enumeration used here
----------------------------------
We enumerate ALL integer vectors g with 0 < ||g||_1 <= L by support,
positive composition and signs, retain those with A g = 0, and filter by
conformal minimality (checking smaller-l1 minimal elements).  This returns
EXACTLY the Graver elements with l1 <= L.  It is COMPLETE for G(A) only if
L reaches a valid universal bound.  The classical bound (De Loera-Hemmecke-
Onn) for A with m rows and max |a_ij| = Delta is

    ||g||_1 <= (2 m Delta + 1)^m        for every Graver element g.

For one-row matrices this is 2*Delta+1 (used to certify CMUL k=2 and the
1-bit adder).  For network incidence matrices (totally unimodular) the
Graver basis consists of simple-cycle circulations (coeff +/-1, l1 <=
number of nodes), which certifies the positive controls.  For all other
fixtures we report the cutoff L, the universal bound (or that it is huge),
and label the enumeration PARTIAL when L < the bound.  Absence of a move
above the cutoff is never inferred except where certified.

Run:  python integer_augmentation_toy.py > integer_augmentation_output.txt
"""

from __future__ import annotations

import itertools
import math
import random
import sys
import time
from fractions import Fraction

MAX_STARTS = 24
RNG_SEED = 20261216


# ---------------------------------------------------------------------------
# Exact elementary linear algebra and violations
# ---------------------------------------------------------------------------

def sieve_rank_q(A):
    """Exact rank over Q by Fraction Gaussian elimination."""
    if not A:
        return 0
    M = [[Fraction(x) for x in row] for row in A]
    m = len(M)
    n = len(M[0])
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if M[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        pv = M[r][c]
        for i in range(r + 1, m):
            if M[i][c] != 0:
                fac = M[i][c] / pv
                for j in range(c, n):
                    M[i][j] -= fac * M[r][j]
        r += 1
        if r == m:
            break
    return r


def matvec(A, z):
    return [sum(a * b for a, b in zip(row, z)) for row in A]


def in_kernel(A, g):
    for row in A:
        s = 0
        for a, b in zip(row, g):
            s += a * b
        if s != 0:
            return False
    return True


def within(z, l, u):
    return all(li <= zi <= ui for zi, li, ui in zip(z, l, u))


def violation(z, l, u):
    s = 0
    for zi, li, ui in zip(z, l, u):
        if zi < li:
            s += li - zi
        elif zi > ui:
            s += zi - ui
    return s


def box_slacks(z, l, u):
    """
    Nonnegative slacks turning box constraints into equalities:
        z_i - p_i + a_i = l_i,   p_i,a_i >= 0
        z_i + q_i - b_i = u_i,   q_i,b_i >= 0
    with p_i=max(0,z_i-l_i), a_i=max(0,l_i-z_i), q_i=max(0,u_i-z_i),
    b_i=max(0,z_i-u_i).  Objective sum(a_i+b_i) equals V(z).
    (At a fibre start A z = b_Q, split equality slacks s+,s- are both 0.)
    """
    p, a, q, bb = [], [], [], []
    for zi, li, ui in zip(z, l, u):
        p.append(max(0, zi - li))
        a.append(max(0, li - zi))
        q.append(max(0, ui - zi))
        bb.append(max(0, zi - ui))
    return p, a, q, bb


def support_size(g):
    return sum(1 for x in g if x != 0)


def max_abs(g):
    return max(abs(x) for x in g)


# ---------------------------------------------------------------------------
# Exact bounded-l1 Graver enumeration
# ---------------------------------------------------------------------------

def count_l1_vectors(N, L):
    tot = 0
    for ell in range(1, L + 1):
        for s in range(1, min(ell, N) + 1):
            tot += math.comb(N, s) * math.comb(ell - 1, s - 1) * (2 ** s)
    return tot


def _positive_compositions(total, parts):
    if parts == 1:
        yield (total,)
        return
    max_first = total - parts + 1
    for first in range(1, max_first + 1):
        for rest in _positive_compositions(total - first, parts - 1):
            yield (first,) + rest


def _signed_compositions_cache(N, L):
    """For each (ell, s), all signed positive integer s-tuples summing in l1 to ell."""
    cache = {}
    for s in range(1, min(L, N) + 1):
        for ell in range(s, L + 1):
            vals = []
            for comp in _positive_compositions(ell, s):
                for signs in itertools.product((1, -1), repeat=s):
                    vals.append(tuple(signs[j] * comp[j] for j in range(s)))
            cache[(ell, s)] = vals
    return cache


def enumerate_graver_bounded(A, L, max_candidates=None):
    """
    Exact enumeration of all conformally minimal kernel moves with l1 <= L.
    Returns (moves, stats).  moves is the oriented list (contains both g and -g).
    If max_candidates is exceeded, the cutoff is deterministically lowered to
    the largest L_eff with count_l1_vectors(N, L_eff) <= max_candidates, and
    stats records requested_L, L=L_eff and cutoff_shrunk=True.  The result is
    exact for l1 <= L_eff (never an arbitrary prefix).
    """
    m = len(A)
    N = len(A[0])
    requested_L = L
    total_candidates = count_l1_vectors(N, L)
    cutoff_shrunk = False
    if max_candidates is not None and total_candidates > max_candidates:
        L_eff = 0
        for ell in range(1, L + 1):
            if count_l1_vectors(N, ell) <= max_candidates:
                L_eff = ell
            else:
                break
        L = L_eff
        cutoff_shrunk = True
        total_candidates = count_l1_vectors(N, L)
    cache = _signed_compositions_cache(N, L)

    kernel_vectors = []
    scanned = 0
    for s in range(1, min(L, N) + 1):
        for S in itertools.combinations(range(N), s):
            cols = [tuple(A[r][idx] for r in range(m)) for idx in S]
            # Skip a support if any resulting row cannot vanish?  Simple sparse dot.
            for ell in range(s, L + 1):
                for vals in cache[(ell, s)]:
                    scanned += 1
                    ok = True
                    for r in range(m):
                        acc = 0
                        for idx_local in range(s):
                            acc += cols[idx_local][r] * vals[idx_local]
                        if acc != 0:
                            ok = False
                            break
                    if ok:
                        g = [0] * N
                        for idx_local in range(s):
                            g[S[idx_local]] = vals[idx_local]
                        kernel_vectors.append(tuple(g))

    # Sort by l1, then lexicographically; filter conformal minima.
    kernel_vectors.sort(key=lambda g: (sum(abs(x) for x in g), g))
    minimal = []
    by_sign = {}  # (posmask, negmask) -> list of minimal vectors
    for g in kernel_vectors:
        pos = 0
        neg = 0
        supp = []
        for i, v in enumerate(g):
            if v > 0:
                pos |= 1 << i
                supp.append(i)
            elif v < 0:
                neg |= 1 << i
                supp.append(i)
        dominated = False
        hp = pos
        while True:
            hn = neg
            while True:
                if hp or hn:
                    lst = by_sign.get((hp, hn))
                    if lst:
                        for h in lst:
                            ok = True
                            for i in supp:
                                if abs(h[i]) > abs(g[i]):
                                    ok = False
                                    break
                            if ok:
                                dominated = True
                                break
                if dominated or hn == 0:
                    break
                hn = (hn - 1) & neg
            if dominated or hp == 0:
                break
            hp = (hp - 1) & pos
        if not dominated:
            minimal.append(g)
            by_sign.setdefault((pos, neg), []).append(g)

    delta = max((abs(x) for row in A for x in row), default=0)
    universal_bound = (2 * m * delta + 1) ** m if m > 0 else 0
    moves = sorted(minimal, key=lambda g: (sum(abs(x) for x in g), support_size(g), g))
    stats = {
        "m": m,
        "N": N,
        "rank": sieve_rank_q(A),
        "kernel_rank": N - sieve_rank_q(A),
        "delta": delta,
        "universal_bound": universal_bound,
        "L": L,
        "requested_L": requested_L,
        "cutoff_shrunk": cutoff_shrunk,
        "candidates": scanned,
        "kernel_vectors": len(kernel_vectors),
        "moves_oriented": len(moves),
        "moves_unoriented": len(moves) // 2,
        "truncated": False,
    }
    return moves, stats


# ---------------------------------------------------------------------------
# Fixture builders
# ---------------------------------------------------------------------------

def finish_fixture(name, category, A, b, l, u, table_points, notes="", target_global=0):
    """table_points: all points in the fibre A z=b generated from forward inputs."""
    A = [list(row) for row in A]
    b = list(b)
    l = list(l)
    u = list(u)
    # Verify every table point is in the fibre exactly.
    for z in table_points:
        z = tuple(z)
        assert len(z) == len(A[0])
        assert matvec(A, z) == b, (name, "table point not in fibre", z, matvec(A, z), b)
    solutions = []
    seen = set()
    for z in table_points:
        z = tuple(z)
        if z in seen:
            continue
        seen.add(z)
        if within(z, l, u):
            solutions.append(z)
    solutions.sort()
    return {
        "name": name,
        "category": category,
        "A": A,
        "b": b,
        "l": l,
        "u": u,
        "table_points": [tuple(z) for z in table_points],
        "solutions": solutions,
        "target_global": target_global,
        "is_sat": target_global == 0,
        "notes": notes,
    }


def build_add(k, pin_s_bits, pin_cout, name):
    N = 4 * k
    A = [[0] * N for _ in range(k)]
    for i in range(k):
        A[i][i] += 1             # a_i
        A[i][k + i] += 1         # b_i
        A[i][2 * k + i] -= 1     # s_i
        A[i][3 * k + i] -= 2     # c_i
        if i > 0:
            A[i][3 * k + i - 1] += 1
    b = [0] * k
    l = [0] * N
    u = [1] * N
    for i, bit in enumerate(pin_s_bits):
        l[2 * k + i] = bit
        u[2 * k + i] = bit
    l[3 * k + k - 1] = pin_cout
    u[3 * k + k - 1] = pin_cout
    table = []
    for av in range(1 << k):
        for bv in range(1 << k):
            a_bits = [(av >> i) & 1 for i in range(k)]
            b_bits = [(bv >> i) & 1 for i in range(k)]
            s_bits = []
            c_bits = []
            carry = 0
            for i in range(k):
                tot = a_bits[i] + b_bits[i] + carry
                s_bits.append(tot & 1)
                carry = tot >> 1
                c_bits.append(carry)
            table.append(tuple(a_bits + b_bits + s_bits + c_bits))
    return finish_fixture(name, "ripple-carry addition", A, b, l, u, table,
                          notes=f"{k}-bit a+b=s+2*c column equations; all vars binary")


def build_add1_unsat():
    # Same row as 1-bit adder; pins a=b=s=1, c=0 -> no bounded solution.
    A = [[1, 1, -1, -2]]
    b = [0]
    l = [1, 1, 1, 0]
    u = [1, 1, 1, 0]
    table = []
    for z in itertools.product(range(-3, 4), repeat=4):
        if sum(a * b for a, b in zip(A[0], z)) == 0 and any(z):
            table.append(z)
    # Exact global minimum: box point itself gives row value 1; changing a to 0
    # gives a fibre point at distance 1, so V*=1 (confirmed by enumeration).
    vstar = min(violation(z, l, u) for z in table)
    assert vstar == 1
    return finish_fixture("ADD1_UNSAT", "unsat arithmetic pin", A, b, l, u, table,
                          notes="1-bit adder pins a=b=s=1,c=0; V*=1 computed over [-3,3]^4 fibre",
                          target_global=vstar)


def build_gate_eq():
    # 1-bit half-adder equality a+b=x+2p (XOR x, AND p); target p=0.
    A = [[1, 1, -1, -2]]
    b = [0]
    l = [0, 0, 0, 0]
    u = [1, 1, 1, 0]  # p pinned 0
    table = []
    for a in (0, 1):
        for bb in (0, 1):
            x = a ^ bb
            p = a & bb
            table.append((a, bb, x, p))
    return finish_fixture("GATE_EQ", "gate equality encoding", A, b, l, u, table,
                          notes="half-adder a+b=x+2p, p=(a AND b) pinned 0; 4 vars binary")


def build_gate_ineq():
    # 1-bit AND via three linear inequalities with nonnegative slacks.
    A = [
        [-1, 0, 1, 1, 0, 0],
        [0, -1, 1, 0, 1, 0],
        [1, 1, -1, 0, 0, 1],
    ]
    b = [0, 0, 1]
    l = [0] * 6
    u = [1] * 6
    l[2] = 0
    u[2] = 0  # p pinned 0
    table = []
    for a in (0, 1):
        for bb in (0, 1):
            p = a & bb
            s1 = a - p
            s2 = bb - p
            s3 = 1 - a - bb + p
            table.append((a, bb, p, s1, s2, s3))
    return finish_fixture("GATE_INEQ", "gate inequality+slack encoding", A, b, l, u, table,
                          notes="AND via p-a+s1=0, p-b+s2=0, a+b-p+s3=1; six binary vars")


def build_cmul(k, name=None):
    # constant modular multiplication: 3*x mod 5 = r, x is k-bit.
    N = k + 2
    q_idx = k
    r_idx = k + 1
    A = [[0] * N]
    for i in range(k):
        A[0][i] = 3 * (1 << i)
    A[0][q_idx] = -5
    A[0][r_idx] = -1
    b = [0]
    qmax = (3 * ((1 << k) - 1)) // 5
    l = [0] * N
    u = [1] * k + [qmax, 4]
    l[r_idx] = 1
    u[r_idx] = 1  # target remainder r=1
    table = []
    for xv in range(1 << k):
        bits = [(xv >> i) & 1 for i in range(k)]
        prod = 3 * xv
        qv = prod // 5
        rv = prod % 5
        z = bits + [qv, rv]
        table.append(tuple(z))
    name = name or f"CMUL_k{k}"
    return finish_fixture(name, "constant modular multiplication", A, b, l, u, table,
                          notes=f"3*x mod 5, x {k}-bit, q in [0,{qmax}], r in [0,4], r pinned 1; {N} vars, 1 row")


def build_mul2():
    # 2-bit x 2-bit product with half-adder gate variables and column carries.
    # Variables: a0,a1,b0,b1, x00..x11, p00..p11, r0..r3, c1,c2,c3
    N = 19
    pairs = [(0, 0), (0, 1), (1, 0), (1, 1)]
    xidx = {p: 4 + t for t, p in enumerate(pairs)}
    pidx = {p: 8 + t for t, p in enumerate(pairs)}
    ridx = [12, 13, 14, 15]
    cidx = [16, 17, 18]
    A = [[0] * N for _ in range(8)]
    for t, (i, j) in enumerate(pairs):
        row = A[t]
        row[i] += 1          # a_i
        row[2 + j] += 1      # b_j
        row[xidx[(i, j)]] -= 1
        row[pidx[(i, j)]] -= 2
    # col0: p00 - r0 - 2 c1 = 0
    A[4][pidx[(0, 0)]] += 1
    A[4][ridx[0]] -= 1
    A[4][cidx[0]] -= 2
    # col1: p01 + p10 + c1 - r1 - 2 c2 = 0
    A[5][pidx[(0, 1)]] += 1
    A[5][pidx[(1, 0)]] += 1
    A[5][cidx[0]] += 1
    A[5][ridx[1]] -= 1
    A[5][cidx[1]] -= 2
    # col2: p11 + c2 - r2 - 2 c3 = 0
    A[6][pidx[(1, 1)]] += 1
    A[6][cidx[1]] += 1
    A[6][ridx[2]] -= 1
    A[6][cidx[2]] -= 2
    # col3: c3 - r3 = 0
    A[7][cidx[2]] += 1
    A[7][ridx[3]] -= 1
    b = [0] * 8
    l = [0] * N
    u = [1] * N
    # target product 6 = bits (r0,r1,r2,r3) = (0,1,1,0)
    tgt = [0, 1, 1, 0]
    for i, bit in enumerate(tgt):
        l[ridx[i]] = bit
        u[ridx[i]] = bit
    table = []
    for av in range(4):
        for bv in range(4):
            abits = [(av >> i) & 1 for i in range(2)]
            bbits = [(bv >> i) & 1 for i in range(2)]
            z = [0] * N
            z[0], z[1], z[2], z[3] = abits[0], abits[1], bbits[0], bbits[1]
            for (i, j) in pairs:
                z[xidx[(i, j)]] = abits[i] ^ bbits[j]
                z[pidx[(i, j)]] = abits[i] & bbits[j]
            prod = av * bv
            for i in range(4):
                z[ridx[i]] = (prod >> i) & 1
            c1 = (z[pidx[(0, 0)]] - z[ridx[0]]) // 2
            c2 = (z[pidx[(0, 1)]] + z[pidx[(1, 0)]] + c1 - z[ridx[1]]) // 2
            c3 = (z[pidx[(1, 1)]] + c2 - z[ridx[2]]) // 2
            z[cidx[0]], z[cidx[1]], z[cidx[2]] = c1, c2, c3
            table.append(tuple(z))
    return finish_fixture("MUL2", "short multiplication", A, b, l, u, table,
                          notes="2-bit x 2-bit -> 4-bit product, 4 AND/XOR gate eqs + 4 column carry eqs; 19 binary vars")


def build_mulred2():
    # 2-bit x 2-bit mod 5 via half-adder gate vars and quotient/remainder.
    N = 14
    pairs = [(0, 0), (0, 1), (1, 0), (1, 1)]
    xidx = {p: 4 + t for t, p in enumerate(pairs)}
    pidx = {p: 8 + t for t, p in enumerate(pairs)}
    q_idx, r_idx = 12, 13
    A = [[0] * N for _ in range(5)]
    for t, (i, j) in enumerate(pairs):
        row = A[t]
        row[i] += 1
        row[2 + j] += 1
        row[xidx[(i, j)]] -= 1
        row[pidx[(i, j)]] -= 2
    # weighted product = 5 q + r
    weights = {(0, 0): 1, (0, 1): 2, (1, 0): 2, (1, 1): 4}
    for p in pairs:
        A[4][pidx[p]] += weights[p]
    A[4][q_idx] -= 5
    A[4][r_idx] -= 1
    b = [0] * 5
    l = [0] * N
    u = [1] * (N - 2) + [1, 4]
    l[r_idx] = 1
    u[r_idx] = 1  # target mod-5 remainder r=1
    table = []
    for av in range(4):
        for bv in range(4):
            abits = [(av >> i) & 1 for i in range(2)]
            bbits = [(bv >> i) & 1 for i in range(2)]
            z = [0] * N
            z[0], z[1], z[2], z[3] = abits[0], abits[1], bbits[0], bbits[1]
            for (i, j) in pairs:
                z[xidx[(i, j)]] = abits[i] ^ bbits[j]
                z[pidx[(i, j)]] = abits[i] & bbits[j]
            prod = av * bv
            z[q_idx] = prod // 5
            z[r_idx] = prod % 5
            table.append(tuple(z))
    return finish_fixture("MULRED2", "multiplication + reduction", A, b, l, u, table,
                          notes="2-bit x 2-bit mod 5, 4 gate eqs + 1 weighted reduction eq; r pinned 1; 14 vars")


def build_scalar(b, n, target, name, gen=1):
    # Double-and-add scalar circuit on the cyclic group Z_n:
    # s_{i+1} = 2 s_i + gen*k_i - n q_i, s_0 = 0, s_b pinned target.
    N = 3 * b
    A = [[0] * N for _ in range(b)]
    for i in range(b):
        row = A[i]
        row[i] += gen                  # gen*k_i
        if i > 0:
            row[b + (i - 1)] += 2      # s_i (state entering step i)
        row[b + i] -= 1                # s_{i+1}
        row[2 * b + i] -= n            # q_i
    bvec = [0] * b
    qmax = (2 * (n - 1) + gen) // n
    l = [0] * N
    u = [0] * N
    for i in range(b):
        u[i] = 1
    for i in range(b):
        u[b + i] = n - 1
    for i in range(b):
        u[2 * b + i] = qmax
    l[b + b - 1] = target
    u[b + b - 1] = target  # pin final state s_b = target
    table = []
    for kv in range(1 << b):
        kbits = [(kv >> i) & 1 for i in range(b)]
        s = 0
        states = []
        qs = []
        for i in range(b):
            tot = 2 * s + gen * kbits[i]
            qi = tot // n
            s = tot - n * qi
            states.append(s)
            qs.append(qi)
        table.append(tuple(kbits + states + qs))
    return finish_fixture(name, "tiny scalar circuit", A, bvec, l, u, table,
                          notes=f"Z_{n} double-and-add, gen={gen}, {b} scalar bits; q in [0,{qmax}]; {N} vars")


def build_network(name, n_nodes, arcs, caps, planted):
    m = n_nodes
    N = len(arcs)
    A = [[0] * N for _ in range(m)]
    for e, (u, v) in enumerate(arcs):
        A[u][e] += 1
        A[v][e] -= 1
    b = matvec(A, list(planted))
    l = [0] * N
    u = list(caps)
    table = []
    for f in itertools.product(*[range(c + 1) for c in caps]):
        if matvec(A, list(f)) == b:
            table.append(tuple(f))
    return finish_fixture(name, "network-flow positive control", A, b, l, u, table,
                          notes=f"{n_nodes} nodes, {N} arcs incidence matrix; planted feasible flow {list(planted)}; capacities {list(caps)}")


def build_random(name, m, N, seed, entry_choices, bound, L):
    rng = random.Random(seed)
    while True:
        A = [[rng.choice(entry_choices) for _ in range(N)] for _ in range(m)]
        if sieve_rank_q(A) == m:
            break
    zstar = [rng.randint(0, bound) for _ in range(N)]
    b = matvec(A, zstar)
    l = [0] * N
    u = [bound] * N
    table = []
    for z in itertools.product(range(bound + 1), repeat=N):
        if matvec(A, list(z)) == b:
            table.append(tuple(z))
    return finish_fixture(name, "random matrix negative control", A, b, l, u, table,
                          notes=f"seeded seed={seed}, entries {sorted(set(entry_choices))}, bounds [0,{bound}]^N, planted {zstar}")


def build_random_circuit(seed):
    # Random arithmetic-style rows: each row has four nonzeros drawn as a random
    # permutation of (1,1,-1,-2) on random variables (resembling half-adder rows).
    rng = random.Random(seed)
    m, N = 3, 8
    A = [[0] * N for _ in range(m)]
    for r in range(m):
        support = rng.sample(range(N), 4)
        coeffs = [1, 1, -1, -2]
        rng.shuffle(coeffs)
        for idx, c in zip(support, coeffs):
            A[r][idx] += c
    # Ensure nonzero rank (it will be 3 with probability 1 for these supports).
    assert sieve_rank_q(A) == m
    bound = 2
    zstar = [1] * N
    b = matvec(A, zstar)
    l = [0] * N
    u = [bound] * N
    table = []
    for z in itertools.product(range(bound + 1), repeat=N):
        if matvec(A, list(z)) == b:
            table.append(tuple(z))
    return finish_fixture("RAND_CIRC", "random arithmetic-row circuit control", A, b, l, u, table,
                          notes=f"seeded seed={seed}, 3 random rows with coefficients a shuffle of (1,1,-1,-2), N=8, bounds [0,2]")


# ---------------------------------------------------------------------------
# Augmentation, connectivity, local minima
# ---------------------------------------------------------------------------

def best_step_for_move(z, g, l, u):
    """Exact best alpha >= 1 for V(z + alpha*g) using breakpoints; returns (alpha, Vnew)."""
    N = len(z)
    cands = {1}
    for i in range(N):
        gi = g[i]
        if gi == 0:
            continue
        for bound in (l[i], u[i]):
            num = bound - z[i]
            a_floor = num // gi  # exact floor of num/gi
            for a in (a_floor, a_floor + 1):
                if a >= 1:
                    cands.add(a)
    best_v = None
    best_a = 1
    for a in sorted(cands):
        v = 0
        for i in range(N):
            zi = z[i] + a * g[i]
            if zi < l[i]:
                v += l[i] - zi
            elif zi > u[i]:
                v += zi - u[i]
        if best_v is None or v < best_v or (v == best_v and a < best_a):
            best_v = v
            best_a = a
    return best_a, best_v


def selftest_best_step(trials=300, seed=1234567):
    """Exact check of breakpoint alpha optimizer against brute force on tiny boxes."""
    rng = random.Random(seed)
    for _ in range(trials):
        N = rng.randint(1, 5)
        z = [rng.randint(-3, 5) for _ in range(N)]
        g = [rng.randint(-3, 3) for _ in range(N)]
        l = [rng.randint(-1, 3) for _ in range(N)]
        u = [li + rng.randint(0, 4) for li in l]
        a, v = best_step_for_move(z, g, l, u)
        # brute force alpha=1..60 is enough on these tiny boxes / small g
        bv = None
        for alpha in range(1, 61):
            val = violation([z[i] + alpha * g[i] for i in range(N)], l, u)
            if bv is None or val < bv:
                bv = val
        assert v == bv, (z, g, l, u, a, v, bv)
    return trials


class MoveSet:
    def __init__(self, moves):
        self.moves = moves
        self.annot = [(sum(abs(x) for x in g), support_size(g), max_abs(g)) for g in moves]

    def improving_move(self, z, l, u):
        """Return best improving move record or None."""
        v0 = violation(z, l, u)
        best = None  # key (newV, l1, support, maxabs, g, alpha)
        for g, (l1, sup, ma) in zip(self.moves, self.annot):
            a, v = best_step_for_move(z, g, l, u)
            if v < v0:
                key = (v, l1, sup, ma, g, a)
                if best is None or key[:4] < best[:4] or (key[:4] == best[:4] and key[4] < best[4]):
                    best = key
        if best is None:
            return None
        return {"newV": best[0], "l1": best[1], "support": best[2], "maxabs": best[3],
                "g": best[4], "alpha": best[5]}

    def is_local_min(self, z, l, u):
        v0 = violation(z, l, u)
        for g in self.moves:
            a, v = best_step_for_move(z, g, l, u)
            if v < v0:
                return False
        return True


def greedy_augment(z0, moveset, l, u, target_global, max_steps=100):
    z = list(z0)
    steps = 0
    while violation(z, l, u) > target_global and steps < max_steps:
        imp = moveset.improving_move(z, l, u)
        if imp is None:
            break
        a = imp["alpha"]
        z = [z[i] + a * imp["g"][i] for i in range(len(z))]
        steps += 1
    return tuple(z), violation(z, l, u), steps


def connectivity_components(solutions, moveset, l, u):
    n = len(solutions)
    if n == 0:
        return 0, False, []
    idx = {z: i for i, z in enumerate(solutions)}
    parent = list(range(n))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[rb] = ra

    for i, z in enumerate(solutions):
        for g in moveset.moves:
            # alpha bounds so that z + alpha*g can stay in box
            amax = None
            for zi, gi, li, ui in zip(z, g, l, u):
                if gi == 0:
                    continue
                if gi > 0:
                    bound = (ui - zi) // gi
                else:
                    bound = (zi - li) // (-gi)
                if bound < 1:
                    amax = 0
                    break
                amax = bound if amax is None else min(amax, bound)
            if amax is None or amax < 1:
                continue
            for a in range(1, amax + 1):
                zp = tuple(z[k] + a * g[k] for k in range(len(z)))
                j = idx.get(zp)
                if j is not None:
                    union(i, j)
    comps = {}
    for i in range(n):
        comps.setdefault(find(i), []).append(i)
    comp_list = sorted([sorted(v) for v in comps.values()])
    return len(comp_list), len(comp_list) == 1, comp_list


def select_sample(seq, k):
    if len(seq) <= k:
        return list(seq)
    # deterministic evenly spaced sample including first and last
    idxs = sorted(set(round(i * (len(seq) - 1) / (k - 1)) for i in range(k)))
    return [seq[i] for i in idxs]


def build_starts(fixture, graver_moves, max_starts=MAX_STARTS):
    l, u = fixture["l"], fixture["u"]
    A, b = fixture["A"], fixture["b"]
    starts = []
    seen = set()

    def add(z):
        z = tuple(z)
        if z in seen:
            return
        if matvec(A, list(z)) != b:
            return
        if violation(z, l, u) <= fixture["target_global"]:
            return
        seen.add(z)
        starts.append(z)

    # 1. Wrong-target forward points (natural candidate-scalar starts).
    wrong_forward = [z for z in fixture["table_points"] if violation(z, l, u) > fixture["target_global"]]
    wrong_forward.sort()
    for z in select_sample(wrong_forward, max_starts):
        add(z)

    # 2. Solutions perturbed by sampled oriented Graver moves.
    mov_sample = select_sample(graver_moves, 32)
    sol_sample = select_sample(fixture["solutions"], 6)
    for zs in sol_sample:
        for g in mov_sample:
            for c in (1, -1, 2, -2, 3):
                zp = tuple(zs[i] + c * g[i] for i in range(len(zs)))
                if len(starts) >= max_starts:
                    break
                add(zp)
            if len(starts) >= max_starts:
                break
        if len(starts) >= max_starts:
            break

    # 3. Pairwise sums of sampled moves on the first solution if still few.
    if len(starts) < max_starts and sol_sample:
        zs = sol_sample[0]
        for g1 in mov_sample[:8]:
            for g2 in mov_sample[:8]:
                zp = tuple(zs[i] + g1[i] + g2[i] for i in range(len(zs)))
                if len(starts) >= max_starts:
                    break
                add(zp)
            if len(starts) >= max_starts:
                break
    return starts


# ---------------------------------------------------------------------------
# Main experiment
# ---------------------------------------------------------------------------

def main():
    t0 = time.perf_counter()
    out = []

    def p(s=""):
        out.append(s)

    p("=" * 100)
    p("INTEGER AUGMENTATION USING SHORT KERNEL MOVES (GRAVER MOVES): EXACT TINY STUDY")
    p("Priority 6 of CODEX_NEXT_IDEAS_6.md; deterministic exact integer arithmetic; no O(n^(1/3))/ECDLP claim.")
    p(f"Command: python integer_augmentation_toy.py   (seed={RNG_SEED}; Python {sys.version.split()[0]})")
    p("=" * 100)

    # Exact arithmetic self-tests before any experiment.
    st_trials = selftest_best_step(trials=300, seed=1234567)
    p(f"\n[S] SELF-TESTS: exact best-step optimizer verified against brute force on {st_trials} tiny random boxes (0 mismatches).")

    fixtures = []
    # Arithmetic gadgets
    fixtures.append(build_add(1, [1], 0, "ADD1"))
    fixtures.append(build_add1_unsat())
    fixtures.append(build_add(2, [1, 1], 0, "ADD2"))
    fixtures.append(build_add(3, [1, 1, 0], 0, "ADD3"))
    fixtures.append(build_gate_eq())
    fixtures.append(build_gate_ineq())
    for k in (2, 3, 4, 5):
        fixtures.append(build_cmul(k))
    fixtures.append(build_mul2())
    fixtures.append(build_mulred2())
    fixtures.append(build_scalar(2, 3, 0, "SCALAR_b2_n3"))
    fixtures.append(build_scalar(3, 7, 1, "SCALAR_b3_n7"))
    fixtures.append(build_scalar(3, 7, 1, "SCALAR_b3_n7_g5", gen=5))
    fixtures.append(build_scalar(4, 11, 4, "SCALAR_b4_n11"))
    # Positive controls
    arcs4 = [(0, 1), (1, 2), (2, 0), (0, 2), (2, 1), (1, 3), (3, 0), (3, 2)]
    fixtures.append(build_network("NET4", 4, arcs4, [2] * 8, [1, 1, 0, 1, 0, 1, 1, 0]))
    arcs5 = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (0, 2), (2, 4), (4, 1), (1, 3)]
    fixtures.append(build_network("NET5", 5, arcs5, [2] * 9, [1, 1, 1, 0, 1, 1, 0, 0, 0]))
    # Negative controls
    fixtures.append(build_random("RAND_M2_N6", 2, 6, 20261216, [-2, -1, 0, 1, 2], 2, 5))
    fixtures.append(build_random("RAND_M3_N6", 3, 6, 20261217, [-1, 0, 1], 2, 5))
    fixtures.append(build_random_circuit(20261218))

    # Per-fixture Graver enumeration cutoffs and completeness notes.
    # For single-row matrices we choose L; for others fixed small L.
    graver_cache = {}

    def get_graver(fixture, L, cert_note="", cert_complete=False):
        key = (tuple(tuple(row) for row in fixture["A"]), L)
        if key not in graver_cache:
            moves, stats = enumerate_graver_bounded(fixture["A"], L, max_candidates=6000000)
            graver_cache[key] = (moves, stats)
        moves, stats0 = graver_cache[key]
        stats = dict(stats0)
        stats["cert_note"] = cert_note
        stats["complete_certified"] = bool(cert_complete)
        return moves, stats

    def uni_bound_note(stats):
        ub = stats["universal_bound"]
        ub_s = str(ub) if ub < 10**12 else f"~10^{len(str(ub))-1}"
        if stats["complete_certified"]:
            return f"COMPLETE (certified; {stats['cert_note']})"
        return f"PARTIAL (l1<={stats['L']}; universal bound {ub_s})"

    # Print fixture overview
    p("\n[0] FIXTURE OVERVIEW (exact matrix sizes, planted/forward fibres, bounded solutions)")
    p("  name            category                         m    N   rank ker_rank  #solutions  #fibre_table  notes")
    for f in fixtures:
        r = sieve_rank_q(f["A"])
        p(f"  {f['name']:<15} {f['category']:<32} {len(f['A']):>2} {len(f['A'][0]):>4} {r:>5} {len(f['A'][0])-r:>8} {len(f['solutions']):>11} {len(f['table_points']):>13}  {f['notes']}")

    # Assign L and certificate notes to each fixture.
    # (A) 1-bit adder row [1,1,-1,-2]: Delta=2, m=1 => universal bound 5.
    # (B) 2-bit/3-bit adders partial cutoffs.
    # (C) CMUL k=2 Delta=6,m=1 => U=13 complete; k>=3 partial cutoff.
    # (D) network controls certified by TU/simple cycles with l1<=#nodes.
    plan = {}
    for f in fixtures:
        name = f["name"]
        if name in ("ADD1", "ADD1_UNSAT", "GATE_EQ"):
            plan[name] = (5, "m=1 Delta=2 universal bound 2*Delta+1=5", True)
        elif name == "ADD2":
            plan[name] = (8, "partial cutoff", False)
        elif name == "ADD3":
            plan[name] = (6, "partial cutoff", False)
        elif name == "GATE_INEQ":
            plan[name] = (10, "m=3 Delta=1 partial cutoff", False)
        elif name == "CMUL_k2":
            plan[name] = (13, "m=1 Delta=6 universal bound 2*Delta+1=13", True)
        elif name == "CMUL_k3":
            plan[name] = (25, "m=1 Delta=12 universal bound 2*Delta+1=25", True)
        elif name == "CMUL_k4":
            plan[name] = (9, "m=1 Delta=24 partial cutoff", False)
        elif name == "CMUL_k5":
            plan[name] = (9, "m=1 Delta=48 partial cutoff", False)
        elif name == "MUL2":
            plan[name] = (6, "partial cutoff", False)
        elif name == "MULRED2":
            plan[name] = (7, "partial cutoff", False)
        elif name == "SCALAR_b2_n3":
            plan[name] = (8, "partial cutoff", False)
        elif name == "SCALAR_b3_n7":
            plan[name] = (8, "partial cutoff", False)
        elif name == "SCALAR_b3_n7_g5":
            plan[name] = (8, "partial cutoff", False)
        elif name == "SCALAR_b4_n11":
            plan[name] = (8, "partial cutoff", False)
        elif name == "NET4":
            plan[name] = (5, "TU/simple-cycle basis l1<=4 nodes", True)
        elif name == "NET5":
            plan[name] = (5, "TU/simple-cycle basis l1<=5 nodes", True)
        elif name == "RAND_M2_N6":
            plan[name] = (6, "partial cutoff", False)
        elif name == "RAND_M3_N6":
            plan[name] = (6, "partial cutoff", False)
        elif name == "RAND_CIRC":
            plan[name] = (6, "partial cutoff", False)
        else:
            raise ValueError(name)

    results = {}
    p("\n" + "=" * 100)
    p("[1] EXACT BOUNDED-l1 GRAVER ENUMERATION PER FIXTURE")
    p("  Enumerates all integer g with 0<||g||_1<=L and keeps conformally minimal ones.")
    p("  'orbits' = oriented moves / 2 (+/- pairs). maxcoef is max |g_i| in enumerated moves.")
    p("=" * 100)
    for f in fixtures:
        name = f["name"]
        L, note, complete = plan[name]
        moves, stats = get_graver(f, L, note, complete)
        assert not stats["cutoff_shrunk"], (name, stats["requested_L"], stats["L"])
        assert stats["L"] == L
        assert all(in_kernel(f["A"], g) for g in moves)
        mset = set(moves)
        assert all(tuple(-x for x in g) in mset for g in moves)
        f["graver"] = moves
        f["graver_stats"] = stats
        results[name] = {"stats": stats}
        supports = [support_size(g) for g in moves] or [0]
        coeffs = [max_abs(g) for g in moves] or [0]
        l1s = [sum(abs(x) for x in g) for g in moves] or [0]
        supp_hist = {}
        for s in supports:
            supp_hist[s] = supp_hist.get(s, 0) + 1
        l1_hist = {}
        for v in l1s:
            l1_hist[v] = l1_hist.get(v, 0) + 1
        stats["max_support"] = max(supports)
        stats["min_support"] = min(supports)
        stats["max_coef"] = max(coeffs)
        stats["min_l1"] = min(l1s)
        stats["supp_hist_oriented"] = dict(sorted(supp_hist.items()))
        stats["l1_hist_oriented"] = dict(sorted(l1_hist.items()))
        p(f"\n  {name}: A {stats['m']}x{stats['N']}, rank={stats['rank']}, kernel_rank={stats['kernel_rank']}, Delta={stats['delta']}  [{uni_bound_note(stats)}]")
        p(f"    candidates(l1<={stats['L']})={stats['candidates']}  kernel_vectors_found={stats['kernel_vectors']}  moves_oriented={stats['moves_oriented']}  orbits={stats['moves_unoriented']}")
        p(f"    support: min={stats['min_support']} max={stats['max_support']}  max|coef|={stats['max_coef']}  l1: min={stats['min_l1']} max={stats['l1_hist_oriented'] and max(stats['l1_hist_oriented'])}")
        p(f"    oriented support histogram: {stats['supp_hist_oriented']}")
        p(f"    oriented l1 histogram:      {stats['l1_hist_oriented']}")

    p(f"\n  Verified: every enumerated move ({sum(len(f['graver']) for f in fixtures)} oriented entries) satisfies A g=0 and appears in +/- pairs.")

    # Special certified-Graver-element family for CMUL: without full enumeration.
    p("\n" + "=" * 100)
    p("[2] CERTIFIED LARGE-COEFFICIENT GRAVER ELEMENTS IN CONSTANT MODULAR MULTIPLICATION")
    p("  Matrix row: 3*x_0 + 6*x_1 + ... + 3*2^{k-1}*x_{k-1} - 5 q - r = 0.")
    p("  For every k>=1, g has x_{k-1}=1, r=3*2^{k-1} (all other coords 0):")
    p("  A g = 3*2^{k-1} - 3*2^{k-1} = 0.  It is conformally minimal: any kernel")
    p("  vector supported on {x_{k-1}, r} must satisfy g_r = 3*2^{k-1} g_x, and a")
    p("  singleton support is impossible.  So max|coef| >= 3*2^{k-1} and l1 >= 3*2^{k-1}+1.")
    p("  These elements lie outside the common l1<=6 scaling cutoff for k>=3 and outside the")
    p("  per-fixture partial cutoffs (L=9) for k=4,5; only k=2,3 are certified complete here.")
    p("  k   support  max|coef| = l1-1   exact l1   inside l1 cutoff?")
    for k in (2, 3, 4, 5):
        sup = 2
        mc = 3 * (1 << (k - 1))
        l1 = mc + 1
        inside = "yes" if l1 <= plan[f"CMUL_k{k}"][0] else "NO (beyond cutoff)"
        # exact verification of the explicit vector
        N = k + 2
        z = [0] * N
        z[k - 1] = 1
        z[k + 1] = mc
        assert in_kernel(next(f["A"] for f in fixtures if f["name"] == f"CMUL_k{k}"), z)
        p(f"  {k}      {sup}     {mc:>10}             {l1:>10}          {inside}")

    # Per-fixture augmentation/connectivity/local minima
    p("\n" + "=" * 100)
    p("[3] AUGMENTATION FROM INFEASIBLE FIBRE STARTS, BOUNDED-SUPPORT CONNECTIVITY, LOCAL MINIMA")
    p("  V(z)=sum dist(z_i,[l_i,u_i]); target_global=V* (0 for satisfiable pins, 1 for ADD1_UNSAT).")
    p("  Cutoffs s are support limits; 'full(enumerated)' = all enumerated moves with l1<=L.")
    p("  For PARTIAL fixtures 'stuck' means no improving move IN THE ENUMERATED SET (cutoff-limited);")
    p("  the full Graver basis is guaranteed by the separable-convex theorem to have some improving")
    p("  move, possibly with l1>L. For certified COMPLETE fixtures stuck under full moves is impossible.")
    p("  Starts are wrong-target forward points and sampled fibre perturbations of solutions.")
    p("=" * 100)
    max_starts_used = MAX_STARTS
    slack_checked = 0
    for f in fixtures:
        name = f["name"]
        moves = f["graver"]
        stats = f["graver_stats"]
        l, u = f["l"], f["u"]
        target_global = f["target_global"]
        solutions = f["solutions"]
        starts = build_starts(f, moves, max_starts_used)
        f["starts"] = starts
        for z in starts:
            pv, av, qv, bv = box_slacks(z, l, u)
            for i in range(len(z)):
                assert pv[i] >= 0 and av[i] >= 0 and qv[i] >= 0 and bv[i] >= 0
                assert z[i] - pv[i] + av[i] == l[i]
                assert z[i] + qv[i] - bv[i] == u[i]
            assert sum(av) + sum(bv) == violation(z, l, u)
            slack_checked += 1
        max_sup = stats["max_support"]
        cutoffs = [s for s in (2, 3, 4) if s < max_sup]
        cutoffs = sorted(set(cutoffs + [max_sup]))
        p(f"\n  {name}: moves={len(moves)} (l1<={stats['L']}, {'certified complete' if stats['complete_certified'] else 'PARTIAL'}), "
          f"solutions={len(solutions)}, starts(V>V*)={len(starts)}, V*={target_global}")
        if starts:
            vs = [violation(z, l, u) for z in starts]
            p(f"    start V range [{min(vs)},{max(vs)}], mean {sum(vs)/len(vs):.2f}")
        analyses = []
        for s in cutoffs:
            if s == max_sup:
                ms = MoveSet(moves)
                label = f"full_enum(s<={max_sup})"
            else:
                ms = MoveSet([g for g in moves if support_size(g) <= s])
                label = f"support<={s}"
            # augmentation on starts
            n_succ = 0
            n_stuck = 0
            step_list = []
            stuck_examples = []
            stuck_points = []
            for z0 in starts:
                zf, vf, steps = greedy_augment(z0, ms, l, u, target_global)
                if vf <= target_global:
                    n_succ += 1
                    step_list.append(steps)
                else:
                    n_stuck += 1
                    stuck_points.append(zf)
                    # find an improving move in the full enumerated Graver set
                    full_ms = MoveSet(moves)
                    esc = full_ms.improving_move(zf, l, u)
                    if esc is not None:
                        escaped = f"enumerated-G_L escape support={esc['support']} l1={esc['l1']} maxcoef={esc['maxabs']} alpha={esc['alpha']} dV={violation(zf,l,u)-esc['newV']}"
                    else:
                        if solutions:
                            best_h = None
                            for zs in solutions:
                                h = tuple(zs[i] - zf[i] for i in range(len(zf)))
                                key = (sum(abs(x) for x in h), support_size(h), h)
                                if best_h is None or key < best_h[0]:
                                    best_h = (key, h)
                            h = best_h[1]
                            escaped = (f"no improving move in enumerated G_L (cutoff-limited); explicit path to a bounded solution "
                                       f"is a kernel vector with support={support_size(h)} l1={sum(abs(x) for x in h)}")
                        else:
                            escaped = "no improving move in enumerated G_L (cutoff-limited; unsat fixture)"
                    if len(stuck_examples) < 3:
                        stuck_examples.append((vf, escaped))
            # connectivity on bounded solutions under allowed steps (multiples alpha>=1)
            ncomp, connected, comps = connectivity_components(solutions, ms, l, u)
            if len(solutions) == 0:
                conn_text = "connected=n/a"
            else:
                conn_text = f"connected={connected}"
            # local-min probe: solutions perturbed by sampled moves with support > s
            probe_points = []
            seen_probe = set()
            for zf in stuck_points:
                if zf not in seen_probe:
                    seen_probe.add(zf)
                    probe_points.append(zf)
            if s < max_sup:
                large_moves = [g for g in moves if support_size(g) > s]
                large_sample = select_sample(large_moves, 12)
                sol_sample = select_sample(solutions, 4)
                for zs in sol_sample:
                    for g in large_sample:
                        zp = tuple(zs[i] + g[i] for i in range(len(zs)))
                        if violation(zp, l, u) > target_global and zp not in seen_probe:
                            seen_probe.add(zp)
                            probe_points.append(zp)
            local_min_count = 0
            local_min_examples = []
            for zp in probe_points:
                # only count points that are new local minima; for stuck_points this
                # verifies directly that no short move improves.
                if ms.is_local_min(zp, l, u):
                    local_min_count += 1
                    if len(local_min_examples) < 2 and not any(zp == x[0] for x in local_min_examples):
                        full_ms = MoveSet(moves)
                        esc = full_ms.improving_move(zp, l, u)
                        if esc is not None:
                            etxt = f"escape support={esc['support']} l1={esc['l1']} maxcoef={esc['maxabs']} alpha={esc['alpha']}"
                        else:
                            etxt = "no improving move in enumerated G_L (cutoff-limited)"
                        local_min_examples.append((zp, violation(zp, l, u), etxt))
            rec = {
                "label": label, "moves": len(ms.moves), "n_succ": n_succ, "n_stuck": n_stuck,
                "avg_steps": (sum(step_list) / len(step_list)) if step_list else None,
                "max_steps": max(step_list) if step_list else None,
                "ncomp": ncomp, "connected": connected, "comps": comps,
                "local_min_local_count": local_min_count,
                "stuck_examples": stuck_examples,
                "local_min_examples": local_min_examples,
            }
            analyses.append(rec)
            avg_s = f"{rec['avg_steps']:.2f}" if rec["avg_steps"] is not None else "-"
            p(f"    [{label}] moves={rec['moves']}  starts_success={n_succ}/{len(starts)} stuck={n_stuck} "
              f"steps(avg/max)={avg_s}/{rec['max_steps']}  solutions_components={ncomp} ({conn_text})  "
              f"local_minima_verified={local_min_count}")
            for vf, etxt in stuck_examples:
                p(f"      stuck local min: V={vf}, {etxt}")
            for zp, vp, etxt in local_min_examples:
                p(f"      probed local min: V={vp}, {etxt}")
        results[name]["analyses"] = analyses
        results[name]["starts"] = starts
        f["analyses"] = analyses
        f["starts"] = starts

    p(f"\n  Nonnegative box-slack initialization verified on all {slack_checked} starts: z_i-p_i+a_i=l_i, z_i+q_i-b_i=u_i, p,a,q,b>=0, sum(a+b)=V(z).")

    # Summary tables
    p("\n" + "=" * 100)
    p("[4] SUMMARY TABLE (Graver stats and nonnegative-slack augmentation outcome, full enumerated set)")
    p("=" * 100)
    p("  'complete' = certified full Graver basis; 'no(part)' = exact only for l1<=L; stuck on a")
    p("  no(part) row means no improving move in the enumerated set, not a failure of the full Graver basis.")
    p("  name            category                         m   N  L  complete  moves  orbits  max_sup max_coef  enum_aug_success  enum_stuck  conn")
    for f in fixtures:
        name = f["name"]
        st = f["graver_stats"]
        full = f["analyses"][-1]
        comp = "yes" if st["complete_certified"] else "no(part)"
        conn_s = ("n/a" if len(f["solutions"]) == 0 else str(full["connected"]))
        p(f"  {name:<18} {f['category']:<32} {st['m']:>2} {st['N']:>3} {st['L']:>2} {comp:<8} "
          f"{st['moves_oriented']:>5} {st['moves_unoriented']:>6} {st['max_support']:>7} {st['max_coef']:>8} "
          f"{full['n_succ']:>10}/{len(f['starts']):<4} {full['n_stuck']:>8}  {conn_s}")

    p("\n" + "=" * 100)
    p("[5] WIDTH / SIZE SCALING VIEWS (same cutoff comparisons)")
    p("=" * 100)
    # Ripple-carry adders at cutoff l1<=5 (exact enumeration under that cutoff)
    p("  Ripple-carry addition, all fixtures re-enumerated at common cutoff l1<=5:")
    p("    k  m  N  cand(l1<=5)  kernel_vectors  graver_oriented  orbits  max_support  max_coef")
    for k, name in ((1, "ADD1"), (2, "ADD2"), (3, "ADD3")):
        f = next(x for x in fixtures if x["name"] == name)
        mv, st = enumerate_graver_bounded(f["A"], 5, max_candidates=220000)
        p(f"    {k}  {st['m']}  {st['N']:>2}  {st['candidates']:>10}  {st['kernel_vectors']:>14}  {st['moves_oriented']:>15}  {st['moves_unoriented']:>6}  {max(support_size(g) for g in mv) if mv else 0:>11}  {max(max_abs(g) for g in mv) if mv else 0:>8}")
    p("  Constant modular multiplication 3*x mod 5, common cutoff l1<=6 (partial for k>=3):")
    p("    k  N  Delta  cand(l1<=6)  graver_oriented  orbits  max_support(at cut)  certified_family_maxcoef=3*2^{k-1}")
    for k in (2, 3, 4, 5):
        name = f"CMUL_k{k}"
        f = next(x for x in fixtures if x["name"] == name)
        mv, st = enumerate_graver_bounded(f["A"], 6, max_candidates=220000)
        p(f"    {k}  {st['N']:>2}  {st['delta']:>5}  {st['candidates']:>10}  {st['moves_oriented']:>15}  {st['moves_unoriented']:>6}  {max(support_size(g) for g in mv) if mv else 0:>19}  {3*(1<<(k-1)):>20}")
    p(f"  Note: CMUL_k2 full Graver (l1<=13) has {next(x for x in fixtures if x['name']=='CMUL_k2')['graver_stats']['moves_oriented']} oriented moves, "
      f"CMUL_k3 full Graver (l1<=25) has {next(x for x in fixtures if x['name']=='CMUL_k3')['graver_stats']['moves_oriented']} oriented moves "
      f"(max support {next(x for x in fixtures if x['name']=='CMUL_k3')['graver_stats']['max_support']}, "
      f"max coef {next(x for x in fixtures if x['name']=='CMUL_k3')['graver_stats']['max_coef']}, "
      f"max l1 {max(next(x for x in fixtures if x['name']=='CMUL_k3')['graver_stats']['l1_hist_oriented'])}); common-cutoff counts are lower bounds at l1<=6.")
    p("  Tiny scalar circuit Z_n double-and-add, common cutoff l1<=4 (partial), plus generator g=5 variant:")
    p("    fixture         b   n  g  m   N  cand(l1<=4)  graver_oriented  orbits  max_support  max_coef")
    for name, b, n, gg in (("SCALAR_b2_n3", 2, 3, 1), ("SCALAR_b3_n7", 3, 7, 1), ("SCALAR_b3_n7_g5", 3, 7, 5), ("SCALAR_b4_n11", 4, 11, 1)):
        f = next(x for x in fixtures if x["name"] == name)
        mv, st = enumerate_graver_bounded(f["A"], 4, max_candidates=220000)
        p(f"    {name:<15} {b:>2}  {n:>2} {gg:>2}  {st['m']:>2} {st['N']:>3}  {st['candidates']:>10}  {st['moves_oriented']:>15}  {st['moves_unoriented']:>6}  {max(support_size(g) for g in mv) if mv else 0:>11}  {max(max_abs(g) for g in mv) if mv else 0:>8}")
    p("  Bounded-solution fibre connectivity (components under allowed move multiples):")
    p("    name            #solutions  cutoffs -> components (connected?)")
    for f in fixtures:
        if len(f["solutions"]) >= 2:
            parts = []
            for rec in f["analyses"]:
                parts.append(f"{rec['label']}:{rec['ncomp']}{'C' if rec['connected'] else 'D'}")
            p(f"    {f['name']:<15} {len(f['solutions']):>10}  " + ", ".join(parts))

    p("\n" + "=" * 100)
    p("[6] LOCAL MINIMA / STUCK DETAILS (all fixtures)")
    p("=" * 100)
    any_local = False
    for f in fixtures:
        for rec in f["analyses"]:
            if rec["n_stuck"] or rec["local_min_local_count"]:
                any_local = True
                p(f"  {f['name']} [{rec['label']}]: stuck_starts={rec['n_stuck']}, local_minima_verified={rec['local_min_local_count']} (stuck points plus sampled solution perturbations checked against all allowed moves)")
                if not f["graver_stats"]["complete_certified"]:
                    p("    NOTE: this fixture's move list is PARTIAL (cutoff-limited); 'no improving move' refers only to enumerated moves.")
                for vf, etxt in rec["stuck_examples"]:
                    p(f"    stuck V={vf}: {etxt}")
                for zp, vp, etxt in rec["local_min_examples"]:
                    p(f"    local-min point V={vp}: {etxt}")
    if not any_local:
        p("  None: every start reached V*=target and no probed perturbation was a local minimum (within enumerated move sets).")

    p("\n" + "=" * 100)
    p("[7] COST LEDGER (measured counters and asymptotic reading)")
    p("=" * 100)
    total_candidates = sum(st["candidates"] for st in (f["graver_stats"] for f in fixtures))
    # Note shared matrices are evaluated once; sum stats of fixtures already matches.
    p(f"  Enumerated candidate vectors (sum of per-fixture stats; shared cached matrices repeated per fixture): {total_candidates}")
    p(f"  Total fixture starts: {sum(len(f['starts']) for f in fixtures)}; MAX_STARTS={MAX_STARTS}; slack-initialized starts verified: {slack_checked}")
    p("  C_encode: matrix A is m x N with integer entries; bit length O(log Delta);")
    p("            gadgets: add k-bit -> N=4k, m=k; scalar circuit b bits -> N=3b, m=b;")
    p("            MUL2 -> N=19, m=8; MULRED2 -> N=14, m=5 (4 gate eqs + 1 weighted eq).")
    p("  C_M:      bounded-l1 Graver enumeration scans sum_{s<=L} C(N,s) C(l-1,s-1) 2^s vectors;")
    p("            exponential in N,L in general. Universal l1 bound (2m*Delta+1)^m can be huge;")
    p("            for CMUL, certified Graver elements need coefficient 3*2^{k-1} (bit length O(k)).")
    p("  C_S:      each greedy step scans M moves (or M_s short moves); our MoveSet scans each move")
    p("            and its O(N) breakpoints, so O(A * M * N) exact integer ops per augmentation start.")
    p("            Measured move counts/orbits and step counts are tabulated above.")
    p("  C_verify: evaluate A z=b and box bounds in O(mN) integer ops; bit length grows with")
    p("            coordinate/move coefficients (for CMUL witness coefficients O(2^k)).")
    p("  T = C_encode + C_M + A*C_S + C_verify. A compact implicit move generator helps only if")
    p("  it outputs an improving move without embedded search; see discussion in the report.")
    p("  No O(n^(1/3)) or ECDLP claim is made anywhere in this output.")

    elapsed = time.perf_counter() - t0
    p("\n" + "=" * 100)
    p(f"RUNTIME_INTERNAL_SEC={elapsed:.3f}")
    p("=" * 100)

    text = "\n".join(out) + "\n"
    sys.stdout.write(text)


if __name__ == "__main__":
    main()
