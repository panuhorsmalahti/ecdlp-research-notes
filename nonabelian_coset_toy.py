#!/usr/bin/env python3
"""
Nonabelian coset / Maltsev constraint toy (Codex_Next_Ideas_5 Priority 5).

Exact deterministic enumeration on tiny finite domains and groups.
No O(n^(1/3)) algorithm and no ECDLP claim is made.

WHAT IS TESTED
--------------
A relation R on a finite set A (or on a tuple of sorts) is preserved by a
ternary operation m iff coordinatewise application of m maps R^3 into R.
A ternary operation is a Maltsev operation iff
    m(x,x,y) = y  and  m(x,y,y) = x   for all x,y in A.
On a group G, m(x,y,z) = x y^{-1} z is a Maltsev operation and the nonempty
subsets R of G^t preserved by coordinatewise m are exactly the left cosets
aK of subgroups K <= G^t (proved in NONABELIAN_COSET_OPTION.md; checked
exactly throughout this script).

The study asks whether ONE common nontrivial Maltsev operation (single-sorted
or multi-sorted) can preserve the elementary arithmetic gadgets needed for
inverse scalar multiplication: XOR/addition, AND/multiplication, copy/fanout,
pins, modular addition/multiplication fragments.  Domains tested:
  * {0,1}  : all 2^8 = 256 ternary operations (4 are Maltsev) - COMPLETE.
  * Z_3    : all 3^12 = 531441 Maltsev operations - COMPLETE.
  * size 4 : all 4^36 is infeasible; tested families are the 4 coordinatewise
             lifts of Boolean Maltsev operations, all 24 relabelings of these
             (16 distinct), all 3 cyclic-Z_4 heap operations (total 19), plus
             the COMPLETE additive-homomorphism classes: 64 linear maps on
             Z_4^3 and 4096 F_2-linear maps on V_4^3 (unique Maltsev op each).
  * groups : Z_2, Z_3, Z_4, V_4, Z_6, S_3, A_4, S_3 x Z_2; S_3^2 and A_4^2
             subgroup/coset enumeration via Goursat's lemma.
  * multi-sorted / dimension-2: per-wire Boolean sorts, 2-bit words, graphs of
             encodings/quotients, bit-level half-adder, 2-bit adder, 2-bit
             multiplier.

Everything is exact and deterministic.  Runtimes are not part of the
mathematical claims; the study is a finite structural diagnostic.
"""
from __future__ import annotations

import itertools
import random
import sys
import time
from collections import Counter

import numpy as np

START_TIME = time.perf_counter()
OUT = []


def say(*args):
    line = " ".join(str(a) for a in args)
    OUT.append(line)
    print(line, flush=True)


def rule(ch="=", n=100):
    say(ch * n)


def section(title):
    say()
    rule("-")
    say(title)
    rule("-")


def fmt_table(tab, n):
    """Compact row-per-first-argument rendering of an n-ary op table."""
    rows = []
    for x in range(n):
        row = []
        for y in range(n):
            row.append("".join(str(tab[x * n * n + y * n + z]) for z in range(n)))
        rows.append("[" + " ".join(row) + "]")
    return " ".join(rows)


# ===========================================================================
# Generic table helpers
# ===========================================================================

def is_maltsev(tab, n):
    """tab indexed by x*n*n + y*n + z."""
    nn = n * n
    for x in range(n):
        for y in range(n):
            if tab[x * nn + x * n + y] != y:
                return False
            if tab[x * nn + y * n + y] != x:
                return False
    return True


def preserves_n(tab, R, n):
    """R is a nonempty list of equal-length tuples over {0,...,n-1}."""
    if not R:
        return True
    arity = len(R[0])
    if arity == 0:
        return True
    S = set(tuple(t) for t in R)
    nn = n * n
    for x in R:
        for y in R:
            for z in R:
                out = tuple(tab[x[p] * nn + y[p] * n + z[p]] for p in range(arity))
                if out not in S:
                    return False
    return True


def rel_sorted(R):
    return sorted(set(tuple(t) for t in R))


# ===========================================================================
# Boolean Maltsev operations and Boolean gadgets
# ===========================================================================

def _btable(a, b):
    # m(0,1,0)=a, m(1,0,1)=b; all other values forced by Maltsev axioms
    vals = {
        (0, 0, 0): 0, (0, 0, 1): 1, (0, 1, 0): a, (0, 1, 1): 0,
        (1, 0, 0): 1, (1, 0, 1): b, (1, 1, 0): 0, (1, 1, 1): 1,
    }
    return tuple(vals[(x, y, z)] for x in (0, 1) for y in (0, 1) for z in (0, 1))


BOOL_MAL = [_btable(a, b) for a in (0, 1) for b in (0, 1)]
XOR_OP = _btable(1, 0)          # index 2 in BOOL_MAL
XOR_OP_ID = BOOL_MAL.index(XOR_OP)


def bool_op_name(idx):
    a, b = [(0, 0), (0, 1), (1, 0), (1, 1)][idx]
    if idx == XOR_OP_ID:
        return "XOR/group-Z2 (a=1,b=0)"
    return f"non-group (a={a},b={b})"


def heap_identity_ok(tab, n):
    """m(m(x,y,z),u,v) == m(x,y,m(z,u,v)) for all x,y,z,u,v."""
    nn = n * n
    for x in range(n):
        for y in range(n):
            for z in range(n):
                mxyz = tab[x * nn + y * n + z]
                for u in range(n):
                    for v in range(n):
                        lhs = tab[mxyz * nn + u * n + v]
                        mzuv = tab[z * nn + u * n + v]
                        rhs = tab[x * nn + y * n + mzuv]
                        if lhs != rhs:
                            return False
    return True


def group_law_from_maltsev(tab, n, zero):
    """Binary op x*y := m(x, zero, y); return associativity/identity/inverse flags."""
    op = [[tab[x * n * n + zero * n + y] for y in range(n)] for x in range(n)]
    assoc = all(op[op[x][y]][z] == op[x][op[y][z]]
                for x in range(n) for y in range(n) for z in range(n))
    ident = all(op[x][zero] == x and op[zero][x] == x for x in range(n))
    invs = all(any(op[x][y] == zero and op[y][x] == zero for y in range(n))
               for x in range(n))
    return assoc, ident, invs


# ===========================================================================
# n = 2 exhaustive
# ===========================================================================

R_XOR2 = rel_sorted([(x, y, x ^ y) for x in range(2) for y in range(2)])
R_AND2 = rel_sorted([(x, y, x & y) for x in range(2) for y in range(2)])
R_COPY2 = rel_sorted([(x, x) for x in range(2)])
R_FANOUT2 = rel_sorted([(x, x, x) for x in range(2)])
R_PIN2 = [rel_sorted([(x,)]) for x in range(2)]


def all_ops2():
    ops = []
    for bits in range(256):
        tab = tuple((bits >> k) & 1 for k in range(8))
        ops.append(tab)
    return ops


def pin_relation(R, pins):
    """pins: tuple over coordinates, None = free, else 0/1 value.
    Returns (raw_filtered_nonempty, projected_relation_on_free_coords)."""
    raw = [t for t in R if all(p is None or t[i] == p for i, p in enumerate(pins))]
    keep = [i for i, p in enumerate(pins) if p is None]
    proj = rel_sorted([tuple(t[i] for i in keep) for t in raw]) if raw else []
    return (len(raw) > 0), proj


def section1_n2():
    section("SECTION 1. DOMAIN {0,1}: ALL 256 TERNARY OPERATIONS; 4 MALTSEV OPS")
    ops = all_ops2()
    mal = [t for t in ops if is_maltsev(t, 2)]
    say(f"all ternary operations on {{0,1}}: {len(ops)} = 2^8")
    say(f"operations satisfying both Maltsev axioms: {len(mal)}")
    assert len(mal) == 4
    for i, t in enumerate(BOOL_MAL):
        assert is_maltsev(t, 2)
        assoc, ident, invs = group_law_from_maltsev(t, 2, 0)
        heap = heap_identity_ok(t, 2)
        say(f"  op{i}: table={t}  (a=m(0,1,0),b=m(1,0,1))={[(0,0),(0,1),(1,0),(1,1)][i]}"
            f"  x*y:=m(x,0,y): assoc={assoc} ident0={ident} inv={invs} heap={heap}"
            f"  name={bool_op_name(i)}")
    say("  (Only op2 = XOR = x-y+z in Z_2 is a group/heap operation.  op0 even makes")
    say("   x*y:=m(x,0,y) a group law isomorphic to Z_2, but m itself is not the associated")
    say("   heap operation x*y^-1*z (m(0,1,0)=0 != 1); op0,op1,op3 are non-heap Maltsev ops.)")

    say()
    say("Preservation counts for Boolean gadgets (arity, |R|, among all 256 ops, among 4 Maltsev ops):")
    gadgets = [("XOR(x,y,x^y)", R_XOR2), ("AND(x,y,x&y)", R_AND2),
               ("COPY(x,x)", R_COPY2), ("FANOUT(x,x,x)", R_FANOUT2),
               ("PIN0", R_PIN2[0]), ("PIN1", R_PIN2[1])]
    for name, R in gadgets:
        c_all = sum(1 for t in ops if preserves_n(t, R, 2))
        c_mal = sum(1 for t in ops if is_maltsev(t, 2) and preserves_n(t, R, 2))
        say(f"  {name:16s} arity={len(R[0])} size={len(R):2d}  all256={c_all:3d}  maltsev4={c_mal}")
    assert sum(1 for t in BOOL_MAL if preserves_n(t, R_XOR2, 2)) == 1
    assert sum(1 for t in BOOL_MAL if preserves_n(t, R_AND2, 2)) == 0
    assert all(preserves_n(t, R_COPY2, 2) and preserves_n(t, R_FANOUT2, 2) for t in BOOL_MAL)

    say()
    say("Intersection XOR & AND:")
    both_all = [t for t in ops if preserves_n(t, R_XOR2, 2) and preserves_n(t, R_AND2, 2)]
    both_mal = [t for t in both_all if is_maltsev(t, 2)]
    def name_op2(t):
        if all(v == 0 for v in t):
            return "constant-0 (trivial)"
        if t == (0, 0, 0, 0, 1, 1, 1, 1):
            return "projection x (trivial)"
        if t == (0, 0, 1, 1, 0, 0, 1, 1):
            return "projection y (trivial)"
        if t == (0, 1, 0, 1, 0, 1, 0, 1):
            return "projection z (trivial)"
        return "nontrivial non-Maltsev"
    say(f"  ops preserving both (any of 256): {len(both_all)}")
    for t in both_all:
        say(f"    table={t}  {name_op2(t)}")
    nontrivial_both = [t for t in both_all if name_op2(t) == "nontrivial non-Maltsev"]
    say(f"  nontrivial ops preserving both: {len(nontrivial_both)} (all 4 are projections/constant-0)")
    say(f"  Maltsev ops preserving both: {len(both_mal)}  <-- EMPTY")
    assert len(both_mal) == 0 and len(nontrivial_both) == 0

    say()
    say("Pin-constraint table for XOR and AND: every one of the 3^3 patterns (F=free,0,1).")
    say("Pinning a coordinate keeps the relation; projection onto free coordinates is used")
    say("(valid because every Maltsev op preserves every singleton: m(c,c,c)=c).")
    for gname, R in [("XOR", R_XOR2), ("AND", R_AND2)]:
        say(f"  {gname}: pattern | raw-size | |proj| | #Maltsev preserving | which ops")
        hist = Counter()
        for pins in itertools.product([None, 0, 1], repeat=3):
            pat = "".join("F" if p is None else str(p) for p in pins)
            nonempty, proj = pin_relation(R, pins)
            if not nonempty:
                say(f"    {pat} | 0 | - | empty (vacuous) | -")
                continue
            # arity 0 case: project to empty tuple
            good = [i for i, t in enumerate(BOOL_MAL) if preserves_n(t, proj, 2)]
            hist[(len(proj), tuple(good))] += 1
            say(f"    {pat} | {sum(1 for x in R if all(p is None or x[j]==p for j,p in enumerate(pins)))}"
                f" | {len(proj)} | {len(good)} | {good}")
        say(f"    {gname} histogram (|proj|, preserving op indices): count = {dict(sorted(hist.items(), key=str))}")

    # verify projection equivalence directly for AND z=0 and XOR x=1 (raw tuples kept)
    for name, R, pins in [("AND", R_AND2, (None, None, 0)), ("XOR", R_XOR2, (1, None, None))]:
        raw = [t for t in R if all(p is None or t[j] == p for j, p in enumerate(pins))]
        c_raw = sum(1 for t in BOOL_MAL if preserves_n(t, raw, 2))
        nonempty, proj = pin_relation(R, pins)
        c_proj = sum(1 for t in BOOL_MAL if preserves_n(t, proj, 2))
        assert c_raw == c_proj
    say("  Projection-vs-raw pinned-relation counts verified equal on example pin patterns.")


# ===========================================================================
# n = 3 exhaustive (numpy, all 531441 Maltsev operations)
# ===========================================================================

def build_maltsev3():
    n = 3
    free = [(x, y, z) for y in range(n) for x in range(n) for z in range(n)
            if x != y and y != z]
    assert len(free) == 12
    F = np.indices((n,) * len(free), dtype=np.uint8).reshape(len(free), -1).T.copy()
    N = F.shape[0]
    assert N == 3 ** 12 == 531441
    T = np.zeros((N, 27), dtype=np.uint8)
    for x in range(n):
        for y in range(n):
            for z in range(n):
                idx = x * 9 + y * 3 + z
                if x == y:
                    T[:, idx] = z
                elif y == z:
                    T[:, idx] = x
    for j, (x, y, z) in enumerate(free):
        T[:, x * 9 + y * 3 + z] = F[:, j]
    # exact axiom check on all rows
    for x in range(n):
        for y in range(n):
            assert np.all(T[:, x * 9 + x * 3 + y] == y)
            assert np.all(T[:, x * 9 + y * 3 + y] == x)
    # rows are distinct because free entries are
    assert len({T[i].tobytes() for i in range(0, N, 10007)}) > 0
    return T


def count_preserving3(T, R, seed=12345, want_tables=False, max_tables=20):
    """Exact count of rows of T preserving R (R nonempty, arity <= 8)."""
    R = rel_sorted(R)
    if not R:
        return 0, []
    arity = len(R[0])
    if arity == 0:
        return T.shape[0], []
    S = set(R)
    lut = np.zeros(3 ** arity, dtype=bool)
    for tup in R:
        code = 0
        for v in tup:
            code = code * 3 + v
        lut[code] = True
    triples = [(x, y, z) for x in R for y in R for z in R]
    random.Random(seed).shuffle(triples)
    idxs = np.array([[x[p] * 9 + y[p] * 3 + z[p] for p in range(arity)]
                     for (x, y, z) in triples], dtype=np.int64)
    active = np.arange(T.shape[0])
    b = 0
    ntr = len(triples)
    while b < ntr and active.size > 64:
        sub = idxs[b:b + 16]
        Ta = T[active]
        outs = Ta[:, sub[:, 0]].astype(np.int32)
        for p in range(1, arity):
            outs = outs * 3 + Ta[:, sub[:, p]].astype(np.int32)
        ok = lut[outs].all(axis=1)
        active = active[ok]
        if active.size == 0:
            return 0, []
        b += 16
    if b >= ntr:
        # every triple was checked vectorised for all remaining ops
        cnt = int(active.size)
        tabs = []
        if want_tables and cnt <= max_tables:
            tabs = [tuple(int(v) for v in T[i]) for i in active]
        return cnt, tabs
    # exact Python finish on at most 64 candidates over ALL triples
    tabs = []
    for i in active:
        tb = tuple(int(v) for v in T[i])
        good = True
        for (x, y, z) in triples:
            out = tuple(tb[x[p] * 9 + y[p] * 3 + z[p]] for p in range(arity))
            if out not in S:
                good = False
                break
        if good:
            tabs.append(tb)
    return len(tabs), (tabs if (want_tables and len(tabs) <= max_tables) else [])


def rel_add3():
    return [(x, y, (x + y) % 3) for x in range(3) for y in range(3)]


def rel_mul3():
    return [(x, y, (x * y) % 3) for x in range(3) for y in range(3)]


def project_pin(R, coord, val):
    return rel_sorted([tuple(t[j] for j in range(len(t)) if j != coord)
                       for t in R if t[coord] == val])


def section2_n3():
    section("SECTION 2. DOMAIN Z_3: ALL 531,441 MALTSEV OPS (COMPLETE EXHAUSTIVE)")
    t0 = time.perf_counter()
    T = build_maltsev3()
    say(f"built table of all {T.shape[0]} Maltsev operations on {{0,1,2}}")
    say("Indexing: m(x,y,z)=table[x*9+y*3+z]; free entries: 12 triples with x!=y, y!=z.")
    say("Preservation counted over ALL 531,441 Maltsev operations; ZERO sampling.")
    say()
    add3 = rel_add3()
    mul3 = rel_mul3()
    say(f"R_add3 = {{(x,y,x+y mod 3)}}, arity 3, |R|={len(add3)}")
    say(f"R_mul3 = {{(x,y,x*y mod 3)}}, arity 3, |R|={len(mul3)}")
    c_add, tabs_add = count_preserving3(T, add3, seed=101, want_tables=True)
    c_mul, _ = count_preserving3(T, mul3, seed=102)
    std3 = tuple((x - y + z) % 3 for x in range(3) for y in range(3) for z in range(3))
    say(f"  survivors for R_add3: {c_add}")
    say(f"  survivors for R_mul3: {c_mul}")
    assert c_add == 1 and c_mul == 0
    assert tabs_add[0] == std3
    say(f"  unique R_add3 survivor table: {tabs_add[0]}")
    say(f"  rendered as rows x, columns y, strings over z: {fmt_table(tabs_add[0], 3)}")
    say(f"  equals standard x-y+z mod 3: {tabs_add[0] == std3}; heap/group op: {heap_identity_ok(std3, 3)}")
    # relabelings of the Z3 heap op are all the same (S3 = AGL(1,3))
    perms3 = list(itertools.permutations(range(3)))
    def conj3(tab, phi):
        inv = [0] * 3
        for i, p in enumerate(phi):
            inv[p] = i
        return tuple(phi[tab[inv[a] * 9 + inv[b] * 3 + inv[c]]]
                     for a in range(3) for b in range(3) for c in range(3))
    relabeled = {conj3(std3, phi) for phi in perms3}
    say(f"  distinct relabelings of the unique survivor under all 6 permutations of Z_3: {len(relabeled)}")
    assert len(relabeled) == 1

    say()
    say("Pinned / auxiliary relations (projected onto free coordinates; exact counts):")
    pinned = [
        ("add3 pin x=0", project_pin(add3, 0, 0)),
        ("add3 pin x=1", project_pin(add3, 0, 1)),
        ("add3 pin x=2", project_pin(add3, 0, 2)),
        ("add3 pin y=0", project_pin(add3, 1, 0)),
        ("add3 pin y=1", project_pin(add3, 1, 1)),
        ("add3 pin y=2", project_pin(add3, 1, 2)),
        ("add3 pin z=0", project_pin(add3, 2, 0)),
        ("add3 pin z=1", project_pin(add3, 2, 1)),
        ("add3 pin z=2", project_pin(add3, 2, 2)),
        ("mul3 pin x=0", project_pin(mul3, 0, 0)),
        ("mul3 pin x=1", project_pin(mul3, 0, 1)),
        ("mul3 pin x=2", project_pin(mul3, 0, 2)),
        ("mul3 pin y=0", project_pin(mul3, 1, 0)),
        ("mul3 pin y=1", project_pin(mul3, 1, 1)),
        ("mul3 pin y=2", project_pin(mul3, 1, 2)),
        ("mul3 pin z=0", project_pin(mul3, 2, 0)),
        ("mul3 pin z=1", project_pin(mul3, 2, 1)),
        ("mul3 pin z=2", project_pin(mul3, 2, 2)),
        ("copy (x,x)", [(x, x) for x in range(3)]),
        ("fanout (x,x,x)", [(x, x, x) for x in range(3)]),
        ("pin constant 0", [(0,)]),
        ("pin constant 1", [(1,)]),
        ("pin constant 2", [(2,)]),
    ]
    counts = {}
    for name, R in pinned:
        c, _ = count_preserving3(T, R, seed=200 + len(counts))
        counts[name] = c
        say(f"  {name:16s} arity={len(R[0])} |R|={len(R):2d}  preserving Maltsev ops = {c}")
    assert counts["copy (x,x)"] == 531441
    assert counts["fanout (x,x,x)"] == 531441
    assert counts["pin constant 0"] == counts["pin constant 1"] == counts["pin constant 2"] == 531441
    assert counts["mul3 pin z=0"] == 0
    # verify projected pin count equals raw pinned-relation count for add3 pin x=1
    raw_pin = [t for t in add3 if t[0] == 1]
    c_raw, _ = count_preserving3(T, raw_pin, seed=999)
    assert c_raw == counts["add3 pin x=1"]
    say(f"  raw-vs-projected check add3 pin x=1: raw count={c_raw} projected count={counts['add3 pin x=1']} (equal)")
    say()
    say("Intersection of add3 and mul3 constraints on the SAME sort: 0 (mul3 alone already has 0).")
    say("Multiplication mod 3, zero-divisor relation {xy=0}, copy/fanout/pins are all pinned above.")
    say("Note: mul3 pin z=0 (zero divisors, 5 pairs) admits 0 Maltsev ops; mul3 itself admits 0.")
    say("      add3 pin x=0 gives copy embedded with a constant and is preserved by all 531441 ops.")


# ===========================================================================
# n = 4 structured families + complete additive classes
# ===========================================================================

def lift_bool_op(tab):
    def fn(a, b, c):
        lo = tab[(a & 1) * 4 + (b & 1) * 2 + (c & 1)]
        hi = tab[((a >> 1) & 1) * 4 + ((b >> 1) & 1) * 2 + ((c >> 1) & 1)]
        return lo | (hi << 1)
    return tuple(fn(a, b, c) for a in range(4) for b in range(4) for c in range(4))


def tab4(fn):
    return tuple(fn(a, b, c) for a in range(4) for b in range(4) for c in range(4))


def conjugate4(tab, phi):
    inv = [0] * 4
    for i, p in enumerate(phi):
        inv[p] = i
    return tab4(lambda a, b, c: phi[tab[inv[a] * 16 + inv[b] * 4 + inv[c]]])


def f4_mul(x, y):
    # labels 0,1,2,3 = 0, 1, alpha, alpha+1 with alpha^2=alpha+1
    a0, a1 = x & 1, (x >> 1) & 1
    b0, b1 = y & 1, (y >> 1) & 1
    c0 = (a0 * b0) ^ (a1 * b1)
    c1 = (a0 * b1) ^ (a1 * b0) ^ (a1 * b1)
    return c0 | (c1 << 1)


def section3_n4():
    section("SECTION 3. DOMAIN SIZE 4: STRUCTURED FAMILIES + COMPLETE ADDITIVE SUBCLASSES")
    perms = list(itertools.permutations(range(4)))
    lifts = sorted({lift_bool_op(t) for t in BOOL_MAL})
    z4_base = tab4(lambda x, y, z: (x - y + z) % 4)
    v4_base = tab4(lambda x, y, z: x ^ y ^ z)
    group_ops = sorted({conjugate4(t, phi) for t in (z4_base, v4_base) for phi in perms})
    rel_lifts = sorted({conjugate4(t, phi) for t in lifts for phi in perms})
    big = sorted(set(lifts) | set(group_ops) | set(rel_lifts))
    say("A ternary op on 4 elements has 4^3=64 table entries, so exhaustive search is")
    say("4^64 = 2^128 ~ 3.4e38 operations: INFEASIBLE and NOT enumerated here.")
    say("Structured/complete families that ARE enumerated:")
    say(f"  coordinatewise lifts of 4 Boolean Maltsev ops to 2-bit words: {len(lifts)}")
    say(f"  all 24 relabelings (conjugates) of those lifts (distinct):     {len(rel_lifts)}")
    say(f"  group-heap operations: 3 cyclic-Z4 heaps + 1 V4/XOR heap:      {len(group_ops)}")
    say(f"  union 'big' tested family:                                      {len(big)}")
    say("  For R_add4 and R_addV4 the additive-homomorphism proof (Theorem 2 in the")
    say("  option note) makes the exhaustive linear classes below COMPLETE for all 4^64 ops:")
    say("    R_add4:  all additive maps Z4^3 -> Z4 are x -> a*x+b*y+c*z mod 4 (64 maps).")
    say("    R_addV4: all F2-linear maps V4^3 (6 bits) -> V4 (2 bits) (4096 maps).")
    say()

    R_add4 = rel_sorted([(x, y, (x + y) % 4) for x in range(4) for y in range(4)])
    R_mul4 = rel_sorted([(x, y, (x * y) % 4) for x in range(4) for y in range(4)])
    R_addV4 = rel_sorted([(x, y, x ^ y) for x in range(4) for y in range(4)])
    R_mulF4 = rel_sorted([(x, y, f4_mul(x, y)) for x in range(4) for y in range(4)])
    R_bitand = rel_sorted([(x, y, x & y) for x in range(4) for y in range(4)])
    R_zero4 = rel_sorted([(x, y) for x in range(4) for y in range(4) if (x * y) % 4 == 0])
    R_zeroF4 = rel_sorted([(x, y) for x in range(4) for y in range(4) if f4_mul(x, y) == 0])
    R_copy4 = rel_sorted([(x, x) for x in range(4)])
    R_fanout4 = rel_sorted([(x, x, x) for x in range(4)])
    R_pin4 = [rel_sorted([(x,)]) for x in range(1)]

    rels = [
        ("R_add4 (x+y mod 4)", R_add4),
        ("R_mul4 (x*y mod 4)", R_mul4),
        ("R_addV4 (x XOR y)", R_addV4),
        ("R_mulF4 (F4 mult)", R_mulF4),
        ("R_bitand (2-bit AND)", R_bitand),
        ("R_zero4 (xy=0 mod 4)", R_zero4),
        ("R_zeroF4 (xy=0 in F4)", R_zeroF4),
        ("R_copy4 (x,x)", R_copy4),
        ("R_fanout4 (x,x,x)", R_fanout4),
        ("R_pin0", R_pin4[0]),
    ]
    say(f"{'relation':28s} arity  |R|  lifts(4) relLifts(16) group(4) BIG(19)")
    survivors = {}
    for name, R in rels:
        c_l = sum(1 for t in lifts if preserves_n(t, R, 4))
        c_rl = sum(1 for t in rel_lifts if preserves_n(t, R, 4))
        c_g = sum(1 for t in group_ops if preserves_n(t, R, 4))
        c_b = sum(1 for t in big if preserves_n(t, R, 4))
        survivors[name] = [t for t in big if preserves_n(t, R, 4)]
        say(f"{name:28s} {len(R[0]):5d} {len(R):3d}  {c_l:8d} {c_rl:11d} {c_g:8d} {c_b:7d}")
    assert survivors["R_add4 (x+y mod 4)"] == [z4_base]
    assert survivors["R_addV4 (x XOR y)"] == [v4_base]
    for nm in ("R_mul4 (x*y mod 4)", "R_mulF4 (F4 mult)", "R_bitand (2-bit AND)",
               "R_zero4 (xy=0 mod 4)", "R_zeroF4 (xy=0 in F4)"):
        assert survivors[nm] == []
    assert survivors["R_copy4 (x,x)"] == big
    assert survivors["R_fanout4 (x,x,x)"] == big
    assert survivors["R_pin0"] == big
    say("  Unique R_add4 survivor in big = standard Z4 op x-y+z mod 4;")
    say("  Unique R_addV4 survivor in big = V4/XOR op x^y^z.")
    say("  All multiplication graphs, bitwise 2-bit AND, and zero-divisor relations: 0 survivors in big.")
    say("  R_mul4, R_mulF4 and R_bitand have 0 Maltsev preservers among ALL 4^64 ops by the")
    say("  commutative-monoid homomorphism theorem (each is a commutative monoid with 0/identity")
    say("  and non-invertible elements; bitwise AND on 2 bits has identity 3=11_2).")
    say("  (Zero-divisor relations R_zero4/R_zeroF4 are not operation graphs; 0 checked in big only.)")
    say("  Copy, fanout and singleton pins: preserved by all 19 (as forced by Maltsev axioms).")

    say()
    say("Exhaustive additive-preserving classes (COMPLETE for their relations among all 4^64 ops):")
    # Z4 linear maps
    mal_z4 = []
    for a in range(4):
        for b in range(4):
            for c in range(4):
                tab = tab4(lambda x, y, z, a=a, b=b, c=c: (a * x + b * y + c * z) % 4)
                # verify additivity L(u+v)=L(u)+L(v) on all u,v in Z4^3
                ok = True
                for u1 in range(4):
                    for u2 in range(4):
                        for u3 in range(4):
                            for v1 in range(4):
                                for v2 in range(4):
                                    for v3 in range(4):
                                        lhs = tab[((u1 + v1) % 4) * 16 + ((u2 + v2) % 4) * 4 + ((u3 + v3) % 4)]
                                        rhs = (tab[u1 * 16 + u2 * 4 + u3] + tab[v1 * 16 + v2 * 4 + v3]) % 4
                                        if lhs != rhs:
                                            ok = False
                                            break
                                    if not ok: break
                                if not ok: break
                            if not ok: break
                        if not ok: break
                    if not ok: break
                assert ok
                if is_maltsev(tab, 4):
                    mal_z4.append(((a, b, c), tab))
    say(f"  Z4^3 additive maps (coefficients a,b,c in Z4): 64, all preserve R_add4")
    say(f"    among them Maltsev: {len(mal_z4)} with coefficients {mal_z4[0][0]}; equals z4_base: {mal_z4[0][1] == z4_base}")
    assert len(mal_z4) == 1 and mal_z4[0][0] == (1, 3, 1) and mal_z4[0][1] == z4_base

    # V4 linear maps: 2x6 F2 matrices
    mal_v4 = []
    def linear_L(r0, r1, v):
        return ((r0 & v).bit_count() & 1) | (((r1 & v).bit_count() & 1) << 1)
    count_v4 = 0
    for r0 in range(64):
        for r1 in range(64):
            count_v4 += 1
            vals = [linear_L(r0, r1, v) for v in range(64)]
            # exact linearity check: vals equals XOR of its six basis values
            bvals = [vals[1 << i] for i in range(6)]
            for v in range(64):
                acc = 0
                for i in range(6):
                    if (v >> i) & 1:
                        acc ^= bvals[i]
                assert vals[v] == acc
            tab = tuple(vals[x | (y << 2) | (z << 4)]
                        for x in range(4) for y in range(4) for z in range(4))
            # Basis check above proves vals[u^v] = vals[u]^vals[v] on all 64 inputs,
            # i.e. the map is F2-linear, hence preserves the graph of V4 addition.
            if is_maltsev(tab, 4):
                mal_v4.append(((r0, r1), tab))
    say(f"  V4^3=2^6 -> V4=2^2 F2-linear maps: {count_v4}, all are additive on V4^3")
    say(f"    (linearity verified exactly on all 64 inputs of each map)")
    say(f"    among them Maltsev: {len(mal_v4)}; equals v4_base: {mal_v4[0][1] == v4_base}")
    assert len(mal_v4) == 1 and mal_v4[0][1] == v4_base
    assert preserves_n(v4_base, R_addV4, 4)
    say("  (Both classes are complete for their addition graphs by the homomorphism argument.)")


# ===========================================================================
# n = 2 bit-level multi-sorted relations
# ===========================================================================

R_HALFADDER = rel_sorted([(a, b, a ^ b, a & b) for a in (0, 1) for b in (0, 1)])


def rel_add2bit():
    return rel_sorted([(a & 1, (a >> 1) & 1, b & 1, (b >> 1) & 1,
                        ((a + b) % 4) & 1, (((a + b) % 4) >> 1) & 1)
                       for a in range(4) for b in range(4)])


def rel_mul2bit():
    R = []
    for a in range(4):
        for b in range(4):
            p = a * b
            R.append((a & 1, (a >> 1) & 1, b & 1, (b >> 1) & 1,
                      p & 1, (p >> 1) & 1, (p >> 2) & 1, (p >> 3) & 1))
    return rel_sorted(R)


R_ADD2BIT = rel_add2bit()
R_MUL2BIT = rel_mul2bit()


def count_maltsev_assignments_bits(R, nw, seed=4242):
    """Exact count over all 4^nw assignments of one of the 4 Boolean Maltsev ops
    to each of nw wire-sorts, preserving relation R (list of bit tuples)."""
    ops_arr = np.array(BOOL_MAL, dtype=np.uint8)  # shape (4,8)
    N = 4 ** nw
    C = np.indices((4,) * nw, dtype=np.uint8).reshape(nw, -1).T.copy()
    R = rel_sorted(R)
    arity = len(R[0])
    assert arity == nw
    S = set(R)
    lut = np.zeros(1 << arity, dtype=bool)
    for tup in R:
        code = 0
        for v in tup:
            code = (code << 1) | v
        lut[code] = True
    triples = [(x, y, z) for x in R for y in R for z in R]
    random.Random(seed).shuffle(triples)
    tri_arr = np.array(triples, dtype=np.uint8)
    active = np.arange(N)
    done_all = True
    for ti in range(len(triples)):
        if active.size == 0:
            return 0
        if active.size <= 200 and ti > 0:
            done_all = False
            break
        x, y, z = tri_arr[ti]
        Ca = C[active]
        code = np.zeros(active.size, dtype=np.int32)
        for p in range(nw):
            idx = x[p] * 4 + y[p] * 2 + z[p]
            code = (code << 1) | ops_arr[Ca[:, p], idx].astype(np.int32)
        active = active[lut[code]]
    if done_all:
        return int(active.size)
    if active.size == 0:
        return 0
    survivors = 0
    for ci in active:
        cand = C[ci]
        good = True
        for (x, y, z) in triples:
            out = tuple(int(ops_arr[cand[p], x[p] * 4 + y[p] * 2 + z[p]]) for p in range(nw))
            if out not in S:
                good = False
                break
        if good:
            survivors += 1
    return survivors


# ===========================================================================
# Small finite groups, subgroups, quotients, Goursat
# ===========================================================================

class Group:
    def __init__(self, name, elems, mul_fn, ident):
        self.name = name
        self.elems = list(elems)
        self.n = len(self.elems)
        self.idx = {e: i for i, e in enumerate(self.elems)}
        self.mul = [[self.idx[mul_fn(self.elems[i], self.elems[j])] for j in range(self.n)]
                    for i in range(self.n)]
        self.e = self.idx[ident]
        self.inv = [0] * self.n
        for i in range(self.n):
            for j in range(self.n):
                if self.mul[i][j] == self.e and self.mul[j][i] == self.e:
                    self.inv[i] = j
                    break
        # sanity: group axioms
        assert all(self.mul[i][self.e] == i and self.mul[self.e][i] == i for i in range(self.n))
        assert all(self.mul[i][self.inv[i]] == self.e and self.mul[self.inv[i]][i] == self.e
                   for i in range(self.n))
        assert all(self.mul[self.mul[a][b]][c] == self.mul[a][self.mul[b][c]]
                   for a in range(self.n) for b in range(self.n) for c in range(self.n))

    def is_abelian(self):
        return all(self.mul[a][b] == self.mul[b][a]
                   for a in range(self.n) for b in range(self.n))


def cyclic_group(n):
    return Group(f"Z{n}", list(range(n)), lambda a, b: (a + b) % n, 0)


def direct_product(A, B, name):
    elems = [(a, b) for a in range(A.n) for b in range(B.n)]
    def mul(u, v):
        return (A.mul[u[0]][v[0]], B.mul[u[1]][v[1]])
    return Group(name, elems, mul, (A.e, B.e))


def perm_mul(p, q):
    return tuple(p[q[i]] for i in range(len(p)))


def perm_inv(p):
    r = [0] * len(p)
    for i, x in enumerate(p):
        r[x] = i
    return tuple(r)


def perm_parity(p):
    inv = sum(1 for i in range(len(p)) for j in range(i + 1, len(p)) if p[i] > p[j])
    return inv % 2


Z2 = cyclic_group(2)
Z3 = cyclic_group(3)
Z4 = cyclic_group(4)
V4 = direct_product(Z2, Z2, "V4=Z2xZ2")
Z6 = direct_product(Z3, Z2, "Z6=Z3xZ2")
S3 = Group("S3", sorted(itertools.permutations(range(3))), perm_mul, (0, 1, 2))
A4 = Group("A4", sorted(p for p in itertools.permutations(range(4)) if perm_parity(p) == 0),
           perm_mul, (0, 1, 2, 3))
S3xZ2 = direct_product(S3, Z2, "S3xZ2")
ALL_GROUPS = [Z2, Z3, Z4, V4, Z6, S3, A4, S3xZ2]


def gens_closure(gens, G):
    K = {G.e}
    todo = []
    for g in gens:
        for h in (g, G.inv[g]):
            if h not in K:
                K.add(h)
                todo.append(h)
    while todo:
        x = todo.pop()
        for y in list(K):
            z = G.mul[x][y]
            if z not in K:
                K.add(z)
                todo.append(z)
            z = G.mul[y][x]
            if z not in K:
                K.add(z)
                todo.append(z)
    return frozenset(K)


def subgroups_small(G):
    subs = {frozenset([G.e])}
    frontier = [frozenset([G.e])]
    while frontier:
        K = frontier.pop()
        for g in range(G.n):
            if g in K:
                continue
            H = gens_closure(list(K) + [g], G)
            if H not in subs:
                subs.add(H)
                frontier.append(H)
    return sorted(subs, key=lambda s: (len(s), sorted(s)))


def is_normal_in(N, H, G):
    for h in H:
        ih = G.inv[h]
        for n in N:
            if G.mul[G.mul[h][n]][ih] not in N:
                return False
    return True


def quotient_group(H, N, G):
    """H subgroup, N normal in H. Returns (Q, cmap element->coset index)."""
    cosets = []
    seen = set()
    cmap = {}
    for h in sorted(H):
        if h in seen:
            continue
        C = frozenset(G.mul[h][n] for n in N)
        ci = len(cosets)
        cosets.append(C)
        for x in C:
            seen.add(x)
            cmap[x] = ci
    q = len(cosets)
    cidx = {C: i for i, C in enumerate(cosets)}
    Q = Group.__new__(Group)
    Q.name = f"quot({len(H)}/{len(N)})"
    Q.elems = cosets
    Q.n = q
    Q.mul = [[0] * q for _ in range(q)]
    for i in range(q):
        for j in range(q):
            prod = frozenset(G.mul[x][y] for x in cosets[i] for y in cosets[j])
            Q.mul[i][j] = cidx[prod]
    Q.e = cidx[frozenset(N)]
    Q.inv = [0] * q
    for i in range(q):
        for j in range(q):
            if Q.mul[i][j] == Q.e and Q.mul[j][i] == Q.e:
                Q.inv[i] = j
                break
    return Q, cmap


def _gen_closure_elems(S, Q):
    K = {Q.e}
    todo = [Q.e]
    S = list(S)
    while todo:
        x = todo.pop()
        for g in S:
            z = Q.mul[x][g]
            if z not in K:
                K.add(z)
                todo.append(z)
    return K


def find_generators(Q):
    for a in range(Q.n):
        if len(_gen_closure_elems([a], Q)) == Q.n:
            return [a]
    for a in range(Q.n):
        for b in range(a + 1, Q.n):
            if len(_gen_closure_elems([a, b], Q)) == Q.n:
                return [a, b]
    for a in range(Q.n):
        for b in range(a + 1, Q.n):
            for c in range(b + 1, Q.n):
                if len(_gen_closure_elems([a, b, c], Q)) == Q.n:
                    return [a, b, c]
    return list(range(Q.n))


def isomorphisms(Q1, Q2):
    if Q1.n != Q2.n:
        return []
    q = Q1.n
    if q == 1:
        return [(0,)]
    gens = find_generators(Q1)
    res = []
    for imgs in itertools.product(range(Q2.n), repeat=len(gens)):
        mp = {Q1.e: Q2.e}
        queue = [Q1.e]
        ok = True
        while queue and ok:
            x = queue.pop()
            for g, ig in zip(gens, imgs):
                y = Q1.mul[x][g]
                iy = Q2.mul[mp[x]][ig]
                if y in mp:
                    if mp[y] != iy:
                        ok = False
                        break
                else:
                    mp[y] = iy
                    queue.append(y)
        if not ok or len(mp) != q or len(set(mp.values())) != q:
            continue
        if any(mp[Q1.mul[a][b]] != Q2.mul[mp[a]][mp[b]]
               for a in range(q) for b in range(q)):
            continue
        res.append(tuple(mp[i] for i in range(q)))
    return res


def goursat_subgroups(G):
    """All subgroups of GxG via Goursat's lemma, plus Goursat metadata.
    Returns (subgroups_of_G, data, Kdict) where Kdict maps frozenset of
    pair-indices x*n+y to (H1,N1,H2,N2,Q,phi)."""
    subs = subgroups_small(G)
    data = []
    for H in subs:
        for N in subs:
            if not (N <= H):
                continue
            if not is_normal_in(N, H, G):
                continue
            Q, cmap = quotient_group(H, N, G)
            data.append((frozenset(H), frozenset(N), Q, cmap))
    Kdict = {}
    raw = 0
    for H1, N1, Q1, cm1 in data:
        for H2, N2, Q2, cm2 in data:
            if Q1.n != Q2.n:
                continue
            isos = isomorphisms(Q1, Q2)
            if not isos:
                continue
            for phi in isos:
                K = frozenset(x * G.n + y for x in H1 for y in H2
                              if phi[cm1[x]] == cm2[y])
                raw += 1
                if K not in Kdict:
                    Kdict[K] = (H1, N1, H2, N2, Q1, phi)
    return subs, data, Kdict, raw


def pair_mul(u, v, n, G):
    a, b = divmod(u, n)
    c, d = divmod(v, n)
    return G.mul[a][c] * n + G.mul[b][d]


def pair_inv(u, n, G):
    a, b = divmod(u, n)
    return G.inv[a] * n + G.inv[b]


def check_pair_subgroup(K, G):
    n = G.n
    if G.e * n + G.e not in K:
        return False
    Kl = list(K)
    for u in Kl:
        if pair_inv(u, n, G) not in K:
            return False
    for u in Kl:
        for v in Kl:
            if pair_mul(u, v, n, G) not in K:
                return False
    return True


def cosets_pair(K, G):
    n = G.n
    N = n * n
    covered = set()
    cosets = []
    for a in range(N):
        if a in covered:
            continue
        C = frozenset(pair_mul(a, k, n, G) for k in K)
        cosets.append(C)
        covered |= C
    return cosets


def coset_closed_pair(C, G):
    n = G.n
    Cl = list(C)
    inv = {u: pair_inv(u, n, G) for u in Cl}
    for x in Cl:
        for y in Cl:
            xy = pair_mul(x, inv[y], n, G)
            for z in Cl:
                if pair_mul(xy, z, n, G) not in C:
                    return False
    return True


# ===========================================================================
# Relation coset / preservation helpers for groups
# ===========================================================================

def is_subgroup_tuples(K, G, t):
    if not K:
        return False
    e = (G.e,) * t
    if e not in K:
        return False
    for a in K:
        if tuple(G.inv[x] for x in a) not in K:
            return False
    for a in K:
        for b in K:
            if tuple(G.mul[x][y] for x, y in zip(a, b)) not in K:
                return False
    return True


def coset_check(R, G):
    """R is a relation on G^t (list of tuples of element indices).
    Translation by the first tuple gives K; R is a coset iff K is a subgroup."""
    R = rel_sorted(R)
    if not R:
        return False, 0
    t = len(R[0])
    b = R[0]
    K = {tuple(G.mul[G.inv[b[p]]][x[p]] for p in range(t)) for x in R}
    return is_subgroup_tuples(K, G, t), len(K)


def preserved_group_m(R, G):
    R = rel_sorted(R)
    S = set(R)
    t = len(R[0])
    Rl = list(R)
    for x in Rl:
        for y in Rl:
            xy = [G.mul[x[p]][G.inv[y[p]]] for p in range(t)]
            for z in Rl:
                out = tuple(G.mul[xy[p]][z[p]] for p in range(t))
                if out not in S:
                    return False
    return True


def group_relation_suite(G):
    n = G.n
    e = G.e
    mul = G.mul
    inv = G.inv
    # noncentral element for conjugation automorphism if one exists
    g_aut = e
    for g in range(n):
        if any(mul[mul[g][x]][inv[g]] != x for x in range(n)):
            g_aut = g
            break
    return [
        ("prod(x,y,xy)", rel_sorted([(x, y, mul[x][y]) for x in range(n) for y in range(n)])),
        ("inv(x,x^-1)", rel_sorted([(x, inv[x]) for x in range(n)])),
        ("square(x,x^2)", rel_sorted([(x, mul[x][x]) for x in range(n)])),
        ("conj(yxy^-1=z)", rel_sorted([(x, y, mul[mul[y][x]][inv[y]])
                                      for x in range(n) for y in range(n)])),
        ("comm(x,y,[x,y])", rel_sorted([(x, y, mul[mul[mul[x][y]][inv[x]]][inv[y]])
                                       for x in range(n) for y in range(n)])),
        ("aut(x,gxg^-1)", rel_sorted([(x, mul[mul[g_aut][x]][inv[g_aut]])
                                      for x in range(n)])),
        ("copy(x,x)", rel_sorted([(x, x) for x in range(n)])),
        ("fanout(x,x,x)", rel_sorted([(x, x, x) for x in range(n)])),
        ("pin(e)", rel_sorted([(e,)])),
    ]


def all_keys_tuples(K, n):
    """Convert frozenset of pair-indices x*n+y into relation tuples (x,y)."""
    return [(z // n, z % n) for z in K]


def section4_multisorted():
    section("SECTION 4. MULTI-SORTED, BIT-LEVEL AND DIMENSION-2 ENCODINGS")
    perms = list(itertools.permutations(range(4)))
    lifts = sorted({lift_bool_op(t) for t in BOOL_MAL})
    rel_lifts = sorted({conjugate4(t, phi) for t in lifts for phi in perms})
    z4_base = tab4(lambda x, y, z: (x - y + z) % 4)
    v4_base = tab4(lambda x, y, z: x ^ y ^ z)
    big = sorted({z4_base, v4_base} | set(rel_lifts))

    say("4A. Single-sort Boolean relations of arity > 3 (one of the 4 Boolean Maltsev ops):")
    for name, R in [("half-adder (a,b,s,c)", R_HALFADDER),
                    ("2-bit modular adder (a0,a1,b0,b1,s0,s1)", R_ADD2BIT),
                    ("2-bit multiplier (a0,a1,b0,b1,p0..p3)", R_MUL2BIT)]:
        good = [i for i, t in enumerate(BOOL_MAL) if preserves_n(t, R, 2)]
        say(f"  {name:42s} arity={len(R[0])} |R|={len(R):2d}  preserving Boolean Maltsev ops: {len(good)} {good}")
    assert all(sum(1 for t in BOOL_MAL if preserves_n(t, R, 2)) == 0
               for R in (R_HALFADDER, R_ADD2BIT, R_MUL2BIT))

    say()
    say("4B. Multi-sorted Boolean wires with an INDEPENDENT Boolean Maltsev sort per wire:")
    say("    (each wire p gets its own m_p in the 4 Boolean Maltsev ops; exact over 4^wires)")
    for name, R, nw in [("XOR(x,y,x^y) arity3", R_XOR2, 3),
                        ("AND(x,y,x&y) arity3", R_AND2, 3),
                        ("half-adder arity4", R_HALFADDER, 4),
                        ("2-bit modular adder arity6", R_ADD2BIT, 6),
                        ("2-bit multiplier arity8", R_MUL2BIT, 8)]:
        c = count_maltsev_assignments_bits(R, nw)
        say(f"  {name:32s} wires={nw} candidates=4^{nw}={4**nw:6d}  preserving assignments={c}")
        assert c == 0 or (name.startswith("XOR") and c == 1)
    # identify the unique XOR triple: (XOR,XOR,XOR)
    ops_arr = np.array(BOOL_MAL, dtype=np.uint8)
    # direct tiny check for the unique triple preserving XOR per coordinate
    good_triples = []
    for i in range(4):
        for j in range(4):
            for k in range(4):
                ms = [BOOL_MAL[i], BOOL_MAL[j], BOOL_MAL[k]]
                S = set(R_XOR2)
                ok = True
                for x in R_XOR2:
                    for y in R_XOR2:
                        for z in R_XOR2:
                            if tuple(ms[p][x[p] * 4 + y[p] * 2 + z[p]] for p in range(3)) not in S:
                                ok = False
                                break
                        if not ok: break
                    if not ok: break
                if ok:
                    good_triples.append((i, j, k))
    say(f"  unique XOR per-wire assignment tuple: {good_triples}")
    assert good_triples == [(XOR_OP_ID, XOR_OP_ID, XOR_OP_ID)]
    say("  => arbitrary per-wire Boolean sorts do NOT rescue AND, half-adder, 2-bit add or 2-bit mul.")

    say()
    say("4C. Dimension-2 (2-bit word) encoding compatibility, all 24 bijections phi of {0,1,2,3}:")
    def compatible(m_bit, m_other, phi):
        for u1 in range(4):
            for u2 in range(4):
                for u3 in range(4):
                    lhs = m_other[phi[u1] * 16 + phi[u2] * 4 + phi[u3]]
                    rhs = phi[m_bit[u1 * 16 + u2 * 4 + u3]]
                    if lhs != rhs:
                        return False
        return True
    total = add4_compat = addV4_compat = 0
    for phi in perms:
        for mb in rel_lifts:
            for mo in big:
                if compatible(mb, mo, phi):
                    total += 1
                    if mo == z4_base:
                        add4_compat += 1
                    if mo == v4_base:
                        addV4_compat += 1
    say(f"  m_bit in relLifts(16) x m_other in BIG(19) x phi(24) = {16*19*24} triples")
    say(f"    compatible isomorphisms (mb,mo,phi): {total}")
    say(f"    compatible with mo = unique R_add4 survivor (cyclic Z4 heap): {add4_compat}  <-- NONE")
    say(f"    compatible with mo = unique R_addV4 survivor (XOR/V4 heap):    {addV4_compat}")
    assert total == 16 * 24 == 384 and add4_compat == 0 and addV4_compat == 24
    say("  (Compatible pairs exist only when both sorts carry isomorphic relabeled-Boolean")
    say("   operations; NO such m_other preserves R_add4, since the unique R_add4 survivor")
    say("   is the cyclic Z4 heap.  The additive V4/XOR case is compatible for all 24 phi.)")
    # Also check: with V4 addition on the word sort, the XOR-lift is the unique compatible
    # bit-sort op; so F4/V4 addition 2-bit encoding works, Z4 addition does not.
    say("  Conclusion: binary encoding of Z4 addition with compatible Maltsev ops is impossible;")
    say("  binary encoding of V4/XOR addition works (XOR-lift on pairs, 24/24 bijections).")

    say()
    say("4D. Multi-sorted quotient / homomorphism graphs (sorts G and quotient):")
    # S3 -> Z2 sign
    s3_elems = S3.elems
    def sign_S3(i):
        return perm_parity(s3_elems[i])
    # verify sign hom: sign(m_S3(x,y,z)) = sign(x)-sign(y)+sign(z) in Z2
    ok_sign = all(sign_S3(S3.mul[S3.mul[x][S3.inv[y]]][z]) ==
                  (sign_S3(x) ^ sign_S3(y) ^ sign_S3(z))
                  for x in range(S3.n) for y in range(S3.n) for z in range(S3.n))
    assert ok_sign
    good_bool = []
    for i, t in enumerate(BOOL_MAL):
        ok = True
        for a in range(2):
            for b in range(2):
                for c in range(2):
                    # find preimages? sign is surjective; all 8 triples occur
                    vals = [sign_S3(S3.mul[S3.mul[x][S3.inv[y]]][z])
                            for x in range(S3.n) for y in range(S3.n) for z in range(S3.n)
                            if sign_S3(x) == a and sign_S3(y) == b and sign_S3(z) == c]
                    assert vals
                    if any(v != t[a * 4 + b * 2 + c] for v in vals):
                        ok = False
                        break
                if not ok: break
            if not ok: break
        if ok:
            good_bool.append(i)
    say(f"  graph of sign: S3 -> Z2, compatibility with m_S3 and Boolean Maltsev ops: {len(good_bool)} {good_bool}")
    assert good_bool == [XOR_OP_ID]

    # Z4 -> Z2 parity
    z4_elems = Z4.elems
    # maps labels 0..3 -> parity; m_Z4 standard on labels = z4_base table
    good_z4par = []
    for i, t in enumerate(BOOL_MAL):
        ok = True
        for x in range(4):
            for y in range(4):
                for z in range(4):
                    out = z4_base[x * 16 + y * 4 + z]
                    if t[(x % 2) * 4 + (y % 2) * 2 + (z % 2)] != (out % 2):
                        ok = False
                        break
                if not ok: break
            if not ok: break
        if ok:
            good_z4par.append(i)
    say(f"  graph of parity: Z4 -> Z2, compatibility with standard Z4 heap and Boolean ops: {len(good_z4par)} {good_z4par}")
    assert good_z4par == [XOR_OP_ID]

    # A4 -> Z3 quotient by V4
    # identify V4 in A4: identity plus the three double transpositions
    def is_double_transposition(p):
        return perm_parity(p) == 0 and p != (0, 1, 2, 3) and perm_mul(p, p) == (0, 1, 2, 3)
    V4_elems = [p for p in A4.elems if p == (0, 1, 2, 3) or is_double_transposition(p)]
    assert len(V4_elems) == 4
    c3 = (1, 2, 0, 3)  # (0 1 2)
    assert c3 in A4.idx
    # left cosets c3^k * V4 give quotient classes; verify partition and homomorphism
    cidx = A4.idx
    qmap = {}
    for k in range(3):
        ck = (0, 1, 2, 3)
        for _ in range(k):
            ck = perm_mul(c3, ck)
        for v in V4_elems:
            h = perm_mul(ck, v)
            assert h in cidx
            qmap[cidx[h]] = k
    assert len(qmap) == 12
    ok_q = all(qmap[A4.mul[A4.mul[x][A4.inv[y]]][z]] == (qmap[x] - qmap[y] + qmap[z]) % 3
               for x in range(12) for y in range(12) for z in range(12))
    assert ok_q
    req3 = tuple((u - v + w) % 3 for u in range(3) for v in range(3) for w in range(3))
    # count compatible ops among ALL 531441 Z3 Maltsev ops (need T3)
    T3 = build_maltsev3()
    ncompat = int(np.all(T3 == np.array(req3, dtype=np.uint8), axis=1).sum())
    say(f"  graph of quotient A4 -> A4/V4 ~= Z3, compatible Z3 Maltsev ops among all 531441: {ncompat}")
    assert ncompat == 1 and req3 == tuple((x - y + z) % 3 for x in range(3) for y in range(3) for z in range(3))
    say("  => quotient couplings exist exactly as group homomorphisms (abelian quotients);")
    say("     they transport addition on the quotient, not multiplication.")
    say()
    say("4E. Multi-sorted separate sorts for Z4 addition and Z4 multiplication:")
    say("  R_mul4 alone has 0 Maltsev ops on the 4-element Z4 sort among ALL 4^64 ops")
    say("  (commutative-monoid homomorphism theorem); hence separate sorts cannot help.")


# ===========================================================================
# Sections 5 & 6: groups, cosets, controls, Goursat
# ===========================================================================

def random_subgroup(G, rng, ngens=2):
    gens = [rng.randrange(G.n) for _ in range(ngens)]
    return gens_closure(gens, G)


def section5_groups():
    section("SECTION 5. GROUP / COSET MODEL: POSITIVE AND NEGATIVE CONTROLS")
    say("Groups: Z2, Z3, Z4, V4, Z6, S3, A4, S3xZ2.  For each group G, relations R subset G^t")
    say("are tested with (i) exact coset test: translate R by first tuple, test subgroup in G^t;")
    say("(ii) brute closure under coordinatewise m(x,y,z)=x y^{-1} z.  Theorem 1 asserts (i)==(ii).")
    say()
    say(f"{'group':8s} {'ord':>3s} {'abel':>4s}  #coset/#rel  coset relations | non-coset relations")
    equiv_ok = True
    total_rows = 0
    for G in ALL_GROUPS:
        suite = group_relation_suite(G)
        cos_names = []
        non_names = []
        for name, R in suite:
            is_c, ksize = coset_check(R, G)
            # brute closure only where feasible (all except the largest nonabelian graphs)
            brute = None
            if len(R) <= 40 or not is_c:
                brute = preserved_group_m(R, G)
                if brute != is_c:
                    equiv_ok = False
                total_rows += 1
            if is_c:
                cos_names.append(name)
            else:
                non_names.append(name)
        say(f"{G.name:8s} {G.n:3d} {str(G.is_abelian()):>4s}  {len(cos_names):2d}/{len(suite):2d}      "
            f"{', '.join(x.split('(')[0] for x in cos_names)} | {', '.join(x.split('(')[0] for x in non_names)}")
    say()
    say(f"Theorem-1 equivalence (coset test == brute closure under m) on {total_rows} tested relations: {equiv_ok}")
    assert equiv_ok
    say("Expected pattern: in ABELIAN groups every graph relation is a coset (prod, inv, square,")
    say("conj, comm, aut, copy, fanout, pin).  In NONABELIAN groups prod, inv, square, conj, comm")
    say("are NOT cosets; only copy, fanout, pins and automorphism graphs are cosets.")
    say("In particular R_prod={(x,y,xy)} is a coset iff the group is abelian, and it is preserved")
    say("by the group Maltsev op iff G is abelian (Hom(G^3,G) commuting-image argument).")

    say()
    say("5A. Random subgroup/coset positive controls (deterministic seeds), G^2 relations (arity 2):")
    total_pos = total_pos_pass = 0
    pos_by_group = []
    for gi, G in enumerate(ALL_GROUPS):
        rng = random.Random(1000 + gi)
        G2 = direct_product(G, G, G.name + "^2")
        n = G.n
        trials = 10
        passed = 0
        brute_checked = 0
        for _ in range(trials):
            K = random_subgroup(G2, rng, ngens=rng.choice([1, 2, 2, 3]))
            a = rng.randrange(G2.n)
            C = frozenset(G2.mul[a][k] for k in K)
            R = all_keys_tuples(C, n)
            is_c, ksz = coset_check(R, G)
            assert is_c and ksz == len(K)
            if len(R) <= 24:
                assert preserved_group_m(R, G)
                brute_checked += 1
            passed += 1
        total_pos += trials
        total_pos_pass += passed
        pos_by_group.append((G.name, passed, trials, brute_checked))
    say("  group   passed/trials (exact coset test)  brute-closure additionally verified")
    for name, p, t, b in pos_by_group:
        say(f"  {name:8s} {p:2d}/{t:2d}                                {b:2d}")
    assert total_pos == total_pos_pass
    say(f"  TOTAL positive coset controls: {total_pos_pass}/{total_pos} PASS")

    say()
    say("5B. Random relation negative controls (uniform random subsets of G^2, arity 2):")
    total_neg = 0
    accidental_coset = 0
    accidental_pres = 0
    neg_lines = []
    for gi, G in enumerate(ALL_GROUPS):
        rng = random.Random(2000 + gi)
        n = G.n
        if n <= 2:
            # In Z2^2 every 2-element subset is a coset of an order-2 subgroup and the
            # 4-element set is the whole group; size 3 is the only nontrivial size.
            sizes = [3]
        elif n <= 3:
            sizes = [3, 4, 5, 6]
        else:
            sizes = [4, 5, 6, 8, 10]
        trials = 12
        c_count = 0
        p_count = 0
        for ti in range(trials):
            sz = sizes[ti % len(sizes)]
            vals = rng.sample(range(n * n), sz)
            R = [(z // n, z % n) for z in sorted(vals)]
            is_c, _ = coset_check(R, G)
            brute = preserved_group_m(R, G)
            # Theorem 1 must hold for random relations too (both exact)
            assert is_c == brute, (G.name, R, is_c, brute)
            if is_c:
                c_count += 1
            if brute:
                p_count += 1
        total_neg += trials
        accidental_coset += c_count
        accidental_pres += p_count
        neg_lines.append((G.name, trials, c_count, p_count))
    say("  group   trials  accidental cosets  accidental preserved-by-m")
    for name, t, c, p in neg_lines:
        say(f"  {name:8s} {t:5d}  {c:16d}  {p:26d}")
    say(f"  TOTAL random relations: {total_neg}; accidental cosets: {accidental_coset}; "
        f"accidental preserved: {accidental_pres}")
    say(f"  Theorem-1 equivalence (coset test == brute preservation) held on all {total_neg} random relations.")
    say("  Z2 note: in Z2^2 all 2-element subsets are cosets of order-2 subgroups and the")
    say("  4-element set is the whole group; size 3 (the only nontrivial size) was sampled.")
    say("  Any accidental positives are finite-size coset coincidences, not arithmetic structure.")

    say()
    say("5C. Affine Boolean positive control (all XOR-affine relations):")
    # all subsets of F2^3 closed under ternary XOR
    tuples3 = list(itertools.product([0, 1], repeat=3))
    closed_subsets = 0
    nonempty_closed = 0
    for mask in range(1 << 8):
        R = [tuples3[i] for i in range(8) if (mask >> i) & 1]
        if any(v not in R for v in [tuple(a ^ b ^ c for a, b, c in zip(x, y, z))
                                    for x in R for y in R for z in R]):
            continue
        closed_subsets += 1
        if R:
            nonempty_closed += 1
    # count affine cosets in F2^3 directly: subspaces and their cosets
    def affine_cosets(t):
        vecs = list(itertools.product([0, 1], repeat=t))
        subs = set()
        # generate all subspaces by closure of generating sets
        for r in range(t + 1):
            for gens in itertools.combinations(vecs, r):
                S = {tuple([0] * t)}
                changed = True
                while changed:
                    changed = False
                    for a in list(S):
                        for b in gens:
                            c = tuple(x ^ y for x, y in zip(a, b))
                            if c not in S:
                                S.add(c)
                                changed = True
                subs.add(frozenset(S))
        cosets = set()
        for S in subs:
            for v in vecs:
                cosets.add(frozenset(tuple(x ^ y for x, y in zip(v, s)) for s in S))
        return cosets, subs
    cos3, sub3 = affine_cosets(3)
    cos4, sub4 = affine_cosets(4)
    say(f"  F2^3: all {1<<8} subsets; XOR-closed subsets = {closed_subsets} (including empty); nonempty = {nonempty_closed}")
    say(f"        affine cosets of subspaces of F2^3 = {len(cos3)} nonempty; +1 empty = {len(cos3)+1}")
    assert closed_subsets == len(cos3) + 1 == nonempty_closed + 1
    say(f"  F2^4: affine cosets of subspaces = {len(cos4)}; all preserved by XOR:")
    all_pres = all(preserves_n(XOR_OP, [tuple(t) for t in C], 2) for C in cos4)
    say(f"        all preserved by ternary XOR: {all_pres}")
    assert all_pres
    say("  (For t=3 exactly the 51 nonempty affine cosets + empty are XOR-closed: converse verified.)")


def section6_nonabelian():
    section("SECTION 6. NONABELIAN GROUPS S3, A4: COSETS, GOURSAT, RANDOM CONTROLS")
    for G, expected_sub, expected_K in [(S3, 6, 60), (A4, 10, 216)]:
        t0 = time.perf_counter()
        subs, data, Kdict, raw = goursat_subgroups(G)
        say()
        say(f"Group {G.name} (order {G.n}, abelian={G.is_abelian()}):")
        say(f"  subgroups of {G.name}: {len(subs)} (expected {expected_sub}); (H,N) normal pairs: {len(data)}")
        say(f"  Goursat raw constructions: {raw}; distinct subgroups K <= {G.name}^2: {len(Kdict)} (expected {expected_K})")
        assert len(subs) == expected_sub and len(Kdict) == expected_K and raw == len(Kdict)
        # verify every K is a subgroup of GxG
        assert all(check_pair_subgroup(K, G) for K in Kdict)
        # classification
        prod = 0
        non = 0
        ctable = Counter()
        coset_total = 0
        coset_nonprod = 0
        for K, (H1, N1, H2, N2, Q, phi) in Kdict.items():
            coset_total += (G.n * G.n) // len(K)
            if len(N1) == len(H1) and len(N2) == len(H2):
                prod += 1
            else:
                non += 1
                coset_nonprod += (G.n * G.n) // len(K)
                abel = all(Q.mul[a][b] == Q.mul[b][a] for a in range(Q.n) for b in range(Q.n))
                qtype = f"{'abelian' if abel else 'nonabelian'} quotient order {Q.n}"
                ctable[(len(K), len(H1), len(H2), qtype)] += 1
        say(f"  product subgroups H1 x H2: {prod}; non-product (coupled) subgroups: {non}")
        say("  coupled subgroups by (|K|, |proj1|, |proj2|, quotient type): count")
        for key in sorted(ctable):
            say(f"    {key}: {ctable[key]}")
        say(f"  total left cosets aK in {G.name}^2: {coset_total} "
            f"(product-subgroup cosets {coset_total-coset_nonprod}, coupled-subgroup cosets {coset_nonprod})")
        # verify all cosets closed under group m for S3; sample for A4
        cosets = []
        for K in Kdict:
            cs = cosets_pair(K, G)
            assert len(cs) == (G.n * G.n) // len(K)
            assert all(len(C) == len(K) for C in cs)
            cosets.extend(cs)
        say(f"  enumerated cosets: {len(cosets)} (equals sum of indices {coset_total}); "
            f"coset sizes seen: {sorted(set(len(c) for c in cosets))}")
        assert len(cosets) == coset_total
        if G is S3:
            ok_all = all(coset_closed_pair(C, G) for C in cosets)
            say(f"  brute triple-closure under x y^-1 z of ALL {len(cosets)} cosets in S3^2: {ok_all}")
            assert ok_all
        else:
            sample = cosets[::max(1, len(cosets) // 60)][:60]
            ok_sample = all(coset_closed_pair(C, G) for C in sample)
            say(f"  brute triple-closure under x y^-1 z of deterministic sample {len(sample)}/{len(cosets)} cosets "
                f"in A4^2: {ok_sample}")
            assert ok_sample
            say("  (all 216 subgroups verified as subgroups; Theorem 1 gives closure of every coset)")
        # free group automorphism check: inner automorphisms map subgroup set to itself
        # build map of pair-index under conjugation by g in G
        inner_ok = True
        for g in range(G.n):
            ig = G.inv[g]
            conj_map = [G.mul[G.mul[g][x]][ig] for x in range(G.n)]
            # image of each K is a subgroup; check set equality with Kdict
            image_set = set()
            for K in Kdict:
                img = frozenset(conj_map[x // G.n] * G.n + conj_map[x % G.n] for x in K)
                image_set.add(img)
            if image_set != set(Kdict.keys()):
                inner_ok = False
        say(f"  all {G.n} inner automorphisms permute the {len(Kdict)} subgroups of {G.name}^2: {inner_ok}"
            f" (coset count {coset_total} invariant)")
        assert inner_ok
    # cross-check S3^2 Goursat count against brute BFS subgroup enumeration
    S3sq = direct_product(S3, S3, "S3^2")
    bfs = subgroups_small(S3sq)
    say()
    say(f"S3^2 BFS subgroup enumeration: {len(bfs)} subgroups (Goursat gave 60; match={len(bfs)==60})")
    assert len(bfs) == 60
    say("No exhaustive BFS performed for A4^2 (order 144); Goursat count 216 is exact and every K verified subgroup.")
    say()
    say("Structural reading of Goursat:")
    say("  S3 couplings: quotient order 2 (abelian, 16 subgroups), order 3 (abelian, 2),")
    say("                order 6 nonabelian = graphs of automorphisms of S3 (6 inner); product 36.")
    say("  A4 couplings: quotient orders 2,3,4 (all abelian: 36+50+6 = 92), plus 24 graphs of")
    say("                automorphisms of A4 (twisted diagonal), product 100.")
    say("  So nonabelian coset constraints over S3/A4 couple coordinates only through abelian")
    say("  quotients (Z2/Z3/V4) or through automorphism-twisted equality; no nonlinear arithmetic")
    say("  is expressible, and the multiplication graph itself is not a coset.")


def section7_relabel():
    section("SECTION 7. RELABELING / GENERATOR / ENCODING INVARIANCE")
    say("7A. Domain relabeling (conjugating relations by a permutation phi).")
    say("    Every bijection transports solutions and polymorphisms exactly; counts must be invariant.")
    # n=2
    ops2 = all_ops2()
    for phi in itertools.permutations(range(2)):
        inv = [0] * 2
        for i, p in enumerate(phi):
            inv[p] = i
        def relabel(R, phi, inv):
            return rel_sorted([tuple(phi[v] for v in t) for t in R])
        R_x = relabel(R_XOR2, phi, inv)
        R_a = relabel(R_AND2, phi, inv)
        cx = sum(1 for t in BOOL_MAL if preserves_n(t, R_x, 2))
        ca = sum(1 for t in BOOL_MAL if preserves_n(t, R_a, 2))
        assert (cx, ca) == (1, 0)
    say("  {0,1}, 2 permutations: #Maltsev preserving relabeled XOR/AND = 1/0 for every permutation. PASS")
    # n=3
    T3 = build_maltsev3()
    perms3 = list(itertools.permutations(range(3)))
    add3 = rel_add3()
    mul3 = rel_mul3()
    std3 = tuple((x - y + z) % 3 for x in range(3) for y in range(3) for z in range(3))
    add_counts = []
    mul_counts = []
    for pi, phi in enumerate(perms3):
        inv = [0] * 3
        for i, p in enumerate(phi):
            inv[p] = i
        def relabel(R):
            return rel_sorted([tuple(phi[v] for v in t) for t in R])
        Ra = relabel(add3)
        Rm = relabel(mul3)
        ca, tabs = count_preserving3(T3, Ra, seed=300 + pi, want_tables=True)
        cm, _ = count_preserving3(T3, Rm, seed=400 + pi)
        add_counts.append(ca)
        mul_counts.append(cm)
        # transported unique survivor should be phi o std o (phi^-1)^3 = std (S3=AGL(1,3))
        if tabs:
            assert tabs[0] == std3
    say(f"  Z3, all 6 permutations: relabeled R_add3 survivor counts = {add_counts} (all 1)")
    say(f"  Z3, all 6 permutations: relabeled R_mul3 survivor counts = {mul_counts} (all 0)")
    assert set(add_counts) == {1} and set(mul_counts) == {0}
    # generator replacement in Z3: x -> 2x is automorphism, leaves relations invariant
    perm_gen3 = (0, 2, 1)
    def relabel_phi(R, phi):
        return rel_sorted([tuple(phi[v] for v in t) for t in R])
    assert relabel_phi(add3, perm_gen3) == add3
    assert relabel_phi(mul3, perm_gen3) != mul3
    say("  Z3 generator replacement x->2x (unit) fixes R_add3 as a set; R_mul3 is scaled to")
    say("  {(u,v,2uv)} (not invariant as a set) and still has 0 survivors (counts above). PASS")
    # n=4: relabel add4/mul4, count big family survivors
    perms4 = list(itertools.permutations(range(4)))
    z4_base = tab4(lambda x, y, z: (x - y + z) % 4)
    lifts = sorted({lift_bool_op(t) for t in BOOL_MAL})
    rel_lifts = sorted({conjugate4(t, phi) for t in lifts for phi in perms4})
    v4_base7 = tab4(lambda x, y, z: x ^ y ^ z)
    group_ops7 = sorted({conjugate4(t, phi) for t in (z4_base, v4_base7) for phi in perms4})
    big = sorted(set(group_ops7) | set(rel_lifts))
    assert len(big) == 19
    R_add4 = rel_sorted([(x, y, (x + y) % 4) for x in range(4) for y in range(4)])
    R_mul4 = rel_sorted([(x, y, (x * y) % 4) for x in range(4) for y in range(4)])
    add_big_counts = []
    mul_big_counts = []
    for phi in perms4:
        inv = [0] * 4
        for i, p in enumerate(phi):
            inv[p] = i
        Ra = relabel_phi(R_add4, phi)
        Rm = relabel_phi(R_mul4, phi)
        ca = sum(1 for t in big if preserves_n(t, Ra, 4))
        cm = sum(1 for t in big if preserves_n(t, Rm, 4))
        add_big_counts.append(ca)
        mul_big_counts.append(cm)
        surv = [t for t in big if preserves_n(t, Ra, 4)]
        assert surv == [conjugate4(z4_base, phi)]
    say(f"  size 4, all 24 permutations: R_add4 survivors in BIG(19) = {set(add_big_counts)} (all 1, transported Z4 op)")
    say(f"  size 4, all 24 permutations: R_mul4 survivors in BIG(19) = {set(mul_big_counts)} (all 0)")
    assert set(add_big_counts) == {1} and set(mul_big_counts) == {0}
    # Z4 generator replacement x->3x
    phi3 = (0, 3, 2, 1)
    assert relabel_phi(R_add4, phi3) == R_add4
    assert relabel_phi(R_mul4, phi3) != R_mul4
    say("  Z4 generator replacement x->3x fixes R_add4 as a set; R_mul4 maps to {(u,v,3uv)}")
    say("  (output scaled by the unit 3; not invariant) and still has 0 survivors (above). PASS")
    # n=3 encoding change: permutation of labels just transports the unique survivor
    say("  Relabeling/encoding changes transport the unique addition survivor; they never")
    say("  create a second survivor or make multiplication survive.")


# ===========================================================================
# Main
# ===========================================================================

def main():
    say("=" * 100)
    say("NONABELIAN COSET / MALTSEV CONSTRAINT TOY (Priority 5)")
    say("Exact deterministic enumeration on tiny domains; no O(n^(1/3)) or ECDLP claim.")
    say("Command: python nonabelian_coset_toy.py")
    say("=" * 100)

    section1_n2()
    section2_n3()
    section3_n4()
    section4_multisorted()
    section5_groups()
    section6_nonabelian()
    section7_relabel()

    section("SECTION 8. COST ACCOUNTING, DOMAIN-SIZE OBSTRUCTION, STOPPING CHECKLIST")
    say("Model: T_total = C_encode + C_discover + P(N,D,L), with N variables, domain/alphabet")
    say("size D, total explicit relation length L (tuples times arity).")
    say()
    say("Measured toy domains and exhaustive work actually performed in this run:")
    say("  D=2 : all 256 ternary ops (4 Maltsev); all 27 pin patterns x {XOR,AND}; bit-level")
    say("        relations up to arity 8; 4^8=65536 per-wire sort assignments; group Z2.")
    say("  D=3 : all 531441 Maltsev ops; 23 relation/pin tests; group Z3.")
    say("  D=4 : 19 structured ops + 64 Z4-linear + 4096 V4-linear maps; 24 relabelings;")
    say("        dimension-2 compatibilities 16*19*24=7296; group Z4, V4 (as sorts).")
    say("  D=6 : group Z6, S3, S3^2: 60 subgroups, 584 cosets (all brute-verified closed).")
    say("  D=12: group A4, S3xZ2; A4^2: 216 subgroups, 6196 cosets (60 brute-sampled).")
    say("  A4^3 (1728 elements) was not subgroup-enumerated; only specific arity-3 relations")
    say("  on A4 (at most 144 tuples each) were tested in the Section 5/6 relation table.")
    say()
    say("Actual preservation/solver work in the toy: exact table/relation checks; no SAT oracle,")
    say("no sampling in any reported 'all ops' count; deterministic seeds only.")
    say()
    say("Minimal addition + multiplication/fanout/pin combinations (same-sort or per-wire sorts):")
    say("  XOR + AND ({0,1}):                    0 common nontrivial ops (of 256 or of 4 Maltsev)")
    say("  add3 + mul3 (Z3):                     0 (mul3 alone has 0 of 531441)")
    say("  add4 + mul4 (Z4):                     0 (mul4 alone has 0 among all 4^64; add4 unique)")
    say("  addV4 + mulF4 / bitAND (2-bit):       0 (multiplication monoid theorem; F4/Z4/AND)")
    say("  half-adder / 2-bit add / 2-bit mul:   0 Boolean Maltsev ops; 0 per-wire assignments")
    say("  copy/fanout/pins alone:               preserved by all Maltsev ops (no constraint)")
    say("  pinned AND: unpinned (4 tuples) and z=0 (3-tuple zero-divisor pattern): 0 ops;")
    say("              every other nonempty pattern (one input pinned, output=1, or two coords")
    say("              pinned) has 1 or 2 tuples and is preserved by all 4.")
    say("  pinned XOR: any single coordinate pinned to 0 (FF0/F0F/0FF) gives a copy (all 4);")
    say("              pinned to 1 (FF1/F1F/1FF) gives anti-copy preserved only by ops [1,2]")
    say("              (XOR and one non-heap op); all 2-coordinate pins give singletons (all 4).")
    say()
    say("Target arithmetic scale: n ~ p = 2^b, budget T <= 2^{b/3+o(b)} (Codex Sec.3).")
    say("  * Domain D=Theta(p) materialised as a table, list of group elements, or explicit")
    say("    permutation degree costs at least Omega(p)=Omega(2^b) storage/time, far above 2^{b/3}.")
    say("    The toy's exact-enumeration solver has cost polynomial in D and is therefore NOT")
    say("    a compact solver at target size; materialising D=Theta(p) is disallowed.")
    say("  * Permutation groups: generators of degree d, sifting/stabilizer-chain operations cost")
    say("    polynomial in d (and in generator count); e.g. standard Schreier-Sims is polynomial")
    say("    in d, sifting costs polynomial in d per membership query.  A prime-order subgroup")
    say("    Z_p embedded faithfully in S_d requires an element of order p, whose orbits have")
    say("    size 1 or p, hence d >= p.  So any faithful permutation representation containing")
    say("    the order-p cyclic subgroup has degree Theta(p); an abstract group of small degree")
    say("    d=O(polylog p) has exponent exp(O(sqrt(d log d))) = p^{o(1)} and cannot contain an")
    say("    element (or cyclic quotient) of prime order p.  Either way, no compact representation")
    say("    with affordable membership/solver cost is available for the order-p arithmetic sort.")
    say("  * If the group is cyclic (including every tested abelian addition survivor Z2,Z3,Z4,V4),")
    say("    the surviving constraint language is ordinary abelian/cyclic group addition in disguise.")
    say("    If the group is nonabelian S3/A4/S3xZ2, the only coset couplings found by exhaustive")
    say("    Goursat enumeration factor through abelian quotients (Z2, Z3, V4) or automorphism-")
    say("    twisted equality; the multiplication graph is not even a coset.")
    say()
    say("Stopping checklist:")
    say("  [x] Every candidate operation becomes trivial or fails preservation:")
    say("      - D=2: AND has 0 of 4 Maltsev preservers; XOR has 1; intersection 0.")
    say("      - D=3: add3 has 1 (Z3 op), mul3 has 0; intersection 0.")
    say("      - D=4: add4/addV4 each have 1 unique preserver; mul4/mulF4/bitand/zero relations 0.")
    say("      - Bit-level half-adder, 2-bit adder, 2-bit multiplier: 0 Boolean Maltsev preservers")
    say("        and 0 independent per-wire sort assignments.")
    say("      - Multi-sorted quotient graphs preserve only abelian quotient addition.")
    say("  [x] Extension domains / field-size tables would be required for a full arithmetic")
    say("      multiplication relation: its graph has no Maltsev polymorphism on ANY finite")
    say("      commutative monoid with a non-invertible element (includes Z_m, F_q, Boolean AND).")
    say("  [x] No executable compact solver exists that avoids D=Theta(p) materialisation;")
    say("      exact coset membership/subgroup algorithms need degree/domain Theta(p).")
    say("  [x] Ordinary cyclic addition in disguise: all positive arithmetic survivors are")
    say("      abelian group operations; nonabelian couplings reduce to abelian quotients or")
    say("      automorphism-twisted copies.")
    say()
    say("Verdict: STOP for the tested nonabelian coset / Maltsev representation programme.")
    say("  No single common nontrivial Maltsev operation survives addition + multiplication/fanout")
    say("  (multiplication fails already alone); pins either trivialise gates to copy/singleton")
    say("  or leave the same obstruction.  No O(n^(1/3)) or ECDLP claim is made.")
    say()
    elapsed = time.perf_counter() - START_TIME
    say(f"Runtime: {elapsed:.2f}s (python {sys.version.split()[0]}, numpy {np.__version__})")
    say(f"Output lines: {len(OUT) + 2}")
    say("END OF OUTPUT")


if __name__ == "__main__":
    main()
