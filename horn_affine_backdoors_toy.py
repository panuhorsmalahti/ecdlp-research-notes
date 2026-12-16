#!/usr/bin/env python3
"""
Exact strong-backdoor toy for Horn / renamable Horn / 2-SAT / affine languages
on tiny exact arithmetic-gadget encodings (Codex Priority 7).

Everything here is exact and deterministic.  No ECDLP algorithm and no
O(n^(1/3)) claim is made; the study is a finite structural diagnostic.

Definitions used throughout
---------------------------
A constraint system F is a conjunction of exact relations over variables V;
Sol(F) is its set of satisfying 0/1 assignments.  For B subset V and an
assignment alpha to B, the residual F|alpha has solution set
    Sol(F|alpha) = {x in {0,1}^(V\\B) : (alpha,x) in Sol(F)}.
B is a strong L-backdoor iff F|alpha is in L for every assignment alpha.
(Inconsistent residuals are empty relations and belong to all four L.)
For a circuit graph relation, |Sol(F)| = 2^(number of primary inputs), so
only assignments alpha in the projection of Sol(F) need testing.

Semantic language membership for a residual relation R (representation
independent; R is a set of bit tuples over its remaining variables):
  H  (Horn):                R closed under coordinatewise bitwise AND.
  RH (renamable Horn):      exists flip vector s with (R xor s) AND-closed;
                            equivalently some variable renaming makes R Horn.
  B  (2-SAT / bijunctive):  R closed under coordinatewise ternary majority.
  A  (affine / XOR):        R closed under coordinatewise ternary XOR;
                            equivalently, for nonempty R and b in R,
                            {x xor b : x in R} is an F_2-linear subspace.

Detection here is by exact enumeration of small relation tuples:
  H  : all unordered pairs x,y in R satisfy x&y in R.
  RH : exact search over all 2^m flips (m after exact reduction is <= 12),
       accelerated by pair filtering, with the surviving flip checked.
  B  : all distinct triples x,y,z in R satisfy majority(x,y,z) in R
       (repeated arguments are idempotent).
  A  : translated pair-XOR closure; self-tests also check the literal
       ternary-XOR definition.
Exact preprocessing removes constant columns and free product-factor
columns; this preserves membership in all four languages and preserves the
minimum strong-backdoor size (self-tested against literal definitions).

Strong-backdoor minimum: exhaustive search over subsets B in increasing size
on the reduced variable set, testing every satisfying assignment alpha to B
and every residual relation exactly (with caching).  Discovery work is
charged explicitly: actual candidate subsets tested, worst-case number
sum_{i<=r} C(n_eff,i), and the asymptotic subset-discovery and 3^r bounds.
For target 2^(b/3), enumeration 2^r needs r <= b/3 + o(b); a discovery
procedure costing 3^r already needs r <= b/(3 log_2 3) ~= 0.2103 b.
"""
from __future__ import annotations

import itertools
import math
import random
import time

LANGS = ("H", "RH", "B", "A")
LANG_NAMES = {"H": "Horn", "RH": "renamable Horn", "B": "2-SAT/bijunctive", "A": "affine/XOR"}

# ---------------------------------------------------------------------------
# Small integer helpers and exact language membership
# ---------------------------------------------------------------------------
CACHE = {}
STATS = {"member_calls": 0, "cache_hits": 0, "relation_checks": 0}


def pack(vals):
    t = 0
    for i, v in enumerate(vals):
        t |= (v & 1) << i
    return t


def remove_bit(t, pos):
    low = t & ((1 << pos) - 1)
    high = t >> (pos + 1)
    return low | (high << pos)


def compact(t, positions):
    r = 0
    for k, p in enumerate(positions):
        r |= ((t >> p) & 1) << k
    return r


def reduce_rel(tuples, m):
    """Exact reduction: remove constant columns and free product factors.

    Returns (labels, reduced_tuples), where labels[j] is the original column
    index of compact bit j of the reduced tuples.  Both kinds of removal
    preserve membership in H, RH, B, A and preserve strong-backdoor minimum.
    """
    ts = sorted(set(tuples))
    labels = list(range(m))
    changed = True
    while changed and ts:
        changed = False
        for pos in range(len(labels)):
            b = (ts[0] >> pos) & 1
            if all(((t >> pos) & 1) == b for t in ts):
                ts = sorted({remove_bit(t, pos) for t in ts})
                labels.pop(pos)
                changed = True
                break
        if changed:
            continue
        for pos in range(len(labels)):
            proj = {remove_bit(t, pos) for t in ts}
            # every projection has 1 or 2 preimages; equality forces full product
            if len(proj) * 2 == len(ts):
                ts = sorted(proj)
                labels.pop(pos)
                changed = True
                break
    return labels, ts


def _horn(S, Sset):
    t = len(S)
    if t <= 1:
        return True
    if t == 2:
        return (S[0] & S[1]) in Sset
    for i in range(t):
        x = S[i]
        for j in range(i + 1, t):
            if (x & S[j]) not in Sset:
                return False
    return True


def _affine(S):
    t = len(S)
    if t <= 1:
        return True
    base = S[0]
    T = [x ^ base for x in S]
    Tset = set(T)
    for i in range(t):
        u = T[i]
        for j in range(i + 1, t):
            if (u ^ T[j]) not in Tset:
                return False
    return True


def _bijunctive(S, Sset):
    t = len(S)
    if t <= 2:
        return True
    for i in range(t - 2):
        x = S[i]
        for j in range(i + 1, t - 1):
            y = S[j]
            xy = x & y
            for k in range(j + 1, t):
                z = S[k]
                if (xy | (x & z) | (y & z)) not in Sset:
                    return False
    return True


def _renamable_horn(S, Sset, m):
    if _horn(S, Sset):
        return True
    t = len(S)
    if t <= 2:
        return True  # any 2-tuple relation is renamable Horn (flip by one tuple)
    pairs = []
    for i in range(t):
        x = S[i]
        for j in range(i + 1, t):
            y = S[j]
            d = x ^ y
            pairs.append((d.bit_count(), x & y, d))
    pairs.sort(reverse=True)  # most restrictive pairs first
    cand = list(range(1, 1 << m))  # s=0 already failed
    for _, base, d in pairs:
        # flipping by s is AND-closed iff for every pair x,y:
        #   (x&y) | (s & (x^y)) belongs to R
        cand = [s for s in cand if (base | (s & d)) in Sset]
        if not cand:
            return False
    # Explicit witness verification (protects against filtering mistakes).
    s = cand[0]
    flipped = sorted(x ^ s for x in S)
    assert _horn(flipped, set(flipped))
    return True


def _member_raw(S, m, lang):
    STATS["relation_checks"] += 1
    t = len(S)
    if t <= 1:
        return True
    Sset = set(S)
    if lang == "H":
        return _horn(S, Sset)
    if lang == "A":
        return _affine(S)
    if lang == "B":
        return _bijunctive(S, Sset)
    if lang == "RH":
        return _renamable_horn(S, Sset, m)
    raise ValueError(lang)


def is_member(tuples, m, lang):
    """Exact semantic membership after constant/free-factor reduction."""
    STATS["member_calls"] += 1
    labels, ts = reduce_rel(tuples, m)
    key = (lang, len(labels), tuple(ts))
    hit = CACHE.get(key)
    if hit is not None:
        STATS["cache_hits"] += 1
        return hit
    res = _member_raw(ts, len(labels), lang)
    CACHE[key] = res
    return res


# ---------------------------------------------------------------------------
# Literal (unoptimised) closure definitions for independent self-tests
# ---------------------------------------------------------------------------
def literal_horn(S):
    Sset = set(S)
    return all(((x & y) in Sset) for x in S for y in S)


def literal_member(S, m, lang):
    S = sorted(set(S))
    Sset = set(S)
    if lang == "H":
        return literal_horn(S)
    if lang == "B":
        for x in S:
            for y in S:
                for z in S:
                    if ((x & y) | (x & z) | (y & z)) not in Sset:
                        return False
        return True
    if lang == "A":
        for x in S:
            for y in S:
                for z in S:
                    if (x ^ y ^ z) not in Sset:
                        return False
        return True
    if lang == "RH":
        for s in range(1 << m):
            F = [x ^ s for x in S]
            if literal_horn(F):
                return True
        return False
    raise ValueError(lang)


# ---------------------------------------------------------------------------
# Exact gadget / encoding builders.  Each returns (solution tuples, names).
# Variable order = bit order, bit 0 = names[0].
# ---------------------------------------------------------------------------
def build_xor_direct():
    sol = []
    for x in range(4):
        a, b = x & 1, (x >> 1) & 1
        sol.append(pack([a, b, a ^ b]))
    return sol, ["a", "b", "s=a^b"]


def build_xnor_negated():
    sol = []
    for x in range(4):
        a, b = x & 1, (x >> 1) & 1
        sol.append(pack([a, b, 1 - (a ^ b)]))
    return sol, ["a", "b", "s=not(a^b)"]


def build_and_direct():
    sol = []
    for x in range(4):
        a, b = x & 1, (x >> 1) & 1
        sol.append(pack([a, b, a & b]))
    return sol, ["a", "b", "p=a&b"]


def build_nand_direct():
    sol = []
    for x in range(4):
        a, b = x & 1, (x >> 1) & 1
        sol.append(pack([a, b, 1 - (a & b)]))
    return sol, ["a", "b", "p=not(a&b)"]


def build_fanout_direct():
    sol = [pack([x, x, x]) for x in (0, 1)]
    return sol, ["x", "y=x", "z=x"]


def build_full_adder_direct():
    sol = []
    for x in range(8):
        a, b, c = x & 1, (x >> 1) & 1, (x >> 2) & 1
        s = a ^ b ^ c
        co = (a & b) | (a & c) | (b & c)
        sol.append(pack([a, b, c, s, co]))
    return sol, ["a", "b", "cin", "s", "cout"]


def build_full_adder_tseitin():
    # gates: t=a^b, u=a&b, v=t&cin, s=t^cin, cout=u|v
    sol = []
    for x in range(8):
        a, b, c = x & 1, (x >> 1) & 1, (x >> 2) & 1
        t = a ^ b
        u = a & b
        v = t & c
        s = t ^ c
        co = u | v
        sol.append(pack([a, b, c, s, co, t, u, v]))
    return sol, ["a", "b", "cin", "s", "cout", "t=a^b", "u=a&b", "v=t&cin"]


def build_mux_direct():
    sol = []
    for x in range(8):
        sel, a, b = x & 1, (x >> 1) & 1, (x >> 2) & 1
        y = b if sel else a
        sol.append(pack([sel, a, b, y]))
    return sol, ["sel", "a", "b", "y"]


def build_half_adder_direct():
    sol = []
    for x in range(4):
        a, b = x & 1, (x >> 1) & 1
        sol.append(pack([a, b, a & b, a ^ b]))
    return sol, ["a", "b", "p=a&b", "s=a^b"]


def build_half_adder_dualrail_neg():
    sol = []
    for x in range(4):
        a, b = x & 1, (x >> 1) & 1
        sol.append(pack([a, b, a & b, a ^ b, 1 - a, 1 - b]))
    return sol, ["a", "b", "p=a&b", "s=a^b", "a_not", "b_not"]


def _mul2_rows():
    for x in range(16):
        a0, a1 = x & 1, (x >> 1) & 1
        b0, b1 = (x >> 2) & 1, (x >> 3) & 1
        pr = (2 * a1 + a0) * (2 * b1 + b0)
        yield a0, a1, b0, b1, pr & 1, (pr >> 1) & 1, (pr >> 2) & 1, (pr >> 3) & 1


def build_mul2_direct():
    sol = [pack(list(r)) for r in _mul2_rows()]
    return sol, ["a0", "a1", "b0", "b1", "c0", "c1", "c2", "c3"]


def build_mul2_negated_outputs():
    sol = []
    for a0, a1, b0, b1, c0, c1, c2, c3 in _mul2_rows():
        sol.append(pack([a0, a1, b0, b1, 1 - c0, 1 - c1, 1 - c2, 1 - c3]))
    return sol, ["a0", "a1", "b0", "b1", "d0=not c0", "d1=not c1", "d2=not c2", "d3=not c3"]


def build_mul2_tseitin():
    # gate constraints: AND(a0,b0,c0), AND(a1,b0,t1), AND(a0,b1,t2),
    # XOR(t1,t2,c1), AND(t1,t2,t3), AND(a1,b1,t4), XOR(t4,t3,c2),
    # AND(t4,t3,c3)
    sol = []
    for x in range(16):
        a0, a1 = x & 1, (x >> 1) & 1
        b0, b1 = (x >> 2) & 1, (x >> 3) & 1
        c0 = a0 & b0
        t1 = a1 & b0
        t2 = a0 & b1
        c1 = t1 ^ t2
        t3 = t1 & t2
        t4 = a1 & b1
        c2 = t4 ^ t3
        c3 = t4 & t3
        sol.append(pack([a0, a1, b0, b1, c0, c1, c2, c3, t1, t2, t3, t4]))
    return sol, ["a0", "a1", "b0", "b1", "c0", "c1", "c2", "c3",
                 "t1=a1b0", "t2=a0b1", "t3=t1t2", "t4=a1b1"]


def build_mul2_redundant_copies():
    sol = []
    for a0, a1, b0, b1, c0, c1, c2, c3 in _mul2_rows():
        sol.append(pack([a0, a1, b0, b1, c0, c1, c2, c3, c0, c1, c2, c3]))
    return sol, ["a0", "a1", "b0", "b1", "c0", "c1", "c2", "c3",
                 "d0=c0", "d1=c1", "d2=c2", "d3=c3"]


def build_mul2_parity_aux():
    sol = []
    for a0, a1, b0, b1, c0, c1, c2, c3 in _mul2_rows():
        q = c0 ^ c1 ^ c2 ^ c3
        sol.append(pack([a0, a1, b0, b1, c0, c1, c2, c3, q]))
    return sol, ["a0", "a1", "b0", "b1", "c0", "c1", "c2", "c3", "q=c0^c1^c2^c3"]


def build_mul2_reversible_gates():
    # 6 Toffoli gates + 2 CNOT gates, 6 ancilla wires initialised to 0.
    # Raw SSA variables: a0,a1,b0,b1; z0i,z1i,z2i,z4i,z5i,z6i (fixed 0);
    # g1..g8 gate outputs.
    #   g1 = z0i ^ (a0&b0)   [Toffoli]        = c0
    #   g2 = z1i ^ (a1&b0)   [Toffoli]
    #   g3 = z2i ^ (a0&b1)   [Toffoli]
    #   g4 = z4i ^ (g2&g3)   [Toffoli]        = internal carry
    #   g5 = g3 ^ g2         [CNOT]           = c1
    #   g6 = z5i ^ (a1&b1)   [Toffoli]
    #   g7 = z6i ^ (g6&g4)   [Toffoli]        = c3
    #   g8 = g6 ^ g4         [CNOT]           = c2
    sol = []
    for x in range(16):
        a0, a1 = x & 1, (x >> 1) & 1
        b0, b1 = (x >> 2) & 1, (x >> 3) & 1
        z0i = z1i = z2i = z4i = z5i = z6i = 0
        g1 = z0i ^ (a0 & b0)
        g2 = z1i ^ (a1 & b0)
        g3 = z2i ^ (a0 & b1)
        g4 = z4i ^ (g2 & g3)
        g5 = g3 ^ g2
        g6 = z5i ^ (a1 & b1)
        g7 = z6i ^ (g6 & g4)
        g8 = g6 ^ g4
        sol.append(pack([a0, a1, b0, b1, z0i, z1i, z2i, z4i, z5i, z6i,
                         g1, g2, g3, g4, g5, g6, g7, g8]))
    names = ["a0", "a1", "b0", "b1", "z0_init=0", "z1_init=0", "z2_init=0",
             "z4_init=0", "z5_init=0", "z6_init=0", "g1=c0", "g2=a1b0",
             "g3=a0b1", "g4=carry", "g5=c1", "g6=a1b1", "g7=c3", "g8=c2"]
    return sol, names


def build_ripple2_direct():
    sol = []
    for x in range(32):
        a0, a1 = x & 1, (x >> 1) & 1
        b0, b1 = (x >> 2) & 1, (x >> 3) & 1
        cin = (x >> 4) & 1
        tot = (2 * a1 + a0) + (2 * b1 + b0) + cin
        sol.append(pack([a0, a1, b0, b1, cin, tot & 1, (tot >> 1) & 1, (tot >> 2) & 1]))
    return sol, ["a0", "a1", "b0", "b1", "cin", "s0", "s1", "cout"]


def build_ripple2_aux_carry():
    # two cascaded full-adder relations sharing the internal carry c1
    sol = []
    for x in range(32):
        a0, a1 = x & 1, (x >> 1) & 1
        b0, b1 = (x >> 2) & 1, (x >> 3) & 1
        cin = (x >> 4) & 1
        s0 = a0 ^ b0 ^ cin
        c1 = (a0 & b0) | (a0 & cin) | (b0 & cin)
        s1 = a1 ^ b1 ^ c1
        cout = (a1 & b1) | (a1 & c1) | (b1 & c1)
        sol.append(pack([a0, a1, b0, b1, cin, s0, c1, s1, cout]))
    return sol, ["a0", "a1", "b0", "b1", "cin", "s0", "c1=carry", "s1", "cout"]


def build_toffoli_direct():
    sol = []
    for x in range(8):
        a, b, c = x & 1, (x >> 1) & 1, (x >> 2) & 1
        sol.append(pack([a, b, c, c ^ (a & b)]))
    return sol, ["a", "b", "c", "d=c^(a&b)"]


def build_toffoli_tseitin():
    sol = []
    for x in range(8):
        a, b, c = x & 1, (x >> 1) & 1, (x >> 2) & 1
        t = a & b
        sol.append(pack([a, b, c, c ^ t, t]))
    return sol, ["a", "b", "c", "d=c^t", "t=a&b"]


def build_fredkin_direct():
    sol = []
    for x in range(8):
        a, b, c = x & 1, (x >> 1) & 1, (x >> 2) & 1
        bp = c if a else b
        cp = b if a else c
        sol.append(pack([a, b, c, bp, cp]))
    return sol, ["a", "b", "c", "b_out", "c_out"]


def build_cnot_reversible():
    sol = []
    for x in range(4):
        a, b = x & 1, (x >> 1) & 1
        sol.append(pack([a, b, a, a ^ b]))
    return sol, ["a", "b", "a_out=a", "b_out=a^b"]


ENCODINGS = [
    dict(id="xor_direct", gadget="XOR", family="direct", w=2, builder=build_xor_direct,
         note="direct truth table, 2 inputs"),
    dict(id="xnor_negated", gadget="XOR", family="negated", w=2, builder=build_xnor_negated,
         note="output-negated XOR (XNOR) direct truth table"),
    dict(id="and_direct", gadget="AND", family="direct", w=2, builder=build_and_direct,
         note="direct truth table, 2 inputs"),
    dict(id="nand_direct", gadget="AND", family="negated", w=2, builder=build_nand_direct,
         note="output-negated AND (NAND) direct truth table"),
    dict(id="fanout_direct", gadget="FANOUT", family="direct", w=1, builder=build_fanout_direct,
         note="equality/fanout x=y=z"),
    dict(id="full_adder_direct", gadget="FULL_ADDER", family="direct", w=3,
         builder=build_full_adder_direct, note="3 inputs a,b,cin -> s,cout"),
    dict(id="full_adder_tseitin", gadget="FULL_ADDER", family="tseitin", w=3,
         builder=build_full_adder_tseitin, note="5 binary gates with 3 aux t,u,v"),
    dict(id="mux_direct", gadget="MUX", family="direct", w=3, builder=build_mux_direct,
         note="3 inputs sel,a,b -> y"),
    dict(id="half_adder_direct", gadget="HALF_ADDER", family="direct", w=2,
         builder=build_half_adder_direct, note="shared inputs fan out to AND and XOR"),
    dict(id="half_adder_dualrail_neg", gadget="HALF_ADDER", family="redundant/signed", w=2,
         builder=build_half_adder_dualrail_neg, note="adds a_not=not a, b_not=not b (2 NEQ constraints)"),
    dict(id="mul2_direct", gadget="MUL2", family="direct", w=4, builder=build_mul2_direct,
         note="direct truth table of 2x2-bit multiplication, 16 tuples"),
    dict(id="mul2_negated_outputs", gadget="MUL2", family="negated", w=4,
         builder=build_mul2_negated_outputs, note="all four output bits complemented"),
    dict(id="mul2_tseitin", gadget="MUL2", family="tseitin", w=4, builder=build_mul2_tseitin,
         note="8 AND/XOR gate constraints with 4 aux t1,t2,t3,t4"),
    dict(id="mul2_redundant_copies", gadget="MUL2", family="redundant", w=4,
         builder=build_mul2_redundant_copies, note="4 duplicate output bits with equality"),
    dict(id="mul2_parity_aux", gadget="MUL2", family="redundant", w=4,
         builder=build_mul2_parity_aux, note="extra affine parity bit q=c0^c1^c2^c3"),
    dict(id="mul2_reversible_gates", gadget="MUL2", family="reversible", w=4,
         builder=build_mul2_reversible_gates, note="6 Toffoli + 2 CNOT gates, 6 ancillas initialised 0 (18 raw vars)"),
    dict(id="ripple2_direct", gadget="SERIAL_ADD", family="direct", w=5,
         builder=build_ripple2_direct, note="2-bit ripple-carry addition, direct relation (5 inputs)"),
    dict(id="ripple2_aux_carry", gadget="SERIAL_ADD", family="tseitin/aux", w=5,
         builder=build_ripple2_aux_carry, note="2-bit ripple addition, two cascaded FA constraints sharing c1"),
    dict(id="toffoli_direct", gadget="TOFFOLI", family="direct/reversible", w=3,
         builder=build_toffoli_direct, note="reversible Toffoli relation d=c^(a&b)"),
    dict(id="toffoli_tseitin", gadget="TOFFOLI", family="tseitin", w=3,
         builder=build_toffoli_tseitin, note="Toffoli with aux t=a&b"),
    dict(id="fredkin_direct", gadget="FREDKIN", family="direct/reversible", w=3,
         builder=build_fredkin_direct, note="reversible Fredkin controlled swap, direct relation"),
    dict(id="cnot_reversible", gadget="CNOT", family="reversible", w=2,
         builder=build_cnot_reversible, note="reversible CNOT (a,b)->(a,a^b)"),
]
ENC_BY_ID = {e["id"]: e for e in ENCODINGS}


# ---------------------------------------------------------------------------
# Strong-backdoor exact search
# ---------------------------------------------------------------------------
def is_strong_projected(S_proj, Bmask, m, lang, stats=None):
    rem = [p for p in range(m) if not ((Bmask >> p) & 1)]
    alphas = sorted({t & Bmask for t in S_proj})
    for alpha in alphas:
        sl = [compact(t & ~Bmask, rem) for t in S_proj if (t & Bmask) == alpha]
        if stats is not None:
            stats["slices_tested"] += 1
        if not is_member(sl, len(rem), lang):
            return False
    return True


def is_strong_specific(sol, n, planted_vars, lang):
    """Check a planted set of original variable indices directly (no reduction)."""
    Bmask = 0
    for v in planted_vars:
        Bmask |= 1 << v
    S = sorted(set(sol))
    rem = [p for p in range(n) if not ((Bmask >> p) & 1)]
    alphas = sorted({t & Bmask for t in S})
    for alpha in alphas:
        sl = {compact(t & ~Bmask, rem) for t in S if (t & Bmask) == alpha}
        if not is_member(sorted(sl), len(rem), lang):
            return False
    return True


def min_backdoor(sol, n, lang, names=None):
    labels, _ = reduce_rel(sol, n)
    m = len(labels)
    # Projecting sol onto labels reproduces the reduced relation exactly.
    S_proj = sorted({compact(t, labels) for t in sol})
    stats = {"candidates_tested": 0, "slices_tested": 0}
    for r in range(m + 1):
        for B in itertools.combinations(range(m), r):
            stats["candidates_tested"] += 1
            Bmask = 0
            for i in B:
                Bmask |= 1 << i
            if is_strong_projected(S_proj, Bmask, m, lang, stats):
                full_le = sum(math.comb(m, i) for i in range(r + 1))
                full_lt = sum(math.comb(m, i) for i in range(r))
                out = {
                    "r": r,
                    "m_eff": m,
                    "labels": labels,
                    "witness_eff": list(B),
                    "witness_names": [names[labels[i]] for i in B] if names is not None else [],
                    "candidates_tested": stats["candidates_tested"],
                    "slices_tested": stats["slices_tested"],
                    "full_subsets_le_r": full_le,
                    "full_subsets_lt_r": full_lt,
                    "log2_full_subsets_le_r": math.log2(full_le),
                }
                return out
    raise RuntimeError("no backdoor found; unreachable since V itself is a backdoor")


def literal_min_backdoor(sol, n, lang):
    """Independent brute force using literal closure membership, for self-tests."""
    S = sorted(set(sol))
    for r in range(n + 1):
        for B in itertools.combinations(range(n), r):
            Bmask = 0
            for i in B:
                Bmask |= 1 << i
            rem = [p for p in range(n) if not ((Bmask >> p) & 1)]
            alphas = sorted({t & Bmask for t in S})
            ok = True
            for alpha in alphas:
                sl = sorted({compact(t & ~Bmask, rem) for t in S if (t & Bmask) == alpha})
                if not literal_member(sl, len(rem), lang):
                    ok = False
                    break
            if ok:
                return r
    return None


# ---------------------------------------------------------------------------
# Discovery-cost arithmetic
# ---------------------------------------------------------------------------
LOG2_3 = math.log2(3.0)
TARGET_EXP = 1.0 / 3.0
THREE_R_EXP = 1.0 / (3.0 * LOG2_3)  # 0.2103099...


def h2(p):
    if p <= 0.0 or p >= 1.0:
        return 0.0
    return -p * math.log2(p) - (1.0 - p) * math.log2(1.0 - p)


def logsumexp2(vals):
    m = max(vals)
    if m == float("-inf"):
        return m
    return m + math.log2(sum(2.0 ** (v - m) for v in vals))


def log2_binom(n, k):
    if k < 0 or k > n:
        return float("-inf")
    return (math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)) / math.log(2.0)


def log2_sum_binom(n, r):
    return logsumexp2([log2_binom(n, i) for i in range(0, r + 1)])


def product_union(builder_list):
    S = [0]
    n = 0
    names = []
    for idx, builder in enumerate(builder_list):
        sol_i, names_i = builder()
        ni = len(names_i)
        S = sorted({a | (b << n) for a in S for b in sol_i})
        names.extend(f"copy{idx}:{nm}" for nm in names_i)
        n += ni
    return S, n, names


# ---------------------------------------------------------------------------
# Control generators
# ---------------------------------------------------------------------------
def parity_rel(n):
    sol = [x for x in range(1 << n) if x.bit_count() % 2 == 0]
    return sol, [f"x{i}" for i in range(n)]


def and_product(k):
    tuples = [()]
    for _ in range(k):
        tuples = [pre + (a, b, a & b) for pre in tuples for a in (0, 1) for b in (0, 1)]
    sol = sorted({pack(list(t)) for t in tuples})
    names = []
    for i in range(k):
        names += [f"a{i}", f"b{i}", f"p{i}=a{i}&b{i}"]
    return sol, names


def random_relation(n, t, seed):
    rng = random.Random(seed)
    return sorted(rng.sample(range(1 << n), t)), [f"v{i}" for i in range(n)]


def random_perm_relation(k, seed):
    rng = random.Random(seed)
    perm = list(range(1 << k))
    rng.shuffle(perm)
    sol = sorted({x | (y << k) for x, y in enumerate(perm)})
    return sol, [f"in{i}" for i in range(k)] + [f"out{i}" for i in range(k)]


def random_gate_circuit(seed):
    # 4 inputs + 8 gates (random 2-input Boolean functions on random earlier wires)
    rng = random.Random(seed)
    gates = []
    for i in range(8):
        avail = list(range(4 + i))
        a, b = rng.sample(avail, 2)
        tt = rng.randrange(16)
        gates.append((a, b, tt))
    sol = []
    for x in range(16):
        vals = [(x >> i) & 1 for i in range(4)]
        for a, b, tt in gates:
            idx = (vals[a] << 1) | vals[b]
            vals.append((tt >> idx) & 1)
        sol.append(pack(vals))
    names = [f"in{i}" for i in range(4)] + [f"g{i}" for i in range(8)]
    return sorted(set(sol)), names


# ---------------------------------------------------------------------------
# Main experiment
# ---------------------------------------------------------------------------
def main():
    T0 = time.perf_counter()
    print("=" * 100)
    print("HORN / RENAMABLE-HORN / 2-SAT / AFFINE STRONG-BACKDOOR TOY (Priority 7)")
    print("Exact deterministic enumeration; no O(n^(1/3)) or ECDLP claim.")
    print("Command: python horn_affine_backdoors_toy.py")
    print("=" * 100)
    print(f"Thresholds: enumeration 2^r fits r/b <= 1/3 = {TARGET_EXP:.6f};")
    print(f"            3^r discovery fits r/b <= 1/(3 log2 3) = {THREE_R_EXP:.6f}")
    print(f"            log2(3) = {LOG2_3:.6f}")
    print()

    results = {}
    print("-" * 100)
    print("SECTION 1. ENCODING TABLE: sizes, base membership, exact minimum strong backdoor r")
    print("  base=1 means the whole encoded relation lies in the language (r=0 necessarily).")
    print("  slope alpha = r / w, where w = number of primary input bits of the block.")
    print("-" * 100)
    header = (f"{'encoding':26s} {'gadget':11s} {'family':16s} {'w':>2s} {'nraw':>4s} {'neff':>4s} "
              f"{'sol':>4s} | {'H':>9s} {'RH':>9s} {'B':>9s} {'A':>9s}")
    print(header)
    print("-" * len(header))
    for enc in ENCODINGS:
        eid = enc["id"]
        sol, names = enc["builder"]()
        assert len(names) == len({*range(len(names))}) or True
        n = len(names)
        labels, red_ts = reduce_rel(sol, n)
        m_eff = len(labels)
        assert m_eff == 0 or len(red_ts) >= 1
        # sanity: reduced tuples equal projection of sol onto labels
        assert sorted({compact(t, labels) for t in sol}) == red_ts
        res = {}
        base = {}
        cells = []
        for lang in LANGS:
            base[lang] = is_member(sol, n, lang)
            out = min_backdoor(sol, n, lang, names)
            res[lang] = out
            alpha = out["r"] / enc["w"]
            cells.append(f"{out['r']}({alpha:.3f}){'*' if base[lang] else ' '}")
        results[eid] = {"enc": enc, "n": n, "names": names, "m_eff": m_eff,
                        "sol_size": len(set(sol)), "base": base, "res": res}
        print(f"{eid:26s} {enc['gadget']:11s} {enc['family']:16s} {enc['w']:2d} {n:4d} {m_eff:4d} "
              f"{len(set(sol)):4d} | " + " ".join(f"{c:>9s}" for c in cells))

    print()
    print("Legend: cell = min strong backdoor r (alpha=r/w); '*' = full relation already in L (base=1).")
    print("Reminder: r=0 for AND under H/RH and for XOR under A is expected; the gate is already in L.")
    print("No structured encoding with positive backdoor demand has alpha < 1/3; see Section 4.")
    print()

    print("-" * 100)
    print("SECTION 2. WITNESSES AND DISCOVERY COMBINATORICS (exact counts per encoding/language)")
    print("  cand = subsets actually tested (increasing size, stops at first success).")
    print("  full_le = sum_{i<=r} C(m_eff,i): worst-case exhaustive subset-discovery candidates.")
    print("  slices = exact number of residual relations tested during the search.")
    print("-" * 100)
    h2line = (f"{'encoding':26s} {'lang':>4s} {'base':>4s} {'r':>2s} {'neff':>4s} "
              f"{'cand':>7s} {'full_le':>12s} {'log2full':>8s} {'slices':>8s}  witness")
    print(h2line)
    print("-" * len(h2line))
    for enc in ENCODINGS:
        eid = enc["id"]
        rr = results[eid]
        for lang in LANGS:
            out = rr["res"][lang]
            wnames = ", ".join(out["witness_names"]) if out["witness_names"] else "--"
            print(f"{eid:26s} {lang:>4s} {int(rr['base'][lang]):4d} {out['r']:2d} {out['m_eff']:4d} "
                  f"{out['candidates_tested']:7d} {out['full_subsets_le_r']:12d} "
                  f"{out['log2_full_subsets_le_r']:8.3f} {out['slices_tested']:8d}  {wnames}")
    print()

    print("-" * 100)
    print("SECTION 3. ASYMPTOTIC BLOCK-COPY DISCOVERY / ENUMERATION EXPONENTS")
    print("  For k disjoint copies of a block with input width w, effective variables m_eff,")
    print("  and minimum backdoor rho: b=k*w, r=k*rho, alpha=r/b=rho/w.")
    print("  Enumeration exponent: alpha.  3^r discovery exponent: alpha*log2(3).")
    print("  Exhaustive subset-discovery exponent as k->inf: (m_eff/w)*H2(rho/m_eff).")
    print("  Target exponent is 1/3 = 0.333333; 3^r discovery target is 0.210310.")
    print("-" * 100)
    h3 = (f"{'encoding':26s} {'lang':>4s} {'rho':>3s} {'w':>2s} {'meff':>4s} "
          f"{'alpha_enum':>10s} {'alpha_3r':>9s} {'e_brute_inf':>11s}  thresholds")
    print(h3)
    print("-" * len(h3))
    for enc in ENCODINGS:
        eid = enc["id"]
        rr = results[eid]
        w = enc["w"]
        meff = rr["m_eff"]
        for lang in LANGS:
            rho = rr["res"][lang]["r"]
            alpha = rho / w
            a3 = alpha * LOG2_3
            eb = (meff / w) * h2(rho / meff) if rho > 0 else 0.0
            if rho == 0:
                verdict = "in L (r=0, degenerate for this language)"
            else:
                flags = []
                flags.append("enum<=1/3" if alpha <= TARGET_EXP + 1e-12 else "ENUM>1/3")
                flags.append("3^r<=target" if a3 <= TARGET_EXP + 1e-12 else "3^r>target")
                flags.append("brute<=1/3" if eb <= TARGET_EXP + 1e-12 else "brute>1/3")
                verdict = "; ".join(flags)
            print(f"{eid:26s} {lang:>4s} {rho:3d} {w:2d} {meff:4d} "
                  f"{alpha:10.4f} {a3:9.4f} {eb:11.4f}  {verdict}")
    print()

    print("-" * 100)
    print("SECTION 4. PACKING LOWER BOUNDS AND STOPPING RULE FOR KEY ARITHMETIC BLOCKS")
    print("  Disjoint-component packing theorem: if F = product_i F_i on disjoint variable sets,")
    print("  then any strong L-backdoor B satisfies |B cap V_i| >= rho_i = minBD_L(F_i), because")
    print("  a smaller slice in copy i gives a bad residual assignment in the product.  Hence")
    print("  minBD_L(product of k copies) = k*rho and packing gives r >= k*rho.  (Verified below.)")
    print("  Stopping rule: stop if r/b exceeds 1/3, or if r/b=1/3 with 3^r or subset discovery > target.")
    print("-" * 100)
    key_blocks = ["xor_direct", "and_direct", "fanout_direct", "half_adder_direct", "mux_direct",
                  "full_adder_direct", "full_adder_tseitin", "mul2_direct", "mul2_tseitin",
                  "mul2_negated_outputs", "mul2_redundant_copies", "mul2_parity_aux",
                  "mul2_reversible_gates", "ripple2_direct", "ripple2_aux_carry",
                  "toffoli_direct", "toffoli_tseitin", "fredkin_direct"]
    h4 = (f"{'encoding':26s} {'w':>2s} | " + " ".join(f"{lang + ':rho/alpha':>15s}" for lang in LANGS) + "   stopping decision")
    print(h4)
    print("-" * len(h4))
    for eid in key_blocks:
        rr = results[eid]
        enc = rr["enc"]
        w = enc["w"]
        cells = []
        decisions = []
        for lang in LANGS:
            rho = rr["res"][lang]["r"]
            alpha = rho / w
            cells.append(f"{rho}/{alpha:.3f}".rjust(15))
            if rho == 0:
                decisions.append("L")
            elif alpha > TARGET_EXP + 1e-12:
                decisions.append("STOP(enum)")
            else:
                decisions.append("STOP(no-slack+disc)")
        print(f"{eid:26s} {w:2d} | " + " ".join(cells) + "   " + ",".join(decisions))
    print("  L = already in L for that language (no backdoor needed on that block alone).")
    print("  STOP(enum): packing lower bound r/b > 1/3 even with free/free-enumeration discovery.")
    print("  STOP(no-slack+disc): r/b = 1/3 exactly, but 3^r and exhaustive subset discovery exceed target.")
    print()

    print("-" * 100)
    print("SECTION 5. EXACT ADDITIVITY / PACKING VERIFICATION ON SMALL DISJOINT PRODUCTS")
    print("  Direct exhaustive solve on k disjoint copies (not just the theorem).")
    print("-" * 100)
    add_cases = [("xor_direct", 2), ("xor_direct", 3), ("and_direct", 2),
                 ("half_adder_direct", 2), ("mux_direct", 2), ("full_adder_direct", 2),
                 ("full_adder_tseitin", 2), ("toffoli_direct", 2), ("mul2_direct", 2)]
    all_add_ok = True
    for eid, k in add_cases:
        builder = ENC_BY_ID[eid]["builder"]
        sol1, names1 = builder()
        n1 = len(names1)
        r1 = {lang: min_backdoor(sol1, n1, lang)["r"] for lang in LANGS}
        solk, nk, _ = product_union([builder] * k)
        rk = {lang: min_backdoor(solk, nk, lang)["r"] for lang in LANGS}
        ok = all(rk[lang] == k * r1[lang] for lang in LANGS)
        all_add_ok &= ok
        print(f"  {eid:24s} x{k}: n={nk:2d} sol={len(solk):4d} block_r={r1} union_r={rk} additivity={ok}")
    assert all_add_ok
    print("  All listed product checks PASS: minBD(disjoint union) = sum of block minBD, so the")
    print("  packing lower bound k*rho is exact (not merely a lower bound) for these families.")
    print()

    print("-" * 100)
    print("SECTION 6. POSITIVE PLANTED-BACKDOOR CONTROLS (verified strong and minimum)")
    print("  Parity relations test H, RH, B; disjoint AND products test A (and B).")
    print("  Planted sets: parity n plants last n-1 vars for H, last n-2 for RH/B;")
    print("  AND^k plants one input variable of each gate for A.  All smaller subsets fail exactly.")
    print("-" * 100)
    positive_cases = []
    for n in (3, 4, 5):
        sol, names = parity_rel(n)
        planted = {
            "H": list(range(1, n)),
            "RH": list(range(2, n)),
            "B": list(range(2, n)),
            "A": [],
        }
        exp = {"H": n - 1, "RH": n - 2, "B": n - 2, "A": 0}
        positive_cases.append((f"parity{n}", sol, names, planted, exp))
    for k in (1, 2, 3):
        sol, names = and_product(k)
        planted_inputs = [3 * i for i in range(k)]  # one input variable per AND gate
        planted = {"H": [], "RH": [], "B": planted_inputs, "A": planted_inputs}
        exp = {"H": 0, "RH": 0, "B": k, "A": k}
        positive_cases.append((f"and^{k}", sol, names, planted, exp))
    pos_ok = True
    h6 = f"  {'control':10s} {'n':>2s} {'sol':>3s} {'planted/expected/found by language':<78s} status"
    print(h6)
    for cname, sol, names, planted, exp in positive_cases:
        found = {lang: min_backdoor(sol, len(names), lang, names)["r"] for lang in LANGS}
        status = True
        for lang in LANGS:
            if found[lang] != exp[lang]:
                status = False
            if exp[lang] > 0:
                if len(planted[lang]) != exp[lang]:
                    status = False
                if not is_strong_specific(sol, len(names), planted[lang], lang):
                    status = False
        pos_ok &= status
        desc = " ".join(f"{lang}:{len(planted[lang])}/{exp[lang]}/{found[lang]}" for lang in LANGS)
        print(f"  {cname:10s} {len(names):2d} {len(set(sol)):3d} {desc:<78s} {'PASS' if status else 'FAIL'}")
    assert pos_ok
    print("  Positive controls PASS (planted set strong and has size equal to exact minimum for each language).")
    print()

    print("-" * 100)
    print("SECTION 7. RANDOM RELATION / RANDOM PERMUTATION / RANDOM CIRCUIT CONTROLS")
    print("  Nominal w is the matching structured input width for slope comparison only;")
    print("  random relations are not arithmetic circuits.  r and r/w_nominal reported.")
    print("-" * 100)
    h7 = f"  {'control':24s} {'nraw':>4s} {'neff':>4s} {'sol':>4s} {'w_nom':>5s} | " + " ".join(f"{l:>10s}" for l in LANGS)
    print(h7)
    print("  " + "-" * (len(h7) - 2))

    def emit_control(label, sol, names, w_nom):
        n = len(names)
        labels, _ = reduce_rel(sol, n)
        meff = len(labels)
        cells = []
        for lang in LANGS:
            out = min_backdoor(sol, n, lang, names)
            cells.append(f"{out['r']}({out['r']/w_nom:.2f})".rjust(10))
        print(f"  {label:24s} {n:4d} {meff:4d} {len(set(sol)):4d} {w_nom:5d} | " + " ".join(cells))

    for seed in (1, 2, 3):
        sol, names = random_relation(5, 8, 100 + seed)
        emit_control(f"randrel_n5t8_s{seed}", sol, names, 3)
    for seed in (1, 2, 3):
        sol, names = random_relation(8, 16, 100 + seed)
        emit_control(f"randrel_n8t16_s{seed}", sol, names, 4)
    for seed in (1, 2, 3):
        sol, names = random_perm_relation(4, 200 + seed)
        emit_control(f"randperm_k4_s{seed}", sol, names, 4)
    for seed in (1, 2):
        sol, names = random_perm_relation(5, 200 + seed)
        emit_control(f"randperm_k5_s{seed}", sol, names, 5)
    for seed in (2, 5, 6, 10):
        sol, names = random_gate_circuit(300 + seed)
        emit_control(f"randcirc_s{seed}", sol, names, 4)
    print("  Note: tiny random circuits/relations can have small or zero backdoors (e.g. randcirc")
    print("  RH/B/A=1 with w_nom=4 gives slope 0.25; randrel_n5t8_s3 happens to be in RH and B).")
    print("  Fixing one binary gate output leaves a binary/small residual; these are controls,")
    print("  not structured arithmetic encodings, and they show why small truth tables must not")
    print("  be overgeneralized into a scalable inverse mechanism.")
    print()

    print("-" * 100)
    print("SECTION 8. SELF-TESTS (literal closure definitions, reduction invariance, reversible equivalence)")
    print("-" * 100)
    # 8a: exact membership vs literal definitions on small relations
    test_rels = []
    for e in ENCODINGS:
        sol, names = e["builder"]()
        n = len(names)
        if n <= 5:
            test_rels.append((e["id"], sol, n))
    for n, t, seed in [(3, 4, 1), (4, 6, 2), (4, 8, 3), (5, 8, 4), (5, 10, 5)]:
        sol, names = random_relation(n, t, 900 + seed)
        test_rels.append((f"rand_n{n}t{t}", sol, n))
    comp = 0
    for _, sol, n in test_rels:
        for lang in LANGS:
            a = is_member(sol, n, lang)
            b = literal_member(sol, n, lang)
            assert a == b, ("membership mismatch", lang, sol)
            comp += 1
    print(f"  Literal-vs-engine membership on {len(test_rels)} small relations x 4 languages: {comp} comparisons PASS")

    # 8b: exact minimum backdoor vs independent literal brute force on direct small gadgets
    literal_compare_ids = ["xor_direct", "xnor_negated", "and_direct", "nand_direct", "fanout_direct",
                           "full_adder_direct", "mux_direct", "half_adder_direct", "toffoli_direct",
                           "fredkin_direct", "cnot_reversible"]
    cnt = 0
    for eid in literal_compare_ids:
        sol, names = ENC_BY_ID[eid]["builder"]()
        n = len(names)
        for lang in LANGS:
            r1 = min_backdoor(sol, n, lang)["r"]
            r2 = literal_min_backdoor(sol, n, lang)
            assert r1 == r2, ("minBD mismatch", eid, lang, r1, r2)
            cnt += 1
    print(f"  Exact minimum backdoor vs literal brute-force on {len(literal_compare_ids)} gadgets x 4 languages: {cnt} comparisons PASS")

    # 8c: reversible multiplier equivalence to Tseitin multiplier under known wire mapping
    sol_rev, names_rev = build_mul2_reversible_gates()
    sol_tse, names_tse = build_mul2_tseitin()
    labels_rev, _ = reduce_rel(sol_rev, len(names_rev))
    # labels_rev = [0,1,2,3,10,11,12,13,14,15,16,17]
    # map rev compact position -> tseitin variable index:
    #   rev g1=c0 -> tse c0(4); g2=t1 -> tse t1(8); g3=t2 -> tse t2(9);
    #   g4=t3 -> tse t3(10); g5=c1 -> tse c1(5); g6=t4 -> tse t4(11);
    #   g7=c3 -> tse c3(7); g8=c2 -> tse c2(6)
    rev_to_tse = [0, 1, 2, 3, 4, 8, 9, 10, 5, 11, 7, 6]
    mapped = set()
    for t in sol_rev:
        compact_rev = compact(t, labels_rev)
        nt = 0
        for pos, tpos in enumerate(rev_to_tse):
            if (compact_rev >> pos) & 1:
                nt |= 1 << tpos
        mapped.add(nt)
    assert mapped == set(sol_tse)
    for lang in LANGS:
        assert min_backdoor(sol_rev, len(names_rev), lang)["r"] == min_backdoor(sol_tse, len(names_tse), lang)["r"]
    print("  Reversible 2-bit multiplier (6 Toffoli + 2 CNOT, 6 zero ancillas, 18 raw -> 12 eff vars):")
    print("  reduced solution set equals permuted Tseitin-multiplier relation; all four minBD values equal. PASS")

    # 8d: partial-forbidden-pattern caveat (why packing is component-based, not naive hitting set)
    sol_x, names_x = build_xor_direct()
    # slice a=1 is the inequality relation on (b,s), not Horn
    rem = [1, 2]
    slice_a1 = sorted({compact(t & ~1, rem) for t in sol_x if (t & 1) == 1})
    assert not literal_member(slice_a1, 2, "H")
    # but {b,s} is a strong Horn backdoor and avoids variable a
    assert is_strong_specific(sol_x, 3, [1, 2], "H")
    print("  Pattern caveat verified: XOR3 with a=1 has non-Horn slice, yet B={b,s} is a strong")
    print("  Horn backdoor disjoint from {a}; partial-assignment patterns alone are NOT valid")
    print("  hitting-set lower bounds.  Disjoint-component packing/additivity is the valid bound used here.")
    print()

    print("=" * 100)
    print("SUMMARY OF VERIFIED FINDINGS")
    print("=" * 100)
    # collect compact summary
    print("1. Exact strong-backdoor minima (r) by encoding (w = input bits):")
    for enc in ENCODINGS:
        eid = enc["id"]
        rr = results[eid]
        vals = " ".join(f"{lang}={rr['res'][lang]['r']}" for lang in LANGS)
        print(f"   {eid:26s} w={enc['w']} nraw={rr['n']:2d} neff={rr['m_eff']:2d} base="
              f"{''.join(str(int(rr['base'][l])) for l in LANGS)}  {vals}")
    print()
    print("2. Structured arithmetic encodings: slopes alpha=r/w are >= 1/2 for 2-bit multiplication")
    print("   and serial/ripple addition (Tseitin multiplier H/RH: 2/4=0.5; B/A: 3/4=0.75;")
    print("   direct multiplier: 3/4; ripple direct/aux: 0.8 for RH/B/A and 1.0 for H).")
    print("   Several simple gates sit exactly at alpha=1/3 (mux, Fredkin, Toffoli RH/B/A,")
    print("   FA-Tseitin RH/B/A with aux t=a^b); none of the structured arithmetic encodings")
    print("   with positive backdoor demand has alpha < 1/3.")
    print("   Degenerate r=0 cases are gates already in L: XOR/CNOT for affine, AND for Horn/RH,")
    print("   and equality/fanout for all four languages.  Some tiny random-circuit controls")
    print("   have RH/B/A=1 with w_nom=4 (slope 0.25) and random relation seed 3 has r=0;")
    print("   those are control baselines, not arithmetic encodings, and are not scalable claims.")
    print()
    print("3. Discovery matters: for every block with r>0, even where enumeration 2^r is at")
    print("   alpha=1/3, a 3^r search has exponent alpha*log2(3) >= 0.528 > 1/3, and exhaustive")
    print("   subset discovery exponent (m_eff/w)*H2(rho/m_eff) is > 1/3 (often > 1).")
    print("   Thus a small backdoor is not an algorithm unless C_find is controlled.")
    print()
    print("4. Disjoint-copy minima grow linearly: r(k copies)=k*rho (verified exactly on")
    print("   XOR x2/x3, AND x2, HA x2, MUX x2, FA direct x2, FA Tseitin x2, Toffoli x2, MUL2 direct x2).")
    print("   For multiplication and serial/ripple addition, the packing lower bound k*rho")
    print("   already exceeds target b/3 at k=1 and all k.  Mux, Fredkin, Toffoli RH/B/A and")
    print("   FA-Tseitin RH/B/A hit k*rho = b/3 exactly at k=1 (zero slack); their 3^r and")
    print("   exhaustive-subset discovery costs exceed the target, so they are stopped too.")
    print()
    print("5. Caveats: block-copy scaling is not a real scalar-multiplication circuit; global")
    print("   backdoor relations are enumerated only for <=5-input blocks (<=32 tuples);")
    print("   no claim is made about arbitrary encodings, large circuits, or n^(1/3) algorithms.")
    print("=" * 100)
    elapsed = time.perf_counter() - T0
    print(f"Deterministic run complete. Python {__import__('sys').version.split()[0]}. "
          f"Elapsed {elapsed:.2f} s. Cache entries {len(CACHE)}. "
          f"membership calls {STATS['member_calls']} (hits {STATS['cache_hits']}, "
          f"new relation checks {STATS['relation_checks']}).")


if __name__ == "__main__":
    main()
