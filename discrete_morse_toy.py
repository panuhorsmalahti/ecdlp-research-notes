#!/usr/bin/env python3
"""
Exact tiny study: inclusion-exclusion cancellation of CNF clause-violation
intersections by IE-compatible discrete Morse matchings.

All reported numbers are exact finite computations on formulas with m <= 12
clauses (2^m <= 4096 subsets) and small b.  No elliptic-curve or asymptotic
claim is made.  Standard library only; fixed seeds; deterministic search.

Definitions
-----------
A clause C_i has violation event A_i = {x : C_i is false}.  Falsifying C_i
fixes all its variables (a partial assignment pins(C_i)); a subset S of
clauses is consistent iff the union pins(S) has no conflicting variable, and
then |intersection_{i in S} A_i| = 2^(b - |pins(S)|).  With a pin partial
assignment Q (e.g. a scalar-prefix conditioning), A_i is replaced by
A_i cap [Q] and intersections become pins(S) union Q when compatible.

An IE-compatible matched pair (S, S U {i}) must have equal restricted
intersection pins(S) U Q = pins(S U {i}) U Q, so the inclusion-exclusion
contributions have equal absolute value and opposite sign and cancel.  A
matching is acyclic iff reversing matched Hasse edges creates no directed
cycle.  Unmatched cells are critical cells; their signed contributions sum
exactly to N_valid.  Edges preserving the restricted intersection stay inside
one fiber of equal pinned assignment; such a matching is acyclic iff it is
acyclic on every fiber.
"""

import sys
import time
import random
from collections import defaultdict, deque

START_TIME = time.perf_counter()

EXACT_FIBER_MAX = 12          # exhaustive acyclic-matching search limit
EXACT_NODE_CAP = 300000       # deterministic DFS node cap per fiber


# ---------------------------------------------------------------------------
# Partial assignments, clauses, literal conventions
# ---------------------------------------------------------------------------
# Literal (v, +1) means x_v;  literal (v, -1) means NOT x_v.
# A partial assignment is a pair (m0, m1) of disjoint bitmasks: variables
# fixed to 0 and variables fixed to 1.

def lit(v, positive=True):
    return (v, 1 if positive else -1)


def unit(v, positive=True):
    return (lit(v, positive),)


def not_clause(x, y):
    """CNF for y = NOT x."""
    return [(lit(x, True), lit(y, True)), (lit(x, False), lit(y, False))]


def xor2_clauses(a, b, s):
    """CNF clauses for s = a XOR b (4 clauses)."""
    return [
        (lit(a, False), lit(b, False), lit(s, False)),
        (lit(a, False), lit(b, True), lit(s, True)),
        (lit(a, True), lit(b, False), lit(s, True)),
        (lit(a, True), lit(b, True), lit(s, False)),
    ]


def and2_clauses(a, b, c):
    """CNF clauses for c = a AND b (3 clauses)."""
    return [
        (lit(a, False), lit(b, False), lit(c, True)),
        (lit(a, True), lit(c, False)),
        (lit(b, True), lit(c, False)),
    ]


def clause_pins_from_lits(lits):
    """Partial assignment that falsifies the clause, or None if impossible
    (tautological clause) or conflicting."""
    m0 = 0
    m1 = 0
    for v, sign in lits:
        bit = 1 << v
        if sign == 1:
            # falsify x_v -> x_v = 0
            if m1 & bit:
                return None
            m0 |= bit
        else:
            # falsify NOT x_v -> x_v = 1
            if m0 & bit:
                return None
            m1 |= bit
    return (m0, m1)


def merge_partial(p, q):
    if p is None or q is None:
        return None
    if (p[0] & q[1]) or (p[1] & q[0]):
        return None
    return (p[0] | q[0], p[1] | q[1])


def partial_size(p):
    return (p[0] | p[1]).bit_count()


def partial_subset(r, p):
    """True iff partial assignment r agrees with and is contained in p."""
    if r is None or p is None:
        return False
    return ((r[0] | p[0]) == p[0]) and ((r[1] | p[1]) == p[1])


def partial_from_dict(d):
    m0 = 0
    m1 = 0
    for v, val in d.items():
        assert val in (0, 1)
        bit = 1 << v
        if val == 0:
            m0 |= bit
        else:
            m1 |= bit
    return (m0, m1)


def format_pins(p):
    if p == (0, 0):
        return "-"
    parts = []
    for v in range(max(p[0].bit_length(), p[1].bit_length())):
        bit = 1 << v
        if p[0] & bit:
            parts.append(f"x{v}=0")
        elif p[1] & bit:
            parts.append(f"x{v}=1")
    return ",".join(parts)


def prefix_pin_variants(order, max_len=2):
    """No pin plus every pattern on the first k variables of `order`,
    k = 1..min(max_len, len(order)).  Variables in `order` are listed
    most-significant / scalar-prefix first."""
    variants = [("-", (0, 0))]
    for k in range(1, min(max_len, len(order)) + 1):
        vs = order[:k]
        for mask in range(1 << k):
            d = {v: (mask >> j) & 1 for j, v in enumerate(vs)}
            label = ",".join(f"x{v}={d[v]}" for v in vs)
            variants.append((label, partial_from_dict(d)))
    return variants


# ---------------------------------------------------------------------------
# Formula / scenario construction
# ---------------------------------------------------------------------------

class Scenario:
    def __init__(self, name, kind, b, clauses, description, pin_order,
                 custom_pins=None):
        self.name = name
        self.kind = kind
        self.b = b
        self.clauses = [tuple(c) for c in clauses]
        self.m = len(self.clauses)
        assert self.m <= 12, (name, self.m)
        self.description = description
        self.pin_order = list(pin_order)
        for c in self.clauses:
            assert all(0 <= v < b for v, _ in c)
        # raw pin of each clause violation
        self.clause_pins = [clause_pins_from_lits(c) for c in self.clauses]
        # cache pins(S) for every subset mask (None if inconsistent)
        N = 1 << self.m
        self.subset_pins = [None] * N
        self.subset_pins[0] = (0, 0)
        for mask in range(1, N):
            lsb = mask & -mask
            i = lsb.bit_length() - 1
            prev = mask ^ lsb
            pp = self.subset_pins[prev]
            cp = self.clause_pins[i]
            if pp is None or cp is None:
                self.subset_pins[mask] = None
            else:
                self.subset_pins[mask] = merge_partial(pp, cp)
        # pin suite
        self.pins = prefix_pin_variants(self.pin_order, max_len=2) \
            if pin_order else [("-", (0, 0))]
        if custom_pins:
            seen = {q for _, q in self.pins}
            for label, q in custom_pins:
                if q not in seen:
                    self.pins.append((label, q))
                    seen.add(q)
        # brute-force valid assignment mask set for no pin (and per pin below)
        self.all_valid_cache = {}

    def brute_force_valid(self, Q):
        """List of b-bit assignments satisfying all clauses and compatible Q."""
        key = Q
        if key in self.all_valid_cache:
            return self.all_valid_cache[key]
        vals = []
        q0, q1 = Q
        for x in range(1 << self.b):
            if (x & q0) != 0 or (x & q1) != q1:
                continue
            ok = True
            for cl in self.clauses:
                sat = False
                for v, sign in cl:
                    bit = (x >> v) & 1
                    if (sign == 1 and bit == 1) or (sign == -1 and bit == 0):
                        sat = True
                        break
                if not sat:
                    ok = False
                    break
            if ok:
                vals.append(x)
        self.all_valid_cache[key] = vals
        return vals


def random_cnf(b, m, k, seed, planted=None):
    """Deterministic random k-CNF; if planted is an integer assignment, only
    clauses satisfied by it are accepted."""
    rng = random.Random(seed)
    clauses = []
    guard = 0
    while len(clauses) < m:
        guard += 1
        if guard > 200000:
            raise RuntimeError("random_cnf guard exceeded")
        vs = rng.sample(range(b), k)
        lits = tuple((v, 1 if rng.randrange(2) else -1) for v in vs)
        if planted is not None:
            sat = any((((planted >> v) & 1) == 1) if sign == 1
                      else (((planted >> v) & 1) == 0) for v, sign in lits)
            if not sat:
                continue
        clauses.append(tuple(sorted(lits)))
    return clauses


def find_unique_planted_random(b, m, k, planted, seed_start=1, seed_max=20000):
    for seed in range(seed_start, seed_max + 1):
        clauses = random_cnf(b, m, k, seed, planted=planted)
        # tiny brute force count
        cnt = 0
        for x in range(1 << b):
            ok = True
            for cl in clauses:
                sat = False
                for v, sign in cl:
                    bit = (x >> v) & 1
                    if (sign == 1 and bit == 1) or (sign == -1 and bit == 0):
                        sat = True
                        break
                if not sat:
                    ok = False
                    break
            if ok:
                cnt += 1
        if cnt == 1:
            return seed, clauses
    raise RuntimeError("no unique planted CNF found")


def build_scenarios():
    scs = []

    # ---------------- Positive controls: redundant easy constraints --------
    # P1: one unit clause x0=1 repeated 12 times.
    scs.append(Scenario(
        "P1_unit_dup12", "positive_control", 6,
        [unit(0, True)] * 12,
        "x0=1 stated by 12 duplicate unit clauses; D=2, exact K=2",
        pin_order=[5, 4, 3, 2, 1, 0]))

    # P2: x0=x1 via two opposite clauses, each repeated 6 times.
    c_eq1 = (lit(0, False), lit(1, True))   # NOT x0 OR x1 (forbids 10)
    c_eq2 = (lit(0, True), lit(1, False))   # x0 OR NOT x1 (forbids 01)
    scs.append(Scenario(
        "P2_xor_dup6x2", "positive_control", 4,
        [c_eq1] * 6 + [c_eq2] * 6,
        "x0=x1 via two clauses each duplicated 6 times; D=3, exact K=3",
        pin_order=[3, 2, 1, 0]))

    # P3: x0=1 plus subsumed chain (x0 OR x1), ..., (x0 OR ... OR x11).
    chain = [unit(0, True)]
    for j in range(1, 12):
        chain.append(tuple(lit(v, True) for v in range(j + 1)))
    scs.append(Scenario(
        "P3_unit_subsumed_chain12", "positive_control", 12,
        chain,
        "x0=1 plus 11 subsumed chain clauses (x0 OR ... OR xj); D=13, exact K=2",
        pin_order=[11, 10, 9, 8]))

    # ---------------- Arithmetic gadgets / tiny inverse circuits ----------
    # Half adder: s=a XOR b, c=a AND b.  Variable ids a=0,b=1,s=2,c=3.
    ha = xor2_clauses(0, 1, 2) + and2_clauses(0, 1, 3)
    scs.append(Scenario(
        "G1_half_adder", "arithmetic_gadget", 4, ha,
        "half adder s=a XOR b, c=a AND b, m=7, 4 valid input pairs",
        pin_order=[2, 3]))  # pin suite conditions on output bits (s,c)

    # Complete inverse of half adder for target (s,c)=(0,1): unique a=b=1.
    ha_inv1 = ha + [unit(2, False), unit(3, True)]   # NOT s, c
    scs.append(Scenario(
        "G1_ha_inv_c1_s0", "complete_inverse_circuit", 4, ha_inv1,
        "half adder CNF + units s=0,c=1 (m=9); unique input a=b=1",
        pin_order=[1, 0]))  # scalar/input prefix pins on b,a

    # Complete inverse of half adder for target (s,c)=(1,0): two witnesses.
    ha_inv2 = ha + [unit(2, True), unit(3, False)]   # s, NOT c
    scs.append(Scenario(
        "G1_ha_inv_c0_s1", "complete_inverse_circuit", 4, ha_inv2,
        "half adder CNF + units s=1,c=0 (m=9); two inputs a!=b",
        pin_order=[1, 0]))

    # 2-bit incrementer y=(x+1) mod 4: y0=NOT x0, y1=x1 XOR x0.
    # Variable ids x0=0,x1=1,y0=2,y1=3.
    inc = not_clause(0, 2) + xor2_clauses(1, 0, 3)
    scs.append(Scenario(
        "G2_incrementer_unpinned", "arithmetic_gadget", 4, inc,
        "2-bit incrementer y=x+1 mod 4, m=6, 4 valid inputs",
        pin_order=[3, 2]))  # output prefix pins (y1,y0)

    inc_inv = inc + [unit(2, False), unit(3, False)]  # y0=0,y1=0 -> x=3
    scs.append(Scenario(
        "G2_incrementer_inv_y00", "complete_inverse_circuit", 4, inc_inv,
        "2-bit incrementer + units y=00 (m=8); unique scalar input x=3",
        pin_order=[1, 0]))  # input prefix pins x1,x0

    # Toy scalar multiplication [-1] on cyclic group Z/4: y=-x mod 4.
    # y0=x0, y1=x1 XOR x0.  Complete inverse for target Q=1 -> x=3.
    z4neg = [(lit(0, False), lit(2, True)), (lit(0, True), lit(2, False))] \
        + xor2_clauses(1, 0, 3)
    z4neg_inv = z4neg + [unit(2, True), unit(3, False)]  # y=01 -> x=3
    scs.append(Scenario(
        "G3_Z4_scalar_neg_inv_Q1", "complete_inverse_circuit", 4, z4neg_inv,
        "toy Z/4 scalar map y=-x mod 4 + units y=1 (m=8); unique x=3",
        pin_order=[1, 0]))

    # ---------------- Negative / random controls ---------------------------
    scs.append(Scenario(
        "N_random_3sat_b6_m10_s101", "random_negative", 6,
        random_cnf(6, 10, 3, 101),
        "random 3-CNF b=6,m=10, seed 101",
        pin_order=[5, 4, 3, 2, 1, 0]))

    scs.append(Scenario(
        "N_random_3sat_b6_m12_s202", "random_negative", 6,
        random_cnf(6, 12, 3, 202),
        "random 3-CNF b=6,m=12, seed 202",
        pin_order=[5, 4, 3, 2, 1, 0]))

    scs.append(Scenario(
        "N_random_3sat_b7_m12_s303", "random_negative", 7,
        random_cnf(7, 12, 3, 303),
        "random 3-CNF b=7,m=12, seed 303",
        pin_order=[6, 5, 4, 3, 2, 1, 0]))

    planted = 0b10110  # 22 in b=5
    seed_u, clauses_u = find_unique_planted_random(5, 12, 3, planted)
    scs.append(Scenario(
        "N_planted_unique_3sat_b5_m12", "random_negative", 5,
        clauses_u,
        f"random 3-CNF b=5,m=12 with planted unique solution {planted:05b}; seed {seed_u}",
        pin_order=[4, 3, 2, 1, 0]))

    # Parity-flat CNF: forbid each odd-parity 4-bit assignment by one clause.
    # Violation events are disjoint full-assignment singletons.
    parity_clauses = []
    for x in range(16):
        if x.bit_count() % 2 == 1:
            clause = []
            for v in range(4):
                # literal false at x: if x_v=1 use NOT x_v, else x_v
                clause.append(lit(v, False) if ((x >> v) & 1) else lit(v, True))
            parity_clauses.append(tuple(clause))
    scs.append(Scenario(
        "N_parity_flat_odd_forbid_b4_m8", "random_negative", 4,
        parity_clauses,
        "8 length-4 clauses forbidding all odd-parity assignments; disjoint violation singletons",
        pin_order=[3, 2, 1, 0]))

    # Unsat all-8-forbidden on 3 bits.
    unsat_clauses = []
    for x in range(8):
        clause = []
        for v in range(3):
            clause.append(lit(v, False) if ((x >> v) & 1) else lit(v, True))
        unsat_clauses.append(tuple(clause))
    scs.append(Scenario(
        "N_unsat_all8_b3_m8", "random_negative", 3,
        unsat_clauses,
        "8 clauses forbidding every 3-bit assignment; N_valid=0 but D=9 critical cells",
        pin_order=[2, 1, 0]))

    return scs


# ---------------------------------------------------------------------------
# Fiber matching: deterministic public rules + exact acyclic matching
# ---------------------------------------------------------------------------

def fiber_edges(F, m):
    Fset = set(F)
    edges = []
    for S in F:
        for i in range(m):
            bit = 1 << i
            if not (S & bit):
                T = S | bit
                if T in Fset:
                    edges.append((S, T, i))
    return edges


def build_pair_map(pairs):
    pm = {}
    for A, B in pairs:
        pm[A] = B
        pm[B] = A
    return pm


def is_acyclic(F, edges, pair_map):
    adj = {S: [] for S in F}
    indeg = {S: 0 for S in F}
    for A, B, _i in edges:  # A subset B, differ by one clause
        if pair_map.get(A) == B:
            u, v = B, A       # matched edge points downward
        else:
            u, v = A, B       # unmatched edge points upward
        adj[u].append(v)
        indeg[v] += 1
    q = deque(S for S in F if indeg[S] == 0)
    seen = 0
    while q:
        u = q.popleft()
        seen += 1
        for v in adj[u]:
            indeg[v] -= 1
            if indeg[v] == 0:
                q.append(v)
    return seen == len(F)


def pivot_matching(F, c, Fset):
    """Toggle a fixed redundant clause c: match every S lacking c to S U {c}.
    Valid when F is upward closed under adding c; always acyclic."""
    if c is None:
        return [], list(F)
    pairs = []
    matched = set()
    for S in F:
        if not (S & (1 << c)):
            T = S | (1 << c)
            assert T in Fset
            pairs.append((S, T))
            matched.add(S)
            matched.add(T)
    critical = [S for S in F if S not in matched]
    return pairs, critical


def greedy_matching(F, edges, order_kind):
    if order_kind == "asc":
        order = sorted(edges, key=lambda e: (e[0], e[2], e[1]))
    elif order_kind == "desc":
        order = sorted(edges, key=lambda e: (-e[0].bit_count(), e[0], e[2], e[1]))
    else:
        raise ValueError(order_kind)
    used = set()
    pairs = []
    for A, B, _i in order:
        if A not in used and B not in used:
            used.add(A)
            used.add(B)
            pairs.append((A, B))
    critical = [S for S in F if S not in used]
    return pairs, critical


def exact_min_acyclic_matching(F, edges, w, lower, best_pairs, best_critical,
                               best_k):
    """Exhaustive branch-and-bound over matchings of one fiber, with
    acyclicity checked at leaves.  Returns (k, exact_bool, nodes, pairs,
    critical).  Uses a deterministic node cap; if hit, exact=False."""
    n = len(F)
    if best_k == lower:
        return best_k, True, 0, best_pairs, best_critical
    if n > EXACT_FIBER_MAX:
        return best_k, False, 0, best_pairs, best_critical

    idx = {S: j for j, S in enumerate(F)}
    neighbors = [[] for _ in range(n)]
    for A, B, _i in edges:
        ia, ib = idx[A], idx[B]
        neighbors[ia].append(ib)
        neighbors[ib].append(ia)
    for j in range(n):
        neighbors[j].sort()

    state = [0] * n      # 0 undecided, 1 decided-unmatched, 2 matched
    partner = [-1] * n
    nodes = 0
    hit_cap = False

    best = {
        "k": best_k,
        "pairs": list(best_pairs),
        "critical": list(best_critical),
    }

    def leaf_acyclic():
        pm = {}
        for a in range(n):
            b = partner[a]
            if b > a:
                pm[F[a]] = F[b]
                pm[F[b]] = F[a]
        return is_acyclic(F, edges, pm)

    def rec(decided, pairs_count):
        nonlocal nodes, hit_cap
        if hit_cap or best["k"] <= lower:
            return
        nodes += 1
        if nodes > EXACT_NODE_CAP:
            hit_cap = True
            return
        rem = n - decided
        min_possible = n - 2 * (pairs_count + rem // 2)
        if min_possible >= best["k"]:
            return
        if decided == n:
            unmatched = n - 2 * pairs_count
            if unmatched < best["k"] and leaf_acyclic():
                best["k"] = unmatched
                prs = []
                for a in range(n):
                    b = partner[a]
                    if b > a:
                        prs.append((F[a], F[b]))
                matched = {S for pr in prs for S in pr}
                best["pairs"] = prs
                best["critical"] = [S for S in F if S not in matched]
            return
        # pick first undecided vertex (deterministic)
        v = 0
        while state[v] != 0:
            v += 1
        # try pairing v with undecided neighbours first
        for u in neighbors[v]:
            if state[u] == 0:
                state[v] = 2
                state[u] = 2
                partner[v] = u
                partner[u] = v
                rec(decided + 2, pairs_count + 1)
                partner[v] = -1
                partner[u] = -1
                state[v] = 0
                state[u] = 0
                if hit_cap or best["k"] <= lower:
                    return
        # leave v unmatched
        state[v] = 1
        rec(decided + 1, pairs_count)
        state[v] = 0

    rec(0, 0)
    return best["k"], (not hit_cap), nodes, best["pairs"], best["critical"]


def match_fiber(F, key, clause_pins, m):
    """Compare deterministic public matching rules and (when small) exact
    minimum acyclic matching on one fiber of equal restricted intersections."""
    F = sorted(F)
    n = len(F)
    Fset = set(F)
    w = sum(-1 if (S.bit_count() & 1) else 1 for S in F)
    lower = abs(w)
    edges = fiber_edges(F, m)

    # A clause c is redundant at pinned assignment `key` iff its violation
    # pins are contained in key; then F is upward closed under adding c.
    candidates = [i for i in range(m)
                  if partial_subset(clause_pins[i], key)]

    # Rule 1: pivot_first = smallest redundant clause at key.
    c_first = candidates[0] if candidates else None
    pf_pairs, pf_crit = pivot_matching(F, c_first, Fset)
    pf_pm = build_pair_map(pf_pairs)
    pf = {
        "k": len(pf_crit),
        "acyclic": is_acyclic(F, edges, pf_pm),
        "critical": pf_crit,
    }

    # Rule 2: pivot_best = redundant clause toggling the most cells.
    best_c = None
    best_lack = -1
    for c in candidates:
        lack = sum(1 for S in F if not (S & (1 << c)))
        if lack > best_lack:
            best_lack = lack
            best_c = c
    pb_pairs, pb_crit = pivot_matching(F, best_c, Fset)
    pb_pm = build_pair_map(pb_pairs)
    pb = {
        "k": len(pb_crit),
        "acyclic": is_acyclic(F, edges, pb_pm),
        "critical": pb_crit,
    }

    # Rules 3,4: deterministic greedy edge matchings (lex asc / size desc).
    rules = {"pivot_first": pf, "pivot_best": pb}
    for name, kind in (("greedy_asc", "asc"), ("greedy_desc", "desc")):
        gp, gc = greedy_matching(F, edges, kind)
        gpm = build_pair_map(gp)
        rules[name] = {
            "k": len(gc),
            "acyclic": is_acyclic(F, edges, gpm),
            "critical": gc,
        }

    # Exact minimum unmatched count.  Any IE-compatible matching leaves
    # unmatched sign-sum w, so lower=|w|.  If a pivot rule meets it, optimal.
    ex_k = pb["k"]
    ex_pairs = pb_pairs
    ex_crit = pb_crit
    ex_exact = (ex_k == lower)
    ex_nodes = 0
    if not ex_exact:
        ex_k, ex_exact, ex_nodes, ex_pairs, ex_crit = \
            exact_min_acyclic_matching(F, edges, w, lower, pb_pairs, pb_crit,
                                       pb["k"])
    exact = {
        "k": ex_k,
        "exact": ex_exact,
        "nodes": ex_nodes,
        "critical": ex_crit,
        "lower": lower,
    }
    return {
        "n": n, "w": w, "lower": lower,
        "rules": rules,
        "exact": exact,
        "candidate_pivots": len(candidates),
    }


# ---------------------------------------------------------------------------
# Full analysis for one scenario and one pin Q
# ---------------------------------------------------------------------------

def analyze(sc, Q, run_matching=True):
    b = sc.b
    m = sc.m
    fibers = defaultdict(list)
    for mask, p in enumerate(sc.subset_pins):
        if p is None:
            continue
        pp = merge_partial(p, Q)
        if pp is None:
            continue
        sign = -1 if (mask.bit_count() & 1) else 1
        fibers[pp].append(mask)

    # bruted force valid assignments in pinned cube
    valid_list = sc.brute_force_valid(Q)
    N_bf = len(valid_list)

    D = len(fibers)
    consistent_subsets = sum(len(v) for v in fibers.values())
    raw_subsets = 1 << m
    inconsistent_subsets = raw_subsets - consistent_subsets

    # fiber weights / contributions
    weights = {}
    contribs = {}
    N_IE = 0
    sum_abs_w = 0
    sum_abs_contrib = 0
    nonzero_w = 0
    fiber_sizes = []
    for key, cells in fibers.items():
        w = sum(-1 if (S.bit_count() & 1) else 1 for S in cells)
        mag = 1 << (b - partial_size(key))
        weights[key] = w
        contribs[key] = w * mag
        N_IE += w * mag
        sum_abs_w += abs(w)
        sum_abs_contrib += abs(w) * mag
        if w != 0:
            nonzero_w += 1
        fiber_sizes.append(len(cells))

    result = {
        "Q": Q,
        "raw_subsets": raw_subsets,
        "consistent_subsets": consistent_subsets,
        "inconsistent_subsets": inconsistent_subsets,
        "D": D,
        "nonzero_w": nonzero_w,
        "sum_abs_w": sum_abs_w,
        "sum_abs_contrib": sum_abs_contrib,
        "max_fiber": max(fiber_sizes) if fiber_sizes else 0,
        "fiber_sizes": sorted(fiber_sizes),
        "N_IE": N_IE,
        "N_bf": N_bf,
        "match_count": (N_IE == N_bf),
        "valid_masks": valid_list,
    }
    if not run_matching:
        return result

    # matching per fiber
    rule_names = ["pivot_first", "pivot_best", "greedy_asc", "greedy_desc"]
    rule_K = {r: 0 for r in rule_names}
    rule_acyclic = {r: True for r in rule_names}
    rule_contrib = {r: 0 for r in rule_names}
    rule_crit = {r: [] for r in rule_names}

    K_exact_sum = 0
    K_exact_all = True
    exact_nodes = 0
    exact_crit = []
    exact_contrib = 0
    max_exact_fiber_unsolved = 0
    fiber_reports = []

    for key in sorted(fibers.keys(), key=lambda p: (partial_size(p), p)):
        cells = fibers[key]
        mag = 1 << (b - partial_size(key))
        fr = match_fiber(cells, key, sc.clause_pins, m)
        fiber_reports.append((key, fr))
        for r in rule_names:
            info = fr["rules"][r]
            rule_K[r] += info["k"]
            rule_acyclic[r] = rule_acyclic[r] and info["acyclic"]
            s = sum((-1 if (S.bit_count() & 1) else 1) for S in info["critical"])
            rule_contrib[r] += s * mag
            if r in ("pivot_best", "pivot_first"):
                for S in info["critical"][:8]:
                    if len(rule_crit[r]) < 8:
                        rule_crit[r].append(S)
        ex = fr["exact"]
        K_exact_sum += ex["k"]
        exact_nodes += ex["nodes"]
        if not ex["exact"]:
            K_exact_all = False
            max_exact_fiber_unsolved = max(max_exact_fiber_unsolved, fr["n"])
        s = sum((-1 if (S.bit_count() & 1) else 1) for S in ex["critical"])
        exact_contrib += s * mag
        for S in ex["critical"][:8]:
            if len(exact_crit) < 8:
                exact_crit.append(S)

    result.update({
        "rule_K": rule_K,
        "rule_acyclic": rule_acyclic,
        "rule_contrib": rule_contrib,
        "rule_crit": rule_crit,
        "rule_sums_match": {r: (rule_contrib[r] == N_IE)
                            for r in rule_names},
        "K_exact": K_exact_sum,
        "K_exact_all": K_exact_all,
        "K_lower_sum_abs_w": sum_abs_w,
        "exact_contrib": exact_contrib,
        "exact_contrib_match": (exact_contrib == N_IE),
        "exact_crit": exact_crit,
        "exact_nodes": exact_nodes,
        "max_exact_fiber_unsolved": max_exact_fiber_unsolved,
        "fiber_reports": fiber_reports,
    })
    return result


# ---------------------------------------------------------------------------
# Reporting
# ---------------------------------------------------------------------------

def fmt_masks(ms):
    return "[" + ", ".join(str(x) for x in ms) + "]"


def main():
    print("=" * 78)
    print("DISCRETE MORSE / INCLUSION-EXCLUSION TINY STUDY")
    print("=" * 78)
    print("command: python discrete_morse_toy.py")
    print(f"python: {sys.version.split()[0]}  platform: {sys.platform}")
    print("scope: exact enumeration of all 2^m clause subsets, m<=12; "
          "IE-compatible matchings per equal-intersection fiber")
    print(f"exact acyclic-search limits: fiber_size<={EXACT_FIBER_MAX}, "
          f"node_cap={EXACT_NODE_CAP}")
    print()

    scenarios = build_scenarios()

    print("=" * 78)
    print("PART A. MAIN RESULTS (no pin Q)")
    print("=" * 78)
    base_results = {}
    for sc in scenarios:
        res = analyze(sc, (0, 0), run_matching=True)
        base_results[sc.name] = res
        print(f"--- {sc.name}  [{sc.kind}] ---")
        print(f"  desc: {sc.description}")
        print(f"  b={sc.b} vars, m={sc.m} clauses, raw_subsets=2^m={res['raw_subsets']}")
        print(f"  clause lengths: {[len(c) for c in sc.clauses]}")
        print(f"  consistent_subsets={res['consistent_subsets']} "
              f"inconsistent_subsets={res['inconsistent_subsets']}")
        print(f"  distinct_intersections D={res['D']}, "
              f"nonzero_weight_fibers={res['nonzero_w']}, "
              f"max_fiber_size={res['max_fiber']}")
        if res["D"] <= 20:
            print(f"  fiber_sizes={res['fiber_sizes']}")
        else:
            fs = res["fiber_sizes"]
            print(f"  fiber_sizes: min={fs[0]}, median={fs[len(fs)//2]}, "
                  f"max={fs[-1]} (D={len(fs)})")
        print(f"  sum|w(p)|={res['sum_abs_w']}, "
              f"sum|w(p)|*2^(b-|p|)={res['sum_abs_contrib']}")
        print(f"  N_valid: IE={res['N_IE']}, brute_force={res['N_bf']}, "
              f"match={res['match_count']}")
        print(f"  critical cells: exact_min={res['K_exact']} "
              f"(exact_all={res['K_exact_all']}), "
              f"lower_bound=sum|w|={res['K_lower_sum_abs_w']}")
        print(f"  public rules K: pivot_first={res['rule_K']['pivot_first']} "
              f"(acyclic={res['rule_acyclic']['pivot_first']}), "
              f"pivot_best={res['rule_K']['pivot_best']} "
              f"(acyclic={res['rule_acyclic']['pivot_best']}), "
              f"greedy_asc={res['rule_K']['greedy_asc']} "
              f"(acyclic={res['rule_acyclic']['greedy_asc']}), "
              f"greedy_desc={res['rule_K']['greedy_desc']} "
              f"(acyclic={res['rule_acyclic']['greedy_desc']})")
        print(f"  critical contribution sums vs IE: exact={res['exact_contrib']} "
              f"(match={res['exact_contrib_match']}), "
              f"rule_sums_match={res['rule_sums_match']}")
        print(f"  exact critical masks (first<=8): {fmt_masks(res['exact_crit'])}")
        print(f"  exact DFS nodes={res['exact_nodes']}, "
              f"unsolved_fiber_max_size={res['max_exact_fiber_unsolved']}")
        print()

    print("=" * 78)
    print("PART B. SCALAR-PREFIX / PIN STABILITY")
    print("=" * 78)
    print("(each row conditions the same formula on pin Q; "
          "pins are not added as extra clauses)")
    pin_summary = {}
    for sc in scenarios:
        rows = []
        for label, Q in sc.pins:
            rr = analyze(sc, Q, run_matching=True)
            rows.append((label, Q, rr))
            print(f"{sc.name} | pin={label:<24} | cells={rr['consistent_subsets']:>4} "
                  f"D={rr['D']:>3} nz={rr['nonzero_w']:>3} "
                  f"K_exact={rr['K_exact']:>3}(all={int(rr['K_exact_all'])}) "
                  f"K_pb={rr['rule_K']['pivot_best']:>3} "
                  f"K_ga={rr['rule_K']['greedy_asc']:>3} "
                  f"(ac={int(rr['rule_acyclic']['greedy_asc'])}) "
                  f"N_IE={rr['N_IE']:>4} N_bf={rr['N_bf']:>4} "
                  f"ok={int(rr['match_count'] and rr['exact_contrib_match'])}")
        Ds = [r[2]["D"] for r in rows]
        Ks = [r[2]["K_exact"] for r in rows]
        Ns = [r[2]["N_IE"] for r in rows]
        pin_summary[sc.name] = (min(Ds), max(Ds), min(Ks), max(Ks),
                                min(Ns), max(Ns), len(rows))
        print(f"  SUMMARY {sc.name}: variants={len(rows)}, "
              f"D_range={min(Ds)}..{max(Ds)}, K_exact_range={min(Ks)}..{max(Ks)}, "
              f"N_valid_range={min(Ns)}..{max(Ns)}")
        print()

    print("=" * 78)
    print("PART C. CROSS-INSTANCE CHECKS / AGGREGATES")
    print("=" * 78)
    all_base_ok = all(r["match_count"] and r["exact_contrib_match"]
                      and all(r["rule_sums_match"].values())
                      for r in base_results.values())
    all_pins_ok = True
    for sc in scenarios:
        for label, Q in sc.pins:
            rr = analyze(sc, Q, run_matching=True)
            if not (rr["match_count"] and rr["exact_contrib_match"]):
                all_pins_ok = False
    all_pivots_acyclic = all(
        r["rule_acyclic"]["pivot_first"] and r["rule_acyclic"]["pivot_best"]
        for r in base_results.values())
    any_greedy_cyclic = any(
        (not r["rule_acyclic"]["greedy_asc"]) or
        (not r["rule_acyclic"]["greedy_desc"])
        for r in base_results.values())
    print(f"all base witness counts match brute force and critical sums: {all_base_ok}")
    print(f"all pinned witness counts match brute force and critical sums: {all_pins_ok}")
    print(f"pivot rules acyclic on all base fibers: {all_pivots_acyclic}")
    print(f"any base greedy rule cyclic (not a valid DM matching): {any_greedy_cyclic}")
    # Aggregate exact-search usage over all base + pin runs.
    total_runs = 0
    dfs_runs = 0
    total_dfs_nodes = 0
    max_unsolved = 0
    any_not_exact = False
    for sc in scenarios:
        for label, Q in sc.pins:
            rr = analyze(sc, Q, run_matching=True)
            total_runs += 1
            if rr["exact_nodes"] > 0:
                dfs_runs += 1
            total_dfs_nodes += rr["exact_nodes"]
            max_unsolved = max(max_unsolved, rr["max_exact_fiber_unsolved"])
            if not rr["K_exact_all"]:
                any_not_exact = True
    print(f"base+pin runs={total_runs}; runs where exact DFS search ran={dfs_runs}; "
          f"total exact DFS nodes={total_dfs_nodes}; max unsolved fiber size={max_unsolved}; "
          f"any exact flag false={any_not_exact}")
    # exact vs pivot_best comparisons over all pin runs
    gaps = []
    for sc in scenarios:
        for label, Q in sc.pins:
            rr = analyze(sc, Q, run_matching=True)
            for r in ("pivot_first", "greedy_asc", "greedy_desc"):
                if rr["rule_K"][r] != rr["K_exact"]:
                    gaps.append((sc.name, label, r, rr["rule_K"][r],
                                 rr["K_exact"], rr["rule_K"]["pivot_best"]))
    print(f"base+pin runs where a deterministic rule differs from exact K: "
          f"{len(gaps)}")
    for g in gaps[:20]:
        print(f"  gap: {g[0]} pin={g[1]} rule={g[2]} K_rule={g[3]} "
              f"K_exact={g[4]} K_pivot_best={g[5]}")
    # Economic illustration: raw subset discovery vs distinct intersections.
    print("discovery-cost ratios (raw subsets 2^m vs distinct intersections D):")
    for name, r in base_results.items():
        sc = next(s for s in scenarios if s.name == name)
        ratio = r["raw_subsets"] / r["D"] if r["D"] else float("inf")
        print(f"  {name}: 2^m={r['raw_subsets']}, D={r['D']}, "
              f"2^m/D={ratio:.1f}, K_exact={r['K_exact']}")

    elapsed = time.perf_counter() - START_TIME
    print()
    print(f"runtime_seconds = {elapsed:.3f}")
    print("END OF OUTPUT")


if __name__ == "__main__":
    main()
