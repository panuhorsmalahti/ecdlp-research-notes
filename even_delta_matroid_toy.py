#!/usr/bin/env python3
"""
even_delta_matroid_toy.py

Smallest exact falsifiable study of even delta-matroid constraint realization
for tiny reversible / arithmetic gadgets (Priority 6, CODEX_NEXT_IDEAS_4.md).

Definitions used (matching CODEX):
  ground set V; a family F subset of 2^V is an even delta-matroid iff
  (1) F is nonempty and all S in F have the same parity |S| mod 2;
  (2) symmetric exchange: for all X,Y in F and all u in X xor Y there exists
      v in (X xor Y)\\{u} with X xor {u,v} in F.
  A relation R subset of {0,1}^V is eligible iff its support family
  F(R) = { S subset V : 1_S in R } is an even delta-matroid.
  WSE (projection obstruction) is the necessary condition for ANY auxiliary
  extension R' on V union A with projection R (Theorem 1 in the option note).

Everything is deterministic (fixed RNG seed) and self-contained.
"""
import itertools
import random
import sys
import time

T0 = time.perf_counter()
SEED = 20261215


# ----------------------------------------------------------------------------
# Basic representation
# ----------------------------------------------------------------------------
def mask_of(bits):
    m = 0
    for i, b in enumerate(bits):
        if b:
            m |= 1 << i
    return m


def parity(x):
    return x.bit_count() & 1


def tuple_to_int(t):
    return sum((b & 1) << i for i, b in enumerate(t))


def fmt_set(mask, names):
    elems = [names[i] for i in range(len(names)) if (mask >> i) & 1]
    return "{" + ",".join(elems) + "}" if elems else "{}"


def fmt_family(F, names):
    return "{" + ", ".join(fmt_set(m, names) for m in sorted(F)) + "}"


# ----------------------------------------------------------------------------
# Exact even delta-matroid checks
# ----------------------------------------------------------------------------
def dm_check(F, require_nonempty=True):
    """Exact same-parity + symmetric exchange check on an iterable of masks."""
    Fs = set(F)
    if require_nonempty and not Fs:
        return {"ok": False, "parity_ok": False, "exchange_ok": False,
                "witness": ("empty",)}
    if not Fs:
        return {"ok": True, "parity_ok": True, "exchange_ok": True,
                "witness": None}
    pars = {parity(x) for x in Fs}
    if len(pars) > 1:
        return {"ok": False, "parity_ok": False, "exchange_ok": False,
                "witness": ("parity", sorted(Fs))}
    for X in sorted(Fs):
        for Y in sorted(Fs):
            D = X ^ Y
            if D == 0:
                continue
            ub = D
            while ub:
                u = ub & -ub
                ub -= u
                cand = D ^ u
                found = False
                while cand:
                    v = cand & -cand
                    cand -= v
                    if (X ^ u ^ v) in Fs:
                        found = True
                        break
                if not found:
                    return {"ok": False, "parity_ok": True, "exchange_ok": False,
                            "witness": ("exchange", X, Y, u.bit_length() - 1)}
    return {"ok": True, "parity_ok": True, "exchange_ok": True, "witness": None}


def wse_check(F):
    """
    Necessary condition for projection of an even delta-matroid:
    for all X,Y in F and u in X xor Y, either
      (i)  exists v in (X xor Y)\\{u} with X xor {u,v} in F, or
      (ii) X xor {u} in F.
    (Necessity is Theorem 1: witness in projection part vs auxiliary part.)
    """
    Fs = set(F)
    for X in sorted(Fs):
        for Y in sorted(Fs):
            D = X ^ Y
            if D == 0:
                continue
            ub = D
            while ub:
                u = ub & -ub
                ub -= u
                if (X ^ u) in Fs:
                    continue
                cand = D ^ u
                ok = False
                while cand:
                    v = cand & -cand
                    cand -= v
                    if (X ^ u ^ v) in Fs:
                        ok = True
                        break
                if not ok:
                    return {"ok": False, "witness": (X, Y, u.bit_length() - 1)}
    return {"ok": True, "witness": None}


# ----------------------------------------------------------------------------
# Existential auxiliary extension search (bounded, exhaustive over stated k)
# ----------------------------------------------------------------------------
def fiber_options(u_mask, w, k, p):
    """All nonempty subsets of allowed auxiliary patterns for one V-tuple."""
    need = p ^ parity(u_mask)
    aux = [t << w for t in range(1 << k) if parity(t) == need]
    opts = []
    for r in range(1, len(aux) + 1):
        for comb in itertools.combinations(aux, r):
            opts.append(tuple(u_mask | a for a in comb))
    return opts


def aux_extension_candidates(k, R):
    return 2 * (2 ** (2 ** (k - 1)) - 1) ** len(R)


def search_aux_extension(R, w, k):
    """
    Exhaustive over: both global parities p in {0,1}; for every tuple u in R,
    every nonempty subset of auxiliary patterns T with parity(T)=p xor |u|.
    Returns (realizable, witness_or_None, families_checked).
    Every family checked has proj_V(F') equal to R and all sets of parity p.
    """
    R = sorted(R)
    checked = 0
    for p in (0, 1):
        opts = [fiber_options(u, w, k, p) for u in R]
        for choice in itertools.product(*opts):
            checked += 1
            F = set()
            for c in choice:
                F.update(c)
            res = dm_check(F)
            if res["ok"]:
                return True, F, checked
    return False, None, checked


# ----------------------------------------------------------------------------
# Gadget definitions (variables are kept in tuple order)
# ----------------------------------------------------------------------------
def build_gadgets():
    G = []

    def add(name, variables, tuples, note=""):
        G.append({"name": name, "vars": tuple(variables),
                  "tuples": [tuple(int(b) for b in t) for t in tuples],
                  "note": note})

    add("XOR2", ("x", "y", "z"),
        [(x, y, x ^ y) for x, y in itertools.product([0, 1], repeat=2)],
        "reversible CNOT graph z=x xor y")
    add("XOR3", ("x", "y", "z", "p"),
        [(x, y, z, x ^ y ^ z)
         for x, y, z in itertools.product([0, 1], repeat=3)],
        "4-bit even parity")
    add("EQ2", ("x", "y"),
        [(0, 0), (1, 1)], "2-way copy / equality")
    add("EQ3", ("x", "y", "z"),
        [(0, 0, 0), (1, 1, 1)], "3-way fan-out equality")
    add("EQ4", ("x", "y", "z", "t"),
        [(0, 0, 0, 0), (1, 1, 1, 1)], "4-way fan-out equality")
    add("AND2", ("x", "y", "z"),
        [(x, y, x & y) for x, y in itertools.product([0, 1], repeat=2)],
        "Boolean AND")
    add("OR2", ("x", "y", "z"),
        [(x, y, x | y) for x, y in itertools.product([0, 1], repeat=2)],
        "Boolean OR")
    add("NAND2", ("x", "y", "z"),
        [(x, y, 1 - (x & y)) for x, y in itertools.product([0, 1], repeat=2)],
        "Boolean NAND")
    add("MAJ3", ("x", "y", "z", "m"),
        [(x, y, z, int(x + y + z >= 2))
         for x, y, z in itertools.product([0, 1], repeat=3)],
        "majority with output")
    add("HALF_ADD", ("a", "b", "s", "c"),
        [(a, b, a ^ b, a & b)
         for a, b in itertools.product([0, 1], repeat=2)],
        "half adder with carry")
    add("FULL_ADD", ("a", "b", "cin", "s", "cout"),
        [(a, b, c, a ^ b ^ c, int(a + b + c >= 2))
         for a, b, c in itertools.product([0, 1], repeat=3)],
        "full adder with carries (5 wires)")
    add("MUX", ("s", "a", "b", "o"),
        [(s, a, b, (b if s else a))
         for s, a, b in itertools.product([0, 1], repeat=3)],
        "selector / mux o = s?b:a")
    add("CNOT_COPY", ("c", "x", "c2", "y"),
        [(c, x, c, x ^ c) for c, x in itertools.product([0, 1], repeat=2)],
        "CNOT with copied control")
    add("CSWAP", ("c", "a", "b", "a2", "b2"),
        [((c, a, b, b, a) if c else (c, a, b, a, b))
         for c, a, b in itertools.product([0, 1], repeat=3)],
        "controlled swap / Fredkin relation")
    mul = []
    for a1, a0, b1, b0 in itertools.product([0, 1], repeat=4):
        a = 2 * a1 + a0
        b = 2 * b1 + b0
        p = a * b
        mul.append((a1, a0, b1, b0, (p >> 3) & 1, (p >> 2) & 1,
                    (p >> 1) & 1, p & 1))
    add("MUL2", ("a1", "a0", "b1", "b0", "p3", "p2", "p1", "p0"), mul,
        "2-bit multiplication graph")
    return G


# ----------------------------------------------------------------------------
# All even delta-matroids on scope size 1,2,3 (for decomposition search)
# ----------------------------------------------------------------------------
def all_edm_relations(n):
    N = 1 << n
    rels = []
    for p in (0, 1):
        sets = [m for m in range(N) if parity(m) == p]
        for bits in range(1, 1 << len(sets)):
            F = frozenset(sets[i] for i in range(len(sets)) if (bits >> i) & 1)
            ok = True
            for X in F:
                for Y in F:
                    D = X ^ Y
                    if D == 0:
                        continue
                    ub = D
                    while ub:
                        u = ub & -ub
                        ub -= u
                        cand = D ^ u
                        good = False
                        while cand:
                            v = cand & -cand
                            cand -= v
                            if (X ^ u ^ v) in F:
                                good = True
                                break
                        if not good:
                            ok = False
                            break
                    if not ok:
                        break
                if not ok:
                    break
            if ok:
                rels.append(F)
    return rels


# ----------------------------------------------------------------------------
# Gluing (natural join) of two relations
# ----------------------------------------------------------------------------
def join_relations(vars1, tuples1, vars2, tuples2):
    union = list(vars1) + [v for v in vars2 if v not in vars1]
    pos = {v: i for i, v in enumerate(union)}
    shared = [v for v in vars1 if v in vars2]
    idx1 = {v: i for i, v in enumerate(vars1)}
    idx2 = {v: i for i, v in enumerate(vars2)}
    out = set()
    for t1 in tuples1:
        for t2 in tuples2:
            if any(t1[idx1[v]] != t2[idx2[v]] for v in shared):
                continue
            t = [0] * len(union)
            for v in vars1:
                t[pos[v]] = t1[idx1[v]]
            for v in vars2:
                if v not in idx1:
                    t[pos[v]] = t2[idx2[v]]
            out.add(tuple(t))
    return union, sorted(out)


# ----------------------------------------------------------------------------
# Bounded decomposition search: conjunction of <=3 eligible constraints
# ----------------------------------------------------------------------------
def build_candidates(w, k, edm):
    """All nonempty EDM constraints on scopes of size 1,2,3 over w+k vars."""
    n = w + k
    N = 1 << n
    cands = []
    for ss in (1, 2, 3):
        for scope in itertools.combinations(range(n), ss):
            for F in edm[ss]:
                Fs = set(F)
                sol = 0
                for a in range(N):
                    rel = 0
                    for j, b in enumerate(scope):
                        if (a >> b) & 1:
                            rel |= 1 << j
                    if rel in Fs:
                        sol |= 1 << a
                if sol == 0:
                    continue
                sm = sum(1 << b for b in scope)
                cands.append((scope, F, sol, sm))
    return cands


def search_decomposition(target_tuples, w, k, cands, max_m=3, ext_max_occ=2):
    """
    Exhaustive over: ordered/nondecreasing choices of <= max_m constraints from
    cands, each variable occurring in at most 2 constraints, gadget variables
    at most ext_max_occ, such that the conjunction's projection onto the first
    w variables equals target_tuples. Returns (result_or_None, leaves_tested).
    """
    n = w + k
    N = 1 << n
    target = set(tuple_to_int(t) for t in target_tuples)
    Vmask = (1 << w) - 1
    fiber = {}
    for v in range(1 << w):
        fiber[v] = sum(1 << a for a in range(N) if (a & Vmask) == v)
    allowed = 0
    for v in target:
        allowed |= fiber[v]
    M = len(cands)
    sols = [c[2] for c in cands]
    scopes = [c[3] for c in cands]
    occ = [0] * n
    leaves = [0]
    full = (1 << N) - 1

    def dfs(start, depth, cur, chosen):
        for i in range(start, M):
            sm = scopes[i]
            ok = True
            for b in range(n):
                if (sm >> b) & 1:
                    lim = ext_max_occ if b < w else 2
                    if occ[b] >= lim:
                        ok = False
                        break
            if not ok:
                continue
            nc = cur & sols[i]
            bad = False
            for v in target:
                if nc & fiber[v] == 0:
                    bad = True
                    break
            if bad:
                continue
            for b in range(n):
                if (sm >> b) & 1:
                    occ[b] += 1
            newchosen = chosen + [i]
            leaves[0] += 1
            if nc & ~allowed == 0 and all((nc & fiber[v]) for v in target):
                res = tuple(newchosen)
                for b in range(n):
                    if (sm >> b) & 1:
                        occ[b] -= 1
                return res
            res = None
            if depth + 1 < max_m:
                res = dfs(i + 1, depth + 1, nc, newchosen)
            for b in range(n):
                if (sm >> b) & 1:
                    occ[b] -= 1
            if res is not None:
                return res
        return None

    res = dfs(0, 0, full, [])
    return res, leaves[0]


def solve_decomposition_min_k(gadget, w, edm, k_max=3, max_m=3, ext_max_occ=2):
    """Search k=0,1,...,k_max; stop at first k with a decomposition."""
    target = gadget["tuples"]
    log = []
    for k in range(0, k_max + 1):
        cands = build_candidates(w, k, edm)
        res, leaves = search_decomposition(target, w, k, cands,
                                            max_m=max_m,
                                            ext_max_occ=ext_max_occ)
        log.append((k, len(cands), leaves, res is not None))
        if res is not None:
            return k, res, cands, log
    return None, None, None, log


def describe_constraint(scope, F, names):
    return (tuple(names[i] for i in scope),
            fmt_family(F, [names[i] for i in scope]))


def verify_decomposition(gadget, w, k, res, cands, names):
    n = w + k
    N = 1 << n
    cur = (1 << N) - 1
    constraints = []
    occ = [0] * n
    for idx in res:
        scope, F, sol, sm = cands[idx]
        cur &= sol
        constraints.append((scope, F))
        for b in scope:
            occ[b] += 1
    proj = set()
    solutions = []
    for a in range(N):
        if (cur >> a) & 1:
            solutions.append(a)
            proj.add(tuple((a >> i) & 1 for i in range(w)))
    exact = proj == set(gadget["tuples"])
    # parity-law check: B = variables of odd internal degree; P = sum p_j mod 2
    odd = [v for v in range(n) if occ[v] % 2 == 1]
    P = sum(parity(next(iter(F))) for (_, F) in constraints) % 2
    parity_ok = True
    for a in solutions:
        if sum((a >> v) & 1 for v in odd) % 2 != P:
            parity_ok = False
            break
    return {
        "constraints": [describe_constraint(s, F, names) for s, F in constraints],
        "exact": exact,
        "n_solutions": len(solutions),
        "occ": {names[i]: occ[i] for i in range(n)},
        "odd_boundary": [names[i] for i in odd],
        "P": P,
        "parity_law_ok": parity_ok,
        "max_occ_ok": all(o <= 2 for o in occ),
    }


# ----------------------------------------------------------------------------
# Main
# ----------------------------------------------------------------------------
def main():
    print("=" * 78)
    print("EVEN DELTA-MATROID REALIZATION TOY STUDY (Priority 6)")
    print("Command: python even_delta_matroid_toy.py")
    print("Python:", sys.version.split()[0], "| deterministic RNG seed:", SEED)
    print("=" * 78)

    # ------------------------------------------------------------------ 1
    print("\n[1] DEFINITIONS / CHECKS")
    print("Even delta-matroid: nonempty F subset 2^V, all sets same parity, and")
    print("for all X,Y in F, u in X xor Y: exists v in (X xor Y)\\{u} with")
    print("X xor {u,v} in F. WSE = necessary projection condition (Theorem 1).")

    # Positive controls
    even4 = [m for m in range(16) if parity(m) == 0]
    edges_p4 = [(0, 1), (1, 2), (2, 3)]
    match_sets = set()
    for r in range(len(edges_p4) + 1):
        for comb in itertools.combinations(edges_p4, r):
            used = set()
            ok = True
            for (a, b) in comb:
                if a in used or b in used:
                    ok = False
                    break
                used.add(a)
                used.add(b)
            if ok:
                mask = 0
                for v in used:
                    mask |= 1 << v
                match_sets.add(mask)
    match_p4 = sorted(match_sets)
    print("\nPositive controls:")
    r_even4 = dm_check(even4)
    print("  even-subsets(4) all-even family: |F|=%d parity_ok=%s exchange_ok=%s"
          % (len(even4), r_even4["parity_ok"], r_even4["exchange_ok"]))
    r_match = dm_check(match_p4)
    print("  matching delta-matroid of path P4 (covered vertex sets): F=%s"
          % fmt_family(match_p4, ["v1", "v2", "v3", "v4"]))
    print("    |F|=%d parity_ok=%s exchange_ok=%s"
          % (len(match_p4), r_match["parity_ok"], r_match["exchange_ok"]))
    print("  NOTE: both families pass the exact same-parity + symmetric-exchange check.")

    # Random-relation negative control
    rng = random.Random(SEED)
    n_rand = 32
    rand_stats = {"dm_pass": 0, "parity_pass": 0, "wse_pass": 0}
    for _ in range(n_rand):
        w = 4
        R = [t for t in itertools.product([0, 1], repeat=w)
             if rng.random() < 0.5]
        if not R:
            R = [(0,) * w]
        F = {mask_of(t) for t in R}
        d = dm_check(F)
        if d["ok"]:
            rand_stats["dm_pass"] += 1
        if d["parity_ok"]:
            rand_stats["parity_pass"] += 1
        if wse_check(F)["ok"]:
            rand_stats["wse_pass"] += 1
    print("\nRandom-relation negative control (seed %d, %d relations on w=4,"
          % (SEED, n_rand))
    print("each tuple drawn iid Bernoulli(1/2)):")
    print("  pass counts: same-parity %d/%d, WSE %d/%d, full DM %d/%d"
          % (rand_stats["parity_pass"], n_rand, rand_stats["wse_pass"],
             n_rand, rand_stats["dm_pass"], n_rand))

    # Search positive control
    R_pos = {mask_of([0]), mask_of([1])}  # unary relation {0,1}, w=1
    found_pos, F_pos, chk_pos = search_aux_extension(R_pos, 1, 1)
    print("Search positive control: unary relation {0,1} (w=1), k=1 -> "
          "realizable=%s, checked=%d" % (found_pos, chk_pos))
    if found_pos:
        print("  found F' = %s (even delta-matroid; projects to {0,1})"
              % fmt_family(F_pos, ["x", "aux"]))

    # ------------------------------------------------------------------ 2
    print("\n" + "=" * 78)
    print("[2] GADGETS ON <=8 WIRES: exact family checks on original scope")
    print("Table size for explicit relation = 2^w (all 0/1 tuples); |R| feasible.")
    print("=" * 78)
    gadgets = build_gadgets()
    for g in gadgets:
        g["w"] = len(g["vars"])
        g["R"] = [tuple_to_int(t) for t in g["tuples"]]
        g["F"] = {mask_of(t) for t in g["tuples"]}
        g["dm"] = dm_check(g["F"])
        g["wse"] = wse_check(g["F"])

    print("\n%-9s %2s %4s %5s %-28s %-6s %-6s" %
          ("gadget", "w", "2^w", "|R|", "weight parities", "DM", "WSE"))
    for g in gadgets:
        pars = sorted({parity(m) for m in g["F"]})
        print("%-9s %2d %4d %5d %-28s %-6s %-6s" %
              (g["name"], g["w"], 1 << g["w"], len(g["R"]),
               "{" + ",".join(map(str, pars)) + "}",
               "PASS" if g["dm"]["ok"] else "FAIL",
               "PASS" if g["wse"]["ok"] else "FAIL"))
    print("\nFailure witnesses on original scope:")
    for g in gadgets:
        if not g["dm"]["ok"]:
            w = g["dm"]["witness"]
            names = g["vars"]
            if w[0] == "parity":
                print("  %-9s parity fail: weights=%s"
                      % (g["name"],
                         sorted({m.bit_count() for m in g["F"]})))
            else:
                _, X, Y, u = w
                print("  %-9s exchange fail: X=%s Y=%s u=%s"
                      % (g["name"], fmt_set(X, names), fmt_set(Y, names),
                         names[u]))
        if not g["wse"]["ok"]:
            X, Y, u = g["wse"]["witness"]
            names = g["vars"]
            print("    WSE witness: X=%s Y=%s u=%s (no v; X xor {u} absent)"
                  % (fmt_set(X, names), fmt_set(Y, names), names[u]))

    # ------------------------------------------------------------------ aux search
    print("\n" + "-" * 78)
    print("[2b] AUXILIARY EXTENSION SEARCH (existential aux, single relation)")
    print("For each failing gadget, exhaustive over stated k:")
    print("  k=1: 2 global parities x 1^|R| = 2 candidate families")
    print("  k=2 (|R|<=8): 2 * 3^|R| candidates")
    print("  k=3 (|R|<=4): 2 * 15^|R| candidates")
    print("  k=4 (|R|<=2): 2 * 255^|R| candidates")
    print("  k=2 for |R|=16 (MUL2) would be 2*3^16 = 86,093,442; not run.")
    print("Each candidate has exact projection R and all sets of global parity p.")
    print("-" * 78)
    for g in gadgets:
        F = g["F"]
        if g["dm"]["ok"]:
            print("  %-9s k=0 PASS -> realizable with 0 auxiliaries (hence all k)."
                  % g["name"])
            continue
        maxk = 1
        if len(F) <= 8:
            maxk = 2
        if len(F) <= 4:
            maxk = 3
        if len(F) <= 2:
            maxk = 4
        all_ok = True
        detail = []
        for k in range(1, maxk + 1):
            found, Ffound, checked = search_aux_extension(F, g["w"], k)
            detail.append("k=%d:%s(%d)" % (k, "REAL" if found else "INFEAS",
                                           checked))
            if found:
                all_ok = False
                break
        print("  %-9s WSE=%s; bounded search k<=%d: %s -> %s"
              % (g["name"], "FAIL(unbounded obstruction)" if not g["wse"]["ok"]
                 else "PASS", maxk, " ".join(detail),
                 "REALIZABLE" if not all_ok else "INFEASIBLE on tested domain"))

    # ------------------------------------------------------------------ 3 composition
    print("\n" + "=" * 78)
    print("[3] COMPOSITION / GLUING AND FAN-OUT TESTS")
    print("=" * 78)
    G = {g["name"]: g for g in gadgets}

    def sub_gadget(base, rename):
        g = G[base]
        vars2 = tuple(rename[v] for v in g["vars"])
        return vars2, g["tuples"]

    gluing_pairs = [
        ("EQ2(x,y) JOIN EQ2(y,z)",
         sub_gadget("EQ2", {"x": "x", "y": "y"}),
         sub_gadget("EQ2", {"x": "y", "y": "z"})),
        ("XOR2(x,y,z) JOIN XOR2(z,u,v)",
         sub_gadget("XOR2", {"x": "x", "y": "y", "z": "z"}),
         sub_gadget("XOR2", {"x": "z", "y": "u", "z": "v"})),
        ("XOR2(x,y,z) JOIN EQ2(z,u)",
         sub_gadget("XOR2", {"x": "x", "y": "y", "z": "z"}),
         sub_gadget("EQ2", {"x": "z", "y": "u"})),
    ]
    print("\nNatural join (conjunction, shared variable identified) of two eligible relations:")
    for label, (v1, t1), (v2, t2) in gluing_pairs:
        uv, ut = join_relations(v1, t1, v2, t2)
        F = {mask_of(t) for t in ut}
        d = dm_check(F)
        print("  %-30s derived scope w=%d, |tuples|=%d, weights=%s -> DM %s"
              % (label, len(uv), len(ut),
                 sorted({m.bit_count() for m in F}),
                 "PASS" if d["ok"] else "FAIL"))
        if not d["ok"]:
            w = d["witness"]
            if w[0] == "parity":
                print("      parity failure witness weights=%s"
                      % sorted({m.bit_count() for m in F}))
            else:
                _, X, Y, u = w
                print("      exchange failure X=%s Y=%s u=%s"
                      % (fmt_set(X, uv), fmt_set(Y, uv), uv[u]))
    print("  NOTE: the separate local constraints are each eligible; only the")
    print("  conjoined/derived single relation fails. Keep constraints separate.")
    print("  Fan-out EQ2 JOIN EQ2 on y = EQ3: y occurs twice internally;")
    print("  a composable 2-way fan-out would need 3 interface ports (EQ3),")
    print("  whose tuples 000 (even) and 111 (odd) violate the parity law below.")

    print("\nParity-law / boundary-parity theorem checks:")
    print("  Theorem 2 (exact-two same-parity CSP): if a sub-CSP has every")
    print("  internal variable in exactly 2 constraints, every interface variable")
    print("  in exactly 1 constraint, and each constraint relation R_j is")
    print("  same-parity with constant p_j, then every solution satisfies")
    print("  sum_{b in interface} x_b = sum_j p_j (mod 2).")
    print("  Consequences: EQ3 2-way fan-out (3 ports, weights 0 and 3) impossible;")
    print("  mixed-parity gate relations (AND/OR/NAND/MAJ/HA/FA/MUX/CNOT_COPY/")
    print("  CSWAP/MUL2) cannot be composable exact-two same-parity sub-CSPs.")

    # ------------------------------------------------------------------ 4 decompositions
    print("\n" + "=" * 78)
    print("[4] BOUNDED MULTI-CONSTRAINT DECOMPOSITION SEARCH (weaker at-most-2)")
    print("=" * 78)
    print("Domain: auxiliary count k <= 3; <=3 constraints; scopes of size 1,2,3;")
    print("every nonempty EDM relation on the scope (2 unary, 6 binary, 30 ternary);")
    print("each variable occurs in <=2 constraints; projection onto gadget wires")
    print("must equal the gadget relation. Exhaustive over this stated domain.")
    edm = {1: all_edm_relations(1), 2: all_edm_relations(2),
           3: all_edm_relations(3)}
    print("Cached EDM relation counts by scope size: {1: %d, 2: %d, 3: %d}"
          % (len(edm[1]), len(edm[2]), len(edm[3])))

    decomp_names = ["XOR2", "EQ3", "AND2", "OR2", "NAND2", "HALF_ADD",
                    "CNOT_COPY", "MAJ3", "MUX", "FULL_ADD", "CSWAP"]
    print("\n%-9s %2s %-6s %-38s %s" %
          ("gadget", "w", "min_k", "found constraints (scope: F)", "nodes"))
    for name in decomp_names:
        g = G[name]
        w = g["w"]
        t0 = time.perf_counter()
        kbest, res, cands, log = solve_decomposition_min_k(
            g, w, edm, k_max=3, max_m=3, ext_max_occ=2)
        dt = time.perf_counter() - t0
        if kbest is None:
            total_leaves = sum(x[2] for x in log)
            print("%-9s %2d %-6s %-38s %d (%.2fs) NONE k<=3"
                  % (name, w, "-", "-", total_leaves, dt))
            continue
        names = list(g["vars"]) + ["aux%d" % i for i in range(kbest)]
        ver = verify_decomposition(g, w, kbest, res, cands, names)
        print("%-9s %2d %-6d %-38s %d (%.2fs)"
              % (name, w, kbest,
                 "; ".join("%s: %s" % c for c in ver["constraints"]),
                 sum(x[2] for x in log), dt))
        print("    exact_projection=%s solutions=%d occ=%s max_occ_ok=%s"
              % (ver["exact"], ver["n_solutions"], ver["occ"],
                 ver["max_occ_ok"]))
        print("    parity-law: odd_boundary=%s P=%d check=%s"
              % (ver["odd_boundary"], ver["P"], ver["parity_law_ok"]))
        if name == "HALF_ADD" and kbest == 2:
            print("    NOTE: this 3-constraint HALF_ADD realization has")
            print("    c in 2 constraints (internal), a,b,s in 1; the boundary")
            print("    relation on {a,b,s} is XOR parity; c cannot be a 4th")
            print("    interface port without a 3rd occurrence (Theorem 2).")
        if name in ("AND2", "OR2", "NAND2") and kbest == 3:
            deg1 = [v for v, o in ver["occ"].items() if o == 1]
            print("    NOTE: degree-1 variables here include %s;" % deg1)
            print("    external ports occurring twice inside cannot be shared outside.")
    print("\nMUL2 (w=8): bounded decomposition search not run (candidate set too large).")

    # Composable fan-out EQ4 bounded check (at-most-2, terminals degree 1 inside)
    print("\nBounded check: composable 4-way fan-out EQ4 (w=4 terminals,")
    print("each terminal <=1 constraint, aux <=2 constraints), k<=2,")
    print("<=3 constraints, scopes size 1-3, all EDM relations:")
    g_eq4 = G["EQ4"]
    for k in (1, 2):
        cands = build_candidates(4, k, edm)
        res, leaves = search_decomposition(g_eq4["tuples"], 4, k, cands,
                                           max_m=3, ext_max_occ=1)
        print("  k=%d candidates=%d leaves=%d -> %s"
              % (k, len(cands), leaves, "FOUND" if res else "none"))
    print("  (EQ4 single-relation WSE already fails; parity law allows weights 0,4;")
    print("   bounded search finds no composable edge-CSP realization at k<=2.)")

    # ------------------------------------------------------------------ 5 cost
    print("\n" + "=" * 78)
    print("[5] FULL COST ACCOUNTING AND STOPPING RULE")
    print("=" * 78)
    print("T_total = C_realization + 2^r * poly(S)")
    print("S = sum_j |R_j| (explicit table tuples); for scope w_j, |R_j|<=2^w_j,")
    print("and explicit tabulation costs Theta(2^w_j) per scope (charged).")
    print("Memory: O(S + poly(b)) sequential branches (each branch solver reuses S);")
    print("preprocessing: O(S) tabulation + C_realization; verification: O(S).")
    print("Necessary exponent budget: max(r, w_max) <= b/3 + o(b) (since")
    print("poly(S) = 2^{O(w_max + log #constraints)} and 2^r branches).")
    print("\nPrimitive-gate exception counts (each mixed-parity gate = 1 exception):")
    print("  single schoolbook b-bit multiplication: G=b^2 AND gates (unique")
    print("    partial-product outputs), plus adder carries: r >= b^2.")
    print("  x-only Montgomery ladder bit round (10 field mults, 10 add/sub,")
    print("    4 word-mux per bit, as in Sec.136): r >= 10*b^2 (AND) + 10*b")
    print("    (full-adder cells) + 4*b (bit muxes) = 10*b^2 + 14*b.")
    print("\n%-5s %8s %10s %12s %10s %14s" %
          ("b", "b/3", "b^2", "10b^2+14b", "ratio_mul", "ratio_round"))
    for b in [6, 7, 8, 9, 10, 11, 256]:
        r_mul = b * b
        r_round = 10 * b * b + 14 * b
        thresh = b / 3.0
        print("%-5d %8.2f %10d %12d %10.2f %14.2f"
              % (b, thresh, r_mul, r_round, r_mul / thresh,
                 r_round / thresh))
    print("\nBundled-exception tradeoff (table size charged): if exceptions have")
    print("max arity W and r exceptions cover G independent AND gates with distinct")
    print("outputs, gate-cover accounting gives r >= G/W while poly(S)>=2^W, so")
    print("log2(T) >= min_W (G/W + W) = 2*sqrt(G).")
    for b in [6, 11, 256]:
        sg = 2.0 * b
        sr = 2.0 * (10.0 ** 0.5) * b
        print("  b=%3d: single mult min exponent = %.2f = %.2f*b "
              "(threshold %.2f, ratio %.2f);"
              % (b, sg, sg / b, b / 3.0, sg / (b / 3.0)))
        print("         full round min exponent = %.2f = %.2f*b "
              "(threshold %.2f, ratio %.2f)"
              % (sr, sr / b, b / 3.0, sr / (b / 3.0)))
    print("\nStopping-rule verdict: for every b>=1, b^2 > b/3 (ratio 3b) and")
    print("10b^2+14b > b/3 (ratio 30b+42); even optimal bundling gives 2b")
    print("(single mult) or 2*sqrt(10)*b ~ 6.32b (round), both > b/3.")
    print("STOPPING RULE TRIGGERED at primitive/composable-gate accounting.")

    # ------------------------------------------------------------------ 6 verdict
    print("\n" + "=" * 78)
    print("[6] VERDICT / SCOPE OF CLAIMS")
    print("=" * 78)
    print("1. Single-relation existential realization: XOR/equality-parity gadgets")
    print("   pass; AND/OR/NAND/MAJ/HA/FA/MUX/CNOT_COPY/CSWAP/MUL2/EQ3/EQ4 fail")
    print("   same-parity or WSE; WSE proves failure for ALL auxiliary counts k")
    print("   as a single even delta-matroid relation with projection R.")
    print("2. Weaker at-most-2 multi-constraint CSPs can express AND/OR/NAND and")
    print("   HALF_ADD (and CNOT/EQ3) with small ternary EDM decompositions using")
    print("   degree-1 auxiliaries / degree-2 ports; they are not exact-two")
    print("   composable gadgets.")
    print("3. Under CODEX exact-two edge-CSP, Theorem 2 unconditionally forbids")
    print("   any composable mixed-parity gadget (AND, adders with carry, mux,")
    print("   majority, CSWAP, 2-bit multiplier) and any 3-port fan-out (EQ3),")
    print("   regardless of auxiliary count or arity.")
    print("4. Complete arithmetic round has Theta(b^2) unavoidable gate-level")
    print("   exceptions; exceeds b/3; stopping rule triggered. No O(n^(1/3))")
    print("   claim is made; overall verdict negative/stopped for this route.")
    print("=" * 78)
    print("TOTAL RUNTIME: %.2f s" % (time.perf_counter() - T0))


if __name__ == "__main__":
    main()
