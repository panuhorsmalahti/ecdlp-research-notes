#!/usr/bin/env python3
"""
interval_pairing_toy.py

Smallest falsifiable study of succinct interval-pairing representations of
elliptic translations T_G(P) = P + G on ordinary prime-order prime-field toys
T101, T211, T1009.

All sorted point tables below are DIAGNOSTIC ONLY and explicitly inadmissible
as an algorithmic ordering (they cost Theta(n) memory/time and materialize the
orbit).  No O(n^(1/3)) algorithm is claimed.  The AHT interval-pairing orbit
algorithm is treated as a cited downstream oracle and is NOT implemented; the
small-n component-size checks are exact explicit simulations used only to
validate the reduction/pairing logic.

Run: python interval_pairing_toy.py > interval_pairing_output.txt
"""

import math
import platform
import random
import sys
import time

SEED = 20261215
RANDOM_CONTROL_TRIALS = 40
GENERATOR_SHIFTS = (1, 2, 5)  # G, 2G, 5G (all nonzero mod prime n)

# Public fixtures from the workspace (same as aps_additive_closure_l3_toy.py).
# (name, p, a, b, n, G, fixture_Q)
FIXTURES = [
    ("T101", 101, 59, 6, 107, (78, 4), (28, 28)),
    ("T211", 211, 166, 158, 227, (155, 121), (79, 79)),
    ("T1009", 1009, 1, 14, 1013, (0, 425), (779, 357)),
]

ORDER_NAMES = [
    "scalar_orbit_control",
    "lex_affine_xy",
    "lex_affine_yx",
    "lex_projective_xyz",
    "lex_projective_zyx",
    "morton_xy",
    "slope_external_offcurve",
    "recursive_affine_lines",
]

ORDER_INFO = {
    "scalar_orbit_control": (
        "O(n) group ops + O(n) table (orbit interpolation)",
        "O(1) table lookup; without table = DLP",
        "INADMISSIBLE (enumerates orbit / uses secret scalar order)",
    ),
    "lex_affine_xy": (
        "O(1) key; full materialized sort O(n log n) comparisons, O(n) memory",
        "materialized dict O(1); without table: count curve points in x-prefix ~O(p) or hard point-count",
        "diagnostic sort only; no polylog rank/select supplied",
    ),
    "lex_affine_yx": (
        "O(1) key; full materialized sort O(n log n), O(n) memory",
        "materialized dict O(1); without table: count curve points in y/coordinate cells, no O(1) formula",
        "diagnostic sort only; no polylog rank/select supplied",
    ),
    "lex_projective_xyz": (
        "O(1) key on (x,y,1)/(0,1,0); full sort O(n log n), O(n) memory",
        "materialized dict O(1); without table: coordinate-prefix point count hard",
        "diagnostic sort only; no polylog rank/select supplied",
    ),
    "lex_projective_zyx": (
        "O(1) key on (z,y,x); full sort O(n log n), O(n) memory",
        "materialized dict O(1); without table: coordinate-prefix point count hard",
        "diagnostic sort only; no polylog rank/select supplied",
    ),
    "morton_xy": (
        "O(log p) bit ops per key; full sort O(n log n), O(n) memory",
        "materialized dict O(1); without table: count curve points in Morton prefix box hard",
        "diagnostic sort only; no polylog rank/select supplied",
    ),
    "slope_external_offcurve": (
        "O(log p) field ops incl. one inverse per point; full sort O(n log n), O(n) memory",
        "materialized dict O(1); without table: count curve points in slope wedge (line/character sums) hard",
        "diagnostic sort only; no polylog rank/select supplied",
    ),
    "recursive_affine_lines": (
        "O(log n) field ops per key (depth ceil(log2 n)); full sort O(n log n), O(n) memory",
        "materialized dict O(1); without table: count curve points in line-arrangement cell hard",
        "diagnostic sort only; no polylog rank/select supplied",
    ),
}


def point_add(P, Q, p, a):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = (3 * x1 * x1 + a) * pow((2 * y1) % p, -1, p) % p
    else:
        lam = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def point_neg(P, p):
    return None if P is None else (P[0], (-P[1]) % p)


def scalar_mul(k, P, p, a):
    R = None
    A = P
    while k:
        if k & 1:
            R = point_add(R, A, p, a)
        A = point_add(A, A, p, a)
        k >>= 1
    return R


def on_curve(P, p, a, b):
    if P is None:
        return True
    x, y = P
    return (y * y - (x * x * x + a * x + b)) % p == 0


def build_orbit(p, a, b, n, G):
    """Return pts[j] = [j]G (pts[0] = O) and point->j dict; verify order n."""
    assert on_curve(G, p, a, b)
    pts = [None]
    R = None
    for _ in range(1, n):
        R = point_add(R, G, p, a)
        pts.append(R)
    assert point_add(pts[-1], G, p, a) is None, "n*G != O"
    assert len(set(pts)) == n, "orbit not injective"
    assert all(on_curve(P, p, a, b) for P in pts)
    index = {P: j for j, P in enumerate(pts)}
    return pts, index


def find_external_offcurve_point(p, a, b):
    """First (u,v) in lex order not on E; public and deterministic."""
    for u in range(p):
        rhs = (u * u * u + a * u + b) % p
        for v in range(p):
            if (v * v - rhs) % p != 0:
                return (u, v)
    raise RuntimeError("no off-curve point?")


def interleave_bits(x, y, B):
    key = 0
    for t in range(B - 1, -1, -1):
        key = (key << 1) | ((x >> t) & 1)
        key = (key << 1) | ((y >> t) & 1)
    return key


def affine_line_params(p, depth):
    """Public deterministic affine lines y - m*x - c = 0 mod p."""
    params = []
    for j in range(depth):
        m = (1000003 + 9176 * j + 37 * j * j) % p
        c = (2000003 + 7919 * j + 101 * j * j * j) % p
        if m == 0 and c == 0:
            c = 1
        params.append((m, c))
    return params


def build_order(name, pts, p, a, b, n, ext, depth, line_params):
    """Return order[j] = position of point [j]G, plus diagnostic metadata."""
    keys = [None] * n
    if name == "scalar_orbit_control":
        order = list(range(n))
        return order, {"cells": n, "max_leaf": 1}

    u, v = ext
    B = (p - 1).bit_length()
    meta = {}
    for j, P in enumerate(pts):
        if P is None:
            if name in ("lex_affine_xy", "lex_affine_yx"):
                k = (1, 0, 0)
            elif name == "lex_projective_xyz":
                k = (0, 1, 0)  # O = (0:1:0)
            elif name == "lex_projective_zyx":
                k = (0, 1, 0)
            elif name == "morton_xy":
                k = (1, 0)
            elif name == "slope_external_offcurve":
                k = (1, 0, 0, 0, 0)
            elif name == "recursive_affine_lines":
                k = (1, 0, 0, 0)
            else:
                raise ValueError(name)
            keys[j] = k
            continue
        x, y = P
        if name == "lex_affine_xy":
            k = (0, x, y)
        elif name == "lex_affine_yx":
            k = (0, y, x)
        elif name == "lex_projective_xyz":
            k = (x, y, 1)
        elif name == "lex_projective_zyx":
            k = (1, y, x)
        elif name == "morton_xy":
            k = (0, interleave_bits(x, y, B))
        elif name == "slope_external_offcurve":
            if x == u:
                k = (0, 1, 0, y, x)
            else:
                s = (y - v) * pow((x - u) % p, -1, p) % p
                k = (0, 0, s, x, y)
        elif name == "recursive_affine_lines":
            code = 0
            for (m, c) in line_params:
                r = (y - m * x - c) % p
                bit = 0 if r <= (p - 1) // 2 else 1
                code = (code << 1) | bit
            k = (0, code, x, y)
            meta.setdefault("codes", []).append(code)
        else:
            raise ValueError(name)
        keys[j] = k
    order = sorted(range(n), key=lambda j: keys[j])
    if name == "recursive_affine_lines":
        codes = meta.pop("codes")
        counts = {}
        for c in codes:
            counts[c] = counts.get(c, 0) + 1
        meta["cells"] = len(counts)
        meta["max_leaf"] = max(counts.values())
    else:
        meta = {"cells": None, "max_leaf": None}
    return order, meta


def permutation_from_order(order, shift):
    """pi(i) = pos(rank^{-1}(i) + shift), where order[pos] is exponent j."""
    n = len(order)
    pos = [0] * n
    for i, j in enumerate(order):
        pos[j] = i
    pi = [pos[(order[i] + shift) % n] for i in range(n)]
    return pi, pos


def is_single_cycle(pi):
    n = len(pi)
    seen = [False] * n
    x = 0
    cnt = 0
    while not seen[x]:
        seen[x] = True
        cnt += 1
        x = pi[x]
    return cnt == n and x == 0


def is_permutation(pi):
    n = len(pi)
    seen = [False] * n
    for x in pi:
        if x < 0 or x >= n or seen[x]:
            return False
        seen[x] = True
    return True


def greedy_runs(pi):
    """Maximal runs (a,b,orientation) with pi(x+1)-pi(x)==orientation in {+1,-1}.
    Singletons get orientation 0 and are encoded as +1 later."""
    n = len(pi)
    runs = []
    i = 0
    while i < n:
        if i == n - 1:
            runs.append((i, i, 0))
            break
        d = pi[i + 1] - pi[i]
        if d not in (1, -1):
            runs.append((i, i, 0))
            i += 1
            continue
        j = i
        while j + 1 < n and pi[j + 1] - pi[j] == d:
            j += 1
        runs.append((i, j, d))
        i = j + 1
    return runs


def run_stats(pi):
    n = len(pi)
    A = Aplus = Aminus = 0
    for i in range(n - 1):
        d = pi[i + 1] - pi[i]
        if d == 1:
            A += 1
            Aplus += 1
        elif d == -1:
            A += 1
            Aminus += 1
    runs = greedy_runs(pi)
    r = len(runs)
    assert r == n - A, (r, n - A)
    assert sum(b - a + 1 for a, b, _ in runs) == n
    return {"A": A, "Aplus": Aplus, "Aminus": Aminus, "r": r, "runs": runs}


def runs_to_pairings(pi):
    pairs = []
    for a, b, orient in greedy_runs(pi):
        s = orient if orient in (1, -1) else 1
        pairs.append((a, b, pi[a], s))
    return pairs


def verify_pairings(pairs, pi):
    n = len(pi)
    dom = []
    img = []
    for a, b, c, s in pairs:
        assert 0 <= a <= b < n
        assert s in (1, -1)
        for x in range(a, b + 1):
            y = c + s * (x - a)
            assert 0 <= y < n
            assert pi[x] == y, (x, pi[x], y)
            dom.append(x)
            img.append(y)
    assert sorted(dom) == list(range(n))
    assert sorted(img) == list(range(n))


def delete_domain_edge(pairs, z, pi):
    """Delete directed edge z -> pi(z) from pairing graph by splitting at z.
    A pair (a,b,c,s) becomes left/right pieces; pair count rises by at most 1."""
    new = []
    found = False
    for a, b, c, s in pairs:
        if not (a <= z <= b):
            new.append((a, b, c, s))
            continue
        found = True
        fz = pi[z]
        assert fz == c + s * (z - a)
        if a <= z - 1:
            new.append((a, z - 1, c, s))
        if z + 1 <= b:
            new.append((z + 1, b, fz + s, s))
    assert found
    return new


def component_size_from_pairs(pairs, n, start):
    """Exact diagnostic expansion of pairings to undirected graph + BFS."""
    adj = [[] for _ in range(n)]
    for a, b, c, s in pairs:
        for x in range(a, b + 1):
            y = c + s * (x - a)
            if x != y:
                adj[x].append(y)
                adj[y].append(x)
    seen = [False] * n
    seen[start] = True
    stack = [start]
    size = 0
    while stack:
        u = stack.pop()
        size += 1
        for w in adj[u]:
            if not seen[w]:
                seen[w] = True
                stack.append(w)
    return size


def mean_sd(xs):
    m = sum(xs) / len(xs)
    var = sum((x - m) ** 2 for x in xs) / len(xs)
    return m, math.sqrt(var)


def random_n_cycle(n, rng):
    verts = list(range(1, n))
    rng.shuffle(verts)
    seq = [0] + verts
    pi = [0] * n
    for i in range(n):
        pi[seq[i]] = seq[(i + 1) % n]
    return pi


def random_uniform_perm(n, rng):
    p = list(range(n))
    rng.shuffle(p)
    return p


def planted_interval_exchange(n, r_target, rng):
    """Random r_target-block interval pairing (orientation +/- per block)."""
    if r_target < 2 or r_target > n:
        raise ValueError("need 2 <= r_target <= n")
    cuts = sorted(rng.sample(range(1, n), r_target - 1))
    bounds = [0] + cuts + [n]
    lengths = [bounds[i + 1] - bounds[i] for i in range(r_target)]
    cod_order = list(range(r_target))
    rng.shuffle(cod_order)
    cod_starts = [0] * r_target
    cur = 0
    for block_idx in cod_order:
        cod_starts[block_idx] = cur
        cur += lengths[block_idx]
    pi = [0] * n
    for i in range(r_target):
        a = bounds[i]
        L = lengths[i]
        cstart = cod_starts[i]
        eps = rng.choice([1, -1])
        for t in range(L):
            x = a + t
            y = cstart + (t if eps == 1 else L - 1 - t)
            pi[x] = y
    return pi


def plant_cycle_exact(n, r_target, seed):
    """Retry deterministic planted block pairings until a single n-cycle with
    measured run count == r_target."""
    rng = random.Random(seed)
    for attempt in range(1, 20001):
        pi = planted_interval_exchange(n, r_target, rng)
        if is_single_cycle(pi) and run_stats(pi)["r"] == r_target:
            return pi, attempt
    raise RuntimeError(f"could not plant n={n} r={r_target}")


def fmt_pairs(pairs, max_show=8):
    parts = []
    for (a, b, c, s) in pairs[:max_show]:
        parts.append(f"[{a},{b}]->{'['+str(c)+','+str(c+s*(b-a))+']' if s==1 else '['+str(c+s*(b-a))+','+str(c)+']'}({'+' if s==1 else '-'})")
    if len(pairs) > max_show:
        parts.append(f"...(+{len(pairs)-max_show} more)")
    return "; ".join(parts)


def main():
    t_start = time.perf_counter()
    out = []
    def P(s=""):
        out.append(s)
        print(s)

    P("=" * 78)
    P("INTERVAL-PAIRING TOY STUDY: T_G(P)=P+G on T101/T211/T1009")
    P("=" * 78)
    P(f"Command (recorded by script): python interval_pairing_toy.py")
    P(f"Python: {sys.version.split()[0]} | platform: {platform.platform()}")
    P(f"SEED={SEED}; random_control_trials_per_type={RANDOM_CONTROL_TRIALS}")
    P(f"smoke_test_G_shifts={GENERATOR_SHIFTS} (G,2G,5G)")
    P("Definitions: A=#{i: |pi(i+1)-pi(i)|=1}; r=n-A = maximal monotone-run count.")
    P("Full sorted point tables are DIAGNOSTIC ONLY (inadmissible algorithmically).")
    P("AHT interval-pairing orbit algorithm is a cited oracle, not executed here.")
    P()

    fixture_data = {}
    all_natural_summary = []

    for fidx, (name, p, a, b, n, G, Qfix) in enumerate(FIXTURES):
        pts, index = build_orbit(p, a, b, n, G)
        assert Qfix in index, "fixture Q not in orbit"
        k_fix = index[Qfix]
        assert scalar_mul(k_fix, G, p, a) == Qfix
        G2 = point_add(G, G, p, a)
        assert G2 in index
        assert scalar_mul(n, G, p, a) is None
        ext = find_external_offcurve_point(p, a, b)
        depth = (n - 1).bit_length()
        lparams = affine_line_params(p, depth)

        P("-" * 78)
        P(f"FIXTURE {name}: p={p}, a={a}, b={b}, n={n} (prime order), G={G}")
        P(f"  fixture Q={Qfix} = [{k_fix}]G; E nonsingular disc={(-16*(4*a**3+27*b**2))%p != 0}")
        P(f"  external off-curve point R0={ext}; recursive line depth={depth}")
        P(f"  n^(1/3) reference = {n ** (1/3):.3f}; n/r target scale")
        P()

        rng = random.Random(SEED + 1000 * (fidx + 1))
        random_cycle_r = []
        random_perm_r = []
        for _ in range(RANDOM_CONTROL_TRIALS):
            pi = random_n_cycle(n, rng)
            assert is_permutation(pi) and is_single_cycle(pi)
            random_cycle_r.append(run_stats(pi)["r"])
        for _ in range(RANDOM_CONTROL_TRIALS):
            pi = random_uniform_perm(n, rng)
            assert is_permutation(pi)
            random_perm_r.append(run_stats(pi)["r"])
        cyc_m, cyc_sd = mean_sd(random_cycle_r)
        prm_m, prm_sd = mean_sd(random_perm_r)
        exp_perm_r = n - 2 + 2.0 / n
        P(f"RANDOM CONTROLS ({RANDOM_CONTROL_TRIALS} each, uniform random permutation / random n-cycle):")
        P(f"  uniform random permutation: r mean={prm_m:.3f} sd={prm_sd:.3f} "
          f"range=[{min(random_perm_r)},{max(random_perm_r)}]; theory E[r]={exp_perm_r:.3f}")
        P(f"  uniform random n-cycle:     r mean={cyc_m:.3f} sd={cyc_sd:.3f} "
          f"range=[{min(random_cycle_r)},{max(random_cycle_r)}]")
        P()

        orders = {}
        metas = {}
        for oname in ORDER_NAMES:
            t0 = time.perf_counter()
            order, meta = build_order(oname, pts, p, a, b, n, ext, depth, lparams)
            orders[oname] = order
            metas[oname] = meta
            _ = time.perf_counter() - t0

        # Verify and measure all orderings, all generator shifts.
        P("NATURAL/PUBLIC ORDERINGS (shift=1 i.e. G; z_vs_cycle uses random n-cycle control):")
        P(f"{'ordering':26s} {'A':>5s} {'r':>5s} {'r/n':>7s} {'n/r':>8s} "
          f"{'z_cyc':>7s} {'sort_ms':>8s} {'r(G)':>5s} {'r(2G)':>5s} {'r(5G)':>5s}")
        natural_rows = {}
        for oname in ORDER_NAMES:
            order = orders[oname]
            t0 = time.perf_counter()
            shift_stats = {}
            for d in GENERATOR_SHIFTS:
                pi, pos = permutation_from_order(order, d)
                assert is_permutation(pi), (name, oname, d)
                assert is_single_cycle(pi), (name, oname, d)
                st = run_stats(pi)
                shift_stats[d] = (st, pi, pos)
            sort_ms = 1000.0 * (time.perf_counter() - t0)
            st1, pi1, pos1 = shift_stats[1]
            z = (st1["r"] - cyc_m) / cyc_sd if cyc_sd > 0 else 0.0
            P(f"{oname:26s} {st1['A']:5d} {st1['r']:5d} {st1['r']/n:7.4f} "
              f"{n/st1['r']:8.3f} {z:7.2f} {sort_ms:8.3f} "
              f"{shift_stats[1][0]['r']:5d} {shift_stats[2][0]['r']:5d} {shift_stats[5][0]['r']:5d}")
            natural_rows[oname] = {
                "A": st1["A"], "r": st1["r"], "z": z, "r_by_shift":
                    {d: shift_stats[d][0]["r"] for d in GENERATOR_SHIFTS},
                "sort_ms": sort_ms,
            }
            if oname != "scalar_orbit_control":
                all_natural_summary.append((name, oname, n, st1["r"], st1["r"] / n, z,
                                            shift_stats[2][0]["r"], shift_stats[5][0]["r"],
                                            metas[oname]))
        P()

        # Check scalar ordering has r=2 and exact component size for fixture target and variations.
        P("SCALAR-ORDER CONTROL (inadmissible: uses orbit/scalar order) & DELETION CHECK:")
        scalar_pi, scalar_pos = permutation_from_order(orders["scalar_orbit_control"], 1)
        scalar_pairs = runs_to_pairings(scalar_pi)
        verify_pairings(scalar_pairs, scalar_pi)
        assert len(scalar_pairs) == 2
        for kcheck in [k_fix, 1, n - 1, int(0.381 * n), int(0.271 * n)]:
            if not (0 < kcheck < n):
                continue
            o_idx = scalar_pos[0]
            q_idx = scalar_pos[kcheck]
            mod = delete_domain_edge(scalar_pairs, o_idx, scalar_pi)
            mod = delete_domain_edge(mod, q_idx, scalar_pi)
            sQ = component_size_from_pairs(mod, n, q_idx)
            sO = component_size_from_pairs(mod, n, o_idx)
            assert sQ == kcheck and sO == n - kcheck
        P(f"  scalar pairs r={len(scalar_pairs)}: {fmt_pairs(scalar_pairs)}")
        P(f"  deletion/component checks passed for k in {{fixture k={k_fix},1,{n-1},"
          f"{int(0.381*n)},{int(0.271*n)}}}; component(Q)=k, component(O)=n-k")
        P()

        # Target variation explicit table using one natural ordering (lex_affine_xy).
        P("TARGET VARIATIONS (ordering lex_affine_xy, exact pairing split+BFS diagnostic):")
        pi_xy, pos_xy = permutation_from_order(orders["lex_affine_xy"], 1)
        pairs_xy = runs_to_pairings(pi_xy)
        verify_pairings(pairs_xy, pi_xy)
        P(f"  natural pairing count r={len(pairs_xy)} (r/n={len(pairs_xy)/n:.4f}); "
          f"pair count after two cuts <= r+2")
        P(f"  {'target k':>8s} {'Q=kG equals fixture?':>22s} {'pairs_after':>11s} "
          f"{'size(Q)':>8s} {'size(O)':>8s} {'pass':>5s}")
        targets = sorted(set([k_fix, 1, 2, int(0.381 * n), int(0.271 * n), n - 1]))
        for kcheck in targets:
            if not (0 < kcheck < n):
                continue
            o_idx = pos_xy[0]
            q_idx = pos_xy[kcheck]
            assert pts[kcheck] == scalar_mul(kcheck, G, p, a)
            mod = delete_domain_edge(pairs_xy, o_idx, pi_xy)
            mod = delete_domain_edge(mod, q_idx, pi_xy)
            sQ = component_size_from_pairs(mod, n, q_idx)
            sO = component_size_from_pairs(mod, n, o_idx)
            ok = (sQ == kcheck and sO == n - kcheck)
            assert ok
            fixture_tag = "yes" if kcheck == k_fix else "no"
            P(f"  {kcheck:8d} {fixture_tag:>22s} {len(mod):11d} {sQ:8d} {sO:8d} "
              f"{'PASS' if ok else 'FAIL':>5s}")
        P()

        fixture_data[name] = {
            "p": p, "a": a, "b": b, "n": n, "G": G, "k_fix": k_fix, "ext": ext,
            "depth": depth, "orders": orders, "natural_rows": natural_rows,
            "cyc": (cyc_m, cyc_sd), "prm": (prm_m, prm_sd),
            "pts": pts, "index": index,
        }

    # ---------------- Planted interval-exchange positive controls ----------------
    P("=" * 78)
    P("PLANTED INTERVAL-EXCHANGE POSITIVE CONTROLS (arbitrary ordering, n=107)")
    P("=" * 78)
    n_plant = 107
    P(f"n={n_plant}; each row plants r_target affine interval pairs, retries until "
      f"single n-cycle and measured r==r_target.")
    P(f"{'r_target':>8s} {'measured_r':>10s} {'attempts':>8s} {'single_cycle':>12s} "
      f"{'pairs':>6s} {'+runs':>6s} {'-runs':>6s}")
    planted_for_detail = None
    for r_target in [2, 3, 4, 5, 6, 8, 12, 16]:
        seed_p = SEED + 7000 + 97 * r_target
        pi_p, attempts = plant_cycle_exact(n_plant, r_target, seed_p)
        stp = run_stats(pi_p)
        pairs_p = runs_to_pairings(pi_p)
        verify_pairings(pairs_p, pi_p)
        assert len(pairs_p) == stp["r"] == r_target
        nplus = sum(1 for a_, b_, o_ in stp["runs"] if o_ == 1)
        nminus = sum(1 for a_, b_, o_ in stp["runs"] if o_ == -1)
        P(f"{r_target:8d} {stp['r']:10d} {attempts:8d} {'True':>12s} "
          f"{len(pairs_p):6d} {nplus:6d} {nminus:6d}")
        if r_target == 5:
            assert nplus > 0 and nminus > 0
            planted_for_detail = (pi_p, pairs_p, stp)
    P()

    assert planted_for_detail is not None
    pi_p, pairs_p, stp_p = planted_for_detail
    P("DETAILED PLANTED r=5 CONTROL (mixed + and - orientations): pairing description and deletion/component recovery")
    P(f"  planted pairs (domain interval -> image interval, orientation):")
    for pr in pairs_p:
        a_, b_, c_, s_ = pr
        img_lo = min(c_, c_ + s_ * (b_ - a_))
        img_hi = max(c_, c_ + s_ * (b_ - a_))
        P(f"    [{a_:3d},{b_:3d}] -> [{img_lo:3d},{img_hi:3d}] orientation={s_:+d} "
          f"(length {b_-a_+1})")
    P(f"  O is vertex 0; Q is chosen as pi^k(O). Delete edges leaving O and Q.")
    P(f"  {'k':>4s} {'Q':>4s} {'pairs_before':>12s} {'pairs_after':>11s} {'size(Q)':>7s} "
      f"{'size(O)':>7s} {'pass':>5s}")
    for kcheck in [1, 17, 28, 40, 106]:
        x = 0
        for _ in range(kcheck):
            x = pi_p[x]
        qv = x
        mod = delete_domain_edge(pairs_p, 0, pi_p)
        mod = delete_domain_edge(mod, qv, pi_p)
        sQ = component_size_from_pairs(mod, n_plant, qv)
        sO = component_size_from_pairs(mod, n_plant, 0)
        ok = (sQ == kcheck and sO == n_plant - kcheck)
        assert ok
        P(f"  {kcheck:4d} {qv:4d} {len(pairs_p):12d} {len(mod):11d} {sQ:7d} {sO:7d} "
          f"{'PASS' if ok else 'FAIL':>5s}")
    P("  (Exact BFS expansion is a small-n validation only; AHT would avoid expanding n edges.)")
    P()

    # ---------------- Cost accounting / summary ----------------
    P("=" * 78)
    P("COST ACCOUNTING / RANK-SELECT STATUS / STOPPING RULE")
    P("=" * 78)
    for oname in ORDER_NAMES:
        key_cost, rs_cost, status = ORDER_INFO[oname]
        P(f"* {oname}:")
        P(f"    key/C_order: {key_cost}")
        P(f"    rank/select: {rs_cost}")
        P(f"    status: {status}")
    P()
    P("Natural-order r/n ratios across fixtures (shift=G; excluding scalar control):")
    for name, oname, n, r, frac, z, r2, r5, meta in all_natural_summary:
        extra = ""
        if meta.get("cells") is not None:
            extra = f" cells={meta['cells']} max_leaf={meta['max_leaf']}"
        P(f"  {name:5s} {oname:26s} n={n:4d} r={r:4d} r/n={frac:.4f} "
          f"n/r={n/r:7.3f} z_cyc={z:6.2f} r(2G)={r2} r(5G)={r5}{extra}")
    P()
    natural_fracs = [x[4] for x in all_natural_summary]
    P(f"Natural ordering r/n range: [{min(natural_fracs):.4f}, {max(natural_fracs):.4f}], "
      f"mean={sum(natural_fracs)/len(natural_fracs):.4f}")
    P("Random n-cycle controls: r/n ~ 1 - (about 2)/n; natural orderings match random controls")
    P("within a few sd and are nowhere near the scalar control r=2 nor small r.")
    P("Stopping rule triggered: r=Theta(n) (random-control scaling), no admissible polylog")
    P("rank/select supplied for any natural ordering, and constructing the pairing")
    P("description would require a full sorted point table / O(n) orbit data.")
    P("T = C_order + C_runs + P(r,b); with r=Theta(n), P(r,b)>=Omega(r)=Omega(n) even before")
    P("any AHT polynomial overhead, far above n^(1/3+o(1)). No O(n^(1/3)) claim; negative toy.")
    P()
    elapsed = time.perf_counter() - t_start
    P(f"Wall-clock runtime (inside script, excludes redirection): {elapsed:.3f} s")
    P(f"Runtime environment note: timing column is wall-clock diagnostic; counts deterministic.")
    P("=" * 78)
    return out


if __name__ == "__main__":
    main()
