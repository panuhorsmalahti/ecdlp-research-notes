#!/usr/bin/env python3
"""Smallest exact/obstruction study of first-order inversion on finite
relational structures of bounded twin-width, for tiny prime-order elliptic
curve fixtures (CODEX_NEXT_IDEAS_6.md Priority 8, Sec.3).

New files only:
  twin_width_toy.py
  twin_width_output.txt
  TWIN_WIDTH_OPTION.md

All computations are exact finite diagnostics on tiny fixtures, except the
explicitly marked heuristic contraction upper bounds and the rigorous LB0
lower bound.  This is NOT an ECDLP algorithm and makes NO O(n^(1/3)),
subpower, or cryptographic-scale claim.
"""

import itertools
import math
import random
import sys
import time

SEED = 20261216

# name, p, a, b_curve, n (prime order), G, secret scalar k = log_G(Q)
FIXTURES = [
    ("E3_7",   3,   2,   1,   7, (0, 1),     3),
    ("E17_11", 17,  2,   6,   11, (1, 3),    7),
    ("E11_13", 11,  1,   6,   13, (2, 4),    7),
    ("E23_31", 23,  19,  9,   31, (0, 20),   17),
    ("T101",   101, 59,  6,   107, (78, 4),  42),
    ("T211",   211, 166, 158, 227, (155, 121), 100),
]


# ---------------------------------------------------------------------------
# Elliptic-curve arithmetic / fixture verification
# ---------------------------------------------------------------------------
def ec_add(P, Q, p, a):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2 and (y1 + y2) % p == 0:
        return None
    if P == Q:
        lam = (3 * x1 * x1 + a) * pow(2 * y1, -1, p) % p
    else:
        lam = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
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


def is_prime(n):
    if n < 2:
        return False
    d = 2
    while d * d <= n:
        if n % d == 0:
            return False
        d += 1
    return True


def verify_fixture(fx):
    name, p, a, bcur, n, G, secret = fx
    assert is_prime(p) and is_prime(n), name
    pts = []
    P = None
    for _ in range(n):
        pts.append(P)
        P = ec_add(P, G, p, a)
    assert P is None and len(set(pts)) == n, name
    for P in pts:
        if P is not None:
            x, y = P
            assert (y * y - x * x * x - a * x - bcur) % p == 0, name
    cnt = 1
    for x in range(p):
        rhs = (x * x * x + a * x + bcur) % p
        for y in range(p):
            if y * y % p == rhs:
                cnt += 1
    assert cnt == n, (name, cnt, n)
    Q = ec_mul(secret, G, p, a)
    assert ec_mul(n, G, p, a) is None
    return Q


# ---------------------------------------------------------------------------
# Exact twin-width (partition DP, exact for small N) and heuristic bounds
# ---------------------------------------------------------------------------
def block_mixed_with(C, Z, adj):
    """True iff the bipartite adjacency between blocks C and Z is neither
    complete nor empty."""
    lsb = Z & -Z
    z0 = lsb.bit_length() - 1
    a0 = adj[z0] & C
    if a0 and a0 != C:
        return True
    rest = Z ^ lsb
    while rest:
        l = rest & -rest
        z = l.bit_length() - 1
        if (adj[z] & C) != a0:
            return True
        rest ^= l
    return False


def red_degree_in_partition(C, blocks, adj):
    """Number of blocks (other than C, assumed not in blocks) red against C."""
    total = 0
    for Z in blocks:
        if Z & C:
            continue
        if block_mixed_with(C, Z, adj):
            total += 1
    return total


def red_degree_excluding(C, blocks, i, j, adj):
    total = 0
    for t, Z in enumerate(blocks):
        if t == i or t == j:
            continue
        if block_mixed_with(C, Z, adj):
            total += 1
    return total


def exact_twin_width(adj):
    """Exact twin-width by memoised partition DP.  Only for small N."""
    n = len(adj)
    memo = {}

    def solve(blocks):
        k = len(blocks)
        if k <= 1:
            return 0
        if blocks in memo:
            return memo[blocks]
        best = n
        cand = []
        for i in range(k):
            A = blocks[i]
            for j in range(i + 1, k):
                C = A | blocks[j]
                rest = blocks[:i] + blocks[i + 1:j] + blocks[j + 1:]
                r = red_degree_in_partition(C, rest, adj)
                if r < best:
                    cand.append((r, rest, C))
        cand.sort(key=lambda x: x[0])
        for r, rest, C in cand:
            if r >= best:
                break
            nrest = tuple(sorted(rest + (C,)))
            v = solve(nrest)
            if v < r:
                v = r
            if v < best:
                best = v
            if best == 0:
                break
        memo[blocks] = best
        return best

    init = tuple(1 << i for i in range(n))
    return solve(init), len(memo)


def lb0(adj):
    """Rigorous lower bound: min symmetric difference of open neighbourhoods
    over all pairs (first merge must create this many red neighbours)."""
    n = len(adj)
    best = n
    for u in range(n):
        au = adj[u]
        for v in range(u + 1, n):
            d = ((au ^ adj[v]) & ~((1 << u) | (1 << v))).bit_count()
            if d < best:
                best = d
    return best


def greedy_twin_width(adj, seed=SEED, trials=1, sample=None):
    """Heuristic upper bound from explicit contraction sequences.  Every
    produced sequence is a valid witness, so the returned width is rigorous
    as an upper bound; it need not be optimal."""
    n = len(adj)
    best = n
    for tr in range(trials):
        rng = random.Random(seed + tr)
        blocks = [1 << i for i in range(n)]
        width = 0
        while len(blocks) > 1:
            k = len(blocks)
            pairs = [(i, j) for i in range(k) for j in range(i + 1, k)]
            if sample is not None and len(pairs) > sample:
                pairs = rng.sample(pairs, sample)
            best_r = n + 1
            best_cands = []
            for i, j in pairs:
                C = blocks[i] | blocks[j]
                r = red_degree_excluding(C, blocks, i, j, adj)
                if r < best_r:
                    best_r = r
                    best_cands = [(i, j, C)]
                elif r == best_r:
                    best_cands.append((i, j, C))
            i, j, C = best_cands[rng.randrange(len(best_cands))]
            width = max(width, best_r)
            blocks = [blocks[t] for t in range(k) if t != i and t != j] + [C]
        best = min(best, width)
    return best


def measure_width(adj, exact_limit=12, trials=2, sample=220):
    n = len(adj)
    if n <= exact_limit:
        tw, states = exact_twin_width(adj)
        return {"N": n, "mode": "exact", "tw": tw, "states": states,
                "lb0": None, "greedy": None}
    lb = lb0(adj)
    g = greedy_twin_width(adj, seed=SEED, trials=trials, sample=sample)
    return {"N": n, "mode": "heuristic", "tw": None, "states": None,
            "lb0": lb, "greedy": g}


def width_tail(r):
    """Fixed-width tail: mode, tw, states, LB0, greedy."""
    if r["mode"] == "exact":
        return f"  {'exact':10s} {r['tw']:3d}  {r['states']:6d}  {'-':>3s}  {'-':>6s}"
    return f"  {'heuristic':10s} {'-':>3s}  {'-':>6s}  {r['lb0']:3d}  {r['greedy']:6d}"


def width_value(r):
    return str(r["tw"]) if r["mode"] == "exact" else str(r["greedy"])


def width_lb(r):
    return "-" if r["mode"] == "exact" else str(r["lb0"])


def graph_from_incidence(domain_n, edge_lists):
    """Incidence graph of a multi-relational structure: one vertex per domain
    element and one vertex per relation tuple (non-unary relations)."""
    total_tuples = sum(len(es) for es in edge_lists)
    n = domain_n + total_tuples
    adj = [0] * n
    idx = domain_n
    for es in edge_lists:
        for coords in es:
            for c in coords:
                adj[idx] |= 1 << c
                adj[c] |= 1 << idx
            idx += 1
    return adj


def graph_stats(adj):
    n = len(adj)
    e = sum(a.bit_count() for a in adj) // 2
    return n, e, (2.0 * e / (n * (n - 1)) if n > 1 else 0.0)


def random_graph_like(n, e, seed):
    rng = random.Random(seed)
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    p = min(1.0, e / len(pairs)) if pairs else 0.0
    adj = [0] * n
    for i, j in pairs:
        if rng.random() < p:
            adj[i] |= 1 << j
            adj[j] |= 1 << i
    return adj


def path_graph(n):
    adj = [0] * n
    for i in range(n - 1):
        adj[i] |= 1 << (i + 1)
        adj[i + 1] |= 1 << i
    return adj


def cycle_graph(n):
    adj = path_graph(n)
    adj[0] |= 1 << (n - 1)
    adj[n - 1] |= 1 << 0
    return adj


def star_graph(n):
    adj = [0] * n
    for i in range(1, n):
        adj[0] |= 1 << i
        adj[i] |= 1 << 0
    return adj


def complete_bipartite(a, b):
    n = a + b
    adj = [0] * n
    for i in range(a):
        for j in range(a, n):
            adj[i] |= 1 << j
            adj[j] |= 1 << i
    return adj


def blowup_cycle(class_size, length=5):
    """Blow-up of C_length: each vertex replaced by an independent twin class,
    complete bipartite between consecutive classes."""
    n = class_size * length
    adj = [0] * n
    def cls(i):
        return range(i * class_size, (i + 1) * class_size)
    for i in range(length):
        j = (i + 1) % length
        if i == length - 1 and j == 0:
            continue
        for u in cls(i):
            for v in cls(j):
                adj[u] |= 1 << v
                adj[v] |= 1 << u
    return adj


# ---------------------------------------------------------------------------
# Chunk decompositions: widths, answer tuples T, prefix counts
# ---------------------------------------------------------------------------
def split_widths(b, M):
    assert 1 <= M <= b
    base, rem = divmod(b, M)
    return [base + 1 if j < rem else base for j in range(M)]


def offsets_of(widths):
    offs = []
    acc = 0
    for w in widths:
        offs.append(acc)
        acc += w
    return offs


def enumerate_T(n, widths, secret):
    offs = offsets_of(widths)
    T = []
    for xs in itertools.product(*[range(1 << w) for w in widths]):
        K = sum(x << off for x, off in zip(xs, offs))
        if K % n == secret:
            T.append(tuple(xs))
    return T, offs


def bit_incidence_count(widths):
    return sum(w * (1 << (w - 1)) for w in widths if w > 0)


def prefix_data(widths, offs, b, secret, t):
    """Top-t-bit prefix of the b-bit expansion of secret.  Returns
    (total unary prefix tuples, per-chunk counts, per-chunk covered bits)."""
    M = len(widths)
    if t == 0:
        return 0, [0] * M, [0] * M
    counts = []
    covered = []
    for j, w in enumerate(widths):
        r = 0
        for l in range(w):
            pos = offs[j] + l
            if pos >= b - t:
                r += 1
        covered.append(r)
        # highest r bits of the chunk must equal the corresponding prefix bits
        cnt = 1 << (w - r)
        counts.append(cnt)
    return sum(counts), counts, covered


def prefix_ok(xs, widths, offs, b, secret, t):
    if t == 0:
        return True
    for j, x in enumerate(xs):
        for l in range(widths[j]):
            pos = offs[j] + l
            if pos >= b - t:
                if ((x >> l) & 1) != ((secret >> pos) & 1):
                    return False
    return True


# ---------------------------------------------------------------------------
# Structure builders
# ---------------------------------------------------------------------------
def build_direct_structure(fx, M, t, randomize=False, seed=SEED):
    name, p, a, bcur, n, G, secret = fx
    b = (n - 1).bit_length()
    widths = split_widths(b, M)
    offs = offsets_of(widths)
    rng = random.Random(seed)

    chunk_ids = []
    next_id = 0
    for j, w in enumerate(widths):
        ids = []
        for x in range(1 << w):
            ids.append(next_id)
            next_id += 1
        chunk_ids.append(ids)
    bitpos_ids = [next_id + pos for pos in range(b)]
    next_id += b
    domain_n = next_id

    bit_edges = []
    if not randomize:
        for j, w in enumerate(widths):
            for x in range(1 << w):
                for l in range(w):
                    if (x >> l) & 1:
                        bit_edges.append((chunk_ids[j][x], bitpos_ids[offs[j] + l]))
    else:
        for j, w in enumerate(widths):
            cand = [(chunk_ids[j][x], bitpos_ids[offs[j] + l])
                    for x in range(1 << w) for l in range(w)]
            k = w * (1 << (w - 1)) if w > 0 else 0
            chosen = rng.sample(cand, k)
            bit_edges.extend(chosen)

    T, _ = enumerate_T(n, widths, secret)
    t_edges = [tuple(chunk_ids[j][xs[j]] for j in range(M)) for xs in T]
    if randomize:
        cand = list(itertools.product(*chunk_ids))
        t_edges = [tuple(tp) for tp in rng.sample(cand, len(t_edges))]

    graph = graph_from_incidence(domain_n, [bit_edges, t_edges])
    prefix_total, prefix_each, covered = prefix_data(widths, offs, b, secret, t)

    S = sum(1 << w for w in widths)
    bitinc = bit_incidence_count(widths)
    unary_sorts = S + b
    Tcount = len(t_edges)
    domain = S + b
    N_rep = domain + unary_sorts + bitinc + Tcount + prefix_total
    N_min = domain + bitinc + Tcount + prefix_total
    N_inc = domain + bitinc + Tcount
    return {
        "name": name, "b": b, "M": M, "widths": widths, "offsets": offs,
        "S": S, "domain": domain, "unary_sorts": unary_sorts,
        "bitinc": bitinc, "Tcount": Tcount, "prefix": prefix_total,
        "prefix_each": prefix_each, "prefix_covered": covered,
        "N_rep": N_rep, "N_min": N_min, "N_inc": N_inc,
        "graph": graph, "T": T, "chunk_ids": chunk_ids,
        "bitpos_ids": bitpos_ids, "bit_edges": bit_edges,
        "t_edges": t_edges,
    }


def build_pair_structure(fx, t, randomize=False, seed=SEED):
    """M=6 chunk structure with three pairwise sum relations and the sparse
    top relation T_Q' on the three pair-sums."""
    name, p, a, bcur, n, G, secret = fx
    b = (n - 1).bit_length()
    assert b >= 6, "pair structure needs b >= 6"
    M = 6
    widths = split_widths(b, M)
    offs = offsets_of(widths)
    rng = random.Random(seed)
    s = [1 << w for w in widths]

    # domain element ids
    chunk_ids = []
    next_id = 0
    for j, w in enumerate(widths):
        ids = []
        for x in range(1 << w):
            ids.append(next_id)
            next_id += 1
        chunk_ids.append(ids)
    bitpos_ids = [next_id + pos for pos in range(b)]
    next_id += b

    fams = [(0, 1), (2, 3), (4, 5)]
    pair_maps = []      # list of dict (xa,xb)->uid
    pair_inv = []       # list of dict uid->(xa,xb)
    pair_lists = []
    for ja, jb in fams:
        mp = {}
        inv = {}
        for xa in range(1 << widths[ja]):
            for xb in range(1 << widths[jb]):
                mp[(xa, xb)] = next_id
                inv[next_id] = (xa, xb)
                next_id += 1
        pair_maps.append(mp)
        pair_inv.append(inv)
        pair_lists.append(list(range(min(mp.values()), max(mp.values()) + 1)))
    domain_n = next_id
    Usum = sum(len(mp) for mp in pair_maps)

    # bit incidence
    bit_edges = []
    if not randomize:
        for j, w in enumerate(widths):
            for x in range(1 << w):
                for l in range(w):
                    if (x >> l) & 1:
                        bit_edges.append((chunk_ids[j][x], bitpos_ids[offs[j] + l]))
    else:
        for j, w in enumerate(widths):
            cand = [(chunk_ids[j][x], bitpos_ids[offs[j] + l])
                    for x in range(1 << w) for l in range(w)]
            k = w * (1 << (w - 1)) if w > 0 else 0
            bit_edges.extend(rng.sample(cand, k))

    # pair relations
    pair_edge_lists = []
    if not randomize:
        for fi, (ja, jb) in enumerate(fams):
            mp = pair_maps[fi]
            es = []
            for xa in range(1 << widths[ja]):
                for xb in range(1 << widths[jb]):
                    es.append((chunk_ids[ja][xa], chunk_ids[jb][xb], mp[(xa, xb)]))
            pair_edge_lists.append(es)
    else:
        for fi, (ja, jb) in enumerate(fams):
            ca, cb = chunk_ids[ja], chunk_ids[jb]
            us = pair_lists[fi]
            cand = [(a_id, b_id, u_id) for a_id in ca for b_id in cb for u_id in us]
            k = len(ca) * len(cb)
            es = [tuple(tp) for tp in rng.sample(cand, k)]
            pair_edge_lists.append(es)

    # T_Q on pair sums; constructed from the same digit tuples as T_6
    T, _ = enumerate_T(n, widths, secret)
    tq_edges = []
    for xs in T:
        x0, x1, x2, x3, x4, x5 = xs
        tq_edges.append((pair_maps[0][(x0, x1)], pair_maps[1][(x2, x3)],
                         pair_maps[2][(x4, x5)]))
    tq_edges = list(dict.fromkeys(tq_edges))
    if randomize:
        cand = list(itertools.product(*[pair_lists[fi] for fi in range(3)]))
        tq_edges = [tuple(tp) for tp in rng.sample(cand, len(tq_edges))]

    graph = graph_from_incidence(domain_n, [bit_edges] + pair_edge_lists + [tq_edges])
    prefix_total, prefix_each, covered = prefix_data(widths, offs, b, secret, t)

    S = sum(s)
    bitinc = bit_incidence_count(widths)
    unary_sorts = S + b + Usum
    pair_tuple_count = sum(len(es) for es in pair_edge_lists)
    TQ = len(tq_edges)
    domain = S + b + Usum
    N_rep = domain + unary_sorts + bitinc + pair_tuple_count + TQ + prefix_total
    N_min = domain + bitinc + pair_tuple_count + TQ + prefix_total
    N_inc = domain + bitinc + pair_tuple_count + TQ
    return {
        "name": name, "b": b, "M": M, "widths": widths, "offsets": offs,
        "s": s, "S": S, "Usum": Usum, "domain": domain,
        "unary_sorts": unary_sorts, "bitinc": bitinc,
        "pair_tuples": pair_tuple_count, "TQ": TQ, "prefix": prefix_total,
        "N_rep": N_rep, "N_min": N_min, "N_inc": N_inc,
        "graph": graph, "T": T, "tq_edges": tq_edges,
        "chunk_ids": chunk_ids, "bitpos_ids": bitpos_ids,
        "bit_edges": bit_edges, "pair_maps": pair_maps, "pair_inv": pair_inv,
        "fams": fams, "pair_lists": pair_lists,
    }


# ---------------------------------------------------------------------------
# Formula evaluators on tiny constructed structures
# ---------------------------------------------------------------------------
def eval_direct_formula(st, t, secret):
    widths = st["widths"]; offs = st["offsets"]
    b = st["b"]; n = None
    solutions = []
    for xs in st["T"]:
        if prefix_ok(xs, widths, offs, b, secret, t):
            K = sum(x << off for x, off in zip(xs, offs))
            solutions.append(K)
    return solutions


def eval_pair_formula(st, t, secret, n):
    widths = st["widths"]; offs = st["offsets"]; b = st["b"]
    # inverse decode each T_Q triple to chunk digit tuple
    solutions = []
    for (u0, u1, u2) in st["tq_edges"]:
        xa0, xb0 = st["pair_inv"][0][u0]
        xa1, xb1 = st["pair_inv"][1][u1]
        xa2, xb2 = st["pair_inv"][2][u2]
        xs = (xa0, xb0, xa1, xb1, xa2, xb2)
        if prefix_ok(xs, widths, offs, b, secret, t):
            K = sum(x << off for x, off in zip(xs, offs))
            solutions.append(K)
    return solutions


def full_graph_counts(fx, t):
    name, p, a, bcur, n, G, secret = fx
    b = (n - 1).bit_length()
    Q = ec_mul(secret, G, p, a)
    # domain: scalar elements s in 0..n-1 and distinct point elements [s]G
    # Graph(s,p) has n tuples.  Prefix unary predicate counts scalars < n
    # whose top t bits equal those of secret's b-bit expansion.
    prefix_tuples = 0
    matches = []
    for s in range(n):
        ok = True
        for pos in range(b - t, b):
            if ((s >> pos) & 1) != ((secret >> pos) & 1):
                ok = False
                break
        if ok:
            prefix_tuples += 1
            if ec_mul(s, G, p, a) == Q:
                matches.append(s)
    domain = 2 * n
    unary = 2 * n             # explicit scalar/point sort predicates
    graph_tuples = n
    q_tuples = 1              # singleton Q (constant symbol uses 0 tuples)
    N_rep = domain + unary + graph_tuples + q_tuples + prefix_tuples
    N_min = domain + graph_tuples + q_tuples + prefix_tuples
    return {
        "domain": domain, "unary": unary, "graph_tuples": graph_tuples,
        "q_tuples": q_tuples, "prefix": prefix_tuples,
        "N_rep": N_rep, "N_min": N_min, "matches": matches,
    }


# ---------------------------------------------------------------------------
# Main experiment
# ---------------------------------------------------------------------------
def main():
    t0 = time.time()
    out = []
    def P(s=""):
        out.append(s)
        print(s)

    P("TWIN_WIDTH_TOY: first-order inversion on bounded-twin-width structures")
    P("CODEX_NEXT_IDEAS_6.md Priority 8 / Sec.3; deterministic fixture study")
    P("COMMAND: python twin_width_toy.py")
    P(f"SEED={SEED}; Python {sys.version.split()[0]}")
    P("")

    # ------------------------------------------------------------------
    P("[1] Fixtures and arithmetic verification")
    verified = {}
    for fx in FIXTURES:
        Q = verify_fixture(fx)
        verified[fx[0]] = Q
        name, p, a, bcur, n, G, secret = fx
        b = (n - 1).bit_length()
        P(f"  {name:7s} p={p:3d} a={a:3d} b_curve={bcur:3d} n={n:3d} "
          f"G={G} secret={secret:3d} Q={Q} b={b}  #E(F_p)=n verified, nG=O")
    P("")

    # ------------------------------------------------------------------
    P("[2] Explicit fixed FO formulas and tuple/quantifier audit")
    P("  (F1) full scalar-point graph:")
    P("       phi_full = exists s exists p [ Graph(s,p) & Q(p) & Prefix(s) ]")
    P("       quantifiers: 2 existential; vars=2; atomic: Graph/2, Q/1, Prefix/1")
    P("  (F2) direct M-chunk structure:")
    P("       phi_T(M) = exists x0 ... exists x_{M-1} [ T_M(x0,...,x_{M-1})")
    P("                   & Prefix_0(x0) & ... & Prefix_{M-1}(x_{M-1}) ]")
    P("       quantifiers: M existential; vars=M; atoms: T_M/M + M unary prefix")
    P("       T_M(x)  <=>  sum_j x_j 2^{offset_j} == k (mod n)  [answer-bearing]")
    P("  (F3) pairwise M=6 structure:")
    P("       phi_pair = exists x0..x5,u,v,w [")
    P("          R01(x0,x1,u) & R23(x2,x3,v) & R45(x4,x5,w) & TQ(u,v,w)")
    P("          & Prefix_0(x0) & ... & Prefix_5(x5) ]")
    P("       quantifiers: 9 existential; vars=9; atoms: 3 ternary pair tables,")
    P("       1 ternary top relation, 6 unary prefix predicates")
    P("  Prefix encoding: top t=floor(b/2) bits; unary chunk predicates are")
    P("  materialised and counted as tuples; t=0 means no prefix relation.")
    P("")

    P("  Fixture full scalar-point graph (F1) representation counts:")
    P("    fixture  n   b  t  domain  unary  Graph  Q  Prefix  N_rep  N_min  matches")
    full_rows = {}
    for fx in FIXTURES:
        name = fx[0]; secret = fx[6]; n = fx[4]; b = (n - 1).bit_length()
        t = b // 2
        fc = full_graph_counts(fx, t)
        full_rows[name] = fc
        P(f"    {name:7s} {n:3d} {b:2d} {t:2d}  {fc['domain']:6d}  {fc['unary']:5d}"
          f"  {fc['graph_tuples']:5d}  {fc['q_tuples']:1d}  {fc['prefix']:6d}"
          f"  {fc['N_rep']:5d}  {fc['N_min']:5d}  {fc['matches']}")
    P("    (matches=1 for every fixture: phi_full returns only the secret scalar)")
    P("")

    # Direct chunk counts table
    P("  Direct M-chunk structures (F2), exact tuple counts for t=floor(b/2):")
    P("    fixture  M  widths          S  bitinc  |T_M|  prefix  domain  unary"
      "  N_rep  N_min  N_inc  quant")
    direct_structs = {}
    direct_summary = []
    for fx in FIXTURES:
        name = fx[0]; secret = fx[6]; n = fx[4]; b = (n - 1).bit_length()
        t = b // 2
        for M in [2, 3, 4, 6]:
            if M > b:
                continue
            st = build_direct_structure(fx, M, t)
            direct_structs[(name, M)] = st
            sols = eval_direct_formula(st, t, secret)
            assert sols == [secret] or (sols == [secret, secret + n] and t == 0), \
                (name, M, sols, secret)
            for K in sols:
                assert K % n == secret
                assert ec_mul(K, fx[5], fx[1], fx[2]) == verified[name]
            direct_summary.append(st)
            P(f"    {name:7s} {M:2d}  {str(st['widths']):14s} {st['S']:4d}"
              f"  {st['bitinc']:6d}  {st['Tcount']:5d}  {st['prefix']:6d}"
              f"  {st['domain']:6d}  {st['unary_sorts']:5d}  {st['N_rep']:5d}"
              f"  {st['N_min']:5d}  {st['N_inc']:5d}  {M:5d}")
    P("    All T_M witnesses verified: every tuple K satisfies K mod n = secret")
    P("    and [K]G = Q; with t>=1 the single witness is K=secret.")
    P("")

    # Counts of alternative complete tables
    P("  Complete top-table / answer-bearing relation size comparison:")
    P("    fixture  n   b  M  widths          |T_M|  full_top=2^b  first_pair_tables"
      "  BSGS_ops  scan_ops  n^(1/3)")
    alt_rows = []
    for fx in FIXTURES:
        name = fx[0]; n = fx[4]; b = (n - 1).bit_length(); secret = fx[6]
        for M in [2, 3, 4, 6]:
            if M > b:
                continue
            widths = split_widths(b, M)
            T, _ = enumerate_T(n, widths, secret)
            s = [1 << w for w in widths]
            if M == 2:
                first = s[0] * s[1]
            elif M == 3:
                first = s[0] * s[1]
            elif M == 4:
                first = s[0] * s[1] + s[2] * s[3]
            else:
                first = s[0] * s[1] + s[2] * s[3] + s[4] * s[5]
            full_top = 1 << b
            bsgs = 2 * (math.isqrt(n - 1) + 1)
            scan = 1 << b
            cube = n ** (1.0 / 3.0)
            alt_rows.append((name, n, b, M, widths, len(T), full_top, first, bsgs, scan, cube))
            P(f"    {name:7s} {n:3d} {b:2d} {M:2d}  {str(widths):14s} {len(T):5d}"
              f"  {full_top:12d}  {first:17d}  {bsgs:8d}  {scan:8d}  {cube:7.3f}")
    P("    full_top=2^b enumerates all chunk tuples (answer-independent table")
    P("    size, Theta(n)); first_pair_tables sums the first-level sum tables.")
    P("    BSGS_ops=2*ceil(sqrt(n)); scan_ops=2^b sequential additions.")
    P("")

    # Pair structure counts
    P("  Pairwise M=6 structures (F3), exact tuple counts for t=floor(b/2):")
    P("    fixture  b  widths          s             S  Usum  bitinc  pair_tuples"
      "  TQ  prefix  domain  unary  N_rep  N_min  N_inc  quant")
    pair_structs = {}
    for fx in FIXTURES:
        name = fx[0]; n = fx[4]; b = (n - 1).bit_length(); secret = fx[6]
        if b < 6:
            continue
        t = b // 2
        st = build_pair_structure(fx, t)
        pair_structs[name] = st
        sols = eval_pair_formula(st, t, secret, n)
        assert sols == [secret], (name, sols, secret)
        K = sols[0]
        assert K % n == secret and ec_mul(K, fx[5], fx[1], fx[2]) == verified[name]
        P(f"    {name:7s} {b:2d}  {str(st['widths']):14s} {str(st['s']):14s}"
          f" {st['S']:3d}  {st['Usum']:4d}  {st['bitinc']:6d}  {st['pair_tuples']:11d}"
          f"  {st['TQ']:2d}  {st['prefix']:6d}  {st['domain']:6d}  {st['unary_sorts']:5d}"
          f"  {st['N_rep']:5d}  {st['N_min']:5d}  {st['N_inc']:5d}  {9:5d}")
    P("    Both F3 formulas evaluated: exactly one witness K (the secret); no")
    P("    spurious witness.  All relation sizes are exact enumerated counts.")
    P("")
    # existence (t=0) vs prefix (t=1) on E3_7 with secret 0 (two K reps)
    fx0 = ("E3_7", 3, 2, 1, 7, (0, 1), 0)
    st0_0 = build_direct_structure(fx0, 2, 0)
    st0_1 = build_direct_structure(fx0, 2, 1)
    sol_t0 = eval_direct_formula(st0_0, 0, 0)
    sol_t1 = eval_direct_formula(st0_1, 1, 0)
    assert sol_t0 == [0, 7] and sol_t1 == [0], (sol_t0, sol_t1)
    P("  Existence vs prefix witness check (E3_7, secret=0, M=2, b=3):")
    P(f"    |T_2|={st0_0['Tcount']} (K=0 and K=7 both =0 mod 7); t=0 formula")
    P(f"    returns K={sol_t0} (both reconstruct scalar 0 mod 7); t=1 prefix")
    P(f"    (top bit 0) returns K={sol_t1} only.  Prefix unary tuples t=1:"
      f" {st0_1['prefix']}.")
    P("")

    # ------------------------------------------------------------------
    P("[3] Twin-width: exact search on tiny structures and planted positives")
    P("  Incidence graph = domain elements + one vertex per non-unary tuple.")
    P("  Exact partition-DP result (mode=exact) vs LB0/greedy for larger.")
    P("")

    # Exact tiny arithmetic cores (direct chunk structure with T only? use full)
    P("  (a) Tiny curve/chunk direct structures:")
    P("    fixture  M  b  domain  bitinc  |T|  N_inc  mode       tw  states"
      "  LB0  greedy")
    for fx in FIXTURES[:3]:  # E3_7, E17_11, E11_13
        name = fx[0]; secret = fx[6]; n = fx[4]; b = (n - 1).bit_length()
        t = b // 2
        for M in [2]:
            st = build_direct_structure(fx, M, t)
            adj = st["graph"]
            r = measure_width(adj, exact_limit=12, trials=2, sample=120)
            P(f"    {name:7s} {M:2d} {b:2d}  {st['domain']:6d}  {st['bitinc']:6d}"
              f"  {st['Tcount']:3d}  {r['N']:5d}" + width_tail(r))
    # exact core with only T_M relation (no bit-incidence) for tiny fixtures
    P("  (b) Tiny direct chunks with T_M only (no bit-incidence component):")
    P("    fixture  M  widths        domain  |T|  N_inc  mode       tw  states"
      "  LB0  greedy")
    for fx in FIXTURES[:3]:
        name = fx[0]; secret = fx[6]; n = fx[4]; b = (n - 1).bit_length()
        t = b // 2
        M = 2
        widths = split_widths(b, M)
        T, offs = enumerate_T(n, widths, secret)
        domain = sum(1 << w for w in widths)
        # vertices: chunk elements, T tuple node(s)
        chunk_ids = []
        nid = 0
        for j, w in enumerate(widths):
            chunk_ids.append(list(range(nid, nid + (1 << w))))
            nid += 1 << w
        edges = [tuple(chunk_ids[j][xs[j]] for j in range(M)) for xs in T]
        adj = graph_from_incidence(domain, [edges])
        r = measure_width(adj, exact_limit=12, trials=2, sample=120)
        P(f"    {name:7s} {M:2d}  {str(widths):12s}  {domain:6d}  {len(T):3d}"
          f"  {r['N']:5d}" + width_tail(r))
    P("")

    P("  (c) Exact small graph controls (positive = bounded width):")
    controls_exact = [
        ("P9 path", path_graph(9)),
        ("C9 cycle", cycle_graph(9)),
        ("K1,8 star", star_graph(9)),
        ("K4,4 complete bipartite", complete_bipartite(4, 4)),
    ]
    P("    graph                      N  mode    tw  states")
    ctrl_exact_results = {}
    for label, adj in controls_exact:
        tw, states = exact_twin_width(adj)
        ctrl_exact_results[label] = tw
        P(f"    {label:25s} {len(adj):2d}  exact  {tw:3d}  {states:5d}")
    P("")

    # Pair core exact s=2 and heuristic s=3..5
    P("  (d) Pair-relation incidence core: X,Y (s each), U (s^2), tuple nodes (s^2)")
    P("    s   N   edges  mode       tw  states  LB0  greedy  random_inc_greedy"
      "  random_inc_LB0")
    pair_core_rows = []
    for s in [2, 3, 4, 5]:
        # deterministic pair core incidence graph
        X = list(range(s))
        Y = list(range(s, 2 * s))
        U = [2 * s + i for i in range(s * s)]
        Tn = [2 * s + s * s + i for i in range(s * s)]
        N = 2 * s + 2 * s * s
        adj = [0] * N
        for fi in [0]:
            for i in range(s):
                for j in range(s):
                    u = U[i * s + j]
                    t = Tn[i * s + j]
                    for z in (X[i], Y[j], u):
                        adj[t] |= 1 << z
                        adj[z] |= 1 << t
        r = measure_width(adj, exact_limit=12, trials=2, sample=400)
        # random 3-partite incidence with same part sizes and tuple count s^2
        rng = random.Random(SEED + 100 + s)
        all_triples = [(x, y, u) for x in X for y in Y for u in U]
        redges = rng.sample(all_triples, s * s)
        radj = graph_from_incidence(2 * s + s * s, [redges])
        rr = measure_width(radj, exact_limit=12, trials=2, sample=400)
        Nn, Ee, dens = graph_stats(adj)
        pair_core_rows.append((s, r, rr, dens))
        P(f"    {s:2d} {r['N']:4d} {Ee:6d}" + width_tail(r)
          + f"  {width_value(rr):>17s}  {width_lb(rr):>13s}")
    P("")

    # ------------------------------------------------------------------
    P("[4] Twin-width: full direct/pair structures and controls (heuristic marked)")
    P("")

    P("  (a) Direct structure full incidence graphs (all fixtures/M):")
    P("    fixture  M  widths        N_inc  mode       tw  states  LB0  greedy"
      "  rand_LB0  rand_greedy")
    direct_width_rows = []
    for fx in FIXTURES:
        name = fx[0]; n = fx[4]; b = (n - 1).bit_length(); secret = fx[6]
        t = b // 2
        for M in [2, 3, 4, 6]:
            if M > b:
                continue
            st = direct_structs[(name, M)]
            adj = st["graph"]
            r = measure_width(adj, exact_limit=12, trials=1, sample=150)
            # random incidence control (same domain, same tuple counts)
            rst = build_direct_structure(fx, M, t, randomize=True, seed=SEED + 500 + M)
            radj = rst["graph"]
            rr = measure_width(radj, exact_limit=12, trials=1, sample=150)
            direct_width_rows.append((name, M, st, r, rr))
            P(f"    {name:7s} {M:2d}  {str(st['widths']):12s}  {r['N']:5d}"
              + width_tail(r)
              + f"  {width_lb(rr):>8s}  {width_value(rr):>11s}")
    P("    (random control: same domain/part sizes and same tuple counts, random")
    P("     incidence tuples; random T_M tuples of the same size)")
    P("")

    P("  (b) Pairwise M=6 structures (T101,T211) and controls:")
    P("    item                      N_inc  edges  mode       tw  states  LB0  greedy")
    pair_width_rows = []
    for name in ["T101", "T211"]:
        st = pair_structs[name]
        adj = st["graph"]
        r = measure_width(adj, exact_limit=12, trials=1, sample=150)
        N, E, dens = graph_stats(adj)
        pair_width_rows.append((name, st, r, adj, dens))
        P(f"    {(name + ' pair structure'):25s} {r['N']:5d}  {E:5d}" + width_tail(r))
        for rep in [1, 2]:
            rst = build_pair_structure(FIXTURES_BY_NAME[name], (st["b"] // 2),
                                       randomize=True, seed=SEED + 900 + rep)
            radj = rst["graph"]
            rr = measure_width(radj, exact_limit=12, trials=1, sample=150)
            Rn, Re, Rd = graph_stats(radj)
            P(f"      {'random incidence rep' + str(rep):23s} {rr['N']:5d}  {Re:5d}"
              + width_tail(rr))
        # same N,E Erdos-Renyi graph negative control
        gadj = random_graph_like(N, E, SEED + 1900)
        gr = measure_width(gadj, exact_limit=12, trials=1, sample=150)
        P(f"      {'random G(N,p) same E':23s} {gr['N']:5d}  {E:5d}" + width_tail(gr))
        # planted low-twin-width positive control with same N (blow-up of C5)
        gsize = N // 5
        badj = blowup_cycle(gsize, 5)
        br = measure_width(badj, exact_limit=12, trials=1, sample=150)
        P(f"      {'planted C5 blowup':23s} {br['N']:5d}  "
          f"{sum(a.bit_count() for a in badj)//2:5d}" + width_tail(br))
        padj = path_graph(N)
        pr = measure_width(padj, exact_limit=12, trials=1, sample=150)
        P(f"      {'planted path P_N':23s} {pr['N']:5d}  "
          f"{sum(a.bit_count() for a in padj)//2:5d}" + width_tail(pr))
        dadj = random_graph_like(N, (N * (N - 1)) // 4, SEED + 2900)
        dr = measure_width(dadj, exact_limit=12, trials=1, sample=150)
        P(f"      {'dense random G(N,1/2)':23s} {dr['N']:5d}  "
          f"{sum(a.bit_count() for a in dadj)//2:5d}" + width_tail(dr))
    P("")

    # Also planted low-width blowup at small N=15 (heuristic marked)
    P("  (c) Additional planted positive / random controls:")
    P("    graph                      N  edges  mode       tw  states  LB0  greedy")
    for label, adj in [
        ("C5 blowup class 3", blowup_cycle(3, 5)),
        ("C5 blowup class 7", blowup_cycle(7, 5)),
        ("random G(15,.5) seed7", random_graph_like(15, 15 * 14 // 4, SEED + 77)),
        ("random G(40,.5) seed9", random_graph_like(40, 40 * 39 // 4, SEED + 99)),
    ]:
        r = measure_width(adj, exact_limit=12, trials=1, sample=150)
        N, E, dens = graph_stats(adj)
        P(f"    {label:25s} {N:3d}  {E:5d}" + width_tail(r))
    P("")

    # ------------------------------------------------------------------
    P("[5] Construction / reconstruction costs and stopping verdict")
    P("  C_structure for answer-bearing T_M: brute-force scan 2^b=[n,2n) group")
    P("  operations; meet-in-the-middle/BSGS needs ~2*ceil(sqrt(n)) group ops")
    P("  and ~ceil(sqrt(n)) memory (or sqrt(n) time, low memory Pollard rho).")
    P("  Asymptotically these are Theta(n) or sqrt(n), both >> n^(1/3).")
    P("  best_pair3sum_search = |U_a|*|U_b| for the two smallest pair-sum tables;")
    P("  toy widths are uneven because b<=8, so this is only a lower proxy for")
    P("  the equal-chunk asymptotic n^(2/3) 3SUM search over three n^(1/3) sets.")
    P("")
    P("  Fixture  n  b  C_structure_scan  C_structure_BSGS  n^(1/3)"
      "  best_pair3sum_search  C_reconstruct_adds")
    for fx in FIXTURES:
        name = fx[0]; n = fx[4]; b = (n - 1).bit_length(); secret = fx[6]
        scan = 1 << b
        bsgs = 2 * (math.isqrt(n - 1) + 1)
        cube = n ** (1.0 / 3.0)
        if b >= 6:
            st = pair_structs[name]
            s = st["s"]
            pair_sizes = sorted([s[0] * s[1], s[2] * s[3], s[4] * s[5]])
            search = pair_sizes[0] * pair_sizes[1]
        else:
            search = "-"
        rec = b + 2 * (n.bit_length())  # assemble bits + double-and-add verify
        P(f"  {name:7s} {n:3d} {b:2d}  {scan:16d}  {bsgs:16d}  {cube:7.3f}"
          f"  {str(search):>20s}  {rec:18d}")
    P("")
    P("  VERDICT (pre-registered stopping rule):")
    P("  - A fixed FO sentence exists on every constructed augmented structure")
    P("    (F1/F2/F3) and was evaluated exactly on the toys; all return the")
    P("    correct scalar witness(es).")
    P("  - NO fixed FO sentence was constructed on an affordable, publicly")
    P("    constructible structure.  Without answer-bearing T_M / T_Q the")
    P("    signature cannot tie the chosen chunks to Q in fixed FO (see .md).")
    P("  - Including T_M / T_Q makes the formula tiny (M or 9 quantifiers) and")
    P("    the structure small, but constructing T_M / T_Q solves ECDLP:")
    P("    C_structure >= sqrt(n) generic / Theta(n) exhaustive >> n^(1/3).")
    P("  - Replacing T by complete tables gives N_rep >= full_top = 2^b ~ n")
    P("    (or first pair tables n^(2/3) etc.), already unaffordable.")
    P("  - Conditional width diagnostics: direct structures are low/moderate;")
    P("    pair-table structures grow with pair-table size (core s=2..5: exact")
    P("    tw=2 at s=2, greedy 3,5,5 for s=3,4,5), lie in the same small band")
    P("    as same-density random incidence structures, above planted low-width")
    P("    controls (1-2), and well below dense random G(N,1/2) (greedy 25/35).")
    P("  - STOP per Priority 8 stopping rule; no O(n^(1/3))/ECDLP claim.")
    P("")
    P(f"RUNTIME_SECONDS={time.time() - t0:.3f}")
    return out


FIXTURES_BY_NAME = {fx[0]: fx for fx in FIXTURES}

if __name__ == "__main__":
    main()
