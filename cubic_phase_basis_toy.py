#!/usr/bin/env python3
"""Smallest exact finite verification for the basis-independent cubic-phase obstruction.

Self-contained, deterministic, standard library only.

Objects
-------
A cubic Boolean phase f on F_2^N is represented by its alternating trilinear
third additive derivative T_f(a,b,c) = Delta_a Delta_b Delta_c f, encoded as a
list of triples (i,j,k), i<j<k, meaning T_f = sum x_i ^ x_j ^ x_k (the cubic
ANF monomials are in bijection with these triples).

For each form we compute:
  * the exact contraction-rank distribution {rank B_v : v != 0}, where
    B_v(u,w) = T_f(v,u,w);
  * the proved contraction-rank lower bound on r* = N - max dim isotropic U;
  * for N <= 7, the exact maximum isotropic dimension by exhaustive RREF
    subspace enumeration;
  * for the multiplier AND components w <= 4, the explicit upper bound
    r* <= w and matching rank-count lower bound r* >= w.

Run:  python cubic_phase_basis_toy.py
"""

import itertools
import random
import sys
import time
from collections import Counter


# ---------------------------------------------------------------------------
# Basic GF(2) linear algebra and alternating trilinear forms
# ---------------------------------------------------------------------------

def rank_f2(rows):
    """Rank over F_2 of a list of integer bit-vectors."""
    basis = {}
    r = 0
    for x in rows:
        while x:
            p = x.bit_length() - 1
            if p in basis:
                x ^= basis[p]
            else:
                basis[p] = x
                r += 1
                break
    return r


def contraction_rows(v, triples, n):
    """Rows of the alternating matrix B_v(u,w) = T(v,u,w)."""
    rows = [0] * n
    for (i, j, k) in triples:
        if (v >> i) & 1:
            rows[j] ^= 1 << k
            rows[k] ^= 1 << j
        if (v >> j) & 1:
            rows[i] ^= 1 << k
            rows[k] ^= 1 << i
        if (v >> k) & 1:
            rows[i] ^= 1 << j
            rows[j] ^= 1 << i
    return rows


def wedge_vec(u, v, triples, n):
    """Bit-vector b with T(u,v,w) = popcount(b & w) mod 2 for all w."""
    b = 0
    for (i, j, k) in triples:
        a = (u >> i) & 1
        bb = (u >> j) & 1
        c = (u >> k) & 1
        d = (v >> i) & 1
        e = (v >> j) & 1
        f = (v >> k) & 1
        if (a * e) ^ (bb * d):
            b ^= 1 << k
        if (a * f) ^ (c * d):
            b ^= 1 << j
        if (bb * f) ^ (c * e):
            b ^= 1 << i
    return b


def eval_T(u, v, w, triples, n):
    return (wedge_vec(u, v, triples, n) & w).bit_count() & 1


def is_isotropic_basis(basis, triples, n):
    """True iff T(u,v,w)=0 for all u,v,w in span(basis)."""
    d = len(basis)
    if d < 3:
        return True
    for i in range(d):
        for j in range(i + 1, d):
            wv = wedge_vec(basis[i], basis[j], triples, n)
            for k in range(j + 1, d):
                if (wv & basis[k]).bit_count() & 1:
                    return False
    return True


def rank_distribution(n, triples):
    """Exact multiset of ranks rank(B_v) for all nonzero v in F_2^n.

    Enumerates all 2^n - 1 nonzero vectors in Gray-code order; each step
    XOR-updates the contraction matrix rows by one precomputed slice.
    """
    slices = [contraction_rows(1 << i, triples, n) for i in range(n)]
    rows = [0] * n
    prev = 0
    cnt = Counter()
    for k in range(1, 1 << n):
        g = k ^ (k >> 1)
        bit = (g ^ prev).bit_length() - 1
        sl = slices[bit]
        for j in range(n):
            rows[j] ^= sl[j]
        prev = g
        cnt[rank_f2(rows)] += 1
    return cnt


def rank_lower_bound(n, dist):
    """Proved lower bound on r* from contraction-rank counting.

    For an isotropic subspace U of codimension t, every nonzero v in U has
    rank(B_v) <= 2t, so 2^(n-t)-1 <= |L_t| where
    L_t = {v != 0 : rank(B_v) <= 2t}.  If this fails at t, no isotropic
    subspace of codimension t exists.  Failure is downward closed in t.
    """
    fails = []
    for t in range(n + 1):
        lt = sum(c for rk, c in dist.items() if rk <= 2 * t)
        if lt < (1 << (n - t)) - 1:
            fails.append(t)
    lb = (max(fails) + 1) if fails else 0
    return lb, fails


# ---------------------------------------------------------------------------
# ANF / finite-difference sanity checks
# ---------------------------------------------------------------------------

def anf_eval(anf, x):
    s = 0
    for m in anf:
        if (x & m) == m:
            s ^= 1
    return s


def triples_from_anf(anf):
    out = []
    for m in anf:
        if m.bit_count() == 3:
            idx = [i for i in range(m.bit_length()) if (m >> i) & 1]
            out.append(tuple(idx))
    return sorted(out)


def check_finite_differences():
    """Check Delta_a Delta_b Delta_c f equals the trilinear form, plus
    alternating/trilinear identities, on random cubic ANFs."""
    rng = random.Random(20261216)
    checks = 0
    for n in range(3, 7):
        masks = [1 << i for i in range(n)]
        monomials = []
        for d in range(0, 4):
            for comb in itertools.combinations(range(n), d):
                m = 0
                for i in comb:
                    m |= 1 << i
                monomials.append(m)
        for _ in range(8):
            anf = set()
            for m in monomials:
                if rng.getrandbits(1):
                    anf ^= {m}
            triples = triples_from_anf(anf)
            for _ in range(6):
                a = rng.randrange(1 << n)
                b = rng.randrange(1 << n)
                c = rng.randrange(1 << n)
                x = rng.randrange(1 << n)
                fd = 0
                for sub in range(8):
                    y = x
                    if sub & 1:
                        y ^= a
                    if sub & 2:
                        y ^= b
                    if sub & 4:
                        y ^= c
                    fd ^= anf_eval(anf, y)
                tv = eval_T(a, b, c, triples, n)
                assert fd == tv
                checks += 1
                # alternating
                assert eval_T(a, a, c, triples, n) == 0
                assert eval_T(a, b, b, triples, n) == 0
                # trilinear in first argument
                ap = rng.randrange(1 << n)
                assert (eval_T(a ^ ap, b, c, triples, n)
                        == (eval_T(a, b, c, triples, n)
                            ^ eval_T(ap, b, c, triples, n)))
                checks += 3
    return checks


# ---------------------------------------------------------------------------
# Exact exhaustive subspace search for tiny N (<= 7)
# ---------------------------------------------------------------------------

def all_subspaces_isotropic(n, triples):
    """Enumerate every subspace of F_2^n via its unique RREF basis.

    Returns (max isotropic dimension, example basis, iso counts by dim,
    total subspace counts by dim).  For n=7 there are 29212 subspaces.
    """
    count_iso = [0] * (n + 1)
    count_all = [0] * (n + 1)
    maxdim = 0
    example = None
    for d in range(n + 1):
        for piv in itertools.combinations(range(n), d):
            pivset = set(piv)
            nonpiv = [q for q in range(n) if q not in pivset]
            subset_choices = []
            for p in piv:
                opts = [q for q in nonpiv if q < p]
                vals = []
                for r in range(len(opts) + 1):
                    for comb in itertools.combinations(opts, r):
                        x = 0
                        for q in comb:
                            x |= 1 << q
                        vals.append(x)
                subset_choices.append(vals)
            for combo in itertools.product(*subset_choices):
                count_all[d] += 1
                basis = [(1 << p) | combo[idx] for idx, p in enumerate(piv)]
                iso = True
                if d >= 3:
                    wedges = {}
                    for i in range(d):
                        for j in range(i + 1, d):
                            wedges[(i, j)] = wedge_vec(basis[i], basis[j],
                                                       triples, n)
                    for i in range(d):
                        for j in range(i + 1, d):
                            wv = wedges[(i, j)]
                            for k in range(j + 1, d):
                                if (wv & basis[k]).bit_count() & 1:
                                    iso = False
                                    break
                            if not iso:
                                break
                        if not iso:
                            break
                if iso:
                    count_iso[d] += 1
                    if d > maxdim:
                        maxdim = d
                        example = basis
    return maxdim, example, count_iso, count_all


def transform_form(n, triples, cols):
    """Pull back T by an invertible linear map A with columns cols[a]."""
    out = []
    for a in range(n):
        for b in range(a + 1, n):
            wv = wedge_vec(cols[a], cols[b], triples, n)
            for c in range(b + 1, n):
                if (wv & cols[c]).bit_count() & 1:
                    out.append((a, b, c))
    return out


def random_invertible_cols(rng, n):
    while True:
        cols = [rng.randrange(1, 1 << n) for _ in range(n)]
        if rank_f2(cols) == n:
            return cols


def min_vertex_cover(n, edges):
    """Brute-force minimum hitting set of hyperedges (used only for N <= 7)."""
    for k in range(n + 1):
        for comb in itertools.combinations(range(n), k):
            s = set(comb)
            ok = True
            for e in edges:
                if not (s & set(e)):
                    ok = False
                    break
            if ok:
                return k, comb
    return None, None


# ---------------------------------------------------------------------------
# Multiplier AND-constraint cubic components
# ---------------------------------------------------------------------------

def build_and_form(w, truncated=True):
    """Variables: a_i (0..w-1), b_j (w..2w-1), lambda_{ij} (after 2w).

    Cubic phase f_w = sum lambda_{ij} a_i b_j over i+j<w (truncated) or all
    (i,j) (full rectangle).  Returns (n, triples, meta).
    """
    nxt = 2 * w
    triples = []
    lam = {}
    for i in range(w):
        for j in range(w):
            if truncated and i + j >= w:
                continue
            lam[(i, j)] = nxt
            triples.append((i, w + j, nxt))
            nxt += 1
    edges = [frozenset(t) for t in triples]
    if truncated:
        anti = []
        for i in range(w):
            j = w - 1 - i
            anti.append(frozenset((i, w + j, lam[(i, j)])))
    else:
        anti = []
        for i in range(w):
            j = i
            anti.append(frozenset((i, w + j, lam[(i, j)])))
    meta = {"w": w, "truncated": truncated, "lam": lam, "edges": edges,
            "anti": anti}
    return nxt, sorted(triples), meta


def verify_multiplier_component(w, truncated=True, verbose=True):
    n, triples, meta = build_and_form(w, truncated=truncated)
    t0 = time.perf_counter()
    dist = rank_distribution(n, triples)
    t_rank = time.perf_counter() - t0
    assert sum(dist.values()) == (1 << n) - 1
    assert all(rk % 2 == 0 for rk in dist)
    lb, fails = rank_lower_bound(n, dist)

    # explicit upper bound r* <= w: coordinate subspace U = {all a_i = 0}
    basis = [1 << j for j in range(w, n)]
    assert len(basis) == n - w
    assert is_isotropic_basis(basis, triples, n)

    # monomial hypergraph minimum vertex cover (history-independent here)
    cover = None
    if n <= 18:
        cover, _ = min_vertex_cover(n, meta["edges"])

    # anti-diagonal / diagonal disjoint hyperedges certificate
    anti = meta["anti"]
    assert len(anti) == w
    union_size = sum(len(e) for e in anti)
    assert union_size == 3 * w  # pairwise disjoint
    assert all(e in meta["edges"] for e in anti)

    # contraction-count certificate at t = w - 1
    t = w - 1
    lt = sum(c for rk, c in dist.items() if rk <= 2 * t)
    threshold = (1 << (n - t)) - 1
    assert lt < threshold
    assert lb == w
    assert n - w == n - lb
    dt = time.perf_counter() - t0
    if verbose:
        name = "trunc" if truncated else "full"
        print(f"  {name} w={w}: N={n}, terms={len(triples)}, "
              f"cover_r={cover}, rank_lb={lb}, upper_codim={w}, "
              f"r*={w} (squeezed), w/3={w/3:.4f}, "
              f"r*>w/3={w > w / 3}")
        print(f"    ranks: {sorted(dist.items())}")
        print(f"    cert t={t}: |L_{t}|=rank<={2*t} count={lt} < "
              f"2^(N-t)-1={threshold}; fails t={fails}")
        print(f"    upper U={{a_i=0}} dim={n-w}, isotropic=True; "
              f"anti-diagonal/disjoint edges={w}; time={dt:.3f}s")
    return {"w": w, "n": n, "terms": len(triples), "cover": cover, "lb": lb,
            "rstar": w, "dist": dist, "fails": fails, "time": dt}


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    t_start = time.perf_counter()
    print("CUBIC PHASE BASIS-INDEPENDENT TOY (r* = N - max dim isotropic U)")
    print("command: python cubic_phase_basis_toy.py")
    print("python:", sys.version.split()[0])
    print()

    # 1. finite-difference checks
    print("=" * 72)
    print("1. Third additive derivative / trilinearity / alternating checks")
    print("=" * 72)
    t0 = time.perf_counter()
    checks = check_finite_differences()
    print(f"random cubic ANFs N=3..6, random x,a,b,c: {checks} checks passed")
    print(f"  (Delta_a Delta_b Delta_c f == T_f(a,b,c); T(a,a,c)=T(a,b,b)=0;")
    print(f"   T is F2-linear in each argument) time={time.perf_counter()-t0:.3f}s")
    print()

    # 2. exhaustive tiny-N subspace search
    print("=" * 72)
    print("2. Exhaustive subspace enumeration (N <= 7)")
    print("=" * 72)
    print("Unique RREF bases; isotropic iff T(ui,uj,uk)=0 for all i<j<k.")
    print("Trunc w=2 (N=7): 29212 total subspaces.")
    print()
    header = (f"{'name':14s} {'N':>2s} {'terms':>5s} {'maxiso':>6s} "
              f"{'r*':>3s} {'lb':>2s} {'cover':>5s} {'time':>7s}")
    print(header)
    print("-" * len(header))

    tests = []
    # (name, n, triples, note, print_iso_dims)
    tests.append(("zero5", 5, [], "T=0 positive control", True))
    tests.append(("decomp5", 5, [(0, 1, 2)], "a^b^c positive control", True))
    tests.append(("K4_3", 4, [(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)],
                  "e3 on 4 vars: r*<r strict gap", True))
    tests.append(("two_decomp6", 6, [(0, 1, 2), (3, 4, 5)],
                  "abc+def", False))
    tests.append(("trunc1_and", 3, [(0, 1, 2)], "w=1 AND component", True))
    n2, t2, _ = build_and_form(2, truncated=True)
    tests.append(("trunc2_and", n2, t2, "w=2 AND component", True))
    tests.append(("decomp7", 7, [(0, 1, 2)], "a^b^c on N=7", False))

    # deterministic random generic controls N=5,6,7 (density 0.5)
    for n in (5, 6, 7):
        rng = random.Random(1000 + n)
        alltr = list(itertools.combinations(range(n), 3))
        for rep in range(3):
            tr = [t for t in alltr if rng.random() < 0.5]
            if not tr:
                tr = [alltr[0]]
            tests.append((f"rand{n}_{rep}", n, sorted(tr),
                          f"random seed={1000+n} rep={rep}", False))

    results = {}
    for name, n, tr, note, print_iso in tests:
        t0 = time.perf_counter()
        dist = rank_distribution(n, tr)
        lb, fails = rank_lower_bound(n, dist)
        maxd, ex, ci, ca = all_subspaces_isotropic(n, tr)
        rstar = n - maxd
        cover, _ = min_vertex_cover(n, [tuple(x) for x in tr])
        assert lb <= rstar
        assert is_isotropic_basis(ex, tr, n) and len(ex) == maxd
        dt = time.perf_counter() - t0
        print(f"{name:14s} {n:2d} {len(tr):5d} {maxd:6d} {rstar:3d} "
              f"{lb:2d} {cover:5d} {dt:6.3f}s  {note}")
        if print_iso:
            print(f"    iso_by_dim={ci}")
            print(f"    total_by_dim={ca}")
        results[name] = (n, tr, maxd, rstar, lb, cover, ex)
    print()
    print("Strict gap check K4_3: monomial cover r=2, max isotropic dim=3,")
    print("  r*=1, example isotropic hyperplane basis "
          f"{[bin(x) for x in results['K4_3'][6]]} (e0,e1,e2+e3).")
    print("trunc2_and: exhaustive max isotropic dim 5, r*=2 matches lb=2.")
    print()

    # 3. invariance of r* and rank multiset under random GL(N,2)
    print("=" * 72)
    print("3. Basis-independence checks under random invertible linear maps")
    print("=" * 72)
    rng = random.Random(777)
    inv_checks = 0
    for name in ("K4_3", "rand6_0"):
        n, tr, maxd, rstar, lb, cover, ex = results[name]
        base_dist = rank_distribution(n, tr)
        for _ in range(3):
            cols = random_invertible_cols(rng, n)
            tr2 = transform_form(n, tr, cols)
            dist2 = rank_distribution(n, tr2)
            md2, ex2, ci2, ca2 = all_subspaces_isotropic(n, tr2)
            # rank multisets identical; exact r* identical
            assert Counter(dist2) == Counter(base_dist)
            assert dict(dist2) == dict(base_dist) or dist2 == base_dist
            assert n - md2 == rstar
            inv_checks += 1
    print(f"K4_3 (N=4) and rand6_0 (N=6), 3 random GL maps each: "
          f"{inv_checks} checks passed")
    print("  rank(B_v) multiset and exact r* unchanged (basis-independent).")
    print()

    # 4. multiplier AND components w <= 4 (truncated) and full rectangle w<=3
    print("=" * 72)
    print("4. Unavoidable multiplier AND components with independent multipliers")
    print("=" * 72)
    print("Truncated w-bit partial products: lambda_ij a_i b_j for i+j<w.")
    print("Variables: a_i, b_j, lambda_ij; N = 2w + w(w+1)/2.")
    print()
    trunc_results = []
    for w in range(1, 5):
        trunc_results.append(verify_multiplier_component(w, True))
    print()
    print("Full w x w rectangle control: lambda_ij a_i b_j for all i,j.")
    print("Variables: a_i, b_j, lambda_ij; N = 2w + w^2.")
    print()
    full_results = []
    for w in range(1, 4):
        full_results.append(verify_multiplier_component(w, False))
    print()

    # 5. summary
    print("=" * 72)
    print("5. Summary")
    print("=" * 72)
    print("Truncated AND components w=1..4: exact r* = w > w/3.")
    print("Full rectangle AND components w=1..3: exact r* = w > w/3.")
    print("Positive controls: T=0 -> r*=0; decomposable N=5 -> r*=1;")
    print("  K4_3 -> r*=1 < monomial cover r=2 (strict basis-change gap).")
    print("Random generic controls N=5..7: exact r* 1..3; contraction lower")
    print("  bound always valid (sometimes strict, e.g. rand7_0 r*=3, lb=2).")
    print("Scope: cubic phase with retained AND constraints and independent")
    print("multipliers; arbitrary invertible linear changes/conditioning are")
    print("covered by r*. No asymptotic/nonlinear-encoding/DLP claim.")
    print(f"total runtime: {time.perf_counter() - t_start:.3f} s")


if __name__ == "__main__":
    main()
