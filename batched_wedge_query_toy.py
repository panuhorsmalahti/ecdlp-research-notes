#!/usr/bin/env python3
"""
Batched multi-target wedge pair-root query (m=6, toys).

Observation: the point set
  X4 = { w : S3(a,b,w)=0 for some a,b in C }
is TARGET-INDEPENDENT.  Only the "query" sets
  Wset(T) = { w : S3(c,T,w)=0 for some c in C }
depend on the target T (~2N values), and T is 6-decomposable iff
X4 intersects Wset(T).

Instead of per-target O(N^2) pair enumeration (or storing the N^2 table X4),
we batch T targets:
  1. build a hash map w -> [target indices j with w in Wset(T_j)]
     (<= 2N entries per target; total <= 2NT entries, memory O(NT));
  2. enumerate each unordered pair a<=b in C ONCE, compute the <=2 roots w
     of S3(a,b,W)=0, and look w up in the map; mark all matching targets.
Total work: N(N+1)/2 pair checks ONCE + O(TN) Wset construction, instead of
T * N(N+1)/2 pair checks.  Memory O(NT) (or O(N^2) if one stores X4 and
queries Wsets; not done here).

For T ~ B and N ~ B^2: pair enumeration cost ~N^2 = B^4 = n^{2/3} once,
Wset cost TB^2 = B^3 = n^{1/2}, memory B^3 (vs B^4 for the full X4 table).
Optimizing beta in the index-calculus cost model still gives n^{4/7} at
beta=1/7 (same as full j=4 table / generic MITM exponent); no cube root.
"""

from __future__ import annotations

import random
import time

from wedge_line_incidence_toy import (
    FIXTURES, ec_add, ec_mul, point_from_x, pick_S, build_R2, pair_sum_roots,
    f3_coeffs, quad_roots_fp, query_root_membership, reachable_x_sets,
)


def wset_for_target(C, T, p, ac, bc):
    out = set()
    for c in C:
        for w in quad_roots_fp(f3_coeffs(c, T, p, ac, bc), p):
            out.add(w)
    return out


def make_targets(fx, B, rng, n_reach, n_rand):
    p, ac, bc, n, G, Q = fx["p"], fx["a"], fx["b"], fx["n"], fx["G"], fx["Q"]
    S = pick_S(n, G, p, ac, B, rng)
    C = pair_sum_roots(S, p, ac, bc)
    R6 = reachable_x_sets(S, 6, p, ac, bc)[6] if p <= 211 else None
    targets = []
    if R6 is not None:
        reach = sorted(R6)
        targets += [(t, True) for t in rng.sample(reach, min(n_reach, len(reach)))]
        nonpool = [t for t in range(p) if t not in R6 and point_from_x(t, p, ac, bc)]
        targets += [(t, False) for t in rng.sample(nonpool, min(n_rand, len(nonpool)))]
    else:
        pts = [point_from_x(x, p, ac, bc) for x in S]
        reach_set = set()
        tries = 0
        while len(reach_set) < n_reach and tries < 5000:
            tries += 1
            R = None
            for _ in range(6):
                P = rng.choice(pts)
                if rng.random() < 0.5:
                    P = (P[0], (-P[1]) % p)
                R = ec_add(R, P, p, ac)
            if R is not None:
                reach_set.add(R[0])
        targets += [(t, True) for t in sorted(reach_set)]
        rand_set = set()
        while len(rand_set) < n_rand:
            R = ec_mul(rng.randrange(1, n), Q, p, ac)
            if R is not None and R[0] not in C:
                rand_set.add(R[0])
        # for p=1009 we do not have R6 truth; cross-check against per-target L3
        targets += [(t, None) for t in sorted(rand_set)]
    return S, C, R6, targets


def batched_query(C, target_values, p, ac, bc):
    t0 = time.perf_counter()
    union = {}
    w_entries = 0
    for j, T in enumerate(target_values):
        W = wset_for_target(C, T, p, ac, bc)
        for w in W:
            union.setdefault(w, []).append(j)
            w_entries += 1
    t_wset = time.perf_counter() - t0
    found = [False] * len(target_values)
    t0 = time.perf_counter()
    pairs = 0
    roots_checked = 0
    hits = 0
    for i, a in enumerate(C):
        for bv in C[i:]:
            pairs += 1
            for w in quad_roots_fp(f3_coeffs(a, bv, p, ac, bc), p):
                roots_checked += 1
                if w in union:
                    for j in union[w]:
                        if not found[j]:
                            found[j] = True
                            hits += 1
    t_pair = time.perf_counter() - t0
    return found, dict(w_entries=w_entries, union_keys=len(union), pairs=pairs,
                       roots_checked=roots_checked, hits=hits,
                       t_wset=t_wset, t_pair=t_pair, n_targets=len(target_values))


def main():
    rng = random.Random(20261215)
    print("Batched multi-target wedge pair-root query (m=6 toys)")
    print("union hash of Wset(T_j) for all targets; enumerate C-pairs ONCE")
    print()
    for fx in FIXTURES:
        for B, Tcount in [(3, 24), (4, 24)] if fx["name"] == "T101" else [(3, 24)]:
            p, ac, bc, n, G, Q = fx["p"], fx["a"], fx["b"], fx["n"], fx["G"], fx["Q"]
            S, C, R6, targets = make_targets(fx, B, rng,
                                             n_reach=min(8, Tcount // 2),
                                             n_rand=Tcount - min(8, Tcount // 2))
            S = S[:B]  # make_targets picked B so same; keep explicit
            vals = [t for t, _ in targets]
            found, work = batched_query(C, vals, p, ac, bc)
            # verify against per-target query L3 (and brute R6 when available)
            mismatches = 0
            truth_checked = 0
            for j, (T, known) in enumerate(targets):
                single, _ = query_root_membership(C, T, p, ac, bc)
                if single != found[j]:
                    mismatches += 1
                if R6 is not None:
                    truth_checked += 1
                    if (T in R6) != found[j]:
                        mismatches += 1
            # naive per-target total pair checks
            naive_pairs = len(vals) * (len(C) * (len(C) + 1) // 2)
            naive_mem_keys = len(vals) * 2 * len(C)
            print(f"--- {fx['name']} B={B} |C|={len(C)} targets={len(vals)} "
                  f"(reachable constructed={sum(1 for _,k in targets if k is True)}) ---")
            print(f"  found={sum(found)}/{len(found)} mismatches={mismatches} "
                  f"brute_checked={truth_checked}")
            print(f"  batched: pairs={work['pairs']} roots_checked={work['roots_checked']} "
                  f"union_keys={work['union_keys']} w_entries={work['w_entries']} "
                  f"hits={work['hits']} t_wset={work['t_wset']:.4f}s "
                  f"t_pair={work['t_pair']:.4f}s total={work['t_wset']+work['t_pair']:.4f}s")
            print(f"  per-target L3 separately: pairs={naive_pairs} "
                  f"(speedup in pair checks = {naive_pairs / max(1, work['pairs']):.1f}x); "
                  f"batched memory keys O(T*N)={work['union_keys']} vs X4 table O(N^2)={len(C)**2}")
            assert mismatches == 0, "batched/single/truth mismatch"
            print()

    print("Cost model (N~B^2, T~number of targets processed):")
    print("- Batched query: time O(N^2 + T*N) field ops (pair enumeration once +")
    print("  Wsets), memory O(T*N) hash entries (no N^2 point table).")
    print("- For T~B: time O(N^2)=B^4=n^{2/3} at beta=1/6, memory O(B^3)=n^{1/2}.")
    print("  (vs full X4 hash: memory B^4; vs per-target L3: time B*N^2=B^5.)")
    print("- Optimizing beta with target attempts n^(1-5b):")
    print("  time max(N^2=n^(4b), n^(1-5b)*N=n^(1-3b)); balance b=1/7 -> n^{4/7};")
    print("  memory T*N = n^{1-3b}=n^{4/7} at b=1/7 (same as time).")
    print("- Still no sub-n^{2/3} at beta=1/6 and no n^{1/3} total; target n^{1/3}")
    print("  would need per-target work O(B)=O(N^{1/2}) or new 6SUM indexing.")


if __name__ == "__main__":
    main()
