#!/usr/bin/env python3
"""
3SUM/kSUM-Indexing tradeoffs specialized to C = V+V (m=6 index calculus).

Two parts:
  (A) EMPIRICAL TOY BENCHMARK: in a large cyclic group Z/M (avoiding small-group
      saturation), compare L=C=V+V against a random list of the same size for
      the implementable 3SUM-indexing operations:
        - pair-sum table build: #unordered pairs vs #distinct keys;
        - 3SUM query cost with no table (O(N^2) hash lookups) vs pair table
          (O(N) lookups), and measured wall time;
      Test whether the additive structure C=V+V gives more than a constant
      reduction in distinct pair sums / changes the exponent.
  (B) ASYMPTOTIC FULL-COST ACCOUNTING of known 3SUM/kSUM-Indexing tradeoffs
      applied to our m=6 relation problem:
        factor base size B = n^b (x-orbits), pair-sum list C size N ~ B^2,
        targets needed for B relations: A = n^{max(b, 1-5b)}.
      Schemes counted with PREPROCESSING TIME, SPACE and QUERY TIME:
        - no-table / sorted list C: P=N, Q=N^2 (memory N)
        - trivial pair-sum table on C: P=N^2, Q=N (memory N^2)
        - Fiat-Naor kSUM-Indexing (k=4 on C, i.e. 3 summands; paper: space
          N^{k-1-delta/3}, query N^delta, preprocessing time O~(N^{k-1})=N^3)
        - Dinur-Golovnev ICALP 2026 (k=4 on C: space N^{k-0.5-delta},
          query N^delta, for delta in [0,1]; preprocessing time O~(N^{k-1})=N^3)
        - generic MITM full j-sum tables on the factor base S (j=3,4,5,6)
        - our offline batched wedge streaming (P=N^2 time, memory A*N)
      Minimize total time exponent max(preprocessing_exp, A_exp + query_exp)
      over b and delta; report best exponents and whether sub-rho (<1/2) occurs.
"""

from __future__ import annotations

import math
import random
import time


# ---------------------------------------------------------------------------
# Part A: empirical C=V+V vs random list in Z/M
# ---------------------------------------------------------------------------


def is_prime(m):
    if m < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if m == p:
            return True
        if m % p == 0:
            return False
    d = m - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17):
        if a >= m:
            continue
        x = pow(a, d, m)
        if x == 1 or x == m - 1:
            continue
        for _ in range(s - 1):
            x = x * x % m
            if x == m - 1:
                break
        else:
            return False
    return True


def next_prime(x):
    while not is_prime(x):
        x += 1
    return x


def empirical_toy():
    print("=" * 78)
    print("(A) Empirical 3SUM-indexing structure: C=V+V vs random control in Z/M")
    print("=" * 78)
    print(f"{'B':>3} {'N':>5} {'M':>10} | {'C=V+V pairs':>11} {'distinct':>9} "
          f"{'ratio':>6} | {'rand pairs':>10} {'distinct':>9} {'ratio':>6} "
          f"| {'rand/C dist':>10}")
    rng = random.Random(20261215)
    for B in [4, 5, 6, 8, 10, 12]:
        M = next_prime(B ** 6 + 12345)
        V = rng.sample(range(1, M), B)
        Cset = set()
        for i in range(B):
            for j in range(i, B):
                Cset.add((V[i] + V[j]) % M)
        C = sorted(Cset)
        N = len(C)
        R = rng.sample(range(1, M), N)  # random control same size
        def table_stats(L):
            keys = set()
            pairs = 0
            for i, x in enumerate(L):
                for j in range(i, len(L)):
                    keys.add((x + L[j]) % M)
                    pairs += 1
            return pairs, len(keys)
        pc, dc = table_stats(C)
        pr, dr = table_stats(R)
        print(f"{B:>3} {N:>5} {M:>10} | {pc:>11} {dc:>9} {dc/pc:>6.3f} | "
              f"{pr:>10} {dr:>9} {dr/pr:>6.3f} | {dr/max(1,dc):>10.3f}")
    print()
    print("Toy 3SUM query timings (exists a,b,c in L with a+b+c=t):")
    for B in [4, 6, 8]:
        M = next_prime(B ** 6 + 777)
        V = rng.sample(range(1, M), B)
        C = sorted({(V[i] + V[j]) % M for i in range(B) for j in range(i, B)})
        N = len(C)
        table = {}
        for i, x in enumerate(C):
            for j in range(i, N):
                table.setdefault((x + C[j]) % M, (i, j))
        queries = [(C[rng.randrange(N)] + C[rng.randrange(N)] + C[rng.randrange(N)]) % M
                   for _ in range(20)]
        # pair-table query: loop c in C, check t-c in table: O(N)
        t0 = time.perf_counter()
        hits = 0
        for t in queries:
            for c in C:
                if (t - c) % M in table:
                    hits += 1
                    break
        t_table = (time.perf_counter() - t0) / len(queries)
        # no table: loop a,b? with hash set of C: for a, loop b, check t-a-b in C: O(N^2)
        Cset = set(C)
        t0 = time.perf_counter()
        hits2 = 0
        for t in queries:
            found = False
            for a in C:
                for b in C:
                    if (t - a - b) % M in Cset:
                        found = True
                        break
                if found:
                    break
            if found:
                hits2 += 1
        t_notable = (time.perf_counter() - t0) / len(queries)
        print(f"  B={B:2d} N={N:3d}: hits={hits}/{len(queries)} (no-table {hits2}); "
              f"pair-table query={t_table*1000:.3f}ms, no-table={t_notable*1000:.3f}ms "
              f"(speedup {t_notable/max(t_table,1e-12):.1f}x; expected O(N) vs O(N^2))")
    print()


# ---------------------------------------------------------------------------
# Part B: asymptotic full-cost accounting for m=6 relation collection
# ---------------------------------------------------------------------------


def attempts_exp(b):
    """A = n^{max(b, 1-5b)} (B relations; sparse b<=1/6, saturated b>1/6)."""
    return max(b, 1.0 - 5.0 * b)


def opt_over_b(pre_exp, query_exp, bmax=0.5, extra_space_exp=None):
    """pre_exp, query_exp are functions of b returning exponent in n.
    Returns (best_total_exp, best_b) scanning finely (piecewise linear in b)."""
    best = (float("inf"), None)
    N = 200000
    for i in range(1, N + 1):
        b = bmax * i / N
        a = attempts_exp(b)
        tot = max(pre_exp(b), a + query_exp(b))
        if tot < best[0]:
            best = (tot, b)
    return best


def accounting():
    print("=" * 78)
    print("(B) Asymptotic full-cost accounting for m=6 index calculus (B=n^b, N~B^2)")
    print("    attempts A = n^{max(b, 1-5b)}; total time = max(P_time, A*Q)")
    print("    for full scans, or max(P_time, early-stop expected total) where")
    print("    Q_j = min((6-j)b, max(0, 1-jb)) (failed targets exhaust the table).")
    print("    Hamming-weight ignore polylogs; preprocessing TIME counted.")
    print("=" * 78)

    # Each scheme: (name, pre_time(b), query(b), space(b))
    # N exponent = 2b.
    schemes = []

    schemes.append((
        "no-table 3SUM on C (sorted/hash C)",
        lambda b: 2 * b,                 # P_time ~ N = n^{2b}
        lambda b: 4 * b,                 # Q ~ N^2 = n^{4b}
        lambda b: 2 * b,                 # memory N
    ))
    schemes.append((
        "trivial pair table on C",
        lambda b: 4 * b,                 # P_time ~ N^2
        lambda b: 2 * b,                 # Q ~ N
        lambda b: 4 * b,
    ))
    # Fiat-Naor kSUM k=4 on C: space N^{3-d/3}, query N^d, preproc N^3
    # We optimize delta jointly: loop delta grid for each scheme below.
    # We represent scheme with a delta parameter via direct loop.

    # Generic MITM/full j-sum tables on S (j summands in table, 6-j scanned):
    for j in [3, 4, 5, 6]:
        schemes.append((
            f"full {j}-sum table on S + early-stop scan {6-j}-sums",
            lambda b, j=j: j * b,
            lambda b, j=j: min((6 - j) * b, max(0.0, 1.0 - j * b)),
            lambda b, j=j: j * b,
        ))

    # Offline batched wedge streaming: time N^2 + A*N; memory A*N.
    schemes.append((
        "offline batched wedge streaming (space A*N)",
        lambda b: 4 * b,                 # pair enumeration N^2 once (time)
        lambda b: 2 * b,                 # Wset build per target N
        lambda b: attempts_exp(b) + 2 * b,
    ))

    print(f"{'scheme':58s} {'best_exp':>8} {'best_b':>8} {'space_exp':>10} {'sub-rho?':>8}")
    for name, pre, q, sp in schemes:
        be, bb = opt_over_b(pre, q)
        sp_exp = sp(bb)
        print(f"{name:58s} {be:>8.4f} {bb:>8.4f} {sp_exp:>10.4f} {str(be < 0.5 - 1e-9):>8}")

    # Fiat-Naor and Dinur-Golovnev for k=4 SUM-Indexing on C (list size N)
    # Fiat-Naor: space S=N^{3-d/3}, T=N^d, preproc time N^3, 0<=d<=1.
    # DG:        space S=N^{3.5-d}, T=N^d, preproc time N^3, 0.75<=d<=1 (improved regime).
    # Total time includes preprocessing time N^3 (paper: O~(N^{k-1})).
    print()
    for nm, fam, dlo, dhi, k in [
        ("Fiat-Naor k=4 on C (P_time=N^3)", "FN", 0.0, 1.0, 4),
        ("Dinur-Golovnev k=4 on C (P_time=N^3)", "DG", 0.75, 1.0, 4),
        ("Fiat-Naor 3SUM-Indexing k=3 on C, 2N 2SUM queries (P=N^2)", "FN", 0.0, 1.0, 3),
        ("Dinur-Golovnev 3SUM-Indexing k=3 on C, 2N 2SUM queries (P=N^2)", "DG", 0.75, 1.0, 3),
    ]:
        best = (float("inf"), None, None, None)
        for di in range(0, 101):
            d = dlo + (dhi - dlo) * di / 100.0
            # For k=3 indexing: space S=N^{2-d/3} (FN) or N^{2.5-d} (DG);
            # each 2SUM query takes N^d, and each target needs <=2N queries
            # => per-target query exponent in n is 2b*(1+d).
            # For k=4 indexing: per-target query is N^d = n^{2bd}.
            if k == 4:
                q_of_b = lambda b, d=d: d * 2 * b
                p_of_b = lambda b: 6 * b  # N^3 = n^{6b}
                if fam == "FN":
                    sp_exp_of_b = lambda b, d=d: (3.0 - d / 3.0) * 2 * b
                else:
                    sp_exp_of_b = lambda b, d=d: (3.5 - d) * 2 * b
            else:
                q_of_b = lambda b, d=d: (1.0 + d) * 2 * b
                p_of_b = lambda b: 4 * b  # N^2 = n^{4b} (paper: O~(N^2) preproc)
                if fam == "FN":
                    sp_exp_of_b = lambda b, d=d: (2.0 - d / 3.0) * 2 * b
                else:
                    sp_exp_of_b = lambda b, d=d: (2.5 - d) * 2 * b
            be, bb = opt_over_b(p_of_b, q_of_b)
            if be < best[0]:
                best = (be, bb, d, sp_exp_of_b(bb))
        be, bb, dd, se = best
        print(f"{nm:58s} {be:>8.4f} {bb:>8.4f} {se:>10.4f} {str(be < 0.5 - 1e-9):>8}"
              f"   (delta*={dd:.2f})")
    print()
    print("Reference exponents (fixed m=6 relation; attempts n^{max(b,1-5b)}):")
    print("  Pollard rho: 0.5000; Bernstein-Lange online 1/3 with setup/table 2/3 (excluded);")
    print("  early-stop full j-sum table + scan (6-j)-sums: max(B^j, n/B^(j-1))")
    print("    balances at b=1/(2j-1) -> exponent j/(2j-1):")
    print("    j=3: 3/5 = 0.6000 at b=1/5 (space 3/5); fixed b=1/6/full-scan: 2/3;")
    print("    j=4: 4/7 = 0.5714 at b=1/7; j=5: 5/9 = 0.5556 at b=1/9;")
    print("    j=6: 6/11 = 0.5455 at b=1/11 (best fixed m=6, still > rho 1/2);")
    print("  note: 3/5 is valid both for the 3-summand full table and for fixed")
    print("  m=6 3+3 early-stop scanning; 2/3 is only the fixed b=1/6 / full-scan cost.")
    print()
    print("Key point: known Fiat-Naor / Dinur-Golovnev kSUM-Indexing tradeoffs")
    print("applied to C (k=4, 3 summands) require preprocessing TIME O~(N^{k-1})=N^3")
    print("(paper Section 3.2/6: preprocessing time O~(n^{k-1})); even with their")
    print("improved space/query curves they do not beat rho or the full 6-sum")
    print("table exponent 6/11.  Applying the paper's k=3 3SUM-Indexing (2SUM")
    print("membership on C) via the <=2N 2SUM-query reduction has preprocessing")
    print("time O~(N^2) but its best total exponent is still 4/7 (delta=0,")
    print("equivalent to the pair-sum table), not sub-rho.")
    print()
    print("C=V+V structural specialization observed in Part A:")
    print("  C=V+V pair-sum table has distinct keys ~ 1/3 of unordered pairs")
    print("  (4-multiset regrouping), vs ~1 for random control; constant factor,")
    print("  slopes still N^2 (pair count) and N^2 (distinct keys); query cost")
    print("  still O(N) with table, O(N^2) without.  No exponent change.")


if __name__ == "__main__":
    empirical_toy()
    accounting()
