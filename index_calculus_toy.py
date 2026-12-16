#!/usr/bin/env python3
"""
Toy prime-field elliptic-curve index calculus (experiment, NOT a practical
256-bit algorithm).

This implements the textbook m=3 index-calculus attack on a toy prime-order
elliptic curve subgroup, with a random factor base of size B ~ n^(1/3):

  - factor base F = {F_0,...,F_{B-1}} of points in the subgroup of order n;
  - a table of all pairwise sums F_i + F_j (size ~ B^2/2);
  - relation collection: for random a,b, write R = aP + bQ and test
    R = F_i + F_j + F_k by checking R - F_k in the pair-sum table;
  - each decomposition gives a linear relation among the unknown logs
    e_i = log_P(F_i) and x = log_P(Q);
  - solve the sparse/dense linear system over F_n to recover x.

Heuristic cost (B = n^(1/3), m = 3):
  pair table / preprocessing : ~ B^2 = n^(2/3)
  relation collection        : ~ n/B * 1?  total ~ n^(2/3)
  dense linear algebra       : ~ B^3 = n
This is a baseline research experiment to measure the actual costs and to
check the m=3 tradeoff.  It does NOT achieve O(n^(1/3)); see RESEARCH_LOG.md.
"""

from __future__ import annotations

import math
import random
import sys
import time

from cuberoot_dlog import EllipticCurve, find_curve_with_order, is_prime


def build_factor_base(curve: EllipticCurve, B: int):
    """Return B distinct points of the order-n subgroup with small starting x."""
    p = curve.p
    ell = curve.ell
    F = []
    seen = set()
    x = 1
    while len(F) < B:
        if x >= p:
            raise RuntimeError("ran out of x values for factor base")
        rhs = (x * x % p * x - x) % p  # x^3 - x
        y = curve._sqrt_mod_p(rhs) if rhs != 0 else None
        if y is not None and y != 0:
            P = (x, y % p)
            Q = curve.scalar_mul(curve.cofactor, P)
            if Q is not None and Q not in seen:
                # Q is in the unique subgroup of prime order ell
                seen.add(Q)
                F.append(Q)
        x += 1
    return F


def build_pair_table(curve: EllipticCurve, F):
    """All sums F[i]+F[j], i<=j. Returns dict point -> (i,j)."""
    B = len(F)
    table = {}
    add = curve.add
    for i in range(B):
        Fi = F[i]
        for j in range(i, B):
            S = add(Fi, F[j])
            if S not in table:
                table[S] = (i, j)
    return table


def solve_mod_linear(rows, ncols, mod):
    """
    Solve a linear system over F_mod given integer rows of length ncols+1
    (last entry is RHS).  Returns (solution list, rank) or (None, rank).
    """
    A = [[v % mod for v in row] for row in rows]
    nrows = len(A)
    rank = 0
    pivots = []
    for col in range(ncols):
        piv = None
        for r in range(rank, nrows):
            if A[r][col]:
                piv = r
                break
        if piv is None:
            continue
        A[rank], A[piv] = A[piv], A[rank]
        inv = pow(A[rank][col], -1, mod)
        prow = A[rank]
        for c in range(col, ncols + 1):
            prow[c] = (prow[c] * inv) % mod
        for r in range(nrows):
            if r != rank and A[r][col]:
                fac = A[r][col]
                rr = A[r]
                for c in range(col, ncols + 1):
                    rr[c] = (rr[c] - fac * prow[c]) % mod
        pivots.append(col)
        rank += 1
        if rank == nrows:
            break
    # check consistency
    for r in range(rank, nrows):
        if all(A[r][c] == 0 for c in range(ncols)) and A[r][ncols] != 0:
            return None, rank
    if rank < ncols:
        return None, rank
    sol = [0] * ncols
    for r, col in enumerate(pivots):
        sol[col] = A[r][ncols]
    return sol, rank


def index_calculus_solve(curve: EllipticCurve, P, Q, B=None, seed=1234,
                         max_relations=100000, verbose=False):
    """
    Solve Q = xP by m=3 index calculus. Returns dict with x and statistics.
    """
    ell = curve.ell
    rng = random.Random(seed)
    if B is None:
        B = max(3, int(round(ell ** (1.0 / 3.0))))
    t0 = time.time()
    F = build_factor_base(curve, B)

    # pair-sum table
    pairs = build_pair_table(curve, F)
    pair_table_adds = B * (B + 1) // 2
    negF = [(x, (-y) % curve.p) for (x, y) in F]
    add = curve.add
    B_eff = len(F)
    cols = B_eff + 1  # e_0..e_{B-1}, x

    def decompose(R):
        """Return (i,j,k) with R = F_i + F_j + F_k, or None. Counts B adds."""
        for k in range(B_eff):
            T = add(R, negF[k])
            if T in pairs:
                i, j = pairs[T]
                return (i, j, k)
        return None

    relation_rows = []
    attempts = 0
    decompositions = 0
    decomp_adds = 0
    target_idx = B_eff  # x column
    # target number of rows; will extend if rank deficient
    wanted = cols + max(12, B_eff // 4)

    while len(relation_rows) < wanted and attempts < max_relations:
        a = rng.randrange(1, ell)
        b = rng.randrange(1, ell)
        # R = aP + bQ; scalar multiplications are not counted as relation work
        R = add(curve.scalar_mul(a, P), curve.scalar_mul(b, Q))
        attempts += 1
        dec = decompose(R)
        decomp_adds += B_eff
        if dec is not None:
            decompositions += 1
            row = [0] * (cols + 1)
            for idx in dec:
                row[idx] = (row[idx] + 1) % ell
            row[target_idx] = (-b) % ell
            row[cols] = a % ell
            relation_rows.append(row)
        if len(relation_rows) >= wanted:
            sol, rank = solve_mod_linear(relation_rows, cols, ell)
            if sol is not None:
                break
            wanted += max(8, B_eff // 8)

    t1 = time.time()
    sol, rank = solve_mod_linear(relation_rows, cols, ell)
    result = {
        "ell": ell, "B": B, "attempts": attempts,
        "decompositions": decompositions,
        "relations": len(relation_rows), "rank": rank,
        "cols": cols,
        "success_prob_empirical": decompositions / attempts if attempts else 0.0,
        "pair_table_entries": len(pairs),
        "pair_table_adds": pair_table_adds,
        "decomp_adds": decomp_adds,
        "dense_solve_time": 0.0,
        "time": t1 - t0,
        "x": None,
    }
    if sol is not None:
        x_candidate = sol[target_idx] % ell
        if curve.scalar_mul(x_candidate, P) == Q:
            result["x"] = x_candidate
    if verbose:
        print(f"  n={ell} B={B} rank={rank}/{cols} attempts={attempts} "
              f"decomps={decompositions} "
              f"p_succ={result['success_prob_empirical']:.3f} "
              f"table={len(pairs)} adds={pair_table_adds + decomp_adds} "
              f"time={t1 - t0:.2f}s solved={result['x'] is not None}")
    return result


def run_experiment(bits_list=(12, 16, 20, 24), queries=3):
    print("Toy m=3 index calculus on prime-order elliptic-curve subgroups")
    print("Curve family: y^2 = x^3 - x over F_p, p = 4n - 1, #E = 4n, "
          "subgroup order n prime")
    print("Factor base size B = round(n^(1/3)); random targets per size:",
          queries)
    print()
    rows = []
    for bits in bits_list:
        ell, p = find_curve_with_order(bits, seed=1000 + bits)
        curve = EllipticCurve(ell, p)
        P = curve.G
        B = max(3, int(round(ell ** (1.0 / 3.0))))
        qrng = random.Random(5000 + bits)
        solves = []
        stats = []
        t0 = time.time()
        for qi in range(queries):
            x = qrng.randrange(1, ell)
            Q = curve.scalar_mul(x, P)
            res = index_calculus_solve(curve, P, Q, B=B,
                                       seed=7000 + 100 * bits + qi)
            stats.append(res)
            solves.append(res["x"] == x)
        elapsed = time.time() - t0
        r = stats[0]
        avg_attempts = sum(s["attempts"] for s in stats) / len(stats)
        avg_decomp_adds = sum(s["decomp_adds"] for s in stats) / len(stats)
        avg_time = elapsed / len(stats)
        row = {
            "bits": bits, "ell": ell, "B": B,
            "avg_attempts": avg_attempts,
            "avg_pair_adds": r["pair_table_adds"],
            "avg_decomp_adds": avg_decomp_adds,
            "avg_total_adds": r["pair_table_adds"] + avg_decomp_adds,
            "avg_time": avg_time,
            "solved": sum(solves), "queries": queries,
            "p_succ": sum(s["decompositions"] / max(1, s["attempts"]) for s in stats) / len(stats),
        }
        rows.append(row)
        print(f"bits={bits:2d} n={ell} B={B} solved={sum(solves)}/{queries} "
              f"attempts={avg_attempts:.1f} "
              f"p_succ={row['p_succ']:.3f} "
              f"pair_adds={r['pair_table_adds']} "
              f"decomp_adds={avg_decomp_adds:.0f} "
              f"time={avg_time:.2f}s")

    print()
    print("Scaling summary (normalized by heuristic powers of n):")
    print(f"{'bits':>4} {'n':>12} {'B':>5} {'avg adds':>12} "
          f"{'adds/n^(2/3)':>13} {'time/solve':>11}")
    for r in rows:
        n23 = r["ell"] ** (2.0 / 3.0)
        print(f"{r['bits']:>4} {r['ell']:>12} {r['B']:>5} "
              f"{r['avg_total_adds']:>12.0f} "
              f"{r['avg_total_adds'] / n23:>13.2f} {r['avg_time']:>10.3f}s")
    if len(rows) >= 2:
        xs = [math.log(r["ell"]) for r in rows]
        ys_adds = [math.log(r["avg_total_adds"]) for r in rows]
        ys_time = [math.log(r["avg_time"]) for r in rows]
        def slope(x, y):
            mx = sum(x) / len(x); my = sum(y) / len(y)
            return sum((a-mx)*(b-my) for a, b in zip(x, y)) / sum((a-mx)**2 for a in x)
        print()
        print(f"Log-log slope adds vs n : {slope(xs, ys_adds):.3f} "
              f"(m=3 heuristic ~ 2/3 = 0.667)")
        print(f"Log-log slope time vs n : {slope(xs, ys_time):.3f} "
              f"(dense linear algebra adds ~ n term)")
    print()
    print("This baseline is n^(2/3)-ish (relation/table work), NOT O(n^(1/3)), "
          "and is only feasible for toy sizes. See RESEARCH_LOG.md.")


if __name__ == "__main__":
    bits = [int(a) for a in sys.argv[1:]] or [12, 16, 20, 24]
    run_experiment(bits, queries=3)
