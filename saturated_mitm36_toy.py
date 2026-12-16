#!/usr/bin/env python3
"""
Saturated multi-witness / early-stop 3+3 MITM for m=6 index calculus.

Claim tested
------------
For an unlabelled factor base of size B in a prime-order group of order n,
collect B+1 relations of the form

    R = P_{i1} + ... + P_{i6},   R = u G + v Q,

using a full hash table T3 of all triples of factor-base points (size
|T3| ~ B^3/6).  For a random target R, scan table entries a in random order;
by symmetry R-a is in T3 with probability |T3|/n, independently per entry.
The expected number of scanned entries per *relation* is ~n/|T3| ~ 6n/B^3
(early stop at the first match; failed targets cost a full |T3| scan and
are included in the count).  Total expected work:

    build |T3| ~ B^3/6  +  B relations * (n/|T3|) ~ B^3 + n/B^2.

Balancing B^3 = n/B^2 gives B = n^(1/5), total tilde-O(n^(3/5)).

This differs from the "A targets x full-table scan Q" accounting, which
assumes one pays a full B^3 scan per target even when B^3 > n^{?} and
early stopping succeeds quickly.  We also test fixed beta=1/6 (B~n^{1/6})
for comparison.  Note: this is a generic group 6SUM index-calculus baseline
(no Semaev/algebraic solver), and n^(3/5) is still worse than rho n^(1/2)
and far from n^(1/3).
"""

from __future__ import annotations

import itertools
import math
import random
import time

FIXTURES = [
    ("T101", 101, 59, 6, 107, (78, 4), (28, 28)),
    ("T211", 211, 166, 158, 227, (155, 121), (79, 79)),
    ("T1009", 1009, 1, 14, 1013, (0, 425), (779, 357)),
    ("T16", 65353, 1, 16, 65003, (1, 15165), None),
    ("T20", 550813, 310059, 228047, 550657, (470175, 462863), None),
    ("T24a", 16777199, -3, 31, 16782299, (2, 5412647), None),
]


def neg(P, p):
    if P is None:
        return None
    return (P[0], (-P[1]) % p)


def add(P, Q, p, a):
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


def mul(k, P, p, a):
    R = None
    A = P
    while k:
        if k & 1:
            R = add(R, A, p, a)
        A = add(A, A, p, a)
        k >>= 1
    return R


def bsgs_alpha(G, Q, n, p, a):
    m = math.isqrt(n) + 1
    tab = {}
    cur = None
    for j in range(m):
        tab.setdefault(cur, j)
        cur = add(cur, G, p, a)
    fac = mul(n - (m % n), G, p, a)
    cur = Q
    for i in range(m + 1):
        if cur in tab:
            return (i * m + tab[cur]) % n
        cur = add(cur, fac, p, a)
    raise RuntimeError("bsgs failed")


def build_triple_table(F, p, a):
    """Table of distinct unordered triple sums with one witness triple."""
    B = len(F)
    table = {}
    build_adds = 0
    for i in range(B):
        Pi = F[i]
        for j in range(i, B):
            Pij = add(Pi, F[j], p, a)
            build_adds += 1
            for k in range(j, B):
                s = add(Pij, F[k], p, a)
                build_adds += 1
                if s is not None and s not in table:
                    table[s] = (i, j, k)
    return table, build_adds


def reduce_row(coeffs, rhs, basis, n):
    """Incremental row reduction mod prime n. basis: dict pivot -> (row, rhs)."""
    row = coeffs[:]
    r = rhs % n
    for col in sorted(basis.keys()):
        b, br = basis[col]
        f = row[col] % n
        if f:
            row = [(x - f * y) % n for x, y in zip(row, b)]
            r = (r - f * br) % n
    piv = None
    for c, v in enumerate(row):
        if v % n:
            piv = c
            break
    if piv is None:
        return False
    inv = pow(row[piv], -1, n)
    row = [(x * inv) % n for x in row]
    r = (r * inv) % n
    basis[piv] = (row, r)
    return True


def solve_from_basis(basis, ncols, n):
    if len(basis) < ncols:
        return None, len(basis)
    # pivots are unique; because reduction used sorted existing pivots, rows are
    # in echelon form with pivot entries 1 and zero at earlier pivots.  Back-substitute.
    sol = [0] * ncols
    for piv in sorted(basis.keys(), reverse=True):
        row, r = basis[piv]
        v = r
        for c in range(piv + 1, ncols):
            if row[c]:
                v = (v - row[c] * sol[c]) % n
        sol[piv] = v % n
    return sol, ncols


def run_fixture(name, p, a, b, n, G, Q_fix, B_mode="opt", seed=20261215, max_targets_factor=200):
    rng = random.Random(seed)
    if Q_fix is None:
        alpha_true = 17
        Q = mul(alpha_true, G, p, a)
    else:
        Q = Q_fix
        alpha_true = bsgs_alpha(G, Q, n, p, a)

    if B_mode == "opt":
        # balance constants: |T3| ~ B^3/6 and expected scan/rel ~ 6n/B^3
        # => B^5 ~ 36 n
        B = max(3, int(math.ceil((36.0 * n) ** 0.2)))
    elif B_mode == "fifth":
        B = max(3, int(math.ceil(n ** 0.2)))
    elif B_mode == "sixth":
        B = max(3, int(math.ceil(n ** (1.0 / 6.0))))
    else:
        raise ValueError(B_mode)

    # random unlabelled factor base: distinct nonzero multiples of G
    scalars = rng.sample(range(1, n), B)
    F = [mul(x, G, p, a) for x in scalars]
    true_logs = scalars  # for verification only; solver does not use this

    t0 = time.perf_counter()
    table, build_adds = build_triple_table(F, p, a)
    t_build = time.perf_counter() - t0
    keys = list(table.keys())
    M = len(keys)
    if M == 0:
        raise RuntimeError("empty table")
    # Shuffle once so that scan position is independent of the lexicographic
    # build order (matching split triples can be clustered in that order,
    # which would inflate the measured scans-to-first-match).
    rng.shuffle(keys)

    ncols = B + 1  # e_1..e_B and alpha
    basis = {}
    rows_collected = 0
    successes = 0
    failed_targets = 0
    attempts = 0
    total_scans = 0
    scans_success = 0
    scans_fail = 0
    scan_adds = 0
    target_mul_adds = 0
    verifications = 0
    verified_ok = 0
    max_targets = max_targets_factor * (B + 1)
    t0 = time.perf_counter()

    while len(basis) < ncols and attempts < max_targets:
        attempts += 1
        u = rng.randrange(1, n)
        v = rng.randrange(1, n)
        R = add(mul(u, G, p, a), mul(v, Q, p, a), p, a)
        # rough target-generation add count
        target_mul_adds += 2 * (2 * int(math.log2(n)) + 2)
        found = None
        attempt_scans = 0
        start = rng.randrange(M)
        for off in range(M):
            aa = keys[(start + off) % M]
            rem = add(R, neg(aa, p), p, a)
            scan_adds += 1
            total_scans += 1
            attempt_scans += 1
            if rem in table:
                w1 = table[aa]
                w2 = table[rem]
                found = (aa, rem, w1, w2)
                break
        if found is None:
            failed_targets += 1
            scans_fail += attempt_scans
            continue
        aa, rem, w1, w2 = found
        scans_success += attempt_scans
        idxs = list(w1) + list(w2)
        # verify actual six-point group sum equals R
        S = None
        for idx in idxs:
            S = add(S, F[idx], p, a)
        verifications += 1
        if S != R:
            # never insert an unverified row
            continue
        verified_ok += 1
        # build row
        coeffs = [0] * ncols
        for idx in idxs:
            coeffs[idx] = (coeffs[idx] + 1) % n
        coeffs[B] = (-v) % n
        rhs = u % n
        successes += 1
        rows_collected += 1
        reduce_row(coeffs, rhs, basis, n)

    t_query = time.perf_counter() - t0
    t0 = time.perf_counter()
    sol, rank = solve_from_basis(basis, ncols, n)
    t_solve = time.perf_counter() - t0
    alpha_rec = sol[B] % n if sol is not None else None
    solved = False
    if alpha_rec is not None:
        solved = (alpha_rec == alpha_true) and (mul(alpha_rec, G, p, a) == Q)
    # check reconstructed factor logs too (only possible if solution)
    logs_ok = None
    if sol is not None:
        logs_ok = all(sol[i] % n == true_logs[i] % n for i in range(B))

    return {
        "name": name, "p": p, "n": n, "B_mode": B_mode, "B": B,
        "alpha_true": alpha_true, "alpha_rec": alpha_rec, "solved": solved,
        "logs_ok": logs_ok, "table_size": M,
        "expected_matches_per_target": M * M / n,
        "success_rate": (successes / attempts if attempts else None),
        "build_adds": build_adds, "scan_adds": scan_adds,
        "target_mul_adds_est": target_mul_adds,
        "total_adds_est": build_adds + scan_adds + target_mul_adds,
        "attempts": attempts, "successes": successes,
        "failed_targets": failed_targets,
        "scans_success": scans_success, "scans_fail": scans_fail,
        "avg_scan_success_target": (scans_success / successes if successes else None),
        "avg_scan_per_row_incl_fail": (total_scans / successes if successes else None),
        "avg_scan_per_attempt": (total_scans / attempts if attempts else None),
        "verifications": verifications, "verified_ok": verified_ok,
        "rows": rows_collected, "rank": rank, "ncols": ncols,
        "t_build": t_build, "t_query": t_query, "t_solve": t_solve,
        "t_total": t_build + t_query + t_solve,
    }


def main():
    print("Saturated / early-stop 3+3 MITM m=6 index calculus toy (generic group baseline)")
    print("Relation R=uG+vQ = sum of 6 factor-base points; T3=all unordered triple sums.")
    print("B_opt=ceil((36n)^(1/5)); comparison B6=ceil(n^(1/6)).")
    print()
    all_res = []
    for B_mode in ("opt", "sixth"):
        print(f"=== B_mode={B_mode} ===")
        res_mode = []
        for fix in FIXTURES:
            try:
                res = run_fixture(*fix, B_mode=B_mode)
            except Exception as e:
                print(f"{fix[0]}: ERROR {e}")
                continue
            res_mode.append(res)
            all_res.append(res)
            print(
                f"{res['name']:5s} n={res['n']:8d} B={res['B']:2d} "
                f"|T3|={res['table_size']:6d} build_adds={res['build_adds']:7d} "
                f"att={res['attempts']:5d} succ={res['successes']:3d} fail={res['failed_targets']:4d} "
                f"scans={res['scan_adds']:7d} scan/succ_tgt={res['avg_scan_success_target']:.1f} "
                f"scans/row={res['avg_scan_per_row_incl_fail']:.1f} "
                f"match_mean={res['expected_matches_per_target']:.2f} succ_rate={res['success_rate']:.3f} "
                f"rank={res['rank']}/{res['ncols']} solved={res['solved']} "
                f"logs_ok={res['logs_ok']} verify={res['verified_ok']}/{res['verifications']} "
                f"t={res['t_total']:.3f}s"
            )
        # slope of total_adds vs n for opt mode
        if len(res_mode) >= 2:
            xs = [math.log(r["n"]) for r in res_mode]
            ys = [math.log(max(1, r["total_adds_est"])) for r in res_mode]
            mx = sum(xs) / len(xs); my = sum(ys) / len(ys)
            slope = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)
            asym = "3/5=0.600" if B_mode == "opt" else "fixed b=1/6: 2/3=0.667"
            print(f"  log-log slope total_adds vs n: {slope:.3f} (asymptotic {asym})")
        print()

    ok = sum(1 for r in all_res if r["solved"])
    print(f"Solved {ok}/{len(all_res)} runs end-to-end.")

    # analytic cost table comparison
    print()
    print("Accounting comparison for fixed arity m=6, unlabelled base:")
    print("  full j-sum table + scan (6-j)-sums, early stop: max(B^j, n/B^(j-1))")
    for j in (3, 4, 5, 6):
        b = 1.0 / (2 * j - 1)
        print(f"    j={j}: B=n^(1/{2*j-1}), total ~ n^({j}/{2*j-1}) = {j/(2*j-1):.4f}")
    print("  j=3 -> 3/5 (not 2/3); j=4 -> 4/7; j=5 -> 5/9; j=6 -> 6/11 best, still > 1/2.")
    print("  Pollard rho baseline n^(1/2) remains strictly better than all generic table schemes.")
    print("  No prime-field n^(1/3) algorithm; no algebraic/Semaev oracle used here.")


if __name__ == "__main__":
    main()
