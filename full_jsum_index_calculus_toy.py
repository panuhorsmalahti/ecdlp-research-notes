#!/usr/bin/env python3
"""
Full j-sum-table generic index calculus baseline on prime-order toy curves.

For j summands and unlabelled factor base of size B=n^(1/(2j-1)), precompute
the full table of sums of j factor-base points (size B^j), then test random
targets R=uG+vQ by O(1) hash lookup.  With ~B accepted relations, the total
expected cost is

    B^j (table) + n/B^(j-1) (target attempts) = n^(j/(2j-1)),

which improves over the split-MITM n^(2/3) baseline:
  j=3: n^(3/5), j=4: n^(4/7), j=5: n^(5/9), ... -> n^(1/2+o(1)).
It still does not reach n^(1/3).
"""

from __future__ import annotations

import math
import random
import time


FIXTURES = [
    ("T101", 101, 59, 6, 107, (78, 4), (28, 28)),
    ("T211", 211, 166, 158, 227, (155, 121), (79, 79)),
    ("T1009", 1009, 1, 14, 1013, (0, 425), (779, 357)),
    ("T16", 65353, 1, 16, 65003, (1, 15165), None),
    ("T20", 550813, 310059, 228047, 550657, (470175, 462863), None),
]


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
    fac = mul(n - (m % n), G, p, a)  # -mG
    cur = Q
    for i in range(m + 1):
        if cur in tab:
            return (i * m + tab[cur]) % n
        cur = add(cur, fac, p, a)
    raise RuntimeError("bsgs failed")


def gauss(rows, ncols, mod):
    M = [[v % mod for v in r] for r in rows]
    nr = len(M)
    rank = 0
    piv = []
    for col in range(ncols):
        pr = next((r for r in range(rank, nr) if M[r][col] % mod), None)
        if pr is None:
            continue
        M[rank], M[pr] = M[pr], M[rank]
        inv = pow(M[rank][col], -1, mod)
        M[rank] = [(v * inv) % mod for v in M[rank]]
        for r in range(nr):
            if r != rank and M[r][col] % mod:
                f = M[r][col]
                M[r] = [(M[r][c] - f * M[rank][c]) % mod for c in range(ncols + 1)]
        piv.append(col)
        rank += 1
    for r in range(rank, nr):
        if all(M[r][c] == 0 for c in range(ncols)) and M[r][ncols] % mod != 0:
            return None, rank
    if rank < ncols:
        return None, rank
    sol = [0] * ncols
    for r, col in enumerate(piv):
        sol[col] = M[r][ncols]
    return sol, rank


def build_table(F, j, p, a):
    table = {None: ()}
    for _ in range(j):
        nxt = {}
        for S, tup in table.items():
            for idx, P in enumerate(F):
                T = add(S, P, p, a)
                if T not in nxt:
                    nxt[T] = tup + (idx,)
        table = nxt
    return table


def run_fixture_j(name, p, a, b, n, G, Q_fix, j, seed=20261215):
    rng = random.Random(seed + 1000 * j)
    if Q_fix is None:
        alpha = 17
        Q = mul(alpha, G, p, a)
    else:
        Q = Q_fix
        alpha = bsgs_alpha(G, Q, n, p, a)
    B = max(2, int(math.ceil(n ** (1.0 / (2 * j - 1)))))
    # random unlabelled factor base: distinct nonzero multiples of G
    scalars = rng.sample(range(1, n), B)
    F = [mul(x, G, p, a) for x in scalars]
    t0 = time.perf_counter()
    table = build_table(F, j, p, a)
    t_table = time.perf_counter() - t0
    ncols = B + 1
    rows = []
    attempts = 0
    successes = 0
    max_attempts = max(200000, 200 * B * n // max(1, len(table)))
    t0 = time.perf_counter()
    solved = False
    rank = 0
    while attempts < max_attempts:
        attempts += 1
        u = rng.randrange(1, n)
        v = rng.randrange(1, n)
        R = add(mul(u, G, p, a), mul(v, Q, p, a), p, a)
        if R not in table:
            continue
        tup = table[R]
        successes += 1
        row = [0] * (ncols + 1)
        for idx in tup:
            row[idx] = (row[idx] + 1) % n
        row[B] = (-v) % n
        row[ncols] = u % n
        rows.append(row)
        if len(rows) >= ncols:
            sol, rank = gauss(rows, ncols, n)
            if sol is not None:
                ar = sol[B] % n
                solved = (ar == alpha) and (mul(ar, G, p, a) == Q)
                break
    dt = time.perf_counter() - t0
    return {
        "name": name, "p": p, "n": n, "j": j, "B": B,
        "table_size": len(table), "table_time": t_table,
        "attempts": attempts, "successes": successes, "rows": len(rows),
        "rank": rank, "nvars": ncols, "solve_time": dt,
        "total_time": t_table + dt, "solved": solved,
    }


def main():
    print("Full j-sum-table generic index calculus (unlabelled factor base)")
    print("B = ceil(n^(1/(2j-1))); precompute all j-sums; hash target queries")
    print()
    rows = []
    for j in (3, 4, 5):
        print(f"--- j={j} (expected total exponent {j}/{2*j-1} = {j/(2*j-1):.4f}) ---")
        for args in FIXTURES:
            res = run_fixture_j(*args, j=j)
            rows.append(res)
            print(
                f"{res['name']:5s} n={res['n']:7d} B={res['B']:2d} "
                f"table={res['table_size']:6d} table_t={res['table_time']:.3f}s "
                f"attempts={res['attempts']:6d} succ={res['successes']:2d} "
                f"rank={res['rank']}/{res['nvars']} solve_t={res['solve_time']:.3f}s "
                f"solved={res['solved']}"
            )
    print()
    ok = sum(1 for r in rows if r["solved"])
    print(f"Solved {ok}/{len(rows)} (fixture,j) cases end-to-end.")
    # empirical slopes per j for table size vs n
    for j in (3, 4, 5):
        sub = [r for r in rows if r["j"] == j and r["solved"]]
        if len(sub) >= 2:
            xs = [math.log(r["n"]) for r in sub]
            ys = [math.log(r["table_size"]) for r in sub]
            mx = sum(xs) / len(xs); my = sum(ys) / len(ys)
            slope = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)
            print(f"j={j}: log-log slope of table_size vs n = {slope:.3f} "
                  f"(expected ~{j/(2*j-1):.3f} with integer/rounding effects)")
    print()
    print("At 256 bits: j=4 gives table/target work ~2^146.3, j=10 ~2^134.7;")
    print("as j grows the exponent tends to 1/2 from above, never below sqrt(n).")
    print("This corrects the earlier baseline statement: the best generic")
    print("full-table baseline is n^(1/2+o(1)), still not n^(1/3).")


if __name__ == "__main__":
    main()
