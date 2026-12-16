#!/usr/bin/env python3
"""
Rare-decomposition index-calculus wrapper on standard-curve toy instances.

Curve: secp256k1-like E: y^2 = x^3 + 7 over F_p, with prime order n = #E(F_p).
We implement the rare-decomposition wrapper of 0xSufi (Dec 2026):

  - m independent factor bases F_0,...,F_{m-1}, each of size B ~= n^(1/(m+1));
  - relation attempts R = u*G + v*Q, accepted if the oracle finds
    R = P_0 + ... + P_{m-1}, P_i in F_i;
  - collect linear equations e_{0,j0}+...+e_{m-1,jm-1} - v*alpha = u (mod n);
  - solve for alpha.

For the toy experiment the decomposition oracle is implemented by generic
meet-in-the-middle (pair tables, and triple table for m=5).  This is NOT the
missing O(1)-cost oracle, so the measured costs are worse than the wrapper's
idealized r^(2/(m+1)) law.  It verifies the wrapper end-to-end on standard-
curve toy instances and makes explicit the oracle cost required at 256 bits.
"""

from __future__ import annotations

import math
import random
import sys
import time

import sympy as sp


def legendre(a, p):
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


def count_points_curve(p, b=7):
    total = 1
    for x in range(p):
        rhs = (x * x * x + b) % p
        leg = legendre(rhs, p)
        if leg == 0:
            total += 1
        elif leg == 1:
            total += 2
    return total


def find_prime_order_curve(bits):
    lo = 1 << (bits - 1)
    hi = 1 << bits
    p = lo | 1
    while p < hi:
        if p not in (2, 3, 7) and sp.isprime(p):
            n = count_points_curve(p)
            if sp.isprime(n):
                return p, n
        p += 2
    raise RuntimeError(f"no prime-order curve found for {bits} bits")


def point_add(P, Q, p):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = ((3 * x1 * x1) * pow((2 * y1) % p, -1, p)) % p
    else:
        lam = ((y2 - y1) * pow((x2 - x1) % p, -1, p)) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def point_neg(P, p):
    return None if P is None else (P[0], (-P[1]) % p)


def scalar_mul(k, P, p, n):
    k %= n
    R = None
    A = P
    while k:
        if k & 1:
            R = point_add(R, A, p)
        A = point_add(A, A, p)
        k >>= 1
    return R


def find_generator(p, n, b=7):
    for x in range(1, p):
        rhs = (x * x * x + b) % p
        if legendre(rhs, p) == 1:
            r = sp.sqrt_mod(rhs, p, all_roots=False)
            if r is not None:
                y = int(r)
                if y != 0:
                    return (x, y)
    raise RuntimeError("no generator")


class Oracle:
    """Meet-in-the-middle decomposition oracle for toy factor bases."""

    def __init__(self, curve_p, F_bases, m):
        self.p = curve_p
        self.F = F_bases
        self.m = m
        self.adds = 0
        self._build()

    def _add(self, P, Q):
        self.adds += 1
        return point_add(P, Q, self.p)

    def _build(self):
        m = self.m
        p = self.p
        if m == 4:
            F0, F1, F2, F3 = self.F
            self.pair01 = {}
            for i, A in enumerate(F0):
                for j, B in enumerate(F1):
                    S = self._add(A, B)
                    if S not in self.pair01:
                        self.pair01[S] = (i, j)
            self.pair23 = {}
            for k, C in enumerate(F2):
                for l, D in enumerate(F3):
                    S = self._add(C, D)
                    if S not in self.pair23:
                        self.pair23[S] = (k, l)
        elif m == 5:
            F0, F1, F2, F3, F4 = self.F
            self.pair01 = {}
            for i, A in enumerate(F0):
                for j, B in enumerate(F1):
                    S = self._add(A, B)
                    if S not in self.pair01:
                        self.pair01[S] = (i, j)
            self.triple234 = {}
            for k, C in enumerate(F2):
                for l, D in enumerate(F3):
                    CD = self._add(C, D)
                    for q, E in enumerate(F4):
                        S = self._add(CD, E)
                        if S not in self.triple234:
                            self.triple234[S] = (k, l, q)
        else:
            raise ValueError("m must be 4 or 5")

    def decompose(self, R_list):
        p = self.p
        if self.m == 4:
            for S, (i, j) in self.pair01.items():
                T = self._add(R_list, point_neg(S, p))
                if T in self.pair23:
                    k, l = self.pair23[T]
                    return (i, j, k, l)
            return None
        else:
            for S, (i, j) in self.pair01.items():
                T = self._add(R_list, point_neg(S, p))
                if T in self.triple234:
                    k, l, q = self.triple234[T]
                    return (i, j, k, l, q)
            return None


def solve_linear(rows, ncols, mod):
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
    for r in range(rank, nrows):
        if all(A[r][c] == 0 for c in range(ncols)) and A[r][ncols] != 0:
            return None, rank
    # The relation matrix has a gauge symmetry: adding constants c_i to
    # every log in factor base i (with sum c_i = 0) fixes all rows, so the
    # rank is at most Ncols + 1 - (m - 1).  What matters is whether the alpha
    # column is a pivot (then alpha is uniquely determined even though the
    # individual factor-base logs are only fixed up to gauge).
    if (ncols - 1) not in pivots:
        return None, rank
    sol = [0] * ncols
    for r, col in enumerate(pivots):
        sol[col] = A[r][ncols]
    return sol, rank


def solve_instance(p, n, m, seed=1):
    rng = random.Random(seed)
    G = find_generator(p, n)
    B = max(2, int(round(n ** (1.0 / (m + 1)))))
    # Build m independent factor bases of distinct nonzero points.
    F = [[] for _ in range(m)]
    seen = set()
    while any(len(Fi) < B for Fi in F):
        a = rng.randrange(1, n)
        P = scalar_mul(a, G, p, n)
        if P is None or P in seen:
            continue
        # put into a base that still needs points
        for Fi in F:
            if len(Fi) < B:
                Fi.append(P)
                seen.add(P)
                break
    t0 = time.time()
    oracle = Oracle(p, F, m)
    t_oracle = time.time() - t0

    alpha = rng.randrange(1, n)
    Q = scalar_mul(alpha, G, p, n)
    Ncols = m * B  # factor-base log columns
    nvars = Ncols + 1  # plus alpha

    rows = []
    attempts = 0
    successes = 0
    max_attempts = 200000
    target_rows = Ncols + max(20, Ncols // 2)
    sol, rank = None, 0
    # collect until rank full or cap
    while attempts < max_attempts and len(rows) < target_rows + 12 * Ncols:
        attempts += 1
        u = rng.randrange(1, n)
        v = rng.randrange(1, n)
        R = point_add(scalar_mul(u, G, p, n), scalar_mul(v, Q, p, n), p)
        dec = oracle.decompose(R)
        if dec is None:
            continue
        successes += 1
        row = [0] * (nvars + 1)
        for i, idx in enumerate(dec):
            col = i * B + idx
            row[col] = (row[col] + 1) % n
        row[Ncols] = (-v) % n
        row[nvars] = u % n
        rows.append(row)
        if len(rows) >= Ncols + 10 and len(rows) % 10 == 0:
            sol, rank = solve_linear(rows, nvars, n)
            if sol is not None:
                break
    if sol is None and len(rows) >= Ncols + 1:
        sol, rank = solve_linear(rows, nvars, n)
    t1 = time.time()
    ok = sol is not None and sol[Ncols] % n == alpha
    return {
        "n": n, "p": p, "m": m, "B": B, "Ncols": Ncols,
        "oracle_table_adds": oracle.adds,  # includes table+queries total
        "attempts": attempts, "successes": successes,
        "rows": len(rows), "rank": rank, "nvars": nvars,
        "oracle_time": t_oracle, "solve_time": t1 - t0,
        "ok": ok,
        "alpha": alpha,
    }


def main():
    bits_list = [int(a) for a in sys.argv[1:]] or [10, 12, 14, 16]
    print("Rare-decomposition index calculus on secp256k1-like toy curves")
    print("E: y^2 = x^3 + 7 mod p, prime order n; m=4, B ~= n^(1/5) (ideal oracle exponent 2/5)")
    print("Oracle implemented by generic meet-in-the-middle (not the missing O(1) oracle)")
    print()
    rows = []
    for bits in bits_list:
        p, n = find_prime_order_curve(bits)
        res = solve_instance(p, n, m=4, seed=100 + bits)
        rows.append(res)
        n25 = n ** 0.4
        print(f"bits={bits:2d} p={p} n={n} B={res['B']} Ncols={res['Ncols']} "
              f"attempts={res['attempts']} successes={res['successes']} "
              f"rows={res['rows']} rank={res['rank']}/{res['nvars']} "
              f"table+query adds={res['oracle_table_adds']} "
              f"time={res['solve_time']:.3f}s solved={res['ok']}")
    print()
    print("Summary (m=4, MITM oracle):")
    print(f"{'bits':>4} {'n':>8} {'B':>4} {'attempts':>9} {'oracle adds':>12} {'time':>8} {'solved':>7}")
    for r in rows:
        print(f"{r['n'].bit_length():>4} {r['n']:>8} {r['B']:>4} {r['attempts']:>9} "
              f"{r['oracle_table_adds']:>12} {r['solve_time']:>8.3f}s {str(r['ok']):>7}")
    if len(rows) >= 2:
        xs = [math.log(r["n"]) for r in rows]
        ys_add = [math.log(r["oracle_table_adds"]) for r in rows]
        ys_t = [math.log(max(r["solve_time"], 1e-9)) for r in rows]
        mx = sum(xs) / len(xs)
        def slope(ys):
            my = sum(ys) / len(ys)
            den = sum((x - mx) ** 2 for x in xs)
            return sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / den
        print(f"Measured log-log slope, oracle point additions vs n: {slope(ys_add):.3f}")
        print(f"Measured log-log slope, wall time vs n:               {slope(ys_t):.3f}")
        print("Ideal O(1)-oracle wrapper for m=4 has total work n^0.400;")
        print("the generic MITM oracle adds an extra ~n^0.2..0.4, giving >n^0.6 here.")
    print()
    print("256-bit resource estimates for the rare-decomposition wrapper (n ~ 2^256):")
    print(f"{'m':>2} {'beta':>6} {'log2 B':>8} {'Ncols~mB log2':>14} {'ideal Q log2':>13} {'ideal LA log2':>14} {'max oracle D log2':>19}")
    for m in (4, 5):
        beta = 1.0 / (m + 1)
        logB = beta * 256
        Nlog = math.log2(m) + logB
        Qlog = 2 * 256 / (m + 1) + math.log2(m)   # m * n^(1 - (m-1)/(m+1)) = m*n^(2/(m+1))
        LAlog = math.log2(m * m) + 2 * logB
        # oracle per query must be < 2^(128 - Qlog) to beat rho (optimistic)
        print(f"{m:>2} {beta:>6.3f} {logB:>8.2f} {Nlog:>14.2f} {Qlog:>13.2f} {LAlog:>14.2f} {128 - Qlog:>19.2f}")
    print()
    print("The ideal wrapper reaches n^(2/5) for m=4 and n^(1/3) for m=5 ONLY if")
    print("the decomposition oracle costs polynomial time (d=0).  The implemented")
    print("MITM oracle costs B^2 per query (m=4) or B^2 plus triple table (m=5),")
    print("so the measured toy solver is much slower than the idealized law.")
    print("No polynomial-time bounded Semaev decomposition oracle was found.")


if __name__ == "__main__":
    main()
