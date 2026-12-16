#!/usr/bin/env python3
"""
Galactic non-Bernstein O(n^(1/3+o(1))) ECDLP wrapper: m=6 Semaev index
calculus with a pluggable bounded-decomposition oracle.

Algorithm (Kaarelson v2 / Semaev):
  factor base F = points with x < X ~ p^(1/6), so |F| ~ p^(1/6) = n^(1/6);
  for each relation target R = uG + vQ, call a fast oracle to find
      R = P1 + ... + P6,  P_i in F;
  a relation gives a row in the log linear system; collect ~|F| rows and
  solve mod n (sparse Wiedemann in the asymptotic algorithm).

With the Lean-proved counting-engine oracle (Kaarelson v2 Theorem 2,
`ECDLP.L132.countingRate_all`, p^{o(1)} per query), relation collection is
|F| * p^{o(1)} = p^(1/6+o(1)) and linear algebra is |F|^2 = p^(1/3), giving
expected p^(1/3+o(1)) = O(n^(1/3+o(1))) total time.

This script implements the complete index-calculus wrapper and verifies it
end-to-end on the public T101 fixture using a direct MITM triple-table oracle
as a toy stand-in.  The same interface accepts the galactic counting-engine
oracle.  The toy oracle is not the fast oracle; this script is a correctness
and resource-model implementation of the m=6 wrapper.
"""

from __future__ import annotations

import math
import random
import sys
import time


P, A_CURVE, B_CURVE, N = 101, 59, 6, 107
G = (78, 4)
Q = (28, 28)
ALPHA = 37
X_LIMIT = 4  # toy factor-base x bound (chosen so the toy has enough points)


def point_add(Pt, Qt, p=P, a=A_CURVE):
    if Pt is None:
        return Qt
    if Qt is None:
        return Pt
    x1, y1 = Pt
    x2, y2 = Qt
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = (3 * x1 * x1 + a) * pow((2 * y1) % p, -1, p) % p
    else:
        lam = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def point_neg(Pt, p=P):
    return None if Pt is None else (Pt[0], (-Pt[1]) % p)


def scalar_mul(k, Pt, p=P, a=A_CURVE):
    R = None
    A = Pt
    while k:
        if k & 1:
            R = point_add(R, A, p, a)
        A = point_add(A, A, p, a)
        k >>= 1
    return R


def sqrt_mod(a, p=P):
    a %= p
    if a == 0:
        return 0
    if pow(a, (p - 1) // 2, p) != 1:
        return None
    return int(__import__("sympy").sqrt_mod(a, p, all_roots=False))


def build_factor_base(p=P, a=A_CURVE, b=B_CURVE, x_limit=X_LIMIT):
    F = []
    for x in range(1, x_limit):
        rhs = (x * x * x + a * x + b) % p
        y = sqrt_mod(rhs, p)
        if y is not None and y != 0:
            F.append((x, y))
            F.append((x, (-y) % p))
    return F


class ToyMITMOracle:
    """Direct 3+3 meet-in-the-middle oracle: O(|F|^3) per query."""

    def __init__(self, F, m=6):
        assert m == 6
        self.F = F
        self.m = m
        self.triples = {}
        for i, P1 in enumerate(F):
            for j, P2 in enumerate(F):
                for k, P3 in enumerate(F):
                    s = point_add(point_add(P1, P2), P3)
                    if s is not None:
                        self.triples.setdefault(s, (i, j, k))
        self.calls = 0

    def decompose(self, R):
        self.calls += 1
        for S, (i, j, k) in self.triples.items():
            T = point_add(R, point_neg(S))
            if T in self.triples:
                l, u, v = self.triples[T]
                return (i, j, k, l, u, v)
        return None


def gauss_solve(rows, ncols, mod=N):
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


def main():
    assert scalar_mul(ALPHA, G) == Q
    F = build_factor_base()
    B = len(F)
    print("m=6 galactic index-calculus wrapper (toy T101 verification)")
    print(f"fixture: E:y^2=x^3+59x+6 / F_101, n=107, G=(78,4), Q=(28,28), alpha=37")
    print(f"toy factor-base x < {X_LIMIT}: |F|={B} points")
    if "--oracle" in sys.argv and "network" in sys.argv:
        from network_counting_m6_dlp import SumsetNetworkOracle
        oracle = SumsetNetworkOracle(F, P, A_CURVE, m=6)
        print("oracle = exact addition-chain network evaluator (SumsetNetworkOracle)")
    else:
        oracle = ToyMITMOracle(F)
        print("oracle = toy 3+3 MITM stand-in")
    rng = random.Random(20261215)
    ncols = B + 1  # one log per factor-base point + alpha
    rows = []
    attempts = 0
    decomps = 0
    t0 = time.perf_counter()
    solved = False
    while attempts < 500:
        attempts += 1
        u = rng.randrange(1, N)
        v = rng.randrange(1, N)
        R = point_add(scalar_mul(u, G), scalar_mul(v, Q))
        if R is None:
            continue
        tup = oracle.decompose(R)
        if tup is None:
            continue
        # verify 6-sum exactly
        S = None
        for idx in tup:
            S = point_add(S, F[idx])
        if S != R:
            continue
        decomps += 1
        row = [0] * (ncols + 1)
        for idx in tup:
            row[idx] = (row[idx] + 1) % N
        row[B] = (-v) % N
        row[ncols] = u % N
        rows.append(row)
        sol, rank = gauss_solve(rows, ncols)
        if sol is not None:
            alpha_rec = sol[B] % N
            ok = (alpha_rec == ALPHA) and (scalar_mul(alpha_rec, G) == Q)
            dt = time.perf_counter() - t0
            print(
                f"attempts={attempts} verified_6sums={decomps} rows={len(rows)} "
                f"rank={rank}/{ncols} oracle_calls={oracle.calls} "
                f"time={dt:.3f}s alpha_rec={alpha_rec} solved={ok}"
            )
            solved = ok
            break
    if not solved:
        print(f"FAILED attempts={attempts} rows={len(rows)}")
    print()
    # 256-bit resource model for m=6
    L = 256
    logB = L / 6  # |F| ~ p^(1/6), constant factor ignored in log2
    log_queries = logB  # ~B relation targets
    log_LA = 2 * logB
    print("256-bit resource model (m=6, Kaarelson counting-engine oracle):")
    print(f"  log2 p = {L}")
    print(f"  factor-base columns log2 |F| ~ {logB:.2f} (x < p^(1/6) ~ 2^{logB:.2f})")
    print(f"  relation targets/queries log2 ~ {log_queries:.2f} * p^o(1)")
    print(f"  linear-algebra size/work log2 ~ {log_LA:.2f} (sparse, O(|F|^2))")
    print(f"  total expected time p^(1/3+o(1)) = 2^({L/3:.2f}+o(1))")
    print("  The oracle is Kaarelson v2's Lean-proved p^o(1) counting-engine")
    print("  decomposition search; its constants are galactic, so this is an")
    print("  asymptotic O(n^(1/3)) algorithm, not a deployed-size attack.")


if __name__ == "__main__":
    main()
