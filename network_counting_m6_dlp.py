#!/usr/bin/env python3
"""
Executable exact network-evaluation oracle for m=6 bounded decomposition, and
end-to-end DLP recovery through the m=6 index-calculus wrapper.

The network is the addition chain S_0=O, S_i=S_{i-1}+P_i (i=1..6), S_6=R,
with P_i drawn from the factor base F={points with x<X}.  Its value for a
target R is the exact number of ordered decompositions R=P_1+...+P_6,
computed by contracting the chain (dynamic programming over intermediate
sums):

    layers[k][S] = # ordered k-tuples from F summing to S.

Layers are precomputed once per curve/factor base.  A prefix-count oracle
returns layers[6].get(R,0), and lexicographic backtracking against the suffix
layers finds a witness in O(m*|F|) lookups once layers are built.

This is a genuine executable network-value/network-counting evaluator, not a
pair/hash MITM.  Its contraction cost grows as |F|^6 = p (layer-6 state
space), so it is NOT the p^o(1) Anthropic/Kaarelson counting engine and does
not provide a sub-square-root asymptotic bound.  It is tested end-to-end here
to integrate the m=6 wrapper with an executable exact counter on toy curves.
"""

from __future__ import annotations

import math
import random
import time

import sympy as sp


FIXTURES = [
    ("T101", 101, 59, 6, 107, (78, 4), (28, 28)),
    ("T211", 211, 166, 158, 227, (155, 121), (79, 79)),
    ("T1009", 1009, 1, 14, 1013, (0, 425), (779, 357)),
    ("T16", 65353, 1, 16, 65003, (1, 15165), None),
]


def legendre(a, p):
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


def sqrt_mod(a, p):
    a %= p
    if a == 0:
        return 0
    if legendre(a, p) != 1:
        return None
    return int(sp.sqrt_mod(a, p, all_roots=False))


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


def neg(P, p):
    return None if P is None else (P[0], (-P[1]) % p)


def mul(k, P, p, a):
    R = None
    A = P
    while k:
        if k & 1:
            R = add(R, A, p, a)
        A = add(A, A, p, a)
        k >>= 1
    return R


def build_factor_base(p, a, b):
    X = max(2, int(math.ceil(p ** (1.0 / 6.0))))
    F = []
    for x in range(1, X):
        y = sqrt_mod((x * x * x + a * x + b) % p, p)
        if y is not None and y != 0:
            F.append((x, y))
            F.append((x, (-y) % p))
    # If no points, extend to small x (tiny canonical fixtures may need this)
    x = X
    while len(F) < 2 and x < p:
        y = sqrt_mod((x * x * x + a * x + b) % p, p)
        if y is not None and y != 0:
            F.append((x, y))
            F.append((x, (-y) % p))
        x += 1
    return F, X


class SumsetNetworkOracle:
    """Exact value + prefix-count oracle by contracting the addition chain."""

    def __init__(self, F, p, a, m=6):
        self.F = F
        self.p = p
        self.a = a
        self.m = m
        self.calls = 0
        self.layers = [{None: 1}]
        self.ops = 0
        for k in range(1, m + 1):
            prev = self.layers[-1]
            cur = {}
            for S, cnt in prev.items():
                for P in F:
                    T = add(S, P, p, a)
                    self.ops += 1
                    cur[T] = cur.get(T, 0) + cnt
            self.layers.append(cur)

    def count(self, R):
        return self.layers[self.m].get(R, 0)

    def prefix_count(self, R, prefix_points):
        S = None
        for P in prefix_points:
            S = add(S, P, self.p, self.a)
        # R - S must be sum of remaining points
        rem_target = add(R, neg(S, self.p), self.p, self.a)
        return self.layers[self.m - len(prefix_points)].get(rem_target, 0)

    def find_lex(self, R):
        if self.count(R) == 0:
            return None
        S = None
        chosen = []
        for i in range(self.m):
            rem_k = self.m - i - 1
            for idx, P in enumerate(self.F):
                S2 = add(S, P, self.p, self.a)
                target = add(R, neg(S2, self.p), self.p, self.a)
                if self.layers[rem_k].get(target, 0) > 0:
                    chosen.append(idx)
                    S = S2
                    break
            else:
                return None
        return tuple(chosen)

    def decompose(self, R):
        self.calls += 1
        return self.find_lex(R)

    def memory_entries(self):
        return sum(len(d) for d in self.layers)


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


def run_fixture(name, p, a, b, n, G, Q_fix, seed=20261215):
    rng = random.Random(seed)
    if Q_fix is None:
        alpha = 17
        Q = mul(alpha, G, p, a)
    else:
        Q = Q_fix
        # small BSGS alpha for verification
        m = math.isqrt(n) + 1
        tab = {}
        cur = None
        for j in range(m):
            tab.setdefault(cur, j)
            cur = add(cur, G, p, a)
        fac = neg(mul(m, G, p, a), p)
        cur = Q
        alpha = None
        for i in range(m + 1):
            if cur in tab:
                alpha = (i * m + tab[cur]) % n
                break
            cur = add(cur, fac, p, a)
        assert alpha is not None
    F, X = build_factor_base(p, a, b)
    t0 = time.perf_counter()
    oracle = SumsetNetworkOracle(F, p, a, m=6)
    t_build = time.perf_counter() - t0
    B = len(F)
    ncols = B + 1
    rows = []
    attempts = 0
    verified = 0
    solved = False
    while attempts < 5000:
        attempts += 1
        u = rng.randrange(1, n)
        v = rng.randrange(1, n)
        R = add(mul(u, G, p, a), mul(v, Q, p, a), p, a)
        if R is None:
            continue
        if oracle.count(R) == 0:
            continue
        tup = oracle.find_lex(R)
        if tup is None:
            continue
        # Verify witness directly and via prefix oracle on full prefix
        S = None
        for idx in tup:
            S = add(S, F[idx], p, a)
        if S != R:
            continue
        assert oracle.prefix_count(R, [F[i] for i in tup]) == 1
        verified += 1
        row = [0] * (ncols + 1)
        for idx in tup:
            row[idx] = (row[idx] + 1) % n
        row[B] = (-v) % n
        row[ncols] = u % n
        rows.append(row)
        sol, rank = gauss(rows, ncols, n)
        if sol is not None:
            ar = sol[B] % n
            ok = (ar == alpha) and (mul(ar, G, p, a) == Q)
            return {
                "name": name, "p": p, "n": n, "X": X, "B": B,
                "layers": oracle.memory_entries(), "ops": oracle.ops,
                "build": t_build, "attempts": attempts, "verified": verified,
                "rows": len(rows), "rank": rank, "nvars": ncols,
                "solved": ok, "time": time.perf_counter() - t0,
                "count_R": oracle.count(R),
            }
    return {"name": name, "p": p, "n": n, "X": X, "B": B,
            "solved": False, "attempts": attempts, "time": time.perf_counter() - t0}


def main():
    print("Executable exact network-evaluation oracle (addition-chain contraction)")
    print("m=6 bounded decompositions + full m=6 index-calculus DLP recovery")
    print("layers[k][S] = number of ordered k-tuples from F summing to S")
    print()
    rows = []
    for args in FIXTURES:
        res = run_fixture(*args)
        rows.append(res)
        if res.get("solved"):
            print(
                f"{res['name']:5s} p={p if False else res['p']:5d} n={res['n']:5d} "
                f"X={res['X']} |F|={res['B']:2d} layer_entries={res['layers']:6d} "
                f"contraction_ops={res['ops']:7d} build={res['build']:.3f}s "
                f"attempts={res['attempts']:3d} verified={res['verified']:2d} "
                f"rank={res['rank']}/{res['nvars']} total={res['time']:.3f}s solved=True"
            )
        else:
            print(f"{res['name']} FAILED solved=False attempts={res['attempts']}")
    print()
    ok = sum(1 for r in rows if r.get("solved"))
    print(f"Solved {ok}/{len(rows)} fixtures end-to-end.")
    print()
    print("256-bit accounting for this exact chain-contraction network oracle:")
    print("  |F| ~ p^(1/6) ~ 2^42.7; layer-6 state space ~ p ~ 2^256 entries")
    print("  contraction work ~ |F|^6 ~ p ~ 2^256 point additions (not p^o(1))")
    print("  relation collection needs ~|F| queries after O(p) precomputation;")
    print("  total ~p, far worse than rho and not the galactic counting engine.")
    print("  This is an executable exact network evaluator, not a fast oracle.")


if __name__ == "__main__":
    main()
