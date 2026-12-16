#!/usr/bin/env python3
"""
Toy Hellman / Fiat-Naor time-space tradeoff for 3SUM-Indexing (2SUM
membership on a list A) specialized to A = C = V+V versus random control.

Input list A of size N in a large additive cyclic group Z/M (M prime >> N^3
so pair sums are mostly distinct).  Query y asks whether there is a pair
(i,j) with A_i + A_j = y.  The Fiat-Naor/GGH+20 generic tradeoff applies to
the function f(i,j)=A_i+A_j on domain [N^2] with a hash reduction to [D],
D=N^2; Hellman tables of chains length L, c chains per table, Tn tables:
  stored endpoints S ~ c*Tn, preprocessing ~ c*Tn*L f-evaluations,
  online query ~ Tn*L f-evaluations.
We measure actual success probability over all reachable queries, stored
entries, preprocessing and query evaluations for C=V+V and random A, and
compare with direct no-table / full-pair-table baselines.
"""

from __future__ import annotations

import random
import time


def next_prime(x):
    def isp(n):
        if n < 2:
            return False
        d = 2
        while d * d <= n:
            if n % d == 0:
                return False
            d += 1
        return True
    while not isp(x):
        x += 1
    return x


class HellmanIndex:
    def __init__(self, A, M, c, Tn, L, seed=1):
        self.A = A
        self.N = len(A)
        self.M = M
        self.D = self.N * self.N
        self.c = c
        self.Tn = Tn
        self.L = L
        self.rng = random.Random(seed)
        self.tables = []       # list of dict endpoint -> start (one per table)
        self.preproc_evals = 0
        self.F = self._make_Fs()

    def g(self, x):
        N = self.N
        i, j = divmod(x, N)
        return (self.A[i] + self.A[j]) % self.M

    def _make_Fs(self):
        # table r reduction R_r(value) = ((value * mult_r + shift_r) mod M) % D
        # simple pseudo-random reductions; fixed per table
        Fs = []
        M = self.M
        D = self.D
        for r in range(self.Tn):
            mult = self.rng.randrange(1, M)
            shift = self.rng.randrange(M)
            def F(x, mult=mult, shift=shift):
                v = self.g(x)
                return ((v * mult + shift) % M) % D
            Fs.append(F)
        return Fs

    def build(self):
        D = self.D
        for r in range(self.Tn):
            F = self.F[r]
            tab = {}
            for _ in range(self.c):
                start = self.rng.randrange(D)
                cur = start
                for _ in range(self.L):
                    cur = F(cur)
                    self.preproc_evals += 1
                tab.setdefault(cur, start)
            self.tables.append(tab)

    def query(self, y, max_check_steps=None):
        """Return (found_pair, #F_evals) or (None, evals)."""
        D = self.D
        evals = 0
        # check direct pair? query starts from y: need x with g(x)=y.
        # For each table reduction R_r, z=R_r(y); invert F_r at z.
        for r in range(self.Tn):
            F = self.F[r]
            # R_r(y)
            # recover mult/shift not stored; compute by re-evaluating F on x? store R separately
            pass
        return None, evals

    # rewrite with explicit R functions
    def build_Rs(self):
        pass


# simpler implementation storing Fs and Rs explicitly
class Hellman:
    def __init__(self, A, M, c, Tn, L, seed=1):
        self.A = A
        self.N = len(A)
        self.M = M
        self.D = self.N * self.N
        self.c, self.Tn, self.L = c, Tn, L
        rng = random.Random(seed)
        self.params = []
        for _ in range(Tn):
            mult = rng.randrange(1, M)
            shift = rng.randrange(M)
            self.params.append((mult, shift))
        self.tables = []
        self.preproc_evals = 0

    def g(self, x):
        i, j = divmod(x, self.N)
        return (self.A[i] + self.A[j]) % self.M

    def R(self, r, v):
        mult, shift = self.params[r]
        return ((v * mult + shift) % self.M) % self.D

    def F(self, r, x):
        return self.R(r, self.g(x))

    def build(self):
        rng = random.Random(12345)
        for r in range(self.Tn):
            tab = {}
            for _ in range(self.c):
                start = rng.randrange(self.D)
                cur = start
                for _ in range(self.L):
                    cur = self.F(r, cur)
                    self.preproc_evals += 1
                tab.setdefault(cur, start)
            self.tables.append(tab)

    def query(self, y, budget=100000):
        evals = 0
        for r in range(self.Tn):
            z = self.R(r, y)
            cur = z
            # iterate L steps from z looking for endpoint of table r
            for step in range(self.L):
                if cur in self.tables[r]:
                    start = self.tables[r][cur]
                    # recompute chain from start up to L steps, checking g(x)==y
                    x = start
                    for _ in range(self.L + 1):
                        if self.g(x) == y:
                            return x, evals
                        x = self.F(r, x)
                        evals += 1
                    break
                cur = self.F(r, cur)
                evals += 1
                if evals > budget:
                    return None, evals
        return None, evals


def direct_no_table(A, M, y):
    S = set(A)
    for a in A:
        if (y - a) % M in S:
            return True
    return False


def experiment():
    rng = random.Random(20261215)
    print("Hellman/Fiat-Naor 2SUM-indexing toy on C=V+V vs random control")
    print("domain D=N^2; query asks pair sum == y; success over all reachable y")
    print()
    setups = []
    # C=V+V from V of size B=5 -> N~15; random control same N
    B = 5
    M = next_prime(B ** 6 + 99991)
    V = rng.sample(range(1, M), B)
    C = sorted({(V[i] + V[j]) % M for i in range(B) for j in range(i, B)})
    R = rng.sample(range(1, M), len(C))
    setups.append(("C=V+V", C, M))
    setups.append(("random", R, M))
    # make all reachable query set for each list
    for name, A, M in setups:
        N = len(A)
        D = N * N
        reach = sorted({(A[i] + A[j]) % M for i in range(N) for j in range(N)})
        unr = [y for y in range(M) if False]
        print(f"--- {name}: N={N}, D={D}, distinct reachable pair sums={len(reach)} ---")
        for c, Tn, L in [(2, 2, 8), (3, 3, 8), (4, 4, 8), (4, 6, 10), (8, 8, 6)]:
            hm = Hellman(A, M, c, Tn, L, seed=7)
            t0 = time.perf_counter()
            hm.build()
            t_build = time.perf_counter() - t0
            stored = sum(len(t) for t in hm.tables)
            hits = 0
            tot_evals = 0
            t0 = time.perf_counter()
            for y in reach:
                x, ev = hm.query(y)
                tot_evals += ev
                if x is not None:
                    # verify x decodes pair sum y
                    if hm.g(x) == y:
                        hits += 1
            t_query = time.perf_counter() - t0
            # no-table baseline
            nt_ok = sum(1 for y in reach if direct_no_table(A, M, y))
            print(f"  c={c} Tn={Tn} L={L}: stored={stored} preproc_evals={hm.preproc_evals} "
                  f"avg_query_evals={tot_evals/len(reach):.1f} "
                  f"success={hits}/{len(reach)} ({hits/len(reach):.3f}) "
                  f"build={t_build:.3f}s query_all={t_query:.3f}s "
                  f"no_table_success={nt_ok}/{len(reach)}")
        print()
    print("Baselines: no-table S=N, Q~N hash checks (always success);")
    print("full pair table S=N^2, Q=O(1) (always success).")
    print("Fiat-Naor/GGH tradeoff S^3 T ~ N^6 in generic groups; for tiny N")
    print("overhead dominates; C=V+V gives only constant distinct-sum reduction.")


if __name__ == "__main__":
    experiment()
