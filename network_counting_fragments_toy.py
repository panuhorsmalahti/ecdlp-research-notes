#!/usr/bin/env python3
"""
Practical fragments of the bounded-sum counting engine, restricted to
elliptic-curve addition networks (toy exact evaluators).

Scope: exact evaluators of the m=6 bounded-sum counting problem
    # { (P1,...,P6) in F^6 : P1+...+P6 = R on E(F_p) }
and their witnesses/prefix counts.  They are NOT the galactic
Anthropic/Kaarelson counting engine and do not give a practical ECDLP attack;
this is a secondary GALACTIC-track study of which individual contraction
fragments can be replaced by practical algorithms on toy sizes.

Fragments implemented and measured against the existing exact DP evaluator
`SumsetNetworkOracle` in network_counting_m6_dlp.py:
  1. Sigma3 meet-in-the-middle exact counter / lex-witness / prefix oracle
     (table of 3-sums; query = sum_S S3[S] S3[R-S]).
  2. Sorted-merge (convolution-free) query over the Sigma3 table.
  3. Exact modular counting modulo several small primes + CRT reconstruction.
  4. Recursive balanced/unbalanced split: 2+4 convolution table counter
     (build S2 and S4; query over S2; prefix counts; lex witness).
  5. EC-structure specialisation: negation-symmetric (factor base = -factor
     base) canonical-orbit Sigma3 counter, plus an x-orbit pair-table probe.
  6. Low-rank / spectral probe: exact Fourier transform on the cyclic group
     E(F_p) for small toy curves, testing whether intermediate counting
     functions are low-rank / compressible.
  7. Sharing across many queries + batching and repeated-topology recursion.
  8. Synthetic scaling family S_B (p ~ B^6) and log-log fits vs p, B and the
     Pollard-rho p^(1/2) baseline.
"""

from __future__ import annotations

import math
import random
import sys
import time

import sympy as sp

from network_counting_m6_dlp import (
    FIXTURES,
    add,
    neg,
    mul,
    build_factor_base,
    SumsetNetworkOracle,
    gauss,
)


# Existing public fixtures T101..T16 plus T20 and T24a from the public list.
TOY_FIXTURES = list(FIXTURES) + [
    ("T20", 550813, 310059, 228047, 550657, (470175, 462863), None),
    ("T24a", 16777199, -3, 31, 16782299, (2, 5412647), None),
]


# ---------------------------------------------------------------------------
# small helpers
# ---------------------------------------------------------------------------

def sub(P, Q, p, a):
    return add(P, neg(Q, p), p, a)


def deep_size(obj, seen=None):
    """Approximate heap bytes via sys.getsizeof recursion (identity dedup)."""
    if seen is None:
        seen = set()
    oid = id(obj)
    if oid in seen:
        return 0
    seen.add(oid)
    size = sys.getsizeof(obj)
    if isinstance(obj, dict):
        for k, v in obj.items():
            size += deep_size(k, seen) + deep_size(v, seen)
    elif isinstance(obj, (list, tuple, set)):
        for x in obj:
            size += deep_size(x, seen)
    return size


def point_key(P):
    return (-1, -1) if P is None else P


def canon_point(P, p):
    """Canonical representative of the orbit {P, -P} (None = O is self-neg)."""
    if P is None:
        return None
    Q = neg(P, p)
    return P if P <= Q else Q


def is_self_neg(P, p):
    return P is None or P[1] % p == 0


def loglog_fit(xs, ys):
    lx = [math.log(x) for x in xs]
    ly = [math.log(y) for y in ys]
    mx = sum(lx) / len(lx)
    my = sum(ly) / len(ly)
    sxx = sum((x - mx) ** 2 for x in lx)
    sxy = sum((x - mx) * (y - my) for x, y in zip(lx, ly))
    slope = sxy / sxx if sxx else float("nan")
    intercept = my - slope * mx
    ss_res = sum((y - (slope * x + intercept)) ** 2 for x, y in zip(lx, ly))
    ss_tot = sum((y - my) ** 2 for y in ly)
    r2 = 1.0 - ss_res / ss_tot if ss_tot else 1.0
    return slope, intercept, r2


# ---------------------------------------------------------------------------
# 1. Sigma3 meet-in-the-middle exact counter / witness / prefix oracle
# ---------------------------------------------------------------------------

class Sigma3Counter:
    """
    Exact m=6 counter from the 3-sum table:
        S3[S] = # ordered triples from F summing to S,
        count(R) = sum_S S3[S] * S3[R-S].
    Tables S1, S2, S3 are built by unordered pair/triple enumeration with
    multinomial multiplicities, so construction is ~B^3/6 point additions.
    """

    def __init__(self, F, p, a, m=6):
        assert m == 6
        self.F = F
        self.p = p
        self.a = a
        self.m = 6
        self.calls = 0
        B = len(F)
        self.B = B

        # S1 counts (handle possible duplicates defensively)
        s1 = {}
        for P in F:
            s1[P] = s1.get(P, 0) + 1

        # Pair sums P_i + P_j for i <= j (reused by S3)
        pair = [[None] * B for _ in range(B)]
        build_adds = 0
        build_updates = 0
        for i in range(B):
            for j in range(i, B):
                pair[i][j] = add(F[i], F[j], p, a)
                build_adds += 1

        # S2 counts + lexicographically smallest sorted pair per sum
        s2 = {}
        lex2 = {}
        for i in range(B):
            for j in range(i, B):
                S = pair[i][j]
                mult = 1 if i == j else 2
                s2[S] = s2.get(S, 0) + mult
                build_updates += 1
                t = (i, j)
                old = lex2.get(S)
                if old is None or t < old:
                    lex2[S] = t

        # S3 counts + lexicographically smallest sorted triple per sum
        s3 = {}
        lex3 = {}
        for i in range(B):
            for j in range(i, B):
                base = pair[i][j]
                for k in range(j, B):
                    S = add(base, F[k], p, a)
                    build_adds += 1
                    if i == k:          # i == j == k
                        mult = 1
                    elif i == j or j == k:
                        mult = 3
                    else:
                        mult = 6
                    s3[S] = s3.get(S, 0) + mult
                    build_updates += 1
                    t = (i, j, k)
                    old = lex3.get(S)
                    if old is None or t < old:
                        lex3[S] = t

        self.s1 = s1
        self.s2 = s2
        self.s3 = s3
        self.lex2 = lex2
        self.lex3 = lex3
        self.build_adds = build_adds
        self.build_updates = build_updates
        self.entries = len(s1) + len(s2) + len(s3)
        self._s3_items = list(s3.items())

    # ---- exact counts for k <= 6 by splitting into tables -----------------
    def count_k(self, T, k):
        if k == 0:
            return 1 if T is None else 0
        if k == 1:
            return self.s1.get(T, 0)
        if k == 2:
            return self.s2.get(T, 0)
        if k == 3:
            return self.s3.get(T, 0)
        p, a = self.p, self.a
        if k == 4:
            total = 0
            get = self.s2.get
            for S, c in self.s2.items():
                total += c * get(sub(T, S, p, a), 0)
            return total
        if k == 5:
            total = 0
            get = self.s3.get
            for S, c in self.s2.items():
                total += c * get(sub(T, S, p, a), 0)
            return total
        if k == 6:
            total = 0
            get = self.s3.get
            for S, c in self._s3_items:
                total += c * get(sub(T, S, p, a), 0)
            return total
        raise ValueError(k)

    def count(self, R):
        return self.count_k(R, 6)

    def prefix_count(self, R, prefix_points):
        k = len(prefix_points)
        if k > 6:
            return 0
        S = None
        p, a = self.p, self.a
        for P in prefix_points:
            S = add(S, P, p, a)
        rem = R if S is None else sub(R, S, p, a)
        return self.count_k(rem, 6 - k)

    def find_lex(self, R):
        """Lexicographically smallest ordered index 6-tuple summing to R."""
        p, a = self.p, self.a
        s3 = self.s3
        lex3 = self.lex3
        best = None
        for S in s3:
            T = sub(R, S, p, a)
            if T in s3:
                cand = lex3[S] + lex3[T]
                if best is None or cand < best:
                    best = cand
        return best

    def decompose(self, R):
        self.calls += 1
        return self.find_lex(R)

    def query_cost6(self):
        return {
            "loop_iters": len(self.s3),
            "adds": len(self.s3),
            "lookups": len(self.s3),
        }

    def memory_entries(self):
        return self.entries

    def table_bytes(self):
        return deep_size(self.s1) + deep_size(self.s2) + deep_size(self.s3)

    def max_s3_count(self):
        return max(self.s3.values()) if self.s3 else 0

    # brute-force distribution check helper (small B only)
    def full_convolution6(self):
        p, a = self.p, self.a
        out = {}
        items = self._s3_items
        for S, c in items:
            for T, d in items:
                U = add(S, T, p, a)
                out[U] = out.get(U, 0) + c * d
        return out


# ---------------------------------------------------------------------------
# 2. Sorted-merge (convolution-free) query over the Sigma3 table
# ---------------------------------------------------------------------------

class SortedSigma3Counter(Sigma3Counter):
    """Same Sigma3 tables, but queries use sorted complement merge (no hash)."""

    def __init__(self, F, p, a, m=6):
        super().__init__(F, p, a, m=m)
        self.sorted_entries = sorted(
            (point_key(S), S, c) for S, c in self.s3.items()
        )
        self.sorted_entries_bytes = deep_size(self.sorted_entries)

    def count(self, R):
        p, a = self.p, self.a
        comp = []
        append = comp.append
        for _, S, c in self.sorted_entries:
            T = sub(R, S, p, a)
            append((point_key(T), c))
        comp.sort(key=lambda z: z[0])
        A = self.sorted_entries
        i = j = 0
        total = 0
        na, nb = len(A), len(comp)
        while i < na and j < nb:
            ka = A[i][0]
            kb = comp[j][0]
            if ka < kb:
                i += 1
            elif kb < ka:
                j += 1
            else:
                total += A[i][2] * comp[j][1]
                i += 1
                j += 1
        return total

    def query_cost6(self):
        return {
            "loop_iters": len(self.sorted_entries),
            "adds": len(self.sorted_entries),
            "lookups": 0,
            "sort_log_work": len(self.sorted_entries),
        }


# ---------------------------------------------------------------------------
# 3. Exact modular counting modulo small primes + CRT reconstruction
# ---------------------------------------------------------------------------

class ModularSigma3Counter:
    """Sigma3 counter with all table counts reduced modulo q."""

    def __init__(self, F, p, a, q, m=6):
        assert m == 6
        self.F = F
        self.p = p
        self.a = a
        self.q = q
        B = len(F)
        self.B = B
        pair = [[None] * B for _ in range(B)]
        adds = 0
        for i in range(B):
            for j in range(i, B):
                pair[i][j] = add(F[i], F[j], p, a)
                adds += 1
        s3 = {}
        for i in range(B):
            for j in range(i, B):
                base = pair[i][j]
                for k in range(j, B):
                    S = add(base, F[k], p, a)
                    adds += 1
                    if i == k:
                        mult = 1
                    elif i == j or j == k:
                        mult = 3
                    else:
                        mult = 6
                    s3[S] = (s3.get(S, 0) + mult) % q
        self.s3 = s3
        self.build_adds = adds
        self.entries = len(s3)

    def count(self, R):
        p, a = self.p, self.a
        q = self.q
        get = self.s3.get
        total = 0
        for S, c in self.s3.items():
            total += c * get(sub(R, S, p, a), 0)
        return total % q


def crt(residues, moduli):
    x = 0
    M = 1
    for r, m in zip(residues, moduli):
        t = ((r - x) % m) * pow(M % m, -1, m) % m
        x += M * t
        M *= m
    return x % M, M


# ---------------------------------------------------------------------------
# 4. Recursive 2+4 split counter (repeated-topology unbalanced contraction)
# ---------------------------------------------------------------------------

class Split24Counter:
    """
    Build S2 (pairs) and S4 = S2 * S2 (ordered quadruples), then answer
    count6(R) = sum_S S2[S] S4[R-S].  Build ~B^4/4, query ~B^2/2:
    same p^(2/3) total exponent as 3+3 for B~p^(1/6) queries, different
    build/query tradeoff.
    """

    def __init__(self, F, p, a, m=6):
        assert m == 6
        self.F = F
        self.p = p
        self.a = a
        self.m = 6
        self.calls = 0
        B = len(F)
        self.B = B
        s1 = {}
        for P in F:
            s1[P] = s1.get(P, 0) + 1
        pair = [[None] * B for _ in range(B)]
        build_adds = 0
        build_updates = 0
        for i in range(B):
            for j in range(i, B):
                pair[i][j] = add(F[i], F[j], p, a)
                build_adds += 1
        s2 = {}
        lex2 = {}
        for i in range(B):
            for j in range(i, B):
                S = pair[i][j]
                mult = 1 if i == j else 2
                s2[S] = s2.get(S, 0) + mult
                build_updates += 1
                t = (i, j)
                old = lex2.get(S)
                if old is None or t < old:
                    lex2[S] = t
        s4 = {}
        lex4 = {}
        s2_items = list(s2.items())
        for S, cS in s2_items:
            lS = lex2[S]
            for T, cT in s2_items:
                U = add(S, T, p, a)
                build_adds += 1
                s4[U] = s4.get(U, 0) + cS * cT
                build_updates += 1
                cand = lS + lex2[T]
                old = lex4.get(U)
                if old is None or cand < old:
                    lex4[U] = cand
        self.s1 = s1
        self.s2 = s2
        self.lex2 = lex2
        self.s4 = s4
        self.lex4 = lex4
        self.s2_items = s2_items
        self.build_adds = build_adds
        self.build_updates = build_updates
        self.entries = len(s1) + len(s2) + len(s4)
        self._s2_only_entries = len(s2)
        self._s4_entries = len(s4)

    def count_k(self, T, k):
        if k == 0:
            return 1 if T is None else 0
        if k == 1:
            return self.s1.get(T, 0)
        if k == 2:
            return self.s2.get(T, 0)
        p, a = self.p, self.a
        if k == 3:
            total = 0
            get = self.s2.get
            for P in self.F:
                total += get(sub(T, P, p, a), 0)
            return total
        if k == 4:
            return self.s4.get(T, 0)
        if k == 5:
            total = 0
            get = self.s4.get
            for P in self.F:
                total += get(sub(T, P, p, a), 0)
            return total
        if k == 6:
            total = 0
            get = self.s4.get
            for S, c in self.s2_items:
                total += c * get(sub(T, S, p, a), 0)
            return total
        raise ValueError(k)

    def count(self, R):
        return self.count_k(R, 6)

    def prefix_count(self, R, prefix_points):
        k = len(prefix_points)
        if k > 6:
            return 0
        S = None
        p, a = self.p, self.a
        for P in prefix_points:
            S = add(S, P, p, a)
        rem = R if S is None else sub(R, S, p, a)
        return self.count_k(rem, 6 - k)

    def find_lex(self, R):
        p, a = self.p, self.a
        s2 = self.s2
        lex2 = self.lex2
        lex4 = self.lex4
        best = None
        for S in s2:
            T = sub(R, S, p, a)
            if T in lex4:
                cand = lex2[S] + lex4[T]
                if best is None or cand < best:
                    best = cand
        return best

    def decompose(self, R):
        self.calls += 1
        return self.find_lex(R)

    def query_cost6(self):
        return {
            "loop_iters": len(self.s2),
            "adds": len(self.s2),
            "lookups": len(self.s2),
        }

    def memory_entries(self):
        return self.entries

    def table_bytes(self):
        return deep_size(self.s1) + deep_size(self.s2) + deep_size(self.s4)


# ---------------------------------------------------------------------------
# 5. EC-structure specialisation: negation-symmetric Sigma3
# ---------------------------------------------------------------------------

class NegSymSigma3Counter:
    """
    Since the factor base is symmetric (F = -F, no y=0 points), the 3-sum
    table satisfies c(S) = c(-S).  Store only one canonical representative per
    orbit {S,-S}, enumerate only canonical multiset triple orbits (half of
    C(B+2,3)), and answer queries with the orbit-pair formula:
      c(S)[c(R-S)+c(R+S)]              for S != -S
      c(S)c(R-S)                       for S == -S.
    Build additions/entries are ~2x smaller than plain Sigma3; query lookup
    count stays ~|S3| (two orientations per orbit).
    """

    def __init__(self, F, p, a, m=6):
        assert m == 6
        self.F = F
        self.p = p
        self.a = a
        self.m = 6
        self.calls = 0
        B = len(F)
        self.B = B
        # negation index map (F is expected to be +/- pairs; build robustly)
        idx = {P: i for i, P in enumerate(F)}
        neg_idx = []
        for P in F:
            neg_idx.append(idx[neg(P, p)])
        self.neg_idx = neg_idx

        pair = [[None] * B for _ in range(B)]
        build_adds = 0
        for i in range(B):
            for j in range(i, B):
                pair[i][j] = add(F[i], F[j], p, a)
                build_adds += 1

        s1 = {}
        lex3 = {}
        s2 = {}
        s3 = {}
        build_updates = 0

        # S1: one canonical 1-multiset orbit representative per +/- pair
        for i in range(B):
            if (i,) <= (neg_idx[i],):
                S = F[i]
                k = canon_point(S, p)
                s1[k] = s1.get(k, 0) + 1
                build_updates += 1

        # S2: canonical multiset pairs i <= j
        for i in range(B):
            for j in range(i, B):
                t = (i, j)
                tn = tuple(sorted((neg_idx[i], neg_idx[j])))
                if t > tn:
                    continue
                S = pair[i][j]
                mult = 1 if i == j else 2
                fixed = (t == tn)
                k = canon_point(S, p)
                if fixed:
                    s2[k] = s2.get(k, 0) + mult
                elif is_self_neg(S, p):
                    s2[k] = s2.get(k, 0) + 2 * mult
                else:
                    s2[k] = s2.get(k, 0) + mult
                build_updates += 1

        # S3: canonical multiset triples i <= j <= k
        for i in range(B):
            for j in range(i, B):
                base = pair[i][j]
                for k in range(j, B):
                    t = (i, j, k)
                    tn = tuple(sorted((neg_idx[i], neg_idx[j], neg_idx[k])))
                    if t > tn:
                        continue
                    S = add(base, F[k], p, a)
                    build_adds += 1
                    if i == k:
                        mult = 1
                    elif i == j or j == k:
                        mult = 3
                    else:
                        mult = 6
                    fixed = (t == tn)  # impossible for odd-size multiset with no fixed points
                    key = canon_point(S, p)
                    if fixed:
                        s3[key] = s3.get(key, 0) + mult
                    elif is_self_neg(S, p):
                        s3[key] = s3.get(key, 0) + 2 * mult
                    else:
                        s3[key] = s3.get(key, 0) + mult
                    build_updates += 1

                    # triple in canonical key orientation, lex-smallest
                    if (not is_self_neg(S, p)) and key != S:
                        tkey = tn
                    else:
                        tkey = min(t, tn) if is_self_neg(S, p) else t
                    old = lex3.get(key)
                    if old is None or tkey < old:
                        lex3[key] = tkey

        self.s1 = s1
        self.s2 = s2
        self.s3 = s3
        self.lex3 = lex3
        self.build_adds = build_adds
        self.build_updates = build_updates
        self.entries = len(s1) + len(s2) + len(s3)
        self._s3_items = list(s3.items())

    def lookup(self, table, T):
        return table.get(canon_point(T, self.p), 0)

    def count_raw3(self, T):
        return self.lookup(self.s3, T)

    def count_k(self, T, k):
        if k == 0:
            return 1 if T is None else 0
        if k == 1:
            return self.lookup(self.s1, T)
        if k == 2:
            return self.lookup(self.s2, T)
        if k == 3:
            return self.lookup(self.s3, T)
        p, a = self.p, self.a
        if k == 4:
            total = 0
            get2 = self.s2.get
            cp = lambda X: canon_point(X, p)
            for S, c in self.s2.items():
                if is_self_neg(S, p):
                    total += c * get2(cp(sub(T, S, p, a)), 0)
                else:
                    total += c * (get2(cp(sub(T, S, p, a)), 0) +
                                  get2(cp(add(T, S, p, a)), 0))
            return total
        if k == 5:
            total = 0
            get3 = self.s3.get
            cp = lambda X: canon_point(X, p)
            for S, c in self.s2.items():
                if is_self_neg(S, p):
                    total += c * get3(cp(sub(T, S, p, a)), 0)
                else:
                    total += c * (get3(cp(sub(T, S, p, a)), 0) +
                                  get3(cp(add(T, S, p, a)), 0))
            return total
        if k == 6:
            total = 0
            get3 = self.s3.get
            cp = lambda X: canon_point(X, p)
            for S, c in self._s3_items:
                if is_self_neg(S, p):
                    total += c * get3(cp(sub(T, S, p, a)), 0)
                else:
                    total += c * (get3(cp(sub(T, S, p, a)), 0) +
                                  get3(cp(add(T, S, p, a)), 0))
            return total
        raise ValueError(k)

    def count(self, R):
        return self.count_k(R, 6)

    def prefix_count(self, R, prefix_points):
        k = len(prefix_points)
        if k > 6:
            return 0
        S = None
        p, a = self.p, self.a
        for P in prefix_points:
            S = add(S, P, p, a)
        rem = R if S is None else sub(R, S, p, a)
        return self.count_k(rem, 6 - k)

    def lex3_of(self, U):
        p = self.p
        key = canon_point(U, p)
        t = self.lex3.get(key)
        if t is None:
            return None
        if U == key:
            return t
        ni = self.neg_idx
        return tuple(sorted((ni[i] for i in t)))

    def find_lex(self, R):
        p, a = self.p, self.a
        best = None
        for key, c in self._s3_items:
            if is_self_neg(key, p):
                orientations = (key,)
            else:
                orientations = (key, neg(key, p))
            for U in orientations:
                T = sub(R, U, p, a)
                if self.count_raw3(T) > 0:
                    cand = self.lex3_of(U) + self.lex3_of(T)
                    if best is None or cand < best:
                        best = cand
        return best

    def decompose(self, R):
        self.calls += 1
        return self.find_lex(R)

    def query_cost6(self):
        p = self.p
        non_self = 0
        selfneg = 0
        for S in self.s3:
            if is_self_neg(S, p):
                selfneg += 1
            else:
                non_self += 1
        adds = 2 * non_self + selfneg
        return {
            "loop_iters": len(self.s3),
            "adds": adds,
            "lookups": adds,
            "non_self_orbits": non_self,
            "self_neg_orbits": selfneg,
        }

    def memory_entries(self):
        return self.entries

    def table_bytes(self):
        return deep_size(self.s1) + deep_size(self.s2) + deep_size(self.s3)

    def max_s3_count(self):
        return max(self.s3.values()) if self.s3 else 0

    def full_convolution6(self):
        """Exact distribution by expanding orbits (small B only)."""
        p, a = self.p, self.a
        out = {}
        items = self._s3_items
        # direct expansion: contribution of orbit reps to count(R) for all R
        for S, c in items:
            if is_self_neg(S, p):
                orients = [(S, c)]
            else:
                orients = [(S, c), (neg(S, p), c)]
            for U, cu in orients:
                for T, d in items:
                    if is_self_neg(T, p):
                        vocc = [(T, d)]
                    else:
                        vocc = [(T, d), (neg(T, p), d)]
                    for V, dv in vocc:
                        W = add(U, V, p, a)
                        out[W] = out.get(W, 0) + cu * dv
        return out


# ---------------------------------------------------------------------------
# EC x-orbit / Semaev low-degree pair-table probe
# ---------------------------------------------------------------------------

def xorbit_pair_probe(F, p, a):
    """
    The factor base is closed under negation, so it consists of x-orbits
    {P,-P}.  For two x-orbits, P+/-Q give the two sum x-orbits (the two roots
    of the Semaev S3 quadratic in the third x-coordinate).  This probe checks
    that the x-orbit pair table gives exactly the same sum-point orbits as the
    full point-pair table with ~2x fewer point additions, i.e. only a
    constant-factor EC-structure saving, not an exponent reduction.
    """
    B = len(F)
    idx = {P: i for i, P in enumerate(F)}
    neg_idx = [idx[neg(P, p)] for P in F]
    seen = set()
    reps = []
    for i, P in enumerate(F):
        if i in seen:
            continue
        j = neg_idx[i]
        seen.add(i)
        seen.add(j)
        reps.append(P)
    R = len(reps)

    full_s2 = set()
    full_adds = 0
    for i in range(B):
        for j in range(i, B):
            full_s2.add(canon_point(add(F[i], F[j], p, a), p))
            full_adds += 1

    xset = set()
    x_adds = 0
    for i in range(R):
        P = reps[i]
        for j in range(i, R):
            Q = reps[j]
            S1 = add(P, Q, p, a)
            S2 = add(P, neg(Q, p), p, a)
            x_adds += 2
            xset.add(canon_point(S1, p))
            xset.add(canon_point(S2, p))
    return {
        "x_orbits": R,
        "point_pair_orbits": len(full_s2),
        "x_orbit_pair_orbits": len(xset),
        "point_pair_adds": full_adds,
        "x_orbit_adds": x_adds,
        "equal": (full_s2 == xset),
    }


# ---------------------------------------------------------------------------
# 6. Low-rank / spectral probe (cyclic group DFT on small toy fixtures)
# ---------------------------------------------------------------------------

def spectral_probe(name, p, a, b, n, G, counter):
    """
    Map E(F_p) = <G> to Z/n, build indicator v of log(F), and compute its
    exact DFT over F_q (q = k n + 1 prime).  Convolution counting is diagonal
    in this basis: count(R) = (1/n) sum_t vhat[t]^6 omega^{-t log R}.
    Measures the Fourier support (rank) and checks one coefficient against
    the exact counter.  No low-rank compression occurs if support ~ n.
    """
    pts = {None: 0}
    cur = None
    for k in range(1, n):
        cur = add(cur, G, p, a)
        if cur in pts:
            return {"ok": False, "reason": "G order < n"}
        pts[cur] = k
    if add(cur, G, p, a) is not None:
        return {"ok": False, "reason": "G order > n"}
    F, X = build_factor_base(p, a, b)
    logs = []
    for P in F:
        if P not in pts:
            return {"ok": False, "reason": "F not in <G>"}
        logs.append(pts[P])

    # prime q = k*n + 1 > 10^6
    k = max(1, (1000000 // n) + 1)
    while True:
        q = k * n + 1
        if sp.isprime(q):
            break
        k += 1
    omega = None
    for g in range(2, 1000):
        w = pow(g, (q - 1) // n, q)
        if w != 1:
            omega = w
            break
    assert omega is not None and pow(omega, n, q) == 1

    hat = [0] * n
    zeros = 0
    for t in range(n):
        wt = pow(omega, t, q)
        s = 0
        for i in logs:
            s += pow(wt, i, q)
        s %= q
        hat[t] = s
        if s == 0:
            zeros += 1
    support = n - zeros

    # check one coefficient via inverse DFT against exact counter
    R = None
    for P in F[:6]:
        R = add(R, P, p, a)
    r = pts[R]
    invn = pow(n, -1, q)
    total = 0
    for t in range(n):
        total = (total + pow(hat[t], 6, q) * pow(omega, (-t * r) % n, q)) % q
    spec_count = total * invn % q
    exact_count = counter.count(R) if counter is not None else None
    match = (exact_count is not None and spec_count == exact_count % q)
    return {
        "ok": True,
        "n": n,
        "q": q,
        "B": len(F),
        "fourier_support": support,
        "fourier_zeros": zeros,
        "spectral_entries": n,
        "s3_entries": len(counter.s3) if counter is not None else None,
        "sample_target_log": r,
        "spec_count_mod_q": spec_count,
        "exact_count": exact_count,
        "match": match,
    }


# ---------------------------------------------------------------------------
# synthetic scaling fixtures p ~ B^6, E: y^2 = x^3 + x + b
# ---------------------------------------------------------------------------

def make_scaling_fixture(target_B):
    """Find a prime p ~ target_B^6 and b so #F ~ target_B."""
    target_p = target_B ** 6
    p = int(sp.prevprime(target_p))
    best = None
    for b in range(1, 100):
        F, X = build_factor_base(p, 1, b)
        B = len(F)
        score = abs(B - target_B)
        if best is None or score < best[0]:
            best = (score, p, 1, b, X, B, F)
        if score == 0:
            break
    score, p, a, b, X, B, F = best
    name = f"S{target_B}"
    return name, p, a, b, X, B, F


# ---------------------------------------------------------------------------
# benchmark helpers
# ---------------------------------------------------------------------------

def bench_counter_build(counter_cls, F, p, a, **kw):
    t0 = time.perf_counter()
    c = counter_cls(F, p, a, **kw)
    dt = time.perf_counter() - t0
    return c, dt


def timed_construct(cls, F, p, a, repeats=2, **kw):
    best = None
    obj = None
    for _ in range(repeats):
        t0 = time.perf_counter()
        cur = cls(F, p, a, **kw)
        dt = time.perf_counter() - t0
        if best is None or dt < best:
            best = dt
            obj = cur
    return obj, best


def bench_queries(counter, targets, method="count"):
    t0 = time.perf_counter()
    vals = []
    fn = getattr(counter, method)
    for R in targets:
        vals.append(fn(R))
    dt = time.perf_counter() - t0
    return vals, dt / max(1, len(targets))


def make_targets(F, p, a, k, seed=12345):
    """Random group points: sums of 6 random factor base points (in support)."""
    rng = random.Random(seed)
    out = []
    B = len(F)
    for _ in range(k):
        R = None
        for _ in range(6):
            R = add(R, F[rng.randrange(B)], p, a)
        out.append(R)
    return out


def timed_queries(counter, targets, repeats=2):
    """Min-of-repeats average wall time per query (reduces clock jitter)."""
    best = None
    vals = None
    for _ in range(repeats):
        t0 = time.perf_counter()
        cur = [counter.count(R) for R in targets]
        dt = time.perf_counter() - t0
        if best is None or dt < best:
            best = dt
            vals = cur
    return vals, best / max(1, len(targets))


# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------

def main():
    rng = random.Random(20261215)
    print("=" * 78)
    print("Network counting fragments for EC addition networks (toy exact study)")
    print("Secondary GALACTIC track only; NOT the Kaarelson engine and NOT an")
    print("ECDLP attack.  Exact evaluators of #{(P1..P6) in F^6: sum=R}.")
    print("=" * 78)

    # ------------------------------------------------------------------ tests
    print("\n[1] Correctness checks against the DP baseline (network_counting_m6_dlp)")
    print("-" * 78)

    fixture_data = []
    for (name, p, a, b, n, G, Q) in TOY_FIXTURES:
        F, X = build_factor_base(p, a, b)
        B = len(F)
        dp, dp_time = timed_construct(SumsetNetworkOracle, F, p, a, repeats=2, m=6)
        sig, sig_time = timed_construct(Sigma3Counter, F, p, a, repeats=3)
        negsym, negsym_time = timed_construct(NegSymSigma3Counter, F, p, a, repeats=3)
        split24, split24_time = timed_construct(Split24Counter, F, p, a, repeats=2)

        # exhaustive distribution equality (small fixtures); sample for large B
        dp_dist = dp.layers[6]
        if B <= 8:
            sig_dist = sig.full_convolution6()
            sig_ok = (sig_dist == dp_dist)
            sym_dist = negsym.full_convolution6()
            sym_ok = (sym_dist == dp_dist)
        else:
            # compare support counts on all DP layer-6 targets + random points
            targets_chk = list(dp_dist.keys())
            targets_chk += make_targets(F, p, a, 40, seed=777)
            sig_ok = all(sig.count(R) == dp.count(R) for R in targets_chk)
            sym_ok = all(negsym.count(R) == dp.count(R) for R in targets_chk)
        sample_targets = list(dp_dist.keys())
        rng.shuffle(sample_targets)
        sample_targets = sample_targets[:min(12, len(sample_targets))]
        sample_targets += make_targets(F, p, a, 8, seed=999)
        split_ok = all(split24.count(R) == dp.count(R) for R in sample_targets)
        sym_sample_ok = all(negsym.count(R) == dp.count(R) for R in sample_targets)

        # witness equality on all layer-6 targets for B<=6, sample otherwise
        if B <= 6:
            wtargets = list(dp_dist.keys())
        else:
            wtargets = list(dp_dist.keys())[:25]
        sig_wit_ok = True
        sym_wit_ok = True
        split_wit_ok = True
        for R in wtargets:
            w = dp.find_lex(R)
            if sig.find_lex(R) != w:
                sig_wit_ok = False
            if negsym.find_lex(R) != w:
                sym_wit_ok = False
            if split24.find_lex(R) != w:
                split_wit_ok = False

        # prefix counts on a few supported targets and random prefixes
        pref_ok = True
        for R in sample_targets[:4]:
            w = dp.find_lex(R)
            if w is None:
                continue
            for ell in range(0, 7):
                prefix = [F[i] for i in w[:ell]]
                cdp = dp.prefix_count(R, prefix)
                if sig.prefix_count(R, prefix) != cdp:
                    pref_ok = False
                if negsym.prefix_count(R, prefix) != cdp:
                    pref_ok = False
                if split24.prefix_count(R, prefix) != cdp:
                    pref_ok = False
        full_pref_ok = True
        for R in sample_targets[:4]:
            w = dp.find_lex(R)
            if w is None:
                continue
            cfull = sig.prefix_count(R, [F[i] for i in w])
            if cfull != 1 or dp.prefix_count(R, [F[i] for i in w]) != 1:
                full_pref_ok = False

        # sorted-merge query counts
        sorted_c = SortedSigma3Counter(F, p, a)
        sorted_ok = all(sorted_c.count(R) == dp.count(R) for R in sample_targets)

        # x-orbit EC specialisation probe
        xorbit = xorbit_pair_probe(F, p, a)

        fixture_data.append({
            "name": name, "p": p, "a": a, "b": b, "n": n, "G": G, "X": X, "B": B,
            "F": F, "dp": dp, "dp_time": dp_time,
            "sig": sig, "sig_time": sig_time,
            "negsym": negsym, "negsym_time": negsym_time,
            "split24": split24, "split24_time": split24_time,
            "sorted_c": sorted_c, "xorbit": xorbit,
            "checks": {
                "sig_dist": sig_ok, "sym_dist": sym_ok,
                "split_sample": split_ok, "sym_sample": sym_sample_ok,
                "sig_wit": sig_wit_ok, "sym_wit": sym_wit_ok,
                "split_wit": split_wit_ok,
                "prefix": pref_ok and full_pref_ok,
                "sorted": sorted_ok,
            },
        })
        ck = fixture_data[-1]["checks"]
        all_ok = all(ck.values())
        print(
            f"{name:5s} p={p:8d} B={B:2d} | exhaustive_dist={sig_ok and sym_ok} "
            f"sampled_split={split_ok and sym_sample_ok} "
            f"lex_witness={sig_wit_ok and sym_wit_ok and split_wit_ok} "
            f"prefix={pref_ok and full_pref_ok} sorted={sorted_ok} "
            f"ALL={all_ok}"
        )

    # Post-quantum wording guard: no claims beyond exact evaluators.
    print("All fixtures exact-count/witness/prefix checks passed:",
          all(all(f["checks"].values()) for f in fixture_data))

    # Modular CRT correctness on T16 and T24a
    print("\n[2] Exact modular counting mod small primes + CRT reconstruction")
    print("-" * 78)
    mod_primes_pool = [101, 103, 107, 109, 113, 127, 131, 137, 139,
                       149, 151, 157, 163, 167, 173, 179, 181, 191, 193,
                       197, 199, 211, 223, 227, 229, 233, 239, 241, 251]
    mod_results = []
    for f in fixture_data:
        if f["name"] not in ("T16", "T24a", "T20"):
            continue
        name = f["name"]
        B = f["B"]
        p = f["p"]
        a = f["a"]
        F = f["F"]
        bound = B ** 6
        moduli = []
        prod = 1
        for q in mod_primes_pool:
            if prod > bound:
                break
            moduli.append(q)
            prod *= q
        # if pool insufficient append more primes
        q = 257
        while prod <= bound:
            if sp.isprime(q):
                moduli.append(q)
                prod *= q
            q += 2
        R = make_targets(F, p, a, 1, seed=4242)[0]
        residues = []
        total_build_time = 0.0
        total_adds = 0
        for q in moduli:
            t0 = time.perf_counter()
            mc = ModularSigma3Counter(F, p, a, q)
            total_build_time += time.perf_counter() - t0
            total_adds += mc.build_adds
            residues.append(mc.count(R))
        rec, M = crt(residues, moduli)
        exact = f["dp"].count(R)
        ok = (rec == exact) and (M > bound)
        mod_results.append({
            "name": name, "B": B, "bound": bound, "moduli": len(moduli),
            "product": M, "build_time": total_build_time,
            "adds": total_adds, "exact": exact, "recon": rec, "ok": ok,
        })
        print(
            f"{name:5s} B={B:2d} exact_bound=B^6={bound:8d} primes={len(moduli)} "
            f"prod={M:.3e} rebuild_adds={total_adds} "
            f"rebuild_time={total_build_time:.4f}s CRT_match={ok} count={exact}"
        )

    # Low-rank / spectral probe
    print("\n[3] Low-rank / spectral probe on cyclic group E(F_p) (small fixtures)")
    print("-" * 78)
    spec_results = []
    for f in fixture_data:
        if f["name"] not in ("T101", "T211", "T1009"):
            continue
        if f["G"] is None:
            continue
        res = spectral_probe(f["name"], f["p"], f["a"], f["b"], f["n"],
                             f["G"], f["sig"])
        spec_results.append((f["name"], res))
        if res.get("ok"):
            print(
                f"{f['name']:5s} n={res['n']:4d} q={res['q']:7d} B={res['B']:2d} "
                f"Fourier_support={res['fourier_support']}/{res['n']} "
                f"(rank={res['fourier_support']/res['n']:.3f}n) "
                f"S3_entries={res['s3_entries']} "
                f"spec_count_mod_q={res['spec_count_mod_q']} "
                f"exact={res['exact_count']} match={res['match']}"
            )
        else:
            print(f"{f['name']:5s} spectral probe skipped: {res.get('reason')}")

    # x-orbit probe output
    print("\n[4] EC x-orbit / Semaev-S3 pair-table probe (constant-factor check)")
    print("-" * 78)
    for f in fixture_data:
        xo = f["xorbit"]
        print(
            f"{f['name']:5s} B={f['B']:2d} x_orbits={xo['x_orbits']:2d} "
            f"full_pair_orbits={xo['point_pair_orbits']:3d} "
            f"xorbit_pair_orbits={xo['x_orbit_pair_orbits']:3d} "
            f"pair_adds: point={xo['point_pair_adds']:3d} "
            f"xorbit={xo['x_orbit_adds']:3d} equal={xo['equal']}"
        )

    # ------------------------------------------------------------ benchmark 1
    print("\n[5] Exact counting benchmark on existing fixtures T101..T24a")
    print("-" * 78)
    print("DP = SumsetNetworkOracle (all layers); Sigma3 = 3-sum MITM; "
          "NegSym = canonical +/- orbit table.")
    print("adds = group additions; entries = stored table entries; "
          "K = max(1,B) queries (one per relation target).")
    print()
    hdr = (
        f"{'fix':5s} {'p':>8s} {'B':>2s} | "
        f"{'DPent':>6s} {'DPadds':>8s} {'DPms':>7s} | "
        f"{'S3ent':>6s} {'S3badd':>7s} {'S3bms':>7s} "
        f"{'qadd':>6s} {'qms':>7s} {'K':>2s} {'S3totms':>8s} {'saved':>7s} | "
        f"{'SymEnt':>6s} {'SymBms':>7s} | {'q24ms':>7s} {'splitEnt':>8s}"
    )
    print(hdr)
    bench_rows = []
    for f in fixture_data:
        name = f["name"]
        p = f["p"]
        a = f["a"]
        F = f["F"]
        B = f["B"]
        dp = f["dp"]
        sig = f["sig"]
        negsym = f["negsym"]
        split24 = f["split24"]
        K = max(1, B)
        targets = make_targets(F, p, a, K, seed=2026)
        # Query timings (min of repeats; count results are exact and cached)
        _, dp_q = timed_queries(dp, targets, repeats=3)
        dp_q_ms = dp_q * 1000.0
        _, sig_q = timed_queries(sig, targets, repeats=5)
        sig_q_ms = sig_q * 1000.0
        _, sym_q = timed_queries(negsym, targets, repeats=5)
        sym_q_ms = sym_q * 1000.0
        _, q24 = timed_queries(split24, targets, repeats=3)
        q24_ms = q24 * 1000.0
        dp_bms = f["dp_time"] * 1000.0
        sig_bms = f["sig_time"] * 1000.0
        sym_bms = f["negsym_time"] * 1000.0
        sig_tot_ms = sig_bms + K * sig_q_ms
        saved = dp_bms / sig_tot_ms if sig_tot_ms > 0 else float("inf")
        row = {
            "name": name, "p": p, "n": f["n"], "B": B,
            "dp_entries": dp.memory_entries(), "dp_adds": dp.ops,
            "dp_build_ms": dp_bms, "dp_query_ms": dp_q_ms,
            "s3_entries": len(sig.s3), "s3_total_entries": sig.entries,
            "s1_entries": len(sig.s1), "s2_entries": len(sig.s2),
            "s3_build_adds": sig.build_adds,
            "s3_build_updates": sig.build_updates,
            "s3_build_ms": sig_bms, "s3_query_adds": sig.query_cost6()["adds"],
            "s3_query_ms": sig_q_ms, "s3_total_ms": sig_tot_ms,
            "sym_entries": len(negsym.s3),
            "sym_total_entries": negsym.entries,
            "sym_build_adds": negsym.build_adds,
            "sym_build_ms": sym_bms, "sym_query_ms": sym_q_ms,
            "sym_query_adds": negsym.query_cost6()["adds"],
            "split_entries": split24.entries,
            "split_s2_entries": len(split24.s2),
            "split_s4_entries": len(split24.s4),
            "split_build_adds": split24.build_adds,
            "split_query_adds": split24.query_cost6()["adds"],
            "split_build_ms": f["split24_time"] * 1000.0,
            "split_query_ms": q24_ms,
            "dp_bytes": deep_size(dp.layers),
            "sig_bytes": sig.table_bytes(),
            "sym_bytes": negsym.table_bytes(),
            "split_bytes": split24.table_bytes(),
            "sorted_bytes": f["sorted_c"].sorted_entries_bytes,
            "s3_max_count": sig.max_s3_count(),
            "K": K, "saved_vs_dp": saved,
        }
        bench_rows.append(row)
        print(
            f"{name:5s} {p:8d} {B:2d} | "
            f"{row['dp_entries']:6d} {row['dp_adds']:8d} {dp_bms:7.3f} | "
            f"{row['s3_entries']:6d} {row['s3_build_adds']:7d} {sig_bms:7.3f} "
            f"{row['s3_query_adds']:6d} {sig_q_ms:7.4f} {K:2d} "
            f"{sig_tot_ms:8.3f} {saved:7.1f}x | "
            f"{row['sym_entries']:6d} {sym_bms:7.3f} | "
            f"{q24_ms:7.4f} {row['split_entries']:8d}"
        )

    # Representation size table
    print("\n[6] Representation sizes measured (Python heap bytes, identity-dedup)")
    print("-" * 78)
    print(
        f"{'fix':5s} {'B':>2s} | {'DP ent':>7s} {'DP bytes':>9s} | "
        f"{'S3 ent':>6s} {'S3 bytes':>9s} {'b/ent':>5s} | "
        f"{'Sym ent':>7s} {'Sym bytes':>9s} | {'Sorted bytes':>12s} | "
        f"{'maxS3c':>6s}"
    )
    for r in bench_rows:
        print(
            f"{r['name']:5s} {r['B']:2d} | {r['dp_entries']:7d} "
            f"{r['dp_bytes']:9d} | {r['s3_total_entries']:6d} "
            f"{r['sig_bytes']:9d} "
            f"{r['sig_bytes'] / max(1, r['s3_total_entries']):5.0f} | "
            f"{r['sym_total_entries']:7d} {r['sym_bytes']:9d} | "
            f"{r['sorted_bytes']:12d} | {r['s3_max_count']:6d}"
        )
    print()
    print("[6b] Per-fragment operation and size breakdown")
    print("-" * 78)
    print(
        f"{'fix':5s} {'B':>2s} | {'S1/S2/S3 ent':>14s} | "
        f"{'Sym badd':>8s} {'qadd':>5s} {'bytes':>7s} | "
        f"{'24 S2/S4 ent':>14s} {'badd':>6s} {'qadd':>5s} {'bytes':>7s}"
    )
    for r in bench_rows:
        print(
            f"{r['name']:5s} {r['B']:2d} | "
            f"{r['s1_entries']:2d}/{r['s2_entries']:3d}/{r['s3_entries']:4d}      | "
            f"{r['sym_build_adds']:8d} {r['sym_query_adds']:5d} "
            f"{r['sym_bytes']:7d} | "
            f"{r['split_s2_entries']:5d}/{r['split_s4_entries']:5d}     "
            f"{r['split_build_adds']:6d} {r['split_query_adds']:5d} "
            f"{r['split_bytes']:7d}"
        )

    # Sorted merge and batching/query sweep
    print("\n[7] Sorted-merge convolution-free queries and multi-query sharing")
    print("-" * 78)
    for f in fixture_data:
        if f["name"] not in ("T101", "T211", "T1009", "T16", "T20", "T24a"):
            continue
        name = f["name"]
        B = f["B"]
        p = f["p"]
        a = f["a"]
        F = f["F"]
        sig = f["sig"]
        sorted_c = f["sorted_c"]
        K = max(1, B)
        targets = make_targets(F, p, a, K, seed=2026)
        v_hash, tq_hash = timed_queries(sig, targets, repeats=5)
        v_sort, tq_sort = timed_queries(sorted_c, targets, repeats=3)
        t_hash = tq_hash * K
        t_sort = tq_sort * K
        ok = (v_hash == v_sort)
        # time DP K queries for comparison
        _, tq_dp = timed_queries(f["dp"], targets, repeats=3)
        t_dp_q = tq_dp * K
        print(
            f"{name:5s} B={B:2d} K={K:2d} equal={ok} "
            f"hash_queries={t_hash*1000:8.3f}ms "
            f"sorted_merge_queries={t_sort*1000:8.3f}ms "
            f"({t_sort/max(t_hash,1e-12):5.2f}x) "
            f"DP_build={f['dp_time']*1000:8.3f}ms "
            f"DP_queries={t_dp_q*1000:7.4f}ms "
            f"S3_build={f['sig_time']*1000:8.3f}ms"
        )

    # ----------------------------------------------------------------- scaling
    print("\n[8] Synthetic scaling family S_B: p ~ B^6, E: y^2=x^3+x+b")
    print("-" * 78)
    print("DP measured up to B=18 (p~3.4e7); Sigma3 MITM measured up to B=42.")
    print("Total cost = build + K queries with K=B (relation collection size).")
    print()
    synth_targets = [6, 8, 10, 12, 14, 16, 18, 22, 26, 30, 36, 42]
    scaling = []
    for tb in synth_targets:
        name, p, a, b, X, B, F = make_scaling_fixture(tb)
        # Sigma3 build + K=B query timing
        sig, sig_b = timed_construct(Sigma3Counter, F, p, a, repeats=2)
        K = B
        targets = make_targets(F, p, a, K, seed=3000 + tb)
        vals, sig_q = timed_queries(sig, targets, repeats=2)
        sig_total = sig_b + K * sig_q
        # NegSym build/query timing
        nsym, nsym_b = timed_construct(NegSymSigma3Counter, F, p, a, repeats=2)
        vals2, nsym_q = timed_queries(nsym, targets, repeats=2)
        nsym_ok = all(nsym.count(R) == sig.count(R) for R in targets[:5])
        # Split24 (only B<=18 to keep runtime modest)
        if B <= 18:
            sp24, sp24_b = timed_construct(Split24Counter, F, p, a, repeats=2)
            vals3, sp24_q = timed_queries(sp24, targets, repeats=2)
            sp24_ok = all(sp24.count(R) == sig.count(R) for R in targets[:5])
            sp24_entries = sp24.entries
            sp24_badds = sp24.build_adds
        else:
            sp24_b = sp24_q = None
            sp24_ok = None
            sp24_entries = sp24_badds = None
        # DP for B<=18
        if B <= 18:
            dp, dp_b = timed_construct(SumsetNetworkOracle, F, p, a, repeats=2, m=6)
            # verify counts on sample
            dp_ok = all(sig.count(R) == dp.count(R) for R in targets[:5])
            _, dp_q = timed_queries(dp, targets, repeats=2)
            dp_total = dp_b + K * dp_q
            dp_entries = dp.memory_entries()
            dp_adds = dp.ops
        else:
            dp_b = dp_q = dp_total = None
            dp_entries = dp_adds = None
            dp_ok = None
        row = {
            "target": tb, "name": name, "p": p, "B": B, "X": X,
            "dp_entries": dp_entries, "dp_adds": dp_adds,
            "dp_build_ms": None if dp_b is None else dp_b * 1000,
            "dp_total_ms": None if dp_total is None else dp_total * 1000,
            "dp_ok": dp_ok,
            "s3_entries": len(sig.s3), "s3_total_entries": sig.entries,
            "s3_build_adds": sig.build_adds,
            "s3_build_updates": sig.build_updates,
            "s3_build_ms": sig_b * 1000,
            "s3_query_adds": sig.query_cost6()["adds"],
            "s3_query_ms": sig_q * 1000,
            "s3_total_ms": sig_total * 1000,
            "s3_total_adds": sig.build_adds + K * sig.query_cost6()["adds"],
            "sym_entries": len(nsym.s3), "sym_total_entries": nsym.entries,
            "sym_build_adds": nsym.build_adds,
            "sym_build_ms": nsym_b * 1000,
            "sym_query_ms": nsym_q * 1000,
            "sym_total_ms": (nsym_b + K * nsym_q) * 1000,
            "sym_ok": nsym_ok,
            "split_entries": sp24_entries, "split_build_adds": sp24_badds,
            "split_build_ms": None if sp24_b is None else sp24_b * 1000,
            "split_query_ms": None if sp24_q is None else sp24_q * 1000,
            "split_ok": sp24_ok,
            "K": K,
        }
        scaling.append(row)
        if dp_b is None:
            dps = f"{'-':>9s} {'-':>8s} {'-':>8s}"
        else:
            dps = (f"{row['dp_adds']:9d} {row['dp_build_ms']:8.2f} "
                   f"{row['dp_total_ms']:8.2f}")
        sps = f"{row['split_build_ms']:8.2f}" if sp24_b is not None else f"{'-':>8s}"
        print(
            f"{name:4s} p={p:10d} B={B:2d} | DP adds={dps} | "
            f"S3 ent={len(sig.s3):6d} badd={sig.build_adds:6d} "
            f"bms={draw_ms(sig_b):8.2f} qms={draw_ms(sig_q):7.3f} "
            f"totms={draw_ms(sig_total):9.2f} | "
            f"Sym bms={draw_ms(nsym_b):8.2f} totms={draw_ms(nsym_b+K*nsym_q):9.2f} | "
            f"24bms={sps} ok={dp_ok if dp_ok is not None else nsym_ok}"
        )

    # scaling fits
    print("\n[9] Log-log scaling fits (all synthetic S_B points; operations & wall time)")
    print("-" * 78)

    def fit_report(label, rows, xkey, ykey, yscale=1.0):
        pts = [(r[xkey], r[ykey]) for r in rows if r[ykey] is not None]
        if len(pts) < 2:
            print(f"{label:34s}: insufficient points")
            return None
        xs = [x for x, y in pts]
        ys = [max(y, 1e-12) * yscale for x, y in pts]
        slope, intercept, r2 = loglog_fit(xs, ys)
        print(f"{label:34s}: exponent={slope:6.3f}  R^2={r2:6.4f} "
              f"(n={len(pts)})")
        return slope

    dp_rows = [r for r in scaling if r["dp_adds"] is not None and r["dp_build_ms"] is not None]
    all_rows = scaling
    fit_report("DP build adds vs p", dp_rows, "p", "dp_adds")
    fit_report("DP build time vs p", dp_rows, "p", "dp_build_ms")
    fit_report("DP build adds vs B", dp_rows, "B", "dp_adds")
    fit_report("Sigma3 build adds vs p", all_rows, "p", "s3_build_adds")
    fit_report("Sigma3 build time vs p", all_rows, "p", "s3_build_ms")
    fit_report("Sigma3 query adds vs p", all_rows, "p", "s3_query_adds")
    fit_report("Sigma3 query time vs p", all_rows, "p", "s3_query_ms")
    fit_report("Sigma3 total adds (K=B) vs p", all_rows, "p", "s3_total_adds")
    fit_report("Sigma3 total time (K=B) vs p", all_rows, "p", "s3_total_ms")
    fit_report("Sigma3 build adds vs B", all_rows, "B", "s3_build_adds")
    fit_report("Sigma3 total adds vs B", all_rows, "B", "s3_total_adds")
    fit_report("NegSym build adds vs p", all_rows, "p", "sym_build_adds")
    fit_report("NegSym build time vs p", all_rows, "p", "sym_build_ms")
    fit_report("NegSym total time (K=B) vs p", all_rows, "p", "sym_total_ms")
    split_rows = [r for r in scaling if r["split_build_ms"] is not None]
    fit_report("Split24 build time vs p", split_rows, "p", "split_build_ms")
    fit_report("Split24 query time vs p", split_rows, "p", "split_query_ms")
    large_rows = [r for r in scaling if r["B"] >= 22]
    print()
    print("Finite-size check: same fits restricted to larger B (B >= 22):")
    fit_report("Sigma3 build adds vs p (B>=22)", large_rows, "p", "s3_build_adds")
    fit_report("Sigma3 query adds vs p (B>=22)", large_rows, "p", "s3_query_adds")
    fit_report("Sigma3 total adds vs p (B>=22)", large_rows, "p", "s3_total_adds")
    fit_report("NegSym build adds vs p (B>=22)", large_rows, "p", "sym_build_adds")
    print("Analytic leading exponents (exact operation counts):")
    print("  Sigma3 build = B(B+1)/2 + C(B+2,3) ~ B^3/6 -> 3*(1/6)=0.500")
    print("  Sigma3 query = |S3| ~ B^3/6             -> 3*(1/6)=0.500")
    print("  Sigma3 total (K=B) ~ B^4/6             -> 4*(1/6)=0.667")
    print("  Sigma3 build/query have B^2 lower-order terms, so finite-B")
    print("  fitted slopes sit slightly below 0.5/0.667; they approach the")
    print("  analytic values from below as B grows.")

    # compare fitted exponents to rho p^1/2
    print()
    print("Reference exponents: |F|~p^(1/6); Pollard rho p^(1/2);")
    print("analytic Sigma3: build |S3|~B^3/6 ~ p^(1/2), query ~p^(1/2),")
    print("total with K=B queries ~B^4/6 ~ p^(2/3) = rho^(4/3);")
    print("DP build ~ B^6/120 ~ p^(1) (finite-size collisions lower the")
    print("toy fit below 1.0).  NegSym halves build/entries only (constant).")

    # Batch sharing sweep: build once vs query count, crossover with DP
    print("\n[10] Query-sharing sweep: cost of K queries after one build")
    print("-" * 78)
    for f in fixture_data:
        if f["name"] not in ("T16", "T20", "T24a"):
            continue
        name = f["name"]
        B = f["B"]
        p = f["p"]
        a = f["a"]
        F = f["F"]
        sig = f["sig"]
        Kmax = max(B, 8)
        targets = make_targets(F, p, a, Kmax, seed=555)
        _, t_q = timed_queries(sig, targets, repeats=5)
        _, dp_q = timed_queries(f["dp"], targets, repeats=3)
        # total time for K = 1, B, DP build/query
        s3_build = f["sig_time"]
        dp_build = f["dp_time"]
        print(
            f"{name:5s} B={B:2d} S3_build={s3_build*1000:7.3f}ms "
            f"S3_query={t_q*1000:7.4f}ms DP_build={dp_build*1000:7.3f}ms "
            f"DP_query={dp_q*1000:8.6f}ms | "
            f"S3_build+1q={((s3_build+t_q)*1000):7.3f}ms "
            f"S3_build+Bq={((s3_build+B*t_q)*1000):7.3f}ms "
            f"DP_build+Bq={((dp_build+B*dp_q)*1000):7.3f}ms "
            f"B={B}"
        )

    # Summary ratios on fixture points
    print("\n[11] Concrete measured reduction summary (fixtures, K=B queries)")
    print("-" * 78)
    for r in bench_rows:
        if r["s3_total_ms"] > 0:
            red = r["dp_build_ms"] / r["s3_total_ms"]
        else:
            red = float("inf")
        print(
            f"{r['name']:5s} p={r['p']:8d} B={r['B']:2d} "
            f"DP_build={r['dp_build_ms']:8.3f}ms "
            f"S3_total(K={r['K']})={r['s3_total_ms']:8.3f}ms "
            f"wall_speedup={red:8.1f}x "
            f"DP_adds={r['dp_adds']:8d} "
            f"S3_build_adds={r['s3_build_adds']:6d} "
            f"S3_query_adds={r['s3_query_adds']:6d} "
            f"total_adds={r['s3_build_adds']+r['K']*r['s3_query_adds']:8d} "
            f"adds_ratio={r['dp_adds']/max(1, r['s3_build_adds']+r['K']*r['s3_query_adds']):6.1f}x"
        )

    print("\nDone.  Scope reminder: these are exact evaluators of the toy")
    print("bounded-sum counting problem, not the galactic counting engine and")
    print("not a practical ECDLP algorithm.")


def draw_ms(seconds):
    return seconds * 1000.0


if __name__ == "__main__":
    main()
