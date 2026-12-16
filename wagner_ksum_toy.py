#!/usr/bin/env python3
"""
wagner_ksum_toy.py -- tiny exact checks for Wagner / Schroeppel-Shamir /
dissection vs MITM on bounded k-sum over a factor base F.

No existing file is modified.  Output: wagner_ksum_toy_output.txt

Model
-----
G = Z/pZ (p prime, p >= B^m), F a random B-subset of G, targets in G.
A decomposition is x_1 + ... + x_k = T (mod p), all x_i in F (ordered lists;
ordered tuples below; unordered/multiset changes only constant factors).

Implemented exact algorithms
----------------------------
* MITM4 / MITM6: balanced meet-in-the-middle.
* SS4: Schroeppel-Shamir 4-list search over prime Z/pZ.  Residues are viewed
  as integers in [0,p); a modular solution is an integer solution for one of
  the lifts T + l*p.  Two lazy priority-queue pair-sum streams (memory O(B))
  are advanced with two pointers.  Exact, no heuristic hash assumption.
* Dissection6: 3+3 prefix-bucket dissection.  Fix low t bits of the first
  3-sum (= s) and the complementary low t bits of the second 3-sum; triples
  in a bucket are enumerated on the fly from input prefix buckets, then the
  two buckets (size ~B^3/2^t) are matched exactly.  Memory is O(B^2), not B^3.
  Lifts T + l*p and Q=2^t buckets cost constant factors, reported explicitly.
* Wagner4-XOR (auxiliary positive control in a 2-group): Wagner's 4-tree on
  four random lists of length L=2^t in (Z/2)^n, at dense n=3t (threshold
  L=N^(1/3)) and at critical density n=4t (L=N^(1/4)); compared with MITM.

Run: python wagner_ksum_toy.py  (takes a few seconds)
"""
import itertools
import heapq
import math
import random
import time
from collections import defaultdict, Counter

SEED = 20261215


def is_prime(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


def next_prime(n):
    x = n if n % 2 else n + 1
    while not is_prime(x):
        x += 2
    return x


# ---------------------------------------------------------------------------
# Prime-group MITM and Schroeppel-Shamir for 4 lists
# ---------------------------------------------------------------------------
def build_pair_table(F, p):
    """Ordered pair-sum table for F x F; returns dict sum -> witness."""
    tab = {}
    ops = 0
    for a in F:
        for b in F:
            s = (a + b) % p
            ops += 1
            if s not in tab:
                tab[s] = (a, b)
    return tab, ops


def mitm4_query(F, p, T, pair_tab):
    ops = 0
    for c in F:
        for d in F:
            ops += 1
            need = (T - c - d) % p
            if need in pair_tab:
                a, b = pair_tab[need]
                return (a, b, c, d), ops
    return None, ops


class PairStream:
    """Sorted stream of all ordered sums F[i]+F[j] (integers), lazy heap.

    min_heap=True yields ascending sums; otherwise descending sums.
    Memory: O(B) heap entries.  Each pop/push counts as one stream operation.
    """
    def __init__(self, F, min_heap=True):
        self.F = F
        self.B = len(F)
        self.min_heap = min_heap
        self.heap = []
        self.ops = 0
        if min_heap:
            for i, a in enumerate(F):
                self.heap.append((a + F[0], i, 0))
            heapq.heapify(self.heap)
        else:
            for i, a in enumerate(F):
                self.heap.append((-(a + F[self.B - 1]), i, self.B - 1))
            heapq.heapify(self.heap)

    def pop(self):
        if not self.heap:
            return None
        if self.min_heap:
            s, i, j = heapq.heappop(self.heap)
            self.ops += 1
            if j + 1 < self.B:
                heapq.heappush(self.heap, (self.F[i] + self.F[j + 1], i, j + 1))
                self.ops += 1
            return s, i, j
        else:
            negs, i, j = heapq.heappop(self.heap)
            self.ops += 1
            if j - 1 >= 0:
                heapq.heappush(self.heap, (-(self.F[i] + self.F[j - 1]), i, j - 1))
                self.ops += 1
            return -negs, i, j


def possible_lifts(F, k, p, T):
    lo, hi = k * min(F), k * max(F)
    lmin = max(0, (lo - T + p - 1) // p)
    lmax = min(k - 1, (hi - T) // p)
    return range(lmin, lmax + 1) if lmin <= lmax else range(0)


def ss4_query(F, p, T):
    """Exact SS4 query.  Returns (witness or None, ops, max_heap_entries)."""
    total_ops = 0
    max_heap = 0
    for ell in possible_lifts(F, 4, p, T):
        C = T + ell * p
        hi_stream = PairStream(F, min_heap=True)   # ascending
        lo_stream = PairStream(F, min_heap=False)  # descending
        a = hi_stream.pop()
        b = lo_stream.pop()
        while a is not None and b is not None:
            total_ops += 1
            s = a[0] + b[0]
            if s == C:
                ops = total_ops + hi_stream.ops + lo_stream.ops
                max_heap = max(max_heap, len(hi_stream.heap), len(lo_stream.heap))
                return (F[a[1]], F[a[2]], F[b[1]], F[b[2]]), ops, max_heap
            if s < C:
                a = hi_stream.pop()
            else:
                b = lo_stream.pop()
            max_heap = max(max_heap, len(hi_stream.heap), len(lo_stream.heap))
        total_ops += hi_stream.ops + lo_stream.ops
        max_heap = max(max_heap, len(hi_stream.heap), len(lo_stream.heap))
    return None, total_ops, max_heap


# ---------------------------------------------------------------------------
# Prime-group MITM and prefix-bucket dissection for 6 lists
# ---------------------------------------------------------------------------
def build_triple_table(F, p):
    tab = {}
    ops = 0
    for a in F:
        for b in F:
            ab = a + b
            for c in F:
                s = (ab + c) % p
                ops += 1
                if s not in tab:
                    tab[s] = (a, b, c)
    return tab, ops


def mitm6_query(F, p, T, triple_tab):
    ops = 0
    for d in F:
        for e in F:
            de = d + e
            for f in F:
                ops += 1
                need = (T - de - f) % p
                if need in triple_tab:
                    a, b, c = triple_tab[need]
                    return (a, b, c, d, e, f), ops
    return None, ops


def dissection6_query(F, p, T, Q):
    """3+3 low-t-bit prefix bucket dissection, exact over integer lifts.

    Q = 2^t.  For each lift C=T+ell*p and each prefix s:
      A_s = ordered triples (x1,x2,x3) with (x1+x2+x3) mod Q = s
      B_s = ordered triples (x4,x5,x6) with (x4+x5+x6) mod Q = (C-s) mod Q
    Match exact integer sums a+b=C.  Triples are generated on the fly from
    F bucketed by low t bits; only one bucket side is stored at a time.
    """
    mask = Q - 1
    by_low = defaultdict(list)
    for x in F:
        by_low[x & mask].append(x)

    pair_lows = []
    for a in F:
        for b in F:
            pair_lows.append((a, b, (a + b) & mask))

    ops_pairs = 0
    ops_triples = 0
    ops_lookup = 0
    lifts_used = 0
    max_stored = 0

    for ell in possible_lifts(F, 6, p, T):
        C = T + ell * p
        lifts_used += 1
        for s in range(Q):
            qB = (C - s) & mask
            # Build B bucket: (x4,x5,x6) with low bits qB.
            Bset = {}
            for d, e, pl in pair_lows:
                ops_pairs += 1
                req = (qB - pl) & mask
                for f in by_low.get(req, ()):  # usually ~B/Q elements
                    sb = d + e + f
                    ops_triples += 1
                    if sb not in Bset:
                        Bset[sb] = (d, e, f)
            if len(Bset) > max_stored:
                max_stored = len(Bset)

            # Enumerate A bucket: (x1,x2,x3) with low bits s; look up C-a.
            for a, b, pl in pair_lows:
                ops_pairs += 1
                req = (s - pl) & mask
                for c in by_low.get(req, ()):
                    sa = a + b + c
                    ops_triples += 1
                    need = C - sa
                    ops_lookup += 1
                    if need in Bset:
                        d, e, f = Bset[need]
                        return (a, b, c, d, e, f), (ops_pairs, ops_triples, ops_lookup,
                                                    lifts_used, max_stored)
    return None, (ops_pairs, ops_triples, ops_lookup, lifts_used, max_stored)


# ---------------------------------------------------------------------------
# Wagner 4-tree in a 2-group (XOR), auxiliary positive control
# ---------------------------------------------------------------------------
def xor_mitm4(lists):
    """Balanced MITM for 4-XOR zero; returns (witness or None, ops, mem)."""
    L1, L2, L3, L4 = lists
    tab = {}
    ops = 0
    for i, a in enumerate(L1):
        for j, b in enumerate(L2):
            ops += 1
            s = a ^ b
            if s not in tab:
                tab[s] = (i, j)
    mem = len(tab)
    for k, c in enumerate(L3):
        for l, d in enumerate(L4):
            ops += 1
            s = c ^ d
            if s in tab:
                i, j = tab[s]
                return (i, j, k, l), ops, mem
    return None, ops, mem


def wagner4_xor_once(lists, w, alpha=0):
    """One run of Wagner's 4-tree matching low w bits (=alpha) in each pair.

    alpha=0 is the basic tree; randomising alpha gives independent runs.
    Returns (witness or None, ops, max_pair_list_size).
    ops counts generated pairs in level 1 (both sides, including bucket
    collisions actually combined) plus full-sum comparisons in level 2.
    """
    L1, L2, L3, L4 = lists
    mask = (1 << w) - 1
    ops = 0
    max_list = 0

    def merge_pairs(A, B):
        nonlocal ops, max_list
        buckets = defaultdict(list)
        for j, b in enumerate(B):
            buckets[b & mask].append((j, b))
        out = {}
        for i, a in enumerate(A):
            want = (a & mask) ^ alpha
            for j, b in buckets.get(want, ()):
                ops += 1
                s = a ^ b
                if s not in out:
                    out[s] = (i, j)
        return out

    A12 = merge_pairs(L1, L2)
    A34 = merge_pairs(L3, L4)
    max_list = max(max_list, len(A12), len(A34))
    if len(A12) > len(A34):
        A12, A34 = A34, A12
        swapped = True
    else:
        swapped = False
    for s, (i, j) in A12.items():
        ops += 1
        if s in A34:
            k, l = A34[s]
            if not swapped:
                return (i, j, k, l), ops, max_list
            else:
                return (k, l, i, j), ops, max_list
    return None, ops, max_list


def wagner4_xor_repeat(lists, w, max_repeats, rng):
    """Repeat Wagner with independent random low-bit offsets alpha."""
    total_ops = 0
    for _ in range(max_repeats):
        alpha = rng.randrange(1 << w)
        wit, ops, _ = wagner4_xor_once(lists, w, alpha)
        total_ops += ops
        if wit is not None:
            return wit, total_ops
    return None, total_ops


# ---------------------------------------------------------------------------
# Experiment drivers
# ---------------------------------------------------------------------------
def run_prime_m4(rng):
    print("\n=== Part A: m=4, prime group p ~ B^4, F random B-subset ===")
    print("B      p     seeds queries | MITM4 build avgQ totalOps mem | "
          "SS4 avgPairOps totalOps maxHeap | verified reach/unreach")
    rows = []
    for B in (4, 6, 8, 10):
        p = next_prime(B ** 4)
        seeds = 6
        n_reach = 10
        n_unreach = 10
        tot = Counter()
        ok_algo = 0
        tot_q = 0
        reach_cnt = unreach_cnt = 0
        for sd in range(seeds):
            F = sorted(rng.sample(range(p), B))
            # Ground truth: all ordered 4-tuples.
            reach = set()
            for a in F:
                for b in F:
                    ab = a + b
                    for c in F:
                        abc = ab + c
                        for d in F:
                            reach.add((abc + d) % p)
            reach_targets = rng.sample(sorted(reach), min(n_reach, len(reach)))
            unreach_targets = []
            while len(unreach_targets) < n_unreach:
                t = rng.randrange(p)
                if t not in reach:
                    unreach_targets.append(t)
            targets = [(t, True) for t in reach_targets] + [(t, False) for t in unreach_targets]

            pair_tab, build_ops = build_pair_table(F, p)
            tot["mitm_build"] += build_ops
            tot["mitm_mem"] = max(tot["mitm_mem"], len(pair_tab))
            for T, is_reach in targets:
                tot_q += 1
                w1, q1 = mitm4_query(F, p, T, pair_tab)
                w2, q2, heap = ss4_query(F, p, T)
                tot["mitm_q"] += q1
                tot["ss_q"] += q2
                tot["ss_heap"] = max(tot["ss_heap"], heap)
                if is_reach:
                    reach_cnt += 1
                    if w1 is not None and w2 is not None:
                        ok_algo += 1
                else:
                    unreach_cnt += 1
                    if w1 is None and w2 is None:
                        ok_algo += 1
                for w, q in ((w1, q1), (w2, q2)):
                    if w is not None and sum(w) % p != T:
                        raise AssertionError("invalid witness")
        # Correctness: every target must be decided correctly by both algorithms.
        correct = (ok_algo == tot_q)
        avg_mitm_q = tot["mitm_q"] / tot_q
        total_mitm = tot["mitm_build"] + tot["mitm_q"]
        avg_ss_q = tot["ss_q"] / tot_q
        total_ss = tot["ss_q"]
        print(f"{B:<4} {p:<6} {seeds:<5} {tot_q:<7} | "
              f"{tot['mitm_build']:<10} {avg_mitm_q:<6.1f} {total_mitm:<8} {tot['mitm_mem']:<5} | "
              f"{avg_ss_q:<11.1f} {total_ss:<8} {tot['ss_heap']:<7} | "
              f"{correct} {reach_cnt}/{unreach_cnt}")
        rows.append((B, p, total_mitm, total_ss, tot["mitm_mem"], tot["ss_heap"], correct))
    return rows


def run_prime_m6(rng):
    print("\n=== Part B: m=6, prime group p ~ B^6, F random B-subset ===")
    print("B      p      Q seeds queries | MITM6 build avgQ totalOps mem | "
          "Dissection6 avgPairOps avgTripleOps avgLookups lifts totalOps stored | verified reach/unreach")
    rows = []
    for B in (4, 5, 6, 8):
        p = next_prime(B ** 6)
        Q = 1 << (B - 1).bit_length()  # power of two ~ B (4->4,5->8,6->8,8->8)
        seeds = 4 if B >= 6 else 6
        n_reach = 6
        n_unreach = 6
        tot = Counter()
        ok = 0
        tot_q = 0
        reach_cnt = unreach_cnt = 0
        for sd in range(seeds):
            F = sorted(rng.sample(range(p), B))
            # Ground truth from all ordered triples (B^3 x B^3 = B^6).
            triples = []
            for a in F:
                for b in F:
                    ab = a + b
                    for c in F:
                        triples.append((ab + c) % p)
            reach = set()
            for x in triples:
                for y in triples:
                    reach.add((x + y) % p)
            reach_targets = rng.sample(sorted(reach), min(n_reach, len(reach)))
            unreach_targets = []
            while len(unreach_targets) < n_unreach:
                t = rng.randrange(p)
                if t not in reach:
                    unreach_targets.append(t)
            targets = [(t, True) for t in reach_targets] + [(t, False) for t in unreach_targets]

            triple_tab, build_ops = build_triple_table(F, p)
            tot["mitm_build"] += build_ops
            tot["mitm_mem"] = max(tot["mitm_mem"], len(triple_tab))
            for T, is_reach in targets:
                tot_q += 1
                w1, q1 = mitm6_query(F, p, T, triple_tab)
                w2, stats = dissection6_query(F, p, T, Q)
                tot["mitm_q"] += q1
                tot["dis_pairs"] += stats[0]
                tot["dis_triples"] += stats[1]
                tot["dis_lookup"] += stats[2]
                tot["dis_lifts"] += stats[3]
                tot["dis_stored"] = max(tot["dis_stored"], stats[4])
                if is_reach:
                    reach_cnt += 1
                    if w1 is not None and w2 is not None:
                        ok += 1
                else:
                    unreach_cnt += 1
                    if w1 is None and w2 is None:
                        ok += 1
                for w in (w1, w2):
                    if w is not None and sum(w) % p != T:
                        raise AssertionError("invalid witness")
        correct = (ok == tot_q)
        avg_mitm_q = tot["mitm_q"] / tot_q
        total_mitm = tot["mitm_build"] + tot["mitm_q"]
        avg_pairs = tot["dis_pairs"] / tot_q
        avg_triples = tot["dis_triples"] / tot_q
        avg_lookup = tot["dis_lookup"] / tot_q
        avg_lifts = tot["dis_lifts"] / tot_q
        total_dis = tot["dis_pairs"] + tot["dis_triples"] + tot["dis_lookup"]
        print(f"{B:<4} {p:<6} {Q:<2} {seeds:<5} {tot_q:<7} | "
              f"{tot['mitm_build']:<10} {avg_mitm_q:<6.1f} {total_mitm:<8} {tot['mitm_mem']:<5} | "
              f"{avg_pairs:<12.1f} {avg_triples:<13.1f} {avg_lookup:<10.1f} {avg_lifts:<5.1f} "
              f"{total_dis:<8} {tot['dis_stored']:<6} | {correct} {reach_cnt}/{unreach_cnt}")
        rows.append((B, p, Q, total_mitm, total_dis, tot["mitm_mem"], tot["dis_stored"], correct))
    return rows


def run_wagner_control(rng):
    print("\n=== Part C: Wagner 4-XOR 2-group control vs MITM ===")
    print("n=3t is the dense Wagner threshold (L=N^(1/3)); n=4t is critical density (L=N^(1/4)).")
    print("t  nbits trials | exists | MITM success avgOps mem | "
          "Wagner-1 success avgOps maxList | Wagner-repeat<=L success avgOps")
    L = 8  # t=3
    t = 3
    trials = 200
    for nbits in (3 * t, 4 * t):
        exists = 0
        mitm_succ = 0
        w1_succ = 0
        wr_succ = 0
        mitm_ops = []
        w1_ops = []
        wr_ops = []
        max_list = 0
        for _ in range(trials):
            lists = [rng.sample(range(1 << nbits), L) for _ in range(4)]
            # Check existence by brute force (L^4 = 4096).
            has = False
            for a in lists[0]:
                for b in lists[1]:
                    ab = a ^ b
                    for c in lists[2]:
                        abc = ab ^ c
                        for d in lists[3]:
                            if (abc ^ d) == 0:
                                has = True
                                break
                        if has:
                            break
                    if has:
                        break
                if has:
                    break
            exists += int(has)
            wm, om, mm = xor_mitm4(lists)
            mitm_ops.append(om)
            if wm is not None:
                mitm_succ += 1
            w1, o1, ml = wagner4_xor_once(lists, t)
            w1_ops.append(o1)
            max_list = max(max_list, ml)
            if w1 is not None:
                w1_succ += 1
            wr, orr = wagner4_xor_repeat(lists, t, L, rng)
            wr_ops.append(orr)
            if wr is not None:
                wr_succ += 1
            for w in (wm, w1, wr):
                if w is not None:
                    i, j, k, l = w
                    if (lists[0][i] ^ lists[1][j] ^ lists[2][k] ^ lists[3][l]) != 0:
                        raise AssertionError("invalid XOR witness")
        print(f"{t}  {nbits:<5} {trials:<6} | {exists:<6} | "
              f"{mitm_succ:<12} {sum(mitm_ops)/trials:<6.1f} {L*L:<4} | "
              f"{w1_succ:<12} {sum(w1_ops)/trials:<6.1f} {max_list:<7} | "
              f"{wr_succ:<22} {sum(wr_ops)/trials:<6.1f}")


def main():
    t0 = time.time()
    rng = random.Random(SEED)
    print("wagner_ksum_toy.py -- exact tiny tests")
    print(f"seed={SEED}; ordered tuples; p = next prime >= B^m")
    run_prime_m4(rng)
    run_prime_m6(rng)
    run_wagner_control(rng)
    print(f"\nTotal elapsed: {time.time() - t0:.2f} s")


if __name__ == "__main__":
    main()
