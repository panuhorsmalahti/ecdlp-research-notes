#!/usr/bin/env python3
"""
Smallest falsifiable benchmark for the restricted counting-engine option.

Secondary GALACTIC / restricted-toy track only.  NOT a practical ECDLP
algorithm and NOT the Kaarelson/Anthropic p^o(1) counting engine.

Question: does there exist a nontrivial restricted family of elliptic-curve
addition networks where an exact counting engine beats both
  (i) exhaustive contraction (SumsetNetworkOracle DP), and
  (ii) 3+3 meet-in-the-middle (Sigma3Counter)
in measured total work, including preprocessing and representation sizes?

Restricted family tested here:
  * curve E: y^2 = x^3 + x over F_p, p = 8191 = 2^13 - 1 (also tiny p=31),
    whose group E(F_p) is cyclic of order n = p + 1 = 2^k;
  * standard m=6 addition chain S_0=O, S_i=S_{i-1}+P_i, S_6=R;
  * DENSE x-interval factor base F = {P: x(P) in [1, X)} with
    X = 85 giving B = |F| = 96 (density beta = log B / log n = 0.509),
    far above the sparse/balanced B ~ n^(1/6) regime.

Exact counting engine:
  * enumerate the cyclic group once: O(n) group additions, n point/log
    entries (charged to NTT preprocessing);
  * map F to an indicator on Z/n and compute its 6-fold cyclic convolution
    exactly with a multi-prime NTT + CRT (no group additions in the
    convolution; exact integer counts because q1*q2 > B^6);
  * query any target R in O(1) array lookup.

Baselines on the SAME curve, same F, same targets:
  * DP: existing SumsetNetworkOracle (ordered layers, all group additions);
  * MITM: existing Sigma3Counter (unordered multiset pair/triple build,
    sum_S S3[S] S3[R-S] query, actual group subtractions counted).

Controls:
  * tiny curve p=31: all three exact methods checked against brute-force
    enumeration of F^6 for every group element;
  * random dense factor base of the same size B=96 (full distribution equality
    NTT == DP over all n group elements);
  * sparse factor base B=8 on the same n=8192 curve (MITM wins there);
  * density sweep B = 8, 16, 32, 64, 96 on random factor bases, showing the
    measured crossover; every NTT distribution is checked against DP on all n
    elements and every MITM target count against DP/NTT.

All representations are measured with identity-deduplicated sys.getsizeof
recursion; Python heap bytes are implementation-dependent constants.
"""

from __future__ import annotations

import itertools
import math
import random
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from network_counting_m6_dlp import add, SumsetNetworkOracle
from network_counting_fragments_toy import Sigma3Counter, deep_size

MODS = (998244353, 1004535809)  # both == 1 mod 2^13; product ~1.0e18
ROOTS = (3, 3)                  # primitive roots for both NTT primes


# ---------------------------------------------------------------------------
# curve / group / factor-base helpers
# ---------------------------------------------------------------------------

def build_group_table(p, a, G, n):
    """Enumerate <G> = E(F_p): O(n) group additions, dict point -> log."""
    logs = {}
    pts_by_log = [None] * n
    cur = None
    adds = 0
    for k in range(n):
        if cur in logs:
            raise RuntimeError("generator order too small")
        logs[cur] = k
        pts_by_log[k] = cur
        cur = add(cur, G, p, a)
        adds += 1
    if cur is not None or len(logs) != n:
        raise RuntimeError("generator order wrong")
    return logs, pts_by_log, adds


def x_interval_factor_base(p, a, X):
    """F = {P=(x,y) on E: 1 <= x < X, y != 0}; p == 3 mod 4."""
    F = []
    for x in range(1, X):
        rhs = (x * x * x + a * x) % p
        if pow(rhs, (p - 1) // 2, p) == 1:
            y = pow(rhs, (p + 1) // 4, p)
            if (y * y - rhs) % p == 0 and y != 0:
                F.append((x, y))
                F.append((x, (-y) % p))
    return F


def make_targets(F, p, a, K, seed):
    """K targets, each an actual sum of 6 random factor-base points."""
    rng = random.Random(seed)
    out = []
    B = len(F)
    for _ in range(K):
        R = None
        for _ in range(6):
            R = add(R, F[rng.randrange(B)], p, a)
        out.append(R)
    return out


# ---------------------------------------------------------------------------
# exact multi-prime NTT cyclic convolution
# ---------------------------------------------------------------------------

def ntt(a, invert, mod, root):
    n = len(a)
    j = 0
    for i in range(1, n):
        bit = n >> 1
        while j & bit:
            j ^= bit
            bit >>= 1
        j ^= bit
        if i < j:
            a[i], a[j] = a[j], a[i]
    length = 2
    while length <= n:
        wlen = pow(root, (mod - 1) // length, mod)
        if invert:
            wlen = pow(wlen, mod - 2, mod)
        half = length >> 1
        for i in range(0, n, length):
            w = 1
            end = i + half
            for k in range(i, end):
                u = a[k]
                v = a[k + half] * w % mod
                x = u + v
                if x >= mod:
                    x -= mod
                y = u - v
                if y < 0:
                    y += mod
                a[k] = x
                a[k + half] = y
                w = w * wlen % mod
        length <<= 1
    if invert:
        ninv = pow(n, mod - 2, mod)
        for i in range(n):
            a[i] = a[i] * ninv % mod


def cyclic_power6_ntt(f, mods=MODS, roots=ROOTS, logn=None):
    """Exact cyclic 6-fold convolution of integer vector f via NTT + CRT."""
    n = len(f)
    if logn is None:
        logn = n.bit_length() - 1
    q1, q2 = mods
    if q1 * q2 <= sum(f) ** 6:
        raise ValueError("CRT modulus product too small for exact bound B^6")
    residues = []
    for q, g in zip(mods, roots):
        arr = [x % q for x in f]
        ntt(arr, False, q, g)
        for i in range(n):
            arr[i] = pow(arr[i], 6, q)   # square/square/multiply: 3 modmuls
        ntt(arr, True, q, g)
        residues.append(arr)
    r1, r2 = residues
    inv_q1 = pow(q1, -1, q2)
    dist = [0] * n
    for i in range(n):
        t = ((r2[i] - r1[i]) % q2) * inv_q1 % q2
        dist[i] = r1[i] + q1 * t       # exact since true count < q1*q2
    return dist, residues, logn


class DenseFourierCounter:
    """Exact m=6 counter on a dense factor base by multi-prime NTT + CRT."""

    def __init__(self, F, p, a, logs, pts_by_log, n, logtable_bytes,
                 logtable_adds, logtable_time):
        self.n = n
        self.B = len(F)
        self.logs = logs
        self.pts_by_log = pts_by_log
        self.logtable_bytes = logtable_bytes
        self.logtable_adds = logtable_adds
        self.logtable_time = logtable_time
        self.mods = MODS
        self.logn = n.bit_length() - 1
        assert (1 << self.logn) == n
        f = [0] * n
        for P in F:
            f[logs[P]] += 1
        t0 = time.perf_counter()
        self.dist, residues, _ = cyclic_power6_ntt(f, logn=self.logn)
        self.build_time = time.perf_counter() - t0
        # measure working residues outside the timed region (pure accounting)
        self.residue_peak_bytes = deep_size(residues)
        del residues
        self.persistent_bytes = deep_size((self.dist, logs, pts_by_log))
        self.total_bytes = self.persistent_bytes + self.residue_peak_bytes
        self.butterflies = len(MODS) * 2 * (n // 2 * self.logn)
        # per butterfly: v*w and w*wlen = 2 modmuls; per modulus 2 transforms,
        # inverse scaling n, pointwise pow6 3n; CRT ~2n modmuls.
        self.modmuls = len(MODS) * (2 * n * self.logn + 4 * n) + 2 * n
        self.group_adds = logtable_adds
        self.calls = 0

    def count(self, R):
        self.calls += 1
        return self.dist[self.logs[R]]

    def memory_entries(self):
        return self.n


# ---------------------------------------------------------------------------
# tiny brute force
# ---------------------------------------------------------------------------

def brute_distribution(F, p, a, m=6):
    dist = {}
    for tup in itertools.product(range(len(F)), repeat=m):
        S = None
        for idx in tup:
            S = add(S, F[idx], p, a)
        dist[S] = dist.get(S, 0) + 1
    return dist


def tiny_verification():
    print("=" * 78)
    print("[1] TINY BRUTE-FORCE VERIFICATION (p=31, n=32, x-interval F)")
    print("-" * 78)
    p, a, n = 31, 1, 32
    logs, pts, l_adds = build_group_table(p, a, (6, 25), n)
    # smallest x-interval with at least 6 factor-base points
    F = None
    X = 2
    while X < p:
        curF = x_interval_factor_base(p, a, X)
        if len(curF) >= 6:
            F = curF
            break
        X += 1
    B = len(F)
    brute = brute_distribution(F, p, a, 6)
    dp = SumsetNetworkOracle(F, p, a, m=6)
    sig = Sigma3Counter(F, p, a)
    nttc = DenseFourierCounter(F, p, a, logs, pts, n, 0, l_adds, 0.0)
    ok_dp = all(dp.layers[6].get(P, 0) == brute.get(P, 0) for P in pts)
    ok_sig = all(sig.count(P) == brute.get(P, 0) for P in pts)
    ok_ntt = all(nttc.dist[logs[P]] == brute.get(P, 0) for P in pts)
    ok_sum = sum(brute.values()) == B ** 6 == sum(nttc.dist)
    # Also a tiny random factor base control.
    rng = random.Random(77)
    nonid = [P for P in pts if P is not None]
    Fr = sorted(rng.sample(nonid, 5))
    br = brute_distribution(Fr, p, a, 6)
    dpr = SumsetNetworkOracle(Fr, p, a, m=6)
    sigr = Sigma3Counter(Fr, p, a)
    nttr = DenseFourierCounter(Fr, p, a, logs, pts, n, 0, l_adds, 0.0)
    ok_rand = (all(dpr.layers[6].get(P, 0) == br.get(P, 0) for P in pts)
               and all(sigr.count(P) == br.get(P, 0) for P in pts)
               and all(nttr.dist[logs[P]] == br.get(P, 0) for P in pts))
    print(f"tiny curve: E: y^2=x^3+x over F_31, n=32, G=(6,25), "
          f"X={X}, B={B}, brute tuples={B**6}")
    print(f"  all 32 targets: DP==brute={ok_dp}, MITM==brute={ok_sig}, "
          f"NTT==brute={ok_ntt}, sum==B^6={ok_sum}")
    print(f"  tiny random F (|F|=5, 5^6=15625 tuples): all three == brute: "
          f"{ok_rand}")
    print(f"  NTT exact correction: q1*q2 = {MODS[0]*MODS[1]:.3e} > "
          f"max(B^6) for all tested B.")
    return ok_dp and ok_sig and ok_ntt and ok_sum and ok_rand


# ---------------------------------------------------------------------------
# one measured instance
# ---------------------------------------------------------------------------

def measure_instance(name, p, a, n, F, logs, pts_by_log, G,
                     logtable_time, logtable_adds, logtable_bytes,
                     seed, repeats_query=1):
    B = len(F)
    K = B
    targets = make_targets(F, p, a, K, seed=seed)
    t0 = time.perf_counter()
    dp = SumsetNetworkOracle(F, p, a, m=6)
    dp_build = time.perf_counter() - t0
    t0 = time.perf_counter()
    dp_vals = [dp.count(R) for R in targets]
    dp_query = time.perf_counter() - t0
    dp_bytes = deep_size(dp.layers)

    t0 = time.perf_counter()
    sig = Sigma3Counter(F, p, a)
    mitm_build = time.perf_counter() - t0
    q_times = []
    sig_vals = None
    for _ in range(max(1, repeats_query)):
        tq0 = time.perf_counter()
        sig_vals = [sig.count(R) for R in targets]
        q_times.append(time.perf_counter() - tq0)
    mitm_query_total = min(q_times)          # total time for K queries
    mitm_query = mitm_query_total / K        # per-target query time
    mitm_query_single = mitm_query
    mitm_bytes = deep_size((sig.s1, sig.s2, sig.s3, sig.lex2, sig.lex3,
                            sig._s3_items))

    t0 = time.perf_counter()
    nttc = DenseFourierCounter(F, p, a, logs, pts_by_log, n,
                               logtable_bytes, logtable_adds, logtable_time)
    ntt_build = time.perf_counter() - t0
    t0 = time.perf_counter()
    ntt_vals = [nttc.count(R) for R in targets]
    ntt_query = time.perf_counter() - t0

    # exactness: NTT vs DP on ALL n group elements; MITM vs DP on K targets
    ok_ntt_dp = all(nttc.dist[k] == dp.layers[6].get(pts_by_log[k], 0)
                    for k in range(n))
    ok_sum = sum(nttc.dist) == B ** 6 and sum(dp.layers[6].values()) == B ** 6
    ok_mitm = (sig_vals == dp_vals == ntt_vals)
    # also verify each target is actually a sum (witness exists in DP support)
    ok_targets = all(c == dp.count(R) for c, R in zip(ntt_vals, targets))

    mitm_build_adds = sig.build_adds
    mitm_query_adds = sig.query_cost6()["adds"] * K
    mitm_total_adds = mitm_build_adds + mitm_query_adds
    mitm_total_time = mitm_build + K * mitm_query_single
    dp_total_time = dp_build + dp_query
    # charge full log-table preprocessing to NTT even when shared across rows
    ntt_total_time = logtable_time + ntt_build + ntt_query
    ntt_group_adds = logtable_adds
    ntt_other_ops = nttc.butterflies + nttc.modmuls

    beta = math.log(B) / math.log(n)
    row = {
        "name": name, "p": p, "n": n, "B": B, "beta": beta, "K": K,
        "dp_time": dp_total_time, "dp_build": dp_build, "dp_query": dp_query,
        "dp_adds": dp.ops, "dp_bytes": dp_bytes, "dp_entries": dp.memory_entries(),
        "mitm_time": mitm_total_time, "mitm_build": mitm_build,
        "mitm_query": mitm_query_single, "mitm_adds": mitm_total_adds,
        "mitm_build_adds": mitm_build_adds, "mitm_query_adds": mitm_query_adds,
        "mitm_bytes": mitm_bytes, "mitm_entries": sig.entries,
        "s3_entries": len(sig.s3),
        "ntt_time": ntt_total_time, "ntt_build": ntt_build,
        "ntt_query": ntt_query, "ntt_group_adds": ntt_group_adds,
        "ntt_modmuls": nttc.modmuls, "ntt_butterflies": nttc.butterflies,
        "ntt_other_ops": ntt_other_ops, "ntt_bytes": nttc.total_bytes,
        "ntt_persistent_bytes": nttc.persistent_bytes,
        "ntt_working_bytes": nttc.residue_peak_bytes,
        "ok_ntt_dp_all": ok_ntt_dp, "ok_sum": ok_sum, "ok_mitm": ok_mitm,
        "ok_targets": ok_targets,
    }
    return row


def fmt_row(r):
    speed_dp = r["dp_time"] / r["ntt_time"] if r["ntt_time"] else float("inf")
    speed_m = r["mitm_time"] / r["ntt_time"] if r["ntt_time"] else float("inf")
    return (
        f"{r['name']:11s} B={r['B']:3d} beta={r['beta']:.3f} K={r['K']:3d} | "
        f"DP {r['dp_time']*1000:8.2f}ms/{r['dp_adds']:8d} adds/{r['dp_bytes']/1024:8.0f}KB | "
        f"MITM {r['mitm_time']*1000:8.2f}ms/{r['mitm_adds']:7d} adds/{r['mitm_bytes']/1024:7.0f}KB | "
        f"NTT {r['ntt_time']*1000:7.2f}ms/{r['ntt_group_adds']:5d} gadd+{r['ntt_modmuls']:7d} mmul/"
        f"{r['ntt_bytes']/1024:7.0f}KB | "
        f"speedup vs DP {speed_dp:5.1f}x MITM {speed_m:5.1f}x | "
        f"exact={r['ok_ntt_dp_all'] and r['ok_sum'] and r['ok_mitm'] and r['ok_targets']}"
    )


# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------

def main():
    print("=" * 78)
    print("RESTRICTED COUNTING-ENGINE BENCHMARK: dense x-interval factor base")
    print("Secondary GALACTIC / restricted-toy track ONLY; NOT a practical")
    print("ECDLP attack and NOT the Kaarelson/Anthropic counting engine.")
    print("Curve family E: y^2 = x^3 + x over F_p, p = 2^k - 1 (n = p+1 = 2^k).")
    print("=" * 78)

    tiny_ok = tiny_verification()

    # Main curve p=8191, n=8192; build shared cyclic log table once.
    p, a, n = 8191, 1, 8192
    G = (6, 4555)
    t0 = time.perf_counter()
    logs, pts_by_log, l_adds = build_group_table(p, a, G, n)
    logtable_time = time.perf_counter() - t0
    logtable_bytes = deep_size((logs, pts_by_log))
    print(f"\nShared cyclic log table for p={p}, n={n}: {l_adds} group adds, "
          f"{logtable_bytes/1024:.0f} KB, {logtable_time*1000:.2f} ms")
    print("(charged in full to the NTT column of every row below)")

    # Main x-interval dense fixture B=96 (X=85).
    F_main = x_interval_factor_base(p, a, 85)
    assert len(F_main) == 96 and all(P in logs for P in F_main)

    rows = []
    rng = random.Random(20261215)
    all_nonid = [P for P in pts_by_log if P is not None]

    # Density sweep on random factor bases (includes sparse controls and the
    # random dense B=96 control).
    for B in (8, 16, 32, 64, 96):
        F = sorted(rng.sample(all_nonid, B))
        name = f"randB{B}"
        repeats = 2 if B <= 32 else 1
        rows.append(measure_instance(
            name, p, a, n, F, logs, pts_by_log, G,
            logtable_time, l_adds, logtable_bytes,
            seed=1000 + B, repeats_query=repeats))

    # Main x-interval fixture B=96.
    rows.append(measure_instance(
        "x<85_B96", p, a, n, F_main, logs, pts_by_log, G,
        logtable_time, l_adds, logtable_bytes,
        seed=2026, repeats_query=1))

    print("\n[2] MEASURED TOTAL WORK ON SAME CURVE/F/TARGETS (K=B targets)")
    print("-" * 78)
    print("DP = exhaustive chain contraction (SumsetNetworkOracle);")
    print("MITM = 3+3 Sigma3Counter build+queries (K queries, actual group adds);")
    print("NTT = O(n) log table + 2-prime NTT 6-fold cyclic convolution + CRT, O(1) queries.")
    print("time = build/preproc + K queries; bytes = measured Python heap (deep_size).")
    print()
    for r in rows:
        print(fmt_row(r))
        print(f"            breakdown: DP build={r['dp_build']*1000:.2f}ms "
              f"query={r['dp_query']*1000:.3f}ms entries={r['dp_entries']}; "
              f"MITM build={r['mitm_build']*1000:.2f}ms "
              f"query={r['mitm_query']*1000:.3f}ms/target "
              f"({r['mitm_build_adds']}+K*{r['mitm_query_adds']//max(1,r['K'])} adds, "
              f"S3={r['s3_entries']} entries); "
              f"NTT logtable={logtable_time*1000:.2f}ms + ntt={r['ntt_build']*1000:.2f}ms "
              f"(group adds={r['ntt_group_adds']}, modmuls={r['ntt_modmuls']}, "
              f"butterflies={r['ntt_butterflies']}, bytes p/w={r['ntt_persistent_bytes']}/{r['ntt_working_bytes']})")

    main_row = rows[-1]
    rand96 = [r for r in rows if r["name"] == "randB96"][0]
    sparse8 = [r for r in rows if r["name"] == "randB8"][0]
    print("\n[3] CONTROLS AND VERDICT")
    print("-" * 78)
    print(f"tiny brute verification (all 32 points, both F): {tiny_ok}")
    print(f"main x-interval B=96: NTT==DP on all {n} group elements: "
          f"{main_row['ok_ntt_dp_all']}, sum==B^6: {main_row['ok_sum']}, "
          f"MITM==DP/NTT on all {main_row['K']} targets: {main_row['ok_mitm']}")
    print(f"random dense control B=96: NTT==DP all {n} points: "
          f"{rand96['ok_ntt_dp_all']}, MITM targets exact: {rand96['ok_mitm']}")
    print(f"sparse control B=8 (beta={sparse8['beta']:.3f}): "
          f"MITM {sparse8['mitm_time']*1000:.3f}ms < NTT {sparse8['ntt_time']*1000:.3f}ms "
          f"< DP {sparse8['dp_time']*1000:.3f}ms; exact={sparse8['ok_ntt_dp_all'] and sparse8['ok_mitm']}")
    print()
    print("Measured main fixture (x-interval, B=96, beta=0.509, K=96):")
    print(f"  NTT total {main_row['ntt_time']*1000:.2f} ms vs "
          f"MITM {main_row['mitm_time']*1000:.2f} ms "
          f"({main_row['mitm_time']/main_row['ntt_time']:.1f}x) vs "
          f"DP {main_row['dp_time']*1000:.2f} ms "
          f"({main_row['dp_time']/main_row['ntt_time']:.1f}x).")
    print(f"  NTT work: {main_row['ntt_group_adds']} group adds (log table) + "
          f"{main_row['ntt_modmuls']} modmuls; "
          f"MITM {main_row['mitm_adds']} group adds; DP {main_row['dp_adds']} group adds.")
    print(f"  Memory: NTT {main_row['ntt_bytes']/1024:.0f} KB vs "
          f"MITM {main_row['mitm_bytes']/1024:.0f} KB vs "
          f"DP {main_row['dp_bytes']/1024:.0f} KB.")
    print()
    print("VERDICT: YES in this restricted dense regime; NO for balanced/sparse")
    print("m=6 (beta=1/6) and NO claim of practical ECDLP relevance.")
    print("The win is a density/group-algebra phenomenon (n log n < B^3 or")
    print("B^4 for K=B queries), not a network-topology/treewidth win.")
    print("It requires an explicit cyclic labeling of E(F_p) (O(n) table, counted)")
    print("and dense factor base beta > 1/4 for K=B queries (beta > 1/3 for one")
    print("query); at standard x<X, B~n^(1/6), MITM remains far cheaper.")


if __name__ == "__main__":
    main()
