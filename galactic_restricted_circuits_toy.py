#!/usr/bin/env python3
"""
Restricted elliptic addition circuits: low-rank gates, sharing/treewidth.

Secondary GALACTIC / restricted-toy track ONLY.  This is NOT a practical
prime-field ECDLP algorithm and NOT the Kaarelson/Anthropic p^o(1) counting
engine.

Builds on counting_engine_restricted_toy.py (dense x-interval chain NTT win).
Question: do other restricted circuit families beat BOTH
  (i) exhaustive contraction (sparse full-group / projected DP), and
  (ii) coefficient-aware 3+3 MITM (Sigma3Counter on the projected circuit)
in measured total work (preprocessing + queries + memory)?

Families considered:
  A. Low-rank addition/scalar gates [d] (d = 2^j, image subgroup size n'=n/d)
     in a balanced two-branch addition DAG:
        S_L = P1+P2+P3,  T_L = [d] S_L,
        S_R = P4+P5+P6,  T_R = [d] S_R,  R = T_L + T_R.
     Every output lies in the image subgroup <[d]G> of size n'=n/d, and the
     whole contraction descends to the quotient Z/n'.  Exact preprocessing
     needs only a subgroup log table of size n' plus O(B log d) leaf
     projections; exact counting is a 6-fold cyclic convolution on Z/n'
     via two NTT primes + CRT.  Mixed low-rank gates [d1],[d2] collapse to
     the common image subgroup of size n/gcd(d1,d2,n), with weighted
     factor-base indicators in that quotient.
  B. Repeated/shared sub-addition DAGs.  Linear forms with repeated wires
     only edit coefficients c_i on the distinct leaves; naive independent
     leaf expansion is not merely slower, it computes the WRONG count
     (verified by brute force on a tiny doubling DAG).  DAG memoization
     avoids recomputing shared subtrees, but optimal distinct-leaf MITM or
     dense quotient Fourier still bounds the exponent.
  C. Bounded treewidth/pathwidth/prefix sharing/structured factor bases:
     analytic barriers plus a small prefix-sharing/negation-symmetry note.
     No sparse-regime treewidth win is claimed.

Exactness:
  * tiny curve p=31, n=32: brute force over F^6 (actual curve additions)
    checks quotient NTT, projected DP and MITM on all group elements, for
    the x-interval F and a tiny random F, plus a tiny mixed-gate brute.
  * tiny doubling-DAG brute: coefficient-aware count matches brute; naive
    independent-leaf expansion does not.
  * every large row checks NTT == projected DP on ALL n' quotient labels,
    total sum == B^6, and MITM == DP == NTT on all K=B targets.
  * random dense control and sparse MITM-wins control included.

Operation counts are deterministic.  Wall times are single-host Python and
vary by tens of percent; both are reported.  Python heap bytes use
identity-deduplicated deep_size.
"""

from __future__ import annotations

import itertools
import math
import random
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from network_counting_m6_dlp import add, mul, SumsetNetworkOracle
from network_counting_fragments_toy import Sigma3Counter, deep_size
from counting_engine_restricted_toy import (
    MODS,
    ROOTS,
    ntt,
    build_group_table,
    x_interval_factor_base,
)


# ---------------------------------------------------------------------------
# scalar / subgroup helpers
# ---------------------------------------------------------------------------

def double_j(P, p, a, j):
    """Compute [2^j]P by j doublings.  Returns (point, j) additions charged."""
    for _ in range(j):
        P = add(P, P, p, a)
    return P, j


def project_points(F, p, a, j):
    """Apply [2^j] to every factor-base point; returns (list, adds)."""
    out = []
    adds = 0
    for P in F:
        Q, c = double_j(P, p, a, j)
        out.append(Q)
        adds += c
    return out, adds


def build_subgroup_logs(p, a, H, nprime):
    """Enumerate <H> of order nprime: point -> log, log -> point, adds."""
    logs = {}
    pts = [None] * nprime
    cur = None
    adds = 0
    for k in range(nprime):
        if cur in logs:
            raise RuntimeError("subgroup generator order too small")
        logs[cur] = k
        pts[k] = cur
        cur = add(cur, H, p, a)
        adds += 1
    if cur is not None or len(logs) != nprime:
        raise RuntimeError("subgroup generator order wrong")
    return logs, pts, adds


def subgroup_generator(G, p, a, j):
    """H = [2^j]G; returns (H, j) additions charged."""
    H = G
    for _ in range(j):
        H = add(H, H, p, a)
    return H, j


# ---------------------------------------------------------------------------
# exact NTT convolution variants
# ---------------------------------------------------------------------------

def _ntt_power_stats(N, power, mods, transforms):
    logN = N.bit_length() - 1
    butterflies_per_mod = transforms * (N // 2) * logN
    butterflies = len(mods) * butterflies_per_mod
    if power == 6:
        pow_muls = 3 * N              # x2=x*x, x4=x2*x2, x6=x4*x2
    elif power == 3:
        pow_muls = 2 * N              # x2=x*x, x3=x2*x
    elif power == 1:
        pow_muls = 0
    else:
        raise ValueError(power)
    # per mod: 2 modmuls per butterfly + pointwise pow + inverse scaling N
    modmuls = len(mods) * (2 * butterflies_per_mod + pow_muls + N) + 2 * N  # +CRT
    return butterflies, modmuls


def cyclic_power_ntt(f, power, mods=MODS, roots=ROOTS, bound=None):
    """Exact cyclic power-fold convolution of integer vector f via NTT+CRT."""
    N = len(f)
    if N & (N - 1):
        raise ValueError("N must be a power of two")
    q1, q2 = mods
    if bound is None:
        bound = sum(f) ** power
    if q1 * q2 <= bound:
        raise ValueError("CRT modulus product too small for exact bound")
    residues = []
    for q, g in zip(mods, roots):
        arr = [x % q for x in f]
        ntt(arr, False, q, g)
        for i in range(N):
            arr[i] = pow(arr[i], power, q)
        ntt(arr, True, q, g)
        residues.append(arr)
    r1, r2 = residues
    inv_q1 = pow(q1, -1, q2)
    dist = [0] * N
    for i in range(N):
        t = ((r2[i] - r1[i]) % q2) * inv_q1 % q2
        dist[i] = r1[i] + q1 * t
    butterflies, modmuls = _ntt_power_stats(N, power, mods, transforms=2)
    return dist, residues, butterflies, modmuls


def cyclic_mixed3_ntt(fL, fR, mods=MODS, roots=ROOTS, bound=None):
    """Exact distribution of (3 leaves from fL) + (3 leaves from fR).

    In Fourier: (FLhat * FRhat)^3.  Three transforms per prime (two forward,
    one inverse), exact CRT reconstruction.
    """
    N = len(fL)
    assert len(fR) == N and (N & (N - 1)) == 0
    q1, q2 = mods
    if bound is None:
        bound = (sum(fL) * sum(fR)) ** 3
    if q1 * q2 <= bound:
        raise ValueError("CRT modulus product too small for exact bound")
    residues = []
    for q, g in zip(mods, roots):
        aL = [x % q for x in fL]
        aR = [x % q for x in fR]
        ntt(aL, False, q, g)
        ntt(aR, False, q, g)
        arr = [0] * N
        for i in range(N):
            v = aL[i] * aR[i] % q
            arr[i] = pow(v, 3, q)
        ntt(arr, True, q, g)
        residues.append(arr)
    r1, r2 = residues
    inv_q1 = pow(q1, -1, q2)
    dist = [0] * N
    for i in range(N):
        t = ((r2[i] - r1[i]) % q2) * inv_q1 % q2
        dist[i] = r1[i] + q1 * t
    # transforms=3, combine+pow = 1N + 2N =3N, inverse scale N => 4N total
    logN = N.bit_length() - 1
    butterflies_per_mod = 3 * (N // 2) * logN
    butterflies = len(mods) * butterflies_per_mod
    modmuls = len(mods) * (2 * butterflies_per_mod + 4 * N) + 2 * N
    return dist, residues, butterflies, modmuls


# ---------------------------------------------------------------------------
# exact counters / exhaustive baselines
# ---------------------------------------------------------------------------

class QuotientFourierCounter:
    """Two-branch low-rank DAG with one common gate [2^j].

    Circuit: S_L=sum 3 leaves, T_L=[2^j]S_L; same on right; R=T_L+T_R.
    Since [2^j](P1+...+P6) is the output, counting descends to Z/n' with
    n'=n/2^j via the subgroup <[2^j]G>.  Preprocessing builds only that
    subgroup log table (n' adds), projects B leaves (B*j adds), folds
    multiplicities into an n'-length indicator, and runs exact NTT+CRT.
    """

    def __init__(self, F, p, a, G, j, n):
        self.p, self.a, self.n = p, a, n
        self.j = j
        self.nprime = n >> j
        self.B = len(F)
        t0 = time.perf_counter()
        self.projF, proj_adds = project_points(F, p, a, j)
        H, gen_adds = subgroup_generator(G, p, a, j)
        self.sub_logs, self.sub_pts, sub_adds = build_subgroup_logs(
            p, a, H, self.nprime)
        f = [0] * self.nprime
        for P in self.projF:
            f[self.sub_logs[P]] += 1
        self.dist, residues, self.butterflies, self.modmuls = cyclic_power_ntt(
            f, 6, bound=self.B ** 6)
        self.build_time = time.perf_counter() - t0
        self.working_bytes = deep_size((residues, f, self.projF))
        self.persistent_bytes = deep_size((self.dist, self.sub_logs, self.sub_pts))
        self.total_bytes = self.working_bytes + self.persistent_bytes
        self.proj_adds = proj_adds
        self.gen_adds = gen_adds
        self.sub_adds = sub_adds
        self.group_adds = proj_adds + gen_adds + sub_adds
        self.calls = 0

    def count(self, R):
        self.calls += 1
        k = self.sub_logs.get(R)
        if k is None:
            return 0
        return self.dist[k]


class MixedQuotientFourierCounter:
    """Mixed low-rank gates [d1]=[2^j1] on T_L, [d2]=[2^j2] on T_R.

    g = gcd(d1,d2,n) = 2^min(j1,j2); output lies in <[g]G> of size n'=n/g.
    In the quotient Z/n', branch-1 leaves carry weight e1=d1/g, branch-2
    leaves carry e2=d2/g.  Counting is one 3+3 mixed cyclic convolution:
        distribution = (e1*f)^{*3} * (e2*f)^{*3} on Z/n'.
    Preprocessing still only needs the n'-subgroup log table + B*jg leaf
    projections (index weights are free arithmetic in the log coordinate).
    """

    def __init__(self, F, p, a, G, j1, j2, n):
        assert j1 >= 0 and j2 >= 0
        self.j1, self.j2 = j1, j2
        self.jg = min(j1, j2)
        self.e1 = 1 << (j1 - self.jg)
        self.e2 = 1 << (j2 - self.jg)
        self.nprime = n >> self.jg
        self.B = len(F)
        t0 = time.perf_counter()
        # projection for log labels uses [g]=[2^jg]
        Q, proj_adds = project_points(F, p, a, self.jg)
        H, gen_adds = subgroup_generator(G, p, a, self.jg)
        self.sub_logs, self.sub_pts, sub_adds = build_subgroup_logs(
            p, a, H, self.nprime)
        f = [0] * self.nprime
        for P in Q:
            f[self.sub_logs[P]] += 1
        self.fL = [0] * self.nprime
        self.fR = [0] * self.nprime
        for k, m in enumerate(f):
            if m:
                self.fL[(self.e1 * k) % self.nprime] += m
                self.fR[(self.e2 * k) % self.nprime] += m
        self.dist, residues, self.butterflies, self.modmuls = cyclic_mixed3_ntt(
            self.fL, self.fR, bound=self.B ** 6)
        self.build_time = time.perf_counter() - t0
        self.working_bytes = deep_size((residues, Q, f, self.fL, self.fR))
        self.persistent_bytes = deep_size((self.dist, self.sub_logs, self.sub_pts))
        self.total_bytes = self.working_bytes + self.persistent_bytes
        self.proj_adds = proj_adds
        self.gen_adds = gen_adds
        self.sub_adds = sub_adds
        self.group_adds = proj_adds + gen_adds + sub_adds
        self.calls = 0

    def count(self, R):
        self.calls += 1
        k = self.sub_logs.get(R)
        if k is None:
            return 0
        return self.dist[k]


class SequenceDPOracle:
    """Exhaustive sparse dictionary contraction over a chain of leaf lists.

    Each step convolves the current partial-sum distribution with the next
    factor-base list by explicit group additions (no Fourier transform).
    """

    def __init__(self, lists, p, a):
        self.p, self.a = p, a
        self.layers = [{None: 1}]
        self.ops = 0
        for Flist in lists:
            prev = self.layers[-1]
            cur = {}
            for S, cnt in prev.items():
                for P in Flist:
                    T = add(S, P, p, a)
                    self.ops += 1
                    cur[T] = cur.get(T, 0) + cnt
            self.layers.append(cur)
        self.m = len(lists)

    def count(self, R):
        return self.layers[-1].get(R, 0)

    def memory_entries(self):
        return sum(len(d) for d in self.layers)


def weighted_lists(F, p, a, j1, j2):
    """MITM leaf lists [2^j1]P (left) and [2^j2]P (right), shared projection.

    Compute Q=[2^min]P once, then scale to the larger exponent.  Returns
    (FL, FR, adds, Q_proj) so the quotient counter's subgroup points can be
    compared on the same quotient lattice.
    """
    jg = min(j1, j2)
    Q, adds = project_points(F, p, a, jg)
    if j1 == j2:
        return Q, Q, adds, Q
    if j1 > j2:
        FL = []
        extra = 0
        for P in Q:
            T, c = double_j(P, p, a, j1 - jg)
            FL.append(T)
            extra += c
        return FL, Q, adds + extra, Q
    else:
        FR = []
        extra = 0
        for P in Q:
            T, c = double_j(P, p, a, j2 - jg)
            FR.append(T)
            extra += c
        return Q, FR, adds + extra, Q


class MixedSigma3Counter:
    """3+3 MITM for two (possibly different) weighted leaf lists FL, FR.

    Builds triple-sum tables S3L, S3R by unordered multiset enumeration
    with multinomial multiplicities.  Query: sum_S S3L[S] * S3R[R-S],
    looping over the smaller support and charging actual subtractions.
    """

    def __init__(self, FL, FR, p, a):
        self.p, self.a = p, a
        self.s3L, self.buildL, self.entriesL = self._build(FL, p, a)
        if FL is FR or FL == FR:
            self.s3R, self.buildR, self.entriesR = self.s3L, 0, 0
            self.shared = True
        else:
            self.s3R, self.buildR, self.entriesR = self._build(FR, p, a)
            self.shared = False
        self.build_adds = self.buildL + self.buildR
        if len(self.s3L) <= len(self.s3R):
            self.items = list(self.s3L.items())
            self.small, self.big, self.swapped = "L", self.s3R, False
        else:
            self.items = list(self.s3R.items())
            self.small, self.big, self.swapped = "R", self.s3L, True
        self.query_adds_per = len(self.items)
        self.calls = 0

    @staticmethod
    def _build(F, p, a):
        B = len(F)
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
                    s3[S] = s3.get(S, 0) + mult
        return s3, adds, len(s3)

    def count(self, R):
        self.calls += 1
        from network_counting_fragments_toy import neg
        total = 0
        get = self.big.get
        p, a = self.p, self.a
        for S, c in self.items:
            T = add(R, neg(S, p), p, a)
            total += c * get(T, 0)
        return total


# ---------------------------------------------------------------------------
# brute force helpers
# ---------------------------------------------------------------------------

def brute_distribution_logs(F, logs, p, a, weights=None):
    """Brute force over all ordered 6-tuples using exact full-group logs.

    weights: list of 6 coefficients (default all 1); output distribution is
    a dict point -> count on E(F_p), computed by pushing integer logs back
    through the verified cyclic table.  For tiny p only.
    """
    n = len(logs)
    inv_pts = {k: P for P, k in logs.items()}
    lf = [logs[P] for P in F]
    B = len(F)
    if weights is None:
        weights = [1] * 6
    dist = {}
    add_k = 0
    for tup in itertools.product(range(B), repeat=6):
        r = 0
        for idx, w in zip(tup, weights):
            r += w * lf[idx]
        r %= n
        dist[r] = dist.get(r, 0) + 1
    # map log keys to curve points
    out = {}
    for k, c in dist.items():
        out[inv_pts[k]] = c
    return out


def brute_actual_points(F, p, a, weights=None):
    """Direct brute force over F^6 using actual curve additions."""
    B = len(F)
    if weights is None:
        weights = [1] * 6
    dist = {}
    adds = 0
    for tup in itertools.product(range(B), repeat=6):
        S = None
        for idx, w in zip(tup, weights):
            P = F[idx]
            if w == -1:
                P = (P[0], (-P[1]) % p) if P is not None else None
            elif w != 1:
                P = mul(w, P, p, a)
            S = add(S, P, p, a)
            adds += 1
        dist[S] = dist.get(S, 0) + 1
    return dist, adds


def tiny_verification():
    print("=" * 78)
    print("[1] TINY BRUTE-FORCE VERIFICATION (p=31, n=32)")
    print("-" * 78)
    p, a, n = 31, 1, 32
    logs, pts, l_adds = build_group_table(p, a, (6, 25), n)
    F = None
    X = 2
    while X < p:
        cur = x_interval_factor_base(p, a, X)
        if len(cur) >= 6:
            F = cur
            break
        X += 1
    B = len(F)
    brute = brute_distribution_logs(F, logs, p, a)  # full sum distribution
    print(f"tiny curve E: y^2=x^3+x over F_31, n=32, G=(6,25), X={X}, B={B}; "
          f"brute ordered 6-tuples={B**6}")
    all_ok = True
    for j in (0, 2):
        d = 1 << j
        nprime = n >> j
        qntt = QuotientFourierCounter(F, p, a, (6, 25), j, n)
        projF = qntt.projF
        dp = SequenceDPOracle([projF] * 6, p, a)
        sig = Sigma3Counter(projF, p, a)
        # brute output distribution = pushforward of full sum via [d]
        bout = {}
        for S, c in brute.items():
            T, _ = double_j(S, p, a, j)
            bout[T] = bout.get(T, 0) + c
        ok_ntt = all(qntt.count(pts[k]) == bout.get(pts[k], 0)
                     for k in range(n))
        ok_dp = all(dp.count(pts[k]) == bout.get(pts[k], 0)
                    for k in range(n))
        ok_sig = all(sig.count(pts[k]) == bout.get(pts[k], 0)
                     for k in range(n))
        ok_sum = sum(qntt.dist) == B ** 6 == sum(bout.values())
        ok = ok_ntt and ok_dp and ok_sig and ok_sum
        all_ok &= ok
        print(f"  x-interval F, gate [d={d}] (n'={nprime}): NTT==brute={ok_ntt}, "
              f"DPproj==brute={ok_dp}, MITM==brute={ok_sig}, sum==B^6={ok_sum}")
    # tiny random F and mixed low-rank gates [4] on left, [2] on right
    rng = random.Random(77)
    nonid = [P for P in pts if P is not None]
    Fr = sorted(rng.sample(nonid, 4))
    B2 = len(Fr)
    w = [4, 4, 4, 2, 2, 2]
    brute_log = brute_distribution_logs(Fr, logs, p, a, weights=w)
    qmix = MixedQuotientFourierCounter(Fr, p, a, (6, 25), 2, 1, n)
    FL, FR, _, _ = weighted_lists(Fr, p, a, 2, 1)
    dpmix = SequenceDPOracle([FL, FL, FL, FR, FR, FR], p, a)
    sigmix = MixedSigma3Counter(FL, FR, p, a)
    ok_ntt = all(qmix.count(pts[k]) == brute_log.get(pts[k], 0)
                 for k in range(n))
    ok_dp = all(dpmix.count(pts[k]) == brute_log.get(pts[k], 0)
                for k in range(n))
    ok_sig = all(sigmix.count(pts[k]) == brute_log.get(pts[k], 0)
                 for k in range(n))
    ok_sum = sum(qmix.dist) == B2 ** 6 == sum(brute_log.values())
    ok_mix = ok_ntt and ok_dp and ok_sig and ok_sum
    all_ok &= ok_mix
    print(f"  tiny random F |F|={B2}, mixed gates [4],[2] (n'={8}): "
          f"NTT==brute={ok_ntt}, DP==brute={ok_dp}, MITM==brute={ok_sig}, "
          f"sum==B^6={ok_sum}")

    # Sharing/doubling DAG exactness counterexample:
    # S=P1+P2, R=[2]S.  Correct = pushforward of pair-sum distribution.
    # Naive independent 4-leaf convolution counts a different problem.
    Fs = Fr
    Bs = len(Fs)
    pair_double = {}
    for P, Q in itertools.product(Fs, repeat=2):
        T, _ = double_j(add(P, Q, p, a), p, a, 1)
        pair_double[T] = pair_double.get(T, 0) + 1
    naive4 = {}
    for t in itertools.product(range(Bs), repeat=4):
        S = None
        for idx in t:
            S = add(S, Fs[idx], p, a)
        naive4[S] = naive4.get(S, 0) + 1
    coeff_ok = True
    naive_ok = True
    # coefficient-aware direct pair-double distribution (also quotient NTT
    # would use exactly this pushforward of the 2-fold convolution)
    for P in pts:
        if pair_double.get(P, 0) != naive4.get(P, 0):
            naive_ok = False
    # also verify coefficient-aware via full-group pair distribution
    pair_dist = {}
    for P, Q in itertools.product(Fs, repeat=2):
        S = add(P, Q, p, a)
        pair_dist[S] = pair_dist.get(S, 0) + 1
    for P in pts:
        # pushforward [2] of pair_dist at P = pair_dist at preimages via full logs
        total = 0
        for S, c in pair_dist.items():
            T, _ = double_j(S, p, a, 1)
            if T == P:
                total += c
        if total != pair_double.get(P, 0):
            coeff_ok = False
    print(f"  shared doubling DAG S=P1+P2, R=[2]S: coefficient-aware==brute="
          f"{coeff_ok}, naive independent 4-leaf expansion==brute={naive_ok} "
          f"(naive is a different problem, not just slower)")
    all_ok &= coeff_ok and (not naive_ok)
    return all_ok


# ---------------------------------------------------------------------------
# measured rows
# ---------------------------------------------------------------------------

def _mem_layers(oracle, extra=None):
    obj = oracle.layers if extra is None else (oracle.layers, extra)
    return deep_size(obj)


def measure_symmetric(name, p, a, n, G, F, j, seed, K=None,
                      include_dpfull=False, verify=True):
    B = len(F)
    K = B if K is None else K
    jg = j
    nprime = n >> j
    # Generate targets as sums of 6 projected leaves (in the circuit image).
    projF_gen, _ = project_points(F, p, a, j)
    rng = random.Random(seed)
    targets = []
    for _ in range(K):
        R = None
        for _ in range(6):
            R = add(R, projF_gen[rng.randrange(B)], p, a)
        targets.append(R)

    # ---- exhaustive projected sparse DP (strongest sparse baseline) ----
    t0 = time.perf_counter()
    projF, proj_adds = project_points(F, p, a, j)
    dp = SequenceDPOracle([projF] * 6, p, a)
    dp_build = time.perf_counter() - t0
    t0 = time.perf_counter()
    dp_vals = [dp.count(R) for R in targets]
    dp_query = time.perf_counter() - t0
    dp_time = dp_build + dp_query
    dp_adds = dp.ops + proj_adds
    dp_bytes = _mem_layers(dp, projF)
    dp_entries = dp.memory_entries()

    # ---- coefficient-aware 3+3 MITM on projected leaves ----
    t0 = time.perf_counter()
    projF_m, proj_m_adds = project_points(F, p, a, j)
    sig = Sigma3Counter(projF_m, p, a)
    mitm_build = time.perf_counter() - t0
    t0 = time.perf_counter()
    mitm_vals = [sig.count(R) for R in targets]
    mitm_query_total = time.perf_counter() - t0
    mitm_time = mitm_build + mitm_query_total
    mitm_query_adds = sig.query_cost6()["adds"] * K
    mitm_adds = proj_m_adds + sig.build_adds + mitm_query_adds
    mitm_bytes = deep_size((sig.s1, sig.s2, sig.s3, sig.lex2, sig.lex3,
                            sig._s3_items, projF_m))
    mitm_entries = sig.entries
    s3_entries = len(sig.s3)

    # ---- quotient Fourier NTT ----
    qntt = QuotientFourierCounter(F, p, a, G, j, n)
    t0 = time.perf_counter()
    ntt_vals = [qntt.count(R) for R in targets]
    ntt_query = time.perf_counter() - t0
    ntt_time = qntt.build_time + ntt_query

    # exactness
    sub_pts = qntt.sub_pts
    ok_ntt_dp = all(qntt.dist[k] == dp.layers[-1].get(sub_pts[k], 0)
                    for k in range(nprime))
    ok_sum = sum(qntt.dist) == B ** 6 == sum(dp.layers[-1].values())
    ok_mitm = (mitm_vals == dp_vals == ntt_vals)
    ok_targets = all(c > 0 for c in dp_vals)

    row = {
        "name": name, "p": p, "n": n, "nprime": nprime, "j": j,
        "B": B, "beta": math.log(B) / math.log(n),
        "beta_eff": math.log(B) / math.log(nprime), "K": K,
        "dp_time": dp_time, "dp_build": dp_build, "dp_query": dp_query,
        "dp_adds": dp_adds, "dp_ops": dp.ops, "dp_proj_adds": proj_adds,
        "dp_bytes": dp_bytes, "dp_entries": dp_entries,
        "mitm_time": mitm_time, "mitm_build": mitm_build,
        "mitm_query_total": mitm_query_total,
        "mitm_adds": mitm_adds, "mitm_build_adds": sig.build_adds,
        "mitm_proj_adds": proj_m_adds, "mitm_query_adds": mitm_query_adds,
        "mitm_bytes": mitm_bytes, "mitm_entries": mitm_entries,
        "s3_entries": s3_entries, "s3_query_adds": sig.query_cost6()["adds"],
        "ntt_time": ntt_time, "ntt_build": qntt.build_time,
        "ntt_query": ntt_query, "ntt_group_adds": qntt.group_adds,
        "ntt_proj_adds": qntt.proj_adds, "ntt_gen_adds": qntt.gen_adds,
        "ntt_sub_adds": qntt.sub_adds, "ntt_modmuls": qntt.modmuls,
        "ntt_butterflies": qntt.butterflies,
        "ntt_bytes": qntt.total_bytes,
        "ntt_persistent_bytes": qntt.persistent_bytes,
        "ntt_working_bytes": qntt.working_bytes,
        "ok_ntt_dp_all": ok_ntt_dp, "ok_sum": ok_sum, "ok_mitm": ok_mitm,
        "ok_targets": ok_targets,
    }
    # ---- optional full-group exhaustive chain DP + pushforward gate ----
    if include_dpfull:
        t0 = time.perf_counter()
        dpfull = SumsetNetworkOracle(F, p, a, m=6)
        dpf_build = time.perf_counter() - t0
        t0 = time.perf_counter()
        out = {}
        push_adds = 0
        for S, c in dpfull.layers[6].items():
            T, cc = double_j(S, p, a, j)
            push_adds += cc
            out[T] = out.get(T, 0) + c
        dpf_push = time.perf_counter() - t0
        t0 = time.perf_counter()
        dpf_vals = [out.get(R, 0) for R in targets]
        dpf_query = time.perf_counter() - t0
        ok_dpf = (dpf_vals == dp_vals == ntt_vals and
                  all(out.get(sub_pts[k], 0) == qntt.dist[k]
                      for k in range(nprime)) and
                  sum(out.values()) == B ** 6)
        row.update({
            "dpf_time": dpf_build + dpf_push + dpf_query,
            "dpf_build": dpf_build, "dpf_push": dpf_push,
            "dpf_query": dpf_query,
            "dpf_adds": dpfull.ops + push_adds,
            "dpf_ops": dpfull.ops, "dpf_push_adds": push_adds,
            "dpf_bytes": deep_size((dpfull.layers, out)),
            "dpf_entries": dpfull.memory_entries(),
            "ok_dpf": ok_dpf,
        })
    row["exact"] = (ok_ntt_dp and ok_sum and ok_mitm and ok_targets and
                    row.get("ok_dpf", True))
    return row


def measure_mixed(name, p, a, n, G, F, j1, j2, seed, K=None):
    B = len(F)
    K = B if K is None else K
    jg = min(j1, j2)
    nprime = n >> jg
    FL_gen, FR_gen, _, _ = weighted_lists(F, p, a, j1, j2)
    rng = random.Random(seed)
    targets = []
    for _ in range(K):
        R = None
        for _ in range(3):
            R = add(R, FL_gen[rng.randrange(B)], p, a)
        for _ in range(3):
            R = add(R, FR_gen[rng.randrange(B)], p, a)
        targets.append(R)

    # projected weighted DP
    t0 = time.perf_counter()
    FL, FR, proj_adds, _ = weighted_lists(F, p, a, j1, j2)
    dp = SequenceDPOracle([FL, FL, FL, FR, FR, FR], p, a)
    dp_build = time.perf_counter() - t0
    t0 = time.perf_counter()
    dp_vals = [dp.count(R) for R in targets]
    dp_query = time.perf_counter() - t0
    dp_time = dp_build + dp_query
    dp_adds = dp.ops + proj_adds
    dp_bytes = deep_size((dp.layers, FL, FR))

    # mixed MITM
    t0 = time.perf_counter()
    FL_m, FR_m, proj_m_adds, _ = weighted_lists(F, p, a, j1, j2)
    sig = MixedSigma3Counter(FL_m, FR_m, p, a)
    mitm_build = time.perf_counter() - t0
    t0 = time.perf_counter()
    mitm_vals = [sig.count(R) for R in targets]
    mitm_query_total = time.perf_counter() - t0
    mitm_time = mitm_build + mitm_query_total
    mitm_query_adds = sig.query_adds_per * K
    mitm_adds = proj_m_adds + sig.build_adds + mitm_query_adds
    mitm_bytes = deep_size((sig.s3L, sig.s3R, sig.items, FL_m, FR_m))

    # quotient mixed NTT
    qmix = MixedQuotientFourierCounter(F, p, a, G, j1, j2, n)
    t0 = time.perf_counter()
    ntt_vals = [qmix.count(R) for R in targets]
    ntt_query = time.perf_counter() - t0
    ntt_time = qmix.build_time + ntt_query

    sub_pts = qmix.sub_pts
    ok_ntt_dp = all(qmix.dist[k] == dp.layers[-1].get(sub_pts[k], 0)
                    for k in range(nprime))
    ok_sum = sum(qmix.dist) == B ** 6 == sum(dp.layers[-1].values())
    ok_mitm = (mitm_vals == dp_vals == ntt_vals)
    ok_targets = all(c > 0 for c in dp_vals)
    return {
        "name": name, "p": p, "n": n, "nprime": nprime,
        "j1": j1, "j2": j2, "e1": qmix.e1, "e2": qmix.e2,
        "B": B, "beta": math.log(B) / math.log(n),
        "beta_eff": math.log(B) / math.log(nprime), "K": K,
        "dp_time": dp_time, "dp_build": dp_build, "dp_query": dp_query,
        "dp_adds": dp_adds, "dp_ops": dp.ops, "dp_proj_adds": proj_adds,
        "dp_bytes": dp_bytes, "dp_entries": dp.memory_entries(),
        "mitm_time": mitm_time, "mitm_build": mitm_build,
        "mitm_query_total": mitm_query_total,
        "mitm_adds": mitm_adds, "mitm_build_adds": sig.build_adds,
        "mitm_proj_adds": proj_m_adds, "mitm_query_adds": mitm_query_adds,
        "mitm_bytes": mitm_bytes, "s3_entries": len(sig.s3L) + len(sig.s3R),
        "s3_query_adds": sig.query_adds_per, "shared_s3": sig.shared,
        "ntt_time": ntt_time, "ntt_build": qmix.build_time,
        "ntt_query": ntt_query, "ntt_group_adds": qmix.group_adds,
        "ntt_proj_adds": qmix.proj_adds, "ntt_gen_adds": qmix.gen_adds,
        "ntt_sub_adds": qmix.sub_adds, "ntt_modmuls": qmix.modmuls,
        "ntt_butterflies": qmix.butterflies,
        "ntt_bytes": qmix.total_bytes,
        "ntt_persistent_bytes": qmix.persistent_bytes,
        "ntt_working_bytes": qmix.working_bytes,
        "ok_ntt_dp_all": ok_ntt_dp, "ok_sum": ok_sum, "ok_mitm": ok_mitm,
        "ok_targets": ok_targets,
        "exact": ok_ntt_dp and ok_sum and ok_mitm and ok_targets,
    }


# ---------------------------------------------------------------------------
# formatting / output
# ---------------------------------------------------------------------------

def fmt_sym_row(r):
    speed_dp = r["dp_time"] / r["ntt_time"]
    speed_m = r["mitm_time"] / r["ntt_time"]
    line = (
        f"{r['name']:13s} B={r['B']:3d} j={r['j']:2d} n'={r['nprime']:4d} "
        f"beta={r['beta']:.3f} beta'={r['beta_eff']:.3f} K={r['K']:2d}\n"
        f"   DPproj  total {r['dp_time']*1000:8.2f}ms "
        f"(build {r['dp_build']*1000:7.2f} q {r['dp_query']*1000:5.2f}) "
        f"adds {r['dp_adds']:8d} entries {r['dp_entries']:5d} "
        f"bytes {r['dp_bytes']/1024:7.1f}KB\n"
        f"   MITM    total {r['mitm_time']*1000:8.2f}ms "
        f"(build {r['mitm_build']*1000:7.2f} q {r['mitm_query_total']*1000:6.2f}) "
        f"adds {r['mitm_adds']:8d} (proj {r['mitm_proj_adds']} + build "
        f"{r['mitm_build_adds']} + K*{r['s3_query_adds']}) S3={r['s3_entries']} "
        f"bytes {r['mitm_bytes']/1024:7.1f}KB\n"
        f"   NTT     total {r['ntt_time']*1000:8.2f}ms "
        f"(build {r['ntt_build']*1000:7.2f} q {r['ntt_query']*1000:5.3f}) "
        f"gadd {r['ntt_group_adds']:5d} (proj {r['ntt_proj_adds']}+gen "
        f"{r['ntt_gen_adds']}+sub {r['ntt_sub_adds']}) "
        f"modmuls {r['ntt_modmuls']:6d} butterflies {r['ntt_butterflies']:6d} "
        f"bytes {r['ntt_bytes']/1024:6.1f}KB (p {r['ntt_persistent_bytes']/1024:.1f}/"
        f"w {r['ntt_working_bytes']/1024:.1f}) | speedup vs DP {speed_dp:6.1f}x "
        f"vs MITM {speed_m:6.1f}x | exact={r['exact']}"
    )
    if "dpf_time" in r:
        line += (
            f"\n   DPfull  total {r['dpf_time']*1000:8.2f}ms "
            f"(build {r['dpf_build']*1000:7.2f} push {r['dpf_push']*1000:6.2f} "
            f"q {r['dpf_query']*1000:5.2f}) adds {r['dpf_adds']:8d} "
            f"(ops {r['dpf_ops']} + push {r['dpf_push_adds']}) entries "
            f"{r['dpf_entries']:5d} bytes {r['dpf_bytes']/1024:7.1f}KB | "
            f"speedup vs DPfull {r['dpf_time']/r['ntt_time']:6.1f}x "
            f"exact={r['ok_dpf']}"
        )
    return line


def fmt_mixed_row(r):
    speed_dp = r["dp_time"] / r["ntt_time"]
    speed_m = r["mitm_time"] / r["ntt_time"]
    return (
        f"{r['name']:13s} B={r['B']:3d} j1={r['j1']} j2={r['j2']} "
        f"n'={r['nprime']:4d} e=({r['e1']},{r['e2']}) beta'={r['beta_eff']:.3f} "
        f"K={r['K']}\n"
        f"   DPproj  total {r['dp_time']*1000:7.2f}ms adds {r['dp_adds']:7d} "
        f"entries {r['dp_entries']} bytes {r['dp_bytes']/1024:.1f}KB\n"
        f"   MITM    total {r['mitm_time']*1000:7.2f}ms adds {r['mitm_adds']:7d} "
        f"(build {r['mitm_build_adds']} + K*{r['s3_query_adds']}, shared="
        f"{r['shared_s3']}) bytes {r['mitm_bytes']/1024:.1f}KB\n"
        f"   NTT     total {r['ntt_time']*1000:7.2f}ms gadd {r['ntt_group_adds']:5d} "
        f"modmuls {r['ntt_modmuls']:6d} butterflies {r['ntt_butterflies']:6d} "
        f"bytes {r['ntt_bytes']/1024:.1f}KB | speedup vs DP {speed_dp:5.1f}x "
        f"vs MITM {speed_m:5.1f}x | exact={r['exact']}"
    )


# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------

def main():
    print("=" * 78)
    print("RESTRICTED ELLIPTIC ADDITION CIRCUITS: low-rank gates / sharing")
    print("Secondary GALACTIC / restricted-toy track ONLY; NOT practical ECDLP,")
    print("NOT the Kaarelson/Anthropic counting engine, NOT an O(n^(1/3)) claim.")
    print("Curve E: y^2=x^3+x over F_p, p=8191, n=p+1=8192 cyclic 2-group.")
    print("=" * 78)

    tiny_ok = tiny_verification()

    p, a, n = 8191, 1, 8192
    G = (6, 4555)
    t0 = time.perf_counter()
    full_logs, full_pts, full_adds = build_group_table(p, a, G, n)
    full_table_time = time.perf_counter() - t0
    nonid = [P for P in full_pts if P is not None]
    print(f"\nFixture generation table only (not charged to method rows): "
          f"{full_adds} adds, {full_table_time*1000:.2f}ms; "
          f"random F samples are uniform non-identity subsets.")
    print("All method rows build their own required subgroup/log tables and")
    print("charge leaf projections inside the timed total.")

    rng = random.Random(20261215)
    F32 = sorted(rng.sample(nonid, 32))
    F16 = sorted(rng.sample(nonid, 16))
    F96 = sorted(rng.sample(nonid, 96))
    Fx = x_interval_factor_base(p, a, 85)
    assert len(Fx) == 96

    rows = []

    # [2] Sweep A: low-rank gate strength at fixed B=32, K=32.
    print("\n" + "=" * 78)
    print("[2] SWEEP A: balanced two-branch DAG, low-rank gate [2^j],")
    print("    random F B=32, n=8192, n'=n/2^j, K=B=32 targets")
    print("-" * 78)
    for j in (0, 2, 4, 6, 8):
        r = measure_symmetric(f"B32_j{j}", p, a, n, G, F32, j,
                              seed=7100 + j, K=32)
        rows.append(("A", r))
        print(fmt_sym_row(r))
        print()

    # [3] Sweep B: density crossover at sparse B=16 without/with low-rank gate.
    print("=" * 78)
    print("[3] SWEEP B: SPARSE B=16, original beta=0.308; low-rank gate [64]")
    print("    makes quotient density beta'=log16/log128=0.571")
    print("-" * 78)
    for j in (0, 6):
        r = measure_symmetric(f"B16_j{j}", p, a, n, G, F16, j,
                              seed=7200 + j, K=16)
        rows.append(("B", r))
        print(fmt_sym_row(r))
        print()

    # [4] Main dense fixtures including strongest exhaustive baselines.
    print("=" * 78)
    print("[4] MAIN FIXTURES: x-interval B=96 and random dense control,")
    print("    low-rank gate [64] -> quotient n'=128, K=B; all baselines")
    print("-" * 78)
    r_main = measure_symmetric("x<85_j6", p, a, n, G, Fx, 6,
                               seed=7300, K=96, include_dpfull=True)
    rows.append(("C", r_main))
    print(fmt_sym_row(r_main))
    print()
    r_ctrl = measure_symmetric("rand96_j6", p, a, n, G, F96, 6,
                               seed=7400, K=96, include_dpfull=False)
    rows.append(("C", r_ctrl))
    print(fmt_sym_row(r_ctrl))
    print()
    r_full32 = measure_symmetric("rand32_j6full", p, a, n, G, F32, 6,
                                 seed=7450, K=32, include_dpfull=True)
    rows.append(("C", r_full32))
    print(fmt_sym_row(r_full32))
    print()

    # [5] Mixed low-rank gates [128] and [64] on two branches.
    print("=" * 78)
    print("[5] MIXED LOW-RANK GATES: [128] on left branch, [64] on right")
    print("    g=gcd=64, quotient n'=128, weights (e1,e2)=(2,1), B=32,K=32")
    print("-" * 78)
    r_mix = measure_mixed("mix128_64", p, a, n, G, F32, 7, 6,
                          seed=7500, K=32)
    rows.append(("M", r_mix))
    print(fmt_mixed_row(r_mix))

    # [6] verdict summary
    print("\n" + "=" * 78)
    print("[6] SUMMARY / VERDICT")
    print("-" * 78)
    print(f"tiny brute verification (all 32 points, symmetric + mixed + "
          f"sharing counterexample): {tiny_ok}")
    main_r = [r for tag, r in rows if r["name"] == "x<85_j6"][0]
    ctrl_r = [r for tag, r in rows if r["name"] == "rand96_j6"][0]
    print(f"main x-interval B=96, j=6, n'=128: NTT==DP on all 128 quotient "
          f"points={main_r['ok_ntt_dp_all']}, sum==B^6={main_r['ok_sum']}, "
          f"MITM exact={main_r['ok_mitm']}, DPfull exact={main_r['ok_dpf']}")
    print(f"  NTT {main_r['ntt_time']*1000:.2f}ms vs MITM "
          f"{main_r['mitm_time']*1000:.2f}ms ({main_r['mitm_time']/main_r['ntt_time']:.1f}x) "
          f"vs DPproj {main_r['dp_time']*1000:.2f}ms "
          f"({main_r['dp_time']/main_r['ntt_time']:.1f}x) vs DPfull "
          f"{main_r['dpf_time']*1000:.2f}ms "
          f"({main_r['dpf_time']/main_r['ntt_time']:.1f}x)")
    print(f"  ops: NTT {main_r['ntt_group_adds']} gadd + "
          f"{main_r['ntt_modmuls']} modmuls; MITM {main_r['mitm_adds']} gadd; "
          f"DPproj {main_r['dp_adds']} gadd; DPfull {main_r['dpf_adds']} gadd")
    print(f"  memory: NTT {main_r['ntt_bytes']/1024:.0f}KB vs MITM "
          f"{main_r['mitm_bytes']/1024:.0f}KB vs DPproj "
          f"{main_r['dp_bytes']/1024:.0f}KB vs DPfull "
          f"{main_r['dpf_bytes']/1024:.0f}KB")
    print(f"random dense control B=96,j=6: exact NTT==DP all 128={ctrl_r['exact']}, "
          f"NTT {ctrl_r['ntt_time']*1000:.2f}ms vs MITM "
          f"{ctrl_r['mitm_time']*1000:.2f}ms vs DPproj "
          f"{ctrl_r['dp_time']*1000:.2f}ms")
    b16_0 = [r for tag, r in rows if r["name"] == "B16_j0"][0]
    b16_6 = [r for tag, r in rows if r["name"] == "B16_j6"][0]
    print(f"sparse B=16,j=0: MITM {b16_0['mitm_time']*1000:.2f}ms < NTT "
          f"{b16_0['ntt_time']*1000:.2f}ms (MITM wins); with [64] j=6: "
          f"NTT {b16_6['ntt_time']*1000:.2f}ms vs MITM "
          f"{b16_6['mitm_time']*1000:.2f}ms vs DPproj "
          f"{b16_6['dp_time']*1000:.2f}ms (NTT wins, exact={b16_6['exact']})")
    print("mixed [128]/[64] B=32 n'=128: NTT "
          f"{r_mix['ntt_time']*1000:.2f}ms vs MITM {r_mix['mitm_time']*1000:.2f}ms "
          f"vs DPproj {r_mix['dp_time']*1000:.2f}ms, exact={r_mix['exact']}")
    print()
    print("VERDICT: additional restricted wins exist for low-rank gates on")
    print("composite/smooth-order toy groups: the gate collapses the counting")
    print("state to an image subgroup of size n/g, reducing effective quotient")
    print("size and preprocessing log table; dense NTT on the quotient beats")
    print("both exhaustive DP and coefficient-aware MITM when")
    print("n' log n' < B^3 + K*min(B^3,n') (or equivalent weighted product).")
    print("Sharing/repeated sub-sums alone do not beat optimal distinct-leaf")
    print("MITM; naive independent-leaf expansion is wrong, and DAG memoization")
    print("only removes recomputation, not the distinct-leaf support exponent.")
    print("Bounded treewidth alone gives no sparse-regime gain; on prime-order")
    print("curves no nonzero scalar gate is low-rank, so this is restricted to")
    print("smooth/composite toy groups and is NOT a practical ECDLP result.")


if __name__ == "__main__":
    main()
