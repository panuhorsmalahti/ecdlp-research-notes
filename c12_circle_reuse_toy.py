#!/usr/bin/env python3
"""C12-29: audit adaptive circle reuse bounded by a trace invariant.

Deterministic Python 3 standard-library script.

Parts:
  A. Recompute the corrected C11-26 q=16 break-even thresholds (inverse-WHT
     memory charged once, not twice).
  B. Load the 18-run measured schedule embedded in c11_sparse_circle_toy.py and
     compute an optimistic profile-trace grouping bound: states with the same
     radius-count vector are allowed to share a transform for free.
  C. Build the exact affine norm-isometry equivalence group on k2 for q=16,
     verify convolution equivariance, define a scalar/permutation trace
     signature, and test canonicalization on synthetic vectors.
  D. Compare reference, forced-reuse, and one-changed-coefficient synthetic
     schedule traces under the exact equivalence classes.

No ECDLP, O(n^(1/3)), generic-curve, or practical-runtime claim is made.
"""

import collections
import json
import math
import pathlib
import random
import re
import sys
import time

START = time.perf_counter()
SEED = 20261217
Q = 16
N = Q * Q
LG = 8
MOD = 257  # prime scalar ring for synthetic vector entries
BMOD_AVG = 2.0

WEIGHTS = {
    "adds_only": {"adds": 1.0},
    "arith": {"adds": 1.0, "mults": 2.0},
    "full_charged": {
        "adds": 1.0, "mults": 2.0, "reads": 0.5, "writes": 0.5,
        "index_maps": 0.5, "batch_collect": 0.5, "small_ops": 0.5,
        "desc_norms": 2.0, "sort_ops": 0.25,
    },
}

CHECKS = 0
FAILED = 0


def check(cond, msg):
    global CHECKS, FAILED
    CHECKS += 1
    if not cond:
        FAILED += 1
        sys.stdout.write("FAIL: %s\n" % msg)


def emit(s=""):
    sys.stdout.write(str(s) + "\n")


def section(title):
    emit("")
    emit("=" * 96)
    emit(title)
    emit("=" * 96)


def wcost(d, weights):
    return sum(d.get(k, 0) * v for k, v in weights.items())


def thresholds(metric):
    w = WEIGHTS[metric]
    # one direct raw norm row: q adds, 2(q+1) reads; row post-processing cancels
    d = wcost({"adds": Q, "reads": 2 * (Q + 1)}, w)
    # K-dependent tail of a transformed radius: K output reads + K index maps
    # + 2K batch collection
    slope = wcost({"reads": 1, "index_maps": 1, "batch_collect": 2}, w)
    # corrected full inverse WHT: N pointwise mults, N lg adds, 2N+K reads,
    # and N writes + N lg memory writes (memory charged once)
    fixed_one = (
        w.get("mults", 0) * N
        + w.get("adds", 0) * N * LG
        + w.get("reads", 0) * (2 * N + N * LG)
        + w.get("writes", 0) * (N + N * LG)
    )
    fwd = wcost({
        "adds": N * LG, "mults": N, "reads": 2 * N + N * LG,
        "writes": N + N * LG, "index_maps": N,
    }, w)
    ker = wcost({
        "adds": N * LG, "reads": N + N * LG, "writes": N + N * LG,
        "small_ops": N, "index_maps": N,
    }, w)
    denom = d - slope
    return {
        "direct": d, "slope": slope, "denom": denom, "fixed_one": fixed_one,
        "forward": fwd, "kernel": ker,
        "kr_marginal": fixed_one / denom,
        "kr_standalone": (fixed_one + fwd) / denom,
        "kr_fresh": (fixed_one + fwd + ker) / denom,
        "qstar_steady": (fwd + (Q - 1) * fixed_one) / denom,
        "qstar_fresh": (fwd + (Q - 1) * (fixed_one + ker)) / denom,
    }


def best_transform_gain(k_counts, metric, fresh_kernels=False):
    """Best nonempty transform subset gain over direct, optimistically cached.

    k_counts: aggregate requested norm circles per radius in one equivalence
    class. Kernel setup is free when fresh_kernels=False (optimistic), and
    charged once per selected radius when True. Row post-processing cancels.
    Returns (best_gain, best_subset_size, direct_cost).
    """
    t = thresholds(metric)
    direct = t["direct"] * sum(k_counts)
    rounded_counts = []
    for k in k_counts:
        rounded_counts.append(int(round(k)))
    gains = sorted((t["denom"] * k - t["fixed_one"] for k in rounded_counts),
                   reverse=True)
    best = -float("inf")
    best_j = 0
    cum = 0.0
    for j, g in enumerate(gains, 1):
        cum += g
        net = cum - t["forward"] - (j * t["kernel"] if fresh_kernels else 0.0)
        if net > best:
            best = net
            best_j = j
    return best, best_j, direct


def load_measured():
    here = pathlib.Path(__file__).resolve().parent
    src = here / "c11_sparse_circle_toy.py"
    text = src.read_text(encoding="utf-8")
    m = re.search(r'MEASURED_JSON = r"""(.*?)"""', text, re.S)
    if not m:
        raise RuntimeError("could not extract MEASURED_JSON from c11_sparse_circle_toy.py")
    return json.loads(m.group(1))


# ---------------------------------------------------------------------------
# GF(2^4) and k2 = F_256 arithmetic for exact norm/convolution checks
# ---------------------------------------------------------------------------

class GF2Field:
    def __init__(self, m, modpoly):
        self.m = m
        self.q = 1 << m
        self.modpoly = modpoly
        self.mask = self.q - 1
        self.mul = [[0] * self.q for _ in range(self.q)]
        for a in range(self.q):
            for b in range(self.q):
                self.mul[a][b] = self._raw_mul(a, b)
        self.inv = [0] * self.q
        for a in range(1, self.q):
            for b in range(1, self.q):
                if self.mul[a][b] == 1:
                    self.inv[a] = b
                    break
        self.tr = [0] * self.q
        for x in range(self.q):
            z = x
            t = 0
            for _ in range(m):
                t ^= z
                z = self.mul[z][z]
            self.tr[x] = t

    def _raw_mul(self, a, b):
        r = 0
        while b:
            if b & 1:
                r ^= a
            b >>= 1
            a <<= 1
            if a & (1 << self.m):
                a ^= self.modpoly
        return r & (self.q - 1)


class GF2Quad:
    def __init__(self, F):
        self.F = F
        self.q = F.q
        self.m = F.m
        self.N = F.q * F.q
        delta = next(d for d in range(1, F.q) if F.tr[d] == 1)
        self.delta = delta
        mask = F.q - 1
        self.norm_tab = [0] * self.N
        self.conj_tab = [0] * self.N
        self.mul_tab = [[0] * self.N for _ in range(self.N)]
        for x in range(self.N):
            u, v = x & mask, x >> self.m
            self.norm_tab[x] = F.mul[u][u] ^ F.mul[u][v] ^ F.mul[delta][F.mul[v][v]]
            self.conj_tab[x] = (u ^ v) | (v << self.m)
        for x in range(self.N):
            u, v = x & mask, x >> self.m
            for y in range(self.N):
                up, vp = y & mask, y >> self.m
                c0 = F.mul[u][up] ^ F.mul[delta][F.mul[v][vp]]
                c1 = F.mul[u][vp] ^ F.mul[v][up] ^ F.mul[v][vp]
                self.mul_tab[x][y] = c0 | (c1 << self.m)


# ---------------------------------------------------------------------------
# Trace signature and exact affine norm-isometry canonicalization
# ---------------------------------------------------------------------------

def trace_signature(vec, mod=MOD):
    """Scalar- and permutation-invariant power-sum trace signature.

    Choose the smallest k >= 1 with P_k = sum_i v_i^k nonzero mod p and
    return the sorted multiset of v_i^k / P_k (plus zero count). Under
    vec' = s * vec[sigma(x)], (s v)^k / (s^k P_k) = v^k / P_k, so this is
    invariant under every permutation and nonzero scalar.
    """
    nz = [v % mod for v in vec if v % mod]
    zeros = len(vec) - len(nz)
    if not nz:
        return (zeros, 0, ())
    for k in range(1, mod):
        pows = [pow(v, k, mod) for v in nz]
        pk = sum(pows) % mod
        if pk:
            inv = pow(pk, mod - 2, mod)
            return (zeros, k, tuple(sorted((x * inv) % mod for x in pows)))
    raise RuntimeError("no nonzero power sum")


def build_affine_group(q, N):
    F = GF2Field(4, 0b10011)
    quad = GF2Quad(F)
    check(quad.q == q and quad.N == N, "field dimensions q=16, N=256")
    norm1 = [u for u in range(1, N) if quad.norm_tab[u] == 1]
    check(len(norm1) == q + 1, "norm-one group has q+1=17 elements")
    Lmaps = []
    seen = set()
    for u in norm1:
        mult_u = bytes(quad.mul_tab[u][x] for x in range(N))
        comp = bytes(quad.conj_tab[mult_u[x]] for x in range(N))
        for mp in (mult_u, comp):
            if mp not in seen:
                seen.add(mp)
                Lmaps.append(mp)
    check(len(Lmaps) == 2 * (q + 1), "linear norm-isometry group has 2(q+1)=34 maps")
    for mp in Lmaps:
        ok_perm = len(set(mp)) == N
        ok_norm = all(quad.norm_tab[mp[x]] == quad.norm_tab[x] for x in range(N))
        check(ok_perm and ok_norm, "linear map is norm-preserving permutation")
    # All affine maps x -> L(x) + t, stored as bytes p-index permutations.
    affine = []
    for mp in Lmaps:
        for t in range(N):
            affine.append(bytes(mp[x] ^ t for x in range(N)))
    check(len(affine) == 2 * (q + 1) * N == 8704, "affine group size 8704")
    check(len(set(affine)) == 8704, "affine maps are distinct")
    return quad, Lmaps, affine


def conv_direct(vec, quad, r, center, mod=MOD):
    s = 0
    nt = quad.norm_tab
    for x in range(quad.N):
        if nt[x] == r:
            s += vec[center ^ x]
    return s % mod


def transform_vec(vec, mp, t, scalar, mod=MOD):
    return [(scalar * vec[mp[x] ^ t]) % mod for x in range(len(vec))]


def canonical_form(vec, affine, mod=MOD):
    """Minimum scaled tuple over the exact affine symmetry group.

    Scalar normalization uses the first nonzero coordinate of each permuted
    vector, which removes the scalar factor consistently across the orbit.
    Returns (canonical_tuple, entries_inspected).
    """
    best = None
    inspected = 0
    for perm in affine:
        arr = [vec[b] for b in perm]
        inspected += len(arr)
        f = -1
        for i, a in enumerate(arr):
            if a:
                f = i
                break
        if f < 0:
            cand = (0,) * len(arr)
        else:
            inv = pow(arr[f], mod - 2, mod)
            cand = tuple((a * inv) % mod for a in arr)
        if best is None or cand < best:
            best = cand
    return best, inspected


def main():
    random.seed(SEED)
    emit("C12-29 adaptive circle reuse trace audit")
    emit("q=16, N=256, synthetic scalar ring Z/%dZ, deterministic seed %d" % (MOD, SEED))

    # ---------------- Part A: corrected break-even -------------------------
    section("A. Corrected C11-26 break-even thresholds (q=16)")
    th = {}
    for metric in ("adds_only", "arith", "full_charged"):
        t = thresholds(metric)
        th[metric] = t
        emit("%-13s direct/row=%.3f slope/K=%.3f fixed/r=%.1f fwd=%.1f ker=%.1f" % (
            metric, t["direct"], t["slope"], t["fixed_one"], t["forward"], t["kernel"]))
        emit("              K_r* marginal=%.3f standalone=%.3f fresh=%.3f" % (
            t["kr_marginal"], t["kr_standalone"], t["kr_fresh"]))
        emit("              Q* steady=%.3f fresh=%.3f (of %d norm rows)" % (
            t["qstar_steady"], t["qstar_fresh"], N * (Q - 1)))
    check(abs(th["adds_only"]["kr_marginal"] - 128.0) < 1e-9, "adds-only K_r*=128")
    check(abs(th["adds_only"]["qstar_steady"] - 2048.0) < 1e-9, "adds-only Q*=2048")
    check(abs(th["arith"]["kr_marginal"] - 160.0) < 1e-9, "arith K_r*=160")
    check(abs(th["arith"]["qstar_steady"] - 2560.0) < 1e-9, "arith Q*=2560")
    check(abs(th["full_charged"]["fixed_one"] - 4992.0) < 1e-9,
          "corrected radius fixed cost 4992")
    check(abs(th["full_charged"]["kr_marginal"] - 161.03225806451613) < 1e-9,
          "full-charged K_r*~161.03")
    check(abs(th["full_charged"]["qstar_steady"] - 2580.6451612903224) < 1e-9,
          "full-charged Q* steady~2580.65")
    check(abs(th["full_charged"]["qstar_fresh"] - 4810.322580645161) < 1e-9,
          "full-charged Q* fresh~4810.32")
    emit("Matches C11_SPARSE_CIRCLE_AUDIT corrected numbers: K_r*=161.0, Q*=2581 (steady).")

    # ---------------- Part B: measured profile-trace bound -----------------
    section("B. Measured schedule: optimistic profile-trace grouping bound")
    recs = load_measured()
    check(len(recs) == 18, "18 measured reference runs loaded")
    states = [c for rec in recs for c in rec["cols"] if sum(c["k_r"]) > 0]
    total_norm = sum(sum(c["k_r"]) for c in states)
    max_norm = max(sum(c["k_r"]) for c in states)
    global_max_kr = max(max(c["k_r"]) for c in states)
    emit("nonzero request states=%d total norm requests=%d max state=%d global max K_r=%d" % (
        len(states), total_norm, max_norm, global_max_kr))
    check(len(states) == 242, "242 measured nonzero-request states")
    check(total_norm == 29251, "29251 total measured norm requests")
    check(max_norm == 721, "max state 721 norm requests")
    check(global_max_kr == 63, "global max K_r=63")
    # Group by exact radius-count vector. This is a necessary trace for a
    # verified norm-preserving reuse class, relaxed by ignoring actual vectors.
    classes = collections.defaultdict(list)
    for c in states:
        classes[tuple(c["k_r"])].append(c)
    max_class_total = max(sum(sum(c["k_r"]) for c in vs) for vs in classes.values())
    emit("profile-trace classes (exact k_r vector)=%d; largest class total=%d rows" % (
        len(classes), max_class_total))
    check(len(classes) == 60, "60 exact k_r-vector classes")
    check(max_class_total == 2016, "largest optimistic class totals 2016 rows")
    # Best subset transform gain per class for each metric, free cached kernels.
    for metric in ("adds_only", "arith", "full_charged"):
        best = (-float("inf"), None)
        best_fresh = (-float("inf"), None)
        for key, vs in classes.items():
            agg = [len(vs) * k for k in key]
            gain, j, direct = best_transform_gain(agg, metric, fresh_kernels=False)
            gain_f, jf, _ = best_transform_gain(agg, metric, fresh_kernels=True)
            if gain > best[0]:
                best = (gain, (key, len(vs), sum(agg), j, direct))
            if gain_f > best_fresh[0]:
                best_fresh = (gain_f, (key, len(vs), sum(agg), jf, direct))
        key, nst, tot, j, direct = best[1]
        emit("%-13s best nonempty class gain (cached kernels, free classification)=%+.1f" % (
            metric, best[0]))
        emit("              class states=%d total=%d selected_radii=%d direct=%.1f k_r=%s" % (
            nst, tot, j, direct, list(key)))
        emit("              best fresh-kernel gain=%+.1f" % best_fresh[0])
        if metric == "adds_only":
            check(abs(best[0] - 3072.0) < 1e-9,
                  "adds-only optimistic class gain +3072")
            check(abs(best_fresh[0] - (-3072.0)) < 1e-9,
                  "adds-only fresh-kernel optimistic gain -3072")
        elif metric == "arith":
            check(abs(best[0] - (-1024.0)) < 1e-9,
                  "arith optimistic class gain -1024")
        else:
            check(abs(best[0] - (-2304.0)) < 1e-9,
                  "full-charged optimistic class gain -2304")
    # Per-radius aggregate can exceed marginal threshold, but forward cost blocks.
    agg_best = [8 * k for k in (24, 22, 22, 22, 22, 19, 18, 17, 16, 14, 12, 12, 12, 10)]
    emit("Largest 1936-row class has per-radius aggregate up to %d (>K_r* marginal %.1f),"
         % (max(agg_best), th["full_charged"]["kr_marginal"]))
    emit("  yet full-charged subset gain stays negative because forward cost is shared and")
    emit("  all selected radii must jointly repay it.")

    # ---------------- Part C: exact symmetry group and trace --------------
    section("C. Exact affine norm-isometry group, equivariance, trace signature")
    quad, Lmaps, affine = build_affine_group(Q, N)
    rng = random.Random(SEED + 1)
    base = [rng.randrange(MOD) for _ in range(N)]
    if base[0] == 0:
        base[0] = 1
    # Convolution equivariance for three maps, all radii, three centers.
    for trial in range(3):
        li = (7 * trial + 3) % len(Lmaps)
        t = (37 * trial + 11) % N
        scalar = [1, 17, 251][trial]
        tv = transform_vec(base, Lmaps[li], t, scalar)
        for r in (0, 1, 5, 15):
            for center in (0, 3, 200):
                lhs = conv_direct(tv, quad, r, center)
                rhs = (scalar * conv_direct(base, quad, r, Lmaps[li][center] ^ t)) % MOD
                check(lhs == rhs, "convolution equivariance under affine norm isometry")
    emit("Convolution equivariance: 3 maps x 4 radii x 3 centers PASS")
    # Trace signature invariance and exact canonical equivalence.
    sig0 = trace_signature(base)
    canon0, inspected_one = canonical_form(base, affine)
    emit("Affine permutations=%d; one canonicalization entry reads=%d" % (
        len(affine), inspected_one))
    check(inspected_one == len(affine) * N == 2228224, "canonicalization reads 2,228,224 entries")
    eq_count = 0
    for trial in range(4):
        mp = Lmaps[(5 * trial + 2) % len(Lmaps)]
        t = (53 * trial + 19) % N
        scalar = rng.randrange(1, MOD)
        tv = transform_vec(base, mp, t, scalar)
        check(trace_signature(tv) == sig0, "trace signature invariant under symmetry")
        can, _ = canonical_form(tv, affine)
        check(can == canon0, "exact canonical form invariant under symmetry")
        eq_count += 1
    emit("Trace-signature invariance and exact canonical form: %d/4 transformed copies PASS" % eq_count)
    # One changed coefficient breaks equivalence.
    changed_test = list(base)
    idx = 5
    changed_test[idx] = (changed_test[idx] + 1) % MOD
    if changed_test[idx] == 0:
        changed_test[idx] = 1
    check(trace_signature(changed_test) != sig0, "one changed coefficient changes trace signature")
    can_changed, _ = canonical_form(changed_test, affine)
    check(can_changed != canon0, "one changed coefficient changes exact canonical form")
    emit("One changed coefficient breaks trace signature and exact class: PASS")

    # ---------------- Part D: synthetic trace comparison -------------------
    section("D. Synthetic schedule traces: reference / forced reuse / changed coefficient")
    worst = max(states, key=lambda c: sum(c["k_r"]))
    profile = list(worst["k_r"])
    check(sum(profile) == 721 and len(profile) == 15, "worst measured profile 15 radii total 721")
    base_sig = trace_signature(base)
    # Forced reuse: 8 distinct vectors all in the exact class of base.
    forced = [base]
    existing = {tuple(base)}
    trial = 0
    while len(forced) < 8:
        mp = Lmaps[(11 * trial + 1) % len(Lmaps)]
        t = (13 * trial + 5) % N
        scalar = (19 * trial + 7) % (MOD - 1) + 1
        v = transform_vec(base, mp, t, scalar)
        if tuple(v) not in existing:
            existing.add(tuple(v))
            forced.append(v)
        trial += 1
        if trial > 200:
            raise RuntimeError("failed to create distinct transformed copies")
    forced_canons = [canonical_form(v, affine)[0] for v in forced]
    forced_sigs = [trace_signature(v) for v in forced]
    check(len(set(forced_canons)) == 1, "forced-reuse vectors share exact canonical class")
    check(len(set(forced_sigs)) == 1, "forced-reuse vectors share trace signature")
    check(len({tuple(v) for v in forced}) == 8, "forced-reuse vectors are 8 distinct vectors")
    # Reference: 8 independent generic vectors.
    ref = [[rng.randrange(MOD) for _ in range(N)] for _ in range(8)]
    for v in ref:
        if not any(v):
            v[0] = 1
    ref_canons = [canonical_form(v, affine)[0] for v in ref]
    ref_classes = len(set(ref_canons))
    # Changed-coefficient trace: alter one coordinate in 7 of the 8 forced vectors.
    changed = [list(v) for v in forced]
    used_sigs = {base_sig}
    for k in range(1, 8):
        pos = (k * 17 + 3) % N
        for delta in range(1, MOD):
            cand = list(forced[k])
            cand[pos] = (cand[pos] + delta) % MOD
            sg = trace_signature(cand)
            if sg not in used_sigs:
                used_sigs.add(sg)
                changed[k] = cand
                break
        else:
            raise RuntimeError("failed to pick distinct changed coefficient")
    changed_canons = [canonical_form(v, affine)[0] for v in changed]
    changed_sigs = [trace_signature(v) for v in changed]
    check(len(set(changed_sigs)) == 8, "changed trace has 8 distinct signatures")
    check(len(set(changed_canons)) == 8, "changed trace has 8 singleton exact classes")
    # Evaluate classes with shared profile for each trace.
    for label, sigs, canons in (
        ("reference", [trace_signature(v) for v in ref], ref_canons),
        ("forced_reuse", forced_sigs, forced_canons),
        ("one_changed_coefficient", changed_sigs, changed_canons),
    ):
        # Exact-class grouping
        cls = collections.defaultdict(int)
        for c in canons:
            cls[c] += 1
        exact_gains = []
        for cnt in cls.values():
            agg = [cnt * k for k in profile]
            g, j, direct = best_transform_gain(agg, "full_charged", fresh_kernels=False)
            exact_gains.append((max(0.0, g), cnt, sum(agg)))
        best_exact = max(exact_gains)
        # Profile-only grouping (ignores vectors, hence optimistic)
        agg_profile = [8 * k for k in profile]
        prof_gain, _, _ = best_transform_gain(agg_profile, "full_charged", fresh_kernels=False)
        # Each class can fall back to direct, so negative nonempty gains contribute 0.
        total_exact_gain = sum(g for g, _, _ in exact_gains)
        total_exact_gain_fresh = 0.0
        for cnt in cls.values():
            agg = [cnt * k for k in profile]
            gf, _, _ = best_transform_gain(agg, "full_charged", fresh_kernels=True)
            total_exact_gain_fresh += max(0.0, gf)
        emit("%-24s exact_classes=%d(sizes=%s) trace_sigs=%d" % (
            label, len(cls), sorted(cls.values(), reverse=True), len(set(sigs))))
        emit("   exact-class best gain=%+.1f total exact gain=%+.1f fresh=%+.1f; profile-only gain=%+.1f" % (
            best_exact[0], total_exact_gain, total_exact_gain_fresh, prof_gain))
        if label == "reference":
            check(ref_classes == 8, "reference vectors all distinct exact classes")
            check(abs(prof_gain - 98808.0) < 1e-9, "profile-only optimistic forced-8 gain +98808")
            check(abs(total_exact_gain) < 1e-9, "reference exact-class gain 0")
        elif label == "forced_reuse":
            check(len(cls) == 1, "forced-reuse trace has one class")
            check(best_exact[0] > 0, "forced-reuse exact class beats full-charged break-even")
        else:
            check(len(cls) == 8, "changed trace splits into 8 classes")
            check(abs(total_exact_gain) < 1e-9, "changed trace exact-class gain 0")
    # Detailed forced gain numbers.
    fg, fj, fd = best_transform_gain([8 * k for k in profile], "full_charged", fresh_kernels=False)
    fgf, fjf, _ = best_transform_gain([8 * k for k in profile], "full_charged", fresh_kernels=True)
    emit("Forced-reuse 8-state class: total norm=%d, direct=%.1f, cached-kernel gain=%+.1f (radii=%d), fresh=%+.1f" % (
        8 * sum(profile), fd, fg, fj, fgf))
    # Charge canonicalization vs measured work and cache capacity.
    canonical_reads_8 = 8 * len(affine) * N
    canonical_reads_242 = 242 * len(affine) * N
    measured_norm_adds = total_norm * Q
    spectrum_words = N
    kernel_words = (Q - 1) * N
    output_words = (Q - 1) * N
    table_bytes = len(affine) * N
    emit("")
    emit("Charges:")
    emit("  affine map table bytes=%d; map construction entries=%d" % (table_bytes, table_bytes))
    emit("  naive exact canonicalization reads: 8 vectors=%d; 242 measured states=%d" % (
        canonical_reads_8, canonical_reads_242))
    emit("  measured direct raw norm adds=%d; canonicalization/direct adds ratio over 242 states=%.1fx" % (
        measured_norm_adds, canonical_reads_242 / measured_norm_adds))
    emit("  memory per reusable class: spectrum N=%d words + kernel table (q-1)N=%d words;" % (
        spectrum_words, kernel_words))
    emit("    full cached inverse outputs would add (q-1)N=%d words; storing only requested rows=%d words." % (
        output_words, sum(profile)))
    emit("  invalidation: any one-coefficient change changes trace signature and exact class (verified).")

    section("VERDICT")
    emit("STOP full-charged and arithmetic reuse on the measured schedule: even free")
    emit("profile-trace classification of all 242 measured states leaves every class")
    emit("below the corrected break-even (best class gains: arith -1024, full_charged -2304).")
    emit("RETAIN a conditional adds-only observation only: the largest 8-state profile")
    emit("class totals 2016 rows and could gain +3072 under adds-only adds if its 8 actual")
    emit("vectors were verified equivalent; actual vectors are absent from the measured")
    emit("trace, fresh-kernel adds-only gain is negative (-3072), and exact verified")
    emit("classification on 242 states would cost ~539M entry reads (~1150x direct norm adds).")
    emit("Synthetic forced reuse of 8 exact-equivalent distinct vectors does cross the")
    emit("fully charged break-even, but one changed coefficient splits the class and")
    emit("removes the gain. No practical-ECDLP or O(n^(1/3)) claim is made.")
    emit("")
    emit("Checks passed=%d failed=%d" % (CHECKS - FAILED, FAILED))
    emit("Total internal runtime: %.3f s" % (time.perf_counter() - START))
    if FAILED:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
