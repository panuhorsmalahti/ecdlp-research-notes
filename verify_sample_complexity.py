#!/usr/bin/env python3
"""
Deterministic verification of the sample-complexity / rank-span lemma used in
CODEX_NEXT_IDEAS_7.md Sec. 3.2:

  For rows a_1,...,a_N in F^D, S uniform of size s, i uniform in [N]\\S,
      Pr[a_i not in span{a_j : j in S}] <= D/(s+1).

The script performs:
  1. Exhaustive enumeration of all N x D matrices over F_2 and F_3 for
     several small (N,D,s), checking every training subset S and every i not
     in S, with exact integer/rational probability comparisons.
  2. Exact subset-enumeration checks on seeded random matrices at larger D,N
     over F_2, F_3 and F_5, including D > N and structured (zero/duplicate/
     low-rank) matrices.
  3. Explicit edge-case tables (zero rows, repeated rows, D > N, equality
     cases, strict cases).
  4. A check of the (U, designated row) <-> (S, i) coloop identity.
  5. A small exact check of the random-kernel-vector evaluation probability.
  6. An explicit adaptive-dictionary counterexample showing why the naive
     bound does not cover dictionaries selected from the training sample.

Output is written deterministically to verify_sample_complexity_output.txt
(next to this script) and also printed to stdout.
"""

import itertools
import math
import os
import platform
import random
import sys
import time


OUT_PATH = os.path.join(
    os.path.dirname(os.path.abspath(__file__)),
    "verify_sample_complexity_output.txt",
)


class Tee:
    def __init__(self, path):
        self.fh = open(path, "w", encoding="utf-8")

    def write(self, s):
        sys.stdout.write(s)
        self.fh.write(s)

    def flush(self):
        sys.stdout.flush()
        self.fh.flush()

    def close(self):
        self.fh.close()


# ---------------------------------------------------------------------------
# Generic finite-field linear algebra over F_q (q prime), q in {2,3,5}
# ---------------------------------------------------------------------------

def build_basis(rows, q, D):
    """Return an RREF basis as list of (pivot, vector), pivots ascending."""
    basis = []
    for row in rows:
        v = [x % q for x in row]
        for p, b in basis:
            if v[p]:
                f = v[p]
                for k in range(p, D):
                    v[k] = (v[k] - f * b[k]) % q
        p = -1
        for k in range(D):
            if v[k] % q:
                p = k
                break
        if p < 0:
            continue
        inv = pow(v[p], -1, q)
        for k in range(p, D):
            v[k] = (v[k] * inv) % q
        new_basis = []
        for pp, b in basis:
            if b[p]:
                f = b[p]
                for k in range(pp, D):
                    b[k] = (b[k] - f * v[k]) % q
            new_basis.append((pp, b))
        new_basis.append((p, v))
        new_basis.sort(key=lambda t: t[0])
        basis = new_basis
    return basis


def in_span_vec(target, basis, q, D):
    v = [x % q for x in target]
    for p, b in basis:
        if v[p]:
            f = v[p]
            for k in range(p, D):
                v[k] = (v[k] - f * b[k]) % q
    return not any(v)


def rank_rows(rows, q, D):
    return len(build_basis(rows, q, D))


def matrix_exact_probs(rows, q, D, s_list, subset_data):
    """Exact bad/(S,i) counts for a fixed explicit matrix."""
    N = len(rows)
    out = {}
    for s in s_list:
        bad = 0
        total = 0
        for S, outside in subset_data[(N, s)]:
            basis = build_basis([rows[j] for j in S], q, D)
            for i in outside:
                total += 1
                if not in_span_vec(rows[i], basis, q, D):
                    bad += 1
        out[s] = (bad, total)
    return out


def get_subset_data(N, s):
    data = []
    for S in itertools.combinations(range(N), s):
        Sset = set(S)
        outside = tuple(i for i in range(N) if i not in Sset)
        data.append((S, outside))
    return data


# ---------------------------------------------------------------------------
# Fast exhaustive enumeration helpers for small fields/dimensions
# ---------------------------------------------------------------------------

def precompute_span_tools(q, D):
    V = q ** D
    vecs = []
    for code in range(V):
        x = code
        digits = []
        for _ in range(D):
            digits.append(x % q)
            x //= q
        vecs.append(tuple(digits))
    powq = [q ** d for d in range(D)]
    add = None
    mul = None
    if q != 2:
        add = [[0] * V for _ in range(V)]
        for a in range(V):
            va = vecs[a]
            row = add[a]
            for b in range(V):
                vb = vecs[b]
                code = 0
                for d in range(D):
                    code += ((va[d] + vb[d]) % q) * powq[d]
                row[b] = code
        mul = [[0] * V for _ in range(q)]
        for c in range(q):
            for a in range(V):
                va = vecs[a]
                code = 0
                for d in range(D):
                    code += ((c * va[d]) % q) * powq[d]
                mul[c][a] = code
    return V, vecs, add, mul


def span_set_exhaustive(rows_codes, S, q, add, mul):
    if len(S) == 0:
        return {0}
    if q == 2:
        span = [0]
        for idx in S:
            r = rows_codes[idx]
            span += [x ^ r for x in span]
        return set(span)
    span = [0]
    for idx in S:
        r = rows_codes[idx]
        new = []
        for c in range(q):
            mc = mul[c][r] if c else 0
            for x in span:
                new.append(add[x][mc])
        span = new
    return set(span)


def run_exhaustive_config(q, D, N, max_s):
    V, vecs, add, mul = precompute_span_tools(q, D)
    smax = min(max_s, N - 1)
    subsets = []
    for s in range(smax + 1):
        for S in itertools.combinations(range(N), s):
            Sset = set(S)
            outside = tuple(i for i in range(N) if i not in Sset)
            subsets.append((s, S, outside))

    stats = {
        s: {
            "matrices": 0,
            "pairs": 0,
            "bad": 0,
            "comparisons": 0,
            "violations": 0,
            "equalities": 0,
        }
        for s in range(smax + 1)
    }

    for rows in itertools.product(range(V), repeat=N):
        bad_by_s = [0] * (smax + 1)
        pair_by_s = [0] * (smax + 1)
        for s, S, outside in subsets:
            span = span_set_exhaustive(rows, S, q, add, mul)
            for i in outside:
                pair_by_s[s] += 1
                if rows[i] not in span:
                    bad_by_s[s] += 1
        for s in range(smax + 1):
            st = stats[s]
            pc = pair_by_s[s]
            bc = bad_by_s[s]
            st["matrices"] += 1
            st["pairs"] += pc
            st["bad"] += bc
            st["comparisons"] += 1
            if bc * (s + 1) > D * pc:
                st["violations"] += 1
            if bc * (s + 1) == D * pc:
                st["equalities"] += 1
    return stats


# ---------------------------------------------------------------------------
# Random and structured exact-enumeration tests
# ---------------------------------------------------------------------------

def gen_matrix(rng, q, D, N, mode):
    if mode == "uniform":
        return [tuple(rng.randrange(q) for _ in range(D)) for _ in range(N)]
    if mode == "zero_dup":
        rows = []
        for i in range(N):
            u = rng.random()
            if u < 0.35:
                rows.append(tuple([0] * D))
            elif u < 0.70 and i > 0:
                rows.append(rows[rng.randrange(i)])
            else:
                rows.append(tuple(rng.randrange(q) for _ in range(D)))
        return rows
    if mode == "lowrank":
        r = rng.choice([1, 2])
        base = [tuple(rng.randrange(q) for _ in range(D)) for _ in range(r)]
        rows = []
        for _ in range(N):
            coeffs = [rng.randrange(q) for _ in range(r)]
            v = [0] * D
            for c, b in zip(coeffs, base):
                if c:
                    for k in range(D):
                        v[k] = (v[k] + c * b[k]) % q
            rows.append(tuple(v))
        return rows
    if mode == "tie_pool":
        pool = [tuple([0] * D)]
        pool.append(tuple(rng.randrange(q) for _ in range(D)))
        pool.append(tuple(rng.randrange(q) for _ in range(D)))
        return [pool[rng.randrange(len(pool))] for _ in range(N)]
    raise ValueError("unknown mode")


def run_random_config(q, D, N, s_list, num_mats, seed, mode, subset_data):
    rng = random.Random(seed)
    stats = {
        s: {
            "matrices": 0,
            "pairs": 0,
            "bad": 0,
            "comparisons": 0,
            "violations": 0,
            "equalities": 0,
        }
        for s in s_list
    }
    for _ in range(num_mats):
        rows = gen_matrix(rng, q, D, N, mode)
        for s in s_list:
            bad = 0
            total = 0
            for S, outside in subset_data[(N, s)]:
                basis = build_basis([rows[j] for j in S], q, D)
                for i in outside:
                    total += 1
                    if not in_span_vec(rows[i], basis, q, D):
                        bad += 1
            st = stats[s]
            st["matrices"] += 1
            st["pairs"] += total
            st["bad"] += bad
            st["comparisons"] += 1
            if bad * (s + 1) > D * total:
                st["violations"] += 1
            if bad * (s + 1) == D * total:
                st["equalities"] += 1
    return stats


# ---------------------------------------------------------------------------
# Checks of proof ingredients / edge cases
# ---------------------------------------------------------------------------

def check_coloop_identity(seed=424242):
    """Verify sum_S bad(S) == sum_U coloops(U) on deterministic random mats."""
    rng = random.Random(seed)
    checks = 0
    mismatches = 0
    for q, D, N, num in [(2, 3, 4, 10), (3, 2, 4, 10), (3, 3, 3, 10), (2, 4, 4, 8)]:
        for _ in range(num):
            rows = [tuple(rng.randrange(q) for _ in range(D)) for _ in range(N)]
            for s in range(0, N):
                direct_bad = 0
                for S in itertools.combinations(range(N), s):
                    basis = build_basis([rows[j] for j in S], q, D)
                    for i in range(N):
                        if i not in S and not in_span_vec(rows[i], basis, q, D):
                            direct_bad += 1
                u_bad = 0
                for U in itertools.combinations(range(N), s + 1):
                    rU = rank_rows([rows[j] for j in U], q, D)
                    for i in U:
                        rest = [rows[j] for j in U if j != i]
                        if rank_rows(rest, q, D) < rU:
                            u_bad += 1
                checks += 1
                if direct_bad != u_bad:
                    mismatches += 1
    return checks, mismatches


def check_kernel_evaluation():
    checks = 0
    mismatches = 0
    for q in (2, 3, 5):
        for k in (1, 2, 3):
            total = 0
            zero = 0
            # First-coordinate functional is nonzero on F_q^k for k>=1.
            for vec in itertools.product(range(q), repeat=k):
                total += 1
                if vec[0] == 0:
                    zero += 1
            checks += 1
            if zero * q != total:
                mismatches += 1
    return checks, mismatches


def main():
    t0 = time.perf_counter()
    tee = Tee(OUT_PATH)

    def out(s=""):
        tee.write(s + "\n")

    out("Sample-complexity lemma verification: exact exhaustive and randomized checks")
    out("=" * 78)
    out("Command: python verify_sample_complexity.py")
    out("Python: " + platform.python_version() + " | Platform: " + platform.platform())
    out("Output file: verify_sample_complexity_output.txt")
    out("")

    # ------------------------------------------------------------------
    # 1. Exhaustive all-matrix enumeration
    # ------------------------------------------------------------------
    out("1. EXHAUSTIVE ALL-MATRIX ENUMERATION (every matrix, every S, every i)")
    out("-" * 78)

    exhaustive_configs = []
    # F_2: all N<=4, D<=4; plus N=5, D<=3.
    for N in range(1, 5):
        for D in range(1, 5):
            exhaustive_configs.append((2, D, N, 3))
    for D in range(1, 4):
        exhaustive_configs.append((2, D, 5, 3))
    # F_3: all N<=3, D<=3; plus N=4, D<=2; plus N=5, D=1.
    for N in range(1, 4):
        for D in range(1, 4):
            exhaustive_configs.append((3, D, N, 3))
    for D in range(1, 3):
        exhaustive_configs.append((3, D, 4, 3))
    exhaustive_configs.append((3, 1, 5, 3))

    header = (
        f"{'q':>2} {'N':>3} {'D':>3} {'s':>2} {'matrices':>10} "
        f"{'(S,i) pairs':>13} {'cmp':>7} {'viol':>5} {'eq_matrices':>11}"
    )
    out(header)
    out("-" * len(header))

    ex_total = {
        "matrices": 0,
        "pairs": 0,
        "comparisons": 0,
        "violations": 0,
        "equalities": 0,
    }
    equality_rows = []

    for q, D, N, max_s in exhaustive_configs:
        stats = run_exhaustive_config(q, D, N, max_s)
        for s in sorted(stats):
            st = stats[s]
            out(
                f"{q:>2} {N:>3} {D:>3} {s:>2} {st['matrices']:>10} "
                f"{st['pairs']:>13} {st['comparisons']:>7} "
                f"{st['violations']:>5} {st['equalities']:>11}"
            )
            ex_total["matrices"] += st["matrices"]
            ex_total["pairs"] += st["pairs"]
            ex_total["comparisons"] += st["comparisons"]
            ex_total["violations"] += st["violations"]
            ex_total["equalities"] += st["equalities"]
            if st["equalities"]:
                equality_rows.append((q, N, D, s, st["matrices"], st["equalities"]))

    out("-" * len(header))
    out(
        "EXHAUSTIVE TOTALS: matrix-checks="
        f"{ex_total['matrices']} (matrix,s) inequality comparisons="
        f"{ex_total['comparisons']} (S,i) membership tests={ex_total['pairs']} "
        f"violations={ex_total['violations']} equality matrix-checks={ex_total['equalities']}"
    )
    out("Equality rows (only where exact p == D/(s+1)):")
    if not equality_rows:
        out("  none")
    else:
        eq_case_counts = {}
        all_eq_classified = True
        for q, N, D, s, mats, eq in equality_rows:
            k = s + 1
            if k < D:
                cond = "UNEXPECTED(k<D)"
                all_eq_classified = False
            elif k == D and k == N:
                cond = "k=D=N: invertible square matrix"
            elif k == D and k < N:
                cond = "k=D<N: full-spark/MDS (all rows nonzero, every D-subset independent)"
            elif k == N and k > D:
                cond = "s=N-1, k=N>D: exactly D nonzero independent rows + N-D zero rows"
            else:
                cond = "UNEXPECTED(D<k<N)"
                all_eq_classified = False
            eq_case_counts[cond] = eq_case_counts.get(cond, 0) + eq
            out(
                f"  q={q} N={N} D={D} s={s}: {eq} of {mats} matrices "
                f"[{cond}]"
            )
        out("Equality case breakdown (matrix-checks):")
        for cond in sorted(eq_case_counts):
            out(f"  {cond}: {eq_case_counts[cond]}")
        out(f"All equality rows fall in the characterized cases: {all_eq_classified}")
    out("")

    # ------------------------------------------------------------------
    # 2. Random larger matrices and structured matrices
    # ------------------------------------------------------------------
    out("2. SEEDED RANDOM / STRUCTURED EXACT SUBSET-ENUMERATION TESTS")
    out("-" * 78)

    random_configs = [
        # q, D, N, s_list, num_mats, seed, mode
        (2, 5, 8, list(range(8)), 40, 1001, "uniform"),
        (3, 5, 8, list(range(8)), 40, 1002, "uniform"),
        (2, 6, 10, list(range(10)), 12, 1003, "uniform"),
        (3, 6, 10, [2, 3, 4, 5, 6], 12, 1004, "uniform"),
        (5, 4, 7, list(range(7)), 30, 1005, "uniform"),
        (2, 8, 4, list(range(4)), 30, 1006, "uniform"),       # D > N
        (3, 7, 5, list(range(5)), 30, 1007, "uniform"),       # D > N
        (2, 5, 10, [1, 2, 3, 4, 5], 20, 1008, "zero_dup"),
        (3, 5, 9, [1, 2, 3, 4], 20, 1009, "lowrank"),
        (3, 6, 8, [1, 2, 3, 4], 20, 1010, "tie_pool"),
    ]

    # Precompute subset/outside lists for all needed (N,s).
    subset_data = {}
    for q, D, N, s_list, num_mats, seed, mode in random_configs:
        for s in s_list:
            subset_data[(N, s)] = get_subset_data(N, s)

    rnd_total = {
        "matrix_s_checks": 0,
        "pairs": 0,
        "comparisons": 0,
        "violations": 0,
        "equalities": 0,
    }
    out(
        f"{'q':>2} {'D':>3} {'N':>3} {'mode':>9} {'seed':>5} {'s-list':>18} "
        f"{'mats':>5} {'pairs':>9} {'viol':>5} {'eq':>3}"
    )
    out("-" * 78)
    for q, D, N, s_list, num_mats, seed, mode in random_configs:
        stats = run_random_config(
            q, D, N, s_list, num_mats, seed, mode, subset_data
        )
        pairs = sum(st["pairs"] for st in stats.values())
        violations = sum(st["violations"] for st in stats.values())
        equalities = sum(st["equalities"] for st in stats.values())
        comps = sum(st["comparisons"] for st in stats.values())
        rnd_total["matrix_s_checks"] += comps
        rnd_total["pairs"] += pairs
        rnd_total["comparisons"] += comps
        rnd_total["violations"] += violations
        rnd_total["equalities"] += equalities
        out(
            f"{q:>2} {D:>3} {N:>3} {mode:>9} {seed:>5} {str(s_list):>18} "
            f"{num_mats:>5} {pairs:>9} {violations:>5} {equalities:>3}"
        )
    out("-" * 78)
    out(
        "RANDOM/STRUCTURED TOTALS: (matrix,s) comparisons="
        f"{rnd_total['comparisons']} exact (S,i) tests={rnd_total['pairs']} "
        f"violations={rnd_total['violations']} equalities={rnd_total['equalities']}"
    )
    out("")

    # ------------------------------------------------------------------
    # 3. Explicit edge-case matrices
    # ------------------------------------------------------------------
    out("3. EXPLICIT EDGE-CASE MATRICES (exact rational probabilities)")
    out("-" * 78)

    edge_matrices = [
        ("all_zero_q3_D3_N6", 3, 3, [(0, 0, 0)] * 6, [0, 1, 2, 3, 4]),
        ("one_nonzero_mixed_zero_q2_D2_N5", 2, 2,
         [(1, 0), (0, 0), (0, 0), (0, 0), (0, 0)], [0, 1, 2, 3]),
        ("duplicate_and_zero_q2_D2_N4", 2, 2,
         [(1, 0), (1, 0), (0, 1), (0, 0)], [0, 1, 2, 3]),
        ("D_gt_N_independent_q2_D5_N3", 2, 5,
         [(1, 0, 0, 0, 0), (0, 1, 0, 0, 0), (0, 0, 1, 0, 0)], [0, 1, 2]),
        ("square_identity_equality_q3_D4_N4", 3, 4,
         [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)], [0, 1, 2, 3]),
        ("full_spark_4cap_equality_q2_D3_N4", 2, 3,
         [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 1)], [0, 1, 2]),
        ("D1_all_nonzero_q3_D1_N5", 3, 1,
         [(1,)] * 5, [0, 1, 2, 3, 4]),
        ("D1_all_zero_q3_D1_N3", 3, 1,
         [(0,)] * 3, [0, 1, 2]),
        ("s_eq_N_minus_1_q2_D4_N5", 2, 4,
         [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1),
          (1, 0, 0, 0)], [0, 1, 2, 3, 4]),
    ]

    edge_subset_data = {}
    for name, q, D, rows, s_list in edge_matrices:
        N = len(rows)
        for s in s_list:
            if s <= N - 1 and (N, s) not in edge_subset_data:
                edge_subset_data[(N, s)] = get_subset_data(N, s)

    out(
        f"{'matrix':>36} {'q':>2} {'D':>2} {'N':>2} {'s':>2} "
        f"{'exact bad/total':>16} {'exact p':>10} {'D/(s+1)':>10} {'status':>10}"
    )
    out("-" * 104)
    edge_violations = 0
    edge_equalities = 0
    edge_pairs = 0
    edge_comparisons = 0
    for name, q, D, rows, s_list in edge_matrices:
        N = len(rows)
        probs = matrix_exact_probs(rows, q, D, s_list, edge_subset_data)
        for s in s_list:
            if s > N - 1:
                continue
            bad, total = probs[s]
            edge_pairs += total
            edge_comparisons += 1
            lhs = bad * (s + 1)
            rhs = D * total
            if lhs > rhs:
                status = "VIOLATION"
                edge_violations += 1
            elif lhs == rhs:
                status = "EQUALITY"
                edge_equalities += 1
            else:
                status = "strict<"
            out(
                f"{name:>36} {q:>2} {D:>2} {N:>2} {s:>2} "
                f"{str(bad) + '/' + str(total):>16} {bad/total:>10.6f} "
                f"{D/(s+1):>10.6f} {status:>10}"
            )
    out("-" * 104)
    out(
        f"EDGE TOTALS: comparisons={edge_comparisons} exact (S,i) tests={edge_pairs} "
        f"violations={edge_violations} equalities={edge_equalities}"
    )
    out("")

    # ------------------------------------------------------------------
    # 4. Coloop / (U, designated row) identity check
    # ------------------------------------------------------------------
    out("4. PROOF-STEP IDENTITY: direct bad(S,i) count == coloop count over U")
    out("-" * 78)
    c_checks, c_mismatches = check_coloop_identity()
    out(
        f"Deterministic (matrix,s) checks of sum_S bad(S) == sum_U #coloops(U): "
        f"checks={c_checks} mismatches={c_mismatches}"
    )
    out("")

    # ------------------------------------------------------------------
    # 5. Kernel evaluation functional check
    # ------------------------------------------------------------------
    out("5. RANDOM KERNEL VECTOR EVALUATION CHECK")
    out("-" * 78)
    k_checks, k_mismatches = check_kernel_evaluation()
    out(
        "Uniform vector in F_q^k, nonzero first-coordinate functional: "
        f"Pr[evaluation=0]==1/q checked for q in {{2,3,5}}, k in {{1,2,3}}: "
        f"checks={k_checks} mismatches={k_mismatches}"
    )
    out("")

    # ------------------------------------------------------------------
    # 6. Adaptive dictionary counterexample
    # ------------------------------------------------------------------
    out("6. ADAPTIVE DICTIONARY COUNTEREXAMPLE (naive bound does not apply)")
    out("-" * 78)
    N_adapt, s_adapt, D_adapt, q_adapt = 4, 1, 1, 2
    total_pairs = 0
    bad_pairs = 0
    for S in itertools.combinations(range(N_adapt), s_adapt):
        # Dictionary chosen AFTER seeing S: rows are 0 on S and 1 outside S.
        rows = [tuple([0]) if j in S else tuple([1]) for j in range(N_adapt)]
        for i in range(N_adapt):
            if i in S:
                continue
            total_pairs += 1
            basis = build_basis([rows[j] for j in S], q_adapt, D_adapt)
            if not in_span_vec(rows[i], basis, q_adapt, D_adapt):
                bad_pairs += 1
    out(
        f"N={N_adapt}, s={s_adapt}, D={D_adapt} over F_{q_adapt}; for each S choose "
        f"dictionary with a_j=0 (j in S), a_j=e_1 (j outside S)."
    )
    out(
        f"Exact adaptive failure: {bad_pairs}/{total_pairs} = "
        f"{bad_pairs/total_pairs:.6f}; non-adaptive bound D/(s+1)="
        f"{D_adapt/(s_adapt+1):.6f}. Violation of naive bound: "
        f"{bad_pairs*(s_adapt+1) > D_adapt*total_pairs}"
    )
    out("")

    # ------------------------------------------------------------------
    # Grand totals and runtime
    # ------------------------------------------------------------------
    total_violations = (
        ex_total["violations"] + rnd_total["violations"] + edge_violations
    )
    out("GRAND SUMMARY")
    out("-" * 78)
    ex_distinct = sum(q ** (D * N) for q, D, N, _ in exhaustive_configs)
    rnd_distinct = sum(cfg[4] for cfg in random_configs)
    out(
        f"Exhaustive: distinct matrices={ex_distinct}, (matrix,s) comparisons="
        f"{ex_total['comparisons']}, (S,i) membership tests={ex_total['pairs']}, "
        f"violations={ex_total['violations']}, equality comparisons="
        f"{ex_total['equalities']}"
    )
    out(
        f"Random/structured: distinct matrices={rnd_distinct}, "
        f"(matrix,s) comparisons={rnd_total['comparisons']}, "
        f"(S,i) membership tests={rnd_total['pairs']}, violations="
        f"{rnd_total['violations']}, equality comparisons={rnd_total['equalities']}"
    )
    out(
        f"Explicit edge cases: distinct matrices={len(edge_matrices)}, "
        f"comparisons={edge_comparisons}, (S,i) tests={edge_pairs}, "
        f"violations={edge_violations}, equalities={edge_equalities}"
    )
    out(
        f"Coloop identity checks={c_checks} (mismatches={c_mismatches}); "
        f"kernel-evaluation checks={k_checks} (mismatches={k_mismatches})"
    )
    out(
        f"TOTAL VIOLATIONS of Pr <= D/(s+1): {total_violations} "
        f"(adaptive counterexample is separate by design)"
    )
    out("")

    runtime = time.perf_counter() - t0
    out(f"Runtime seconds: {runtime:.3f}")
    tee.flush()
    tee.close()


if __name__ == "__main__":
    main()
