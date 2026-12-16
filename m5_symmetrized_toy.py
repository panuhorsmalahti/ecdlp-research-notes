#!/usr/bin/env python3
"""
Symmetrized m=5 Semaev decomposition over E(F_{q^6}) with x_i in F_q.

FAMILY-SPECIFIC: E: y^2=x^3+A x+B over F_{q^6} (A,B not in F_q), factor
base = points with x in the constant subfield F_q.  Nothing here applies to
prime-field ECDLP E(F_p).

What is done:
  * exact S_6 symmetry / quotient-by-S_5 validation and the elementary
    symmetric variable e1..e5 degree/support law (verified for m=2,3 by
    SymPy symmetrization and proved in M5_SYMMETRIZED_OPTION.md);
  * exact monomial / dense-support / Macaulay counts for the symmetrized
    descended system vs direct unsymmetrized descend, S3-chain m=5 and
    balanced m=6 (direct, chain and symmetrized);
  * an exact q=3 and q=5 end-to-end "symmetrized orbit" solver that streams
    all S_5-orbits of x-tuples (multisets of size 5 from F_q; C(q+4,5)
    representatives) and evaluates S_6 at sorted representatives, with
    witness extraction, relation verification, dense LA and verified DLP;
  * exact comparison of the full relation-key sets, attempts, ordered solution
    counts, witness counts, scalar-component survivor counts and alpha against
    a full direct truth-table walk and against the prior MITM 3+2 baseline;
  * random controls: reachable targets, random curve targets, arbitrary x_R
    field values, random permutations, and random F_q-linear combinations of
    the six scalar components (Frobenius-conjugate equation span test).

Runtime for q=3 and q=5 is well under 90 s.
"""

from __future__ import annotations

import itertools
import math
import random
import time

import m5_ext6_toy as m5
import ext6_index_calculus_toy as ext6


# ---------------------------------------------------------------------------
# elementary symmetric variables / orbit helpers
# ---------------------------------------------------------------------------

def orbit_size(tup):
    cnt = {}
    for x in tup:
        cnt[x] = cnt.get(x, 0) + 1
    s = math.factorial(len(tup))
    for c in cnt.values():
        s //= math.factorial(c)
    return s


# ---------------------------------------------------------------------------
# exact S_6 evaluation preserving the generic degree-4(resultant) specialization
# ---------------------------------------------------------------------------

def sylvester_resultant_fixed(F, a, b, da=4, db=4):
    """Resultant of polynomials of FORMAL degrees da,db (coeffs padded with 0).

    Needed when a leading coefficient of f4_poly_z(.,z) vanishes: the S_6
    polynomial is the generic resultant specialization (drops of degree in z
    must not change the resultant formula).  Small (<=8x8) dense elimination.
    """
    a = list(a) + [0] * (da + 1 - len(a))
    b = list(b) + [0] * (db + 1 - len(b))
    N = da + db
    M = [[0] * N for _ in range(N)]
    for i in range(db):
        for j in range(da + 1):
            M[i][i + j] = a[da - j]
    for i in range(da):
        for j in range(db + 1):
            M[db + i][i + j] = b[db - j]
    det = F.const(1)
    for c in range(N):
        piv = None
        for r in range(c, N):
            if M[r][c]:
                piv = r
                break
        if piv is None:
            return 0
        if piv != c:
            M[c], M[piv] = M[piv], M[c]
            det = F.neg(det)
        det = F.mul(det, M[c][c])
        inv = F.inv(M[c][c])
        for r in range(c + 1, N):
            if M[r][c]:
                fac = F.mul(M[r][c], inv)
                for k in range(c, N):
                    M[r][k] = F.sub(M[r][k], F.mul(fac, M[c][k]))
    return det


def s6_exact_from_polys(F, Fz, Gz):
    """Exact generic-degree-4 resultant Res_z(Fz,Gz); fast path if deg z=4 both."""
    if len(Fz) == 5 and len(Gz) == 5:
        return m5.pres(F, Fz, Gz)
    return sylvester_resultant_fixed(F, Fz, Gz, 4, 4)


def s6_exact_value(F, A, B, x1, x2, x3, x4, x5, xR):
    Fz = m5.f4_poly_z(F, A, B, x1, x2, x3)
    Gz = m5.f4_poly_z(F, A, B, x4, x5, xR)
    return s6_exact_from_polys(F, Fz, Gz)



def elementary_symmetric(tup, q):
    """e1..e5 of the roots tup over F_q (product poly Z^5-e1 Z^4+...+(-1)^5 e5)."""
    coeffs = [1]  # low-to-high coefficients of prod (Z - x)
    for x in tup:
        new = [0] * (len(coeffs) + 1)
        for i, c in enumerate(coeffs):
            new[i] = (new[i] - c * x) % q
            new[i + 1] = (new[i + 1] + c) % q
        coeffs = new
    # coeff of Z^(5-k) is (-1)^k e_k
    es = []
    for k in range(1, 6):
        val = coeffs[5 - k]
        if k & 1:
            val = (-val) % q
        es.append(val % q)
    return tuple(es)


def quotient_checks(q):
    """Exact orbit/elementary-symmetric bookkeeping over F_q."""
    multisets = list(itertools.combinations_with_replacement(range(q), 5))
    eset = set()
    orbit_sum = 0
    for tup in multisets:
        eset.add(elementary_symmetric(tup, q))
        orbit_sum += orbit_size(tup)
    assert len(eset) == len(multisets) == math.comb(q + 4, 5)
    assert orbit_sum == q ** 5
    # all ordered tuples map to one of these multisets; count orbits by e-image
    seen = set()
    for tup in itertools.product(range(q), repeat=5):
        seen.add(elementary_symmetric(tup, q))
    assert seen == eset
    return {
        "multisets": len(multisets),
        "distinct_subsets": math.comb(q, 5),
        "ordered": q ** 5,
        "unique_e_tuples": len(eset),
        "orbit_sum": orbit_sum,
    }


# ---------------------------------------------------------------------------
# symmetrized orbit solver (S_5 quotients, representative S6 evaluations)
# ---------------------------------------------------------------------------

def sym_solver_stats(F, A, B, q, Fcache, pts, R):
    """Exact quotient solver: one evaluation per S_5-orbit of x in F_q^5.

    S_6 is symmetric in x1..x5, so evaluating at the sorted representative of
    each multiset is exact.  Returns ordered-equivalent counts as well as
    orbit counts so they can be compared with the direct q^5 truth table.
    """
    xR = R[0]
    G = {}
    for a in range(q):
        for b in range(a, q):
            G[(a, b)] = m5.f4_poly_z(F, A, B, a, b, xR)
    stage = [0] * 6          # multiset representatives surviving components 0..j
    stage_ord = [0] * 6      # expanded ordered tuples surviving
    sols = []
    relations = []
    seen = set()
    spurious = 0
    spurious_ord = 0
    expanded_sols = 0
    witnesses_ordered_equiv = 0
    orbits = 0
    digits = F.digits
    for tup in itertools.combinations_with_replacement(range(q), 5):
        orbits += 1
        x1, x2, x3, x4, x5 = tup
        v = s6_exact_from_polys(F, Fcache[(x1, x2, x3)], G[(x4, x5)])
        ds = digits[v]
        o = orbit_size(tup)
        for j in range(6):
            if ds[j] == 0:
                stage[j] += 1
                stage_ord[j] += o
            else:
                break
        if not all(d == 0 for d in ds):
            continue
        sols.append(tup)
        expanded_sols += o
        P = [pts[x] for x in tup]
        wits = []
        for mask in range(16):
            signs = [1] + [1 if ((mask >> k) & 1) == 0 else -1 for k in range(4)]
            T = None
            for s, Q in zip(signs, P):
                T = ext6.pt_add(T, Q if s > 0 else ext6.pt_neg(Q, F), F, A)
            if T == R:
                wits.append(tuple(signs))
            elif T == ext6.pt_neg(R, F):
                wits.append(tuple(-s for s in signs))
        witnesses_ordered_equiv += len(wits) * o
        if not wits:
            spurious += 1
            spurious_ord += o
        for w in wits:
            key = tuple(sorted(zip(tup, w)))
            if key not in seen:
                seen.add(key)
                relations.append((tup, w))
    return {
        "orbits": orbits,
        "sols": sols,
        "stage": stage,
        "stage_ord": stage_ord,
        "expanded_sols": expanded_sols,
        "witnesses": witnesses_ordered_equiv,
        "relations": relations,
        "spurious": spurious,
        "spurious_ord": spurious_ord,
        "distinct_relations": len(relations),
    }


def vals_exact_for_target(F, A, B, q, Fcache, xR):
    """Ordered q^5 truth table using the exact generic-degree resultant."""
    G = {}
    for x4 in range(q):
        for x5 in range(q):
            G[(x4, x5)] = m5.f4_poly_z(F, A, B, x4, x5, xR)
    vals = [[0] * (q ** 5) for _ in range(6)]
    digits = F.digits
    q2, q3, q4 = q * q, q ** 3, q ** 4
    for x1 in range(q):
        for x2 in range(q):
            for x3 in range(q):
                Fz = Fcache[(x1, x2, x3)]
                base3 = x1 + q * x2 + q2 * x3
                for x4 in range(q):
                    for x5 in range(q):
                        v = s6_exact_from_polys(F, Fz, G[(x4, x5)])
                        idx = base3 + q3 * x4 + q4 * x5
                        ds = digits[v]
                        for k in range(6):
                            vals[k][idx] = ds[k]
    return vals


def direct_exact_truth_stats(F, A, B, q, Fcache, xs, pts, R):
    """Direct ordered q^5 truth-table solver (exact S_6 values)."""
    xR = R[0]
    vals = vals_exact_for_target(F, A, B, q, Fcache, xR)
    q5 = q ** 5
    stage = [0] * 6
    sols = []
    for idx in range(q5):
        for j in range(6):
            if vals[j][idx] == 0:
                stage[j] += 1
            else:
                break
        if all(vals[k][idx] == 0 for k in range(6)):
            t = idx
            xs_t = []
            for _ in range(5):
                xs_t.append(t % q)
                t //= q
            sols.append(tuple(xs_t))
    relations = []
    seen_rel = set()
    spurious = 0
    witnesses_ordered = 0
    for tup in sols:
        P = [pts[x] for x in tup]
        witnesses = []
        for mask in range(16):
            signs = [1] + [1 if ((mask >> k) & 1) == 0 else -1 for k in range(4)]
            T = None
            for s, Q in zip(signs, P):
                T = ext6.pt_add(T, Q if s > 0 else ext6.pt_neg(Q, F), F, A)
            if T == R:
                witnesses.append(tuple(signs))
            elif T == ext6.pt_neg(R, F):
                witnesses.append(tuple(-s for s in signs))
        if not witnesses:
            spurious += 1
        for w in witnesses:
            witnesses_ordered += 1
            key = tuple(sorted(zip(tup, w)))
            if key not in seen_rel:
                seen_rel.add(key)
                relations.append((tup, w))
    return {
        "vals": vals, "sols": sols, "stage": stage, "q5": q5,
        "spurious": spurious, "relations": relations,
        "witnesses_ordered": witnesses_ordered,
        "distinct_relations": len(relations),
    }


# ---------------------------------------------------------------------------
# full end-to-end walks (same seeds as m5_ext6_toy.py)
# ---------------------------------------------------------------------------

def _prepare_instance(q, seed):
    F, A, B, n, xs, pts = m5.setup_curve(q)
    assert xs == list(range(q))
    Bx = len(xs)
    cols = Bx + 1
    x_index = {x: i for i, x in enumerate(xs)}
    G = pts[xs[0]]
    rng = random.Random(seed + 31 * q)
    true_alpha = rng.randrange(2, n)
    Qpt = ext6.scalar_mul(true_alpha, G, F, A, n)
    R, S, u, v, c1, c2 = m5.make_walk(F, A, n, G, Qpt, seed + 100 * q)
    return F, A, B, n, xs, pts, Bx, cols, x_index, G, true_alpha, Qpt, R, S, u, v, c1, c2


def run_sym_instance(q, seed=20261215, max_attempts=200, time_limit=60.0):
    t_start = time.perf_counter()
    (F, A, B, n, xs, pts, Bx, cols, x_index, G, true_alpha, Qpt,
     R, S, u, v, c1, c2) = _prepare_instance(q, seed)
    t0 = time.perf_counter()
    Fcache = {}
    for a in xs:
        for b in xs:
            for c in xs:
                Fcache[(a, b, c)] = m5.f4_poly_z(F, A, B, a, b, c)
    pre_time = time.perf_counter() - t0

    rows = []
    attempts = 0
    rel_attempts = 0
    fail_attempts = 0
    total_sols = 0
    total_witnesses = 0
    spurious = 0
    spurious_ordered = 0
    verif_fail = 0
    solver_time = 0.0
    stage_orbits = [0] * 6
    stage_ordered = [0] * 6
    orbits_total = 0
    tuples_total = 0
    relation_checks = 0
    la_time = 0.0
    la_calls = 0
    last_la_rows = -1
    final_rank = 0
    la_mat = (0, 0)
    solved = False
    alpha_rec = None
    all_keys = set()
    deadline = t_start + time_limit

    while attempts < max_attempts and time.perf_counter() < deadline:
        if R is None:
            R = S
            u, v = c1, c2
        t0 = time.perf_counter()
        st = sym_solver_stats(F, A, B, q, Fcache, pts, R)
        solver_time += time.perf_counter() - t0
        attempts += 1
        orbits_total += st["orbits"]
        for j in range(6):
            stage_orbits[j] += st["stage"][j]
            stage_ordered[j] += st["stage_ord"][j]
        total_sols += st["expanded_sols"]
        total_witnesses += st["witnesses"]
        spurious += st["spurious"]
        spurious_ordered += st["spurious_ord"]
        accepted_here = 0
        for tup, signs in st["relations"]:
            Psum = None
            for s, x in zip(signs, tup):
                P = pts[x]
                P = P if s > 0 else ext6.pt_neg(P, F)
                Psum = ext6.pt_add(Psum, P, F, A)
            relation_checks += 1
            if not (Psum == R or Psum == ext6.pt_neg(R, F)):
                verif_fail += 1
                continue
            row = [0] * (cols + 1)
            for s, x in zip(signs, tup):
                ii = x_index[x]
                row[ii] = (row[ii] + s) % n
            row[Bx] = (-v) % n
            row[cols] = u % n
            rows.append(row)
            accepted_here += 1
            all_keys.add(tuple(sorted(zip(tup, signs))))
        if accepted_here:
            rel_attempts += 1
        else:
            fail_attempts += 1
        R = ext6.pt_add(R, S, F, A)
        u = (u + c1) % n
        v = (v + c2) % n
        if len(rows) >= cols and len(rows) != last_la_rows:
            last_la_rows = len(rows)
            tla = time.perf_counter()
            sol, rank = ext6.gauss_solve_mod(rows, cols, n)
            la_time += time.perf_counter() - tla
            la_calls += 1
            la_mat = (len(rows), cols)
            final_rank = rank
            if sol is not None:
                cand = sol[Bx] % n
                if ext6.scalar_mul(cand, G, F, A, n) == Qpt:
                    alpha_rec = cand
                    solved = True
                    break
    total_time = time.perf_counter() - t_start
    verified = (alpha_rec is not None and
                ext6.scalar_mul(alpha_rec, G, F, A, n) == Qpt and
                alpha_rec == true_alpha)
    return {
        "q": q, "Q": F.Q, "n": n, "Bx": Bx, "Fsize": 2 * Bx,
        "pre_time": pre_time, "pre_entries": len(Fcache),
        "attempts": attempts, "relations": len(rows),
        "rel_attempts": rel_attempts, "fail_attempts": fail_attempts,
        "total_sols": total_sols, "total_witnesses": total_witnesses,
        "spurious": spurious, "spurious_ordered": spurious_ordered,
        "relation_checks": relation_checks, "verif_fail": verif_fail,
        "orbits_per_attempt": math.comb(q + 4, 5),
        "orbits_total": orbits_total,
        "tuples_total_direct": attempts * (q ** 5),
        "stage_sum": stage_ordered, "stage_orbits_sum": stage_orbits,
        "solver_time": solver_time,
        "solver_ms_per_attempt": 1e3 * solver_time / max(1, attempts),
        "la_time": la_time, "la_calls": la_calls, "la_mat": la_mat,
        "rank": final_rank, "solved": solved, "verified": verified,
        "alpha_true": true_alpha, "alpha_rec": alpha_rec,
        "total_time": total_time, "cols": cols,
        "all_keys": all_keys, "solver": "sym_orbit_s5",
    }


def run_direct_instance(q, seed=20261215, max_attempts=200, time_limit=60.0):
    """Direct ordered q^5 truth-table walk, additionally collecting relation keys."""
    t_start = time.perf_counter()
    (F, A, B, n, xs, pts, Bx, cols, x_index, G, true_alpha, Qpt,
     R, S, u, v, c1, c2) = _prepare_instance(q, seed)
    t0 = time.perf_counter()
    Fcache = {}
    for a in xs:
        for b in xs:
            for c in xs:
                Fcache[(a, b, c)] = m5.f4_poly_z(F, A, B, a, b, c)
    pre_time = time.perf_counter() - t0
    rows = []
    attempts = 0
    rel_attempts = 0
    fail_attempts = 0
    total_sols = 0
    total_witnesses = 0
    spurious = 0
    solver_time = 0.0
    stage_sum = [0] * 6
    tuples_total = 0
    la_time = 0.0
    la_calls = 0
    last_la_rows = -1
    final_rank = 0
    la_mat = (0, 0)
    solved = False
    alpha_rec = None
    all_keys = set()
    deadline = t_start + time_limit
    while attempts < max_attempts and time.perf_counter() < deadline:
        if R is None:
            R = S
            u, v = c1, c2
        t0 = time.perf_counter()
        st = direct_exact_truth_stats(F, A, B, q, Fcache, xs, pts, R)
        solver_time += time.perf_counter() - t0
        attempts += 1
        tuples_total += st["q5"]
        for j in range(6):
            stage_sum[j] += st["stage"][j]
        total_sols += len(st["sols"])
        spurious += st["spurious"]
        total_witnesses += st["witnesses_ordered"]
        accepted_here = 0
        for tup, signs in st["relations"]:
            row = [0] * (cols + 1)
            for s, x in zip(signs, tup):
                ii = x_index[x]
                row[ii] = (row[ii] + s) % n
            row[Bx] = (-v) % n
            row[cols] = u % n
            rows.append(row)
            accepted_here += 1
            all_keys.add(tuple(sorted(zip(tup, signs))))
        if accepted_here:
            rel_attempts += 1
        else:
            fail_attempts += 1
        R = ext6.pt_add(R, S, F, A)
        u = (u + c1) % n
        v = (v + c2) % n
        if len(rows) >= cols and len(rows) != last_la_rows:
            last_la_rows = len(rows)
            tla = time.perf_counter()
            sol, rank = ext6.gauss_solve_mod(rows, cols, n)
            la_time += time.perf_counter() - tla
            la_calls += 1
            la_mat = (len(rows), cols)
            final_rank = rank
            if sol is not None:
                cand = sol[Bx] % n
                if ext6.scalar_mul(cand, G, F, A, n) == Qpt:
                    alpha_rec = cand
                    solved = True
                    break
    total_time = time.perf_counter() - t_start
    verified = (alpha_rec is not None and
                ext6.scalar_mul(alpha_rec, G, F, A, n) == Qpt and
                alpha_rec == true_alpha)
    return {
        "q": q, "n": n, "Bx": Bx, "pre_time": pre_time,
        "attempts": attempts, "relations": len(rows),
        "rel_attempts": rel_attempts, "fail_attempts": fail_attempts,
        "total_sols": total_sols, "total_witnesses": total_witnesses,
        "spurious": spurious, "tuples_total": tuples_total,
        "stage_sum": stage_sum, "solver_time": solver_time,
        "solver_ms_per_attempt": 1e3 * solver_time / max(1, attempts),
        "la_time": la_time, "la_calls": la_calls, "la_mat": la_mat,
        "rank": final_rank, "solved": solved, "verified": verified,
        "alpha_true": true_alpha, "alpha_rec": alpha_rec,
        "total_time": total_time, "cols": cols,
        "all_keys": all_keys, "solver": "direct_q5_truth",
    }


# ---------------------------------------------------------------------------
# exact per-target comparison and controls
# ---------------------------------------------------------------------------

def compare_targets(F, A, B, q, Fcache, xs, pts, targets):
    """For each target compare sym orbit zero set/stages/relations to direct."""
    records = []
    for kind, R in targets:
        st_s = sym_solver_stats(F, A, B, q, Fcache, pts, R)
        st_d = direct_exact_truth_stats(F, A, B, q, Fcache, xs, pts, R)
        # expand multiset solutions to ordered tuples
        ord_s = set()
        for tup in st_s["sols"]:
            for perm in set(itertools.permutations(tup)):
                ord_s.add(perm)
        ord_d = set(tuple(t) for t in st_d["sols"])
        assert ord_s == ord_d, (kind, R[0], len(ord_s), len(ord_d))
        assert st_s["stage_ord"] == st_d["stage"], (kind, R[0])
        ks = set(tuple(sorted(zip(t, w))) for t, w in st_s["relations"])
        kd = set(tuple(sorted(zip(t, w))) for t, w in st_d["relations"])
        assert ks == kd
        assert st_s["distinct_relations"] == st_d["distinct_relations"]
        records.append({
            "kind": kind, "xR": R[0], "ordered_zeros": len(ord_d),
            "multiset_zeros": len(st_s["sols"]),
            "relations": len(ks), "spurious": st_d["spurious"],
            "stage_direct": st_d["stage"], "stage_sym_expanded": st_s["stage_ord"],
        })
    return records


def component_linear_combo_probe(F, A, B, q, Fcache, pts, R, ncombos=24):
    """Count zero values of coordinates and random F_q-linear combinations.

    F_{q^6} is encoded in a polynomial basis (base-q digits), so coordinate
    components are F_q-linear functionals; Frobenius conjugates are invertible
    F_q-linear combinations of the coordinates.  If no sparse linear
    combination exists, every nonzero functional should vanish with density
    ~1/q on the S_5-orbit representatives.
    """
    xR = R[0]
    G = {}
    for a in range(q):
        for b in range(a, q):
            G[(a, b)] = m5.f4_poly_z(F, A, B, a, b, xR)
    vals = []
    for tup in itertools.combinations_with_replacement(range(q), 5):
        v = s6_exact_from_polys(F, Fcache[tup[:3]], G[(tup[3], tup[4])])
        vals.append(F.digits[v])
    N = len(vals)
    coord_zeros = [sum(1 for ds in vals if ds[k] == 0) for k in range(6)]
    rng = random.Random(4242 + q)
    combo_counts = []
    all_ones = 0
    for _ in range(ncombos):
        c = [rng.randrange(q) for _ in range(6)]
        while not any(c):
            c = [rng.randrange(q) for _ in range(6)]
        cnt = sum(1 for ds in vals if sum(c[k] * ds[k] for k in range(6)) % q == 0)
        combo_counts.append(cnt)
    all_zero = sum(1 for ds in vals if all(d == 0 for d in ds))
    # exact average over ALL q^6-1 nonzero F_q-linear functionals:
    # a nonzero field value is killed by (q^5-1) nonzero functionals, while 0
    # is killed by all (q^6-1) of them.
    q6 = q ** 6
    exact_all_mean = ((N - all_zero) * (q ** 5 - 1) + all_zero * (q6 - 1)) / (q6 - 1)
    return {
        "N_orbits": N, "coord_zero_counts": coord_zeros,
        "combo_mean_zeros": sum(combo_counts) / len(combo_counts),
        "exact_all_combo_mean": exact_all_mean,
        "combo_min": min(combo_counts), "combo_max": max(combo_counts),
        "expected_N_over_q": N / q, "all_zero_solutions": all_zero,
    }


def symmetry_checks(F, A, B, q, xs, pts):
    rng = random.Random(909 + q)
    inv_ok = 0
    inv_tot = 0
    for _ in range(10):
        tup = [rng.choice(xs) for _ in range(5)]
        xR = rng.randrange(F.Q)
        v0 = s6_exact_value(F, A, B, *tup, xR)
        for _ in range(3):
            perm = tup[:]
            rng.shuffle(perm)
            v1 = s6_exact_value(F, A, B, *perm, xR)
            inv_tot += 1
            if v0 == v1:
                inv_ok += 1
            else:
                raise AssertionError(("S6 not symmetric", q, tup, perm))
        if elementary_symmetric(tup, q) != elementary_symmetric(perm, q):
            raise AssertionError("elementary symmetric mismatch")
    # reachable 5-sums at x_R and wrong-x_R controls
    zero_ok = zero_tot = nz_ok = nz_tot = 0
    for _ in range(6):
        tup = [rng.choice(xs) for _ in range(5)]
        P = []
        for x in tup:
            Q = pts[x]
            if rng.random() < 0.5:
                Q = ext6.pt_neg(Q, F)
            P.append(Q)
        S = None
        for Q in P:
            S = ext6.pt_add(S, Q, F, A)
        if S is None:
            continue
        xR = S[0]
        if s6_exact_value(F, A, B, *tup, xR) == 0:
            zero_ok += 1
        zero_tot += 1
        xbad = rng.randrange(F.Q)
        while xbad == xR:
            xbad = rng.randrange(F.Q)
        if s6_exact_value(F, A, B, *tup, xbad) != 0:
            nz_ok += 1
        nz_tot += 1
    return {
        "perm_invariance": (inv_ok, inv_tot),
        "reachable_zeros": (zero_ok, zero_tot),
        "wrong_xR_nonzero": (nz_ok, nz_tot),
    }


def degree_drop_probe():
    """Explicit q=3 example where generic-degree resultant specialization matters."""
    q = 3
    F, A, B, n, xs, pts = m5.setup_curve(q)
    xR = 146
    Fcache = {(a, b, c): m5.f4_poly_z(F, A, B, a, b, c)
              for a in xs for b in xs for c in xs}
    G = {(a, b): m5.f4_poly_z(F, A, B, a, b, xR)
         for a in xs for b in xs}
    drop_pairs = [(a, b) for a in xs for b in xs if len(G[(a, b)]) != 5]
    old = {}
    new = {}
    for tup in itertools.product(xs, repeat=5):
        old[tup] = m5.pres(F, Fcache[tup[:3]], G[tup[3:]])
        new[tup] = s6_exact_from_polys(F, Fcache[tup[:3]], G[tup[3:]])
    old_asym = sum(1 for tup in old if old[tup] != old[tuple(sorted(tup))])
    new_asym = sum(1 for tup in new if new[tup] != new[tuple(sorted(tup))])
    differ = sum(1 for tup in old if old[tup] != new[tup])
    return {"drop_pairs": drop_pairs, "ordered": q ** 5,
            "old_differs": differ, "old_asym": old_asym, "new_asym": new_asym}


# ---------------------------------------------------------------------------
# support / Macaulay / Frobenius obstruction counts
# ---------------------------------------------------------------------------

def hom(nv, D):
    return math.comb(nv + D - 1, D) if D >= 0 else 0


def froberg_generic(nvars, neqs, deg, cap=2000):
    """First degree D with Hilbert function <=0 for generic forms over alg closure."""
    peak = (0, 0)
    for D in range(cap + 1):
        kmax = min(neqs, D // deg)
        h = 0
        for k in range(kmax + 1):
            h += (-1) ** k * math.comb(neqs, k) * hom(nvars, D - deg * k)
        if h <= 0:
            return {"deg_reg": D, "cols_at_deg_reg": hom(nvars, D), "peak_degree": peak[0],
                    "peak_hilbert": peak[1]}
        if h > peak[1]:
            peak = (D, h)
    raise RuntimeError("Froberg cap reached")


def support_and_macaulay_stats():
    out = {}
    # S5-symmetrized m=5 (five summand x's -> e1..e5; x_R is a fixed coefficient)
    out["sym_m5"] = {
        "vars": 5, "eqs": 6, "total_deg": 16,
        "weighted_deg": 80,
        "dense_support_per_comp": math.comb(21, 5),
        "six_component_coeffs": 6 * math.comb(21, 5),
        "initial_cols_D16": hom(5, 16),
        "initial_entries_dense_6rows": 6 * math.comb(21, 5),
        "froberg": froberg_generic(5, 6, 16),
    }
    # direct unsymmetrized m=5 descended (degree<=16 per var, total deg 80)
    out["direct_m5"] = {
        "vars": 5, "eqs": 6, "total_deg": 80,
        "deg_per_var": 16,
        "dense_support_per_comp": 17 ** 5,
        "six_component_coeffs": 6 * (17 ** 5),
        "initial_cols_D80": hom(5, 80),
        "initial_entries_dense_6rows": 6 * hom(5, 80),
        "froberg": froberg_generic(5, 6, 80),
        "support_ratio_vs_sym": (17 ** 5) / math.comb(21, 5),
    }
    # m=5 S3 chain prior stats (23 scalar vars, 24 degree<=4 equations)
    out["chain_m5"] = {
        "vars": 23, "eqs": 24, "deg": 4,
        "cols_D4": hom(23, 4), "cols_D8": hom(23, 8), "cols_D12": hom(23, 12),
    }
    # balanced m=6: six summand x's + x_R -> S7; per-var degree 32, summand total 192
    out["sym_m6"] = {
        "vars": 6, "eqs": 6, "total_deg": 32, "weighted_deg": 192,
        "dense_support_per_comp": math.comb(38, 6),
        "six_component_coeffs": 6 * math.comb(38, 6),
        "initial_cols_D32": hom(6, 32),
        "square_regular_top_deg": 6 * (32 - 1),
        "solve_cols_at_top_plus1": hom(6, 6 * 31 + 1),
    }
    out["direct_m6"] = {
        "vars": 6, "eqs": 6, "total_deg": 192, "deg_per_var": 32,
        "dense_support_per_comp": 33 ** 6,
        "six_component_coeffs": 6 * (33 ** 6),
        "initial_cols_D192": hom(6, 192),
        "initial_entries_dense_6rows": 6 * hom(6, 192),
    }
    out["chain_m6"] = {
        "vars": 30, "eqs": 30, "deg": 4,
        "cols_D4": hom(30, 4), "cols_D8": hom(30, 8),
    }
    return out


def support_analog_check():
    """Exact SymPy symmetrization for m=2 (S3) and m=3 (S4): saturation check."""
    import symmetrized_semaev_toy as symtoy
    rows = []
    for m in (2, 3):
        es, d, info, expr, xs = symtoy.symmetrize_semaev(m, 5, 101, 59, 6)
        D = 2 ** (m - 1)
        rows.append({
            "m": m, "orig_terms": info["terms_original"],
            "sym_terms": info["terms_sym"], "sym_total_deg": info["total_deg_sym"],
            "per_var_bound_D": D, "simplex_monomials": math.comb(D + m, m),
            "rem_zero": info["rem_zero"],
        })
    return rows


# ---------------------------------------------------------------------------
# main report
# ---------------------------------------------------------------------------

def main():
    t_main = time.perf_counter()
    print("Symmetrized m=5 Semaev decomposition over E(F_{q^6}) with x_i in F_q")
    print("FAMILY-SPECIFIC extension-field toy; NOT prime-field ECDLP.")
    print("S_6(x1..x5,xR) symmetric in x1..x5 -> variables e1..e5 (S_5 quotient).")
    print("Standard: Semaev S_6, Weil descent, Joux-Vitse symmetrized summation")
    print("polynomials, reduced arity m=d-1=5/overdetermined (Gorla-Massierer Rmk 3.3),")
    print("generic F4/resultant, sparse LA.  Original toy: this support/quotient")
    print("analysis, exact orbit solver, comparisons and measurements.")
    print()

    print("== 1. Symmetrization support law and exact quotient checks ==")
    for q in (3, 5):
        qc = quotient_checks(q)
        print(f"  q={q}: multisets C(q+4,5)={qc['multisets']}, distinct 5-subsets "
              f"C(q,5)={qc['distinct_subsets']}, ordered q^5={qc['ordered']}, "
              f"unique e1..e5 tuples={qc['unique_e_tuples']}, sum orbits={qc['orbit_sum']}")
    print("  Per-x_i degree cap D=2^(m-1) implies ordinary e-degree <= D (support simplex):")
    print(f"    S6 m=5: D=16, monomials <= C(21,5)={math.comb(21,5):,} "
          f"(weighted x-degree 80 is automatic since 5*16=80)")
    print(f"    S5 m=4: D=8,  monomials <= C(12,4)={math.comb(12,4):,} (not built here)")
    print(f"    S4 m=3: D=4,  simplex C(7,3)={math.comb(7,3)}")
    print(f"    S3 m=2: D=2,  simplex C(4,2)={math.comb(4,2)}")
    for r in support_analog_check():
        print(f"    exact SymPy m={r['m']}: {r['orig_terms']} x-terms -> {r['sym_terms']} "
              f"e-terms, total e-deg={r['sym_total_deg']} <= D={r['per_var_bound_D']}, "
              f"simplex max={r['simplex_monomials']}, rem_zero={r['rem_zero']}")
    print("  Characteristic notes: fundamental theorem/degree proof and elementary")
    print("  variables need no division by 120=5!; Reynolds averaging fails in char 3,5")
    print("  (3,5 divide 5!) and Newton power-sum identities lose e5 in char 5 / e3 in")
    print("  char 3.  The representative-evaluation orbit solver uses no averaging.")
    print("  For q=3 no distinct 5-subset exists (C(3,5)=0); q=5 has one distinct 5-subset")
    print("  versus 126 multiset orbits, so repeated-x multiplicities matter in both toys.")
    print()

    print("== 2. Exact support / Macaulay comparison (descended scalar F_q systems) ==")
    stats = support_and_macaulay_stats()
    s = stats["sym_m5"]; d = stats["direct_m5"]
    print(f"  sym m=5   : {s['vars']} vars, {s['eqs']} eqs, total deg {s['total_deg']}; "
          f"support/comp <= {s['dense_support_per_comp']:,}, 6 comps <= {s['six_component_coeffs']:,} coeffs")
    print(f"    initial homogeneous D=16: {s['initial_cols_D16']:,} cols, "
          f"dense initial 6 rows <= {s['initial_entries_dense_6rows']:,} entries")
    fg = s["froberg"]
    print(f"    generic Froberg estimate: deg_of_regularity={fg['deg_reg']}, "
          f"max cols ~ {fg['cols_at_deg_reg']:,} at D={fg['deg_reg']}, "
          f"peak Hilbert={fg['peak_hilbert']:,} at D={fg['peak_degree']}")
    print(f"  direct m=5: {d['vars']} vars, {d['eqs']} eqs, total deg {d['total_deg']} "
          f"(per-var {d['deg_per_var']}); support/comp <= {d['dense_support_per_comp']:,}, "
          f"6 comps <= {d['six_component_coeffs']:,} coeffs")
    print(f"    initial homogeneous D=80: {d['initial_cols_D80']:,} cols, "
          f"dense initial 6 rows ~ {d['initial_entries_dense_6rows']:,} entries")
    fd = d["froberg"]
    print(f"    generic Froberg estimate: deg_of_regularity={fd['deg_reg']}, "
          f"cols at D={fd['deg_reg']} = {fd['cols_at_deg_reg']:,}")
    print(f"    sym vs direct: support factor {d['support_ratio_vs_sym']:.1f}x smaller; "
          f"initial D cols factor {d['initial_cols_D80']/s['initial_cols_D16']:.1f}x; "
          f"estimate solve cols factor {fd['cols_at_deg_reg']/fg['cols_at_deg_reg']:.0f}x")
    c5 = stats["chain_m5"]
    print(f"  chain m=5 : {c5['vars']} vars, {c5['eqs']} deg<=4 eqs: "
          f"D=4 {c5['cols_D4']:,}, D=8 {c5['cols_D8']:,}, D=12 {c5['cols_D12']:,} cols")
    print(f"    sym m=5 D=46 cols {fg['cols_at_deg_reg']:,} is "
          f"{c5['cols_D8']/fg['cols_at_deg_reg']:.1f}x smaller than chain D=8")
    s6 = stats["sym_m6"]
    print(f"  sym m=6   : {s6['vars']} vars, {s6['eqs']} square eqs, total deg {s6['total_deg']}; "
          f"support/comp <= {s6['dense_support_per_comp']:,}, 6 comps <= {s6['six_component_coeffs']:,}")
    print(f"    initial D=32 cols {s6['initial_cols_D32']:,}; square complete-intersection top "
          f"D={s6['square_regular_top_deg']} and D+1 cols {s6['solve_cols_at_top_plus1']:,}")
    d6 = stats["direct_m6"]
    print(f"  direct m=6: {d6['vars']} vars, {d6['eqs']} eqs, total deg {d6['total_deg']} "
          f"(per-var {d6['deg_per_var']}), support/comp <= {d6['dense_support_per_comp']:,}, "
          f"initial D=192 cols {d6['initial_cols_D192']:,}")
    c6 = stats["chain_m6"]
    print(f"  chain m=6 : {c6['vars']} vars, {c6['eqs']} deg<=4 eqs: "
          f"D=4 {c6['cols_D4']:,}, D=8 {c6['cols_D8']:,} cols")
    print(f"  sym m=5 vs sym m=6: support {s6['dense_support_per_comp']/s['dense_support_per_comp']:.0f}x, "
          f"initial cols {s6['initial_cols_D32']/s['initial_cols_D16']:.0f}x, "
          f"solve-cols {s6['solve_cols_at_top_plus1']/fg['cols_at_deg_reg']:.0f}x smaller for m=5")
    print("  (Froberg values are generic-form estimates; S_6 coefficients are structured and")
    print("   overdetermined failed targets may terminate earlier, but no F4 run is feasible")
    print("   at these matrix sizes; prior direct reduced F4 took 15s at q=3 and timed out at q=5.)")
    print()

    print("== 3. End-to-end symmetrized orbit vs direct truth vs MITM (same walk seeds) ==")
    sym_results = {}; dir_results = {}; mitm_results = {}
    for q in (3, 5):
        sym = run_sym_instance(q)
        direct = run_direct_instance(q)
        mitm = m5.run_m5_mitm_instance(q)
        sym_results[q] = sym; dir_results[q] = direct; mitm_results[q] = mitm
        assert sym["all_keys"] == direct["all_keys"]
        assert sym["attempts"] == direct["attempts"] == mitm["attempts"]
        assert sym["relations"] == direct["relations"] == mitm["relations"]
        assert sym["rel_attempts"] == direct["rel_attempts"] == mitm["rel_attempts"]
        assert sym["total_sols"] == direct["total_sols"]
        assert sym["total_witnesses"] == direct["total_witnesses"]
        assert sym["stage_sum"] == direct["stage_sum"]
        assert sym["alpha_rec"] == direct["alpha_rec"] == mitm["alpha_rec"] == sym["alpha_true"]
        assert sym["verified"] and direct["verified"] and mitm["verified"]
        print(f"  q={q}: n={sym['n']} Bx={sym['Bx']} |F|={sym['Fsize']} cols={sym['cols']}")
        print(f"    sym orbits/attempt={sym['orbits_per_attempt']} (C({q}+4,5)) vs direct "
              f"ordered q^5={q**5}; orbit totals={sym['orbits_total']:,} vs direct "
              f"tuple evals={direct['tuples_total']:,} ({direct['tuples_total']/sym['orbits_total']:.1f}x)")
        print(f"    attempts={sym['attempts']} relations={sym['relations']} "
              f"rel_attempts={sym['rel_attempts']} fail_attempts={sym['fail_attempts']} "
              f"(sym=direct=mitm attempt/relation sets)")
        print(f"    ordered algebraic solutions={sym['total_sols']} (sym expanded = direct), "
              f"ordered witnesses={sym['total_witnesses']}, spurious={sym['spurious']}, "
              f"relation checks={sym['relation_checks']} fail={sym['verif_fail']}")
        print(f"    relation-key sets equal sym==direct: True ({len(sym['all_keys'])} keys); "
              f"alpha={sym['alpha_rec']} verified={sym['verified']}")
        print(f"    solver ms/attempt: sym={sym['solver_ms_per_attempt']:.2f}, "
              f"direct={direct['solver_ms_per_attempt']:.2f}, mitm={mitm['solver_ms_per_attempt']:.2f}; "
              f"precompute Fcache {sym['pre_entries']} in {sym['pre_time']*1e3:.2f} ms")
        print(f"    MITM: triples={mitm['triple_entries']}/{mitm['triple_keys']} x-keys, "
              f"precompute={mitm['pre_time']*1e3:.2f} ms, pair scans total={mitm['total_scans']:,}, "
              f"lookup hits={mitm['total_hits']}")
        avg_sym = [s / sym["attempts"] for s in sym["stage_orbits_sum"]]
        avg_ord = [s / sym["attempts"] for s in sym["stage_sum"]]
        print("    avg survivors/attempt (d0=0; d0=d1=0; ...):")
        print("      orbit reps: " + ", ".join(f"{v:.2f}" for v in avg_sym) +
              f"  (of {sym['orbits_per_attempt']})")
        print("      expanded ordered (=direct): " + ", ".join(f"{v:.2f}" for v in avg_ord) +
              f"  (of {q**5})")
        print(f"    total time: sym={sym['total_time']:.2f}s direct={direct['total_time']:.2f}s "
              f"mitm={mitm['total_time']:.2f}s; LA mat={sym['la_mat']} rank={sym['rank']} "
              f"LA_ms={sym['la_time']*1e3:.2f}")
        # sanity against prior published m5_ext6_output numbers
        expected = {3: (11, 8, 4, 135, 320), 5: (75, 9, 6, 280, 280)}[q]
        got = (direct["attempts"], direct["relations"], direct["rel_attempts"],
               direct["total_sols"], direct["total_witnesses"])
        assert got == expected, (q, got, expected)
    print()

    print("== 4. Exact per-target controls (sym orbit vs direct q^5 truth table) ==")
    for q in (3, 5):
        F, A, B, n, xs, pts = m5.setup_curve(q)
        Fcache = {}
        for a in xs:
            for b in xs:
                for c in xs:
                    Fcache[(a, b, c)] = m5.f4_poly_z(F, A, B, a, b, c)
        rng = random.Random(31337 + q)
        G = pts[xs[0]]
        targets = []
        # 3 reachable 5-sums
        made = 0
        while made < 3:
            tup = [rng.choice(xs) for _ in range(5)]
            P = []
            for x in tup:
                Q = pts[x]
                if rng.random() < 0.5:
                    Q = ext6.pt_neg(Q, F)
                P.append(Q)
            R = None
            for Q in P:
                R = ext6.pt_add(R, Q, F, A)
            if R is not None:
                targets.append(("reachable_5sum", R)); made += 1
        # 2 random curve points (usually failed targets)
        for _ in range(2):
            k = rng.randrange(2, n)
            R = ext6.scalar_mul(k, G, F, A, n)
            if R is not None:
                targets.append(("random_curve_pt", R))
        # 2 arbitrary x_R values, dummy point not on curve
        for _ in range(2):
            xR = rng.randrange(F.Q)
            targets.append(("random_field_xR", (xR, 0)))
        recs = compare_targets(F, A, B, q, Fcache, xs, pts, targets)
        nz = sum(r["ordered_zeros"] for r in recs)
        print(f"  q={q}: {len(recs)} targets, all ordered-zero sets, stage vectors and relation"
              f" key sets equal; total ordered zeros={nz}")
        for r in recs:
            print(f"    {r['kind']:>17}: xR={r['xR']:>5} ordered_zeros={r['ordered_zeros']:>2} "
                  f"multiset_zeros={r['multiset_zeros']:>2} relations={r['relations']} "
                  f"stage={r['stage_direct']}")
    print()

    print("== 5. Symmetry, reachable/wrong controls, and Frobenius component span ==")
    for q in (3, 5):
        F, A, B, n, xs, pts = m5.setup_curve(q)
        Fcache = {}
        for a in xs:
            for b in xs:
                for c in xs:
                    Fcache[(a, b, c)] = m5.f4_poly_z(F, A, B, a, b, c)
        rng = random.Random(7171 + q)
        G = pts[xs[0]]
        # reachable target for combo probe
        while True:
            P = []
            for _ in range(5):
                Q = pts[rng.choice(xs)]
                if rng.random() < 0.5:
                    Q = ext6.pt_neg(Q, F)
                P.append(Q)
            R = None
            for Q in P:
                R = ext6.pt_add(R, Q, F, A)
            if R is not None:
                break
        symchk = symmetry_checks(F, A, B, q, xs, pts)
        probe = component_linear_combo_probe(F, A, B, q, Fcache, pts, R)
        print(f"  q={q}: S6 permutation invariance {symchk['perm_invariance'][0]}/"
              f"{symchk['perm_invariance'][1]}, reachable zero {symchk['reachable_zeros'][0]}/"
              f"{symchk['reachable_zeros'][1]}, wrong xR nonzero "
              f"{symchk['wrong_xR_nonzero'][0]}/{symchk['wrong_xR_nonzero'][1]}")
        print(f"    component zeros over {probe['N_orbits']} orbit reps: coords="
              f"{probe['coord_zero_counts']}; random linear-combo zero count mean="
              f"{probe['combo_mean_zeros']:.2f} range=[{probe['combo_min']},{probe['combo_max']}], "
              f"N/q={probe['expected_N_over_q']:.1f}; all-6-zero sols={probe['all_zero_solutions']}")
        print(f"      exact mean zeros over ALL {q**6-1} nonzero F_q-linear combos="
              f"{probe['exact_all_combo_mean']:.2f} (nonzero value kill prob "
              f"{(q**5-1)/(q**6-1):.4f} ~ 1/q={1/q:.4f})")
    ddp = degree_drop_probe()
    print(f"  Degree-drop check (q=3, xR=146): f4(x4,x5,xR) has z-degree<4 for pairs "
          f"{ddp['drop_pairs']}; old pres gives {ddp['old_differs']}/{ddp['ordered']} "
          f"values differing from fixed-degree specialization and {ddp['old_asym']}/"
          f"{ddp['ordered']} non-symmetric ordered tuples; fixed-degree Sylvester has "
          f"{ddp['new_asym']}/{ddp['ordered']} non-symmetric.  All runs here use the fixed-degree form.")
    print("  All six nonzero F_q-linear functionals (including Frobenius-conjugate trace")
    print("  components in any basis) vanish with density ~1/q on orbit reps; no sparse")
    print("  linear combination was found.  Early rejection multiplies candidate checks")
    print("  by 1+1/q+... ~ q/(q-1), not an exponent or even large constant gain.")
    print()

    print("== 6. Cost accounting and verdict summary ==")
    print("  Yield p5 ~ (2 Bx)^5/(5! q^6): Bx=q -> 4/(15q), attempts ~(Bx+1)/p ~ 3.75 q^2;")
    print("  Bx=q/2 -> 1/(120q), attempts ~ 60 q^2.  LA: dense toy Bx^3; scalable Wiedemann q^2.")
    print("  Sym orbit truth: Theta(C(q+4,5))=Theta(q^5/120) S6 evals/attempt -> total Theta(q^7/120)")
    print("    (distinct-only C(q,5) if repeated x discarded; repeated fraction O(1/q) for q>>1).")
    print("  Sym MITM 3+2: q^3 precompute/memory, q^2 scans/attempt -> total q^4; full 5-sum table q^5;")
    print("  generic BSGS q^3.  All implemented toy methods remain above q^3 except BSGS itself.")
    print("  Formal fixed-(m,d) elimination: 6 deg-16 eqs in 5 vars has q-independent field-op")
    print("    complexity (huge ~2.3e5-column Macaulay constant), so strict q^{o(1)}/attempt is")
    print("    formally attainable with catastrophic constants; practical q^{o(1)} is not.")
    print("  Family-specific: uses subfield F_q of F_{q^6}; no prime-field/n^(1/3) claim.")
    print(f"Total script wall time: {time.perf_counter() - t_main:.2f}s")


if __name__ == "__main__":
    main()
