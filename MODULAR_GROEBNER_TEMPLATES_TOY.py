#!/usr/bin/env python3
"""
Modular / symbolic Groebner-template probes for the family-specific m=5,
d=6 Semaev decomposition system.

Family: E: y^2 = x^3 + A x + B over F_{q^6} (A,B not in F_q), factor base
x in F_q.  NOT prime-field ECDLP; no n^{1/3} prime-field claim.

What is done:
  * exact reachable x_R sets at q=3 and q=5 from all signed 5-multisets
    (information content / comparison to q^5, q^6, curve x-set);
  * template size/degree accounting for the S_3 chain and the reduced
    descended system;
  * exact q=3 reduced-multiplication rank template (partial multiplier degree
    d=2: 126 columns x 243 rows) tested exhaustively on ALL q^6=729 target
    values x_R, with reachable/unreachable classification, certificate
    reconstruction and full-multiplier rank = q^5 - #ordered solutions checks;
  * q=5 spot controls for the same template (d=1,2,3) and fresh timing
    baselines (truth-table build, MITM instance);
  * comparison with prior fresh F4 q=3/q=5 and BSGS baselines.
"""

from __future__ import annotations

import gc
import itertools
import math
import os
import random
import time
from collections import Counter

# Keep BLAS/OpenMP memory footprint tiny on a shared machine.
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np

import m5_ext6_toy as m5
import ext6_index_calculus_toy as ext6


# ---------------------------------------------------------------------------
# A = F_q[x1..x5]/(x_i^q - x_i): monomial basis / multiplication by monomials
# ---------------------------------------------------------------------------

def basis_exponents(q, nv=5):
    exps = []
    for idx in range(q ** nv):
        t = idx
        e = []
        for _ in range(nv):
            e.append(t % q)
            t //= q
        exps.append(tuple(e))
    return exps


def degree_lists(q):
    exps = basis_exponents(q)
    E = np.asarray(exps, dtype=np.int64)
    deg = np.array([sum(e) for e in exps], dtype=np.int64)
    return exps, E, deg


def dense_poly_vector(poly, q):
    n = q ** 5
    v = np.zeros(n, dtype=np.int16)
    for exps, coeff in poly.items():
        idx = 0
        place = 1
        for k in range(5):
            idx += exps[k] * place
            place *= q
        v[idx] = coeff % q
    return v


def columns_for_betas(polys_vec, E, q, beta_tuples, place):
    """Columns of multiplication map: F_k * x^beta in A, for each k, beta."""
    n = q ** 5
    maps = []
    for beta in beta_tuples:
        res = E + np.asarray(beta, dtype=np.int16)[None, :]
        out = np.where(res == 0, 0, np.where(res < q, res, res - q + 1))
        maps.append((out @ place).astype(np.int32))
    cols = []
    for Fv in polys_vec:
        nz = np.nonzero(Fv)[0]
        vals = Fv[nz]
        for row in maps:
            out = np.zeros(n, dtype=np.int32)
            np.add.at(out, row[nz], vals)
            out %= q
            cols.append(out.astype(np.int16))
    if not cols:
        return np.zeros((0, n), dtype=np.int16)
    return np.asarray(cols, dtype=np.int16)


def span_rank_and_unit(cols, q, const_vec):
    """Rank of row span of cols; check whether const_vec is in that span."""
    M = cols.copy() % q
    m, n = M.shape
    inv = [0] + [pow(a, -1, q) for a in range(1, q)]
    pivrows = []
    rank = 0
    for c in range(n):
        if rank >= m:
            break
        nz = np.nonzero(M[rank:, c])[0]
        if len(nz) == 0:
            continue
        pr = rank + int(nz[0])
        if pr != rank:
            M[[rank, pr]] = M[[pr, rank]]
        M[rank] = ((M[rank] * inv[int(M[rank, c])]) % q).astype(M.dtype)
        piv = M[rank]
        fac = M[rank + 1:, c].astype(np.int32)
        mask = fac != 0
        if mask.any():
            sub = M[rank + 1:]
            sub[mask] = ((sub[mask].astype(np.int32) -
                          fac[mask, None] * piv[None, :].astype(np.int32)) % q).astype(M.dtype)
        pivrows.append((c, rank, piv.copy()))
        rank += 1
    v = const_vec.copy() % q
    for c, r, piv in pivrows:
        if v[c] % q:
            v = ((v - int(v[c]) * piv.astype(np.int32)) % q).astype(v.dtype)
    return rank, (not np.any(v % q))


def span_find_combination(cols, q, target):
    """Return coeffs c with sum_i c_i * cols[i] = target in A, or None."""
    m, n = cols.shape
    aug = np.zeros((m, n + m), dtype=np.int32)
    aug[:, :n] = cols % q
    aug[:, n:] = np.eye(m, dtype=np.int32)
    inv = [0] + [pow(a, -1, q) for a in range(1, q)]
    piv = []
    rank = 0
    for c in range(n):
        if rank >= m:
            break
        nz = np.nonzero(aug[rank:, c])[0]
        if len(nz) == 0:
            continue
        pr = rank + int(nz[0])
        if pr != rank:
            aug[[rank, pr]] = aug[[pr, rank]]
        aug[rank] = (aug[rank] * inv[int(aug[rank, c])]) % q
        pivrow = aug[rank]
        fac = aug[rank + 1:, c].copy()
        mask = fac != 0
        if mask.any():
            sub = aug[rank + 1:]
            sub[mask] = (sub[mask] - fac[mask, None] * pivrow[None, :]) % q
        piv.append((c, rank))
        rank += 1
    v = target.astype(np.int32).copy() % q
    comb = np.zeros(m, dtype=np.int64)
    for c, r in piv:
        if v[c] % q:
            f = int(v[c])
            v = (v - f * aug[r, :n]) % q
            comb = (comb + f * aug[r, n:]) % q
    if np.any(v % q):
        return None
    return comb


# ---------------------------------------------------------------------------
# exact reachable x_R sets via all signed 5-multisets of factor-base points
# ---------------------------------------------------------------------------

def reachable_xR_set(F, A, xs, pts):
    fb = m5.build_fb_points(F, xs, pts)
    reach = set()
    total = 0
    for comb in itertools.combinations_with_replacement(range(len(fb)), 5):
        S = None
        for i in comb:
            S = ext6.pt_add(S, fb[i][1], F, A)
        total += 1
        if S is not None:
            reach.add(S[0])
    return reach, total, fb


def curve_x_set(F, A, B):
    out = set()
    for x in range(F.Q):
        rhs = ext6.curve_rhs(F, A, B, x)
        if rhs != 0 and F.is_square(rhs):
            out.add(x)
    return out


def make_reachable_target(F, A, xs, pts, rng):
    while True:
        ps = []
        for _ in range(5):
            Q = pts[rng.choice(xs)]
            if rng.random() < 0.5:
                Q = ext6.pt_neg(Q, F)
            ps.append(Q)
        R = None
        for Q in ps:
            R = ext6.pt_add(R, Q, F, A)
        if R is not None:
            return R


def truth_vals_and_nsol(F, A, B, q, Fcache, xR):
    t0 = time.perf_counter()
    vals = m5.vals_for_target(F, A, B, q, Fcache, xR)
    t_vals = time.perf_counter() - t0
    t0 = time.perf_counter()
    q5 = q ** 5
    nsol = 0
    first_hit = None
    for idx in range(q5):
        ok = True
        for k in range(6):
            if vals[k][idx] != 0:
                ok = False
                break
        if ok:
            nsol += 1
            if first_hit is None:
                first_hit = idx
    t_scan = time.perf_counter() - t0
    return vals, nsol, t_vals, t_scan


# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------

def main():
    t_main = time.perf_counter()
    print("Modular / symbolic Groebner-template probes for m=5, d=6 (family-specific)")
    print("E/F_{q^6}, A,B not in F_q, factor base x in F_q; NOT prime-field ECDLP.")
    print("Standard: Semaev S_6, Weil descent, Macaulay/F4/Frobenius/multiplication")
    print("algebra, MITM, BSGS. Original toy only: these exact rank/template probes.")
    print()

    reach_sets = {}
    q3_instance = None
    print("== 1. Exact reachable x_R sets (all signed 5-multisets) ==")
    for q in (3, 5):
        t0 = time.perf_counter()
        F, A, B, n, xs, pts = m5.setup_curve(q)
        reach, ncomb, fb = reachable_xR_set(F, A, xs, pts)
        cx = curve_x_set(F, A, B)
        reach_sets[q] = reach
        if q == 3:
            q3_instance = (F, A, B, n, xs, pts)
        print(f"  q={q}: Q=q^6={F.Q}, n={n}, |F|={len(fb)}, 5-multisets={ncomb}, "
              f"distinct reachable x_R={len(reach)}, curve_x={len(cx)}")
        print(f"    reachable subset of curve_x: {len(reach & cx)==len(reach)}; "
              f"reach/q^6={len(reach)/F.Q:.4f}, reach/q^5={len(reach)/q**5:.3f}, "
              f"asympt (2/15)Bx^5/q^5={(2/15)*len(xs)**5/(q**5):.3f}, "
              f"reach/curve_x={len(reach & cx)/max(1,len(cx)):.4f}, "
              f"({time.perf_counter()-t0:.2f}s)")
        del F, A, B, xs, pts, fb, reach, cx
        gc.collect()
    print("  Reachable x_R set is Theta(q^5) among q^6 field elements (fraction Theta(1/q));")
    print("  an exact arbitrary-set membership table therefore needs Theta(q^5) entries.")
    print()

    print("== 2. Template size / degree accounting ==")
    exps3, E3, deg3 = degree_lists(3)
    exps5, E5, deg5 = degree_lists(5)
    m6 = math.comb(22, 6)
    print(f"  Direct/reduced descended S_6 components: deg in field x_R <= 16 -> degree <=16")
    print(f"  in six F_q coordinates z: C(22,6)={m6:,} monomials per scalar coefficient.")
    print(f"  Reduced function table alternative: q^6 values per coefficient (q^5 basis monomials,")
    print(f"  6 scalar components). Coeff-symbolic storage min(C(22,6),q^6)*6*q^5:")
    for q in (3, 5):
        print(f"    q={q}: min={min(m6,q**6):,}; dense symbolic coeffs = "
              f"6*{q**5}*{min(m6,q**6):,} = {6*(q**5)*min(m6,q**6):,} F_q entries "
              f"(vs {6*q**5:,} per-target truth values; factor {min(m6,q**6):,}x)")
    print(f"  S_3-chain (23 vars, 24 quartic scalar eqs): x_R appears only in last 6 eqs,")
    print(f"  quadratically in x_R (S_3 degree 2 in each argument) -> 1+6+21=28 monomial")
    print(f"  coefficient slots per entry in z; 18/24 equations are x_R-independent.")
    for D in (4, 8, 12):
        cols = math.comb(23 + D - 1, D)
        rows = 24 * math.comb(23 + D - 5, D - 4)
        print(f"    chain Macaulay D={D}: cols={cols:,}, rows={rows:,}, "
              f"last-link rows={6*math.comb(23+D-5,D-4):,} (28 slots/entry)")
    print(f"  Reduced multiplication template M(x_R): rows q^5, cols 6 q^5 if all multipliers.")
    print(f"    q=3: rows=243, full cols=1458, dense entries={243*1458:,}; "
          f"d=2 cols={6*21} entries={243*126:,}")
    print(f"    q=5: rows=3125, full cols=18750, dense entries={3125*18750:,}; "
          f"d=2 cols=126 entries={3125*126:,}; d=3 cols={6*56} entries={3125*336:,}")
    print("  Partial multiplier columns 6*|{monomials total deg <= d}|:")
    for q, exps, deg in ((3, exps3, deg3), (5, exps5, deg5)):
        parts = []
        for d in range(0, 6):
            nm = int(np.sum(deg <= d))
            if q == 3 or d <= 3:
                parts.append(f"d{d}:{nm}/{6*nm}")
        print(f"    q={q}: " + ", ".join(parts) + " (multipliers/cols)")
    print()

    print("== 3. Exact q=3 reduced rank-template: exhaustive all q^6=729 x_R ==")
    q = 3
    F, A, B, n, xs, pts = q3_instance
    reach3 = reach_sets[3]
    Fcache = {}
    for a in xs:
        for b in xs:
            for c in xs:
                Fcache[(a, b, c)] = m5.f4_poly_z(F, A, B, a, b, c)
    place3 = q ** np.arange(5)
    const3 = np.zeros(q ** 5, dtype=np.int16)
    const3[0] = 1
    betas_d2 = [exps3[i] for i in range(len(exps3)) if deg3[i] <= 2]
    betas_d3 = [exps3[i] for i in range(len(exps3)) if deg3[i] <= 3]
    assert len(betas_d2) == 21 and len(betas_d3) == 51
    reach3_min = min(reach3)

    t_all0 = time.perf_counter()
    time_vals = time_red = time_cols = time_rank = time_scan = 0.0
    rank_by_class = {True: Counter(), False: Counter()}
    cert_by_class = {True: Counter(), False: Counter()}
    mismatches = []
    reach_mismatch = 0
    stored = {}
    missed_unreach = 0
    d3_missed_caught = 0
    d3_missed_ranks = Counter()
    for xR in range(F.Q):
        vals, nsol, tv, ts = truth_vals_and_nsol(F, A, B, q, Fcache, xR)
        time_vals += tv
        time_scan += ts
        t0 = time.perf_counter()
        polys = m5.reduced_polys_from_vals(vals, q)
        time_red += time.perf_counter() - t0
        pvec = [dense_poly_vector(p, q) for p in polys]
        t0 = time.perf_counter()
        cols = columns_for_betas(pvec, E3, q, betas_d2, place3)
        time_cols += time.perf_counter() - t0
        t0 = time.perf_counter()
        rank, cert = span_rank_and_unit(cols, q, const3)
        time_rank += time.perf_counter() - t0
        true_reach = nsol > 0
        if (xR in reach3) != true_reach:
            reach_mismatch += 1
        if true_reach != (not cert):
            mismatches.append((xR, nsol, rank, cert))
        rank_by_class[true_reach][rank] += 1
        cert_by_class[true_reach][bool(cert)] += 1
        if not true_reach and not cert:
            missed_unreach += 1
            cols3 = columns_for_betas(pvec, E3, q, betas_d3, place3)
            rank3, cert3 = span_rank_and_unit(cols3, q, const3)
            d3_missed_caught += int(bool(cert3))
            d3_missed_ranks[(rank3, bool(cert3))] += 1
        if xR == reach3_min or (not true_reach and "unreach" not in stored):
            stored["reach" if true_reach else "unreach"] = (xR, nsol, rank, cert, polys)
        del vals, polys, pvec, cols
    t_all = time.perf_counter() - t_all0
    n_reach = sum(rank_by_class[True][r] for r in rank_by_class[True])
    print(f"  targets tested={F.Q} (all F_{{3^6}} x_R); ground truth reachable={n_reach}, "
          f"unreachable={F.Q - n_reach}")
    print(f"  reach3 set vs truth nsol>0 mismatches: {reach_mismatch}")
    fp = sum(1 for x in mismatches if x[1] > 0)
    fn = len(mismatches) - fp
    print(f"  d=2 (126 cols x 243 rows) certificate: mismatches={len(mismatches)} "
          f"(false_positive={fp}, false_negative={fn})")
    if mismatches:
        print("    first mismatches (xR, nsol, rank, cert):", mismatches[:5])
    print(f"  reachable   cert counts: {dict(cert_by_class[True])}; "
          f"rank range [{min(rank_by_class[True])},{max(rank_by_class[True])}], "
          f"ranks={dict(sorted(rank_by_class[True].items()))}")
    print(f"  unreachable cert counts: {dict(cert_by_class[False])}; "
          f"rank range [{min(rank_by_class[False])},{max(rank_by_class[False])}], "
          f"ranks={dict(sorted(rank_by_class[False].items()))}")
    print(f"  d=2 misses {missed_unreach} unreachable targets; d=3 recovers "
          f"{d3_missed_caught}/{missed_unreach} (rank/cert counts {dict(d3_missed_ranks)})")
    print(f"  exhaust time={t_all:.2f}s; per-target averages: "
          f"vals={1e3*time_vals/F.Q:.2f}ms scan={1e3*time_scan/F.Q:.2f}ms "
          f"red_interp={1e3*time_red/F.Q:.2f}ms cols={1e3*time_cols/F.Q:.2f}ms "
          f"rank={1e3*time_rank/F.Q:.2f}ms; "
          f"truth total={1e3*(time_vals+time_scan)/F.Q:.2f}ms vs template total="
          f"{1e3*(time_vals+time_red+time_cols+time_rank)/F.Q:.2f}ms")
    cols_rank_ms = 1e3 * (time_cols + time_rank) / F.Q
    truth_ms3 = 1e3 * (time_vals + time_scan) / F.Q
    templ_ms3 = 1e3 * (time_vals + time_red + time_cols + time_rank) / F.Q
    pre_s3 = time_vals + time_red
    print(f"  coefficient-symbolic all-x_R table (6*243*729=1,062,882 F_3 entries): "
          f"construction = sum(vals+red) ~{pre_s3:.2f}s; even with free lookup, "
          f"cols+rank ~{cols_rank_ms:.2f}ms/target > truth "
          f"{truth_ms3:.2f}ms/target")

    # certificate reconstruction on an unreachable target
    xU = stored["unreach"][0]
    polysU = stored["unreach"][4]
    pvecU = [dense_poly_vector(p, q) for p in polysU]
    colsU = columns_for_betas(pvecU, E3, q, betas_d2, place3)
    comb = span_find_combination(colsU, q, const3)
    ok_cert = comb is not None
    if ok_cert:
        rec = np.zeros(q ** 5, dtype=np.int64)
        for i, ci in enumerate(comb):
            if ci:
                rec = (rec + int(ci) * colsU[i]) % q
        ok_cert = bool(np.array_equal(rec, const3))
        print(f"  d=2 unit certificate reconstructed for unreachable x_R={xU}: "
              f"verified={ok_cert}, nonzero multiplier coeffs={int(np.count_nonzero(comb))}")

    # full-multiplier rank = q^5 - nsol checks
    betas_full3 = list(exps3)
    print("  full-multiplier rank checks (1458 cols x 243 rows; rank = q^5 - nsol):")
    for key in ("reach", "unreach"):
        xR, nsol, rank_d2, cert, polys = stored[key]
        pvec = [dense_poly_vector(p, q) for p in polys]
        t0 = time.perf_counter()
        cols_full = columns_for_betas(pvec, E3, q, betas_full3, place3)
        rank_full, cert_full = span_rank_and_unit(cols_full, q, const3)
        dt = time.perf_counter() - t0
        print(f"    {key:>9} x_R={xR:>3} nsol={nsol:>2}: rank_full={rank_full}, "
              f"243-nsol={243-nsol}, match={rank_full==243-nsol}, "
              f"unit_cert={cert_full}, time={dt:.3f}s")
    print()

    print("== 4. q=5 spot controls (partial multiplier degree d=1,2,3) ==")
    del F, A, B, n, xs, pts, Fcache, stored
    gc.collect()
    q = 5
    F, A, B, n, xs, pts = m5.setup_curve(q)
    reach5 = reach_sets[5]
    Fcache = {}
    for a in xs:
        for b in xs:
            for c in xs:
                Fcache[(a, b, c)] = m5.f4_poly_z(F, A, B, a, b, c)
    place5 = q ** np.arange(5)
    const5 = np.zeros(q ** 5, dtype=np.int16)
    const5[0] = 1
    rng = random.Random(4242)
    Rr = make_reachable_target(F, A, xs, pts, rng)
    # deterministic unreachable curve point not in reach5
    unreach_x = None
    for k in range(2, n):
        R2 = ext6.scalar_mul(k, pts[xs[0]], F, A, n)
        if R2 is not None and R2[0] not in reach5:
            unreach_x = R2[0]
            break
    for kind, xR in (("reachable", Rr[0]), ("unreachable", unreach_x)):
        vals, nsol, tv, ts = truth_vals_and_nsol(F, A, B, q, Fcache, xR)
        t0 = time.perf_counter()
        polys = m5.reduced_polys_from_vals(vals, q)
        t_red = time.perf_counter() - t0
        pvec = [dense_poly_vector(p, q) for p in polys]
        print(f"  {kind} x_R={xR}: nsol={nsol}, truth vals={tv:.3f}s scan={ts:.3f}s, "
              f"red_interp={t_red:.3f}s, terms={[len(p) for p in polys]}")
        for d in (1, 2, 3):
            betas = [exps5[i] for i in range(len(exps5)) if deg5[i] <= d]
            t0 = time.perf_counter()
            cols = columns_for_betas(pvec, E5, q, betas, place5)
            tc = time.perf_counter() - t0
            t0 = time.perf_counter()
            rank, cert = span_rank_and_unit(cols, q, const5)
            tr = time.perf_counter() - t0
            print(f"    d={d}: multipliers={len(betas):3d}, cols={len(cols):4d}, "
                  f"rank={rank:4d}, unit_cert={cert}, cols_t={tc:.3f}s, rank_t={tr:.3f}s")
    print()

    print("== 5. Fresh MITM baseline (same curves, prior m5_ext6_toy functions) ==")
    for q in (3, 5):
        r = m5.run_m5_mitm_instance(q)
        print(f"  q={q}: MITM attempts={r['attempts']} relations={r['relations']} "
              f"precompute entries={r['triple_entries']}/{r['triple_keys']} keys "
              f"pre={1e3*r['pre_time']:.2f}ms; solver="
              f"{r['solver_ms_per_attempt']:.3f}ms/attempt; total={r['total_time']:.3f}s; "
              f"verified={r['verified']}")
    print("  (Prior M5_EXT6 baselines: truth q=3 12.19ms, q=5 134.24ms per attempt;")
    print("   fresh F4 q=3 15.06s with qdim=45, q=5 timeout >23s; BSGS q=3 0.21ms, q=5 0.59ms.)")
    print()
    print("== 6. Verdict ==")
    print("  1. q=3 d=2 reduced rank template: 0 false positives on 73 reachable targets,")
    print("     597/656 unreachable certified; d=3 certifies the remaining 59/59. The")
    print("     d2/d3 union is an exact decision rule (unit certificates impossible on")
    print(f"     reachable targets) but costs ~{templ_ms3:.1f}ms/target vs ~{truth_ms3:.1f}ms "
          "truth-table scan;")
    print("     even free coeff lookup leaves cols+rank slower than truth; all-x_R table")
    print(f"     precompute is ~{pre_s3:.1f}s / 1.06M entries for only ~11 toy relation attempts.")
    print("  2. At q=5 d<=3 has no unit certificate (rank full, 1 not in span) on both")
    print("     controls; full template is 3125x18750 dense (58.6M entries) and symbolic")
    print("     x_R coefficient tables cost 6q^{11}=293M entries at q=5.")
    print("  3. x_R-dependence is degree 2 (S_3 chain, 28 slots) or <=16 (direct, 74,613")
    print("     monomials), not affine: no rank-1/Schur update; per-target rank still needs")
    print("     fresh elimination on the specialized matrix.")
    print("  4. Family-specific only; no prime-field or practical q^{o(1)} claim.")
    print(f"Total script wall time: {time.perf_counter() - t_main:.2f}s")


if __name__ == "__main__":
    main()
