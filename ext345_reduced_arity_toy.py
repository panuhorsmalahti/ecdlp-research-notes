#!/usr/bin/env python3
"""
Reduced-arity m=d-1 Semaev index calculus over E(F_{q^d}), d=3,4,5 (plus d=6
m=5 reference): exact q=3,5 toys, symmetric-orbit enumeration, DLP
verification and controls.

FAMILY-SPECIFIC extension-field track (needs the proper subfield F_q of
F_{q^d}); NOT a prime-field ECDLP method and no prime-field O(n^(1/3)) claim.

Standard / literature ingredients:
  * Gaudry-Diem extension-field index calculus, factor base x in F_q,
    Semaev summation polynomials, Weil descent, double-large-prime heuristic
    q^{2-2/d} (Gaudry 2009; Diem 2011; Gaudry-Thome-Theriault-Diem 2007).
  * Reduced arity m=d-1 overdetermined decompositions (Joux-Vitse,
    EUROCRYPT 2012 / ePrint 2011/020; also Gorla-Massierer Remark 3.3), with
    (d-1)! q expected attempts per relation for B_x ~ q/2.
  * Symmetrized summation polynomials in elementary symmetric variables
    (Faugere-Huot-Joux-Renault-Vitse 2014), giving e-degree <= 2^{m-1}.
  * Generic F4/Groebner/resultant solving, sparse Wiedemann LA, BSGS baseline.

Original toy content only:
  * fixed-degree Sylvester evaluators for S_3,S_4,S_5,S_6 valid at repeated x;
  * exact S_m-orbit truth-table solvers (symmetrized-variable F_q points) for
    d=3,4,5 at q=3,5 with m=d-1 AND balanced m=d on the same curves/walks;
  * d=6 m=5 reference reproduction of the prior M5 relation counts/alpha;
  * support/Macaulay/cost tables and practical crossover measurements.
"""

from __future__ import annotations

import itertools
import math
import random
import time

import ext6_index_calculus_toy as ext6


# ---------------------------------------------------------------------------
# fixed generic prime-order curves (found by ext6.find_prime_curve with
# min_bx=q; one-time search tries/time disclosed from the search run)
# all x in F_q are valid factor-base x-values: B_x=q, |F|=2q.
# A,B are checked below against every maximal proper subfield of F_{q^d}.
# ---------------------------------------------------------------------------

CURVES = {
    (3, 3): dict(modpoly=[1, 1, 2, 1], A=24, B=8, n=37,
                 search_tries=37, search_s=0.001),
    (3, 4): dict(modpoly=[1, 1, 0, 2, 1], A=19, B=19, n=73,
                 search_tries=143, search_s=0.016),
    (3, 5): dict(modpoly=[2, 1, 1, 0, 0, 1], A=90, B=89, n=271,
                 search_tries=4, search_s=0.002),
    (5, 3): dict(modpoly=[2, 1, 3, 1], A=52, B=8, n=127,
                 search_tries=313, search_s=0.077),
    (5, 4): dict(modpoly=[4, 1, 3, 3, 1], A=8, B=620, n=653,
                 search_tries=778, search_s=1.644),
    (5, 5): dict(modpoly=[3, 2, 2, 3, 0, 1], A=2816, B=1672, n=3109,
                 search_tries=477, search_s=5.609),
    # d=6 curves are the fixed M5_EXT6_TOY curves (same walks/seeds below)
    (3, 6): dict(modpoly=[1, 0, 2, 2, 0, 1, 1], A=250, B=669, n=757,
                 search_tries=55, search_s=0.084),
    (5, 6): dict(modpoly=[3, 4, 1, 3, 1, 1, 1], A=7903, B=12750, n=15619,
                 search_tries=317, search_s=23.043),
}


def setup_curve(q, d):
    prm = CURVES[(q, d)]
    F = ext6.GFq(q, d, prm["modpoly"])
    A, B, n = prm["A"], prm["B"], prm["n"]
    assert ext6.is_prime(q)
    # A,B genuinely defined over F_{q^d} (not simultaneously in a proper subfield)
    for e in range(1, d):
        if d % e == 0:
            qe = q ** e
            assert not (F.pow(A, qe) == A and F.pow(B, qe) == B), (
                "curve defined over proper subfield", q, d, e)
    xs = []
    pts = {}
    for x in range(q):
        rhs = ext6.curve_rhs(F, A, B, x)
        assert rhs != 0 and F.is_square(rhs)
        xs.append(x)
        pts[x] = (x, F.sqrt(rhs))
    assert len(xs) == q
    assert ext6.count_points(F, A, B) == n and ext6.is_prime(n)
    return dict(q=q, d=d, F=F, A=A, B=B, n=n, xs=xs, pts=pts,
                Bx=len(xs), prm=prm)


# ---------------------------------------------------------------------------
# univariate polynomials in z over F = F_{q^d} and fixed-degree resultants
# ---------------------------------------------------------------------------

def ptrim(p):
    while p and p[-1] == 0:
        p.pop()
    return p


def poly_pad(p, deg):
    p = list(p)
    if len(p) > deg + 1:
        p = p[:deg + 1]
    return p + [0] * (deg + 1 - len(p))


def poly_add(F, a, b):
    n = max(len(a), len(b))
    return ptrim([F.add(a[i] if i < len(a) else 0,
                        b[i] if i < len(b) else 0) for i in range(n)])


def poly_sub(F, a, b):
    n = max(len(a), len(b))
    return ptrim([F.sub(a[i] if i < len(a) else 0,
                        b[i] if i < len(b) else 0) for i in range(n)])


def poly_mul(F, a, b):
    if not a or not b:
        return []
    out = [0] * (len(a) + len(b) - 1)
    for i, av in enumerate(a):
        if av:
            for j, bv in enumerate(b):
                if bv:
                    out[i + j] = F.add(out[i + j], F.mul(av, bv))
    return ptrim(out)


def poly_scale(F, a, s):
    if s == 0:
        return []
    return ptrim([F.mul(c, s) for c in a])


def f3_coeff(F, A, B, a, b):
    """S_3(a,b,Y) = p0 + p1 Y + p2 Y^2 (coeffs in F)."""
    two = F.const(2)
    four = F.const(4)
    amb = F.mul(a, b)
    d = F.sub(a, b)
    p2 = F.mul(d, d)
    s = F.add(a, b)
    br = F.add(F.mul(s, F.add(amb, A)), F.mul(two, B))
    p1 = F.neg(F.mul(two, br))
    t3 = F.sub(amb, A)
    p0 = F.sub(F.mul(t3, t3), F.mul(four, F.mul(B, s)))
    return [p0, p1, p2]


def f4_poly_z(F, A, B, a, b, c):
    """S_4(a,b,c,z) as polynomial in z (coeffs in F, degree <=4), using the
    generic resultant of the two quadratic forms S_3(a,b,Y), S_3(c,z,Y)."""
    p0, p1, p2 = f3_coeff(F, A, B, a, b)
    cmz = poly_sub(F, [c], [0, 1])
    q2 = poly_mul(F, cmz, cmz)
    cplusz = poly_add(F, [c], [0, 1])
    czA = poly_add(F, poly_mul(F, [c], [0, 1]), [A])
    bracket = poly_add(F, poly_mul(F, cplusz, czA), [F.mul(F.const(2), B)])
    q1 = poly_scale(F, bracket, F.neg(F.const(2)))
    czmA = poly_sub(F, poly_mul(F, [c], [0, 1]), [A])
    q0 = poly_sub(F, poly_mul(F, czmA, czmA),
                  poly_scale(F, cplusz, F.mul(F.const(4), B)))
    P0, P1, P2 = [p0], [p1], [p2]
    t1 = poly_sub(F, poly_mul(F, P2, q0), poly_mul(F, P0, q2))
    t2 = poly_sub(F, poly_mul(F, P2, q1), poly_mul(F, P1, q2))
    t3 = poly_sub(F, poly_mul(F, P1, q0), poly_mul(F, P0, q1))
    return poly_sub(F, poly_mul(F, t1, t1), poly_mul(F, t2, t3))


def fixed_resultant(F, a, b, da, db):
    """Resultant of formal-degree da,db polynomials (padded with zeros),
    computed as the (da+db)x(da+db) Sylvester determinant over F."""
    a = poly_pad(a, da)
    b = poly_pad(b, db)
    N = da + db
    if N == 0:
        return F.const(1)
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
        rowc = M[c]
        for r in range(c + 1, N):
            if M[r][c]:
                fac = F.mul(M[r][c], inv)
                rowr = M[r]
                for k in range(c, N):
                    rowr[k] = F.sub(rowr[k], F.mul(fac, rowc[k]))
    return det


def eval_quad(F, coeff, x):
    c0, c1, c2 = coeff
    return F.add(F.add(c0, F.mul(c1, x)), F.mul(c2, F.mul(x, x)))


def eval_poly5(F, coeff, x):
    res = coeff[4]
    for k in (3, 2, 1, 0):
        res = F.add(F.mul(res, x), coeff[k])
    return res


# ---------------------------------------------------------------------------
# exact S_{m+1} orbit solver over x_i in F_q (elementary-symmetric F_q points)
# ---------------------------------------------------------------------------

def orbit_size(tup):
    cnt = {}
    for x in tup:
        cnt[x] = cnt.get(x, 0) + 1
    s = math.factorial(len(tup))
    for c in cnt.values():
        s //= math.factorial(c)
    return s


class SemaevSolver:
    """Exact S_{m+1}(x1..xm,xR) evaluator and S_m-orbit solver for x_i in F_q.

    m=2: S_3(x1,x2,xR)
    m=3: S_4(x1,x2,x3,xR) = f4_poly_z(x1,x2,x3,xR)
    m=4: S_5(x1,x2,x3,x4,xR) = Res_z(S_4(x1,x2,x3,z), S_3(x4,xR,z))
    m=5: S_6(x1..x5,xR) = Res_z(S_4(x1,x2,x3,z), S_4(x4,x5,xR,z))
    """

    def __init__(self, inst, m):
        self.inst = inst
        self.F = inst["F"]
        self.A = inst["A"]
        self.B = inst["B"]
        self.q = inst["q"]
        self.d = inst["d"]
        self.m = m
        F, A, B, q = self.F, self.A, self.B, self.q
        self.base = {}
        if m == 2:
            for a in range(q):
                for b in range(a, q):
                    self.base[(a, b)] = f3_coeff(F, A, B, a, b)
        else:
            for a in range(q):
                for b in range(a, q):
                    for c in range(b, q):
                        self.base[(a, b, c)] = poly_pad(f4_poly_z(F, A, B, a, b, c), 4)
        self.orbits_per_attempt = math.comb(q + m - 1, m)
        self.orbit_sizes = {
            tup: orbit_size(tup)
            for tup in itertools.combinations_with_replacement(range(q), m)
        }

    def target_cache(self, xR):
        F, A, B, q, m = self.F, self.A, self.B, self.q, self.m
        if m == 4:
            return {x4: f3_coeff(F, A, B, x4, xR) for x4 in range(q)}
        if m == 5:
            return {(a, b): poly_pad(f4_poly_z(F, A, B, a, b, xR), 4)
                    for a in range(q) for b in range(a, q)}
        return None

    def value_sorted(self, tup, tcache, xR):
        """tup must be sorted nondecreasing (for cache keys)."""
        F, A, B, m = self.F, self.A, self.B, self.m
        if m == 2:
            return eval_quad(F, self.base[tup], xR)
        if m == 3:
            return eval_poly5(F, self.base[tup], xR)
        if m == 4:
            a, b, c, d = tup
            return fixed_resultant(F, self.base[(a, b, c)], tcache[d], 4, 2)
        a, b, c, d, e = tup
        return fixed_resultant(F, self.base[(a, b, c)], tcache[(d, e)], 4, 4)

    def value(self, tup, tcache, xR):
        return self.value_sorted(tuple(sorted(tup)), tcache, xR)

    def solve_target(self, pts, R):
        F = self.F
        q, d, m = self.q, self.d, self.m
        xR = R[0]
        tcache = self.target_cache(xR)
        digits = F.digits
        stage_orbits = [0] * d
        stage_ord = [0] * d
        orbits = 0
        expanded_sols = 0
        solutions = []
        witnesses = 0
        spurious = 0
        spurious_ord = 0
        relations = []
        seen = set()
        Rneg = ext6.pt_neg(R, F)
        for tup in itertools.combinations_with_replacement(range(q), m):
            orbits += 1
            o = self.orbit_sizes[tup]
            v = self.value_sorted(tup, tcache, xR)
            ds = digits[v]
            for j in range(d):
                if ds[j] == 0:
                    stage_orbits[j] += 1
                    stage_ord[j] += o
                else:
                    break
            if v != 0:
                continue
            solutions.append(tup)
            expanded_sols += o
            P = [pts[x] for x in tup]
            wits = []
            for mask in range(1 << (m - 1)):
                signs = [1] + [1 if ((mask >> k) & 1) == 0 else -1
                               for k in range(m - 1)]
                T = None
                for s, Q in zip(signs, P):
                    T = ext6.pt_add(T, Q if s > 0 else ext6.pt_neg(Q, F), F, self.A)
                if T == R:
                    wits.append(tuple(signs))
                elif T == Rneg:
                    wits.append(tuple(-s for s in signs))
            witnesses += len(wits) * o
            if not wits:
                spurious += 1
                spurious_ord += o
            for w in wits:
                key = tuple(sorted(zip(tup, w)))
                if key not in seen:
                    seen.add(key)
                    relations.append((tup, w, key))
        return {
            "orbits": orbits, "stage_orbits": stage_orbits,
            "stage_ord": stage_ord, "expanded_sols": expanded_sols,
            "solutions": solutions, "witnesses": witnesses,
            "spurious": spurious, "spurious_ord": spurious_ord,
            "relations": relations,
        }


def ordered_truth_check(solver, xR, pts, R):
    """Full ordered q^m enumeration for solver validation (small q only)."""
    F, q, d, m = solver.F, solver.q, solver.d, solver.m
    tcache = solver.target_cache(xR)
    digits = F.digits
    sols = set()
    stage = [0] * d
    for tup in itertools.product(range(q), repeat=m):
        st = tuple(sorted(tup))
        v = solver.value_sorted(st, tcache, xR)
        ds = digits[v]
        for j in range(d):
            if ds[j] == 0:
                stage[j] += 1
            else:
                break
        if v == 0:
            sols.add(tup)
    return sols, stage


def make_walk(F, A, n, G, Qpt, seed):
    rng = random.Random(seed)
    while True:
        u0 = rng.randrange(1, n)
        v0 = rng.randrange(1, n)
        c1 = rng.randrange(1, n)
        c2 = rng.randrange(1, n)
        R = ext6.pt_add(ext6.scalar_mul(u0, G, F, A, n),
                        ext6.scalar_mul(v0, Qpt, F, A, n), F, A)
        S = ext6.pt_add(ext6.scalar_mul(c1, G, F, A, n),
                        ext6.scalar_mul(c2, Qpt, F, A, n), F, A)
        if R is not None and S is not None:
            return R, S, u0, v0, c1, c2


def run_dlp(inst, solver, seed_alpha, seed_walk, max_attempts=300,
            time_limit=30.0):
    F, A, q, d, n, xs, pts = (inst["F"], inst["A"], inst["q"], inst["d"],
                              inst["n"], inst["xs"], inst["pts"])
    Bx = inst["Bx"]
    m = solver.m
    cols = Bx + 1
    x_index = {x: i for i, x in enumerate(xs)}
    G = pts[xs[0]]
    rng = random.Random(seed_alpha)
    true_alpha = rng.randrange(2, n)
    Qpt = ext6.scalar_mul(true_alpha, G, F, A, n)
    R, S, u, v, c1, c2 = make_walk(F, A, n, G, Qpt, seed_walk)
    rng_reset = random.Random(seed_walk + 777)

    t_start = time.perf_counter()
    rows = []
    attempts = 0
    rel_attempts = 0
    fail_attempts = 0
    total_sols = 0
    total_witnesses = 0
    spurious = 0
    verif_fail = 0
    relation_checks = 0
    solver_time = 0.0
    orbits_total = 0
    stage_orbits_sum = [0] * d
    stage_ord_sum = [0] * d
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
            # fresh random combination (keeps u,v independent; resetting to S
            # would make all later targets multiples of S and collapse row rank)
            while True:
                u = rng_reset.randrange(1, n)
                v = rng_reset.randrange(1, n)
                R = ext6.pt_add(ext6.scalar_mul(u, G, F, A, n),
                                ext6.scalar_mul(v, Qpt, F, A, n), F, A)
                if R is not None:
                    break
        t0 = time.perf_counter()
        st = solver.solve_target(pts, R)
        solver_time += time.perf_counter() - t0
        attempts += 1
        orbits_total += st["orbits"]
        for j in range(d):
            stage_orbits_sum[j] += st["stage_orbits"][j]
            stage_ord_sum[j] += st["stage_ord"][j]
        total_sols += st["expanded_sols"]
        total_witnesses += st["witnesses"]
        spurious += st["spurious"]
        accepted_here = 0
        for tup, signs, key in st["relations"]:
            Psum = None
            for s, x in zip(signs, tup):
                Q = pts[x]
                Q = Q if s > 0 else ext6.pt_neg(Q, F)
                Psum = ext6.pt_add(Psum, Q, F, A)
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
            all_keys.add(key)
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
    # generic baseline on the same instance
    bfound, badds, btime = ext6.bsgs(G, Qpt, n, F, A)
    p_heur = (2 * Bx) ** m / (math.factorial(m) * (q ** d))
    pred_att = (Bx + 1) / p_heur
    return {
        "q": q, "d": d, "m": m, "Q": q ** d, "n": n, "Bx": Bx,
        "Fsize": 2 * Bx, "cols": cols, "attempts": attempts,
        "relations": len(rows), "rel_attempts": rel_attempts,
        "fail_attempts": fail_attempts, "total_sols": total_sols,
        "total_witnesses": total_witnesses, "spurious": spurious,
        "verif_fail": verif_fail, "relation_checks": relation_checks,
        "orbits_per_attempt": solver.orbits_per_attempt,
        "orbits_total": orbits_total,
        "ordered_space": q ** m,
        "ordered_space_total": attempts * (q ** m),
        "stage_orbits_avg": [x / attempts for x in stage_orbits_sum],
        "stage_ord_avg": [x / attempts for x in stage_ord_sum],
        "static_cache_entries": len(solver.base),
        "solver_time": solver_time,
        "solver_ms_per_attempt": 1e3 * solver_time / max(1, attempts),
        "la_time": la_time, "la_calls": la_calls, "la_mat": la_mat,
        "rank": final_rank, "solved": solved, "verified": verified,
        "alpha_true": true_alpha, "alpha_rec": alpha_rec,
        "total_time": total_time, "p_heur": p_heur,
        "pred_attempts": pred_att, "all_keys": all_keys,
        "bsgs_found": bfound, "bsgs_adds": badds, "bsgs_ms": btime * 1e3,
        "bsgs_verified": (bfound == true_alpha),
    }


# ---------------------------------------------------------------------------
# exact support / Macaulay / exponent tables
# ---------------------------------------------------------------------------

def hom(nv, D):
    return math.comb(nv + D - 1, D) if D >= 0 else 0


def froberg_generic(nvars, neqs, deg, cap=500):
    peak = (0, 0)
    for D in range(cap + 1):
        kmax = min(neqs, D // deg)
        h = 0
        for k in range(kmax + 1):
            h += (-1) ** k * math.comb(neqs, k) * hom(nvars, D - deg * k)
        if h <= 0:
            return dict(deg_reg=D, cols_at_reg=hom(nvars, D),
                        peak_deg=peak[0], peak_hilbert=peak[1])
        if h > peak[1]:
            peak = (D, h)
    raise RuntimeError("Froberg cap")


def exponent_info(d, m):
    """Heuristic exponents in q for E(F_{q^d}), factor base x in F_q.

    Plain whole-FB: S(q)*q^{d-m+1} + LA q^2; total with S=q^{o(1)} is
    max(d-m+1, 2).
    Plain subset-opt: choose B=q^a, a=min(1,d/(m+1)); exponent max(2a, ...).
    Double large prime (m>=2): balance a=(d-1)/m if <=1 else a=1; exponent
    2(d-1)/m if m>=d-1 else max(d-m+1,2).
    """
    plain_whole = max(d - m + 1, 2)
    a = min(1.0, d / (m + 1))
    # subset-opt plain: attempts q^{d-a(m-1)}, LA q^{2a}; both equal when balanced
    if d / (m + 1) <= 1:
        plain_subset = 2 * d / (m + 1)
    else:
        plain_subset = max(d - m + 1, 2)
    if m >= 2:
        if m >= d - 1:
            lp = 2 * (d - 1) / m
        else:
            lp = max(d - m + 1, 2)
    else:
        lp = None
    return dict(plain_whole=plain_whole, plain_subset=plain_subset,
                lp=lp, a_opt=d / (m + 1))


def system_info(d, m):
    D = 2 ** (m - 1)
    total = m * D
    sym_support = math.comb(D + m, m)
    dense_support = (D + 1) ** m
    rows = []
    # direct unsymmetrized descended system: df = d equations in m vars
    direct = dict(vars=m, eqs=d, deg_var=D, total_deg=total,
                  support=dense_support, coeffs=d * dense_support,
                  init_deg=total, init_cols=hom(m, total))
    # symmetrized e-system: d equations total e-degree <= D in m vars
    sym = dict(vars=m, eqs=d, total_deg=D, support=sym_support,
               coeffs=d * sym_support, init_deg=D,
               init_cols=hom(m, D), froberg=froberg_generic(m, d, D))
    return direct, sym


def print_cost_tables():
    print("== 1. Cost / exponent / representation table across small degrees ==")
    print("E/F_{q^d}, generic prime-order n~q^d, factor base x in F_q (|F|~q).")
    print("Exponents in q (heuristic, NOT proved); BSGS=(q^d)^{1/2}=q^{d/2}.")
    print("plain_whole: whole-FB plain max(d-m+1,2); plain_subset: optimized-B plain;")
    print("LP: double-large-prime balance (None for m=1); m=d-1 row highlighted.")
    print(" d m  role          plain_whole plain_subset LP    BSGS  p_heur(B=q/2)  attempts(B=q/2)")
    variants = []
    for d in range(2, 7):
        ms = set()
        ms.add(d)
        ms.add(d - 1)
        if d % 2 == 0:
            ms.add(d // 2)
        else:
            ms.add(d // 2)
            ms.add(d // 2 + 1)
        if d >= 3:
            ms.add(2)
        for m in sorted(ms):
            if m < 1 or m > d:
                continue
            if m == d:
                role = "balanced d"
            elif m == d - 1:
                role = "reduced d-1"
            elif d % 2 == 0 and m == d // 2:
                role = "half d/2"
            elif d % 2 == 1 and m == d // 2:
                role = "floor d/2"
            elif d % 2 == 1 and m == d // 2 + 1:
                role = "ceil d/2"
            else:
                role = "low m"
            variants.append((d, m, role))
    for d, m, role in variants:
        ei = exponent_info(d, m)
        # generic B_x~q/2 => |F|~q; p~q^{m-d}/m!, attempts ~ (q/2)/p
        p_exp = m - d
        if m <= d:
            p_str = f"q^{p_exp}/" + str(math.factorial(m))
            att_str = f"{math.factorial(m)/2:g} q^{d-m+1}"
        else:
            p_str = "~1"
            att_str = "~q"
        lp_str = "n/a" if ei["lp"] is None else f"q^{ei['lp']:.4g}"
        ps = f"{ei['plain_subset']:.4g}"
        print(f"{d:2d} {m:2d}  {role:<12}  {ei['plain_whole']:>11d} {ps:>12} {lp_str:<8} "
              f"{('q^'+str(d/2)):<6} {p_str:<14} {att_str}")

    print()
    print("-- Representation sizes: direct descended vs symmetrized e-variables --")
    print("D=2^(m-1) per-variable degree; direct: total deg mD, box (D+1)^m;")
    print("sym: d eqs total e-deg <= D, simplex support C(D+m,m), initial Macaulay D.")
    print("Froberg is generic-form estimate for d equations deg D in m vars (m+1 eqs).")
    print(" d m  role        D total  direct_sup/comp direct_coeffs init_cols_D  sym_sup/comp sym_coeffs init_cols_Dsym  froberg_Dreg froberg_maxcols")
    for d, m, role in variants:
        if m == 1:
            D = 1
        direct, sym = system_info(d, m)
        fg = sym["froberg"]
        print(f"{d:2d} {m:2d}  {role:<10} {2**(m-1):2d} {direct['total_deg']:5d} "
              f"{direct['support']:15,d} {direct['coeffs']:14,d} {direct['init_cols']:12,d} "
              f"{sym['support']:12,d} {sym['coeffs']:10,d} {sym['init_cols']:15,d} "
              f"{fg['deg_reg']:13d} {fg['cols_at_reg']:16,d}")

    print()
    print("-- Direct reduction factors (sym vs direct) for m=d-1 --")
    for d in range(2, 7):
        m = d - 1
        direct, sym = system_info(d, m)
        fg = sym["froberg"]
        print(f" d={d} m={m}: support factor {direct['support']/sym['support']:.2f}x, "
              f"coefficient factor {direct['coeffs']/sym['coeffs']:.2f}x, "
              f"initial D columns factor {direct['init_cols']/sym['init_cols']:.1f}x; "
              f"sym Froberg Dreg={fg['deg_reg']} maxcols={fg['cols_at_reg']:,}")
    print(" Tuple-space / implementation baselines for m=d-1 (B_x~q):")
    print("  exact orbit enumeration: attempts~q^2 x C(q+m-1,m)~q^{d+1}/((d-1)!) total,")
    print("    streaming O(1) memory; ordered q^m is (d-1)! larger per attempt.")
    print("  MITM split: table O(q^{ceil((d-1)/2)}) memory, per-target q^{floor((d-1)/2)},")
    print("    total ~q^{2+floor((d-1)/2)} (d=3 q^3, d=4 q^3, d=5 q^4, d=6 q^4).")
    print("  BSGS: q^{d/2}.  All exact enumeration/MITM baselines are above BSGS.")
    print("  d=2,m=1 degeneracy: S_2(x1,xR)=x1-xR=0 has no solution for generic")
    print("    x_R in F_{q^2}\\F_q; the naive yield q^{-1} counts only target x_R in F_q,")
    print("    i.e. R itself already in the factor base (trivial 1-term relation).")
    print()
    print("-- Exponents in group size n=q^d (same-n comparison) --")
    print("  d | m=d-1 reduced plain/LP | balanced m=d plain_whole | balanced subset-opt plain | balanced LP | BSGS")
    for d in range(2, 7):
        red = f"{2/d:.4g}" if d >= 3 else "deg."
        bw = f"{2/d:.4g}"
        bs = f"{2/(d+1):.4g}"
        blp = f"{2*(d-1)/(d*d):.4g}"
        print(f"  {d} | {red:>20} | {bw:>22} | {bs:>25} | {blp:>11} | 0.5")
    print()


# ---------------------------------------------------------------------------
# validation and main
# ---------------------------------------------------------------------------

def validate_solver(solver, inst, ordered_targets_q3=2, ordered_targets_q5=1):
    F, q, d, m = solver.F, solver.q, solver.d, solver.m
    pts, n = inst["pts"], inst["n"]
    rng = random.Random(9001 + 37 * q + 11 * d + m)
    # permutation invariance
    inv_ok = inv_tot = 0
    for _ in range(8):
        tup = [rng.randrange(q) for _ in range(m)]
        xR = rng.randrange(F.Q)
        tc = solver.target_cache(xR)
        v0 = solver.value(tup, tc, xR)
        for _ in range(2):
            perm = tup[:]
            rng.shuffle(perm)
            v1 = solver.value(perm, tc, xR)
            inv_tot += 1
            if v0 == v1:
                inv_ok += 1
            else:
                raise AssertionError(("not symmetric", q, d, m, tup, perm))
    # reachable m-sums -> zero; wrong xR -> nonzero
    zero_ok = zero_tot = nz_ok = nz_tot = 0
    for _ in range(8):
        tup = [rng.randrange(q) for _ in range(m)]
        P = []
        for x in tup:
            Q = pts[x]
            if rng.random() < 0.5:
                Q = ext6.pt_neg(Q, F)
            P.append(Q)
        S = None
        for Q in P:
            S = ext6.pt_add(S, Q, F, inst["A"])
        if S is None:
            continue
        xR = S[0]
        tc = solver.target_cache(xR)
        if solver.value(tup, tc, xR) == 0:
            zero_ok += 1
        zero_tot += 1
        xbad = rng.randrange(F.Q)
        while xbad == xR:
            xbad = rng.randrange(F.Q)
        tcb = solver.target_cache(xbad)
        if solver.value(tup, tcb, xbad) != 0:
            nz_ok += 1
        nz_tot += 1
    # ordered brute-force vs orbit zero sets and stage counts
    G = pts[0]
    targets = []
    made = 0
    while made < (ordered_targets_q3 if q == 3 else ordered_targets_q5):
        tup = [rng.randrange(q) for _ in range(m)]
        S = None
        for x in tup:
            Q = pts[x]
            if rng.random() < 0.5:
                Q = ext6.pt_neg(Q, F)
            S = ext6.pt_add(S, Q, F, inst["A"])
        if S is not None:
            targets.append(S)
            made += 1
    # add one random curve target
    k = rng.randrange(2, n)
    targets.append(ext6.scalar_mul(k, G, F, inst["A"], n))
    match = 0
    for R in targets:
        st = solver.solve_target(pts, R)
        ord_sols, ord_stage = ordered_truth_check(solver, R[0], pts, R)
        exp_sols = set()
        for tup in st["solutions"]:
            for perm in set(itertools.permutations(tup)):
                exp_sols.add(perm)
        assert exp_sols == ord_sols, (q, d, m, R[0], len(exp_sols), len(ord_sols))
        for j in range(d):
            assert st["stage_ord"][j] == ord_stage[j], (q, d, m, R[0], j,
                                                         st["stage_ord"][j], ord_stage[j])
        match += 1
    return dict(perm=(inv_ok, inv_tot), reach=(zero_ok, zero_tot),
                wrong=(nz_ok, nz_tot), ordered_match=(match, len(targets)))


def main():
    t_main = time.perf_counter()
    print("Reduced-arity m=d-1 Semaev index calculus over E(F_{q^d}), d=3,4,5")
    print("(plus d=6 m=5 reference); q=3,5 exact orbit toys and DLP verification.")
    print("FAMILY-SPECIFIC extension-field track; NOT prime-field ECDLP; no")
    print("prime-field O(n^(1/3)) claim.")
    print("Standard: Gaudry-Diem, Semaev + Weil descent, reduced arity m=d-1")
    print("(Joux-Vitse EUROCRYPT 2012 / ePrint 2011/020; Gorla-Massierer Rmk 3.3),")
    print("symmetrized variables (Faugere-Huot-Joux-Renault-Vitse 2014),")
    print("double-large-prime heuristic. Curve-search tries/times below are recorded")
    print("offline constants, not rerun by this script.")
    print("Original: exact fixed-degree S3/S4/S5/S6 evaluators, S_m-orbit solvers,")
    print("same-curve m=d-1 vs m=d measurements and representation/crossover tables.")
    print()
    print_cost_tables()

    print("== 2. Instances, Semaev validation, and ordered-vs-orbit checks ==")
    instances = {}
    for q in (3, 5):
        for d in (3, 4, 5):
            t0 = time.perf_counter()
            inst = setup_curve(q, d)
            instances[(q, d)] = inst
            prm = inst["prm"]
            print(f"  q={q} d={d}: modpoly={prm['modpoly']} A={prm['A']} B={prm['B']} "
                  f"n={inst['n']} Bx={inst['Bx']} |F|={2*inst['Bx']} "
                  f"A,B not in proper subfield=True "
                  f"(recorded search {prm['search_tries']} tries ~{prm['search_s']:.3f}s, "
                  f"field setup {time.perf_counter()-t0:.3f}s)")
        # d=6 reference instances (from M5 fixed curves)
        t0 = time.perf_counter()
        inst = setup_curve(q, 6)
        instances[(q, 6)] = inst
        prm = inst["prm"]
        print(f"  q={q} d=6(ref): A={prm['A']} B={prm['B']} n={inst['n']} "
              f"Bx={inst['Bx']} |F|={2*inst['Bx']} (fixed M5 curve; "
              f"field setup {time.perf_counter()-t0:.3f}s)")
    print()

    solvers = {}
    val_records = {}
    for q in (3, 5):
        for d in (3, 4, 5, 6):
            ms = [d - 1, d] if d <= 5 else [5]
            for m in ms:
                t0 = time.perf_counter()
                inst = instances[(q, d)]
                solver = SemaevSolver(inst, m)
                pre_s = time.perf_counter() - t0
                solvers[(q, d, m)] = (solver, pre_s)
                vr = validate_solver(solver, inst,
                                     ordered_targets_q3=2 if m <= 4 else 1,
                                     ordered_targets_q5=1)
                val_records[(q, d, m)] = vr
                print(f"  q={q} d={d} m={m} ({'reduced' if m==d-1 else ('balanced' if m==d else 'ref m5')}): "
                      f"sym perm {vr['perm'][0]}/{vr['perm'][1]}, "
                      f"reachable zero {vr['reach'][0]}/{vr['reach'][1]}, "
                      f"wrong-xR nonzero {vr['wrong'][0]}/{vr['wrong'][1]}, "
                      f"ordered-zero/stage match {vr['ordered_match'][0]}/{vr['ordered_match'][1]}, "
                      f"static cache {len(solver.base)} entries, orbits/attempt "
                      f"C({q+m-1},{m})={solver.orbits_per_attempt}, pre {pre_s*1e3:.2f} ms")
    print()

    print("== 3. End-to-end q=3,5 DLP runs on same curves/walks (m=d-1 vs m=d) ==")
    results = {}
    print("  Columns: q d m role  n Bx cols attempts(rel_att/fail) relations sols wit spurious/fail")
    print("           orbits/att total_orbit_evals(ordered-space x attempts) static_cache")
    print("           solver_ms/att LA(ms,mat,rank) total_s alpha BSGS(adds,ms) verified")
    for q in (3, 5):
        for d in (3, 4, 5, 6):
            ms = [d - 1, d] if d <= 5 else [5]
            for m in ms:
                solver, pre_s = solvers[(q, d, m)]
                inst = instances[(q, d)]
                # d=6 uses exact M5 alpha/walk seeds; d=3,4,5 share seeds per (q,d)
                if d == 6:
                    sa = 20261215 + 31 * q
                    sw = 20261215 + 100 * q
                else:
                    sa = 20261215 + 31 * q + 1009 * d
                    sw = 20261215 + 100 * q + 2003 * d
                t0 = time.perf_counter()
                res = run_dlp(inst, solver, sa, sw, max_attempts=300,
                              time_limit=25.0)
                wall = time.perf_counter() - t0
                res["pre_s"] = pre_s
                res["wall_s"] = wall
                results[(q, d, m)] = res
                role = "d-1" if m == d - 1 else ("bal" if m == d else "ref5")
                print(f"  q={q} d={d} m={m} {role:>4}: n={res['n']} Bx={res['Bx']} "
                      f"cols={res['cols']} att={res['attempts']} "
                      f"({res['rel_attempts']}/{res['fail_attempts']}) rel={res['relations']} "
                      f"sols={res['total_sols']} wit={res['total_witnesses']} "
                      f"spur={res['spurious']} fail={res['verif_fail']}")
                print(f"    orbits/att={res['orbits_per_attempt']} "
                      f"orbit_evals={res['orbits_total']:,} "
                      f"(ordered space {res['ordered_space']}/att = {res['ordered_space_total']:,}) "
                      f"static_cache={res['static_cache_entries']} p_heur={res['p_heur']:.4f} "
                      f"pred_att={res['pred_attempts']:.1f}")
                print(f"    solver_ms/att={res['solver_ms_per_attempt']:.3f} "
                      f"LA_ms={res['la_time']*1e3:.2f} mat={res['la_mat']} rank={res['rank']} "
                      f"total={res['total_time']:.3f}s wall(incl BSGS)={wall:.3f}s "
                      f"alpha={res['alpha_rec']} (true {res['alpha_true']}) "
                      f"BSGS adds={res['bsgs_adds']} ms={res['bsgs_ms']:.2f} "
                      f"solved={res['solved']} verified={res['verified']} "
                      f"bsgs_ok={res['bsgs_verified']}")
                print(f"    avg stage survivors/att (scalar components 0..j zero): "
                      + ", ".join(f"{v:.2f}" for v in res["stage_orbits_avg"]) +
                      f"  (of {res['orbits_per_attempt']} orbits; ordered: " +
                      ", ".join(f"{v:.2f}" for v in res["stage_ord_avg"]) + ")")
                assert res["solved"] and res["verified"] and res["spurious"] == 0
                assert res["verif_fail"] == 0 and res["bsgs_verified"]
    print()

    # Check d=6 m=5 reference reproduces prior M5 relation counts & alpha
    exp_m5 = {3: (11, 8, 4, 135, 735), 5: (75, 9, 6, 280, 34)}
    print("== 4. d=6 m=5 reference check against M5_EXT6_TOY / M5_SYMMETRIZED ==")
    for q in (3, 5):
        r = results[(q, 6, 5)]
        got = (r["attempts"], r["relations"], r["rel_attempts"],
               r["total_sols"], r["alpha_rec"])
        print(f"  q={q} d=6 m=5: attempts/relations/rel_attempts/ordered_sols/alpha = {got}; "
              f"prior M5 expected {exp_m5[q]} -> match={got == exp_m5[q]}")
        assert got == exp_m5[q]
    print()

    # Comparisons m=d-1 vs m=d on same curve/walk
    print("== 5. Same-curve/walk comparisons: reduced m=d-1 vs balanced m=d ==")
    print("  q d | m=d-1: att rel solver_ms/att orbits/att total | m=d: att rel solver_ms/att orbits/att total")
    print("      | ratios: att_bal/att_red ; solver_time red/bal (=bal_ms/red_ms speedup) ; total_bal/total_red")
    for q in (3, 5):
        for d in (3, 4, 5):
            a = results[(q, d, d - 1)]
            b = results[(q, d, d)]
            print(f"  {q} {d} | {a['attempts']:4d} {a['relations']:3d} "
                  f"{a['solver_ms_per_attempt']:8.3f} {a['orbits_per_attempt']:3d} "
                  f"{a['total_time']:7.3f}s | {b['attempts']:4d} {b['relations']:3d} "
                  f"{b['solver_ms_per_attempt']:8.3f} {b['orbits_per_attempt']:3d} "
                  f"{b['total_time']:7.3f}s | "
                  f"att {b['attempts']/a['attempts']:.2f}x; "
                  f"solver red/bal {a['solver_ms_per_attempt']/b['solver_ms_per_attempt']:.3f}x "
                  f"(speedup {b['solver_ms_per_attempt']/a['solver_ms_per_attempt']:.2f}x); "
                  f"total {b['total_time']/a['total_time']:.2f}x")
    print()
    print("== 6. Practical crossover d=5 vs d=6 reduced arity (m=4 vs m=5) ==")
    for q in (3, 5):
        r5 = results[(q, 5, 4)]
        r6 = results[(q, 6, 5)]
        print(f"  same q={q}: d=5 m=4: att={r5['attempts']} solver={r5['solver_ms_per_attempt']:.3f}ms/att "
              f"total={r5['total_time']:.3f}s; d=6 m=5: att={r6['attempts']} "
              f"solver={r6['solver_ms_per_attempt']:.3f}ms/att total={r6['total_time']:.3f}s; "
              f"per-attempt speedup d5/d6={r6['solver_ms_per_attempt']/r5['solver_ms_per_attempt']:.2f}x, "
              f"attempt ratio d6/d5={r6['attempts']/r5['attempts']:.2f}x")
    print("  Asymptotic same-group-size n: q_d=n^{1/d}. Reduced arity total ~ S_d(q_d)*q_d^2.")
    print("  d=5 vs d=6 ratio = (S_5/S_6)*n^{2/5-1/3} = (S_5/S_6)*n^{1/15}; d=6 wins as n->inf")
    print("  for fixed S, but measured S_5/S_6 <<1 gives a finite-n crossover window if")
    print("  S_6/S_5 > n^{1/15}.  Balanced m=d has LP q^{2-2/d} (d=5 n^{8/25}=n^{0.32},")
    print("  d=6 n^{5/18}~n^{0.2778}) vs reduced arity LP/plain q^2 (n^{2/5} vs n^{1/3}).")
    print()
    print("  Family-specific only: uses subfield F_q of F_{q^d}; no prime-field ECDLP")
    print("  or practical O(n^{1/3}) claim.  All toy runs verified; no spurious/failures.")
    print("Note: BSGS rows use the same single target Q (alpha column); at q=5,d=6")
    print("the fixed seed gives alpha=34, so that BSGS hit is an unusually cheap one;")
    print("all BSGS times are still orders of magnitude below the index-calculus toys.")
    print(f"Total script wall time: {time.perf_counter() - t_main:.2f}s")


if __name__ == "__main__":
    main()
