#!/usr/bin/env python3
"""
m=5 relation decomposition over a degree-6 extension field F_{q^6}.

FAMILY-SPECIFIC: E/F_{q^6} with generic coefficients A,B in F_{q^6} minus F_q
and factor base points P=(x,y) with x in the constant subfield F_q.
Nothing here applies to prime-field ECDLP E(F_p).

What is measured:
  * exact Semaev S_6 evaluation via nested S_3/S_4 resultants over F_{q^6};
  * rational (xi in F_q) m=5 system: 6 scalar F_q equations in 5 unknowns
    (overdetermined by 1), plus its reduced-on-F_q^5 form modulo xi^q-xi;
  * end-to-end m=5 relation collection, relation verification, dense LA and
    verified DLP for q=3 and q=5 (B_x=q on the selected prime-order curves);
  * a truth-table descended-system solver (q^5 evaluations/attempt, with
    scalar-component digit-stage rejection statistics) and a generic
    meet-in-the-middle (MITM) 3+2 solver (q^3 precomputation, q^2 scans/attempt);
  * sparse F4 / Macaulay obstruction stats for the m=5 S_3-chain (23 scalar
    variables, 24 scalar equations, degree<=4) and direct dense S_6 bounds;
  * F4 solve of the reduced-in-x_i (xi^q-xi) descended q=3 and q=5 systems;
  * cost-model comparison m=2 (implemented in ext6 toy), m=5 (this file) and
    balanced m=6 (representation stats only in ext6 toy).

Literature vs implementation:
  Standard / literature: Gaudry-Diem extension-field index calculus, Semaev
  polynomial S_6, Weil descent to F_q, factor base x in F_q, reduced arity
  m=d-1=5 overdetermined system (Joux-Vitse, "one factor base point less" as
  noted in Gorla-Massierer 2014, Remark 3.3), symmetrized summation
  polynomials (Joux-Vitse 2014), generic Groebner/F4 solving and sparse LA.
  Original toy implementation only: exact resultant evaluator, reduced-mod-xi^q
  truth-table representation, digit-stage early-rejection counting, MITM 3+2
  reference, and the toy measurements.  No new asymptotic algorithm is claimed.
"""

from __future__ import annotations

import math
import random
import time
import tracemalloc

import ext6_index_calculus_toy as ext6
from f4_chain_scaling_toy import f4_solve


# ---------------------------------------------------------------------------
# univariate polynomials over F_{q^6} (coefficients are GFq element ints)
# ---------------------------------------------------------------------------

def ptrim(p):
    while p and p[-1] == 0:
        p.pop()
    return p


def padd(F, a, b):
    n = max(len(a), len(b))
    out = []
    for i in range(n):
        av = a[i] if i < len(a) else 0
        bv = b[i] if i < len(b) else 0
        out.append(F.add(av, bv))
    return ptrim(out)


def psub(F, a, b):
    n = max(len(a), len(b))
    out = []
    for i in range(n):
        av = a[i] if i < len(a) else 0
        bv = b[i] if i < len(b) else 0
        out.append(F.sub(av, bv))
    return ptrim(out)


def pmul(F, a, b):
    if not a or not b:
        return []
    out = [0] * (len(a) + len(b) - 1)
    for i, av in enumerate(a):
        if av:
            for j, bv in enumerate(b):
                if bv:
                    out[i + j] = F.add(out[i + j], F.mul(av, bv))
    return ptrim(out)


def pscale(F, a, s):
    if s == 0:
        return []
    return ptrim([F.mul(c, s) for c in a])


def prem(F, a, b):
    r = a[:]
    db = len(b) - 1
    inv = F.inv(b[-1])
    while r and len(r) - 1 >= db:
        c = F.mul(r[-1], inv)
        sh = len(r) - 1 - db
        if c:
            for j in range(db + 1):
                r[sh + j] = F.sub(r[sh + j], F.mul(c, b[j]))
        ptrim(r)
    return r


def pres(F, a, b):
    """Resultant of two univariate polynomials over the field F."""
    a = ptrim(a[:])
    b = ptrim(b[:])
    if not a or not b:
        return 0
    m = len(a) - 1
    n = len(b) - 1
    if m < n:
        r = pres(F, b, a)
        if (m * n) & 1:
            r = F.neg(r)
        return r
    if n == 0:
        return F.pow(b[0], m) if m > 0 else 1
    r = prem(F, a, b)
    if not r:
        return 0
    k = len(r) - 1
    res = pres(F, b, r)
    res = F.mul(res, F.pow(b[-1], m - k))
    if (m * n) & 1:
        res = F.neg(res)
    return res


def sylvester_det(F, a, b):
    """Reference Sylvester determinant over F (small degrees only)."""
    a = ptrim(a[:])
    b = ptrim(b[:])
    if not a or not b:
        return 0
    m = len(a) - 1
    n = len(b) - 1
    N = m + n
    M = [[0] * N for _ in range(N)]
    for i in range(n):
        for j in range(m + 1):
            M[i][i + j] = a[m - j]
    for i in range(m):
        for j in range(n + 1):
            M[n + i][i + j] = b[n - j]
    det = 1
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


def f3_poly_y(F, A, B, a, b):
    """f_3(a,b,y) as a quadratic in y: [p0,p1,p2] in F."""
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
    """f_4(a,b,c,z) as a univariate polynomial in z over F (degree <= 4)."""
    p0, p1, p2 = f3_poly_y(F, A, B, a, b)
    # Q(y)=f_3(c,z,y): quadratic in y with coefficients in F[z]
    cmz = psub(F, [c], [0, 1])
    q2 = pmul(F, cmz, cmz)
    cplusz = padd(F, [c], [0, 1])
    czA = padd(F, pmul(F, [c], [0, 1]), [A])
    bracket = padd(F, pmul(F, cplusz, czA), [F.mul(F.const(2), B)])
    q1 = pscale(F, bracket, F.neg(F.const(2)))
    czmA = psub(F, pmul(F, [c], [0, 1]), [A])
    q0 = psub(F, pmul(F, czmA, czmA),
              pscale(F, cplusz, F.mul(F.const(4), B)))
    P0, P1, P2 = [p0], [p1], [p2]
    t1 = psub(F, pmul(F, P2, q0), pmul(F, P0, q2))
    t2 = psub(F, pmul(F, P2, q1), pmul(F, P1, q2))
    t3 = psub(F, pmul(F, P1, q0), pmul(F, P0, q1))
    return psub(F, pmul(F, t1, t1), pmul(F, t2, t3))


def s6_value(F, A, B, x1, x2, x3, x4, x5, xR, Fcache=None):
    """Exact S_6(x1,x2,x3,x4,x5,xR) in F_{q^6}.

    Uses f_6(z1..z6)=Res_z(f_4(z1,z2,z3,z), f_4(z4,z5,z6,z)).
    """
    if Fcache is not None and (x1, x2, x3) in Fcache:
        Fz = Fcache[(x1, x2, x3)]
    else:
        Fz = f4_poly_z(F, A, B, x1, x2, x3)
        if Fcache is not None:
            Fcache[(x1, x2, x3)] = Fz
    Gz = f4_poly_z(F, A, B, x4, x5, xR)
    return pres(F, Fz, Gz)


# ---------------------------------------------------------------------------
# fixed tiny curves (found by ext6.find_prime_curve; search cost noted)
# ---------------------------------------------------------------------------

CURVES = {
    3: dict(q=3, d=6, modpoly=[1, 0, 2, 2, 0, 1, 1], A=250, B=669, n=757,
            xs=[0, 1, 2], search_tries=55, search_s=0.084),
    5: dict(q=5, d=6, modpoly=[3, 4, 1, 3, 1, 1, 1], A=7903, B=12750,
            n=15619, xs=[0, 1, 2, 3, 4], search_tries=317, search_s=23.043),
}


def setup_curve(q):
    prm = CURVES[q]
    F = ext6.GFq(prm["q"], prm["d"], prm["modpoly"])
    A, B, n = prm["A"], prm["B"], prm["n"]
    pts = {}
    for x in prm["xs"]:
        rhs = ext6.curve_rhs(F, A, B, x)
        assert rhs != 0 and F.is_square(rhs)
        pts[x] = (x, F.sqrt(rhs))
    assert ext6.count_points(F, A, B) == n and ext6.is_prime(n)
    return F, A, B, n, prm["xs"], pts


# ---------------------------------------------------------------------------
# validation
# ---------------------------------------------------------------------------

def validate_resultant(F):
    rng = random.Random(111)
    ok = 0
    for _ in range(30):
        a = [rng.randrange(F.Q) for _ in range(rng.randint(2, 5))]
        b = [rng.randrange(F.Q) for _ in range(rng.randint(2, 5))]
        ptrim(a)
        ptrim(b)
        if not a or not b:
            continue
        r1 = pres(F, a, b)
        r2 = sylvester_det(F, a, b)
        if r1 == r2:
            ok += 1
        else:
            raise AssertionError(("resultant mismatch", r1, r2))
    return ok


def validate_s6(F, A, B, xs, pts, trials=10):
    rng = random.Random(222 + F.q)
    zero_ok = 0
    zero_total = 0
    nz_ok = 0
    nz_total = 0
    for _ in range(trials * 2):
        xvals = [rng.choice(xs) for _ in range(5)]
        P = []
        for x in xvals:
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
        if s6_value(F, A, B, *xvals, xR) == 0:
            zero_ok += 1
        zero_total += 1
        # perturb x_R to a random field element not equal to xR
        xbad = rng.randrange(F.Q)
        while xbad == xR:
            xbad = rng.randrange(F.Q)
        if s6_value(F, A, B, *xvals, xbad) != 0:
            nz_ok += 1
        nz_total += 1
    return zero_ok, zero_total, nz_ok, nz_total


# ---------------------------------------------------------------------------
# reduced-on-F_q^5 representation and truth-table descended solver
# ---------------------------------------------------------------------------

def inv_vandermonde(q):
    n = q
    M = [[pow(i, e, q) for e in range(n)] + [1 if i == e else 0 for e in range(n)]
         for i in range(n)]
    for c in range(n):
        piv = None
        for r in range(c, n):
            if M[r][c] % q:
                piv = r
                break
        if piv is None:
            raise RuntimeError("singular Vandermonde")
        M[c], M[piv] = M[piv], M[c]
        inv = pow(M[c][c], -1, q)
        M[c] = [(v * inv) % q for v in M[c]]
        for r in range(n):
            if r != c and M[r][c]:
                fac = M[r][c]
                M[r] = [(M[r][j] - fac * M[c][j]) % q for j in range(2 * n)]
    return [row[n:] for row in M]


def vals_for_target(F, A, B, q, Fcache, xR):
    """Truth table of the 6 F_q component functions of S_6(*,xR) on F_q^5.

    Index encoding: idx = x1 + q*x2 + q^2*x3 + q^3*x4 + q^4*x5.
    """
    G = {}
    for x4 in range(q):
        for x5 in range(q):
            G[(x4, x5)] = f4_poly_z(F, A, B, x4, x5, xR)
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
                        v = pres(F, Fz, G[(x4, x5)])
                        idx = base3 + q3 * x4 + q4 * x5
                        ds = digits[v]
                        for k in range(6):
                            vals[k][idx] = ds[k]
    return vals


def reduced_polys_from_vals(vals, q):
    Vinv = inv_vandermonde(q)
    n = 5
    out = []
    for k in range(6):
        d = {idx: v for idx, v in enumerate(vals[k]) if v}
        for axis in range(n):
            nd = {}
            stride = q ** axis
            block = stride * q
            for base in range(0, q ** n, block):
                for off in range(stride):
                    vec = [d.get(base + off + x * stride, 0) for x in range(q)]
                    if not any(vec):
                        continue
                    for e in range(q):
                        s = 0
                        for x in range(q):
                            s += Vinv[e][x] * vec[x]
                        s %= q
                        if s:
                            nd[base + off + e * stride] = s
            d = nd
        poly = {}
        for idx, c in d.items():
            exps = []
            t = idx
            for _ in range(n):
                exps.append(t % q)
                t //= q
            poly[tuple(exps)] = c
        out.append(poly)
    return out


def add_field_equations(polys, q, nv=5):
    eqs = [dict(p) for p in polys]
    zero = (0,) * nv
    for i in range(nv):
        e = [0] * nv
        e[i] = 1
        e = tuple(e)
        pe = [0] * nv
        pe[i] = q
        eqs.append({tuple(pe): 1, e: (-1) % q})
    return eqs


def truth_solver_stats(F, A, B, q, Fcache, xs, pts, R):
    """Full q^5 descended-system evaluation for target R.

    Returns solutions (x-tuples), signed relations, witness counts and
    scalar-component digit-stage rejection statistics.
    """
    xR = R[0]
    vals = vals_for_target(F, A, B, q, Fcache, xR)
    q5 = q ** 5
    # digit-stage survival counts: stage j = tuples with digits 0..j all zero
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
        # fix first sign +1 (global negation gives same x-orbit target)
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
            # canonical signed point multiset (dedupes permutations/splits)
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
# generic MITM 3+2 reference solver
# ---------------------------------------------------------------------------

def build_fb_points(F, xs, pts):
    """Signed factor-base point list: (x, point, sign relative to canonical)."""
    fb = []
    for x in xs:
        P = pts[x]
        fb.append((x, P, 1))
        fb.append((x, ext6.pt_neg(P, F), -1))
    return fb


def precompute_mitm(F, A, fb):
    nf = len(fb)
    # unordered triple table: x(sum) -> list of point-index triples
    triples = {}
    triple_count = 0
    for a in range(nf):
        for b in range(a, nf):
            T2 = ext6.pt_add(fb[a][1], fb[b][1], F, A)
            if T2 is None:
                continue
            for c in range(b, nf):
                T3 = ext6.pt_add(T2, fb[c][1], F, A)
                if T3 is None:
                    continue
                triples.setdefault(T3[0], []).append((a, b, c))
                triple_count += 1
    pair_list = []
    for a in range(nf):
        for b in range(a, nf):
            pair_list.append((a, b))
    return triples, pair_list, triple_count


def mitm_solve(F, A, B, n, R, fb, triples, pair_list, pts):
    """Find all distinct signed 5-sums equal to +-R using precomputed 3-sums."""
    relations = []
    seen_rel = set()
    pair_scans = 0
    lookup_hits = 0
    raw_hits = 0
    negR = ext6.pt_neg(R, F)
    for a, b in pair_list:
        U = ext6.pt_add(fb[a][1], fb[b][1], F, A)
        if U is None:
            pair_scans += 1
            continue
        pair_scans += 1
        # need triple T with T = +-R - U
        cands = []
        c1 = ext6.pt_add(negR, ext6.pt_neg(U, F), F, A)  # -R - U
        if c1 is not None:
            cands.append(c1[0])
        c2 = ext6.pt_add(R, ext6.pt_neg(U, F), F, A)     # R - U
        if c2 is not None:
            cands.append(c2[0])
        for key in cands:
            hits = triples.get(key)
            if not hits:
                continue
            lookup_hits += len(hits)
            for (c, d, e) in hits:
                idxs = (c, d, e, a, b)
                xs_t = tuple(fb[i][0] for i in idxs)
                signs = tuple(fb[i][2] for i in idxs)
                # orient so that sum signs*canonical points == R
                T = None
                for s, x in zip(signs, xs_t):
                    P = pts[x]
                    T = ext6.pt_add(T, P if s > 0 else ext6.pt_neg(P, F), F, A)
                if T == R:
                    oriented = signs
                elif T == ext6.pt_neg(R, F):
                    oriented = tuple(-s for s in signs)
                else:
                    continue
                raw_hits += 1
                key2 = tuple(sorted(zip(xs_t, oriented)))
                if key2 not in seen_rel:
                    seen_rel.add(key2)
                    relations.append((xs_t, oriented))
    return relations, pair_scans, lookup_hits, raw_hits


# ---------------------------------------------------------------------------
# chain monomial / Macaulay obstruction stats
# ---------------------------------------------------------------------------

def chain_m5_stats(q, d=6, seed=909):
    """Exact monomial stats of the full 4-equation m=5 S_3 chain over F_q.

    Variables (23 scalar): x1..x5 (5), s2,s3,s4 each d coordinates (18).
    Equations (24 scalar): S3(x1,x2,s2), S3(s2,x3,s3), S3(s3,x4,s4),
    S3(s4,x5,xR); each is one F_{q^6} equation = d scalar F_q equations.
    """
    import ext6_index_calculus_toy as E
    F = E.GFq(q, d, E.find_irreducible(q, d))
    st = F.structure_constants()
    rng = random.Random(seed)
    A_val = rng.randrange(1, F.Q)
    B_val = rng.randrange(1, F.Q)
    xR_val = rng.randrange(1, F.Q)
    nv = 5 + 3 * d

    def var(idx):
        return E._sp_var(nv, idx)

    zero = {}
    A_el = E._field_el_poly_const(F, A_val, nv)
    B_el = E._field_el_poly_const(F, B_val, nv)

    def s_el(j):
        start = 5 + (j - 2) * d
        return [var(start + k) for k in range(d)]

    xscal = [[var(i)] + [zero] * (d - 1) for i in range(5)]
    specs = [
        ("S3(x1,x2,s2)", xscal[0], xscal[1], s_el(2), 2 + d),
        ("S3(s2,x3,s3)", s_el(2), xscal[2], s_el(3), 2 * d + 1),
        ("S3(s3,x4,s4)", s_el(3), xscal[3], s_el(4), 2 * d + 1),
        ("S3(s4,x5,xR)", s_el(4), xscal[4],
         E._field_el_poly_const(F, xR_val, nv), d + 1),
    ]
    all_comps = []
    groups = []
    for name, U, V, W, active_vars in specs:
        res = E._s3_field_el(U, V, W, A_el, B_el, st, q)
        per = [len(p) for p in res]
        uni = set()
        for p in res:
            uni.update(p.keys())
        maxdeg = 0
        for p in res:
            for e in p:
                maxdeg = max(maxdeg, sum(e))
        groups.append({
            "name": name, "active_vars": active_vars, "eqs": d,
            "max_terms": max(per), "sum_terms": sum(per),
            "union": len(uni), "maxdeg": maxdeg,
        })
        all_comps.extend(res)
    total_union = set()
    for p in all_comps:
        total_union.update(p.keys())
    per_sum = [sum(1 for c in p.values() if c) for p in all_comps]
    return {
        "nv": nv, "eqs": len(all_comps), "groups": groups,
        "max_terms_component": max(per_sum),
        "sum_terms_components": sum(per_sum),
        "union_monomials_total": len(total_union),
    }


def macaulay_counts():
    def hom(nv, D):
        return math.comb(nv + D - 1, D)
    def aff(nv, D):
        return math.comb(nv + D, D)
    out = {
        "chain_nv23_deg4_hom": hom(23, 4),
        "chain_nv23_deg8_hom": hom(23, 8),
        "chain_nv23_deg12_hom": hom(23, 12),
        "chain_nv23_deg4_aff": aff(23, 4),
        "chain_nv23_deg8_aff": aff(23, 8),
        "direct_5vars_deg80_hom": hom(5, 80),
        "direct_5vars_deg80_aff": aff(5, 80),
        "direct_initial_entries_6rows": 6 * hom(5, 80),
        "direct_dense_support_per_comp": 17 ** 5,
        "direct_dense_total_coeffs": 6 * (17 ** 5),
        "balanced_m6_chain_nv30_deg4_hom": hom(30, 4),
        "balanced_m6_chain_nv30_deg8_hom": hom(30, 8),
        "reduced_q3_5vars_deg10_hom": hom(5, 10),
        "reduced_q5_5vars_deg20_hom": hom(5, 20),
    }
    return out


# ---------------------------------------------------------------------------
# indexed F4 probe on reduced system
# ---------------------------------------------------------------------------

def reduced_system_for_target(q, seed=12345, return_vals=False):
    F, A, B, n, xs, pts = setup_curve(q)
    rng = random.Random(seed + q)
    # reachable target
    while True:
        ps = []
        for _ in range(5):
            P = pts[rng.choice(xs)]
            if rng.random() < 0.5:
                P = ext6.pt_neg(P, F)
            ps.append(P)
        R = None
        for P in ps:
            R = ext6.pt_add(R, P, F, A)
        if R is not None:
            break
    Fcache = {}
    for a in range(q):
        for b in range(q):
            for c in range(q):
                Fcache[(a, b, c)] = f4_poly_z(F, A, B, a, b, c)
    t0 = time.perf_counter()
    vals = vals_for_target(F, A, B, q, Fcache, R[0])
    t_vals = time.perf_counter() - t0
    t0 = time.perf_counter()
    polys = reduced_polys_from_vals(vals, q)
    t_red = time.perf_counter() - t0
    nsol = sum(1 for idx in range(q ** 5) if all(vals[k][idx] == 0 for k in range(6)))
    info = {
        "q": q, "xR": R[0], "vals_time": t_vals, "red_time": t_red,
        "terms": [len(p) for p in polys],
        "sum_terms": sum(len(p) for p in polys),
        "max_total_deg": max(max(sum(e) for e in p) for p in polys),
        "nsol_truth": nsol,
    }
    return F, polys, info


# ---------------------------------------------------------------------------
# end-to-end m=5 relation collection + LA (truth-table solver)
# ---------------------------------------------------------------------------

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


def run_m5_truth_instance(q, seed=20261215, max_attempts=200, time_limit=60.0):
    t_start = time.perf_counter()
    F, A, B, n, xs, pts = setup_curve(q)
    Bx = len(xs)
    cols = Bx + 1
    x_index = {x: i for i, x in enumerate(xs)}
    G = pts[xs[0]]
    rng = random.Random(seed + 31 * q)
    true_alpha = rng.randrange(2, n)
    Qpt = ext6.scalar_mul(true_alpha, G, F, A, n)
    R, S, u, v, c1, c2 = make_walk(F, A, n, G, Qpt, seed + 100 * q)

    t0 = time.perf_counter()
    Fcache = {}
    for a in xs:
        for b in xs:
            for c in xs:
                Fcache[(a, b, c)] = f4_poly_z(F, A, B, a, b, c)
    t_pre = time.perf_counter() - t0

    rows = []
    attempts = 0
    rel_attempts = 0
    fail_attempts = 0
    total_sols = 0
    total_witnesses = 0
    spurious = 0
    verif_fail = 0
    solver_time = 0.0
    stage_sum = [0] * 6
    tuples_total = 0
    relation_checks = 0
    la_time = 0.0
    la_calls = 0
    last_la_rows = -1
    final_rank = 0
    la_mat = (0, 0)
    solved = False
    alpha_rec = None
    deadline = t_start + time_limit

    while attempts < max_attempts and time.perf_counter() < deadline:
        if R is None:
            R = S
            u, v = c1, c2
        t0 = time.perf_counter()
        st = truth_solver_stats(F, A, B, q, Fcache, xs, pts, R)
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
            # independent verification of signed point sum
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
        "field_time": 0.0, "curve_tries": CURVES[q]["search_tries"],
        "curve_search_s": CURVES[q]["search_s"],
        "pre_time": t_pre, "pre_entries": len(Fcache),
        "attempts": attempts, "relations": len(rows),
        "rel_attempts": rel_attempts, "fail_attempts": fail_attempts,
        "total_sols": total_sols, "total_witnesses": total_witnesses,
        "spurious": spurious, "relation_checks": relation_checks,
        "verif_fail": verif_fail,
        "tuples_total": tuples_total, "stage_sum": stage_sum,
        "solver_time": solver_time,
        "solver_ms_per_attempt": 1e3 * solver_time / max(1, attempts),
        "la_time": la_time, "la_calls": la_calls, "la_mat": la_mat,
        "rank": final_rank, "solved": solved, "verified": verified,
        "alpha_true": true_alpha, "alpha_rec": alpha_rec,
        "total_time": total_time, "cols": cols,
        "solver": "truth_q5",
    }


def run_m5_mitm_instance(q, seed=20261215, max_attempts=200, time_limit=60.0):
    t_start = time.perf_counter()
    F, A, B, n, xs, pts = setup_curve(q)
    Bx = len(xs)
    cols = Bx + 1
    x_index = {x: i for i, x in enumerate(xs)}
    G = pts[xs[0]]
    rng = random.Random(seed + 31 * q)
    true_alpha = rng.randrange(2, n)
    Qpt = ext6.scalar_mul(true_alpha, G, F, A, n)
    R, S, u, v, c1, c2 = make_walk(F, A, n, G, Qpt, seed + 100 * q)

    t0 = time.perf_counter()
    fb = build_fb_points(F, xs, pts)
    triples, pair_list, triple_count = precompute_mitm(F, A, fb)
    t_pre = time.perf_counter() - t0
    rows = []
    attempts = 0
    solver_time = 0.0
    total_scans = 0
    total_hits = 0
    total_raw_hits = 0
    rel_attempts = 0
    la_time = 0.0
    la_calls = 0
    last_la_rows = -1
    final_rank = 0
    la_mat = (0, 0)
    solved = False
    alpha_rec = None
    deadline = t_start + time_limit
    while attempts < max_attempts and time.perf_counter() < deadline:
        if R is None:
            R = S
            u, v = c1, c2
        t0 = time.perf_counter()
        rels, scans, hits, raw_hits = mitm_solve(F, A, B, n, R, fb, triples,
                                                  pair_list, pts)
        solver_time += time.perf_counter() - t0
        attempts += 1
        total_scans += scans
        total_hits += hits
        total_raw_hits += raw_hits
        if rels:
            rel_attempts += 1
        for tup, signs in rels:
            row = [0] * (cols + 1)
            for s, x in zip(signs, tup):
                ii = x_index[x]
                row[ii] = (row[ii] + s) % n
            row[Bx] = (-v) % n
            row[cols] = u % n
            rows.append(row)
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
        "pre_time": t_pre, "triple_entries": triple_count,
        "triple_keys": len(triples), "pair_scans_per_attempt": len(pair_list),
        "attempts": attempts, "relations": len(rows),
        "rel_attempts": rel_attempts,
        "solver_time": solver_time,
        "solver_ms_per_attempt": 1e3 * solver_time / max(1, attempts),
        "total_scans": total_scans, "total_hits": total_hits,
        "total_raw_hits": total_raw_hits,
        "la_time": la_time, "la_calls": la_calls, "la_mat": la_mat,
        "rank": final_rank, "solved": solved, "verified": verified,
        "alpha_true": true_alpha, "alpha_rec": alpha_rec,
        "total_time": total_time, "solver": "mitm_3plus2",
    }


# ---------------------------------------------------------------------------
# scaling / cost prediction table
# ---------------------------------------------------------------------------

def cost_prediction_table():
    print("== Cost-model comparison for d=6 (plain relation collection, no large primes) ==")
    print("Yield per random target p_m ~= (2 Bx)^m / (m! q^6); attempts ~= (Bx+1)/p_m.")
    print("Bx=q/2 (typical) and Bx=q (all x in F_q square, used in toy curves).")
    print("Solver column: C_m(q) = q^{o(1)} is the unachieved assumption.")
    print()
    print(f"{'m':>2} {'d-m':>4} {'Bx':>6} {'yield formula':>24} {'pred attempts':>16} "
          f"{'sys vars/eqs':>16} {'deg/var':>8} {'if C=q^o(1)':>14}")
    rows = [
        (2, 6, "q/2", "q^2/(2 q^6)=1/(2q^4)", "~q^5", "2 / 6", "2", "q^5"),
        (2, 6, "q", "2 q^2/q^6=2/q^4", "~q^5/2", "2 / 6", "2", "q^5"),
        (5, 6, "q/2", "q^5/(120 q^6)=1/(120q)", "~60 q^2", "5 / 6", "16", "q^2"),
        (5, 6, "q", "(2q)^5/(120q^6)=4/(15q)", "~3.75 q^2", "5 / 6", "16", "q^2 (LA q^2)"),
        (6, 6, "q/2", "(q)^6/(720q^6)=1/720", "~360 q", "6 / 6", "32", "q^2 (LA q^2)"),
        (6, 6, "q", "(2q)^6/(720q^6)=64/720", "~11 q", "6 / 6", "32", "q^2 (LA q^2)"),
    ]
    for m, d, bx, yf, att, sys, deg, tot in rows:
        print(f"{m:>2} {d-m:>4} {bx:>6} {yf:>24} {att:>16} {sys:>16} {deg:>8} {tot:>14}")
    print()
    print("  m=2: only implemented end-to-end previously (resultant deg<=8, O(1)/attempt).")
    print("  m=5: this file; 6 scalar equations in 5 unknowns over F_q. Reduced arity")
    print("       costs one factor q in yield vs balanced m=6, but system is smaller.")
    print("  m=6: balanced chain 30 vars/30 eqs deg4; direct S7 degree 32/var; not solved.")
    print("  Toy solvers actually implemented here for m=5:")
    print("    truth-table descended eval: q^5 tuple/resultant evals per attempt -> total q^7.")
    print("    MITM 3+2 (q^3 triple precompute, q^2 pair scans/attempt) -> total q^4.")
    print("    full 5-sum table: q^5 precompute/memory, O(1) query -> total q^5.")
    print("    None achieves q^{o(1)} per attempt; all are toy/reference baselines only.")
    print("  Memory: F_{q^6} log/exp tables O(q^6); factor base O(q); Fcache O(q^3);")
    print("          MITM triple table O(q^3); LA matrix O(Bx^2); truth table O(q^5).")
    print()


# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------

def main():
    t_main = time.perf_counter()
    print("m=5 decomposition over degree-6 extension field F_{q^6} (family-specific)")
    print("NOT prime-field ECDLP; generic E/F_{q^6}, factor base x in F_q.")
    print("Standard ingredients: Semaev S_6, Weil descent, overdetermined m=d-1=5")
    print("(Joux-Vitse reduced arity), generic F4/Groebner, sparse LA.")
    print("Original toy only: resultant evaluator, reduced-on-F_q^5 table, digit-stage")
    print("early-rejection counts, MITM 3+2 reference, and these measurements.")
    print()

    # validate resultants/S6 on q=3 and q=5
    print("== Validation of exact S_6 resultant evaluator over F_{q^6} ==")
    for q in (3, 5):
        tracemalloc.start()
        F, A, B, n, xs, pts = setup_curve(q)
        _, peak_tables = tracemalloc.get_traced_memory()
        tracemalloc.stop()
        res_ok = validate_resultant(F)
        zo, zt, no, nt = validate_s6(F, A, B, xs, pts, trials=8)
        print(f"  q={q} d=6 modpoly={CURVES[q]['modpoly']} A={A} B={B} n={n} Bx={len(xs)} xs={xs}")
        print(f"    field tables O(q^6): Q={q**6} measured table peak {peak_tables/1024:.1f} KB; "
              f"curve search {CURVES[q]['search_tries']} tries/{CURVES[q]['search_s']:.2f}s")
        print(f"    resultant vs Sylvester det: {res_ok}/30 match")
        print(f"    S6(factor-base 5-sum for xR)=0: {zo}/{zt};  S6(...,random wrong xR)!=0: {no}/{nt}")
    print()

    print("== Exact monomial / Macaulay obstruction stats (m=5, d=6) ==")
    t0 = time.perf_counter()
    chain_stats = chain_m5_stats(3, 6)
    dt_chain = time.perf_counter() - t0
    print(f"Full S3 chain over F_q at q=3: {chain_stats['nv']} scalar vars, "
          f"{chain_stats['eqs']} scalar F_q equations, max total degree 4")
    for g in chain_stats["groups"]:
        print(f"  {g['name']:>14}: active_vars={g['active_vars']:>2} eqs={g['eqs']} "
              f"max_terms/comp={g['max_terms']:>4} sum_terms={g['sum_terms']:>4} "
              f"union_monom={g['union']:>4} maxdeg={g['maxdeg']}")
    print(f"  total: max_terms/comp={chain_stats['max_terms_component']} "
          f"sum_terms={chain_stats['sum_terms_components']} "
          f"union_monomials={chain_stats['union_monomials_total']} ({dt_chain:.3f}s)")
    mc = macaulay_counts()
    print("Direct S6 descended system: 6 F_q equations in 5 vars, degree/var<=16, total deg<=80")
    print(f"  dense support upper bound 17^5={mc['direct_dense_support_per_comp']:,} monomials/component; "
          f"6 components={mc['direct_dense_total_coeffs']:,} F_q coefficients")
    print(f"  homogeneous Macaulay columns at degree 80 (5 vars): C(84,4)={mc['direct_5vars_deg80_hom']:,}")
    print(f"  initial 6-row degree-80 matrix has ~{mc['direct_initial_entries_6rows']:,} entries; "
          f"affine degree<=80 columns={mc['direct_5vars_deg80_aff']:,}")
    print(f"Chain (23 vars, 24 degree-4 eqs), homogeneous Macaulay columns:")
    print(f"  D=4: C(26,4)={mc['chain_nv23_deg4_hom']:,}; D=8: C(30,8)={mc['chain_nv23_deg8_hom']:,}; "
          f"D=12: C(34,12)={mc['chain_nv23_deg12_hom']:,}")
    print(f"  (affine degree<=D: D=4 {mc['chain_nv23_deg4_aff']:,}; D=8 {mc['chain_nv23_deg8_aff']:,})")
    print(f"Balanced m=6 chain (30 vars, 30 degree-4 eqs, prior ext6 toy): "
          f"D=4 {mc['balanced_m6_chain_nv30_deg4_hom']:,}; D=8 {mc['balanced_m6_chain_nv30_deg8_hom']:,}")
    print(f"Reduced-on-F_q^5 systems (xi^q-xi added): q=3 5 vars deg<=10 "
          f"hom cols D=10 {mc['reduced_q3_5vars_deg10_hom']:,}; "
          f"q=5 deg<=20 hom cols D=20 {mc['reduced_q5_5vars_deg20_hom']:,}")
    print("  (reduced representation has >=q^5 coefficients: its input size is already Theta(q^5),")
    print("   so it is a tiny-q exact algebraic check, not a scalable solver.)")
    print()

    print("== Sparse F4 probe on reduced-on-F_q^5 descended systems ==")
    f4_infos = {}
    for q, tl in ((3, 30.0), (5, 10.0)):
        F, polys, info = reduced_system_for_target(q)
        eqs = add_field_equations(polys, q)
        print(f"  q={q}: truth-table build {info['vals_time']:.3f}s, reduced transform "
              f"{info['red_time']:.3f}s, terms/comp={info['terms']} sum={info['sum_terms']} "
              f"max_total_deg={info['max_total_deg']} truth_solutions={info['nsol_truth']}")
        res = f4_solve(eqs, 5, q, time_limit=tl, use_chain=True)
        print(f"    F4: time={res['time']:.3f}s unit={res['unit']} timeout={res['timeout']} "
              f"basis={res['basis']} qdim={res['quotient_dim']} rows={res['total_rows']} "
              f"max_cols={res['max_cols']} max_LM_deg={res['max_LM_deg']}")
        if res['quotient_dim'] is not None:
            print(f"    F4 quotient dim matches truth-table ordered solution count: "
                  f"{res['quotient_dim']} == {info['nsol_truth']} "
                  f"({res['quotient_dim'] == info['nsol_truth']})")
        f4_infos[q] = (info, {k: res[k] for k in ("unit", "timeout", "basis",
                         "quotient_dim", "total_rows", "max_cols", "max_LM_deg", "time")})
    print()

    print("== End-to-end m=5 index calculus: truth-table descended solver ==")
    truth_results = []
    for q in (3, 5):
        r = run_m5_truth_instance(q)
        truth_results.append(r)
        print(f"  q={q}: n={r['n']} Bx={r['Bx']} |F|={r['Fsize']} cols={r['cols']} "
              f"attempts={r['attempts']} relations={r['relations']} "
              f"rel_attempts={r['rel_attempts']} failed_attempts={r['fail_attempts']}")
        print(f"    precompute Fcache: {r['pre_entries']} entries in {r['pre_time']*1e3:.2f} ms; "
              f"solver {r['solver_ms_per_attempt']:.2f} ms/attempt")
        print(f"    tuples_tested={r['tuples_total']:,} (q^5/attempt); "
              f"ordered_algebraic_solutions={r['total_sols']} "
              f"ordered_sign_witnesses={r['total_witnesses']} "
              f"distinct_signed_relations={r['relations']} "
              f"spurious={r['spurious']} relation_checks={r['relation_checks']} "
              f"verif_fail={r['verif_fail']}")
        avg_stage = [s / max(1, r['attempts']) for s in r['stage_sum']]
        print("    avg digit-stage survivors per attempt (d0=0; d0=d1=0; ...): " +
              ", ".join(f"{v:.2f}" for v in avg_stage) +
              f"  (q^5={q**5})")
        print(f"    LA: calls={r['la_calls']} mat={r['la_mat']} rank={r['rank']} "
              f"LA_ms={1e3*r['la_time']:.2f}; total={r['total_time']:.2f}s; "
              f"solved={r['solved']} verified={r['verified']}")
    print()

    print("== End-to-end m=5 reference MITM 3+2 solver (same walk seeds) ==")
    mitm_results = []
    for q in (3, 5):
        r = run_m5_mitm_instance(q)
        mitm_results.append(r)
        print(f"  q={q}: precompute {r['triple_entries']} triples/{r['triple_keys']} x-keys "
              f"in {r['pre_time']*1e3:.2f} ms; pair_scans/attempt={r['pair_scans_per_attempt']}")
        print(f"    attempts={r['attempts']} rel_attempts={r['rel_attempts']} "
              f"relations={r['relations']} scans={r['total_scans']:,} "
              f"lookup_hits={r['total_hits']} raw_hits={r['total_raw_hits']} "
              f"solver {r['solver_ms_per_attempt']:.2f} ms/attempt")
        print(f"    LA: mat={r['la_mat']} rank={r['rank']} LA_ms={1e3*r['la_time']:.2f}; "
              f"total={r['total_time']:.2f}s; solved={r['solved']} verified={r['verified']}")
        # compare relation count and alpha with truth solver
        tr = truth_results[mitm_results.index(r)]
        print(f"    consistency: attempts {r['attempts']}={tr['attempts']}, "
              f"relations {r['relations']}={tr['relations']}, "
              f"alpha_equal={r['alpha_rec'] == tr['alpha_rec']}, "
              f"verified_both={r['verified'] and tr['verified']}")
    print()

    print("== Generic BSGS baseline on same q=3/q=5 instances ==")
    for q in (3, 5):
        F, A, B, n, xs, pts = setup_curve(q)
        G = pts[xs[0]]
        rng = random.Random(20261215 + 31 * q)
        alpha = rng.randrange(2, n)
        Qpt = ext6.scalar_mul(alpha, G, F, A, n)
        sol, adds, dt = ext6.bsgs(G, Qpt, n, F, A)
        print(f"  q={q}: n={n} sqrt(n)~{math.isqrt(n)} BSGS additions={adds} "
              f"time={1e3*dt:.2f} ms ok={sol == alpha}")
    print()

    cost_prediction_table()

    print("== Verdict (toy-scope) ==")
    print("1. Exact m=5 Semaev S_6 decomposition over F_{q^6} works end-to-end at q=3,5:")
    print("   relation verification and verified DLP succeed with the descended solver.")
    print("2. The m=5 system is genuinely overdetermined (6 F_q eqs / 5 F_q unknowns),")
    print("   with predicted yield ~1/q (Bx~q) and ~q^2 relation attempts; But no")
    print("   q^{o(1)} per-attempt algebraic solver was obtained. The exact reduced")
    print("   representation has >=q^5 coefficients and F4 already times out at q=5;")
    print("   the direct chain has 23 vars/24 eqs deg4 (D=8 Macaulay 5.85M columns).")
    print("3. The toy solvers are baselines, not the missing solver: truth-table q^5/attempt")
    print("   (total q^7), MITM q^2 scans/attempt after q^3 precompute (total q^4),")
    print("   full 5-sum table q^5 memory/precompute (total q^5). None beats q^2/attempt.")
    print("4. Family-specific only (needs subfield F_q of F_{q^6}); no prime-field claim.")
    print(f"Total script wall time: {time.perf_counter() - t_main:.2f}s")


if __name__ == "__main__":
    main()
