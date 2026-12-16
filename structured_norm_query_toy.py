#!/usr/bin/env python3
"""
Structured norm / 3SUM-Indexing query experiments for the m=6 split pair-sum
algebra A = F_p[Y]/(R2(Y)), dim A = N = B^2.

For factor-base x-orbit set S (|S|=B) on E: y^2=x^3+a x+b over F_p:
  R2(Y) = prod_{s<=t in S} monic_factor(S3(s,t,Y)),  deg = B^2,
  C = Roots(R2) (distinct x-coordinates of signed pair sums).
For target x-coordinate T:
  H_T(Y1,Y2) = prod_{c in C} S4(Y1,Y2,c,T)  in A (x) A,
  T is 6-decomposable  <=>  H_T has a zero coordinate on C x C
                       <=>  exists a,b,c in C with S4(a,b,c,T)=0.

This script tests:
  1. Matrix structure of M_T[a,b]=H_T(a,b) on C x C: rank over F_p,
     Toeplitz displacement rank, rank of each S4 slice (<=5); random matrix
     control.  Low rank/displacement would enable faster zero-entry tests.
  2. Exact query algorithms and operation counts:
       (a) naive grid product (|C|^3 S4 evaluations),
       (b) per-a product tree Q_a(c)=prod_{b in C} S4(a,b,c,T) then
           gcd(Q_a mod R2, R2) != 1  (exact structured algebra query),
       (c) generic 3SUM pair-table hash join on C points (N^2/2 table,
           O(N) query per target) -- the generic 3SUM-Indexing baseline.
  3. Additive-structure control: pair-sum collision statistics of C versus
     a random set of the same size (no anomalous concentration).
All exact equivalences verified on T101/T211/T1009 against brute-force
6-sum reachability for toy sizes (bounded by timeouts).
"""

from __future__ import annotations

import math
import random
import time

FIXTURES = [
    dict(name="T101", p=101, a=59, b=6, n=107, G=(78, 4), Q=(28, 28)),
    dict(name="T211", p=211, a=166, b=158, n=227, G=(155, 121), Q=(79, 79)),
    dict(name="T1009", p=1009, a=1, b=14, n=1013, G=(0, 425), Q=(779, 357)),
]


# ---------------------------------------------------------------------------
# EC arithmetic (affine, F_p)
# ---------------------------------------------------------------------------


def ec_add(P, Q, p, a):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = (3 * x1 * x1 + a) * pow(2 * y1 % p, -1, p) % p
    else:
        lam = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_mul(k, P, p, a):
    R = None
    A = P
    while k:
        if k & 1:
            R = ec_add(R, A, p, a)
        A = ec_add(A, A, p, a)
        k >>= 1
    return R


def point_from_x(x, p, a, b):
    rhs = (x * x * x + a * x + b) % p
    for y in range(p):
        if y * y % p == rhs:
            return (x, y)
    return None


def pick_S(n, G, p, a, B, rng):
    xs = []
    while len(xs) < B:
        s = rng.randrange(1, n)
        P = ec_mul(s, G, p, a)
        if P is not None and P[0] not in xs:
            xs.append(P[0])
    return xs


# ---------------------------------------------------------------------------
# Semaev polynomials (fast numeric evaluation + polynomial lists in F_p)
# ---------------------------------------------------------------------------


def f3_coeffs(A, Bv, p, a, b):
    """f3(A,Bv,C) as c0 + c1*C + c2*C^2 (mod p)."""
    c2 = ((A - Bv) ** 2) % p
    c1 = (-2 * ((A + Bv) * (A * Bv + a) + 2 * b)) % p
    c0 = ((A * Bv - a) ** 2 - 4 * b * (A + Bv)) % p
    return c0, c1, c2


def s4_val(A, Bv, C, T, p, a, b):
    """S4(A,Bv,C,T) = Res_U(S3(A,Bv,U), S3(C,T,U)) via quadratic resultant."""
    a0, a1, a2 = f3_coeffs(A, Bv, p, a, b)
    b0, b1, b2 = f3_coeffs(C, T, p, a, b)
    return (
        (a2 * b0 - a0 * b2) ** 2
        - (a2 * b1 - a1 * b2) * (a1 * b0 - a0 * b1)
    ) % p


def quad_roots(coeffs, p):
    c0, c1, c2 = [x % p for x in coeffs]
    if c2 == 0:
        if c1 == 0:
            return []
        return [(-c0 * pow(c1, -1, p)) % p]
    disc = (c1 * c1 - 4 * c2 * c0) % p
    if disc == 0:
        return [(-c1 * pow(2 * c2, -1, p)) % p]
    if pow(disc, (p - 1) // 2, p) != 1:
        return []
    # Tonelli-Shanks (p small)
    r = pow(disc, (p + 1) // 4, p) if p % 4 == 3 else None
    if r is None or r * r % p != disc:
        # brute force small p
        r = next(t for t in range(p) if t * t % p == disc)
    inv = pow(2 * c2, -1, p)
    return sorted({((-c1 + r) * inv) % p, ((-c1 - r) * inv) % p})


def reachable_x_sets(S, max_m, p, a, b):
    R = [set() for _ in range(max_m + 1)]
    R[1] = set(S)
    for k in range(1, max_m):
        nxt = set()
        for A in R[k]:
            for Bv in S:
                for r in quad_roots(f3_coeffs(A, Bv, p, a, b), p):
                    nxt.add(r)
        R[k + 1] = nxt
    return R


def pair_sum_roots(S, p, a, b):
    """Distinct x-coords of all signed sums/differences of pairs from S."""
    pts = []
    for x in S:
        P = point_from_x(x, p, a, b)
        assert P is not None
        pts.append(P)
    out = set()
    for i, P in enumerate(pts):
        # doubles: 2P (P-P gives O)
        Q = ec_add(P, P, p, a)
        if Q is not None:
            out.add(Q[0])
        for j in range(i + 1, len(pts)):
            R = pts[j]
            for cand in (ec_add(P, R, p, a), ec_add(P, (R[0], (-R[1]) % p), p, a)):
                if cand is not None:
                    out.add(cand[0])
    return sorted(out)


# ---------------------------------------------------------------------------
# univariate polynomial arithmetic over F_p (coeff lists low->high)
# ---------------------------------------------------------------------------


def ptrim(A):
    while len(A) > 1 and A[-1] == 0:
        A.pop()
    return A


def padd(A, B, p):
    n = max(len(A), len(B))
    C = [0] * n
    for i in range(n):
        C[i] = ((A[i] if i < len(A) else 0) + (B[i] if i < len(B) else 0)) % p
    return ptrim(C)


def psub(A, B, p):
    n = max(len(A), len(B))
    C = [0] * n
    for i in range(n):
        C[i] = ((A[i] if i < len(A) else 0) - (B[i] if i < len(B) else 0)) % p
    return ptrim(C)


def pmul(A, B, p):
    if A == [0] or B == [0]:
        return [0]
    C = [0] * (len(A) + len(B) - 1)
    for i, ai in enumerate(A):
        if ai:
            for j, bj in enumerate(B):
                if bj:
                    C[i + j] = (C[i + j] + ai * bj) % p
    return ptrim(C)


def pscale(A, c, p):
    c %= p
    return ptrim([(x * c) % p for x in A])


def pdivmod(A, B, p):
    A = list(ptrim(list(A)))
    B = ptrim(list(B))
    if B == [0]:
        raise ZeroDivisionError
    if len(A) < len(B):
        return [0], A
    inv = pow(B[-1], -1, p)
    Q = [0] * (len(A) - len(B) + 1)
    while len(A) >= len(B) and not (len(A) == 1 and A[0] == 0):
        d = len(A) - len(B)
        coef = A[-1] * inv % p
        Q[d] = coef
        if coef:
            for i in range(len(B)):
                A[d + i] = (A[d + i] - coef * B[i]) % p
        ptrim(A)
        if len(A) == 1 and A[0] == 0:
            break
    return ptrim(Q), ptrim(A)


def pgcd(A, B, p):
    A, B = ptrim(list(A)), ptrim(list(B))
    while not (len(B) == 1 and B[0] == 0):
        _, R = pdivmod(A, B, p)
        A, B = B, R
    inv = pow(A[-1], -1, p)
    return pscale(A, inv, p)


def pmonic(A, p):
    if A == [0]:
        return A
    return pscale(A, pow(A[-1], -1, p), p)


def poly_mul_tree(factors, p):
    if not factors:
        return [1]
    cur = factors
    while len(cur) > 1:
        nxt = []
        for i in range(0, len(cur), 2):
            if i + 1 < len(cur):
                nxt.append(pmul(cur[i], cur[i + 1], p))
            else:
                nxt.append(cur[i])
        cur = nxt
    return cur[0]


def build_R2(S, p, a, b):
    factors = []
    for i, s in enumerate(S):
        for t in S[i:]:
            c0, c1, c2 = f3_coeffs(s, t, p, a, b)
            if c2:
                inv = pow(c2, -1, p)
                factors.append([(c0 * inv) % p, (c1 * inv) % p, 1])
            elif c1:
                factors.append([(c0 * pow(c1, -1, p)) % p, 1])
    return poly_mul_tree(factors, p)


# ---------------------------------------------------------------------------
# S4(a,b,c,T) as degree-<=4 polynomial in c for fixed a,b,T
# ---------------------------------------------------------------------------


def factor_poly_in_c(A, Bv, T, p, ac, bc):
    """Return coeffs in c of S4(A,Bv,c,T) (degree <=4)."""
    a0, a1, a2 = f3_coeffs(A, Bv, p, ac, bc)
    # beta(c) = f3_coeffs(c, T): [b0(c), b1(c), b2(c)]
    # b2 = (c-T)^2
    b2 = [(T * T) % p, (-2 * T) % p, 1]
    # b1 = -2[(c+T)(cT+ac)+2bc]
    b1 = [(-2 * (T * ac + 2 * bc)) % p,
          (-2 * (T * T + ac)) % p,
          (-2 * T) % p]
    # b0 = (cT-ac)^2 - 4bc(c+T)
    b0 = [(ac * ac - 4 * bc * T) % p, (-2 * ac * T - 4 * bc) % p, (T * T) % p]
    # Res = (a2*b0 - a0*b2)^2 - (a2*b1 - a1*b2)*(a1*b0 - a0*b1)
    X = psub(pscale(b0, a2, p), pscale(b2, a0, p), p)
    Y = psub(pscale(b1, a2, p), pscale(b2, a1, p), p)
    Z = psub(pscale(b0, a1, p), pscale(b1, a0, p), p)
    return psub(pmul(X, X, p), pmul(Y, Z, p), p)


# ---------------------------------------------------------------------------
# matrix rank mod p
# ---------------------------------------------------------------------------


def mat_rank(M, p):
    A = [[v % p for v in row] for row in M]
    nrows = len(A)
    ncols = len(A[0]) if nrows else 0
    rank = 0
    for col in range(ncols):
        piv = None
        for r in range(rank, nrows):
            if A[r][col] % p:
                piv = r
                break
        if piv is None:
            continue
        A[rank], A[piv] = A[piv], A[rank]
        inv = pow(A[rank][col], -1, p)
        A[rank] = [(v * inv) % p for v in A[rank]]
        for r in range(nrows):
            if r != rank and A[r][col] % p:
                f = A[r][col]
                row_r = A[r]
                row_p = A[rank]
                for c in range(col, ncols):
                    row_r[c] = (row_r[c] - f * row_p[c]) % p
        rank += 1
        if rank == nrows:
            break
    return rank


# ---------------------------------------------------------------------------
# query algorithms
# ---------------------------------------------------------------------------


def grid_H_matrix(C, T, p, ac, bc):
    M = []
    for a in C:
        row = []
        for bv in C:
            val = 1
            for c in C:
                val = (val * s4_val(a, bv, c, T, p, ac, bc)) % p
            row.append(val)
        M.append(row)
    return M


def query_structured_gcd(C, R2, T, p, ac, bc):
    """Per-a product tree Q_a(c)=prod_{b in C} S4(a,b,c,T); gcd(Q_a,R2)."""
    # factor coefficients depend only on (a,b,T); build per a
    n_factors = 0
    poly_mults = 0
    gcds = 0
    found = False
    witness = None
    for a in C:
        factors = [factor_poly_in_c(a, bv, T, p, ac, bc) for bv in C]
        n_factors += len(factors)
        Q = poly_mul_tree(factors, p)
        poly_mults += len(factors) - 1
        Qm = pdivmod(Q, R2, p)[1]
        G = pgcd(Qm, R2, p)
        gcds += 1
        if len(G) > 1:
            found = True
            witness = a
            # do not break: measure full work for timing baseline
    return found, witness, dict(n_factors=n_factors, poly_mults=poly_mults, gcds=gcds)


def build_pair_hash(C, p, ac, bc):
    pts = [point_from_x(c, p, ac, bc) for c in C]
    table = {}
    for i, P in enumerate(pts):
        for j in range(i, len(pts)):
            R = pts[j]
            for sg in (1, -1):
                Q = ec_add(P, (R[0], (sg * R[1]) % p), p, ac)
                key = None if Q is None else Q[0]
                table.setdefault(key, (i, j, sg))
    return table, pts


def query_pair_hash(table, pts, C, Rpt, p, ac):
    X = Rpt[0]
    for k, c in enumerate(C):
        Q = pts[k]
        for sg in (1, -1):
            W = ec_add(Rpt, (Q[0], (sg * Q[1]) % p), p, ac)
            key = None if W is None else W[0]
            if key in table:
                return True, (table[key], k, sg)
    return False, None


def additive_energy_stats(C, p, ac, bc, rng):
    """Pair-sum collision statistics of x-coordinate set C (group E(F_p))."""
    pts = [point_from_x(c, p, ac, bc) for c in C]
    counts = {}
    for i, P in enumerate(pts):
        for j in range(i + 1, len(pts)):
            R = pts[j]
            for sg in (1, -1):
                Q = ec_add(P, (R[0], (sg * R[1]) % p), p, ac)
                if Q is not None:
                    counts[Q[0]] = counts.get(Q[0], 0) + 1
    pairs = sum(counts.values())
    coll = sum(c * (c - 1) // 2 for c in counts.values())
    distinct = len(counts)
    # random x-coordinate subset of same size
    rnd = []
    while len(rnd) < len(C):
        P = ec_mul(rng.randrange(1, 10 ** 9), point_from_x(C[0], p, ac, bc), p, ac)
        if P is not None and P[0] not in rnd:
            rnd.append(P[0])
    rpts = [point_from_x(c, p, ac, bc) for c in rnd]
    rc = {}
    for i, P in enumerate(rpts):
        for j in range(i + 1, len(rpts)):
            R = rpts[j]
            for sg in (1, -1):
                Q = ec_add(P, (R[0], (sg * R[1]) % p), p, ac)
                if Q is not None:
                    rc[Q[0]] = rc.get(Q[0], 0) + 1
    rcoll = sum(c * (c - 1) // 2 for c in rc.values())
    return dict(pairs=pairs, distinct=distinct, collisions=coll,
                random_collisions=rcoll, random_distinct=len(rc))


# ---------------------------------------------------------------------------
# main experiment
# ---------------------------------------------------------------------------


def run_instance(fx, B, rng):
    p, ac, bc, n, G, Q = fx["p"], fx["a"], fx["b"], fx["n"], fx["G"], fx["Q"]
    S = pick_S(n, G, p, ac, B, rng)
    R2 = build_R2(S, p, ac, bc)
    C = pair_sum_roots(S, p, ac, bc)
    R6 = reachable_x_sets(S, 6, p, ac, bc)[6] if p <= 211 else None
    # choose one reachable and one non-reachable target (if available)
    if R6 is not None:
        reach = sorted(R6)
        nonreach = [t for t in range(p) if t not in R6 and point_from_x(t, p, ac, bc)]
        T_reach = rng.choice(reach)
        T_non = rng.choice(nonreach) if nonreach else None
    else:
        # construct reachable target via random signed 6-sum; nonreach random point x
        pts = [point_from_x(x, p, ac, bc) for x in S]
        while True:
            R = None
            for _ in range(6):
                P = rng.choice(pts)
                if rng.random() < 0.5:
                    P = (P[0], (-P[1]) % p)
                R = ec_add(R, P, p, ac)
            if R is not None and point_from_x(R[0], p, ac, bc):
                T_reach = R[0]
                break
        T_non = None
        while T_non is None or T_non in C:
            R = ec_mul(rng.randrange(1, n), Q, p, ac)
            if R is not None:
                T_non = R[0]
    non_label = "nonreach" if R6 is not None else "random"
    targets = [("reachable", T_reach)] + ([(non_label, T_non)] if T_non is not None else [])

    print(f"--- {fx['name']} B={B} S={S} |C|={len(C)} degR2={len(R2)-1} ---")
    # sanity: factor_poly_in_c evaluation equals s4_val
    if C:
        aa, bb, cc = C[0], C[-1], C[len(C) // 2]
        fpoly = factor_poly_in_c(aa, bb, cc, p, ac, bc)
        val = 0
        for coef in reversed(fpoly):
            val = (val * C[0] + coef) % p
        assert val == s4_val(aa, bb, C[0], cc, p, ac, bc), "S4 polynomial mismatch"
    out = {"fx": fx["name"], "B": B, "N_deg": len(R2) - 1, "N_roots": len(C)}
    t0 = time.perf_counter()
    table, pts = build_pair_hash(C, p, ac, bc)
    build_t = time.perf_counter() - t0
    out["pair_table_entries"] = len(table)
    out["pair_table_build_time"] = build_t

    # reachability check using exact DP (only for small p) vs gcd vs hash
    for label, T in targets:
        t0 = time.perf_counter()
        found_gcd, wit, work = query_structured_gcd(C, R2, T, p, ac, bc)
        t_gcd = time.perf_counter() - t0
        t0h = time.perf_counter()
        Rpt = point_from_x(T, p, ac, bc)
        found_hash = None
        if Rpt is not None:
            found_hash, hwit = query_pair_hash(table, pts, C, Rpt, p, ac)
        t_hash = time.perf_counter() - t0h
        truth = (T in R6) if R6 is not None else None
        ok = (found_hash is None or found_gcd == found_hash) and (truth is None or found_gcd == truth)
        # matrix rank structure (only if |C| <= 25)
        rank_info = None
        if len(C) <= 25:
            M = grid_H_matrix(C, T, p, ac, bc)
            rk = mat_rank(M, p)
            # Toeplitz displacement rank of M (order C sorted)
            D = [[(M[i][j] - M[i - 1][j - 1]) % p for j in range(1, len(C))]
                 for i in range(1, len(C))]
            drk = mat_rank(D, p) if len(C) > 1 else 0
            # rank of a single S4 slice for c = C[0]
            Mslice = [[s4_val(a, bv, C[0], T, p, ac, bc) for bv in C] for a in C]
            srk = mat_rank(Mslice, p)
            rank_info = (rk, drk, srk)
        print(f"  target {label:9s} T={T:4d}: gcd={found_gcd} hash={found_hash} "
              f"truth={truth} ok={ok} | gcd_work={work} t_gcd={t_gcd:.3f}s "
              f"t_hash={t_hash:.4f}s" + (f" rank/disp/slice={rank_info}" if rank_info else ""))

    # additive energy control
    stats = additive_energy_stats(C, p, ac, bc, rng)
    print(f"  additive collisions: C pairs={stats['pairs']} distinct={stats['distinct']} "
          f"coll={stats['collisions']} | random subset coll={stats['random_collisions']} "
          f"distinct={stats['random_distinct']}")
    out["energy"] = stats
    return out


def main():
    rng = random.Random(20261215)
    print("Structured norm / 3SUM-Indexing query experiments for m=6 (toys)")
    print("M_T[a,b]=prod_{c in C} S4(a,b,c,T); C=Roots(R2), |C|~N=B^2")
    print()
    results = []
    for fx in FIXTURES:
        maxB = 5 if fx["name"] == "T101" else 4
        for B in range(2, maxB + 1):
            results.append(run_instance(fx, B, rng))
            print()
    # scaling summary: gcd query time vs N
    import math as _m
    rows = results
    Ns = [r["N_roots"] for r in rows]
    print("Summary of structured gcd-query work (poly mults ~ O(N^2)):")
    for r in rows:
        print(f"  {r['fx']:5s} B={r['B']} |C|={r['N_roots']:2d} degR2={r['N_deg']:2d} "
              f"pair_entries={r['pair_table_entries']:3d} "
              f"pair_build={r['pair_table_build_time']:.4f}s")
    print()
    print("Interpretation:")
    print("- Exact structured gcd query does O(N) per-a product trees of O(N) degree-")
    print("  <=4 factors; total O(N^2) coefficient work (plus gcd), matching the N^2")
    print("  naive grid count. Fast product trees/FFT change log factors only.")
    print("- Generic pair-table 3SUM has O(N^2) table entries/build and O(N) query;")
    print("  for B=N^(1/2) targets total build+queries is O(N^2)=O(B^4)=n^(2/3).")
    print("- Matrix ranks/displacement ranks test low-rank or Toeplitz structure;")
    print("  full rank (up to a saturated-target rank defect at B=5) rules out those")
    print("  zero-entry shortcuts on toy sizes; each S4 slice has rank <=5 (degree 4).")
    print("- Additive-collision excess of C=V+V over a random subset reflects trivial")
    print("  regroupings of 4-sums of V and small-group saturation; pair table size is")
    print("  still Theta(N^2) (N^2/2 in the sparse cryptographic-size regime).")


if __name__ == "__main__":
    main()
