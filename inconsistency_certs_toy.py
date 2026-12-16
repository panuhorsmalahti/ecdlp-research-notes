#!/usr/bin/env python3
"""
Small falsifiable toy for inconsistency/unit certificates of bounded Semaev
decompositions (NOT a DLP solver, NOT m=5/6 at cryptographic scale).

Curves: public prime-order prime-field fixtures T101 and T1009.
Arity:  m=2 (S_3) and m=3 (S_4) only; brute-force grid enumeration.
Factor base: B distinct x-coordinates of actual points of E(F_p), chosen by
a seeded random sample from all x-coordinates on the curve.

For each target T in F_p we compute:
  * truth: whether F_T(x1,...,xm)=0 on S^m (enumerated over the whole grid);
  * exactness control: truth must equal membership of T in the set of
    x-coordinates of all signed sums of m factor-base points;
  * for unsuccessful targets (no grid zero): the unique unit U_T in the split
    algebra A = F_p[x_1,...,x_m]/(g_S(x_i)) with U_T F_T = 1 mod (g_S),
    represented in the standard monomial basis (individual degrees < B).
    We measure its support size, total degree, and verify U_T(s)F_T(s)=1 on
    every grid point.
  * certificate degree theorem check: minimal total degree of a
    Nullstellensatz/Macaulay certificate 1 = A F_T + sum_i V_i g_S(x_i) is
    Delta_T + deg_total(U_T), where Delta_T = total degree of F_T after
    substituting T.  For a few representatives we also check directly at the
    level of A (normal-form linear system) that multiplier degree deg(U_T)-1
    is inconsistent while deg(U_T) is consistent.

All grid enumeration / exact arithmetic below is brute force over tiny p,B.
"""

from __future__ import annotations

import itertools
import random
import time

import sympy as sp


def modinv(a, p):
    return pow(a % p, p - 2, p)


def tonelli(n, p):
    n %= p
    if n == 0:
        return 0
    if pow(n, (p - 1) // 2, p) != 1:
        return None
    if p % 4 == 3:
        return pow(n, (p + 1) // 4, p)
    q = p - 1
    s = 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m, c, t, r = s, pow(z, q, p), pow(n, q, p), pow(n, (q + 1) // 2, p)
    while t != 1:
        i = 1
        t2 = (t * t) % p
        while t2 != 1:
            t2 = (t2 * t2) % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        r = (r * b) % p
        t = (t * b * b) % p
        c = (b * b) % p
        m = i
    return r


def eadd(P, Q, p, a):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = (3 * x1 * x1 + a) * modinv(2 * y1, p) % p
    else:
        lam = (y2 - y1) * modinv(x2 - x1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def eneg(P, p):
    return None if P is None else (P[0], (-P[1]) % p)


def curve_xs(p, a, b):
    out = {}
    for x in range(p):
        rhs = (x * x * x + a * x + b) % p
        y = tonelli(rhs, p)
        if y is not None:
            out[x] = y
    return out


def mat_inv_mod(M, p):
    n = len(M)
    A = [[x % p for x in row] + [1 if i == j else 0 for j in range(n)]
         for i, row in enumerate(M)]
    for col in range(n):
        piv = None
        for r in range(col, n):
            if A[r][col] % p:
                piv = r
                break
        assert piv is not None, "singular Vandermonde"
        A[col], A[piv] = A[piv], A[col]
        inv = modinv(A[col][col], p)
        A[col] = [(x * inv) % p for x in A[col]]
        for r in range(n):
            if r != col and A[r][col] % p:
                f = A[r][col]
                A[r] = [(A[r][j] - f * A[col][j]) % p for j in range(2 * n)]
    return [row[n:] for row in A]


def build_poly_terms(m, ac, bc, p):
    """Sparse terms of S_{m+1} mod p; last exponent is the target T."""
    if m == 2:
        x, y, z = sp.symbols("x y z")
        F = ((x - y) ** 2 * z ** 2
             - 2 * ((x + y) * (x * y + ac) + 2 * bc) * z
             + (x * y - ac) ** 2 - 4 * bc * (x + y))
        P = sp.Poly(sp.expand(F), x, y, z, modulus=p)
        return [(exp, int(c) % p) for exp, c in P.terms() if int(c) % p]
    if m == 3:
        x1, x2, x3, T, U = sp.symbols("x1 x2 x3 T U")

        def F3(A, Bv, C):
            return sp.expand(
                (A - Bv) ** 2 * C ** 2
                - 2 * ((A + Bv) * (A * Bv + ac) + 2 * bc) * C
                + (A * Bv - ac) ** 2
                - 4 * bc * (A + Bv)
            )

        R = sp.resultant(F3(x1, x2, U), F3(x3, T, U), U)
        P = sp.Poly(sp.expand(R), x1, x2, x3, T, modulus=p)
        return [(exp, int(c) % p) for exp, c in P.terms() if int(c) % p]
    raise ValueError("m=2 or 3 only")


def eval_grid(terms, m, S, Tval, p):
    dmax = max(max(e) for e, _ in terms)
    pt = [pow(Tval, d, p) for d in range(dmax + 1)]
    cond = {}
    for exp, coef in terms:
        key = exp[:m]
        cond[key] = (cond.get(key, 0) + coef * pt[exp[m]]) % p
    cond = [(k, v) for k, v in cond.items() if v]
    powers = {s: [pow(s, e, p) for e in range(dmax + 1)] for s in S}
    B = len(S)
    vals = []
    zeros = 0
    for idx in itertools.product(range(B), repeat=m):
        v = 0
        for key, coef in cond:
            term = coef
            for ax, e in enumerate(key):
                term = term * powers[S[idx[ax]]][e] % p
            v += term
        v %= p
        vals.append(v)
        if v == 0:
            zeros += 1
    Delta = max(sum(k) for k, _ in cond)
    return vals, zeros, cond, Delta


def transform_tensor(flat, m, B, W, p):
    """Apply W (power-basis <- node-basis inverse) along every tensor axis."""
    out = list(flat)
    for axis in range(m):
        stride = B ** (m - 1 - axis)
        block = B * stride
        new = [0] * (B ** m)
        for base in range(0, B ** m, block):
            for off in range(stride):
                vec = [out[base + a * stride + off] for a in range(B)]
                for j in range(B):
                    new[base + j * stride + off] = (
                        sum(W[j][a] * vec[a] for a in range(B)) % p
                    )
        out = new
    return out


def inverse_stats(invvals, m, S, p):
    B = len(S)
    V = [[pow(s, j, p) for j in range(B)] for s in S]
    W = mat_inv_mod(V, p)
    flat = transform_tensor(invvals, m, B, W, p)
    supp = 0
    maxdeg = 0
    for idx, val in zip(itertools.product(range(B), repeat=m), flat):
        if val:
            supp += 1
            maxdeg = max(maxdeg, sum(idx))
    return flat, supp, maxdeg, W


def eval_coeff_poly(flat, m, S, p):
    """Evaluate a flat power-basis polynomial at every grid node."""
    B = len(S)
    powers = {s: [pow(s, e, p) for e in range(B)] for s in S}
    out = []
    for node in itertools.product(range(B), repeat=m):
        v = 0
        for idx, coeff in zip(itertools.product(range(B), repeat=m), flat):
            if not coeff:
                continue
            term = coeff
            for ax, e in enumerate(idx):
                term = term * powers[S[node[ax]]][e] % p
            v += term
        out.append(v % p)
    return out


def rank_mod(rows, p):
    if not rows:
        return 0
    A = [[x % p for x in row] for row in rows]
    nr, nc = len(A), len(A[0])
    r = 0
    for c in range(nc):
        piv = None
        for i in range(r, nr):
            if A[i][c] % p:
                piv = i
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = modinv(A[r][c], p)
        A[r] = [(x * inv) % p for x in A[r]]
        for i in range(nr):
            if i != r and A[i][c] % p:
                f = A[i][c]
                A[i] = [(A[i][j] - f * A[r][j]) % p for j in range(nc)]
        r += 1
        if r == nr:
            break
    return r


def normal_form_linear_check(Fvals, Tval, cond, Delta, m, S, p, W, d):
    """
    Check whether there is a multiplier V of total degree <= d with
    normal_form(V * F_T) = 1 in A.  Columns are images of monomials V.
    Returns True iff the linear system is consistent.
    """
    B = len(S)
    G = B ** m
    nodes = list(itertools.product(range(B), repeat=m))
    pmax = max(d, B - 1)
    powers = {s: [pow(s, e, p) for e in range(pmax + 1)] for s in S}
    mono = [e for e in itertools.product(range(d + 1), repeat=m) if sum(e) <= d]
    cols = []
    for e in mono:
        vals = []
        for idx in nodes:
            pv = 1
            for ax in range(m):
                pv = pv * powers[S[idx[ax]]][e[ax]] % p
            vals.append(pv * Fvals[len(vals)] % p)
        coeff = transform_tensor(vals, m, B, W, p)
        cols.append(coeff)
    # matrix rows = G equations, columns = len(mono); append target e_const
    A = [[cols[j][i] for j in range(len(cols))] for i in range(G)]
    b = [1 if i == 0 else 0 for i in range(G)]
    # consistency by rank(A)==rank([A|b])
    rA = rank_mod(A, p)
    Ab = [A[i] + [b[i]] for i in range(G)]
    rAb = rank_mod(Ab, p)
    return rA == rAb


def run_case(name, p, a, b, n, m, B, seed, max_uns_sample=12, do_linear_check=False):
    t0 = time.perf_counter()
    terms = build_poly_terms(m, a, b, p)
    xs = curve_xs(p, a, b)
    assert len(xs) > B
    rnd = random.Random(seed)
    S = rnd.sample(sorted(xs.keys()), B)
    plist = [(s, xs[s]) for s in S]

    # exact reachable x-coordinate set from signed sums of m factor-base points
    reach = set()
    for idx in itertools.product(range(B), repeat=m):
        for signs in itertools.product([1, -1], repeat=m):
            Q = None
            for ii, sg in zip(idx, signs):
                P = plist[ii]
                Q = eadd(Q, P if sg == 1 else eneg(P, p), p, a)
            if Q is not None:
                reach.add(Q[0])

    succ = []
    uns = []
    mismatches = 0
    for T in range(p):
        vals, zeros, cond, Delta = eval_grid(terms, m, S, T, p)
        truth = T in reach
        if (zeros > 0) != truth:
            mismatches += 1
        if zeros > 0:
            succ.append((T, zeros, Delta))
        else:
            uns.append((T, vals, cond, Delta))

    supps, maxdegs, Dmins = [], [], []
    full_support = 0
    sat_degree = 0
    verified = 0
    sample_uns = uns[:min(max_uns_sample, len(uns))]
    linear_check_msg = None
    for T, vals, cond, Delta in sample_uns:
        invvals = [pow(v, p - 2, p) for v in vals]
        flat, supp, maxdeg, W = inverse_stats(invvals, m, S, p)
        # verify U_T(s) * F_T(s) = 1 at every grid node
        Uvals = eval_coeff_poly(flat, m, S, p)
        assert all(Uvals[i] * vals[i] % p == 1 for i in range(B ** m))
        verified += 1
        supps.append(supp)
        maxdegs.append(maxdeg)
        Dmins.append(Delta + maxdeg)
        if supp == B ** m:
            full_support += 1
        if maxdeg == m * (B - 1):
            sat_degree += 1

    if do_linear_check and sample_uns:
        T, vals, cond, Delta = sample_uns[0]
        invvals = [pow(v, p - 2, p) for v in vals]
        flat, supp, maxdeg, W = inverse_stats(invvals, m, S, p)
        d_ok = maxdeg
        d_bad = d_ok - 1
        ok_at_d = normal_form_linear_check(vals, T, cond, Delta, m, S, p, W, d_ok)
        ok_at_bad = normal_form_linear_check(vals, T, cond, Delta, m, S, p, W, d_bad)
        assert ok_at_d and not ok_at_bad
        linear_check_msg = (
            f"normal-form linear check T={T}: multiplier deg {d_bad} inconsistent, "
            f"deg {d_ok} consistent (certificate total degrees {Delta+d_bad} vs {Delta+d_ok})"
        )

    zs = [z for _, z, _ in succ]
    print(f"[{name}] p={p} n={n} m={m} B={B} seed={seed} grid={B**m} "
          f"term_count_poly={len(terms)} poly_time={time.perf_counter()-t0:.2f}s")
    print(f"  S={S}")
    print(f"  exactness: |reachable x|={len(reach)} succ={len(succ)} "
          f"unsucc={len(uns)} mismatches={mismatches}")
    if sample_uns:
        print(f"  unreachable sampled={len(sample_uns)}/{len(uns)}: "
              f"full_support={full_support}/{len(sample_uns)} "
              f"support_range=({min(supps)},{max(supps)})/{B**m} "
              f"maxdegU_range=({min(maxdegs)},{max(maxdegs)}) "
              f"sat_degree_m(B-1)={sat_degree}/{len(sample_uns)} "
              f"Dmin_range=({min(Dmins)},{max(Dmins)}) verified_inverse={verified}")
    print(f"  reachable targets: grid_zero_count min={min(zs)} max={max(zs)} "
          f"distinct={sorted(set(zs))} max_zero_fraction={max(zs)/B**m:.4f}")
    if linear_check_msg:
        print(f"  {linear_check_msg}")
    return time.perf_counter() - t0


def main():
    start = time.perf_counter()
    fixtures = [
        ("T101", 101, 59, 6, 107),
        ("T1009", 1009, 1, 14, 1013),
    ]
    print("Inconsistency/unit-certificate toy (brute force over tiny grids)")
    print("Fixtures: T101 p=101 a=59 b=6 n=107; T1009 p=1009 a=1 b=14 n=1013")
    print("All truth values are exhaustive grid checks; all inverse certificates")
    print("are verified by U_T(s)*F_T(s)=1 on every s in S^m.")
    print()

    # m=2 scaling on T101 and one check on T1009
    run_case("T101", 101, 59, 6, 107, 2, 2, 12345, max_uns_sample=12)
    run_case("T101", 101, 59, 6, 107, 2, 3, 111, max_uns_sample=12)
    run_case("T101", 101, 59, 6, 107, 2, 4, 222, max_uns_sample=12)
    run_case("T101", 101, 59, 6, 107, 2, 5, 12345, max_uns_sample=12,
             do_linear_check=True)
    run_case("T1009", 1009, 1, 14, 1013, 2, 5, 333, max_uns_sample=8)
    print()

    # m=3 (S_4) cases
    run_case("T101", 101, 59, 6, 107, 3, 2, 12345, max_uns_sample=12)
    run_case("T101", 101, 59, 6, 107, 3, 3, 12346, max_uns_sample=12,
             do_linear_check=True)
    run_case("T101", 101, 59, 6, 107, 3, 4, 12347, max_uns_sample=8)
    run_case("T1009", 1009, 1, 14, 1013, 3, 2, 999, max_uns_sample=12)
    run_case("T1009", 1009, 1, 14, 1013, 3, 3, 1000, max_uns_sample=8)
    run_case("T1009", 1009, 1, 14, 1013, 3, 4, 1001, max_uns_sample=8)

    print()
    print(f"total_runtime_s={time.perf_counter()-start:.2f}")
    print("Scope: tiny p,m=2/3,B<=5 brute-force grid/linear-algebra toy; no DLP,")
    print("no relation collection/LA, no m=5/6 run, no asymptotic claim.")


if __name__ == "__main__":
    main()
