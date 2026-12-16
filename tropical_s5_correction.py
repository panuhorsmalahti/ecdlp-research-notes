#!/usr/bin/env python3
"""
Correction evidence for the tropical/Semaev S5 support data.

The old tropical_semaev_toy.py built
    S4_4var = Res_U(F3(X1,X2,U), F3(X3,X4,U))     (no U in result)
    S5_bug  = Res_U(S4_4var, F3(X4,55,U))         (wrong resultant variable)
SymPy returns S4_4var^2 for the second call, which has 5193 symbolic / 5157
mod-101 terms and total degree 6..24 -- not S5.

This script verifies that bug, then computes the true fixed-T S5
    S5 = Res_V(Res_U(F3(x1,x2,U), F3(x3,V,U)), F3(x4,T,V))
by exact integer evaluation on the 9^4 grid x_i=0..8 (degree <=8 in each
variable) and exact tensor Lagrange interpolation.  No existing files are
modified.
"""
from __future__ import annotations

import itertools
import time
from fractions import Fraction

import sympy as sp

T0 = time.perf_counter()
ac, bc, p_mod = 59, 6, 101
X1, X2, X3, X4, U, V = sp.symbols("X1 X2 X3 X4 U V")


def F3(A, Bv, C):
    return sp.expand(
        (A - Bv) ** 2 * C ** 2
        - 2 * ((A + Bv) * (A * Bv + ac) + 2 * bc) * C
        + (A * Bv - ac) ** 2
        - 4 * bc * (A + Bv)
    )


def sparse_terms(expr, syms):
    P = sp.Poly(sp.expand(expr), *syms)
    return {tuple(int(e) for e in mon): int(c) for mon, c in P.terms()}


def sparse_mul(A, B):
    C = {}
    for ma, ca in A.items():
        for mb, cb in B.items():
            m = tuple(x + y for x, y in zip(ma, mb))
            C[m] = C.get(m, 0) + ca * cb
    return {m: c for m, c in C.items() if c}


def stats(mons):
    if not mons:
        return {}
    mons = list(mons)
    nv = len(mons[0])
    degs = sorted({sum(m) for m in mons})
    return {
        "terms": len(mons),
        "total_min": min(sum(m) for m in mons),
        "total_max": max(sum(m) for m in mons),
        "per_var_min": [min(m[i] for m in mons) for i in range(nv)],
        "per_var_max": [max(m[i] for m in mons) for i in range(nv)],
        "widths": [max(m[i] for m in mons) - min(m[i] for m in mons)
                   for i in range(nv)],
    }


def mod_support(terms, p):
    return {m for m, c in terms.items() if c % p}


print("== 1. Old tropical_semaev_toy.py S5-bug verification ==")
t = time.perf_counter()
S4_4var = sp.resultant(F3(X1, X2, U), F3(X3, X4, U), U)
t_s4_old = time.perf_counter() - t
t = time.perf_counter()
S5_bug = sp.resultant(S4_4var, F3(X4, sp.Integer(55), U), U)
t_bug_res = time.perf_counter() - t
S4_terms = sparse_terms(S4_4var, (X1, X2, X3, X4))
S4_sq_terms = sparse_mul(S4_terms, S4_terms)
S5_bug_terms = sparse_terms(S5_bug, (X1, X2, X3, X4))
print(f"S4_4var: S4 step time={t_s4_old:.3f}s; terms={len(S4_terms)}; "
      f"stats={stats(S4_terms)}")
print(f"buggy resultant call time={t_bug_res:.3f}s; "
      f"equals S4_4var^2 exactly: {S5_bug_terms == S4_sq_terms}")
print(f"old 'S5' symbolic support: {stats(S4_sq_terms)}")
print(f"old 'S5' mod101 support:   {stats(mod_support(S4_sq_terms, p_mod))}")
# also demonstrate independence of the substituted T value for the buggy call
S5_bug_other = sp.resultant(S4_4var, F3(X4, sp.Integer(17), U), U)
print("buggy resultant independent of T=55 vs T=17:",
      sp.Poly(sp.expand(S5_bug - S5_bug_other), X1, X2, X3, X4).is_zero)
print(f"[cumulative {time.perf_counter()-T0:.2f}s]")

# ---------------------------------------------------------------------------
# 2. Correct S4(x1,x2,x3,V) and fast exact S5 for fixed T
# ---------------------------------------------------------------------------
print("\n== 2. Correct S4(V) and exact S5 via 9^4 integer grid + interpolation ==")
t = time.perf_counter()
S4_sym = sp.resultant(F3(X1, X2, U), F3(X3, V, U), U)
print(f"correct S4=Res_U(S3(x1,x2,U),S3(x3,V,U)): {time.perf_counter()-t:.3f}s")
P4 = sp.Poly(sp.expand(S4_sym), V)
S4_coeff_mons = []
for k in range(5):
    ck = sp.expand(P4.coeff_monomial(V ** k))
    pk = sp.Poly(ck, X1, X2, X3)
    S4_coeff_mons.append(
        [(tuple(int(e) for e in mon), int(c)) for mon, c in pk.terms()])
print("S4 coefficient term counts by V^k (k=0..4):",
      [len(x) for x in S4_coeff_mons], "total", sum(len(x) for x in S4_coeff_mons))

N = 9
D = 40320  # 8!
nodes = list(range(N))


def lagrange_scaled_matrix():
    A = [[0] * N for _ in range(N)]
    for r in range(N):
        poly = [Fraction(1)]
        den = Fraction(1)
        for s in nodes:
            if s == r:
                continue
            new = [Fraction(0)] * (len(poly) + 1)
            for i, a in enumerate(poly):
                new[i] += -s * a
                new[i + 1] += a
            poly = new
            den *= (r - s)
        for c in range(N):
            q = poly[c] / den * D
            assert q.denominator == 1
            A[c][r] = int(q)
    return A


LAGR = lagrange_scaled_matrix()


def eval_s4_coeffs(x1, x2, x3):
    # powers for small integer grid values
    p1 = [1, x1, x1 * x1, x1 ** 3, x1 ** 4]
    p2 = [1, x2, x2 * x2, x2 ** 3, x2 ** 4]
    p3 = [1, x3, x3 * x3, x3 ** 3, x3 ** 4]
    out = []
    for terms in S4_coeff_mons:
        s = 0
        for (i, j, k), c in terms:
            s += c * p1[i] * p2[j] * p3[k]
        out.append(s)
    return out


def det_bareiss(M):
    a = [row[:] for row in M]
    n = len(a)
    sign = 1
    prev = 1
    for k in range(n - 1):
        if a[k][k] == 0:
            sw = next((r for r in range(k + 1, n) if a[r][k] != 0), None)
            if sw is None:
                return 0
            a[k], a[sw] = a[sw], a[k]
            sign = -sign
        piv = a[k][k]
        for i in range(k + 1, n):
            aik = a[i][k]
            for j in range(k + 1, n):
                a[i][j] = (a[i][j] * piv - aik * a[k][j]) // prev
            a[i][k] = 0
        prev = piv
    return sign * a[n - 1][n - 1]


def sylvester_res_quartic_quadratic(f_asc, g_asc):
    # fixed degrees m=4, n=2 -> 6x6 Sylvester determinant
    F = [f_asc[4], f_asc[3], f_asc[2], f_asc[1], f_asc[0]]
    G = [g_asc[2], g_asc[1], g_asc[0]]
    M = [[0] * 6 for _ in range(6)]
    for i in range(2):
        for j in range(5):
            M[i][i + j] = F[j]
    for i in range(4):
        for j in range(3):
            M[2 + i][i + j] = G[j]
    return det_bareiss(M)


def f3_coeffs_asc(A, Bv):
    # F3(A,Bv,C) as c2*C^2 + c1*C + c0 -> ascending [c0,c1,c2]
    c2 = (A - Bv) ** 2
    c1 = -2 * ((A + Bv) * (A * Bv + ac) + 2 * bc)
    c0 = (A * Bv - ac) ** 2 - 4 * bc * (A + Bv)
    return [sp.expand(c0), sp.expand(c1), sp.expand(c2)]


def exact_s5_terms(Tval):
    t_start = time.perf_counter()
    vals = [0] * (N ** 4)
    for x1 in range(N):
        for x2 in range(N):
            for x3 in range(N):
                s4c = eval_s4_coeffs(x1, x2, x3)
                base3 = (x1 * N + x2) * N + x3
                for x4 in range(N):
                    # G(V)=F3(x4,Tval,V), ascending g0,g1,g2
                    c2 = (x4 - Tval) ** 2
                    c1 = -2 * ((x4 + Tval) * (x4 * Tval + ac) + 2 * bc)
                    c0 = (x4 * Tval - ac) ** 2 - 4 * bc * (x4 + Tval)
                    vals[base3 * N + x4] = sylvester_res_quartic_quadratic(
                        s4c, [c0, c1, c2])
    t_eval = time.perf_counter() - t_start
    # tensor Lagrange interpolation along each of 4 axes
    arr = vals
    for axis in range(4):
        stride = N ** (3 - axis)
        block = stride * N
        new = arr[:]
        for base in range(0, len(arr), block):
            for off in range(stride):
                line = [arr[base + r * stride + off] for r in range(N)]
                for c in range(N):
                    s = 0
                    Ac = LAGR[c]
                    for r in range(N):
                        s += Ac[r] * line[r]
                    new[base + c * stride + off] = s
        arr = new
    denom = D ** 4
    terms = {}
    for idx, num in enumerate(arr):
        assert num % denom == 0
        c = num // denom
        if c:
            a = idx // (N ** 3)
            b = (idx // (N ** 2)) % N
            cc = (idx // N) % N
            d = idx % N
            terms[(a, b, cc, d)] = c
    t_int = time.perf_counter() - t_start
    return terms, t_eval, t_int


def eval_s5_terms(terms, xs):
    total = 0
    x1, x2, x3, x4 = xs
    p1 = [1, x1, x1 * x1, x1 ** 3, x1 ** 4, x1 ** 5, x1 ** 6, x1 ** 7, x1 ** 8]
    p2 = [1, x2, x2 * x2, x2 ** 3, x2 ** 4, x2 ** 5, x2 ** 6, x2 ** 7, x2 ** 8]
    p3 = [1, x3, x3 * x3, x3 ** 3, x3 ** 4, x3 ** 5, x3 ** 6, x3 ** 7, x3 ** 8]
    p4 = [1, x4, x4 * x4, x4 ** 3, x4 ** 4, x4 ** 5, x4 ** 6, x4 ** 7, x4 ** 8]
    for (i, j, k, l), c in terms.items():
        total += c * p1[i] * p2[j] * p3[k] * p4[l]
    return total


def direct_s5_numeric_int(x1, x2, x3, x4, Tval):
    # Independent numeric nested resultants over ZZ -> integer S5 value.
    A1 = [sp.Integer(v) for v in f3_coeffs_asc(x1, x2)]
    # Res_U(F3(x1,x2,U), F3(x3,V,U)) as polynomial in V via sympy on numeric
    # x1,x2,x3, then substitute V=x4? Better: nested univariate resultants:
    u = sp.Symbol("u")
    v = sp.Symbol("v")
    f = A1[2] * u ** 2 + A1[1] * u + A1[0]
    B1 = [sp.Integer(v) for v in [0, 0, 0]]
    # build F3(x3,v,u) directly
    g = sp.expand((x3 - v) ** 2 * u ** 2
                  - 2 * ((x3 + v) * (x3 * v + ac) + 2 * bc) * u
                  + (x3 * v - ac) ** 2 - 4 * bc * (x3 + v))
    s4v = sp.resultant(f, g, u)
    h = ((x4 - sp.Integer(Tval)) ** 2 * v ** 2
         - 2 * ((x4 + sp.Integer(Tval)) * (x4 * sp.Integer(Tval) + ac) + 2 * bc) * v
         + (x4 * sp.Integer(Tval) - ac) ** 2
         - 4 * bc * (x4 + sp.Integer(Tval)))
    return int(sp.resultant(sp.expand(s4v), sp.expand(h), v))


allbox = set(itertools.product(range(9), repeat=4))
corners = sorted(set(itertools.product((0, 8), repeat=4)))
print("full [0,8]^4 lattice points:", len(allbox), "corners:", len(corners))
# box vertices (8 facets, normalized volume 4!*8^4)
print("full-box normalized volume 4!*8^4 =", 24 * 8 ** 4)

# Compute at T=40 (primary correction target)
T_MAIN = 40
terms40, t_eval40, t_int40 = exact_s5_terms(T_MAIN)
print(f"\nT={T_MAIN}: grid eval={t_eval40:.3f}s; full interpolation={t_int40:.3f}s; "
      f"exact terms={len(terms40)}")
st_exact = stats(terms40)
mod101_mon = mod_support(terms40, p_mod)
st_mod = stats(mod101_mon)
print(f"  exact symbolic support (T={T_MAIN}): {st_exact}")
print(f"  mod101 support:                       {st_mod}")
print(f"  exact support missing from [0,8]^4: {len(allbox - set(terms40))}")
print(f"  mod101 support missing from [0,8]^4: {len(allbox - mod101_mon)}")
print(f"  mod101 missing box corners: {[c for c in corners if c not in mod101_mon]}")
# sanity: extra-point interpolation check against independent nested resultant
for pt in [(9, 10, 11, 12), (1, 2, 3, 4), (0, 5, 2, 7)]:
    lhs = eval_s5_terms(terms40, pt)
    rhs = direct_s5_numeric_int(*pt, T_MAIN)
    print(f"  independent check at {pt}: match={lhs == rhs}")
hist = {}
for m in terms40:
    hist[sum(m)] = hist.get(sum(m), 0) + 1
print("  exact degree histogram sum->#terms:",
      {k: hist[k] for k in sorted(hist)})

# T=55 corrects the old T=55 table row; T=65/32/6 validate against published
# s5_symmetrized_output.txt direct counts (6477/6513/6472 mod 101).
cases = [(55, "old TROPICAL table target"),
         (65, "published direct count 6477 check"),
         (32, "published direct count 6513 check"),
         (6, "published direct count 6472 check")]
for Tval, label in cases:
    termsT, t_ev, t_in = exact_s5_terms(Tval)
    modT = mod_support(termsT, p_mod)
    missing_e = len(allbox - set(termsT))
    missing_m = len(allbox - modT)
    print(f"\nT={Tval} ({label}): eval={t_ev:.3f}s total={t_in:.3f}s; "
          f"exact terms={len(termsT)} (missing {missing_e}); "
          f"mod101 terms={len(modT)} (missing {missing_m})")
    print(f"  exact support: {stats(termsT)}")
    print(f"  mod101 support: {stats(modT)}")
    print(f"  mod101 missing box corners: {[c for c in corners if c not in modT]}")
    if Tval == 55:
        sel = [(8, 8, 0, 0), (8, 8, 8, 0), (8, 0, 0, 0), (6, 0, 0, 0),
               (8, 8, 8, 8), (0, 0, 0, 0)]
        print("  selected points (exact, mod101):",
              {q: (q in termsT, q in modT) for q in sel})

# Corrected dense direct m=4 Macaulay columns from true S5 total degree 32
import math
print("\n== Corrected dense Macaulay row direct m=4, n=4, true d4=32 ==")
for D in (32, 34, 64):
    hom = math.comb(4 + D - 1, D)
    aff = math.comb(4 + D, D)
    print(f"D={D}: hom={hom} aff={aff}")

print(f"\nTotal runtime {time.perf_counter()-T0:.2f}s")
