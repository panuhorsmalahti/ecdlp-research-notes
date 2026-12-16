#!/usr/bin/env python3
"""
Finite-size m=4 (S5) symmetrized F4 toy on T101 at fixed target T=40.

Builds S5(x1,x2,x3,x4,T=40) quickly by exact integer evaluation on the
[0,8]^4 grid plus tensor Lagrange interpolation (as in tropical_s5_correction),
then recovers symmetrized S5~(e1,e2,e3,e4) directly over F_101 by evaluating
at 495 x-tuples (monomial basis of degree <= 8 in e1..e4) and solving the
495x495 modular Vandermonde system (numpy int64 elimination).  This avoids the
minutes-long SymPy Res_V / sp.symmetrize route for m=4.

Solves for B=4 and B=5 factor bases:
  S5~(e) = 0 and [Z^j](L_S mod g)=0, j=0..3  (4 vars, 5 eqs)
with f4_chain_scaling_toy.f4_solve; compares with brute distinct 4-subsets,
random controls (repeated-only and unreachable), and the direct x-system
(S5(x)=0 plus L_S(x_i)=0).  Exact witness/remainder checks; full timing,
rows/maxcols/qdim accounting.  Scope: single prime-field toy curve T101,
fixed target T=40, B<=5; finite-size constant-factor comparison only.  No
solver, asymptotic, or O(n^(1/3)) claim.
"""
from __future__ import annotations

import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import sys
import itertools
import json
import math
import random
import time
from fractions import Fraction

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
import numpy as np
import f4_chain_scaling_toy as f4
import symmetrized_semaev_toy as symtoy

P, AC, BC, N_ORDER, G = 101, 59, 6, 107, (78, 4)
T_MAIN = 40
T0 = time.perf_counter()


def stamp(msg=""):
    print(f"[{time.perf_counter()-T0:6.2f}s] {msg}", flush=True)


# ---------------------------------------------------------------------------
# 1. Fast exact S5(x1..x4,T=40) by 9^4 grid evaluation + Lagrange interpolation
# ---------------------------------------------------------------------------
X1, X2, X3, X4, U, V = sp.symbols("X1 X2 X3 X4 U V")
ac, bc = AC, BC


def F3(A, Bv, C):
    return sp.expand(
        (A - Bv) ** 2 * C ** 2
        - 2 * ((A + Bv) * (A * Bv + ac) + 2 * bc) * C
        + (A * Bv - ac) ** 2
        - 4 * bc * (A + Bv)
    )


stamp("building S4(x1,x2,x3,V)=Res_U(S3(x1,x2,U),S3(x3,V,U)) symbolically")
t = time.perf_counter()
S4_sym = sp.resultant(F3(X1, X2, U), F3(X3, V, U), U)
t_s4 = time.perf_counter() - t
P4 = sp.Poly(sp.expand(S4_sym), V)
S4_coeff_mons = []
for k in range(5):
    ck = sp.expand(P4.coeff_monomial(V ** k))
    pk = sp.Poly(ck, X1, X2, X3)
    S4_coeff_mons.append(
        [(tuple(int(e) for e in mon), int(c)) for mon, c in pk.terms()])
print(f"S4 build: {t_s4:.3f}s; terms by V^k: "
      f"{[len(x) for x in S4_coeff_mons]} (total {sum(len(x) for x in S4_coeff_mons)})")

NGRID = 9
DFAC = 40320  # 8!
NODES = list(range(NGRID))


def lagrange_scaled_matrix():
    A = [[0] * NGRID for _ in range(NGRID)]
    for r in range(NGRID):
        poly = [Fraction(1)]
        den = Fraction(1)
        for s in NODES:
            if s == r:
                continue
            new = [Fraction(0)] * (len(poly) + 1)
            for i, a in enumerate(poly):
                new[i] += -s * a
                new[i + 1] += a
            poly = new
            den *= (r - s)
        for c in range(NGRID):
            A[c][r] = int(poly[c] / den * DFAC)
    return A


LAGR = lagrange_scaled_matrix()


def eval_s4_coeffs(x1, x2, x3):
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


def exact_s5_terms(Tval):
    ts = time.perf_counter()
    vals = [0] * (NGRID ** 4)
    for x1 in range(NGRID):
        for x2 in range(NGRID):
            for x3 in range(NGRID):
                s4c = eval_s4_coeffs(x1, x2, x3)
                base3 = (x1 * NGRID + x2) * NGRID + x3
                for x4 in range(NGRID):
                    c2 = (x4 - Tval) ** 2
                    c1 = -2 * ((x4 + Tval) * (x4 * Tval + ac) + 2 * bc)
                    c0 = (x4 * Tval - ac) ** 2 - 4 * bc * (x4 + Tval)
                    vals[base3 * NGRID + x4] = \
                        sylvester_res_quartic_quadratic(s4c, [c0, c1, c2])
    t_eval = time.perf_counter() - ts
    ts2 = time.perf_counter()
    arr = vals
    for axis in range(4):
        stride = NGRID ** (3 - axis)
        block = stride * NGRID
        new = arr[:]
        for base in range(0, len(arr), block):
            for off in range(stride):
                line = [arr[base + r * stride + off] for r in range(NGRID)]
                for c in range(NGRID):
                    s = 0
                    Ac = LAGR[c]
                    for r in range(NGRID):
                        s += Ac[r] * line[r]
                    new[base + c * stride + off] = s
        arr = new
    t_int = time.perf_counter() - ts2
    denom = DFAC ** 4
    terms_mod = {}
    exact_count = 0
    for idx, num in enumerate(arr):
        assert num % denom == 0
        c = num // denom
        if c:
            exact_count += 1
            cm = c % P
            if cm:
                a = idx // (NGRID ** 3)
                b = (idx // (NGRID ** 2)) % NGRID
                cc = (idx // NGRID) % NGRID
                d = idx % NGRID
                terms_mod[(a, b, cc, d)] = cm
    return terms_mod, exact_count, t_eval, t_int


stamp(f"grid-evaluating and interpolating exact S5 at T={T_MAIN}")
terms40, exact_count, t_grid_eval, t_grid_int = exact_s5_terms(T_MAIN)
t_s5_grid = t_grid_eval + t_grid_int
print(f"S5 grid T={T_MAIN}: eval={t_grid_eval:.3f}s interp={t_grid_int:.3f}s "
      f"total={t_s5_grid:.3f}s; exact terms={exact_count} (full box 9^4=6561); "
      f"mod-101 terms={len(terms40)}")
dir_dict = terms40
items = list(dir_dict.items())
max_dir_deg = max(sum(k) for k in dir_dict)
per_var_max = [max(k[i] for k in dir_dict) for i in range(4)]
print(f"direct S5 mod101: total_deg_max={max_dir_deg}, per_var_max={per_var_max}, "
      f"holes_in_[0,8]^4={6561-len(dir_dict)}")


def eval_s5_mod(xs):
    pws = []
    for x in xs:
        x %= P
        arr = [1] * 9
        for i in range(1, 9):
            arr[i] = arr[i - 1] * x % P
        pws.append(arr)
    pw0, pw1, pw2, pw3 = pws
    s = 0
    for (i, j, k, l), c in items:
        s += c * pw0[i] * pw1[j] * pw2[k] * pw3[l]
    return s % P


def elem_mod(xs):
    x1, x2, x3, x4 = xs
    return ((x1 + x2 + x3 + x4) % P,
            (x1 * x2 + x1 * x3 + x1 * x4 + x2 * x3 + x2 * x4 + x3 * x4) % P,
            (x1 * x2 * x3 + x1 * x2 * x4 + x1 * x3 * x4 + x2 * x3 * x4) % P,
            (x1 * x2 * x3 * x4) % P)


# ---------------------------------------------------------------------------
# 2. Recover symmetrized S5~(e1..e4) over F_101 by e-monomial interpolation
# ---------------------------------------------------------------------------
stamp("recovering symmetrized S5~(e1..e4) over F_101 (495 degree<=8 monomials)")
mons = [e for e in itertools.product(range(9), repeat=4) if sum(e) <= 8]
nm = len(mons)
assert nm == math.comb(12, 4) == 495
rng_e = random.Random(12345)
pts = [tuple(rng_e.randrange(P) for _ in range(4)) for _ in range(nm + 25)]

t = time.perf_counter()
A = np.zeros((nm, nm), dtype=np.int64)
b = np.zeros(nm, dtype=np.int64)
for r in range(nm):
    xs = pts[r]
    ev = elem_mod(xs)
    pws = []
    for v in ev:
        arr = [1] * 9
        for i in range(1, 9):
            arr[i] = arr[i - 1] * v % P
        pws.append(arr)
    p0, p1, p2, p3 = pws
    for idx, (a, bb, c, d) in enumerate(mons):
        A[r, idx] = p0[a] * p1[bb] % P * p2[c] % P * p3[d] % P
    b[r] = eval_s5_mod(xs)
t_emat = time.perf_counter() - t

t = time.perf_counter()
for col in range(nm):
    if A[col, col] == 0:
        sw = np.nonzero(A[col:, col])[0]
        if len(sw) == 0:
            raise RuntimeError("singular interpolation matrix")
        r = col + int(sw[0])
        A[[col, r]] = A[[r, col]]
        b[[col, r]] = b[[r, col]]
    inv = pow(int(A[col, col]), -1, P)
    A[col] = (A[col] * inv) % P
    b[col] = (b[col] * inv) % P
    if col + 1 < nm:
        fac = A[col + 1:, col].copy()
        A[col + 1:] = (A[col + 1:] - fac[:, None] * A[col][None, :]) % P
        b[col + 1:] = (b[col + 1:] - fac * b[col]) % P
sol = np.zeros(nm, dtype=np.int64)
for col in range(nm - 1, -1, -1):
    sol[col] = (b[col] - int(A[col, col + 1:] @ sol[col + 1:])) % P
t_esolve = time.perf_counter() - t
sym_dict = {mon: int(c) for mon, c in zip(mons, sol) if c}
assert len(sym_dict) == 490
max_sym_deg = max(sum(e) for e in sym_dict)
max_wdeg = max(e[0] + 2 * e[1] + 3 * e[2] + 4 * e[3] for e in sym_dict)
assert max_sym_deg == 8 and max_wdeg == 32
# Verify sym polynomial against direct S5 at extra x-tuples, incl. permuted order
ok_verify = True
for xs in pts[nm:nm + 20] + [tuple(reversed(xs)) for xs in pts[:5]]:
    ev = elem_mod(xs)
    val = 0
    for (a, bb, c, d), coef in sym_dict.items():
        val += (coef * pow(ev[0], a, P) * pow(ev[1], bb, P)
                * pow(ev[2], c, P) * pow(ev[3], d, P))
    if val % P != eval_s5_mod(xs):
        ok_verify = False
assert ok_verify
print(f"e-interp: matrix={t_emat:.3f}s solve={t_esolve:.3f}s; "
      f"sym terms={len(sym_dict)}, max ordinary e-deg={max_sym_deg}, "
      f"weighted e-deg={max_wdeg} (e_i weight i); checks extra+permuted x: {ok_verify}")
print(f"total build for fixed T={T_MAIN}: S4 {t_s4:.3f}s + grid {t_s5_grid:.3f}s "
      f"+ e-interp {t_emat+t_esolve:.3f}s = {t_s4+t_s5_grid+t_emat+t_esolve:.3f}s")


# ---------------------------------------------------------------------------
# 3. Helper functions for remainder equations, brute subsets, direct stats
# ---------------------------------------------------------------------------
def build_rem(S):
    t = time.perf_counter()
    es, Z, rem0 = symtoy.remainder_equations(S, 4, P)
    rem = [dict(d) for d in rem0]
    return rem, time.perf_counter() - t


def brute_distinct(S):
    t = time.perf_counter()
    sols = [comb for comb in itertools.combinations(sorted(S), 4)
            if symtoy.eval_poly_dict(dir_dict, comb, P) == 0]
    return sols, time.perf_counter() - t


def direct_first_step_stats(S, B):
    lm_s5 = f4.poly_lm(dir_dict)
    inv = pow(dir_dict[lm_s5], -1, P)
    S5 = {k: v * inv % P for k, v in dir_dict.items()}
    LMs = [lm_s5]
    basis = [S5]
    for i in range(4):
        poly = f4.L_S_poly(i, S, 4, P)
        LMs.append(f4.poly_lm(poly))
        basis.append(poly)
    pairs = []
    for i in range(len(basis)):
        for j in range(i + 1, len(basis)):
            if all(min(x, y) == 0 for x, y in zip(LMs[i], LMs[j])):
                continue
            l = f4.mon_lcm(LMs[i], LMs[j])
            pairs.append((f4.deg(l), l, i, j))
    d = min(x[0] for x in pairs)
    sel = [x for x in pairs if x[0] == d]
    rows = []
    for (_, l, i, j) in sel:
        rows.append(f4.mul_mon(basis[i], f4.mon_sub(l, LMs[i])))
        rows.append(f4.mul_mon(basis[j], f4.mon_sub(l, LMs[j])))
    allm = set()
    maxrt = 0
    for r in rows:
        allm.update(r.keys())
        maxrt = max(maxrt, len(r))
    return dict(LMs=LMs, initial_terms=[len(x) for x in basis],
                first_step_deg=d, pairs=len(sel), rows=len(rows),
                cols=len(allm), max_row_terms=maxrt)


def reachability(S):
    """Distinct and arbitrary-multiset signed 4-sum reachability of T_MAIN."""
    ptsx = [(x, f4.point_from_x(x, P, AC, BC)) for x in S]
    dist = False
    mult = False
    rep_wit = None
    for comb in itertools.combinations_with_replacement(range(len(S)), 4):
        isd = len(set(comb)) == 4
        for signs in itertools.product((1, -1), repeat=4):
            if signs[0] == -1:
                continue
            R = None
            for idx, sg in zip(comb, signs):
                x, Q = ptsx[idx]
                if sg == -1:
                    Q = (Q[0], (-Q[1]) % P)
                R = f4.ec_add(R, Q, P, AC)
            if R is not None and R[0] == T_MAIN:
                mult = True
                if isd:
                    dist = True
                elif rep_wit is None:
                    rep_wit = (tuple(S[i] for i in comb), signs)
        if dist and mult:
            break
    return dist, mult, rep_wit


# ---------------------------------------------------------------------------
# 4. Fixed T=40 reachable witness and factor bases B=4, B=5
# ---------------------------------------------------------------------------
WIT = [10, 40, 62, 63]
WIT_SIGNS = [1, 1, -1, -1]
R = None
for x, sg in zip(WIT, WIT_SIGNS):
    Q = f4.point_from_x(x, P, AC, BC)
    assert Q is not None
    if sg == -1:
        Q = (Q[0], (-Q[1]) % P)
    R = f4.ec_add(R, Q, P, AC)
assert R is not None and R[0] == T_MAIN
assert symtoy.eval_poly_dict(dir_dict, WIT, P) == 0
S_B4 = list(WIT)
S_B5 = list(WIT) + [44]
print(f"\nMain instance T101 p={P} n={N_ORDER}: T={T_MAIN}, witness x={WIT}, "
      f"signs={WIT_SIGNS}, signed sum x={R[0]}, direct S5(witness)=0")
print(f"factor bases: B4={S_B4}, B5={S_B5}")

for B, S in [(4, S_B4), (5, S_B5)]:
    print(f"\n=== Symmetrized F4, m=4 B={B}, S={S}, T={T_MAIN} ===")
    rem, t_rem = build_rem(S)
    rem_terms = [len(d) for d in rem]
    rem_maxdeg = [max(sum(e) for e in d) for d in rem]
    print(f"remainder eqs: {len(rem)} eqs, terms={rem_terms}, maxdeg={rem_maxdeg}, "
          f"build={t_rem:.3f}s")
    brute, t_brute = brute_distinct(S)
    print(f"brute distinct 4-subsets satisfying S5=0: {len(brute)} sols={brute} "
          f"(time={t_brute:.3f}s)")
    ok_brute = True
    for sol in brute:
        ev = elem_mod(sol)
        if symtoy.eval_poly_dict(sym_dict, ev, P) != 0:
            ok_brute = False
        if any(symtoy.eval_poly_dict(d, ev, P) != 0 for d in rem):
            ok_brute = False
    ev_w = elem_mod(WIT)
    ok_w = (symtoy.eval_poly_dict(sym_dict, ev_w, P) == 0 and
            all(symtoy.eval_poly_dict(d, ev_w, P) == 0 for d in rem))
    print(f"witness e={ev_w}: sym_S5=0 & all rem=0 -> {ok_w}; "
          f"all brute sols satisfy sym system -> {ok_brute}")
    assert ok_brute and ok_w
    sym_eqs = [sym_dict] + rem
    t = time.perf_counter()
    rs = f4.f4_solve(sym_eqs, 4, P, time_limit=15.0)
    ts = time.perf_counter() - t
    print(f"SYM F4: unit={rs['unit']} timeout={rs['timeout']} "
          f"qdim={rs['quotient_dim']} basis={rs['basis']} rows={rs['total_rows']} "
          f"maxcols={rs['max_cols']} maxrowterms={rs['max_row_terms']} "
          f"maxstepdeg={rs['max_step_degree']} maxLMdeg={rs['max_LM_deg']} "
          f"time={ts:.3f}s")
    print(f"  steps={[(s['d'], s['pairs'], s['rows'], s['cols'], s['new'], s['basis']) for s in rs['steps']]}")
    print(f"  std_profile={rs['std_profile']} std_monomials={rs['std_monomials']}")
    assert (not rs['unit']) and (not rs['timeout'])
    assert rs['quotient_dim'] == len(brute)

    ds = direct_first_step_stats(S, B)
    print(f"direct first-step stats: LMs={ds['LMs']} initial_terms={ds['initial_terms']} "
          f"d={ds['first_step_deg']} pairs={ds['pairs']} rows={ds['rows']} "
          f"cols={ds['cols']} maxrowterms={ds['max_row_terms']}")
    if B == 4:
        t = time.perf_counter()
        dir_eqs = [dir_dict] + [f4.L_S_poly(i, S, 4, P) for i in range(4)]
        rd = f4.f4_solve(dir_eqs, 4, P, time_limit=5.0)
        td = time.perf_counter() - t
        print(f"DIR F4 (B=4, full attempt, time_limit=5s): unit={rd['unit']} "
              f"timeout={rd['timeout']} qdim={rd['quotient_dim']} basis={rd['basis']} "
              f"rows={rd['total_rows']} maxcols={rd['max_cols']} "
              f"maxrowterms={rd['max_row_terms']} maxstepdeg={rd['max_step_degree']} "
              f"maxLMdeg={rd['max_LM_deg']} actual_time={td:.3f}s")
        print(f"  steps={[(s['d'], s['pairs'], s['rows'], s['cols'], s['new'], s['basis']) for s in rd['steps']]}")
        print(f"  obstruction: first degree-{rd['max_step_degree']} step builds "
              f"{rd['total_rows']} dense rows x {rd['max_cols']} cols "
              f"(max row terms {rd['max_row_terms']}), adds only "
              f"{rd['steps'][0]['new'] if rd['steps'] else 0} basis element; "
              f"f4_solve time_limit checked only between degree steps, so this one "
              f"Gaussian-elimination step took {td:.3f}s and exceeded 5s.")
        assert rd['timeout'] and rd['quotient_dim'] is None
    else:
        print("DIR F4 (B=5): not run in full (same degree-32 first step, 4 pairs/8 rows/"
              "6457 cols; B=4 already timed out in its first step; time budget <60s)")

# ---------------------------------------------------------------------------
# 5. Random controls (same T=40, sym S5~ fixed): repeated-only and unreachable
# ---------------------------------------------------------------------------
print("\n=== Random controls (T=40, same symmetrized S5~) ===")
CTRL_REP = [15, 39, 65, 79, 10]      # seeded random factor base
CTRL_UNREACH = [62, 40, 0, 5, 94]    # seeded random factor base
for label, S in [("repeated-only multiset", CTRL_REP),
                 ("unreachable multiset", CTRL_UNREACH)]:
    dist, mult, rep_wit = reachability(S)
    brute, _ = brute_distinct(S)
    rem, _ = build_rem(S)
    sym_eqs = [sym_dict] + rem
    t = time.perf_counter()
    rs = f4.f4_solve(sym_eqs, 4, P, time_limit=10.0)
    ts = time.perf_counter() - t
    print(f"{label}: S={S} dist_reach={dist} multiset_reach={mult} "
          f"repeated_witness={rep_wit} brute_distinct_sols={len(brute)}")
    print(f"  SYM F4: unit={rs['unit']} timeout={rs['timeout']} "
          f"qdim={rs['quotient_dim']} basis={rs['basis']} rows={rs['total_rows']} "
          f"maxcols={rs['max_cols']} maxLMdeg={rs['max_LM_deg']} time={ts:.3f}s "
          f"steps={[(s['d'], s['pairs'], s['rows'], s['cols'], s['new']) for s in rs['steps']]}")
    assert (dist is False) and (len(brute) == 0)
    assert rs['unit'] and (not rs['timeout']) and rs['quotient_dim'] is None
    if label.startswith("repeated-only"):
        assert mult is True and rep_wit is not None
    else:
        assert mult is False

# ---------------------------------------------------------------------------
# 6. Summary / scope
# ---------------------------------------------------------------------------
print("\n=== Summary ===")
print(f"- T101 fixed target T={T_MAIN}, witness x={WIT}; S5~ built in "
      f"{t_s4+t_s5_grid+t_emat+t_esolve:.2f}s (S4 {t_s4:.2f}s, grid {t_s5_grid:.2f}s, "
      f"e-interp {t_emat+t_esolve:.2f}s); S5~ has {len(sym_dict)} terms, "
      f"ordinary e-degree {max_sym_deg}, weighted degree {max_wdeg}.")
print(f"- Sym F4 solved B=4 (qdim=1) and B=5 (qdim=2) in ~0.1s each, matching brute "
      f"distinct subsets exactly; remainder terms [2,2,2,2] (deg1) / [3,4,4,4] (deg2).")
print(f"- Direct x-system S5 has {len(dir_dict)} mod-101 terms in [0,8]^4 "
      f"(total deg 32); B=4 full attempt timed out after its first degree-32 step "
      f"(8 rows x 6457 cols, ~38s); B=5 first step has identical 8 rows x 6457 cols.")
print("- Repeated-only multiset control and unreachable control both give sym unit=True "
      "(distinct-x g|L_S encoding excludes repeated x-values).")
print("- Scope: single prime-field toy curve T101 (E:y^2=x^3+59x+6, p=101, n=107, "
      "G=(78,4)), fixed T=40, B=4/5, distinct-x only. Finite-size constant-factor "
      "representation/F4 comparison only; no solver, asymptotic, or O(n^(1/3)) claim.")
print(f"Total wall time: {time.perf_counter()-T0:.2f}s")
