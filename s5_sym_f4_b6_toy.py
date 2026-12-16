#!/usr/bin/env python3
"""
Finite-size robustness follow-up of the symmetrized m=4 (S5) sparse F4 toy
on T101 at fixed target T=40: B=4, B=5, B=6 scaling, controls, and direct
x-system first-step accounting.

Same fast exact build as s5_symmetrized_f4_toy.py: S4 symbolically, S5(T=40)
on the 9^4 integer grid via quartic/quadratic Sylvester resultants + exact
tensor Lagrange interpolation, then S5~(e1..e4) over F_101 by 495-point
e-monomial interpolation.  No existing files are modified.

Scope: single prime-field toy curve T101, fixed T=40, distinct-x branch only.
Finite-size constant-factor representation/F4 comparison only; no solver,
asymptotic, or O(n^(1/3)) claim.
"""
from __future__ import annotations

import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import sys
import itertools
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
# 1. Fast exact S5(x1..x4,T=40): 9^4 grid + tensor Lagrange interpolation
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
# 2. Recover symmetrized S5~(e1..e4) over F_101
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
t_build_total = t_s4 + t_s5_grid + t_emat + t_esolve
print(f"total build for fixed T={T_MAIN}: {t_build_total:.3f}s")
stamp("build complete")


# ---------------------------------------------------------------------------
# 3. Helpers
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
    dense_rows = 0
    for r in rows:
        allm.update(r.keys())
        maxrt = max(maxrt, len(r))
        if len(r) > 100:
            dense_rows += 1
    return dict(LMs=LMs, initial_terms=[len(x) for x in basis],
                first_step_deg=d, pairs=len(sel), rows=len(rows),
                dense_rows=dense_rows, cols=len(allm), max_row_terms=maxrt)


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


def basis_vanishes_at(rs, evalues):
    if rs["timeout"] or rs["quotient_dim"] is None:
        return None
    polys = list(rs["basis_by_lm"].values())
    return all(symtoy.eval_poly_dict(g, ev, P) == 0
               for ev in evalues for g in polys)


# ---------------------------------------------------------------------------
# 4. Main factor bases B=4,5,6 and direct first-step comparison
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
S_B6 = list(WIT) + [44, 2]  # extra curve point x=2 (smallest positive curve x not in B5)
print(f"\nMain instance T101 p={P} n={N_ORDER}: T={T_MAIN}, witness x={WIT}, "
      f"signs={WIT_SIGNS}, signed sum x={R[0]}, direct S5(witness)=0")
print(f"factor bases: B4={S_B4}, B5={S_B5}, B6={S_B6}")

ev_w = elem_mod(WIT)
sym_results = {}
for B, S, tlim in [(4, S_B4, 15.0), (5, S_B5, 15.0), (6, S_B6, 25.0)]:
    print(f"\n=== Symmetrized F4, m=4 B={B}, S={S}, T={T_MAIN} ===")
    assert len(S) == B and len(set(x % P for x in S)) == B
    assert all(f4.point_from_x(x, P, AC, BC) is not None for x in S)
    rem, t_rem = build_rem(S)
    rem_terms = [len(d) for d in rem]
    rem_maxdeg = [max(sum(e) for e in d) for d in rem]
    rem_support_frac = sum(rem_terms) / (4 * math.comb((B - 3) + 4, 4))
    print(f"remainder eqs: {len(rem)} eqs, terms={rem_terms}, maxdeg={rem_maxdeg}, "
          f"support/(4*monomials_deg<={B-3})={rem_support_frac:.2f}, build={t_rem:.3f}s")
    brute, t_brute = brute_distinct(S)
    print(f"brute distinct 4-subsets satisfying S5=0 (C({B},4)={math.comb(B,4)}): "
          f"{len(brute)} sols={brute} (time={t_brute:.3f}s)")
    ok_brute = True
    for sol in brute:
        ev = elem_mod(sol)
        if symtoy.eval_poly_dict(sym_dict, ev, P) != 0:
            ok_brute = False
        if any(symtoy.eval_poly_dict(d, ev, P) != 0 for d in rem):
            ok_brute = False
    ok_w = (symtoy.eval_poly_dict(sym_dict, ev_w, P) == 0 and
            all(symtoy.eval_poly_dict(d, ev_w, P) == 0 for d in rem))
    print(f"witness e={ev_w}: sym_S5=0 & all rem=0 -> {ok_w}; "
          f"all brute sols satisfy sym system -> {ok_brute}")
    assert ok_brute and ok_w
    sym_eqs = [sym_dict] + rem
    t = time.perf_counter()
    rs = f4.f4_solve(sym_eqs, 4, P, time_limit=tlim)
    ts = time.perf_counter() - t
    print(f"SYM F4: unit={rs['unit']} timeout={rs['timeout']} "
          f"qdim={rs['quotient_dim']} basis={rs['basis']} rows={rs['total_rows']} "
          f"maxcols={rs['max_cols']} maxrowterms={rs['max_row_terms']} "
          f"maxstepdeg={rs['max_step_degree']} maxLMdeg={rs['max_LM_deg']} "
          f"time={ts:.3f}s")
    print(f"  steps={[(s['d'], s['pairs'], s['rows'], s['cols'], s['new'], s['basis']) for s in rs['steps']]}")
    print(f"  std_profile={rs['std_profile']} std_monomials={rs['std_monomials']}")
    brute_evs = [elem_mod(s) for s in brute]
    ok_basis = basis_vanishes_at(rs, brute_evs)
    print(f"  all returned F4 basis polys vanish at brute e-values -> {ok_basis}")
    if B in (4, 5):
        assert (not rs['unit']) and (not rs['timeout'])
        assert rs['quotient_dim'] == len(brute)
    else:
        if rs['timeout']:
            print("  B=6 TIMEOUT within time_limit; reporting stats above, no qdim claim")
        else:
            assert (not rs['unit']) and rs['quotient_dim'] == len(brute)
    assert ok_basis in (True, None)
    sym_results[B] = dict(rem_terms=rem_terms, rem_maxdeg=rem_maxdeg,
                          rem_build=t_rem, brute=brute, brute_time=t_brute,
                          rs=rs, time=ts, ok_w=ok_w, ok_brute=ok_brute,
                          ok_basis=ok_basis)

    ds = direct_first_step_stats(S, B)
    print(f"direct first-step stats (not run in full): LMs={ds['LMs']} "
          f"initial_terms={ds['initial_terms']} dense_rows={ds['dense_rows']}/{ds['rows']} "
          f"d={ds['first_step_deg']} pairs={ds['pairs']} rows={ds['rows']} "
          f"cols={ds['cols']} maxrowterms={ds['max_row_terms']}")

print("\nDirect full F4 attempt: NOT rerun in this <60s follow-up. Previous note "
      "measured B=4 first degree-32 step at 37.760s (8 rows x 6457 cols, timeout "
      "checked only between degree steps); B=5/B=6 first-step shape is identical "
      "8 x 6457, so a full direct run is expected to exceed the budget. This is the "
      "same direct-side obstruction, not a completed comparison.")

# ---------------------------------------------------------------------------
# 5. Controls: repeated-only and unreachable, B=5 and B=6
# ---------------------------------------------------------------------------
print("\n=== Controls (T=40, same symmetrized S5~) ===")
CTRLS = [
    ("B=5 repeated-only multiset", [15, 39, 65, 79, 10]),
    ("B=5 unreachable multiset", [62, 40, 0, 5, 94]),
    ("B=6 repeated-only multiset", [15, 39, 65, 79, 10, 17]),
    ("B=6 unreachable multiset", [62, 40, 0, 5, 94, 8]),
]
for label, S in CTRLS:
    dist, mult, rep_wit = reachability(S)
    brute, t_brute = brute_distinct(S)
    rem, t_rem = build_rem(S)
    sym_eqs = [sym_dict] + rem
    t = time.perf_counter()
    rs = f4.f4_solve(sym_eqs, 4, P, time_limit=10.0)
    ts = time.perf_counter() - t
    print(f"{label}: S={S} dist_reach={dist} multiset_reach={mult} "
          f"repeated_witness={rep_wit} brute_distinct_sols={len(brute)} "
          f"rem_terms={[len(d) for d in rem]} rem_build={t_rem:.3f}s")
    print(f"  SYM F4: unit={rs['unit']} timeout={rs['timeout']} "
          f"qdim={rs['quotient_dim']} basis={rs['basis']} rows={rs['total_rows']} "
          f"maxcols={rs['max_cols']} maxLMdeg={rs['max_LM_deg']} time={ts:.3f}s "
          f"steps={[(s['d'], s['pairs'], s['rows'], s['cols'], s['new']) for s in rs['steps']]}")
    assert (dist is False) and (len(brute) == 0)
    assert rs['unit'] and (not rs['timeout']) and rs['quotient_dim'] is None
    if "repeated-only" in label:
        assert mult is True and rep_wit is not None
    else:
        assert mult is False

# ---------------------------------------------------------------------------
# 6. Scaling summary
# ---------------------------------------------------------------------------
print("\n=== Scaling summary (T101, T=40, m=4 sym S5~) ===")
print("B  rem_terms       rem_maxdeg  brute  qdim  basis  rows  maxcols  maxrowterms  maxstepdeg  maxLMdeg  time_s  status")
for B in (4, 5, 6):
    d = sym_results[B]
    rs = d['rs']
    status = "UNIT" if rs['unit'] else ("TIMEOUT" if rs['timeout'] else "complete")
    print(f"{B}  {str(d['rem_terms']):15s} {str(d['rem_maxdeg']):10s} "
          f"{len(d['brute']):5d}  {str(rs['quotient_dim']):4s}  {rs['basis']:5d} "
          f"{rs['total_rows']:4d}  {rs['max_cols']:7d}  {rs['max_row_terms']:11d}  "
          f"{rs['max_step_degree']:10d}  {rs['max_LM_deg']:8d}  {d['time']:6.3f}  {status}")
for B in (4, 5, 6):
    d = sym_results[B]
    ds = direct_first_step_stats(dict(zip(
        ["B4", "B5", "B6"], [S_B4, S_B5, S_B6]))[f"B{B}"], B)
    print(f"direct B={B}: first step d={ds['first_step_deg']}, pairs={ds['pairs']}, "
          f"rows={ds['rows']} ({ds['dense_rows']} dense), cols={ds['cols']}, "
          f"maxrowterms={ds['max_row_terms']}, initial_terms={ds['initial_terms']}")

print("\n=== Scope ===")
print("- Finite-size single prime-field toy T101 (E:y^2=x^3+59x+6, p=101, n=107, "
      "G=(78,4)), fixed T=40, B=4/5/6, distinct-x branch only; finite-size "
      "constant-factor representation/F4 check only.")
print("- No solver, relation-collection, asymptotic, or O(n^(1/3)) claim.")
print(f"Total wall time: {time.perf_counter()-T0:.2f}s")
