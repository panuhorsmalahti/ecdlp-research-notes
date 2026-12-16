#!/usr/bin/env python3
"""
Symmetrized Semaev elimination toy for the bounded-decomposition bottleneck.

Classical Semaev polynomial S_{m+1}(x1,...,xm,T) is symmetric in the m
summand x-coordinates x1..xm.  Write it in elementary symmetric variables
e1..em (where g(Z)=Z^m - e1 Z^{m-1} + e2 Z^{m-2} - ... + (-1)^m e_m has roots
x1..xm).  For a distinct-x factor-base subset of S, g(Z) | L_S(Z), encoded by
the m remainder coefficients of L_S(Z) mod g(Z).  The symmetrized system is

    S~_{m+1}(e1,...,em,T) = 0,
    [Z^j] (L_S(Z) mod g(Z)) = 0,  j=0..m-1,

in m variables e1..em (m+1 equations), versus the direct x-system
S_{m+1}(x1,...,xm,T)=0 plus L_S(x_i)=0, i=1..m (m+1 equations, m variables).

This script tests m=2,3 on T101 toy curves with sparse F4 (f4_chain_scaling_toy):
checks exactness against brute distinct subsets, validates the symmetrized
witness, and compares F4 basis/rows/maxcols/qdim/time vs the direct x-system.
The number of solutions drops by up to m!, and the remainder equations have
degree B-m+1 (not B) but become dense in e (support grows quickly in B).  For
fixed m this is a constant/additive change in degrees, not an exponent change;
m=4 S5 assembling/symmetrizing is not attempted here (direct S5 has ~5k terms).
No n^(1/3) claim.
"""

from __future__ import annotations

import itertools
import math
import random
import time

import sympy as sp

import f4_chain_scaling_toy as f4


def F3expr(A, Bv, C, ac, bc):
    return sp.expand(
        (A - Bv) ** 2 * C ** 2
        - 2 * ((A + Bv) * (A * Bv + ac) + 2 * bc) * C
        + (A * Bv - ac) ** 2
        - 4 * bc * (A + Bv)
    )


def semaev_expr(m, xs, Tval, p, ac, bc):
    """S_{m+1}(x1,...,xm,Tval) symbolically, reduced mod p coefficients later."""
    if m == 2:
        return F3expr(xs[0], xs[1], sp.Integer(Tval), ac, bc)
    if m == 3:
        U = sp.Symbol("U_sym")
        return sp.resultant(F3expr(xs[0], xs[1], U, ac, bc),
                            F3expr(xs[2], sp.Integer(Tval), U, ac, bc), U)
    raise ValueError("only m=2,3 implemented (m=4 S5 not built)")


def expr_to_sparse(expr, syms, p):
    P = sp.Poly(sp.expand(expr), *syms, modulus=p)
    d = {}
    for exp, c in P.terms():
        cc = int(c) % p
        if cc:
            d[tuple(exp)] = cc
    return d, P


def symmetrize_semaev(m, Tval, p, ac, bc):
    xs = sp.symbols("x1:" + str(m + 1))
    t0 = time.perf_counter()
    expr = semaev_expr(m, xs, Tval, p, ac, bc)
    t_build = time.perf_counter() - t0
    t0 = time.perf_counter()
    res = sp.symmetrize(expr, *xs, formal=True)
    t_sym = time.perf_counter() - t0
    sym_poly = res[0]
    rem = res[1]
    mapping = res[2]
    s_syms = [mm[0] for mm in mapping]
    # map formal s1..sm to e1..em names (same order as elementary sums)
    es = sp.symbols("e1:" + str(m + 1))
    subsmap = {s_syms[i]: es[i] for i in range(m)}
    sym_expr_e = sp.expand(sym_poly.subs(subsmap))
    d, P = expr_to_sparse(sym_expr_e, es, p)
    info = {
        "m": m, "t_build": t_build, "t_sym": t_sym,
        "terms_original": len(sp.Poly(expr, *xs).terms()),
        "terms_sym": len(P.terms()),
        "total_deg_sym": max((sum(e) for e in P.monoms()), default=0),
        "rem_zero": (rem == 0),
        "expr_mod_p_terms": len(d),
    }
    return es, d, info, expr, xs


def build_L_poly(S, p):
    Z = sp.Symbol("Z")
    poly = sp.Integer(1)
    for s in S:
        poly = sp.expand(poly * (Z - int(s)))
    coeffs = [int(c) % p for c in sp.Poly(poly, Z).all_coeffs()]  # high-to-low
    return Z, coeffs  # high-to-low monic degree B


def remainder_equations(S, m, p):
    """Return (es, Z, rem_dicts) for L_S(Z) mod g(Z), g=Z^m-e1 Z^{m-1}+... ."""
    es = sp.symbols("e1:" + str(m + 1))
    Z = sp.Symbol("Z")
    _, Lhi = build_L_poly(S, p)
    B = len(Lhi) - 1
    # low-to-high coefficients of L_S
    L = [sp.Integer(c % p) for c in reversed(Lhi)]
    # g(Z)=Z^m - e1 Z^{m-1} + e2 Z^{m-2} - ... + (-1)^m e_m
    # low-to-high: coeff of Z^k (k<m) = (-1)^(m-k) * e_{m-k}
    g = []
    for k in range(m):
        idx = m - k  # e_idx
        sign = -1 if ((m - k) % 2 == 1) else 1
        g.append(sp.Integer(sign) * es[idx - 1])
    g.append(sp.Integer(1))
    R = list(L) + [sp.Integer(0)] * max(0, (m + 1) - len(L))
    # polynomial long division by monic g
    for k in range(B, m - 1, -1):
        c = sp.expand(R[k])
        if c != 0:
            shift = k - m
            for j in range(m + 1):
                R[shift + j] = sp.expand(R[shift + j] - c * g[j])
    rem_dicts = []
    for j in range(m):
        e = sp.expand(R[j])
        if e == 0:
            continue
        # reduce coefficients mod p
        Pj = sp.Poly(e, *es, modulus=p)
        dd = {}
        for exp, cc in Pj.terms():
            cc = int(cc) % p
            if cc:
                dd[tuple(exp)] = cc
        if dd:
            rem_dicts.append(dd)
    return es, Z, rem_dicts


def build_direct_eqs(m, S, Tval, p, ac, bc):
    xs = sp.symbols("x1:" + str(m + 1))
    expr = semaev_expr(m, xs, Tval, p, ac, bc)
    d, _ = expr_to_sparse(expr, xs, p)
    eqs = [d] + [f4.L_S_poly(i, S, m, p) for i in range(m)]
    return eqs, xs


def eval_poly_dict(d, vals, p):
    s = 0
    for exp, c in d.items():
        term = c % p
        for v, e in zip(vals, exp):
            if e:
                term = term * pow(v % p, e, p) % p
        s = (s + term) % p
    return s


def distinct_solutions_count(m, S, Tval, p, ac, bc, direct_dict=None):
    xs = sp.symbols("x1:" + str(m + 1))
    if direct_dict is None:
        expr = semaev_expr(m, xs, Tval, p, ac, bc)
        direct_dict, _ = expr_to_sparse(expr, xs, p)
    cnt = 0
    sols = []
    for comb in itertools.combinations(sorted(S), m):
        if eval_poly_dict(direct_dict, comb, p) == 0:
            cnt += 1
            sols.append(comb)
    return cnt, sols


def make_reachable_target(S, m, rng, p, ac, bc):
    """Pick a random distinct m-subset and signs; return (Tval, witness subset)."""
    for _ in range(200):
        subset = rng.sample(list(S), m)
        pts = [f4.point_from_x(x, p, ac, bc) for x in subset]
        if any(P is None for P in pts):
            continue
        R = None
        for P in pts:
            if rng.random() < 0.5:
                P = (P[0], (-P[1]) % p)
            R = f4.ec_add(R, P, p, ac)
        if R is not None:
            return R[0], subset
    raise RuntimeError("no reachable target")


def run():
    p, ac, bc, n, G = 101, 59, 6, 107, (78, 4)
    rng = random.Random(20261215)
    print("Symmetrized Semaev bounded-decomposition toy (T101 p=101 n=107)")
    print("System in e1..em: S~_{m+1}(e,T)=0 and remainder(L_S mod g)=0.")
    print("Direct baseline: S_{m+1}(x,T)=0 and L_S(x_i)=0 in x1..xm.")
    print()

    for m in (2, 3):
        for B in ((2, 3, 4) if m == 2 else (3, 4, 5)):
            # choose factor base during each B once
            S = f4.pick_S(n, G, p, ac, B, rng)
            Tval, witness = make_reachable_target(S, m, rng, p, ac, bc)
            t0 = time.perf_counter()
            es, sym_dict, sinfo, orig_expr, xs = symmetrize_semaev(m, Tval, p, ac, bc)
            assert sinfo["rem_zero"], "symmetrize returned a nonzero remainder"
            es2, Z, rem_dicts = remainder_equations(S, m, p)
            assert es == es2
            # check witness e-values satisfy both equations
            ev = []
            for k in range(1, m + 1):
                val = 0
                for sub in itertools.combinations(witness, k):
                    pr = 1
                    for z in sub:
                        pr = pr * z % p
                    val = (val + pr) % p
                ev.append(val)
            ok_s = (eval_poly_dict(sym_dict, ev, p) == 0)
            ok_r = all(eval_poly_dict(d, ev, p) == 0 for d in rem_dicts)
            sym_eqs = [sym_dict] + rem_dicts
            t_sym_build = time.perf_counter() - t0
            t0 = time.perf_counter()
            rs = f4.f4_solve(sym_eqs, m, p, time_limit=15.0)
            t_sym_solve = time.perf_counter() - t0
            # direct system
            t0 = time.perf_counter()
            direct_eqs, xvars = build_direct_eqs(m, S, Tval, p, ac, bc)
            t_dir_build = time.perf_counter() - t0
            t0 = time.perf_counter()
            rd = f4.f4_solve(direct_eqs, m, p, time_limit=15.0)
            t_dir_solve = time.perf_counter() - t0
            # brute distinct count
            cnt, sols = distinct_solutions_count(m, S, Tval, p, ac, bc,
                                                 direct_dict=direct_eqs[0])
            print(f"--- m={m} B={B} S={S} T={Tval} witness={witness} ---")
            if sinfo:
                print(f"  sym poly: orig_terms={sinfo['terms_original']} sym_terms={sinfo['terms_sym']} "
                      f"total_deg_sym={sinfo['total_deg_sym']} build={sinfo['t_build']:.3f}s "
                      f"symmetrize={sinfo['t_sym']:.3f}s rem_eqs={len(rem_dicts)} "
                      f"rem_terms={[len(d) for d in rem_dicts]} "
                      f"rem_maxdeg={[max(sum(e) for e in d) for d in rem_dicts]}")
                print(f"  witness check: sym={ok_s} rem={ok_r} e_vals={ev}")
                print(f"  sym  F4: unit={rs['unit']} timeout={rs['timeout']} qdim={rs['quotient_dim']} "
                      f"basis={rs['basis']} rows={rs['total_rows']} maxcols={rs['max_cols']} "
                      f"maxLMdeg={rs['max_LM_deg']} time={t_sym_solve:.3f}s")
            print(f"  dir  F4: unit={rd['unit']} timeout={rd['timeout']} qdim={rd['quotient_dim']} "
                  f"basis={rd['basis']} rows={rd['total_rows']} maxcols={rd['max_cols']} "
                  f"maxLMdeg={rd['max_LM_deg']} time={t_dir_solve:.3f}s")
            print(f"  brute distinct x-subsets satisfying S_{m+1}=0: {cnt}; sols={sols}")
            print()

    # Controls on m=3 B=3: (a) target reachable only via repeated x-values;
    # (b) target unreachable even with repetitions.
    S = f4.pick_S(n, G, p, ac, 3, rng)
    distinct_reach = set()
    multiset_reach = set()
    for comb in itertools.combinations_with_replacement(sorted(S), 3):
        is_distinct = (len(set(comb)) == 3)
        pts = [f4.point_from_x(x, p, ac, bc) for x in comb]
        for signs in itertools.product((1, -1), repeat=3):
            if signs[0] == -1:
                continue
            R = None
            for P, sg in zip(pts, signs):
                Q = P if sg == 1 else (P[0], (-P[1]) % p)
                R = f4.ec_add(R, Q, p, ac)
            if R is not None:
                multiset_reach.add(R[0])
                if is_distinct:
                    distinct_reach.add(R[0])
    cand_mult = sorted(multiset_reach - distinct_reach)
    # Require the repeated-only target and an unreachable target be curve x-values.
    Tmult = next(x for x in cand_mult if f4.point_from_x(x, p, ac, bc))
    all_curve_x = {x for x in range(p) if f4.point_from_x(x, p, ac, bc) is not None}
    Tunreach = next(x for x in sorted(all_curve_x) if x not in multiset_reach)
    for label, T in (("repeated-only (excluded by sym g|L_S)", Tmult),
                     ("unreachable multiset control", Tunreach)):
        es, sym_dict, sinfo, _, _ = symmetrize_semaev(3, T, p, ac, bc)
        es2, Z, rem_dicts = remainder_equations(S, 3, p)
        sym_eqs = [sym_dict] + rem_dicts
        rs = f4.f4_solve(sym_eqs, 3, p, time_limit=15.0)
        direct_eqs, xvars = build_direct_eqs(3, S, T, p, ac, bc)
        rd = f4.f4_solve(direct_eqs, 3, p, time_limit=15.0)
        print(f"Control m=3 B=3 S={S} T={T} [{label}]:")
        print(f"  sym: unit={rs['unit']} qdim={rs['quotient_dim']} time={rs['time']:.3f}s; "
              f"dir: unit={rd['unit']} qdim={rd['quotient_dim']} time={rd['time']:.3f}s")
    print()
    print("Scope: symmetrization works for distinct x-values only (g | L_S);")
    print("repeated x-value summands require multiplicity partitions. For fixed")
    print("m it reduces solution count at most by m! and remainder degree to")
    print("B-m+1 (with dense support growing quickly in B): a constant/additive")
    print("algebraic-size change, not an exponent change. No sub-B^3 solver or")
    print("n^(1/3) prime-field algorithm follows.")


if __name__ == "__main__":
    run()
