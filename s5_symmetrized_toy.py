#!/usr/bin/env python3
"""
S5 (m=4) symmetrization check: previously the old symmetrized Semaev toy
implemented m=2,3 only and noted m=4 S5 was not assembled/symmetrized.

This script assembles S_5(x1,x2,x3,x4,T) on T101 at fixed reachable target T,
symmetrizes in e1..e4 via SymPy formal symmetric reduction, and checks:
  * exact zero remainder in symmetrization (S5 is symmetric in x1..x4);
  * direct S5(witness)=0 and symmetrized S5~(e(witness))=0;
  * remainder equations L_S(Z) mod g(Z) vanish at e(witness);
  * support/term and total-degree counts for a few reachable targets.

It is a small algebra/representation correctness check, not a solver and not
an asymptotic claim.  Family: ordinary prime-field toy T101; no O(n^(1/3))
claim.
"""
from __future__ import annotations

import itertools
import random
import time

import sympy as sp

import f4_chain_scaling_toy as f4
import symmetrized_semaev_toy as symtoy


def F3(A, Bv, C, ac, bc):
    return sp.expand(
        (A - Bv) ** 2 * C ** 2
        - 2 * ((A + Bv) * (A * Bv + ac) + 2 * bc) * C
        + (A * Bv - ac) ** 2
        - 4 * bc * (A + Bv)
    )


def s5_expr(x1, x2, x3, x4, Tval, ac, bc):
    """Correct S5: S4(x1,x2,x3,V) resultant with S3(x4,T,V) over V.

    S4(x1,x2,x3,V)=Res_U(S3(x1,x2,U), S3(x3,V,U)); then
    S5=Res_V(S4, S3(x4,T,V)).
    """
    U, V = sp.symbols("U_s5 V_s5")
    S4 = sp.resultant(F3(x1, x2, U, ac, bc), F3(x3, V, U, ac, bc), U)
    S5 = sp.resultant(S4, F3(x4, sp.Integer(Tval), V, ac, bc), V)
    return sp.expand(S5)


def elem_values(vals):
    e = []
    for k in range(1, len(vals) + 1):
        s = 0
        for comb in itertools.combinations(vals, k):
            pr = 1
            for v in comb:
                pr *= v
            s += pr
        e.append(s)
    return e


def main():
    p, ac, bc, n, G = 101, 59, 6, 107, (78, 4)
    rng = random.Random(20261215)
    print("S5 (m=4) Semaev symmetrization check on T101 (p=101, n=107)")
    print("S5=Res_V(Res_U(S3(x1,x2,U),S3(x3,V,U)), S3(x4,T,V)).")
    print()
    B = 5
    for trial in range(3):
        S = f4.pick_S(n, G, p, ac, B, rng)
        Tval, witness = symtoy.make_reachable_target(
            sorted(S), 4, rng, p, ac, bc)
        xs = sp.symbols("x1:5")
        t0 = time.perf_counter()
        expr = s5_expr(*xs, Tval, ac, bc)
        t_build = time.perf_counter() - t0
        t0 = time.perf_counter()
        res = sp.symmetrize(expr, *xs, formal=True)
        t_sym = time.perf_counter() - t0
        sym_poly, rem, mapping = res
        s_syms = [mm[0] for mm in mapping]
        es = sp.symbols("e1:5")
        sym_expr = sp.expand(sym_poly.subs(
            {s_syms[i]: es[i] for i in range(4)}))
        direct_dict, Pdirect = symtoy.expr_to_sparse(expr, xs, p)
        sym_dict, Psym = symtoy.expr_to_sparse(sym_expr, es, p)
        ev = elem_values(witness)
        dv = symtoy.eval_poly_dict(direct_dict, witness, p)
        sv = symtoy.eval_poly_dict(sym_dict, ev, p)
        es2, Z, rem_dicts = symtoy.remainder_equations(S, 4, p)
        assert es == es2
        rem_vals = [symtoy.eval_poly_dict(d, ev, p) for d in rem_dicts]
        print(f"--- trial {trial+1}: S={S} T={Tval} witness={witness} ---")
        print(f"  build={t_build:.3f}s sym={t_sym:.3f}s")
        print(f"  direct S5 terms={len(Pdirect.terms())}, total_deg="
              f"{max(sum(e) for e in Pdirect.monoms())}")
        print(f"  symmetrized terms={len(Psym.terms())}, total_deg="
              f"{max(sum(e) for e in Psym.monoms())}, rem_zero={rem == 0}")
        print(f"  witness x-values={witness}, e-values={ev}")
        checks_ok = (rem == 0 and dv == 0 and sv == 0 and
                     all(v == 0 for v in rem_vals))
        print(f"  direct_S5(witness)={dv}, sym_S5(e(witness))={sv}, "
              f"remainder_vals={rem_vals}")
        print(f"  checks_ok={checks_ok}")
        print()
    print("No solver/asymptotic claim: exact support/representation check only;")
    print("m=4 S5 symmetrization completeness was left open in old toy.")
    print("Practical non-Bernstein prime-field O(n^(1/3)) objective remains unmet.")


if __name__ == "__main__":
    main()
