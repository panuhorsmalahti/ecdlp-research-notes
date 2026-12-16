#!/usr/bin/env python3
"""One-off m=4 B=2 representation probe: expanded Semaev f5 (degree 8/var,
~5k terms) vs S3-chain F4 solver on T101."""
import random
import sympy as sp
import f4_chain_scaling_toy as f4


def main():
    X1, X2, X3, X4, U, T = sp.symbols("X1 X2 X3 X4 U T")
    ac, bc = 59, 6
    p, n, G = 101, 107, (78, 4)

    def F(A, Bv, C):
        return sp.expand((A - Bv) ** 2 * C ** 2
                         - 2 * ((A + Bv) * (A * Bv + ac) + 2 * bc) * C
                         + (A * Bv - ac) ** 2 - 4 * bc * (A + Bv))

    x4s = sp.Symbol("x4")
    f4expr = sp.resultant(F(X1, X2, U), F(X3, X4, U), U).subs({X4: x4s})
    f5 = sp.resultant(f4expr, F(x4s, T, U), U)
    P0 = sp.Poly(f5, X1, X2, X3, x4s)
    print(f"f5 symbolic: terms={len(P0.terms())}, total_degree={max(sum(e) for e in P0.monoms())}")
    rng = random.Random(20261215)
    S = f4.pick_S(n, G, p, ac, 2, rng)
    pts = [f4.point_from_x(x, p, ac, bc) for x in S]
    R = None
    while R is None:
        R = None
        for _ in range(4):
            P = rng.choice(pts)
            if rng.random() < 0.5:
                P = (P[0], (-P[1]) % p)
            R = f4.ec_add(R, P, p, ac)
    Tval = R[0]
    f5sub = sp.expand(f5.subs({T: Tval, x4s: X4}))
    P = sp.Poly(f5sub, X1, X2, X3, X4, modulus=p)
    d = {}
    for exp, c in P.terms():
        cc = int(c) % p
        if cc:
            d[exp] = cc
    print(f"S={S}, target T={Tval}; f5 mod p terms={len(d)}")
    eqs = [d] + [f4.L_S_poly(i, S, 4, p) for i in range(4)]
    rd = f4.f4_solve(eqs, 4, p, time_limit=20.0)
    print(f"direct f5 F4: unit={rd['unit']} timeout={rd['timeout']} qdim={rd['quotient_dim']} "
          f"basis={rd['basis']} rows={rd['total_rows']} maxcols={rd['max_cols']} "
          f"maxLMdeg={rd['max_LM_deg']} time={rd['time']:.3f}s")
    eqsc, nv = f4.build_system(S, 4, Tval, p, ac, bc)
    rc = f4.f4_solve(eqsc, nv, p, time_limit=20.0)
    print(f"chain S3 F4: unit={rc['unit']} timeout={rc['timeout']} qdim={rc['quotient_dim']} "
          f"basis={rc['basis']} rows={rc['total_rows']} maxcols={rc['max_cols']} "
          f"maxLMdeg={rc['max_LM_deg']} time={rc['time']:.3f}s")


if __name__ == "__main__":
    main()
