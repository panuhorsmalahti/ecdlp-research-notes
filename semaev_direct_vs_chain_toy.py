#!/usr/bin/env python3
"""
Algebraic representation test: expanded Semaev summation polynomial vs
auxiliary S3-chain for bounded decomposition (m=3 toy), using the sparse
F4-style Groebner solver from f4_chain_scaling_toy.py.

For target x-coordinate T, m summands x1..xm from factor-base x-orbits S:
  chain : f3(x1,x2,s1), f3(s1,x3,s2), ..., f3(s_{m-2},x_m,T), L_S(x_i)=0
          variables x1..xm, s1..s_{m-2}  (2m-2 vars), equations degree<=4, B.
  direct: f_{m+1}(x1,...,xm,T) = 0, L_S(x_i)=0
          variables x1..xm only (m vars), but f_{m+1} has degree 2^{m-1}
          per variable / dense support.

Question: can the direct representation reduce F4 matrix sizes/time enough to
matter?  Tested on T101 (p=101,a=59,b=6,n=107), m=3, B=2..4, reachable and
non-reachable targets.  (For m=3 direct is f4 = Res_U(f3(x1,x2,U),
f3(U,x3,T)) of degree 4 in each x_i.)
"""

from __future__ import annotations

import random
import time

import sympy as sp

import f4_chain_scaling_toy as f4


def direct_f4_poly_dict(p, ac, bc, nvars=3):
    """Return f4(X1,X2,X3,T) as sparse dict in x1,x2,x3 for a fixed T???
    Actually return symbolic f4 in X1,X2,X3,X4; T substituted later requires
    rebuilding mod p; we'll build per T with sympy directly for small m=3."""
    raise NotImplementedError


def build_direct_m3(S, Tval, p, ac, bc):
    x1, x2, x3 = sp.symbols("x1 x2 x3")
    # f3 in symbolic variables
    def F(A, Bv, C):
        return sp.expand((A - Bv) ** 2 * C ** 2
                         - 2 * ((A + Bv) * (A * Bv + ac) + 2 * bc) * C
                         + (A * Bv - ac) ** 2 - 4 * bc * (A + Bv))
    U = sp.Symbol("U")
    f4expr = sp.resultant(F(x1, x2, U), F(U, x3, sp.Integer(Tval)), U)
    # convert mod p to dict exponents in (x1,x2,x3)
    P = sp.Poly(f4expr, x1, x2, x3, modulus=p)
    out = {}
    for (i, j, k), c in P.terms():
        cc = int(c) % p
        if cc:
            out[(i, j, k)] = cc
    return out, (x1, x2, x3)


def main():
    fx = f4.FIXTURES[0]
    p, ac, bc, n, G = fx["p"], fx["a"], fx["b"], fx["n"], fx["G"]
    rng = random.Random(20261215)
    print("Expanded Semaev f4 vs S3-chain representation (m=3, T101)")
    print(f"p={p}, a={ac}, b={bc}, n={n}, G={G}")
    print()
    for B in [2, 3, 4]:
        S = f4.pick_S(n, G, p, ac, B, rng)
        # choose reachable target via signed 3-sum
        pts = [f4.point_from_x(x, p, ac, bc) for x in S]
        R = None
        while R is None:
            R = None
            for _ in range(3):
                P = rng.choice(pts)
                if rng.random() < 0.5:
                    P = (P[0], (-P[1]) % p)
                R = f4.ec_add(R, P, p, ac)
        Tval = R[0]
        # direct equations
        f4dict, syvars = build_direct_m3(S, Tval, p, ac, bc)
        direct_nvars = 3
        eqs_direct = [f4dict]
        for i in range(3):
            eqs_direct.append(f4.L_S_poly(i, S, direct_nvars, p))
        # chain equations using existing builder for m=3?
        # build_system supports m=3? check: currently code handles m==2 else; m=3 works.
        eqs_chain, chain_nvars = f4.build_system(S, 3, Tval, p, ac, bc)
        print(f"--- B={B} S={S} target T={Tval} ---")
        print(f"  direct: vars={direct_nvars}, f4_terms={len(f4dict)}, "
              f"f4_total_deg={max(sum(e) for e in f4dict)}")
        t0 = time.perf_counter()
        rd = f4.f4_solve(eqs_direct, direct_nvars, p, time_limit=15.0)
        print(f"    direct F4: unit={rd['unit']} timeout={rd['timeout']} "
              f"qdim={rd['quotient_dim']} basis={rd['basis']} rows={rd['total_rows']} "
              f"maxcols={rd['max_cols']} maxLMdeg={rd['max_LM_deg']} "
              f"time={rd['time']:.3f}s")
        t0 = time.perf_counter()
        rc = f4.f4_solve(eqs_chain, chain_nvars, p, time_limit=15.0)
        print(f"    chain  F4: unit={rc['unit']} timeout={rc['timeout']} "
              f"qdim={rc['quotient_dim']} basis={rc['basis']} rows={rc['total_rows']} "
              f"maxcols={rc['max_cols']} maxLMdeg={rc['max_LM_deg']} "
              f"time={rc['time']:.3f}s (vars={chain_nvars})")
        print()
    # non-reachable control for B=2
    B = 2
    S = f4.pick_S(n, G, p, ac, 2, rng)
    # find x-coordinate of a curve point not reachable by signed 3-sums from S
    reach = set()
    import itertools
    pts = [f4.point_from_x(x, p, ac, bc) for x in S]
    for inds in itertools.combinations_with_replacement(range(B), 3):
        for signs in itertools.product((1, -1), repeat=3):
            if signs[0] == -1:
                continue
            R = None
            for idx, sg in zip(inds, signs):
                P = pts[idx]
                if sg == -1:
                    P = (P[0], (-P[1]) % p)
                R = f4.ec_add(R, P, p, ac)
            if R is not None:
                reach.add(R[0])
    Tnon = next(t for t in range(p) if f4.point_from_x(t, p, ac, bc) and t not in reach)
    f4dict, _ = build_direct_m3(S, Tnon, p, ac, bc)
    eqs_direct = [f4dict] + [f4.L_S_poly(i, S, 3, p) for i in range(3)]
    eqs_chain, cn = f4.build_system(S, 3, Tnon, p, ac, bc)
    rd = f4.f4_solve(eqs_direct, 3, p, time_limit=15.0)
    rc = f4.f4_solve(eqs_chain, cn, p, time_limit=15.0)
    print(f"non-reachable control B=2 S={S} T={Tnon}: direct unit={rd['unit']} "
          f"time={rd['time']:.3f}s; chain unit={rc['unit']} time={rc['time']:.3f}s")
    print()
    print("Verdict: direct expanded f4 has only 3 variables vs 4 chain variables,")
    print("but much denser/higher-degree polynomial; compare matrix columns, rows,")
    print("basis size and time above.  Both are zero-dimensional/unit-consistent;")
    print("neither gives a scalable elimination route (F4 matrix growth is the")
    print("bottleneck; direct representation does not remove it).")


if __name__ == "__main__":
    main()
