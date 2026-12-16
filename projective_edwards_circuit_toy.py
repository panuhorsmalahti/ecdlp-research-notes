#!/usr/bin/env python3
"""
Projective homogeneous Edwards-coordinate circuit representation for bounded
decomposition (new representation test vs Weierstrass S3-chain / direct f4).

Instead of affine Edwards cleared-denominator equations of degree 5
(edwards_chain_toy.py), use the projective complete addition formulas
(Edwards curve X^2+..., c=1):

  A=Z1 Z2, B=A^2, C=X1 X2, D=Y1 Y2, E=d C D, F=B-E, G=B+E,
  X3 = A F ((X1+Y1)(X2+Y2)-C-D), Y3 = A G (D-C), Z3 = F G.

Each multiplication is encoded as a separate auxiliary variable with a
quadratic equation ("straight-line circuit" representation).  Factor-base
points have affine normalization Z=1 (2 variables x_i,y_i each, y_i in S,
curve equation degree4, L_S(y_i)=0 degree B); intermediate sum points are
projective (X_k,Y_k,Z_k) determined by the quadratic circuit; final target
condition is Y_m = T_y Z_m.

Toy curve: p=101, d=27, prime subgroup n=23; m=2 (15 vars) and m=3 (32 vars).
"""

from __future__ import annotations

import itertools
import random
import time

import f4_chain_scaling_toy as f4
from edwards_chain_toy import eadd, emul, pick_subgroup


def build_system(S_y, m, Ty, p, d):
    # count variables: 2m factor point (x,y); full additions for states 2..m-1
    # each 3 output + 12 aux; final addition 2 output (Y,Z) + 9 aux.
    n_full = max(0, m - 2)
    nvars = 2 * m + n_full * 15 + 11
    eqs = []
    alloc_next = 2 * m

    def new_var():
        nonlocal alloc_next
        idx = alloc_next
        alloc_next += 1
        return idx

    def pv(i):
        return f4.pvar(i, nvars)

    def const(c):
        return f4.pconst(c, nvars, p)

    def mul(A, B):
        return f4.pmul(A, B, p)

    def add(A, B):
        return f4.padd(A, B, p)

    def neg(A):
        return f4.pscale(A, -1, p)

    def aux(expr):
        idx = new_var()
        eq = add(pv(idx), neg(expr))
        eqs.append(f4.pnorm(eq, p))
        return pv(idx)

    # factor points: x_i=2i, y_i=2i+1; curve x^2+y^2-1-d x^2 y^2=0
    for i in range(m):
        xi, yi = pv(2 * i), pv(2 * i + 1)
        xi2, yi2 = mul(xi, xi), mul(yi, yi)
        eq = add(add(xi2, yi2), const(-1))
        eq = add(eq, f4.pscale(mul(xi2, yi2), -d, p))
        eqs.append(f4.pnorm(eq, p))
        eqs.append(f4.L_S_poly(2 * i + 1, S_y, nvars, p))

    def coords_factor(i):
        return (pv(2 * i), pv(2 * i + 1), const(1))

    def coords_state(k):
        # full state k=2..m-1 allocated sequentially; store indices in array
        return state_vars[k]

    state_vars = {}

    def projective_add_step(P, Q, need_x=True):
        X1, Y1, Z1 = P
        X2, Y2, Z2 = Q
        A = aux(mul(Z1, Z2))
        B = aux(mul(A, A))
        C = aux(mul(X1, X2))
        D = aux(mul(Y1, Y2))
        cD = aux(mul(C, D))
        E = f4.pscale(cD, d, p)
        F = aux(add(B, neg(E)))
        G = aux(add(B, E))
        if need_x:
            H = aux(mul(add(X1, Y1), add(X2, Y2)))
            I = aux(add(add(H, neg(C)), neg(D)))
            J = aux(mul(A, F))
            ox = new_var()
            OXi = pv(ox)
            eqs.append(f4.pnorm(add(OXi, neg(mul(J, I))), p))
        else:
            ox = None
            OXi = None
        K = aux(mul(A, G))
        L = aux(add(D, neg(C)))
        oy = new_var()
        OYi = pv(oy)
        eqs.append(f4.pnorm(add(OYi, neg(mul(K, L))), p))
        oz = new_var()
        OZi = pv(oz)
        eqs.append(f4.pnorm(add(OZi, neg(mul(F, G))), p))
        if need_x:
            return (OXi, OYi, OZi), (ox, oy, oz)
        return (None, OYi, OZi), (None, oy, oz)

    # full intermediate states S_2..S_{m-1}
    for k in range(2, m):
        P = coords_factor(0) if k == 2 else coords_state(k - 1)
        Q = coords_factor(k - 1)
        coords_out, idxs = projective_add_step(P, Q, need_x=True)
        state_vars[k] = coords_out
    # final addition S_{m-1}+P_m (only Y,Z needed)
    if m == 2:
        P = coords_factor(0)
        Q = coords_factor(1)
    else:
        P = coords_state(m - 1)
        Q = coords_factor(m - 1)
    coords_out, idxs = projective_add_step(P, Q, need_x=False)
    OYi, OZi = coords_out[1], coords_out[2]
    # target condition Y_m - Ty*Z_m = 0
    eqs.append(f4.pnorm(add(OYi, neg(f4.pscale(OZi, Ty, p))), p))
    assert alloc_next == nvars, (alloc_next, nvars)
    return eqs, nvars


def reachable_y_set(S_y, m, p, d, coords, n):
    fb = []
    for y in S_y:
        x = coords[y]
        fb.append((x, y))
        fb.append(((-x) % p, y))
    out = set()
    for tup in itertools.product(fb, repeat=m):
        R = None
        for P in tup:
            R = eadd(R, P, p, d)
        if R is not None:
            out.add(R[1])
    return out


def run_case(p, d, n, m, B, seed=20261215):
    rng = random.Random(seed)
    G = pick_subgroup(p, d, n, rng)
    ycoord = {}
    for k in range(1, n):
        Q = emul(k, G, p, d)
        if Q is not None and Q[1] not in ycoord:
            ycoord[Q[1]] = Q[0]
    ys = list(ycoord)
    rng.shuffle(ys)
    S_y = ys[:B]
    reach = reachable_y_set(S_y, m, p, d, ycoord, n)
    targets = [("reachable", sorted(reach)[0])]
    non = [y for y in ys if y not in reach]
    if non:
        targets.append(("nonreach", non[0]))
    print(f"*** p={p} d={d} n={n} m={m} B={B} S_y={S_y} ***")
    for label, Ty in targets:
        eqs, nvars = build_system(S_y, m, Ty, p, d)
        nquad = sum(1 for e in eqs if max(sum(x) for x in e) <= 2)
        print(f"  {label} Ty={Ty}: vars={nvars} eqs={len(eqs)} quadratic_eqs={nquad} "
              f"max_terms={max(len(e) for e in eqs)}")
        res = f4.f4_solve(eqs, nvars, p, time_limit=20.0)
        truth = Ty in reach
        print(f"    projective circuit F4: unit={res['unit']} timeout={res['timeout']} "
              f"qdim={res['quotient_dim']} basis={res['basis']} rows={res['total_rows']} "
              f"maxcols={res['max_cols']} maxLMdeg={res['max_LM_deg']} "
              f"time={res['time']:.3f}s; truth={truth} unit_matches={res['unit'] == (not truth)}")
    print()


def main():
    import subprocess
    import sys
    print("Projective homogeneous Edwards quadratic-circuit representation (toy)")
    print("Curve p=101,d=27, subgroup n=23; m=2 (15 vars), m=3 (32 vars)")
    print("Reference m=2/m=3 Weierstrass x-only chain: B=2 ~0.01s; m=3 B=2 0.013s")
    print()
    run_case(101, 27, 23, m=2, B=2)
    # m=3 systems have 32 vars / 33 eqs (30 quadratic); run in child with
    # hard timeout so a single F4 step cannot hang the benchmark.
    for B in (2, 3):
        # compute sizes cheaply
        rng = random.Random(20261215)
        G = pick_subgroup(101, 27, 23, rng)
        ycoord = {}
        for k in range(1, 23):
            Q = emul(k, G, 101, 27)
            if Q is not None and Q[1] not in ycoord:
                ycoord[Q[1]] = Q[0]
        ys = list(ycoord)
        rng.shuffle(ys)
        S_y = ys[:B]
        reach = reachable_y_set(S_y, 3, 101, 27, ycoord, 23)
        Ty = sorted(reach)[0]
        eqs, nvars = build_system(S_y, 3, Ty, 101, 27)
        print(f"*** p=101 d=27 n=23 m=3 B={B} S_y={S_y} ***")
        print(f"  reachable Ty={Ty}: vars={nvars} eqs={len(eqs)} "
              f"quadratic_eqs={sum(1 for e in eqs if max(sum(x) for x in e)<=2)}")
        try:
            cmd = [sys.executable, "-u", __file__, "--case", "3", str(B)]
            out = subprocess.run(cmd, capture_output=True, text=True, timeout=30)
            for ln in out.stdout.splitlines():
                if "projective circuit F4" in ln:
                    print("   ", ln.strip())
        except subprocess.TimeoutExpired:
            print("    projective circuit F4: TIMEOUT >30s (hard child kill; 32 vars/33 eqs)")
        print()


def cli_one(m, B):
    run_case(101, 27, 23, m=m, B=B)


if __name__ == "__main__":
    import sys
    if len(sys.argv) >= 4 and sys.argv[1] == "--case":
        cli_one(int(sys.argv[2]), int(sys.argv[3]))
    else:
        main()
