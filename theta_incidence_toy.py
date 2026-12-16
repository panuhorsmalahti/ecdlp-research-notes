#!/usr/bin/env python3
"""
Level-4 theta-model projective-incidence bounded-decomposition system (toy).

Level-4 theta curve in P^3 (Diao-Fouotsa):
  E_lambda: X0^2 + X2^2 = lambda X1 X3,
            X1^2 + X3^2 = lambda X0 X2.
Any plane in P^3 meets E in 4 points (degree 4 embedding), so four projective
points P1,P2,P3,T are coplanar iff det([P1;P2;P3;T])=0.  We use this as a
projective-incidence bounded-decomposition relation: three factor-base
points plus a target point are coplanar.

Toy instance: p=41, lambda chosen smooth (checked), affine chart X2=1, factor
base F = theta-curve points in chart with X1 in S (|S|=B); target T on E in
chart; system variables: 3 coordinates (X0,X1,X3; X2=1) per factor point
(9 vars for m=3), plus 3 Rabinowitsch variables z_ij enforcing distinctness
of the three factor points via an injective linear projection (avoids the
trivial positive-dimensional component from repeated rows in the determinant).
Equations: 2 curve quadrics + L_S(X1_i) per point (6+3), coplanarity
determinant (degree <=3 sparse), 3 distinctness equations = 13 eqs in 12 vars.
"""

from __future__ import annotations

import itertools
import random
import time

import sympy as sp

import f4_chain_scaling_toy as f4


P = 41


def theta_points(p, lam):
    pts = []
    # chart X0=1
    for x1 in range(p):
        for x2 in range(p):
            for x3 in range(p):
                if (1 + x2 * x2 - lam * x1 * x3) % p == 0 and \
                   (x1 * x1 + x3 * x3 - lam * x2) % p == 0:
                    pts.append((1, x1, x2, x3))
    # chart X0=0,X1=1
    for x2 in range(p):
        for x3 in range(p):
            if (x2 * x2 - lam * x3) % p == 0 and \
               (1 + x3 * x3 - lam * x2 * 0) % p == 0:
                pts.append((0, 1, x2, x3))
    # chart X0=X1=0,X2=1
    for x3 in range(p):
        if (1 - lam * 0 * x3) % p == 0 and (x3 * x3 - lam * 0) % p == 0:
            pts.append((0, 0, 1, x3))
    if (0 - 0) % p == 0 and (1 - 0) % p == 0:
        pts.append((0, 0, 0, 1))
    return pts


def is_smooth(p, lam):
    # check Jacobian rank 2 at every point (grad Q1, grad Q2)
    def grad(X):
        x0, x1, x2, x3 = X
        g1 = [(2 * x0) % p, (-lam * x3) % p, (2 * x2) % p, (-lam * x1) % p]
        g2 = [(-lam * x2) % p, (2 * x1) % p, (-lam * x0) % p, (2 * x3) % p]
        return g1, g2
    for X in theta_points(p, lam):
        g1, g2 = grad(X)
        minors = [g1[i] * g2[j] - g1[j] * g2[i]
                  for i in range(4) for j in range(i + 1, 4)]
        if all(m % p == 0 for m in minors):
            # singular projectively
            return False
    return True


def det4_incidence(T, P1, P2, P3, p):
    M = [T, P1, P2, P3]
    # determinant 4x4 via permutation / Gaussian
    import sympy as sp
    return int(sp.Matrix(M).det()) % p


def find_curve(p=P):
    for lam in range(2, p):
        pts = theta_points(p, lam)
        if 20 <= len(pts) <= p + 1 + 2 * int(p ** 0.5) + 2 and is_smooth(p, lam):
            return lam, pts
    raise RuntimeError("no smooth theta curve found")


def build_incidence_system(Fpts, S_vals, T, p, lam, weights):
    m = 3
    nbase = 3 * m
    nvars = nbase + 3  # z12,z13,z23
    # symbolic variables for each point coords a_i,b_i,c_i (X0,X1,X3)
    A = [[sp.Symbol(f"a{i}") for i in range(m)],
         [sp.Symbol(f"b{i}") for i in range(m)],
         [sp.Symbol(f"c{i}") for i in range(m)]]

    def to_dict(expr):
        poly = sp.Poly(sp.expand(expr), *[sp.Symbol(f"a{i}") for i in range(m)]
                       + [sp.Symbol(f"b{i}") for i in range(m)]
                       + [sp.Symbol(f"c{i}") for i in range(m)]
                       , modulus=p) if False else None
        # construct Poly with explicit gens order matching f4 indices
        gens = []
        for i in range(m):
            gens += [sp.Symbol(f"a{i}"), sp.Symbol(f"b{i}"), sp.Symbol(f"c{i}")]
        P = sp.Poly(sp.expand(expr), *gens, modulus=p)
        out = {}
        for mon, coef in P.terms():
            exps = [0] * nvars
            for idx, e in enumerate(mon):
                if e:
                    # map gens index to f4 index: a_i=3i,b_i=3i+1,c_i=3i+2
                    gi = idx // 3
                    comp = idx % 3
                    exps[3 * gi + comp] = e
            cc = int(coef) % p
            if cc:
                out[tuple(exps)] = cc
        return out

    eqs = []
    # curve for each factor point: a^2 + X2^2=1? Q1: a^2+1=lam*b*c; Q2: b^2+c^2=lam*a
    for i in range(m):
        a, b, c = A[0][i], A[1][i], A[2][i]
        eq1 = sp.expand(a * a + 1 - lam * b * c)
        eq2 = sp.expand(b * b + c * c - lam * a)
        eqs.append(to_dict(eq1))
        eqs.append(to_dict(eq2))
        # factor base L_S(b_i)
        L = sp.expand(sp.prod([b - sp.Integer(v) for v in S_vals]))
        eqs.append(to_dict(L))
    # coplanarity determinant of T, P1, P2, P3 (columns X0,X1,X2=1,X3)
    rows = [list(T)] + [[A[0][i], A[1][i], sp.Integer(1), A[2][i]] for i in range(m)]
    det = sp.Matrix(rows).det()
    eqs.append(to_dict(det))
    # distinctness via injective linear projection t_i = w0*a_i+w1*b_i+w2*c_i
    w0, w1, w2 = weights
    for pair_idx, (i, j) in enumerate([(0, 1), (0, 2), (1, 2)]):
        zidx = nbase + pair_idx
        zi = sp.Symbol(f"z{pair_idx}")
        ti = w0 * A[0][i] + w1 * A[1][i] + w2 * A[2][i]
        tj = w0 * A[0][j] + w1 * A[1][j] + w2 * A[2][j]
        expr = sp.expand(zi * (ti - tj) - 1)
        # to_dict uses first 9 gens only, need include z gens; build custom below
        gens = []
        for k in range(m):
            gens += [sp.Symbol(f"a{k}"), sp.Symbol(f"b{k}"), sp.Symbol(f"c{k}")]
        gens += [sp.Symbol("z0"), sp.Symbol("z1"), sp.Symbol("z2")]
        Pz = sp.Poly(expr, *gens, modulus=p)
        out = {}
        for mon, coef in Pz.terms():
            exps = [0] * nvars
            for idx, e in enumerate(mon):
                if not e:
                    continue
                if idx < 3 * m:
                    gi, comp = divmod(idx, 3)
                    exps[3 * gi + comp] = e
                else:
                    exps[3 * m + (idx - 3 * m)] = e
            cc = int(coef) % p
            if cc:
                out[tuple(exps)] = cc
        eqs.append(out)
    return eqs, nvars


def main():
    p = P
    lam, pts = find_curve(p)
    # points in chart X2=1
    affine = [X for X in pts if X[2] % p != 0]
    # normalize X2=1
    inv = lambda z: pow(z % p, -1, p)
    chart = []
    for X in affine:
        iz = inv(X[2])
        chart.append(tuple((x * iz) % p for x in X))
    # distinct factor base candidate points by X1 values
    by_x1 = {}
    for X in chart:
        by_x1.setdefault(X[1], []).append(X)
    print(f"theta curve p={p} lambda={lam} smooth=1 points={len(pts)} "
          f"chart X2=1 points={len(chart)} distinct X1 values={len(by_x1)}")
    rng = random.Random(20261215)
    # choose S of B X1 values that yield 2 points each if possible
    good_vals = [v for v, L in by_x1.items() if len(L) >= 2]
    print("X1 values with >=2 chart points:", len(good_vals))
    for B in [2, 3]:
        if len(good_vals) < B:
            print("not enough factor values for B", B)
            continue
        chosen = rng.sample(good_vals, B)
        S_vals = sorted(chosen)
        F = []
        for v in S_vals:
            F.extend(by_x1[v][:2])
        # injective projection on F
        weights = None
        for _ in range(1000):
            w = (rng.randrange(1, p), rng.randrange(1, p), rng.randrange(1, p))
            ts = [(w[0] * X[0] + w[1] * X[1] + w[2] * X[3]) % p for X in F]
            if len(set(ts)) == len(F):
                weights = w
                break
        print(f"--- B={B} S={S_vals} |F|={len(F)} weights={weights} ---")
        if weights is None:
            print("no injective projection"); continue
        # truth: coplanar with target via distinct triple from F (projection distinct automatic)
        fset_ids = list(range(len(F)))
        reachable_T = set()
        targets = []
        for tri in itertools.combinations(fset_ids, 3):
            P1, P2, P3 = F[tri[0]], F[tri[1]], F[tri[2]]
            # plane through triple; find all chart points coplanar
            for T in chart:
                if T in F:
                    continue
                if det4_incidence(T, P1, P2, P3, p) == 0:
                    reachable_T.add(T)
        # also count truth directly for chosen T
        cand_yes = sorted(reachable_T)
        cand_no = [T for T in chart if T not in reachable_T and T not in F]
        for label, T in [("reachable", cand_yes[0] if cand_yes else None),
                         ("nonreach", cand_no[0] if cand_no else None)]:
            if T is None:
                print(f"  no {label} target available"); continue
            # restrict truth to triples using our factor base with projection distinct
            # (F already projection-distinct)
            truth = any(det4_incidence(T, F[i], F[j], F[k], p) == 0
                        for i, j, k in itertools.combinations(range(len(F)), 3))
            eqs, nvars = build_incidence_system(F, S_vals, T, p, lam, weights)
            print(f"  {label} T={T}: vars={nvars} eqs={len(eqs)} truth={truth} "
                  f"max_terms={max(len(e) for e in eqs)}")
            res = f4.f4_solve(eqs, nvars, p, time_limit=20.0)
            print(f"    theta incidence F4: unit={res['unit']} timeout={res['timeout']} "
                  f"qdim={res['quotient_dim']} basis={res['basis']} rows={res['total_rows']} "
                  f"maxcols={res['max_cols']} maxLMdeg={res['max_LM_deg']} "
                  f"time={res['time']:.3f}s unit_matches={res['unit'] == (not truth)}")
        print()


if __name__ == "__main__":
    main()
