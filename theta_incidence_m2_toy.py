#!/usr/bin/env python3
"""
Level-4 theta-model projective-incidence toy (m=2 variant; m=3 F4 timeout
observed in theta_incidence_toy.py).

Curve E_lambda: X0^2+X2^2 = lambda X1 X3, X1^2+X3^2 = lambda X0 X2
(p=41, lambda=3, smooth, 48 points; affine chart X2=1, 48 points).
Plane section condition: four points P1,P2,T,Qfix in P^3 are coplanar iff
det([P1;P2;T;Qfix])=0.

Factor base F = chart points with X1 in S (B values, 2 points each).
m=2 incidence relation: two distinct factor-base points P1,P2 plus target T
and fixed curve point Qfix coplanar.  Variables: coordinates (X0,X1,X3; X2=1)
of P1,P2 (6 vars) + one Rabinowitsch variable z enforcing distinctness via an
injective linear projection on F (7 vars).  Equations: 2 curve quadrics + L_S
per point (4+2), coplanarity determinant (sparse degree<=3), distinctness
quadratic = 8 eqs in 7 vars.  Compare Weierstrass m=2 chain (2 vars, ~0.01s).
"""

from __future__ import annotations

import itertools
import random
import sympy as sp

import f4_chain_scaling_toy as f4


P = 41


def theta_points(p, lam):
    pts = []
    for x1 in range(p):
        for x2 in range(p):
            for x3 in range(p):
                if (1 + x2 * x2 - lam * x1 * x3) % p == 0 and \
                   (x1 * x1 + x3 * x3 - lam * x2) % p == 0:
                    pts.append((1, x1, x2, x3))
    for x2 in range(p):
        for x3 in range(p):
            if (x2 * x2 - lam * x3) % p == 0 and (1 + x3 * x3) % p == 0:
                pts.append((0, 1, x2, x3))
    for x3 in range(p):
        if 1 % p == 0 and (x3 * x3) % p == 0:
            pts.append((0, 0, 1, x3))
    if (1) % p == 0:
        pts.append((0, 0, 0, 1))
    return pts


def smooth(p, lam):
    def grad(X):
        x0, x1, x2, x3 = X
        g1 = [(2 * x0) % p, (-lam * x3) % p, (2 * x2) % p, (-lam * x1) % p]
        g2 = [(-lam * x2) % p, (2 * x1) % p, (-lam * x0) % p, (2 * x3) % p]
        return g1, g2
    for X in theta_points(p, lam):
        g1, g2 = grad(X)
        if all((g1[i] * g2[j] - g1[j] * g2[i]) % p == 0
               for i in range(4) for j in range(i + 1, 4)):
            return False
    return True


def det4(rows, p):
    return int(sp.Matrix(rows).det()) % p


def build_m2(F, S_vals, T, Qfix, p, lam, weights):
    m = 2
    nvars = 6 + 1
    a0, b0, c0, a1, b1, c1, z = sp.symbols("a0 b0 c0 a1 b1 c1 z")
    gens_vars = [a0, b0, c0, a1, b1, c1, z]
    eqs_sym = []
    for a, b, c in ((a0, b0, c0), (a1, b1, c1)):
        eqs_sym.append(a * a + 1 - lam * b * c)
        eqs_sym.append(b * b + c * c - lam * a)
        L = sp.expand(sp.prod([b - sp.Integer(v) for v in S_vals]))
        eqs_sym.append(L)
    rows = [list(T), list(Qfix), [a0, b0, sp.Integer(1), c0],
            [a1, b1, sp.Integer(1), c1]]
    eqs_sym.append(sp.Matrix(rows).det())
    w0, w1, w2 = weights
    t0 = w0 * a0 + w1 * b0 + w2 * c0
    t1 = w0 * a1 + w1 * b1 + w2 * c1
    eqs_sym.append(z * (t0 - t1) - 1)
    eqs = []
    for expr in eqs_sym:
        Ppoly = sp.Poly(sp.expand(expr), *gens_vars, modulus=p)
        d = {}
        for mon, coef in Ppoly.terms():
            cc = int(coef) % p
            if cc:
                d[mon] = cc
        eqs.append(d)
    return eqs, nvars


def main():
    p = P
    lam = 3
    assert smooth(p, lam)
    pts = theta_points(p, lam)
    inv = lambda z: pow(z % p, -1, p)
    chart = []
    for X in pts:
        if X[2] % p:
            iz = inv(X[2])
            chart.append(tuple((x * iz) % p for x in X))
    by_x1 = {}
    for X in chart:
        by_x1.setdefault(X[1], []).append(X)
    good = sorted(v for v, L in by_x1.items() if len(L) >= 2)
    rng = random.Random(20261215)
    B = 2
    S_vals = sorted(rng.sample(good, B))
    F = []
    for v in S_vals:
        F.extend(by_x1[v][:2])
    weights = None
    for _ in range(1000):
        w = (rng.randrange(1, p), rng.randrange(1, p), rng.randrange(1, p))
        ts = [(w[0] * X[0] + w[1] * X[1] + w[2] * X[3]) % p for X in F]
        if len(set(ts)) == len(F):
            weights = w
            break
    print(f"theta curve p={p} lambda={lam} smooth=1 points={len(pts)} chart points={len(chart)}")
    print(f"B={B} S={S_vals} F={F} weights={weights}")
    # choose Qfix, T from chart not in F
    others = [X for X in chart if X not in F]
    Qfix = others[0]
    reach = set()
    for i, j in itertools.combinations(range(len(F)), 2):
        for T in others:
            if T == Qfix:
                continue
            if det4([T, Qfix, F[i], F[j]], p) == 0:
                reach.add((T, i, j))
    # map T -> truth (exists distinct pair)
    truth_by_T = {}
    for T, i, j in reach:
        truth_by_T[T] = True
    cand_yes = sorted(set(T for T, i, j in reach), key=str)
    cand_no = [T for T in others if T not in truth_by_T and T != Qfix]
    for label, T in [("reachable", cand_yes[0] if cand_yes else None),
                     ("nonreach", cand_no[0] if cand_no else None)]:
        if T is None:
            print(f"no {label} target"); continue
        truth = T in truth_by_T
        eqs, nvars = build_m2(F, S_vals, T, Qfix, p, lam, weights)
        print(f"  {label} T={T}: vars={nvars} eqs={len(eqs)} truth={truth} "
              f"max_terms={max(len(e) for e in eqs)}")
        res = f4.f4_solve(eqs, nvars, p, time_limit=20.0)
        print(f"    theta m=2 incidence F4: unit={res['unit']} timeout={res['timeout']} "
              f"qdim={res['quotient_dim']} basis={res['basis']} rows={res['total_rows']} "
              f"maxcols={res['max_cols']} maxLMdeg={res['max_LM_deg']} time={res['time']:.3f}s "
              f"unit_matches={res['unit'] == (not truth)}")


if __name__ == "__main__":
    main()
