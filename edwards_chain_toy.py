#!/usr/bin/env python3
"""
Complete Edwards-coordinate algebraic representation test (untested
representation requested): bounded decomposition system on an Edwards curve
x^2+y^2 = 1 + d x^2 y^2 (d nonsquare => complete addition law) versus the
Weierstrass x-only S3-chain representation.

Factor base: points in the prime-order subgroup with y-coordinate in S
(|S|=B); both signs x=+- are represented automatically by the curve equation
x_i^2=(1-y_i^2)/(1-d y_i^2), and y(-P)=y(P) mirrors Weierstrass x-orbits.
Addition chain (complete Edwards law):
 X' = (x1 y2 + y1 x2)/(1 + d x1 x2 y1 y2)
 Y' = (y1 y2 - x1 x2)/(1 - d x1 x2 y1 y2)
cleared denominators:
 X'(1+d x1 x2 y1 y2) - (x1 y2 + y1 x2)=0
 Y'(1-d x1 x2 y1 y2) - (y1 y2 - x1 x2)=0
Final state only constrains Y_m = target y-coordinate T_y (since y(-P)=y(P)).

System size m=3: variables (x1,y1,x2,y2,x3,y3,X2,Y2) = 8; equations:
3 curve quartics + 3 L_S(y_i) + 2 addition eqs (state X2,Y2) + 1 final Y eq
= 9 equations, total degrees up to 5 (sparse).  Compare with Weierstrass
x-only S3-chain (4 vars, 5 eqs, degrees 4/B) and expanded f4 (3 vars,
4 eqs, dense) from semaev_direct_vs_chain_toy.py.

Toy fixtures: p=101,d=27, full order 92=4*23 (prime subgroup n=23); also
p=149,d=11, full order 172=4*43 (n=43) for one check.
"""

from __future__ import annotations

import itertools
import random
import time

import f4_chain_scaling_toy as f4


# ---------------------------------------------------------------------------
# Edwards arithmetic
# ---------------------------------------------------------------------------


def eadd(P, Q, p, d):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    den1 = (1 + d * x1 * x2 * y1 * y2) % p
    den2 = (1 - d * x1 * x2 * y1 * y2) % p
    x3 = (x1 * y2 + y1 * x2) % p * pow(den1, -1, p) % p
    y3 = (y1 * y2 - x1 * x2) % p * pow(den2, -1, p) % p
    return (x3, y3)


def emul(k, P, p, d):
    R = None
    A = P
    while k:
        if k & 1:
            R = eadd(R, A, p, d)
        A = eadd(A, A, p, d)
        k >>= 1
    return R


def is_sq(a, p):
    a %= p
    return a == 0 or pow(a, (p - 1) // 2, p) == 1


def order_edwards(d, p):
    cnt = 0
    for y in range(p):
        den = (1 - d * y * y) % p
        if den == 0:
            continue
        x2 = (1 - y * y) % p * pow(den, -1, p) % p
        if is_sq(x2, p):
            cnt += 1 if x2 == 0 else 2
    return cnt


def all_edwards_points(p, d):
    pts = []
    for y in range(p):
        den = (1 - d * y * y) % p
        if den == 0:
            continue
        x2 = (1 - y * y) % p * pow(den, -1, p) % p
        if x2 == 0:
            pts.append((0, y))
        elif is_sq(x2, p):
            r = next(t for t in range(p) if t * t % p == x2)
            pts.append((r, y))
            pts.append(((-r) % p, y))
    return pts


def pick_subgroup(p, d, n, rng):
    pts = all_edwards_points(p, d)
    # find point whose [4]P has order n (prime)
    for P in pts:
        Q = emul(4, P, p, d)
        if Q is not None and Q != (0, 1):
            return Q
    raise RuntimeError("no subgroup generator")


# ---------------------------------------------------------------------------
# system builder
# ---------------------------------------------------------------------------


def build_edwards_system(S_y, m, Ty, p, d):
    # variable indices
    # x_i = 2i, y_i = 2i+1 for i=0..m-1
    base = 2 * m
    nstate = m - 2
    # state j (0..nstate-1) represents sum of first j+2 points: S_{j+2}
    nvars = base + 2 * nstate
    eqs = []
    zero = (0,) * nvars
    one = f4.pconst(1, nvars, p)

    def pv(i):
        return f4.pvar(i, nvars)

    def pmul_list(polys):
        out = f4.pconst(1, nvars, p)
        for poly in polys:
            out = f4.pmul(out, poly, p)
        return out

    # curve equations and L_S(y_i)
    for i in range(m):
        xi2 = f4.pmul(pv(2 * i), pv(2 * i), p)
        yi2 = f4.pmul(pv(2 * i + 1), pv(2 * i + 1), p)
        eq = f4.padd(f4.padd(xi2, yi2, p), f4.pconst(-1, nvars, p), p)
        eq = f4.padd(eq, f4.pscale(f4.pmul(xi2, yi2, p), -d, p), p)
        eqs.append(f4.pnorm(eq, p))
        eqs.append(f4.L_S_poly(2 * i + 1, S_y, nvars, p))

    def xvar(i):
        return pv(2 * i)

    def yvar(i):
        return pv(2 * i + 1)

    def Xstate(j):
        return pv(base + 2 * j)

    def Ystate(j):
        return pv(base + 2 * j + 1)

    def add_equations(px, py, cx, cy, ox, oy):
        """append cleared-denominator Edwards addition equations."""
        # product P = px*cx*py*cy (dict polynomials)
        P = pmul_list([px, cx, py, cy])
        # EqX: ox*(1+dP) - (px*cy + py*cx) = 0  (if ox is not None)
        if ox is not None:
            lhs = f4.padd(ox, f4.pscale(f4.pmul(ox, P, p), d, p), p)
            rhs = f4.padd(f4.pmul(px, cy, p), f4.pmul(py, cx, p), p)
            eqs.append(f4.pnorm(f4.padd(lhs, f4.pscale(rhs, -1, p), p), p))
        # EqY: oy*(1-dP) - (py*cy - px*cx) = 0
        lhs = f4.padd(oy, f4.pscale(f4.pmul(oy, P, p), -d, p), p)
        rhs = f4.padd(f4.pmul(py, cy, p),
                      f4.pscale(f4.pmul(px, cx, p), -1, p), p)
        eqs.append(f4.pnorm(f4.padd(lhs, f4.pscale(rhs, -1, p), p), p))

    # states j=0..nstate-1: sum of first j+2 points
    for j in range(nstate):
        if j == 0:
            px, py = xvar(0), yvar(0)
            cx, cy = xvar(1), yvar(1)
        else:
            px, py = Xstate(j - 1), Ystate(j - 1)
            cx, cy = xvar(j + 1), yvar(j + 1)
        add_equations(px, py, cx, cy, Xstate(j), Ystate(j))

    # final addition step: prev = state nstate-1 (or P1 if m=2), curr=P_{m-1}
    if m == 2:
        px, py = xvar(0), yvar(0)
        cx, cy = xvar(1), yvar(1)
    else:
        px, py = Xstate(nstate - 1), Ystate(nstate - 1)
        cx, cy = xvar(m - 1), yvar(m - 1)
    # only Y equation with oy = Ty constant
    add_equations(px, py, cx, cy, None, f4.pconst(Ty, nvars, p))
    return eqs, nvars


def reachable_y_set(S_y, m, p, d, coords, n):
    # factor base points: for each y in S_y, point_from_y using stored coords map
    # actual two points (x,y), (-x,y); signed choices covered by choosing x=+-.
    fb_pts = []
    for y in S_y:
        x = coords[y]
        fb_pts.append((x, y))
        fb_pts.append(((-x) % p, y))
    out = set()
    for tup in itertools.product(fb_pts, repeat=m):
        R = None
        for P in tup:
            R = eadd(R, P, p, d)
        if R is not None:
            out.add(R[1])
    return out


def run_case(p, d, n, m, B, seed=20261215):
    rng = random.Random(seed)
    Gsub = pick_subgroup(p, d, n, rng)
    # collect distinct subgroup y values with one x coordinate each
    ycoord = {}
    P = None
    for k in range(1, n):
        Q = emul(k, Gsub, p, d)
        if Q is not None and Q[1] not in ycoord:
            ycoord[Q[1]] = Q[0]
    ys = list(ycoord.keys())
    rng.shuffle(ys)
    S_y = ys[:B]
    reach = reachable_y_set(S_y, m, p, d, ycoord, n)
    # choose reachable target y and non-reachable target y (if exists)
    targets = [("reachable", sorted(reach)[0])]
    non = [y for y in ys if y not in reach]
    if non:
        targets.append(("nonreach", non[0]))
    print(f"*** p={p} d={d} subgroup n={n} m={m} B={B} S_y={S_y} ***")
    for label, Ty in targets:
        eqs, nvars = build_edwards_system(S_y, m, Ty, p, d)
        print(f"  {label} target T_y={Ty}: vars={nvars} eqs={len(eqs)} "
              f"max_terms={max(len(e) for e in eqs)}")
        res = f4.f4_solve(eqs, nvars, p, time_limit=20.0)
        print(f"    Edwards F4: unit={res['unit']} timeout={res['timeout']} "
              f"qdim={res['quotient_dim']} basis={res['basis']} rows={res['total_rows']} "
              f"maxcols={res['max_cols']} maxLMdeg={res['max_LM_deg']} time={res['time']:.3f}s")
        truth = Ty in reach
        print(f"    truth={truth} (reachable_y_set size={len(reach)} of {len(ys)} subgroup y-values) "
              f"unit_matches={res['unit'] == (not truth)}")
    print()


def main():
    print("Complete Edwards-coordinate decomposition system (toy F4 benchmark)")
    print("Comparison targets: Weierstrass x-only S3-chain m=3 T101 B=2: 0.013s")
    print("(direct expanded f4: 0.018s); B=3 chain 0.276s / direct 0.097s.")
    print()
    run_case(101, 27, 23, m=3, B=2)
    run_case(101, 27, 23, m=3, B=3)
    run_case(149, 11, 43, m=3, B=2)


if __name__ == "__main__":
    main()
