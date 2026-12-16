#!/usr/bin/env python3
"""
Riemann-Roch L(4O) divisor presentation of Amadori-Pintore-Sala (APS)
relation solving, tested end-to-end on the public T101 fixture.

Curve E: y^2 = x^3 + 59x + 6 over F_101, order n=107, G=(78,4),
Q=(28,28), public log alpha=37.

A random labeled factor base R_i = [u_i]G + [v_i]Q has known labels
(u_i,v_i).  A signed 4-sum P1+...+P4=O is equivalent to a principal divisor
in L(4O), represented by f = y - (alpha x^2 + s x + t).  Its norm
N_f(X) = (alpha X^2 + s X + t)^2 - (X^3 + 59X + 6) has degree 4, and its
roots must lie in the factor-base x-set V.  Writing

    N_f(X) * Q(X) = F_V(X),   deg Q = s-4,

and matching coefficients gives a polynomial system in (alpha,s,t,q_i)
solved by a grevlex Groebner basis over GF(101).  Roots are extracted from
the basis, verified by EC addition, and one informative relation
A*G + B*Q = O recovers alpha = -A/B mod 107.
"""

from __future__ import annotations

import random
import time

import sympy as sp


P = 101
A_CURVE = 59
B_CURVE = 6
N = 107
G = (78, 4)
Q = (28, 28)
ALPHA = 37


def point_add(Pt, Qt, p=P, a=A_CURVE):
    if Pt is None:
        return Qt
    if Qt is None:
        return Pt
    x1, y1 = Pt
    x2, y2 = Qt
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = (3 * x1 * x1 + a) * pow((2 * y1) % p, -1, p) % p
    else:
        lam = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def point_neg(Pt, p=P):
    return None if Pt is None else (Pt[0], (-Pt[1]) % p)


def scalar_mul(k, Pt, p=P, a=A_CURVE):
    R = None
    A = Pt
    while k:
        if k & 1:
            R = point_add(R, A, p, a)
        A = point_add(A, A, p, a)
        k >>= 1
    return R


def gauss_solve_linear(rows, ncols, p):
    """Solve linear system rows (coeffs + rhs) mod p; return one solution."""
    M = [[v % p for v in row] for row in rows]
    nr = len(M)
    rank = 0
    pivots = []
    for col in range(ncols):
        piv = next((r for r in range(rank, nr) if M[r][col] % p), None)
        if piv is None:
            continue
        M[rank], M[piv] = M[piv], M[rank]
        inv = pow(M[rank][col], -1, p)
        M[rank] = [(v * inv) % p for v in M[rank]]
        for r in range(nr):
            if r != rank and M[r][col] % p:
                fac = M[r][col]
                M[r] = [(M[r][c] - fac * M[rank][c]) % p for c in range(ncols + 1)]
        pivots.append(col)
        rank += 1
    for r in range(rank, nr):
        if all(M[r][c] == 0 for c in range(ncols)) and M[r][ncols] % p != 0:
            return None
    sol = [0] * ncols
    for r, col in enumerate(pivots):
        sol[col] = M[r][ncols]
    return sol


def main():
    assert scalar_mul(ALPHA, G) == Q
    assert scalar_mul(N, G) is None

    # Deterministic random labeled factor base of s=6 x-orbits.
    rng = random.Random(2)
    FB = []
    xs = set()
    s_len = 6
    while len(FB) < s_len:
        u = rng.randrange(1, N)
        v = rng.randrange(1, N)
        R = point_add(scalar_mul(u, G), scalar_mul(v, Q))
        if R is None or R[0] in xs or R[1] == 0:
            continue
        xs.add(R[0])
        FB.append((u, v, R))
    print("Fixture T101: p=101 a=59 b=6 n=107 G=(78,4) Q=(28,28)")
    print("Labeled factor base (u,v,x,y):")
    for u, v, R in FB:
        print(f"  ({u:3d},{v:3d}) -> {R}")

    X = sp.Symbol("X")
    al, ss, tt = sp.symbols("alpha s t")
    qvars = list(sp.symbols("q0:" + str(s_len - 3)))
    vars_all = [al, ss, tt] + qvars

    FV = sp.Integer(1)
    for u, v, R in FB:
        FV = sp.expand(FV * (X - R[0]))
    Nf = sp.expand((al * X ** 2 + ss * X + tt) ** 2 - (X ** 3 + A_CURVE * X + B_CURVE))
    Qpoly = sum(qvars[i] * X ** i for i in range(s_len - 3))
    prod = sp.expand(Nf * Qpoly)
    PFV = sp.Poly(FV, X)
    Pprod = sp.Poly(prod, X)
    eqs = [
        sp.Poly(sp.expand(Pprod.nth(k) - PFV.nth(k)), *vars_all, domain=sp.GF(P)).as_expr()
        for k in range(s_len + 1)
    ]
    t0 = time.perf_counter()
    Gb = sp.groebner(eqs, *vars_all, order="grevlex", modulus=P)
    t_gb = time.perf_counter() - t0
    print(f"\nGB built in {t_gb:.3f}s, {len(Gb.polys)} polynomials")
    for g in Gb.polys:
        print("  ", g.as_expr())

    # Extract univariate polynomial in t and solve linear equations for others.
    exprs = [g.as_expr() for g in Gb.polys]
    uni_t = [e for e in exprs if e.free_symbols <= {tt} and tt in e.free_symbols]
    assert uni_t, "no univariate t equation in basis"
    roots_t = []
    for r in range(P):
        if all(int(sp.expand(e.subs(tt, r))) % P == 0 for e in uni_t):
            roots_t.append(r)
    print("t roots in F_101:", roots_t)

    solved = False
    for tv in roots_t:
        # substitute t, solve the remaining linear equations for all variables
        rows = []
        for e in exprs:
            ee = sp.expand(e.subs(tt, tv))
            # Build linear coefficients in vars_all (excluding t)
            coeffs = []
            const = int(ee.subs({v: 0 for v in vars_all})) % P
            for v in vars_all:
                # coefficient of v at 0
                cv = sp.expand(ee).coeff(v)
                val = int(cv.subs({w: 0 for w in vars_all})) % P
                coeffs.append(val)
            # Equation const + sum coeffs*v = 0 -> sum coeffs*v = -const
            rows.append(coeffs + [(-const) % P])
        sol = gauss_solve_linear(rows, len(vars_all), P)
        if sol is None:
            continue
        vals = dict(zip(vars_all, sol))
        vals[tt] = tv
        av, sv, tvv = vals[al], vals[ss], vals[tt]
        # N_f(X) = (av X^2 + sv X + tvv)^2 - (X^3 + aX + b)
        qpoly = av * X ** 2 + sv * X + tvv
        Npoly = sp.Poly(sp.expand(qpoly ** 2 - (X ** 3 + A_CURVE * X + B_CURVE)), X, modulus=P)
        # roots of N_f that Lie in the factor base x-set
        root_x = []
        for r in range(P):
            if int(Npoly.eval(r)) % P == 0:
                root_x.append(r)
        if not all(r in xs for r in root_x) or len(root_x) != 4:
            continue
        # match roots to FB indices (with multiplicity; generic distinct)
        # determine sign: R=(x,y) lies on f=y-q(x)=0 -> +1, else -R lies -> -1
        idx_used = []
        signs = []
        ok = True
        for r in root_x:
            cand = [i for i, (_, _, RR) in enumerate(FB) if RR[0] == r]
            if not cand:
                ok = False
                break
            i = cand[0]
            u, v, RR = FB[i]
            xx, yy = RR
            qval = (av * xx * xx + sv * xx + tvv) % P
            if qval == yy % P:
                sg = 1
            elif qval == (-yy) % P:
                sg = -1
            else:
                ok = False
                break
            idx_used.append(i)
            signs.append(sg)
        if not ok:
            continue
        # verify signed zero sum
        S = None
        for i, sg in zip(idx_used, signs):
            Pt = FB[i][2] if sg == 1 else point_neg(FB[i][2])
            S = point_add(S, Pt)
        if S is not None:
            continue
        Acoef = sum(sg * FB[i][0] for i, sg in zip(idx_used, signs)) % N
        Bcoef = sum(sg * FB[i][1] for i, sg in zip(idx_used, signs)) % N
        if Bcoef == 0:
            continue
        alpha_rec = (-Acoef * pow(Bcoef, -1, N)) % N
        ok = (alpha_rec == ALPHA) and (scalar_mul(alpha_rec, G) == Q)
        print(
            f"solution t={tvv} alpha={av} s={sv}; roots={root_x}; signs={signs}; "
            f"relation {Acoef}+{Bcoef}*alpha=0 mod {N}; alpha_rec={alpha_rec}; solved={ok}"
        )
        if ok:
            solved = True
            break

    print(f"\nRiemann-Roch L(4O) APS m=4 end-to-end solved={solved}")
    print("This is a tiny fixture test of the alternative divisor presentation;")
    print("it is not a scalable bounded Semaev oracle or a cube-root attack.")


if __name__ == "__main__":
    main()
