#!/usr/bin/env python3
"""
Riemann-Roch L(5O) divisor presentation of APS m=5 on the T101 fixture.

E: y^2 = x^3 + 59x + 6 over F_101, prime order n=107, G=(78,4), Q=(28,28),
alpha=37.  A general function in L(5O) is

    f = (X + u) y - (a2 X^2 + s X + t)

with four projective parameters (u,a2,s,t).  Its norm

    N_f(X) = (X+u)^2 (X^3 + 59X + 6) - (a2 X^2 + s X + t)^2

has degree 5 (monic).  Requiring N_f(X) | F_V(X)=prod(X-x_i) for a random
labeled factor base V gives coefficient equations solved by a grevlex
Groebner basis over GF(101).  Roots are checked against the factor base and
all 32 sign patterns; an accepted 5-sum gives A*G + B*Q = O and
alpha = -A/B mod 107.
"""

from __future__ import annotations

import random
import time

import sympy as sp


P = 101
AC = 59
BC = 6
N = 107
G = (78, 4)
Q = (28, 28)
ALPHA = 37


def add(Pt, Qt, p=P, a=AC):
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


def neg(Pt, p=P):
    return None if Pt is None else (Pt[0], (-Pt[1]) % p)


def mul(k, Pt, p=P, a=AC):
    R = None
    A = Pt
    while k:
        if k & 1:
            R = add(R, A, p, a)
        A = add(A, A, p, a)
        k >>= 1
    return R


def linear_solve(rows, ncols, p):
    M = [[v % p for v in r] for r in rows]
    nr = len(M)
    rank = 0
    piv = []
    for col in range(ncols):
        pivrow = next((r for r in range(rank, nr) if M[r][col] % p), None)
        if pivrow is None:
            continue
        M[rank], M[pivrow] = M[pivrow], M[rank]
        inv = pow(M[rank][col], -1, p)
        M[rank] = [(v * inv) % p for v in M[rank]]
        for r in range(nr):
            if r != rank and M[r][col] % p:
                f = M[r][col]
                M[r] = [(M[r][c] - f * M[rank][c]) % p for c in range(ncols + 1)]
        piv.append(col)
        rank += 1
    for r in range(rank, nr):
        if all(M[r][c] == 0 for c in range(ncols)) and M[r][ncols] % p != 0:
            return None
    if rank < ncols:
        return None
    sol = [0] * ncols
    for r, col in enumerate(piv):
        sol[col] = M[r][ncols]
    return sol


def attempt(seed):
    rng = random.Random(seed)
    s_len = 6
    FB = []
    xs = set()
    while len(FB) < s_len:
        u = rng.randrange(1, N)
        v = rng.randrange(1, N)
        R = add(mul(u, G), mul(v, Q))
        if R is None or R[0] in xs or R[1] == 0:
            continue
        xs.add(R[0])
        FB.append((u, v, R))
    X = sp.Symbol("X")
    U, A2, S, T = sp.symbols("u a2 s t")
    q0, q1 = sp.symbols("q0 q1")
    vars_all = [U, A2, S, T, q0, q1]
    FV = sp.Integer(1)
    for _, _, R in FB:
        FV = sp.expand(FV * (X - R[0]))
    Nf = sp.expand((X + U) ** 2 * (X ** 3 + AC * X + BC) - (A2 * X ** 2 + S * X + T) ** 2)
    Qpoly = q0 + q1 * X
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
    exprs = [g.as_expr() for g in Gb.polys]
    # find univariate equations (here t^2 + const)
    uni_any = []
    for e in exprs:
        fs = e.free_symbols
        if len(fs) == 1:
            uni_any.append((next(iter(fs)), e))
    # try each candidate univariate variable and roots
    for v, poly in uni_any:
        roots = [r for r in range(P) if int(sp.expand(poly.subs(v, r))) % P == 0]
        rem_vars = [w for w in vars_all if w != v]
        for rv in roots:
            rows = []
            for e in exprs:
                ee = sp.expand(e.subs(v, rv))
                const = int(ee.subs({w: 0 for w in rem_vars})) % P
                coeffs = [int(sp.expand(ee).coeff(w).subs({z: 0 for z in rem_vars})) % P for w in rem_vars]
                rows.append(coeffs + [(-const) % P])
            sol = linear_solve(rows, len(rem_vars), P)
            if sol is None:
                continue
            vals = dict(zip(rem_vars, sol))
            vals[v] = rv
            uv, a2, sv, tv = vals[U], vals[A2], vals[S], vals[T]
            # norm monic polynomial
            Npoly = sp.Poly(
                sp.expand((X + uv) ** 2 * (X ** 3 + AC * X + BC) - (a2 * X ** 2 + sv * X + tv) ** 2),
                X, modulus=P,
            )
            root_x = [r for r in range(P) if int(Npoly.eval(r)) % P == 0]
            if len(root_x) != 5 or not all(r in xs for r in root_x):
                continue
            idxs, signs = [], []
            ok = True
            for r in root_x:
                cand = [i for i, (_, _, RR) in enumerate(FB) if RR[0] == r]
                if not cand:
                    ok = False
                    break
                i = cand[0]
                u, vv, RR = FB[i]
                xx, yy = RR
                qval = (a2 * xx * xx + sv * xx + tv) % P
                bcoef = (xx + uv) % P
                if bcoef * yy % P == qval:
                    sg = 1
                elif bcoef * (-yy) % P == qval:
                    sg = -1
                else:
                    ok = False
                    break
                idxs.append(i)
                signs.append(sg)
            if not ok:
                continue
            Ssum = None
            for i, sg in zip(idxs, signs):
                Ssum = add(Ssum, FB[i][2] if sg == 1 else neg(FB[i][2]))
            if Ssum is not None:
                continue
            Acoef = sum(sg * FB[i][0] for i, sg in zip(idxs, signs)) % N
            Bcoef = sum(sg * FB[i][1] for i, sg in zip(idxs, signs)) % N
            if Bcoef == 0:
                continue
            arom = (-Acoef * pow(Bcoef, -1, N)) % N
            if arom == ALPHA and mul(arom, G) == Q:
                return {
                    "seed": seed, "FB": FB, "xs": [R[0] for _, _, R in FB],
                    "gb_time": t_gb, "roots": root_x, "signs": signs,
                    "A": Acoef, "B": Bcoef, "alpha": arom,
                    "kb": len(Gb.polys), "exprs": exprs,
                }
    return None


def main():
    assert mul(ALPHA, G) == Q
    for seed in range(2, 30):
        res = attempt(seed)
        if res:
            print("Riemann-Roch L(5O) APS m=5 on T101 (p=101,a=59,b=6,n=107,log=37)")
            print("factor-base x:", res["xs"])
            print(f"GB built in {res['gb_time']:.3f}s, {res['kb']} polynomials:")
            for e in res["exprs"]:
                print("  ", e)
            print(f"roots={res['roots']} signs={res['signs']}")
            print(f"relation {res['A']}+{res['B']}*alpha=0 mod {N}; alpha_rec={res['alpha']} solved=True")
            return
    print("No solution found in seeds 2..29")


if __name__ == "__main__":
    main()
