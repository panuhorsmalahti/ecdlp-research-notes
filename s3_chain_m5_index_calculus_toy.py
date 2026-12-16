#!/usr/bin/env python3
"""
Auxiliary-variable S_3-chain solver for m=5 bounded decomposition on the tiny
secp256k1-like prime-order curve E: y^2 = x^3 + 7 over F_67 (n=79).

Factor base x-orbits: {2, 4} (four signed points).  A 5-sum decomposition
R = P1+P2+P3+P4+P5 is encoded by the low-degree chain

    S3(x1,x2,s1)=0, S3(s1,x3,s2)=0, S3(s2,x4,s3)=0,
    S3(s3,x5,x_R)=0,  L(x_i)=0 (L(T)=(T-2)(T-4)),

solved by a lex Groebner basis over GF(67).  Signed point sums are verified
by actual elliptic-curve addition; verified rows recover the discrete log.

This is the smallest end-to-end m=5 S3-chain test.  The p=163 version with
factor-base polynomial degree 3 already exceeded 40 s in testing.
"""

from __future__ import annotations

import random
import time

import sympy as sp


P, B, N = 67, 7, 79
FB_X = [2, 4]


def sqrt_mod(a, p=P):
    a %= p
    if a == 0:
        return 0
    if pow(a, (p - 1) // 2, p) != 1:
        return None
    return int(sp.sqrt_mod(a, p, all_roots=False))


def point_add(A, C, p=P, b=B):
    if A is None:
        return C
    if C is None:
        return A
    x1, y1 = A
    x2, y2 = C
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = (3 * x1 * x1) * pow((2 * y1) % p, -1, p) % p
    else:
        lam = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def point_neg(A, p=P):
    return None if A is None else (A[0], (-A[1]) % p)


def scalar_mul(k, A, p=P, b=B):
    R = None
    Q = A
    while k:
        if k & 1:
            R = point_add(R, Q, p, b)
        Q = point_add(Q, Q, p, b)
        k >>= 1
    return R


def find_generator():
    for x in range(1, P):
        y = sqrt_mod((x * x * x + B) % P)
        if y is not None and y != 0:
            G = (x, y)
            if scalar_mul(N, G) is None:
                return G
    raise RuntimeError("no generator")


def make_S3(A, C, D, b=B):
    return sp.expand(
        (A - C) ** 2 * D ** 2
        - 2 * ((A + C) * (A * C) + 2 * b) * D
        + (A * C) ** 2
        - 4 * b * (A + C)
    )


def Lv(z):
    out = sp.Integer(1)
    for v in FB_X:
        out = sp.expand(out * (z - v))
    return out


def extract_solutions(G, vars_all, order, p=P):
    exprs = [g.as_expr() for g in G.polys]
    sols = []

    def rec(i, subs):
        if i == len(order):
            if all(int(sp.expand(e.subs(subs))) % p == 0 for e in exprs):
                sols.append(tuple(subs[v] % p for v in vars_all))
            return
        v = order[i]
        cur = [sp.expand(e.subs(subs)) for e in exprs]
        if any(e.is_number and int(e) % p != 0 for e in cur):
            return
        uni = [e for e in cur if e.free_symbols <= {v} and v in e.free_symbols]
        if uni:
            for r in range(p):
                if all(int(sp.expand(e.subs(v, r))) % p == 0 for e in uni):
                    rec(i + 1, {**subs, v: r})
        else:
            # fallback small-field scan
            for r in range(p):
                ns = {**subs, v: r}
                test = [sp.expand(e.subs(ns)) for e in exprs]
                if any(e.is_number and int(e) % p != 0 for e in test):
                    continue
                rec(i + 1, ns)

    rec(0, {})
    return sols


def solve_target(xR):
    x1, x2, x3, x4, x5, s1, s2, s3 = sp.symbols("x1 x2 x3 x4 x5 s1 s2 s3")
    vars_all = [x1, x2, x3, x4, x5, s1, s2, s3]
    eqs = [
        make_S3(x1, x2, s1),
        make_S3(s1, x3, s2),
        make_S3(s2, x4, s3),
        make_S3(s3, x5, sp.Integer(xR)),
        Lv(x1), Lv(x2), Lv(x3), Lv(x4), Lv(x5),
    ]
    t0 = time.perf_counter()
    G = sp.groebner(eqs, *vars_all, order="lex", modulus=P)
    tgb = time.perf_counter() - t0
    t1 = time.perf_counter()
    sols = extract_solutions(G, vars_all, [s3, s2, s1, x2, x3, x4, x5, x1])
    tex = time.perf_counter() - t1
    fb_set = set(FB_X)
    sols = [t for t in sols if all(v in fb_set for v in t[:5])]
    maxdeg = 0
    for g in G.polys:
        try:
            maxdeg = max(maxdeg, sp.Poly(g.as_expr(), *vars_all, domain=sp.GF(P)).total_degree())
        except Exception:
            pass
    return sols, tgb, tex, maxdeg, len(G.polys)


def gauss_solve(rows, ncols, mod=N):
    A = [[v % mod for v in row] for row in rows]
    nr = len(A)
    rank = 0
    pivots = []
    for col in range(ncols):
        piv = next((r for r in range(rank, nr) if A[r][col] % mod), None)
        if piv is None:
            continue
        A[rank], A[piv] = A[piv], A[rank]
        inv = pow(A[rank][col], -1, mod)
        A[rank] = [(v * inv) % mod for v in A[rank]]
        for r in range(nr):
            if r != rank and A[r][col] % mod:
                fac = A[r][col]
                A[r] = [(A[r][c] - fac * A[rank][c]) % mod for c in range(ncols + 1)]
        pivots.append(col)
        rank += 1
    for r in range(rank, nr):
        if all(A[r][c] == 0 for c in range(ncols)) and A[r][ncols] % mod != 0:
            return None, rank
    if rank < ncols:
        return None, rank
    sol = [0] * ncols
    for r, col in enumerate(pivots):
        sol[col] = A[r][ncols]
    return sol, rank


def main():
    G = find_generator()
    alpha = 17
    Q = scalar_mul(alpha, G)
    pts = {x: (x, sqrt_mod((x * x * x + B) % P)) for x in FB_X}
    rng = random.Random(20261215)
    ncols = len(FB_X) + 1
    rows = []
    attempts = 0
    gb_time = ex_time = 0.0
    maxdeg = maxpolys = 0
    decomps = 0
    t0 = time.perf_counter()
    solved = False
    while attempts < 100:
        attempts += 1
        u = rng.randrange(1, N)
        v = rng.randrange(1, N)
        R = point_add(scalar_mul(u, G), scalar_mul(v, Q))
        if R is None:
            continue
        sols, tg, te, md, np = solve_target(R[0])
        gb_time += tg
        ex_time += te
        maxdeg = max(maxdeg, md)
        maxpolys = max(maxpolys, np)
        for tup in sols:
            xv = tup[:5]
            base = [pts[x] for x in xv]
            found = None
            for mask in range(32):
                terms = [base[i] if not (mask >> i) & 1 else point_neg(base[i]) for i in range(5)]
                S = None
                for Pt in terms:
                    S = point_add(S, Pt)
                if S == R:
                    found = [1 if not (mask >> i) & 1 else -1 for i in range(5)]
                    break
            if found is None:
                continue
            decomps += 1
            row = [0] * (ncols + 1)
            for x, sg in zip(xv, found):
                col = FB_X.index(x)
                row[col] = (row[col] + sg) % N
            row[len(FB_X)] = (-v) % N
            row[ncols] = u % N
            rows.append(row)
            sol, rank = gauss_solve(rows, ncols)
            if sol is not None:
                ar = sol[len(FB_X)] % N
                ok = (ar == alpha) and (scalar_mul(ar, G) == Q)
                print(
                    f"p={P} b={B} n={N} m=5 FB_x={FB_X} attempts={attempts} "
                    f"decomps={decomps} rows={len(rows)} rank={rank}/{ncols} "
                    f"gb={gb_time:.3f}s extract={ex_time:.3f}s maxdeg={maxdeg} "
                    f"maxpolys={maxpolys} total={time.perf_counter()-t0:.3f}s solved={ok}"
                )
                solved = ok
                break
        if solved:
            break
    if not solved:
        print(f"FAILED attempts={attempts} rows={len(rows)} gb={gb_time:.3f}s")
    print()
    print("m=5 S3-chain end-to-end toy result; p=163 (factor-base polynomial")
    print("degree 3) exceeded a 40s timeout for a single chain Groebner basis.")
    print("This verifies the m=5 algebraic interface at toy scale only; it is")
    print("not a scalable bounded Semaev oracle or a practical cube-root attack.")


if __name__ == "__main__":
    main()
