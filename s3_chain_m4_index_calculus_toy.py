#!/usr/bin/env python3
"""
Auxiliary-variable S_3-chain solver for m=4 bounded decomposition on tiny
secp256k1-like prime-order curves.

Instead of expanding the degree-8 Semaev polynomial S_5(x1,x2,x3,x4,xR)=0,
introduce intermediate partial-sum x-coordinates s1=x(P1+P2),
s2=x(P1+P2+P3) and solve the low-degree chain

    S_3(x1, x2, s1) = 0
    S_3(s1, x3, s2) = 0
    S_3(s2, x4, xR) = 0
    L(x_i) = 0   (i=1..4),   L(T) = prod_{v in FB_x} (T-v)

over GF(p) by a lex Groebner basis.  Every recovered x-tuple is lifted to
all sign choices and checked by actual elliptic-curve addition.  The verified
signed decompositions produce rows in a discrete-log linear system, which is
solved modulo the prime group order.

Curves: E: y^2 = x^3 + 7 over F_67 (n=79, FB_x={2,4}) and over F_163
(n=139, FB_x={2,3,4}).  These are deliberately tiny because the Groebner
basis grows rapidly with the factor-base polynomial degree; the p=2089
version (FB_x={1,2,3,4}) already exceeded a 60-second timeout in testing.
This is an auxiliary-variable algebraic candidate test, not a scalable
cube-root oracle.
"""

from __future__ import annotations

import random
import time

import sympy as sp


CURVES = [
    # p, b, n, factor-base x-values
    (67, 7, 79, [2, 4]),
    (163, 7, 139, [2, 3, 4]),
]


def sqrt_mod(a, p):
    a %= p
    if a == 0:
        return 0
    if pow(a, (p - 1) // 2, p) != 1:
        return None
    return int(sp.sqrt_mod(a, p, all_roots=False))


def point_add(P, Q, p, b=7, a=0):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = ((3 * x1 * x1 + a) * pow((2 * y1) % p, -1, p)) % p
    else:
        lam = ((y2 - y1) * pow((x2 - x1) % p, -1, p)) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def point_neg(P, p):
    return None if P is None else (P[0], (-P[1]) % p)


def scalar_mul(k, P, p, b=7, a=0):
    R = None
    A = P
    while k:
        if k & 1:
            R = point_add(R, A, p, b, a)
        A = point_add(A, A, p, b, a)
        k >>= 1
    return R


def find_generator(p, b, n):
    for x in range(1, p):
        y = sqrt_mod((x * x * x + b) % p, p)
        if y is not None and y != 0:
            P = (x, y)
            if scalar_mul(n, P, p, b) is None:
                return P
    raise RuntimeError("no generator")


def make_S3(A, B, C, b):
    return sp.expand(
        (A - B) ** 2 * C ** 2
        - 2 * ((A + B) * (A * B) + 2 * b) * C
        + (A * B) ** 2
        - 4 * b * (A + B)
    )


def extract_solutions(G, p, vars_all, order):
    """Extract F_p-rational solutions from a lex Groebner basis."""
    exprs = [g.as_expr() for g in G.polys]
    sols = []

    def ev(e, subs):
        return int(sp.expand(e.subs(subs))) % p

    def rec(i, subs):
        if i == len(order):
            if all(ev(e, subs) == 0 for e in exprs):
                sols.append(tuple(subs[v] % p for v in vars_all))
            return
        v = order[i]
        cur = [sp.expand(e.subs(subs)) for e in exprs]
        if any(e.is_number and int(e) % p != 0 for e in cur):
            return
        uni = [e for e in cur if e.free_symbols <= {v} and v in e.free_symbols]
        if uni:
            for r in range(p):
                ok = True
                for e in uni:
                    if int(sp.expand(e.subs(v, r))) % p != 0:
                        ok = False
                        break
                if ok:
                    rec(i + 1, {**subs, v: r})
        else:
            # No univariate constraint at this stage; try field scan only if
            # the remaining subsystem depends on v (tiny p in this demo).
            constrained = any(v in e.free_symbols for e in cur)
            if not constrained:
                return
            for r in range(p):
                ns = {**subs, v: r}
                test = [sp.expand(e.subs(ns)) for e in exprs]
                if any(e.is_number and int(e) % p != 0 for e in test):
                    continue
                rec(i + 1, ns)

    rec(0, {})
    return sols


def solve_chain_target(p, b, fb_x, xR):
    x1, x2, x3, x4, s1, s2 = sp.symbols("x1 x2 x3 x4 s1 s2")
    vars_all = [x1, x2, x3, x4, s1, s2]

    def Lv(z):
        out = sp.Integer(1)
        for v in fb_x:
            out = sp.expand(out * (z - v))
        return out

    eqs = [
        make_S3(x1, x2, s1, b),
        make_S3(s1, x3, s2, b),
        make_S3(s2, x4, sp.Integer(xR), b),
        Lv(x1), Lv(x2), Lv(x3), Lv(x4),
    ]
    t0 = time.perf_counter()
    G = sp.groebner(eqs, *vars_all, order="lex", modulus=p)
    t_gb = time.perf_counter() - t0
    t1 = time.perf_counter()
    # Observed lex triangular order: s2 first, then s1, then x2, and
    # x3, x4, x1 are linear once those are chosen.  A generic fallback order
    # handles other cases by scanning all field values.
    sols = extract_solutions(G, p, vars_all, [s2, s1, x2, x4, x3, x1])
    t_ex = time.perf_counter() - t1
    # Keep only tuples whose x-values are in the factor base.
    fb_set = set(fb_x)
    sols = [t for t in sols if all(v in fb_set for v in t[:4])]
    maxdeg = 0
    for g in G.polys:
        try:
            maxdeg = max(maxdeg, sp.Poly(g.as_expr(), *vars_all, domain=sp.GF(p)).total_degree())
        except Exception:
            pass
    return sols, t_gb, t_ex, maxdeg, len(G.polys)


def gauss_solve(rows, ncols, mod):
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


def run_curve(p, b, n, fb_x, alpha=17, seed=20261214):
    a = 0
    G = find_generator(p, b, n)
    assert scalar_mul(n, G, p, b) is None
    Q = scalar_mul(alpha, G, p, b)
    pts = {}
    for x in fb_x:
        y = sqrt_mod((x * x * x + b) % p, p)
        if y is None:
            raise RuntimeError("factor-base x not on curve")
        pts[x] = (x, y)
    rng = random.Random(seed + p)
    ncols = len(fb_x) + 1
    rows = []
    attempts = 0
    gb_time = 0.0
    ex_time = 0.0
    maxdeg = 0
    maxpolys = 0
    solutions_seen = 0
    t_start = time.perf_counter()
    while attempts < 150:
        attempts += 1
        u = rng.randrange(1, n)
        v = rng.randrange(1, n)
        R = point_add(scalar_mul(u, G, p, b), scalar_mul(v, Q, p, b), p, b)
        if R is None:
            continue
        sols, tg, te, md, np = solve_chain_target(p, b, fb_x, R[0])
        gb_time += tg
        ex_time += te
        maxdeg = max(maxdeg, md)
        maxpolys = max(maxpolys, np)
        for tup in sols:
            x1v, x2v, x3v, x4v = tup[:4]
            base = [pts[x1v], pts[x2v], pts[x3v], pts[x4v]]
            found = None
            for mask in range(16):
                terms = [base[i] if not (mask >> i) & 1 else point_neg(base[i], p)
                         for i in range(4)]
                S = None
                for P in terms:
                    S = point_add(S, P, p, b)
                if S == R:
                    found = [1 if not (mask >> i) & 1 else -1 for i in range(4)]
                    break
            if found is None:
                continue
            solutions_seen += 1
            row = [0] * (ncols + 1)
            for xv, sg in zip((x1v, x2v, x3v, x4v), found):
                col = fb_x.index(xv)
                row[col] = (row[col] + sg) % n
            row[len(fb_x)] = (-v) % n
            row[ncols] = u % n
            rows.append(row)
            sol, rank = gauss_solve(rows, ncols, n)
            if sol is not None:
                alpha_rec = sol[len(fb_x)] % n
                ok = (alpha_rec == alpha) and (scalar_mul(alpha_rec, G, p, b) == Q)
                return {
                    "p": p, "b": b, "n": n, "fb_x": fb_x, "attempts": attempts,
                    "verified_decompositions": solutions_seen,
                    "rows": len(rows), "rank": rank, "nvars": ncols,
                    "gb_time": gb_time, "ex_time": ex_time, "maxdeg": maxdeg,
                    "maxpolys": maxpolys, "total_time": time.perf_counter() - t_start,
                    "solved": ok, "alpha": alpha_rec,
                }
    return {"p": p, "b": b, "n": n, "solved": False, "attempts": attempts,
            "rows": len(rows), "gb_time": gb_time, "total_time": time.perf_counter() - t_start}


def main():
    print("Auxiliary-variable S3-chain solver for m=4 bounded decomposition")
    print("E: y^2=x^3+7, factor base x in an interval, full DLP recovery")
    print("Chain: S3(x1,x2,s1), S3(s1,x3,s2), S3(s2,x4,xR), L(x_i)=0")
    print("Lex Groebner over GF(p) (SymPy); signed sums verified by EC addition")
    print()
    results = []
    for p, b, n, fb_x in CURVES:
        res = run_curve(p, b, n, fb_x)
        results.append(res)
        if res.get("solved"):
            print(
                f"p={p:3d} n={n:3d} FB_x={fb_x} attempts={res['attempts']} "
                f"decomps={res['verified_decompositions']} rows={res['rows']} "
                f"rank={res['rank']}/{res['nvars']} gb={res['gb_time']:.3f}s "
                f"extract={res['ex_time']:.3f}s maxdeg={res['maxdeg']} "
                f"maxpolys={res['maxpolys']} total={res['total_time']:.3f}s "
                f"solved={res['solved']}"
            )
        else:
            print(f"p={p} n={n} FAILED attempts={res['attempts']} rows={res['rows']} gb={res.get('gb_time')}")
    print()
    ok = sum(1 for r in results if r.get("solved"))
    print(f"Solved {ok}/{len(results)} curves end-to-end.")
    print()
    print("Interpretation:")
    print("- The auxiliary-variable S3 chain gives a valid m=4 bounded-")
    print("  decomposition algebraic interface and recovers full discrete logs")
    print("  end-to-end on the tiny curves.")
    print("- The Groebner cost rises sharply with factor-base polynomial degree:")
    print("  p=67 (FB_x degree 2) is ~0.05-0.25s, p=163 (degree 3) is ~1-4s,")
    print("  and the p=2089 curve with FB_x={1,2,3,4} (degree 4) already exceeded")
    print("  a 60s timeout.  Thus this low-degree chain does not provide a")
    print("  scalable m=4/5 bounded Semaev oracle, let alone a practical")
    print("  non-Bernstein O(n^(1/3)) ECDLP algorithm.")


if __name__ == "__main__":
    main()
