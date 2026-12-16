#!/usr/bin/env python3
"""
Concrete multivariate Coppersmith / Howgrave-Graham lattice experiment on the
Semaev bounded-decomposition box (S3 bivariate box, with S4..S7 bound scaling).

We build a square triangular lattice for a dense box polynomial f(x1,...,xn)
mod p with leading componentwise box degree beta=(d,...,d):

    for each monomial mu in box 0 <= mu_j <= (M+1)*d-1,
        i(mu) = min_j floor(mu_j / d),
        alpha = mu - i*beta,
        row(mu) = p^(M-i) * x^alpha * f(x)^i

(all rows vanish modulo p^M at any small root; leading monomials are exactly
the box monomials mu, so the basis is triangular).  Columns are scaled by
X^(sum mu); LLL yields short vectors.  If a reduced row has scaled norm
< p^M/sqrt(Ncols), its unscaled polynomial vanishes over Z at the root
(Howgrave-Graham/Coppersmith condition).

Executed:
  * p=1,000,000,007 smooth toy curve y^2=x^3+192800x+999822335 with generic
    points P=(1,123), Q=(2,456), S3 root (x1,x2)=(1,2),
    T=x(P+Q)=110886, X=4, M=2: LLL finds 34/36 short vectors below
    threshold; verify they vanish at the planted root and recover the root
    (2,1) (symmetric swap) by resultant/gcd/ground_roots.  This is a
    curve-equation/Semaev-box test, not a claimed prime-order DLP instance.
  * p=1009 prime-order toy T1009 (a=1,b=14,n=1013), points x=1,2 on curve,
    root (1,2), X=2, M=2,3: finite-M lattices (dim 36,64) produce no LLL
    vector below threshold.  The determinant-only condition already holds at
    X=2 for M=2,3 and asymptotically p^{1/6}=3.17>2; the failure is the
    omitted LLL approximation factor / sqrt(N) margin at tiny N, not
    determinant infeasibility.  Dimension grows as ((M+1)d)^m (4x per M here).
  * Determinant/LLL-bound scaling for S_{m+1} (n=m variables, d=2^{m-1});
    the explicit dense-box lattice bound tends to
    X < p^{2/(m(m+1)2^{m-1})}, matching the earlier Coppersmith beta_max
    proxy 1/(2^{m-2}m(m+1)) and far below the needed factor-base exponent
    ~p^{1/(m+1)} (or p^{1/6} for cubic-root parameters).  S4 (m=3) full box
    already needs dimension 512 at M=1, 1728 at M=2 (not run); S5+ actual
    supports are not full boxes, so m>=4 rows are dense-box proxy only.

No n^(1/3) claim; this is a non-generic lattice feasibility test.
"""

from __future__ import annotations

import math
import time

import sympy as sp
from sympy import Matrix


def ec_add(P, Q, p, a):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = (3 * x1 * x1 + a) * pow((2 * y1) % p, -1, p) % p
    else:
        lam = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def point_for_x(x, p, a, b, y_hint=None):
    rhs = (x * x * x + a * x + b) % p
    if y_hint is not None:
        if (y_hint * y_hint) % p != rhs:
            raise ValueError("y_hint does not lie on curve")
        return (x, y_hint % p)
    if p > 100000:
        raise ValueError("explicit y_hint required for large p")
    for y in range(p):
        if y * y % p == rhs:
            return (x, y)
    return None


def S3_dict_bivariate(Tval, p, a, b, x1, x2):
    """S3(x1,x2,Tval) mod p as dict exponent tuple (i,j)->centered coeff."""
    expr = sp.expand(
        (x1 - x2) ** 2 * Tval ** 2
        - 2 * ((x1 + x2) * (x1 * x2 + a) + 2 * b) * Tval
        + (x1 * x2 - a) ** 2
        - 4 * b * (x1 + x2)
    )
    P = sp.Poly(expr, x1, x2, modulus=p)
    f = {}
    for mon, coef in P.terms():
        cc = int(coef) % p
        if cc:
            f[tuple(mon)] = cc if cc <= p // 2 else cc - p
    return f


def fpow_dict(f, i):
    cur = {(0, 0): 1}
    for _ in range(i):
        nxt = {}
        for e1, c1 in cur.items():
            for e2, c2 in f.items():
                ex = (e1[0] + e2[0], e1[1] + e2[1])
                nxt[ex] = nxt.get(ex, 0) + c1 * c2
        cur = {e: c for e, c in nxt.items() if c}
    return cur


def build_lattice_s3(f, beta, M, X, p):
    """Square triangular Coppersmith lattice for bivariate dense-box f."""
    d0, d1 = beta
    D = [(M + 1) * d0 - 1, (M + 1) * d1 - 1]
    cols = [(i, j) for i in range(D[0] + 1) for j in range(D[1] + 1)]
    idx = {e: k for k, e in enumerate(cols)}
    powers = [fpow_dict(f, i) for i in range(M + 1)]
    rows = []
    for mu in cols:
        i = min(mu[0] // d0, mu[1] // d1)
        if i > M:
            raise RuntimeError("i exceeded M")
        alpha = (mu[0] - i * d0, mu[1] - i * d1)
        rd = {}
        for e, c in powers[i].items():
            ex = (e[0] + alpha[0], e[1] + alpha[1])
            rd[ex] = rd.get(ex, 0) + c * (p ** (M - i))
        rd = {e: c for e, c in rd.items() if c}
        rows.append((mu, rd))
    mat = []
    for mu, rd in rows:
        vec = [0] * len(cols)
        for e, c in rd.items():
            vec[idx[e]] = c * (X ** (e[0] + e[1]))
        mat.append(vec)
    return cols, rows, mat


def decode_poly_from_scaled_row(row, cols, X, p=None):
    vals = []
    for k, e in enumerate(cols):
        Xe = X ** (e[0] + e[1])
        v = int(row[k])
        if v % Xe != 0:
            return None
        vals.append((e, v // Xe))
    return vals


def poly_vals_expr(vals, x, y):
    return sp.expand(sum(c * x ** e[0] * y ** e[1] for e, c in vals))


def eval_vals(vals, xv, yv, p=None):
    s = 0
    for e, c in vals:
        s += c * (xv ** e[0]) * (yv ** e[1])
    if p is not None:
        s %= p
    return s


def run_lattice_instance(name, p, a, b, pts, root, X, M, beta=(2, 2), try_recover=True):
    x1, x2 = sp.symbols("x1 x2")
    P0 = point_for_x(pts[0][0], p, a, b, pts[0][1])
    P1 = point_for_x(pts[1][0], p, a, b, pts[1][1])
    assert P0 is not None and P1 is not None
    R = ec_add(P0, P1, p, a)
    Tval = R[0]
    f = S3_dict_bivariate(Tval, p, a, b, x1, x2)
    if beta not in f:
        raise RuntimeError(f"leading box monomial {beta} not in f")
    cols, rows, mat = build_lattice_s3(f, beta, M, X, p)
    N = len(cols)
    t0 = time.perf_counter()
    RR = Matrix(mat).lll()
    dt = time.perf_counter() - t0
    thr = (p ** M) / math.sqrt(N)
    short = []
    norms = []
    for ri in range(RR.rows):
        row = RR.row(ri)
        norm2 = sum(int(v) * int(v) for v in row)
        norms.append(math.sqrt(norm2))
        if math.sqrt(norm2) < thr:
            vals = decode_poly_from_scaled_row(row, cols, X)
            if vals is not None:
                short.append((norm2, vals))
    # verify every short polynomial vanishes at planted root
    vanish_at_root = []
    for norm2, vals in short:
        vanish_at_root.append(eval_vals(vals, root[0], root[1]) == 0)
    recovered = None
    recovery_note = ""
    if try_recover and len(short) >= 2:
        # Recover integer root from two shortest integer polynomials:
        # resultant in x2 -> univariate in x1 -> ground roots; substitute each
        # x1 candidate, gcd in x2, ground roots; test small pairs against f mod p.
        try:
            h = [vals_to_expr(vals, x1, x2) for _, vals in short[:4]]
            e0, e1 = h[0], h[1]
            res = sp.resultant(e0, e1, x2)
            if res != 0:
                roots_x1 = sp.ground_roots(sp.Poly(res, x1, domain="QQ"))
                for rx in roots_x1:
                    if not rx.is_Integer:
                        continue
                    rxi = int(rx)
                    h0s = sp.Poly(e0.subs(x1, rxi), x2, domain="QQ")
                    h1s = sp.Poly(e1.subs(x1, rxi), x2, domain="QQ")
                    g = sp.gcd(h0s, h1s)
                    if g.degree() <= 0:
                        continue
                    roots_x2 = sp.ground_roots(g)
                    for ry in roots_x2:
                        if ry.is_Integer and abs(rxi) <= X and abs(int(ry)) <= X:
                            ryi = int(ry)
                            ok_short = (eval_vals(short[0][1], rxi, ryi) == 0 and
                                        eval_vals(short[1][1], rxi, ryi) == 0)
                            if ok_short and eval_vals(list(f.items()), rxi, ryi, p) == 0:
                                recovered = (rxi, ryi)
                                recovery_note = "resultant + gcd + ground_roots"
                                break
                    if recovered is not None:
                        break
            else:
                recovery_note = "resultant identically zero (common factor)"
        except Exception as ex:
            recovery_note = f"recovery exception: {type(ex).__name__}: {ex}"
    print(f"--- {name}: p={p} a={a} b={b} T={Tval} root={root} X={X} M={M} ---")
    print(f"  dimension N={N}, LLL time={dt:.3f}s, threshold p^M/sqrt(N)={thr:.4g}")
    print(f"  min reduced norm={min(norms):.4g}, #short<|threshold={len(short)}, "
          f"all_short_vanish_at_root={all(vanish_at_root) if vanish_at_root else None}")
    if short:
        print(f"  shortest polynomial degree={max(sum(e) for e, _ in short[0][1])} "
              f"terms={len(short[0][1])}")
    if try_recover:
        print(f"  recovery: {recovered} ({recovery_note})")
    print()
    return {
        "name": name, "p": p, "M": M, "X": X, "N": N, "time": dt,
        "thr": thr, "minnorm": min(norms), "nshort": len(short),
        "vanish": vanish_at_root, "recovered": recovered,
    }


def vals_to_expr(vals, x, y):
    return sp.expand(sum(c * x ** e[0] * y ** e[1] for e, c in vals))


def analytic_box_bound_table():
    """Asymptotic X-bound exponent for dense box degree d, n vars, M->oo."""
    print("Analytic determinant-bound exponents for square box lattice:")
    print("  X^EX p^Ep < p^M (det condition), asymptotic X < p^{2/(m(m+1)2^{m-1})}")
    print("  m | d=2^(m-1) | vars m | lattice X-exp | needed free-oracle beta=1/(m+1) | gap")
    for m in range(2, 7):
        d = 2 ** (m - 1)
        e = 2.0 / (m * (m + 1) * d)
        need = 1.0 / (m + 1)
        print(f"  {m} | {d:>3d} | {m:>2d} | {e:.6f} | {need:.6f} | {need/e:.1f}x")
    print()
    # Exact finite-M determinant bound exponents and dimensions for m=2,3,4
    print("Finite-M square-box dimensions and determinant X-bound exponents:")
    for m in (2, 3, 4):
        d = 2 ** (m - 1)
        for M in (1, 2, 3):
            # box each dimension (M+1)d; all monomials mu in [0,(M+1)d-1]^m
            # compute averages analytically by enumerating for m=2,3; for m=4
            # use recursion/multinomial approximation? For small (M+1)d=8,16
            # m=4 -> 8^4=4096, 12^4=20736 feasible maybe skip large.
            side = (M + 1) * d
            if side ** m > 70000:
                print(f"  m={m} M={M}: dimension {(side)**m} (too large to enumerate here)")
                continue
            N = side ** m
            # E_p = sum_mu (M - min_j floor(mu_j/d))
            from itertools import product
            Ep = 0
            EX = 0
            for mu in product(range(side), repeat=m):
                i = min(mu[j] // d for j in range(m))
                Ep += (M - i)
                EX += sum(mu)
            # determinant-only bound: X^{EX} p^{Ep} < p^{M*N}
            # X < p^{(M*N-Ep)/EX}
            expX = (M * N - Ep) / EX
            print(f"  m={m} M={M}: dim={N}, Ep/N={Ep/N:.3f}, EX/N={EX/N:.3f}, "
                  f"det-only X<p^{expX:.5f}")
    print()


def main():
    print("Concrete multivariate Coppersmith lattice toy for Semaev S3 box")
    print("(square triangular Howgrave-Graham lattice; LLL via SymPy)")
    print()
    # 1) Large-prime smooth-curve validation instance with very small root
    #    (generic y-coordinates so S3 does not degenerate to a tiny integer
    #    polynomial; this is a curve-equation/Semaev box test, not a claimed
    #    prime-order DLP instance).
    p = 1000000007
    y1, y2 = 123, 456
    a = (y2 * y2 - y1 * y1 - 7) % p
    b = (y1 * y1 - 1 - a) % p
    res1 = run_lattice_instance(
        "large-prime smooth validation", p, a, b,
        pts=[(1, y1), (2, y2)], root=(1, 2), X=4, M=2
    )
    # 2) Prime-order T1009 (p=1009, a=1,b=14,n=1013), points x=1,2
    p2, a2, b2 = 1009, 1, 14
    # find y for x=1,2
    pts2 = [(1, point_for_x(1, p2, a2, b2)[1]),
            (2, point_for_x(2, p2, a2, b2)[1])]
    for M in (2, 3):
        run_lattice_instance(
            f"T1009 prime-order finite-M={M}", p2, a2, b2,
            pts=pts2, root=(1, 2), X=2, M=M, try_recover=False
        )
    analytic_box_bound_table()
    print("Scope: lattice/Semaev box only, no relation collection/LA/full DLP.")
    print("S4 m=3 dense box needs dimension ((M+1)*4)^3 = 512 at M=1 and")
    print("1728 at M=2; not run with SymPy LLL. The determinant bound decays as")
    print("p^{2/(m(m+1)2^{m-1})}, far below needed p^{1/(m+1)}.")
    print("No n^(1/3) or sub-rho algorithm follows.")


if __name__ == "__main__":
    main()
