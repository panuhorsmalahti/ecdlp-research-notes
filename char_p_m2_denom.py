#!/usr/bin/env python3
"""
Exact tiny tests for the reduced denominator / pole structure of
h_n(z2) = [z1^n] 1 / S_T^*(z1,z2), m=2, over F_p.

Tests the proved classification (p = 5,7,11,13; all a,b,T; n=p-2,2p-2):
  c0(z2) = (1-T z2)^2,
  h_n = u_n / c0^(n+1),
  u_n = -c1 u_{n-1} - c0 c2 u_{n-2}, u_0=1, u_1=-c1.

Classification used for prediction:
  T=0, f(0)=b != 0:       polynomial, deg h_n = 2n, den degree 0.
  T=0, b=0, a != 0:       polynomial, h_n=(n+1)a^n z2^n, deg n (n+1 != 0).
  T=0, a=b=0:             h_n = 0 for n>=1.
  T!=0, f(T)!=0:          reduced denominator (1-T z2)^(2(n+1)), degree 2(n+1).
  T!=0, f(T)=0, f'(T)!=0: reduced denominator (T z2-1)^(n+2), degree n+2.
  T!=0, f(T)=f'(T)=0:     h_n=(n+1)T^n/(1-T z2)^2, den degree 2 (singular curve).
where f(T)=T^3+aT+b, f'(T)=3T^2+a.

Also checks the exact closed form u_n = (-1)^n(n+1)(A B)^n when f(T)=0,
A=T+(2T^2+a)z2, B=T z2-1; and the point-evaluation lemma
u_n(1/T) = (4 f(T)/T^2)^n for T != 0.
No existing files modified. Runtime ~5 s. No DLP/O(n^(1/3)) claim.
"""
from __future__ import annotations
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

from char_p_m2_toy import (
    sstar_terms, utrim, umul, uadd, uscale, upow, ugcd, udivmod,
)

START = time.perf_counter()


def coeffs(p, a, b, T):
    S = sstar_terms(p, a, b, T)
    c = [[0] * 3 for _ in range(3)]
    for (i, j), v in S.items():
        c[i][j] = v
    return [utrim(row, p) for row in c]


def un_poly(p, a, b, T, n, c0, c1, c2):
    c0c2 = umul(c0, c2, p)
    um1, u0 = [0], [1]
    for _ in range(1, n + 1):
        un = uscale(uadd(umul(c1, u0, p), umul(c0c2, um1, p), p), -1, p)
        um1, u0 = u0, un
    return u0


def reduced_h(p, a, b, T, n):
    c0, c1, c2 = coeffs(p, a, b, T)
    un = un_poly(p, a, b, T, n, c0, c1, c2)
    den = upow(c0, n + 1, p)
    g = ugcd(un, den, p)
    nr, _ = udivmod(un, g, p)
    dr, _ = udivmod(den, g, p)
    return c0, c1, c2, un, nr, dr


def upoly_eval(poly, x, p):
    v = 0
    for c in reversed(poly):
        v = (v * x + c) % p
    return v


def predict(p, a, b, T, n):
    """Return (category, predicted reduced denominator degree)."""
    f = (T * T * T + a * T + b) % p
    if T == 0:
        if f != 0:  # b != 0
            return "T=0,f!=0 (poly deg 2n)", 0
        if a == 0:
            return "T=0,a=b=0 (h_n=0 for n>0)", 0
        return "T=0,b=0 simple 2tor (poly deg n)", 0
    fp = (3 * T * T + a) % p
    if f != 0:
        return "T!=0,f(T)!=0 (den 2(n+1))", 2 * (n + 1)
    if fp != 0:
        return "T!=0,f=0,f'!=0 simple 2tor (den n+2)", n + 2
    return "T!=0,f=f'=0 double root singular (den 2)", 2


def main():
    print("m=2 h_n reduced denominator / pole classification checks (exact mod p)")
    print("h_n(z2)=[z1^n]1/S_T^*(z1,z2); a,b,T in F_p; n in {p-2, 2p-2}\n")

    print("1. Exhaustive classification check for p=5,7,11,13 (all a,b,T)")
    total_bad = 0
    for p in (5, 7, 11, 13):
        cats = {}
        bad = 0
        closed_bad = 0
        closed_n = 0
        eval_bad = 0
        eval_n = 0
        ns = (p - 2, 2 * p - 2)
        for a in range(p):
            for b in range(p):
                for T in range(p):
                    f = (T * T * T + a * T + b) % p
                    fp = (3 * T * T + a) % p
                    for n in ns:
                        cat, pred = predict(p, a, b, T, n)
                        c0, c1, c2, un, nr, dr = reduced_h(p, a, b, T, n)
                        cats[cat] = cats.get(cat, 0) + 1
                        if len(dr) - 1 != pred:
                            bad += 1
                            if bad <= 5:
                                print(f"  MISMATCH p={p} a={a} b={b} T={T} n={n}: "
                                      f"pred={pred} got={len(dr)-1} cat={cat}")

                        # Closed form u_n = (-1)^n(n+1)(A B)^n when f(T)=0.
                        if f == 0 and (n + 1) % p != 0:
                            closed_n += 1
                            A = utrim([T % p, (2 * T * T + a) % p], p)
                            B = utrim([(-1) % p, T % p], p)
                            AB = umul(A, B, p)
                            form = uscale(upow(AB, n, p),
                                          (((-1) ** n) * (n + 1)) % p, p)
                            if utrim(form, p) != utrim(un, p):
                                closed_bad += 1

                        # Point lemma u_n(1/T) = (4 f(T)/T^2)^n for T != 0.
                        if T != 0:
                            eval_n += 1
                            invT = pow(T, p - 2, p)
                            lhs = upoly_eval(un, invT, p)
                            base = (4 * f * invT * invT) % p
                            rhs = pow(base, n, p)
                            if lhs != rhs:
                                eval_bad += 1

        total_bad += bad
        print(f"  p={p:2d}: cases={2 * p ** 3}, mismatches={bad}, "
              f"closed_form_checked={closed_n} bad={closed_bad}, "
              f"point_lemma_checked={eval_n} bad={eval_bad}")
        for k in sorted(cats):
            print(f"       {k}: {cats[k]}")
    print(f"  TOTAL denominator-classification mismatches: {total_bad}\n")

    print("2. Reduced (deg num, deg den) table for a=b=1, T=1 (prior toy rows)")
    for p in (5, 7, 11, 13):
        vals = []
        for n in (p - 2, 2 * p - 2):
            c0, c1, c2, un, nr, dr = reduced_h(p, 1, 1, 1, n)
            vals.append((n, len(nr) - 1, len(dr) - 1))
        print(f"  p={p:2d}: " + "  ".join(
            f"n={n}: deg(num,den)=({dn},{dd})" for n, dn, dd in vals))

    print("\n3. Special T / special-curve rows (p=5,7,11,13; n=p-2,2p-2)")
    def row(p, a, b, T, label):
        out = []
        for n in (p - 2, 2 * p - 2):
            c0, c1, c2, un, nr, dr = reduced_h(p, a, b, T, n)
            out.append(f"n={n}:({len(nr)-1},{len(dr)-1})")
        print(f"  {label:38s} p={p:2d} a={a} b={b} T={T}: " + " ".join(out))

    for p in (5, 7, 11, 13):
        row(p, 1, 1, 0, "T=0, b!=0 (poly deg 2n)")
    print()
    for p in (5, 7, 11, 13):
        row(p, 1, 0, 0, "T=0, b=0, a!=0 (poly deg n)")
    print()
    row(13, 0, 0, 0, "T=0, a=b=0 (h_n=0, zero)")
    print()
    row(13, 0, 1, 4, "T!=0 simple 2-torsion")
    row(13, 1, 3, 2, "T!=0 double root (singular curve)")
    row(5, 3, 1, 1, "simple 2tor, A constant, den n+2")

    print("\n4. Grid-pole nondegeneracy / collision checks (theory, not h_n)")
    # (i) S^*(1/a,z2) identically zero: single point at (a,b,T)=(2,2,2) mod 7.
    p, a, b, T = 7, 2, 2, 2
    S = sstar_terms(p, a, b, T)
    inva = pow(a, p - 2, p)
    z2coeff = [0, 0, 0]
    for (i, j), c in S.items():
        z2coeff[j] = (z2coeff[j] + c * pow(inva, i, p)) % p
    print(f"  p=7,a=b=T=2: S^*(1/2,z2) coeffs = {z2coeff} "
          "(identically zero -> grid/curve collision)")
    # (ii) Grid factor vanishes at z2=1/T for one special a in A^*.
    p, a, b, T = 13, 1, 1, 1
    c0, c1, c2 = coeffs(p, a, b, T)
    invT = pow(T, p - 2, p)
    c1T = upoly_eval(c1, invT, p)
    c2T = upoly_eval(c2, invT, p)
    acol = (-c2T * pow(c1T, p - 2, p)) % p if c1T else None
    S = sstar_terms(p, a, b, T)
    inva = pow(acol, p - 2, p)
    val = sum(c * pow(inva, i, p) * pow(invT, j, p)
              for (i, j), c in S.items()) % p
    print(f"  p=13,a=b=T=1: c1(1/T)={c1T}, c2(1/T)={c2T}, "
          f"special colliding a=-c2/c1={acol}, S^*(1/a,1/T)={val}")
    print("  a=0 is not a grid pole: W_A(z)=1+sum_{a in A^*}1/(1-az); "
          "its '1' term contributes exactly h_n(z2).")

    print(f"\nTotal runtime: {time.perf_counter() - START:.2f} s")
    print("No existing files modified; no O(n^(1/3)) or DLP claim.")


if __name__ == "__main__":
    main()
