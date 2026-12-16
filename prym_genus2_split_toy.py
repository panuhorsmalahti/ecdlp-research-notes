#!/usr/bin/env python3
"""
Genus-2 bielliptic split / Prym-to-E transfer obstruction toy.

For prime-order E: y^2=x^3+a x+b over F_p and P1=(x1,y1)=G, the genus-2 cover
    C: Y^2 = (x1+W^2)^3 + a(x1+W^2) + b
has two elliptic quotients:
    E : x_E = x1+W^2, Y
    E': v^2 = u * ( (x1+u)^3 + a(x1+u) + b ),   u=W^2, v=W Y.
Jac(C) is (2,2)-isogenous over F_p to E x E'.  We verify this numerically by
counting #C(F_p), #C(F_{p^2}) and using the genus-2 zeta/point-count formula
to compute #Jac(C), and compare with #E(F_p) * #E'(F_p).

Prym-to-E transfer obstruction:
  E(F_p) has prime order n; E'(F_p) has order n' (potentially smooth).  Since
  gcd(n,n')=1 in the tested fixtures, every group homomorphism E(F_p)->E'(F_p)
  is trivial (image order divides both n and n').  Thus a target Q in E
  cannot be mapped homomorphically to the Prym E' to solve its DLP there,
  even when E' has smooth composite order and easy Pohlig-Hellman DLP.
  Non-homomorphic maps remain unknown/open.

Accounting: point counts C(F_p) O(p), C(F_{p^2}) O(p^2) field ops; E'(F_p)
O(p); no relation collection/LA/per-target solver (obstruction test only).
No sub-rho or n^(1/3) algorithm follows.
"""

from __future__ import annotations

import math
import random
import time

import sympy as sp


def sqrt_mod(a, p):
    a %= p
    if a == 0:
        return 0
    if pow(a, (p - 1) // 2, p) != 1:
        return None
    if p % 4 == 3:
        return pow(a, (p + 1) // 4, p)
    q, s = p - 1, 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m, c, t, r = s, pow(z, q, p), pow(a, q, p), pow(a, (q + 1) // 2, p)
    while t != 1:
        i, tt = 1, t * t % p
        while tt != 1:
            tt = tt * tt % p
            i += 1
        bb = pow(c, 1 << (m - i - 1), p)
        r = r * bb % p
        c = bb * bb % p
        t = t * c % p
        m = i
    return r


def count_C_fp(p, a, b, x1):
    # f(W)=W^6+3x1 W^4+(3x1^2+a)W^2+(x1^3+a x1+b)
    c4 = (3 * x1) % p
    c2 = (3 * x1 * x1 + a) % p
    c0 = (x1 ** 3 + a * x1 + b) % p
    aff = 0
    for W in range(p):
        W2 = W * W % p
        rhs = (W2 * W2 % p * W2 + c4 * W2 * W2 + c2 * W2 + c0) % p
        y = sqrt_mod(rhs, p)
        if y is None:
            continue
        aff += 1 if y == 0 else 2
    return aff, aff + 2  # two rational points at infinity (degree 6 monic square)


def count_C_fp2(p, a, b, x1):
    # find nonresidue d
    d = 2
    while pow(d, (p - 1) // 2, p) != p - 1:
        d += 1
    c4 = (3 * x1) % p
    c2 = (3 * x1 * x1 + a) % p
    c0 = (x1 ** 3 + a * x1 + b) % p

    def add(x, y):
        return ((x[0] + y[0]) % p, (x[1] + y[1]) % p)

    def mul(x, y):
        return ((x[0] * y[0] + d * x[1] * y[1]) % p,
                (x[0] * y[1] + x[1] * y[0]) % p)

    def scal(x, c):
        return (x[0] * c % p, x[1] * c % p)

    def pw(x, e):
        r = (1, 0)
        b = x
        while e:
            if e & 1:
                r = mul(r, b)
            b = mul(b, b)
            e >>= 1
        return r

    Q = p * p
    exp = (Q - 1) // 2
    one = (1, 0)
    zero = (0, 0)
    aff = 0
    for A in range(p):
        for B in range(p):
            W = (A, B)
            W2 = mul(W, W)
            W4 = mul(W2, W2)
            W6 = mul(W4, W2)
            rhs = add(add(add(W6, scal(W4, c4)), scal(W2, c2)), (c0, 0))
            if rhs == zero:
                aff += 1
            elif pw(rhs, exp) == one:
                aff += 2
    return aff, aff + 2  # two rational points at infinity over F_{p^2}


def count_Eprime_fp(p, a, b, x1):
    # E': v^2 = u * ((x1+u)^3 + a(x1+u) + b), affine u in F_p (including 0),
    # plus two points at infinity because quartic leading coeff is 1 square.
    aff = 0
    for u in range(p):
        g = ((x1 + u) ** 3 + a * (x1 + u) + b) % p
        rhs = u * g % p
        v = sqrt_mod(rhs, p)
        if v is None:
            continue
        aff += 1 if v == 0 else 2
    return aff, aff + 2


def main():
    fixtures = [
        ("T101", 101, 59, 6, 107, (78, 4)),
        ("T211", 211, 166, 158, 227, (155, 121)),
    ]
    print("Genus-2 bielliptic split / Prym-to-E transfer obstruction toy")
    print("C: Y^2=(x1+W^2)^3+a(x1+W^2)+b; E': v^2=u*g(x1+u); Jac(C)~E x E'.")
    print()
    for name, p, a, b, n, G in fixtures:
        x1 = G[0]
        t0 = time.perf_counter()
        affC, N1 = count_C_fp(p, a, b, x1)
        tC1 = time.perf_counter() - t0
        t0 = time.perf_counter()
        affE2, nprime = count_Eprime_fp(p, a, b, x1)
        tEp = time.perf_counter() - t0
        t0 = time.perf_counter()
        affC2, N2 = count_C_fp2(p, a, b, x1)
        tC2 = time.perf_counter() - t0
        # genus-2 zeta / Jacobian order from N1,N2
        e1 = p + 1 - N1
        e2_num = e1 * e1 - (p * p + 1 - N2)
        assert e2_num % 2 == 0
        e2 = e2_num // 2
        Jorder = 1 - e1 + e2 - p * e1 + p * p
        prod = n * nprime
        gcdval = math.gcd(n, nprime)
        print(f"--- {name} p={p} a={a} b={b} n={n} x1={x1} ---")
        print(f"  #C(F_p) affine={affC}, total N1={N1} (time {tC1:.3f}s)")
        print(f"  #E'(F_p) affine={affE2}, total n'={nprime}={sp.factorint(nprime)} "
              f"(time {tEp:.3f}s)")
        print(f"  #C(F_p^2) affine={affC2}, total N2={N2} (time {tC2:.3f}s)")
        print(f"  zeta e1={e1}, e2={e2}; #Jac(C)={Jorder}; n*n'={prod}; "
              f"match={Jorder == prod}")
        print(f"  gcd(n,n')={gcdval}; n prime={sp.isprime(n)}; "
              f"E' order smooth factors={sp.factorint(nprime)}")
        print(f"  obstruction: E(F_p) prime order n, n does not divide n' -> any")
        print(f"    homomorphism E(F_p)->E'(F_p) is trivial; target Q cannot map")
        print(f"    homomorphically to Prym E' even though E' DLP is smooth/easy.")
        # random x-coordinate controls: exact zeta counts must still give
        # #Jac(C)=#E*#E'(x1) for every x1 on E.
        rng = random.Random(20261215 + p)
        ctrls = []
        seen_x = {x1}
        while len(ctrls) < 3:
            xr = rng.randrange(p)
            if xr in seen_x:
                continue
            gr = (xr ** 3 + a * xr + b) % p
            if sqrt_mod(gr, p) is None:
                continue
            seen_x.add(xr)
            a1, N1r = count_C_fp(p, a, b, xr)
            a2, npr = count_Eprime_fp(p, a, b, xr)
            _, N2r = count_C_fp2(p, a, b, xr)
            e1r = p + 1 - N1r
            e2r = (e1r * e1r - (p * p + 1 - N2r)) // 2
            Jr = 1 - e1r + e2r - p * e1r + p * p
            ctrls.append((xr, npr, Jr == n * npr, math.gcd(n, npr)))
        print(f"  3 random x1 controls (x1, n', #Jac=n*n', gcd(n,n')): {ctrls}")
        print()
    print("Conclusion: #Jac(C)=#E*#E' verified by exact point counts, consistent")
    print("with the standard (2,2)-isogeny Jac(C)~E x E' over F_p; E and Prym E'")
    print("have coprime orders in fixtures (107 vs 3*37; 227 vs 11*19).")
    print("No homomorphic Prym<->E point-DLP transfer over F_p in these fixtures;")
    print("non-homomorphic maps unknown/open. No sub-rho/n^(1/3); objective unmet.")


if __name__ == "__main__":
    main()
