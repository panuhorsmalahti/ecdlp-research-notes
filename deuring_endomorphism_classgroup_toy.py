#!/usr/bin/env python3
"""
Deuring / endomorphism-ring / class-group action toy and obstruction test.

For ordinary prime-order toy curves E/F_p with trace t=p+1-n and Frobenius
endomorphism pi (pi^2 - t*pi + p = 0), the order Z[pi] has discriminant
D = t^2 - 4p < 0.  Its primitive binary quadratic form class group Cl(D) has
order h(D)=O(sqrt(|D|) log|D|) (standard class-number upper bound; not
Theta(sqrt|D|) in general).  Deuring theory uses Cl(O) to act on curves with
endomorphism ring O in the ordinary isogeny class, not on the points of a
fixed curve.

Executed checks (T101/T211/T1009 + CM j=0 J0_67):
  1. Compute trace t, D=t^2-4p, fundamental discriminant D_K and conductor f
     (D=f^2 D_K), and count primitive reduced positive-definite binary
     quadratic forms giving h(D) and h(D_K).
  2. Verify h(D), h(D_K) < n and n prime (hence n does not divide h(D)):
     no nontrivial group homomorphism E(F_p)(prime order n) -> Cl(O) exists.
  3. Verify pi acts as identity on random E(F_p) points (x^p=x,y^p=y), so any
     alpha=a+b*pi in End(E) acts on E(F_p) as [a+b]; for generic ordinary
     curves End(E)=Z[pi], i.e. no extra independent 2D action on points.
  4. CM control J0_67 (j=0, p=67=a? b=7,n=79): extra automorphism
     zeta:(x,y)->(omega*x,y), omega^2+omega+1=0 mod p, acts on E(F_p) as
     scalar [lambda] with lambda^2+lambda+1=0 mod n (lambda=55); this is just
     scalar multiplication in the cyclic group (GLV constant factor), not a
     new point-DLP transfer.

Cost/accounting: this is not an ECDLP algorithm; it is a finite obstruction /
transfer test.  Reduced-form enumeration loops over a<=sqrt(|D|/3), b in
[-a,a], so Theta(|D|)=Theta(p) iterations (not O(sqrt(|D|) log p)); toy only.
Random controls: 5 random odd traces near t with same p, compute h and verify
h<n.
"""

from __future__ import annotations

import math
import random

import sympy as sp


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


def ec_mul(k, P, p, a):
    R = None
    A = P
    while k:
        if k & 1:
            R = ec_add(R, A, p, a)
        A = ec_add(A, A, p, a)
        k >>= 1
    return R


def fundamental_and_conductor(D):
    """D<0, D==1 mod4 (order discriminant).  Return (D_K, f) with D=f^2*D_K."""
    m = abs(D)
    fac = sp.factorint(m)
    f = 1
    DK_abs = 1
    for prime, exp in fac.items():
        f *= prime ** (exp // 2)
        DK_abs *= prime ** (exp % 2)
    DK = -DK_abs
    # D_K fundamental? (odd since D==1 mod4 => f odd, D_K==1 mod4)
    return DK, f


def reduced_forms(D, primitive_only=True):
    """Count/list reduced primitive positive-definite forms (a,b,c), b^2-4ac=D."""
    if D >= 0:
        raise ValueError("D must be negative")
    forms = []
    max_a = math.isqrt(abs(D) // 3)
    for a in range(1, max_a + 1):
        for b in range(-a, a + 1):
            if (b * b - D) % (4 * a) != 0:
                continue
            c = (b * b - D) // (4 * a)
            if c < a:
                continue
            if (abs(b) == a or a == c) and b < 0:
                continue
            if primitive_only and math.gcd(math.gcd(a, abs(b)), c) != 1:
                continue
            forms.append((a, b, c))
    return forms


def count_points(p, a, b):
    cnt = 1  # infinity
    for x in range(p):
        rhs = (x * x * x + a * x + b) % p
        if rhs == 0:
            cnt += 1
        elif pow(rhs, (p - 1) // 2, p) == 1:
            cnt += 2
    return cnt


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


def run():
    fixtures = [
        ("T101", 101, 59, 6, 107, (78, 4)),
        ("T211", 211, 166, 158, 227, (155, 121)),
        ("T1009", 1009, 1, 14, 1013, (0, 425)),
    ]
    rng = random.Random(20261215)
    print("Deuring / endomorphism-ring / class-group obstruction toy")
    print("Ordinary prime-order curves E/F_p: D=t^2-4p, Cl(D) vs E(F_p).")
    print()
    for name, p, a, b, n, G in fixtures:
        assert sp.isprime(p) and sp.isprime(n)
        assert count_points(p, a, b) == n
        t = p + 1 - n
        D = t * t - 4 * p
        forms = reduced_forms(D, primitive_only=True)
        h = len(forms)
        DK, f = fundamental_and_conductor(D)
        formsK = reduced_forms(DK, primitive_only=True)
        hK = len(formsK)
        # verify pi = identity on random E(F_p) points; a+b*pi acts as [a+b]
        pi_ok = True
        endom_ok = True
        for _ in range(10):
            k = rng.randrange(1, n)
            P = ec_mul(k, G, p, a)
            # Frobenius coordinates x^p=x, y^p=y
            if pow(P[0], p, p) != P[0] or pow(P[1], p, p) != P[1]:
                pi_ok = False
            u = rng.randrange(1, n)
            v = rng.randrange(0, n)
            # (u + v*pi)(P) = uP + v*pi(P) = (u+v)P on E(F_p)
            lhs = ec_add(ec_mul(u, P, p, a), ec_mul(v, P, p, a), p, a)
            rhs = ec_mul((u + v) % n, P, p, a)
            if lhs != rhs:
                endom_ok = False
        # random trace controls at same p: h(D') < n
        ctrl = []
        for _ in range(5):
            t2 = rng.randrange(-2 * math.isqrt(p), 2 * math.isqrt(p) + 1)
            if t2 % 2 == 0:
                t2 += 1
            D2 = t2 * t2 - 4 * p
            if D2 >= 0:
                continue
            h2 = len(reduced_forms(D2, primitive_only=True))
            ctrl.append((t2, D2, h2, h2 < n))
        print(f"--- {name} p={p} a={a} b={b} n={n} G={G} ---")
        print(f"  trace t={t}, D=t^2-4p={D}, fundamental D_K={DK}, conductor f={f}")
        print(f"  h(D)={h} (reduced forms), h(D_K)={hK}; n prime={sp.isprime(n)}; "
              f"h(D)<n={h < n}, h(D_K)<n={hK < n}, n divides h? {h % n == 0 or hK % n == 0}")
        print(f"  pi=identity on 10 random P in E(F_p): {pi_ok}; "
              f"(a+b*pi)P=[a+b]P: {endom_ok}")
        print(f"  random trace controls (t',D',h(D'),h<n): {ctrl}")
        print(f"  obstruction: group orders n={n} prime and |Cl|<=max(h,hK)={max(h,hK)}<n;")
        print(f"    no nontrivial homomorphism E(F_p) -> Cl(D) (Lagrange/triviality).")
        print()

    # CM j=0 control J0_67: p=67,a=0,b=7,n=79,G=(2,22)
    name, p, a, b, n, G = "J0_67", 67, 0, 7, 79, (2, 22)
    assert count_points(p, a, b) == n and sp.isprime(n)
    t = p + 1 - n
    D = t * t - 4 * p
    DK, f = fundamental_and_conductor(D)
    h = len(reduced_forms(D, primitive_only=True))
    hK = len(reduced_forms(DK, primitive_only=True))
    # zeta automorphism (x,y)->(omega*x,y), omega^2+omega+1=0 mod p
    disc = (-3) % p
    sq = sqrt_mod(disc, p)
    inv2 = pow(2, -1, p)
    omegas = [((-1 + sq) * inv2) % p, ((-1 - sq) * inv2) % p] if sq is not None else []
    omega = next(w for w in omegas if w != 1)
    assert (omega * omega + omega + 1) % p == 0
    # action scalar lambda mod n: roots lambda^2+lambda+1=0 mod n
    sqn = sqrt_mod((-3) % n, n)
    inv2n = pow(2, -1, n)
    lams = [((-1 + sqn) * inv2n) % n, ((-1 - sqn) * inv2n) % n] if sqn is not None else []
    lam = None
    for L in lams:
        Q = (omega * G[0] % p, G[1])
        # verify Q on curve and equals [L]G
        assert (Q[1] * Q[1] - (Q[0] ** 3 + a * Q[0] + b)) % p == 0
        if ec_mul(L, G, p, a) == Q:
            lam = L
            break
    print(f"--- {name} CM j=0 p={p} a={a} b={b} n={n} G={G} ---")
    print(f"  trace t={t}, D={D}, D_K={DK}, conductor f={f}, h(D)={h}, h(D_K)={hK}<n? {hK<n}")
    print(f"  automorphism omega={omega} (omega^2+omega+1=0 mod p), "
          f"scalar lambda={lam} on E(F_p), lambda^2+lambda+1=0 mod n: "
          f"{(lam*lam + lam + 1) % n == 0 if lam is not None else False}")
    print("  CM extra endomorphism acts as scalar [lambda] on cyclic E(F_p);")
    print("  it gives GLV scalar-mult speedup only, not an independent point action.")
    print()
    print("Conclusion: class group Cl(O) lives on the isogeny class of curves,")
    print("not on E(F_p) points; |Cl|=O(sqrt(p)log p)=o(n), so no nontrivial group")
    print("homomorphism E(F_p)->Cl(O). Generic End(E)=Z[pi] acts on E(F_p) as")
    print("[a+b] (already integer scalar multiplication); CM extra automorphisms")
    print("act as known scalars [lambda]. No point-DLP transfer to class group/")
    print("endomorphism lattice; no sub-rho or n^(1/3) algorithm follows.")


if __name__ == "__main__":
    run()
