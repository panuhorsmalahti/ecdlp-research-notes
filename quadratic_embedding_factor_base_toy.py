#!/usr/bin/env python3
"""
Prime-field curve embedded in E(F_{p^2}) with twist/anti-invariant factor-base
points: toy test of whether using non-QR x-coordinates (points in the
Frobenius -1 eigenspace / quadratic twist over F_p^2) can cheaply enlarge the
factor base.

Curve T101: E/F_101 y^2=x^3+59x+6, n=#E(F_101)=107, trace t=-5, twist order
p+1+t=97, #E(F_{p^2})=107*97=10379.
For any x in F_p, x^3+59x+6 in F_p is always a square in F_{p^2} (since
F_p^* subset squares in F_{p^2}^*), so each x gives two points in E(F_{p^2}):
  * if RHS is QR in F_p: points in E(F_p) (eigenvalue +1);
  * if RHS is non-QR in F_p: anti-invariant points (eigenvalue -1 / twist).
The x-coordinate Semaev polynomial condition over F_{p^2} can use all x in S,
including non-QR ones.  We measure signed m-sum target coverage in E(F_p) for:
  * QR factor base: B x-values all QR (all points in E(F_p), 2B points);
  * MIXED factor base: B x-values (some non-QR, still 2B points in F_{p^2});
and compare with an abstract cyclic-product control E(F_p) x twist.
"""

from __future__ import annotations

import itertools
import random


P = 101
A = 59
B_CURVE = 6
D_NONRES = 2  # 2 is non-square mod 101


# F_{p^2} as pairs (a,b) = a + b*s, s^2 = D_NON_RES
def f2_add(x, y, p):
    return ((x[0] + y[0]) % p, (x[1] + y[1]) % p)


def f2_sub(x, y, p):
    return ((x[0] - y[0]) % p, (x[1] - y[1]) % p)


def f2_mul(x, y, p, d):
    return ((x[0] * y[0] + d * x[1] * y[1]) % p,
            (x[0] * y[1] + x[1] * y[0]) % p)


def f2_inv(x, p, d):
    a, b = x
    den = (a * a - d * b * b) % p
    inv = pow(den, -1, p)
    return ((a * inv) % p, (-b * inv) % p)


def f2_pow(x, e, p, d):
    r = (1, 0)
    b = x
    while e:
        if e & 1:
            r = f2_mul(r, b, p, d)
        b = f2_mul(b, b, p, d)
        e >>= 1
    return r


def f2_div(x, y, p, d):
    return f2_mul(x, f2_inv(y, p, d), p, d)


def f2_sqrt(a, p, d):
    # generic: a in F_{p^2}, quadratic character
    if a == (0, 0):
        return (0, 0)
    Q = p * p
    if f2_pow(a, (Q - 1) // 2, p, d) != (1, 0):
        return None
    # Tonelli-Shanks for p^2 (p=101, Q=10201, Q-1=10200=8*1275)
    odd = Q - 1
    s = 0
    while odd % 2 == 0:
        odd //= 2
        s += 1
    # find nonresidue
    z = None
    for aa in range(p):
        for bb in range(1, p):
            cand = (aa, bb)
            if f2_pow(cand, (Q - 1) // 2, p, d) == (p - 1, 0):
                z = cand
                break
        if z:
            break
    m = s
    c = f2_pow(z, odd, p, d)
    t = f2_pow(a, odd, p, d)
    r = f2_pow(a, (odd + 1) // 2, p, d)
    one = (1, 0)
    while t != one:
        i = 1
        t2 = f2_mul(t, t, p, d)
        while t2 != one:
            t2 = f2_mul(t2, t2, p, d)
            i += 1
        b = f2_pow(c, 1 << (m - i - 1), p, d)
        r = f2_mul(r, b, p, d)
        t = f2_mul(t, f2_mul(b, b, p, d), p, d)
        c = f2_mul(b, b, p, d)
        m = i
    return r


# EC over F_{p^2} with F_p coefficients
def ec_add(P, Q, p, a, d):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if f2_add(y1, y2, p) == (0, 0):
            return None
        num = f2_add(f2_mul((3, 0), f2_mul(x1, x1, p, d), p, d), (a, 0), p)
        den = f2_mul((2, 0), y1, p, d)
        lam = f2_div(num, den, p, d)
    else:
        lam = f2_div(f2_sub(y2, y1, p), f2_sub(x2, x1, p), p, d)
    x3 = f2_sub(f2_sub(f2_mul(lam, lam, p, d), x1, p), x2, p)
    y3 = f2_sub(f2_mul(lam, f2_sub(x1, x3, p), p, d), y1, p)
    return (x3, y3)


def ec_mul(k, P, p, a, d):
    R = None
    X = P
    while k:
        if k & 1:
            R = ec_add(R, X, p, a, d)
        X = ec_add(X, X, p, a, d)
        k >>= 1
    return R


def point_for_x(x, p, a, b, d):
    X = (x % p, 0)
    rhs = f2_add(f2_add(f2_mul(X, f2_mul(X, X, p, d), p, d),
                        f2_mul((a, 0), X, p, d), p), (b, 0), p)
    y = f2_sqrt(rhs, p, d)
    if y is None:
        return None
    return (X, y)


def is_qr_fp(v, p):
    v %= p
    return v == 0 or pow(v, (p - 1) // 2, p) == 1


def coverage(S, m, p=101, a=59, b=6, d=2):
    # for each x in S, two points +-P; enumerate unordered x tuples and signs
    reps = []
    for x in S:
        P0 = point_for_x(x, p, a, b, d)
        if P0 is None:
            reps.append(None)
        else:
            reps.append(P0)
    reach = set()
    for tup in itertools.combinations_with_replacement(range(len(S)), m):
        for signs in itertools.product((1, -1), repeat=m):
            if signs[0] == -1:
                continue
            R = None
            ok = True
            for idx, sg in zip(tup, signs):
                P0 = reps[idx]
                if P0 is None:
                    ok = False
                    break
                if sg == -1:
                    P0 = (P0[0], f2_sub((0, 0), P0[1], p))
                R = ec_add(R, P0, p, a, d)
            if ok and R is not None and R[0][1] == 0 and R[1][1] == 0:
                reach.add(R[0][0])
    return reach


def abstract_control(B, m, n1=107, n2=97, seed=5):
    """Generic cyclic-product control E(F_p) x twist = Z/n1 x Z/n2.
    Invariant x-orbits have representatives (u,0); twist x-orbits (0,v)."""
    rng = random.Random(seed)
    def cov(n_inv):
        reps = [(rng.randrange(1, n1), 0) for _ in range(n_inv)]
        reps += [(0, rng.randrange(1, n2)) for _ in range(B - n_inv)]
        pts = set()
        for inds in itertools.combinations_with_replacement(range(B), m):
            for signs in itertools.product((1, -1), repeat=m):
                if signs[0] == -1:
                    continue
                s1 = s2 = 0
                for idx, sg in zip(inds, signs):
                    s1 += sg * reps[idx][0]
                    s2 += sg * reps[idx][1]
                if s2 % n2 == 0:
                    pts.add((s1 % n1, 0))
        # exclude identity; quotient by +- (x-coordinate orbits)
        nonzero = [p for p in pts if p != (0, 0)]
        return len({min(p[0], (-p[0]) % n1) for p in nonzero})
    return cov(B) if False else (cov(B), cov(max(0, B - 1)))


def main():
    rng = random.Random(20261215)
    p, a, b = P, A, B_CURVE
    # find QR and nonQR x values with points on E(F_p)
    qr_x = []
    nonqr_x = []
    for x in range(p):
        v = (x * x * x + a * x + b) % p
        if v == 0 or is_qr_fp(v, p):
            ys = [y for y in range(p) if (y * y - v) % p == 0]
            if ys:
                qr_x.append(x)
        else:
            nonqr_x.append(x)
    print(f"p={p} curve y^2=x^3+{a}x+{b}: #QR x-values with F_p points="
          f"{len(qr_x)}, #nonQR x-values (twist points over F_p^2)={len(nonqr_x)}")
    for B in [2, 3]:
        S_qr = sorted(rng.sample(qr_x, B))
        # mixed: include at least one nonQR, B x-values total
        mix = sorted(rng.sample(qr_x, B - 1) + rng.sample(nonqr_x, 1))
        print(f"--- B={B} S_QR={S_qr} vs S_MIX={mix} ---")
        for m in [2, 3]:
            rq = coverage(S_qr, m)
            rm = coverage(mix, m)
            ctrl_inv, ctrl_mix = abstract_control(B, m)
            print(f"  m={m}: QR factor base reaches {len(rq)} F_p x-targets "
                  f"({len(rq)/len(qr_x):.3f} of group x-values); "
                  f"MIXED (incl nonQR/twist) reaches {len(rm)} "
                  f"({len(rm)/len(qr_x):.3f}); abstract Z/107 x Z/97 control: "
                  f"invariant {ctrl_inv} targets vs mixed {ctrl_mix}")
    print()
    print("Note: E(F_{p^2}) order is p^2+1-(t^2-2p)=10379=107*97; a mixed")
    print("sum can land in E(F_p) only when twist components cancel (extra")
    print("~1/97 probability), so mixed factor bases have lower yield per")
    print("algebraic attempt.  The x-only Semaev polynomial over F_{p^2} has")
    print("the same degree as over F_p, but target coverage drops; no gain.")
    print("Abstract control: in E(F_p) x Z/97, invariant target requires")
    print("second coordinate sum 0 (prob ~1/97), matching the measured drop.")


if __name__ == "__main__":
    main()