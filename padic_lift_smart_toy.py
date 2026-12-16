#!/usr/bin/env python3
"""
p-adic lift / formal-group linearization test: anomalous Smart attack vs
non-anomalous prime-order curves (test of a generalized [n]-linearization).

For E: y^2 = x^3 + a x + b over F_p and any lift P~ in E(Z/p^2), the point
[n]P~ reduces to O when n=#E(F_p), hence lies in the formal group E_1.
Let t = -x/y = -X Z / Y (Jacobian) and log_F(t) = t mod p^2 (because t is
divisible by p and t^2 = 0 mod p^2).  Write L_P = log_F(t([n]P~)) = p * B_P
mod p^2.

If Q = k G mod p with arbitrary lifts G~, Q~:
    Q~ = k G~ + R,   R in E_1,
so    [n]Q~ = k[n]G~ + [n]R
and   L_Q = k L_G + n log_F(R)  (mod p^2).
Since log_F(R) is divisible by p:
    B_Q = k B_G + (n/p? no) n * c  (mod p),  c = log_F(R)/p mod p.

* Anomalous n = p: n*c = 0 mod p, so B_Q/B_G = k mod p for *every* lift.
  This is the standard Smart/SSSA attack (polynomial time, special curves).
* Non-anomalous prime n != p (n ~ p): n mod p != 0, so the arbitrary-lift
  error n*c / B_G is nonzero and varies with the lift; the [n]-ratio does
  not recover k.  This is the obstruction to extending the lift trick to
  generic prime-order prime-field curves by replacing p with n.

All fixture arithmetic is exact over Z/p^2 (Jacobian coordinates, no
division).  Anomalous fixtures vs non-anomalous fixtures are compared with
seeded random coordinate lifts; full cost is O(log n) group ops mod p^2.
"""

from __future__ import annotations

import random
import sympy as sp

# Jacobian point (X, Y, Z) with affine x=X/Z^2, y=Y/Z^3; O=(0,1,0).


def jdouble(P, a, M):
    X, Y, Z = P
    if Z % M == 0:
        return (0, 1, 0)
    Y2 = Y * Y % M
    S = 4 * X * Y2 % M
    Z2 = Z * Z % M
    Z4 = Z2 * Z2 % M
    Mv = (3 * X * X + a * Z4) % M
    X3 = (Mv * Mv - 2 * S) % M
    Y3 = (Mv * (S - X3) - 8 * Y2 * Y2) % M
    Z3 = 2 * Y * Z % M
    return (X3, Y3, Z3)


def jadd(P, Q, a, M):
    if P[2] % M == 0:
        return Q
    if Q[2] % M == 0:
        return P
    X1, Y1, Z1 = P
    X2, Y2, Z2 = Q
    Z1s = Z1 * Z1 % M
    Z2s = Z2 * Z2 % M
    U1 = X1 * Z2s % M
    U2 = X2 * Z1s % M
    S1 = Y1 * Z2s % M * Z2 % M
    S2 = Y2 * Z1s % M * Z1 % M
    if U1 == U2 and S1 == S2:
        return jdouble(P, a, M)
    if U1 == U2 and (S1 + S2) % M == 0:
        return (0, 1, 0)
    H = (U2 - U1) % M
    R = (S2 - S1) % M
    H2 = H * H % M
    H3 = H2 * H % M
    X3 = (R * R - H3 - 2 * U1 * H2) % M
    Y3 = (R * (U1 * H2 - X3) - S1 * H3) % M
    Z3 = H * Z1 % M * Z2 % M
    return (X3, Y3, Z3)


def jmul(k, P, a, M):
    R = (0, 1, 0)
    B = P
    while k:
        if k & 1:
            R = jadd(R, B, a, M)
        B = jdouble(B, a, M)
        k >>= 1
    return R


def lift_point(x, y, p, a, b, alpha):
    """Lift (x,y) with x~ = x + p*alpha (alpha mod p), Hensel for y~."""
    M = p * p
    xx = (x + p * alpha) % M
    rhs = (xx * xx % M * xx + a * xx + b) % M
    diff = (rhs - y * y) % M
    if diff % p != 0:
        raise AssertionError("point not on curve mod p")
    beta = (diff // p) * pow((2 * y) % p, -1, p) % p
    yy = (y + p * beta) % M
    if (yy * yy - (xx * xx % M * xx + a * xx + b)) % M != 0:
        raise AssertionError("Hensel lift failed")
    return (xx, yy, 1)


def formal_t(P, p, M):
    """t = -X Z / Y mod p^2 for a point in E_1 (Z divisible p, Y unit)."""
    X, Y, Z = P
    if Z % p != 0:
        raise AssertionError(f"point not in E_1: Z={Z} mod p={Z % p}")
    if Y % p == 0:
        raise AssertionError("Y not invertible for formal parameter")
    return (-X * Z % M) * pow(Y % M, -1, M) % M


def count_points(p, a, b):
    c = 1
    for x in range(p):
        r = (x * x * x + a * x + b) % p
        if r == 0:
            c += 1
        elif pow(r, (p - 1) // 2, p) == 1:
            c += 2
    return c


def run_fixture(name, p, a, b, n_expected, G, k_true):
    M = p * p
    n = count_points(p, a, b)
    assert n == n_expected, (name, n, n_expected)
    assert sp.isprime(n)
    Gp = (G[0], G[1])
    # compute Q = [k_true] G over F_p using affine group law
    def ec_add(P, Q):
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

    def ec_mul(k, P):
        R = None
        A = P
        while k:
            if k & 1:
                R = ec_add(R, A)
            A = ec_add(A, A)
            k >>= 1
        return R

    Q = ec_mul(k_true, Gp)
    assert ec_mul(n, Gp) is None
    anomalous = (n == p)
    print(f"--- {name} p={p} a={a} b={b} n={n} ({'ANOMALOUS n=p' if anomalous else 'non-anomalous n!=p'}) G={Gp} k={k_true} Q={Q} ---")
    rng = random.Random(20261215 + p)
    alphas_G = [1, 2, 3]
    alphas_Q = [3, 1, 2]
    while len(alphas_G) < 5:
        v = rng.randrange(p)
        if v not in alphas_G:
            alphas_G.append(v)
    while len(alphas_Q) < 5:
        v = rng.randrange(p)
        if v not in alphas_Q:
            alphas_Q.append(v)
    # five lift pairs: first three deterministic, last two seeded pseudorandom
    ratios = []
    BGs = []
    for i in range(5):
        Gt = lift_point(Gp[0], Gp[1], p, a, b, alphas_G[i] % p)
        Qt = lift_point(Q[0], Q[1], p, a, b, alphas_Q[i] % p)
        P_G = jmul(n, Gt, a, M)
        P_Q = jmul(n, Qt, a, M)
        tG = formal_t(P_G, p, M)
        tQ = formal_t(P_Q, p, M)
        assert tG % p == 0 and tQ % p == 0
        BG = (tG // p) % p
        BQ = (tQ // p) % p
        BGs.append(BG)
        if BG == 0:
            ratios.append(None)
            continue
        cand = BQ * pow(BG, -1, p) % p
        ratios.append(cand)
    pairs = list(zip([alphas_G[i] % p for i in range(5)],
                     [alphas_Q[i] % p for i in range(5)]))
    print(f"  lift perturbations (alpha_G, alpha_Q) = {pairs}")
    if anomalous:
        print(f"  recovered k ratios = {ratios} (B_G list={BGs}, nonzero={all(b != 0 for b in BGs)})")
        print(f"  exact recovery on all lifts (B_G nonzero): "
              f"{None not in ratios and all(r == k_true % n for r in ratios)}")
    else:
        print(f"  [n]-ratios = {ratios}; true k={k_true % n} "
              f"(B_G list={BGs}, nonzero={all(b != 0 for b in BGs)})")
        print(f"  matches true k: {sum(1 for r in ratios if r == k_true % n)}/5")
        print(f"  distinct ratios among non-None: {len(set(r for r in ratios if r is not None))}")
    print()
    return anomalous, ratios


def main():
    print("p-adic lift / formal-group linearization toy: anomalous vs non-anomalous")
    print("Lift trick: E(Z/p^2), [n]P~ in formal group, t=-XZ/Y, B=(t/p) mod p.")
    print()
    # anomalous fixtures found by random search (#E = p)
    run_fixture("A101", 101, 1, 69, 101, (1, 24), 37)
    run_fixture("A211", 211, 53, 155, 211, (1, 93), 89)
    run_fixture("A1009", 1009, 92, 667, 1009, (2, 394), 333)
    # non-anomalous prime-order fixtures from earlier cycles
    run_fixture("T101", 101, 59, 6, 107, (78, 4), 53)
    run_fixture("T211", 211, 166, 158, 227, (155, 121), 89)
    run_fixture("T1009", 1009, 1, 14, 1013, (0, 425), 333)
    print("Derivation:")
    print("  Q~ = k G~ + R, R in E_1; [n]Q~=k[n]G~+[n]R;")
    print("  L_Q = k L_G + n log_F(R) mod p^2, with log_F(R)=p c:")
    print("  B_Q = k B_G + n c mod p (c depends on arbitrary lifts).")
    print("  Anomalous n=p => n c=0 mod p => exact k when B_G!=0 (Smart;")
    print("    rare B_G=0 gives 0/0 mod p^2 and needs higher precision).")
    print("  Non-anomalous prime n!=p => k+n c/B_G varies with lift; c=0 only")
    print("    for compatible lifts Q~=kG~, and B_G=0 gives undefined ratio.")
    print("  Cost O(log n) group ops mod p^2 per target; only special n=p works.")
    print("  No generic sub-rho/n^(1/3) algorithm; practical objective unmet.")


if __name__ == "__main__":
    main()
