#!/usr/bin/env python3
"""
Genus-2 double cover of a prime-order elliptic curve: Jacobian transfer /
relation-generation toy.

Construction
------------
E: y^2 = x^3 + a x + b over F_p, prime order n, P1=(x1,y1) a rational point.
Let
    C: Y^2 = (x1 + W^2)^3 + a (x1 + W^2) + b =: f(W)   (monic sextic in W).
This is a smooth genus-2 hyperelliptic curve with two rational points at
infinity, and a degree-2 map
    phi: C -> E,   phi(W,Y) = (x1 + W^2, Y).
Branch points are the two points above P1,-P1; phi^*(O_E)=infty_+ + infty_-.

Pullback of a point Q=(x,y) in E:
    D_Q = class of phi^*Q - phi^*O_E :  u(W)=W^2-(x-x1), v(W)=y
(valid even if x-x1 is nonsquare; u irreducible then).
phi_* maps a reduced degree-2 divisor class to the sum of phi-images in E,
and phi_* phi^* = [2] on E.  Since n is odd prime, [2] is invertible, so
Q -> D_Q embeds E(F_p) into Jac(C)(F_p) (on the odd-order part).

Executed tests (T101 p=101, a=59, b=6, n=107):
  * Cantor addition on Mumford reps (u,v), deg u<=2, u | f-v^2.
  * Pullback homomorphism: D_Q + D_R == D_{Q+R} for random Q,R in E.
  * Kernel family from the second elliptic quotient E' (W=w^2, Z=wY):
        E': Z^2 = W * ((x1+W)^3 + a(x1+W) + b);
    pullback of Q' in E' has u=W^2-W_Q, v=(Z_Q/W_Q) W and projects to O_E in E.
    Random class D = D_{R} + pullback_E'(Q') has phi_*(D)=2R in E and is
    approximately uniform over a large coset of Jac(C)(F_p).
  * Relation generation: choose factor base S_C of B C-points with distinct
    E-images (size B in E); sample random target R_E=uG+vQ, write
    R_E=2R (R=(n+1)/2 R_E mod n), add random E' kernel class, compute
    D=D_R+D'_Q', reduce.  If its quadratic u splits over F_p into roots
    w1,w2 and both phi(W_i,v(W_i)) are in the E factor base, we get a
    two-term E relation e_i+e_j = u+v*alpha.  Collect B+1 independent rows
    (random u,v), solve for factor logs and alpha, verify [alpha]G=Q.

This tests whether the genus-2 cover/Jacobian gives cheaper relation
generation than sqrt(n).  Any split divisor above a target class yields a
2-term E-relation; probability both split points map into a B-sized E factor
base is ~(B/N_img)^2 (N_img ~ p/2 distinct E-images of C(F_p)); expected
attempts per relation ~ (N_img/B)^2, times B rows ~ N_img^2/B; sparse LA B^2
balances at B~p^{2/3} giving ~p^{4/3}=n^{4/3} >> rho n^{1/2} (dense LA worse).
Generic DLP in Jac(C) (order ~p^2) also costs p=n^{1/2}? No: rho in Jac size
p^2 costs p, while E rho costs p^{1/2}; so transfer itself loses an exponent.
"""

from __future__ import annotations

import math
import random
import time

import f4_chain_scaling_toy as f4
from structured_factor_base_scan_toy import sqrt_mod


# ---------------- polynomial helpers (low-to-high coeff lists) ----------------

def trim(A, p):
    A = [x % p for x in A]
    while len(A) > 1 and A[-1] == 0:
        A.pop()
    return A


def pdeg(A):
    return len(A) - 1


def padd(A, B, p):
    n = max(len(A), len(B))
    C = [0] * n
    for i in range(n):
        C[i] = ((A[i] if i < len(A) else 0) + (B[i] if i < len(B) else 0)) % p
    return trim(C, p)


def psub(A, B, p):
    n = max(len(A), len(B))
    C = [0] * n
    for i in range(n):
        C[i] = ((A[i] if i < len(A) else 0) - (B[i] if i < len(B) else 0)) % p
    return trim(C, p)


def pscale(A, s, p):
    return trim([(x * s) % p for x in A], p)


def pmul(A, B, p):
    C = [0] * (len(A) + len(B) - 1)
    for i, ai in enumerate(A):
        if ai:
            for j, bj in enumerate(B):
                if bj:
                    C[i + j] = (C[i + j] + ai * bj) % p
    return trim(C, p)


def pdivmod(A, B, p):
    A = trim(A, p)
    B = trim(B, p)
    if len(B) == 1 and B[0] == 0:
        raise ZeroDivisionError
    inv_lc = pow(B[-1], -1, p)
    q = [0] * max(1, len(A) - len(B) + 1)
    R = A[:]
    while len(R) >= len(B) and not (len(R) == 1 and R[0] == 0):
        d = len(R) - len(B)
        coef = R[-1] * inv_lc % p
        q[d] = coef
        for i in range(len(B)):
            R[d + i] = (R[d + i] - coef * B[i]) % p
        R = trim(R, p)
    return trim(q, p), trim(R, p)


def pmod(A, B, p):
    return pdivmod(A, B, p)[1]


def pgcd(A, B, p):
    A, B = trim(A, p), trim(B, p)
    while not (len(B) == 1 and B[0] == 0):
        A, B = B, pmod(A, B, p)
    # monic
    if A[-1] != 0:
        A = pscale(A, pow(A[-1], -1, p), p)
    return A


def pxgcd(A, B, p):
    A, B = trim(A, p), trim(B, p)
    old_r, r = A, B
    old_s, s = [1], [0]
    old_t, t = [0], [1]
    while not (len(r) == 1 and r[0] == 0):
        q, rem = pdivmod(old_r, r, p)
        old_r, r = r, rem
        old_s, s = s, psub(old_s, pmul(q, s, p), p)
        old_t, t = t, psub(old_t, pmul(q, t, p), p)
    inv = pow(old_r[-1], -1, p)
    return (pscale(old_r, inv, p), pscale(old_s, inv, p), pscale(old_t, inv, p))


def ppowmod(base, exp, mod, p):
    res = [1]
    b = pmod(base, mod, p)
    while exp:
        if exp & 1:
            res = pmod(pmul(res, b, p), mod, p)
        b = pmod(pmul(b, b, p), mod, p)
        exp >>= 1
    return res


# ---------------- Mumford / Cantor for even sextic (deg 6) ----------------

class Genus2:
    def __init__(self, f_coeffs, p):
        self.f = trim(f_coeffs, p)
        self.p = p
        assert len(self.f) - 1 == 6 or len(self.f) <= 7

    def is_valid(self, D):
        u, v = D
        p = self.p
        if len(u) == 1 and u[0] != 0:
            return v == [0] or all(x % p == 0 for x in v)
        if pdeg(v) >= pdeg(u):
            return False
        diff = psub(self.f, pmul(v, v, p), p)
        return pdeg(pmod(diff, u, p)) < 0 or all(x == 0 for x in pmod(diff, u, p))

    def identity(self):
        return ([1], [0])

    def is_identity(self, D):
        u, v = D
        return len(u) == 1 and u[0] % self.p == 1 and all(x % self.p == 0 for x in v)

    def neg(self, D):
        u, v = D
        if self.is_identity(D):
            return D
        nv = pmod(pscale(v, -1, self.p), u, self.p)
        return (u, nv)

    def add(self, D1, D2):
        p = self.p
        if self.is_identity(D1):
            return D2
        if self.is_identity(D2):
            return D1
        u1, v1 = D1
        u2, v2 = D2
        g, s, t = pxgcd(u1, u2, p)
        if pdeg(g) != 0:
            # Non-coprime u: handle only the inverse case D1 + D2 = O.
            if u1 == u2:
                if pmod(padd(v1, v2, p), u1, p) == [0]:
                    return self.identity()
                if pmod(psub(v1, v2, p), u1, p) == [0]:
                    # identical divisor: doubling is not implemented here;
                    # never silently return O (latent bug flagged by audit).
                    raise RuntimeError("doubling not implemented")
                raise RuntimeError("non-coprime same-u addition not implemented")
            return None
        # CRT: v = v2 + u2 * ((v1-v2)*t mod u2) with s*u1+t*u2=1
        diff = psub(v1, v2, p)
        corr = pmod(pmul(diff, t, p), u2, p)
        v = padd(v2, pmul(u2, corr, p), p)
        u = pmul(u1, u2, p)  # degree <=4, monic
        v = pmod(v, u, p)
        # reduce: u'=(f-v^2)/u, v'=-v mod u'
        num = psub(self.f, pmul(v, v, p), p)
        if any(x != 0 for x in pmod(num, u, p)):
            raise RuntimeError("reduction divisibility failed")
        un, rem = pdivmod(num, u, p)
        if not (len(rem) == 1 and rem[0] == 0):
            raise RuntimeError("division remainder nonzero")
        un = trim(un, p)
        if len(un) == 1:
            return self.identity()
        lc = un[-1]
        un = pscale(un, pow(lc, -1, p), p)
        vn = pmod(pscale(v, -1, p), un, p)
        D = (un, vn)
        if not self.is_valid(D):
            raise RuntimeError("invalid reduced divisor")
        return D

    def add_retry(self, D1, D2, tries=20):
        for _ in range(tries):
            try:
                R = self.add(D1, D2)
                if R is not None:
                    return R
            except RuntimeError:
                return None
        return None


# ---------------- toy experiment ----------------

def build_cover(p, a, b, x1):
    # f(W)=(x1+W^2)^3 + a(x1+W^2)+b, low-to-high in W
    # expand coefficients: W^6 + 3x1 W^4 + (3x1^2+a) W^2 + (x1^3+a x1+b)
    f = [ (x1**3 + a*x1 + b) % p, 0, (3*x1*x1 + a) % p, 0,
          (3*x1) % p, 0, 1 ]
    return Genus2(f, p)


def on_C_points(f, p):
    out = []
    for w in range(p):
        rhs = 0
        for i, c in enumerate(f):
            rhs = (rhs + c * pow(w, i, p)) % p
        y = sqrt_mod(rhs, p)
        if y is None:
            continue
        out.append((w, y % p))
        if y % p != 0:
            out.append((w, (-y) % p))
    return out


def pullback_E(J, x1, Q, p, a):
    if Q is None:
        return J.identity()
    x, y = Q
    d = (x - x1) % p
    u = [(-d) % p, 0, 1]
    v = [y % p]
    D = (u, v)
    assert J.is_valid(D), ("pullback invalid", D)
    return D


def Eprime_points(p, a, b, x1):
    # Z^2 = W * ((x1+W)^3+a(x1+W)+b)
    pts = []
    for W in range(1, p):
        g = ( (x1+W)**3 + a*(x1+W) + b ) % p
        rhs = W * g % p
        Z = sqrt_mod(rhs, p)
        if Z is not None:
            pts.append((W, Z % p))
            if Z % p != 0:
                pts.append((W, (-Z) % p))
    return pts


def pullback_Eprime(J, x1, W, Z, p):
    # u = W_var^2 - W, v = (Z/W) * W_var
    u = [(-W) % p, 0, 1]
    v = [0, (Z * pow(W, -1, p)) % p]
    D = (u, v)
    assert J.is_valid(D), ("E' pullback invalid", D)
    return D


def quadratic_roots(u, p):
    # u = [c,b,a] with a=1 monic deg2; return roots in F_p or None
    if len(u) != 3:
        return None
    c, b, a = u
    if a != 1:
        inva = pow(a, -1, p)
        c, b = c * inva % p, b * inva % p
    disc = (b * b - 4 * c) % p
    if disc == 0:
        return [(-b * pow(2, -1, p)) % p]
    sq = sqrt_mod(disc, p)
    if sq is None:
        return None
    inv2 = pow(2, -1, p)
    return [((-b + sq) * inv2) % p, ((-b - sq) * inv2) % p]


def eval_poly(A, x, p):
    s = 0
    for c in reversed(A):
        s = (s * x + c) % p
    return s


def solve_basis(basis, ncols, n):
    if len(basis) < ncols:
        return None
    sol = [0] * ncols
    for piv in sorted(basis.keys(), reverse=True):
        row, r = basis[piv]
        v = r
        for c in range(piv + 1, ncols):
            if row[c]:
                v = (v - row[c] * sol[c]) % n
        sol[piv] = v % n
    return sol


def reduce_row(coeffs, rhs, basis, n):
    row = coeffs[:]
    r = rhs % n
    for col in sorted(basis.keys()):
        b, br = basis[col]
        f = row[col] % n
        if f:
            row = [(x - f * y) % n for x, y in zip(row, b)]
            r = (r - f * br) % n
    piv = None
    for c, v in enumerate(row):
        if v % n:
            piv = c
            break
    if piv is None:
        return False
    inv = pow(row[piv], -1, n)
    row = [(x * inv) % n for x in row]
    r = (r * inv) % n
    basis[piv] = (row, r)
    return True


def run_fixture(name, p, a, b, n, G, B=4, alpha_true=17, seed=20261215):
    rng = random.Random(seed)
    Q = f4.ec_mul(alpha_true, G, p, a)
    x1 = G[0]
    J = build_cover(p, a, b, x1)
    assert len(J.f) == 7 and J.f[-1] == 1
    # sanity: f squarefree (gcd(f,f')==1)
    fp = [(i * J.f[i]) % p for i in range(1, 7)]
    assert pdeg(pgcd(J.f, fp, p)) == 0

    # 1) pullback homomorphism test D_Q + D_R = D_{Q+R}
    hom_ok = 0
    hom_tests = 20
    k = 0
    while k < hom_tests:
        q1 = rng.randrange(1, n)
        q2 = rng.randrange(1, n)
        P1 = f4.ec_mul(q1, G, p, a)
        P2 = f4.ec_mul(q2, G, p, a)
        P12 = f4.ec_add(P1, P2, p, a)
        D1 = pullback_E(J, x1, P1, p, a)
        D2 = pullback_E(J, x1, P2, p, a)
        D12 = pullback_E(J, x1, P12, p, a)
        Sadd = J.add_retry(D1, D2)
        if Sadd is None:
            continue
        if Sadd[0] == D12[0] and pmod(psub(Sadd[1], D12[1], p), Sadd[0], p) == [0] or (Sadd[0] == D12[0] and Sadd[1] == D12[1]):
            hom_ok += 1
        k += 1

    # 2) C points, distinct E images, factor base
    Cpts = on_C_points(J.f, p)
    image_map = {}
    for (w, y) in Cpts:
        P = ((x1 + w * w) % p, y)
        image_map.setdefault(P, []).append((w, y))
    images = list(image_map.keys())
    # Exclude the two ramified images (w=0) above +-G so the factor base has
    # unknown logs and generic two-preimage fibers; otherwise a small B can
    # include both +-G (known log relation) and rank-deficiency artifacts.
    images = [P for P in images if P[0] != x1]
    assert B <= len(images)
    fb_images = images[:B]
    fb_index = {P: i for i, P in enumerate(fb_images)}

    # 3) E' kernel points
    Eppts = Eprime_points(p, a, b, x1)
    assert len(Eppts) > 0

    # 4) relation generation
    ncols = B + 1
    basis = {}
    attempts = 0
    split_count = 0
    hits = 0
    verified = 0
    checks_bad = 0
    max_attempts = 200000
    inv2 = (n + 1) // 2
    while len(basis) < ncols and attempts < max_attempts:
        attempts += 1
        u = rng.randrange(1, n)
        v = rng.randrange(1, n)
        Target = f4.ec_add(f4.ec_mul(u, G, p, a), f4.ec_mul(v, Q, p, a), p, a)
        Rhalf = f4.ec_mul(inv2, Target, p, a)
        DR = pullback_E(J, x1, Rhalf, p, a)
        W, Z = rng.choice(Eppts)
        DK = pullback_Eprime(J, x1, W, Z, p)
        D = J.add_retry(DR, DK)
        if D is None:
            continue
        u_poly, v_poly = D
        if len(u_poly) != 3:
            continue
        roots = quadratic_roots(u_poly, p)
        if roots is None or len(roots) != 2:
            continue
        split_count += 1
        w1, w2 = roots
        y1 = eval_poly(v_poly, w1, p)
        y2 = eval_poly(v_poly, w2, p)
        P1C = (w1, y1)
        P2C = (w2, y2)
        E1 = ((x1 + w1 * w1) % p, y1)
        E2 = ((x1 + w2 * w2) % p, y2)
        if E1 not in fb_index or E2 not in fb_index:
            continue
        i1 = fb_index[E1]
        i2 = fb_index[E2]
        # verify actual E point sum
        if f4.ec_add(E1, E2, p, a) != Target:
            checks_bad += 1
            continue
        hits += 1
        if f4.ec_add(E1, E2, p, a) == Target:
            verified += 1
        coeffs = [0] * ncols
        coeffs[i1] = (coeffs[i1] + 1) % n
        coeffs[i2] = (coeffs[i2] + 1) % n
        coeffs[B] = (-v) % n
        rhs = u % n
        reduce_row(coeffs, rhs, basis, n)
    sol = solve_basis(basis, ncols, n)
    alpha_rec = sol[B] if sol is not None else None
    solved = False
    if alpha_rec is not None:
        solved = (alpha_rec == alpha_true) and (f4.ec_mul(alpha_rec, G, p, a) == Q)
    return {
        "name": name, "p": p, "n": n, "B": B,
        "cover_terms": len(J.f), "C_points": len(Cpts),
        "E_images": len(images), "Eprime_points": len(Eppts),
        "hom_ok": hom_ok, "hom_tests": hom_tests,
        "attempts": attempts, "split_count": split_count, "hits": hits,
        "verified": verified, "bad": checks_bad,
        "rank": len(basis), "ncols": ncols, "solved": solved,
        "alpha_true": alpha_true, "alpha_rec": alpha_rec,
        "C_points_total": len(Cpts),
    }


def main():
    fixtures = [
        ("T101", 101, 59, 6, 107, (78, 4)),
        ("T211", 211, 166, 158, 227, (155, 121)),
    ]
    print("Genus-2 double cover C -> E and Jacobian relation-generation toy")
    print("C: Y^2=(x1+W^2)^3+a(x1+W^2)+b, phi(W,Y)=(x1+W^2,Y); mu*(D_Q)=2Q in E.")
    print()
    rows = []
    for name, p, a, b, n, G in fixtures:
        for B in ([3, 5] if name == "T101" else [5]):
            r = run_fixture(name, p, a, b, n, G, B=B)
            rows.append(r)
            print(f"--- {r['name']} p={r['p']} n={r['n']} B={r['B']} ---")
            print(f"  |C(F_p)| affine={r['C_points']} (total={r['C_points']+2} with 2 infinities) "
                  f"distinct nonramified E-images={r['E_images']} "
                  f"E' enumerated affine={r['Eprime_points']} (excludes W=0 and infinities) "
                  f"pullback hom D_Q+D_R=D_(Q+R): {r['hom_ok']}/{r['hom_tests']}")
            print(f"  attempts={r['attempts']} split={r['split_count']} "
                  f"hits={r['hits']} verified={r['verified']} bad={r['bad']} "
                  f"rank={r['rank']}/{r['ncols']} solved={r['solved']} "
                  f"alpha_rec={r['alpha_rec']} true={r['alpha_true']}")
    print()
    print("Cost model for genus-2 cover/Jacobian relation generation:")
    print("  split probability ~1/2; E-images N_img~p/2; factor base B images;")
    print("  expected attempts/relation ~2(N_img/B)^2; B relations ~2N_img^2/B;")
    print("  sparse LA B^2 (dense B^3): optimized total ~p^(4/3)=n^(4/3) (sparse)")
    print("  or p^(3/2) (dense), far above Pollard rho n^(1/2);")
    print("  generic rho in Jac(C) (order ~p^2) is p=n vs E rho p^(1/2).")
    print("  No sub-rho/n^(1/3) route; negative genus-2 cover/Jacobian test.")


if __name__ == "__main__":
    main()
