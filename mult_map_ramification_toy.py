#!/usr/bin/env python3
"""
mult_map_ramification_toy.py

Exact deterministic toys for Idea 19:
  ramification, critical values, monodromy, and low-degree resolvents
  of the multiplication-by-k Lattes map  x([k]P) = phi_k(x(P))
  on short Weierstrass curves E: y^2 = x^3 + a x + b over F_p.

No ECDLP claim is made.  Everything here is small-curve (p <= 43, k <= 7)
exact computation over F_p (and F_{p^2} for formula verification), with
sympy used only for univariate factorization over F_p.

Run:  python mult_map_ramification_toy.py
"""

import sys
import time
import math
import random

import sympy as sp
from sympy import Poly, factor_list, isprime, factorint

T0 = time.perf_counter()
x_sym = sp.symbols('x')
SEED = 20261216


def log(*args):
    print(*args, flush=True)


def section(title):
    log("\n" + "=" * 78)
    log(title)
    log("=" * 78)


# ---------------------------------------------------------------------------
# Univariate polynomials mod p, represented low-degree-first lists [c0,c1,...]
# ---------------------------------------------------------------------------

def trim(A):
    A = list(A)
    while len(A) > 1 and A[-1] == 0:
        A.pop()
    return A


def padd(A, B, p):
    n = max(len(A), len(B))
    C = [0] * n
    for i in range(n):
        C[i] = ((A[i] if i < len(A) else 0) + (B[i] if i < len(B) else 0)) % p
    return trim(C)


def pneg(A, p):
    return trim([(-c) % p for c in A])


def psub(A, B, p):
    return padd(A, pneg(B, p), p)


def pmul(A, B, p):
    C = [0] * (len(A) + len(B) - 1)
    for i, a in enumerate(A):
        if a:
            for j, b in enumerate(B):
                if b:
                    C[i + j] = (C[i + j] + a * b) % p
    return trim(C)


def pscale(A, c, p):
    c %= p
    return trim([(c * a) % p for a in A])


def pdivmod(A, B, p):
    A = trim(A)
    B = trim(B)
    assert B != [0], "polynomial division by zero"
    inv = pow(B[-1], p - 2, p)
    q = [0] * max(1, len(A) - len(B) + 1)
    while len(A) >= len(B) and not (len(A) == 1 and A[0] == 0):
        d = len(A) - len(B)
        coef = A[-1] * inv % p
        q[d] = coef
        for i in range(len(B)):
            A[i + d] = (A[i + d] - coef * B[i]) % p
        A = trim(A)
    return trim(q), trim(A)


def pmod(A, B, p):
    return pdivmod(A, B, p)[1]


def pmonic(A, p):
    A = trim(A)
    if A == [0]:
        return A
    inv = pow(A[-1], p - 2, p)
    return pscale(A, inv, p)


def pgcd(A, B, p):
    A = trim(A)
    B = trim(B)
    while B != [0]:
        A, B = B, pmod(A, B, p)
    return pmonic(A, p)


def pderiv(A, p):
    if len(A) <= 1:
        return [0]
    return trim([(i * A[i]) % p for i in range(1, len(A))])


def peval(A, xv, p):
    r = 0
    for c in reversed(A):
        r = (r * xv + c) % p
    return r


def pextgcd(A, B, p):
    """Returns (g, s, t) with s*A + t*B = g = monic gcd."""
    old_r, r = trim(A), trim(B)
    old_s, s = [1], [0]
    old_t, t = [0], [1]
    while r != [0]:
        q, rem = pdivmod(old_r, r, p)
        old_r, r = r, rem
        old_s, s = s, psub(old_s, pmul(q, s, p), p)
        old_t, t = t, psub(old_t, pmul(q, t, p), p)
    inv = pow(old_r[-1], p - 2, p)
    return pscale(old_r, inv, p), pscale(old_s, inv, p), pscale(old_t, inv, p)


def pinvmod(A, M, p):
    g, s, _ = pextgcd(A, M, p)
    assert g == [1], "not invertible modulo M"
    return pmod(s, M, p)


def sympy_poly(A, p):
    return Poly(list(reversed(trim(A))), x_sym, modulus=p)


def factor_with_mult(A, p):
    """Return [(poly_low_list, degree, multiplicity), ...] over F_p."""
    A = trim(A)
    if len(A) <= 1:
        return []
    P = sympy_poly(A, p)
    _, fl = P.factor_list()
    out = []
    for f, e in fl:
        coeffs_high = f.all_coeffs()
        coeffs_low = [int(c) % p for c in reversed(coeffs_high)]
        out.append((coeffs_low, int(f.degree()), int(e)))
    out.sort(key=lambda z: (z[1], z[0]))
    return out


def factor_degs(A, p):
    degs = []
    for _, d, e in factor_with_mult(A, p):
        degs += [d] * e
    return sorted(degs)


def factor_str(degs):
    if not degs:
        return "[]"
    # compact run-length form e.g. 1^4,2^6
    runs = []
    i = 0
    while i < len(degs):
        j = i
        while j < len(degs) and degs[j] == degs[i]:
            j += 1
        runs.append(f"{degs[i]}^{j-i}" if j - i > 1 else f"{degs[i]}")
        i = j
    return "[" + ",".join(runs) + "]"


# ---------------------------------------------------------------------------
# Division polynomials and phi_k(x) = x([k]P)
# Elements of F_p[x] + F_p[x]*y are pairs (P, e), meaning P(x)*y^e, y^2 = f(x).
# ---------------------------------------------------------------------------

def amul(X, Y, F, p):
    P, e = X
    Q, f = Y
    R = pmul(P, Q, p)
    if e and f:
        R = pmul(R, F, p)
    return (R, e ^ f)


def asub(X, Y, p):
    assert X[1] == Y[1], "mixed y-parity in subtraction"
    return (psub(X[0], Y[0], p), X[1])


def division_polys(a, b, p, K):
    """psi_0..psi_K as pairs (polynomial, y-parity); p > 3."""
    F = [b % p, a % p, 0, 1]
    psi = {
        0: ([0], 0),
        1: ([1], 0),
        2: ([2 % p], 1),
        # psi_3 = 3x^4 + 6a x^2 + 12b x - a^2
        3: ([(-a * a) % p, (12 * b) % p, (6 * a) % p, 0, 3 % p], 0),
        # psi_4 = 4y (x^6 + 5a x^4 + 20b x^3 - 5a^2 x^2 - 4ab x - 8b^2 - a^3)
        4: ([(4 * (-8 * b * b - a ** 3)) % p,
             (4 * (-4 * a * b)) % p,
             (4 * (-5 * a * a)) % p,
             (4 * (20 * b)) % p,
             (4 * (5 * a)) % p,
             0,
             4 % p], 1),
    }
    inv2 = pow(2, p - 2, p)
    for n in range(4, K + 1):
        if n in psi:
            continue
        if n % 2 == 1:
            m = (n - 1) // 2
            def cube(X):
                return amul(amul(X, X, F, p), X, F, p)
            t1 = amul(psi[m + 2], cube(psi[m]), F, p)
            t2 = amul(psi[m - 1], cube(psi[m + 1]), F, p)
            res = asub(t1, t2, p)
            assert res[1] == 0, (n, "odd psi parity")
            psi[n] = (res[0], 0)
        else:
            m = n // 2
            def sq(X):
                return amul(X, X, F, p)
            t1 = amul(psi[m + 2], sq(psi[m - 1]), F, p)
            t2 = amul(psi[m - 2], sq(psi[m + 1]), F, p)
            br = asub(t1, t2, p)
            if br[1] == 1:
                # br = y Q; br/(2y) = Q/2
                half = (pscale(br[0], inv2, p), 0)
            else:
                # br = P(x), divisible by f = y^2; P/(2y) = (P/f)*y/2
                Q, rr = pdivmod(br[0], F, p)
                assert rr == [0], (n, "even psi bracket not div by f")
                half = (pscale(Q, inv2, p), 1)
            psi[n] = amul(psi[m], half, F, p)
            assert psi[n][1] == 1, (n, "even psi parity")
    return psi


def phi_map(a, b, p, k, psi=None):
    """Return coprime A,B with phi_k = A/B, x([k]P) = A(x(P))/B(x(P))."""
    F = [b % p, a % p, 0, 1]
    if psi is None:
        psi = division_polys(a, b, p, max(k + 1, 4))
    sk = psi[k]
    sk2 = amul(sk, sk, F, p)
    assert sk2[1] == 0
    if k == 1:
        prod = ([0], 0)
    else:
        prod = amul(psi[k - 1], psi[k + 1], F, p)
    assert prod[1] == 0
    xsk2 = [0] + sk2[0]
    A = psub(xsk2, prod[0], p)
    B = sk2[0]
    g = pgcd(A, B, p)
    assert g == [1], ("phi numerator/denominator not coprime", g)
    return trim(A), trim(B)


# ---------------------------------------------------------------------------
# Elliptic curve arithmetic over F_p
# ---------------------------------------------------------------------------

def ec_add(P, Q, a, p):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = ((3 * x1 * x1 + a) * pow((2 * y1) % p, p - 2, p)) % p
    else:
        lam = ((y2 - y1) * pow((x2 - x1) % p, p - 2, p)) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_mul(k, P, a, p):
    R = None
    Q = P
    while k > 0:
        if k & 1:
            R = ec_add(R, Q, a, p)
        Q = ec_add(Q, Q, a, p)
        k >>= 1
    return R


def count_points(p, a, b):
    cnt = 1
    for xv in range(p):
        rhs = (xv * xv * xv + a * xv + b) % p
        if rhs == 0:
            cnt += 1
        elif pow(rhs, (p - 1) // 2, p) == 1:
            cnt += 2
    return cnt


def sqrt_mod_p_brute(rhs, p):
    rhs %= p
    for yv in range(p):
        if (yv * yv) % p == rhs:
            return yv
    return None


def affine_points(p, a, b):
    pts = []
    for xv in range(p):
        rhs = (xv * xv * xv + a * xv + b) % p
        if rhs == 0:
            pts.append((xv, 0))
        elif pow(rhs, (p - 1) // 2, p) == 1:
            yv = sqrt_mod_p_brute(rhs, p)
            pts.append((xv, yv))
            pts.append((xv, (-yv) % p))
    return pts


def find_prime_subgroup_generator(p, a, b, n, h):
    for xv in range(p):
        rhs = (xv * xv * xv + a * xv + b) % p
        if rhs == 0:
            continue
        if pow(rhs, (p - 1) // 2, p) != 1:
            continue
        yv = sqrt_mod_p_brute(rhs, p)
        if yv is None:
            continue
        P = (xv, yv)
        G = ec_mul(h, P, a, p)
        if G is not None and ec_mul(n, G, a, p) is None:
            return G
    raise RuntimeError("no generator found")


# ---------------------------------------------------------------------------
# F_{p^2} arithmetic and EC arithmetic, for formula verification off F_p
# ---------------------------------------------------------------------------

class Fp2:
    def __init__(self, p):
        self.p = p
        self.q = p * p
        # smallest quadratic non-residue nr: s^2 = nr
        nr = 2
        while pow(nr, (p - 1) // 2, p) != p - 1:
            nr += 1
        self.nr = nr
        self.zero = (0, 0)
        self.one = (1, 0)

    def add(self, A, B):
        p = self.p
        return ((A[0] + B[0]) % p, (A[1] + B[1]) % p)

    def sub(self, A, B):
        p = self.p
        return ((A[0] - B[0]) % p, (A[1] - B[1]) % p)

    def neg(self, A):
        p = self.p
        return ((-A[0]) % p, (-A[1]) % p)

    def mul(self, A, B):
        p, nr = self.p, self.nr
        u, v = A
        w, z = B
        return ((u * w + nr * v * z) % p, (u * z + v * w) % p)

    def sqr(self, A):
        return self.mul(A, A)

    def eq(self, A, B):
        return A == B

    def pow(self, A, e):
        R = self.one
        B = A
        while e > 0:
            if e & 1:
                R = self.mul(R, B)
            B = self.mul(B, B)
            e >>= 1
        return R

    def inv(self, A):
        p, nr = self.p, self.nr
        u, v = A
        norm = (u * u - nr * v * v) % p
        assert norm != 0, "Fp2 inverse of zero"
        invn = pow(norm, p - 2, p)
        return ((u * invn) % p, (-v * invn) % p)

    def is_square(self, A):
        if A == self.zero:
            return True
        return self.pow(A, (self.q - 1) // 2) == self.one

    def sqrt(self, A):
        """Tonelli-Shanks in F_{p^2}; returns a square root if one exists."""
        if A == self.zero:
            return self.zero
        assert self.is_square(A), "not a square in Fp2"
        q = self.q
        Q, S = q - 1, 0
        while Q % 2 == 0:
            Q //= 2
            S += 1
        # deterministic non-square
        z = None
        for u in range(1, self.p):
            for v in range(0, self.p):
                cand = (u, v)
                if self.pow(cand, (q - 1) // 2) != self.one:
                    z = cand
                    break
            if z is not None:
                break
        c = self.pow(z, Q)
        R = self.pow(A, (Q + 1) // 2)
        t = self.pow(A, Q)
        M = S
        while t != self.one:
            i = 1
            t2 = self.sqr(t)
            while t2 != self.one:
                t2 = self.sqr(t2)
                i += 1
                assert i < M, "Tonelli-Shanks failed"
            b = c
            for _ in range(M - i - 1):
                b = self.sqr(b)
            R = self.mul(R, b)
            b2 = self.sqr(b)
            t = self.mul(t, b2)
            c = b2
            M = i
        assert self.sqr(R) == A
        return R


def f2_ec_add(P, Q, a, F2):
    if P is None:
        return Q
    if Q is None:
        return P
    p = F2.p
    add, sub, mul, inv, neg = F2.add, F2.sub, F2.mul, F2.inv, F2.neg
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if add(y1, y2) == F2.zero:
            return None
        num = add(F2.mul((3 % p, 0), F2.sqr(x1)), (a % p, 0))
        den = mul((2 % p, 0), y1)
        lam = mul(num, inv(den))
    else:
        lam = mul(sub(y2, y1), inv(sub(x2, x1)))
    x3 = sub(sub(F2.sqr(lam), x1), x2)
    y3 = sub(mul(lam, sub(x1, x3)), y1)
    return (x3, y3)


def f2_ec_mul(k, P, a, F2):
    R = None
    Q = P
    while k > 0:
        if k & 1:
            R = f2_ec_add(R, Q, a, F2)
        Q = f2_ec_add(Q, Q, a, F2)
        k >>= 1
    return R


def f2_peval(A, X, F2):
    R = F2.zero
    for c in reversed(A):
        R = F2.add(F2.mul(R, X), (c % F2.p, 0))
    return R


def random_f2_points(F2, a, b, count, rng):
    p = F2.p
    out = []
    tries = 0
    while len(out) < count:
        tries += 1
        assert tries < 100000, "failed to find Fp2 points"
        xv = (rng.randrange(p), rng.randrange(p))
        rhs = F2.add(F2.add(F2.mul(F2.sqr(xv), xv), F2.mul((a % p, 0), xv)), (b % p, 0))
        if not F2.is_square(rhs):
            continue
        yv = F2.sqrt(rhs)
        out.append((xv, yv))
    return out


# ---------------------------------------------------------------------------
# Permutation group utilities for abstract monodromy
# ---------------------------------------------------------------------------

def perm_compose(p, q):
    # (p o q)(i) = p[q[i]]
    return tuple(p[q[i]] for i in range(len(p)))


def perm_cycle_type(perm):
    n = len(perm)
    seen = [False] * n
    cycles = []
    for i in range(n):
        if not seen[i]:
            j = i
            ln = 0
            while not seen[j]:
                seen[j] = True
                j = perm[j]
                ln += 1
            cycles.append(ln)
    cycles.sort(reverse=True)
    return cycles


def group_closure(gens, n):
    ident = tuple(range(n))
    seen = {ident}
    stack = [ident]
    while stack:
        g = stack.pop()
        for s in gens:
            h = perm_compose(s, g)
            if h not in seen:
                seen.add(h)
                stack.append(h)
    return seen


def num_orbits(gens, n):
    # union-find generated by permutations
    parent = list(range(n))

    def find(u):
        while parent[u] != u:
            parent[u] = parent[parent[u]]
            u = parent[u]
        return u

    def union(u, v):
        ru, rv = find(u), find(v)
        if ru != rv:
            parent[ru] = rv

    for g in gens:
        for i in range(n):
            union(i, g[i])
    return len({find(i) for i in range(n)})


def monodromy_reflection_perm(k, C):
    # S -> C - S on E[k] = (Z/k)^2; index i*k+j for S=(i,j)
    perm = []
    for i in range(k):
        for j in range(k):
            ni = (C[0] - i) % k
            nj = (C[1] - j) % k
            perm.append(ni * k + nj)
    return tuple(perm)


def translation_perm(k, T):
    perm = []
    for i in range(k):
        for j in range(k):
            perm.append(((i + T[0]) % k) * k + ((j + T[1]) % k))
    return tuple(perm)


def inversion_perm(k):
    perm = []
    for i in range(k):
        for j in range(k):
            perm.append(((-i) % k) * k + ((-j) % k))
    return tuple(perm)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    rng = random.Random(SEED)
    log("Idea 19 toy: ramification, critical values, monodromy and low-degree")
    log("resolvents of x([k]P) = phi_k(x(P)) on short Weierstrass curves.")
    log(f"Python {sys.version.split()[0]}; sympy {sp.__version__}; deterministic seed={SEED}")
    log("No ECDLP/O(n^(1/3)) claim: this is an exact small-k diagnostic study.")

    # curve: (label, p, a, b, #E(F_p), prime subgroup order n, cofactor h)
    curves = [
        ("E_A", 43, -1, 0, 44, 11, 4),   # full rational 2-torsion, j=1728, supersingular
        ("E_B", 23,  1, 4, 29, 29, 1),   # irreducible 2-division cubic, #E prime
        ("E_C", 29,  1, 6, 38, 19, 2),   # one rational 2-torsion, cofactor 2
    ]

    # ------------------------------------------------------------------
    section("SECTION 1. Curves, point counts, rational 2-torsion, generators")
    curve_data = {}
    for name, p, a, b, N_expected, n, h in curves:
        N = count_points(p, a, b)
        assert N == N_expected, (name, N, N_expected)
        assert isprime(n) and N == h * n and n > 7
        fpoly = [b % p, a % p, 0, 1]  # x^3 + a x + b
        f_degs = factor_degs(fpoly, p)
        f_factors = factor_with_mult(fpoly, p)
        rats = [r for r in range(p) if peval(fpoly, r, p) == 0]
        Gpt = find_prime_subgroup_generator(p, a, b, n, h)
        assert ec_mul(n, Gpt, a, p) is None
        assert Gpt is not None
        curve_data[name] = dict(p=p, a=a, b=b, N=N, n=n, h=h,
                                G=Gpt, fpoly=fpoly, f_degs=f_degs,
                                f_factors=f_factors, rats=rats)
        pts = affine_points(p, a, b)
        assert len(pts) + 1 == N
        log(f"{name}: E: y^2 = x^3 + ({a})x + ({b}) over F_{p}; #E(F_p)={N}={h}*{n}, n={n} prime")
        log(f"   2-division polynomial x^3+ax+b factor degrees {factor_str(f_degs)}; rational roots e_i in F_p: {rats}")
        log(f"   prime-order generator G = {Gpt}; [n]G=O; affine points enumerated: {len(pts)} (+O)")

    # ------------------------------------------------------------------
    section("SECTION 2. Verify phi_k = A_k/B_k, deg = k^2, on F_p and F_{p^2}")
    log("Theory: x([k]P)=x - psi_{k-1}psi_{k+1}/psi_k^2; for p not | k,")
    log("A_k monic deg k^2, B_k deg k^2-1 (leading coeff k^2), gcd(A_k,B_k)=1.")
    log("Infinity is a simple pole of phi_k (deg A - deg B = 1); finite poles are k-torsion x-values.")

    phi_cache = {}  # (name,k) -> (A,B)
    psi_cache = {}
    for name, p, a, b, N_expected, n, h in curves:
        cd = curve_data[name]
        psi = division_polys(a, b, p, 8)
        psi_cache[name] = psi
        F2 = Fp2(p)
        f2_pts = random_f2_points(F2, a, b, 8, rng)
        pts_fp = affine_points(p, a, b)
        log(f"\nCurve {name} (p={p}):")
        log("  k | degA (k^2) | degB (k^2-1) | lc(A) lc(B) | gcd=1 | matches on E(F_p) | matches on 8 E(F_p^2) points")
        for k in range(1, 8):
            A, B = phi_map(a, b, p, k, psi)
            phi_cache[(name, k)] = (A, B)
            degA, degB = len(A) - 1, len(B) - 1
            ok_shape = (degA == k * k and degB == k * k - 1 and A[-1] == 1 and B[-1] == (k * k) % p
                        and pgcd(A, B, p) == [1])
            # verify on all affine F_p points: A(x(P)) == x([k]P)*B(x(P))
            fp_ok = 0
            for P in pts_fp:
                kP = ec_mul(k, P, a, p)
                if kP is None:
                    # pole at infinity: B vanishes, A does not
                    good = (peval(B, P[0], p) == 0 and peval(A, P[0], p) != 0)
                else:
                    good = (peval(A, P[0], p) == (kP[0] * peval(B, P[0], p)) % p)
                if good:
                    fp_ok += 1
            # verify on Fp2 points (off the base field)
            f2_ok = 0
            for P in f2_pts:
                kP = f2_ec_mul(k, P, a, F2)
                lhs = f2_peval(A, P[0], F2)
                bval = f2_peval(B, P[0], F2)
                if kP is None:
                    good = (bval == F2.zero and lhs != F2.zero)
                else:
                    good = (lhs == F2.mul(kP[0], bval))
                if good:
                    f2_ok += 1
            log(f"  {k} | {degA:4d} ({k*k:3d}) | {degB:4d} ({k*k-1:3d}) | {A[-1]:2d} {B[-1]:4d} | "
                f"{'YES' if pgcd(A,B,p)==[1] else 'NO':3s} | {fp_ok}/{len(pts_fp)} | {f2_ok}/{len(f2_pts)}")
            assert ok_shape and fp_ok == len(pts_fp) and f2_ok == len(f2_pts), (name, k)
    log("\nAll phi_k shape/degree/gcd and point-formula checks passed (including non-F_p points).")

    # ------------------------------------------------------------------
    section("SECTION 3. Critical points, ramification, critical values")
    log("For phi_k=A/B: finite critical points = roots of C=A'B-AB' (plus included multiple poles),")
    log("C has degree 2k^2-2 = total ramification (domain infinity unramified).")
    log("Expected branch values over alg closure: {e_1,e_2,e_3} for k=2; {e_1,e_2,e_3,infinity} for k>=3,")
    log("where e_i are the three roots of x^3+ax+b (2-torsion x-coordinates).")
    log("All critical values lie in E[2] x-coordinates or infinity: postcritically finite and k-independent set.")

    crit_summary = {}
    for name, p, a, b, N_expected, n, h in curves:
        cd = curve_data[name]
        fac_f = cd['f_factors']
        log(f"\nCurve {name} (p={p}), 2-division factor degrees {factor_str(cd['f_degs'])}:")
        for k in range(2, 8):
            A, B = phi_cache[(name, k)]
            d = k * k
            Ap, Bp = pderiv(A, p), pderiv(B, p)
            C = psub(pmul(Ap, B, p), pmul(A, Bp, p), p)
            degC = len(C) - 1
            RH = 2 * d - 2
            assert degC == RH, (name, k, degC, RH)
            # squarefree check of C
            gC = pgcd(C, pderiv(C, p), p)
            squarefree = (gC == [1])
            cfacs = factor_with_mult(C, p)
            hit = set()
            pole_crit_x = 0
            nonpole_crit_x = 0
            total_ram = 0
            all_mult1 = True
            linear_value_counts = {}
            for g, gdeg, mC in cfacs:
                all_mult1 = all_mult1 and (mC == 1)
                total_ram += gdeg * mC
                bmod = pmod(B, g, p)
                if bmod == [0]:
                    # critical pole -> value infinity; multiplicity in B is pole order
                    # count multiplicity of g in B
                    e_pole = 0
                    tmp = B
                    while pmod(tmp, g, p) == [0]:
                        e_pole += 1
                        tmp, rr = pdivmod(tmp, g, p)
                        assert rr == [0]
                    assert mC == e_pole - 1, (name, k, gdeg, mC, e_pole)
                    pole_crit_x += gdeg
                else:
                    invB = pinvmod(B, g, p)
                    val = pmod(pmul(A, invB, p), g, p)
                    # check val^3 + a val + b == 0 mod g
                    fv = pmod(padd(padd(pmul(pmul(val, val, p), val, p),
                                         pscale(val, a, p), p), [b % p], p), g, p)
                    assert fv == [0], (name, k, "critical value not 2-torsion", gdeg, g)
                    nonpole_crit_x += gdeg
                    # identify which irreducible factor of f has val as root
                    which = []
                    for idx, (h_poly, hdeg, _) in enumerate(fac_f):
                        hv = [0]
                        for coeff in reversed(h_poly):
                            hv = padd(pmul(hv, val, p), [coeff], p)
                        hv = pmod(hv, g, p)
                        if hv == [0]:
                            which.append(idx)
                    assert len(which) == 1, (name, k, gdeg, which)
                    hit.add(which[0])
                    if gdeg == 1:
                        rroot = (-g[0] * pow(g[1], p - 2, p)) % p
                        vval = peval(val, 0, p)  # val is constant poly mod linear g
                        linear_value_counts[vval] = linear_value_counts.get(vval, 0) + 1
            assert all_mult1, (name, k, "C not squarefree / higher local degree")
            assert total_ram == RH
            assert hit == set(range(len(fac_f))), (name, k, "not all 2-torsion values hit", hit)
            inf_present = (pole_crit_x > 0)
            expected_inf = (k >= 3)
            assert inf_present == expected_inf, (name, k, inf_present, expected_inf)
            # expected critical point counts (all finite critical points have local degree 2)
            if k % 2 == 1:
                exp_pole = (k * k - 1) // 2
                exp_nonpole = 3 * (k * k - 1) // 2
            elif k == 2:
                exp_pole = 0
                exp_nonpole = 6
            else:
                exp_pole = (k * k - 4) // 2
                exp_nonpole = 3 * k * k // 2
            assert pole_crit_x == exp_pole and nonpole_crit_x == exp_nonpole
            # 2-torsion dynamics: phi_k(e_i)=e_i (odd k), pole/infinity (even k)
            for h_poly, hdeg, _ in fac_f:
                rB = pmod(B, h_poly, p)
                rA = pmod(A, h_poly, p)
                if k % 2 == 1:
                    assert rB != [0]
                    assert pmod(psub(rA, pmul([0, 1], rB, p), p), h_poly, p) == [0]
                else:
                    assert rB == [0] and rA != [0]
            crit_summary[(name, k)] = dict(degC=degC, squarefree=squarefree,
                                           pole=pole_crit_x, nonpole=nonpole_crit_x,
                                           inf=inf_present, cfacs=cfacs,
                                           linvals=linear_value_counts)
            crit_degs = sorted(gd for _, gd, _ in cfacs)
            assert all(m == 1 for _, _, m in cfacs)
            log(f"  k={k}: d={d:2d} degC={degC:2d}=RH {RH:2d} [OK]; C squarefree={squarefree}, all local e=2; "
                f"C factor degrees={factor_str(crit_degs)} (#irreducible factors={len(cfacs)}); #crit pts={degC} "
                f"(poles over inf: {pole_crit_x}, nonpole: {nonpole_crit_x}); "
                f"2-division factors hit {len(hit)}/{len(fac_f)}; infinity critical value={inf_present} "
                f"(expected {expected_inf}); 2-torsion: {'fixed' if k%2 else 'poles->inf'} [OK]")
            if name == "E_A":
                log(f"        E_A linear factors of C (F_p-rational critical points) by critical value e_i: "
                    f"{dict(sorted(linear_value_counts.items()))}; non-rational critical factors total degree "
                    f"{degC - sum(linear_value_counts.values())}")

    # ------------------------------------------------------------------
    section("SECTION 4. Abstract geometric monodromy group of phi_k(x)-t")
    log("Over the algebraic closure (p not | 2k), Galois closure is kbar(E)/kbar(t) with")
    log("group E[k] x| {+-1} (translations and inversion), acting on x-values ~ E[k].")
    log("Permutation monodromy group on the k^2 roots:")
    log("  k=2: V4 of order 4 (inversion acts trivially on E[2]);")
    log("  k>=3: generalized dihedral E[k] |x {+-1} of order 2k^2 (core of {+-1} is trivial).")
    log("Branch cycles: 3 finite reflections S->C-S (over e_1,e_2,e_3) and one over infinity;")
    log("their product is 1; cycle deficits sum to 2k^2-2 (Riemann-Hurwitz).")
    log("")
    log("  k | |monodromy| (formula) | transitive | branch cycle types: finite x3 ; infinity | product=1 | RH sum=2k^2-2")
    for k in range(2, 8):
        npts = k * k
        gens_full = [translation_perm(k, (1 % k, 0)), translation_perm(k, (0, 1 % k)), inversion_perm(k)]
        Gset = group_closure(gens_full, npts)
        expected_order = 4 if k == 2 else 2 * k * k
        assert len(Gset) == expected_order, (k, len(Gset), expected_order)
        assert num_orbits(gens_full, npts) == 1
        C1 = (1 % k, 0)
        C2 = (0, 1 % k)
        C3 = (1 % k, 1 % k)
        C4 = ((C1[0] - C2[0] + C3[0]) % k, (C1[1] - C2[1] + C3[1]) % k)
        R1 = monodromy_reflection_perm(k, C1)
        R2 = monodromy_reflection_perm(k, C2)
        R3 = monodromy_reflection_perm(k, C3)
        R4 = monodromy_reflection_perm(k, C4)
        ident = tuple(range(npts))
        prod = perm_compose(perm_compose(perm_compose(R1, R2), R3), R4)
        assert prod == ident, (k, "branch product not identity")
        # generated by branch cycles equals full monodromy
        Gbranch = group_closure([R1, R2, R3, R4], npts)
        assert len(Gbranch) == expected_order, (k, len(Gbranch), expected_order)
        ct = [perm_cycle_type(R) for R in (R1, R2, R3, R4)]
        # check expected cycle types
        fixed_counts = [sum(1 for c in cycles if c == 1) for cycles in ct]
        two_cycle_counts = [sum(1 for c in cycles if c == 2) for cycles in ct]
        if k % 2 == 1:
            assert fixed_counts == [1, 1, 1, 1]
            assert two_cycle_counts == [(npts - 1) // 2] * 4
        else:
            assert fixed_counts[:3] == [0, 0, 0]
            assert two_cycle_counts[:3] == [npts // 2] * 3
            if k == 2:
                assert fixed_counts[3] == 4 and two_cycle_counts[3] == 0
            else:
                assert fixed_counts[3] == 4 and two_cycle_counts[3] == (npts - 4) // 2
        def ct_str(cycles):
            ones = sum(1 for c in cycles if c == 1)
            twos = sum(1 for c in cycles if c == 2)
            return f"1^{ones} 2^{twos}"
        rh = sum(npts - len(cycles) for cycles in ct)
        assert rh == 2 * k * k - 2
        log(f"  {k} | {len(Gset):3d} ({expected_order:3d}) | YES | "
            f"{ct_str(ct[0])}, {ct_str(ct[1])}, {ct_str(ct[2])} ; {ct_str(ct[3])} | YES | {rh}")
    log("\nGeometric monodromy structure is the same affine/dihedral family for every k; only the")
    log("rank-2 abelian normal group E[k] ~ (Z/k)^2 (and order 2k^2) grows with k.")

    # ------------------------------------------------------------------
    section("SECTION 5. Specialized factorization patterns and Q-independence controls")
    log("Let Q in <G> have odd prime order n>2, gcd(j,n)=1. There is rational P0 with [j]P0=Q.")
    log("Roots of phi_j(x)-x(Q) are x(P0+T), T in E[j]; Frobenius fixes P0 and sends T -> pi(T).")
    log("Hence factor degrees = orbit sizes of Frobenius pi on E[j] (including {0} -> one linear root x(P0)).")
    log("The degree pattern is independent of Q (only the linear root value x(P0)=x([j^-1]Q) depends on Q).")
    log("For odd primes j<=7 with separable char poly X^2-tX+p mod j, orbits are computed via companion matrix of pi.")

    def companion_matrix(t, p, mod):
        return [[0, (-p) % mod], [1 % mod, t % mod]]

    def mat_mul(A, B, mod):
        return [[(A[0][0] * B[0][0] + A[0][1] * B[1][0]) % mod,
                 (A[0][0] * B[0][1] + A[0][1] * B[1][1]) % mod],
                [(A[1][0] * B[0][0] + A[1][1] * B[1][0]) % mod,
                 (A[1][0] * B[0][1] + A[1][1] * B[1][1]) % mod]]

    def mat_vec(A, v, mod):
        return ((A[0][0] * v[0] + A[0][1] * v[1]) % mod,
                (A[1][0] * v[0] + A[1][1] * v[1]) % mod)

    def orbit_degrees_matrix(M, mod):
        # orbits of linear map M on (Z/mod)^2
        pts = [(i, j) for i in range(mod) for j in range(mod)]
        seen = set()
        degs = []
        for v in pts:
            if v in seen:
                continue
            ln = 0
            w = v
            while w not in seen:
                seen.add(w)
                w = mat_vec(M, w, mod)
                ln += 1
            degs.append(ln)
        return sorted(degs)

    def predicted_prime_pattern(cd, k):
        """Predicted factor degree multiset for prime k (2,3,5,7) from pi on E[k]."""
        p, a, b, N, n = cd['p'], cd['a'], cd['b'], cd['N'], cd['n']
        t = p + 1 - N
        if k == 2:
            # Frobenius on E[2] determined by splitting of x^3+a x+b:
            # 3 roots -> identity; 1 root -> transposition; 0 roots -> 3-cycle
            roots = cd['rats']
            if len(roots) == 3:
                return [1, 1, 1, 1]
            elif len(roots) == 1:
                return [1, 1, 2]
            else:
                return [1, 3]
        # odd prime k: companion matrix mod k represents pi if char poly separable
        mod = k
        disc = (t * t - 4 * p) % mod
        if disc % mod == 0:
            return None
        # separability also requires disc nonzero mod k; for prime k that is it
        M = companion_matrix(t, p, mod)
        return orbit_degrees_matrix(M, mod)

    factorization_events = 0
    for name, p, a, b, N_expected, n, h in curves:
        cd = curve_data[name]
        psi = psi_cache[name]
        Gpt = cd['G']
        xG = Gpt[0]
        log(f"\nCurve {name} (p={p}, n={n}, G={Gpt}, x(G)={xG}):")
        # choose Q0 = [3]G fixed, compute base pattern for each candidate j=2..7
        Q0 = ec_mul(3 % n, Gpt, a, p)
        assert Q0 is not None
        base_pat = {}
        for j in range(2, 8):
            A, B = phi_cache[(name, j)]
            F = psub(A, pscale(B, Q0[0], p), p)
            pat = factor_degs(F, p)
            base_pat[j] = pat
            factorization_events += 1
        log("  Base patterns for phi_j(x)-x(Q0) with Q0=[3]G (depend on curve and j only, NOT on Q):")
        log("    j : pattern")
        for j in range(2, 8):
            extra = ""
            if j in (2, 3, 5, 7):
                pred = predicted_prime_pattern(cd, j)
                if pred is not None:
                    assert pred == base_pat[j], (name, j, pred, base_pat[j])
                    extra = f"  [matches pi-orbit prediction on E[{j}]: YES]"
                else:
                    extra = "  [char poly inseparable mod j; prediction skipped]"
            log(f"    {j} : {factor_str(base_pat[j])} (sum={sum(base_pat[j])}){extra}")

        root_sets_true = {}
        for k in range(2, 8):
            Q = ec_mul(k % n, Gpt, a, p)
            A, B = phi_cache[(name, k)]
            F = psub(A, pscale(B, Q[0], p), p)
            # squarefree check
            sqf = (pgcd(F, pderiv(F, p), p) == [1])
            assert sqf, (name, k, "true F not squarefree")
            pat = factor_degs(F, p)
            factorization_events += 1
            assert pat == base_pat[k], (name, k, pat, base_pat[k])
            rootG = (peval(F, xG, p) == 0)
            assert rootG
            # explicit linear root from P0=[k^{-1}]Q
            k_inv = pow(k % n, -1, n)
            P0 = ec_mul(k_inv, Q, a, p)
            assert P0 is not None and P0[0] == xG
            assert peval(F, P0[0], p) == 0
            lin_roots = []
            # find roots in F_p by brute force p small
            for xv in range(p):
                if peval(F, xv, p) == 0:
                    lin_roots.append(xv)
            assert xG in lin_roots
            assert len(lin_roots) == pat.count(1), (name, k, lin_roots, pat)
            # random targets in <G>, avoiding +-k mod n
            rand_ok = 0
            rand_tested = 0
            for _ in range(2):
                while True:
                    r = rng.randrange(1, n)
                    if r != k % n and r != (-k) % n:
                        break
                Qr = ec_mul(r, Gpt, a, p)
                Fr = psub(A, pscale(B, Qr[0], p), p)
                patr = factor_degs(Fr, p)
                factorization_events += 1
                assert patr == pat, (name, k, r, patr, pat)
                assert peval(Fr, xG, p) != 0
                Pr = ec_mul(k_inv, Qr, a, p)
                assert Pr is not None and peval(Fr, Pr[0], p) == 0
                rand_ok += 1
                rand_tested += 1
            # wrong-candidate scan j=2..7: root x(G) present iff [j]G = +-Q (j = +-k mod n)
            J_root = []
            for j in range(2, 8):
                Aj, Bj = phi_cache[(name, j)]
                # root x(G) iff Aj(xG) == x(Q) Bj(xG) mod p
                if peval(Aj, xG, p) == (Q[0] * peval(Bj, xG, p)) % p:
                    J_root.append(j)
                # candidate linear root P_j=[j^{-1}]Q always exists and is a root
                j_inv = pow(j % n, -1, n)
                Pj = ec_mul(j_inv, Q, a, p)
                assert Pj is not None
                Fj_at_xPj = (peval(Aj, Pj[0], p) - Q[0] * peval(Bj, Pj[0], p)) % p
                assert Fj_at_xPj == 0
            expected_J = sorted(j for j in range(2, 8) if (j - k) % n == 0 or (j + k) % n == 0)
            assert J_root == expected_J, (name, k, J_root, expected_J)
            root_sets_true[k] = J_root
            log(f"  true k={k}: pattern={factor_str(pat)} (sum={sum(pat)}=k^2) = base[{k}]:YES, squarefree:YES; "
                f"#linear roots in F_p={len(lin_roots)}; x(G) root:YES; linear root x([k^-1]Q)=x(G)={xG}")
            log(f"        random-target controls: {rand_ok}/{rand_tested} same pattern, x(G) not root, "
                f"linear root x([k^-1]Q_rand) present; wrong j in 2..7 with x(G) root: {J_root} "
                f"(expected j=+-k mod n: {expected_J}) [OK]")

        log(f"  Summary {name}: for every j=2..7 the pattern of phi_j(x)-x(Q) is independent of Q in <G>;")
        log(f"  root x(G) appears among j=2..7 exactly for j=+-k mod n = { {k: root_sets_true[k] for k in range(2,8)} }.")

    log(f"\nTotal factorizations over F_p performed in Section 5: {factorization_events}")

    # Permuted/isomorphic curve control
    log("\nPermuted-curve (admissible coordinate change) control:")
    log("  x' = u^2 x, y' = u^3 y with u=2: E -> E': y'^2 = x'^3 + (a u^4) x' + (b u^6).")
    perm_ok = True
    for name, p, a, b, N_expected, n, h in curves:
        cd = curve_data[name]
        Gpt = cd['G']
        u = 2 % p
        u2, u3, u4, u6 = u*u % p, u**3 % p, u**4 % p, u**6 % p
        ap = a * u4 % p
        bp = b * u6 % p
        Gp = (u2 * Gpt[0] % p, u3 * Gpt[1] % p)
        # verify on E'
        assert (Gp[1] * Gp[1] - (Gp[0] ** 3 + ap * Gp[0] + bp)) % p == 0
        psi_p = division_polys(ap, bp, p, 8)
        for k in (2, 5):
            Q = ec_mul(k % n, Gpt, a, p)
            Qp = (u2 * Q[0] % p, u3 * Q[1] % p)
            assert (Qp[1] * Qp[1] - (Qp[0] ** 3 + ap * Qp[0] + bp)) % p == 0
            Ap, Bp = phi_map(ap, bp, p, k, psi_p)
            Fp_poly = psub(Ap, pscale(Bp, Qp[0], p), p)
            patp = factor_degs(Fp_poly, p)
            factorization_events += 1
            pat_orig = base_pat[k] if False else None
            # recompute original pattern for Q0=[3]G (or compare to cached? base_pat out of scope per curve)
            Ao, Bo = phi_cache[(name, k)]
            Qo = ec_mul(3 % n, Gpt, a, p)
            pat_o = factor_degs(psub(Ao, pscale(Bo, Qo[0], p), p), p)
            same = (patp == pat_o)
            rootGp = (peval(Fp_poly, Gp[0], p) == 0)
            assert same and rootGp
            perm_ok = perm_ok and same and rootGp
            log(f"  {name} k={k}: E' coeffs (a',b')=({ap},{bp}); G'={Gp}; pattern on E'={factor_str(patp)} "
                f"== pattern on E:YES; x'(G') root:YES")
    log(f"Permuted-curve control all passed: {perm_ok}")

    # Special target control: 2-torsion (branch value) target is non-squarefree
    log("\nSpecial-target control (branch value / 2-torsion target, NOT in odd prime subgroup):")
    E_A = curve_data["E_A"]
    p, a, b = E_A['p'], E_A['a'], E_A['b']
    T = (0, 0)  # nonzero 2-torsion on y^2=x^3-x over F_43; x(T)=0 is branch value e_1=0
    assert ec_add(T, T, a, p) is None
    A2, B2 = phi_cache[("E_A", 2)]
    F2T = psub(A2, pscale(B2, T[0], p), p)  # phi_2(x) - 0
    facsT = factor_with_mult(F2T, p)
    gcdT = pgcd(F2T, pderiv(F2T, p), p)
    log(f"  E_A target T=(0,0) (order 2, x(T)=0 branch value): phi_2(x)-x(T) factors (deg,mult)="
        f"{[(d, m) for _, d, m in facsT]}; deg gcd(F,F')={len(gcdT)-1} -> NOT squarefree.")
    log("  For Q in the odd prime subgroup <G> (order 11), 2Q != O, and all tested F were squarefree;")
    log("  in general if 2Q=O the target is a 2-torsion x-coordinate/critical value (or O), excluded by hypotheses.")

    # ------------------------------------------------------------------
    section("SECTION 6. Low-degree resolvents")
    log("6a. k=2: quartic phi_2(x)-x(Q) is a Galois V4 cover over kbar(t) (deck transformations")
    log("    x -> x(P+T_i), T_i in E[2]).  Its cubic resolvent factorization is controlled solely by")
    log("    the Frobenius permutation on the three nonzero 2-torsion points / roots of x^3+ax+b.")
    log("    Curve   f-pattern  quartic-pattern  cubic-resolvent-pattern  match(f,R)")
    for name, p, a, b, N_expected, n, h in curves:
        cd = curve_data[name]
        Gpt = cd['G']
        Q = ec_mul(3 % n, Gpt, a, p)
        A, B = phi_cache[(name, 2)]
        F = psub(A, pscale(B, Q[0], p), p)
        # F should be monic quartic
        F = trim(F)
        assert len(F) == 5 and F[4] == 1
        c0, c1, c2, c3, c4 = F
        assert c4 == 1
        # cubic resolvent R(y)= y^3 - c2 y^2 + (c1*c3 - 4*c0)y + (4*c2*c0 - c1^2 - c3^2*c0)
        Rlow = [(4 * c2 * c0 - c1 * c1 - c3 * c3 * c0) % p,
                (c1 * c3 - 4 * c0) % p,
                (-c2) % p,
                1]
        pat_f = cd['f_degs']
        pat_F = factor_degs(F, p)
        pat_R = factor_degs(Rlow, p)
        assert pat_R == pat_f and pat_F == sorted([1] + pat_f), (name, pat_f, pat_F, pat_R)
        log(f"    {name:5s}   {factor_str(pat_f):10s}  {factor_str(pat_F):15s}  {factor_str(pat_R):23s}  YES")
        log(f"            (full Q-dependent check: F=phi_2(x)-x(Q) with Q=[3]G; factorization matches public 2-torsion data)")

    log("\n6b. Minimal nontrivial block/resolvent degree for k=2..7:")
    log("    Blocks of E[k] under G=E[k]|x{+-1} correspond to subgroups L<=E[k];")
    log("    resolvent degree = number of blocks = [G:<L,+-1>] = k^2/|L|.  Minimal nontrivial")
    log("    index is the smallest prime divisor ell of k; there are ell+1 such block systems.")
    log("    k | factorization | smallest prime ell(k) | min resolvent degree | # minimal block systems (ell+1)")
    for k in range(2, 8):
        fac = factorint(k)
        ell = min(fac.keys())
        log(f"    {k} | {fac} | {ell} | {ell} | {ell+1}")
    log("  For prime k, minimal nontrivial resolvent degree is k (no constant degree independent of k);")
    log("  for k=2 there are 3 quadratic subfields / cubic resolvent; for even k there is always a degree-2 resolvent")
    log("  (k=2,4,6: ell=2).  For odd composite k the minimal degree is its smallest odd prime factor.")
    log("  No low-degree resolvent is both (a) uniform constant degree and (b) dependent on the unknown k:")
    log("  all such degrees are at least the smallest prime factor of k (so ~k for prime k~n).")

    # ------------------------------------------------------------------
    section("SECTION 7. Cost summary and stopping rule")
    log("Construction: division-polynomial recursion builds psi_m up to m=k; output phi_k=A_k/B_k has")
    log("deg A_k=k^2 (k^2+1 coefficients), deg B_k=k^2-1.  Storage/readout is Theta(k^2) field elements;")
    log("naive polynomial arithmetic in the recursion is O(k^4), fast multiplication O~(k^2) field ops.")
    log("Factoring F=phi_k(x)-x(Q) of degree D=k^2 over F_p costs at least Omega(D) work and standard")
    log("Cantor-Zassenhaus-type factoring O~(D log p) field ops / O(D) memory (randomized) or comparable")
    log("deterministic cost.  A trial scalar check [k']G = +-Q costs O(log k') group ops (O(log k') field ops).")
    log("Exhaustive small-candidate trial k'=2..K costs O(K log n) group ops; full k'=2..n-1 trial via")
    log("scalar multiplication is O(n log n) group ops, and via the Lattes polynomial would be O(n^3)")
    log("field ops for sum_{k<n} k^2 plus factorization, enormously worse than O(sqrt(n)) BSGS/rho.")
    log("For n ~ 2^256: deg phi_k ~ k^2 ~ 2^512 for k~n; storing O(2^512) field elements is impossible")
    log("(over 2^520 bits of memory), and factoring degree 2^512 is impossible; the polynomial cannot be built.")
    log("Stopping rule: if a method needs the degree-k^2 polynomial/factorization for a single unknown k~n,")
    log("it is stopped/excluded; small k<=7 toys can only test the structural claims, not solve large instances.")
    log("Nuances: (i) p | k makes [k] inseparable with wild/non-etale E[k]; all toys have p>7>k, so excluded.")
    log("(ii) 2-power k: phi_{2^a}=phi_2 iterated a times (imprimitive, quadratic resolvents, non-cyclic 2-adic")
    log("     module subtleties seen at k=4,6); degree still 4^a, cost worse than a doublings.")
    log("(iii) CM/special curves (e.g. E_A is j=1728 supersingular over F_43): branch values are still the")
    log("     three 2-torsion x-values (and infinity for k>=3); factorization follows Frobenius pi on E[k],")
    log("     not a uniform low-degree function of k; no sublinear scalar leak appears in toys.")
    log("(iv) cofactor/prime subgroup: all targets Q are in the prime subgroup of order n>7 and candidates")
    log("     j=2..7 are coprime to n, so rational P0 exists and the pattern is Q-independent; a non-prime")
    log("     group order or Q with 2Q=O adds Kummer/affine terms or repeated roots, not a faster attack.")
    log("(v) scalar k is defined mod n by (G,Q); phi_k depends on the integer lift k (degree k^2), so every")
    log("     k+mn gives the same Q on E(F_p) but a different degree; this alone shows degree/factorization")
    log("     of phi_k cannot be inferred from the single pair without already knowing/bounding k.")

    elapsed = time.perf_counter() - T0
    log("\n" + "=" * 78)
    log(f"DONE. Total deterministic runtime: {elapsed:.3f} s (target < 120 s).")
    log("All logs above are exact small-curve results; no ECDLP/O(n^(1/3)) claim.")
    log("=" * 78)


if __name__ == "__main__":
    main()
