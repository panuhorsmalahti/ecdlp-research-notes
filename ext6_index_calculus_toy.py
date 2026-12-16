#!/usr/bin/env python3
"""
Degree-d extension-field index calculus toy for E(F_{q^d}), d up to 6.

This is a family-specific experiment: E is defined over F_{q^d} with generic
coefficients, and the factor base is the set of affine points P=(x,y) on E
whose x-coordinate lies in the constant subfield F_q (both signs of y).  It is
NOT a prime-field method and says nothing about E(F_p).

Main ingredients:
  * self-contained F_{q^d} arithmetic (log/exp tables in a polynomial basis),
    plus a normal-basis construction demonstrating Frobenius = cyclic shift;
  * deterministic search for a prime-order curve E: y^2=x^3+A x+B over F_{q^d};
  * factor base x-orbits in F_q (about q/2 x-values, ~q points with signs);
  * relation generation by solving the bounded-decomposition system over F_q:
    for arity m=2, R=P1+P2 with x1,x2 in F_q is equivalent to the d scalar
    equations (components of S_3(x1,x2,x_R)=0 over F_{q^d}) in F_q[x1,x2];
    each component is a bivariate quadratic.  The solver eliminates y by an
    explicit Sylvester resultant of two quadratics (univariate degree <= 8),
    finds its roots in F_q, and filters the surviving univariate slice.  It
    never enumerates F_q^2; it is validated against brute force at q=3.
  * full dense linear algebra mod n recovering alpha and independent check
    [alpha]G == Q;
  * scaling table over q and d=2..6, plus generic BSGS baseline;
  * balanced-arity (m=d) representation statistics and solver timeouts.

The script is deliberately explicit about what is measured vs. what is
heuristic literature theory.  See EXT6_INDEX_CALCULUS_TOY.md.
"""

from __future__ import annotations

import math
import os
import random
import subprocess
import sys
import time
import tracemalloc

# ---------------------------------------------------------------------------
# small prime / finite-field helpers
# ---------------------------------------------------------------------------

def is_prime(n: int) -> bool:
    if n < 2:
        return False
    small = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
    for p in small:
        if n == p:
            return True
        if n % p == 0:
            return False
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in small:
        if a >= n:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def prime_divisors(n: int):
    out = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            out.append(d)
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        out.append(n)
    return out


def _ptr(a):
    while a and a[-1] == 0:
        a.pop()
    return a


def _pmul(a, b, q):
    if not a or not b:
        return []
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    out[i + j] = (out[i + j] + x * y) % q
    return _ptr(out)


def _psub(a, b, q):
    n = max(len(a), len(b))
    return _ptr([((a[i] if i < len(a) else 0) -
                  (b[i] if i < len(b) else 0)) % q for i in range(n)])


def _pmod(a, f, q):
    d = len(f) - 1
    a = [x % q for x in a]
    while len(a) - 1 >= d:
        c = a[-1] % q
        if c:
            shift = len(a) - 1 - d
            for j in range(d):
                a[shift + j] = (a[shift + j] - c * f[j]) % q
        a.pop()
    return _ptr(a)


def _pmulmod(a, b, f, q):
    d = len(f) - 1
    if not a or not b:
        return []
    res = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    res[i + j] = (res[i + j] + x * y) % q
    # reduce high terms; f is monic of degree d
    for k in range(len(res) - 1, d - 1, -1):
        c = res[k] % q
        if c:
            sh = k - d
            for j in range(d):
                res[sh + j] = (res[sh + j] - c * f[j]) % q
    return _ptr(res[:d])


def _pgcd(a, b, q):
    a = _ptr([x % q for x in a])
    b = _ptr([x % q for x in b])
    while b:
        inv = pow(b[-1], -1, q)
        r = a[:]
        while r and len(r) >= len(b):
            c = r[-1] * inv % q
            sh = len(r) - len(b)
            if c:
                for j in range(len(b)):
                    r[sh + j] = (r[sh + j] - c * b[j]) % q
            r.pop()
        r = _ptr(r)
        a, b = b, r
    if a:
        inv = pow(a[-1], -1, q)
        a = [(x * inv) % q for x in a]
    return a


def _ppowmod(a, e, f, q):
    res = [1]
    base = _pmod(a, f, q)
    while e:
        if e & 1:
            res = _pmulmod(res, base, f, q)
        base = _pmulmod(base, base, f, q)
        e >>= 1
    return res


def _is_irreducible_monic(f, q, d):
    # Rabin irreducibility test for monic f of degree d over F_q
    x = [0, 1]
    if _ppowmod(x, q ** d, f, q) != _pmod(x, f, q):
        return False
    for r in prime_divisors(d):
        g = _psub(_ppowmod(x, q ** (d // r), f, q), x, q)
        gcd = _pgcd(g, f, q)
        if len(gcd) > 1:
            return False
    return True


def find_irreducible(q: int, d: int):
    if d == 1:
        return [(q - 1) % q, 1]
    rng = random.Random(987654 + 1009 * q + 37 * d)
    for _ in range(2000):
        cs = [rng.randrange(1, q)] + [rng.randrange(q) for _ in range(d - 1)]
        f = cs + [1]
        if _is_irreducible_monic(f, q, d):
            return f
    # deterministic fallback (should not be reached for tiny q,d)
    from itertools import product
    for cs in product(range(q), repeat=d):
        f = list(cs) + [1]
        if _is_irreducible_monic(f, q, d):
            return f
    raise RuntimeError("no irreducible polynomial found")


class GFq:
    """F_{q^d}; elements encoded as integers 0..Q-1 (base-q coefficient vector).

    exp/log tables make multiplication/inversion/squaring O(1) table lookups;
    addition/subtraction use the d base-q digits.
    """

    def __init__(self, q, d, modpoly):
        self.q = q
        self.d = d
        self.Q = q ** d
        self.modpoly = [c % q for c in modpoly]  # length d+1, monic
        n = self.Q - 1
        fac = prime_divisors(n)

        def mul_raw(a, b):
            dd = self.d
            qq = self.q
            aa = []
            bb = []
            x = a
            for _ in range(dd):
                aa.append(x % qq)
                x //= qq
            x = b
            for _ in range(dd):
                bb.append(x % qq)
                x //= qq
            res = [0] * (2 * dd - 1)
            for i in range(dd):
                if aa[i]:
                    for j in range(dd):
                        if bb[j]:
                            res[i + j] = (res[i + j] + aa[i] * bb[j]) % qq
            mp = self.modpoly
            for k in range(2 * dd - 2, dd - 1, -1):
                c = res[k]
                if c:
                    for j in range(dd):
                        res[k - dd + j] = (res[k - dd + j] - c * mp[j]) % qq
            out = 0
            for i in range(dd - 1, -1, -1):
                out = out * qq + res[i] % qq
            return out

        self._mul_raw = mul_raw

        def pow_raw(a, e):
            r = 1
            while e:
                if e & 1:
                    r = mul_raw(r, a)
                a = mul_raw(a, a)
                e >>= 1
            return r

        g = 2
        while g < self.Q:
            ok = True
            for p in fac:
                if pow_raw(g, n // p) == 1:
                    ok = False
                    break
            if ok:
                break
            g += 1
        self.generator = g
        exp = [0] * (n + 1)
        log = [0] * self.Q
        cur = 1
        for i in range(n):
            exp[i] = cur
            log[cur] = i
            cur = mul_raw(cur, g)
        exp[n] = 1
        self.exp = exp
        self.log = log
        self.n = n
        digits = []
        for a in range(self.Q):
            x = a
            ds = []
            for _ in range(d):
                ds.append(x % q)
                x //= q
            digits.append(ds)
        self.digits = digits
        # structure constants for symbolic chain expansion
        self._struct = None

    def add(self, a, b):
        if a == 0:
            return b
        if b == 0:
            return a
        q = self.q
        d = self.d
        da = self.digits[a]
        db = self.digits[b]
        out = 0
        for i in range(d - 1, -1, -1):
            out = out * q + (da[i] + db[i]) % q
        return out

    def sub(self, a, b):
        if b == 0:
            return a
        q = self.q
        d = self.d
        da = self.digits[a]
        db = self.digits[b]
        out = 0
        for i in range(d - 1, -1, -1):
            out = out * q + (da[i] - db[i]) % q
        return out

    def neg(self, a):
        return 0 if a == 0 else self.sub(0, a)

    def mul(self, a, b):
        if a == 0 or b == 0:
            return 0
        return self.exp[(self.log[a] + self.log[b]) % self.n]

    def inv(self, a):
        return self.exp[(-self.log[a]) % self.n]

    def div(self, a, b):
        return self.mul(a, self.inv(b))

    def is_square(self, a):
        return True if a == 0 else (self.log[a] & 1) == 0

    def sqrt(self, a):
        if a == 0:
            return 0
        l = self.log[a]
        if l & 1:
            raise ValueError("not a square")
        return self.exp[l // 2]

    def const(self, c):
        return int(c) % self.q

    def pow(self, a, e):
        if a == 0:
            return 0 if e > 0 else 1
        return self.exp[(self.log[a] * e) % self.n]

    def basis_element(self, i):
        return self.q ** i

    def structure_constants(self):
        if self._struct is None:
            q, d = self.q, self.d
            st = [[[0] * d for _ in range(d)] for _ in range(d)]
            for i in range(d):
                for j in range(d):
                    val = self.mul(self.q ** i, self.q ** j)
                    digs = self.digits[val]
                    for k in range(d):
                        st[k][i][j] = digs[k]
            self._struct = st
        return self._struct


# ---------------------------------------------------------------------------
# normal basis (Frobenius = cyclic shift) demonstration
# ---------------------------------------------------------------------------

def _rank_and_inverse_mod_q(rows, q):
    """rows: list of n rows length n over F_q. Return (rank, inverse or None)."""
    n = len(rows)
    M = [row[:] for row in rows]
    inv = [[1 if i == j else 0 for j in range(n)] for i in range(n)]
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, n):
            if M[i][c] % q:
                piv = i
                break
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        inv[r], inv[piv] = inv[piv], inv[r]
        pinv = pow(M[r][c], -1, q)
        M[r] = [(x * pinv) % q for x in M[r]]
        inv[r] = [(x * pinv) % q for x in inv[r]]
        for i in range(n):
            if i != r and M[i][c]:
                f = M[i][c]
                M[i] = [(M[i][j] - f * M[r][j]) % q for j in range(n)]
                inv[i] = [(inv[i][j] - f * inv[r][j]) % q for j in range(n)]
        r += 1
    return r, (inv if r == n else None)


def normal_basis_demo(F: GFq):
    """Find a normal element alpha and verify Frobenius = cyclic shift."""
    q, d, Q = F.q, F.d, F.Q
    alpha = None
    inv = None
    for cand in range(2, Q):
        # conjugates alpha, alpha^q, ..., alpha^{q^{d-1}}
        conj = []
        cur = cand
        for _ in range(d):
            conj.append(cur)
            cur = F.pow(cur, q)
        # columns are coordinates of conjugates
        cols = [F.digits[c][:] for c in conj]
        rows = [[cols[j][i] for j in range(d)] for i in range(d)]
        rank, invm = _rank_and_inverse_mod_q(rows, q)
        if rank == d:
            alpha = cand
            inv = invm
            break
    if alpha is None:
        raise RuntimeError("no normal element found")
    rng = random.Random(4242 + q * 100 + d)
    ok = 0
    trials = 20
    t_poly = 0.0
    t_norm = 0.0
    for _ in range(trials):
        x = rng.randrange(1, Q)
        # polynomial-basis Frobenius x -> x^q via log/exp
        t0 = time.perf_counter()
        for _ in range(20):
            y1 = F.pow(x, q)
        t_poly += time.perf_counter() - t0
        # convert to normal coordinates c = A^{-1} * x_coords
        t0 = time.perf_counter()
        v = F.digits[x]
        c = [sum(inv[i][j] * v[j] for j in range(d)) % q for i in range(d)]
        # cyclic shift (x^q has coords c'_j = c_{j-1})
        cshift = [c[(j - 1) % d] for j in range(d)]
        # convert back to polynomial coords: v' = A * cshift
        conj = []
        cur = alpha
        for _ in range(d):
            conj.append(F.digits[cur][:])
            cur = F.pow(cur, q)
        v2 = [sum(conj[j][i] * cshift[j] for j in range(d)) % q for i in range(d)]
        y2 = sum(v2[i] * (q ** i) for i in range(d))
        t_norm += time.perf_counter() - t0
        if y1 == y2:
            ok += 1
    return {
        "alpha": alpha,
        "verified": ok,
        "trials": trials,
        "poly_us": 1e6 * t_poly / (trials * 20),
        "normal_convert_shift_us": 1e6 * t_norm / trials,
    }


# ---------------------------------------------------------------------------
# elliptic curve over F_{q^d}
# ---------------------------------------------------------------------------

def pt_neg(P, F):
    if P is None:
        return None
    return (P[0], F.neg(P[1]))


def pt_add(P, Q, F, A):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if F.add(y1, y2) == 0:
            return None
        # tangent
        num = F.add(F.mul(F.const(3), F.mul(x1, x1)), A)
        den = F.mul(F.const(2), y1)
        lam = F.div(num, den)
    else:
        lam = F.div(F.sub(y2, y1), F.sub(x2, x1))
    x3 = F.sub(F.sub(F.mul(lam, lam), x1), x2)
    y3 = F.sub(F.mul(lam, F.sub(x1, x3)), y1)
    return (x3, y3)


def pt_mul(k, P, F, A):
    R = None
    Bp = P
    k %= (F.Q)  # not used as order; caller passes k mod n
    while k:
        if k & 1:
            R = pt_add(R, Bp, F, A)
        Bp = pt_add(Bp, Bp, F, A)
        k >>= 1
    return R


def scalar_mul(k, P, F, A, n=None):
    if n is not None:
        k %= n
    R = None
    Bp = P
    while k:
        if k & 1:
            R = pt_add(R, Bp, F, A)
        Bp = pt_add(Bp, Bp, F, A)
        k >>= 1
    return R


def curve_rhs(F, A, B, x):
    x2 = F.mul(x, x)
    return F.add(F.add(F.mul(x2, x), F.mul(A, x)), B)


def count_points(F, A, B):
    Q = F.Q
    log = F.log
    mul = F.mul
    add = F.add
    total = Q + 1
    for x in range(Q):
        x2 = mul(x, x)
        rhs = add(add(mul(x2, x), mul(A, x)), B)
        if rhs:
            total += 1 if (log[rhs] & 1) == 0 else -1
    return total


def find_prime_curve(F, q, d, seed, min_bx):
    rng = random.Random(seed)
    Q = F.Q
    two = 2 % q
    three = 3 % q
    four = 4 % q
    tries = 0
    while tries < 4000:
        tries += 1
        A = rng.randrange(0, Q)
        B = rng.randrange(0, Q)
        # nonsingular: 4A^3+27B^2 != 0
        disc = F.add(F.mul(four, F.mul(F.mul(A, A), A)),
                     F.mul(27 % q, F.mul(B, B)))
        if disc == 0:
            continue
        n = count_points(F, A, B)
        if not is_prime(n):
            continue
        xs = []
        pts = {}
        for x in range(q):  # constant field elements 0..q-1
            rhs = curve_rhs(F, A, B, x)
            if rhs != 0 and F.is_square(rhs):
                xs.append(x)
                y = F.sqrt(rhs)
                pts[x] = (x, y)
        if len(xs) >= min_bx:
            return A, B, n, xs, pts, tries
    raise RuntimeError("prime curve search failed")


def bsgs(P, Qtarget, order, F, A):
    """Generic baby-step giant-step; returns (result, group_additions, time_s)."""
    t0 = time.perf_counter()
    m = int(math.isqrt(order)) + 1
    table = {}
    cur = None
    adds = 0
    for j in range(m):
        if cur not in table:
            table[cur] = j
        cur = pt_add(cur, P, F, A)
        adds += 1
    negP = pt_neg(P, F)
    step = scalar_mul(m, negP, F, A)
    gamma = Qtarget
    found = None
    for i in range(m + 1):
        if gamma in table:
            found = (i * m + table[gamma]) % order
            break
        gamma = pt_add(gamma, step, F, A)
        adds += 1
    dt = time.perf_counter() - t0
    return found, adds, dt


# ---------------------------------------------------------------------------
# m=2 bounded decomposition: S_3(x1,x2,x_R)=0 over F_{q^d}, x_i in F_q
# ---------------------------------------------------------------------------

# component array index i*3+j for monomial x^i y^j, i,j in {0,1,2}
def build_s3_components(F, A, B, xR):
    q, d = F.q, F.d
    Z = xR
    Z2 = F.mul(Z, Z)
    two = 2 % q
    four = 4 % q
    neg2Z = F.neg(F.mul(two, Z))
    c = {
        (2, 2): F.const(1),
        (2, 1): neg2Z,
        (1, 2): neg2Z,
        (2, 0): Z2,
        (0, 2): Z2,
        (1, 1): F.sub(F.neg(F.mul(two, Z2)), F.mul(two, A)),
        (1, 0): F.sub(F.neg(F.mul(F.mul(two, A), Z)), F.mul(four, B)),
        (0, 1): F.sub(F.neg(F.mul(F.mul(two, A), Z)), F.mul(four, B)),
        (0, 0): F.add(F.neg(F.mul(F.mul(four, B), Z)), F.mul(A, A)),
    }
    comps = [[0] * 9 for _ in range(d)]
    for (i, j), val in c.items():
        digs = F.digits[val]
        idx = i * 3 + j
        for k in range(d):
            comps[k][idx] = digs[k]
    return comps


def _up_trim(a):
    while a and a[-1] == 0:
        a.pop()
    return a


def up_sub(a, b, q):
    n = max(len(a), len(b))
    return _up_trim([((a[i] if i < len(a) else 0) -
                      (b[i] if i < len(b) else 0)) % q for i in range(n)])


def up_mul(a, b, q):
    if not a or not b:
        return []
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    out[i + j] = (out[i + j] + x * y) % q
    return _up_trim(out)


def up_eval(a, x, q):
    v = 0
    for c in reversed(a):
        v = (v * x + c) % q
    return v


def resultant_y(f, g, q):
    """Res_y(f,g) for bivariate quadratics arrays index i*3+j (x^i y^j)."""
    def ypoly(P, j):
        return [P[0 * 3 + j], P[1 * 3 + j], P[2 * 3 + j]]

    a2, a1, a0 = ypoly(f, 2), ypoly(f, 1), ypoly(f, 0)
    b2, b1, b0 = ypoly(g, 2), ypoly(g, 1), ypoly(g, 0)
    t1 = up_sub(up_mul(a2, b0, q), up_mul(a0, b2, q), q)
    t2 = up_sub(up_mul(a2, b1, q), up_mul(a1, b2, q), q)
    t3 = up_sub(up_mul(a1, b0, q), up_mul(a0, b1, q), q)
    return up_sub(up_mul(t1, t1, q), up_mul(t2, t3, q), q)


def eval_bivar(P, x, y, q):
    s = 0
    xp = (1, x, x * x % q)
    yp = (1, y, y * y % q)
    for i in range(3):
        for j in range(3):
            c = P[i * 3 + j]
            if c:
                s = (s + c * xp[i] * yp[j]) % q
    return s


def solve_m2(comps, q):
    """Solve common F_q-solutions of d bivariate quadratics in (x,y).

    Uses a resultant of two components to eliminate y, finds roots in F_q of
    the resulting univariate polynomial, and filters the univariate y-slice.
    """
    d = len(comps)
    R = []
    pair = None
    for a in range(d):
        for b in range(a + 1, d):
            rr = resultant_y(comps[a], comps[b], q)
            if rr:
                R = rr
                pair = (a, b)
                break
        if R:
            break
    if not R:
        return [], {"res_deg": 0, "res_zero": True, "roots_x": 0,
                    "pair": None, "max_terms": max(sum(1 for c in P if c) for P in comps)}
    roots = [r for r in range(q) if up_eval(R, r, q) == 0]
    sols = []
    for x0 in roots:
        for y0 in range(q):
            if all(eval_bivar(P, x0, y0, q) == 0 for P in comps):
                sols.append((x0, y0))
    return sols, {
        "res_deg": len(R) - 1,
        "res_zero": False,
        "roots_x": len(roots),
        "pair": pair,
        "max_terms": max(sum(1 for c in P if c) for P in comps),
    }


def brute_m2(comps, q):
    return [(x, y) for x in range(q) for y in range(q)
            if all(eval_bivar(P, x, y, q) == 0 for P in comps)]


def validate_solver_vs_bruteforce():
    print("== Solver validation: m=2 resultant solver vs brute force over F_q^2 ==")
    for q, d in [(3, 2), (3, 3), (3, 4), (3, 6)]:
        F = GFq(q, d, find_irreducible(q, d))
        # generic A,B
        A = q if q**1 < F.Q else 1
        B = 2 * q + 1 if 2 * q + 1 < F.Q else 2
        rng = random.Random(100 + 10 * q + d)
        ok = 0
        trials = 20
        t0 = time.perf_counter()
        for _ in range(trials):
            xR = rng.randrange(F.Q)
            comps = build_s3_components(F, A, B, xR)
            sols, _ = solve_m2(comps, q)
            bf = brute_m2(comps, q)
            if sorted(sols) == sorted(bf):
                ok += 1
        dt = time.perf_counter() - t0
        print(f"  q={q} d={d}: matched {ok}/{trials} random x_R "
              f"(solve+brute {dt:.3f}s, solver not enumerating F_q^2)")
    # Semaev identity check on actual factor-base-like points
    q, d = 3, 3
    F = GFq(q, d, find_irreducible(q, d))
    A, B = q, 2 * q + 1
    # find two points with x in F_q
    pts = []
    for x in range(q):
        rhs = curve_rhs(F, A, B, x)
        if rhs != 0 and F.is_square(rhs):
            pts.append((x, F.sqrt(rhs)))
    if len(pts) >= 2:
        P1, P2 = pts[0], pts[1]
        R = pt_add(P1, P2, F, A)
        if R is not None:
            comps = build_s3_components(F, A, B, R[0])
            val = eval_bivar(comps[0], P1[0], P2[0], q)  # only one component? all must vanish
            allzero = all(eval_bivar(P, P1[0], P2[0], q) == 0 for P in comps)
            print(f"  Semaev check on actual points q=3,d=3: S3(x1,x2,x_R)=0 -> {allzero}")
    print()


# ---------------------------------------------------------------------------
# linear algebra mod prime n
# ---------------------------------------------------------------------------

def gauss_solve_mod(rows, ncols, mod):
    A = [[v % mod for v in row] for row in rows]
    nr = len(A)
    rank = 0
    pivots = []
    for col in range(ncols):
        piv = None
        for r in range(rank, nr):
            if A[r][col] % mod:
                piv = r
                break
        if piv is None:
            continue
        A[rank], A[piv] = A[piv], A[rank]
        inv = pow(A[rank][col], -1, mod)
        prow = A[rank]
        For = [(v * inv) % mod for v in prow]
        A[rank] = For
        for r in range(nr):
            if r != rank and A[r][col] % mod:
                fac = A[r][col]
                rr = A[r]
                for c in range(col, ncols + 1):
                    rr[c] = (rr[c] - fac * For[c]) % mod
        pivots.append(col)
        rank += 1
        if rank == nr:
            break
    for r in range(rank, nr):
        if all(A[r][c] == 0 for c in range(ncols)) and A[r][ncols] % mod != 0:
            return None, rank
    if rank < ncols:
        return None, rank
    sol = [0] * ncols
    for r, col in enumerate(pivots):
        sol[col] = A[r][ncols] % mod
    return sol, rank


# ---------------------------------------------------------------------------
# full toy index-calculus run for one (q,d)
# ---------------------------------------------------------------------------

def run_instance(q, d, seed=1234, max_attempts=200000, time_limit=60.0):
    tracemalloc.start()
    t_start = time.perf_counter()
    modpoly = find_irreducible(q, d)
    t_field0 = time.perf_counter()
    F = GFq(q, d, modpoly)
    t_field = time.perf_counter() - t_field0
    min_bx = 2 if q == 3 else max(2, q // 2)
    t_cur0 = time.perf_counter()
    A, B, n, xs, pts, curve_tries = find_prime_curve(
        F, q, d, seed=seed + 17 * q + 101 * d, min_bx=min_bx)
    t_curve = time.perf_counter() - t_cur0
    Bx = len(xs)
    x_index = {x: i for i, x in enumerate(xs)}
    cols = Bx + 1  # logs of canonical x-orbits + alpha
    G = pts[xs[0]]
    rng = random.Random(seed + 999 * q + 7 * d)
    true_alpha = rng.randrange(2, n)
    Qpt = scalar_mul(true_alpha, G, F, A, n)

    # random-walk target generation: R_{k+1}=R_k+S with S=c1 G+c2 Q
    while True:
        u0 = rng.randrange(1, n)
        v0 = rng.randrange(1, n)
        c1 = rng.randrange(1, n)
        c2 = rng.randrange(1, n)
        R = pt_add(scalar_mul(u0, G, F, A, n), scalar_mul(v0, Qpt, F, A, n), F, A)
        S = pt_add(scalar_mul(c1, G, F, A, n), scalar_mul(c2, Qpt, F, A, n), F, A)
        if R is not None and S is not None:
            break
    u, v = u0, v0
    rows = []
    attempts = 0
    relations = 0
    failed_attempts = 0
    attempts_with_relation = 0
    total_solutions = 0
    sign_failures = 0
    solver_time = 0.0
    solver_calls = 0
    res_deg_sum = 0
    res_deg_max = 0
    max_terms_seen = 0
    roots_x_sum = 0
    res_zero_count = 0
    la_time = 0.0
    la_calls = 0
    last_la_rows = -1
    la_mat = (0, 0)
    final_rank = 0
    solved = False
    alpha_rec = None
    deadline = t_start + time_limit
    while attempts < max_attempts and time.perf_counter() < deadline:
        if R is None:
            R = S
            u, v = c1, c2
        xR = R[0]
        comps = build_s3_components(F, A, B, xR)
        t0 = time.perf_counter()
        sols, sst = solve_m2(comps, q)
        dt = time.perf_counter() - t0
        solver_time += dt
        solver_calls += 1
        attempts += 1
        res_deg_sum += sst["res_deg"]
        res_deg_max = max(res_deg_max, sst["res_deg"])
        max_terms_seen = max(max_terms_seen, sst["max_terms"])
        roots_x_sum += sst["roots_x"]
        if sst["res_zero"]:
            res_zero_count += 1
        total_solutions += len(sols)
        accepted_here = 0
        for (x1, x2) in sols:
            if x1 not in x_index or x2 not in x_index:
                continue
            P1 = pts[x1]
            P2 = pts[x2]
            found = None
            negP1 = pt_neg(P1, F)
            negP2 = pt_neg(P2, F)
            negR = pt_neg(R, F)
            for s1 in (1, -1):
                for s2 in (1, -1):
                    T = pt_add(negP1 if s1 < 0 else P1,
                               negP2 if s2 < 0 else P2, F, A)
                    if T == R:
                        found = (s1, s2)
                        break
                    if T == negR:
                        found = (-s1, -s2)
                        break
                if found:
                    break
            if found is None:
                sign_failures += 1
                continue
            s1, s2 = found
            row = [0] * (cols + 1)
            i1 = x_index[x1]
            i2 = x_index[x2]
            row[i1] = (row[i1] + s1) % n
            row[i2] = (row[i2] + s2) % n
            row[Bx] = (-v) % n
            row[cols] = u % n
            rows.append(row)
            relations += 1
            accepted_here += 1
        if accepted_here:
            attempts_with_relation += 1
        else:
            failed_attempts += 1
        # advance random walk
        R = pt_add(R, S, F, A)
        u = (u + c1) % n
        v = (v + c2) % n
        if accepted_here and len(rows) >= Bx + 1 and len(rows) != last_la_rows:
            last_la_rows = len(rows)
            tla = time.perf_counter()
            sol, rank = gauss_solve_mod(rows, cols, n)
            la_time += time.perf_counter() - tla
            la_calls += 1
            la_mat = (len(rows), cols)
            final_rank = rank
            if sol is not None:
                cand = sol[Bx] % n
                if scalar_mul(cand, G, F, A, n) == Qpt:
                    alpha_rec = cand
                    solved = True
                    break
    total_time = time.perf_counter() - t_start
    _, peak_mem = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    # independent verification
    verified = False
    if alpha_rec is not None:
        verified = (scalar_mul(alpha_rec, G, F, A, n) == Qpt) and (alpha_rec == true_alpha)
    # generic baseline BSGS (measured; run on same instance)
    bsgs_sol, bsgs_adds, bsgs_dt = bsgs(G, Qpt, n, F, A)
    bsgs_ok = (bsgs_sol == true_alpha)
    return {
        "q": q, "d": d, "Q": F.Q, "n": n, "A": A, "B": B,
        "Bx": Bx, "Fsize": 2 * Bx, "modpoly": modpoly,
        "curve_tries": curve_tries,
        "field_time": t_field, "curve_time": t_curve,
        "attempts": attempts, "relations": relations,
        "failed_attempts": failed_attempts,
        "attempts_with_relation": attempts_with_relation,
        "total_solutions": total_solutions,
        "sign_failures": sign_failures,
        "solver_time": solver_time, "solver_calls": solver_calls,
        "solver_ms_per_attempt": 1e3 * solver_time / max(1, solver_calls),
        "res_deg_avg": res_deg_sum / max(1, solver_calls),
        "res_deg_max": res_deg_max,
        "max_terms": max_terms_seen,
        "roots_x_avg": roots_x_sum / max(1, solver_calls),
        "res_zero_count": res_zero_count,
        "la_time": la_time, "la_calls": la_calls, "la_mat": la_mat,
        "rank": final_rank, "solved": solved, "verified": verified,
        "alpha_true": true_alpha, "alpha_rec": alpha_rec,
        "total_time": total_time, "peak_mem_kb": peak_mem / 1024.0,
        "bsgs_ms": 1e3 * bsgs_dt, "bsgs_adds": bsgs_adds, "bsgs_ok": bsgs_ok,
        "n_unknowns": Bx + 1,
    }


# ---------------------------------------------------------------------------
# balanced-arity (m=d) representation statistics and probe
# ---------------------------------------------------------------------------

def _sp_const(nv, c, q):
    c %= q
    return {(0,) * nv: c} if c else {}


def _sp_var(nv, i):
    e = [0] * nv
    e[i] = 1
    return {tuple(e): 1}


def _sp_add(a, b, q):
    d = dict(a)
    for k, v in b.items():
        s = (d.get(k, 0) + v) % q
        if s:
            d[k] = s
        elif k in d:
            del d[k]
    return d


def _sp_sub(a, b, q):
    d = dict(a)
    for k, v in b.items():
        s = (d.get(k, 0) - v) % q
        if s:
            d[k] = s
        elif k in d:
            del d[k]
    return d


def _sp_mul(a, b, q):
    if not a or not b:
        return {}
    out = {}
    for k1, v1 in a.items():
        for k2, v2 in b.items():
            k = tuple(x + y for x, y in zip(k1, k2))
            s = (out.get(k, 0) + v1 * v2) % q
            if s:
                out[k] = s
            elif k in out:
                del out[k]
    return out


def _sp_scale(a, s, q):
    s %= q
    if not s:
        return {}
    return {k: (v * s) % q for k, v in a.items() if (v * s) % q}


def _field_el_poly_add(U, V, q):
    return [_sp_add(a, b, q) for a, b in zip(U, V)]


def _field_el_poly_sub(U, V, q):
    return [_sp_sub(a, b, q) for a, b in zip(U, V)]


def _field_el_poly_scale(U, s, q):
    return [_sp_scale(a, s, q) for a in U]


def _field_el_poly_mul(U, V, st, q):
    d = len(U)
    out = [{} for _ in range(d)]
    for i in range(d):
        if not U[i]:
            continue
        for j in range(d):
            if not V[j]:
                continue
            prod = _sp_mul(U[i], V[j], q)
            if not prod:
                continue
            for k in range(d):
                c = st[k][i][j]
                if c:
                    out[k] = _sp_add(out[k], _sp_scale(prod, c, q), q)
    return out


def _field_el_poly_const(F, val, nv):
    digs = F.digits[val]
    return [_sp_const(nv, digs[k], F.q) for k in range(F.d)]


def _s3_field_el(U, V, W, A_el, B_el, st, q):
    d = len(U)

    def add(X, Y):
        return _field_el_poly_add(X, Y, q)

    def sub(X, Y):
        return _field_el_poly_sub(X, Y, q)

    def mul(X, Y):
        return _field_el_poly_mul(X, Y, st, q)

    def scale(X, s):
        return _field_el_poly_scale(X, s, q)

    XmY = sub(U, V)
    XpY = add(U, V)
    XY = mul(U, V)
    t1 = mul(mul(XmY, XmY), mul(W, W))
    inner = add(mul(XpY, add(XY, A_el)), scale(B_el, 2))
    t2 = mul(scale(inner, 2), W)
    XYA = sub(XY, A_el)
    t3 = mul(XYA, XYA)
    t4 = scale(mul(B_el, XpY), 4)
    return sub(add(t1, t3), add(t2, t4))


def chain_monomial_stats(q, d, seed=7):
    """Exact monomial counts of one interior chain equation over F_q.

    Chain for m=d: S_3(x1,x2,s2), ..., S_3(s_{d-1},x_d,x_R), where x_i in F_q
    are scalar variables and s_i in F_{q^d} have d coordinates each.
    Returns stats for an interior equation S_3(s_{i-1}, x_i, s_i) with
    2d+1 scalar variables (worst case monomial count).
    """
    F = GFq(q, d, find_irreducible(q, d))
    st = F.structure_constants()
    nv = 2 * d + 1
    # U=s_{i-1}: d vars 0..d-1; V=x_i: scalar var d embedded in basis0; W=s_i: vars d+1..2d
    U = [(_sp_var(nv, i) if False else {tuple(1 if k == i else 0 for k in range(nv)): 1})
         for i in range(d)]
    zero = {}
    V = [_sp_var(nv, d)] + [zero for _ in range(d - 1)]
    W = [{tuple(1 if k == d + 1 + i else 0 for k in range(nv)): 1} for i in range(d)]
    # generic field elements A,B
    A_val = q if q ** 1 < F.Q else 0
    B_val = 2 * q + 1 if 2 * q + 1 < F.Q else 1
    A_el = _field_el_poly_const(F, A_val, nv)
    B_el = _field_el_poly_const(F, B_val, nv)
    res = _s3_field_el(U, V, W, A_el, B_el, st, q)
    per_comp_terms = [len(p) for p in res]
    union = set()
    for p in res:
        union.update(p.keys())
    max_deg = 0
    for p in res:
        for e in p:
            max_deg = max(max_deg, sum(e))
    return {
        "q": q, "d": d, "nv": nv,
        "eqs": d,
        "max_terms_component": max(per_comp_terms) if per_comp_terms else 0,
        "sum_terms_components": sum(per_comp_terms),
        "union_monomials": len(union),
        "max_total_degree": max_deg,
    }


def build_chain_system_for_probe(q, d, seed=11):
    """Build components of all d-1 chain equations for balanced m=d (for probe)."""
    F = GFq(q, d, find_irreducible(q, d))
    st = F.structure_constants()
    rng = random.Random(seed)
    A_val = rng.randrange(1, F.Q)
    B_val = rng.randrange(1, F.Q)
    xR_val = rng.randrange(1, F.Q)
    nv = d + d * (d - 2)  # x_1..x_d plus s_2..s_{d-1} coordinates
    # variable layout: x_i at i (0..d-1); s_j coords at d + (j-2)*d + k for j=2..d-1
    def s_var(j, k):
        idx = d + (j - 2) * d + k
        return {tuple(1 if t == idx else 0 for t in range(nv)): 1}

    def x_var(i):
        return {tuple(1 if t == i else 0 for t in range(nv)): 1}

    zero = {}
    eqs = []
    for j in range(2, d + 1):
        if j == 2:
            # S3(x1,x2,s2)
            U = [x_var(0)] + [zero for _ in range(d - 1)]
            V = [x_var(1)] + [zero for _ in range(d - 1)]
            W = [s_var(2, k) for k in range(d)]
        elif j == d:
            # S3(s_{d-1}, x_d, x_R)
            U = [s_var(d - 1, k) for k in range(d)]
            V = [x_var(d - 1)] + [zero for _ in range(d - 1)]
            W = _field_el_poly_const(F, xR_val, nv)
        else:
            # S3(s_{j-1}, x_j, s_j)
            U = [s_var(j - 1, k) for k in range(d)]
            V = [x_var(j - 1)] + [zero for _ in range(d - 1)]
            W = [s_var(j, k) for k in range(d)]
        A_el = _field_el_poly_const(F, A_val, nv)
        B_el = _field_el_poly_const(F, B_val, nv)
        res = _s3_field_el(U, V, W, A_el, B_el, st, q)
        eqs.extend(res)
    return nv, eqs


def _probe_subprocess(q, d, timeout_s=5.0):
    cmd = [sys.executable, os.path.abspath(__file__), "--probe", str(q), str(d)]
    t0 = time.perf_counter()
    try:
        proc = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                              timeout=timeout_s, text=True)
        dt = time.perf_counter() - t0
        out = (proc.stdout or "").strip().replace("\n", " | ")
        err = (proc.stderr or "").strip().replace("\n", " ")
        if proc.returncode != 0:
            return f"ERROR({proc.returncode},{dt:.1f}s): {err[:100]}"
        return f"DONE({dt:.1f}s): {out[:140]}"
    except subprocess.TimeoutExpired:
        return f"TIMEOUT(>{timeout_s:.1f}s; killed)"


def probe_mode(q, d):
    """Run a generic SymPy Groebner solve on the balanced chain system."""
    import sympy as sp
    nv, eqs = build_chain_system_for_probe(q, d)
    print(f"built chain system: nv={nv} eqs={len(eqs)}")
    syms = sp.symbols("v0:%d" % nv)
    polys = []
    for p in eqs:
        expr = 0
        for e, c in p.items():
            term = c
            for i, ex in enumerate(e):
                if ex:
                    term *= syms[i] ** ex
            expr += term
        polys.append(sp.Poly(expr, *syms, domain=sp.GF(q)))
    t0 = time.perf_counter()
    G = sp.groebner(polys, *syms, order="grevlex", modulus=q)
    dt = time.perf_counter() - t0
    print(f"sympy_groebner_completed basis={len(G.polys)} time={dt:.3f}s")


# ---------------------------------------------------------------------------
# reporting
# ---------------------------------------------------------------------------

def print_balanced_section():
    print("== Balanced arity m=d systems: representation sizes (no semantics claims) ==")
    print("Chain formulation: S3(s_{i-1}, x_i, s_i)=0 over F_{q^d}, s_i in F_{q^d}, x_i in F_q")
    print("  scalar unknowns = d + d(d-2) = d(d-1); F_q-equations = d(d-1); degree <= 4")
    print("  (direct S_{m+1} has m=d unknowns and d F_q-equations of degree 2^{d-1} per variable)")
    print(f"{'d':>2} {'m':>2} {'chain_vars':>10} {'Fq_eqs':>7} {'max_terms/comp':>14} "
          f"{'union_monom':>11} {'maxdeg':>6} {'direct_deg/var':>14} {'Macaulay_cols_deg4':>18} "
          f"{'Macaulay_cols_deg8':>18}")
    for d in range(2, 7):
        m = d
        nv = d * (d - 1)
        try:
            st = chain_monomial_stats(3, d)
            mt = st["max_terms_component"]
            um = st["union_monomials"]
            md = st["max_total_degree"]
        except Exception as e:
            mt = um = md = None
        def comb(n, k):
            return math.comb(n + k - 1, k) if n > 0 else 0
        cols4 = comb(nv, 4)
        cols8 = comb(nv, 8)
        direct_deg = 2 ** (d - 1)
        print(f"{d:>2} {m:>2} {nv:>10} {d*(d-1):>7} {str(mt):>14} {str(um):>11} {str(md):>6} "
              f"{direct_deg:>14} {cols4:>18} {cols8:>18}")
    print("  (Macaulay_cols_degD = C(vars+D-1,D); a degree-D shift matrix needs that many columns)")
    print("  Balanced-system solver probes (SymPy grevlex Groebner basis, subprocess timeout 5s):")
    for d in (3, 4):
        res = _probe_subprocess(3, d, timeout_s=5.0)
        print(f"    q=3 d={d} m={d}: {res}")
    print("    q=3 d=6 m=6: NOT ATTEMPTED: 30 vars/30 nested quartics; degree-4 signed Macaulay")
    print("      matrix alone has C(30+4-1,4)=40920 columns, degree-8 C(37,8)=38,608,020 columns")
    print("      (full degree-8 matrix ~3.9e7 columns; memory/time exceeds budget).")
    print()


def print_scaling_table(results, normal_info):
    print("== Scaling table: extension-field index calculus, arity m=2 (S_3 resultant solver) ==")
    print("E/F_{q^d} generic coefficients, prime order n; factor base x in F_q; q-Frobenius-fixed x-set.")
    print("Columns: q,d,Q=q^d,n, Bx x-orbits (~q/2), |F|=2Bx, attempts, relations, failed_attempts,")
    print("         solver_ms/att, resultant_deg(avg/max), max_terms/component, LA_ms, LA_matrix,")
    print("         BSGS_ms (generic baseline), total_s, peak_MB, solved/verified")
    header = (f"{'q':>2} {'d':>2} {'Q':>7} {'n':>7} {'Bx':>3} {'|F|':>4} {'att':>6} {'rel':>4} "
              f"{'fail':>5} {'ms/att':>7} {'resdeg':>8} {'terms':>5} {'la_ms':>6} {'la_mat':>8} "
              f"{'bsgs_ms':>7} {'sqrt_n':>7} {'tot_s':>7} {'memMB':>6} {'ok':>5}")
    print(header)
    for r in results:
        sqrtn = math.isqrt(r["n"])
        print(f"{r['q']:>2} {r['d']:>2} {r['Q']:>7} {r['n']:>7} {r['Bx']:>3} {r['Fsize']:>4} "
              f"{r['attempts']:>6} {r['relations']:>4} {r['failed_attempts']:>5} "
              f"{r['solver_ms_per_attempt']:>7.3f} "
              f"{r['res_deg_avg']:>3.1f}/{r['res_deg_max']:<2} {r['max_terms']:>5} "
              f"{1e3*r['la_time']:>6.2f} {str(r['la_mat']):>8} {r['bsgs_ms']:>7.2f} {sqrtn:>7} "
              f"{r['total_time']:>7.2f} {r['peak_mem_kb']/1024.0:>6.1f} "
              f"{str(r['solved'] and r['verified']):>5}")
    print()
    print(f"Normal-basis (Frobenius = cyclic shift) demo: {normal_info}")
    print()


def main():
    if len(sys.argv) >= 4 and sys.argv[1] == "--probe":
        probe_mode(int(sys.argv[2]), int(sys.argv[3]))
        return

    print("Degree-6 extension-field index calculus toy (family-specific, NOT prime-field ECDLP)")
    print("F_{q^d} arithmetic, prime-order E/F_{q^d}, factor base x in F_q, m=2 resultant system solver")
    print("Theory reminder: Gaudry-Diem plain heuristic ~q^2 = n^{2/d}; with double large-prime")
    print("variation ~q^{2-2/d} = n^{(2-2/d)/d} (d=6: q^{5/3}=n^{5/18}; plain q^2=n^{1/3}).")
    print("This toy implements plain relation collection, NOT large-prime variation.")
    print()

    validate_solver_vs_bruteforce()

    # normal basis demo on a representative d=6 field
    Fdemo = GFq(3, 6, find_irreducible(3, 6))
    normal_info = normal_basis_demo(Fdemo)
    print("== Frobenius-adapted normal basis check (q=3,d=6 example) ==")
    print(f"  normal element alpha={normal_info['alpha']}; verified cyclic-shift Frobenius on "
          f"{normal_info['verified']}/{normal_info['trials']} random elements")
    print(f"  timings: polynomial-basis x^q via log/exp {normal_info['poly_us']:.3f} us; "
          f"normal-coordinate convert+shift+convert {normal_info['normal_convert_shift_us']:.3f} us")
    print("  (Frobenius shift is a coordinate rotation; conversion cost in this log-table toy is not a win.)")
    print()

    grid = [
        (3, 2), (5, 2), (7, 2), (11, 2), (13, 2),
        (3, 3), (5, 3), (7, 3), (11, 3), (13, 3),
        (3, 4), (5, 4), (7, 4), (11, 4),
        (3, 5), (5, 5), (7, 5),
        (3, 6), (5, 6), (7, 6),
    ]

    results = []
    print("== Running scaling instances (may take a couple of minutes) ==")
    for q, d in grid:
        # time limits: generous for q=7,d=6, still bounded
        tl = 90.0
        res = run_instance(q, d, seed=20261215, max_attempts=200000, time_limit=tl)
        results.append(res)
        print(f"  done q={q} d={d}: n={res['n']} Bx={res['Bx']} attempts={res['attempts']} "
              f"relations={res['relations']} solved={res['solved']} verified={res['verified']} "
              f"t={res['total_time']:.2f}s", flush=True)
    print()
    print_scaling_table(results, normal_info)
    print_balanced_section()


if __name__ == "__main__":
    main()
