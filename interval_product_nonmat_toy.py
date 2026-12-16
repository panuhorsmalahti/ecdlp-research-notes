#!/usr/bin/env python3
"""
interval_product_nonmat_toy.py

Small exact checks supporting INTERVAL_PRODUCT_NONMATERIALIZED_OPTION.md.
Tests:
  1. Kummer/biquadratic S3 and symmetric S4 identities on small ordinary curves.
  2. No rational small torsion / no block translation stabiliser / Frobenius trace.
  3. EDS/division-polynomial identity and product rewrite; W_k not x-only.
  4. Weil-reciprocity pairing tautology.
  5. Three-level S4 product zero-set vs signed triple sums; materialised
     R_BC/E_BC degrees and density; low flattening rank of S4 evaluation tensor.
All arithmetic is exact mod p.  No existing files modified.  No solver claimed.
"""

import math
import sys

# ---------------------------------------------------------------------------
# Basic field / polynomial helpers
# ---------------------------------------------------------------------------

def trim(f, p):
    f = [c % p for c in f]
    while f and f[-1] == 0:
        f.pop()
    return f

def pmul(a, b, p):
    if not a or not b:
        return []
    r = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                if bj:
                    r[i + j] = (r[i + j] + ai * bj) % p
    return trim(r, p)

def padd(a, b, p, sign=1):
    n = max(len(a), len(b))
    r = [0] * n
    for i in range(n):
        av = a[i] if i < len(a) else 0
        bv = b[i] if i < len(b) else 0
        r[i] = (av + sign * bv) % p
    return trim(r, p)

def pmod(f, g, p):
    f = trim(f, p)
    g = trim(g, p)
    if not g:
        raise ZeroDivisionError
    if len(f) < len(g):
        return f
    invlc = pow(g[-1], p - 2, p)
    r = f[:]
    dg = len(g) - 1
    while r and len(r) - 1 >= dg:
        shift = len(r) - 1 - dg
        coef = r[-1] * invlc % p
        if coef:
            for j, gj in enumerate(g):
                r[shift + j] = (r[shift + j] - coef * gj) % p
        while r and r[-1] == 0:
            r.pop()
    return r

def resultant(f, g, p):
    f = trim(f, p)
    g = trim(g, p)
    if not f or not g:
        return 0
    m, n = len(f) - 1, len(g) - 1
    if n == 0:
        return pow(g[0], m, p)
    if m == 0:
        return pow(f[0], n, p)
    if m < n:
        v = resultant(g, f, p)
        if (m * n) & 1:
            v = (-v) % p
        return v
    r = pmod(f, g, p)
    if not r:
        return 0
    d = len(r) - 1
    val = pow(g[-1], m - d, p) * resultant(g, r, p) % p
    if (m * n) & 1:
        val = (-val) % p
    return val

def product_tree(polys, p):
    if not polys:
        return [1]
    level = [trim(q, p) for q in polys]
    while len(level) > 1:
        nxt = []
        for i in range(0, len(level), 2):
            if i + 1 < len(level):
                nxt.append(pmul(level[i], level[i + 1], p))
            else:
                nxt.append(level[i])
        level = nxt
    return level[0]

# ---------------------------------------------------------------------------
# Elliptic curve arithmetic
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
        lam = (3 * x1 * x1 + a) * pow(2 * y1 % p, p - 2, p) % p
    else:
        lam = (y2 - y1) * pow((x2 - x1) % p, p - 2, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)

def ec_mul(k, P, a, p):
    if k < 0:
        k = -k
        P = (P[0], (-P[1]) % p)
    R = None
    Q = P
    while k:
        if k & 1:
            R = ec_add(R, Q, a, p)
        Q = ec_add(Q, Q, a, p)
        k >>= 1
    return R

def ec_orbit(G, n, a, p):
    pts = [None] * n
    pts[0] = None
    cur = G
    for k in range(1, n):
        pts[k] = cur
        cur = ec_add(cur, G, a, p)
    assert cur is None
    return pts

def x_of(P):
    return None if P is None else P[0]

# ---------------------------------------------------------------------------
# S3 (Kummer / biquadratic) and S4
# ---------------------------------------------------------------------------

def s3_coeffs(X, Y, a, b, p):
    """S3(X,Y,U)=F0 U^2+F1 U+F2, low-to-high list [F2,F1,F0]."""
    F0 = ((X - Y) * (X - Y)) % p
    F1 = (-2 * ((X + Y) * (X * Y + a) + 2 * b)) % p
    F2 = ((X * Y - a) * (X * Y - a) - 4 * b * (X + Y)) % p
    return [F2, F1, F0]

def s3_eval(X, Y, U, a, b, p):
    c = s3_coeffs(X, Y, a, b, p)
    return (c[0] + c[1] * U + c[2] * U * U) % p

def quad_resultant_fixed(f, g, p):
    """Sylvester determinant for two fixed-degree <=2 polynomials (low-to-high).

    Unlike trimming to the actual degree, this evaluates the polynomial
    resultant in the coefficients, so it remains the correct S4 value even
    when a leading coefficient vanishes (e.g. X=Y)."""
    f0, f1, f2 = (f + [0, 0, 0])[:3]
    g0, g1, g2 = (g + [0, 0, 0])[:3]
    M = [
        [f2, f1, f0, 0],
        [0, f2, f1, f0],
        [g2, g1, g0, 0],
        [0, g2, g1, g0],
    ]
    # exact 4x4 determinant by Gaussian elimination
    det = 1
    for c in range(4):
        piv = None
        for i in range(c, 4):
            if M[i][c] % p:
                piv = i
                break
        if piv is None:
            return 0
        if piv != c:
            M[c], M[piv] = M[piv], M[c]
            det = (-det) % p
        det = det * M[c][c] % p
        inv = pow(M[c][c] % p, p - 2, p)
        for i in range(c + 1, 4):
            if M[i][c] % p:
                fac = M[i][c] * inv % p
                for j in range(c, 4):
                    M[i][j] = (M[i][j] - fac * M[c][j]) % p
    return det % p

def s4_eval(X, Y, Z, W, a, b, p):
    return quad_resultant_fixed(s3_coeffs(X, Y, a, b, p),
                                s3_coeffs(Z, W, a, b, p), p)

def rank_mod(mat, p):
    M = [row[:] for row in mat]
    rows = len(M)
    cols = len(M[0]) if rows else 0
    r = 0
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if M[i][c] % p:
                piv = i
                break
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        inv = pow(M[r][c] % p, p - 2, p)
        M[r] = [(v * inv) % p for v in M[r]]
        for i in range(rows):
            if i != r and M[i][c] % p:
                f = M[i][c] % p
                M[i] = [(M[i][j] - f * M[r][j]) % p for j in range(cols)]
        r += 1
        if r == rows:
            break
    return r

# ---------------------------------------------------------------------------
# Division polynomials / EDS values at a fixed point
# ---------------------------------------------------------------------------

class PsiAtPoint:
    def __init__(self, x, y, a, b, p):
        self.x, self.y, self.a, self.b, self.p = x, y, a, b, p
        p_ = p
        self.cache = {
            0: 0,
            1: 1,
            2: (2 * y) % p_,
            3: (3 * pow(x, 4, p_) + 6 * a * x * x + 12 * b * x - a * a) % p_,
            4: (4 * y * (pow(x, 6, p_) + 5 * a * pow(x, 4, p_) + 20 * b * pow(x, 3, p_)
                         - 5 * a * a * x * x - 4 * a * b * x - 8 * b * b - a ** 3)) % p_,
        }

    def get(self, m):
        if m < 0:
            return (-self.get(-m)) % self.p
        if m in self.cache:
            return self.cache[m]
        p = self.p
        if m & 1:
            # m = 2k+1, k>=2
            k = (m - 1) // 2
            val = (self.get(k + 2) * pow(self.get(k), 3, p)
                   - self.get(k - 1) * pow(self.get(k + 1), 3, p)) % p
        else:
            # m = 2k, k>=3
            k = m // 2
            inv2y = pow(self.cache[2], p - 2, p)
            bracket = (self.get(k + 2) * self.get(k - 1) ** 2
                       - self.get(k - 2) * self.get(k + 1) ** 2) % p
            val = (self.get(k) * inv2y % p) * bracket % p
        self.cache[m] = val
        return val

# ---------------------------------------------------------------------------
# Fixtures
# ---------------------------------------------------------------------------

FIXTURES = [
    {"name": "T101", "p": 101, "a": 59, "b": 6, "n": 107, "G": (78, 4)},
    {"name": "T211", "p": 211, "a": 166, "b": 158, "n": 227, "G": (155, 121)},
    {"name": "T1009", "p": 1009, "a": 1, "b": 14, "n": 1013, "G": (0, 425)},
]

def is_prime_small(n):
    if n < 2:
        return False
    d = 2
    while d * d <= n:
        if n % d == 0:
            return False
        d += 1
    return True

def main():
    print("interval_product_nonmat_toy: exact checks for non-materialised interval-product options")
    print("Scope: ordinary prime-field y^2=x^3+a x+b, p>3, prime order n, G order n; exact mod-p.")
    print()

    for fx in FIXTURES:
        p, a, b, n, G = fx["p"], fx["a"], fx["b"], fx["n"], fx["G"]
        assert is_prime_small(p) and is_prime_small(n)
        assert (G[1] ** 2 - (G[0] ** 3 + a * G[0] + b)) % p == 0
        assert ec_mul(n, G, a, p) is None
        print("Fixture %s: p=%d a=%d b=%d n=%d G=%s" % (fx["name"], p, a, b, n, G))

    print()
    print("=" * 78)
    print("1. Kummer/biquadratic S3 and symmetric four-point kernel S4")
    for fx in FIXTURES:
        p, a, b, n, G = fx["p"], fx["a"], fx["b"], fx["n"], fx["G"]
        pts = ec_orbit(G, n, a, p)
        ok_bq = 0
        ok_sym = 0
        sym_total = 0
        # biquadratic factorisation and symmetry checks
        for k in range(1, 30):
            P = pts[k]
            Q = pts[(k * 7 + 3) % n]
            if Q is None:
                continue
            X, Y = x_of(P), x_of(Q)
            U1 = x_of(ec_add(P, Q, a, p))
            U2 = x_of(ec_add(P, (Q[0], (-Q[1]) % p), a, p))
            F0 = ((X - Y) * (X - Y)) % p
            for U in (U1, U2):
                if U is None:
                    continue
                if s3_eval(X, Y, U, a, b, p) == 0:
                    ok_bq += 1
            # coefficient identity F0*(U-U1)*(U-U2)
            c = s3_coeffs(X, Y, a, b, p)
            if U1 is not None and U2 is not None:
                poly = [(-U1) % p, 1]
                poly = pmul(poly, [(-U2) % p, 1], p)
                poly = [(v * F0) % p for v in poly]
                poly = trim(poly, p)
                if poly == c:
                    ok_bq += 1
            # S3 symmetry in all three x args (using U1)
            if U1 is not None:
                sym_total += 1
                vals = {
                    s3_eval(X, Y, U1, a, b, p),
                    s3_eval(Y, U1, X, a, b, p),
                    s3_eval(U1, X, Y, a, b, p),
                    s3_eval(X, U1, Y, a, b, p),
                }
                if vals == {0}:
                    ok_sym += 1
        # S4 symmetry and zero set on random quadruples / signed sums
        ok_s4 = 0
        ok_s4_zero = 0
        ok_s4_nonzero = 0
        for t in range(1, 15):
            A = pts[(t * 5 + 1) % n]
            B = pts[(t * 11 + 2) % n]
            C = pts[(t * 17 + 3) % n]
            D = pts[(t * 23 + 5) % n]
            xa, xb, xc, xd = A[0], B[0], C[0], D[0]
            base = s4_eval(xa, xb, xc, xd, a, b, p)
            # symmetry under swapping the two pairs and within pairs
            symvals = {
                base,
                s4_eval(xb, xa, xc, xd, a, b, p),
                s4_eval(xc, xd, xa, xb, a, b, p),
                s4_eval(xa, xc, xb, xd, a, b, p),
                s4_eval(xd, xb, xc, xa, a, b, p),
            }
            if len(symvals) == 1:
                ok_s4 += 1
            # signed sum: pick signs, Dsign = -(sA A + sB B + sC C) then S4=0
            for signs in [(1, 1, 1), (1, 1, -1), (1, -1, 1), (-1, 1, 1)]:
                P = None
                for sg, pt in zip(signs, (A, B, C)):
                    Q = pt if sg == 1 else (pt[0], (-pt[1]) % p)
                    P = ec_add(P, Q, a, p)
                Dn = (P[0], (-P[1]) % p)
                if s4_eval(xa, xb, xc, Dn[0], a, b, p) == 0:
                    ok_s4_zero += 1
        # genuine non-signed quadruple: A+B+C+D != O and no sign combo O
        # use random-ish orbit indices and verify nonzero mostly
        for t in range(1, 11):
            A = pts[(t * 7 + 1) % n]
            B = pts[(t * 13 + 2) % n]
            C = pts[(t * 19 + 4) % n]
            D = pts[(t * 29 + 6) % n]
            # check all 8 sign classes mod overall sign
            hit = False
            for s1 in (1, -1):
                for s2 in (1, -1):
                    for s3 in (1, -1):
                        P = None
                        for sg, pt in zip((s1, s2, s3, 1), (A, B, C, D)):
                            Q = pt if sg == 1 else (pt[0], (-pt[1]) % p)
                            P = ec_add(P, Q, a, p)
                        if P is None:
                            hit = True
            val = s4_eval(A[0], B[0], C[0], D[0], a, b, p)
            if (val == 0) == hit:
                ok_s4_nonzero += 1
        print("  %s: S3 checks=%d, S3 symmetry=%d/%d, S4 pair-symmetry=%d/14, "
              "S4 signed-zero=%d/56, S4 all-sign-class equivalence=%d/10"
              % (fx["name"], ok_bq, ok_sym, sym_total, ok_s4, ok_s4_zero, ok_s4_nonzero))

    print()
    print("=" * 78)
    print("2. No rational small torsion; block translation stabiliser; Frobenius trace")
    for fx in FIXTURES:
        p, a, b, n, G = fx["p"], fx["a"], fx["b"], fx["n"], fx["G"]
        t = p + 1 - n
        assert abs(t) <= 2 * math.isqrt(p) + 1
        assert p % n == (t - 1) % n
        mvals = [2, 3, 4, 5, 6, 7, 8]
        gcds = [math.gcd(m, n) for m in mvals]
        no_tors = []
        for m in mvals:
            # no nonzero rational m-torsion: n prime and gcd(m,n)=1
            no_tors.append(all(ec_mul(m, ptsk, a, p) is not None
                               for ptsk in [ec_mul(k, G, a, p) for k in range(1, 5)]))
        print("  %s: trace t=%d, p mod n=%d, t-1 mod n=%d, gcd(M,n)=%s, [M]P!=O on samples=%s"
              % (fx["name"], t, p % n, (t - 1) % n, gcds, no_tors))

    # block stabiliser on T101 and T211
    for fx in [FIXTURES[0], FIXTURES[1]]:
        p, a, b, n, G = fx["p"], fx["a"], fx["b"], fx["n"], fx["G"]
        pts = ec_orbit(G, n, a, p)
        for M in (2, 3, 4):
            s0 = 1 + M + M * M
            zero_pts = set()
            for j in range(M):
                P = pts[(s0 + j) % n]
                zero_pts.add(P)
                zero_pts.add((P[0], (-P[1]) % p))
            stab = 0
            for sh in range(1, n):
                T = pts[sh]
                shifted = set()
                ok = True
                for P in zero_pts:
                    Q = ec_add(P, T, a, p)
                    if Q is None:
                        ok = False
                        break
                    shifted.add(Q)
                if ok and shifted == zero_pts:
                    stab += 1
            print("  %s block M=%d interval start s0=%d: zero-set size=%d, "
                  "nonzero rational translation stabilisers=%d"
                  % (fx["name"], M, s0, len(zero_pts), stab))

    print()
    print("=" * 78)
    print("3. EDS / division-polynomial identity and product rewrite")
    for fx in [FIXTURES[0], FIXTURES[1]]:
        p, a, b, n, G = fx["p"], fx["a"], fx["b"], fx["n"], fx["G"]
        x, y = G
        psi = PsiAtPoint(x, y, a, b, p)
        pts = ec_orbit(G, n, a, p)
        W = [psi.get(m) for m in range(0, 2 * n)]
        # check W_m zero iff n|m for m in 1..2n-1
        zero_ok = all((W[m] == 0) == (m % n == 0) for m in range(1, 2 * n))
        # identity all k,i in 1..n-1 (T101) or sample (T211)
        all_ok = 0
        total = 0
        ks = range(1, n) if n <= 107 else range(1, n, 2)
        is_ = range(1, n) if n <= 107 else range(1, n, 3)
        for k in ks:
            xk = pts[k][0]
            for i in is_:
                xi = pts[i][0]
                total += 1
                lhs = (xk - xi) % p
                denom = (W[k] * W[k] % p) * (W[i] * W[i] % p) % p
                w_km_i = W[k - i] if k >= i else (-W[i - k]) % p
                rhs = (-W[k + i] * w_km_i) % p
                rhs = rhs * pow(denom, p - 2, p) % p
                if lhs == rhs:
                    all_ok += 1
        # product rewrite on sample intervals
        prod_ok = 0
        prod_total = 0
        for k in range(7, min(n - 10, 30), 3):
            xk = pts[k][0]
            for L in (2, 3, 5):
                I = list(range(1, L + 1))
                # avoid i = n-k etc is fine; denominators W_i, W_k nonzero
                direct = 1
                for i in I:
                    direct = direct * (xk - pts[i][0]) % p
                rhs = pow(-1, L, p)
                denom = pow(W[k], 2 * L, p)
                for i in I:
                    denom = denom * pow(W[i], 2, p) % p
                num = 1
                for i in I:
                    num = num * W[k + i] % p * W[k - i] % p
                rhs = rhs * num % p * pow(denom, p - 2, p) % p
                prod_total += 1
                if direct == rhs:
                    prod_ok += 1
        # W_k distinctness / not x-only
        Wvals = W[1:n]
        distinct_W = len(set(Wvals))
        eq_neg = sum(1 for k in range(1, (n + 1) // 2) if W[k] == W[n - k])
        print("  %s: W zero-locus ok=%s, x-difference EDS identity=%d/%d, "
              "product rewrite=%d/%d, distinct W_1..W_{n-1}=%d/%d, "
              "W_k==W_{n-k} pairs=%d"
              % (fx["name"], zero_ok, all_ok, total, prod_ok, prod_total,
                 distinct_W, n - 1, eq_neg))

    print()
    print("=" * 78)
    print("4. Weil reciprocity pairing is a tautological zero-divisor identity")
    for fx in FIXTURES:
        p, a, b, n, G = fx["p"], fx["a"], fx["b"], fx["n"], fx["G"]
        pts = ec_orbit(G, n, a, p)
        ok = 0
        total = 0
        for k in (11, 37) if n > 100 else (11,):
            Q = pts[k]
            xq = Q[0]
            for L in (2, 3, 4):
                I = list(range(1, L + 1))
                h = 1
                for i in I:
                    h = h * (xq - pts[i][0]) % p
                # f_Q(div h): product over zeros (+-iG) of x(P)-xq
                left = 1
                for i in I:
                    left = left * (pts[i][0] - xq) % p
                    left = left * (pts[i][0] - xq) % p
                total += 1
                if left == h * h % p:
                    ok += 1
        print("  %s: f_Q(div h_I)=h_I(Q)^2 exact=%d/%d (both sides equal h_I(Q)^2)"
              % (fx["name"], ok, total))

    print()
    print("=" * 78)
    print("5. Three-level S4 product, signed sums, materialised degrees, tensor rank")
    for fx in [FIXTURES[0], FIXTURES[1], FIXTURES[2]]:
        p, a, b, n, G = fx["p"], fx["a"], fx["b"], fx["n"], fx["G"]
        pts = ec_orbit(G, n, a, p)
        maxM = 4 if n > 300 else 3
        for M in range(2, maxM + 1):
            if M ** 3 + M * M + M >= n:
                continue
            s0 = 1 + M + M * M
            Xs = [pts[(1 + aa) % n][0] for aa in range(M)]
            Ys = [pts[(M * (bb + 1)) % n][0] for bb in range(M)]
            Zs = [pts[(M * M * (cc + 1)) % n][0] for cc in range(M)]
            # brute signed triple-sum target set (x coordinates of sign combos)
            signed_x = set()
            for aa in range(M):
                A = pts[(1 + aa) % n]
                for bb in range(M):
                    B = pts[(M * (bb + 1)) % n]
                    for cc in range(M):
                        C = pts[(M * M * (cc + 1)) % n]
                        for s1 in (1, -1):
                            for s2 in (1, -1):
                                for s3 in (1, -1):
                                    P = None
                                    for sg, pt in ((s1, A), (s2, B), (s3, C)):
                                        Q = pt if sg == 1 else (pt[0], (-pt[1]) % p)
                                        P = ec_add(P, Q, a, p)
                                    if P is not None:
                                        signed_x.add(P[0])
            # targets: plus interval points (in S), some signed extras, random orbit points
            plus_x = {pts[(s0 + aa + M * bb + M * M * cc) % n][0]
                      for aa in range(M) for bb in range(M) for cc in range(M)}
            test_targets = list(plus_x)[:4] + list(signed_x)[:4]
            # add some orbit targets outside signed_x
            extra = [pts[k][0] for k in range(1, min(n, 12)) if pts[k][0] not in signed_x]
            test_targets += extra[:4]
            ok_zero = 0
            for alpha in test_targets:
                prodS4 = 1
                for X in Xs:
                    for Y in Ys:
                        for Z in Zs:
                            prodS4 = prodS4 * s4_eval(X, Y, Z, alpha, a, b, p) % p
                expect_zero = alpha in signed_x
                if (prodS4 == 0) == expect_zero:
                    ok_zero += 1
            # materialised pair objects R_BC and E_BC(alpha,Z)
            # pair sums x(B_b + C_c) = x(M*(b+1 + M*(c+1))G), M^2 table
            pair_x = []
            for bb in range(M):
                B = pts[(M * (bb + 1)) % n]
                for cc in range(M):
                    C = pts[(M * M * (cc + 1)) % n]
                    P = ec_add(B, C, a, p)
                    if P is not None:
                        pair_x.append(P[0])
            R_BC = product_tree([[(-r) % p, 1] for r in pair_x], p)
            # pick generic alpha not in signed_x and not zero of denominators
            alpha0 = next(alpha for alpha in [x_of(pts[k]) for k in range(5, n)]
                          if alpha not in signed_x and alpha is not None)
            E_factors = []
            # q(alpha,Z;x) = S3(alpha,Z,x) as poly in Z (quadratic)
            for xbc in pair_x:
                # s3_coeffs(X=alpha, Y=xbc, U=Z) gives quadratic in Z
                E_factors.append(s3_coeffs(alpha0, xbc, a, b, p))
            E_BC = product_tree(E_factors, p)
            # count nonzero coefficients
            nz_R = sum(1 for c in R_BC if c != 0)
            nz_E = sum(1 for c in E_BC if c != 0)
            # flattening rank of T_{a,(b,c)} = S4(X_a,Y_b,Z_c,alpha0)
            if M <= 4:
                rows = []
                for X in Xs:
                    row = []
                    for Y in Ys:
                        for Z in Zs:
                            row.append(s4_eval(X, Y, Z, alpha0, a, b, p))
                    rows.append(row)
                rk = rank_mod(rows, p)
            else:
                rk = None
            print("  %s M=%d L=%d: S4 zero-set matches signed sums %d/%d; "
                  "table M^2=%d; deg R_BC=%d nz=%d/%d; deg E_BC=%d nz=%d/%d; "
                  "flattening rank=%s (M=%d, bound<=5)"
                  % (fx["name"], M, M ** 3, ok_zero, len(test_targets), len(pair_x),
                     len(R_BC) - 1, nz_R, len(R_BC), len(E_BC) - 1, nz_E, len(E_BC),
                     rk, M))

    # tenstor flatten rank at M=6 on T1009 (alpha generic)
    fx = FIXTURES[2]
    p, a, b, n, G = fx["p"], fx["a"], fx["b"], fx["n"], fx["G"]
    pts = ec_orbit(G, n, a, p)
    M = 6
    if M ** 3 + M * M + M < n:
        s0 = 1 + M + M * M
        Xs = [pts[(1 + aa) % n][0] for aa in range(M)]
        Ys = [pts[(M * (bb + 1)) % n][0] for bb in range(M)]
        Zs = [pts[(M * M * (cc + 1)) % n][0] for cc in range(M)]
        alpha0 = pts[5][0]
        rows = []
        for X in Xs:
            row = []
            for Y in Ys:
                for Z in Zs:
                    row.append(s4_eval(X, Y, Z, alpha0, a, b, p))
            rows.append(row)
        rk = rank_mod(rows, p)
        print("  T1009 M=6 tensor flattening rank (rows a, cols (b,c)) = %d "
              "(degree<=4 in X => rank<=5; still M^3=%d entries)" % (rk, M ** 3))

    print()
    print("=" * 78)
    print("Summary / scope:")
    print("- All identities/checks above are exact finite-field toy computations.")
    print("- No non-materialised O~(M) evaluator was found or tested as existing:")
    print("  theta/Kummer products need rational M-torsion/degree-M isogeny (absent);")
    print("  EDS rewrite needs unknown-index window W_{k+-i}; Weil reciprocity is a")
    print("  tautology; iterated/S4 resultants materialise degree M^2 intermediates;")
    print("  low flattening rank of S4 does not collapse product-of-entries.")
    print("- No O(n^(1/3)) ECDLP claim; cryptographic-scale constants not addressed.")

if __name__ == "__main__":
    main()
