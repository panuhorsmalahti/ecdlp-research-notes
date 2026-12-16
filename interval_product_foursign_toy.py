#!/usr/bin/env python3
"""
interval_product_foursign_toy.py

Tiny exact mod-p checks for INTERVAL_PRODUCT_FOURSIGN_OPTION.md.
Tests (T101 M=2,3; T1009 M=4):
  1. Orbit signed x-value sets: four-sign (14/39/84) vs E_BC double-sign
     (11/31/69), plus the plus-interval roots.
  2. Corrected four-sign product/norm identities:
       F_BC4(alpha,Z) = prod_{b,c} S4(Z,Y_b,Z_c,alpha)
                     = C_nondeg * S4(Z,Y_*,Z_*,alpha) * E^+ * E^-
                     = F0(Z,alpha) * Res_U(S3(Z,alpha,U), P_BC(U)),
       P_BC(U) = prod_{b,c} S3(Y_b,Z_c,U),
       T4(alpha) = prod_{a,b,c} S4(X_a,Y_b,Z_c,alpha)
                 = Res_Z(h_A, F_BC4(alpha,Z)).
  3. Zero/nonzero controls, including alpha=x(3G) where T4=0 but E_BC
     resultant is nonzero, and full-orbit zero-set comparisons.
  4. Compressed (no M^2 table stored) evaluator:
       T4(alpha) = prod_a (X_a-alpha)^(4M^2) * P_BC(u_a+) * P_BC(u_a-),
       P_BC(u) = Res_Z(h_C(Z), prod_b S3(Y_b,u,Z)),
     where u_a+- are the two roots of S3(X_a,alpha,U)=0; tested against
     direct T4 on all orbit targets.
  5. Correct two-branch translation norm identity; counterexample to the old
     false one-branch product-tree recursion; symmetric-interval consequence.
All arithmetic is exact mod p. No existing files modified. No solver or
O(n^(1/3)) claim.
"""

import math
import sys
import time

# ---------------------------------------------------------------------------
# Basic field / polynomial helpers (low-to-high coefficient lists)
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

def eval_poly(f, x, p):
    v = 0
    for c in reversed(f):
        v = (v * x + c) % p
    return v

def poly_interp_0_to_d(vals, p):
    """Interpolate degree <= d polynomial from values at 0..d."""
    f = []
    for i, val in enumerate(vals):
        num = [1]
        den = 1
        for j in range(len(vals)):
            if j == i:
                continue
            num = pmul(num, [(-j) % p, 1], p)
            den = den * (i - j) % p
        scale = val * pow(den % p, p - 2, p) % p
        f = padd(f, [(c * scale) % p for c in num], p)
    return trim(f, p)

def linear_poly(r, p):
    return [(-r) % p, 1]

# ---------------------------------------------------------------------------
# Elliptic curve arithmetic and Tonelli-Shanks square root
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
    cur = G
    for k in range(1, n):
        pts[k] = cur
        cur = ec_add(cur, G, a, p)
    assert cur is None
    return pts

def tonelli(n, p):
    n %= p
    if n == 0:
        return 0
    if pow(n, (p - 1) // 2, p) != 1:
        return None
    if p % 4 == 3:
        return pow(n, (p + 1) // 4, p)
    q, s = p - 1, 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m, c, t, r = s, pow(z, q, p), pow(n, q, p), pow(n, (q + 1) // 2, p)
    while t != 1:
        i, tt = 1, t * t % p
        while tt != 1:
            tt = tt * tt % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m, c, t, r = i, b * b % p, t * (b * b % p) % p, r * b % p
    return r

# ---------------------------------------------------------------------------
# S3 (Kummer / biquadratic) and projective S4
# ---------------------------------------------------------------------------

def s3_coeffs(X, Y, a, b, p):
    """S3(X,Y,U) = F2 + F1 U + F0 U^2, low-to-high list."""
    F0 = ((X - Y) * (X - Y)) % p
    F1 = (-2 * ((X + Y) * (X * Y + a) + 2 * b)) % p
    F2 = ((X * Y - a) * (X * Y - a) - 4 * b * (X + Y)) % p
    return [F2, F1, F0]

def s3_eval(X, Y, U, a, b, p):
    c = s3_coeffs(X, Y, a, b, p)
    return (c[0] + c[1] * U + c[2] * U * U) % p

def quad_resultant_fixed(f, g, p):
    """Fixed-degree binary-quadratic resultant (homogeneous S4)."""
    f0, f1, f2 = (f + [0, 0, 0])[:3]
    g0, g1, g2 = (g + [0, 0, 0])[:3]
    M = [
        [f2, f1, f0, 0],
        [0, f2, f1, f0],
        [g2, g1, g0, 0],
        [0, g2, g1, g0],
    ]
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

# ---------------------------------------------------------------------------
# Cases
# ---------------------------------------------------------------------------

CASES = [
    {"name": "T101", "p": 101, "a": 59, "b": 6, "n": 107, "G": (78, 4), "M": 2},
    {"name": "T101", "p": 101, "a": 59, "b": 6, "n": 107, "G": (78, 4), "M": 3},
    {"name": "T1009", "p": 1009, "a": 1, "b": 14, "n": 1013, "G": (0, 425), "M": 4},
]

def main():
    t_start = time.time()
    print("interval_product_foursign_toy: exact four-sign interval-product checks")
    print("Scope: ordinary prime-field y^2=x^3+a x+b, prime order n; exact mod-p.")
    print("No existing files modified; no O(n^(1/3)) or solver claim.")
    print()

    summary_rows = []
    for case in CASES:
        name = case["name"]
        p, a, b, n, G, M = (case[k] for k in ("p", "a", "b", "n", "G", "M"))
        pts = ec_orbit(G, n, a, p)
        L = M ** 3
        s0 = 1 + M + M * M
        assert M ** 3 + M * M + M < n
        print("=" * 78)
        print("Case %s M=%d L=M^3=%d s0=%d" % (name, M, L, s0))

        Xs = [pts[(1 + aa) % n][0] for aa in range(M)]
        Ys = [pts[(M * (bb + 1)) % n][0] for bb in range(M)]
        Zs = [pts[(M * M * (cc + 1)) % n][0] for cc in range(M)]
        idxA = [1 + aa for aa in range(M)]
        idxB = [M * (bb + 1) for bb in range(M)]
        idxC = [M * M * (cc + 1) for cc in range(M)]

        def xidx(t):
            t %= n
            if t == 0:
                return None
            return pts[min(t, n - t)][0]

        four_set, double_set, plus_set = set(), set(), set()
        for aa in range(M):
            ai = idxA[aa]
            for bb in range(M):
                bi = idxB[bb]
                for cc in range(M):
                    ci = idxC[cc]
                    for s1 in (1, -1):
                        for s2 in (1, -1):
                            for s3 in (1, -1):
                                x = xidx(s1 * ai + s2 * bi + s3 * ci)
                                if x is not None:
                                    four_set.add(x)
                    for sg in (1, -1):
                        x = xidx(ai + sg * (bi + ci))
                        if x is not None:
                            double_set.add(x)
                    x = xidx(ai + bi + ci)
                    if x is not None:
                        plus_set.add(x)
        print("  orbit sets: plus-interval x-values=%d (L=%d); four-sign=%d; "
              "E_BC double-sign=%d; four-minus-double=%d; double-not-in-four=%d"
              % (len(plus_set), L, len(four_set), len(double_set),
                 len(four_set - double_set), len(double_set - four_set)))
        assert len(plus_set) == L and len(double_set - four_set) == 0

        # Pair tables (two branches); exactly one degenerate pair Y=Z at (M-1,0)
        pair_plus, pair_minus, deg_pos = [], [], []
        for bb in range(M):
            B = pts[idxB[bb]]
            for cc in range(M):
                C = pts[idxC[cc]]
                P = ec_add(B, C, a, p)
                Q = ec_add(B, (C[0], (-C[1]) % p), a, p)
                pair_plus.append(None if P is None else P[0])
                pair_minus.append(None if Q is None else Q[0])
                if Q is None:
                    deg_pos.append((bb, cc))
        assert pair_plus.count(None) == 0
        assert deg_pos == [(M - 1, 0)] and pair_minus.count(None) == 1
        deg_idx = (M - 1) * M
        assert Ys[M - 1] == Zs[0] and pair_plus[deg_idx] is not None
        print("  pair tables: plus finite=%d, minus finite=%d, degenerate pair="
              "(b=M-1,c=0) with B_{M-1}=C_0=[M^2]G; x(B-C)=infinity"
              % (sum(x is not None for x in pair_plus),
                 sum(x is not None for x in pair_minus)))

        hA = product_tree([linear_poly(x, p) for x in Xs], p)
        hC = product_tree([linear_poly(z, p) for z in Zs], p)
        PBC = product_tree([s3_coeffs(Ys[bb], Zs[cc], a, b, p)
                            for bb in range(M) for cc in range(M)], p)
        D = len(PBC) - 1
        assert D == 2 * M * M - 1
        print("  P_BC(U) affine degree=%d (=2M^2-1 due one linear factor), nz=%d/%d"
              % (D, sum(1 for c in PBC if c), len(PBC)))

        # Generic non-root target for representation measurements
        alpha0 = next(pts[k][0] for k in range(5, n)
                      if pts[k][0] not in four_set)
        EBC = product_tree([s3_coeffs(alpha0, xp, a, b, p)
                            for xp in pair_plus], p)
        Eplus = product_tree([s3_coeffs(alpha0, pair_plus[i], a, b, p)
                              for i in range(M * M) if i != deg_idx], p)
        Eminus = product_tree([s3_coeffs(alpha0, pair_minus[i], a, b, p)
                               for i in range(M * M) if i != deg_idx], p)
        S4deg = poly_interp_0_to_d(
            [s4_eval(z, Ys[M - 1], Zs[0], alpha0, a, b, p) for z in range(5)], p)
        Ffac = [poly_interp_0_to_d(
                    [s4_eval(z, Ys[bb], Zs[cc], alpha0, a, b, p) for z in range(5)], p)
                for bb in range(M) for cc in range(M)]
        FBC = product_tree(Ffac, p)
        Cnon = 1
        for bb in range(M):
            for cc in range(M):
                if (bb, cc) != (M - 1, 0):
                    Cnon = Cnon * pow((Ys[bb] - Zs[cc]) % p, 4, p) % p
        alt = pmul(pmul(Eplus, Eminus, p), S4deg, p)
        alt = [(c * Cnon) % p for c in alt]
        ok_poly = trim(FBC, p) == trim(alt, p)
        print("  representation at generic alpha: deg E_BC=%d nz=%d; deg E+=%d, "
              "deg E-=%d, deg S4deg=%d; deg F_BC4=%d nz=%d/%d "
              "(symbolic bidegree dense ~(%d)^2)"
              % (len(EBC) - 1, sum(1 for c in EBC if c),
                 len(Eplus) - 1, len(Eminus) - 1, len(S4deg) - 1,
                 len(FBC) - 1, sum(1 for c in FBC if c), len(FBC),
                 4 * M * M + 1))
        print("  identity F_BC4 = C_nondeg * S4(Z,Y*,Y*,alpha) * E+ * E- : %s"
              % ok_poly)
        assert ok_poly
        assert len(FBC) - 1 == 4 * M * M

        # P_BC(u) via two-level resultant Res_Z(h_C, prod_b S3(Y_b,u,Z))
        def PBC_via(u):
            EB = product_tree([s3_coeffs(Ys[bb], u, a, b, p)
                               for bb in range(M)], p)
            return resultant(hC, EB, p)

        ok_pbc = 0
        u_tests = [pts[k][0] for k in (3, 5, 11)]
        for u in u_tests:
            v1 = PBC_via(u)
            v2 = eval_poly(PBC, u, p)
            ok_pbc += int(v1 == v2)
        print("  P_BC(u)=Res_Z(h_C,prod_b S3(Y_b,u,Z)) checks: %d/%d"
              % (ok_pbc, len(u_tests)))
        assert ok_pbc == len(u_tests)

        # F_BC4(alpha,X_a)=F0(X_a,alpha)*Res_U(S3(X_a,alpha,U),P_BC)
        ok_fac = 0
        tot_fac = 0
        for al in (pts[3][0], alpha0):
            for xa in Xs:
                direct = 1
                for bb in range(M):
                    for cc in range(M):
                        direct = direct * s4_eval(xa, Ys[bb], Zs[cc], al, a, b, p) % p
                Bc = s3_coeffs(xa, al, a, b, p)
                F0 = ((xa - al) * (xa - al)) % p
                val = F0 * resultant(Bc, PBC, p) % p
                ok_fac += int(direct == val)
                tot_fac += 1
        print("  F_BC4(alpha,X_a)=F0(X_a,alpha)*Res_U(S3(X_a,alpha,U),P_BC): %d/%d"
              % (ok_fac, tot_fac))
        assert ok_fac == tot_fac

        def T4_direct(al):
            v = 1
            for xa in Xs:
                for bb in range(M):
                    for cc in range(M):
                        v = v * s4_eval(xa, Ys[bb], Zs[cc], al, a, b, p) % p
            return v

        def T4_fast(al):
            v = 1
            for xa in Xs:
                Bc = s3_coeffs(xa, al, a, b, p)
                F0 = ((xa - al) * (xa - al)) % p
                v = v * F0 % p * resultant(Bc, PBC, p) % p
            return v

        def T4_compressed(al):
            """No P_BC stored: roots of S3(X_a,alpha,U) + two-level P_BC(u)."""
            v = 1
            for xa in Xs:
                F0 = ((xa - al) * (xa - al)) % p
                if F0 == 0:
                    return 0
                c = s3_coeffs(xa, al, a, b, p)
                disc = (c[1] * c[1] - 4 * c[2] * c[0]) % p
                sq = tonelli(disc, p)
                assert sq is not None
                inv2 = pow(2 * c[2], p - 2, p)
                roots = [((-c[1] + sg * sq) * inv2) % p for sg in (1, -1)]
                for u in roots:
                    v = v * PBC_via(u) % p
                # F0*Res_U(S3,P_BC)=F0^(D+1)*prod PBC(u) and D+1=2M^2
                v = v * pow(F0, 2 * M * M, p) % p
            return v

        def EBC_res(al):
            E = product_tree([s3_coeffs(al, xp, a, b, p)
                              for xp in pair_plus], p)
            return resultant(hA, E, p)

        # Zero/nonzero controls
        k_miss = 3                      # x(3G): in four-set, not in double-set
        k_both = s0 % n                 # plus-interval root: in four and double
        al_miss, al_both, al_gen = pts[k_miss][0], pts[k_both][0], alpha0
        assert al_miss in four_set and al_miss not in double_set
        assert al_both in four_set and al_both in double_set
        assert al_gen not in four_set and al_gen not in double_set
        print("  controls:")
        for label, al in (("missing-four-root x(3G)", al_miss),
                          ("plus-interval root", al_both),
                          ("generic nonzero", al_gen)):
            d = T4_direct(al)
            f = T4_fast(al)
            comp = T4_compressed(al)
            e = EBC_res(al)
            print("    %-25s alpha=%-4d in4=%-5s inD=%-5s T4_direct=%-4d "
                  "T4_fast=%-4d T4_comp=%-4d ResEBC=%-4d"
                  % (label, al, al in four_set, al in double_set, d, f, comp, e))
            assert d == f == comp
        assert T4_fast(al_miss) == 0 and EBC_res(al_miss) != 0
        assert T4_fast(al_both) == 0 and EBC_res(al_both) == 0
        assert T4_fast(al_gen) != 0 and EBC_res(al_gen) != 0

        # Full-orbit zero-set comparisons + compressed exact value check
        mism_four = mism_double = mism_comp = 0
        comp_calls = 0
        for k in range(1, n):
            al = pts[k][0]
            tf = T4_fast(al)
            tc = T4_compressed(al)
            if tc != tf:
                mism_comp += 1
            if (tf == 0) != (al in four_set):
                mism_four += 1
            # E_BC resultant value via prod_{a,b,c} S3(x_a,x_bc^+,al)
            ebc = 1
            for xa in Xs:
                for xp in pair_plus:
                    ebc = ebc * s3_eval(xa, xp, al, a, b, p) % p
            if (ebc == 0) != (al in double_set):
                mism_double += 1
            comp_calls += 2 * M
        print("  full orbit k=1..%d: T4 zero-set mismatches vs four-set=%d; "
              "E_BC zero-set mismatches vs double-set=%d; "
              "compressed-vs-fast value mismatches=%d "
              "(orbit targets in four\\double=%d)"
              % (n - 1, mism_four, mism_double, mism_comp,
                 2 * len(four_set - double_set)))
        assert mism_four == 0 and mism_double == 0 and mism_comp == 0

        # Cost / representation accounting row
        print("  cost accounting: setup/streamed space O~(M) in compressed form "
              "(h_C deg M, no M^2 table); compressed target calls 2M=%d "
              "P_BC evaluations, each build deg-2M E_B and resultant with deg-M "
              "h_C => O~(M^2) target time; materialised F_BC4 has deg 4M^2=%d "
              "(nz=%d) and pair table ~2M^2=%d entries"
              % (2 * M, len(FBC) - 1, sum(1 for c in FBC if c), 2 * M * M))
        summary_rows.append((name, M, L, len(four_set), len(double_set),
                             len(FBC) - 1, 2 * M * M - 1, mism_comp))

    # -----------------------------------------------------------------------
    # Two-branch translation norm tests
    # -----------------------------------------------------------------------
    print("=" * 78)
    print("Two-branch translation norm / product-tree recursion")
    fx = CASES[-1]
    p, a, b, n, G, M = (fx[k] for k in ("p", "a", "b", "n", "G", "M"))
    pts = ec_orbit(G, n, a, p)

    def xidx(t):
        t %= n
        return None if t == 0 else pts[min(t, n - t)][0]

    def F_direct(J, alpha):
        v = 1
        for j in J:
            x = xidx(j)
            if x is None:
                return 0
            v = v * (alpha - x) % p
        return v

    # Old false one-branch recursion counterexample: T1009 K=2 k=7 [1,5)
    al = pts[7][0]
    left = F_direct(range(1, 5), al)
    right = F_direct(range(1, 3), al) * F_direct(range(1, 3), pts[5][0]) % p
    print("  false one-branch recursion T1009 K=2 k=7: F_[1,5)(alpha)=%d, "
          "F_[1,3)(alpha)*F_[1,3)(x(Q-2G))=%d, equal=%s"
          % (left, right, left == right))
    assert left == 353 and right == 209 and left != right

    # Correct norm identity (1) on T1009 and T101: I={1,2,3}, T=5
    for fx2 in (CASES[0], CASES[-1]):
        p2, a2, b2, n2, G2 = (fx2[k] for k in ("p", "a", "b", "n", "G"))
        pts2 = ec_orbit(G2, n2, a2, p2)
        I = [1, 2, 3]
        T = 5
        alpha = pts2[37][0]
        xT = pts2[T][0]
        hI = product_tree([linear_poly(pts2[i][0], p2) for i in I], p2)
        lhs = 1
        for i in I:
            lhs = lhs * (alpha - xidx_pts(pts2, n2, i + T)) % p2
            lhs = lhs * (alpha - xidx_pts(pts2, n2, i - T)) % p2
        # q(alpha,Z;xT)=S3(alpha,xT,Z) as quadratic in Z
        qZ = s3_coeffs(alpha, xT, a2, b2, p2)
        F0Z = [xT * xT % p2, (-2 * xT) % p2, 1]
        rhs = resultant(hI, qZ, p2) * pow(resultant(hI, F0Z, p2), p2 - 2, p2) % p2
        print("  norm identity %s I={1,2,3} T=5 alpha=x(37G): LHS=%d RHS=%d equal=%s"
              % (fx2["name"], lhs, rhs, lhs == rhs))
        assert lhs == rhs

    # Symmetric odd interval consequence: I={1,2}, T=3 -> N*center=F_[1,5]
    alpha = pts[37][0]
    xT = pts[3][0]
    hI = product_tree([linear_poly(pts[i][0], p) for i in (1, 2)], p)
    qZ = s3_coeffs(alpha, xT, a, b, p)
    F0Z = [xT * xT % p, (-2 * xT) % p, 1]
    N = resultant(hI, qZ, p) * pow(resultant(hI, F0Z, p), p - 2, p) % p
    two_branch = F_direct((1, 2), alpha) * F_direct((4, 5), alpha) % p
    sym_interval = (alpha - xT) % p * N % p
    full = F_direct(range(1, 6), alpha)
    print("  two-branch check I={1,2} T=3: N=%d F_[1,2]*F_[4,5]=%d equal=%s; "
          "(alpha-x(3G))*N=F_[1,5]=%d equal=%s"
          % (N, two_branch, N == two_branch, sym_interval, sym_interval == full))
    assert N == two_branch and sym_interval == full

    print()
    print("=" * 78)
    print("Summary rows (name,M,L,four_x,E_BC_double_x,degF_BC4,P_BC_deg,"
          "compressed_mismatch):")
    for row in summary_rows:
        print("  ", row)
    print("Verdict: corrected four-sign resultant/norm identity is exact; the")
    print("streaming/resultant evaluator avoids storing an M^2 table (O~(M)")
    print("setup and space) but still costs O~(M^2)=O~(L^(2/3)) per target,")
    print("worse than the two-level BDFLS O~(L^(1/2)); materialised form still")
    print("has Theta(M^2) coefficients. Two-branch translation norm replaces")
    print("the false one-branch recursion; no improved recursion beyond BDFLS.")
    print("No O(n^(1/3)) ECDLP/algorithm claim. Runtime %.3f s." % (time.time() - t_start))

def xidx_pts(pts, n, t):
    t %= n
    return None if t == 0 else pts[min(t, n - t)][0]

if __name__ == "__main__":
    main()
