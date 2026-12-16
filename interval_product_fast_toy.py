#!/usr/bin/env python3
"""
interval_product_fast_toy.py

Small exact toy for Direction 1 of CODEX_NEXT_IDEAS.md:
fast evaluation of elliptic interval products

    F_I(X) = prod_{i in I} (X - x([i]G))

on ordinary prime-field curves.

Compared on the same consecutive shifted interval S = [s0, s0+M^3-1],
s0 = 1+M+M^2, with M = 2..8 where the interval fits below n:

  1. direct product (streaming / precomputed orbit), O(L) target work;
  2. two-level Bernstein--De Feo--Leroux--Smith evaluator (elliptic resultant
     with an index system), O~(sqrt L) target work and O~(sqrt L) memory;
  3. natural three-level nested resultant on i = 1 + a + M b + M^2 c,
     a,b,c in [0,M-1].  It necessarily produces both signs A +/- (B+C);
     exact check is against the double-sign product.  Its fixed-target
     intermediate E_{BC}(alpha,Z) has degree 2 M^2 in Z.

Also measured:
  * exact product-tree / resultant / translation identities;
  * dense bivariate intermediate T1(V,W)=prod_a S4(x_Aa,V,W,alpha) via
    exact interpolation (for T1009, M=2..8), confirming Theta(M^2) terms;
  * operation counts (schoolbook polynomial arithmetic) and a clearly labelled
    fast-polynomial work proxy;
  * preprocessing / target-dependent split, peak coefficient storage, and
    explicit M^2-table accounting.

No algorithm claim is made.  All arithmetic is exact mod p.
"""

import math
import random
import sys

# ---------------------------------------------------------------------------
# Field / polynomial arithmetic, with an operation counter.
# One "op" is one scalar multiplication or addition/subtraction in F_p inside
# polynomial routines or direct root products.  Inversions are not counted in
# detail (they are negligible at these toy sizes / log p factors).
# ---------------------------------------------------------------------------

MOD = 0
OPS = 0


def bump(n):
    global OPS
    OPS += n


def trim(f):
    f = list(f)
    while f and f[-1] % MOD == 0:
        f.pop()
    return [c % MOD for c in f]


def psub(a, b, sign=1):
    """a + sign*b, lists low-to-high, mod MOD."""
    n = max(len(a), len(b))
    out = [0] * n
    bump(n)
    for i in range(n):
        av = a[i] if i < len(a) else 0
        bv = b[i] if i < len(b) else 0
        out[i] = (av + sign * bv) % MOD
    return trim(out)


def pmul(a, b):
    if not a or not b:
        return []
    res = [0] * (len(a) + len(b) - 1)
    bump(2 * len(a) * len(b))
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                res[i + j] = (res[i + j] + ai * bj) % MOD
    return trim(res)


def pscale(a, c):
    c %= MOD
    bump(len(a))
    return trim([(x * c) % MOD for x in a])


def pdivmod(f, g):
    """Division mod MOD; returns (q, r)."""
    f = trim(f)
    g = trim(g)
    if not g:
        raise ZeroDivisionError
    if len(f) < len(g):
        return [], f
    inv_lc = pow(g[-1], MOD - 2, MOD)
    r = f[:]
    dg = len(g) - 1
    q = [0] * (len(f) - len(g) + 1)
    while r and len(r) - 1 >= dg:
        shift = len(r) - 1 - dg
        coef = r[-1] * inv_lc % MOD
        q[shift] = coef
        if coef:
            for j in range(len(g)):
                r[shift + j] = (r[shift + j] - coef * g[j]) % MOD
            bump(2 * len(g))
        while r and r[-1] == 0:
            r.pop()
    return trim(q), trim(r)


def pmod(f, g):
    return pdivmod(f, g)[1]


def resultant(f, g):
    """Exact resultant Res(f,g) over F_p via Euclidean recursion."""
    f = trim(f)
    g = trim(g)
    if not f or not g:
        return 0
    m = len(f) - 1
    n = len(g) - 1
    if n == 0:
        return pow(g[0], m, MOD)
    if m == 0:
        return pow(f[0], n, MOD)
    if m < n:
        v = resultant(g, f)
        if (m * n) & 1:
            v = (-v) % MOD
        return v % MOD
    r = pmod(f, g)
    if not r:
        return 0
    d = len(r) - 1
    val = pow(g[-1], m - d, MOD) * resultant(g, r) % MOD
    # powering lc(g) is a small number of field multiplications
    bump(max(1, m - d))
    if (m * n) & 1:
        val = (-val) % MOD
    return val % MOD


def product_tree(polys):
    """Balanced schoolbook product tree; returns (poly, peak_live_coeffs).

    Levels are discarded as we go up, so peak live coefficient storage is the
    largest total length of one level (plus the final output).
    """
    if not polys:
        return [1], 1
    level = [trim(q) for q in polys]
    peak = sum(len(q) for q in level)
    while len(level) > 1:
        nxt = []
        for i in range(0, len(level), 2):
            if i + 1 < len(level):
                nxt.append(pmul(level[i], level[i + 1]))
            else:
                nxt.append(level[i])
        level = nxt
        live = sum(len(q) for q in level)
        if live > peak:
            peak = live
    return level[0], peak


def poly_from_roots(roots):
    return product_tree([[(-r) % MOD, 1] for r in roots])


# ---------------------------------------------------------------------------
# Elliptic curve arithmetic and small number theory
# ---------------------------------------------------------------------------

def is_prime(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


def legendre(a, p):
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


def sqrt_mod(a, p):
    """Tonelli-Shanks; returns a square root mod prime p or None."""
    a %= p
    if a == 0:
        return 0
    if legendre(a, p) != 1:
        return None
    if p % 4 == 3:
        return pow(a, (p + 1) // 4, p)
    q = p - 1
    s = 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while legendre(z, p) != -1:
        z += 1
    m = s
    c = pow(z, q, p)
    t = pow(a, q, p)
    r = pow(a, (q + 1) // 2, p)
    while t != 1:
        i = 1
        t2 = t * t % p
        while t2 != 1:
            t2 = t2 * t2 % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m = i
        c = b * b % p
        t = t * c % p
        r = r * b % p
    return r


def ec_neg(P, p):
    if P is None:
        return None
    return (P[0], (-P[1]) % p)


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
        lam = ((3 * x1 * x1 + a) % p) * pow((2 * y1) % p, p - 2, p) % p
    else:
        lam = (y2 - y1) % p * pow((x2 - x1) % p, p - 2, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_mul(k, P, p, a):
    if k < 0:
        return ec_mul(-k, ec_neg(P, p), p, a)
    R = None
    Q = P
    while k:
        if k & 1:
            R = ec_add(R, Q, p, a)
        Q = ec_add(Q, Q, p, a)
        k >>= 1
    return R


def count_points(p, a, b):
    cnt = 1  # infinity
    for x in range(p):
        rhs = (x * x * x + a * x + b) % p
        cnt += 1 + legendre(rhs, p)
    return cnt


def find_point_on_curve(p, a, b):
    for x in range(p):
        rhs = (x * x * x + a * x + b) % p
        y = sqrt_mod(rhs, p)
        if y is not None:
            return (x, y)
    return None


def generate_independent_curve(seed=20261215, p_start=1013):
    """Deterministic search for an ordinary prime-order curve (new fixture)."""
    rng = random.Random(seed)
    p = p_start
    while not is_prime(p):
        p += 1
    attempts = 0
    while True:
        attempts += 1
        a = rng.randrange(0, p)
        b = rng.randrange(1, p)
        if (4 * a * a * a + 27 * b * b) % p == 0:
            continue
        n = count_points(p, a, b)
        if n > 600 and is_prime(n):
            P = find_point_on_curve(p, a, b)
            if P is not None and ec_mul(n, P, p, a) is None:
                return {
                    "name": "GEN%d" % attempts,
                    "p": p, "a": a, "b": b, "n": n,
                    "G": P, "seed": seed, "attempts": attempts,
                }


# ---------------------------------------------------------------------------
# Biquadratic (S3) polynomials for y^2 = x^3 + a x + b
#
# S3(X,Y,U) = F0(X,Y) U^2 + F1(X,Y) U + F2(X,Y)
#           = F0(X,Y) (U - x(P+Q))(U - x(P-Q))
# for x(P)=X, x(Q)=Y.
# ---------------------------------------------------------------------------

def F_polys_Z(x, p, a, b):
    """F0(Z,x), F1(Z,x), F2(Z,x) as coefficient lists in Z (low-to-high)."""
    x %= p
    F0 = [(x * x) % p, (-2 * x) % p, 1]
    F1 = [(-2 * (a * x + 2 * b)) % p,
          (-2 * (x * x + a)) % p,
          (-2 * x) % p]
    F2 = [(a * a - 4 * b * x) % p,
          (-2 * a * x - 4 * b) % p,
          (x * x) % p]
    return F0, F1, F2


def q_of_alpha(alpha, x, p, a, b):
    """q(alpha,Z)=F0(Z,x) alpha^2 + F1(Z,x) alpha + F2(Z,x), quadratic in Z."""
    F0, F1, F2 = F_polys_Z(x, p, a, b)
    a2 = alpha * alpha % p
    q2 = (a2 - 2 * x * alpha + x * x) % p
    q1 = (-2 * x * a2 - 2 * (x * x + a) * alpha - 2 * a * x - 4 * b) % p
    q0 = (x * x * a2 - 2 * a * x * alpha - 4 * b * alpha + a * a - 4 * b * x) % p
    # check against generic coefficient combination (debug only optionally)
    return [q0, q1, q2]


def S3_eval_poly_in_U(X, Y, p, a, b):
    """S3(X,Y,U) as quadratic in U: [F2, F1, F0] (low-to-high in U)."""
    # F_i(X,Y) symmetric; use F_polys_Z with Z=X, x=Y but returns in Z, not
    # what we need: compute symmetric formulas directly in (X,Y).
    X %= p
    Y %= p
    f0 = (X - Y) * (X - Y) % p
    f1 = (-2 * ((X + Y) * (X * Y + a) + 2 * b)) % p
    f2 = ((X * Y - a) ** 2 - 4 * b * (X + Y)) % p
    return [f2, f1, f0]


def biquadratic_check_curve(p, a, b, G, n, rng):
    """Exact check of S3/F_i identity at random points on curve."""
    ok = 0
    for _ in range(8):
        k1 = rng.randrange(1, n)
        k2 = rng.randrange(1, n)
        P = ec_mul(k1, G, p, a)
        Q = ec_mul(k2, G, p, a)
        if P is None or Q is None or P[0] == Q[0]:
            continue
        PpQ = ec_add(P, Q, p, a)
        PmQ = ec_add(P, ec_neg(Q, p), p, a)
        X, Y = P[0], Q[0]
        f0 = (X - Y) ** 2 % p
        f1 = (-2 * ((X + Y) * (X * Y + a) + 2 * b)) % p
        f2 = ((X * Y - a) ** 2 - 4 * b * (X + Y)) % p
        if PpQ is None or PmQ is None:
            continue
        xp, xm = PpQ[0], PmQ[0]
        ok += (xp + xm) % p == (-f1 * pow(f0, p - 2, p)) % p
        ok += (xp * xm) % p == (f2 * pow(f0, p - 2, p)) % p
        ok += (f0 * xp * xp + f1 * xp + f2) % p == 0
        ok += (f0 * xm * xm + f1 * xm + f2) % p == 0
    return ok


# ---------------------------------------------------------------------------
# Evaluators
# ---------------------------------------------------------------------------

def direct_eval(alpha, xs):
    """prod (alpha - x_i).  Counts 2 ops per factor."""
    val = 1
    for x in xs:
        val = val * ((alpha - x) % MOD) % MOD
        bump(2)
    return val


def two_level_prepare(S_start, L, p, a, b, G):
    """Choose an index system (I,J) for the consecutive interval S.

    S = [A, A+L-1], A = S_start.
    J = {1,...,b}; I = {A+b+k(2b+1) : k=0..K-1}, K=floor(L/(2b+1)).
    I+J and I-J are disjoint subsets of S; remaining set = I centers + tail.
    Scans b to minimize max(K, 2b, Krem).
    """
    A = S_start
    best = None
    for jb in range(1, L + 1):
        denom = 2 * jb + 1
        K = L // denom
        if K < 1:
            break
        tail = L - K * denom
        Krem = K + tail
        key = (max(K, 2 * jb, Krem), K + 2 * jb + Krem)
        if best is None or key < best[0]:
            best = (key, jb, K, tail, Krem)
    if best is None:
        raise RuntimeError("no index system")
    _, jb, K, tail, Krem = best
    J = list(range(1, jb + 1))
    I = [A + jb + k * (2 * jb + 1) for k in range(K)]
    # I+J and I-J cover S minus (I centers + tail)
    covered = set()
    for i in I:
        for j in J:
            covered.add(i + j)
            covered.add(i - j)
    target_set = set(range(A, A + L))
    remain = sorted(target_set - covered)
    assert set(I + [A + K * (2 * jb + 1) + t for t in range(tail)]) == set(remain)
    assert all(A <= v < A + L for v in covered)
    assert len(covered) == 2 * K * jb
    assert len(remain) == Krem
    # points / x-coords
    xI = [ec_mul(i, G, p, a)[0] for i in I]
    xJ = [ec_mul(j, G, p, a)[0] for j in J]
    xRem = [ec_mul(k, G, p, a)[0] for k in remain]
    return {
        "A": A, "L": L, "b": jb, "K": K, "tail": tail, "Krem": Krem,
        "I": I, "J": J, "remain": remain,
        "xI": xI, "xJ": xJ, "xRem": xRem,
    }


def two_level_precompute(prep, p, a, b):
    """Target-independent part: h_I, D_J, Delta. Counts ops and storage."""
    global OPS
    OPS = 0
    xI = prep["xI"]
    xJ = prep["xJ"]
    hI, peak_hI = poly_from_roots(xI)
    ops_hI = OPS
    OPS = 0
    RJ, peak_RJ = poly_from_roots(xJ)
    DJ = pmul(RJ, RJ)  # prod_j (Z-x_j)^2
    ops_DJ = OPS
    OPS = 0
    Delta = resultant(hI, DJ)
    ops_Delta = OPS
    assert Delta % p != 0
    prep.update({
        "hI": hI, "DJ": DJ, "Delta": Delta,
        "ops_hI": ops_hI, "ops_DJ": ops_DJ, "ops_Delta": ops_Delta,
        "peak_hI": peak_hI, "peak_DJ": peak_RJ + len(DJ),
        "preproc_ops": ops_hI + ops_DJ + ops_Delta,
    })
    return prep


def two_level_eval(prep, alpha, p, a, b):
    """Target-dependent Algorithm 2 evaluation. Returns (value, stats)."""
    global OPS
    OPS = 0
    xJ = prep["xJ"]
    quadratics = [q_of_alpha(alpha, x, p, a, b) for x in xJ]
    EJ, peak_E = product_tree(quadratics)
    ops_E = OPS
    OPS = 0
    R = resultant(prep["hI"], EJ)
    ops_res = OPS
    OPS = 0
    hrem = direct_eval(alpha, prep["xRem"])
    ops_rem = OPS
    val = R * pow(prep["Delta"], p - 2, p) % p
    val = val * hrem % p
    return val, {
        "deg_E": len(EJ) - 1, "coeffs_E": len(EJ), "nonzeros_E": sum(1 for c in EJ if c),
        "peak_E": peak_E, "ops_E": ops_E, "ops_res": ops_res,
        "ops_rem": ops_rem, "ops_target": ops_E + ops_res + ops_rem,
    }


def three_level_build(A_pts, B_pts, C_pts, p, a, b):
    """Precompute x_pairs = x(B_b+C_c), h_A, R_BC, Delta for the natural grid.

    Counts preprocessing ops. Also verifies all pair sums are finite/distinct.
    """
    global OPS
    M = len(A_pts)
    OPS = 0
    xA = [P[0] for P in A_pts]
    xBC = []
    ec_adds = 0
    seen = set()
    for Bp in B_pts:
        for Cp in C_pts:
            S = ec_add(Bp, Cp, p, a)
            ec_adds += 1
            assert S is not None
            assert S[0] not in seen
            seen.add(S[0])
            xBC.append(S[0])
    assert len(xBC) == M * M
    hA, peak_hA = poly_from_roots(xA)
    ops_hA = OPS
    OPS = 0
    RBC, peak_RBC = poly_from_roots(xBC)
    ops_RBC = OPS
    OPS = 0
    res_AR = resultant(hA, RBC)
    Delta = res_AR * res_AR % p
    ops_Delta = OPS
    assert Delta % p != 0
    return {
        "M": M, "xA": xA, "xBC": xBC, "hA": hA, "RBC": RBC, "Delta": Delta,
        "deg_RBC": M * M, "coeffs_RBC": len(RBC),
        "nonzeros_RBC": sum(1 for c in RBC if c),
        "peak_RBC": peak_RBC, "peak_hA": peak_hA,
        "ops_hA": ops_hA, "ops_RBC": ops_RBC, "ops_Delta": ops_Delta,
        "preproc_ops": ops_hA + ops_RBC + ops_Delta,
        "ec_adds_preproc": ec_adds,
    }


def three_level_eval(prep3, alpha, p, a, b):
    """Natural three-level nested resultant evaluation at target alpha.

    Returns signed product prod_{a,b,c}(alpha-x(A_a+(B_b+C_c)))
                                   *(alpha-x(A_a-(B_b+C_c)))
    = Res_Z(h_A, E_BC(alpha,Z)) / Delta.
    """
    global OPS
    OPS = 0
    xBC = prep3["xBC"]
    quadratics = [q_of_alpha(alpha, x, p, a, b) for x in xBC]
    EBC, peak_E = product_tree(quadratics)
    ops_E = OPS
    OPS = 0
    R = resultant(prep3["hA"], EBC)
    ops_res = OPS
    val = R * pow(prep3["Delta"], p - 2, p) % p
    return val, {
        "deg_E": len(EBC) - 1, "coeffs_E": len(EBC),
        "nonzeros_E": sum(1 for c in EBC if c),
        "peak_E": peak_E, "ops_E": ops_E, "ops_res": ops_res,
        "ops_target": ops_E + ops_res,
    }


# ---------------------------------------------------------------------------
# S4 / T1 interpolation check (exact bivariate polynomial support)
# ---------------------------------------------------------------------------

def interpolate_consecutive(vals, p):
    """Monomial coefficients of degree <= D poly with f(i)=vals[i], i=0..D."""
    D = len(vals) - 1
    # forward differences first entries
    diff = [v % p for v in vals]
    deltas = []
    while diff:
        deltas.append(diff[0])
        diff = [(diff[i + 1] - diff[i]) % p for i in range(len(diff) - 1)]
    # basis B_k(X)=binom(X,k)
    coeffs = [0] * (D + 1)
    basis = [1]  # B_0
    for k in range(D + 1):
        dk = deltas[k]
        for i, c in enumerate(basis):
            coeffs[i] = (coeffs[i] + dk * c) % p
        if k < D:
            # B_{k+1}=B_k*(X-k)/(k+1)
            nb = [0] * (len(basis) + 1)
            for i, c in enumerate(basis):
                nb[i] = (nb[i] - k * c) % p
                nb[i + 1] = (nb[i + 1] + c) % p
            inv = pow(k + 1, p - 2, p)
            basis = [(c * inv) % p for c in nb]
    return trim(coeffs)


def S4_value(xa, xb, xc, alpha, p, a, b):
    """Homogeneous quadratic resultant Res_U(S3(xa,xb,U), S3(xc,alpha,U)).

    Written as the polynomial
      (A1 C2 - A2 C1)^2 - (A1 B2 - A2 B1)(B1 C2 - B2 C1)
    in the coefficients of the two quadratics, so it remains the correct
    polynomial value when a leading coefficient vanishes (degree drop).
    """
    f = S3_eval_poly_in_U(xa, xb, p, a, b)  # [C1, B1, A1]
    g = S3_eval_poly_in_U(xc, alpha, p, a, b)  # [C2, B2, A2]
    C1, B1, A1 = f
    C2, B2, A2 = g
    t1 = (A1 * C2 - A2 * C1) % p
    t2 = (A1 * B2 - A2 * B1) % p
    t3 = (B1 * C2 - B2 * C1) % p
    return (t1 * t1 - t2 * t3) % p


def T1_bivariate_support(xA, alpha, p, a, b, check_points=3):
    """Interpolate T1(V,W)=prod_{A in xA} S4(A,V,W,alpha) on a grid.

    Degree <= 4M in each variable; grid 0..4M.  Returns support stats and
    verifies the interpolated polynomial at random extra points.
    """
    M = len(xA)
    D = 4 * M
    grid = [list(range(D + 1)) for _ in range(D + 1)]  # grid[V][W]
    # evaluate T1 at (V=i, W=j)
    values = [[0] * (D + 1) for _ in range(D + 1)]
    for i in range(D + 1):
        for j in range(D + 1):
            prod = 1
            V = i
            W = j
            for A in xA:
                prod = prod * S4_value(A, V, W, alpha, p, a, b) % p
            values[i][j] = prod
    # interpolate in V for each W=j -> coeffV[k][j]
    coeffV = [[0] * (D + 1) for _ in range(D + 1)]
    for j in range(D + 1):
        col = [values[i][j] for i in range(D + 1)]
        poly = interpolate_consecutive(col, p)
        poly += [0] * (D + 1 - len(poly))
        for k in range(D + 1):
            coeffV[k][j] = poly[k]
    # interpolate each V-coefficient poly in W -> coeff[k][l]
    coeff = [[0] * (D + 1) for _ in range(D + 1)]
    for k in range(D + 1):
        row = coeffV[k]
        poly = interpolate_consecutive(row, p)
        poly += [0] * (D + 1 - len(poly))
        for l in range(D + 1):
            coeff[k][l] = poly[l]
    terms = sum(1 for k in range(D + 1) for l in range(D + 1) if coeff[k][l] % p)
    degV = max((k for k in range(D + 1) if any(coeff[k][l] % p for l in range(D + 1))), default=-1)
    degW = max((l for l in range(D + 1) if any(coeff[k][l] % p for k in range(D + 1))), default=-1)
    # verify interpolation at extra points off the grid
    rng = random.Random(998244353 + M)
    checks_ok = 0
    for _ in range(check_points):
        V = rng.randrange(D + 1, p)
        W = rng.randrange(D + 1, p)
        direct = 1
        for A in xA:
            direct = direct * S4_value(A, V, W, alpha, p, a, b) % p
        interp = 0
        # evaluate bivariate coeff at (V,W)
        for k in range(D + 1):
            ck = 0
            for l in range(D + 1):
                ck = (ck + coeff[k][l] * pow(W, l, p)) % p
            interp = (interp + ck * pow(V, k, p)) % p
        checks_ok += int(interp == direct)
    return {
        "M": M, "D": D, "grid_terms": (D + 1) ** 2,
        "terms": terms, "degV": degV, "degW": degW,
        "checks": checks_ok, "checks_total": check_points,
    }


# ---------------------------------------------------------------------------
# Fixtures
# ---------------------------------------------------------------------------

def build_fixtures():
    fixtures = [
        {"name": "T101", "p": 101, "a": 59, "b": 6, "n": 107, "G": (78, 4)},
        {"name": "T211", "p": 211, "a": 166, "b": 158, "n": 227, "G": (155, 121)},
        {"name": "T1009", "p": 1009, "a": 1, "b": 14, "n": 1013, "G": (0, 425)},
        {"name": "T2003", "p": 2003, "a": 896, "b": 1219, "n": 2039, "G": (1, 46)},
        {"name": "T4001", "p": 4001, "a": 2763, "b": 1486, "n": 3917, "G": (3, 1329)},
    ]
    # verify fixtures
    for fx in fixtures:
        p, a, b, n, G = fx["p"], fx["a"], fx["b"], fx["n"], fx["G"]
        assert is_prime(n)
        assert (G[1] * G[1] - (G[0] ** 3 + a * G[0] + b)) % p == 0
        assert ec_mul(n, G, p, a) is None
        assert count_points(p, a, b) == n
    gen = generate_independent_curve()
    gen["G"] = gen["G"]
    fixtures.append(gen)
    return fixtures


# ---------------------------------------------------------------------------
# Main experiment
# ---------------------------------------------------------------------------

def run_fixture(fx, max_M=8, verbose=True):
    global MOD, OPS
    name = fx["name"]
    p, a, b, n, G = fx["p"], fx["a"], fx["b"], fx["n"], fx["G"]
    MOD = p
    # deterministic across Python processes (do not use randomized hash())
    seed = (p * 1000003 + a * 10007 + b * 101 + n * 17 +
            sum(ord(ch) for ch in name)) & 0xFFFFFFFF
    rng = random.Random(seed)

    # exact biquadratic identity check
    bq_ok = biquadratic_check_curve(p, a, b, G, n, rng)

    rows = []
    for M in range(2, max_M + 1):
        s0 = 1 + M + M * M
        L = M ** 3
        end = s0 + L - 1  # M^3 + M^2 + M
        if end >= n:
            continue
        # Reference orbit x-values for S (exact reference only; not charged
        # to any candidate except the explicitly noted direct-table baseline).
        Pstart = ec_mul(s0, G, p, a)
        P = Pstart
        xs_S = []
        for t in range(L):
            assert P is not None
            xs_S.append(P[0])
            P = ec_add(P, G, p, a)
        # sanity: last is [end]G
        assert ec_mul(end, G, p, a)[0] == xs_S[-1]

        # Natural three-level grid points A_a=[1+a]G, B_b=[M(b+1)]G, C_c=[M^2(c+1)]G.
        A_pts = [ec_mul(1 + aa, G, p, a) for aa in range(M)]
        B_pts = [ec_mul(M * (bb + 1), G, p, a) for bb in range(M)]
        C_pts = [ec_mul(M * M * (cc + 1), G, p, a) for cc in range(M)]
        # verify plus indices enumerate S exactly
        plus_indices = []
        for P_a in A_pts:
            pass
        # use scalar indices to assert decomposition
        idx_set = set()
        for aa in range(M):
            for bb in range(M):
                for cc in range(M):
                    idx = 1 + aa + M * (bb + 1) + M * M * (cc + 1)
                    idx_set.add(idx)
        assert idx_set == set(range(s0, s0 + L))

        # Precompute signed-x reference list for the three-level double-sign product.
        # (Reference only; exact check of the resultant identity.)
        signed_xs = []
        for aa in range(M):
            A = A_pts[aa]
            for bb in range(M):
                Bp = B_pts[bb]
                for cc in range(M):
                    S = ec_add(Bp, C_pts[cc], p, a)
                    Sp = ec_add(A, S, p, a)
                    Sm = ec_add(A, ec_neg(S, p), p, a)
                    assert Sp is not None and Sm is not None
                    signed_xs.append(Sp[0])
                    signed_xs.append(Sm[0])
        assert len(signed_xs) == 2 * L

        # Two-level preparation and precomputation.
        prep2 = two_level_prepare(s0, L, p, a, b, G)
        two_level_precompute(prep2, p, a, b)

        # Three-level precomputation.
        prep3 = three_level_build(A_pts, B_pts, C_pts, p, a, b)

        # Nonlinearity: direct signed-product reference at target (uses signed_xs).
        # Targets: (i) a plus root in S, (ii) an extraneous minus root
        # s_minus = s0 - 2 = M^2+M-1 = A_0 - (B_0+C_0), (iii) random generic x.
        s_root = s0 + (M * M + M + 3) % L
        root_x = ec_mul(s_root, G, p, a)[0]
        s_minus = M * M + M - 1
        assert s_minus >= 1
        minus_x = ec_mul(s_minus, G, p, a)[0]
        # pick generic alpha not equal to any root in xs_S or signed_xs or xBC
        forbidden = set(xs_S) | set(signed_xs) | set(prep3["xBC"])
        forbidden.add(root_x)
        forbidden.add(minus_x)
        alpha_gen = rng.randrange(1, p)
        while alpha_gen in forbidden:
            alpha_gen = rng.randrange(1, p)
        alpha_gen2 = rng.randrange(1, p)
        while alpha_gen2 in forbidden or alpha_gen2 == alpha_gen:
            alpha_gen2 = rng.randrange(1, p)

        targets = [
            ("plus_root", root_x),
            ("minus_root", minus_x),
            ("generic1", alpha_gen),
            ("generic2", alpha_gen2),
        ]

        all_ok = True
        target_rows = []
        for tag, alpha in targets:
            direct = direct_eval(alpha, xs_S)
            direct_signed = direct_eval(alpha, signed_xs)
            val2, st2 = two_level_eval(prep2, alpha, p, a, b)
            val3, st3 = three_level_eval(prep3, alpha, p, a, b)
            ok_2 = (val2 == direct)
            ok_3 = (val3 == direct_signed)
            ok = ok_2 and ok_3
            all_ok = all_ok and ok
            target_rows.append({
                "tag": tag, "alpha": alpha, "direct": direct,
                "direct_signed": direct_signed, "two": val2, "three": val3,
                "ok2": ok_2, "ok3": ok_3, "st2": st2, "st3": st3,
            })

        # Falsifiable controls:
        # plus root -> direct == 0; minus root -> direct != 0 but three == 0;
        # generic -> direct != 0 and (typically) direct_signed != direct.
        c_plus = (target_rows[0]["direct"] == 0)
        c_minus = (target_rows[1]["direct"] != 0 and target_rows[1]["three"] == 0
                   and target_rows[1]["two"] == target_rows[1]["direct"])
        c_gen = (target_rows[2]["direct"] != 0 and
                 target_rows[2]["direct_signed"] != target_rows[2]["direct"])
        controls_ok = c_plus and c_minus and c_gen

        # Direct baseline costs: target ops L factors * 2 ops = 2L (using a
        # precomputed orbit table of size L); streaming direct additionally
        # needs L-1 EC additions and O(1) memory.
        direct_table_target_ops = 2 * L
        direct_table_preproc_ops = 0  # EC additions, not field mults; table size L

        # representative target (generic1) costs
        rep2 = target_rows[2]["st2"]
        rep3 = target_rows[2]["st3"]
        # Dominant-polynomial degree proxy (fast-polynomial model omits the
        # polylog factor; this isolates the exponent in M / L).
        def fast_proxy_2():
            return max(len(prep2["hI"]) - 1, 2 * len(prep2["xJ"]), len(prep2["xRem"]))
        def fast_proxy_3():
            # preproc R_BC has degree M^2; target E has degree 2M^2.
            return max(len(prep3["hA"]) - 1, 2 * (len(prep3["xBC"]) - 1),
                       prep3["deg_RBC"])

        rows.append({
            "M": M, "L": L, "s0": s0, "end": end,
            "direct_table_target_ops": direct_table_target_ops,
            "direct_table_memory": L,
            "two_b": prep2["b"], "two_I": prep2["K"], "two_tail": prep2["tail"],
            "two_Krem": prep2["Krem"],
            "two_preproc_ops": prep2["preproc_ops"],
            "two_ops_hI": prep2["ops_hI"],
            "two_ops_DJ": prep2["ops_DJ"],
            "two_ops_Delta": prep2["ops_Delta"],
            "two_target_ops": rep2["ops_target"],
            "two_ops_E": rep2["ops_E"], "two_ops_res": rep2["ops_res"],
            "two_ops_rem": rep2["ops_rem"],
            "two_coeffs_E": rep2["coeffs_E"], "two_nonzeros_E": rep2["nonzeros_E"],
            "two_deg_E": rep2["deg_E"],
            "two_peak": max(prep2["peak_hI"], prep2["peak_DJ"], rep2["peak_E"]),
            "two_memory": max(prep2["peak_hI"], prep2["peak_DJ"], rep2["peak_E"],
                              prep2["K"], prep2["b"], prep2["Krem"]),
            "two_fast_proxy": fast_proxy_2(),
            "three_preproc_ops": prep3["preproc_ops"],
            "three_ops_hA": prep3["ops_hA"],
            "three_ops_RBC": prep3["ops_RBC"],
            "three_ops_Delta": prep3["ops_Delta"],
            "three_ec_adds_preproc": prep3["ec_adds_preproc"],
            "three_target_ops": rep3["ops_target"],
            "three_ops_E": rep3["ops_E"], "three_ops_res": rep3["ops_res"],
            "three_coeffs_E": rep3["coeffs_E"],
            "three_nonzeros_E": rep3["nonzeros_E"],
            "three_deg_E": rep3["deg_E"],
            "three_peak_E": rep3["peak_E"],
            "three_deg_RBC": prep3["deg_RBC"],
            "three_coeffs_RBC": prep3["coeffs_RBC"],
            "three_nonzeros_RBC": prep3["nonzeros_RBC"],
            "three_peak_RBC": prep3["peak_RBC"],
            "three_memory": len(prep3["xBC"]) + max(prep3["peak_RBC"], rep3["peak_E"]),
            "three_fast_proxy": fast_proxy_3(),
            "all_ok": all_ok, "controls_ok": controls_ok,
            "c_plus": c_plus, "c_minus": c_minus, "c_gen": c_gen,
            "target_rows": target_rows,
        })
    return {"name": name, "bq_ok": bq_ok, "rows": rows, "fx": fx}


def loglog_slope(xs, ys):
    pts = [(math.log(x), math.log(y)) for x, y in zip(xs, ys) if x > 0 and y > 0]
    n = len(pts)
    if n < 2:
        return None
    sx = sum(a for a, _ in pts)
    sy = sum(b for _, b in pts)
    sxx = sum(a * a for a, _ in pts)
    sxy = sum(a * b for a, b in pts)
    den = n * sxx - sx * sx
    return (n * sxy - sx * sy) / den if den else None


def main():
    global MOD
    t_start = None
    try:
        import time
        t_start = time.time()
    except Exception:
        pass
    fixtures = build_fixtures()
    print("=" * 78)
    print("interval_product_fast_toy: exact elliptic interval product comparison")
    print("=" * 78)
    print("Scope: ordinary prime-field y^2=x^3+a x+b, p>3, prime order n, G of order n;")
    print("S=[s0,s0+M^3-1], s0=1+M+M^2, indices < n; exact mod-p arithmetic; signs x(P)=x(-P).")
    print("Fixtures:")
    for fx in fixtures:
        extra = ""
        if "attempts" in fx:
            extra = " [independently generated, seed=%d, attempts=%d]" % (fx["seed"], fx["attempts"])
        print("  %-7s p=%-5d a=%-5d b=%-5d n=%-5d G=(%d,%d)%s" %
              (fx["name"], fx["p"], fx["a"], fx["b"], fx["n"], fx["G"][0], fx["G"][1], extra))
    print()

    all_results = []
    for fx in fixtures:
        res = run_fixture(fx, max_M=8)
        all_results.append(res)
        print("-" * 78)
        print("Fixture %s   biquadratic identity checks passed: %d/32" % (res["name"], res["bq_ok"]))
        if not res["rows"]:
            print("  no M in 2..8 has M^3+M^2+M < n")
            continue
        print("  Exact-target checks (4 targets/M: plus root, extraneous minus root, 2 generic):")
        print("    M   L    s0   end  all_ok  c_plus c_minus c_gen  two_b two_I tail Krem  "
              "deg_hI deg_DJ deg_EJ deg_RBC deg_EBC  nzE3/coeff  nzRBC/coeff  ok_targets")
        for r in res["rows"]:
            ok_targets = sum(1 for t in r["target_rows"] if t["ok2"] and t["ok3"])
            print("    %-2d %-4d %-4d %-4d  %-6s  %-6s %-7s %-5s  %-5d %-5d %-4d %-4d  "
                  "%-6d %-6d %-6d %-7d %-7d  %4d/%-4d   %4d/%-4d   %d/%d" % (
                      r["M"], r["L"], r["s0"], r["end"], r["all_ok"], r["c_plus"],
                      r["c_minus"], r["c_gen"], r["two_b"], r["two_I"], r["two_tail"],
                      r["two_Krem"], r["two_I"], 2 * r["two_b"], r["two_deg_E"],
                      r["three_deg_RBC"], r["three_deg_E"], r["three_nonzeros_E"],
                      r["three_coeffs_E"], r["three_nonzeros_RBC"],
                      r["three_coeffs_RBC"], ok_targets, len(r["target_rows"])))

        print("  Intermediate / cost comparison (representative generic target):")
        print("    M   Li=K |J|=b Krem  deg hI deg DJ deg EJ |M^2 pairs deg RBC deg EBC(T) | "
              "direct_tgt 2lvl_tgt 3lvl_tgt | 2lvl_pre 3lvl_pre | 2lvl_mem 3lvl_mem(field_elems)")
        for r in res["rows"]:
            print("    %-2d  %-5d %-4d %-4d  %-6d %-6d %-6d  %-8d %-7d %-9d | "
                  "%-10d %-8d %-8d | %-8d %-8d | %-8d %-8d" % (
                      r["M"], r["two_I"], r["two_b"], r["two_Krem"],
                      r["two_I"], 2 * r["two_b"], r["two_deg_E"],
                      r["M"] * r["M"], r["three_deg_RBC"], r["three_deg_E"],
                      r["direct_table_target_ops"], r["two_target_ops"],
                      r["three_target_ops"], r["two_preproc_ops"],
                      r["three_preproc_ops"], r["two_memory"], r["three_memory"]))

        print("  Product-tree / resultant breakdown (generic target):")
        print("    M  2lvl: ops_hI ops_DJ ops_Delta ops_EJ ops_res ops_rem peak2 | "
              "3lvl: ops_hA ops_RBC ops_Delta ops_EBC ops_res peakE peakRBC ecAddsPre")
        for r in res["rows"]:
            print("    %-2d  %-7d %-6d %-9d %-6d %-7d %-7d %-5d | "
                  "%-7d %-7d %-9d %-7d %-7d %-5d %-7d %-10d" % (
                      r["M"], r["two_ops_hI"], r["two_ops_DJ"], r["two_ops_Delta"],
                      r["two_ops_E"], r["two_ops_res"], r["two_ops_rem"], r["two_peak"],
                      r["three_ops_hA"], r["three_ops_RBC"], r["three_ops_Delta"],
                      r["three_ops_E"], r["three_ops_res"], r["three_peak_E"],
                      r["three_peak_RBC"], r["three_ec_adds_preproc"]))

        # slopes on rows (if >=3)
        Ms = [r["M"] for r in res["rows"]]
        if len(Ms) >= 3:
            def sl(key):
                return loglog_slope(Ms, [r[key] for r in res["rows"]])
            print("  Log-log slopes vs M (finite-toy, schoolbook poly ops vs object-size/degree):")
            print("    direct_tgt=%.2f (theory 3); 2lvl_tgt=%.2f (schoolbook; fast-model theory 1.5); "
                  "3lvl_tgt=%.2f (schoolbook; fast-model theory 2); 3lvl_pre=%.2f (schoolbook); "
                  "3lvl_peakE=%.2f (object size theory 2);" % (
                      sl("direct_table_target_ops"), sl("two_target_ops"),
                      sl("three_target_ops"), sl("three_preproc_ops"), sl("three_peak_E")))
            print("    2lvl_peak=%.2f (object size theory 1.5); 3lvl_mem=%.2f (object size theory 2); "
                  "degree_proxy_2lvl=%.2f (theory 1.5); degree_proxy_3lvl=%.2f (theory 2)" % (
                      sl("two_peak"), sl("three_memory"), sl("two_fast_proxy"),
                      sl("three_fast_proxy")))
        print()

    # ------------------------------------------------------------------
    # Exact translation identity check on T1009 (one small slice)
    # ------------------------------------------------------------------
    print("=" * 78)
    print("Exact translation identity check (T1009):")
    fx = next(f for f in fixtures if f["name"] == "T1009")
    p, a, b, n, G = fx["p"], fx["a"], fx["b"], fx["n"], fx["G"]
    MOD = p
    # Interval I = {A..A+m-1}, translation T=[t]G; at target alpha:
    # prod_{i in I}(alpha-x(iG+tG))(alpha-x(iG-tG))
    # = Res_Z(h_I(Z), q_T(alpha,Z)) / Res_Z(h_I, F0(Z,x(T))).
    ok_trans = 0
    total_trans = 0
    rng = random.Random(123456)
    for (A, m, t, alpha) in [(5, 4, 13, 37), (10, 5, 21, 78), (1, 3, 7, 3)]:
        xs = [ec_mul(i, G, p, a)[0] for i in range(A, A + m)]
        T = ec_mul(t, G, p, a)
        xT = T[0]
        hI, _ = poly_from_roots(xs)
        # D_T(Z) = F0(Z,xT)=(Z-xT)^2
        DT = F_polys_Z(xT, p, a, b)[0]
        Delta = resultant(hI, DT)
        q = q_of_alpha(alpha, xT, p, a, b)
        R = resultant(hI, q)
        lhs = 1
        for i in range(A, A + m):
            P = ec_mul(i, G, p, a)
            Pp = ec_add(P, T, p, a)
            Pm = ec_add(P, ec_neg(T, p), p, a)
            if Pp is not None:
                lhs = lhs * (alpha - Pp[0]) % p
            if Pm is not None:
                lhs = lhs * (alpha - Pm[0]) % p
        rhs = R * pow(Delta, p - 2, p) % p
        total_trans += 1
        ok_trans += int(lhs == rhs and Delta % p != 0)
    print("  single-translation biquadratic norm identity: %d/%d exact" % (ok_trans, total_trans))
    # S4 polynomial formula vs generic resultant on nondegenerate random scalars
    ok_s4 = 0
    tot_s4 = 0
    for _ in range(50):
        xa_, xb_, xc_, al_ = [rng.randrange(1, p) for _ in range(4)]
        f_ = S3_eval_poly_in_U(xa_, xb_, p, a, b)
        g_ = S3_eval_poly_in_U(xc_, al_, p, a, b)
        if len(f_) == 3 and len(g_) == 3 and f_[2] and g_[2]:
            tot_s4 += 1
            ok_s4 += int(resultant(f_, g_) == S4_value(xa_, xb_, xc_, al_, p, a, b))
    print("  S4 homogeneous-resultant formula vs generic resultant: %d/%d exact" % (ok_s4, tot_s4))

    # product-tree identity: F_I = F_I1 * F_I2 at random alpha
    ok_tree = 0
    for _ in range(3):
        xs = [ec_mul(i, G, p, a)[0] for i in range(1, 12)]
        f1, _ = poly_from_roots(xs[:5])
        f2, _ = poly_from_roots(xs[5:])
        f, _ = poly_from_roots(xs)
        alpha = rng.randrange(1, p)
        e1 = sum(c * pow(alpha, i, p) for i, c in enumerate(f1)) % p
        e2 = sum(c * pow(alpha, i, p) for i, c in enumerate(f2)) % p
        e = sum(c * pow(alpha, i, p) for i, c in enumerate(f)) % p
        ok_tree += int(e == e1 * e2 % p)
    print("  product-tree multiplicativity F_I=F_I1*F_I2: %d/3 exact" % ok_tree)
    print()

    # ------------------------------------------------------------------
    # S4/T1 dense bivariate intermediate on T1009, M=2..8
    # ------------------------------------------------------------------
    print("=" * 78)
    print("S4 nested-resultant intermediate T1(V,W)=prod_a S4(x_Aa,V,W,alpha)")
    print("  (exact bivariate interpolation on T1009; fixed generic alpha)")
    print("    M   D=4M  grid_max=(4M+1)^2  nonzero_terms  degV degW  interp_checks")
    M0 = 0
    # choose a generic alpha for T1009
    alpha_T1 = 37
    # ensure 37 is not a root of S4? generic; not essential for interpolation
    t1_rows = []
    for M in range(2, 9):
        s0 = 1 + M + M * M
        if s0 + M ** 3 - 1 >= n:
            continue
        xA = [ec_mul(1 + aa, G, p, a)[0] for aa in range(M)]
        st = T1_bivariate_support(xA, alpha_T1, p, a, b, check_points=2)
        t1_rows.append(st)
        print("    %-2d  %-4d  %-16d  %-13d  %-4d %-4d  %d/%d" % (
            st["M"], st["D"], st["grid_terms"], st["terms"], st["degV"],
            st["degW"], st["checks"], st["checks_total"]))
    if len(t1_rows) >= 3:
        Ms = [r["M"] for r in t1_rows]
        print("  slope of nonzero T1 terms vs M: %.2f (theory 2)" %
              loglog_slope(Ms, [r["terms"] for r in t1_rows]))
    print()

    # ------------------------------------------------------------------
    # Summary aggregation and accounting
    # ------------------------------------------------------------------
    print("=" * 78)
    print("Summary and accounting")
    print("=" * 78)
    total_cases = sum(len(res["rows"]) for res in all_results)
    total_ok = sum(1 for res in all_results for r in res["rows"] if r["all_ok"] and r["controls_ok"])
    total_bq = sum(res["bq_ok"] for res in all_results)
    print("Fixtures: %d (+1 independently generated).  M-cases: %d.  Exact target+control passes: %d/%d." %
          (len(fixtures) - 1, total_cases, total_ok, total_cases))
    print("Biquadratic checks total: %d." % total_bq)
    print("Translation identity checks: %d/%d; product-tree checks: %d/3." %
          (ok_trans, total_trans, ok_tree))
    print("Key sizes (M=4..8):")
    print("  two-level:  |I|=K~sqrt(L/2), |J|=b~sqrt(L/2), E_J degree 2b, all O(sqrt L)")
    print("  three-level: x_pairs M^2, R_BC degree M^2, E_BC(alpha,Z) degree 2M^2, T1 terms ~(4M)^2")
    print("  i.e. three-level balanced intermediate is Theta(M^2)=Theta(L^(2/3)), not Theta(M).")
    print("No O(n^(1/3)) algorithm is claimed or implemented; toy only, M<=8, exact arithmetic.")
    if t_start is not None:
        print("Runtime (script-reported, not a field-op count): %.2f s" % (time.time() - t_start))


if __name__ == "__main__":
    main()
