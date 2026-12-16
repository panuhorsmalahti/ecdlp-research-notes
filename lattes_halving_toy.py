#!/usr/bin/env python3
"""
Exact diagnostic for the doubling Lattes map and x-only halving dynamics
on ordinary prime-order curves E/F_p (fixtures T101, T211, T1009).

For E: y^2 = x^3 + a x + b (p > 3 prime), the doubling Lattes map on x is

    phi(x) = x(2P) = (x^4 - 2 a x^2 - 8 b x + a^2) / (4 (x^3 + a x + b)),

of rational degree 4.  Its degree-4 preimage equation phi(X) = x0 is

    f_{x0}(X) = X^4 - 4 x0 X^3 - 2 a X^2 - (8 b + 4 a x0) X + (a^2 - 4 b x0).

When n = #E(F_p) is odd, [2] is bijective on E(F_p) (and on its quadratic
twist).  The script verifies the exact consequences on small prime-order
curves:

  * for every x0 in F_p, f_{x0} has exactly one root r in F_p;
  * f_{x0} = (X - r) * (irreducible cubic over F_p), with the cubic having
    no root in F_p or F_{p^2} and splitting over F_{p^3};
  * r is the x-coordinate of the unique pair +-P with x(2P) = x0, and its
    y-lift signs halve x0 or -x0 (the x-dynamics never needs the sign);
  * h-fold x-halving is x([k * 2^{-h}]G), i.e. a deterministic reindexing
    of the scalar orbit with exactly the same {k, n-k} ambiguity.

It then measures rational-root extraction cost, builds halving chains/trees,
and compares (x-only) halving meet-in-the-middle at depths h = 1..floor(log2(n-1))
against standard BSGS and x-only BSGS on planted targets, boundary controls,
sign-flipped targets, off-curve/twist controls, and exhaustively on all
nonzero targets for small depths.  No randomness is used.  This is a
falsifiable negative diagnostic, not an ECDLP solver or an O(n^(1/3)) claim.
"""

from __future__ import annotations

import math
import time
from collections import Counter

# ---------------------------------------------------------------------------
# operation counter for polynomial arithmetic (deterministic)
# ---------------------------------------------------------------------------

COST = {"mulmod": 0, "coefmul": 0, "redmul": 0}


def reset_cost():
    COST["mulmod"] = 0
    COST["coefmul"] = 0
    COST["redmul"] = 0


def snapshot_cost():
    return dict(COST)


# ---------------------------------------------------------------------------
# basic arithmetic / primality
# ---------------------------------------------------------------------------

def is_prime(n: int) -> bool:
    """Deterministic Miller-Rabin for n < 2^64."""
    if n < 2:
        return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % q == 0:
            return n == q
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
        if a % n == 0:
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


def legendre(a: int, p: int) -> int:
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


def sqrt_mod(a: int, p: int):
    """Square root in F_p or None (p odd prime). Tonelli-Shanks."""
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
        tt = t * t % p
        while tt != 1:
            tt = tt * tt % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m = i
        c = b * b % p
        t = t * c % p
        r = r * b % p
    return r


def ceil_div(a: int, b: int) -> int:
    return (a + b - 1) // b


# ---------------------------------------------------------------------------
# elliptic-curve affine group law
# ---------------------------------------------------------------------------

def ec_neg(P, p: int):
    return None if P is None else (P[0], (-P[1]) % p)


def ec_add(P, Q, p: int, a: int):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = ((3 * x1 * x1 + a) % p) * pow((2 * y1) % p, -1, p) % p
    else:
        lam = ((y2 - y1) % p) * pow((x2 - x1) % p, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_double(P, p: int, a: int):
    return ec_add(P, P, p, a)


def ec_mul(k: int, P, p: int, a: int):
    if P is None:
        return None
    if k < 0:
        k = -k
        P = ec_neg(P, p)
    R = None
    A = P
    while k:
        if k & 1:
            R = ec_add(R, A, p, a)
        k >>= 1
        if k:
            A = ec_add(A, A, p, a)
    return R


def g_curve(x: int, a: int, b: int, p: int) -> int:
    return (x * x % p * x + a * x + b) % p


def on_curve(P, p: int, a: int, b: int) -> bool:
    if P is None:
        return True
    x, y = P
    return (y * y - g_curve(x, a, b, p)) % p == 0


def curve_order_via_legendre(p: int, a: int, b: int) -> int:
    s = 0
    for x in range(p):
        s += legendre(g_curve(x, a, b, p), p)
    return p + 1 + s


# ---------------------------------------------------------------------------
# polynomial arithmetic over F_p (low-to-high coefficient lists)
# ---------------------------------------------------------------------------

def trim(a):
    while a and a[-1] == 0:
        a.pop()
    return a


def poly_eval(coeffs, x: int, p: int) -> int:
    acc = 0
    for c in reversed(coeffs):
        acc = (acc * x + c) % p
    return acc


def poly_sub(a, b, p: int):
    n = max(len(a), len(b))
    return trim([
        ((a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0)) % p
        for i in range(n)
    ])


def poly_mod(a, f, p: int):
    a = trim(a[:])
    if not f:
        raise ZeroDivisionError("polynomial mod zero")
    df = len(f) - 1
    inv = pow(f[-1], -1, p)
    while a and len(a) - 1 >= df:
        c = a[-1] * inv % p
        sh = len(a) - 1 - df
        if c:
            for i in range(df + 1):
                a[sh + i] = (a[sh + i] - c * f[i]) % p
            COST["redmul"] += df + 1
        trim(a)
    return a


def poly_mulmod(a, b, f, p: int):
    c = [0] * (len(a) + len(b) - 1)
    COST["mulmod"] += 1
    COST["coefmul"] += len(a) * len(b)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                c[i + j] = (c[i + j] + ai * bj) % p
    return poly_mod(trim(c), f, p)


def poly_powmod(base, e: int, f, p: int):
    r = [1]
    b = poly_mod(base[:], f, p)
    while e:
        if e & 1:
            r = poly_mulmod(r, b, f, p)
        e >>= 1
        if e:
            b = poly_mulmod(b, b, f, p)
    return r


def poly_gcd(a, b, p: int):
    a = trim(a[:])
    b = trim(b[:])
    while b:
        r = poly_mod(a, b, p)
        a, b = b, r
    if not a:
        return []
    inv = pow(a[-1], -1, p)
    return [x * inv % p for x in a]


def poly_divmod(a, b, p: int):
    a = trim(a[:])
    db = len(b) - 1
    inv = pow(b[-1], -1, p)
    q = [0] * max(1, len(a) - db)
    while a and len(a) - 1 >= db:
        c = a[-1] * inv % p
        sh = len(a) - 1 - db
        q[sh] = c
        if c:
            for i in range(db + 1):
                a[sh + i] = (a[sh + i] - c * b[i]) % p
            COST["redmul"] += db + 1
        trim(a)
    return trim(q), a


# ---------------------------------------------------------------------------
# quartic doubling preimage and exact rational-root extraction
# ---------------------------------------------------------------------------

def phi_formula(x: int, a: int, b: int, p: int) -> int:
    """Doubling Lattes map on x (finite x, denominator nonzero)."""
    num = (pow(x, 4, p) - 2 * a * x * x - 8 * b * x + a * a) % p
    den = 4 * g_curve(x, a, b, p) % p
    return num * pow(den, -1, p) % p


def quartic_coeffs(a: int, b: int, x0: int, p: int):
    """phi(X) = x0  <=>  f_{x0}(X) = 0, monic degree 4, low-to-high."""
    return [
        (a * a - 4 * b * x0) % p,
        (-(8 * b + 4 * a * x0)) % p,
        (-2 * a) % p,
        (-4 * x0) % p,
        1,
    ]


def extract_unique_rational_root(f, p: int):
    """
    For monic quartic f whose only F_p root is simple:
        xp = X^p mod f,  gcd(f, xp - X) = X - r  (monic linear),
    hence r is obtained without splitting or randomness.
    Returns (r, gcd_poly, xp_poly).
    """
    xp = poly_powmod([0, 1], p, f, p)
    h = poly_sub(xp, [0, 1], p)
    g = poly_gcd(f, h, p)
    if len(g) != 2:
        raise AssertionError(f"expected linear gcd, got {g}")
    r = (-g[0] * pow(g[1], -1, p)) % p
    return r, g, xp


def halve_x(x0: int, a: int, b: int, p: int) -> int:
    f = quartic_coeffs(a, b, x0, p)
    r, _, _ = extract_unique_rational_root(f, p)
    return r


def brute_roots_fp(f, p: int):
    return [x for x in range(p) if poly_eval(f, x, p) == 0]


def cubic_factor_checks(f, r: int, p: int):
    """
    Verify f = (X-r)*q with q monic cubic, q has no root in F_p or F_{p^2},
    and q splits completely over F_{p^3}.
    """
    q, rem = poly_divmod(f, [(-r) % p, 1], p)
    if rem or len(q) != 4 or q[-1] != 1:
        raise AssertionError("division by (X-r) failed")
    h1 = poly_sub(poly_powmod([0, 1], p, q, p), [0, 1], p)
    g1 = poly_gcd(q, h1, p)
    h2 = poly_sub(poly_powmod([0, 1], p * p, q, p), [0, 1], p)
    g2 = poly_gcd(q, h2, p)
    h3 = poly_sub(poly_powmod([0, 1], p * p * p, q, p), [0, 1], p)
    return q, (g1 == [1]), (g2 == [1]), (not h3)


# ---------------------------------------------------------------------------
# fixtures
# ---------------------------------------------------------------------------

FIXTURES = [
    # label, p, a, b, n, G, Q, expected k with Q=[k]G
    ("T101", 101, 59, 6, 107, (78, 4), (28, 28), 37),
    ("T211", 211, 166, 158, 227, (155, 121), (79, 79), 73),
    ("T1009", 1009, 1, 14, 1013, (0, 425), (779, 357), 701),
]


def brute_dlog(G, Q, n: int, p: int, a: int):
    if Q is None:
        return 0
    P = None
    for k in range(n):
        if P == Q:
            return k
        P = ec_add(P, G, p, a)
    return None


# ---------------------------------------------------------------------------
# curve setup and formal identities
# ---------------------------------------------------------------------------

def setup_curve(label, p, a, b, n, G, Q, k_expected):
    print(f"\n{'=' * 78}")
    print(f"Curve {label}: y^2 = x^3 + {a}x + {b} over F_{p}; n={n} (prime={is_prime(n)})")
    print(f"  G={G}, Q={Q}")
    assert is_prime(p) and is_prime(n)
    assert on_curve(G, p, a, b) and on_curve(Q, p, a, b)
    order = curve_order_via_legendre(p, a, b)
    assert order == n, (order, n)
    tw_order = 2 * p + 2 - n
    assert tw_order > 0
    print(f"  #E(F_p) via Legendre sum = {order} = n; quadratic twist order = {tw_order} (odd={tw_order % 2 == 1})")
    assert ec_mul(n, G, p, a) is None and ec_mul(n, Q, p, a) is None
    k_brute = brute_dlog(G, Q, n, p, a)
    assert k_brute == k_expected % n
    print(f"  planted target Q=[k]G with k={k_brute} (independently brute-forced)")

    # no rational 2-torsion, no finite pole of phi over F_p
    two_tors = [x for x in range(p) if g_curve(x, a, b, p) == 0]
    assert two_tors == []
    print(f"  roots of x^3+a x+b in F_p (2-torsion x / poles of phi): {len(two_tors)}")

    # orbit x-table x_table[j] = x([j]G), j=0..n-1 (x[0]=infinity=None)
    x_table = [None] * n
    P = None
    for k in range(1, n):
        P = ec_add(P, G, p, a)
        x_table[k] = P[0]
    assert ec_add(P, G, p, a) is None
    # x-only structure: x[k]=x[n-k] and distinct up to sign
    uniq = set(x_table[1:(n - 1) // 2 + 1])
    assert len(uniq) == (n - 1) // 2
    for k in range(1, (n - 1) // 2 + 1):
        assert x_table[k] == x_table[n - k]
    assert all(x is not None for x in x_table[1:])
    print(f"  orbit x-values: (n-1)/2 = {(n - 1) // 2} distinct affine x; x([k]G)=x([-k]G) verified")

    # verify rational degree-4 Lattes formula against group law for all P in <G>
    phi_mismatch = 0
    P = None
    for k in range(1, n):
        P = ec_add(P, G, p, a)
        D = ec_double(P, p, a)
        assert D is not None
        if phi_formula(P[0], a, b, p) != D[0]:
            phi_mismatch += 1
        # quartic preimage identity at x(D): P's x is a root
        fD = quartic_coeffs(a, b, D[0], p)
        if poly_eval(fD, P[0], p) != 0:
            phi_mismatch += 1
    assert phi_mismatch == 0
    print(f"  Lattes formula phi(x(P))=x(2P) and quartic root identity: mismatches=0 over n-1={n - 1} points")
    print("  phi(infinity)=infinity (deg numerator 4 > deg denominator 3); no rational pole")

    x_to_kmid = {x_table[k]: k for k in range(1, (n - 1) // 2 + 1)}
    return {
        "label": label, "p": p, "a": a, "b": b, "n": n, "G": G, "Q": Q,
        "k0": k_brute, "x_table": x_table, "x_to_kmid": x_to_kmid,
        "tw_order": tw_order,
    }


# ---------------------------------------------------------------------------
# exhaustive preimage enumeration over all x0 in F_p
# ---------------------------------------------------------------------------

def exhaustive_preimages(cd):
    label, p, a, b, n = cd["label"], cd["p"], cd["a"], cd["b"], cd["n"]
    Q, k0, x_table, x_to_kmid = cd["Q"], cd["k0"], cd["x_table"], cd["x_to_kmid"]
    inv2 = pow(2, -1, n)
    print(f"\n[{label}] 1. Exhaustive quartic preimages for every x0 in F_p (p={p})")
    hist = Counter()
    trans = Counter()
    fac_ok = 0
    match_expected = 0
    oncurve_checked = 0
    total_mul = total_coef = 0
    min_mul, max_mul = 10 ** 9, 0
    min_coef, max_coef = 10 ** 9, 0
    example = None
    for x0 in range(p):
        f = quartic_coeffs(a, b, x0, p)
        reset_cost()
        r, g, xp = extract_unique_rational_root(f, p)
        sc = snapshot_cost()
        coefs = sc["coefmul"] + sc["redmul"]
        total_mul += sc["mulmod"]
        total_coef += coefs
        min_mul, max_mul = min(min_mul, sc["mulmod"]), max(max_mul, sc["mulmod"])
        min_coef, max_coef = min(min_coef, coefs), max(max_coef, coefs)

        # independent brute root count in F_p
        roots = brute_roots_fp(f, p)
        hist[len(roots)] += 1
        assert roots == [r]
        assert poly_eval(f, r, p) == 0
        # exact factorization: linear * irreducible cubic, splitting first in F_{p^3}
        q, irr_p, irr_p2, split_p3 = cubic_factor_checks(f, r, p)
        assert irr_p and irr_p2 and split_p3
        fac_ok += 1

        # y-lifts / quadratic character sector check
        gx0 = g_curve(x0, a, b, p)
        gr = g_curve(r, a, b, p)
        assert gx0 != 0 and gr != 0
        l0, lr = legendre(gx0, p), legendre(gr, p)
        trans[(l0, lr)] += 1
        assert l0 == lr
        if l0 == 1:
            oncurve_checked += 1
            kmid = x_to_kmid[x0]
            expected = x_table[(kmid * inv2) % n]
            if r != expected:
                match_expected += 1
        if x0 == Q[0]:
            example = (f, g, r, q, sc)
    assert hist == Counter({1: p})
    assert oncurve_checked == (n - 1) // 2
    assert match_expected == 0
    assert trans == Counter({(1, 1): (n - 1) // 2, (-1, -1): p - (n - 1) // 2})
    assert fac_ok == p
    print(f"  F_p-root-count histogram over all {p} values x0: {dict(hist)}")
    print(f"  factorization all {fac_ok}/{p}: (X-r) * irreducible cubic; cubic has no F_p or F_p^2 root; splits over F_p^3")
    print(f"  character sectors (Legendre(g(x0)),Legendre(g(r))): {dict(trans)}")
    print(f"  on-curve x0={oncurve_checked}, twist-sector x0={p - oncurve_checked}; no sector mixing")
    print(f"  depth-1 halving root == x([k*2^-1]G) on all {oncurve_checked} on-curve x-values: mismatches={match_expected}")
    print(f"  root extraction cost per quartic (gcd with X^p-X):")
    print(f"    poly_mulmods avg={total_mul / p:.3f} [min {min_mul}, max {max_mul}]; "
          f"coef products avg={total_coef / p:.2f} [min {min_coef}, max {max_coef}]")
    print(f"    naive F_p scan would evaluate degree-4 f at {p} points (p evals) per halving")
    f, g, r, q, sc = example
    print(f"  example fixture target x0={Q[0]}:")
    print(f"    f_{Q[0]}(X) [low->high] = {f}")
    print(f"    gcd(f,X^p-X) = {g}  -> unique rational root r={r}; f(r)=0 verified")
    print(f"    cubic factor q [low->high] = {q}; irreducible, splits over F_p^3")
    print(f"    extraction cost: {sc['mulmod']} poly_mulmods, {sc['coefmul'] + sc['redmul']} coef products")
    cd["avg_mulmod"] = total_mul / p
    cd["avg_coefmults"] = total_coef / p
    return cd


# ---------------------------------------------------------------------------
# halving chain (tree) on the target and exhaustive scalar consistency
# ---------------------------------------------------------------------------

def analyze_halving_chains(cd):
    label, p, a, b, n = cd["label"], cd["p"], cd["a"], cd["b"], cd["n"]
    G, Q, k0, x_table = cd["G"], cd["Q"], cd["k0"], cd["x_table"]
    inv2 = pow(2, -1, n)
    D_TARGET = 12
    print(f"\n[{label}] 2. Halving tree/depth for target Q=[{k0}]G: rational branches vs algebraic preimages")

    x_cur = Q[0]
    cum_mul = cum_coef = 0
    sign_ok = 0
    rows = []
    Q_cur = Q
    for d in range(1, D_TARGET + 1):
        f = quartic_coeffs(a, b, x_cur, p)
        reset_cost()
        r, g, xp = extract_unique_rational_root(f, p)
        sc = snapshot_cost()
        coefs = sc["coefmul"] + sc["redmul"]
        roots_brute = brute_roots_fp(f, p)
        assert roots_brute == [r]
        k_d = (k0 * pow(inv2, d, n)) % n
        Q_d = ec_mul(k_d, G, p, a)
        assert r == Q_d[0]

        # y/sign handling: the two lifts +-(r,y) double to Q_{d-1} and -Q_{d-1}
        y_r = sqrt_mod(g_curve(r, a, b, p), p)
        assert y_r is not None and y_r != 0
        P_plus = (r, y_r)
        P_minus = (r, (-y_r) % p)
        D_plus = ec_double(P_plus, p, a)
        D_minus = ec_double(P_minus, p, a)
        neg_prev = ec_neg(Q_cur, p)
        assert {D_plus, D_minus} == {Q_cur, neg_prev}
        assert D_plus != D_minus
        sign_ok += 1

        cum_mul += sc["mulmod"]
        cum_coef += coefs
        rows.append((d, r, Q_d[0], len(roots_brute), sc["mulmod"], coefs, cum_mul, k_d))
        x_cur = r
        Q_cur = Q_d

    print("  d | x_d (unique F_p halving root) | expected x([k*2^-d]G) | F_p roots | poly_mul | coefmult | cum_mul | k*2^-d mod n")
    for row in rows:
        d, r, ex, nr, pm, cf, cm, kd = row
        print(f"  {d:2d} | {r:5d} | {ex:5d} | {nr} | {pm:2d} | {cf:3d} | {cm:4d} | {kd}")
    print(f"  all {D_TARGET} depths: rational root == expected x([k*2^-d]G); rational branch count=1 per level")
    print(f"  algebraic tree: 4^d nodes at depth d; F_p-accessible subtree: single rational path (1 node/level);")
    print(f"    level 1 has 3 nonrational siblings forming one irreducible cubic Frobenius orbit; all 4^d-1 off-path depth-d nodes are nonrational")
    print(f"  sign/y lift check at each depth: one lift doubles to Q_(d-1), other to -Q_(d-1); passed {sign_ok}/{D_TARGET}")
    print(f"  target half-chain cumulative cost: {rows[-1][6]} poly_mulmods, {cum_coef} coef products for {D_TARGET} halvings")
    print(f"  scalar candidates consistent with depth-{D_TARGET} x-chain: {{k, n-k}} = {{{k0}, {n - k0}}} (no reduction vs x(Q))")

    # exhaustive all-scalar chain check
    D_EXH = 8
    invpow = [1] * (D_EXH + 1)
    for d in range(1, D_EXH + 1):
        invpow[d] = invpow[d - 1] * inv2 % n
    total_steps = 0
    mismatches = 0
    chains = {}
    for k in range(1, n):
        x = x_table[k]
        ch = []
        for d in range(1, D_EXH + 1):
            x = halve_x(x, a, b, p)
            total_steps += 1
            if x != x_table[(k * invpow[d]) % n]:
                mismatches += 1
            ch.append(x)
        chains[k] = tuple(ch)
    assert mismatches == 0
    fibers = {}
    for k in range(1, n):
        fibers.setdefault(chains[k], []).append(k)
    assert len(fibers) == (n - 1) // 2
    for k in range(1, (n - 1) // 2 + 1):
        assert chains[k] == chains[n - k]
        assert sorted(fibers[chains[k]]) == [k, n - k]
    first_fibers = {}
    for k in range(1, n):
        first_fibers.setdefault(chains[k][0], []).append(k)
    assert len(first_fibers) == (n - 1) // 2
    for val in first_fibers.values():
        assert len(val) == 2 and (val[0] + val[1]) % n == 0
    print(f"  exhaustive scalar check k=1..{n - 1}, depths 1..{D_EXH}: {total_steps} halvings, mismatches={mismatches}")
    print(f"  depth-{D_EXH} chain fibers: {len(fibers)} distinct chains, every fiber = {{k,n-k}} (size 2);")
    print(f"  depth-1 x alone already has the same {len(first_fibers)} fibers -> no scalar info from deeper halving")
    cd["target_rows"] = rows
    return cd


# ---------------------------------------------------------------------------
# BSGS variants
# ---------------------------------------------------------------------------

def bsgs_full(G, Q, n: int, p: int, a: int):
    """Standard BSGS with full affine points."""
    m = math.isqrt(n)
    if m * m < n:
        m += 1
    table = {}
    P = None
    for j in range(m):
        table[P] = j
        if j < m - 1:
            P = ec_add(P, G, p, a)
    table_size = len(table)
    step = ec_mul(m, G, p, a)
    neg_step = ec_neg(step, p)
    g = ceil_div(n, m)
    R = Q
    found = None
    first_i = None
    giant_adds_to_hit = 0
    for i in range(g):
        if R in table:
            cand = (i * m + table[R]) % n
            if ec_mul(cand, G, p, a) == Q:
                found = cand
                first_i = i
                giant_adds_to_hit = i
                break
        if i < g - 1:
            R = ec_add(R, neg_step, p, a)
    stats = {
        "m": m, "g": g, "table_size": table_size,
        "baby_adds": m - 1, "worst_giant_adds": g - 1,
        "worst_adds": (m - 1) + (g - 1),
        "first_i": first_i, "giant_adds_to_hit": giant_adds_to_hit,
    }
    return found, stats


def choose_xonly_bsgs_m(n: int):
    """Minimize table (m+1) + giants g, with coverage 2*g*m - m >= n-1."""
    best = None
    limit = 2 * math.isqrt(n) + 6
    for m in range(1, limit + 1):
        g = ceil_div(n - 1 + m, 2 * m)
        cost = (m + 1) + g
        key = (cost, m)
        if best is None or key < best[0]:
            best = (key, m, g)
    _, m, g = best
    return m, g


def bsgs_xonly(G, Q, n: int, p: int, a: int):
    """
    x-only BSGS exploiting x(P)=x(-P): table x([j]G), j=0..m; giant stride
    2mG gives centres 2im and covers 2im +- j.  Candidates are verified with
    the full point Q (so the target sign is recovered).
    """
    m, g = choose_xonly_bsgs_m(n)
    table = {}
    P = None
    for j in range(m + 1):
        key = None if P is None else P[0]
        table[key] = j
        if j < m:
            P = ec_add(P, G, p, a)
    assert len(table) == m + 1
    stride = ec_mul(2 * m, G, p, a)
    neg_stride = ec_neg(stride, p)
    R = Q
    found = None
    first_i = None
    matches = 0
    candidates_checked = 0
    giant_adds_to_hit = 0
    for i in range(g):
        key = None if R is None else R[0]
        if key in table:
            j = table[key]
            matches += 1
            cands = []
            for cand in ((2 * i * m + j) % n, (2 * i * m - j) % n):
                if cand not in cands:
                    cands.append(cand)
            for cand in cands:
                candidates_checked += 1
                if ec_mul(cand, G, p, a) == Q:
                    found = cand
                    first_i = i
                    giant_adds_to_hit = i
                    break
            if found is not None:
                break
        if i < g - 1:
            R = ec_add(R, neg_stride, p, a)
    stats = {
        "m": m, "g": g, "table_size": m + 1,
        "baby_adds": m, "worst_giant_adds": g - 1,
        "worst_adds": m + (g - 1),
        "first_i": first_i, "giant_adds_to_hit": giant_adds_to_hit,
        "matches": matches, "candidates_checked": candidates_checked,
    }
    return found, stats


# ---------------------------------------------------------------------------
# halving meet-in-the-middle
# ---------------------------------------------------------------------------

def mitm_params(n: int, h: int):
    A = 1 << h
    assert 1 <= A < n
    B = max(0, ceil_div(n - A, 2 * A))
    # balanced coverage: union over a in [0,A), b in [-B,B]
    assert 2 * A * B + A >= n
    return A, B


def halving_mitm(G, Q, n: int, p: int, a: int, b: int, h: int,
                 track_root_cost: bool = False):
    """
    Write/cover k = a + A*b (mod n) with A=2^h, a in [0,A), b in [-B,B],
    x sign free.  Table x([b]G), b=0..B.  For each a compute R=Q-aG and
    y=psi^h(x(R)); a match means (k-a)/A = +-b, so k=a+-A b is verified
    with full point arithmetic.
    """
    A, B = mitm_params(n, h)
    table = {}
    P = None
    for bb in range(B + 1):
        key = None if P is None else P[0]
        table[key] = bb
        if bb < B:
            P = ec_add(P, G, p, a)
    assert len(table) == B + 1

    negG = ec_neg(G, p)
    R = Q
    found = None
    first_a = None
    matches = 0
    candidates_checked = 0
    root_solves = 0
    mulmods = 0
    coefmults = 0
    adds_to_hit = 0
    for aa in range(A):
        if R is None:
            ykey = None
            rs_here = 0
        else:
            x = R[0]
            rs_here = h
            for _ in range(h):
                if track_root_cost:
                    reset_cost()
                f = quartic_coeffs(a, b, x, p)
                r, _, _ = extract_unique_rational_root(f, p)
                if track_root_cost:
                    sc = snapshot_cost()
                    mulmods += sc["mulmod"]
                    coefmults += sc["coefmul"] + sc["redmul"]
                x = r
            root_solves += rs_here
            ykey = x
        if ykey in table:
            bb = table[ykey]
            matches += 1
            cands = []
            for cand in ((aa + A * bb) % n, (aa - A * bb) % n):
                if cand not in cands:
                    cands.append(cand)
            for cand in cands:
                candidates_checked += 1
                if ec_mul(cand, G, p, a) == Q:
                    found = cand
                    first_a = aa
                    adds_to_hit = aa
                    break
            if found is not None:
                break
        if aa < A - 1:
            R = ec_add(R, negG, p, a)
    stats = {
        "A": A, "B": B, "table_size": B + 1,
        "baby_adds": B, "worst_branch_adds": A - 1,
        "worst_adds": B + (A - 1),
        "worst_root_solves": A * h,
        "first_a": first_a, "adds_to_hit": adds_to_hit,
        "root_solves_to_hit": root_solves,
        "matches": matches, "candidates_checked": candidates_checked,
        "mulmods_to_hit": mulmods, "coefmults_to_hit": coefmults,
    }
    return found, stats


# ---------------------------------------------------------------------------
# coverage/cost checks and planted-target tests
# ---------------------------------------------------------------------------

def check_xonly_bsgs_coverage(n: int):
    m, g = choose_xonly_bsgs_m(n)
    S = set()
    for i in range(g):
        for j in range(m + 1):
            S.add((2 * i * m + j) % n)
            S.add((2 * i * m - j) % n)
    assert S == set(range(n))
    return m, g


def check_mitm_coverage(n: int, h: int):
    A, B = mitm_params(n, h)
    S = set()
    for aa in range(A):
        for bb in range(B + 1):
            S.add((aa + A * bb) % n)
            S.add((aa - A * bb) % n)
    assert S == set(range(n))
    return A, B


def planted_targets(n: int, k0: int):
    raw = [1, 2, 3, 5, k0, (n - 1) // 2, n - 2, n - 1]
    out = []
    for v in raw:
        v %= n
        if v != 0 and v not in out:
            out.append(v)
    return out


def planted_and_controls(cd):
    label, p, a, b, n = cd["label"], cd["p"], cd["a"], cd["b"], cd["n"]
    G, Q, k0 = cd["G"], cd["Q"], cd["k0"]
    avg_coef = cd["avg_coefmults"]
    avg_mul = cd["avg_mulmod"]
    print(f"\n[{label}] 3. BSGS vs halving-MITM on planted targets and controls (n={n})")

    # coverage checks
    m, g = check_xonly_bsgs_coverage(n)
    print(f"  x-only BSGS coverage set = all {n} residues (m={m}, giants g={g}, table m+1={m + 1})")
    hmax = (n - 1).bit_length() - 1  # floor(log2(n-1))
    for h in range(1, hmax + 1):
        check_mitm_coverage(n, h)
    print(f"  halving-MITM balanced coverage set = all {n} residues for every h=1..{hmax} (A=2^h, B=ceil((n-A)/(2A)))")

    targets = planted_targets(n, k0)
    print(f"  planted target scalars k (8 incl. fixture k0={k0}, boundary 1,2,3,5,(n-1)/2,n-2,n-1): {targets}")
    QT = [(k, ec_mul(k, G, p, a)) for k in targets]

    # full BSGS
    full_rows = []
    full_solved = 0
    for k, T in QT:
        found, st = bsgs_full(G, T, n, p, a)
        assert found == k
        full_solved += 1
        full_rows.append(st)
    mf = math.isqrt(n)
    if mf * mf < n:
        mf += 1
    gf = ceil_div(n, mf)
    worst = (mf - 1) + (gf - 1)
    print(f"  standard full-point BSGS: m=ceil(sqrt n)={mf}, giants={gf}, table={mf}, "
          f"worst group adds={worst}")
    print(f"    planted solved {full_solved}/{len(targets)} exact (wrong=0); "
          f"avg giant position={sum(r['first_i'] for r in full_rows) / len(full_rows):.2f}, "
          f"max={max(r['first_i'] for r in full_rows)}")

    # x-only BSGS
    xo_rows = []
    xo_solved = 0
    for k, T in QT:
        found, st = bsgs_xonly(G, T, n, p, a)
        assert found == k
        xo_solved += 1
        xo_rows.append(st)
    xo_worst_adds = m + (g - 1)
    print(f"  x-only BSGS (sign free, stride 2m): m={m}, giants={g}, table={m + 1}, worst group adds={xo_worst_adds}")
    print(f"    planted solved {xo_solved}/{len(targets)} exact (wrong=0); "
          f"avg giant position={sum(r['first_i'] for r in xo_rows) / len(xo_rows):.2f}, "
          f"avg candidates checked={sum(r['candidates_checked'] for r in xo_rows) / len(xo_rows):.2f}, "
          f"avg x-matches={sum(r['matches'] for r in xo_rows) / len(xo_rows):.2f}")

    # halving-MITM on all planted targets, all depths
    print("  halving-MITM depth scan (worst-case work for that depth; averages over planted targets):")
    print("    h    A    B+1  mem | wst_adds wst_roots wst_mulmod wst_coefmult | field_est | solved avg_a first avg_roots_hit avg_cand avg_matches")
    FIELD_PER_ADD = 12  # explicit normalization: 1 inversion-free group add ~ 12 F_p mults
    mitm_summary = {}
    for h in range(1, hmax + 1):
        A, B = mitm_params(n, h)
        rows = []
        solved = 0
        for k, T in QT:
            found, st = halving_mitm(G, T, n, p, a, b, h, track_root_cost=False)
            assert found == k
            solved += 1
            rows.append(st)
        wst_roots = A * h
        wst_mul = wst_roots * avg_mul
        wst_coef = wst_roots * avg_coef
        wst_adds = B + (A - 1)
        field_est = FIELD_PER_ADD * wst_adds + wst_coef
        avg_first_a = sum(r["first_a"] for r in rows) / len(rows)
        avg_roots_hit = sum(r["root_solves_to_hit"] for r in rows) / len(rows)
        avg_cand = sum(r["candidates_checked"] for r in rows) / len(rows)
        avg_match = sum(r["matches"] for r in rows) / len(rows)
        mitm_summary[h] = {
            "A": A, "B": B, "wst_adds": wst_adds, "wst_roots": wst_roots,
            "wst_mul": wst_mul, "wst_coef": wst_coef, "field_est": field_est,
        }
        print(f"    {h:2d} {A:4d} {B + 1:5d} {B + 1:4d} | {wst_adds:8d} {wst_roots:9d} "
              f"{wst_mul:10.1f} {wst_coef:11.1f} | {field_est:9.1f} | "
              f"{solved}/{len(targets)} {avg_first_a:5.2f} {avg_roots_hit:8.2f} {avg_cand:8.2f} {avg_match:10.2f}")
    best_h = min(mitm_summary, key=lambda h: mitm_summary[h]["field_est"])
    best = mitm_summary[best_h]
    xo_field_est = FIELD_PER_ADD * xo_worst_adds
    full_field_est = FIELD_PER_ADD * worst
    print(f"  min halving-MITM field-op estimate: h={best_h}, A={best['A']}, B+1={best['B'] + 1}, "
          f"est={best['field_est']:.1f} (= {FIELD_PER_ADD}*adds + coefmults)")
    print(f"  x-only BSGS field-op estimate: {xo_field_est:.1f}; full BSGS: {full_field_est:.1f}; "
          f"rho expected group adds sqrt(pi*n/2)={math.sqrt(math.pi * n / 2):.2f} (O(1) memory)")
    min_adds_h = min(mitm_summary, key=lambda h: (mitm_summary[h]["wst_adds"], mitm_summary[h]["B"] + 1))
    print(f"  ratio min halving-MITM / x-only BSGS = {best['field_est'] / xo_field_est:.2f}")
    print(f"  hypothetical free-halving oracle: min group adds={mitm_summary[min_adds_h]['wst_adds']} at h={min_adds_h} "
          f"(mem={mitm_summary[min_adds_h]['B'] + 1}) vs x-only BSGS {xo_worst_adds} adds (mem={m + 1}); "
          f"same sqrt(n) order / finite-n constant, not an exponent gain")
    print(f"  with measured root extraction, field_est is {best['field_est'] / xo_field_est:.2f}x x-only BSGS")
    cd["mitm_summary"] = mitm_summary

    # sign-flipped and off-curve controls
    Qneg = ec_neg(Q, p)
    f_full, _ = bsgs_full(G, Qneg, n, p, a)
    f_xo, _ = bsgs_xonly(G, Qneg, n, p, a)
    f_mit, _ = halving_mitm(G, Qneg, n, p, a, b, 1, track_root_cost=False)
    assert f_full == n - k0 and f_xo == n - k0 and f_mit == n - k0
    print(f"  sign-flip control -Q: full BSGS -> {f_full}, x-only BSGS -> {f_xo}, halving-MITM h=1 -> {f_mit} "
          f"(all = n-k0={n - k0}; x-tables identical, only full-point verification selects sign)")

    # off-curve/twist sector control: x0 with nonsquare g(x0)
    twist_xs = [x for x in range(p) if legendre(g_curve(x, a, b, p), p) == -1][:3]
    ok = True
    for x0 in twist_xs:
        x = x0
        for _ in range(10):
            x = halve_x(x, a, b, p)
            if legendre(g_curve(x, a, b, p), p) != -1:
                ok = False
        if x in cd["x_table"] or x in cd["x_to_kmid"]:
            ok = False
    assert ok
    print(f"  twist/off-curve control x0={twist_xs}: 10-fold x-halving stays in nonsquare-g sector, never enters E(F_p) x-table (no false match)")

    # rho comparison constant
    print(f"  sign-only pruning: x-only methods save at most a factor sqrt(2) vs full BSGS "
          f"(xonly {xo_worst_adds} vs full {worst} adds), no exponent change; rho constant sqrt(pi/2)={math.sqrt(math.pi / 2):.3f}*sqrt(n)")
    return cd


# ---------------------------------------------------------------------------
# exhaustive all-target correctness tests
# ---------------------------------------------------------------------------

def exhaustive_mitm_and_bsgs(cd):
    label, p, a, b, n = cd["label"], cd["p"], cd["a"], cd["b"], cd["n"]
    G = cd["G"]
    print(f"\n[{label}] 4. Exhaustive all-target tests k=1..{n - 1}")

    # full BSGS all targets (construct targets sequentially to avoid n scalar muls)
    solved = wrong = 0
    max_i = 0
    P = None
    for k in range(1, n):
        P = ec_add(P, G, p, a)
        found, st = bsgs_full(G, P, n, p, a)
        if found == k:
            solved += 1
            max_i = max(max_i, st["first_i"])
        else:
            wrong += 1
    assert solved == n - 1 and wrong == 0
    print(f"  full BSGS: solved={solved}/{n - 1}, wrong={wrong}, max giant position={max_i}")

    # x-only BSGS all targets
    solved = wrong = 0
    max_i = 0
    P = None
    for k in range(1, n):
        P = ec_add(P, G, p, a)
        found, st = bsgs_xonly(G, P, n, p, a)
        if found == k:
            solved += 1
            max_i = max(max_i, st["first_i"])
        else:
            wrong += 1
    assert solved == n - 1 and wrong == 0
    print(f"  x-only BSGS: solved={solved}/{n - 1}, wrong={wrong}, max giant position={max_i}")

    # halving-MITM all targets for h=1,2,3
    for h in range(1, 4):
        A, B = mitm_params(n, h)
        solved = wrong = 0
        sum_first_a = 0
        max_match = 0
        P = None
        for k in range(1, n):
            P = ec_add(P, G, p, a)
            found, st = halving_mitm(G, P, n, p, a, b, h, track_root_cost=False)
            if found == k:
                solved += 1
                sum_first_a += st["first_a"]
                max_match = max(max_match, st["matches"])
            else:
                wrong += 1
        assert solved == n - 1 and wrong == 0
        print(f"  halving-MITM h={h} (A={A}, B+1={B + 1}): solved={solved}/{n - 1}, wrong={wrong}, "
              f"avg first_a={sum_first_a / (n - 1):.2f}, max x-matches/target={max_match}")
    return cd


# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------

def main():
    T0 = time.perf_counter()
    print("Lattes halving / x-only inverse dynamics diagnostic (deterministic, no RNG)")
    print("Fixtures: T101, T211, T1009; exact integer arithmetic; ordinary prime-order curves")
    print("Cost convention: poly_mulmod counts F_p[x] modular products; coef products counts")
    print("coefficient multiplications in convolutions and reductions; field_est = 12*group_adds")
    print("+ coef products (one inversion-free group addition approximated by 12 F_p mults).")

    all_cd = []
    for (label, p, a, b, n, G, Q, kexp) in FIXTURES:
        cd = setup_curve(label, p, a, b, n, G, Q, kexp)
        cd = exhaustive_preimages(cd)
        cd = analyze_halving_chains(cd)
        cd = planted_and_controls(cd)
        cd = exhaustive_mitm_and_bsgs(cd)
        all_cd.append(cd)

    print(f"\n{'=' * 78}")
    print("Summary (falsifiable checks all passed):")
    for cd in all_cd:
        n = cd["n"]
        best_h = min(cd["mitm_summary"], key=lambda h: cd["mitm_summary"][h]["field_est"])
        b = cd["mitm_summary"][best_h]
        print(f"  {cd['label']}: p={cd['p']}, n={n}; every x0 in F_p has exactly 1 rational quartic root; "
              f"cubic factor irreducible with roots in F_p^3; chains match x([k*2^-d]G) all k;")
        print(f"    min halving-MITM field_est={b['field_est']:.1f} at h={best_h} (A={b['A']}, mem={b['B'] + 1}); "
              f"no branch pruning; sign symmetry only constant; no sub-sqrt-n search observed")
    print("Verdict: NEGATIVE for exponent improvement.  x-halving is a deterministic inverse")
    print("automorphism of phi on P^1(F_p); rational branch=1, nonrational siblings form an")
    print("irreducible Frobenius orbit of size 3 in F_p^3, and h-fold halving only replaces k by")
    print("k*2^{-h} mod n.  With measured root extraction, halving-MITM field cost is worse than")
    print("x-only BSGS in all three toys; even a free-halving oracle leaves only the same sqrt(n)")
    print("order/constant class as x-only BSGS (itself sqrt(2)*sqrt(n), worse than rho's")
    print("sqrt(pi n/2) with O(1) memory), and loses a factor from per-branch root extraction.")
    print("No O(n^(1/3)) or ECDLP claim is made.")
    dt = time.perf_counter() - T0
    print(f"\nInternal runtime: {dt:.2f} s")


if __name__ == "__main__":
    main()
