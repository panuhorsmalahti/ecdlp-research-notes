#!/usr/bin/env python3
"""C11-23 adversarial stress test: rational reconstructed bases against
reciprocal denominator growth.

Deterministic Python 3.13 stdlib only, no randomness.

All mathematical claims/verifications are exact on finite toys:
  * exponent clearing for 0 <= e <= E and for negative exponents -L <= e <= U;
  * best short representatives subject to gcd(v,M)=1 via exhaustive search
    (small M), 2D Gauss lattice reduction with local enumeration, and continued
    fractions (cross-checked);
  * failed non-unit denominator candidates;
  * exact independent, correlated-box, repeated-base and negative-exponent
    height envelopes and exact CRT bit targets, including the multiplier /
    reduction factors of Hexagon reconstruction.tex;
  * actual lifted bases in small Hexagon prime fields and in the extension
    rings F16 and F25, with root evaluation, extra bad-prime exclusions, local
    LLL multiplier construction and signed CRT reconstruction verification.
"""

from fractions import Fraction
from itertools import product
from math import gcd, isqrt
import time

START = time.perf_counter()


# ---------------------------------------------------------------------------
# Basic integer utilities
# ---------------------------------------------------------------------------

def ceil_log2(x):
    if x < 1:
        raise ValueError("positive integer required")
    return (x - 1).bit_length()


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


def factorize(n):
    out = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            e = 0
            while n % d == 0:
                n //= d
                e += 1
            out.append((d, e))
        d += 1 if d == 2 else 2
    if n > 1:
        out.append((n, 1))
    return tuple(out)


def prime_list(lo, hi):
    return [x for x in range(max(2, lo), hi + 1) if is_prime(x)]


def primitive_root_prime(p):
    if p == 2:
        return 1
    phi = p - 1
    fac = [q for q, _ in factorize(phi)]
    for g in range(2, p):
        if all(pow(g, phi // q, p) != 1 for q in fac):
            return g
    raise ArithmeticError("no primitive root")


def digits_of(value, base, d):
    return tuple((value // (base ** i)) % base for i in range(d))


def prefix_boxes(stop, base, d):
    digits = digits_of(stop, base, d)
    for pivot, value in enumerate(digits):
        if value:
            yield ((0, base),) * pivot + ((0, value),) + tuple(
                (v, v + 1) for v in digits[pivot + 1:]
            )


def official_digits(q):
    """Hexagon cost.tex digit choice for field size q, with small-q fallback."""
    n = ceil_log2(q)
    if n <= 1:
        return 1, 2, n
    if n == 2:
        return 2, 2, n
    ell = ceil_log2(n)
    target = 8 * n
    den = 3 * ell
    d0 = 0
    while d0 * d0 * den < target:
        d0 += 1
    d = min(n, d0)
    B = 1 << ((n + d - 1) // d)
    return d, B, n


# ---------------------------------------------------------------------------
# Rational reconstruction (exhaustive, 2D Gauss lattice, continued fraction)
# ---------------------------------------------------------------------------

def centered_residue(a, M):
    a %= M
    if a > M // 2:
        a -= M
    if 2 * a == M and a > 0:
        a = -a
    return a


def rr_key(u, v):
    return (max(abs(u), v), abs(u) + v, v)


def rational_reconstruct_exhaustive(a, M):
    best = None
    for v in range(1, M):
        if gcd(v, M) != 1:
            continue
        u = centered_residue(a * v, M)
        key = rr_key(u, v)
        if best is None or key < best[0]:
            best = (key, (u, v))
    return best[1]


def rational_reconstruct_lattice(a, M):
    """Exact 2D Gauss reduction of Z(M,0)+Z(a,1) plus local enumeration."""
    b1 = [M, 0]
    b2 = [a % M, 1]

    def dot(x, y):
        return x[0] * y[0] + x[1] * y[1]

    while True:
        k = round(dot(b2, b1) / dot(b1, b1))
        b2 = [b2[0] - k * b1[0], b2[1] - k * b1[1]]
        if dot(b2, b2) < dot(b1, b1):
            b1, b2 = b2, b1
        else:
            break
    best = None
    for c1 in range(-8, 9):
        for c2 in range(-8, 9):
            if c1 == 0 and c2 == 0:
                continue
            u = c1 * b1[0] + c2 * b2[0]
            v = c1 * b1[1] + c2 * b2[1]
            if v == 0:
                continue
            if v < 0:
                u, v = -u, -v
            if gcd(v, M) != 1:
                continue
            u = centered_residue(u, M)
            if (u - a * v) % M != 0:
                continue
            key = rr_key(u, v)
            if best is None or key < best[0]:
                best = (key, (u, v))
    for v, u in ((1, centered_residue(a, M)), (1, a % M)):
        key = rr_key(u, v)
        if best is None or key < best[0]:
            best = (key, (u, v))
    return best[1]


def rational_reconstruct_cf(a, M):
    """Continued-fraction / Euclidean basis plus bounded combination search.
    Consecutive extended-Euclid coefficient vectors form a lattice basis;
    enumerating small combinations around the last two captures the balanced
    representative, including ties after rejecting non-unit denominators."""
    # Extended Euclid on (M, a): vectors (r, t) satisfy r == a*t (mod M).
    rprev, tprev = M, 0
    rcur, tcur = a % M, 1
    vecs = []
    while rcur:
        vecs.append((rcur, tcur))
        q = rprev // rcur
        rprev, rcur = rcur, rprev - q * rcur
        tprev, tcur = tcur, tprev - q * tcur
    basis = []
    if len(vecs) >= 2:
        basis = [vecs[-1], vecs[-2]]
    elif vecs:
        basis = [vecs[-1], (M, 0)]
    else:
        basis = [(M, 0), (a % M, 1)]
    # Gauss-reduce the continued-fraction basis (2D Lagrange reduction)
    b1 = [basis[0][0], basis[0][1]]
    b2 = [basis[1][0], basis[1][1]]

    def dot2(x, y):
        return x[0] * y[0] + x[1] * y[1]

    while True:
        if dot2(b2, b2) < dot2(b1, b1):
            b1, b2 = b2, b1
        k = round(dot2(b2, b1) / dot2(b1, b1))
        if k == 0:
            break
        b2 = [b2[0] - k * b1[0], b2[1] - k * b1[1]]
    basis = [tuple(b1), tuple(b2)]
    K = 8
    best = None
    for c1 in range(-K, K + 1):
        for c2 in range(-K, K + 1):
            if c1 == 0 and c2 == 0:
                continue
            u = c1 * basis[0][0] + c2 * basis[1][0]
            v = c1 * basis[0][1] + c2 * basis[1][1]
            if v == 0:
                continue
            if v < 0:
                u, v = -u, -v
            if gcd(v, M) != 1:
                continue
            u = centered_residue(u, M)
            if (u - a * v) % M != 0:
                continue
            key = rr_key(u, v)
            if best is None or key < best[0]:
                best = (key, (u, v))
    for v, u in ((1, centered_residue(a, M)), (1, a % M)):
        key = rr_key(u, v)
        if best is None or key < best[0]:
            best = (key, (u, v))
    return best[1]


def rational_reconstruct(a, M):
    if a % M == 0:
        return (0, 1)
    if M <= 3000:
        return rational_reconstruct_exhaustive(a, M)
    return rational_reconstruct_lattice(a, M)


def target_bits_scalar(S):
    """Prime-field Hexagon target: |Z| <= S < 2^H, retained credit H+3 bits.
    Also returns the raw signed-recovery bits ceil(log2(2S+1))."""
    if S == 0:
        return 0, 0, 0
    H = S.bit_length()          # S < 2^H, minimal such H
    raw = (2 * S).bit_length()  # ceil(log2(2S+1))
    return H + 3, raw, H


def env_product_int(pairs):
    """Exact big-int product prod base^exp for moderate total bit size."""
    out = 1
    for base, exp in pairs:
        if exp:
            out *= pow(base, exp)
    return out


# ---------------------------------------------------------------------------
# Ring / field arithmetic: R=(Z/qZ)[Y]/(F), q=p^m, F=Y^m-sum rule_i Y^i
# ---------------------------------------------------------------------------

def f_mul(a, b, rule, p):
    m = len(rule)
    t = [0] * (2 * m - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    t[i + j] += x * y
    for k in range(2 * m - 2, m - 1, -1):
        c = t[k] % p
        if c:
            for i, ri in enumerate(rule):
                if ri:
                    t[k - m + i] += c * ri
    return tuple(v % p for v in t[:m])


def f_add(a, b, p):
    return tuple((x + y) % p for x, y in zip(a, b))


def f_pow(a, e, rule, p):
    m = len(rule)
    res = (1 % p,) + (0,) * (m - 1)
    base = a
    while e:
        if e & 1:
            res = f_mul(res, base, rule, p)
        e >>= 1
        if e:
            base = f_mul(base, base, rule, p)
    return res


def field_elements(p, m):
    return [a for a in product(range(p), repeat=m) if any(a)]


def field_one(m, p=2):
    return (1 % p,) + (0,) * (m - 1)


def field_order(a, rule, p, q):
    one = field_one(len(rule), p)
    x = a
    k = 1
    while x != one:
        x = f_mul(x, a, rule, p)
        k += 1
        if k > q:
            raise ArithmeticError("not a field element")
    return k


def r_mul(a, b, rule, q):
    m = len(rule)
    t = [0] * (2 * m - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    t[i + j] += x * y
    for k in range(2 * m - 2, m - 1, -1):
        c = t[k]
        if c:
            for i, ri in enumerate(rule):
                if ri:
                    t[k - m + i] += c * ri
    return tuple(v % q for v in t[:m])


def r_add(a, b, q):
    return tuple((x + y) % q for x, y in zip(a, b))


def r_scalar_mul(a, s, q):
    return tuple((x * s) % q for x in a)


def r_pow(a, e, rule, q):
    m = len(rule)
    res = (1 % q,) + (0,) * (m - 1)
    base = a
    while e:
        if e & 1:
            res = r_mul(res, base, rule, q)
        e >>= 1
        if e:
            base = r_mul(base, base, rule, q)
    return res


def teich(u, q, rule):
    """Teichmuller lift V^q of the canonical lift V (coeffs < p) of u."""
    return r_pow(tuple(x % q for x in u), q, rule, q)


def vector_rr(a, q, rule):
    """Best common-scalar-denominator representation u(Y) == a(Y)*v mod q.
    Enumerates v=1..q-1; valid requires gcd(v,q)=1.  Also returns the best
    unrestricted raw candidate (for failed non-unit denominator controls)."""
    best = None
    raw_best = None
    for v in range(1, q):
        uc = tuple(centered_residue(x * v, q) for x in a)
        h = max(v, max(abs(x) for x in uc))
        key = (h, sum(abs(x) for x in uc) + v, v)
        if raw_best is None or key < raw_best[0]:
            raw_best = (key, (uc, v))
        if gcd(v, q) == 1:
            if best is None or key < best[0]:
                best = (key, (uc, v))
    return best[1], raw_best[1]


# ---------------------------------------------------------------------------
# Integer polynomial helpers (for exact ring reconstruction toys)
# ---------------------------------------------------------------------------

def polymul(a, b):
    res = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    res[i + j] += x * y
    while len(res) > 1 and res[-1] == 0:
        res.pop()
    return res


def polyadd(a, b):
    n = max(len(a), len(b))
    res = [0] * n
    for i in range(n):
        res[i] = (a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)
    while len(res) > 1 and res[-1] == 0:
        res.pop()
    return res


def polypow(a, e):
    res = [1]
    base = a[:]
    while e:
        if e & 1:
            res = polymul(res, base)
        e >>= 1
        if e:
            base = polymul(base, base)
    return res


def poly_mod_fnu(poly, rule, q, nu):
    """Remainder modulo F_nu = F - nu*q = Y^m - sum a_i Y^i - nu*q."""
    m = len(rule)
    P = poly[:]
    if len(P) < m:
        return P + [0] * (m - len(P))
    for k in range(len(P) - 1, m - 1, -1):
        c = P[k]
        if c:
            P[k] = 0
            for i, ri in enumerate(rule):
                add = c * ri
                if i == 0:
                    add += c * nu * q
                P[k - m + i] += add
    res = P[:m]
    while len(res) > 1 and res[-1] == 0:
        res.pop()
    return res


def lll_fraction(rows, delta=Fraction(3, 4)):
    """Exact rational LLL on rows, returning reduced rows and transform."""
    n = len(rows)
    B = [list(r) for r in rows]
    E = [[1 if i == j else 0 for j in range(n)] for i in range(n)]

    def dot(u, v):
        return sum(a * b for a, b in zip(u, v))

    def gso(prefix):
        orth = []
        sq = []
        mu = []
        for i in range(prefix):
            v = B[i][:]
            coeff = []
            for j in range(i):
                c = dot(B[i], orth[j]) / sq[j]
                coeff.append(c)
                if c:
                    v = [x - c * y for x, y in zip(v, orth[j])]
            orth.append(v)
            sq.append(dot(v, v))
            mu.append(coeff)
        return orth, sq, mu

    k = 1
    steps = 0
    while k < n:
        steps += 1
        if steps > 50000:
            raise ArithmeticError("LLL loop")
        orth, sq, mu = gso(k + 1)
        for j in range(k - 1, -1, -1):
            c = mu[k][j]
            nearest = int((c + Fraction(1, 2)).__floor__())
            if nearest:
                B[k] = [x - nearest * y for x, y in zip(B[k], B[j])]
                E[k] = [x - nearest * y for x, y in zip(E[k], E[j])]
                orth, sq, mu = gso(k + 1)
        if sq[k] >= (delta - mu[k][k - 1] ** 2) * sq[k - 1]:
            k += 1
        else:
            B[k], B[k - 1] = B[k - 1], B[k]
            E[k], E[k - 1] = E[k - 1], E[k]
            k = max(1, k - 1)
    return B, E


# ---------------------------------------------------------------------------
# Section 1: formal identities, reconstruction agreement, controls
# ---------------------------------------------------------------------------

def section1_formal(report):
    report.append("\n" + "=" * 78)
    report.append("[1] Formal clearing identities, admissibility, envelopes, controls")
    report.append("=" * 78)

    # 1a. Reconstruction agreement
    small_moduli = [7, 9, 11, 16, 25, 27, 49, 101]
    checks = 0
    for M in small_moduli:
        for a in range(1, M):
            if gcd(a, M) != 1:
                continue
            e = rational_reconstruct_exhaustive(a, M)
            l = rational_reconstruct_lattice(a, M)
            c = rational_reconstruct_cf(a, M)
            if rr_key(*e) != rr_key(*l) or rr_key(*e) != rr_key(*c):
                raise AssertionError(("rr mismatch", M, a, e, l, c))
            checks += 1
    report.append(
        f"  reconstruction agreement: exhaustive == 2D Gauss lattice == continued fraction "
        f"on {checks} unit residues for M in {small_moduli}."
    )
    sample = [500000, 653160, 999999, 2, 3, 12345, 987654]
    cf_checks = 0
    for a in sample:
        l = rational_reconstruct_lattice(a, 1000003)
        c = rational_reconstruct_cf(a, 1000003)
        if rr_key(*l) != rr_key(*c):
            raise AssertionError(("large-M rr mismatch", a, l, c))
        cf_checks += 1
    report.append(
        f"  large modulus M=1000003: 2D lattice agrees with continued fraction on {cf_checks} sample residues."
    )

    # 1b. Positive and negative exponent clearing identities
    pos_checks = neg_checks = 0
    for M in (7, 9, 16, 25, 27, 49):
        for a in range(1, M):
            if gcd(a, M) != 1:
                continue
            u, v = rational_reconstruct_exhaustive(a, M)
            H = 6
            for e in range(H + 1):
                lhs = pow(a, e, M) * pow(v, H, M) % M
                rhs = pow(u, e, M) * pow(v, H - e, M) % M
                if lhs != rhs:
                    raise AssertionError("positive clearing identity")
                pos_checks += 1
            L, U = 3, 2
            for e in range(-L, U + 1):
                # a^e * (u^L v^U) == u^(e+L) v^(U-e)  (mod M)
                lhs = pow(a, e, M) * pow(u, L, M) * pow(v, U, M) % M
                rhs = pow(u, e + L, M) * pow(v, U - e, M) % M
                if lhs != rhs:
                    raise AssertionError("negative clearing identity")
                neg_checks += 1
    report.append(
        f"  positive clearing a^e v^H == u^e v^(H-e): {pos_checks} checks, 0 failures "
        f"(0<=e<=6, M in 7,9,16,25,27,49)."
    )
    report.append(
        f"  negative clearing a^e u^L v^U == u^(e+L) v^(U-e): {neg_checks} checks, 0 failures "
        f"(-3<=e<=2, L=3,U=2, same moduli; gcd(u,M)=gcd(v,M)=1)."
    )

    # 1c. Failed non-unit denominator candidates on prime-power moduli
    report.append("\n  Failed denominator candidates (must reject when gcd(v,M)>1):")
    report.append("    M | units checked | cases bad_h < valid_h | worst ratio valid_h/bad_h | example")
    for M in (9, 16, 25, 27):
        units = [a for a in range(1, M) if gcd(a, M) == 1]
        cnt = 0
        worst = None
        for a in units:
            uv, vv = rational_reconstruct_exhaustive(a, M)
            hv = max(abs(uv), vv)
            best_bad = None
            for v in range(1, M):
                if gcd(v, M) == 1:
                    continue
                u = centered_residue(a * v, M)
                h = max(abs(u), v)
                item = (h, abs(u) + v, u, v, gcd(v, M))
                if best_bad is None or item < best_bad:
                    best_bad = item
            if best_bad and best_bad[0] < hv:
                cnt += 1
                ratio = hv / best_bad[0]
                if worst is None or ratio > worst[0]:
                    worst = (ratio, a, (uv, vv), hv, best_bad)
        if worst is None:
            report.append(f"    {M:2d} | {len(units):3d} | {cnt:3d} |   -   | no strictly smaller non-unit candidate")
        else:
            r, a, good, hv, bad = worst
            report.append(
                f"    {M:2d} | {len(units):3d} | {cnt:3d} | {r:5.2f} | a={a}: valid (u,v)={good} h={hv} "
                f"vs non-unit (u,v)=({bad[2]},{bad[3]}) h={bad[0]}, gcd(v,M)={bad[4]}"
            )

    # 1d. Loose-cap and denominator-dominance scalar controls
    report.append("\n  Scalar controls (M=1000003, a=653160):")
    M = 1000003
    a = 653160
    u, v = rational_reconstruct_lattice(a, M)
    assert (u - a * v) % M == 0 and gcd(v, M) == 1
    report.append(f"    balanced best (u,v)=({u},{v}), h={max(abs(u), v)}")

    def single_base_sum(a, u, v, emax, H):
        Z = sum(pow(a, e) for e in range(emax + 1))
        N = sum(pow(u, e) * pow(v, H - e) for e in range(emax + 1))
        S = sum(abs(pow(u, e) * pow(v, H - e)) for e in range(emax + 1))
        assert N % M == pow(v, H, M) * Z % M
        return Z, N, S

    _, _, S_naive = single_base_sum(a, a, 1, 2, 2)
    _, _, S_tight = single_base_sum(a, u, v, 2, 2)
    _, _, S_loose = single_base_sum(a, u, v, 2, 10)
    b_naive = target_bits_scalar(S_naive)[0]
    b_tight = target_bits_scalar(S_tight)[0]
    b_loose = target_bits_scalar(S_loose)[0]
    report.append(
        f"    actual 0<=e<=2: naive positive target={b_naive} bits; "
        f"tight H=2 rational target={b_tight} bits; loose H=10 rational target={b_loose} bits "
        f"(loose is +{b_loose - b_naive} bits worse than naive, +{b_loose - b_tight} vs tight)."
    )
    # forced tiny numerator
    for M2, a2 in ((101, 50), (101, 99)):
        u0, v0 = rational_reconstruct_exhaustive(a2, M2)
        bad = (1, pow(a2, -1, M2))
        report.append(
            f"    forced u=1 control M={M2}, a={a2}: balanced=({u0},{v0}) h={max(abs(u0), v0)}; "
            f"forced=(1,{bad[1]}) h={max(1, bad[1])} ({max(1, bad[1]) / max(abs(u0), v0):.1f}x worse)."
        )
    # small bases: rational reconstruction trivial v=1, saves 0
    small_bases = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31]
    nontrivial = sum(1 for x in small_bases if rational_reconstruct_lattice(x, 1000003)[1] > 1)
    report.append(
        f"    small-base control M=1000003 {small_bases}: nontrivial v>1 = {nontrivial}/11, "
        f"rational saving vs signed = 0 bits."
    )
    # negative exponent scalar sum control
    M3, a3 = 101, 50
    u3, v3 = rational_reconstruct_exhaustive(a3, M3)
    L3, U3 = 2, 3
    # original cleared by a^L, rational cleared by u^L v^U
    S_orig = sum(abs(pow(a3, e + L3)) for e in range(-L3, U3 + 1))
    S_rat = sum(abs(pow(u3, e + L3) * pow(v3, U3 - e)) for e in range(-L3, U3 + 1))
    Zneg = sum(pow(a3, e, M3) for e in range(-L3, U3 + 1)) % M3
    Nneg = sum(pow(u3, e + L3, M3) * pow(v3, U3 - e, M3) for e in range(-L3, U3 + 1)) % M3
    assert Nneg == pow(u3, L3, M3) * pow(v3, U3, M3) * Zneg % M3
    report.append(
        f"    negative-range control M={M3}, a={a3}, rep=({u3},{v3}), -2<=e<=3: target bits "
        f"orig={target_bits_scalar(S_orig)[0]}, rational={target_bits_scalar(S_rat)[0]} "
        f"(exact sum bits {S_orig.bit_length()} vs {S_rat.bit_length()}); "
        f"identity verified; widths: original a^(L+U), rational u^(L+U) or v^(L+U)."
    )


# ---------------------------------------------------------------------------
# Section 2: correlated exponent rectangles and prefix boxes
# ---------------------------------------------------------------------------

def make_prime_instance(p, h=2, d=None, B=None, g=None):
    n = ceil_log2(p)
    if d is None:
        d, B, n = official_digits(p)
    if g is None:
        g = primitive_root_prime(p)
    U = [pow(g, B ** k, p) for k in range(2 * d - 1)]
    V = [pow(pow(h, -1, p), B ** b, p) for b in range(d)]
    vals = []
    for a in range(d):
        for b in range(d):
            if U[a + b] not in vals:
                vals.append(U[a + b])
    for b in range(d):
        if V[b] not in vals:
            vals.append(V[b])
    return dict(p=p, d=d, B=B, n=n, g=g, h=h % p, U=U, V=V, vals=vals, M=p - 1)


def actual_caps_from_boxes(inst, Umax):
    """Exact per-distinct-base maximum exponents over i<Umax, j<M, using
    prefix boxes and nonnegativity (max at upper digit endpoints)."""
    p, d, B, M = inst["p"], inst["d"], inst["B"], inst["M"]
    U, V, vals = inst["U"], inst["V"], inst["vals"]
    cap = {val: 0 for val in vals}
    xboxes = list(prefix_boxes(Umax, B, d)) or [((0, 0),) * d] * 0
    yboxes = list(prefix_boxes(M, B, d))
    if Umax == B ** d:
        xboxes = [((0, B),) * d]
    if M == B ** d:
        yboxes = [((0, B),) * d]
    for xr in xboxes:
        x = [hi - 1 for lo, hi in xr]  # upper endpoint
        for yr in yboxes:
            y = [hi - 1 for lo, hi in yr]
            exps = {val: 0 for val in vals}
            for a in range(d):
                for b in range(d):
                    exps[U[a + b]] += x[a] * y[b]
            for b in range(d):
                exps[V[b]] += y[b]
            for val, e in exps.items():
                if e > cap[val]:
                    cap[val] = e
    return cap


def box_caps_full(inst):
    p, d, B, U, V, vals = inst["p"], inst["d"], inst["B"], inst["U"], inst["V"], inst["vals"]
    cap = {val: 0 for val in vals}
    for a in range(d):
        for b in range(d):
            cap[U[a + b]] += (B - 1) ** 2
    for b in range(d):
        cap[V[b]] += (B - 1)
    return cap


def full_query_analysis(inst, Umax=None):
    p, d, B, M = inst["p"], inst["d"], inst["B"], inst["M"]
    U, V, vals = inst["U"], inst["V"], inst["vals"]
    if Umax is None:
        Umax = M
    reps = {val: rational_reconstruct(val, p) for val in vals}
    for val, (u, v) in reps.items():
        assert (u - val * v) % p == 0 and gcd(v, p) == 1 and gcd(u, p) == 1
    cap_act = actual_caps_from_boxes(inst, Umax)
    cap_box = box_caps_full(inst)
    # exponents per term
    explist = []
    seen_act = {val: 0 for val in vals}
    for i in range(Umax):
        x = digits_of(i, B, d)
        for j in range(M):
            y = digits_of(j, B, d)
            exps = {val: 0 for val in vals}
            for a in range(d):
                for b in range(d):
                    exps[U[a + b]] += x[a] * y[b]
            for b in range(d):
                exps[V[b]] += y[b]
            explist.append(exps)
            for val, e in exps.items():
                if e > seen_act[val]:
                    seen_act[val] = e
    assert seen_act == cap_act, ("cap computation mismatch", inst["p"], seen_act, cap_act)
    # precompute powers
    pow_pos = {}
    pow_sgn = {}
    pow_rat_act = {}
    pow_rat_box = {}
    for val in vals:
        u, v = reps[val]
        sc = centered_residue(val, p)
        maxc = max(cap_act[val], cap_box[val])
        pow_pos[val] = [pow(val, e) for e in range(maxc + 1)]
        pow_sgn[val] = [pow(sc, e) for e in range(maxc + 1)]
        pow_rat_act[val] = [pow(u, e) * pow(v, cap_act[val] - e) for e in range(cap_act[val] + 1)]
        pow_rat_box[val] = [pow(u, e) * pow(v, cap_box[val] - e) for e in range(cap_box[val] + 1)]
    Spos = Ssgn = Srat_act = Srat_box = 0
    Z_int = N_act_int = N_box_int = 0
    max_pos = max_sgn = max_rat_act = 0
    for exps in explist:
        tp = ts = tr_a = tr_b = 1
        for val, e in exps.items():
            tp *= pow_pos[val][e]
            ts *= pow_sgn[val][e]
            tr_a *= pow_rat_act[val][e]
            tr_b *= pow_rat_box[val][e]
        Z_int += tp
        N_act_int += tr_a
        N_box_int += tr_b
        Spos += abs(tp)
        Ssgn += abs(ts)
        Srat_act += abs(tr_a)
        Srat_box += abs(tr_b)
        max_pos = max(max_pos, abs(tp))
        max_sgn = max(max_sgn, abs(ts))
        max_rat_act = max(max_rat_act, abs(tr_a))
    D_act_int = 1
    D_box_int = 1
    for val in vals:
        u, v = reps[val]
        D_act_int *= pow(v, cap_act[val])
        D_box_int *= pow(v, cap_box[val])
    assert N_act_int % p == (D_act_int % p) * (Z_int % p) % p
    assert N_box_int % p == (D_box_int % p) * (Z_int % p) % p
    nterms = Umax * M
    envs = {}
    for label, caps, repfn in (
        ("pos", None, None),
        ("sgn", None, None),
        ("rat_act", cap_act, reps),
        ("rat_box", cap_box, reps),
    ):
        pairs = []
        for val in vals:
            if label == "pos":
                h = val
                c = cap_act[val]
            elif label == "sgn":
                h = abs(centered_residue(val, p))
                c = cap_act[val]
            else:
                u, v = repfn[val]
                h = max(abs(u), v)
                c = caps[val]
            pairs.append((h, c))
        env = env_product_int(pairs)
        envs[label] = (env, nterms * env)
    targets = {}
    for label, S in (("pos", Spos), ("sgn", Ssgn), ("rat_act", Srat_act), ("rat_box", Srat_box)):
        targets[label] = target_bits_scalar(S)
    env_targets = {}
    for label in ("pos", "sgn", "rat_act", "rat_box"):
        env, nenv = envs[label]
        env_targets[label] = target_bits_scalar(nenv)
    return dict(
        inst=inst, Umax=Umax, reps=reps, cap_act=cap_act, cap_box=cap_box,
        explist=explist, Spos=Spos, Ssgn=Ssgn, Srat_act=Srat_act, Srat_box=Srat_box,
        Z_int=Z_int, N_act_int=N_act_int, N_box_int=N_box_int,
        D_act_int=D_act_int, D_box_int=D_box_int, nterms=nterms,
        targets=targets, env_targets=env_targets, envs=envs,
        max_pos=max_pos, max_sgn=max_sgn, max_rat_act=max_rat_act,
    )


def section2_boxes(report):
    report.append("\n" + "=" * 78)
    report.append("[2] Correlated exponent rectangles vs independent envelopes")
    report.append("=" * 78)

    def analyze_boxes(p, h=2):
        inst = make_prime_instance(p, h)
        d, B, M = inst["d"], inst["B"], inst["M"]
        U, V, vals = inst["U"], inst["V"], inst["vals"]
        reps = {val: rational_reconstruct(val, p) for val in vals}
        cap = actual_caps_from_boxes(inst, M)
        xboxes = list(prefix_boxes(M, B, d))
        yboxes = list(prefix_boxes(M, B, d))
        boxes = []
        for xr in xboxes:
            for yr in yboxes:
                # all vertices of the digit box (exact correlated max)
                xopts = [tuple(sorted(set((lo, hi - 1)))) for lo, hi in xr]
                yopts = [tuple(sorted(set((lo, hi - 1)))) for lo, hi in yr]
                corner_exps = []
                for xc in product(*xopts):
                    for yc in product(*yopts):
                        exps = {val: 0 for val in vals}
                        for a in range(d):
                            for b in range(d):
                                exps[U[a + b]] += xc[a] * yc[b]
                        for b in range(d):
                            exps[V[b]] += yc[b]
                        corner_exps.append(exps)
                emin = {val: min(e[val] for e in corner_exps) for val in vals}
                emax = {val: max(e[val] for e in corner_exps) for val in vals}
                max_r_corr = max_pos_corr = 0
                for exps in corner_exps:
                    tr = tp = 1
                    for val, e in exps.items():
                        u, v = reps[val]
                        Hh = cap[val]
                        tr *= (abs(u) ** e) * (v ** (Hh - e))
                        tp *= val ** e
                    max_r_corr = max(max_r_corr, tr)
                    max_pos_corr = max(max_pos_corr, tp)
                env_r_ind = env_p_ind = 1
                for val in vals:
                    u, v = reps[val]
                    Hh = cap[val]
                    f1 = (abs(u) ** emin[val]) * (v ** (Hh - emin[val]))
                    f2 = (abs(u) ** emax[val]) * (v ** (Hh - emax[val]))
                    env_r_ind *= max(f1, f2)
                    env_p_ind *= val ** emax[val]
                boxes.append(dict(
                    max_r_corr=max_r_corr, env_r_ind=env_r_ind,
                    max_pos_corr=max_pos_corr, env_p_ind=env_p_ind,
                    vertices=len(corner_exps),
                ))
        return boxes, reps, cap

    report.append("  For each official-d digits prefix box pair of full query i<M,j<M:")
    report.append("  p | boxes | corner<rect(rational) | max gap bits | rational corner > positive corner boxes | worst ratio")
    for p in (11, 13, 17, 19, 23, 29, 31):
        boxes, reps, cap = analyze_boxes(p, 2)
        cut = sum(1 for b in boxes if b["max_r_corr"] < b["env_r_ind"])
        gaps = [(b["env_r_ind"] // b["max_r_corr"]).bit_length() - 1
                for b in boxes if b["max_r_corr"] < b["env_r_ind"]]
        maxgap = max(gaps) if gaps else 0
        worse = [b for b in boxes if b["max_r_corr"] > b["max_pos_corr"]]
        worst_ratio = max((b["max_r_corr"] / b["max_pos_corr"] for b in worse), default=1.0)
        ratio_txt = f"{float(worst_ratio):.3f}" if worse else "-"
        report.append(
            f"  {p:2d} | {len(boxes):2d} | {cut:2d}/{len(boxes):2d} | {maxgap:3d} | {len(worse):2d} | {ratio_txt}"
        )
    # detailed p=19 case where correlated rational max exceeds correlated positive max
    boxes, reps, cap = analyze_boxes(19, 2)
    worst = max(boxes, key=lambda b: b["max_r_corr"] / b["max_pos_corr"])
    lr_bits = worst["max_r_corr"].bit_length() - 1
    lp_bits = worst["max_pos_corr"].bit_length() - 1
    le_bits = worst["env_r_ind"].bit_length() - 1
    ratio = float(worst["max_r_corr"] / worst["max_pos_corr"])
    report.append(
        f"  p=19 h=2 worst box: floor log2 correlated rational max={lr_bits}, "
        f"positive max={lp_bits}, independent rational envelope={le_bits}, "
        f"vertices={worst['vertices']}; ratio rational/positive={ratio:.2f}."
    )
    report.append(
        "  Note: log|term| is multi-affine in the digit coordinates, so its maximum on a box is at a vertex;\n"
        "  independent exponent rectangles relax the correlated exponent image and overestimate the rational envelope."
    )


# ---------------------------------------------------------------------------
# Section 3: actual lifted bases in small prime fields (m=1)
# ---------------------------------------------------------------------------

def section3_prime_fields(report):
    report.append("\n" + "=" * 78)
    report.append("[3] Actual lifted bases in small prime-field Hexagon instances (m=1)")
    report.append("=" * 78)
    report.append(
        "  Prime-field complete CRT target = H+3 bits, where H = bit_length(S) and S is the exact\n"
        "  sum of absolute cleared terms (so S < 2^H and retained product P >= 2^(H+3)).\n"
        "  target(rat) < target(orig) is the stopping-rule pass criterion."
    )

    primes = [7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101]
    report.append("\n  Full query i<M=q-1, j<M, h=2, tight actual caps vs natural full-box caps:")
    report.append("  p | d,B | #vals | exact target pos sgn rat | saving pos->rat vs sgn->rat | env target pos rat | box-cap rat target (delta vs pos)")
    box_fails = []
    tight_fails = []
    for p in primes:
        inst = make_prime_instance(p, 2)
        an = full_query_analysis(inst)
        tp = an["targets"]["pos"][0]
        ts = an["targets"]["sgn"][0]
        tr = an["targets"]["rat_act"][0]
        tb = an["targets"]["rat_box"][0]
        ep = an["env_targets"]["pos"][0]
        er = an["env_targets"]["rat_act"][0]
        if tr >= tp:
            tight_fails.append((p, tp, ts, tr))
        if tb >= tp:
            box_fails.append((p, tp, tb, tb - tp))
        report.append(
            f"  {p:3d} | {inst['d']},{inst['B']} | {len(inst['vals']):2d} | {tp:4d} {ts:4d} {tr:4d} | "
            f"{tp - tr:+4d} {ts - tr:+4d} | {ep:4d} {er:4d} | {tb:4d} ({tb - tp:+d})"
        )
    report.append(
        f"  tight-cap failures (rational target >= positive target): {len(tight_fails)}/{len(primes)} "
        f"instances: {tight_fails}"
    )
    report.append(
        f"  loose full-box-cap failures (rational target >= positive target): {len(box_fails)}/{len(primes)}; "
        f"p:delta = {[(x[0], x[3]) for x in box_fails]}"
    )

    # explicit repeated-base example p=7 h=2
    inst7 = make_prime_instance(7, 2)
    an7 = full_query_analysis(inst7)
    report.append("\n  Repeated-base / Hankel collision detail (p=7,h=2,d=2,B=4):")
    report.append(f"    U_k = {inst7['U']}, V_b = {inst7['V']}, distinct values = {an7['inst']['vals']}")
    for val in inst7["vals"]:
        u, v = an7["reps"][val]
        occ = []
        naive_caps = []
        for a in range(2):
            for b in range(2):
                if inst7["U"][a + b] == val:
                    occ.append(f"U_{a+b}(cell {a},{b})")
                    naive_caps.append((inst7["B"] - 1) ** 2)
        for b in range(2):
            if inst7["V"][b] == val:
                occ.append(f"V_{b}(cell {b})")
                naive_caps.append(inst7["B"] - 1)
        naive_single_cell_cap = max(naive_caps)
        under = naive_single_cell_cap < an7["cap_box"][val]
        report.append(
            f"    value {val}: rep=({u},{v}), occurrences={len(occ)} {occ}; "
            f"actual_query_cap={an7['cap_act'][val]}, full_box_cap={an7['cap_box'][val]}, "
            f"naive single-occurrence cap={naive_single_cell_cap} "
            f"({'UNDERCOUNTS full-box cap' if under else 'matches full-box cap'})."
        )

    # failure scan over h for small primes, with tight caps
    report.append("\n  Adversarial h-scan on actual small lifted bases (tight actual caps, full query):")
    report.append("  p | h values | fail vs pos (rat>=pos) | fail vs signed | envelope saves but target loses | example h: targets(pos,sgn,rat)")
    total_h = 0
    total_fail_pos = total_fail_sgn = total_env_lose = 0
    fail_examples_all = []
    for p in (7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43):
        inst0 = make_prime_instance(p, 2)
        g = inst0["g"]
        d, B = inst0["d"], inst0["B"]
        fail_pos = fail_sgn = env_lose = 0
        ex = []
        for h in range(1, p):
            inst = make_prime_instance(p, h, d, B, g)
            an = full_query_analysis(inst)
            tp = an["targets"]["pos"][0]
            ts = an["targets"]["sgn"][0]
            tr = an["targets"]["rat_act"][0]
            ep = an["env_targets"]["pos"][0]
            es = an["env_targets"]["sgn"][0]
            er = an["env_targets"]["rat_act"][0]
            total_h += 1
            if tr >= tp:
                fail_pos += 1
                total_fail_pos += 1
            if tr >= ts:
                fail_sgn += 1
                total_fail_sgn += 1
            if er < ep and tr >= tp:
                env_lose += 1
                total_env_lose += 1
            if (tr >= tp or tr >= ts or (er < ep and tr >= tp)) and len(ex) < 3:
                ex.append((h, tp, ts, tr, ep, es, er))
                if len(fail_examples_all) < 8:
                    fail_examples_all.append((p, h, tp, ts, tr, ep, es, er, "envelope_loses" if (er < ep and tr >= tp) else "fail"))
        report.append(
            f"  {p:2d} | {p - 1:2d} | {fail_pos:2d} | {fail_sgn:2d} | {env_lose:2d} | {ex[0][:4] if ex else '-'}"
        )
    report.append(
        f"  totals over {total_h} (p,h) instances: rat>=pos: {total_fail_pos}, rat>=sgn: {total_fail_sgn}, "
        f"envelope saves but exact target loses: {total_env_lose}."
    )
    report.append("  selected failing instances (p,h -> target pos,sgn,rat | env pos,sgn,rat):")
    for p, h, tp, ts, tr, ep, es, er, why in fail_examples_all:
        report.append(f"    p={p}, h={h}: target=({tp},{ts},{tr}), env=({ep},{es},{er}) [{why}]")

    # detailed p=7 h=1 denominator-dominates case and p=7 h=2 member
    for p, h in ((7, 1), (7, 2)):
        inst = make_prime_instance(p, h)
        an = full_query_analysis(inst)
        reps_txt = {val: an["reps"][val] for val in inst["vals"]}
        report.append(
            f"\n  detail p={p},h={h}: vals={inst['vals']}, reps={reps_txt}, caps_act={an['cap_act']}"
        )
        report.append(
            f"    exact S bits: pos={an['Spos'].bit_length()}, sgn={an['Ssgn'].bit_length()}, "
            f"rat={an['Srat_act'].bit_length()}; targets pos={an['targets']['pos'][0]}, "
            f"sgn={an['targets']['sgn'][0]}, rat={an['targets']['rat_act'][0]}; "
            f"envelopes pos={an['env_targets']['pos'][0]}, rat={an['env_targets']['rat_act'][0]}"
        )
        report.append(
            f"    exact max term bits: pos={an['max_pos'].bit_length()}, sgn={an['max_sgn'].bit_length()}, "
            f"rat={an['max_rat_act'].bit_length()}; D_int bit length={an['D_act_int'].bit_length()}"
        )

    # root evaluation, phase and extra prime exclusions for p=11 h=2
    report.append("\n  Root evaluation, rational log phase and additional prime exclusions (p=11,h=2):")
    p = 11
    inst = make_prime_instance(p, 2)
    an = full_query_analysis(inst)
    d, B, M, g, hval = inst["d"], inst["B"], inst["M"], inst["g"], inst["h"]
    vals = inst["vals"]
    reps = an["reps"]
    cap = an["cap_act"]
    # exclude counts on odd primes <= 500
    plist = [r for r in prime_list(3, 500) if r != p]
    orig_excl = []
    added_excl = []
    for r in plist:
        orig_bad = any(val % r == 0 for val in vals)
        rat_bad = orig_bad or any(reps[val][0] % r == 0 or reps[val][1] % r == 0 for val in vals)
        if orig_bad:
            orig_excl.append(r)
        elif rat_bad:
            added_excl.append(r)
    report.append(
        f"    primes<=500 (excluding p=11): total={len(plist)}, original-excluded={len(orig_excl)} "
        f"{orig_excl}, newly excluded by u or v={len(added_excl)} {added_excl}."
    )
    # choose auxiliary prime r
    r_aux = next(r for r in plist if r not in orig_excl and r not in added_excl)
    w = primitive_root_prime(r_aux)
    logs = {}
    x = 1
    for e in range(r_aux - 1):
        logs[x] = e
        x = x * w % r_aux
    # specialized values and logs
    log_val = {val: logs[val % r_aux] for val in vals}
    log_u = {val: logs[reps[val][0] % r_aux] for val in vals}
    log_v = {val: logs[reps[val][1] % r_aux] for val in vals}
    # bilinear matrix for U cells and V vector
    alpha = [[(log_u[inst["U"][a + b]] - log_v[inst["U"][a + b]]) for b in range(d)] for a in range(d)]
    beta = [(log_u[inst["V"][b]] - log_v[inst["V"][b]]) for b in range(d)]
    hankel_fail = sum(
        1 for a in range(d - 1) for b in range(d - 1) if alpha[a + 1][b] != alpha[a][b + 1]
    )
    C_phase = sum(cap[val] * log_v[val] for val in vals)
    # check every digit pair in full digit box B^d x B^d
    phase_checks = 0
    phase_fail = 0
    for xv in product(range(B), repeat=d):
        for yv in product(range(B), repeat=d):
            lhs = 1
            P = C_phase
            exps = {val: 0 for val in vals}
            for a in range(d):
                for b in range(d):
                    exps[inst["U"][a + b]] += xv[a] * yv[b]
                    P += xv[a] * yv[b] * alpha[a][b]
            for b in range(d):
                exps[inst["V"][b]] += yv[b]
                P += yv[b] * beta[b]
            for val, e in exps.items():
                u, v = reps[val]
                lhs = lhs * pow(u % r_aux, e, r_aux) % r_aux
                lhs = lhs * pow(v % r_aux, cap[val] - e, r_aux) % r_aux
            if lhs != pow(w, P % (r_aux - 1), r_aux):
                phase_fail += 1
            phase_checks += 1
    report.append(
        f"    auxiliary prime r={r_aux}, primitive root w={w}: Hankel failures={hankel_fail}, "
        f"phase/direct product checks={phase_checks}, failures={phase_fail}, constant C={C_phase % (r_aux - 1)}."
    )

    # full CRT reconstruction verification for actual prime fields
    report.append("\n  Prime-field signed CRT reconstruction verification (residues from specialized u,v; multiplier A=1):")
    report.append("  p,h,U | target bits | retained primes | P bits | P>2|N| | N_rec==N_exact | output count == actual")
    for p, h, Umax in ((7, 2, 6), (7, 2, 2), (11, 2, 10), (13, 2, 12)):
        inst = make_prime_instance(p, h)
        an = full_query_analysis(inst, Umax)
        target = an["targets"]["rat_act"][0]
        # exact N integer from stored N_act_int
        N_exact = an["N_act_int"]
        D_int = an["D_act_int"]
        reps = an["reps"]
        vals = inst["vals"]
        cap = an["cap_act"]
        # residue evaluation directly from specialized bases u_i,v_i mod r
        primes_used = []
        residues = []
        P = 1
        r_idx = 0
        candidates = [r for r in prime_list(3, 1000) if r != p]
        # skip primes dividing any D_int? direct term evaluation needs no invert;
        # but for log/root consistency skip primes dividing any base/u/v.
        while P.bit_length() < target:
            r = candidates[r_idx]
            r_idx += 1
            if any(val % r == 0 for val in vals):
                continue
            if any(reps[val][0] % r == 0 or reps[val][1] % r == 0 for val in vals):
                continue
            # direct homogenized sum mod r using yet another exponent loop
            # reuse explist and precompute factor powers
            tot = 0
            for exps in an["explist"]:
                tr = 1
                for val, e in exps.items():
                    u, v = reps[val]
                    Hh = cap[val]
                    tr = tr * pow(u % r, e, r) % r
                    tr = tr * pow(v % r, Hh - e, r) % r
                tot = (tot + tr) % r
            if tot != N_exact % r:
                raise AssertionError(("residue mismatch", p, r, tot, N_exact % r))
            primes_used.append(r)
            residues.append(tot)
            P *= r
        # CRT
        x = 0
        Mmod = 1
        for rem, mod in zip(residues, primes_used):
            k = ((rem - x) % mod) * pow(Mmod % mod, -1, mod) % mod
            x += Mmod * k
            Mmod *= mod
        N_rec = x - Mmod if x > Mmod // 2 else x
        Z_mod = (N_rec * pow(D_int % p, -1, p)) % p
        recovered_count = (-Z_mod) % p
        actual_count = 0
        cur = 1
        for i in range(Umax):
            if cur == inst["h"]:
                actual_count += 1
            cur = cur * inst["g"] % p
        ok_P = Mmod > 2 * abs(N_exact)
        ok_rec = (N_rec == N_exact)
        ok_cnt = (recovered_count == actual_count)
        if not (ok_P and ok_rec and ok_cnt):
            raise AssertionError(("prime reconstruction failed", p, Umax))
        report.append(
            f"  {p:2d},{h},{Umax:2d} | {target:3d} | {len(primes_used):2d} {primes_used[:6]}{'...' if len(primes_used) > 6 else ''} | "
            f"{Mmod.bit_length():4d} | {ok_P} | {ok_rec} | {recovered_count} == {actual_count}"
        )

    # negative-exponent coefficients on actual lifted bases (p=17,h=2)
    report.append("\n  Negative exponent coefficients on actual lifted bases (p=17,h=2; H_b=h^(B^b), exponent -y_b):")
    p = 17
    inst = make_prime_instance(p, 2)
    d, B, M, g, hval = inst["d"], inst["B"], inst["M"], inst["g"], inst["h"]
    # positive powers H_b = h^(B^b); V_b = H_b^{-1}
    Hb = [pow(hval, B ** b, p) for b in range(d)]
    U = inst["U"]
    vals = []
    for a in range(d):
        for b in range(d):
            if U[a + b] not in vals:
                vals.append(U[a + b])
    for x in Hb:
        if x not in vals:
            vals.append(x)
    reps = {val: rational_reconstruct(val, p) for val in vals}
    # exponents: U cells nonnegative; H_b exponent = -y_b in [-capY_b,0]
    # actual max y_b over j<M
    capY = [0] * d
    for j in range(M):
        y = digits_of(j, B, d)
        for b in range(d):
            capY[b] = max(capY[b], y[b])
    capU = {val: 0 for val in vals}
    for i in range(M):
        x = digits_of(i, B, d)
        for j in range(M):
            y = digits_of(j, B, d)
            exps = {val: 0 for val in vals}
            for a in range(d):
                for b in range(d):
                    exps[U[a + b]] += x[a] * y[b]
            for val, e in exps.items():
                capU[val] = max(capU[val], e)
    # exact cleared sums over i<M,j<M, with rational clearing for H_b range [-capY_b,0]
    # Combine occurrences by equal integer value (exps below merge U and H labels).
    labels = []
    for a in range(d):
        for b in range(d):
            labels.append(("U", U[a + b]))
    for b in range(d):
        labels.append(("H", Hb[b]))
    # distinct values for caps/reps; for homogenization we can keep occurrences labeled separately
    # caps per label occurrence: U cell caps? Better use merged values for U and separate Hb labels if collision,
    # since same integer base values can share clearing. Use distinct values for U and distinct H values separately;
    # if a value appears in both U and H, multiply exps and combine caps.
    # Simpler explicit sum: exponent of every distinct integer value.
    vals_all = []
    for _, v in labels:
        if v not in vals_all:
            vals_all.append(v)
    reps_all = {v: rational_reconstruct(v, p) for v in vals_all}
    # caps for each distinct value over domain including both U/H occurrences
    cap_all = {v: 0 for v in vals_all}
    # precompute per-term exps including negative H exponents; to clear negative H, shift by capH_label per value?
    # Use common multiplier u^{L_v} v^{U_v} where L_v=-min e_v, U_v=max e_v.
    emin = {v: 0 for v in vals_all}
    emax = {v: 0 for v in vals_all}
    exps_list = []
    for i in range(M):
        x = digits_of(i, B, d)
        for j in range(M):
            y = digits_of(j, B, d)
            exps = {v: 0 for v in vals_all}
            for a in range(d):
                for b in range(d):
                    exps[U[a + b]] += x[a] * y[b]
            for b in range(d):
                exps[Hb[b]] -= y[b]
            exps_list.append(exps)
            for v, e in exps.items():
                emin[v] = min(emin[v], e)
                emax[v] = max(emax[v], e)
    # homogenize with L_v=-min(0,emin), U_v=max(0,emax); cleared rational term u^{e+L} v^{U-e}
    # multiplier = u^L v^U ; original cleared multiplier a^L ; original cleared term a^{e+L}
    S_orig_neg = S_rat_neg = 0
    Z_neg_exact = N_neg_exact = 0
    D_orig_mod = 1
    D_rat_int = 1
    D_rat_mod = 1
    Ls = {}
    Us = {}
    for v in vals_all:
        L = max(0, -emin[v])
        Uu = max(0, emax[v])
        Ls[v] = L
        Us[v] = Uu
        D_orig_mod = D_orig_mod * pow(v, L, p) % p
        u, vv = reps_all[v]
        D_rat_int *= pow(u, L) * pow(vv, Uu)
        D_rat_mod = D_rat_mod * pow(u, L, p) * pow(vv, Uu, p) % p
    for exps in exps_list:
        tp = 1
        tr = 1
        for v, e in exps.items():
            tp *= pow(v, e + Ls[v])
            u, vv = reps_all[v]
            tr *= pow(u, e + Ls[v]) * pow(vv, Us[v] - e)
        Z_neg_exact += tp
        N_neg_exact += tr
        S_orig_neg += abs(tp)
        S_rat_neg += abs(tr)
    # Original cleared sum = M_orig * Z_orig; rational cleared sum N = M_rat * Z_orig,
    # so N == (M_rat / M_orig) * Z_cleared mod p.
    M_rat_over_Morig = D_rat_mod * pow(D_orig_mod % p, -1, p) % p
    assert N_neg_exact % p == M_rat_over_Morig * (Z_neg_exact % p) % p
    report.append(
        f"    distinct values={len(vals_all)}; L_v={ [Ls[v] for v in vals_all] }, U_v={ [Us[v] for v in vals_all] }; "
        f"cap widths L+U={ [Ls[v]+Us[v] for v in vals_all] }"
    )
    report.append(
        f"    cleared exact sums bits: original={S_orig_neg.bit_length()}, rational={S_rat_neg.bit_length()}; "
        f"targets orig={target_bits_scalar(S_orig_neg)[0]}, rat={target_bits_scalar(S_rat_neg)[0]}; "
        f"identity N == (M_rat/M_orig)*Z_cleared verified "
        f"(M_orig={D_orig_mod}, M_rat={D_rat_mod})."
    )
    report.append(
        f"    common multiplier D_rat bits={ (D_rat_int.bit_length() if D_rat_int else 0) }; "
        f"negative exponents require u_i unit (checked gcd(u_i,p)=1) and add bad-prime exclusions from u_i."
    )

    # p=1000003 scalar family (C10-E12 favorable family)
    report.append("\n  C10-E12 favorable prime family p=1000003 (actual lifted bases, d=4,B=32, m=1):")
    report.append("  h | distinct bases | nontrivial v>1 | sum log2 heights pos signed rat | exact box-cap target pos sgn rat | saving pos->rat bits")
    p = 1000003
    assert is_prime(p)
    d, B, n = official_digits(p)
    g = primitive_root_prime(p)
    Uvals = [pow(g, B ** k, p) for k in range(2 * d - 1)]
    # multiplicities of U_k value in d x d cells (Hankel)
    multU = []
    for k in range(2 * d - 1):
        cnt = sum(1 for a in range(d) for b in range(d) if a + b == k)
        multU.append(cnt)
    for h in (2, 3, 5, 7, 12345, p - 1):
        Vvals = [pow(pow(h, -1, p), B ** b, p) for b in range(d)]
        vals = []
        for v in Uvals + Vvals:
            if v not in vals:
                vals.append(v)
        reps = {val: rational_reconstruct_lattice(val, p) for val in vals}
        for val, (u, v) in reps.items():
            assert (u - val * v) % p == 0 and gcd(v, p) == 1
        # box caps: add multiplicities
        cap = {val: 0 for val in vals}
        for k, val in enumerate(Uvals):
            cap[val] += multU[k] * (B - 1) ** 2
        for b, val in enumerate(Vvals):
            cap[val] += (B - 1)
        # heights (float logs for the per-base table, exact products for targets)
        import math
        lp = ls = lr = 0.0
        nontriv = 0
        for val in vals:
            u, v = reps[val]
            if v > 1:
                nontriv += 1
            lp += math.log2(val)
            ls += math.log2(max(1, abs(centered_residue(val, p))))
            lr += math.log2(max(1, abs(u), v))
        env = {}
        for label in ("pos", "sgn", "rat"):
            pairs = []
            for val in vals:
                if label == "pos":
                    hv = val
                elif label == "sgn":
                    hv = max(1, abs(centered_residue(val, p)))
                else:
                    hv = max(abs(reps[val][0]), reps[val][1])
                pairs.append((hv, cap[val]))
            env[label] = target_bits_scalar(env_product_int(pairs))[0]
        report.append(
            f"  {h:7d} | {len(vals):2d} | {nontriv:2d} | {lp:7.2f} {ls:7.2f} {lr:7.2f} | "
            f"{env['pos']:7d} {env['sgn']:7d} {env['rat']:7d} | {env['pos'] - env['rat']:+7d}"
        )
    return dict(
        tight_fails=tight_fails, box_fails=box_fails,
        total_h=total_h, total_fail_pos=total_fail_pos,
        total_fail_sgn=total_fail_sgn, total_env_lose=total_env_lose,
        fail_examples=fail_examples_all,
    )


# ---------------------------------------------------------------------------
# Section 4: extension rings F16 and F25 (m>=2)
# ---------------------------------------------------------------------------

def ring_actual_bases(p, rule, q, g, h, d, B):
    m = len(rule)
    ghat = teich(g, q, rule)
    U = []
    cur = ghat
    for _ in range(2 * d - 1):
        U.append(cur)
        cur = r_pow(cur, B, rule, q)
    hhat = teich(h, q, rule)
    hinv = r_pow(hhat, q - 2, rule, q)
    V = []
    cur = hinv
    for _ in range(d):
        V.append(cur)
        cur = r_pow(cur, B, rule, q)
    return U, V


def eval_poly_mod(coeffs, t, r):
    val = 0
    for c in reversed(coeffs):
        val = (val * t + c) % r
    return val


def ring_run_case(name, p, rule, q, g, h, d, B, Umax, nu=0, report=None):
    m = len(rule)
    M = q - 1
    n = ceil_log2(q)
    U, V = ring_actual_bases(p, rule, q, g, h, d, B)
    vals = []
    for a in range(d):
        for b in range(d):
            if U[a + b] not in vals:
                vals.append(U[a + b])
    for b in range(d):
        if V[b] not in vals:
            vals.append(V[b])
    reps = {}
    for val in vals:
        valid, raw = vector_rr(val, q, rule)
        reps[val] = valid
    # exponents and caps over query i<Umax, j<M
    explist = []
    caps = {val: 0 for val in vals}
    for i in range(Umax):
        x = digits_of(i, B, d)
        for j in range(M):
            y = digits_of(j, B, d)
            exps = {val: 0 for val in vals}
            for a in range(d):
                for b in range(d):
                    exps[U[a + b]] += x[a] * y[b]
            for b in range(d):
                exps[V[b]] += y[b]
            explist.append((i, j, exps))
            for val, e in exps.items():
                if e > caps[val]:
                    caps[val] = e
    D_int = 1
    for val in vals:
        D_int *= pow(reps[val][1], caps[val])
    D_mod = D_int % q
    # ring sums
    Z_ring = (0,) * m
    N_ring = (0,) * m
    for i, j, exps in explist:
        tr = (1 % q,) + (0,) * (m - 1)
        tn = (1 % q,) + (0,) * (m - 1)
        for val, e in exps.items():
            Hh = caps[val]
            u, v = reps[val]
            tr = r_mul(tr, r_pow(val, e, rule, q), rule, q)
            fac = r_scalar_mul(r_pow(u, e, rule, q), pow(v, Hh - e, q), q)
            tn = r_mul(tn, fac, rule, q)
        Z_ring = r_add(Z_ring, tr, q)
        N_ring = r_add(N_ring, tn, q)
    assert N_ring == r_scalar_mul(Z_ring, D_mod, q)
    # actual count in R filter: sum should be -count * 1 mod q
    actual_count = 0
    cur = (1 % p,) + (0,) * (m - 1)
    for i in range(Umax):
        if cur == h:
            actual_count += 1
        cur = f_mul(cur, g, rule, p)
    expected_Z = tuple(((-actual_count) % q,) + (0,) * (m - 1))
    assert Z_ring == expected_Z, (name, Z_ring, expected_Z)
    # exact integer polynomial Z,N
    pow_orig = {val: [polypow(list(val), e) for e in range(caps[val] + 1)] for val in vals}
    pow_u = {val: [polypow(list(reps[val][0]), e) for e in range(caps[val] + 1)] for val in vals}
    Z_poly = [0]
    N_poly = [0]
    for i, j, exps in explist:
        tp = [1]
        tn = [1]
        for val, e in exps.items():
            Hh = caps[val]
            u, v = reps[val]
            tp = polymul(tp, pow_orig[val][e])
            tn = polymul(tn, [c * pow(v, Hh - e) for c in pow_u[val][e]])
        Z_poly = polyadd(Z_poly, tp)
        N_poly = polyadd(N_poly, tn)
    # coefficientwise congruence N == D Z mod q
    deg = max(len(N_poly), len(Z_poly))
    for k in range(deg):
        nk = N_poly[k] if k < len(N_poly) else 0
        zk = Z_poly[k] if k < len(Z_poly) else 0
        if (nk - D_int * zk) % q != 0:
            raise AssertionError(("ring polynomial congruence", name, k))
    zi = poly_mod_fnu(Z_poly, rule, q, nu)
    zNi = poly_mod_fnu(N_poly, rule, q, nu)
    L1z = sum(abs(c) for c in zi)
    L1n = sum(abs(c) for c in zNi)
    H_z = L1z.bit_length()
    H_n = L1n.bit_length()
    G0_z = 2 * m * (H_z + 3)
    G0_n = 2 * m * (H_n + 3)
    # choose primes and roots for F_nu
    primes = []
    roots = []
    W = 1
    r = 3
    while W.bit_length() <= G0_n + 20:
        if is_prime(r) and r != p:
            Fcoef_mod = [-(rule[i] + (nu * q if i == 0 else 0)) for i in range(m)] + [1]
            rs = [t for t in range(r) if eval_poly_mod([c % r for c in Fcoef_mod], t, r) == 0]
            chosen = None
            for t in rs:
                ok = True
                for val in vals:
                    if eval_poly_mod(list(val), t, r) == 0:
                        ok = False
                        break
                    u, v = reps[val]
                    if v % r == 0 or eval_poly_mod(list(u), t, r) == 0:
                        ok = False
                        break
                if ok:
                    chosen = t
                    break
            if chosen is not None:
                primes.append(r)
                roots.append(chosen)
                W *= r
        r += 2
    # CRT T_W
    x = 0
    Mmod = 1
    for rem, mod in zip(roots, primes):
        k = ((rem - x) % mod) * pow(Mmod % mod, -1, mod) % mod
        x += Mmod * k
        Mmod *= mod
    T = x
    assert Mmod == W
    # F_nu(T) mod W and C_W synthetic division
    Fcoef = [-(rule[i] + (nu * q if i == 0 else 0)) for i in range(m)] + [1]
    FvalT = eval_poly_mod([c % W for c in Fcoef], T, W)
    num = Fcoef[:]
    num[0] = (num[0] - FvalT) % W
    cvec = [0] * m
    cvec[m - 1] = num[m] % W
    for k in range(m - 1, 0, -1):
        cvec[k - 1] = (num[k] + T * cvec[k]) % W
    assert (num[0] + T * cvec[0]) % W == 0
    lat = []
    for i in range(m - 1):
        vec = [0] * m
        vec[i] = W
        lat.append(vec)
    lat.append(cvec[:])
    Bred, _ = lll_fraction(lat)
    UW = Bred[0]
    LW = sum(abs(x) for x in UW)
    # annihilation check
    def rem_poly_mod_fnu_mod_r(poly, r):
        P = [c % r for c in poly]
        for k in range(len(P) - 1, m - 1, -1):
            cc = P[k]
            if cc:
                P[k] = 0
                for i, ri in enumerate(rule):
                    add = cc * ri
                    if i == 0:
                        add += cc * nu * q
                    P[k - m + i] = (P[k - m + i] + add) % r
        return [c % r for c in P[:m]]

    ann_all = True
    for rr, tt in zip(primes, roots):
        prod = [0] * (m + 1)
        for k in range(m):
            prod[k] = (prod[k] - tt * UW[k]) % rr
            prod[k + 1] = (prod[k + 1] + UW[k]) % rr
        if any(rem_poly_mod_fnu_mod_r(prod, rr)):
            ann_all = False
            break
    assert ann_all
    nonzero_mod_p = any(x % p != 0 for x in UW)
    assert nonzero_mod_p
    Anu = max(1, nu * q + sum(rule))
    lhs_small = ((Anu ** (2 * m - 2)) * LW) ** (2 * m)
    rhs_small = W ** (2 * m - 1)
    small_ok = lhs_small <= rhs_small
    assert small_ok
    # global multiplier A = U_W (one block), L = A*N mod F_nu
    A = UW[:]
    Lpoly = poly_mod_fnu(polymul(A, zNi), rule, q, nu)
    L1L = sum(abs(x) for x in Lpoly)
    bound_ok = 8 * L1L <= W
    assert bound_ok
    js = [j for j in range(m) if A[j] % p != 0]
    j = js[0]
    cL = Lpoly[j]
    residues_N = []
    for rr, tt in zip(primes, roots):
        nt = eval_poly_mod([c % rr for c in N_poly], tt, rr)
        residues_N.append((A[j] % rr) * nt % rr)
    if not all(cL % rr == rem for rr, rem in zip(primes, residues_N)):
        raise AssertionError(("ring residue mismatch", name))
    x = 0
    Mmod = 1
    for rem, mod in zip(residues_N, primes):
        k = ((rem - x) % mod) * pow(Mmod % mod, -1, mod) % mod
        x += Mmod * k
        Mmod *= mod
    c_rec = x - Mmod if x > Mmod // 2 else x
    assert c_rec == cL
    recovered_count = (-c_rec * pow(D_mod, -1, q) * pow(A[j] % q, -1, q)) % q
    assert recovered_count == actual_count
    return dict(
        name=name, p=p, q=q, m=m, n=n, rule=rule, d=d, B=B, Umax=Umax, nu=nu, U=U, V=V, vals=vals,
        reps=reps, caps=caps, nterms=len(explist), actual_count=actual_count,
        Z_ring=Z_ring, N_ring=N_ring, D_int=D_int, D_mod=D_mod,
        degZ=len(Z_poly) - 1, degN=len(N_poly) - 1,
        L1z=L1z, L1n=L1n, H_z=H_z, H_n=H_n, G0_z=G0_z, G0_n=G0_n,
        zi=zi, zNi=zNi, nprimes=len(primes), primes=primes, roots=roots,
        W=W, T=T, cvec=cvec, UW=UW, L1UW=LW, Anu=Anu, small_ok=small_ok,
        Lpoly=Lpoly, L1L=L1L, bound_ok=bound_ok, j=j, A_j_mod_q=A[j] % q,
        c_rec=c_rec, recovered_count=recovered_count,
    )


def ring_phase_and_exclusions(report, name, p, rule, q, g, h, d, B, Umax, nu=0):
    m = len(rule)
    M = q - 1
    U, V = ring_actual_bases(p, rule, q, g, h, d, B)
    vals = []
    for a in range(d):
        for b in range(d):
            if U[a + b] not in vals:
                vals.append(U[a + b])
    for b in range(d):
        if V[b] not in vals:
            vals.append(V[b])
    reps = {val: vector_rr(val, q, rule)[0] for val in vals}
    # caps actual for query
    explist = []
    caps = {val: 0 for val in vals}
    for i in range(Umax):
        x = digits_of(i, B, d)
        for j in range(M):
            y = digits_of(j, B, d)
            exps = {val: 0 for val in vals}
            for a in range(d):
                for b in range(d):
                    exps[U[a + b]] += x[a] * y[b]
            for b in range(d):
                exps[V[b]] += y[b]
            explist.append(exps)
            for val, e in exps.items():
                caps[val] = max(caps[val], e)
    # exclusion/root counts on primes <= 500, nu=0
    Fcoef = [-(rule[i] + (nu * q if i == 0 else 0)) for i in range(m)] + [1]
    primes_range = [r for r in prime_list(3, 500) if r != p]
    with_root = 0
    orig_usable = 0
    rat_usable = 0
    lost_primes = []
    extra_roots_lost = 0
    for r in primes_range:
        rs = [t for t in range(r) if eval_poly_mod([c % r for c in Fcoef], t, r) == 0]
        if not rs:
            continue
        with_root += 1
        orig_roots = []
        rat_roots = []
        for t in rs:
            if all(eval_poly_mod(list(val), t, r) != 0 for val in vals):
                orig_roots.append(t)
                ok = True
                for val in vals:
                    u, v = reps[val]
                    if v % r == 0 or eval_poly_mod(list(u), t, r) == 0:
                        ok = False
                        break
                if ok:
                    rat_roots.append(t)
        if orig_roots:
            orig_usable += 1
            if rat_roots:
                rat_usable += 1
            else:
                lost_primes.append(r)
        extra_roots_lost += len(orig_roots) - len(rat_roots)
    # choose first usable (r,t) for both
    chosen = None
    for r in primes_range:
        rs = [t for t in range(r) if eval_poly_mod([c % r for c in Fcoef], t, r) == 0]
        for t in rs:
            if all(eval_poly_mod(list(val), t, r) != 0 for val in vals):
                ok = True
                for val in vals:
                    u, v = reps[val]
                    if v % r == 0 or eval_poly_mod(list(u), t, r) == 0:
                        ok = False
                        break
                if ok:
                    chosen = (r, t)
                    break
        if chosen:
            break
    r_aux, t_aux = chosen
    w = primitive_root_prime(r_aux)
    logs = {}
    x = 1
    for e in range(r_aux - 1):
        logs[x] = e
        x = x * w % r_aux
    val_at = {val: eval_poly_mod(list(val), t_aux, r_aux) for val in vals}
    u_at = {val: eval_poly_mod(list(reps[val][0]), t_aux, r_aux) for val in vals}
    v_at = {val: reps[val][1] % r_aux for val in vals}
    assert all(val_at[val] and u_at[val] and v_at[val] for val in vals)
    lval = {val: logs[val_at[val]] for val in vals}
    lu = {val: logs[u_at[val]] for val in vals}
    lv = {val: logs[v_at[val]] for val in vals}
    alpha = [[(lu[U[a + b]] - lv[U[a + b]]) for b in range(d)] for a in range(d)]
    beta = [(lu[V[b]] - lv[V[b]]) for b in range(d)]
    hankel_fail = sum(
        1 for a in range(d - 1) for b in range(d - 1) if alpha[a + 1][b] != alpha[a][b + 1]
    )
    C_phase = sum(caps[val] * lv[val] for val in vals)
    # verify log phase for every query term
    phase_ok = 0
    for exps in explist:
        P = C_phase
        lhs = 1
        for val, e in exps.items():
            P += e * (lu[val] - lv[val])
            lhs = lhs * pow(u_at[val], e, r_aux) % r_aux
            lhs = lhs * pow(v_at[val], caps[val] - e, r_aux) % r_aux
        if lhs != pow(w, P % (r_aux - 1), r_aux):
            raise AssertionError(("ring phase", name))
        phase_ok += 1
    report.append(
        f"    {name}: primes<=500 with F_nu roots={with_root}, original-usable primes={orig_usable}, "
        f"rational-usable={rat_usable}, primes lost={len(lost_primes)} {lost_primes[:8]}, "
        f"extra lost (prime,root) choices={extra_roots_lost}."
    )
    report.append(
        f"      chosen auxiliary (r,t)=({r_aux},{t_aux}), w={w}: Hankel failures={hankel_fail}, "
        f"query-term log phase checks={phase_ok}, failures=0, constant C={C_phase % (r_aux - 1)}."
    )


def section4_extension(report):
    report.append("\n" + "=" * 78)
    report.append("[4] Actual lifted bases in extension rings F16 and F25 (m>=2)")
    report.append("=" * 78)
    # ring fixtures
    fixtures = [
        ("F25", 5, (3, 0), 25, (1, 1), f_pow((1, 1), 3, (3, 0), 5), 3, 4),
        ("F16", 2, (1, 1, 0, 0), 16, (0, 0, 1, 0), (0, 0, 1, 1), 3, 4),
    ]
    # verify h = g^3 for F16 fixture
    assert f_pow((0, 0, 1, 0), 3, (1, 1, 0, 0), 2) == (0, 0, 1, 1)
    report.append("  Common-scalar-denominator vector reconstruction u(Y) == a(Y)*v mod q, gcd(v,q)=1:")
    for name, p, rule, q, g, h, d, B in fixtures:
        m = len(rule)
        U, V = ring_actual_bases(p, rule, q, g, h, d, B)
        vals = []
        for a in range(d):
            for b in range(d):
                if U[a + b] not in vals:
                    vals.append(U[a + b])
        for b in range(d):
            if V[b] not in vals:
                vals.append(V[b])
        report.append(f"  {name}: p={p}, m={m}, q={q}, d={d}, B={B}; U={U}; V={V}; distinct vals={len(vals)}")
        for val in vals:
            valid, raw = vector_rr(val, q, rule)
            hv = max(valid[1], max(abs(x) for x in valid[0]))
            pos_h = max(val)
            sgn_h = max(abs(centered_residue(x, q)) for x in val)
            report.append(
                f"    base {val}: valid (u,v)=({valid[0]},{valid[1]}) h={hv}; "
                f"positive coeff max={pos_h}, signed v=1 coeff max={sgn_h}; raw-unrestricted h={max(raw[1], max(abs(x) for x in raw[0]))}"
            )
    # scan failed non-unit denominator candidates over all g,h, d=2,3
    report.append("\n  Failed non-unit denominator scan over actual lifted bases (all primitive g, all h in F_q^*, d=2,3):")
    for name, p, rule, q, dlist in (("F16", 2, (1, 1, 0, 0), 16, (2, 3)), ("F25", 5, (3, 0), 25, (2, 3))):
        m = len(rule)
        els = field_elements(p, m)
        total = nontriv = failed = 0
        best_example = None
        for g in els:
            if field_order(g, rule, p, q) != q - 1:
                continue
            for h in els:
                for d in dlist:
                    n_q = ceil_log2(q)
                    B = 1 << ((n_q + d - 1) // d)
                    U, V = ring_actual_bases(p, rule, q, g, h, d, B)
                    vals = set()
                    for a in range(d):
                        for b in range(d):
                            vals.add(U[a + b])
                    for b in range(d):
                        vals.add(V[b])
                    for val in vals:
                        valid, raw = vector_rr(val, q, rule)
                        hv = max(valid[1], max(abs(x) for x in valid[0]))
                        hr = max(raw[1], max(abs(x) for x in raw[0]))
                        total += 1
                        if valid[1] > 1:
                            nontriv += 1
                        if hr < hv and gcd(raw[1], q) != 1:
                            failed += 1
                            gap = hv - hr
                            if best_example is None or gap > best_example[0]:
                                best_example = (gap, val, valid, hv, raw, hr, g, h, d)
        report.append(
            f"    {name}: base instances checked={total}, valid nontrivial v>1={nontriv}, "
            f"unrestricted non-unit candidate with smaller h={failed}."
        )
        if best_example:
            gap, val, valid, hv, raw, hr, g, h, d = best_example
            report.append(
                f"      example: base={val}; valid (u,v)=({valid[0]},{valid[1]}) h={hv} vs "
                f"non-unit v={raw[1]} (u={raw[0]}) h={hr} gcd(v,q)={gcd(raw[1], q)} -> MUST reject (gap {gap})."
            )
    # power identity in R for representative fixtures
    report.append("\n  Homogenized power identity in R (a^e v^H == u^e v^(H-e) mod q), e=0..6, H=6:")
    id_checks = 0
    for name, p, rule, q, g, h, d, B in fixtures:
        U, V = ring_actual_bases(p, rule, q, g, h, d, B)
        vals = set(U + V)
        for val in vals:
            u, v = vector_rr(val, q, rule)[0]
            for e in range(7):
                lhs = r_scalar_mul(r_pow(val, e, rule, q), pow(v, 6, q), q)
                rhs = r_scalar_mul(r_pow(u, e, rule, q), pow(v, 6 - e, q), q)
                if lhs != rhs:
                    raise AssertionError(("ring power identity", name, val, e))
                id_checks += 1
    report.append(f"    checks={id_checks}, failures=0.")

    # exact ring query cases and full LLL/CRT reconstruction verification
    report.append("\n  Exact ring query sums and revised multiplier/reconstruction verification:")
    report.append("  case | U | terms | cap sum | Z_ring=-count | G0 orig(Hz) -> rat(Hn) | target saving | block primes Wbits | LLL UW L1bits | L1(L)<W/8 | count rec")
    cases = [
        ("F25", 5, (3, 0), 25, (1, 1), f_pow((1, 1), 3, (3, 0), 5), 3, 4, 2, 0),
        ("F25", 5, (3, 0), 25, (1, 1), f_pow((1, 1), 3, (3, 0), 5), 3, 4, 5, 0),
        ("F16", 2, (1, 1, 0, 0), 16, (0, 0, 1, 0), (0, 0, 1, 1), 3, 4, 5, 0),
    ]
    ring_results = []
    for name, p, rule, q, g, h, d, B, Umax, nu in cases:
        res = ring_run_case(name, p, rule, q, g, h, d, B, Umax, nu)
        ring_results.append(res)
        report.append(
            f"  {name} | {Umax} | {res['nterms']} | {sum(res['caps'].values())} | {res['Z_ring']} "
            f"(count={res['actual_count']}) | {res['G0_z']}(H={res['H_z']}) -> {res['G0_n']}(H={res['H_n']}) | "
            f"{res['G0_z'] - res['G0_n']:+d} bits ({(res['G0_z'] - res['G0_n']) / res['G0_z'] * 100:.1f}%) | "
            f"{res['nprimes']}/{res['W'].bit_length()} | {res['L1UW'].bit_length()} | {res['bound_ok']} | {res['recovered_count']}"
        )
    for res in ring_results:
        report.append(
            f"  detail {res['name']} Umax={res['Umax']} actual_count={res['actual_count']} recovered={res['recovered_count']}: "
            f"nu={res['nu']}, A_nu={res['Anu']}, D_int bits={res['D_int'].bit_length()}, D mod q={res['D_mod']}, "
            f"z L1 bits={res['H_z']}, zN L1 bits={res['H_n']}, W bits={res['W'].bit_length()}, "
            f"U_W mod p={[x % res['p'] for x in res['UW']]}, annihilation=yes, smallness={res['small_ok']}, "
            f"L1(L) bits={res['L1L'].bit_length()}, L1(L)*8<=W={res['bound_ok']}, "
            f"j={res['j']}, a_j' mod q={res['A_j_mod_q']}, "
            f"c residue match=yes, c mod q={res['c_rec'] % res['q']}, recovered count={res['recovered_count']}."
        )
    # root evaluation/exclusions in rings
    report.append("\n  Extension-ring root evaluation and extra bad-prime/root exclusions:")
    for name, p, rule, q, g, h, d, B in fixtures:
        ring_phase_and_exclusions(report, name, p, rule, q, g, h, d, B, 5, 0)

    # n=256 formula table with reduction/multiplier terms
    report.append("\n  Realistic n=256 complete-target accounting incl. reduction/multiplier factors:")
    n = 256
    q = 1 << n
    d, B, _ = official_digits(q)
    E = d * d * B * B + d * B
    R0 = (E + 1) * (n + 1) ** 10
    logR0 = ceil_log2(R0)
    logAnu = ceil_log2(2 * R0 * q)
    report.append(f"    n={n}, d={d}, B={B}, E={E}, ceil_log2 R0={logR0}, ceil_log2 A_nu={logAnu}")
    n256_rows = []
    for m in (1, 2, 3, 4, 7):
        logmq = ceil_log2(m * q)
        K = (m - 1) * E
        base_term = E * logmq
        red_term = K * logAnu
        H_naive = 1 + 2 * n + base_term + red_term
        save_half = base_term // 2
        h_exp = (n * m + (m + 1) - 1) // (m + 1)
        logmh = ceil_log2(m * (1 << h_exp))
        save_typ = E * (logmq - logmh)
        H_typ = H_naive - save_typ
        G0_naive = 2 * m * (H_naive + 3) if m >= 2 else H_naive + 3
        G0_typ = 2 * m * (H_typ + 3) if m >= 2 else H_typ + 3
        D0 = m + ceil_log2(m) + (2 * m - 2) * logAnu
        h0 = 2 * m * D0
        n256_rows.append((m, H_naive, H_typ, G0_naive, G0_typ, save_typ, red_term, base_term))
        report.append(
            f"    m={m}: logmq={logmq}, H_naive={H_naive}, base={base_term}, red={red_term}, "
            f"half-base saving={save_half} ({100*save_half/H_naive:.1f}%), "
            f"typical log(mh)={logmh}, typical base saving={save_typ} ({100*save_typ/H_naive:.1f}%), "
            f"H_typ={H_typ}, G0_naive={G0_naive}, G0_typ={G0_typ} "
            f"(G0 save {100*(G0_naive-G0_typ)/G0_naive:.1f}%), D0={D0}, h0={h0}"
        )
    return dict(ring_results=ring_results, n256_rows=n256_rows)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    print("C11-23 adversarial denominator stress test for rational reconstructed bases")
    print("Deterministic Python 3.13 stdlib; exact arithmetic on finite toys.\n")
    sections = []
    t0 = time.perf_counter()
    sec1 = []
    section1_formal(sec1)
    t1 = time.perf_counter()
    sec2 = []
    section2_boxes(sec2)
    t2 = time.perf_counter()
    sec3 = []
    stats3 = section3_prime_fields(sec3)
    t3 = time.perf_counter()
    sec4 = []
    stats4 = section4_extension(sec4)
    t4 = time.perf_counter()
    print("\n".join(sec1))
    print("\n".join(sec2))
    print("\n".join(sec3))
    print("\n".join(sec4))
    # Section 5: stopping-rule summary (computed)
    print("\n" + "=" * 78)
    print("[5] Stopping-rule verdict (exact finite/toy; no asymptotic exponent claim)")
    print("=" * 78)
    print("  Criterion: for an instance/domain and admissible gcd(v,M)=1 reps, pass iff the")
    print("  complete CRT bit target (m=1: H+3 with exact sum S<2^H; m>=2: G0=2m(H+3)")
    print("  including unchanged A_nu^((m-1)E) reduction and LLL multiplier factors) strictly")
    print("  decreases. Reject general proposal if best reps fail to reduce that target or if")
    print("  only loose/denominator-dominated envelope savings appear.")
    print(f"  Prime fields: tight-cap full query h=2 failures: {len(stats3['tight_fails'])}/{22} (p={stats3['tight_fails']});")
    print(f"  loose full-box caps h=2 failures: {len(stats3['box_fails'])}/22 (p/delta={[(x[0],x[3]) for x in stats3['box_fails']]}).")
    print(f"  h-scan over {stats3['total_h']} actual instances: rat>=pos {stats3['total_fail_pos']}, "
          f"rat>=signed {stats3['total_fail_sgn']}, envelope saves but exact target loses {stats3['total_env_lose']}.")
    rr = stats4["ring_results"]
    print(f"  Exact ring toys (queries Umax=2,5 F25; 5 F16) do reduce G0: "
          f"{[(r['name'], r['Umax'], r['G0_z'], r['G0_n'], r['recovered_count']) for r in rr]}.")
    print("  Asymptotic n=256: unchanged reduction term + LLL/multiplier factors keep G0 controlled;")
    print("  typical common-denominator vector base-term saving fraction 1/(m+1) only:")
    for m, Hn, Ht, G0n, G0t, st, red, base in stats4["n256_rows"]:
        print(f"    m={m}: H {Hn} -> {Ht} ({100*(Hn-Ht)/Hn:.1f}%), G0 {G0n} -> {G0t} ({100*(G0n-G0t)/G0n:.1f}%), reduction term {red}")
    print("  VERDICT: STOP the general rational-basis proposal (fails on actual small instances,")
    print("  loses savings under box/loose caps, and reduction/multiplier terms dominate m>=2).")
    print("  RETAIN only an instance-checked optional prime-field m=1 constant-factor hybrid with")
    print("  tight caps and v=1 fallback; no O(n^(1/3)), ECDLP or index-calculus claim.")
    elapsed = time.perf_counter() - START
    print("\n=== RUNTIME ===")
    print(f"Section 1 (formal/controls): {t1 - t0:.3f} s")
    print(f"Section 2 (correlated boxes): {t2 - t1:.3f} s")
    print(f"Section 3 (prime fields): {t3 - t2:.3f} s")
    print(f"Section 4 (extension rings + n=256): {t4 - t3:.3f} s")
    print(f"Total elapsed: {elapsed:.3f} s")


if __name__ == "__main__":
    main()
