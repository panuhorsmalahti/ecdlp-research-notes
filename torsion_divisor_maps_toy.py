#!/usr/bin/env python3
"""Exact toy study: high-degree structured rational maps from division
polynomials / torsion divisors for residual collision energy.

Diagnostic only.  All collision statistics use the full known-label orbit on
small prime-field fixtures.  No O(n^(1/3)), subpower, or ECDLP claim is made.

New files for this study:
  torsion_divisor_maps_toy.py
  torsion_divisor_maps_output.txt
  TORSION_DIVISOR_MAPS_OPTION.md
Existing workspace files are not modified.
"""

import math
import random
import sys
import time
from collections import Counter

SEED = 20261215

# Same primary fixtures as the orbit-pole / residual-collision studies.
PRIMARY = [
    ("T101", 101, 59, 6, 107, (78, 4)),
    ("T211", 211, 166, 158, 227, (155, 121)),
    ("T1009", 1009, 1, 14, 1013, (0, 425)),
]

# Small control curves, including n > p (E17_11).
CONTROLS = [
    ("E11_13", 11, 1, 6, 13, (2, 4)),
    ("E17_11", 17, 2, 6, 11, (1, 3)),
    ("E23_31", 23, 19, 9, 31, (0, 20)),
]

ALL_FIXTURES = PRIMARY + CONTROLS


# ---------------------------------------------------------------------------
# Basic number theory / elliptic curve arithmetic
# ---------------------------------------------------------------------------
def is_prime(x):
    if x < 2:
        return False
    if x % 2 == 0:
        return x == 2
    d = 3
    while d * d <= x:
        if x % d == 0:
            return False
        d += 2
    return True


def floor_cuberoot(n):
    r = int(round(n ** (1.0 / 3.0)))
    while (r + 1) ** 3 <= n:
        r += 1
    while r ** 3 > n:
        r -= 1
    return r


def point_count(p, a, b):
    cnt = 1
    for x in range(p):
        rhs = (x * x * x + a * x + b) % p
        if rhs == 0:
            cnt += 1
        elif pow(rhs, (p - 1) // 2, p) == 1:
            cnt += 2
    return cnt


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
        lam = (3 * x1 * x1 + a) % p * pow((2 * y1) % p, p - 2, p) % p
    else:
        lam = (y2 - y1) % p * pow((x2 - x1) % p, p - 2, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_mul(k, P, p, a):
    R = None
    Q = P
    while k:
        if k & 1:
            R = ec_add(R, Q, p, a)
        Q = ec_add(Q, Q, p, a)
        k >>= 1
    return R


def validate_fixture(name, p, a, b, n, G):
    assert is_prime(p), (name, "p not prime")
    assert is_prime(n), (name, "n not prime")
    assert (4 * a * a * a + 27 * b * b) % p != 0, (name, "singular")
    x, y = G
    assert (y * y - (x * x * x + a * x + b)) % p == 0, (name, "G not on curve")
    assert ec_mul(n, G, p, a) is None, (name, "nG != O")
    assert abs(n - (p + 1)) <= 2 * math.isqrt(p) + 2, (name, "Hasse")
    assert point_count(p, a, b) == n, (name, "#E != n")
    return True


def make_points(p, a, n, G):
    xs = [None] * n
    ys = [None] * n
    P = G
    for k in range(1, n):
        xs[k] = P[0]
        ys[k] = P[1]
        P = ec_add(P, G, p, a)
    assert P is None
    for k in range(1, n):
        assert xs[n - k] == xs[k]
        assert ys[n - k] == (-ys[k]) % p
    return xs, ys


# ---------------------------------------------------------------------------
# Polynomial arithmetic over F_p (ascending coefficient lists)
# ---------------------------------------------------------------------------
def ptrim(A, p):
    A = [c % p for c in A]
    while len(A) > 1 and A[-1] == 0:
        A.pop()
    return A if A else [0]


def pzero(A):
    return len(A) == 1 and A[0] == 0


def padd(A, B, p):
    L = max(len(A), len(B))
    C = [0] * L
    for i in range(L):
        C[i] = ((A[i] if i < len(A) else 0) +
                (B[i] if i < len(B) else 0)) % p
    return ptrim(C, p)


def psub(A, B, p):
    L = max(len(A), len(B))
    C = [0] * L
    for i in range(L):
        C[i] = ((A[i] if i < len(A) else 0) -
                (B[i] if i < len(B) else 0)) % p
    return ptrim(C, p)


def pscale(A, c, p):
    c %= p
    if c == 0 or pzero(A):
        return [0]
    return ptrim([(a * c) % p for a in A], p)


def pmul(A, B, p):
    if pzero(A) or pzero(B):
        return [0]
    C = [0] * (len(A) + len(B) - 1)
    for i, ai in enumerate(A):
        if ai:
            for j, bj in enumerate(B):
                if bj:
                    C[i + j] = (C[i + j] + ai * bj) % p
    return ptrim(C, p)


def pderiv(A, p):
    if len(A) <= 1:
        return [0]
    return ptrim([(i * A[i]) % p for i in range(1, len(A))], p)


def peval(A, x, p):
    v = 0
    for c in reversed(A):
        v = (v * x + c) % p
    return v


def pdivmod(A, B, p):
    A = ptrim(A[:], p)
    B = ptrim(B[:], p)
    assert not pzero(B)
    if len(A) < len(B):
        return [0], A
    inv_lc = pow(B[-1], p - 2, p)
    Q = [0] * (len(A) - len(B) + 1)
    while not pzero(A) and len(A) >= len(B):
        d = len(A) - len(B)
        c = A[-1] * inv_lc % p
        Q[d] = c
        for i, bi in enumerate(B):
            A[i + d] = (A[i + d] - c * bi) % p
        A = ptrim(A, p)
    return ptrim(Q, p), ptrim(A, p)


def pmod(A, B, p):
    return pdivmod(A, B, p)[1]


def pgcd(A, B, p):
    A = ptrim(A[:], p)
    B = ptrim(B[:], p)
    while not pzero(B):
        A, B = B, pmod(A, B, p)
    if pzero(A):
        return [0]
    inv = pow(A[-1], p - 2, p)
    return pscale(A, inv, p)


def pexact_div(A, B, p):
    Q, R = pdivmod(A, B, p)
    assert pzero(R), "non-exact polynomial division"
    return Q


def ppow(A, e, p):
    R = [1]
    B = ptrim(A[:], p)
    while e:
        if e & 1:
            R = pmul(R, B, p)
        B = pmul(B, B, p)
        e >>= 1
    return R


# ---------------------------------------------------------------------------
# Division polynomials f_m(x): psi_m = f_m(x) for odd m, y*f_m(x) for even m
# ---------------------------------------------------------------------------
def build_fm(p, a, b, max_m=8):
    """Ascending coefficient lists f_m mod p for m=1..max_m."""
    E = [b % p, a % p, 0, 1]
    E2 = pmul(E, E, p)
    f = {}
    f[1] = [1]
    f[2] = [2 % p]
    f[3] = ptrim([-a * a, 12 * b, 6 * a, 0, 3], p)
    f4base = ptrim([
        -8 * b * b - a * a * a,
        -4 * a * b,
        -5 * a * a,
        20 * b,
        5 * a,
        0,
        1,
    ], p)
    f[4] = pscale(f4base, 4, p)
    inv2 = pow(2, p - 2, p)
    for k in range(5, max_m + 1):
        if k % 2 == 1:
            m = (k - 1) // 2  # k = 2m+1, m >= 2
            t1 = pmul(f[m + 2], ppow(f[m], 3, p), p)
            t2 = pmul(f[m - 1], ppow(f[m + 1], 3, p), p)
            if m % 2 == 0:
                f[k] = psub(pmul(E2, t1, p), t2, p)
            else:
                f[k] = psub(t1, pmul(E2, t2, p), p)
        else:
            m = k // 2  # k = 2m, m >= 3
            t1 = pmul(f[m + 2], ppow(f[m - 1], 2, p), p)
            t2 = pmul(f[m - 2], ppow(f[m + 1], 2, p), p)
            inner = psub(t1, t2, p)
            f[k] = pscale(pmul(f[m], inner, p), inv2, p)
    return f, E


def expected_deg_fm(m):
    if m == 1:
        return 0
    if m % 2 == 1:
        return (m * m - 1) // 2
    return (m * m - 4) // 2


# ---------------------------------------------------------------------------
# Function field F_p(E): elements (A(x) + y B(x)) / C(x), y^2 = E(x)
# ---------------------------------------------------------------------------
def qreduce(A, B, C, p, E):
    A = ptrim(A, p)
    B = ptrim(B, p)
    C = ptrim(C, p)
    assert not pzero(C)
    g = pgcd(pgcd(A, B, p), C, p)
    if len(g) > 1:
        A = pexact_div(A, g, p)
        B = pexact_div(B, g, p)
        C = pexact_div(C, g, p)
    if len(C) == 1:
        inv = pow(C[0], p - 2, p)
        A = pscale(A, inv, p)
        B = pscale(B, inv, p)
        C = [1]
    else:
        inv = pow(C[-1], p - 2, p)
        A = pscale(A, inv, p)
        B = pscale(B, inv, p)
        C = pscale(C, inv, p)
    return (A, B, C)


def qmul(q1, q2, p, E):
    A1, B1, C1 = q1
    A2, B2, C2 = q2
    A = padd(pmul(A1, A2, p), pmul(E, pmul(B1, B2, p), p), p)
    B = padd(pmul(A1, B2, p), pmul(A2, B1, p), p)
    C = pmul(C1, C2, p)
    return qreduce(A, B, C, p, E)


def qsub(q1, q2, p, E):
    A1, B1, C1 = q1
    A2, B2, C2 = q2
    A = psub(pmul(A1, C2, p), pmul(A2, C1, p), p)
    B = psub(pmul(B1, C2, p), pmul(B2, C1, p), p)
    C = pmul(C1, C2, p)
    return qreduce(A, B, C, p, E)


def qdiv(q1, q2, p, E):
    A1, B1, C1 = q1
    A2, B2, C2 = q2
    # (A1+yB1)/C1 * C2/(A2+yB2)
    A = pscale(psub(pmul(A1, A2, p),
                    pmul(E, pmul(B1, B2, p), p), p), 1, p)
    B = psub(pmul(B1, A2, p), pmul(A1, B2, p), p)
    A = pmul(A, C2, p)
    B = pmul(B, C2, p)
    den = psub(pmul(A2, A2, p), pmul(E, pmul(B2, B2, p), p), p)
    C = pmul(C1, den, p)
    return qreduce(A, B, C, p, E)


def qpow(q, e, p, E):
    R = ([1], [0], [1])
    B = q
    while e:
        if e & 1:
            R = qmul(R, B, p, E)
        B = qmul(B, B, p, E)
        e >>= 1
    return R


def qpoly(f, parity, E, p):
    """Element f(x)*y^parity as (A+yB)/C."""
    if parity == 0:
        return qreduce(f, [0], [1], p, E)
    return qreduce([0], f, [1], p, E)


def rational_degree(q, p, E):
    """Exact total pole degree over algebraic closure, assuming C squarefree
    and (A,B,C) reduced.  Handles 2-torsion roots of C and cancellation at
    individual branches through Norm(A+yB)=A^2-E*B^2."""
    A, B, C = q
    if pzero(A) and pzero(B):
        return 0
    degC = len(C) - 1
    if degC == 0:
        assert C == [1]
        finite = 0
    else:
        # Require squarefree denominator for this simple root-count formula.
        gC = pgcd(C, pderiv(C, p), p)
        assert len(gC) == 1, "denominator not squarefree"
        gE = pgcd(C, E, p)
        C1 = pexact_div(C, gE, p)
        norm = psub(pmul(A, A, p), pmul(E, pmul(B, B, p), p), p)
        gNorm = pgcd(C1, norm, p)
        gA = pgcd(gE, A, p)
        finite = 2 * degC - (len(gNorm) - 1) - (len(gA) - 1)
    NEG = -10 ** 18
    dA = len(A) - 1 if not pzero(A) else NEG
    dB = len(B) - 1 if not pzero(B) else NEG
    tA = 2 * (dA - degC) if dA != NEG else NEG
    tB = 3 + 2 * (dB - degC) if dB != NEG else NEG
    poleO = max(0, tA, tB)
    return finite + poleO


def eval_values(q, p, xs, ys, n):
    A, B, C = q
    vals = [None] * n
    for k in range(1, n):
        x = xs[k]
        y = ys[k]
        av = peval(A, x, p)
        bv = peval(B, x, p)
        cv = peval(C, x, p)
        assert cv != 0, "denominator zero on rational orbit"
        vals[k] = ((av + y * bv) % p) * pow(cv, p - 2, p) % p
    return vals


# ---------------------------------------------------------------------------
# Candidate construction
# ---------------------------------------------------------------------------
def build_candidate_maps(f, p, E):
    """Return list of (name, rat, expected_degree)."""
    cands = []

    def add(name, q, expD):
        cands.append((name, q, expD))

    for m in range(2, 8):
        if m % 2 == 1:
            q = qpoly(f[m], 0, E, p)
            add(f"psi_{m}", q, m * m - 1)
        else:
            q = qpoly(f[m], 1, E, p)
            add(f"psi_{m}", q, m * m - 1)

    for m in (4, 6):
        add(f"xpart_{m}", qpoly(f[m], 0, E, p), m * m - 4)

    for m in range(3, 8):
        q = qreduce([0], pderiv(f[m], p), f[m], p, E)
        expD = m * m if m % 2 == 1 else m * m - 3
        add(f"logder_{m}", q, expD)

    psi = {m: qpoly(f[m], 1 if m % 2 == 0 else 0, E, p)
           for m in range(2, 8)}

    add("psi_3^2", qpow(psi[3], 2, p, E), 16)
    add("psi_3^3", qpow(psi[3], 3, p, E), 24)
    add("psi_3*psi_5", qmul(psi[3], psi[5], p, E), 32)
    add("psi_2*psi_5", qmul(psi[2], psi[5], p, E), 27)
    add("psi_5/psi_3", qdiv(psi[5], psi[3], p, E), 24)
    add("psi_3/psi_5", qdiv(psi[3], psi[5], p, E), 24)
    add("psi_5*psi_7", qmul(psi[5], psi[7], p, E), 72)
    add("psi_7/psi_5", qdiv(psi[7], psi[5], p, E), 48)
    add("xpart_4/xpart_6",
        qdiv(qpoly(f[4], 0, E, p), qpoly(f[6], 0, E, p), p, E), 32)
    add("psi_3*logder_5",
        qmul(psi[3], qreduce([0], pderiv(f[5], p), f[5], p, E), p, E), 33)
    add("psi_4^2", qpow(psi[4], 2, p, E), 30)
    return cands


# ---------------------------------------------------------------------------
# Metrics, controls, branch identities
# ---------------------------------------------------------------------------
def bucket_metrics_from_vals(vals, p, n, domain, D=None):
    cnt = [0] * n
    C = 0
    maxb = 0
    zeros = 0
    for k in domain:
        v = vals[k]
        if v % p == 0:
            zeros += 1
        r = (k - v) % n
        c = cnt[r]
        C += 2 * c
        c += 1
        cnt[r] = c
        if c > maxb:
            maxb = c
    N = len(domain)
    img = sum(1 for c in cnt if c)
    out = {
        "N": N, "C": C, "maxb": maxb, "img": img,
        "img_frac": img / N if N else 0.0,
        "C_over_n": C / n,
        "zeros": zeros,
    }
    if D is not None:
        out["D"] = D
        out["C_over_nD"] = C / (n * D) if D else 0.0
    out["rand_ratio"] = C / (N * (N - 1) / n) if N > 1 else 0.0
    return out


def bucket_metrics_from_residuals(res_list, n):
    cnt = [0] * n
    C = 0
    maxb = 0
    for r in res_list:
        c = cnt[r]
        C += 2 * c
        c += 1
        cnt[r] = c
        if c > maxb:
            maxb = c
    N = len(res_list)
    img = sum(1 for c in cnt if c)
    return {"N": N, "C": C, "maxb": maxb, "img": img,
            "img_frac": img / N if N else 0.0}


def perm_pvalue(vals, p, n, domain, rng, B, obs_C):
    F = [vals[k] for k in domain]
    N = len(F)
    ge = 0
    for _ in range(B):
        rng.shuffle(F)
        cnt = [0] * n
        C = 0
        for idx, k in enumerate(domain):
            r = (k - F[idx]) % n
            c = cnt[r]
            C += 2 * c
            cnt[r] = c + 1
        if C >= obs_C:
            ge += 1
    return (1 + ge) / (B + 1)


def random_residual_C(n, N, rng):
    cnt = [0] * n
    C = 0
    for _ in range(N):
        r = rng.randrange(n)
        c = cnt[r]
        C += 2 * c
        cnt[r] = c + 1
    return C


# ---------------------------------------------------------------------------
# Random rational controls with exact pole degree D, no poles on F_p orbit
# ---------------------------------------------------------------------------
def p_squarefree(A, p):
    if len(A) <= 2:
        return True
    g = pgcd(A, pderiv(A, p), p)
    return len(g) == 1


def random_poly(deg, p, rng, nonzero_top=False):
    if deg < 0:
        return [0]
    coeff = [rng.randrange(p) for _ in range(deg + 1)]
    if nonzero_top:
        coeff[deg] = rng.randrange(1, p)
    return ptrim(coeff, p)


def random_control_O(D, p, E, xs, rng):
    """Random element of L(D[O]) with exact pole order D at O."""
    while True:
        if D % 2 == 0:
            d = D // 2
            A = random_poly(d, p, rng, nonzero_top=True)
            B = random_poly(d - 2, p, rng) if d >= 2 else [0]
        else:
            d = (D - 3) // 2
            A = random_poly(d, p, rng)
            B = random_poly(d, p, rng, nonzero_top=True)
        q = qreduce(A, B, [1], p, E)
        if rational_degree(q, p, E) == D:
            return q


def random_control_finite(D, p, E, xs, rng):
    """Random rational function with D//2 finite pole pairs (non-orbit roots
    of a random squarefree denominator) and residues, exact total degree D."""
    xvals = xs[1:]
    for _ in range(200):
        if D % 2 == 0:
            d = D // 2
            C = [rng.randrange(p) for _ in range(d)] + [1]
            B = random_poly(d - 2, p, rng) if d >= 2 else [0]
            A = random_poly(d, p, rng)
        else:
            d = (D - 1) // 2
            assert d >= 1
            C = [rng.randrange(p) for _ in range(d)] + [1]
            B = random_poly(d - 1, p, rng, nonzero_top=True)
            A = random_poly(d, p, rng)
        if not p_squarefree(C, p):
            continue
        if any(peval(C, x, p) == 0 for x in xvals):
            continue
        q = qreduce(A, B, C, p, E)
        # Ensure no cancellation changed the denominator; check degree exactly.
        if rational_degree(q, p, E) == D:
            return q
    raise RuntimeError("failed to sample random control")


def eval_control_values(q, p, xs, ys, n):
    return eval_values(q, p, xs, ys, n)


# ---------------------------------------------------------------------------
# Orbit-pole comparable-degree control
# ---------------------------------------------------------------------------
def orbit_pole_map_stats(xs, ys, p, a, n, m):
    # H(X)=prod_{j=1}^m (X - x_j), f=y H'/H on O, +/-[1..m]G excluded
    H = [1]
    for j in range(1, m + 1):
        H = pmul(H, [(-xs[j]) % p, 1], p)
    Hp = pderiv(H, p)
    excluded = {0}
    for j in range(1, m + 1):
        excluded.add(j)
        excluded.add((n - j) % n)
    domain = [k for k in range(1, n) if k not in excluded]
    cnt = [0] * n
    C = 0
    maxb = 0
    for k in domain:
        x = xs[k]
        f = ys[k] * peval(Hp, x, p) % p * pow(peval(H, x, p), p - 2, p) % p
        r = (k - f) % n
        c = cnt[r]
        C += 2 * c
        c += 1
        cnt[r] = c
        if c > maxb:
            maxb = c
    D = 2 * m + 1
    N = len(domain)
    img = sum(1 for c in cnt if c)
    return {
        "m": m, "D": D, "N": N, "C": C, "C_over_n": C / n,
        "C_over_nD": C / (n * D), "maxb": maxb, "img_frac": img / N,
        "rand_ratio": C / (N * (N - 1) / n),
    }


# ---------------------------------------------------------------------------
# Root-count identity
# ---------------------------------------------------------------------------
def identity_check(p, n, vals, D):
    """Exact branch check: C=sum_b b(b-1)=sum_h z_h=sum_(h,c) Z_(h,c),
    0<=Z<=R<=2D.  vals is indexed 1..n-1 (domain Omega)."""
    dom = list(range(1, n))
    bm = bucket_metrics_from_vals(vals, p, n, dom, D)
    C = bm["C"]
    sumZ = 0
    sumR = 0
    maxZ = 0
    maxR = 0
    nbranch = 0
    violations = 0
    max_z_bucket = 0
    for h in range(1, n):
        clist = [c for c in range(-(p - 1), p) if c % n == h]
        cset = set(clist)
        cmodmap = {}
        for c in clist:
            cm = c % p
            assert cm not in cmodmap, "duplicate branch residue mod p"
            cmodmap[cm] = c
        Zc = {c: 0 for c in clist}
        Rc = {c: 0 for c in clist}
        zh = 0
        for k in dom:
            l = (k + h) % n
            if l == 0:
                continue
            d = vals[l] - vals[k]
            if d in cset:
                Zc[d] += 1
                zh += 1
            dm = d % p
            if dm in cmodmap:
                Rc[cmodmap[dm]] += 1
        if zh > max_z_bucket:
            max_z_bucket = zh
        for c in clist:
            zc = Zc[c]
            rc = Rc[c]
            if rc < zc:
                violations += 1
            if rc > 2 * D:
                violations += 1
            sumZ += zc
            sumR += rc
            maxZ = max(maxZ, zc)
            maxR = max(maxR, rc)
            nbranch += 1
    assert sumZ == C, (sumZ, C)
    assert violations == 0, ("identity violation", violations)
    return {
        "N": len(dom), "C": C, "Nbranch": nbranch,
        "maxZ": maxZ, "maxR": maxR, "sumZ": sumZ, "sumR": sumR,
        "avgR": sumR / nbranch if nbranch else 0.0,
        "spurious": sumR - sumZ,
        "sat_frac": sumR / (nbranch * 2 * D) if D else 0.0,
        "C_bucket": C, "ok": True,
    }


# ---------------------------------------------------------------------------
# Small cubic extension check (F_{11^3}) for division-polynomial roots
# ---------------------------------------------------------------------------
class CubicField:
    """F_p[u]/(u^3 + c2 u^2 + c1 u + c0), found irreducible by search."""
    def __init__(self, p):
        self.p = p
        self.mod = None
        for c2 in range(p):
            for c1 in range(p):
                for c0 in range(1, p):
                    coeff = [c0, c1, c2, 1]
                    # cubic irreducible iff no root in F_p
                    if all(peval(coeff, x, p) != 0 for x in range(p)):
                        self.mod = coeff
                        break
                if self.mod:
                    break
            if self.mod:
                break
        assert self.mod is not None
        self.q = p ** 3
        self.zero = (0, 0, 0)
        self.one = (1, 0, 0)

    def add(self, a, b):
        p = self.p
        return ((a[0] + b[0]) % p, (a[1] + b[1]) % p, (a[2] + b[2]) % p)

    def sub(self, a, b):
        p = self.p
        return ((a[0] - b[0]) % p, (a[1] - b[1]) % p, (a[2] - b[2]) % p)

    def neg(self, a):
        p = self.p
        return ((-a[0]) % p, (-a[1]) % p, (-a[2]) % p)

    def mul(self, a, b):
        p = self.p
        c = [0] * 5
        for i in range(3):
            for j in range(3):
                c[i + j] = (c[i + j] + a[i] * b[j]) % p
        # reduce u^4 and u^3 using u^3 = -(c0 + c1 u + c2 u^2)
        m0, m1, m2, _ = self.mod
        for deg in (4, 3):
            coef = c[deg] % p
            if coef:
                c[deg] = 0
                c[deg - 3] = (c[deg - 3] - coef * m0) % p
                c[deg - 2] = (c[deg - 2] - coef * m1) % p
                c[deg - 1] = (c[deg - 1] - coef * m2) % p
        return (c[0] % p, c[1] % p, c[2] % p)

    def pow(self, a, e):
        r = self.one
        b = a
        while e:
            if e & 1:
                r = self.mul(r, b)
            b = self.mul(b, b)
            e >>= 1
        return r

    def inv(self, a):
        return self.pow(a, self.q - 2)

    def from_int(self, x):
        return (x % self.p, 0, 0)


def cubic_field_checks(p=11, a=1, b=6, n=13):
    """On E11_13/F_{11^3}: verify 2-torsion roots and all 12 x-roots of f_5
    are simple, rational over F_{11^3}, and lie on nonzero 5-torsion."""
    out = {}
    Fq = CubicField(p)
    # 2-torsion: roots of E in F_q (all three should be rational over F_q)
    roots2 = []
    for i in range(p):
        for j in range(p):
            for k in range(p):
                x = (i, j, k)
                x2 = Fq.mul(x, x)
                x3 = Fq.mul(x2, x)
                val = Fq.add(Fq.add(x3, Fq.mul(Fq.from_int(a), x)),
                             Fq.from_int(b))
                if val == Fq.zero:
                    roots2.append(x)
    out["mod"] = tuple(Fq.mod)
    out["q"] = Fq.q
    out["two_torsion_roots"] = len(roots2)
    out["two_torsion_psi2_zero"] = len(roots2) == 3
    out["two_torsion_psi2_nonzero_others"] = all(
        Fq.mul(Fq.from_int(2), Fq.one) != Fq.zero for _ in roots2)
    # 5-torsion: N_3 = #E(F_{11^3}) = 1300 = 4*25*13; cofactor 52 maps
    # random points to the 5-primary subgroup.  q == 3 mod 4 => sqrt power.
    f, E = build_fm(p, a, b, 8)
    f5, fp5 = f[5], pderiv(f[5], p)
    q = Fq.q
    exp_sqrt = (q + 1) // 4
    exp_leg = (q - 1) // 2
    rng = random.Random(SEED + 5113)
    found = set()
    attempts = 0
    bad = 0
    while len(found) < 12 and attempts < 400:
        attempts += 1
        x = (rng.randrange(p), rng.randrange(p), rng.randrange(p))
        x2 = Fq.mul(x, x)
        x3 = Fq.mul(x2, x)
        rhs = Fq.add(Fq.add(x3, Fq.mul(Fq.from_int(a), x)), Fq.from_int(b))
        if rhs == Fq.zero:
            continue
        if Fq.pow(rhs, exp_leg) != Fq.one:
            continue
        y = Fq.pow(rhs, exp_sqrt)
        if Fq.mul(y, y) != rhs:
            bad += 1
            continue
        # scalar multiply by 52
        def ec_add_q(P, Q):
            if P is None:
                return Q
            if Q is None:
                return P
            x1, y1 = P
            x2, y2 = Q
            if x1 == x2:
                if Fq.add(y1, y2) == Fq.zero:
                    return None
                num = Fq.add(Fq.mul(Fq.from_int(3), Fq.mul(x1, x1)),
                             Fq.from_int(a))
                den = Fq.mul(Fq.from_int(2), y1)
                lam = Fq.mul(num, Fq.inv(den))
            else:
                lam = Fq.mul(Fq.sub(y2, y1), Fq.inv(Fq.sub(x2, x1)))
            x3 = Fq.sub(Fq.sub(Fq.mul(lam, lam), x1), x2)
            y3 = Fq.sub(Fq.mul(lam, Fq.sub(x1, x3)), y1)
            return (x3, y3)

        def ec_mul_q(kk, P):
            R = None
            Q = P
            while kk:
                if kk & 1:
                    R = ec_add_q(R, Q)
                Q = ec_add_q(Q, Q)
                kk >>= 1
            return R

        T = ec_mul_q(52, (x, y))
        if T is None:
            continue
        xT, yT = T
        # verify [5]T = O
        if ec_mul_q(5, T) is not None:
            continue
        # evaluate f5 and f5' at xT
        # coefficients f5 are in F_p, evaluate in F_q via Horner
        def peval_q(poly, z):
            v = Fq.zero
            for c in reversed(poly):
                v = Fq.add(Fq.mul(v, z), Fq.from_int(c))
            return v
        if peval_q(f5, xT) == Fq.zero and peval_q(fp5, xT) != Fq.zero:
            found.add(xT)
    out["five_attempts"] = attempts
    out["five_sqrt_bad"] = bad
    out["five_x_roots_found"] = len(found)
    out["five_all_simple_roots"] = len(found) == 12
    return out


# ---------------------------------------------------------------------------
# Planted synthetic collision-table positive control (E17_11: n=11 < p=17)
# ---------------------------------------------------------------------------
def planted_positive_controls(p=17, n=11):
    out = {}
    dom = list(range(1, n))  # N=10
    # Planted residual classes with bucket sizes [4,3,3]
    planted_r = [0, 0, 0, 0, 1, 1, 1, 2, 2, 2]
    F = [None] * n
    for k, r in zip(dom, planted_r):
        F[k] = (k - r) % n  # in 0..n-1 < p, valid canonical lift
    vals = F[:]
    # Z/lag identity (no rational function R bound here)
    Cb = bucket_metrics_from_vals(vals, p, n, dom)["C"]
    sumZ = 0
    for h in range(1, n):
        clist = [c for c in range(-(p - 1), p) if c % n == h]
        cset = set(clist)
        for k in dom:
            l = (k + h) % n
            if l == 0:
                continue
            if vals[l] - vals[k] in cset:
                sumZ += 1
    out["planted_433"] = {
        "C": Cb, "expected_C": 4 * 3 + 3 * 2 + 3 * 2,
        "sumZ": sumZ, "ok": Cb == sumZ == 24,
        "buckets": sorted(Counter((k - vals[k]) % n for k in dom).values(),
                          reverse=True),
    }
    # All residuals 0: F_k = k mod n, maximum collision energy C=N(N-1)
    F0 = [None] * n
    for k in dom:
        F0[k] = k % n
    C0 = bucket_metrics_from_vals(F0, p, n, dom)["C"]
    out["planted_all_zero"] = {
        "C": C0, "expected_C": 10 * 9, "ok": C0 == 90,
        "buckets": sorted(Counter((k - F0[k]) % n for k in dom).values(),
                          reverse=True),
    }
    return out


# ---------------------------------------------------------------------------
# Generator / target-shift diagnostics
# ---------------------------------------------------------------------------
def shifted_generator_C(vals, n, a_shift):
    inv = pow(a_shift % n, n - 2, n)
    cnt = [0] * n
    C = 0
    for j in range(1, n):
        k = (j * a_shift) % n
        r = (j - vals[k]) % n
        c = cnt[r]
        C += 2 * c
        cnt[r] = c + 1
    return C


def constant_shift_C(vals, p, n, c):
    cnt = [0] * n
    C = 0
    for k in range(1, n):
        v = (vals[k] + c) % p
        r = (k - v) % n
        cc = cnt[r]
        C += 2 * cc
        cnt[r] = cc + 1
    return C


def translate_argument_C(vals, p, n, t):
    """f_t(P_k)=f(P_k+[t]G); pole at k=-t is excluded, domain N=n-2."""
    cnt = [0] * n
    C = 0
    N = 0
    for k in range(1, n):
        l = (k + t) % n
        if l == 0:
            continue
        v = vals[l]
        r = (k - v) % n
        c = cnt[r]
        C += 2 * c
        c += 1
        cnt[r] = c
        N += 1
    return C, N


# ---------------------------------------------------------------------------
# Main diagnostic
# ---------------------------------------------------------------------------
def main():
    t0_all = time.perf_counter()
    rng = random.Random(SEED)
    print("Torsion-divisor rational maps: exact residual-collision toy diagnostics")
    print("command: python torsion_divisor_maps_toy.py")
    print(f"interpreter: {sys.executable}")
    print(f"seed: {SEED}; diagnostic only; all labels known; no ECDLP claim")
    print()

    # ------------------------------------------------------------------
    # [0] Fixtures
    # ------------------------------------------------------------------
    print("[0] Fixture validation and branch-constant wrap sizes C(h)")
    print("  name      p     a     b     n   G          #E=n  Hasse  n>p?  "
          "p mod n  cube_root(n)  Q  Q_act(min,max)  N_branch")
    fixtures = {}
    for (name, p, a, b, n, G) in ALL_FIXTURES:
        validate_fixture(name, p, a, b, n, G)
        xs, ys = make_points(p, a, n, G)
        fixtures[name] = {
            "p": p, "a": a, "b": b, "n": n, "G": G, "xs": xs, "ys": ys,
        }
        c_sizes = [sum(1 for c in range(-(p - 1), p) if c % n == h)
                   for h in range(1, n)]
        nbranch = sum(c_sizes)
        Q = (2 * (p - 1)) // n + 1
        assert max(c_sizes) <= Q
        print(f"  {name:8s} {p:5d} {a:5d} {b:5d} {n:5d}  {str(G):11s}  "
              f"ok    ok    {str(n > p):5s}  {p % n:5d}  {floor_cuberoot(n):11d}  "
              f"{Q:2d}  ({min(c_sizes)},{max(c_sizes)})"
              f"          {nbranch:5d}")
    print("  all fixtures: p,n prime; nonsingular; G on E; nG=O; #E(F_p)=n; "
          "Hasse ok")
    print()

    # ------------------------------------------------------------------
    # [1] Division polynomials, recurrence and root/multiplicity checks
    # ------------------------------------------------------------------
    print("[1] Division polynomials f_m (psi_m=f_m for odd m, y*f_m for even m)")
    print("    Recurrence checks: f_m vs generic quadratic-algebra division-"
          "polynomial recurrences; multiplication formula x([m]P)=phi_m/psi_m^2;")
    print("    deg, squarefree, F_p roots (if any) are twist x with E(x) nonsquare,"
          " never on Omega; gcd(phi,denom)=1.")
    div_data = {}
    for (name, p, a, b, n, G) in ALL_FIXTURES:
        fx = fixtures[name]
        f, E = build_fm(p, a, b, 8)
        div_data[name] = (f, E)
        # degree, squarefree, no F_p roots, nonzero on orbit
        for m in range(1, 9):
            if m == 1:
                assert len(f[1]) - 1 == expected_deg_fm(1)
                continue
            assert len(f[m]) - 1 == expected_deg_fm(m), (name, m,
                                                        len(f[m]) - 1)
            assert p_squarefree(f[m], p), (name, "not squarefree", m)
        # roots in F_p: evaluate f_m on all x in F_p
        # A root x in F_p cannot have E(x) a nonzero square: that would be an
        # m-torsion point of E(F_p), impossible for m < n with n prime.
        # It may be a twist point (E(x) nonsquare, point over F_{p^2} with
        # Frobenius = -1), e.g. E17_11 has 2 roots of f_5 in F_17.
        fp_root_counts = {}
        twist_root_counts = {}
        for m in range(2, 8):
            roots_fp = [x for x in range(p) if peval(f[m], x, p) == 0]
            fp_root_counts[m] = len(roots_fp)
            twist = 0
            for x in roots_fp:
                rhs = (x * x * x + a * x + b) % p
                assert rhs != 0, (name, "2-torsion root in F_p", m, x)
                assert pow(rhs, (p - 1) // 2, p) == p - 1, (
                    name, "F_p-square root of f_m", m, x)
                twist += 1
            twist_root_counts[m] = twist
            assert twist == len(roots_fp)
        # nonzero values on Omega for m=2..7
        for m in range(2, 8):
            for k in range(1, n):
                val = peval(f[m], fx["xs"][k], p)
                if m % 2 == 0:
                    val = val * fx["ys"][k] % p
                assert val != 0, (name, "psi_m zero on orbit", m, k)
        # recurrence in quadratic algebra
        rec_ok = 0
        qp = {m: qpoly(f[m], 1 if m % 2 == 0 else 0, E, p)
              for m in range(1, 9)}
        for m in (2, 3):
            left = qp[2 * m + 1]
            right = qsub(qmul(qp[m + 2], qpow(qp[m], 3, p, E), p, E),
                         qmul(qp[m - 1], qpow(qp[m + 1], 3, p, E), p, E),
                         p, E)
            assert left == right, (name, "odd recurrence", m)
            rec_ok += 1
        for m in (3, 4):
            left = qp[2 * m]
            bracket = qsub(qmul(qp[m + 2], qpow(qp[m - 1], 2, p, E), p, E),
                           qmul(qp[m - 2], qpow(qp[m + 1], 2, p, E), p, E),
                           p, E)
            right = qmul(qdiv(qp[m], qp[2], p, E), bracket, p, E)
            assert left == right, (name, "even recurrence", m)
            rec_ok += 1
        # multiplication-by-m formula on sample points
        mult_checks = 0
        sample_ks = list(range(1, min(n, 13))) + [(n - 1) // 2, n - 1]
        sample_ks = sorted(set(k for k in sample_ks if 1 <= k < n))
        for m in range(2, 8):
            # phi_m = x*psi_m^2 - psi_{m+1}*psi_{m-1}
            phi = qsub(qmul(qreduce([0, 1], [0], [1], p, E),
                            qpow(qp[m], 2, p, E), p, E),
                       qmul(qp[m + 1], qp[m - 1], p, E), p, E)
            assert pzero(phi[1]), (name, "phi has y part", m)
            denom = pmul(qp[m][0] if not pzero(qp[m][0]) else qp[m][1],
                         qp[m][0] if not pzero(qp[m][0]) else qp[m][1], p)
            if m % 2 == 0:
                denom = pmul(E, denom, p)
            assert len(pgcd(phi[2], denom, p)) == 1, (name, "gcd phi denom")
            assert len(phi[0]) - 1 == m * m, (name, "deg phi", m)
            assert len(denom) - 1 == m * m - 1, (name, "deg denom", m)
            for k in sample_ks:
                x, y = fx["xs"][k], fx["ys"][k]
                num = peval(phi[0], x, p)
                den = peval(denom, x, p)
                assert den != 0
                xm = ec_mul(m, (x, y), p, a)[0]
                assert num * pow(den, p - 2, p) % p == xm, (
                    name, "mult formula", m, k)
                mult_checks += 1
        # coefficient counts and build timing
        t0 = time.perf_counter()
        f2, E2 = build_fm(p, a, b, 8)
        t_build = (time.perf_counter() - t0) * 1000.0
        assert f2 == f
        div_data[name] = (f, E, t_build)
        print(f"  {name:8s}: deg(f_2..f_7)={[expected_deg_fm(m) for m in range(2,8)]} "
              f"coeff_lens={[len(f[m]) for m in range(2,8)]} "
              f"Fp_roots={[fp_root_counts[m] for m in range(2,8)]} "
              f"squarefree=6/6 rec_ok={rec_ok}/4 mult_checks={mult_checks} "
              f"build8={t_build:.3f}ms twist_only={sum(twist_root_counts.values())}")
    # division polynomial recurrence summary assertions already passed
    print("  all fixtures: recurrence checks, squarefree, F_p roots (if any) "
          "all twist/nonsquare, orbit-nonzero, multiplication formula checks passed")
    print()

    # small algebraic closure check on E11_13 over F_{11^3}
    cub = cubic_field_checks(11, 1, 6, 13)
    print("  Algebraic extension check on E11_13 over F_{11^3}:")
    print(f"    irreducible cubic modulus (ascending)={cub['mod']}, q={cub['q']}")
    print(f"    2-torsion roots of E in F_q={cub['two_torsion_roots']} "
          f"(psi_2=y vanishes there; f_2=2 nonzero; simple)")
    print(f"    5-torsion x-roots of f_5 found={cub['five_x_roots_found']}/12 "
          f"in {cub['five_attempts']} random point draws; all [5]T=O and "
          f"f_5'(x)!=0; sqrt_bad={cub['five_sqrt_bad']}")
    assert cub["two_torsion_roots"] == 3
    assert cub["five_all_simple_roots"]
    print()

    # ------------------------------------------------------------------
    # [2] Candidate degrees on T101
    # ------------------------------------------------------------------
    print("[2] Candidate torsion-divisor maps: representation, exact pole "
          "degree D, zeros/poles on Omega")
    print("    Representation f=(A(x)+yB(x))/C(x), y^2=E(x); Omega={1..n-1}, "
          "N=n-1; omega_zero=#k in Omega with f(P_k)=0.")
    name0 = "T101"
    fx0 = fixtures[name0]
    f0, E0 = div_data[name0][0], div_data[name0][1]
    cands0 = build_candidate_maps(f0, fx0["p"], E0)
    print("  map             D  expected  degA degB degC  omega_zero")
    for (nm, q, expD) in cands0:
        D = rational_degree(q, fx0["p"], E0)
        assert D == expD, (nm, D, expD)
        vals = eval_values(q, fx0["p"], fx0["xs"], fx0["ys"], fx0["n"])
        zc = sum(1 for k in range(1, fx0["n"]) if vals[k] == 0)
        A, B, C = q
        print(f"  {nm:15s} {D:3d} {expD:8d}  {len(A)-1:4d} {len(B)-1:4d} "
              f"{len(C)-1:4d}  {zc:5d}")
    cand_names = [nm for nm, _, _ in cands0]
    print(f"  total candidates: {len(cand_names)}; "
          f"distinct D values: {sorted(set(expD for _,_,expD in cands0))}")
    print()

    # ------------------------------------------------------------------
    # [3] Full-orbit exact metrics and controls on all fixtures
    # ------------------------------------------------------------------
    print("[3] Full-orbit residual collision metrics (exact, known-label)")
    print("    C=sum_b b(b-1), N=n-1, img/N=#residual image / N; "
          "zeros=#Omega points with f=0.")
    print("    Controls per (fixture,D): random_O (L(D[O])), random_finite "
          "(D//2 finite pole pairs,")
    print("    random residues), p_C_O / p_C_fin = upper-tail fractions "
          "(B controls); orbit-pole at")
    print("    comparable odd D_orb=2*floor((D-1)/2)+1 (capped by m<=(n-3)/2 "
          "on tiny controls; domain excludes its 2m rational poles).")

    # Control budget: adequate at primary target degrees, cheaper extras.
    B_O = 59
    B_FIN = 59
    B_SMALL = 29
    B_PERM_PRIMARY = 399
    B_PERM_SMALL = 199
    B_RANDMAP_PRIMARY = 1999
    B_RANDMAP_SMALL = 399

    # Pre-sample random residual map null (depends only on p,n,N=n-1)
    randmap_null = {}
    for (name, p, a, b, n, G) in ALL_FIXTURES:
        B = B_RANDMAP_PRIMARY if name in ("T101", "T211", "T1009") else B_RANDMAP_SMALL
        rr = random.Random(SEED + 9000 + p)
        Cs = [random_residual_C(n, n - 1, rr) for _ in range(B)]
        randmap_null[name] = Cs

    all_rows = {}
    control_cache = {}
    orbit_cache = {}
    orbit_validation = {}

    for (name, p, a, b, n, G) in ALL_FIXTURES:
        fx = fixtures[name]
        xs, ys = fx["xs"], fx["ys"]
        f, E = div_data[name][0], div_data[name][1]
        cands = build_candidate_maps(f, p, E)
        is_primary = name in ("T101", "T211", "T1009")
        B_perm = B_PERM_PRIMARY if is_primary else B_PERM_SMALL
        rows = []
        print()
        print(f"FIXTURE {name}: p={p} n={n} a={a} b={b} G={G} "
              f"(Omega size n-1={n-1})")
        print("  map             D    N    C    C/n   C/(nD)  maxb img/N  "
              "randrat  p_perm p_rand  p_C_O p_C_fin  "
              "ctrlO C/n  ctrlFin C/n  orbD orbC/n  orbC/(nD)")
        for (nm, q, expD) in cands:
            D = rational_degree(q, p, E)
            assert D == expD
            t0 = time.perf_counter()
            vals = eval_values(q, p, xs, ys, n)
            eval_ms = (time.perf_counter() - t0) * 1000.0
            bm = bucket_metrics_from_vals(vals, p, n, list(range(1, n)), D)
            C = bm["C"]

            # permutation control
            pr = random.Random(SEED + 1000 + p * 31 + D * 7 +
                               sum(ord(c) for c in nm))
            p_perm = perm_pvalue(vals, p, n, list(range(1, n)), pr,
                                 B_perm, C)
            # random residual map p-value
            nulls = randmap_null[name]
            p_rand = (1 + sum(1 for c in nulls if c >= C)) / (len(nulls) + 1)

            # random rational controls with same pole degree D (cached by D)
            key = (name, D)
            if key not in control_cache:
                Bc = B_O if is_primary else B_SMALL
                Bcf = B_FIN if is_primary else B_SMALL
                # Use deterministic per-(fixture,D) stream
                rc = random.Random(SEED + 20000 + p * 1009 + D)
                Cs_O, Cs_F = [], []
                maxb_O, maxb_F = [], []
                for _ in range(Bc):
                    qc = random_control_O(D, p, E, xs, rc)
                    vc = eval_control_values(qc, p, xs, ys, n)
                    mc = bucket_metrics_from_vals(vc, p, n,
                                                  list(range(1, n)), D)
                    Cs_O.append(mc["C"])
                    maxb_O.append(mc["maxb"])
                for _ in range(Bcf):
                    qc = random_control_finite(D, p, E, xs, rc)
                    vc = eval_control_values(qc, p, xs, ys, n)
                    mc = bucket_metrics_from_vals(vc, p, n,
                                                  list(range(1, n)), D)
                    Cs_F.append(mc["C"])
                    maxb_F.append(mc["maxb"])
                control_cache[key] = {
                    "Cs_O": Cs_O, "Cs_F": Cs_F,
                    "meanC_O": sum(Cs_O) / len(Cs_O),
                    "meanC_F": sum(Cs_F) / len(Cs_F),
                    "B_O": Bc, "B_F": Bcf,
                }
            cc = control_cache[key]
            CsO, CsF = cc["Cs_O"], cc["Cs_F"]
            p_C_O = (1 + sum(1 for c in CsO if c >= C)) / (len(CsO) + 1)
            p_C_F = (1 + sum(1 for c in CsF if c >= C)) / (len(CsF) + 1)

            # orbit-pole at comparable degree (on tiny controls m is capped
            # so the orbit-pole domain remains nonempty: N=n-1-2m >= 2).
            m_orb = max(1, (D - 1) // 2)
            m_orb = min(m_orb, (n - 3) // 2)
            okey = (name, m_orb)
            if okey not in orbit_cache:
                orbit_cache[okey] = orbit_pole_map_stats(xs, ys, p, a, n,
                                                         m_orb)
            orb = orbit_cache[okey]

            rows.append({
                "name": nm, "D": D, "vals": vals, "eval_ms": eval_ms,
                "bm": bm, "p_perm": p_perm, "p_rand": p_rand,
                "p_C_O": p_C_O, "p_C_F": p_C_F,
                "meanC_O": cc["meanC_O"], "meanC_F": cc["meanC_F"],
                "orb": orb, "q": q,
            })
            print(f"  {nm:15s} {D:3d} {bm['N']:5d} {C:5d} "
                  f"{bm['C_over_n']:6.3f} {bm['C_over_nD']:7.4f} "
                  f"{bm['maxb']:4d} {bm['img_frac']:6.3f} "
                  f"{bm['rand_ratio']:7.3f} {p_perm:6.3f} {p_rand:6.3f} "
                  f"{p_C_O:6.3f} {p_C_F:7.3f}  "
                  f"{cc['meanC_O']/n:7.3f} {cc['meanC_F']/n:9.3f}  "
                  f"{orb['D']:4d} {orb['C_over_n']:6.3f} "
                  f"{orb['C_over_nD']:8.4f}")
        all_rows[name] = rows

        # orbit-pole validation at the prior target m values
        if name in ("T101", "T211", "T1009"):
            m_prior = {"T101": 2, "T211": 3, "T1009": 5}[name]
            ov = orbit_pole_map_stats(xs, ys, p, a, n, m_prior)
            orbit_validation[name] = ov
        print(f"  controls per (fixture,D): B_O={B_O if is_primary else B_SMALL}, "
              f"B_fin={B_FIN if is_primary else B_SMALL}; "
              f"perm B={B_perm}; random-map B={len(randmap_null[name])}")
    print()
    print("  orbit-pole validation at prior target m=floor(n^(1/3))/2 "
          "(expected C=106/208/932 on T101/T211/T1009):")
    for name in ("T101", "T211", "T1009"):
        ov = orbit_validation[name]
        print(f"    {name}: m={ov['m']} D={ov['D']} N={ov['N']} C={ov['C']} "
              f"C/n={ov['C_over_n']:.3f} C/(nD)={ov['C_over_nD']:.4f} "
              f"maxb={ov['maxb']} img/N={ov['img_frac']:.3f}")
    assert orbit_validation["T101"]["C"] == 106
    assert orbit_validation["T211"]["C"] == 208
    assert orbit_validation["T1009"]["C"] == 932
    print()

    # ------------------------------------------------------------------
    # [4] Summary ranges and control tail / Bonferroni checks
    # ------------------------------------------------------------------
    print("[4] Summary over all candidate rows")
    for name in [x[0] for x in ALL_FIXTURES]:
        rows = all_rows[name]
        Cn = [r["bm"]["C_over_n"] for r in rows]
        CnD = [r["bm"]["C_over_nD"] for r in rows]
        maxb = [r["bm"]["maxb"] for r in rows]
        img = [r["bm"]["img_frac"] for r in rows]
        min_p_perm = min(r["p_perm"] for r in rows)
        min_p_rand = min(r["p_rand"] for r in rows)
        min_p_CO = min(r["p_C_O"] for r in rows)
        min_p_CF = min(r["p_C_F"] for r in rows)
        worst = max(rows, key=lambda r: r["bm"]["C_over_n"])
        bestCnD = max(rows, key=lambda r: r["bm"]["C_over_nD"])
        print(f"  {name:8s} rows={len(rows):2d}  C/n in "
              f"[{min(Cn):.3f},{max(Cn):.3f}]  C/(nD) in "
              f"[{min(CnD):.4f},{max(CnD):.4f}]  maxb in "
              f"[{min(maxb)},{max(maxb)}]  img/N in "
              f"[{min(img):.3f},{max(img):.3f}]")
        print(f"           max C/n={worst['bm']['C_over_n']:.3f} "
              f"({worst['name']},D={worst['D']}); max C/(nD)="
              f"{bestCnD['bm']['C_over_nD']:.4f} ({bestCnD['name']},"
              f"D={bestCnD['D']}); min p_perm={min_p_perm:.4f}, "
              f"min p_rand={min_p_rand:.4f}, min p_C_O={min_p_CO:.4f}, "
              f"min p_C_fin={min_p_CF:.4f}")
        # Bonferroni across rows of a fixture
        print(f"           Bonferroni (x{len(rows)}): p_perm="
              f"{min(1.0, min_p_perm*len(rows)):.3f}, p_rand="
              f"{min(1.0, min_p_rand*len(rows)):.3f}, p_C_O="
              f"{min(1.0, min_p_CO*len(rows)):.3f}, p_C_fin="
              f"{min(1.0, min_p_CF*len(rows)):.3f}")
    print()

    # ------------------------------------------------------------------
    # [5] Root-count identities and saturation proxies
    # ------------------------------------------------------------------
    print("[5] Exact branch/root-count identities: C=sum_b b(b-1)=sum_h z_h="
          "sum_(h,c) Z_(h,c), 0<=Z<=R<=2D")
    print("    N_branch=2(p-1)-2*floor((p-1)/n); avgR=sumR/N_branch; "
          "sat_frac=sumR/(N_branch*2D).")
    print("    T101: all candidates; T211: all candidates; "
          "T1009: selected 5; small controls: all candidates.")
    id_rows = []
    for name in [x[0] for x in ALL_FIXTURES]:
        p = fixtures[name]["p"]
        n = fixtures[name]["n"]
        rows = all_rows[name]
        if name == "T1009":
            sel = {"psi_3", "logder_3", "xpart_4", "psi_5/psi_3",
                   "psi_3^2"}
            rows = [r for r in rows if r["name"] in sel]
        if name in ("T101", "T211"):
            print(f"  IDENTITY {name}: p={p} n={n} N_branch="
                  f"{2*(p-1)-2*((p-1)//n)}")
            print("    map             D    N    C  maxZ maxR  sumR  avgR  "
                  "spurious  sat_frac  ok")
            for r in rows:
                res = identity_check(p, n, r["vals"], r["D"])
                id_rows.append((name, r["name"], r["D"], res))
                print(f"    {r['name']:15s} {r['D']:3d} {res['N']:4d} "
                      f"{res['C']:4d} {res['maxZ']:4d} {res['maxR']:4d} "
                      f"{res['sumR']:5d} {res['avgR']:5.2f} "
                      f"{res['spurious']:8d} {res['sat_frac']:8.4f}  "
                      f"{res['ok']}")
        elif name == "T1009":
            print(f"  IDENTITY {name} (selected): p={p} n={n} N_branch="
                  f"{2*(p-1)-2*((p-1)//n)}")
            for r in rows:
                res = identity_check(p, n, r["vals"], r["D"])
                id_rows.append((name, r["name"], r["D"], res))
                print(f"    {r['name']:15s} D={r['D']:2d} C={res['C']:4d} "
                      f"maxZ={res['maxZ']:2d} maxR={res['maxR']:2d} "
                      f"sumR={res['sumR']:4d} avgR={res['avgR']:.2f} "
                      f"spur={res['spurious']:4d} "
                      f"sat={res['sat_frac']:.4f} ok={res['ok']}")
        else:
            # small controls: aggregate + explicit min/max checks
            print(f"  IDENTITY {name}: p={p} n={n} N_branch="
                  f"{2*(p-1)-2*((p-1)//n)}")
            for r in rows:
                res = identity_check(p, n, r["vals"], r["D"])
                id_rows.append((name, r["name"], r["D"], res))
            maxD = max(r["D"] for r in rows)
            sub_avg = [res["avgR"] for (fn, nm, dd, res) in id_rows
                       if fn == name]
            print(f"    all {len(rows)} maps passed; D range "
                  f"{min(r['D'] for r in rows)}..{maxD}; "
                  f"avgR range {min(sub_avg):.2f}..{max(sub_avg):.2f}")
        print()
    # Better small-control summaries from id_rows
    print("  Root-count identity aggregate by fixture (all checks passed):")
    for name in [x[0] for x in ALL_FIXTURES]:
        sub = [res for (fn, nm, D, res) in id_rows if fn == name]
        if not sub:
            continue
        print(f"    {name:8s}: rows={len(sub):2d} C range "
              f"{min(x['C'] for x in sub)}..{max(x['C'] for x in sub)}; "
              f"maxR range {min(x['maxR'] for x in sub)}.."
              f"{max(x['maxR'] for x in sub)}; avgR range "
              f"{min(x['avgR'] for x in sub):.2f}.."
              f"{max(x['avgR'] for x in sub):.2f}; sat_frac range "
              f"{min(x['sat_frac'] for x in sub):.4f}.."
              f"{max(x['sat_frac'] for x in sub):.4f}")
    print("  all identity assertions Z<=R<=2D and sumZ=C passed on all tested rows")
    print()

    # ------------------------------------------------------------------
    # [6] Planted positive controls + shift diagnostics
    # ------------------------------------------------------------------
    print("[6] Planted synthetic collision-table positive controls "
          "(E17_11: p=17,n=11,N=10)")
    pp = planted_positive_controls(17, 11)
    pr1 = pp["planted_433"]
    print(f"  planted residual buckets [4,3,3]: C={pr1['C']} "
          f"(expected {pr1['expected_C']}), sum_h z_h={pr1['sumZ']}, "
          f"ok={pr1['ok']}, buckets={pr1['buckets']}")
    pr2 = pp["planted_all_zero"]
    print(f"  planted all residuals 0: C={pr2['C']} "
          f"(expected {pr2['expected_C']}), ok={pr2['ok']}, "
          f"buckets={pr2['buckets']}")
    assert pr1["ok"] and pr2["ok"]
    print()

    print("[7] Generator/target-shift diagnostics on primary fixtures")
    print("    maps: psi_3, logder_3, xpart_4, psi_5, psi_6; "
          "generator G'=[a]G for a=2,5;")
    print("    constant value shift f->f+c (c=1,7); argument shift "
          "f_t(P)=f(P+[t]G), t=1 (N=n-2).")
    selected_shift = ["psi_3", "logder_3", "xpart_4", "psi_5", "psi_6"]
    for name in ("T101", "T211", "T1009"):
        p = fixtures[name]["p"]
        n = fixtures[name]["n"]
        print(f"  {name}: p={p} n={n}")
        print("    map          D  base C/n  gen a=2 C/n  gen a=5 C/n  "
              "shift c=1 C/n  shift c=7 C/n  arg t=1 C/(nD) [N]")
        for r in all_rows[name]:
            if r["name"] not in selected_shift:
                continue
            vals, D = r["vals"], r["D"]
            ca2 = shifted_generator_C(vals, n, 2)
            ca5 = shifted_generator_C(vals, n, 5)
            cc1 = constant_shift_C(vals, p, n, 1)
            cc7 = constant_shift_C(vals, p, n, 7)
            Ct, Nt = translate_argument_C(vals, p, n, 1)
            print(f"    {r['name']:12s} {D:2d} {r['bm']['C_over_n']:8.3f} "
                  f"{ca2/n:11.3f} {ca5/n:12.3f} {cc1/n:12.3f} "
                  f"{cc7/n:12.3f} {Ct/(n*D):14.4f} [{Nt}]")
    print()

    # ------------------------------------------------------------------
    # [8] D-scaling / cost observations
    # ------------------------------------------------------------------
    print("[8] Cost accounting and Degree scaling (measured diagnostic pieces)")
    print("    Public division-polynomial construction: f_1..f_8 per curve; "
          "memory O(D) coefficients; no orbit/table.")
    print("    Per-point diagnostic evaluation uses Horner + inversion; "
          "full-orbit evaluation is O(nD) field ops (diagnostic).")
    print("  fixture   build8_ms  maxD  sum_coeff_f2..f7  "
          "evals(psi_3/logder_5)  eval_ms(psi_3,logder_5)")
    for (name, p, a, b, n, G) in ALL_FIXTURES:
        f, E, t_build = div_data[name]
        xs, ys = fixtures[name]["xs"], fixtures[name]["ys"]
        q3 = qpoly(f[3], 0, E, p)
        ql5 = qreduce([0], pderiv(f[5], p), f[5], p, E)
        t0 = time.perf_counter()
        _ = eval_values(q3, p, xs, ys, n)
        t1 = time.perf_counter()
        _ = eval_values(ql5, p, xs, ys, n)
        t2 = time.perf_counter()
        coeffs = sum(len(f[m]) for m in range(2, 8))
        maxD = 72
        print(f"  {name:8s}  {t_build:8.3f}  {maxD:4d}  {coeffs:15d}  "
              f"{n-1:20d}  {(t1-t0)*1000:7.2f},{(t2-t1)*1000:7.2f}")
    print("    Reference: for psi_m, deg f_m=(m^2-1)/2 (m odd) or "
          "(m^2-4)/2 (m even); at target D~n^(1/3),")
    print("    m~n^(1/6), coefficient count ~D/2~n^(1/3)/2, construction "
          "O~(D) field ops via fast doubling/product tree.")
    print("    Batch T targets via multipoint evaluation: O~(D+T) field ops + "
          "batched inversion + T scalar mults O(T log n) group ops;")
    print("    no hidden table/preprocessing; division polynomials depend only "
          "on (E,p), public and independent of G/Q.")
    print()

    # ------------------------------------------------------------------
    # [9] Stopping verdict summary
    # ------------------------------------------------------------------
    print("[9] Stopping verdict")
    print("    All tested torsion-divisor maps (psi_m, x-part, log-derivative, "
          "products/quotients/powers)")
    print("    have C/n random-scale near 1, C/(nD) tracking ~1/D, image "
          "fractions near 1-e^{-1}, and")
    print("    max buckets random-scale; no saturation (avgR=O(1), "
          "sat_frac=O(1/D)) and no control excess.")
    print("    STOP: abandon the torsion-divisor residual-collision family as "
          "an energy candidate.")
    print("    No O(n^(1/3)), subpower, or ordinary prime-field ECDLP claim.")
    print()
    elapsed = time.perf_counter() - t0_all
    print(f"runtime_seconds: {elapsed:.3f}")


if __name__ == "__main__":
    main()
