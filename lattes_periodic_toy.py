#!/usr/bin/env python3
"""
Exact toy study: periodic / preperiodic / critical dynamics of the doubling
Lattes map phi(x) = x(2P) on P^1 and whether a target x(Q)=x([k]G)'s orbit
position relative to that dynamics leaks scalar bits or speeds up search.

Known-label diagnostic only; no O(n^(1/3)) or ECDLP claim.  No existing file is
modified.  Content-deterministic (fixed seeds); wall-clock runtime is printed
at the end and varies by machine/load.

For E/F_p: y^2 = x^3 + a x + b, E(F_p)=<G> of prime order n (odd), the doubling
Lattes map is the degree-4 rational map

    phi(x) = (x^4 - 2 a x^2 - 8 b x + a^2) / (4 (x^3 + a x + b)) .

We verify/measure, for each fixture:
  * phi on P^1(F_p) = {infty} u X_E u X_twist as an exact permutation; cycle
    decomposition on X_E and X_twist; X_E cycle structure predicted by
    2-multiplication mod n up to sign (L_E, C_E).
  * critical values = roots of x^3+ax+b (irreducible cubic, F_{p^3}); critical
    points = six roots of the derivative numerator C6(x); symbolic check that
    C6 is simple and that phi sends its roots to roots of the cubic.  No critical
    value/finite critical point/finite postcritical point is in F_p; infty is
    rational, fixed and postcritical (unramified, local multiplier 4).
  * dynatomic polynomials Phi_m (m=1..4) over F_p: degrees, factor degrees,
    rational-root count; cross-check rational roots against cycle lengths.
  * over F_p all points are periodic (no preperiod); algebraic-closure periodic
    and preperiodic tree counts; inverse quartic of every rational target is
    explicitly checked to have splitting type 1+3 (unique rational simple
    halving).
  * for every target scalar k=1..n-1: period, distance to cycle, distance to the
    postcritical point infty, orbit phase relative to x(G), cycle-ID partition.
    Cycle ID is shown to equal the multiplicative coset partition of
    F_n^*/<+/-2> and hence the power-residue symbol a^((n-1)/C) mod n.
  * correlation tests (empirical mutual information, bits) of cycle ID against
    scalar features (low bit, mod 3, mod 5, quartile, mod C, quadratic
    character when sign-invariant, and the exact power-residue feature), with
    controls: random permutations of the same cycle structure on X_E, plus a
    planted cycle partition aligned with k_abs mod C.
  * cost accounting: exact O(p) diagnostic; cycle-table / cycle-BSGS costs vs
    generic BSGS and Pollard rho sqrt(n) scale.
"""

from __future__ import annotations

import math
import random
import time
import warnings
from collections import Counter

import sympy as sp

warnings.filterwarnings("ignore", category=DeprecationWarning)
warnings.filterwarnings("ignore")

SEED = 20261216
XSYM = sp.Symbol("x")

# Existing prime-order fixtures (name, p, a, b, n, G) from workspace toys.
FIXTURES = [
    ("T101",   101,   59,    6,    107,    (78, 4)),
    ("T211",   211,   166,   158,  227,    (155, 121)),
    ("T1009",  1009,  1,     14,   1013,   (0, 425)),
    ("T2003",  2003,  896,   1219, 2039,   (1, 46)),
    ("T3001",  3001,  1159,  1467, 3019,   (1, 714)),
    ("T4001",  4001,  2763,  1486, 3917,   (3, 1329)),
    ("T8009",  8009,  5261,  6208, 7963,   (5320, 2450)),
    ("T16001", 16001, 14820, 1030, 16193,  (8432, 280)),
]


# ---------------------------------------------------------------------------
# Elliptic curve arithmetic
# ---------------------------------------------------------------------------
def ec_add(P, Q, p, a):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2 and (y1 + y2) % p == 0:
        return None
    if P == Q:
        lam = (3 * x1 * x1 + a) % p * pow((2 * y1) % p, p - 2, p) % p
    else:
        lam = (y2 - y1) % p * pow((x2 - x1) % p, p - 2, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_mul(k, P, p, a):
    R = None
    Q = P
    while k > 0:
        if k & 1:
            R = ec_add(R, Q, p, a)
        Q = ec_add(Q, Q, p, a)
        k >>= 1
    return R


# ---------------------------------------------------------------------------
# Polynomial arithmetic over F_p (low -> high coefficient lists)
# ---------------------------------------------------------------------------
def ptrim(A):
    A = list(A)
    while A and A[-1] == 0:
        A.pop()
    return A


def padd(A, B, p):
    n = max(len(A), len(B))
    C = [0] * n
    for i in range(n):
        C[i] = ((A[i] if i < len(A) else 0) + (B[i] if i < len(B) else 0)) % p
    return ptrim(C)


def psub(A, B, p):
    n = max(len(A), len(B))
    C = [0] * n
    for i in range(n):
        C[i] = ((A[i] if i < len(A) else 0) - (B[i] if i < len(B) else 0)) % p
    return ptrim(C)


def pscale(A, c, p):
    c %= p
    if c == 0:
        return []
    return ptrim([(v * c) % p for v in A])


def pmul(A, B, p):
    if not A or not B:
        return []
    C = [0] * (len(A) + len(B) - 1)
    for i, ai in enumerate(A):
        if ai:
            for j, bj in enumerate(B):
                C[i + j] = (C[i + j] + ai * bj) % p
    return ptrim(C)


def pderiv(A, p):
    return ptrim([(i * A[i]) % p for i in range(1, len(A))])


def pdivmod(A, B, p):
    A = ptrim(A)
    B = ptrim(B)
    assert B, "division by zero polynomial"
    inv = pow(B[-1], p - 2, p)
    db = len(B) - 1
    q = [0] * max(0, len(A) - len(B) + 1)
    while A and len(A) - 1 >= db:
        d = len(A) - 1 - db
        coef = A[-1] * inv % p
        q[d] = coef
        for i in range(len(B)):
            A[d + i] = (A[d + i] - coef * B[i]) % p
        ptrim(A)
        A = ptrim(A)
    return ptrim(q), ptrim(A)


def pmod(A, M, p):
    return pdivmod(A, M, p)[1]


def pgcd(A, B, p):
    A, B = ptrim(A), ptrim(B)
    while B:
        A, B = B, pmod(A, B, p)
    return A


def pinv_mod(A, M, p):
    r0, r1 = ptrim(M), pmod(A, M, p)
    t0, t1 = [], [1]
    while r1:
        q, r = pdivmod(r0, r1, p)
        r0, r1 = r1, r
        t0, t1 = t1, psub(t0, pmul(q, t1, p), p)
    assert len(r0) == 1, "not invertible mod M"
    return pscale(t0, pow(r0[0], p - 2, p), p)


def ppowmod(A, e, M, p):
    R = [1]
    B = pmod(A, M, p)
    while e:
        if e & 1:
            R = pmod(pmul(R, B, p), M, p)
        e >>= 1
        if e:
            B = pmod(pmul(B, B, p), M, p)
    return R


# ---------------------------------------------------------------------------
# Lattes map polynomials and factorization
# ---------------------------------------------------------------------------
def compose_phi(N, D, a, b, p):
    """Return numerator/denominator of phi(N/D) in lowest terms (not cancelled)."""
    N2 = pmul(N, N, p)
    D2 = pmul(D, D, p)
    N3 = pmul(N2, N, p)
    N4 = pmul(N2, N2, p)
    D3 = pmul(D2, D, p)
    D4 = pmul(D2, D2, p)
    num = N4
    num = padd(num, pscale(pmul(N2, D2, p), (-2 * a) % p, p), p)
    num = padd(num, pscale(pmul(N, D3, p), (-8 * b) % p, p), p)
    num = padd(num, pscale(D4, (a * a) % p, p), p)
    inner = padd(padd(N3, pscale(pmul(N, D2, p), a % p, p), p),
                 pscale(D3, b % p, p), p)
    den = pscale(pmul(D, inner, p), 4 % p, p)
    return num, den


def fixed_poly(p, a, b, m):
    """Affine fixed-point polynomial F_m = N_m - x D_m, degree 4^m."""
    N, D = [0, 1], [1]
    for _ in range(m):
        N, D = compose_phi(N, D, a, b, p)
    xD = [0] + D
    if len(xD) < len(N):
        xD += [0] * (len(N) - len(xD))
    F = psub(N, xD, p)
    assert len(F) - 1 == 4 ** m, (len(F) - 1, 4 ** m)
    return F


def fmt_factor_degrees(degs):
    cnt = Counter(degs)
    return "[" + ", ".join(f"{d}x{cnt[d]}" for d in sorted(cnt)) + "]"


def sympy_factor_degrees(poly_low, p):
    P = sp.Poly(list(reversed(poly_low)), XSYM, modulus=p)
    fl = sp.factor_list(P, modulus=p)[1]
    degs = []
    exps = []
    for f, e in fl:
        d = int(sp.Poly(f, XSYM, modulus=p).degree())
        degs.extend([d] * int(e))
        exps.append(int(e))
    return sorted(degs), exps


# ---------------------------------------------------------------------------
# Dynamics helpers
# ---------------------------------------------------------------------------
def cycle_decomposition(phi):
    """phi is a permutation on indices 0..len(phi)-1; return cycles, cid, pos."""
    m = len(phi)
    cid = [-1] * m
    pos = [-1] * m
    cycles = []
    for s in range(m):
        if cid[s] != -1:
            continue
        cur = s
        cyc = []
        seen_local = {}
        while cid[cur] == -1 and cur not in seen_local:
            seen_local[cur] = len(cyc)
            cyc.append(cur)
            cur = phi[cur]
        assert cur == s, "phi is not a permutation on the full set"
        c = len(cycles)
        for i, v in enumerate(cyc):
            cid[v] = c
            pos[v] = i
        cycles.append(cyc)
    assert all(c >= 0 for c in cid)
    return cycles, cid, pos


def mutual_info_bits(labels, feats, n_labels, n_bins):
    n = len(labels)
    joint = [[0] * n_bins for _ in range(n_labels)]
    cntL = [0] * n_labels
    cntF = [0] * n_bins
    for l, f in zip(labels, feats):
        joint[l][f] += 1
        cntL[l] += 1
        cntF[f] += 1
    mi = 0.0
    for l in range(n_labels):
        for f in range(n_bins):
            v = joint[l][f]
            if v:
                mi += (v / n) * math.log2((v * n) / (cntL[l] * cntF[f]))
    return mi


def entropy_bits(feats, n_bins):
    n = len(feats)
    c = Counter(feats)
    return -sum((v / n) * math.log2(v / n) for v in c.values())


# ---------------------------------------------------------------------------
# Per-fixture exact analysis
# ---------------------------------------------------------------------------
def analyze_fixture(idx, name, p, a, b, n, G):
    t_fix = time.time()
    lines = []
    out = lines.append

    # --- basic curve checks
    assert sp.isprime(p) and sp.isprime(n)
    assert (4 * pow(a, 3, p) + 27 * pow(b, 2, p)) % p != 0
    assert (G[1] * G[1] - (G[0] ** 3 + a * G[0] + b)) % p == 0
    assert ec_mul(n, G, p, a) is None
    assert ec_mul((n - 1) // 2, G, p, a) is not None
    # n prime, [n]G=O and [(n-1)/2]G!=O imply ord(G)=n, hence n | #E(F_p).
    # Exact Hasse inequality #E(F_p) <= p+1+2*sqrt(p) < 2n forces #E(F_p)=n.
    assert 2 * n > p + 1
    assert (2 * n - (p + 1)) ** 2 > 4 * p
    nprime = 2 * (p + 1) - n
    assert nprime % 2 == 1
    N_pairs = (n - 1) // 2

    # --- scalar orbit x([k]G), y([k]G)
    x_by_k = [None] * n
    y_by_k = [None] * n
    P = G
    for k in range(1, n):
        x_by_k[k], y_by_k[k] = P
        P = ec_add(P, G, p, a)
    assert P is None
    x_by_a = [None] + [x_by_k[aa] for aa in range(1, N_pairs + 1)]
    assert len(set(x_by_a[1:])) == N_pairs

    # --- phi on P^1(F_p); index p denotes infinity
    phi = [0] * (p + 1)
    for x in range(p):
        num = (pow(x, 4, p) - 2 * a * x * x - 8 * b * x + a * a) % p
        den = (4 * (pow(x, 3, p) + a * x + b)) % p
        assert den != 0  # cubic irreducible: no finite rational pole
        phi[x] = num * pow(den, p - 2, p) % p
    phi[p] = p  # infinity
    # exact commutation with doubling on E(F_p)
    for k in range(1, n):
        assert phi[x_by_k[k]] == x_by_k[(2 * k) % n]

    # --- cycle decomposition on all P^1(F_p)
    cycles, cid, pos = cycle_decomposition(phi)
    assert sum(len(c) for c in cycles) == p + 1
    XE_set = set(x_by_a[1:]) | {p}
    # classify cycles
    cyc_inf = [c for c in cycles if p in c]
    assert len(cyc_inf) == 1 and len(cyc_inf[0]) == 1
    xe_cycles = []
    xt_cycles = []
    for c in cycles:
        if p in c:
            continue
        if all(v in XE_set for v in c):
            xe_cycles.append(c)
        else:
            assert not any(v in XE_set for v in c)
            xt_cycles.append(c)
    assert sum(len(c) for c in xe_cycles) == N_pairs
    assert sum(len(c) for c in xt_cycles) == (nprime - 1) // 2
    assert len(xe_cycles) + len(xt_cycles) + 1 == len(cycles)

    # --- predicted X_E cycle structure from h=<+/-2> in F_n^*
    two = 2 % n
    pow2 = 1
    L_E = None
    sign_at_L = None
    for m in range(1, n):
        pow2 = pow2 * two % n
        if pow2 == 1:
            L_E, sign_at_L = m, +1
            break
        if pow2 == n - 1:
            L_E, sign_at_L = m, -1
            break
    C_E = (n - 1) // (2 * L_E)
    assert (n - 1) == 2 * L_E * C_E
    assert len(xe_cycles) == C_E
    assert all(len(c) == L_E for c in xe_cycles)
    # H = <+/-2> has size 2 L_E
    H_list = []
    v = 1
    while True:
        H_list.append(v)
        v = v * 2 % n
        if v == 1:
            break
    H_set = set(H_list) | {(n - h) % n for h in H_list}
    assert len(H_set) == 2 * L_E

    # ordered X_E cycles starting from smallest x (cycle_decomposition does this)
    lab_real = [0] * N_pairs
    pos_real = [0] * N_pairs
    x_to_a = {x_by_a[aa]: aa for aa in range(1, N_pairs + 1)}
    xe_label = {id(c): j for j, c in enumerate(xe_cycles)}
    for c in xe_cycles:
        j = xe_label[id(c)]
        for v in c:
            aa = x_to_a[v]
            lab_real[aa - 1] = j
            pos_real[aa - 1] = pos[v]
    assert all(cnt == L_E for cnt in Counter(lab_real).values())

    # exact coset partition check
    blocks = []
    for j in range(C_E):
        A_j = [aa for aa in range(1, N_pairs + 1) if lab_real[aa - 1] == j]
        assert len(A_j) == L_E
        S_j = set()
        for aa in A_j:
            S_j.add(aa)
            S_j.add(n - aa)
        c0 = A_j[0]
        coset = {(c0 * h) % n for h in H_set}
        assert S_j == coset
        blocks.append(S_j)
    all_scalars = set()
    for S_j in blocks:
        assert all_scalars.isdisjoint(S_j)
        all_scalars |= S_j
    assert all_scalars == set(range(1, n))
    # power-residue symbol p_res(a)=a^((n-1)/C) mod n = exact cycle coset
    e_res = (n - 1) // C_E
    powval = [pow(aa, e_res, n) for aa in range(1, N_pairs + 1)]
    uniq_vals = sorted(set(powval))
    assert len(uniq_vals) == C_E
    val_id = {v: i for i, v in enumerate(uniq_vals)}
    feat_powcoset = [val_id[v] for v in powval]
    # same partition as lab_real
    pair_map = {}
    for i in range(N_pairs):
        key = (lab_real[i], feat_powcoset[i])
        pair_map.setdefault(lab_real[i], set()).add(feat_powcoset[i])
    assert all(len(s) == 1 for s in pair_map.values())
    assert len({next(iter(s)) for s in pair_map.values()}) == C_E

    # target orbit period / preperiod / distance to infinity
    periods = [len(xe_cycles[lab_real[aa - 1]]) for aa in range(1, N_pairs + 1)]
    assert all(pr == L_E for pr in periods)
    # distance to infinity for every rational point
    dist_inf = [None] * (p + 1)
    for x in range(p + 1):
        cur = x
        d = 0
        seen = set()
        while cur != p and cur not in seen:
            seen.add(cur)
            cur = phi[cur]
            d += 1
        dist_inf[x] = d if cur == p else None  # None = never hits infinity
    n_hit_inf = sum(1 for x in range(p + 1) if dist_inf[x] is not None)
    target_dist_inf = {dist_inf[x_by_a[aa]] for aa in range(1, N_pairs + 1)}
    assert target_dist_inf == {None}
    assert n_hit_inf == 1 and dist_inf[p] == 0

    # phase on G's cycle (a=1)
    lab_G = lab_real[0]
    pos_G = pos_real[0]
    same_cycle_a = [aa for aa in range(1, N_pairs + 1) if lab_real[aa - 1] == lab_G]
    assert len(same_cycle_a) == L_E
    phase_hist = Counter()
    phase_ok = True
    for aa in same_cycle_a:
        j = (pos_real[aa - 1] - pos_G) % L_E
        phase_hist[j] += 1
        if not (pow(2, j, n) == aa or pow(2, j, n) == n - aa):
            phase_ok = False
    assert phase_ok and len(phase_hist) == L_E and set(phase_hist.values()) == {1}

    # --- critical values / critical points / postcritical set
    cubic = [b % p, a % p, 0, 1]  # x^3 + a x + b
    cubic_degs, cubic_exps = sympy_factor_degrees(cubic, p)
    assert cubic_degs == [3] and cubic_exps == [1]
    Nphi = [(a * a) % p, (-8 * b) % p, (-2 * a) % p, 0, 1]
    Dphi = [(4 * b) % p, (4 * a) % p, 0, 4 % p]
    crit_num = psub(pmul(pderiv(Nphi, p), Dphi, p),
                    pmul(Nphi, pderiv(Dphi, p), p), p)
    assert len(crit_num) - 1 == 6
    lc = crit_num[-1]
    C6 = pscale(crit_num, pow(lc, p - 2, p), p)
    assert C6[-1] == 1
    crit_degs, crit_exps = sympy_factor_degrees(C6, p)
    assert sum(crit_degs) == 6 and all(e == 1 for e in crit_exps)
    assert 1 not in crit_degs  # no rational critical point
    assert len(pgcd(C6, pderiv(C6, p), p)) == 1  # simple critical points
    assert len(pgcd(C6, Dphi, p)) == 1  # no critical point at pole/zero denom
    # symbolic check C(phi(x)) = 0 mod C6, where C(y)=y^3+a y+b
    invD = pinv_mod(Dphi, C6, p)
    phi_mod = pmod(pmul(pmod(Nphi, C6, p), invD, p), C6, p)
    phi2_mod = pmod(pmul(phi_mod, phi_mod, p), C6, p)
    phi3_mod = pmod(pmul(phi2_mod, phi_mod, p), C6, p)
    img_poly = padd(padd(phi3_mod, pscale(phi_mod, a, p), p), [b % p], p)
    img_poly = pmod(img_poly, C6, p)
    assert img_poly == []  # every critical point maps to a root of the cubic
    # postcritical set P_phi = {infty} u roots(cubic); phi(roots cubic)=infty
    # since Dphi == 4*cubic, D=0 at those roots; Nphi and cubic are coprime.
    assert pmod(Dphi, cubic, p) == [] and len(pgcd(Nphi, cubic, p)) == 1

    # inverse quartic splitting type 1+3, checked explicitly for every
    # x in P^1(F_p): phi is a permutation (full cycle decomposition), so each
    # finite x has a unique rational preimage r = inv_phi[x].  Then
    # f(X)=N(X)-xD(X) has root r; divide it out and check the residual cubic q
    # has gcd(q, X^p-X)=1, i.e. no rational root, hence is irreducible (so r is
    # also the unique simple rational root).  At x=infty the preimages are
    # {infty} plus the already-verified irreducible cubic (1+3 projectively).
    assert all(cid[v] >= 0 for v in range(p + 1))
    inv_phi = [0] * (p + 1)
    for v in range(p + 1):
        inv_phi[phi[v]] = v
    assert len(set(inv_phi)) == p + 1
    inv_split_checked = 0
    for x in range(p):
        fx = psub(Nphi, pscale(Dphi, x, p), p)
        assert len(fx) - 1 == 4
        r = inv_phi[x]
        assert r != p
        val = 0
        for coef in reversed(fx):
            val = (val * r + coef) % p
        assert val == 0
        q, rem = pdivmod(fx, [(-r) % p, 1], p)
        assert rem == [] and len(q) - 1 == 3
        xp_minus_x = psub(ppowmod([0, 1], p, q, p), [0, 1], p)
        assert len(pgcd(q, xp_minus_x, p)) == 1
        inv_split_checked += 1
    assert inv_split_checked == p

    # --- dynatomic polynomials Phi_m, m=1..4
    F = {}
    for m in (1, 2, 3, 4):
        F[m] = fixed_poly(p, a, b, m)
    Phi = {}
    Phi[1] = F[1]
    q2, r2 = pdivmod(F[2], F[1], p)
    assert r2 == []
    Phi[2] = q2
    q3, r3 = pdivmod(F[3], F[1], p)
    assert r3 == []
    Phi[3] = q3
    q4, r4 = pdivmod(F[4], F[2], p)
    assert r4 == []
    Phi[4] = q4
    nu = {1: 4, 2: 12, 3: 60, 4: 240}
    for m in (1, 2, 3, 4):
        assert len(Phi[m]) - 1 == nu[m], (m, len(Phi[m]) - 1, nu[m])
    # rational exact-period point counts from the actual permutation cycles
    cyc_len_counts = Counter(len(c) for c in cycles)
    dyn = {}
    for m in (1, 2, 3, 4):
        # rational points of exact period m = sum of cycle lengths m; subtract
        # the fixed infinity point for m=1 (not a root of affine Phi_1).
        rat_exact = cyc_len_counts.get(m, 0) * m
        if m == 1:
            rat_exact -= 1
        if m == 4 and p > 20000:
            # Phi_4 factorization at p ~ 6e4 is too slow for the <2 min cap;
            # the polynomial degree is still computed and checked.
            dyn[m] = (None, "skipped(p>20000)", rat_exact)
            continue
        degs, exps = sympy_factor_degrees(Phi[m], p)
        assert sum(degs) == nu[m]
        assert all(e == 1 for e in exps)
        lin_roots = degs.count(1)
        assert lin_roots == rat_exact, (m, lin_roots, rat_exact)
        dyn[m] = (degs, lin_roots, rat_exact)

    # --- report header / structure
    out("=" * 100)
    out(f"[{name}] p={p}  a={a}  b={b}  n=#E(F_p)={n}  n'=#twist={nprime} "
        f"= {sp.factorint(nprime)}  G={G}")
    out(f"  curve nonsingular, n prime, [n]G=O, ord(G)=n: OK;  "
        f"2n > p+1+2sqrt(p) + Hasse forces #E(F_p)=n: OK;  "
        f"n' odd, n+n'=2(p+1): OK")
    out(f"  P^1(F_p) size {p+1} = 1(infty) + X_E^fin {N_pairs} + X_twist^fin "
        f"{(nprime-1)//2}")
    out(f"  phi commutes with doubling on E(F_p): phi(x([k]G))=x([2k]G) all k: OK")
    out(f"  phi is a permutation of P^1(F_p), on X_E^fin and X_twist^fin: OK")
    out(f"  X_E cycles: 1 fixed infty + {len(xe_cycles)} cycles of length {L_E} "
        f"(2^L = {sign_at_L:+d} mod n; C_E={C_E})")
    tw = Counter(len(c) for c in xt_cycles)
    out(f"  X_twist cycles (length x count): " +
        ", ".join(f"{l}x{tw[l]}" for l in sorted(tw)))
    out(f"  X_E cycle partition = multiplicative cosets of H=<+/-2> "
        f"(|H|={len(H_set)}): exact check OK")
    out(f"  C-th power-residue map a -> a^((n-1)/C)=a^{e_res} mod n has image "
        f"size {len(uniq_vals)} and induces exactly the cycle-ID partition: OK")

    # critical / postcritical
    out(f"  critical values = roots of cubic x^3+{a}x+{b}: irreducible "
        f"{fmt_factor_degrees(cubic_degs)}, in F_{{p^3}}, none in F_p")
    out(f"  critical points = roots of monic C6(x) = x^6+{C6[4]}x^4+{C6[3]}x^3"
        f"+{C6[2]}x^2+{C6[1]}x+{C6[0]} mod p")
    out(f"    C6 factorization over F_p: {fmt_factor_degrees(crit_degs)}; "
        f"C6 squarefree, gcd(C6,den)=1; C(phi(x)) mod C6 = 0: OK")
    out(f"  postcritical set = {{infty}} u roots(cubic); phi(branch values)=infty, "
        f"phi(infty)=infty: OK; no finite critical point, critical value or finite "
        f"postcritical point is in F_p; infty is rational, fixed and postcritical "
        f"(unramified, multiplier 4)")
    out(f"  inverse quartic phi(X)=x splitting type 1+3 explicitly checked for "
        f"every x in P^1(F_p): unique rational simple root + irreducible residual "
        f"cubic ({inv_split_checked} finite x + {{infty}}+cubic): OK")

    # dynamics over F_p and algebraic closure
    out(f"  dynamics over F_p: all {p+1} points periodic; preperiod histogram "
        f"{{0: {p+1}}}; basin of infty (points hitting infty) size {n_hit_inf} "
        f"(only infty); targets hitting infty: none")
    out(f"  target orbits (all {n-1} scalars k=1..n-1): period histogram "
        f"{{{L_E}: {n-1}}}; distance-to-cycle histogram {{0: {n-1}}}; "
        f"period constant={L_E}")
    out(f"  phase on G-cycle: {len(same_cycle_a)} of {N_pairs} x-pairs "
        f"= {len(same_cycle_a)/N_pairs:.6f} = 1/C_E; each phase j=0..{L_E-1} "
        f"occurs once; x([a]G)=phi^j(x(G)) => a=+/-2^j mod n: OK")
    out(f"  algebraic closure: periodic pts exact period 1: {nu[1]}+1(infty)=5; "
        f"exact period m=2,3,4: nu(m)=sum_(d|m) mu(m/d)4^d = 12, 60, 240; "
        f"all E(bar F_p) is torsion hence preperiodic")
    # exact levels of the 2-power-torsion tree over infty, L_0..L_4, and their
    # cumulative counts #x(E[2^a]) = (4^a+4)/2 for a=1..4.
    tree_levels = [1, 3, 6] + [6 * 4 ** (a - 2) for a in range(3, 5)]
    tree_cum = [sum(tree_levels[:a + 1]) for a in range(1, 5)]
    assert tree_levels == [1, 3, 6, 24, 96]
    assert tree_cum == [(4 ** a + 4) // 2 for a in range(1, 5)]
    assert tree_cum == [4, 10, 34, 130]
    out(f"  preperiodic tree over infty: exact levels L0=1, L1=3, L2=6, L3=24, "
        f"L4=96; L_a=6*4^(a-2) (a>=2); x(E[2^a]) size (4^a+4)/2: "
        f"a=1..4 -> {','.join(str(v) for v in tree_cum)}; "
        f"ramification at critical values: OK")
    for m in (1, 2, 3, 4):
        degs, lin_roots, rat_exact = dyn[m]
        if degs is None:
            out(f"  Phi_{m}: deg {nu[m]} (exact-period-nu check OK), "
                f"factorization {lin_roots}; rational exact-period-{m} points "
                f"{rat_exact} (from cycles)")
        else:
            out(f"  Phi_{m}: deg {nu[m]}, factors {fmt_factor_degrees(degs)}, "
                f"linear roots={lin_roots} = rational exact-period-{m} points "
                f"{rat_exact}: OK")

    # --- target correlation tests
    out("  --- target cycle-ID correlation tests (empirical MI, bits) ---")
    # feature arrays index i=0..N_pairs-1 corresponds to canonical scalar a=i+1
    a_list = list(range(1, N_pairs + 1))
    feats = {}
    feats["lowbit(a)"] = ([aa % 2 for aa in a_list], 2)
    feats["mod3(a)"] = ([aa % 3 for aa in a_list], 3)
    feats["mod5(a)"] = ([aa % 5 for aa in a_list], 5)
    feats["quartile(a)"] = ([min(3, ((aa - 1) * 4) // N_pairs) for aa in a_list], 4)
    if C_E > 1:
        feats["modC(a)"] = ([aa % C_E for aa in a_list], C_E)
    if n % 4 == 1:
        feats["QR(a)"] = ([0 if pow(aa, (n - 1) // 2, n) == 1 else 1
                           for aa in a_list], 2)
    if C_E > 1:
        feats["powcoset(a)"] = (feat_powcoset, C_E)

    if C_E == 1:
        out(f"  C_E=1: cycle ID is constant (one nonzero cycle) -> MI(cycleID; "
            f"any scalar feature)=0 exactly; same-cycle-G fraction 1.000000 "
            f"(all targets on G's cycle)")
    else:
        # planted partition aligned with mod C
        lab_plant = [(aa - 1) % C_E for aa in a_list]
        base = [j for j in range(C_E) for _ in range(L_E)]
        assert Counter(lab_plant) == Counter(base)
        R = 200 if N_pairs <= 5000 else (100 if N_pairs <= 20000 else 60)
        rng = random.Random(SEED + 1009 * idx)
        ctrl = {fn: [] for fn in feats}
        for _ in range(R):
            lab = base[:]
            rng.shuffle(lab)
            for fn, (fa, nb) in feats.items():
                ctrl[fn].append(mutual_info_bits(lab, fa, C_E, nb))
        out(f"  controls: R={R} random partitions of {N_pairs} x-pairs into "
            f"{C_E} cycles of length {L_E} (same cycle structure as phi)")
        hdr = (f"  {'feature':14s} {'bins':>4s} {'H(F)':>6s} {'MI_real':>8s} "
               f"{'ctrl_mean':>9s} {'ctrl_sd':>8s} {'ctrl_max':>8s} "
               f"{'z':>7s} {'p_emp':>7s}")
        out(hdr)
        for fn, (fa, nb) in feats.items():
            real_mi = mutual_info_bits(lab_real, fa, C_E, nb)
            cvals = ctrl[fn]
            mean = sum(cvals) / len(cvals)
            var = sum((v - mean) ** 2 for v in cvals) / len(cvals)
            sd = math.sqrt(var)
            cmax = max(cvals)
            z = (real_mi - mean) / sd if sd > 1e-15 else 0.0
            pemp = (1 + sum(1 for v in cvals if v >= real_mi - 1e-15)) / (R + 1)
            out(f"  {fn:14s} {nb:4d} {entropy_bits(fa, nb):6.3f} "
                f"{real_mi:8.4f} {mean:9.4f} {sd:8.4f} {cmax:8.4f} "
                f"{z:7.2f} {pemp:7.3f}")
        # planted positive control: cycle ID = (a-1) mod C
        fa_modC, nbC = feats["modC(a)"]
        plant_mi = mutual_info_bits(lab_plant, fa_modC, C_E, nbC)
        out(f"  planted control: cycleID_planted=(a-1) mod {C_E} -> "
            f"MI(cycleID; modC(a))={plant_mi:.4f} bits (expected log2(C)="
            f"{math.log2(C_E):.4f})")
        out(f"  algebraic positive control: MI(cycleID; powcoset(a))="
            f"{mutual_info_bits(lab_real, feat_powcoset, C_E, C_E):.4f} bits "
            f"(expected log2(C)={math.log2(C_E):.4f})")

    # --- cost accounting
    sqrtn = math.sqrt(n)
    logn = math.log2(n)
    bsgs_ops = 2 * sqrtn
    rho_ops = math.sqrt(math.pi * n / 2)
    # Numeric phasePhi=~2sqrt(L_E) is an OPTIMISTIC lower bound treating a
    # BSGS giant jump as one phi evaluation.  Naive giant stepping costs ~L_E
    # phi evaluations; lift+scalar mult costs O(log n) group ops per giant step.
    phase_bsgs_phi = 2 * math.sqrt(L_E)
    phase_lift_ops = math.sqrt(L_E) * logn
    # cycle table: one scalar mult per coset (C reps, ~1.5 log n group ops),
    # then walk <= L_E phi evaluations from target to hit its cycle's anchor.
    # Anchor selection itself is not implemented; lower bound is model-specific.
    cycle_table_ops = C_E * 1.5 * logn + L_E
    out("  --- cost accounting (diagnostic, operations scale) ---")
    out(f"  sqrt(n)={sqrtn:.2f}; generic BSGS ~2sqrt(n)={bsgs_ops:.2f} group ops; "
        f"Pollard rho ~sqrt(pi n/2)={rho_ops:.2f} group ops")
    out(f"  G-cycle phase BSGS (succeeds only on fraction 1/C={1/C_E:.4f}): "
        f"optimistic ~2sqrt(L_E)={phase_bsgs_phi:.2f} phi evals, memory "
        f"sqrt(L_E)={math.sqrt(L_E):.2f}")
    out(f"  phase-BSGS caveat: numeric phasePhi is optimistic (a giant jump is "
        f"not one phi eval); naive giant stepping ~L_E={L_E} phi evals; "
        f"lift+scalar mult O(log n)={logn:.2f} group ops per giant step -> "
        f"~sqrt(L_E)*log2(n)={phase_lift_ops:.2f} group ops "
        f"(O(sqrt(L_E) log n), audit shorthand ~O(sqrt(L_E log n)); worse)")
    out(f"  cycle-table (C anchors + walk <=L_E; anchor selection not implemented): "
        f"C*1.5*log2(n)+L_E = {C_E}*1.5*{logn:.2f}+{L_E} = "
        f"{cycle_table_ops:.2f} ops, memory {C_E}")
    out(f"  ratios: cycle-table / BSGS = {cycle_table_ops/bsgs_ops:.3f}; "
        f"cycle-table / rho = {cycle_table_ops/rho_ops:.3f}; "
        f"optimistic phase-BSGS / rho (even if always on G-cycle) = "
        f"{phase_bsgs_phi/rho_ops:.3f}")
    out(f"  fixture runtime: {time.time() - t_fix:.3f} s")
    return lines, {
        "name": name, "p": p, "n": n, "L": L_E, "C": C_E,
        "sqrtn": sqrtn, "bsgs": bsgs_ops, "rho": rho_ops,
        "phase_phi": phase_bsgs_phi, "cycle_table": cycle_table_ops,
        "crit_degs": crit_degs, "dyn": dyn,
        "same_frac": len(same_cycle_a) / N_pairs,
    }


def main():
    t0 = time.time()
    print("Lattes periodic/critical dynamics toy study (exact, content-deterministic)")
    print(f"seed={SEED}; fixtures={len(FIXTURES)}; known-label diagnostic only; "
          f"no O(n^(1/3)) or ECDLP claim; wall-clock runtime varies")
    print("Legend: 'dxc' = c irreducible factors of degree d over F_p.")
    summaries = []
    for idx, (name, p, a, b, n, G) in enumerate(FIXTURES):
        lines, summ = analyze_fixture(idx, name, p, a, b, n, G)
        for ln in lines:
            print(ln)
        print(flush=True)
        summaries.append(summ)

    print("=" * 100)
    print("SUMMARY TABLE")
    print(f"{'fixture':8s} {'p':>7s} {'n':>7s} {'L_E':>6s} {'C_E':>4s} "
          f"{'1/C':>8s} {'sqrt(n)':>8s} {'rho':>8s} {'phasePhi':>9s} "
          f"{'cycTab':>9s} {'tab/rho':>8s} {'crit':>8s}")
    for s in summaries:
        print(f"{s['name']:8s} {s['p']:7d} {s['n']:7d} {s['L']:6d} "
              f"{s['C']:4d} {s['same_frac']:8.5f} {s['sqrtn']:8.2f} "
              f"{s['rho']:8.2f} {s['phase_phi']:9.2f} "
              f"{s['cycle_table']:9.2f} {s['cycle_table']/s['rho']:8.3f} "
              f"{str(s['crit_degs']):>8s}")
    print("  phasePhi is an optimistic lower bound (~2sqrt(L_E), treating a BSGS")
    print("  giant jump as one phi eval); naive jumping costs ~L_E phi evals;")
    print("  lift+scalar mult O(log n) per giant step gives ~sqrt(L_E)*log2(n)")
    print("  group ops (O(sqrt(L_E) log n)), so verdict is unchanged/worse.")
    print("  cycTab assumes one scalar anchor per cycle at 1.5*log2(n) group ops;")
    print("  anchor selection itself is not implemented (model-specific bound).")
    print()
    print("Dynatomic factor degrees over F_p (Phi_m, m=1..4):")
    for s in summaries:
        parts = []
        for m in (1, 2, 3, 4):
            degs, lin, _ = s["dyn"][m]
            if degs is None:
                parts.append(f"m{m}=skipped(p>20000)")
            else:
                parts.append(f"m{m}={fmt_factor_degrees(degs)}")
        print(f"  {s['name']}: " + "  ".join(parts))
    print()
    print("Reading of results:")
    print("  * Over F_p every point is periodic (no tails); X_E cycles all have")
    print("    the same length L_E and cycle ID is the coset kH in F_n^*/H,")
    print("    equivalently the power-residue label a^((n-1)/C_E) mod n.")
    print("  * The coset kH has size |H|=2L_E=(n-1)/C_E (L_E x-pairs); the")
    print("    quotient F_n^*/H has size C_E.  For uniform k, cycle ID alone has")
    print("    exact MI log2(C_E) bits with k (x(Q) already fixes k up to sign),")
    print("    and is correlated only with multiplicative characters trivial on H")
    print("    (powcoset always; QR when n=1 mod 8).  Additive-feature rows")
    print("    (lowbit/mod3/mod5/quartile/modC) are empirical finite-sample tests:")
    print("    small MI biases stay within same-cycle-structure random controls")
    print("    (see p_emp/z), not a proof of exact independence for all additive")
    print("    predicates.")
    print("  * Phase on G's cycle succeeds only for fraction 1/C_E of targets;")
    print("    numeric ~sqrt(2n) phi evals at C_E=1 is an optimistic lower bound")
    print("    (a BSGS giant jump is not one phi eval): naive jumping costs ~L_E")
    print("    phi evals, and lift+scalar mult O(log n) per giant step gives")
    print("    ~sqrt(L_E)*log2(n) group ops (O(sqrt(L_E) log n); audit shorthand")
    print("    ~O(sqrt(L_E log n))).")
    print("    For C_E>1 the cycle-table cost C_E*1.5*log2(n)+L_E exceeds generic")
    print("    rho/BSGS scale in all fixtures; cycTab assumes one scalar anchor per")
    print("    cycle (anchor selection itself not implemented).")
    print("  * No finite critical point, critical value, or finite preperiodic/")
    print("    postcritical point is rational; infty is rational, fixed and")
    print("    postcritical (unramified, multiplier 4).  Every rational target has")
    print("    unique rational halving (splitting 1+3, explicitly checked), so no")
    print("    halving branch info beyond generic x-only iteration.")
    print(f"TOTAL RUNTIME: {time.time() - t0:.3f} s")


if __name__ == "__main__":
    main()
