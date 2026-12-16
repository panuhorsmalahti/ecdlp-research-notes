#!/usr/bin/env python3
"""
Wedge line-incidence experiment for the m=6 split pair-sum algebra (toys).

Exact identity (see STRUCTURED_NORM_ALGORITHMS.md):
  S4(a,b,c,T) = Q( v(a,b) wedge v(c,T) ),
where v(X,Y)=(A,B,C)=(c2,c1,c0) are the coefficients of S3(X,Y,U) as a
quadratic in U, and Q(W20,W21,W10)=W20^2 - W21 W10.

For fixed u=v(c,T), q_u(W)=Q(W wedge u) is a quadratic form in W with
radical span(u). Over F_p it factors as either
  * two F_p linear forms (or a double line), or
  * an anisotropic binary form: q_u(W)=0 over F_p iff W is proportional to u.
Thus P_T(W)=prod_{c in C} q_{v(c,T)}(W) is a product of <=2N F_p lines
(plus possible radical/anisotropic conditions), and T is 6-decomposable iff
some point V(a,b)=v(a,b), (a,b) in C x C, lies on one of those lines (or is
proportional to an anisotropic u).

Algorithms tested here:
  (L0) direct line-point incidence on the N^2 point set V(C x C);
  (L1) per-line algebraic test WITHOUT building V(C x C):
       for a line L, g_L(a,b)=L(v(a,b)) is bidegree <=(2,2) in (a,b).
       h_L(b)=prod_{a in C} g_L(a,b) (product tree, deg <= 2|C|);
       line contains a grid point  <=>  gcd(h_L mod R2, R2) != 1.
       Each line costs O(|C|) factors and O(M(N) log N) with fast poly mult,
       i.e. O(N log^2 N) per line; <= 2N lines => O(N^2 log^2 N) per target,
       O(N) memory (no N^2 point table).
  (L2) anisotropic radical check: exact per-radical-line algebraic test using
       two linear forms phi1,phi2 (v(a,b) proportional u <=> phi1=phi2=0),
       also O(N log^2 N) per radical line.
Both tests are verified against brute-force reachability on T101/T211 and
against each other on T1009, for reachable and non-reachable targets.
"""

from __future__ import annotations

import random
import time

FIXTURES = [
    dict(name="T101", p=101, a=59, b=6, n=107, G=(78, 4), Q=(28, 28)),
    dict(name="T211", p=211, a=166, b=158, n=227, G=(155, 121), Q=(79, 79)),
    dict(name="T1009", p=1009, a=1, b=14, n=1013, G=(0, 425), Q=(779, 357)),
]


# ---------------------------------------------------------------------------
# EC arithmetic
# ---------------------------------------------------------------------------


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
        lam = (3 * x1 * x1 + a) * pow(2 * y1 % p, -1, p) % p
    else:
        lam = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_mul(k, P, p, a):
    R = None
    A = P
    while k:
        if k & 1:
            R = ec_add(R, A, p, a)
        A = ec_add(A, A, p, a)
        k >>= 1
    return R


def point_from_x(x, p, a, b):
    rhs = (x * x * x + a * x + b) % p
    for y in range(p):
        if y * y % p == rhs:
            return (x, y)
    return None


def pick_S(n, G, p, a, B, rng):
    xs = []
    while len(xs) < B:
        s = rng.randrange(1, n)
        P = ec_mul(s, G, p, a)
        if P is not None and P[0] not in xs:
            xs.append(P[0])
    return xs


# ---------------------------------------------------------------------------
# Semaev forms and wedge identity
# ---------------------------------------------------------------------------


def f3_coeffs(A, Bv, p, a, b):
    c2 = ((A - Bv) ** 2) % p
    c1 = (-2 * ((A + Bv) * (A * Bv + a) + 2 * b)) % p
    c0 = ((A * Bv - a) ** 2 - 4 * b * (A + Bv)) % p
    return c0, c1, c2


def vvec(X, Y, p, ac, bc):
    c0, c1, c2 = f3_coeffs(X, Y, p, ac, bc)
    return (c2 % p, c1 % p, c0 % p)


def wedge_q(W, u, p):
    A, B, C = W
    Ap, Bp, Cp = u
    W20 = (A * Cp - C * Ap) % p
    W21 = (A * Bp - B * Ap) % p
    W10 = (B * Cp - C * Bp) % p
    return (W20 * W20 - W21 * W10) % p


def s4_val(A, Bv, C, T, p, ac, bc):
    a0, a1, a2 = f3_coeffs(A, Bv, p, ac, bc)
    b0, b1, b2 = f3_coeffs(C, T, p, ac, bc)
    return ((a2 * b0 - a0 * b2) ** 2
            - (a2 * b1 - a1 * b2) * (a1 * b0 - a0 * b1)) % p


def mod_sqrt(a, p):
    a %= p
    if a == 0:
        return 0
    if pow(a, (p - 1) // 2, p) != 1:
        return None
    if p % 4 == 3:
        return pow(a, (p + 1) // 4, p)
    # Tonelli-Shanks
    q = p - 1
    s = 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = next(t for t in range(2, p) if pow(t, (p - 1) // 2, p) == p - 1)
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
        r = r * b % p
        t = t * b * b % p
        c = b * b % p
        m = i
    return r


def lift3(vec):
    return [vec[0] % 1, vec[1] % 1]


# ---------------------------------------------------------------------------
# factor q_u(W) = Q(W wedge u) into F_p linear factors / radical condition
# ---------------------------------------------------------------------------


def line_forms_for_u(u, p):
    """Return (lines, radical) where lines is list of nonzero coefficient
    triples L=(l0,l1,l2) with q_u(W)=constant*prod (L.W) when split,
    and radical=True if the binary quotient form is anisotropic over F_p
    (then q_u(W)=0 over F_p iff W is proportional to u).
    For a double line only one line is returned (multiplicity irrelevant).
    """
    u = [x % p for x in u]
    # choose k with u[k] != 0
    k = next(i for i in range(3) if u[i])
    others = [i for i in range(3) if i != k]
    j1, j2 = others
    invuk = pow(u[k], -1, p)

    def phi_vec(j):
        v = [0, 0, 0]
        v[j] = 1
        v[k] = (-u[j] * invuk) % p
        return v

    phi1 = phi_vec(j1)
    phi2 = phi_vec(j2)

    def q_unit(i):
        e = [0, 0, 0]
        e[i] = 1
        return wedge_q(e, u, p)

    m11 = q_unit(j1)
    m22 = q_unit(j2)
    e12 = [0, 0, 0]
    e12[j1] = 1
    e12[j2] = 1
    m12 = ((wedge_q(e12, u, p) - m11 - m22) * pow(2, -1, p)) % p

    def lin(a1, a2):
        return [(a1 * phi1[i] + a2 * phi2[i]) % p for i in range(3)]

    lines = []
    if m11 % p != 0:
        disc = (m12 * m12 - m11 * m22) % p
        s = mod_sqrt(disc, p)
        if s is None:
            return [], True
        invm = pow(m11, -1, p)
        r1 = ((-m12 + s) * invm) % p
        r2 = ((-m12 - s) * invm) % p
        L1 = lin(1, (-r1) % p)
        lines.append(L1)
        if r2 != r1:
            lines.append(lin(1, (-r2) % p))
        return lines, False
    else:
        if m12 % p != 0:
            # q = phi2 * (2*m12*phi1 + m22*phi2)
            lines.append(phi2)
            L2 = [(2 * m12 * phi1[i] + m22 * phi2[i]) % p for i in range(3)]
            lines.append(L2)
            return lines, False
        else:
            # q = m22 * phi2^2
            lines.append(phi2)
            return lines, False


def radical_phis(u, p):
    u = [x % p for x in u]
    k = next(i for i in range(3) if u[i])
    others = [i for i in range(3) if i != k]
    j1, j2 = others
    invuk = pow(u[k], -1, p)
    out = []
    for j in (j1, j2):
        ph = [0, 0, 0]
        ph[j] = 1
        ph[k] = (-u[j] * invuk) % p
        out.append(ph)
    return out


# ---------------------------------------------------------------------------
# univariate polynomials over F_p
# ---------------------------------------------------------------------------


def ptrim(A):
    while len(A) > 1 and A[-1] == 0:
        A.pop()
    return A


def pmul(A, B, p):
    if A == [0] or B == [0]:
        return [0]
    C = [0] * (len(A) + len(B) - 1)
    for i, ai in enumerate(A):
        if ai:
            for j, bj in enumerate(B):
                if bj:
                    C[i + j] = (C[i + j] + ai * bj) % p
    return ptrim(C)


def padd(A, B, p):
    n = max(len(A), len(B))
    C = [0] * n
    for i in range(n):
        C[i] = ((A[i] if i < len(A) else 0) + (B[i] if i < len(B) else 0)) % p
    return ptrim(C)


def pscale(A, c, p):
    c %= p
    if c == 0:
        return [0]
    return ptrim([(x * c) % p for x in A])


def pdivmod(A, B, p):
    A = ptrim(list(A))
    B = ptrim(list(B))
    if B == [0]:
        raise ZeroDivisionError
    if len(A) < len(B):
        return [0], A
    inv = pow(B[-1], -1, p)
    Q = [0] * (len(A) - len(B) + 1)
    while len(A) >= len(B) and not (len(A) == 1 and A[0] == 0):
        d = len(A) - len(B)
        coef = A[-1] * inv % p
        Q[d] = coef
        if coef:
            for i in range(len(B)):
                A[d + i] = (A[d + i] - coef * B[i]) % p
        ptrim(A)
    return ptrim(Q), ptrim(A)


def pgcd(A, B, p):
    A, B = ptrim(list(A)), ptrim(list(B))
    while not (len(B) == 1 and B[0] == 0):
        _, R = pdivmod(A, B, p)
        A, B = B, R
    inv = pow(A[-1], -1, p)
    return pscale(A, inv, p)


def poly_mul_tree(factors, p):
    if not factors:
        return [1]
    cur = factors
    while len(cur) > 1:
        nxt = []
        for i in range(0, len(cur), 2):
            if i + 1 < len(cur):
                nxt.append(pmul(cur[i], cur[i + 1], p))
            else:
                nxt.append(cur[i])
        cur = nxt
    return cur[0]


def build_R2(S, p, ac, bc):
    factors = []
    for i, s in enumerate(S):
        for t in S[i:]:
            c0, c1, c2 = f3_coeffs(s, t, p, ac, bc)
            if c2:
                inv = pow(c2, -1, p)
                factors.append([(c0 * inv) % p, (c1 * inv) % p, 1])
            elif c1:
                factors.append([(c0 * pow(c1, -1, p)) % p, 1])
    return poly_mul_tree(factors, p)


def pair_sum_roots(S, p, ac, bc):
    pts = [point_from_x(x, p, ac, bc) for x in S]
    out = set()
    for i, P in enumerate(pts):
        Q = ec_add(P, P, p, ac)
        if Q is not None:
            out.add(Q[0])
        for j in range(i + 1, len(pts)):
            R = pts[j]
            for cand in (ec_add(P, R, p, ac),
                         ec_add(P, (R[0], (-R[1]) % p), p, ac)):
                if cand is not None:
                    out.add(cand[0])
    return sorted(out)


# ---------------------------------------------------------------------------
# line restricted to grid: g_L(a,b)=L(v(a,b)) as quadratic in b for fixed a
# ---------------------------------------------------------------------------


def g_L_coeffs_in_b(L, a, p, ac, bc):
    l0, l1, l2 = L
    # A=c2=(a-b)^2
    Acoef = [(a * a) % p, (-2 * a) % p, 1]
    # B=c1=-2[a b^2 + (a^2+ac)b + (a*ac+2bc)]
    Bcoef = [(-2 * (a * ac + 2 * bc)) % p,
             (-2 * (a * a + ac)) % p,
             (-2 * a) % p]
    # C=c0=(ab-ac)^2 - 4bc(a+b)
    Ccoef = [(ac * ac - 4 * bc * a) % p,
             (-2 * a * ac - 4 * bc) % p,
             (a * a) % p]
    out = [0, 0, 0]
    for i in range(3):
        out[i] = (l0 * Acoef[i] + l1 * Bcoef[i] + l2 * Ccoef[i]) % p
    return ptrim(out)


def line_has_grid_point_h(L, C, R2, p, ac, bc):
    """Algebraic per-line test: gcd(prod_{a in C} g_L(a,b), R2(b)) != 1.
    Returns (found, work_dict)."""
    factors = []
    for a in C:
        gc = g_L_coeffs_in_b(L, a, p, ac, bc)
        if gc == [0]:
            return True, dict(factors=len(factors), zero_at_a=a)
        factors.append(gc)
    h = poly_mul_tree(factors, p)
    hm = pdivmod(h, R2, p)[1]
    G = pgcd(hm, R2, p)
    return len(G) > 1, dict(factors=len(factors), deg_h=len(h) - 1,
                            deg_gcd=len(G) - 1)


def line_has_grid_point_direct(L, C, p, ac, bc):
    for a in C:
        for bv in C:
            W = vvec(a, bv, p, ac, bc)
            if (L[0] * W[0] + L[1] * W[1] + L[2] * W[2]) % p == 0:
                return True, (a, bv)
    return False, None


def radical_has_grid_point(u, C, R2, p, ac, bc):
    """Exact algebraic test for anisotropic radical condition:
    v(a,b) proportional to u  <=>  phi1(v(a,b))=0 and phi2(v(a,b))=0."""
    phi1, phi2 = radical_phis(u, p)
    found1, work1 = line_has_grid_point_h(phi1, C, R2, p, ac, bc)
    if not found1:
        return False, dict(radical=True, phi1_found=False, work1=work1)
    # recover candidate b values in C where some a gives phi1=0
    factors = [g_L_coeffs_in_b(phi1, a, p, ac, bc) for a in C]
    h = poly_mul_tree(factors, p)
    G = pgcd(pdivmod(h, R2, p)[1], R2, p)
    b_cands = [bv for bv in C if poly_eval(G, bv, p) == 0]
    for bv in b_cands:
        # solve phi1(v(a,bv))=0 as quadratic in a (swap symmetry: use formula
        # g_L_coeffs_in_b with roles? compute directly)
        # Build coeffs in a: v(a,b) symmetric in (a,b), so coefficients in a
        # equal g_L_coeffs_in_b(phi1, bv) with curve a,b swapped? S3 symmetric
        # in first two arguments, so merely evaluate polynomial roots by
        # checking a in C (small) -- still O(|C|) per b candidate, and the
        # number of b candidates is tiny; keep direct filter for clarity.
        for a in C:
            W = vvec(a, bv, p, ac, bc)
            if ((phi1[0] * W[0] + phi1[1] * W[1] + phi1[2] * W[2]) % p == 0
                    and (phi2[0] * W[0] + phi2[1] * W[1] + phi2[2] * W[2]) % p == 0):
                return True, dict(radical=True, phi1_found=True, b=bv, a=a,
                                  cand_b=len(b_cands), work1=work1)
    return False, dict(radical=True, phi1_found=True, cand_b=len(b_cands),
                       work1=work1)


def poly_eval(A, x, p):
    v = 0
    for c in reversed(A):
        v = (v * x + c) % p
    return v


def reachable_x_sets(S, max_m, p, ac, bc):
    def quad_roots(c0, c1, c2):
        c0, c1, c2 = c0 % p, c1 % p, c2 % p
        if c2 == 0:
            if c1 == 0:
                return []
            return [(-c0 * pow(c1, -1, p)) % p]
        disc = (c1 * c1 - 4 * c2 * c0) % p
        r = mod_sqrt(disc, p)
        if r is None:
            return []
        inv = pow(2 * c2, -1, p)
        return sorted({((-c1 + r) * inv) % p, ((-c1 - r) * inv) % p})
    R = [set() for _ in range(max_m + 1)]
    R[1] = set(S)
    for k in range(1, max_m):
        nxt = set()
        for A in R[k]:
            for Bv in S:
                nxt.update(quad_roots(*f3_coeffs(A, Bv, p, ac, bc)))
        R[k + 1] = nxt
    return R


# ---------------------------------------------------------------------------
# main experiment
# ---------------------------------------------------------------------------


def quad_roots_fp(coeffs, p):
    c0, c1, c2 = [x % p for x in coeffs]
    if c2 == 0:
        if c1 == 0:
            return []
        return [(-c0 * pow(c1, -1, p)) % p]
    disc = (c1 * c1 - 4 * c2 * c0) % p
    r = mod_sqrt(disc, p)
    if r is None:
        return []
    inv = pow(2 * c2, -1, p)
    return sorted({((-c1 + r) * inv) % p, ((-c1 - r) * inv) % p})


def query_root_membership(C, T, p, ac, bc):
    """O(N^2) pair-root membership query, O(N) memory:
    Wset = roots of S3(c,T,W)=0 for c in C  (target-dependent 3-sum x-set);
    T reachable <=> some pair a<=b in C has a root of S3(a,b,W)=0 in Wset.
    """
    Wset = set()
    for c in C:
        for w in quad_roots_fp(f3_coeffs(c, T, p, ac, bc), p):
            Wset.add(w)
    pair_checks = 0
    root_checks = 0
    found = False
    for i, a in enumerate(C):
        for bv in C[i:]:
            pair_checks += 1
            roots = quad_roots_fp(f3_coeffs(a, bv, p, ac, bc), p)
            for w in roots:
                root_checks += 1
                if w in Wset:
                    found = True
    return found, dict(Wset=len(Wset), pairs=pair_checks, roots=root_checks)


def analyze_target(T, C, R2, p, ac, bc, R6=None):
    # wedge identity sanity on a random point
    a0, b0 = C[0], C[-1]
    for c in C[: min(3, len(C))]:
        W = vvec(a0, b0, p, ac, bc)
        u = vvec(c, T, p, ac, bc)
        assert wedge_q(W, u, p) == s4_val(a0, b0, c, T, p, ac, bc)
    total_lines = 0
    double_or_single = 0
    radical_us = []
    all_lines = []
    for c in C:
        u = vvec(c, T, p, ac, bc)
        lines, radical = line_forms_for_u(u, p)
        if radical:
            radical_us.append(u)
        for L in lines:
            # sanity line zero set vs q_u on random points
            all_lines.append((L, c, u))
            total_lines += 1
        if len(lines) == 1:
            double_or_single += 1
    # direct incidence count & algebraic per-line tests
    zero_grid = 0
    for a in C:
        for bv in C:
            W = vvec(a, bv, p, ac, bc)
            if any((L[0] * W[0] + L[1] * W[1] + L[2] * W[2]) % p == 0
                   for L, _, _ in all_lines):
                zero_grid += 1
    if radical_us:
        for a in C:
            for bv in C:
                W = vvec(a, bv, p, ac, bc)
                if any(W[0] * u[1] % p == W[1] * u[0] % p
                       and W[0] * u[2] % p == W[2] * u[0] % p
                       and W[1] * u[2] % p == W[2] * u[1] % p
                       for u in radical_us):
                    zero_grid += 1
    # algebraic per-line tests (L1)
    t0 = time.perf_counter()
    line_found = False
    line_work_total = 0
    for L, _, _ in all_lines:
        found, work = line_has_grid_point_h(L, C, R2, p, ac, bc)
        line_work_total += work.get("factors", 0)
        if found:
            line_found = True
            # count all for exactness? continue to compare per-line with direct
        # verify each line's algebraic answer equals direct
        direct, _ = line_has_grid_point_direct(L, C, p, ac, bc)
        assert direct == found, "line algebraic/direct mismatch"
    t_lines = time.perf_counter() - t0
    # radical tests (L2)
    t0 = time.perf_counter()
    rad_found = False
    for u in radical_us:
        f, work = radical_has_grid_point(u, C, R2, p, ac, bc)
        if f:
            rad_found = True
    t_rad = time.perf_counter() - t0
    # L3: pair-root membership query (O(N^2) field ops + sqrt, O(N) memory)
    t0 = time.perf_counter()
    rm_found, rm_work = query_root_membership(C, T, p, ac, bc)
    t_rm = time.perf_counter() - t0
    # truth from brute direct incidence if R6 absent (zero_grid>0)
    truth = (T in R6) if R6 is not None else (zero_grid > 0)
    pred_direct = zero_grid > 0
    pred_alg = line_found or rad_found
    ok = (pred_direct == truth) and (pred_alg == truth) and (rm_found == truth)
    return dict(T=T, N=len(C), n_lines=total_lines, n_rad=len(radical_us),
                n_double_single=double_or_single, zero_grid=zero_grid,
                truth=truth, pred_alg=pred_alg, ok=ok,
                t_lines=t_lines, t_rad=t_rad, line_factors=line_work_total,
                rm_found=rm_found, rm_work=rm_work, t_rm=t_rm)


def run_fixture(fx, B, rng):
    p, ac, bc, n, G, Q = fx["p"], fx["a"], fx["b"], fx["n"], fx["G"], fx["Q"]
    S = pick_S(n, G, p, ac, B, rng)
    R2 = build_R2(S, p, ac, bc)
    C = pair_sum_roots(S, p, ac, bc)
    R6 = reachable_x_sets(S, 6, p, ac, bc)[6] if p <= 211 else None
    # pick reachable target and nonreachable (if available)
    if R6 is not None:
        reach = sorted(R6)
        nonreach = [t for t in range(p) if t not in R6 and point_from_x(t, p, ac, bc)]
        T_reach = rng.choice(reach)
        targets = [("reachable", T_reach)]
        if nonreach:
            targets.append(("nonreach", rng.choice(nonreach)))
    else:
        # construct reachable 6-sum target; random group target
        pts = [point_from_x(x, p, ac, bc) for x in S]
        while True:
            R = None
            for _ in range(6):
                P = rng.choice(pts)
                if rng.random() < 0.5:
                    P = (P[0], (-P[1]) % p)
                R = ec_add(R, P, p, ac)
            if R is not None:
                T_reach = R[0]
                break
        targets = [("reachable", T_reach)]
        while True:
            R = ec_mul(rng.randrange(1, n), Q, p, ac)
            if R is not None and R[0] not in C and R[0] != T_reach:
                targets.append(("random", R[0]))
                break
    print(f"--- {fx['name']} B={B} S={S} |C|={len(C)} degR2={len(R2)-1} ---")
    for label, T in targets:
        res = analyze_target(T, C, R2, p, ac, bc, R6)
        print(f"  {label:9s} T={T:4d}: lines={res['n_lines']:3d} rad={res['n_rad']:2d} "
              f"zero_grid={res['zero_grid']:3d} truth={res['truth']} alg={res['pred_alg']} "
              f"rm={res['rm_found']} ok={res['ok']} factors={res['line_factors']:4d} "
              f"pairs={res['rm_work']['pairs']:3d} roots={res['rm_work']['roots']:3d} "
              f"t_lines={res['t_lines']:.4f}s t_rm={res['t_rm']:.4f}s")
        assert res["ok"], "verification failed"
    print()


def main():
    rng = random.Random(20261215)
    print("Wedge line-incidence algorithm for m=6 pair-sum algebra (toys)")
    print("q_u(W)=Q(W wedge u) splits into <=2 F_p lines or anisotropic radical;")
    print("per-line exact test: gcd(prod_{a in C} g_L(a,b) mod R2, R2) != 1.")
    print()
    for fx in FIXTURES:
        for B in ([2, 3, 4] if fx["name"] == "T101" else [2, 3]):
            run_fixture(fx, B, rng)
    print("All algebraic line/radical tests matched brute reachability/direct incidence.")
    print()
    print("Cost model summary (N=|C|~B^2):")
    print("- L1 per regular line: |C| quadratic-in-b factors -> product tree")
    print("  degree <=2N + gcd with R2: O(M(N) log N)=O(N log^2 N) fast, O(N^2) naive.")
    print("- <=2N lines (plus <=N radical lines, same per-line cost):")
    print("  per target O(N^2 log^2 N) fast / O(N^3) naive, memory O(N).")
    print("- Direct L0 line-point incidence: Theta(N^3) point checks; dense grid")
    print("  product/gcd methods: O(N^3) naive or tilde O(N^2) with FFT, memory N^2.")
    print("- L3 pair-root membership: for each unordered pair a,b in C solve")
    print("  quadratic S3(a,b,W)=0 (roots are 4-sum x-coords) and hash-check")
    print("  against Wset={roots of S3(c,T,W)=0, c in C} (size <=2N):")
    print("  O(N^2) pair checks (each O(log p) for sqrt) per target, O(N) memory.")
    print("  This is the simplest exact structured query; exponent still N^2=B^4.")
    print("- Generic 3+3 MITM: table B^3, per target B^3=N^{3/2}; B targets total")
    print("  B^4=n^{2/3}. Line method target n^{1/3}? For B targets: B*N^2=B^5=n^{5/6};")
    print("  optimize beta: sparse attempts n^(1-5beta)*query n^(4beta)=n^(1-beta),")
    print("  beta<=1/6 -> n^{5/6} total (worse than generic n^{2/3}); memory O(B^2).")
    print("- No sub-N^2 mechanism found; line factorization gives O(N) memory and")
    print("  per-line O(N log^2 N), but same tilde-O(N^2) per-target exponent.")


if __name__ == "__main__":
    main()
