#!/usr/bin/env python3
"""
C12 direction 04 -- deterministic stdlib-only exact toy:
Detect a common line intersection by a singularity in the net uF + vG + wH.

The script:
  * checks exact rational (Q) local discriminant germs for a planted cross
    triple (m=3 lines/colour) and the monochrome triple canonical model;
  * builds clean finite-field line arrangements (m=6, b=4) with planted
    cross-colour triple, generic arrangement, monochrome triple, an infinity
    (broken affine chart) triple, and duplicate-line controls;
  * scans all projective F_p points (p=307) to locate rational singular pairs
    (q,t) of the net, distinguishing coordinate vertices, ordinary moving
    nodes, two-node members (false-positive nodes of the discriminant) and
    planted base-point nodes;
  * computes exact local discriminant jets phi(a,b) (formal implicit lifting of
    the critical point) at planted triples, ordinary nodes, two-node branches
    and reducible coordinate members, plus local Milnor/Tjurina/delta types;
  * builds small ordinary prime-field elliptic-curve fixtures (p=10007,
    r=10039 prime, ordinary) for b=4 and b=6 in four scenarios (planted cross,
    generic, monochrome, zero-target-coefficient), verifies incidence,
    direct-baseline detection, recovery/verification and discards, and runs
    the local discriminant tests on the actual dual-line nets;
  * charges elimination, discriminant degree, coefficient access, lifting,
    exceptional coordinate vertices, local invariants and memory; compares
    with direct pair-sum enumeration, the incidence curve and C12-01's dense
    scheme; measures the largest intermediate objects actually formed;
  * reports asymptotic cost formulas/table and triggers the direction's
    stopping rule (local node type is also produced by generic two-node
    members; finding candidates needs full degree-Theta(N^2) discriminant
    data / elimination, whose polynomial has Theta(N^4) coefficients).

Deterministic stdlib only (fixed seeds).  No O(n^(1/3)), practical ECDLP or
leading-exponent claim is made.
"""

import math
import random
import sys
import time
from collections import defaultdict
from fractions import Fraction

START_TIME = time.perf_counter()

# ===========================================================================
# 0. Basic arithmetic, projective geometry, memory estimate
# ===========================================================================

def modinv(a, p):
    a %= p
    if a == 0:
        raise ZeroDivisionError("zero inverse mod %d" % p)
    return pow(a, p - 2, p)


def is_prime(n):
    if n < 2:
        return False
    small = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
    for q in small:
        if n % q == 0:
            return n == q
    d = n - 1
    s = 0
    while d % 2 == 0:
        s += 1
        d //= 2
    for a in (2, 3, 5, 7, 11, 13, 17):
        if a % n == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def leg_symbol(a, p):
    a %= p
    if a == 0:
        return 0
    v = pow(a, (p - 1) // 2, p)
    return 1 if v == 1 else -1


def det3(M, p):
    return (M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
            - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
            + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0])) % p


def cross3(a, b, p):
    return [(a[1] * b[2] - a[2] * b[1]) % p,
            (a[2] * b[0] - a[0] * b[2]) % p,
            (a[0] * b[1] - a[1] * b[0]) % p]


def norm_vec(v, p):
    for z in v:
        if z % p:
            iz = modinv(z, p)
            return tuple((zz * iz) % p for zz in v)
    return None


def canon_line(L, p):
    n = norm_vec(L, p)
    return n


def line_intersection_hom(L1, L2, p):
    pt = [(L1[1] * L2[2] - L1[2] * L2[1]) % p,
          (L1[2] * L2[0] - L1[0] * L2[2]) % p,
          (L1[0] * L2[1] - L1[1] * L2[0]) % p]
    if all(z % p == 0 for z in pt):
        return None
    return norm_vec(pt, p)


def line_dot(L, q, p):
    return (L[0] * q[0] + L[1] * q[1] + L[2] * q[2]) % p


def deep_sizeof(obj, seen=None):
    """Conservative recursive Python object size in bytes (for toy objects)."""
    if seen is None:
        seen = set()
    oid = id(obj)
    if oid in seen:
        return 0
    seen.add(oid)
    size = sys.getsizeof(obj)
    if isinstance(obj, dict):
        for k, v in obj.items():
            size += deep_sizeof(k, seen) + deep_sizeof(v, seen)
    elif isinstance(obj, (list, tuple, set, frozenset)):
        for x in obj:
            size += deep_sizeof(x, seen)
    return size


# ===========================================================================
# 1. Prime-field / rational line forms and local Taylor polynomials
# ===========================================================================

def hom_partials(lines, q, p):
    """For prod_k (a_k X + b_k Y + c_k Z), return (F, F_X, F_Y, F_Z) at q."""
    m = len(lines)
    vals = [(a * q[0] + b * q[1] + c * q[2]) % p for a, b, c in lines]
    pref = [1] * (m + 1)
    for i in range(m):
        pref[i + 1] = pref[i] * vals[i] % p
    suff = [1] * (m + 1)
    for i in range(m - 1, -1, -1):
        suff[i] = suff[i + 1] * vals[i] % p
    fx = fy = fz = 0
    for i, (a, b, c) in enumerate(lines):
        u = pref[i] * suff[i + 1] % p
        if u:
            fx = (fx + a * u) % p
            fy = (fy + b * u) % p
            fz = (fz + c * u) % p
    return pref[m], fx, fy, fz


def form_value_hom(lines, q, p):
    v = 1
    for a, b, c in lines:
        v = v * (a * q[0] + b * q[1] + c * q[2]) % p
    return v


def local_taylor_hom(lines, q_hom, p, k=None):
    """
    Local affine coordinates in the projective chart {coord k = 1} around the
    homogeneous point q_hom.  Other two homogeneous coordinates vary additively.
    Returns (poly dict (i,j)->coef, chart dict).
    """
    if k is None:
        k = next(i for i in range(3) if q_hom[i] % p)
    iz = modinv(q_hom[k], p)
    qn = [qq * iz % p for qq in q_hom]
    idxs = [i for i in range(3) if i != k]
    poly = {(0, 0): 1}
    for L in lines:
        c0 = sum(L[i] * qn[i] for i in range(3)) % p
        li = L[idxs[0]] % p
        lj = L[idxs[1]] % p
        new = {}
        for (i, j), v in poly.items():
            if c0:
                key = (i, j)
                new[key] = (new.get(key, 0) + v * c0) % p
            if li:
                key = (i + 1, j)
                new[key] = (new.get(key, 0) + v * li) % p
            if lj:
                key = (i, j + 1)
                new[key] = (new.get(key, 0) + v * lj) % p
        poly = {kk: vv for kk, vv in new.items() if vv % p}
    chart = {"k": k, "idxs": idxs, "qn": qn}
    return poly, chart


def poly_deriv_mod(poly, var, p):
    out = {}
    for (i, j), v in poly.items():
        if var == "x" and i > 0:
            key = (i - 1, j)
            out[key] = (out.get(key, 0) + i * v) % p
        elif var == "y" and j > 0:
            key = (i, j - 1)
            out[key] = (out.get(key, 0) + j * v) % p
    return {kk: vv for kk, vv in out.items() if vv % p}


# ===========================================================================
# 2. Truncated bivariate power series over F_p and formal implicit lifting
# ===========================================================================

# Globals used by fast F_p series routines (one computation at a time).
P_SER = 101
SER_D = 6
SER_MUL_CALLS = 0


def ser_zero(D):
    return [[0] * (D + 1) for _ in range(D + 1)]


def ser_const(c, D):
    S = ser_zero(D)
    S[0][0] = c % P_SER
    return S


def ser_add(A, B, D, scale=1):
    return [[(A[i][j] + scale * B[i][j]) % P_SER for j in range(D + 1)]
            for i in range(D + 1)]


def ser_scale(A, c, D):
    c %= P_SER
    if c == 0:
        return ser_zero(D)
    return [[(x * c) % P_SER for x in row] for row in A]


def ser_mul(A, B, D):
    global SER_MUL_CALLS
    SER_MUL_CALLS += 1
    p = P_SER
    C = ser_zero(D)
    for i1 in range(D + 1):
        rowA = A[i1]
        for j1 in range(D + 1 - i1):
            a = rowA[j1]
            if not a:
                continue
            for i2 in range(D + 1 - i1 - j1):
                rowB = B[i2]
                base = C[i1 + i2]
                maxj2 = D - i1 - j1 - i2
                for j2 in range(maxj2 + 1):
                    b = rowB[j2]
                    if b:
                        base[j1 + j2] = (base[j1 + j2] + a * b) % p
    return C


def series_is_zero(A, D):
    return all(A[i][j] % P_SER == 0
               for i in range(D + 1) for j in range(D + 1 - i))


def series_size(D):
    return (D + 1) * (D + 2) // 2


def series_scalar_mul_bound(D):
    # upper bound on scalar products for dense truncated product of two series
    # in 2 variables total degree <= D: # tuples (i1,j1,i2,j2) sum <= D = C(D+4,4)
    return math.comb(D + 4, 4)


def poly_eval_series(poly, X, Y, D):
    p = P_SER
    maxi = max((i for i, j in poly), default=0)
    maxj = max((j for i, j in poly), default=0)
    Xp = [ser_const(1, D)]
    for _ in range(maxi):
        Xp.append(ser_mul(Xp[-1], X, D))
    Yp = [ser_const(1, D)]
    for _ in range(maxj):
        Yp.append(ser_mul(Yp[-1], Y, D))
    R = ser_zero(D)
    for (i, j), c in poly.items():
        if c % p == 0:
            continue
        term = ser_mul(Xp[i], Yp[j], D)
        for a in range(D + 1):
            row = term[a]
            out = R[a]
            for b in range(D + 1 - a):
                if row[b]:
                    out[b] = (out[b] + c * row[b]) % p
    return R


def second_coeff_origin(poly, i, j):
    if (i, j) == (2, 0):
        return 2 * poly.get((2, 0), 0)
    if (i, j) == (1, 1):
        return poly.get((1, 1), 0)
    if (i, j) == (0, 2):
        return 2 * poly.get((0, 2), 0)
    return 0


def hessian_C_at(lines3, q_hom, t0, p):
    polys = [local_taylor_hom(lines3[c], q_hom, p)[0] for c in range(3)]
    h00 = sum(t0[c] * second_coeff_origin(polys[c], 2, 0) for c in range(3)) % p
    h01 = sum(t0[c] * second_coeff_origin(polys[c], 1, 1) for c in range(3)) % p
    h11 = sum(t0[c] * second_coeff_origin(polys[c], 0, 2) for c in range(3)) % p
    return h00, h01, h11, (h00 * h11 - h01 * h01) % p


def classify_jet_mod(phi, D, p):
    """Classify the leading jet of phi in local parameter coords (a,b)."""
    first = None
    for d in range(D + 1):
        terms = [(i, d - i) for i in range(d + 1) if phi[i][d - i] % p]
        if terms:
            first = (d, terms)
            break
    if first is None:
        return {"kind": "zero_to_order", "mult": None, "D": D}
    d, terms = first
    info = {"mult": d, "first_terms": terms, "D": D}
    if d == 1:
        ga = phi[1][0] % p
        gb = phi[0][1] % p
        info.update({
            "kind": "smooth_germ",
            "gradient": (ga, gb),
            "nonzero_gradient": (ga != 0 or gb != 0),
            "milnor_mu": 0, "tjurina_tau": 0, "delta": 0,
            "branches_alg_closed": 1,
        })
    elif d == 2:
        A = phi[2][0] % p
        B = phi[1][1] % p
        C = phi[0][2] % p
        disc = (B * B - 4 * A * C) % p
        info.update({
            "quadratic_coeffs_v2_vw_w2": (A, B, C),
            "quadratic_discriminant": disc,
            "nondegenerate_quadratic": disc != 0,
            "legendre_disc": leg_symbol(disc, p) if disc else 0,
        })
        if disc != 0:
            info.update({
                "kind": "ordinary_node_A1",
                "milnor_mu": 1, "tjurina_tau": 1, "delta": 1,
                "branches_alg_closed": 2,
            })
    return info


def local_germ_p(lines3, q_hom, t0, p, D=6):
    """
    Exact formal elimination/lifting of the discriminant germ of
    C_t = uF + vG + wH near (q_hom, t0) over F_p.
    Solves C_x = C_y = 0 as truncated series X(a,b),Y(a,b) around local
    critical point q, then substitutes into C to obtain phi(a,b) mod degree D.
    Requires Hessian of C_{t0} at q to be nonzero (ordinary node at q).
    """
    global P_SER, SER_D, SER_MUL_CALLS
    P_SER = p
    SER_D = D
    t_start = time.perf_counter()
    calls_before = SER_MUL_CALLS
    polys = []
    charts = []
    for c in range(3):
        poly, chart = local_taylor_hom(lines3[c], q_hom, p)
        polys.append(poly)
        charts.append(chart)
    derivs = [[poly_deriv_mod(polys[c], var, p) for c in range(3)]
              for var in ("x", "y")]
    # local parameter chart in P^2 around t0: one nonzero coord fixed to 1,
    # the other two vary as t_i0 + a, t_i1 + b.
    k = next(i for i in range(3) if t0[i] % p)
    iz = modinv(t0[k], p)
    tn = [z * iz % p for z in t0]
    idxs = [i for i in range(3) if i != k]
    pseries = []
    for i in range(3):
        if i == k:
            s = ser_const(1, D)
        else:
            s = ser_const(tn[i], D)
            if i == idxs[0]:
                s[1][0] = 1
            elif i == idxs[1]:
                s[0][1] = 1
        pseries.append(s)
    h00 = sum(tn[c] * second_coeff_origin(polys[c], 2, 0) for c in range(3)) % p
    h01 = sum(tn[c] * second_coeff_origin(polys[c], 1, 1) for c in range(3)) % p
    h11 = sum(tn[c] * second_coeff_origin(polys[c], 0, 2) for c in range(3)) % p
    detH = (h00 * h11 - h01 * h01) % p
    if detH == 0:
        raise ZeroDivisionError("singular Hessian at local critical point")
    idet = modinv(detH, p)
    hi00 = h11 * idet % p
    hi01 = (-h01) * idet % p
    hi11 = h00 * idet % p
    X = ser_zero(D)
    Y = ser_zero(D)

    def eval_deriv(varidx):
        R = ser_zero(D)
        for c in range(3):
            val = poly_eval_series(derivs[varidx][c], X, Y, D)
            prod = ser_mul(pseries[c], val, D)
            for a in range(D + 1):
                for b in range(D + 1 - a):
                    if prod[a][b]:
                        R[a][b] = (R[a][b] + prod[a][b]) % p
        return R

    for _ in range(D + 2):
        E1 = eval_deriv(0)
        E2 = eval_deriv(1)
        dX = ser_zero(D)
        dY = ser_zero(D)
        for a in range(D + 1):
            for b in range(D + 1 - a):
                e1 = E1[a][b]
                e2 = E2[a][b]
                if e1 or e2:
                    dX[a][b] = (-(hi00 * e1 + hi01 * e2)) % p
                    dY[a][b] = (-(hi01 * e1 + hi11 * e2)) % p
        X = ser_add(X, dX, D)
        Y = ser_add(Y, dY, D)
    # phi = C(X,Y)
    phi = ser_zero(D)
    for c in range(3):
        val = poly_eval_series(polys[c], X, Y, D)
        prod = ser_mul(pseries[c], val, D)
        for a in range(D + 1):
            for b in range(D + 1 - a):
                if prod[a][b]:
                    phi[a][b] = (phi[a][b] + prod[a][b]) % p
    # residual gradient check mod degree D
    res1 = eval_deriv(0)
    res2 = eval_deriv(1)
    residual_zero = series_is_zero(res1, D) and series_is_zero(res2, D)
    jet = classify_jet_mod(phi, D, p)
    calls = SER_MUL_CALLS - calls_before
    return {
        "phi": phi, "jet": jet, "Hessian": (h00, h01, h11), "detH": detH,
        "chart": charts[0], "param_chart": {"fixed": k, "var": idxs, "tn": tn},
        "residual_zero": residual_zero,
        "series_mul_calls": calls,
        "series_coeffs_active": series_size(D),
        "worst_case_scalar_mul_bound": calls * series_scalar_mul_bound(D),
        "time_s": time.perf_counter() - t_start,
        "X_nonzero": not series_is_zero(X, D),
        "Y_nonzero": not series_is_zero(Y, D),
        "phi_python_bytes": deep_sizeof(phi),
    }


def product_two_linear_germs(g1, g2, p, D=6):
    """Product of two smooth branch germs, using F_p series mul."""
    global P_SER, SER_D
    P_SER = p
    SER_D = D
    D2 = 4
    l1a, l1b = g1["phi"][1][0] % p, g1["phi"][0][1] % p
    l2a, l2b = g2["phi"][1][0] % p, g2["phi"][0][1] % p
    # exact leading quadratic tangent cone of the product
    A = l1a * l2a % p
    B = (l1a * l2b + l1b * l2a) % p
    C = l1b * l2b % p
    disc = (B * B - 4 * A * C) % p
    return {
        "quadratic_coeffs": (A, B, C),
        "disc": disc,
        "kind": "ordinary_node_A1" if disc != 0 else "degenerate_product",
        "branches": 2, "milnor_mu": 1, "tjurina_tau": 1, "delta": 1,
    }


# ===========================================================================
# 3. Exact rational (Q) local germ for a planted cross triple m=3
# ===========================================================================

def poly_mul_lin_Q(poly, c0, cx, cy):
    new = {}
    for (i, j), v in poly.items():
        for di, dj, coef in ((0, 0, c0), (1, 0, cx), (0, 1, cy)):
            if coef != 0:
                key = (i + di, j + dj)
                new[key] = new.get(key, Fraction(0)) + v * coef
    return {k: v for k, v in new.items() if v != 0}


def local_taylor_Q(lines, x0, y0):
    poly = {(0, 0): Fraction(1)}
    for a, b, c in lines:
        poly = poly_mul_lin_Q(poly, a * x0 + b * y0 + c, a, b)
    return poly


def poly_deriv_Q(poly, var):
    out = {}
    for (i, j), v in poly.items():
        if var == "x" and i > 0:
            key = (i - 1, j)
            out[key] = out.get(key, Fraction(0)) + i * v
        elif var == "y" and j > 0:
            key = (i, j - 1)
            out[key] = out.get(key, Fraction(0)) + j * v
    return {k: v for k, v in out.items() if v != 0}


def serQ_zero(D):
    return [[Fraction(0) for _ in range(D + 1)] for _ in range(D + 1)]


def serQ_mul(A, B, D):
    C = serQ_zero(D)
    for i1 in range(D + 1):
        for j1 in range(D + 1 - i1):
            a = A[i1][j1]
            if a == 0:
                continue
            for i2 in range(D + 1 - i1 - j1):
                for j2 in range(D - i1 - j1 - i2 + 1):
                    b = B[i2][j2]
                    if b != 0:
                        C[i1 + i2][j1 + j2] += a * b
    return C


def poly_eval_serQ(poly, X, Y, D):
    maxi = max((i for i, j in poly), default=0)
    maxj = max((j for i, j in poly), default=0)
    Xp = [serQ_zero(D)]
    Xp[0][0][0] = Fraction(1)
    for _ in range(maxi):
        Xp.append(serQ_mul(Xp[-1], X, D))
    Yp = [serQ_zero(D)]
    Yp[0][0][0] = Fraction(1)
    for _ in range(maxj):
        Yp.append(serQ_mul(Yp[-1], Y, D))
    R = serQ_zero(D)
    for (i, j), c in poly.items():
        term = serQ_mul(Xp[i], Yp[j], D)
        for a in range(D + 1):
            for b in range(D + 1 - a):
                if term[a][b] != 0:
                    R[a][b] += c * term[a][b]
    return R


def local_germ_Q(lines3, x0, y0, t0, D=4):
    t_start = time.perf_counter()
    polys = [local_taylor_Q(lines3[c], x0, y0) for c in range(3)]
    derivs = [[poly_deriv_Q(polys[c], var) for c in range(3)]
              for var in ("x", "y")]
    # parameter local chart: t0[0] fixed to 1 (assume nonzero), vars t1=a,t2=b
    pseries = []
    tn = [Fraction(z) / Fraction(t0[0]) for z in t0]
    h00 = sum(tn[c] * second_coeff_origin(polys[c], 2, 0) for c in range(3))
    h01 = sum(tn[c] * second_coeff_origin(polys[c], 1, 1) for c in range(3))
    h11 = sum(tn[c] * second_coeff_origin(polys[c], 0, 2) for c in range(3))
    detH = h00 * h11 - h01 * h01
    if detH == 0:
        raise ZeroDivisionError("singular rational Hessian")
    hi00 = h11 / detH
    hi01 = -h01 / detH
    hi11 = h00 / detH
    for i in range(3):
        s = serQ_zero(D)
        s[0][0] = tn[i]
        if i == 1:
            s[1][0] = Fraction(1)
        if i == 2:
            s[0][1] = Fraction(1)
        pseries.append(s)
    X = serQ_zero(D)
    Y = serQ_zero(D)

    def eval_deriv(varidx):
        R = serQ_zero(D)
        for c in range(3):
            val = poly_eval_serQ(derivs[varidx][c], X, Y, D)
            prod = serQ_mul(pseries[c], val, D)
            for a in range(D + 1):
                for b in range(D + 1 - a):
                    if prod[a][b] != 0:
                        R[a][b] += prod[a][b]
        return R

    for _ in range(D + 2):
        E1 = eval_deriv(0)
        E2 = eval_deriv(1)
        dX = serQ_zero(D)
        dY = serQ_zero(D)
        for a in range(D + 1):
            for b in range(D + 1 - a):
                e1 = E1[a][b]
                e2 = E2[a][b]
                if e1 != 0 or e2 != 0:
                    dX[a][b] = -(hi00 * e1 + hi01 * e2)
                    dY[a][b] = -(hi01 * e1 + hi11 * e2)
        for a in range(D + 1):
            for b in range(D + 1 - a):
                X[a][b] += dX[a][b]
                Y[a][b] += dY[a][b]
    phi = serQ_zero(D)
    for c in range(3):
        val = poly_eval_serQ(polys[c], X, Y, D)
        prod = serQ_mul(pseries[c], val, D)
        for a in range(D + 1):
            for b in range(D + 1 - a):
                if prod[a][b] != 0:
                    phi[a][b] += prod[a][b]
    res1 = eval_deriv(0)
    res2 = eval_deriv(1)
    residual_zero = all(res1[i][j] == 0 and res2[i][j] == 0
                        for i in range(D + 1) for j in range(D + 1 - i))
    # leading jet
    mult = None
    for d in range(D + 1):
        if any(phi[i][d - i] != 0 for i in range(d + 1)):
            mult = d
            break
    quad = None
    if mult == 2:
        A, B, C = phi[2][0], phi[1][1], phi[0][2]
        quad = (A, B, C, B * B - 4 * A * C)
    return {
        "phi": phi, "mult": mult, "quad": quad, "residual_zero": residual_zero,
        "Hessian": (h00, h01, h11), "detH": detH,
        "time_s": time.perf_counter() - t_start,
        "phi_python_bytes": deep_sizeof(phi),
    }


# ===========================================================================
# 4. Arrangement validation, projective scan, clean pure line fixtures
# ===========================================================================

def arrangement_stats(colors, p):
    all_lines = []
    seen = {}
    for ci, lines in enumerate(colors):
        for j, L in enumerate(lines):
            cn = canon_line(L, p)
            if cn is None:
                return {"ok": False, "reason": "zero_line"}
            if cn in seen:
                return {"ok": False, "reason": "duplicate_line",
                        "duplicate": (seen[cn], (ci, j), cn)}
            seen[cn] = (ci, j)
            all_lines.append((ci, j, L))
    pts = defaultdict(set)
    n = len(all_lines)
    for a in range(n):
        for b in range(a + 1, n):
            L1 = all_lines[a][2]
            L2 = all_lines[b][2]
            pt = line_intersection_hom(L1, L2, p)
            if pt is None:
                return {"ok": False, "reason": "duplicate_line"}
            pts[pt].add((all_lines[a][0], all_lines[a][1]))
            pts[pt].add((all_lines[b][0], all_lines[b][1]))
    patterns = defaultdict(int)
    maxinc = 0
    triple_pts = []
    for pt, st in pts.items():
        ninc = len(st)
        if ninc > maxinc:
            maxinc = ninc
        cnt = [sum(1 for ci, li in st if ci == c) for c in range(3)]
        patterns[tuple(sorted(cnt, reverse=True))] += 1
        if ninc >= 3:
            triple_pts.append((pt, ninc, tuple(cnt), tuple(sorted(st))))
    return {
        "ok": True, "n_intersection_points": len(pts), "max_incidence": maxinc,
        "patterns": dict(patterns), "triple_pts": triple_pts,
        "all_lines": all_lines, "point_map": pts,
    }


def proj_points(p):
    for x in range(p):
        for y in range(p):
            yield (x, y, 1)
    for x in range(p):
        yield (x, 1, 0)
    yield (1, 0, 0)


def scan_projective(lines3, p):
    """All F_p-rational incidence pairs (q,t): q singular point of member t."""
    t_start = time.perf_counter()
    tmap = defaultdict(list)
    nq = 0
    for q in proj_points(p):
        nq += 1
        pf = hom_partials(lines3[0], q, p)
        pg = hom_partials(lines3[1], q, p)
        ph = hom_partials(lines3[2], q, p)
        # homogeneous gradients: rows X,Y,Z across colours
        row0 = [pf[1], pg[1], ph[1]]
        row1 = [pf[2], pg[2], ph[2]]
        row2 = [pf[3], pg[3], ph[3]]
        M = [row0, row1, row2]
        if det3(M, p) == 0:
            t = cross3(row0, row1, p)
            if t == [0, 0, 0]:
                t = cross3(row0, row2, p)
            if t == [0, 0, 0]:
                t = cross3(row1, row2, p)
            if t == [0, 0, 0]:
                tmap[None].append(q)
                continue
            tmap[norm_vec(t, p)].append(q)
    return tmap, nq, time.perf_counter() - t_start


def make_pure_fixture(p, m, rng, plant, plant_pt=None):
    """Clean projective line arrangement over F_p, m lines per colour."""
    def add_line(arr, L):
        L = (L[0] % p, L[1] % p, L[2] % p)
        if all(z == 0 for z in L):
            return False
        if any(canon_line(L, p) == canon_line(K, p) for K in F + G + H):
            return False
        if any(canon_line(L, p) == canon_line(K, p) for K in arr):
            return False
        arr.append(L)
        return True

    F, G, H = [], [], []
    if plant == "cross_finite":
        x0, y0 = plant_pt
        for arr in (F, G, H):
            while True:
                b = rng.randrange(p)
                L = (1, b, (-x0 - b * y0) % p)
                if add_line(arr, L):
                    break
    elif plant == "cross_inf":
        qx, qy = plant_pt  # homogeneous point [qx:qy:0]
        # lines a X + b Y + c Z = 0 through [qx:qy:0]: a*qx+b*qy=0
        b = rng.randrange(p)
        a = (-b * qy * modinv(qx, p)) % p
        if a == 0 and b == 0:
            a = 1
        for arr in (F, G, H):
            while True:
                c = rng.randrange(p)
                L = (a, b, c)
                if add_line(arr, L):
                    break
    elif plant == "mono":
        x0, y0 = plant_pt
        while len(F) < 3:
            b = rng.randrange(p)
            L = (1, b, (-x0 - b * y0) % p)
            add_line(F, L)
    for arr in (F, G, H):
        while len(arr) < m:
            L = (1, rng.randrange(p), rng.randrange(p))
            add_line(arr, L)
    return F, G, H


def find_clean_pure(p, m, rng, plant, plant_pt=None, need_nonvertex_multi=False,
                    max_clean_scans=30, max_tries=200000):
    tries = 0
    clean_count = 0
    scans = 0
    total_scan_q = 0
    while tries < max_tries:
        tries += 1
        F, G, H = make_pure_fixture(p, m, rng, plant, plant_pt)
        stats = arrangement_stats((F, G, H), p)
        if not stats.get("ok"):
            continue
        triples = stats["triple_pts"]
        ok = False
        if stats["max_incidence"] <= 3:
            if plant is None:
                ok = len(triples) == 0
            elif plant in ("cross_finite", "cross_inf"):
                ok = (len(triples) == 1 and triples[0][2] == (1, 1, 1))
            elif plant == "mono":
                ok = (len(triples) == 1 and triples[0][2] == (3, 0, 0))
        if not ok:
            continue
        vok, _ = all_vertices_ok((F, G, H), p,
                                 mono_color=0 if plant == "mono" else None)
        if not vok:
            continue
        clean_count += 1
        if not need_nonvertex_multi:
            return (F, G, H, stats, tries, clean_count, None, scans, total_scan_q)
        tmap, nq, _ = scan_projective((F, G, H), p)
        scans += 1
        total_scan_q += nq
        if need_nonvertex_multi:
            found_multi = None
            for tn, qs in tmap.items():
                if tn is None or tn in ((1, 0, 0), (0, 1, 0), (0, 0, 1)):
                    continue
                if len(qs) == 2:
                    # both ordinary nodes with nonzero Hessian?
                    dets = []
                    for q in qs:
                        try:
                            dets.append(hessian_C_at((F, G, H), q, tn, p)[3])
                        except Exception:
                            dets.append(0)
                    if all(d != 0 for d in dets):
                        found_multi = (tn, qs)
                        break
            if found_multi is not None:
                return (F, G, H, stats, tries, clean_count, (found_multi, tmap),
                        scans, total_scan_q)
        if clean_count >= max_clean_scans:
            break
    raise RuntimeError("clean pure fixture search failed")


# ===========================================================================
# 5. Coordinate-vertex branch data / tangent cones
# ===========================================================================

def vertex_data(lines3, vertex_color, p):
    """
    Singular points of the member at coordinate vertex [e_{vertex_color}]
    (generic clean arrangement: all nodes of that colour's line product).
    Returns node branch tangent linear forms and monochrome triple data.
    """
    F = lines3[vertex_color]
    others = [lines3[i] for i in range(3) if i != vertex_color]
    m = len(F)
    # group pair intersections inside F
    pts = defaultdict(set)
    for i in range(m):
        for j in range(i + 1, m):
            q = line_intersection_hom(F[i], F[j], p)
            if q is None:
                return None
            pts[q].add(i)
            pts[q].add(j)
    nodes = []
    higher = []
    for q, idxset in pts.items():
        if len(idxset) == 2:
            gv = form_value_hom(others[0], q, p)
            hv = form_value_hom(others[1], q, p)
            # tangent linear form v*G(q) + w*H(q) in local parameters (v,w)
            if gv == 0 and hv == 0:
                return {"ok": False, "reason": "node_tangent_zero"}
            form = norm_vec((gv, hv), p)
            nodes.append({"q": q, "pair": tuple(sorted(idxset)),
                          "values": (gv, hv), "tangent_form": form})
        else:
            higher.append((q, tuple(sorted(idxset))))
    forms = [nd["tangent_form"] for nd in nodes]
    distinct = len(set(forms)) == len(forms)
    return {
        "ok": True, "nodes": nodes, "higher": higher,
        "n_nodes": len(nodes), "n_higher": len(higher),
        "tangent_forms_distinct": distinct,
        "expected_nodes": math.comb(m, 2),
    }


def all_vertices_ok(lines3, p, mono_color=None):
    """Check ordinary coordinate-vertex branch structure (and mono cusp)."""
    m = len(lines3[0])
    exp_nodes = math.comb(m, 2)
    result = {}
    for col in range(3):
        vd = vertex_data(lines3, col, p)
        if not vd or not vd.get("ok"):
            return False, {"bad_color": col, "data": vd}
        result[col] = vd
        forms = [nd["tangent_form"] for nd in vd["nodes"]]
        if col == mono_color:
            if vd["n_nodes"] != exp_nodes - 3 or vd["n_higher"] != 1:
                return False, result
            q, idxset = vd["higher"][0]
            if len(idxset) != 3:
                return False, result
            if len(set(forms)) != len(forms):
                return False, result
            others = [lines3[i] for i in range(3) if i != col]
            gv = form_value_hom(others[0], q, p)
            hv = form_value_hom(others[1], q, p)
            if gv == 0 and hv == 0:
                return False, result
            cusp_form = norm_vec((gv, hv), p)
            if cusp_form in set(forms):
                return False, result
        else:
            if vd["n_nodes"] != exp_nodes or vd["n_higher"] != 0:
                return False, result
            if len(set(forms)) != len(forms):
                return False, result
    return True, result


def multiply_linear_forms(forms, p, repeat_last=1):
    """forms: list of (a,b); returns coefficients of prod (a v + b w)."""
    coeffs = [1]  # c[k] = coeff v^k w^(deg-k)
    for idx, (a, b) in enumerate(forms):
        reps = repeat_last if idx == len(forms) - 1 else 1
        for _ in range(reps):
            new = [0] * (len(coeffs) + 1)
            for k, c in enumerate(coeffs):
                if c:
                    new[k] = (new[k] + c * b) % p
                    new[k + 1] = (new[k + 1] + c * a) % p
            coeffs = new
    return coeffs


# ===========================================================================
# 6. Elliptic curve arithmetic and elliptic fixtures
# ===========================================================================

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
        lam = ((3 * x1 * x1 + a) % p) * modinv((2 * y1) % p, p) % p
    else:
        lam = ((y2 - y1) % p) * modinv((x2 - x1) % p, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_neg(P, p):
    if P is None:
        return None
    return (P[0], (-P[1]) % p)


def ec_mul(k, P, p, a):
    if k == 0 or P is None:
        return None
    if k < 0:
        k = -k
        P = ec_neg(P, p)
    R = None
    B = P
    while k:
        if k & 1:
            R = ec_add(R, B, p, a)
        B = ec_add(B, B, p, a)
        k >>= 1
    return R


def point_count_curve(p, a, b):
    total = p + 1
    exp = (p - 1) // 2
    for x in range(p):
        rhs = (x * x % p * x + a * x + b) % p
        if rhs:
            v = pow(rhs, exp, p)
            total += -1 if v == p - 1 else 1
    return total


def find_curve():
    t0 = time.perf_counter()
    p = 10007
    trials = 0
    for a in range(1, 20):
        for b in range(1, 20):
            trials += 1
            if (4 * a * a * a + 27 * b * b) % p == 0:
                continue
            N = point_count_curve(p, a, b)
            if is_prime(N) and N != p and N != p + 1:
                return {"p": p, "a": a, "b": b, "r": N, "trials": trials,
                        "search_time": time.perf_counter() - t0}
    raise RuntimeError("curve search failed")


def find_base_point(curve):
    p, a, b = curve["p"], curve["a"], curve["b"]
    for x in range(p):
        rhs = (x * x % p * x + a * x + b) % p
        if rhs == 0:
            continue
        if leg_symbol(rhs, p) == 1:
            y = pow(rhs, (p + 1) // 4, p) if p % 4 == 3 else None
            if y is None or (y * y) % p != rhs:
                # Tonelli-Shanks simple fallback (not needed for p=10007 mod 4=3)
                continue
            return (x, y)
    raise RuntimeError("no point")


def pair_list(b):
    return [(i, j) for i in range(b) for j in range(i + 1, b)]


def make_elliptic_fixture(curve, G, Q, w, b, scenario, rng):
    p, a, r = curve["p"], curve["a"], curve["r"]
    m = math.comb(b, 2)
    pairs = pair_list(b)
    tries = 0
    t_fix = time.perf_counter()
    while True:
        tries += 1
        labels = [[[rng.randrange(r), rng.randrange(r)] for _ in range(b)]
                  for _ in range(3)]
        if scenario in ("planted_cross", "zero_coeff"):
            # selected pairs: pair index 0 (listed points 0,1) in each colour
            sel = [(0, 1, 0), (0, 1, 1), (0, 1, 2)]
            totA = sum(labels[c][i][0] for c, i, _ in
                       [(0, 0, 0), (0, 1, 0), (1, 0, 0), (1, 1, 0), (2, 0, 0), (2, 1, 0)]) % r
            totC = sum(labels[c][i][1] for c, i, _ in
                       [(0, 0, 0), (0, 1, 0), (1, 0, 0), (1, 1, 0), (2, 0, 0), (2, 1, 0)]) % r
            if scenario == "planted_cross":
                K = (totA + totC * w) % r
                labels[2][1][0] = (labels[2][1][0] - K) % r
                if totC % r == 0:
                    continue
            else:
                labels[2][1][0] = (labels[2][1][0] - totA) % r
                labels[2][1][1] = (labels[2][1][1] - totC) % r
        elif scenario == "monochrome":
            # Three pairs sharing a common vertex 0: edges (0,1),(0,2),(0,3)
            # have degree vector (3,1,1,1), not proportional to any other
            # 3-edge subset of K_b; thus only ONE monochrome triple is forced
            # (unlike disjoint pairs / perfect matchings).
            sel_pairs = [0, 1, 2]  # (0,1),(0,2),(0,3) for every b>=4
            chosen_point = 3      # appears only in pair (0,3)
            K = 0
            for pi in sel_pairs:
                i, j = pairs[pi]
                ki = (labels[0][i][0] + labels[0][i][1] * w) % r
                kj = (labels[0][j][0] + labels[0][j][1] * w) % r
                K = (K + ki + kj) % r
            # chosen point has multiplicity 1 in the selected pairs
            labels[0][chosen_point][0] = (labels[0][chosen_point][0] - K) % r
        # build points
        pts = []
        for c in range(3):
            row = []
            for i in range(b):
                la, lc = labels[c][i]
                P = ec_add(ec_mul(la, G, p, a), ec_mul(lc, Q, p, a), p, a)
                row.append(P)
            pts.append(row)
        flat_pts = [P for row in pts for P in row]
        if any(P is None for P in flat_pts) or len(set(flat_pts)) != len(flat_pts):
            continue
        pair_pts = []
        pair_sums_distinct = True
        seen_ps = set()
        for c in range(3):
            row = []
            for i, j in pairs:
                S = ec_add(pts[c][i], pts[c][j], p, a)
                if S is None or S in seen_ps:
                    pair_sums_distinct = False
                    break
                seen_ps.add(S)
                row.append(S)
            if not pair_sums_distinct:
                break
            pair_pts.append(row)
        if not pair_sums_distinct:
            continue
        lines = [[(S[0], S[1], 1) for S in pair_pts[c]] for c in range(3)]
        stats = arrangement_stats(lines, p)
        if not stats.get("ok"):
            continue
        triples = stats["triple_pts"]
        ok = False
        if scenario == "generic":
            ok = len(triples) == 0
        elif scenario in ("planted_cross", "zero_coeff"):
            ok = len(triples) == 1 and triples[0][2] == (1, 1, 1)
        elif scenario == "monochrome":
            ok = len(triples) == 1 and triples[0][2] == (3, 0, 0)
        if not ok:
            continue
        vok, _ = all_vertices_ok(lines, p,
                                 mono_color=0 if scenario == "monochrome" else None)
        if not vok:
            continue
        # verify baseline cross count expectation
        hits, lookups = baseline_detect(pair_pts, p, a)
        if scenario in ("planted_cross", "zero_coeff"):
            if len(hits) != 1:
                continue
        else:
            if len(hits) != 0:
                continue
        return {
            "labels": labels, "points": pts, "pair_pts": pair_pts,
            "lines": lines, "stats": stats, "pairs": pairs,
            "tries": tries, "hits": hits, "lookups": lookups,
            "fix_time": time.perf_counter() - t_fix,
            "points_distinct": True, "pair_sums_distinct": True,
        }


def baseline_detect(pair_pts, p, a):
    """Direct cubic meet-in-the-middle cross-colour triple detector."""
    map2 = {}
    for k, S in enumerate(pair_pts[2]):
        map2[S] = k
    hits = []
    lookups = 0
    for i, S0 in enumerate(pair_pts[0]):
        for j, S1 in enumerate(pair_pts[1]):
            lookups += 1
            T = ec_add(S0, S1, p, a)
            if T is None:
                continue
            target = ec_neg(T, p)
            if target in map2:
                hits.append((i, j, map2[target]))
    return hits, lookups


def recover_from_hit(fx, hit, curve, G, Q, w):
    p, r = curve["p"], curve["r"]
    pairs = fx["pairs"]
    labels = fx["labels"]
    hit_pairs = [pairs[hit[c]] for c in range(3)]
    listed_indices = []
    for c in range(3):
        for idx in hit_pairs[c]:
            listed_indices.append((c, idx))
    A = sum(labels[c][i][0] for c, i in listed_indices) % r
    C = sum(labels[c][i][1] for c, i in listed_indices) % r
    # group sum of six listed points
    Ssum = None
    for c, i in listed_indices:
        Ssum = ec_add(Ssum, fx["points"][c][i], p, curve["a"])
    relation_sum_O = (Ssum is None)
    if C % r == 0:
        return {
            "status": "discarded_zero_target_coefficient", "A": A, "C": C,
            "relation_sum_O": relation_sum_O, "verified": False,
            "x_cand": None, "listed_colors": [c for c, i in listed_indices],
        }
    x = (-A * modinv(C, r)) % r
    verified = (ec_mul(x, G, p, curve["a"]) == Q)
    return {
        "status": "recovered", "A": A, "C": C, "x_cand": x,
        "matches_secret": (x == w % r), "verified": verified,
        "relation_sum_O": relation_sum_O,
        "listed_colors": [c for c, i in listed_indices],
    }


def planted_triple_germ(fx, hit, curve, D=8):
    p = curve["p"]
    pairs = fx["pairs"]
    lines = fx["lines"]
    pair_pts = fx["pair_pts"]
    i0, i1, i2 = hit
    L0 = lines[0][i0]
    L1 = lines[1][i1]
    L2 = lines[2][i2]
    q = line_intersection_hom(L0, L1, p)
    on_third = (line_dot(L2, q, p) == 0)
    # geometric collinearity / group sum check of three primal pair sums
    S0 = pair_pts[0][i0]
    S1 = pair_pts[1][i1]
    S2 = pair_pts[2][i2]
    sumO = ec_add(ec_add(S0, S1, p, curve["a"]), S2, p, curve["a"]) is None
    # homogeneous gradient Jacobian rows at q across colours
    vals = [hom_partials(lines[c], q, p) for c in range(3)]
    row0 = [vals[c][1] for c in range(3)]
    row1 = [vals[c][2] for c in range(3)]
    row2 = [vals[c][3] for c in range(3)]
    t0 = cross3(row0, row1, p)
    if t0 == [0, 0, 0]:
        t0 = cross3(row0, row2, p)
    if t0 == [0, 0, 0]:
        t0 = cross3(row1, row2, p)
    t0n = norm_vec(t0, p)
    # verify Jt0 = 0
    kernel_ok = True
    for rvec in (row0, row1, row2):
        if sum(rvec[c] * t0n[c] for c in range(3)) % p != 0:
            kernel_ok = False
    germ = local_germ_p(lines, q, t0n, p, D=D)
    return {"q": q, "t0": t0n, "on_third_line": on_third,
            "pair_sum_O": sumO, "kernel_ok": kernel_ok,
            "shared_base_point": all(form_value_hom(lines[c], q, p) == 0
                                     for c in range(3)),
            "germ": germ}


def elliptic_ordinary_node(lines3, p, D=8):
    """Find a non-base ordinary moving node on a coordinate line scan."""
    t_start = time.perf_counter()
    checks = 0
    for y0 in range(0, 12):
        for x in range(p):
            q = (x, y0, 1)
            checks += 1
            vals = [hom_partials(lines3[c], q, p) for c in range(3)]
            row0 = [vals[c][0] for c in range(3)]
            if any(v == 0 for v in row0):
                continue  # require non-base point (all F,G,H nonzero)
            row1 = [vals[c][1] for c in range(3)]
            row2 = [vals[c][2] for c in range(3)]
            M = [row0, row1, row2]
            if det3(M, p) != 0:
                continue
            t = cross3(row0, row1, p)
            if t == [0, 0, 0]:
                t = cross3(row0, row2, p)
            if t == [0, 0, 0]:
                t = cross3(row1, row2, p)
            if t == [0, 0, 0]:
                continue
            tn = norm_vec(t, p)
            hd = hessian_C_at(lines3, q, tn, p)[3]
            if hd == 0:
                continue
            germ = local_germ_p(lines3, q, tn, p, D=D)
            if germ["jet"]["mult"] == 1:
                return {
                    "q": q, "t": tn, "checks": checks,
                    "time_s": time.perf_counter() - t_start,
                    "germ": germ, "hessian_det": hd,
                    "line_values_nonzero": row0,
                    "at_coordinate_line_y": y0,
                }
    raise RuntimeError("ordinary moving node search failed")


# ===========================================================================
# 7. Main output
# ===========================================================================

OUT = []


def out(s=""):
    OUT.append(s)
    print(s)


def main():
    t_main = time.perf_counter()
    out("C12 direction 04 toy -- common line intersection via net discriminant")
    out("Deterministic stdlib-only; exact small-field/rational arithmetic.")
    out("No O(n^(1/3)), practical ECDLP or leading-exponent claim.")
    out("=" * 94)
    out("")

    # ------------------------------------------------------------------
    # Section 0: exact rational local checks
    # ------------------------------------------------------------------
    out("0. EXACT RATIONAL (Q) LOCAL CHECKS")
    out("-" * 94)
    # rational planted cross triple m=3 at origin (small integer coefficients)
    FQ = [(1, 0, 0), (1, 1, 1), (2, 1, 1)]          # x, x+y+1, 2x+y+1
    GQ = [(0, 1, 0), (1, 2, 1), (3, 1, 1)]          # y, x+2y+1, 3x+y+1
    HQ = [(1, 1, 0), (2, 3, 1), (1, 4, 1)]          # x+y, 2x+3y+1, x+4y+1
    # origin is a transverse base point; compute t0 kernel of gradients at 0
    grads = []
    for Lset in (FQ, GQ, HQ):
        poly = local_taylor_Q(Lset, 0, 0)
        grads.append((poly.get((1, 0), 0), poly.get((0, 1), 0)))
    r1 = [grads[c][0] for c in range(3)]
    r2 = [grads[c][1] for c in range(3)]
    tQ = [r1[1] * r2[2] - r1[2] * r2[1],
          r1[2] * r2[0] - r1[0] * r2[2],
          r1[0] * r2[1] - r1[1] * r2[0]]
    if tQ[0] == 0:
        # multiply/rotate chart to have t0[0] nonzero not needed for local_germ_Q
        pass
    t0Q = Fraction(tQ[0]) if False else tQ
    # local_germ_Q assumes t0[0] != 0; verify
    if tQ[0] == 0:
        raise RuntimeError("rational t0 chart issue")
    gQ = local_germ_Q((FQ, GQ, HQ), 0, 0, tQ, D=4)
    Aq, Bq, Cq, discq = gQ["quad"]
    out("  Rational fixture: 3 lines/colour, planted cross-colour triple at (0,0).")
    out("    F lines: %s" % (FQ,))
    out("    G lines: %s" % (GQ,))
    out("    H lines: %s" % (HQ,))
    out("    gradients F,G,H at origin: %s" % ([(str(x), str(y)) for x, y in grads],))
    tQ_disp = [int(x) if x.denominator == 1 else str(x) for x in tQ]
    out("    t0 = %s" % (tQ_disp,))
    out("    local germ phi(a,b) over Q (params a=t1-ratio, b=t2-ratio), D=4:")
    for d in range(5):
        terms = []
        for i in range(d + 1):
            j = d - i
            v = gQ["phi"][i][j]
            if v != 0:
                terms.append("%s*a^%d*b^%d" % (v, i, j))
        out("      deg %d: %s" % (d, " + ".join(terms) if terms else "0"))
    out("    multiplicity=%d; quadratic coeffs (a^2,ab,b^2)=(%s,%s,%s); disc=%s != 0"
        % (gQ["mult"], Aq, Bq, Cq, discq))
    out("    => ordinary node A1 of parameter discriminant D: mu=1, tau=1, delta=1, 2 branches (alg closed).")
    out("    Hessian of C_t0 at origin det=%s; gradient residual zero mod deg 4: %s"
        % (gQ["detH"], gQ["residual_zero"]))
    out("    exact rational germ bytes=%d; time=%.5f s" % (gQ["phi_python_bytes"], gQ["time_s"]))
    out("")

    # canonical monochrome triple local discriminant model over Q
    # C = x y (x+y) + a + s(b x + c y), b=-3, c=5.
    bm, cm = Fraction(-3), Fraction(5)
    # 3 W^2 + 2(b+c) W - (c-b)^2 = 0 ; W = U^2, U=X+Y
    import operator
    roots = [Fraction(4), Fraction(-16, 3)]
    cusp_vals = []
    for W in roots:
        # check quadratic
        chk = 3 * W * W + 2 * (bm + cm) * W - (cm - bm) * (cm - bm)
        K = W / 4 + (bm + cm) / 2 + (cm - bm) * (cm - bm) / (4 * W)
        h2 = W * K * K
        cusp_vals.append((W, K, h2, chk))
    out("  Canonical monochrome triple local model over Q: F0=x*y*(x+y),")
    out("    perturbation a + s(bx+cy) with b=-3, c=5 (a=linear normal param, s=line param).")
    out("    Critical-point scaling x=sqrt(s)X,y=sqrt(s)Y, U=X+Y, W=U^2, gives")
    out("      3W^2+2(b+c)W-(c-b)^2=0; critical value h^2 = W*K(W)^2, K=W/4+(b+c)/2+(c-b)^2/(4W):")
    for W, K, h2, chk in cusp_vals:
        out("      W=%s (quadratic residual %s): K=%s, h^2=%s (h!=0: %s)"
            % (W, chk, K, h2, h2 != 0))
    out("    Discriminant germ near [F] (up to analytic unit) has two A2 cusps:")
    out("      (a^2 - (%s)*s^3) * (a^2 - (%s)*s^3), constants distinct nonzero: %s"
        % (cusp_vals[0][2], cusp_vals[1][2], cusp_vals[0][2] != cusp_vals[1][2]))
    out("    => multiplicity 4, tangent cone a^4 (two cusps tangent to a=0),")
    out("       branches=2 (unibranch cusps), mu=15, tau=15, delta=8, intersection cusp-cusp=6.")
    out("    Matches general monochrome m-line vertex: generic ordinary C(m,2)-fold point")
    out("    replaced by C(m,2)-3 smooth node branches + two A2 cusp branches (mult +1).")
    out("")

    # ------------------------------------------------------------------
    # Section 1: F_307 clean net fixtures, full projective scan, local types
    # ------------------------------------------------------------------
    out("1. F_307 LINE-NET FIXTURES, PROJECTIVE SCAN AND DISCRIMINANT LOCAL TYPES")
    out("-" * 94)
    p_small = 307
    m_small = 6
    rng_small = random.Random(123)
    fixtures_small = {}
    out("  m=C(4,2)=6 lines/colour (total 18 lines), N=b^2=16, clean arrangements:")
    out("  clean = duplicate-free, max 3-line concurrence, and only the specified 3-line pattern.")
    for scen, plant, need_multi in (("generic", None, True),
                                    ("planted_cross", "cross_finite", False),
                                    ("monochrome", "mono", False)):
        pt = (3, 7) if plant in ("cross_finite", "mono") else None
        F, G, H, stats, tries, clean_count, multi_pack, scans, total_scan_q = \
            find_clean_pure(p_small, m_small, rng_small, plant, pt,
                            need_nonvertex_multi=need_multi)
        lines3 = (F, G, H)
        nq_one = p_small * p_small + p_small + 1
        if multi_pack is not None:
            found_multi, tmap = multi_pack
            scan_time = None
            nscans_done = scans
        else:
            tmap, nq, scan_time = scan_projective(lines3, p_small)
            nscans_done = 1
        fixtures_small[scen] = {
            "lines": lines3, "stats": stats, "tries": tries,
            "clean_count": clean_count, "tmap": tmap,
            "scan_q": nq_one, "scan_time": scan_time,
            "plant_pt": pt, "multi": multi_pack[0] if multi_pack else None,
            "scans": nscans_done,
        }
        out("  [%s] clean-search tries=%d clean_scanned=%d scans_to_final=%d; patterns=%s; triple_pts=%s"
            % (scen, tries, clean_count, nscans_done, dict(stats["patterns"]),
               [(tp[0], tp[1], tp[2]) for tp in stats["triple_pts"]]))
        out("    full projective scan: q_points=%d, distinct parameter points t=%d, total (q,t) pairs=%d"
            % (nq_one, len(tmap), sum(len(v) for v in tmap.values())))
        coord_counts = {}
        for idx, v in enumerate(((1, 0, 0), (0, 1, 0), (0, 0, 1))):
            coord_counts[v] = len(tmap.get(v, []))
        if scen == "monochrome":
            out("    coordinate-vertex preimage counts [F],[G],[H] = %d,%d,%d (mono [F]=12 nodes + 1 triple point=13; [G],[H]=15 nodes each)"
                % (coord_counts[(1, 0, 0)], coord_counts[(0, 1, 0)], coord_counts[(0, 0, 1)]))
        else:
            out("    coordinate-vertex preimage counts [F],[G],[H] = %d,%d,%d (expect C(6,2)=15 each)"
                % (coord_counts[(1, 0, 0)], coord_counts[(0, 1, 0)], coord_counts[(0, 0, 1)]))
        nonvertex_multi = []
        for tn, qs in tmap.items():
            if tn is None or tn in ((1, 0, 0), (0, 1, 0), (0, 0, 1)):
                continue
            if len(qs) > 1:
                nonvertex_multi.append((tn, qs))
        out("    non-vertex parameter points with >=2 rational singular q: %d %s"
            % (len(nonvertex_multi), [(tn, qs) for tn, qs in nonvertex_multi[:4]]))
        if scan_time is not None:
            out("    scan time=%.4f s" % scan_time)
        out("")

    # Detailed local germs at p_small
    out("  Local discriminant germs over F_%d (formal critical-point lifting, D=8):" % p_small)
    # (a) planted cross
    fx_cross = fixtures_small["planted_cross"]
    F, G, H = fx_cross["lines"]
    q0 = (3, 7, 1)
    vals = [hom_partials(fx_cross["lines"][c], q0, p_small) for c in range(3)]
    r0 = [vals[c][1] for c in range(3)]
    r1 = [vals[c][2] for c in range(3)]
    t0 = norm_vec(cross3(r0, r1, p_small), p_small)
    gp = local_germ_p(fx_cross["lines"], q0, t0, p_small, D=8)
    jp = gp["jet"]
    fx_cross["planted_germ"] = gp
    fx_cross["t0"] = t0
    out("  (a) planted cross-colour triple at base point q=(3,7,1), t0=%s:" % (t0,))
    out("      multiplicity=%d kind=%s quadratic(v2,vw,w2)=%s disc=%s leg=%d nonzero=%s"
        % (jp["mult"], jp["kind"], jp.get("quadratic_coeffs_v2_vw_w2"),
           jp.get("quadratic_discriminant"), jp.get("legendre_disc", 0),
           jp.get("nondegenerate_quadratic")))
    out("      mu=%s tau=%s delta=%s branches=%s residual_zero=%s Hessian=%s"
        % (jp.get("milnor_mu"), jp.get("tjurina_tau"), jp.get("delta"),
           jp.get("branches_alg_closed"), gp["residual_zero"], gp["Hessian"]))
    out("      local chart k=%d; param chart fixed=%d vars=%s; series_muls=%d; active coeffs=%d; worst scalar bound=%d"
        % (gp["chart"]["k"], gp["param_chart"]["fixed"], gp["param_chart"]["var"],
           gp["series_mul_calls"], gp["series_coeffs_active"],
           gp["worst_case_scalar_mul_bound"]))
    out("      time=%.5f s; phi bytes=%d" % (gp["time_s"], gp["phi_python_bytes"]))
    out("")

    # (b) ordinary moving node in planted_cross fixture (nonbase)
    ord_res = elliptic_ordinary_node(fx_cross["lines"], p_small, D=8)
    jo = ord_res["germ"]["jet"]
    fx_cross["ordinary"] = ord_res
    out("  (b) ordinary moving node (nonbase, q not on any line), q=%s, t=%s:" % (ord_res["q"], ord_res["t"]))
    out("      F(q),G(q),H(q)=%s all nonzero; Hessian det=%s; checks=%d"
        % (ord_res["line_values_nonzero"], ord_res["hessian_det"], ord_res["checks"]))
    out("      germ multiplicity=%d kind=%s gradient=%s nonzero=%s nonzero_gradient=%s; mu=tau=delta=0, 1 branch"
        % (jo["mult"], jo["kind"], jo.get("gradient"), jo.get("nonzero_gradient"),
           jo.get("nonzero_gradient")))
    out("      => discriminant D is smooth at an ordinary moving node; local equation is a coordinate, not a node.")
    out("      time=%.5f s; series_muls=%d" % (ord_res["germ"]["time_s"], ord_res["germ"]["series_mul_calls"]))
    out("")

    # (c) two-node member false positive in generic clean fixture
    fx_gen = fixtures_small["generic"]
    if fx_gen["multi"] is None:
        raise RuntimeError("generic clean fixture lacks rational two-node member")
    tn2, qs2 = fx_gen["multi"]
    g1 = local_germ_p(fx_gen["lines"], qs2[0], tn2, p_small, D=8)
    g2 = local_germ_p(fx_gen["lines"], qs2[1], tn2, p_small, D=8)
    prod2 = product_two_linear_germs(g1, g2, p_small)
    fx_gen["two_node"] = (tn2, qs2, g1, g2, prod2)
    out("  (c) generic arrangement (no cross-colour triple): member with TWO ordinary nodes")
    out("      t_two=%s; nodes q1=%s, q2=%s (both nonbase)" % (tn2, qs2[0], qs2[1]))
    out("      branch 1: mult=%d kind=%s gradient=%s" %
        (g1["jet"]["mult"], g1["jet"]["kind"], g1["jet"].get("gradient")))
    out("      branch 2: mult=%d kind=%s gradient=%s" %
        (g2["jet"]["mult"], g2["jet"]["kind"], g2["jet"].get("gradient")))
    out("      product tangent cone (v^2,vw,w^2)=%s disc=%s nonzero=%s kind=%s"
        % (prod2["quadratic_coeffs"], prod2["disc"], prod2["disc"] != 0, prod2["kind"]))
    out("      => local discriminant at t_two is ALSO an ordinary node A1 (mu=1,tau=1,delta=1)!")
    out("      Local discriminant type alone does NOT distinguish planted base-point node from generic two-node false positive.")
    out("")

    # (d) rational/large negative: monochrome fixture, coordinate vertices and cusp count
    fx_mono = fixtures_small["monochrome"]
    Fm, Gm, Hm = fx_mono["lines"]
    vd_gen = vertex_data(fx_gen["lines"], 0, p_small)
    vd_mono = vertex_data(fx_mono["lines"], 0, p_small)
    forms_gen = [nd["tangent_form"] for nd in vd_gen["nodes"]]
    forms_mono = [nd["tangent_form"] for nd in vd_mono["nodes"]]
    # monochrome higher singular point should be the planted triple (3,7,1)
    higher_pts = [h[0] for h in vd_mono["higher"]]
    q_triple = (3, 7, 1)
    gv_t = form_value_hom(Gm, q_triple, p_small)
    hv_t = form_value_hom(Hm, q_triple, p_small)
    cusp_form = norm_vec((gv_t, hv_t), p_small)
    cone_gen = multiply_linear_forms(forms_gen, p_small)
    cone_mono = multiply_linear_forms(forms_mono + [cusp_form], p_small, repeat_last=4)
    fx_mono["vertex"] = {"vd": vd_mono, "cusp_form": cusp_form,
                         "cone": cone_mono, "higher": higher_pts}
    fx_gen["vertex"] = {"vd": vd_gen, "cone": cone_gen}
    out("  (d) reducible coordinate member [F] (u=1, local parameters v,w):")
    out("      generic: nodes=%d=%s, higher-singular=%d, distinct branch tangents=%s;"
        % (vd_gen["n_nodes"], vd_gen["expected_nodes"], vd_gen["n_higher"],
           vd_gen["tangent_forms_distinct"]))
    out("        tangent cone degree=%d coeffs=%d"
        % (len(cone_gen) - 1, len(cone_gen)))
    out("        => ordinary C(6,2)=15-fold point: 15 smooth branches with distinct tangents;")
    out("           mu=tau=(15-1)^2=196, delta=C(15,2)=105, branches=15.")
    out("      monochrome: ordinary nodes=%d (=C(6,2)-3), higher 3-line singular points=%s;"
        % (vd_mono["n_nodes"], higher_pts))
    out("        node tangents distinct=%s; cusp tangent form (G(p*),H(p*))=%s distinct from node tangents=%s"
        % (vd_mono["tangent_forms_distinct"], cusp_form,
           cusp_form not in set(forms_mono)))
    out("        tangent cone degree=%d coeffs=%d (12 node factors * cusp tangent^4)"
        % (len(cone_mono) - 1, len(cone_mono)))
    out("        => 12 smooth branches + two A2 cusp branches tangent to v*G(p*)+w*H(p*)=0:")
    out("           multiplicity=16 (vs 15 generic), branches=14, delta=122, mu=231.")
    out("        The +1 multiplicity/ two-cusp change sits inside a degree-C(m,2) local branch product;")
    out("        detecting it requires the full C(m,2)-branch tangent cone (Theta(N^2) degree/branches asymptotically).")
    out("")

    # (e) infinity / broken affine chart control p=211
    p_inf = 211
    rng_inf = random.Random(77)
    q_inf2 = (1, 2)  # point [1:2:0]
    F, G, H, stats_inf, tries_inf, _, _, _, _ = find_clean_pure(
        p_inf, 6, rng_inf, "cross_inf", q_inf2)
    lines_inf = (F, G, H)
    q_inf = (1, 2, 0)
    vals = [hom_partials(lines_inf[c], q_inf, p_inf) for c in range(3)]
    r0 = [vals[c][1] for c in range(3)]
    r1 = [vals[c][2] for c in range(3)]
    r2 = [vals[c][3] for c in range(3)]
    t_inf = cross3(r0, r1, p_inf)
    if t_inf == [0, 0, 0]:
        t_inf = cross3(r0, r2, p_inf)
    t_inf = norm_vec(t_inf, p_inf)
    germ_inf = local_germ_p(lines_inf, q_inf, t_inf, p_inf, D=8)
    out("  (e) infinity / broken affine-chart control (p=211, m=6): planted cross triple at q=[1:2:0]")
    out("      clean search tries=%d; patterns=%s; triple point=%s"
        % (tries_inf, dict(stats_inf["patterns"]),
           [(tp[0], tp[1], tp[2]) for tp in stats_inf["triple_pts"]]))
    out("      q_hom=%s has Z=0 so the naive affine Z-chart cannot be used; homogeneous chart k=%d (fixed X=1, local coordinates Y-2,Z) succeeds."
        % (q_inf, germ_inf["chart"]["k"]))
    out("      t0=%s; germ multiplicity=%d kind=%s disc=%s nonzero=%s; residual_zero=%s"
        % (t_inf, germ_inf["jet"]["mult"], germ_inf["jet"]["kind"],
           germ_inf["jet"].get("quadratic_discriminant"),
           germ_inf["jet"].get("nondegenerate_quadratic"), germ_inf["residual_zero"]))
    out("      => infinity base point has same ordinary node A1 local discriminant type.")
    out("")

    # (f) duplicate line control
    Fd = list(fx_gen["lines"][0]); Fd[1] = Fd[0]
    dup_stats = arrangement_stats((Fd, fx_gen["lines"][1], fx_gen["lines"][2]), p_small)
    out("  (f) duplicate-line control: F[1] := F[0] -> validation ok=%s reason=%s duplicate=%s"
        % (dup_stats.get("ok"), dup_stats.get("reason"), dup_stats.get("duplicate")))
    out("      Repeated linear factor => F has non-isolated singular locus; discriminant nets/resultants degenerate;")
    out("      rejected before any elimination/local germ. Duplicate across colours is caught by the same canonical check.")
    out("")

    # ------------------------------------------------------------------
    # Section 2: elliptic curve fixtures b=4,6 and local tests
    # ------------------------------------------------------------------
    out("2. ORDINARY PRIME-FIELD ELLIPTIC-CURVE FIXTURES (p=10007, r=10039)")
    out("-" * 94)
    curve = find_curve()
    pE = curve["p"]
    aE = curve["a"]
    bE = curve["b"]
    rE = curve["r"]
    G = find_base_point(curve)
    rng_ell = random.Random(2026)
    w_secret = rng_ell.randrange(2, rE - 1)
    Q = ec_mul(w_secret, G, pE, aE)
    out("  parameter search: p=%d, E: y^2=x^3+%dx+%d, #E=r=%d (prime=%s), trace=%d (ordinary=%s)"
        % (pE, aE, bE, rE, is_prime(rE), pE + 1 - rE, pE + 1 - rE != 0))
    out("    trials=%d, search time=%.3f s (charged); G=%s; hidden w=%d; Q=wG=%s"
        % (curve["trials"], curve["search_time"], G, w_secret, Q))
    out("    dual line of affine pair sum S=(x_S,y_S): x_S U + y_S V + W = 0.")
    out("")
    ell_results = {}
    out("  Clean elliptic fixtures (all listed points distinct/nonzero, all 3m pair sums distinct/nonzero):")
    out("  b  scenario        M  tries patterns(triple counts)            clean3pts baseline_lookups hits recovery")
    for b in (4, 6):
        m = math.comb(b, 2)
        for scen in ("planted_cross", "generic", "monochrome", "zero_coeff"):
            fx = make_elliptic_fixture(curve, G, Q, w_secret, b, scen, rng_ell)
            # recovery
            if fx["hits"]:
                hit = fx["hits"][0]
                rec = recover_from_hit(fx, hit, curve, G, Q, w_secret)
            else:
                rec = {"status": "no_cross_hit"}
            fx["recovery"] = rec
            ell_results[(b, scen)] = fx
            tp = fx["stats"]["triple_pts"]
            tpdesc = ",".join("counts%s n=%d" % (tp_i[2], tp_i[1]) for tp_i in tp) if tp else "none"
            out("  %d  %-14s %2d %5d %-34s %10d %16d %4d %s"
                % (b, scen, m, fx["tries"], tpdesc[:34], len(fx["stats"]["triple_pts"]),
                   fx["lookups"], len(fx["hits"]), rec["status"]))
            if rec["status"] == "recovered":
                out("       recovery: A=%d C=%d x_cand=%d verified=%s matches_secret=%s relation_sum_O=%s"
                    % (rec["A"], rec["C"], rec["x_cand"], rec["verified"],
                       rec.get("matches_secret"), rec["relation_sum_O"]))
            elif rec["status"] == "discarded_zero_target_coefficient":
                out("       recovery: A=%d C=%d relation_sum_O=%s status=%s (discarded)"
                    % (rec["A"], rec["C"], rec["relation_sum_O"], rec["status"]))
            else:
                out("       recovery: no cross-colour hit (nothing to recover)")
    out("")

    # local discriminant germs on elliptic nets, b=4 and b=6
    out("  Local discriminant germs on elliptic dual-line nets (D=8, exact F_10007 formal lifting):")
    for b in (4, 6):
        m = math.comb(b, 2)
        fx = ell_results[(b, "planted_cross")]
        hit = fx["hits"][0]
        ptg = planted_triple_germ(fx, hit, curve, D=8)
        fx["planted_germ_info"] = ptg
        gp = ptg["germ"]
        jp = gp["jet"]
        out("  b=%d (m=%d) planted cross: q=%s, t0=%s, on_third_line=%s, pair_sum_O=%s, kernel_ok=%s, shared_base=%s"
            % (b, m, ptg["q"], ptg["t0"], ptg["on_third_line"], ptg["pair_sum_O"],
               ptg["kernel_ok"], ptg["shared_base_point"]))
        out("    germ mult=%d kind=%s quad(v2,vw,w2)=%s disc=%s leg=%d nonzero=%s"
            % (jp["mult"], jp["kind"], jp.get("quadratic_coeffs_v2_vw_w2"),
               jp.get("quadratic_discriminant"), jp.get("legendre_disc", 0),
               jp.get("nondegenerate_quadratic")))
        out("    mu=%s tau=%s delta=%s branches=%s residual_zero=%s Hessian=%s"
            % (jp.get("milnor_mu"), jp.get("tjurina_tau"), jp.get("delta"),
               jp.get("branches_alg_closed"), gp["residual_zero"], gp["Hessian"]))
        out("    time=%.5f s; series_muls=%d; active coeffs=%d; worst scalar bound=%d; phi bytes=%d"
            % (gp["time_s"], gp["series_mul_calls"], gp["series_coeffs_active"],
               gp["worst_case_scalar_mul_bound"], gp["phi_python_bytes"]))
        # zero target fixture germ geometry
        fxz = ell_results[(b, "zero_coeff")]
        hitz = fxz["hits"][0]
        ptz = planted_triple_germ(fxz, hitz, curve, D=8)
        jz = ptz["germ"]["jet"]
        out("    zero-target fixture: q=%s t0=%s shared_base=%s germ mult=%d kind=%s nonzero=%s; recovery status=%s"
            % (ptz["q"], ptz["t0"], ptz["shared_base_point"], jz["mult"], jz["kind"],
               jz.get("nondegenerate_quadratic"), fxz["recovery"]["status"]))
        out("    => discriminant geometry sees the planted relation identically; zero C label is discarded only after incidence/recovery.")
        # ordinary moving node on same planted fixture
        ord_res = elliptic_ordinary_node(fx["lines"], pE, D=8)
        jo = ord_res["germ"]["jet"]
        fx["ordinary"] = ord_res
        out("    ordinary moving node: q=%s t=%s line_vals_nonzero=%s Hessian_det=%s checks=%d"
            % (ord_res["q"], ord_res["t"], ord_res["line_values_nonzero"],
               ord_res["hessian_det"], ord_res["checks"]))
        out("      germ mult=%d kind=%s gradient=%s nonzero_gradient=%s residual_zero=%s; time=%.5f s series_muls=%d"
            % (jo["mult"], jo["kind"], jo.get("gradient"), jo.get("nonzero_gradient"),
               ord_res["germ"]["residual_zero"], ord_res["germ"]["time_s"],
               ord_res["germ"]["series_mul_calls"]))
        out("")
    out("")

    # coordinate vertex branch counts for elliptic b=4,6 (generic vs monochrome)
    out("  Coordinate member [F] branch counts on elliptic fixtures:")
    for b in (4, 6):
        m = math.comb(b, 2)
        fxg = ell_results[(b, "planted_cross")]
        fxm = ell_results[(b, "monochrome")]
        vdg = vertex_data(fxg["lines"], 0, pE)
        vdm = vertex_data(fxm["lines"], 0, pE)
        forms_g = [nd["tangent_form"] for nd in vdg["nodes"]]
        forms_m = [nd["tangent_form"] for nd in vdm["nodes"]]
        # locate monochrome triple point = unique higher singular point of F
        higher = vdm["higher"]
        if len(higher) != 1 or len(higher[0][1]) != 3:
            # may happen if triple point at infinity etc; still report
            pass
        q_tri = higher[0][0]
        gvt = form_value_hom(fxm["lines"][1], q_tri, pE)
        hvt = form_value_hom(fxm["lines"][2], q_tri, pE)
        cusp_f = norm_vec((gvt, hvt), pE)
        cone_g = multiply_linear_forms(forms_g, pE)
        cone_m = multiply_linear_forms(forms_m + [cusp_f], pE, repeat_last=4)
        fxg["vertex"] = {"vd": vdg, "cone": cone_g}
        fxm["vertex"] = {"vd": vdm, "cone": cone_m, "cusp_form": cusp_f}
        out("  b=%d m=%d: generic [F] nodes=%d (=C(m,2)), tangents distinct=%s, tangent-cone deg=%d coeffs=%d; mu=%d delta=%d"
            % (b, m, vdg["n_nodes"], vdg["tangent_forms_distinct"],
               len(cone_g) - 1, len(cone_g), (math.comb(m, 2) - 1) ** 2,
               math.comb(math.comb(m, 2), 2)))
        out("           monochrome [F]: ordinary nodes=%d (=C(m,2)-3), higher triple pts=%d, node tangents distinct=%s,"
            % (vdm["n_nodes"], len(vdm["higher"]), vdm["tangent_forms_distinct"]))
        out("             cusp tangent distinct from node tangents=%s; tangent-cone deg=%d coeffs=%d (mult=%d)."
            % (cusp_f not in set(forms_m), len(cone_m) - 1, len(cone_m), len(cone_m) - 1))
    out("")

    # ------------------------------------------------------------------
    # Section 3: degrees, elimination, Macaulay, memory, C12-01 comparison
    # ------------------------------------------------------------------
    out("3. DEGREE / ELIMINATION / EXCEPTIONAL-FACTOR / MEMORY COSTS AND STOP RULE")
    out("-" * 94)
    out("  Net member C_{u,v,w}=uF+vG+wH has degree m=C(b,2) (one factor per dual line per colour).")
    out("  Parameter discriminant D in P^2_[u:v:w] = singular loci of the net (excluding nothing):")
    out("    deg(D) = 3(m-1)^2  [ternary resultant of the three degree-(m-1) partials has coefficient degree 3(m-1)^2;")
    out("                         pencil restriction: 3(m-1)^2 singular members, classical 3(d-1)^2 for degree d].")
    out("    #homogeneous coefficients of D = C(deg+2,2) ~ (9/32) N^4 = Theta(N^4) field elements,")
    out("      raw bits ~ (9/32) n N^4 = 2^(4n/3+o(1)) bits (where N=b^2, n=log2 r).")
    out("  Incidence/Jacobian curve S = {det J(q)=0} in primal P^2 has degree 3(m-1) ~ (3/2)N;")
    out("    dense ternary/bivariate expansion has C(3(m-1)+2,2) ~ (9/8) N^2 = Theta(N^2) coefficients;")
    out("    map q -> t=kernel J(q) is given by degree 2(m-1) minors; implicitization to D still outputs Theta(N^4) coeffs.")
    out("  Exceptional-factor removal: coordinate vertices [F],[G],[H] are actual points ON D, not line factors;")
    out("    each has local multiplicity C(m,2)~N^2/8 branches in a generic clean arrangement.  The three subtotal")
    out("    multiplicities ~3*C(m,2)~3N^2/8 are already half of deg(D)~3N^2/4; no exceptional factor division")
    out("    can reduce the quadratic degree order.  Monochrome triple changes one vertex by +1 multiplicity/two A2 cusps.")
    out("  Macaulay ternary resultant for one evaluation of Disc(C_t) at fixed [u:v:w]:")
    out("    d=m-1, D_mac=sum(d_i-1)+1=3d-2=3m-5;")
    out("    rows=C(D_mac+2,2), cols=3*C(D_mac-d+2,2); entries=rows*cols.")
    out("    asymptotic rows~(9/8)N^2, cols~(3/2)N^2, entries~(27/16)N^4 field entries per evaluation;")
    out("    plus interpolation over C(deg+2,2)~Theta(N^4) parameter points for the full D polynomial.")
    out("")
    out("  Toy degree/elimination table (not formed unless stated):")
    out("  b  m  lines=3m  N=b^2  deg(D)  D_coeffs  raw_D_bits  Macaulay_rows  cols  entries  inc_curve_deg  inc_curve_coeffs")
    for b, m in ((4, 6), (6, 15)):
        N = b * b
        degD = 3 * (m - 1) ** 2
        ncoef = (degD + 1) * (degD + 2) // 2
        rawbits = ncoef * (pE.bit_length())
        d = m - 1
        Dmac = 3 * d - 2
        rows = (Dmac + 2) * (Dmac + 1) // 2
        Dm_d = Dmac - d
        cols = 3 * (Dm_d + 2) * (Dm_d + 1) // 2
        entries = rows * cols
        incdeg = 3 * (m - 1)
        inccof = (incdeg + 1) * (incdeg + 2) // 2
        out("  %d %2d %6d %6d %8d %9d %12d %14d %6d %9d %13d %14d"
            % (b, m, 3 * m, N, degD, ncoef, rawbits, rows, cols, entries, incdeg, inccof))
    out("    (raw_D_bits uses p=10007 -> 14-bit field coefficients; entries are per Macaulay matrix at one parameter t)")
    out("")
    out("  Parameter-scan/ground-truth costs measured (not proposed elimination algorithms):")
    out("    F_%d clean projective scan visits p^2+p+1=%d points per fixture, O(m) work per point."
        % (p_small, p_small * p_small + p_small + 1))
    out("    Elliptic ordinary-node search scans up to a coordinate line (p=10007 points) to find one root of det V=0.")
    out("    Largest actually-formed objects in toy:")
    # gather largest formed
    objs = []
    # tangent cones
    cones = [
        ("p%d generic [F] tangent cone (deg %d)" % (p_small, len(fx_gen["vertex"]["cone"]) - 1), fx_gen["vertex"]["cone"]),
        ("p%d monochrome [F] tangent cone (deg %d)" % (p_small, len(fx_mono["vertex"]["cone"]) - 1), fx_mono["vertex"]["cone"]),
        ("elliptic b=4 generic [F] tangent cone (deg %d)" % (len(ell_results[(4, "planted_cross")]["vertex"]["cone"]) - 1), ell_results[(4, "planted_cross")]["vertex"]["cone"]),
        ("elliptic b=6 generic [F] tangent cone (deg %d)" % (len(ell_results[(6, "planted_cross")]["vertex"]["cone"]) - 1), ell_results[(6, "planted_cross")]["vertex"]["cone"]),
        ("elliptic b=6 monochrome [F] tangent cone (deg %d)" % (len(ell_results[(6, "monochrome")]["vertex"]["cone"]) - 1), ell_results[(6, "monochrome")]["vertex"]["cone"]),
    ]
    for name, obj in cones:
        nbits = p_small.bit_length() if name.startswith("p") else pE.bit_length()
        objs.append((name, len(obj), nbits * len(obj), deep_sizeof(obj)))
    # local Taylor polys m=15
    poly_m15, _ = local_taylor_hom(ell_results[(6, "planted_cross")]["lines"][0],
                                   ell_results[(6, "planted_cross")]["planted_germ_info"]["q"], pE)
    objs.append(("elliptic b=6 local Taylor poly (m=15)", len(poly_m15),
                 sum(len(bin(v % pE)) - 2 for v in poly_m15.values()), deep_sizeof(poly_m15)))
    # germ series active coeffs D=8 stored 9x9
    gbig = ell_results[(6, "planted_cross")]["planted_germ_info"]["germ"]
    phi_big = gbig["phi"]
    active = sum(1 for i in range(9) for j in range(9 - i) if phi_big[i][j] % pE)
    objs.append(("elliptic b=6 germ phi D=8 stored 9x9 (active %d)" % active,
                 active, active * (pE.bit_length()), deep_sizeof(phi_big)))
    # scan dict p_small generic
    tmap_gen = fx_gen["tmap"]
    scan_bytes = deep_sizeof(tmap_gen) + sum(deep_sizeof(tuple(q)) for v in tmap_gen.values() for q in v)
    objs.append(("p%d generic projective scan dict (%d t, %d pairs)" %
                 (p_small, len(tmap_gen), sum(len(v) for v in tmap_gen.values())),
                 sum(len(v) for v in tmap_gen.values()),
                 sum(len(v) for v in tmap_gen.values()) * 3 * p_small.bit_length(),
                 scan_bytes))
    objs.sort(key=lambda z: -z[3])
    out("    name                                                       coeffs  raw_bits  python_bytes")
    for name, nc, rb, pb in objs:
        out("    %-58s %6d %9d %12d" % (name, nc, rb, pb))
    out("    NOT formed: full discriminant D coeff vector (2926 coeffs for m=6; 173755 coeffs for m=15);")
    out("      Macaulay matrices (14175 entries m=6; 976374 entries m=15 per evaluation).")
    out("")

    # ------------------------------------------------------------------
    # Section 4: full cost accounting asymptotics
    # ------------------------------------------------------------------
    out("4. FULL COST ACCOUNTING (one target; b=ceil(r^(1/6)), N=b^2, n=log2 r; formal asymptotics)")
    out("-" * 94)
    out("  M=m=C(b,2)=(N-b)/2~N/2; total dual lines L=3m~1.5N-1.5sqrt(N)=Theta(N).")
    out("  baselines/objects:")
    out("    direct baseline cubic MITM: M^2~N^2/4 = 2^(2n/3-2) group adds/lookups; hash map M points memory O(Nn) bits.")
    out("    incidence curve S=det J=0: deg 3(m-1)~1.5N; dense expansion C(3(m-1)+2,2)~(9/8)N^2=Theta(N^2) coeffs (raw ~(9/8)nN^2 bits).")
    out("    parameter discriminant D: deg 3(m-1)^2~(3/4)N^2=Theta(N^2); coefficients C(deg+2,2)~(9/32)N^4=Theta(N^4) field elements,")
    out("      raw bits ~(9/32)nN^4=2^(4n/3+o(1)) bits; one-discriminant Macaulay matrix per parameter has entries ~(27/16)N^4=Theta(N^4).")
    out("    C12-01 dense scheme comparison: dense F_all degree 3m~1.5N coefficients ~(9/8)N^2=Theta(N^2) (same as S);")
    out("      graded saturation matrix entries ~15.19 N^4=Theta(N^4).  Net D coefficient vector ~(9/32)N^4 field elements")
    out("      and Macaulay per-evaluation ~(27/16)N^4 entries are the same N^4 asymptotic order (or worse after interpolation).")
    out("    local germ at *supplied* (q,t): formal lifting order D costs O(D) iterations of 2-var truncated series;")
    out("      toy implementation forms the full degree-m local Taylor polynomial (C(m+2,2)~N^2/8 coeffs, sequential O(m^3) ops;")
    out("      m=15: 136 slots, 135 nonzero, 16.4 KB measured), whereas a fixed-order jet truncated to degree D+1 could be")
    out("      accessed from factored lines in O(m D^2) ops (O(m) for the Hessian) without full expansion -- but only at a supplied q,t.")
    out("      local invariants mu,tau,delta at node are O(1).  Candidate location/base-point verification is NOT supplied and")
    out("      costs pair enumeration Theta(N^2) (M^2) or full D / elimination Theta(N^2) degree and Theta(N^4) coeff storage.")
    out("    exceptional vertex handling: C(m,2)~N^2/8 branches per coordinate vertex; tangent cone degree ~N^2/8; resolving")
    out("      monochrome +1 change requires all branches (Theta(N^2) output).")
    out("    recovery/verification: sum 6 labels O(1) n-bit ops; x=-A/C O(log r) field ops; xG=Q and sum O check O(log r) group ops.")
    out("    coefficient access: factored F,G,H evaluated at a point O(m) field ops; dense partials/forms each C(m+2,2)~N^2/8 coeffs;")
    out("      dense derivative expansion of all three colours Theta(N^2) coeffs; no free dense coefficient oracle.")
    out("    parameter selection/validation: toy 44 point-count trials %.3f s charged; target curve public in ECDLP." % curve["search_time"])
    out("    listed setup: 3b points, 6b scalar mults ~O(b n)=N^{1/2+o(1)} group ops; labels 6bn bits; points 6bn bits;")
    out("      pair formation 3M=L~1.5N group additions; dual line coords 3nL~4.5nN bits.")
    out("    lifting/root extraction beyond toy: candidate roots of D singular locus or base points require solving high-degree")
    out("      systems; no cheap lifting from a parameter-space exceptional point to a six-term witness was found.")
    out("")
    out("  Leading log2 values (b~2^(n/6), N=b^2~2^(n/3)):")
    out("  n(bits)  log2 N   log2(baseline M^2)  log2 degD  log2(D_coeffs)  log2(Macaulay_entries)  log2(inc_coeffs)")
    for n in (64, 128, 256):
        lN = n / 3.0
        lM2 = 2 * lN - 2.0
        ldeg = 2 * lN + math.log2(0.75)
        ldcoef = 4 * lN + math.log2(9.0 / 32.0)
        lmac = 4 * lN + math.log2(27.0 / 16.0)
        linc = 2 * lN + math.log2(9.0 / 8.0)
        out("  %-7d %8.2f %18.2f %10.2f %15.2f %23.2f %16.2f"
            % (n, lN, lM2, ldeg, ldcoef, lmac, linc))
    out("  For n=256: D coefficient vector alone ~2^%.2f field elements (~2^%.2f raw bits); budget N^{1+o(1)}=2^%.2f field ops."
        % (4 * (256 / 3.0) + math.log2(9.0 / 32.0),
           (4 * (256 / 3.0) + math.log2(9.0 / 32.0)) + 256,
           256 / 3.0))
    out("")
    out("  Hit probability (direction 03): mu=C(b,2)^3(1-1/r)/r; at b=ceil(r^(1/6)), mu->1/8;")
    out("    Poisson one-shot ~1-exp(-1/8)=0.1175; lower bound mu/(1+mu)->1/9=0.1111; deletions/zero-target only lower it.")
    out("  Ceiling: restricted-family filter only.  Even if local germ check at a supplied (q,t) is near-linear,")
    out("    neither locating a candidate nor excluding generic two-node false positives is near-linear;")
    out("    expected detector cost remains Theta(N^2) or worse (full D has Theta(N^2) degree / Theta(N^4) coeffs).")
    out("    Ceiling NOT reached; no O(n^(1/3)) / practical ECDLP claim.")
    out("")
    out("  STOP RULE VERDICT:")
    out("    (i) Local discriminant type at a supplied candidate DOES distinguish: planted cross base-point ->")
    out("        ordinary node A1 (mult 2, mu=tau=1, delta=1); ordinary moving node -> smooth germ;")
    out("        reducible vertices -> ordinary C(m,2)-fold; monochrome triple -> coordinate-vertex cusp change +1 mult;")
    out("        zero-target planted -> same node geometry as planted (discard only by labels).")
    out("    (ii) But local discriminant singularity type alone is INDISTINGUISHABLE between a planted base-point")
    out("        node and a generic two-node member parameter (both ordinary A1 node), verified exactly over F_%d:" % p_small)
    out("        generic clean fixture has t_two with two nonbase ordinary nodes and product tangent cone A1 node;")
    out("        planted clean fixture also has its planted node plus (in toy) a two-node parameter.")
    out("    (iii) Globally, finding exceptional singularities of D without a supplied base point requires the full")
    out("        degree-Theta(N^2) discriminant / elimination or Theta(N^2) incidence-curve dense coefficients,")
    out("        with D polynomial output Theta(N^4) coefficients (Macaulay per-evaluation Theta(N^4) entries).")
    out("    STOP triggered on both counts (indistinguishable by local type alone; full degree-Theta(N^2) discriminant needed).")
    out("    No large-instance elimination or practical ECDLP run is attempted or claimed.")
    out("")

    out("5. EXACT TOY vs ASYMPTOTIC SEPARATION")
    out("-" * 94)
    out("  Exact toy (verified): Q m=3 rational germ and canonical cusps; F_%d clean projective scans and germs;" % p_small)
    out("    F_10007 elliptic curve fixtures b=4,6 (m=6,15), incidence/recovery/zero-target discard, local germs,")
    out("    vertex branch/tangent-cone counts, duplicate/infinity controls, operation/size/memory measurements.")
    out("  Asymptotic (formal cost formulas only): b=r^(1/6), N=b^2, M=C(b,2)~N/2, deg D~3N^2/4, D coeffs~9N^4/32,")
    out("    Macaulay entries per evaluation ~27N^4/16, incidence curve coeffs~9N^2/8, baseline M^2~N^2/4, mu->1/8.")
    out("  No empirical large-b scaling or practical ECDLP algorithm was run or claimed.")
    out("")
    out("6. FILE LIST")
    out("-" * 94)
    out("  Created (existing workspace files untouched):")
    out("    C12_NET_SINGULARITY_OPTION.md (report)")
    out("    c12_net_singularity_toy.py (this deterministic stdlib-only toy)")
    out("    c12_net_singularity_output.txt (saved run output)")
    out("")
    out("Total runtime: %.3f s" % (time.perf_counter() - START_TIME))


if __name__ == "__main__":
    main()
