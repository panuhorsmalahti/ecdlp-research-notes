#!/usr/bin/env python3
"""
c12_harmless_decoder_ambiguity_toy.py

Deterministic, exact, pure-stdlib diagnostics for CODEX_NEXT_IDEAS_12.md
C12-24: binary-field harmless decoder ambiguity.

Scope: binary-field secondary-track check only.  No O(n^(1/3)), sub-rho,
practical ECDLP, ordinary prime-field, or generic-curve claim is made.
All finite fields/matrices are tiny exact diagnostics; the s=8 and s=16
fixtures violate the paper theorem margins (s >= 32 d and s >= 8d+8).

Sections:
  0. Statement of the exact linear ratio-preservation criterion and labels.
  1. Exact toy fixtures and baseline kernel/ratio data.
  2. Destructive weight-47/48 examples:
       E13 trace48 (weight 47), E16 trace48 (weight 48),
       E16 F2union48 (weight 48), E13 F2union48 (weight 48).
  3. Changed-exponent cases:
       E13 trace62 (main, xrec=4790), E16 F2union80 (xrec=30326),
       s=8 x=755 E11 (xrec=1690), s=8 x=1195 triple (safe control).
  4. Exceptional zeros, common-factor perturbed pairs, H changes,
     normalization checks, poles/gcd.
  5. Verification, cost accounting, stopping verdict.

Run from workspace:
    python c12_harmless_decoder_ambiguity_toy.py > c12_harmless_decoder_ambiguity_output.txt
"""

import time
import math
from collections import Counter

T0 = time.time()

# ---------------------------------------------------------------------------
# Cost / accounting counters
# ---------------------------------------------------------------------------

COST = Counter()

def bump(key, val=1):
    COST[key] += val

# ---------------------------------------------------------------------------
# Finite field GF(2^m), polynomial basis, exp/log tables (exact)
# ---------------------------------------------------------------------------

class GF2m:
    def __init__(self, m, poly):
        self.m = m
        self.poly = poly
        self.q = 1 << m
        self.order = self.q - 1
        q = self.q
        exp = [0] * (2 * self.order)
        log = [0] * q
        x = 1
        for i in range(self.order):
            exp[i] = x
            log[x] = i
            x = self._mul_slow(x, 2)
            if x == 1 and i != self.order - 1:
                raise ValueError("polynomial does not have full period")
        if x != 1:
            raise ValueError("primitive polynomial check failed")
        for i in range(self.order, 2 * self.order):
            exp[i] = exp[i - self.order]
        self.exp = exp
        self.log = log

    def _mul_slow(self, a, b):
        r = 0
        q = self.q
        while b:
            if b & 1:
                r ^= a
            b >>= 1
            a <<= 1
            if a & q:
                a ^= self.poly
        return r

    def mul(self, a, b):
        if a == 0 or b == 0:
            return 0
        bump("field_muls")
        return self.exp[self.log[a] + self.log[b]]

    def inv(self, a):
        if a == 0:
            raise ZeroDivisionError
        bump("field_invs")
        return self.exp[(self.order - self.log[a]) % self.order]

    def div(self, a, b):
        if b == 0:
            raise ZeroDivisionError
        if a == 0:
            return 0
        return self.mul(a, self.inv(b))

    def pow(self, a, e):
        bump("field_pows")
        if e == 0:
            return 1
        if a == 0:
            return 0
        return self.exp[(self.log[a] * e) % self.order]

    def add(self, a, b):
        return a ^ b


def trace_subfield_k(z, gf, kdeg):
    """Tr_{F_{2^kdeg}/F_2}(z), for z in the subfield."""
    if z == 0:
        return 0
    l = gf.log[z]
    acc = 0
    order = gf.order
    for i in range(kdeg):
        acc ^= gf.exp[(l * (1 << i)) % order]
    return acc


# ---------------------------------------------------------------------------
# Polynomial utilities (low-to-high coefficient lists, coefficients in J)
# ---------------------------------------------------------------------------

def trim(p):
    p = list(p)
    if not p:
        return [0]
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return p


def poly_mul(a, b, gf):
    bump("poly_mul_calls")
    bump("poly_mul_len_products", len(a) * len(b))
    out = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                if bj:
                    out[i + j] ^= gf.mul(ai, bj)
                    bump("poly_mul_nonzero_ops")
    return trim(out)


def poly_eval(p, x, gf):
    acc = 0
    for c in reversed(p):
        acc = gf.mul(acc, x) ^ c
    return acc


def poly_divmod(a, b, gf):
    """Exact polynomial division over J; returns (quotient, remainder)."""
    bump("poly_divmod_calls")
    a = trim(a)
    b = trim(b)
    if len(b) == 1 and b[0] == 0:
        raise ZeroDivisionError("polynomial division by zero")
    if len(a) < len(b):
        return [0], a
    q = [0] * (len(a) - len(b) + 1)
    inv_lead = gf.inv(b[-1])
    while len(a) >= len(b) and not (len(a) == 1 and a[0] == 0):
        shift = len(a) - len(b)
        factor = gf.mul(a[-1], inv_lead)
        q[shift] = factor
        bump("poly_divmod_steps")
        for j, c in enumerate(b):
            if c:
                a[shift + j] ^= gf.mul(factor, c)
        a = trim(a)
    return trim(q), trim(a)


def poly_gcd(a, b, gf):
    bump("poly_gcd_calls")
    a = trim(a)
    b = trim(b)
    bump("poly_gcd_input_degree_sum", (len(a) - 1) + (len(b) - 1))
    while not (len(b) == 1 and b[0] == 0):
        _, r = poly_divmod(a, b, gf)
        a, b = b, r
        bump("poly_gcd_euclid_steps")
    if not (len(a) == 1 and a[0] == 0):
        inv = gf.inv(a[-1])
        a = [gf.mul(c, inv) for c in a]
    return trim(a)


def D_of_s(Dp, s):
    """Return D(z^s) as a polynomial in z from D(T)."""
    out = [0] * ((len(Dp) - 1) * s + 1)
    for j, c in enumerate(Dp):
        if c:
            out[j * s] = c
    return trim(out)


def cross_poly(A, Dp, dA, dDp, s, gf):
    """
    Cross product A(z)*dD(z^s) - D(z^s)*dA(z) in char 2 (minus = plus).
    Base pair is (Dp, A); perturbation is (dDp, dA).
    """
    bump("cross_vector_evals")
    p1 = poly_mul(A, D_of_s(dDp, s), gf)
    p2 = poly_mul(D_of_s(Dp, s), dA, gf)
    L = max(len(p1), len(p2))
    p1 = p1 + [0] * (L - len(p1))
    p2 = p2 + [0] * (L - len(p2))
    out = [x ^ y for x, y in zip(p1, p2)]
    return trim(out)


def poly_deg(p):
    p = trim(p)
    if len(p) == 1 and p[0] == 0:
        return -1
    return len(p) - 1


def poly_nnz(p):
    return sum(1 for c in p if c)


# ---------------------------------------------------------------------------
# Exact linear algebra over GF(2^m)
# ---------------------------------------------------------------------------

def _rank_core(rows, ncols, gf):
    A = [r[:] for r in rows]
    m = len(A)
    if m == 0 or ncols == 0:
        return 0
    exp = gf.exp
    log = gf.log
    order = gf.order
    row = 0
    for col in range(ncols):
        pr = -1
        for rr in range(row, m):
            if A[rr][col]:
                pr = rr
                break
        if pr < 0:
            continue
        if pr != row:
            A[row], A[pr] = A[pr], A[row]
        piv = A[row][col]
        if piv != 1:
            iv = exp[(order - log[piv]) % order]
            rrow = A[row]
            for j in range(col, ncols):
                v = rrow[j]
                if v:
                    rrow[j] = exp[log[v] + log[iv]]
        prow = A[row]
        for rr in range(row + 1, m):
            factor = A[rr][col]
            if factor:
                lf = log[factor]
                rrow = A[rr]
                rrow[col] = 0
                for j in range(col + 1, ncols):
                    pv = prow[j]
                    if pv:
                        rrow[j] ^= exp[lf + log[pv]]
        row += 1
        if row >= m:
            break
    return row


def rank_matrix(rows, ncols, gf, tag="rank_matrix"):
    bump(tag + "_calls")
    bump(tag + "_cells", len(rows) * ncols)
    return _rank_core(rows, ncols, gf)


def nullspace(rows, ncols, gf):
    """RREF nullspace basis; rows is a list of length-ncols lists."""
    bump("nullspace_calls")
    bump("nullspace_cells", len(rows) * ncols)
    A = [r[:] for r in rows]
    m = len(A)
    row = 0
    pivots = []
    exp = gf.exp
    log = gf.log
    order = gf.order
    for col in range(ncols):
        pr = -1
        for rr in range(row, m):
            if A[rr][col]:
                pr = rr
                break
        if pr < 0:
            continue
        A[row], A[pr] = A[pr], A[row]
        piv = A[row][col]
        if piv != 1:
            iv = exp[(order - log[piv]) % order]
            rrow = A[row]
            for j in range(col, ncols):
                v = rrow[j]
                if v:
                    rrow[j] = exp[log[v] + log[iv]]
        prow = A[row]
        for rr in range(m):
            if rr != row and A[rr][col]:
                f = A[rr][col]
                lf = log[f]
                rrow = A[rr]
                rrow[col] = 0
                for j in range(col + 1, ncols):
                    pv = prow[j]
                    if pv:
                        rrow[j] ^= exp[lf + log[pv]]
        pivots.append(col)
        row += 1
        if row >= m:
            break
    pivset = set(pivots)
    free = [c for c in range(ncols) if c not in pivset]
    basis = []
    for fc in free:
        v = [0] * ncols
        v[fc] = 1
        for ri, pc in enumerate(pivots):
            if A[ri][fc]:
                v[pc] = A[ri][fc]
        basis.append(v)
    return basis, row, pivots


def solve_min_degree(rows, rhs, ncols, gf):
    """Column-order pivoting; free variables zero (A columns first, D incr.)."""
    bump("solve_calls")
    bump("solve_cells", len(rows) * ncols)
    bump("solve_row_equations", len(rows) * ncols)
    m = len(rows)
    A = [rows[i][:] + [rhs[i]] for i in range(m)]
    pivots = []
    row = 0
    exp = gf.exp
    log = gf.log
    order = gf.order
    for col in range(ncols):
        pr = -1
        for rr in range(row, m):
            if A[rr][col]:
                pr = rr
                break
        if pr < 0:
            continue
        if pr != row:
            A[row], A[pr] = A[pr], A[row]
        piv = A[row][col]
        if piv != 1:
            inv = exp[(order - log[piv]) % order]
            rrow = A[row]
            for j in range(col, ncols + 1):
                v = rrow[j]
                rrow[j] = exp[log[v] + log[inv]] if v else 0
        prow = A[row]
        for rr in range(row + 1, m):
            factor = A[rr][col]
            if factor:
                lf = log[factor]
                rrow = A[rr]
                rrow[col] = 0
                for j in range(col + 1, ncols + 1):
                    pv = prow[j]
                    if pv:
                        rrow[j] ^= exp[lf + log[pv]]
        pivots.append(col)
        row += 1
        if row >= m:
            break
    for rr in range(row, m):
        if A[rr][ncols]:
            return False, None, row, pivots
    sol = [0] * ncols
    for rr in range(row - 1, -1, -1):
        pc = pivots[rr]
        val = A[rr][ncols]
        rowv = A[rr]
        for j in range(pc + 1, ncols):
            if rowv[j] and sol[j]:
                val ^= exp[log[rowv[j]] + log[sol[j]]]
        sol[pc] = val
    return True, sol, row, pivots


def root_order(poly, root, gf):
    """Multiplicity of root in poly (low-to-high coefficient list)."""
    bump("root_order_calls")
    c = trim(poly)
    if len(c) == 1 and c[0] == 0:
        return None
    mult = 0
    while len(c) > 1:
        n = len(c) - 1
        q = [0] * n
        rem = c[-1]
        for i in range(n - 1, -1, -1):
            q[i] = rem
            rem = c[i] ^ gf.mul(root, rem)
        bump("root_order_divisions")
        if rem != 0:
            break
        mult += 1
        c = trim(q)
    return mult


# ---------------------------------------------------------------------------
# Trace-subset toy setup and normalized interpolation system
# ---------------------------------------------------------------------------

def setup_trace_instance(m, poly, s, d, kdeg, qpar, beta=2, c=1, eta=0):
    J = GF2m(m, poly)
    k_elems = [z for z in range(J.q) if J.pow(z, qpar) == z]
    assert len(k_elems) == qpar
    Omega = []
    for z in k_elems:
        if z == 0:
            continue
        if c == 1:
            w = J.add(z, J.inv(z))
        else:
            w = J.add(J.mul(z, c), J.inv(z))
        tr = trace_subfield_k(w, J, kdeg)
        if (eta ^ tr) == 1:
            Omega.append(z)
    assert beta not in k_elems
    beta_i = [beta, J.pow(beta, qpar)]
    assert beta_i[0] != beta_i[1]
    inv_beta_i = [J.inv(beta_i[0]), J.inv(beta_i[1])]
    root_D = [J.pow(inv_beta_i[0], s), J.pow(inv_beta_i[1], s)]
    root_A = inv_beta_i[:]
    for r in root_D + root_A:
        assert r not in k_elems
    ds = d * s
    N = qpar ** d - 1
    assert N == J.order
    return {
        "J": J, "m": m, "poly": poly, "s": s, "d": d, "qpar": qpar,
        "kdeg": kdeg, "k_elems": k_elems, "Omega": Omega,
        "c": c, "eta": eta, "beta": beta, "beta_i": beta_i,
        "root_D": root_D, "root_A": root_A, "ds": ds, "N": N,
        "e0": 4 * d + 4, "C": 2 * ds + 1, "n": len(Omega),
    }


def digits_of(toy, x):
    digits = []
    xx = x
    q = toy["qpar"]
    s = toy["s"]
    for _ in range(toy["d"]):
        xi = xx % q
        xx //= q
        digits.append((xi // s, xi % s))
    return digits


def set_planted(toy, x, lam):
    toy["x_plant"] = x
    toy["lam"] = lam
    toy["digits"] = digits_of(toy, x)
    return toy


def table_values(toy, x, lam, zs):
    J = toy["J"]
    beta = toy["beta"]
    vals = []
    for z in zs:
        base = J.add(1, J.mul(beta, z))
        vals.append(J.mul(lam, J.pow(base, x)))
    return vals


def build_normalized_system(toy, zs, Rvals, Ddeg=None, Adeg=None):
    """Rows [R(z) z^j (j=0..Adeg) | z^{s j} (j=1..Ddeg)], rhs=1."""
    if Ddeg is None:
        Ddeg = toy["ds"]
    if Adeg is None:
        Adeg = toy["ds"]
    J = toy["J"]
    s = toy["s"]
    rows = []
    rhs = []
    for z, Rz in zip(zs, Rvals):
        z_s = J.pow(z, s)
        zp = [1]
        for _ in range(Adeg):
            zp.append(J.mul(zp[-1], z))
        zsp = [1]
        for _ in range(Ddeg):
            zsp.append(J.mul(zsp[-1], z_s))
        row = [J.mul(Rz, zp[j]) for j in range(Adeg + 1)]
        row += [zsp[j] for j in range(1, Ddeg + 1)]
        rows.append(row)
        rhs.append(1)
    bump("matrix_builds")
    bump("matrix_entries", len(zs) * (Adeg + 1 + Ddeg))
    return rows, rhs


def get_dual(toy, x, lam):
    J = toy["J"]
    Omega = toy["Omega"]
    n = toy["n"]
    C = toy["C"]
    Rv = table_values(toy, x, lam, Omega)
    rows, _ = build_normalized_system(toy, Omega, Rv)
    rank = rank_matrix(rows, C, J, tag="dual_rank")
    MT = [[rows[i][j] for i in range(n)] for j in range(C)]
    Hbasis, hrank, _ = nullspace(MT, n, J)
    assert hrank == rank
    assert len(Hbasis) == n - rank
    Hcols = [[Hbasis[r][i] for r in range(len(Hbasis))] for i in range(n)]
    return rank, Hcols, rows, Rv, Hbasis


def matvec_rows(rows, v, gf):
    out = []
    exp = gf.exp
    log = gf.log
    for r in rows:
        acc = 0
        for a, b in zip(r, v):
            if a and b:
                acc ^= exp[log[a] + log[b]]
        out.append(acc)
    return out


def vec_weight_nonzero(vec):
    return sum(1 for c in vec if c)


def explicit_difference(toy, x, lam, E_indices, rank_full, rows_full=None):
    """Extract a minimum-weight nonzero difference supported in E (dim<=2 residual)."""
    J = toy["J"]
    Omega = toy["Omega"]
    n = toy["n"]
    C = toy["C"]
    ds = toy["ds"]
    Eset = set(E_indices)
    if rows_full is None:
        Rv = table_values(toy, x, lam, Omega)
        rows_full, _ = build_normalized_system(toy, Omega, Rv)
    zs = [Omega[i] for i in range(n) if i not in Eset]
    Rs = [table_values(toy, x, lam, [z])[0] for z in zs]
    rows_S, _ = build_normalized_system(toy, zs, Rs)
    nsb, rank_S, _ = nullspace(rows_S, C, J)
    ker_dim = len(nsb)
    drop = rank_full - rank_S
    pairs = []
    zero_res = 0
    for v in nsb:
        res = matvec_rows(rows_full, v, J)
        if any(res):
            pairs.append((v, res))
        else:
            zero_res += 1
    assert len(pairs) >= 1
    indep = []
    for v, res in pairs:
        if not indep:
            indep.append((v, res))
        else:
            trial = [r for _, r in indep] + [res]
            rr = _rank_core(trial, n, J)
            bump("explicit_indep_rank_calls")
            if rr > len(indep):
                indep.append((v, res))
    assert len(indep) <= max(drop, 1)
    if len(indep) == 1:
        v_best, res_best = indep[0]
    elif len(indep) == 2:
        v1, r1 = indep[0]
        v2, r2 = indep[1]
        alphas = [0]
        for i in range(n):
            if r1[i] and r2[i]:
                alphas.append(J.div(r1[i], r2[i]))
        seen = set()
        best = None
        for al in alphas:
            if al in seen:
                continue
            seen.add(al)
            r = [r1[i] ^ (J.mul(al, r2[i]) if al else 0) for i in range(n)]
            w = vec_weight_nonzero(r)
            bump("explicit_minweight_scans")
            if best is None or w < best[0]:
                v = [v1[i] ^ (J.mul(al, v2[i]) if al else 0) for i in range(C)]
                best = (w, v, r, al)
        _, v_best, res_best, _ = best
    else:
        v_best, res_best = min(indep, key=lambda p: vec_weight_nonzero(p[1]))
    support = [i for i in range(n) if res_best[i] != 0]
    assert all(i in Eset for i in support)
    assert all(res_best[i] == 0 for i in range(n) if i not in Eset)
    Acoef = v_best[:ds + 1]
    Dcoef = [0] + v_best[ds + 1:]
    ok_rows_S = all(rr == 0 for rr in matvec_rows(rows_S, v_best, J))
    bump("verification_checks", 2)
    assert ok_rows_S
    return {
        "E": list(E_indices), "rank_S": rank_S, "rank_drop": drop,
        "ker_dim_S": ker_dim, "nullity_S": C - rank_S,
        "ker_basis_zero_residual": zero_res, "residual_dim": len(indep),
        "weight": len(support), "support": support, "v": v_best,
        "degA": poly_deg(Acoef), "degD": poly_deg(Dcoef),
        "rows_S_zero_verified": ok_rows_S,
    }


def table_subgroup_order(toy, S_indices, N):
    """Order of subgroup of J^x generated by (1+beta z)/(1+beta z0), z in S."""
    J = toy["J"]
    Omega = toy["Omega"]
    bump("table_subgroup_checks")
    bump("table_subgroup_elements", len(S_indices))
    if not S_indices:
        return 0
    z0 = Omega[S_indices[0]]
    base = J.add(1, J.mul(toy["beta"], z0))
    g = N
    for idx in S_indices[1:]:
        z = Omega[idx]
        ratio = J.div(J.add(1, J.mul(toy["beta"], z)), base)
        g = math.gcd(g, J.log[ratio])
        bump("table_subgroup_gcds")
    return N // g


# ---------------------------------------------------------------------------
# Ratio-preservation machinery
# ---------------------------------------------------------------------------

def ratio_map_data(Dp, A, toy, Mrows=None):
    """
    Build the linear map v |-> A(z)*dD(z^s) - D(z^s)*dA(z) on V
    (columns A_0..A_ds, D_1..D_ds), compute its rank and kernel dimension,
    and optionally dim(ker Mrows intersect ker Lambda).
    """
    J = toy["J"]
    s = toy["s"]
    ds = toy["ds"]
    C = toy["C"]
    maxdeg = ds * s + ds
    L = [[0] * C for _ in range(maxdeg + 1)]
    bump("cross_map_builds")
    bump("cross_map_cells", (maxdeg + 1) * C)
    Ds = D_of_s(Dp, s)
    # columns 0..ds: dA = z^j -> D(z^s)*z^j
    for j in range(ds + 1):
        for i, c in enumerate(Ds):
            if c:
                L[i + j][j] ^= c
                bump("cross_map_nonzero_entries")
    # columns ds+1..ds+ds: dD = T^k -> A(z)*z^{s k}
    for k in range(1, ds + 1):
        col = ds + k
        for i, c in enumerate(A):
            if c:
                L[i + s * k][col] ^= c
                bump("cross_map_nonzero_entries")
    rL = rank_matrix(L, C, J, tag="cross_rank")
    Kdim = C - rL
    inter = None
    rcomb = None
    if Mrows is not None:
        rcomb = rank_matrix(Mrows + L, C, J, tag="cross_intersection_rank")
        inter = C - rcomb
    return {
        "maxdeg": maxdeg, "rank": rL, "Kdim": Kdim,
        "rank_combined": rcomb, "intersection_dim": inter,
        "L": L,
    }


def basis_ratio_info(kernel_basis, Dp, A, toy):
    J = toy["J"]
    s = toy["s"]
    ds = toy["ds"]
    out = []
    for kk, v in enumerate(kernel_basis):
        dA = trim(v[:ds + 1])
        dDp = trim([0] + v[ds + 1:])
        cp = cross_poly(A, Dp, dA, dDp, s, J)
        out.append({
            "k": kk, "degD": poly_deg(dDp), "degA": poly_deg(dA),
            "pres": (len(cp) == 1 and cp[0] == 0),
            "cross_nnz": poly_nnz(cp), "cross_deg": poly_deg(cp),
        })
    return out


def pole_data(Dp, A, toy):
    J = toy["J"]
    s = toy["s"]
    Ds = D_of_s(Dp, s)
    g = poly_gcd(Ds, A, J)
    M, rem = poly_divmod(A, g, J)
    assert len(rem) == 1 and rem[0] == 0
    return {
        "gcd_deg": poly_deg(g), "gcd_is_const": poly_deg(g) == 0,
        "reduced_den_deg": poly_deg(M), "Ds_deg": poly_deg(Ds),
        "A_deg": poly_deg(A),
    }


def norm_check(Dp, label=""):
    bump("normalization_checks")
    ok = (len(Dp) > 0 and Dp[0] == 1)
    assert ok, "normalization D(0)=1 failed: " + label
    return ok


def trim_list(p, length):
    p = list(p) + [0] * max(0, length - len(p))
    return p[:length]


def solution_vector(A, Dp, toy):
    ds = toy["ds"]
    Acoef = list(A) + [0] * (ds + 1 - len(A))
    Dcoef = list(Dp) + [0] * (ds + 1 - len(Dp))
    return Acoef[:ds + 1] + Dcoef[1:ds + 1]


# ---------------------------------------------------------------------------
# Decoder replay and propagation
# ---------------------------------------------------------------------------

def round2_with_H(toy, x, lam, E, H, label=""):
    """Run only the second interpolation with given H; returns full details."""
    J = toy["J"]
    s = toy["s"]
    d = toy["d"]
    qpar = toy["qpar"]
    ds = toy["ds"]
    N = toy["N"]
    Omega = toy["Omega"]
    n = toy["n"]
    C = toy["C"]
    Eset = set(E)
    Rfull = table_values(toy, x, lam, Omega)
    zs = [Omega[i] for i in range(n) if i not in Eset]
    Rs = [Rfull[i] for i in range(n) if i not in Eset]
    R2 = []
    for z, Rz in zip(zs, Rs):
        base = J.add(1, J.mul(toy["beta"], z))
        R2.append(J.mul(Rz, J.pow(base, H)))
    bump("final_power_rows", len(zs))
    bump("final_power_bits", len(zs) * max(1, H.bit_length()))
    bump("final_power_model_muls",
         (3 * len(zs) * max(1, H.bit_length()) + 1) // 2)
    rows2, rhs2 = build_normalized_system(toy, zs, R2)
    ok2, sol2, rank2, _ = solve_min_degree(rows2, rhs2, C, J)
    D2 = trim([1] + sol2[ds + 1:]) if ok2 else [1]
    A2 = trim(sol2[:ds + 1]) if ok2 else [0]
    norm_check(D2, label + " round2")
    nu2 = [root_order(D2, toy["root_D"][i], J) for i in range(d)]
    mu2 = [root_order(A2, toy["root_A"][i], J) for i in range(d)]
    ap = [nu2[i] - 1 for i in range(d)]
    bp = [s - mu2[i] for i in range(d)]
    inrange = all(0 <= ap[i] < s and 0 <= bp[i] < s for i in range(d))
    xprime = sum((s * ap[i] + bp[i]) * (qpar ** i) for i in range(d))
    xrec = (xprime - H) % N
    return {
        "ok": ok2, "sol": sol2, "rank": rank2, "rows": rows2, "zs": zs, "Rs": Rs,
        "R2": R2, "D2": D2, "A2": A2, "nu2": nu2, "mu2": mu2,
        "ap": ap, "bp": bp, "inrange": inrange, "xprime": xprime,
        "xrec": xrec, "recovered": bool(ok2 and inrange and xrec == x),
        "H": H,
    }


def decode_replay(toy, x, lam, E, label="", compute_ratio=True):
    """Full two-round min-degree decoder replay with exact kernel/ratio data."""
    bump("decoder_calls")
    J = toy["J"]
    s = toy["s"]
    d = toy["d"]
    qpar = toy["qpar"]
    ds = toy["ds"]
    N = toy["N"]
    Omega = toy["Omega"]
    n = toy["n"]
    C = toy["C"]
    Eset = set(E)
    Rfull = table_values(toy, x, lam, Omega)
    zs = [Omega[i] for i in range(n) if i not in Eset]
    Rs = [Rfull[i] for i in range(n) if i not in Eset]
    rows1, rhs1 = build_normalized_system(toy, zs, Rs)
    ok1, sol1, rank1, _ = solve_min_degree(rows1, rhs1, C, J)
    assert ok1
    D1 = trim([1] + sol1[ds + 1:])
    A1 = trim(sol1[:ds + 1])
    norm_check(D1, label + " round1")
    kernel1, rank1b, _ = nullspace(rows1, C, J)
    assert rank1 == rank1b
    bump("kernel_basis_calls")
    bump("kernel_basis_cells", len(rows1) * C)
    bump("kernel_basis_vectors", len(kernel1))
    raw_info = {
        "rank": rank1, "nullity": C - rank1, "D": D1, "A": A1,
        "degD": poly_deg(D1), "degA": poly_deg(A1),
        "kernel_basis": kernel1,
        "basis_info": basis_ratio_info(kernel1, D1, A1, toy) if compute_ratio else None,
        "poles": pole_data(D1, A1, toy),
    }
    if compute_ratio:
        raw_info["ratio_map"] = ratio_map_data(D1, A1, toy, rows1)
    nu = [root_order(D1, toy["root_D"][i], J) for i in range(d)]
    mu = [root_order(A1, toy["root_A"][i], J) for i in range(d)]
    H = 0
    qpow = 1
    for i in range(d):
        ui = (s // 2 - nu[i]) % s
        vi = (s // 2 + mu[i] + 1) % s
        H += (s * ui + vi) * qpow
        qpow *= qpar
    r2 = round2_with_H(toy, x, lam, E, H, label=label)
    rows2 = r2["rows"]
    kernel2, rank2b, _ = nullspace(rows2, C, J)
    assert r2["rank"] == rank2b
    bump("kernel_basis_calls")
    bump("kernel_basis_cells", len(rows2) * C)
    bump("kernel_basis_vectors", len(kernel2))
    shifted_info = {
        "rank": r2["rank"], "nullity": C - r2["rank"],
        "D": r2["D2"], "A": r2["A2"],
        "degD": poly_deg(r2["D2"]), "degA": poly_deg(r2["A2"]),
        "kernel_basis": kernel2,
        "basis_info": basis_ratio_info(kernel2, r2["D2"], r2["A2"], toy)
        if compute_ratio else None,
        "poles": pole_data(r2["D2"], r2["A2"], toy),
    }
    if compute_ratio:
        shifted_info["ratio_map"] = ratio_map_data(r2["D2"], r2["A2"], toy, rows2)
    return {
        "label": label, "E": list(E), "sizeE": len(E), "surviving": len(zs),
        "raw": raw_info, "shifted": shifted_info,
        "nu": nu, "mu": mu, "H": H, "round2": r2,
        "xrec": r2["xrec"], "recovered": r2["recovered"],
        "rank1": rank1, "rank2": r2["rank"], "nullity1": C - rank1,
        "nullity2": C - r2["rank"], "degD1": poly_deg(D1),
        "degA1": poly_deg(A1), "degD2": poly_deg(r2["D2"]),
        "degA2": poly_deg(r2["A2"]), "nu2": r2["nu2"], "mu2": r2["mu2"],
        "ap": r2["ap"], "bp": r2["bp"], "inrange": r2["inrange"],
        "xprime": r2["xprime"], "zs": zs, "Rs": Rs,
    }


def canon_pair(toy, x, lam):
    J = toy["J"]
    s = toy["s"]
    betas = toy["beta_i"]
    dig = digits_of(toy, x)
    a = [dig[i][0] for i in range(toy["d"])]
    b = [dig[i][1] for i in range(toy["d"])]
    D = [1]
    for i in range(toy["d"]):
        gi = [1, J.pow(betas[i], s)]
        for _ in range(a[i] + 1):
            D = poly_mul(D, gi, J)
    A = [J.inv(lam)]
    for i in range(toy["d"]):
        fi = [1, betas[i]]
        for _ in range(s - b[i]):
            A = poly_mul(A, fi, J)
    return trim(D), trim(A)


def orbits_and_trace_sets(toy):
    J = toy["J"]
    Omega = toy["Omega"]
    n = toy["n"]
    s = toy["s"]
    smap = [Omega.index(J.pow(z, s)) for z in Omega]
    seen = set()
    forbs = []
    for i, z in enumerate(Omega):
        if i in seen:
            continue
        orb = []
        y = z
        while True:
            jj = Omega.index(y)
            orb.append(jj)
            seen.add(jj)
            y = J.pow(y, 2)
            if y == z:
                break
        forbs.append(tuple(sorted(orb)))
    def tr(z):
        return trace_subfield_k(z, J, toy["kdeg"])
    trace_sets = []
    size48 = []
    for a in toy["k_elems"][1:]:
        for b in (0, 1):
            E = tuple(i for i, z in enumerate(Omega)
                      if tr(J.mul(a, z)) == b)
            if E:
                trace_sets.append((a, b, E))
                if len(E) == 48:
                    size48.append((a, b, E))
    return smap, forbs, trace_sets, size48


# ---------------------------------------------------------------------------
# Section 0: formal setup and claim labels
# ---------------------------------------------------------------------------

def section0_formal():
    print("c12_harmless_decoder_ambiguity_toy.py -- deterministic exact toy diagnostics")
    print("C12-24 binary-field secondary-track check only.")
    print("No O(n^(1/3)), sub-rho, practical ECDLP, prime-field, or generic-curve claim.")
    print("All fixtures are tiny exact field diagnostics; s=8,16 violate theorem margins.")
    print("Labels: PROVEN = exact algebraic statement; TOY = tiny exact fixture; STOP = stopping verdict.")
    print()
    print("=" * 78)
    print("SECTION 0. RECOVERED RATIO, CROSS-PRODUCT SUBSPACE, AND ROOT ORDERS")
    print("=" * 78)
    lines = [
        "PROVEN setup.  For a puncture E subset Omega put I = Omega \\ E and let",
        "R: I -> J be the surviving table values.  V = { (D,A) in J[T]^2 :",
        "deg D, deg A <= ds, D(0)=0 }, C = 2ds+1.  The normalized solutions",
        "(D,A) of D(z^s) = R(z) A(z) on I, D(0)=1, form an affine translate",
        "p0 + ker M_I, where p0=(D*,A*) is any normalized solution.",
        "For a normalized solution p=(D,A) define the recovered rational function",
        "  R_p(z) = D(z^s) / A(z)  in J(z).",
        "In the prompt notation A/B this means numerator A = D(z^s), denominator",
        "B = A(z); perturbations dA = dD(z^s), dB = dA(z).  The pair is not",
        "assumed coprime; common zeros are exceptional zeros and are cancelled",
        "in J(z).  'Wherever defined' below means equality in the function field J(z).",
        "",
        "PROVEN Lemma 1 (linear ratio-preservation subspace).  For p=(D,A) and",
        "v=(dD,dA) in V, the perturbed normalized pair p+v has R_{p+v}=R_p in J(z) iff",
        "  C_p(v)(z) := A(z) dD(z^s) - D(z^s) dA(z) = 0  in J[z]",
        "  (in characteristic two minus equals plus).  Equivalently",
        "  B*dA - A*dB = 0  with A=D(z^s), B=A(z).  This is the pullback of",
        "  the linear map Lambda_p : V -> J[z] of finite degree bound",
        "  deg C_p(v) <= ds^2 + ds (544 for d=2,s=16; 272 for d=2,s=8).",
        "Hence K_ratio(p) := ker Lambda_p is a J-linear subspace of V of",
        "dimension C - rank(Lambda_p).  If p' has the same ratio as p, then",
        "K_ratio(p')=K_ratio(p) (the condition depends only on the ratio).",
        "PROVEN gcd form: write D~(z)=D(z^s), g=gcd(D~,A), N=D~/g, M=A/g;",
        "then every same-ratio normalized pair has D~'=N H, A'=M H for one",
        "H in J[z] with N H in J[z^s] and deg bounds, and H(0)=1/N(0).",
        "",
        "PROVEN Lemma 2 (root orders, exceptional zeros).  At every nonzero",
        "xi with ord_xi(A) or ord_xi(D~) nonzero, equality of ratios gives",
        "s*Delta(nu_i) = Delta(mu_i) at xi=beta_i^{-1} (and xi=beta_i^{-s}),",
        "where nu_i=ord_{beta_i^{-s}} D, mu_i=ord_{beta_i^{-1}} A.  Thus the",
        "ratio root multiplicity x_i := s*nu_i - mu_i is invariant, but the",
        "split (nu_i,mu_i) may shift by (k, s*k) through a common factor that",
        "vanishes at beta_i^{-1}.  The first-round wrap",
        "  u_i=[s/2-nu_i]_s,  v_i=[s/2+mu_i+1]_s,  H=sum (s u_i+v_i) q^i",
        "is NOT fixed by the ratio alone: v_i is invariant under mu_i->mu_i+s*k,",
        "but u_i changes by -k mod s, so H can change by multiples of s q^i.",
        "Common zeros of numerator and denominator are exceptional zeros: the",
        "pointwise cross product is 0/0 there (0=0), although the polynomial",
        "cross product is identically zero.  This matters at sample points and",
        "at decoder roots beta_i^{-1}; see Section 4.",
        "",
        "TOY scope.  Sections 1-4 evaluate the above exactly in two tiny trace",
        "instances: s=8, d=2, q=64, J=F_{2^12}; and s=16, d=2, q=256, J=F_{2^16}.",
        "Both violate the preprint theorem margins (s>=32d, s>=8d+8).  All",
        "numerical decoder conclusions are TOY diagnostics, not theorem-parameter",
        "or asymptotic claims; no CONJECTURE about theorem parameters is asserted.",
    ]
    for ln in lines:
        print(ln)
    return True


# ---------------------------------------------------------------------------
# Section 1 & 2: toy baseline and destructive weight-47/48 replays
# ---------------------------------------------------------------------------

def print_basis_info(prefix, info):
    s = " ".join(
        "(k=%d,degD=%d,degA=%d,pres=%s,nnz=%d,maxdeg=%d)" %
        (b["k"], b["degD"], b["degA"], b["pres"], b["cross_nnz"], b["cross_deg"])
        for b in info
    )
    print(prefix + s)


def report_decode(toy, res, label, assert_expect=None):
    raw = res["raw"]
    sh = res["shifted"]
    print("  %s: |E|=%d surviving=%d" % (label, res["sizeE"], res["surviving"]))
    print("    round1: rank=%d nullity=%d degD1=%d degA1=%d D1(0)=1" %
          (res["rank1"], res["nullity1"], res["degD1"], res["degA1"]))
    print("      raw kernel dim=%d ratio-pres basis count=%d" %
          (len(raw["kernel_basis"]), sum(1 for b in raw["basis_info"] if b["pres"])))
    print_basis_info("      raw basis (k,degD,degA,pres,nnz,maxdeg): ",
                     raw["basis_info"])
    rm1 = raw["ratio_map"]
    print("      raw K_ratio dim=%d  raw kernel/ratio intersection dim=%d  (rankL=%d)" %
          (rm1["Kdim"], rm1["intersection_dim"], rm1["rank"]))
    print("      raw poles: gcd_deg=%d reduced_den_deg=%d" %
          (raw["poles"]["gcd_deg"], raw["poles"]["reduced_den_deg"]))
    print("    nu=%s mu=%s H=%d" % (res["nu"], res["mu"], res["H"]))
    print("    round2: rank=%d nullity=%d degD2=%d degA2=%d D2(0)=1" %
          (res["rank2"], res["nullity2"], res["degD2"], res["degA2"]))
    print("      shifted kernel dim=%d ratio-pres basis count=%d" %
          (len(sh["kernel_basis"]), sum(1 for b in sh["basis_info"] if b["pres"])))
    print_basis_info("      shifted basis (k,degD,degA,pres,nnz,maxdeg): ",
                     sh["basis_info"])
    rm2 = sh["ratio_map"]
    print("      shifted K_ratio dim=%d  shifted kernel/ratio intersection dim=%d  (rankL=%d)" %
          (rm2["Kdim"], rm2["intersection_dim"], rm2["rank"]))
    print("      shifted poles: gcd_deg=%d reduced_den_deg=%d" %
          (sh["poles"]["gcd_deg"], sh["poles"]["reduced_den_deg"]))
    print("    decoder: recovered=%s xrec=%s nu2=%s mu2=%s ap=%s bp=%s inrange=%s" %
          (res["recovered"], res["xrec"], res["nu2"], res["mu2"],
           res["ap"], res["bp"], res["inrange"]))
    if assert_expect:
        for k, v in assert_expect.items():
            assert res[k] == v, "replay expectation failed %s: %r != %r" % (label, res[k], v)
            bump("verification_checks")
    return res


def section2_destructive_weights(toy16, forbs16, size48_16):
    print("\n" + "=" * 78)
    print("SECTION 1/2. s=16 TOY: BASELINE AND DESTRUCTIVE WEIGHT-47/48 REPLAYS")
    print("=" * 78)
    J = toy16["J"]
    s = toy16["s"]
    ds = toy16["ds"]
    n = toy16["n"]
    C = toy16["C"]
    N = toy16["N"]
    Omega = toy16["Omega"]
    print("J=F_2^%d order=%d, k=F_%d, d=%d, s=%d, q=%d, |Omega|=%d, ds=%d, C=%d, N=%d" %
          (toy16["m"], J.q, toy16["qpar"], toy16["d"], s, toy16["qpar"],
           n, ds, C, N))
    print("beta=%d beta_i=%s root_D=%s root_A=%s (all outside k); theorem margins FAIL." %
          (toy16["beta"], toy16["beta_i"], toy16["root_D"], toy16["root_A"]))
    results = {}
    # orbit combos
    E_F2_E16 = sorted(i for oi in (1, 2, 9, 10, 11, 13) for i in forbs16[oi])
    E_F2_E13 = sorted(i for oi in (0, 3, 4, 5, 12, 13) for i in forbs16[oi])
    assert len(E_F2_E16) == 48 and len(E_F2_E13) == 48
    bump("verification_checks", 2)
    trace48_E = list(size48_16[0][2])
    assert len(trace48_E) == 48

    for x, lamlog, label, E_f2 in [
        (31415, 4321, "E16", E_F2_E16),
        (40000, 1234, "E13", E_F2_E13),
    ]:
        lam = J.exp[lamlog]
        set_planted(toy16, x, lam)
        Dc, Ac = canon_pair(toy16, x, lam)
        print("\n=== %s: x=%d lambda=exp[%d] digits=%s canonical degD=%d degA=%d ===" %
              (label, x, lamlog, toy16["digits"], poly_deg(Dc), poly_deg(Ac)))
        assert norm_check(Dc, label + " canonical")
        rank_full, Hcols, rows_full, Rv_full, _ = get_dual(toy16, x, lam)
        print("  baseline dual: rank(M_Omega)=%d/%d kappa=%d h=%d" %
              (rank_full, C, C - rank_full, n - rank_full))
        base = decode_replay(toy16, x, lam, [], label + " baseline")
        report_decode(toy16, base, "baseline E=0", {
            "recovered": True, "xrec": x,
            "rank1": rank_full, "rank2": (64 if label == "E16" else 64),
        })
        # baseline raw min-deg pair equals canonical for E16; E13 differs but
        # the difference is the ratio-preserving kernel direction.
        if label == "E16":
            raw = base["raw"]
            assert trim_list(raw["D"], ds + 1) == trim_list(Dc, ds + 1)
            assert trim_list(raw["A"], ds + 1) == trim_list(Ac, ds + 1)
            bump("verification_checks", 2)
            print("  baseline min-deg raw pair equals canonical pair exactly")
        if label == "E13":
            raw = base["raw"]
            dD = trim([a ^ b for a, b in zip(trim_list(raw["D"], ds + 1),
                                             trim_list(Dc, ds + 1))])
            dA = trim([a ^ b for a, b in zip(trim_list(raw["A"], ds + 1),
                                             trim_list(Ac, ds + 1))])
            cp = cross_poly(Ac, Dc, dA, dD, s, J)
            assert len(cp) == 1 and cp[0] == 0
            bump("verification_checks")
            print("  baseline canonical vs min-deg raw pair: cross zero=True "
                  "(round1 is ratio-preserving representative)")
            # H from canonical vs min-degree
            nu_c = [root_order(Dc, toy16["root_D"][i], J) for i in range(2)]
            mu_c = [root_order(Ac, toy16["root_A"][i], J) for i in range(2)]
            Hc = 0
            qpow = 1
            for i in range(2):
                Hc += (s * ((s // 2 - nu_c[i]) % s) +
                       (s // 2 + mu_c[i] + 1) % s) * qpow
                qpow *= toy16["qpar"]
            print("    representation H: min-deg=%d canonical=%d (ratio alone does not fix H)" %
                  (base["H"], Hc))
            assert Hc == 60729 and base["H"] == 60745
            bump("verification_checks")
        # explicit differences for trace48 and F2union48 and decode
        cases = [("trace48(a=26,b=0)", trace48_E), ("F2union48", E_f2)]
        for cname, E in cases:
            E = sorted(E)
            diff = explicit_difference(toy16, x, lam, E, rank_full, rows_full)
            dA = trim(diff["v"][:ds + 1])
            dD = trim([0] + diff["v"][ds + 1:])
            # decode replay (includes raw base pair)
            dec = decode_replay(toy16, x, lam, E, label + " " + cname)
            raw = dec["raw"]
            cp_raw = cross_poly(raw["A"], raw["D"], dA, dD, s, J)
            cp_can = cross_poly(Ac, Dc, dA, dD, s, J)
            print("  -- puncture %s: size=%d support[:12]=%s --" %
                  (cname, len(E), diff["support"][:12]))
            print("    explicit difference: weight=%d degA=%d degD=%d rank_drop=%d ker_dim_S=%d residual_dim=%d" %
                  (diff["weight"], diff["degA"], diff["degD"],
                   diff["rank_drop"], diff["ker_dim_S"], diff["residual_dim"]))
            print("    explicit vector cross: vs raw min-deg base zero=%s nnz=%d maxdeg=%d; "
                  "vs canonical zero=%s nnz=%d maxdeg=%d" %
                  (len(cp_raw) == 1 and cp_raw[0] == 0, poly_nnz(cp_raw), poly_deg(cp_raw),
                   len(cp_can) == 1 and cp_can[0] == 0, poly_nnz(cp_can), poly_deg(cp_can)))
            exp_weight = 47 if label == "E13" and cname.startswith("trace") else 48
            assert diff["weight"] == exp_weight
            assert not (len(cp_raw) == 1 and cp_raw[0] == 0)
            assert not (len(cp_can) == 1 and cp_can[0] == 0)
            bump("verification_checks", 2)
            exp = {
                "recovered": True, "xrec": x,
            }
            if label == "E16" and cname.startswith("trace"):
                exp.update({"rank1": 63, "nullity1": 2, "rank2": 63,
                            "degD2": 17, "degA2": 13})
                assert len(raw["kernel_basis"]) == 2
                assert sum(1 for b in raw["basis_info"] if b["pres"]) == 1
                assert len(dec["shifted"]["kernel_basis"]) == 2
                assert sum(1 for b in dec["shifted"]["basis_info"] if b["pres"]) == 1
            elif label == "E16" and cname == "F2union48":
                exp.update({"rank1": 63, "nullity1": 2, "rank2": 64,
                            "degD2": 17, "degA2": 13})
                assert len(raw["kernel_basis"]) == 2
                assert sum(1 for b in raw["basis_info"] if b["pres"]) == 1
                assert len(dec["shifted"]["kernel_basis"]) == 1
                assert sum(1 for b in dec["shifted"]["basis_info"] if b["pres"]) == 1
            elif label == "E13" and cname.startswith("trace"):
                exp.update({"rank1": 60, "nullity1": 5, "rank2": 63,
                            "degD2": 18, "degA2": 13})
                assert len(raw["kernel_basis"]) == 5
                assert sum(1 for b in raw["basis_info"] if b["pres"]) == 1
                assert len(dec["shifted"]["kernel_basis"]) == 2
                assert sum(1 for b in dec["shifted"]["basis_info"] if b["pres"]) == 1
            elif label == "E13" and cname == "F2union48":
                exp.update({"rank1": 61, "nullity1": 4, "rank2": 64,
                            "degD2": 18, "degA2": 13})
                assert len(raw["kernel_basis"]) == 4
                assert sum(1 for b in raw["basis_info"] if b["pres"]) == 1
                assert len(dec["shifted"]["kernel_basis"]) == 1
                assert sum(1 for b in dec["shifted"]["basis_info"] if b["pres"]) == 1
            bump("verification_checks", 8)
            report_decode(toy16, dec, label + " " + cname, exp)
            results[(label, cname)] = dec
    return results


# ---------------------------------------------------------------------------
# Section 3: changed-exponent cases
# ---------------------------------------------------------------------------

def section3_changed_exponent(toy16, forbs16):
    print("\n" + "=" * 78)
    print("SECTION 3. CHANGED-EXPONENT REPLAYS AND CONTROLS")
    print("=" * 78)
    J = toy16["J"]
    s = toy16["s"]
    ds = toy16["ds"]
    n = toy16["n"]
    C = toy16["C"]
    N = toy16["N"]
    Omega = toy16["Omega"]
    # E13 trace62 main
    x, lamlog = 40000, 1234
    lam = J.exp[lamlog]
    set_planted(toy16, x, lam)
    E62 = [i for i, z in enumerate(Omega)
           if trace_subfield_k(J.mul(7401, z), J, toy16["kdeg"]) == 1]
    print("E13 trace62 (a=7401,b=1): size=%d" % len(E62))
    dec = decode_replay(toy16, x, lam, E62, "E13 trace62")
    report_decode(toy16, dec, "E13 trace62 changed-exponent", {
        "recovered": False, "xrec": 4790, "rank1": 50, "nullity1": 15,
        "rank2": 50, "nullity2": 15, "degD2": 17, "degA2": 32,
    })
    assert sum(1 for b in dec["raw"]["basis_info"] if b["pres"]) == 1
    assert sum(1 for b in dec["shifted"]["basis_info"] if b["pres"]) == 0
    assert dec["raw"]["ratio_map"]["Kdim"] == 1
    assert dec["raw"]["ratio_map"]["intersection_dim"] == 1
    assert dec["shifted"]["ratio_map"]["Kdim"] == 0
    assert dec["shifted"]["ratio_map"]["intersection_dim"] == 0
    assert dec["shifted"]["poles"]["gcd_deg"] == 0
    assert dec["shifted"]["poles"]["reduced_den_deg"] == 32
    assert dec["nu2"] == [0, 0] and dec["mu2"] == [0, 0]
    assert dec["inrange"] is False
    bump("verification_checks", 10)
    S = [i for i in range(n) if i not in set(E62)]
    sub = table_subgroup_order(toy16, S, N)
    print("  table ratio subgroup order on surviving S: %d/%d (full => table x unique mod N)" %
          (sub, N))
    assert sub == N
    bump("verification_checks")
    xp = (x + dec["H"]) % N
    Dcan, Acan = canon_pair(toy16, xp, lam)
    print("  shifted exponent x'=(x+H) mod N = %d digits=%s; canonical shifted pair degD=%d degA=%d" %
          (xp, digits_of(toy16, xp), poly_deg(Dcan), poly_deg(Acan)))
    print("  explanation: min-degree solve selected degD2=17 < canonical shifted degD=18, "
          "with 15-dimensional shifted kernel all outside K_ratio and 32 uncancelled poles.")
    # E16 F2union80 control
    x16, l16 = 31415, 4321
    lam16 = J.exp[l16]
    set_planted(toy16, x16, lam16)
    E80 = sorted(i for oi in range(10) for i in forbs16[oi])
    dec80 = decode_replay(toy16, x16, lam16, E80, "E16 F2union80")
    S80 = [i for i in range(n) if i not in set(E80)]
    sub80 = table_subgroup_order(toy16, S80, N)
    print("\nE16 F2union80 control: size=%d recovered=%s xrec=%s rank1=%d nullity1=%d "
          "degD1=%d degA1=%d rawKdim=%d rawinter=%d shiftedKdim=%d shiftedinter=%d "
          "degD2=%d degA2=%d gcd2=%d poles2=%d subgroup=%d/%d" %
          (len(E80), dec80["recovered"], dec80["xrec"], dec80["rank1"],
           dec80["nullity1"], dec80["degD1"], dec80["degA1"],
           dec80["raw"]["ratio_map"]["Kdim"],
           dec80["raw"]["ratio_map"]["intersection_dim"],
           dec80["shifted"]["ratio_map"]["Kdim"],
           dec80["shifted"]["ratio_map"]["intersection_dim"],
           dec80["degD2"], dec80["degA2"],
           dec80["shifted"]["poles"]["gcd_deg"],
           dec80["shifted"]["poles"]["reduced_den_deg"], sub80, N))
    assert dec80["recovered"] is False and dec80["xrec"] == 30326
    assert dec80["rank1"] == 32 and dec80["nullity1"] == 33
    assert dec80["shifted"]["ratio_map"]["Kdim"] == 0
    assert sub80 == N
    bump("verification_checks", 5)
    # s=8 toy controls
    toy8 = setup_trace_instance(12, 0x1053, 8, 2, 6, 64, beta=2, c=1, eta=0)
    J8 = toy8["J"]
    n8 = toy8["n"]
    C8 = toy8["C"]
    N8 = toy8["N"]
    print("\n--- s=8 toy control: J=F_2^12, k=F_64, s=8, d=2, |Omega|=%d, C=%d, N=%d ---" %
          (n8, C8, N8))
    x8, l8 = 755, 1
    set_planted(toy8, x8, l8)
    E11 = [11, 6, 28, 19, 9, 2, 17, 25, 22, 20, 1]
    dec8 = decode_replay(toy8, x8, l8, E11, "s8 E11")
    S8 = [i for i in range(n8) if i not in set(E11)]
    sub8 = table_subgroup_order(toy8, S8, N8)
    print("s=8 x=755 E11: |E|=%d recovered=%s xrec=%s rank1=%d nullity1=%d "
          "degD1=%d degA1=%d rawKdim=%d rawinter=%d shiftedKdim=%d shiftedinter=%d "
          "degD2=%d degA2=%d gcd2=%d poles2=%d subgroup=%d/%d" %
          (len(E11), dec8["recovered"], dec8["xrec"], dec8["rank1"],
           dec8["nullity1"], dec8["degD1"], dec8["degA1"],
           dec8["raw"]["ratio_map"]["Kdim"],
           dec8["raw"]["ratio_map"]["intersection_dim"],
           dec8["shifted"]["ratio_map"]["Kdim"],
           dec8["shifted"]["ratio_map"]["intersection_dim"],
           dec8["degD2"], dec8["degA2"],
           dec8["shifted"]["poles"]["gcd_deg"],
           dec8["shifted"]["poles"]["reduced_den_deg"], sub8, N8))
    assert dec8["recovered"] is False and dec8["xrec"] == 1690
    assert dec8["rank1"] == 25 and dec8["nullity1"] == 8
    assert dec8["raw"]["ratio_map"]["Kdim"] == 0
    assert sub8 == N8
    bump("verification_checks", 5)
    # s=8 x=1195 triple safe low-weight control
    x8b = 1195
    set_planted(toy8, x8b, 1)
    E3 = [0, 9, 28]
    rank8, H8, rows8, Rv8, _ = get_dual(toy8, x8b, 1)
    diff3 = explicit_difference(toy8, x8b, 1, E3, rank8, rows8)
    dec3 = decode_replay(toy8, x8b, 1, E3, "s8 triple")
    print("s=8 x=1195 triple E=[0,9,28]: diff weight=%d degA=%d degD=%d recovered=%s "
          "xrec=%s rank1=%d nullity1=%d rawKdim=%d rawinter=%d shiftedKdim=%d "
          "shiftedinter=%d degD2=%d degA2=%d" %
          (diff3["weight"], diff3["degA"], diff3["degD"],
           dec3["recovered"], dec3["xrec"], dec3["rank1"], dec3["nullity1"],
           dec3["raw"]["ratio_map"]["Kdim"],
           dec3["raw"]["ratio_map"]["intersection_dim"],
           dec3["shifted"]["ratio_map"]["Kdim"],
           dec3["shifted"]["ratio_map"]["intersection_dim"], dec3["degD2"],
           dec3["degA2"]))
    assert diff3["weight"] == 3 and dec3["recovered"] and dec3["xrec"] == 1195
    bump("verification_checks", 4)


# ---------------------------------------------------------------------------
# Section 4: exceptional zeros, common-factor perturbations, H changes
# ---------------------------------------------------------------------------

def section4_exceptional_zeros(toy16, size48_16):
    print("\n" + "=" * 78)
    print("SECTION 4. EXCEPTIONAL ZEROS, COMMON-FACTOR PERTURBATIONS, H CHANGES")
    print("=" * 78)
    J = toy16["J"]
    s = toy16["s"]
    ds = toy16["ds"]
    n = toy16["n"]
    N = toy16["N"]
    Omega = toy16["Omega"]
    x, lamlog = 31415, 4321
    lam = J.exp[lamlog]
    set_planted(toy16, x, lam)
    Dc, Ac = canon_pair(toy16, x, lam)
    qpar = toy16["qpar"]
    print("E16 canonical pair x=%d digits=%s degD=%d degA=%d" %
          (x, toy16["digits"], poly_deg(Dc), poly_deg(Ac)))
    # common factor h(T)=1+cT; h(z^s)=1+c z^s=(1+c^(1/s) z)^s
    hz_base = [0] * (s + 1)
    hz_base[0] = 1
    betas = toy16["beta_i"]
    z0 = Omega[0]
    inv_s = J.q // s  # s * inv_s = q = 1 mod (q-1)
    assert (s * inv_s) % J.order == 1
    cases = [
        ("generic c=1 (root z=1 not in Omega)", 1),
        ("root at decoder root beta0^{-1}", J.pow(betas[0], s)),
        ("root at decoder root beta1^{-1}", J.pow(betas[1], s)),
        ("root at sample z0=Omega[0]", J.pow(J.inv(z0), s)),
    ]
    rows_omega, _ = build_normalized_system(toy16, Omega, table_values(toy16, x, lam, Omega))
    trace48_E = list(size48_16[0][2])
    for cname, c in cases:
        hT = [1, c]
        Dp = trim(poly_mul(Dc, hT, J))
        hz = [0] * (s + 1)
        hz[0] = 1
        hz[s] = c
        Ap = trim(poly_mul(Ac, hz, J))
        assert poly_deg(Dp) <= ds and poly_deg(Ap) <= ds
        norm_check(Dp, cname)
        # solution check on Omega: M * x' = 1
        xvec = solution_vector(Ap, Dp, toy16)
        mres = matvec_rows(rows_omega, xvec, J)
        sol_ok = all(v == 1 for v in mres)
        # cross product of difference vs canonical
        dA = trim([a ^ b for a, b in zip(trim_list(Ap, ds + 1),
                                         trim_list(Ac, ds + 1))])
        dD = trim([a ^ b for a, b in zip(trim_list(Dp, ds + 1),
                                         trim_list(Dc, ds + 1))])
        cp = cross_poly(Ac, Dc, dA, dD, s, J)
        cz = (len(cp) == 1 and cp[0] == 0)
        # exceptional root zroot with zroot^s = c^{-1}
        zroot = J.pow(J.inv(c), inv_s)
        assert J.pow(zroot, s) == J.inv(c)
        evalD = poly_eval(Dp, J.pow(zroot, s), J)
        evalA = poly_eval(Ap, zroot, J)
        in_omega = zroot in set(Omega)
        in_k = zroot in toy16["k_elems"]
        nu = [root_order(Dp, toy16["root_D"][i], J) for i in range(2)]
        mu = [root_order(Ap, toy16["root_A"][i], J) for i in range(2)]
        H = 0
        qpow = 1
        for i in range(2):
            H += (s * ((s // 2 - nu[i]) % s) +
                  (s // 2 + mu[i] + 1) % s) * qpow
            qpow *= qpar
        pd = pole_data(Dp, Ap, toy16)
        print("\n  case: %s" % cname)
        print("    c=%d degD'=%d degA'=%d D'(0)=1 solution_on_Omega=%s cross_zero=%s" %
              (c, poly_deg(Dp), poly_deg(Ap), sol_ok, cz))
        print("    exceptional root zroot=%d zroot^s=c^-1 verified; in_k=%s in_Omega=%s; "
              "D'(zroot^s)=%d A'(zroot)=%d (both zero=%s)" %
              (zroot, in_k, in_omega, evalD, evalA,
               evalD == 0 and evalA == 0))
        print("    multiplicities nu=%s mu=%s H=%d (canonical H=4034); gcd_deg=%d reduced_den_deg=%d" %
              (nu, mu, H, pd["gcd_deg"], pd["reduced_den_deg"]))
        assert sol_ok and cz and evalD == 0 and evalA == 0
        # run round2 using H from this ratio-preserving representative
        prop0 = round2_with_H(toy16, x, lam, [], H, label="baseline-" + cname)
        prop48 = round2_with_H(toy16, x, lam, trace48_E, H, label="trace48-" + cname)
        print("    round2 with perturbed H: baseline recovered=%s xrec=%s rank2=%d degD2=%d; "
              "trace48 recovered=%s xrec=%s rank2=%d degD2=%d" %
              (prop0["recovered"], prop0["xrec"], prop0["rank"], poly_deg(prop0["D2"]),
               prop48["recovered"], prop48["xrec"], prop48["rank"], poly_deg(prop48["D2"])))
        assert prop0["recovered"] and prop0["xrec"] == x
        assert prop48["recovered"] and prop48["xrec"] == x
        bump("verification_checks", 5)
        if cname.startswith("root at decoder root beta0"):
            assert H == 4018
        if cname.startswith("root at decoder root beta1"):
            assert H == 65474
        if cname.startswith("root at sample"):
            assert in_omega and H == 4034
    # E13 canonical vs min-degree representation H both decode 40000
    print("\n  E13 representation control (canonical vs min-degree raw pair):")
    x13, l13 = 40000, 1234
    lam13 = J.exp[l13]
    set_planted(toy16, x13, lam13)
    Dc13, Ac13 = canon_pair(toy16, x13, lam13)
    base13 = decode_replay(toy16, x13, lam13, [], "E13 rep control")
    Hc13 = 0
    qpow = 1
    nu_c = [root_order(Dc13, toy16["root_D"][i], J) for i in range(2)]
    mu_c = [root_order(Ac13, toy16["root_A"][i], J) for i in range(2)]
    for i in range(2):
        Hc13 += (s * ((s // 2 - nu_c[i]) % s) +
                 (s // 2 + mu_c[i] + 1) % s) * qpow
        qpow *= qpar
    p_can = round2_with_H(toy16, x13, lam13, [], Hc13, label="E13 canonical-H")
    print("    round1 H min-deg=%d canonical=%d; round2 with canonical H recovered=%s xrec=%s "
          "(min-deg decoder recovered=%s xrec=%s)" %
          (base13["H"], Hc13, p_can["recovered"], p_can["xrec"],
           base13["recovered"], base13["xrec"]))
    assert base13["H"] == 60745 and Hc13 == 60729
    assert p_can["recovered"] and p_can["xrec"] == 40000
    assert base13["recovered"] and base13["xrec"] == 40000
    bump("verification_checks", 5)
    # clean intermediate control: 1 not in Omega
    assert 1 not in Omega
    bump("verification_checks")


# ---------------------------------------------------------------------------
# Section 5: summary, cost accounting, stopping verdict
# ---------------------------------------------------------------------------

def section5_summary():
    print("\n" + "=" * 78)
    print("SECTION 5. SUMMARY, COST ACCOUNTING, AND STOPPING VERDICT")
    print("=" * 78)
    print("PROVEN:")
    print("  - Ratio preservation <=> B*dA - A*dB = 0 in J[z]: linear subspace")
    print("    K_ratio(p)=ker Lambda_p of V, deg cross <= ds^2+ds; depends only on ratio.")
    print("  - Same ratio implies s*Delta(nu_i)=Delta(mu_i) at beta_i^{-1}; ratio")
    print("    root multiplicity x_i=s*nu_i-mu_i invariant; individual (nu_i,mu_i)")
    print("    may shift by (k, s*k) through a common factor; wrapped H not fixed.")
    print("  - Common factor h(T)=1+cT gives normalized same-ratio pairs")
    print("    (D h(T), A h(z^s)) with exceptional zero at zroot^s=c^{-1}.")
    print("TOY (s=8,16; both violate theorem margins; exact finite fixtures only):")
    print("  - Destructive weight-47/48 explicit differences (E13 trace48 weight47;")
    print("    E16 trace48 weight48; E16/E13 F2union48 weight48) are all OUTSIDE")
    print("    K_ratio: cross nonzero.  Raw/shifted kernel dims and ratio-preserving")
    print("    counts: E16 trace48 2/2 and 1/1; E16 F2union48 2/1 and 1/1;")
    print("    E13 trace48 5/2 and 1/1; E13 F2union48 4/1 and 1/1.  Only the single")
    print("    1D baseline common-factor direction lies inside K_ratio; new")
    print("    punctured directions are outside.")
    print("  - In all four destructive weight-47/48 replays min-degree decoder still")
    print("    recovers planted x (E16 31415, E13 40000), rank drops/nullities grow.")
    print("  - Changed-exponent E13 trace62: rank1=50 nullity1=15, H=60745; selected")
    print("    shifted pair degD2=17 degA2=32 has K_ratio dim0, intersection 0, 15D")
    print("    shifted kernel all outside K_ratio, 32 uncancelled poles, nu2=mu2=0,")
    print("    out-of-range digits, xrec=4790 != 40000; ratio subgroup still full N.")
    print("    E16 F2union80 and s=8 E11 controls likewise have K_ratio dim0 and")
    print("    changed xrec 30326 / 1690; s=8 triple safe control recovers 1195.")
    print("  - Exceptional-zero/common-factor tests on E16: cross zero, both numerator")
    print("    and denominator vanish at zroot, H changes 4034 -> 4018 / 65474 for")
    print("    decoder-root common factors, stays 4034 at a sample exceptional zero;")
    print("    round2 with each perturbed H still recovers x=31415 in baseline/trace48.")
    print("    E13 canonical vs min-deg H=60729 vs 60745 both recover 40000 in toy.")
    print("STOP:")
    print("  - The linear ratio-preserving subspace is strictly smaller than the")
    print("    punctured kernel: new weight-47/48 kernel directions are outside it,")
    print("    so it is not a sufficient characterization of coefficient ambiguity.")
    print("  - Even inside K_ratio the decoder output is not a function of the ratio")
    print("    alone: the actual decoder also uses nonlinear/discrete choices:")
    print("    (i) min-degree selection (column-order degree minimization) among")
    print("    affine solutions; (ii) root-multiplicity extraction at beta_i^{-1},")
    print("    beta_i^{-s} with wrap mod s for H, sensitive to exceptional zeros and")
    print("    common factors; (iii) second-round min-degree selection and in-range")
    print("    digit check (trace62 shifted K_ratio dim0 chooses degD2=17 < 18);")
    print("    (iv) final H powering/subtraction.  The actual decoder therefore")
    print("    depends on additional nonlinear choices beyond B*dA-A*dB=0.")
    print("  - Stop the pure linear-subspace characterization; keep the proven")
    print("    cross-product lemma, root-order shift lemma, and toy observations only.")
    print()
    print("Cost accounting (exact measured counters; toy diagnostics only):")
    print("  kernel bases: normalized-system builds=%d entries=%d; kernel RREF calls=%d cells=%d; "
          "kernel vectors=%d" %
          (COST["matrix_builds"], COST["matrix_entries"],
           COST["nullspace_calls"], COST["nullspace_cells"],
           COST["kernel_basis_vectors"]))
    print("  cross-products: maps=%d matrix cells=%d nonzero entries=%d; rank calls=%d cells=%d; "
          "inter rank calls=%d cells=%d; vector evals=%d; poly_mul calls=%d nonzero ops=%d" %
          (COST["cross_map_builds"], COST["cross_map_cells"],
           COST["cross_map_nonzero_entries"],
           COST["cross_rank_calls"], COST["cross_rank_cells"],
           COST["cross_intersection_rank_calls"], COST["cross_intersection_rank_cells"],
           COST["cross_vector_evals"], COST["poly_mul_calls"],
           COST["poly_mul_nonzero_ops"]))
    print("  poles/gcd: gcd calls=%d euclid steps=%d input degree sum=%d; divmod calls=%d steps=%d" %
          (COST["poly_gcd_calls"], COST["poly_gcd_euclid_steps"],
           COST["poly_gcd_input_degree_sum"], COST["poly_divmod_calls"],
           COST["poly_divmod_steps"]))
    print("  normalization: checks=%d (all D(0)=1 assertions passed)" %
          COST["normalization_checks"])
    print("  final powering: rows powered=%d bits=%d modeled J-muls=%d; "
          "root-order calls=%d synthetic divisions=%d" %
          (COST["final_power_rows"], COST["final_power_bits"],
           COST["final_power_model_muls"], COST["root_order_calls"],
           COST["root_order_divisions"]))
    print("  decoder linear solves: calls=%d cells=%d row equations=%d; decoder calls=%d" %
          (COST["solve_calls"], COST["solve_cells"],
           COST["solve_row_equations"], COST["decoder_calls"]))
    print("  table subgroup checks=%d elements=%d gcds=%d" %
          (COST["table_subgroup_checks"], COST["table_subgroup_elements"],
           COST["table_subgroup_gcds"]))
    print("  explicit difference helper: indep rank calls=%d minweight scans=%d" %
          (COST["explicit_indep_rank_calls"], COST["explicit_minweight_scans"]))
    print("  field ops recorded: muls=%d invs=%d pows=%d" %
          (COST["field_muls"], COST["field_invs"], COST["field_pows"]))
    print("  verification checks=%d" % COST["verification_checks"])
    print()
    print("Model charge (paper-scale formulas, no extrapolated claim):")
    print("  kernel bases: |I|*C entries to build; RREF O(|I| C^2) J-ops;")
    print("  cross-products: Lambda_p has (ds^2+ds+1) x C entries; rank/build")
    print("    O((ds^2+ds) C^2) J-ops per base pair; one vector cross O(ds * ds^2) =")
    print("    O(d s^3) J-ops (here 65 columns, 545 rows at ds=32, s=16);")
    print("  poles/gcd: Euclid gcd of deg(D(z^s))<=ds^2 and deg A<=ds costs")
    print("    O(ds^2 * ds)=O(d^2 s^3) J-ops worst case, plus one division;")
    print("  normalization: O(1) check per pair plus affine RHS normalization;")
    print("  final powering: |I| exponentiations (1+beta z)^H, H<N=q^d-1,")
    print("    ~1.5 log2 N J-muls each in a generic field (toy uses O(1) log table);")
    print("    root extraction repeated division O(d(ds)^2), final x'-H mod N O(d).")
    print("  These are analysis costs of the linear test, not a decoder speedup or")
    print("  a theorem-parameter finite-field experiment.")
    print()
    print("No O(n^(1/3)), sub-rho, practical ECDLP, prime-field, or generic-curve claim.")
    print("No CONJECTURE at theorem parameters is asserted; only PROVEN lemmas and")
    print("exact TOY fixtures are reported.  Stopping verdict: STOP at nonlinear")
    print("decoder choices for the pure linear ratio-subspace characterization.")
    print("\nTotal internal runtime: %.3f s" % (time.time() - T0))


def main():
    section0_formal()
    toy16 = setup_trace_instance(16, 0x1100B, 16, 2, 8, 256, beta=2, c=1, eta=0)
    smap16, forbs16, trace_sets16, size48_16 = orbits_and_trace_sets(toy16)
    section2_destructive_weights(toy16, forbs16, size48_16)
    section3_changed_exponent(toy16, forbs16)
    section4_exceptional_zeros(toy16, size48_16)
    section5_summary()


if __name__ == "__main__":
    main()
