#!/usr/bin/env python3
"""
c11_binary_puncture_toy.py

Deterministic, exact, pure-stdlib diagnostics for CODEX_NEXT_IDEAS_11.md
C11-25: adversarial puncturing threshold of the binary trace interpolation
equations  D(z^s) = R(z) A(z),  z in Omega.

No existing workspace file is modified.  No O(n^(1/3)), sub-rho, practical
ECDLP, or leading-exponent claim is made.  All finite fields here are tiny
exact diagnostics; the C10-E13/E16 toy (F_{2^16}, s=16) and a smaller feasible
field (F_{2^12}, s=8) violate the paper's theorem margins s >= 32 d (and
s >= 8d+8 for shortparams h=1).  The analytic table covers the smallest
theorem-admissible local parameter rows, but no dense theorem-parameter
matrix is run.

Sections:
  0. Analytic parameter / erasure-threshold table (main thm:two regime).
  1. Formal definitions: interpolation map, induced evaluation code,
     dual parity-check, coefficient ambiguity vs exponent ambiguity.
  2. Exact exhaustive toy: J=F_{2^12}, k=F_{2^6}, d=2, s=8, q=64,
     |Omega|=36, columns C=33.  Exact minimum distances, all 1/2/3-subsets,
     structured punctures, planted recovery, low-weight differences,
     coefficient-vs-exponent behaviour, table-level exponent checks.
  3. C10-E13/E16 toy: J=F_{2^16}, k=F_{2^8}, d=2, s=16, q=256,
     |Omega|=112, columns C=65, planted x=31415 and x=40000.
     Kernel before/after puncture, exact singles/pairs, trace hyperplanes,
     F2-Frobenius-closed unions, s-pair-closed sets, relative trace fibers,
     multiplicative cosets, codim-2 trace intersections, random punctures,
     structured weight-47/48 differences, recovery controls, exponent-change
     counterexamples, subgroup-order table-identifiability checks.
  4. Cost accounting and final verification summary.

Run from C:\\dev\\math-opencode:
    python c11_binary_puncture_toy.py > c11_binary_puncture_output.txt
"""

import time
import random
import itertools
import math
from collections import Counter

T0 = time.time()

COST = {
    "matrix_builds": 0,
    "matrix_entries": 0,
    "rank_matrix_calls": 0,
    "rank_matrix_cells": 0,
    "rank_cols_calls": 0,
    "rank_cols_sets": 0,
    "rank_cols_h_e_sq": 0,
    "nullspace_calls": 0,
    "nullspace_cells": 0,
    "solve_calls": 0,
    "solve_cells": 0,
    "decoder_calls": 0,
    "decoder_row_equations": 0,
    "verification_checks": 0,
}

def bump(key, val=1):
    COST[key] = COST.get(key, 0) + val

# ---------------------------------------------------------------------------
# Finite field GF(2^m), polynomial basis, exp/log tables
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

    def add(self, a, b):
        return a ^ b

    sub = add
    neg = lambda self, a: a

    def mul(self, a, b):
        if a == 0 or b == 0:
            return 0
        return self.exp[self.log[a] + self.log[b]]

    def inv(self, a):
        if a == 0:
            raise ZeroDivisionError
        return self.exp[(self.order - self.log[a]) % self.order]

    def div(self, a, b):
        if b == 0:
            raise ZeroDivisionError
        if a == 0:
            return 0
        return self.exp[(self.log[a] + self.order - self.log[b]) % self.order]

    def pow(self, a, e):
        if e == 0:
            return 1
        if a == 0:
            return 0
        return self.exp[(self.log[a] * e) % self.order]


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


def root_order(poly, root, gf):
    """Multiplicity of root in poly (low-to-high coefficient list)."""
    c = poly[:]
    while c and c[-1] == 0:
        c.pop()
    if not c:
        return None
    mult = 0
    while len(c) > 1:
        n = len(c) - 1
        q = [0] * n
        rem = c[-1]
        for i in range(n - 1, -1, -1):
            q[i] = rem
            rem = c[i] ^ gf.mul(root, rem)
        if rem != 0:
            break
        mult += 1
        while q and q[-1] == 0:
            q.pop()
        c = q
    return mult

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


def rank_matrix(rows, ncols, gf):
    bump("rank_matrix_calls")
    bump("rank_matrix_cells", len(rows) * ncols)
    return _rank_core(rows, ncols, gf)


def rank_cols(Hcols, idxs, gf):
    """rank of the h x len(idxs) submatrix made of selected columns of H."""
    bump("rank_cols_calls")
    bump("rank_cols_sets")
    if not idxs:
        return 0
    h = len(Hcols[0])
    e = len(idxs)
    bump("rank_cols_h_e_sq", h * e * e)
    rows = [[Hcols[j][r] for j in idxs] for r in range(h)]
    return _rank_core(rows, e, gf)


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

# ---------------------------------------------------------------------------
# Trace-subset toy setup and interpolation system
# ---------------------------------------------------------------------------

def setup_trace_instance(m, poly, s, d, kdeg, qpar, beta=2, c=1, eta=0):
    J = GF2m(m, poly)
    k_elems = [z for z in range(J.q) if J.pow(z, qpar) == z]
    kset = [False] * J.q
    for z in k_elems:
        kset[z] = True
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
    assert not kset[beta]
    beta_i = [beta, J.pow(beta, qpar)]
    assert beta_i[0] != beta_i[1]
    inv_beta_i = [J.inv(beta_i[0]), J.inv(beta_i[1])]
    root_D = [J.pow(inv_beta_i[0], s), J.pow(inv_beta_i[1], s)]
    root_A = inv_beta_i[:]
    for r in root_D + root_A:
        assert not kset[r]
    ds = d * s
    N = qpar ** d - 1
    assert N == J.order
    return {
        "J": J, "m": m, "poly": poly, "s": s, "d": d, "qpar": qpar,
        "kdeg": kdeg, "k_elems": k_elems, "kset": kset, "Omega": Omega,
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
    """Rows [R(z) z^j (j=0..Adeg) | z^{s j} (j=1..Ddeg)], rhs = 1."""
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
    """Full normalized matrix M, its rank, and dual parity check H columns."""
    J = toy["J"]
    Omega = toy["Omega"]
    n = toy["n"]
    C = toy["C"]
    Rv = table_values(toy, x, lam, Omega)
    rows, _ = build_normalized_system(toy, Omega, Rv)
    rank = rank_matrix(rows, C, J)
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


def poly_deg_from_coeff(poly):
    d = len(poly) - 1
    while d > 0 and poly[d] == 0:
        d -= 1
    return d


def explicit_difference(toy, x, lam, E_indices, rank_full, rows_full=None):
    """
    For E, compute ker M_{Omega\\E} and extract a nonzero difference v in V
    with residual M_Omega v supported in E; minimize weight over the residual
    space when its dimension <= 2.  Returns exact support/degrees/checks.
    """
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
    # Reduce residual images to an independent spanning set.
    indep = []
    for v, res in pairs:
        if not indep:
            indep.append((v, res))
        else:
            trial = [r for _, r in indep] + [res]
            rr = _rank_core(trial, n, J)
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
        # unique alphas
        seen = set()
        best = None
        for al in alphas:
            if al in seen:
                continue
            seen.add(al)
            r = [r1[i] ^ (J.mul(al, r2[i]) if al else 0) for i in range(n)]
            w = vec_weight_nonzero(r)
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
        "ker_basis_zero_residual": zero_res,
        "residual_dim": len(indep), "weight": len(support),
        "support": support, "v": v_best,
        "degA": poly_deg_from_coeff(Acoef), "degD": poly_deg_from_coeff(Dcoef),
        "rows_S_zero_verified": ok_rows_S,
    }


def decode_on_available(toy, x_plant, lam, E_indices):
    """Two-round min-degree trace decoder on Omega\\E (exact arithmetic)."""
    bump("decoder_calls")
    J = toy["J"]
    s = toy["s"]
    d = toy["d"]
    qpar = toy["qpar"]
    ds = toy["ds"]
    N = toy["N"]
    e0 = toy["e0"]
    Omega = toy["Omega"]
    n = toy["n"]
    C = toy["C"]
    Eset = set(E_indices)
    Rv_full = table_values(toy, x_plant, lam, Omega)
    zs = [Omega[i] for i in range(n) if i not in Eset]
    Rs = [Rv_full[i] for i in range(n) if i not in Eset]
    rows, rhs = build_normalized_system(toy, zs, Rs)
    bump("decoder_row_equations", 2 * len(zs) * C)
    ok, sol, rank1, _ = solve_min_degree(rows, rhs, C, J)
    info = {
        "nE": len(E_indices), "rows": len(zs), "cols": C,
        "consistent": ok, "rank": rank1,
        "nullity": C - rank1 if ok else None,
        "E": list(E_indices),
    }
    if not ok:
        info.update({"recovered": False, "xrec": None})
        return info
    Acoef = sol[:ds + 1]
    Dcoef = [1] + sol[ds + 1:]
    nu = [root_order(Dcoef, toy["root_D"][i], J) for i in range(d)]
    mu = [root_order(Acoef, toy["root_A"][i], J) for i in range(d)]
    if any(v is None for v in nu) or any(v is None for v in mu):
        info.update({"recovered": False, "xrec": None, "zero_poly": True})
        return info
    digits = toy["digits"]
    residues = [((nu[i] - digits[i][0]) % s,
                 (mu[i] + digits[i][1] + 1) % s) for i in range(d)]
    bounds_ok = all(v <= e0 for pair in residues for v in pair)
    H = 0
    qpow = 1
    for i in range(d):
        ui = (s // 2 - nu[i]) % s
        vi = (s // 2 + mu[i] + 1) % s
        H += (s * ui + vi) * qpow
        qpow *= qpar
    R2 = []
    for z, Rz in zip(zs, Rs):
        base = J.add(1, J.mul(toy["beta"], z))
        R2.append(J.mul(Rz, J.pow(base, H)))
    rows2, rhs2 = build_normalized_system(toy, zs, R2)
    bump("decoder_row_equations", 2 * len(zs) * C)
    ok2, sol2, rank2, _ = solve_min_degree(rows2, rhs2, C, J)
    info.update({
        "nu": nu, "mu": mu, "residues": residues, "bounds_ok": bounds_ok,
        "H": H, "second_consistent": ok2, "second_rank": rank2,
    })
    if not ok2:
        info.update({"recovered": False, "xrec": None})
        return info
    A2 = sol2[:ds + 1]
    D2 = [1] + sol2[ds + 1:]
    while len(D2) > 1 and D2[-1] == 0:
        D2.pop()
    degD2 = len(D2) - 1
    nu2 = [root_order(D2, toy["root_D"][i], J) for i in range(d)]
    mu2 = [root_order(A2, toy["root_A"][i], J) for i in range(d)]
    if any(v is None for v in nu2) or any(v is None for v in mu2):
        info.update({"degD2": degD2, "recovered": False, "xrec": None})
        return info
    ap = [nu2[i] - 1 for i in range(d)]
    bp = [s - mu2[i] for i in range(d)]
    inrange = all(0 <= ap[i] < s and 0 <= bp[i] < s for i in range(d))
    xprime = sum((s * ap[i] + bp[i]) * (qpar ** i) for i in range(d))
    xrec = (xprime - H) % N
    recovered = inrange and (xrec == x_plant)
    info.update({
        "degD2": degD2, "nu2": nu2, "mu2": mu2, "ap": ap, "bp": bp,
        "inrange": inrange, "xprime": xprime, "xrec": xrec,
        "recovered": recovered,
    })
    return info


def table_subgroup_order(toy, S_indices):
    """Order of subgroup of J^x generated by (1+beta z)/(1+beta z0), z in S."""
    J = toy["J"]
    Omega = toy["Omega"]
    N = toy["N"]
    if not S_indices:
        return 0
    z0 = Omega[S_indices[0]]
    base = J.add(1, J.mul(toy["beta"], z0))
    g = N
    for idx in S_indices[1:]:
        z = Omega[idx]
        ratio = J.div(J.add(1, J.mul(toy["beta"], z)), base)
        g = math.gcd(g, J.log[ratio])
    return N // g

# ---------------------------------------------------------------------------
# Section 0: analytic parameter / threshold table
# ---------------------------------------------------------------------------

def section0_analytic():
    print("=" * 78)
    print("SECTION 0. ANALYTIC PARAMETERS AND C10-E13 ERASURE THRESHOLD")
    print("=" * 78)
    print("Main lemma (interpolation.tex:40-50; C10_BINARY_INTERP_OPTION 1.3):")
    print("  d>=2, s power of 2, s>=32d, q=s^2, k=F_q, J=F_{q^d}, N=q^d-1.")
    print("  deg D,deg A<=ds; e_crit=s/8-2d-1, e_max=e_crit-1=s/8-2d-2.")
    print("  sep(e)=q/8-(2ds+s*e); at e=e_max sep>s, at e=e_crit sep=s.")
    print("Shortparams h=1 (shortparams.tex:9-19): s>=(4+4/h)d+8 = 8d+8,")
    print("  with different root-order constant e_sp=s/2-2; C10-E13 e_max")
    print("  formula is NOT derived for shortparams (so 'n/a' below).")
    print("Paper global smallest n=4: d=2n=8, s=256 (main row below).")
    print("Smallest main-local d=2 row: s=64.  Smallest shortparams h=1")
    print("local d=2 row: s=32 (not run as a dense F_{2^20} matrix here).")
    print()
    cases = [
        (2, 32, "SP-h1 only"),
        (2, 64, "main+SP"),
        (4, 128, "main+SP"),
        (6, 256, "main+SP"),
        (8, 128, "SP-h1 only"),
        (8, 256, "paper n=4 main"),
    ]
    print("  d    s   regime          main_ok  SP_h1  q       ds     C_hom  J_bits  e_max  e_crit  sep(e_max) sep(e_crit)")
    for d, s, reg in cases:
        q = s * s
        ds = d * s
        C_hom = 2 * ds + 2
        jbits = d * (2 * (s.bit_length() - 1))
        main_ok = s >= 32 * d
        sp_ok = s >= 8 * d + 8
        l = 2 * d + 2
        assert 2 * l < s
        if main_ok:
            ecrit = s // 8 - 2 * d - 1
            emax = ecrit - 1
            sep = lambda e: q // 8 - (2 * d * s + s * e)
            assert ecrit >= 1
            assert sep(emax) > s and sep(ecrit) == s
            assert ((2 * ds + emax + s // 2) // s) <= 2 * d
            emax_s = str(emax)
            ecrit_s = str(ecrit)
            se1 = str(sep(emax))
            se2 = str(sep(ecrit))
        else:
            emax_s = "n/a"
            ecrit_s = "n/a"
            se1 = "n/a"
            se2 = "n/a"
        print(f"  {d:<4} {s:<4} {reg:<15} {str(main_ok):<8} {str(sp_ok):<6} "
              f"{q:<7} {ds:<6} {C_hom:<6} {jbits:<7} {emax_s:<6} {ecrit_s:<7} "
              f"{se1:<10} {se2:<10}")
    print()
    print("Exact toy parameters used below (feasible finite fields):")
    print("  s=8  toy: d=2,q=64, k=F_{2^6}, J=F_{2^12}, |Omega|=36, ds=16, C=33;")
    print("            main 8<64 and SP 8<24 FAIL; smallest overdetermined")
    print("            trace instance in this family (s=4,q=16 gives |Omega|=8).")
    print("  s=16 toy: d=2,q=256,k=F_{2^8}, J=F_{2^16}, |Omega|=112,ds=32,C=65;")
    print("            main 16<64 and SP 16<24 FAIL; this is C10-E13/E16 toy.")
    print("  No dense rank at s=32 (|Omega|~512,130 cols,F_{2^20}) or s=64")
    print("  (|Omega|~2048,258 cols,F_{2^24}) is run.  No asymptotic claim is")
    print("  inferred from exhaustive small-field searches.")
    return True

# ---------------------------------------------------------------------------
# Section 1: formal definitions printed
# ---------------------------------------------------------------------------

def section1_definitions():
    print("\n" + "=" * 78)
    print("SECTION 1. FORMAL INTERPOLATION MAP, CODE, AND DESTRUCTIVE PUNCTURE")
    print("=" * 78)
    lines = [
        "Fix Omega subset k^x and nonzero R:Omega->J^x.  Let V={ (D,A) in",
        "J[T]^2 : deg D, deg A <= ds, D(0)=0 }, C=2ds+1 (columns A_0..A_ds,",
        "D_1..D_ds).  For I subset Omega (I=Omega\\E):",
        "  Phi_I : V -> J^I,   (D,A) |-> (D(z^s)+R(z)A(z))_{z in I},",
        "  M_I = matrix of Phi_I in monomial bases;  M_I is |I| x C.",
        "  Normalized affine system: D(z^s)+R(z)A(z)=0, D(0)=1, deg<=ds.",
        "  If (D*,A*) is the planted normalized solution on Omega, all",
        "  normalized solutions on I are (D*,A*)+v with v in ker M_I.",
        "  Hence coefficient non-uniqueness on I is ker M_I != 0 (affine",
        "  nullity C-rank M_I); baseline intrinsic ambiguity is C-rank M_Omega.",
        "Induced evaluation code (of differences of normalized solutions):",
        "  C_code = im M_Omega = { (D(z^s)+R(z)A(z))_{z in Omega} : v in V }.",
        "  dim C_code = r = rank M_Omega; its minimum distance is",
        "  d_min = min{ wt(Phi_Omega(v)) : v in V, Phi_Omega(v) != 0 }",
        "        = min{ |E| : rank M_{Omega\\E} < r }.",
        "Let H be h x n (h=n-r) with rows a basis of ker M_Omega^T (dual code).",
        "  c in C_code iff Hc=0;  H_E = columns of H indexed by E.",
        "  Exact rank identity: r - rank M_{Omega\\E} = |E| - rank(H_E).",
        "  (Proof: codewords of C_code supported in E are ker H_E on E, of",
        "  dimension |E|-rank(H_E).)",
        "Therefore E is destructive iff rank(H_E)<|E| (H_E dependent columns).",
        "Precise destructive-puncture levels used below:",
        "  P_kernel(E): rank M_{Omega\\E} < rank M_Omega  (new kernel",
        "               difference supported in E; rank drop = |E|-rank H_E).",
        "  P_coeff(E):  coefficient uniqueness fails.  If baseline kappa_Omega=0",
        "               this is equivalent to P_kernel.  If kappa_Omega>0 it",
        "               holds already at E=empty; report nullity growth.",
        "  P_exp(E):    exponent recovery is ambiguous/changes (relative to",
        "               planted x).  Checked in two distinct ways:",
        "               (a) two-round min-degree decoder output x_rec != x or",
        "                   rejects/out-of-range digits;",
        "               (b) table-level: exists (lambda',x'), x'!=x mod N,",
        "                   with lambda'(1+beta z)^x'=R(z) on I.  Equivalent",
        "                   to order of subgroup generated by",
        "                   (1+beta z)/(1+beta z0) on I being < N.",
        "  Every (a) or (b) requires some P_kernel event for fixed R (if",
        "  rank M_I=C, the normalized pair is unique; canonical root orders",
        "  then force x'=x); P_kernel does not imply P_exp (see experiments).",
        "  'Destructive puncture' below means P_kernel (new kernel / new",
        "  coefficient ambiguity); when P_exp is meant it is stated explicitly.",
        "Structured punctures compared: s-involution pairs {z,z^s}; F2-",
        "Frobenius orbits {z,z^2,...,z^{2^{kdeg-1}}} and unions; absolute trace",
        "hyperplanes {z in Omega: Tr_{k/F2}(a z)=b}; relative trace fibers",
        "{z in Omega: Tr_{k/F_s}(a z)=b}; multiplicative subgroup cosets;",
        "random subsets of matched sizes; random codim-2 trace intersections.",
    ]
    for ln in lines:
        print(ln)
    return True

# ---------------------------------------------------------------------------
# Section 2: s=8 exhaustive toy (F_{2^12})
# ---------------------------------------------------------------------------

def section2_small_toy():
    print("\n" + "=" * 78)
    print("SECTION 2. EXHAUSTIVE SMALL TOY: J=F_{2^12}, k=F_{2^6}, s=8, d=2")
    print("=" * 78)
    t0 = time.time()
    toy = setup_trace_instance(12, 0x1053, 8, 2, 6, 64, beta=2, c=1, eta=0)
    J = toy["J"]
    Omega = toy["Omega"]
    s = toy["s"]
    ds = toy["ds"]
    n = toy["n"]
    C = toy["C"]
    N = toy["N"]
    print(f"J=F_2^{toy['m']} (order {J.q}), k=F_{toy['qpar']} (degree {toy['kdeg']} over F_2), "
          f"d={toy['d']}, s={s}, q={toy['qpar']}, ds={ds}, N={N}, C={C}.")
    print(f"|Omega|={n}, 2ds={2*ds}, e0={toy['e0']}; beta={toy['beta']} not in k; "
          f"root_D={toy['root_D']} root_A={toy['root_A']} all not in k.")
    print(f"Field setup + Omega time: {time.time()-t0:.3f}s")

    # ---- x = 755: full rank, exact d_min = 4 ----
    xA, lamA = 755, 1
    set_planted(toy, xA, lamA)
    rankA, HA, rowsA, RvA, _ = get_dual(toy, xA, lamA)
    print("\n-- planted x=755, lambda=1 (full-rank control) --")
    print(f"digits={toy['digits']}; rank(M_Omega)={rankA}/{C}, "
          f"kappa_Omega={C-rankA}, h=n-r={n-rankA}")
    # rank formula check on a few sets
    formula_ok = True
    for E in [[], [0], [0, 1, 2, 3], [5, 17, 22, 30]]:
        Eset = set(E)
        zs = [Omega[i] for i in range(n) if i not in Eset]
        Rs = [RvA[i] for i in range(n) if i not in Eset]
        rowsS, _ = build_normalized_system(toy, zs, Rs)
        rS = rank_matrix(rowsS, C, J)
        rhs_expected = rankA - len(E) + rank_cols(HA, E, J)
        formula_ok = formula_ok and (rS == rhs_expected)
        bump("verification_checks")
    print(f"rank identity r-rank(M_S)=|E|-rank(H_E) verified on 4 sample E: {formula_ok}")
    # exact destructive counts k=1,2,3
    ex_counts = {}
    for k in (1, 2, 3):
        cnt = 0
        first = []
        for comb in itertools.combinations(range(n), k):
            r = rank_cols(HA, list(comb), J)
            if k - r > 0:
                cnt += 1
                if len(first) < 5:
                    first.append((comb, k - r))
        ex_counts[k] = cnt
        print(f"  exact destructive |E|={k}: {cnt}/{math.comb(n,k)}; first={first}")
    k4_total = math.comb(n, 4)
    print(f"  exact destructive |E|=4: all {k4_total}/{k4_total} (h=3, any 4 "
          f"H-columns dependent; rank drop >=1); d_min=4 exactly.")
    assert ex_counts[1] == 0 and ex_counts[2] == 0 and ex_counts[3] == 0
    # structured
    smap = [Omega.index(J.pow(z, s)) for z in Omega]
    sorbs = []
    seen = set()
    for i in range(n):
        if i in seen:
            continue
        j = smap[i]
        seen.add(i)
        seen.add(j)
        sorbs.append(tuple(sorted((i, j))) if i != j else (i,))
    s_dest = sum(1 for o in sorbs if len(o) - rank_cols(HA, list(o), J) > 0)
    print(f"  s-orbits: {len(sorbs)} pairs (sizes={dict(Counter(len(o) for o in sorbs))}); "
          f"destructive={s_dest}")
    def tr8(z):
        return trace_subfield_k(z, J, toy["kdeg"])
    trace_sets = []
    for a in toy["k_elems"][1:]:
        for b in (0, 1):
            E = tuple(i for i, z in enumerate(Omega) if tr8(J.mul(a, z)) == b)
            if E:
                trace_sets.append(E)
    trace_sizes = Counter(len(E) for E in trace_sets)
    trace_dest = sum(1 for E in trace_sets
                     if len(E) - rank_cols(HA, list(E), J) > 0)
    print(f"  absolute trace hyperplanes: {len(trace_sets)} sets, sizes "
          f"{min(trace_sizes)}..{max(trace_sizes)}, destructive={trace_dest}")
    # random punctures
    rng = random.Random(20261216)
    for e in (1, 2, 3, 4):
        trials = 200
        dcnt = 0
        for _ in range(trials):
            E = rng.sample(range(n), e)
            if e - rank_cols(HA, E, J) > 0:
                dcnt += 1
        print(f"  random punctures e={e}: destructive {dcnt}/{trials} "
              f"(exact fraction {1 if e==4 else ex_counts.get(e,0)}/"
              f"{math.comb(n,e) if e<4 else 1})")
    # decoder controls
    print("  decoder controls (two-round min-degree):")
    for label, E in [("E0", []), ("E4_any", [0, 1, 2, 3])]:
        info = decode_on_available(toy, xA, lamA, E)
        print(f"    {label} |E|={len(E)}: recovered={info['recovered']}, "
              f"xrec={info['xrec']}, rank={info['rank']}/{C}, "
              f"nullity={info['nullity']}, second_rank={info.get('second_rank')}, "
              f"degD2={info.get('degD2')}")
    diff = explicit_difference(toy, xA, lamA, [0, 1, 2, 3], rankA, rowsA)
    print(f"    explicit difference on E=[0,1,2,3]: residual weight={diff['weight']}, "
          f"support={diff['support']}, degA={diff['degA']}, degD={diff['degD']}, "
          f"ker_dim_S={diff['ker_dim_S']}, rank_drop={diff['rank_drop']}")
    # exponent change control at e=11 (deterministic random sample)
    rng2 = random.Random(11)
    rec_e10 = 0
    bad_e11 = 0
    example_E11 = None
    example_info11 = None
    for t in range(20):
        E10 = rng2.sample(range(n), 10)
        info10 = decode_on_available(toy, xA, lamA, E10)
        if info10["recovered"]:
            rec_e10 += 1
        E11 = rng2.sample(range(n), 11)
        info11 = decode_on_available(toy, xA, lamA, E11)
        if not info11["recovered"] and example_E11 is None:
            example_E11 = E11
            example_info11 = info11
        if not info11["recovered"]:
            bad_e11 += 1
    print(f"    exponent recovery boundary (x=755, 20 trials each): e=10 "
          f"recovered {rec_e10}/20; e=11 not recovered {bad_e11}/20")
    if example_E11 is not None:
        S11 = [i for i in range(n) if i not in set(example_E11)]
        subord11 = table_subgroup_order(toy, S11)
        print(f"    exponent-change example E11={example_E11}: xrec="
              f"{example_info11['xrec']} (planted 755), degD2="
              f"{example_info11.get('degD2')}, rank={example_info11['rank']}, "
              f"nullity={example_info11['nullity']}, subgroup_order(S)="
              f"{subord11}/{N}")
        bump("verification_checks")

    # ---- x = 1195: full rank, exact d_min = 3 ----
    xB, lamB = 1195, 1
    set_planted(toy, xB, lamB)
    rankB, HB, rowsB, RvB, _ = get_dual(toy, xB, lamB)
    print("\n-- planted x=1195, lambda=1 (explicit low-weight difference) --")
    print(f"digits={toy['digits']}; rank(M_Omega)={rankB}/{C}, "
          f"kappa_Omega={C-rankB}, h=n-r={n-rankB}")
    triples = []
    for comb in itertools.combinations(range(n), 3):
        r = rank_cols(HB, list(comb), J)
        if 3 - r > 0:
            triples.append((comb, 3 - r))
    exact_pairs = sum(1 for comb in itertools.combinations(range(n), 2)
                      if 2 - rank_cols(HB, list(comb), J) > 0)
    exact_singles = sum(1 for i in range(n) if rank_cols(HB, [i], J) == 0)
    print(f"  exact destructive counts: |E|=1: {exact_singles}/{n}, "
          f"|E|=2: {exact_pairs}/{math.comb(n,2)}, "
          f"|E|=3: {len(triples)}/{math.comb(n,3)}")
    print(f"  deterministic triples (all destructive): "
          f"{[(t[0], t[1]) for t in triples]}")
    print(f"  |E|=4: all {k4_total}/{k4_total} destructive (h=3); d_min=3 exactly.")
    assert len(triples) == 5 and exact_pairs == 0 and exact_singles == 0
    E3 = list(triples[0][0])
    info3 = decode_on_available(toy, xB, lamB, E3)
    diff3 = explicit_difference(toy, xB, lamB, E3, rankB, rowsB)
    S3 = [i for i in range(n) if i not in set(E3)]
    sub3 = table_subgroup_order(toy, S3)
    sub0 = table_subgroup_order(toy, list(range(n)))
    print(f"  explicit triple E={E3}: diff weight={diff3['weight']}, "
          f"support={diff3['support']}, degA={diff3['degA']}, degD={diff3['degD']}, "
          f"ker_dim_S={diff3['ker_dim_S']}, rank_drop={diff3['rank_drop']}")
    print(f"  decoder on E={E3}: recovered={info3['recovered']}, xrec={info3['xrec']}, "
          f"rank={info3['rank']}/{C}, nullity={info3['nullity']}, "
          f"second_rank={info3.get('second_rank')}, degD2={info3.get('degD2')}")
    print(f"  table-level subgroup order: full Omega {sub0}/{N}, "
          f"S=Omega\\E3 {sub3}/{N} (full => x unique mod N from table).")
    assert diff3["weight"] == 3 and info3["recovered"]
    assert sub0 == N and sub3 == N
    # structured checks for x=1195
    s_dest_B = sum(1 for o in sorbs if len(o) - rank_cols(HB, list(o), J) > 0)
    trace_dest_B = sum(1 for E in trace_sets
                       if len(E) - rank_cols(HB, list(E), J) > 0)
    print(f"  structured: s-pairs destructive={s_dest_B}/{len(sorbs)}; "
          f"trace hyperplanes destructive={trace_dest_B}/{len(trace_sets)} "
          f"(all sizes >=14 >= d_min=3).")

    # ---- baseline nullity case x = 1234 ----
    xC, lamC = 1234, 1
    set_planted(toy, xC, lamC)
    rankC, HC, rowsC, RvC, _ = get_dual(toy, xC, lamC)
    nsC, _, _ = nullspace(rowsC, C, J)
    print("\n-- planted x=1234, lambda=1 (baseline intrinsic coefficient ambiguity) --")
    print(f"rank(M_Omega)={rankC}/{C}, kappa_Omega={C-rankC}, h=n-r={n-rankC}; "
          f"kernel basis degree pairs (degA,degD)="
          f"{[(poly_deg_from_coeff(v[:ds+1]), poly_deg_from_coeff([0]+v[ds+1:])) for v in nsC]}")
    c1 = sum(1 for i in range(n) if rank_cols(HC, [i], J) == 0)
    c2 = sum(1 for comb in itertools.combinations(range(n), 2)
             if 2 - rank_cols(HC, list(comb), J) > 0)
    c3 = sum(1 for comb in itertools.combinations(range(n), 3)
             if 3 - rank_cols(HC, list(comb), J) > 0)
    infoC = decode_on_available(toy, xC, lamC, [])
    print(f"exact destructive |E|=1,2,3: {c1}, {c2}, {c3}; h=4 => d_min in {{4,5}} "
          f"(not settled here); baseline decoder recovered={infoC['recovered']}, "
          f"xrec={infoC['xrec']}, nullity={infoC['nullity']}, "
          f"second_rank={infoC.get('second_rank')}, degD2={infoC.get('degD2')}")
    print(f"Section 2 elapsed: {time.time()-t0:.3f}s")
    return {
        "n": n, "C": C, "x755": {"rank": rankA, "dmin": 4, "counts": ex_counts},
        "x1195": {"rank": rankB, "dmin": 3, "triples": [t[0] for t in triples]},
        "x1234": {"rank": rankC, "kappa": C - rankC},
    }

# ---------------------------------------------------------------------------
# Section 3: C10-E13/E16 toy s=16 (F_{2^16})
# ---------------------------------------------------------------------------

def section3_c10_toy():
    print("\n" + "=" * 78)
    print("SECTION 3. C10-E13/E16 TOY: J=F_{2^16}, k=F_{2^8}, s=16, d=2")
    print("=" * 78)
    t0 = time.time()
    toy = setup_trace_instance(16, 0x1100B, 16, 2, 8, 256, beta=2, c=1, eta=0)
    J = toy["J"]
    Omega = toy["Omega"]
    s = toy["s"]
    ds = toy["ds"]
    n = toy["n"]
    C = toy["C"]
    N = toy["N"]
    print(f"J=F_2^{toy['m']} (order {J.q}), k=F_{toy['qpar']} (degree {toy['kdeg']} over F_2), "
          f"d={toy['d']}, s={s}, q={toy['qpar']}, ds={ds}, N={N}, C={C}.")
    print(f"|Omega|={n}, 2ds={2*ds}, e0={toy['e0']}; beta={toy['beta']} not in k; "
          f"root_D={toy['root_D']} root_A={toy['root_A']} all not in k.")
    print(f"NOTE: s=16 < 32d=64 (main) and s=16 < 8d+8=24 (SP h=1); exact toy.")
    print(f"Field setup + Omega time: {time.time()-t0:.3f}s")
    def tr16(z):
        return trace_subfield_k(z, J, toy["kdeg"])
    # Precompute structured families independent of planted x
    smap = [Omega.index(J.pow(z, s)) for z in Omega]
    fixed = [i for i in range(n) if smap[i] == i]
    sorbs = []
    seen = set()
    for i in range(n):
        if i in seen:
            continue
        j = smap[i]
        seen.add(i)
        seen.add(j)
        sorbs.append(tuple(sorted((i, j))) if i != j else (i,))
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
    trace_sets = []
    size48_info = []
    for a in toy["k_elems"][1:]:
        for b in (0, 1):
            E = tuple(i for i, z in enumerate(Omega) if tr16(J.mul(a, z)) == b)
            if E:
                trace_sets.append((a, b, E))
                if len(E) == 48:
                    size48_info.append((a, b, E))
    # relative trace fibers Tr_{k/F_s}(w)=w+w^s, grouped efficiently
    rel_sets = set()
    for a in toy["k_elems"][1:]:
        groups = {}
        for i, z in enumerate(Omega):
            w = J.mul(a, z)
            tval = J.add(w, J.pow(w, s))
            groups.setdefault(tval, []).append(i)
        for idxs in groups.values():
            rel_sets.add(tuple(idxs))
    rel_list = sorted(rel_sets, key=lambda x: (len(x), x))
    # multiplicative subgroup cosets of k^x
    kgen = None
    for g in toy["k_elems"]:
        if g == 0:
            continue
        if 255 // math.gcd(255, J.log[g]) == 255:
            kgen = g
            break
    klog = {}
    y = 1
    for e in range(255):
        klog[y] = e
        y = J.mul(y, kgen)
    coset_sets = []
    for dd in (3, 5, 15, 17, 51, 85, 255):
        for r in range(dd):
            E = tuple(i for i, z in enumerate(Omega) if klog[z] % dd == r)
            if E:
                coset_sets.append((dd, r, E))
    # F2-orbit unions size <= 48 (all combinations k=1..6)
    orbit_union_list = []
    for k in range(1, 7):
        for comb in itertools.combinations(range(len(forbs)), k):
            E = tuple(sorted(i for oi in comb for i in forbs[oi]))
            if len(E) <= 48:
                orbit_union_list.append((comb, E))

    results = {}
    for x, lamlog, label in [(31415, 4321, "E16"), (40000, 1234, "E13")]:
        lam = J.exp[lamlog]
        set_planted(toy, x, lam)
        rank_full, Hcols, rows_full, Rv_full, _ = get_dual(toy, x, lam)
        h = n - rank_full
        kappa = C - rank_full
        ns_full, _, _ = nullspace(rows_full, C, J)
        deg_pairs = sorted((poly_deg_from_coeff(v[:ds+1]),
                            poly_deg_from_coeff([0] + v[ds+1:])) for v in ns_full)
        print(f"\n=== {label}: planted x={x}, lambda=exp[{lamlog}], "
              f"digits={toy['digits']} ===")
        print(f"Baseline: rank(M_Omega)={rank_full}/{C}, kappa_Omega={kappa}, "
              f"r_code={rank_full}, h=n-r={h}, rate={rank_full/n:.4f}")
        print(f"  normalized kernel basis degree pairs (degA,degD): {deg_pairs}")
        info0 = decode_on_available(toy, x, lam, [])
        print(f"  baseline decode E=0: recovered={info0['recovered']}, "
              f"xrec={info0['xrec']}, rank={info0['rank']}, nullity={info0['nullity']}, "
              f"second_rank={info0.get('second_rank')}, degD2={info0.get('degD2')}, "
              f"residues={info0.get('residues')}, H={info0.get('H')}")
        # formula checks
        formula_ok = True
        rngf = random.Random(77)
        for E in [[]] + [rngf.sample(range(n), e) for e in (1, 2, 8, 48, 49)]:
            Eset = set(E)
            zs = [Omega[i] for i in range(n) if i not in Eset]
            Rs = [Rv_full[i] for i in range(n) if i not in Eset]
            rowsS, _ = build_normalized_system(toy, zs, Rs)
            rS = rank_matrix(rowsS, C, J)
            expected = rank_full - len(E) + rank_cols(Hcols, E, J)
            formula_ok = formula_ok and (rS == expected)
            bump("verification_checks")
        print(f"  rank identity verified on 6 sets (incl e=48,49): {formula_ok}")
        # exact singles and pairs
        singles_dest = [i for i in range(n) if rank_cols(Hcols, [i], J) == 0]
        pairs_dest = 0
        for i, j in itertools.combinations(range(n), 2):
            if 2 - rank_cols(Hcols, [i, j], J) > 0:
                pairs_dest += 1
        print(f"  exact destructive singles: {len(singles_dest)}/{n}; "
              f"exact destructive pairs: {pairs_dest}/{math.comb(n,2)}")
        # trace hyperplanes summary
        tsize = Counter(len(E) for _, _, E in trace_sets)
        by_size = {}
        tdest = 0
        for a, b, E in trace_sets:
            r = rank_cols(Hcols, list(E), J)
            dr = len(E) - r
            if dr > 0:
                tdest += 1
            rec_s = by_size.setdefault(len(E), [0, 999, 0])
            rec_s[0] += 1
            rec_s[1] = min(rec_s[1], dr)
            rec_s[2] = max(rec_s[2], dr)
        print(f"  absolute trace hyperplanes: {len(trace_sets)} sets, "
              f"destructive={tdest}/{len(trace_sets)}; size histogram="
              f"{dict(sorted(tsize.items()))}")
        print(f"    per-size (count, min_drop, max_drop): "
              f"{ {k: tuple(v) for k, v in sorted(by_size.items())} }")
        # size-48 trace hyperplanes exact codeword & difference
        trace48 = [E for a, b, E in size48_info]
        sclosed48 = sum(1 for E in trace48
                        if all(smap[i] in set(E) for i in E))
        min_w_trace48 = 999
        best_trace48 = None
        trace48_details = []
        for a, b, E in size48_info:
            diff = explicit_difference(toy, x, lam, list(E), rank_full, rows_full)
            trace48_details.append((a, b, diff["rank_drop"], diff["weight"],
                                    diff["degA"], diff["degD"]))
            if diff["weight"] < min_w_trace48:
                min_w_trace48 = diff["weight"]
                best_trace48 = (a, b, diff)
        print(f"    size-48 trace hyperplanes: 4 sets, s-closed={sclosed48}/4; "
              f"details (a,b,drop,minweight,degA,degD)={trace48_details}")
        print(f"    explicit min-weight difference in size-48 trace hyperplane: "
              f"a={best_trace48[0]}, b={best_trace48[1]}, weight="
              f"{best_trace48[2]['weight']}, support(size)="
              f"{len(best_trace48[2]['support'])}, support[:12]="
              f"{best_trace48[2]['support'][:12]}")
        # F2 single orbits and unions<=48
        single_orbs_dest = sum(1 for o in forbs
                               if len(o) - rank_cols(Hcols, list(o), J) > 0)
        print(f"  F2-Frobenius orbits: {len(forbs)} orbits, sizes="
              f"{dict(Counter(len(o) for o in forbs))}; destructive single "
              f"orbits={single_orbs_dest}/{len(forbs)} (orbit 0 indices={forbs[0]})")
        union_dest = []
        for comb, E in orbit_union_list:
            dr = len(E) - rank_cols(Hcols, list(E), J)
            if dr > 0:
                diff = explicit_difference(toy, x, lam, list(E), rank_full, rows_full)
                union_dest.append((comb, len(E), dr, diff["weight"]))
        print(f"    all F2-orbit-closed unions of size<=48: tested "
              f"{len(orbit_union_list)}; destructive={len(union_dest)}; "
              f"details (orbit_indices,size,drop,weight)={union_dest}")
        # s-pair structured checks
        s_dest = sum(1 for o in sorbs if len(o) - rank_cols(Hcols, list(o), J) > 0)
        rng_sp = random.Random(99)
        sp_rows = []
        for k in (1, 2, 4, 8, 12, 16, 20, 24):
            dcnt = 0
            for _ in range(20):
                sel = rng_sp.sample(sorbs, k)
                E = [i for p in sel for i in p]
                if len(E) - rank_cols(Hcols, E, J) > 0:
                    dcnt += 1
            sp_rows.append((2 * k, dcnt))
        # note trace48 sets are s-closed
        print(f"  s-involution (z->z^s): fixed points in Omega={len(fixed)}, "
              f"pairs={len(sorbs)}; destructive single pairs={s_dest}/{len(sorbs)}; "
              f"all 4 size-48 trace hyperplanes s-closed? {sclosed48==4}")
        print(f"    random unions of k s-pairs (size, destructive/20): {sp_rows} "
              f"(structured s-closed trace48 of size48 destructive; random missed)")
        # relative trace fibers
        rel_sizes = Counter(len(E) for E in rel_list)
        rel_dest = sum(1 for E in rel_list
                       if len(E) - rank_cols(Hcols, list(E), J) > 0)
        print(f"  relative trace fibers (distinct): {len(rel_list)} sets, sizes "
              f"{dict(sorted(rel_sizes.items()))}, destructive={rel_dest}")
        # multiplicative cosets
        coset_dest = sum(1 for dd, r, E in coset_sets
                         if len(E) - rank_cols(Hcols, list(E), J) > 0)
        coset_sizes = Counter(len(E) for _, _, E in coset_sets)
        print(f"  multiplicative subgroup cosets of k^x: {len(coset_sets)} "
              f"nonempty cosets, sizes {dict(sorted(coset_sizes.items()))}, "
              f"destructive={coset_dest}")
        # random codim2 trace intersections
        rng_c2 = random.Random(7)
        ke = toy["k_elems"][1:]
        c2_dest = 0
        c2_tested = 0
        c2_sizes = []
        for _ in range(1000):
            a, c = rng_c2.sample(ke, 2)
            b1 = rng_c2.randrange(2)
            b2 = rng_c2.randrange(2)
            E = [i for i, z in enumerate(Omega)
                 if tr16(J.mul(a, z)) == b1 and tr16(J.mul(c, z)) == b2]
            if not E:
                continue
            c2_tested += 1
            c2_sizes.append(len(E))
            if len(E) - rank_cols(Hcols, E, J) > 0:
                c2_dest += 1
        print(f"  random codim-2 absolute trace intersections: tested={c2_tested}, "
              f"sizes {min(c2_sizes)}..{max(c2_sizes)}, destructive={c2_dest}")
        # random punctures across row-shortage boundary h=n-r
        rng_rp = random.Random(123)
        e_list = [e for e in (1, 2, 3, 5, 10, 20, 30, 40, 47, 48, 49, 50, 51, 56, 64)
                  if e <= n]
        rp_rows = []
        for e in e_list:
            trials = 100 if e <= 51 else 30
            dcnt = 0
            maxdr = 0
            for _ in range(trials):
                E = rng_rp.sample(range(n), e)
                dr = e - rank_cols(Hcols, E, J)
                if dr > 0:
                    dcnt += 1
                    maxdr = max(maxdr, dr)
            rp_rows.append((e, dcnt, trials, maxdr))
        print(f"  random punctures (e, destructive, trials, max_drop), row-shortage "
              f"guarantee starts at e>h={h}:")
        print(f"    {rp_rows}")
        # ---- decoder controls ----
        print("  decoder/recovery controls:")
        ctrl_sets = [("E0", []), ("pair", [0, 1]),
                     ("F2_orbit0", list(forbs[0])),
                     ("trace48", list(size48_info[0][2]))]
        if union_dest:
            comb0 = union_dest[0][0]
            E_union = [i for oi in comb0 for i in forbs[oi]]
            ctrl_sets.append(("F2union48", sorted(E_union)))
        rng_ctrl = random.Random(123)
        E_rand48 = rng_ctrl.sample(range(n), 48)
        ctrl_sets.append(("random48", E_rand48))
        if label == "E16":
            forbs10 = [i for oi in range(10) for i in forbs[oi]]
            ctrl_sets.append(("F2union80_expchange", sorted(forbs10)))
        else:
            # trace hyperplane a=7401,b=1 size62 and F2-union of first 8 orbits (size64)
            E62 = [i for i, z in enumerate(Omega) if tr16(J.mul(7401, z)) == 1]
            ctrl_sets.append(("trace62_expchange", E62))
            forbs8 = [i for oi in range(8) for i in forbs[oi]]
            ctrl_sets.append(("F2union64_expchange", sorted(forbs8)))
        for name, E in ctrl_sets:
            info = decode_on_available(toy, x, lam, E)
            S = [i for i in range(n) if i not in set(E)]
            subord = table_subgroup_order(toy, S)
            print(f"    {name}: |E|={len(E)}, recovered={info['recovered']}, "
                  f"xrec={info['xrec']}, rank={info['rank']}, nullity={info['nullity']}, "
                  f"second_rank={info.get('second_rank')}, degD2={info.get('degD2')}, "
                  f"subgroup_order={subord}/{N}")
        # explicit difference for F2 union and trace48 already computed; print summary
        if union_dest:
            print(f"    explicit F2union48 difference: E size={union_dest[0][1]}, "
                  f"drop={union_dest[0][2]}, weight={union_dest[0][3]}")
        results[label] = {
            "x": x, "rank": rank_full, "kappa": kappa, "h": h,
            "trace48_minweight": min_w_trace48, "union_dest": union_dest,
            "trace_dest": tdest, "single_pairs_dest": pairs_dest,
        }
    print(f"Section 3 elapsed: {time.time()-t0:.3f}s")
    return results

# ---------------------------------------------------------------------------
# Section 4: summary, verification, cost accounting
# ---------------------------------------------------------------------------

def section4_summary(res2, res3):
    print("\n" + "=" * 78)
    print("SECTION 4. EXACT SUMMARY, VERIFICATION AND COST ACCOUNTING")
    print("=" * 78)
    print("Exact counts from this run:")
    print(f"  s=8 toy (n={res2['n']}, C={res2['C']}):")
    print(f"    x=755:  rank={res2['x755']['rank']}/{res2['C']}, kappa=0, "
          f"exact d_min=4, destructive counts k=1,2,3 = "
          f"{res2['x755']['counts'][1]},{res2['x755']['counts'][2]},"
          f"{res2['x755']['counts'][3]}, k=4 = all 58905.")
    print(f"    x=1195: rank={res2['x1195']['rank']}/{res2['C']}, kappa=0, "
          f"exact d_min=3, 5 destructive triples={res2['x1195']['triples']}.")
    print(f"    x=1234: rank={res2['x1234']['rank']}/{res2['C']}, "
          f"kappa={res2['x1234']['kappa']} (baseline ambiguity).")
    for label in ("E16", "E13"):
        r = res3[label]
        print(f"  s=16 toy {label} (n=112, C=65): x={r['x']}, rank={r['rank']}, "
              f"kappa={r['kappa']}, h={r['h']}; exact singles/pairs destructive=0/0; "
              f"trace hyperplanes destructive={r['trace_dest']}/510; "
              f"size48 trace min weight={r['trace48_minweight']}; "
              f"F2-union<=48 destructive={len(r['union_dest'])} (all size48).")
    print()
    print("Claimed-budget comparison and stopping rule:")
    print("  C10-E13 main-lemma uniform budget at smallest main row d=2,s=64 is")
    print("  e_max=2 (e_crit=3).  At s=16 and s=8 toys the main formula gives")
    print("  negative thresholds (e_max=-4,-5) and s<32d; SP h=1 also fails.")
    print("  Exact coefficient-kernel threshold d_min in toys: s=8: 3 or 4")
    print("  (explicit weight-3 difference x=1195, weight-4 x=755); s=16:")
    print("  explicit weight-47 difference (x=40000 size48 trace hyperplane),")
    print("  weight-48 differences (x=31415), and exact random row-shortage")
    print("  thresholds e=49 (x=31415,h=48) / e=51 (x=40000,h=50).")
    print("  A single explicit low-weight difference exists (weight 3 at s=8;")
    print("  weight 47 at s=16 toy); it defeats any uniform erasure budget")
    print("  e>=that weight *if such budget were claimed for this toy*, but")
    print("  these toy parameters violate theorem margins and are NOT evidence")
    print("  against e_max=2 at d=2,s=64.  Stopping rule applied: no uniform")
    print("  budget for the toy is claimed beyond the exact counterexample;")
    print("  no low-weight difference at theorem parameters was constructed.")
    print("  At exact d_min, decoder still recovered x in tested sets (extra")
    print("  difference degD > canonical degD); exponent-change controls")
    print("  occur at larger size (s=8: e=11 random; s=16 E13: trace size62")
    print("  and F2-union size64; s=16 E16: F2-union size80), where subgroup")
    print("  order of ratios on remaining S is still full N (table still")
    print("  identifies x mod N); failure is min-degree/coefficient selection.")
    print()
    print("Cost accounting (measured this run; no asymptotic extrapolation):")
    print(f"  interpolation maps built: {COST['matrix_builds']} calls, "
          f"{COST['matrix_entries']} matrix entries assembled")
    print(f"  full matrix ranks: {COST['rank_matrix_calls']} calls, "
          f"{COST['rank_matrix_cells']} cells")
    print(f"  parity-H puncture rank tests: {COST['rank_cols_calls']} calls, "
          f"sum h*e^2 charge={COST['rank_cols_h_e_sq']} field-op units")
    print(f"  exact nullspace/RREF calls: {COST['nullspace_calls']} calls, "
          f"{COST['nullspace_cells']} cells")
    print(f"  decoder solves: {COST['solve_calls']} linear solves "
          f"({COST['solve_cells']} cells), {COST['decoder_calls']} decoder calls, "
          f"{COST['decoder_row_equations']} row-equation charges")
    print(f"  final verification checks: {COST['verification_checks']}")
    print("  exhaustive search only at s=8 (all 1/2/3-subsets; all 6475")
    print("  F2-orbit-closed unions <=48 and all 510 trace hyperplanes at s=16);")
    print("  random samples are labelled trials, never asymptotic claims.")
    print("  Paper-scale incidence cost (basic n^14, adaptive n^9.6618) is")
    print("  unchanged; no O(n^(1/3)), sub-rho, practical ECDLP, or new")
    print("  exponent claim is made.")
    print(f"\nTotal internal runtime: {time.time()-T0:.3f} s")


def main():
    print("c11_binary_puncture_toy.py -- deterministic exact toy diagnostics")
    print("No O(n^(1/3)), sub-rho, practical ECDLP, or leading-exponent claim.")
    print("Pure Python stdlib; all fixtures are tiny exact field diagnostics.")
    section0_analytic()
    section1_definitions()
    res2 = section2_small_toy()
    res3 = section3_c10_toy()
    section4_summary(res2, res3)


if __name__ == "__main__":
    main()
