#!/usr/bin/env python3
"""
Smallest exact falsifiable study of complementarity (LCP) formulations with
certified pivot behaviour for tiny Boolean arithmetic / elliptic gadgets.

Scope and warning
-----------------
This is a finite, exact-rational feasibility/obstruction study for the
Priority-9 direction of CODEX_NEXT_IDEAS_5.md.  It does NOT claim an
O(n^(1/3)) algorithm, an ECDLP break, or a polynomial-time solver for the
compiled inverse problems.  Every instance has D <= 14 variables except one
explicitly labelled D=15 family member; all numbers are exact Python
integers/Fractions.

LCP convention
--------------
Find z in R^D, w in R^D with
    w = M z + q,   z >= 0,   w >= 0,   z_i w_i = 0  for all i.
An active-set mask S means w_S = 0 and z_{complement S} = 0; then
M[S,S] z_S = -q_S.  We enumerate all 2^D masks exactly (for triangular
matrices with diagonal +/-1, every principal submatrix is nonsingular and
the solve is integer forward substitution; otherwise exact Fraction
Gaussian elimination is used and singular masks are reported).

Formulations
------------
TR : orthogonal ReLU/complementarity rows
     * free input bit:  w_i = 1 - z_i              (diag -1, forces {0,1})
     * pinned input:    w_i = z_i - b              (diag +1, forces z_i=b)
     * ReLU gate g=max(0,c+sum a_j z_j):
                        w_g = z_g - (c+sum a_j z_j) (diag +1, unique g)
     * output pin (affine y = target):
                        w_l = (y-target) - l, w_u = (target-y) - u
                        (two diag -1 helpers; forces y=target and l=u=0)
BI : binary-indicator + linear-equality rows
     * free bit:        w_i = 1 - z_i              (diag -1)
     * pinned output bit: w_i = z_i - b            (diag +1)
     * equality h(bits)=0:
                        w_l = h - l,  w_u = -h - u (two diag -1 helpers;
                        feasibility forces h=0 and l=u=0)
All matrices built here are lower triangular with diagonal entries +/-1
after the natural variable ordering (inputs, gates/helper pairs).  Hence
all principal submatrices are nonsingular, and exact integer solutions are
enumerated without any numerical precision issues.

Solvers used for pivot counts
-----------------------------
* Exact Lemke complementary pivoting, covering vector d=(1,...,1), initial
  variable z0, entering variable forced as the complement of the leaving
  variable, and a full lexicographic ratio test (symbolic perturbation
  q_i -> q_i + eps^(i+1)).  Pivot count includes the initial z0 pivot and
  the final pivot in which z0 leaves.  Lemke is NOT guaranteed polynomial
  and not guaranteed even to terminate at a solution on general LCPs; we
  report SOLUTION / RAY / CYCLE / LIMIT and pivot counts as observed.
* Murty least-index principal pivoting for P-matrix controls.  Finite for
  P-matrices (Murty), with known exponential worst-case pivot counts; no
  polynomial guarantee is claimed or tested.
* The exact 2^D active-set enumeration is an exhaustive exponential oracle
  used to certify solution sets on these tiny instances, not a solver
  proposal.

Run:  python complementarity_pivot_toy.py > complementarity_pivot_output.txt
"""

from __future__ import annotations

import itertools
import random
import sys
import time
from collections import Counter
from fractions import Fraction
from pathlib import Path

# ---------------------------------------------------------------------------
# Exact linear algebra
# ---------------------------------------------------------------------------


def det_bareiss(mat):
    """Exact determinant of an integer matrix via fraction-free Bareiss."""
    n = len(mat)
    if n == 0:
        return 1
    if n == 1:
        return mat[0][0]
    a = [row[:] for row in mat]
    sign = 1
    prev = 1
    for k in range(n - 1):
        if a[k][k] == 0:
            swap = None
            for r in range(k + 1, n):
                if a[r][k] != 0:
                    swap = r
                    break
            if swap is None:
                return 0
            a[k], a[swap] = a[swap], a[k]
            sign = -sign
        piv = a[k][k]
        for i in range(k + 1, n):
            aik = a[i][k]
            for j in range(k + 1, n):
                a[i][j] = (a[i][j] * piv - aik * a[k][j]) // prev
            a[i][k] = 0
        prev = piv
    return sign * a[n - 1][n - 1]


def principal_submatrix(mat, idx):
    return [[mat[i][j] for j in idx] for i in idx]


def solve_linear_exact(mat, rhs):
    """Exact Gaussian elimination over Fractions.  Returns None if singular."""
    n = len(mat)
    if n == 0:
        return []
    a = [[Fraction(mat[i][j]) for j in range(n)] + [Fraction(rhs[i])] for i in range(n)]
    row = 0
    where = [-1] * n
    for col in range(n):
        piv = None
        for r in range(row, n):
            if a[r][col] != 0:
                piv = r
                break
        if piv is None:
            continue
        a[row], a[piv] = a[piv], a[row]
        pv = a[row][col]
        for j in range(col, n + 1):
            a[row][j] /= pv
        for r in range(n):
            if r != row and a[r][col] != 0:
                fac = a[r][col]
                for j in range(col, n + 1):
                    a[r][j] -= fac * a[row][j]
        where[col] = row
        row += 1
    # consistent?  For square singular systems, finite solution iff no 0=nonzero
    for r in range(row, n):
        if all(a[r][c] == 0 for c in range(n)) and a[r][n] != 0:
            return None
    if row < n:
        return None  # singular (non-unique or inconsistent); report separately
    x = [Fraction(0)] * n
    for col in range(n):
        x[col] = a[where[col]][n]
    return x


def is_lower_triangular_pm1(mat):
    n = len(mat)
    for i in range(n):
        if mat[i][i] not in (1, -1):
            return False
        for j in range(i + 1, n):
            if mat[i][j] != 0:
                return False
    return True


def solve_lower_pm1_active(mat, q, active):
    """Solve M[S,S] z_S = -q_S for lower-triangular M with diag +/-1.
    Returns an integer list z of length D (zeros outside S)."""
    D = len(q)
    z = [0] * D
    prev = []
    for i in active:  # active must be sorted ascending
        row = mat[i]
        acc = -q[i]
        for j in prev:
            acc -= row[j] * z[j]
        # diagonal is +/-1, so the division is exact
        assert acc % row[i] == 0
        z[i] = acc // row[i]
        prev.append(i)
    return z


def mat_vec(mat, z):
    return [sum(mat[i][j] * z[j] for j in range(len(z))) for i in range(len(mat))]


# ---------------------------------------------------------------------------
# Exact active-set enumeration
# ---------------------------------------------------------------------------


def enumerate_lcp(mat, q, label="", collect_fractional=False):
    """Enumerate all LCP solutions by all 2^D active sets.

    Mask bit i = 1 means i in S (w_i = 0, z_i free); bit 0 means z_i = 0.
    For lower-triangular diag +/-1 matrices solutions are exact integers and
    every principal submatrix is nonsingular.
    """
    D = len(q)
    fast = is_lower_triangular_pm1(mat) and all(
        isinstance(x, int) for x in q
    )
    sol_counts = {}
    singular = 0
    feasible_masks = 0
    masks_tested = 0
    # Precompute active lists lazily; D <= 15.
    for mask in range(1 << D):
        masks_tested += 1
        active = [i for i in range(D) if (mask >> i) & 1]
        if fast:
            z = solve_lower_pm1_active(mat, q, active)
            ok = True
            for i in active:
                if z[i] < 0:
                    ok = False
                    break
            if not ok:
                continue
            # w_i for i not in active: (M z + q)_i
            w_non = []
            ok = True
            active_set = set(active)
            for i in range(D):
                if i in active_set:
                    continue
                # lower triangular: only j < i contribute
                val = q[i]
                row = mat[i]
                for j in active:
                    if j >= i:
                        break
                    val += row[j] * z[j]
                if val < 0:
                    ok = False
                    break
                w_non.append(val)
            if not ok:
                continue
            feasible_masks += 1
            sol = tuple(Fraction(v) for v in z)
            sol_counts[sol] = sol_counts.get(sol, 0) + 1
        else:
            # general exact solve
            if active:
                sub = principal_submatrix(mat, active)
                rhs = [-q[i] for i in active]
                sol = solve_linear_exact(sub, rhs)
                if sol is None:
                    singular += 1
                    continue
            else:
                sol = []
            z = [Fraction(0)] * D
            for pos, i in enumerate(active):
                z[i] = sol[pos]
            if any(z[i] < 0 for i in active):
                continue
            w = mat_vec(mat, z)
            w = [w[i] + Fraction(q[i]) for i in range(D)]
            if any(w[i] < 0 for i in range(D)):
                continue
            feasible_masks += 1
            sol = tuple(z)
            sol_counts[sol] = sol_counts.get(sol, 0) + 1
    solutions = sorted(sol_counts.keys(), key=lambda t: tuple((v.numerator, v.denominator) for v in t))
    return {
        "label": label,
        "D": D,
        "fast_triangular": fast,
        "masks_tested": masks_tested,
        "feasible_masks": feasible_masks,
        "singular_masks": singular,
        "solutions": solutions,
        "mask_counts": sol_counts,
        "num_solutions": len(solutions),
    }


def triangular_branch_solve(mat, q):
    """Exact deterministic forward solver for lower-triangular diag +/-1 LCP.

    Public fixed rule: scan variables in natural order.
      * diag +1 row: unique value z_i=max(0,-rest).
      * diag -1 row: rest<0 infeasible; rest=0 forces z_i=0; rest>0 branches
        in the fixed order z_i=0 first, then z_i=rest.
    Returns None if the matrix is not lower-triangular diag +/-1.
    Counts DFS nodes and branch events (not a polynomial-time claim: the
    number of negative-diagonal rows r can require up to 2^r leaves).
    """
    D = len(q)
    if not is_lower_triangular_pm1(mat) or not all(isinstance(v, int) for v in q):
        return None
    sols = set()
    z = [0] * D
    nodes = 0
    branch_events = 0
    max_active_branches = 0

    def dfs(i, active_branches):
        nonlocal nodes, branch_events, max_active_branches
        nodes += 1
        if active_branches > max_active_branches:
            max_active_branches = active_branches
        if i == D:
            sols.add(tuple(Fraction(v) for v in z))
            return
        row = mat[i]
        rest = q[i] + sum(row[j] * z[j] for j in range(i))
        if row[i] == 1:
            z[i] = -rest if rest < 0 else 0
            dfs(i + 1, active_branches)
        else:
            if rest < 0:
                pass
            elif rest == 0:
                z[i] = 0
                dfs(i + 1, active_branches)
            else:
                branch_events += 1
                z[i] = 0
                dfs(i + 1, active_branches + 1)
                z[i] = rest
                dfs(i + 1, active_branches + 1)
        z[i] = 0

    dfs(0, 0)
    return {
        "num_solutions": len(sols),
        "solutions": sols,
        "nodes": nodes,
        "branch_events": branch_events,
        "max_active_branches": max_active_branches,
        "negative_diagonal_rows": sum(1 for i in range(D) if mat[i][i] < 0),
    }


def verify_lcp(mat, q, z):
    D = len(q)
    w = [sum(mat[i][j] * z[j] for j in range(D)) + q[i] for i in range(D)]
    ok_nonneg = all(v >= 0 for v in z) and all(v >= 0 for v in w)
    ok_comp = all(z[i] * w[i] == 0 for i in range(D))
    return ok_nonneg and ok_comp, w


# ---------------------------------------------------------------------------
# Matrix property checks (exact)
# ---------------------------------------------------------------------------


def matrix_properties(mat, q, max_minor_dim=9):
    D = len(mat)
    diag = [mat[i][i] for i in range(D)]
    nnz = sum(1 for row in mat for v in row if v != 0)
    max_abs_M = max((abs(v) for row in mat for v in row), default=0)
    max_abs_q = max((abs(v) for v in q), default=0)
    max_bits = max([1] + [abs(v).bit_length() for row in mat for v in row] + [abs(v).bit_length() for v in q])
    lower = all(mat[i][j] == 0 for i in range(D) for j in range(i + 1, D))
    upper = all(mat[i][j] == 0 for i in range(D) for j in range(i))
    symmetric = all(mat[i][j] == mat[j][i] for i in range(D) for j in range(D))
    neg_diag = [i for i in range(D) if diag[i] <= 0]
    pos_diag = [i for i in range(D) if diag[i] > 0]
    zero_diag = [i for i in range(D) if diag[i] == 0]

    # P-matrix: all principal minors > 0
    p_info = {"is_P": None, "witness": None, "min_minor": None, "minors_checked": 0}
    if neg_diag:
        i = neg_diag[0]
        p_info.update(is_P=False, witness=f"1x1 principal minor M[{i},{i}]={diag[i]}<=0", min_minor=diag[i], minors_checked=1)
    elif D <= max_minor_dim:
        min_minor = None
        bad = None
        checked = 0
        for mask in range(1, 1 << D):
            idx = [i for i in range(D) if (mask >> i) & 1]
            d = det_bareiss(principal_submatrix(mat, idx))
            checked += 1
            if min_minor is None or d < min_minor:
                min_minor = d
            if d <= 0 and bad is None:
                bad = (idx, d)
        p_info.update(
            is_P=(bad is None),
            witness=(None if bad is None else f"principal submatrix {bad[0]} det={bad[1]}<=0"),
            min_minor=min_minor,
            minors_checked=checked,
        )
    elif (lower or upper) and all(v > 0 for v in diag):
        p_info.update(
            is_P=True,
            witness="lower/upper triangular with positive diagonal: every principal minor is a product of positive diagonal entries",
            min_minor=min(diag),
            minors_checked=0,
        )

    # Positive definiteness of the symmetric part S=(M+M^T)/2, tested via
    # leading principal minors of B=M+M^T (B=2S).
    B = [[mat[i][j] + mat[j][i] for j in range(D)] for i in range(D)]
    pd_info = {"is_PD": None, "witness": None}
    if any(d <= 0 for d in diag):
        i = next(i for i in range(D) if diag[i] <= 0)
        pd_info.update(is_PD=False, witness=f"diagonal M[{i},{i}]={diag[i]}<=0")
    else:
        ok = True
        witness = None
        for k in range(1, D + 1):
            d = det_bareiss(principal_submatrix(B, list(range(k))))
            if d <= 0:
                ok = False
                witness = f"leading {k}x{k} minor of M+M^T is {d}<=0"
                break
        pd_info.update(is_PD=ok, witness=(None if ok else witness))

    # Monotone / PSD symmetric part: all principal minors of B >= 0.
    mono_info = {"is_PSD": None, "witness": None}
    if any(d < 0 for d in diag):
        i = next(i for i in range(D) if diag[i] < 0)
        mono_info.update(is_PSD=False, witness=f"diagonal M[{i},{i}]={diag[i]}<0")
    elif D <= max_minor_dim:
        bad = None
        for mask in range(1, 1 << D):
            idx = [i for i in range(D) if (mask >> i) & 1]
            d = det_bareiss(principal_submatrix(B, idx))
            if d < 0:
                bad = (idx, d)
                break
        if bad is None:
            mono_info.update(is_PSD=True, witness=None)
        else:
            mono_info.update(is_PSD=False, witness=f"principal submatrix {bad[0]} of M+M^T det={bad[1]}<0")

    return {
        "D": D,
        "nnz": nnz,
        "max_abs_M": max_abs_M,
        "max_abs_q": max_abs_q,
        "max_coeff_bits": max_bits,
        "rank_upper_bound_memory_bits_M": D * D * max_bits,
        "symmetric": symmetric,
        "lower_triangular": lower,
        "upper_triangular": upper,
        "diag_pos": len(pos_diag),
        "diag_neg": len(neg_diag),
        "diag_zero": len(zero_diag),
        "neg_diag_indices": [i for i in range(D) if diag[i] < 0],
        "triangular_positive_diagonal": (lower or upper) and all(v > 0 for v in diag),
        "branch_rows_if_triangular": sum(1 for d in diag if d < 0),
        "P": p_info,
        "PD": pd_info,
        "monotone_PSD": mono_info,
    }


# ---------------------------------------------------------------------------
# Builders
# ---------------------------------------------------------------------------


def build_tr(inputs, gates, output_pins=None):
    """Orthogonal ReLU-complementarity builder.

    inputs: list of (name, pin_or_None), pin in {0,1} for fixed input.
    gates : list of (name, const, {existing_var_name: coeff})
            gate value = max(0, const + sum coeff*z).
    output_pins: list of (expr=(const,{var:coeff}), target_integer).
    Returns (var_names, M, q, index, input_names, free_inputs, pinned_inputs,
             gate_names).
    """
    output_pins = output_pins or []
    var_names = []
    rows = []  # list of (dict col_name->coeff, qval)
    inputs_info = []
    free_inputs = []
    pinned_inputs = {}
    for name, pin in inputs:
        idx = len(var_names)
        var_names.append(name)
        inputs_info.append((name, pin))
        if pin is None:
            rows.append(({name: -1}, 1))
            free_inputs.append(name)
        else:
            rows.append(({name: 1}, -pin))
            pinned_inputs[name] = pin
    gate_names = []
    for name, const, coeffs in gates:
        # every referenced name must already exist
        var_names.append(name)
        gate_names.append(name)
        row = {name: 1}
        for k, c in coeffs.items():
            assert k in var_names[:-1], f"gate {name} references unknown/later var {k}"
            row[k] = row.get(k, 0) - c
        rows.append((row, -const))
    helper_names = []
    for pno, (expr, target) in enumerate(output_pins):
        const, coeffs = expr
        for tag, sign in (("l", 1), ("u", -1)):
            hname = f"pin{pno}_{tag}"
            var_names.append(hname)
            helper_names.append(hname)
            row = {hname: -1}
            for k, c in coeffs.items():
                assert k in var_names[:-1]
                row[k] = row.get(k, 0) + sign * c
            rows.append((row, sign * (const - target)))
    index = {name: i for i, name in enumerate(var_names)}
    D = len(var_names)
    M = [[0] * D for _ in range(D)]
    q = [0] * D
    for i, (row, qv) in enumerate(rows):
        q[i] = qv
        for name, c in row.items():
            M[i][index[name]] += c
    return {
        "var_names": var_names,
        "index": index,
        "M": M,
        "q": q,
        "inputs_info": inputs_info,
        "free_inputs": free_inputs,
        "pinned_inputs": pinned_inputs,
        "gate_names": gate_names,
        "helper_names": helper_names,
    }


def build_bi(bits, pinned_bits, equalities):
    """Binary-indicator + equality-helper builder.

    bits: list of bit variable names (ordered).
    pinned_bits: dict bitname -> 0/1 (row w_i = z_i - value).
    equalities: list of (const, {bitname: coeff}) meaning const+sum=0.
    All free bits have row w_i=1-z_i.  Each equality adds l,u diag -1.
    """
    var_names = list(bits)
    rows = []
    pinned_bits = pinned_bits or {}
    for name in bits:
        if name in pinned_bits:
            b = pinned_bits[name]
            rows.append(({name: 1}, -b))
        else:
            rows.append(({name: -1}, 1))
    helper_names = []
    for eno, (const, coeffs) in enumerate(equalities):
        for tag, sign in (("l", 1), ("u", -1)):
            hname = f"eq{eno}_{tag}"
            var_names.append(hname)
            helper_names.append(hname)
            row = {hname: -1}
            for k, c in coeffs.items():
                assert k in bits
                row[k] = sign * c
            rows.append((row, sign * const))
    index = {name: i for i, name in enumerate(var_names)}
    D = len(var_names)
    M = [[0] * D for _ in range(D)]
    q = [0] * D
    for i, (row, qv) in enumerate(rows):
        q[i] = qv
        for name, c in row.items():
            M[i][index[name]] += c
    return {
        "var_names": var_names,
        "index": index,
        "M": M,
        "q": q,
        "bits": list(bits),
        "helper_names": helper_names,
        "bit_rows": len(bits),
    }


# ---------------------------------------------------------------------------
# Exact pivot algorithms
# ---------------------------------------------------------------------------


def lemke_exact(M, q, max_pivots=2000, verbose=False):
    """Exact Lemke algorithm with covering vector all-ones and lexicographic
    ratio test.

    Dictionary: basic variables x_B = b_vec + sum_n A[:,n] x_n, where b_vec
    is a vector of length D+1 of coefficients of 1, eps, eps^2, ..., eps^D
    (symbolic perturbation q_i -> q_i + eps^(i+1)).
    Variables are named: ("w", i), ("z", i), ("z0", None).
    Returns dict(status, pivots, solution, max_bits, basis, message).
    """
    D = len(q)
    q = [Fraction(v) for v in q]
    M = [[Fraction(v) for v in row] for row in M]
    K = D + 1  # perturbation vector length: component 0 = constant

    def zero_vec():
        return [Fraction(0)] * K

    # All variables: w_0..w_{D-1}, z_0..z_{D-1}, z0
    basic = [("w", i) for i in range(D)]
    nonbasic = [("z", i) for i in range(D)] + [("z0", None)]

    # Dictionary rows: bvec[r] (length K), A[r] dict nonbasic -> Fraction
    # Initially w_i = q_i + eps^(i+1) + sum_j M_ij z_j + 1*z0
    bvec = []
    A = []
    for i in range(D):
        bv = zero_vec()
        bv[0] = q[i]
        bv[i + 1] = Fraction(1)
        bvec.append(bv)
        row = {}
        for j in range(D):
            if M[i][j] != 0:
                row[("z", j)] = M[i][j]
        row[("z0", None)] = Fraction(1)
        A.append(row)

    max_bits = 0

    def track_bits():
        nonlocal max_bits
        for bv in bvec:
            for v in bv:
                if v != 0:
                    max_bits = max(max_bits, abs(v.numerator).bit_length(), v.denominator.bit_length())
        for row in A:
            for v in row.values():
                if v != 0:
                    max_bits = max(max_bits, abs(v.numerator).bit_length(), v.denominator.bit_length())

    def lex_less(u, v):
        for a, b in zip(u, v):
            if a < b:
                return True
            if a > b:
                return False
        return False

    pivots = 0
    track_bits()

    # If q(eps) >= 0 lexicographically, z=0, w=q is already a solution.
    if all(not lex_less(bv, zero_vec()) for bv in bvec):
        zsol = [Fraction(0)] * D
        wsol = [Fraction(v) for v in q]
        return {
            "status": "SOLUTION",
            "pivots": 0,
            "solution_z": zsol,
            "solution_w": wsol,
            "max_bits": max_bits,
            "message": "q>=0: trivial z=0 solution",
        }

    # Choose initial pivot row p = lexicographic minimum of bvec rows.
    p = 0
    for r in range(1, D):
        if lex_less(bvec[r], bvec[p]):
            p = r

    def pivot(leave_r, enter_var):
        """Pivot enter_var into basis at row leave_r."""
        nonlocal basic, nonbasic, bvec, A
        leaving = basic[leave_r]
        coef = A[leave_r].get(enter_var, Fraction(0))
        if coef == 0:
            raise RuntimeError("zero pivot coefficient")
        # Solve row for enter_var:
        # x_leave = b + coef*x_enter + sum_other a*x
        # x_enter = (x_leave - b - sum_other a*x)/coef
        # New basic enter_var:
        # new constant = -b/coef; coefficient of leaving (now nonbasic) = 1/coef;
        # other nonbasic v: -A[leave_r][v]/coef
        new_basic_row_b = [-v / coef for v in bvec[leave_r]]
        new_row = {leaving: Fraction(1) / coef}
        for v, a in A[leave_r].items():
            if v == enter_var:
                continue
            new_row[v] = -a / coef
        # Substitute into all other rows
        for r in range(D):
            if r == leave_r:
                continue
            a_re = A[r].get(enter_var, Fraction(0))
            if a_re == 0:
                continue
            # x_{B_r} = b_r + a_re * x_enter + ...
            for k in range(K):
                bvec[r][k] += a_re * new_basic_row_b[k]
            # remove enter_var contribution, add a_re * new_row
            del A[r][enter_var]
            for v, coeff in new_row.items():
                nv = A[r].get(v, Fraction(0)) + a_re * coeff
                if nv == 0:
                    A[r].pop(v, None)
                else:
                    A[r][v] = nv
        # replace row leave_r
        bvec[leave_r] = new_basic_row_b
        A[leave_r] = new_row
        basic[leave_r] = enter_var
        # update nonbasic list: remove enter_var, add leaving
        nonbasic.remove(enter_var)
        nonbasic.append(leaving)

    # Initial pivot: z0 enters, row p leaves.
    leaving = basic[p]
    pivot(p, ("z0", None))
    pivots += 1
    track_bits()

    # Main loop: entering variable is complement of leaving variable.
    next_enter = ("z", leaving[1]) if leaving[0] == "w" else ("w", leaving[1])
    seen_bases = set()
    while True:
        if pivots > max_pivots:
            return {
                "status": "LIMIT",
                "pivots": pivots,
                "solution_z": None,
                "solution_w": None,
                "max_bits": max_bits,
                "message": f"exceeded max_pivots={max_pivots}",
            }
        base_key = tuple(sorted(basic))
        if base_key in seen_bases:
            return {
                "status": "CYCLE",
                "pivots": pivots,
                "solution_z": None,
                "solution_w": None,
                "max_bits": max_bits,
                "message": "repeated basis",
            }
        seen_bases.add(base_key)
        enter = next_enter
        # ratio test over rows with coefficient of enter < 0
        best_r = None
        best_ratio = None
        for r in range(D):
            a_re = A[r].get(enter, Fraction(0))
            if a_re < 0:
                ratio = [v / (-a_re) for v in bvec[r]]
                if best_ratio is None or lex_less(ratio, best_ratio):
                    best_ratio = ratio
                    best_r = r
        if best_r is None:
            return {
                "status": "RAY",
                "pivots": pivots,
                "solution_z": None,
                "solution_w": None,
                "max_bits": max_bits,
                "message": "no blocking row (ray termination)",
            }
        leaving = basic[best_r]
        pivot(best_r, enter)
        pivots += 1
        track_bits()
        if leaving == ("z0", None):
            # z0 left the basis: current basis gives an LCP solution
            zsol = [Fraction(0)] * D
            wsol = [Fraction(0)] * D
            # set nonbasic variables = 0, basic variables = constant part
            for name, bv in zip(basic, bvec):
                kind, idx = name
                val = bv[0]
                if kind == "z":
                    zsol[idx] = val
                elif kind == "w":
                    wsol[idx] = val
                else:
                    # z0 basic at constant 0 would be odd; not expected here
                    if val != 0:
                        pass
            # variables not basic are 0 (already initialized)
            ok, wcheck = verify_lcp(M, q, zsol)
            if not ok or any(v < 0 for v in zsol) or any(v < 0 for v in wsol):
                return {
                    "status": "INTERNAL_ERROR",
                    "pivots": pivots,
                    "solution_z": zsol,
                    "solution_w": wsol,
                    "max_bits": max_bits,
                    "message": "terminated but solution failed verification",
                }
            return {
                "status": "SOLUTION",
                "pivots": pivots,
                "solution_z": zsol,
                "solution_w": wsol,
                "max_bits": max_bits,
                "message": "z0 left basis",
            }
        # complement of leaving variable enters next
        if leaving[0] == "w":
            next_enter = ("z", leaving[1])
        elif leaving[0] == "z":
            next_enter = ("w", leaving[1])
        else:
            raise RuntimeError("unexpected leaving variable z0")


def murty_principal_pivot(M, q, max_iter=500):
    """Murty least-index principal pivoting.  Finite on P-matrix LCPs;
    not a polynomial-time algorithm claim."""
    D = len(q)
    S = set()
    seen = set()
    it = 0
    while True:
        if it > max_iter:
            return {"status": "LIMIT", "iterations": it, "solution_z": None}
        key = tuple(sorted(S))
        if key in seen:
            return {"status": "CYCLE", "iterations": it, "solution_z": None}
        seen.add(key)
        if S:
            idx = sorted(S)
            sub = principal_submatrix(M, idx)
            rhs = [-q[i] for i in idx]
            sol = solve_linear_exact(sub, rhs)
            if sol is None:
                return {"status": "SINGULAR", "iterations": it, "solution_z": None}
        else:
            idx = []
            sol = []
        z = [Fraction(0)] * D
        for pos, i in enumerate(idx):
            z[i] = sol[pos]
        w = mat_vec(M, z)
        w = [w[i] + Fraction(q[i]) for i in range(D)]
        # Find least index violation: z_i<0 (i in S) or w_i<0 (i not in S)
        bad = None
        for i in range(D):
            if i in S and z[i] < 0:
                bad = i
                break
            if i not in S and w[i] < 0:
                bad = i
                break
        if bad is None:
            return {"status": "SOLUTION", "iterations": it, "solution_z": z, "solution_w": w}
        # toggle bad
        if bad in S:
            S.remove(bad)
        else:
            S.add(bad)
        it += 1


# ---------------------------------------------------------------------------
# Solution analysis and reporting helpers
# ---------------------------------------------------------------------------


def solution_stats(enum, mat, q):
    """Degeneracy / fractional stats over all distinct enumerated solutions."""
    D = len(q)
    sols = enum["solutions"]
    mult_counts = enum["mask_counts"]
    deg_pair_counts = []
    fractional_solutions = 0
    all_integer_solutions = 0
    min_positive = None
    max_denom = 1
    all_ok = True
    for z in sols:
        ok, w = verify_lcp(mat, q, z)
        if not ok:
            all_ok = False
        deg = sum(1 for i in range(D) if z[i] == 0 and w[i] == 0)
        deg_pair_counts.append(deg)
        is_int = all(v.denominator == 1 for v in z) and all(v.denominator == 1 for v in w)
        if is_int:
            all_integer_solutions += 1
        else:
            fractional_solutions += 1
        for v in list(z) + list(w):
            if v != 0:
                if min_positive is None or v < min_positive:
                    min_positive = v
            max_denom = max(max_denom, v.denominator)
    mult = sorted(mult_counts.values())
    hist = Counter(deg_pair_counts)
    return {
        "all_verified": all_ok,
        "deg_pairs_min": min(deg_pair_counts) if deg_pair_counts else None,
        "deg_pairs_max": max(deg_pair_counts) if deg_pair_counts else None,
        "deg_pairs_sum": sum(deg_pair_counts),
        "deg_pairs_hist": dict(sorted(hist.items())),
        "mask_multiplicity_min": min(mult) if mult else 0,
        "mask_multiplicity_max": max(mult) if mult else 0,
        "fractional_solutions": fractional_solutions,
        "integer_solutions": all_integer_solutions,
        "min_positive_coordinate": min_positive,
        "max_denominator": max_denom,
    }


def eval_affine(expr, vals):
    const, coeffs = expr
    out = Fraction(const)
    for k, c in coeffs.items():
        out += c * vals[k]
    return out


def input_assignments(input_names, pinned_inputs):
    free = [n for n in input_names if n not in pinned_inputs]
    for bits in itertools.product((0, 1), repeat=len(free)):
        d = dict(pinned_inputs)
        for n, b in zip(free, bits):
            d[n] = b
        yield d


def run_tr_case(
    name,
    module,
    inputs,
    gates,
    outputs,
    expected_outputs_fn,
    output_pins=None,
    output_kind="bool",
    run_lemke_flag=True,
    notes="",
    record_list=None,
):
    """Build, enumerate, verify one TR instance."""
    output_pins = output_pins or []
    output_names = list(outputs.keys())
    pins_for_builder = [(outputs[n], target) for n, target in output_pins]
    b = build_tr(inputs, gates, pins_for_builder)
    M, q = b["M"], b["q"]
    idx = b["index"]
    var_names = b["var_names"]
    enum = enumerate_lcp(M, q, label=name)
    props = matrix_properties(M, q)
    stats = solution_stats(enum, M, q)
    tb = triangular_branch_solve(M, q)
    if tb is not None:
        tb["matches_active_enumeration"] = (tb["num_solutions"] == enum["num_solutions"] and tb["solutions"] == set(enum["solutions"]))
    tb_summary = None if tb is None else {
        k: tb[k] for k in ("num_solutions", "nodes", "branch_events", "max_active_branches",
                           "negative_diagonal_rows", "matches_active_enumeration")
    }

    input_names = [n for n, _ in inputs]
    pinned_inputs = b["pinned_inputs"]
    pins_dict = dict(output_pins)

    # expected witnesses: (input tuple, output tuple)
    expected = Counter()
    for env in input_assignments(input_names, pinned_inputs):
        outs = tuple(int(v) for v in expected_outputs_fn(env))
        ok_pin = all(outs[output_names.index(pn)] == tv for pn, tv in output_pins)
        if not ok_pin:
            continue
        wit = (tuple(env[n] for n in input_names), outs)
        expected[wit] += 1

    sol_witnesses = Counter()
    spurious = 0
    nonboolean = 0
    bad_lcp = 0
    for z in enum["solutions"]:
        vals = {name: z[i] for i, name in enumerate(var_names)}
        ok, w = verify_lcp(M, q, z)
        if not ok:
            bad_lcp += 1
        in_vals = tuple(vals[n] for n in input_names)
        out_vals = tuple(eval_affine(outputs[n], vals) for n in output_names)
        if any(v.denominator != 1 for v in list(in_vals) + list(out_vals)):
            nonboolean += 1
        in_bits = all(v in (0, 1) for v in in_vals)
        if output_kind == "bool":
            out_ok = all(v in (0, 1) for v in out_vals)
            nonbool_here = (not in_bits) or (not out_ok)
        else:
            out_ok = all(v.denominator == 1 for v in out_vals)
            nonbool_here = not in_bits
        if nonbool_here:
            nonboolean += 1
        # witness values as ints if integral else the Fraction tuple
        out_ints = tuple(int(v) if v.denominator == 1 else v for v in out_vals)
        in_ints = tuple(int(v) if v.denominator == 1 else v for v in in_vals)
        wit = (in_ints, out_ints)
        sol_witnesses[wit] += 1
        if (not in_bits) or (not out_ok) or (wit not in expected):
            spurious += 1

    one_to_one = (sol_witnesses == expected) and all(c == 1 for c in sol_witnesses.values())
    lemke = lemke_exact(M, q) if run_lemke_flag else None
    if lemke is not None:
        lemke_ok = None
        if lemke["status"] == "SOLUTION":
            zl = tuple(lemke["solution_z"])
            lemke_ok = zl in enum["mask_counts"]
        lemke = {
            "status": lemke["status"],
            "pivots": lemke["pivots"],
            "max_bits": lemke["max_bits"],
            "solution_in_enumerated_set": lemke_ok,
            "message": lemke["message"],
        }

    rec = {
        "module": module,
        "name": name,
        "output_kind": output_kind,
        "D": len(var_names),
        "var_names": var_names,
        "free_inputs": b["free_inputs"],
        "pinned_inputs": dict(pinned_inputs),
        "output_pins": dict(output_pins),
        "props": props,
        "enum": {
            "masks_tested": enum["masks_tested"],
            "feasible_masks": enum["feasible_masks"],
            "singular_masks": enum["singular_masks"],
            "num_solutions": enum["num_solutions"],
            "fast_triangular": enum["fast_triangular"],
        },
        "stats": stats,
        "expected_witnesses": len(expected),
        "expected_total_multiplicity": sum(expected.values()),
        "solution_witness_multiplicity_max": max(sol_witnesses.values()) if sol_witnesses else 0,
        "spurious": spurious,
        "nonboolean": nonboolean,
        "bad_lcp": bad_lcp,
        "one_to_one": one_to_one,
        "lemke": lemke,
        "triangular_branch": tb_summary,
        "notes": notes,
    }
    if record_list is not None:
        record_list.append(rec)
    return rec, enum, b, expected, sol_witnesses


def run_bi_case(
    name,
    module,
    bits,
    pinned_bits,
    equalities,
    input_names,
    output_spec,
    expected_full_fn,
    output_pins=None,
    run_lemke_flag=True,
    notes="",
    record_list=None,
):
    """Build, enumerate, verify one BI instance.

    output_spec: list of ('bit', bitname) or ('expr', (const, coeffs)).
    expected_full_fn(inputs_dict) -> dict with a value for every bit in bits.
    output_pins: optional list of (output_index, target_integer) used to
    restrict the expected relation (the equality itself is added by the caller
    to `equalities` when the pinned quantity is not an explicit bit row).
    """
    output_pins = output_pins or []
    b = build_bi(bits, pinned_bits, equalities)
    M, q = b["M"], b["q"]
    var_names = b["var_names"]
    enum = enumerate_lcp(M, q, label=name)
    props = matrix_properties(M, q)
    stats = solution_stats(enum, M, q)
    tb = triangular_branch_solve(M, q)
    if tb is not None:
        tb["matches_active_enumeration"] = (tb["num_solutions"] == enum["num_solutions"] and tb["solutions"] == set(enum["solutions"]))
    tb_summary = None if tb is None else {
        k: tb[k] for k in ("num_solutions", "nodes", "branch_events", "max_active_branches",
                           "negative_diagonal_rows", "matches_active_enumeration")
    }

    def output_values(bitvals):
        out = []
        for kind, spec in output_spec:
            if kind == "bit":
                out.append(bitvals[spec])
            else:
                out.append(eval_affine(spec, bitvals))
        return tuple(out)

    expected = Counter()
    for env in input_assignments(input_names, {}):
        full = expected_full_fn(env)
        if any(full.get(k) != v for k, v in (pinned_bits or {}).items()):
            continue
        full_bits = tuple(int(full[n]) for n in bits)
        outs = tuple(int(v) for v in output_values(full))
        if any(outs[oi] != tv for oi, tv in output_pins):
            continue
        wit = (full_bits, outs)
        expected[wit] += 1

    sol_witnesses = Counter()
    spurious = 0
    nonboolean = 0
    helper_nonzero = 0
    bad_lcp = 0
    for z in enum["solutions"]:
        vals = {nm: z[i] for i, nm in enumerate(var_names)}
        ok, w = verify_lcp(M, q, z)
        if not ok:
            bad_lcp += 1
        raw_bits = [vals[n] for n in bits]
        bits_ok = all(v in (0, 1) for v in raw_bits)
        if not bits_ok:
            nonboolean += 1
        if any(vals[h] != 0 for h in b["helper_names"]):
            helper_nonzero += 1
        # use raw fractional values in witness if not integral
        full_vals = tuple(int(v) if v.denominator == 1 else v for v in raw_bits)
        bitvals_for_eval = {n: vals[n] for n in bits}
        outs = output_values(bitvals_for_eval)
        out_ints = tuple(int(v) if v.denominator == 1 else v for v in outs)
        wit = (full_vals, out_ints)
        sol_witnesses[wit] += 1
        if (not bits_ok) or (wit not in expected):
            spurious += 1

    one_to_one = (sol_witnesses == expected) and all(c == 1 for c in sol_witnesses.values())
    lemke = lemke_exact(M, q) if run_lemke_flag else None
    if lemke is not None:
        lemke_ok = None
        if lemke["status"] == "SOLUTION":
            zl = tuple(lemke["solution_z"])
            lemke_ok = zl in enum["mask_counts"]
        lemke = {
            "status": lemke["status"],
            "pivots": lemke["pivots"],
            "max_bits": lemke["max_bits"],
            "solution_in_enumerated_set": lemke_ok,
            "message": lemke["message"],
        }

    rec = {
        "module": module,
        "name": name,
        "output_kind": "bits/arith",
        "D": len(var_names),
        "var_names": var_names,
        "bits": list(bits),
        "free_inputs": [n for n in input_names if n not in (pinned_bits or {})],
        "pinned_bits": dict(pinned_bits or {}),
        "output_pins": list(output_pins),
        "props": props,
        "enum": {
            "masks_tested": enum["masks_tested"],
            "feasible_masks": enum["feasible_masks"],
            "singular_masks": enum["singular_masks"],
            "num_solutions": enum["num_solutions"],
            "fast_triangular": enum["fast_triangular"],
        },
        "stats": stats,
        "expected_witnesses": len(expected),
        "expected_total_multiplicity": sum(expected.values()),
        "solution_witness_multiplicity_max": max(sol_witnesses.values()) if sol_witnesses else 0,
        "spurious": spurious,
        "nonboolean": nonboolean,
        "helper_nonzero": helper_nonzero,
        "bad_lcp": bad_lcp,
        "one_to_one": one_to_one,
        "lemke": lemke,
        "triangular_branch": tb_summary,
        "notes": notes,
    }
    if record_list is not None:
        record_list.append(rec)
    return rec, enum, b, expected, sol_witnesses


# ---------------------------------------------------------------------------
# Tiny elliptic curve toy: E/F_3: y^2 = x^3 + x + 1, G=(0,1), cyclic order 4
# ---------------------------------------------------------------------------


def ec_add(P, Q, p=3, a=1):
    """Affine elliptic-curve group law; None is the point at infinity."""
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2 and (y1 + y2) % p == 0:
        return None
    if P == Q:
        if y1 % p == 0:
            return None
        lam = ((3 * x1 * x1 + a) * pow(2 * y1, -1, p)) % p
    else:
        lam = ((y2 - y1) * pow(x2 - x1, -1, p)) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def elliptic_curve_sanity():
    p, a = 3, 1
    pts = [None]
    for x in range(p):
        rhs = (x**3 + a * x + 1) % p
        for y in range(p):
            if (y * y) % p == rhs:
                pts.append((x, y))
    G = (0, 1)
    orbit = [G]
    cur = G
    while True:
        cur = ec_add(cur, G, p, a)
        if cur is None:
            break
        orbit.append(cur)
        if len(orbit) > 20:
            raise RuntimeError("orbit did not close")
    assert len(orbit) == 3  # G, 2G, 3G; 4G = O
    table = {0: None, 1: orbit[0], 2: orbit[1], 3: orbit[2]}
    assert table[0] is None and table[1] == (0, 1) and table[2] == (1, 0) and table[3] == (0, 2)
    assert ec_add(table[3], G, p, a) is None
    enc = {}
    for k in range(4):
        if table[k] is None:
            enc[k] = (3, 3)
        else:
            enc[k] = table[k]
    return {
        "p": p,
        "a": a,
        "b": 1,
        "curve": "y^2 = x^3 + x + 1 over F_3",
        "points": pts,
        "order": len(pts),
        "G": G,
        "orbit": table,
        "encoded": enc,
        "encoding_note": "O encoded as (3,3); affine coords x,y in {0,1,2} as 2-bit integers",
    }


def elliptic_output_bits(env):
    k = env["k0"] + 2 * env["k1"]
    x, y = ELLIPTIC["encoded"][k]
    return (x & 1, (x >> 1) & 1, y & 1, (y >> 1) & 1)


def elliptic_bi_expected_full(env):
    k0, k1 = env["k0"], env["k1"]
    k = k0 + 2 * k1
    x, y = ELLIPTIC["encoded"][k]
    p = k0 & k1
    s0 = k0 - p
    s1 = k1 - p
    s2 = 1 - k0 - k1 + 2 * p  # = 1 - s0 - s1 (XNOR(k0,k1))
    # check that the affine formulas agree with the elliptic table
    xb = ((1 - k0) & 1, (1 - k0 - k1 + p) & 1)
    yb = ((1 - k1) & 1, (1 - k0 - k1 + 2 * p) & 1)
    assert xb == (x & 1, (x >> 1) & 1)
    assert yb == (y & 1, (y >> 1) & 1)
    return {"k0": k0, "k1": k1, "p": p, "s0": s0, "s1": s1, "s2": s2}


ELLIPTIC = elliptic_curve_sanity()


# ---------------------------------------------------------------------------
# Gadget definitions
# ---------------------------------------------------------------------------


def exp_max0(env):
    return (max(0, env["x"]),)


def exp_min(env):
    return (min(env["x"], env["y"]),)


def exp_xor(env):
    return (env["x"] ^ env["y"],)


def exp_fa(env):
    s = env["x"] + env["y"] + env["c"]
    return (s & 1, (s >> 1) & 1)


def exp_mux(env):
    return (env["b"] if env["s"] else env["a"],)


def exp_adder2(env):
    a = env["a0"] + 2 * env["a1"]
    b = env["b0"] + 2 * env["b1"]
    s = a + b
    return (s & 1, (s >> 1) & 1, (s >> 2) & 1)


def exp_mod5(env):
    t = env["t0"] + 2 * env["t1"] + 4 * env["t2"]
    return (t % 5,)


def make_tr_gadgets(records):
    # ---- max(0,x) on Boolean domain
    run_tr_case(
        "tr_max0_unpinned", "TR", [("x", None)],
        [("t", 0, {"x": 1})], {"y": (0, {"t": 1})}, exp_max0,
        record_list=records,
        notes="ReLU gate t=max(0,x); on {0,1}, t=x",
    )
    for target in (0, 1):
        run_tr_case(
            f"tr_max0_pinY{target}", "TR", [("x", None)],
            [("t", 0, {"x": 1})], {"y": (0, {"t": 1})}, exp_max0,
            output_pins=[("y", target)], record_list=records,
            notes="output pin y=target via 2-helper equality gadget",
        )

    # ---- min(x,y) on Boolean domain: min = x - ReLU(x-y)
    min_gates = [("d", 0, {"x": 1, "y": -1})]
    min_outs = {"z": (0, {"x": 1, "d": -1})}
    run_tr_case("tr_min_unpinned", "TR", [("x", None), ("y", None)], min_gates, min_outs, exp_min, record_list=records,
                notes="min(x,y)=x-ReLU(x-y) on bits")
    for target in (0, 1):
        run_tr_case(f"tr_min_pinZ{target}", "TR", [("x", None), ("y", None)], min_gates, min_outs, exp_min,
                    output_pins=[("z", target)], record_list=records)

    # ---- XOR(x,y) on Boolean domain: |x-y| = ReLU(x-y)+ReLU(y-x)
    xor_gates = [("d", 0, {"x": 1, "y": -1}), ("e", 0, {"y": 1, "x": -1})]
    xor_outs = {"z": (0, {"d": 1, "e": 1})}
    run_tr_case("tr_xor_unpinned", "TR", [("x", None), ("y", None)], xor_gates, xor_outs, exp_xor, record_list=records,
                notes="XOR=|x-y|=ReLU(x-y)+ReLU(y-x) on bits")
    for target in (0, 1):
        run_tr_case(f"tr_xor_pinZ{target}", "TR", [("x", None), ("y", None)], xor_gates, xor_outs, exp_xor,
                    output_pins=[("z", target)], record_list=records)

    # ---- Full adder on bits: 6 ReLU gates
    fa_inputs = [("x", None), ("y", None), ("c", None)]
    fa_gates = [
        ("p", 0, {"x": 1, "y": -1}),
        ("q", 0, {"y": 1, "x": -1}),
        ("ab", -1, {"x": 1, "y": 1}),
        ("ct", -1, {"c": 1, "p": 1, "q": 1}),
        ("s1", 0, {"p": 1, "q": 1, "c": -1}),
        ("s2", 0, {"c": 1, "p": -1, "q": -1}),
    ]
    fa_outs = {"sum": (0, {"s1": 1, "s2": 1}), "carry": (0, {"ab": 1, "ct": 1})}
    run_tr_case("tr_full_adder_unpinned", "TR", fa_inputs, fa_gates, fa_outs, exp_fa, record_list=records,
                notes="p=x-y ReLU, q=y-x ReLU, ab=AND(x,y), ct=AND(c,XOR), sum=XOR(XOR,c), carry=ab+ct")
    for target_sum in (0, 1):
        for target_carry in (0, 1):
            run_tr_case(
                f"tr_full_adder_pinS{target_sum}C{target_carry}", "TR", fa_inputs, fa_gates, fa_outs, exp_fa,
                output_pins=[("sum", target_sum), ("carry", target_carry)], record_list=records,
                notes="both outputs pinned via two 2-helper equality gadgets (D + 4)",
            )

    # ---- Mux on bits: y = a + AND(s,b-a positive) - AND(s,a-b positive)
    mux_inputs = [("s", None), ("a", None), ("b", None)]
    mux_gates = [
        ("d1", 0, {"b": 1, "a": -1}),
        ("d2", 0, {"a": 1, "b": -1}),
        ("g1", -1, {"s": 1, "d1": 1}),
        ("g2", -1, {"s": 1, "d2": 1}),
    ]
    mux_outs = {"y": (0, {"a": 1, "g1": 1, "g2": -1})}
    run_tr_case("tr_mux_unpinned", "TR", mux_inputs, mux_gates, mux_outs, exp_mux, record_list=records,
                notes="mux(a,b;s)=a+ReLU(s+ReLU(b-a)-1)-ReLU(s+ReLU(a-b)-1) on bits")
    for target in (0, 1):
        run_tr_case(f"tr_mux_pinY{target}", "TR", mux_inputs, mux_gates, mux_outs, exp_mux,
                    output_pins=[("y", target)], record_list=records)

    # ---- 2-bit ripple-carry adder chain (first stage has c=0)
    ad2_inputs = [("a0", None), ("a1", None), ("b0", None), ("b1", None)]
    ad2_gates = [
        ("p0", 0, {"a0": 1, "b0": -1}),
        ("q0", 0, {"b0": 1, "a0": -1}),
        ("ab0", -1, {"a0": 1, "b0": 1}),
        ("p1", 0, {"a1": 1, "b1": -1}),
        ("q1", 0, {"b1": 1, "a1": -1}),
        ("ab1", -1, {"a1": 1, "b1": 1}),
        ("ct1", -1, {"ab0": 1, "p1": 1, "q1": 1}),
        ("s1a", 0, {"p1": 1, "q1": 1, "ab0": -1}),
        ("s1b", 0, {"ab0": 1, "p1": -1, "q1": -1}),
    ]
    ad2_outs = {
        "s0": (0, {"p0": 1, "q0": 1}),
        "s1": (0, {"s1a": 1, "s1b": 1}),
        "s2": (0, {"ab1": 1, "ct1": 1}),
    }
    run_tr_case("tr_adder2_chain_unpinned", "TR", ad2_inputs, ad2_gates, ad2_outs, exp_adder2, record_list=records,
                notes="2-bit ripple-carry chain: 4 input bits + 9 ReLU gates; outputs s0,s1,s2")
    for target in (0, 1):
        run_tr_case(
            f"tr_adder2_pinS2_{target}", "TR", ad2_inputs, ad2_gates, ad2_outs, exp_adder2,
            output_pins=[("s2", target)], record_list=records,
            notes="pin high carry bit s2=[a+b>=4]; D=15 (one pin = 2 helpers)",
        )

    # ---- modular correction mod 5 on a 3-bit integer t in 0..7
    mod5_inputs = [("t0", None), ("t1", None), ("t2", None)]
    mod5_gates = [
        ("a", -4, {"t0": 1, "t1": 2, "t2": 4}),
        ("b", -5, {"t0": 1, "t1": 2, "t2": 4}),
    ]
    mod5_outs = {"r": (0, {"t0": 1, "t1": 2, "t2": 4, "a": -5, "b": 5})}
    run_tr_case("tr_mod5corr_unpinned", "TR", mod5_inputs, mod5_gates, mod5_outs, exp_mod5,
                output_kind="arith", record_list=records,
                notes="r=t-5*c, c=ReLU(t-4)-ReLU(t-5) is the exact subtract-5 correction on integer t in 0..7")
    for target in (0, 1, 2, 3, 4, 5, 6):
        run_tr_case(f"tr_mod5corr_pinR{target}", "TR", mod5_inputs, mod5_gates, mod5_outs, exp_mod5,
                    output_pins=[("r", target)], output_kind="arith", record_list=records,
                    notes="integer output pin r=target; targets 5,6 are outside the intended output range")

    # ---- tiny elliptic scalar multiplication on E/F_3: k -> [k]G, k in 0..3
    ell_inputs = [("k0", None), ("k1", None)]
    ell_gates = [("p", -1, {"k0": 1, "k1": 1})]
    ell_outs = {
        "x0": (1, {"k0": -1}),
        "x1": (1, {"k0": -1, "k1": -1, "p": 1}),
        "y0": (1, {"k1": -1}),
        "y1": (1, {"k0": -1, "k1": -1, "p": 2}),
    }
    run_tr_case("tr_elliptic_unpinned", "TR", ell_inputs, ell_gates, ell_outs, elliptic_output_bits,
                record_list=records,
                notes="E/F_3 y^2=x^3+x+1, G=(0,1), order 4; O encoded (3,3); outputs x0,x1,y0,y1")
    orbit_targets = [(3, 3), (0, 1), (1, 0), (0, 2)]
    for k, (x, y) in enumerate(orbit_targets):
        pins = [("x0", x & 1), ("x1", (x >> 1) & 1), ("y0", y & 1), ("y1", (y >> 1) & 1)]
        run_tr_case(f"tr_elliptic_pinQ_k{k}", "TR", ell_inputs, ell_gates, ell_outs, elliptic_output_bits,
                    output_pins=pins, record_list=records,
                    notes=f"full 4-bit target pin (x,y)=({x},{y}); expected unique k={k}")
    for tag, (x, y) in [("offcurve_1_1", (1, 1)), ("offcurve_2_0", (2, 0))]:
        pins = [("x0", x & 1), ("x1", (x >> 1) & 1), ("y0", y & 1), ("y1", (y >> 1) & 1)]
        run_tr_case(f"tr_elliptic_pinQ_{tag}", "TR", ell_inputs, ell_gates, ell_outs, elliptic_output_bits,
                    output_pins=pins, record_list=records,
                    notes=f"invalid target (x,y)=({x},{y}) (not on E); expected no solution")


def expected_half_adder_full(env):
    x, y = env["x"], env["y"]
    return {"x": x, "y": y, "s": x ^ y, "t": x & y}


def expected_full_adder_bi(env):
    x, y, c = env["x"], env["y"], env["c"]
    s = x + y + c
    return {"x": x, "y": y, "c": c, "s": s & 1, "carry": (s >> 1) & 1}


def expected_adder2_bi(env):
    a = env["a0"] + 2 * env["a1"]
    b = env["b0"] + 2 * env["b1"]
    s = a + b
    return {
        "a0": env["a0"], "a1": env["a1"], "b0": env["b0"], "b1": env["b1"],
        "s0": s & 1, "s1": (s >> 1) & 1, "s2": (s >> 2) & 1,
    }


def expected_mod5_bi(env):
    t = env["t0"] + 2 * env["t1"] + 4 * env["t2"]
    r = t % 5
    c = 1 if t >= 5 else 0
    sv = 4 - r
    return {
        "t0": env["t0"], "t1": env["t1"], "t2": env["t2"],
        "r0": r & 1, "r1": (r >> 1) & 1, "r2": (r >> 2) & 1,
        "c": c,
        "s0": sv & 1, "s1": (sv >> 1) & 1, "s2": (sv >> 2) & 1,
    }


def make_bi_gadgets(records):
    # ---- half adder / XOR: x+y = s + 2t
    ha_bits = ["x", "y", "s", "t"]
    ha_eq = [(0, {"x": 1, "y": 1, "s": -1, "t": -2})]
    ha_outs = [("bit", "s"), ("bit", "t")]
    run_bi_case("bi_halfadder_xor_unpinned", "BI", ha_bits, {}, ha_eq, ["x", "y"], ha_outs,
                expected_half_adder_full, record_list=records,
                notes="x+y=s+2t with bits x,y,s,t; s=XOR, t=AND")
    for s_val, t_val in [(0, None), (1, None), (0, 0), (0, 1), (1, 0), (1, 1)]:
        pins = {"s": s_val} if t_val is None else {"s": s_val, "t": t_val}
        tag = f"S{s_val}" + ("" if t_val is None else f"T{t_val}")
        run_bi_case(f"bi_halfadder_pin{tag}", "BI", ha_bits, pins, ha_eq, ["x", "y"], ha_outs,
                    expected_half_adder_full, record_list=records,
                    notes="pin output bit row(s) directly (diag +1, no helper growth); S1T1 is infeasible")

    # ---- full adder: x+y+c = s + 2*carry
    fa_bits = ["x", "y", "c", "s", "carry"]
    fa_eq = [(0, {"x": 1, "y": 1, "c": 1, "s": -1, "carry": -2})]
    fa_out = [("bit", "s"), ("bit", "carry")]
    run_bi_case("bi_full_adder_unpinned", "BI", fa_bits, {}, fa_eq, ["x", "y", "c"], fa_out,
                expected_full_adder_bi, record_list=records,
                notes="single linear equality over 5 bits; one 2-helper equality gadget")
    for s_val in (0, 1):
        for c_val in (0, 1):
            run_bi_case(f"bi_full_adder_pinS{s_val}C{c_val}", "BI", fa_bits, {"s": s_val, "carry": c_val}, fa_eq,
                        ["x", "y", "c"], fa_out, expected_full_adder_bi, record_list=records)

    # ---- 2-bit adder chain: a0+2a1+b0+2b1 = s0+2s1+4s2
    ad2_bits = ["a0", "a1", "b0", "b1", "s0", "s1", "s2"]
    ad2_eq = [(0, {"a0": 1, "a1": 2, "b0": 1, "b1": 2, "s0": -1, "s1": -2, "s2": -4})]
    ad2_out = [("bit", "s0"), ("bit", "s1"), ("bit", "s2")]
    run_bi_case("bi_adder2_chain_unpinned", "BI", ad2_bits, {}, ad2_eq, ["a0", "a1", "b0", "b1"], ad2_out,
                expected_adder2_bi, record_list=records,
                notes="one binary-weight equality over 7 bits (coeff max 4); one 2-helper equality gadget")
    for target in range(8):
        pins = {"s0": target & 1, "s1": (target >> 1) & 1, "s2": (target >> 2) & 1}
        run_bi_case(f"bi_adder2_pinS{target}", "BI", ad2_bits, pins, ad2_eq, ["a0", "a1", "b0", "b1"], ad2_out,
                    expected_adder2_bi, record_list=records,
                    notes="full 3-bit target pin by replacing output bit rows; target 7 is impossible (0..6 range)")

    # ---- mod-5 correction: t = r + 5c, r + s = 4 with r,s,c,t bits
    m5_bits = ["t0", "t1", "t2", "r0", "r1", "r2", "c", "s0", "s1", "s2"]
    m5_eq = [
        (0, {"t0": 1, "t1": 2, "t2": 4, "r0": -1, "r1": -2, "r2": -4, "c": -5}),
        (-4, {"r0": 1, "r1": 2, "r2": 4, "s0": 1, "s1": 2, "s2": 4}),
    ]
    m5_out = [("bit", "r0"), ("bit", "r1"), ("bit", "r2")]
    run_bi_case("bi_mod5corr_unpinned", "BI", m5_bits, {}, m5_eq, ["t0", "t1", "t2"], m5_out,
                expected_mod5_bi, record_list=records,
                notes="two equalities: t=r+5c and r+s=4 (slack bits encode r<=4); coeff max 5")
    for target in range(8):
        pins = {"r0": target & 1, "r1": (target >> 1) & 1, "r2": (target >> 2) & 1}
        run_bi_case(f"bi_mod5corr_pinR{target}", "BI", m5_bits, pins, m5_eq, ["t0", "t1", "t2"], m5_out,
                    expected_mod5_bi, record_list=records,
                    notes="pin 3-bit output r=target; targets 5,6,7 are outside the mod-5 range")

    # ---- elliptic scalar multiplication BI core: p=k0*k1 via bits p,s0,s1,s2
    el_bits = ["k0", "k1", "p", "s0", "s1", "s2"]
    el_eq = [
        (0, {"p": 1, "s0": 1, "k0": -1}),
        (0, {"p": 1, "s1": 1, "k1": -1}),
        (-1, {"s0": 1, "s1": 1, "s2": 1}),
    ]
    el_out = [
        ("expr", (1, {"k0": -1})),
        ("expr", (1, {"k0": -1, "k1": -1, "p": 1})),
        ("expr", (1, {"k1": -1})),
        ("expr", (1, {"k0": -1, "k1": -1, "p": 2})),
    ]
    run_bi_case("bi_elliptic_unpinned", "BI", el_bits, {}, el_eq, ["k0", "k1"], el_out,
                elliptic_bi_expected_full, record_list=records,
                notes="p=AND(k0,k1) linearized with 3 slack bits and 3 equalities; outputs x0,x1,y0,y1")
    for target in (0, 1):
        # pin output 0 (x0 = 1-k0) to target: 1-k0-target=0
        eq_pin = el_eq + [(1 - target, {"k0": -1})]
        run_bi_case(f"bi_elliptic_pinX0_{target}", "BI", el_bits, {}, eq_pin, ["k0", "k1"], el_out,
                    elliptic_bi_expected_full, output_pins=[(0, target)], record_list=records,
                    notes="output bit pin added as an equality gadget (+2 helpers)")


def signed_abs_pair_check():
    """General real max(0,x) via u-v with uv=0: two rays, non-P, non-PD, non-unique."""
    M = [[0, 1], [1, 0]]
    q = [0, 0]
    points = []
    for t in (0, 1, 5):
        for z in ([Fraction(t), Fraction(0)], [Fraction(0), Fraction(t)]):
            if any(zz == z for zz, _, _ in points):
                continue
            ok, w = verify_lcp(M, q, z)
            assert ok
            points.append((z, max(z[0] - z[1], Fraction(0)), z[0]))
    props = matrix_properties(M, q)
    enum = enumerate_lcp(M, q, label="signed_abs_pair")
    return {"M": M, "q": q, "props": props, "enum": enum, "sample_points": points}


def fractional_lp_control():
    """Relaxed LP/convex-hull complementarity encoding of XOR with pin z=1.
    Variables z=(x,y,z) have zero rows (free nonnegative), each hull inequality
    gets a dummy column row.  Fractional point (1/2,1/2,1) is a certified LCP
    solution; integral solutions also exist.  Singular active sets / continuum:
    we verify candidates directly instead of pretending an isolated count."""
    names = ["x", "y", "z"]
    # inequalities h = const + cx*x + cy*y + cz*z >= 0
    ineqs = [
        (1, {"x": -1}),            # 1-x >=0
        (1, {"y": -1}),            # 1-y >=0
        (1, {"z": -1}),            # 1-z >=0 (upper bound)
        (0, {"x": 1, "y": 1, "z": -1}),   # z <= x+y
        (0, {"x": -1, "y": 1, "z": 1}),   # z >= x-y
        (0, {"x": 1, "y": -1, "z": 1}),   # z >= y-x
        (2, {"x": -1, "y": -1, "z": -1}), # z <= 2-x-y
        (-1, {"z": 1}),            # z >= 1 (pin)
        (1, {"z": -1}),            # z <= 1 (pin)
    ]
    D = 3 + len(ineqs)
    M = [[0] * D for _ in range(D)]
    q = [0] * D
    for r, (const, coeffs) in enumerate(ineqs):
        row = 3 + r
        q[row] = const
        for nm, c in coeffs.items():
            M[row][names.index(nm)] = c
    candidates = {
        "fractional_0.5_0.5_1": [Fraction(1, 2), Fraction(1, 2), Fraction(1)],
        "integral_0_1_1": [Fraction(0), Fraction(1), Fraction(1)],
        "integral_1_0_1": [Fraction(1), Fraction(0), Fraction(1)],
    }
    results = {}
    for tag, v in candidates.items():
        z = v + [Fraction(0)] * len(ineqs)
        ok, w = verify_lcp(M, q, z)
        results[tag] = (ok, z[:3], w)
    mixture = [Fraction(1, 2) * a + Fraction(1, 2) * b for a, b in
               zip((0, 1, 1), (1, 0, 1))]
    return {"M": M, "q": q, "D": D, "ineqs": ineqs, "results": results, "mixture": mixture}


def random_controls():
    out = []
    for seed in range(6):
        rng = random.Random(20261216 + seed)
        D = 6
        M = [[rng.randint(-2, 2) for _ in range(D)] for _ in range(D)]
        q = [rng.randint(-2, 2) for _ in range(D)]
        enum = enumerate_lcp(M, q, label=f"random_{seed}")
        props = matrix_properties(M, q)
        stats = solution_stats(enum, M, q)
        lemke = lemke_exact(M, q)
        out.append({"seed": seed, "D": D, "M": M, "q": q, "enum": enum, "props": props,
                    "stats": stats, "lemke": lemke})
    return out


def make_positive_controls(records):
    # ---- forward evaluation TR full adder with inputs pinned (P-matrix controls)
    fa_inputs = [("x", None), ("y", None), ("c", None)]
    fa_gates = [
        ("p", 0, {"x": 1, "y": -1}),
        ("q", 0, {"y": 1, "x": -1}),
        ("ab", -1, {"x": 1, "y": 1}),
        ("ct", -1, {"c": 1, "p": 1, "q": 1}),
        ("s1", 0, {"p": 1, "q": 1, "c": -1}),
        ("s2", 0, {"c": 1, "p": -1, "q": -1}),
    ]
    fa_outs = {"sum": (0, {"s1": 1, "s2": 1}), "carry": (0, {"ab": 1, "ct": 1})}
    for triple in [(0, 0, 0), (1, 0, 1), (1, 1, 1)]:
        x, y, c = triple
        inputs = [("x", x), ("y", y), ("c", c)]
        rec, enum, b, expected, solw = run_tr_case(
            f"pos_tr_forward_fa_{x}{y}{c}", "POS", inputs, fa_gates, fa_outs, exp_fa,
            record_list=records,
            notes="planted positive control: all inputs pinned; matrix lower triangular diag all +1 => P-matrix",
        )
    return None


def make_direct_controls():
    controls = []
    # SPD 2x2 planted solution z=(1,0), w=(0,2)
    cases = [
        ("spd2_planted_z10", [[2, 1], [1, 2]], [-2, 1]),
        ("spd3_planted_z100", [[2, 1, 0], [1, 3, 1], [0, 1, 2]], [-2, 0, 0]),
    ]
    for name, M, q in cases:
        enum = enumerate_lcp(M, q, label=name)
        props = matrix_properties(M, q)
        stats = solution_stats(enum, M, q)
        lemke = lemke_exact(M, q)
        murty = murty_principal_pivot(M, q)
        controls.append({"name": name, "M": M, "q": q, "enum": enum, "props": props,
                         "stats": stats, "lemke": lemke, "murty": murty})
    return controls


# ---------------------------------------------------------------------------
# Printing helpers
# ---------------------------------------------------------------------------


def fmt_frac(v):
    if isinstance(v, Fraction):
        return str(v) if v.denominator != 1 else str(v.numerator)
    return str(v)


def fmt_prop_bool(v):
    return "Y" if v is True else ("N" if v is False else "?")


def print_record_tables(records, title):
    print("=" * 132)
    print(title)
    print("=" * 132)
    print("Table A: coefficient sizes and exact matrix properties")
    header = (
        f"{'id':<34} {'mod':<4} {'D':>2} {'nnz':>4} {'max|M|':>6} {'max|q|':>6} {'bits':>4} "
        f"{'diag +/n/0':>10} {'sym':>3} {'low':>3} {'tri+':>4} {'P':>2} {'PD':>2} {'PSD':>3} "
        f"{'negdiag':>7}"
    )
    print(header)
    print("-" * len(header))
    for r in records:
        p = r["props"]
        diag = f"{p['diag_pos']}/{p['diag_neg']}/{p['diag_zero']}"
        print(
            f"{r['name']:<34} {r['module']:<4} {r['D']:>2} {p['nnz']:>4} {p['max_abs_M']:>6} "
            f"{p['max_abs_q']:>6} {p['max_coeff_bits']:>4} {diag:>10} "
            f"{fmt_prop_bool(p['symmetric']):>3} {fmt_prop_bool(p['lower_triangular']):>3} "
            f"{fmt_prop_bool(p['triangular_positive_diagonal']):>4} "
            f"{fmt_prop_bool(p['P']['is_P']):>2} {fmt_prop_bool(p['PD']['is_PD']):>2} "
            f"{fmt_prop_bool(p['monotone_PSD']['is_PSD']):>3} {p['diag_neg']:>7}"
        )
    print()
    print("Table B: exact solution enumeration over all active sets, Boolean check, and Lemke pivots")
    header2 = (
        f"{'id':<34} {'D':>2} {'masks':>6} {'feas':>5} {'sing':>4} {'sols':>4} {'exp':>3} "
        f"{'spur':>4} {'frac':>4} {'nonb':>4} {'1-1':>3} {'mult':>4} {'degMin/Max':>10} "
        f"{'Lemke':<10} {'piv':>4} {'Lbits':>5} {'inSet':>5}"
    )
    print(header2)
    print("-" * len(header2))
    for r in records:
        e = r["enum"]
        s = r["stats"]
        lem = r["lemke"]
        if lem is None:
            lstr, lpiv, lbit, lset = "-", 0, 0, "-"
        else:
            lstr = lem["status"]
            lpiv = lem["pivots"]
            lbit = lem["max_bits"]
            lset = "" if lem["solution_in_enumerated_set"] is None else ("Y" if lem["solution_in_enumerated_set"] else "N")
        print(
            f"{r['name']:<34} {r['D']:>2} {e['masks_tested']:>6} {e['feasible_masks']:>5} "
            f"{e['singular_masks']:>4} {e['num_solutions']:>4} {r['expected_witnesses']:>3} "
            f"{r['spurious']:>4} {s['fractional_solutions']:>4} {r['nonboolean']:>4} "
            f"{('Y' if r['one_to_one'] else 'N'):>3} {s['mask_multiplicity_max']:>4} "
            f"{str(s['deg_pairs_min']) + '/' + str(s['deg_pairs_max']):>10} "
            f"{lstr:<10} {lpiv:>4} {lbit:>5} {lset:>5}"
        )
    print()
    print_tb_table(records)


def print_tb_table(records):
    print("Table C: exact deterministic triangular branch-forward solve (natural order; z_i=0 first when branching)")
    header = (
        f"{'id':<34} {'D':>2} {'r_neg':>5} {'2^r_neg':>8} {'TB_nodes':>8} "
        f"{'TB_branch_events':>16} {'TB_max_active_br':>16} {'TB_sols':>7} {'match':>5}"
    )
    print(header)
    print("-" * len(header))
    for r in records:
        tb = r["triangular_branch"]
        if tb is None:
            print(f"{r['name']:<34} {r['D']:>2}  (not triangular diag +/-1)")
            continue
        print(
            f"{r['name']:<34} {r['D']:>2} {tb['negative_diagonal_rows']:>5} "
            f"{(1 << tb['negative_diagonal_rows']):>8} {tb['nodes']:>8} {tb['branch_events']:>16} "
            f"{tb['max_active_branches']:>16} {tb['num_solutions']:>7} "
            f"{('Y' if tb['matches_active_enumeration'] else 'N'):>5}"
        )
    print()


def print_selected_witnesses(records):
    """Show one line per pin variant with solution counts and witness details."""
    print("=" * 132)
    print("Pin comparisons (exact solution counts; expected valid witnesses; spurious/non-Boolean counts)")
    print("=" * 132)
    for r in records:
        if "pin" in r["name"] or "unpinned" in r["name"]:
            target = r.get("output_pins") or r.get("pinned_bits") or r.get("pinned_inputs")
            print(
                f"{r['name']:<36} D={r['D']:>2} expected={r['expected_witnesses']:>2} "
                f"solutions={r['enum']['num_solutions']:>2} spurious={r['spurious']} "
                f"frac={r['stats']['fractional_solutions']} nonBoolean={r['nonboolean']} "
                f"degPairs={r['stats']['deg_pairs_min']}..{r['stats']['deg_pairs_max']} "
                f"target={target}"
            )
    print()


def main():
    t0 = time.perf_counter()
    print("Complementarity pivot toy: exact finite study (Priority 9)")
    print("Command: python complementarity_pivot_toy.py")
    print(f"Python: {sys.version.split()[0]}  Platform: {sys.platform}")
    print("All arithmetic exact (Python int / fractions.Fraction). Deterministic seeds.")
    print("No O(n^(1/3)) algorithm or ECDLP claim.")
    print()

    print("-" * 132)
    print("0. Tiny elliptic curve sanity check")
    print("-" * 132)
    print(f"Curve: {ELLIPTIC['curve']}; points={ELLIPTIC['points']}; #E(F_3)={ELLIPTIC['order']}")
    print(f"Generator G={ELLIPTIC['G']}; orbit k->[k]G for k=0..3: {ELLIPTIC['orbit']}")
    print(f"Encoding: {ELLIPTIC['encoding_note']}; encoded table: {ELLIPTIC['encoded']}")
    print("Verified by affine group law with modular inverses (no lookup assumed).")
    print()

    records = []
    make_tr_gadgets(records)
    make_bi_gadgets(records)
    print_record_tables(records, "1-2. GADGET INSTANCES: TR (orthogonal ReLU) and BI (binary-indicator + equalities)")
    print_selected_witnesses(records)

    print("-" * 132)
    print("3. Positive controls")
    print("-" * 132)
    pos_records = []
    make_positive_controls(pos_records)
    print_record_tables(pos_records, "3a. Planted positive control: forward TR full adder with pinned inputs (P-matrix)")
    print("Murty least-index principal pivots on pos_tr_forward_fa_101:")
    Mpos = build_tr([("x", 1), ("y", 0), ("c", 1)],
                    [("p", 0, {"x": 1, "y": -1}), ("q", 0, {"y": 1, "x": -1}),
                     ("ab", -1, {"x": 1, "y": 1}), ("ct", -1, {"c": 1, "p": 1, "q": 1}),
                     ("s1", 0, {"p": 1, "q": 1, "c": -1}), ("s2", 0, {"c": 1, "p": -1, "q": -1})])
    murty_pos = murty_principal_pivot(Mpos["M"], Mpos["q"])
    print(f"  status={murty_pos['status']} iterations={murty_pos['iterations']} z={[fmt_frac(v) for v in murty_pos['solution_z']]}")
    print()
    direct_controls = make_direct_controls()
    print("3b. Planted symmetric positive-definite (strictly convex QP) controls")
    for c in direct_controls:
        e = c["enum"]
        p = c["props"]
        s = c["stats"]
        lem = c["lemke"]
        mur = c["murty"]
        sols_str = "; ".join("z=(" + ",".join(fmt_frac(v) for v in z) + ")" for z in e["solutions"])
        print(f"{c['name']}: D={len(c['M'])} M={c['M']} q={c['q']}")
        print(f"  solutions={e['num_solutions']} singular_masks={e['singular_masks']} sols: {sols_str}")
        print(f"  P={p['P']['is_P']} (min_minor={p['P']['min_minor']}, checked={p['P']['minors_checked']}), "
              f"PD={p['PD']['is_PD']} ({p['PD']['witness']}), symmetric={p['symmetric']}, "
              f"lower_tri={p['lower_triangular']}, tri_pos_diag={p['triangular_positive_diagonal']}, "
              f"PSD={p['monotone_PSD']['is_PSD']}")
        print(f"  deg_pairs={s['deg_pairs_min']}..{s['deg_pairs_max']} fractional={s['fractional_solutions']} "
              f"min_positive={fmt_frac(s['min_positive_coordinate'])}")
        print(f"  Lemke: status={lem['status']} pivots={lem['pivots']} max_bits={lem['max_bits']} "
              f"z={[fmt_frac(v) for v in lem['solution_z']] if lem['solution_z'] is not None else None}")
        print(f"  Murty: status={mur['status']} iterations={mur['iterations']} "
              f"z={[fmt_frac(v) for v in mur['solution_z']] if mur['solution_z'] is not None else None}")
    print()

    print("-" * 132)
    print("4. Negative controls: signed/general max, infeasible pin, fractional LP relaxation, random LCPs")
    print("-" * 132)
    sap = signed_abs_pair_check()
    print("4a. Signed real max(0,x) pair u>=0,v>=0, x=u-v, uv=0 via w=(v,u):")
    print(f"  M={sap['M']}, q={sap['q']}, D=2, active-set enumeration: {sap['enum']['num_solutions']} isolated solutions, "
          f"singular_masks={sap['enum']['singular_masks']}, feasible_masks={sap['enum']['feasible_masks']}")
    print(f"  matrix P={sap['props']['P']['is_P']} (min_minor={sap['props']['P']['min_minor']}), "
          f"PD={sap['props']['PD']['is_PD']} ({sap['props']['PD']['witness']}), "
          f"PSD={sap['props']['monotone_PSD']['is_PSD']} ({sap['props']['monotone_PSD']['witness']}), "
          f"sym={sap['props']['symmetric']}, tri_pos={sap['props']['triangular_positive_diagonal']}")
    print("  verified ray points (z=(u,v), max(0,x)=u): " +
          "; ".join(f"z=({fmt_frac(z[0])},{fmt_frac(z[1])})->{fmt_frac(mx)}" for z, mx, _ in sap["sample_points"]))
    print("  => unbounded continuum of solutions (two rays), not P-matrix, no unique complementarity solution.")
    print()

    flp = fractional_lp_control()
    print("4b. Relaxed LP/convex-hull complementarity encoding of XOR with pin z=1 (no per-bit exclusivity):")
    print(f"  D={flp['D']} variables (x,y,z free nonnegative with zero rows + one dummy row per hull inequality).")
    for tag, (ok, xyz, w) in flp["results"].items():
        print(f"  candidate {tag}: LCP_verified={ok} (x,y,z)=({','.join(fmt_frac(v) for v in xyz)})")
    print(f"  fractional point equals 1/2*(0,1,1)+1/2*(1,0,1) = ({','.join(fmt_frac(v) for v in flp['mixture'])}).")
    print("  => 0.5*(XOR witnesses) is an exact LCP solution: spurious fractional witness survives any convex")
    print("     LP/extended/big-M relaxation that does not individually force bit exclusivity. Zero")
    print("     rows/columns make active systems singular; continuum (not an isolated enumeration).")
    print()

    # explicit infeasible pin is already in BI table; also report directly
    print("4c. Infeasible BI pin bi_halfadder_pinS1T1: expected 0 witnesses and exact solution count = " +
          str(next(r["enum"]["num_solutions"] for r in records if r["name"] == "bi_halfadder_pinS1T1")))
    print()

    rnd = random_controls()
    print("4d. Random integer LCP controls (fixed seeds; D=6; entries iid uniform in {-2,-1,0,1,2}):")
    header = f"{'seed':>4} {'D':>2} {'masks':>5} {'sing':>4} {'sols':>4} {'frac':>4} {'P':>2} {'PD':>2} {'tri+':>4} {'max|M|':>6} {'max|q|':>6} {'Lemke':<9} {'piv':>4} {'Lbits':>5} {'degMin/Max':>10}"
    print(header)
    print("-" * len(header))
    for r in rnd:
        e = r["enum"]
        s = r["stats"]
        p = r["props"]
        lem = r["lemke"]
        print(f"{r['seed']:>4} {r['D']:>2} {e['masks_tested']:>5} {e['singular_masks']:>4} {e['num_solutions']:>4} "
              f"{s['fractional_solutions']:>4} {fmt_prop_bool(p['P']['is_P']):>2} {fmt_prop_bool(p['PD']['is_PD']):>2} "
              f"{fmt_prop_bool(p['triangular_positive_diagonal']):>4} {p['max_abs_M']:>6} {p['max_abs_q']:>6} "
              f"{lem['status']:<9} {lem['pivots']:>4} {lem['max_bits']:>5} {str(s['deg_pairs_min'])+'/'+str(s['deg_pairs_max']):>10}")
    for r in rnd:
        sols = "; ".join("z=(" + ",".join(fmt_frac(v) for v in z) + ")" for z in r["enum"]["solutions"])
        print(f"  seed {r['seed']}: M={r['M']} q={r['q']} sols: {sols if sols else '(none isolated)'}")
    print()

    # Summary aggregations
    print("=" * 132)
    print("5. Summary checks and stopping-rule tally")
    print("=" * 132)
    tot = len(records)
    n_spur = sum(1 for r in records if r["spurious"] > 0 or r["bad_lcp"] > 0 or r["nonboolean"] > 0 or r["stats"]["fractional_solutions"] > 0)
    n_match = sum(1 for r in records if r["one_to_one"])
    n_P = sum(1 for r in records if r["props"]["P"]["is_P"] is True)
    n_PD = sum(1 for r in records if r["props"]["PD"]["is_PD"] is True)
    n_tri_pos = sum(1 for r in records if r["props"]["triangular_positive_diagonal"])
    n_lemke_sol = sum(1 for r in records if r["lemke"] and r["lemke"]["status"] == "SOLUTION")
    n_lemke_non = sum(1 for r in records if r["lemke"] and r["lemke"]["status"] != "SOLUTION")
    n_lemke_badset = sum(1 for r in records if r["lemke"] and r["lemke"]["solution_in_enumerated_set"] is False)
    max_lemke_piv = max((r["lemke"]["pivots"] for r in records if r["lemke"]), default=0)
    max_lemke_bits = max((r["lemke"]["max_bits"] for r in records if r["lemke"]), default=0)
    print(f"Gadget instances (TR+BI): {tot}")
    print(f"  exact one-to-one relation matches: {n_match}/{tot}")
    print(f"  instances with spurious/fractional/non-Boolean/bad-LCP solutions: {n_spur}/{tot}")
    print(f"  P-matrix true: {n_P}/{tot}; PD true: {n_PD}/{tot}; triangular positive diagonal: {n_tri_pos}/{tot}")
    print(f"  Lemke returned SOLUTION: {n_lemke_sol}/{tot}; non-solution status: {n_lemke_non}; "
          f"solution outside enumerated set: {n_lemke_badset}; max pivots={max_lemke_piv}; max rational bits={max_lemke_bits}")
    print(f"  max D among gadget instances: {max(r['D'] for r in records)}; "
          f"max |coefficient|: M={max(r['props']['max_abs_M'] for r in records)}, "
          f"q={max(r['props']['max_abs_q'] for r in records)}")
    print(f"  max active masks enumerated in one call: {max(r['enum']['masks_tested'] for r in records)}")
    n_tb_ok = sum(1 for r in records if r["triangular_branch"] and r["triangular_branch"]["matches_active_enumeration"])
    n_tri = sum(1 for r in records if r["triangular_branch"] is not None)
    max_tb_nodes = max((r["triangular_branch"]["nodes"] for r in records if r["triangular_branch"]), default=0)
    max_tb_2r = max(((1 << r["triangular_branch"]["negative_diagonal_rows"]) for r in records if r["triangular_branch"]), default=0)
    print(f"  triangular branch-forward solver matched active-set enumeration on {n_tb_ok}/{n_tri} triangular matrices; "
          f"max TB nodes={max_tb_nodes} (max 2^r_neg={max_tb_2r})")
    print()
    print("Key observed facts (finite toys only):")
    print("  * Every unpinned TR/BI gadget and every output-pinned TR/BI gadget has an exact one-to-one")
    print("    projection onto valid Boolean/integer witnesses (no spurious fractional/non-Boolean solutions)")
    print("    when free input bits are individually forced by w_i=1-z_i and gates use orthogonal ReLU rows.")
    print("  * Free inputs and output-pin helpers have diagonal -1, so those matrices are NOT P, NOT PD and")
    print("    NOT monotone (negative diagonal certificate); they are lower triangular with sign-mixed diagonal.")
    print("    Pinning inputs as constants (forward evaluation) removes all negative diagonal rows and yields")
    print("    a lower-triangular positive-diagonal P-matrix: unique solution, direct forward solve.")
    print("  * Pinning an output in TR adds 2 degenerate helper indices per pinned bit (z=w=0) and D+2; in BI")
    print("    pinning an explicit output bit costs 0 extra rows (its diagonal flips -1 to +1, reducing r_neg by 1)")
    print("    while the equality-helper rows remain diagonal -1.")
    print("  * Negative diagonal rows r_neg = unpinned bit variables (TR: free input bits; BI: all unpinned")
    print("    bits) + 2*(pin gadgets or equality gadgets). Pinned BI output bits flip -1 to +1. The exact")
    print("    triangular branch-forward solver matched enumeration on all TR/BI instances; its DFS nodes grow")
    print("    with, but are pruned below, 2^r_neg. This is exponential in the number of unfixed bits in the")
    print("    worst case (and 2^r_neg counts helper rows too, so it is a conservative upper-bound scale).")
    print("  * Relaxed LP/convex-hull complementarity (no per-bit exclusivity) DOES admit fractional spurious")
    print("    solutions at the target pin, e.g. (x,y,z)=(1/2,1/2,1) for XOR pinned to z=1.")
    print(f"  * Lemke (covering vector ones, lexicographic tie-break) returned SOLUTION on {n_lemke_sol}/{tot} gadget")
    print(f"    instances and RAY on {n_lemke_non}/{tot}; no cycles/limits; max pivots={max_lemke_piv}; every")
    print("    returned solution was in the enumerated set. RAY occurs even for feasible instances (e.g. pinned")
    print("    helper rows), so this fixed Lemke rule is not a guaranteed solver here. No polynomial pivot bound")
    print("    is proved or observed at scale. Random controls show non-P/non-PD matrices, fractional solutions")
    print("    and varied Lemke statuses.")
    print()
    elapsed = time.perf_counter() - t0
    print(f"runtime_internal_sec={elapsed:.3f}")
    print("END")


if __name__ == "__main__":
    main()
