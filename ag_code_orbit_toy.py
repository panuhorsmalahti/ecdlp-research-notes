#!/usr/bin/env python3
"""
Smallest falsifiable study: x-orbit word f(k)=x([k]G) over F_p as an
evaluation/AG code and list-recovery problem (Idea 5, FRESH_20_RESEARCH_IDEAS).

All arithmetic is exact over F_p / F_n. No O(n^(1/3)) or ECDLP claim is made.
The full-orbit word is used only as a diagnostic instrument; public discovery
costs and preprocessing are accounted for in AG_CODE_ORBIT_OPTION.md.

Usage: python ag_code_orbit_toy.py
"""

from __future__ import annotations

import math
import random
import time
from collections import Counter, defaultdict
from itertools import product

SEED = 20261216
PRINT_SECTIONS = True


# ---------------------------------------------------------------------------
# Basic arithmetic, elliptic curve orbit, validation
# ---------------------------------------------------------------------------

def is_prime(m: int) -> bool:
    if m < 2:
        return False
    if m % 2 == 0:
        return m == 2
    d = 3
    while d * d <= m:
        if m % d == 0:
            return False
        d += 2
    return True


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
        lam = (3 * x1 * x1 + a) * pow((2 * y1) % p, -1, p) % p
    else:
        lam = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_mul(k: int, P, p: int, a: int):
    R = None
    A = P
    while k:
        if k & 1:
            R = ec_add(R, A, p, a)
        A = ec_add(A, A, p, a)
        k >>= 1
    return R


def count_points(p: int, a: int, b: int) -> int:
    c = 1
    for x in range(p):
        r = (x * x * x + a * x + b) % p
        if r == 0:
            c += 1
        elif pow(r, (p - 1) // 2, p) == 1:
            c += 2
    return c


def make_fixture(name, p, a, b, n, G):
    assert is_prime(p) and is_prime(n), (name, "primality")
    assert (4 * a * a * a + 27 * b * b) % p != 0, (name, "singular")
    gx, gy = G
    assert (gy * gy - (gx * gx * gx + a * gx + b)) % p == 0, (name, "G not on curve")
    assert count_points(p, a, b) == n, (name, "#E != n")
    pts = []
    P = G
    for k in range(1, n):
        pts.append(P)
        P = ec_add(P, G, p, a)
    assert P is None, (name, "nG != O")
    assert len(set(pts)) == n - 1, (name, "orbit not distinct")
    xs = [P[0] for P in pts]
    ys = [P[1] for P in pts]
    assert len(set(xs)) == (n - 1) // 2, (name, "x pairing")
    assert all(0 <= gx < p and 0 <= gy < p for gx, gy in pts), (name, "affine")
    assert all(gy % p != 0 for gx, gy in pts), (name, "odd prime order y!=0")
    return {
        "name": name, "p": p, "a": a, "b": b, "n": n, "G": G,
        "N": n - 1, "pts": pts, "xs": xs, "ys": ys,
    }


# ---------------------------------------------------------------------------
# Polynomial evaluation-code exact profiles
# ---------------------------------------------------------------------------

def poly_profile(p, ys, rs, D):
    """
    Exact histogram over all p^D polynomials P(z)=sum_{j=0}^{D-1} c_j z^j
    of the number of indices i with P(r_i)=y_i (indices are the full word
    positions; repeated residues are counted separately).
    Returns (hist: Counter agreement->#polys, stats dict).
    """
    N = len(ys)
    hist = Counter()
    if D == 1:
        freq = Counter(ys)
        hist[0] += p - len(freq)
        for v in freq.values():
            hist[v] += 1
        return hist, {"candidates": p, "residual_point_updates": N}
    if D == 2:
        for c1 in range(p):
            freq = [0] * p
            for i in range(N):
                b = (ys[i] - c1 * rs[i]) % p
                freq[b] += 1
            nz = 0
            for f in freq:
                if f:
                    hist[f] += 1
                    nz += 1
            hist[0] += p - nz
        return hist, {"candidates": p * p, "residual_point_updates": p * N}
    # D >= 3: fix c_1..c_{D-1}; tally c_0 intercept frequencies.
    rpows = [None] * D
    for j in range(1, D):
        rpows[j] = [pow(r, j, p) for r in rs]
    for coeffs in product(range(p), repeat=D - 1):
        res = ys[:]
        for j, c in enumerate(coeffs, start=1):
            if c:
                pw = rpows[j]
                res = [(res[i] - c * pw[i]) % p for i in range(N)]
        freq = [0] * p
        for v in res:
            freq[v] += 1
        nz = 0
        for f in freq:
            if f:
                hist[f] += 1
                nz += 1
        hist[0] += p - nz
    return hist, {
        "candidates": p ** D,
        "residual_point_updates": (p ** (D - 1)) * N * (D - 1),
    }


def list_size_at(hist, t):
    return sum(c for a, c in hist.items() if a >= t)


def max_and_list(hist):
    amax = max(a for a, c in hist.items() if c > 0)
    return amax, hist[amax]


def permuted_control(poly_func, p, ys, rs, trials, seed_tag, **kwargs):
    rng = random.Random(SEED + seed_tag)
    vals = []
    for _ in range(trials):
        arr = ys[:]
        rng.shuffle(arr)
        h, _ = poly_func(p, arr, rs, **kwargs)
        vals.append(max(a for a, c in h.items() if c > 0))
    return vals


# ---------------------------------------------------------------------------
# Rational functions of degree <= 1 over F_p (affine + simple poles)
# ---------------------------------------------------------------------------

def mobius_pole_hist(p, ys, inv=None):
    """
    Exact histogram over all functions a + b/(z-c) with
    c in F_p, a in F_p, b in F_p^* (p^2(p-1) functions), counting agreement
    at the word indices i (residue rs_i = (i+1) mod p). Indices with residue c
    are poles and never agree. Lines b=0 (constants) are excluded here.
    """
    if inv is None:
        inv = [0] * p
        for x in range(1, p):
            inv[x] = pow(x, p - 2, p)
    N = len(ys)
    rs = [k % p for k in range(1, N + 1)]
    res_indices = defaultdict(list)
    for idx, r in enumerate(rs):
        res_indices[r].append(idx)
    hist = Counter()
    total_pole = p * p * (p - 1)
    for c in range(p):
        grp = {}
        for r, idxs in res_indices.items():
            if r == c:
                continue
            u = inv[(r - c) % p]
            for idx in idxs:
                key = (u, ys[idx])
                grp[key] = grp.get(key, 0) + 1
        sup = [(u, y, w) for (u, y), w in grp.items()]
        S = len(sup)
        lines = {}
        for i in range(S):
            ui, yi, wi = sup[i]
            local = {}
            for j in range(S):
                if j == i:
                    continue
                uj, yj, wj = sup[j]
                du = (uj - ui) % p
                if du == 0:
                    continue
                bb = (yj - yi) * inv[du] % p
                if bb == 0:
                    continue  # constant function; handled in affine family
                aa = (yi - bb * ui) % p
                key = (bb, aa)
                local[key] = local.get(key, 0) + wj
            for key, ow in local.items():
                if key not in lines:
                    lines[key] = wi + ow
            sc = (p - 1) - len(local)
            if sc:
                hist[wi] += sc
        for ag in lines.values():
            hist[ag] += 1
    hist[0] += total_pole - sum(hist.values())
    assert sum(hist.values()) == total_pole
    return hist


def rational_deg1_profile(p, ys, inv=None):
    rs = [k % p for k in range(1, len(ys) + 1)]
    aff_hist, aff_stats = poly_profile(p, ys, rs, 2)
    pole_hist = mobius_pole_hist(p, ys, inv)
    hist = aff_hist + pole_hist
    assert sum(hist.values()) == p ** 3, (sum(hist.values()), p ** 3)
    return hist, {"functions": p ** 3, "affine": p * p, "pole": p * p * (p - 1)}


def brute_rational_deg1_hist(p, ys):
    """Independent brute-force histogram for tiny fixtures: all p^3 functions."""
    N = len(ys)
    rs = [k % p for k in range(1, N + 1)]
    inv = [0] * p
    for x in range(1, p):
        inv[x] = pow(x, p - 2, p)
    hist = Counter()
    # affine A*z+B
    for A in range(p):
        for B in range(p):
            cnt = sum(1 for i in range(N) if (A * rs[i] + B) % p == ys[i])
            hist[cnt] += 1
    # pole a + b/(z-c)
    for c in range(p):
        for a0 in range(p):
            for b0 in range(1, p):
                cnt = 0
                for i in range(N):
                    r = rs[i]
                    if r == c:
                        continue
                    if (a0 + b0 * inv[(r - c) % p]) % p == ys[i]:
                        cnt += 1
                hist[cnt] += 1
    return hist


# ---------------------------------------------------------------------------
# Linear recurrence words and Berlekamp-Massey
# ---------------------------------------------------------------------------

def bm_linear_complexity(s, p):
    C = [1]
    B = [1]
    L = 0
    m = 1
    b = 1
    for N in range(len(s)):
        d = s[N] % p
        for i in range(1, L + 1):
            d = (d + C[i] * s[N - i]) % p
        if d == 0:
            m += 1
            continue
        T = C[:]
        coef = d * pow(b, -1, p) % p
        need = len(B) + m
        if len(C) < need:
            C.extend([0] * (need - len(C)))
        for j in range(len(B)):
            C[j + m] = (C[j + m] - coef * B[j]) % p
        if 2 * L <= N:
            L = N + 1 - L
            B = T
            b = d
            m = 1
        else:
            m += 1
    return L


def recurrence_profile(p, ys, d):
    """
    Exact histogram over all p^d coefficient vectors (c_1,...,c_d) of the
    number of valid positions k=d+1..N (indices d..N-1 in 0-based array) with
    s_k + c_1 s_{k-1} + ... + c_d s_{k-d} = 0 over F_p.
    """
    N = len(ys)
    positions = list(range(d, N))
    hist = Counter()
    if d == 1:
        for c1 in range(p):
            cnt = 0
            for idx in positions:
                if (ys[idx] + c1 * ys[idx - 1]) % p == 0:
                    cnt += 1
            hist[cnt] += 1
        return hist, {"candidates": p, "position_checks": p * len(positions)}
    if d == 2:
        for c1 in range(p):
            for c2 in range(p):
                cnt = 0
                for idx in positions:
                    if (ys[idx] + c1 * ys[idx - 1] + c2 * ys[idx - 2]) % p == 0:
                        cnt += 1
                hist[cnt] += 1
        return hist, {"candidates": p * p, "position_checks": p * p * len(positions)}
    for coeffs in product(range(p), repeat=d):
        cnt = 0
        for idx in positions:
            v = ys[idx]
            for j, c in enumerate(coeffs, start=1):
                v += c * ys[idx - j]
            if v % p == 0:
                cnt += 1
        hist[cnt] += 1
    return hist, {"candidates": p ** d, "position_checks": (p ** d) * len(positions)}


# ---------------------------------------------------------------------------
# AG code/function space L(mO) evaluated on the orbit points
# ---------------------------------------------------------------------------

def ag_m2_hist(p, n):
    """Exact agreement histogram of F=a+b*x in L(2O) against the word x."""
    N = n - 1
    hist = Counter()
    hist[N] += 1  # F = x
    hist[2] += (p - 1) * ((n - 1) // 2)
    hist[0] += p * p - 1 - (p - 1) * ((n - 1) // 2)
    assert sum(hist.values()) == p * p
    return hist


def ag_m3_formula(p, n):
    """Exact agreement-3 count among F in L(3O), and exact F=x count."""
    # triples of distinct nonzero orbit indices summing to 0 mod n
    triples = (n - 1) * (n - 5) // 6
    return triples, (p - 1) * triples


def ag_m3_hist_bruteforce_tiny(p, xs, ys):
    """Exhaustive histogram over F=a+b*x+c*y in L(3O) against the word ys."""
    N = len(xs)
    hist = Counter()
    # G=F-x = a0 + b0*x + c0*y; agreement = zeros of G on orbit.
    for a0 in range(p):
        for b0 in range(p):
            for c0 in range(p):
                cnt = 0
                for i in range(N):
                    if (a0 + b0 * xs[i] + c0 * ys[i]) % p == 0:
                        cnt += 1
                hist[cnt] += 1
    return hist


def ag_sample_random_functions(p, xs_coord, ys_coord, word, m, trials, rng):
    """Sample random F in L(mO) and count agreement with the received word."""
    best = 0
    N = len(xs_coord)
    for _ in range(trials):
        if m == 2:
            a0 = rng.randrange(p)
            b0 = rng.randrange(p)
            c0 = 0
        else:
            a0 = rng.randrange(p)
            b0 = rng.randrange(p)
            c0 = rng.randrange(p)
        cnt = 0
        for i in range(N):
            val = a0 + b0 * xs_coord[i] + c0 * ys_coord[i]
            if val % p == word[i]:
                cnt += 1
        if cnt > best:
            best = cnt
    return best


# ---------------------------------------------------------------------------
# Exact linear algebra, Berlekamp-Welch and Guruswami-Sudan (diagnostic)
# ---------------------------------------------------------------------------

def rref_mod(rows, ncols, p):
    A = [row[:] for row in rows]
    m = len(A)
    piv = []
    r = 0
    ops = 0
    for c in range(ncols):
        pivrow = None
        for i in range(r, m):
            if A[i][c] % p:
                pivrow = i
                break
        if pivrow is None:
            continue
        if pivrow != r:
            A[r], A[pivrow] = A[pivrow], A[r]
        inv = pow(A[r][c], -1, p)
        if inv != 1:
            rowr = A[r]
            for j in range(c, ncols):
                rowr[j] = rowr[j] * inv % p
            ops += ncols - c
        for i in range(m):
            if i != r and A[i][c] % p:
                f = A[i][c]
                rowi = A[i]
                rowr = A[r]
                for j in range(c, ncols):
                    rowi[j] = (rowi[j] - f * rowr[j]) % p
                ops += ncols - c
        piv.append(c)
        r += 1
        if r == m:
            break
    return A, piv, {"rows": m, "cols": ncols, "pivots": len(piv), "elim_ops": ops}


def poly_trim(P):
    P = [c for c in P]
    while len(P) > 1 and P[-1] == 0:
        P.pop()
    return P


def poly_eval(P, x, p):
    v = 0
    for c in reversed(P):
        v = (v * x + c) % p
    return v


def poly_divmod(Q, E, p):
    Q = poly_trim(Q)
    E = poly_trim(E)
    if len(E) == 1 and E[0] == 0:
        return None, None
    if len(Q) < len(E):
        return [0], Q
    inv_lead = pow(E[-1], -1, p)
    R = Q[:]
    qdeg = len(Q) - len(E)
    quot = [0] * (qdeg + 1)
    for j in range(qdeg, -1, -1):
        coef = R[j + len(E) - 1] * inv_lead % p
        quot[j] = coef
        if coef:
            for k in range(len(E)):
                R[j + k] = (R[j + k] - coef * E[k]) % p
    rem = poly_trim(R[:len(E) - 1]) if len(E) > 1 else [0]
    return poly_trim(quot), rem


def bw_decode(xs, ys, p, k, e):
    """
    Berlekamp-Welch for degree<=k polynomials on distinct xs, tolerating e
    errors. Diagnostic implementation; returns (P or None, stats).
    """
    N = len(xs)
    ncols = (k + e + 1) + e
    rows = []
    for i in range(N):
        xi = xs[i]
        yi = ys[i] % p
        row = [0] * (ncols + 1)
        pw = 1
        for j in range(k + e + 1):
            row[j] = pw
            pw = pw * xi % p
        pw = 1
        for j in range(e):
            row[k + e + 1 + j] = (-yi * pw) % p
            pw = pw * xi % p
        row[ncols] = yi * pow(xi, e, p) % p
        rows.append(row)
    A, piv, stats = rref_mod(rows, ncols + 1, p)
    stats["unknowns"] = ncols
    if ncols in piv:
        stats["status"] = "inconsistent"
        return None, stats
    x = [0] * ncols
    for ridx, pc in enumerate(piv):
        x[pc] = A[ridx][ncols] % p
    q = x[:k + e + 1]
    elow = x[k + e + 1:]
    E = elow + [1]
    P, rem = poly_divmod(q, E, p)
    if P is None or any(v % p for v in rem):
        stats["status"] = "nondivisible"
        return None, stats
    P = poly_trim(P)
    if len(P) - 1 > k:
        stats["status"] = "degree_too_high"
        return None, stats
    agree = sum(1 for i in range(N) if poly_eval(P, xs[i], p) == ys[i] % p)
    stats["status"] = "ok" if agree >= N - e else "verify_failed"
    stats["agreement"] = agree
    return P, stats


def gs_list_decode(xs, ys, p, k, t, m, l):
    """
    Guruswami-Sudan diagnostic on tiny n/degree with multiplicity m and
    deg_Y(Q) <= l-1. Returns (list of polys, stats). Root extraction is by
    brute force over all p^(k+1) polynomials (tiny diagnostic only).
    """
    N = len(xs)
    constraints_per_point = m * (m + 1) // 2
    total_constraints = N * constraints_per_point
    D_X = None
    variables = None
    for cand_D in range(0, t * m):  # require D_X < t*m
        vars_cand = []
        for b in range(l):
            max_a = cand_D - k * b
            for a in range(max_a + 1):
                vars_cand.append((a, b))
        if len(vars_cand) > total_constraints:
            D_X = cand_D
            variables = vars_cand
            break
    if D_X is None:
        return None, {"status": "no_parameters_within_t*m", "list": None}

    rows = []
    for i in range(N):
        x0 = xs[i] % p
        y0 = ys[i] % p
        for alpha in range(m):
            for beta in range(m - alpha):
                row = [0] * len(variables)
                for col, (a, b) in enumerate(variables):
                    if a < alpha or b < beta:
                        continue
                    coef = math.comb(a, alpha) * math.comb(b, beta)
                    coef %= p
                    term = coef * pow(x0, a - alpha, p) % p
                    term = term * pow(y0, b - beta, p) % p
                    row[col] = term
                rows.append(row)
    A, piv, stats = rref_mod(rows, len(variables), p)
    free_cols = [c for c in range(len(variables)) if c not in set(piv)]
    stats.update({
        "D_X": D_X, "m": m, "l": l, "t": t, "k": k,
        "monomials": len(variables), "constraints": total_constraints,
        "nullity": len(free_cols),
    })
    if not free_cols:
        stats["status"] = "zero_kernel"
        return [], stats
    fcol = free_cols[0]
    qvec = [0] * len(variables)
    qvec[fcol] = 1
    for ridx, pc in enumerate(piv):
        qvec[pc] = (-A[ridx][fcol]) % p
    # Q(X,Y)=sum_b q_b(X) Y^b
    q_by_b = [[0] * (D_X + 1) for _ in range(l)]
    for val, (a, b) in zip(qvec, variables):
        q_by_b[b][a] = val
    # Diagnostic root extraction: evaluate Q(X,f(X)) at D_X+1 field points
    # (valid because D_X < p in tiny diagnostics) for each f of degree <= k.
    if not (D_X < p):
        stats["status"] = "D_X_not_lt_p_use_factorization"
        return None, stats
    roots = []
    checked = 0
    for coeffs in product(range(p), repeat=k + 1):
        checked += 1
        f_vals = [0] * (D_X + 1)
        ok_zero = True
        for x0 in range(D_X + 1):
            fx = 0
            for c in reversed(coeffs):
                fx = (fx * x0 + c) % p
            # evaluate q_b(x0)
            tot = 0
            fpow = 1
            for b in range(l):
                qb = 0
                for c in reversed(q_by_b[b]):
                    qb = (qb * x0 + c) % p
                tot = (tot + qb * fpow) % p
                fpow = fpow * fx % p
            if tot % p != 0:
                ok_zero = False
                break
        if ok_zero:
            roots.append(coeffs)
    lst = []
    for coeffs in roots:
        agree = sum(1 for i in range(N)
                    if poly_eval(list(coeffs), xs[i], p) == ys[i] % p)
        if agree >= t:
            lst.append(coeffs)
    stats["status"] = "ok"
    stats["root_candidates_checked"] = checked
    stats["bivariate_root_polys"] = len(roots)
    stats["list_size"] = len(lst)
    return sorted(lst), stats


# ---------------------------------------------------------------------------
# Reporting helpers
# ---------------------------------------------------------------------------

def fmt_row(cols, widths):
    return "  ".join(str(c).rjust(w) if isinstance(c, int) else str(c).ljust(w)
                     for c, w in zip(cols, widths))


def main():
    t_start = time.time()
    print("=" * 78)
    print("AG-code / list-recovery study of the x-orbit word f(k)=x([k]G)")
    print("Deterministic diagnostic; seed = %d; exact arithmetic over F_p." % SEED)
    print("No O(n^(1/3)) or ECDLP claim. Full-orbit use is diagnostic only.")
    print("=" * 78)

    fixtures = [
        make_fixture("E17_11", 17, 2, 6, 11, (1, 3)),
        make_fixture("T101", 101, 59, 6, 107, (78, 4)),
        make_fixture("T211", 211, 166, 158, 227, (155, 121)),
    ]
    print("\n[0] Fixture validation (p,a,b,n prime; #E=n; G generator; x pairing)")
    for F in fixtures:
        p, n, N = F["p"], F["n"], F["N"]
        rs = [k % p for k in range(1, N + 1)]
        mult = Counter(rs)
        res_sets = defaultdict(list)
        for k in range(1, N + 1):
            res_sets[k % p].append(F["xs"][k - 1])
        max_any = 0
        for r, vals in res_sets.items():
            max_any += max(Counter(vals).values())
        mdist = dict(sorted(Counter(mult.values()).items()))
        dup_res = sorted([r for r, c in mult.items() if c > 1])
        dup_equal_x = []
        for r in dup_res:
            vals = res_sets[r]
            if len(set(vals)) < len(vals):
                dup_equal_x.append(r)
        print(f"{F['name']:7s} p={p:3d} a={F['a']:3d} b={F['b']:3d} n={n:3d} "
              f"G={F['G']} N=n-1={N} #E={n}")
        print(f"        index domain k=1..{N}, residues k mod p: distinct={len(mult)} "
              f"multiplicities={mdist} n>p? {n > p}")
        if dup_res:
            print(f"        duplicated residues={dup_res}; duplicated residues with equal x="
                  f"{dup_equal_x}")
        print(f"        max agreement of an ARBITRARY function of (k mod p)="
              f"{max_any}/{N} (function on F_p, generally degree p-1)")
        F["rs"] = rs
        F["max_any_index_function"] = max_any

    # ------------------------------------------------------------------
    print("\n" + "=" * 78)
    print("[1] Low-degree polynomial evaluation-code tests over F_p in index z=k mod p")
    print("    P(z)=sum_{j<D} c_j z^j; exact histogram over all p^D polynomials.")
    print("    Repeated residues (n>p) are repeated coordinates counted per index.")
    print("=" * 78)

    poly_summary = {}
    poly_tests = {
        "E17_11": [(D, 20 if D <= 4 else 8) for D in (1, 2, 3, 4, 5)],
        "T101": [(1, 30), (2, 30), (3, 8)],
        "T211": [(1, 30), (2, 30), (3, 3)],
    }
    for F in fixtures:
        name, p, n, N, ys, rs = F["name"], F["p"], F["n"], F["N"], F["xs"], F["rs"]
        # maximum multiplicity of an evaluation index residue
        mult_max = max(Counter(rs).values())
        print(f"\nFixtures {name}: N={N}, p={p}, multiplicity_max={mult_max}")
        print("D  A_max  A_max/N  list@A_max  t_uni  t_J   t_GS_low | rand_trials rand_mean rand_max p_emp | candidates")
        for D, trials in poly_tests[name]:
            hist, stats = poly_profile(p, ys, rs, D)
            amax, list_max = max_and_list(hist)
            # Pairwise agreement bound between two distinct degree<D polynomials:
            # <= (D-1) distinct residues, each contributing <= mult_max indices.
            lam = min(N, mult_max * (D - 1))
            dmin_lower = N - lam
            t_uni = N - (dmin_lower - 1) // 2 if dmin_lower >= 1 else 1
            t_j = math.isqrt(lam * N) + 1  # strict t^2 > lam*N
            t_gs_low = math.isqrt((D - 1) * N) + 1  # clean distinct-column Johnson threshold
            rvals = permuted_control(poly_profile, p, ys, rs, trials, 1000 + 37 * p + D, D=D)
            rmean = sum(rvals) / len(rvals)
            rmax = max(rvals)
            pemp = (1 + sum(1 for v in rvals if v >= amax)) / (len(rvals) + 1)
            print(f"{D:1d}  {amax:5d}  {amax/N:7.4f}  {list_max:10d}  {t_uni:5d}  {t_j:4d}  "
                  f"{t_gs_low:8d} | {trials:11d} {rmean:9.3f} {rmax:8d} {pemp:5.3f} | {stats['candidates']}")
            # list sizes at selected low thresholds (useful for list-size growth)
            if D <= 3 and name != "E17_11":
                t_list = amax
                ls_amax = list_size_at(hist, amax)
                ls_am1 = list_size_at(hist, max(1, amax - 1))
                ls_3 = list_size_at(hist, 3)
                below = (D == 1) or (amax < math.isqrt((D - 1) * N) + 1)
                extra = " (D=1 constants: t_GS=1 trivial)" if D == 1 else ""
                print(f"    list sizes: L(>={amax})={ls_amax}, L(>={max(1,amax-1)})={ls_am1}, L(>=3)={ls_3}; "
                      f"t_GS(clean)={math.isqrt((D-1)*N)+1}, A_max<t_GS or D=1={below}{extra}")
            poly_summary[(name, D)] = {
                "hist": hist, "amax": amax, "list_max": list_max,
                "t_uni": t_uni, "t_j": t_j, "t_gs_low": t_gs_low,
                "rand": rvals, "pemp": pemp, "candidates": stats["candidates"],
            }
        # show top histogram for tiny exhaustive
        if name == "E17_11":
            for D in (1, 2, 3, 4, 5):
                h = poly_summary[(name, D)]["hist"]
                top = sorted(h.items(), reverse=False)
                nz = {a: c for a, c in top if c > 0 and a >= 1}
                print(f"    E17_11 D={D} nonzero-agreement histogram {nz}")

    # Planted polynomial positive control on full toy word (duplicated residues included)
    print("\nPlanted polynomial positive control on full word (degree<=2, D=3):")
    planted_poly_summary = {}
    for F in fixtures:
        name, p, N, rs = F["name"], F["p"], F["N"], F["rs"]
        c0, c1, c2 = (5, 3, 2) if p == 17 else ((7, 4, 3) if p == 101 else (9, 2, 5))
        word = [(c0 + c1 * r + c2 * r * r) % p for r in rs]
        e = 2 if name == "E17_11" else 5
        corrupt = word[:]
        for i in range(e):
            corrupt[i] = (corrupt[i] + i + 1) % p
        hist, stats = poly_profile(p, corrupt, rs, 3)
        amax, lmax = max_and_list(hist)
        recovered = (amax == N - e and lmax == 1)
        print(f"  {name:7s} P*(z)={c2}z^2+{c1}z+{c0}, N={N}, errors={e}, planted agreement={N-e}: "
              f"exact A_max={amax}, list@max={lmax}, unique_recovery={recovered}")
        planted_poly_summary[name] = (amax, lmax, N - e, recovered)

    # ------------------------------------------------------------------
    print("\n" + "=" * 78)
    print("[2] Rational functions of degree <=1 over F_p in index z=k mod p")
    print("    Exact over all p^3 functions: A z+B and a+b/(z-c), b!=0.")
    print("    Poles are excluded from agreement; exact line-histogram oracle.")
    print("=" * 78)

    # Cross-check algorithm against brute force on tiny fixture
    inv_cache = {}
    for F in fixtures:
        p = F["p"]
        if p not in inv_cache:
            inv = [0] * p
            for x in range(1, p):
                inv[x] = pow(x, p - 2, p)
            inv_cache[p] = inv
    h_alg, _ = rational_deg1_profile(17, fixtures[0]["xs"], inv_cache[17])
    h_brute = brute_rational_deg1_hist(17, fixtures[0]["xs"])
    cross_ok = (h_alg == h_brute)
    print(f"Algorithm cross-check vs brute-force all p^3 on E17_11: {cross_ok} "
          f"(sum={sum(h_alg.values())})")
    assert cross_ok
    # Also cross-check duplicate-residue handling on a synthetic p=11,N=12 word
    rng_dup = random.Random(SEED + 4242)
    dup_ok = True
    for _ in range(5):
        ysyn = [rng_dup.randrange(11) for _ in range(12)]
        h1, _ = rational_deg1_profile(11, ysyn, None)
        h2 = brute_rational_deg1_hist(11, ysyn)
        dup_ok = dup_ok and (h1 == h2)
    print(f"Duplicate-residue cross-check (synthetic p=11, N=12, 5 words): {dup_ok}")
    assert dup_ok

    rational_summary = {}
    rat_rand_trials = {"E17_11": 20, "T101": 5, "T211": 1}
    for F in fixtures:
        name, p, n, N, ys, rs = F["name"], F["p"], F["n"], F["N"], F["xs"], F["rs"]
        hist, stats = rational_deg1_profile(p, ys, inv_cache[p])
        amax, lmax = max_and_list(hist)
        mult_max = max(Counter(rs).values())
        # Two distinct degree<=1 rational functions agree at <=2 residues.
        lam = min(N, mult_max * 2)
        dmin_lower = N - lam
        t_uni = N - (dmin_lower - 1) // 2 if dmin_lower >= 1 else 1
        t_j = math.isqrt(lam * N) + 1
        trials = rat_rand_trials[name]
        rng = random.Random(SEED + 5000 + p)
        rvals = []
        for _ in range(trials):
            arr = ys[:]
            rng.shuffle(arr)
            hh, _ = rational_deg1_profile(p, arr, inv_cache[p])
            rvals.append(max(a for a, c in hh.items() if c > 0))
        rmean = sum(rvals) / len(rvals)
        rmax = max(rvals)
        pemp = (1 + sum(1 for v in rvals if v >= amax)) / (len(rvals) + 1)
        print(f"\n{name:7s}: functions=p^3={stats['functions']}, A_max={amax}, A_max/N={amax/N:.4f}, "
              f"list@A_max={lmax}")
        print(f"        pairwise agreement bound lambda={lam}, t_uni={t_uni}, t_J={t_j}; "
              f"A_max<<t_J? {amax < t_j}")
        print(f"        random controls: trials={trials}, mean_max={rmean:.3f}, max_max={rmax}, p_emp={pemp:.3f}")
        # agreement histogram near top (nonzero counts)
        nz = {a: c for a, c in sorted(hist.items()) if a >= max(1, amax - 3) and c > 0}
        print(f"        top nonzero-agreement histogram: {nz}")
        print(f"        list sizes: L(>={amax})={list_size_at(hist, amax)}, "
              f"L(>={max(1, amax-1)})={list_size_at(hist, max(1, amax-1))}, "
              f"L(>=3)={list_size_at(hist, 3)}")
        rational_summary[name] = {
            "amax": amax, "list_max": lmax, "t_uni": t_uni, "t_j": t_j,
            "rand": rvals, "pemp": pemp, "functions": stats["functions"],
        }

    # Planted rational positive control on full toy word
    print("\nPlanted rational positive control R*(z)=a0+b0/(z-c0), c0=0 (pole), b0!=0:")
    rational_planted = {}
    for F in fixtures:
        name, p, N, rs = F["name"], F["p"], F["N"], F["rs"]
        a0, b0, c0 = 3 % p, 5 % p, 0
        invp = inv_cache[p]
        planted_valid = [((a0 + b0 * invp[r]) % p if r != c0 else 0) for r in rs]
        nonpole = sum(1 for r in rs if r != c0)
        e = 1 if name == "E17_11" else (3 if name == "T101" else 4)
        word = planted_valid[:]
        changed = 0
        for i, r in enumerate(rs):
            if r == c0:
                continue
            if changed < e:
                word[i] = (word[i] + 1) % p
                changed += 1
        hist, _ = rational_deg1_profile(p, word, invp)
        amax, lmax = max_and_list(hist)
        planted_agree = nonpole - e
        # direct count for planted function
        direct = 0
        for i, r in enumerate(rs):
            if r == c0:
                continue
            val = (a0 + b0 * invp[(r - c0) % p]) % p
            if val == word[i]:
                direct += 1
        print(f"  {name:7s} pole_residue={c0} nonpole_indices={nonpole} errors={e}: "
              f"planted_direct_agree={direct} expected={planted_agree}; exact A_max={amax}, "
              f"list@max={lmax}, planted_is_max={direct == amax}")
        rational_planted[name] = (direct, amax, lmax)

    # ------------------------------------------------------------------
    print("\n" + "=" * 78)
    print("[3] Linear recurrence words over F_p")
    print("    Prefix f(1..L); BM minimal linear complexity vs divisor lower bound.")
    print("    Exact order-d recurrence agreement on valid positions k=d+1..N;")
    print("    zero bound: each fixed recurrence agrees in <=2(d+1) positions.")
    print("=" * 78)

    bm_checks = [(([pow(3, m, 17) for m in range(30)]), 1),
                 (None, 3)]
    s3 = [2 % 17, 5 % 17, 11 % 17]
    while len(s3) < 30:
        s3.append((s3[-1] + 2 * s3[-2] + 3 * s3[-3]) % 17)
    d1, d3 = bm_linear_complexity([pow(3, m, 17) for m in range(30)], 17), bm_linear_complexity(s3, 17)
    print(f"BM positive controls over F_17: geometric order1 -> d={d1}; planted order3 -> d={d3}")
    assert d1 == 1 and d3 == 3

    bm_summary = {}
    for F in fixtures:
        name, p, N, ys = F["name"], F["p"], F["N"], F["xs"]
        Ls = {"E17_11": [10], "T101": [53, 106], "T211": [113, 226]}[name]
        print(f"\n{name}: prefix BM")
        for L in Ls:
            d_bm = bm_linear_complexity(ys[:L], p)
            bound = math.ceil((L - 2) / 3)
            bound_abel = math.ceil((L - 1) / 3)
            print(f"  L={L:3d}: BM minimal complexity d={d_bm:3d}; divisor lower bound "
                  f"ceil((L-2)/3)={bound:3d}, Abel ceil((L-1)/3)={bound_abel:3d}; "
                  f"satisfies={d_bm >= bound}")
            bm_summary[(name, L)] = (d_bm, bound, bound_abel)

    rec_tests = {"E17_11": [1, 2, 3], "T101": [1, 2], "T211": [1, 2]}
    rec_summary = {}
    for F in fixtures:
        name, p, N, ys = F["name"], F["p"], F["N"], F["xs"]
        print(f"\n{name}: exact recurrence order tests (N={N})")
        print("d  positions  max_agree  zero_bound=2(d+1)  list@max  rand_trials rand_mean rand_max p_emp | coeff_vectors")
        for d in rec_tests[name]:
            hist, stats = recurrence_profile(p, ys, d)
            amax, lmax = max_and_list(hist)
            trials = 20 if name == "E17_11" else (5 if name == "T101" and d == 2 else (2 if name == "T211" and d == 2 else 30))
            rng = random.Random(SEED + 9000 + p * 11 + d)
            rvals = []
            for _ in range(trials):
                arr = ys[:]
                rng.shuffle(arr)
                hh, _ = recurrence_profile(p, arr, d)
                rvals.append(max(a for a, c in hh.items() if c > 0))
            rmean = sum(rvals) / len(rvals)
            rmax = max(rvals)
            pemp = (1 + sum(1 for v in rvals if v >= amax)) / (len(rvals) + 1)
            bound = 2 * (d + 1)
            print(f"{d:1d}  {N-d:9d}  {amax:9d}  {bound:15d}  {lmax:8d}  {trials:11d} "
                  f"{rmean:9.3f} {rmax:8d} {pemp:5.3f} | {stats['candidates']}")
            nz = {a: c for a, c in sorted(hist.items()) if c > 0 and a >= max(1, amax - 2)}
            print(f"    top nonzero-agreement histogram {nz}; list sizes L(>={amax})={list_size_at(hist, amax)}, "
                  f"L(>={max(1,amax-1)})={list_size_at(hist, max(1,amax-1))}, L(>=3)={list_size_at(hist,3)}")
            rec_summary[(name, d)] = {
                "amax": amax, "list_max": lmax, "bound": bound, "rand": rvals, "pemp": pemp,
            }

    # ------------------------------------------------------------------
    print("\n" + "=" * 78)
    print("[4] AG code / function-space L(mO) evaluated on orbit points P_k=[k]G")
    print("    Self-evaluation code C_m={ev_{P_k}(F): F in L(mO)}, genus1, dim=m.")
    print("    Word f is exactly ev(x), x in L(2O), so F=x is trivial exact match.")
    print("=" * 78)

    ag_summary = {}
    for F in fixtures:
        name, p, n, N, xs, ys = F["name"], F["p"], F["n"], F["N"], F["xs"], F["ys"]
        h2 = ag_m2_hist(p, n)
        a2, l2 = max_and_list(h2)
        # verify tiny via brute force
        tiny_check = None
        if name == "E17_11":
            hb = Counter()
            for a0 in range(p):
                for b0 in range(p):
                    cnt = sum(1 for i in range(N) if (a0 + b0 * xs[i]) % p == xs[i])
                    hb[cnt] += 1
            tiny_check = (hb == h2)
            assert tiny_check
        print(f"\n{name}: m=2 code dim=2, size=p^2={p*p}, designed distance >= N-2={N-2}")
        print(f"  exact agreement histogram (nonzero keys): {dict(sorted((a,c) for a,c in h2.items() if c>0))}")
        print(f"  A_max={a2} (unique F=x), A_max among F!=x=2, list@2={h2[2]}; "
              f"t_uni=ceil((N+2)/2)={math.ceil((N+2)/2)}, "
              f"t_J(pairwise lambda=2)=floor(sqrt(2N))+1={math.isqrt(2*N)+1}; tiny_brute_ok={tiny_check}")
        triples, list3 = ag_m3_formula(p, n)
        h3_info = f"formula: triples_sum0={triples}, list@3={list3}"
        if name == "E17_11":
            h3 = ag_m3_hist_bruteforce_tiny(p, xs, ys)
            a3, l3 = max_and_list(h3)
            assert a3 == N and l3 == 1 and h3[3] == list3
            h3_info = f"exhaustive tiny hist={dict(sorted((a,c) for a,c in h3.items() if c>0))}"
            print(f"  m=3 dim=3, size=p^3={p**3}: {h3_info}; A_max={a3} (F=x), max among F!=x=3, list@3={h3[3]}")
        else:
            print(f"  m=3 dim=3, size=p^3={p**3}: {h3_info}; A_max={N} (unique F=x), "
                  f"max among F!=x=3 by zero bound, list@3={list3}")
        print(f"  m=3 thresholds: t_uni=ceil((N+3)/2)={math.ceil((N+3)/2)}, "
              f"t_J(pairwise lambda=3)=floor(sqrt(3N))+1={math.isqrt(3*N)+1}; "
              f"3 << t_J? {3 < math.isqrt(3*N)+1}")
        ag_summary[name] = {
            "m2_max": a2, "m2_list2": h2[2], "m3_list3": list3, "m3_triples": triples,
        }

    # Random-word control for AG m=3: shuffled word, exhaustive tiny, sampled big
    print("\nRandom-word control for L(3O) code (agreement with shuffled word):")
    rng = random.Random(SEED + 777)
    for F in fixtures:
        name, p, n, N, xs, ys = F["name"], F["p"], F["n"], F["N"], F["xs"], F["ys"]
        arr = ys[:]
        rng.shuffle(arr)
        if name == "E17_11":
            hh = Counter()
            for a0 in range(p):
                for b0 in range(p):
                    for c0 in range(p):
                        cnt = 0
                        for i in range(N):
                            if (a0 + b0 * xs[i] + c0 * ys[i]) % p == arr[i]:
                                cnt += 1
                        hh[cnt] += 1
            am = max(a for a, c in hh.items() if c > 0)
            print(f"  {name}: exhaustive p^3={p**3}, shuffled max agreement={am}, "
                  f"list@max={hh[am]}; top hist={dict(sorted((a,c) for a,c in hh.items() if c>0 and a>=am-2))}")
        else:
            trials = 20000
            best = ag_sample_random_functions(p, xs, ys, arr, 3, trials, rng)
            # also sampled max with original word for comparison (only F!=x sampled)
            best_orig = ag_sample_random_functions(p, xs, ys, xs, 3, trials, rng)
            print(f"  {name}: sampled {trials} random F in L(3O): max agreement shuffled={best}, "
                  f"max agreement original word (excludes exact x)={best_orig} (zero bound 3)")

    # Planted AG-code control: F*=a+b x+c y; recover by 3-point interpolation
    print("\nPlanted AG-code positive control F*(P)=a+b x(P)+c y(P) in L(3O):")
    ag_planted = {}
    for F in fixtures:
        name, p, n, N, xs, ys = F["name"], F["p"], F["n"], F["N"], F["xs"], F["ys"]
        coeffs = (2 % p, 3 % p, 5 % p)
        word = [(coeffs[0] + coeffs[1] * xs[i] + coeffs[2] * ys[i]) % p for i in range(N)]
        # find first 3 indices with invertible evaluation matrix
        chosen = None
        for i in range(N):
            for j in range(i + 1, N):
                for k in range(j + 1, N):
                    M = [[1, xs[t], ys[t]] for t in (i, j, k)]
                    # determinant 3x3 mod p
                    det = (M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
                           - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
                           + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0])) % p
                    if det % p != 0:
                        chosen = (i, j, k, M, det)
                        break
                if chosen:
                    break
            if chosen:
                break
        i, j, k, M, det = chosen
        # solve M * theta = [word[i],word[j],word[k]] by Cramer's rule
        rhs = [word[i], word[j], word[k]]
        def det3(A):
            return (A[0][0] * (A[1][1] * A[2][2] - A[1][2] * A[2][1])
                    - A[0][1] * (A[1][0] * A[2][2] - A[1][2] * A[2][0])
                    + A[0][2] * (A[1][0] * A[2][1] - A[1][1] * A[2][0])) % p
        theta = []
        for col in range(3):
            Mc = [row[:] for row in M]
            for r in range(3):
                Mc[r][col] = rhs[r]
            theta.append(det3(Mc) * pow(det % p, -1, p) % p)
        theta = tuple(theta)
        agree = sum(1 for t in range(N)
                    if (theta[0] + theta[1] * xs[t] + theta[2] * ys[t]) % p == word[t])
        print(f"  {name}: planted coeffs={coeffs}, 3-point indices={(i+1,j+1,k+1)}, "
              f"det={det % p}, recovered coeffs={theta}, recovered={theta == coeffs}, "
              f"agreement={agree}/{N}")
        ag_planted[name] = (theta == coeffs, agree, N)

    # ------------------------------------------------------------------
    print("\n" + "=" * 78)
    print("[5] Berlekamp-Welch / Guruswami-Sudan diagnostic (tiny n/degree only)")
    print("    Costs report matrix dimensions and counted elimination ops.")
    print("=" * 78)

    # Tiny fixture E17_11: distinct residues 1..10
    F0 = fixtures[0]
    p = 17
    xs10 = [F0["xs"][i] for i in range(10)]
    rs10 = [k % p for k in range(1, 11)]
    Pstar = [5, 3, 2]  # 5+3z+2z^2
    clean = [poly_eval(Pstar, r, p) for r in rs10]
    print("\nTiny E17_11 RS diagnostic: N=10, p=17, k=2 (deg<=2), P*(z)=5+3z+2z^2")
    for e in (2, 3, 4):
        word = clean[:]
        for i in range(e):
            word[i] = (word[i] + i + 1) % p
        P, stats = bw_decode(rs10, word, p, 2, e)
        rec = (P == Pstar)
        print(f"  BW e={e} (agreement>={10-e}): status={stats['status']} rows={stats['rows']} "
              f"cols_with_rhs={stats['cols']} unknowns={stats['unknowns']} pivots={stats['pivots']} "
              f"elim_ops={stats['elim_ops']} recovered_P*={rec} P={P}")
    # GS with m=2,l=5 on e=4 word (agreement 6)
    word_e4 = clean[:]
    for i in range(4):
        word_e4[i] = (word_e4[i] + i + 1) % p
    lst, stats = gs_list_decode(rs10, word_e4, p, k=2, t=6, m=2, l=5)
    rec_gs = [list(c) for c in lst if list(c) == Pstar]
    print(f"  GS t=6 m=2 l=5 on e=4 word: status={stats.get('status')} D_X={stats.get('D_X')} "
          f"monomials={stats.get('monomials')} constraints={stats.get('constraints')} "
          f"nullity={stats.get('nullity')} pivots={stats.get('pivots')} elim_ops={stats.get('elim_ops')} "
          f"root_candidates_checked={stats.get('root_candidates_checked')} "
          f"bivariate_roots={stats.get('bivariate_root_polys')} list_size={stats.get('list_size')} "
          f"contains_P*={bool(rec_gs)} recovered_P*={rec_gs}")
    # GS negative/control on actual tiny orbit word with t=6
    lst_act, stats_act = gs_list_decode(rs10, F0["xs"], p, k=2, t=6, m=2, l=5)
    exact_h6 = poly_summary[("E17_11", 3)]["hist"][6]
    print(f"  GS t=6 m=2 l=5 on ACTUAL E17_11 word: status={stats_act.get('status')} "
          f"monomials={stats_act.get('monomials')} constraints={stats_act.get('constraints')} "
          f"nullity={stats_act.get('nullity')} list_size={stats_act.get('list_size')} list={lst_act} "
          f"matches_exact_poly_hist_count_at_6={stats_act.get('list_size') == exact_h6} (exact={exact_h6})")
    lst_gs_actual_all = None
    # also run with t=5? check whether guarantee absent and list grows (diagnostic)
    lst5, stats5 = gs_list_decode(rs10, F0["xs"], p, k=2, t=5, m=2, l=5)
    print(f"  GS t=5 m=2 l=5 on ACTUAL E17_11 word (below guaranteed radius): "
          f"status={stats5.get('status')} D_X={stats5.get('D_X')} monomials={stats5.get('monomials')} "
          f"constraints={stats5.get('constraints')} nullity={stats5.get('nullity')} "
          f"list_size={stats5.get('list_size')}")

    # Toy-length BW positive controls on T101/T211 distinct-residue evaluation sets
    print("\nToy-length BW positive/negative controls (distinct residues, k=2, e=10):")
    bw_summary = {}
    for F in fixtures[1:]:
        name, p, N = F["name"], F["p"], F["N"]
        if name == "T101":
            idxs = list(range(0, 100))  # k=1..100, residues distinct
            coeffs = (7, 4, 3)
        else:
            idxs = list(range(0, 211))  # k=1..211, residues 1..210,0 distinct
            coeffs = (9, 2, 5)
        xs_eval = [F["rs"][i] for i in idxs]
        assert len(set(xs_eval)) == len(xs_eval)
        clean = [(coeffs[0] + coeffs[1] * x + coeffs[2] * x * x) % p for x in xs_eval]
        e = 10
        word = clean[:]
        for i in range(e):
            word[i] = (word[i] + i + 1) % p
        P, stats = bw_decode(xs_eval, word, p, 2, e)
        rec = (P == list(coeffs))
        print(f"  {name} planted: N={len(xs_eval)} k=2 e=10 rows={stats['rows']} "
              f"cols_with_rhs={stats['cols']} unknowns={stats['unknowns']} pivots={stats['pivots']} "
              f"elim_ops={stats['elim_ops']} status={stats['status']} recovered={rec} P={P}")
        # negative control: actual orbit word in same evaluation set
        word_act = [F["xs"][i] for i in idxs]
        Pact, stats_act = bw_decode(xs_eval, word_act, p, 2, e)
        print(f"  {name} actual: N={len(xs_eval)} k=2 e=10 status={stats_act['status']} "
              f"elim_ops={stats_act['elim_ops']} decoded_P={Pact} "
              f"P_is_planted={Pact == list(coeffs)}")
        bw_summary[name] = (rec, stats, stats_act)

    # ------------------------------------------------------------------
    print("\n" + "=" * 78)
    print("[6] Summary / stopping-rule diagnostics")
    print("=" * 78)
    print("Model comparison (actual max agreement vs list-decoding guarantee thresholds):")
    for F in fixtures:
        name, N = F["name"], F["N"]
        print(f"\n{name} (N={N}):")
        for D in sorted(d for (nm, d) in poly_summary if nm == name):
            s = poly_summary[(name, D)]
            print(f"  poly deg<{D} (dim {D}): A_max={s['amax']}/{N} ({s['amax']/N:.4f}), "
                  f"list@max={s['list_max']}, t_uni={s['t_uni']}, t_J={s['t_j']}, "
                  f"t_GS_low={s['t_gs_low']}, random max over trials={max(s['rand'])}")
        r = rational_summary[name]
        print(f"  rational deg<=1 (p^3 models): A_max={r['amax']}/{N} ({r['amax']/N:.4f}), "
              f"list@max={r['list_max']}, t_uni={r['t_uni']}, t_J={r['t_j']}, "
              f"random max={max(r['rand'])}")
        for d in sorted(d for (nm, dd) in rec_summary if nm == name for d in [dd]):
            s = rec_summary[(name, d)]
            print(f"  recurrence order {d}: A_max={s['amax']} (zero bound {s['bound']}), "
                  f"list@max={s['list_max']}, random max={max(s['rand'])}")
        a = ag_summary[name]
        print(f"  AG self-eval L(2O): exact word x at agreement {N} (dim2, trivial); "
              f"max F!=x =2, list@2={a['m2_list2']}")
        print(f"  AG self-eval L(3O): exact x at {N} (trivial); max F!=x=3, "
              f"list@3={a['m3_list3']} (huge low-agreement list)")
        print(f"  AG planted positive control recovered={ag_planted[name][0]} "
              f"agreement={ag_planted[name][1]}/{ag_planted[name][2]}")
    print("\nPlanted polynomial controls (full word):")
    for F in fixtures:
        nm = F["name"]
        print(f"  {nm}: A_max/list@max/target/recovered={planted_poly_summary[nm]}")
    print("\nPlanted rational-1 controls:")
    for F in fixtures:
        nm = F["name"]
        print(f"  {nm}: planted_direct/A_max/list@max={rational_planted[nm]}")

    t_total = time.time() - t_start
    print(f"\nTotal internal runtime: {t_total:.3f} s")
    print("DETERMINISTIC_STUDY_DONE")


if __name__ == "__main__":
    main()
