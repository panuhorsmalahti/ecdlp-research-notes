#!/usr/bin/env python3
"""
Exact falsifiable toy study of implicit algebraic list recovery in F_n.

Public inputs: prime-order elliptic curve E/F_p, generator G of prime order n
(n != p), points P.  Canonical integer coordinate lifts in [0,p-1] are reduced
into F_n.  We fit homogeneous linear systems for

    F(Z,X,Y) = sum_{j=0}^d A_j(X,Y) Z^j,   A_j = sum_l c_{j,l} phi_l(P),

from the evaluation matrix A_{i,(j,l)} = i^j phi_l([i]G) mod n.

Two paths are kept strictly separate:
  * full-label diagnostic: all n scalars i are used (diagnosis only, NOT public
    discovery); this locates the interpolation threshold D ~ n.
  * restricted public fit: only S public samples (i,[i]G) are used to find a
    kernel relation; it is then validated on independent held-out targets.
    No full-orbit scan is used to build or select that relation.

The restricted-kernel diagnostic checks both the canonical RREF nullspace basis
vectors (validrel) and the full held-out-hit subspace: contains-k on a held-out
target is a linear condition in the kernel-basis coordinates, so solving
H alpha=0 gives every linear combination that hits all held-out targets.
This separates sample-capacity saturation (D_tr >= n-1) from public discovery.

Exact arithmetic is over F_n (n prime), using int64 numpy Gaussian elimination.
The toy root extractor evaluates the degree <= d polynomial at every z in F_n
(exact, O(n d), small-n only); production root extraction is separate O(poly(d,b)).
Deterministic.  Run: python implicit_list_recovery_toy.py
"""

import math
import random
import time
import bisect
import numpy as np

MODSEED = 20261216
A_GEN = 2  # alternate generator G' = [A_GEN]G, coprime to every odd n here


# ----------------------------------------------------------------------------
# Elliptic curve arithmetic (affine, exact mod p)
# ----------------------------------------------------------------------------
def is_prime(m):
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


def point_add(P, Q, p, a):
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
        lam = ((y2 - y1) * pow((x2 - x1) % p, -1, p)) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def scalar_mul(k, P, p, a):
    R = None
    Q = P
    while k:
        if k & 1:
            R = point_add(R, Q, p, a)
        Q = point_add(Q, Q, p, a)
        k >>= 1
    return R


def curve_y2_rhs(x, a, b, p):
    return (x * x * x + a * x + b) % p


def make_fixture(name, p, a, b, n, G):
    assert is_prime(p) and is_prime(n), (name, p, n)
    assert n != p
    gx, gy = G
    assert (gy * gy - curve_y2_rhs(gx, a, b, p)) % p == 0
    # count affine points (small p only)
    pts = [None]
    for x in range(p):
        rhs = curve_y2_rhs(x, a, b, p)
        if rhs == 0:
            pts.append((x, 0))
        else:
            if pow(rhs, (p - 1) // 2, p) == 1:
                # brute square root in tiny p
                for y in range(1, p):
                    if y * y % p == rhs:
                        pts.append((x, y))
                        if y != p - y:
                            pts.append((x, p - y))
                        break
    assert len(pts) == n, (name, len(pts), n)
    orbit = []
    P = None
    for k in range(n):
        orbit.append(P)
        P = point_add(P, G, p, a)
    assert P is None and len(set(orbit)) == n
    # prime order of G checked by n*G = O and distinct orbit
    return dict(name=name, p=p, a=a, b=b, n=n, G=G, orbit=orbit)


def build_fixtures():
    specs = [
        ("E11_13", 11, 1, 6, 13, (2, 4)),
        ("E17_11", 17, 2, 6, 11, (1, 3)),
        ("E23_31", 23, 5, 1, 31, (0, 1)),
        ("T101", 101, 59, 6, 107, (78, 4)),
        ("T211", 211, 166, 158, 227, (155, 121)),
    ]
    return [make_fixture(*sp) for sp in specs]


# ----------------------------------------------------------------------------
# Feature dictionaries (46 features total, nested prefixes M=6,14,24,46)
# ----------------------------------------------------------------------------
FEATURE_GROUPS = [
    ("F1 low-degree coordinate monomials mod n (deg<=2)", 6),
    ("F2 mixed p->n quotient/remainder features", 8),
    ("F3 coordinate limbs (base 2^ceil(bitlen(p)/2)) and pairwise limb products", 10),
    ("F4 degree<=2 monomials in coords of P,2P,P+G involving aux point(s)", 22),
]
PREFIX_MS = [6, 14, 24, 46]
PREFIX_NAMES = ["F1", "F1+F2", "F1+F2+F3", "F1+F2+F3+F4"]
MMAX = 46


def features_for_point(P, G, p, a, b, n):
    """Return the 46 public feature values in F_n for point P.

    Convention for O: 2P/P+G are reduced to (0,0) if absent; P=O has all
    features equal to 0 (including the constant feature), so the i=0 row of
    the evaluation matrix is zero and imposes no condition.
    """
    if P is None:
        return [0] * MMAX
    x, y = P
    xb = x % n
    yb = y % n
    # F1: 6
    F1 = [1 % n, xb, yb, xb * xb % n, xb * yb % n, yb * yb % n]
    # F2: mixed p->n quotient/remainder features:
    #   u = q_u*n + r_u (r_u=ubar already in F1)
    #   p*u = c_u*n + s_u; use q_u, c_u, s_u, q_u*c_u for u=x,y
    qx, qy = x // n, y // n
    cx, sx = (p * x) // n, (p * x) % n
    cy, sy = (p * y) // n, (p * y) % n
    F2 = [
        qx % n, qy % n,
        cx % n, sx % n,
        cy % n, sy % n,
        (qx * cx) % n,
        (qy * cy) % n,
    ]
    # F3: two base-B limbs per coordinate and all pairwise limb products
    h = (p.bit_length() + 1) // 2
    B = 1 << h
    xl, xh = (x % B) % n, ((x // B) % n)
    yl, yh = (y % B) % n, ((y // B) % n)
    limbs = [xl, xh, yl, yh]
    F3 = limbs[:] + [limbs[i] * limbs[j] % n for i in range(4) for j in range(i + 1, 4)]
    # F4: bounded-degree functions of coordinates of P, 2P, P+G
    P2 = point_add(P, P, p, a)
    PG = point_add(P, G, p, a)

    def red(R):
        if R is None:
            return (0, 0)
        return (R[0] % n, R[1] % n)

    x2, y2 = red(P2)
    xg, yg = red(PG)
    vars6 = [xb, yb, x2, y2, xg, yg]
    F4 = [vars6[idx] % n for idx in (2, 3, 4, 5)]  # 4 linear aux terms
    for i in range(6):
        for j in range(i, 6):
            if (i, j) in ((0, 0), (0, 1), (1, 1)):
                continue  # constant/P-only monomials already in F1
            F4.append(vars6[i] * vars6[j] % n)
    out = F1 + F2 + F3 + F4
    assert len(out) == MMAX
    return out


def build_feature_table(fx):
    n = fx["n"]
    p, a, b = fx["p"], fx["a"], fx["b"]
    G = fx["G"]
    Phi = np.zeros((n, MMAX), dtype=np.int64)
    for i in range(1, n):
        Phi[i] = features_for_point(fx["orbit"][i], G, p, a, b, n)
    return Phi


def build_alt_generator(fx, a_gen=A_GEN):
    n = fx["n"]
    a, p = fx["a"], fx["p"]
    Galt = scalar_mul(a_gen % n, fx["G"], p, a)
    assert Galt is not None
    orbit_alt = [None] * n
    for i in range(n):
        orbit_alt[i] = fx["orbit"][(a_gen * i) % n]
    assert orbit_alt[1] == Galt
    # verify order n and distinctness
    assert len(set(orbit_alt)) == n
    fx2 = dict(fx)
    fx2["G"] = Galt
    fx2["orbit"] = orbit_alt
    return fx2


# ----------------------------------------------------------------------------
# Exact linear algebra over F_n
# ----------------------------------------------------------------------------
RREF_CALLS = 0
RREF_SIZES = []


def rref_mod(mat, mod):
    global RREF_CALLS
    A = np.array(mat, dtype=np.int64) % mod
    m, n = A.shape
    RREF_CALLS += 1
    RREF_SIZES.append((m, n))
    pivots = []
    r = 0
    for c in range(n):
        if r >= m:
            break
        nz = np.nonzero(A[r:, c])[0]
        if len(nz) == 0:
            continue
        i = r + int(nz[0])
        if i != r:
            A[[r, i]] = A[[i, r]]
        pv = int(A[r, c])
        if pv != 1:
            A[r] = (A[r] * pow(pv, -1, mod)) % mod
        col = A[:, c].copy()
        rows = np.nonzero(col)[0]
        rows = rows[rows != r]
        if len(rows):
            A[rows] = (A[rows] - col[rows, None] * A[r][None, :]) % mod
        pivots.append(c)
        r += 1
    return A, pivots


def nullspace_basis(R, pivots, ncols, mod):
    pset = set(pivots)
    free = [c for c in range(ncols) if c not in pset]
    K = len(free)
    basis = np.zeros((K, ncols), dtype=np.int64)
    for idx, f in enumerate(free):
        basis[idx, f] = 1 % mod
        for row, p in enumerate(pivots):
            basis[idx, p] = (-int(R[row, f])) % mod
    return basis


def label_powers(labels, d, mod):
    labels = np.asarray(labels, dtype=np.int64)
    L = np.zeros((len(labels), d + 1), dtype=np.int64)
    for j in range(d + 1):
        # pow(0,0,mod) = 1 in Python, matching 0^0=1 convention
        L[:, j] = [pow(int(x), j, mod) for x in labels]
    return L


def build_matrix(Phi, labels, d, mod, cols=None):
    """Rows points, block columns j=0..d each with feature columns `cols`."""
    if cols is None:
        Phi_sub = Phi
    else:
        Phi_sub = Phi[:, cols]
    n, m = Phi_sub.shape
    A = np.zeros((n, (d + 1) * m), dtype=np.int64)
    P = label_powers(labels, d, mod)
    for j in range(d + 1):
        A[:, j * m:(j + 1) * m] = (P[:, j, None] * Phi_sub) % mod
    return A


def build_matrix_feature_major(Phi, labels, d, mod):
    """Columns ordered (feature l, power j); prefix (d+1)*M = first M features."""
    n, M = Phi.shape
    A = np.zeros((n, (d + 1) * M), dtype=np.int64)
    P = label_powers(labels, d, mod)
    for l in range(M):
        for j in range(d + 1):
            A[:, l * (d + 1) + j] = (P[:, j] * Phi[:, l]) % mod
    return A


# ----------------------------------------------------------------------------
# Specialization statistics
# ----------------------------------------------------------------------------
_ZPOW_CACHE = {}


def zpow_table(mod, d):
    key = (mod, d)
    if key not in _ZPOW_CACHE:
        Z = np.zeros((mod, d + 1), dtype=np.int64)
        for z in range(mod):
            for j in range(d + 1):
                Z[z, j] = pow(z, j, mod)
        _ZPOW_CACHE[key] = Z
    return _ZPOW_CACHE[key]


def evaluate_stats(Phi_eff, coeff_basis, target_pairs, d, mod):
    """Evaluate all kernel-basis relations at targets (point_row, true_scalar).

    Phi_eff: n x M_feat effective feature table.
    coeff_basis: K x ((d+1)*M_feat), ordering j*M_feat + l.
    Returns aggregate degree/root-list/contains-k statistics, degenerate pairs
    excluded from root statistics, and per-relation hit counts.
    """
    K = coeff_basis.shape[0]
    Mfeat = Phi_eff.shape[1]
    res = {
        "n_rel": K,
        "n_pairs": K * len(target_pairs),
        "nondeg_pairs": 0,
        "degen_pairs": K * len(target_pairs),
        "deg_hist": {},
        "root_min": None,
        "root_mean": None,
        "root_max": None,
        "hit_pairs": 0,
        "hit_rate": None,
        "max_rel_hit_rate": None,
        "n_valid_rels": 0,
        "rel_nondeg": np.zeros(K, dtype=np.int64),
        "rel_hits": np.zeros(K, dtype=np.int64),
    }
    if K == 0:
        return res
    B = (coeff_basis % mod).reshape(K, d + 1, Mfeat)
    Bmat = B.reshape(K * (d + 1), Mfeat)
    Z = zpow_table(mod, d)
    degs_arr = np.arange(d + 1, dtype=np.int64)
    deg_hist = {}
    root_min = None
    root_sum = 0
    root_max = None
    nondeg_total = 0
    hit_total = 0
    rel_nondeg = np.zeros(K, dtype=np.int64)
    rel_hits = np.zeros(K, dtype=np.int64)
    pairs_count = 0
    for row_idx, scalar in target_pairs:
        pairs_count += 1
        phi = Phi_eff[row_idx] % mod
        A = (Bmat @ phi) % mod
        A = A.reshape(K, d + 1)
        nz_rel = np.any(A != 0, axis=1)
        idxs = np.nonzero(nz_rel)[0]
        if len(idxs) == 0:
            continue
        An = A[idxs]
        nz = An != 0
        deg = np.where(nz, degs_arr[None, :], -1).max(axis=1)
        for dv in deg.tolist():
            deg_hist[dv] = deg_hist.get(dv, 0) + 1
        vals = (Z @ An.T) % mod  # mod x len(idxs)
        roots = (vals == 0).sum(axis=0)
        contains = vals[int(scalar)] == 0
        nondeg_total += len(idxs)
        hit_total += int(contains.sum())
        rel_nondeg[idxs] += 1
        rel_hits[idxs] += contains.astype(np.int64)
        rmin = int(roots.min())
        rmax = int(roots.max())
        root_min = rmin if root_min is None else min(root_min, rmin)
        root_max = rmax if root_max is None else max(root_max, rmax)
        root_sum += int(roots.sum())
    res["nondeg_pairs"] = int(nondeg_total)
    res["degen_pairs"] = int(res["n_pairs"] - nondeg_total)
    res["deg_hist"] = dict(sorted(deg_hist.items()))
    if nondeg_total:
        res["root_min"] = root_min
        res["root_mean"] = root_sum / nondeg_total
        res["root_max"] = root_max
        res["hit_pairs"] = int(hit_total)
        res["hit_rate"] = hit_total / nondeg_total
    res["rel_nondeg"] = rel_nondeg
    res["rel_hits"] = rel_hits
    rates = []
    for rn, rh in zip(rel_nondeg.tolist(), rel_hits.tolist()):
        if rn > 0:
            rates.append(rh / rn)
    res["max_rel_hit_rate"] = max(rates) if rates else None
    res["n_valid_rels"] = int(sum(1 for rn, rh in zip(rel_nondeg.tolist(), rel_hits.tolist()) if rn > 0 and rn == rh))
    return res


# ----------------------------------------------------------------------------
# Full-label diagnostic and restricted public fit
# ----------------------------------------------------------------------------
def full_diagnostic(Phi, n, d, M, labels, target_pairs, mod):
    Phi_sub = Phi[:, :M]
    _, piv_phi = rref_mod(Phi_sub, mod)
    M_eff = len(piv_phi)
    A = build_matrix(Phi_sub, labels, d, mod, cols=piv_phi)
    R, pivA = rref_mod(A, mod)
    D_eff = (d + 1) * M_eff
    rank = len(pivA)
    K = D_eff - rank
    coeff = nullspace_basis(R, pivA, D_eff, mod)
    Phi_eff = Phi_sub[:, piv_phi]
    stats = evaluate_stats(Phi_eff, coeff, target_pairs, d, mod)
    return {
        "M": M,
        "D": (d + 1) * M,
        "M_eff": M_eff,
        "feature_null": M - M_eff,
        "D_eff": D_eff,
        "rank": rank,
        "K": K,
        "coeff": coeff,
        "piv_phi": list(piv_phi),
        "stats": stats,
    }


def sample_indices(n, S):
    rng = random.Random(100003 * n + 17 * S + MODSEED)
    return sorted(rng.sample(range(1, n), S))


def restricted_fit(Phi, labels, train_idx, held_idx, d, M, mod):
    Phi_p = Phi[:, :M]
    Phi_tr = Phi_p[train_idx, :]
    _, piv_phi = rref_mod(Phi_tr, mod)
    M_tr = len(piv_phi)
    A_tr = build_matrix(Phi_tr, labels[train_idx], d, mod, cols=piv_phi)
    R, pivA = rref_mod(A_tr, mod)
    D_tr = (d + 1) * M_tr
    rank = len(pivA)
    K = D_tr - rank
    coeff = nullspace_basis(R, pivA, D_tr, mod)
    Phi_eff_all = Phi_p[:, piv_phi]
    held_pairs = [(int(k), int(k)) for k in held_idx]
    stats = evaluate_stats(Phi_eff_all, coeff, held_pairs, d, mod)
    return {
        "M": M,
        "D": (d + 1) * M,
        "S": len(train_idx),
        "n_held": len(held_idx),
        "M_tr": M_tr,
        "feature_null_train": M - M_tr,
        "D_tr": D_tr,
        "rank": rank,
        "K": K,
        "coeff": coeff,
        "piv_phi": list(piv_phi),
        "A_train": A_tr,
        "R": R,
        "stats": stats,
    }


def analyze_hit_subspace(Phi, labels, d, r, held_idx, mod):
    """Exact subspace of restricted-kernel combinations hitting all held targets.

    Let C be the canonical RREF nullspace basis (K_rest x D_tr).  For a held
    target k, F_c(k, Q_k) is linear in the combination coordinates alpha with
    c = alpha^T C.  Thus H[t, b] = F_{C_b}(k_t, Q_{k_t}), and combinations
    hitting every held target are exactly alpha in null(H).  Consequently
        hitdim = K_rest - rank(H) = D_tr - rank(A_all on training pivots).
    """
    K = r["K"]
    D_tr = r["D_tr"]
    if K == 0:
        return {
            "rankH": 0,
            "rank_all": r["rank"],
            "hitdim": 0,
            "alpha": np.zeros((0, 0), dtype=np.int64),
            "c_hit": np.zeros((0, D_tr), dtype=np.int64),
            "stats": None,
        }
    piv = r["piv_phi"]
    Phi_piv = Phi[:, piv]
    held_arr = np.asarray(held_idx, dtype=np.int64)
    A_held = build_matrix(Phi_piv[held_arr], labels[held_arr], d, mod)
    C = r["coeff"]
    H = (A_held @ C.T) % mod
    Rh, pivH = rref_mod(H, mod)
    rankH = len(pivH)
    alpha = nullspace_basis(Rh, pivH, K, mod)
    hitdim = int(alpha.shape[0])
    if hitdim:
        c_hit = (alpha @ C) % mod
        held_pairs = [(int(k), int(k)) for k in held_idx]
        stats = evaluate_stats(Phi_piv, c_hit, held_pairs, d, mod)
    else:
        c_hit = np.zeros((0, D_tr), dtype=np.int64)
        stats = None
    return {
        "rankH": rankH,
        "rank_all": r["rank"] + rankH,
        "hitdim": hitdim,
        "alpha": alpha,
        "c_hit": c_hit,
        "stats": stats,
    }


def full_sweep(Phi, n, d, mod):
    """Exact K_info(M) for every M=1..MMAX via one feature-major RREF."""
    labels = np.arange(n)
    Phi_use = Phi[:, :MMAX]
    _, piv_phi = rref_mod(Phi_use, mod)
    A = build_matrix_feature_major(Phi_use, labels, d, mod)
    _, piv_A = rref_mod(A, mod)
    rows = []
    first = None
    for M in range(1, MMAX + 1):
        M_eff = bisect.bisect_left(piv_phi, M)
        rankA = bisect.bisect_left(piv_A, (d + 1) * M)
        K = (d + 1) * M_eff - rankA
        rows.append((M, (d + 1) * M, M_eff, rankA, K))
        if first is None and K > 0:
            first = (M, (d + 1) * M, M_eff, rankA, K)
    return rows, first


# ----------------------------------------------------------------------------
# Formatting helpers
# ----------------------------------------------------------------------------
def fmt_stats(s):
    if s["n_rel"] == 0:
        return "K=0 (no relation)"
    degs = ",".join("%d:%d" % (k, v) for k, v in s["deg_hist"].items())
    if s["nondeg_pairs"] == 0:
        return "rel=%d pairs=%d nondeg=0 degen=%d" % (s["n_rel"], s["n_pairs"], s["degen_pairs"])
    return (
        "rel=%d nondeg=%d/%d degen=%d deg{%s} roots[min=%.0f mean=%.3f max=%d] "
        "hit=%d/%d rate=%.4f maxrel=%.3f validrel=%d"
        % (
            s["n_rel"],
            s["nondeg_pairs"],
            s["n_pairs"],
            s["degen_pairs"],
            degs,
            s["root_min"],
            s["root_mean"],
            s["root_max"],
            s["hit_pairs"],
            s["nondeg_pairs"],
            s["hit_rate"],
            s["max_rel_hit_rate"] if s["max_rel_hit_rate"] is not None else -1.0,
            s["n_valid_rels"],
        )
    )


def probe_targets(n):
    if n <= 31:
        return list(range(1, n))
    cand = [1, 2, 3, 5, 7, 11, 17, 23, 29, 37, 53, 79, n - 1]
    return sorted(set(k for k in cand if 1 <= k < n))


def prefix_label(M):
    for name, cnt in zip(PREFIX_NAMES, PREFIX_MS):
        if M == cnt:
            return name
    return "prefix%d" % M


def in_span(vec, basis, mod):
    """Is vec in row span of basis over F_mod?"""
    if basis.shape[0] == 0:
        return not np.any(vec % mod)
    _, p1 = rref_mod(basis, mod)
    st = np.vstack([basis, vec[None, :]])
    _, p2 = rref_mod(st, mod)
    return len(p1) == len(p2)


def make_random_features(n, seed, mod):
    rng = random.Random(seed)
    Phi = np.zeros((n, MMAX), dtype=np.int64)
    for i in range(1, n):
        for l in range(MMAX):
            Phi[i, l] = rng.randrange(mod)
    return Phi


# ----------------------------------------------------------------------------
# Main study
# ----------------------------------------------------------------------------
def main():
    t0 = time.perf_counter()
    out = []
    P = out.append

    P("IMPLICIT ALGEBRAIC LIST RECOVERY IN CHARACTERISTIC n -- EXACT TOY OUTPUT")
    P("deterministic command: python implicit_list_recovery_toy.py")
    P("capture command used: python implicit_list_recovery_toy.py > implicit_list_recovery_output.txt")
    P("python: %s | numpy: %s" % (".".join(map(str, __import__("sys").version_info[:3])), np.__version__))
    P("seed=%d; curve arithmetic affine mod p; scalar/coefficient arithmetic F_n; n prime" % MODSEED)
    P("")

    fixtures = build_fixtures()
    P("FIXTURES (all prime-order; G on curve; [n]G=O; distinct orbit)")
    P("name     p    a    b    n    b_bits  G          #E   n^(1/9)  n^(1/9) approx")
    for fx in fixtures:
        n = fx["n"]
        P("%-8s %4d %4d %4d %4d %5d   %-10s %4d  %8.5f  %.3f" % (
            fx["name"], fx["p"], fx["a"], fx["b"], n, n.bit_length(),
            str(fx["G"]), n, n ** (1.0 / 9.0), n ** (1.0 / 9.0)))
    P("")

    P("FEATURE DICTIONARIES (nested cumulative prefixes; all values reduced mod n)")
    P("F1 (6):  1, xbar, ybar, xbar^2, xbar*ybar, ybar^2 where xbar=x mod n, ybar=y mod n")
    P("F2 (8):  for u in {x,y}: q_u=floor(u/n), c_u=floor(p*u/n), s_u=(p*u) mod n, and")
    P("         q_x*c_x, q_y*c_y  (the remainders r_u=u mod n are xbar,ybar already in F1)")
    P("         F2 effective rank: on p<n fixtures (E11_13,E23_31,T101,T211) every coordinate")
    P("         lift u<n, so q_u=0, q_u*c_u=0 and s_u=(p*u) mod n = p*(u mod n) mod n is an")
    P("         F1-linear combination of xbar,ybar; only c_x,c_y add new rank (2 effective")
    P("         features, not 8; the other 6 are counted in feat_null).  On T101/T211 the full")
    P("         46-feature rank is 37 (6 F2 nulls + 3 F3 nulls = 9 feat_null).  On E17_11")
    P("         (p=17>n=11) q_u is nonzero and F2 adds 4 effective features (M_eff=10 at M=14).")
    P("F3 (10): base B=2^ceil(bitlen(p)/2) limbs xl,xh,yl,yh and all 6 pairwise limb products")
    P("F4 (22): 6 coords (xbar_P,ybar_P,xbar_2P,ybar_2P,xbar_P+G,ybar_P+G); 4 linear aux terms")
    P("         + all 18 quadratic monomials involving at least one aux coord (not P-only/constant)")
    P("Conventions: integer coordinate lifts are in [0,p-1]; O has no affine coords; aux 2P or")
    P("P+G equal to O use (0,0); row i=0 (P=O) has phi(O)=0 vector so its row is zero.")
    P("Features used on restricted training samples are only those of the S sampled points;")
    P("no full-orbit scan enters the restricted fit or validation.")
    P("")

    # precompute feature tables / orbits
    for fx in fixtures:
        fx["Phi"] = build_feature_table(fx)
        fx["probe"] = probe_targets(fx["n"])
        fx["full_label_rows"] = {}  # (d, M) -> full diagnostic result
        fx["full_first"] = {}
        fx["sweep"] = {}

    P("=" * 118)
    P("PART A. FULL-LABEL DIAGNOSTIC (all n scalars; diagnostic only, NOT public discovery)")
    P("=" * 118)
    P("")

    # We need prefix full diagnostics for all combos and first-M sweep.
    # Store per fixture,d.
    for fx in fixtures:
        n = fx["n"]
        Phi = fx["Phi"]
        probe = fx["probe"]
        probe_pairs = [(k, k) for k in probe]
        P("-" * 118)
        P("FIXTURE %s: p=%d a=%d b=%d n=%d G=%s  probe_targets=%s" % (
            fx["name"], fx["p"], fx["a"], fx["b"], n, fx["G"], probe))
        P("  n^(1/9)=%.6f ; affordable dense budget D<=n^(1/9) means D<=%.3f (integer D<=%d)" % (
            n ** (1.0 / 9.0), n ** (1.0 / 9.0), int(n ** (1.0 / 9.0))))
        labels = np.arange(n)
        for d in (2, 3, 4, 8):
            sweep_rows, first = full_sweep(Phi, n, d, n)
            fx["sweep"][d] = (sweep_rows, first)
            if first is None:
                P("  d=%d SWEEP M=1..46: no nonzero informative kernel (K_info=0 for all M<=46)" % d)
            else:
                P("  d=%d SWEEP M=1..46: first M with K_info>0 is M=%d (D=%d; M_eff=%d; rankA=%d; K_info=%d)" % (
                    d, first[0], first[1], first[2], first[3], first[4]))
            # Full diagnostics at 4 prefixes
            for M, pname in zip(PREFIX_MS, PREFIX_NAMES):
                r = full_diagnostic(Phi, n, d, M, labels, probe_pairs, n)
                fx["full_label_rows"][(d, M)] = r
                P("  d=%d %-10s M=%2d D=%3d | M_eff=%2d feat_null=%2d rank=%3d K_info=%3d | %s" % (
                    d, pname, M, r["D"], r["M_eff"], r["feature_null"], r["rank"], r["K"],
                    fmt_stats(r["stats"])))
            # Full diagnostics at first M (if it was not already one of the prefixes)
            if first is not None and first[0] not in PREFIX_MS:
                Mf = first[0]
                r = full_diagnostic(Phi, n, d, Mf, labels, probe_pairs, n)
                fx["full_label_rows"][(d, Mf)] = r
                P("  d=%d FIRST-M      M=%2d D=%3d | M_eff=%2d feat_null=%2d rank=%3d K_info=%3d | %s" % (
                    d, Mf, r["D"], r["M_eff"], r["feature_null"], r["rank"], r["K"],
                    fmt_stats(r["stats"])))
        P("")

    # threshold summary per fixture,d
    P("=" * 118)
    P("PART B. SMALLEST FEATURE DIMENSION M FOR A NONTRIVIAL FULL-LABEL RELATION vs INTERPOLATION")
    P("=" * 118)
    P("name     d  M_first D_first D_eff   M_eff rankA K_info  D_eff/(n-1)  D_first/n  budget_D<=n^(1/9)?")
    for fx in fixtures:
        n = fx["n"]
        for d in (2, 3, 4, 8):
            first = fx["sweep"][d][1]
            if first is None:
                last = fx["sweep"][d][0][-1]  # (M, D, M_eff, rankA, K)
                P("%-8s %2d  none    (K_info=0 all M<=46; max D_eff=%d < n-1=%d; nominal max D=%d)" % (
                    fx["name"], d, (d + 1) * last[2], n - 1, last[1]))
            else:
                M, D, Me, rA, K = first
                D_eff = (d + 1) * Me
                budget = D <= n ** (1.0 / 9.0)
                P("%-8s %2d  %7d %7d %5d %5d %5d %6d  %12.3f  %9.3f  %s" % (
                    fx["name"], d, M, D, D_eff, Me, rA, K, D_eff / (n - 1), D / n,
                    "YES" if budget else "NO"))
    P("")
    eq_rows = []
    total_first = 0
    rank_n1_rows = 0
    for fx in fixtures:
        n = fx["n"]
        for d in (2, 3, 4, 8):
            first = fx["sweep"][d][1]
            if first is None:
                continue
            total_first += 1
            M, D, Me, rA, K = first
            D_eff = (d + 1) * Me
            if rA == n - 1:
                rank_n1_rows += 1
            if D_eff == n - 1:
                eq_rows.append("%s d=%d" % (fx["name"], d))
    P("Interpretation: at the first nontrivial full-label relation, D_eff=(d+1)*M_eff (the")
    P("number of independent coefficient unknowns after dropping features null on the orbit)")
    P("is at or just above n-1 (ordinary interpolation capacity; rankA=n-1 in %d of %d"
      % (rank_n1_rows, total_first))
    P("reported rows, with tiny-n rank drop rankA=n-2 giving D_eff=n-1 equality in %d rows:"
      % len(eq_rows))
    P("  %s)." % ", ".join(eq_rows))
    P("Nominal D_first can be larger when null/orbit-dependent feature columns are counted")
    P("(e.g. T211 d=4 M=46 has M_eff=37, D_eff=185<226, not 175).  Never is D_first <= n^(1/9).")
    P("")

    # ------------------------------------------------------------------
    P("=" * 118)
    P("PART C. RESTRICTED PUBLIC FIT AND HELD-OUT VALIDATION")
    P("=" * 118)
    P("Protocol per (fixture,d,prefix M):")
    P("  D=(d+1)M; S=min((n-1)//2, D+4) deterministic random public sample from {1..n-1};")
    P("  held-out targets = all other nonzero scalars (complement of sample).")
    P("  Fit kernel on S rows only (quotienting feature relations null on the S samples);")
    P("  evaluate each relation basis vector on held-out points Q=[k]G; record whether")
    P("  specialized polynomial is nonzero, its degree, root-list size, and whether k is a root.")
    P("  NOTE: validrel/maxrel below are for the canonical RREF basis vectors only; exact")
    P("  held-out-hit linear combinations of the restricted kernel are analyzed in PART C2.")
    P("")

    stored_restricted = {}
    for fx in fixtures:
        n = fx["n"]
        Phi = fx["Phi"]
        labels = np.arange(n)
        P("-" * 118)
        P("FIXTURE %s (n=%d)" % (fx["name"], n))
        for d in (2, 3, 4, 8):
            for M, pname in zip(PREFIX_MS, PREFIX_NAMES):
                D_nom = (d + 1) * M
                S = min((n - 1) // 2, D_nom + 4)
                train_idx = sample_indices(n, S)
                held_idx = [k for k in range(1, n) if k not in set(train_idx)]
                r = restricted_fit(Phi, labels, train_idx, held_idx, d, M, n)
                r["hit"] = analyze_hit_subspace(Phi, labels, d, r, held_idx, n)
                r["train_idx"] = train_idx
                r["held_idx"] = held_idx
                stored_restricted[(fx["name"], d, M)] = r
                P("  d=%d %-10s M=%2d D=%3d S=%3d held=%3d | M_tr=%2d feat_null_tr=%2d rank=%3d K_rest=%3d | %s" % (
                    d, pname, M, r["D"], r["S"], r["n_held"], r["M_tr"],
                    r["feature_null_train"], r["rank"], r["K"], fmt_stats(r["stats"])))
        P("")

    # First full-label informative M restricted check too (if not prefix)
    P("=" * 118)
    P("PART D. RESTRICTED FIT AT EACH FIRST FULL-LABEL M (if not already a prefix)")
    P("=" * 118)
    stored_part_d = {}
    for fx in fixtures:
        n = fx["n"]
        Phi = fx["Phi"]
        labels = np.arange(n)
        for d in (2, 3, 4, 8):
            first = fx["sweep"][d][1]
            if first is None:
                P("%-8s d=%d: no first-M (none within M<=46)" % (fx["name"], d))
                continue
            M = first[0]
            D_nom = (d + 1) * M
            S = min((n - 1) // 2, D_nom + 4)
            train_idx = sample_indices(n, S)
            held_idx = [k for k in range(1, n) if k not in set(train_idx)]
            r = restricted_fit(Phi, labels, train_idx, held_idx, d, M, n)
            r["hit"] = analyze_hit_subspace(Phi, labels, d, r, held_idx, n)
            r["train_idx"] = train_idx
            r["held_idx"] = held_idx
            stored_part_d[(fx["name"], d, M)] = r
            if M in PREFIX_MS:
                P("%-8s d=%d M=%2d (already prefix) D=%3d S=%3d held=%3d K_rest=%3d | %s" % (
                    fx["name"], d, M, r["D"], r["S"], r["n_held"], r["K"], fmt_stats(r["stats"])))
            else:
                P("%-8s d=%d M=%2d D=%3d S=%3d held=%3d | M_tr=%2d rank=%3d K_rest=%3d | %s" % (
                    fx["name"], d, M, r["D"], r["S"], r["n_held"], r["M_tr"], r["rank"], r["K"],
                    fmt_stats(r["stats"])))
    P("")

    # ------------------------------------------------------------------
    P("=" * 118)
    P("PART C2. RESTRICTED-KERNEL HELD-OUT HIT SUBSPACE (CANONICAL BASIS vs COMBINATIONS)")
    P("=" * 118)
    P("For each restricted fit, let C_1..C_{K_rest} be the canonical RREF nullspace basis")
    P("(rows of r.coeff, free columns ascending).  For held target k, contains-k is the")
    P("linear equation a_k(c)=F_c(k,Q_k)=0, so H[t,b]=a_{k_t}(C_b) and combinations")
    P("alpha^T C hit EVERY held-out target iff alpha is in null(H).  Thus")
    P("  hitdim = K_rest - rank(H) = D_tr - rank(A_all on the training-pivot features).")
    P("All nonzero combos in this subspace have held-out contains-k=1 on every nondegenerate")
    P("target; hitdim>0 requires capacity saturation D_tr >= n-1 (equality only in the four")
    P("tiny rankA=n-2 rows below; all T101/T211 cases have D_tr>n-1).  For D_tr<n-1, hitdim=0.")
    P("When training pivots match the full orbit feature rank (T101/T211 large-M prefix rows),")
    P("hitdim equals the full-label K_info and these combinations are exactly full-orbit")
    P("relations of the training-pivot feature subspace, NOT affordable public discovery:")
    P("they require D_tr ~ n >> D<=n^(1/9), and canonical basis validrel can be 0.")
    P("")
    P("name     d  M  S held M_tr D_tr fullK rktr rkH hitdim rkall canvalidrel  hit-all basis: rel nondeg/n_pairs hit rate")
    fixtures_by_name = {fx["name"]: fx for fx in fixtures}
    n_minus1 = {fx["name"]: fx["n"] - 1 for fx in fixtures}
    all_rows = []
    for fx in fixtures:
        n = fx["n"]
        for d in (2, 3, 4, 8):
            first = fx["sweep"][d][1]
            Ms = list(PREFIX_MS)
            if first is not None and first[0] not in PREFIX_MS:
                Ms.append(first[0])
            for M in Ms:
                src = stored_restricted if M in PREFIX_MS else stored_part_d
                r = src.get((fx["name"], d, M))
                if r is None:
                    r = stored_restricted[(fx["name"], d, M)]
                if r["K"] == 0:
                    continue
                hit = r["hit"]
                fr = fx["full_label_rows"].get((d, M))
                fullK = fr["K"] if fr is not None else -1
                canvalid = r["stats"]["n_valid_rels"]
                if hit["hitdim"]:
                    hs = hit["stats"]
                    hit_txt = "rel=%d nondeg=%d/%d hit=%d rate=%.4f" % (
                        hs["n_rel"], hs["nondeg_pairs"], hs["n_pairs"], hs["hit_pairs"], hs["hit_rate"])
                else:
                    hit_txt = "rel=0 (no hit-all combination)"
                P("%-8s %2d %2d %3d %3d %4d %3d %5d %4d %3d %6d %5d %10d  %s" % (
                    fx["name"], d, M, r["S"], r["n_held"], r["M_tr"], r["D_tr"], fullK,
                    r["rank"], hit["rankH"], hit["hitdim"], hit["rank_all"], canvalid, hit_txt))
                all_rows.append((fx["name"], d, M, r))
    P("")
    hit_rows = [(nm, d, M, r) for nm, d, M, r in all_rows if r["hit"]["hitdim"] > 0]
    eq_hit = [x for x in hit_rows if x[3]["D_tr"] == n_minus1[x[0]]]
    below = [x for x in hit_rows if x[3]["D_tr"] < n_minus1[x[0]]]
    P("Summary: rows with K_rest>0: %d; rows with hitdim>0: %d; hitdim>0 with D_tr<n-1: %d;"
      % (len(all_rows), len(hit_rows), len(below)))
    P("  hitdim>0 with D_tr=n-1: %d (%s)." % (
        len(eq_hit), ", ".join("%s d=%d M=%d" % (nm, d, M) for nm, d, M, r in eq_hit)))
    P("")
    P("EXACT HIT-ALL COMBINATIONS for T101/T211 restricted fits with hitdim>0")
    P("alpha0 is the first null(H) basis vector; combination c = sum_i alpha0_i * C_i.")
    P("Sparse exact form 'idx:coef' (omitted coordinates are 0; idx is 0-based canonical")
    P("basis row).  Single-combination stats below verify nondeg/held and hit rate=1.0000.")
    for nm, d, M, r in hit_rows:
        if nm not in ("T101", "T211"):
            continue
        fx = fixtures_by_name[nm]
        n = fx["n"]
        Phi = fx["Phi"]
        labels = np.arange(n)
        hit = r["hit"]
        alpha0 = hit["alpha"][0] % n
        piv = r["piv_phi"]
        c_one = (alpha0 @ r["coeff"]) % n
        held_pairs = [(int(k), int(k)) for k in r["held_idx"]]
        s_one = evaluate_stats(Phi[:, piv], c_one[None, :], held_pairs, d, n)
        sparse = ",".join("%d:%d" % (i, int(v)) for i, v in enumerate(alpha0.tolist()) if v)
        P("%s d=%d M=%d D_tr=%d K_rest=%d hitdim=%d canonical_validrel=%d | single-combo %s" % (
            nm, d, M, r["D_tr"], r["K"], hit["hitdim"], r["stats"]["n_valid_rels"], fmt_stats(s_one)))
        P("  alpha0 = {%s}" % sparse)
    P("")

    # ------------------------------------------------------------------
    P("=" * 118)
    P("PART E. CONTROLS AT M* (smallest tested prefix with informative full-label relation, else M=46)")
    P("=" * 118)
    P("Controls per (fixture,d):")
    P("  P1 label-permuted restricted: training labels replaced by a fixed derangement pi of 1..n-1;")
    P("     held-out validation still tests true scalar k.")
    P("  P2 altered-RHS restricted: training labels replaced by independent random labels in 1..n-1;")
    P("     held-out validation tests true k.")
    P("  P3 random feature dictionary restricted: same nominal M*, all phi_l(P_i) iid uniform F_n")
    P("     (row O zero), fit on same S samples, validate on true held-out targets.")
    P("  P4 generator change G'=[2]G: fresh feature table/features relative to G'; same S protocol;")
    P("     fresh restricted fit and validation on G' held-out targets. For point-only prefixes")
    P("     (F1..F3) covariance c'_{j,l}=2^j c_{j,l} of a full-label relation is checked exactly.")
    P("  P5 label-permuted FULL diagnostic at M*: all n permuted-label rows, probed at true k.")
    P("")

    control_summary = {}
    for fx in fixtures:
        n = fx["n"]
        fxname = fx["name"]
        Phi = fx["Phi"]
        labels_true = np.arange(n)
        probe = fx["probe"]
        probe_pairs = [(k, k) for k in probe]
        # derangement permutation of 1..n-1
        rngp = random.Random(555000 + n)
        while True:
            perm = list(range(1, n))
            rngp.shuffle(perm)
            pi = np.arange(n, dtype=np.int64)
            if all(perm[i - 1] != i for i in range(1, n)):
                for i in range(1, n):
                    pi[i] = perm[i - 1]
                break
        # altered labels
        rnga = random.Random(777000 + n)
        alt_labels = np.arange(n, dtype=np.int64)
        for i in range(1, n):
            alt_labels[i] = rnga.randrange(1, n)
        # alternate generator feature table
        fx_alt = build_alt_generator(fx)
        Phi_alt = build_feature_table(fx_alt)
        # random feature table
        Phi_rand = make_random_features(n, 999000 + n, n)

        P("-" * 118)
        P("FIXTURE %s (n=%d)" % (fxname, n))
        for d in (2, 3, 4, 8):
            full_row = None
            Mstar = None
            for M in PREFIX_MS:
                fr = fx["full_label_rows"][(d, M)]
                if fr["K"] > 0 and fr["stats"]["nondeg_pairs"] > 0:
                    Mstar = M
                    full_row = fr
                    break
            if Mstar is None:
                Mstar = PREFIX_MS[-1]
                full_row = fx["full_label_rows"][(d, Mstar)]
            D_nom = (d + 1) * Mstar
            S = min((n - 1) // 2, D_nom + 4)
            train_idx = sample_indices(n, S)
            held_idx = [k for k in range(1, n) if k not in set(train_idx)]
            K_orig = stored_restricted[(fxname, d, Mstar)]["K"]
            orig_stats = stored_restricted[(fxname, d, Mstar)]["stats"]
            P("  d=%d M*=%d D=%d S=%d held=%d full_K_info=%d full_hit_rate=%s | restricted_orig K=%d %s" % (
                d, Mstar, D_nom, S, len(held_idx), full_row["K"],
                ("%.4f" % full_row["stats"]["hit_rate"]) if full_row["stats"]["hit_rate"] is not None else "NA",
                K_orig, fmt_stats(orig_stats)))
            # P1 perm restricted
            r_perm = restricted_fit(Phi, pi, train_idx, held_idx, d, Mstar, n)
            P("    P1 permuted-label restricted: K=%3d | %s" % (r_perm["K"], fmt_stats(r_perm["stats"])))
            # P2 altered RHS
            r_alt = restricted_fit(Phi, alt_labels, train_idx, held_idx, d, Mstar, n)
            P("    P2 altered-label  restricted: K=%3d | %s" % (r_alt["K"], fmt_stats(r_alt["stats"])))
            # P3 random features
            r_rand = restricted_fit(Phi_rand, labels_true, train_idx, held_idx, d, Mstar, n)
            P("    P3 random-feature restricted: K=%3d | %s" % (r_rand["K"], fmt_stats(r_rand["stats"])))
            # P4 alt generator fresh fit
            r_gen = restricted_fit(Phi_alt, labels_true, train_idx, held_idx, d, Mstar, n)
            # covariance if point-only features (Mstar <= 23 -> F1..F3) and full relation exists
            if full_row["K"] > 0 and Mstar <= PREFIX_MS[2]:
                coeff0 = full_row["coeff"][0] % n
                piv0 = full_row["piv_phi"]
                M_e0 = len(piv0)
                c_full = np.zeros((d + 1, Mstar), dtype=np.int64)
                for j in range(d + 1):
                    for l_red, l_feat in enumerate(piv0):
                        c_full[j, l_feat] = coeff0[j * M_e0 + l_red]
                c_tr = np.zeros_like(c_full)
                for j in range(d + 1):
                    c_tr[j] = (pow(A_GEN, j, n) * c_full[j]) % n
                A_alt_M = build_matrix(Phi_alt[:, :Mstar], labels_true, d, n)
                resid = (A_alt_M @ c_tr.reshape(-1)) % n
                cov_ok = not np.any(resid)
                cov_txt = "covariance_full_relation_under_G'=2G: %s" % ("OK" if cov_ok else "FAIL")
            else:
                cov_txt = "covariance_full_relation_under_G'=2G: n/a (F4 depends on G or full_K=0)"
            P("    P4 generator-change restricted: K=%3d | %s | %s" % (
                r_gen["K"], fmt_stats(r_gen["stats"]), cov_txt))
            # P5 full perm diagnostic
            r_pfull = full_diagnostic(Phi, n, d, Mstar, pi, probe_pairs, n)
            P("    P5 permuted-label FULL:      K=%3d | %s" % (r_pfull["K"], fmt_stats(r_pfull["stats"])))
            control_summary[(fxname, d)] = dict(Mstar=Mstar)
        P("")

    # ------------------------------------------------------------------
    P("=" * 118)
    P("PART F. PLANTED DEGREE-d CORRESPONDENCE POSITIVE CONTROL (SYNTHETIC DICTIONARY)")
    P("=" * 118)
    P("Synthetic dictionary on the orbit: phi_0(P_i)=1 (i!=0), phi_1(P_i)=i^d mod n, row O zero.")
    P("Planted F*(Z,X,Y)=Z^d - phi_1(P), coefficients only 1 and -1 (small integers).")
    P("This dictionary is NOT a legitimate public point-only feature dictionary (it uses the")
    P("scalar index to plant the ground truth); it only tests discovery + held-out validation.")
    P("M=2, D=2(d+1); S=min((n-1)//2,D+4); fresh restricted fit; planted relation membership checked.")
    P("Extra kernel dimensions on tiny fixtures are due to D>S (sample interpolation capacity),")
    P("not to D approaching/exceeding n: e.g. E23_31 d=8 has D=18<n=31 but S=15<D -> K=3;")
    P("E11_13 d=3 has D=8<n=13 but S=6<D -> K=2.  The planted relation still has 100% held-out")
    P("hits.  Psi_alt below is constructed identically to Psi (both use row index i^d), so it is")
    P("numerically identical to Psi: the 'duplicate Psi' fit is the same data/fit relabeled,")
    P("NOT an independent G'=2G generator-change test (it only checks deterministic replay).")
    P("")
    for fx in fixtures:
        n = fx["n"]
        P("-" * 118)
        P("FIXTURE %s (n=%d)" % (fx["name"], n))
        for d in (2, 3, 4, 8):
            Psi = np.zeros((n, 2), dtype=np.int64)
            Psi_alt = np.zeros((n, 2), dtype=np.int64)
            for i in range(1, n):
                Psi[i, 0] = 1
                Psi[i, 1] = pow(i, d, n)
                Psi_alt[i, 0] = 1
                Psi_alt[i, 1] = pow(i, d, n)
            same_psi = bool(np.array_equal(Psi, Psi_alt))
            D = 2 * (d + 1)
            S = min((n - 1) // 2, D + 4)
            train_idx = sample_indices(n, S)
            held_idx = [k for k in range(1, n) if k not in set(train_idx)]
            labels = np.arange(n)
            r = restricted_fit(Psi, labels, train_idx, held_idx, d, 2, n)
            piv = r["piv_phi"]
            M_tr = r["M_tr"]
            # planted relation Z^d - psi -> coeff (j=d, feat const=1) and (j=0, feat psi=-1)
            c_red = np.zeros((d + 1, M_tr), dtype=np.int64)
            for l_red, l_feat in enumerate(piv):
                if l_feat == 0:
                    c_red[d, l_red] = 1 % n
                if l_feat == 1:
                    c_red[0, l_red] = (-1) % n
            c_red_flat = c_red.reshape(-1)
            in_kernel = not np.any((r["A_train"] @ c_red_flat) % n)
            in_basis = in_span(c_red_flat, r["coeff"], n)
            planted_stats = evaluate_stats(
                Psi[:, piv], c_red_flat[None, :], [(int(k), int(k)) for k in held_idx], d, n)
            # duplicate same-Psi fit: Psi_alt is numerically identical to Psi
            r_alt = restricted_fit(Psi_alt, labels, train_idx, held_idx, d, 2, n)
            piv_a = r_alt["piv_phi"]
            M_tr_a = r_alt["M_tr"]
            c_a = np.zeros((d + 1, M_tr_a), dtype=np.int64)
            for l_red, l_feat in enumerate(piv_a):
                if l_feat == 0:
                    c_a[d, l_red] = 1 % n
                if l_feat == 1:
                    c_a[0, l_red] = (-1) % n
            c_a_flat = c_a.reshape(-1)
            in_kern_a = not np.any((r_alt["A_train"] @ c_a_flat) % n)
            in_basis_a = in_span(c_a_flat, r_alt["coeff"], n)
            P("  d=%d D=%2d S=%2d held=%3d | fit K=%3d planted_in_kernel=%s planted_in_fitspan=%s | "
              "fit:%s" % (
                  d, D, S, len(held_idx), r["K"], in_kernel, in_basis, fmt_stats(r["stats"])))
            P("      planted relation itself: %s" % fmt_stats(planted_stats))
            P("      duplicate same-Psi fit (Psi_alt==Psi: %s; NOT independent G'=2G): "
              "K=%3d in_kernel=%s in_fitspan=%s | %s" % (
                same_psi, r_alt["K"], in_kern_a, in_basis_a, fmt_stats(r_alt["stats"])))
        P("")

    # ------------------------------------------------------------------
    P("=" * 118)
    P("PART G. COST ACCOUNTING, BUDGET AUDIT, AND STOPPING VERDICT")
    P("=" * 118)
    P("Model: T = C_features + O(S D) + C_kernel + C_root(d,b) + O(d poly(b)), D=(d+1)M.")
    P("Dense elimination C_kernel = O(min(S,D)^2 max(S,D)) <= O(D^3) when S~D.")
    P("Production root extraction C_root(d,b): gcd with Z^n-Z then equal-degree factorization,")
    P("poly(d,b) randomized; this toy evaluates the degree<=d polynomial at all z in F_n exactly")
    P("(O(n d) per specialization, toy only, not a production root algorithm).")
    P("C_features: evaluating M features at one public point costs O(M log n) field/group ops")
    P("(2P,P+G scalar/group additions); over S samples + held target evaluations.")
    P("No hidden full-label scan/oracle is used by the restricted discovery path: restricted fit")
    P("sees only S scalar-multiples (i,[i]G); full-label rows are computed only in PART A/B")
    P("diagnostic and in the separately labelled P5 control. Positive-control psi uses scalar")
    P("labels by construction and is labelled synthetic, not a public feature dictionary.")
    P("")
    P("Budget audit per fixture (affordable dense region D <= n^(1/9)):")
    P("name     n    n^(1/9)  min_D_tested  min_D<=n^(1/9)?  D_first(d)  max_Dfirst^9/n  any_public_D_in_budget?")
    for fx in fixtures:
        n = fx["n"]
        rows = []
        for d in (2, 3, 4, 8):
            first = fx["sweep"][d][1]
            rows.append((d, first[1] if first is not None else None))
        dlist = ",".join("%d:%s" % (d, str(D)) for d, D in rows)
        min_all_tested = 3  # d=2,M=1 in sweep (K=0)
        any_budget = any((D is not None and D <= n ** (1.0 / 9.0)) for d, D in rows)
        Dmax = max((D for d, D in rows if D is not None), default=None)
        ratio = (Dmax ** 9) / n if Dmax is not None else float("nan")
        P("%-8s %4d  %8.4f  %12d  %-15s  %s  %.3e  %s" % (
            fx["name"], n, n ** (1.0 / 9.0), min_all_tested, "NO", dlist, ratio,
            "NO" if not any_budget else "YES"))
    P("")
    min_budget_ratio = None
    for fx in fixtures:
        n = fx["n"]
        for d in (2, 3, 4, 8):
            first = fx["sweep"][d][1]
            if first is not None:
                ratio = first[1] / (n ** (1.0 / 9.0))
                if min_budget_ratio is None or ratio < min_budget_ratio:
                    min_budget_ratio = ratio
    P("Note: even the smallest tested matrices (D=3 for d=2,M=1) exceed n^(1/9) for all")
    P("n<=227 (n^(1/9)<=1.83), so no toy setting lies in the asymptotic affordable region.")
    P("For each fixture, D_first exceeded the affine dense budget D<=n^(1/9) by a factor of")
    P("at least %.2f at these toy sizes." % min_budget_ratio)
    P("")
    def _rate_range(vals):
        return "%.4f-%.4f" % (min(vals), max(vals)) if vals else "n/a"

    def _lookup_restricted(nm, d, M):
        if (nm, d, M) in stored_part_d:
            return stored_part_d[(nm, d, M)]
        return stored_restricted[(nm, d, M)]

    rates_c = {}
    rates_cd = {}
    for fx in fixtures:
        nm = fx["name"]
        rows_c = [stored_restricted[(nm, d, M)] for d in (2, 3, 4, 8) for M in PREFIX_MS
                  if stored_restricted[(nm, d, M)]["K"] > 0
                  and stored_restricted[(nm, d, M)]["stats"]["hit_rate"] is not None]
        rates_c[nm] = [r["stats"]["hit_rate"] for r in rows_c]
        all_map = {}
        for d in (2, 3, 4, 8):
            for M in PREFIX_MS:
                all_map[(d, M)] = stored_restricted[(nm, d, M)]
        for (nm2, d, M), r in stored_part_d.items():
            if nm2 == nm:
                all_map[(d, M)] = r
        rates_cd[nm] = [r["stats"]["hit_rate"] for r in all_map.values()
                        if r["K"] > 0 and r["stats"]["hit_rate"] is not None]
    P("Exact nondeg held-out contains-k rates over nonzero-kernel fits:")
    P("  PART C:   " + "; ".join("%s %s" % (fx["name"], _rate_range(rates_c[fx["name"]]))
                                 for fx in fixtures))
    P("  PART C+D: " + "; ".join("%s %s" % (fx["name"], _rate_range(rates_cd[fx["name"]]))
                                 for fx in fixtures))
    P("(E11_13/E17_11 PART C rates are above 1/n because of tiny-n/capacity effects, not")
    P(" sub-capacity precision validation; the large fixtures sit at chance ~1/n.)")
    P("")
    P("Stopping-rule verdict:")
    P("  1. Legitimate feature dictionaries, canonical basis vectors: restricted fits at")
    P("     overdetermined S=D+4 (when D+4<=(n-1)/2) have K_rest=0 for generic rows.")
    P("     Nonzero restricted kernels occur only when D_tr=(d+1)*M_tr>S (necessary, not")
    P("     sufficient; six PART C rows have nominal D>S yet K=0 because D_tr<=S, e.g.")
    P("     T211 d=2 M=46 has nominal D=138>S=113 but M_tr=37, D_tr=111<=S, rank=111, K=0).")
    P("     Canonical basis vectors' held-out sets have exact ranges printed above; E11_13")
    P("     is the tiny-capacity alignment exception: its canonical basis has validrel=1 for")
    P("     EVERY tested d=2,3,4,8 at EVERY prefix M=6,14,24,46 (PART D at each first")
    P("     full-label M has validrel=0); P1/P2/P3 have validrel=0, and only original/P4")
    P("     retain the aligned canonical direction.  Restricted degrees at large d are")
    P("     spread over the allowed range, not mostly d or d-1 (only first full-label")
    P("     relations concentrate near d).")
    P("  2. Restricted-kernel subspace correction (PART C2): validrel=0 on canonical basis")
    P("     vectors does NOT mean the restricted kernel lacks a robust relation.  Exact")
    P("     nullspace solve H alpha=0 gives linear combinations with 100% held-out hits")
    P("     (hitdim>0) exactly at capacity saturation D_tr>=n-1: four tiny equality rows")
    P("     have rank_all=n-2, and all T101/T211 positive-hitdim rows have D_tr>n-1; for")
    P("     D_tr<n-1 hitdim=0.  Audit counterexamples with canonical validrel=0:")
    for nm, d, M in [("T101", 2, 46), ("T101", 4, 46), ("T101", 8, 46),
                     ("T101", 8, 24), ("T211", 8, 35), ("T211", 8, 46)]:
        rr = _lookup_restricted(nm, d, M)
        hh = rr["hit"]["stats"]
        P("       %s d=%d M=%d: D_tr=%d, K_rest=%d, hitdim=%d, canonical_validrel=%d,"
          " hit-all basis rel=%d nondeg=%d/%d hit=%d/%d rate=%.4f" % (
              nm, d, M, rr["D_tr"], rr["K"], rr["hit"]["hitdim"],
              rr["stats"]["n_valid_rels"], hh["n_rel"], hh["nondeg_pairs"], hh["n_pairs"],
              hh["hit_pairs"], hh["n_pairs"], hh["hit_rate"]))
    P("     (Additional T101/T211 rows with hitdim>0: T101 d2 M45 hitdim=2; T101 d3 M36=2,")
    P("     M46=42; T101 d4 M31=4; T101 d8 M20=2; all verify 100% on PART C2.)  On T101/T211")
    P("     large-M rows hitdim equals full-label K_info and the combinations are exactly")
    P("     the full-orbit relations of the training-pivot feature subspace.  They exist")
    P("     only in the sample-capacity saturation region D_tr~n >> D<=n^(1/9), so they are")
    P("     NOT public affordable discovery; for D_tr<n-1 the kernel is genuinely interpolative")
    P("     with no full-orbit relation.")
    P("  3. Full-label nontrivial relations appear only at D_eff ~ n (interpolation capacity),")
    P("     not at small feature dimensions/in budget; controls (permuted labels, altered labels,")
    P("     random features) reproduce the same capacity threshold and canonical-basis chance")
    P("     behaviour; generator change G'=2G gives matching kernels/chance validation (and")
    P("     exact covariance for point-only prefixes), while the synthetic planted relation is")
    P("     recovered from restricted samples and validates at 100% on held-out targets (extra")
    P("     synthetic kernel dimensions occur when D>S, and the duplicate Psi_alt fit is not")
    P("     an independent generator-change test).")
    P("  4. Therefore the stopping rule triggers for the stated bounded study: any genuine")
    P("     full-orbit relation (canonical basis vector or noncanonical combination) requires")
    P("     discovery dimension D_eff ~ n (>> D<=n^(1/9), derived from O(D^3) dense fitting")
    P("     against n^(1/3+o(1)) work), not because the restricted kernel has no robust")
    P("     relation.  High-heldout-hit combinations exist only at capacity/overfit regions")
    P("     and are not public affordable discovery; no O(n^(1/9))-budget public implicit list")
    P("     recovery is present.  No O(n^(1/3))-time algorithm or ECDLP claim is made.")
    P("")
    P("RREF calls: %d; matrix sizes min/median/max (rows x cols): %s / %s / %s" % (
        RREF_CALLS,
        min(RREF_SIZES, key=lambda z: z[0] * z[1]),
        sorted(RREF_SIZES, key=lambda z: z[0] * z[1])[len(RREF_SIZES) // 2],
        max(RREF_SIZES, key=lambda z: z[0] * z[1])))
    dt = time.perf_counter() - t0
    P("TOTAL_RUNTIME_SECONDS: %.3f" % dt)
    text = "\n".join(out)
    print(text)


if __name__ == "__main__":
    main()
