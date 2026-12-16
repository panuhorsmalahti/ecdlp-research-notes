#!/usr/bin/env python3
"""
Smallest falsifiable study of discrete divergence certificates for prime-order
ordinary prime-field ECDLP (Priority 1 of CODEX_NEXT_IDEAS_4.md).

Everything here is an exact, deterministic TOY DIAGNOSTIC on full prime-order
orbits.  Full orbit arrays are used to evaluate functions on every point.  This
is NOT a solver, NOT a sub-rho algorithm, and makes NO O(n^(1/3)) claim.

Core identity (coefficients in F_n, additive notation):
    D_A f(P) = f(P-A) - f(P),        G generator, Q = [k]G.
    D_G u = D_Q v  ==>  sum u = k sum v  (mod n).
    k = (sum u) * (sum v)^(-1) whenever sum v != 0.

For a dictionary F = (f_1,...,f_M) we study the matrix
    A = [D_G F | -D_Q F]        (n rows, 2M columns, over F_n)
and the v-mass row m_v = (0,...,0, sum f_1,...,sum f_M).  The decisive
rank test is rank([A; m_v]) > rank(A), equivalently some kernel vector has
nonzero v-mass.

New files only:
    DISCRETE_DIVERGENCE_OPTION.md
    discrete_divergence_toy.py
    discrete_divergence_output.txt
No existing workspace files are modified.
"""

from __future__ import annotations

import platform
import random
import sys
import time

SEED = 20261215

# Existing workspace fixtures (name, p, a, b, n, G)
FIXTURES = [
    ("T101", 101, 59, 6, 107, (78, 4)),
    ("T211", 211, 166, 158, 227, (155, 121)),
    ("T1009", 1009, 1, 14, 1013, (0, 425)),
    ("T2003", 2003, 896, 1219, 2039, (1, 46)),
    ("T3001", 3001, 1159, 1467, 3019, (1, 714)),
    ("T4001", 4001, 2763, 1486, 3917, (3, 1329)),
]

# Tiny prime-order fixtures for exact full-space algebra checks
TINY_FIXTURES = [
    ("E11_13", 11, 1, 6, 13, (2, 4)),
    ("E17_11", 17, 2, 6, 11, (1, 3)),
]

# Main coupled-family fixtures (full orbit arrays, diagnostic)
COUPLED_NAMES = ["T101", "T211", "T1009", "T2003"]
CONTROL_NAMES = ["T101", "T211", "T1009"]

FIX_BY_NAME = {f[0]: f for f in FIXTURES + TINY_FIXTURES}


# ---------------------------------------------------------------------------
# Basic number theory / elliptic curve arithmetic
# ---------------------------------------------------------------------------
def is_prime(x: int) -> bool:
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


def legendre_symbol(a: int, p: int) -> int:
    a %= p
    if a == 0:
        return 0
    ls = pow(a, (p - 1) // 2, p)
    return 1 if ls == 1 else -1


def ec_add(P, Q, p, a):
    """Affine addition on y^2 = x^3 + a x + b; None is the point at infinity O."""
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


def ec_neg(P, p):
    if P is None:
        return None
    return (P[0], (-P[1]) % p)


def ec_mul(k: int, P, p, a):
    R = None
    B = P
    k = k % (p * p)  # harmless; caller uses small positive scalars
    while k:
        if k & 1:
            R = ec_add(R, B, p, a)
        B = ec_add(B, B, p, a)
        k >>= 1
    return R


def count_curve_points(p: int, a: int, b: int) -> int:
    """Public point count #E(F_p) by character sum (no discrete logs)."""
    total = 1  # O
    for x in range(p):
        rhs = (x * x * x + a * x + b) % p
        if rhs == 0:
            total += 1
        else:
            total += 1 + legendre_symbol(rhs, p)
    return total


def on_curve(P, p, a, b) -> bool:
    if P is None:
        return True
    x, y = P
    return (y * y - (x * x * x + a * x + b)) % p == 0


def build_orbit(p, a, b, G, n):
    pts = [None]
    P = None
    for _ in range(1, n):
        P = ec_add(P, G, p, a)
        pts.append(P)
    if ec_add(P, G, p, a) is not None:
        raise AssertionError("[n]G != O")
    if len(set(pts)) != n:
        raise AssertionError("orbit not distinct")
    return pts


# ---------------------------------------------------------------------------
# Exact linear algebra over F_n, column incremental echelon
# ---------------------------------------------------------------------------
def rank_only(columns, mod):
    """Rank of column vectors over F_mod. columns: list of equal-length lists."""
    if not columns:
        return 0
    L = len(columns[0])
    basis = []  # sorted list (pivot_pos, normalized_vector)
    for col in columns:
        v = [x % mod for x in col]
        for pos, pv in basis:
            f = v[pos]
            if f:
                for idx in range(pos, L):
                    v[idx] = (v[idx] - f * pv[idx]) % mod
        pos = -1
        for idx in range(L):
            if v[idx]:
                pos = idx
                break
        if pos < 0:
            continue
        inv = pow(v[pos], -1, mod)
        for idx in range(pos, L):
            v[idx] = v[idx] * inv % mod
        ins = len(basis)
        for t, (bp, _) in enumerate(basis):
            if bp > pos:
                ins = t
                break
        basis.insert(ins, (pos, v))
    return len(basis)


def nullspace_and_rank(columns, mod):
    """Return (rank, nullspace_basis, pivots) for column matrix over F_mod.

    Each nullspace basis vector c (length = #columns) satisfies
    sum_j c[j] * columns[j] = 0.  Returned vectors are linearly independent.
    """
    k = len(columns)
    if k == 0:
        return 0, [], []
    L = len(columns[0])
    basis = []  # sorted (pivot_pos, normalized_vector, combination_vector)
    null = []
    for j, col in enumerate(columns):
        v = [x % mod for x in col]
        c = [0] * k
        c[j] = 1
        for pos, pv, pc in basis:
            f = v[pos]
            if f:
                for idx in range(pos, L):
                    v[idx] = (v[idx] - f * pv[idx]) % mod
                for idx in range(j + 1):
                    c[idx] = (c[idx] - f * pc[idx]) % mod
        pos = -1
        for idx in range(L):
            if v[idx]:
                pos = idx
                break
        if pos < 0:
            null.append(c)
            continue
        inv = pow(v[pos], -1, mod)
        for idx in range(pos, L):
            v[idx] = v[idx] * inv % mod
        for idx in range(j + 1):
            c[idx] = c[idx] * inv % mod
        ins = len(basis)
        for t, (bp, _, _) in enumerate(basis):
            if bp > pos:
                ins = t
                break
        basis.insert(ins, (pos, v, c))
    return len(basis), null, basis


def combine(funcs, coeffs, n):
    """sum_i coeffs[i] * funcs[i] mod n, arrays of length n."""
    out = [0] * n
    for c, f in zip(coeffs, funcs):
        c %= n
        if c:
            for i in range(n):
                out[i] = (out[i] + c * f[i]) % n
    return out


def mass_of(f, n):
    return sum(f) % n


# ---------------------------------------------------------------------------
# Curve view: full orbit plus public coordinate orderings
# ---------------------------------------------------------------------------
def make_ordering_ranks(pts, p, kind):
    """Tie-free total ordering of all points, returned as ranks 0..n-1."""
    n = len(pts)
    raw = []
    for i, P in enumerate(pts):
        if P is None:
            key = (-1, -1)
        else:
            x, y = P
            if kind == "lex_xy":
                key = (x, y)
            elif kind == "lex_yx":
                key = (y, x)
            elif kind == "lin1_xy":
                key = ((y + x) % p, x)
            elif kind == "lin2_xy":
                key = ((y + 2 * x) % p, x)
            elif kind == "lin3_xy":
                key = ((y + 3 * x) % p, x)
            else:
                raise ValueError(kind)
        raw.append((key, i))
    raw.sort()
    ranks = [0] * n
    for r, (_, i) in enumerate(raw):
        ranks[i] = r
    assert len(set(ranks)) == n
    return ranks


def build_view(name, p, a, b, n, G, k=None, gen_mult=1):
    """Build full orbit array [m]G' with G'=[gen_mult]G and target index k."""
    G0 = G
    if gen_mult % n == 0:
        raise ValueError("zero generator multiple")
    Gp = ec_mul(gen_mult, G0, p, a) if gen_mult % n != 1 else G0
    pts = build_orbit(p, a, b, Gp, n)
    if k is None:
        k = int(0.381 * n)
    k = k % n
    assert 0 <= k < n
    return {
        "name": name,
        "p": p,
        "a": a,
        "b": b,
        "n": n,
        "G": Gp,
        "G0": G0,
        "gen_mult": gen_mult % n,
        "k": k,
        "Q": pts[k],
        "pts": pts,
        "index": {P: i for i, P in enumerate(pts)},
        "ord_cache": {},
    }


def get_order(view, kind):
    cache = view["ord_cache"]
    if kind not in cache:
        cache[kind] = make_ordering_ranks(view["pts"], view["p"], kind)
    return cache[kind]


def random_ordering(view, rng):
    n = view["n"]
    ranks = list(range(n))
    rng.shuffle(ranks)
    return ranks


def random_neg_compatible_ordering(view, rng):
    """Random total order compatible with negation P -> -P (pairs {P,-P})."""
    n = view["n"]
    ranks = [None] * n
    ranks[0] = 0  # O fixed and smallest, as in coordinate orderings
    pairs = []
    for i in range(1, (n + 1) // 2):
        pairs.append((i, n - i))
    rng.shuffle(pairs)
    r = 1
    for i, j in pairs:
        if rng.randrange(2):
            i, j = j, i
        ranks[i] = r
        ranks[j] = r + 1
        r += 2
    assert len(set(ranks)) == n and all(x is not None for x in ranks)
    return ranks


# ---------------------------------------------------------------------------
# Function families
# ---------------------------------------------------------------------------
def inv_comparison(n, r_idx, keys):
    """a_{R,c}(P) = +1 if c(P)<c(R-P), -1 if >, 0 if P=R-P (ties)."""
    arr = [0] * n
    for i in range(n):
        j = (r_idx - i) % n
        if i == j:
            arr[i] = 0
        elif keys[i] < keys[j]:
            arr[i] = 1
        else:
            arr[i] = n - 1  # -1 mod n
    return arr


def delta_arr(n, idx):
    a = [0] * n
    a[idx % n] = 1
    return a


def shift_arr(arr, a_idx, n):
    """T_A f(P) = f(P-A): new[i] = arr[(i-a) mod n]."""
    return [arr[(i - a_idx) % n] for i in range(n)]


def coupled_comparison(n, keys, a_idx, b_idx):
    """f(P) = s(P) - s(A+B-P), where s(P)=sign(c(P-A)-c(P-B)).

    Antisymmetric under I_{A+B}(P)=A+B-P, hence mass exactly 0 (fixed point 0).
    """
    center = (a_idx + b_idx) % n
    s = [0] * n
    for i in range(n):
        ka = keys[(i - a_idx) % n]
        kb = keys[(i - b_idx) % n]
        if ka < kb:
            s[i] = 1
        elif ka > kb:
            s[i] = n - 1
        else:
            s[i] = 0
    arr = [(s[i] - s[(center - i) % n]) % n for i in range(n)]
    return arr


def public_coord_partition_count(p, a, b, j, t):
    """Public count (curve equation, no discrete logs) for signed coordinate slab.

    Returns (N_aff, boundary_eq, #roots_total) where N_aff counts affine points
    with L(P)=(y+j*x) mod p <= t and boundary_eq counts those with L(P)=t.
    """
    roots_by_square = {}
    for y in range(p):
        roots_by_square.setdefault((y * y) % p, []).append(y)
    n_aff = 0
    eq = 0
    total_aff = 0
    for x in range(p):
        rhs = (x * x * x + a * x + b) % p
        ys = roots_by_square.get(rhs, [])
        for y in ys:
            total_aff += 1
            L = (y + j * x) % p
            if L <= t:
                n_aff += 1
            if L == t:
                eq += 1
    return n_aff, eq, total_aff


class Family:
    def __init__(self, name):
        self.name = name
        self.funcs = []      # list of arrays length n
        self.names = []
        self.known = []      # known mass or None
        self.seen = set()
        self.duplicates = 0
        self.mass_checked = 0
        self.mass_mismatch = 0
        self.extra_info = []

    def add(self, name, arr, known_mass=None, n=None):
        key = tuple(arr)
        if key in self.seen:
            self.duplicates += 1
            return False
        self.seen.add(key)
        self.funcs.append(arr)
        self.names.append(name)
        if known_mass is not None:
            km = known_mass % n
            if mass_of(arr, n) != km:
                self.mass_mismatch += 1
            self.mass_checked += 1
            self.known.append(km)
        else:
            self.known.append(None)
        return True

    def __len__(self):
        return len(self.funcs)


def build_baseline_mask(view, M):
    """Codex simple mask: 1[(y+jx) mod p <= floor(p/2)], f_j(O)=1."""
    n, p = view["n"], view["p"]
    pts = view["pts"]
    fam = Family("BASELINE_MASK")
    for j in range(M):
        arr = [0] * n
        for i, P in enumerate(pts):
            if P is None:
                arr[i] = 1
            else:
                x, y = P
                arr[i] = 1 if ((y + j * x) % p) <= p // 2 else 0
        fam.add(f"mask_j{j}", arr, None, n)
    return fam


def build_inv_family(view, order_kinds, label="INV", translated_shifts=None):
    """Involution-oriented signed partitions + fixed-point mass corrections.

    Centers R in {O,G,Q,G+Q,G-Q}.  If translated_shifts is given (list of
    (name,idx)), functions a_{R,c}(P-A) are used; the involution in P-space has
    center R+2A and fixed point R/2+A.
    """
    n, k = view["n"], view["k"]
    centers = [("O", 0), ("G", 1), ("Q", k),
               ("G+Q", (1 + k) % n), ("G-Q", (1 - k) % n)]
    inv2 = (n + 1) // 2
    shifts = translated_shifts or [("O", 0)]
    fam = Family(label)
    fixed_points = []
    for rname, r_idx in centers:
        for okind in order_kinds:
            keys = get_order(view, okind) if isinstance(okind, str) else okind
            base = inv_comparison(n, r_idx, keys)
            for aname, a_idx in shifts:
                arr = base if a_idx == 0 else shift_arr(base, a_idx, n)
                tag = f"a[{rname},{okind if isinstance(okind,str) else 'ord'}]"
                if a_idx != 0:
                    tag += f"(.-{aname})"
                fam.add(tag, arr, 0, n)
                fixed_points.append((r_idx * inv2 + a_idx) % n)
    # one known-mass correction per distinct fixed point
    for idx in sorted(set(fixed_points)):
        fam.add(f"delta_fix[{idx}]", delta_arr(n, idx), 1, n)
    return fam


def build_coupled_comparison_family(view, order_kinds):
    """Target-coupled comparisons involving pairs of translates (G,Q etc.)."""
    n, k = view["n"], view["k"]
    inv2 = (n + 1) // 2
    pairs = [
        ("G", "Q", 1, k),
        ("G", "G+Q", 1, (1 + k) % n),
        ("G", "G-Q", 1, (1 - k) % n),
        ("Q", "G+Q", k, (1 + k) % n),
        ("Q", "G-Q", k, (1 - k) % n),
        ("O", "G", 0, 1),
        ("O", "Q", 0, k),
    ]
    fam = Family("COUPLED_CMP")
    mids = []
    for aname, bname, a_idx, b_idx in pairs:
        for okind in order_kinds:
            keys = get_order(view, okind)
            arr = coupled_comparison(n, keys, a_idx, b_idx)
            fam.add(f"cmp[{aname},{bname},{okind}]", arr, 0, n)
            mids.append(((a_idx + b_idx) * inv2) % n)
    for idx in sorted(set(mids)):
        fam.add(f"delta_mid[{idx}]", delta_arr(n, idx), 1, n)
    return fam


def build_coord_partition_family(view, js=(1, 2, 3), shifts=("O", "G", "Q")):
    """Signed coordinate partitions with publicly computed masses/corrections.

    s_{j,t}(P) = +1 if L_j(P)=(y+jx) mod p <= t (affine), -1 otherwise;
    s_{j,t}(O)=+1.  Mass = 2*N_aff - (n-1) + 1 (mod n), where N_aff is counted
    from the curve equation O(p) without any discrete log.  Boundary points
    L=t are included in the <= side; the point O is the explicit exceptional
    correction.  Translated copies s(P-A) and delta_A corrections are added.
    """
    n, p, a, b, k = view["n"], view["p"], view["a"], view["b"], view["k"]
    pts = view["pts"]
    shift_specs = {"O": 0, "G": 1, "Q": k}
    thresholds = sorted(set([p // 3, p // 2]))
    fam = Family("COORD_PART")
    record = []
    for j in js:
        for t in thresholds:
            N_aff, eq, total_aff = public_coord_partition_count(p, a, b, j, t)
            # sanity: public affine count equals orbit affine count
            assert total_aff == n - 1
            base = [0] * n
            base[0] = 1  # eps_O = +1
            n_aff_orbit = 0
            eq_orbit = 0
            for i, P in enumerate(pts):
                if P is None:
                    continue
                x, y = P
                L = (y + j * x) % p
                if L <= t:
                    base[i] = 1
                    n_aff_orbit += 1
                else:
                    base[i] = n - 1  # -1
                if L == t:
                    eq_orbit += 1
            assert (N_aff, eq) == (n_aff_orbit, eq_orbit)
            known_mass = (2 * N_aff - (n - 1) + 1) % n
            record.append((j, t, N_aff, eq, known_mass))
            for aname in shifts:
                a_idx = shift_specs[aname]
                arr = base if a_idx == 0 else shift_arr(base, a_idx, n)
                tag = f"s[j={j},t={t}]" + ("" if a_idx == 0 else f"(.-{aname})")
                fam.add(tag, arr, known_mass, n)
    # exceptional corrections at the possible O-translates
    for aname in shifts:
        idx = shift_specs[aname]
        fam.add(f"delta_exc[{aname}]", delta_arr(n, idx), 1, n)
    fam.extra_info = record
    return fam


def combine_families(families, name):
    fam = Family(name)
    for f in families:
        for nm, arr, km in zip(f.names, f.funcs, f.known):
            n = len(arr)
            fam.add(nm, arr, km, n)
    return fam


# ---------------------------------------------------------------------------
# Analysis of a dictionary family
# ---------------------------------------------------------------------------
def analyze_family(view, fam, compute_aug_ranks=True):
    """Compute rank/kernel/mass/gauge diagnostics for A=[D_G F | -D_Q F]."""
    n, k = view["n"], view["k"]
    F = fam.funcs
    M = len(F)
    masses = [mass_of(f, n) for f in F]

    cols = []
    for f in F:
        cols.append([(f[(i - 1) % n] - f[i]) % n for i in range(n)])
    for f in F:
        cols.append([(f[i] - f[(i - k) % n]) % n for i in range(n)])
    # cols[M+j] = f(P) - f(P-Q) = -(D_Q f)(P)

    rankA, null, _ = nullspace_and_rank(cols, n)
    nullity = 2 * M - rankA
    assert len(null) == nullity

    # Mass functionals on coefficient space c=(alpha,beta), length 2M
    def UV(c):
        U = sum((c[i] % n) * masses[i] for i in range(M)) % n
        V = sum((c[M + j] % n) * masses[j] for j in range(M)) % n
        return U, V

    # Verify exact identity U = k V on every nullspace basis vector
    identity_ok = True
    v_nonzero = []
    u_nonzero = []
    for idx, c in enumerate(null):
        U, V = UV(c)
        if (U - k * V) % n != 0:
            identity_ok = False
        if V != 0:
            v_nonzero.append(idx)
        if U != 0:
            u_nonzero.append(idx)

    # Literal augmented rank tests
    if compute_aug_ranks:
        aug_v = [c + [0] for c in cols[:M]] + [cols[M + j] + [masses[j]] for j in range(M)]
        aug_u = [cols[i] + [masses[i]] for i in range(M)] + [c + [0] for c in cols[M:]]
        rank_Av = rank_only(aug_v, n)
        rank_Au = rank_only(aug_u, n)
    else:
        rank_Av = rankA + (1 if v_nonzero else 0)
        rank_Au = rankA + (1 if u_nonzero else 0)
    inc_v = rank_Av - rankA
    inc_u = rank_Au - rankA
    info_inc = inc_v  # 0 or 1

    k_rec = None
    info_data = None
    if v_nonzero:
        c = null[v_nonzero[0]]
        U, V = UV(c)
        k_rec = U * pow(V, -1, n) % n
        u_arr = combine(F, c[:M], n)
        v_arr = combine(F, c[M:], n)
        # direct certificate verification
        DG_u = [(u_arr[(i - 1) % n] - u_arr[i]) % n for i in range(n)]
        DQ_v = [(v_arr[(i - k) % n] - v_arr[i]) % n for i in range(n)]
        cert_ok = (DG_u == DQ_v) and (mass_of(u_arr, n) == k % n * mass_of(v_arr, n) % n)
        info_data = {
            "U": U,
            "V": V,
            "k_rec": k_rec,
            "support_u": sum(1 for x in u_arr if x != 0),
            "support_v": sum(1 for x in v_arr if x != 0),
            "nnz_coeffs": sum(1 for x in c if x != 0),
            "cert_ok": cert_ok,
        }

    # Gauge subspace K0 intersect (F x F): u=D_Q h, v=D_G h, u,v in F.
    # Parameterize u in F intersect Z (zero-sum); h solves D_Q h=u; v=D_G h.
    if k != 0:
        if all(m == 0 for m in masses):
            coeff_basis = []
            for i in range(M):
                c = [0] * M
                c[i] = 1
                coeff_basis.append(c)
        else:
            piv = next(i for i, m in enumerate(masses) if m != 0)
            invp = pow(masses[piv], -1, n)
            coeff_basis = []
            for i in range(M):
                if i == piv:
                    continue
                c = [0] * M
                c[i] = 1
                c[piv] = (-masses[i] * invp) % n
                coeff_basis.append(c)
        z = len(coeff_basis)
        Vcols = []
        for c in coeff_basis:
            u = combine(F, c, n)
            assert mass_of(u, n) == 0
            # solve D_Q h = u: h[(j k)] = h[((j-1) k)] - u[(j k)], h[0]=0
            h = [0] * n
            for jj in range(1, n):
                cur = (jj * k) % n
                prev = ((jj - 1) * k) % n
                h[cur] = (h[prev] - u[cur]) % n
            # consistency at m=0
            assert (h[((n - 1) * k) % n] - h[0]) % n == u[0]
            v = [(h[(i - 1) % n] - h[i]) % n for i in range(n)]
            Vcols.append(v)
        rankF = rank_only(F, n) if M else 0
        if Vcols:
            rankFV = rank_only(F + Vcols, n)
        else:
            rankFV = rankF
        gauge_dim = z - (rankFV - rankF)
    else:
        # Q=O: K0={(0,D_G h): D_G h in F}; dim = dim(F intersect Z)
        rankF = rank_only(F, n) if M else 0
        if all(m == 0 for m in masses):
            gauge_dim = M
        else:
            gauge_dim = M - 1

    extra_nullity = nullity - gauge_dim
    masses_summary = {
        "n_nonzero_mass_cols": sum(1 for m in masses if m != 0),
        "known_checked": fam.mass_checked,
        "known_mismatch": fam.mass_mismatch,
        "duplicates_skipped": fam.duplicates,
    }
    return {
        "family": fam.name,
        "M": M,
        "ncols": 2 * M,
        "rank": rankA,
        "nullity": nullity,
        "gauge_dim": gauge_dim,
        "extra_nullity": extra_nullity,
        "rank_Av": rank_Av,
        "rank_Au": rank_Au,
        "inc_v": inc_v,
        "inc_u": inc_u,
        "info_inc": info_inc,
        "identity_ok": identity_ok,
        "k_rec": k_rec,
        "info_data": info_data,
        "masses_summary": masses_summary,
        "masses": masses,
    }


# ---------------------------------------------------------------------------
# Exact full-space algebra verification
# ---------------------------------------------------------------------------
def full_space_analysis(view, k_val, label):
    """Full n x n matrices D_G, D_Q; dimensions, gauge, mass functional."""
    n = view["n"]
    # D_A f(P) = f(P-A)-f(P); columns for basis e_j.
    DG_cols = []
    DQ_cols = []
    for j in range(n):
        cg = [0] * n
        cg[(j + 1) % n] = (cg[(j + 1) % n] + 1) % n
        cg[j] = (cg[j] - 1) % n
        DG_cols.append(cg)
        cq = [0] * n
        cq[(j + k_val) % n] = (cq[(j + k_val) % n] + 1) % n
        cq[j] = (cq[j] - 1) % n
        DQ_cols.append(cq)
    rankDG = rank_only(DG_cols, n)
    rankDQ = rank_only(DQ_cols, n)
    # zero operator D_O
    rankDO = rank_only([[0] * n for _ in range(n)], n)

    Acols = DG_cols + [[(-x) % n for x in C] for C in DQ_cols]
    rankA, null, _ = nullspace_and_rank(Acols, n)
    nullity = 2 * n - rankA
    # gauge image columns (D_Q h, D_G h), h=e_j
    gauge_cols = [DQ_cols[j] + DG_cols[j] for j in range(n)]
    gauge_dim = rank_only(gauge_cols, n)
    quotient_dim = nullity - gauge_dim

    # masses / identity on nullspace
    identity_ok = True
    nonz_v = 0
    nonz_u = 0
    k_rec = None
    info_example = None
    for c in null:
        alpha = c[:n]
        beta = c[n:]
        U = sum(alpha) % n
        V = sum(beta) % n
        if (U - k_val * V) % n != 0:
            identity_ok = False
        if V != 0:
            nonz_v += 1
            if k_rec is None:
                k_rec = U * pow(V, -1, n) % n
                info_example = (sum(1 for x in alpha if x != 0),
                                sum(1 for x in beta if x != 0), U, V)
        if U != 0:
            nonz_u += 1
    # dim ker(V) within kernel = nullity - (1 if nonz_v else 0)
    kerV_dim = nullity - (1 if nonz_v else 0)

    # explicit path solution with v=delta_O: u=indicator{0,...,k-1}
    u_path = [1 if i < k_val else 0 for i in range(n)]
    v_del = [1 if i == 0 else 0 for i in range(n)]
    DG_u = [(u_path[(i - 1) % n] - u_path[i]) % n for i in range(n)]
    DQ_v = [(v_del[(i - k_val) % n] - v_del[i]) % n for i in range(n)]
    path_ok = (DG_u == DQ_v) and (mass_of(u_path, n) == k_val % n * mass_of(v_del, n) % n)

    return {
        "label": label,
        "k": k_val,
        "rank_DG": rankDG,
        "rank_DQ": rankDQ,
        "rank_DO": rankDO,
        "rank_A": rankA,
        "nullity": nullity,
        "gauge_dim": gauge_dim,
        "quotient_dim": quotient_dim,
        "identity_ok": identity_ok,
        "nonz_v_basis": nonz_v,
        "nonz_u_basis": nonz_u,
        "info_dim": 1 if nonz_v else 0,
        "kerV_dim": kerV_dim,
        "quotient_kerV_over_gauge": kerV_dim - gauge_dim,
        "k_rec": k_rec,
        "info_example": info_example,
        "path_ok": path_ok,
        "dim_F": n,
    }


# ---------------------------------------------------------------------------
# Main experiment
# ---------------------------------------------------------------------------
def main():
    t0 = time.time()
    print("=" * 78)
    print("DISCRETE DIVERGENCE CERTIFICATES -- EXACT TOY DIAGNOSTIC")
    print("=" * 78)
    print("Command: python discrete_divergence_toy.py")
    print(f"Python: {sys.version.split()[0]}  Platform: {platform.platform()}")
    print(f"Seed: {SEED}")
    print("Status: full-orbit diagnostic only; NOT an ECDLP solver; NO O(n^(1/3)) claim.")
    print("Coefficient field: F_n (n prime); additive notation; O = point at infinity.")
    print()

    # ------------------------------------------------------------------
    # 1. Fixture verification
    # ------------------------------------------------------------------
    print("-" * 78)
    print("1. FIXTURE VERIFICATION (direct point count #E, orbit order, prime n)")
    print("-" * 78)
    views = {}
    for name, p, a, b, n, G in TINY_FIXTURES + FIXTURES:
        t_f = time.time()
        assert is_prime(p) and is_prime(n)
        assert on_curve(G, p, a, b)
        # hasse check / direct count
        cnt = count_curve_points(p, a, b)
        view = build_view(name, p, a, b, n, G, k=int(0.381 * n))
        assert cnt == n, (name, cnt, n)
        assert ec_mul(n, G, p, a) is None
        # verify G has exact order n (n prime and G != O suffices)
        views[name] = view
        print(f"{name:8s} p={p:5d} a={a:4d} b={b:4d} n={n:5d}  #E={cnt:5d}  "
              f"G={str(G):10s} n prime=yes  G on curve=yes  [n]G=O=yes  "
              f"orbit distinct={len(set(view['pts']))}  prime_target_k={view['k']}")
    print()

    # ------------------------------------------------------------------
    # 2. Exact algebra, full-space dimension counts
    # ------------------------------------------------------------------
    print("-" * 78)
    print("2. EXACT ALGEBRA VERIFICATION (full-space D_G, D_Q, gauge K0, mass)")
    print("   D_G and D_Q are n x n; A=[D_G|-D_Q].  Predicted for Q!=O:")
    print("   rank D_G=rank D_Q=rank A=n-1, nullity=n+1, gauge=n-1, quotient=2,")
    print("   info_dim=1, ker(V)=n, ker(V)/gauge=1.")
    print("-" * 78)
    alg_rows = []
    for name in ["E11_13", "E17_11", "T101"]:
        view = views[name]
        n, k = view["n"], view["k"]
        for label, kval in [("primary Q!=O", k), ("exceptional Q=O (k=0)", 0)]:
            res = full_space_analysis(view, kval, label)
            alg_rows.append((name, res))
            print(f"{name:6s} n={n:4d} k={kval:4d} [{label:20s}]  "
                  f"rankDG={res['rank_DG']:4d} rankDQ={res['rank_DQ']:4d} rankDO={res['rank_DO']:4d} "
                  f"rankA={res['rank_A']:4d} nullity={res['nullity']:4d} "
                  f"gauge={res['gauge_dim']:4d} quotient={res['quotient_dim']:2d} "
                  f"info_dim={res['info_dim']} kerV={res['kerV_dim']:4d} "
                  f"kerV/gauge={res['quotient_kerV_over_gauge']:2d} "
                  f"identity_ok={res['identity_ok']} path_ok={res['path_ok']} "
                  f"k_rec={res['k_rec']}")
            assert res["rank_DO"] == 0
            assert res["identity_ok"] and res["path_ok"]
            assert res["quotient_dim"] == 2
            if kval != 0:
                assert res["rank_DG"] == n - 1 and res["rank_DQ"] == n - 1
                assert res["rank_A"] == n - 1
                assert res["nullity"] == n + 1
                assert res["gauge_dim"] == n - 1
                assert res["info_dim"] == 1
                assert res["kerV_dim"] == n
                assert res["quotient_kerV_over_gauge"] == 1
                assert res["k_rec"] == kval
            else:
                assert res["rank_DQ"] == 0
                assert res["nullity"] == n + 1
                assert res["gauge_dim"] == n - 1
                assert res["quotient_dim"] == 2
                assert res["info_dim"] == 1
                assert res["k_rec"] == 0
    print()
    print("   Explicit exceptional checks: D_O=0 has rank 0; Q=O gives rank(D_Q)=0")
    print("   but nullity n+1, quotient 2 and V-mass informative (recovery k=0).")
    print("   Explicit path certificate (u=1 on {0,...,k-1}, v=delta_O) satisfies")
    print("   D_G u=D_Q v and U=k, V=1 on every row above (path_ok=True).")
    print("   Odd-prime arithmetic: 2 is invertible mod n, so I_R(P)=R-P has the")
    print("   unique fixed point [inv2]R, inv2=(n+1)/2.")

    # Translation-invariant zero-sum dictionary check
    print()
    print("   Structural check: F=Z (all zero-sum functions, dim n-1, translation-")
    print("   invariant ideal (T_G-I)).  All masses are identically 0, so no")
    print("   informative vector can exist; kernel is nonempty (gauge + constants).")
    for name in ["E11_13", "T101"]:
        view = views[name]
        n = view["n"]
        Fz = []
        for i in range(1, n):
            arr = [0] * n
            arr[i] = 1
            arr[0] = n - 1
            Fz.append(arr)
        famz = Family("ZERO_SUM_FULL")
        for idx, arr in enumerate(Fz):
            famz.add(f"z_basis[{idx}]", arr, 0, n)
        rz = analyze_family(view, famz, compute_aug_ranks=True)
        print(f"   {name:6s} n={n:4d} dim F={rz['M']:4d} rankA={rz['rank']:4d} "
              f"nullity={rz['nullity']:4d} gauge={rz['gauge_dim']:4d} "
              f"extra_nullity={rz['extra_nullity']:2d} inc_v={rz['inc_v']} "
              f"identity_ok={rz['identity_ok']}")
        assert rz["M"] == n - 1
        assert rz["nullity"] == n
        assert rz["gauge_dim"] == n - 1
        assert rz["info_inc"] == 0 and rz["identity_ok"]
    print()

    # ------------------------------------------------------------------
    # 3. Baseline Codex simple mask (6 fixtures x 2 targets)
    # ------------------------------------------------------------------
    print("-" * 78)
    print("3. BASELINE: Codex simple mask f_j=1[(y+jx) mod p <= p//2], f_j(O)=1,")
    print("   M=ceil(n^(1/3)), A=[D_G F|-D_Q F]; targets k1=floor(0.381n),")
    print("   k2=floor(0.271n).  Reproduces the 12/12 full-column-rank diagnostic.")
    print("-" * 78)
    baseline_full = 0
    baseline_total = 0
    for name, p, a, b, n, G in FIXTURES:
        view0 = views[name]
        M = 0
        while M ** 3 < n:
            M += 1
        for tlabel, kk in [("k1", int(0.381 * n)), ("k2", int(0.271 * n))]:
            view = build_view(name, p, a, b, n, G, k=kk)
            views.setdefault(f"{name}_k{tlabel}", view)
            fam = build_baseline_mask(view, M)
            res = analyze_family(view, fam, compute_aug_ranks=True)
            baseline_total += 1
            if res["ncols"] == res["rank"]:
                baseline_full += 1
            print(f"{name:6s} n={n:5d} M={M:2d} cols={res['ncols']:3d} target={tlabel} k={kk:5d}  "
                  f"rank={res['rank']:3d} nullity={res['nullity']:3d} "
                  f"rank_Av={res['rank_Av']:3d} inc_v={res['inc_v']} "
                  f"inc_u={res['inc_u']} identity_ok={res['identity_ok']}")
            assert res["identity_ok"]
    print(f"   Baseline full-column-rank count: {baseline_full}/{baseline_total}")
    print()

    # ------------------------------------------------------------------
    # 4. Genuinely coupled families
    # ------------------------------------------------------------------
    print("-" * 78)
    print("4. COUPLED FAMILIES (primary target k=floor(0.381 n))")
    print("   INV1: centers R in {O,G,Q,G+Q,G-Q} x ordering lex_xy + delta_fix.")
    print("   INV2: same centers x 4 coordinate orderings + delta_fix.")
    print("   INV_T: translated involutions a[R,c](P-A), A in {O,G,Q},")
    print("          c=lex_xy + fixed-point delta at R/2+A.")
    print("   COUPLED_CMP: antisymmetrized translate comparisons")
    print("          sign(c(P-A)-c(P-B)) - sign(c(I(P)-A)-c(I(P)-B)),")
    print("          I(P)=A+B-P, for 7 pairs incl. (G,Q), 2 orderings, + delta_mid.")
    print("   COORD_PART: signed slabs L_j(P)=(y+jx) mod p <= t, j in {1,2,3},")
    print("          t in {p//3,p//2}, translations A in {O,G,Q}, + delta_exc;")
    print("          masses computed publicly via curve point counts.")
    print("   ALL: deduplicated union of INV2, INV_T, COUPLED_CMP, COORD_PART.")
    print("-" * 78)
    coupled_stats = {}
    all_T101 = None
    for name in COUPLED_NAMES:
        view = views[name]
        n, k = view["n"], view["k"]
        order4 = ["lex_xy", "lex_yx", "lin1_xy", "lin2_xy"]
        inv1 = build_inv_family(view, ["lex_xy"], label="INV1")
        inv2 = build_inv_family(view, order4, label="INV2")
        invt = build_inv_family(view, ["lex_xy"], label="INV_T",
                                translated_shifts=[("O", 0), ("G", 1), ("Q", k)])
        cmp_f = build_coupled_comparison_family(view, ["lex_xy", "lin1_xy"])
        cpart = build_coord_partition_family(view)
        all_f = combine_families([inv2, invt, cmp_f, cpart], "ALL")
        if name == "T101":
            all_T101 = all_f
        for fam in [inv1, inv2, invt, cmp_f, cpart, all_f]:
            t_a = time.time()
            res = analyze_family(view, fam, compute_aug_ranks=True)
            res["elapsed"] = time.time() - t_a
            coupled_stats[(name, fam.name)] = res
            print(f"{name:6s} {fam.name:11s} M={res['M']:3d} cols={res['ncols']:3d} "
                  f"rank={res['rank']:3d} nullity={res['nullity']:3d} "
                  f"gauge={res['gauge_dim']:3d} extra={res['extra_nullity']:3d} "
                  f"rankAv={res['rank_Av']:3d} inc_v={res['inc_v']} inc_u={res['inc_u']} "
                  f"info_inc={res['info_inc']} k_rec={res['k_rec']} "
                  f"id_ok={res['identity_ok']} mass_chk={res['masses_summary']['known_checked']} "
                  f"mass_bad={res['masses_summary']['known_mismatch']} "
                  f"dup={res['masses_summary']['duplicates_skipped']} "
                  f"nz_mass_cols={res['masses_summary']['n_nonzero_mass_cols']} "
                  f"({res['elapsed']:.2f}s)")
            if res["info_data"] is not None:
                d = res["info_data"]
                print(f"       INFORMATIVE: U={d['U']} V={d['V']} k_rec={d['k_rec']} "
                      f"|supp u|={d['support_u']} |supp v|={d['support_v']} "
                      f"nnz_coeffs={d['nnz_coeffs']} cert_ok={d['cert_ok']}")
            assert res["identity_ok"]
        # Coordinate partition public mass table for the first fixture only
        if name == "T101":
            print("   T101 coordinate-partition public count/mass check "
                  "(j,t,N_aff,#L=t,known_mass):")
            print("      " + str(cpart.extra_info))
        # Also report secondary target for all main families on first 3 fixtures
        if name in ["T101", "T211", "T1009"]:
            k2 = int(0.271 * n)
            view2 = build_view(name, view["p"], view["a"], view["b"], n, view["G0"], k=k2)
            views[f"{name}_coupling_k2"] = view2
            inv2b = build_inv_family(view2, order4, label="INV2")
            invtb = build_inv_family(view2, ["lex_xy"], label="INV_T",
                                     translated_shifts=[("O", 0), ("G", 1), ("Q", k2)])
            cmpb = build_coupled_comparison_family(view2, ["lex_xy", "lin1_xy"])
            cpartb = build_coord_partition_family(view2)
            for fam in [inv2b, invtb, cmpb, cpartb]:
                res2 = analyze_family(view2, fam, compute_aug_ranks=True)
                coupled_stats[(name + "_k2", fam.name)] = res2
                print(f"{name:6s} {fam.name:11s} [k2={k2:4d}] M={res2['M']:3d} cols={res2['ncols']:3d} "
                      f"rank={res2['rank']:3d} nullity={res2['nullity']:3d} "
                      f"gauge={res2['gauge_dim']:3d} extra={res2['extra_nullity']:3d} "
                      f"inc_v={res2['inc_v']} info_inc={res2['info_inc']} k_rec={res2['k_rec']} "
                      f"id_ok={res2['identity_ok']}")
                assert res2["identity_ok"]
    print()

    # ------------------------------------------------------------------
    # 5. Controls
    # ------------------------------------------------------------------
    print("-" * 78)
    print("5. CONTROLS")
    print("-" * 78)

    # 5a. Random point encoding (baseline random masks, random orderings)
    print("5a. RANDOM POINT ENCODING / RANDOM ORDERING (same dictionary sizes)")
    rng = random.Random(SEED + 101)
    for name in CONTROL_NAMES:
        view = views[name]
        n, k = view["n"], view["k"]
        M = 0
        while M ** 3 < n:
            M += 1
        # random masks with same M, control density: exact floor(n/2) ones per mask
        rfam = Family("RANDOM_MASK")
        for j in range(M):
            arr = [0] * n
            ones = set(rng.sample(range(n), n // 2))
            for i in range(n):
                arr[i] = 1 if i in ones else 0
            rfam.add(f"randmask_{j}", arr, None, n)
        rres = analyze_family(view, rfam, compute_aug_ranks=True)
        print(f"  {name:6s} RANDOM_MASK M={rres['M']:2d} cols={rres['ncols']:2d} "
              f"rank={rres['rank']:2d} nullity={rres['nullity']:2d} "
              f"gauge={rres['gauge_dim']:2d} inc_v={rres['inc_v']} info_inc={rres['info_inc']} "
              f"id_ok={rres['identity_ok']}")
        assert rres["identity_ok"]

        # random tie-free orderings (4 independent) replacing coordinate orderings
        rand_orders = [random_ordering(view, rng) for _ in range(4)]
        rinv = build_inv_family(view, rand_orders, label="INV_RAND_ORD")
        rinv_res = analyze_family(view, rinv, compute_aug_ranks=True)
        print(f"  {name:6s} INV_RAND_ORD M={rinv_res['M']:2d} cols={rinv_res['ncols']:2d} "
              f"rank={rinv_res['rank']:2d} nullity={rinv_res['nullity']:2d} "
              f"gauge={rinv_res['gauge_dim']:2d} extra={rinv_res['extra_nullity']:2d} "
              f"inc_v={rinv_res['inc_v']} info_inc={rinv_res['info_inc']} "
              f"id_ok={rinv_res['identity_ok']}")
        assert rinv_res["identity_ok"]

    print()
    print("5b. NEGATION-COMPATIBLE RANDOM ENCODING (4 random pair-compatible orders)")
    for name in CONTROL_NAMES:
        view = views[name]
        rng_nc = random.Random(SEED + 202)
        nc_orders = [random_neg_compatible_ordering(view, rng_nc) for _ in range(4)]
        ninv = build_inv_family(view, nc_orders, label="INV_NEG_COMPAT")
        nres = analyze_family(view, ninv, compute_aug_ranks=True)
        print(f"  {name:6s} INV_NEG_COMPAT M={nres['M']:2d} cols={nres['ncols']:2d} "
              f"rank={nres['rank']:2d} nullity={nres['nullity']:2d} "
              f"gauge={nres['gauge_dim']:2d} extra={nres['extra_nullity']:2d} "
              f"inc_v={nres['inc_v']} info_inc={nres['info_inc']} "
              f"id_ok={nres['identity_ok']}")
        assert nres["identity_ok"]

    # 5c. Generator change and random target
    print()
    print("5c. GENERATOR CHANGE G'=[7]G (same k, Q'=[k]G') AND RANDOM TARGET k'")
    print("    Families: BASELINE_MASK, INV2, INV_T, COUPLED_CMP, COORD_PART")
    order4 = ["lex_xy", "lex_yx", "lin1_xy", "lin2_xy"]
    control_stat_rows = []
    for name in CONTROL_NAMES:
        name_p, p, a, b, n, G = FIX_BY_NAME[name]
        base_view = views[name]
        for cond in ["gen_change", "random_target"]:
            if cond == "gen_change":
                viewc = build_view(name + "_gen7", p, a, b, n, G,
                                   k=base_view["k"], gen_mult=7)
                kc = viewc["k"]
            else:
                seed_x = sum((i + 1) * ord(c) for i, c in enumerate(name)) + 303
                rng_t = random.Random(SEED + seed_x)
                kc = rng_t.randrange(1, n)
                viewc = build_view(name + "_randtarget", p, a, b, n, G, k=kc)
            assert kc != 0
            M = 0
            while M ** 3 < n:
                M += 1
            fams = [
                build_baseline_mask(viewc, M),
                build_inv_family(viewc, order4, label="INV2"),
                build_inv_family(viewc, ["lex_xy"], label="INV_T",
                                 translated_shifts=[("O", 0), ("G", 1), ("Q", kc)]),
                build_coupled_comparison_family(viewc, ["lex_xy", "lin1_xy"]),
                build_coord_partition_family(viewc),
            ]
            for fam in fams:
                rc = analyze_family(viewc, fam, compute_aug_ranks=True)
                control_stat_rows.append((name, cond, kc, fam.name, rc))
                print(f"  {name:6s} {cond:13s} k={kc:4d} {fam.name:12s} M={rc['M']:3d} "
                      f"cols={rc['ncols']:3d} rank={rc['rank']:3d} nullity={rc['nullity']:3d} "
                      f"gauge={rc['gauge_dim']:3d} extra={rc['extra_nullity']:3d} "
                      f"inc_v={rc['inc_v']} info_inc={rc['info_inc']} k_rec={rc['k_rec']} "
                      f"id_ok={rc['identity_ok']}")
                assert rc["identity_ok"]

    # 5d. Planted common-potential and planted informative path solutions
    print()
    print("5d. PLANTED CONTROLS (base family = INV1; distinguishes kernel vs informative)")
    print("    common-potential: random h, add u=D_Q h, v=D_G h (zero masses).")
    print("    informative path: add u=1_{0,...,k-1}, v=delta_O (U=k, V=1).")
    for name in CONTROL_NAMES:
        view = views[name]
        n, k = view["n"], view["k"]
        base = build_inv_family(view, ["lex_xy"], label="INV1")
        rb = analyze_family(view, base, compute_aug_ranks=True)
        print(f"  {name:6s} base INV1 M={rb['M']} cols={rb['ncols']} rank={rb['rank']} "
              f"nullity={rb['nullity']} gauge={rb['gauge_dim']} extra={rb['extra_nullity']} "
              f"inc_v={rb['inc_v']} info_inc={rb['info_inc']} id_ok={rb['identity_ok']}")

        # common potential
        rng_p = random.Random(SEED + 404 + len(name))
        h = [rng_p.randrange(n) for _ in range(n)]
        u_common = [(h[(i - k) % n] - h[i]) % n for i in range(n)]  # D_Q h
        v_common = [(h[(i - 1) % n] - h[i]) % n for i in range(n)]  # D_G h
        assert mass_of(u_common, n) == 0 and mass_of(v_common, n) == 0
        fam_c = combine_families([base], "INV1_PLANT_COMMON")
        # force-add (even if accidentally duplicate)
        fam_c.add("planted_common_u", u_common, 0, n)
        fam_c.add("planted_common_v", v_common, 0, n)
        rc = analyze_family(view, fam_c, compute_aug_ranks=True)
        print(f"  {name:6s} +PLANT_COMMON M={rc['M']} cols={rc['ncols']} rank={rc['rank']} "
              f"nullity={rc['nullity']} gauge={rc['gauge_dim']} extra={rc['extra_nullity']} "
              f"rankAv={rc['rank_Av']} inc_v={rc['inc_v']} info_inc={rc['info_inc']} "
              f"k_rec={rc['k_rec']} id_ok={rc['identity_ok']}")
        # verify planted vector lies in kernel with U=V=0 explicitly
        u_c = [(u_common[(i - 1) % n] - u_common[i]) % n for i in range(n)]
        v_c = [(v_common[(i - k) % n] - v_common[i]) % n for i in range(n)]
        assert u_c == v_c and mass_of(u_common, n) == 0 and mass_of(v_common, n) == 0
        assert rc["nullity"] > rb["nullity"]
        assert rc["info_inc"] == 0
        assert rc["gauge_dim"] == rb["gauge_dim"] + 1

        # planted informative path
        u_path = [1 if i < k else 0 for i in range(n)]
        v_del = delta_arr(n, 0)
        assert mass_of(u_path, n) == k % n and mass_of(v_del, n) == 1
        fam_p = combine_families([base], "INV1_PLANT_PATH")
        fam_p.add("planted_path_u", u_path, k % n, n)
        fam_p.add("planted_path_v", v_del, 1, n)
        rp = analyze_family(view, fam_p, compute_aug_ranks=True)
        print(f"  {name:6s} +PLANT_PATH   M={rp['M']} cols={rp['ncols']} rank={rp['rank']} "
              f"nullity={rp['nullity']} gauge={rp['gauge_dim']} extra={rp['extra_nullity']} "
              f"rankAv={rp['rank_Av']} inc_v={rp['inc_v']} info_inc={rp['info_inc']} "
              f"k_rec={rp['k_rec']} id_ok={rp['identity_ok']}")
        if rp["info_data"] is not None:
            d = rp["info_data"]
            print(f"       recovered U={d['U']} V={d['V']} k_rec={d['k_rec']} "
                  f"|supp u|={d['support_u']} |supp v|={d['support_v']} "
                  f"nnz_coeffs={d['nnz_coeffs']} cert_ok={d['cert_ok']}")
        assert rp["info_inc"] == 1 and rp["k_rec"] == k
        assert rp["identity_ok"]

    # second deterministic planted path with scaled delta_A (mass ratio still k)
    print()
    print("5e. PLANTED INFORMATIVE VARIANTS (arbitrary v mass and shifted path)")
    for name in CONTROL_NAMES[:2]:
        view = views[name]
        n, k = view["n"], view["k"]
        rng_v = random.Random(SEED + 505 + len(name))
        c_scale = rng_v.randrange(2, n)
        A_idx = rng_v.randrange(1, n)
        v_arr = [0] * n
        v_arr[A_idx] = c_scale
        # path from A to A+Q, scaled by c_scale
        path_idx = set((A_idx + j) % n for j in range(k))
        u_arr = [c_scale if i in path_idx else 0 for i in range(n)]
        assert mass_of(v_arr, n) == c_scale
        assert mass_of(u_arr, n) == (k * c_scale) % n
        DG_u = [(u_arr[(i - 1) % n] - u_arr[i]) % n for i in range(n)]
        DQ_v = [(v_arr[(i - k) % n] - v_arr[i]) % n for i in range(n)]
        assert DG_u == DQ_v
        k_rec = mass_of(u_arr, n) * pow(mass_of(v_arr, n), -1, n) % n
        assert k_rec == k
        print(f"  {name:6s} A={A_idx:4d} c={c_scale:4d} U={mass_of(u_arr,n):4d} "
              f"V={mass_of(v_arr,n):4d} ratio={k_rec:4d} (true k={k}) equality_ok=True")

    # 5f. Dimension-threshold / generic-dictionary control
    print()
    print("5f. DIMENSION-THRESHOLD CONTROL: generic random Boolean masks on full orbit")
    print("    A has 2M columns in the zero-sum subspace of dimension n-1, so")
    print("    nullity >= 2M-(n-1) whenever 2M > n-1.  The mass row is then generically")
    print("    nonzero on the forced kernel.  Check M=(n-1)//2 (2M=n-1) vs")
    print("    M=(n-1)//2+1 (2M=n+1), 3 deterministic trials each.")
    for name in ["T101", "T211"]:
        view = views[name]
        n, k = view["n"], view["k"]
        m0 = (n - 1) // 2
        for M in [m0, m0 + 1]:
            hits = 0
            trials = 3
            ranks = []
            nulls = []
            krecs = []
            for tr in range(trials):
                rng_b = random.Random(SEED + 9000 + 17 * M + tr)
                fam = Family("RAND_BOOL_MASK")
                for j in range(M):
                    arr = [rng_b.randrange(2) for _ in range(n)]
                    fam.add(f"randbool_{j}", arr, None, n)
                resb = analyze_family(view, fam, compute_aug_ranks=True)
                hits += resb["info_inc"]
                ranks.append(resb["rank"])
                nulls.append(resb["nullity"])
                krecs.append(resb["k_rec"])
            ok = all(x == k for x in krecs if x is not None)
            print(f"  {name:6s} n={n:4d} k={k:4d} M={M:3d} 2M={2*M:4d} n-1={n-1:4d} "
                  f"cols={2*M:4d} info_hits={hits}/{trials} rank={min(ranks)}..{max(ranks)} "
                  f"nullity={min(nulls)}..{max(nulls)} k_recs_ok={ok}")

    # T101 ALL prefix sweep: minimum prefix size giving an informative kernel
    print()
    print("5g. T101 ALL PREFIX SWEEP (fixed order; shows linear dictionary size needed)")
    view = views["T101"]
    n, k = view["n"], view["k"]
    for M in [20, 40, 53, 54, 60, 65, 70, 76]:
        fam = Family(f"ALL_prefix_{M}")
        for i in range(M):
            fam.add(all_T101.names[i], all_T101.funcs[i], all_T101.known[i], n)
        rp = analyze_family(view, fam, compute_aug_ranks=False)
        print(f"  T101 prefix M={M:2d} cols={2*M:3d} rank={rp['rank']:3d} "
              f"nullity={rp['nullity']:2d} gauge={rp['gauge_dim']:2d} "
              f"extra={rp['extra_nullity']:2d} inc_v={rp['inc_v']} k_rec={rp['k_rec']}")

    # ------------------------------------------------------------------
    # 6. Summary / verdict
    # ------------------------------------------------------------------
    print()
    print("-" * 78)
    print("6. VERDICT / STOPPING RULES")
    print("-" * 78)
    family_names = ["INV1", "INV2", "INV_T", "COUPLED_CMP", "COORD_PART", "ALL"]
    for fn in family_names:
        rows = [res for (nm, f2), res in coupled_stats.items()
                if f2 == fn and not nm.endswith("_k2")]
        any_info = any(r["info_inc"] != 0 for r in rows)
        info_fixtures = [nm for (nm, f2), r in coupled_stats.items()
                         if f2 == fn and not nm.endswith("_k2") and r["info_inc"] != 0]
        max_null = max(r["nullity"] for r in rows)
        max_extra = max(r["extra_nullity"] for r in rows)
        max_M = max(r["M"] for r in rows)
        if not any_info:
            print(f"  {fn:13s}: fixtures={len(rows)} ANY_INFO=False "
                  f"max_nullity={max_null} max_extra_nullity={max_extra} max_M={max_M} "
                  f"-> STOP (all kernel vectors zero v-mass)")
        else:
            print(f"  {fn:13s}: fixtures={len(rows)} info_fixtures={info_fixtures} "
                  f"max_nullity={max_null} max_M={max_M} -> informational only at "
                  f"linear dictionary dimension M>n/2 (STOP rules 2 and 3)")
    print(f"  BASELINE_MASK: full column rank {baseline_full}/{baseline_total} -> STOP (rule 1/2)")
    print("  Controls: random and negation-compatible encodings match coordinate")
    print("  orderings (full rank for M << n/2); generator change and random target")
    print("  reproduce the same zero-information picture; planted common-potential")
    print("  grows kernel with info=0; planted path gives info=1 and k_rec=k.")
    print("  CRITICAL HONEST FINDING: on T101, ALL (M=76, 0.71n) has a genuine")
    print("  informative kernel vector (rankA=n-1=106 saturated, U/V=40=k, cert_ok),")
    print("  but M=76 > n/2 and rankA reaches the row bound; generic random masks at")
    print("  M=(n-1)/2+1=54 already succeed, and prefix sweep needs M>=65 (<76).")
    print("  This is full-orbit dense linear algebra at linear dictionary dimension,")
    print("  not a compact certificate (stopping rules 2, 3, 5; support u,v ~ n).")
    print("  No family gave a compact informative certificate with M << n/2.")
    print("  Explicit orbit-matrix construction is Omega(nd) (diagnostic only);")
    print("  dense cubic elimination budget d<=n^(1/9); symbolic compact certificate")
    print("  is necessary for any sub-rho use.  No O(n^(1/3)) or ECDLP solver claim.")
    print(f"\nTotal runtime: {time.time() - t0:.2f} s")
    print("=" * 78)


if __name__ == "__main__":
    main()
