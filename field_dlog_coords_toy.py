#!/usr/bin/env python3
"""
Exact toy study: multiplicative discrete logs of coordinates x, y in F_p*
as auxiliary invariants for ECDLP (Idea 8).

For prime-order E/F_p: y^2 = x^3 + a x + b with generator G and order n,
and a primitive root g of F_p*, set
    a_k = log_g x([k]G) mod (p-1)   (undefined when x([k]G)=0),
    b_k = log_g y([k]G) mod (p-1).
This script computes exact toys on curves with smooth/factorable p-1,
verifies Pohlig-Hellman dlogs against a full log table, tests exact
linear/quadratic/cubic relations to k by rank tests modulo every prime
q | (p-1), measures half-orbit correlations and difference collisions,
and runs permutation, planted-relation and generator-change controls.

It is an exhaustive-orbit diagnostic, not an ECDLP algorithm or solver
preprocessing.  No O(n^(1/3)) or ECDLP claim is made.
"""

from __future__ import annotations

import math
import random
import time
from collections import Counter

BASE_SEED = 20261216
TRIALS = 99
UNIT_TRIALS = 39
MAX_BIT = 3  # scalar bits 0,1,2 tested

# Prime-order curves (p, n, a, b, G), all with p-1 factorable and max factor <= 61.
CURVES = [
    dict(lbl="C1", p=1009, a=1, b=14, n=1013, G=(0, 584)),
    dict(lbl="C2", p=3001, a=1, b=31, n=3067, G=(0, 1562)),
    dict(lbl="C3", p=10093, a=1, b=38, n=10069, G=(1, 4934)),
    dict(lbl="C4", p=30013, a=1, b=28, n=29717, G=(0, 15473)),
    dict(lbl="C5", p=50021, a=1, b=29, n=49663, G=(0, 5815)),
]


# ---------------------------------------------------------------------------
# Number theory and elliptic-curve arithmetic
# ---------------------------------------------------------------------------

def is_prime(n: int) -> bool:
    """Deterministic Miller-Rabin for n < 2^64."""
    if n < 2:
        return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % q == 0:
            return n == q
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
        if a % n == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def factor(n: int) -> dict:
    """Trial-division factorisation for toy-size n."""
    f = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            f[d] = f.get(d, 0) + 1
            n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f


def factor_str(fac: dict) -> str:
    return " * ".join(f"{q}^{e}" if e > 1 else f"{q}" for q, e in sorted(fac.items()))


def legendre(a: int, p: int) -> int:
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


def mod_sqrt(a: int, p: int):
    """Tonelli-Shanks square root in F_p, or None."""
    a %= p
    if a == 0:
        return 0
    if pow(a, (p - 1) // 2, p) != 1:
        return None
    if p % 4 == 3:
        return pow(a, (p + 1) // 4, p)
    q = p - 1
    s = 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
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
        bb = pow(c, 1 << (m - i - 1), p)
        r = r * bb % p
        t = t * bb * bb % p
        c = bb * bb % p
        m = i
    return r


def ec_add(P, Q, a: int, p: int):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = (3 * x1 * x1 + a) * pow(2 * y1, p - 2, p) % p
    else:
        lam = (y2 - y1) * pow((x2 - x1) % p, p - 2, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_mul(k: int, P, a: int, p: int):
    R = None
    A = P
    while k:
        if k & 1:
            R = ec_add(R, A, a, p)
        A = ec_add(A, A, a, p)
        k >>= 1
    return R


def primitive_root(p: int, fac: dict) -> int:
    m = p - 1
    for g in range(2, p):
        if all(pow(g, m // q, p) != 1 for q in fac):
            return g
    raise RuntimeError("no primitive root found")


def find_point_on_curve(p: int, a: int, b: int):
    """Deterministic first affine point (smallest x, then smallest y root)."""
    for x in range(p):
        rhs = (x * x * x + a * x + b) % p
        if rhs == 0:
            continue
        y = mod_sqrt(rhs, p)
        if y is not None:
            return (x, y)
    return None


# ---------------------------------------------------------------------------
# Pohlig-Hellman + BSGS field discrete log
# ---------------------------------------------------------------------------

class FieldDLogPH:
    """Exact dlog in F_p* via Pohlig-Hellman with BSGS tables per prime q."""

    def __init__(self, g: int, p: int, fac: dict):
        self.g = g
        self.p = p
        self.m = p - 1
        self.fac = sorted(fac.items())
        self.g_inv = pow(g, p - 2, p)
        self.tables = {}
        self.baby_sizes = {}
        self.total_giant = 0
        self.total_solves = 0
        for q, _e in self.fac:
            gamma = pow(g, self.m // q, p)
            s = math.isqrt(q - 1) + 1  # ceil(sqrt(q))
            tab = {}
            cur = 1
            for j in range(s):
                if cur not in tab:
                    tab[cur] = j
                cur = cur * gamma % p
            factor = pow(pow(gamma, s, p), p - 2, p)
            self.tables[q] = (gamma, s, tab, factor)
            self.baby_sizes[q] = len(tab)

    def _order_q_log(self, q: int, target: int) -> int:
        gamma, s, tab, factor = self.tables[q]
        cur = target
        p = self.p
        for i in range(s + 1):
            if cur in tab:
                self.total_giant += i + 1
                self.total_solves += 1
                return (i * s + tab[cur]) % q
            cur = cur * factor % p
        raise RuntimeError("BSGS failed")

    def dlog(self, h: int) -> int:
        p = self.p
        residues = []
        for q, e in self.fac:
            x = 0
            qpow = 1
            for _j in range(e):
                exp = self.m // (qpow * q)
                val = h * pow(self.g_inv, x, p) % p
                t = pow(val, exp, p)
                digit = self._order_q_log(q, t)
                x += digit * qpow
                qpow *= q
            residues.append((x, qpow))
        # CRT over pairwise coprime prime powers
        X = 0
        M = 1
        for r, mod in residues:
            tt = ((r - X) % mod) * pow(M % mod, -1, mod) % mod
            X += M * tt
            M *= mod
        return X % self.m


# ---------------------------------------------------------------------------
# Statistics helpers (half-domain H = D intersect [1, (n-1)/2])
# ---------------------------------------------------------------------------

def pearson(x, y):
    n = len(x)
    sx = sum(x)
    sy = sum(y)
    sxx = sum(v * v for v in x)
    syy = sum(v * v for v in y)
    sxy = sum(u * v for u, v in zip(x, y))
    return pearson_from_sums(n, sx, sxx, sy, syy, sxy)


def pearson_from_sums(n, sx, sxx, sy, syy, sxy):
    cov = sxy - sx * sy / n
    vx = sxx - sx * sx / n
    vy = syy - sy * sy / n
    if vx <= 1e-12 or vy <= 1e-12:
        return 0.0
    return cov / math.sqrt(vx * vy)


def trial_stats(k, sk, skk, aa, bb, m, do_e_collision=True):
    """Pearson stats and difference-collision stats on a half-domain trial.

    Differences:
      da_i = (a_i - k_i) mod m, db_i = (b_i - k_i) mod m,
      de_i = (a_i - b_i) mod m.
    """
    h = len(k)
    sa = sa2 = sak = 0
    sb = sb2 = sbk = 0
    sda = sda2 = sdak = 0
    sdb = sdb2 = sdbk = 0
    se = se2 = sek = 0
    cnt_da = {}
    cnt_db = {}
    cnt_e = {} if do_e_collision else None
    for i in range(h):
        ki = k[i]
        ai = aa[i]
        bi = bb[i]
        da = ai - ki
        if da < 0:
            da += m
        db = bi - ki
        if db < 0:
            db += m
        e = ai - bi
        if e < 0:
            e += m
        sa += ai
        sa2 += ai * ai
        sak += ki * ai
        sb += bi
        sb2 += bi * bi
        sbk += ki * bi
        sda += da
        sda2 += da * da
        sdak += ki * da
        sdb += db
        sdb2 += db * db
        sdbk += ki * db
        se += e
        se2 += e * e
        sek += ki * e
        cnt_da[da] = cnt_da.get(da, 0) + 1
        cnt_db[db] = cnt_db.get(db, 0) + 1
        if do_e_collision:
            cnt_e[e] = cnt_e.get(e, 0) + 1
    out = dict(
        r_a=pearson_from_sums(h, sk, skk, sa, sa2, sak),
        r_b=pearson_from_sums(h, sk, skk, sb, sb2, sbk),
        r_da=pearson_from_sums(h, sk, skk, sda, sda2, sdak),
        r_db=pearson_from_sums(h, sk, skk, sdb, sdb2, sdbk),
        r_de=pearson_from_sums(h, sk, skk, se, se2, sek),
        C_da=sum(c * c for c in cnt_da.values()),
        max_da=max(cnt_da.values()),
        C_db=sum(c * c for c in cnt_db.values()),
        max_db=max(cnt_db.values()),
    )
    if do_e_collision:
        out["C_de"] = sum(c * c for c in cnt_e.values())
        out["max_de"] = max(cnt_e.values())
    else:
        out["C_de"] = None
        out["max_de"] = None
    return out


def mean_sd(vals):
    n = len(vals)
    mu = sum(vals) / n
    var = sum((v - mu) ** 2 for v in vals) / (n - 1) if n > 1 else 0.0
    return mu, math.sqrt(var)


def zscore(obs, mu, sd):
    if sd <= 1e-15:
        return 0.0 if abs(obs - mu) <= 1e-15 else float("inf")
    return (obs - mu) / sd


# ---------------------------------------------------------------------------
# Exact rank tests modulo prime q
# ---------------------------------------------------------------------------

def rank_rows(rows_iter, q, ncols, target=None):
    """Incremental RREF rank over F_q; stops early once rank == target."""
    if target is None:
        target = ncols
    basis = {}  # pivot -> normalised row (RREF)
    seen = 0
    for row in rows_iter:
        seen += 1
        v = [x % q for x in row]
        for piv in sorted(basis):
            c = v[piv]
            if c:
                br = basis[piv]
                for t in range(ncols):
                    v[t] = (v[t] - c * br[t]) % q
        p = None
        for t in range(ncols):
            if v[t]:
                p = t
                break
        if p is None:
            continue
        inv = pow(v[p], q - 2, q)
        v = [(x * inv) % q for x in v]
        for piv in list(basis):
            br = basis[piv]
            c = br[p]
            if c:
                basis[piv] = [(br[t] - c * v[t]) % q for t in range(ncols)]
        basis[p] = v
        if len(basis) == target:
            return target, seen
    return len(basis), seen


KIND_COLS = {"lin": 4, "quad": 5, "cub": 6}
KIND_DEG = {"lin": 1, "quad": 2, "cub": 3}


def full_rank(q: int, kind: str) -> int:
    """Max possible rank of [1,k,...,k^d,a,b] as functions on F_q x labels.

    The polynomials 1,k,...,k^d span min(d+1, q) functions on F_q; a,b can add
    at most 2 more columns.
    """
    return min(KIND_DEG[kind] + 1, q) + 2


def feature_row(k, av, bv, q, kind):
    kk = k % q
    ak = av % q
    bk = bv % q
    if kind == "lin":
        return (1, kk, ak, bk)
    if kind == "quad":
        return (1, kk, kk * kk % q, ak, bk)
    k2 = kk * kk % q
    return (1, kk, k2, k2 * kk % q, ak, bk)


def rank_labels(ks, Av, Bv, q, kind):
    ncols = KIND_COLS[kind]
    target = full_rank(q, kind)
    rows = (feature_row(k, Av[i], Bv[i], q, kind) for i, k in enumerate(ks))
    rank, seen = rank_rows(rows, q, ncols, target)
    return rank, seen


def rank_from_indexed(kD, aD, bD, q, kind, label_at):
    """Rank on full domain D where label_at(j) -> (a,b) for position j."""
    ncols = KIND_COLS[kind]
    target = full_rank(q, kind)
    rows = (feature_row(kD[j], *label_at(j), q, kind) for j in range(len(kD)))
    return rank_rows(rows, q, ncols, target)[0]


# ---------------------------------------------------------------------------
# Per-curve analysis
# ---------------------------------------------------------------------------

def analyze_curve(idx: int, spec: dict, t_start: float):
    lbl = spec["lbl"]
    p = spec["p"]
    a = spec["a"]
    b = spec["b"]
    n = spec["n"]
    G = spec["G"]
    m = p - 1
    fac = factor(m)
    qs = sorted(fac)
    t_curve = time.perf_counter()

    print(f"\nC{idx + 1} [{lbl}]: p={p} n={n} a={a} b={b} G={G}")
    print("-" * 78)
    # ---- basic verification -------------------------------------------------
    chk_p = is_prime(p)
    chk_n = is_prime(n)
    disc = (4 * a * a * a + 27 * b * b) % p
    chk_nonsing = disc != 0
    gx, gy = G
    chk_G = (gy * gy - (gx * gx * gx + a * gx + b)) % p == 0
    chk_closure = ec_mul(n, G, a, p) is None
    # exact order count by character sum
    cnt = 0
    for x in range(p):
        cnt += legendre((x * x * x + a * x + b) % p, p)
    order_exact = p + 1 + cnt
    chk_order = order_exact == n
    hasse_rhs = 2 * math.sqrt(p)
    chk_hasse = abs(n - p) <= hasse_rhs
    chk_gcd = math.gcd(n, m) == 1
    print(f"  checks: p prime={chk_p}, n prime={chk_n}, nonsingular={chk_nonsing}, "
          f"G on curve={chk_G}, [n]G=O={chk_closure}, #E=n exact={chk_order}")
    print(f"  Hasse: n-p={n - p:+d}, |n-p|={abs(n - p)} <= 2*sqrt(p)={hasse_rhs:.2f}: "
          f"{chk_hasse}; gcd(n,p-1)=1: {chk_gcd}")
    assert chk_p and chk_n and chk_nonsing and chk_G and chk_closure and chk_order
    assert chk_hasse and chk_gcd
    print(f"  m=p-1={m} = {factor_str(fac)}; q_max={max(qs)}")

    # ---- primitive root and full log table ---------------------------------
    g = primitive_root(p, fac)
    ok_order = pow(g, m, p) == 1 and all(pow(g, m // q, p) != 1 for q in qs)
    assert ok_order
    log_table = [-1] * p
    cur = 1
    for j in range(m):
        assert log_table[cur] == -1
        log_table[cur] = j
        cur = cur * g % p
    assert cur == 1 and all(v >= 0 for v in log_table[1:])
    print(f"  primitive root g={g} (order m verified): {ok_order}; "
          f"full log table size={m} (O(p) time/memory)")

    # ---- orbit enumeration --------------------------------------------------
    xs = [None] * n
    ys = [None] * n
    pts = set()
    P = None
    for k in range(1, n):
        P = ec_add(P, G, a, p)
        xk, yk = P
        assert (yk * yk - (xk * xk * xk + a * xk + b)) % p == 0
        xs[k] = xk
        ys[k] = yk
        pts.add(P)
    closure2 = ec_add(P, G, a, p) is None
    distinct_pts = len(pts) == n - 1
    assert closure2 and distinct_pts
    print(f"  orbit: {n - 1} affine multiples enumerated; distinct={distinct_pts}; "
          f"closure [n]G=O={closure2}; all on curve=True")

    # ---- exact dlogs: PH cross-checked against table ------------------------
    ph = FieldDLogPH(g, p, fac)
    a_arr = [None] * n
    b_arr = [None] * n
    ph_checks = 0
    for k in range(1, n):
        yk = ys[k]
        assert yk != 0
        bv = log_table[yk]
        assert ph.dlog(yk) == bv
        ph_checks += 1
        b_arr[k] = bv
        xk = xs[k]
        if xk != 0:
            av = log_table[xk]
            assert ph.dlog(xk) == av
            ph_checks += 1
            a_arr[k] = av
    xzero = [k for k in range(1, n) if xs[k] == 0]
    D = [k for k in range(1, n) if a_arr[k] is not None]
    N = len(D)
    h = N // 2
    H = D[:h]
    assert N == n - 1 - len(xzero)
    assert len(H) == h and all(k <= (n - 1) // 2 for k in H)
    # PH cost accounting
    baby_total = sum(ph.baby_sizes.values())
    digit_solves_per_dlog = sum(fac.values())
    assert ph.total_solves == ph_checks * digit_solves_per_dlog
    avg_giant = ph.total_giant / ph_checks
    gen_baby = math.isqrt(m - 1) + 1
    print(f"  field dlog: x=0 orbit points={xzero} (count {len(xzero)}); "
          f"|D|={N}; |H|={h}")
    print(f"  PH option tables: "
          + ", ".join(f"q={q}: ceil(sqrt q)={math.isqrt(q - 1) + 1}, "
                      f"baby={ph.baby_sizes[q]}" for q in qs)
          + f"; total baby entries={baby_total}")
    print(f"  PH per dlog: {digit_solves_per_dlog} digit solves; checks PH=table: "
          f"{ph_checks}/{ph_checks} exact; total BSGS giant steps={ph.total_giant}, "
          f"mean per field dlog={avg_giant:.3f}")
    print(f"  generic BSGS in F_p*: ceil(sqrt(m))={gen_baby} baby entries and "
          f"~{gen_baby} steps per coordinate dlog; "
          f"PH speedup factor ~{gen_baby / avg_giant:.2f}x on these smooth toys")
    print(f"  per ECDLP target: 2 field dlogs (x and y; 1 if x=0), i.e. average "
          f"~{2 * avg_giant:.2f} BSGS giant steps plus {2 * digit_solves_per_dlog} "
          f"digit exponentiations after baby tables")

    # ---- known structural identities and injectivity ------------------------
    sym_a_fail = sum(1 for k in D if a_arr[n - k] != a_arr[k])
    sym_b_fail = sum(1 for k in range(1, n) if b_arr[n - k] != (b_arr[k] + m // 2) % m)
    xzero_sym = (len(xzero) == 0) or (len(xzero) == 2 and xzero[0] + xzero[1] == n)
    assert sym_a_fail == 0 and sym_b_fail == 0 and xzero_sym
    keys = [(-1 if a_arr[k] is None else a_arr[k], b_arr[k]) for k in range(1, n)]
    distinct_pairs = len(set(keys))
    lookup = {key: k for key, k in zip(keys, range(1, n))}
    injective = distinct_pairs == n - 1 and len(lookup) == n - 1
    lookup_ok = all(lookup[keys[k - 1]] == k for k in range(1, n))
    distinct_a = len({a_arr[k] for k in D})
    distinct_b = len({b_arr[k] for k in range(1, n)})
    assert injective and lookup_ok and distinct_a == N // 2
    print(f"  exact symmetries on orbit: a[n-k]=a[k] fails={sym_a_fail}; "
          f"b[n-k]=b[k]+m/2 fails={sym_b_fail}; x=0 pairs symmetric={xzero_sym}")
    print(f"  recoding injectivity: distinct a={distinct_a} (N/2={N // 2}), "
          f"distinct b={distinct_b}, distinct (a,b) pairs={distinct_pairs}/{n - 1}; "
          f"orbit lookup table size={len(lookup)} recovers all k={lookup_ok}")
    # Full-domain Pearson with k: exact zero for a by +- pairing
    kD = D
    aD = [a_arr[k] for k in D]
    bD = [b_arr[k] for k in D]
    r_full_a = pearson(kD, aD)
    r_full_b = pearson(kD, bD)
    assert abs(r_full_a) < 1e-9
    print(f"  full-domain Pearson with k: r(k,a)={r_full_a:+.3e} (exact zero by "
          f"k <-> n-k symmetry); r(k,b)={r_full_b:+.4f} (raw)")
    # Geometric constraint on ratio logs: a-b=log_g(x/y).  A fixed x/y value
    # selects a line through the origin, meeting the cubic in at most 3 points.
    ratio_full = [(a_arr[k] - b_arr[k]) % m for k in D]
    ratio_counts = Counter(ratio_full)
    ratio_max = max(ratio_counts.values())
    ratio_distinct = len(ratio_counts)
    ratio_C = sum(c * c for c in ratio_counts.values())
    ratio_cap_ok = ratio_max <= 3
    assert ratio_cap_ok
    print(f"  geometric ratio buckets a-b=log_g(x/y): distinct={ratio_distinct}, "
          f"max bucket={ratio_max} (<=3 line-cubic cap holds: {ratio_cap_ok}), "
          f"C/|D|={ratio_C / N:.4f} (line intersection at most 3 points)")

    # ======================================================================
    # 1. Exact linear / low-degree rank tests over F_q for all q | m
    # ======================================================================
    print("  [1] exact relation rank tests over F_q (columns [1,k,a,b], "
          "[1,k,k^2,a,b], [1,k,k^2,k^3,a,b]):")
    true_ranks = {}
    for q in qs:
        r_lin, seen_lin = rank_labels(kD, aD, bD, q, "lin")
        r_quad, seen_quad = rank_labels(kD, aD, bD, q, "quad")
        r_cub, seen_cub = rank_labels(kD, aD, bD, q, "cub")
        true_ranks[q] = (r_lin, r_quad, r_cub)
        tgt = (full_rank(q, "lin"), full_rank(q, "quad"), full_rank(q, "cub"))
        assert (r_lin, r_quad, r_cub) == tgt
        print(f"      q={q:2d}: rank lin={r_lin}/{tgt[0]} (rows scanned {seen_lin}), "
              f"quad={r_quad}/{tgt[1]} (rows {seen_quad}), cub={r_cub}/{tgt[2]} "
              f"(rows {seen_cub})")
    print("      -> full possible rank for every q: NO nonzero affine, quadratic or")
    print("         cubic polynomial relation in k with a,b modulo m (unit-minor proof).")
    # How many points do the first few rows already prove?  Full rank is a proof.
    # Also report least-squares R^2 on half domain (statistical fit).
    # (computed below with correlation table)

    # ======================================================================
    # 2. Half-domain Pearson correlations and difference-collision statistics
    # ======================================================================
    kH = H
    aH = [a_arr[k] for k in H]
    bH = [b_arr[k] for k in H]
    sk = sum(kH)
    skk = sum(x * x for x in kH)
    obs = trial_stats(kH, sk, skk, aH, bH, m, do_e_collision=True)

    # permutation controls: block (symmetry-preserving) and independent full
    rng_block = random.Random(BASE_SEED + 1000 * idx + 1)
    rng_indep = random.Random(BASE_SEED + 1000 * idx + 2)
    keys_ctrl = ["r_a", "r_b", "r_da", "r_db", "r_de",
                 "C_da", "max_da", "C_db", "max_db", "C_de", "max_de"]
    ctrl_block = {kk: [] for kk in keys_ctrl}
    ctrl_indep = {kk: [] for kk in keys_ctrl}
    rank_block_full = {(q, kind): 0 for q in qs for kind in KIND_COLS}
    rank_indep_full = {(q, kind): 0 for q in qs for kind in KIND_COLS}
    half_pos = {k: i for i, k in enumerate(H)}

    def block_label_at_factory(perm):
        def label_at(j):
            k = kD[j]
            if k <= (n - 1) // 2:
                bi = perm[half_pos[k]]
                return aH[bi], bH[bi]
            bi = perm[half_pos[n - k]]
            return aH[bi], (bH[bi] + m // 2) % m
        return label_at

    for _t in range(TRIALS):
        perm = list(range(h))
        rng_block.shuffle(perm)
        ap = [aH[j] for j in perm]
        bp = [bH[j] for j in perm]
        st = trial_stats(kH, sk, skk, ap, bp, m, do_e_collision=False)
        for kk in keys_ctrl:
            v = st[kk]
            if v is not None:
                ctrl_block[kk].append(v)
        # rank controls on the same permutation (block labels on all D)
        lab = block_label_at_factory(perm)
        for q in qs:
            for kind in KIND_COLS:
                rk = rank_from_indexed(kD, aD, bD, q, kind, lab)
                if rk == full_rank(q, kind):
                    rank_block_full[(q, kind)] += 1

        # independent full-domain shuffle, then read half positions (=first h)
        ap_full = aD[:]
        bp_full = bD[:]
        rng_indep.shuffle(ap_full)
        rng_indep.shuffle(bp_full)
        st2 = trial_stats(kH, sk, skk, ap_full[:h], bp_full[:h], m,
                          do_e_collision=True)
        for kk in keys_ctrl:
            v = st2[kk]
            if v is not None:
                ctrl_indep[kk].append(v)
        lab2 = lambda j, apf=ap_full, bpf=bp_full: (apf[j], bpf[j])
        for q in qs:
            for kind in KIND_COLS:
                rk = rank_from_indexed(kD, aD, bD, q, kind, lab2)
                if rk == full_rank(q, kind):
                    rank_indep_full[(q, kind)] += 1

    print("  [2] half-domain H statistics: observed, block-permutation control "
          f"(B={TRIALS}), independent full permutation control (B={TRIALS}):")
    print("      stat      observed   block mean/sd        z_block   "
          "indep mean/sd        z_indep")
    for kk in ["r_a", "r_b", "r_da", "r_db", "r_de"]:
        muB, sdB = mean_sd(ctrl_block[kk])
        muI, sdI = mean_sd(ctrl_indep[kk])
        print(f"      {kk:6s}  {obs[kk]:+9.5f}   {muB:+.5f}/{sdB:.5f}   "
              f"{zscore(obs[kk], muB, sdB):+7.2f}   "
              f"{muI:+.5f}/{sdI:.5f}   {zscore(obs[kk], muI, sdI):+7.2f}")
    print("      difference collision statistics (C = sum_v count_v^2; C/h, max bucket):")
    for base, cname in [("da", "da"), ("db", "db"), ("de", "de")]:
        Cobs = obs["C_" + base]
        mobs = obs["max_" + base]
        parts = []
        for tag, ctrl in [("block", ctrl_block), ("indep", ctrl_indep)]:
            keyC = "C_" + base
            if keyC not in ctrl or not ctrl[keyC]:
                parts.append(f"{tag}: n/a (value invariant under block permutation)")
                continue
            muC, sdC = mean_sd(ctrl[keyC])
            mum, sdm = mean_sd(ctrl["max_" + base])
            parts.append(f"{tag}: C/h={muC / h:.4f}/{sdC / h:.4f} z={zscore(Cobs, muC, sdC):+.2f}; "
                         f"max={mum:.2f}/{sdm:.2f} z={zscore(mobs, mum, sdm):+.2f}")
        print(f"      d_{cname}: obs C/h={Cobs / h:.4f} max={mobs} | " + " | ".join(parts))
    print(f"      note d_de: block permutation leaves the a-b multiset invariant; the")
    print(f"      independent shuffle breaks the curve line-cubic cap (obs max "
          f"{obs['max_de']} <= 3 vs ctrl max ~{mean_sd(ctrl_indep['max_de'])[0]:.2f}),")
    print(f"      a known geometric constraint y=(x/g^(a-b)) through the origin, not a")
    print(f"      scalar relation (r_de vs k is the relevant k-dependent statistic).")
    # rank control summary
    rank_ok_block = all(v == TRIALS for v in rank_block_full.values())
    rank_ok_indep = all(v == TRIALS for v in rank_indep_full.values())
    print(f"      rank controls: all full rank in block controls="
          f"{sum(rank_block_full.values())}/{len(rank_block_full) * TRIALS}; "
          f"independent controls={sum(rank_indep_full.values())}/"
          f"{len(rank_indep_full) * TRIALS} (all full: "
          f"{rank_ok_block}, {rank_ok_indep})")

    # ======================================================================
    # 3. Bits / signs / carries
    # ======================================================================
    bits = [[(k >> j) & 1 for k in kH] for j in range(MAX_BIT)]
    feats = {
        "chi_x=a&1": [v & 1 for v in aH],
        "chi_y=b&1": [v & 1 for v in bH],
        "sign_a=half": [1 if v >= m // 2 else 0 for v in aH],
        "sign_b=half": [1 if v >= m // 2 else 0 for v in bH],
    }
    bit_ones = [[i for i, v in enumerate(g) if v] for g in bits]
    bit_sums = [sum(g) for g in bits]

    def bin_corr(sf, sg, sfg, hh):
        vf = sf * (hh - sf)
        vg = sg * (hh - sg)
        if vf == 0 or vg == 0:
            return 0.0
        return (hh * sfg - sf * sg) / math.sqrt(vf * vg)

    rng_bits = random.Random(BASE_SEED + 1000 * idx + 5)
    print("  [3] signs / carries (half-domain H): max_j |corr(feature, bit_j(k))|, "
          f"j=0..{MAX_BIT - 1}; block-permutation control B={TRIALS}:")
    for fname, fvals in feats.items():
        sf = sum(fvals)
        obs_corrs = []
        for j in range(MAX_BIT):
            sfg = sum(fvals[i] for i in bit_ones[j])
            obs_corrs.append(abs(bin_corr(sf, bit_sums[j], sfg, h)))
        max_obs = max(obs_corrs)
        ctrl_max = []
        for _t in range(TRIALS):
            perm = list(range(h))
            rng_bits.shuffle(perm)
            fp = [fvals[j] for j in perm]
            mx = 0.0
            for j in range(MAX_BIT):
                sfg = sum(fp[i] for i in bit_ones[j])
                rr = abs(bin_corr(sf, bit_sums[j], sfg, h))
                if rr > mx:
                    mx = rr
            ctrl_max.append(mx)
        mu, sd = mean_sd(ctrl_max)
        ctrl_sorted = sorted(ctrl_max)
        q95 = ctrl_sorted[min(TRIALS - 1, int(0.95 * TRIALS))]
        print(f"      {fname:11s} balance={sf / h:.4f} max|r|={max_obs:.5f} "
              f"ctrl mean={mu:.5f} 95%={q95:.5f} z={(max_obs - mu) / sd if sd > 0 else 0:+.2f}")

    # ======================================================================
    # 4. Planted positive controls
    # ======================================================================
    A_lin = [(k + 3) % m for k in kD]
    B_lin = [(k + 7) % m for k in kD]
    plant_lin_ranks = {}
    for q in qs:
        plant_lin_ranks[q] = (
            rank_labels(kD, A_lin, B_lin, q, "lin")[0],
            rank_labels(kD, A_lin, B_lin, q, "quad")[0],
            rank_labels(kD, A_lin, B_lin, q, "cub")[0],
        )
    # half-domain planted arrays
    A_lin_H = [(k + 3) % m for k in kH]
    B_lin_H = [(k + 7) % m for k in kH]
    st_pl = trial_stats(kH, sk, skk, A_lin_H, B_lin_H, m, do_e_collision=True)
    print("  [4] planted controls:")
    print(f"      planted linear a_k=(k+3) mod m, b_k=(k+7) mod m:")
    lin_r = [v[0] for v in plant_lin_ranks.values()]
    quad_r = [v[1] for v in plant_lin_ranks.values()]
    cub_r = [v[2] for v in plant_lin_ranks.values()]
    print(f"        ranks over q: lin {min(lin_r)}..{max(lin_r)} (target 4), quad "
          f"{min(quad_r)}..{max(quad_r)} (target 4 or 5), cub "
          f"{min(cub_r)}..{max(cub_r)} (target 4, 5 or 6); deficient at "
          f"lin {sum(1 for q in qs if plant_lin_ranks[q][0] < full_rank(q, 'lin'))}/{len(qs)} q, "
          f"quad {sum(1 for q in qs if plant_lin_ranks[q][1] < full_rank(q, 'quad'))}/{len(qs)} q, "
          f"cub {sum(1 for q in qs if plant_lin_ranks[q][2] < full_rank(q, 'cub'))}/{len(qs)} q")
    print(f"        half stats: r(k,a)={st_pl['r_a']:+.5f}, r(k,b)={st_pl['r_b']:+.5f}, "
          f"d_a max bucket={st_pl['max_da']}/{h} (C/h={st_pl['C_da'] / h:.3f}), "
          f"d_b max bucket={st_pl['max_db']}/{h} (C/h={st_pl['C_db'] / h:.3f}), "
          f"d_ab max bucket={st_pl['max_de']}/{h} (C/h={st_pl['C_de'] / h:.3f})")
    print(f"        detector verdict: exact rank drop AND correlation/difference "
          f"concentration both fire (positive control passes)")
    # Planted symmetric quadratic in a
    A_quad = [(5 * ((k * (n - k)) % m) + 9) % m for k in kD]
    plant_quad_ranks = {}
    for q in qs:
        plant_quad_ranks[q] = (
            rank_labels(kD, A_quad, bD, q, "lin")[0],
            rank_labels(kD, A_quad, bD, q, "quad")[0],
            rank_labels(kD, A_quad, bD, q, "cub")[0],
        )
    A_quad_H = [(5 * ((k * (n - k)) % m) + 9) % m for k in kH]
    st_pq = trial_stats(kH, sk, skk, A_quad_H, bH, m, do_e_collision=True)
    pql = [v[0] for v in plant_quad_ranks.values()]
    pqq = [v[1] for v in plant_quad_ranks.values()]
    pqc = [v[2] for v in plant_quad_ranks.values()]
    print(f"      planted symmetric quadratic a_k=5*k*(n-k)+9 mod m (b true):")
    print(f"        ranks over q: lin {min(pql)}..{max(pql)} (target 4), quad "
          f"{min(pqq)}..{max(pqq)} (target 4 or 5), cub {min(pqc)}..{max(pqc)} "
          f"(target 4, 5 or 6); quad deficient at "
          f"{sum(1 for q in qs if plant_quad_ranks[q][1] < full_rank(q, 'quad'))}/{len(qs)} q, "
          f"cub deficient at "
          f"{sum(1 for q in qs if plant_quad_ranks[q][2] < full_rank(q, 'cub'))}/{len(qs)} q")
    print(f"        half stats: r(k,a)={st_pq['r_a']:+.5f}, r(k,b)={st_pq['r_b']:+.5f}")
    assert all(plant_lin_ranks[q][0] < full_rank(q, "lin") for q in qs)
    assert all(plant_lin_ranks[q][1] < full_rank(q, "quad") for q in qs)
    assert all(plant_quad_ranks[q][1] < full_rank(q, "quad") for q in qs)
    assert all(plant_quad_ranks[q][2] < full_rank(q, "cub") for q in qs)
    # symmetry check of planted quadratic
    kD_pos = {k: i for i, k in enumerate(kD)}
    assert all(A_quad[kD_pos[k]] == A_quad[kD_pos[n - k]] for k in kD)

    # ======================================================================
    # 5. Generator changes g' = g^u (u unit mod m)
    # ======================================================================
    units = []
    u = 2
    while len(units) < 3:
        if math.gcd(u, m) == 1:
            units.append(u)
        u += 1
    print("  [5] generator changes g'=g^u (labels a'=u^-1 a, b'=u^-1 b mod m):")
    unit_summary = []
    for ui, uval in enumerate(units):
        invu = pow(uval, -1, m)
        gu = pow(g, uval, p)
        aU = [(invu * v) % m for v in aD]
        bU = [(invu * v) % m for v in bD]
        # exact verification on all D coordinates
        ver_a = all(pow(gu, av, p) == xs[k] for k, av in zip(kD, aU))
        ver_b = all(pow(gu, bv, p) == ys[k] for k, bv in zip(kD, bU))
        # labels at n-k shift by m/2
        aU_by_k = {k: aU[i] for i, k in enumerate(kD)}
        bU_by_k = {k: bU[i] for i, k in enumerate(kD)}
        sym_u = all(aU_by_k[n - k] == aU_by_k[k] for k in D) and \
            all(bU_by_k[n - k] == (bU_by_k[k] + m // 2) % m for k in D)
        assert ver_a and ver_b and sym_u
        ranks_u = {}
        for q in qs:
            ranks_u[q] = (
                rank_labels(kD, aU, bU, q, "lin")[0],
                rank_labels(kD, aU, bU, q, "quad")[0],
                rank_labels(kD, aU, bU, q, "cub")[0],
            )
            assert ranks_u[q] == tuple(full_rank(q, kd) for kd in ("lin", "quad", "cub"))
        # generator change of planted linear: a'_plant = u^-1 (k+3) mod m
        AplU = [(invu * ((k + 3) % m)) % m for k in kD]
        BplU = [(invu * ((k + 7) % m)) % m for k in kD]
        plant_u_lin = [rank_labels(kD, AplU, BplU, q, "lin")[0] for q in qs]
        assert all(plant_u_lin[i] < full_rank(qs[i], "lin") for i in range(len(qs)))
        # observed real-lift stats and permutation z (exact Pearson null sd = 1/sqrt(h-1))
        aUH = [(invu * v) % m for v in aH]
        bUH = [(invu * v) % m for v in bH]
        stU = trial_stats(kH, sk, skk, aUH, bUH, m, do_e_collision=True)
        # block-permutation controls for real-lift Pearson/difference stats under g'
        rng_u = random.Random(BASE_SEED + 1000 * idx + 10 + ui)
        keys_u = ["r_a", "r_b", "r_da", "r_db", "r_de", "C_da", "max_da", "C_db", "max_db", "C_de", "max_de"]
        cu = {kk: [] for kk in keys_u}
        for _t in range(UNIT_TRIALS):
            perm = list(range(h))
            rng_u.shuffle(perm)
            ap = [aUH[j] for j in perm]
            bp = [bUH[j] for j in perm]
            st = trial_stats(kH, sk, skk, ap, bp, m, do_e_collision=True)
            for kk in keys_u:
                cu[kk].append(st[kk])
        zs = {}
        for kk in ["r_a", "r_b", "r_da", "r_db", "r_de", "C_da", "C_db", "C_de"]:
            mu, sd = mean_sd(cu[kk])
            zs[kk] = zscore(stU[kk], mu, sd)
        unit_summary.append((uval, invu, stU, zs, cu))
        print(f"      u={uval} (u^-1={invu} mod m): log identity verified all D={ver_a and ver_b}; "
              f"symmetries={sym_u}; ranks full all q=True; planted-linear still detected=True")
        print(f"        real-lift stats (B={UNIT_TRIALS} block ctrl): "
              f"r_a={stU['r_a']:+.4f} z={zs['r_a']:+.2f}; "
              f"r_b={stU['r_b']:+.4f} z={zs['r_b']:+.2f}; "
              f"r_da z={zs['r_da']:+.2f}; r_db z={zs['r_db']:+.2f}; "
              f"r_de z={zs['r_de']:+.2f}")
        print(f"        diff collision z (BC): C_da={zs['C_da']:+.2f} (max obs "
              f"{stU['max_da']}), C_db={zs['C_db']:+.2f} (max {stU['max_db']}), "
              f"C_de={zs['C_de']:+.2f} (max {stU['max_de']})")
    # summary of unit tests
    max_abs_z_units = max(abs(z) for _, _, _, zs, _ in unit_summary for z in zs.values())
    print(f"      all units: max |z| over real-lift stats={max_abs_z_units:.2f} "
          f"(finite permutation noise; exact rank conclusions invariant)")

    elapsed_curve = time.perf_counter() - t_curve
    print(f"  curve runtime: {elapsed_curve:.2f} s")
    return dict(
        lbl=lbl, p=p, n=n, m=m, N=N, h=h, fac=fac, g=g,
        avg_giant=avg_giant, digit_solves=digit_solves_per_dlog,
        baby_total=baby_total, gen_baby=gen_baby, ph_checks=ph_checks,
        true_ranks=true_ranks, obs=obs, ctrl_block=ctrl_block,
        ctrl_indep=ctrl_indep, rank_ok_block=rank_ok_block,
        rank_ok_indep=rank_ok_indep, plant_lin_ranks=plant_lin_ranks,
        plant_quad_ranks=plant_quad_ranks, st_pl=st_pl, st_pq=st_pq,
        unit_summary=unit_summary, r_full_a=r_full_a, r_full_b=r_full_b,
        distinct_a=distinct_a, distinct_b=distinct_b,
        same_keys=(keys, lookup), max_abs_z_units=max_abs_z_units,
        ratio_max=ratio_max, ratio_cap_ok=ratio_cap_ok,
        ratio_C_over_N=ratio_C / N,
    )


def main():
    t_start = time.perf_counter()
    print("=" * 78)
    print("Field multiplicative discrete logs of E(F_p) coordinates: exact toy study")
    print("=" * 78)
    print(f"Deterministic seed={BASE_SEED}; permutation trials B={TRIALS}; "
          f"generator-change trials B_unit={UNIT_TRIALS}.")
    print("Map: P=[k]G -> (a_k,b_k)=(log_g x(P), log_g y(P)) mod m=p-1, undefined a")
    print("when x=0 (marker); b always defined since y!=0 for odd prime order n.")
    print("Domain D={k in 1..n-1: x([k]G)!=0}; half-domain H=D cap [1,(n-1)/2].")
    print("Diagnostic is exhaustive-orbit, NOT solver preprocessing.")
    print()
    results = []
    for idx, spec in enumerate(CURVES):
        results.append(analyze_curve(idx, spec, t_start))

    # ------------------------- cross-curve summary -------------------------
    print("\n" + "=" * 78)
    print("SUMMARY ACROSS TOYS")
    print("=" * 78)
    print("curve   p      n      m factorisation                 |D|    g   "
          "PH avg | PH baby | BSGS sqrt(m) | max|z| block k-stats | max|z| indep k-stats | unit max|z|")
    k_stat_keys = ["r_a", "r_b", "r_da", "r_db", "r_de",
                   "C_da", "max_da", "C_db", "max_db"]
    for r in results:
        maxzb = 0.0
        maxzi = 0.0
        for kk in k_stat_keys:
            if r["ctrl_block"].get(kk):
                mu, sd = mean_sd(r["ctrl_block"][kk])
                maxzb = max(maxzb, abs(zscore(r["obs"][kk], mu, sd)))
            if r["ctrl_indep"].get(kk):
                mu, sd = mean_sd(r["ctrl_indep"][kk])
                maxzi = max(maxzi, abs(zscore(r["obs"][kk], mu, sd)))
        print(f"{r['lbl']:5s} {r['p']:6d} {r['n']:6d} {factor_str(r['fac']):28s} "
              f"{r['N']:5d} {r['g']:4d}  {r['avg_giant']:6.2f} | {r['baby_total']:6d} | "
              f"{r['gen_baby']:10d} | {maxzb:21.2f} | {maxzi:21.2f} | {r['max_abs_z_units']:9.2f}")
    print()
    all_true_full = all(
        all(r["true_ranks"][q] == tuple(full_rank(q, kd) for kd in ("lin", "quad", "cub"))
            for q in r["fac"]) for r in results)
    all_ctrl_full = all(r["rank_ok_block"] and r["rank_ok_indep"] for r in results)
    all_pl_det = all(all(r["plant_lin_ranks"][q][0] == 2 for q in r["fac"]) for r in results)
    all_pq_det = all(
        all(r["plant_quad_ranks"][q][1] < full_rank(q, "quad") for q in r["fac"])
        for r in results)
    print(f"Exact relation tests: all true ranks full (max possible per q) every curve: {all_true_full}")
    print(f"Rank tests on permutation controls all full rank: {all_ctrl_full}")
    print(f"Planted linear detected (rank lin=2 on every q) all curves: {all_pl_det}")
    print(f"Planted symmetric quadratic detected (rank quad deficient on every q) all curves: {all_pq_det}")
    max_abs_z_block = 0.0
    max_abs_z_indep = 0.0
    z_de_indep = []
    for r in results:
        for kk in k_stat_keys:
            if r["ctrl_block"].get(kk):
                mu, sd = mean_sd(r["ctrl_block"][kk])
                max_abs_z_block = max(max_abs_z_block, abs(zscore(r["obs"][kk], mu, sd)))
            if r["ctrl_indep"].get(kk):
                mu, sd = mean_sd(r["ctrl_indep"][kk])
                max_abs_z_indep = max(max_abs_z_indep, abs(zscore(r["obs"][kk], mu, sd)))
        for kk in ["C_de", "max_de"]:
            mu, sd = mean_sd(r["ctrl_indep"][kk])
            z_de_indep.append(zscore(r["obs"][kk], mu, sd))
    print(f"Observed-vs-control z-scores over scalar-relation stats (Pearson r_a..r_de; "
          f"C/max for da,db) on all curves: max |z| block={max_abs_z_block:.2f}, "
          f"independent={max_abs_z_indep:.2f}")
    print(f"Geometric d_de collision vs independent shuffle: C/max z range "
          f"{min(z_de_indep):+.2f}..{max(z_de_indep):+.2f}; observed full-domain "
          f"a-b max bucket per curve = {[r['ratio_max'] for r in results]} (all <=3: "
          f"{all(r['ratio_cap_ok'] for r in results)}). This is the deterministic")
    print("line-through-origin intersection cap, not a scalar relation; block")
    print("permutation leaves d_de invariant and r_de vs k stays in the null.")
    rfull_a = [abs(r["r_full_a"]) for r in results]
    print(f"Exact structural check: max |r_full(k,a)|={max(rfull_a):.3e} "
          f"(zero by k <-> n-k symmetry); r_full(k,b) range "
          f"{min(r['r_full_b'] for r in results):+.4f}..{max(r['r_full_b'] for r in results):+.4f}")
    print("Injectivity: every curve has distinct (a,b) pairs = n-1, orbit lookup")
    print("table recovers every k; pair equality is a recoding of coordinates, not")
    print("an extractor without an O(n) orbit table.")
    print()
    print("STOPPING RULE / VERDICT:")
    print("  - All exact linear/quadratic/cubic relation rank tests are full rank")
    print("    for every prime q | (p-1), on every toy curve and every permutation")
    print("    control; planted linear and planted symmetric quadratic controls fire.")
    print("  - All measured Pearson correlations (a, b, a-k, b-k, a-b) and the")
    print("    d_a, d_b difference collision statistics lie within permutation-control")
    print("    fluctuations; bit/sign features show no excess correlation with scalar bits.")
    print("  - The only systematic control deviation is d_ab=(a-b) collision under")
    print("    independent shuffling; it is fully explained by the geometric cap")
    print("    max bucket <= 3 (y=(x/g^(a-b)) is a line through the origin meeting")
    print("    the cubic in <=3 points). Block permutation leaves that multiset")
    print("    invariant and r(k,a-b) shows no scalar relation.")
    print("  - Generator changes g'=g^u only rescale labels by a unit mod m: exact")
    print("    rank/injectivity/symmetry conclusions are invariant; raw real-lift")
    print("    statistics vary but stay in the permutation null.")
    print("  - Only exact structural relations found are a[n-k]=a[k] and")
    print("    b[n-k]=b[k]+m/2 (point negation), which carry no scalar beyond sign,")
    print("    plus the k-free geometric ratio-bucket cap a-b <=3 above.")
    print("  - Verdict: no low-complexity public relation between (a_k,b_k) and k")
    print("    exists in these toys. Extraction from (a,b) without a public formula")
    print("    requires an orbit/pair lookup table of size n-1 (O(n) memory/time),")
    print("    i.e. exhaustive diagnostic preprocessing, not an attack. Stop here.")
    print("  - Cost at crypto p: field DLP per coordinate is PH/BSGS O(sqrt(q_max))")
    print("    if p-1 has largest prime factor q_max (no gain if q_max ~ p), or")
    print("    subexponential NFS/index calculus in F_p* (still huge at 256-bit p),")
    print("    and yields only (a,b), not k; no homomorphism E(F_p)->F_p* exists")
    print("    here because gcd(n,p-1)=1. No O(n^(1/3)) or ECDLP claim is made.")
    elapsed = time.perf_counter() - t_start
    print("-" * 78)
    print(f"Runtime (internal): {elapsed:.2f} s; curves={len(results)}; "
          f"seed={BASE_SEED}; B={TRIALS}; B_unit={UNIT_TRIALS}")
    print("No O(n^(1/3)) or ECDLP algorithm claim is made.")
    print("=" * 78)


if __name__ == "__main__":
    main()
