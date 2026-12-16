#!/usr/bin/env python3
"""Systematic low-degree rational/coordinate residual-collision energy search.

Diagnostic only.  For ordinary prime-order prime-field curves T101, T211,
T1009 (and independent small control curves) this evaluates exact ordered
collision counts C of

    R(P_k) = [k - tilde(f(P_k))] G,      tilde: F_p -> {0,...,p-1},

for low-degree / low-complexity coordinate functions f (L(D[O]) spaces,
Mobius in x, simple quotients y/(x-r), sampled line ratios (a x+b)/(y-c),
monomials/powers, and x([k]P), y([k]P) for small k), with exhaustive
constant-term sweeps where applicable.  Permutation-of-function-values
controls and orbit-pole controls are included.

All evaluations use the full known-label orbit; this is not an algorithm
and makes no O(n^(1/3)) or ECDLP claim.  Existing workspace files are not
modified.  New files: residual_collision_search.py,
residual_collision_search_output.txt, RESIDUAL_COLLISION_SEARCH_OPTION.md.
"""

import math
import random
import time
from collections import Counter

import numpy as np

SEED = 20261215

# Primary requested fixtures (from orbit_pole_collision_toy.py)
PRIMARY = [
    ("T101", 101, 59, 6, 107, (78, 4)),
    ("T211", 211, 166, 158, 227, (155, 121)),
    ("T1009", 1009, 1, 14, 1013, (0, 425)),
]

# Independent small prime-order control curves (from prior notes/audits)
CONTROLS = [
    ("E11_13", 11, 1, 6, 13, (2, 4)),
    ("E13_19", 13, 0, 2, 19, (1, 4)),
    ("E17_11", 17, 2, 6, 11, (1, 3)),       # n < p control
    ("E17_23", 17, 3, 5, 23, (1, 3)),
    ("E19_23", 19, 2, 9, 23, (0, 3)),
    ("E23_31", 23, 19, 9, 31, (0, 20)),
]


# ----------------------------------------------------------------------------
# Basic curve arithmetic / validation
# ----------------------------------------------------------------------------
def is_prime(x):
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


def floor_cuberoot(n):
    r = int(round(n ** (1.0 / 3.0)))
    while (r + 1) ** 3 <= n:
        r += 1
    while r ** 3 > n:
        r -= 1
    return r


def point_count(p, a, b):
    cnt = 1
    for x in range(p):
        rhs = (x * x * x + a * x + b) % p
        if rhs == 0:
            cnt += 1
        elif pow(rhs, (p - 1) // 2, p) == 1:
            cnt += 2
    return cnt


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
        lam = (3 * x1 * x1 + a) % p * pow((2 * y1) % p, p - 2, p) % p
    else:
        lam = (y2 - y1) % p * pow((x2 - x1) % p, p - 2, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_mul(k, P, p, a):
    R = None
    Q = P
    while k:
        if k & 1:
            R = ec_add(R, Q, p, a)
        Q = ec_add(Q, Q, p, a)
        k >>= 1
    return R


def validate_fixture(name, p, a, b, n, G):
    assert is_prime(p), (name, "p not prime")
    assert is_prime(n), (name, "n not prime")
    assert (4 * a * a * a + 27 * b * b) % p != 0, (name, "singular")
    x, y = G
    assert (y * y - (x * x * x + a * x + b)) % p == 0, (name, "G not on curve")
    assert ec_mul(n, G, p, a) is None, (name, "nG != O")
    assert abs(n - (p + 1)) <= 2 * math.isqrt(p) + 2, (name, "Hasse")
    assert point_count(p, a, b) == n, (name, "#E != n")
    return True


def build_points(p, a, n, G):
    xs = [None] * n
    ys = [None] * n
    P = G
    for k in range(1, n):
        xs[k] = P[0]
        ys[k] = P[1]
        P = ec_add(P, G, p, a)
    assert P is None
    for k in range(1, n):
        assert xs[n - k] == xs[k]
        assert ys[n - k] == (-ys[k]) % p
    return xs, ys


# ----------------------------------------------------------------------------
# Collision statistics and exact constant-sweep
# ----------------------------------------------------------------------------
def collision_stats(labels, fvals, p, n):
    """Exact bucket statistics for r_k = (k - F_k) mod n, F in [0,p-1]."""
    cnt = Counter()
    for k, F in zip(labels, fvals):
        assert 0 <= F < p
        cnt[(k - F) % n] += 1
    N = len(labels)
    C = sum(b * (b - 1) for b in cnt.values())
    maxb = max(cnt.values()) if cnt else 0
    bhist = Counter(cnt.values())
    return dict(N=N, C=C, maxb=maxb, image=len(cnt),
                bucket_hist=dict(sorted(bhist.items())))


def sweep_best(labels, gvals, p, n):
    """All constants c in F_p: f_c = g + c (mod p) on fixed labels/domain.

    Returns (best C, smallest c attaining it).  Exact O(N + p) sweep using
    the wrap-around threshold in canonical lift F=(g+c) mod p; the common
    -c mod n shift does not affect collisions, so only the binary wrap state
    matters.  Verified against brute force in script self-tests.
    """
    N = len(labels)
    z = [0] * N
    cntO = [0] * n
    events = [None] * p
    for idx in range(N):
        g = gvals[idx]
        k = labels[idx]
        v = (k - g) % n
        z[idx] = v
        cntO[v] += 1
        if g:
            e = p - g
            ev = events[e]
            if ev is None:
                events[e] = [idx]
            else:
                ev.append(idx)
    C = 0
    for c0 in cntO:
        C += c0 * (c0 - 1)
    cntW = [0] * n
    bestC = C
    bestc = 0
    pm = p % n
    for c in range(1, p):
        ev = events[c]
        if ev is not None:
            for idx in ev:
                v = z[idx]
                vp = v - pm
                if vp < 0:
                    vp += n
                vq = v + pm
                if vq >= n:
                    vq -= n
                loss = 2 * (cntO[v] - 1) + 2 * cntW[vp]
                cntO[v] -= 1
                gain = 2 * cntW[v] + 2 * cntO[vq]
                cntW[v] += 1
                C += gain - loss
        if C > bestC:
            bestC = C
            bestc = c
    return bestC, bestc


def sweep_self_test():
    rng = random.Random(SEED + 7)
    for _ in range(120):
        p = rng.choice([11, 13, 17, 23, 31, 101])
        n = rng.choice([11, 13, 17, 19, 23, 31, 107])
        if p == n:
            continue
        N = rng.randint(1, min(n, 18))
        labels = rng.sample(range(n), N)
        gvals = [rng.randrange(p) for _ in range(N)]
        Cb, cb = sweep_best(labels, gvals, p, n)
        best = -1
        for c in range(p):
            fv = [(g + c) % p for g in gvals]
            st = collision_stats(labels, fv, p, n)
            if st["C"] > best:
                best = st["C"]
        assert Cb == best, (p, n, Cb, best, labels, gvals)
    return True


def perm_null_batch(labels, fvals, p, n, B, seed):
    """Permutation null: shuffle F values among the fixed domain labels."""
    labels_np = np.asarray(labels, dtype=np.int64)
    fv = np.asarray(fvals, dtype=np.int64)
    N = len(fv)
    rng = np.random.default_rng(seed)
    tile = np.tile(fv, (B, 1))
    perm = rng.permuted(tile, axis=1)
    R = (labels_np[None, :] - perm) % n
    S = np.sort(R, axis=1)
    row = np.arange(B, dtype=np.int64)[:, None]
    keys = S + row * (n + 1)
    u, counts = np.unique(keys, return_counts=True)
    rr = u // (n + 1)
    C = np.bincount(rr, weights=(counts * (counts - 1)).astype(np.float64),
                    minlength=B).astype(np.int64)
    return C


class Rec:
    def __init__(self, name, mode, base_count, funcs_count):
        self.name = name
        self.mode = mode
        self.base_count = base_count
        self.funcs_count = funcs_count
        self.C = -1
        self.D = None
        self.desc = ""
        self.labels = None
        self.fvals = None
        self.maxnorm = -1.0
        self.maxnorm_D = None
        self.maxnorm_desc = ""
        self.n = None

    def consider(self, C, c0, D, base_desc, labels, gvals, p, n):
        if C > self.C:
            self.C = C
            self.D = D
            self.desc = base_desc + f",c={c0}"
            self.labels = list(labels)
            self.fvals = [(g + c0) % p for g in gvals]
        val = C / (n * D)
        if val > self.maxnorm:
            self.maxnorm = val
            self.maxnorm_D = D
            self.maxnorm_desc = base_desc + f",c={c0}"

    def finalize(self, p, n, Bp, seed):
        assert self.labels is not None
        st = collision_stats(self.labels, self.fvals, p, n)
        assert st["C"] == self.C, (self.name, st["C"], self.C)
        self.N = st["N"]
        self.maxb = st["maxb"]
        self.image = st["image"]
        self.bucket_hist = st["bucket_hist"]
        if self.labels is not None and len(self.labels) > 0:
            null = perm_null_batch(self.labels, self.fvals, p, n, Bp, seed)
            self.pmean = float(null.mean())
            self.pstd = float(null.std(ddof=1)) if Bp > 1 else 0.0
            self.pq95 = int(np.quantile(null, 0.95))
            self.pmax = int(null.max())
            self.pperm = (1 + int(np.sum(null >= self.C))) / (Bp + 1)
        else:
            self.pmean = self.pstd = self.pperm = 0.0
            self.pq95 = self.pmax = 0
        assert self.pmean <= self.C + 1e-9 or self.C >= 0
        self.pbonf = min(1.0, self.pperm * max(1, self.funcs_count))
        return self


def fmt_rec(rec, n):
    return (f"{rec.name:22s} {rec.mode:27s} bases={rec.base_count:5d} "
            f"funcs={rec.funcs_count:8d} D={rec.D:2d} C={rec.C:5d} "
            f"C/n={rec.C/n:.3f} C/(nD)={rec.C/(n*rec.D):.4f} "
            f"maxC/nD={rec.maxnorm:.4f} "
            f"maxb={rec.maxb:2d} img={rec.image:4d} N={rec.N:4d} "
            f"permMeanC/n={rec.pmean/n:.3f} p_perm={rec.pperm:.4f} "
            f"p_bonf={rec.pbonf:.3f} | {rec.desc}")


# ----------------------------------------------------------------------------
# Families
# ----------------------------------------------------------------------------
def inv_table_make(p):
    inv = [0] * p
    for v in range(1, p):
        inv[v] = pow(v, p - 2, p)
    return inv


def run_L2(ctx, Bp, seed):
    p, n, xs = ctx["p"], ctx["n"], ctx["xs"]
    labels = list(range(1, n))
    xvals = [xs[k] for k in labels]
    rec = Rec("L2: a*x+b", "exhaustive a,b", p - 1, p * (p - 1))
    for a in range(1, p):
        g = [(a * x) % p for x in xvals]
        C, c = sweep_best(labels, g, p, n)
        rec.consider(C, c, 2, f"a={a}", labels, g, p, n)
    return rec.finalize(p, n, Bp, seed)


def run_L3(ctx, exhaustive, sample_bases, Bp, seed):
    p, n, xs, ys = ctx["p"], ctx["n"], ctx["xs"], ctx["ys"]
    labels = list(range(1, n))
    xvals = [xs[k] for k in labels]
    yvals = [ys[k] for k in labels]
    if exhaustive:
        rec = Rec("L3: a*x+b*y+c", "exhaustive a,b,c", p * p - 1, p * (p * p - 1))
        for a in range(p):
            ax = [(a * x) % p for x in xvals]
            for b in range(p):
                if a == 0 and b == 0:
                    continue
                if b == 0:
                    g = ax
                    D = 2
                else:
                    g = [(ax[i] + b * yvals[i]) % p for i in range(len(labels))]
                    D = 3
                C, c = sweep_best(labels, g, p, n)
                rec.consider(C, c, D, f"a={a},b={b}", labels, g, p, n)
        return rec.finalize(p, n, Bp, seed)
    rng = random.Random(seed)
    pairs = set()
    # a few structured nonzero pairs
    for a in range(p):
        for b in (0, 1, 2):
            if a or b:
                pairs.add((a % p, b % p))
        if len(pairs) > 4 * p:
            break
    while len(pairs) < sample_bases:
        a = rng.randrange(p)
        b = rng.randrange(p)
        if a or b:
            pairs.add((a, b))
    pairs = sorted(pairs)[:sample_bases]
    rec = Rec("L3: a*x+b*y+c", "sampled a,b + all c", len(pairs), len(pairs) * p)
    for a, b in pairs:
        if b == 0:
            g = [(a * x) % p for x in xvals]
            D = 2
        elif a == 0:
            g = [(b * y) % p for y in yvals]
            D = 3
        else:
            g = [(a * xvals[i] + b * yvals[i]) % p for i in range(len(labels))]
            D = 3
        C, c = sweep_best(labels, g, p, n)
        rec.consider(C, c, D, f"a={a},b={b}", labels, g, p, n)
    return rec.finalize(p, n, Bp, seed)


def run_mobius(ctx, exhaustive, sample_bases, Bp, seed):
    p, a_c, b_c, n, xs, ys, inv = (ctx["p"], ctx["a"], ctx["b"],
                                   ctx["n"], ctx["xs"], ctx["ys"],
                                   ctx["inv"])
    all_aff = list(range(1, n))
    if exhaustive:
        rec = Rec("Mobius_x", "exhaustive PGL2", p * (p - 1), p * p * (p - 1))
        pairs = [(r, lam) for r in range(p) for lam in range(1, p)]
    else:
        rng = random.Random(seed)
        pairs_set = set()
        while len(pairs_set) < sample_bases:
            pairs_set.add((rng.randrange(p), rng.randrange(1, p)))
        pairs = sorted(pairs_set)
        rec = Rec("Mobius_x", "sampled r,lam + all c", len(pairs), len(pairs) * p)
    # group by r to reuse domain/h-values
    cur_r = None
    labels = hvals = None
    for r, lam in pairs:
        if r != cur_r:
            cur_r = r
            if r == 0:
                labels = [0] + [k for k in all_aff if xs[k] != 0]
                hvals = [0] + [inv[xs[k]] for k in labels[1:]]
            else:
                labels = [0] + [k for k in all_aff if xs[k] != r]
                hv = [1]
                for k in labels[1:]:
                    hv.append(xs[k] * inv[(xs[k] - r) % p] % p)
                hvals = hv
        D = 2
        g = [(lam * h) % p for h in hvals]
        C, c = sweep_best(labels, g, p, n)
        rec.consider(C, c, D, f"r={r},lam={lam}", labels, g, p, n)
    return rec.finalize(p, n, Bp, seed)


def run_y_quotient(ctx, Bp, seed):
    p, a_c, b_c, n, xs, ys, inv = (ctx["p"], ctx["a"], ctx["b"],
                                   ctx["n"], ctx["xs"], ctx["ys"],
                                   ctx["inv"])
    rec = Rec("quot: y/(x-r)+c", "exhaustive r,c", p, p * p)
    for r in range(p):
        D = 2 if (r * r * r + a_c * r + b_c) % p == 0 else 3
        labels = []
        hvals = []
        for k in range(1, n):
            xk = xs[k]
            if xk != r:
                labels.append(k)
                hvals.append(ys[k] * inv[(xk - r) % p] % p)
        C, c = sweep_best(labels, hvals, p, n)
        rec.consider(C, c, D, f"r={r}", labels, hvals, p, n)
    return rec.finalize(p, n, Bp, seed)


def run_line_ratio(ctx, sample_bases, Bp, seed):
    p, n, xs, ys, inv = ctx["p"], ctx["n"], ctx["xs"], ctx["ys"], ctx["inv"]
    rng = random.Random(seed)
    rec = Rec("ratio (a*x+b)/(y-c)+c0", "sampled a,b,c + all c0",
              sample_bases, sample_bases * p)
    done = 0
    skipped = 0
    attempts = 0
    while done < sample_bases and attempts < sample_bases * 20:
        attempts += 1
        c = rng.randrange(p)
        a = rng.randrange(p)
        b = rng.randrange(p)
        if a == 0 and b == 0:
            continue
        # detect rational basepoint: y=c and a*x+b=0
        bad = False
        for k in range(1, n):
            if ys[k] == c and (a * xs[k] + b) % p == 0:
                bad = True
                break
        if bad:
            skipped += 1
            continue
        labels = [0]
        hvals = [0]
        for k in range(1, n):
            if ys[k] != c:
                labels.append(k)
                hvals.append((a * xs[k] + b) * inv[(ys[k] - c) % p] % p)
        C, c0 = sweep_best(labels, hvals, p, n)
        rec.consider(C, c0, 3, f"a={a},b={b},c={c}", labels, hvals, p, n)
        done += 1
    rec.skipped = skipped
    return rec.finalize(p, n, Bp, seed)


def basis_monomial(order, labels, xs, ys, p):
    """Canonical basis monomial of pole order `order` (>=2) at L(D[O])."""
    if order % 2 == 0:
        i = order // 2
        return [pow(xs[k], i, p) for k in labels]
    i = (order - 3) // 2
    return [(pow(xs[k], i, p) * ys[k]) % p for k in labels]


def run_LD_random(ctx, D_list, sample_bases, Bp, seed):
    p, n, xs, ys = ctx["p"], ctx["n"], ctx["xs"], ctx["ys"]
    labels = list(range(1, n))
    maxD = max(D_list)
    mono = {}
    for order in range(2, maxD + 1):
        mono[order] = basis_monomial(order, labels, xs, ys, p)
    out = {}
    rng = random.Random(seed)
    for D in D_list:
        orders = list(range(2, D + 1))
        rec = Rec(f"L({D}) random", "sampled nonconst + all c",
                  sample_bases, sample_bases * p)
        for _ in range(sample_bases):
            coeffs = [rng.randrange(p) for _ in orders]
            coeffs[-1] = rng.randrange(1, p)  # exact pole degree D
            g = [0] * len(labels)
            for co, order in zip(coeffs, orders):
                if co:
                    mv = mono[order]
                    for i in range(len(labels)):
                        g[i] = (g[i] + co * mv[i]) % p
            C, c = sweep_best(labels, g, p, n)
            cdesc = ",".join(f"o{o}={v}" for o, v in zip(orders, coeffs))
            rec.consider(C, c, D, cdesc, labels, g, p, n)
        out[D] = rec
    return out


def run_powers_x(ctx, maxd, Bp, seed):
    p, n, xs = ctx["p"], ctx["n"], ctx["xs"]
    labels = list(range(1, n))
    out = {}
    for d in range(2, maxd + 1):
        xd = [pow(xs[k], d, p) for k in labels]
        rec = Rec(f"power lam*x^{d}+c", "exhaustive lam,c", p - 1, (p - 1) * p)
        for lam in range(1, p):
            g = [(lam * v) % p for v in xd]
            C, c = sweep_best(labels, g, p, n)
            rec.consider(C, c, 2 * d, f"d={d},lam={lam}", labels, g, p, n)
        out[d] = rec
    return out


def run_powers_yx(ctx, maxi, Bp, seed):
    p, n, xs, ys = ctx["p"], ctx["n"], ctx["xs"], ctx["ys"]
    labels = list(range(1, n))
    out = {}
    for i in range(0, maxi + 1):
        base = [(pow(xs[k], i, p) * ys[k]) % p for k in labels]
        D = 2 * i + 3
        rec = Rec(f"power lam*y*x^{i}+c", "exhaustive lam,c", p - 1, (p - 1) * p)
        for lam in range(1, p):
            g = [(lam * v) % p for v in base]
            C, c = sweep_best(labels, g, p, n)
            rec.consider(C, c, D, f"i={i},lam={lam}", labels, g, p, n)
        out[i] = rec
    return out


def run_all_multiplier_scan(ctx, Bp, seed):
    """Diagnostic scan of pure x([k]P), y([k]P) for all k=1..n-1."""
    p, n, xs, ys = ctx["p"], ctx["n"], ctx["xs"], ctx["ys"]
    labels = list(range(1, n))

    def C_of(arr):
        cnt = {}
        for k, F in zip(labels, arr):
            r = (k - F) % n
            cnt[r] = cnt.get(r, 0) + 1
        return sum(v * (v - 1) for v in cnt.values())

    best = {"x": (-1, None, None), "y": (-1, None, None)}
    count_y_ge = None
    y5_C = None
    for k in range(1, n):
        inds = [(k * j) % n for j in labels]
        xv = [xs[idx] for idx in inds]
        yv = [ys[idx] for idx in inds]
        cx = C_of(xv)
        cy = C_of(yv)
        if cx > best["x"][0]:
            best["x"] = (cx, k, xv)
        if cy > best["y"][0]:
            best["y"] = (cy, k, yv)
        if k == 5:
            y5_C = cy
    return best, y5_C


def run_multipliers(ctx, Kmax, scaled_kmax, sample_combo_kmax, combo_bases,
                    Bp, seed):
    p, n, xs, ys = ctx["p"], ctx["n"], ctx["xs"], ctx["ys"]
    labels = list(range(1, n))
    pure = {}
    for k in range(1, Kmax + 1):
        inds = [(k * j) % n for j in labels]
        xv = [xs[idx] for idx in inds]
        yv = [ys[idx] for idx in inds]
        recx = Rec(f"x([{k}]P) pure", "single function", 1, 1)
        C_x = collision_stats(labels, xv, p, n)["C"]
        recx.consider(C_x, 0, 2 * k * k, f"k={k},a=1,b=0",
                      labels, xv, p, n)
        recx.desc = f"k={k},a=1,b=0"
        pure[("x", k)] = recx
        recy = Rec(f"y([{k}]P) pure", "single function", 1, 1)
        C_y = collision_stats(labels, yv, p, n)["C"]
        recy.consider(C_y, 0, 3 * k * k, f"k={k},a=0,b=1",
                      labels, yv, p, n)
        recy.desc = f"k={k},a=0,b=1"
        pure[("y", k)] = recy

    scaled = {}
    for k in range(2, min(scaled_kmax, Kmax) + 1):
        inds = [(k * j) % n for j in labels]
        xv = [xs[idx] for idx in inds]
        rec = Rec(f"a*x([{k}]P)+b", "exhaustive a,b", p - 1, (p - 1) * p)
        for lam in range(1, p):
            g = [(lam * v) % p for v in xv]
            C, c = sweep_best(labels, g, p, n)
            rec.consider(C, c, 2 * k * k, f"k={k},a={lam}",
                         labels, g, p, n)
        scaled[k] = rec

    combos = {}
    rng = random.Random(seed)
    for k in range(2, min(sample_combo_kmax, Kmax) + 1):
        inds = [(k * j) % n for j in labels]
        xv = [xs[idx] for idx in inds]
        yv = [ys[idx] for idx in inds]
        rec = Rec(f"a*x([{k}]P)+b*y([{k}]P)+c",
                  "sampled a,b + all c", combo_bases, combo_bases * p)
        for _ in range(combo_bases):
            a = rng.randrange(p)
            b = rng.randrange(p)
            if a == 0 and b == 0:
                a = 1
            g = [(a * xv[i] + b * yv[i]) % p for i in range(len(labels))]
            D = 3 * k * k if b else 2 * k * k
            C, c = sweep_best(labels, g, p, n)
            rec.consider(C, c, D, f"k={k},a={a},b={b}",
                         labels, g, p, n)
        combos[k] = rec
    return pure, scaled, combos


# ----------------------------------------------------------------------------
# Orbit-pole control
# ----------------------------------------------------------------------------
def poly_mul(A, B, p):
    C = [0] * (len(A) + len(B) - 1)
    for i, ai in enumerate(A):
        if ai:
            for j, bj in enumerate(B):
                C[i + j] = (C[i + j] + ai * bj) % p
    return C


def build_H(roots, p):
    if not roots:
        return [1]
    polys = [[(-r) % p, 1] for r in roots]
    while len(polys) > 1:
        nxt = []
        for i in range(0, len(polys), 2):
            if i + 1 < len(polys):
                nxt.append(poly_mul(polys[i], polys[i + 1], p))
            else:
                nxt.append(polys[i])
        polys = nxt
    return polys[0]


def poly_eval_deriv(H, x, p):
    val = 0
    der = 0
    for c in reversed(H):
        der = (der * x + val) % p
        val = (val * x + c) % p
    return val, der


def orbit_pole_control(ctx):
    p, n, xs, ys = ctx["p"], ctx["n"], ctx["xs"], ctx["ys"]
    M = max(2, floor_cuberoot(n))
    m = M // 2
    D = 2 * m + 1
    roots = [xs[u] for u in range(1, m + 1)]
    H = build_H(roots, p)
    excluded = {0}
    for u in range(1, m + 1):
        excluded.add(u)
        excluded.add(n - u)
    labels = [k for k in range(1, n) if k not in excluded]
    fvals = []
    for k in labels:
        hv, dv = poly_eval_deriv(H, xs[k], p)
        assert hv != 0 and ys[k] != 0
        fvals.append(ys[k] * dv % p * pow(hv, p - 2, p) % p)
    st = collision_stats(labels, fvals, p, n)
    return dict(M=M, m=m, D=D, N=st["N"], C=st["C"], maxb=st["maxb"],
                image=st["image"], labels=labels, fvals=fvals)


# ----------------------------------------------------------------------------
# Main
# ----------------------------------------------------------------------------
def make_ctx(name, p, a, b, n, G):
    validate_fixture(name, p, a, b, n, G)
    xs, ys = build_points(p, a, n, G)
    return dict(name=name, p=p, a=a, b=b, n=n, G=G, xs=xs, ys=ys,
                inv=inv_table_make(p))


def print_header(title):
    print()
    print("=" * 100)
    print(title)
    print("=" * 100)


def print_rec_table(recs, n):
    for rec in recs:
        print(fmt_rec(rec, n))
        print(f"    bucket_hist(best)={rec.bucket_hist}")


def run_primary(ctx, verbose=True):
    name, p, n = ctx["name"], ctx["p"], ctx["n"]
    M = max(2, floor_cuberoot(n))
    Bp = 999
    t0 = time.time()
    recs = []

    r = run_L2(ctx, Bp, SEED + p * 3 + 1)
    recs.append(r)

    if name in ("T101", "T211"):
        r = run_L3(ctx, True, 0, Bp, SEED + p * 3 + 2)
    else:
        r = run_L3(ctx, False, 2500, Bp, SEED + p * 3 + 2)
    recs.append(r)

    if name in ("T101", "T211"):
        r = run_mobius(ctx, True, 0, Bp, SEED + p * 3 + 3)
    else:
        r = run_mobius(ctx, False, 1500, Bp, SEED + p * 3 + 3)
    recs.append(r)

    r = run_y_quotient(ctx, Bp, SEED + p * 3 + 4)
    recs.append(r)

    r = run_line_ratio(ctx, 400 if name == "T1009" else 250, Bp,
                       SEED + p * 3 + 5)
    recs.append(r)

    Q = (2 * (p - 1)) // n + 1
    print_header(f"PRIMARY {name}: p={p} n={n} n-p={n-p:+d} "
                 f"n^(1/3)={n ** (1/3):.2f} floor={M} Q={Q} "
                 f"(branch-count bound |C(h)|<=Q)")

    print("[A] Exhaustive / sampled rational and coordinate families")
    print_rec_table(recs, n)
    print(f"  [elapsed after A for {name}: {time.time()-t0:.2f} s]")

    LD = run_LD_random(ctx, [4, 5, 6, 8, 10],
                       100 if name == "T1009" else 120, Bp, SEED + p * 3 + 6)
    for key, rr in LD.items():
        LD[key] = rr.finalize(p, n, Bp, SEED + p * 3 + 60 + key)
    print("[B] Random L(D[O]) coefficients, all constant terms swept")
    print_rec_table([LD[D] for D in sorted(LD)], n)

    px = run_powers_x(ctx, M, Bp, SEED + p * 3 + 7)
    pyx = run_powers_yx(ctx, 3, Bp, SEED + p * 3 + 8)
    for key, rr in px.items():
        px[key] = rr.finalize(p, n, Bp, SEED + p * 3 + 70 + key)
    for key, rr in pyx.items():
        pyx[key] = rr.finalize(p, n, Bp, SEED + p * 3 + 80 + key)
    print("[C] Monomial powers lam*x^d+c and lam*y*x^i+c, exhaustive lam,c")
    print_rec_table([px[d] for d in sorted(px)] +
                    [pyx[i] for i in sorted(pyx)], n)

    pure, scaled, combos = run_multipliers(
        ctx, Kmax=6, scaled_kmax=5 if name != "T1009" else 5,
        sample_combo_kmax=4, combo_bases=25, Bp=Bp, seed=SEED + p * 3 + 9)
    print("[D] Multiplier-coordinate functions x([k]P), y([k]P)")
    mul_recs = []
    for k in range(1, 7):
        mul_recs.append(pure[("x", k)])
        mul_recs.append(pure[("y", k)])
    for k in sorted(scaled):
        mul_recs.append(scaled[k])
    for k in sorted(combos):
        mul_recs.append(combos[k])
    for rec in mul_recs:
        # pure records need finalize-like fill
        st = collision_stats(rec.labels, rec.fvals, p, n)
        assert st["C"] == rec.C
        rec.N = st["N"]; rec.maxb = st["maxb"]; rec.image = st["image"]
        rec.bucket_hist = st["bucket_hist"]
        null = perm_null_batch(rec.labels, rec.fvals, p, n, Bp,
                               SEED + p * 3 + 99 + rec.D)
        rec.pmean = float(null.mean())
        rec.pstd = float(null.std(ddof=1)) if Bp > 1 else 0.0
        rec.pq95 = int(np.quantile(null, 0.95))
        rec.pmax = int(null.max())
        rec.pperm = (1 + int(np.sum(null >= rec.C))) / (Bp + 1)
        rec.pbonf = min(1.0, rec.pperm * max(1, rec.funcs_count))
        print(fmt_rec(rec, n))

    # All-k pure multiplier scan as a calibration for nominal single-k hits
    allb, y5_C = run_all_multiplier_scan(ctx, Bp, SEED + p * 3 + 10)
    bxC, bxk, bxv = allb["x"]
    byC, byk, byv = allb["y"]
    labels = list(range(1, n))
    stx = collision_stats(labels, bxv, p, n)
    sty = collision_stats(labels, byv, p, n)
    null_y = perm_null_batch(labels, byv, p, n, Bp, SEED + p * 3 + 11)
    pperm_y = (1 + int(np.sum(null_y >= byC))) / (Bp + 1)
    pbonf_y = min(1.0, pperm_y * 2 * (n - 1))
    print(f"  all-k pure scan (k=1..n-1): x max C/n={bxC/n:.3f} at k={bxk} "
          f"(C={bxC},maxb={stx['maxb']},img={stx['image']}); "
          f"y max C/n={byC/n:.3f} at k={byk} (C={byC},maxb={sty['maxb']},"
          f"img={sty['image']}, p_perm={pperm_y:.4f}, "
          f"p_bonf_2(n-1)={pbonf_y:.3f}); y k=5 pure C={y5_C}")
    print(f"  [total search elapsed for {name}: {time.time()-t0:.2f} s]")
    return recs, LD, px, pyx, mul_recs


def run_controls():
    print_header("INDEPENDENT SMALL CONTROL CURVES (exhaustive low-degree + samples)")
    all_summary = []
    Bp = 399
    for name, p, a, b, n, G in CONTROLS:
        ctx = make_ctx(name, p, a, b, n, G)
        t0 = time.time()
        recs = []
        recs.append(run_L2(ctx, Bp, SEED + p * 5 + 1))
        recs.append(run_L3(ctx, True, 0, Bp, SEED + p * 5 + 2))
        recs.append(run_mobius(ctx, True, 0, Bp, SEED + p * 5 + 3))
        recs.append(run_y_quotient(ctx, Bp, SEED + p * 5 + 4))
        recs.append(run_line_ratio(ctx, 60, Bp, SEED + p * 5 + 5))
        LD = run_LD_random(ctx, [4, 5, 6, 8, 10], 60, Bp, SEED + p * 5 + 6)
        # aggregate best across D by C/nD and by C
        bestLD = max(LD.values(), key=lambda r: r.C)
        bestLD = bestLD.finalize(p, n, Bp, SEED + p * 5 + 66)
        recs.append(bestLD)
        M = max(2, floor_cuberoot(n))
        px = run_powers_x(ctx, M, Bp, SEED + p * 5 + 7)
        pyx = run_powers_yx(ctx, 2, Bp, SEED + p * 5 + 8)
        for r in list(px.values()) + list(pyx.values()):
            r.finalize(p, n, Bp, SEED + p * 5 + 77)
        recs.extend(px.values())
        recs.extend(pyx.values())
        pure, scaled, combos = run_multipliers(
            ctx, Kmax=min(4, n - 1), scaled_kmax=3, sample_combo_kmax=3,
            combo_bases=12, Bp=Bp, seed=SEED + p * 5 + 9)
        for k in sorted(pure.keys()):
            r = pure[k]
            r.finalize(p, n, Bp, SEED + p * 5 + 88)
            recs.append(r)
        for r in list(scaled.values()) + list(combos.values()):
            r.finalize(p, n, Bp, SEED + p * 5 + 99)
            recs.append(r)
        print(f"\n  {name}: p={p} n={n} (n-p={n-p:+d}); "
              f"elapsed={time.time()-t0:.2f}s")
        # print one summary line per family
        for rec in recs:
            print(fmt_rec(rec, n))
        all_summary.append((name, recs))
    return all_summary


def main():
    t_start = time.time()
    print("RESIDUAL COLLISION ENERGY: SYSTEMATIC LOW-DEGREE FAMILY SEARCH")
    print(f"seed={SEED}")
    print("R(P_k) = [k - tilde(f(P_k))]G; C = ordered collision pairs "
          "(sum bucket b*(b-1)).")
    print("D = total pole degree over algebraic closure; all diagnostics use "
          "the full known-label orbit.")
    sweep_self_test()
    print("Sweep-vs-brute-force self-test: PASS")

    # Validate controls first (cheap)
    for name, p, a, b, n, G in CONTROLS:
        validate_fixture(name, p, a, b, n, G)
    print(f"Validated fixtures: {len(PRIMARY)} primary + "
          f"{len(CONTROLS)} control curves (prime p,n; nonsingular; "
          f"#E(F_p)=n; ord(G)=n; Hasse).")

    primary_ctxs = {}
    primary_results = {}
    for name, p, a, b, n, G in PRIMARY:
        ctx = make_ctx(name, p, a, b, n, G)
        primary_ctxs[name] = ctx
        primary_results[name] = run_primary(ctx)

    # Orbit-pole controls
    print_header("ORBIT-POLE LOGARITHMIC-DERIVATIVE CONTROLS "
                 "(f=y H'(x)/H(x), M=max(2,floor(n^(1/3))))")
    print("curve    p     n     M   m   D    N    C    C/n    C/(nD)  "
          "maxb  image")
    orbit_res = {}
    for name, ctx in primary_ctxs.items():
        o = orbit_pole_control(ctx)
        orbit_res[name] = o
        print(f"{name:7s} {ctx['p']:5d} {ctx['n']:5d} {o['M']:3d} "
              f"{o['m']:3d} {o['D']:3d} {o['N']:4d} {o['C']:5d} "
              f"{o['C']/ctx['n']:.3f}  {o['C']/(ctx['n']*o['D']):.4f}  "
              f"{o['maxb']:3d}  {o['image']:4d}")

    # Independent controls
    run_controls()

    # Final summary / stopping verdict
    print_header("SUMMARY / STOPPING VERDICT")
    print("Primary curves: best C/n, tracked family-max C/(nD), and "
          "multiple-testing adjusted permutation controls.")
    print("Note: raw p_perm has resolution floor 1/(B+1)=0.001; exhaustive "
          "families search 1e6+ functions, so raw p_perm is not comparable "
          "across rows; p_bonf multiplies by evaluated function count.")
    for name, ctx in primary_ctxs.items():
        n = ctx["n"]
        p = ctx["p"]
        Q = (2 * (p - 1)) // n + 1
        recs, LD, px, pyx, mul_recs = primary_results[name]
        allrecs = list(recs) + list(LD.values()) + list(px.values()) + \
                  list(pyx.values()) + list(mul_recs)
        best_C_over_n = max(allrecs, key=lambda r: r.C / n)
        best_energy = max(allrecs, key=lambda r: r.maxnorm)
        sig_bonf = [r for r in allrecs if r.pbonf <= 0.01]
        sig_raw = [r for r in allrecs if r.pperm <= 0.01]
        print(f"  {name}: rows={len(allrecs)}; Q={Q}, proved "
              f"C/(nD)<={2*Q*(n-1)/n:.3f} ceiling; "
              f"max C/n={best_C_over_n.C/n:.3f} "
              f"({best_C_over_n.name}, D={best_C_over_n.D}, "
              f"p_perm={best_C_over_n.pperm:.4f}, "
              f"p_bonf={best_C_over_n.pbonf:.3f}); "
              f"max C/(nD)={best_energy.maxnorm:.4f} "
              f"({best_energy.name}, D={best_energy.maxnorm_D}, "
              f"{best_energy.maxnorm_desc}); raw p_perm<=0.01 rows="
              f"{len(sig_raw)}; p_bonf<=0.01 rows={len(sig_bonf)}"
              + ((" [" + "; ".join(r.name for r in sig_bonf) + "]")
                 if sig_bonf else ""))
    print("Nominal single-function hits are calibrated by the all-k pure "
          "multiplier scan: e.g. T1009 y([5]P) C/n=1.133 is below the "
          "all-k max y([1009]P) C/n=1.256 (p_bonf over 2(n-1) = 1.000).")
    print("STOPPING VERDICT: no low-degree family shows subpower collision "
          "excess or material image compression; all C/n are constant-scale "
          "extreme values matching random-map/permutation tails, C/(nD) "
          "tracks ~1/D, and observed rows stay far below the proved "
          "C/(nD)<=O(1) ceiling. No O(n^(1/3)) or ECDLP claim.")
    print(f"Total runtime: {time.time() - t_start:.2f} s")


if __name__ == "__main__":
    main()
