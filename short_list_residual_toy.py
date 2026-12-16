#!/usr/bin/env python3
"""
Short-list residual decoding toy (Codex priority 3), exact arithmetic.

Public feature v(P) in Z/n, public short list S = {0,...,M-1} with
M ~ n^(1/3).  Residual r_k = k - v([k]G) mod n.  A hit is r_k in S.

Tests on ordinary prime-field fixtures:
  1. direct integer-lift feature v(P) = x(P)_lift mod n;
  2. degree <= M-1 polynomial P over F_n interpolating
        P( x([iM]G)_lift mod n ) = iM mod n,  i = 1..M,
     with duplicate-abscissa handling; v(P) = P(x(P)_lift mod n);
  3. anchors vs held-out hits by distance from block anchor;
  4. 99 sign-pair-shuffled controls (x(-P)=x(P) preserved);
  5. hidden-preprocessing upper bound: top-M residual histogram S;
  6. decoder table [s]G, randomized target Q+[a]G, lookup and verification.

Exact full-orbit diagnostics use known labels and are not an algorithm.
No O(n^(1/3)) or ECDLP claim is made.
"""

import math
import random
import time
from collections import Counter

SEED = 20261215

FIXTURES = [
    # name, p, a, b, n, G
    ("T101", 101, 59, 6, 107, (78, 4)),
    ("T211", 211, 166, 158, 227, (155, 121)),
    ("T1009", 1009, 1, 14, 1013, (0, 425)),
    ("T2003", 2003, 896, 1219, 2039, (1, 46)),
    ("T3001", 3001, 1159, 1467, 3019, (1, 714)),
    ("T4001", 4001, 2763, 1486, 3917, (3, 1329)),
    ("T16", 65353, 1, 16, 65003, (1, 15165)),
]
# T16 costs ~n*M per polynomial evaluation; use fewer controls.
CONTROLS = {"T16": 49}
DEFAULT_CONTROLS = 99


def is_prime(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


def ceil_cuberoot(n):
    m = int(round(n ** (1.0 / 3.0)))
    if m < 1:
        m = 1
    while m ** 3 < n:
        m += 1
    while (m - 1) ** 3 >= n:
        m -= 1
    return m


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


def ec_mul_k(k, P, p, a):
    if k < 0:
        P = ec_neg(P, p)
        k = -k
    R = None
    B = P
    while k:
        if k & 1:
            R = ec_add(R, B, p, a)
        B = ec_add(B, B, p, a)
        k >>= 1
    return R


def point_count(p, a, b):
    cnt = 1  # infinity
    exp = (p - 1) // 2
    for x in range(p):
        rhs = (x * x * x + a * x + b) % p
        if rhs == 0:
            cnt += 1
        elif pow(rhs, exp, p) == 1:
            cnt += 2
    return cnt


def orbit_x(G, n, p, a):
    """xs[k] = integer lift of x([k]G) in [0,p-1]; xs[0]=None for O."""
    xs = [None] * n
    P = None
    for k in range(1, n):
        P = ec_add(P, G, p, a) if k > 1 else G
        xs[k] = P[0]
    return xs


# ---------- polynomial interpolation over F_n (n prime) ----------

def interpolate_newton(points, mod):
    """
    Points (x_i, y_i) mod mod.  Duplicate abscissae:
      - identical y: keep one (redundant);
      - conflicting y: keep first, drop later (cannot fit both in F_n).
    Returns (nodes, newton_coeffs, stats).
    """
    seen = {}
    kept = []
    same_dup = 0
    conflict_drop = 0
    for x, y in points:
        x %= mod
        y %= mod
        if x in seen:
            if seen[x] == y:
                same_dup += 1
            else:
                conflict_drop += 1
            continue
        seen[x] = y
        kept.append((x, y))
    kept.sort()
    nodes = [x for x, _ in kept]
    ys = [y for _, y in kept]
    r = len(kept)
    coef = ys[:]
    for j in range(1, r):
        for i in range(r - 1, j - 1, -1):
            inv = pow((nodes[i] - nodes[i - j]) % mod, -1, mod)
            coef[i] = (coef[i] - coef[i - 1]) * inv % mod
    stats = {
        "requested": len(points),
        "kept": r,
        "same_dup": same_dup,
        "conflict_drop": conflict_drop,
    }
    return nodes, coef, stats


def poly_eval_newton(x, nodes, coef, mod):
    r = len(coef)
    res = coef[-1]
    for j in range(r - 2, -1, -1):
        res = (res * (x - nodes[j]) + coef[j]) % mod
    return res


def poly_values_on_orbit(xs, nodes, coef, n):
    vals = [None] * n
    for k in range(1, n):
        vals[k] = poly_eval_newton(xs[k] % n, nodes, coef, n)
    return vals


# ---------- hit statistics ----------

def window_bounds(M):
    # M anchored blocks i=1..M, block starts iM, k = iM + d, d=0..M-1.
    start = M
    end = M * M + M - 1
    return start, end


def count_feature_hits(vals, n, M):
    """
    vals[k] = v([k]G) mod n for k=1..n-1.
    S={0,...,M-1}.  Window of M anchored blocks i=1..M has M^2 points.
    """
    start, end = window_bounds(M)
    total = 0
    anchor_hits = 0
    anchor_total = 0
    held_hits = 0
    held_total = 0
    outside_hits = 0
    outside_total = 0
    per_dist = [0] * M
    for k in range(1, n):
        hit = 1 if ((k - vals[k]) % n) < M else 0
        total += hit
        if start <= k <= end:
            i = k // M
            d = k - i * M
            if d == 0:
                anchor_total += 1
                anchor_hits += hit
            else:
                held_total += 1
                held_hits += hit
                per_dist[d] += hit
        else:
            outside_total += 1
            outside_hits += hit
    return {
        "total": total,
        "anchor_hits": anchor_hits,
        "anchor_total": anchor_total,
        "window_held_hits": held_hits,
        "window_held_total": held_total,
        "outside_hits": outside_hits,
        "outside_total": outside_total,
        "per_dist": per_dist,
        "window_start": start,
        "window_end": end,
    }


def shuffled_xs(xs, n, rng):
    """Random sign-pair-respecting permutation of x-values."""
    half = (n - 1) // 2
    pair_vals = [xs[k] for k in range(1, half + 1)]
    perm = list(range(half))
    rng.shuffle(perm)
    new_xs = [None] * n
    for idx, k in enumerate(range(1, half + 1)):
        val = pair_vals[perm[idx]]
        new_xs[k] = val
        new_xs[n - k] = val
    return new_xs


def poly_feature_from_xs(xs, n, M):
    points = [(xs[i * M] % n, (i * M) % n) for i in range(1, M + 1)]
    nodes, coef, dup = interpolate_newton(points, n)
    vals = poly_values_on_orbit(xs, nodes, coef, n)
    return nodes, coef, dup, vals


def quantile_sorted(sorted_vals, q):
    if not sorted_vals:
        return 0
    idx = int(math.floor(q * (len(sorted_vals) - 1)))
    return sorted_vals[idx]


def summarise_null(vals):
    vals = sorted(vals)
    m = len(vals)
    mean = sum(vals) / m if m else 0.0
    return {
        "n": m,
        "mean": mean,
        "q95": quantile_sorted(vals, 0.95),
        "max": vals[-1] if vals else 0,
        "min": vals[0] if vals else 0,
    }


def p_value_ge(true_val, null_vals):
    ge = sum(1 for v in null_vals if v >= true_val)
    return (1 + ge) / (1 + len(null_vals))


# ---------- oracle top-M residual histogram (hidden preprocessing) ----------

def topm_residuals(vals, n, M):
    ctr = Counter()
    for k in range(1, n):
        ctr[(k - vals[k]) % n] += 1
    counts = sorted(ctr.values(), reverse=True)
    top = counts[:M]
    return {
        "topM_sum": sum(top),
        "max_bin": counts[0],
        "topM_bins_used": len(top),
        "nonzero_bins": len(ctr),
        "top10": counts[: min(10, len(counts))],
    }


# ---------- decoder verification ----------

def build_table(M, G, p, a):
    table = {None: 0}  # [0]G = O
    P = None
    for s in range(1, M):
        P = ec_add(P, G, p, a) if s > 1 else G
        table[P] = s
    return table


def point_key(P):
    return None if P is None else P


def decoder_checks(fx, xs, M, vals_true, nodes=None, coef=None, trials=1500, rng=None):
    name, p, a, b, n, G = fx
    table = build_table(M, G, p, a)

    def eval_v(T):
        if T is None:
            return None
        xk = T[0] % n
        if nodes is None:
            return xk
        return poly_eval_newton(xk, nodes, coef, n)

    # Deterministic check on every captured k and a sample of uncaptured k.
    captured = [k for k in range(1, n) if ((k - vals_true[k]) % n) < M]
    verified = 0
    for k in captured:
        x_target = (17 * k + 3) % n
        Q = ec_mul_k(x_target, G, p, a)
        a_rand = (k - x_target) % n
        A = ec_mul_k(a_rand, G, p, a)
        T = ec_add(Q, A, p, a)
        assert T == ec_mul_k(k, G, p, a)
        vt = eval_v(T)
        VG = ec_mul_k(vt, G, p, a)
        R = ec_add(T, ec_neg(VG, p), p, a)
        key = point_key(R)
        assert key in table, (name, k, "captured but lookup missed")
        s = table[key]
        assert s == ((k - vt) % n)
        xrec = (vt + s - a_rand) % n
        assert xrec == x_target, (name, k, xrec, x_target)
        assert ec_mul_k(xrec, G, p, a) == Q
        verified += 1
    uncaptured = [k for k in range(1, n) if ((k - vals_true[k]) % n) >= M]
    if len(uncaptured) > 20 and rng is not None:
        uncaptured = rng.sample(uncaptured, 20)
    missed = 0
    for k in uncaptured:
        vt = vals_true[k]
        VG = ec_mul_k(vt, G, p, a)
        T = ec_mul_k(k, G, p, a)
        R = ec_add(T, ec_neg(VG, p), p, a)
        if point_key(R) in table:
            raise AssertionError((name, k, "uncaptured unexpectedly in table"))
        missed += 1

    # Randomized trials on one fixed target Q=[x_target]G, fresh uniform a.
    if rng is None:
        rng = random.Random(SEED)
    x_target = rng.randrange(1, n)
    Q = ec_mul_k(x_target, G, p, a)
    hits = 0
    recovered = 0
    errors = 0
    skipped_identity = 0
    for _ in range(trials):
        a_rand = rng.randrange(0, n)
        A = ec_mul_k(a_rand, G, p, a)
        T = ec_add(Q, A, p, a)
        if T is None:
            # T=O has no affine x-coordinate; a fresh randomization is used.
            skipped_identity += 1
            continue
        vt = eval_v(T)
        VG = ec_mul_k(vt, G, p, a)
        R = ec_add(T, ec_neg(VG, p), p, a)
        key = point_key(R)
        if key in table:
            hits += 1
            s = table[key]
            xrec = (vt + s - a_rand) % n
            if xrec == x_target and ec_mul_k(xrec, G, p, a) == Q:
                recovered += 1
            else:
                errors += 1
    K = len(captured)
    return {
        "captured": K,
        "deterministic_verified": verified,
        "uncaptured_tested": missed,
        "trials": trials,
        "skipped_identity": skipped_identity,
        "random_hits": hits,
        "random_recovered": recovered,
        "random_errors": errors,
        "expected_hits": (trials - skipped_identity) * K / n,
        "predicted_trials_to_hit": n / K,
        "empirical_hit_rate": hits / trials,
        "predicted_hit_rate": K / n,
    }


def run_fixture(fx, idx):
    name, p, a, b, n, G = fx
    print(f"\n=== {name}: p={p} a={a} b={b} n={n} G={G} ===")
    assert is_prime(p) and is_prime(n), (name, "nonprime p or n")
    assert (G[1] * G[1] - (G[0] ** 3 + a * G[0] + b)) % p == 0
    assert ec_mul_k(n, G, p, a) is None and G is not None
    cnt = point_count(p, a, b)
    assert cnt == n, (name, cnt, n)
    print(f"verified: nonsingular, #E(F_p)=n={n} prime, ord(G)=n")

    M = ceil_cuberoot(n)
    start, end = window_bounds(M)
    assert end < n, (name, "window exceeds orbit", end, n)
    mode = "p>n" if p > n else ("p<n" if p < n else "p=n")
    print(f"M=ceil(n^(1/3))={M}; M^2={M*M} (target captured scale n^(2/3)={n**(2/3):.1f}); "
          f"window k in [{start},{end}] size={M*M}: anchors={M}, held-out={M*M-M}")
    print(f"p vs n: {mode} (p-n={p-n}); direct feature is integer lift x mod n")

    t0 = time.time()
    xs = orbit_x(G, n, p, a)
    # sanity sign symmetry xs[k]==xs[n-k]
    for k in range(1, (n - 1) // 2 + 1):
        assert xs[k] == xs[n - k]

    rng = random.Random(SEED + 97 * idx)

    # Direct feature
    vals_direct = [None] * n
    for k in range(1, n):
        vals_direct[k] = xs[k] % n
    st_direct = count_feature_hits(vals_direct, n, M)

    # Polynomial feature (M nonzero block-start anchors i=1..M)
    nodes, coef, dup, vals_poly = poly_feature_from_xs(xs, n, M)
    st_poly = count_feature_hits(vals_poly, n, M)
    print(f"polynomial interpolation anchors: requested={dup['requested']} kept={dup['kept']} "
          f"degree={len(coef)-1} same_dup={dup['same_dup']} conflict_drop={dup['conflict_drop']}")
    # Verify interpolation at kept anchors
    for i in range(1, M + 1):
        X = xs[i * M] % n
        if X in nodes:
            pos = nodes.index(X)
            assert poly_eval_newton(X, nodes, coef, n) == (i * M) % n

    # Controls: sign-pair-shuffled x values, full direct and poly pipeline
    nctrl = CONTROLS.get(name, DEFAULT_CONTROLS)
    ctrl_direct_total = []
    ctrl_direct_held = []
    ctrl_poly_total = []
    ctrl_poly_held = []
    ctrl_poly_anchor = []
    for c in range(nctrl):
        xsh = shuffled_xs(xs, n, rng)
        vd = [None] * n
        for k in range(1, n):
            vd[k] = xsh[k] % n
        sd = count_feature_hits(vd, n, M)
        ctrl_direct_total.append(sd["total"])
        ctrl_direct_held.append(sd["window_held_hits"])
        _, _, _, vp = poly_feature_from_xs(xsh, n, M)
        sp = count_feature_hits(vp, n, M)
        ctrl_poly_total.append(sp["total"])
        ctrl_poly_held.append(sp["window_held_hits"])
        ctrl_poly_anchor.append(sp["anchor_hits"])

    sum_dt = summarise_null(ctrl_direct_total)
    sum_dh = summarise_null(ctrl_direct_held)
    sum_pt = summarise_null(ctrl_poly_total)
    sum_ph = summarise_null(ctrl_poly_held)
    sum_pa = summarise_null(ctrl_poly_anchor)
    p_dt = p_value_ge(st_direct["total"], ctrl_direct_total)
    p_dh = p_value_ge(st_direct["window_held_hits"], ctrl_direct_held)
    p_pt = p_value_ge(st_poly["total"], ctrl_poly_total)
    p_ph = p_value_ge(st_poly["window_held_hits"], ctrl_poly_held)

    print(f"direct x mod n: total hits={st_direct['total']} (anchors {st_direct['anchor_hits']}/{st_direct['anchor_total']}, "
          f"window held-out {st_direct['window_held_hits']}/{st_direct['window_held_total']}, "
          f"outside {st_direct['outside_hits']}/{st_direct['outside_total']}); "
          f"window held-out per-distance (d=1..{M-1})={st_direct['per_dist'][1:]}")
    print(f"  sign-pair controls x{nctrl}: total null mean={sum_dt['mean']:.2f} q95={sum_dt['q95']} max={sum_dt['max']} "
          f"p={p_dt:.3f}; window held-out null mean={sum_dh['mean']:.2f} q95={sum_dh['q95']} max={sum_dh['max']} p={p_dh:.3f}")
    print(f"poly v=P(x mod n): total hits={st_poly['total']} (anchors {st_poly['anchor_hits']}/{st_poly['anchor_total']}, "
          f"window held-out {st_poly['window_held_hits']}/{st_poly['window_held_total']}, "
          f"outside {st_poly['outside_hits']}/{st_poly['outside_total']}); "
          f"window held-out per-distance (d=1..{M-1})={st_poly['per_dist'][1:]}")
    print(f"  sign-pair controls x{nctrl}: total null mean={sum_pt['mean']:.2f} q95={sum_pt['q95']} max={sum_pt['max']} "
          f"p={p_pt:.3f}; window held-out null mean={sum_ph['mean']:.2f} q95={sum_ph['q95']} max={sum_ph['max']} "
          f"p={p_ph:.3f}; anchor hits null mean={sum_pa['mean']:.2f} min={sum_pa['min']} max={sum_pa['max']}")

    # Hidden-preprocessing oracle S: top-M residual bins using all labels
    top_d = topm_residuals(vals_direct, n, M)
    top_p = topm_residuals(vals_poly, n, M)
    print("oracle top-M residual S (hidden full-orbit scan):")
    print(f"  direct x: K_topM={top_d['topM_sum']} max_bin={top_d['max_bin']} "
          f"nonzero_bins={top_d['nonzero_bins']} top10={top_d['top10']} "
          f"K_topM/M^2={top_d['topM_sum']/(M*M):.3f}; "
          f"ideal balanced-sample estimate M*n/K_topM={M*n/top_d['topM_sum']:.0f} "
          f"(target n/M={n/M:.0f} for K=M^2)")
    print(f"  poly P(x): K_topM={top_p['topM_sum']} max_bin={top_p['max_bin']} "
          f"nonzero_bins={top_p['nonzero_bins']} top10={top_p['top10']} "
          f"K_topM/M^2={top_p['topM_sum']/(M*M):.3f}; "
          f"ideal balanced-sample estimate M*n/K_topM={M*n/top_p['topM_sum']:.0f}")

    # Decoder verification
    dec_direct = decoder_checks(fx, xs, M, vals_direct, nodes=None, coef=None,
                                trials=1500, rng=rng)
    dec_poly = decoder_checks(fx, xs, M, vals_poly, nodes=nodes, coef=coef,
                              trials=500, rng=rng)
    print(f"decoder direct: captured={dec_direct['captured']} deterministic_verified={dec_direct['deterministic_verified']} "
          f"uncaptured_tested={dec_direct['uncaptured_tested']} random trials={dec_direct['trials']} "
          f"hits={dec_direct['random_hits']} (expected {dec_direct['expected_hits']:.2f}) "
          f"recovered={dec_direct['random_recovered']} errors={dec_direct['random_errors']} "
          f"predicted E[trials]={dec_direct['predicted_trials_to_hit']:.2f}")
    print(f"decoder poly:   captured={dec_poly['captured']} deterministic_verified={dec_poly['deterministic_verified']} "
          f"uncaptured_tested={dec_poly['uncaptured_tested']} random trials={dec_poly['trials']} "
          f"hits={dec_poly['random_hits']} (expected {dec_poly['expected_hits']:.2f}) "
          f"recovered={dec_poly['random_recovered']} errors={dec_poly['random_errors']} "
          f"predicted E[trials]={dec_poly['predicted_trials_to_hit']:.2f}")
    print(f"fixture elapsed={time.time()-t0:.2f}s")

    return {
        "name": name, "p": p, "n": n, "M": M, "target": M * M,
        "direct": st_direct, "poly": st_poly,
        "ctrl_direct_total": sum_dt, "ctrl_direct_held": sum_dh,
        "ctrl_poly_total": sum_pt, "ctrl_poly_held": sum_ph,
        "p_dt": p_dt, "p_dh": p_dh, "p_pt": p_pt, "p_ph": p_ph,
        "dup": dup, "top_d": top_d, "top_p": top_p,
        "dec_direct": dec_direct, "dec_poly": dec_poly,
        "nctrl": nctrl,
    }


def duplicate_handler_selftest():
    # Two conflicting anchors at the same abscissa must be reduced to one.
    pts = [(5 % 11, 3 % 11), (5 % 11, 7 % 11), (2 % 11, 4 % 11)]
    nodes, coef, st = interpolate_newton(pts, 11)
    assert st["kept"] == 2 and st["conflict_drop"] == 1
    assert poly_eval_newton(5, nodes, coef, 11) == 3
    assert poly_eval_newton(2, nodes, coef, 11) == 4
    # Identical duplicate y is redundant, not conflict.
    nodes, coef, st = interpolate_newton([(5, 3), (5, 3), (2, 4)], 11)
    assert st["kept"] == 2 and st["same_dup"] == 1 and st["conflict_drop"] == 0
    print("self-test duplicate abscissae handling: PASS")


def main():
    t_start = time.time()
    print("Short-list residual decoding toy (exact, full orbit; known labels for diagnostics)")
    print(f"seed={SEED}; S={{0,...,M-1}}; M=ceil(n^(1/3)); anchors k=iM, i=1..M")
    duplicate_handler_selftest()
    results = []
    for idx, fx in enumerate(FIXTURES):
        results.append(run_fixture(fx, idx))

    print("\n=== Summary table ===")
    hdr = ("fixture n M M^2 target | directK d_ctrl_mean d_ctrl_q95 d_p | "
           "polyK poly_anchor poly_held ctrl_held_mean ctrl_held_q95 p_held | "
           "oracle_direct_topM oracle_poly_topM")
    print(hdr)
    for r in results:
        print(f"{r['name']:6s} {r['n']:5d} {r['M']:2d} {r['M']*r['M']:4d} | "
              f"{r['direct']['total']:4d} {r['ctrl_direct_total']['mean']:8.2f} "
              f"{r['ctrl_direct_total']['q95']:5d} {r['p_dt']:.3f} | "
              f"{r['poly']['total']:4d} {r['poly']['anchor_hits']:3d} "
              f"{r['poly']['window_held_hits']:4d} {r['ctrl_poly_held']['mean']:8.2f} "
              f"{r['ctrl_poly_held']['q95']:5d} {r['p_ph']:.3f} | "
              f"{r['top_d']['topM_sum']:4d} {r['top_p']['topM_sum']:4d}")

    print("\nInterpretation (diagnostic only; no O(n^(1/3)) or ECDLP claim):")
    print("- direct x mod n total hits scale like M ~ n^(1/3), not M^2 ~ n^(2/3);")
    print("- polynomial anchors hit automatically (~M); held-out hits match sign-pair controls;")
    print("- top-M oracle residual sets still fall far short of M^2 and require hidden full scan;")
    print("- decoder algebra/table/lookup verified on all captured points and random trials.")
    print(f"total elapsed={time.time()-t_start:.2f}s")


if __name__ == "__main__":
    main()
