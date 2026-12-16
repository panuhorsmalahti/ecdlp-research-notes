#!/usr/bin/env python3
"""
Ratio-energy diagnostic for multiplicative scalar-coordinate slopes.

For a prime-order elliptic curve E/F_p, a generator G of E(F_p) of order n,
and X_k = canonical_lift(x([k]G)) mod n, discard k=0 (point at infinity) and
all k with X_k == 0.  On the domain D define

    b_s = #{ k in D : k == s X_k (mod n) },      s in F_n,
    H   = sum_s b_s^2.

Equivalently H counts ordered pairs (k,l) in D^2 with k X_l == l X_k (mod n).
This script independently reproduces the six Codex fixtures, runs controls,
and extends the measurement to additional prime-order curves.

It is a diagnostic only, not an ECDLP algorithm or a preprocessing routine:
the computation exhausts the n-1 affine points of the scalar orbit.
"""

from __future__ import annotations

import math
import random
import time


# ---------------------------------------------------------------------------
# basic arithmetic / primality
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


def sqrt_mod(a: int, p: int):
    """Square root in F_p or None (p odd prime). Tonelli-Shanks."""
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
        tt = t * t % p
        while tt != 1:
            tt = tt * tt % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m = i
        c = b * b % p
        t = t * c % p
        r = r * b % p
    return r


def is_on_curve(P, p: int, a: int, b: int) -> bool:
    if P is None:
        return True
    x, y = P
    return (y * y - (x * x % p * x + a * x + b)) % p == 0


def point_add(P, Q, p: int, a: int):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = ((3 * x1 * x1 + a) % p) * pow((2 * y1) % p, -1, p) % p
    else:
        lam = ((y2 - y1) % p) * pow((x2 - x1) % p, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def scalar_mul(k: int, P, p: int, a: int):
    R = None
    Q = P
    while k > 0:
        if k & 1:
            R = point_add(R, Q, p, a)
        Q = point_add(Q, Q, p, a)
        k >>= 1
    return R


def qr_table(p: int) -> bytearray:
    """qr[v] = 1 iff v is a nonzero quadratic residue mod p."""
    qr = bytearray(p)
    for y in range(1, (p + 1) // 2):
        qr[(y * y) % p] = 1
    return qr


def curve_order_with_qr(p: int, a: int, b: int, qr: bytearray) -> int:
    """Exact #E(F_p) for y^2 = x^3 + a x + b via the quadratic character sum."""
    s = 0
    for x in range(p):
        v = (x * x % p * x + a * x + b) % p
        if v:
            s += 1 if qr[v] else -1
    return p + 1 + s


def deterministic_generator(p: int, a: int, b: int, qr: bytearray):
    """First affine point (smallest x, Tonelli root) on the curve."""
    for x in range(p):
        v = (x * x % p * x + a * x + b) % p
        if v and qr[v]:
            y = sqrt_mod(v, p)
            if y is not None and y != 0:
                return (x, y)
    raise RuntimeError("no affine point")


def ceil_n_pow_2_3(n: int) -> int:
    """Smallest integer M with M^3 >= n^2, i.e. M = ceil(n^(2/3))."""
    m = int(round(n ** (2.0 / 3.0)))
    if m < 1:
        m = 1
    while m ** 3 < n * n:
        m += 1
    while m > 1 and (m - 1) ** 3 >= n * n:
        m -= 1
    return m


# ---------------------------------------------------------------------------
# orbit enumeration and ratio histogram
# ---------------------------------------------------------------------------

def enumerate_orbit_metrics(p: int, a: int, b: int, n: int, G):
    """
    Exact orbit traversal k=1..n-1 with per-point curve-membership assertions,
    [n]G=O closure, exact X_k=x([k]G) mod n, symmetric-pair construction of b_s,
    and reduction diagnostics for p>n.

    For odd prime n, k and n-k are paired: x([n-k]G)=x([k]G), hence
    slope(n-k) = -slope(k) mod n.  We enumerate all k=1..n-1 (checking
    membership and closure), build buckets by adding the paired slopes from the
    first half, and check exact symmetry of the canonical lifts.
    """
    assert is_prime(p), "p must be prime"
    assert is_prime(n), "n must be prime"
    assert n != p, "anomalous n=p is excluded"
    assert n > 3 and n % 2 == 1, "n must be odd prime > 3"
    assert (4 * a * a * a + 27 * b * b) % p != 0, "singular curve"
    assert G is not None and is_on_curve(G, p, a, b), "G not on curve"

    qr = qr_table(p)
    order = curve_order_with_qr(p, a, b, qr)
    assert order == n, (order, n)

    # Fast exact order of G: n is prime, G != O; also check [n]G=O.
    assert G != (0,) and scalar_mul(n, G, p, a) is None

    m = (n - 1) // 2
    x_half_by_k = [0] * (m + 1)  # canonical x lifts for k=1..m
    buckets = [0] * n
    half_indices = []
    half_X = []
    inv_half = []
    N = 0
    omit_X0_count = 0
    omit_lifts = set()
    half_reduced_count = 0

    cur = None
    for k in range(1, n):
        cur = point_add(cur, G, p, a)
        assert cur is not None, "orbit hit O early"
        x, y = cur
        # exact membership check for every enumerated point
        assert (y * y - (x * x % p * x + a * x + b)) % p == 0
        assert 0 <= x < p
        X = x % n
        if k <= m:
            x_half_by_k[k] = x
            if x >= n:
                half_reduced_count += 1
            if X == 0:
                omit_X0_count += 1
                omit_lifts.add(x)
            else:
                N += 1
                half_indices.append(k)
                half_X.append(X)
                inv = pow(X, -1, n)
                inv_half.append(inv)
                r = (k * inv) % n
                assert 1 <= r < n
                buckets[r] += 1
                buckets[n - r] += 1
        else:
            # exact symmetry x([n-k]G)=x([k]G), including canonical lifts
            j = n - k
            assert x == x_half_by_k[j], ("x symmetry failed", k, j, x, x_half_by_k[j])
            if X == 0:
                assert j <= m and x_half_by_k[j] % n == 0
                omit_X0_count += 1
                omit_lifts.add(x)
            else:
                assert x_half_by_k[j] % n != 0
                N += 1

    # orbit closure: adding G to [n-1]G=[-1]G gives O
    assert point_add(cur, G, p, a) is None, "orbit did not close at n"
    assert N == n - 1 - omit_X0_count
    assert N % 2 == 0
    assert omit_X0_count == 2 * len(omit_lifts)

    # independently determine multiples of n in [0,p-1] that are affine x's
    mult_lifts = []
    for xm in range(0, p, n):
        v = (xm * xm % p * xm + a * xm + b) % p
        if v == 0:
            raise AssertionError("2-torsion point on odd prime-order curve")
        if qr[v]:
            mult_lifts.append(xm)
    assert set(mult_lifts) == omit_lifts, (mult_lifts, sorted(omit_lifts))
    assert omit_X0_count == 2 * len(mult_lifts)
    assert N == n - 1 - 2 * len(mult_lifts)

    assert sum(buckets) == N
    assert buckets[0] == 0
    assert all(buckets[s] == buckets[n - s] for s in range(1, n))
    assert len(half_indices) == N // 2

    # reduction-diagnostic: duplicates of X mod n among distinct half x-values
    extra_X_dup_half = len(half_X) - len(set(half_X))
    assert extra_X_dup_half >= 0
    if p < n:
        assert extra_X_dup_half == 0

    H = sum(v * v for v in buckets)
    maxb = max(buckets)
    M = ceil_n_pow_2_3(n)
    sorted_b = sorted(buckets, reverse=True)
    topM = sum(sorted_b[:M])
    assert topM * topM <= M * H, "Cauchy-Schwarz coverage check failed"

    return {
        "buckets": buckets,
        "N": N,
        "omit_total": n - N,
        "omit_X0_count": omit_X0_count,
        "mult_lifts": tuple(mult_lifts),
        "H": H,
        "maxb": maxb,
        "M": M,
        "topM": topM,
        "half_indices": half_indices,
        "half_X": half_X,
        "inv_half": inv_half,
        "half_reduced_count": half_reduced_count,
        "extra_X_dup_half": extra_X_dup_half,
        "p_minus_n": p - n,
        "sorted_buckets": sorted_b,
    }


def permutation_control(n: int, half_indices, inv_half, actual_H: int,
                        actual_maxb: int, trials: int, rng: random.Random):
    """
    Symmetry-preserving random permutation control.

    Randomly permute the multiset of nonzero X values among the half-domain
    labels (equivalently among the +/- pairs), keeping the exact full marginal
    multiset and the exact X_{n-k}=X_k symmetry.  The expected H is ~2n.
    Computes also mean control max bucket.
    """
    invs = list(inv_half)
    ctrl_H = []
    ctrl_max = []
    for _ in range(trials):
        rng.shuffle(invs)
        b = [0] * n
        for k, inv in zip(half_indices, invs):
            r = (k * inv) % n
            b[r] += 1
            b[n - r] += 1
        hp = 0
        for v in b:
            hp += v * v
        ctrl_H.append(hp)
        ctrl_max.append(max(b))
    mean_h = sum(ctrl_H) / trials
    var_h = sum((h - mean_h) ** 2 for h in ctrl_H) / (trials - 1) if trials > 1 else 0.0
    sd_h = math.sqrt(var_h)
    z = (actual_H - mean_h) / sd_h if sd_h > 0 else 0.0
    mean_max = sum(ctrl_max) / trials
    return {
        "ctrl_H_mean": mean_h,
        "ctrl_H_sd": sd_h,
        "ctrl_H_min": min(ctrl_H),
        "ctrl_H_max": max(ctrl_H),
        "z_H": z,
        "ctrl_max_mean": mean_max,
        "ctrl_max_min": min(ctrl_max),
        "ctrl_max_max": max(ctrl_max),
    }


# ---------------------------------------------------------------------------
# fixture / additional curve definitions
# ---------------------------------------------------------------------------

FIXTURES = [
    # label, p, n, a, G (given by Codex; b inferred uniquely below)
    ("F1", 2089, 2153, 1, (2088, 2087)),
    ("F2", 8209, 8111, 1, (8208, 8203)),
    ("F3", 32803, 32533, 1, (32799, 26739)),
    ("F4", 2089, 2143, 0, (2088, 1779)),
    ("F5", 8209, 8293, 0, (8208, 5341)),
    ("F6", 32803, 32497, 0, (32802, 22454)),
]

# Additional ordinary prime-order curves found by deterministic small-(a,b)
# scans over primes p and exact character-sum order counting; re-verified in
# full at runtime.  G is chosen by deterministic_generator().
ADDITIONAL = [
    # label, p, a, b, n
    ("A1", 40009, 1, 12, 39901),
    ("A2", 40009, 1, 46, 40111),
    ("A3", 100003, 1, 5, 99707),
    ("A4", 100003, 1, 25, 100363),
    ("A5", 250007, 1, 49, 249607),
    ("A6", 250007, 1, 90, 250091),
    ("J1", 55009, 0, 7, 54541),
    ("J2", 55057, 0, 10, 55243),
    ("J3", 140053, 0, 5, 139939),
    ("J4", 140197, 0, 6, 140893),
]


def generate_random_small_curves(seed: int, count: int,
                                  p_lo: int = 500, p_hi: int = 6000):
    """Deterministic seeded random small ordinary prime-order curves."""
    rng = random.Random(seed)
    out = []
    while len(out) < count:
        p = rng.randrange(p_lo, p_hi)
        if p < 5 or not is_prime(p):
            continue
        a = rng.randrange(0, p)
        b = rng.randrange(1, p)
        if (4 * a * a * a + 27 * b * b) % p == 0:
            continue
        qr = qr_table(p)
        n = curve_order_with_qr(p, a, b, qr)
        if n == p or not is_prime(n):
            continue
        out.append((p, a, b, n))
    return out


# ---------------------------------------------------------------------------
# reporting helpers
# ---------------------------------------------------------------------------

def analyze_full(label: str, rel: str, p: int, a: int, b: int, n: int, G,
                 trials: int, rng_seed: int):
    m = enumerate_orbit_metrics(p, a, b, n, G)
    ctrl = permutation_control(n, m["half_indices"], m["inv_half"],
                               m["H"], m["maxb"], trials, random.Random(rng_seed))
    row = {
        "label": label, "rel": rel, "p": p, "a": a, "b": b, "n": n, "G": G,
        **m, **ctrl,
    }
    return row


def fmt_ratio(x: float) -> str:
    return f"{x:.4f}"


def loglog_fit(xs, ys):
    lx = [math.log(x) for x in xs]
    ly = [math.log(y) for y in ys]
    mx = sum(lx) / len(lx)
    my = sum(ly) / len(ly)
    sxx = sum((u - mx) ** 2 for u in lx)
    sxy = sum((u - mx) * (v - my) for u, v in zip(lx, ly))
    slope = sxy / sxx
    intercept = my - slope * mx
    ss_tot = sum((v - my) ** 2 for v in ly)
    ss_res = sum((v - (intercept + slope * u)) ** 2 for u, v in zip(lx, ly))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 1.0
    return slope, intercept, r2


def main():
    t_start = time.perf_counter()
    BASE_SEED = 20261216
    TRIALS = 99

    print("=" * 78)
    print("Ratio-energy diagnostic: H = sum_s b_s^2, b_s = #{k in D: k=s X_k mod n}")
    print("=" * 78)
    print("Definitions:")
    print("  X_k = lift(x([k]G)) mod n in {0,...,n-1}; canonical lift in {0,...,p-1}.")
    print("  k=0 (point at infinity) omitted; all k with X_k=0 omitted.")
    print("  D = {k in {1,...,n-1}: X_k != 0}; N=|D|; omitted total (from n) = n-N.")
    print("  b_s = #{k in D: k == s X_k mod n}; b_0=0; H = sum_{s in F_n} b_s^2.")
    print(f"  Deterministic control trials B={TRIALS}; base seed={BASE_SEED}.")
    print("  This is an exhaustive-orbit diagnostic, not solver preprocessing.")
    print()

    structured_rows = []

    # ---------------- six Codex fixtures ----------------
    print("-" * 78)
    print("1. Six Codex fixtures: inferred b, exact verification, energy")
    print("-" * 78)
    fixture_rows = []
    for idx, (label, p, n, a, G) in enumerate(FIXTURES):
        # b is uniquely forced by G on y^2=x^3+a x+b
        b = (G[1] * G[1] - G[0] ** 3 - a * G[0]) % p
        rel = "p<n" if p < n else "p>n"
        row = analyze_full(label, rel, p, a, b, n, G,
                           TRIALS, BASE_SEED + 17 * (idx + 1))
        fixture_rows.append(row)
        structured_rows.append(row)
        print(f"{label}: p={p} n={n} a={a} b={b} ({rel}) | G={G}")
        print(f"    checks: p prime={is_prime(p)}, n prime={is_prime(n)}, "
              f"G on curve={is_on_curve(G,p,a,b)}, #E=n exact=True, "
              f"[n]G=O closure=True, every point on curve=True")
        print(f"    N={row['N']}  omitted_total(n-N)={row['omit_total']} "
              f"(k=0:1 + X_k=0 count:{row['omit_X0_count']})  "
              f"multiples of n that are x-lifts={list(row['mult_lifts'])}")
        print(f"    H={row['H']}  H/n={row['H']/n:.6f}  maxb={row['maxb']}  "
              f"M=ceil(n^(2/3))={row['M']}  topM={row['topM']}  "
              f"topM/n={row['topM']/n:.6f}  topM/sqrt(MH)="
              f"{row['topM']/math.sqrt(row['M']*row['H']):.6f}")
        print(f"    perm-control(B={TRIALS}): mean H/n={row['ctrl_H_mean']/n:.6f} "
              f"sd H={row['ctrl_H_sd']:.2f} z(H)={row['z_H']:+.3f} "
              f"mean maxb={row['ctrl_max_mean']:.3f} "
              f"(range {row['ctrl_max_min']}..{row['ctrl_max_max']})")
    print()

    print("Fixture summary table (exact values):")
    print(f"{'lbl':>3} {'p':>6} {'n':>6} {'rel':>3} {'a':>2} {'b':>3} "
          f"{'N':>6} {'omit':>4} {'X0':>2} {'H':>7} {'H/n':>8} {'max':>3} "
          f"{'M':>4} {'topM':>5} {'topM/n':>8} {'ctrlH/n':>8} {'zH':>7} {'ctrlMax':>7}")
    for r in fixture_rows:
        print(f"{r['label']:>3} {r['p']:>6} {r['n']:>6} {r['rel']:>3} "
              f"{r['a']:>2} {r['b']:>3} {r['N']:>6} {r['omit_total']:>4} "
              f"{r['omit_X0_count']:>2} {r['H']:>7} {r['H']/r['n']:>8.4f} "
              f"{r['maxb']:>3} {r['M']:>4} {r['topM']:>5} "
              f"{r['topM']/r['n']:>8.4f} {r['ctrl_H_mean']/r['n']:>8.4f} "
              f"{r['z_H']:>+7.3f} {r['ctrl_max_mean']:>7.3f}")
    print()

    print("Codex table reproduction check:")
    codex_ref = {  # label: (H/n rounded to 3dp from Codex, largest bucket)
        "F1": (1.972, 6), "F2": (1.967, 6), "F3": (2.006, 8),
        "F4": (1.877, 5), "F5": (2.021, 6), "F6": (2.003, 6),
    }
    for r in fixture_rows:
        ref_hn, ref_max = codex_ref[r["label"]]
        exact_hn = r["H"] / r["n"]
        got_hn = round(exact_hn, 3)
        diff = exact_hn - ref_hn
        print(f"  {r['label']}: exact H/n={exact_hn:.6f} (3dp {got_hn:.3f}) "
              f"vs Codex {ref_hn:.3f} (diff={diff:+.6f}); "
              f"maxb={r['maxb']} vs {ref_max} (equal={r['maxb']==ref_max})")
    print("  F5 note: exact 16756/8293=2.020499... rounds to 2.020 at 3 dp; ")
    print("  Codex's displayed 2.021 is consistent with double rounding via 2.0205.")
    print("  All other H/n entries match at the displayed 3-dp precision; all maxb match.")
    print()

    # ---------------- obtained-b verification uniqueness ----------------
    print("Note on b inference: for each fixture G=(x,y), b = y^2 - x^3 - a x mod p")
    print("is unique.  Independently, the exact order count #E(F_p)=n is verified")
    print("for that b, and G is on the curve with order n; no search ambiguity remains.")
    print("  inferred b values:", [r["b"] for r in fixture_rows])
    print()

    # ---------------- controls: generator invariance ----------------
    print("-" * 78)
    print("2. Control: generator changes G'=[u]G")
    print("   Slopes satisfy r'_k = u^{-1} r_{u k}, hence b'_s = b_{u s};")
    print("   H, max bucket, top-M mass, omitted count and sorted buckets invariant.")
    print("-" * 78)
    for r in fixture_rows:
        p, a, b, n, G = r["p"], r["a"], r["b"], r["n"], r["G"]
        for u in (2, 3, 5):
            G2 = scalar_mul(u % n, G, p, a)
            assert G2 is not None
            m2 = enumerate_orbit_metrics(p, a, b, n, G2)
            assert m2["buckets"] == [r["buckets"][(u * s) % n] for s in range(n)]
            assert m2["H"] == r["H"] and m2["maxb"] == r["maxb"]
            assert m2["topM"] == r["topM"] and m2["omit_total"] == r["omit_total"]
            assert m2["sorted_buckets"] == r["sorted_buckets"]
        print(f"  {r['label']}: u in {{2,3,5}} -> b'_s=b_(us), sorted buckets, "
              f"H={r['H']}, maxb={r['maxb']}, topM={r['topM']} all identical")
    print()

    # ---------------- controls: planted positive X_k=k ----------------
    print("-" * 78)
    print("3. Control: planted X_k=k (k=1..n-1) -> one slope s=1, H=(n-1)^2")
    print("-" * 78)
    for label, n in (("F1_n", 2153), ("F6_n", 32497), ("A5_n", 249607)):
        # synthetic planted array, handled directly without orbit enumeration
        Np = n - 1
        buckets_p = [0] * n
        for k in range(1, n):
            # X_k = k mod n -> slope s = k / X_k = 1
            Xk = k % n
            s = k * pow(Xk, -1, n) % n
            buckets_p[s] += 1
        Hp = sum(v * v for v in buckets_p)
        maxp = max(buckets_p)
        Mp = ceil_n_pow_2_3(n)
        topMp = sum(sorted(buckets_p, reverse=True)[:Mp])
        assert buckets_p[1] == n - 1 and maxp == n - 1
        assert Hp == (n - 1) ** 2
        assert topMp == n - 1
        print(f"  {label}: n={n} N={Np} H={Hp} H=(n-1)^2={Hp==(Np)**2} "
              f"H/n={Hp/n:.4f} maxb={maxp} topM={topMp} "
              f"topM/sqrt(MH)={topMp/math.sqrt(Mp*Hp):.6f} "
              f"topM^2<=MH={topMp*topMp<=Mp*Hp}")
    print()

    # ---------------- additional structured curves ----------------
    print("-" * 78)
    print("4. Additional structured ordinary prime-order curves (a=1 and j=0)")
    print("-" * 78)
    additional_rows = []
    for idx, (label, p, a, b, n) in enumerate(ADDITIONAL):
        qr = qr_table(p)
        G = deterministic_generator(p, a, b, qr)
        rel = "p<n" if p < n else "p>n"
        row = analyze_full(label, rel, p, a, b, n, G,
                           TRIALS, BASE_SEED + 1009 * (idx + 1))
        additional_rows.append(row)
        structured_rows.append(row)
        print(f"{label}: p={p} n={n} a={a} b={b} ({rel}) G={G} "
              f"| H={row['H']} H/n={row['H']/n:.6f} maxb={row['maxb']} "
              f"M={row['M']} topM={row['topM']} topM/n={row['topM']/n:.6f} "
              f"ctrlH/n={row['ctrl_H_mean']/n:.4f} zH={row['z_H']:+.3f} "
              f"ctrlMax={row['ctrl_max_mean']:.3f}")
    print()

    print("Additional structured summary table:")
    print(f"{'lbl':>3} {'p':>6} {'n':>6} {'rel':>3} {'a':>2} {'b':>3} "
          f"{'N':>6} {'omit':>4} {'X0':>2} {'H':>8} {'H/n':>8} {'max':>3} "
          f"{'M':>4} {'topM':>6} {'topM/n':>8} {'ctrlH/n':>8} {'zH':>7} {'ctrlMax':>7}")
    for r in additional_rows:
        print(f"{r['label']:>3} {r['p']:>6} {r['n']:>6} {r['rel']:>3} "
              f"{r['a']:>2} {r['b']:>3} {r['N']:>6} {r['omit_total']:>4} "
              f"{r['omit_X0_count']:>2} {r['H']:>8} {r['H']/r['n']:>8.4f} "
              f"{r['maxb']:>3} {r['M']:>4} {r['topM']:>6} "
              f"{r['topM']/r['n']:>8.4f} {r['ctrl_H_mean']/r['n']:>8.4f} "
              f"{r['z_H']:>+7.3f} {r['ctrl_max_mean']:>7.3f}")
    print()

    # ---------------- random small curves ----------------
    print("-" * 78)
    print("5. Seeded random small ordinary prime-order curves")
    print("-" * 78)
    small_specs = generate_random_small_curves(BASE_SEED ^ 0x5A5A, 12, 500, 6000)
    small_rows = []
    for idx, (p, a, b, n) in enumerate(small_specs):
        qr = qr_table(p)
        G = deterministic_generator(p, a, b, qr)
        rel = "p<n" if p < n else "p>n"
        label = f"R{idx+1:02d}"
        row = analyze_full(label, rel, p, a, b, n, G,
                           TRIALS, BASE_SEED + 50021 * (idx + 1))
        small_rows.append(row)
        print(f"{label}: p={p} n={n} a={a} b={b} ({rel}) G={G} "
              f"| N={row['N']} omit={row['omit_total']} H={row['H']} "
              f"H/n={row['H']/n:.4f} maxb={row['maxb']} M={row['M']} "
              f"topM={row['topM']} topM/n={row['topM']/n:.4f} "
              f"ctrlH/n={row['ctrl_H_mean']/n:.4f} zH={row['z_H']:+.2f} "
              f"ctrlMax={row['ctrl_max_mean']:.2f}")
    print()
    if small_rows:
        hn = [r["H"] / r["n"] for r in small_rows]
        zs = [r["z_H"] for r in small_rows]
        tm = [r["topM"] / r["n"] for r in small_rows]
        mx = [r["maxb"] for r in small_rows]
        print(f"Random small ensemble summary (m={len(small_rows)}): "
              f"H/n min={min(hn):.4f} mean={sum(hn)/len(hn):.4f} max={max(hn):.4f}; "
              f"zH mean={sum(zs)/len(zs):+.3f} range [{min(zs):+.2f},{max(zs):+.2f}]; "
              f"maxb range {min(mx)}..{max(mx)}; "
              f"topM/n range {min(tm):.4f}..{max(tm):.4f}")
        print()

    # ---------------- p>n reduction diagnostics ----------------
    print("-" * 78)
    print("6. p>n canonical-lift reduction diagnostics (structured rows)")
    print("-" * 78)
    print(f"{'lbl':>3} {'p':>6} {'n':>6} {'p-n':>4} {'omit':>4} {'X0':>2} "
          f"{'multLifts':>22} {'halfRed':>7} {'extraXdup':>9} {'H/n':>8} {'ctrlH/n':>8} {'zH':>7}")
    for r in structured_rows:
        if r["p"] > r["n"]:
            print(f"{r['label']:>3} {r['p']:>6} {r['n']:>6} {r['p_minus_n']:>4} "
                  f"{r['omit_total']:>4} {r['omit_X0_count']:>2} "
                  f"{str(list(r['mult_lifts'])):>22} {r['half_reduced_count']:>7} "
                  f"{r['extra_X_dup_half']:>9} {r['H']/r['n']:>8.4f} "
                  f"{r['ctrl_H_mean']/r['n']:>8.4f} {r['z_H']:>+7.3f}")
    print()
    pn = [r for r in structured_rows if r["p"] < r["n"]]
    pg = [r for r in structured_rows if r["p"] > r["n"]]
    print(f"Structured p<n rows={len(pn)}, extraXdup all zero={all(r['extra_X_dup_half']==0 for r in pn)}, "
          f"mean H/n={sum(r['H']/r['n'] for r in pn)/len(pn):.4f}, "
          f"mean zH={sum(r['z_H'] for r in pn)/len(pn):+.3f}")
    print(f"Structured p>n rows={len(pg)}, mean extraXdup="
          f"{sum(r['extra_X_dup_half'] for r in pg)/len(pg):.2f}, "
          f"mean H/n={sum(r['H']/r['n'] for r in pg)/len(pg):.4f}, "
          f"mean zH={sum(r['z_H'] for r in pg)/len(pg):+.3f}")
    print()

    # ---------------- scaling summaries ----------------
    print("-" * 78)
    print("7. Scaling summaries (descriptive finite-sample fits only)")
    print("-" * 78)
    fit_rows = structured_rows
    ns = [r["n"] for r in fit_rows]
    Hns = [r["H"] / r["n"] for r in fit_rows]
    Hs = [float(r["H"]) for r in fit_rows]
    top_frac = [r["topM"] / r["n"] for r in fit_rows]
    s1, i1, r21 = loglog_fit(ns, Hns)
    s2, i2, r22 = loglog_fit(ns, Hs)
    s3, i3, r23 = loglog_fit(ns, top_frac)
    print(f"Structured rows (fixtures+additional, m={len(fit_rows)}, n={min(ns)}..{max(ns)}):")
    print(f"  log(H/n) vs log(n): slope={s1:+.4f}, R^2={r21:.4f} "
          f"(expected ~0 if H~2n)")
    print(f"  log(H)   vs log(n): slope={s2:+.4f}, R^2={r22:.4f} "
          f"(expected ~1 if H~2n)")
    print(f"  log(topM/n) vs log(n): slope={s3:+.4f}, R^2={r23:.4f}")
    hn_struct = [r["H"] / r["n"] for r in structured_rows]
    z_struct = [r["z_H"] for r in structured_rows]
    print(f"  all structured H/n: min={min(hn_struct):.4f} "
          f"mean={sum(hn_struct)/len(hn_struct):.4f} max={max(hn_struct):.4f}")
    print(f"  all structured zH: mean={sum(z_struct)/len(z_struct):+.3f}, "
          f"range [{min(z_struct):+.2f},{max(z_struct):+.2f}]")
    print(f"  all structured observed H below control mean: "
          f"{sum(1 for r in structured_rows if r['H'] < r['ctrl_H_mean'])}/{len(structured_rows)}")
    print(f"  all structured maxb: range {min(r['maxb'] for r in structured_rows)}.."
          f"{max(r['maxb'] for r in structured_rows)}; control mean range "
          f"{min(r['ctrl_max_mean'] for r in structured_rows):.2f}.."
          f"{max(r['ctrl_max_mean'] for r in structured_rows):.2f}")
    print(f"  all structured topM/n: range "
          f"{min(top_frac):.4f}..{max(top_frac):.4f}; "
          f"all topM^2<=M*H: {all(r['topM']**2 <= r['M']*r['H'] for r in fit_rows)}")
    print("  Observed H/n straddles 2 with no visible excess over the marginal-preserving")
    print("  permutation controls; this is finite-sample evidence only, not a proof.")
    print()

    # all rows including random small fit
    all_rows = structured_rows + small_rows
    ns_a = [r["n"] for r in all_rows]
    Hns_a = [r["H"] / r["n"] for r in all_rows]
    s4, i4, r24 = loglog_fit(ns_a, Hns_a)
    print(f"All measured rows incl. random small (m={len(all_rows)}): "
          f"log(H/n) vs log(n) slope={s4:+.4f}, R^2={r24:.4f}; "
          f"mean H/n={sum(Hns_a)/len(Hns_a):.4f}, "
          f"range {min(Hns_a):.4f}..{max(Hns_a):.4f}")
    print(f"All measured mean zH={sum(r['z_H'] for r in all_rows)/len(all_rows):+.3f}; "
          f"observed H below ctrl mean "
          f"{sum(1 for r in all_rows if r['H'] < r['ctrl_H_mean'])}/{len(all_rows)}")
    print()

    # final cost / runtime
    elapsed = time.perf_counter() - t_start
    print("-" * 78)
    print(f"Runtime (internal): {elapsed:.2f} s; rows measured={len(all_rows)}; "
          f"control trials per row B={TRIALS}; seed={BASE_SEED}")
    print("Diagnostic cost: exhaustive orbit n-1 group additions + histogram, "
          "O(p+n log n) time / O(p+n) space; excluded as solver preprocessing.")
    print("No O(n^(1/3)) or ECDLP algorithm claim is made.")
    print("-" * 78)


if __name__ == "__main__":
    main()
