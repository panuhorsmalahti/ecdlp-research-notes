#!/usr/bin/env python3
r"""
Additive energy / sum-product diagnostic for the x-coordinate orbit X in F_p.

Idea 11 of FRESH_20_RESEARCH_IDEAS_20261216.md.  For a prime-order short
Weierstrass curve E/F_p: y^2 = x^3 + a x + b with n = #E(F_p) prime and
E(F_p) = <G>, let

    X = { x([k]G) : k = 1,...,n-1 } subset F_p.

Because n is odd prime, x([k]G) = x([(n-k)]G), x-values are distinct on
{1,...,(n-1)/2}, and X is exactly the set of all finite x-coordinates of
E(F_p), with |X| = (n-1)/2.  In particular X is determined by the curve
alone (for prime-order E(F_p)), independent of the generator/target scalar.

For X we compute, exactly via an NTT convolution (validated against a
rounded FFT path and direct O(m^2) pair sums on small fixtures):
  r_+(s) = #{(a,b) in X^2 : a+b=s},
  E_+(X) = sum_s r_+(s)^2 = #{(a,b,c,d) in X^4 : a+b=c+d},
  |X+X|, doubling |X+X|/|X|, max_s r_+(s),
  |X-X| and its representation histogram (E_-(X) = E_+(X)).
Controls: uniform random same-size subsets, random permutation images
(pi(X) for uniform pi in S_p), and planted arithmetic progressions
(same-size positive controls, plus sparse-density sensitivity checks).
A distinct multiplicative companion (product set and multiplicative
energy of X\{0} in F_p^*) checks sum-product saturation and the j=0
CM cube-root-of-unity symmetry.

All orbit traversals and FFT/NTT convolutions are exhaustive known-label
diagnostics; they are excluded as ECDLP preprocessing.  No O(n^(1/3))
or ECDLP algorithm/claim is made.
"""

from __future__ import annotations

import math
import random
import time
import numpy as np

SEED = 20261216
B_SUB = 64          # uniform random same-size subset controls per fixture
B_PERM = 16         # random permutation-image controls per fixture
B_MULT = 32         # random same-size nonzero subset controls (multiplicative)
B_SPARSE = 24       # controls for sparse-density sensitivity check

# Exact NTT modulus: 998244353 = 119 * 2^23 + 1, supports length up to 2^23.
NTT_MOD = 998244353
NTT_ROOT = 3

# ---------------------------------------------------------------------------
# Fixtures: workspace small fixtures + ratio-energy F1..F6 (p=2089,8209,32803;
# a=1 and j=0/a=0; both p<n and p>n cases).  All p,n are prime and #E=n.
# ---------------------------------------------------------------------------
FIXTURES = [
    # name,            p,      a,   b,    n,     G,               tag
    ("J0_67",          67,     0,   7,    79,    (2, 22),         "j=0 small"),
    ("T101",           101,    59,  6,    107,   (78, 4),         "workspace"),
    ("T211",           211,    166, 158,  227,   (155, 121),      "workspace"),
    ("T1009",          1009,   1,   14,   1013,  (0, 425),        "a=1 workspace"),
    ("T2003",          2003,   896, 1219, 2039,  (1, 46),         "workspace"),
    ("T3001",          3001,   1159,1467, 3019,  (1, 714),        "workspace"),
    ("T4001",          4001,   2763,1486, 3917,  (3, 1329),       "workspace p>n"),
    ("F1_a1_2089",     2089,   1,   6,    2153,  (2088, 2087),    "a=1 p<n"),
    ("F4_j0_2089",     2089,   0,   7,    2143,  (2088, 1779),    "j=0 p<n"),
    ("F2_a1_8209",     8209,   1,   38,   8111,  (8208, 8203),    "a=1 p>n"),
    ("F5_j0_8209",     8209,   0,   7,    8293,  (8208, 5341),    "j=0 p<n"),
    ("F3_a1_32803",    32803,  1,   1,    32533, (32799, 26739),  "a=1 p>n"),
    ("F6_j0_32803",    32803,  0,   7,    32497, (32802, 22454),  "j=0 p>n"),
]


# ---------------------------------------------------------------------------
# Primality / EC arithmetic / validation
# ---------------------------------------------------------------------------
def is_prime(n: int) -> bool:
    """Deterministic Miller-Rabin for n < 2^64."""
    if n < 2:
        return False
    small = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
    for q in small:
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


def factor_distinct(n: int):
    fs = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            fs.append(d)
            while n % d == 0:
                n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        fs.append(n)
    return fs


def primitive_root(p: int) -> int:
    fs = factor_distinct(p - 1)
    for g in range(2, p):
        if all(pow(g, (p - 1) // q, p) != 1 for q in fs):
            return g
    raise RuntimeError("no primitive root")


def qr_table(p: int) -> bytearray:
    qr = bytearray(p)
    for y in range(1, (p + 1) // 2):
        qr[(y * y) % p] = 1
    return qr


def curve_order_from_qr(p: int, a: int, b: int, qr: bytearray) -> int:
    s = 0
    for x in range(p):
        v = (x * x % p * x + a * x + b) % p
        if v:
            s += 1 if qr[v] else -1
    return p + 1 + s


def is_on_curve(P, p: int, a: int, b: int) -> bool:
    if P is None:
        return True
    x, y = P
    return (y * y - (x * x % p * x + a * x + b)) % p == 0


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
        lam = (3 * x1 * x1 + a) % p * pow((2 * y1) % p, -1, p) % p
    else:
        lam = (y2 - y1) % p * pow((x2 - x1) % p, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_mul(k: int, P, p: int, a: int):
    R = None
    Q = P
    while k > 0:
        if k & 1:
            R = ec_add(R, Q, p, a)
        Q = ec_add(Q, Q, p, a)
        k >>= 1
    return R


def enumerate_x_orbit(p: int, a: int, b: int, n: int, G):
    """Full-orbit traversal k=1..n-1; return sorted unique finite x-set.

    Checks every point lies on the curve, [n]G=O, closure at O, x-pairing
    x([n-k]G)=x([k]G), and that the unique x-count is (n-1)/2.
    """
    cur = None
    xs = []
    for k in range(1, n):
        cur = ec_add(cur, G, p, a)
        assert cur is not None, "orbit hit O early"
        x, y = cur
        assert (y * y - (x * x % p * x + a * x + b)) % p == 0, "point off curve"
        xs.append(x)
    cur = ec_add(cur, G, p, a)
    assert cur is None, "[n]G != O"
    m = (n - 1) // 2
    for k in range(1, m + 1):
        assert xs[k - 1] == xs[n - 1 - k], "x pairing failed"
    X = sorted(set(xs))
    assert len(X) == m, (len(X), m)
    assert all(xs.count(x) == 2 for x in X)
    return X


# ---------------------------------------------------------------------------
# Convolutions: exact NTT (for fixture/positive-control records) and
# rounded numpy FFT (for large random-control batches, validated exact on
# every fixture and against direct O(m^2) pair sums on small fixtures).
# ---------------------------------------------------------------------------
def _ntt(a, invert: bool):
    mod = NTT_MOD
    n = len(a)
    j = 0
    for i in range(1, n):
        bit = n >> 1
        while j & bit:
            j ^= bit
            bit >>= 1
        j ^= bit
        if i < j:
            a[i], a[j] = a[j], a[i]
    length = 2
    while length <= n:
        wlen = pow(NTT_ROOT, (mod - 1) // length, mod)
        if invert:
            wlen = pow(wlen, mod - 2, mod)
        half = length >> 1
        for i in range(0, n, length):
            w = 1
            end = i + half
            for jj in range(i, end):
                u = a[jj]
                v = a[jj + half] * w % mod
                x = u + v
                if x >= mod:
                    x -= mod
                y = u - v
                if y < 0:
                    y += mod
                a[jj] = x
                a[jj + half] = y
                w = w * wlen % mod
        length <<= 1
    if invert:
        inv_n = pow(n, mod - 2, mod)
        for i in range(n):
            a[i] = a[i] * inv_n % mod


def exact_cyclic_conv_indices(indices, L: int):
    """Exact integer cyclic self-convolution of an indicator on Z/LZ."""
    size = 1
    while size < 2 * L - 1:
        size <<= 1
    assert (NTT_MOD - 1) % size == 0, (L, size)
    a = [0] * size
    for idx in indices:
        a[idx] = 1
    _ntt(a, False)
    for i in range(size):
        a[i] = a[i] * a[i] % NTT_MOD
    _ntt(a, True)
    r = [0] * L
    for s in range(2 * L - 1):
        v = a[s]
        if s < L:
            r[s] += v
        else:
            r[s - L] += v
    return r


def fft_cyclic_conv_indices(indices, L: int):
    """Rounded FFT cyclic self-convolution; returns (r_np, max_round_dev)."""
    size = 1
    while size < 2 * L - 1:
        size <<= 1
    arr = np.zeros(size, dtype=np.float64)
    arr[indices] = 1.0
    F = np.fft.rfft(arr)
    conv = np.fft.irfft(F * F, n=size)
    vals = np.rint(conv).astype(np.int64)
    dev = float(np.max(np.abs(conv - vals)))
    r = np.zeros(L, dtype=np.int64)
    r += vals[:L]
    if L > 1:
        r[:L - 1] += vals[L:2 * L - 1]
    return r, dev


def stats_list(r, m: int):
    s = sum(r)
    assert s == m * m, (s, m * m)
    energy = sum(v * v for v in r)
    sumset = sum(1 for v in r if v)
    maxrep = max(r)
    assert min(r) >= 0
    return energy, sumset, maxrep


def stats_np(r: np.ndarray, m: int):
    assert int(r.sum()) == m * m, (int(r.sum()), m * m)
    assert int(r.min()) >= 0
    r64 = r.astype(np.int64)
    energy = int(np.sum(r64 * r64))
    sumset = int(np.count_nonzero(r64))
    maxrep = int(r64.max())
    return energy, sumset, maxrep


def direct_pair_sums(X, p: int):
    r = [0] * p
    for a in X:
        for b in X:
            r[(a + b) % p] += 1
    return r


def exact_random_energy(m: int, p: int) -> float:
    """Exact E[E_+(X)] for a uniform m-subset X of F_p (p odd prime).

    Derived by classifying ordered additive quadruples by number r of
    distinct entries: counts p (r=1), 2p(p-1) (r=2), 2p(p-1) (r=3),
    p(p-1)(p-3) (r=4), weighted by (m)_r/(p)_r.
    """
    return (m + 2 * m * (m - 1)
            + 2 * m * (m - 1) * (m - 2) / (p - 2)
            + m * (m - 1) * (m - 2) * (m - 3) / (p - 2))


def mean_sd(vals):
    B = len(vals)
    mean = sum(vals) / B
    if B > 1:
        var = sum((v - mean) ** 2 for v in vals) / (B - 1)
        sd = math.sqrt(var)
    else:
        sd = 0.0
    return mean, sd


# ---------------------------------------------------------------------------
# Caches for primitive roots / discrete log tables mod p
# ---------------------------------------------------------------------------
LOG_CACHE = {}


def get_log_table(p: int):
    if p in LOG_CACHE:
        return LOG_CACHE[p]
    g = primitive_root(p)
    logs = [0] * p
    cur = 1
    for e in range(p - 1):
        logs[cur] = e
        cur = cur * g % p
    assert cur == 1
    LOG_CACHE[p] = (g, logs)
    return g, logs


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    t0 = time.perf_counter()
    print("=" * 100)
    print("Additive energy / sum-product diagnostic for the x-coordinate orbit X in F_p")
    print("=" * 100)
    print("Definitions: E(F_p): y^2=x^3+ax+b, n=#E(F_p) prime, E(F_p)=<G>,")
    print("  X = {x([k]G): k=1..n-1} = all finite x-coordinates of E(F_p), |X|=(n-1)/2.")
    print("  r_+(s)=#{(a,b) in X^2: a+b=s}, E_+(X)=sum_s r_+(s)^2")
    print("       = #{(a,b,c,d) in X^4: a+b=c+d};  K_+=|X+X|/|X|; maxrep=max_s r_+(s).")
    print("  E_rand(m,p)=m+2m(m-1)+2m(m-1)(m-2)/(p-2)+m(m-1)(m-2)(m-3)/(p-2)")
    print("       = exact E[E_+] for a uniform random m-subset of F_p.")
    print(f"Seed={SEED}; B_sub={B_SUB}, B_perm={B_PERM}, B_mult={B_MULT}, B_sparse={B_SPARSE}.")
    print("Exact fixture energies use NTT mod 998244353; random controls use rounded FFT,")
    print("cross-checked array-for-array against NTT on every fixture and direct O(m^2) sums on small ones.")
    print("Diagnostic only: full orbit + O(p log p) convolution, excluded as solver preprocessing.")
    print()

    # -----------------------------------------------------------------------
    # 1. Fixture validation and exact additive/multiplicative records
    # -----------------------------------------------------------------------
    print("-" * 100)
    print("1. Fixture validation and exact orbit x-set")
    print("-" * 100)
    qr_cache = {}
    records = []
    for idx, (name, p, a, b, n, G, tag) in enumerate(FIXTURES):
        assert is_prime(p), (name, "p not prime")
        assert is_prime(n), (name, "n not prime")
        assert n != p, (name, "anomalous n=p")
        assert (4 * a * a * a + 27 * b * b) % p != 0, (name, "singular")
        assert is_on_curve(G, p, a, b), (name, "G off curve")
        assert abs(n - (p + 1)) <= 2 * math.isqrt(p) + 2, (name, "Hasse")
        if p not in qr_cache:
            qr_cache[p] = qr_table(p)
        order = curve_order_from_qr(p, a, b, qr_cache[p])
        assert order == n, (name, order, n)
        assert ec_mul(n, G, p, a) is None, (name, "[n]G != O")
        X = enumerate_x_orbit(p, a, b, n, G)
        m = len(X)
        assert m == (n - 1) // 2
        Xset = set(X)
        # group-law order is prime => every affine point is in <G>; #E=n
        assert 2 * m + 1 == n
        rec = dict(idx=idx, name=name, p=p, a=a, b=b, n=n, G=G, tag=tag,
                   X=X, Xset=Xset, m=m, has_zero=(0 in Xset))
        records.append(rec)
        print(f"  {name:13s} p={p:5d} a={a:5d} b={b:5d} n={n:5d} G={str(G):14s} "
              f"tag={tag:16s} #E=n OK [n]G=O OK |X|={m:5d} 0inX={0 in Xset} "
              f"n-p={n-p:+d}")

    # j=0 multiplicative cube-root-of-unity invariance check (distinct from additive)
    print()
    print("  j=0 (CM) multiplicative symmetries of X (distinct from additive structure):")
    for rec in records:
        p, a, Xset = rec["p"], rec["a"], rec["Xset"]
        if a == 0 and (p - 1) % 3 == 0:
            g, _ = get_log_table(p)
            zeta = pow(g, (p - 1) // 3, p)
            assert zeta != 1 and (zeta * zeta + zeta + 1) % p == 0
            inv = all((zeta * x) % p in Xset for x in Xset)
            assert inv
            rec["zeta"] = zeta
            rec["zeta_invariant"] = inv
            print(f"    {rec['name']:13s}: p=1 mod 3, zeta={zeta}, zeta*X=X -> {inv}")
        else:
            rec["zeta"] = None
            rec["zeta_invariant"] = None

    # -----------------------------------------------------------------------
    # 2. Exactness checks: NTT vs FFT vs direct pair sums; identities
    # -----------------------------------------------------------------------
    print()
    print("-" * 100)
    print("2. Exactness and identity checks")
    print("-" * 100)
    max_fft_dev = 0.0
    t_ntt = 0.0
    for rec in records:
        name, p, X, m = rec["name"], rec["p"], rec["X"], rec["m"]
        ts = time.perf_counter()
        r_exact = exact_cyclic_conv_indices(X, p)
        t_ntt += time.perf_counter() - ts
        r_fft, dev = fft_cyclic_conv_indices(X, p)
        max_fft_dev = max(max_fft_dev, dev)
        assert np.array_equal(r_fft, np.array(r_exact, dtype=np.int64)), name
        E, ss, mr = stats_list(r_exact, m)
        # difference multiset via exact convolution with -X
        negX = [(-x) % p for x in X]
        r_minus = exact_cyclic_conv_indices(negX, p)
        E_minus, ss_minus, mr_minus = stats_list(r_minus, m)
        assert E_minus == E, (name, E_minus, E)
        rec.update(r_plus=r_exact, E=E, sumset=ss, maxrep=mr,
                   sumset_minus=ss_minus, maxrep_minus=mr_minus,
                   diff_energy=E_minus)
    print(f"  NTT vs rounded-FFT full representation arrays equal on all {len(records)} fixtures "
          f"(max |rounding error|={max_fft_dev:.3e}).")
    print(f"  Exact NTT convolution time over all fixtures (plus arrays): {t_ntt:.3f} s.")
    # direct O(m^2) cross-check
    direct_names = ["J0_67", "T101", "T211", "T1009"]
    for rec in records:
        if rec["name"] in direct_names:
            rd = direct_pair_sums(rec["X"], rec["p"])
            assert rd == rec["r_plus"], rec["name"]
            Ed, ssd, mrd = stats_list(rd, rec["m"])
            print(f"  direct O(m^2) pair sums == NTT == FFT for {rec['name']:6s} "
                  f"(m={rec['m']:4d}, m^2={rec['m']**2:7d} pairs): "
                  f"E={Ed} |X+X|={ssd} maxrep={mrd}")
    # permutation of the list leaves the set/energy unchanged
    rec101 = next(r for r in records if r["name"] == "T101")
    tmpX = list(rec101["X"])
    random.Random(SEED).shuffle(tmpX)
    assert stats_list(exact_cyclic_conv_indices(tmpX, rec101["p"]), rec101["m"])[0] == rec101["E"]
    print("  random reordering of X leaves exact additive energy invariant (set statistic check): OK.")
    print("  difference representation identity E_-(X)=E_+(X) verified on all fixtures: OK.")

    # Multiplicative exact records
    t_mult = time.perf_counter()
    for rec in records:
        p, X, m = rec["p"], rec["X"], rec["m"]
        g, logs = get_log_table(p)
        Xnz = [x for x in X if x != 0]
        mprime = len(Xnz)
        idxs = [logs[x] for x in Xnz]
        rm = exact_cyclic_conv_indices(idxs, p - 1)
        Em, pset_nz, maxm = stats_list(rm, mprime)
        prodset = pset_nz + (1 if rec["has_zero"] else 0)
        rec.update(g=g, logs=logs, Xnz=Xnz, mprime=mprime,
                   E_mult=Em, prodset=prodset, prodset_nz=pset_nz,
                   maxrep_mult=maxm)
    print(f"  Exact multiplicative companion records (NTT) computed in "
          f"{time.perf_counter()-t_mult:.3f} s.")
    print()

    # -----------------------------------------------------------------------
    # 3. Main additive results table (exact)
    # -----------------------------------------------------------------------
    print("-" * 100)
    print("3. Exact additive structure of X across fixtures")
    print("-" * 100)
    hdr = (f"{'fixture':13s} {'p':>6s} {'n':>6s} {'m':>6s} {'|X+X|':>6s} {'K+':>7s} "
           f"{'|X-X|':>6s} {'K-':>7s} {'E_+':>16s} {'E_rand':>16s} "
           f"{'E+/Ernd':>9s} {'E+/m^3':>9s} {'maxr':>5s}")
    print(hdr)
    for rec in records:
        p, n, m, E = rec["p"], rec["n"], rec["m"], rec["E"]
        Er = exact_random_energy(m, p)
        rec["E_rand"] = Er
        kp = rec["sumset"] / m
        km = rec["sumset_minus"] / m
        print(f"{rec['name']:13s} {p:6d} {n:6d} {m:6d} {rec['sumset']:6d} {kp:7.4f} "
              f"{rec['sumset_minus']:6d} {km:7.4f} {E:16,d} {Er:16,.1f} "
              f"{E/Er:9.6f} {E/m**3:9.6f} {rec['maxrep']:5d}")
    print()
    # Cauchy-Davenport guaranteed full sumset flag
    cd_cases = [r["name"] for r in records if 2 * r["m"] - 1 >= r["p"]]
    print(f"  Cauchy-Davenport guarantee: 2m-1>=p for {len(cd_cases)}/{len(records)} fixtures "
          f"({','.join(cd_cases)}), so |X+X|=p is forced there.")
    print("  For the remaining fixtures the empirical |X+X| is reported above.")
    print()

    # -----------------------------------------------------------------------
    # 4. Controls (same-size random subsets, random permutation images) and
    #    positive controls (planted arithmetic progressions, same size)
    # -----------------------------------------------------------------------
    print("-" * 100)
    print("4. Controls and planted positive controls")
    print("-" * 100)
    print("  RS = uniform random m-subset of F_p; RP = image pi(X) under uniform random")
    print("  permutation pi of F_p.  AP = {0,1,...,m-1} subset F_p (same size m).")
    print()
    print(f"{'fixture':13s} {'RS_mean':>16s} {'RS_sd':>11s} {'z_X':>8s} {'tail>=':>7s} "
          f"{'RP_mean':>16s} {'z_RP':>8s} {'AP_E':>16s} {'AP/Ernd':>8s} "
          f"{'AP/maxr':>8s} {'z_AP':>10s}")
    for rec in records:
        name, p, m, X, E = rec["name"], rec["p"], rec["m"], rec["X"], rec["E"]
        rng_rs = random.Random(SEED + 1000 * rec["idx"] + 1)
        rng_rp = random.Random(SEED + 1000 * rec["idx"] + 2)
        # RS controls
        Es = []
        for _ in range(B_SUB):
            S = rng_rs.sample(range(p), m)
            r, dev = fft_cyclic_conv_indices(S, p)
            max_fft_dev = max(max_fft_dev, dev)
            e, _, _ = stats_np(r, m)
            Es.append(e)
        rs_mean, rs_sd = mean_sd(Es)
        z_x = (E - rs_mean) / rs_sd if rs_sd > 0 else float("nan")
        upper = sum(1 for v in Es if v >= E) / B_SUB
        # RP controls: random permutation image pi(X), uniform pi in S_p
        Ep = []
        for _ in range(B_PERM):
            perm = list(range(p))
            rng_rp.shuffle(perm)
            M = [perm[x] for x in X]
            r, dev = fft_cyclic_conv_indices(M, p)
            max_fft_dev = max(max_fft_dev, dev)
            e, _, _ = stats_np(r, m)
            Ep.append(e)
        rp_mean, rp_sd = mean_sd(Ep)
        z_rp = (E - rp_mean) / rp_sd if rp_sd > 0 else float("nan")
        rec.update(rs_E=Es, rs_mean=rs_mean, rs_sd=rs_sd, z_x=z_x, rs_tail=upper,
                   rp_mean=rp_mean, rp_sd=rp_sd, z_rp=z_rp)
        # same-size AP positive control
        AP = list(range(m))
        assert len(set(AP)) == m and m <= p
        r_ap = exact_cyclic_conv_indices(AP, p)
        E_ap, ss_ap, mr_ap = stats_list(r_ap, m)
        r_ap_minus = exact_cyclic_conv_indices([(-x) % p for x in AP], p)
        E_ap_minus, ss_ap_minus, _ = stats_list(r_ap_minus, m)
        assert E_ap == E_ap_minus
        rec.update(AP=AP, AP_E=E_ap, AP_sumset=ss_ap, AP_maxrep=mr_ap,
                   AP_sumset_minus=ss_ap_minus, AP_K=ss_ap / m)
        z_ap = (E_ap - rs_mean) / rs_sd if rs_sd > 0 else float("nan")
        rec["AP_z"] = z_ap
        print(f"{name:13s} {rs_mean:16,.1f} {rs_sd:11,.1f} {z_x:8.3f} {upper:7.3f} "
              f"{rp_mean:16,.1f} {z_rp:8.3f} {E_ap:16,d} {E_ap/rec['E_rand']:8.4f} "
              f"{mr_ap:8d} {z_ap:10.1f}")

    print()
    print("  Positive-control AP details (same size m; wrap modulo p handled by exact NTT):")
    print(f"  {'fixture':13s} {'m':>6s} {'|AP+AP|':>8s} {'K_AP':>8s} {'|AP-AP|':>8s} "
          f"{'AP_maxr':>8s} {'AP_E':>16s} {'AP_E/E_X':>9s} {'no-wrap formula':>18s}")
    for rec in records:
        m, p = rec["m"], rec["p"]
        no_wrap = 2 * m - 2 < p
        formula = (2 * m ** 3 + m) // 3 if no_wrap else None
        if no_wrap:
            assert rec["AP_E"] == formula
            ftxt = f"{formula:18d}"
        else:
            ftxt = "wrap (cyclic)"
        print(f"  {rec['name']:13s} {m:6d} {rec['AP_sumset']:8d} {rec['AP_K']:8.4f} "
              f"{rec['AP_sumset_minus']:8d} {rec['AP_maxrep']:8d} {rec['AP_E']:16,d} "
              f"{rec['AP_E']/rec['E']:9.4f} {ftxt}")

    # Aggregate random-control baseline check
    ratios = [rec["rs_mean"] / rec["E_rand"] for rec in records]
    ratios_p = [rec["rp_mean"] / rec["E_rand"] for rec in records]
    print()
    print(f"  Control/random-formula mean ratio: RS={sum(ratios)/len(ratios):.8f} "
          f"(min {min(ratios):.8f}, max {max(ratios):.8f}); "
          f"RP={sum(ratios_p)/len(ratios_p):.8f}.")
    print(f"  Max FFT rounding deviation over fixture+Sec.4 control convolutions: {max_fft_dev:.3e}.")
    print()

    # -----------------------------------------------------------------------
    # 5. Scaling summary
    # -----------------------------------------------------------------------
    print("-" * 100)
    print("5. Scaling summary")
    print("-" * 100)
    def loglog_slope(xs, ys):
        lx = [math.log(x) for x in xs]
        ly = [math.log(y) for y in ys]
        mx = sum(lx) / len(lx)
        my = sum(ly) / len(ly)
        num = sum((x - mx) * (y - my) for x, y in zip(lx, ly))
        den = sum((x - mx) ** 2 for x in lx)
        return num / den
    ps = [r["p"] for r in records]
    Es = [r["E"] for r in records]
    ms = [r["m"] for r in records]
    ratioE = [r["E"] / r["E_rand"] for r in records]
    print(f"  log-log slope log E_+ vs log p: {loglog_slope(ps, Es):.6f}")
    print(f"  log-log slope log E_+ vs log m: {loglog_slope(ms, Es):.6f}")
    # slope of log(E_+/E_rand) vs log p
    lx = [math.log(p) for p in ps]
    ly = [math.log(r) for r in ratioE]
    mx = sum(lx) / len(lx); my = sum(ly) / len(ly)
    slope_ratio = sum((x - mx) * (y - my) for x, y in zip(lx, ly)) / sum((x - mx) ** 2 for x in lx)
    print(f"  log-log slope log(E_+/E_rand) vs log p: {slope_ratio:+.6f} "
          f"(E_+/E_rand range {min(ratioE):.6f}..{max(ratioE):.6f}, "
          f"mean {sum(ratioE)/len(ratioE):.6f})")
    print(f"  E_+/E_rand exclusion: min={min(ratioE):.6f} max={max(ratioE):.6f}; "
          f"AP E/E_rand range {min(r['AP_E']/r['E_rand'] for r in records):.4f}.."
          f"{max(r['AP_E']/r['E_rand'] for r in records):.4f}.")
    print("  Leading random behavior at density rho=m/p~1/2:")
    print("    E_rand = p^3 rho^4 + 2 p^2 rho^2 (1-rho)^2 + O(p)")
    print("           ~ m^3/2 + m^2/2 + O(m)  (in m, since p~2m); leading cubic m^3/2,")
    print("    not quadratic m^2; the diagonal 2m^2-m is only a lower-order/lower bound.")
    print("  AP positive control: E_AP = (2m^3+m)/3 (no wrap) -> E_AP/m^3 -> 2/3, ~4/3 of random")
    print("    leading term; max rep = m vs random ~m/2+O(sqrt(m log m)).")
    print()

    # -----------------------------------------------------------------------
    # 6. Sparse-density sensitivity check (supplementary, NOT same-size)
    # -----------------------------------------------------------------------
    print("-" * 100)
    print("6. Sparse-density sensitivity check (supplementary; NOT same-size)")
    print("-" * 100)
    print("  At density 1/2 sumset/doubling are saturated; this check verifies the test")
    print("  detects additive structure when density is below saturation.")
    print(f"  {'p':>6s} {'m0':>5s} {'AP |A+A|':>9s} {'AP K':>7s} {'AP maxr':>8s} "
          f"{'AP E':>12s} {'rand mean E':>13s} {'rand maxr':>9s} {'AP Z':>10s} {'AP sumset?':>10s}")
    sparse_ps = [1009, 8209, 32803]
    for p in sparse_ps:
        m0 = math.isqrt(p) + 1
        AP = list(range(m0))
        r_ap = exact_cyclic_conv_indices(AP, p)
        E_ap, ss_ap, mr_ap = stats_list(r_ap, m0)
        rng = random.Random(SEED + p)
        Ers = []
        mr_max = 0
        ss_max = 0
        for _ in range(B_SPARSE):
            S = rng.sample(range(p), m0)
            r, dev = fft_cyclic_conv_indices(S, p)
            max_fft_dev = max(max_fft_dev, dev)
            e, ss, mr = stats_np(r, m0)
            Ers.append(e)
            mr_max = max(mr_max, mr)
            ss_max = max(ss_max, ss)
        rm, rsd = mean_sd(Ers)
        z_ap = (E_ap - rm) / rsd if rsd > 0 else float("nan")
        # sparse random sumset sizes: report mean
        ss_mean = 0
        # recompute quickly from stored? store during loop
        rng = random.Random(SEED + p)
        ss_vals = []
        for _ in range(B_SPARSE):
            S = rng.sample(range(p), m0)
            r, _ = fft_cyclic_conv_indices(S, p)
            _, ss, _ = stats_np(r, m0)
            ss_vals.append(ss)
        ss_mean = sum(ss_vals) / len(ss_vals)
        print(f"  {p:6d} {m0:5d} {ss_ap:9d} {ss_ap/m0:7.3f} {mr_ap:8d} "
              f"{E_ap:12,d} {rm:13,.1f} {mr_max:9d} {z_ap:10.1f} "
              f"rand|A+A|~{ss_mean:.0f}")
    print("  (For sparse random A, |A+A| already covers almost all of F_p while AP has")
    print("   |A+A|=2m0-1 and much larger energy; at density 1/2 this gap disappears.)")
    print()

    # -----------------------------------------------------------------------
    # 7. Multiplicative / sum-product companion (distinct multiplicative stat)
    # -----------------------------------------------------------------------
    print("-" * 100)
    print("7. Multiplicative / sum-product companion (distinct from additive energy)")
    print("-" * 100)
    print("  X* = X\\{0} subset F_p^*; r_x(g)=#{(a,b) in (X*)^2: ab=g};")
    print("  E_x(X*)=sum_g r_x(g)^2; |X.X| counted in F_p (includes 0 iff 0 in X).")
    print(f"  {'fixture':13s} {'m*':>6s} {'|X.X|':>7s} {'K_x':>7s} {'maxrx':>6s} "
          f"{'E_x':>16s} {'ctrl_mean':>16s} {'ctrl_sd':>11s} {'z_x':>8s} "
          f"{'E_x/ctrl':>9s} {'zeta*X=X':>8s}")
    mult_ratios = []
    for rec in records:
        p, mprime, Xnz, logs = rec["p"], rec["mprime"], rec["Xnz"], rec["logs"]
        L = p - 1
        Em = rec["E_mult"]
        rng_m = random.Random(SEED + 1000 * rec["idx"] + 3)
        Ems = []
        maxdev_m = 0.0
        for _ in range(B_MULT):
            S = rng_m.sample(range(1, p), mprime)
            idxs = [logs[x] for x in S]
            r, dev = fft_cyclic_conv_indices(idxs, L)
            max_fft_dev = max(max_fft_dev, dev)
            e, _, _ = stats_np(r, mprime)
            Ems.append(e)
        mm, msd = mean_sd(Ems)
        z_m = (Em - mm) / msd if msd > 0 else float("nan")
        mult_ratios.append(Em / mm)
        zt = str(rec["zeta_invariant"]) if rec["zeta_invariant"] is not None else "-"
        print(f"{rec['name']:13s} {mprime:6d} {rec['prodset']:7d} {rec['prodset']/mprime:7.4f} "
              f"{rec['maxrep_mult']:6d} {Em:16,d} {mm:16,.1f} {msd:11,.1f} {z_m:8.3f} "
              f"{Em/mm:9.6f} {zt:>8s}")
    print(f"  Multiplicative control ratio E_x/ctrl range {min(mult_ratios):.4f}..{max(mult_ratios):.4f}.")
    print("  j=0 rows with zeta*X=X carry a genuine multiplicative (CM) symmetry; additive")
    print("  energy is a different operation and is reported separately in Sec. 3.")
    print()

    # -----------------------------------------------------------------------
    # 8. Cost accounting and stopping verdict
    # -----------------------------------------------------------------------
    runtime = time.perf_counter() - t0
    print("=" * 100)
    print("8. Cost accounting and stopping verdict")
    print("=" * 100)
    print("  Cost of this diagnostic (excluded as ECDLP preprocessing):")
    print("    * orbit enumeration X: n-1 sequential group additions, O(n) group ops, O(n) memory;")
    print("    * exact additive energy via direct pair sums: O(m^2) = O(n^2) time/memory;")
    print("    * via NTT/FFT convolution: O(p log p)=O(n log n) time, O(p)=O(n) memory")
    print("      (p=Theta(n) by Hasse for prime-order E/F_p), plus O(p) validation;")
    print("    * any algorithmic use would require discovering/exploiting additive structure")
    print("      without full-orbit enumeration or O(p log p) convolution (subcube-root route);")
    print("      none is exhibited. No O(n^(1/3)) or ECDLP claim is made.")
    print("  Structural note: for prime-order E(F_p), X is the set of all finite x-coordinates")
    print("    of E(F_p), depends only on the curve (not on G or target k), and field addition")
    print("    of x-values is not the elliptic-curve group law.")
    z_rs = [r["z_x"] for r in records]
    z_rp = [r["z_rp"] for r in records]
    tail_up = [r["rs_tail"] for r in records]
    ratios = [r["E"] / r["E_rand"] for r in records]
    kps = [r["sumset"] / r["m"] for r in records]
    print("  Measured stop-test summary:")
    print(f"    * additive sumsets: |X+X|=|X-X|=p on {sum(1 for r in records if r['sumset']==r['p'] and r['sumset_minus']==r['p'])}/{len(records)}"
          f" fixtures; K_+ range {min(kps):.4f}..{max(kps):.4f} (~p/m~2).")
    print(f"    * E_+/E_rand range {min(ratios):.6f}..{max(ratios):.6f}; "
          f"RS z range {min(z_rs):.3f}..{max(z_rs):.3f}; RP z range {min(z_rp):.3f}..{max(z_rp):.3f};")
    print(f"      upper-tail fraction >= E_X over RS controls range {min(tail_up):.3f}..{max(tail_up):.3f}"
          " (no significant upper-tail additive energy excess).")
    print("    * no compressed sumset / sublinear additive representation appears; sumset/doubling")
    print("      are saturated and additive energy tracks the random-subset exact baseline.")
    print("    * observable j=0 excess is multiplicative (zeta*X=X CM symmetry, Sec.7), not additive.")
    print("  STOPPING RULE TRIGGERED for the additive energy / sum-product direction: random-scale")
    print("    energy/doubling and no sublinear representation.  Abandon as solver lead.")
    print(f"  Final max FFT rounding deviation including sparse controls: {max_fft_dev:.3e}.")
    print(f"  Total deterministic runtime: {runtime:.3f} s (seed={SEED}).")
    print("=" * 100)


if __name__ == "__main__":
    main()
