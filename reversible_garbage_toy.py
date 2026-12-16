#!/usr/bin/env python3
"""
reversible_garbage_toy.py

Smallest exact finite study of reversible scalar multiplication with
compressible terminal garbage on prime-order toy elliptic groups.

Everything here is a finite, deterministic enumeration.  The script:
  * builds actual toy elliptic curves E/F_p whose point count n is prime,
  * verifies the group law against Z/n indexing for all pairs,
  * exhaustively checks conditional translation/doubling/signed-digit
    microgates and their branch-erasure collisions,
  * simulates exact microcircuits for:
        - standard copy-preserving binary double-and-add (retains K),
        - Bennett compute-copy-uncompute (retains K),
        - NAF / wNAF signed-digit recodings (retain the digit register),
        - zero-garbage table-lookup construction (uses an n-entry dlog table),
        - explicit planted positive control with r = floor(b/3) garbage bits,
        - seeded random reversible circuit negative control,
        - seeded random permutation table negative control,
  * enumerates garbage lists, runs inverse circuits, counts trials, checks
    exact recovery, and reports entropy/state counts and scaling fits.

No O(n^(1/3)) claim is made.  Recoder gate counts for NAF/wNAF are marked
as proxies; all state/permutation/trial counts are exact finite enumerations.
"""

import math
import random
import sys
import time
from collections import Counter, defaultdict

# ----------------------------------------------------------------------------
# Elliptic curve arithmetic over F_p (affine, None = point at infinity)
# ----------------------------------------------------------------------------

def is_prime(x):
    if x < 2:
        return False
    d = 2
    while d * d <= x:
        if x % d == 0:
            return False
        d += 1
    return True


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
        lam = ((3 * x1 * x1 + a) * pow(2 * y1, -1, p)) % p
    else:
        lam = ((y2 - y1) * pow((x2 - x1) % p, -1, p)) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_mul2(k, P, p, a):
    R = None
    B = P
    while k > 0:
        if k & 1:
            R = ec_add(R, B, p, a)
        B = ec_add(B, B, p, a)
        k >>= 1
    return R


# ----------------------------------------------------------------------------
# Small utilities
# ----------------------------------------------------------------------------

def ceil_log2(x):
    return (x - 1).bit_length()


def entropy_counter(cnt):
    total = sum(cnt.values())
    if total == 0:
        return 0.0
    H = 0.0
    for v in cnt.values():
        if v:
            pr = v / total
            H -= pr * math.log2(pr)
    return H


def linfit(xs, ys):
    m = len(xs)
    mx = sum(xs) / m
    my = sum(ys) / m
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    if sxx == 0:
        return 0.0, my, 1.0
    slope = sxy / sxx
    intercept = my - slope * mx
    ss_tot = sum((y - my) ** 2 for y in ys)
    ss_res = sum((y - (slope * x + intercept)) ** 2 for x, y in zip(xs, ys))
    r2 = 1.0 if ss_tot == 0 else 1.0 - ss_res / ss_tot
    return slope, intercept, r2


def print_table(headers, rows, aligns=None):
    cols = len(headers)
    if aligns is None:
        aligns = ['l'] * cols
    widths = [len(str(h)) for h in headers]
    for row in rows:
        for j in range(cols):
            widths[j] = max(widths[j], len(str(row[j])))
    def fmt_cell(val, j):
        s = str(val)
        if aligns[j] == 'r':
            return s.rjust(widths[j])
        if aligns[j] == 'c':
            return s.center(widths[j])
        return s.ljust(widths[j])
    lines = []
    lines.append("  ".join(fmt_cell(h, j) for j, h in enumerate(headers)))
    lines.append("  ".join('-' * widths[j] for j in range(cols)))
    for row in rows:
        lines.append("  ".join(fmt_cell(v, j) for j, v in enumerate(row)))
    return "\n".join(lines)


# ----------------------------------------------------------------------------
# Fixtures: actual prime-order toy elliptic curves
# (name, n, p, a, b) with #E(F_p) = n prime
# ----------------------------------------------------------------------------

FIXTURE_SPECS = [
    ("E11", 11, 7, 1, 6),
    ("E13", 13, 7, 0, 3),
    ("E17", 17, 11, 2, 4),
    ("E31", 31, 23, 5, 1),
    ("E53", 53, 41, 1, 20),
    ("E59", 59, 47, 1, 4),
    ("E67", 67, 59, 1, 13),
    ("E127", 127, 127, 0, 3),
    ("E239", 239, 227, 1, 206),
    ("E251", 251, 239, 1, 27),
]


def build_fixture(name, n, p, a, b):
    assert is_prime(n) and is_prime(p)
    pts = [None]
    for x in range(p):
        rhs = (x * x * x + a * x + b) % p
        for y in range(p):
            if (y * y) % p == rhs:
                pts.append((x, y))
    assert len(pts) == n, (name, len(pts), n)
    non_inf = [P for P in pts if P is not None]
    # A point of prime order n is a generator; choose the lexicographically first.
    G = min(non_inf)
    seq = [ec_mul2(k, G, p, a) for k in range(n)]
    assert len(set(seq)) == n, "generator did not give full group"
    assert seq[0] is None
    # Verify elliptic group law equals addition mod n for ALL pairs.
    for i in range(n):
        for j in range(n):
            got = ec_add(seq[i], seq[j], p, a)
            exp = seq[(i + j) % n]
            assert got == exp, (name, i, j, got, exp)
    bits = ceil_log2(n)
    return {
        "name": name, "n": n, "p": p, "a": a, "b": b,
        "G": G, "pts": seq, "bits": bits,
    }


# ----------------------------------------------------------------------------
# Microgate definitions (all operate on group INDEX i meaning [i]G)
# ----------------------------------------------------------------------------

def ctrl_add(c, i, n):
    return c, (i + c) % n


def ctrl_add_inv(c, i, n):
    return c, (i - c) % n


def ctrl_double(c, i, n):
    return c, (i * (2 if c else 1)) % n


def ctrl_double_inv(c, i, n):
    if c:
        return c, (i * ((n + 1) // 2)) % n
    return c, i


def signed_add(d, i, n):
    return d, (i + d) % n


def signed_add_inv(d, i, n):
    return d, (i - d) % n


# ----------------------------------------------------------------------------
# Standard binary scalar multiplication microcircuit
# ----------------------------------------------------------------------------

def bin_fwd_scalar(K, P, bits, n):
    """Forward left-to-right binary double-and-add on (K bits, P index)."""
    P = P % n
    for pos in range(bits - 1, -1, -1):
        P = (2 * P) % n
        if (K >> pos) & 1:
            P = (P + 1) % n
    return P


def bin_inv_scalar(K, P, bits, n):
    inv2 = (n + 1) // 2
    P = P % n
    for pos in range(bits):
        if (K >> pos) & 1:
            P = (P - 1) % n
        P = (P * inv2) % n
    return P


# ----------------------------------------------------------------------------
# Signed-digit recodings
# ----------------------------------------------------------------------------

def naf_vec(k, L):
    x = k
    digs = []
    while x > 0:
        if x & 1:
            d = 2 - (x & 3)  # x mod 4 == 1 -> +1, == 3 -> -1
            x -= d
        else:
            d = 0
        digs.append(d)
        x //= 2
    assert len(digs) <= L, (k, L, digs)
    digs += [0] * (L - len(digs))
    return tuple(digs)


def wnaf_vec(k, w, L):
    x = k
    digs = []
    mod = 1 << w
    half = 1 << (w - 1)
    while x > 0:
        if x & 1:
            d = x % mod
            if d >= half:
                d -= mod
            x -= d
        else:
            d = 0
        digs.append(d)
        x //= 2
    assert len(digs) <= L, (k, w, L, digs)
    digs += [0] * (L - len(digs))
    return tuple(digs)


def digits_value(digs):
    return sum(d << i for i, d in enumerate(digs))


def sd_fwd(D, P, n):
    P = P % n
    for i in range(len(D) - 1, -1, -1):
        P = (2 * P) % n
        P = (P + D[i]) % n
    return P


def sd_inv(D, P, n):
    inv2 = (n + 1) // 2
    P = P % n
    for i in range(len(D)):
        P = (P - D[i]) % n
        P = (P * inv2) % n
    return P


def ambient_value_counts(alphabet, L, n):
    """Count digit strings over alphabet of length L by sum d_i 2^i mod n."""
    dp = [0] * n
    dp[0] = 1
    w = 1 % n
    for _ in range(L):
        ndp = [0] * n
        for r, c in enumerate(dp):
            if c:
                for d in alphabet:
                    ndp[(r + d * w) % n] += c
        dp = ndp
        w = (2 * w) % n
    return dp


# ----------------------------------------------------------------------------
# Planted positive control (explicit cheaply invertible permutation pi)
# ----------------------------------------------------------------------------

PLANT_A = 3
PLANT_C = 5


def plant_pi(k, n):
    return (PLANT_A * k + PLANT_C) % n


def plant_pi_inv(p, n):
    return ((p - PLANT_C) * pow(PLANT_A, -1, n)) % n


def planted_forward(k, n, bits, r):
    mask = (1 << r) - 1 if r > 0 else 0
    K = k
    P = 0
    A = 0
    G = 0
    # gate 1 (planted pi): P ^= pi(K), bitwise XOR in the b-bit label register
    P ^= plant_pi(K, n)
    # gate 2: copy low r bits of K into G
    G ^= (K & mask)
    # gate 3 (planted inverse buffer A): A ^= pi^{-1}(P)
    A ^= plant_pi_inv(P, n)
    # gate 4: XOR scalar with A
    K ^= A
    # gate 5: uncompute A (same A gate)
    A ^= plant_pi_inv(P, n)
    return K, P, A, G


def planted_inverse_guess(guess_g, P, n, bits, r):
    mask = (1 << r) - 1 if r > 0 else 0
    K = 0
    A = 0
    G = guess_g
    # reverse gate 5
    A ^= plant_pi_inv(P, n)
    # reverse gate 4
    K ^= A
    # reverse gate 3
    A ^= plant_pi_inv(P, n)
    # reverse gate 2
    G ^= (K & mask)
    # reverse gate 1
    P ^= plant_pi(K, n)
    return K, P, A, G


# ----------------------------------------------------------------------------
# Random reversible circuit control
# ----------------------------------------------------------------------------

def make_random_circuit(N, seed, ngates):
    rng = random.Random(seed)
    gates = []
    widths = {"NOT": 1, "CNOT": 2, "SWAP": 2, "TOFFOLI": 3}
    kinds = ["NOT", "CNOT", "CNOT", "SWAP", "TOFFOLI", "TOFFOLI"]
    for _ in range(ngates):
        typ = rng.choice(kinds)
        bits = tuple(rng.sample(range(N), widths[typ]))
        gates.append((typ, bits))
    return gates


def apply_gate_to_perm(perm, gate):
    typ, bits = gate
    if typ == "NOT":
        m = 1 << bits[0]
        return [x ^ m for x in perm]
    if typ == "CNOT":
        c = 1 << bits[0]
        t = 1 << bits[1]
        return [x ^ t if (x & c) else x for x in perm]
    if typ == "SWAP":
        bi = 1 << bits[0]
        bj = 1 << bits[1]
        bm = bi | bj
        return [x ^ bm if bool(x & bi) != bool(x & bj) else x for x in perm]
    if typ == "TOFFOLI":
        c1 = 1 << bits[0]
        c2 = 1 << bits[1]
        t = 1 << bits[2]
        return [x ^ t if ((x & c1) and (x & c2)) else x for x in perm]
    raise ValueError(typ)


def build_random_perm(N, gates):
    perm = list(range(1 << N))
    for gate in gates:
        perm = apply_gate_to_perm(perm, gate)
    inv = [0] * (1 << N)
    for idx, y in enumerate(perm):
        inv[y] = idx
    return perm, inv


# ----------------------------------------------------------------------------
# Main study
# ----------------------------------------------------------------------------

def main():
    t0 = time.perf_counter()
    print("REVERSIBLE GARBAGE TOY STUDY (exact finite enumeration)")
    print("command: python reversible_garbage_toy.py")
    print("python:", sys.version.split()[0], "| platform:", sys.platform)
    print()

    # ------------------------------------------------------------------
    # 1. Fixtures
    # ------------------------------------------------------------------
    fixtures = [build_fixture(*spec) for spec in FIXTURE_SPECS]
    print("[1] FIXTURES: actual prime-order toy elliptic curves E/F_p")
    print("    all pairwise group-law equalities verified: ec_add(pts[i],pts[j]) == pts[(i+j) mod n]")
    rows = []
    for fx in fixtures:
        n, p, bits = fx["n"], fx["p"], fx["bits"]
        rows.append([fx["name"], n, bits, p, fx["a"], fx["b"],
                     str(fx["G"]), len(fx["pts"]), "yes"])
    print(print_table(
        ["fixture", "n", "b", "p", "a", "b_coeff", "generator G", "#E(Fp)", "gen_order=n"],
        rows, aligns=['l', 'r', 'r', 'r', 'r', 'r', 'l', 'r', 'c']))
    print()

    # ------------------------------------------------------------------
    # 2. Microgates and branch ambiguity
    # ------------------------------------------------------------------
    print("[2] EXACT MICROGATE CHECKS AND BRANCH-AMBIGUITY COLLISIONS")
    stats = {
        "fixtures": len(fixtures),
        "ct_perm": 0, "ct_inv": 0, "cd_perm": 0, "cd_inv": 0,
        "sa_perm": 0, "sa_inv": 0,
        "ct_erase_fiber2": 0, "cd_erase_fiber2": 0, "sa_erase_fiber3": 0,
        "branch_same_image": 0, "branch_pair_collisions": 0,
        "full_bin_bijection": 0, "full_bin_states": 0,
        "selector_fixtures": 0, "selector_states": 0, "selector_fibers": set(),
    }
    for fx in fixtures:
        n, bits = fx["n"], fx["bits"]
        # conditional translation permutation on {0,1} x G
        out = {ctrl_add(c, i, n) for c in (0, 1) for i in range(n)}
        assert len(out) == 2 * n
        assert all(ctrl_add_inv(*ctrl_add(c, i, n), n) == (c, i)
                   for c in (0, 1) for i in range(n))
        stats["ct_perm"] += 1
        stats["ct_inv"] += 1
        # conditional doubling
        out = {ctrl_double(c, i, n) for c in (0, 1) for i in range(n)}
        assert len(out) == 2 * n
        assert all(ctrl_double_inv(*ctrl_double(c, i, n), n) == (c, i)
                   for c in (0, 1) for i in range(n))
        stats["cd_perm"] += 1
        stats["cd_inv"] += 1
        # signed-digit conditional translation, d in {-1,0,1}
        out = {signed_add(d, i, n) for d in (-1, 0, 1) for i in range(n)}
        assert len(out) == 3 * n
        assert all(signed_add_inv(*signed_add(d, i, n), n) == (d, i)
                   for d in (-1, 0, 1) for i in range(n))
        stats["sa_perm"] += 1
        stats["sa_inv"] += 1
        # Local erasure of selector: (selector,P) -> (0, branch operation)
        # conditional translation: fiber size 2 for every output R
        for R in range(n):
            pre = [(c, i) for c in (0, 1) for i in range(n)
                   if (i + c) % n == R]
            assert len(pre) == 2
        stats["ct_erase_fiber2"] += 1
        # conditional doubling: P -> 2P (c=1) or P (c=0): fiber size 2
        for R in range(n):
            pre = [(c, i) for c in (0, 1) for i in range(n)
                   if (i * (2 if c else 1)) % n == R]
            assert len(pre) == 2
        stats["cd_erase_fiber2"] += 1
        # signed trit: fiber size 3
        for R in range(n):
            pre = [(d, i) for d in (-1, 0, 1) for i in range(n)
                   if (i + d) % n == R]
            assert len(pre) == 3
        stats["sa_erase_fiber3"] += 1
        # Advisory branch pair A0(P)=2P and A1(P)=2P+G:
        # both bijections with the same image G; erasing selector gives 2-to-1.
        inv2 = (n + 1) // 2
        image0 = {(2 * i) % n for i in range(n)}
        image1 = {(2 * i + 1) % n for i in range(n)}
        assert image0 == image1 == set(range(n))
        assert len({(2 * i) % n for i in range(n)}) == n
        assert len({(2 * i + 1) % n for i in range(n)}) == n
        pairs = 0
        for R in range(n):
            pre = []
            for s in (0, 1):
                for i in range(n):
                    A_s = (2 * i + s) % n
                    if A_s == R:
                        pre.append((s, i))
            assert len(pre) == 2
            pairs += 1
        stats["branch_same_image"] += 1
        stats["branch_pair_collisions"] += pairs
        # Full scalar-selector map on all (K in 0..2^b-1, P in G):
        # U(K,P) = (0, 2^b P + K mod n) if selectors erased; fibers 2^b.
        # Here count it for the smallest fixtures to keep it exact & explicit.
        if n * (1 << bits) <= 4000:
            full = {}
            for K in range(1 << bits):
                for P in range(n):
                    Q = (pow(2, bits, n) * P + K) % n
                    full.setdefault(Q, 0)
                    full[Q] += 1
            # every Q gets exactly 2^b selectors (P arbitrary)
            assert all(v == (1 << bits) for v in full.values())
            assert len(full) == n
            stats["selector_fixtures"] += 1
            stats["selector_states"] += (1 << bits) * n
            stats["selector_fibers"].add(1 << bits)
        # Full binary double-and-add microcircuit: bijection on K_bits x G?
        if n * (1 << bits) <= 70000:
            seen = set()
            ok = True
            for K in range(1 << bits):
                for P in range(n):
                    Q = bin_fwd_scalar(K, P, bits, n)
                    seen.add((K, Q))
                    if bin_inv_scalar(K, Q, bits, n) != P:
                        ok = False
                        break
                if not ok:
                    break
            assert ok and len(seen) == (1 << bits) * n
            stats["full_bin_bijection"] += 1
            stats["full_bin_states"] += (1 << bits) * n
    print(f"  fixtures checked: {stats['fixtures']}")
    print(f"  conditional translation: bijection on 2n states {stats['ct_perm']}/{stats['fixtures']}, inverse exact {stats['ct_inv']}/{stats['fixtures']}")
    print(f"  conditional doubling:    bijection on 2n states {stats['cd_perm']}/{stats['fixtures']}, inverse exact {stats['cd_inv']}/{stats['fixtures']}")
    print(f"  signed-trit translation: bijection on 3n states {stats['sa_perm']}/{stats['fixtures']}, inverse exact {stats['sa_inv']}/{stats['fixtures']}")
    print(f"  selector erasure (0/1/2 branches), fiber sizes: translation 2 ({stats['ct_erase_fiber2']} fixtures), doubling 2 ({stats['cd_erase_fiber2']}), trit 3 ({stats['sa_erase_fiber3']})")
    print(f"  branch pair 2P and 2P+G: both bijections, identical image G in {stats['branch_same_image']}/{stats['fixtures']} fixtures; selector-erasure collisions counted: {stats['branch_pair_collisions']} (2 per output point)")
    print(f"  full bare binary double-and-add microcircuit: bijective on K_bits x G in {stats['full_bin_bijection']} fixtures; total states verified: {stats['full_bin_states']}")
    if stats["selector_fixtures"]:
        fibers = sorted(stats["selector_fibers"])
        print(f"  selector-chain erasure on full (K_bits x G) (small fixtures: {stats['selector_fixtures']} fixtures, b=4..6):")
        print(f"    each output Q has fiber 2^b in {fibers}; verified on {stats['selector_states']} states total")
    # projective normalization obstruction: exact counts
    print("  projective normalization: for each finite point (n-1 points), exactly p-1 projective")
    print("    scale representatives normalize to the same affine point; normalization is (p-1)-to-1")
    print("    without retaining the scale or a canonicalization certificate. Counts per fixture:")
    rows = []
    for fx in fixtures:
        n, p = fx["n"], fx["p"]
        rows.append([fx["name"], n - 1, p - 1, f"{math.log2(p-1):.3f}", "Z=0 is the separate point at infinity branch"])
    print(print_table(["fixture", "finite_pts", "scale_fiber", "log2(scale_fiber)", "exception"],
                      rows, aligns=['l', 'r', 'r', 'r', 'l']))
    print()

    # ------------------------------------------------------------------
    # 3. Construction simulations and enumerative recovery
    # ------------------------------------------------------------------
    print("[3] CONSTRUCTIONS, GARBAGE MEASUREMENTS, AND ENUMERATIVE RECOVERY")
    print("    Convention: microgate = conditional translation / unconditional doubling or halving /")
    print("    signed-digit conditional add / scalar CNOT / planted oracle gate. Point register labels")
    print("    are group elements i <-> [i]G; no circuit gate reads the label as a scalar except the")
    print("    explicitly charged zero-garbage dlog table.")
    print()

    std_rows = []
    ccu_rows = []
    rec_rows = []          # NAF, wNAF3, wNAF4 detailed
    sparse_stats = []      # token/entropy stats
    zero_rows = []
    plant_rows = []
    rnd_rows = []
    rperm_rows = []

    rec_defs = [
        ("NAF", 0, 3),
        ("wNAF3", 3, 5),
        ("wNAF4", 4, 9),
    ]
    plant_records = {}
    zero_records = {}
    std_records = {}
    naf_records = {}

    # storage for scaling
    series = defaultdict(list)
    all_clean_records = []  # non-planted, non-table scalar-mult/recoding records

    for fx in fixtures:
        name = fx["name"]
        n = fx["n"]
        p = fx["p"]
        b = fx["bits"]
        mask_b = (1 << b) - 1
        log2n = math.log2(n)

        # ---------------- standard binary scalar multiplication ----------------
        S_fwd = 2 * b
        S_inv = 2 * b
        # final states and inverse check on valid slice
        finals = set()
        inv_ok = 0
        for k in range(n):
            Q = bin_fwd_scalar(k, 0, b, n)
            finals.add((k, Q))
            if bin_inv_scalar(k, Q, b, n) == 0:
                inv_ok += 1
        assert len(finals) == n and inv_ok == n
        # garbage entropy (K retained)
        garbage_vals = Counter(k for k in range(n))
        H_g = entropy_counter(garbage_vals)
        # recovery: fix target k, Q=[k]G, enumerate g in 0..n-1, run inverse
        trials_list = []
        recover_ok = 0
        success_counts = []
        for k in range(n):
            Q = k  # index of [k]G
            found = None
            cnt = 0
            tr = 0
            for g in range(n):
                tr += 1
                # inverse circuit on (K=g, P=Q, A=0)
                P = bin_inv_scalar(g, Q, b, n)
                # initial slice: P=0, scalar g<n, ancillas zero
                if P == 0:
                    cnt += 1
                    if found is None:
                        found = (g, tr)
            success_counts.append(cnt)
            trials_list.append(found[1])
            if found[0] == k:
                recover_ok += 1
        assert all(c == 1 for c in success_counts) and recover_ok == n
        mean_tr = sum(trials_list) / n
        max_tr = max(trials_list)
        std_rec = {
            "name": name, "n": n, "b": b, "label": "standard_binary",
            "S_fwd": S_fwd, "S_inv": S_inv,
            "gphys": b, "gstates": len(garbage_vals), "H_g": H_g,
            "list_size": n, "r_eff": ceil_log2(n),
            "trials_mean": mean_tr, "trials_max": max_tr,
            "work_mean": mean_tr * S_inv, "work_worst": n * S_inv,
        }
        std_records[name] = std_rec
        series["b"].append(b)
        series["standard_log2_work"].append(math.log2(std_rec["work_mean"]))
        series["standard_eff_bits"].append(std_rec["r_eff"])
        series["standard_gstates_log2"].append(math.log2(len(garbage_vals)))
        std_rows.append([name, n, b, S_fwd, S_inv, b, len(garbage_vals),
                         f"{H_g:.3f}", f"{log2n:.3f}", n, std_rec["r_eff"],
                         f"{mean_tr:.2f}", f"{std_rec['work_mean']:.1f}",
                         f"{std_rec['work_worst']:.1f}", f"{n/n:.2f}"])
        all_clean_records.append(std_rec)

        # ---------------- Bennett compute-copy-uncompute ----------------------
        # F: (K,0)->(K,Q); COPY point index R ^= P (b CNOTs); F^{-1} uncomputes P.
        ccu_S_bit = 5 * b
        ccu_S_micro = 4 * b + 1
        inv_ok = 0
        for k in range(n):
            Q = bin_fwd_scalar(k, 0, b, n)
            P = bin_fwd_scalar(k, 0, b, n)
            R = 0 ^ P  # copy
            P = bin_inv_scalar(k, P, b, n)
            assert P == 0 and R == Q
            # reverse from guess g=K
            trials = 0
            found = None
            for g in range(n):
                trials += 1
                # start from final guess state (K=g, P=0, R=Q)
                P2 = bin_fwd_scalar(g, 0, b, n)
                R2 = Q ^ P2  # reverse copy bitwise XOR
                P2 = bin_inv_scalar(g, P2, b, n)
                if P2 == 0 and R2 == 0:
                    found = (g, trials)
            assert found is not None and found[0] == k
            inv_ok += 1
        # trials above are deterministic k+1 per target (list 0..n-1)
        ccu_trials = [k + 1 for k in range(n)]
        ccu_mean = sum(ccu_trials) / n
        ccu_rec = {
            "name": name, "n": n, "b": b, "label": "CCU",
            "S_fwd": ccu_S_micro, "S_inv": ccu_S_micro,
            "gphys": b, "gstates": n, "H_g": log2n,
            "list_size": n, "r_eff": ceil_log2(n),
            "trials_mean": ccu_mean, "trials_max": n,
            "work_mean": ccu_mean * ccu_S_micro, "work_worst": n * ccu_S_micro,
        }
        ccu_rows.append([name, n, b, ccu_S_bit, ccu_S_micro, b, n,
                         f"{log2n:.3f}", n, ccu_rec["r_eff"], f"{ccu_mean:.2f}",
                         f"{ccu_rec['work_mean']:.1f}", f"{ccu_rec['work_worst']:.1f}"])
        series["ccu_log2_work"].append(math.log2(ccu_rec["work_mean"]))
        all_clean_records.append(ccu_rec)

        # ---------------- signed-digit recodings ------------------------------
        L = b + 1
        for rname, w, alphabet_size in rec_defs:
            if rname == "NAF":
                vecs = [naf_vec(k, L) for k in range(n)]
                alphabet = [-1, 0, 1]
                digit_payload_bits = 1  # sign
                digit_bits_naive = 2    # ceil(log2 3)
            else:
                vecs = [wnaf_vec(k, w, L) for k in range(n)]
                half = 1 << (w - 1)
                alphabet = [d for d in range(-(half - 1), half, 2)] + [0]
                # sort for DP determinism
                alphabet = sorted(set(alphabet))
                # odd magnitudes 1,3,... => 2^(w-2) signs/magnitudes; payload = w-1 bits
                digit_payload_bits = w - 1
                digit_bits_naive = math.ceil(math.log2(len(alphabet)))
            # verify recoding bijection and digit constraints
            assert len(set(vecs)) == n
            assert all(digits_value(vecs[k]) == k for k in range(n))
            for k in range(n):
                D = vecs[k]
                if rname == "NAF":
                    for i in range(L - 1):
                        assert not (D[i] != 0 and D[i + 1] != 0)
                else:
                    for i in range(L):
                        if D[i] != 0:
                            for j in range(1, w):
                                if i + j < L:
                                    assert D[i + j] == 0
            # forward/inverse simulation and exact uniqueness over the n canonical vectors
            rec_inv_ok = 0
            q_valid_counts = []
            trials_list = []
            recover_ok = 0
            # simulate forward for all k: final digit vector unchanged and Q=k
            for k in range(n):
                Q = sd_fwd(vecs[k], 0, n)
                assert Q == k
                # inverse on exact final state
                assert sd_inv(vecs[k], Q, n) == 0
                rec_inv_ok += 1
            for k in range(n):
                Q = k
                valid_list = []
                first = None
                for idx, D in enumerate(vecs):
                    P0 = sd_inv(D, Q, n)
                    # input slice requires P=0 AND D canonical (we are iterating canonical list)
                    if P0 == 0:
                        valid_list.append(idx)
                        if first is None:
                            first = (idx, idx + 1)
                q_valid_counts.append(len(valid_list))
                assert valid_list == [k], (name, rname, k, valid_list[:5], len(valid_list))
                trials_list.append(first[1])
                if first[0] == k:
                    recover_ok += 1
            assert rec_inv_ok == n and recover_ok == n
            assert all(c == 1 for c in q_valid_counts)
            mean_tr = sum(trials_list) / n
            S_fwd_r = 3 * L  # proxy: L recoder stages + L doubles + L signed adds
            S_inv_r = 3 * L  # proxy: L signed subtracts + L halves + L recoder inverse stages
            gphys = L * digit_bits_naive
            packed_bits = L * math.log2(alphabet_size)
            rec_rec = {
                "name": name, "n": n, "b": b, "label": rname,
                "S_fwd": S_fwd_r, "S_inv": S_inv_r,
                "gphys": gphys, "gstates": n, "H_g": log2n,
                "list_size": n, "r_eff": ceil_log2(n),
                "trials_mean": mean_tr, "trials_max": n,
                "work_mean": mean_tr * S_inv_r, "work_worst": n * S_inv_r,
                "L": L, "packed_bits": packed_bits,
            }
            # ambient false positives if one naively enumerates all digit strings
            dp = ambient_value_counts(alphabet, L, n)
            amb_total = len(alphabet) ** L
            assert sum(dp) == amb_total
            amb_avg = sum(dp[k] for k in range(n)) / n
            amb_max = max(dp)
            rec_rows.append([name, rname, n, b, L, S_fwd_r, S_inv_r, gphys,
                             f"{packed_bits:.2f}", n, f"{log2n:.3f}", rec_rec["r_eff"],
                             f"{mean_tr:.2f}", f"{rec_rec['work_mean']:.1f}",
                             f"{rec_rec['work_worst']:.1f}", amb_total,
                             f"{amb_avg:.1f}", f"{amb_max}"])
            if rname == "NAF":
                naf_records[name] = rec_rec
            series[f"{rname}_log2_work"].append(math.log2(rec_rec["work_mean"]))
            series[f"{rname}_eff_bits"].append(rec_rec["r_eff"])
            series[f"{rname}_gstates_log2"].append(log2n)
            series[f"{rname}_gphys"].append(gphys)
            series[f"{rname}_packed"].append(packed_bits)
            all_clean_records.append(rec_rec)

            # sparse token / sign-only statistics
            ms = []
            event_raw = []
            sign_patterns = []
            pos_bits = max(1, (L - 1).bit_length())
            header_bits = L.bit_length()
            for k in range(n):
                D = vecs[k]
                events = [(i, d) for i, d in enumerate(D) if d != 0]
                m = len(events)
                ms.append(m)
                event_raw.append(header_bits + m * (pos_bits + digit_payload_bits))
                sign_patterns.append(tuple(1 if d > 0 else -1 for _, d in events))
                # exact reconstruction from sparse events
                assert sum(d << i for i, d in events) == k
            mcnt = Counter(ms)
            H_m = entropy_counter(mcnt)
            sp = Counter(sign_patterns)
            sparse_stats.append({
                "name": name, "rec": rname, "n": n, "b": b, "L": L,
                "avg_m": sum(ms) / n, "max_m": max(ms),
                "H_m": H_m, "H_cond": log2n - H_m,
                "event_raw": sum(event_raw) / n,
                "pos_bits": pos_bits, "digit_bits": digit_payload_bits,
                "header_bits": header_bits,
                "sign_distinct": len(sp), "sign_maxfiber": max(sp.values()),
                "amb_total": amb_total, "amb_avg": amb_avg, "amb_max": amb_max,
            })
            series[f"{rname}_avg_m"].append(sum(ms) / n)
            series[f"{rname}_event_raw"].append(sum(event_raw) / n)
            series[f"{rname}_H_m"].append(H_m)

        # ---------------- zero-garbage table lookup construction ---------------
        # Gates: F (2b), T: A ^= dlog(P) using n-entry table (n*b table CNOTs),
        # X: K ^= A (b), T again.  Table has n entries = n*b bits.
        T_cnot = n * b
        S_table_cnot = 2 * b + 2 * T_cnot + b
        S_oracle_micro = 2 * b + 2 + b
        C_synth_bits = n * b
        T_zero_full = C_synth_bits + S_table_cnot
        zero_ok = 0
        for k in range(n):
            Q = bin_fwd_scalar(k, 0, b, n)
            A = Q  # T: A ^= table[P] = dlog(P)
            K = k ^ A
            A ^= Q
            assert K == 0 and Q == k and A == 0
            # reverse from (K=0, P=Q, A=0), garbage guess g=0 (only one state)
            K2 = 0
            P2 = Q
            A2 = 0
            A2 ^= P2  # T
            K2 ^= A2  # X
            A2 ^= P2  # T
            P2 = bin_inv_scalar(K2, P2, b, n)
            if K2 == k and P2 == 0 and A2 == 0:
                zero_ok += 1
        assert zero_ok == n
        # invalid scalar encodings K>=n remain distinct in full K register
        ext = set()
        for K0 in range(1 << b):
            q = bin_fwd_scalar(K0, 0, b, n)
            ext.add((K0 ^ q, q))
        assert len(ext) == (1 << b)
        zero_records[name] = {
            "n": n, "b": b, "S_table_cnot": S_table_cnot,
            "C_synth_bits": C_synth_bits, "T_full": T_zero_full,
            "S_oracle_micro": S_oracle_micro, "table_entries": n,
        }
        zero_rows.append([name, n, b, S_oracle_micro, S_table_cnot, n, C_synth_bits,
                          T_zero_full, 0, 1, 1, n, "yes"])
        series["zero_log2_work"].append(math.log2(T_zero_full))
        series["zero_eff_bits"].append(0)
        # also log2(work) against b for comparisons
        # not a compact circuit: C_synth=Theta(n*b) bits

        # ---------------- planted positive control -----------------------------
        r = b // 3  # floor(b/3)
        r = max(0, r)
        S_plant = 3 + b + r  # 3 planted oracle microgates + scalar CNOTs
        # forward checks + garbage values
        gvals = []
        inv_ok = 0
        for k in range(n):
            K, P, A, G = planted_forward(k, n, b, r)
            assert K == 0 and P == plant_pi(k, n) and A == 0
            assert G == (k & ((1 << r) - 1) if r > 0 else 0)
            gvals.append(G)
            # reverse exact final state
            K2, P2, A2, G2 = planted_inverse_guess(G, P, n, b, r)
            if (K2, P2, A2, G2) == (k, 0, 0, 0):
                inv_ok += 1
        assert inv_ok == n
        gcnt = Counter(gvals)
        H_plant = entropy_counter(gcnt)
        list_size = 1 << r
        trials_list = []
        recover_ok = 0
        valid_per_q = []
        for k in range(n):
            Q = plant_pi(k, n)
            hk = k & ((1 << r) - 1) if r > 0 else 0
            found = None
            cnt = 0
            for gp in range(list_size):
                tr = gp + 1
                K2, P2, A2, G2 = planted_inverse_guess(gp, Q, n, b, r)
                if P2 == 0 and A2 == 0 and G2 == 0 and K2 < n:
                    cnt += 1
                    if found is None:
                        found = (K2, tr)
            valid_per_q.append(cnt)
            assert cnt == 1 and found[0] == k
            trials_list.append(found[1])
            recover_ok += 1
        mean_tr = sum(trials_list) / n
        max_tr = max(trials_list)
        plant_rec = {
            "name": name, "n": n, "b": b, "label": "planted",
            "S_fwd": S_plant, "S_inv": S_plant,
            "gphys": r, "gstates": len(gcnt), "H_g": H_plant,
            "list_size": list_size, "r_eff": r,
            "trials_mean": mean_tr, "trials_max": max_tr,
            "work_mean": mean_tr * S_plant, "work_worst": list_size * S_plant,
        }
        plant_records[name] = plant_rec
        plant_rows.append([name, n, b, r, f"{r/b:.3f}", S_plant, S_plant,
                           len(gcnt), f"{H_plant:.3f}", list_size,
                           f"{mean_tr:.2f}", max_tr, f"{plant_rec['work_mean']:.1f}",
                           f"{plant_rec['work_worst']:.1f}", f"{recover_ok}/{n}"])
        series["planted_log2_work"].append(math.log2(plant_rec["work_mean"]))
        series["planted_eff_bits"].append(r)

        # ---------------- random reversible circuit negative control ------------
        a = b                    # physical garbage bits
        N = b + a                # total bits
        ngates = 6 * N
        gate_seed = 20261215 + n
        gates = make_random_circuit(N, gate_seed, ngates)
        perm, invperm = build_random_perm(N, gates)
        assert len(set(perm)) == 1 << N
        qmask = (1 << b) - 1
        valid_by_Q = defaultdict(list)
        for y in range(1 << N):
            x = invperm[y]
            if x < n:  # valid input: ancilla zero and scalar < n
                Q = y & qmask
                gg = y >> b
                valid_by_Q[Q].append(gg)
        for Q in valid_by_Q:
            valid_by_Q[Q].sort()
        assert sum(len(v) for v in valid_by_Q.values()) == n
        loads = [len(valid_by_Q.get(Q, ())) for Q in range(1 << b)]
        load_zero = sum(1 for v in loads if v == 0)
        load_one = sum(1 for v in loads if v == 1)
        load_multi = sum(1 for v in loads if v >= 2)
        load_max = max(loads) if loads else 0
        r_sub = b // 3
        trials_exact = []
        trials_first = []
        first_equals_target = 0
        subset_target_recovered = 0
        target_gs = []
        gvals_rnd = []
        for k in range(n):
            y = perm[k]
            Q = y & qmask
            Gk = y >> b
            target_gs.append(Gk)
            gvals_rnd.append(Gk)
            gs = valid_by_Q[Q]
            rank = gs.index(Gk) + 1
            trials_exact.append(Gk + 1)
            trials_first.append(rank)
            first_g = gs[0]
            if first_g == Gk:
                first_equals_target += 1
            # subset scan g in [0, 2^r_sub)
            got = None
            for gp in range(1 << r_sub):
                x = invperm[Q | (gp << b)]
                if x < n:
                    got = x
                    break
            if got == k:
                subset_target_recovered += 1
        gc = Counter(gvals_rnd)
        H_rnd = entropy_counter(gc)
        rnd_rec = {
            "name": name, "n": n, "b": b, "label": "random_circuit",
            "S_fwd": ngates, "S_inv": ngates,
            "gphys": a, "gstates": len(gc), "H_g": H_rnd,
            "list_size": 1 << a, "r_eff": a,
            "trials_mean": sum(trials_exact) / n,
            "trials_max": max(trials_exact),
            "work_mean": (sum(trials_exact) / n) * ngates,
            "work_first_mean": (sum(trials_first) / n) * ngates,
            "work_worst": (1 << a) * ngates,
        }
        rnd_rows.append([name, n, b, a, ngates, ngates,
                         f"{load_zero}/{load_one}/{load_multi}", load_max,
                         f"{rnd_rec['trials_mean']:.2f}",
                         f"{sum(trials_first)/n:.2f}",
                         f"{first_equals_target/n:.3f}",
                         f"{subset_target_recovered/n:.4f}",
                         len(gc), f"{H_rnd:.3f}"])
        series["random_log2_trials_exact"].append(math.log2(rnd_rec["trials_mean"]))
        series["random_log2_work"].append(math.log2(rnd_rec["work_mean"]))
        series["random_first_valid_log2_work"].append(math.log2(rnd_rec["work_first_mean"]))

        # ---------------- random permutation table negative control ------------
        rng_perm = random.Random(20261215 + 1000 + n)
        arr = list(range(n))
        rng_perm.shuffle(arr)  # rho(k) = arr[k]
        inv_arr = [0] * n
        for k, v in enumerate(arr):
            inv_arr[v] = k
        # inverse table has n entries of b bits each
        rp_ok = 0
        for k in range(n):
            Q = arr[k]
            if inv_arr[Q] == k:
                rp_ok += 1
        assert rp_ok == n
        rperm_rows.append([name, n, b, n, n * b, 1, 1, "no (table Theta(n))"])

    # ---- print standard table ----
    print("3.1 Standard copy-preserving binary scalar multiplication (K retained)")
    print(print_table(
        ["fixture", "n", "b", "S_fwd", "S_inv", "gphys_bits", "gstates", "H(g)",
         "log2(n)", "list_size", "r_eff", "trials_mean", "work_mean", "work_worst", "recovered"],
        std_rows,
        aligns=['l', 'r', 'r', 'r', 'r', 'r', 'r', 'r', 'r', 'r', 'r', 'r', 'r', 'r', 'r']))
    print("    gates are microgates: b doublings + b bit-controlled translations (forward); inverse symmetric.")
    print("    work = trials * inverse microgates; recovery uses Test: inverse state has P=0 and scalar g<n.")
    print()

    print("3.2 Bennett compute-copy-uncompute (F, COPY Q, F^{-1})")
    print(print_table(
        ["fixture", "n", "b", "S_bit(5b)", "S_micro(4b+1)", "gphys_bits", "gstates",
         "H(g)", "list_size", "r_eff", "trials_mean", "work_mean", "work_worst"],
        ccu_rows,
        aligns=['l', 'r', 'r', 'r', 'r', 'r', 'r', 'r', 'r', 'r', 'r', 'r', 'r']))
    print("    F retains K; after F+COPY+F^{-1} the state is (K=k, P=0, R=Q), so garbage is still K (b bits).")
    print("    COPY is b CNOTs on the b-bit index-labelled point register (R ^= P).")
    print()

    print("3.3 Signed-digit recodings NAF, wNAF(w=3), wNAF(w=4) (digit register D retained)")
    print(print_table(
        ["fixture", "recoding", "n", "b", "L", "S_fwd*", "S_inv*", "gphys_bits",
         "packed_bits", "gstates", "H(g)", "r_eff", "trials_mean", "work_mean",
         "work_worst", "ambient_strings", "amb_avg_valid/Q", "amb_max_valid/Q"],
        rec_rows,
        aligns=['l', 'l', 'r', 'r', 'r', 'r', 'r', 'r', 'r', 'r', 'r', 'r', 'r', 'r', 'r', 'r', 'r', 'r']))
    print("    * proxy gate counts: L recoder stages + L doublings + L signed conditional adds forward;")
    print("      inverse symmetric. Exact signed-digit scalar-mult state simulation and canonical-list")
    print("      uniqueness were enumerated; bit-level recoder synthesis is NOT done (proxy).")
    print("    gphys_bits = L * ceil(log2 alphabet_size); packed_bits = L*log2(alphabet_size).")
    print("    Valid digit vectors for k in [0,n) number exactly n; ambient digit strings are alphabet^L.")
    print("    amb_avg_valid/Q, amb_max_valid/Q count ALL ambient strings satisfying value(D)=Q mod n,")
    print("    i.e. false positives if one tests only P=0 without the canonical-input-slice test.")
    print()

    print("3.4 Zero-garbage table-lookup construction (uses an n-entry dlog table)")
    print(print_table(
        ["fixture", "n", "b", "S_oracle_micro", "S_table_CNOT", "table_entries",
         "C_synth_bits", "T_full_bits", "gphys_bits", "gstates", "trials", "recovered", "valid+invalidK_injective"],
        zero_rows,
        aligns=['l', 'r', 'r', 'r', 'r', 'r', 'r', 'r', 'r', 'r', 'r', 'r', 'c']))
    print("    Circuit: F (scalar mult), T: A ^= table[P] (n-entry dlog lookup), K ^= A, T again.")
    print("    Final state (0,Q,0): zero garbage, one inverse call recovers k.  Cost is the table:")
    print("    C_synth_bits = n*b, table CNOT count per T = n*b, T_full = C_synth + S_inv ~ 3*n*b.")
    print("    Invalid scalar encodings K>=n stay distinct in the full K register (checked),")
    print("    but are rejected by the input-slice Test K<n.")
    print()

    print("3.5 Positive planted control: pi(k) = 3k+5 mod n, r=floor(b/3) garbage bits")
    print(print_table(
        ["fixture", "n", "b", "r", "r/b", "S_fwd", "S_inv", "gstates", "H(g)",
         "list_size", "trials_mean", "trials_max", "work_mean", "work_worst", "recovered"],
        plant_rows,
        aligns=['l', 'r', 'r', 'r', 'r', 'r', 'r', 'r', 'r', 'r', 'r', 'r', 'r', 'r', 'r']))
    print("    Forward: P ^= pi(K); G ^= low_r(K); A ^= pi^{-1}(P); K ^= A; A ^= pi^{-1}(P).")
    print("    pi and pi^{-1} are planted cheaply-invertible affine maps (3 planted oracle microgates,")
    print("    plus b+r scalar CNOTs).  This is NOT a generic-group scalar-multiplication circuit:")
    print("    the inverse of the point label is supplied by the planting.  It validates that when")
    print("    a genuine r-bit garbage index exists, 2^r inverse calls recover k with one valid guess.")
    print()

    print("3.6 Negative control: seeded random reversible circuit on b+a bits (a=b garbage bits)")
    print(print_table(
        ["fixture", "n", "b", "a", "G_fwd", "G_inv", "Q_load 0/1/>=2", "max_load",
         "trials_exact_mean", "trials_first_mean", "first_is_target", "subset_r=b//3_recovered",
         "distinct_g", "H(g)"],
        rnd_rows,
        aligns=['l', 'r', 'r', 'r', 'r', 'r', 'c', 'r', 'r', 'r', 'r', 'r', 'r', 'r']))
    print("    Circuit = 6*N random NOT/CNOT/SWAP/Toffoli gates, N=2b, fixed seed 20261215+n.")
    print("    Inputs: scalar k in [0,n), ancilla=0.  Output split: low b bits Q, high a bits g.")
    print("    Valid output (Q,g): inverse circuit returns scalar<n (ancilla 0).  Q_load counts how many")
    print("    of the 2^b Q labels have 0, 1, or >=2 valid garbage values across all 2^a garbage strings.")
    print("    trials_exact_mean scans g=0,1,... until the target k's own g; trials_first_mean scans")
    print("    until any valid preimage for that Q; first_is_target is the fraction where those agree.")
    print("    subset_r=b//3_recovered is the fraction of targets recovered by scanning only 2^(b//3) g's.")
    print("    Random circuits spread garbage over all a=b bits; no compact indexing exists.")
    print()

    print("3.7 Negative control: seeded random permutation rho on Z/n (table only)")
    print(print_table(
        ["fixture", "n", "b", "inverse_table_entries", "table_bits(n*b)", "trials", "recovered", "compact_circuit"],
        rperm_rows,
        aligns=['l', 'r', 'r', 'r', 'r', 'r', 'r', 'l']))
    print("    Garbage can be taken as 0/constant and trials=1, but computing rho^{-1}(Q) needs the")
    print("    Theta(n)-entry table; this is the same synthesis obstruction as the zero-garbage table.")
    print()

    # ------------------------------------------------------------------
    # 4. Sparse token statistics
    # ------------------------------------------------------------------
    print("[4] SPARSE NONZERO-TOKEN STATISTICS VS ACTUAL GARBAGE INFORMATION")
    rows = []
    for sp in sparse_stats:
        rows.append([sp["name"], sp["rec"], sp["n"], sp["b"], sp["L"],
                     f"{sp['avg_m']:.3f}", sp["max_m"], f"{sp['H_m']:.3f}",
                     f"{sp['H_cond']:.3f}", f"{math.log2(sp['n']):.3f}",
                     f"{sp['event_raw']:.2f}", f"{sp['event_raw']/sp['b']:.2f}",
                     sp["sign_distinct"], sp["sign_maxfiber"]])
    print(print_table(
        ["fixture", "recoding", "n", "b", "L", "avg_nonzero", "max_nonzero", "H(m)",
         "H(D|m)", "log2(n)", "event_raw_bits", "event_raw/b", "sign_patterns", "max_sign_fiber"],
        rows,
        aligns=['l', 'l', 'r', 'r', 'r', 'r', 'r', 'r', 'r', 'r', 'r', 'r', 'r', 'r']))
    print("    m = number of nonzero digits.  H(D)=log2(n) because D(k) is injective on k=0..n-1.")
    print("    event_raw_bits = header_bits + m*(position_bits + digit_payload_bits), averaged over k;")
    print("    position_bits=ceil(log2 L), digit_payload_bits=1 (NAF sign) or w-1 (wNAF odd magnitude+sign).")
    print("    Keeping only signs of nonzero digits collapses many scalars (max_sign_fiber>1), so signs")
    print("    alone are not a usable selector/garbage state; positions carry the remaining entropy.")
    print()

    # ------------------------------------------------------------------
    # 5. Scaling / threshold summary
    # ------------------------------------------------------------------
    print("[5] THRESHOLD AND SCALING SUMMARY (b = ceil(log2 n), 4 <= b <= 8)")
    bs = series["b"]
    fit_specs = [
        ("standard effective garbage bits r_eff", "standard_eff_bits"),
        ("standard log2(garbage states)", "standard_gstates_log2"),
        ("standard log2(mean inverse work)", "standard_log2_work"),
        ("CCU log2(mean inverse work)", "ccu_log2_work"),
        ("NAF effective garbage bits r_eff", "NAF_eff_bits"),
        ("NAF log2(garbage states)", "NAF_gstates_log2"),
        ("NAF physical bits L*2", "NAF_gphys"),
        ("NAF packed bits L*log2(3)", "NAF_packed"),
        ("NAF avg nonzero tokens m", "NAF_avg_m"),
        ("NAF avg event_raw bits", "NAF_event_raw"),
        ("NAF log2(mean inverse work)", "NAF_log2_work"),
        ("wNAF3 log2(garbage states)", "wNAF3_gstates_log2"),
        ("wNAF3 physical bits 3L", "wNAF3_gphys"),
        ("wNAF3 avg nonzero tokens m", "wNAF3_avg_m"),
        ("wNAF3 avg event_raw bits", "wNAF3_event_raw"),
        ("wNAF3 log2(mean inverse work)", "wNAF3_log2_work"),
        ("wNAF4 log2(garbage states)", "wNAF4_gstates_log2"),
        ("wNAF4 physical bits 4L", "wNAF4_gphys"),
        ("wNAF4 avg nonzero tokens m", "wNAF4_avg_m"),
        ("wNAF4 avg event_raw bits", "wNAF4_event_raw"),
        ("wNAF4 log2(mean inverse work)", "wNAF4_log2_work"),
        ("zero-table log2(T_full)", "zero_log2_work"),
        ("planted log2(mean inverse work)", "planted_log2_work"),
        ("planted effective garbage bits r=floor(b/3)", "planted_eff_bits"),
        ("random circuit log2(target-exact mean trials)", "random_log2_trials_exact"),
        ("random circuit log2(target-exact mean inverse work)", "random_log2_work"),
        ("random circuit log2(first-valid scan work; may return other preimage)", "random_first_valid_log2_work"),
    ]
    rows = []
    for label, key in fit_specs:
        if len(series[key]) == len(bs):
            slope, intercept, r2 = linfit(bs, series[key])
            rows.append([label, f"{slope:.4f}", f"{intercept:.4f}", f"{r2:.5f}"])
    print(print_table(["quantity Y", "slope vs b", "intercept", "R^2"], rows,
                      aligns=['l', 'r', 'r', 'r']))
    print("    Note: log2(n) = b - delta with 0 <= delta < 1, so slopes near 1 for exact garbage-state")
    print("    entropy are structural (log2 n), not merely an empirical accident.  NAF/wNAF token")
    print("    counts have finite-size slopes 0.39 (NAF), 0.28 (wNAF3), 0.24 (wNAF4) on b=4..8")
    print("    (toward nonzero densities 1/3, 1/4, 1/5), but those are counts of nonzero digits,")
    print("    NOT garbage bits: the retained digit vector still has n states.")
    print()

    # threshold checks
    print("Threshold checks against b/3 (effective enumerable garbage bits r_eff = ceil(log2 list_size)):")
    clean_fail = 0
    clean_total = 0
    for rec in all_clean_records:
        clean_total += 1
        if rec["r_eff"] * 3 <= rec["b"]:
            clean_fail += 1
        assert rec["r_eff"] == rec["b"], rec
    print(f"  scalar-mult/recoding records (standard, CCU, NAF, wNAF3, wNAF4): {clean_total}")
    print(f"  records with r_eff <= b/3: {clean_fail} (minimum r_eff/b = 1.000 by construction)")
    print(f"  token-count trap: NAF avg nonzero/b ranges {min(s['avg_m']/s['b'] for s in sparse_stats if s['rec']=='NAF'):.3f}"
          f"..{max(s['avg_m']/s['b'] for s in sparse_stats if s['rec']=='NAF'):.3f};"
          f" wNAF4 ranges {min(s['avg_m']/s['b'] for s in sparse_stats if s['rec']=='wNAF4'):.3f}"
          f"..{max(s['avg_m']/s['b'] for s in sparse_stats if s['rec']=='wNAF4'):.3f}")
    print("  yet all these recodings retain n distinct garbage states (entropy log2 n ~ b bits).")
    print("  zero-garbage table lookup: r_eff=0 passes the garbage threshold only because C_synth=n*b")
    print("    bits (n-entry dlog table) and T_full ~ 3*n*b; synthesis is Theta(n), not sub-exponential.")
    print("  planted control: r=floor(b/3) passes and enumerates in 2^r inverse calls, but its point")
    print("    permutation pi and inverse pi^{-1} are planted; not a generic-group scalar-mult circuit.")
    print("  random reversible circuit: a=b garbage bits; scanning only 2^(b/3) values recovers few/no")
    print("    targets (see subset column); full enumeration needs ~2^(a-1) trials on average.")
    print("  random permutation table: garbage 0, but inverse table has n entries = Theta(n) bits.")
    print("  RESULT: no genuine scalar-multiplication or recoding construction reached r_eff <= b/3.")
    print("          No O(n^(1/3)) claim; negative finite result.")
    print()

    # ------------------------------------------------------------------
    # 6. Planted r-sweep on the largest fixture
    # ------------------------------------------------------------------
    print("[6] PLANTED CONTROL r-SWEEP ON E251 (n=251, b=8)")
    fx_max = [f for f in fixtures if f["name"] == "E251"][0]
    n = fx_max["n"]
    b = fx_max["bits"]
    rows = []
    for rr in range(0, 7):
        S = 3 + b + rr
        trials = []
        ok = 0
        vals = []
        for k in range(n):
            hk = k & ((1 << rr) - 1) if rr > 0 else 0
            vals.append(hk)
            Q = plant_pi(k, n)
            found = None
            cnt = 0
            for gp in range(1 << rr):
                K2, P2, A2, G2 = planted_inverse_guess(gp, Q, n, b, rr)
                if P2 == 0 and A2 == 0 and G2 == 0 and K2 < n:
                    cnt += 1
                    if found is None:
                        found = (K2, gp + 1)
            assert cnt == 1 and found[0] == k
            trials.append(found[1])
            ok += 1
        mean_tr = sum(trials) / n
        rows.append([rr, 1 << rr, S, f"{mean_tr:.2f}", max(trials),
                     sum(trials), f"{mean_tr * S:.1f}", f"{(1 << rr) * S}",
                     len(set(vals)), f"{ok}/{n}"])
    print(print_table(
        ["r", "list_size=2^r", "S_fwd=S_inv", "trials_mean", "trials_max",
         "total_trials_all_k", "work_mean", "work_worst", "distinct_g", "recovered"],
        rows,
        aligns=['r', 'r', 'r', 'r', 'r', 'r', 'r', 'r', 'r', 'r']))
    print("    r=floor(8/3)=2 at b=8.  Enumeration work is Theta(2^r * S); at r=b//3 this is")
    print("    ~2^(b/3)*O(b).  All 251 targets recovered exactly for every r; one valid g per Q.")
    print()

    # ------------------------------------------------------------------
    # 7. Cost accounting summary
    # ------------------------------------------------------------------
    print("[7] FULL COST ACCOUNTING (per fixture, selected constructions)")
    print("    T = C_synth + (trials_mean * S_inv) / s;  s=1 for all exact lists; memory = circuit + list.")
    rows = []
    for fx in fixtures:
        name = fx["name"]
        n = fx["n"]
        b = fx["bits"]
        std = std_records[name]
        naf = naf_records[name]
        zr = zero_records[name]
        pr = plant_records[name]
        rows.append([name, n, b,
                     f"{std['r_eff']} / {std['work_mean']:.1f}",
                     f"{naf['r_eff']} / {naf['work_mean']:.1f}",
                     f"NAF gphys={naf['gphys']}",
                     f"zero: C={zr['C_synth_bits']} / T={zr['T_full']}",
                     f"planted r={pr['r_eff']}: work_mean={pr['work_mean']:.1f}"])
    print(print_table(
        ["fixture", "n", "b", "standard r_eff/work_mean", "NAF r_eff/work_mean",
         "NAF physical", "zero-table (bits)", "planted control"],
        rows,
        aligns=['l', 'r', 'r', 'r', 'r', 'l', 'l', 'l']))
    print("    Standard/NAF work_mean is in inverse microgates; zero-table in CNOT/table bits;")
    print("    planted control in planted-oracle microgates (work_mean = actual mean trials * (3+b+r)).")
    print("    Memory for standard/recoding enumeration: O(b) circuit + list of n garbage states if")
    print("    materialized (or O(1) streaming via recoding k -> D(k) in O(b) per trial).  Zero-table")
    print("    memory: n*b table bits.  Planted: O(b+r) circuit + 2^r garbage list streamed.")
    print()
    print("All assertions passed.  Elapsed runtime_sec = %.3f" % (time.perf_counter() - t0))


if __name__ == "__main__":
    main()
