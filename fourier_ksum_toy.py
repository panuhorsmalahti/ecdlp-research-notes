"""Fourier / sparse-convolution / additive-structure probes for m=6 bounded
decomposition in a prime-order elliptic-curve group.

This is a self-contained toy study.  It does NOT claim an ECDLP break.  It
tests, on exact small instances and synthetic critical-density cyclic groups
Z/n with n ~ B^6:

  A. Exact full-length cyclic convolution (dense FFT) vs pair-sum / 3+3 MITM
     costs for single-target 6SUM.
  B. Full Fourier support (Chebotarev/uncertainty), random-frequency sampling
     error, and failure of non-homomorphic modular folding / NTT length q<n.
  C. Additive structure: random S vs arithmetic-progression control, and
     actual elliptic-curve factor-base logs vs random subsets.

Run: python fourier_ksum_toy.py  (deterministic; well under 60 s)
"""

import math
import random
import time
from collections import Counter, defaultdict
from itertools import combinations_with_replacement

import numpy as np
from sympy import nextprime


# ----------------------------------------------------------------------------
# Basic EC arithmetic for the curve checks (small prime fields only)
# ----------------------------------------------------------------------------
def ec_add(P, Q, a, p):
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
        lam = (y2 - y1) * pow(x2 - x1, p - 2, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_mul(k, P, a, p):
    R = None
    Q = P
    while k:
        if k & 1:
            R = ec_add(R, Q, a, p)
        Q = ec_add(Q, Q, a, p)
        k >>= 1
    return R


def count_ec_points(p, a, b):
    """#E(F_p) for y^2=x^3+ax+b (affine points plus O)."""
    n = 1
    for x in range(p):
        r = (x * x * x + a * x + b) % p
        if r == 0:
            n += 1
        elif pow(r, (p - 1) // 2, p) == 1:
            n += 2
    return n


def ec_factor_base_logs(p, a, b, n, G, B):
    """First B x-values with a point on E, mapped to logs base G in Z/n."""
    # discrete-log table
    dlog = {}
    P = None
    for k in range(n):
        dlog[P] = k
        P = ec_add(P, G, a, p)
    assert P is None and len(dlog) == n
    logs = []
    used_x = []
    for x in range(p):
        rhs = (x * x * x + a * x + b) % p
        y = None
        if rhs == 0:
            y = 0
        else:
            for yy in range(1, p):
                if yy * yy % p == rhs:
                    y = yy
                    break
        if y is not None:
            pt = (x, y)
            assert pt in dlog, "point not in <G>"
            logs.append(dlog[pt])
            used_x.append(x)
            if len(logs) == B:
                break
    return logs


# ----------------------------------------------------------------------------
# Exact combinatorial / MITM baselines
# ----------------------------------------------------------------------------
def brute_ordered_6counts(S, n):
    """Exact ordered 6-tuple counts for small |S|, via unordered multisets."""
    B = len(S)
    out = defaultdict(int)
    for comb in combinations_with_replacement(S, 6):
        cnt = Counter(comb)
        mult = 720
        for c in cnt.values():
            mult //= math.factorial(c)
        out[sum(comb) % n] += mult
    return out


def ordered_triple_counts(S, n):
    d = defaultdict(int)
    for x in S:
        for y in S:
            xy = (x + y) % n
            for z in S:
                d[(xy + z) % n] += 1
    return d


def exact_6count_from_triples(t3, T, n):
    tot = 0
    for v, c in t3.items():
        w = t3.get((T - v) % n)
        if w:
            tot += c * w
    return tot


def cyclic_conv_power_np(S, n, power=6):
    arr = np.zeros(n, dtype=np.float64)
    for s in S:
        arr[s] += 1.0
    F = np.fft.fft(arr)
    out = np.rint(np.fft.ifft(F ** power).real).astype(np.int64)
    return out, F


def fit_slope(xs, ys):
    lx = np.log(np.asarray(xs, dtype=float))
    ly = np.log(np.asarray(ys, dtype=float))
    m, _ = np.polyfit(lx, ly, 1)
    return float(m)


# ----------------------------------------------------------------------------
# Part A: critical-density cyclic groups n ~ B^6, exact FFT vs MITM
# ----------------------------------------------------------------------------
def part_a():
    print("=" * 78)
    print("PART A: exact 6SUM on Z/n, n ~ B^6 (critical density), random S")
    print("Check: FFT cyclic convolution == brute ordered 6-tuple counts;")
    print("       full FFT costs Theta(n)=Theta(B^6), MITM33 ~B^3, pair-scan ~B^4.")
    print("=" * 78)
    Bs = [4, 5, 6, 8, 10]
    rows = []
    for B in Bs:
        n = int(nextprime(B ** 6))
        rng = random.Random(20261215 + B)
        S = rng.sample(range(n), B)

        # exact FFT sixth power
        t0 = time.perf_counter()
        c6, F = cyclic_conv_power_np(S, n, 6)
        t_fft = time.perf_counter() - t0
        t0 = time.perf_counter()
        c6b, _ = cyclic_conv_power_np(S, n, 6)
        t_fft = min(t_fft, time.perf_counter() - t0)

        # exact brute validation (B<=10 => C(B+5,6)<=5005)
        brute = brute_ordered_6counts(S, n)
        ok = (np.count_nonzero(c6) == len(brute)
              and all(int(c6[k]) == v for k, v in brute.items())
              and int(c6.sum()) == B ** 6)
        max_err = max(abs(int(c6[k]) - v) for k, v in brute.items())
        # also check no spurious positive entries outside brute support
        supp_fft = set(np.nonzero(c6)[0].tolist())
        ok = ok and (supp_fft == set(brute.keys()))

        # unordered pair sums C = S+S
        pc = Counter()
        for i in range(B):
            for j in range(i, B):
                pc[(S[i] + S[j]) % n] += 1
        Ckeys = sorted(pc.keys())
        N = len(Ckeys)
        pairs_total = B * (B + 1) // 2
        pair_coll = pairs_total - N

        # C+C = 4S distinct support
        s4 = set()
        for i in range(N):
            for j in range(i, N):
                s4.add((Ckeys[i] + Ckeys[j]) % n)
        n4 = len(s4)

        # 3+3 MITM: unordered triple-sum table (with multiplicity), full scan
        t3 = Counter()
        triples_total = 0
        for comb in combinations_with_replacement(range(B), 3):
            triples_total += 1
            t3[(S[comb[0]] + S[comb[1]] + S[comb[2]]) % n] += 1
        T3keys = sorted(t3.keys())
        mitm_build = len(T3keys)
        # reachable target: sum of 6 random elements of S
        Treach = sum(rng.choice(S) for _ in range(6)) % n
        # early-stop expected scan on shuffled table keys (average 5 orders)
        scans_r = []
        for _ in range(5):
            keys = T3keys[:]
            rng.shuffle(keys)
            c = 0
            for k in keys:
                c += 1
                if (Treach - k) % n in t3:
                    break
            scans_r.append(c)
        mitm_q_reach = sum(scans_r) / len(scans_r)
        # control target not reachable
        while True:
            Tctrl = rng.randrange(n)
            if int(c6[Tctrl]) == 0:
                break
        mitm_q_ctrl = len(T3keys)

        # pair-sum table C + scan pairs of C, lookup in C (3SUM on C)
        Cset = set(Ckeys)
        scan_r = []
        for _ in range(1):
            c = 0
            found = False
            pairs = [(Ckeys[i], Ckeys[j]) for i in range(N) for j in range(i + 1)]
            rng.shuffle(pairs)
            for a, b2 in pairs:
                c += 1
                if (Treach - a - b2) % n in Cset:
                    found = True
                    break
            scan_r.append((c, found))
        pairq_reach_ops, pairq_found = scan_r[0]
        pairq_ctrl_ops = len(pairs)
        # if reachable target happened to have no C+C+C rep because pair-scan
        # treats C as distinct keys while target built from S; check exact count:
        pairq_found = pairq_found or False

        multisets6 = math.comb(B + 5, 6)
        rows.append(dict(B=B, n=n, N=N, n4=n4, n6=len(brute),
                         t_fft=t_fft, t3=len(T3keys),
                         mitm_build=mitm_build, mitm_q_r=mitm_q_reach,
                         mitm_q_c=mitm_q_ctrl,
                         pairq_r=pairq_reach_ops, pairq_c=pairq_ctrl_ops,
                         pair_coll=pair_coll, ok=ok, max_err=max_err,
                         multisets6=multisets6))
        print(f"B={B:2d} n={n:8d} |S+S|={N:4d} |4S|={n4:6d} |6S|={len(brute):5d} "
              f"C(B+5,6)={multisets6:5d} ratio6={len(brute)/n:.5f} "
              f"coll={pair_coll} fft_ok={ok} err={max_err}")
        print(f"      T3_keys={len(T3keys):4d} mitm_build={mitm_build:4d} "
              f"mitm_q(reach/ctrl)={mitm_q_reach:6.1f}/{mitm_q_ctrl:4d} "
              f"pair_scan(reach/ctrl)={pairq_reach_ops:5d}/{pairq_ctrl_ops:5d} "
              f"fft={t_fft*1e3:.1f} ms")

    print("\nLog-log slopes vs B (exponent in n is slope/6 at n~B^6):")
    for key, label in [
        ("N", "|S+S|"),
        ("n4", "|4S|"),
        ("n6", "|6S| support"),
        ("mitm_build", "3+3 MITM build (triple table)"),
        ("mitm_q_c", "3+3 MITM control query scan"),
        ("pairq_c", "pair-sum+C pair-scan control query"),
    ]:
        sl = fit_slope([r["B"] for r in rows], [r[key] for r in rows])
        print(f"  {label:38s}: slope_B={sl:.3f}  slope_n~{sl/6:.3f}")

    # FFT time slope vs n (use B=6,8,10 to reduce fixed overhead distortion)
    sub = [r for r in rows if r["B"] >= 6]
    sln = fit_slope([r["n"] for r in sub], [r["t_fft"] for r in sub])
    print(f"  {'dense FFT time (B>=6)':38s}: slope_n~{sln:.3f} (theory ~1+o(1))")
    print("  Theory: dense FFT needs Theta(n)=Theta(B^6); desired Q=O(B) with "
          "P=O(B^2)\n  cannot come from a full Z/n transform.")
    return rows


# ----------------------------------------------------------------------------
# Part B1: spectral support probe (Chebotarev / uncertainty)
# ----------------------------------------------------------------------------
def part_b_spectral():
    print("\n" + "=" * 78)
    print("PART B1: DFT support of indicator of S and C=S+S on prime Z/n")
    print("=" * 78)
    for B, n in [(6, int(nextprime(46656))), (5, int(nextprime(15625)))]:
        rng = random.Random(777 + B)
        S = rng.sample(range(n), B)
        arr = np.zeros(n)
        for s in S:
            arr[s] = 1.0
        F = np.fft.fft(arr)
        thr = 1e-7
        supp_full = int(np.sum(np.abs(F) > thr))
        min_abs = float(np.min(np.abs(F)))
        C = sorted({(S[i] + S[j]) % n for i in range(B) for j in range(i, B)})
        arrC = np.zeros(n)
        for c in C:
            arrC[c] = 1.0
        FC = np.fft.fft(arrC)
        suppC = int(np.sum(np.abs(FC) > thr))
        print(f"B={B} n={n}: |supp f_hat|={supp_full}/{n} (min|F|={min_abs:.4f}); "
              f"|C|={len(C)}, |supp C_hat|={suppC}/{n}")
        # sixth power has same zero set as f_hat
        G6 = np.abs(F) ** 6
        print(f"      |supp (f_hat)^6|={int(np.sum(G6 > thr**6))}/{n}; "
              f"typical |F|^6 median={float(np.median(G6)):.1f} vs B^3={B**3}")
    print("Chebotarev/uncertainty: for prime n and 0<|S|<n, every Fourier")
    print("coefficient of 1_S (and hence of 1_S^{*6}, since f_hat^6 != 0)")
    print("is nonzero; sparse Fourier compression has zero room on Z/n.")


# ----------------------------------------------------------------------------
# Part B2: random-frequency sampling estimate of one convolution coefficient
# ----------------------------------------------------------------------------
def part_b_sampling():
    print("\n" + "=" * 78)
    print("PART B2: estimating c_T=[x^T]f^{*6} from random Fourier samples")
    print("c_T = (1/n) sum_xi f_hat(xi)^6 exp(+2pi i xi T/n); one sample has")
    print("magnitude |f_hat|^6 ~ B^3, while a reachable target has c_T ~ 6! = 720.")
    print("=" * 78)
    rows = []
    for B in [16, 20, 24, 30]:
        n = int(nextprime(B ** 6))
        rng = np.random.default_rng(1234 + B)
        S = rng.choice(n, size=B, replace=False).astype(np.int64)
        t3 = ordered_triple_counts(S.tolist(), n)
        # construct reachable target from 6 distinct S elements
        idx = rng.choice(B, size=6, replace=False)
        T = int(sum(int(S[i]) for i in idx) % n)
        cT = exact_6count_from_triples(t3, T, n)
        # empirical second moment of one Fourier term (2000 random freqs)
        xi0 = rng.integers(1, n, size=2000, dtype=np.int64)
        ang0 = -2j * math.pi * ((xi0[:, None] * S[None, :]) % n) / n
        F0 = np.exp(ang0).sum(axis=1)
        term0 = (F0 ** 6) * np.exp(2j * math.pi * ((xi0 * T) % n) / n)
        rms_term = float(np.sqrt(np.mean(np.abs(term0) ** 2)))
        # empirical RMSE of sample-mean estimator for several r
        r_list = [10, 100, 1000, 3000]
        out = []
        trials = 24
        for r in r_list:
            errs = []
            for _ in range(trials):
                xi = rng.integers(1, n, size=r, dtype=np.int64)
                ang = -2j * math.pi * ((xi[:, None] * S[None, :]) % n) / n
                F = np.exp(ang).sum(axis=1)
                terms = (F ** 6) * np.exp(2j * math.pi * ((xi * T) % n) / n)
                est = terms.mean()
                errs.append(abs(est - cT) ** 2)
            rmse = math.sqrt(sum(errs) / len(errs))
            pred = rms_term / math.sqrt(r)
            out.append((r, rmse, pred))
        r_need = (2.0 * rms_term / cT) ** 2  # SNR ~ 2 (rough 2-sigma)
        rows.append((B, n, cT, rms_term, r_need))
        print(f"B={B:2d} n={n:10d} exact c_T={cT:4d} rms|term|={rms_term:9.1f} "
              f"(B^3={B**3})")
        print("      r: " + "; ".join(
            f"{r}: RMSE={rm:.0f} pred={pr:.0f}" for r, rm, pr in out))
        print(f"      r for SNR~2: {r_need:11.0f}  (r/n = {r_need/n:.5f})")
    print("Even r=3000 leaves RMSE >> signal 720 for B>=20; required samples")
    print("scale as r = Theta(n/720) = Theta(B^6), i.e. linear in group order n.")
    return rows


# ----------------------------------------------------------------------------
# Part B3: modular folding / NTT length q<n is not a homomorphism
# ----------------------------------------------------------------------------
def part_b_folding():
    print("\n" + "=" * 78)
    print("PART B3: folding to Z/q (q<n) via length-q FFT is not a Z/n map")
    print("=" * 78)
    B = 20
    n = int(nextprime(B ** 6))
    rng = random.Random(4242)
    S = rng.sample(range(n), B)
    t3 = ordered_triple_counts(S, n)
    q = 1009
    arr = np.zeros(q)
    for s in S:
        arr[s % q] += 1.0
    Fq = np.fft.fft(arr)
    fold = np.rint(np.fft.ifft(Fq ** 6).real).astype(np.int64)
    # reachable targets: integer sum and group sum residues differ mod q
    mismatch = 0
    trials = 100
    for _ in range(trials):
        six = [rng.choice(S) for _ in range(6)]
        isum = sum(six)
        T = isum % n
        if (isum % q) != (T % q):
            mismatch += 1
    # reachable and unreachable targets for classification test
    reach = []
    while len(reach) < 100:
        T = sum(rng.choice(S) for _ in range(6)) % n
        if exact_6count_from_triples(t3, T, n) > 0:
            reach.append(T)
    unreach = []
    while len(unreach) < 100:
        T = rng.randrange(n)
        if exact_6count_from_triples(t3, T, n) == 0:
            unreach.append(T)
    fvals = [int(fold[T % q]) for T in unreach]
    # second modulus, q*q2 > n
    q2 = 100003
    arr2 = np.zeros(q2)
    for s in S:
        arr2[s % q2] += 1.0
    Fq2 = np.fft.fft(arr2)
    fold2 = np.rint(np.fft.ifft(Fq2 ** 6).real).astype(np.int64)
    fvals2 = [int(fold2[T % q2]) for T in unreach]
    fp1 = sum(1 for T in unreach if fold[T % q] > 0) / len(unreach)
    fn1 = sum(1 for T in reach if fold[T % q] == 0) / len(reach)
    fp2 = sum(1 for T in unreach if fold2[T % q2] > 0) / len(unreach)
    fn2 = sum(1 for T in reach if fold2[T % q2] == 0) / len(reach)
    fpb = sum(1 for T in unreach if fold[T % q] > 0 and fold2[T % q2] > 0) / len(unreach)
    fnb = sum(1 for T in reach if fold[T % q] == 0 or fold2[T % q2] == 0) / len(reach)
    print(f"B={B} n={n} (B^6={B**6}); exact ordered count at unreachable T is 0")
    print(f"q={q}: integer-sum residue != group-sum residue for {mismatch}/{trials} "
          f"random reachable tuples")
    print(f"      q={q}: false-positive rate {fp1:.2f}, false-negative rate {fn1:.2f}; "
          f"mean folded count at unreachable T = {np.mean(fvals):.0f} "
          f"(expect B^6/q={B**6/q:.0f})")
    print(f"      q2={q2} (q*q2={q*q2} > n): false-positive rate {fp2:.2f}, "
          f"false-negative rate {fn2:.2f}; mean unreachable count = "
          f"{np.mean(fvals2):.0f}")
    print(f"      joint rule (both counts>0): false-positive rate {fpb:.2f}, "
          f"false-negative rate {fnb:.2f}")
    print("Z/n prime has no proper quotient; length-q FFT diagonalizes Z/q, not")
    print("Z/n, and separate moduli do not correlate the same 6-tuple.  Exact")
    print("cyclic reconstruction needs total transform length Omega(n) "
          "(or q>6(n-1) to avoid integer wrap).")


# ----------------------------------------------------------------------------
# Part C: additive structure controls, hidden AP, and actual EC logs
# ----------------------------------------------------------------------------
def part_c():
    print("\n" + "=" * 78)
    print("PART C: additive structure: random S vs AP control, and EC logs")
    print("=" * 78)
    # Synthetic B=10 n~B^6: random vs arithmetic progression
    B = 10
    n = int(nextprime(B ** 6))
    rng = random.Random(99)
    Srand = sorted(rng.sample(range(n), B))
    step = n // (B * 8)  # avoid wrap for sums of 6
    Sap = [(i * step) % n for i in range(B)]

    def support6(S):
        sums = set()
        for comb in combinations_with_replacement(S, 6):
            sums.add(sum(comb) % n)
        return sums

    def pair_stats(S):
        pc = Counter()
        for i in range(len(S)):
            for j in range(i, len(S)):
                pc[(S[i] + S[j]) % n] += 1
        tot = len(S) * (len(S) + 1) // 2
        coll = sum(c * (c - 1) // 2 for c in pc.values())
        energy = sum(c * c for c in pc.values())  # ordered-ish pair energy
        return len(pc), coll, energy

    for label, S in [("random", Srand), ("AP", Sap)]:
        s6 = support6(S)
        Np, coll, energy = pair_stats(S)
        print(f"B=10 n={n} {label:7s}: |S+S|={Np:3d} pair-collisions={coll:4d} "
              f"pair-energy={energy:4d} |6S|={len(s6):5d} coverage={len(s6)/n:.5f}")
    print("AP collapses |6S| to O(6B): additive structure destroys coverage even")
    print("though it makes single-target 6SUM trivial (interval check).")

    # Actual EC factor-base logs vs random subsets on prime-order toy curves
    fixtures = [
        ("T101", 101, 59, 6, 107, (78, 4)),
        ("T211", 211, 166, 158, 227, (155, 121)),
        ("T1009", 1009, 1, 14, 1013, (0, 425)),
    ]
    for name, p, a, b, n, G in fixtures:
        order = count_ec_points(p, a, b)
        assert order == n, (name, order, n)
        Bfb = 6
        S = ec_factor_base_logs(p, a, b, n, G, Bfb)
        # pair collisions and energy for EC logs vs random Bfb-subsets
        Np, coll, energy = pair_stats(S)
        rngc = random.Random(555 + n)
        ctrl_coll = []
        ctrl_energy = []
        for _ in range(200):
            Sr = rngc.sample(range(n), Bfb)
            _, c, e = pair_stats(Sr)
            ctrl_coll.append(c)
            ctrl_energy.append(e)
        # empirical percentile (fraction of controls <= EC value)
        pcoll = sum(1 for v in ctrl_coll if v <= coll) / len(ctrl_coll)
        # full DFT support on prime n
        arr = np.zeros(n)
        for s in S:
            arr[s] = 1.0
        F = np.fft.fft(arr)
        supp = int(np.sum(np.abs(F) > 1e-7))
        print(f"{name} p={p} n={n} B={Bfb} logs={S[:6]}: |S+S|={Np} "
              f"coll={coll} (random mean {np.mean(ctrl_coll):.2f}, "
              f"pct={pcoll:.2f}) energy={energy} "
              f"(random mean {np.mean(ctrl_energy):.1f}) DFT_supp={supp}/{n}")
    print("EC factor-base logs show random-subset additive statistics and full")
    print("Fourier support; no extra additive structure from the group law in")
    print("log coordinates (x-coordinate algebra was tested separately in prior")
    print("Semaev/Groebner/wedge toys).")


def main():
    t_start = time.perf_counter()
    part_a()
    part_b_spectral()
    part_b_sampling()
    part_b_folding()
    part_c()
    print("\n" + "=" * 78)
    print(f"Total runtime: {time.perf_counter() - t_start:.2f} s")
    print("Verdict: dense FFT costs Theta(n)=Theta(B^6); sparse Fourier has no")
    print("support room on prime Z/n; frequency sampling and length-q folding")
    print("need Theta(n); output-sensitive sumset only recovers full C (B^2) or")
    print("4S/6S (B^4 / n).  No sub-B^3 single-target 6SUM or O(B) query with")
    print("O(B^2) preprocessing; the cube-root target is not improved.")


if __name__ == "__main__":
    main()
