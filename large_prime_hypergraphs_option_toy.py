#!/usr/bin/env python3
"""
Tiny exact tests for multi-large-prime hypergraph elimination thresholds.

This is a structural toy, NOT an ECDLP attack.  It checks:
  1. Nullity d = N - rank(A) of random L-uniform incidence matrices
     (L uniform hyperedges on P large-prime vertices) as edge density N/P varies.
  2. Empirical minimum edge counts N for d >= B, compared with the random
     occupancy (L=1), Erdos-Renyi graph (L=2), and random-uniform-hypergraph
     (L>=3) thresholds.
  3. Informative smooth rank: for random sparse smooth coefficient rows C,
     rank([A|C]) - rank(A) = min(d, B+1), so hypergraph nullity really does
     turn into smooth relations (no alias/null-only rows).
  4. Asymptotic cost table at beta=1/6 from the derivation in the companion note.
"""

import math
import random
import time

MOD = 1000003  # odd prime: avoids the characteristic-2 odd-cycle artifact


def rank_mod(rows, ncols, mod=MOD):
    """Exact rank over F_mod of a dense matrix given by row support lists."""
    A = [[0] * ncols for _ in rows]
    for i, row in enumerate(rows):
        Ai = A[i]
        for c in row:
            Ai[c] = 1
    n = len(A)
    r = 0
    for c in range(ncols):
        piv = None
        for i in range(r, n):
            if A[i][c]:
                piv = i
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        pr = A[r]
        inv = pow(pr[c], mod - 2, mod)
        for j in range(c + 1, ncols):
            if pr[j]:
                pr[j] = pr[j] * inv % mod
        pr[c] = 1
        for i in range(r + 1, n):
            Ai = A[i]
            f = Ai[c]
            if f:
                Ai[c] = 0
                for j in range(c + 1, ncols):
                    if pr[j]:
                        Ai[j] = (Ai[j] - f * pr[j]) % mod
        r += 1
        if r == n:
            break
    return r


def rank_mixed(A_supports, C_sparse, P, ncols_C, mod=MOD):
    """Exact rank of [A | C] over F_mod; C_sparse rows are lists of (col,val)."""
    N = len(A_supports)
    total = P + ncols_C
    A = [[0] * total for _ in range(N)]
    for i, (asup, cs) in enumerate(zip(A_supports, C_sparse)):
        Ai = A[i]
        for c in asup:
            Ai[c] = 1
        for col, val in cs:
            Ai[P + col] = val % mod
    r = 0
    for c in range(total):
        piv = None
        for i in range(r, N):
            if A[i][c]:
                piv = i
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        pr = A[r]
        inv = pow(pr[c], mod - 2, mod)
        for j in range(c + 1, total):
            if pr[j]:
                pr[j] = pr[j] * inv % mod
        pr[c] = 1
        for i in range(r + 1, N):
            Ai = A[i]
            f = Ai[c]
            if f:
                Ai[c] = 0
                for j in range(c + 1, total):
                    if pr[j]:
                        Ai[j] = (Ai[j] - f * pr[j]) % mod
        r += 1
        if r == N:
            break
    return r


def random_hyperedges(rng, P, L, N):
    return [rng.sample(range(P), L) for _ in range(N)]


def nullity(rng, P, L, N):
    rows = random_hyperedges(rng, P, L, N)
    r = rank_mod(rows, P)
    return N - r


def occupancy_d(P, N):
    return N - P * (1.0 - math.exp(-N / P))


def section_density_sweep():
    print("=" * 78)
    print("[1] RANDOM L-UNIFORM HYPERGRAPH NULLITY d = N - rank(A)")
    print("    P vertices, N = c*P random edges, exact rank over F_1000003")
    print("=" * 78)
    rng = random.Random(20261215)
    t0 = time.time()
    cs = (0.25, 0.5, 0.75, 0.90, 1.00, 1.25, 1.50, 2.00)
    for L in (1, 2, 3, 4, 5):
        print(f"L={L}:")
        for P in (80, 120):
            trials = 8
            parts = []
            for c in cs:
                N = max(L, int(round(c * P)))
                vals = [nullity(rng, P, L, N) for _ in range(trials)]
                parts.append(f"{c:.2f}:{sum(vals)/len(vals):5.1f}")
            print(f"  P={P:3d}  " + "  ".join(parts))
        print()
    print(f"  (sweep runtime {time.time()-t0:.2f}s)")
    print("  Reading: L=1 nullity is occupancy excess, positive at every c>0 and")
    print("  proportional to N^2/P when c<<1.  L=2 stays near zero until the")
    print("  graph giant/cycle threshold c=N/P~1/2, then grows linearly.  L>=3")
    print("  stays zero until c close to 1 (L=3 ~0.94, L=4 ~0.98, L=5 ~0.99),")
    print("  then d ~ N - P.  In every L>=2 case linear nullity requires N=Theta(P).")
    print()


def empirical_threshold(rng, P, L, B, trials=12, maxN=None):
    """Return the median N (over a coarse grid) where P(d>=B) crosses 1/2."""
    if maxN is None:
        maxN = min(P + B + 20, int(1.6 * P) + B + 10)
    lo, hi = B, maxN
    # coarse binary search on the probability threshold (monotone in expectation)
    while lo < hi:
        mid = (lo + hi) // 2
        ok = 0
        for _ in range(trials):
            if nullity(rng, P, L, mid) >= B:
                ok += 1
        if ok * 2 >= trials:
            hi = mid
        else:
            lo = mid + 1
    return lo


def section_thresholds():
    print("=" * 78)
    print("[2] MINIMUM EDGES N FOR d >= B  (P=160, B=8, 12 trials/point)")
    print("=" * 78)
    rng = random.Random(998877)
    P, B = 160, 8
    t0 = time.time()
    print(f"  L=1 analytic occupancy min N: {occupancy_threshold(P, B):.1f}")
    print(f"      (asymptotic sqrt(2BP) = {math.sqrt(2*B*P):.1f})")
    print(f"  L=2 leading random-graph scale P/2 = {P/2:.0f}")
    c3 = root_c_ell(3)
    c4 = root_c_ell(4)
    print(f"  L>=3 leading scales c_L*P: c3={c3:.4f}->{c3*P:.1f}, "
          f"c4={c4:.4f}->{c4*P:.1f}")
    for L in (1, 2, 3, 4):
        Nstar = empirical_threshold(rng, P, L, B, trials=10)
        print(f"  L={L}: empirical median N* ~ {Nstar}  (N*/P={Nstar/P:.3f})")
    print(f"  (threshold runtime {time.time()-t0:.2f}s)")
    print("  Reading: L=1 N* ~ sqrt(2BP) ~ 51; L=2 N* ~ 0.7-0.8P at finite P")
    print("  (approaching P/2 from above at the critical window); L=3,4 N* ~ P+O(B).")
    print("  A pool of P=Theta(n)")
    print("  vertices therefore forces Theta(n) edges for any L>=2.")
    print()


def occupancy_threshold(P, B):
    lo, hi = 0.0, 1.0 + B / P + 1.0
    # solve c - 1 + exp(-c) = B/P by bisection
    target = B / P
    for _ in range(80):
        mid = (lo + hi) / 2
        if mid - 1.0 + math.exp(-mid) < target:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2 * P


def root_c_ell(L):
    # smallest positive root of c = 1 - exp(-L*c), i.e. c-1+exp(-Lc)=0
    lo, hi = 0.01, 1.0
    for _ in range(80):
        mid = (lo + hi) / 2
        if mid - 1.0 + math.exp(-L * mid) < 0:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def section_informative():
    print("=" * 78)
    print("[3] INFORMATIVE SMOOTH RANK: rank([A|C]) - rank(A) vs min(d, B+1)")
    print("    P=60, B=10, random k-sparse smooth rows C plus random u,v")
    print("=" * 78)
    rng = random.Random(424242)
    P, B = 60, 10
    trials = 6
    for L in (1, 2, 3):
        for k in (1, 2, 3):
            exact = 0
            total = 0
            diffs = []
            for _ in range(trials):
                N = int(1.35 * P) + B
                As = random_hyperedges(rng, P, L, N)
                C = []
                dvals = []
                for _row in range(N):
                    # k FB summands (allow repeated FB points -> coefficients)
                    fb = {}
                    for _j in range(k):
                        idx = rng.randrange(B)
                        fb[idx] = fb.get(idx, 0) + 1
                    cs = [(idx, val) for idx, val in fb.items()]
                    cs.append((B, rng.randrange(1, MOD)))       # u coefficient
                    cs.append((B + 1, rng.randrange(1, MOD)))   # v coefficient
                    C.append(cs)
                rA = rank_mod(As, P)
                d = N - rA
                dvals.append(d)
                rAug = rank_mixed(As, C, P, B + 2)
                diff = rAug - rA
                diffs.append(diff)
                total += 1
                if diff == min(d, B + 1):
                    exact += 1
            print(f"  L={L} k_FB={k}: exact {exact}/{total}; "
                  f"d={min(dvals)}..{max(dvals)}, informative rank={diffs}")
    print("  Reading: the nullspace of the LP incidence matrix lifts to")
    print("  min(d,B+1) independent smooth equations; sparse k=1 row data also")
    print("  suffice generically.  Hypergraph nullity is therefore informative,")
    print("  not an alias artifact.")
    print()


def section_cost_table():
    print("=" * 78)
    print("[4] COST EXPONENTS AT beta=1/6 (B=n^(1/6), LA floor 2*beta=1/3)")
    print("    free-decomposition-oracle model, optimized LP pool P=n^lambda")
    print("=" * 78)
    beta = 1.0 / 6.0
    print("  r = total summands (k smooth + L auxiliary); tau = relation trial exponent")
    print("  pure oracle: tau_pure = max(beta, 1+beta-r*beta)")
    print("  multi-LP (optimistic free LP elimination):")
    print("      tau_multi = max(beta, (1-(r-2)*beta)/2)  for r<=6; beta for r>=6")
    print("  delta_max = 1/3 - tau (oracle cost D=n^delta allowed for total n^1/3)")
    print()
    print("   r | tau_pure | delta_pure | tau_multi | delta_multi")
    print("  ---+----------+------------+-----------+------------")
    for r in range(2, 9):
        taup = max(beta, 1.0 + beta - r * beta)
        dp = 1.0 / 3.0 - taup
        taum = max(beta, (1.0 - (r - 2) * beta) / 2.0) if r <= 6 else beta
        dm = 1.0 / 3.0 - taum
        f = lambda x: ("%+.4f" % x) if abs(x) > 1e-12 else " 0.0000"
        print(f"  {r:2d} | {taup:8.4f} | {f(dp):>10s} | {taum:9.4f} | {f(dm):>10s}")
    print()
    print("  Other prime-field exponents at beta=1/6:")
    print(f"    LA on B=n^(1/6) smooth unknowns: 2*beta = {2*beta:.4f} (n^1/3)")
    print(f"    random-sum L=1 recycling (no oracle): (1+beta)/2 = {(1+beta)/2:.4f} (n^7/12)")
    print("    random-sum L>=2 (random hypergraph): 1.0000 (Theta(n) rows)")
    print("    generic MITM baseline (beta optimized): 2/3 = 0.6667")
    print("    generic MITM at fixed beta=1/6, m=3: 1-beta = 5/6 = 0.8333")
    print()
    print("  Extension-field comparison (n=q^d, full F size q, small base q^alpha):")
    print("    d | plain | single LP 2-2/(d+1/2) | double LP 2-2/d | triple rel+small-LA only")
    for d in range(3, 9):
        single = 2.0 - 2.0 / (d + 0.5)
        double = 2.0 - 2.0 / d
        triple = 2.0 - 2.0 / (d - 1.0) if d > 3 else float("nan")
        print(f"    {d} |  2.00 |        {single:.4f}        |     {double:.4f}     |"
              f"       {triple:.4f}")
    print("    Triple-LP needs generic sparse LA on P=q auxiliary vertices (q^2),")
    print("    so it loses to double LP's spanning-forest elimination + B^2 LA.")
    print()


def main():
    t0 = time.time()
    section_density_sweep()
    section_thresholds()
    section_informative()
    section_cost_table()
    print(f"Total runtime: {time.time()-t0:.2f}s")


if __name__ == "__main__":
    main()
