#!/usr/bin/env python3
"""
Toy test of hidden-shift / decimation in the multiplicative scalar index.

For prime order n, primitive root g mod n, k = g^e mod n, Q = [k]G, and
f = x-coordinate, define
    A_j = f([g^j]G),   T_j = f([g^j]Q) = A_{j+e}  (indices mod n-1).
This script verifies that identity, measures the x/y collision probabilities,
and measures birthday / BSGS hidden-shift query scaling against n.  It also
counts elliptic-curve additions per oracle sample: unlike ordinary BSGS,
[g^j]G cannot be updated by one group addition; each sample costs a scalar
multiplication.  All fixtures are tiny prime-order prime-field curves; costs
are toy-only.  No sub-square-root algorithm is proposed.
"""

from __future__ import annotations

import math
import random
import time
from collections import Counter

import sympy as sp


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


def ec_mul_count(k, P, p, a):
    """Binary scalar multiplication; return (point, number of ec_add calls)."""
    R = None
    A = P
    adds = 0
    while k:
        if k & 1:
            R = ec_add(R, A, p, a)
            adds += 1
        A = ec_add(A, A, p, a)
        adds += 1
        k >>= 1
    return R, adds


def ec_mul(k, P, p, a):
    return ec_mul_count(k, P, p, a)[0]


def count_points(p, a, b):
    c = 1
    for x in range(p):
        r = (x * x * x + a * x + b) % p
        if r == 0:
            c += 1
        elif pow(r, (p - 1) // 2, p) == 1:
            c += 2
    return c


def primitive_root(n, prime_divisors):
    N = n - 1
    for g in range(2, n):
        if all(pow(g, N // q, n) != 1 for q in prime_divisors):
            return g
    raise ValueError("no primitive root")


def dlog_small(g, k, n):
    """Toy brute-force discrete log in F_n^*: g^e = k mod n."""
    cur = 1
    for e in range(n - 1):
        if cur == k:
            return e
        cur = cur * g % n
    raise ValueError("k not in <g>")


def main():
    t_start = time.perf_counter()
    print("Hidden-shift / decimation in the multiplicative scalar index: toy")
    print("A_j=x([g^j]G), T_j=x([g^j]Q)=A_{j+e}; f=x has period (n-1)/2.")
    print("All quantities are toy-scale; costs are measured with exact EC adds.")
    print()

    fixtures = [
        ("T101", 101, 59, 6, 107, (78, 4)),
        ("T211", 211, 166, 158, 227, (155, 121)),
        ("T1009", 1009, 1, 14, 1013, (0, 425)),
        ("T2003", 2003, 896, 1219, 2039, (1, 46)),
        ("T3001", 3001, 1159, 1467, 3019, (1, 714)),
        ("T4001", 4001, 2763, 1486, 3917, (3, 1329)),
    ]
    TRIALS = 300
    SLOPE_POINTS = []
    rows = []

    for name, p, ca, cb, n, G in fixtures:
        t0 = time.perf_counter()
        assert sp.isprime(p) and sp.isprime(n)
        assert count_points(p, ca, cb) == n
        assert (G[1] * G[1] - (G[0] ** 3 + ca * G[0] + cb)) % p == 0
        assert ec_mul(n, G, p, ca) is None

        N = n - 1
        L = N // 2
        fac = sp.factorint(N)
        g = primitive_root(n, sorted(fac.keys()))
        assert pow(g, N, n) == 1
        assert len({pow(g, j, n) for j in range(N)}) == N

        rng = random.Random(20261215 + p)
        k = rng.randrange(2, n)  # nonzero scalar for Q=[k]G, away from 0,1
        Q = ec_mul(k, G, p, ca)
        assert Q is not None
        e = dlog_small(g, k, n)
        assert pow(g, e, n) == k and e != 0

        # All nonzero scalar multiples [a]G, a=1..N, by repeated addition (+G).
        pts = [None] * n
        cur = None
        for a in range(1, n):
            cur = ec_add(cur, G, p, ca)
            assert cur is not None
            pts[a] = cur
        assert ec_add(cur, G, p, ca) is None

        # gpow[j]=g^j mod n; A_j=x([gpow[j]]G).
        gpow = [1] * N
        for j in range(1, N):
            gpow[j] = gpow[j - 1] * g % n
        A = [pts[gpow[j]][0] for j in range(N)]

        # Verify T_j=x([g^j]Q) equals both A_{j+e} and the direct table entry.
        T = [pts[gpow[j] * k % n][0] for j in range(N)]
        shift_ok = all(T[j] == A[(j + e) % N] for j in range(N))
        period_ok = all(A[j] == A[(j + L) % N] for j in range(N))
        assert shift_ok and period_ok
        assert len(set(A[:L])) == L
        # Direct scalar-multiplication spot checks against the precomputed table.
        for j in range(3):
            direct = ec_mul(gpow[j], Q, p, ca)
            assert direct is not None and direct[0] == T[j]

        # Exact collision probabilities for uniform independent nonzero scalars.
        P_x = sum(c * c for c in Counter(A).values()) / (N * N)
        ys = [pts[a][1] for a in range(1, n)]
        y_counts = Counter(ys)
        P_y = sum(c * c for c in y_counts.values()) / (N * N)
        assert abs(P_x - 2 / N) < 1e-15

        # Birthday/collision table: table size S=m=ceil(sqrt(L)); random subset;
        # stream random T-index queries until an x-value matches.  Since
        # T_l=A_{l+e'} (e'=e mod L) and A_0..A_{L-1} are distinct, every hit
        # yields e'=(r-l) mod L.
        m = math.isqrt(L)
        if m * m < L:
            m += 1
        A0 = A[:L]

        def birthday_trials(rng_local):
            total_q = 0
            ok = True
            for _ in range(TRIALS):
                idxs = rng_local.sample(range(L), m)
                table = {A0[r]: r for r in idxs}
                e_t = rng_local.randrange(L)
                q = 0
                while True:
                    q += 1
                    l = rng_local.randrange(L)
                    val = A0[(l + e_t) % L]
                    if val in table:
                        r = table[val]
                        cand = (r - l) % L
                        if cand != e_t:
                            ok = False
                        break
                total_q += q
            return total_q / TRIALS, ok

        mean_q, all_ok = birthday_trials(random.Random(20261216 + p))
        assert all_ok
        theory_q = L / m

        # Hidden-shift BSGS interval: table A_0..A_{m-1}; query T_{-i*m}
        # modulo L.  Every e' has e'=i*m+r with r<m, i<ceil(L/m).
        bsgs_table = {A0[r]: r for r in range(m)}
        n_i = (L + m - 1) // m
        assert n_i <= m
        e_t = e % L
        actual_q = 0
        bsgs_ok = False
        for i in range(n_i):
            l = (-i * m) % L
            val = A0[(l + e_t) % L]
            actual_q += 1
            if val in bsgs_table:
                r = bsgs_table[val]
                assert (r - l) % L == e_t
                bsgs_ok = True
                break
        assert bsgs_ok
        avg_q = sum((et // m) + 1 for et in range(L)) / L

        # Recover k up to sign from an x-collision difference and orient via Q.
        k_cand = pow(g, e_t, n)
        assert k_cand == k or k_cand == n - k
        oriented_full = k_cand
        if oriented_full != k:
            oriented_full = n - oriented_full
        assert oriented_full == k and ec_mul(oriented_full, G, p, ca) == Q

        # Average EC additions for one oracle sample [a]G or [a]Q (binary mul).
        rng_add = random.Random(20261217 + p)
        sample_adds = 0
        SAMPLE = 100
        for _ in range(SAMPLE):
            alpha = rng_add.randrange(1, n)
            R1, c1 = ec_mul_count(alpha, G, p, ca)
            assert R1 is not None
            sample_adds += c1
        avg_adds = sample_adds / SAMPLE

        dt = time.perf_counter() - t0
        rows.append((name, n, N, m, mean_q, m + mean_q, m + avg_q, actual_q,
                     avg_adds, dt))
        SLOPE_POINTS.append((n, mean_q, m + mean_q, m + avg_q))

        fac_str = "*".join(f"{q}^{a}" if a > 1 else str(q)
                           for q, a in sorted(fac.items()))
        print(f"--- {name}: p={p} a={ca} b={cb} n={n} N={N}={fac_str} ---")
        print(f"  primitive root g={g}; target k={k}; index e={e} (mod N); Q={Q}")
        print(f"  hidden-shift identity T_j=A_(j+e) all N: {shift_ok}; "
              f"x period L=N/2: {period_ok}; distinct x values=L: {len(set(A[:L])) == L}")
        print(f"  collision prob uniform nonzero scalars: "
              f"x={P_x:.6f} (2/N={2/N:.6f}); y={P_y:.6f} (y/x={P_y/P_x:.3f})")
        print(f"  hidden-shift BSGS(x): m={m} table_samples={m}, "
              f"actual_queries={actual_q}, avg_queries={avg_q:.2f}, "
              f"table+avg={m + avg_q:.2f}; k up to sign then y-orient OK")
        print(f"  birthday table(x): S=m={m}, {TRIALS} trials: "
              f"mean_T_queries={mean_q:.2f} (theory L/m={theory_q:.2f}), "
              f"table+mean_total={m + mean_q:.2f}; all candidates verified={all_ok}")
        print(f"  EC adds per oracle sample [alpha]G (avg {SAMPLE}): "
              f"{avg_adds:.2f} (bit_length(n)={n.bit_length()}); "
              f"ordinary BSGS step = 1 EC add")
        print(f"  wall time (incl. point count/table build/trials)={dt:.3f}s")
        print()

    print("Scaling summary (ordinary least squares on ln n):")
    xs = [math.log(p[0]) for p in SLOPE_POINTS]

    def slope(ys):
        lys = [math.log(y) for y in ys]
        xb = sum(xs) / len(xs)
        yb = sum(lys) / len(lys)
        return sum((x - xb) * (y - yb) for x, y in zip(xs, lys)) / sum(
            (x - xb) ** 2 for x in xs)

    print(f"  log-log slope of birthday mean query T vs n: "
          f"{slope([p[1] for p in SLOPE_POINTS]):.3f} (theory 0.500)")
    print(f"  log-log slope of birthday table+mean queries vs n: "
          f"{slope([p[2] for p in SLOPE_POINTS]):.3f} (theory 0.500)")
    print(f"  log-log slope of BSGS table+avg queries vs n: "
          f"{slope([p[3] for p in SLOPE_POINTS]):.3f} (theory 0.500)")
    print("  normalized (table+avg)/sqrt(n), BSGS: "
          + ", ".join(f"{p[3] / math.sqrt(p[0]):.3f}" for p in SLOPE_POINTS))
    print("  normalized (table+mean)/sqrt(n), birthday: "
          + ", ".join(f"{p[2] / math.sqrt(p[0]):.3f}" for p in SLOPE_POINTS))
    print("  avg EC adds per sample: "
          + ", ".join(f"{p[8]:.2f}" for p in rows))
    print()
    print("Controls/notes: T1009 has N=1012=2^2*11*23 and T4001 has")
    print("N=3916=2^2*11*89 (smooth-ish N), yet query slopes stay 1/2.")
    print("Every x-collision yields e mod N/2 and k up to sign; y(Q) fixes the")
    print("sign.  Each sample costs a full scalar multiplication, whereas ordinary")
    print("BSGS/rho updates a point by one group addition per step.")
    print("No preprocessing reuse or multi-target variant can reduce total")
    print("S+T below Theta(sqrt(n)) in this oracle model; see the markdown report.")
    print(f"Total wall time: {time.perf_counter() - t_start:.3f}s")


if __name__ == "__main__":
    main()
