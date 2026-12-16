#!/usr/bin/env python3
"""
Demonstration of the Bernstein-Lange O(n^(1/3)) preprocessing algorithm for
the discrete logarithm problem in a prime-order elliptic-curve group.

Reference:
  Daniel J. Bernstein and Tanja Lange,
  "Computing small discrete logarithms faster",
  INDOCRYPT 2012, LNCS 7668, pp. 317-338.
  Full version: https://cr.yp.to/dlog/cuberoot-20120919.pdf
  IACR ePrint 2012/458: https://eprint.iacr.org/2012/458

The algorithm is generic: it works in any group of prime order n.  Here we
instantiate it on actual elliptic curves E(F_p): y^2 = x^3 - x, where
p = 4*n - 1 is prime.  For p == 3 (mod 4), #E(F_p) = p + 1 = 4*n, so a
random point multiplied by the cofactor 4 lies in the prime-order subgroup
of order n (no point counting needed).

Parameters:
  T ~= n^(1/3)            table entries (distinguished points)
  W ~= sqrt(n / T) ~= n^(1/3)  average walk length; DP probability = 1/W
  N = 2*T                 distinguished points collected, best T kept by weight

Costs (Bernstein-Lange):
  precomputation  ~ O(sqrt(n*T)) = O(n^(2/3))   group operations
  online query    ~ O(sqrt(n/T)) = O(n^(1/3))   group operations
  memory          ~ T entries = O(n^(1/3))      group elements

This script measures group additions during random-walk steps only.  Scalar
multiplications used to randomise the online starting point and to verify a
candidate answer are reported separately and excluded from the walk count,
matching the cost convention in the paper.
"""

from __future__ import annotations

import math
import random
import sys
import time

MASK64 = (1 << 64) - 1
DP_SALT = 0xD1B54A32D192ED03
IDX_SALT = 0x94D049BB133111EB


def mix64(z: int) -> int:
    """SplitMix64 finaliser: a fast deterministic 64-bit mixing function."""
    z = (z + 0x9E3779B97F4A7C15) & MASK64
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & MASK64
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & MASK64
    return (z ^ (z >> 31)) & MASK64


# ---------------------------------------------------------------------------
# Primality testing and toy curve generation
# ---------------------------------------------------------------------------

def is_prime(n: int) -> bool:
    """Deterministic Miller-Rabin for n < 2^64."""
    if n < 2:
        return False
    small_primes = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
    for p in small_primes:
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    # Witness set valid for all n < 2^64.
    for a in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
        if a % n == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def next_prime(n: int) -> int:
    if n <= 2:
        return 2
    if n % 2 == 0:
        n += 1
    while not is_prime(n):
        n += 2
    return n


def find_curve_with_order(bits: int, seed: int):
    """
    Find primes n (bits long, n ~ 2^bits) and p = 4*n - 1 with p prime.

    E: y^2 = x^3 - x over F_p has p == 3 (mod 4), hence #E(F_p) = p + 1 = 4*n.
    The subgroup of order n is prime-order (n is prime).
    """
    rng = random.Random(seed)
    lo = 1 << (bits - 1)
    hi = 1 << bits
    while True:
        cand = rng.randrange(lo, hi) | 1
        ell = next_prime(cand)
        if ell >= hi:
            continue
        p = 4 * ell - 1
        if is_prime(p):
            return ell, p
        if rng.random() < 0.02:
            # keep going deterministically; this branch only avoids pathological
            # long runs near a gap between primes
            pass


class EllipticCurve:
    """E(F_p): y^2 = x^3 - x (a = -1, b = 0), with p == 3 (mod 4)."""

    __slots__ = ("p", "ell", "cofactor", "G", "adds", "muls")

    def __init__(self, ell: int, p: int):
        assert p == 4 * ell - 1 and is_prime(p) and is_prime(ell)
        self.p = p
        self.ell = ell
        self.cofactor = 4
        self.adds = 0          # group additions performed (not counted here)
        self.G = self._find_generator()

    # Points are affine tuples (x, y); None is the identity (point at infinity).
    def add(self, P, Q):
        """Affine point addition on y^2 = x^3 - x over F_p."""
        if P is None:
            return Q
        if Q is None:
            return P
        p = self.p
        x1, y1 = P
        x2, y2 = Q
        if x1 == x2:
            if (y1 + y2) % p == 0:
                return None
            # point doubling: slope = (3*x1^2 - 1) / (2*y1)
            lam = ((3 * x1 * x1 - 1) * pow((2 * y1) % p, -1, p)) % p
        else:
            lam = ((y2 - y1) * pow((x2 - x1) % p, -1, p)) % p
        x3 = (lam * lam - x1 - x2) % p
        y3 = (lam * (x1 - x3) - y1) % p
        return (x3, y3)

    def scalar_mul(self, k: int, P):
        """Double-and-add scalar multiplication (not counted in walk costs)."""
        k %= self.ell
        R = None
        A = P
        while k:
            if k & 1:
                R = self.add(R, A)
            A = self.add(A, A)
            k >>= 1
        return R

    def _sqrt_mod_p(self, a: int):
        """Square root for p == 3 (mod 4), or None if a is a non-residue."""
        p = self.p
        a %= p
        if a == 0:
            return 0
        if pow(a, (p - 1) // 2, p) != 1:
            return None
        y = pow(a, (p + 1) // 4, p)
        assert (y * y) % p == a
        return y

    def _find_generator(self):
        p, ell = self.p, self.ell
        x = 1
        while True:
            rhs = (x * x * x - x) % p
            if rhs != 0:
                y = self._sqrt_mod_p(rhs)
                if y is not None:
                    P = (x, y % p)
                    # multiply by cofactor 4 to land in the order-ell subgroup
                    G = self.scalar_mul(4, P)
                    if G is not None:
                        # n is prime, so any non-identity point in the
                        # subgroup has exact order n
                        assert self.scalar_mul(ell, G) is None
                        return G
            x += 1


# ---------------------------------------------------------------------------
# The O(n^(1/3)) algorithm
# ---------------------------------------------------------------------------

def dist_bits(ell: int) -> int:
    return ell.bit_length()


def ceil_cuberoot(n: int) -> int:
    x = int(round(n ** (1.0 / 3.0)))
    while x ** 3 < n:
        x += 1
    while x > 1 and (x - 1) ** 3 >= n:
        x -= 1
    return x


class CubeRootDLog:
    """
    Bernstein-Lange small-table algorithm instantiated for an elliptic-curve
    group of prime order ell.

    Base-g r-adding walk:
        u_{i+1} = u_i + s_{h(u_i)}
    where s_0,...,s_{r-1} are fixed precomputed group elements g^{e_j} and
    h is a hash of the point.  The walk is independent of the target h.
    Each step adds e_j to the tracked exponent.
    """

    def __init__(self, curve: EllipticCurve, T: int | None = None,
                 W: int | None = None, r: int = 32, pool_factor: int = 2,
                 seed: int = 12345, verbose: bool = False,
                 max_walk_factor: int = 8):
        self.curve = curve
        self.ell = curve.ell
        self.G = curve.G
        self.r = r
        self.pool_factor = pool_factor
        self.max_walk_factor = max_walk_factor
        self.verbose = verbose

        if T is None:
            T = max(2, ceil_cuberoot(self.ell))
        if W is None:
            W = max(2, int(round(math.sqrt(self.ell / T))))
        self.T = T
        self.W = W
        self.N = pool_factor * T
        self.alpha = W / math.sqrt(self.ell / T)

        rng = random.Random(seed)
        self.rng = rng

        # Precompute the r-adding walk steps: s_j = e_j * G, j = 0..r-1.
        self.step_exps = [rng.randrange(1, self.ell) for _ in range(r)]
        self.step_pts = [curve.scalar_mul(e, self.G) for e in self.step_exps]

        # Statistics
        self.precompute_steps = 0
        self.precompute_walks = 0
        self.online_steps = 0
        self.online_walks = 0
        self.online_attempts = 0
        self.online_rand_muls = 0

        # The table: distinguished point -> discrete log base G
        self.table = {}
        self.table_weight = {}

    # -- hashing helpers ----------------------------------------------------

    def _point_key(self, P):
        # Walk points are never the identity in practice; handle defensively.
        return (0,) if P is None else P

    def index(self, P) -> int:
        x = 0 if P is None else P[0]
        return mix64(x ^ IDX_SALT) % self.r

    def is_distinguished(self, P) -> bool:
        x = 0 if P is None else P[0]
        return mix64(x ^ DP_SALT) % self.W == 0

    # -- random walk --------------------------------------------------------

    def walk(self, start_point):
        """
        Walk from start_point until a distinguished point is reached or the
        step limit is hit.  Returns (end_point, exponent_offset, steps,
        hit_distinguished).
        Here end_point = start_point + exponent_offset * G.
        """
        curve = self.curve
        step_pts = self.step_pts
        step_exps = self.step_exps
        ell = self.ell
        index = self.index
        is_dp = self.is_distinguished
        add = curve.add

        P = start_point
        e = 0
        limit = self.max_walk_factor * self.W
        steps = 0
        while steps < limit and not is_dp(P):
            j = index(P)
            P = add(P, step_pts[j])
            e += step_exps[j]
            if e >= ell:
                e %= ell
            steps += 1
        return P, e, steps, (steps < limit or is_dp(P))

    # -- table construction -------------------------------------------------

    def build_table(self):
        """
        Collect N distinguished points from random walks starting at y*G,
        keeping the T with the largest weights (Bernstein-Lange Section 3).
        """
        curve = self.curve
        ell = self.ell
        rng = self.rng
        N, T, W = self.N, self.T, self.W
        pool = {}
        total_steps = 0
        walks = 0
        add_cost_per_weight = 4 * W

        while len(pool) < N:
            y = rng.randrange(1, ell)
            start = curve.G if y == 1 else curve.scalar_mul(y, curve.G)
            P, e, steps, ok = self.walk(start)
            walks += 1
            total_steps += steps
            if ok and P is not None and self.is_distinguished(P):
                key = P
                log_y = (e + y) % ell
                if key in pool:
                    pool[key][1] += add_cost_per_weight + steps
                else:
                    pool[key] = [log_y, add_cost_per_weight + steps]
            if walks > 200 * N + 10000:
                raise RuntimeError("table generation failed to make progress")

        # Keep the T most useful DPs (highest weight = most estimated ancestors)
        items = sorted(pool.items(), key=lambda kv: kv[1][1], reverse=True)
        self.table = {p: v[0] for p, v in items[:T]}
        self.table_weight = {p: v[1] for p, v in items[:T]}
        self.precompute_steps = total_steps
        self.precompute_walks = walks
        if self.verbose:
            print(f"  table: T={T} W={W} pool={len(pool)} walks={walks} "
                  f"steps={total_steps} "
                  f"steps/(n*T)^0.5={total_steps / math.sqrt(ell * T):.3f}")
        return self

    # -- online discrete logarithm -----------------------------------------

    def solve(self, h_point, x_true=None, max_attempts: int = 200):
        """
        Find x such that h_point = x * G, using the precomputed table.

        Returns (x, total_walk_steps, attempts, n_rand_muls) or None.
        """
        curve = self.curve
        ell = self.ell
        rng = self.rng
        table = self.table
        G = curve.G
        steps_total = 0
        attempts = 0
        for _ in range(max_attempts):
            y = rng.randrange(1, ell)
            start = curve.add(h_point, curve.scalar_mul(y, G))
            # count randomization scalar multiplication (reported separately)
            rand_muls = 1
            P, e, steps, ok = self.walk(start)
            steps_total += steps
            attempts += 1
            self.online_walks += 1
            self.online_attempts += 1
            if ok and P in table:
                cand = (table[P] - e - y) % ell
                # verification scalar multiplication (not counted as walk step)
                if curve.scalar_mul(cand, G) == h_point:
                    self.online_steps += steps_total
                    self.online_rand_muls += rand_muls
                    return cand, steps_total, attempts, rand_muls
        return None


# ---------------------------------------------------------------------------
# Scaling experiment
# ---------------------------------------------------------------------------

def least_squares_slope(xs, ys):
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    den = sum((x - mx) ** 2 for x in xs)
    return num / den


def run_experiment(bits_list, queries_per_size=32, r=32, pool_factor=2,
                   verbose=True):
    rows = []
    for bits in bits_list:
        t0 = time.time()
        ell, p = find_curve_with_order(bits, seed=1000 + bits)
        curve = EllipticCurve(ell, p)
        algo = CubeRootDLog(curve, r=r, pool_factor=pool_factor,
                            seed=2000 + bits, verbose=verbose)
        algo.build_table()
        t_pre = time.time() - t0

        qrng = random.Random(3000 + bits)
        online_costs = []
        attempts_list = []
        t1 = time.time()
        for _ in range(queries_per_size):
            x = qrng.randrange(1, ell)
            h = curve.scalar_mul(x, curve.G)
            res = algo.solve(h, x)
            if res is None:
                raise RuntimeError(f"failed to solve DLP at bits={bits}")
            cand, steps, attempts, _ = res
            assert cand == x
            online_costs.append(steps)
            attempts_list.append(attempts)
        t_on = time.time() - t1

        avg_online = sum(online_costs) / len(online_costs)
        avg_attempts = sum(attempts_list) / len(attempts_list)
        cube = ell ** (1.0 / 3.0)
        row = {
            "bits": bits,
            "ell": ell,
            "p": p,
            "T": algo.T,
            "W": algo.W,
            "N": algo.N,
            "alpha": algo.alpha,
            "pre_steps": algo.precompute_steps,
            "pre_norm": algo.precompute_steps / (cube * cube),   # / n^(2/3)
            "online_steps": avg_online,
            "online_norm": avg_online / cube,                   # / n^(1/3)
            "attempts": avg_attempts,
            "online_walks_per_solve": avg_attempts,
            "q": len(online_costs),
            "t_pre": t_pre,
            "t_on": t_on,
        }
        rows.append(row)
        if verbose:
            print(f"bits={bits:2d} n={ell} T={algo.T} W={algo.W} "
                  f"pre={algo.precompute_steps} "
                  f"[{row['pre_norm']:.2f} n^(2/3)] "
                  f"online={avg_online:.1f} "
                  f"[{row['online_norm']:.2f} n^(1/3)] "
                  f"attempts={avg_attempts:.2f} "
                  f"time={t_pre + t_on:.2f}s")
    return rows


def print_report(rows):
    print()
    print("Scaling summary")
    print("=" * 100)
    header = (f"{'bits':>4} {'log2 n':>8} {'T':>5} {'W':>5} "
              f"{'pre steps':>12} {'pre/n^(2/3)':>12} "
              f"{'online steps':>13} {'online/n^(1/3)':>15} {'attempts':>9}")
    print(header)
    print("-" * len(header))
    for r in rows:
        print(f"{r['bits']:>4} {math.log2(r['ell']):>8.2f} {r['T']:>5} {r['W']:>5} "
              f"{r['pre_steps']:>12} {r['pre_norm']:>12.3f} "
              f"{r['online_steps']:>13.1f} {r['online_norm']:>15.3f} "
              f"{r['attempts']:>9.2f}")
    print()

    logn = [math.log(r["ell"]) for r in rows]
    slope_online = least_squares_slope(logn, [math.log(r["online_steps"]) for r in rows])
    slope_pre = least_squares_slope(logn, [math.log(r["pre_steps"]) for r in rows])
    print(f"Log-log slope, online steps vs n : {slope_online:.4f}  "
          f"(theory: 1/3 = 0.3333)")
    print(f"Log-log slope, precompute vs n   : {slope_pre:.4f}  "
          f"(theory: 2/3 = 0.6667)")
    print()


def main():
    bits = [15, 19, 23, 27, 31] if len(sys.argv) < 2 else [int(a) for a in sys.argv[1:]]
    queries = 64
    if len(sys.argv) < 2:
        print("Bernstein-Lange O(n^(1/3)) preprocessing DLP demo on toy "
              "prime-order elliptic curves")
        print("Curve: y^2 = x^3 - x over F_p, p = 4n - 1 prime, #E = 4n, "
              "subgroup order n prime")
        print()
    rows = run_experiment(bits, queries_per_size=queries)
    print_report(rows)


if __name__ == "__main__":
    main()
