#!/usr/bin/env python3
"""
Recycling hypergraph toy: large-prime recycling, adaptive factor bases, and
random-encoding controls for prime-order toy curves (directions 3 + 7).

Model
-----
A relation is
    R = u*G + v*Q = P_1 + ... + P_k + L_1 + ... + L_L,
where P_i are in a factor base F of size B and L_j are "large primes" outside
F (nonidentity group elements).  N generated relations form an N x M incidence
matrix A over the large primes (M = number of distinct large primes).  The
space of combinations that cancel every large prime is ker(A); its dimension
    d = N - rank(A)
is the number of independent pure-F relations recycled from the N rows.

Analytical random model (see section [1] of the output):
  L=1 is exact occupancy (each row is a unit vector -> d = N - #distinct L).
  L>=2 is a random L-uniform hypergraph; dependencies over F_n are governed
  by structured sub-hypergraphs / a dense 2-core, not by single shared primes.
  Full k-sum table (size ~ B^k) + L=1 recycling balances at B = n^(1/(2k-1))
  with total cost n^(k/(2k-1)) -> n^(1/2+o(1)): recycling is exponent-neutral.
  Random target sampling without a table (always-rational L=1 last point)
  stalls at n^(2/3) (independent of k); a free k-sum oracle would give
  n^(2/(k+1)), but that oracle is the missing ingredient.

Toy experiments (prime-order curve fixtures T101..T20 and controls):
  [2] full k-sum table collisions + DLP recovery, collision anatomy for
      random vs structured factor bases (AP in exponent), and a generic
      control in Z/n with a random 2-to-1 coordinate encoding / negation key.
  [3] large-prime multiplicity histogram from (k-1)-sums vs uniform occupancy.
  [4] L=1 vs L=2,L=3 incidence nullity vs random-hypergraph Monte Carlo.
  [5] adaptive promotion / neighbor growth around repeated large primes.
"""

from __future__ import annotations

import itertools
import math
import random
import time
from collections import Counter, defaultdict


FIXTURES = [
    ("T101", 101, 59, 6, 107, (78, 4), (28, 28)),
    ("T211", 211, 166, 158, 227, (155, 121), (79, 79)),
    ("T1009", 1009, 1, 14, 1013, (0, 425), (779, 357)),
    ("T16", 65353, 1, 16, 65003, (1, 15165), None),
    ("T20", 550813, 310059, 228047, 550657, (470175, 462863), None),
]

EXTRA_CAP = 48
HYPER_MOD = 1000003


# ---------------------------------------------------------------------------
# Curve arithmetic and fixed-base tables
# ---------------------------------------------------------------------------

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


def ec_mul(k, P, p, a):
    R = None
    A = P
    while k:
        if k & 1:
            R = ec_add(R, A, p, a)
        A = ec_add(A, A, p, a)
        k >>= 1
    return R


def bsgs_alpha(G, Q, n, p, a):
    m = math.isqrt(n) + 1
    tab = {}
    cur = None
    for j in range(m):
        tab.setdefault(cur, j)
        cur = ec_add(cur, G, p, a)
    factor = ec_mul((n - (m % n)) % n, G, p, a)
    cur = Q
    for i in range(m + 1):
        if cur in tab:
            return (i * m + tab[cur]) % n
        cur = ec_add(cur, factor, p, a)
    raise RuntimeError("bsgs failed")


class FixedBase:
    """Byte-window fixed-base scalar multiplication (generic group ops)."""

    def __init__(self, P, p, a, n):
        self.p = p
        self.a = a
        self.n = n
        self.tables = []
        nbytes = max(1, (n.bit_length() + 7) // 8)
        cur = P
        for _ in range(nbytes):
            tab = [None] * 256
            for d in range(1, 256):
                tab[d] = ec_add(tab[d - 1], cur, p, a)
            self.tables.append(tab)
            for _ in range(8):
                cur = ec_add(cur, cur, p, a)

    def mul(self, k):
        k %= self.n
        R = None
        j = 0
        while k:
            d = k & 255
            if d:
                R = ec_add(R, self.tables[j][d], self.p, self.a)
            k >>= 8
            j += 1
        return R


class CurveWorld:
    kind = "curve"

    def __init__(self, name, p, a, b, n, G, Q, alpha):
        self.name = name
        self.p = p
        self.a = a
        self.b = b
        self.n = n
        self.G = G
        self.Q = Q
        self.alpha = alpha
        self._fbG = FixedBase(G, p, a, n)
        self._fbQ = FixedBase(Q, p, a, n)

    def is_zero(self, P):
        return P is None

    def add(self, P, Q):
        return ec_add(P, Q, self.p, self.a)

    def neg(self, P):
        return None if P is None else (P[0], (-P[1]) % self.p)

    def sub(self, P, Q):
        return ec_add(P, self.neg(Q), self.p, self.a)

    def mul(self, k):
        return ec_mul(k % self.n, self.G, self.p, self.a)

    def target(self, u, v):
        return ec_add(self._fbG.mul(u), self._fbQ.mul(v), self.p, self.a)

    def key_coord_x(self, P):
        return None if P is None else P[0]

    def coord_name(self):
        return "x-coordinate (P ~ -P)"


class CyclicWorld:
    """Additive group Z/n with a random 2-to-1 coordinate encoding."""

    kind = "generic"

    def __init__(self, n, alpha, rng_enc):
        self.n = n
        self.G = 1 % n
        self.Q = alpha % n
        self.alpha = alpha % n
        # Random 2-to-1 encoding of nonzero residues (0 maps to special label 0).
        elements = list(range(1, n))
        rng_enc.shuffle(elements)
        enc = [0] * n
        for idx, e in enumerate(elements):
            enc[e] = idx // 2 + 1
        self.enc = enc
        self._neg_key = [0] * n
        for e in range(1, n):
            self._neg_key[e] = min(e, n - e)

    def is_zero(self, e):
        return e == 0

    def add(self, P, Q):
        return (P + Q) % self.n

    def neg(self, P):
        return (-P) % self.n

    def sub(self, P, Q):
        return (P - Q) % self.n

    def mul(self, k):
        return k % self.n

    def target(self, u, v):
        return (u + v * self.alpha) % self.n

    def key_coord_random(self, e):
        return self.enc[e]

    def key_coord_neg(self, e):
        return self._neg_key[e]

    def coord_name(self):
        return "random 2-to-1 / negation key"


# ---------------------------------------------------------------------------
# Linear algebra over Z/n (n prime in all fixtures)
# ---------------------------------------------------------------------------

class ModBasis:
    """Incremental row-echelon basis for coefficient rows + RHS (mod prime)."""

    __slots__ = ("ncols", "mod", "rows", "rank")

    def __init__(self, ncols, mod):
        self.ncols = ncols
        self.mod = mod
        self.rows = {}
        self.rank = 0

    def add_coeff(self, coeff, rhs=0):
        mod = self.mod
        ncols = self.ncols
        row = [c % mod for c in coeff] + [rhs % mod]
        rows = self.rows
        for p in range(ncols):
            v = row[p]
            if v:
                br = rows.get(p)
                if br is None:
                    inv = pow(v, -1, mod)
                    rows[p] = [(x * inv) % mod for x in row]
                    self.rank += 1
                    return True
                for c in range(p, ncols + 1):
                    row[c] = (row[c] - v * br[c]) % mod
        return False


def gauss_solve(rows, ncols, mod):
    """Solve augmented dense system (rows length ncols+1) mod prime."""
    M = [[v % mod for v in r] for r in rows]
    nr = len(M)
    rank = 0
    pivots = []
    for col in range(ncols):
        pr = None
        for r in range(rank, nr):
            if M[r][col]:
                pr = r
                break
        if pr is None:
            continue
        M[rank], M[pr] = M[pr], M[rank]
        inv = pow(M[rank][col], -1, mod)
        M[rank] = [(v * inv) % mod for v in M[rank]]
        prow = M[rank]
        for r in range(nr):
            if r != rank and M[r][col]:
                f = M[r][col]
                M[r] = [(a - f * b) % mod for a, b in zip(M[r], prow)]
        pivots.append(col)
        rank += 1
        if rank == nr:
            break
    for r in range(rank, nr):
        if all(M[r][c] == 0 for c in range(ncols)) and M[r][ncols] % mod != 0:
            return None, rank
    if rank < ncols:
        return None, rank
    sol = [0] * ncols
    for r, col in enumerate(pivots):
        sol[col] = M[r][ncols]
    return sol, rank


def rank_dense(rows, ncols, mod):
    """Rank of a dense/sparse 0-1 matrix represented as list of row lists."""
    M = [r[:] for r in rows]
    nr = len(M)
    rank = 0
    for col in range(ncols):
        piv = None
        for r in range(rank, nr):
            if M[r][col] % mod:
                piv = r
                break
        if piv is None:
            continue
        M[rank], M[piv] = M[piv], M[rank]
        prow = M[rank]
        inv = pow(prow[col], -1, mod)
        prow = [(v * inv) % mod for v in prow]
        M[rank] = prow
        for r in range(rank + 1, nr):
            f = M[r][col] % mod
            if f:
                rr = M[r]
                M[r] = [(a - f * b) % mod for a, b in zip(rr, prow)]
        rank += 1
        if rank == nr:
            break
    return rank


def wit_counts(wit, B):
    c = [0] * B
    for idx in wit:
        c[idx] += 1
    return c


# ---------------------------------------------------------------------------
# Factor bases and helpers
# ---------------------------------------------------------------------------

def baseline_B(n, k):
    return max(2, int(math.ceil(n ** (1.0 / (2 * k - 1)))))


def make_factor_base(world, B, kind, rng):
    n = world.n
    if kind == "random":
        scalars = rng.sample(range(1, n), B)
    elif kind == "ap":
        scalars = list(range(1, B + 1))
    elif kind == "hidden_ap":
        c = rng.randrange(1, n)
        d = rng.randrange(1, n)
        scalars = []
        seen = set()
        i = 0
        while len(scalars) < B:
            s = (c + i * d) % n
            i += 1
            if s == 0 or s in seen:
                continue
            seen.add(s)
            scalars.append(s)
    else:
        raise ValueError(kind)
    pts = [world.mul(s) for s in scalars]
    return scalars, pts


def sum_wit(world, F, wit):
    S = None if world.kind == "curve" else 0
    add = world.add
    for idx in wit:
        S = add(S, F[idx])
    return S


# ---------------------------------------------------------------------------
# [1] Analytical random model + Monte Carlo
# ---------------------------------------------------------------------------

def occupancy_expected(M, N):
    q = (1.0 - 1.0 / M) ** N
    distinct = M * (1.0 - q)
    excess = N - distinct
    pair = N * (N - 1) / (2.0 * M)
    ge2 = M * (1.0 - q - (N / M) * (1.0 - 1.0 / M) ** (N - 1))
    return {"distinct": distinct, "excess": excess, "pairs": pair, "ge2": ge2}


def hypergraph_nullity_mc(M, N, L, trials, rng, mod=HYPER_MOD):
    vals = []
    for _ in range(trials):
        rows = []
        for _ in range(N):
            cols = rng.sample(range(M), L)
            r = [0] * M
            for c in cols:
                r[c] = 1
            rows.append(r)
        rk = rank_dense(rows, M, mod)
        vals.append(N - rk)
    return sum(vals) / len(vals), vals


def section_analytical():
    print("=" * 78)
    print("[1] ANALYTICAL RANDOM MODEL: OCCUPANCY, RANDOM HYPERGRAPH, COST")
    print("=" * 78)
    print("Relation: R = uG + vQ = P1+...+Pk + L1+...+LL, |F|=B=n^beta,")
    print("L_j outside F.  N relations -> N x M incidence matrix A (M distinct")
    print("large primes).  Recycled independent pure-F relations = nullity(A).")
    print("L=1: A rows are unit vectors -> nullity = N - #distinct L = excess.")
    print("Formulas (M large-prime bins, N independent draws):")
    print("  E[#distinct]     = M*(1-(1-1/M)^N)")
    print("  E[excess]        = N - M*(1-(1-1/M)^N) ~ N^2/(2M)")
    print("  E[dup pairs]     = C(N,2)/M")
    print("  E[bins mult>=2]  = M*(1 - (1-1/M)^N - (N/M)*(1-1/M)^(N-1))")
    print("L>=2: random L-uniform hypergraph incidence.  Two rows with one shared")
    print("prime are NOT dependent; dependencies need balanced/even sub-structures")
    print("(e.g. duplicate L-sets, even cycles) or a dense 2-core at N=Theta(M).")
    print()

    # 1a occupancy Monte Carlo
    M = 1000
    print("1a. Occupancy check (L=1), M=%d bins, 300 trials:" % M)
    print(f"{'N':>5} {'E[excess] formula':>18} {'MC excess':>10} {'E[dup pairs]':>13} {'MC dup pairs':>13}")
    rng = random.Random(20261215)
    for N in (50, 100, 200, 400):
        exp = occupancy_expected(M, N)
        ex_l = []
        pair_l = []
        for _ in range(300):
            cnt = Counter(rng.randrange(M) for _ in range(N))
            ex_l.append(N - len(cnt))
            pair_l.append(sum(c * (c - 1) // 2 for c in cnt.values()))
        print(f"{N:>5} {exp['excess']:>18.3f} {sum(ex_l)/len(ex_l):>10.3f} "
              f"{exp['pairs']:>13.3f} {sum(pair_l)/len(pair_l):>13.3f}")
    print()

    # 1b hypergraph nullity MC
    Mh = 100
    trials = 12
    print("1b. Random L-uniform hypergraph incidence nullity N-rank(A) over F_p")
    print("    M=%d bins, %d trials; L=1,2,3; N/M grid:" % (Mh, trials))
    print(f"{'L':>2} {'N/M':>5} {'N':>4} {'mean nullity':>13} {'sd':>7} {'occ excess (L=1)':>18}")
    rng = random.Random(777)
    for L in (1, 2, 3):
        for frac in (0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.5):
            N = int(round(frac * Mh))
            mean, vals = hypergraph_nullity_mc(Mh, N, L, trials, rng)
            var = sum((v - mean) ** 2 for v in vals) / max(1, len(vals) - 1)
            occ = N - Mh * (1 - (1 - 1 / Mh) ** N)
            print(f"{L:>2} {frac:>5.1f} {N:>4} {mean:>13.3f} {math.sqrt(var):>7.3f} {occ:>18.3f}")
        print()

    # 1c cost exponents
    print("1c. Random-model cost exponents (B=n^beta, k factor-base points):")
    print("  (i)  random target sampling, L=1 always-rational leftover, no table:")
    print("       N relations cost N; recycled rows ~ N^2/(2n); need ~B rows")
    print("       -> N ~ sqrt(2Bn); total = sqrt(2Bn) + B^2; beta=1/3, E=2/3.")
    print("  (i') random target sampling with FREE k-sum membership oracle (L=0):")
    print("       attempts ~ B * n/B^k = n/B^(k-1); total n/B^(k-1) + B^2;")
    print("       beta=1/(k+1), E=2/(k+1) (needs the missing free oracle).")
    print("  (ii) full k-sum table + direct hits (L=0):")
    print("       B^k + n/B^(k-1) + B^2; beta=1/(2k-1), E=k/(2k-1).")
    print("  (ii') full k-sum table + L=1 recycling:")
    print("       B^k + sqrt(2Bn) + B^2; balance B^(2k-1)=n; same E=k/(2k-1).")
    print("  L>=2: nullity needs total large-prime entries NL = Theta(n) (2-core /")
    print("       duplicate hyperedges); cost >= n^(1+o(1)), never beats k>=2 tables.")
    print()
    print(f"{'k':>2} {'beta*':>8} {'table E=k/(2k-1)':>17} {'recycle no-table E':>19} "
          f"{'free-oracle E=2/(k+1)':>21} {'L>=2 entries':>13}")
    for k in range(2, 9):
        beta = 1.0 / (2 * k - 1)
        e_tab = k / (2 * k - 1)
        print(f"{k:>2} {beta:>8.4f} {e_tab:>17.4f} {2/3:>19.4f} {2/(k+1):>21.4f} {'Theta(n)':>13}")
    print()
    print("Check: k=2 table E=2/3 ties no-table recycling; k>=3 table+recycling")
    print("E=k/(2k-1) is strictly better than 2/3 and tends to 1/2 from above.")
    print("Recycling never improves the table exponent k/(2k-1).")
    print("At 256 bits: k=2 E=0.6667 (~2^170.7), k=3 E=0.6 (~2^153.6),")
    print("k=5 E=5/9 (~2^142.2), k->inf E->0.5 (~2^128).")
    print()


# ---------------------------------------------------------------------------
# [2] Full-table DLP recovery and k-sum collision anatomy
# ---------------------------------------------------------------------------

def full_table_dlp(world, scalars, F, k, rng):
    n = world.n
    B = len(F)
    add = world.add
    t0 = time.perf_counter()
    table = {}
    collision_rows = []
    coll_basis = ModBasis(B, n)
    collisions = 0
    multisets = 0
    for wit in itertools.combinations_with_replacement(range(B), k):
        multisets += 1
        S = None if world.kind == "curve" else 0
        for idx in wit:
            S = add(S, F[idx])
        if S in table:
            collisions += 1
            if len(collision_rows) < 2000:
                w0 = table[S]
                c0 = wit_counts(w0, B)
                c1 = wit_counts(wit, B)
                coeff = [(c1[i] - c0[i]) % n for i in range(B)] + [0]
                collision_rows.append(coeff + [0])
                coll_basis.add_coeff(coeff, 0)
        else:
            table[S] = wit
    table_time = time.perf_counter() - t0
    h = coll_basis.rank
    distinct = len(table)

    basis = ModBasis(B + 1, n)
    rows = []
    for row in collision_rows:
        rows.append(row)
        basis.add_coeff(row[:B + 1], row[B + 1])
    attempts = 0
    target_rows = 0
    cap = int(40 * (B + 1) * n / max(1, distinct)) + 2000
    t1 = time.perf_counter()
    while basis.rank < B + 1 and attempts < cap:
        attempts += 1
        u = rng.randrange(1, n)
        v = rng.randrange(1, n)
        R = world.target(u, v)
        if world.is_zero(R):
            continue
        wit = table.get(R)
        if wit is None:
            continue
        c = wit_counts(wit, B)
        coeff = c + [(-v) % n]
        rhs = u % n
        rows.append(coeff + [rhs])
        target_rows += 1
        basis.add_coeff(coeff, rhs)
    solve_time = time.perf_counter() - t1
    sol, rank = gauss_solve(rows, B + 1, n) if basis.rank == B + 1 else (None, basis.rank)
    solved = False
    alpha_rec = None
    x_ok = False
    if sol is not None:
        alpha_rec = sol[B] % n
        solved = (world.mul(alpha_rec) == world.Q)
        x_ok = all(sol[i] % n == scalars[i] % n for i in range(B))
    return {
        "B": B, "multisets": multisets, "distinct": distinct,
        "collisions": collisions, "homog_rank": h,
        "attempts": attempts, "target_rows": target_rows,
        "rows": len(rows), "rank": rank, "nvars": B + 1,
        "solved": solved, "x_ok": x_ok, "alpha_rec": alpha_rec,
        "table_time": table_time, "solve_time": solve_time,
        "ap_distinct": k * (B - 1) + 1,
    }


def anatomy(world, F, k, coord_fn=None):
    """Group k-sums into exact collisions and 2-to-1 coordinate fibers."""
    n = world.n
    B = len(F)
    add = world.add
    exact = {}
    multisets = 0
    if k == 2:
        for i in range(B):
            Pi = F[i]
            for j in range(i, B):
                S = add(Pi, F[j])
                multisets += 1
                rec = exact.get(S)
                wit = (i, j)
                if rec is None:
                    exact[S] = [1, wit, None]
                else:
                    rec[0] += 1
                    if rec[2] is None:
                        rec[2] = [wit]
                    elif len(rec[2]) < EXTRA_CAP:
                        rec[2].append(wit)
    elif k == 3:
        for i in range(B):
            Pi = F[i]
            for j in range(i, B):
                Pij = add(Pi, F[j])
                for l in range(j, B):
                    S = add(Pij, F[l])
                    multisets += 1
                    rec = exact.get(S)
                    wit = (i, j, l)
                    if rec is None:
                        exact[S] = [1, wit, None]
                    else:
                        rec[0] += 1
                        if rec[2] is None:
                            rec[2] = [wit]
                        elif len(rec[2]) < EXTRA_CAP:
                            rec[2].append(wit)
    else:
        raise ValueError(k)

    distinct = len(exact)
    excess = multisets - distinct
    exact_pairs = 0
    max_mult = 0
    for cnt, _w0, _extras in exact.values():
        exact_pairs += cnt * (cnt - 1) // 2
        if cnt > max_mult:
            max_mult = cnt

    basis = ModBasis(B, n)
    saturated = False
    for S, rec in exact.items():
        cnt, w0, extras = rec
        if cnt < 2:
            continue
        base = wit_counts(w0, B)
        for w in (extras or []):
            cw = wit_counts(w, B)
            row = [(cw[i] - base[i]) % n for i in range(B)]
            basis.add_coeff(row, 0)
            if basis.rank >= B - 1:
                saturated = True
                break
        if saturated:
            break
    exact_rank = basis.rank

    coord_pairs = valid_pairs = spurious_pairs = coord_distinct = 0
    if coord_fn is not None:
        fibers = {}
        for S in exact:
            fibers.setdefault(coord_fn(S), []).append(S)
        coord_distinct = len(fibers)
        valid_list = []
        for pts in fibers.values():
            if len(pts) < 2:
                continue
            for ai in range(len(pts)):
                for bi in range(ai + 1, len(pts)):
                    Sa, Sb = pts[ai], pts[bi]
                    cprod = exact[Sa][0] * exact[Sb][0]
                    coord_pairs += cprod
                    if world.neg(Sa) == Sb:
                        valid_pairs += cprod
                        valid_list.append((Sa, Sb))
                    else:
                        spurious_pairs += cprod
        for Sa, Sb in valid_list:
            wa = exact[Sa][1]
            wb = exact[Sb][1]
            ca = wit_counts(wa, B)
            cb = wit_counts(wb, B)
            row = [(ca[i] + cb[i]) % n for i in range(B)]
            basis.add_coeff(row, 0)
            if basis.rank >= B:
                break
    combined_rank = basis.rank
    return {
        "multisets": multisets, "distinct": distinct, "excess": excess,
        "exact_pairs": exact_pairs, "max_mult": max_mult,
        "exact_rank": exact_rank, "coord_pairs": coord_pairs,
        "valid_pairs": valid_pairs, "spurious_pairs": spurious_pairs,
        "coord_distinct": coord_distinct, "combined_rank": combined_rank,
        "sign_added": combined_rank - exact_rank,
    }


def section_collisions(fixtures):
    print("=" * 78)
    print("[2] TOY CURVE k-SUM COLLISIONS, RANKS, AND FULL DLP RECOVERY")
    print("=" * 78)
    print("2a. Full k-sum table DLP recovery (random F, B=ceil(n^(1/(2k-1)))).")
    print("    Rows: homogeneous collision rows + target-hit rows; solve over Z/n.")
    print(f"{'fixture':>7} {'k':>2} {'B':>4} {'multisets':>9} {'distinct':>8} {'coll':>5} "
          f"{'hrank':>5} {'APdist':>6} {'att':>7} {'trows':>5} {'rows':>5} {'rank':>5} "
          f"{'solved':>6} {'x_ok':>5} {'time':>7}")
    for fx in fixtures:
        world = fx["curve"]
        for k in (2, 3):
            B = baseline_B(world.n, k)
            rng = random.Random(1000 * (k + 1) + world.n)
            scalars, F = make_factor_base(world, B, "random", rng)
            t0 = time.perf_counter()
            res = full_table_dlp(world, scalars, F, k, rng)
            dt = time.perf_counter() - t0
            fx["dlp"][k] = res
            print(f"{fx['name']:>7} {k:>2} {B:>4} {res['multisets']:>9} {res['distinct']:>8} "
                  f"{res['collisions']:>5} {res['homog_rank']:>5} {res['ap_distinct']:>6} "
                  f"{res['attempts']:>7} {res['target_rows']:>5} {res['rows']:>5} "
                  f"{res['rank']:>5} {str(res['solved']):>6} {str(res['x_ok']):>5} {dt:>6.3f}s")
    print("    (distinct table points = target hit universe; collisions are homogeneous")
    print("     F-only rows: for k=2 they save ~hrank target rows, a constant factor only.)")
    print()

    # 2b collision anatomy with random F at collision-rich B
    print("2b. Collision anatomy, random F, B_coll=ceil(n^(3/(4k))) (so collisions ~ sqrt(n)).")
    print("    'coord' uses a 2-to-1 key: curve x-coordinate (P ~ -P), generic negation")
    print("    key (s ~ -s), or generic random 2-to-1 encoding (spurious pairs).")
    print("    Exact-key generic Z/n control: identical counts and ranks to curve (asserted).")
    print(f"{'fixture':>7} {'k':>2} {'B':>4} {'multi':>6} {'dist':>6} {'excess':>6} {'xpairs':>6} "
          f"{'maxm':>4} {'erank':>5} {'coordP':>6} {'validP':>6} {'crank':>5} "
          f"{'rndCoordP':>9} {'rndValidP':>9} {'neg=curve':>9} {'rnd_exact=':>10}")
    seed = 424242
    for fx in fixtures:
        n = fx["curve"].n
        for k in (2, 3):
            B = max(2, int(math.ceil(n ** (3.0 / (4.0 * k)))))
            rng = random.Random(seed + 37 * n + k)
            seed += 13
            scalars, F_curve = make_factor_base(fx["curve"], B, "random", rng)
            rc = anatomy(fx["curve"], F_curve, k, coord_fn=fx["curve"].key_coord_x)
            F_gen = [s % n for s in scalars]
            rn = anatomy(fx["gen_neg"], F_gen, k, coord_fn=fx["gen_neg"].key_coord_neg)
            rr = anatomy(fx["gen_rand"], F_gen, k, coord_fn=fx["gen_rand"].key_coord_random)
            keys_cmp = ("multisets", "distinct", "excess", "exact_pairs", "max_mult",
                        "exact_rank", "coord_pairs", "valid_pairs", "spurious_pairs",
                        "combined_rank")
            neg_same = all(rc[key] == rn[key] for key in keys_cmp)
            exact_keys = ("multisets", "distinct", "excess", "exact_pairs", "max_mult", "exact_rank")
            rnd_exact_same = all(rc[key] == rr[key] for key in exact_keys)
            print(f"{fx['name']:>7} {k:>2} {B:>4} {rc['multisets']:>6} {rc['distinct']:>6} "
                  f"{rc['excess']:>6} {rc['exact_pairs']:>6} {rc['max_mult']:>4} "
                  f"{rc['exact_rank']:>5} {rc['coord_pairs']:>6} {rc['valid_pairs']:>6} "
                  f"{rc['combined_rank']:>5} {rr['coord_pairs']:>9} {rr['valid_pairs']:>9} "
                  f"{str(neg_same):>9} {str(rnd_exact_same):>10}")
            assert neg_same and rnd_exact_same, "control mismatch"
            assert rc["spurious_pairs"] == 0
            fx.setdefault("anatomy", {})[k] = (rc, rn, rr)
    print("    Curve x-key and generic negation key give identical partitions (neg=curve).")
    print("    Random 2-to-1 encoding reproduces exact collisions and has rndCoordP ~ coordP")
    print("    cross-point fiber pairs of similar size, but rndValidP ~ 0: those pairs are")
    print("    spurious (no group relation), whereas curve-x pairs are valid S + S' = O rows.")
    print("    Sign rows can add up to one rank beyond exact equality collisions (crank).")
    print()

    # 2c structured factor bases
    print("2c. Structured factor bases: AP F={[i]G:i=1..B} and hidden AP")
    print("    F={[c+i*d]G} (random c,d), B=12 on curve; x-coordinate keys.")
    print(f"{'fixture':>7} {'k':>2} {'fb':>10} {'multi':>6} {'dist':>5} {'excess':>6} {'xpairs':>6} "
          f"{'maxm':>4} {'erank':>5} {'validP':>6} {'crank':>5} {'B-2':>4}")
    for fx in fixtures:
        n = fx["curve"].n
        for k in (2, 3):
            B = 12
            for kind in ("ap", "hidden_ap"):
                rng = random.Random(9000 + 17 * n + k + (0 if kind == "ap" else 1))
                scalars, F = make_factor_base(fx["curve"], B, kind, rng)
                r = anatomy(fx["curve"], F, k, coord_fn=fx["curve"].key_coord_x)
                print(f"{fx['name']:>7} {k:>2} {kind:>10} {r['multisets']:>6} {r['distinct']:>5} "
                      f"{r['excess']:>6} {r['exact_pairs']:>6} {r['max_mult']:>4} "
                      f"{r['exact_rank']:>5} {r['valid_pairs']:>6} {r['combined_rank']:>5} {B-2:>4}")
    print("    AP k-sum points collapse to k(B-1)+1 values (vs ~B^k/k! for random F):")
    print("    huge collision excess, but all collision rows are AP aliases; exact rank is")
    print("    B-2 (orthogonal to all-ones and to label vector (1..B)), one less than the")
    print("    generic B-1.  Structure creates concentration but only in the alias channel.")
    print()


# ---------------------------------------------------------------------------
# [3] Large-prime multiplicity histogram from (k-1)-sums
# ---------------------------------------------------------------------------

def kminus1_sums(world, F, k, dedup=False):
    B = len(F)
    out = []
    if k - 1 == 1:
        for i in range(B):
            out.append((F[i], (i,)))
    elif k - 1 == 2:
        seen = set()
        add = world.add
        for i in range(B):
            for j in range(i, B):
                S = add(F[i], F[j])
                if dedup:
                    if S in seen:
                        continue
                    seen.add(S)
                out.append((S, (i, j)))
    else:
        raise ValueError(k)
    return out


def large_prime_histogram(world, scalars, F, k, alpha_true, T_targets, rng, dedup=False):
    n = world.n
    B = len(F)
    sums = kminus1_sums(world, F, k, dedup=dedup)
    Fset = set(F)
    targets = []
    while len(targets) < T_targets:
        u = rng.randrange(1, n)
        v = rng.randrange(1, n)
        R = world.target(u, v)
        if world.is_zero(R):
            continue
        targets.append((u, v, R))

    first = {}
    draws = 0
    skipped_zero = 0
    skipped_F = 0
    excess = 0
    within = 0
    cross = 0
    max_mult = 1
    # Every row has x-coefficients summing to 0: the additive gauge x_i -> x_i+c
    # is fixed by dropping x_0 and using y_i = x_i - x_0 (i=1..B-1) plus alpha.
    # Reduced unknown count is B; full informative rank is B.
    alias_basis = ModBasis(max(1, B - 1), n)
    basis = ModBasis(B, n)
    rows = []
    addf = world.sub
    for t, (u, v, R) in enumerate(targets):
        for S, wit in sums:
            L = addf(R, S)
            if world.is_zero(L):
                skipped_zero += 1
                continue
            if L in Fset:
                skipped_F += 1
                continue
            draws += 1
            rec = first.get(L)
            if rec is None:
                first[L] = [1, t, wit_counts(wit, B), u, v]
            else:
                excess += 1
                rec[0] += 1
                if rec[0] > max_mult:
                    max_mult = rec[0]
                curl = wit_counts(wit, B)
                if t == rec[1]:
                    within += 1
                    crow = [(curl[i] - rec[2][i]) % n for i in range(B)]
                    alias_basis.add_coeff(crow[1:], 0)
                else:
                    cross += 1
                    cprev = rec[2]
                    coeff = [(cprev[i] - curl[i]) % n for i in range(B)]
                    coeff.append((v - rec[4]) % n)   # -(v_prev - v_cur)
                    rhs = (rec[3] - u) % n           # u_prev - u_cur
                    red = coeff[1:]                  # y_1..y_{B-1}, alpha
                    if len(rows) < 4000:
                        rows.append(red + [rhs])
                    basis.add_coeff(red, rhs)

    distinct = len(first)
    M = n - 1 - B
    exp = occupancy_expected(M, draws) if draws > 0 else {"distinct": 0.0, "excess": 0.0}
    solved = False
    alpha_rec = None
    y_ok = False
    if basis.rank == B and rows:
        sol, _ = gauss_solve(rows, B, n)
        if sol is not None:
            alpha_rec = sol[B - 1] % n
            solved = (world.mul(alpha_rec) == world.Q)
            y_ok = all(sol[i] % n == (scalars[i + 1] - scalars[0]) % n
                       for i in range(B - 1))
    return {
        "B": B, "T": T_targets, "draws": draws, "distinct": distinct,
        "unif_distinct": exp["distinct"], "obs_excess": excess,
        "exp_excess": exp["excess"], "max_mult": max_mult if draws else 0,
        "within": within, "cross": cross, "alias_rank": alias_basis.rank,
        "rec_rank": basis.rank, "nvars": B, "solved": solved, "y_ok": y_ok,
        "alpha_rec": alpha_rec, "skipped_zero": skipped_zero, "skipped_F": skipped_F,
        "dedup_D": len(sums),
    }


def section_histogram(fixtures):
    print("=" * 78)
    print("[3] LARGE-PRIME MULTIPLICITY FROM (k-1)-SUMS (ALWAYS-RATIONAL LAST POINT)")
    print("=" * 78)
    print("For random targets R=uG+vQ and every (k-1)-sum S, L=R-S is always a")
    print("rational large prime.  Draws are all witness (k-1)-sum multisets; bins are")
    print("M=n-1-B nonidentity points outside F.  Cross-target collisions give rows")
    print("(c_prev-c_cur).x - (v_prev-v_cur)*alpha = u_prev-u_cur; within-target")
    print("repeats have the same S point and are alias rows (no alpha column).")
    print("All such rows have x-coefficients summing to 0, so the additive gauge")
    print("x_i -> x_i + c is fixed by dropping x_0: unknowns y_i=x_i-x_0 (B-1) and")
    print("alpha (1); full informative rank is B.  rrank/B and alrank/(B-1).")
    print("Generic exact-key control on Z/n with the same scalars/targets: all metrics")
    print("identical for every row (asserted).")
    print(f"{'fixture':>7} {'k':>2} {'fb':>10} {'B':>3} {'T':>3} {'draws':>6} {'dist':>6} "
          f"{'unif_d':>8} {'obs_ex':>7} {'exp_ex':>7} {'maxm':>4} {'within':>6} {'cross':>5} "
          f"{'alrank':>8} {'rrank':>7} {'solved':>6} {'y_ok':>5}")
    cmp_rows = 0
    for fx in fixtures:
        n = fx["curve"].n
        for k in (2, 3):
            B = baseline_B(n, k)
            T_targets = max(80, 4 * B + 16)
            for kind in ("random", "ap", "hidden_ap"):
                rng_fb = random.Random(5150 + 101 * n + 10 * k + len(kind))
                scalars, F_curve = make_factor_base(fx["curve"], B, kind, rng_fb)
                rng_t = random.Random(7777 + 13 * n + k)
                rc = large_prime_histogram(fx["curve"], scalars, F_curve, k, fx["alpha"],
                                           T_targets, rng_t)
                F_gen = [s % n for s in scalars]
                rng_t2 = random.Random(7777 + 13 * n + k)
                rg = large_prime_histogram(fx["gen_rand"], scalars, F_gen, k, fx["alpha"],
                                           T_targets, rng_t2)
                keys = ("draws", "distinct", "obs_excess", "max_mult", "within", "cross",
                        "alias_rank", "rec_rank", "solved", "y_ok", "alpha_rec")
                same = all(rc[key] == rg[key] for key in keys)
                assert same, ("generic exact control mismatch", fx["name"], k, kind)
                cmp_rows += 1
                print(f"{fx['name']:>7} {k:>2} {kind:>10} {B:>3} {T_targets:>3} {rc['draws']:>6} "
                      f"{rc['distinct']:>6} {rc['unif_distinct']:>8.1f} {rc['obs_excess']:>7} "
                      f"{rc['exp_excess']:>7.1f} {rc['max_mult']:>4} {rc['within']:>6} "
                      f"{rc['cross']:>5} {str(rc['alias_rank']) + '/' + str(max(1, B - 1)):>8} "
                      f"{str(rc['rec_rank']) + '/' + str(B):>7} {str(rc['solved']):>6} "
                      f"{str(rc['y_ok']):>5}")
    print(f"    Generic exact-key control (Z/n + random 2-to-1 encoding present): "
          f"{cmp_rows}/{cmp_rows} rows identical.")
    print("    Reading: random F is uniform-occupancy-like (obs_ex ~ exp_ex up to generic")
    print("    target-pair clustering); recycled cross-target rows reach full rank B and")
    print("    recover alpha (y_ok verifies all recovered F-log differences too).  AP /")
    print("    hidden AP show huge within-target excess (alias channel, alrank <= B-2)")
    print("    and bursty or zero cross-target collisions: collisions cluster on few")
    print("    target pairs (packets) and many rows are F-only aliases, so informative")
    print("    gain per collision is lower.  At T20 k=3 AP has only 29 distinct 2-sums")
    print("    (vs 120 for random F), so T=80 gives zero cross-target collisions; at")
    print("    larger T (T20 k=2) AP does solve, but only at the same cost, no gain.")
    print()

    # deduped distinct-(k-1)-sum-point mode: removes within-target witness aliases
    print("3b. Deduped distinct-S mode (one draw per distinct (k-1)-sum point per target):")
    print("    removes witness aliases; AP still gives packets of D consecutive exponents.")
    print(f"{'fixture':>7} {'k':>2} {'fb':>7} {'B':>3} {'T':>3} {'D':>4} {'draws':>6} {'dist':>6} "
          f"{'unif_d':>8} {'obs_ex':>6} {'exp_ex':>6} {'maxm':>4} {'cross':>5} {'rrank':>7} {'solved':>6}")
    for name in ("T16", "T20"):
        fx = next(f for f in fixtures if f["name"] == name)
        n = fx["curve"].n
        k = 3
        B = baseline_B(n, k)
        T_targets = max(80, 4 * B + 16)
        for kind in ("random", "ap"):
            rng_fb = random.Random(5150 + 101 * n + 10 * k + len(kind))
            scalars, F_curve = make_factor_base(fx["curve"], B, kind, rng_fb)
            rng_t = random.Random(9999 + 13 * n + k)
            r = large_prime_histogram(fx["curve"], scalars, F_curve, k, fx["alpha"],
                                      T_targets, rng_t, dedup=True)
            print(f"{name:>7} {k:>2} {kind:>7} {B:>3} {T_targets:>3} {r['dedup_D']:>4} "
                  f"{r['draws']:>6} {r['distinct']:>6} {r['unif_distinct']:>8.1f} "
                  f"{r['obs_excess']:>6} {r['exp_excess']:>6.1f} {r['max_mult']:>4} "
                  f"{r['cross']:>5} {str(r['rec_rank']) + '/' + str(B):>7} "
                  f"{str(r['solved']):>6}")
    print()


# ---------------------------------------------------------------------------
# [4] L=1 vs L=2,3 incidence nullity on curve vs random hypergraph MC
# ---------------------------------------------------------------------------

def incidence_recycling_experiment(world, F, k, L, N, rng):
    n = world.n
    B = len(F)
    Fset = set(F)
    col_index = {}
    rows = []
    zero = None if world.kind == "curve" else 0
    for _ in range(N):
        ok = False
        for _try in range(200):
            u = rng.randrange(1, n)
            v = rng.randrange(1, n)
            R = world.target(u, v)
            if world.is_zero(R):
                continue
            wit = tuple(sorted(rng.randrange(B) for _ in range(k)))
            S = zero
            for idx in wit:
                S = world.add(S, F[idx])
            lps = []
            bad = False
            for _j in range(L - 1):
                for _t in range(100):
                    lp = world.mul(rng.randrange(1, n))
                    if world.is_zero(lp) or lp in Fset or lp in lps:
                        continue
                    lps.append(lp)
                    break
                else:
                    bad = True
                    break
            if bad:
                continue
            T = world.sub(R, S)
            for lp in lps:
                T = world.sub(T, lp)
            if world.is_zero(T) or T in Fset or T in lps:
                continue
            lps.append(T)
            ok = True
            break
        if not ok:
            raise RuntimeError("could not generate relation")
        row = {}
        for lp in lps:
            ci = col_index.get(lp)
            if ci is None:
                ci = len(col_index)
                col_index[lp] = ci
            row[ci] = 1
        rows.append(row)
    M = len(col_index)
    dense = [[0] * M for _ in range(N)]
    for i, row in enumerate(rows):
        for c in row:
            dense[i][c] = 1
    rank = rank_dense(dense, M, n) if M else 0
    return M, N - rank, N - M, rank


def section_incidence(fixtures):
    print("=" * 78)
    print("[4] L=1 vs L=2,L=3 RECYCLING: INCIDENCE NULLITY vs RANDOM HYPERGRAPH")
    print("=" * 78)
    print("Relations R = S_k(F) + L_1+...+L_L with random targets and random k-sums")
    print("(k=2); L_j outside F; distinct column per large prime.  Observed nullity")
    print("N-rank(A) over Z/n vs Monte Carlo random L-uniform hypergraph (M=n-1-B")
    print("bins, 25 trials).  L=2,3 stay near 0 until N ~ Theta(M) and then jump;")
    print("total entries N*L is already Theta(n) there, whereas L=1 needs only")
    print("N ~ sqrt(2Bn) = o(n) entries to recycle B rows.")
    for name in ("T101", "T211"):
        fx = next(f for f in fixtures if f["name"] == name)
        world = fx["curve"]
        n = world.n
        k = 2
        B = baseline_B(n, k)
        print(f"\nFixture {name}: n={n}, B={B}, k={k}, M={n - 1 - B} large-prime bins")
        print(f"{'L':>2} {'N':>4} {'N/M':>5} {'entries NL':>10} {'distinct L':>10} "
              f"{'obs nullity':>11} {'MC nullity':>11} {'sd':>6}")
        rng_fb = random.Random(31337 + n)
        scalars, F = make_factor_base(world, B, "random", rng_fb)
        rng = random.Random(2718 + n)
        for L in (1, 2, 3):
            fracs = (0.2, 0.4, 0.8, 1.2, 1.6)
            for frac in fracs:
                N = max(4, int(round(frac * (n - 1 - B))))
                Mdist, nullity, excess_l, rank = incidence_recycling_experiment(world, F, k, L, N, rng)
                mean, vals = hypergraph_nullity_mc(n - 1 - B, N, L, 25, rng)
                var = sum((v - mean) ** 2 for v in vals) / max(1, len(vals) - 1)
                print(f"{L:>2} {N:>4} {N / (n - 1 - B):>5.2f} {N * L:>10} {Mdist:>10} "
                      f"{nullity:>11.2f} {mean:>11.2f} {math.sqrt(var):>6.2f}")
            print()


# ---------------------------------------------------------------------------
# [5] Adaptive growth around repeated large primes
# ---------------------------------------------------------------------------

def adaptive_experiment(world, k, rng, seed):
    n = world.n
    B0 = baseline_B(n, k)
    rmax = max(1, B0 // 3)
    scalars0, F0 = make_factor_base(world, B0, "random", rng)
    F0set = set(F0)
    zero = None if world.kind == "curve" else 0
    N0 = max(24, int(round(math.sqrt(2.0 * B0 * n))))
    relations = []
    counter = Counter()
    add = world.add
    sub = world.sub
    target = world.target
    for _ in range(N0):
        while True:
            u = rng.randrange(1, n)
            v = rng.randrange(1, n)
            R = target(u, v)
            if world.is_zero(R):
                continue
            wit = tuple(sorted(rng.randrange(B0) for _ in range(k)))
            S = zero
            for idx in wit:
                S = add(S, F0[idx])
            L = sub(R, S)
            if world.is_zero(L) or L in F0set:
                continue
            break
        relations.append((u, v, wit, L))
        counter[L] += 1

    repeated = [(L, c) for L, c in counter.items() if c >= 2]
    repeated.sort(key=lambda x: (-x[1], x[0]))
    r = min(rmax, len(repeated))
    promoted = [L for L, c in repeated[:r]]

    # Stage 1 recycling only, using F0 and treating every L as a large prime.
    def recycle_basis(F_size, treat_promoted_direct=False, promoted_index=None, promoted_set=None):
        basis = ModBasis(F_size + 1, n)
        rows = []
        unprom = defaultdict(list)
        for (u, v, wit, L) in relations:
            if treat_promoted_direct and L in promoted_set:
                c = wit_counts(wit, F_size)
                j = promoted_index[L]
                c[j] = (c[j] + 1) % n
                coeff = c + [(-v) % n]
                rhs = u % n
                basis.add_coeff(coeff, rhs)
                if len(rows) < 4000:
                    rows.append(coeff + [rhs])
            else:
                unprom[L].append((u, v, wit))
        for L, lst in unprom.items():
            if len(lst) < 2:
                continue
            u0, v0, w0 = lst[0]
            c0 = wit_counts(w0, F_size)
            for (u1, v1, w1) in lst[1:]:
                c1 = wit_counts(w1, F_size)
                coeff = [(c0[i] - c1[i]) % n for i in range(F_size)]
                coeff.append((v1 - v0) % n)
                rhs = (u0 - u1) % n
                basis.add_coeff(coeff, rhs)
                if len(rows) < 4000:
                    rows.append(coeff + [rhs])
        return basis.rank, rows

    rank_F0, rows_F0 = recycle_basis(B0, False, None, None)
    solved_F0 = False
    if rank_F0 == B0 + 1 and rows_F0:
        sol, _ = gauss_solve(rows_F0, B0 + 1, n)
        if sol is not None:
            solved_F0 = (world.mul(sol[B0] % n) == world.Q)
    work_stage1_F0 = math.comb(B0 + k - 1, k) + N0

    # Policy P: promote repeated large primes into F.
    B1 = B0 + r
    promoted_set = set(promoted)
    promoted_index = {L: B0 + j for j, L in enumerate(promoted)}
    rank_p, _ = recycle_basis(B1, True, promoted_index, promoted_set)

    # Policy N: add neighbors L + F0[j] of repeated large primes into F.
    neighbors = []
    used = set(F0set)
    j = 0
    for L in promoted:
        tries = 0
        while tries < B0:
            cand = add(L, F0[j % B0])
            j += 1
            tries += 1
            if world.is_zero(cand) or cand in used:
                continue
            used.add(cand)
            neighbors.append(cand)
            break
    if len(neighbors) < r:
        B1n = B0 + len(neighbors)
        r_eff = len(neighbors)
    else:
        B1n = B0 + r
        r_eff = r
    # Old relations involve only F0 points and L; neighbor points are new.
    rank_n, _ = recycle_basis(B1n, False, None, None)

    T0 = math.comb(B0 + k - 1, k)
    T1 = math.comb(B1 + k - 1, k)
    T1n = math.comb(B1n + k - 1, k)
    work_b0 = T0 + (B0 + 1) * n / T0
    work_b1 = T1 + (B1 + 1) * n / T1
    # Non-adaptive recycling baseline: table T0 plus N ~ sqrt(2*(B0+1)*n) relations.
    work_rec0 = T0 + math.sqrt(2.0 * (B0 + 1) * n)
    deficit_p = max(0, B1 + 1 - rank_p)
    deficit_n = max(0, B1n + 1 - rank_n)
    work_p = T0 + N0 + T1 + deficit_p * n / T1
    work_n = T0 + N0 + T1n + deficit_n * n / T1n
    return {
        "B0": B0, "B1": B1, "B1n": B1n, "N0": N0, "repeated": len(repeated),
        "r": r, "rank_F0": rank_F0, "solved_F0": solved_F0,
        "work_stage1_F0": work_stage1_F0,
        "rank_p": rank_p, "deficit_p": deficit_p,
        "rank_n": rank_n, "deficit_n": deficit_n,
        "T0": T0, "T1": T1, "T1n": T1n,
        "work_b0": work_b0, "work_b1": work_b1, "work_p": work_p, "work_n": work_n,
        "work_rec0": work_rec0,
    }


def section_adaptive(fixtures):
    print("=" * 78)
    print("[5] ADAPTIVE GROWTH AROUND REPEATED LARGE PRIMES")
    print("=" * 78)
    print("Stage 1: F0 size B0 (baseline optimal), N0 ~ sqrt(2*B0*n) relations with")
    print("L=1.  Pick r <= B0//3 most frequent repeated large primes.  Policy P:")
    print("promote them into F1 (B1=B0+r) and keep all stage-1 rows.  Policy N: add")
    print("r neighbor points L+F0[j] instead (old rows do not mention them).")
    print("Work units = table entries + target attempts (recycled rows reduce needed")
    print("target rows).  Direct baseline Dir(B)=T(B)+(B+1)*n/T(B), T(B)=C(B+k-1,k).")
    print("Recycling baseline Rec0 = T(B0) + sqrt(2*(B0+1)*n) (no rebuild, solves alpha).")
    print(f"{'fixture':>7} {'k':>2} {'B0':>3} {'N0':>5} {'rep':>4} {'r':>2} {'rkF0':>7} "
          f"{'rkP':>7} {'defP':>4} {'rkN':>7} {'defN':>4} "
          f"{'W_P/Rec0':>8} {'W_N/Rec0':>8} {'Dir0/Rec0':>9}")
    for fx in fixtures:
        world = fx["curve"]
        for k in (2, 3):
            rng = random.Random(60606 + 17 * world.n + k)
            r = adaptive_experiment(world, k, rng, 0)
            print(f"{fx['name']:>7} {k:>2} {r['B0']:>3} {r['N0']:>5} {r['repeated']:>4} "
                  f"{r['r']:>2} {str(r['rank_F0']) + '/' + str(r['B0'] + 1):>7} "
                  f"{str(r['rank_p']) + '/' + str(r['B1'] + 1):>7} {r['deficit_p']:>4} "
                  f"{str(r['rank_n']) + '/' + str(r['B1n'] + 1):>7} {r['deficit_n']:>4} "
                  f"{r['work_p'] / r['work_rec0']:>8.3f} {r['work_n'] / r['work_rec0']:>8.3f} "
                  f"{r['work_b0'] / r['work_rec0']:>9.3f}")
    print("    rkF0 = rank/(B0+1) after stage-1 recycling alone; rkP = rank/(B1+1) after")
    print("    promoting r repeated primes; rkN = rank/(B1+1) after adding r neighbors.")
    print("    W_P/Rec0 and W_N/Rec0 compare adaptive total work to non-adaptive recycling")
    print("    at F0 (expected cost to reach full rank B0+1; verified recycled solves are")
    print("    in [3]).  Both policies cost more: promotion converts repeated primes into")
    print("    equal-rank direct rows while adding unknowns and a table rebuild; neighbor")
    print("    growth adds unknowns without any old relation referencing them.  Dir0/Rec0")
    print("    > 1 shows recycling itself beats the direct rare-hit baseline by a constant")
    print("    factor (avoids waiting k! times for a target hit), exponent unchanged.")
    print()


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def prepare_fixtures():
    fixtures = []
    for idx, (name, p, a, b, n, G, Q_fix) in enumerate(FIXTURES):
        if Q_fix is None:
            alpha = 17
            Q = ec_mul(alpha, G, p, a)
        else:
            Q = Q_fix
            alpha = bsgs_alpha(G, Q, n, p, a)
        assert ec_mul(alpha, G, p, a) == Q
        cw = CurveWorld(name, p, a, b, n, G, Q, alpha)
        gen_neg = CyclicWorld(n, alpha, random.Random(100 + idx))
        gen_rand = CyclicWorld(n, alpha, random.Random(200 + idx))
        fixtures.append({
            "name": name, "p": p, "a": a, "b": b, "n": n,
            "G": G, "Q": Q, "alpha": alpha,
            "curve": cw, "gen_neg": gen_neg, "gen_rand": gen_rand,
            "dlp": {},
        })
    return fixtures


def main():
    t_start = time.perf_counter()
    fixtures = prepare_fixtures()
    print("Recycling hypergraph / adaptive factor-base / random-encoding toy")
    print("Directions 3 + 7: large-prime recycling and negative controls")
    print("Fixtures (prime-order curves):")
    for fx in fixtures:
        print(f"  {fx['name']:>5}: p={fx['p']:>6} n={fx['n']:>6} alpha={fx['alpha']:>6} "
              f"G={fx['G']} Q={fx['Q'] if fx['Q'] is not None else 'O'}")
    print()

    section_analytical()
    section_collisions(fixtures)
    section_histogram(fixtures)
    section_incidence(fixtures)
    section_adaptive(fixtures)

    print("=" * 78)
    print("[6] SUMMARY / VERDICT")
    print("=" * 78)
    print("- Random model: L=1 recycling is occupancy; full-table optimum reproduces")
    print("  B=n^(1/(2k-1)), E=k/(2k-1) -> 1/2.  No-table recycling stalls at 2/3;")
    print("  L>=2 recycling needs Theta(n) entries (2-core), never competitive.")
    print("- Curve toys: every full-table DLP recovery verified [alpha_rec]G == Q;")
    print("  random-F histograms match uniform occupancy and recycled cross-target rows")
    print("  solve alpha (full gauge-fixed rank B, recovered factor-base differences ok).")
    print("- Generic Z/n exact-key controls match curve counts/ranks/alphas identically;")
    print("  x-coordinate behaves like negation key; random 2-to-1 fibers are spurious.")
    print("- Structured AP/hidden-AP factor bases create huge multiplicity/excess only")
    print("  in the alias channel (rank <= B-2), with tiny k-sum tables (worse target")
    print("  hit rate) and bursty target-pair collisions; no exponent gain.")
    print("- Recycling itself beats direct rare-hit tables by a constant factor (avoids")
    print("  the k! waiting penalty) at the same exponent; adaptive promotion/neighbor")
    print("  growth around repeated primes costs more than non-adaptive recycling at F0.")
    print("Verdict: no non-generic concentration mechanism found; large-prime recycling")
    print("gives no exponent gain absent a structure oracle that supplies exponent")
    print("linearity of the factor base (which is itself non-generic knowledge).")
    print(f"\nTotal runtime: {time.perf_counter() - t_start:.3f}s")


if __name__ == "__main__":
    main()
