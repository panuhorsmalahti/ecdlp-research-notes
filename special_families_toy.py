#!/usr/bin/env python3
"""
Special curve families / alternative algebraic structures toy experiment:
  (1) CM endomorphism (j=0 curves): factor base closed under the order-3
      automorphism phi(x,y)=(zeta*x,y), phi=[lambda] on the group.  Measure
      the exact relation rank with GLV/orbit folding (unknowns = #orbits + 1
      for alpha) versus the unfolded x-orbit basis, relation yield, and
      recovered DLP; test whether this is anything beyond a constant factor.
  (2) Quadratic twist: compare group order, x-coordinate sets and signed
      m-sum coverage with the original curve; no speedup expected.
  (3) Higher-arity systems: measure signed m-sum x-coordinate coverage for
      m=3..8 at fixed B on toy curves; saturation/coverage gain vs oracle
      structure growth (frontier cost model in ORACLE_FRONTIER_ARITY.md).
All results are tiny toys; no practical ECDLP claim.
"""

from __future__ import annotations

import itertools
import random

# ---------------------------------------------------------------------------
# EC arithmetic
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
        lam = (3 * x1 * x1 + a) * pow(2 * y1 % p, -1, p) % p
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


def point_from_x(x, p, a, b):
    rhs = (x * x * x + a * x + b) % p
    for y in range(p):
        if y * y % p == rhs:
            return (x, y)
    return None


def curve_order(p, a, b):
    c = 1
    for x in range(p):
        rhs = (x * x * x + a * x + b) % p
        if rhs == 0:
            c += 1
        elif pow(rhs, (p - 1) // 2, p) == 1:
            c += 2
    return c


def all_points(p, a, b):
    pts = []
    for x in range(p):
        P = point_from_x(x, p, a, b)
        if P is not None:
            pts.append(P)
            pts.append((P[0], (-P[1]) % p))
    return pts


def mod_sqrt(a, p):
    a %= p
    if a == 0:
        return 0
    if pow(a, (p - 1) // 2, p) != 1:
        return None
    for t in range(p):
        if t * t % p == a:
            return t
    return None


# ---------------------------------------------------------------------------
# linear algebra mod n
# ---------------------------------------------------------------------------


def rank_and_solve(rows, rhs, n, ncols):
    """Rows augmented [A|b] mod n; return (rank, solution or None)."""
    M = [[v % n for v in r] + [b % n] for r, b in zip(rows, rhs)]
    nr = len(M)
    rank = 0
    piv = []
    for col in range(ncols):
        pr = next((r for r in range(rank, nr) if M[r][col] % n), None)
        if pr is None:
            continue
        M[rank], M[pr] = M[pr], M[rank]
        inv = pow(M[rank][col], -1, n)
        M[rank] = [(v * inv) % n for v in M[rank]]
        for r in range(nr):
            if r != rank and M[r][col] % n:
                f = M[r][col]
                M[r] = [(M[r][c] - f * M[rank][c]) % n for c in range(ncols + 1)]
        piv.append(col)
        rank += 1
        if rank == nr:
            break
    for r in range(rank, nr):
        if all(M[r][c] % n == 0 for c in range(ncols)) and M[r][ncols] % n != 0:
            return rank, None
    if rank < ncols:
        return rank, None
    sol = [0] * ncols
    for r, col in enumerate(piv):
        sol[col] = M[r][ncols] % n
    return rank, sol


# ---------------------------------------------------------------------------
# (1) CM / GLV orbit folding on j=0 curves
# ---------------------------------------------------------------------------


def cm_toy():
    print("=" * 78)
    print("(1) CM j=0 endomorphism phi(x,y)=(zeta*x,y): GLV-folded vs unfolded")
    print("=" * 78)
    curves = [
        dict(name="J0_67", p=67, b=7, n=79),
        dict(name="J0_109", p=109, b=11, n=127),
    ]
    rng = random.Random(20261215)
    for cv in curves:
        p, b, n = cv["p"], cv["b"], cv["n"]
        # zeta primitive cube root of unity mod p
        zeta = next(g for g in range(2, p) if pow(g, (p - 1) // 3, p) != 1)
        zeta = pow(zeta, (p - 1) // 3, p)
        assert zeta != 1 and (zeta * zeta + zeta + 1) % p == 0
        # lambda root of x^2+x+1=0 mod n
        sq = mod_sqrt((-3) % n, n)
        assert sq is not None
        lam_cands = [((-1 + sq) * pow(2, -1, n)) % n,
                     ((-1 - sq) * pow(2, -1, n)) % n]
        pts = all_points(p, 0, b)
        G = next(P for P in pts if P is not None)
        # find lambda matching phi(G) = [lam]G
        lam = None
        for lc in lam_cands:
            phiG = ((zeta * G[0]) % p, G[1])
            if ec_mul(lc, G, p, 0) == phiG:
                lam = lc
                break
        assert lam is not None
        alpha = rng.randrange(2, n - 1)
        Q = ec_mul(alpha, G, p, 0)
        # factor base closed under phi: B=6 x-orbits = two phi-orbits (r=2)
        reps = []
        for _ in range(2):
            P = pts[rng.randrange(len(pts))]
            if P is None or P[0] in [x for orb in reps for x in orb]:
                P = next(PP for PP in pts if PP[0] not in [x for orb in reps for x in orb])
            orb = []
            cur = P
            for k in range(3):
                orb.append(cur[0])
                cur = ((zeta * cur[0]) % p, cur[1])
            reps.append(orb)
        # full x-orbit list: orbit index j=0..2 has log lam^j * a_rep
        mult = [1, lam % n, (lam * lam) % n]
        B = 6
        x_orbits = [x for orb in reps for x in orb]  # length 6
        rep_of = [i // 3 for i in range(B)]
        pow_of = [i % 3 for i in range(B)]
        # actual points P_i for the six x-orbits (same y as rep)
        P_rep = [point_from_x(orb[0], p, 0, b) for orb in reps]
        P_orbits = []
        for i in range(B):
            r = rep_of[i]
            k = pow_of[i]
            x = x_orbits[i]
            y = P_rep[r][1]
            P_orbits.append((x, y))
            # verify phi^k(P_rep[r]) has this x
        # enumerate signed m=4 sums of the 6 x-orbits (ordered tuples -> canonical coeff)
        m = 4
        sum_map = {}
        # use combinations_with_replacement of indices and sign choices (overall sign fixed)
        for inds in itertools.combinations_with_replacement(range(B), m):
            # all sign patterns (global sign irrelevant; include both to be safe)
            for signs in itertools.product((1, -1), repeat=m):
                # canonical: make first nonzero sign +1 to avoid duplicate global negation
                if signs[0] == -1:
                    continue
                S = None
                coeff = [0] * B
                for idx, sg in zip(inds, signs):
                    P = P_orbits[idx]
                    if sg == -1:
                        P = (P[0], (-P[1]) % p)
                    S = ec_add(S, P, p, 0)
                    coeff[idx] += sg
                if S is None:
                    continue
                key = S  # actual point
                sum_map.setdefault(key, [])
                t = tuple(coeff)
                if t not in sum_map[key]:
                    sum_map[key].append(t)
        # gather random targets and relation rows
        rows_fold, rhs_fold = [], []
        rows_unfold, rhs_unfold = [], []
        targets_used = 0
        rank_fold = rank_unfold = 0
        solved_fold = solved_unfold = None
        n_needed_fold = n_needed_unfold = None
        target_stream = []
        for _ in range(2000):
            aa = rng.randrange(1, n)
            bb = rng.randrange(1, n - 1)
            R = ec_add(ec_mul(aa, G, p, 0), ec_mul(bb, Q, p, 0), p, 0)
            if R is None:
                continue
            candidates = []
            if R in sum_map:
                candidates.append((1, sum_map[R]))
            negR = (R[0], (-R[1]) % p)
            if negR in sum_map:
                candidates.append((-1, sum_map[negR]))
            if not candidates:
                continue
            sigma, clist = candidates[0]
            c = clist[0]  # one relation per target
            # folded row: variables [a_rep0, a_rep1, alpha]
            rowf = [0, 0, 0]
            for i in range(B):
                if c[i]:
                    r = rep_of[i]
                    rowf[r] = (rowf[r] + c[i] * mult[pow_of[i]]) % n
            rowf[2] = (-sigma * bb) % n
            rhsf = (sigma * aa) % n
            # unfolded row: variables [x_orbit_0..5, alpha]
            rowu = [ci % n for ci in c] + [(-sigma * bb) % n]
            rhsu = (sigma * aa) % n
            rows_fold.append(rowf)
            rhs_fold.append(rhsf)
            rows_unfold.append(rowu)
            rhs_unfold.append(rhsu)
            targets_used += 1
            rf, solf = rank_and_solve(rows_fold, rhs_fold, n, 3)
            ru, solu = rank_and_solve(rows_unfold, rhs_unfold, n, 7)
            rank_fold, rank_unfold = rf, ru
            if n_needed_fold is None and rf == 3 and solf is not None:
                n_needed_fold = targets_used
                solved_fold = solf
            if n_needed_unfold is None and ru == 7 and solu is not None:
                n_needed_unfold = targets_used
                solved_unfold = solu
            if n_needed_fold is not None and n_needed_unfold is not None:
                break
        # verify alpha recovered by both
        ver_fold = solved_fold is not None and solved_fold[2] == alpha
        ver_unfold = solved_unfold is not None and solved_unfold[6] == alpha
        if solved_fold is not None:
            ver_fold = ver_fold and ec_mul(solved_fold[2], G, p, 0) == Q
        if solved_unfold is not None:
            ver_unfold = ver_unfold and ec_mul(solved_unfold[6], G, p, 0) == Q
        print(f"{cv['name']}: p={p} n={n} b={b} G={G} Q=[{alpha}]G "
              f"zeta={zeta} lambda={lam} (lambda^2+lambda+1=0 mod n: "
              f"{(lam*lam+lam+1)%n==0})")
        print(f"  B=6 x-orbits (2 phi-orbits of size 3), m=4, sum-table keys={len(sum_map)}, "
              f"total coeff-vectors={sum(len(v) for v in sum_map.values())}")
        print(f"  GLV folded unknowns=3 (2 orbit logs + alpha): needed targets={n_needed_fold}, "
              f"rank={rank_fold}/3, alpha recovered & [alpha]G=Q: {ver_fold}")
        print(f"  unfolded unknowns=7 (6 orbit logs + alpha): needed targets={n_needed_unfold}, "
              f"rank={rank_unfold}/7, alpha recovered & [alpha]G=Q: {ver_unfold}")
        if n_needed_fold and n_needed_unfold:
            print(f"  relation-count ratio unfolded/folded = {n_needed_unfold/n_needed_fold:.2f} "
                  f"(asymptotic ~3 = orbit size; constant factor only)")
        print()


# ---------------------------------------------------------------------------
# (2) quadratic twist
# ---------------------------------------------------------------------------


def twist_toy():
    print("=" * 78)
    print("(2) Quadratic twist: group order / x-sets / signed m-sum coverage")
    print("=" * 78)
    p, a, b, n = 101, 59, 6, 107
    # nonresidue
    d = next(t for t in range(2, p) if pow(t, (p - 1) // 2, p) == p - 1)
    at = (a * d * d) % p
    bt = (b * d * d * d) % p
    nt = curve_order(p, at, bt)
    print(f"E: y^2=x^3+{a}x+{b}, #E={curve_order(p,a,b)}; nonresidue d={d}; "
          f"twist E^d: y^2=x^3+{at}x+{bt}, #E^d={nt}")
    # x-coordinate set overlap
    xE = {x for x in range(p) if pow((x*x*x+a*x+b) % p, (p - 1)//2, p) in (0,1)}
    xT = {x for x in range(p) if pow((x*x*x+at*x+bt) % p, (p - 1)//2, p) in (0,1)}
    print(f"  x-coordinate sets: |x(E)|={len(xE)}, |x(E^d)|={len(xT)}, "
          f"overlap={len(xE & xT)}; no F_p x-map preserves addition.")
    # signed m=3, B=2 coverage comparison for both curves
    rng = random.Random(7)
    def coverage(p, a, b, n, m=3, B=2):
        # random points / x-orbits, brute signed sum coverage
        pts = all_points(p, a, b)
        # pick B x-orbits
        xs = []
        while len(xs) < B:
            P = pts[rng.randrange(len(pts))]
            if P[0] not in xs:
                xs.append(P[0])
        reps = [point_from_x(x, p, a, b) for x in xs]
        cov = set()
        for inds in itertools.product(range(B), repeat=m):
            for signs in itertools.product((1, -1), repeat=m):
                S = None
                for idx, sg in zip(inds, signs):
                    P = reps[idx]
                    if sg == -1:
                        P = (P[0], (-P[1]) % p)
                    S = ec_add(S, P, p, a)
                if S is not None:
                    cov.add(S[0])
        return len(cov), (n - 1) // 2
    for B in [2, 3]:
        cE, half = coverage(p, a, b, n, m=3, B=B)
        cT, halfT = coverage(p, at, bt, nt, m=3, B=B)
        print(f"  m=3 B={B}: E coverage |distinct x|={cE}/{half} ({cE/half:.3f}); "
              f"twist={cT}/{halfT} ({cT/halfT:.3f})  (generic, no gain)")
    print()


# ---------------------------------------------------------------------------
# (3) higher arity coverage
# ---------------------------------------------------------------------------


def arity_toy():
    print("=" * 78)
    print("(3) Higher arity: signed m-sum x-coordinate coverage at fixed B")
    print("=" * 78)
    fixtures = [
        ("T101", 101, 59, 6, 107, (78, 4)),
        ("T211", 211, 166, 158, 227, (155, 121)),
    ]
    rng = random.Random(11)
    for name, p, a, b, n, G in fixtures:
        for B in [2, 3]:
            xs = []
            while len(xs) < B:
                s = rng.randrange(1, n)
                P = ec_mul(s, G, p, a)
                if P is not None and P[0] not in xs:
                    xs.append(P[0])
            reps = [point_from_x(x, p, a, b) for x in xs]
            # DP signed-sum x-coordinate sets via f3 quadratic roots / group sums
            # use direct group enumeration up to m=8 for small B
            cur = set()
            for m in range(1, 9):
                nxt = set()
                if m == 1:
                    nxt = set(xs)
                else:
                    # add one point ± to previous sums, but we need x-orbit reps; store actual points
                    pass
            # Instead enumerate point sums iteratively with sign orbits (canonical x only loses signs);
            # use direct enumeration of signed tuples m<=6 small, m=7/8 maybe large but group small.
            for m in range(1, 9):
                cov = set()
                # combinations_with_replacement + all signs (global sign fixed)
                for inds in itertools.combinations_with_replacement(range(B), m):
                    for signs in itertools.product((1, -1), repeat=m):
                        if signs[0] == -1:
                            continue
                        S = None
                        for idx, sg in zip(inds, signs):
                            P = reps[idx]
                            if sg == -1:
                                P = (P[0], (-P[1]) % p)
                            S = ec_add(S, P, p, a)
                        if S is not None:
                            cov.add(S[0])
                tot = (n - 1) // 2
                print(f"  {name} B={B} m={m}: |coverage|={len(cov):3d}/{tot} = {len(cov)/tot:.3f}")
            print()


if __name__ == "__main__":
    cm_toy()
    twist_toy()
    arity_toy()
