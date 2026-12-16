#!/usr/bin/env python3
"""
Known-difference / interval-coset structured factor-base DLP toy (generic group).

Factor base (implicit, size B=k*M):
    F = { P_j + r*G : j=0..k-1, r=0..M-1 },
where P_j are arbitrary curve points with unknown logs beta_j, and the
offsets r*G are known points.  Thus all B factor-base logs are beta_j + r;
only k base logs beta_j are unknown (plus alpha).

For a target R = u*G + v*Q and m summands, choose a composition
c=(c_0,...,c_{k-1}) of m among cosets.  Then
    R - sum_j c_j P_j = K*G
for some K in [0, m*(M-1)] iff R can be decomposed using counts c and
interval offsets r_t in [0,M-1] summing to K.  Any K in that interval is a
sum of m such offsets (greedy), so membership is a hash lookup in the
precomputed table H={K*G: 0<=K<=m(M-1)} (size L=m(M-1)+1).

Compositions are precomputed (T=C(k+m-1,m)); each target scan checks
S=R-sum c_j P_j against H.  A hit gives the linear relation
    sum_j c_j beta_j + K = u + v*alpha (mod n),
    i.e. sum_j c_j beta_j - v*alpha = u - K.
Collect k+1 independent rows (random u,v per attempt), solve for beta_j,alpha,
verify [alpha]G=Q and actual m-point decomposition.

This is a generic-group structural factor-base construction (no EC x-coordinate
algebra/Semaev solver).  Accounting: table L group ops/storage, composition
precompute O(T) ops/storage, expected scan checks n/L per relation * k rows,
dense LA O(k^3) field ops, target scalar-mult cost, plus center/factor-base
setup.  In the proxy model k=n^a, L~n^c:
  costs = max(c table, m*a comp precompute, a+1-c checks,
              1-c-(m-1)a target attempts, a targets)
  >= max(c, a+1-c) >= (a+1)/2 >= 1/2, attained at a=0,c=1/2 (k=1, BSGS-like).
The m/(2m-1) values are only an interior feasible point, not the minimum.
No sub-rho or n^(1/3) result; this is a negative generic-group structural test.
"""

from __future__ import annotations

import math
import random
import time

import f4_chain_scaling_toy as f4

_ORIG_EC_ADD = f4.ec_add
EC_ADD_COUNT = [0]


def _counted_ec_add(P, Q, p, a):
    EC_ADD_COUNT[0] += 1
    return _ORIG_EC_ADD(P, Q, p, a)


# count executed ec_add calls (including calls inside f4.ec_mul)
f4.ec_add = _counted_ec_add


FIXTURES = [
    ("T101", 101, 59, 6, 107, (78, 4)),
    ("T211", 211, 166, 158, 227, (155, 121)),
    ("T1009", 1009, 1, 14, 1013, (0, 425)),
]


def neg(P, p):
    if P is None:
        return None
    return (P[0], (-P[1]) % p)


def point_for_any_x(rng, p, a, b):
    while True:
        x = rng.randrange(p)
        P = f4.point_from_x(x, p, a, b)
        if P is not None:
            return P


def compositions(k, m):
    """All k-tuples of nonnegative ints summing m."""
    if k == 1:
        yield (m,)
        return
    for first in range(m + 1):
        for rest in compositions(k - 1, m - first):
            yield (first,) + rest


def reduce_row(coeffs, rhs, basis, n):
    row = coeffs[:]
    r = rhs % n
    for col in sorted(basis.keys()):
        b, br = basis[col]
        f = row[col] % n
        if f:
            row = [(x - f * y) % n for x, y in zip(row, b)]
            r = (r - f * br) % n
    piv = None
    for c, v in enumerate(row):
        if v % n:
            piv = c
            break
    if piv is None:
        return False
    inv = pow(row[piv], -1, n)
    row = [(x * inv) % n for x in row]
    r = (r * inv) % n
    basis[piv] = (row, r)
    return True


def solve_basis(basis, ncols, n):
    if len(basis) < ncols:
        return None
    sol = [0] * ncols
    for piv in sorted(basis.keys(), reverse=True):
        row, r = basis[piv]
        v = r
        for c in range(piv + 1, ncols):
            if row[c]:
                v = (v - row[c] * sol[c]) % n
        sol[piv] = v % n
    return sol


def run_fixture(name, p, a, b, n, G, alpha_true=17, m=3, seed=20261215):
    rng = random.Random(seed)
    EC_ADD_COUNT[0] = 0
    Q = f4.ec_mul(alpha_true, G, p, a)

    # Parameter choice: k ~ n^(1/3), M ~ n^(2/3)/k ~ n^(1/3) constrained by
    # B=kM<=n/2 (distinct factor-base points) and L=m(M-1)+1<n (distinct
    # table keys).
    k = max(1, int(round(n ** (1.0 / 3.0))))
    M = max(1, min((n // 2) // k, (n - 2) // m + 1,
                   max(1, int(round(n ** (2.0 / 3.0) / k)))))
    B = k * M
    L = m * (M - 1) + 1

    # Random coset centers P_j (arbitrary curve points, unknown logs), ensure
    # all B factor-base points P_j + rG are distinct.
    for _attempt in range(2000):
        centers = []
        all_pts = set()
        ok = True
        for _j in range(k):
            P = point_for_any_x(rng, p, a, b)
            centers.append(P)
            for r in range(M):
                pt = f4.ec_add(P, f4.ec_mul(r, G, p, a), p, a)
                if pt in all_pts:
                    ok = False
                    break
                all_pts.add(pt)
            if not ok:
                break
        if ok:
            break
    else:
        raise RuntimeError("could not choose disjoint cosets")

    t0 = time.perf_counter()
    # Known-offset multiple table H={K G: 0<=K<=m(M-1)} and rG list.
    table = {}
    mults = []  # r*G for r=0..M-1
    table_adds = 0
    cur = None
    # build list of K*G by repeated addition of G
    for K in range(L):
        table[cur] = K
        if K < M:
            mults.append(cur)
        if K + 1 < L:
            cur = f4.ec_add(cur, G, p, a)
            table_adds += 1

    # Precompute composition points sum c_j P_j by recursion.
    comp_list = []
    comp_adds = 0

    def rec(idx, remaining, counts, S):
        nonlocal comp_adds
        if idx == k - 1:
            c = counts + (remaining,)
            T = S
            for _ in range(remaining):
                T = f4.ec_add(T, centers[idx], p, a)
                comp_adds += 1
            comp_list.append((c, T))
            return
        T = S
        for cval in range(remaining + 1):
            rec(idx + 1, remaining - cval, counts + (cval,), T)
            if cval < remaining:
                T = f4.ec_add(T, centers[idx], p, a)
                comp_adds += 1

    rec(0, m, (), None)
    T_count = len(comp_list)

    ncols = k + 1
    basis = {}
    attempts = 0
    successes = 0
    checks = 0
    check_adds = 0
    verify_adds = 0
    verifications = 0
    verified_ok = 0
    target_mul_est = 0
    max_attempts = 200 * (k + 1) + 2000

    while len(basis) < ncols and attempts < max_attempts:
        attempts += 1
        u = rng.randrange(1, n)
        v = rng.randrange(1, n)
        R = f4.ec_add(f4.ec_mul(u, G, p, a), f4.ec_mul(v, Q, p, a), p, a)
        target_mul_est += 4 * n.bit_length() + 4
        found = None
        start = rng.randrange(T_count)
        for off in range(T_count):
            c, comp_pt = comp_list[(start + off) % T_count]
            S = f4.ec_add(R, neg(comp_pt, p), p, a)
            checks += 1
            check_adds += 1
            if S in table:
                K = table[S]
                found = (c, comp_pt, K)
                break
        if found is None:
            continue
        c, comp_pt, K = found
        # offsets r_1..r_m in [0,M-1] summing K; assign slots to cosets by counts
        offsets = []
        rem = K
        for t in range(m):
            take = min(M - 1, rem)
            offsets.append(take)
            rem -= take
        assert rem == 0
        slots = []
        for j, cj in enumerate(c):
            slots.extend([j] * cj)
        # verify actual point sum equals R
        Psum = None
        for j, r in zip(slots, offsets):
            pt = f4.ec_add(centers[j], mults[r], p, a)
            verify_adds += 1
            Psum = f4.ec_add(Psum, pt, p, a)
            verify_adds += 1
        verifications += 1
        if Psum == R:
            verified_ok += 1
        coeffs = [0] * ncols
        for j, cj in enumerate(c):
            coeffs[j] = cj % n
        coeffs[k] = (-v) % n
        rhs = (u - K) % n
        successes += 1
        reduce_row(coeffs, rhs, basis, n)

    t_collect = time.perf_counter() - t0
    t0 = time.perf_counter()
    sol = solve_basis(basis, ncols, n)
    t_solve = time.perf_counter() - t0
    alpha_rec = sol[k] if sol is not None else None
    solved = False
    if alpha_rec is not None:
        solved = (alpha_rec == alpha_true) and (f4.ec_mul(alpha_rec, G, p, a) == Q)

    # Operation proxy (not a strict total: omits center-selection/LA field ops)
    total_ops_est = (table_adds + comp_adds + B + check_adds +
                     verify_adds + target_mul_est)
    actual_ec_adds = EC_ADD_COUNT[0]
    return {
        "name": name, "p": p, "n": n, "k": k, "M": M, "B": B, "L": L,
        "T": T_count, "alpha_true": alpha_true, "alpha_rec": alpha_rec,
        "solved": solved, "attempts": attempts, "successes": successes,
        "checks": checks, "verified_ok": verified_ok, "verifications": verifications,
        "table_adds": table_adds, "comp_adds": comp_adds,
        "target_mul_est": target_mul_est, "check_adds": check_adds,
        "verify_adds": verify_adds, "total_ops_est": total_ops_est,
        "actual_ec_adds": actual_ec_adds,
        "rank": len(basis), "ncols": ncols,
        "t_collect": t_collect, "t_solve": t_solve,
    }


def main():
    print("Known-difference / interval-coset structured factor-base DLP toy")
    print("F={P_j+rG: j<k,r<M}; unknown logs beta_j; table K*G, K=0..m(M-1).")
    print("Generic-group structural mechanism (no EC x-coordinate/Semaev solver).")
    print()
    rows = []
    for name, p, a, b, n, G in FIXTURES:
        r = run_fixture(name, p, a, b, n, G)
        rows.append(r)
        rho = math.sqrt(r["n"])
        print(f"--- {r['name']} p={r['p']} n={r['n']} (rho~{rho:.1f}) ---")
        print(f"  k={r['k']} M={r['M']} B=kM={r['B']} L={r['L']} T=compositions={r['T']}")
        print(f"  attempts={r['attempts']} successes={r['successes']} checks={r['checks']} "
              f"rank={r['rank']}/{r['ncols']} solved={r['solved']} "
              f"alpha_rec={r['alpha_rec']} true={r['alpha_true']} "
              f"verify={r['verified_ok']}/{r['verifications']}")
        print(f"  ops: table={r['table_adds']} comp={r['comp_adds']} B={r['B']} "
              f"target_est={r['target_mul_est']} checks={r['check_adds']} "
              f"verify={r['verify_adds']} total_est={r['total_ops_est']} "
              f"actual_ec_adds={r['actual_ec_adds']} "
              f"(est/rho={r['total_ops_est']/rho:.2f}x) "
              f"time={r['t_collect']+r['t_solve']:.3f}s")
    print()
    ok = sum(1 for r in rows if r["solved"])
    print(f"Solved {ok}/{len(rows)} end-to-end.")
    print("Cost model (k=n^a, table L=n^c, m summands, log factors suppressed):")
    print("  costs = max(c table, m*a composition precompute, a+1-c checks,")
    print("              1-c-(m-1)a target attempts, a targets, dense LA 3a)")
    print("  Lower bound max(c, a+1-c) >= (a+1)/2 >= 1/2; attained at a=0,c=1/2")
    print("  (k=1, BSGS-like n^1/2).  m/(2m-1) (3/5,4/7,5/9,6/11) is only the")
    print("  interior balance c=m*a=a+1-c, not the LP minimum.  Even adding")
    print("  explicit B=kM term a+c or target a leaves the optimum 1/2.  No")
    print("  sub-rho/n^1/3; negative generic-group structural test; objective unmet.")


if __name__ == "__main__":
    main()
