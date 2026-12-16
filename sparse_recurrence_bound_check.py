#!/usr/bin/env python3
"""
Tiny sanity checks for sparse/non-consecutive recurrence bounds on E/F_p.

Checks (all on the prime-order fixtures T101 / T211):
1. A nonzero sparse translate combination f(P)=sum_{i in I} c_i x(P+iG)
   with |I|=s has at most 2s zeros on E (F_p-rational zeros counted here),
   independent of the spacing of I.  For I={0,1} on T101 we also find a
   coefficient vector attaining 4 = 2s rational zeros.
2. Evaluation-rank tradeoff for A_{m,i}=x((m+i)G):
   M > 2s => full column rank; M < s => nonzero kernel always;
   equality M = 2s can occur (sharp example above).
3. Variable coefficients depending on the scalar index m can fit every
   row of a prefix with fixed small support (support {0,1,2,3} on T101,
   L=53), so the single-function divisor proof does not apply.
4. Homogeneous order-1 polynomial-coefficient recurrences c_0(m)s_m +
   c_1(m)s_{m-1}=0 with deg c_j <= r, over m=2..53: the linear-algebra
   threshold is 2(r+1) > 52 (first kernel at r=26 on T101).
"""
from __future__ import annotations

import random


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


def enumerate_points(p, a, n, G):
    pts = [None] * n
    cur = None
    for k in range(n):
        pts[k] = cur
        cur = G if cur is None else ec_add(cur, G, p, a)
    assert cur is None, "G does not have order n"
    return pts


def rank_mod(rows, p):
    rows = [r[:] for r in rows]
    nr = len(rows)
    nc = len(rows[0]) if nr else 0
    rk = 0
    for col in range(nc):
        piv = None
        for rr in range(rk, nr):
            if rows[rr][col] % p:
                piv = rr
                break
        if piv is None:
            continue
        rows[rk], rows[piv] = rows[piv], rows[rk]
        inv = pow(rows[rk][col] % p, -1, p)
        rows[rk] = [(v * inv) % p for v in rows[rk]]
        for rr in range(nr):
            if rr != rk and rows[rr][col] % p:
                fac = rows[rr][col] % p
                rows[rr] = [(rows[rr][j] - fac * rows[rk][j]) % p
                            for j in range(nc)]
        rk += 1
        if rk == nr:
            break
    return rk


def eval_matrix(I, M, pts, n):
    rows = []
    for m in M:
        row = []
        for i in I:
            assert (m + i) % n != 0, "evaluation point is a pole of a translate"
            row.append(pts[(m + i) % n][0])
        rows.append(row)
    return rows


def main():
    fixtures = [
        ("T101", 101, 59, 6, 107, (78, 4)),
        ("T211", 211, 166, 158, 227, (155, 121)),
    ]
    rng = random.Random(20261215)

    print("=== 1. Sparse support zero counts (random nonzero coefficients) ===")
    supports = [
        (2, [0, 1]), (2, [0, 2]),
        (3, [0, 1, 2]), (3, [0, 2, 5]),
        (4, [0, 1, 2, 3]), (4, [0, 3, 7, 11]),
    ]
    all_pts = {}
    for name, p, a, b, n, G in fixtures:
        pts = enumerate_points(p, a, n, G)
        all_pts[name] = pts
        print(f"--- {name} p={p} n={n} ---")
        for s, I in supports:
            max_z = 0
            for _ in range(40):
                c = [rng.randrange(1, p) for _ in range(s)]
                z = 0
                for k in range(1, n):
                    inds = [(k + i) % n for i in I]
                    if any(t == 0 for t in inds):
                        continue
                    val = sum(c[j] * pts[inds[j]][0] for j in range(s)) % p
                    if val == 0:
                        z += 1
                max_z = max(max_z, z)
            assert max_z <= 2 * s
            print(f"  s={s} I={I}: max F_p zeros over 40 vectors = {max_z} "
                  f"(bound 2s={2 * s})")

    # Sharp boundary example on T101: I={0,1}, c=(1,4).
    print("\n=== 1b. Sharp s=2, M=4 boundary example on T101 ===")
    p, a, b, n, G = fixtures[0][1:]
    pts = all_pts["T101"]
    best_c, best_zeros = None, []
    for c in range(1, p):
        zs = []
        for m in range(1, n - 1):
            if (pts[m][0] + c * pts[m + 1][0]) % p == 0:
                zs.append(m)
        if len(zs) > len(best_zeros):
            best_c, best_zeros = c, zs
    assert len(best_zeros) == 4
    print(f"  f(P)=x(P)+{best_c}*x(P+G) has F_p-zeros mG at m={best_zeros} "
          f"({len(best_zeros)} = 2s zeros, bound attained)")

    print("\n=== 2. Evaluation-rank tradeoff on T101 ===")
    full_rank_5 = eval_matrix([0, 1], [1, 2, 3, 4, 5], pts, n)
    rk = rank_mod(full_rank_5, p)
    assert rk == 2
    print(f"  I=[0,1] (s=2), M=[1..5] (M=5>2s=4): rank={rk}/2 (full column rank)")

    trivial_rows = eval_matrix([0, 1, 2, 3], [10, 20, 30], pts, n)
    rk = rank_mod(trivial_rows, p)
    assert rk < 4
    print(f"  I=[0,1,2,3] (s=4), M=[10,20,30] (M=3<s): rank={rk}<4 "
          f"(nonzero kernel guaranteed)")

    M_sharp = best_zeros
    sharp_rows = eval_matrix([0, 1], M_sharp, pts, n)
    rk = rank_mod(sharp_rows, p)
    assert rk < 2
    for m in M_sharp:
        assert (pts[m][0] + best_c * pts[(m + 1) % n][0]) % p == 0
    print(f"  I=[0,1] (s=2), M={M_sharp} (M=4=2s): rank={rk}<2 "
          f"(kernel c=(1,{best_c}); divisor bound sharp)")

    generic_ms = [10, 11, 12, 13]
    gen_rows = eval_matrix([0, 1], generic_ms, pts, n)
    rk = rank_mod(gen_rows, p)
    print(f"  I=[0,1] (s=2), M={generic_ms} (M=4=2s): rank={rk}/2 "
          f"(no kernel for this selection)")

    print("\n=== 3. Variable coefficients depending on index m (T101, L=53) ===")
    L = 53
    s = [None] + [pts[k][0] for k in range(1, L + 4)]
    # Monic two-term support {0,1}: fails only where x((m+1)G)=0 and x(mG)!=0.
    fails = 0
    for m in range(1, L + 1):
        if s[m + 1] % p == 0:
            if s[m] % p != 0:
                fails += 1
            continue
        c1 = (-s[m] * pow(s[m + 1] % p, -1, p)) % p
        assert (s[m] + c1 * s[m + 1]) % p == 0
    print(f"  support {{0,1}} with monic c_0=1: fails at {fails} of {L} rows "
          f"(x=0 at <=2 indices)")

    # Support {0,1,2,3}: choose a nonzero future value and solve per row.
    ok = 0
    for m in range(1, L + 1):
        cs = [0, 0, 0]
        for j in (1, 2, 3):
            if s[m + j] % p != 0:
                cs[j - 1] = (-s[m] * pow(s[m + j] % p, -1, p)) % p
                break
        assert any(v % p != 0 for v in [s[m + 1], s[m + 2], s[m + 3]])
        lhs = (s[m] + sum(cs[j - 1] * s[m + j] for j in (1, 2, 3))) % p
        assert lhs == 0
        ok += 1
    print(f"  support {{0,1,2,3}} with row-dependent coefficients: "
          f"{ok}/{L} rows satisfied (all rows)")

    print("\n=== 4. Order-1 polynomial coefficients in m (T101, M=52 equations) ===")
    M_eq = L - 1  # m = 2..53
    ranks = {}
    for r in [0, 1, 5, 10, 20, 25, 26, 27]:
        rows = []
        for m in range(2, L + 1):
            row = []
            for val in (s[m], s[m - 1]):
                for k in range(r + 1):
                    row.append(val * pow(m, k, p) % p)
            rows.append(row)
        rk = rank_mod(rows, p)
        nunk = 2 * (r + 1)
        ranks[r] = rk
        print(f"  r={r:2d}: unknowns=2(r+1)={nunk:2d}, rank={rk:2d}, "
              f"kernel={'yes' if rk < nunk else 'no'}")
    first_r = None
    for r in range(0, 31):
        rows = []
        for m in range(2, L + 1):
            row = []
            for val in (s[m], s[m - 1]):
                for k in range(r + 1):
                    row.append(val * pow(m, k, p) % p)
            rows.append(row)
        rk = rank_mod(rows, p)
        if rk < 2 * (r + 1):
            first_r = r
            break
    assert first_r == 26 and ranks[25] == 52 and ranks[26] == 52
    print(f"  first r with nonzero kernel: {first_r} "
          f"(threshold 2(r+1)>{M_eq}; no accidental lower-degree relation "
          f"on this prefix)")

    print("\nAll sparse-recurrence sanity assertions passed.")


if __name__ == "__main__":
    main()
