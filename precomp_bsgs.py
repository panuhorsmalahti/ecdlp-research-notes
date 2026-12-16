#!/usr/bin/env python3
"""
Non-Bernstein generic O(n^(1/3))-online algorithm: baby-step giant-step with a
large precomputed table (a time-memory tradeoff, not the distinguished-point
random-walk algorithm of Bernstein-Lange).

Choose table size M ~= n^(2/3):
  - precompute M baby steps {j*P : 0 <= j < M} in a hash table:
        memory ~ M = n^(2/3) entries, setup ~ M = n^(2/3) additions;
  - online: compute Q - i*(M*P) for i = 0,1,... until it hits the table:
        expected ~ n/(2M) = n^(1/3)/2 additions.

Asymptotically this does achieve O(n^(1/3)) online time, but for P-256 the
table would contain ~2^170 entries (~2^170 * 64 bytes >> 10^51 bytes), far
worse than Bernstein-Lange's ~2^85-entry table.  It is therefore *not*
practical for deployed curves.  It is implemented here as a baseline and to
verify the generic tradeoff experimentally.
"""

from __future__ import annotations

import math
import random
import sys
import time

from cuberoot_dlog import EllipticCurve, find_curve_with_order


def ceil_pow(n, num, den):
    """ceil(n^(num/den)) for small integer num/den."""
    x = int(round(n ** (num / den)))
    while x ** den < n ** num:
        x += 1
    while x > 1 and (x - 1) ** den >= n ** num:
        x -= 1
    return x


def precomp_bsgs(curve: EllipticCurve, P, Q, M=None, seed=1):
    ell = curve.ell
    add = curve.add
    if M is None:
        M = max(2, ceil_pow(ell, 2, 3))
    t0 = time.time()
    # Build table j*P for j=0..M-1.  table maps point -> j.
    table = {}
    cur = None  # point at infinity
    table[cur] = 0
    for j in range(1, M):
        cur = add(cur, P)
        table[cur] = j
    t_setup = time.time() - t0

    # giant step G_M = M*P; scalar mult cost not counted in giant additions
    giant = curve.scalar_mul(M, P)
    neg_giant = (giant[0], (-giant[1]) % curve.p)
    t1 = time.time()
    cur = Q
    steps = 0
    found = None
    limit = (ell + M - 1) // M + 2
    for i in range(limit):
        if cur in table:
            found = (i * M + table[cur]) % ell
            break
        cur = add(cur, neg_giant)
        steps += 1
    t_online = time.time() - t1
    assert found is not None and curve.scalar_mul(found, P) == Q
    return {
        "x": found, "M": M, "setup_adds": M - 1, "online_adds": steps,
        "setup_time": t_setup, "online_time": t_online,
        "table_entries": len(table),
    }


def main():
    bits_list = [int(a) for a in sys.argv[1:]] or [12, 16, 20, 24]
    print("Precomputed-table BSGS (non-Bernstein) on toy prime-order EC groups")
    print("Table size M = ceil(n^(2/3)); expected online giant steps ~ n/(2M) "
          "= n^(1/3)/2")
    print()
    rows = []
    for bits in bits_list:
        ell, p = find_curve_with_order(bits, seed=1000 + bits)
        curve = EllipticCurve(ell, p)
        P = curve.G
        M = max(2, ceil_pow(ell, 2, 3))
        rng = random.Random(9000 + bits)
        q = 8
        online = []
        setup = None
        for _ in range(q):
            x = rng.randrange(1, ell)
            Q = curve.scalar_mul(x, P)
            res = precomp_bsgs(curve, P, Q, M=M)
            setup = res
            online.append(res["online_adds"])
            assert res["x"] == x
        avg_online = sum(online) / len(online)
        row = {
            "bits": bits, "ell": ell, "M": M,
            "table_entries": setup["table_entries"],
            "setup_adds": setup["setup_adds"],
            "setup_time": setup["setup_time"],
            "avg_online": avg_online,
        }
        rows.append(row)
        n13 = ell ** (1.0 / 3.0)
        n23 = ell ** (2.0 / 3.0)
        print(f"bits={bits:2d} n={ell} M={M} table={setup['table_entries']} "
              f"setup_adds={setup['setup_adds']} "
              f"avg_online={avg_online:.1f} "
              f"[{avg_online / n13:.3f} n^(1/3)] "
              f"setup/n^(2/3)={setup['setup_adds'] / n23:.3f} "
              f"setup_time={setup['setup_time']:.2f}s")

    print()
    print("Scaling summary:")
    print(f"{'bits':>4} {'n':>12} {'M':>8} {'table':>8} {'online adds':>12} "
          f"{'online/n^(1/3)':>15}")
    for r in rows:
        n13 = r["ell"] ** (1.0 / 3.0)
        print(f"{r['bits']:>4} {r['ell']:>12} {r['M']:>8} "
              f"{r['table_entries']:>8} {r['avg_online']:>12.1f} "
              f"{r['avg_online'] / n13:>15.3f}")
    if len(rows) >= 2:
        xs = [math.log(r["ell"]) for r in rows]
        ys = [math.log(r["avg_online"]) for r in rows]
        ys2 = [math.log(r["M"]) for r in rows]
        def slope(x, y):
            mx = sum(x)/len(x); my = sum(y)/len(y)
            return sum((a-mx)*(b-my) for a, b in zip(x, y)) / sum((a-mx)**2 for a in x)
        print()
        print(f"Log-log slope online adds vs n : {slope(xs, ys):.3f} "
              f"(theory 1/3 = 0.333)")
        print(f"Log-log slope table M vs n     : {slope(xs, ys2):.3f} "
              f"(theory 2/3 = 0.667)")
    print()
    print("Extrapolated to P-256 (n ~ 2^256): M = n^(2/3) ~ 2^170.7 table entries;")
    print("at 64 bytes/entry this is ~2^176.7 bytes (~1.6e53 bytes), far beyond")
    print("any conceivable storage.  Not practical.")


if __name__ == "__main__":
    main()
