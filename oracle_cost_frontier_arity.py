#!/usr/bin/env python3
"""
Oracle-cost frontier for Semaev index calculus with variable arity m,
fixed factor-base exponent beta, and per-attempt oracle cost D = n^delta.

Unlabelled factor base (unknown logs):
  success probability per target = min(1, n^(m*beta - 1))
  attempts to get B relations    = n^(beta + max(0, 1 - m*beta))
  relation collection exponent   = beta + delta + max(0, 1 - m*beta)
  linear algebra exponent        = 2*beta
  total exponent                 = max(beta + delta + max(0,1-m*beta), 2*beta)

Labelled factor base (known logs; one decomposition of R=Q+uG solves DLP):
  preprocessing                  = n^beta
  target attempts                = n^max(0, 1 - m*beta)
  total exponent (free oracle)   = max(beta, delta + max(0, 1 - m*beta))
  with balanced MITM (no oracle): table B^ceil(m/2), query B^floor(m/2)

This script tabulates the fixed-beta=1/6 and fixed-beta=1/m cases from
the research directions, and the maximum delta for which total <= 1/3.
"""

from __future__ import annotations


def total_unlabelled(m: int, beta: float, delta: float) -> float:
    return max(beta + delta + max(0.0, 1.0 - m * beta), 2.0 * beta)


def max_delta_cuberoot_fixed_beta(m: int, beta: float = 1.0 / 6.0) -> float | None:
    """Largest delta with total_unlabelled <= 1/3 (or None)."""
    # Need 2*beta <= 1/3 and beta + delta + max(0,1-m*beta) <= 1/3
    if 2.0 * beta > 1.0 / 3.0 + 1e-12:
        return None
    return 1.0 / 3.0 - beta - max(0.0, 1.0 - m * beta)


def main():
    print("=== Fixed beta = 1/6 (B = n^(1/6)): unlabelled factor base ===")
    print("total exponent = max(1/6 + delta + max(0,1-m/6), 1/3)")
    print(f"{'m':>3} {'sparse_term':>12} {'delta_max(<=1/3)':>18} "
          f"{'D<2^@256':>10} {'E(d=0)':>8} {'E(d=0.1)':>9} {'E(d=1/6)':>9}")
    for m in range(3, 17):
        sparse = max(0.0, 1.0 - m / 6.0)
        dmax = 1.0 / 3.0 - 1.0 / 6.0 - sparse
        if dmax < -1e-12:
            dstr, bstr = "impossible", "-"
        else:
            dstr = f"{dmax:.4f}"
            bstr = f"{dmax*256:.1f}"
        print(f"{m:>3} {sparse:>12.4f} {dstr:>18} {bstr:>10} "
              f"{total_unlabelled(m,1/6,0.0):>8.4f} "
              f"{total_unlabelled(m,1/6,0.1):>9.4f} "
              f"{total_unlabelled(m,1/6,1/6):>9.4f}")
    print()
    print("Matches the direction-6 table: m=4 impossible, m=5 delta<=0,")
    print("m=6..12 all allow delta<=1/6 (the sparse term is 0 for m>=6;")
    print("m=5 is exactly at the saturation boundary m*beta=5/6<1).")
    print("Note: for m>=7 the total is 1/3 purely from 2*beta (linear algebra);")
    print("any delta<=1/6 works, including a much cheaper m=7..12 oracle.")
    print()

    print("=== Fixed beta = 1/m (B = n^(1/m)): unlabelled factor base ===")
    print("saturated: total = max(1/m + delta, 2/m)")
    print(f"{'m':>3} {'E(d=0)':>8} {'delta_max(<=1/3)':>18} {'D<2^@256':>10} "
          f"{'delta_max(<1/2)':>16} {'D<2^@256':>10}")
    for m in range(4, 17):
        e0 = 2.0 / m
        d33 = 1.0 / 3.0 - 1.0 / m
        d50 = 0.5 - 1.0 / m
        if 2.0 / m > 1.0 / 3.0 + 1e-12:
            s33, b33 = "impossible", "-"
        else:
            s33, b33 = f"{d33:.4f}", f"{d33*256:.1f}"
        if 2.0 / m >= 0.5 - 1e-12:
            s50, b50 = "impossible", "-"
        else:
            s50, b50 = f"{d50:.4f}", f"{d50*256:.1f}"
        print(f"{m:>3} {e0:>8.4f} {s33:>18} {b33:>10} {s50:>16} {b50:>10}")
    print("m=4,5 at beta=1/m cannot reach n^(1/3) (2/m>1/3); m=4 even with a")
    print("free oracle is stuck at n^(1/2). m=5: delta<=2/15 for n^(1/3),")
    print("delta<0.3 for <n^(1/2).")
    print("m=6: delta<=1/6 for n^(1/3) (Kaarelson's constant-yield convention).")
    print()

    print("=== Re-optimised beta for fixed m, delta ===")
    print("E_opt(m,delta) = 2(1+delta)/(m+1) for delta<=1/m; 1/m+delta otherwise")
    print(f"{'m':>3} {'d=0':>8} {'d=.05':>8} {'d=.1':>8} {'d=1/6':>8} "
          f"{'d=1/4':>8} {'d=1/3':>8} {'delta_max(<1/2)':>16}")
    for m in range(3, 13):
        def eop(d):
            return 2*(1+d)/(m+1) if d <= 1.0/m + 1e-15 else 1.0/m + d
        # threshold for E_opt < 1/2
        d1 = (m - 3) / 4.0
        if d1 <= 1.0 / m:
            dm = d1
        else:
            dm = 0.5 - 1.0 / m
        print(f"{m:>3} {eop(0):>8.4f} {eop(0.05):>8.4f} {eop(0.1):>8.4f} "
              f"{eop(1/6):>8.4f} {eop(0.25):>8.4f} {eop(1/3):>8.4f} {dm:>16.4f}")
    print()

    print("=== Witness-only oracle: any one witness among many decompositions ===")
    print("If m*beta > 1 the expected number of witnesses per target is")
    print("n^(m*beta-1); if the oracle returns ONE witness in cost n^delta")
    print("without enumerating the variety, total = max(beta+delta, 2*beta).")
    print("If m*beta = 1 exactly, each target has ~1 witness.")
    print("For beta=1/6, m>=6 already saturates; the relaxed budget is delta<=1/6.")
    print("For beta=1/m, delta <= min(1/6, 1/3 - 1/m) to stay within n^(1/3)")
    print("  (m=6: 1/6; m=7: 4/21=0.190; m=8: 5/24=0.208; m=12: 1/4).")
    print()
    print("Labelled factor base (known logs, one decomposition suffices):")
    print("total exponent with fixed beta=1/6 is max(1/6, delta + max(0,1-m/6));")
    print("with re-optimised beta and delta=0 it is 1/(m+1).")
    print(f"{'m':>3} {'attempts_exp':>14} {'total(d=0,b=1/6)':>18} "
          f"{'delta_max(<1/2)':>16} {'opt_free_oracle':>16}")
    for m in range(3, 13):
        att = max(0.0, 1.0 - m / 6.0)
        tot0 = max(1.0 / 6.0, att)
        # max delta with max(1/6, delta+att) < 1/2
        d50 = 0.5 - att if 1.0 / 6.0 < 0.5 else 0.0
        dstr = "impossible" if d50 <= 0 else f"<{d50:.4f}"
        print(f"{m:>3} {att:>14.4f} {tot0:>18.4f} {dstr:>16} {1/(m+1):>16.4f}")
    print("For labelled base with free oracle, E=1/(m+1): m=4 -> n^0.2,")
    print("m=5 -> n^1/6; generic balanced MITM without oracle stays n^1/2.")


if __name__ == "__main__":
    main()
