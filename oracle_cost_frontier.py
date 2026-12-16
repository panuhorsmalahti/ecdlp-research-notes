#!/usr/bin/env python3
"""
Oracle-cost thresholds for Semaev index calculus with factor base size
B = n^beta and a bounded-decomposition oracle of per-target cost D = n^delta.

Let m = number of summands in a relation, unlabelled factor base.

  success prob per target = min(1, B^m / n) = n^(-max(0, 1-m*beta))
  need ~B relations, so target attempts >= B, and if success prob<1
  attempts = B * n^(1-m*beta) = n^(1-(m-1)*beta)
  relation collection exponent = max(beta, 1-(m-1)*beta) + delta
  linear algebra exponent     = 2*beta

Optimized rare-decomposition beta:
  for delta <= 1/m: beta=(1+delta)/(m+1),
      E(delta)=2*(1+delta)/(m+1)
  for delta >= 1/m: beta=1/m,
      E(delta)=1/m + delta
This is continuous at delta=1/m, where E=2/m.

At fixed beta=1/m (constant decomposition probability, Kaarelson convention):
  E(delta)=2/m + delta.
At fixed beta=1/(m+1):
  E(delta)=2/(m+1)+delta.
"""

from __future__ import annotations


def opt_exp(m: int, delta: float) -> float:
    if delta <= 1.0 / m:
        return 2.0 * (1.0 + delta) / (m + 1.0)
    return 1.0 / m + delta


def rho_threshold(m: int) -> float | None:
    # Find largest delta such that opt_exp(m, delta) < 0.5.
    # First branch reaches 0.5 at delta=(m-1)/4; valid only if <=1/m.
    d1 = (m - 1.0) / 4.0
    if d1 <= 1.0 / m and d1 >= 0:
        return d1
    # second branch 1/m + delta < 0.5
    d2 = 0.5 - 1.0 / m
    if d2 >= 1.0 / m:
        return d2
    return None


def main():
    L = 256
    print("Semaev index-calculus oracle-cost thresholds (unlabelled factor base)")
    print("m = number of summands, B=n^beta, oracle per target D=n^delta")
    print("rho exponent = 0.5; entries are total-work exponents")
    print()

    print("Re-optimised beta (rare decomposition when delta<=1/m):")
    print(f"{'m':>2} {'exp_d=0':>9} {'delta<rho':>10} {'D<2^':>8} "
          f"{'exp_d=.05':>10} {'exp_d=.1':>9} {'fixed_b=1/m':>12} {'fixed_b=1/(m+1)':>16}")
    for m in range(3, 9):
        e0 = opt_exp(m, 0.0)
        dr = rho_threshold(m)
        dr_str = f"{dr:.4f}" if dr is not None else "never"
        db_str = f"{dr*L:.1f}" if dr is not None else "-"
        eb1 = 2.0 / m  # beta=1/m, delta=0
        eb2 = 2.0 / (m + 1)  # beta=1/(m+1), delta=0
        print(f"{m:>2} {e0:>9.4f} {dr_str:>10} {db_str:>8} "
              f"{opt_exp(m,0.05):>10.4f} {opt_exp(m,0.10):>9.4f} {eb1:>12.4f} {eb2:>16.4f}")

    print()
    print("Fixed-beta thresholds for total exponent < 0.5 (delta < 0.5 - base_exp):")
    print(f"{'m':>2} {'beta=1/m base':>14} {'delta<rho':>10} {'D<2^':>8} "
          f"{'beta=1/(m+1) base':>18} {'delta<rho':>10} {'D<2^':>8}")
    for m in range(3, 9):
        b1 = 2.0 / m
        d1 = 0.5 - b1
        b2 = 2.0 / (m + 1)
        d2 = 0.5 - b2
        print(f"{m:>2} {b1:>14.4f} {d1:>10.4f} {max(0,d1)*L:>8.1f} "
              f"{b2:>18.4f} {d2:>10.4f} {max(0,d2)*L:>8.1f}")

    print()
    print("Key consequences:")
    print("- m=4: even with free oracle (delta=0), best total exponent is 2/5=0.4;")
    print("  it can never reach n^(1/3). It beats rho in the optimized rare regime")
    print("  only if delta < 0.25 (D < 2^64 at 256 bits); at fixed beta=1/5")
    print("  (beta=1/(m+1)) the threshold is delta < 0.1 (D < 2^25.6).")
    print("- m=5: free oracle gives exponent 1/3 -> n^(1/3); n^(1/3+o(1)) requires")
    print("  delta=o(1). Optimized threshold to beat rho is delta<0.3 (D<2^76.8);")
    print("  at fixed beta=1/6 (1/(m+1)) it is delta<1/6 (D<2^42.7); at fixed")
    print("  beta=1/5 (1/m) it is delta<0.1 (D<2^25.6).")
    print("- Kaarelson's m=6 with B=p^(1/6) is the fixed beta=1/m convention:")
    print("  base exponent 2/6=1/3, i.e. it uses 6 summands at constant yield;")
    print("  the same convention with m=7 gives 2/7, m=8 gives 1/4, etc. The")
    print("  optimized-rare convention labels m=5 (B=n^(1/6)) as the n^(1/3) case.")


if __name__ == "__main__":
    main()
