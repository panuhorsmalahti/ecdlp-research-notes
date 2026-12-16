#!/usr/bin/env python3
"""
Cost model for prime-field elliptic-curve index calculus with Semaev
summation polynomials.  Shows exactly what a practical O(n^(1/3)) algorithm
would require and which ingredient is missing.

Model (heuristic, standard index calculus accounting):
  - factor base F of size B = n^beta;
  - decompose a random point into m factor-base points;
  - probability a random point decomposes is ~ B^m / n = n^(m*beta - 1);
  - need ~ B relations; with a decomposition test costing D_adds ~ n^delta
    per random point, relation-collection work is
        B * (n / B^m) * D_adds = n^(1 + beta + delta - m*beta);
  - sparse linear algebra on B unknowns costs ~ B^2 field ops = n^(2*beta);
  - total exponent = max(relation exponent, 2*beta).

For generic meet-in-the-middle decomposition:
  m=3: pair table B^2 built once, query B additions -> delta = beta;
       relation exponent 1+beta+beta-3beta=1-beta; balance 1-beta=2beta
       -> beta=1/3, total exponent 2/3.
  m=4 (2+2 MITM): pair table B^2, query B^2 -> delta=2*beta;
       relation exponent 1+beta+2beta-4beta=1-beta; balance with 2beta
       -> beta=1/3, total exponent 2/3.
  In general generic preprocessing/meet-in-the-middle cannot beat n^(1/2),
  and here lands at n^(2/3).

If a polynomial-time bounded point-decomposition algorithm existed (delta=0):
  balance 1 - (m-1)beta = 2beta  -> beta = 1/(m+1), total exponent 2/(m+1).
  m=3 -> 1/2, m=4 -> 2/5, m=5 -> 1/3  (first cube-root point).
"""


def main():
    print("Index-calculus exponent model for prime-field ECDLP")
    print("(relations: ~B, success prob ~B^m/n, sparse LA ~B^2)")
    print()
    print("Part A: generic meet-in-the-middle decomposition")
    for m, name in [(3, "m=3, pair-sum table (query B adds)"),
                    (4, "m=4, 2+2 pair-sum table (query B^2)")]:
        best = None
        # search beta in [0.05, 0.95]
        for k in range(50, 951):
            beta = k / 1000.0
            delta = beta if m == 3 else 2 * beta
            rel_exp = 1 + beta + delta - m * beta
            la_exp = 2 * beta
            total = max(rel_exp, la_exp)
            if best is None or total < best[0]:
                best = (total, beta, rel_exp, la_exp)
        total, beta, rel_exp, la_exp = best
        print(f"  {name}")
        print(f"    best beta={beta:.3f}, relation exp={rel_exp:.3f}, "
              f"LA exp={la_exp:.3f}, total=n^{total:.3f}  ({total:.3f})")
    print()
    print("Part B: hypothetical polynomial-time decomposition oracle (delta=0)")
    print(f"{'m':>2} {'deg S_(m+1)':>12} {'beta*':>7} {'exp':>7} "
          f"{'B=n^beta*':>12} {'Coppersmith univ. bound':>24}")
    for m in range(3, 11):
        beta = 1.0 / (m + 1)
        exp = 2.0 / (m + 1)
        deg = 2 ** (m - 1)  # degree of S_{m+1} in each variable
        # univariate Coppersmith (degree d) finds roots up to p^(1/d)
        print(f"{m:>2} {deg:>12} {beta:>7.3f} {exp:>7.3f} "
              f"{beta:>12.3f} {'p^(1/%d) = p^%.3f' % (deg, 1.0 / deg):>24}")
    print()
    print("Desired O(n^(1/3)) index calculus: m=5, B=n^(1/6) ~ p^(1/6),")
    print("S_6 has degree 16 in each variable, and we need bounded roots")
    print("x_i < p^(1/6).  Generic univariate Coppersmith only reaches")
    print("p^(1/16) for degree 16; multivariate bounded-root methods are worse.")
    print("This gap (fast bounded point decomposition over prime fields) is")
    print("the missing breakthrough; the toy implementation uses m=3 + MITM")
    print("and therefore measures n^(2/3), matching Part A.")
    print()
    print("Reference points:")
    print("  - Bernstein-Lange generic preprocessing: online n^(1/3),")
    print("    table n^(1/3) entries, precomputation n^(2/3) (non-uniform).")
    print("  - Generic precomputed-table BSGS (precomp_bsgs.py): online n^(1/3),")
    print("    memory/precomputation n^(2/3).")
    print("  - Recent subexponential ECDLP papers use tensor-network counting")
    print("    as the decomposition black box; their practical crossover is")
    print("    astronomically far beyond 256-bit curves (see RESEARCH_LOG.md).")


if __name__ == "__main__":
    main()
