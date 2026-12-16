#!/usr/bin/env python3
"""
Cost analysis of the rare-decomposition index-calculus wrapper (0xSufi,
Dec 2026) with currently implementable decomposition oracles.

Wrapper theorem (for m summands, factor base B=r^beta, rare regime beta<1/m):
  relation work exponent = 1 - (m-1)*beta + d
  sparse LA exponent     = 2*beta
  optimized beta* = (1+d)/(m+1), total exponent = 2(1+d)/(m+1),
  where a decomposition call costs D = r^(d+o(1)).

Only an oracle with d -> 0 (polynomial in log r) yields exponent 2/(m+1)
(m=4 -> 2/5, m=5 -> 1/3).  Implementable oracles built from materialized
factor bases have d>0 and do NOT reach 1/3:

  m=3, pair-sum MITM: beta=1/3, total exponent 2/3   (our toy solver)
  m=4, 2+2 MITM:      beta=1/3, total exponent 2/3
  m=4, full 4-sum table: beta=1/7, total exponent 4/7
"""


def best_generic(m, delta_fn):
    best = None
    for k in range(50, 951):
        beta = k / 1000.0
        d = delta_fn(beta)
        if beta >= 1.0 / m:
            # constant-coverage regime: relations ~ r^(d+1/m)
            tot = max(d + 1.0 / m, 2 * beta)
        else:
            tot = max(1 - (m - 1) * beta + d, 2 * beta)
        if best is None or tot < best[0]:
            best = (tot, beta, d)
    return best


def main():
    print("Rare-decomposition wrapper: what oracle cost is needed for n^(1/3)?")
    print(f"{'m':>2} {'beta*':>7} {'total exp':>10}  (oracle d=0, theoretical)")
    for m in range(3, 9):
        beta = 1.0 / (m + 1)
        print(f"{m:>2} {beta:>7.3f} {2.0/(m+1):>10.3f}")
    print()
    print("Implemented oracles (materialized factor bases / sum tables):")
    # m=3 pair-sum MITM: W ~ B^2 + r/B, balance at B=r^(1/3) -> r^(2/3)
    # m=4 2+2 MITM:     W ~ B^2 + r/B, minimized at boundary beta=1/4 -> r^(3/4)
    # m=4 full 4-sum table: W ~ B^4 + r/B^3 + B^2 -> beta=1/7 -> r^(4/7)
    cases = [
        ("m=3 pair-sum MITM: B^2 + r/B", 2.0/3.0, 1.0/3.0),
        ("m=4 2+2 MITM:     B^2 + r/B", 3.0/4.0, 0.25),
        ("m=4 full table:   B^4+r/B^3+B^2", 4.0/7.0, 1.0/7.0),
    ]
    for name, tot, beta in cases:
        print(f"  {name:40s}: beta={beta:.3f}, total=n^{tot:.3f} "
              f"({'WORSE' if tot >= 0.5 else 'better'} than sqrt n = n^0.5)")
    print()
    print("Conclusion: none of the implementable oracles gives n^(1/3). To reach")
    print("2/(m+1)=1/3 at m=5 (or 2/5 at m=4) one needs a decomposition oracle")
    print("with d=0, i.e. polynomial time in log r, for bounded Semaev systems.")
    print("That oracle is exactly the missing research breakthrough.")


if __name__ == "__main__":
    main()
