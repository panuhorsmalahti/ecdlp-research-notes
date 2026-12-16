#!/usr/bin/env python3
"""
Why the public Kaarelson/Anthropic p^o(1) counting-engine oracle cannot be
executed even at minimal parameters: exact base-case lower bounds and audit
of the available Lean/script artifacts.

From the Anthropic counting engine (Definition 2.3 / Algorithm 1) and
Kaarelson v2 Section 10 (Lemma 10.1, faster base case):

  K0 = 64
  Anthropic base case: e0 = 1/2, brute force over K0(K0-1)/2 edge strings
      log2 work = lambda * K0*(K0-1)/2 = 2016*lambda
  Kaarelson improved base case: eliminate along the line graph L(K_K0)
      tw = K0^2/4 - 1 = 1023? formula e0 = 1/4 + 1/(2*K0)
      log2 work = e0 * K0^2 * lambda = 1056*lambda
  with the smallest nonzero block size lambda = 1, the base case already
  costs at least 2^1056 operations.

No standalone executable counting engine or network evaluator was provided
in either Anthropic or Kaarelson repositories; Lean proves a noncomputable
Turing-machine construction, and the Python scripts only verify supplied
witnesses or brute-force decompositions.
"""

from __future__ import annotations

from fractions import Fraction


def main():
    K0 = 64
    print("Counting-engine execution audit (Anthropic/Kaarelson public artifacts)")
    print(f"K0 = {K0}")
    for lam in (1, 2):
        anth = lam * K0 * (K0 - 1) // 2
        e0 = Fraction(1, 4) + Fraction(1, 2 * K0)
        improved = lam * e0 * K0 * K0
        assert improved.denominator == 1
        print(f"lambda={lam}:")
        print(f"  Anthropic e0=1/2 brute force: log2 cost = {anth}")
        print(f"  Kaarelson e0=1/4+1/(2K0) line-graph base: e0={e0} "
              f"log2 cost = {int(improved)}")
        print(f"  total iterations at 10^9 ops/sec: > 10^{int(anth*0.30103/9)} decades"
              if False else f"  both are infeasible even for lambda={lam}")
    # Recurrence growth from Kaarelson Section 10: g_l = 3^{l+x0} K_l^8,
    # K_{l+1}=g_l^2; show a few levels of the cluster count.
    print()
    print("Cluster-recursion growth (even ignoring base-case cost):")
    K = K0
    for l in range(0, 4):
        g = 3 ** (l + 18) * K ** 8
        print(f"  level {l}: K={K.bit_length()} bits, g ~ 2^{g.bit_length()-1} clusters")
        if g.bit_length() > 10000:
            print("  ... exceeds number of bits in any practical instance")
            break
        K = g * g
    print()
    print("Lean audit (from public clones):")
    print("  - Kaarelson v2 L109_CountChallenge.lean leaves the count statement")
    print("    as `sorry`; countingRate_all proves a noncomputable machine.")
    print("  - bochum-crypto/subexponential-ecdl lean/README.md: 'Nothing to run.")
    print("    dlog and the networks it queries are noncomputable.'")
    print("  - Anthropic eth/README.md: 'purely asymptotic and says nothing about")
    print("    solving formulas in practice.'")
    print()
    print("Conclusion: the public p^o(1) counting-engine oracle is a proof-level")
    print("object, not an executable oracle; even its base case costs >= 2^1056")
    print("operations at lambda=1. It cannot be integrated as a runnable oracle")
    print("or executed on any toy curve in this environment.")


if __name__ == "__main__":
    main()
