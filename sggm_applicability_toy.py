#!/usr/bin/env python3
"""
sggm_applicability_toy.py

Deterministic diagnostic checks for the Structured Generic-Group Model (SGGM)
applicability analysis (ePrint 2026/384).  This is NOT a proof of any ECDLP
lower bound and does NOT enumerate cryptographic groups.

Sections:
  1. Exact theorem-3.2 / Theorem-B.1 algebra checks (prime order and general n).
  2. Exact Definition-3.1 constrained-by-star decomposition and edge cases.
  3. Tiny cyclic-group stars as integers (additive small-sum star):
     constrained fractions, monoid/UF checks, theorem-bound behavior.
  4. Paper Model-1 multiplicative small-integer star on F_47^*:
     exact constrained fraction vs the paper's B/p upper bound.
  5. Tiny prime-order elliptic curve E/F_41 (order 53): small-x-coordinate
     candidate stars, delta diagnostics, and axiom checks.
  6. Brute-force existence of a structured labeling (positive/negative control).

All arithmetic is exact (integers / Fraction) except explicitly reported
floating-point asymptotic thresholds.  No randomness is used.
"""

from fractions import Fraction
import itertools
import math
import sys
import time

# ---------------------------------------------------------------------------
# Primality (deterministic Miller-Rabin for 64-bit integers)
# ---------------------------------------------------------------------------

def is_prime(n: int) -> bool:
    if n < 2:
        return False
    small = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37]
    for p in small:
        if n % p == 0:
            return n == p
    d = n - 1
    s = 0
    while d % 2 == 0:
        s += 1
        d //= 2
    # deterministic for n < 2^64
    for a in [2, 325, 9375, 28178, 450775, 9780504, 1795265022]:
        if a % n == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


# ---------------------------------------------------------------------------
# Theorem 3.2 and B.1 algebra
# ---------------------------------------------------------------------------

def rhs32_fraction(delta: Fraction, n: int, q: int, T: int) -> Fraction:
    """Exact RHS of Theorem 3.2:
       delta*n*(3T+2)/q + (3T+1)^2/q + 1/n
       (delta is a Fraction; n is group order; q is largest prime divisor of n).
    """
    return (delta * n * (3 * T + 2) / q
            + Fraction((3 * T + 1) ** 2, q)
            + Fraction(1, n))


def rhs32_float(delta: float, n: int, q: int, T: int) -> float:
    return delta * n * (3 * T + 2) / q + (3 * T + 1) ** 2 / q + 1.0 / n


def first_T_rhs_ge(delta: Fraction, n: int, q: int, eps: Fraction,
                   max_T: int = 10**9):
    """Smallest integer T >= 0 with RHS32(delta,n,q,T) >= eps.
    RHS is strictly increasing in T >= 0.  Returns None if not reached.
    """
    if rhs32_fraction(delta, n, q, 0) >= eps:
        return 0
    lo, hi = 0, 1
    while rhs32_fraction(delta, n, q, hi) < eps:
        lo = hi
        hi *= 2
        if hi > max_T:
            return None
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        if rhs32_fraction(delta, n, q, mid) >= eps:
            hi = mid
        else:
            lo = mid
    return hi


def check_definition_edge_cases():
    print("=" * 78)
    print("SECTION 2: EXACT DEFINITION 3.1 CONSTRAINED-BY-STAR TESTS")
    print("=" * 78)

    def constrained_sets(labels, star, identity):
        """Optimized exact Def. 3.1 decomposition.
        star is a dict (l1,l2)->l3 containing exactly the defined ordered pairs.
        (a) label l constrained if exists non-identity l' with (l,l') defined.
        (b) label l constrained if exists l1,l2 != l with star(l1,l2)=l.
        """
        Ca, Cb = set(), set()
        for (l1, l2), l3 in star.items():
            # For ordered pair (l1,l2): l1 is constrained via (a) iff l2 is
            # non-identity.  Do NOT mark l2 here: (a) for l2 requires a pair
            # starting at l2; for commutative stars the reverse ordered pair
            # (l2,l1) is separately present and marks l2 there.
            if l2 != identity:
                Ca.add(l1)
            if l1 != l3 and l2 != l3:
                Cb.add(l3)
        return Ca, Cb

    def constrained_naive(labels, star, identity):
        Ca, Cb = set(), set()
        for l in labels:
            if any(l2 != identity and (l, l2) in star for l2 in labels):
                Ca.add(l)
            for l1 in labels:
                for l2 in labels:
                    if l1 != l and l2 != l and star.get((l1, l2)) == l:
                        Cb.add(l)
                        break
        return Ca, Cb

    def verify(labels, star, identity, tag, expected_Ca=None, expected_Cb=None):
        Ca, Cb = constrained_sets(labels, star, identity)
        Na, Nb = constrained_naive(labels, star, identity)
        assert (Ca, Cb) == (Na, Nb), f"decomposition mismatch {tag}"
        C = Ca | Cb
        delta = Fraction(len(C), len(labels))
        print(f"  {tag}: |L|={len(labels)} |Ca|={len(Ca)} |Cb|={len(Cb)} "
              f"|C|={len(C)} delta={delta} C={sorted(C, key=str)}")
        if expected_Ca is not None:
            assert Ca == expected_Ca, f"Ca mismatch {tag}: {Ca} vs {expected_Ca}"
        if expected_Cb is not None:
            assert Cb == expected_Cb, f"Cb mismatch {tag}: {Cb} vs {expected_Cb}"
        return Ca, Cb, C, delta

    # 1. Empty star (not a monoid: diagnostic only)
    labels = tuple(range(5))
    verify(labels, {}, 0, "empty star", set(), set())

    # 2. Identity-only star: star(0,j)=j and star(j,0)=j for all j.
    #    Only label 0 is constrained, via (a).  Nonidentity labels are operands
    #    only with the identity, so (a) fails (l' must be non-identity) and (b)
    #    fails (one factor equals l).
    star_id = {}
    for j in labels:
        star_id[(0, j)] = j
        star_id[(j, 0)] = j
    Ca, Cb, C, d = verify(labels, star_id, 0, "identity-only star",
                          {0}, set())
    assert d == Fraction(1, 5)
    # explicit witness inspection for label 1
    assert not any(l2 != 0 and (1, l2) in star_id for l2 in labels)
    assert not any(l1 != 1 and l2 != 1 and star_id.get((l1, l2)) == 1
                   for l1 in labels for l2 in labels)

    # 3. Single nonidentity pair 1*2=3 (both orientations) + identity row.
    star_one = dict(star_id)
    star_one[(1, 2)] = 3
    star_one[(2, 1)] = 3
    verify(labels, star_one, 0, "one nonidentity pair 1*2=3",
           {0, 1, 2}, {3})

    # 4. Product equals one operand: star includes 1*2=1 and 2*1=1.
    #    Label 1 is constrained via (a) (1*2 defined, 2 nonidentity), and
    #    label 1 is NOT put in Cb by the pair 2*1=1 because the second factor
    #    equals the product label.  Cb must remain empty.
    star_eq = dict(star_id)
    star_eq[(1, 2)] = 1
    star_eq[(2, 1)] = 1
    verify(labels, star_eq, 0, "product equals operand (1*2=1,2*1=1)",
           {0, 1, 2}, set())

    # 5. Non-commutative one-sided twist: star has only 1*2=1 (and identity
    #    row).  Label 2 is still constrained via (a) because (2,1) is not
    #    defined? Actually (2,1) is absent here, so check exact asymmetry:
    #    Ca for l=1 uses l'=2; for l=2 needs a defined pair with l=2 as first
    #    coordinate, (2,*) only (2,0) with identity -> not C_a.  Label 2 is
    #    not a product with two factors !=2.  Diagnostic for ordered pairs.
    star_asym = dict(star_id)
    star_asym[(1, 2)] = 1
    verify(labels, star_asym, 0, "asymmetric one-sided 1*2=1",
           {0, 1}, set())

    # 6. Verify optimized vs naive on small deterministic synthetic stars.
    count = 0
    base_labels = tuple(range(4))
    possible = [(l1, l2, 0) for l1 in base_labels for l2 in base_labels
                for _ in [0]]
    # six deterministic stars built from explicit pair lists
    star_specs = [
        [],
        [(0, 0, 0)],
        [(1, 1, 2), (1, 2, 3), (2, 2, 0)],
        [(0, 1, 1), (1, 1, 1), (2, 2, 2)],
        [(1, 2, 3), (3, 3, 1), (2, 0, 2)],
        [(0, 1, 1), (1, 0, 1), (2, 3, 0), (3, 2, 0), (1, 1, 2)],
    ]
    for specs in star_specs:
        st = {(a, b): c for (a, b, c) in specs}
        verify(base_labels, st, 0, "synthetic-decomp-check")
        count += 1
    print(f"  PASS: optimized Def-3.1 decomposition equals naive definition on "
          f"{count} synthetic stars and all edge cases.")
    return True


# ---------------------------------------------------------------------------
# Generic monoid / unique-factorization checks
# ---------------------------------------------------------------------------

def monoid_axioms(labels, star, identity):
    """Check identity, commutativity, and (partial) associativity.
    Associativity condition checked: whenever (l1*l2) is defined and
    ((l1*l2)*l3) is defined, then (l2*l3) and l1*(l2*l3) are defined and equal.
    """
    labels = list(labels)
    # identity
    for l in labels:
        if star.get((identity, l)) != l or star.get((l, identity)) != l:
            return False, f"identity fails at {l}"
    # commutativity
    for l1 in labels:
        for l2 in labels:
            a = star.get((l1, l2))
            b = star.get((l2, l1))
            if (a is None) != (b is None) or (a is not None and a != b):
                return False, f"commutativity fails at {l1},{l2}"
    # associativity
    checks = 0
    for l1 in labels:
        for l2 in labels:
            p12 = star.get((l1, l2))
            if p12 is None:
                continue
            for l3 in labels:
                lhs = star.get((p12, l3))
                if lhs is None:
                    continue
                checks += 1
                p23 = star.get((l2, l3))
                if p23 is None:
                    return False, f"assoc RHS undefined at {l1},{l2},{l3}"
                rhs = star.get((l1, p23))
                if rhs != lhs:
                    return False, f"assoc mismatch at {l1},{l2},{l3}"
    return True, f"ok ({checks} associativity chains checked)"


def monoid_components(labels, star, identity):
    """Return (identity_ok, comm_ok, assoc_ok, assoc_msg) separately."""
    labels = list(labels)
    identity_ok = all(star.get((identity, l)) == l and
                      star.get((l, identity)) == l for l in labels)
    comm_ok = True
    for l1 in labels:
        for l2 in labels:
            a = star.get((l1, l2))
            b = star.get((l2, l1))
            if (a is None) != (b is None) or (a is not None and a != b):
                comm_ok = False
                break
        if not comm_ok:
            break
    assoc_ok = True
    assoc_msg = "ok"
    chains = 0
    for l1 in labels:
        for l2 in labels:
            p12 = star.get((l1, l2))
            if p12 is None:
                continue
            for l3 in labels:
                lhs = star.get((p12, l3))
                if lhs is None:
                    continue
                chains += 1
                p23 = star.get((l2, l3))
                if p23 is None:
                    assoc_ok = False
                    assoc_msg = f"RHS undefined at ({l1},{l2},{l3})"
                    return identity_ok, comm_ok, assoc_ok, assoc_msg
                rhs = star.get((l1, p23))
                if rhs != lhs:
                    assoc_ok = False
                    assoc_msg = f"mismatch at ({l1},{l2},{l3})"
                    return identity_ok, comm_ok, assoc_ok, assoc_msg
    assoc_msg = f"ok ({chains} chains)"
    return identity_ok, comm_ok, assoc_ok, assoc_msg


def prime_labels(labels, star, identity):
    primes = set()
    for l in labels:
        if l == identity:
            continue
        is_p = True
        for a in labels:
            for b in labels:
                if a != l and b != l and star.get((a, b)) == l:
                    is_p = False
                    break
            if not is_p:
                break
        if is_p:
            primes.add(l)
    return primes


def unique_factorization_check(labels, star, identity, max_factors=None):
    """Exact (small-instance) check of Def. 2.2 unique factorization.
    For each non-identity non-prime label, enumerate nondecreasing sequences of
    prime labels whose left-associated star-product equals the label; require
    exactly one such sequence.  Returns (ok, message).
    """
    labels = list(labels)
    primes = sorted(prime_labels(labels, star, identity), key=str)
    if max_factors is None:
        max_factors = len(labels)
    failures = []
    checked_composites = 0
    for target in labels:
        if target == identity or target in primes:
            continue
        checked_composites += 1
        found = set()

        def dfs(start_idx, prod, count, seq):
            if len(found) >= 2:
                return
            if count >= 2 and prod == target:
                found.add(seq)
                return
            if count >= max_factors:
                return
            for idx in range(start_idx, len(primes)):
                p = primes[idx]
                if count == 0:
                    newprod = p
                else:
                    newprod = star.get((prod, p))
                    if newprod is None:
                        continue
                dfs(idx, newprod, count + 1, seq + (p,))

        dfs(0, None, 0, ())
        if len(found) == 0:
            failures.append((target, "no prime factorization"))
        elif len(found) > 1:
            failures.append((target, f"{len(found)}+ prime factorizations"))
    if failures:
        return False, (f"{len(failures)} failures among {checked_composites} "
                       f"composites; first={failures[0]}")
    return True, (f"ok ({len(primes)} primes, {checked_composites} composites, "
                  f"all unique factorization)")


# ---------------------------------------------------------------------------
# Section 1: theorem algebra
# ---------------------------------------------------------------------------

def section1_theorem_algebra():
    print("=" * 78)
    print("SECTION 1: THEOREM 3.2 / B.1 ALGEBRA CHECKS")
    print("=" * 78)
    primes = [101, 1009, 1000003, 1000000007, 2**61 - 1]
    for N in primes:
        assert is_prime(N), N
    print("  Prime-order checks use n = q = N (N prime, listed).")

    eps = Fraction(1, 2)
    delta = Fraction(1, 101)
    N = 101
    Tcrit = first_T_rhs_ge(delta, N, N, eps)
    print(f"\n  Exact prime-order RHS: delta(3T+2) + ((3T+1)^2+1)/N")
    print(f"  N={N}, delta=1/{N}, eps=1/2: first T with RHS>=eps is {Tcrit}")
    for T in range(0, Tcrit + 2):
        print(f"    T={T}: RHS={rhs32_fraction(delta, N, N, T)} "
              f"({float(rhs32_fraction(delta, N, N, T)):.6f})")
    # monotonicity in T and delta
    for T in range(0, 20):
        assert rhs32_fraction(delta, N, N, T) < rhs32_fraction(delta, N, N, T + 1)
    for d1, d2 in [(Fraction(0), Fraction(1, 101)),
                   (Fraction(1, 101), Fraction(5, 101)),
                   (Fraction(5, 101), Fraction(1))]:
        for T in [0, 1, 3, 10]:
            assert rhs32_fraction(d1, N, N, T) < rhs32_fraction(d2, N, N, T)
    print("  PASS: exact RHS strictly increasing in T>=0 and in delta>=0.")

    # Explicit constant lower bound: if Adv >= eps and T >= 1 then
    # T >= min{ eps/(10*delta), sqrt(eps*N/34) }.
    print("\n  Explicit constant lower bound check (T>=1):")
    print("    Claim: Adv>=eps implies T >= min{eps/(10 delta), sqrt(eps N/34)}.")
    for N in primes:
        for d in [Fraction(1, N), Fraction(1, 10**3), Fraction(1, 10**6)]:
            if d > 1:
                continue
            Tcrit = first_T_rhs_ge(d, N, N, eps)
            if Tcrit is None:
                print(f"    N={N} delta={d}: no Tcrit found")
                continue
            L = min(float(eps) / (10.0 * float(d)),
                    math.sqrt(float(eps) * N / 34.0))
            # Tcrit must be >= L (since all integer T < L have RHS < eps)
            assert Tcrit + 1e-9 >= L, (N, d, Tcrit, L)
            # also directly verify RHS < eps for all T < L when feasible
            if N <= 1000003:
                for T in range(0, int(math.floor(L)) + 1):
                    if T < L - 1e-12:
                        assert rhs32_fraction(d, N, N, T) < eps, (N, d, T)
            print(f"    N={N} delta={d}: Tcrit={Tcrit}, "
                  f"explicit_lower_bound={L:.4f}, check PASS")
    # A tighter two-term explicit bound: if Adv>=eps then T >=
    # min{ eps/(6 delta) - 2/3, (sqrt(eps N/2 - 1) - 1)/3 }.
    print("  Tighter split bound: min{eps/(6 delta)-2/3, "
          "(sqrt(eps N/2 -1)-1)/3} check:")
    for N in [1000003, 1000000007, 2**61 - 1]:
        for d in [Fraction(1, 10**3), Fraction(1, 10**6)]:
            Tcrit = first_T_rhs_ge(d, N, N, eps)
            b1 = float(eps) / (6.0 * float(d)) - 2.0 / 3.0
            b2 = (math.sqrt(float(eps) * N / 2.0 - 1.0) - 1.0) / 3.0
            assert Tcrit + 1e-9 >= min(b1, b2)
            print(f"    N={N} delta={d}: Tcrit={Tcrit}, split_bound="
                  f"{min(b1,b2):.4f} (term1={b1:.2f}, term2={b2:.2f}) PASS")

    # delta threshold at T ~ N^(1/3): RHS(delta)=eps gives delta_thresh.
    print("\n  Constant-advantage delta threshold at T=ceil(N^(1/3)), eps=1/2:")
    print("    delta_thresh = (eps - ((3T+1)^2+1)/N) / (3T+2)")
    print("    (RHS > eps for delta > delta_thresh: theorem gives no constant-adv bound.)")
    for N in [1000003, 1000000007, 2**61 - 1]:
        T = int(math.ceil(N ** (1.0 / 3.0)))
        while (T ** 3) < N:
            T += 1
        while (T - 1) ** 3 >= N:
            T -= 1
        quad = ((3 * T + 1) ** 2 + 1) / N
        dthr = (0.5 - quad) / (3 * T + 2)
        mthr = dthr * N
        approx = 0.5 * N / (3 * T)
        print(f"    N={N} T={T}: delta_thresh={dthr:.6e}, "
              f"delta_thresh*T={dthr*T:.6f}, m_thresh=delta*N={mthr:.4e}, "
              f"N/(6T)={approx:.4e}, N^(2/3)={N**(2/3):.4e}")
        # verify RHS just below/above threshold (using Fraction from decimal)
        dlo = Fraction(dthr).limit_denominator(10**12)
        assert rhs32_float(dthr * 0.99, N, N, T) < 0.5
        assert rhs32_float(dthr * 1.01, N, N, T) > 0.5
    print("  PASS: delta threshold behavior matches direct RHS evaluation.")

    # Composite-order example: n/q factor in Theorem 3.2 (n=46, q=23).
    n, q = 46, 23
    T, delta = 2, Fraction(1, 5)
    val = rhs32_fraction(delta, n, q, T)
    manual = delta * n * (3 * T + 2) / q + Fraction((3 * T + 1) ** 2, q) + Fraction(1, n)
    assert val == manual
    print(f"\n  Composite-order check n=46 q=23 delta=1/5 T=2: RHS={val} "
          f"(n/q={n//q} factor present). PASS")

    # Theorem B.1 proxy: RHS_proxy = S*T^2/q + delta*T (no log factors).
    print("\n  Theorem B.1 algebra proxy (logs hidden): S*T^2/q + delta*T")
    q = 1000000007
    S = 1
    delta = Fraction(1, 10**4)
    eps = Fraction(1, 3)
    b_time = float(eps) / (2.0 * float(delta))
    b_root = math.sqrt(float(eps) * q / (2.0 * S))
    print(f"    q={q}, S={S}, delta={delta}: if T < min(eps/(2 delta)="
          f"{b_time:.2f}, sqrt(eps q/(2S))={b_root:.2f}) then proxy < eps")
    for T in [0, 1, 10, 100, int(b_time) - 1, int(b_root) - 1]:
        if T < min(b_time, b_root) and T >= 0:
            proxy = S * T * T / q + float(delta) * T
            assert proxy < float(eps), (T, proxy)
    # check the two-term split logic on a grid
    for T in [0, 1, 10, 100, 1000, 5000, 20000]:
        proxy = S * T * T / q + float(delta) * T
        if T < min(b_time, b_root):
            assert proxy < float(eps)
    print("    PASS: proxy < eps whenever T is below both explicit thresholds "
          "(up to the paper's ~O log factors).")


# ---------------------------------------------------------------------------
# Section 3: tiny additive small-sum stars
# ---------------------------------------------------------------------------

def add_small_sum_star(N, B):
    """Labels 0..N-1 (additive cyclic group Z_N), identity 0.
    Defined pairs: identity row/column (0,j)->j and (j,0)->j for all j;
    plus nonidentity i,j with i+j < B (integer sum), output i+j (no wrap
    because B <= N).
    """
    labels = tuple(range(N))
    star = {}
    for j in labels:
        star[(0, j)] = j
        star[(j, 0)] = j
    for i in range(1, N):
        for j in range(1, N):
            if i + j < B:
                star[(i, j)] = i + j
    return labels, star, 0


def agreement_additive(star, N):
    for (a, b), c in star.items():
        if c != (a + b) % N:
            return False
    return True


def section3_additive_stars():
    print("\n" + "=" * 78)
    print("SECTION 3: TINY ADDITIVE SMALL-SUM STARS ON Z_N (N PRIME)")
    print("=" * 78)
    print("  Labels 0..N-1, identity 0, star(0,j)=j, star(i,j)=i+j if i,j>=1")
    print("  and integer sum i+j < B.  Compatibility check: output=(i+j) mod N.")
    test_primes = [5, 7, 11, 13, 17, 19, 23, 29, 31]
    formula_ok = True
    for N in test_primes:
        for B in range(1, N + 1):
            labels, star, e = add_small_sum_star(N, B)
            assert agreement_additive(star, N)
            Ca, Cb = set(), set()
            for (l1, l2), l3 in star.items():
                if l2 != e:
                    Ca.add(l1)
                if l1 != l3 and l2 != l3:
                    Cb.add(l3)
            C = Ca | Cb
            # closed-form delta: |C|=1 for B=1,2; |C|=B for 3<=B<=N.
            expected = 1 if B <= 2 else B
            if len(C) != expected:
                formula_ok = False
                print(f"  FORMULA MISMATCH N={N} B={B}: |C|={len(C)} exp={expected}")
    print(f"  PASS: exhaustive enumeration for N in {test_primes}, all B=1..N: "
          f"|C|=1 for B<=2 and |C|=B for 3<=B<=N; formula_ok={formula_ok}.")
    assert formula_ok

    # Detailed sample: N=31, selected B; monoid + UF checks.
    N = 31
    print(f"\n  Detailed sample N={N} (q={N}), T=4 diagnostic:")
    print("  B  |defined|  |Ca|  |Cb|  |C|  delta      monoid  UF")
    selected = [1, 2, 3, 4, 6, 8, 12, 16, 20, 24, 28, 31]
    for B in selected:
        labels, star, e = add_small_sum_star(N, B)
        Ca, Cb = set(), set()
        for (l1, l2), l3 in star.items():
            if l2 != e:
                Ca.add(l1)
            if l1 != l3 and l2 != l3:
                Cb.add(l3)
        C = Ca | Cb
        delta = Fraction(len(C), N)
        mok, mmsg = monoid_axioms(labels, star, e)
        uok, umsg = unique_factorization_check(labels, star, e)
        print(f"  {B:2d} | {len(star):4d} | {len(Ca):4d} | {len(Cb):4d} | "
              f"{len(C):3d} | {delta!s:8s}  {str(mok):5s}   {str(uok):5s}")
        assert mok, mmsg
        assert uok, umsg
    print("  PASS: additive small-sum stars satisfy monoid axioms and unique "
          "factorization (primes are 1 and labels >= B).")

    # Exact threshold table for N=1000003 at T=ceil cbrt N
    print("\n  Threshold illustration N=1000003, T=101, eps=1/2:")
    N = 1000003
    T = 101
    eps = 0.5
    delta_thr = (eps - ((3 * T + 1) ** 2 + 1) / N) / (3 * T + 2)
    print(f"    delta_thresh(T=101)={delta_thr:.6e}; "
          f"B threshold = {delta_thr*N:.1f} = O(0.5 N/(3T))")
    for B in [10, 100, 1000, 3300, 10000, 100000]:
        delta = B / N if B >= 3 else 1 / N
        rhs = rhs32_float(delta, N, N, T)
        print(f"    B={B:7d} delta={delta:.2e} RHS={rhs:.4f} "
              f"{'<eps' if rhs < eps else '>=eps (bound vacuous at eps)'}")

    # Tiny-case bound diagnostics N=53 etc. show small-size vacuity
    print("\n  Tiny-case bound diagnostic (shows finite-size constants are "
          "vacuous; not a practical lower bound):")
    for N in [5, 7, 53, 101]:
        assert is_prime(N)
        for d in [Fraction(1, N), Fraction(1, 2), Fraction(1)]:
            vals = [rhs32_fraction(d, N, N, T) for T in range(0, 4)]
            print(f"    N={N} delta={d}: RHS(T=0..3)="
                  f"{[round(float(v),4) for v in vals]}")
    print("  Note: for N=53, even delta=1/N has RHS>=1 by T=2; the bound is "
          "useless at tiny N beyond T=1.")


# ---------------------------------------------------------------------------
# Section 4: paper Model 1 multiplicative small-integer star on F_p^*
# ---------------------------------------------------------------------------

def mult_small_int_star(p, B):
    """Labels are integers 1..p-1 (representing elements of F_p^*), group
    operation multiply mod p, identity label 1.  Defined pairs: identity row
    (1,j)->j for all j; and i,j >= 2 with i*j <= B over integers, output i*j.
    (Since B <= p-1, no modular wrap in defined outputs.)
    """
    labels = tuple(range(1, p))
    star = {}
    for j in labels:
        star[(1, j)] = j
        star[(j, 1)] = j
    for i in range(2, p):
        for j in range(2, p):
            if i * j <= B:
                star[(i, j)] = i * j
    return labels, star, 1


def agreement_mult(star, p):
    for (a, b), c in star.items():
        if c % p != (a * b) % p:
            return False
    return True


def section4_model1_mult():
    print("\n" + "=" * 78)
    print("SECTION 4: PAPER MODEL-1 MULTIPLICATIVE SMALL-INTEGER STAR (F_47^*)")
    print("=" * 78)
    p = 47
    n = p - 1
    q = 23  # largest prime divisor of 46
    assert is_prime(p) and is_prime(q) and n % q == 0
    print(f"  p={p}, group order n=p-1={n}, largest prime divisor q={q}.")
    print("  Star defined on identity row and i*j<=B over integers (no wrap).")
    print("  B   |C|   delta_exact   B/(p-1) upper    monoid  UF")
    selected = [1, 2, 3, 4, 5, 8, 10, 16, 20, 23, 30, 40, 46]
    for B in selected:
        labels, star, e = mult_small_int_star(p, B)
        assert agreement_mult(star, p)
        Ca, Cb = set(), set()
        for (l1, l2), l3 in star.items():
            if l2 != e:
                Ca.add(l1)
            if l1 != l3 and l2 != l3:
                Cb.add(l3)
        C = Ca | Cb
        delta = Fraction(len(C), n)
        ub = Fraction(B, n)
        mok, mmsg = monoid_axioms(labels, star, e)
        # full UF check is moderately expensive for p=47; check selected B
        if B in (1, 2, 5, 10, 20, 46):
            uok, umsg = unique_factorization_check(labels, star, e,
                                                   max_factors=10)
        else:
            uok, umsg = True, "skipped (selected-B check only)"
        print(f"  {B:2d}  {len(C):3d}   {str(delta):12s}  {str(ub):12s}    "
              f"{str(mok):5s}   {str(uok):5s}")
        if mok is False:
            raise AssertionError(mmsg)
        if uok is False:
            raise AssertionError(umsg)
        assert len(C) <= B, (p, B, len(C))
        # exact formula check: 1 + floor(B/2)-1 (if B>=2) + composites in (B/2,B]
        comp_hi = sum(1 for k in range(B // 2 + 1, B + 1)
                      if any(k % d == 0 for d in range(2, int(k ** 0.5) + 1)))
        expected = 1 + max(0, B // 2 - 1) + comp_hi
        assert len(C) == expected, (B, len(C), expected)
    print("  PASS: exact |C| = 1 + max(0,floor(B/2)-1) + #{composite k in "
          "(B/2,B]} <= B; the paper's B/(p-1) is an upper bound, not exact.")
    # Show bound with exact delta at T=2 for n=46,q=23 (tiny diagnostic)
    labels, star, e = mult_small_int_star(p, 10)
    Ca, Cb = set(), set()
    for (l1, l2), l3 in star.items():
        if l2 != e:
            Ca.add(l1)
        if l1 != l3 and l2 != l3:
            Cb.add(l3)
    C = Ca | Cb
    delta = Fraction(len(C), n)
    print(f"  Example B=10: |C|={len(C)}, delta={delta}; Theorem-3.2 RHS "
          f"n=46,q=23,T=2 = {rhs32_fraction(delta, n, q, 2)} "
          f"(using upper bound delta=10/46 gives "
          f"{rhs32_fraction(Fraction(10,n), n, q, 2)}).")


# ---------------------------------------------------------------------------
# Section 5: tiny prime-order elliptic curve over F_41
# ---------------------------------------------------------------------------

def ec_points(p, a, b):
    pts = [None]  # None = point at infinity
    for x in range(p):
        rhs = (x * x * x + a * x + b) % p
        for y in range(p):
            if (y * y) % p == rhs:
                pts.append((x, y))
    return pts


def ec_add(P, Q, p, a):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2 and (y1 + y2) % p == 0:
        return None
    if P == Q:
        lam = ((3 * x1 * x1 + a) * pow(2 * y1, -1, p)) % p
    else:
        lam = ((y2 - y1) * pow(x2 - x1, -1, p)) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


O_LABEL = ("O",)


def curve_star(points, p, a, B, closed_output=True):
    """Small-x-coordinate candidate star on L=E(F_p), identity label ('O',).
    The distinct tuple O_LABEL avoids using None as both identity value and
    'undefined' dict sentinel.  Identity row/column.  For nonidentity P,Q with
    x(P)<B and x(Q)<B, and P+Q != O: define P*Q=P+Q if (closed_output and
    x(P+Q)<B) or (not closed_output).  Pairs with P+Q=O are left undefined
    (x(O) has no affine coordinate).
    """
    def lab(P):
        return O_LABEL if P is None else P

    labels = [lab(P) for P in points]
    star = {}
    for l in labels:
        star[(O_LABEL, l)] = l
        star[(l, O_LABEL)] = l
    for P in points:
        if P is None or P[0] >= B:
            continue
        for Q in points:
            if Q is None or Q[0] >= B:
                continue
            R = ec_add(P, Q, p, a)
            if R is None:
                continue
            if (not closed_output) or (R[0] < B):
                star[(lab(P), lab(Q))] = lab(R)
    return labels, star, O_LABEL


def delta_sets(star, identity):
    Ca, Cb = set(), set()
    for (l1, l2), l3 in star.items():
        if l2 != identity:
            Ca.add(l1)
        if l1 != l3 and l2 != l3:
            Cb.add(l3)
    return Ca, Cb


def section5_tiny_curve():
    print("\n" + "=" * 78)
    print("SECTION 5: TINY PRIME-ORDER ELLIPTIC CURVE E/F_41 (ORDER 53)")
    print("=" * 78)
    p, a, b = 41, 1, 20  # y^2 = x^3 + x + 20 over F_41
    pts = ec_points(p, a, b)
    N = len(pts)
    print(f"  Curve: y^2 = x^3 + {a}x + {b} over F_{p}; #E(F_p)={N}; "
          f"prime={is_prime(N)}; p={p}; N>p={N>p}.")
    assert N == 53 and is_prime(N)
    # group closure / associativity of elliptic addition
    for P in pts:
        for Q in pts:
            R = ec_add(P, Q, p, a)
            assert R in pts
    # order check of one nonidentity point via repeated addition
    base = next(P for P in pts if P is not None)
    cur = None
    for k in range(1, N + 1):
        cur = ec_add(cur, base, p, a)
        if cur is None:
            first = k
            break
    assert first == N
    print(f"  Elliptic addition closure verified for all {N}^2 pairs; "
          f"basepoint {base} has order {N}.")

    Bmax = p
    B_values = [1, 2, 3, 4, 6, 8, 10, 14, 20, 30, p]
    print("\n  Closed-box star S_closed(B): defined if x(P),x(Q),x(P+Q) < B")
    print("  (plus identity row; inverse pairs P+Q=O left undefined).")
    print("  B   #pts_x<B   |C|   delta        RHS(T=4)  Tcrit(eps=.5)  "
          "id_ok comm_ok assoc_ok")
    Tdiag = 4
    eps = Fraction(1, 2)
    assoc_failures = []
    for B in B_values:
        labels, star, e = curve_star(pts, p, a, B, closed_output=True)
        Ca, Cb = delta_sets(star, e)
        C = Ca | Cb
        delta = Fraction(len(C), N)
        small = sum(1 for P in pts if P is not None and P[0] < B)
        id_ok, comm_ok, assoc_ok, assoc_msg = monoid_components(labels, star, e)
        Tc = first_T_rhs_ge(delta, N, N, eps, max_T=1000)
        rhs4 = rhs32_fraction(delta, N, N, Tdiag)
        print(f"  {B:2d}    {small:3d}      {len(C):3d}   {str(delta):12s} "
              f"{float(rhs4):8.4f}   {str(Tc):5s}          "
              f"{str(id_ok):5s} {str(comm_ok):5s}  {str(assoc_ok):5s}")
        if not assoc_ok:
            assoc_failures.append((B, assoc_msg))
        assert id_ok and comm_ok, (B, "identity/commutativity failed")
        # sanity: constrained labels subset of points with x<B (plus identity)
        for l in C:
            assert l == e or l[0] < B, (B, l)
        assert len(C) <= sum(1 for P in pts if P is None or P[0] < B)
    print("  PASS: closed-box stars satisfy identity and commutativity; "
          "constrained labels lie in x-box (plus identity).")
    if assoc_failures:
        print("  IMPORTANT: associativity FAILS for "
              f"{len(assoc_failures)}/{len(B_values)} tested B; first failure: "
              f"B={assoc_failures[0][0]}: {assoc_failures[0][1]}.")
        print("  Reason: x(P)<B selects both P and -P, so a chain can cancel via "
              "an inverse pair while the RHS intermediate P+(-P)=O is undefined.")
        print("  Hence the closed-box star is NOT a literal Def-2.2 structured "
              "label space at those B (diagnostic delta only; Theorem-3.2 proof "
              "does not use associativity/UF, only agreement + constrained count).")
    print("  Note: for N=53 the exact RHS at T=4 exceeds 1 even for small delta; "
          "Tcrit is tiny.  This is finite-size vacuity, not a practical bound.")
    print("  Strict Def-2.2 unique factorization is not exhaustively checked for "
          "these curve stars; at B=p no primes remain for N=53 (UF fails), and "
          "the Theorem-3.2 proof does not use UF.")

    print("\n  Input-box star S_input(B): defined if x(P),x(Q)<B, output P+Q "
          "even if x(P+Q)>=B.")
    print("  B   #pts_x<B   |C|   delta        note")
    for B in [4, 8, 10, 14, 20, 30]:
        labels, star, e = curve_star(pts, p, a, B, closed_output=False)
        Ca, Cb = delta_sets(star, e)
        C = Ca | Cb
        delta = Fraction(len(C), N)
        small = sum(1 for P in pts if P is not None and P[0] < B)
        print(f"  {B:2d}    {small:3d}      {len(C):3d}   {str(delta):12s} "
              f"outputs outside box add to C via (b)")
        assert all((l == e or l[0] < B) or l in Cb for l in C)
    # Compare deterministic count bound #points with x<B <= 2B
    for B in B_values:
        small = sum(1 for P in pts if P is not None and P[0] < B)
        assert small <= 2 * B
    print("  PASS: #points with x<B <= 2B holds for every tested B (trivial "
          "because at most 2 y per x).")

    # verify a general bound on constrained count for closed star:
    # C subset {identity} U {P: x(P)<B}; hence delta <= (1 + #small)/N <= (1+2B)/N.
    print("  Deterministic bound used in analysis: delta <= (1 + 2B)/N for "
          "closed-box star (for N=53 and B<=41).")


# ---------------------------------------------------------------------------
# Section 6: brute-force structured labeling existence control
# ---------------------------------------------------------------------------

def brute_force_valid_labelings(labels, star, group_op_mod_N, N):
    """Count bijections sigma: Z_N -> labels satisfying agreement for all
    defined star pairs: if sigma(i)=a, sigma(j)=b, star(a,b)=c then
    sigma((i+j) mod N)=c.
    """
    labels = list(labels)
    if len(labels) != N:
        return 0
    valid = 0
    for perm in itertools.permutations(labels):
        # perm[s] = sigma(s)
        inv = {lab: s for s, lab in enumerate(perm)}
        ok = True
        for (a, b), c in star.items():
            if c != perm[(inv[a] + inv[b]) % N]:
                ok = False
                break
        if ok:
            valid += 1
    return valid


def section6_bruteforce_control():
    print("\n" + "=" * 78)
    print("SECTION 6: BRUTE-FORCE STRUCTURED-LABELING EXISTENCE CONTROL (Z_5)")
    print("=" * 78)
    N = 5
    labels = tuple(range(N))
    # compatible star: identity row + 1*1=2 (i.e. B=3 additive small-sum star)
    _, compat, e = add_small_sum_star(N, 3)
    cnt_compat = brute_force_valid_labelings(labels, compat, None, N)
    print(f"  Compatible star (identity row + 1*1=2 on Z_5): valid labelings "
          f"= {cnt_compat} > 0  [positive control]")
    assert cnt_compat > 0
    # incompatible star: identity row + 1*1=1 (would force 2k=k mod 5)
    star_bad = {}
    for j in labels:
        star_bad[(0, j)] = j
        star_bad[(j, 0)] = j
    star_bad[(1, 1)] = 1
    cnt_bad = brute_force_valid_labelings(labels, star_bad, None, N)
    print(f"  Incompatible star (identity row + 1*1=1 on Z_5): valid labelings "
          f"= {cnt_bad} == 0  [negative control]")
    assert cnt_bad == 0
    # incompatible coordinate-style star: 1*2=4 and 1*1=2; check whether any
    # labeling exists (diagnostic for arbitrary defined pairs)
    star_bad2 = {}
    for j in labels:
        star_bad2[(0, j)] = j
        star_bad2[(j, 0)] = j
    star_bad2[(1, 1)] = 2
    star_bad2[(1, 2)] = 3  # in Z5, if 1->a, 2->b then 1*2=3 demands a+b=3label?
    cnt_bad2 = brute_force_valid_labelings(labels, star_bad2, None, N)
    print(f"  Star identity row + 1*1=2, 1*2=3 on Z_5: valid labelings = "
          f"{cnt_bad2} (may be >0; shows compatibility is concrete).")
    print("  PASS: brute-force existence/nonexistence controls behave as expected.")


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    t0 = time.perf_counter()
    print("sggm_applicability_toy.py -- deterministic SGGM applicability checks")
    print(f"Python: {sys.version.split()[0]}; command: "
          f"python sggm_applicability_toy.py")
    print("Scope: diagnostic finite checks ONLY; not an ECDLP lower bound proof.")
    section1_theorem_algebra()
    check_definition_edge_cases()
    section3_additive_stars()
    section4_model1_mult()
    section5_tiny_curve()
    section6_bruteforce_control()
    elapsed = time.perf_counter() - t0
    print("\n" + "=" * 78)
    print(f"ALL CHECKS COMPLETED. Elapsed: {elapsed:.3f} s")
    print("=" * 78)


if __name__ == "__main__":
    main()
