#!/usr/bin/env python3
"""Independent deterministic verification of the point-pair cocycle-rank proposition.

Proposition (CODEX_NEXT_IDEAS_7.md Sec. 3.1):
For prime n and a normalized additive 2-cocycle c: Z/n x Z/n -> F_n,
if lambda = sum_i c(i,1) != 0 (mod n), then the matrix C_ij = c(i,j)
has rank n-1 over F_n.

This script checks, exhaustively for n = 2,3,5,7:
  * all normalized 2-cocycles (parameterized by g(i)=c(i,1), g(0)=0);
  * the full cocycle identity on all n^3 triples, normalization and symmetry;
  * the equivalence split <=> (lambda == 0);
  * rank n-1 for every nonsplit cocycle, and the split rank distribution;
  * rank n-1 of the ordinary (non-cyclic) column-difference matrix;
  * the exact scaled-carry + normalized-coboundary enumeration counts
    reported by Codex for n=2,3,5 (parameters (n-1)*n^(n-1)).

It also checks scope outside the prime hypothesis:
  * prime-power group order in the same characteristic (4,2), (8,2), (9,3);
  * composite m not a power of p: (4,3), (6,2), (6,3), (6,5);
including explicit counterexamples for (4,3) and (6,2).

No randomness; standard library + numpy (only for vectorized identity checks).
"""

import itertools
import sys
import time
import platform
from collections import Counter

import numpy as np

START = time.perf_counter()


def bytes_fmt(n):
    return f"{n:,}"


def inv_table(p):
    inv = [0] * p
    for a in range(1, p):
        inv[a] = pow(a, p - 2, p)
    return inv


def rank_mod(mat, p, inv):
    """Exact rank over F_p (p prime) by modular Gaussian elimination."""
    rows = [[x % p for x in row] for row in mat]
    nr = len(rows)
    if nr == 0:
        return 0
    nc = len(rows[0])
    if nc == 0:
        return 0
    r = 0
    for col in range(nc):
        piv = -1
        for i in range(r, nr):
            if rows[i][col]:
                piv = i
                break
        if piv < 0:
            continue
        if piv != r:
            rows[r], rows[piv] = rows[piv], rows[r]
        iv = inv[rows[r][col]]
        if iv != 1:
            rr = rows[r]
            rows[r] = [(x * iv) % p for x in rr]
        rr = rows[r]
        for i in range(r + 1, nr):
            f = rows[i][col]
            if f:
                ri = rows[i]
                rows[i] = [(ri[c] - f * rr[c]) % p for c in range(nc)]
        r += 1
        if r == nr:
            break
    return r


def build_c_from_g(g, p):
    """Build the unique normalized cocycle with c(i,1)=g(i), via the k=1 recurrence.

    c(i,j+1)-c(i,j) = g(i+j)-g(j),  c(i,0)=0,  indices mod n.
    """
    n = len(g)
    c = [[0] * n for _ in range(n)]
    for i in range(n):
        row = c[i]
        val = 0
        for j in range(1, n):
            val = (val + g[(i + j - 1) % n] - g[j - 1]) % p
            row[j] = val
    return c


def flatten(c):
    return tuple(x for row in c for x in row)


def coboundary_matrix(f, p):
    """Splitting coboundary c(i,j)=f(i+j)-f(i)-f(j), f(0)=0."""
    n = len(f)
    return [[(f[(i + j) % n] - f[i] - f[j]) % p for j in range(n)]
            for i in range(n)]


def split_test_prime(c, g, p):
    """Test split for prime p=n, where subtracting a linear homomorphism
    k*i leaves c unchanged, so a normalized splitting f may be chosen with f(1)=0.
    Returns (is_split, f)."""
    n = len(g)
    f = [0] * n
    for k in range(2, n):
        f[k] = (f[k - 1] + g[k - 1]) % p
    ok = True
    for i in range(n):
        for j in range(n):
            if c[i][j] != (f[(i + j) % n] - f[i] - f[j]) % p:
                ok = False
                break
        if not ok:
            break
    return ok, f


def g_batches(n, p, batch_size):
    """Yield arrays of shape (B,n) of all g with g(0)=0, values in F_p."""
    batch = []
    for tail in itertools.product(range(p), repeat=n - 1):
        batch.append((0,) + tail)
        if len(batch) >= batch_size:
            yield np.array(batch, dtype=np.int64)
            batch = []
    if batch:
        yield np.array(batch, dtype=np.int64)


def exhaustive_cocycle_identity_numpy(n, p, batch_size=2000):
    """Check the cocycle identity on every triple for every g (g(0)=0)."""
    count = 0
    violations = 0
    for G in g_batches(n, p, batch_size):
        B = G.shape[0]
        count += B
        C = np.zeros((B, n, n), dtype=np.int64)
        for i in range(n):
            for j in range(1, n):
                C[:, i, j] = (C[:, i, j - 1] + G[:, (i + j - 1) % n]
                              - G[:, j - 1]) % p
        for i in range(n):
            for j in range(n):
                for k in range(n):
                    lhs = (C[:, i, j] + C[:, (i + j) % n, k]) % p
                    rhs = (C[:, j, k] + C[:, i, (j + k) % n]) % p
                    violations += int(np.count_nonzero(lhs != rhs))
    return count, count * (n ** 3), violations


def check_prime(n):
    t0 = time.perf_counter()
    p = n
    inv = inv_table(p)
    expected_total = n ** (n - 1)
    expected_split = n ** (n - 2)
    expected_nonsplit = expected_total - expected_split

    # Independent exhaustive full-identity check (all cocycles, all n^3 triples)
    id_count, triples_checked, id_viol = exhaustive_cocycle_identity_numpy(n, p)

    total = 0
    norm_viol = 0
    sym_viol = 0
    split_exc = 0          # split flag != (lambda == 0)
    nonsplit_rank_exc = 0  # nonsplit rank != n-1
    diff_ord_exc = 0       # ordinary column-difference rank != n-1 (nonsplit)
    split_rank_gt_n2 = 0
    split_rank_dist = Counter()
    nonsplit_rank_dist = Counter()
    first_nonsplit = None
    first_split_nonzero = None

    for tail in itertools.product(range(p), repeat=n - 1):
        g = (0,) + tail
        c = build_c_from_g(g, p)
        total += 1
        lam = sum(g) % p  # = sum_i c(i,1)

        # normalization
        if any(c[0][j] != 0 or c[i][0] != 0 for i in range(n) for j in range(n)):
            norm_viol += 1
        # symmetry
        if any(c[i][j] != c[j][i] for i in range(n) for j in range(i + 1, n)):
            sym_viol += 1

        is_split, _ = split_test_prime(c, g, p)
        r = rank_mod(c, p, inv)
        if is_split != (lam == 0):
            split_exc += 1

        if lam != 0:
            nonsplit_rank_dist[r] += 1
            if r != n - 1:
                nonsplit_rank_exc += 1
            if first_nonsplit is None:
                first_nonsplit = (g, lam, r, is_split)
            # rank of the n x (n-1) matrix of ordinary consecutive differences
            D = [[(c[i][j + 1] - c[i][j]) % p for j in range(n - 1)]
                 for i in range(n)]
            if rank_mod(D, p, inv) != n - 1:
                diff_ord_exc += 1
        else:
            if not is_split:
                pass  # already counted in split_exc
            split_rank_dist[r] += 1
            if r > n - 2:
                split_rank_gt_n2 += 1
            if r > 0 and first_split_nonzero is None:
                first_split_nonzero = (g, lam, r, is_split)

    dt = time.perf_counter() - t0
    ok = (id_count == expected_total and id_viol == 0 and total == expected_total
          and norm_viol == 0 and sym_viol == 0 and split_exc == 0
          and nonsplit_rank_exc == 0 and diff_ord_exc == 0
          and split_rank_gt_n2 == 0 and split_rank_dist[0] == 1)
    print(f"\n=== Prime n={n} (field F_{n}, char {n}) ===")
    print(f"  elapsed={dt:.3f}s")
    print(f"  normalized cocycles enumerated (g(0)=0): {bytes_fmt(total)} "
          f"(expected n^(n-1)={bytes_fmt(expected_total)})")
    print(f"  full cocycle identity: cocycles={bytes_fmt(id_count)}, "
          f"triples checked={bytes_fmt(triples_checked)}, violations={id_viol}")
    print(f"  normalization violations={norm_viol}; symmetry violations={sym_viol}")
    print(f"  lambda==0 (split) count={bytes_fmt(sum(split_rank_dist.values()))} "
          f"(expected n^(n-2)={bytes_fmt(expected_split)}); "
          f"lambda!=0 (nonsplit) count={bytes_fmt(sum(nonsplit_rank_dist.values()))} "
          f"(expected {bytes_fmt(expected_nonsplit)})")
    print(f"  split <=> lambda==0 exceptions={split_exc}")
    print(f"  split rank distribution (rank: count): "
          f"{dict(sorted(split_rank_dist.items()))}")
    print(f"  split ranks > n-2: {split_rank_gt_n2} "
          f"(all nonzero split ranks <= n-2 is expected)")
    print(f"  nonsplit rank distribution: "
          f"{dict(sorted(nonsplit_rank_dist.items()))}")
    print(f"  nonsplit rank != n-1 exceptions={nonsplit_rank_exc}")
    print(f"  nonsplit ordinary n x (n-1) column-difference rank != n-1: "
          f"{diff_ord_exc}")
    print(f"  first nonsplit (g,lambda,rank,is_split)={first_nonsplit}")
    print(f"  first nonzero split (g,lambda,rank,is_split)={first_split_nonzero}")
    print(f"  RESULT n={n}: {'PASS' if ok else 'FAIL'}")
    return ok, dt


def brute_all_tables_small():
    """n=2,3: brute force every normalized table c (not using g parameterization)
    and confirm that exactly the n^(n-1) cocycles occur and match g -> c_g."""
    print("\n=== Brute force all normalized tables for n=2,3 (parameterization audit) ===")
    all_ok = True
    for n in (2, 3):
        p = n
        entries = [(i, j) for i in range(n) for j in range(n)
                   if i != 0 and j != 0]
        cocycles = []
        for vals in itertools.product(range(p), repeat=len(entries)):
            c = [[0] * n for _ in range(n)]
            for (i, j), v in zip(entries, vals):
                c[i][j] = v
            ok = True
            for i in range(n):
                for j in range(n):
                    for k in range(n):
                        if (c[i][j] + c[(i + j) % n][k]
                                - c[j][k] - c[i][(j + k) % n]) % p != 0:
                            ok = False
                            break
                    if not ok:
                        break
                if not ok:
                    break
            if ok:
                cocycles.append(c)
        generated = set()
        for tail in itertools.product(range(p), repeat=n - 1):
            g = (0,) + tail
            generated.add(flatten(build_c_from_g(g, p)))
        set_cocycles = {flatten(c) for c in cocycles}
        ok = (len(cocycles) == n ** (n - 1) and len(set_cocycles) == len(cocycles)
              and set_cocycles == generated)
        all_ok = all_ok and ok
        print(f"  n={n}: normalized tables={p ** len(entries)}, cocycles={len(cocycles)} "
              f"(=n^(n-1)={n ** (n - 1)}), matches g-parameterization={set_cocycles == generated}")
    return all_ok


def scaled_carry_codex_check(n):
    """Replicate Codex's 'scaled carry + all normalized coboundaries' enumeration:
    c = lam*carry + c_f, lam in F_n^*, f(0)=0 (all n^(n-1) normalized f)."""
    p = n
    inv = inv_table(p)
    carry = [[1 if i + j >= n else 0 for j in range(n)] for i in range(n)]
    params = 0
    exceptions = 0
    distinct = set()
    lam_values = set()
    for lam in range(1, n):
        for tail in itertools.product(range(p), repeat=n - 1):
            f = (0,) + tail
            cf = coboundary_matrix(f, p)
            c = [[(lam * carry[i][j] + cf[i][j]) % p for j in range(n)]
                 for i in range(n)]
            params += 1
            if rank_mod(c, p, inv) != n - 1:
                exceptions += 1
            cflat = flatten(c)
            distinct.add(cflat)
            lam_values.add(sum(c[i][1] for i in range(n)) % p)
    expected_params = (n - 1) * n ** (n - 1)
    expected_distinct = (n - 1) * n ** (n - 2)
    ok = (params == expected_params and exceptions == 0
          and len(distinct) == expected_distinct and params == n * len(distinct)
          and lam_values == set(range(1, n)))
    print(f"  n={n}: parameter pairs={params} (expected (n-1)n^(n-1)={expected_params}), "
          f"distinct cocycles={len(distinct)} (expected {expected_distinct}), "
          f"multiplicity={params // len(distinct) if distinct else 0}, "
          f"rank!=n-1 exceptions={exceptions}, lambda values={sorted(lam_values)}, "
          f"{'PASS' if ok else 'FAIL'}")
    return ok


def composite_check(m, p):
    """Exhaustive check for group Z/m with values in F_p (prime p),
    m not necessarily prime and not necessarily equal to p.

    All normalized cocycles are parameterized by g(0)=0, g:Z/m->F_p, via the
    same recurrence. Split is tested exactly by membership in the set of all
    p^(m-1) normalized coboundaries (no WLOG normalization assumptions).
    """
    inv = inv_table(p)
    # all normalized coboundaries
    cob_set = set()
    for tail in itertools.product(range(p), repeat=m - 1):
        f = (0,) + tail
        cob_set.add(flatten(coboundary_matrix(f, p)))
    total = 0
    split_counts = Counter()
    nonsplit_rank_dist = Counter()
    split_rank_dist = Counter()
    relation_exc = 0
    rank_exc = 0
    cocycle_viol = 0
    norm_viol = 0
    ex_rank = None
    ex_relation = None
    ex_split_lowrank = None
    for tail in itertools.product(range(p), repeat=m - 1):
        g = (0,) + tail
        c = build_c_from_g(g, p)
        flat = flatten(c)
        total += 1
        lam = sum(g) % p
        split = flat in cob_set
        r = rank_mod(c, p, inv)
        # Direct normalization + full n^3 cocycle-identity check.
        norm_ok = all(c[0][j] == 0 and c[i][0] == 0
                      for i in range(m) for j in range(m))
        if not norm_ok:
            norm_viol += 1
        ident_ok = True
        for i in range(m):
            for j in range(m):
                cij = c[i][j]
                cij1 = c[(i + j) % m]
                for k in range(m):
                    if (cij + cij1[k] - c[j][k] - c[i][(j + k) % m]) % p != 0:
                        ident_ok = False
                        break
                if not ident_ok:
                    break
            if not ident_ok:
                break
        if not ident_ok:
            cocycle_viol += 1
        if split != (lam == 0):
            relation_exc += 1
            if ex_relation is None:
                ex_relation = (g, lam, r, split)
        if split:
            split_rank_dist[r] += 1
            if lam != 0 and r < m - 1 and ex_split_lowrank is None:
                ex_split_lowrank = (g, lam, r, split)
        else:
            nonsplit_rank_dist[r] += 1
            if r != m - 1:
                rank_exc += 1
                if ex_rank is None:
                    ex_rank = (g, lam, r, split)
    dt_ok = (total == p ** (m - 1))
    print(f"\n--- Group Z/{m}, field F_{p} (m composite/nonprime relative to char {p}) ---")
    print(f"  normalized cocycles={total} (expected p^(m-1)={p ** (m - 1)}), "
          f"distinct normalized coboundaries={len(cob_set)}")
    print(f"  full n^3 cocycle-identity violations (cocycles): {cocycle_viol}; "
          f"normalization violations={norm_viol}")
    print(f"  split count={sum(split_rank_dist.values())}, "
          f"nonsplit count={sum(nonsplit_rank_dist.values())}")
    print(f"  split rank distribution={dict(sorted(split_rank_dist.items()))}")
    print(f"  nonsplit rank distribution={dict(sorted(nonsplit_rank_dist.items()))}")
    print(f"  exceptions to split <=> lambda==0: {relation_exc}/{total}")
    print(f"  exceptions to nonsplit => rank==m-1 ({m - 1}): {rank_exc}/{sum(nonsplit_rank_dist.values())}")
    if ex_rank is not None:
        g, lam, r, split = ex_rank
        c = build_c_from_g(g, p)
        print(f"  COUNTEREXAMPLE (nonsplit rank): g={list(g)}, lambda={lam}, "
              f"split={split}, rank={r} (< m-1={m - 1})")
        print(f"    matrix rows: {c}")
    if ex_relation is not None:
        g, lam, r, split = ex_relation
        c = build_c_from_g(g, p)
        print(f"  example (split<=>lambda failure): g={list(g)}, lambda={lam}, "
              f"split={split}, rank={r}")
        print(f"    matrix rows: {c}")
    if ex_split_lowrank is not None:
        g, lam, r, split = ex_split_lowrank
        c = build_c_from_g(g, p)
        print(f"  example (lam!=0, split=True, rank<m-1): g={list(g)}, lambda={lam}, "
              f"split={split}, rank={r}")
        print(f"    matrix rows: {c}")
    if not dt_ok:
        print("  ERROR: count mismatch")
    return {
        "m": m, "p": p, "total": total,
        "split": sum(split_rank_dist.values()),
        "nonsplit": sum(nonsplit_rank_dist.values()),
        "relation_exc": relation_exc, "rank_exc": rank_exc,
        "split_rank_dist": dict(sorted(split_rank_dist.items())),
        "nonsplit_rank_dist": dict(sorted(nonsplit_rank_dist.items())),
        "ex_rank": ex_rank, "ex_relation": ex_relation,
    }


def consequence_sanity():
    """Deterministic sanity check of rank(A B) <= r and no low-rank factor equals
    a representative nonsplit cocycle (the carry matrix), for n=3,5,7."""
    print("\n=== Consequence sanity: point-separable factorization c(P,R)=sum_l a_l(P)b_l(R) ===")
    print("  (rank(AB)<=r; representative nonsplit carry cocycle has rank n-1)")
    ok_all = True
    for n in (3, 5, 7):
        p = n
        inv = inv_table(p)
        carry = [[1 if i + j >= n else 0 for j in range(n)] for i in range(n)]
        rc = rank_mod(carry, p, inv)
        bad_rank = 0
        matched = 0
        # deterministic LCG state
        state = 123456789
        def nxt():
            nonlocal state
            state = (1103515245 * state + 12345) & 0x7fffffff
            return state % p
        trials = 0
        for r in range(0, n - 1):
            for _ in range(12):
                A = [[nxt() for _ in range(r)] for _ in range(n)] if r else [[] for _ in range(n)]
                B = [[nxt() for _ in range(n)] for _ in range(r)] if r else []
                if r == 0:
                    AB = [[0] * n for _ in range(n)]
                else:
                    AB = [[sum(A[i][t] * B[t][j] for t in range(r)) % p
                           for j in range(n)] for i in range(n)]
                if rank_mod(AB, p, inv) > r:
                    bad_rank += 1
                if AB == carry:
                    matched += 1
                trials += 1
        ok = (rc == n - 1 and bad_rank == 0 and matched == 0)
        ok_all = ok_all and ok
        print(f"  n={n}: carry rank={rc} (expected {n - 1}), factor trials={trials} "
              f"(r=0..{n - 2}), rank(AB)>r violations={bad_rank}, "
              f"factorizations equal to carry={matched}, {'PASS' if ok else 'FAIL'}")
    return ok_all


def main():
    print("Independent verification of the nonsplit cocycle point-pair matrix rank theorem")
    print("Command: python verify_cocycle_rank.py   (stdout saved to verify_cocycle_rank_output.txt)")
    print(f"Python: {sys.version.splitlines()[0]}")
    print(f"Platform: {platform.platform()}")
    print(f"NumPy: {np.__version__}")
    print("Deterministic: no random module; fixed LCG only in consequence sanity check.")

    overall = True
    overall &= brute_all_tables_small()

    print("\n=== Exhaustive prime-order checks (all normalized 2-cocycles) ===")
    prime_times = {}
    for n in (2, 3, 5, 7):
        ok, dt = check_prime(n)
        prime_times[n] = dt
        overall &= ok

    print("\n=== Codex scaled-carry + all normalized coboundaries counts ===")
    for n in (2, 3, 5):
        overall &= scaled_carry_codex_check(n)
    print("  n=7: not looped with duplicate f (would be 6*7^6=705,894 parameter pairs);")
    print("       all 7^6=117,649 unique cocycles were exhaustively checked above, and the")
    print("       n-to-1 fiber/multiplicity formula follows from the n<=5 checks and proof.")

    print("\n=== Scope checks outside prime n ===")
    comp_results = []
    for (m, p) in [(4, 2), (8, 2), (9, 3), (4, 3), (6, 2), (6, 3), (6, 5)]:
        comp_results.append(composite_check(m, p))

    overall &= consequence_sanity()

    total_dt = time.perf_counter() - START
    print("\n=== SUMMARY ===")
    print(f"Total script runtime: {total_dt:.3f} s")
    print(f"Prime check times: " + ", ".join(f"n={n}:{prime_times[n]:.3f}s" for n in (2, 3, 5, 7)))
    print("Prime scope: all n=2,3,5,7 normalized cocycles passed rank=n-1 when lambda!=0,")
    print("  split<=>lambda=0, full cocycle identity, symmetry, and ordinary-difference rank.")
    print("Composite scope summary (m,p): total, split, nonsplit, split-ineq-exc, rank-exc")
    for r in comp_results:
        print(f"  (m={r['m']},p={r['p']}): total={r['total']}, split={r['split']}, "
              f"nonsplit={r['nonsplit']}, relation_exc={r['relation_exc']}, rank_exc={r['rank_exc']}")
    print(f"OVERALL: {'PASS' if overall else 'FAIL'}")


if __name__ == "__main__":
    main()
