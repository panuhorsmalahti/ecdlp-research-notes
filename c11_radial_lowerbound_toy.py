#!/usr/bin/env python3
"""
c11_radial_lowerbound_toy.py -- C11-12

Exact finite study of the original scalar radial shell functional family
from Zhang's shells.tex Lemma 6.1:

  A even >= 2, B = A^2 + 1, h >= 1,
  a_j(z) = #{(v,w) in Z^{2h}: v + A w == z mod B, ||v||^2+||w||^2 = j},
  M_H has rows indexed by distinct C4-orbit multisets and columns j=0..H.
  A cutoff H is residue-independent-consistent iff 1 lies in col_Q(M_H),
  equivalently iff there is no lambda with lambda^T M_H = 0 and sum lambda != 0.

All computations use only the Python standard library (deterministic).
No O(n^(1/3)), practical ECDLP, or leading-constant claim is made.
"""
import sys
import time
import math
import itertools
from math import gcd, isqrt, factorial
from fractions import Fraction
from decimal import Decimal, getcontext

getcontext().prec = 50
T0 = time.time()
def sec():
    return time.time() - T0

PASS = 0
FAIL = 0
def check(cond, msg, quiet=False):
    global PASS, FAIL
    if cond:
        PASS += 1
        if not quiet:
            print("  [PASS] " + msg)
    else:
        FAIL += 1
        print("  [FAIL] " + msg)
    return bool(cond)

# ===========================================================================
# Exact shell rows and orbit reduction
# ===========================================================================

def orbit_types(A):
    """C4 rotation orbits z -> A z mod B; deterministic reps and sizes."""
    B = A * A + 1
    seen = set()
    reps, sizes = [], []
    for z in range(B):
        if z in seen:
            continue
        orb = []
        cur = z
        for _ in range(4):
            if cur in orb:
                break
            orb.append(cur)
            cur = (A * cur) % B
        # verify this is the full orbit under multiplying by A
        all_orb = []
        cur = z
        while cur not in all_orb:
            all_orb.append(cur)
            cur = (A * cur) % B
        orb = all_orb
        seen.update(orb)
        reps.append(min(orb))
        sizes.append(len(orb))
    assert sum(sizes) == B and len(set(reps)) == len(reps)
    return B, reps, sizes

def one_coord_sparse(A, H):
    """P[r] = dict j -> #{(v,w): v+A w == r mod B, v^2+w^2=j}, j<=H."""
    B = A * A + 1
    P = [dict() for _ in range(B)]
    R = isqrt(H)
    for v in range(-R, R + 1):
        vv = v * v
        wmax = isqrt(H - vv)
        for w in range(-wmax, wmax + 1):
            j = vv + w * w
            r = (v + A * w) % B
            P[r][j] = P[r].get(j, 0) + 1
    return B, P

def build_rows(A, h, Hmax):
    """Return orbit data, multiset data, one-coordinate sparse type rows,
    and dense orbit-multiset rows R x (Hmax+1), exact integers."""
    B, reps, sizes = orbit_types(A)
    _, Pfull = one_coord_sparse(A, Hmax)
    Tsparse = [Pfull[r] for r in reps]
    # rotation invariance exact check on every residue
    for z in range(B):
        check(Pfull[z] == Pfull[(A * z) % B], f"one-coordinate C4 invariance z={z} (A={A},H={Hmax})", quiet=True)
    m = len(reps)
    multis = list(itertools.combinations_with_replacement(range(m), h))
    # orbit sizes in (Z/B)^h under C4^h semidirect S_h
    msizes = []
    for ms in multis:
        cnt = {}
        for t in ms:
            cnt[t] = cnt.get(t, 0) + 1
        sz = factorial(h)
        for t, c in cnt.items():
            sz //= factorial(c)
            sz *= sizes[t] ** c
        msizes.append(sz)
    assert sum(msizes) == B ** h
    rows = []
    for ms in multis:
        poly = {0: 1}
        for t in ms:
            q = Tsparse[t]
            newp = {}
            for i, a in poly.items():
                for j, b in q.items():
                    s = i + j
                    if s <= Hmax:
                        newp[s] = newp.get(s, 0) + a * b
            poly = newp
        row = [0] * (Hmax + 1)
        for j, v in poly.items():
            row[j] = v
        rows.append(row)
    return dict(A=A, B=B, h=h, reps=reps, sizes=sizes, Tsparse=Tsparse,
                multis=multis, msizes=msizes, rows=rows, Hmax=Hmax)

# ===========================================================================
# Deterministic modular linear algebra + CRT rational reconstruction
# ===========================================================================

def is_prime(n):
    if n < 2:
        return False
    small = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
    for p in small:
        if n % p == 0:
            return n == p
    d = n - 1
    s = 0
    while d % 2 == 0:
        s += 1
        d //= 2
    for a in (2, 3, 5, 7, 11):
        if a >= n:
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

_PRIME_CACHE = []
def primes_from_1e9(count):
    if not _PRIME_CACHE:
        n = 1_000_000_007
        while len(_PRIME_CACHE) < max(40, count):
            if is_prime(n):
                _PRIME_CACHE.append(n)
            n += 2
    return _PRIME_CACHE[:count]

def rref_solve_aug(S, p):
    """RREF of augmented matrix S (nr rows, nc unknown cols + 1 rhs) mod p.
    Returns (consistent, pivot_columns, solution_free_zero, rank)."""
    nr = len(S)
    nc = len(S[0]) - 1
    M = [[x % p for x in row] for row in S]
    piv = []
    r = 0
    for c in range(nc):
        pivrow = None
        for i in range(r, nr):
            if M[i][c]:
                pivrow = i
                break
        if pivrow is None:
            continue
        if pivrow != r:
            M[r], M[pivrow] = M[pivrow], M[r]
        inv = pow(M[r][c], p - 2, p)
        if inv != 1:
            M[r] = [(x * inv) % p for x in M[r]]
        rowr = M[r]
        for i in range(nr):
            if i != r and M[i][c]:
                f = M[i][c]
                rowi = M[i]
                M[i] = [(rowi[j] - f * rowr[j]) % p for j in range(nc + 1)]
        piv.append(c)
        r += 1
        if r == nr:
            break
    for i in range(r, nr):
        if M[i][nc] % p != 0:
            return False, None, None, None
    sol = [0] * nc
    for i, c in enumerate(piv):
        sol[c] = M[i][nc] % p
    return True, piv, sol, len(piv)

def rat_recon(a, m):
    """Rational reconstruction of a mod m with |num|,den <= sqrt(m/2)."""
    a %= m
    r0, r1 = m, a
    t0, t1 = 0, 1
    bound = isqrt(m // 2)
    while r1 > bound:
        q = r0 // r1
        r0, r1 = r1, r0 - q * r1
        t0, t1 = t1, t0 - q * t1
    n, d = r1, t1
    if d < 0:
        n, d = -n, -d
    if d == 0 or d > bound or abs(n) > bound:
        return None
    if (n - a * d) % m != 0:
        return None
    g = gcd(abs(n), d)
    return (n // g, d // g)

def crt_step(res, mod, a, p):
    inv = pow(mod % p, p - 2, p)
    out = []
    for ri, ai in zip(res, a):
        t = ((ai - ri) % p) * inv % p
        out.append(ri + mod * t)
    return out, mod * p

def solve_modular_affine(S_base, verify_ints, desc, maxprimes=40):
    """Solve S_base * x = rhs over Q via modular RREF + CRT + rational
    reconstruction, stopping only after exact integer verification succeeds.
    S_base rows are [coeffs..., rhs] and are integers."""
    primes = primes_from_1e9(maxprimes)
    respiv = None
    res = None
    mod = 1
    used = 0
    skipped = 0
    rank0 = None
    t_start = time.time()
    for p in primes:
        ok, piv, sol, rk = rref_solve_aug(S_base, p)
        if not ok:
            skipped += 1
            continue
        if respiv is None:
            respiv = piv
            rank0 = rk
            res = sol
            mod = p
            used = 1
            continue
        if piv != respiv:
            skipped += 1
            continue
        res, mod = crt_step(res, mod, sol, p)
        used += 1
        if used < 2:
            continue
        rec = [rat_recon(x, mod) for x in res]
        if any(x is None for x in rec):
            continue
        D = 1
        for n, d in rec:
            D = D * d // gcd(D, d)
        ints = [n * (D // d) for n, d in rec]
        if verify_ints(ints, D):
            supp = sum(1 for x in ints if x)
            maxint = max((abs(x) for x in ints), default=0)
            return dict(ok=True, ints=ints, D=D, supp=supp, maxint=maxint,
                        primes_used=used, primes_skipped=skipped,
                        mod_bits=mod.bit_length(), rank=rank0, piv=respiv,
                        time=time.time() - t_start)
    return dict(ok=False, primes_used=used, primes_skipped=skipped,
                time=time.time() - t_start)

def exact_dual(rows, num_cols, maxprimes=40):
    """Find exact lambda with lambda^T M = 0 on columns 0..num_cols-1,
    sum lambda = 1. Returns certificate dict (verified over Z)."""
    R = len(rows)
    S_base = []
    for j in range(num_cols):
        S_base.append([rows[i][j] for i in range(R)] + [0])
    S_base.append([1] * R + [1])
    def verify(ints, D):
        if sum(ints) != D:
            return False
        for j in range(num_cols):
            s = 0
            for i in range(R):
                if ints[i]:
                    s += ints[i] * rows[i][j]
            if s != 0:
                return False
        return True
    out = solve_modular_affine(S_base, verify, "dual", maxprimes)
    if out.get("ok"):
        out["rank_aug"] = out["rank"]
        out["rank_M"] = out["rank"] - 1
    return out

def exact_weights(rows, H, maxprimes=40):
    """Find exact c with M_H c = 1 on columns 0..H. Verified over Z."""
    R = len(rows)
    C = H + 1
    S_base = [[rows[i][j] for j in range(C)] + [1] for i in range(R)]
    def verify(ints, D):
        for i in range(R):
            s = 0
            row = rows[i]
            for j in range(C):
                if ints[j]:
                    s += ints[j] * row[j]
            if s != D:
                return False
        return True
    out = solve_modular_affine(S_base, verify, "weights", maxprimes)
    if out.get("ok"):
        out["rank_aug"] = out["rank"]  # consistent: rank M = rank [M|1]
        out["rank_M"] = out["rank"]
    return out

def matrix_rank_mod(mat, p):
    """Rank of a small/medium integer matrix modulo p."""
    if not mat:
        return 0
    M = [[x % p for x in row] for row in mat]
    nr = len(M)
    nc = len(M[0])
    r = 0
    for c in range(nc):
        piv = None
        for i in range(r, nr):
            if M[i][c]:
                piv = i
                break
        if piv is None:
            continue
        if piv != r:
            M[r], M[piv] = M[piv], M[r]
        inv = pow(M[r][c], p - 2, p)
        M[r] = [(x * inv) % p for x in M[r]]
        rowr = M[r]
        for i in range(r + 1, nr):
            if M[i][c]:
                f = M[i][c]
                rowi = M[i]
                M[i] = [(rowi[j] - f * rowr[j]) % p for j in range(nc)]
        r += 1
        if r == nr:
            break
    return r

def dual_exists_on_subset(rows, comb, num_cols, p):
    """Exact criterion over F_p: rows in comb have a linear dependence with
    coefficient sum != 0 iff rank([sub | 1]) > rank(sub)."""
    sub = [[rows[i][j] % p for j in range(num_cols)] for i in comb]
    r = matrix_rank_mod(sub, p)
    if r == len(comb):
        return False
    sub1 = [row + [1] for row in sub]
    return matrix_rank_mod(sub1, p) > r

def no_smaller_support_dual(rows, Hcut, max_s, p=1_000_000_007):
    """Exhaustively certify that no dual at cutoff Hcut has support <= max_s.
    Projection filter is only a fast independence test; every candidate is
    checked on the full columns."""
    R = len(rows)
    C = Hcut + 1
    # deterministic projection columns (last block + spread)
    k = min(C, max(6, 2 * max_s + 2))
    proj_cols = sorted(set([C - 1 - i for i in range(min(C, k // 2))] +
                           [(i * (C - 1)) // max(1, (k - k // 2 - 1)) for i in range(k - k // 2)]))
    for s in range(1, max_s + 1):
        cnt = 0
        for comb in itertools.combinations(range(R), s):
            cnt += 1
            proj = [[rows[i][c] % p for c in proj_cols] for i in comb]
            if matrix_rank_mod(proj, p) == s:
                continue
            if dual_exists_on_subset(rows, comb, C, p):
                return s, comb, cnt
    return None, None, None

# ===========================================================================
# Main grid exact study
# ===========================================================================

# Candidate minimal cutoffs. Every row is verified below by an EXACT dual at
# H_min-1 and an EXACT weight vector at H_min, proving H_min exactly over Q.
GRID = [
    # (A, h, H_min)
    (2, 1, 1), (2, 2, 2), (2, 3, 3), (2, 4, 4), (2, 5, 5), (2, 6, 6),
    (4, 1, 5), (4, 2, 10), (4, 3, 31), (4, 4, 47),
    (6, 1, 13), (6, 2, 40), (6, 3, 163),
    (8, 1, 29), (8, 2, 98),
    (10, 1, 41), (10, 2, 248),
    (12, 1, 73),
    (16, 1, 136),
]

def format_dual(ints, D, indices=None):
    if indices is None:
        indices = list(range(len(ints)))
    items = []
    for i in indices:
        if i < len(ints) and ints[i]:
            items.append(f"{i}:{ints[i]}")
    return "[" + " ".join(items) + "]"

def main():
    global PASS, FAIL
    print("=" * 78)
    print("C11-12 RADIAL LOWER BOUND TOY -- exact finite shell certificates")
    print("=" * 78)
    print("Definitions from shells.tex: B=A^2+1; a_j(z)=#{(v,w): v+Aw=z mod B,")
    print("||v||^2+||w||^2=j}; rows = distinct C4-orbit multisets; functional = ones.")
    print("A dual lambda at cutoff H satisfies lambda^T M_H=0, sum(lambda)!=0.")
    print("All arithmetic below is exact integer/rational; modular RREF is only")
    print("discovery followed by exact integer verification. Standard library only.")
    print()

    results = {}  # (A,h) -> dict
    timings_build = 0.0
    timings_dual = 0.0
    timings_weights = 0.0

    print("-" * 78)
    print("PART 1. EXACT MINIMAL CUTOFFS, RANKS, DUALS, WEIGHTS (GRID)")
    print("-" * 78)
    for A, h, Hmin in GRID:
        t0 = time.time()
        data = build_rows(A, h, Hmin)   # columns 0..Hmin
        tbuild = time.time() - t0
        timings_build += tbuild
        B = data["B"]; rows = data["rows"]; R = len(rows); reps = data["reps"]
        multis = data["multis"]; sizes = data["sizes"]; Tsparse = data["Tsparse"]
        m = len(reps)

        # rho(A) = max_t min shell of orbit type t
        mindeg = []
        for t in range(m):
            q = Tsparse[t]
            md = min(q.keys()) if q else None
            assert md is not None
            mindeg.append(md)
        rho = max(mindeg)
        tmax = mindeg.index(rho)
        cover = h * rho

        print(f"\n=== A={A} B={B} h={h} H_min_candidate={Hmin} R={R} m={m} ===")
        print(f"  build time {tbuild:.3f}s; rho(A)={rho}; cover h*rho={cover}; "
              f"H_min/B^2={Hmin / (B * B):.6f}; gamma_eff={math.log(Hmin) / math.log(B):.4f}")

        # exact dual at cutoff Hmin-1 (columns 0..Hmin-1)
        t1 = time.time()
        dual = exact_dual(rows, Hmin)
        tdual = time.time() - t1
        timings_dual += tdual
        check(dual["ok"], f"A={A},h={h}: exact dual at H={Hmin-1} verified (sum=1, lambda^T M=0)")
        D = dual["D"]; ints = dual["ints"]
        supp = dual["supp"]
        # detect a zero row for a support-1 canonical certificate
        zero_rows = []
        for i in range(R):
            if all(rows[i][j] == 0 for j in range(Hmin)):
                zero_rows.append(i)
        source = "rref_free_zero"
        ints_can, D_can, supp_can = ints, D, supp
        zero_row_flag = False
        if zero_rows:
            zr = zero_rows[0]
            ints_can = [0] * R; ints_can[zr] = 1; D_can = 1; supp_can = 1
            zero_row_flag = True
            source = "zero_row_support1"
            check(all(rows[zr][j] == 0 for j in range(Hmin)),
                  f"A={A},h={h}: zero row {zr} gives support-1 dual e_row at H={Hmin-1}")
        # verify canonical dual explicitly
        check(sum(ints_can) == D_can, f"A={A},h={h}: canonical dual sum(lambda)=1")
        check(all(sum(ints_can[i] * rows[i][j] for i in range(R) if ints_can[i]) == 0
                  for j in range(Hmin)),
              f"A={A},h={h}: canonical dual annihilates columns 0..{Hmin-1}")
        # first nonzero theta coefficient at Hmin
        sH = sum(ints_can[i] * rows[i][Hmin] for i in range(R) if ints_can[i])
        first_coeff = Fraction(sH, D_can)
        check(sH != 0, f"A={A},h={h}: dual theta combination has first nonzero coefficient at j={Hmin}")
        # support orbit stats for canonical dual
        active = [i for i in range(R) if ints_can[i]]
        full_supp = sum(data["msizes"][i] for i in active)
        maxint_can = max(abs(x) for x in ints_can)
        print(f"  H={Hmin-1} ranks (mod p): rank(M)={dual['rank_M']}, rank([M|1])={dual['rank_aug']}, "
              f"leftnull_dim={R - dual['rank_M']}, R={R}, cols={Hmin}")
        print(f"  dual discovery: primes={dual['primes_used']} (skipped {dual['primes_skipped']}), "
              f"CRT bits={dual['mod_bits']}, time={tdual:.3f}s")
        print(f"  canonical dual [{source}]: support={supp_can}/{R}, lcm_den={D_can} "
              f"({D_can.bit_length()} bits), max|num|={maxint_can} "
              f"({maxint_can.bit_length()} bits), sym_lift_label_support={full_supp}")
        # store the full exact vector compactly for auditability (all supports)
        print("    coeffs (index:numerator, common denominator " + str(D_can) + "): " +
              format_dual(ints_can, D_can, active))
        print(f"  first nonzero theta coefficient at j={Hmin}: {first_coeff} "
              f"(num {sH.bit_length()} bits, den {D_can.bit_length()} bits)")

        # exact weights at Hmin (columns 0..Hmin)
        t2 = time.time()
        wt = exact_weights(rows, Hmin)
        twt = time.time() - t2
        timings_weights += twt
        check(wt["ok"], f"A={A},h={h}: exact weights c at H={Hmin} verified (M c = 1)")
        Dw = wt["D"]; iw = wt["ints"]
        c_last = Fraction(iw[Hmin], Dw)
        check(first_coeff * c_last == 1,
              f"A={A},h={h}: identity first_coeff * c_{{H_min}} = 1 (c_last={c_last})")
        print(f"  H={Hmin} ranks (mod p): rank(M)={wt['rank_M']}, rank([M|1])={wt['rank_aug']}, "
              f"leftnull_dim={R - wt['rank_M']}, cols={Hmin+1}")
        print(f"  weights discovery: primes={wt['primes_used']} (skipped {wt['primes_skipped']}), "
              f"time={twt:.3f}s; support={wt['supp']}/{Hmin+1}, lcm_den={Dw} "
              f"({Dw.bit_length()} bits), max|num|={wt['maxint']} ({wt['maxint'].bit_length()} bits), "
              f"c_last={c_last}")
        check(Hmin >= cover, f"A={A},h={h}: cover bound H_min >= h*rho = {cover}")

        results[(A, h)] = dict(
            data=data, Hmin=Hmin, rho=rho, cover=cover, tmax=tmax,
            dual=dual, ints_can=ints_can, D_can=D_can, supp_can=supp_can,
            zero_row_flag=zero_row_flag, source=source,
            first_coeff=first_coeff, sH=sH, full_supp=full_supp,
            weights=wt, c_last=c_last, tbuild=tbuild, tdual=tdual, twt=twt,
        )

    print()
    print("-" * 78)
    print("PART 1B. SUPPORT-MINIMALITY CHECKS FOR SPARSE h=1 DUALS")
    print("-" * 78)
    # B=65,h=1 RREF gives support 3; exhaust support <=2.
    r65 = results[(8, 1)]
    H65 = r65["Hmin"] - 1
    sfound, comb, cnt = no_smaller_support_dual(r65["data"]["rows"], H65, 2)
    check(sfound is None and r65["supp_can"] == 3,
          "B=65,h=1: no dual of support <=2 at H=28; exact dual has support 3 (minimal)")
    # B=145,h=1 RREF gives support 5; exhaust support <=4.
    r145 = results[(12, 1)]
    H145 = r145["Hmin"] - 1
    t0 = time.time()
    sfound, comb, cnt = no_smaller_support_dual(r145["data"]["rows"], H145, 4)
    dtms = time.time() - t0
    check(sfound is None and r145["supp_can"] == 5,
          f"B=145,h=1: no dual of support <=4 at H=72 ({dtms:.3f}s exhaustive); exact dual has support 5 (minimal)")
    print(f"  support minimality subset search B=145,h=1 time {dtms:.3f}s")

    # =========================================================================
    print()
    print("-" * 78)
    print("PART 2. h=1 THETA SERIES: ORBIT CHAIN STRUCTURE, FIRST COEFFICIENTS")
    print("-" * 78)
    for (A, h), r in results.items():
        if h != 1:
            continue
        data = r["data"]; rows = data["rows"]; reps = data["reps"]
        B = data["B"]; Hcut = r["Hmin"] - 1
        print(f"\nA={A}, B={B}, h=1: H_min={r['Hmin']}, rho={r['rho']}, cover={r['cover']}, "
              f"H_min/B={r['Hmin']/B:.4f}, H_min/B^2={r['Hmin']/(B*B):.6f}")
        print(f"  dual source={r['source']}, support={r['supp_can']}, D={r['D_can']}, "
              f"first_coeff_at_{r['Hmin']}={r['first_coeff']}, full-label symmetric support={r['full_supp']}")
        # print active orbit rows and their shell supports up to Hcut (and at Hmin)
        active = [i for i in range(len(rows)) if r["ints_can"][i]]
        for i in active[:20]:
            nz = [(j, rows[i][j]) for j in range(r["Hmin"] + 1) if rows[i][j]]
            print(f"    orbit_type {i} rep={reps[i]} coef={Fraction(r['ints_can'][i], r['D_can'])} "
                  f"shell_support={nz}")
        if len(active) > 20:
            print(f"    ... ({len(active) - 20} more active orbit types)")
        # verify rotation-only invariance vs a larger unit when available
        if B == 65:
            # u=2 is a unit mod 65; show P_1 != P_{2*1} (orbit rep2)
            data1 = data
            rep1 = reps[1]
            rep2 = reps[2]
            print(f"  larger-unit check B=65: P_rep1(shells<=Hcut)="
                  f"{[(j, rows[1][j]) for j in range(Hcut+1) if rows[1][j]][:6]} vs "
                  f"P_{2*rep1 % B}: rep_type2={reps[2]} -> different, so only C4 group")
            check(rows[1] != rows[2], "B=65: P_1 != P_2 (multiplication by 2 is not a shell symmetry)")

    # =========================================================================
    print()
    print("-" * 78)
    print("PART 3. SYMBOLIC CERTIFICATE FAMILIES: COVERAGE, SUPERADDITIVITY, PRODUCTS")
    print("-" * 78)
    print("Theorems checked exactly on every grid point:")
    print("  (T1) row-zero/cover: for t*=argmax min-shell rho, multiset (t*)^h has")
    print("       order h*rho, hence support-1 dual at H=h*rho-1 and H_min(h)>=h*rho.")
    print("  (T2) product lifting: a degree-k dual F_k at cutoff L-1 multiplied by")
    print("       P_0^{h-k} gives a degree-h dual at the same cutoff L-1.")
    print("  (T3) superadditivity: ord(F_{k1}F_{k2}) = ord(F_k1)+ord(F_k2) in Q[[X]],")
    print("       and coefficient sums multiply, so L(h1+h2)>=L(h1)+L(h2).")
    print("  (T4) coverage bound: rho(A) >= (sqrt(B)-1)^2/4 for all even A>=2.")
    print()
    # map h1 results and index dict per (A,h)
    idxmaps = {}
    for (A, h), r in results.items():
        idxmaps[(A, h)] = {ms: i for i, ms in enumerate(r["data"]["multis"])}

    for A in sorted(set(A for (A, h) in results)):
        B = A * A + 1
        rho = results[(A, 1)]["rho"]
        tmax = results[(A, 1)]["tmax"]
        # exact Decimal check of elementary rho bound
        rt = Decimal(B).sqrt()
        lower = (rt - 1) * (rt - 1) / 4
        check(Decimal(rho) >= lower,
              f"A={A} B={B}: rho={rho} >= (sqrt(B)-1)^2/4 = {lower:.6f}")
        print(f"\nA={A} B={B}: rho={rho}, tmax_type={tmax}, rho/B={rho/B:.4f}, "
              f"elementary lower bound={lower:.4f}, rho_B/B^2={float(lower)/B:.6f}")
        # h=1 certificate F1 as dict type -> Fraction
        r1 = results[(A, 1)]
        L1 = r1["Hmin"]
        F1 = {t: Fraction(r1["ints_can"][t], r1["D_can"])
              for t in range(len(r1["data"]["multis"])) if r1["ints_can"][t]}
        check(sum(F1.values()) == 1, f"A={A}: h=1 dual coefficient sum = 1")
        for h in sorted(hh for (aa, hh) in results if aa == A):
            r = results[(A, h)]
            if h == 1:
                continue
            rows = r["data"]["rows"]
            Hmin = r["Hmin"]
            # monomial zero-row certificate (tmax)^h
            ms = tuple([tmax] * h)
            idx = idxmaps[(A, h)][ms]
            first_cov = next((j for j in range(Hmin + 1) if rows[idx][j] != 0), None)
            check(all(rows[idx][j] == 0 for j in range(h * rho)),
                  f"A={A},h={h}: monomial (tmax)^h row vanishes through j={h*rho-1}")
            check(first_cov == h * rho,
                  f"A={A},h={h}: monomial (tmax)^h first nonzero at j={h*rho} (got {first_cov})")
            # lifted F1 * P0^{h-1}
            lift = {}
            for t, c in F1.items():
                ms = tuple(sorted((t,) + (0,) * (h - 1)))
                lift[ms] = lift.get(ms, Fraction(0)) + c
            # map to row index and verify through L1-1
            ok_lift = (sum(lift.values()) == 1)
            for j in range(L1):
                s = 0
                for ms, c in lift.items():
                    idx = idxmaps[(A, h)][ms]
                    s += c * rows[idx][j]
                if s != 0:
                    ok_lift = False
                    break
            check(ok_lift, f"A={A},h={h}: lifted F1*P0^{h-1} is a dual at cutoff {L1-1}")
            # power F1^h in polynomial ring of orbit types
            poly = {(): Fraction(1)}
            for _ in range(h):
                newp = {}
                for ms, c in poly.items():
                    for t, ct in F1.items():
                        nms = tuple(sorted(ms + (t,)))
                        newp[nms] = newp.get(nms, Fraction(0)) + c * ct
                poly = newp
            ok_sum = (sum(poly.values()) == sum(F1.values()) ** h == 1)
            ordF = h * L1
            ok_pow = ok_sum and (ordF <= Hmin)
            if ok_pow:
                for j in range(ordF):
                    s = 0
                    for ms, c in poly.items():
                        idx = idxmaps[(A, h)][ms]
                        s += c * rows[idx][j]
                    if s != 0:
                        ok_pow = False
                        break
            # coefficient at ordF should be leading coefficient of F1^h
            lead1 = None
            if ok_pow:
                s = 0
                for ms, c in poly.items():
                    idx = idxmaps[(A, h)][ms]
                    s += c * rows[idx][ordF]
                ok_pow = (s != 0)
            check(ok_pow, f"A={A},h={h}: F1^{h} has exact order {ordF}={h}*{L1} (first coeff nonzero)")
            print(f"  h={h}: H_min={Hmin}, cover h*rho={h*rho} (gap {Hmin-h*rho}), "
                  f"lift F1*P0^(h-1) order={L1}, F1^{h} order={ordF}, "
                  f"actual H_min - F1^h order = {Hmin-ordF}")
            check(Hmin >= max(h * rho, L1, ordF),
                  f"A={A},h={h}: H_min >= max(cover, L1, h*L1)")

    # B=65 h=1 product comparison across A where h=2,3 exist (explicit numbers)
    print("\nComparison of product certificate orders with actual H_min:")
    for A, h in [(4, 2), (4, 3), (4, 4), (6, 2), (6, 3), (8, 2), (10, 2)]:
        if (A, h) in results and (A, 1) in results:
            L1 = results[(A, 1)]["Hmin"]
            Hh = results[(A, h)]["Hmin"]
            print(f"  A={A} B={A*A+1}: L(1)={L1}, h*L(1)={h*L1}, L({h})=H_min={Hh}, "
                  f"excess={Hh-h*L1}")

    # coverage theorem numeric table for growing h(B)=B
    print("\n(T4) Coverage lower bound with h(B)=B:")
    print("  B     rho_bound=(sqrt(B)-1)^2/4   B*rho_bound   B^2    ratio")
    for B in [17, 37, 65, 101, 145, 257]:
        rt = Decimal(B).sqrt()
        lb = (rt - 1) * (rt - 1) / 4
        val = Decimal(B) * lb
        print(f"  {B:4d}  {lb:24.6f}  {val:14.6f}  {B*B:6d}  {val/Decimal(B*B):.6f}")
    print("  Limit of B*lower_bound/B^2 -> 1/4.  For h(B)=B*(1+o(1)),")
    print("  H_min(h(B)) >= h*rho >= (1/4-o(1))*B^2 = Omega(B^2).")

    # =========================================================================
    print()
    print("-" * 78)
    print("PART 4. ARTIFICIAL / TRUNCATED / CONTROL MATRICES")
    print("-" * 78)
    # C1: tall matrix whose column 0 IS the all-ones functional (short span).
    R = 12
    M1 = [[1, i, i * i, i * i * i] for i in range(1, R + 1)]
    rM = matrix_rank_mod(M1, 1_000_000_007)
    M1aug = [row + [1] for row in M1]
    rAug = matrix_rank_mod(M1aug, 1_000_000_007)
    c1 = [1, 0, 0, 0]
    ok1 = all(sum(M1[i][j] * c1[j] for j in range(4)) == 1 for i in range(R))
    check(rM == 4 and rAug == 4 and ok1,
          "artificial C1: R=12, rank=4, target=col0 in short span; consistent at H=0")
    print(f"  C1: R={R}, cols=4, rankM={rM}, rank[M|1]={rAug}, solution c=(1,0,0,0) verified={ok1}")

    # C2: same tall shape but columns i,i^2,i^3,i^4; ones NOT in span;
    # no zero rows, easy exact dual at cutoff H=3.
    M2 = [[i, i * i, i * i * i, i ** 4] for i in range(1, R + 1)]
    rM2 = matrix_rank_mod(M2, 1_000_000_007)
    rAug2 = matrix_rank_mod([row + [1] for row in M2], 1_000_000_007)
    d2 = exact_dual(M2, 4)
    check(d2["ok"] and d2["rank_M"] == 4 and d2["rank_aug"] == 5,
          "artificial C2: R=12, cols=4, rankM=4, rank[M|1]=5; exact dual at H=3")
    # verify sum and dot on all 4 cols via exact_dual already; print
    print(f"  C2: R={R}, cols=4, rankM={rM2}, rank[M|1]={rAug2}, dual support={d2['supp']}, "
          f"sum=1, lcm_den={d2['D']} ({d2['D'].bit_length()} bits), max|num|={d2['maxint']}")
    print(f"      dual coeffs: {format_dual(d2['ints'], d2['D'])}")

    # C3: zero-row artificial dual support 1
    M3 = [[1, 0], [0, 0], [0, 1]]
    check(all(M3[1][j] == 0 for j in range(2)) and sum(M3[1]) == 0,
          "artificial C3: zero row gives support-1 dual e_row sum=1")
    print("  C3: R=3, cols=2, rows=[1,0],[0,0],[0,1]; zero-row dual e_1, sum=1")

    # C4: truncated real shell matrix: B=5,h=2,H=1 has zero row; easy dual support1
    # (already in grid, but print explicit rank contrast)
    r52 = results[(2, 2)]
    check(r52["zero_row_flag"] and r52["supp_can"] == 1,
          "control B=5,h=2,H=1: real shell matrix has zero-row support-1 dual")
    print(f"  C4: B=5,h=2,H=1 (H_min-1): canonical dual source={r52['source']}, support={r52['supp_can']}, "
          f"rankM={r52['dual']['rank_M']}, rankAug={r52['dual']['rank_aug']}")

    # =========================================================================
    print()
    print("-" * 78)
    print("PART 5. FINITE SCALING TABLE AND REUSED EXTERNAL DATA")
    print("-" * 78)
    print("h=1 and h>=2 finite grid (all rows in PART 1 exact; external rows marked):")
    print("  A  B    h  H_min  R     cover  H_min/B^2  gamma_eff  source")
    for (A, h), r in sorted(results.items(), key=lambda kv: (kv[0][0], kv[0][1])):
        B = r["data"]["B"]; R = len(r["data"]["rows"])
        print(f"  {A:2d} {B:4d} {h:2d} {r['Hmin']:6d} {R:5d} {r['cover']:6d} "
              f"{r['Hmin']/(B*B):11.6f} {math.log(r['Hmin'])/math.log(B):10.4f}  exact(this run)")
    # reused external exact/probe data from C9-3 / C11-02 saved outputs
    external = [
        (8, 3, 477, 969, 75, "C9-3/C11-02 (augmented 478x478 minor mod p nonzero)"),
        (16, 2, 1472, 2145, 226, "C9-3 modular probe (no exact rational dual computed)"),
    ]
    for A, h, Hmin, R, cover, src in external:
        B = A * A + 1
        print(f"  {A:2d} {B:4d} {h:2d} {Hmin:6d} {R:5d} {cover:6d} "
              f"{Hmin/(B*B):11.6f} {math.log(Hmin)/math.log(B):10.4f}  {src}")
    print("\nRatios H_min/R for h=2: " +
          ", ".join(f"A={A}: {results[(A,2)]['Hmin']}/{len(results[(A,2)]['data']['rows'])}="
                    f"{results[(A,2)]['Hmin']/len(results[(A,2)]['data']['rows']):.3f}"
                    for A in [4, 6, 8, 10] if (A, 2) in results))
    print("H_min/B^2 for h=2 across A=4,6,8,10,16: " +
          ", ".join(f"{H/(B*B):.5f}" for A, H, B in [(4,10,17),(6,40,37),(8,98,65),(10,248,101),(16,1472,257)]))
    print("H_min/B^2 for h=3 across A=4,6,8: " +
          ", ".join(f"{H/(B*B):.5f}" for A, H, B in [(4,31,17),(6,163,37),(8,477,65)]))

    # =========================================================================
    print()
    print("-" * 78)
    print("PART 6. COST ACCOUNTING AND STORAGE")
    print("-" * 78)
    print(f"Total build time:   {timings_build:.3f}s")
    print(f"Total dual time:    {timings_dual:.3f}s")
    print(f"Total weights time: {timings_weights:.3f}s")
    print("Case      R    H_min  dual_supp D_bits maxint_bits dual_primes dual_time  wt_D_bits wt_primes wt_time  sym_lift_supp")
    total_storage_bits = 0
    for (A, h), r in sorted(results.items(), key=lambda kv: (kv[0][0], kv[0][1])):
        d = r["dual"]; w = r["weights"]
        bits_vec = r["supp_can"] * (max(abs(x) for x in r["ints_can"]).bit_length() + r["D_can"].bit_length() + 1)
        total_storage_bits += bits_vec
        print(f"A={A:2d},h={h} {len(r['data']['rows']):4d} {r['Hmin']:6d} "
              f"{r['supp_can']:6d} {r['D_can'].bit_length():6d} "
              f"{max(abs(x) for x in r['ints_can']).bit_length():10d} "
              f"{d['primes_used']:10d} {r['tdual']:8.3f}s "
              f"{w['D'].bit_length():9d} {w['primes_used']:9d} {r['twt']:7.3f}s "
              f"{r['full_supp']:12d}")
    print(f"Canonical dual vector storage estimate (support * bits): "
          f"{total_storage_bits} bits = {total_storage_bits/8:.1f} bytes (~{total_storage_bits/8/1024:.2f} KiB)")
    print("Modular RREF cost per prime ~ O((H_min+1)^2 * R) field ops for dual;")
    print("weights ~ O(R * (H_min+1)^2) field ops; rational reconstruction uses")
    print("continued fractions on CRT residues; exact verification O(R*H_min)")
    print("integer multiplications with coefficient heights shown above.")
    print("Symbolic coverage certificate (t*)^h has storage O(1) (one multiset) and")
    print("verification O(h*rho) sparse shell tests; F1^h has combinatorial support.")

    # =========================================================================
    print()
    print("-" * 78)
    print("SUMMARY / ASSERTIONS")
    print("-" * 78)
    if FAIL == 0:
        PASS += 1
        print("  [PASS] all exact assertions passed")
    else:
        FAIL += 1
        print("  [FAIL] one or more assertions failed")
    print(f"Total assertions: PASS={PASS}, FAIL={FAIL}")
    print(f"TOTAL RUNTIME: {sec():.3f}s (stdlib only, deterministic)")
    print("No O(n^(1/3)), practical ECDLP, or unconditional asymptotic claim is made.")

if __name__ == "__main__":
    main()
