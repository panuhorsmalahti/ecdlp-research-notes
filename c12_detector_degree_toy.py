#!/usr/bin/env python3
# c12_detector_degree_toy.py
# C12-08: degree lower bound for any universal six-term detector/certificate.
# Deterministic standard-library audit: symbolic support/incidence counts,
# exact small-field additive and elliptic-curve enumerations, random/repeated
# slices, char-p controls, candidate functions, and exact Riemann-Roch rank
# verification of the slice pole bound.
#
# Evidence labels: [PROVED] analytic proof; [EXACT] exact integer/rational
# enumeration or exact linear algebra; [TOY] small finite-field measurement;
# [UNRESOLVED] open item.  No O(n^(1/3)) or practical-ECDLP claim is made.

import math
import random
import time
import itertools
from fractions import Fraction
from collections import Counter, defaultdict

T0 = time.perf_counter()
SEED = 20261216


def hr(title):
    print()
    print("=" * 100)
    print(title)
    print("=" * 100)


def is_prime(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


def ceil_sixth_root(r):
    lo, hi = 0, 1
    while hi ** 6 < r:
        hi *= 2
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        if mid ** 6 >= r:
            hi = mid
        else:
            lo = mid
    return hi


# ---------------------------------------------------------------------------
# Support incidence templates (three disjoint lists of size b; moving input
# is original index 0, i.e. list-0 entry 0).  Original indices 0..3b-1.
# After deleting moving index 0, fixed-array position of original index j is j-1.
# ---------------------------------------------------------------------------

def support_sets(b):
    supps = []
    for e0 in itertools.combinations(range(0, b), 2):
        for e1 in itertools.combinations(range(b, 2 * b), 2):
            for e2 in itertools.combinations(range(2 * b, 3 * b), 2):
                supps.append(tuple(sorted(e0 + e1 + e2)))
    return supps


def support_patterns(b):
    supps = support_sets(b)
    contain = [tuple(j - 1 for j in s if j != 0) for s in supps if 0 in s]
    base = [tuple(j - 1 for j in s if j != 0) for s in supps if 0 not in s]
    return supps, contain, base


def local_pairs(n):
    return list(itertools.combinations(range(n), 2))


# ---------------------------------------------------------------------------
# SECTION 1: exact combinatorial/symbolic theorem counts
# ---------------------------------------------------------------------------

hr("SECTION 1. SYMBOLIC SUPPORT INCIDENCE, COMPLETION COUNTS, AND DEGREE BOUNDS [PROVED/EXACT]")
print("Three disjoint lists of b points each on an elliptic curve E; moving input v=list0[0].")
print("Hit support e=(e0,e1,e2), ej in C([b],2): D_e={sum of six selected points = O}.")
print("S=|supports|=C(b,2)^3.  Supports containing v: N1=(b-1)C(b,2)^2.")
print("Support not containing v: S_not=C(b-1,2)C(b,2)^2.  Identity: N1=2S/b (integer for even b).")
print()

symbolic_info = {}
for b in (2, 3, 4):
    M = b * (b - 1) // 2
    S = M ** 3
    supps, contain, base = support_patterns(b)
    assert len(supps) == S and len(set(supps)) == S
    N1 = (b - 1) * M * M
    S_not = (b - 1) * (b - 2) // 2 * M * M
    assert len(contain) == N1 and len(base) == S_not and len(contain) + len(base) == S
    assert len(set(contain)) == N1 and len(set(base)) == S_not
    assert all(len(p) == 5 for p in contain) and all(len(p) == 6 for p in base)
    # Every pair of distinct supports has an identity 2x2 minor in the two
    # sum-map rows (choose a coordinate in S\S' and one in S'\S).
    pair_count = 0
    overlap_types = Counter()
    for i in range(S):
        si = set(supps[i])
        ci = (sum(1 for j in supps[i] if j < b), sum(1 for j in supps[i] if b <= j < 2 * b))
        for j in range(i + 1, S):
            sj = set(supps[j])
            A = si - sj
            B = sj - si
            assert A and B
            u = next(iter(A))
            v = next(iter(B))
            # rows are indicators of si,sj; columns u,v give [[1,0],[0,1]]
            assert (u in si) and (u not in sj) and (v in sj) and (v not in si)
            pair_count += 1
            ov = (len([x for x in si if x < b and x in sj]),
                  len([x for x in si if b <= x < 2 * b and x in sj]),
                  len([x for x in si if 2 * b <= x < 3 * b and x in sj]))
            overlap_types[ov] += 1
    # formal completion-collision linear forms T_e-T_e'=0 (coeffs in {-1,0,1})
    def vec_rem(pat):
        v = [0] * (3 * b - 1)
        for j in pat:
            v[j] += 1
        return tuple(v)

    rem_vecs = [vec_rem(p) for p in contain]
    collision_z = set()
    collision_p = {p: set() for p in (2, 3, 5, 101)}
    for i in range(N1):
        vi = rem_vecs[i]
        for j in range(i + 1, N1):
            vj = rem_vecs[j]
            d = tuple(vi[k] - vj[k] for k in range(3 * b - 1))
            assert any(d)
            collision_z.add(d)
            for p in collision_p:
                dm = tuple(x % p for x in d)
                assert any(dm)
                # projective normalization (first nonzero to 1)
                first = next(x for x in dm if x)
                inv = pow(first, -1, p)
                collision_p[p].add(tuple((x * inv) % p for x in dm))
    # completion at O forms T_e=0
    O_forms_z = set(rem_vecs)
    assert len(O_forms_z) == N1
    for p in collision_p:
        s = set()
        for v in rem_vecs:
            vm = tuple(x % p for x in v)
            assert any(vm)
            first = next(x for x in vm if x)
            inv = pow(first, -1, p)
            s.add(tuple((x * inv) % p for x in vm))
        assert len(s) == N1
    # completion equal to a fixed input q: T_e+x_q=0 (coefficient 2 if q in A_e)
    eqfix_z = set()
    eqfix_p = {p: set() for p in (2, 3, 5, 101)}
    for v in rem_vecs:
        for q in range(3 * b - 1):
            w = list(v)
            w[q] += 1
            wt = tuple(w)
            eqfix_z.add(wt)
            for p in eqfix_p:
                wm = tuple(x % p for x in wt)
                assert any(wm), (b, p, wt)
                first = next(x for x in wm if x)
                inv = pow(first, -1, p)
                eqfix_p[p].add(tuple((x * inv) % p for x in wm))
    # sign-pair conditions T_e+T_e'=0 (including e=e' is O condition)
    sign_z = set()
    sign_p2 = set()
    sign_p2_zero = 0
    for i in range(N1):
        vi = rem_vecs[i]
        for j in range(i, N1):
            vj = rem_vecs[j]
            s = tuple(vi[k] + vj[k] for k in range(3 * b - 1))
            assert any(s)
            sign_z.add(s)
            sm = tuple(x % 2 for x in s)
            if any(sm):
                sign_p2.add(sm)
            else:
                sign_p2_zero += 1  # diagonal i=j: 2*(T_e)=0 identically in char 2
    symbolic_info[b] = dict(M=M, S=S, N=N1, S_not=S_not, pair_count=pair_count,
                            overlap_types=overlap_types, collision_z=len(collision_z),
                            collision_p={p: len(collision_p[p]) for p in collision_p},
                            O_forms=len(O_forms_z), eqfix_z=len(eqfix_z),
                            eqfix_p={p: len(eqfix_p[p]) for p in eqfix_p},
                            sign_z=len(sign_z), sign_p2=len(sign_p2),
                            sign_p2_zero=sign_p2_zero)
    print("b=%d: M=C(b,2)=%d, S=%d, N1=(b-1)M^2=%d, S_not=%d, 3b=%d, 3b-1=%d"
          % (b, M, S, N1, S_not, 3 * b, 3 * b - 1))
    print("  formal supports distinct=%d; contain-v remainders distinct=%d; base remainders distinct=%d [OK]"
          % (S, N1, S_not))
    print("  all %d unordered support pairs have identity 2x2 minor => D_e cap D_e' smooth codim2 [OK]"
          % pair_count)
    print("  completion-collision hyperplanes T_e=T_e': Z-distinct=%d; mod 2/3/5/101 distinct=%s"
          % (len(collision_z), {p: len(collision_p[p]) for p in (2, 3, 5, 101)}))
    print("  completion-at-O forms T_e=0: distinct=%d (all p).  sign-pair forms T_e+T_e'=0: Z=%d, F2=%d nonzero + %d identically-0 diagonal (2=0)"
          % (len(O_forms_z), len(sign_z), len(sign_p2), sign_p2_zero))
    print("  completion=fixed-input forms T_e+x_q=0: Z-distinct=%d; mod 2/3/5/101 distinct=%s"
          % (len(eqfix_z), {p: len(eqfix_p[p]) for p in (2, 3, 5, 101)}))
    # closed-form check for distinct collision hyperplanes (up to scalar):
    # odd char: (P0*P1^2-1)/2 with P0=1+(b-1)(b-2), P1=1+b(b-1)+C(b,2)C(b-2,2) (P1=1 if b=2)
    # char 2: (Q0*Q1^2-1) with Q0=1+C(b-1,2), Q1=1+C(b,2)+C(b,4)
    P0 = 1 + (b - 1) * (b - 2)
    P1 = 1 if b == 2 else 1 + b * (b - 1) + (b * (b - 1) // 2) * ((b - 2) * (b - 3) // 2)
    odd_forms = (P0 * P1 * P1 - 1) // 2
    Q0 = 1 + (b - 1) * (b - 2) // 2
    Q1 = 1 if b == 2 else 1 + b * (b - 1) // 2 + (b * (b - 1) * (b - 2) * (b - 3) // 24)
    two_forms = Q0 * Q1 * Q1 - 1
    assert odd_forms == len(collision_p[101]) == len(collision_p[5]) == len(collision_p[3])
    assert two_forms == len(collision_p[2])
    print("  closed forms: odd-char collision forms (up to +/-)= (P0*P1^2-1)/2 = %d;"
          % odd_forms)
    print("    F2 collision forms = Q0*Q1^2-1 = %d (signs collapse; weight-4 pair differences"
          % two_forms)
    print("    identify with 4-subsets). Leading odd-char count ~ b^10/32 ~ N1^2/2.")

print()
print("Exact degree consequences for generic slice (N1 distinct affine completions):")
print("  pole degree m_v of nonzero restricted rational function on E: m_v >= N1")
print("  nonzero affine polynomial in (x_v,y_v) total degree d_v: d_v >= ceil(N1/3)")
print("  polynomial in x_v only of degree e_v: e_v >= ceil(N1/2)  [factor 2 map x:E->P1]")
print("  rational P/Q with deg_v(P)+deg_v(Q)=d: d >= ceil(N1/3)  [pole deg <= sum weights]")
print("  multihomogeneous block degrees w_1..w_{3b}: each w_i>=ceil(N1/3), sum>=3b*ceil(N1/3)")
print("%-3s %6s %4s %9s %8s %8s %8s %8s %8s %9s %9s" %
      ("b", "M", "3b", "S", "N1", "S_not", "ceilN/3", "ceilN/2", "3b*ceil/3", "log2 N1", "log2 S"))
for b in (2, 3, 4):
    o = symbolic_info[b]
    N = o["N"]
    print("%-3d %6d %4d %9d %8d %8d %8d %8d %8d %9.3f %9.3f" %
          (b, o["M"], 3 * b, o["S"], N, o["S_not"], (N + 2) // 3, (N + 1) // 2,
           3 * b * ((N + 2) // 3), math.log2(N), math.log2(o["S"])))
print()
print("Asymptotic integer projection at b=ceil(r^(1/6)), N=b^2 (audit only; no algorithm claim):")
print("%-10s %7s %10s %9s %8s %10s %10s %11s %10s" %
      ("r", "log2 r", "b", "log2 N", "log2 S", "N1", "log2 N1", "ceil(N1/3)", "log2 ceil/3"))
for rname, r in [("2^61-1", 2 ** 61 - 1), ("2^127-1", 2 ** 127 - 1), ("2^255-19", 2 ** 255 - 19)]:
    b = ceil_sixth_root(r)
    M = b * (b - 1) // 2
    S = M ** 3
    N1 = (b - 1) * M * M
    c3 = (N1 + 2) // 3
    print("%-10s %7.2f %10d %9.2f %8.2f %10d %10.2f %11d %10.2f" %
          (rname, math.log2(r), b, math.log2(b * b), math.log2(S), N1, math.log2(N1), c3, math.log2(c3)))

# ---------------------------------------------------------------------------
# Generic mod-group slice analyzer (cyclic group Z/mod, identity 0)
# ---------------------------------------------------------------------------

PAIRS_CACHE = {}


def pair_lists(b):
    key = b
    if key not in PAIRS_CACHE:
        PAIRS_CACHE[key] = (local_pairs(b), local_pairs(b - 1))
    return PAIRS_CACHE[key]


def analyze_mod_tuple(u, mod, b):
    """u is fixed tuple of length 3b-1 in Z/mod (moving original index 0 removed)."""
    vals0 = u[:b - 1]
    v1 = u[b - 1:2 * b - 1]
    v2 = u[2 * b - 1:3 * b - 1]
    pb, pbm1 = pair_lists(b)
    p1 = [(v1[i] + v1[j]) % mod for i, j in pb]
    p2 = [(v2[i] + v2[j]) % mod for i, j in pb]
    p0 = [(vals0[i] + vals0[j]) % mod for i, j in pbm1] if pbm1 else []
    comp_list = [(-(a + x + y)) % mod for a in vals0 for x in p1 for y in p2]
    comp_set = set(comp_list)
    base_hit = False
    if p0:
        set2 = set(p2)
        for x in p0:
            for y in p1:
                if (-(x + y)) % mod in set2:
                    base_hit = True
                    break
            if base_hit:
                break
    fixed_set = set(u)
    return dict(distinct=len(comp_set), base_hit=base_hit, compO=(0 in comp_set),
                comp_eq_fixed=bool(comp_set & fixed_set), comp_set=comp_set,
                comp_list=comp_list, fixed_set=fixed_set)


def make_fixed_mod(mode, mod, b, rng, base_patterns):
    m = 3 * b - 1
    if mode == "random":
        return [rng.randrange(mod) for _ in range(m)]
    if mode == "identical_per_color":
        c0, c1, c2 = rng.randrange(mod), rng.randrange(mod), rng.randrange(mod)
        return [c0] * (b - 1) + [c1] * b + [c2] * b
    if mode == "copy_colors":
        w = [rng.randrange(mod) for _ in range(b)]
        return w[1:] + w + w
    if mode == "dup_within":
        segs = []
        for n in (b - 1, b, b):
            if n == 0:
                continue
            h = max(1, n // 2)
            base = [rng.randrange(mod) for _ in range(h)]
            segs.extend(base[i % h] for i in range(n))
        return segs
    if mode == "small_subgroup":
        vals = [0, 1 % mod]
        if mod > 2:
            vals.append((mod - 1) % mod)
        return [rng.choice(vals) for _ in range(m)]
    if mode == "all_zero":
        return [0] * m
    if mode == "forced_base_hit":
        u = [rng.randrange(mod) for _ in range(m)]
        if base_patterns:
            pat = base_patterns[0]
            q = pat[-1]
            s = sum(u[j] for j in pat[:-1]) % mod
            u[q] = (-s) % mod
        return u
    raise ValueError(mode)


def sample_mod_group(mod, b, trials, seed, mode, base_patterns):
    rng = random.Random(seed)
    N1 = (b - 1) * (b * (b - 1) // 2) ** 2
    sumD = 0
    maxD = 0
    nbase = nall = ngen = nO = neq = 0
    sum_sign_pairs = 0
    for _ in range(trials):
        u = make_fixed_mod(mode, mod, b, rng, base_patterns)
        r = analyze_mod_tuple(u, mod, b)
        D = r["distinct"]
        sumD += D
        if D > maxD:
            maxD = D
        if r["base_hit"]:
            nbase += 1
        if (not r["base_hit"]) and D == N1:
            nall += 1
            if not r["compO"]:
                ngen += 1
        if r["compO"]:
            nO += 1
        if r["comp_eq_fixed"]:
            neq += 1
        cs = r["comp_set"]
        sp = 0
        selfn = 0
        for c in cs:
            nc = (-c) % mod
            if nc == c:
                if c != 0:
                    selfn += 1
            elif nc in cs and c < nc:
                sp += 1
        sum_sign_pairs += sp
    return dict(trials=trials, avgD=sumD / trials, maxD=maxD, base= nbase / trials,
                all_nonhit=nall / trials, affine_gen=ngen / trials,
                compO=nO / trials, eqfix=neq / trials,
                sign_pairs=sum_sign_pairs / trials)


# ---------------------------------------------------------------------------
# SECTION 2: exact additive F_p enumeration and random/repeated slices
# ---------------------------------------------------------------------------

hr("SECTION 2. ABSTRACT ADDITIVE F_p: EXACT SMALL-FIELD ENUMERATION AND RANDOM/REPEATED SLICES [EXACT/TOY]")


def exact_additive(p, b):
    pb, pbm1 = pair_lists(b)
    N1 = (b - 1) * (b * (b - 1) // 2) ** 2
    total = p ** (3 * b - 1)
    sumD = 0
    maxD = 0
    hist = Counter()
    nbase = nall = ngen = nO = 0
    for u in itertools.product(range(p), repeat=3 * b - 1):
        vals0 = u[:b - 1]
        v1 = u[b - 1:2 * b - 1]
        v2 = u[2 * b - 1:3 * b - 1]
        p1 = [(v1[i] + v1[j]) % p for i, j in pb]
        p2 = [(v2[i] + v2[j]) % p for i, j in pb]
        p0 = [(vals0[i] + vals0[j]) % p for i, j in pbm1] if pbm1 else []
        cset = set()
        for a in vals0:
            for x in p1:
                ax = (a + x) % p
                for y in p2:
                    cset.add((-ax - y) % p)
        D = len(cset)
        sumD += D
        hist[D] += 1
        if D > maxD:
            maxD = D
        bh = False
        if p0:
            s2 = set(p2)
            for x in p0:
                for y in p1:
                    if (-(x + y)) % p in s2:
                        bh = True
                        break
                if bh:
                    break
        if bh:
            nbase += 1
        if (not bh) and D == N1:
            nall += 1
            if 0 not in cset:
                ngen += 1
        if 0 in cset:
            nO += 1
    return dict(p=p, b=b, total=total, N=N1, avgD=sumD / total, maxD=maxD,
                hist=dict(sorted(hist.items())), base=nbase, all_nonhit=nall,
                affine_gen=ngen, compO=nO)


EXACT_CASES = [(2, 2), (2, 3), (2, 4), (3, 2), (3, 3), (3, 4),
               (5, 2), (5, 3), (7, 2)]
exact_add = {}
print("Exact enumeration over ALL p^(3b-1) fixed-other tuples in additive group F_p.")
print("N1=(b-1)C(b,2)^2; base_hit = fixed tuple already contains a mixed hit not using v;")
print("allD_nonhit = (not base_hit and distinct completions == N1); affine_gen additionally excludes O completion.")
print("%-3s %3s %5s %11s %7s %7s %7s %10s %9s %9s %9s" %
      ("p", "b", "N1", "tuples", "avgD", "maxD", "p>N1?", "base_hit", "allD_nh", "aff_gen", "compO"))
for p, b in EXACT_CASES:
    r = exact_additive(p, b)
    exact_add[(p, b)] = r
    print("%-3d %3d %5d %11d %7.4f %7d %7s %10d %9d %9d %9d" %
          (p, b, r["N"], r["total"], r["avgD"], r["maxD"], "YES" if p > r["N"] else "NO",
           r["base"], r["all_nonhit"], r["affine_gen"], r["compO"]))
    if p <= 3:
        print("      distinct-count histogram: %s" % r["hist"])
print()
print("Key exact observations [EXACT]:")
r22 = exact_add[(2, 2)]
r23 = exact_add[(2, 3)]
r24 = exact_add[(2, 4)]
r33 = exact_add[(3, 3)]
r34 = exact_add[(3, 4)]
r53 = exact_add[(5, 3)]
print("  b=2,N1=1: every fixed 5-tuple has exactly one completion; compO=(p^(3b-1))/p exact (e.g. %d/%d for p=2) [OK]"
      % (r22["compO"], r22["total"]))
print("  p=2,b=3 (2|18): max distinct=%d <=p=2; base_hit=%d/%d=%.5f; allD_nonhit=%d; compO=%d."
      % (r23["maxD"], r23["base"], r23["total"], r23["base"] / r23["total"],
         r23["all_nonhit"], r23["compO"]))
print("  p=2,b=4 (2|108): max distinct=%d; base_hit=%d/%d=1.000 (EVERY fixed tuple already hits without v);"
      % (r24["maxD"], r24["base"], r24["total"]))
print("    allD_nonhit=%d; full incidence product restricted to every F_2-slice is identically zero."
      % r24["all_nonhit"])
print("  p=3,b=3 (3|18): max distinct=%d<=3; base_hit=%d/%d=%.5f; avgD=%.4f; allD_nonhit=%d."
      % (r33["maxD"], r33["base"], r33["total"], r33["base"] / r33["total"],
         r33["avgD"], r33["all_nonhit"]))
print("  p=3,b=4 (3|108): max distinct=%d<=3; allD_nonhit=%d (pigeonhole N1=108>3); base_hit=%d/%d=%.5f."
      % (r34["maxD"], r34["all_nonhit"], r34["base"], r34["total"], r34["base"] / r34["total"]))
print("  p=5,b=3 (p=5<N1=18): allD_nonhit=%d; base_hit=%d/%d=%.5f; avgD=%.4f."
      % (r53["all_nonhit"], r53["base"], r53["total"],
         r53["base"] / r53["total"], r53["avgD"]))
print("  p=7,b=2: compO=%d/%d=1/7 exact." % (exact_add[(7, 2)]["compO"], exact_add[(7, 2)]["total"]))
print("  Characteristic dividing N1 (2,3) does NOT merge symbolic generic completions over F_p(u);")
print("  on F_p-points it only caps distinct completions by p and creates collision/base-hit exceptions.")

print()
print("Sampling additive F_p random slices as p grows (b=3,4; 1200 trials each; finite-field transition):")
print("%-6s %3s %6s %8s %7s %7s %9s %9s %9s %9s" %
      ("p", "b", "trials", "N1", "avgD", "maxD", "allD_nh", "aff_gen", "base_hit", "compO"))
for b in (3, 4):
    _, contain_b, base_b = support_patterns(b)
    for idx, p in enumerate([5, 11, 23, 43, 67, 101, 211, 509, 1009, 5003, 10007, 100003]):
        if (p, b) in exact_add and p <= 7:
            continue
        trials = 1200 if b == 3 else 1000
        if p >= 5003:
            trials = 2000 if b == 4 else 1500
        r = sample_mod_group(p, b, trials, SEED + 100 * b + idx, "random", base_b)
        print("%-6d %3d %6d %8d %7.3f %7d %9.4f %9.4f %9.4f %9.4f" %
              (p, b, trials, (b - 1) * (b * (b - 1) // 2) ** 2, r["avgD"], r["maxD"],
               r["all_nonhit"], r["affine_gen"], r["base"], r["compO"]))

print()
print("Mode comparison in additive F_p (random vs repeated/degenerate fixed inputs):")
print("Modes: random, identical_per_color, copy_colors, dup_within, small_subgroup, forced_base_hit, all_zero.")
MODE_LIST = ["random", "identical_per_color", "copy_colors", "dup_within",
             "small_subgroup", "forced_base_hit", "all_zero"]
for p, b, trials in [(23, 4, 800), (10007, 3, 800), (100003, 4, 800)]:
    _, _, base_b = support_patterns(b)
    N1 = (b - 1) * (b * (b - 1) // 2) ** 2
    print()
    print("  F_%d, b=%d, N1=%d, trials=%d:" % (p, b, N1, trials))
    print("  %-20s %8s %6s %9s %9s %9s %9s %9s" %
          ("mode", "avgD", "maxD", "allD_nh", "aff_gen", "base_hit", "compO", "eqfix"))
    for mi, mode in enumerate(MODE_LIST):
        r = sample_mod_group(p, b, trials, SEED + 3000 + 17 * mi + p + b, mode, base_b)
        print("  %-20s %8.3f %6d %9.4f %9.4f %9.4f %9.4f %9.4f" %
              (mode, r["avgD"], r["maxD"], r["all_nonhit"], r["affine_gen"],
               r["base"], r["compO"], r["eqfix"]))
print("Repeated inputs collapse completion diversity, often force base_hit (slice subset H, product")
print("identically zero) or O completion; they are not generic slices.")

# ---------------------------------------------------------------------------
# Slice polynomials, char-p derivative, zero-on-slice controls, candidate tests
# ---------------------------------------------------------------------------

print()
print("Slice product/incidence polynomial controls in additive F_p [EXACT]:")


def poly_mul_linear(poly, c, p):
    new = [0] * (len(poly) + 1)
    for k, val in enumerate(poly):
        new[k] = (new[k] - c * val) % p
        new[k + 1] = (new[k + 1] + val) % p
    return new


def poly_from_completions(comps, p):
    poly = [1]
    for c in comps:
        poly = poly_mul_linear(poly, c % p, p)
    return poly


def poly_deriv_zero(poly, p):
    # derivative coefficient of z^(k-1) is k*poly[k]
    return all((k * poly[k]) % p == 0 for k in range(1, len(poly)))


def eval_poly(poly, c, p):
    val = 0
    for coeff in reversed(poly):
        val = (val * c + coeff) % p
    return val


def find_add_slice(p, b, want_base_hit, seed, trials=5000):
    rng = random.Random(seed)
    _, _, base_b = support_patterns(b)
    N1 = (b - 1) * (b * (b - 1) // 2) ** 2
    for _ in range(trials):
        u = [rng.randrange(p) for _ in range(3 * b - 1)]
        r = analyze_mod_tuple(u, p, b)
        ok = (r["base_hit"] == want_base_hit)
        if not want_base_hit:
            ok = ok and r["distinct"] == N1 and (not r["compO"])
        if ok:
            return u, r
    return None, None


# generic non-hit slice p=10007,b=4
while True:
    u_gen, r_gen = find_add_slice(10007, 4, False, SEED + 7001)
    if u_gen is not None:
        break
# choose nonhit slice with derivative zero in char 3 (search random; nonhit fraction ~0.0012)
u_c3 = None
r_c3 = None
rngc = random.Random(SEED + 7103)
for _ in range(20000):
    u = [rngc.randrange(3) for _ in range(11)]
    r = analyze_mod_tuple(u, 3, 4)
    if not r["base_hit"]:
        poly = poly_from_completions(r["comp_list"], 3)
        if poly_deriv_zero(poly, 3):
            u_c3, r_c3 = u, r
            break
        if r_c3 is None:  # fallback nonhit sample even if derivative not zero
            u_c3, r_c3 = u, r
# char 2: b=4 has EVERY slice base-hit (exact 2048/2048); use b=3 where 8/256 slices are nonhit
u_c2 = None
r_c2 = None
for u_try in itertools.product(range(2), repeat=8):
    r = analyze_mod_tuple(u_try, 2, 3)
    if not r["base_hit"]:
        poly = poly_from_completions(r["comp_list"], 2)
        if poly_deriv_zero(poly, 2):
            u_c2, r_c2 = list(u_try), r
            break
        if r_c2 is None:
            u_c2, r_c2 = list(u_try), r

examples = [("generic p=10007,b=4", u_gen, r_gen, 10007, 4),
            ("char3 p=3,b=4", u_c3, r_c3, 3, 4),
            ("char2 p=2,b=3", u_c2, r_c2, 2, 3)]
for label, u, r, p, b_ex in examples:
    if u is None:
        print("  %s: no non-hit example found" % label)
        continue
    poly = poly_from_completions(r["comp_list"], p)
    deg = len(poly) - 1
    counts = Counter(r["comp_list"])
    deriv_zero = poly_deriv_zero(poly, p)
    if len(counts) <= 8:
        mult_desc = "root multiplicities %s" % dict(sorted(counts.items()))
    else:
        mult_desc = "%d distinct roots, multiplicities %s" % (
            len(counts), sorted(set(counts.values())))
    print("  %s: base_hit=%s distinct D=%d deg Q_contain=%d; %s; derivative_zero=%s"
          % (label, r["base_hit"], r["distinct"], deg, mult_desc, deriv_zero))
    # Verify every distinct completion is a root of Q_contain
    for c in set(r["comp_list"]):
        val = 0
        for coeff in reversed(poly):
            val = (val * c + coeff) % p
        assert val == 0
    print("      Q_contain(z)=prod_{S containing v}(z+T_S) has degree %d; root count distinct=%d."
          % (deg, len(set(r["comp_list"]))))
    if not r["base_hit"]:
        # full incidence product over all supports: constant from base supports nonzero here
        base_const = 1
        for pat in support_patterns(b_ex)[2]:
            base_const = (base_const * (sum(u[j] for j in pat) % p)) % p
        print("      base-support factor product C0=%d (nonzero => full product C0*Q_contain nonzero)"
              % base_const)
    else:
        print("      base_hit=true => some factor with support not containing v is 0; full product ≡0 on slice")
print("  Note p=2,b=4: exact enumeration shows base_hit in ALL 2048 fixed tuples, so every F_2-slice is")
print("  contained in H and every universal vanishing certificate restricts to the zero polynomial.")
print("  A zero polynomial/constant-zero function is identically zero on every slice (control, no bound).")
# Explicit base-hit example via forced slice at p=10007,b=4
_, _, base_b4 = support_patterns(4)
rng_hit = random.Random(SEED + 7111)
u_hit = make_fixed_mod("forced_base_hit", 10007, 4, rng_hit, base_b4)
r_hit = analyze_mod_tuple(u_hit, 10007, 4)
assert r_hit["base_hit"]
print("  forced_base_hit slice (p=10007,b=4): base_hit=True, D=%d; full incidence product constant C0=0 =>"
      % r_hit["distinct"])
print("  restriction is the ZERO polynomial identically on E (slice contained in H); zero count gives no degree info.")

print()
print("Small-field zero-on-all-points controls and low-degree candidate tests [EXACT]:")
print("  In additive F_p, z^p-z vanishes at every field element with degree p (zero as a function on F_p).")
for p in (2, 3, 5, 7):
    assert all((pow(x, p, p) - x) % p == 0 for x in range(p))
print("  Verified z^p-z=0 for all x in F_p for p=2,3,5,7. If completions cover all F_p (e.g. p=3,b=4),")
print("  a nonzero degree-p polynomial vanishes on them even though N1=108>p; only D<=p distinct points exist.")
print("  On E(F_p), x^p-x vanishes at every affine F_p-point of E (x in F_p), degree p, pole order 2p;")
print("  number of affine F_p-points is N_E-1 <= 2p by Hasse (checked on tiny curves in Section 3).")
print("  Candidate low-degree polynomials on a generic additive slice with D=N1=108<p=10007:")
comps = sorted(r_gen["comp_set"])
# product over all but last completion
poly_sub = poly_from_completions(comps[:-1], 10007)
missed = [c for c in comps if eval_poly(poly_sub, c, 10007) != 0]
print("  product over 107 of 108 completion factors: degree=%d, misses=%d completion(s) [fails universal vanish]."
      % (len(poly_sub) - 1, len(missed)))
# single factor candidate
single_miss = sum(1 for c in comps if (c - comps[0]) % 10007 != 0)
print("  single linear factor z-c_0: degree=1, misses=%d/108 completions [fails]." % single_miss)
print("  product over all 108 distinct completions: degree=108, vanishes at all; any nonzero degree<108")
print("  polynomial over F_10007 cannot (at most degree roots).  Lower bound tight on this slice.")

# ---------------------------------------------------------------------------
# Elliptic curve arithmetic helpers
# ---------------------------------------------------------------------------

def ec_add(P, Q, a, p):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = ((3 * x1 * x1 + a) % p) * pow((2 * y1) % p, -1, p) % p
    else:
        lam = ((y2 - y1) % p) * pow((x2 - x1) % p, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_neg(P, p):
    if P is None:
        return None
    return (P[0], (-P[1]) % p)


def ec_mul(k, P, a, p):
    R = None
    Q = P
    while k > 0:
        if k & 1:
            R = ec_add(R, Q, a, p)
        Q = ec_add(Q, Q, a, p)
        k >>= 1
    return R


def sqrt_table(p):
    sq = [None] * p
    for y in range(p):
        r = (y * y) % p
        if sq[r] is None:
            sq[r] = y
    return sq


def point_count(p, a, b):
    cnt = 1
    for x in range(p):
        rhs = (x * x * x + a * x + b) % p
        if rhs == 0:
            cnt += 1
        elif pow(rhs, (p - 1) // 2, p) == 1:
            cnt += 2
    return cnt


def find_ordinary_curve(p, forced=None):
    if forced is not None:
        a, b = forced
        disc = (4 * a ** 3 + 27 * b ** 2) % p
        assert disc != 0
        N = point_count(p, a, b)
        trace = p + 1 - N
        assert trace != 0 and trace % p != 0
        return dict(p=p, a=a, b=b, N=N, trace=trace)
    for a in range(1, min(5, p)):
        for b in range(1, min(5, p)):
            disc = (4 * a ** 3 + 27 * b ** 2) % p
            if disc == 0:
                continue
            N = point_count(p, a, b)
            trace = p + 1 - N
            if trace != 0 and trace % p != 0:
                return dict(p=p, a=a, b=b, N=N, trace=trace)
    raise RuntimeError("no curve found p=%d" % p)


def build_group_table(p, a, b):
    pts = [None]
    sq = sqrt_table(p)
    for x in range(p):
        rhs = (x * x * x + a * x + b) % p
        if rhs == 0:
            pts.append((x, 0))
        elif pow(rhs, (p - 1) // 2, p) == 1:
            y0 = sq[rhs]
            if y0 is None:
                y0 = (p - y0) % p
            pts.append((x, y0))
            pts.append((x, (-y0) % p))
    idx = {pt: i for i, pt in enumerate(pts)}
    assert len(idx) == len(pts)
    N = len(pts)
    add = [[0] * N for _ in range(N)]
    for i in range(N):
        Pi = pts[i]
        for j in range(N):
            Pj = pts[j]
            add[i][j] = idx[ec_add(Pi, Pj, a, p)]
    neg = [idx[ec_neg(pt, p)] for pt in pts]
    # element orders
    orders = [1]
    for i in range(1, N):
        cur = 0
        k = 0
        while True:
            cur = add[cur][i]
            k += 1
            if cur == 0:
                break
        orders.append(k)
    assert all(N % o == 0 for o in orders)
    assert max(orders) <= N
    return dict(pts=pts, idx=idx, N=N, add=add, neg=neg, orders=orders,
                exponent=max(orders), cyclic=(max(orders) == N))


def table_add_many(add, indices):
    acc = 0
    for i in indices:
        acc = add[acc][i]
    return acc


def analyze_table_tuple(u, add, neg, b):
    contain = support_patterns(b)[1]
    base = support_patterns(b)[2]
    comp_list = []
    for pat in contain:
        T = table_add_many(add, [u[j] for j in pat])
        comp_list.append(neg[T])
    comp_set = set(comp_list)
    base_hit = False
    for pat in base:
        if table_add_many(add, [u[j] for j in pat]) == 0:
            base_hit = True
            break
    fixed_set = set(u)
    return dict(distinct=len(comp_set), base_hit=base_hit, compO=(0 in comp_set),
                comp_eq_fixed=bool(comp_set & fixed_set), comp_set=comp_set,
                comp_list=comp_list)


def exact_curve_b2(curve):
    table = build_group_table(curve["p"], curve["a"], curve["b"])
    N = table["N"]
    add = table["add"]
    neg = table["neg"]
    contain = support_patterns(2)[1]
    assert len(contain) == 1
    pat = contain[0]
    total = 0
    compO = 0
    comp_eq_fixed = 0
    allok = True
    for u in itertools.product(range(N), repeat=5):
        total += 1
        T = table_add_many(add, u)
        comp = neg[T]
        if comp == 0:
            compO += 1
        if comp in set(u):
            comp_eq_fixed += 1
        if add[T][comp] != 0:
            allok = False
    assert total == N ** 5 and allok and compO * N == total
    return dict(N=N, total=total, compO=compO, comp_eq_fixed=comp_eq_fixed, allok=allok)


def sample_table_curve(table, b, trials, seed, mode="random"):
    rng = random.Random(seed)
    add, neg, N = table["add"], table["neg"], table["N"]
    N1 = (b - 1) * (b * (b - 1) // 2) ** 2
    base_patterns = support_patterns(b)[2]
    sumD = 0
    maxD = 0
    nbase = nall = ngen = nO = neq = 0
    for _ in range(trials):
        u = make_fixed_mod(mode, N, b, rng, base_patterns)
        r = analyze_table_tuple(u, add, neg, b)
        D = r["distinct"]
        sumD += D
        if D > maxD:
            maxD = D
        if r["base_hit"]:
            nbase += 1
        if (not r["base_hit"]) and D == N1:
            nall += 1
            if not r["compO"]:
                ngen += 1
        if r["compO"]:
            nO += 1
        if r["comp_eq_fixed"]:
            neq += 1
    return dict(trials=trials, avgD=sumD / trials, maxD=maxD, base=nbase / trials,
                all_nonhit=nall / trials, affine_gen=ngen / trials,
                compO=nO / trials, eqfix=neq / trials)


# ---------------------------------------------------------------------------
# SECTION 3: actual elliptic curves, torsion, and ordinary prime-order curves
# ---------------------------------------------------------------------------

hr("SECTION 3. ACTUAL ELLIPTIC CURVES: TORSION, EXACT TINY CURVES, AND PRIME-ORDER CURVES [EXACT/TOY]")

# Tiny curves with real point/addition tables
TINY_PS = [5, 7, 11, 13, 17, 19, 23, 29, 37, 43, 53, 67, 83, 97]
print("Tiny ordinary curves over F_p with full real group law table; structure from element orders.")
print("%-4s %-8s %4s %5s %6s %8s %8s %-12s" %
      ("p", "curve", "N", "trace", "expon", "cyclic", "orders", "notes"))
tiny_curves = []
for idx_p, p in enumerate(TINY_PS):
    forced = (p - 1, 0) if p == 5 else None  # y^2=x^3-x over F5: full 2-torsion, order 8
    c = find_ordinary_curve(p, forced)
    tab = build_group_table(p, c["a"], c["b"])
    assert tab["N"] == c["N"]
    c["table"] = tab
    c["structure"] = "cyclic" if tab["cyclic"] else "noncyclic"
    tiny_curves.append(c)
    ordhist = Counter(tab["orders"])
    note = ""
    if p == 5:
        note = "full 2-torsion Z/2xZ/4"
    print("%-4d y^2=x^3+%dx+%d %4d %5d %6d %8s %-12s %s" %
          (p, c["a"], c["b"], c["N"], c["trace"], tab["exponent"], str(tab["cyclic"]),
           str(dict(sorted(ordhist.items()))), note))

print()
print("Exact b=2 actual-curve base enumeration over ALL N_E^5 fixed-other tuples [EXACT]:")
print("N1=1 for b=2; one completion always exists in E(F_p) including O; count completion=O and collision with fixed inputs.")
print("%-4s %-12s %5s %10s %8s %10s %10s %8s" %
      ("p", "curve", "N_E", "tuples", "compO", "compO/N^5", "eq_fixed", "sum_ok"))
for c in tiny_curves:
    if c["p"] in (5, 7):
        r = exact_curve_b2(c)
        print("%-4d y^2=x^3+%dx+%d %5d %10d %8d %10.5f %10d %8s" %
              (c["p"], c["a"], c["b"], r["N"], r["total"], r["compO"],
               r["compO"] / r["total"], r["comp_eq_fixed"], str(r["allok"])))
        assert r["compO"] * r["N"] == r["total"]

print()
print("Random slices on tiny actual curves (300 trials/b; N1=18 for b=3, N1=108 for b=4):")
print("%-4s %3s %5s %-8s %6s %6s %7s %7s %8s %8s %8s" %
      ("p", "N_E", "trace", "struct", "b", "avgD", "maxD", "allD_nh", "base_hit", "compO", "eqfix"))
for idx_c, c in enumerate(tiny_curves):
    tab = c["table"]
    struct = "cyc" if tab["cyclic"] else "noncyc"
    for b in (3, 4):
        trials = 300 if b == 3 else 250
        r = sample_table_curve(tab, b, trials, SEED + 4000 + 31 * idx_c + b, "random")
        N1 = (b - 1) * (b * (b - 1) // 2) ** 2
        print("%-4d %3d %5d %-8s %6d %6.3f %6d %7.4f %7.4f %8.4f %8.4f" %
              (c["p"], tab["N"], c["trace"], struct, b, r["avgD"], r["maxD"],
               r["all_nonhit"], r["base"], r["compO"], r["eqfix"]))
print("On these tiny fields N_E < N1 (or N_E comparable to N1), so N1 distinct completions cannot occur;")
print("distinct counts are capped by N_E; base-hit slices are common and make the restriction identically zero.")

# explicit torsion-only slice on p=5 curve (full 2-torsion 2x2)
c5 = tiny_curves[0]
tab5 = c5["table"]
tors2 = [i for i in range(tab5["N"]) if tab5["orders"][i] <= 2]
assert len(tors2) == 4
rng_t = random.Random(SEED + 4405)
u_t = [rng_t.choice(tors2) for _ in range(3 * 4 - 1)]
rt = analyze_table_tuple(u_t, tab5["add"], tab5["neg"], 4)
print("Torsion-only slice p=5,b=4 on 2-torsion subgroup of size 4: entries from %s, distinct completions=%d<=4,"
      % (tors2, rt["distinct"]))
print("  base_hit=%s, completion_O=%s, N1=108; torsion confinement crushes completion diversity." % (rt["base_hit"], rt["compO"]))

# Frobenius/zero-on-all-F_p-points check on tiny curves
print()
print("Frobenius control x^p-x on tiny actual curves: vanishes at every affine F_p-point (degree p, pole 2p O).")
print("%-4s %5s %8s %8s %8s %8s" % ("p", "N_E", "affine", "2p", "Hasse_ok", "x^p-x=0"))
for c in tiny_curves[:6]:
    p = c["p"]
    tab = c["table"]
    assert all((pow(pt[0], p, p) - pt[0]) % p == 0 for pt in tab["pts"] if pt is not None)
    aff = tab["N"] - 1
    assert aff <= 2 * p
    print("%-4d %5d %8d %8d %8s %8s" % (p, tab["N"], aff, 2 * p, str(aff <= 2 * p), "True"))

# Prime-order ordinary curves (same catalog as C12-03, verified at runtime)
print()
print("Synthetic ordinary prime-order curves verified by Legendre point counting and generator order [EXACT]:")
CURVES = [
    dict(p=1709, a=3, b=5, r=1783),
    dict(p=8009, a=7, b=9, r=8087),
    dict(p=26003, a=9, b=4, r=26111),
]
for C in CURVES:
    p, a, b, r = C["p"], C["a"], C["b"], C["r"]
    assert is_prime(p) and is_prime(r)
    assert (4 * a ** 3 + 27 * b ** 2) % p != 0
    N = point_count(p, a, b)
    assert N == r
    trace = p + 1 - N
    assert trace != 0 and trace % p != 0
    sq = sqrt_table(p)
    P = None
    for x in range(p):
        rhs = (x * x * x + a * x + b) % p
        if rhs != 0 and pow(rhs, (p - 1) // 2, p) == 1 and sq[rhs] is not None:
            P = (x, sq[rhs])
            break
    assert P is not None and ec_mul(r, P, a, p) is None
    C["N"] = N
    C["trace"] = trace
    C["P"] = P
    print("  E: y^2=x^3+%dx+%d over F_%d: #E=r=%d (prime), trace=%d (ordinary), discrim!=0, P=%s, rP=O [OK]"
          % (a, b, p, N, trace, str(P)))
print("Prime-order group E(F_p) is cyclic of order r; scalar index mod r is exact group law [PROVED/EXACT].")

# random sampling on prime-order curves, b=2,3,4
print()
print("Random slices on prime-order ordinary curves (scalar group law mod r; 1200-1800 trials):")
print("%-6s %3s %5s %6s %8s %6s %7s %7s %9s %9s %9s %8s" %
      ("r", "p", "b", "trials", "N1", "avgD", "maxD", "allD_nh", "aff_gen", "base_hit", "compO", "eqfix"))
for ci, C in enumerate(CURVES):
    r = C["r"]
    for b in (2, 3, 4):
        _, _, base_b = support_patterns(b)
        trials = 1800 if b == 4 else 1200
        rr = sample_mod_group(r, b, trials, SEED + 5000 + 41 * ci + b, "random", base_b)
        N1 = (b - 1) * (b * (b - 1) // 2) ** 2
        print("%-6d %3d %5d %6d %8d %6.3f %7d %7.4f %9.4f %9.4f %9.4f %8.4f" %
              (r, C["p"], b, trials, N1, rr["avgD"], rr["maxD"], rr["all_nonhit"],
               rr["affine_gen"], rr["base"], rr["compO"], rr["eqfix"]))

# generic-existence union bound counts and threshold
print()
print("Finite-field generic-existence union bound [PROVED]: exceptional conditions on fixed u are nonzero")
print("homomorphisms G^{3b-1}->G with coefficients in {-1,0,1,2}; each has prob 1/|G| on a finite group G.")
print("Counts: pair collisions C(N1,2), base-hit S_not, completion O N1, completion=fixed N1(3b-1);")
print("also distinct collision hyperplanes and distinct eqfix hyperplanes in odd char (<= raw counts).")
print("%-3s %5s %7s %8s %10s %12s %14s %10s %12s" %
      ("b", "N1", "S_not", "C(N1,2)", "N1(3b-1)", "total_no_fixed", "total_with_fixed",
       "coll_forms", "distinct_total"))
for b in (2, 3, 4):
    M = b * (b - 1) // 2
    N1 = (b - 1) * M * M
    S_not = (b - 1) * (b - 2) // 2 * M * M
    c = N1 * (N1 - 1) // 2
    eqf = N1 * (3 * b - 1)
    tot0 = c + S_not + N1
    tot1 = tot0 + eqf
    cf = symbolic_info[b]["collision_p"][101]
    ef = symbolic_info[b]["eqfix_p"][101]
    dist_tot = cf + S_not + N1 + ef
    print("%-3d %5d %7d %8d %10d %12d %14d %10d %12d" %
          (b, N1, S_not, c, eqf, tot0, tot1, cf, dist_tot))
    if b == 4:
        assert tot1 == 7182 and dist_tot == 2271
print("At b=4, r=8087 > 7182 (raw) and > 2271 (distinct odd-char hyperplanes): a generic fixed tuple")
print("with 108 distinct completions, no base hit, no O, and no completion=fixed collision exists on E(F_8087).")
print("Random slices still hit collision/base/O exceptions with noticeable probability at p~N1^2 arithmetic")
print("size: for b=4 p=10007, 1263 distinct collision forms give ~1-exp(-1263/p)~12% collision rate.")
print("At target r~b^6, distinct collision forms ~ N1^2/2 ~ r^(5/3)/32 >> r; union bound fails, and")
print("random base collision probability ->1 even though geometric degree lower bound holds over F_p(u).")

# cyclic mode table at r=26111,b=4 and small r=1783,b=3
print()
print("Repeated/degenerate inputs vs random on actual prime-order groups (scalar=actual group law):")
for r_grp, b, trials, p_lab in [(26111, 4, 1000, 26003), (1783, 3, 1000, 1709)]:
    _, _, base_b = support_patterns(b)
    N1 = (b - 1) * (b * (b - 1) // 2) ** 2
    print()
    print("  curve p=%d,r=%d, b=%d,N1=%d,trials=%d:" % (p_lab, r_grp, b, N1, trials))
    print("  %-20s %8s %6s %9s %9s %9s %9s %9s %8s" %
          ("mode", "avgD", "maxD", "allD_nh", "aff_gen", "base_hit", "compO", "eqfix", "signpr"))
    for mi, mode in enumerate(MODE_LIST):
        rr = sample_mod_group(r_grp, b, trials, SEED + 6000 + 13 * mi + r_grp, mode, base_b)
        print("  %-20s %8.3f %6d %9.4f %9.4f %9.4f %9.4f %9.4f %8.3f" %
              (mode, rr["avgD"], rr["maxD"], rr["all_nonhit"], rr["affine_gen"],
               rr["base"], rr["compO"], rr["eqfix"], rr["sign_pairs"]))
print("Generic random slices have sign-pair collisions only as another special hyperplane condition; repeated")
print("inputs create many duplicates, base hits, O completions, and sign-paired completions.")

# ---------------------------------------------------------------------------
# SECTION 4: exact Riemann-Roch pole-bound verification on an actual curve
# ---------------------------------------------------------------------------

hr("SECTION 4. EXACT POLE-BOUND VERIFICATION BY RIEMANN-ROCH LINEAR ALGEBRA ON AN ACTUAL CURVE [EXACT]")

c_rr = CURVES[0]
p_rr, a_rr, r_rr, P_rr = c_rr["p"], c_rr["a"], c_rr["r"], c_rr["P"]
# multiples table k*P for actual coordinates
P_mul = [None] * r_rr
cur = None
for k in range(r_rr):
    P_mul[k] = cur
    cur = ec_add(cur, P_rr, a_rr, p_rr)
assert cur is None and P_mul[0] is None and all(P_mul[k] is not None for k in range(1, r_rr))


def basis_prefix_values(P, m, p):
    x, y = P
    vals = [1]
    # q=2 even -> x^(q/2); q odd -> x^((q-3)/2)*y; pole order q
    xp = 1
    for q in range(2, m + 1):
        if q % 2 == 0:
            vals.append(pow(x, q // 2, p))
        else:
            vals.append(pow(x, (q - 3) // 2, p) * y % p)
    return vals


def echelon_mod(mat, p, ncols):
    """Row echelon form; returns (rank, pivot_cols, echelon_matrix, pivot_vals)."""
    rows = len(mat)
    A = [row[:ncols] for row in mat]
    pivots = []
    rank = 0
    for c in range(ncols):
        piv = None
        for i in range(rank, rows):
            if A[i][c] % p:
                piv = i
                break
        if piv is None:
            continue
        if piv != rank:
            A[rank], A[piv] = A[piv], A[rank]
        inv = pow(A[rank][c] % p, -1, p)
        rowr = A[rank]
        for j in range(c, ncols):
            rowr[j] = (rowr[j] * inv) % p
        for i in range(rank + 1, rows):
            f = A[i][c] % p
            if f:
                rowi = A[i]
                for j in range(c, ncols):
                    rowi[j] = (rowi[j] - f * rowr[j]) % p
        pivots.append(c)
        rank += 1
        if rank == rows:
            break
    return rank, pivots, A


def null_vector_from_echelon(A, rank, pivots, ncols, p):
    if rank >= ncols:
        return None
    pivot_set = set(pivots)
    free = next(c for c in range(ncols) if c not in pivot_set)
    x = [0] * ncols
    x[free] = 1
    for i in range(rank - 1, -1, -1):
        c = pivots[i]
        s = 0
        row = A[i]
        for j in range(c + 1, ncols):
            if row[j] and x[j]:
                s = (s + row[j] * x[j]) % p
        # pivot normalized to 1
        x[c] = (-s) % p
    return x


print("Curve E: y^2=x^3+%dx+%d / F_%d, r=%d; actual coordinates via multiple table of P." % (a_rr, c_rr["b"], p_rr, r_rr))
print("For distinct affine completions P_1..P_D, L(mO) has basis 1 and pole order q=2..m (dim=m).")
print("Kernel of evaluation at D points = {f in L(mO): f(P_i)=0 all i}; nonzero kernel iff")
print("some nonzero f with pole degree <=m vanishes at all completions. Riemann-Roch predicts:")
print("  m=D-1: kernel 0 (no function pole<=D-1);  m=D: kernel 1 iff sum P_i=O else 0;")
print("  m=D+1: kernel 1 always (a function exists with pole degree exactly D+1, generically D).")
print()

rng_rr = random.Random(SEED + 8000)
for b in (3, 4):
    N1 = (b - 1) * (b * (b - 1) // 2) ** 2
    _, _, base_b = support_patterns(b)
    found = None
    for attempt in range(20000):
        u = [rng_rr.randrange(r_rr) for _ in range(3 * b - 1)]
        rr = analyze_mod_tuple(u, r_rr, b)
        if (not rr["base_hit"]) and rr["distinct"] == N1 and (not rr["compO"]):
            found = (u, rr, attempt + 1)
            break
    assert found is not None
    u, rr, attempts = found
    comps = sorted(rr["comp_set"])
    pts = [P_mul[c] for c in comps]
    D = len(pts)
    assert D == N1 and all(pt is not None for pt in pts)
    sum_comps = sum(comps) % r_rr
    # precompute basis evaluations up to D+1
    rows_full = [basis_prefix_values(pt, D + 1, p_rr) for pt in pts]
    ranks = {}
    kernels = {}
    for m in (D - 1, D, D + 1):
        mat = [row[:m] for row in rows_full]
        rank, pivots, A = echelon_mod(mat, p_rr, m)
        ker = m - rank
        ranks[m] = rank
        kernels[m] = ker
        if m == D + 1:
            vec = null_vector_from_echelon(A, rank, pivots, m, p_rr)
            assert vec is not None
            # verify function from null vector vanishes at all D points
            for row in rows_full:
                val = sum(row[j] * vec[j] for j in range(m)) % p_rr
                assert val == 0
    assert kernels[D - 1] == 0
    assert kernels[D] == (1 if sum_comps == 0 else 0)
    assert kernels[D + 1] == 1
    # x-only evaluation: no x-polynomial of degree < ceil(D/2)
    dlow = (D + 1) // 2 - 1
    matx = [[1] + [pow(pt[0], k, p_rr) for k in range(1, dlow + 1)] for pt in pts]
    rankx, pivx, Ax = echelon_mod(matx, p_rr, dlow + 1)
    assert rankx == dlow + 1  # full column rank => no nonzero x-poly degree <= dlow vanishes all D
    nx = len(set(pt[0] for pt in pts))
    assert (D + 1) // 2 <= nx <= D
    # line candidate: any linear polynomial has at most 3 zeros among points
    max_line_zeros = 0
    for _ in range(30):
        # random line through first completion point
        Acoef = rng_rr.randrange(1, p_rr)
        Bcoef = rng_rr.randrange(1, p_rr)
        # choose C so line passes through pts[0]
        x0, y0 = pts[0]
        Ccoef = (-Acoef * x0 - Bcoef * y0) % p_rr
        z = sum(1 for (x, y) in pts if (Acoef * x + Bcoef * y + Ccoef) % p_rr == 0)
        if z > max_line_zeros:
            max_line_zeros = z
        assert z <= 3
    print("b=%d: N1=D=%d; generic non-hit affine slice found after %d random tries (base_hit=False, compO=False)."
          % (b, D, attempts))
    print("  and sum(completions)=%d mod r => predicted m=D kernel=%d."
          % (sum_comps, 1 if sum_comps == 0 else 0))
    print("  L(mO) matrix evaluation (D rows, m cols) over F_%d:" % p_rr)
    for m in (D - 1, D, D + 1):
        print("    m=%3d: rank=%3d, cols=%3d, kernel_dim=%d [expected %d]"
              % (m, ranks[m], m, kernels[m], 0 if m == D - 1 else (1 if (m == D + 1 or sum_comps == 0) else 0)))
    print("  x-coordinate-only: distinct x-values nx=%d (>=ceil(D/2)=%d); no x-polynomial deg<=%d vanishes all D"
          % (nx, (D + 1) // 2, dlow))
    print("    (full column rank %d/%d); product over nx x-values has x-degree %d and vanishes all completions."
          % (rankx, dlow + 1, nx))
    print("  random affine line candidate: max zeros among completions=%d <=3 (Bezout); degree-1 fails for D=%d."
          % (max_line_zeros, D))
    print("  explicit kernel vector for m=D+1 gives nonzero f in L((D+1)O) vanishing at all %d points [verified]."
          % D)

# spot-check actual curve group law against scalar model on each prime-order curve
print()
print("Scalar-model spot checks using actual EC arithmetic (six-point sums on curve):")
for C in CURVES:
    p, a, b, r, P = C["p"], C["a"], C["b"], C["r"], C["P"]
    rng_s = random.Random(SEED + 8500 + p)
    b_supp = 4
    _, contain4, _ = support_patterns(b_supp)
    checks = 0
    for _ in range(4):
        u = [rng_s.randrange(r) for _ in range(3 * b_supp - 1)]
        pat = contain4[rng_s.randrange(len(contain4))]
        T = sum(u[j] for j in pat) % r
        comp = (-T) % r
        # actual points for the 5 fixed positions in pattern plus moving comp
        acc = None
        for j in pat:
            scalar = u[j]
            pt = None if scalar == 0 else ec_mul(scalar, P, a, p)
            acc = ec_add(acc, pt, a, p)
        ptc = None if comp == 0 else ec_mul(comp, P, a, p)
        acc = ec_add(acc, ptc, a, p)
        assert acc is None
        checks += 1
    print("  p=%d,r=%d: %d random support completions checked by actual 6-point EC sum = O [OK]" % (p, r, checks))

# ---------------------------------------------------------------------------
# SECTION 5: cost accounting and ceiling
# ---------------------------------------------------------------------------

hr("SECTION 5. COST ACCOUNTING, REPRESENTATION SIZE, BUDGET PROJECTION, AND CEILING")

M = None
# exact generic symbolic summary
for b in (2, 3, 4):
    o = symbolic_info[b]
    print("b=%d: supports S=%d; generic slice completions N1=%d; pole>=%d; poly deg>=%d; x-only deg>=%d;"
          % (b, o["S"], o["N"], o["N"], (o["N"] + 2) // 3, (o["N"] + 1) // 2))
    print("     S_not(base-hit conditions)=%d; collision conditions=C(N1,2)=%d; O=%d; fixed=%d; total=%d."
          % (o["S_not"], o["N"] * (o["N"] - 1) // 2, o["N"], o["N"] * (3 * b - 1),
             o["N"] * (o["N"] - 1) // 2 + o["S_not"] + o["N"] + o["N"] * (3 * b - 1)))
print()
print("Asymptotic at b=ceil(r^(1/6)), N=b^2 (integer b; audit only, NO algorithm or ECDLP claim):")
print("%-10s %7s %8s %10s %10s %11s %13s %12s" %
      ("r", "log2 r", "b", "log2 N", "N1", "log2 N1", "ceil(N1/3)", "log2 ceil/3"))
for rname, r in [("2^61-1", 2 ** 61 - 1), ("2^127-1", 2 ** 127 - 1), ("2^255-19", 2 ** 255 - 19)]:
    b = ceil_sixth_root(r)
    Mv = b * (b - 1) // 2
    N1 = (b - 1) * Mv * Mv
    c3 = (N1 + 2) // 3
    print("%-10s %7.2f %8d %10.2f %10d %11.2f %13d %12.2f" %
          (rname, math.log2(r), b, math.log2(b * b), N1, math.log2(N1), c3, math.log2(c3)))
print()
print("Resource ledger (public construction charged; all bit lengths actual log2 r ~ log2 p):")
print("  * Exception/genericity charge: generic-slice theorem excludes base_hit (S_not~r/8 conditions,")
print("    probability ~1/8 for random base at target b), completion collisions C(N1,2)~r^(5/3)/32,")
print("    completion O (N1 conditions), completion=fixed N1(3b-1). Over F_p target-scale random base")
print("    has ~r^(2/3)/32 expected completion collisions and ~11.7% base-hit slices; function-field")
print("    generic base avoids them symbolically. Repeated inputs force even more degeneracy.")
print("  * Per-variable degree: pole>=N1~r^(5/6)/4; affine polynomial deg>=ceil(N1/3)~0.083 N1;")
print("    x-only deg>=ceil(N1/2)~0.125 N1; rational P/Q sum of degs>=ceil(N1/3).")
print("  * Total/block degree: simple total degree>=ceil(N1/3); multihomogeneous block sum>=3b*ceil(N1/3)~r/4.")
print("  * Representation size: dense expanded polynomial with 6b affine variables and per-variable")
print("    degree d~N1/3 has at least (d+1)^(3b)-scale monomial box (astronomically larger than N);")
print("    factored exact product H=prod_e 1/x(s_e) stores S~r/8 factors (indices O(S log b) bits),")
print("    plus arithmetic for addition chains; zero-set exactly H, pole degree 2N1 (factor 2 above")
print("    pole bound; no extra zeros because 1/x vanishes only when sum=O).")
print("  * Evaluation: dense expansion evaluation >monomial count; factored product requires S factor")
print("    checks ~r (or pair formation 3M pair sums + M^2 hash join ~r^(2/3)); naive product is NOT")
print("    near-linear in M=N/2. A low-degree compression below pole N1 would need per-slice degree")
print("    <ceil(N1/3) (or <ceil(N1/2) x-only) and is rejected on any generic slice.")
print("  * Exception: slice with base_hit makes every vanishing certificate restrict identically")
print("    zero; zero/omitted-variable/Frobenius (x^p-x) functions also vanish on all F_p-points or")
print("    all affine points, so small-field pointwise counts cap at D and cannot enforce N1.")
print("  * Small-field cap: D(u)<=#E(F_p) generally; for random base E[D collisions]~C(N1,2)/|E|.")
print("    At target |E|~r, C(N1,2)~r^(5/3)>>r, so no random slice can realize N1 distinct completions,")
print("    while the degree bound on a geometric universal certificate survives via generic base over")
print("    F_p(u) (function-field/kbar argument), independent of characteristic dividing N1.")
print()
print("STOP / CEILING: this is a rejection rule for low-degree polynomial/rational compression at the")
print("original 3b inputs, before pair formation. It does NOT bound arithmetic-circuit time (powering")
print("is cheap; x^p-x or exponentiation can compute high-degree functions fast), does NOT prove a")
print("near-linear M detector or one-target budget N^(1+o(1)) algorithm, and makes NO O(n^(1/3)) or")
print("practical-ECDLP claim. Status of actual subquadratic detector remains [UNRESOLVED].")

print()
print("Elapsed seconds: %.3f" % (time.perf_counter() - T0))
print("Seed: %d. Standard library only. All assertions passed." % SEED)
