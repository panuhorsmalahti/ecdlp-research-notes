#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
C12-22 exact toy: optimize Hexagon one-root reconstruction blocks by measured
short-multiplier heights and root availability.

Deterministic, standard-library only.  Exact integer/Fraction arithmetic for
all block, LLL, certification and CRT decisions; floats only for printed logs.
No O(n^(1/3)), practical-ECDLP or generic-curve claim.

Run:  python -X utf8 c12_reconstruction_blocks_toy.py > c12_reconstruction_blocks_output.txt
"""
import sys
import math
import time
from fractions import Fraction

T0 = time.perf_counter()
ASSERTS = [0, 0]
FAILS = []


def check(cond, msg):
    if cond:
        ASSERTS[0] += 1
        return True
    ASSERTS[1] += 1
    FAILS.append(msg)
    print("  [FAIL] " + msg)
    return False


def section(title):
    print("\n" + "=" * 78)
    print(title)
    print("=" * 78)


# ----------------------------------------------------------------------
# small exact utilities
# ----------------------------------------------------------------------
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


def primes_upto(n):
    return [r for r in range(2, n + 1) if is_prime(r)]


def floor_log2(n):
    return n.bit_length() - 1


def ceil_log2(n):
    if n <= 1:
        return 0
    return (n - 1).bit_length()


def log2_int(n):
    return math.log2(n)


def poly_mul(a, b, mod=None):
    if not a or not b:
        return [0]
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x == 0:
            continue
        for j, y in enumerate(b):
            if y == 0:
                continue
            r[i + j] += x * y
    if mod is not None:
        r = [x % mod for x in r]
    return r


def poly_eval_mod(poly, x, mod):
    r = 0
    for c in reversed(poly):
        r = (r * x + c) % mod
    return r


def poly_mod_monic_mod(poly, f, mod):
    m = len(f) - 1
    r = [x % mod for x in poly]
    while len(r) < m:
        r.append(0)
    for d in range(len(r) - 1, m - 1, -1):
        c = r[d] % mod
        if c:
            for i in range(m):
                r[d - m + i] = (r[d - m + i] - c * f[i]) % mod
            r[d] = 0
    return r[:m]


def poly_mul_mod_monic(a, b, f):
    """Exact integer product modulo monic integer polynomial f (ascending)."""
    r = poly_mul(a, b)
    m = len(f) - 1
    for d in range(len(r) - 1, m - 1, -1):
        c = r[d]
        if c:
            for i in range(m):
                r[d - m + i] -= c * f[i]
            r[d] = 0
    r = r[:m]
    while len(r) < m:
        r.append(0)
    return r


def crt(residues, mods):
    x = 0
    M = 1
    for r, m in zip(residues, mods):
        k = ((r - x) % m) * pow(M % m, -1, m) % m
        x += M * k
        M *= m
    return x, M


def signed_crt(residues, mods):
    x, M = crt(residues, mods)
    if x > M // 2:
        x -= M
    return x, M


# ----------------------------------------------------------------------
# exact LLL over Z (rows), delta = 3/4 (same deterministic rule as C11-21)
# ----------------------------------------------------------------------
def nearest_int(fr):
    return (2 * fr.numerator + fr.denominator) // (2 * fr.denominator)


def gram_schmidt(B):
    n = len(B)
    m = len(B[0])
    Bstar = []
    mu = [[Fraction(0) for _ in range(n)] for _ in range(n)]
    Bnorm = []
    for i in range(n):
        v = [Fraction(x) for x in B[i]]
        for j in range(i):
            if Bnorm[j] == 0:
                muij = Fraction(0)
            else:
                muij = sum(Fraction(B[i][k]) * Bstar[j][k] for k in range(m)) / Bnorm[j]
            mu[i][j] = muij
            if muij:
                for k in range(m):
                    v[k] -= muij * Bstar[j][k]
        Bstar.append(v)
        Bnorm.append(sum(x * x for x in v))
    return Bstar, mu, Bnorm


def lll_reduce(B, delta=Fraction(3, 4)):
    B = [list(map(int, row)) for row in B]
    n = len(B)
    if n <= 1:
        return B
    Bstar, mu, Bnorm = gram_schmidt(B)
    k = 1
    guard = 0
    while k < n:
        guard += 1
        if guard > 100000:
            raise RuntimeError("LLL guard")
        for j in range(k - 1, -1, -1):
            q = nearest_int(mu[k][j])
            if q != 0:
                B[k] = [B[k][t] - q * B[j][t] for t in range(len(B[k]))]
                Bstar, mu, Bnorm = gram_schmidt(B)
        if Bnorm[k] >= (delta - mu[k][k - 1] * mu[k][k - 1]) * Bnorm[k - 1]:
            k += 1
        else:
            B[k], B[k - 1] = B[k - 1], B[k]
            Bstar, mu, Bnorm = gram_schmidt(B)
            k = max(k - 1, 1)
    return B


# ----------------------------------------------------------------------
# roots, blocks, multipliers
# ----------------------------------------------------------------------
def find_root_with_evals(F, r):
    """Direct trial scan t=0..r-1; returns (root or None, F-evaluations)."""
    for t in range(r):
        if poly_eval_mod(F, t, r) == 0:
            return t, t + 1
    return None, r


def root_scan(F, maxp, exclude=3):
    rows = []
    for r in primes_upto(maxp):
        if r == 2 or r == exclude:
            continue
        root, ev = find_root_with_evals(F, r)
        rows.append(dict(r=r, root=root, evals=ev))
    return rows


def usable_list(F, maxp, exclude=3, want=10):
    out = []
    for r in primes_upto(maxp):
        if r == 2 or r == exclude:
            continue
        root, _ = find_root_with_evals(F, r)
        if root is not None:
            out.append((r, root))
            if len(out) >= want:
                break
    return out


def quotient_CW(F, T, W, m):
    """C_W(Y)=(F(Y)-F(T))/(Y-T) mod W, monic degree m-1."""
    q = [0] * m
    q[m - 1] = 1
    for k in range(m - 2, -1, -1):
        q[k] = (F[k + 1] + T * q[k + 1]) % W
    return q


def check_annihilate(U, F, r, t):
    prod = poly_mul([(-t) % r, 1], [x % r for x in U], r)
    rem = poly_mod_monic_mod(prod, [x % r for x in F], r)
    return all(x % r == 0 for x in rem)


def block_build(F, block, m, p, A_nu):
    """Exact CRT root, C_W, LLL multiplier, identities and measured height."""
    assert block, "empty block"
    W = 1
    for r, t in block:
        W *= r
    mods = [r for r, t in block]
    roots = [t for r, t in block]
    T_W, _ = crt(roots, mods)
    ok_root = all(poly_eval_mod(F, T_W % r, r) == 0 for r, t in block)
    ok_root_T = all(T_W % r == t % r for r, t in block)
    q = quotient_CW(F, T_W, W, m)
    # (Y-T_W) C_W - (F - F(T_W)) == 0 mod W
    YTQ = poly_mul([(-T_W) % W, 1], q, W)
    FmT = poly_eval_mod(F, T_W, W)
    FF = [c % W for c in F]
    FF[0] = (FF[0] - FmT) % W
    ok_quot = all(((YTQ[i] if i < len(YTQ) else 0) - FF[i]) % W == 0
                  for i in range(m + 1))
    basis = []
    for i in range(m - 1):
        row = [0] * m
        row[i] = W
        basis.append(row)
    basis.append(q[:m])
    red = lll_reduce(basis, Fraction(3, 4))
    first_nonzero = any(x % p != 0 for x in red[0])
    U = None
    for row in red:
        if any(x % p != 0 for x in row):
            U = row
            break
    assert U is not None
    ann_ok = all(check_annihilate(U, F, r, t) for r, t in block)
    norm1 = sum(abs(x) for x in U)
    factor = (A_nu ** (2 * m - 2)) * norm1
    # exact integer form of A_nu^(2m-2)||U||_1 <= W^(1-1/(2m)):
    # factor^(2m) <= W^(2m-1)
    small_ok = factor ** (2 * m) <= W ** (2 * m - 1)
    credit = sum(floor_log2(r) for r, t in block)
    return dict(
        block=list(block), W=W, T_W=T_W, q=q, U=U, norm1=norm1,
        factor=factor, small_ok=small_ok, credit=credit,
        ok_root=ok_root, ok_root_T=ok_root_T, ok_quot=ok_quot,
        ann_ok=ann_ok, first_nonzero=first_nonzero,
        W_bits=W.bit_length(),
    )


def block_credit(block):
    return sum(floor_log2(r) for r, t in block)


def partition_masks(n):
    """All set partitions of {0,...,n-1}, as tuples of bitmasks."""
    out = []

    def rec(items):
        if not items:
            yield ()
            return
        first = items[0]
        rest = items[1:]
        for part in rec(rest):
            for i in range(len(part)):
                yield part[:i] + (part[i] | (1 << first),) + part[i + 1:]
            yield (1 << first,) + part

    out.extend(rec(list(range(n))))
    return out


def mask_to_items(mask, n):
    return [i for i in range(n) if (mask >> i) & 1]


def block_for_mask(cache, mask, Q):
    return [Q[i] for i in mask_to_items(mask, len(Q))]


def product_for_masks(cache, masks):
    prod = 1
    for mm in masks:
        prod *= cache[mm]["factor"]
    return prod


def A_for_masks(cache, masks, F, m):
    A = [1] + [0] * (m - 1)
    for mm in masks:
        A = poly_mul_mod_monic(A, cache[mm]["U"], F)
    return A


# ----------------------------------------------------------------------
# start
# ----------------------------------------------------------------------
section("C12-22 RECONSTRUCTION BLOCKS BY MEASURED HEIGHTS (exact toy, stdlib only)")
print("p=3, e=1, q=9, R=(Z/9Z)[X]/(X^2+1), k=F9, extension degree m=2")
print("PROVEN: algebra/inequality parts cited in the note; TOY: every number below is exact finite toy computation.")

p = 3
q = 9
m = 2
F = [1, 0, 1]          # F_0 = Y^2 + 1, monic; nu=0, F_nu = F
A_nu = 1               # max(1, nu*q + sum_{i<m}|a_i|) = max(1,1) = 1
H = 6                  # bit_length(||z_scalar||_1=38) = 6
G0 = 2 * m * (H + 3)   # 4*9 = 36
D0 = m + ceil_log2(m) + (2 * m - 2) * ceil_log2(A_nu)  # 2+1+0 = 3
h0 = 2 * m * D0        # 12

print("F_nu=[1,0,1]=Y^2+1, A_nu=%d, H=%d, G0=2m(H+3)=%d, D0=%d, h0=2mD0=%d"
      % (A_nu, H, G0, D0, h0))
check(F == [1, 0, 1] and A_nu == 1 and H == 6 and G0 == 36 and h0 == 12,
      "fixture parameters exact")

# scalar positive-control remainder: z = 2 + 9*(4X) = [2,36], mod 9 = scalar 2
z_scalar = [2, 36]
norm_z = sum(abs(c) for c in z_scalar)
check(norm_z == 38 and norm_z.bit_length() == H, "scalar z norm 38 has bit_length 6")
check([c % q for c in z_scalar] == [2, 0], "scalar z reduces to scalar 2 mod 9")

# intentionally non-scalar negative control: C11 arbitrary target H_arb=(1,2)
# z_arb = H_arb + 9*Z_lambda, where Z_lambda mod F = [0,4], hence z=[1,38].
z_arb = [1, 38]
check([c % q for c in z_arb] == [1, 2], "arbitrary z reduces to non-scalar (1,2) mod 9")
check(sum(abs(c) for c in z_arb).bit_length() == H, "arbitrary z same H=6, same block multipliers")

# ----------------------------------------------------------------------
section("1. ROOT AVAILABILITY: MISSING ROOTS AND ROOT-SCAN COST")
rows = root_scan(F, 89, exclude=3)
print("Candidate odd primes 5..89; direct scan t=0..r-1 for F(t)=t^2+1 mod r:")
print("  r  root  evals   r mod 4")
for row in rows:
    r = row["r"]
    print("  %2d %4s %5d      %d" %
          (r, "None" if row["root"] is None else str(row["root"]), row["evals"], r % 4))
ok_quad = all((row["root"] is not None) == (row["r"] % 4 == 1) for row in rows)
check(ok_quad, "for all candidate primes, root of Y^2+1 exists iff r=1 mod 4")

usable = [(row["r"], row["root"]) for row in rows if row["root"] is not None]
missing = [row["r"] for row in rows if row["root"] is None]
check([r for r, t in usable] == [5, 13, 17, 29, 37, 41, 53, 61, 73, 89],
      "first 10 usable primes exact")
check(missing == [7, 11, 19, 23, 31, 43, 47, 59, 67, 71, 79, 83],
      "missing-root primes exact")
check(len(usable) == 10 and len(missing) == 12, "usable 10, missing 12 among 22 candidates")

def scan_stats(upto):
    tot = 0
    cand = 0
    us = []
    miss = []
    for row in rows:
        if row["r"] > upto:
            break
        cand += 1
        tot += row["evals"]
        if row["root"] is None:
            miss.append(row["r"])
        else:
            us.append((row["r"], row["root"]))
    return tot, cand, us, miss

stats = {}
for lim in (37, 61, 89):
    stats[lim] = scan_stats(lim)
    tot, cand, us, miss = stats[lim]
    us_evals = sum(row["evals"] for row in rows if row["r"] <= lim and row["root"] is not None)
    miss_evals = sum(row["evals"] for row in rows if row["r"] <= lim and row["root"] is None)
    print("  collect usable primes <=%2d: candidates=%2d, F-evals=%3d "
          "(usable %3d, missing %3d), usable=%d, missing=%d"
          % (lim, cand, tot, us_evals, miss_evals, len(us), len(miss)))
    check(tot == us_evals + miss_evals, "root scan split adds up <=%d" % lim)
    check(len(us) == sum(1 for row in rows if row["r"] <= lim and row["root"] is not None),
          "usable count <=%d" % lim)
check(stats[37][0] == 125 and stats[61][0] == 320 and stats[89][0] == 683,
      "root-scan F-evaluations 125 (5 primes), 320 (8 primes), 683 (10 primes)")
check(stats[37][2] == usable[:5] and stats[61][2] == usable[:8] and stats[89][2] == usable[:10],
      "usable prefix sets exact at 5,8,10")
check(sum(1 for row in rows if row["r"] <= 61 and row["root"] is None) == 8,
      "8 missing roots before collecting Q8")

# missing-root rejection control: r=7 has no root; cannot form C_W at a root
root7, ev7 = find_root_with_evals(F, 7)
check(root7 is None and ev7 == 7, "missing-root prime 7 exhausts 7 trial evaluations")
check(poly_eval_mod(F, 0, 7) != 0, "pretending t=0 at missing-root prime 7 fails root equation")
print("  MISSING-ROOT CONTROL: r=7 -> root=None after 7 evaluations; t=0 gives F(0)=1 mod 7 !=0;")
print("  such a prime cannot enter T_W/C_W and must be skipped (root search charged).")

# root-choice control: alternate roots r-t for Q5 and Q8
def block_with_alt_roots(F, Q, m, p, A_nu, alt=False):
    blk = [(r, (r - t) % r if alt else t) for r, t in Q]
    return block_build(F, blk, m, p, A_nu)

Q5 = usable[:5]
Q8 = usable[:8]
alt5 = block_with_alt_roots(F, Q5, m, p, A_nu, alt=True)
least5 = block_build(F, Q5, m, p, A_nu)
alt8 = block_with_alt_roots(F, Q8, m, p, A_nu, alt=True)
least8 = block_build(F, Q8, m, p, A_nu)
check(alt5["norm1"] == least5["norm1"] == 1187, "Q5 alternate roots give same ||U||_1=1187")
check(alt8["norm1"] == least8["norm1"] == 458349, "Q8 alternate roots give same ||U||_1=458349")
check(alt5["ann_ok"] and alt8["ann_ok"], "alternate-root blocks still annihilate their chosen roots")
print("ROOT-CHOICE CONTROL: alternate roots r-t keep ||U_Q5||_1=%d, ||U_Q8||_1=%d (same measured height),"
      % (alt5["norm1"], alt8["norm1"]))
print("  and annihilation checks pass; roots still must be searched/canonicalized.")

# ----------------------------------------------------------------------
section("2. MEASURED-HEIGHT PREFIX: 5 PRIMES VS HEXAGON G0 RULE (10 PRIMES)")
# n = 2..5 single-block prefixes
prefixes = {}
print("Single-block prefix [first n usable primes] measured-height certification:")
print(" n primes                 P          log2P  ||U||1  F=log2(A^2||U||)  boundH  margin8  cert8 cert2  ||L||1 <P/2  CRT  scalar")
for n in (2, 3, 4, 5):
    Qn = usable[:n]
    bd = block_build(F, Qn, m, p, A_nu)
    P = bd["W"]
    L = poly_mul_mod_monic(bd["U"], z_scalar, F)
    normL = sum(abs(c) for c in L)
    bound = (2 ** H) * bd["factor"]
    cert8 = 8 * bound < P
    cert2 = 2 * bound < P
    margin8 = math.log2(P) - 3 - H - math.log2(bd["factor"])
    norm_ok = 2 * normL < P
    # residues and signed CRT for every prime by one scalar evaluation per prime
    scalar_vals = [poly_eval_mod(z_scalar, t, r) for r, t in Qn]
    check(len(scalar_vals) == n, "one scalar eval per prime n=%d" % n)
    # select coordinate j with A_j coprime to p
    j = next(jj for jj in range(m) if bd["U"][jj] % p != 0)
    a_j = bd["U"][j]
    c_j = L[j]
    # residue relation for all coordinates at all primes
    rel_ok = True
    for idx, (r, t) in enumerate(Qn):
        for coord in range(m):
            if L[coord] % r != (bd["U"][coord] % r) * scalar_vals[idx] % r:
                rel_ok = False
    check(rel_ok, "residue relation [X^i]L = A_i Z(t_r) mod r holds n=%d" % n)
    res = [(a_j % r) * scalar_vals[idx] % r for idx, (r, t) in enumerate(Qn)]
    mods = [r for r, t in Qn]
    c_hat, P2 = signed_crt(res, mods)
    crt_match = (c_hat == c_j)
    s_hat = (c_hat * pow(a_j % q, -1, q)) % q if a_j % p != 0 else None
    prefixes[n] = dict(bd=bd, P=P, L=L, normL=normL, bound=bound, cert8=cert8,
                       cert2=cert2, margin8=margin8, c_j=c_j, c_hat=c_hat,
                       crt_match=crt_match, s_hat=s_hat, j=j, rel_ok=rel_ok,
                       norm_ok=norm_ok, scalar_evals=n)
    print(" %d %-22s %11d %6.3f %6d %13.4f %8d %8.3f  %-5s %-5s %8d %-6s %-5s %s"
          % (n, str([r for r, t in Qn]), P, math.log2(P), bd["norm1"],
             math.log2(bd["factor"]), bound, margin8,
             str(cert8), str(cert2), normL, str(norm_ok), str(crt_match), str(s_hat)))
    check(normL <= bound, "growth bound ||L||_1 <= 2^H prod factor n=%d" % n)
check(prefixes[5]["cert8"] and prefixes[5]["cert2"], "5-prime measured prefix certifies P/8 and P/2")
check(prefixes[5]["crt_match"] and prefixes[5]["s_hat"] == 2, "5-prime prefix reconstructs scalar s=2 exactly")
check(not prefixes[4]["cert8"] and prefixes[4]["cert2"],
      "4-prime prefix fails paper P/8 margin but passes exact P/2 uniqueness certificate")
check(not prefixes[3]["cert2"] and not prefixes[3]["cert8"], "3-prime prefix fails both certificates")
check(not prefixes[2]["cert8"] and not prefixes[2]["cert2"] and not prefixes[2]["norm_ok"],
      "2-prime prefix fails certificates and actual modulus bound")
check(prefixes[5]["bd"]["small_ok"], "5-prime single block satisfies Hexagon per-block smallness inequality")
check(prefixes[5]["bd"]["credit"] >= h0, "5-prime single block credit >= h0=12")
check(prefixes[5]["bd"]["credit"] == 18, "5-prime block credit=18")
print("  5-prime block exact paper checks: credit=%d>=h0=%d; smallness lhs^4=%d <= W^3=%d: %s"
      % (prefixes[5]["bd"]["credit"], h0,
         prefixes[5]["bd"]["factor"] ** (2 * m), prefixes[5]["bd"]["W"] ** (2 * m - 1),
         prefixes[5]["bd"]["small_ok"]))
margin4_p2 = math.log2(prefixes[4]["P"]) - 1 - H - math.log2(prefixes[4]["bd"]["factor"])
print("  4-prime P/8 fails by %.3f bits; exact P/2 margin %.3f bits; post-hoc CRT c_j match=%s, s_hat=%s"
      % (-prefixes[4]["margin8"], margin4_p2,
         prefixes[4]["crt_match"], prefixes[4]["s_hat"]))
print("  (4-prime exact-CRT recovery is not a P/8 paper certificate; actual |c_j| happened to fit.)")

# Hexagon greedy G0 rule on same usable prime stream
blocks_greedy = []
idx = 0
cur = []
cur_credit = 0
total_credit = 0
while total_credit < G0:
    while cur_credit < h0:
        cur.append(usable[idx])
        cur_credit += floor_log2(usable[idx][0])
        idx += 1
    blocks_greedy.append((list(cur), cur_credit))
    total_credit += cur_credit
    cur = []
    cur_credit = 0

greedy_primes = [(r, t) for blk, cr in blocks_greedy for r, t in blk]
check(len(blocks_greedy) == 3, "Hexagon greedy G0 rule gives 3 blocks")
check([[r for r, t in blk] for blk, cr in blocks_greedy] ==
      [[5, 13, 17, 29], [37, 41, 53], [61, 73, 89]], "greedy blocks exact")
check([cr for blk, cr in blocks_greedy] == [13, 15, 17], "greedy block credits 13,15,17")
check(total_credit == 45 and total_credit >= G0, "greedy total credit 45 >= G0=36")
check(len(greedy_primes) == 10, "greedy retains 10 primes")
greedy_data = []
P_greedy = 1
prod_factor_greedy = 1
A_greedy = [1] + [0] * (m - 1)
U_coeff_bits_greedy = 0
W_bits_greedy = 0
for blk, cr in blocks_greedy:
    bd = block_build(F, blk, m, p, A_nu)
    greedy_data.append(bd)
    P_greedy *= bd["W"]
    prod_factor_greedy *= bd["factor"]
    A_greedy = poly_mul_mod_monic(A_greedy, bd["U"], F)
    U_coeff_bits_greedy += sum(abs(x).bit_length() for x in bd["U"])
    W_bits_greedy += bd["W_bits"]
L_greedy = poly_mul_mod_monic(A_greedy, z_scalar, F)
normL_greedy = sum(abs(c) for c in L_greedy)
bound_greedy_meas = (2 ** H) * prod_factor_greedy
cert_greedy_meas = 8 * bound_greedy_meas < P_greedy
# paper worst-case certificate using W_i^(1-1/(2m)) proxies
bound_greedy_proxy_log2 = H + (1.0 - 1.0 / (2 * m)) * math.log2(P_greedy)
margin_greedy_proxy = math.log2(P_greedy) - 3 - bound_greedy_proxy_log2
# exact truncated? check G0 rule guarantees 2^H P^{-1/(2m)} <=1/8 iff P >= 2^G0
check(P_greedy >= 2 ** G0, "greedy P >= 2^G0 (exact)")
check(cert_greedy_meas, "greedy measured certificate also passes")
check(all(bd["small_ok"] and bd["credit"] >= h0 for bd in greedy_data),
      "all greedy blocks satisfy smallness and h0")
# signed CRT reconstruction for greedy 10 primes
scalar_greedy = [poly_eval_mod(z_scalar, t, r) for r, t in greedy_primes]
j_g = next(jj for jj in range(m) if A_greedy[jj] % p != 0)
a_g = A_greedy[j_g]
c_g = L_greedy[j_g]
res_g = [(a_g % r) * scalar_greedy[ii] % r for ii, (r, t) in enumerate(greedy_primes)]
c_g_hat, _ = signed_crt(res_g, [r for r, t in greedy_primes])
check(c_g_hat == c_g, "greedy 10-prime signed CRT recovers c_j")
check((c_g_hat * pow(a_g % q, -1, q)) % q == 2, "greedy 10-prime reconstruction returns s=2")
print("\nHexagon greedy G0 baseline (h0=12 blocks):")
for bi, bd in enumerate(greedy_data):
    print("  block %d primes=%s credit=%d Wbits=%d ||U||1=%d factor=%d small=%s"
          % (bi, [r for r, t in bd["block"]], bd["credit"], bd["W_bits"],
             bd["norm1"], bd["factor"], bd["small_ok"]))
print("  P bits=%d log2P=%.3f; measured F=log2(prod factors)=%.4f; measured bound log2=%.4f; P/8 margin=%.4f"
      % (P_greedy.bit_length(), math.log2(P_greedy), math.log2(prod_factor_greedy),
         math.log2(bound_greedy_meas), math.log2(P_greedy) - 3 - math.log2(bound_greedy_meas)))
print("  worst-case proxy bound log2=H+(3/4)log2P=%.4f; proxy P/8 margin=%.4f; P>=2^G0: %s"
      % (bound_greedy_proxy_log2, margin_greedy_proxy, P_greedy >= 2 ** G0))
print("  scalar evals=10, root-scan F-evals=%d, blocks=3, ||L||1=%d, s_hat=%d"
      % (stats[89][0], normL_greedy, (c_g_hat * pow(a_g % q, -1, q)) % q))
check(len(scalar_greedy) == 10, "greedy uses 10 scalar evaluations")

print("\nMeasured-height prime drop summary (same fixture, H=6, m=2):")
print("  strategy                         primes blocks scalar_evals root_Fevals LLLs  P_bits  P/8 cert  exact P/2")
print("  Hexagon greedy G0 rule              10      3           10          683    3      50     yes        yes")
print("  measured 5-prime single block         5      1            5          125    1      21     yes        yes")
print("  measured 4-prime single block         4      1            4           87    1      15     no         yes")
print("  measured 3-prime single block         3      1            3           32    1      11     no         no")
print("  saved by 5-prime measured stop        -5     -2           -5         -558   -2     -29")
check(10 - 5 == 5 and 683 - 125 == 558, "prime/root-scan savings arithmetic")

# ----------------------------------------------------------------------
section("3. EXHAUSTIVE PARTITIONS OF EIGHT PRIMES Q8 (Bell(8)=4140)")
print("Q8 = first eight usable primes below: " + str([(r, t) for r, t in Q8]))
check(len(Q8) == 8 and [r for r, t in Q8] == [5, 13, 17, 29, 37, 41, 53, 61],
      "Q8 exact first eight usable primes")

t_cache0 = time.perf_counter()
cache = {}
for mask in range(1, 256):
    blk = [Q8[i] for i in mask_to_items(mask, 8)]
    bd = block_build(F, blk, m, p, A_nu)
    cache[mask] = bd
t_cache = time.perf_counter() - t_cache0

check(len(cache) == 255, "255 nonempty subsets of Q8 reduced exactly")
all_root_ok = all(bd["ok_root"] and bd["ok_root_T"] and bd["ok_quot"] for bd in cache.values())
all_ann_ok = all(bd["ann_ok"] for bd in cache.values())
all_nonzero = all(any(x % p != 0 for x in bd["U"]) for bd in cache.values())
small_pass = [mask for mask, bd in cache.items() if bd["small_ok"]]
print("  all 255 subsets: root/quotient identities %s, annihilation %s, U nonzero mod p %s"
      % (all_root_ok, all_ann_ok, all_nonzero))
print("  per-block smallness inequality passes for %d/255 subsets; fails for %d subsets"
      % (len(small_pass), 255 - len(small_pass)))
check(all_root_ok and all_ann_ok and all_nonzero, "all subset block identities verified")
check(len(small_pass) == 255, "all 255 Q8 subset blocks satisfy paper per-block smallness at m=2")

P8 = 1
for r, t in Q8:
    P8 *= r
logP8 = math.log2(P8)
check(P8 == 157163452745, "Q8 product exact 157163452745")
print("  P8=%d, log2P8=%.6f, P8 bits=%d" % (P8, logP8, P8.bit_length()))

# enumerate all 4140 partitions; exact certification helpers
PART8 = partition_masks(8)
check(len(PART8) == 4140, "Bell number B8 = 4140 partitions enumerated")
t_enum0 = time.perf_counter()
part_rows = []
for masks in PART8:
    prod_factor = product_for_masks(cache, masks)
    # float log only for sorting/reporting
    flog = math.log2(prod_factor)
    part_rows.append((masks, prod_factor, flog))
t_enum = time.perf_counter() - t_enum0

min_row = min(part_rows, key=lambda x: x[2])
max_row = max(part_rows, key=lambda x: x[2])
eq4_masks = (0b00001111, 0b11110000)
assign_eq4 = cache[eq4_masks[0]]["factor"] * cache[eq4_masks[1]]["factor"]
# best by number of blocks
best_by_k = {}
for masks, pf, flog in part_rows:
    k = len(masks)
    if k not in best_by_k or pf < best_by_k[k][1]:
        best_by_k[k] = (masks, pf, flog)
best_k2 = best_by_k[2]
check(len(min_row[0]) == 1 and min_row[0] == (255,), "minimum measured factor partition is single block [255]")
check(len(max_row[0]) == 8 and set(max_row[0]) == {1 << i for i in range(8)},
      "maximum measured factor partition is all eight singletons")
check(min_row[2] < best_k2[2] < math.log2(assign_eq4),
      "single block < best 2-block unequal < equal 4+4 factor")
check(math.log2(assign_eq4) < max_row[2], "equal 4+4 < worst all-singleton factor")
print("  exhaustive partition measured factor F=log2(prod_W A_nu^2||U_W||_1) in bits:")
print("    minimum F=%.6f  partition=%s blocks=%s"
      % (min_row[2], min_row[0],
         [[Q8[i][0] for i in range(8) if mm >> i & 1] for mm in min_row[0]]))
print("    maximum F=%.6f  all singletons %s" % (max_row[2], [Q8[i][0] for i in range(8)]))
print("    spread max-min=%.6f bits" % (max_row[2] - min_row[2]))
print("    equal 4+4 F=%.6f (masks %s, primes %s | %s)"
      % (math.log2(assign_eq4), eq4_masks,
         [Q8[i][0] for i in range(8) if eq4_masks[0] >> i & 1],
         [Q8[i][0] for i in range(8) if eq4_masks[1] >> i & 1]))
print("    best 2-block unequal F=%.6f (masks %s, primes %s | %s); gain over equal4=%.6f bits"
      % (best_k2[2], best_k2[0],
         [Q8[i][0] for i in range(8) if best_k2[0][0] >> i & 1],
         [Q8[i][0] for i in range(8) if best_k2[0][1] >> i & 1],
         math.log2(assign_eq4) - best_k2[2]))
print("    best partition by block count k:")
for k in sorted(best_by_k):
    masks, pf, flog = best_by_k[k]
    print("      k=%d F=%.6f primes=%s" % (k, flog,
          [[Q8[i][0] for i in range(8) if mm >> i & 1] for mm in masks]))
check(abs((math.log2(assign_eq4) - min_row[2]) - 0.1981) < 0.001,
      "single-block gain over equal 4+4 is ~0.198 bits")
check(abs((math.log2(assign_eq4) - best_k2[2]) - 0.1926) < 0.001,
      "best unequal 2-block gain over equal 4+4 is ~0.193 bits")

# how many partitions are Hexagon formal-block valid (credit>=h0 each & small_ok each)
valid_hex_partitions = 0
for masks in PART8:
    if all(cache[mm]["credit"] >= h0 and cache[mm]["small_ok"] for mm in masks):
        valid_hex_partitions += 1
print("  partitions with every block credit>=h0=%d and smallness inequality passing: %d/4140"
      % (h0, valid_hex_partitions))
check(valid_hex_partitions == 76, "76/4140 partitions are formal Hexagon blocks (credit>=h0 each); others fail h0 credit")

# certification pass counts across H; exact integer decisions 8*(2^H)*prod_factor < P8
print("  Q8 partition certification counts (paper P/8: 8*2^H*prod_factor < P8):")
pass_counts = {}
for Hh in range(6, 17):
    cnt = sum(1 for masks, pf, flog in part_rows if 8 * (2 ** Hh) * pf < P8)
    pass_counts[Hh] = cnt
    print("    H=%2d: %4d / 4140 partitions pass" % (Hh, cnt))
check(pass_counts[6] == 4140, "all 4140 partitions certify at fixture H=6 (huge measured slack)")
check(pass_counts[15] == 90 and pass_counts[16] == 0,
      "boundary counts H=15 -> 90 pass, H=16 -> 0 pass")

def cert8_masks(masks, Hh):
    return 8 * (2 ** Hh) * product_for_masks(cache, masks) < P8

eq4_passes = {Hh: cert8_masks(eq4_masks, Hh) for Hh in range(6, 17)}
best_passes = {Hh: 8 * (2 ** Hh) * min_row[1] < P8 for Hh in range(6, 17)}
check(all(eq4_passes[Hh] == best_passes[Hh] for Hh in range(6, 17)),
      "Q8 equal4 and best partition cross certification threshold at same integer H")
print("  equal4 and best1 pass/fail identically for every integer H=6..16: %s"
      % all(eq4_passes[Hh] == best_passes[Hh] for Hh in range(6, 17)))

# 7-prime subsets from Q8 cache: best vs best 2-block at H=6..16 (P/8 and P/2)
PART7 = partition_masks(7)
# precompute index maps for each drop
print("\n  7-prime subsets (drop one from Q8); all diagnostics use Q8 subset cache:")
print("  drop  log2P7   bestF    best2F   bestMasks best2Masks  P8_margH12  P8_margH15  best7_singleblock")
drop_rows = []
for drop in range(8):
    Q7 = [Q8[i] for i in range(8) if i != drop]
    map7to8 = {}
    for mask7 in range(1, 128):
        m8 = 0
        for j in range(7):
            if (mask7 >> j) & 1:
                orig = j if j < drop else j + 1
                m8 |= 1 << orig
        map7to8[mask7] = m8
    P7 = 1
    for r, t in Q7:
        P7 *= r
    logP7 = math.log2(P7)
    bestF = None
    best2F = None
    bestMasks = None
    best2Masks = None
    for pm in PART7:
        f = 1
        for mm in pm:
            f *= cache[map7to8[mm]]["factor"]
        if bestF is None or f < bestF:
            bestF = f
            bestMasks = pm
        if len(pm) == 2 and (best2F is None or f < best2F):
            best2F = f
            best2Masks = pm
    # exact cert flags across H for best and best2, both P/8 and P/2
    for Hh in range(6, 17):
        b8 = 8 * (2 ** Hh) * bestF < P7
        b2_8 = 8 * (2 ** Hh) * best2F < P7
        check(not ((b8) and not (b2_8)),
              "7-subset best cannot certify P/8 while best2 fails (drop=%d H=%d)" % (drop, Hh))
        b2 = 2 * (2 ** Hh) * bestF < P7
        b2_2 = 2 * (2 ** Hh) * best2F < P7
        check(not ((b2) and not (b2_2)),
              "7-subset best cannot certify P/2 while best2 fails (drop=%d H=%d)" % (drop, Hh))
    single_block_best = (len(bestMasks) == 1)
    check(single_block_best, "7-subset best partition is single block (drop=%d)" % drop)
    bestMasks8 = tuple(map7to8[mm] for mm in bestMasks)
    best2Masks8 = tuple(map7to8[mm] for mm in best2Masks)
    p8_m12 = logP7 - 12 - 3 - math.log2(bestF)
    p8_m15 = logP7 - 15 - 3 - math.log2(bestF)
    drop_rows.append(dict(drop=drop, prime=Q8[drop][0], P7=P7, logP7=logP7,
                          bestF=bestF, best2F=best2F, bestMasks=bestMasks8,
                          best2Masks=best2Masks8, m12=p8_m12, m15=p8_m15))
    print("  %3d %8.4f %8.4f %8.4f  k1          k2          %8.3f    %8.3f   %s"
          % (Q8[drop][0], logP7, math.log2(bestF), math.log2(best2F),
             p8_m12, p8_m15, single_block_best))
check(all(r["logP7"] < logP8 for r in drop_rows), "every 7-subset log2P below Q8 log2P")
# no partition-enabled drop: whenever some 7-subset certifies (best or best2) at H,
# both best and best2 certify; check aggregate exact booleans at each H
for Hh in range(6, 17):
    any7_best = any(8 * (2 ** Hh) * r["bestF"] < r["P7"] for r in drop_rows)
    any7_best2 = any(8 * (2 ** Hh) * r["best2F"] < r["P7"] for r in drop_rows)
    check(any7_best == any7_best2, "7-subset P/8 certification existence identical best/best2 at H=%d" % Hh)
    any7_best_p2 = any(2 * (2 ** Hh) * r["bestF"] < r["P7"] for r in drop_rows)
    any7_best2_p2 = any(2 * (2 ** Hh) * r["best2F"] < r["P7"] for r in drop_rows)
    check(any7_best_p2 == any7_best2_p2, "7-subset P/2 certification existence identical best/best2 at H=%d" % Hh)

check(any(8 * (2 ** 13) * r["bestF"] < r["P7"] for r in drop_rows),
      "some 7-subset certifies P/8 at H=13")
check(not any(8 * (2 ** 14) * r["bestF"] < r["P7"] for r in drop_rows),
      "no 7-subset certifies P/8 at H=14 even though Q8 passes")
print("\n  7-subset vs Q8 P/8 certification: some 7-subsets pass at H<=13 (best and best2 alike);")
print("  none pass at H>=14 although Q8 passes at H=14,15; at H=15 (boundary) Q8 passes, no 7-subset does.")
print("  Where a 7-subset certifies, best2 equal-block partition also certifies; Q8 best/equal4")
print("  thresholds coincide at every integer H=6..16 -> unequal partition search never drops a prime.")

# table of representative Q8 partitions (exact math)
print("\n  Representative Q8 partition table (fixture H=6, m=2, z_scalar):")
print("  label        blocks(primes)                                         F_log2  boundlog  P/8marg  cert8  cert2  ||L||1")
rep = [
    ("best1", (255,)),
    ("equal4", (0b00001111, 0b11110000)),
    ("best2_uneq", best_k2[0]),
    ("all_single", tuple(1 << i for i in range(8))),
]
for label, masks in rep:
    pf = product_for_masks(cache, masks)
    A = A_for_masks(cache, masks, F, m)
    L = poly_mul_mod_monic(A, z_scalar, F)
    normL = sum(abs(x) for x in L)
    bound = (2 ** H) * pf
    cert8 = 8 * bound < P8
    cert2 = 2 * bound < P8
    margin8 = logP8 - 3 - H - math.log2(pf)
    print("  %-12s %-52s %7.4f %8.4f %8.3f  %-5s  %-5s  %d"
          % (label, str([[Q8[i][0] for i in range(8) if mm >> i & 1] for mm in masks]),
             math.log2(pf), H + math.log2(pf), margin8, str(cert8), str(cert2), normL))
    check(normL <= bound, "growth bound holds for %s" % label)
    check(cert8 == (margin8 > 0), "cert8 flag matches margin for %s" % label)
    check(not cert2 or cert8, "P/2 certificate weaker than P/8 for %s" % label)

# all singletons fails at H=15 (exact)
all_single_prod = max_row[1]
check(8 * (2 ** 15) * all_single_prod >= P8 and 8 * (2 ** 15) * min_row[1] < P8,
      "at H=15 best partition certifies P/8 while all-singleton partition fails")

# ----------------------------------------------------------------------
section("4. PARTITION-SEARCH COST, STORAGE, MODULUS GROWTH, STOP DECISION")
t_lll_naive_blocks = sum(len(masks) for masks, pf, flog in part_rows)
check(t_lll_naive_blocks == 17007, "sum of blocks over all 4140 partitions = 17007")
# deterministic metadata/storage bits
sum_U_coeff_bits = 0
max_U_coeff_bits = 0
sum_W_bits = 0
for mask, bd in cache.items():
    cb = sum(abs(x).bit_length() for x in bd["U"])
    sum_U_coeff_bits += cb
    max_U_coeff_bits = max(max_U_coeff_bits, max(abs(x).bit_length() for x in bd["U"]))
    sum_W_bits += bd["W_bits"]
best1_U_bits = sum(abs(x).bit_length() for x in cache[255]["U"])
eq4_U_bits = sum(abs(x).bit_length() for x in cache[eq4_masks[0]]["U"]) + \
             sum(abs(x).bit_length() for x in cache[eq4_masks[1]]["U"])
check(sum_U_coeff_bits == 4533 and max_U_coeff_bits == 19 and sum_W_bits == 4889,
      "255-subset storage bit counts exact (4533 U coeff bits, max 19, 4889 W bits)")
check(best1_U_bits == 36 and eq4_U_bits == 34, "single-block/equal4 U coeff bits exact")
print("  exhaustive Q8 partition search (subset-cache method):")
print("    LLL reductions: 255 distinct subset blocks (vs 1 for single block, 2 for equal4, 3 greedy blocks)")
print("    naive per-partition method: %d block LLL reductions (sum of block counts over 4140 partitions)" % t_lll_naive_blocks)
print("    partition enumeration additions/comparisons: 4140; subset cache build wall=%.4fs, enum wall=%.4fs (indicative)"
      % (t_cache, t_enum))
print("    storage of all 255 subset records: U coefficient bits=%d (max coeff %d bits), W bit-length sum=%d"
      % (sum_U_coeff_bits, max_U_coeff_bits, sum_W_bits))
print("    storage for single-block optimum: U coefficient bits=%d, W bit-length=%d"
      % (best1_U_bits, cache[255]["W_bits"]))
print("    storage for equal4: U coefficient bits=%d, total W bit-length=%d"
      % (eq4_U_bits, cache[eq4_masks[0]]["W_bits"] + cache[eq4_masks[1]]["W_bits"]))
print("    root search for Q8: 320 F-evaluations over 16 candidate primes (8 usable, 8 missing);")
print("    partition search cannot avoid these roots; measured-prefix 5 strategy used 125 evaluations.")
print("    modulus growth: Q8 fixed-prime P=2^%.3f stays unchanged by partition choice;" %
      logP8)
print("    measured Q5 P=2^%.3f (21 bits) vs greedy10 P=2^%.3f (50 bits)." %
      (math.log2(prefixes[5]["P"]), math.log2(P_greedy)))
print("    scalar evaluations: Q8 partition refinement can save at most 1 call (8->7), actual")
print("    partition-enabled drops in fixture = 0; Q5 measured prefix saves 5 calls (10->5) without search.")
print("    wall-clock indicative: subset LLL cache + partition enum = %.4fs vs 5 scalar poly evals (negligible microseconds)."
      % (t_cache + t_enum))
check(len(PART8) > t_lll_naive_blocks // 100, "partition enumeration count large vs saved calls")
print("  STOP DECISION: exhaustive/adaptive partition selection costs 255 LLL reductions (or 17007 naive)")
print("  plus 4140 partition comparisons and ~5x metadata storage to save at most 1 scalar call; in the")
print("  tested fixtures it saves 0 additional calls. Selection/search cost exceeds calls saved -> STOP")
print("  adaptive partition optimization. The fixed-order measured-height certificate (1 LLL, 5 evals)")
print("  is retained only as a finite toy gain; no exponent/leading-clock claim.")

# ----------------------------------------------------------------------
section("5. NEGATIVE CONTROLS: NONSCALAR REMAINDER AND ACCIDENTAL SCALARITY")
# fixed best 5-prime block on intentionally non-scalar z_arb
bd5 = prefixes[5]["bd"]
A5 = bd5["U"]
L_arb = poly_mul_mod_monic(A5, z_arb, F)
normL_arb = sum(abs(c) for c in L_arb)
j_arb = next(jj for jj in range(m) if A5[jj] % p != 0)
a_arb = A5[j_arb]
c_arb = L_arb[j_arb]
scalar_vals_arb = [poly_eval_mod(z_arb, t, r) for r, t in Q5]
res_arb = [(a_arb % r) * scalar_vals_arb[ii] % r for ii, (r, t) in enumerate(Q5)]
c_arb_hat, P5c = signed_crt(res_arb, [r for r, t in Q5])
check(c_arb_hat == c_arb, "nonscalar negative control: signed CRT still recovers c_j coordinate")
s_arb_hat = (c_arb_hat * pow(a_arb % q, -1, q)) % q
check(s_arb_hat != 2, "nonscalar negative control output scalar != 2")
Az_arb_mod9 = [
    (A5[0] * z_arb[0] - A5[1] * z_arb[1]) % q,
    (A5[0] * z_arb[1] + A5[1] * z_arb[0]) % q,
]
check(Az_arb_mod9[1] != 0, "nonscalar control: A5*z_arb mod 9 has nonzero nonconstant coordinate")
print("  fixed Q5 best block on z_arb=[1,38] mod9=(1,2):")
print("    U=A5=%s, L_arb=%s ||L||1=%d; j=%d a_j mod9=%d c_j=%d c_j mod9=%d"
      % (A5, L_arb, normL_arb, j_arb, a_arb % q, c_arb, c_arb % q))
print("    exact signed CRT recovers c_j: %s; one-coordinate scalar output s_hat=%d (wrong; scalar target not defined)"
      % (c_arb_hat == c_arb, s_arb_hat))
print("    A5*z_arb mod9=%s nonconstant coordinate=%d !=0; H_arb=(1,2) is not scalar before multiplication."
      % (Az_arb_mod9, Az_arb_mod9[1]))

# across all 4140 partitions: count partitions making A*z_arb scalar mod 9 and the
# accidental scalar values (partition-dependent)
def ring_mul_mod9(a, b):
    return [(a[0] * b[0] - a[1] * b[1]) % 9,
            (a[0] * b[1] + a[1] * b[0]) % 9]

acc_scalar_count = 0
acc_scalar_vals = {}
for masks, pf, flog in part_rows:
    A_mod9 = [1, 0]
    for mm in masks:
        A_mod9 = ring_mul_mod9(A_mod9, [x % 9 for x in cache[mm]["U"]])
    Az_mod9 = ring_mul_mod9(A_mod9, [x % 9 for x in z_arb])
    if Az_mod9[1] % 9 == 0:
        acc_scalar_count += 1
        acc_scalar_vals[Az_mod9[0] % 9] = acc_scalar_vals.get(Az_mod9[0] % 9, 0) + 1
check(acc_scalar_count == 2139, "accidental scalar Az mod9 occurs for 2139/4140 partitions")
check(set(acc_scalar_vals.keys()) == {4, 5}, "accidental scalar outputs are 4 or 5 depending on partition")
print("  across all 4140 partitions of Q8 with z_arb:")
print("    A*z_arb mod 9 is accidentally scalar for %d/4140 partitions; induced scalar distribution=%s"
      % (acc_scalar_count, acc_scalar_vals))
print("    z_arb itself mod9=(1,2) is non-scalar; partition choice changes the accidental scalar (4 vs 5).")
print("    NEGATIVE CONTROL VERDICT: optimized partition cannot repair failure of (H-scalar);")
print("    one-coordinate CRT reconstructs only a partition/A-dependent linear-functional scalar, not H_arb.")

# ----------------------------------------------------------------------
section("6. SECONDARY DEGREE CONTROLS: EXHAUSTIVE 8-PRIME PARTITIONS FOR m=3,4")
# For m=3 and m=4, take the first 8 usable primes; partition height study only
# (h0/G0 much larger than their total credit at this tiny size).
degree_rows = []
for (mm, Fm, Am, maxp) in [(3, [1, 0, 2, 1], 3, 3000), (4, [1, 0, 1, 1, 1], 3, 3000)]:
    Qm = usable_list(Fm, maxp, exclude=p, want=8)
    check(len(Qm) == 8, "m=%d first 8 usable primes found" % mm)
    cache_m = {}
    for mask in range(1, 256):
        blk = [Qm[i] for i in mask_to_items(mask, 8)]
        bd = block_build(Fm, blk, mm, p, Am)
        cache_m[mask] = bd
    check(all(bd["ann_ok"] and bd["ok_root"] and bd["ok_quot"] for bd in cache_m.values()),
          "m=%d all 255 subset block identities verified" % mm)
    Pm = 1
    for r, t in Qm:
        Pm *= r
    logPm = math.log2(Pm)
    minm = None
    maxm = None
    bestk = {}
    for masks in PART8:
        pf = 1
        for mask in masks:
            pf *= cache_m[mask]["factor"]
        flog = math.log2(pf)
        if minm is None or flog < minm[1]:
            minm = (masks, flog, pf)
        if maxm is None or flog > maxm[1]:
            maxm = (masks, flog, pf)
        k = len(masks)
        if k not in bestk or flog < bestk[k][0]:
            bestk[k] = (flog, masks)
    check(len(minm[0]) == 1 and minm[0] == (255,), "m=%d min factor partition single block" % mm)
    check(len(maxm[0]) == 8, "m=%d max factor partition all singletons" % mm)
    small_cnt = sum(1 for bd in cache_m.values() if bd["small_ok"])
    proxy_bits = (1.0 - 1.0 / (2 * mm)) * logPm
    D0m = mm + ceil_log2(mm) + (2 * mm - 2) * ceil_log2(Am)
    h0m = 2 * mm * D0m
    credit_total = sum(floor_log2(r) for r, t in Qm)
    check(small_cnt == 0, "m=%d no 8-prime subset satisfies per-block smallness at this size" % mm)
    check(credit_total < h0m, "m=%d total credit < h0 (formally too small)" % mm)
    print("m=%d F=%s A_nu=%d primes=%s P=2^%.4f (bits %d) total_credit=%d h0=%d"
          % (mm, Fm, Am, [r for r, t in Qm], logPm, Pm.bit_length(), credit_total, h0m))
    print("  4140 partitions: min F=%.4f (1 block) max F=%.4f (8 singletons) spread=%.4f bits"
          % (minm[1], maxm[1], maxm[1] - minm[1]))
    print("  best F by k=1..8: %s" % ", ".join("%d:%.4f" % (k, bestk[k][0]) for k in sorted(bestk)))
    print("  paper proxy (1-1/(2m))log2P=%.4f; measured min - proxy=%+.4f bits; small-block passes=%d/255"
          % (proxy_bits, minm[1] - proxy_bits, small_cnt))
    check(bestk[1][0] <= bestk[8][0], "m=%d best factor k=1 <= k=8" % mm)
    degree_rows.append(dict(m=mm, min=minm[1], max=maxm[1], proxy=proxy_bits,
                            small=small_cnt, h0=h0m, credit=credit_total))
check(degree_rows[0]["min"] > degree_rows[0]["proxy"] and degree_rows[1]["min"] > degree_rows[1]["proxy"],
      "m=3,4 measured 8-prime blocks are above paper proxy (no measured-height drop at this tiny size)")

# ----------------------------------------------------------------------
section("7. SUMMARY")
print("PROVEN (cited algebra, verified exactly in toy): for any prime partition,")
print("  ||L||_1 <= ||z||_1 * prod_blocks (A_nu^(2m-2)||U_W||_1) <= 2^H * prod factors;")
print("  signed CRT recovers c_j when 2*bound < P (and paper streaming CRT margin uses bound < P/8).")
print("TOY main fixture (m=2, F=Y^2+1, A_nu=1, H=6, G0=36, h0=12):")
print("  1. Root availability: usable primes r=1 mod 4; 8/16 candidates to Q8 are missing roots;")
print("     direct root scans cost 125/320/683 F-evals for 5/8/10 retained primes.")
print("  2. Q8 exhaustive 4140 partitions: F in [%.4f, %.4f] (spread %.3f bits);"
      % (min_row[2], max_row[2], max_row[2] - min_row[2]))
print("     best partition is single block; equal4 F=%.4f (+%.3f bits); best unequal 2-block F=%.4f (+%.3f vs single);"
      % (math.log2(assign_eq4), math.log2(assign_eq4) - min_row[2],
         best_k2[2], best_k2[2] - min_row[2]))
print("     equal4 and best partition cross the certification threshold at the same integer H=15/16;")
print("     no 7-subset partition search can drop a prime where equal blocks cannot.")
print("  3. Measured-height prime drop: fixed 5-prime single block certifies P/8 with margin %.3f bits"
      % prefixes[5]["margin8"])
print("     (4-prime fails P/8 by %.3f bits, passes exact P/2); greedy G0 baseline uses 10 primes, 3 blocks, 10 scalar evals."
      % (-prefixes[4]["margin8"]))
print("     Saving: 5 scalar evals, 558 root-scan F-evals, 2 LLL blocks, P bits 50->21.")
print("  4. Cost/stop: exhaustive partition selection costs 255 LLLs (naive 17007), 4140 partition")
print("     comparisons and ~4533+4889 metadata bits to save at most 1 scalar call (actual 0 in fixture).")
print("     STOP adaptive partition search; keep only fixed-order measured-height certification as a finite toy gain.")
print("  5. Non-scalar negative control: 2139/4140 partitions accidentally make A*z_arb scalar mod9 with")
print("     partition-dependent scalar 4 or 5; one-coordinate output is not H_arb; no partition fixes it.")
print("  6. m=3,4 8-prime exhaustive checks: best partition still single block, spread 47.3/70.9 bits;")
print("     measured factors 31.24/36.65 bits exceed paper proxies 30.76/30.79 bits (tiny-block smallness fails).")
print("CONJECTURE (not proved): generic LLL norm ~W^(1-1/m) vs paper bound W^(1-1/(2m)) could halve")
print("  prime-product bits (roughly factor 2 in primes) at larger scale if constants stay bounded;")
print("  this is only a heuristic and changes no leading clock. No O(n^(1/3)), practical-ECDLP or generic-curve claim.")
print("\nTotals: assertions passed=%d failed=%d; runtime_seconds=%.3f (wall-clock indicative)"
      % (ASSERTS[0], ASSERTS[1], time.perf_counter() - T0))
if FAILS:
    print("FAILURES:")
    for f in FAILS[:30]:
        print(" -", f)
    sys.exit(1)
