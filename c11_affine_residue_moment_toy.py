#!/usr/bin/env python3
"""
c11_affine_residue_moment_toy.py

Deterministic exact finite toy for C11-05:
"Encode affine extraction moments through auxiliary-prime residue tables".

What is verified exactly:
  * finite Fourier coefficients of the least-nonnegative and centered
    representatives of Z/ell Z, in the exact cyclotomic ring Z[zeta_ell];
  * the pointwise identity [L]_ell = sum_a hat(w)_a e(a L / ell);
  * direct affine-weighted modular sums versus Fourier-shifted ordinary count
    sums on the C10-1 p=1009 ball (scalar 517), on a large-constant affine form,
    negative scalar representatives, two digit representations of one scalar,
    a multiplicity-3 ball, a two-solution ball, a p=3 vanishing-multiplicity
    control, zero/cancelled moment-denominator controls, and a Zhang-style
    residue-table fixture f_{P(z) mod (ell-1)} * table weights;
  * exact CRT reconstruction of the integer affine moment from local residues;
  * auxiliary-prime phase/mass/precision cost tables and deployed lower bounds.

What is NOT verified here:
  * Zhang's Section 5-8 theta/Gaussian evaluator or its numerical precision;
  * actual integration of a linear phase shift / complex amplitude transform
    into the Section 8 implementation or Lean development.

No O(n^(1/3)) or practical-ECDLP claim is made.  Stdlib only; deterministic.
Run:  python c11_affine_residue_moment_toy.py
"""

import math
import time
from collections import Counter

_T0 = time.perf_counter()
_ASSERTIONS = 0


def check(cond, msg=""):
    global _ASSERTIONS
    _ASSERTIONS += 1
    if not cond:
        raise AssertionError(msg)


def section(title):
    print()
    print("=" * 78)
    print(title)
    print("=" * 78)


def ceil_sqrt(n):
    r = math.isqrt(n)
    return r if r * r == n else r + 1


def ceil_div(a, b):
    return (a + b - 1) // b


# ---------------------------------------------------------------------------
# 1. Minimal exact digit-ball and rank-one elliptic-net routines
#    (p=1009 fixture from c10_ball_aggregation_toy.py, plus a tiny p=3 curve)
# ---------------------------------------------------------------------------

def D_count(B, j, t, J, memo=None):
    if J < 0:
        return 0
    if j == 0:
        return 1 if t == 0 else 0
    if memo is None:
        memo = {}
    key = (j, t, J)
    if key in memo:
        return memo[key]
    R = math.isqrt(J)
    start = -R + ((t + R) % B)
    total = 0
    for x in range(start, R + 1, B):
        total += D_count(B, j - 1, (t - x) // B, J - x * x, memo)
    memo[key] = total
    return total


def build_dist(B, k, J):
    dp = {(0, 0): 1}
    place = 1
    for _ in range(k):
        nd = {}
        for (t, s), cnt in dp.items():
            mx = math.isqrt(J - s)
            for x in range(-mx, mx + 1):
                key = (t + place * x, s + x * x)
                nd[key] = nd.get(key, 0) + cnt
        dp = nd
        place *= B
    return dp


def norm_map(dp):
    d = {}
    for (t, s), c in dp.items():
        inner = d.setdefault(t, {})
        inner[s] = inner.get(s, 0) + c
    return d


def m_ball(nm, t, J):
    return sum(c for s, c in nm.get(t, {}).items() if s <= J)


def m_sphere(nm, t, J):
    return nm.get(t, {}).get(J, 0)


def reps_for_t(B, k, t, J):
    out = []

    def rec(j, trem, Jrem, pref):
        if j == k:
            if trem == 0:
                out.append((tuple(pref), J - Jrem))
            return
        R = math.isqrt(Jrem)
        start = -R + ((trem + R) % B)
        for x in range(start, R + 1, B):
            rec(j + 1, (trem - x) // B, Jrem - x * x, pref + [x])

    rec(0, t, J, [])
    out.sort(key=lambda z: (z[1], z[0]))
    return out


def val_digits(B, digits):
    s = 0
    p = 1
    for x in digits:
        s += p * x
        p *= B
    return s


def ec_add(P, Q, A, p):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2 and (y1 + y2) % p == 0:
        return None
    if P == Q:
        lam = (3 * x1 * x1 + A) * pow(2 * y1, -1, p) % p
    else:
        lam = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


class PrimeNet:
    def __init__(self, p, A, B, x, y):
        self.p = p
        self.A = A % p
        self.B = B % p
        self.x = x % p
        self.y = y % p
        self.Z = (2 * self.y) % p
        self.F = (self.Z * self.Z) % p
        self.P = {1: 1 % p, 2: 1 % p}
        x2 = x * x % p
        x3 = x2 * x % p
        x4 = x2 * x2 % p
        x6 = x3 * x3 % p
        a2 = self.A * self.A % p
        b2 = self.B * self.B % p
        self.P[3] = (3 * x4 + 6 * self.A * x2 + 12 * self.B * self.x - a2) % p
        self.P[4] = (2 * x6 + 10 * self.A * x4 + 40 * self.B * x3
                     - 10 * a2 * x2 - 8 * self.A * self.B * self.x
                     - 16 * b2 - 2 * a2 * self.A) % p
        self.maxn = 4

    def ensure(self, N):
        p = self.p
        P = self.P
        F2 = self.F * self.F % p
        maxn = self.maxn
        while maxn < N:
            n = maxn + 1
            if n & 1:
                k = (n - 1) // 2
                if k >= 2:
                    pk = P[k]
                    pk3 = pk * pk % p * pk % p
                    pk1 = P[k + 1]
                    pk13 = pk1 * pk1 % p * pk1 % p
                    if k % 2 == 0:
                        val = (F2 * P[k + 2] % p * pk3 - P[k - 1] * pk13) % p
                    else:
                        val = (P[k + 2] * pk3 - F2 * P[k - 1] % p * pk13) % p
                    P[n] = val
            else:
                k = n // 2
                if k >= 3:
                    pk = P[k]
                    t1 = P[k + 2] * P[k - 1] % p * P[k - 1] % p
                    t2 = P[k - 2] * P[k + 1] % p * P[k + 1] % p
                    P[n] = pk * (t1 - t2) % p
            maxn = n
        self.maxn = maxn

    def W(self, n):
        if n == 0:
            return 0
        if n < 0:
            return (-self.W(-n)) % self.p
        self.ensure(n)
        if n % 2 == 0:
            return self.Z * self.P[n] % self.p
        return self.P[n]

    def X(self, v):
        p = self.p
        Wv = self.W(v)
        return (self.x * Wv * Wv - self.W(v + 1) * self.W(v - 1)) % p

    def C(self, b, v):
        p = self.p
        Wv = self.W(v)
        if Wv != 0:
            return self.W(b * v) * pow(Wv, -1, p) % p
        lb = (b * b - 1) // 2
        return (b % p) * pow(self.X(v), lb, p) % p


def omega_prime(net, chain, v):
    p = net.p
    t = len(chain) - 1
    A = chain
    total = 0
    for j in range(t):
        b = A[j + 1] - A[j]
        term = net.C(b, v)
        term = term * net.W((A[j + 1] + A[j]) * v + 2) % p
        for h in range(t + 1):
            if h != j and h != j + 1:
                wh = net.W(A[h] * v + 1)
                term = term * wh % p * wh % p
        total = (total + term) % p
    return total


# ---------------------------------------------------------------------------
# 2. Exact cyclotomic arithmetic in Z[zeta_ell] = Z[X]/(1+X+...+X^{ell-1})
#    A vector (v_0,...,v_{ell-1}) denotes sum_j v_j zeta^j;
#    canonical form has v_{ell-1}=0 (after subtracting the last entry).
# ---------------------------------------------------------------------------

def canon(v):
    c = v[-1]
    if c:
        return [x - c for x in v]
    return list(v)


def shift_canon(v, k, ell):
    out = [0] * ell
    for j, x in enumerate(v):
        if x:
            out[(j + k) % ell] += x
    return canon(out)


def rep_value(v, ell, conv):
    v %= ell
    if conv == "nonneg":
        return v
    if conv == "centered":
        h = (ell - 1) // 2
        return v if v <= h else v - ell
    raise ValueError(conv)


def dft_scaled(ell, conv):
    """Return W_a = ell * hat(w)_a as canonical vectors in Z[zeta_ell]."""
    W = []
    s = sum(rep_value(v, ell, conv) for v in range(ell))
    W.append([s] + [0] * (ell - 1))
    for a in range(1, ell):
        inv_a = pow(a, -1, ell)
        vec = [0] * ell
        # W_a = sum_v rep(v) zeta^{-a v}; coefficient of zeta^j is rep(v)
        # with v = -j a^{-1} mod ell.
        for j in range(ell):
            v = (-j * inv_a) % ell
            vec[j] = rep_value(v, ell, conv)
        W.append(canon(vec))
    return W


def fourier_check_items(items, ell, conv="nonneg"):
    """
    items: list of (L_integer, M_integer_weight).
    Direct value D = sum rep(L mod ell) * M.
    Computes T = sum_a W_a S_a in Z[zeta_ell], where
      S_a = sum_items M * zeta^{a L}.
    Returns (D, ok) with ok iff T == ell * D as an element of Z[zeta_ell].
    """
    groups = {}
    D = 0
    for L, M in items:
        r = L % ell
        groups[r] = groups.get(r, 0) + M
        D += rep_value(r, ell, conv) * M
    W = dft_scaled(ell, conv)
    acc = [0] * ell
    for r, cr in groups.items():
        if cr == 0:
            continue
        for a, wa in enumerate(W):
            k = (a * r) % ell
            for j, x in enumerate(wa):
                if x:
                    acc[(j + k) % ell] += cr * x
    base = acc[-1]
    expected = ell * D
    ok = (acc[0] - base == expected) and all(acc[j] - base == 0 for j in range(1, ell))
    return D, ok


def mass_float(ell, conv):
    s = sum(1.0 / (2.0 * math.sin(math.pi * a / ell)) for a in range(1, ell))
    if conv == "nonneg":
        s += (ell - 1) / 2.0
    return s


def primitive_root(ell):
    if ell == 2:
        return 1
    phi = ell - 1
    factors = []
    n = phi
    d = 2
    while d * d <= n:
        if n % d == 0:
            factors.append(d)
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        factors.append(n)
    for g in range(2, ell):
        if all(pow(g, phi // q, ell) != 1 for q in factors):
            return g
    raise RuntimeError("no primitive root")


def crt_residues(residues, primes):
    x = 0
    M = 1
    for r, p in zip(residues, primes):
        t = ((r - x) % p) * pow(M % p, -1, p) % p
        x += M * t
        M *= p
    return x, M


def crt_signed(residues, primes):
    x, M = crt_residues(residues, primes)
    if x > M // 2:
        x -= M
    return x, M


def minimal_prime_prefix(primes, bound2):
    """Smallest prefix with product > bound2 (bound2 is 2*max|integer|)."""
    prod = 1
    chosen = []
    for p in primes:
        chosen.append(p)
        prod *= p
        if prod > bound2:
            return chosen, prod
    raise AssertionError("auxiliary primes insufficient")


# ===========================================================================
# MAIN
# ===========================================================================

print("C11-05 affine extraction moments via auxiliary-prime residue tables")
print("Exact deterministic finite toy; stdlib only; no Section 5-8 evaluator;")
print("no practical-ECDLP or O(n^(1/3)) claim.")

# ---------------------------------------------------------------------------
section("1. EXISTING p=1009 BALL DATA AND SMALL p=3 CONTROL DATA")

p = 1009
net = PrimeNet(p, 1, 1, 0, 1)
Pt = (0, 1)
Q = None
ordP = None
for n in range(1, 1100):
    Q = ec_add(Q, Pt, 1, p)
    if Q is None:
        ordP = n
        break
check(ordP == 517)
r = ordP
chain = [0, 1, 4, r]
max_needed = (r + 4) * (2 * r) + 2
net.ensure(max_needed)
Om_r = omega_prime(net, chain, r)
Om_2r = omega_prime(net, chain, 2 * r)
check(Om_r == 396 and Om_2r == 935)
for v in [1, 2, 17, 100, r - 1, r + 1, 2 * r - 1]:
    check(omega_prime(net, chain, v) == 0)
print(f"E: y^2=x^3+x+1 over F_{p}, P=(0,1), verified order r={r}.")
print(f"Chain {chain}; Omega(r)={Om_r}, Omega(2r)={Om_2r}; sample non-solutions zero.")

# single-solution ball
B, k, J, C = 5, 3, 12, 500
nm = norm_map(build_dist(B, k, J))
t0 = r - C
reps1 = reps_for_t(B, k, t0, J)
check(len(reps1) == 2 and [n for _, n in reps1] == [9, 11])
check([val_digits(B, d) for d, _ in reps1] == [t0, t0])
m1 = m_ball(nm, t0, J)
F1 = m1 * Om_r % p
G1_int = sum((C + val_digits(B, d)) * Om_r for d, _ in reps1)
G1 = G1_int % p
check(m1 == 2 and F1 == 792 and G1_int == 409464 and G1 == 819)
ratio1 = G1 * pow(F1, -1, p) % p
check(ratio1 == r % p)
print(f"Single-solution ball B={B},k={k},J={J},C={C},i0={r},t0={t0}:")
print(f"  reps={[(d, n) for d, n in reps1]}; m={m1}, F={F1}, integer G={G1_int}, Gmodp={G1}, G/F={ratio1} mod {p}.")

# prefix extraction cost for the same ball (true p=1009 weights)
def slice_ball_sum(Bb, Cc, kk, Jbound, high_digits, iso, wt, pp):
    j = kk - len(high_digits)
    if j < 0:
        return 0
    pref_val = 0
    pref_norm = 0
    for idx, x in enumerate(high_digits):
        place = Bb ** (kk - 1 - idx)
        pref_val += place * x
        pref_norm += x * x
    Jrem = Jbound - pref_norm
    if Jrem < 0:
        return 0
    trem = iso - (Cc + pref_val)
    if j > 0:
        cnt = D_count(Bb, j, trem, Jrem)
    else:
        cnt = 1 if trem == 0 else 0
    return cnt * wt % pp


prefix_queries = 0
high = []
pref_norm = 0
for level in range(k):
    Rq = math.isqrt(J - pref_norm)
    found = None
    for x in range(-Rq, Rq + 1):
        if x * x > J - pref_norm:
            continue
        val = slice_ball_sum(B, C, k, J, high + [x], r, Om_r, p)
        prefix_queries += 1
        if val != 0:
            found = x
            break
    check(found is not None)
    high.append(found)
    pref_norm += found * found
recovered_prefix = C + val_digits(B, list(reversed(high)))
check(recovered_prefix == r)
prefix_worst = k * (2 * math.isqrt(J) + 1)
print(f"  Prefix-ball extraction: actual queries={prefix_queries}, recovered={recovered_prefix};")
print(f"  crude k*(2 floor(sqrt J)+1)={prefix_worst}.")

# multiplicity-3 ball J=16
reps3 = reps_for_t(B, k, t0, 16)
m3 = m_ball(norm_map(build_dist(B, k, 16)), t0, 16)
check(m3 == 3 and len(reps3) == 3)
F3 = m3 * Om_r % p
G3_int = sum((C + val_digits(B, d)) * Om_r for d, _ in reps3)
check(F3 == 179 and G3_int == 3 * r * Om_r)
print(f"Multiplicity-3 ball (J=16): reps={[d for d,_ in reps3]}, m={m3}, "
      f"F={F3}, integer G={G3_int}.")

# two-solution ball C=625, B=5,k=4,J=16
B4, k4, J4, C4 = 5, 4, 16, 625
nm4 = norm_map(build_dist(B4, k4, J4))
reps_a = reps_for_t(B4, k4, r - C4, J4)       # t=-108, scalar 517
reps_b = reps_for_t(B4, k4, 2 * r - C4, J4)   # t=409, scalar 1034
check(len(reps_a) == 3 and len(reps_b) == 1)
multi_items = []
for d, _ in reps_a:
    multi_items.append((C4 + val_digits(B4, d), Om_r))
for d, _ in reps_b:
    multi_items.append((C4 + val_digits(B4, d), Om_2r))
F4 = (3 * Om_r + Om_2r) % p
G4_int = sum(L * w for L, w in multi_items)
G4_mod = G4_int % p
ratio4 = G4_mod * pow(F4, -1, p) % p
check(F4 == 105 and ratio4 == 316 and ratio4 not in (r % p, (2 * r) % p))
print(f"Two-solution ball B={B4},k={k4},J={J4},C={C4}: 3 reps of 517, 1 rep of 1034.")
print(f"  F={F4}, integer G={G4_int}, G/F={ratio4} mod {p} (neither 517 nor 1034).")

# no-solution center control C=475, B=5,k=2,J=12
nm_k2 = norm_map(build_dist(5, 2, 12))
m_zero = m_ball(nm_k2, r - 475, 12) + m_ball(nm_k2, 2 * r - 475, 12) + m_ball(nm_k2, 0 - 475, 12)
check(m_zero == 0)
print("No-solution control C=475,k=2,J=12: m(r-C)=0, F=0, G=0, no inversion.")

# small characteristic p=3 actual curve: E: y^2=x^3+2x+1, P=(0,1), order 7
p3 = 3
Q3 = None
ord3 = None
for n in range(1, 50):
    Q3 = ec_add(Q3, (0, 1), 2, p3)
    if Q3 is None:
        ord3 = n
        break
check(ord3 == 7)
net3 = PrimeNet(3, 2, 1, 0, 1)
chain3 = [0, 7]
Om3_r = omega_prime(net3, chain3, 7)
check(Om3_r == 1)
for v in [1, 2, 3, 4, 5, 6]:
    check(omega_prime(net3, chain3, v) == 0)
# ball B=5,k=2,J=29, t=5, center C=2 -> scalar 7, copies of the C10 F81 pattern
Bf, kf, Jf, Cf = 5, 2, 29, 2
reps_p3 = reps_for_t(Bf, kf, 5, Jf)
check(len(reps_p3) == 3 and [n for _, n in reps_p3] == [1, 25, 29])
check(all(Cf + val_digits(Bf, d) == 7 for d, _ in reps_p3))
F_p3 = (3 * Om3_r) % p3
G_p3_mod = (3 * 7 * Om3_r) % p3
check(F_p3 == 0 and G_p3_mod == 0)
# sphere J=1 has multiplicity 1 -> nonzero
m_sphere_p3 = sum(1 for d, n in reps_p3 if n == 1)
check(m_sphere_p3 == 1 and (m_sphere_p3 * Om3_r) % p3 == 1)
print(f"Small-characteristic control: F_3 curve y^2=x^3+2x+1, P=(0,1), order r3=7,")
print(f"  Omega(7)={Om3_r} mod 3; ball B=5,k=2,J=29,C=2,t=5 has 3 reps of scalar 7:")
print(f"  reps={reps_p3}.")
print(f"  F=3*1=0 mod 3 (vanishing multiplicity), G=3*7*1=0 mod 3;")
print(f"  sphere J=1 has m=1, sphere sum=1 != 0 (fallback witness survives).")

# ---------------------------------------------------------------------------
section("2. EXACT FINITE-FOURIER COEFFICIENT CHECKS IN Z[zeta_ell]")

IDENT_PRIMES = [3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37]
total_residue_checks = 0
max_trig_err = 0.0
for ell in IDENT_PRIMES:
    Wg = dft_scaled(ell, "nonneg")
    Wc = dft_scaled(ell, "centered")
    # W_0 = ell * hat w_0
    check(Wg[0][0] == ell * (ell - 1) // 2 and all(x == 0 for x in Wg[0][1:]))
    check(Wc[0][0] == 0 and all(x == 0 for x in Wc[0][1:]))
    check(sum(rep_value(v, ell, "centered") for v in range(ell)) == 0)
    # (ell * hat w_a) * (zeta^{-a} - 1) = ell for a != 0, nonnegative
    for a in range(1, ell):
        prod = shift_canon(Wg[a], (-a) % ell, ell)
        prod = [x - y for x, y in zip(prod, Wg[a])]
        prod = canon(prod)
        check(prod[0] == ell and all(x == 0 for x in prod[1:]),
              f"closed form nonneg failed at ell={ell},a={a}")
        # centered vector = zeta^{-a(m+1)} * nonneg vector, m=(ell-1)/2
        m_half = (ell - 1) // 2
        expect = shift_canon(Wg[a], (-a * (m_half + 1)) % ell, ell)
        check(expect == Wc[a], f"centered relation failed at ell={ell},a={a}")
    # pointwise reconstruction for every residue r
    for conv, Wuse in (("nonneg", Wg), ("centered", Wc)):
        for rr in range(ell):
            acc = [0] * ell
            for a, wa in enumerate(Wuse):
                kshift = (a * rr) % ell
                for j, x in enumerate(wa):
                    if x:
                        acc[(j + kshift) % ell] += x
            cc = canon(acc)
            target = ell * rep_value(rr, ell, conv)
            check(cc[0] == target and all(x == 0 for x in cc[1:]),
                  f"pointwise reconstruction failed ell={ell} r={rr} {conv}")
            total_residue_checks += 1
    # closed-form trig expressions against direct complex DFT
    for conv in ("nonneg", "centered"):
        for a in range(ell):
            direct = 0j
            for v in range(ell):
                direct += rep_value(v, ell, conv) * complex(
                    math.cos(-2 * math.pi * a * v / ell),
                    math.sin(-2 * math.pi * a * v / ell))
            direct /= ell
            if conv == "nonneg":
                if a == 0:
                    formula = (ell - 1) / 2.0 + 0j
                else:
                    formula = 1.0 / complex(
                        math.cos(-2 * math.pi * a / ell) - 1.0,
                        math.sin(-2 * math.pi * a / ell))
            else:
                if a == 0:
                    formula = 0j
                else:
                    formula = 1j * ((-1) ** a) / (2.0 * math.sin(math.pi * a / ell))
            err = abs(direct - formula)
            max_trig_err = max(max_trig_err, err)
            check(err < 1e-9, f"trig formula error ell={ell} a={a} {conv}: {err}")

print(f"Exact all-residue reconstruction checked for ell in {IDENT_PRIMES}:")
print(f"  {total_residue_checks} pointwise (convention, ell, residue) checks passed;")
print(f"  scaled-DFT recurrence and centered-shift identity checked for every a != 0;")
print(f"  max trig closed-form error = {max_trig_err:.3e}.")

# coefficient mass table
print()
print("Amplitude-transform cost at auxiliary primes (floating display of exact magnitudes):")
print("  hat(w)_0=(ell-1)/2 (nonneg) or 0 (centered);")
print("  |hat(w)_a|=1/(2 sin(pi a/ell)) for a=1..ell-1.")
print("   ell  phases_nn phases_cent    mass_nn  mass_cent  log2 mass_nn  ceil  mass_nn/(ell^2/2)")
AUX_PRIMES = [5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59,
              61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127]
mass_info = {}
for ell in AUX_PRIMES:
    mn = mass_float(ell, "nonneg")
    mc = mass_float(ell, "centered")
    bn = (ell - 1) / 2.0 + (ell / 2.0) * (1.0 + math.log((ell - 1) / 2.0))
    bc = (ell / 2.0) * (1.0 + math.log((ell - 1) / 2.0))
    check(mn <= bn + 1e-9 and mc <= bc + 1e-9)
    mass_info[ell] = (mn, mc, bn, bc)
    if ell <= 47 or ell in (101, 127):
        print(f"{ell:6d} {ell:10d} {ell-1:11d} {mn:10.4f} {mc:10.4f} "
              f"{math.log2(mn):12.4f} {math.ceil(math.log2(mn)):5d} "
              f"{mn / (ell * ell / 2.0):16.5f}")
print("  (Full AUX_PRIMES list processed; mass_nn<=bound and mass_cent<=bound checked.)")

# ---------------------------------------------------------------------------
section("3. AUXILIARY-PRIME DIRECT VS FOURIER-SHIFTED SUMS ON BALL FIXTURES")

all_aux_checks = 0


def run_fixture(name, items, primes=AUX_PRIMES, expect_mod=None, verbose=False):
    global all_aux_checks
    residues = []
    exact_ok = 0
    for ell in primes:
        # local table weights reduced mod ell (Zhang arithmetic model)
        items_loc = [(L, W % ell) for L, W in items]
        Dn, okn = fourier_check_items(items_loc, ell, "nonneg")
        Dc, okc = fourier_check_items(items_loc, ell, "centered")
        if not (okn and okc):
            raise AssertionError(f"{name}: Fourier identity failed at ell={ell}")
        check(Dn % ell == Dc % ell)
        if expect_mod is not None:
            check(Dn % ell == expect_mod % ell,
                  f"{name}: direct residue mismatch at ell={ell}: {Dn % ell} vs {expect_mod % ell}")
        # also exact identity with the unreduced integer weights
        Dint, oki = fourier_check_items(items, ell, "nonneg")
        check(oki)
        residues.append(Dn % ell)
        exact_ok += 1
        all_aux_checks += 1
    if verbose:
        print(f"  {name}: {exact_ok}/{len(primes)} primes direct==Fourier exact (both conventions).")
    return residues


# A. single ball actual weights, scalar 517
items_single = [(C + val_digits(B, d), Om_r) for d, _ in reps1]
check(items_single == [(517, 396), (517, 396)])
res_single = run_fixture("single ball scalar 517", items_single, expect_mod=G1_int, verbose=True)

# B. large constant affine form L = 1,000,000 + 500 + val(x)
A_LARGE = 1_000_000
items_large = [(A_LARGE + C + val_digits(B, d), Om_r) for d, _ in reps1]
check(all(L == 1_000_517 for L, _ in items_large))
G_large = sum(L * W for L, W in items_large)
res_large = run_fixture("large constant 1,000,517", items_large, expect_mod=G_large, verbose=True)

# C. negative scalar representative L = -(C + val(x)) = -517
items_neg = [(-(C + val_digits(B, d)), Om_r) for d, _ in reps1]
check(all(L == -517 for L, _ in items_neg))
G_neg = sum(L * W for L, W in items_neg)
res_neg = run_fixture("negative scalar -517", items_neg, expect_mod=G_neg, verbose=True)

# D. representative invariance: L, L +/- ell*k, and centered vs nonnegative
rep_shift_checks = 0
for ell in [5, 7, 13, 37]:
    for shift in [ell, -2 * ell, 3 * ell]:
        items_shift = [(L + shift, W) for L, W in items_single]
        D1, ok1 = fourier_check_items(items_shift, ell, "nonneg")
        D0, ok0 = fourier_check_items(items_single, ell, "nonneg")
        check(ok1 and ok0 and D1 == D0 and D1 % ell == G1_int % ell)
        rep_shift_checks += 1
print(f"  Representative invariance (L -> L+ell*k for k=1,-2,3; {rep_shift_checks} checks): passed.")

# E. two digit representations of same scalar (explicit itemwise values)
two_rep_checks = 0
for ell in AUX_PRIMES:
    vals = []
    for d, _ in reps1:
        L = C + val_digits(B, d)
        D, ok = fourier_check_items([(L, 1)], ell, "nonneg")
        check(ok and D == rep_value(517 % ell, ell, "nonneg"))
        Dcent, okc = fourier_check_items([(L, 1)], ell, "centered")
        check(okc and Dcent % ell == 517 % ell)
        vals.append(L)
        two_rep_checks += 1
    check(vals == [517, 517])
print(f"  Two digit vectors {[d for d,_ in reps1]} of scalar 517: itemwise Fourier values match at all primes ({two_rep_checks} checks).")

# F. multiplicity-3 ball J=16 (m=3 < p=1009)
items_m3 = [(C + val_digits(B, d), Om_r) for d, _ in reps3]
res_m3 = run_fixture("multiplicity-3 ball", items_m3, expect_mod=G3_int, verbose=True)

# G. two-solution ball
res_multi = run_fixture("two-solution ball", multi_items, expect_mod=G4_int, verbose=True)

# H. small-characteristic p=3 ball: 3 copies of scalar 7 weight 1
items_p3 = [(7, 1)] * 3
res_p3 = run_fixture("p=3 vanishing multiplicity ball", items_p3, expect_mod=21, verbose=True)

# I. synthetic zero denominator with nonzero moment: F=0 mod 1009, G != 0
items_cancel = [(517, 396), (1034, 613)]
F_cancel = (396 + 613) % 1009
G_cancel = 517 * 396 + 1034 * 613
check(F_cancel == 0 and G_cancel % 1009 != 0)
res_cancel = run_fixture("synthetic cancelled denominator", items_cancel, expect_mod=G_cancel, verbose=True)

# J. varied affine amplitude over all 179 vectors of the ball (synthetic weights)
all_vecs = []
for x0 in range(-3, 4):
    for x1 in range(-3, 4):
        for x2 in range(-3, 4):
            if x0 * x0 + x1 * x1 + x2 * x2 <= 12:
                t = x0 + 5 * x1 + 25 * x2
                w = 1 + ((t * t + 3 * x0 - 2 * x1 + x2) % 29)
                all_vecs.append((500 + t, w))
check(len(all_vecs) == 179)
VARIED_PRIMES = [5, 7, 11, 13, 17, 19, 23, 29, 31, 37]
res_varied = run_fixture("varied affine over 179 ball vectors", all_vecs, primes=VARIED_PRIMES, verbose=True)

# K. Zhang-style residue table f_{P(z) mod (ell-1)} * cleared table weight
zhang_table_checks = 0
for ell in VARIED_PRIMES:
    rho = primitive_root(ell)
    powers = [1] * (ell - 1)
    for j in range(1, ell - 1):
        powers[j] = powers[j - 1] * rho % ell
    # least-nonnegative f_j = [rho^j]_ell, j=0..ell-2
    table_f = powers[:]
    check(len(set(table_f)) == ell - 1 and all(1 <= x < ell for x in table_f))
    items_zh = []
    for x0 in range(-3, 4):
        for x1 in range(-3, 4):
            for x2 in range(-3, 4):
                if x0 * x0 + x1 * x1 + x2 * x2 <= 12:
                    L = 500 + x0 + 5 * x1 + 25 * x2
                    Pz = x0 + 2 * x1 * x1 - x0 * x1 + 3 * x2
                    Jz = x0 * x0 + x1 * x1 + x2 * x2
                    fv = table_f[Pz % (ell - 1)]
                    av = (Jz * Jz + 3 * Jz + 1) % ell
                    items_zh.append((L, fv * av % ell))
    D_direct = sum(rep_value(L % ell, ell, "nonneg") * W for L, W in items_zh) % ell
    Dn, okn = fourier_check_items(items_zh, ell, "nonneg")
    Dc, okc = fourier_check_items(items_zh, ell, "centered")
    check(okn and okc and Dn % ell == D_direct and Dc % ell == D_direct)
    zhang_table_checks += 1
print(f"  Zhang-style residue-table fixture f_{{P(z) mod (ell-1)}}*a_{{J(z)}}: "
      f"{zhang_table_checks}/{len(VARIED_PRIMES)} primes passed direct==Fourier.")
print(f"  Total fixture-prime pairs checked by run_fixture (both conventions + unreduced): {all_aux_checks}.")

# ---------------------------------------------------------------------------
section("4. CRT RECONSTRUCTION AND MOMENT-DENOMINATOR CONTROLS")

fixtures = [
    ("single-517", items_single, res_single, G1_int, F1),
    ("large-const", items_large, res_large, G_large, F1),
    ("negative-517", items_neg, res_neg, G_neg, F1),
    ("mult-3", items_m3, res_m3, G3_int, F3),
    ("two-solutions", multi_items, res_multi, G4_int, F4),
    ("p3-mult-3", items_p3, res_p3, 21, 3),
    ("cancelled-denom", items_cancel, res_cancel, G_cancel, 1009),
]
# replace p3 items list with same length as AUX_PRIMES residues (items list length irrelevant)
print("CRT reconstruction of the integer affine moment (all primes in AUX_PRIMES used for test;")
print("minimal prefix of AUX_PRIMES used to show required modulus):")
print(f"{'fixture':18s} {'G_int':>15s} {'bound2':>15s} {'#primes':>7s} {'product':>22s} {'CRT(G)':>15s} {'Gmod p':>10s} {'Fmod p':>8s} {'ratio':>8s}")
for name, items, residues, Gint, Fmod in fixtures:
    primes_chosen, prod_min = minimal_prime_prefix(AUX_PRIMES, 2 * max(1, abs(Gint)))
    # use the corresponding residues
    res_min = residues[:len(primes_chosen)]
    # signed CRT
    rec, M = crt_signed(res_min, primes_chosen)
    check(M == prod_min)
    if Gint >= 0:
        rec_pos, _ = crt_residues(res_min, primes_chosen)
        check(rec_pos == Gint, f"{name}: CRT positive mismatch {rec_pos} vs {Gint}")
        check(rec == Gint)
    else:
        check(rec == Gint, f"{name}: signed CRT mismatch {rec} vs {Gint}")
    check(M > 2 * abs(Gint))
    # all-prime CRT also agrees modulo product
    rec_all, M_all = crt_signed(residues, AUX_PRIMES)
    check(rec_all == Gint, f"{name}: all-prime CRT mismatch")
    modp = 3 if name == "p3-mult-3" else 1009
    Gmod = Gint % modp
    Fm = Fmod % modp
    if Fm == 0:
        ratio = "NO-INV"
    else:
        ratio = str((Gmod * pow(Fm, -1, modp)) % modp)
    print(f"{name:18s} {Gint:15d} {2*abs(Gint):15d} {len(primes_chosen):7d} "
          f"{M:22d} {rec:15d} {Gmod:10d} {Fm:8d} {ratio:>8s}")

# explicit ratio checks
check((G_large % p) * pow(F1, -1, p) % p == (1_000_517 % p))
# L_neg = -(C+val) changes the sign of the moment numerator, not of F:
# G_neg/F1 = -517 mod 1009 = 492; negating the ratio recovers 517.
check((G_neg % p) * pow(F1, -1, p) % p == (-r) % p)
check(G_cancel % p != 0 and F_cancel == 0)
check(21 % 3 == 0 and 3 % 3 == 0)
# p=3 CRT recovers integer moment 21 exactly, then mod 3 vanishes
p3_primes, _ = minimal_prime_prefix(AUX_PRIMES, 2 * 21)
rec_p3, _ = crt_residues(res_p3[:len(p3_primes)], p3_primes)
check(rec_p3 == 21 and rec_p3 % 3 == 0)
# no-solution control local residues are all zero (empty support at every prime)
for ell in AUX_PRIMES:
    check(fourier_check_items([], ell, "nonneg") == (0, True))
    check(fourier_check_items([], ell, "centered") == (0, True))
print("Negative scalar representative L_neg=-(C+val): G_neg/F1 = -517 = 492 mod 1009;")
print("  the local residues/CRT reconstruct the signed integer -409464 exactly.")
print("Zero-denominator controls: F=0 (p=3 multiplicity 3; synthetic 396+613=1009) ->")
print("  no inverse performed; exact local identity still holds; fallback must be prefix/sphere.")
print("Nonzero F but multiple solutions: ratio 316 is not a solution; one-solution hypothesis fails.")

# ---------------------------------------------------------------------------
section("5. COST ACCOUNTING: PHASE OVERHEAD, MASS, PREFIX SCHEDULE, DEPLOYED BOUND")

print("Toy phase-overhead ledger (residue primes = minimal AUX prefix for 2*max|G|).")
print("Per prime ell the ordinary f-table has (ell-1) Fourier frequencies; the amplitude")
print("expansion adds ell (nonneg) or ell-1 (centered) phases per frequency.")
print("  R_total = sum ell(ell-1) / sum(ell-1); R_cent/R_extra = sum (ell-1)^2 / sum(ell-1).")
print(f"{'fixture':18s} {'primes':>6s} {'sum_ell':>7s} {'sum_ell-1':>9s} {'R_total':>7s} {'R_cent':>7s} "
      f"{'vs_actual':>10s} {'vs_crude':>9s}")
toy_win_actual = []
toy_win_crude = []
for name, items, residues, Gint, Fmod in fixtures:
    primes_chosen, _ = minimal_prime_prefix(AUX_PRIMES, 2 * max(1, abs(Gint)))
    se = sum(primes_chosen)
    se1 = sum(ell - 1 for ell in primes_chosen)
    r_total = sum(ell * (ell - 1) for ell in primes_chosen) / se1
    r_cent = sum((ell - 1) ** 2 for ell in primes_chosen) / se1
    if r_total < prefix_queries:
        toy_win_actual.append(name)
    if r_total < prefix_worst:
        toy_win_crude.append(name)
    va = "WIN" if r_total < prefix_queries else "EXCEEDS"
    vc = "WIN" if r_total < prefix_worst else "EXCEEDS"
    print(f"{name:18s} {len(primes_chosen):6d} {se:7d} {se1:9d} {r_total:7.3f} {r_cent:7.3f} "
          f"{va:>10s} {vc:>9s}")
print(f"  Toy prefix extraction actual={prefix_queries}, crude bound={prefix_worst} unweighted ball queries.")
print(f"  Fixtures with R_total < actual prefix: {toy_win_actual if toy_win_actual else 'none'}.")
print(f"  Fixtures with R_total < crude prefix:  {toy_win_crude if toy_win_crude else 'none'}.")
print("  All p=1009 ball fixtures exceed the actual 12-query prefix cost; only large-constant")
print("  exceeds the crude 21-query bound too.  The small p=3 fixture (3 primes) stays below")
print("  the actual prefix cost, but its tiny modulus product does not resemble the deployed")
print("  U_Z-driven auxiliary-prime schedule.  Threshold primes ell~100 exceed it massively.")

# mass/precision summary at representative primes
for ell in [13, 37, 101, 127]:
    mn, mc, bn, bc = mass_info[ell]
    extra_bits = math.ceil(math.log2(mn))
    print(f"  ell={ell:3d}: phases nn/cent={ell}/{ell-1}; mass nn={mn:.3f}, cent={mc:.3f}; "
          f"extra outer-mass precision ~{extra_bits} bits; local integer bound +log2 ell={math.log2(ell):.2f} bits.")

# deployed parameters
b_paper = 259
a = ceil_sqrt(b_paper)
A_rad = 1 << ceil_div(b_paper, 2 * a)
Bp = A_rad * A_rad + 1
Jstar = a * (Bp - 1) * (Bp - 1) // 4
Rp = math.isqrt(Jstar)
k0_max = 16
prefix_dep = k0_max * (2 * Rp + 1)
radius_dep = Jstar + 1
check(a == 17 and A_rad == 256 and Bp == 65537 and Jstar == 17 * 2 ** 30 and Rp == 135105)
print()
print("Deployed 256-bit parameters (n_paper=259): a=17, B=65537, J*=17*2^30=18,253,611,008.")
print(f"  R=floor sqrt J*={Rp}; prefix schedule k0*(2R+1) <= {prefix_dep} (~2^{math.log2(prefix_dep):.2f});")
print(f"  full radius scan J*+1={radius_dep} (~2^{math.log2(radius_dep):.2f}).")

# Lower bound on log2(2 U_Z) for prime field m=1, worst-case radius J* ball.
# U_Z = (2C+1)^s M0^h (m M0)^W; C >= R, J0=C^2+1, W >= 3 J0 (r0>=1), s>=1,h>=0,
# M0 >= p > 2^255 for a 256-bit prime field (n_paper=259).
log2_p_lower = 255
J0_lower = Rp * Rp + 1
W_lower = 3 * J0_lower
log2_UZ_lower = math.log2(2 * Rp + 1) + W_lower * log2_p_lower
log2_2UZ_lower = log2_UZ_lower + 1.0
Bbits = log2_2UZ_lower
# elementary lower bound on largest prime used: if all primes <= X,
# product <= X^X -> bits <= X log2 X.  X >= B/44 since B/44 < 2^39 -> log2 X < 39 < 44.
X_elem = Bbits / 44.0
# natural ascending-prime scale theta(X)~X/ln 2 -> X ~ B ln 2
X_est = Bbits * math.log(2.0)
print("Lower bound on auxiliary CRT height from arithmetic.tex U_Z=(2C+1)^s M0^h (m M0)^W")
print("  (prime field m=1, C>=R=135105, W>=3(R^2+1), s>=1, h>=0, M0>=p>2^255):")
print(f"  (2R+1)={2*Rp+1}, J0>=R^2+1={J0_lower}, W>=3J0={W_lower},")
print(f"  log2(2U_Z) >= {log2_2UZ_lower:.6e} bits (about 2^{math.log2(log2_2UZ_lower):.2f}).")
print(f"  Elementary largest-prime lower bound: X > log2(2U_Z)/44 = {X_elem:.3e}.")
print(f"  Consecutive-prime scale estimate X ~ log2(2U_Z)*ln2 = {X_est:.3e}.")
print(f"  Compare prefix schedule {prefix_dep:.3e} and radius scan {radius_dep:.3e}:")
print(f"  X_elem / prefix = {X_elem / prefix_dep:.3e}; X_elem / radius = {X_elem / radius_dep:.3f}.")
print("  Thus under the paper's own U_Z bound, the amplitude-phase multiplier ell for the")
print("  required large auxiliary primes exceeds both the prefix-ball schedule and radius scan.")
print("  Consequently the finite-improvement stopping rule triggers for the Fourier encoding;")
print("  asymptotically ell <= O(D_*) only changes D_* to D_*^O(1), leaving sqrt(12) unchanged.")
print("  (If ell can be kept <= ~k0(2R+1) in a genuinely smaller-CRT implementation, the")
print("   residual phase overhead could still be a finite win; not established by the paper bound.)")

print()
print("Comparison summary:")
print("  * O(kB) prefix recovery: actual bound k0(2R+1) ~ 66 B at 256-bit (B=65537,k0<=16);")
print("    toy actual 12/21 queries. Fourier moment costs R_total*T_ball; R_total<prefix only")
print("    for small average auxiliary primes.")
print("  * Separate per-digit moments: one affine amplitude costs ell-1 extra phases/prime;")
print("    k separate digit amplitudes cost k(ell-1) extra phases/prime (factor ~k worse in")
print("    phases) and only reduce the CRT height factor from max|L| (~p) to ~B/2, saving")
print("    ~log2(p/B) ~240 CRT bits at 256-bit, not enough to offset k~16; one affine moment")
print("    dominates.")
print("  * C10-5 continuous augmented recurrence: O(1) extra scalar rows per face/order, no")
print("    ell phase multiplier, denominator l+1+2j / U=lcm(1..2N+2) (+1 modulus bit), error")
print("    +n bits; cheaper in principle but unimplemented/unproved in the actual evaluator;")
print("    the residue method is an exact modular fallback, not a proven cost win.")
print("  * Exact modular identity verified vs actual evaluator integration: the former is")
print("    exact in Z[zeta_ell] and tested above; the latter (linear phase shift accepted")
print("    by the Section 8 numerical/CRT pipeline, complex coefficients, precision and")
print("    extra CRT primes) remains unproved and unmeasured.")

print()
print(f"Runtime: {time.perf_counter() - _T0:.3f} s; exact assertions passed: {_ASSERTIONS}.")
print("End of C11-05 toy output.")
