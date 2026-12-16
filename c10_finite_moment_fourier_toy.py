"""Finite toy checks for Ideas 5 and 6 of CODEX_NEXT_IDEAS_10.

Part A: first-moment logarithm formula H(M)=c, S(M)=c*x+r*c*(c-1)/2 in
finite fields F_7, F_16, F_25 (exhaustive over all nonzero bases and
targets, including nonmember controls) and in cyclic additive groups Z/N.

Part B: centered auxiliary-prime representatives f(j) = centered(w**j mod l)
satisfy f(j+m/2) = -f(j) and have vanishing exact length-m DFT at every even
frequency.  Exact cyclotomic arithmetic in Z[zeta_m] checks the full
inversion identity, the conjugate-paired positive-frequency form, and the
odd-frequency-only centered form on a small bilinear phase box.

Stdlib only; deterministic; the saved output includes wall-clock runtime.
"""

from __future__ import annotations

import sys
import time
from itertools import product
from math import gcd
from pathlib import Path


# ---------------------------------------------------------------------------
# Generic finite field F_{p^m} = F_p[X]/(mod) with mod monic, low->high order.
# ---------------------------------------------------------------------------

def poly_mod_list(a, mod, p):
    """Reduce coefficient list a modulo monic mod over F_p; return length m tuple."""
    m = len(mod) - 1
    a = [x % p for x in a]
    # Pad to at least degree < m.
    if len(a) < m:
        a.extend([0] * (m - len(a)))
    while len(a) > m:
        c = a.pop()
        if c:
            off = len(a) - m
            for i in range(m):
                a[off + i] = (a[off + i] - c * mod[i]) % p
    if len(a) < m:
        a.extend([0] * (m - len(a)))
    return tuple(a[:m])


class FiniteField:
    def __init__(self, p, mod):
        self.p = p
        self.mod = list(mod)
        self.m = len(mod) - 1
        self.q = p ** self.m
        self.zero = tuple([0] * self.m)
        self.one = tuple([1] + [0] * (self.m - 1))
        self.elements = list(product(range(p), repeat=self.m))

    def add(self, a, b):
        p = self.p
        return tuple((x + y) % p for x, y in zip(a, b))

    def mul(self, a, b):
        p, m = self.p, self.m
        if m == 1:
            return ((a[0] * b[0]) % p,)
        conv = [0] * (2 * m - 1)
        for i, x in enumerate(a):
            if x:
                for j, y in enumerate(b):
                    if y:
                        conv[i + j] += x * y
        return poly_mod_list(conv, self.mod, p)


def field_order_powers(field, g):
    """Return (r, powers [1,g,...,g^(r-1)]) following the actual multiplication."""
    powers = []
    cur = field.one
    while True:
        powers.append(cur)
        cur = field.mul(cur, g)
        if cur == field.one:
            break
        if len(powers) > field.q:
            raise AssertionError("order exceeded field size")
    return len(powers), powers


def audit_field(name, p, mod):
    field = FiniteField(p, mod)
    q, M = field.q, field.q - 1
    nonzero = [e for e in field.elements if e != field.zero]
    assert len(nonzero) == M
    stats = dict(cases=0, members=0, nonmembers=0, identity_targets=0,
                 repeated_multiplicity=0, proper_subgroup_members=0,
                 bases_order_gt_p=0, member_pairs_order_gt_p=0,
                 member_pairs_x_ge_p=0, mod_p_ok=0)
    order_hist = {}
    nonmember_examples = []
    for g in nonzero:
        r, powers = field_order_powers(field, g)
        order_hist[r] = order_hist.get(r, 0) + 1
        if r > p:
            stats["bases_order_gt_p"] += 1
        pos = {val: idx for idx, val in enumerate(powers)}
        # Full-range count for h = 1 must equal c = M/r, recovering the order.
        H_identity = 0
        S_identity = 0
        cur = field.one
        for i in range(M):
            if cur == field.one:
                H_identity += 1
                S_identity += i
            cur = field.mul(cur, g)
        c_expected = M // r
        assert H_identity == c_expected == (M // r)
        assert S_identity == r * c_expected * (c_expected - 1) // 2
        # Also recover r = M / c from the h=1 full-range count alone.
        assert M // H_identity == r
        for h in nonzero:
            stats["cases"] += 1
            # Direct full-range scan of H(M) and S(M), independent of powers table.
            H = 0
            S = 0
            cur = field.one
            for i in range(M):
                if cur == h:
                    H += 1
                    S += i
                cur = field.mul(cur, g)
            member = h in pos
            if h == field.one:
                stats["identity_targets"] += 1
            if not member:
                stats["nonmembers"] += 1
                assert H == 0 and S == 0
                if len(nonmember_examples) < 3 and r < M:
                    nonmember_examples.append((r, h))
                # Formula guard: c=0 is not invertible; must branch before inversion.
                assert H == 0
                continue
            stats["members"] += 1
            x = pos[h]
            c = M // r
            assert H == c
            assert S == c * x + r * (c * (c - 1) // 2)
            if c > 1:
                stats["repeated_multiplicity"] += 1
            if r < M:
                stats["proper_subgroup_members"] += 1
            # Exact integer division: S - r*binom(c,2) = c*x.
            binom = c * (c - 1) // 2
            assert (S - r * binom) == c * x
            assert (S - r * binom) % c == 0
            # Modular formula in Z/qZ; c must be a unit modulo q.
            assert gcd(c, q) == 1
            inv_c = pow(c, -1, q)
            x_mod_q = (inv_c * ((S - r * binom) % q)) % q
            assert x_mod_q == x
            # Reduction modulo p alone gives only x mod p.
            inv_c_p = pow(c, -1, p)
            x_mod_p = (inv_c_p * ((S - r * binom) % p)) % p
            assert x_mod_p == x % p
            if r <= p:
                stats["mod_p_ok"] += 1
            else:
                stats["member_pairs_order_gt_p"] += 1
                if x >= p:
                    stats["member_pairs_x_ge_p"] += 1
    assert stats["cases"] == M * M
    expected_members = sum(d * sum(1 for a in range(1, d + 1) if gcd(a, d) == 1)
                           for d in (dd for dd in range(1, M + 1) if M % dd == 0))
    # The sum above is sum_{d|M} phi(d)*d; compute directly via order_hist.
    expected_members_direct = sum(r * cnt for r, cnt in order_hist.items())
    assert expected_members_direct == expected_members
    assert stats["members"] == expected_members_direct
    assert stats["nonmembers"] == M * M - expected_members_direct
    assert stats["identity_targets"] == M
    lines = []
    lines.append(
        f"FIELD {name}: p={p} m={field.m} q={q} M={M}; "
        f"cases={stats['cases']} members={stats['members']} "
        f"nonmembers={stats['nonmembers']} identity_targets={stats['identity_targets']} "
        f"repeated_multiplicity={stats['repeated_multiplicity']} "
        f"proper_subgroup_members={stats['proper_subgroup_members']}")
    lines.append(
        f"  order histogram (order:number of bases)={dict(sorted(order_hist.items()))}; "
        f"bases_order_gt_p={stats['bases_order_gt_p']} "
        f"member_pairs_order_gt_p={stats['member_pairs_order_gt_p']} "
        f"member_pairs_x_ge_p={stats['member_pairs_x_ge_p']}; "
        f"full-range h=1 count recovers c and r=M/c for every base; all checks PASS")
    return stats, order_hist, lines


def audit_cyclic_groups(Ns):
    total = dict(cases=0, members=0, nonmembers=0, identity_targets=0,
                 proper_member=0, c_nonunit_mod_N=0)
    lines = ["CYCLIC ADDITIVE GROUPS Z/N (full range M=N; x=(S-r*binom(c,2))/c exactly)"]
    for N in Ns:
        stats = dict(cases=0, members=0, nonmembers=0, identity_targets=0,
                     proper_member=0, c_nonunit_mod_N=0, orders_gt_0=0)
        order_hist = {}
        for a in range(N):
            # Order r of a in Z/N.
            r = 1
            while (r * a) % N != 0:
                r += 1
            order_hist[r] = order_hist.get(r, 0) + 1
            pows = [(i * a) % N for i in range(r)]
            pos = {val: idx for idx, val in enumerate(pows)}
            c = N // r
            for b in range(N):
                stats["cases"] += 1
                H = 0
                S = 0
                for i in range(N):
                    if (i * a) % N == b:
                        H += 1
                        S += i
                if b == 0:
                    stats["identity_targets"] += 1
                if b not in pos:
                    stats["nonmembers"] += 1
                    assert H == 0 and S == 0
                    continue
                stats["members"] += 1
                x = pos[b]
                assert H == c
                assert S == c * x + r * c * (c - 1) // 2
                binom = c * (c - 1) // 2
                num = S - r * binom
                assert num == c * x and num % c == 0
                assert num // c == x
                if r < N:
                    stats["proper_member"] += 1
                if gcd(c, N) > 1:
                    stats["c_nonunit_mod_N"] += 1
        assert stats["cases"] == N * N
        for key in total:
            total[key] += stats[key]
        lines.append(
            f"  N={N}: cases={stats['cases']} members={stats['members']} "
            f"nonmembers={stats['nonmembers']} identity={stats['identity_targets']} "
            f"proper_member={stats['proper_member']} "
            f"c_nonunit_mod_N={stats['c_nonunit_mod_N']} "
            f"order_hist={dict(sorted(order_hist.items()))} PASS")
    lines.append(
        f"CYCLIC TOTAL: cases={total['cases']} members={total['members']} "
        f"nonmembers={total['nonmembers']} identity={total['identity_targets']} "
        f"proper_member={total['proper_member']} "
        f"c_nonunit_mod_N={total['c_nonunit_mod_N']} (exact integer division used; "
        f"modular c^-1 only exists in the field case because gcd(c,q)=1)")
    return total, lines


# ---------------------------------------------------------------------------
# Exact cyclotomic arithmetic in Z[zeta_m].
# ---------------------------------------------------------------------------

def poly_trim(a):
    a = list(a)
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


def poly_div_exact_monic(a, b):
    """Integer polynomial exact division by monic b, low->high."""
    a = poly_trim(a)
    b = poly_trim(b)
    assert b[-1] == 1
    db = len(b) - 1
    if len(a) - 1 < db:
        return [0], a
    q = [0] * (len(a) - db)
    rem = a[:]
    while len(rem) - 1 >= db and not (len(rem) == 1 and rem[0] == 0):
        d = len(rem) - 1 - db
        c = rem[-1]
        q[d] = c
        for i, coef in enumerate(b):
            rem[d + i] -= c * coef
        rem = poly_trim(rem)
    return poly_trim(q), poly_trim(rem)


_cyclo_cache = {}


def cyclotomic(m):
    if m in _cyclo_cache:
        return _cyclo_cache[m]
    poly = [-1] + [0] * (m - 1) + [1]  # X^m - 1
    for d in range(1, m):
        if m % d == 0:
            poly, rem = poly_div_exact_monic(poly, cyclotomic(d))
            assert rem == [0], (m, d, rem)
    _cyclo_cache[m] = poly
    return poly


def rmod(a, phi):
    """Reduce integer coefficient list a modulo monic integer phi."""
    d = len(phi) - 1
    a = list(a)
    while len(a) > d:
        c = a.pop()
        if c:
            off = len(a) - d
            for i in range(d):
                a[off + i] -= c * phi[i]
    if len(a) < d:
        a.extend([0] * (d - len(a)))
    return tuple(a)


def radd(a, b):
    return tuple(x + y for x, y in zip(a, b))


def rsub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def rscale(a, k):
    return tuple(k * x for x in a)


def rmul(a, b, phi):
    conv = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    conv[i + j] += x * y
    return rmod(conv, phi)


def rconst(n, deg):
    return tuple([n] + [0] * (deg - 1))


def ris_zero(a):
    return all(x == 0 for x in a)


def rconj(a, zpow, m):
    """Coefficient conjugation zeta -> zeta^{-1} on sum a_k zeta^k."""
    deg = len(a)
    acc = [0] * deg
    for k in range(deg):
        c = a[k]
        if not c:
            continue
        img = zpow[(-k) % m]
        for i in range(deg):
            acc[i] += c * img[i]
    return tuple(acc)


def rdiv_exact_int(a, m):
    if any(x % m for x in a):
        raise AssertionError(("not divisible in Z[zeta]", a, m))
    return tuple(x // m for x in a)


def r_is_constant_int(a):
    if any(x != 0 for x in a[1:]):
        return None
    return a[0]


def centered(a, l):
    """Unique representative of a mod l in [-(l-1)/2, (l-1)/2]."""
    r = a % l
    if r > (l - 1) // 2:
        r -= l
    return r


def primitive_root(l):
    # Exhaustive deterministic search, sufficient for tiny l.
    for w in range(2, l):
        seen = set()
        cur = 1
        for _ in range(l - 1):
            cur = (cur * w) % l
            seen.add(cur)
        if len(seen) == l - 1 and cur == 1:
            return w
    raise AssertionError("no primitive root")


def audit_centered_prime(l, alpha, beta):
    w = primitive_root(l)
    m = l - 1
    phi = cyclotomic(m)
    deg = len(phi) - 1
    # Sanity: Phi_m is monic of degree phi(m) and X^m - 1 vanishes at zeta.
    assert phi[-1] == 1
    zero = rconst(0, deg)
    zeta = rmod([0, 1], phi)
    zpow = [rconst(1, deg)]
    for _ in range(m):
        zpow.append(rmul(zpow[-1], zeta, phi))
    # zpow[k] = zeta^k for k=0..m, and zeta^m = 1.
    assert zpow[m] == zpow[0]
    assert rmul(zeta, rconst(1, deg), phi) == zeta

    # Power tables and centered representatives.
    powers_nn = [pow(w, j, l) for j in range(m)]  # least nonnegative in [1,l)
    f_nn = powers_nn[:]
    f_c = [centered(v, l) for v in powers_nn]
    # Antiperiodicity checks, index convention j <-> j + m/2.
    assert all(f_c[j + m // 2] == -f_c[j] for j in range(m // 2))
    assert all(f_nn[j + m // 2] == l - f_nn[j] for j in range(m // 2))
    assert sum(f_c) == 0

    # Exact DFT: F_t = sum_u f_u zeta^{-t u}.
    def dft(f):
        out = []
        for t in range(m):
            acc = [0] * deg
            for u, val in enumerate(f):
                if val:
                    e = zpow[(-t * u) % m]
                    for i in range(deg):
                        acc[i] += val * e[i]
            out.append(tuple(acc))
        return out

    F_nn = dft(f_nn)
    F_c = dft(f_c)
    # Even frequencies vanish for centered reps; full-spectrum zero count = m/2.
    even_zero = all(ris_zero(F_c[t]) for t in range(0, m, 2))
    assert even_zero
    even_zero_count = sum(1 for t in range(0, m, 2) if ris_zero(F_c[t]))
    nonzero_centered_full = sum(1 for t in range(m) if not ris_zero(F_c[t]))
    odd_nonzero_full = sum(1 for t in range(1, m, 2) if not ris_zero(F_c[t]))
    assert nonzero_centered_full == odd_nonzero_full <= m // 2
    # Odd-frequency pairing identity: F_t = 2 sum_{j<m/2} f(j) zeta^{-tj}.
    odd_pair_ok = True
    for t in range(1, m, 2):
        acc = [0] * deg
        for j in range(m // 2):
            val = f_c[j]
            if val:
                e = zpow[(-t * j) % m]
                for i in range(deg):
                    acc[i] += 2 * val * e[i]
        if tuple(acc) != F_c[t]:
            odd_pair_ok = False
    assert odd_pair_ok

    # Small bilinear-phase box on d_x=d_y=2 digits, each side {0,1}.
    d = 2
    box = [(0, 2)] * (2 * d)
    points = list(product(*[range(lo, hi) for lo, hi in box]))
    Pvals = []
    for pt in points:
        x = pt[:d]
        y = pt[d:]
        P = sum(x[i] * alpha[i][j] * y[j] for i in range(d) for j in range(d))
        P += sum(beta[j] * y[j] for j in range(d))
        Pvals.append(P % m)

    def S_t(t, points_vals):
        acc = [0] * deg
        for P in points_vals:
            e = zpow[(t * P) % m]
            for i in range(deg):
                acc[i] += e[i]
        return tuple(acc)

    S = [S_t(t, Pvals) for t in range(m)]
    A_nn = [rmul(F_nn[t], S[t], phi) for t in range(m)]
    A_c = [rmul(F_c[t], S[t], phi) for t in range(m)]

    # Full-spectrum inversion sum_{t=0}^{m-1} F_t S_t / m.
    def full_sum(A, F):
        acc = [0] * deg
        for t in range(m):
            if not ris_zero(F[t]):
                acc = radd(acc, A[t])
        return tuple(acc)

    # Conjugate-paired positive-frequency reconstruction: t=0 and t=1..m/2
    # where t=m/2 is self-conjugate; pairs contribute A_t + conj(A_t).
    def paired_sum(A, F):
        acc = [0] * deg
        if not ris_zero(F[0]):
            acc = radd(acc, A[0])
        # Check A[m-t] = conj(A[t]) exactly where nonzero.
        for t in range(1, m // 2):
            assert A[m - t] == rconj(A[t], zpow, m)
        for t in range(1, m // 2):
            half_pair = radd(A[t], rconj(A[t], zpow, m))
            acc = radd(acc, half_pair)
        # t = m/2, self-conjugate (m even).
        assert A[m // 2] == rconj(A[m // 2], zpow, m)
        acc = radd(acc, A[m // 2])
        return tuple(acc)

    sum_full_nn = full_sum(A_nn, F_nn)
    sum_pair_nn = paired_sum(A_nn, F_nn)
    sum_full_c = full_sum(A_c, F_c)
    sum_pair_c = paired_sum(A_c, F_c)
    assert sum_full_nn == sum_pair_nn
    assert sum_full_c == sum_pair_c

    direct_nn = sum(f_nn[P] for P in Pvals)
    direct_c = sum(f_c[P] for P in Pvals)
    div_full_nn = rdiv_exact_int(sum_full_nn, m)
    div_pair_nn = rdiv_exact_int(sum_pair_nn, m)
    div_full_c = rdiv_exact_int(sum_full_c, m)
    div_pair_c = rdiv_exact_int(sum_pair_c, m)
    assert r_is_constant_int(div_full_nn) == direct_nn
    assert r_is_constant_int(div_pair_nn) == direct_nn
    assert r_is_constant_int(div_full_c) == direct_c
    assert r_is_constant_int(div_pair_c) == direct_c
    assert (direct_nn - direct_c) % l == 0
    assert direct_nn % l == direct_c % l
    # Distinct phase residues (nondegenerate toy convolution).
    distinct_phases = len(set(Pvals))

    orig_pos_count = m // 2
    centered_pos_count = sum(1 for t in range(1, m // 2 + 1)
                             if t % 2 == 1 and not ris_zero(F_c[t]))
    centered_pos_expected = sum(1 for t in range(1, m // 2 + 1) if t % 2 == 1)
    assert centered_pos_count <= centered_pos_expected
    # Full-spectrum nonzero frequency counts (odd modes can vanish accidentally,
    # as F_3 does for l=7, because 1-3+2=0).
    nonzero_centered_incl0 = odd_nonzero_full
    nonzero_nn_full = sum(1 for t in range(m) if not ris_zero(F_nn[t]))

    lines = []
    lines.append(
        f"PRIME l={l}: w={w} m={m} phi_degree={deg} "
        f"even_F_zero={even_zero} even_zero_count={even_zero_count} "
        f"odd_pair_identity={odd_pair_ok} antiperiodic=True")
    lines.append(
        f"  box={box} points={len(points)} distinct_P_mod_m={distinct_phases} "
        f"orig_positive_freqs={orig_pos_count} "
        f"centered_positive_odd_candidates={centered_pos_expected} "
        f"centered_positive_nonzero={centered_pos_count} "
        f"nonzero_F_centered_full={nonzero_centered_incl0}/{m} "
        f"nonzero_F_nn_full={nonzero_nn_full}/{m}")
    lines.append(
        f"  direct_nn={direct_nn} direct_c={direct_c} "
        f"nn_mod_l={direct_nn % l} c_mod_l={direct_c % l} "
        f"difference={direct_nn - direct_c} divisible_by_l={(direct_nn - direct_c) % l == 0} "
        f"full_and_paired_inversion_nn={direct_nn} centered={direct_c} PASS")
    return lines


def main(argv):
    start = time.perf_counter()
    lines = []
    lines.append("C10 finite-field first-moment and centered-Fourier toy audit")
    lines.append("=" * 72)
    lines.append("")
    lines.append("PART A: first-moment logarithm formula")
    lines.append("Formula (member h=g^x, 0<=x<r, M=q-1=c*r):")
    lines.append("  H(M)=c, S(M)=c*x + r*c*(c-1)/2")
    lines.append("  x = (S(M) - r*binom(c,2)) / c  exactly; modulo q:")
    lines.append("  x = c^{-1}*(S(M) - r*binom(c,2)) mod q, since gcd(c,q)=1, 0<=x<r<=q-1.")
    lines.append("  Nonmember: H(M)=S(M)=0 (must guard before inversion of c).")
    lines.append("")
    total = dict(cases=0, members=0, nonmembers=0, identity_targets=0,
                 repeated_multiplicity=0, proper_subgroup_members=0,
                 bases_order_gt_p=0, member_pairs_order_gt_p=0,
                 member_pairs_x_ge_p=0, mod_p_ok=0)
    fields = [
        ("F_7", 7, [0, 1]),
        ("F_16", 2, [1, 1, 0, 0, 1]),   # X^4 + X + 1 over F_2
        ("F_25", 5, [2, 0, 1]),          # X^2 + 2 over F_5
    ]
    for name, p, mod in fields:
        stats, hist, flines = audit_field(name, p, mod)
        for key in total:
            total[key] += stats[key]
        lines.extend(flines)
    lines.append("")
    lines.append(
        f"FINITE-FIELD TOTAL: cases={total['cases']} members={total['members']} "
        f"nonmembers={total['nonmembers']} identity_targets={total['identity_targets']} "
        f"repeated_multiplicity={total['repeated_multiplicity']} "
        f"proper_subgroup_members={total['proper_subgroup_members']}")
    lines.append(
        f"MOD-p LOSS CHECK: member_pairs_with_order_gt_p={total['member_pairs_order_gt_p']} "
        f"member_pairs_with_x_ge_p={total['member_pairs_x_ge_p']}; mod-p formula matches x mod p "
        f"in all cases, but cannot distinguish x from x+p when r>p. Mod-q reconstruction is needed.")
    lines.append("")
    cyc_total, clines = audit_cyclic_groups([5, 6, 7, 8, 9, 10, 12, 15, 16])
    lines.extend(clines)
    lines.append("")
    lines.append("PART B: centered auxiliary-prime representatives and exact DFT")
    lines.append("f(j)=centered(w^j mod l), m=l-1; exact Z[zeta_m] arithmetic.")
    lines.append("F_t=sum_u f(u) zeta^{-tu}, S_t=sum_P zeta^{tP}.")
    lines.append("Full inversion: (1/m) sum_t F_t S_t = sum_P f(P).")
    lines.append("")
    alpha = ((1, 2), (3, 1))
    beta = (2, 3)
    for l in [5, 7, 11, 13, 17, 29]:
        lines.extend(audit_centered_prime(l, alpha, beta))
    lines.append("")
    lines.append(
        "Note: existing reference prime_residue (dlog.py) already pairs t with q-t and "
        "evaluates positive frequencies t=1..q/2, including the self-conjugate t=q/2. "
        "Centered tables additionally remove even t and the t=0 term; the positive-frequency "
        "count falls from m/2 to about m/4 (at most one bit of work).")
    elapsed = time.perf_counter() - start
    lines.append("")
    lines.append(f"runtime_seconds={elapsed:.4f}")
    text = "\n".join(lines) + "\n"
    print(text, end="")
    if len(argv) > 1:
        Path(argv[1]).write_text(text, encoding="ascii", newline="\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
