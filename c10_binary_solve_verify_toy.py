#!/usr/bin/env python3
"""
c10_binary_solve_verify_toy.py

Deterministic, seeded, stdlib-only toy diagnostics for:
  Idea 11: additive (Walsh-Hadamard) transform of translated norm fibers
           N_{k2/k}(x-a)=r over small characteristic-2 fields.
  Idea 20: randomized batched verification of adaptive power comparisons
           V_w^{beta_z}=V_z^{beta_w} in a cyclic group of order D, including
           prime powers/composite D, binary-splitting localization, and
           operation/read accounting versus existing exact checks.

Scope/claim discipline: tiny finite fields (q=4,8,16,32) and tiny cyclic
groups (D=9..225) are used for exact diagnostics only.  No cryptographic-scale
runtime, no O(n^(1/3)), and no ECDLP claim is made.  All pseudo-randomness is
seeded (MASTER_SEED below); only the final elapsed-time line varies between
runs.
"""

import math
import random
import time
from collections import Counter

MASTER_SEED = 20261216
T_START = time.perf_counter()

OUT = []


def emit(s=""):
    print(s)
    OUT.append(s)


def section(title):
    emit("")
    emit("=" * 78)
    emit(title)
    emit("=" * 78)


# ============================================================================
# PART 1: F_{2^m}, quadratic extension F_{q^2}/F_q, norm fibers, WHT
# ============================================================================

class GF2Field:
    """F_{2^m}: elements are integers 0..2^m-1 (polynomial basis bits)."""

    def __init__(self, m, modpoly):
        self.m = m
        self.q = 1 << m
        self.modpoly = modpoly
        self.mask = self.q - 1
        # addition is XOR
        self.mul_table = [[0] * self.q for _ in range(self.q)]
        for a in range(self.q):
            for b in range(self.q):
                self.mul_table[a][b] = self._raw_mul(a, b)
        self.inv_table = [0] * self.q
        for a in range(1, self.q):
            for b in range(1, self.q):
                if self.mul_table[a][b] == 1:
                    self.inv_table[a] = b
                    break
            if self.inv_table[a] == 0:
                raise ValueError("field inverse search failed (reducible polynomial?)")
        # absolute trace Tr_{F_q/F_2}(x) = x + x^2 + ... + x^{2^{m-1}}
        self.abs_trace = [0] * self.q
        for x in range(self.q):
            tr = 0
            y = x
            for _ in range(m):
                tr ^= y
                y = self.mul_table[y][y]
            self.abs_trace[x] = tr

    def _raw_mul(self, a, b):
        res = 0
        m = self.m
        modpoly = self.modpoly
        while b:
            if b & 1:
                res ^= a
            b >>= 1
            a <<= 1
            if a & (1 << m):
                a ^= modpoly
        return res & (self.q - 1)

    def add(self, a, b):
        return a ^ b

    def mul(self, a, b):
        return self.mul_table[a][b]

    def pow(self, a, e):
        res = 1
        base = a
        while e:
            if e & 1:
                res = self.mul_table[res][base]
            base = self.mul_table[base][base]
            e >>= 1
        return res

    def inv(self, a):
        return self.inv_table[a]

    def trace(self, a):
        return self.abs_trace[a]


class GF2Quad:
    """k2 = F_q[w]/(w^2 + w + delta), Tr_{F_q/F_2}(delta)=1.

    Encode u + v w as u | (v << m).  Addition is XOR.  Frobenius q-power is
    u + v w -> (u+v) + v w.  Norm N(u+v w)=u^2+u*v+delta*v^2 and relative
    trace Tr_{k2/k}(u+v w)=v.
    """

    def __init__(self, F):
        self.F = F
        self.q = F.q
        self.m = F.m
        self.N = F.q * F.q
        delta = None
        for d in range(1, F.q):
            if F.trace(d) == 1:
                delta = d
                break
        if delta is None:
            raise ValueError("no relative-trace-one delta")
        self.delta = delta
        # tables
        self.norm_table = [0] * self.N
        self.conj_table = [0] * self.N
        self.rel_trace_table = [0] * self.N
        mask = self.q - 1
        for x in range(self.N):
            u = x & mask
            v = x >> self.m
            u2 = F.mul(u, u)
            uv = F.mul(u, v)
            v2 = F.mul(v, v)
            nrm = u2 ^ uv ^ F.mul(delta, v2)
            self.norm_table[x] = nrm
            self.conj_table[x] = (u ^ v) | (v << self.m)
            self.rel_trace_table[x] = v
        # multiplication table only for tiny fields (N <= 256)
        self.mul_table = None
        if self.N <= 256:
            self.mul_table = [[0] * self.N for _ in range(self.N)]
            for x in range(self.N):
                u = x & mask
                v = x >> self.m
                for y in range(self.N):
                    up = y & mask
                    vp = y >> self.m
                    # (u+v w)(up+vp w) = u up + v vp delta + (u vp + v up + v vp) w
                    c0 = F.add(F.mul(u, up), F.mul(delta, F.mul(v, vp)))
                    c1 = F.add(F.add(F.mul(u, vp), F.mul(v, up)), F.mul(v, vp))
                    self.mul_table[x][y] = c0 | (c1 << self.m)

    def add(self, x, y):
        return x ^ y

    def mul(self, x, y):
        if self.mul_table is not None:
            return self.mul_table[x][y]
        F = self.F
        mask = self.q - 1
        u, v = x & mask, x >> self.m
        up, vp = y & mask, y >> self.m
        c0 = F.add(F.mul(u, up), F.mul(self.delta, F.mul(v, vp)))
        c1 = F.add(F.add(F.mul(u, vp), F.mul(v, up)), F.mul(v, vp))
        return c0 | (c1 << self.m)

    def norm(self, x):
        return self.norm_table[x]

    def conj(self, x):
        """x^q"""
        return self.conj_table[x]

    def trace_k2_f2(self, x):
        # Tr_{k2/F2}(x) = Tr_{k/F2}(Tr_{k2/k}(x)) = Tr_{k/F2}(v)
        return self.F.trace(self.rel_trace_table[x])


def wht_inplace(a, mod):
    """Unnormalized Walsh-Hadamard transform on (F_2)^r indices.

    Each butterfly is (u+v, u-v) mod odd mod.  WHT^2 = N * I mod mod.
    """
    n = len(a)
    h = 1
    while h < n:
        step = h << 1
        for i in range(0, n, step):
            end = i + h
            for j in range(i, end):
                x = a[j]
                y = a[j + h]
                s = x + y
                if s >= mod:
                    s -= mod
                d = x - y
                if d < 0:
                    d += mod
                a[j] = s
                a[j + h] = d
        h = step


def norm_fibers(quad):
    q = quad.q
    fibers = {r: [] for r in range(q)}
    for z in range(quad.N):
        r = quad.norm(z)
        fibers[r].append(z)
    return fibers


def direct_all_radii(p, quad, mod, fibers):
    """C_r(a) = sum_{x: N(x-a)=r} p(x) = sum_{z in fiber r} g_r(z) p(a+z).

    r=0 is the singular/tangent fiber with multiplicity q+1 at z=0:
    g_0(0)=q+1, hence C_0(a)=(q+1)p(a) (the paper's rho p_b(y)).
    """
    q = quad.q
    N = quad.N
    out = []
    for r in range(q):
        vals = [0] * N
        if r == 0:
            w = (q + 1) % mod
            for a in range(N):
                vals[a] = (w * p[a]) % mod
        else:
            supp = fibers[r]
            for a in range(N):
                s = 0
                for z in supp:
                    s += p[a ^ z]
                vals[a] = s % mod
        out.append(vals)
    return out


def wht_all_radii(p, quad, mod, fibers):
    """Same outputs computed by additive convolution via WHT.

    One forward WHT of p is shared across all radii.  For each nonzero radius
    one forward WHT of the norm-fiber indicator, pointwise multiplication, and
    one inverse WHT (unnormalized WHT followed by scaling by N^{-1}, folded
    into the shared transformed p).  r=0 uses the closed form (q+1)p.
    """
    q = quad.q
    N = quad.N
    invN = pow(N, -1, mod)
    p_hat = list(p)
    wht_inplace(p_hat, mod)
    p_hat_scaled = [(v * invN) % mod for v in p_hat]
    out = []
    for r in range(q):
        if r == 0:
            w = (q + 1) % mod
            out.append([(w * p[a]) % mod for a in range(N)])
        else:
            g = [0] * N
            for z in fibers[r]:
                g[z] = 1
            wht_inplace(g, mod)
            prod = [(p_hat_scaled[i] * g[i]) % mod for i in range(N)]
            wht_inplace(prod, mod)
            out.append(prod)
    return out


def trace_character_transform_check(q, mod, rng):
    """For q=4: verify character diagonalization using the actual trace
    pairing chi_xi(x)=(-1)^{Tr_{k2/F2}(xi*x)}, plus additivity of chi.

    Returns number of checked values/triples.
    """
    F = GF2Field(2, 0b111)
    quad = GF2Quad(F)
    N = quad.N
    p = [rng.randrange(mod) for _ in range(N)]
    fibers = norm_fibers(quad)
    # character values +/-1 mod mod
    chi = [[0] * N for _ in range(N)]
    for xi in range(N):
        for x in range(N):
            tr = quad.trace_k2_f2(quad.mul(xi, x))
            chi[xi][x] = 1 if tr == 0 else (mod - 1)
    checks = 0
    # multiplicativity in x (character homomorphism)
    for xi in range(N):
        for x in range(N):
            for y in range(N):
                lhs = chi[xi][x ^ y]
                rhs = (chi[xi][x] * chi[xi][y]) % mod
                assert lhs == rhs
                checks += 1
    # diagonalization of convolution for all radii
    for r in range(q):
        if r == 0:
            g = [0] * N
            g[0] = (q + 1) % mod
        else:
            g = [0] * N
            for z in fibers[r]:
                g[z] = 1
        conv = [0] * N
        for a in range(N):
            s = 0
            for z in range(N):
                if g[z]:
                    s += g[z] * p[a ^ z]
            conv[a] = s % mod
        for xi in range(N):
            fp = 0
            fg = 0
            fc = 0
            row = chi[xi]
            for x in range(N):
                sgn = row[x]
                fp += sgn * p[x]
                fg += sgn * g[x]
                fc += sgn * conv[x]
            fp %= mod
            fg %= mod
            fc %= mod
            assert fc == (fp * fg) % mod
            checks += 1
    return checks


def trace_line_toy(q, mod, rng):
    """Check the trace-case circles: q(q+1) k-affine lines (q finite points
    each) plus the point at infinity.  p has length q^2 finite values + p_inf.
    Returns (lines_checked, identities_checked, total_ring_adds_direct).
    """
    F = GF2Field(q.bit_length() - 1, {2: 0b111, 3: 0b1011, 4: 0b10011, 5: 0b100101}[q.bit_length() - 1])
    # q=4 -> F_2^2; mapping above works because q in {4,8,16,32}
    quad = GF2Quad(F)
    N = quad.N
    p = [rng.randrange(mod) for _ in range(N)]
    p_inf = rng.randrange(mod)
    total = sum(p) % mod
    dirs = [(1, b) for b in range(q)] + [(0, 1)]
    line_sums = []
    incidences = 0
    direction_identities = 0
    for (a, b) in dirs:
        per_dir_total = 0
        for d in range(q):
            s = p_inf
            cnt = 0
            for x in range(N):
                u = x & (q - 1)
                v = x >> F.m
                val = F.add(F.mul(a, u), F.mul(b, v))
                if val == d:
                    s += p[x]
                    cnt += 1
                    incidences += 1
            assert cnt == q
            s %= mod
            line_sums.append(s)
            per_dir_total = (per_dir_total + s) % mod
        assert per_dir_total == (total + q * p_inf) % mod
        direction_identities += 1
    # number of finite line entries plus infinity additions counted as ring adds:
    # per line q point additions + 1 infinity addition (or q+1 additions from 0)
    ring_adds = len(line_sums) * (q + 1)
    return len(line_sums), direction_identities, incidences, ring_adds


def explicit_circle_normalization_check(q, trials, rng):
    """Check e*X^{q+1}+lam*X+lambar*X^q+f = 0 (e!=0) equals
    N_{k2/k}(X-a)=r with a=lambar/e and r=N(lam)/e^2+f/e.

    Returns number of (form, finite root) evaluations checked and number of
    singular/tangent forms checked.
    """
    F = GF2Field(q.bit_length() - 1, {2: 0b111, 3: 0b1011, 4: 0b10011, 5: 0b100101}[q.bit_length() - 1])
    quad = GF2Quad(F)
    N = quad.N
    checks = 0
    tangent_checks = 0
    mask = q - 1
    for ti in range(trials):
        e = rng.randrange(1, q)
        lam = rng.randrange(N)
        einv = F.inv(e)
        if ti % 4 == 0:
            # force the tangent case r=0 by choosing f = N(lam)/e
            f = F.mul(quad.norm(lam), einv)
        else:
            f = rng.randrange(q)
        # center a = lambar/e in k2 (scalar multiplication of conjugate by e^{-1})
        lam_hat = quad.conj(lam)
        ah_u = F.mul(lam_hat & mask, einv)
        ah_v = F.mul(lam_hat >> F.m, einv)
        a = ah_u | (ah_v << F.m)
        # radius r = N(lam)/e^2 + f/e
        r = F.add(F.mul(quad.norm(lam), F.mul(einv, einv)), F.mul(f, einv))
        roots_form = []
        roots_norm = []
        for X in range(N):
            # Evaluate e X^{q+1} + lam X + lambar X^q + f in k2.
            # lam X + lambar X^q = lam X + conj(lam X) lies in k (u-part).
            lamX = quad.mul(lam, X)
            wx = quad.add(lamX, quad.conj(lamX))
            wu = wx & mask
            wv = wx >> F.m
            fv = F.add(F.add(F.mul(e, quad.norm(X)), f), wu) | (wv << F.m)
            if fv == 0:
                roots_form.append(X)
            if quad.norm(X ^ a) == r:
                roots_norm.append(X)
            checks += 1
        assert roots_form == roots_norm
        if r == 0:
            assert roots_form == [a]
            tangent_checks += 1
    return checks, tangent_checks


def ring_op_counts(q):
    """Exact operation-count formulas for all q radii (q-1 nonzero + r=0)."""
    N = q * q
    logN = 2 * (q.bit_length() - 1)  # log2(q^2)
    # direct: nonzero radii (q-1)*N centers * q additions (sum of q+1 unit terms);
    # r=0: N multiplications by (q+1).
    direct_adds = (q - 1) * N * q
    direct_mults = N
    # WHT: forward WHT of p once; per nonzero radius forward WHT of g and inverse WHT.
    # one WHT = N*logN ring additions (N/2 butterflies * logN stages * 2 adds).
    wht_adds = (1 + 2 * (q - 1)) * N * logN
    # multiplications: scale p_hat by N^{-1} once (N mults), pointwise product
    # for each nonzero radius ((q-1)*N), r=0 N mults.
    wht_mults = N + (q - 1) * N + N
    return direct_adds, direct_mults, wht_adds, wht_mults


# ============================================================================
# PART 2: cyclic Z/N batched residual bound, localization, cost model
# ============================================================================

def prime_factors(n):
    res = []
    d = 2
    x = n
    while d * d <= x:
        if x % d == 0:
            res.append(d)
            while x % d == 0:
                x //= d
        d += 1 if d == 2 else 2
    if x > 1:
        res.append(x)
    return res


def smallest_prime_factor(n):
    return min(prime_factors(n)) if n > 1 else 1


def residual_order(a, N):
    a %= N
    if a == 0:
        return 1
    return N // math.gcd(N, a)


def subgroup_order(exps, N):
    g = N
    for a in exps:
        g = math.gcd(g, a % N)
    return N // g


def aggregate_pass(exps, idxs, N, rng):
    """Return (passed, coefficients). passed iff sum r_i a_i == 0 mod N."""
    s = 0
    coeffs = []
    for i in idxs:
        r = rng.randrange(N)
        coeffs.append(r)
        s = (s + r * exps[i]) % N
    return (s == 0), coeffs


def exhaustive_zero_count(exps, N):
    """Count tuples r in (Z/N)^k with sum r_i a_i = 0 mod N exactly."""
    k = len(exps)
    total = N ** k
    cnt = 0
    # enumerate recursively or itertools.product
    import itertools
    for tup in itertools.product(range(N), repeat=k):
        s = 0
        for r, a in zip(tup, exps):
            s += r * a
        if s % N == 0:
            cnt += 1
    return cnt, total


def run_bound_cases(rng):
    emit("2A. Uniform random coefficient bound on cyclic Z/N")
    emit("    Exponents a_i encode residuals E_i = g^{a_i} in cyclic group of order N.")
    emit("    Aggregate check: sum r_i a_i == 0 mod N, r_i uniform in Z/N.")
    cases = [
        (9, "single nonunit exponent order 3", [3]),
        (9, "two dependent order-3 residuals", [3, 6]),
        (25, "single nonunit exponent order 5", [5]),
        (25, "orders 5 and 25", [5, 1]),
        (45, "single nonunit order 3 (smallest prime)", [15]),
        (45, "single nonunit order 5", [9]),
        (45, "two residuals orders 3,5", [15, 9]),
        (45, "two dependent nonunit residuals gen order 3", [15, 30]),
        (45, "unit/primitive residual order 45", [1]),
        (45, "all trivial control", [0, 0, 0]),
        (75, "nonunit residual order 3 (N=3*5^2)", [25]),
        (75, "nonunit residuals orders 5 and 25", [15, 3]),
        (105, "nonunit residuals orders 3 and 5", [35, 21]),
        (105, "primitive residual order 105", [1]),
        (105, "all trivial control", [0, 0, 0, 0]),
        (225, "nonunit residuals orders 3,5,9,25", [75, 45, 25, 9]),
        (225, "two dependent nonunit order-3 residuals", [75, 150]),
        (225, "all trivial control", [0, 0]),
    ]
    emit("    %-5s %-44s %-7s %-8s %-7s %-7s %-8s %-8s %s" %
         ("N", "case", "|H|", "exact", "bound", "trials", "accepts", "emp", "stat"))
    total_trials = 0
    total_nontrivial_trials = 0
    total_trivial_trials = 0
    total_false_accepts_nontrivial = 0
    total_false_rejects_trivial = 0
    empirical_all_pass = True
    exhaustive_checks = 0
    exhaustive_tuples = 0
    exhaustive_all_pass = True
    bound_case_count = 0
    trivial_control_count = 0
    for ci, (N, desc, exps) in enumerate(cases):
        lmin = smallest_prime_factor(N)
        H = subgroup_order(exps, N)
        trivial = all(a % N == 0 for a in exps)
        exact = 1.0 / H
        bound = 1.0 / lmin
        if not trivial:
            assert exact <= bound + 1e-15
        trials = 2000 if trivial else 20000
        accepts = 0
        local_rng = random.Random(MASTER_SEED + 1000 + ci)
        idxs = list(range(len(exps)))
        for _ in range(trials):
            ok, _ = aggregate_pass(exps, idxs, N, local_rng)
            if ok:
                accepts += 1
        emp = accepts / trials
        # statistical check against exact probability (5-sigma + 5)
        exp_acc = trials * exact
        sigma = math.sqrt(max(0.0, trials * exact * (1.0 - exact)))
        ok_stat = abs(accepts - exp_acc) <= 5.0 * sigma + 5.0
        if not trivial:
            # false acceptance is every acceptance of a nontrivial residual vector
            empirical_all_pass = empirical_all_pass and ok_stat
            total_false_accepts_nontrivial += accepts
            total_nontrivial_trials += trials
            bound_case_count += 1
            assert emp <= bound + 0.02  # loose sanity; exact bound proved analytically
        else:
            # all residuals trivial: must always accept; no false rejection
            total_false_rejects_trivial += (trials - accepts)
            empirical_all_pass = empirical_all_pass and (accepts == trials)
            total_trivial_trials += trials
            trivial_control_count += 1
        total_trials += trials
        emit("    %-5d %-44s %-7d %-8.6f %-7.6f %-7d %-8d %-8.6f %s" %
             (N, desc, H, exact, bound, trials, accepts, emp,
              "PASS" if ok_stat else "FAIL"))
        # exhaustive exact count for selected small cases (k<=2, N^k<=60000)
        if len(exps) <= 2 and N ** len(exps) <= 60000 and not trivial and ci in (0, 2, 6, 7, 10, 11, 13):
            cnt, tot = exhaustive_zero_count(exps, N)
            exhaustive_tuples += tot
            exhaustive_checks += 1
            ok_ex = (cnt == tot // H) and (cnt * H == tot)
            exhaustive_all_pass = exhaustive_all_pass and ok_ex
            emit("          exhaustive tuples=%d accepts=%d exact=%d/%d %s" %
                 (tot, cnt, cnt, tot, "PASS" if ok_ex else "FAIL"))
    emit("    Summary: %d probability cases, %d nontrivial trials (%d accepts), "
         "%d trivial control trials (%d false rejects), total trials=%d." %
         (bound_case_count + trivial_control_count, total_nontrivial_trials,
          total_false_accepts_nontrivial, total_trivial_trials,
          total_false_rejects_trivial, total_trials))
    emit("    Empirical-to-exact checks: %s; exhaustive exact-count checks: %d cases, %d tuples, %s." %
         ("PASS" if empirical_all_pass else "FAIL", exhaustive_checks,
          exhaustive_tuples, "PASS" if exhaustive_all_pass else "FAIL"))
    return {
        "cases": bound_case_count + trivial_control_count,
        "nontrivial_trials": total_nontrivial_trials,
        "trivial_trials": total_trivial_trials,
        "total_trials": total_trials,
        "nontrivial_accepts": total_false_accepts_nontrivial,
        "trivial_false_rejects": total_false_rejects_trivial,
        "empirical_all_pass": empirical_all_pass,
        "exhaustive_checks": exhaustive_checks,
        "exhaustive_tuples": exhaustive_tuples,
        "exhaustive_all_pass": exhaustive_all_pass,
    }


def adaptive_residual_toy(rng):
    """Directly instantiate E_z = V_w^{beta_z} V_z^{-beta_w} in exponent form.

    In cyclic order D the logs of V_z=G_z^{M/D} relative to the order-D
    generator are beta^*_z, so the residual exponent is
    beta^*_w*beta_z - beta^*_z*beta_w mod D (candidate scalars beta).
    """
    emit("")
    emit("2B. Paper residual E_z = V_w^{beta_z} V_z^{-beta_w} in cyclic Z/45")
    D = 45
    beta_star = [1, 2, 4, 7, 11, 13, 17, 19, 23, 26]  # generates unit ideal (contains 1)
    # true table up to common unit kappa=7; w=0 has beta_star[0]=1
    kappa = 7
    w = 0
    beta_true = [(kappa * b) % D for b in beta_star]
    # candidate equal up to unit: should have all residuals trivial
    cand_true = beta_true[:]
    # candidate with nonunit error delta=15 at index 3: residual (beta_star_w*15)=15, order 3
    cand_nonunit3 = beta_true[:]
    cand_nonunit3[3] = (cand_nonunit3[3] + 15) % D
    # candidate with nonunit error delta=9 at indices 2,6: residual 9, order 5
    cand_nonunit5 = beta_true[:]
    cand_nonunit5[2] = (cand_nonunit5[2] + 9) % D
    cand_nonunit5[6] = (cand_nonunit5[6] + 9) % D
    # candidate with unit error delta=1 at index 5: residual order 45
    cand_unit = beta_true[:]
    cand_unit[5] = (cand_unit[5] + 1) % D
    cases = [
        ("candidate = 7*beta* (correct up to unit, control)", cand_true),
        ("error delta=15 at z=3 (nonunit residual)", cand_nonunit3),
        ("error delta=9 at z=2,6 (nonunit residual)", cand_nonunit5),
        ("error delta=1 at z=5 (unit residual)", cand_unit),
    ]
    emit("    %-50s %-45s %-4s %-8s %-8s %-7s %s" %
         ("case", "residual", "|H|", "exact", "bound", "trials", "acc/emp"))
    total_trials = 0
    all_ok = True
    for ci, (desc, cand) in enumerate(cases):
        res = [(beta_star[w] * cand[z] - beta_star[z] * beta_true[w]) % D
               for z in range(len(beta_star))]
        H = subgroup_order(res, D)
        lmin = smallest_prime_factor(D)
        trivial = all(a == 0 for a in res)
        trials = 2000 if trivial else 20000
        accepts = 0
        local_rng = random.Random(MASTER_SEED + 2000 + ci)
        idxs = list(range(len(res)))
        for _ in range(trials):
            ok, _ = aggregate_pass(res, idxs, D, local_rng)
            if ok:
                accepts += 1
        emp = accepts / trials
        exact = 1.0 / H
        exp_acc = trials * exact
        sigma = math.sqrt(max(0.0, trials * exact * (1.0 - exact)))
        ok_stat = abs(accepts - exp_acc) <= 5.0 * sigma + 5.0
        if trivial:
            ok_stat = ok_stat and (accepts == trials)
        else:
            ok_stat = ok_stat and (exact <= 1.0 / lmin + 1e-15)
        all_ok = all_ok and ok_stat
        total_trials += trials
        emit("    %-50s %-8s %-8d %-8.6f %-8.6f %-8d %d/%.6f %s" %
             (desc, str(res), H, exact, 1.0 / lmin, trials, accepts, emp,
              "PASS" if ok_stat else "FAIL"))
    emit("    Summary: %d residual cases, %d trials, %s." %
         (len(cases), total_trials, "PASS" if all_ok else "FAIL"))
    return {"cases": len(cases), "trials": total_trials, "pass": all_ok}


def localize_trial(exps, N, rng):
    """One binary-splitting localization trial for a list with >=1 nontrivial residual.

    Node invariant: the subset was certified to contain a nontrivial residual
    by a failed aggregate test on exactly that subset.  A failed aggregate test
    is one-sided: it proves at least one residual in the subset is nontrivial.
    A passed child test may be a false acceptance; if both children pass, retry
    the node with fresh randomness.  Returns a dict with the located index and
    event counts.  The returned index is always truly nontrivial because the
    singleton subset's aggregate test failed.
    """
    n = len(exps)
    stats = {
        "tests": 0,
        "root_false_accepts": 0,
        "node_both_pass_retries": 0,
        "child_false_accepts_observed": 0,
        "root_retries_recovered": 0,
        "retry_events": [],
    }
    all_idxs = list(range(n))

    # Root: repeat until a failed test certifies whole set nontrivial.
    while True:
        ok, _ = aggregate_pass(exps, all_idxs, N, rng)
        stats["tests"] += 1
        if not ok:
            break
        # false acceptance of the full nontrivial batch
        stats["root_false_accepts"] += 1
        stats["child_false_accepts_observed"] += 1
        stats["retry_events"].append(("root_false_accept", stats["root_false_accepts"], stats["tests"]))
    stats["root_retries_recovered"] = stats["root_false_accepts"]

    def node(idxs):
        if len(idxs) == 1:
            return idxs[0]
        mid = len(idxs) // 2
        left = idxs[:mid]
        right = idxs[mid:]
        while True:
            ok_l, _ = aggregate_pass(exps, left, N, rng)
            stats["tests"] += 1
            left_nontrivial = any(exps[i] % N != 0 for i in left)
            if ok_l and left_nontrivial:
                stats["child_false_accepts_observed"] += 1
                stats["retry_events"].append(("child_pass_but_nontrivial", "L", len(left), stats["tests"]))
            if not ok_l:
                # failed test proves left contains a nontrivial residual
                return node(left)
            ok_r, _ = aggregate_pass(exps, right, N, rng)
            stats["tests"] += 1
            right_nontrivial = any(exps[i] % N != 0 for i in right)
            if ok_r and right_nontrivial:
                stats["child_false_accepts_observed"] += 1
                stats["retry_events"].append(("child_pass_but_nontrivial", "R", len(right), stats["tests"]))
            if not ok_r:
                return node(right)
            # both children passed while parent is known nontrivial:
            # at least one child test was a false acceptance. Retry node fresh.
            stats["node_both_pass_retries"] += 1
            stats["retry_events"].append(("both_children_pass_retry", len(idxs), stats["tests"]))
            # loop re-tests children with fresh independent coefficients

    idx = node(all_idxs)
    stats["index"] = idx
    return stats


def run_localization_tests(rng):
    emit("")
    emit("2C. Binary-splitting failure localization (fresh random coefficients)")
    scenarios = [
        (45, 16, [(0, 15), (5, 9), (11, 3)], 300, "mixed orders 3,5,15"),
        (105, 32, [(7, 35), (19, 21), (28, 3)], 200, "mixed orders 3,5,35"),
        (225, 8, [(1, 75), (6, 45)], 200, "orders 3,5 in 3^2*5^2"),
        (25, 8, [(4, 5)], 200, "single order-5 residual"),
    ]
    total_trials = 0
    total_tests = 0
    total_root_misses = 0
    total_node_retries = 0
    total_child_false = 0
    total_wrong = 0
    total_correct = 0
    all_event_samples = []
    for si, (N, length, nonzero, trials, desc) in enumerate(scenarios):
        exps = [0] * length
        for pos, val in nonzero:
            exps[pos] = val % N
        lmin = smallest_prime_factor(N)
        local_rng = random.Random(MASTER_SEED + 3000 + si)
        tests_list = []
        root_miss = 0
        node_retry = 0
        child_false = 0
        wrong = 0
        correct = 0
        sample_events = []
        for tr in range(trials):
            st = localize_trial(exps, N, local_rng)
            tests_list.append(st["tests"])
            root_miss += st["root_false_accepts"]
            node_retry += st["node_both_pass_retries"]
            child_false += st["child_false_accepts_observed"]
            if exps[st["index"]] % N != 0:
                correct += 1
            else:
                wrong += 1
            if len(sample_events) < 4 and st["retry_events"]:
                sample_events.append((tr, st["tests"], st["root_false_accepts"],
                                      st["node_both_pass_retries"], st["index"],
                                      st["retry_events"][:2]))
        total_trials += trials
        total_tests += sum(tests_list)
        total_root_misses += root_miss
        total_node_retries += node_retry
        total_child_false += child_false
        total_wrong += wrong
        total_correct += correct
        all_event_samples.extend(sample_events[:2])
        emit("    N=%d len=%d nonzero=%s trials=%d lmin=%d bound=1/%d | "
             "root_false_acc=%d node_retries=%d total_false_child_acc=%d | "
             "tests total=%d avg=%.3f max=%d | correct=%d wrong=%d" %
             (N, length, nonzero, trials, lmin, lmin, root_miss, node_retry,
              child_false, sum(tests_list), sum(tests_list) / trials,
              max(tests_list), correct, wrong))
    # all-trivial control: root tests always accept, no localization required
    trivial_trials = 1000
    trivial_false_rejects = 0
    trivial_passes = 0
    ctrl_rng = random.Random(MASTER_SEED + 3999)
    exps_triv = [0] * 16
    for _ in range(trivial_trials):
        ok, _ = aggregate_pass(exps_triv, list(range(16)), 45, ctrl_rng)
        if ok:
            trivial_passes += 1
        else:
            trivial_false_rejects += 1
    emit("    All-trivial control: N=45 len=16 trials=%d passes=%d false_rejects=%d" %
         (trivial_trials, trivial_passes, trivial_false_rejects))
    emit("    Summary: %d localization trials, %d correct, %d wrong, %d total aggregate tests "
         "(avg %.3f), root false accepts=%d, both-child-pass retries=%d, observed false child accepts=%d." %
         (total_trials, total_correct, total_wrong, total_tests,
          total_tests / total_trials, total_root_misses, total_node_retries,
          total_child_false))
    emit("    All returned locations exact: %s. Recovery after false accepts: %s (%d root misses, %d node retries)." %
         ("PASS" if total_wrong == 0 else "FAIL",
          "PASS" if total_wrong == 0 and (total_root_misses + total_node_retries) > 0 else "CHECK",
          total_root_misses, total_node_retries))
    emit("    Deterministic sample event logs (trial, tests_so_far, root_misses, node_retries, located_index, event_head):")
    for ev in all_event_samples[:8]:
        emit("      %s" % (ev,))
    return {
        "trials": total_trials,
        "correct": total_correct,
        "wrong": total_wrong,
        "tests": total_tests,
        "root_misses": total_root_misses,
        "node_retries": total_node_retries,
        "child_false": total_child_false,
        "trivial_trials": trivial_trials,
        "trivial_false_rejects": trivial_false_rejects,
    }


# -------------------- multi-exponentiation / cost accounting ----------------

def binary_exp_ops(exp):
    """Left-to-right binary exponentiation group operations (squares + mults)."""
    if exp <= 0:
        return 0
    return (exp.bit_length() - 1) + (bin(exp).count("1") - 1)


def pippenger_additive(bases, exponents, mod, w):
    """Compute sum_i exponents[i]*bases[i] mod mod by Pippenger buckets.

    Returns (result, group_additions, doublings, bucket_accum_adds,
             digit_bucket_adds, windows).
    """
    ell = max(1, max(exponents).bit_length()) if exponents else 1
    nw = (ell + w - 1) // w
    mask = (1 << w) - 1
    acc = 0
    ops_add = 0
    ops_dbl = 0
    bucket_adds = 0
    accum_adds = 0
    first = True
    for j in range(nw - 1, -1, -1):
        if not first:
            for _ in range(w):
                acc = (acc + acc) % mod
                ops_dbl += 1
        buckets = {}
        for i, base in enumerate(bases):
            d = (exponents[i] >> (j * w)) & mask
            if d:
                buckets[d] = (buckets.get(d, 0) + base) % mod
                bucket_adds += 1
        running = 0
        S = 0
        for d in range(mask, 0, -1):
            if d in buckets and buckets[d] != 0:
                running = (running + buckets[d]) % mod
                accum_adds += 1
            if running != 0:
                S = (S + running) % mod
                accum_adds += 1
        if S != 0:
            acc = (acc + S) % mod
            ops_add += 1
        first = False
    return acc, ops_add + bucket_adds + accum_adds, ops_dbl, accum_adds, bucket_adds, nw


def run_pippenger_correctness(rng):
    emit("")
    emit("2D. Pippenger bucket multi-exponentiation correctness and exact toy op counts")
    tests = 0
    all_ok = True
    configs = [(32, 12, 3), (64, 16, 4), (128, 24, 5), (256, 32, 6)]
    for (m, ell, w) in configs:
        mod = (1 << 61) - 1  # prime; additive group mod mod (cyclic large order)
        bases = [rng.randrange(mod) for _ in range(m)]
        exps = [rng.randrange(1 << ell) for _ in range(m)]
        expected = sum(e * b for e, b in zip(exps, bases)) % mod
        got, adds, dbl, accum_adds, bucket_adds, nw = pippenger_additive(bases, exps, mod, w)
        naive = sum(binary_exp_ops(e) for e in exps)
        ok = (got == expected)
        all_ok = all_ok and ok
        tests += 1
        emit("    m=%-3d ell=%-2d w=%d windows=%d: Pippenger adds=%d (dbl=%d bucket=%d accum=%d) "
             "naive_separate=%-5d ok=%s" %
             (m, ell, w, nw, adds, dbl, bucket_adds, accum_adds, naive, ok))
    emit("    Summary: %d Pippenger correctness configs, %s." %
         (tests, "PASS" if all_ok else "FAIL"))
    return {"tests": tests, "pass": all_ok}


def batch_pippenger_cost(m, ell, w):
    """Deterministic worst-case operation/read accounting model for one batched check.

    Cost of computing prod_i V_i^{r_i} by Pippenger bucket method followed by
    V_w^A and B^{beta_w}.  Uses expected bit cost of random r_i:
      per window: m digit-bucket adds + up to 2*(2^w-1) bucket accumulation;
      w doublings between windows; plus two ell-bit exponentiations (~3*ell adds).
    """
    nw = (ell + w - 1) // w
    bucket = (1 << w) - 1
    pip_adds = nw * (m + 2 * bucket + w) + 3 * ell
    reads_one_window_at_a_time = m * nw
    reads_all_windows_bucketed = m
    memory_bucket_one_window = 1 << w
    memory_bucket_all_windows = nw * (1 << w)
    random_bits = m * ell
    scalar_mod_mults = m
    return {
        "group_mults": pip_adds,
        "reads_stream": reads_one_window_at_a_time,
        "reads_allw": reads_all_windows_bucketed,
        "mem_bucket_stream": memory_bucket_one_window,
        "mem_bucket_allw": memory_bucket_all_windows,
        "random_bits": random_bits,
        "scalar_mod_mults": scalar_mod_mults,
        "windows": nw,
    }


def optimal_pippenger_w(m, ell):
    best = None
    for w in range(1, min(ell, 30) + 1):
        c = batch_pippenger_cost(m, ell, w)
        if best is None or c["group_mults"] < best[1]["group_mults"]:
            best = (w, c)
    return best


def run_cost_tables():
    emit("")
    emit("2E. Verification cost comparison (operation-count model; not a runtime claim)")
    emit("    Reference: existing adaptive per-z exact test costs ~2 exponentiations per z:")
    emit("    expected group mults ~ 3*m*ell (1.5*ell each), reads m, random bits 0.")
    emit("    Existing randomized.tex Bezout check is also ~3*m*ell (build v + q checks).")
    emit("")
    # Small/medium toy parameters where exact numbers are readable
    emit("    Small/medium parameter model (expected binary-exponentiation cost):")
    emit("    %-8s %-5s %-16s %-16s %-16s %-12s %-12s" %
         ("m", "ell", "existing_gmults", "batch_naive_g", "batch_pipp_w", "w_best", "read_mult"))
    for (m, ell) in [(64, 32), (256, 64), (1024, 128)]:
        existing = 3 * m * ell
        naive = int(1.5 * m * ell) + 3 * ell
        w, c = optimal_pippenger_w(m, ell)
        emit("    %-8d %-5d %-16d %-16d %-16d w=%-10d %.2f" %
             (m, ell, existing, naive, c["group_mults"], w,
              c["reads_stream"] / m))
    emit("")
    # Paper-scale illustration (parameter arithmetic only; explicitly impractical)
    emit("    Paper-scale parameter arithmetic illustration (v1.3 basic n=256 params):")
    emit("    d=512, s=16384, q=s^2=2^28, |Omega_C|~q/2 => m~2^27 bases, ell<=256 bits.")
    emit("    (Only arithmetic on stated parameters; no end-to-end claim.)")
    m = 1 << 27
    ell = 256
    existing = 3 * m * ell
    naive = int(1.5 * m * ell) + 3 * ell
    w, c = optimal_pippenger_w(m, ell)
    emit("    existing pair test: group_mults~%d (%.3e), reads=%d (%.3e), random_bits=0" %
         (existing, existing, m, m))
    emit("    batch naive:        group_mults~%d (%.3e), reads=%d, random_bits=%d (%.2f Gbit), scalar_mod_mults=%d" %
         (naive, naive, m, c["random_bits"], c["random_bits"] / 1e9, c["scalar_mod_mults"]))
    emit("    batch Pippenger:    w_best=%d windows=%d, group_mults~%d (%.3e), speedup_vs_existing=%.1fx" %
         (w, c["windows"], c["group_mults"], c["group_mults"], existing / c["group_mults"]))
    emit("                        reads_stream=%d (%.2fx existing), reads_allw=%d, bucket_memory_stream=%d elements" %
         (c["reads_stream"], c["reads_stream"] / m, c["reads_allw"], c["mem_bucket_stream"]))
    emit("                        bucket_memory_allw=%d elements (~%.1f MB at 32 B/elem), random_bits=%d, scalar_mod_mults=%d" %
         (c["mem_bucket_allw"], c["mem_bucket_allw"] * 32 / 1e6, c["random_bits"], c["scalar_mod_mults"]))
    # Localization expected extra cost after a failed batch: at each level test
    # one shrinking half; expected ~1.5 tests per level (two if nontrivial in
    # right half, one if in left), fresh optimal bucket window per subset.
    loc_gmults = 0
    loc_reads = 0
    loc_rand = 0
    loc_tests = 0
    s = m // 2
    while s >= 1:
        wl, cl = optimal_pippenger_w(max(1, s), ell)
        # expected 1.5 subset tests per level (assuming one failing index uniformly placed)
        loc_gmults += int(1.5 * cl["group_mults"])
        loc_reads += int(1.5 * cl["reads_stream"])
        loc_rand += int(1.5 * cl["random_bits"])
        loc_tests += 2  # approx level tests count; geometric sizes
        s //= 2
    emit("    localization one failing batch (expected one-test-left/possible-right model, geometric subset sizes):")
    emit("      extra group_mults~%.3e (%.1fx one full Pippenger batch; %.2fx existing test)" %
         (loc_gmults, loc_gmults / c["group_mults"], loc_gmults / existing))
    emit("      extra reads~%.3e, extra random_bits~%.3e, levels=%d" %
         (loc_reads, loc_rand, m.bit_length() - 1))
    emit("    On a failing candidate: batch + localization group_mults~%.3e = %.2fx existing pair test." %
         (c["group_mults"] + loc_gmults,
          (c["group_mults"] + loc_gmults) / existing))
    emit("    On a passing candidate: must still pay exact per-z/Bezout check for a")
    emit("    deterministic or Las Vegas certificate (batch check is extra overhead);")
    emit("    alternatively accept Monte Carlo error <=1/l_min per test and repeat t times")
    emit("    (adds factor t) if intermediate false acceptance is to be controlled.")
    # small toy localization counts for demonstration
    emit("    Note: table reads are one full table scan per window in the one-window-at-a-time")
    emit("    implementation; storing all window buckets reads each base once but costs")
    emit("    windows*2^w field elements of temporary memory (shown above).")
    emit("    Cache/reuse: V_z depends on current modulus D, so every split/recompute V_z")
    emit("    invalidates both the existing and batched checks; fresh random r_z cannot be")
    emit("    precomputed or shared across candidates. Final exact verification is still needed")
    emit("    for deterministic/Las Vegas certificates.")
    return {
        "paper_existing_gmults": existing,
        "paper_pippenger_gmults": c["group_mults"],
        "paper_speedup": existing / c["group_mults"],
        "paper_best_w": w,
        "paper_read_stream_mult": c["reads_stream"] / m,
        "paper_loc_gmults": loc_gmults,
        "paper_batch_plus_loc_over_existing": (c["group_mults"] + loc_gmults) / existing,
    }


# ============================================================================
# Main
# ============================================================================

def part1(rng):
    section("PART 1 (Idea 11): exact norm-fiber circles and additive WHT transform")
    emit("Field convention: k=F_q (q=2^m), k2=F_q[w]/(w^2+w+delta), Tr_{k/F2}(delta)=1.")
    emit("Norm N(u+v w)=u^2+u*v+delta*v^2, relative trace Tr_{k2/k}(u+v w)=v.")
    emit("Circle equation from TeX: for e!=0,")
    emit("  e X^{q+1}+lam X+lambar X^q+f=0  <=>  N_{k2/k}(X-a)=r,")
    emit("  a=lambar/e, r=N(lam)/e^2+f/e.  r!=0: q+1 distinct roots (norm fiber);")
    emit("  r=0: tangent form, sole root a of multiplicity q+1.  e=0,lam!=0: trace")
    emit("  affine k-line (q finite roots) + infinity; e=lam=0: infinity mult q+1.")
    emit("Current vector p(x) has x in P^1(k2): finite x in k2 (q^2 entries) plus infinity.")
    emit("C_r(a)=sum_{x: N(x-a)=r} p(x)=sum_z g_r(z)p(a+z) (char 2: +=-).")
    emit("")

    polys = {2: 0b111, 3: 0b1011, 4: 0b10011, 5: 0b100101}
    mods = [15, 45]
    qs = [4, 8, 16, 32]

    total_entries_checked = 0
    total_field_xor_checks = 0
    total_norm_fiber_checks = 0
    total_shift_entries = 0
    total_singular_entries = 0
    singular_weight_diffs = 0
    total_explicit_forms = 0
    total_explicit_eval = 0
    tangent_forms_checked = 0
    all_exact = True
    timing_rows = []
    trace_check_count = 0
    trace_line_total = 0
    trace_line_incidence_total = 0
    trace_line_adds_total = 0

    emit("%-4s %-3s %-5s %-7s %-16s %-16s %s" %
         ("q", "m", "mod", "N=q^2", "max|direct-WHT|", "translation", "singular r=0"))
    for q in qs:
        m = q.bit_length() - 1
        F = GF2Field(m, polys[m])
        quad = GF2Quad(F)
        N = quad.N
        fibers = norm_fibers(quad)
        # fiber structure checks: nonzero fibers size q+1, zero fiber size 1
        for r in range(q):
            if r == 0:
                assert len(fibers[0]) == 1 and fibers[0][0] == 0
            else:
                assert len(fibers[r]) == q + 1
            total_norm_fiber_checks += 1
        for mod in mods:
            local_rng = random.Random(MASTER_SEED + 100 * q + mod)
            p = [local_rng.randrange(mod) for _ in range(N)]
            direct = direct_all_radii(p, quad, mod, fibers)
            viawht = wht_all_radii(p, quad, mod, fibers)
            maxdiff = 0
            for r in range(q):
                for a in range(N):
                    diff = (direct[r][a] - viawht[r][a]) % mod
                    if diff:
                        maxdiff = max(maxdiff, min(diff, mod - diff))
                    total_entries_checked += 1
            ok = (maxdiff == 0)
            all_exact = all_exact and ok
            # singular r=0 weighted control: expected (q+1)p[a]
            sing_ok = all(direct[0][a] == ((q + 1) * p[a]) % mod for a in range(N))
            total_singular_entries += N
            if not sing_ok:
                all_exact = False
            # count differences if one used unweighted indicator [N(z)=0]
            singular_weight_diffs += sum(
                1 for a in range(N) if direct[0][a] != p[a] % mod)
            # translation shift: p'(x)=p(x+t), expect C'_r(a)=C_r(a+t)
            t = 1 + (local_rng.randrange(1, N))  # nonzero k2 element, t=0 avoided
            if t >= N:
                t = 1
            p2 = [p[x ^ t] for x in range(N)]
            direct2 = direct_all_radii(p2, quad, mod, fibers)
            shift_ok = True
            for r in range(q):
                for a in range(N):
                    if direct2[r][a] != direct[r][a ^ t]:
                        shift_ok = False
                    total_shift_entries += 1
            all_exact = all_exact and shift_ok
            emit("%-4d %-3d %-5d %-7d %-16d %-16s %s" %
                 (q, m, mod, N, maxdiff, "PASS" if shift_ok else "FAIL",
                  "PASS" if sing_ok else "FAIL"))
        # explicit circle-form normalization check
        forms = 60 if q <= 16 else 30
        evals, tang = explicit_circle_normalization_check(q, forms, random.Random(MASTER_SEED + 200 + q))
        total_explicit_forms += forms
        total_explicit_eval += evals
        tangent_forms_checked += tang

    emit("")
    emit("Field/norm structural checks: %d fiber-size checks PASS; direct-vs-WHT entries compared=%d (max diff 0: %s);" %
         (total_norm_fiber_checks, total_entries_checked, "PASS" if all_exact else "FAIL"))
    emit("translation-shift entries checked=%d; singular r=0 weighted entries checked=%d (unweighted-vs-weighted differing entries=%d);" %
         (total_shift_entries, total_singular_entries, singular_weight_diffs))
    emit("explicit quartic circle-form normalization: %d forms, %d finite evaluations, %d tangent forms checked." %
         (total_explicit_forms, total_explicit_eval, tangent_forms_checked))

    # Trace-character diagonalization q=4
    trace_check_count = trace_character_transform_check(4, 15, random.Random(MASTER_SEED + 301))
    emit("Trace-pairing character diagonalization q=4 mod 15: %d character/convolution checks PASS." %
         trace_check_count)

    # Trace line exceptional family
    emit("")
    emit("Trace-line exceptional circles (q(q+1) affine k-lines + infinity), direct tabulation:")
    emit("%-4s %-5s %-10s %-14s %-10s %s" %
         ("q", "mod", "lines", "incidences", "dir_ids", "ring_adds"))
    for q in qs:
        mod = 15
        lines, dir_ids, inc, adds = trace_line_toy(q, mod, random.Random(MASTER_SEED + 400 + q))
        trace_line_total += lines
        trace_line_incidence_total += inc
        trace_line_adds_total += adds
        emit("%-4d %-5d %-10d %-14d %-10d %d" %
             (q, mod, lines, inc, dir_ids, adds))
    emit("Trace-line totals over q=4,8,16,32: lines=%d, finite incidences=%d, direct ring additions=%d." %
         (trace_line_total, trace_line_incidence_total, trace_line_adds_total))

    # Cost/timing table
    emit("")
    emit("All-radii cost: exact ring-op formulas and measured toy timings (single run)")
    emit("%-4s %-7s %-12s %-12s %-12s %-12s %-10s %-10s %s" %
         ("q", "N=q^2", "direct_add", "direct_mul", "wht_add", "wht_mul",
          "direct_ms", "wht_ms", "stream_mem"))
    for q in qs:
        m = q.bit_length() - 1
        F = GF2Field(m, polys[m])
        quad = GF2Quad(F)
        N = quad.N
        fibers = norm_fibers(quad)
        da, dm, wa, wm = ring_op_counts(q)
        mod = 15
        local_rng = random.Random(MASTER_SEED + 500 + q)
        p = [local_rng.randrange(mod) for _ in range(N)]
        t0 = time.perf_counter()
        _ = direct_all_radii(p, quad, mod, fibers)
        t1 = time.perf_counter()
        _ = wht_all_radii(p, quad, mod, fibers)
        t2 = time.perf_counter()
        dms = (t1 - t0) * 1000.0
        wms = (t2 - t1) * 1000.0
        # live memory for streaming WHT: p_hat, transformed g/prod workspace (2*N),
        # output array if one radius materialized (N); report O(N) approximate.
        stream_mem = 3 * N
        timing_rows.append((q, N, da, dm, wa, wm, dms, wms))
        emit("%-4d %-7d %-12d %-12d %-12d %-12d %-10.3f %-10.3f O(%d) [live=3N]" %
             (q, N, da, dm, wa, wm, dms, wms, stream_mem))
    emit("Asymptotics: fixed nonzero radius direct N(q+1)=q^2(q+1) adds vs WHT")
    emit("O(N log N)=O(q^2 log q); all q radii direct ~q^4 vs WHT O(q^3 log q).")
    emit("All-circuits output count if materialized: q * N = q^3 ring values; streaming one")
    emit("radius at a time keeps O(q^2) live ring elements (plus O(q^3) only if all outputs stored).")
    emit("Distinct finite circles: q^2(q-1) nonsingular norm + q^2 tangent + q(q+1) trace-incidence")
    emit("families = q^3+q^2+q total norm/trace rows before tangent/infinity bookkeeping (O(q^3)).")
    emit("Small-q crossover: exact addition counts favor direct at q=4,8,16 (e.g. 61440 vs 63488 at q=16)")
    emit("and favor WHT additions by q=32 (645120 vs 1015808); asymptotically q^3 log q < q^4.")
    emit("Python constant overhead is larger for WHT at these toy sizes (timings shown, not asymptotic).")

    return {
        "entries_checked": total_entries_checked,
        "shift_entries": total_shift_entries,
        "singular_entries": total_singular_entries,
        "explicit_forms": total_explicit_forms,
        "explicit_eval": total_explicit_eval,
        "tangent_forms": tangent_forms_checked,
        "fiber_checks": total_norm_fiber_checks,
        "trace_char_checks": trace_check_count,
        "trace_lines": trace_line_total,
        "trace_incidences": trace_line_incidence_total,
        "all_pass": all_exact,
    }


def part2(rng):
    section("PART 2 (Idea 20): randomized batched verification in cyclic order D")
    emit("Residual setup from preprint adaptive.tex eq.(adapt-test):")
    emit("  V_z=G_z^{M/D}; test V_w^{beta_z}=V_z^{beta_w} for every z;")
    emit("  E_z=V_w^{beta_z} V_z^{-beta_w}; all E_z=1 iff candidate matches.")
    emit("Batched check: prod_z E_z^{r_z}=V_w^{sum r_z beta_z} (prod V_z^{r_z})^{-beta_w}=1.")
    emit("Exact acceptance probability in cyclic order D: 1/|H| where H=<E_z>, <=1/l_min(D).")
    emit("")
    bound_stats = run_bound_cases(random.Random(MASTER_SEED + 11))
    adapt_stats = adaptive_residual_toy(random.Random(MASTER_SEED + 12))
    loc_stats = run_localization_tests(random.Random(MASTER_SEED + 13))
    pip_stats = run_pippenger_correctness(random.Random(MASTER_SEED + 14))
    cost_stats = run_cost_tables()
    return {
        "bound": bound_stats,
        "adaptive": adapt_stats,
        "localization": loc_stats,
        "pippenger": pip_stats,
        "cost": cost_stats,
    }


def main():
    rng = random.Random(MASTER_SEED)
    emit("c10 binary solve/verify toy diagnostics (deterministic seeded, stdlib only)")
    emit("master seed = %d; Python runtime measurement active" % MASTER_SEED)
    p1 = part1(rng)
    p2 = part2(rng)
    section("FINAL SUMMARY")
    emit("Idea 11 exact finite-field tests: entries direct-vs-WHT=%d (all zero diff=%s), "
         "translation entries=%d, singular r=0 entries=%d, explicit circle forms=%d (%d evaluations, "
         "%d tangent), trace-character checks=%d, trace lines=%d." %
         (p1["entries_checked"], p1["all_pass"], p1["shift_entries"],
          p1["singular_entries"], p1["explicit_forms"], p1["explicit_eval"],
          p1["tangent_forms"], p1["trace_char_checks"], p1["trace_lines"]))
    b = p2["bound"]
    emit("Idea 20 probability tests: %d cyclic Z/N cases, nontrivial trials=%d (accepts=%d), "
         "trivial control trials=%d (false rejects=%d), total trials=%d; empirical PASS=%s; "
         "exhaustive exact-count checks=%d (%d tuples) PASS=%s; adaptive residual toy cases=%d "
         "trials=%d PASS=%s." %
         (b["cases"], b["nontrivial_trials"], b["nontrivial_accepts"],
          b["trivial_trials"], b["trivial_false_rejects"], b["total_trials"],
          b["empirical_all_pass"], b["exhaustive_checks"], b["exhaustive_tuples"],
          b["exhaustive_all_pass"], p2["adaptive"]["cases"], p2["adaptive"]["trials"],
          p2["adaptive"]["pass"]))
    l = p2["localization"]
    emit("Idea 20 localization: %d nontrivial trials, correct=%d, wrong=%d, aggregate tests=%d "
         "(avg=%.3f), root false accepts=%d, both-child-pass retries=%d, observed false child "
         "accepts=%d; all-trivial control trials=%d false rejects=%d." %
         (l["trials"], l["correct"], l["wrong"], l["tests"],
          l["tests"] / l["trials"], l["root_misses"], l["node_retries"],
          l["child_false"], l["trivial_trials"], l["trivial_false_rejects"]))
    c = p2["cost"]
    emit("Idea 20 cost model: Pippenger correctness configs=%d PASS=%s; paper-scale illustration "
         "m=2^27, ell=256: existing group_mults~%.3e vs Pippenger~%.3e (%.1fx, w=%d), "
         "one-window reads=%.1fx, batch+localization/ existing=%.2fx." %
         (p2["pippenger"]["tests"], p2["pippenger"]["pass"],
          c["paper_existing_gmults"], c["paper_pippenger_gmults"],
          c["paper_speedup"], c["paper_best_w"], c["paper_read_stream_mult"],
          c["paper_batch_plus_loc_over_existing"]))
    elapsed = time.perf_counter() - T_START
    emit("Total internal runtime: %.3f s" % elapsed)


if __name__ == "__main__":
    main()
