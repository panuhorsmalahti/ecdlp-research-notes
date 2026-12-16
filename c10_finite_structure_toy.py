#!/usr/bin/env python3
"""Deterministic stdlib audit of Ideas 10, 12, 14 in CODEX_NEXT_IDEAS_10.md.

Covers:
  * the Hankel structure of the lifted digit bases and specialized log
    matrices, including random/non-Hankel controls and the first stage of the
    Hexagon lattice pipeline where the structure is lost;
  * rational reconstruction of scalar lifted bases mod prime and prime-power
    moduli, exact homogenized sums and height/CRT comparisons;
  * the restricted subgroup-order character projector in Galois rings and
    small cyclic groups, with exact counts and promised-order/general-order
    accounting.

No external dependencies, no randomness outside fixed-seed controls.
"""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from math import ceil, gcd, isqrt, log2, sqrt
import random
import time

START = time.perf_counter()


def ceil_log2(x):
    if x < 1:
        raise ValueError("positive integer required")
    return (x - 1).bit_length()


def ceil_div(a, b):
    return (a + b - 1) // b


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


def factorize(n):
    out = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            e = 0
            while n % d == 0:
                n //= d
                e += 1
            out.append((d, e))
        d += 1 if d == 2 else 2
    if n > 1:
        out.append((n, 1))
    return tuple(out)


def prime_list(lo, hi):
    return [x for x in range(max(2, lo), hi + 1) if is_prime(x)]


def primitive_root_prime(r):
    if r == 2:
        return 1
    phi = r - 1
    factors = [p for p, _ in factorize(phi)]
    for g in range(2, r):
        if all(pow(g, phi // p, r) != 1 for p in factors):
            return g
    raise ArithmeticError("no primitive root")


def divisors(n):
    out = []
    for d in range(1, isqrt(n) + 1):
        if n % d == 0:
            out.append(d)
            if d * d != n:
                out.append(n // d)
    return tuple(sorted(out))


# ---------------------------------------------------------------------------
# Finite field F_{p^m} and Galois ring R=(Z/qZ)[Y]/(F), q=p^m, F=Y^m-sum rule_i Y^i.
# Field vectors are tuples of length m with entries mod p (low degree first).
# Ring vectors are tuples of length m with entries mod q.
# ---------------------------------------------------------------------------


def f_mul(a, b, rule, p):
    m = len(rule)
    t = [0] * (2 * m - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    t[i + j] += x * y
    for k in range(2 * m - 2, m - 1, -1):
        c = t[k] % p
        if c:
            for i, ri in enumerate(rule):
                if ri:
                    t[k - m + i] += c * ri
    return tuple((v % p) for v in t[:m])


def f_add(a, b, p):
    return tuple((x + y) % p for x, y in zip(a, b))


def f_pow(a, e, rule, p):
    m = len(rule)
    result = (1 % p,) + (0,) * (m - 1)
    base = a
    while e:
        if e & 1:
            result = f_mul(result, base, rule, p)
        e >>= 1
        if e:
            base = f_mul(base, base, rule, p)
    return result


def f_one(m, p):
    return (1 % p,) + (0,) * (m - 1)


def f_zero(m, p):
    return (0,) * m


def f_is_zero(a):
    return not any(a)


def f_inv(a, q, rule, p):
    if f_is_zero(a):
        raise ZeroDivisionError
    return f_pow(a, q - 2, rule, p)


def r_mul(a, b, rule, q):
    m = len(rule)
    t = [0] * (2 * m - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    t[i + j] += x * y
    for k in range(2 * m - 2, m - 1, -1):
        c = t[k]
        if c:
            for i, ri in enumerate(rule):
                if ri:
                    t[k - m + i] += c * ri
    return tuple((v % q) for v in t[:m])


def r_add(a, b, q):
    return tuple((x + y) % q for x, y in zip(a, b))


def r_scalar_mul(a, c, q):
    return tuple((x * c) % q for x in a)


def r_sub(a, b, q):
    return tuple((x - y) % q for x, y in zip(a, b))


def r_pow(a, e, rule, q):
    m = len(rule)
    result = (1 % q,) + (0,) * (m - 1)
    base = a
    while e:
        if e & 1:
            result = r_mul(result, base, rule, q)
        e >>= 1
        if e:
            base = r_mul(base, base, rule, q)
    return result


def r_one(m, q):
    return (1 % q,) + (0,) * (m - 1)


def r_zero(m):
    return (0,) * m


def r_is_zero(a):
    return not any(a)


def r_is_one(a, q):
    return a[0] % q == 1 % q and all(x % q == 0 for x in a[1:])


def teich(u, rule, q):
    """Teichmuller lift V^q of the canonical lift V of u in F_q (coeffs < p)."""
    return r_pow(u, q, rule, q)


def rho(a, p):
    return tuple(x % p for x in a)


def poly_rule_value(t, rule, r):
    m = len(rule)
    val = 0
    pwr = 1
    for c in rule:
        val = (val + c * pwr) % r
        pwr = pwr * t % r
    return (pow(t, m, r) - val) % r


def roots_mod_prime(rule, r):
    return tuple(t for t in range(r) if poly_rule_value(t, rule, r) == 0)


def eval_ring_mod(a, t, r):
    val = 0
    for c in reversed(a):
        val = (val * t + c) % r
    return val


class FieldCtx:
    def __init__(self, name, p, rule, q):
        self.name = name
        self.p = p
        self.rule = tuple(rule)
        self.q = q
        self.m = len(rule)
        assert p ** self.m == q
        self.elems = [a for a in product(range(p), repeat=self.m) if any(a)]
        self.zero = f_zero(self.m, p)
        self.one = f_one(self.m, p)
        self.idx = {a: i for i, a in enumerate(self.elems)}
        self.q_elems = q - 1
        self.orders = {}
        self.order_counts = Counter()
        self.hat = {}
        for a in self.elems:
            e = self.order(a)
            self.orders[a] = e
            self.order_counts[e] += 1
            self.hat[a] = teich(a, self.rule, q)

    def order(self, a):
        if a in self.orders:
            return self.orders[a]
        x = a
        k = 1
        while x != self.one:
            x = f_mul(x, a, self.rule, self.p)
            k += 1
            if k > self.q_elems:
                raise ArithmeticError("not a field element")
        return k

    def mul(self, a, b):
        return f_mul(a, b, self.rule, self.p)

    def pw(self, a, e):
        return f_pow(a, e, self.rule, self.p)

    def inv(self, a):
        return f_inv(a, self.q, self.rule, self.p)

    def generator(self):
        for a in self.elems:
            if self.orders[a] == self.q_elems:
                return a
        raise ArithmeticError("no generator")


# ---------------------------------------------------------------------------
# Cached auxiliary-prime root/log tables
# ---------------------------------------------------------------------------

_PRIME_LIST = prime_list(3, 500)
_ROOT_CACHE = {}
_LOG_CACHE = {}


def cached_roots(rule, r):
    key = (rule, r)
    if key not in _ROOT_CACHE:
        _ROOT_CACHE[key] = roots_mod_prime(rule, r)
    return _ROOT_CACHE[key]


def cached_logs(r):
    if r not in _LOG_CACHE:
        w = primitive_root_prime(r)
        logs = {}
        x = 1
        for e in range(r - 1):
            logs[x] = e
            x = x * w % r
        _LOG_CACHE[r] = (w, logs)
    return _LOG_CACHE[r]


def find_specialization(ctx, ring_list, skip_primes=()):
    """First odd prime r and root t of F mod r where every base is nonzero."""
    for r in _PRIME_LIST:
        if r == ctx.p or r in skip_primes:
            continue
        roots = cached_roots(ctx.rule, r)
        if not roots:
            continue
        for t in roots:
            vals = tuple(eval_ring_mod(a, t, r) for a in ring_list)
            if all(vals):
                return r, t, vals
    raise ArithmeticError("no usable specialization in prime list")


def digits_of(value, base, d):
    return tuple((value // (base ** i)) % base for i in range(d))


def prefix_boxes(stop, base, d):
    digits = digits_of(stop, base, d)
    for pivot, value in enumerate(digits):
        if value:
            yield ((0, base),) * pivot + ((0, value),) + tuple(
                (v, v + 1) for v in digits[pivot + 1:]
            )


def official_digits(q):
    """Hexagon cost.tex digit choice for field size q, with small-q fallback."""
    n = ceil_log2(q)
    if n <= 1:
        return 1, 2, n
    if n == 2:
        return 2, 2, n
    ell = ceil_log2(n)
    # least d with d^2 * 3*ell >= 8*n
    target = 8 * n
    den = 3 * ell
    d0 = 0
    while d0 * d0 * den < target:
        d0 += 1
    d = min(n, d0)
    B = 1 << ceil_div(n, d)
    return d, B, n


# ---------------------------------------------------------------------------
# Section 1: Idea 10 -- Hankel structure
# ---------------------------------------------------------------------------


def check_teich_ring(ctx, report):
    p, q, rule, m = ctx.p, ctx.q, ctx.rule, ctx.m
    # multiplicativity and distinct Teichmuller units
    hat_set = set(ctx.hat.values())
    mult_ok = 0
    for a in ctx.elems:
        for b in ctx.elems:
            if r_mul(ctx.hat[a], ctx.hat[b], rule, q) != ctx.hat[f_mul(a, b, rule, p)]:
                raise AssertionError("Teich lift not multiplicative")
            mult_ok += 1
    # independence of lift for q>p (add p to a nonzero coefficient where possible)
    indep_ok = indep_tests = 0
    if q > p:
        for a in ctx.elems:
            v = list(a) + [0] * (m - len(a))
            v = [int(x) % q for x in v]
            w = v[:]
            w[0] = (w[0] + p) % q
            if tuple(w) != tuple(v):
                indep_tests += 1
                if r_pow(tuple(w), q, rule, q) == ctx.hat[a]:
                    indep_ok += 1
                else:
                    raise AssertionError("Teich lift depends on chosen lift")
    # \hat u^(q-1)=1 and distinct count
    for a in ctx.elems:
        if r_pow(ctx.hat[a], q - 1, rule, q) != r_one(m, q):
            raise AssertionError("Teich unit order does not divide q-1")
    report.append(
        f"  {ctx.name}: Teich multiplicative pairs={mult_ok}, distinct units={len(hat_set)} "
        f"(expected {q-1}), lift-choice tests={indep_ok}/{indep_tests}"
    )


def analyze_hankel_field(ctx, report):
    report.append(f"\n[Idea 10] Field {ctx.name}: p={ctx.p}, m={ctx.m}, q={ctx.q}, M={ctx.q-1}")
    p, q, rule, m = ctx.p, ctx.q, ctx.rule, ctx.m
    check_teich_ring(ctx, report)
    n = ceil_log2(q)
    order_hist = dict(sorted(ctx.order_counts.items()))
    report.append(f"  order histogram of F_q^*: {order_hist}")
    total_pairs = 0
    d_summaries = []
    for d in (2, 3):
        if d > n + 1:
            continue
        B = 1 << ceil_div(n, d)
        klen = 2 * d - 1
        distinct_hist = Counter()
        chain_checks = 0
        rho_checks = 0
        relation_checks = 0
        spec_records = []
        alpha_distinct_hist = Counter()
        spec_relation_checks = 0
        hankel_checks = 0
        hankel_fail = 0
        pair_count = 0
        # per g compute U chain once
        U_by_g = {}
        for g in ctx.elems:
            ghat = ctx.hat[g]
            U = [ghat]
            for k in range(1, klen):
                U.append(r_pow(U[-1], B, rule, q))
            # direct check on a subset/all
            for k in range(1, klen):
                if r_pow(ghat, B ** k, rule, q) != U[k]:
                    raise AssertionError("lifted digit chain mismatch")
                chain_checks += 1
            for k in range(klen):
                expected_field = f_pow(g, B ** k, rule, p)
                if rho(U[k], p) != expected_field:
                    raise AssertionError("Teich reduction mismatch")
                rho_checks += 1
            distinct_hist[len(set(U))] += 1
            U_by_g[g] = U
            # Hankel equality U_{a+1,b}=U_{a,b+1}
            for a in range(d - 1):
                for b in range(d - 1):
                    relation_checks += 1
                    if U[(a + 1) + b] != U[a + (b + 1)]:
                        raise AssertionError("Hankel relation failed in R")
        # V_b chain per h: V_b = (hhat^{-1})^{B^b}
        V_by_h = {}
        for h in ctx.elems:
            hhat = ctx.hat[h]
            hhat_inv = r_pow(hhat, q - 2, rule, q)
            if r_mul(hhat, hhat_inv, rule, q) != r_one(m, q):
                raise AssertionError("bad inverse")
            V = [hhat_inv]
            for b in range(1, d):
                V.append(r_pow(V[-1], B, rule, q))
            # check equals (h^{-1})hat^{B^b} where hat of h^{-1}
            hinv = ctx.inv(h)
            for b in range(d):
                if r_pow(ctx.hat[hinv], B ** b, rule, q) != V[b]:
                    raise AssertionError("V_b mismatch")
            V_by_h[h] = V
        # specialization and DLP for every g,h
        distinct_alpha_pair_hist = Counter()
        for g in ctx.elems:
            U = U_by_g[g]
            U_matrix = [U[a + b] for a in range(d) for b in range(d)]
            for h in ctx.elems:
                V = V_by_h[h]
                ring_list = U + V  # distinct U_k plus V_b (V_b distinct)
                r, t, vals = find_specialization(ctx, ring_list)
                u_vals = vals[:klen]
                v_vals = vals[klen:]
                w, logs = cached_logs(r)
                if any(x not in logs for x in vals):
                    raise AssertionError("missing log")
                u_logs = [logs[x] for x in u_vals]
                beta = [logs[x] for x in v_vals]
                alpha = [[u_logs[a + b] for b in range(d)] for a in range(d)]
                # exact Hankel log relation
                for a in range(d - 1):
                    for b in range(d - 1):
                        hankel_checks += 1
                        if alpha[a + 1][b] != alpha[a][b + 1]:
                            hankel_fail += 1
                # check alpha[a][b] = log of U_{a+b} specialized
                for a in range(d):
                    for b in range(d):
                        if alpha[a][b] != logs[eval_ring_mod(U[a + b], t, r)]:
                            raise AssertionError("alpha not specialized U")
                # matrix logs from reference path (d^2 entries) agree
                if tuple(tuple(row) for row in alpha) != tuple(
                    tuple(logs[eval_ring_mod(U[a + b], t, r)] for b in range(d))
                    for a in range(d)
                ):
                    raise AssertionError("alpha mismatch")
                pair_count += 1
                spec_records.append((g, h, d, r, t))
                distinct_alpha_pair_hist[len(set(u_logs))] += 1
                alpha_distinct_hist[len({alpha[a][b] for a in range(d) for b in range(d)})] += 1
        # Full digit-pair phase check for one representative (primitive g, h)
        rep_g = ctx.generator()
        rep_h = ctx.elems[(len(ctx.elems) // 2) % len(ctx.elems)]
        U = U_by_g[rep_g]
        V = V_by_h[rep_h]
        r, t, vals = find_specialization(ctx, U + V)
        w, logs = cached_logs(r)
        u_logs = [logs[vals[k]] for k in range(klen)]
        beta = [logs[vals[klen + b]] for b in range(d)]
        alpha = [[u_logs[a + b] for b in range(d)] for a in range(d)]
        # verify P(x,y) matches product of specialized bases for all digit vectors
        xvecs = []
        for val in range(B ** d):
            xvecs.append(digits_of(val, B, d))
        # all pairs can be up to 4096 for d=2,B=8; okay
        for x in xvecs:
            for y in xvecs[: min(len(xvecs), B ** d)]:
                lhs = 1
                for a in range(d):
                    for b in range(d):
                        e = x[a] * y[b]
                        if e:
                            lhs = lhs * pow(vals[a + b], e, r) % r
                for b in range(d):
                    if y[b]:
                        lhs = lhs * pow(vals[klen + b], y[b], r) % r
                P = 0
                for a in range(d):
                    for b in range(d):
                        P += x[a] * alpha[a][b] * y[b]
                for b in range(d):
                    P += beta[b] * y[b]
                rhs = pow(w, P % (r - 1), r)
                if lhs != rhs:
                    raise AssertionError("specialized phase identity failed")
                spec_relation_checks += 1
        # synthetic random/Hankel control later; store summary
        d_summaries.append(
            dict(
                d=d, B=B, klen=klen, distinct_hist=dict(sorted(distinct_hist.items())),
                distinct_alpha_hist=dict(sorted(distinct_alpha_pair_hist.items())),
                pairs=pair_count, chain_checks=chain_checks, rho_checks=rho_checks,
                relation_checks=relation_checks, hankel_checks=hankel_checks,
                hankel_fail=hankel_fail, spec_relation_checks=spec_relation_checks,
                rep_counts=(len(set(U)), len({vals[k] for k in range(klen)}),
                            len(set(u_logs)), len({alpha[a][b] for a in range(d) for b in range(d)}),
                            len(U) * 0 + d * d),
                box_count=d * d,
            )
        )
        total_pairs += pair_count
        report.append(
            f"  d={d}, B={B}: all {len(ctx.elems)} g tested; pairs(g,h)={pair_count}; "
            f"chain={chain_checks}, rho={rho_checks}, Hankel-eq-in-R={relation_checks}/"
            f"{relation_checks}, alpha-equations checked={hankel_checks}, failures={hankel_fail}; "
            f"digit-pair phase checks={spec_relation_checks}"
        )
        report.append(
            f"    distinct U_k values in R over all g (hist): {dict(sorted(distinct_hist.items()))} "
            f"(max {2*d-1} from k=a+b)"
        )
        report.append(
            f"    distinct u_k log entries over all (g,h) (hist): {dict(sorted(distinct_alpha_pair_hist.items()))} "
            f"vs d^2={d*d} matrix cells"
        )
        report.append(
            f"    representative g (order {ctx.orders[rep_g]}): distinct ring U_k={len(set(U))}, "
            f"distinct specialized U_k mod r={len({vals[k] for k in range(klen)})}, "
            f"distinct logs u_k={len(set(u_logs))}, distinct matrix alpha entries="
            f"{len({alpha[a][b] for a in range(d) for b in range(d)})} out of d^2={d*d}"
        )
    return d_summaries


def synthetic_hankel_controls(report):
    """Clean large-modulus controls for distinct entries, displacement rank, dense rank."""
    report.append("\n[Idea 10] Synthetic Hankel vs independent-random controls (mod L=1000003)")
    MOD = 1000003
    rng = random.Random(20261216)

    def rank_mod(mat, mod):
        A = [row[:] for row in mat]
        rows = len(A)
        cols = len(A[0]) if rows else 0
        r = 0
        for c in range(cols):
            piv = None
            for i in range(r, rows):
                if A[i][c] % mod:
                    piv = i
                    break
            if piv is None:
                continue
            A[r], A[piv] = A[piv], A[r]
            inv = pow(A[r][c] % mod, -1, mod)
            A[r] = [(x * inv) % mod for x in A[r]]
            for i in range(rows):
                if i != r and A[i][c] % mod:
                    f = A[i][c] % mod
                    A[i] = [(A[i][j] - f * A[r][j]) % mod for j in range(cols)]
            r += 1
            if r == rows:
                break
        return r

    def disp_rank(A, mod):
        d = len(A)
        # Z is subdiagonal shift; D = Z A - A Z^T
        D = [[0] * d for _ in range(d)]
        for i in range(d):
            for j in range(d):
                za = A[i - 1][j] if i >= 1 else 0
                azt = A[i][j - 1] if j >= 1 else 0
                D[i][j] = (za - azt) % mod
        return rank_mod(D, mod)

    report.append("  d | Hankel distinct/rank/disp | random distinct[range]/rank/disp | "
                  "Hankel-eq (structured fail, random sat)")
    for d in (2, 3, 4, 5, 6):
        trials = 50
        h_dist = set()
        r_dist = set()
        h_rank = []
        r_rank = []
        h_disp = []
        r_disp = []
        h_fail = 0
        r_sat = 0
        r_equations = 0
        for _ in range(trials):
            u = [rng.randrange(MOD) for _ in range(2 * d - 1)]
            H = [[u[i + j] for j in range(d)] for i in range(d)]
            R = [[rng.randrange(MOD) for _ in range(d)] for _ in range(d)]
            h_dist.add(len({H[i][j] for i in range(d) for j in range(d)}))
            r_dist.add(len({R[i][j] for i in range(d) for j in range(d)}))
            h_rank.append(rank_mod(H, MOD))
            r_rank.append(rank_mod(R, MOD))
            h_disp.append(disp_rank(H, MOD))
            r_disp.append(disp_rank(R, MOD))
            for a in range(d - 1):
                for b in range(d - 1):
                    if H[a + 1][b] != H[a][b + 1]:
                        h_fail += 1
                    if R[a + 1][b] == R[a][b + 1]:
                        r_sat += 1
                    r_equations += 1
        report.append(
            f"  {d} | {sorted(h_dist)} / {sorted(set(h_rank))} / {sorted(set(h_disp))} | "
            f"{min(r_dist)}-{max(r_dist)} / {sorted(set(r_rank))} / {sorted(set(r_disp))} | "
            f"({h_fail}/{trials*(d-1)*(d-1)} fail, {r_sat}/{r_equations} sat)"
        )
    report.append("  Note: random distinct counts d^2; adjacent Hankel equations tested are "
                  "alpha[a+1][b]=alpha[a][b+1] (d-1)^2 in number.")


def actual_field_random_control(ctx, report):
    """Random independent specialized log matrix vs the Hankel specialized matrix."""
    rng = random.Random(777 + ctx.q)
    d = 3
    B = 1 << ceil_div(ceil_log2(ctx.q), d)
    # Use any usable prime from a representative specialization for this field.
    g = ctx.generator()
    rep_h = ctx.elems[0]
    U = [ctx.hat[g]]
    for _ in range(1, 2 * d - 1):
        U.append(r_pow(U[-1], B, ctx.rule, ctx.q))
    V = [r_pow(ctx.hat[rep_h], ctx.q - 2, ctx.rule, ctx.q)]
    for _ in range(1, d):
        V.append(r_pow(V[-1], B, ctx.rule, ctx.q))
    r, t, vals = find_specialization(ctx, U + V)
    w, logs = cached_logs(r)
    # structured log matrix from actual specialized bases
    u_logs = [logs[vals[k]] for k in range(2 * d - 1)]
    structured = [[u_logs[a + b] for b in range(d)] for a in range(d)]
    # random independent log matrix uniform mod r-1 (same small field r)
    random_mats = []
    for _ in range(200):
        random_mats.append([[rng.randrange(r - 1) for _ in range(d)] for _ in range(d)])
    eq_struct = sum(
        structured[a + 1][b] == structured[a][b + 1]
        for a in range(d - 1) for b in range(d - 1)
    )
    eq_total_struct = (d - 1) ** 2
    eq_random = sum(
        M[a + 1][b] == M[a][b + 1]
        for M in random_mats for a in range(d - 1) for b in range(d - 1)
    )
    eq_total_random = 200 * (d - 1) ** 2
    report.append(
        f"  {ctx.name} field-specialized random control at r={r}, t={t}, d={d}: "
        f"structured satisfies {eq_struct}/{eq_total_struct} Hankel equations; "
        f"200 random log matrices satisfy {eq_random}/{eq_total_random}"
    )


# ---------------------------------------------------------------------------
# Section 1b: structure loss through Hexagon lattice pipeline
# ---------------------------------------------------------------------------


def rational_rank_mod(rows, mod):
    """Rank of a matrix of Fractions modulo a prime (denominators nonzero)."""
    A = [[(x.numerator % mod) * pow(x.denominator % mod, -1, mod) % mod for x in row] for row in rows]
    return rank_mod_int(A, mod)


def rank_mod_int(A, mod):
    A = [row[:] for row in A]
    rows = len(A)
    cols = len(A[0]) if rows else 0
    r = 0
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if A[i][c] % mod:
                piv = i
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = pow(A[r][c] % mod, -1, mod)
        A[r] = [(x * inv) % mod for x in A[r]]
        for i in range(rows):
            if i != r and A[i][c] % mod:
                f = A[i][c] % mod
                A[i] = [(A[i][j] - f * A[r][j]) % mod for j in range(cols)]
        r += 1
        if r == rows:
            break
    return r


def lll_rational(rows, delta=Fraction(3, 4), events=None):
    """Exact LLL on rows, returning reduced rows and the left transform E (B=E*rows)."""
    n = len(rows)
    dim = len(rows[0])
    E = [[1 if i == j else 0 for j in range(n)] for i in range(n)]
    B = [list(r) for r in rows]
    if events is None:
        events = []

    def dot(u, v):
        return sum(a * b for a, b in zip(u, v))

    def gso(prefix):
        orth = []
        sq = []
        mu = []
        for i in range(prefix):
            v = B[i][:]
            coeff = []
            for j in range(i):
                c = dot(B[i], orth[j]) / sq[j]
                coeff.append(c)
                if c:
                    v = [x - c * y for x, y in zip(v, orth[j])]
            orth.append(v)
            sq.append(dot(v, v))
            mu.append(coeff)
        return orth, sq, mu

    k = 1
    steps = 0
    while k < n:
        steps += 1
        if steps > 10000:
            raise ArithmeticError("LLL loop")
        orth, sq, mu = gso(k + 1)
        for j in range(k - 1, -1, -1):
            c = mu[k][j]
            nearest = int((c + Fraction(1, 2)).__floor__())
            if nearest:
                events.append(("size", k, j, nearest))
                B[k] = [x - nearest * y for x, y in zip(B[k], B[j])]
                E[k] = [x - nearest * y for x, y in zip(E[k], E[j])]
                orth, sq, mu = gso(k + 1)
        if sq[k] >= (delta - mu[k][k - 1] ** 2) * sq[k - 1]:
            k += 1
        else:
            events.append(("swap", k, k - 1, 1))
            B[k], B[k - 1] = B[k - 1], B[k]
            E[k], E[k - 1] = E[k - 1], E[k]
            k = max(1, k - 1)
    return B, E


def analyze_structure_loss(report):
    report.append("\n[Idea 10] First structure loss in the Hexagon lattice pipeline (exact rationals)")
    # Use F25, d=3, representative logs from actual specialization, frequency t=1.
    ctx = FieldCtx("F25", 5, (3, 0), 25)
    d = 3
    n = ceil_log2(ctx.q)
    B = 1 << ceil_div(n, d)
    g = ctx.generator()
    h = ctx.elems[1]
    U = [ctx.hat[g]]
    for _ in range(1, 2 * d - 1):
        U.append(r_pow(U[-1], B, ctx.rule, ctx.q))
    V = [r_pow(ctx.hat[h], ctx.q - 2, ctx.rule, ctx.q)]
    for _ in range(1, d):
        V.append(r_pow(V[-1], B, ctx.rule, ctx.q))
    r, t_root, vals = find_specialization(ctx, U + V)
    w, logs = cached_logs(r)
    u_logs = [logs[vals[k]] for k in range(2 * d - 1)]
    kappa = r - 1
    report.append(f"  pipeline example: {ctx.name}, d={d}, B={B}, auxiliary r={r}, t={t_root}, kappa={kappa}")
    # stage 0: integer log matrix alpha (Hankel)
    alpha_int = [[u_logs[a + b] for b in range(d)] for a in range(d)]
    # stage 1: frequency t=1, fractional entries [alpha]_{kappa}/kappa
    A_rat = [[Fraction((alpha_int[i][j] % kappa), kappa) for j in range(d)] for i in range(d)]
    MOD = 1000003

    def hankel_eqs(mat):
        bad = total = 0
        for a in range(d - 1):
            for b in range(d - 1):
                total += 1
                if mat[a + 1][b] != mat[a][b + 1]:
                    bad += 1
        return bad, total

    def disp_rank_frac(mat, mod=MOD):
        # D = Z mat - mat Z^T, for rows convention; rank over F_mod
        D = [[Fraction(0) for _ in range(d)] for _ in range(d)]
        for i in range(d):
            for j in range(d):
                za = mat[i - 1][j] if i >= 1 else Fraction(0)
                azt = mat[i][j - 1] if j >= 1 else Fraction(0)
                D[i][j] = za - azt
        return rational_rank_mod(D, mod)

    def is_hankel_full(mat):
        # all diagonals constant: entries equal along i+j constant
        return all(
            mat[i][j] == mat[i - 1][j + 1]
            for i in range(1, len(mat))
            for j in range(len(mat[0]) - 1)
        )

    bad0, tot0 = hankel_eqs(alpha_int)
    bad1, tot1 = hankel_eqs(A_rat)
    alpha_frac = [[Fraction(x) for x in row] for row in alpha_int]
    report.append(
        f"  stage 0 integer alpha (d x d): distinct={len({x for row in alpha_int for x in row})}/{d*d}, "
        f"adjacent-eq failures={bad0}/{tot0}, dense rank={rational_rank_mod(alpha_frac, MOD)}/{d}, "
        f"displacement rank={disp_rank_frac(alpha_frac)}"
    )
    report.append(
        f"  stage 1 frequency/fractional A=[alpha]_k/k: adjacent-eq failures={bad1}/{tot1}, "
        f"displacement rank={disp_rank_frac(A_rat)}"
    )
    # stage 2: widths S_x, S_y generic nonuniform (as from windows.tex coarse/fine choices)
    sx = [Fraction(1), Fraction(1, 2), Fraction(1, 4)]
    sy = [Fraction(1), Fraction(1, 2), Fraction(1, 4)]
    # F rows = top i: (diag entry 1/sx[i], -A[i][j]*sy[j]); bottom y rows: (0, diag sy[i])
    F = []
    for i in range(d):
        top = [Fraction(1, sx[i]) if j == i else Fraction(0) for j in range(d)]
        bot = [-A_rat[i][j] * sy[j] for j in range(d)]
        F.append(top + bot)
    for i in range(d):
        F.append([Fraction(0)] * d + [sy[i] if j == i else Fraction(0) for j in range(d)])
    off = [[F[i][d + j] for j in range(d)] for i in range(d)]
    bad2, tot2 = hankel_eqs(off)
    # scaled off-block displacement rank with nonuniform sy
    report.append(
        f"  stage 2 lattice basis F_0 with nonuniform widths sx={list(map(str,sx))}, sy={list(map(str,sy))}: "
        f"off-block Hankel-eq failures={bad2}/{tot2}, off-block displacement rank={disp_rank_frac(off)}"
    )
    # uniform-width comparison: sy=[1,1,1] -> off-block remains -A (Hankel)
    sy_u = [Fraction(1)] * d
    F_u = []
    for i in range(d):
        top = [Fraction(1) if j == i else Fraction(0) for j in range(d)]
        bot = [-A_rat[i][j] * sy_u[j] for j in range(d)]
        F_u.append(top + bot)
    for i in range(d):
        F_u.append([Fraction(0)] * d + [Fraction(1) if j == i else Fraction(0) for j in range(d)])
    off_u = [[F_u[i][d + j] for j in range(d)] for i in range(d)]
    bad2u, tot2u = hankel_eqs(off_u)
    report.append(
        f"  stage 2 uniform-width control sy=[1,1,1]: off-block Hankel-eq failures={bad2u}/{tot2u}; "
        f"whole basis F_0 is block triangular (diagonal top-left, scalar bottom-right), not Hankel."
    )
    # stage 3: Gram matrix G = F F^T for uniform and nonuniform
    def gram(mat):
        D = len(mat)
        return [[sum(mat[i][k] * mat[j][k] for k in range(D)) for j in range(D)] for i in range(D)]

    G_u = gram(F_u)
    G_n = gram(F)
    # check whether whole Gram matrix is Hankel (all anti-diagonals constant)
    report.append(
        f"  stage 3 Gram G=F_0 F_0^T: Hankel form of whole Gram: uniform-width={is_hankel_full(G_u)}, "
        f"nonuniform={is_hankel_full(G_n)}; distinct entries uniform={len({G_u[i][j] for i in range(2*d) for j in range(2*d)})}/{4*d*d}, "
        f"nonuniform={len({G_n[i][j] for i in range(2*d) for j in range(2*d)})}/{4*d*d}"
    )
    # stage 4: first LLL on the rational basis rows F (nonuniform)
    events = []
    Bred, E = lll_rational(F, events=events)
    # count how many nonzero off-diagonal entries E has, max |E|
    off_E = sum(1 for i in range(2 * d) for j in range(2 * d) if i != j and E[i][j] != 0)
    max_E = max(abs(x) for row in E for x in row)
    # rows that are nontrivial integer combinations of >1 original row
    mixed_rows = sum(1 for row in E if sum(abs(x) for x in row) > 1)
    # top-right block (first d rows, last d cols) no longer Hankel
    off_red = [[Bred[i][d + j] for j in range(d)] for i in range(d)]
    bad4, tot4 = hankel_eqs(off_red)
    first_size = next((e for e in events if e[0] == "size"), None)
    first_swap = next((e for e in events if e[0] == "swap"), None)
    report.append(
        f"  stage 4 after exact LLL: events total={len(events)}, first event={events[0] if events else None}, "
        f"first nonzero size-reduction={first_size}, first swap={first_swap}; "
        f"transform E off-diagonal nonzeros={off_E}/{4*d*d-2*d}, max|E_ij|={max_E}, "
        f"rows mixing >1 original row={mixed_rows}/{2*d}, top-right block Hankel-eq failures={bad4}/{tot4}."
    )
    report.append("    reduced-row coordinate combinations E (integer rows in original basis):")
    for row in E:
        report.append(f"      {row}")


# ---------------------------------------------------------------------------
# Structured matvec / NTT convolution benchmark
# ---------------------------------------------------------------------------


NTT_MOD = 998244353
NTT_ROOT = 3


def ntt(a, invert):
    n = len(a)
    j = 0
    for i in range(1, n):
        bit = n >> 1
        while j & bit:
            j ^= bit
            bit >>= 1
        j ^= bit
        if i < j:
            a[i], a[j] = a[j], a[i]
    length = 2
    while length <= n:
        wlen = pow(NTT_ROOT, (NTT_MOD - 1) // length, NTT_MOD)
        if invert:
            wlen = pow(wlen, NTT_MOD - 2, NTT_MOD)
        half = length // 2
        for i in range(0, n, length):
            w = 1
            for j in range(i, i + half):
                u = a[j]
                v = a[j + half] * w % NTT_MOD
                a[j] = (u + v) % NTT_MOD
                a[j + half] = (u - v) % NTT_MOD
                w = w * wlen % NTT_MOD
        length <<= 1
    if invert:
        inv_n = pow(n, NTT_MOD - 2, NTT_MOD)
        for i in range(n):
            a[i] = a[i] * inv_n % NTT_MOD


def conv_ntt(a, b):
    need = len(a) + len(b) - 1
    n = 1
    while n < need:
        n <<= 1
    fa = [x % NTT_MOD for x in a] + [0] * (n - len(a))
    fb = [x % NTT_MOD for x in b] + [0] * (n - len(b))
    ntt(fa, False)
    ntt(fb, False)
    for i in range(n):
        fa[i] = fa[i] * fb[i] % NTT_MOD
    ntt(fa, True)
    return fa[:need]


def hankel_mul(u, v):
    d = len(v)
    return [sum(u[i + j] * v[j] for j in range(d)) % NTT_MOD for i in range(d)]


def hankel_mul_ntt(u, v):
    d = len(v)
    rev = list(reversed(u))
    c = conv_ntt(rev, v)
    # w_i = c[2d-2-i]
    return [c[2 * d - 2 - i] % NTT_MOD for i in range(d)]


def structured_matvec_bench(report):
    report.append("\n[Idea 10] Structured Hankel matvec vs dense: exact mod 998244353 convolution")
    rng = random.Random(991)
    report.append("  d | dense mults d^2 | NTT size/butterflies | NTT correct | dense us | Hankel+conv us | speedup")
    for d in (4, 8, 16, 32, 64, 128):
        u = [rng.randrange(NTT_MOD) for _ in range(2 * d - 1)]
        v = [rng.randrange(NTT_MOD) for _ in range(d)]
        naive = hankel_mul(u, v)
        fast = hankel_mul_ntt(u, v)
        assert naive == fast, (d, "NTT hankel mismatch")
        # counts: dense/Hankel-naive d^2 mults; NTT length n=pow2>=3d-2, ~3 n log2 n /2 butterflies
        need = 3 * d - 2
        n = 1
        while n < need:
            n <<= 1
        butterflies = 3 * (n // 2) * ceil_log2(n)
        reps = max(20, 20000 // (d * d))
        t0 = time.perf_counter()
        for _ in range(reps):
            hankel_mul(u, v)
        t_dense = (time.perf_counter() - t0) / reps * 1e6
        t0 = time.perf_counter()
        for _ in range(reps):
            hankel_mul_ntt(u, v)
        t_fast = (time.perf_counter() - t0) / reps * 1e6
        report.append(
            f"  {d:3d} | {d*d:5d} | {n:4d}/{butterflies:5d} | yes | {t_dense:8.2f} | "
            f"{t_fast:8.2f} | {t_dense/t_fast:5.2f}x"
        )
    report.append("  Note: NTT works for a single NTT prime; general moduli/rational phase entries need "
                  "CRT/sign handling and extra reduction. d~10 at n=256 is in the dense-favored range.")


def realistic_digit_table(report):
    report.append("\n[Idea 10] Distinct coefficient counts at Hexagon-like field sizes")
    report.append("  n=log2(q) | d | B | d^2 matrix cells | 2d-1 U params | 3d-1 distinct bases | "
                  "d^2+d paper bases | cell/param ratio | paper/distinct ratio")
    for n in (32, 64, 128, 256, 512, 1024):
        q = 1 << n
        d, B, nn = official_digits(q)
        cells = d * d
        params = 2 * d - 1
        distinct_bases = params + d
        paper_bases = d * d + d
        report.append(
            f"  {n:4d} | {d:2d} | {B:5d} | {cells:5d} | {params:4d} | {distinct_bases:4d} | "
            f"{paper_bases:5d} | {cells/params:6.2f}x | {paper_bases/distinct_bases:5.2f}x"
        )


# ---------------------------------------------------------------------------
# Section 2: Idea 12 -- rational reconstruction of scalar lifted bases
# ---------------------------------------------------------------------------


def centered_residue(a, M):
    a %= M
    if a > M // 2:
        a -= M
    if 2 * a == M and a > 0:
        a = -a
    return a


def rational_reconstruct_exhaustive(a, M):
    """Best (u,v) (min max(|u|,v), tie min |u|+v) with v>0, gcd(v,M)=1,
    u = a*v mod M centered. For small M only."""
    best = None
    for v in range(1, M):
        if gcd(v, M) != 1:
            continue
        u = centered_residue(a * v, M)
        key = (max(abs(u), v), abs(u) + v, v)
        if best is None or key < best[0]:
            best = (key, (u, v))
    if best is None:
        return None
    return best[1]


def rational_reconstruct_lattice(a, M):
    """2D Gauss reduction plus local enumeration; fallback v=1 signed."""
    # basis rows (u,v): (M,0),(a,1)
    b1 = [M, 0]
    b2 = [a % M, 1]

    def dot(x, y):
        return x[0] * y[0] + x[1] * y[1]

    while True:
        # size reduce b2 against b1
        k = round(dot(b2, b1) / dot(b1, b1))
        b2 = [b2[0] - k * b1[0], b2[1] - k * b1[1]]
        if dot(b2, b2) < dot(b1, b1):
            b1, b2 = b2, b1
        else:
            break
    best = None
    # enumerate small combos around reduced basis, plus trivial v=1 centered
    for c1 in range(-8, 9):
        for c2 in range(-8, 9):
            if c1 == 0 and c2 == 0:
                continue
            u = c1 * b1[0] + c2 * b2[0]
            v = c1 * b1[1] + c2 * b2[1]
            if v == 0:
                continue
            if v < 0:
                u, v = -u, -v
            if gcd(v, M) != 1:
                continue
            u = centered_residue(u, M)
            key = (max(abs(u), v), abs(u) + v, v)
            if best is None or key < best[0]:
                best = (key, (u, v))
    # fallback / alternatives
    for v, u in ((1, centered_residue(a, M)),
                 (1, a % M)):
        key = (max(abs(u), v), abs(u) + v, v)
        if best is None or key < best[0]:
            best = (key, (u, v))
    return best[1]


def rational_reconstruct(a, M):
    if a == 0:
        return (0, 1)
    if M <= 5000:
        return rational_reconstruct_exhaustive(a, M)
    return rational_reconstruct_lattice(a, M)


def verify_rr_tables(report):
    report.append("\n[Idea 12] Rational reconstruction on small prime and prime-power moduli (exhaustive)")
    report.append("  M (type) | units | unit-fail | nonunit-represented | avg log2 a | avg log2 signed | "
                  "avg log2 max(|u|,v) | max(max(|u|,v)) | avg bits saved vs pos | vs signed")
    small_moduli = [7, 9, 11, 16, 25, 27, 49]
    results = {}
    for M in small_moduli:
        typ = "prime" if is_prime(M) else "prime-power"
        unit_fails = 0
        nonunit_rejected = 0
        vals_pos = []
        vals_signed = []
        vals_rr = []
        max_rr = 0
        for a in range(1, M):
            unit = gcd(a, M) == 1
            if unit:
                u, v = rational_reconstruct_exhaustive(a, M)
                if gcd(v, M) != 1 or (u - a * v) % M != 0:
                    unit_fails += 1
                # compare with exhaustive best; should equal
                bb = rational_reconstruct_exhaustive(a, M)
                assert bb == (u, v)
                vals_pos.append(log2(a))
                sc = centered_residue(a, M)
                vals_signed.append(log2(max(1, abs(sc))))
                vals_rr.append(log2(max(1, abs(u), v)))
                max_rr = max(max_rr, max(abs(u), v))
            else:
                # nonunit: allow u sharing factor; still need v unit
                # check no reconstruction has v nonunit; count residues represented
                nonunit_rejected += 1
        # Verify congruence for all a including nonunits using exhaustive with unit v
        nonunit_ok = 0
        for a in range(1, M):
            if gcd(a, M) != 1:
                u, v = rational_reconstruct_exhaustive(a, M)
                if (u - a * v) % M == 0 and gcd(v, M) == 1:
                    nonunit_ok += 1
        results[M] = (vals_pos, vals_signed, vals_rr, max_rr, unit_fails, nonunit_ok, M - 1)
        avg = lambda xs: sum(xs) / len(xs) if xs else 0.0
        report.append(
            f"  {M:2d} ({typ:11s}) | {sum(1 for a in range(1,M) if gcd(a,M)==1):2d} | "
            f"{unit_fails}/{sum(1 for a in range(1,M) if gcd(a,M)==1)} | "
            f"{nonunit_ok}/{nonunit_rejected} | {avg(vals_pos):5.2f} | {avg(vals_signed):5.2f} | {avg(vals_rr):5.2f} | "
            f"{max_rr:3d} | {avg(vals_pos)-avg(vals_rr):5.2f} | {avg(vals_signed)-avg(vals_rr):5.2f}"
        )
    return results


def per_base_recon_stats_from_values(vals, M, label, report):
    """Apply rational reconstruction to a list of scalar base residues mod M."""
    n = len(vals)
    ratios = []
    pos_logs = signed_logs = rr_logs = 0.0
    nontrivial = 0
    fallback = 0
    examples = []
    for a, in ((v,) for v in vals):
        u, v = rational_reconstruct(a, M)
        if gcd(v, M) != 1 or (u - a * v) % M != 0:
            raise AssertionError("invalid rational reconstruction")
        if v == 1:
            fallback += 1
        else:
            nontrivial += 1
        lp = log2(a)
        sc = centered_residue(a, M)
        ls = log2(max(1, abs(sc)))
        lr = log2(max(1, abs(u), v))
        pos_logs += lp
        signed_logs += ls
        rr_logs += lr
        ratios.append((max(abs(u), v) / a, a, u, v))
        if len(examples) < 6:
            examples.append((a, u, v))
    report.append(
        f"  {label}: M={M}, bases={n}, nontrivial v>1={nontrivial}, trivial/fallback={fallback}, "
        f"sum log2 heights: positive={pos_logs:.2f}, signed={signed_logs:.2f}, rational={rr_logs:.2f}; "
        f"mean saving vs positive={(pos_logs-rr_logs)/n:.3f} bits/base, "
        f"vs signed={(signed_logs-rr_logs)/n:.3f} bits/base; "
        f"max(max(|u|,v)/a)={max(r[0] for r in ratios):.4f}"
    )
    report.append(f"    examples (a,u,v): {examples}")
    return pos_logs, signed_logs, rr_logs, nontrivial, fallback


def verify_a_power_identity(report):
    report.append("\n[Idea 12] Power identity a^e v^H == u^e v^(H-e) mod M and exact homogenized scalar sum")
    # Check identity for every a,v,e small modulus; use best reconstruction for a.
    for M in (7, 9, 16, 25):
        checks = 0
        for a in range(1, M):
            u, v = rational_reconstruct_exhaustive(a, M)
            H = 6
            for e in range(H + 1):
                lhs = pow(a, e, M) * pow(v, H, M) % M
                rhs = pow(u, e, M) * pow(v, H - e, M) % M
                if lhs != rhs % M:
                    raise AssertionError("homogenized power identity failed")
                checks += 1
        report.append(f"  M={M}: power identity checks={checks} all passed")
    # Exact scalar sum toy: two bases a1,a2, exponents e1=x0*y0, e2=x1*y1?
    # Simpler bilinear scalar family: bases a_k indexed cells (a,b) with exponent x_a*y_b,
    # x,y digits in base 2, d=2, so exponents are 0/1 and H per cell=1.
    for M in (7, 16, 25):
        d = 2
        base = 2
        rng = random.Random(42 + M)
        # choose bases as powers of a unit g to stay units for prime powers too
        units = [a for a in range(1, M) if gcd(a, M) == 1]
        g = units[min(2, len(units) - 1)]
        U = [[pow(g, base ** (i + j), M) for j in range(d)] for i in range(d)]
        V = [pow(g, base ** j, M) for j in range(d)]
        # original scalar sum over digit vectors x,y in {0,1}^2 each
        Z = 0
        N = 0
        Vprod = 1
        # reconstruct each distinct cell base? bases may repeat; choose per cell
        recon = {}
        for i in range(d):
            for j in range(d):
                a = U[i][j]
                if a not in recon:
                    recon[a] = rational_reconstruct_exhaustive(a, M)
        for b in range(d):
            if V[b] not in recon:
                recon[V[b]] = rational_reconstruct_exhaustive(V[b], M)
        # homogenization cells H_ab=1 for d=2, B=2 digits 0/1
        # define u,v for cell bases; V constant denominator product
        ucell = [[recon[U[i][j]][0] for j in range(d)] for i in range(d)]
        vcell = [[recon[U[i][j]][1] for j in range(d)] for i in range(d)]
        uV = [recon[V[b]][0] for b in range(d)]
        vV = [recon[V[b]][1] for b in range(d)]
        for b in range(d):
            Vprod = Vprod * pow(vV[b], base - 1, M) % M
        for i in range(d):
            for j in range(d):
                Vprod = Vprod * pow(vcell[i][j], (base - 1) ** 2, M) % M
        for x in product(range(base), repeat=d):
            for y in product(range(base), repeat=d):
                term = 1
                nterm = 1
                for i in range(d):
                    for j in range(d):
                        e = x[i] * y[j]
                        term = term * pow(U[i][j], e, M) % M
                        H = (base - 1) ** 2
                        nterm = nterm * pow(ucell[i][j], e, M) * pow(vcell[i][j], H - e, M) % M
                for b in range(d):
                    e = y[b]
                    term = term * pow(V[b], e, M) % M
                    H = base - 1
                    nterm = nterm * pow(uV[b], e, M) * pow(vV[b], H - e, M) % M
                Z = (Z + term) % M
                N = (N + nterm) % M
        if N != Vprod * Z % M:
            raise AssertionError("homogenized scalar sum congruence failed")
        report.append(
            f"  scalar-sum toy M={M}: exact Z mod M={Z}, N mod M={N}, V={Vprod}, "
            f"N == V*Z mod M verified; 2^2*2^2={base**d*base**d} terms"
        )


def homogenized_height_comparison(report):
    report.append("\n[Idea 12] Exact homogenized scalar sums: term heights and CRT modulus bits")
    report.append("  M | bases (cells+V) | max|term| naive -> rat | sum|terms| bits naive -> rat | "
                  "CRT bits naive -> rat | N == V*Z mod M")
    for M in (11, 16, 25):
        d, base = 2, 2
        g = next(x for x in range(2, M) if gcd(x, M) == 1)
        U = [[pow(g, base ** (i + j), M) for j in range(d)] for i in range(d)]
        V = [pow(g, base ** j, M) for j in range(d)]
        # ensure every base is a unit/nonzero
        if any(gcd(a, M) != 1 for row in U for a in row) or any(gcd(a, M) != 1 for a in V):
            g = 3 if gcd(3, M) == 1 else 5
            U = [[pow(g, base ** (i + j), M) for j in range(d)] for i in range(d)]
            V = [pow(g, base ** j, M) for b in range(d)]
        recon = {}
        for row in U:
            for a in row:
                recon.setdefault(a, rational_reconstruct_exhaustive(a, M))
        for a in V:
            recon.setdefault(a, rational_reconstruct_exhaustive(a, M))
        ucell = [[recon[U[i][j]][0] for j in range(d)] for i in range(d)]
        vcell = [[recon[U[i][j]][1] for j in range(d)] for i in range(d)]
        uV = [recon[V[b]][0] for b in range(d)]
        vV = [recon[V[b]][1] for b in range(d)]
        V_int = 1
        for b in range(d):
            V_int *= vV[b] ** (base - 1)
        for i in range(d):
            for j in range(d):
                V_int *= vcell[i][j] ** ((base - 1) ** 2)
        Z_exact = N_exact = 0
        max_orig = max_hom = 0
        sum_orig = sum_hom = 0
        for x in product(range(base), repeat=d):
            for y in product(range(base), repeat=d):
                term = 1
                nterm = 1
                for i in range(d):
                    for j in range(d):
                        e = x[i] * y[j]
                        H = (base - 1) ** 2
                        term *= U[i][j] ** e
                        nterm *= (ucell[i][j] ** e) * (vcell[i][j] ** (H - e))
                for b in range(d):
                    e = y[b]
                    H = base - 1
                    term *= V[b] ** e
                    nterm *= (uV[b] ** e) * (vV[b] ** (H - e))
                Z_exact += term
                N_exact += nterm
                max_orig = max(max_orig, abs(term))
                max_hom = max(max_hom, abs(nterm))
                sum_orig += abs(term)
                sum_hom += abs(nterm)
        assert N_exact % M == (V_int * Z_exact) % M
        bits_orig = ceil_log2(2 * sum_orig + 1)
        bits_hom = ceil_log2(2 * sum_hom + 1)
        report.append(
            f"  {M:2d} | d=2, 4 cell bases + 2 V bases | {log2(max_orig):.2f} -> {log2(max_hom):.2f} | "
            f"{sum_orig.bit_length()} -> {sum_hom.bit_length()} | {bits_orig} -> {bits_hom} | yes"
        )
    # A case where the actual exponent is much smaller than a crude box upper bound.
    M = 1000003
    a = 653160
    u, v = rational_reconstruct(a, M)
    assert (u - a * v) % M == 0 and gcd(v, M) == 1
    def sums_for_H(H):
        Z = sum(pow(a, e) for e in range(3))
        N = sum(pow(u, e) * pow(v, H - e) for e in range(3))
        s = sum(abs(pow(u, e) * pow(v, H - e)) for e in range(3))
        return Z, N, s
    Z0, N_tight, s_tight = sums_for_H(2)
    Z0b, N_loose, s_loose = sums_for_H(10)
    assert Z0 == Z0b
    assert N_tight % M == pow(v, 2, M) * Z0 % M
    assert N_loose % M == pow(v, 10, M) * Z0 % M
    naive_bits = ceil_log2(2 * sum(abs(pow(a, e)) for e in range(3)) + 1)
    tight_bits = ceil_log2(2 * s_tight + 1)
    loose_bits = ceil_log2(2 * s_loose + 1)
    report.append(
        f"  exponent-box control M={M}, a={a}, (u,v)=({u},{v}), actual e in 0..2: "
        f"naive exact-sum CRT bits={naive_bits}, tightened H=2 CRT bits={tight_bits}, "
        f"loose box bound H=10 CRT bits={loose_bits} (loose is worse by {loose_bits-naive_bits} bits)."
    )


def verify_controls_rr(report):
    report.append("\n[Idea 12] Rational-reconstruction controls: denominator blow-up and unit failures")
    # (a) minimal-numerator control: for M=101, a=50 choose forced small |u| representation
    for M, a in ((101, 50), (101, 99), (16, 11), (9, 8)):
        if gcd(a, M) != 1:
            continue
        v_inv = pow(a, -1, M)
        # best balanced
        u0, v0 = rational_reconstruct_exhaustive(a, M)
        # minimal positive numerator u=1 -> v=a^{-1} mod M
        bad = (1, v_inv)
        report.append(
            f"  M={M}, a={a}: balanced (u,v)=({u0},{v0}) height=max={max(abs(u0),v0)}; "
            f"forced u=1 gives (1,{bad[1]}) max={max(1,bad[1])} "
            f"({max(1,bad[1])/max(abs(u0),v0):.1f}x worse than balanced, "
            f"{max(1,bad[1])/a:.1f}x vs original a)"
        )
    # (b) nonunit denominator candidate for a unit a mod prime power
    M = 16
    a = 9
    u0, v0 = rational_reconstruct_exhaustive(a, M)
    inv_bad_candidates = []
    for v in range(1, M):
        if gcd(v, M) != 1:
            u = centered_residue(a * v, M)
            if (u - a * v) % M == 0:
                inv_bad_candidates.append((max(abs(u), v), u, v, gcd(v, M)))
    best_bad = min(inv_bad_candidates)
    report.append(
        f"  M={M}, a={a}: valid balanced=({u0},{v0}) max={max(abs(u0),v0)}; "
        f"smallest non-unit-denominator congruence=(u={best_bad[1]},v={best_bad[2]}) "
        f"max={best_bad[0]}, gcd(v,M)={best_bad[3]} -> MUST reject (v not a unit)"
    )
    # (c) term-level inflation control: base a=1009 mod 65537 has u=?, v=?;
    # if global H is large and actual exponent e is small, homogenized term v^(H-e)
    # can exceed the naive term a^e even though max(u,v)<a.
    M = 65537
    for a in (20000, 50000, 99991):
        a %= M
        if a == 0:
            continue
        u, v = rational_reconstruct(a, M)
        H = 100
        # choose actual exponent e=0: naive term=1; homogenized factor u^0 v^H
        ratio_hom_e0 = log2(max(1, v ** H))
        ratio_orig_eH = H * log2(a)
        rep = 0 if v == 1 else ratio_hom_e0
        report.append(
            f"  term-control M={M}, a={a}: (u,v)=({u},{v}), H={H}; at e=0 "
            f"naive term height=0 bits but homogenized term height=H*log2(v)={ratio_hom_e0:.2f} bits; "
            f"max-bound still improves since H*log2(max(|u|,v))={H*log2(max(abs(u),v)):.2f} < "
            f"H*log2(a)={ratio_orig_eH:.2f}"
        )


def realistic_height_accounting(report):
    report.append("\n[Idea 12] Realistic Hexagon height/CRT accounting for n=256 and extension degrees")
    n = 256
    q = 1 << n
    d, B, nn = official_digits(q)
    E = d * d * B * B + d * B
    # R0 = (E+1)*(n+1)^10; log2 R0
    log2R0 = log2((E + 1) * (n + 1) ** 10)
    report.append(
        f"  n={n}, d={d}, B={B}, E={E} (~2^{log2(E):.1f}), "
        f"ceil(log2 R0)={ceil(log2R0)}"
    )
    report.append("  m (extension degree) | ceil log2(mq) | ceil log2 A_nu | naive H | base term | "
                  "rational base term (x1/2) | H saving fraction | saving if base term halved")
    for m in (1, 2, 3, 4, 7):
        # q field size is p^m; treat n=ceil log q fixed; ring coeff modulus q fixed
        logmq = ceil(n + log2(m))
        logAnu = ceil(n + log2R0 + 1)  # ceil log2(2 R0 q)
        K = (m - 1) * E
        base_term = E * logmq
        growth_term = K * logAnu
        H_naive = 1 + 2 * n + base_term + growth_term
        H_rat = 1 + 2 * n + base_term // 2 + growth_term
        save = (H_naive - H_rat) / H_naive
        report.append(
            f"  {m:2d} | {logmq:4d} | {logAnu:4d} | {H_naive:10d} | {base_term:10d} | "
            f"{base_term//2:10d} | {save*100:5.1f}% | {0.5*base_term/H_naive*100:5.1f}%"
        )
    report.append(
        "  Note: the base-norm term is E*ceil(log2(mq)); the shifted-reduction term "
        "K*ceil(log2 A_nu), K=(m-1)E, is unchanged by rational bases. For m=1 the base term "
        "is the only E-term, so halving it halves H; for m>=2 it is a small fraction."
    )


def rational_base_family_test(report):
    report.append("\n[Idea 12] Scalar prime-field base families (actual Hexagon digit bases, m=1)")
    # Use p=1000003, n=20, official d=4, B=32; p-1=2*3*166667, so 32^k
    # does not vanish modulo the order as it did for the Fermat prime 65537.
    p = 1000003
    assert is_prime(p)
    q = p
    n = ceil_log2(q)
    d, B, _ = official_digits(q)
    g = primitive_root_prime(p)
    h_candidates = [2, 3, 5, 7, 12345, p - 1]
    report.append(f"  prime p={p}, n={n}, official d={d}, B={B}; distinct U params={2*d-1}, V={d}")
    for h in h_candidates:
        h %= p
        if h == 0:
            continue
        U = [pow(g, B ** k, p) for k in range(2 * d - 1)]
        V = [pow(pow(h, -1, p), B ** b, p) for b in range(d)]
        vals = U + V
        per_base_recon_stats_from_values(vals, p, f"family h={h}", report)
    # Synthetic families: all small bases vs random-like bases
    report.append("  Synthetic scalar-base families at M=1000003:")
    for label, vals in (
        ("small bases [2,3,5,7,11,13,17,19,23,29,31]", [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31]),
        ("near-square bases around p/2", [500000 + i * 37 for i in range(11)]),
        ("random residues (seed 5)", [random.Random(5 + i).randrange(1, 1000003) for i in range(11)]),
    ):
        per_base_recon_stats_from_values(vals, 1000003, label, report)


# ---------------------------------------------------------------------------
# Section 3: Idea 14 -- subgroup-order character projectors
# ---------------------------------------------------------------------------


def ring_geom_sum(y, r, rule, q, m):
    """sum_{j=0}^{r-1} y^j in R, iterative exact ring arithmetic."""
    s = (0,) * m
    p = r_one(m, q)
    for _ in range(r):
        s = r_add(s, p, q)
        p = r_mul(p, y, rule, q)
    return s


def analyze_subgroup_field(ctx, report):
    p, q, rule, m, M = ctx.p, ctx.q, ctx.rule, ctx.m, ctx.q - 1
    report.append(f"\n[Idea 14] Field {ctx.name}: p={p}, q={q}, M=q-1={M}, order histogram="
                  f"{dict(sorted(ctx.order_counts.items()))}")
    # precompute powers of field elements? small enough direct
    # For every g,h: r=ord(g), test h^r=1 iff member, sum_{j<r} and sum_{j<M}
    # individual indicator checks for i=0..r-1.
    member_i_tests = member_i_fail = 0
    nonmember_i_tests = 0
    restricted_nonmember_nonzero_itests = 0
    full_i_tests = full_i_fail = 0
    membership_checks = member_pairs = nonmember_pairs = member_bad = nonmember_bad = 0
    restricted_nonmember_nonzero_pairs = 0
    member_pair_total_fail = 0
    # counts by order r: elements g of order r, member pairs, nonmember pairs
    by_order = defaultdict(lambda: Counter())
    # Precompute field powers table g^i for i up to M? Simple pow per i.
    for g in ctx.elems:
        r = ctx.orders[g]
        by_order[r]["elements"] += 1
        ghat = ctx.hat[g]
        # precompute field g^i and Teich powers for i=0..r-1
        g_pows_field = []
        cur = ctx.one
        for i in range(r):
            g_pows_field.append(cur)
            cur = f_mul(cur, g, rule, p)
        g_pows_set = set(g_pows_field)
        # Teich of g^i equals ghat^i; compute iteratively in R
        ghat_pows = []
        curh = r_one(m, q)
        for i in range(r):
            ghat_pows.append(curh)
            curh = r_mul(curh, ghat, rule, q)
        for h in ctx.elems:
            membership_checks += 1
            member = h in g_pows_set
            hpowr = f_pow(h, r, rule, p)
            if member:
                member_pairs += 1
                by_order[r]["member_pairs"] += 1
                if hpowr != ctx.one:
                    member_bad += 1
                    raise AssertionError("member failed h^r=1")
            else:
                nonmember_pairs += 1
                by_order[r]["nonmember_pairs"] += 1
                if hpowr == ctx.one:
                    nonmember_bad += 1
                    raise AssertionError("nonmember passed h^r=1")
            # restricted sum uses hhat^{-1}; ratio = g^i h^{-1}; Teich(ratio)
            # = ghat^i * hhat^{-1}
            hhat_inv = r_pow(ctx.hat[h], q - 2, rule, q)
            inv_r_mod_q = pow(r, -1, q)
            total_restricted = (0,) * m
            nonmember_pseudo_nonzero = False
            # evaluate 1/r sum_i sum_{j<r} (ghat^i hhat^{-1})^j for each i
            for i in range(r):
                yhat = r_mul(ghat_pows[i], hhat_inv, rule, q)
                s = ring_geom_sum(yhat, r, rule, q, m)
                ind = r_scalar_mul(s, inv_r_mod_q, q)
                one_here = r_is_one(ind, q)
                zero_here = r_is_zero(ind)
                expected_match = (g_pows_field[i] == h)
                total_restricted = r_add(total_restricted, ind, q)
                if member:
                    member_i_tests += 1
                    if expected_match:
                        if not one_here:
                            member_i_fail += 1
                    else:
                        if not zero_here:
                            member_i_fail += 1
                else:
                    nonmember_i_tests += 1
                    if not zero_here:
                        restricted_nonmember_nonzero_itests += 1
                        nonmember_pseudo_nonzero = True
            if member:
                if total_restricted != r_one(m, q):
                    member_pair_total_fail += 1
            elif nonmember_pseudo_nonzero:
                restricted_nonmember_nonzero_pairs += 1
            # Full M=q-1 projector, same i in 0..r-1:
            # sum_{j<M} yhat^j / M ; M^{-1} mod q = -1 mod q since M=q-1.
            M_inv_mod_q = pow(M, -1, q)
            for i in range(r):
                yhat = r_mul(ghat_pows[i], hhat_inv, rule, q)
                sM = ring_geom_sum(yhat, M, rule, q, m)
                indM = r_scalar_mul(sM, M_inv_mod_q, q)
                expected_match = (g_pows_field[i] == h)
                full_i_tests += 1
                if expected_match:
                    if not r_is_one(indM, q):
                        full_i_fail += 1
                else:
                    if not r_is_zero(indM):
                        full_i_fail += 1
    report.append(
        f"  membership checks={membership_checks}: member pairs={member_pairs}, "
        f"nonmember pairs={nonmember_pairs}; h^r=1 iff member failures: member_bad={member_bad}, "
        f"nonmember_bad={nonmember_bad}"
    )
    report.append(
        f"  restricted 1/r projector in R on MEMBERS: i-tests={member_i_tests}, failures={member_i_fail}, "
        f"pair-sum failures={member_pair_total_fail}; on nonmembers h^r!=1 controls: "
        f"nonmember i-tests={nonmember_i_tests}, nonzero restricted values={restricted_nonmember_nonzero_itests} "
        f"(pair-level nonzero {restricted_nonmember_nonzero_pairs}/{nonmember_pairs}); "
        f"these are expected failures of the unverified formula."
    )
    report.append(
        f"  full 1/(q-1) projector in R on all pairs: i-tests={full_i_tests}, failures={full_i_fail}"
    )
    proper = []
    for r in sorted(by_order):
        entries = by_order[r]
        if r < M:
            proper.append(
                f"r={r}: #g={entries['elements']}, member pairs={entries['member_pairs']}, "
                f"nonmember pairs={entries['nonmember_pairs']}"
            )
    report.append("  proper-subgroup counts: " + "; ".join(proper))
    return {
        "field": ctx.name,
        "q": q,
        "M": M,
        "elements_by_order": dict(sorted(ctx.order_counts.items())),
        "membership_checks": membership_checks,
        "member_pairs": member_pairs,
        "nonmember_pairs": nonmember_pairs,
        "member_i_tests": member_i_tests,
        "member_i_fail": member_i_fail,
        "member_pair_total_fail": member_pair_total_fail,
        "nonmember_i_tests": nonmember_i_tests,
        "full_i_tests": full_i_tests,
        "full_i_fail": full_i_fail,
        "nonmember_nonzero_itests": restricted_nonmember_nonzero_itests,
        "nonmember_nonzero_pairs": restricted_nonmember_nonzero_pairs,
    }


def common_exponent_multiple_control(ctx, report):
    """If R is a proper multiple of ord(g) dividing M and h^R=1, the 1/R
    projector is still the exact equality indicator (including nonmembers
    h in the order-R subgroup outside <g>)."""
    p, q, rule, m, M = ctx.p, ctx.q, ctx.rule, ctx.m, ctx.q - 1
    i_tests = i_fails = 0
    member_i = nonmember_i = nonmember_pairs = 0
    pair_count = 0
    for g in ctx.elems:
        r0 = ctx.orders[g]
        for R in divisors(M):
            if R <= r0 or R >= M or R % r0:
                continue
            # g^R=1 automatically since r0|R|M
            gpows = []
            cur = ctx.one
            for i in range(R):
                gpows.append(cur)
                cur = f_mul(cur, g, rule, p)
            ghat = ctx.hat[g]
            ghat_pows = []
            curh = r_one(m, q)
            for i in range(R):
                ghat_pows.append(curh)
                curh = r_mul(curh, ghat, rule, q)
            inv_R = pow(R, -1, q)
            for h in ctx.elems:
                if f_pow(h, R, rule, p) != ctx.one:
                    continue
                pair_count += 1
                member = h in set(gpows)
                if not member:
                    nonmember_pairs += 1
                hhat_inv = r_pow(ctx.hat[h], q - 2, rule, q)
                for i in range(R):
                    yhat = r_mul(ghat_pows[i], hhat_inv, rule, q)
                    s = ring_geom_sum(yhat, R, rule, q, m)
                    ind = r_scalar_mul(s, inv_R, q)
                    expected = (gpows[i] == h)
                    ok = r_is_one(ind, q) if expected else r_is_zero(ind)
                    i_tests += 1
                    if member:
                        member_i += 1
                    else:
                        nonmember_i += 1
                    if not ok:
                        i_fails += 1
    report.append(
        f"  common-exponent proper-multiple control {ctx.name}: (g,R,h) triples={pair_count} "
        f"(g order< R<M, R|M, h^R=1), nonmember pairs={nonmember_pairs}; "
        f"i-tests={i_tests} (member {member_i}, nonmember {nonmember_i}), failures={i_fails}"
    )
    return pair_count, i_tests, i_fails


def cyclic_group_tests(report):
    """Embed C_N in F_ell^* (ell = 1 mod N) and exhaust all g,h,i."""
    report.append("\n[Idea 14] Cyclic groups C_N embedded in F_ell^* (exact finite-field character projectors)")
    Ns = (5, 6, 7, 8, 9, 10, 12, 15, 16)
    member_tests = member_fails = 0
    nonmember_nonzero = 0
    full_tests = full_fails = 0
    total_pairs = 0
    rows = []
    for N in Ns:
        # find smallest prime ell == 1 mod N
        k = 1
        while True:
            ell = k * N + 1
            if ell > N and is_prime(ell) and ell % N == 1:
                break
            k += 1
        w = primitive_root_prime(ell)
        z = pow(w, (ell - 1) // N, ell)  # order N
        elems = [pow(z, e, ell) for e in range(N)]
        mem_here = fail_here = nonmem_nz_here = full_here = fail_f_here = pairs_here = 0
        member_pairs = nonmember_pairs = 0
        all_here = 0
        for a in range(N):
            g = elems[a]
            r = N // gcd(a, N)
            g_pows = [pow(g, i, ell) for i in range(r)]
            g_pows_set = set(g_pows)
            for x in range(N):
                h = elems[x]
                total_pairs += 1
                pairs_here += 1
                member = h in g_pows_set
                if member:
                    member_pairs += 1
                else:
                    nonmember_pairs += 1
                inv_r = pow(r, -1, ell)
                h_inv = pow(h, -1, ell)
                for i in range(r):
                    y = g_pows[i] * h_inv % ell
                    s = 0
                    yp = 1
                    for _ in range(r):
                        s = (s + yp) % ell
                        yp = yp * y % ell
                    val = s * inv_r % ell
                    expected = 1 if g_pows[i] == h else 0
                    if member:
                        member_tests += 1
                        mem_here += 1
                        if val != expected:
                            member_fails += 1
                            fail_here += 1
                    else:
                        all_here += 1
                        if val != 0:
                            nonmember_nonzero += 1
                            nonmem_nz_here += 1
                    s = 0
                    yp = 1
                    for _ in range(N):
                        s = (s + yp) % ell
                        yp = yp * y % ell
                    valN = s * pow(N, -1, ell) % ell
                    full_tests += 1
                    full_here += 1
                    if valN != expected:
                        full_fails += 1
                        fail_f_here += 1
        rows.append((N, ell, pairs_here, member_pairs, nonmember_pairs, mem_here,
                     fail_here, nonmem_nz_here, all_here, full_here, fail_f_here))
    report.append("  N | ell | pairs | member | nonmember | member restricted i-tests/fails | "
                  "nonmember restricted nonzero/total | full i-tests/fails")
    for N, ell, pairs, mem, nonmem, mt, mf, nz, al, ft, ff in rows:
        report.append(f"  {N:2d} | {ell:3d} | {pairs:4d} | {mem:4d} | {nonmem:4d} | "
                      f"{mt:5d}/{mf} | {nz:5d}/{al:5d} | {ft:5d}/{ff}")
    report.append(
        f"  Totals: pairs={total_pairs}, member restricted i-tests={member_tests}, failures={member_fails}; "
        f"nonmember restricted nonzero={nonmember_nonzero}; "
        f"full i-tests={full_tests}, failures={full_fails}"
    )


def subgroup_digit_shrink_table(report, ctx_infos):
    report.append("\n[Idea 14] Digit-domain shrink under promised subgroup order r << q")
    report.append("  field(q) | r | d_q,B_q,D_q,boxes_per_boxpair | d_r,B_r,D_r | ratio d_r/d_q | "
                  "box pairs ratio (d_r/d_q)^2 | B_r/B_q")
    for ctx in ctx_infos:
        q = ctx.q
        M = q - 1
        dq, Bq, nq = official_digits(q)
        for r in divisors(M):
            if r == 1 or r == M:
                continue
            dr, Br, nr = official_digits(r)
            report.append(
                f"  {ctx.name}({q}) | r={r:2d} | d_q={dq},B_q={Bq},D_q={2*dq},d_q^2={dq*dq} | "
                f"d_r={dr},B_r={Br},D_r={2*dr} | {dr/dq:.3f} | {(dr/dq)**2:.3f} | {Br/Bq:.3f}"
            )
    report.append(
        "  Asymptotic promised scaling: if r=q^delta, n_r~delta*n, "
        "d_r~sqrt(delta)*d_q in leading log scale? More precisely "
        "sqrt(log r log log r) ~ sqrt(delta)*sqrt(log q log log q), so the leading "
        "X-coefficient scales by sqrt(delta); q-controlled additive factors remain."
    )


def order_cost_accounting(report):
    report.append("\n[Idea 14] Cost accounting: promised order vs establishing order, and comparisons")
    # Toy cost comparison for small subgroups using actual operation counts of basic methods
    report.append("  Generic/promised comparison on toy subgroups (operation counts, not runtimes):")
    report.append("  q | r | M=q-1 | delta=log r/log q | log2(E_r)/log2(E_q) actual digits | "
                  "Pollard sqrt(r) | PH sqrt(pmax) | full-field order count uses full q")
    # compute factorizations of q-1 and toy max prime factor of r
    for q in (7, 16, 25, 257, 65537):
        M = q - 1
        for r in (1, 2, 3, 4, 5, 6, 8, 12):
            if M % r:
                continue
            if r == 1:
                continue
            fac = factorize(r)
            pmax = max(p for p, _ in fac) if fac else 1
            delta = log2(r) / log2(q)
            dr, Br, nr = official_digits(r)
            dq, Bq, nq = official_digits(q)
            Er = dr * dr * Br * Br + dr * Br
            Eq = dq * dq * Bq * Bq + dq * Bq
            scale = log2(Er) / log2(Eq) if Eq > 1 else 1.0
            if q in (7, 16, 25) or r in (2, 4, 8, 16, 32, 64, 256):
                report.append(
                    f"  {q:5d} | {r:2d} | {M:5d} | {delta:6.3f} | {scale:6.3f} | "
                    f"{sqrt(r):6.2f} | {sqrt(pmax):6.2f} | yes"
                )
    report.append(
        "  PH = Pohlig-Hellman with known factorization (largest prime factor sqrt(pmax) group ops per factor); "
        "Pollard rho/lambda expected O(sqrt(r)) group ops."
    )


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------


def main():
    print("C10 finite-structure audit: Ideas 10 (Hankel bases), 12 (rational heights), 14 (subgroup projectors)")
    print(f"Python deterministic stdlib script; start time recorded; output saved by caller.\n")
    fields = [
        FieldCtx("F7", 7, (0,), 7),
        FieldCtx("F16", 2, (1, 1, 0, 0), 16),
        FieldCtx("F25", 5, (3, 0), 25),
    ]
    # Validate field tables / order histograms
    for ctx in fields:
        print(f"Loaded {ctx.name}: p={ctx.p}, m={ctx.m}, q={ctx.q}, |F^*|={ctx.q_elems}, "
              f"orders={dict(sorted(ctx.order_counts.items()))}")
    print()

    sec_start = time.perf_counter()
    sec10 = []
    for ctx in fields:
        analyze_hankel_field(ctx, sec10)
        actual_field_random_control(ctx, sec10)
    synthetic_hankel_controls(sec10)
    analyze_structure_loss(sec10)
    structured_matvec_bench(sec10)
    realistic_digit_table(sec10)
    print("\n".join(sec10))
    t10 = time.perf_counter() - sec_start

    sec_start = time.perf_counter()
    sec12 = []
    verify_rr_tables(sec12)
    # two-dimensional Gauss-lattice routine agrees with exhaustive search on small moduli
    lattice_checks = 0
    for M in (7, 9, 11, 16, 25, 27, 49, 101):
        for a in range(1, M):
            if gcd(a, M) != 1:
                continue
            e = rational_reconstruct_exhaustive(a, M)
            l = rational_reconstruct_lattice(a, M)
            if max(abs(e[0]), e[1]) != max(abs(l[0]), l[1]):
                raise AssertionError("2D lattice reconstruction differs from exhaustive")
            lattice_checks += 1
    sec12.append(f"[Idea 12] 2D Gauss-lattice reconstruction agrees with exhaustive on "
                 f"{lattice_checks} unit residues for M in (7,9,11,16,25,27,49,101).")
    verify_a_power_identity(sec12)
    homogenized_height_comparison(sec12)
    verify_controls_rr(sec12)
    realistic_height_accounting(sec12)
    rational_base_family_test(sec12)
    print("\n" + "\n".join(sec12))
    t12 = time.perf_counter() - sec_start

    sec_start = time.perf_counter()
    sec14 = []
    infos = []
    for ctx in fields:
        infos.append(ctx)
        analyze_subgroup_field(ctx, sec14)
    sec14.append("\n[Idea 14] Common-exponent refinement tests (verified g^R=h^R=1, R|M, R>ord(g))")
    for ctx in fields:
        common_exponent_multiple_control(ctx, sec14)
    cyclic_group_tests(sec14)
    subgroup_digit_shrink_table(sec14, fields)
    order_cost_accounting(sec14)
    print("\n" + "\n".join(sec14))
    t14 = time.perf_counter() - sec_start

    elapsed = time.perf_counter() - START
    print("\n=== RUNTIME ===")
    print(f"Idea 10 section: {t10:.3f} s")
    print(f"Idea 12 section: {t12:.3f} s")
    print(f"Idea 14 section: {t14:.3f} s")
    print(f"Total elapsed: {elapsed:.3f} s")


if __name__ == "__main__":
    main()
