#!/usr/bin/env python3
"""
codex9_interpolation_check.py

Independent exact checks for Assignment A.1 of CODEX_NEXT_IDEAS_9.md:
common-inverse-removal interpolation in Zhang's EC paper, Sec. 7.

Deterministic; no external libraries.  All rings and polynomial arithmetic
are implemented exactly below.  Runtime target: < 2 minutes.

What is checked:
  (a) All 289 pairs U=1+c*t+d*t^2 over Z/289, c,d in [0,16], K=2:
      the advisory's executed check, with node/nonunit statistics.
  (b) A faithful two-level characteristic-three example using the actual
      Example 6.2 weights (A=2,h=2,B=5,H_2=66; cleared weights 3,-45,1),
      modulus 27 in an unramified extension GR(27,5) of F_3:
        B3-1: Example 6.2 enumeration + two-level D_w=9 + late division.
        B3-2: middle-slope signed difference, both slope signs k>=0 / k<0,
              off-support negative-E cancellation, old vs new node counts.
        B3-3: first-difference parity substitution/reflection: full paired
              cancellation and finite unpaired remainder.
  (c) Coordinate-bound edge cases l_i<0, l_i=0, l_i>0; s_i>0, s_i=0;
      multiple shifted pairs; signed t^E; old/new node counts and exact
      reconstructed low coefficients; malformed negative controls.
  (d) Arithmetic accounting: secp256k1-floor node-count comparison,
      E_* dominance test, W budget comparison, and a five-digit node-count
      sanity check.

Clearly marked TOY checks vs algebraic PROOF commentary (see the .md file).
"""

import sys
import time
from math import isqrt, log2, ceil

# ---------------------------------------------------------------------------
# Global counters
# ---------------------------------------------------------------------------

ASSERT_PASS = 0
ASSERT_FAIL = 0
FAIL_MESSAGES = []


def check(cond, msg="check"):
    global ASSERT_PASS, ASSERT_FAIL
    if cond:
        ASSERT_PASS += 1
    else:
        ASSERT_FAIL += 1
        FAIL_MESSAGES.append(msg)
        print("  [FAIL]", msg)
    return cond


def section(title):
    print("\n" + "=" * 78)
    print(title)
    print("=" * 78)


# ---------------------------------------------------------------------------
# Ring R = (Z / p^(e+1) Z)[X] / (f~), unramified lift of F_{p^m}
# Elements are tuples of length m of ints mod M.
# ---------------------------------------------------------------------------

class Ring:
    def __init__(self, p, e, m, f_lo):
        """
        M = p^(e+1); f(X)=X^m + f_lo[m-1] X^(m-1)+...+f_lo[0].
        f_lo entries are integers mod M.  For m=1 use f_lo=[0] (X).
        """
        self.p = p
        self.e = e
        self.M = p ** (e + 1)
        self.m = m
        self.f_lo = [c % self.M for c in f_lo]
        self.zero = tuple([0] * m)
        self.one = tuple([1] + [0] * (m - 1))
        # polynomial multiplication matrix cache for inverse mod p
        self._inv_cache = {}

    def from_int(self, a):
        a %= self.M
        if self.m == 1:
            return (a,)
        return (a,) + tuple([0] * (self.m - 1))

    def is_zero(self, a):
        return all(x == 0 for x in a)

    def eq(self, a, b):
        return a == b

    def add(self, a, b):
        M = self.M
        return tuple((x + y) % M for x, y in zip(a, b))

    def sub(self, a, b):
        M = self.M
        return tuple((x - y) % M for x, y in zip(a, b))

    def neg(self, a):
        M = self.M
        return tuple((-x) % M for x in a)

    def smul(self, c, a):
        M = self.M
        c %= M
        return tuple((c * x) % M for x in a)

    def mul(self, a, b):
        M = self.M
        m = self.m
        if m == 1:
            return ((a[0] * b[0]) % M,)
        tmp = [0] * (2 * m - 1)
        for i, ai in enumerate(a):
            if ai:
                for j, bj in enumerate(b):
                    if bj:
                        tmp[i + j] += ai * bj
        # reduce high degrees using X^m = -(f_lo[0]+...+f_lo[m-1] X^(m-1))
        flo = self.f_lo
        for k in range(2 * m - 2, m - 1, -1):
            c = tmp[k] % M
            if c:
                base = k - m
                for i in range(m):
                    tmp[base + i] -= c * flo[i]
        return tuple(tmp[i] % M for i in range(m))

    def is_unit(self, a):
        p = self.p
        return any(x % p != 0 for x in a)

    def _poly_mod_p_mul(self, a, b):
        p = self.p
        m = self.m
        if m == 1:
            return ((a[0] * b[0]) % p,)
        tmp = [0] * (2 * m - 1)
        for i, ai in enumerate(a):
            if ai:
                for j, bj in enumerate(b):
                    if bj:
                        tmp[i + j] = (tmp[i + j] + ai * bj) % p
        flo = [c % p for c in self.f_lo]
        for k in range(2 * m - 2, m - 1, -1):
            c = tmp[k] % p
            if c:
                base = k - m
                for i in range(m):
                    tmp[base + i] = (tmp[base + i] - c * flo[i]) % p
        return tuple(tmp[i] % p for i in range(m))

    def _poly_inv_mod_p(self, a):
        """Inverse of a mod p in F_p[X]/(f); assumes a nonzero mod p."""
        p = self.p
        m = self.m
        a = tuple(x % p for x in a)
        key = a
        if key in self._inv_cache:
            return self._inv_cache[key]
        if m == 1:
            inv0 = pow(a[0], p - 2, p)
            res = (inv0,)
            self._inv_cache[key] = res
            return res
        # Extended Euclidean algorithm over F_p[X] with modulus f(X).
        # Polynomials as coefficient lists low->high over F_p.
        def trim(v):
            while len(v) > 1 and v[-1] % p == 0:
                v = v[:-1]
            return [x % p for x in v]

        def divmod_poly(u, v):
            u = trim(u[:])
            v = trim(v[:])
            if len(v) == 1 and v[0] == 0:
                raise ZeroDivisionError
            invlead = pow(v[-1], p - 2, p)
            q = [0] * max(1, len(u) - len(v) + 1)
            while len(u) >= len(v) and not (len(u) == 1 and u[0] == 0):
                d = len(u) - len(v)
                coeff = (u[-1] * invlead) % p
                q[d] = coeff
                for i in range(len(v)):
                    u[d + i] = (u[d + i] - coeff * v[i]) % p
                u = trim(u)
            return trim(q), trim(u)

        def sub_poly(u, v):
            n = max(len(u), len(v))
            return trim([((u[i] if i < len(u) else 0) - (v[i] if i < len(v) else 0)) % p for i in range(n)])

        def mul_poly(u, v):
            out = [0] * (len(u) + len(v) - 1)
            for i, ui in enumerate(u):
                if ui:
                    for j, vj in enumerate(v):
                        out[i + j] = (out[i + j] + ui * vj) % p
            return trim(out)

        f_poly = [c % p for c in self.f_lo] + [1]
        r0 = f_poly
        r1 = list(a)
        while len(r1) > 1 and r1[-1] % p == 0:
            r1 = r1[:-1]
        if len(r1) == 1 and r1[0] == 0:
            raise ZeroDivisionError("element not a unit mod p")
        t0 = [0]
        t1 = [1]
        while not (len(r1) == 1 and r1[0] == 0):
            q, r = divmod_poly(r0, r1)
            r0, r1 = r1, r
            t0, t1 = t1, sub_poly(t0, mul_poly(q, t1))
        # r0 is a nonzero constant; normalize
        invc = pow(r0[0] % p, p - 2, p)
        t0 = [(x * invc) % p for x in t0]
        res = tuple((t0[i] if i < len(t0) else 0) % p for i in range(m))
        self._inv_cache[key] = res
        return res

    def inv(self, a):
        if not self.is_unit(a):
            raise ZeroDivisionError("Ring.inv called on nonunit")
        b = self._poly_inv_mod_p(a)
        p = self.p
        e = self.e
        # ab = 1 + p*...; b * sum_{j=0}^e (1-ab)^j is inverse mod p^(e+1)
        ab = self.mul(a, b)
        x = self.sub(self.one, ab)
        term = self.one
        acc = self.one
        for _ in range(e):
            term = self.mul(term, x)
            acc = self.add(acc, term)
        return self.mul(b, acc)

    def pow(self, a, n):
        if n < 0:
            a = self.inv(a)
            n = -n
        res = self.one
        base = a
        while n > 0:
            if n & 1:
                res = self.mul(res, base)
            n >>= 1
            if n:
                base = self.mul(base, base)
        return res

    def reduce_mod_p(self, a):
        p = self.p
        return tuple(x % p for x in a)

    def coords_divisible_by(self, a, pe):
        return all(x % pe == 0 for x in a)

    def exact_div_coords(self, a, pe):
        if not self.coords_divisible_by(a, pe):
            raise ValueError("coordinate not divisible")
        return tuple(x // pe for x in a)  # representative division, before mod p


def irreducible_monic_mod_p(p, m):
    """Deterministic search for a monic irreducible polynomial of degree m over F_p."""
    if m == 1:
        return [0, 1]  # X
    # polynomial helpers over F_p, list low->high
    def trim(v):
        while len(v) > 1 and v[-1] % p == 0:
            v = v[:-1]
        return [x % p for x in v]

    def poly_mod(a, f):
        a = trim(a[:])
        f = trim(f)
        invlead = pow(f[-1], p - 2, p)
        while len(a) >= len(f) and not (len(a) == 1 and a[0] == 0):
            d = len(a) - len(f)
            c = (a[-1] * invlead) % p
            for i in range(len(f)):
                a[d + i] = (a[d + i] - c * f[i]) % p
            a = trim(a)
        return a

    def poly_mul_mod(a, b, f):
        out = [0] * (len(a) + len(b) - 1)
        for i, ai in enumerate(a):
            if ai:
                for j, bj in enumerate(b):
                    out[i + j] = (out[i + j] + ai * bj) % p
        return poly_mod(out, f)

    def poly_pow_mod(a, n, f):
        res = [1]
        base = poly_mod(a, f)
        while n > 0:
            if n & 1:
                res = poly_mul_mod(res, base, f)
            n >>= 1
            if n:
                base = poly_mul_mod(base, base, f)
        return res

    def poly_gcd(a, b):
        a = trim(a[:])
        b = trim(b[:])
        while not (len(b) == 1 and b[0] == 0):
            # a mod b
            r = a[:]
            invlead = pow(b[-1], p - 2, p)
            while len(r) >= len(b) and not (len(r) == 1 and r[0] == 0):
                d = len(r) - len(b)
                c = (r[-1] * invlead) % p
                for i in range(len(b)):
                    r[d + i] = (r[d + i] - c * b[i]) % p
                r = trim(r)
            a, b = b, r
        return a

    # enumerate monic polynomials by low coefficients; skip constant term 0
    # (X factor) and require no roots and gcd(X^{p^k}-X, f)=1 for k<m.
    from itertools import product
    for lo in product(range(p), repeat=m):
        if lo[0] == 0:
            continue
        f = list(lo) + [1]
        # quick root check
        if any(sum(c * pow(x, i, p) for i, c in enumerate(f)) % p == 0 for x in range(p)):
            continue
        ok = True
        xpoly = [0, 1] if m > 1 else [0]
        for k in range(1, m):
            # X^{p^k} mod f
            xp = poly_pow_mod([0, 1], p ** k, f)
            diff = trim([xp[i] if i < len(xp) else 0 for i in range(max(len(xp), 2))])
            if len(diff) < 2:
                diff = diff + [0] * (2 - len(diff))
            diff[1] = (diff[1] - 1) % p
            diff = trim(diff)
            g = poly_gcd(diff, f)
            if not (len(g) == 1):
                ok = False
                break
        if ok:
            return f
    raise RuntimeError("no irreducible polynomial found")


def make_ring(p, e, m, seed_offset=0):
    f = irreducible_monic_mod_p(p, m)
    M = p ** (e + 1)
    f_lo = [c % M for c in f[:-1]]
    return Ring(p, e, m, f_lo), f


# ---------------------------------------------------------------------------
# Truncated series and scalar evaluation helpers
# ---------------------------------------------------------------------------

def s_zero(R, K):
    return [R.zero] * (K + 1)


def s_add(R, a, b):
    return [R.add(x, y) for x, y in zip(a, b)]


def s_sub(R, a, b):
    return [R.sub(x, y) for x, y in zip(a, b)]


def s_smul(R, c, a):
    return [R.smul(c, x) for x in a]


def s_mul(R, a, b, K):
    out = [R.zero] * (K + 1)
    for i in range(min(K, len(a) - 1) + 1):
        ai = a[i]
        if R.is_zero(ai):
            continue
        for j in range(min(K - i, len(b) - 1) + 1):
            bj = b[j]
            if not R.is_zero(bj):
                out[i + j] = R.add(out[i + j], R.mul(ai, bj))
    return out


def s_inv(R, a, K):
    """Inverse of unit series a mod t^(K+1); a[0] must be unit."""
    inv0 = R.inv(a[0])
    b = [R.zero] * (K + 1)
    b[0] = inv0
    for n in range(1, K + 1):
        acc = R.zero
        for i in range(1, n + 1):
            if i < len(a) and not R.is_zero(a[i]):
                acc = R.add(acc, R.mul(a[i], b[n - i]))
        b[n] = R.neg(R.mul(inv0, acc))
    return b


def s_pow_unit(R, a, n, K):
    """Signed integer power of a unit series a mod t^(K+1)."""
    if n == 0:
        res = [R.zero] * (K + 1)
        res[0] = R.one
        return res
    if n < 0:
        a = s_inv(R, a, K)
        n = -n
    res = [R.zero] * (K + 1)
    res[0] = R.one
    base = a[:K + 1]
    while n > 0:
        if n & 1:
            res = s_mul(R, res, base, K)
        n >>= 1
        if n:
            base = s_mul(R, base, base, K)
    return res


def s_from_poly(a, K):
    return [x for x in a[:K + 1]] + [None] * 0 if len(a) >= K + 1 else None


def s_truncate_poly(R, poly, K):
    out = [R.zero] * (K + 1)
    for i in range(min(K + 1, len(poly))):
        out[i] = poly[i]
    return out


def eval_poly_power_basis(R, coeffs, lam):
    """Evaluate ordinary polynomial (coefficients low->high) at scalar lam."""
    acc = R.zero
    for c in reversed(coeffs):
        acc = R.add(R.mul(acc, lam), c)
    return acc


def poly_mul_full(R, a, b):
    if not a or not b:
        return []
    out = [R.zero] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if R.is_zero(ai):
            continue
        for j, bj in enumerate(b):
            if not R.is_zero(bj):
                out[i + j] = R.add(out[i + j], R.mul(ai, bj))
    return out


def poly_add_full(R, a, b):
    n = max(len(a), len(b))
    out = [R.zero] * n
    for i in range(n):
        x = a[i] if i < len(a) else R.zero
        y = b[i] if i < len(b) else R.zero
        out[i] = R.add(x, y)
    while out and R.is_zero(out[-1]):
        out.pop()
    return out


def poly_pow_full(R, a, n):
    res = [R.one]
    base = a[:]
    while n > 0:
        if n & 1:
            res = poly_mul_full(R, res, base)
        n >>= 1
        if n:
            base = poly_mul_full(R, base, base)
    return res


def poly_scalar_mul(R, c, a):
    if c % R.M == 0:
        return []
    out = [R.smul(c, x) for x in a]
    while out and R.is_zero(out[-1]):
        out.pop()
    return out


def interpolate(R, xs, ys):
    """Newton interpolation over R; xs[i]-xs[j] must be units. Returns coeffs low->high."""
    n = len(xs)
    if n == 0:
        return []
    if n == 1:
        return [ys[0]]
    a = list(ys)
    for j in range(1, n):
        for i in range(n - 1, j - 1, -1):
            num = R.sub(a[i], a[i - 1])
            den = R.sub(xs[i], xs[i - j])
            a[i] = R.mul(num, R.inv(den))
    # convert Newton form to monomial basis
    res = [a[n - 1]]
    for i in range(n - 2, -1, -1):
        new = [R.zero] * (len(res) + 1)
        xi = xs[i]
        for d, c in enumerate(res):
            new[d + 1] = R.add(new[d + 1], c)
            new[d] = R.sub(new[d], R.mul(c, xi))
        new[0] = R.add(new[0], a[i])
        res = new
    return res


def nodes_for(R, N):
    """N distinct nonzero lifts in R of distinct nonzero residues in F_{p^m}."""
    p = R.p
    m = R.m
    total = p ** m - 1
    if N > total:
        raise ValueError(f"need {N} nodes but residue field has only {total} nonzero elements")
    out = []
    idx = 1
    while len(out) < N:
        t = idx
        digs = []
        for _ in range(m):
            digs.append(t % p)
            t //= p
        out.append(tuple(digs))
        idx += 1
    return out


def nonunit_node_count(R, polys, xs):
    cnt = 0
    zero_cnt = 0
    for lam in xs:
        bad = False
        for p in polys:
            v = eval_poly_power_basis(R, p, lam)
            if not R.is_unit(v):
                bad = True
                if R.is_zero(v):
                    zero_cnt += 1
        if bad:
            cnt += 1
    return cnt, zero_cnt


# ---------------------------------------------------------------------------
# Helper: interpolate node values, low coefficients
# ---------------------------------------------------------------------------

def node_eval_from_sum(R, nodes, terms):
    """
    terms: list of (coeff_scalar_int, E_int, lam_powers_spec)
    Simpler: terms is callable(lam) -> ring element; evaluate at each node.
    """
    return [terms(lam) for lam in nodes]


# ---------------------------------------------------------------------------
# TEST (a): 289 pair check over Z/289
# ---------------------------------------------------------------------------

def test_a_289():
    section("TEST (a): all 289 pairs over Z/289, K=2 (advisory baseline)")
    R = Ring(17, 1, 1, [0])  # Z/289Z, M0=17^2
    K = 2
    cvals = list(range(17))
    dvals = list(range(17))
    pairs = 0
    coeff_checks = 0
    nonunit_pairs = 0
    zero_eval_pairs = 0
    nonunit_nodes_total = 0
    zero_nodes_total = 0
    malformed_undo_mismatch_pairs = 0
    # nodes 1..16 (same as advisory; nodes_for gives them in order)
    nodes = nodes_for(R, 16)
    assert [x[0] for x in nodes] == list(range(1, 17))
    for c in cvals:
        for d in dvals:
            pairs += 1
            # U = 1 + c t + d t^2
            U = [R.one, R.from_int(c), R.from_int(d)]
            # direct signed series sum S = sum_{x=-3}^3 (x+4) U^x mod t^3
            S_ref = [R.zero] * (K + 1)
            for x in range(-3, 4):
                w = (x + 4) % R.M
                term = s_pow_unit(R, U, x, K)
                S_ref = s_add(R, S_ref, s_smul(R, w, term))
            # U^{-4} series inverse power
            Uinvs = s_pow_unit(R, U, -4, K)  # equals s_pow(U,-4)
            Uprime = s_inv(R, U, K)  # truncated inverse polynomial U'
            # node values of new interpoland F_new = sum (x+4) U(lam)^(x+4)
            vals = []
            for lam in nodes:
                Ulam = eval_poly_power_basis(R, U, lam)
                if not R.is_unit(Ulam):
                    nonunit_nodes_total += 1
                if R.is_zero(Ulam):
                    zero_nodes_total += 1
                acc = R.zero
                # positive powers x+4 in {1,..,7}
                for x in range(-3, 4):
                    w = (x + 4) % R.M
                    term = R.pow(Ulam, x + 4)  # strictly positive power
                    acc = R.add(acc, R.smul(w, term))
                vals.append(acc)
            interp = interpolate(R, nodes, vals)
            low = s_truncate_poly(R, interp, K)
            rec = s_mul(R, low, Uinvs, K)
            ok = all(R.eq(rec[i], S_ref[i]) for i in range(K + 1))
            check(ok, f"289-pair c={c},d={d}: low coefficients mismatch")
            coeff_checks += K + 1
            # statistics nonunit node evaluations for this pair
            u_bad = any(not R.is_unit(eval_poly_power_basis(R, U, lam)) for lam in nodes)
            u_zero = any(R.is_zero(eval_poly_power_basis(R, U, lam)) for lam in nodes)
            if u_bad:
                nonunit_pairs += 1
            if u_zero:
                zero_eval_pairs += 1
            # malformed control: undo at nodes with U'(lam)^4 instead of series inverse
            vals_bad = []
            for lam in nodes:
                Ulam = eval_poly_power_basis(R, U, lam)
                Up_lam = eval_poly_power_basis(R, Uprime, lam)
                acc = R.zero
                for x in range(-3, 4):
                    w = (x + 4) % R.M
                    acc = R.add(acc, R.smul(w, R.pow(Ulam, x + 4)))
                # malformed: multiply node value by U'(lam)^4
                acc = R.mul(acc, R.pow(Up_lam, 4))
                vals_bad.append(acc)
            interp_bad = interpolate(R, nodes, vals_bad)
            low_bad = s_truncate_poly(R, interp_bad, K)
            if not all(R.eq(low_bad[i], S_ref[i]) for i in range(K + 1)):
                malformed_undo_mismatch_pairs += 1
    # Node-count comparison for the baseline (advisory used 16 nodes):
    # P(x)=x, l=-3,u=3, E_*=0, deg U=2, C=3, J0=10.
    N_old_baseline = 1 + 2 * (3 + 2 * (3 * 3 + 1))  # 1 + 2*(u+2J0)
    N_new_baseline = 1 + 2 * (3 + max(0, 1 - (-3)))  # 1 + 2*(u+s), s=4
    check(N_old_baseline == 47, "baseline old node count")
    check(N_new_baseline == 15, "baseline new node count")
    check(N_new_baseline <= 16 < N_old_baseline, "baseline node capacity comparison")
    print(f"Pairs tested: {pairs}; coefficient equalities: {coeff_checks}; failures: {ASSERT_FAIL}")
    print(f"Baseline node counts: old N={N_old_baseline} (exceeds 16 nonzero residues mod 17), "
          f"new N'={N_new_baseline} (fits; 16 nodes used as in advisory)")
    print(f"Pairs with at least one nonunit U(node): {nonunit_pairs}; with a zero U(node): {zero_eval_pairs}")
    print(f"Total nonunit node evaluations over all pairs/nodes: {nonunit_nodes_total}; zero evaluations: {zero_nodes_total}")
    print(f"Malformed undo-at-node fails on {malformed_undo_mismatch_pairs}/{pairs} pairs (expected >0)")
    check(pairs == 289, "expected 289 pairs")
    check(coeff_checks == 289 * 3, "expected 867 coefficient equalities")
    check(nonunit_pairs > 0 and zero_eval_pairs > 0, "expected nonunit and zero node evaluations in baseline")
    check(malformed_undo_mismatch_pairs > 0, "malformed undo-at-node control did not fail")
    return {"pairs": pairs, "coeff_checks": coeff_checks,
            "nonunit_pairs": nonunit_pairs, "zero_eval_pairs": zero_eval_pairs,
            "malformed_undo_mismatch_pairs": malformed_undo_mismatch_pairs}


# ---------------------------------------------------------------------------
# TEST (b): two-level characteristic-3 example over GR(27,5)
# ---------------------------------------------------------------------------

EXAMPLE62 = None


def enumerate_example62():
    """Example 6.2 of Zhang: A=2,h=2,B=5,H_2=66; c0=1,c2=-15,c66=1/3."""
    global EXAMPLE62
    from itertools import product
    # cleared weights: 3*c_j = 3, -45, 1
    w_clear = {0: 3, 2: -45, 66: 1}
    counts = {}
    totals = {0: 0, 2: 0, 66: 0}
    samples = {}
    for v1, v2, w1, w2 in product(range(-8, 9), repeat=4):
        Rv = v1 * v1 + v2 * v2 + w1 * w1 + w2 * w2
        if Rv not in w_clear:
            continue
        lbl = ((v1 + 2 * w1) % 5, (v2 + 2 * w2) % 5)
        arr = counts.setdefault(lbl, {0: 0, 2: 0, 66: 0})
        arr[Rv] += 1
        totals[Rv] += 1
        if lbl not in samples:
            samples[lbl] = (v1, v2, w1, w2, Rv)
    EXAMPLE62 = {
        "B": 5, "A": 2, "H2": 66, "w_clear": w_clear,
        "counts": counts, "totals": totals, "samples": samples,
        "tuple_counts": {k: v for k, v in totals.items()},
    }
    return EXAMPLE62


def test_b_char3():
    section("TEST (b): two-level characteristic-3 example, modulus 27, GR(27,5)")
    ex = enumerate_example62()
    B = 5
    A = 2
    N0 = 4 * B
    H2 = (2 * N0 * N0) // 12
    check(H2 == 66, "H_2 should be 66")
    check(ex["totals"] == {0: 1, 2: 24, 66: 1152}, f"Example 6.2 tuple totals {ex['totals']}")
    check(len(ex["counts"]) == 25, "all 25 residue labels should appear")
    zero_cnt = ex["counts"][(0, 0)]
    non_labels_ok = True
    for lbl, a in ex["counts"].items():
        cleared_sum = 3 * a[0] - 45 * a[2] + a[66]
        if lbl == (0, 0):
            check(a == {0: 1, 2: 0, 66: 0}, f"zero label counts {a}")
            check(cleared_sum == 3, "zero label cleared sum")
        else:
            if a != {0: 0, 2: 1, 66: 48} or cleared_sum != 3:
                non_labels_ok = False
        check(cleared_sum == 3, f"label {lbl} cleared sum != 3")
    check(non_labels_ok, "nonzero labels should all give (0,1,48) and cleared sum 3")
    print("Example 6.2 enumeration in [-8,8]^4:")
    print(f"  H_2 = {H2}; tuple counts by R: {ex['totals']}")
    print(f"  zero label counts (a0,a2,a66) = {tuple(zero_cnt[k] for k in (0,2,66))}")
    print("  all 24 nonzero labels: (a0,a2,a66)=(0,1,48); cleared sum 3 for all 25 labels")
    print("  two levels -> D_w = 3*3 = 9 = 3^2, p=3, e=2, M0=3^(e+1)=27")

    # Unramified extension GR(27,5): residue field F_{3^5}, 242 nonzero nodes
    R, f_mod3 = make_ring(3, 2, 5)
    print(f"  ring: (Z/27Z)[X]/(f~), m=5, f mod 3 = {f_mod3} (irreducible); |k^*/nodes max| = {3**5-1}")
    check(R.M == 27, "modulus should be 27")
    check(R.p == 3 and R.e == 2, "p=3,e=2")
    check(all(not R.is_unit(R.from_int(c)) for c in (0, 3, 6, 9, 12, 15, 18, 21, 24) if c != 0), "multiples of 3 nonunits")

    K = 2
    # U0 = 1 + t + 3*x*t^2 in GR(27,5); constant 1 -> unit series; at lambda=-1
    # (= node (2,0,0,0,0)) value 3*x is a nonzero zero divisor.
    x_el = tuple([0, 1, 0, 0, 0])  # X
    U0 = [R.one, R.one, R.smul(3, x_el)]
    U0_prime = s_inv(R, U0, K)

    # ------------------------------------------------------------------
    # B3-1: label-dependent quadratic exponent, top variable, E=z^2,
    #       two-level D_w=9, old vs new, exact division by 9 mod 3.
    # ------------------------------------------------------------------
    print("\n--- B3-1: two-level weights, label-dependent quadratic exponent, late division ---")
    # Full ordered two-level label pairs: level0 residue (d10,d20), level1 (d11,d21).
    # Cleared inner representation sum per level is 3 per label, so weight 9 per
    # ordered label pair.  We sum all 25*25 label pairs and z in {-1,0,1}.
    # P = d10*d11 + z is quadratic (in digits/top) and takes negative values.
    # E = z^2 (explicit t^E, nonnegative on support; E_*=1).
    counts_PE_clear = {}  # (P,E) -> coefficient mod 27 (weight 9 per label pair)
    counts_PE_direct = {}  # (P,E) -> count (weight 1 per label pair)
    n_terms_B31 = 0
    for d10 in range(5):
        for d20 in range(5):
            for d11 in range(5):
                for d21 in range(5):
                    for z in (-1, 0, 1):
                        P = d10 * d11 + z
                        E = z * z
                        counts_PE_clear[(P, E)] = (counts_PE_clear.get((P, E), 0) + 9) % 27
                        counts_PE_direct[(P, E)] = counts_PE_direct.get((P, E), 0) + 1
                        n_terms_B31 += 1
    # Per fixed top variable z there are 25*25=625 ordered label pairs, each
    # carrying cleared weight 9 (=3*3); 9*625 == 9 (mod 27).
    check(n_terms_B31 == 625 * 3, "B3-1 domain term count")
    check((9 * 625) % 27 == 9, "B3-1 per-z cleared weight factor mod 27")
    l1_bound = min(P for P, E in counts_PE_clear)
    u1_bound = max(P for P, E in counts_PE_clear)
    E_star_B31 = max(E for P, E in counts_PE_clear)
    s1 = max(0, 1 - l1_bound)
    degU = K
    J0_B31 = 5 * 5 + 1  # C=5, C^2=25 >= max|P|=17
    C_B31 = 5
    check(abs(l1_bound) <= C_B31 * C_B31 and u1_bound <= C_B31 * C_B31, "B3-1 C bound")
    N_old_B31 = 1 + E_star_B31 + degU * (u1_bound + 2 * J0_B31)
    N_new_B31 = 1 + E_star_B31 + degU * (u1_bound + s1)
    print(f"  domain terms = {n_terms_B31}; distinct (P,E) = {len(counts_PE_clear)}; "
          f"P in [{l1_bound},{u1_bound}], E_*={E_star_B31}, s={s1}, C={C_B31}, J0={J0_B31}")
    print(f"  node counts: old N={N_old_B31}, new N'={N_new_B31} (ratio {N_new_B31/N_old_B31:.4f})")
    # direct desired H_can over R[t]/t^3 (weight 1 per label pair; total 625 factor)
    S_dir_B31 = [R.zero] * (K + 1)
    for (P, E), cnt in counts_PE_direct.items():
        coeff = R.from_int(cnt % R.M)
        term = s_pow_unit(R, U0, P, K)
        # multiply by t^E (E=0 or 1)
        shifted = [R.zero] * (K + 1)
        for i in range(K + 1 - E):
            shifted[i + E] = term[i]
        S_dir_B31 = s_add(R, S_dir_B31, s_mul(R, shifted, [coeff] + [R.zero] * K, K))
    # old/new node evaluations using cleared weights 9*count mod27 (already in counts_PE_clear)
    nodes_old = nodes_for(R, N_old_B31)
    nodes_new = nodes_for(R, N_new_B31)
    vals_old = []
    vals_new = []
    min_old_exp = 10**9
    min_new_exp = 10**9
    for lam in nodes_old + nodes_new:
        # compute old and new values (could optimize but fine: distinct (P,E) few)
        pass
    def eval_vals(nodes, mode):
        out = []
        for lam in nodes:
            Ulam = eval_poly_power_basis(R, U0, lam)
            Up_lam = eval_poly_power_basis(R, U0_prime, lam)
            # precompute powers needed? direct loop over distinct P values
            acc = R.zero
            # lam^E for E 0/1
            lamE = {0: R.one, 1: lam}
            for (P, E), coeff in counts_PE_clear.items():
                if coeff % R.M == 0:
                    continue
                if mode == "old":
                    term = R.mul(R.pow(Ulam, P + J0_B31), R.pow(Up_lam, J0_B31))
                else:
                    term = R.pow(Ulam, P + s1)
                term = R.mul(term, lamE[E])
                acc = R.add(acc, R.smul(coeff, term))
            out.append(acc)
        return out
    vals_old = eval_vals(nodes_old, "old")
    vals_new = eval_vals(nodes_new, "new")
    interp_old = interpolate(R, nodes_old, vals_old)
    interp_new = interpolate(R, nodes_new, vals_new)
    low_old = s_truncate_poly(R, interp_old, K)
    low_new_raw = s_truncate_poly(R, interp_new, K)
    # expected old low coeffs = 9*S_dir mod27 (D_w=9)
    exp_low_old = [R.smul(9, c) for c in S_dir_B31]
    old_low_ok = all(R.eq(low_old[i], exp_low_old[i]) for i in range(K + 1))
    check(old_low_ok, "B3-1 old low coefficients != 9*S_dir")
    # new undo shift: multiply by series inverse of U0^s1 mod t^3
    Ush_inv = s_pow_unit(R, U0_prime, s1, K)  # (U')^s = (U^s)^-1 mod t^{K+1}
    # verify Ush_inv is series inverse of U0^s1
    Ush = s_pow_unit(R, U0, s1, K)
    check(s_mul(R, Ush, Ush_inv, K) == [R.one] + [R.zero] * K, "B3-1 series inverse check")
    undone = s_mul(R, low_new_raw, Ush_inv, K)
    new_undone_ok = all(R.eq(undone[i], exp_low_old[i]) for i in range(K + 1))
    check(new_undone_ok, "B3-1 new undone low coefficients != 9*S_dir")
    # divide by p^e = 9 and reduce mod p -> H_can mod3
    recovered_B31 = []
    divisible_ok = True
    for i in range(K + 1):
        if not R.coords_divisible_by(undone[i], 9):
            divisible_ok = False
            recovered_B31.append(tuple([-1] * R.m))
        else:
            q = R.exact_div_coords(undone[i], 9)
            recovered_B31.append(tuple(x % 3 for x in q))
    check(divisible_ok, "B3-1 undone coefficients not all divisible by 9")
    direct_mod3 = [R.reduce_mod_p(c) for c in S_dir_B31]
    rec_ok = all(recovered_B31[i] == direct_mod3[i] for i in range(K + 1))
    check(rec_ok, "B3-1 recovered mod-3 coefficients mismatch")
    # old low coeffs are 9*S_dir; dividing old low directly should also match (no shift)
    old_div_ok = True
    for i in range(K + 1):
        if not R.coords_divisible_by(low_old[i], 9):
            old_div_ok = False
        else:
            q = R.exact_div_coords(low_old[i], 9)
            if tuple(x % 3 for x in q) != direct_mod3[i]:
                old_div_ok = False
    check(old_div_ok, "B3-1 old low division mismatch")
    # alternative order: divide first, then undo mod3
    alt_ok = True
    for i in range(K + 1):
        if not R.coords_divisible_by(low_new_raw[i], 9):
            alt_ok = False
            break
    if alt_ok:
        raw_mod3 = [tuple(x % 3 for x in R.exact_div_coords(low_new_raw[i], 9)) for i in range(K + 1)]
        # mod-3 inverse of U0^s1
        # build ring over F3 by reducing coefficients? use R series inverse then reduce mod3
        # easier: Ush_inv mod3 represented in R lifted; multiply via R then reduce
        undone_alt = s_mul(R, [tuple(x % 3 for x in c) for c in raw_mod3],
                           [tuple(x % 3 for x in c) for c in Ush_inv], K)
        alt_ok = all(tuple(x % 3 for x in undone_alt[i]) == direct_mod3[i] for i in range(K + 1))
    check(alt_ok, "B3-1 divide-then-undo mod 3 equivalence failed")
    # node statistics
    nonunit_old, zero_old = nonunit_node_count(R, [U0, U0_prime], nodes_old)
    nonunit_new, zero_new = nonunit_node_count(R, [U0], nodes_new)
    # count nodes where U(lam)U'(lam) != 1
    not_inverse_nodes = 0
    for lam in nodes_old:
        Ulam = eval_poly_power_basis(R, U0, lam)
        Up_lam = eval_poly_power_basis(R, U0_prime, lam)
        if not R.eq(R.mul(Ulam, Up_lam), R.one):
            not_inverse_nodes += 1
    # Sec. 8 exponent budget W (accounting): E=z^2 = z + 2*binom(z,2).
    # z in {-1,0,1}: pair for z has bounds [-1,1], s=2, max P+s=3;
    # pair for binom(z,2) has bounds [0,1], s=1, max P+s=2.
    # Main unit pair P=d10*d11+z has u+s=17+2=19.
    # Old budget bound: 3*J0 per shifted pair, 3 pairs including 2 from E.
    for ztest in (-1, 0, 1):
        check(ztest * ztest == ztest + 2 * (ztest * (ztest - 1) // 2), "E=z^2 basis decomposition")
    W_old_B31 = 3 * J0_B31 * 3
    W_new_B31 = (u1_bound + s1) + (1 + 2) + (1 + 1)  # main pair + z pair + binom pair
    check(W_new_B31 < W_old_B31, "B3-1 W budget should decrease")
    print(f"  old/new low coeffs match 9*S_dir: old={old_low_ok}, new(undone)={new_undone_ok}; "
          f"divisible by 9={divisible_ok}; recovered mod3 matches direct: {rec_ok}")
    print(f"  Sec.8 W budget (3 pairs incl. E=z^2 basis pairs): old 3*J0*3={W_old_B31}, "
          f"new positive-max sum={W_new_B31} (ratio {W_new_B31/W_old_B31:.4f})")
    print(f"  old nodes with nonunit U or U': {nonunit_old}/{N_old_B31}; new nodes with nonunit U: {nonunit_new}/{N_new_B31}")
    print(f"  nodes in old node set with U(lam)U'(lam) != 1 in R: {not_inverse_nodes}/{N_old_B31}")
    print(f"  min new exponent P+s over domain = {min(P for P,E in counts_PE_clear) + s1}; "
          f"min old exponents P+J0={min(P for P,E in counts_PE_clear)+J0_B31}, J0={J0_B31}")
    check(nonunit_new > 0, "expected B3-1 nonunit node evaluation")
    check(not_inverse_nodes > 0, "expected nodes with U(lam)U'(lam)!=1")

    # malformed control M2: divide new low coefficients by 9 before undoing U^s
    malformed_div_before_undo_mismatch = 0
    for i in range(K + 1):
        if R.coords_divisible_by(low_new_raw[i], 9):
            q = tuple(x % 3 for x in R.exact_div_coords(low_new_raw[i], 9))
        else:
            q = (99,) * R.m
        if q != direct_mod3[i]:
            malformed_div_before_undo_mismatch += 1
    check(malformed_div_before_undo_mismatch > 0, "malformed divide-before-undo control did not fail")
    print(f"  malformed control (divide by 9 before undoing unit): {malformed_div_before_undo_mismatch}/{K+1} coefficients wrong (expected >0)")

    # malformed control M3: undo at nodes using U'(lambda)^s instead of series inversion
    vals_bad_undo = []
    for lam in nodes_new:
        Ulam = eval_poly_power_basis(R, U0, lam)
        Up_lam = eval_poly_power_basis(R, U0_prime, lam)
        acc = R.zero
        lamE = {0: R.one, 1: lam}
        for (P, E), coeff in counts_PE_clear.items():
            if coeff % R.M == 0:
                continue
            term = R.pow(Ulam, P + s1)
            term = R.mul(term, lamE[E])
            acc = R.add(acc, R.smul(coeff, term))
        # malformed: multiply node value by U'(lam)^s before interpolation
        acc = R.mul(acc, R.pow(Up_lam, s1))
        vals_bad_undo.append(acc)
    interp_bad = interpolate(R, nodes_new, vals_bad_undo)
    low_bad = s_truncate_poly(R, interp_bad, K)
    # undo with correct series inverse and divide
    undone_bad = s_mul(R, low_bad, Ush_inv, K)
    malformed_node_undo_mismatch = 0
    for i in range(K + 1):
        if R.coords_divisible_by(undone_bad[i], 9):
            q = tuple(x % 3 for x in R.exact_div_coords(undone_bad[i], 9))
        else:
            q = (99,) * R.m
        if q != direct_mod3[i]:
            malformed_node_undo_mismatch += 1
    check(malformed_node_undo_mismatch > 0, "malformed undo-at-node control did not fail")
    print(f"  malformed control (undo at node with U'(lam)^s): {malformed_node_undo_mismatch}/{K+1} low coefficients wrong (expected >0)")

    # ------------------------------------------------------------------
    # B3-2: middle-slope signed difference, both signs k>=0 and k<0,
    #       off-support negative E cancellation; two-level cleared scalar 9.
    # ------------------------------------------------------------------
    print("\n--- B3-2: middle-slope signed difference, both slope signs, off-support cancellation ---")
    # g=1, K=2, B=5; lambda_j = B^(2j)/(4K).  Middle difference j=0:
    # H_{lambda_0}-H_{lambda_1}, indicator 2*nu >= lambda_j*(2k+1)
    # equivalently 8*K*nu >= B^(2j)*(2k+1) (all integers).
    l_dom = [-1, 0, 1]
    nu_dom = [-2, -1, 0, 1, 2]
    k_dom = [-2, -1, 0, 1]
    def T(n):
        return n * (n - 1) // 2
    dom_B32 = []
    support_B32 = []
    diff_PE_clear = {}
    direct_PE = {}
    negE_off_support = 0
    negE_off_examples = []
    for l in l_dom:
        for nu in nu_dom:
            for k in k_dom:
                E = T(l) + T(nu + 1) + nu * k
                indA = 1 if 8 * K * nu >= B ** (0) * (2 * k + 1) else 0
                indB = 1 if 8 * K * nu >= B ** 2 * (2 * k + 1) else 0
                diff = indA - indB
                # quadratic exponent polynomials
                P1 = nu * k + l
                P2 = k * k - l
                dom_B32.append((l, nu, k, E, diff, P1, P2))
                if diff != 0:
                    if E < 0:
                        check(False, f"B3-2 support has E<0 at {(l,nu,k)}")
                    support_B32.append((l, nu, k, E, diff, P1, P2))
                    keyc = (E, P1, P2)
                    diff_PE_clear[keyc] = (diff_PE_clear.get(keyc, 0) + 9 * diff) % 27
                    direct_PE[keyc] = direct_PE.get(keyc, 0) + diff
                else:
                    if E < 0:
                        negE_off_support += 1
                        if len(negE_off_examples) < 3:
                            negE_off_examples.append((l, nu, k, E, indA, indB, P1, P2))
    # Bounds over FULL domain, not just support (as required).
    l1_32 = min(x[5] for x in dom_B32); u1_32 = max(x[5] for x in dom_B32)
    l2_32 = min(x[6] for x in dom_B32); u2_32 = max(x[6] for x in dom_B32)
    E_star_B32 = max(x[3] for x in support_B32)
    s1_32 = max(0, 1 - l1_32)
    s2_32 = max(0, 1 - l2_32)
    # global C for old representation: max coordinate magnitude in quadratic forms
    # P1,P2 are bounded by C^2; choose C=3 (C^2=9 >= max |P_i|=5)
    C_B32 = 3
    J0_B32 = C_B32 * C_B32 + 1  # 10
    check(max(abs(l1_32), abs(u1_32), abs(l2_32), abs(u2_32)) <= C_B32 * C_B32, "B3-2 C bound")
    # two shifted pairs, each deg U_i = 2 = K
    N_old_B32 = 1 + E_star_B32 + K * (u1_32 + 2 * J0_B32) + K * (u2_32 + 2 * J0_B32)
    N_new_B32 = 1 + E_star_B32 + K * (u1_32 + s1_32) + K * (u2_32 + s2_32)
    paper_N_old_B32 = 1 + E_star_B32 + 3 * K * 2 * J0_B32  # r0=2
    # two units, both degree K=2, unit constant 1; U1 has nonunit evaluation at -1.
    U1 = [R.one, R.one, R.smul(3, x_el)]
    U2 = [R.one, R.add(R.one, x_el), R.smul(3, R.one)]  # 1+(1+X)t+3t^2
    U1p = s_inv(R, U1, K)
    U2p = s_inv(R, U2, K)
    check(s_mul(R, U1, U1p, K) == [R.one] + [R.zero] * K, "U1 U1'=1 mod t3")
    check(s_mul(R, U2, U2p, K) == [R.one] + [R.zero] * K, "U2 U2'=1 mod t3")
    # direct desired H_angle (clear scalar 1; two-level label factor 625 == 1 mod 3)
    S_dir_B32 = [R.zero] * (K + 1)
    for (E, P1, P2), cntdiff in direct_PE.items():
        coeff = R.from_int(cntdiff % R.M)
        term = s_pow_unit(R, U1, P1, K)
        term = s_mul(R, term, s_pow_unit(R, U2, P2, K), K)
        # multiply by t^E
        shifted = [R.zero] * (K + 1)
        for i in range(K + 1 - E):
            shifted[i + E] = term[i]
        S_dir_B32 = s_add(R, S_dir_B32, s_mul(R, shifted, [coeff] + [R.zero] * K, K))
    # direct model of cleared node sums with scalar 9 (label cleared weight sum mod27)
    # We evaluate full domain (including diff) node values directly; lambda^E with
    # negative E allowed because lambda is a unit.
    nodes_old_B32 = nodes_for(R, N_old_B32)
    nodes_new_B32 = nodes_for(R, N_new_B32)
    def eval_B32_nodes(nodes, mode):
        out = []
        for lam in nodes:
            U1l = eval_poly_power_basis(R, U1, lam)
            U2l = eval_poly_power_basis(R, U2, lam)
            U1pl = eval_poly_power_basis(R, U1p, lam)
            U2pl = eval_poly_power_basis(R, U2p, lam)
            # precompute lam^E for E range
            acc = R.zero
            for (l, nu, k, E, diff, P1, P2) in dom_B32:
                if diff == 0:
                    continue  # off-support cancellation exact (verified separately)
                lamE = R.pow(lam, E)  # lam unit; E may be >=0 on support
                if mode == "old":
                    t = R.mul(R.pow(U1l, P1 + J0_B32), R.pow(U1pl, J0_B32))
                    t = R.mul(t, R.mul(R.pow(U2l, P2 + J0_B32), R.pow(U2pl, J0_B32)))
                else:
                    t = R.mul(R.pow(U1l, P1 + s1_32), R.pow(U2l, P2 + s2_32))
                t = R.mul(t, lamE)
                acc = R.add(acc, R.smul(9 * diff, t))
            out.append(acc)
        return out
    vals_old_B32 = eval_B32_nodes(nodes_old_B32, "old")
    vals_new_B32 = eval_B32_nodes(nodes_new_B32, "new")
    # Off-support cancellation check at first few nodes: evaluate diff=0 points
    # separately on both sides; they must cancel exactly (including negative E).
    max_off_residual = R.zero
    cancel_checked_points = 0
    for lam in nodes_new_B32[:5]:
        U1l = eval_poly_power_basis(R, U1, lam)
        U2l = eval_poly_power_basis(R, U2, lam)
        sideA = R.zero
        sideB = R.zero
        for (l, nu, k, E, diff, P1, P2) in dom_B32:
            indA = 1 if 8 * K * nu >= B ** 0 * (2 * k + 1) else 0
            indB = 1 if 8 * K * nu >= B ** 2 * (2 * k + 1) else 0
            t = R.mul(R.pow(U1l, P1 + s1_32), R.pow(U2l, P2 + s2_32))
            t = R.mul(t, R.pow(lam, E))
            if indA:
                sideA = R.add(sideA, R.smul(9, t))
            if indB:
                sideB = R.add(sideB, R.smul(9, t))
            if indA == indB and E < 0:
                cancel_checked_points += 1
        # full side difference should equal support-only evaluation
        # compute support only at lam
        supp_val = R.zero
        for (l, nu, k, E, diff, P1, P2) in support_B32:
            t = R.mul(R.pow(U1l, P1 + s1_32), R.pow(U2l, P2 + s2_32))
            t = R.mul(t, R.pow(lam, E))
            supp_val = R.add(supp_val, R.smul(9 * diff, t))
        resid = R.sub(R.sub(sideA, sideB), supp_val)
        max_off_residual = R.add(max_off_residual, resid)
        check(R.is_zero(resid), "B3-2 off-support cancellation residual nonzero")
    interp_old_B32 = interpolate(R, nodes_old_B32, vals_old_B32)
    interp_new_B32 = interpolate(R, nodes_new_B32, vals_new_B32)
    low_old_B32 = s_truncate_poly(R, interp_old_B32, K)
    low_new_B32 = s_truncate_poly(R, interp_new_B32, K)
    exp_old_B32 = [R.smul(9, c) for c in S_dir_B32]
    check(all(R.eq(low_old_B32[i], exp_old_B32[i]) for i in range(K + 1)), "B3-2 old low mismatch")
    Ush_B32 = s_mul(R, s_pow_unit(R, U1, s1_32, K), s_pow_unit(R, U2, s2_32, K), K)
    Ush_inv_B32 = s_mul(R, s_pow_unit(R, U1p, s1_32, K), s_pow_unit(R, U2p, s2_32, K), K)
    check(s_mul(R, Ush_B32, Ush_inv_B32, K) == [R.one] + [R.zero] * K, "B3-2 series undo inverse")
    undone_B32 = s_mul(R, low_new_B32, Ush_inv_B32, K)
    check(all(R.eq(undone_B32[i], exp_old_B32[i]) for i in range(K + 1)), "B3-2 new undone low mismatch")
    rec_B32 = []
    div_ok_32 = True
    for i in range(K + 1):
        if not R.coords_divisible_by(undone_B32[i], 9):
            div_ok_32 = False
            rec_B32.append(tuple([-1] * R.m))
        else:
            rec_B32.append(tuple(x % 3 for x in R.exact_div_coords(undone_B32[i], 9)))
    direct_mod3_32 = [R.reduce_mod_p(c) for c in S_dir_B32]
    check(div_ok_32 and all(rec_B32[i] == direct_mod3_32[i] for i in range(K + 1)), "B3-2 recovered mod3 mismatch")
    # asymmetric-shift negative control: use s1+1 on one side only for one term?
    # Simpler faithful check: in a signed difference, if the two sides use
    # different shifts, off-support points with E<0 no longer cancel.
    # Compute at one node the residual when side A uses s1+1 for pair 1 and
    # side B uses s1; compare.
    lam0 = nodes_new_B32[0]
    U1l = eval_poly_power_basis(R, U1, lam0)
    U2l = eval_poly_power_basis(R, U2, lam0)
    sideA_shift = R.zero
    sideB_shift = R.zero
    for (l, nu, k, E, diff, P1, P2) in dom_B32:
        indA = 1 if 8 * K * nu >= B ** 0 * (2 * k + 1) else 0
        indB = 1 if 8 * K * nu >= B ** 2 * (2 * k + 1) else 0
        lamE = R.pow(lam0, E)
        if indA:
            tA = R.mul(R.pow(U1l, P1 + s1_32 + 1), R.pow(U2l, P2 + s2_32))
            sideA_shift = R.add(sideA_shift, R.mul(R.smul(9, tA), lamE))
        if indB:
            tB = R.mul(R.pow(U1l, P1 + s1_32), R.pow(U2l, P2 + s2_32))
            sideB_shift = R.add(sideB_shift, R.mul(R.smul(9, tB), lamE))
    asym_res = R.sub(sideA_shift, sideB_shift)
    # compare with correct support-only value at lam0
    correct_supp = R.zero
    for (l, nu, k, E, diff, P1, P2) in support_B32:
        t = R.mul(R.pow(U1l, P1 + s1_32), R.pow(U2l, P2 + s2_32))
        t = R.mul(t, R.pow(lam0, E))
        correct_supp = R.add(correct_supp, R.smul(9 * diff, t))
    asym_fails = not R.eq(asym_res, correct_supp)
    check(asym_fails, "asymmetric-shift negative control did not change node value")
    print(f"  domain points={len(dom_B32)}, support points={len(support_B32)}, E_*={E_star_B32}")
    print(f"  bounds P1 in [{l1_32},{u1_32}] s1={s1_32}; P2 in [{l2_32},{u2_32}] s2={s2_32}; C={C_B32}, J0={J0_B32}")
    print(f"  node counts: old tight N={N_old_B32}, paper-uniform N={paper_N_old_B32}, new N'={N_new_B32} "
          f"(ratio tight {N_new_B32/N_old_B32:.4f})")
    W_old_B32 = 3 * J0_B32 * 2
    W_new_B32 = (u1_32 + s1_32) + (u2_32 + s2_32)
    check(W_new_B32 < W_old_B32, "B3-2 W budget decrease")
    print(f"  off-support points with E<0: {negE_off_support} per node (examples {negE_off_examples[:2]}); "
          f"paired cancellation residual zero over 5 nodes ({cancel_checked_points} negative-E point-checks)")
    print(f"  Sec.8 W budget (main pairs only; E handled directly at nodes): old 3*J0*2={W_old_B32}, "
          f"new positive-max sum={W_new_B32} (ratio {W_new_B32/W_old_B32:.4f})")
    print(f"  low coeffs old/new(undone) equal 9*S_dir: old={all(R.eq(low_old_B32[i], exp_old_B32[i]) for i in range(K+1))}, "
          f"new={all(R.eq(undone_B32[i], exp_old_B32[i]) for i in range(K+1))}; recovered mod3 match={rec_B32 == direct_mod3_32}")
    print(f"  asymmetric-shift control changes node value: {asym_fails} (expected True)")

    # ------------------------------------------------------------------
    # B3-3: first-difference parity substitution / reflection
    # ------------------------------------------------------------------
    print("\n--- B3-3: parity substitution and reflection (nu=0 first difference) ---")
    # B=5; parity substitution for L=2l-1 (odd):
    #   L = v + 5*z1, v = 1 + 2*z0 - (5 mod 2)*z1 = 1 + 2*z0 - z1
    #   => L = 1 + 2*z0 + 4*z1.
    # Reflection: (z0,z1) -> (-1-z0, -z1) gives L -> -L, l -> 1-l;
    # for fixed Laurent index w_idx=5*l+k (w unchanged), sign (-1)^l flips,
    # T_l and L^2 are invariant; weight P = w_idx + L^2 is invariant.
    z0_dom = [-1, 0]
    z1_dom = [-1, 0, 1]
    w_dom = [-1, 0, 1]
    dom_B33 = []
    for z0 in z0_dom:
        for z1 in z1_dom:
            v = 1 + 2 * z0 - (5 % 2) * z1
            L = v + 5 * z1
            check(L == 1 + 2 * z0 + 4 * z1, "parity substitution L formula")
            check(L % 2 == 1, "parity substitution odd L")
            l = (L + 1) // 2
            for w_idx in w_dom:
                k = w_idx - 5 * l
                P = w_idx + L * L
                E = T(l)
                sign = -1 if (l % 2) else 1
                dom_B33.append((z0, z1, w_idx, L, l, k, P, E, sign))
    # Reflection involutions in domain
    dom_set = set((z0, z1, w) for (z0, z1, w, _, _, _, _, _, _) in dom_B33)
    refl_ok = True
    for (z0, z1, w, L, l, k, P, E, sign) in dom_B33:
        rz0, rz1 = -1 - z0, -z1
        if (rz0, rz1, w) not in dom_set:
            refl_ok = False
            continue
        # find reflected l and check
        rL = 1 + 2 * rz0 + 4 * rz1
        rl = (rL + 1) // 2
        rP = w + rL * rL
        if not (rL == -L and rl == 1 - l and T(rl) == E and rP == P):
            refl_ok = False
    check(refl_ok, "reflection involution/parity identities failed")
    check(len(dom_B33) == len(dom_set), "domain points duplicates")
    P_vals_B33 = [x[6] for x in dom_B33]
    l_bound_B33 = min(P_vals_B33); u_bound_B33 = max(P_vals_B33)
    s_B33 = max(0, 1 - l_bound_B33)
    E_star_B33 = max(x[7] for x in dom_B33)
    C_B33 = 6  # C^2=36 >= max |P|=26
    J0_B33 = C_B33 * C_B33 + 1  # 37
    check(max(abs(l_bound_B33), abs(u_bound_B33)) <= C_B33 * C_B33, "B3-3 C bound")
    N_old_B33 = 1 + E_star_B33 + K * (u_bound_B33 + 2 * J0_B33)
    N_new_B33 = 1 + E_star_B33 + K * (u_bound_B33 + s_B33)
    # U same as U0
    # Full symmetric sum must vanish identically at nodes and as polynomial.
    nodes_old_B33 = nodes_for(R, N_old_B33)
    nodes_new_B33 = nodes_for(R, N_new_B33)
    full_zero_old = True
    full_zero_new = True
    for lam in nodes_old_B33:
        Ulam = eval_poly_power_basis(R, U0, lam)
        Uplam = eval_poly_power_basis(R, U0_prime, lam)
        acc_old = R.zero
        for (z0, z1, w_idx, L, l, k, P, E, sign) in dom_B33:
            t = R.mul(R.pow(Ulam, P + J0_B33), R.pow(Uplam, J0_B33))
            t = R.mul(t, R.pow(lam, E))
            acc_old = R.add(acc_old, R.smul(9 * sign, t))
        if not R.is_zero(acc_old):
            full_zero_old = False
            break
    check(full_zero_old, "full reflected old sum should vanish")
    for lam in nodes_new_B33:
        Ulam = eval_poly_power_basis(R, U0, lam)
        acc_new = R.zero
        for (z0, z1, w_idx, L, l, k, P, E, sign) in dom_B33:
            t = R.pow(Ulam, P + s_B33)
            t = R.mul(t, R.pow(lam, E))
            acc_new = R.add(acc_new, R.smul(9 * sign, t))
        if not R.is_zero(acc_new):
            full_zero_new = False
            break
    check(full_zero_new, "full reflected new sum should vanish")
    # Unpaired finite remainder: l=-j<=0 and 0 <= k < B*(2j+1), where k=w-5l.
    unpaired = []
    for item in dom_B33:
        (z0, z1, w_idx, L, l, k, P, E, sign) = item
        if l <= 0:
            j = -l
            if 0 <= k < B * (2 * j + 1):
                unpaired.append(item)
    check(len(unpaired) > 0 and len(unpaired) < len(dom_B33), "unpaired region size")
    # direct unpaired polynomial (weight 1) and cleared node sums (weight 9)
    S_dir_B33 = [R.zero] * (K + 1)
    for (z0, z1, w_idx, L, l, k, P, E, sign) in unpaired:
        term = s_mul(R, s_pow_unit(R, U0, P, K), [R.one] + [R.zero] * K, K)
        if sign == -1:
            term = [R.neg(c) for c in term]
        # multiply by t^E
        shifted = [R.zero] * (K + 1)
        for i in range(K + 1 - E):
            shifted[i + E] = term[i]
        S_dir_B33 = s_add(R, S_dir_B33, shifted)
    def eval_B33_nodes(nodes, mode):
        out = []
        for lam in nodes:
            Ulam = eval_poly_power_basis(R, U0, lam)
            Uplam = eval_poly_power_basis(R, U0_prime, lam)
            acc = R.zero
            for (z0, z1, w_idx, L, l, k, P, E, sign) in unpaired:
                if mode == "old":
                    t = R.mul(R.pow(Ulam, P + J0_B33), R.pow(Uplam, J0_B33))
                else:
                    t = R.pow(Ulam, P + s_B33)
                t = R.mul(t, R.pow(lam, E))
                acc = R.add(acc, R.smul(9 * sign, t))
            out.append(acc)
        return out
    vals_old_B33 = eval_B33_nodes(nodes_old_B33, "old")
    vals_new_B33 = eval_B33_nodes(nodes_new_B33, "new")
    interp_old_B33 = interpolate(R, nodes_old_B33, vals_old_B33)
    interp_new_B33 = interpolate(R, nodes_new_B33, vals_new_B33)
    low_old_B33 = s_truncate_poly(R, interp_old_B33, K)
    low_new_B33 = s_truncate_poly(R, interp_new_B33, K)
    exp_old_B33 = [R.smul(9, c) for c in S_dir_B33]
    check(all(R.eq(low_old_B33[i], exp_old_B33[i]) for i in range(K + 1)), "B3-3 old low mismatch")
    Ush_inv_B33 = s_pow_unit(R, U0_prime, s_B33, K)
    undone_B33 = s_mul(R, low_new_B33, Ush_inv_B33, K)
    check(all(R.eq(undone_B33[i], exp_old_B33[i]) for i in range(K + 1)), "B3-3 new undone low mismatch")
    rec_B33 = []
    div_ok_33 = True
    for i in range(K + 1):
        if not R.coords_divisible_by(undone_B33[i], 9):
            div_ok_33 = False
            rec_B33.append(tuple([-1] * R.m))
        else:
            rec_B33.append(tuple(x % 3 for x in R.exact_div_coords(undone_B33[i], 9)))
    direct_mod3_33 = [R.reduce_mod_p(c) for c in S_dir_B33]
    check(div_ok_33 and all(rec_B33[i] == direct_mod3_33[i] for i in range(K + 1)), "B3-3 recovered mod3 mismatch")
    print(f"  parity domain points={len(dom_B33)}; unpaired remainder points={len(unpaired)}; "
          f"P in [{l_bound_B33},{u_bound_B33}], s={s_B33}, E_*={E_star_B33}, J0={J0_B33}")
    print(f"  node counts: old N={N_old_B33}, new N'={N_new_B33} (ratio {N_new_B33/N_old_B33:.4f})")
    W_old_B33 = 3 * J0_B33
    W_new_B33 = u_bound_B33 + s_B33
    check(W_new_B33 < W_old_B33, "B3-3 W budget decrease")
    print(f"  full symmetric reflected sum vanishes: old={full_zero_old}, new={full_zero_new}")
    print(f"  unpaired low coeffs match 9*S_dir: old={all(R.eq(low_old_B33[i], exp_old_B33[i]) for i in range(K+1))}, "
          f"new={all(R.eq(undone_B33[i], exp_old_B33[i]) for i in range(K+1))}; recovered mod3 match={rec_B33 == direct_mod3_33}")
    print(f"  Sec.8 W budget (main pair only): old 3*J0={W_old_B33}, new positive-max sum={W_new_B33} "
          f"(ratio {W_new_B33/W_old_B33:.4f})")

    # ------------------------------------------------------------------
    # Malformed early-division control M1: Example 7.1 node-level division
    # ------------------------------------------------------------------
    print("\n--- Malformed early-division negative control (Example 7.1) ---")
    R9 = Ring(3, 1, 1, [0])  # Z/9Z
    # polynomial 3 + t^(K+1) with K=2 has low coefficients (3,0,0) divisible by 3
    K9 = 2
    poly9 = [R9.from_int(3)] + [R9.zero] * (K9 + 1)  # degrees 0..K+1
    poly9[K9 + 1] = R9.one
    low9 = poly9[:K9 + 1]
    low_div_ok = all(R9.coords_divisible_by(c, 3) for c in low9)
    node_val_at_1 = eval_poly_power_basis(R9, poly9, R9.one)  # 4 mod 9
    node_div_ok = R9.coords_divisible_by(node_val_at_1, 3)
    check(low_div_ok, "Example 7.1 low coefficients should be divisible by 3")
    check(not node_div_ok, "Example 7.1 node value at 1 should NOT be divisible by 3")
    # If one tries to divide the node value by 3 anyway, it is undefined;
    # trying floor(4/3)=1 mod 3 gives 1 instead of correct recovery from low coeffs.
    correct_low_scalar = (low9[0][0] // 3) % 3  # 1
    if node_val_at_1[0] % 3 == 0:
        wrong_scalar = (node_val_at_1[0] // 3) % 3
    else:
        wrong_scalar = None
    print(f"  Z/9Z, K={K9}, P(t)=3+t^{{K+1}}: low coeffs divisible by 3: {low_div_ok}; "
          f"node value at 1 = {node_val_at_1[0]} (divisible by 3: {node_div_ok})")
    print(f"  early node-value division is undefined/nonintegral (correct recovered low scalar {correct_low_scalar}, "
          f"node quotient would be invalid={wrong_scalar is None})")
    check(wrong_scalar is None, "malformed early node division should be invalid")
    return {
        "B31": (N_old_B31, N_new_B31), "B32": (N_old_B32, paper_N_old_B32, N_new_B32),
        "B33": (N_old_B33, N_new_B33),
        "malformed_div_before_undo_mismatch": malformed_div_before_undo_mismatch,
        "malformed_node_undo_mismatch": malformed_node_undo_mismatch,
    }


# ---------------------------------------------------------------------------
# TEST (c): coordinate-bound edge cases over GR(17^2,2)
# ---------------------------------------------------------------------------

def test_c_edges():
    section("TEST (c): coordinate-bound edge cases, old/new node counts, exact low coefficients")
    # GR(17^2,2): p=17, e=1, M=289, irreducible X^2-3 over F_17 (3 nonresidue).
    # Build via make_ring deterministic irreducible; verify f mod17 = X^2-3 or
    # any irreducible quadratic; 288 available nodes.
    R, f3 = make_ring(17, 1, 2)
    print(f"  ring: (Z/289Z)[X]/(f~), m=2, f mod 17 = {f3}")
    check(R.M == 289 and R.p == 17 and R.e == 1, "edge ring params")
    K = 2
    x_el = tuple([0, 1])
    # Three fixed degree-2 unit series; U_bad has a nonunit at lambda=-1 node
    # (residue 16); all have constant term 1.
    U_a = [R.one, R.one, R.one]
    U_b = [R.one, R.add(R.one, x_el), R.one]
    U_c = [R.one, R.one, R.smul(17, R.one)]  # 1+t+17 t^2; at -1 gives 17 (nonunit)
    U_a_p = s_inv(R, U_a, K)
    U_b_p = s_inv(R, U_b, K)
    U_c_p = s_inv(R, U_c, K)
    for U, Up, nm in ((U_a, U_a_p, "a"), (U_b, U_b_p, "b"), (U_c, U_c_p, "c")):
        check(s_mul(R, U, Up, K) == [R.one] + [R.zero] * K, f"U_{nm} U_{nm}'=1 mod t3")

    # Define cases. Each case: name, list of variables/domain points, factors,
    # P functions, E function, weight function, C (so C^2 >= max |P_i|), D_w info.
    cases = []

    # Case 1: l=-2, u=3, P(z)=z, z in {-2..3}, E(z)=z^2, U=U_a, C=2,J0=5
    dom1 = [(-2,), (-1,), (0,), (1,), (2,), (3,)]
    cases.append({
        "name": "l=-2,u=3,s=3; negative lower bound",
        "dom": dom1,
        "factors": [(U_a, U_a_p)],
        "P": [lambda z: z[0]],
        "E": lambda z: z[0] * z[0],
        "weight": lambda z: 1,
        "C": 2,
    })
    # Case 2: l=0, u=4, P(z)=z, z in {0..4}, E=0, U=U_b, C=2,J0=5
    dom2 = [(z,) for z in range(5)]
    cases.append({
        "name": "l=0,u=4,s=1; zero lower bound (P=0 occurs)",
        "dom": dom2,
        "factors": [(U_b, U_b_p)],
        "P": [lambda z: z[0]],
        "E": lambda z: 0,
        "weight": lambda z: 1,
        "C": 2,
    })
    # Case 3: l=1, u=4, P(z)=z+1, z in {0..3}, E=0, U=U_c, C=2,J0=5
    dom3 = [(z,) for z in range(4)]
    cases.append({
        "name": "l=1,u=4,s=0; no shift needed",
        "dom": dom3,
        "factors": [(U_c, U_c_p)],
        "P": [lambda z: z[0] + 1],
        "E": lambda z: 0,
        "weight": lambda z: 1,
        "C": 2,
    })
    # Case 4: l=-5, u=-1, P(z)=z-5, z in {0..4}, E=0, U=U_a, C=3,J0=10
    dom4 = [(z,) for z in range(5)]
    cases.append({
        "name": "l=-5,u=-1,s=6; all exponents negative originally",
        "dom": dom4,
        "factors": [(U_a, U_a_p)],
        "P": [lambda z: z[0] - 5],
        "E": lambda z: 0,
        "weight": lambda z: 1,
        "C": 3,
    })
    # Case 5: two factors, z=(z1,z2) in {-1,0,1}^2; P1=z1, P2=z2^2, E=z1^2
    # bounds P1 [-1,1] s1=2; P2 [0,1] s2=1; C=1,J0=2; U1=U_c, U2=U_b
    dom5 = [(z1, z2) for z1 in (-1, 0, 1) for z2 in (-1, 0, 1)]
    cases.append({
        "name": "two factors P1=z1, P2=z2^2; cross bounds",
        "dom": dom5,
        "factors": [(U_c, U_c_p), (U_b, U_b_p)],
        "P": [lambda z: z[0], lambda z: z[1] * z[1]],
        "E": lambda z: z[0] * z[0],
        "weight": lambda z: 1,
        "C": 1,
    })
    # Case 6: p=17 division case: l=-1,u=2, P(z)=z for z in {-1,0,1,2},
    # E=0, weights 17 (D_w=17, p=17, e=1, D'=1), U=U_b, C=2,J0=5
    dom6 = [(-1,), (0,), (1,), (2,)]
    cases.append({
        "name": "weights 17: exact division by p^e=17 after undo",
        "dom": dom6,
        "factors": [(U_b, U_b_p)],
        "P": [lambda z: z[0]],
        "E": lambda z: 0,
        "weight": lambda z: 17,
        "C": 2,
    })

    results = []
    total_coeff_checks = 0
    for ci, case in enumerate(cases, 1):
        dom = case["dom"]
        factors = case["factors"]
        Pfuncs = case["P"]
        Efunc = case["E"]
        Wfunc = case["weight"]
        C = case["C"]
        J0 = C * C + 1
        # collect P values and bounds over full domain
        Pvals = [[Pfunc(z) for z in dom] for Pfunc in Pfuncs]
        bounds = [(min(pv), max(pv)) for pv in Pvals]
        for (l, u) in bounds:
            check(-C * C <= l and u <= C * C, f"case {ci}: C bound violated")
        s_list = [max(0, 1 - l) for (l, u) in bounds]
        pows_new = [[Pfuncs[k](z) + s_list[k] for z in dom] for k in range(len(factors))]
        # strict positivity check over whole domain
        positive_ok = all(all(x >= 1 for x in row) for row in pows_new)
        check(positive_ok, f"case {ci}: new exponents not strictly positive")
        E_vals = [Efunc(z) for z in dom]
        check(all(e >= 0 for e in E_vals), f"case {ci}: E<0 on non-signed domain")
        E_star = max(E_vals) if E_vals else 0
        # degree bound: use formal deg(U_i) <= K; check actual max degree maybe
        N_old = 1 + E_star + sum(K * (u + 2 * J0) for (l, u) in bounds)
        N_new = 1 + E_star + sum(K * (u + s) for (l, u), s in zip(bounds, s_list))
        paper_N_old = 1 + E_star + 3 * K * len(factors) * J0
        # Build exact ordinary polynomials H_old and H_new in R[t].
        H_new_poly = []
        H_old_poly = []
        for zi, z in enumerate(dom):
            w = Wfunc(z)
            E = Efunc(z)
            # new term: w * t^E * prod U_i(t)^{P_i+s_i}
            term_new = [R.from_int(w % R.M)]
            for k, (U, Up) in enumerate(factors):
                pw = poly_pow_full(R, U, Pfuncs[k](z) + s_list[k])
                term_new = poly_mul_full(R, term_new, pw)
            if E > 0:
                pad = [R.zero] * E + term_new
                term_new = pad
            H_new_poly = poly_add_full(R, H_new_poly, term_new)
            # old term: w * t^E * prod U_i^{P_i+J0} (U_i')^{J0}
            term_old = [R.from_int(w % R.M)]
            for k, (U, Up) in enumerate(factors):
                pw = poly_mul_full(R, poly_pow_full(R, U, Pfuncs[k](z) + J0), poly_pow_full(R, Up, J0))
                term_old = poly_mul_full(R, term_old, pw)
            if E > 0:
                term_old = [R.zero] * E + term_old
            H_old_poly = poly_add_full(R, H_old_poly, term_old)
        d_new = len(H_new_poly) - 1 if H_new_poly else -1
        d_old = len(H_old_poly) - 1 if H_old_poly else -1
        check(d_new < N_new, f"case {ci}: deg H_new {d_new} >= N_new {N_new}")
        check(d_old < N_old, f"case {ci}: deg H_old {d_old} >= N_old {N_old}")
        # direct truncated desired (uncleared) series H_can = sum t^E prod U_i^{P_i}
        # (unit cleared weight); cleared weight D_w is applied separately.
        S_ref = [R.zero] * (K + 1)
        for z in dom:
            E = Efunc(z)
            term = [R.one] + [R.zero] * K
            for k, (U, Up) in enumerate(factors):
                term = s_mul(R, term, s_pow_unit(R, U, Pfuncs[k](z), K), K)
            # multiply by t^E (E>=0)
            shifted = [R.zero] * (K + 1)
            for i in range(K + 1 - E):
                shifted[i + E] = term[i]
            S_ref = s_add(R, S_ref, shifted)
        # node values direct sums (independent of H poly construction)
        nodes_old = nodes_for(R, N_old)
        nodes_new = nodes_for(R, N_new)
        def eval_nodes(nodes, mode):
            vals = []
            for lam in nodes:
                acc = R.zero
                Uvals = [eval_poly_power_basis(R, U, lam) for U, Up in factors]
                Upvals = [eval_poly_power_basis(R, Up, lam) for U, Up in factors]
                for z in dom:
                    w = Wfunc(z)
                    E = Efunc(z)
                    t = [R.one][0] if False else R.from_int(w % R.M)
                    for k in range(len(factors)):
                        P = Pfuncs[k](z)
                        if mode == "old":
                            t = R.mul(t, R.mul(R.pow(Uvals[k], P + J0), R.pow(Upvals[k], J0)))
                        else:
                            t = R.mul(t, R.pow(Uvals[k], P + s_list[k]))
                    t = R.mul(t, R.pow(lam, E))
                    acc = R.add(acc, t)
                vals.append(acc)
            return vals
        vals_old = eval_nodes(nodes_old, "old")
        vals_new = eval_nodes(nodes_new, "new")
        interp_old = interpolate(R, nodes_old, vals_old)
        interp_new = interpolate(R, nodes_new, vals_new)
        # compare full interpolated polynomial with H_old/H_new (pad)
        full_old_ok = True
        for i in range(N_old):
            expected = H_old_poly[i] if i < len(H_old_poly) else R.zero
            if not R.eq(interp_old[i], expected):
                full_old_ok = False
                break
        full_new_ok = True
        for i in range(N_new):
            expected = H_new_poly[i] if i < len(H_new_poly) else R.zero
            if not R.eq(interp_new[i], expected):
                full_new_ok = False
                break
        check(full_old_ok, f"case {ci}: old interpolation != H_old polynomial")
        check(full_new_ok, f"case {ci}: new interpolation != H_new polynomial")
        low_old = s_truncate_poly(R, interp_old, K)
        low_new = s_truncate_poly(R, interp_new, K)
        D_w = Wfunc(dom[0])  # constant weight in our cases (1 or 17)
        # desired cleared sum = D_w * S_ref (since weights constant; check weights all equal)
        check(all(Wfunc(z) == D_w for z in dom), f"case {ci}: weights not constant")
        exp_cleared = [R.smul(D_w, c) for c in S_ref]
        check(all(R.eq(low_old[i], exp_cleared[i]) for i in range(K + 1)), f"case {ci}: old low != D_w*S_ref")
        Ush = [R.one] + [R.zero] * K
        for k, (U, Up) in enumerate(factors):
            Ush = s_mul(R, Ush, s_pow_unit(R, U, s_list[k], K), K)
        Ush_inv = s_inv(R, Ush, K)
        undone = s_mul(R, low_new, Ush_inv, K)
        check(all(R.eq(undone[i], exp_cleared[i]) for i in range(K + 1)), f"case {ci}: new undone low != D_w*S_ref")
        # extraction mod p
        p = R.p
        e = R.e
        pe = p ** e
        Dprime = D_w // pe if D_w % pe == 0 else None
        # for D_w=1: e=0 conceptually; pe=1,Dprime=1
        if D_w == 1:
            pe = 1
            Dprime = 1
        check(D_w % pe == 0, f"case {ci}: D_w not divisible by pe")
        Dp_inv = pow(Dprime % p, p - 2, p) if p > 2 else 1
        rec = []
        div_ok = True
        for i in range(K + 1):
            if not R.coords_divisible_by(undone[i], pe):
                div_ok = False
                rec.append(tuple([-1] * R.m))
                continue
            q = R.exact_div_coords(undone[i], pe)
            q = tuple((x % p) * Dp_inv % p for x in q)
            rec.append(q)
        direct_modp = [R.reduce_mod_p(c) for c in S_ref]
        # direct_modp times Dprime^{-1}? We want H_can = S_ref? Wait cleared = D_w H_can;
        # D_w = p^e D', so after divide p^e and multiply D'^{-1}, result = H_can mod p = S_ref mod p.
        check(div_ok and all(rec[i] == direct_modp[i] for i in range(K + 1)), f"case {ci}: recovered mod p mismatch")
        coeff_checks_case = (K + 1) * 2  # low old + new vs ref (plus recovered)
        total_coeff_checks += (K + 1) * 3
        # node stats
        nonunit_old, zero_old = nonunit_node_count(R, [U for U, Up in factors] + [Up for U, Up in factors], nodes_old)
        nonunit_new, zero_new = nonunit_node_count(R, [U for U, Up in factors], nodes_new)
        # count nodes where some U(lam)U'(lam)!=1
        notinv = 0
        for lam in nodes_old:
            bad = False
            for U, Up in factors:
                if not R.eq(R.mul(eval_poly_power_basis(R, U, lam), eval_poly_power_basis(R, Up, lam)), R.one):
                    bad = True
            if bad:
                notinv += 1
        results.append({
            "name": case["name"], "bounds": bounds, "s": s_list,
            "E_star": E_star, "J0": J0, "C": C,
            "N_old": N_old, "paper_N_old": paper_N_old, "N_new": N_new,
            "d_old": d_old, "d_new": d_new,
            "full_old_ok": full_old_ok, "full_new_ok": full_new_ok,
            "nonunit_old": nonunit_old, "nonunit_new": nonunit_new,
            "notinv": notinv, "D_w": D_w, "positive_ok": positive_ok,
        })
        print(f"  Case {ci}: {case['name']}")
        print(f"    bounds P_i in {bounds}; s_i={s_list}; J0={J0}, C={C}, E_*={E_star}; "
              f"N_old={N_old} (paper 3J0 bound {paper_N_old}), N_new={N_new}; "
              f"degrees H_old={d_old}, H_new={d_new}")
        print(f"    positivity min(P+s)>=1: {positive_ok}; exact full poly interp: old={full_old_ok}, new={full_new_ok}; "
              f"low vs direct: old={all(R.eq(low_old[i], exp_cleared[i]) for i in range(K+1))}, "
              f"new(undone)={all(R.eq(undone[i], exp_cleared[i]) for i in range(K+1))}, "
              f"recovered mod {p} = {rec == direct_modp}; nonunit nodes old/new={nonunit_old}/{nonunit_new}; "
              f"nodes U*U'!=1: {notinv}/{N_old}")
    print(f"  Total coefficient equality checks in edge suite (incl. recovery): {total_coeff_checks}")

    # ------------------------------------------------------------------
    # Extra negative controls:
    # (i) divide new low coeffs by p before undoing U^s in case 2/6;
    #     for case 6 D_w=17; for case 2 D_w=1 no division; use case 6.
    # (ii) undo at nodes using U'(lam)^s, full polynomial check fails.
    # ------------------------------------------------------------------
    # Case 6 malformed: divide low_new by 17 before undo (results differ from
    # desired H_can mod17 because U^s != 1 mod t^3).
    case6 = cases[5]
    # recompute quickly using stored setup? Use loop helper:
    # let's just construct U_b, s=1 for P=z with z in {-1,0,1,2}; s=max(0,1-(-1))=2
    U_b, U_b_p = cases[1]["factors"][0]
    s_mal = 2
    dom_mal = [(-1,), (0,), (1,), (2,)]
    N_mal = 1 + K * (2 + s_mal)
    nodes_mal = nodes_for(R, N_mal)
    vals_mal = []
    for lam in nodes_mal:
        Ulam = eval_poly_power_basis(R, U_b, lam)
        acc = R.zero
        for (z,) in dom_mal:
            acc = R.add(acc, R.smul(17, R.pow(Ulam, z + s_mal)))
        vals_mal.append(acc)
    interp_mal = interpolate(R, nodes_mal, vals_mal)
    low_mal = s_truncate_poly(R, interp_mal, K)
    S_mal = [R.zero] * (K + 1)
    for (z,) in dom_mal:
        S_mal = s_add(R, S_mal, s_pow_unit(R, U_b, z, K))
    direct_mal_mod17 = [R.reduce_mod_p(c) for c in S_mal]
    mal_mismatch = 0
    for i in range(K + 1):
        # malformed: divide low_mal by 17, reduce mod17, without undo
        q = tuple(x % 17 for x in R.exact_div_coords(low_mal[i], 17)) if R.coords_divisible_by(low_mal[i], 17) else (99,) * R.m
        if q != direct_mal_mod17[i]:
            mal_mismatch += 1
    check(mal_mismatch > 0, "edge malformed divide-before-undo control did not fail")
    print(f"  Malformed control (case 6 style, divide by 17 before undo): {mal_mismatch}/{K+1} coefficients wrong (expected >0)")

    # undo-at-node polynomial control on case 1: multiply H_new node values by U'(lam)^s
    # and interpolate; should not recover H_new polynomial in general.
    U_a, U_a_p = cases[0]["factors"][0]
    s_case1 = 3
    N_new_case1 = results[0]["N_new"]
    nodes_case1 = nodes_for(R, N_new_case1)
    dom_case1 = cases[0]["dom"]
    vals_bad = []
    for lam in nodes_case1:
        Ulam = eval_poly_power_basis(R, U_a, lam)
        Uplam = eval_poly_power_basis(R, U_a_p, lam)
        acc = R.zero
        for (z,) in dom_case1:
            E = z * z
            term = R.mul(R.pow(Ulam, z + s_case1), R.pow(lam, E))
            acc = R.add(acc, term)
        acc = R.mul(acc, R.pow(Uplam, s_case1))
        vals_bad.append(acc)
    interp_bad = interpolate(R, nodes_case1, bad_vals := vals_bad)
    # Compare truncated low coefficients after applying nothing else (or after
    # series inverse) to direct; count mismatch before undo? The malformed
    # method already multiplied by U'(lam)^s; then interpolate and take low;
    # dividing by nothing gives wrong.  Compare with true new low coeffs.
    # Compute true new low coeffs via H_new polynomial from result? Rebuild direct:
    S_new_ref = [R.zero] * (K + 1)
    for (z,) in dom_case1:
        E = z * z
        term = s_pow_unit(R, U_a, z + s_case1, K)
        shifted = [R.zero] * (K + 1)
        for i in range(K + 1 - E):
            shifted[i + E] = term[i]
        S_new_ref = s_add(R, S_new_ref, shifted)
    bad_low = s_truncate_poly(R, interp_bad, K)
    bad_low_mismatch = sum(1 for i in range(K + 1) if not R.eq(bad_low[i], S_new_ref[i]))
    check(bad_low_mismatch > 0, "edge malformed undo-at-node control did not fail")
    print(f"  Malformed control (undo at node with U'(lam)^s, edge case 1): {bad_low_mismatch}/{K+1} low coeffs wrong (expected >0)")
    return results


# ---------------------------------------------------------------------------
# Accounting: real-group floor, E_* dominance, W budget, five-digit check
# ---------------------------------------------------------------------------

def test_accounting():
    section("ACCOUNTING: secp256k1-floor node counts, E_* dominance, W, five-digit check")
    # Parameters from REVIEW_SECP256K1_COST_AUDIT / paper (4.1)
    n = 259
    a = ceil(n ** 0.5)
    # exact integer ceil sqrt(n)
    a = isqrt(n)
    if a * a < n:
        a += 1
    ceil_log2_n = (n - 1).bit_length()
    # d = ceil(sqrt(12*n/ceil_log2_n))
    d = 0
    # find smallest d with d^2 * ceil_log2_n >= 12*n
    while d * d * ceil_log2_n < 12 * n:
        d += 1
    g = (a + d - 1) // d
    A_rad = 2 ** ((n + 2 * a - 1) // (2 * a))
    B = A_rad * A_rad + 1
    Y = B ** g
    print(f"  parameters: n={n}, a={a}, d={d}, g={g}, A_rad={A_rad}, B={B}, Y={Y}")
    check((a, d, g, A_rad, B) == (17, 19, 1, 256, 65537), "secp256k1 parameters")
    b_digit = 65521
    L = 16384
    K0 = 128 * 15 * 15 * ((b_digit * L) ** 2 + 1)
    C0 = K0 // (2 * B * B)
    J0 = C0 * C0 + 1
    r0 = 1
    print(f"  K0={K0} (~2^{log2(K0):.6f})")
    print(f"  C0=floor(K0/(2B^2))={C0} (~2^{log2(C0):.6f}); J0=C0^2+1={J0} (~2^{log2(J0):.6f})")
    # Old paper bound and new uniform bound for pair addend; exact tight old
    pair_old_paper = 3 * K0 * r0 * J0
    pair_old_tight = K0 * r0 * ( (J0 - 1) + 2 * J0 )  # u=C0^2=J0-1
    pair_new_uniform = K0 * r0 * ((J0 - 1) + J0)       # u + s, s=J0
    pair_new_alt = K0 * r0 * (2 * J0 + 1)             # if |P|<=J0
    print(f"  pair addend old paper 3*K0*r0*J0 = {pair_old_paper} (~2^{log2(pair_old_paper):.6f})")
    print(f"  pair addend old tight            = {pair_old_tight} (~2^{log2(pair_old_tight):.6f})")
    print(f"  pair addend new uniform (2J0-1)  = {pair_new_uniform} (~2^{log2(pair_new_uniform):.6f})")
    print(f"  ratio new/old(paper) = {pair_new_uniform/pair_old_paper:.6f}; new/old(tight) = {pair_new_uniform/pair_old_tight:.6f}")
    # E_* upper bound from level counts in paper 6.2 (g=1)
    # |l| <= 1 + sqrt(2K), |nu| <= B^{j+1}/2 (j=0), |k| <= 1 + 2K/B^j
    lmax = 1 + isqrt(2 * K0) + 1  # safe integer upper bound
    T_lmax = lmax * (lmax - 1) // 2
    numax = B // 2  # |nu| <= B/2; integer
    # conservative integer ceil of B/2 = (B+1)//2
    numax = (B + 1) // 2
    kmax = 1 + 2 * K0 // (B ** 0) + 1
    T_numax1 = (numax + 1) * numax // 2
    E_star_middle = T_lmax + T_numax1 + numax * kmax
    # last difference j=g=1: |k|<=1+2K/Y, |nu|<=sqrt(2K)
    kmax_last = 1 + 2 * K0 // Y + 1
    numax_last = isqrt(2 * K0) + 1
    E_star_last = T_lmax + (numax_last + 1) * numax_last // 2 + numax_last * kmax_last
    E_star_first = T_lmax
    E_star = max(E_star_middle, E_star_last, E_star_first)
    print(f"  E_* conservative upper bound (level counts, g=1): {E_star} (~2^{log2(E_star):.6f})")
    print(f"    components: T_lmax~2^{log2(max(1,T_lmax)):.3f}, middle nu*k~2^{log2(numax*kmax):.3f}, "
          f"last term~2^{log2(E_star_last):.3f}")
    ratio_E_old = E_star / pair_old_paper
    ratio_E_new = E_star / pair_new_uniform
    print(f"  E_* / old pair addend = {ratio_E_old:.3e} (~2^{log2(ratio_E_old):.2f}); "
          f"E_* / new pair addend = {ratio_E_new:.3e} (~2^{log2(ratio_E_new):.2f})")
    check(E_star < pair_new_uniform, "on secp256k1 floor, pair addend should dominate E_*")
    # W budget: W_old = 3 J0 r including E pairs; W_new from positive maxima <= (2J0-1) r
    r_pairs = r0  # one pair as floor witness; E pairs omitted/added separately
    W_old = 3 * J0 * r_pairs
    W_new = (2 * J0 - 1) * r_pairs
    print(f"  W budget for r=1: W_old<=3J0={W_old} (~2^{log2(W_old):.6f}), "
          f"W_new<=(2J0-1)={W_new} (~2^{log2(W_new):.6f}), ratio={W_new/W_old:.6f}")
    N_min_old = 1 + E_star + pair_old_paper
    N_min_new = 1 + E_star + pair_new_uniform
    log2Y2 = 2 * log2(Y)
    print(f"  N_min old=1+E_*+pair_old ~2^{log2(N_min_old):.6f}; "
          f"N_min new ~2^{log2(N_min_new):.6f} "
          f"(bits saved {log2(N_min_old/N_min_new):.6f})")
    print(f"  N_min/Y^2 logs: old={log2(N_min_old)-log2Y2:.6f} (review threshold >128 by ~0.024); "
          f"new={log2(N_min_new)-log2Y2:.6f} (<128; threshold not preserved under repricing)")
    check(log2(N_min_old) - log2Y2 > 128, "old floor should exceed 2^128 * Y^2")
    check(log2(N_min_new) - log2Y2 < 128, "new uniform bound should drop below 2^128 * Y^2")
    # condition E_* dominates pair addend ~ B^5/K^2 (for C~K/(2B^2), E~B K)
    print("  scaling check: pair ~ K*C0^2 ~ K^3/B^4; E_* ~ B*K; ratio E_*/pair ~ B^5/K^2; "
          "pair dominates at secp256k1 floor.")

    # Five-digit node-count sanity check
    print("\n  Five-digit node-count sanity check (degree/formula only, not 10k-point interpolation):")
    # choose K=1, U=1+t in a small ring, single factor, domain exponents
    # P in {-8,9990}: l=-8,u=9990,s=9; E_*=0; deg U=1 => N'=1+0+1*(9990+9)=10000.
    l_e, u_e = -8, 9990
    s_e = max(0, 1 - l_e)
    N_new_5 = 1 + 1 * (u_e + s_e)
    # choose C=100 (C^2=10000 >= 9990), J0=10001; old N=1+1*(u+2J0)=1+9990+20002=29993.
    C_e = 100
    J0_e = C_e * C_e + 1
    N_old_5 = 1 + 1 * (u_e + 2 * J0_e)
    # Verify actual degree for H(t)=sum_{z} t^{P(z)+s} with P values {-8, 9990}
    # over Z: max exponent = 9990+9=9999 -> degree 9999; N'=10000.
    deg_actual = max(l_e + s_e, u_e + s_e)  # with U=1+t, deg of U^e = e
    check(N_new_5 == 10000, "five-digit N' should equal 10000")
    check(deg_actual == 9999 and deg_actual < N_new_5, "five-digit degree bound tight")
    print(f"    l={l_e},u={u_e},s={s_e}, deg U=1, E_*=0 => N'={N_new_5} (five digits), "
          f"actual degree={deg_actual}; old N={N_old_5} (five digits), ratio={N_new_5/N_old_5:.4f}")
    print(f"    check N'=10000: {N_new_5 == 10000}; degree 9999<N': {deg_actual < N_new_5}")


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    t0 = time.time()
    print("codex9_interpolation_check.py -- Assignment A.1 independent exact checks")
    print("All arithmetic exact; toy checks only, not a formal proof of the paper.")
    res_a = test_a_289()
    res_b = test_b_char3()
    res_c = test_c_edges()
    test_accounting()
    dt = time.time() - t0
    section("SUMMARY")
    print(f"Total check() assertions passed: {ASSERT_PASS}; failed: {ASSERT_FAIL}")
    print(f"Elapsed seconds: {dt:.3f}")
    if FAIL_MESSAGES:
        print("Failure messages:")
        for m in FAIL_MESSAGES[:20]:
            print("  -", m)
        sys.exit(1)
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
