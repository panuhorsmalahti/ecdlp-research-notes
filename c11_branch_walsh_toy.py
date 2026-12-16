#!/usr/bin/env python3
"""
c11_branch_walsh_toy.py

Exact Walsh-support experiment for Zhang branch functions H(eps), eps in {+1,-1}^s.

The script computes genuine algebraic branch values on the Tate family
    Y^2 + X Y = X^3 + A4(t) X + A6(t),
using the exact integral theta formulas of zhang_tex/tate.tex (eqs. tatenet,
tatequot).  For branch eps we take Tate parameters U_j = u_j^{eps_j}, constant
in t; then X(U_j,t) depends only on eps_j up to U <-> U^{-1}, and
Y(U_j^{-1},t) = -X(U_j,t) - Y(U_j,t).  Thus eps -> -eps is simultaneous
elliptic negation, and W_v, C_{b,v} are exact net/quotient values of actual
points on the Tate family in F_p[[t]]/(t^{M+1}).  All arithmetic is exact over
F_p[[t]]/(t^{M+1}); the Walsh transform over F_p is exact (p odd).

Also computes sparse synthetic factor-graph / degree-truncated controls and
measures support sizes at every truncation t^0..t^m.

Deterministic, standard library only.  No O(n^(1/3)), ECDLP or leading-constant
claim is made: this is an exact finite experiment on s=2..8.
"""

import sys
import time
import math
from collections import defaultdict

START = time.perf_counter()

# ---------------------------------------------------------------------------
# Field and power-series arithmetic over F_p[[t]]/(t^{L}), L = M+1
# ---------------------------------------------------------------------------

def factorize(n):
    fs = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            fs.append(d)
            while n % d == 0:
                n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        fs.append(n)
    return fs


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


def primitive_root(p):
    fs = factorize(p - 1)
    g = 2
    while True:
        if all(pow(g, (p - 1) // q, p) != 1 for q in fs):
            return g
        g += 1


class SeriesRing:
    __slots__ = ("p", "L")

    def __init__(self, p, L):
        self.p = p
        self.L = L

    def zero(self):
        return [0] * self.L

    def one(self):
        z = [0] * self.L
        z[0] = 1
        return z

    def const(self, c):
        z = [0] * self.L
        z[0] = c % self.p
        return z

    def add(self, a, b):
        p = self.p
        return [(a[i] + b[i]) % p for i in range(self.L)]

    def sub(self, a, b):
        p = self.p
        return [(a[i] - b[i]) % p for i in range(self.L)]

    def neg(self, a):
        p = self.p
        return [(-x) % p for x in a]

    def scale(self, a, c):
        p = self.p
        c %= p
        if c == 0:
            return [0] * self.L
        return [(x * c) % p for x in a]

    def mul(self, a, b):
        p = self.p
        L = self.L
        out = [0] * L
        for k in range(L):
            s = 0
            for i in range(k + 1):
                s += a[i] * b[k - i]
            out[k] = s % p
        return out

    def inv(self, a):
        p = self.p
        L = self.L
        assert a[0] % p != 0, "nonunit series inversion"
        b0 = pow(a[0], p - 2, p)
        out = [0] * L
        out[0] = b0
        for n in range(1, L):
            s = 0
            for i in range(1, n + 1):
                s += a[i] * out[n - i]
            out[n] = (-b0 * (s % p)) % p
        return out

    def pow(self, a, e):
        p = self.p
        e = int(e)
        if e == 0:
            return self.one()
        if e < 0:
            a = self.inv(a)
            e = -e
        res = self.one()
        base = a
        while e:
            if e & 1:
                res = self.mul(res, base)
            base = self.mul(base, base)
            e >>= 1
        return res

    def equal(self, a, b):
        return a == b

    def theta(self, Z):
        """Theta(Z,t) = sum_{l in Z} (-1)^l t^{l(l-1)/2} Z^l mod t^L."""
        p = self.p
        L = self.L
        out = [0] * L
        # l with T_l < L.  T_l >= 0 for all integer l.
        lim = int(math.isqrt(2 * L)) + 3
        Zinv = pow(Z, p - 2, p)
        for l in range(-lim, lim + 1):
            T = l * (l - 1) // 2
            if T >= L:
                continue
            if l >= 0:
                zp = pow(Z, l, p)
            else:
                zp = pow(Zinv, -l, p)
            if l & 1:
                out[T] = (out[T] - zp) % p
            else:
                out[T] = (out[T] + zp) % p
        return out

    def Lambda(self):
        """Lambda(t) = prod_{a>=1}(1-t^a)^3 mod t^L."""
        one = self.one()
        lam = one[:]
        for a in range(1, self.L):
            fac = one[:]
            for mult, coef in ((1, -3), (2, 3), (3, -1)):
                idx = mult * a
                if idx < self.L:
                    fac[idx] = (fac[idx] + coef) % self.p
            lam = self.mul(lam, fac)
        return lam


def pow_mod_int(a, e, p):
    a %= p
    if e >= 0:
        return pow(a, e, p)
    return pow(pow(a, p - 2, p), -e, p)


# ---------------------------------------------------------------------------
# Walsh-Hadamard transform
# ---------------------------------------------------------------------------

def fwht(a, p):
    """Unnormalised sum_S a(mask)(-1)^{popcount(S & mask)}, output indexed by S."""
    a = a[:]
    n = len(a)
    h = 1
    while h < n:
        step = h << 1
        for i in range(0, n, step):
            for j in range(i, i + h):
                x = a[j]
                y = a[j + h]
                a[j] = (x + y) % p
                a[j + h] = (x - y) % p
        h = step
    return a


def parity_D(v):
    s = len(v)
    Q = sum(x * x for x in v)
    e2 = sum(v[i] * v[j] for i in range(s) for j in range(i + 1, s))
    return Q - e2


def sign_neg_W(v):
    """(-1)^(1-D_v) in {+1,-1} for W_v under simultaneous negation."""
    D = parity_D(v)
    return 1 if (1 - D) % 2 == 0 else -1


def mask_str(mask, s):
    if mask == 0:
        return "{}"
    return "{" + ",".join(str(i + 1) for i in range(s) if (mask >> i) & 1) + "}"


def popcount(x):
    return bin(x).count("1")


def rank_mod(rows, p):
    """Exact rank over F_p by Gauss-Jordan elimination (small toy matrices)."""
    if not rows:
        return 0
    A = [[x % p for x in row] for row in rows]
    nrows = len(A)
    ncols = len(A[0])
    r = 0
    for c in range(ncols):
        piv = None
        for i in range(r, nrows):
            if A[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        invpiv = pow(A[r][c], p - 2, p)
        rowr = A[r]
        for j in range(c, ncols):
            rowr[j] = (rowr[j] * invpiv) % p
        for i in range(nrows):
            if i != r and A[i][c] != 0:
                f = A[i][c]
                rowi = A[i]
                for j in range(c, ncols):
                    rowi[j] = (rowi[j] - f * rowr[j]) % p
        r += 1
        if r == nrows:
            break
    return r


# ---------------------------------------------------------------------------
# Branch context: exact Tate-family W_v and C_{b,v} series
# ---------------------------------------------------------------------------

class BranchCtx:
    __slots__ = ("ring", "p", "s", "U", "lam", "theta_cache", "g_cache",
                 "pow_cache", "w_cache", "c_cache")

    def __init__(self, ring, U, lam):
        self.ring = ring
        self.p = ring.p
        self.s = len(U)
        self.U = U
        self.lam = lam
        self.theta_cache = {}
        self.g_cache = {}
        self.pow_cache = {}
        self.w_cache = {}
        self.c_cache = {}

    def get_theta(self, Z):
        th = self.theta_cache.get(Z)
        if th is None:
            th = self.ring.theta(Z)
            self.theta_cache[Z] = th
        return th

    def theta_pow(self, Z, e):
        key = (Z, e)
        val = self.pow_cache.get(key)
        if val is None:
            val = self.ring.pow(self.get_theta(Z), e)
            self.pow_cache[key] = val
        return val

    def Z_of(self, v):
        p = self.p
        Z = 1
        for j, vj in enumerate(v):
            Z = (Z * pow_mod_int(self.U[j], vj, p)) % p
        return Z

    def Gstar(self, v):
        key = tuple(v)
        val = self.g_cache.get(key)
        if val is not None:
            return val
        ring = self.ring
        s = self.s
        S = sum(v)
        G = ring.one()
        for j in range(s):
            A = 2 * v[j] * v[j] - v[j] * S
            if A:
                G = ring.mul(G, self.theta_pow(self.U[j], A))
        for i in range(s):
            if v[i] == 0:
                continue
            for j in range(i + 1, s):
                b = v[i] * v[j]
                if b:
                    Z = (self.U[i] * self.U[j]) % self.p
                    G = ring.mul(G, self.theta_pow(Z, b))
        self.g_cache[key] = G
        return G

    def W(self, v):
        v = tuple(v)
        val = self.w_cache.get(v)
        if val is not None:
            return val
        # exact check of nonvanishing theta constants depending on branch
        Z = self.Z_of(v)
        assert Z != 1, f"Theta Z_v=1 collision Z={Z} v={v}"
        ring = self.ring
        p = self.p
        s = self.s
        D = parity_D(v)
        G = self.Gstar(v)
        th = self.get_theta(Z)
        pref = 1
        for j in range(s):
            Tj = v[j] * (v[j] - 1) // 2
            pref = (pref * pow(self.U[j], Tj, p)) % p
        lamfac = ring.pow(self.lam, D - 1)
        res = ring.mul(ring.mul(th, ring.inv(G)), lamfac)
        res = ring.scale(res, pref)
        self.w_cache[v] = res
        return res

    def C(self, b, v):
        b = int(b)
        v = tuple(v)
        key = (b, v)
        val = self.c_cache.get(key)
        if val is not None:
            return val
        assert b > 0 and b % 2 == 1
        Z = self.Z_of(v)
        assert Z != 1, f"Can't avoid Z_v=1 collision in C: Z={Z} v={v}"
        ring = self.ring
        p = self.p
        s = self.s
        D = parity_D(v)
        G = self.Gstar(v)
        Zb = pow(Z, b, p)
        Hb = ring.mul(self.get_theta(Zb), ring.inv(self.get_theta(Z)))
        pref = 1
        for j in range(s):
            vj = v[j]
            Tb = (b * vj) * (b * vj - 1) // 2
            T1 = vj * (vj - 1) // 2
            pref = (pref * pow_mod_int(self.U[j], Tb - T1, p)) % p
        lamfac = ring.pow(self.lam, (b * b - 1) * D)
        Gfac = ring.pow(ring.inv(G), b * b - 1)
        res = ring.mul(ring.mul(Hb, Gfac), lamfac)
        res = ring.scale(res, pref)
        self.c_cache[key] = res
        return res


def check_branch_identities(ctx, v_test, b_tests=(3, 5), verbose=False):
    """Internal exact checks: W_bv = W_v C_bv and C_bc,v = C_b,cv C_c,v."""
    ring = ctx.ring
    v = tuple(v_test)
    ok = True
    for b in b_tests:
        lhs = ctx.W(tuple(b * x for x in v))
        rhs = ring.mul(ctx.W(v), ctx.C(b, v))
        if lhs != rhs:
            ok = False
    if 3 in b_tests and 5 in b_tests and len(b_tests) >= 2:
        lhs = ctx.C(15, v)
        v3 = tuple(3 * x for x in v)
        rhs = ring.mul(ctx.C(5, v3), ctx.C(3, v))
        if lhs != rhs:
            ok = False
    return ok


# ---------------------------------------------------------------------------
# Genuine branch function cases for one s
# ---------------------------------------------------------------------------

CHAIN_A = [0, 1, 4, 9]
CHAIN_B = [1, 3, 5]
CHAIN_T = 3


def e1_shift(v, delta):
    out = list(v)
    out[0] += delta
    return tuple(out)


def chain_term(ctx, j, v):
    ring = ctx.ring
    s = len(v)
    A = CHAIN_A
    t = CHAIN_T
    bj = CHAIN_B[j]
    u = tuple((A[j + 1] + A[j]) * v[i] + (2 if i == 0 else 0) for i in range(s))
    res = ring.mul(ctx.C(bj, v), ctx.W(u))
    for h in range(t + 1):
        if h != j and h != j + 1:
            idx = tuple(A[h] * v[i] + (1 if i == 0 else 0) for i in range(s))
            wh = ctx.W(idx)
            res = ring.mul(res, ring.mul(wh, wh))
    return res


def omega_rhs(ctx, v):
    ring = ctx.ring
    s = len(v)
    M = CHAIN_A[-1]
    t = CHAIN_T
    u = tuple(M * v[i] + (2 if i == 0 else 0) for i in range(s))
    res = ring.mul(ctx.C(M, v), ctx.W(u))
    for h in range(1, t):
        idx = tuple(CHAIN_A[h] * v[i] + (1 if i == 0 else 0) for i in range(s))
        wh = ctx.W(idx)
        res = ring.mul(res, ring.mul(wh, wh))
    return res


def build_genuine_values_for_branch(ring, ctx, s, v1, v2, v3, v4):
    """Return dict case_name -> truncated series for this branch."""
    out = {}
    out["a1_ordinary_v1"] = ctx.W(v1)
    out["a2_ordinary_v2"] = ctx.W(v2)
    out["a3_ordinary_v3"] = ctx.W(v3)     # (3,2,...,2), l1=2s+1
    out["a4_ordinary_v4"] = ctx.W(v4)     # (3,...,3)
    out["b_quotient_C3_v1"] = ctx.C(3, v1)
    out["b2_quotient_C3_v2"] = ctx.C(3, v2)
    t0 = chain_term(ctx, 0, v1)
    t1 = chain_term(ctx, 1, v1)
    t2 = chain_term(ctx, 2, v1)
    out["c_chain_T0_v1"] = t0
    out["c_chain_T1_v1"] = t1
    out["c2_chain_T2_v1"] = t2
    omega_sum = ring.add(ring.add(t0, t1), t2)
    rhs = omega_rhs(ctx, v1)
    assert omega_sum == rhs, "telescoping Proposition 3.2 identity failed"
    out["d_telescoping_v1"] = omega_sum
    return out


# ---------------------------------------------------------------------------
# Synthetic sparse factor-graph and degree controls (scalar, extended by zeros)
# ---------------------------------------------------------------------------

def synth_control_scalar(s, p, mask):
    """Return dict control_name -> F_p value for branch mask."""
    eps = [(-1 if (mask >> i) & 1 else 1) for i in range(s)]
    out = {}

    # 1. Generic unary product: full support 2^s (no parity symmetry).
    val = 1
    for i in range(s):
        c = (2 + 3 * i) % p
        val = (val * (1 + c * eps[i])) % p
    out["e1_unary_full"] = val

    # 2. Star factor graph on edges {1,i}: product (A_i + B_i eps_1 eps_i).
    #    Fourier support is span{ {1,i} } = even-weight subsets, size 2^{s-1}.
    val = 1
    for i in range(1, s):
        A = (5 + 7 * i) % p
        B = (3 + 11 * i) % p
        val = (val * (A + B * eps[0] * eps[i])) % p
    out["e2_star_factor"] = val

    # 3. Matching factor graph on disjoint pairs (1,2),(3,4),...
    #    Support size 2^{floor(s/2)} contained in even-weight subsets.
    val = 1
    npairs = s // 2
    for k in range(npairs):
        i = 2 * k
        j = 2 * k + 1
        A = (7 + 5 * k) % p
        B = (2 + 9 * k) % p
        val = (val * (A + B * eps[i] * eps[j])) % p
    out["e3_matching_factor"] = val
    return out


# ---------------------------------------------------------------------------
# Support analysis
# ---------------------------------------------------------------------------

def analyze_case(name, vals_by_mask, ring, s, expected_sign=None,
                 controls_info=None, print_sets=True, out=sys.stdout):
    """
    vals_by_mask: list of length 2^s of truncated series (lists length L).
    expected_sign: +1/-1 if simultaneous-negation parity c=(-1)^(1-D) known;
                   None if no parity constraint is expected.
    Returns summary dict.
    """
    p = ring.p
    L = ring.L
    n = 1 << s
    invn = pow(n, p - 2, p)
    hats = [[0] * n for _ in range(L)]
    for d in range(L):
        arr = [vals_by_mask[mask][d] for mask in range(n)]
        h = fwht(arr, p)
        hats[d] = [(x * invn) % p for x in h]

    per_deg = [sum(1 for S in range(n) if hats[d][S] != 0) for d in range(L)]
    cum_support = []
    seen = set()
    cum_sizes = []
    for m in range(L):
        for S in range(n):
            if hats[m][S] != 0:
                seen.add(S)
        cum_support.append(set(seen))
        cum_sizes.append(len(seen))

    final_set = cum_support[-1]
    max_mode_size = max((popcount(S) for S in final_set), default=0)
    size_profile = defaultdict(int)
    for S in final_set:
        size_profile[popcount(S)] += 1

    parity_ok = None
    allowed_set = None
    if expected_sign is not None:
        allowed_parity = 0 if expected_sign == 1 else 1
        allowed_set = {S for S in range(n) if popcount(S) % 2 == allowed_parity}
        parity_ok = all(
            hats[d][S] == 0
            for d in range(L) for S in range(n)
            if S not in allowed_set
        )
        assert parity_ok, f"parity constraint violated for {name} s={s}"
        assert final_set.issubset(allowed_set)

    missing = sorted(allowed_set - final_set) if allowed_set is not None else []
    saturated = (expected_sign is not None and final_set == allowed_set)

    res = {
        "name": name, "s": s, "per_deg": per_deg, "cum_sizes": cum_sizes,
        "cum_constant": all(cum_support[m] == final_set for m in range(L)),
        "final_set": final_set, "final_size": cum_sizes[-1],
        "max_mode_size": max_mode_size, "size_profile": dict(size_profile),
        "expected_sign": expected_sign, "allowed_size": len(allowed_set) if allowed_set else None,
        "parity_ok": parity_ok, "missing": missing, "saturated": saturated,
        "hats": hats,
    }
    return res


# ---------------------------------------------------------------------------
# Main experiment
# ---------------------------------------------------------------------------

def choose_u_values(p, s, extra_checks=()):
    """Pick deterministic u_j = g^{17^j} with no small relations encountered."""
    g = primitive_root(p)
    ks = [pow(17, j) for j in range(s)]  # actual integers 17^j
    # reduce exponent naturally mod p-1 by pow
    us = [pow(g, ks[j], p) for j in range(s)]
    # basic checks u_i != +-1, distinct up to inversion, u_i u_j != 1
    assert len(set(us)) == s
    assert len(set(us) | set(pow(u, p - 2, p) for u in us)) == 2 * s
    for i in range(s):
        for j in range(i + 1, s):
            assert (us[i] * us[j]) % p != 1
            assert (us[i] * pow(us[j], p - 2, p)) % p != 1
    return g, ks, us


def run_experiment(p, s_values, M, verbose=False):
    L = M + 1
    ring = SeriesRing(p, L)
    results = {}
    print(f"\n=== Prime p={p}, truncation t^0..t^{M} (L={L}) ===")
    for s in s_values:
        n = 1 << s
        g, ks, us = choose_u_values(p, s)
        us_inv = [pow(u, p - 2, p) for u in us]
        lam = ring.Lambda()
        # vectors
        v1 = (1,) * s
        v2 = (2,) * s
        v3 = (3,) + (2,) * (s - 1)
        v4 = (3,) * s
        # expected signs
        sgn_W_v1 = sign_neg_W(v1)
        sgn_W_v2 = sign_neg_W(v2)
        sgn_W_v3 = sign_neg_W(v3)
        sgn_W_v4 = sign_neg_W(v4)

        case_vals = defaultdict(dict)
        identities_ok = 0
        identities_tot = 0
        for mask in range(n):
            U = [us[j] if not ((mask >> j) & 1) else us_inv[j] for j in range(s)]
            ctx = BranchCtx(ring, U, lam)
            # internal checks on a couple of masks per s
            if mask in (0, 1, n - 1):
                for vtest in (v1, v2):
                    identities_tot += 1
                    if check_branch_identities(ctx, vtest, (3, 5)):
                        identities_ok += 1
            vals = build_genuine_values_for_branch(ring, ctx, s, v1, v2, v3, v4)
            for cname, ser in vals.items():
                case_vals[cname][mask] = ser
            syn = synth_control_scalar(s, p, mask)
            for cname, val in syn.items():
                case_vals[cname][mask] = ring.const(val)
        assert identities_ok == identities_tot, "branch identity checks failed"

        # Analyze genuine cases
        print(f"\n--- s={s} (branches={n}, allowed parity class={n//2}, p={p}) ---")
        print(f"  u_j exponents 17^j mod (p-1): {ks}")
        print(f"  D(v1)={parity_D(v1)} sign W_v1={sgn_W_v1:+d}; "
              f"D(v2)={parity_D(v2)} sign={sgn_W_v2:+d}; "
              f"D(v3)={parity_D(v3)} sign={sgn_W_v3:+d}; "
              f"D(v4)={parity_D(v4)} sign={sgn_W_v4:+d}")
        print(f"  internal branch identities W_bv=W_v*C_bv, C_bc=C_b,cv*C_c,v: "
              f"{identities_ok}/{identities_tot} contexts pass")
        genuine_signs = {
            "a1_ordinary_v1": sgn_W_v1,
            "a2_ordinary_v2": sgn_W_v2,
            "a3_ordinary_v3": sgn_W_v3,
            "a4_ordinary_v4": sgn_W_v4,
            "b_quotient_C3_v1": 1,
            "b2_quotient_C3_v2": 1,
            "c_chain_T0_v1": sgn_W_v1,
            "c_chain_T1_v1": sgn_W_v1,
            "c2_chain_T2_v1": sgn_W_v1,
            "d_telescoping_v1": sgn_W_v1,
        }
        s_results = {}
        for cname, expected_sign in genuine_signs.items():
            vals = [case_vals[cname][mask] for mask in range(n)]
            r = analyze_case(cname, vals, ring, s, expected_sign=expected_sign)
            s_results[cname] = r
        for cname in ("e1_unary_full", "e2_star_factor", "e3_matching_factor"):
            vals = [case_vals[cname][mask] for mask in range(n)]
            r = analyze_case(cname, vals, ring, s, expected_sign=None)
            s_results[cname] = r
        # degree-bound synthetic sparse control: parity-projected y-degree d
        d_ctrl = max(0, (s - 1) // 2)
        delta_ctrl = 0 if sgn_W_v1 == 1 else 1
        # deterministic generic nonzero coefficients on allowed S with |S|<=d_ctrl
        coeffs = {}
        idx = 0
        for S in range(n):
            if popcount(S) <= d_ctrl and popcount(S) % 2 == delta_ctrl:
                idx += 1
                coeffs[S] = (17 * idx * idx + 3 * idx + 5) % p if (17 * idx * idx + 3 * idx + 5) % p != 0 else 1
        ctrl_vals = {}
        for mask in range(n):
            eps_bits = mask
            val = 0
            for S, cS in coeffs.items():
                sign = -1 if (popcount(S & eps_bits) & 1) else 1
                val += cS * sign
            ctrl_vals[mask] = [val % p] + [0] * (L - 1)
        r = analyze_case("e4_parity_deg_surrogate", [ctrl_vals[m] for m in range(n)],
                         ring, s, expected_sign=sgn_W_v1)
        assert r["final_set"] == set(coeffs.keys()), "degree control support mismatch"
        s_results["e4_parity_deg_surrogate"] = r
        deltas = {
            "e4_parity_deg_d": d_ctrl,
            "e4_parity_deg_support_expected": len(coeffs),
        }
        # ---- exact structural assertions for the measured sets ----
        d_a1 = (s - 1) // 2
        expected_a1 = {S for S in range(n) if popcount(S) == d_a1}
        assert s_results["a1_ordinary_v1"]["final_set"] == expected_a1, \
            f"a1 top-layer support mismatch s={s}"
        assert len(expected_a1) == math.comb(s, d_a1)
        for cname in ("a2_ordinary_v2", "a3_ordinary_v3", "a4_ordinary_v4",
                      "b_quotient_C3_v1", "b2_quotient_C3_v2",
                      "c_chain_T0_v1", "c_chain_T1_v1", "c2_chain_T2_v1",
                      "d_telescoping_v1"):
            assert s_results[cname]["saturated"], f"{cname} not saturated s={s}"
        # controls
        assert s_results["e1_unary_full"]["final_set"] == set(range(n))
        even_set = {S for S in range(n) if popcount(S) % 2 == 0}
        assert s_results["e2_star_factor"]["final_set"] == even_set
        matching_expected = set()
        for sub in range(1 << (s // 2)):
            m = 0
            for k in range(s // 2):
                if (sub >> k) & 1:
                    m |= (1 << (2 * k)) | (1 << (2 * k + 1))
            matching_expected.add(m)
        assert s_results["e3_matching_factor"]["final_set"] == matching_expected
        # Every case's cumulative Walsh support set is already its final set at t^0.
        for cname, r in s_results.items():
            assert r["cum_constant"], f"truncation support changed for {cname} s={s}"
        deltas["a1_top_layer_d"] = d_a1
        deltas["a1_top_layer_size"] = len(expected_a1)
        results[s] = (s_results, deltas)
        # print concise per-case tables
        print(f"  {'case':28s} {'sgn':>4s} {'allowed':>7s} {'cum t^0..t^m':>22s} "
              f"{'per-deg t^0..t^m':>22s} {'max|S|':>6s} {'sat':>4s} {'missing':>7s}")
        for cname, r in s_results.items():
            sgns = f"{r['expected_sign']:+d}" if r['expected_sign'] is not None else "  -"
            allow = str(r['allowed_size']) if r['allowed_size'] is not None else "-"
            cumstr = ",".join(str(x) for x in r['cum_sizes'])
            degstr = ",".join(str(x) for x in r['per_deg'])
            sat = "YES" if r['saturated'] else ("no" if r['expected_sign'] is not None else "-")
            miss = str(len(r['missing'])) if r['expected_sign'] is not None else "-"
            print(f"  {cname:28s} {sgns:>4s} {allow:>7s} {cumstr:>22s} "
                  f"{degstr:>22s} {r['max_mode_size']:>6d} {sat:>4s} {miss:>7s}")
        # print support sets at m=0 and m=M for main cases and controls
        print("  Support sets at final truncation t^0..t^M (and cum sizes per truncation):")
        for cname, r in s_results.items():
            final_labels = sorted((mask_str(S, s) for S in r['final_set']),
                                  key=lambda x: (x.count(","), x))
            if len(final_labels) <= 32:
                setstr = " ".join(final_labels) if final_labels else "(empty)"
            else:
                setstr = f"({len(final_labels)} modes; first 24: " + " ".join(final_labels[:24]) + " ...)"
            print(f"    {cname:28s} m=0:{len([S for S in range(n) if r['hats'][0][S]!=0]):3d} "
                  f"final:{r['final_size']:3d} set={setstr}")
        if verbose:
            pass
    return results


def main():
    p_main = 1000000007  # prime
    assert is_prime(p_main)
    M = 4
    s_values = [2, 3, 4, 5, 6, 7, 8]
    print("C11-16 WALSH SUPPORT OF BRANCH FUNCTIONS: EXACT TOY")
    print("Branches eps in {+1,-1}^s on Tate-family net/quotient values in F_p[[t]]/(t^5).")
    print("D_v = sum_j v_j^2 - sum_{i<j} v_i v_j; W_v(-R)=(-1)^(1-D_v) W_v(R);")
    print("C_{b,v} is even under simultaneous negation for odd b.")
    print("Walsh: Hhat(S)=2^{-s} sum_eps H(eps) prod_{i in S} eps_i;"
          " nonzero only if (-1)^|S| = c.")
    results_main = run_experiment(p_main, s_values, M)

    # Cross-check a second independent prime for all s, same s values at M=4
    p2 = 998244353
    assert is_prime(p2)
    print("\n\n=== SECOND PRIME CROSS-CHECK p=998244353 (same cases, M=4) ===")
    results_p2 = run_experiment(p2, s_values, M)

    # Compare support sizes/sets between primes
    print("\n=== CROSS-PRIME SUPPORT COMPARISON (final truncation) ===")
    mismatch = 0
    for s in s_values:
        for cname in results_main[s][0]:
            r1 = results_main[s][0][cname]
            r2 = results_p2[s][0][cname]
            if r1['final_set'] != r2['final_set']:
                mismatch += 1
                print(f"  MISMATCH s={s} case={cname}: p1 {len(r1['final_set'])} vs p2 {len(r2['final_set'])}")
    print(f"  support-set mismatches across two primes: {mismatch}")
    assert mismatch == 0, "cross-prime support mismatch"

    # Summary tables for markdown
    print("\n=== SUMMARY: FINAL SUPPORT SIZES (M=4, p=1e9+7) ===")
    case_order = [
        "a1_ordinary_v1", "a2_ordinary_v2", "a3_ordinary_v3", "a4_ordinary_v4",
        "b_quotient_C3_v1", "b2_quotient_C3_v2",
        "c_chain_T0_v1", "c_chain_T1_v1", "c2_chain_T2_v1", "d_telescoping_v1",
        "e1_unary_full", "e2_star_factor", "e3_matching_factor", "e4_parity_deg_surrogate",
    ]
    header = "case".ljust(28) + "".join([f"s={s}".rjust(7) for s in s_values])
    print(header)
    for cname in case_order:
        row = cname.ljust(28)
        for s in s_values:
            r = results_main[s][0][cname]
            row += str(r['final_size']).rjust(7)
        print(row)
    print("\n=== SUMMARY: CUMULATIVE SUPPORT SIZES PER TRUNCATION (t^0..t^m), p=1e9+7 ===")
    for cname in case_order:
        print(f"\ncase {cname}:")
        print("  " + "s  " + "".join([f"m={m}".rjust(6) for m in range(M + 1)]) + "  allowed  sat")
        for s in s_values:
            r = results_main[s][0][cname]
            allow = r['allowed_size'] if r['allowed_size'] is not None else "-"
            sat = "YES" if r['saturated'] else ("no" if r['expected_sign'] is not None else "-")
            print(f"  {s}  " + "".join([str(x).rjust(6) for x in r['cum_sizes']]) +
                  f"  {str(allow):>7s}  {sat}")

    print("\n=== SUMMARY: MAX FOURIER MODE SIZE AND SIZE PROFILE (final, p=1e9+7) ===")
    for s in s_values:
        print(f" s={s}:")
        for cname in ("a1_ordinary_v1", "a2_ordinary_v2", "a3_ordinary_v3", "a4_ordinary_v4",
                      "b_quotient_C3_v1", "d_telescoping_v1"):
            r = results_main[s][0][cname]
            prof = {k: r['size_profile'].get(k, 0) for k in range(s + 1)}
            print(f"   {cname:24s} max|S|={r['max_mode_size']} profile={prof}")

    print("\n=== ORDINARY NET ORDINATE-DEGREE / INCIDENCE CHECK ===")
    print("Confluent formula (nets.tex eq. conf): determinant size u=sum|v_i|,")
    print("y-bearing basis columns = floor((u-1)/2), and numerator has prod Z_i^{h_i}")
    print("with h_i=C(|v_i|,2).  Hence multiaffine y-degree <= min(s, floor((u-1)/2)+sum h_i).")
    print("For v=(1,...,1), h_i=0 and every term uses all d=floor((s-1)/2) y-columns;")
    print("coeff of eps_S for |S|<d vanishes by column rank (y->-L(x)/2 lies in x-span),")
    print("so support <= {S: |S|=d}; generic nonvanishing gives exactly C(s,d) modes.")
    for s in s_values:
        print(f" s={s}:")
        for cname, vi in (("a1_ordinary_v1", (1,) * s), ("a2_ordinary_v2", (2,) * s),
                          ("a3_ordinary_v3", (3,) + (2,) * (s - 1)),
                          ("a4_ordinary_v4", (3,) * s)):
            u = sum(abs(x) for x in vi)
            d_inc = (u - 1) // 2
            sum_h = sum(abs(x) * (abs(x) - 1) // 2 for x in vi)
            db = min(s, d_inc + sum_h)
            r = results_main[s][0][cname]
            top = math.comb(s, (s - 1) // 2)
            print(f"   {cname:18s} l1={u:2d} d_ycols={d_inc:2d} sum_h={sum_h:2d} "
                  f"ydeg_bound={db:2d} top_layer_C(s,floor((s-1)/2))={top:3d} "
                  f"observed={r['final_size']:3d} max_mode={r['max_mode_size']:2d} "
                  f"profile={ {k: r['size_profile'].get(k,0) for k in range(s+1)} }")

    print("\n=== SUPPORT SETS CONSTANT ACROSS TRUNCATIONS t^0..t^4 ===")
    const_count = sum(1 for s in s_values for cname in results_main[s][0]
                      if results_main[s][0][cname]["cum_constant"])
    total_cases = sum(len(results_main[s][0]) for s in s_values)
    print(f"  cases with cumulative support identical at every m=0..4: "
          f"{const_count}/{total_cases} (p=1e9+7)")
    print("  per-degree support sizes at each j=0..4 are printed in the tables above;")
    print("  for every saturated genuine case they equal the full allowed class at every j,")
    print("  and for a1 they equal C(s,floor((s-1)/2)) at every j.")

    print("\n=== COST: INTERPOLATION / DISCOVERY MATRIX RANKS AND EVALUATION COUNTS ===")
    print("  a1 natural unisolvent set: evaluate at C(s,d) masks of weight d, d=floor((s-1)/2);")
    print("  generic degree<=d unisolvent set: evaluate at sum_{k<=d} C(s,k) masks of weight<=d.")
    print(f"  {'s':>2s} {'2^s':>4s} {'paired':>6s} {'a1_r':>5s} {'rank_a1':>7s} "
          f"{'N_deg':>5s} {'rank_deg':>8s} {'r_a1/paired':>11s}")
    interp_data = {}
    for s in s_values:
        n = 1 << s
        A = n >> 1
        d = (s - 1) // 2
        masks_d = [m for m in range(n) if popcount(m) == d]
        mats_d = [[(-1 if (popcount(m & S) & 1) else 1) % p_main for S in masks_d]
                  for m in masks_d]
        rk_d = rank_mod(mats_d, p_main)
        masks_le = [m for m in range(n) if popcount(m) <= d]
        mats_le = [[(-1 if (popcount(m & S) & 1) else 1) % p_main for S in masks_le]
                   for m in masks_le]
        rk_le = rank_mod(mats_le, p_main)
        r_a1 = len(masks_d)
        N_deg = len(masks_le)
        assert rk_d == r_a1, f"a1 unisolvent matrix singular s={s}"
        assert rk_le == N_deg, f"degree unisolvent matrix singular s={s}"
        # paired parity interpolation matrix rank (half cube, allowed modes)
        delta = 0 if sign_neg_W((1,) * s) == 1 else 1
        allowed = [S for S in range(n) if popcount(S) % 2 == delta]
        reps = [m for m in range(n) if not (m & 1)]
        mats_pair = [[(-1 if (popcount(m & S) & 1) else 1) % p_main for S in allowed]
                     for m in reps]
        assert rank_mod(mats_pair, p_main) == A
        interp_data[s] = (n, A, r_a1, N_deg)
        print(f"  {s:>2d} {n:>4d} {A:>6d} {r_a1:>5d} {rk_d:>7d} "
              f"{N_deg:>5d} {rk_le:>8d} {r_a1 / A:>11.4f}")
    print("  paired-mask parity character matrices are invertible of rank 2^{s-1} for all s=2..8.")
    print("  a1 uses r=C(s,d) evals with log2(r)=s-0.5*log2(pi*s/2)+O(1/s), still 2^{s-o(s)};")
    print("  saturated quotient/chain/telescoping cases need all 2^{s-1} paired evals (r=2^{s-1}).")
    print("  full FWHT location cost: s*2^s field additions per coefficient degree (M+1 slices).")

    elapsed = time.perf_counter() - START
    print(f"\nTOTAL RUNTIME: {elapsed:.3f} s")
    print("All assertions passed. Deterministic stdlib run complete.")


if __name__ == "__main__":
    main()
