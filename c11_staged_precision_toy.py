#!/usr/bin/env python3
"""
c11_staged_precision_toy.py

Deterministic certified toy test of C11-20: staged low-precision rejection and
precision-doubling before full-precision recursive Gaussian sums.

Model
-----
Root real Gaussian sums
    S = sum_{z in Z^s} exp(-pi (z-c)^T A (z-c)) exp(2 pi i Q(z)),
    Q(z) = (1/2) z^T C z + b^T z,     s = 2..8,
with rational A (positive definite), c, C, b.  The first recursion split is
z = 2 x + eps, eps in {0,1}^s, giving J0 = 2^s children:
    A_eps = 4 A,  c_eps = (c-eps)/2,
    Q_eps(x) = (1/2) x^T (4C) x + (2 C eps + 2 b)^T x
               + ((1/2) eps^T C eps + b^T eps).

Main suite: separable (diagonal A, diagonal C, b coordinatewise) instances for
s = 2..8.  Each child is evaluated as a product of s 1-D certified sums (with a
shared factor cache inside this script for speed; charged work counts every
child call as if its factors were computed independently, using the same cost
model for uniform and staged strategies).  Correlated non-diagonal controls are
included for s = 2, 3 and are evaluated by direct full-box interval enumeration.

Error accounting
----------------
All enclosures use mpmath.iv interval arithmetic (outward rounding) plus an
explicit geometric tail bound for the omitted lattice points.  Stage 1 uses a
rational/geometric absolute bound B_eps >= |S_eps|.  The decision to reject or
to stop refining is made against a single global budget ledger:
    A_rejected + sum_{active} r_i <= E_target,
where r_i is the certified interval radius of an accepted coarse/full child.
Uniform baseline: every one of the J0 children is evaluated at the smallest
common ladder level k_uni for which max_i r_i(k_uni) <= E_target/(4 J0).
Staged: Stage 1 geometric rejection under the global fair-share rule, then a
coarse level-0 pass for all remaining children, then greedy refinement of the
largest-radius unresolved child until the global ledger fits (never beyond
k_uni).

Modes
-----
R : E_target = 1/4 for the sum evaluation (C11-04 residue-rounding scale),
    followed by a final nearest-integer rounding-cell certificate.
P : P = 32 bits: evaluation budget E_target = 2^{-(P+1)}, then binary fixed-point
    rounding to P fractional bits (roundoff <= 2^{-(P+1)}), final bound <= 2^{-P}.

Dependencies: Python standard library + mpmath (tested mpmath 1.3.0, Python
3.13).  Deterministic (no randomness).  No O(n^(1/3)), ECDLP or asymptotic claim.
"""

import sys
import time
import json
import math
import tracemalloc
from fractions import Fraction
from itertools import product
from contextlib import contextmanager

try:
    import mpmath as mp
except Exception as exc:  # pragma: no cover
    print("mpmath is required:", exc)
    raise

T_START = time.perf_counter()
tracemalloc.start()

# Accounting scalar context (separate from the interval context).
mp.mp.dps = 140

# Ladder of (interval decimal digits, truncation radius R).
# R is the L_inf radius around the center used to define the finite box.
LADDER = [
    (10, 1),
    (18, 2),
    (32, 3),
    (56, 4),
    (90, 5),
]
GEO_DPS = 60          # precision of Stage-1 geometric bound calculation
REF_DPS = 70          # precision of auxiliary high-precision reference
REF_R = 14            # radius of diagonal reference truncation
REF_CORR_R = 7        # radius of correlated reference truncation
P_BITS = 32           # precision mode P
E_ROUND = mp.mpf(1) / 4   # rounding mode R evaluation budget

PASS = 0
FAIL = 0
FAIL_MSGS = []


def check(cond, msg):
    global PASS, FAIL
    if cond:
        PASS += 1
    else:
        FAIL += 1
        FAIL_MSGS.append(msg)
        print("  [FAIL]", msg)
    return bool(cond)


def section(title):
    print("\n" + "=" * 100)
    print(title)
    print("=" * 100)


@contextmanager
def iv_dps(dps):
    old = mp.iv.dps
    mp.iv.dps = dps
    try:
        yield
    finally:
        mp.iv.dps = old


# ---------------------------------------------------------------------------
# Rational helpers
# ---------------------------------------------------------------------------

def fr_floor(x):
    return math.floor(x)


def fr_ceil(x):
    return math.ceil(x)


def fr_round_nearest(x):
    return math.floor(x + Fraction(1, 2))


def fr_frac_part(x):
    return x - fr_floor(x)


def fmt_mp(x, n=10):
    return mp.nstr(x, n)


def iv_frac(fr):
    """Convert a Fraction to an mp.iv interval (outward rounded at current dps)."""
    return mp.iv.mpf(fr.numerator) / mp.iv.mpf(fr.denominator)


def iv_frac_mp(fr):
    """Convert a Fraction to a high-precision scalar mp.mpf."""
    return mp.mpf(fr.numerator) / mp.mpf(fr.denominator)


def sym_iv_from_up(up):
    """Symmetric Interval [-up, up] (up is an upper endpoint scalar mpf)."""
    u = mp.mpf(up)
    return mp.iv.mpf([-u, u])


def iv_endpoints(I):
    """Return (re_lo, re_hi, im_lo, im_hi) as scalar mp.mpf."""
    return (mp.mpf(I.real.a), mp.mpf(I.real.b),
            mp.mpf(I.imag.a), mp.mpf(I.imag.b))


def iv_radius_upper(I):
    """Certified upper bound on the distance from the rectangle midpoint to any
    point of the complex rectangle enclosure I."""
    rlo, rhi, ilo, ihi = iv_endpoints(I)
    wr = (rhi - rlo) / 2
    wi = (ihi - ilo) / 2
    rad = mp.sqrt(wr * wr + wi * wi)
    # Accounting arithmetic is at 140 dps; the relative safety margin is far
    # above its rounding error and far below every budget scale used here.
    safety = mp.mpf('1e-90')
    return rad * (1 + safety) + safety


def iv_midpoint(I):
    rlo, rhi, ilo, ihi = iv_endpoints(I)
    return ((rlo + rhi) / 2, (ilo + ihi) / 2)


def iv_max_modulus_upper(I):
    rlo, rhi, ilo, ihi = iv_endpoints(I)
    mr = max(abs(rlo), abs(rhi))
    mi = max(abs(ilo), abs(ihi))
    val = mp.sqrt(mr * mr + mi * mi)
    safety = mp.mpf('1e-90')
    return val * (1 + safety) + safety


def checks_summary(ch):
    parts = []
    for k, v in ch.items():
        if isinstance(v, mp.mpf):
            v = fmt_mp(v, 8)
        parts.append(f"{k}={v}")
    return "{" + ", ".join(parts) + "}"


# ---------------------------------------------------------------------------
# Exact rational matrix helpers (for correlated controls and geometric bounds)
# ---------------------------------------------------------------------------

def mat_mul(A, B):
    s = len(A)
    return [[sum(A[i][k] * B[k][j] for k in range(s)) for j in range(s)]
            for i in range(s)]


def mat_vec(A, v):
    s = len(A)
    return [sum(A[i][j] * v[j] for j in range(s)) for i in range(s)]


def mat_inv(A):
    s = len(A)
    M = [[Fraction(A[i][j]) for j in range(s)] +
         [Fraction(1) if i == j else Fraction(0) for j in range(s)]
         for i in range(s)]
    for col in range(s):
        piv = None
        for r in range(col, s):
            if M[r][col] != 0:
                piv = r
                break
        if piv is None:
            raise ZeroDivisionError("singular rational matrix")
        M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        M[col] = [x / pv for x in M[col]]
        for r in range(s):
            if r != col and M[r][col] != 0:
                f = M[r][col]
                M[r] = [M[r][c] - f * M[col][c] for c in range(2 * s)]
    return [row[s:] for row in M]


def lambda_lo_rational(A):
    """Certified rational lower bound on lambda_min(A):
    lambda_min(A) >= 1 / max_i sum_j |(A^{-1})_{ij}|."""
    Ainv = mat_inv(A)
    s = len(A)
    U = max(sum(abs(Ainv[i][j]) for j in range(s)) for i in range(s))
    return Fraction(1, 1) / U


def quad_form(A, v):
    s = len(v)
    return sum(v[i] * A[i][j] * v[j] for i in range(s) for j in range(s))


# ---------------------------------------------------------------------------
# Case construction
# ---------------------------------------------------------------------------

class Case:
    def __init__(self, cid, s, family, mode, A, c, C, b, tag=""):
        self.cid = cid
        self.s = s
        self.family = family
        self.mode = mode
        self.A = [[Fraction(x) for x in row] for row in A]
        self.c = [Fraction(x) for x in c]
        self.C = [[Fraction(x) for x in row] for row in C]
        self.b = [Fraction(x) for x in b]
        self.tag = tag
        self.J0 = 1 << s
        self.diag = all(self.A[i][j] == 0 for i in range(s)
                        for j in range(s) if i != j) and \
                    all(self.C[i][j] == 0 for i in range(s)
                        for j in range(s) if i != j)
        self.A_diag = [self.A[i][i] for i in range(s)]
        self.C_diag = [self.C[i][i] for i in range(s)]
        if mode == "R":
            self.E_target = E_ROUND
            self.P = None
        elif mode == "P":
            self.P = P_BITS
            self.E_target = mp.power(2, -(self.P + 1))   # exact binary mpf
        else:
            raise ValueError("mode")
        self.eta_floor = self.E_target / (4 * self.J0)
        # child parameter cache indexed by eps tuple
        self._child_cache = {}
        # stage-1 geometric bounds: list over mask of dict
        self.bounds = None
        # enclosure cache: (mask, level) -> dict(I, radius, mid)
        self._enclosure_cache = {}
        # 1-D factor cache: (level, j, epsj) -> complex interval
        self._factor_cache = {}
        self.iv_lambda_lo_child = None
        if not self.diag or True:
            A_child = [[4 * self.A[i][j] for j in range(s)] for i in range(s)]
            self.iv_lambda_lo_child = lambda_lo_rational(A_child)
            self.iv_lambda_lo_root = lambda_lo_rational(self.A)

    def eps_tuple(self, mask):
        return tuple((mask >> j) & 1 for j in range(self.s))

    def child_params(self, mask):
        if mask in self._child_cache:
            return self._child_cache[mask]
        s = self.s
        eps = self.eps_tuple(mask)
        A_c = [[4 * self.A[i][j] for j in range(s)] for i in range(s)]
        c_c = [(self.c[i] - eps[i]) / 2 for i in range(s)]
        C_c = [[4 * self.C[i][j] for j in range(s)] for i in range(s)]
        Ce = mat_vec(self.C, eps)
        b_c = [2 * Ce[i] + 2 * self.b[i] for i in range(s)]
        k_c = Fraction(0)
        for i in range(s):
            k_c += Fraction(1, 2) * eps[i] * Ce[i]
            k_c += self.b[i] * eps[i]
        out = {
            "eps": eps, "A": A_c, "c": c_c, "C": C_c, "b": b_c, "k": k_c,
        }
        self._child_cache[mask] = out
        return out


def diag_matrix(vals):
    s = len(vals)
    return [[Fraction(vals[i]) if i == j else Fraction(0) for j in range(s)]
            for i in range(s)]


def make_diag_case(cid, s, family, mode, a_vals, c_vals, q2_vals, b_vals, tag=""):
    return Case(cid, s, family, mode,
                diag_matrix(a_vals), c_vals, diag_matrix(q2_vals), b_vals, tag)


# ---------------------------------------------------------------------------
# Certified geometric bound (Stage 1)
# ---------------------------------------------------------------------------

def geo_factor_iv(lam, abs_s):
    """Certified 1-D geometric upper bound
       f = exp(-pi lam s^2) + 2 exp(-pi lam (1-|s|)^2)/(1-exp(-2 pi lam)),
    for sum_{k in Z} exp(-pi lam (k-s)^2), |s| <= 1/2.
    All operations are interval (outward) at current mp.iv.dps."""
    pi = mp.iv.pi
    lam_iv = iv_frac(lam)
    s_iv = iv_frac(abs_s)
    one_minus = iv_frac(Fraction(1) - abs_s)
    first = mp.iv.exp(-pi * lam_iv * s_iv * s_iv)
    second_num = 2 * mp.iv.exp(-pi * lam_iv * one_minus * one_minus)
    denom = 1 - mp.iv.exp(-2 * pi * lam_iv)
    return first + second_num / denom


def compute_geo_bounds(case):
    """Fill case.bounds: list of dict(lo, up, charge=up) evaluated rigorously
    at GEO_DPS.  For diagonal A,C the bound factors over coordinates and is
    exact per coordinate; for correlated A it uses lambda_min(A) >= iv_lambda_lo."""
    s = case.s
    with iv_dps(GEO_DPS):
        pi = mp.iv.pi
        if case.diag:
            # Precompute per coordinate and parity factor.
            fac = {}
            for j in range(s):
                for ej in (0, 1):
                    mask = 1 << j if ej else 0
                    ch = case.child_params(mask)
                    lam = ch["A"][j][j]         # = 4 a_j
                    cf = ch["c"][j]
                    sj = cf - fr_round_nearest(cf)
                    fac[(j, ej)] = geo_factor_iv(lam, abs(sj))
            bounds = []
            for mask in range(case.J0):
                eps = case.eps_tuple(mask)
                prod = mp.iv.mpf(1)
                for j in range(s):
                    prod = prod * fac[(j, eps[j])]
                lo = mp.mpf(prod.a)
                up = mp.mpf(prod.b)
                bounds.append({"mask": mask, "lo": lo, "up": up, "charge": up})
        else:
            lam = case.iv_lambda_lo_child
            fac = {}
            for j in range(s):
                for ej in (0, 1):
                    mask = 1 << j if ej else 0
                    ch = case.child_params(mask)
                    cf = ch["c"][j]
                    sj = cf - fr_round_nearest(cf)
                    fac[(j, ej)] = geo_factor_iv(lam, abs(sj))
            bounds = []
            for mask in range(case.J0):
                eps = case.eps_tuple(mask)
                prod = mp.iv.mpf(1)
                for j in range(s):
                    prod = prod * fac[(j, eps[j])]
                lo = mp.mpf(prod.a)
                up = mp.mpf(prod.b)
                bounds.append({"mask": mask, "lo": lo, "up": up, "charge": up})
    case.bounds = bounds
    return bounds


# ---------------------------------------------------------------------------
# Certified interval child evaluation (Stages 2/3)
# ---------------------------------------------------------------------------

def eval_1d_box_iv(lam, cf, q2, q1, kconst, R):
    """Certified interval enclosure of
       sum_{n in Z} exp(-pi lam (n-cf)^2) exp(2 pi i (q2 n^2/2 + q1 n + kconst))
    by finite box floor(cf-R)..ceil(cf+R) plus explicit 1-D tail bound.
    Current mp.iv.dps must already be set."""
    pi = mp.iv.pi
    two_pi = 2 * pi
    lam_iv = iv_frac(lam)
    cf_iv = iv_frac(cf)
    R_frac = Fraction(R)
    m = fr_floor(cf - R_frac)
    M = fr_ceil(cf + R_frac)
    total = mp.iv.mpc(0, 0)
    for n in range(m, M + 1):
        dn = Fraction(n) - cf
        arg = -pi * lam_iv * iv_frac(dn * dn)
        g = mp.iv.exp(arg)
        qphase = Fraction(1, 2) * q2 * n * n + q1 * n + kconst
        qmod = fr_frac_part(qphase)
        ang = two_pi * iv_frac(qmod)
        total = total + g * mp.iv.mpc(mp.iv.cos(ang), mp.iv.sin(ang))
    # 1-D tail: outside the box |n-cf| > R; consecutive allowed distances >= 1.
    R2 = R_frac * R_frac
    e_R = mp.iv.exp(-pi * lam_iv * iv_frac(R2))
    e_step = mp.iv.exp(-pi * lam_iv * iv_frac(Fraction(2 * R + 1)))
    tail = 2 * e_R / (1 - e_step)
    tail_up = mp.mpf(tail.b)
    sym = sym_iv_from_up(tail_up)
    total = mp.iv.mpc(total.real + sym, total.imag + sym)
    return total, (m, M)


def eval_corr_box_iv(A, c, C, b, kconst, R, lam_lo):
    """Certified interval enclosure of an s-dimensional Gaussian sum by a full
    Cartesian box plus explicit lambda_min tail bound.  Used for correlated
    controls and references.  Current mp.iv.dps must already be set."""
    s = len(c)
    pi = mp.iv.pi
    two_pi = 2 * pi
    ranges = []
    for j in range(s):
        cj = c[j]
        m = fr_floor(cj - Fraction(R))
        M = fr_ceil(cj + Fraction(R))
        ranges.append(range(m, M + 1))
    total = mp.iv.mpc(0, 0)
    for z in product(*ranges):
        dv = [Fraction(z[i]) - c[i] for i in range(s)]
        exp_val = quad_form(A, dv)
        g = mp.iv.exp(-pi * iv_frac(exp_val))
        qval = Fraction(1, 2) * quad_form(C, [Fraction(x) for x in z]) \
            + sum(b[i] * z[i] for i in range(s)) + kconst
        qmod = fr_frac_part(qval)
        ang = two_pi * iv_frac(qmod)
        total = total + g * mp.iv.mpc(mp.iv.cos(ang), mp.iv.sin(ang))
    # Tail bound using ||x||_A^2 >= lambda_lo ||x||_2^2.
    lam_iv = iv_frac(lam_lo)
    # all-coordinate 1-D Gaussian sum for any center: 1 + 2 e^{-pi lam/4}/(1-e^{-2 pi lam})
    S_all = 1 + 2 * mp.iv.exp(-pi * lam_iv / 4) / \
        (1 - mp.iv.exp(-2 * pi * lam_iv))
    e_R = mp.iv.exp(-pi * lam_iv * iv_frac(Fraction(R * R)))
    e_step = mp.iv.exp(-pi * lam_iv * iv_frac(Fraction(2 * R + 1)))
    Tail1 = 2 * e_R / (1 - e_step)
    # union bound over s coordinates
    tail = s * Tail1 * (S_all ** (s - 1))
    tail_up = mp.mpf(tail.b)
    sym = sym_iv_from_up(tail_up)
    total = mp.iv.mpc(total.real + sym, total.imag + sym)
    return total


def box_lengths_for_child(case, mask, R):
    ch = case.child_params(mask)
    lens = []
    for j in range(case.s):
        cj = ch["c"][j]
        m = fr_floor(cj - Fraction(R))
        M = fr_ceil(cj + Fraction(R))
        lens.append(M - m + 1)
    return lens


def get_enclosure(case, mask, level):
    key = (mask, level)
    if key in case._enclosure_cache:
        return case._enclosure_cache[key]
    dps, R = LADDER[level]
    ch = case.child_params(mask)
    with iv_dps(dps):
        if case.diag:
            s = case.s
            prod_iv = mp.iv.mpc(1, 0)
            for j in range(s):
                ej = ch["eps"][j]
                fkey = (level, j, ej)
                if fkey not in case._factor_cache:
                    lam = ch["A"][j][j]
                    cf = ch["c"][j]
                    q2 = ch["C"][j][j]
                    q1 = ch["b"][j]
                    kc = ch["k"]  # NO: k is summed over coords, see below
                    # Coordinate j's constant term is the j-th part of k.
                    kj = Fraction(1, 2) * case.C_diag[j] * ej * ej \
                        + case.b[j] * ej
                    fac, _ = eval_1d_box_iv(lam, cf, q2, q1, kj, R)
                    case._factor_cache[fkey] = fac
                prod_iv = prod_iv * case._factor_cache[fkey]
            I = prod_iv
        else:
            I = eval_corr_box_iv(ch["A"], ch["c"], ch["C"], ch["b"],
                                 ch["k"], R, case.iv_lambda_lo_child)
    rad = iv_radius_upper(I)
    mid = iv_midpoint(I)
    rec = {"I": I, "radius": rad, "mid": mid}
    case._enclosure_cache[key] = rec
    return rec


# ---------------------------------------------------------------------------
# Reference (auxiliary high-precision interval enclosure, NOT used for proof)
# ---------------------------------------------------------------------------

def reference_enclosure(case):
    if case.diag:
        dps, R = REF_DPS, REF_R
        with iv_dps(dps):
            prod_iv = mp.iv.mpc(1, 0)
            for j in range(case.s):
                fac, _ = eval_1d_box_iv(
                    case.A_diag[j], case.c[j], case.C_diag[j],
                    case.b[j], Fraction(0), R)
                prod_iv = prod_iv * fac
        I = prod_iv
    else:
        with iv_dps(REF_DPS):
            I = eval_corr_box_iv(case.A, case.c, case.C, case.b,
                                 Fraction(0), REF_CORR_R,
                                 case.iv_lambda_lo_root)
    return {"I": I, "radius": iv_radius_upper(I), "mid": iv_midpoint(I)}


# ---------------------------------------------------------------------------
# Strategy runs
# ---------------------------------------------------------------------------

def child_terms(case, mask, level):
    """Charged term evaluations for one child call at a ladder level:
    separable model: sum_j box length_j (s independent 1-D sums per call);
    correlated model: product_j box length_j."""
    dps, R = LADDER[level]
    lens = box_lengths_for_child(case, mask, R)
    if case.diag:
        return sum(lens)
    prod = 1
    for L in lens:
        prod *= L
    return prod


def choose_uniform_level(case):
    """Smallest ladder level such that max_i radius_i(level) <= E/(4 J0)."""
    for k in range(len(LADDER)):
        radii = [get_enclosure(case, mask, k)["radius"]
                 for mask in range(case.J0)]
        if max(radii) <= case.eta_floor:
            return k, radii
    raise RuntimeError("ladder insufficient for uniform baseline: %s" % case.cid)


def cert_size_uniform(case, k_uni, radii, total_charge, center):
    items = []
    dps, R = LADDER[k_uni]
    for mask in range(case.J0):
        items.append({"i": mask, "act": "eval", "lvl": k_uni,
                      "r": mp.nstr(radii[mask], 24)})
    obj = {"strategy": "uniform", "level": k_uni, "dps": dps, "R": R,
           "items": items, "charge": mp.nstr(total_charge, 24),
           "re": mp.nstr(center[0], 24), "im": mp.nstr(center[1], 24)}
    return len(json.dumps(obj, separators=(",", ":")).encode())


def cert_size_staged(case, records, total_charge, center, rejected_charge):
    obj = {"strategy": "staged", "items": records,
           "charge": mp.nstr(total_charge, 24),
           "rej_charge": mp.nstr(rejected_charge, 24),
           "re": mp.nstr(center[0], 24), "im": mp.nstr(center[1], 24)}
    return len(json.dumps(obj, separators=(",", ":")).encode())


def rounding_cell_ok(center, T):
    """True if the real interval [Re(center)-T, Re(center)+T] lies strictly
    inside the nearest-integer rounding cell [k-1/2, k+1/2]."""
    re_c = center[0]
    lo = re_c - T
    hi = re_c + T
    k = int(mp.floor(re_c + mp.mpf('0.5')))
    half = mp.mpf('0.5')
    return (lo > mp.mpf(k) - half) and (hi < mp.mpf(k) + half), k, lo, hi


def final_rounding_checks(case, center, total_charge):
    """Certified final rounding statements derived only from (center, radius)."""
    re_c, im_c = center
    T = total_charge
    out = {}
    if case.mode == "R":
        # Nearest-integer cell [k-1/2, k+1/2] for the real part.
        inside, k, lo, hi = rounding_cell_ok(center, T)
        half = mp.mpf('0.5')
        out["cell_ok"] = bool(inside)
        out["rounded_re"] = k
        out["cell_left_margin"] = mp.nstr(lo - (mp.mpf(k) - half), 8)
        out["cell_right_margin"] = mp.nstr((mp.mpf(k) + half) - hi, 8)
        out["total_ok"] = bool(T < case.E_target)
    else:
        P = case.P
        scale = mp.power(2, P)
        # nearest multiple of 2^{-P} (round half to even; error <= 2^{-(P+1)})
        def q(x):
            return mp.nint(x * scale) / scale
        re_q = q(re_c)
        im_q = q(im_c)
        roundoff = mp.power(2, -(P + 1))
        err_final = T + roundoff
        out["rounded_re"] = mp.nstr(re_q, 30)
        out["rounded_im"] = mp.nstr(im_q, 30)
        out["final_error_bound"] = err_final
        out["final_ok"] = bool(err_final <= mp.power(2, -P))
        out["total_ok"] = bool(T <= case.E_target)
    return out


def run_uniform(case, k_uni, radii):
    dps, R = LADDER[k_uni]
    calls = case.J0
    terms = sum(child_terms(case, mask, k_uni) for mask in range(case.J0))
    total_charge = sum(radii, mp.mpf(0))
    # Sum midpoints in accounting precision; expansion of exact binary mpfs
    # at 140 dps introduces negligible error (<1e-120), absorbed by margin in
    # the safety factor applied to charges (we still verify via charged radius).
    re_c = mp.mpf(0)
    im_c = mp.mpf(0)
    for mask in range(case.J0):
        mre, mim = get_enclosure(case, mask, k_uni)["mid"]
        re_c += mre
        im_c += mim
    safety = mp.mpf('1e-90')
    T = total_charge * (1 + safety) + safety
    center = (re_c, im_c)
    checks = final_rounding_checks(case, center, T)
    return {
        "strategy": "uniform",
        "level": k_uni, "dps": dps, "R": R,
        "calls": calls, "terms": terms,
        "term_dps": terms * dps,
        "mean_dps_per_call": mp.mpf(dps),
        "charge": T,
        "center": center,
        "rejected": 0, "active": case.J0,
        "recomputations": 0, "refined_children": 0,
        "coarse_pass_failed": False,
        "final_levels": {k_uni: case.J0},
        "checks": checks,
        "cert_bytes": cert_size_uniform(case, k_uni, radii, T, center),
        "cert_bytes_final": None,
        "stage1_rejected_charge": mp.mpf(0),
        "rejected_calls_saved": 0,
        "level_attempt_counts": {k_uni: case.J0},
        "records": None,
    }


def run_staged(case, k_uni):
    """Stage 1 geometric rejection under evolving global fair share, then
    Stage 2 coarse pass and global greedy refinement up to k_uni."""
    E = case.E_target
    bounds = case.bounds
    # deterministic ascending (bound_up, mask)
    order = sorted(range(case.J0), key=lambda m: (bounds[m]["up"], m))
    R_budget = E
    n_open = case.J0
    A_rej = mp.mpf(0)
    rejected = []
    active = []
    share_at_decision = {}
    for mask in order:
        share = R_budget / n_open
        Bup = bounds[mask]["charge"]
        if Bup <= share:
            rejected.append(mask)
            share_at_decision[mask] = share
            A_rej += Bup
            R_budget -= Bup
            n_open -= 1
        else:
            active.append(mask)
    # invariant check: remaining budget still reserves eta_floor per active item
    check(R_budget >= n_open * case.eta_floor - mp.mpf('1e-120'),
          f"{case.cid}: stage1 reserve invariant") if n_open > 0 else None

    active_sorted = sorted(active)
    cur_level = {m: -1 for m in active_sorted}
    cur_rad = {m: None for m in active_sorted}
    cur_mid = {m: None for m in active_sorted}
    calls = 0
    terms = 0
    term_dps = 0
    attempt_counts = {}
    records = []

    # rejected certificate records
    for mask in rejected:
        records.append({"i": mask, "act": "rej_geo",
                        "b": mp.nstr(bounds[mask]["charge"], 24),
                        "share": mp.nstr(share_at_decision[mask], 24)})

    # Stage 2: coarse level 0 pass for all active children
    Tsum = A_rej
    if active_sorted:
        k0 = 0
        for mask in active_sorted:
            enc = get_enclosure(case, mask, k0)
            cur_level[mask] = k0
            cur_rad[mask] = enc["radius"]
            cur_mid[mask] = enc["mid"]
            calls += 1
            t = child_terms(case, mask, k0)
            terms += t
            term_dps += t * LADDER[k0][0]
            attempt_counts[mask] = 1
            Tsum += enc["radius"]
    coarse_failed = Tsum > E
    recomputations = 0
    rounding_refines = 0
    safety = mp.mpf('1e-90')

    def current_totals():
        T_est = Tsum * (1 + safety) + safety
        re_now = mp.mpf(0)
        im_now = mp.mpf(0)
        for mm in active_sorted:
            mre, mim = cur_mid[mm]
            re_now += mre
            im_now += mim
        return T_est, (re_now, im_now)

    while True:
        T_est, center_now = current_totals()
        need_budget = Tsum > E
        need_cell = False
        if not need_budget and case.mode == "R":
            ok_cell, _, _, _ = rounding_cell_ok(center_now, T_est)
            need_cell = not ok_cell
        if not need_budget and not need_cell:
            break
        # choose largest-radius eligible child; tie by smallest mask
        best = None
        best_r = None
        for mask in active_sorted:
            lvl = cur_level[mask]
            if lvl < k_uni:
                r = cur_rad[mask]
                if best is None or r > best_r or (r == best_r and mask < best):
                    best = mask
                    best_r = r
        if best is None:
            raise RuntimeError("staged failed to meet budget/cell within k_uni: "
                               + case.cid)
        old_r = cur_rad[best]
        new_lvl = cur_level[best] + 1
        enc = get_enclosure(case, best, new_lvl)
        cur_level[best] = new_lvl
        cur_rad[best] = enc["radius"]
        cur_mid[best] = enc["mid"]
        Tsum += enc["radius"] - old_r
        recomputations += 1
        if not need_budget:
            rounding_refines += 1
        calls += 1
        t = child_terms(case, best, new_lvl)
        terms += t
        term_dps += t * LADDER[new_lvl][0]
        attempt_counts[best] = attempt_counts.get(best, 0) + 1
        records.append({"i": best, "act": "refine", "lvl": new_lvl,
                        "r": mp.nstr(enc["radius"], 24)})

    # final accepted records and sum
    re_c = mp.mpf(0)
    im_c = mp.mpf(0)
    max_level_used = 0
    final_levels = {}
    for mask in active_sorted:
        lvl = cur_level[mask]
        final_levels[lvl] = final_levels.get(lvl, 0) + 1
        max_level_used = max(max_level_used, lvl)
        mre, mim = cur_mid[mask]
        re_c += mre
        im_c += mim
        records.append({"i": mask, "act": "eval", "lvl": lvl,
                        "dps": LADDER[lvl][0], "R": LADDER[lvl][1],
                        "r": mp.nstr(cur_rad[mask], 24)})
    # sort records by mask for canonical storage (stage events kept too)
    records.sort(key=lambda d: (d["i"], d["act"], d.get("lvl", -1)))
    T = Tsum * (1 + safety) + safety
    center = (re_c, im_c)
    checks = final_rounding_checks(case, center, T)
    refined_children = sum(1 for m in active_sorted if cur_level[m] > 0)
    mean_dps = (mp.mpf(term_dps) / terms) if terms > 0 else mp.mpf(0)
    # Minimal final-only certificate (no refinement history) for comparison.
    final_records = []
    for mask in rejected:
        final_records.append({"i": mask, "act": "rej_geo",
                              "b": mp.nstr(bounds[mask]["charge"], 24)})
    for mask in active_sorted:
        final_records.append({"i": mask, "act": "eval", "lvl": cur_level[mask],
                              "dps": LADDER[cur_level[mask]][0],
                              "R": LADDER[cur_level[mask]][1],
                              "r": mp.nstr(cur_rad[mask], 24)})
    cert_bytes_final = cert_size_staged(case, final_records, T, center, A_rej)
    return {
        "strategy": "staged",
        "level": max_level_used, "dps": None, "R": None,
        "calls": calls, "terms": terms,
        "term_dps": term_dps,
        "mean_dps_per_term": mean_dps,
        "charge": T,
        "center": center,
        "rejected": len(rejected), "active": len(active),
        "recomputations": recomputations,
        "rounding_refines": rounding_refines,
        "refined_children": refined_children,
        "coarse_pass_failed": bool(coarse_failed),
        "final_levels": final_levels,
        "checks": checks,
        "cert_bytes": cert_size_staged(case, records, T, center, A_rej),
        "cert_bytes_final": cert_bytes_final,
        "stage1_rejected_charge": A_rej,
        "rejected_masks": rejected,
        "active_masks": active_sorted,
        "share_at_decision": share_at_decision,
        "level_attempt_counts": attempt_counts,
        "records": records,
        "uniform_level_cap": k_uni,
    }


# ---------------------------------------------------------------------------
# Test-case suite
# ---------------------------------------------------------------------------

def build_generic(s, mode):
    a_base = [Fraction(1), Fraction(2), Fraction(1, 2), Fraction(3, 2),
              Fraction(1), Fraction(2), Fraction(1, 2), Fraction(3, 2)]
    c_base = [Fraction(1, 3), Fraction(1, 4), Fraction(2, 5), Fraction(1, 3),
              Fraction(3, 7), Fraction(2, 5), Fraction(1, 2), Fraction(3, 4)]
    q2_base = [Fraction(0), Fraction(1, 3), Fraction(0), Fraction(-1, 3),
               Fraction(0), Fraction(1, 3), Fraction(0), Fraction(-1, 3)]
    b_base = [Fraction(1, 5), Fraction(0), Fraction(-1, 5), Fraction(2, 5),
              Fraction(1, 5), Fraction(0), Fraction(-1, 5), Fraction(1, 5)]
    return make_diag_case(f"G_s{s}_{mode}", s, "generic", mode,
                          a_base[:s], c_base[:s], q2_base[:s], b_base[:s])


def build_narrow(s, mode):
    a_base = [Fraction(8)] * 8
    c_base = [Fraction(0)] * 8
    q2_base = [Fraction(0)] * 8
    b_base = [Fraction(1, 7), Fraction(0), Fraction(2, 7), Fraction(1, 7),
              Fraction(0), Fraction(2, 7), Fraction(1, 7), Fraction(0)]
    return make_diag_case(f"N_s{s}_{mode}", s, "narrow", mode,
                          a_base[:s], c_base[:s], q2_base[:s], b_base[:s])


def build_cancel(s, mode, near=False):
    # Coordinate 0: a=2, c=1/2 (+delta for near), linear phase b0=1/2, q2=0.
    # Pairs z_0 <-> 1-z_0 cancel exactly when c_0=1/2.
    a_base = [Fraction(2)] + [Fraction(1)] * 7
    c_base = [Fraction(1, 2)] + [Fraction(1, 3)] * 7
    if near:
        c_base[0] = Fraction(501, 1000)
    q2_base = [Fraction(0)] * 8
    b_base = [Fraction(1, 2)] + [Fraction(1, 5)] * 7
    fam = "cancel_near" if near else "cancel_exact"
    tag = "near" if near else "exact"
    return make_diag_case(f"C_{tag}_s{s}_{mode}", s, fam, mode,
                          a_base[:s], c_base[:s], q2_base[:s], b_base[:s])


def build_wide(s, mode):
    a_base = [Fraction(1, 8)] * 8
    c_base = [Fraction(1, 2)] * 8
    q2_base = [Fraction(0)] * 8
    b_base = [Fraction(1, 5)] * 8
    return make_diag_case(f"W_s{s}_{mode}", s, "wide", mode,
                          a_base[:s], c_base[:s], q2_base[:s], b_base[:s])


def geo_bound_scalar_threshold(a, s, E):
    """Scalar high-precision value (not the certificate) of the geometric bound
    B(a) = f(4a, 1/4)^s for the symmetric threshold control c_j=1/2 all j."""
    with mp.mp.workdps(100):
        lam = mp.mpf(4) * (mp.mpf(a.numerator) / mp.mpf(a.denominator))
        sj = mp.mpf(1) / 4
        pi = mp.pi
        f = mp.exp(-pi * lam * sj * sj) + \
            2 * mp.exp(-pi * lam * (1 - sj) ** 2) / (1 - mp.exp(-2 * pi * lam))
        return f ** s


def tune_threshold(s, mode):
    """Find rational a_below > a_cross > a_above with denominator 10^6 so that
    with c_j=1/2 (all j), a_j=a, the certified Stage-1 bound B satisfies
       B_up(a_below) < share0 < B_lo(a_above),
    with share0 = E_target / 2^s, as close as rational grid allows."""
    J0 = 1 << s
    if mode == "R":
        E = E_ROUND
    else:
        E = mp.power(2, -(P_BITS + 1))
    with mp.mp.workdps(100):
        sigma = E / J0
        ln_sigma = mp.log(sigma)
        # approximate crossing from f ~ exp(-pi*4a/16)
        a_guess = float(16 * (-ln_sigma) / (math.pi * 4 * s))
    Q = 10 ** 6
    # B(a) is decreasing in a.  Search integer k with B(k/Q) < sigma.
    def B_iv(k):
        a = Fraction(k, Q)
        lam = 4 * a
        with iv_dps(GEO_DPS):
            f_iv = geo_factor_iv(lam, Fraction(1, 4))
            prod = mp.iv.mpf(1)
            for _ in range(s):
                prod = prod * f_iv
            return mp.mpf(prod.a), mp.mpf(prod.b)
    k0 = max(1, int(a_guess * Q))
    # bracket
    lo_k = max(1, k0 // 2)
    hi_k = max(2, k0 * 2)
    # ensure lo_k gives B > sigma and hi_k gives B < sigma
    for _ in range(80):
        B_lo_k, B_up_k = B_iv(lo_k)
        if B_lo_k > sigma:
            break
        lo_k = max(1, lo_k // 2)
    for _ in range(80):
        B_lo_k, B_up_k = B_iv(hi_k)
        if B_up_k < sigma:
            break
        hi_k *= 2
    # binary search smallest k in [lo_k, hi_k] with B_up(k/Q) < sigma
    L, H = lo_k, hi_k
    while L < H:
        mid = (L + H) // 2
        blo, bup = B_iv(mid)
        if bup < sigma:
            H = mid
        else:
            L = mid + 1
    k_below = L
    k_above = L - 1
    a_below = Fraction(k_below, Q)
    a_above = Fraction(k_above, Q)
    blo_b, bup_b = B_iv(k_below)
    blo_a, bup_a = B_iv(k_above)
    return {
        "s": s, "mode": mode, "E_target": E, "J0": J0, "sigma": sigma,
        "a_below": a_below, "a_above": a_above,
        "B_below_lo": blo_b, "B_below_up": bup_b,
        "B_above_lo": blo_a, "B_above_up": bup_a,
        "rel_gap_below": (sigma - bup_b) / sigma,
        "rel_gap_above": (blo_a - sigma) / sigma,
        "grid_denom": Q,
    }


def geo_factor_scalar_fraction(a, abs_s_frac, s_power):
    """Scalar high-precision f(4a, abs_s)^s for tuning only (not a certificate)."""
    with mp.mp.workdps(100):
        lam = mp.mpf(4) * (mp.mpf(a.numerator) / mp.mpf(a.denominator))
        sj = mp.mpf(abs_s_frac.numerator) / mp.mpf(abs_s_frac.denominator)
        pi = mp.pi
        f = mp.exp(-pi * lam * sj * sj) + \
            2 * mp.exp(-pi * lam * (1 - sj) ** 2) / (1 - mp.exp(-2 * pi * lam))
        return f ** s_power


def lead_simulation_scalar(s, mode, a):
    """Simulate Stage-1 ascending-bound naive fair-share decisions for the
    asymmetric threshold control c_j=3/10 (leading child mask 0; coordinate
    child distances 3/20 and 7/20).  Returns (leading_rejected, gap_info)."""
    if mode == "R":
        E = E_ROUND
    else:
        E = mp.power(2, -(P_BITS + 1))
    with mp.mp.workdps(100):
        f0 = geo_factor_scalar_fraction(a, Fraction(3, 20), 1)
        f1 = geo_factor_scalar_fraction(a, Fraction(7, 20), 1)
        bounds = []
        for k in range(s + 1):
            cnt = math.comb(s, k)
            B = (f0 ** (s - k)) * (f1 ** k)
            for j in range(cnt):
                bounds.append(B)
        bounds.sort()
        R = mp.mpf(E)
        n = 1 << s
        lead = bounds[-1]
        lead_rej = False
        share_at_lead = None
        for idx, B in enumerate(bounds):
            share = R / n
            if B <= share:
                if idx == len(bounds) - 1:
                    lead_rej = True
                    share_at_lead = share
                R -= B
                n -= 1
            else:
                if idx == len(bounds) - 1:
                    share_at_lead = share
        return lead_rej, lead, share_at_lead


def tune_lead_threshold(s, mode):
    """Find grid rationals a_below (leading child rejected) and a_above
    (leading child not rejected) with denominator Q; leading bound is within a
    few 1e-6 relative of its decision share."""
    Q = 10 ** 6
    # Bracket in k for a=k/Q.  Larger a => smaller bounds => more likely reject.
    if mode == "R":
        E = float(E_ROUND)
    else:
        E = 2.0 ** (-(P_BITS + 1))
    # rough a guess based on single-coordinate scale f0 ~ (E/2^s)^(1/s)
    with mp.mp.workdps(100):
        sigma = (E_ROUND if mode == "R" else mp.power(2, -(P_BITS + 1))) / (1 << s)
        # f0 ~ exp(-pi*4a*(3/20)^2) -> a ~ ln(1/sigma)/(pi*4*9/400*s)
        a_guess = float(mp.log(1 / sigma) / (math.pi * 4 * Fraction(9, 400) * s))
    k0 = max(1, int(a_guess * Q))
    lo_k = max(1, k0 // 2)
    hi_k = max(2, k0 * 2)
    # find bracket: lo not rejected, hi rejected
    for _ in range(60):
        rej, _, _ = lead_simulation_scalar(s, mode, Fraction(lo_k, Q))
        if not rej:
            break
        lo_k = max(1, lo_k // 2)
    for _ in range(60):
        rej, _, _ = lead_simulation_scalar(s, mode, Fraction(hi_k, Q))
        if rej:
            break
        hi_k *= 2
    L, H = lo_k, hi_k
    while L < H:
        mid = (L + H) // 2
        rej, _, _ = lead_simulation_scalar(s, mode, Fraction(mid, Q))
        if rej:
            H = mid
        else:
            L = mid + 1
    k_below = L
    k_above = L - 1
    a_below = Fraction(k_below, Q)
    a_above = Fraction(k_above, Q)
    rej_b, lead_b, share_b = lead_simulation_scalar(s, mode, a_below)
    rej_a, lead_a, share_a = lead_simulation_scalar(s, mode, a_above)
    return {
        "s": s, "mode": mode, "a_below": a_below, "a_above": a_above,
        "lead_below": lead_b, "share_below": share_b,
        "lead_above": lead_a, "share_above": share_a,
        "rel_gap_below": (share_b - lead_b) / share_b,
        "rel_gap_above": (lead_a - share_a) / share_a,
        "grid_denom": Q,
    }


def build_lead_threshold_case(s, mode, below, tune):
    a = tune["a_below"] if below else tune["a_above"]
    a_vals = [a] * s
    c_vals = [Fraction(3, 10)] * s
    q2_vals = [Fraction(0)] * s
    b_vals = [Fraction(0)] * s
    fam = "lead_below" if below else "lead_above"
    cid = f"TL_{'below' if below else 'above'}_s{s}_{mode}"
    return make_diag_case(cid, s, fam, mode, a_vals, c_vals, q2_vals, b_vals)


def build_threshold_case(s, mode, below, tune):
    a = tune["a_below"] if below else tune["a_above"]
    a_vals = [a] * s
    c_vals = [Fraction(1, 2)] * s
    q2_vals = [Fraction(0)] * s
    b_vals = [Fraction(0)] * s
    fam = "thresh_below" if below else "thresh_above"
    cid = f"T_{'below' if below else 'above'}_s{s}_{mode}"
    return make_diag_case(cid, s, fam, mode, a_vals, c_vals, q2_vals, b_vals)


def verify_child_decomposition(cases):
    """Exact rational verification of the parity-split identities used for every
    child parameter set: metric and quadratic phase equality at sample points."""
    for case in cases:
        s = case.s
        xvec = [Fraction((i % 3) - 1) for i in range(s)]
        for mask in range(case.J0):
            eps = case.eps_tuple(mask)
            z = [2 * xvec[i] + eps[i] for i in range(s)]
            ch = case.child_params(mask)
            dv_root = [Fraction(z[i]) - case.c[i] for i in range(s)]
            dv_child = [xvec[i] - ch["c"][i] for i in range(s)]
            g_root = quad_form(case.A, dv_root)
            g_child = quad_form(ch["A"], dv_child)
            q_root = Fraction(1, 2) * quad_form(case.C, [Fraction(v) for v in z]) \
                + sum(case.b[i] * z[i] for i in range(s))
            q_child = Fraction(1, 2) * quad_form(ch["C"], xvec) \
                + sum(ch["b"][i] * xvec[i] for i in range(s)) + ch["k"]
            if g_root != g_child or q_root != q_child:
                return False, case.cid, mask
    return True, None, None


def build_correlated_cases(mode):
    # s = 2 correlated generic control
    A2 = [[Fraction(2), Fraction(1, 2)], [Fraction(1, 2), Fraction(3, 2)]]
    c2 = [Fraction(1, 3), Fraction(2, 5)]
    C2 = [[Fraction(1, 3), Fraction(1, 6)], [Fraction(1, 6), Fraction(-1, 4)]]
    b2 = [Fraction(1, 5), Fraction(-1, 7)]
    case2 = Case(f"X2_corr_{mode}", 2, "correlated", mode, A2, c2, C2, b2)
    # s = 3 correlated generic control
    A3 = [[Fraction(2), Fraction(1, 3), Fraction(0)],
          [Fraction(1, 3), Fraction(3, 2), Fraction(1, 4)],
          [Fraction(0), Fraction(1, 4), Fraction(5, 4)]]
    c3 = [Fraction(1, 3), Fraction(1, 2), Fraction(2, 5)]
    C3 = [[Fraction(1, 2), Fraction(1, 5), Fraction(0)],
          [Fraction(1, 5), Fraction(-1, 3), Fraction(1, 7)],
          [Fraction(0), Fraction(1, 7), Fraction(1, 4)]]
    b3 = [Fraction(1, 3), Fraction(-1, 5), Fraction(1, 7)]
    case3 = Case(f"X3_corr_{mode}", 3, "correlated", mode, A3, c3, C3, b3)
    return [case2, case3]


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    section("C11-20 staged certified precision / rejection toy: setup")
    print("Python:", sys.version.split()[0])
    print("mpmath:", mp.__version__, " interval arithmetic: mpmath.iv (outward rounding)")
    print("Accounting scalar context: mp.mp.dps =", mp.mp.dps)
    print("Precision ladder (level: (interval decimal digits, truncation radius R)):")
    for k, (dps, R) in enumerate(LADDER):
        print(f"  level {k}: dps={dps:2d} (~{dps * 3.3219:6.2f} bits), R={R}")
    print("Stage-1 geometric-bound precision (interval dps):", GEO_DPS)
    print("Reference enclosure precision/radius: dps=%d, R_diag=%d, R_corr=%d"
          % (REF_DPS, REF_R, REF_CORR_R))
    print("Mode R: evaluation budget E=1/4 (C11-04 residue-rounding scale),")
    print("        final certificate = nearest-integer rounding cell containment.")
    print("Mode P: P=%d bits, evaluation budget E=2^{-(P+1)}, final rounding to P bits."
          % P_BITS)
    print()
    print("Certified 1-D geometric factor (Stage 1), for lambda>0, |s|<=1/2:")
    print("  f(lambda,s) = exp(-pi lambda s^2)")
    print("              + 2 exp(-pi lambda (1-|s|)^2) / (1 - exp(-2 pi lambda)),")
    print("  sum_{k in Z} exp(-pi lambda (k-s)^2) <= f(lambda,s).")
    print("Child geometric bound: product of f over coordinates with lambda=4 a_j")
    print("(diagonal) or lambda=1/max_i sum_j |(A_child^{-1})_ij| (correlated).")
    print("Child interval enclosure: finite box floor(c-R)..ceil(c+R) plus explicit")
    print("tail 2 exp(-pi lambda R^2)/(1-exp(-pi lambda(2R+1))), added as a symmetric")
    print("rectangle radius to real and imaginary parts.")
    print()

    # Threshold tuning table (for both modes, s=2..8)
    section("Threshold tuning: leading/all children geometric bound at fair share")
    print("Symmetric controls c_j=1/2 all j, phase 0, equal metric a_j=a all j;")
    print("all J0=2^s child bounds equal B(a)=f(4a,1/4)^s.  Fair share sigma=E/J0.")
    print("Rational grid denominator 10^6; B_low<=B<=B_up certified at dps=60.")
    tunes = {}
    for mode in ("R", "P"):
        for s in range(2, 9):
            tn = tune_threshold(s, mode)
            tunes[(s, mode)] = tn
            print(f"  mode={mode} s={s}: J0={tn['J0']:3d} E={fmt_mp(tn['E_target'],6)} "
                  f"sigma={fmt_mp(tn['sigma'],6)} "
                  f"a_below={tn['a_below']} (gap {fmt_mp(tn['rel_gap_below'],3)}) "
                  f"a_above={tn['a_above']} (gap {fmt_mp(tn['rel_gap_above'],3)})")
            check(tn["B_below_up"] < tn["sigma"], f"threshold below certified s={s} {mode}")
            check(tn["B_above_lo"] > tn["sigma"], f"threshold above certified s={s} {mode}")
            # closeness: relative gap < 1e-3 (grid limited, typically ~1e-4)
            check(0 < tn["rel_gap_below"] < mp.mpf('1e-2'),
                  f"threshold below close s={s} {mode}")
            check(0 < tn["rel_gap_above"] < mp.mpf('1e-2'),
                  f"threshold above close s={s} {mode}")

    print()
    print("Asymmetric leading-contribution threshold controls: c_j=3/10 all j,")
    print("phase 0, equal a_j=a; child coordinate distances are 3/20 (eps_j=0,")
    print("leading mask 0) and 7/20 (eps_j=1).  Stage-1 fair-share simulation over")
    print("all 2^s bounds; leading bound B_lead is tuned across its decision share.")
    tunes_lead = {}
    for mode in ("R", "P"):
        for s in range(2, 9):
            tn = tune_lead_threshold(s, mode)
            tunes_lead[(s, mode)] = tn
            print(f"  mode={mode} s={s}: a_below={tn['a_below']} "
                  f"(gap {fmt_mp(tn['rel_gap_below'], 3)}) "
                  f"a_above={tn['a_above']} (gap {fmt_mp(tn['rel_gap_above'], 3)}) "
                  f"leading_B_below={fmt_mp(tn['lead_below'], 6)} "
                  f"share_below={fmt_mp(tn['share_below'], 6)} "
                  f"leading_B_above={fmt_mp(tn['lead_above'], 6)} "
                  f"share_above={fmt_mp(tn['share_above'], 6)}")
            check(0 < tn["rel_gap_below"] < mp.mpf('1e-2'),
                  f"lead threshold below close s={s} {mode}")
            check(0 < tn["rel_gap_above"] < mp.mpf('1e-2'),
                  f"lead threshold above close s={s} {mode}")

    # Build all cases
    section("Building and running cases")
    cases = []
    for mode in ("R", "P"):
        for s in range(2, 9):
            cases.append(build_generic(s, mode))
            cases.append(build_narrow(s, mode))
            cases.append(build_cancel(s, mode, near=False))
            cases.append(build_cancel(s, mode, near=True))
            cases.append(build_wide(s, mode))
            cases.append(build_threshold_case(s, mode, True, tunes[(s, mode)]))
            cases.append(build_threshold_case(s, mode, False, tunes[(s, mode)]))
            cases.append(build_lead_threshold_case(s, mode, True, tunes_lead[(s, mode)]))
            cases.append(build_lead_threshold_case(s, mode, False, tunes_lead[(s, mode)]))
    for mode in ("R", "P"):
        cases.extend(build_correlated_cases(mode))

    dec_ok, dec_cid, dec_mask = verify_child_decomposition(cases)
    check(dec_ok, f"exact parity-split decomposition identities ({dec_cid}, {dec_mask})")
    print("Exact rational parity-split identity verification over all cases/masks:",
          dec_ok, "(failed at", dec_cid, dec_mask, ")")

    results = []
    case_by_id = {}
    t_run0 = time.perf_counter()
    for idx, case in enumerate(cases):
        case_by_id[case.cid] = case
        compute_geo_bounds(case)
        k_uni, radii = choose_uniform_level(case)
        uni = run_uniform(case, k_uni, radii)
        uni["cert_bytes_final"] = uni["cert_bytes"]
        st = run_staged(case, k_uni)
        ref_full = reference_enclosure(case)
        ref = {"radius": ref_full["radius"], "mid": ref_full["mid"]}

        # ----- certified assertions -----
        E = case.E_target
        check(uni["charge"] < E, f"{case.cid}: uniform total charge < E")
        check(st["charge"] <= E, f"{case.cid}: staged total charge <= E")
        check(uni["checks"]["total_ok"], f"{case.cid}: uniform total_ok")
        check(st["checks"]["total_ok"], f"{case.cid}: staged total_ok")
        check(uni["checks"]["cell_ok"] if case.mode == "R" else uni["checks"]["final_ok"],
              f"{case.cid}: uniform final rounding")
        check(st["checks"]["cell_ok"] if case.mode == "R" else st["checks"]["final_ok"],
              f"{case.cid}: staged final rounding")
        # no precision beyond uniform cap
        if st["final_levels"]:
            check(max(st["final_levels"]) <= k_uni,
                  f"{case.cid}: staged never exceeds uniform level")
        # Every Stage-1 rejection decision must satisfy the certified share test.
        for m in st.get("rejected_masks", []):
            check(case.bounds[m]["charge"] <= st["share_at_decision"][m],
                  f"{case.cid}: rejected mask {m} charge <= decision share")
        # Stage-1 threshold logic for threshold controls
        if case.family == "thresh_below":
            check(st["rejected"] == case.J0 and st["calls"] == 0 and st["active"] == 0,
                  f"{case.cid}: all children rejected at 0 call")
            check(all(st["share_at_decision"][m] >= case.bounds[m]["charge"]
                      for m in st["rejected_masks"]),
                  f"{case.cid}: below-threshold decisions certified")
            check(st["checks"]["cell_ok"] if case.mode == "R" else st["checks"]["final_ok"],
                  f"{case.cid}: zero sum rounds to 0")
        if case.family == "thresh_above":
            check(st["rejected"] == 0 and st["active"] == case.J0,
                  f"{case.cid}: no child rejected above threshold")
            check(all(case.bounds[m]["up"] > E / case.J0
                      for m in range(case.J0)),
                  f"{case.cid}: above-threshold bound > initial share")
        if case.family in ("lead_below", "lead_above"):
            lead_mask = 0   # all eps_j = 0, unique largest Stage-1 bound
            lead_rejected = lead_mask in st.get("rejected_masks", [])
            if case.family == "lead_below":
                check(lead_rejected, f"{case.cid}: leading child rejected just below threshold")
                check(case.bounds[lead_mask]["charge"] <=
                      st["share_at_decision"][lead_mask],
                      f"{case.cid}: leading rejected charge <= decision share")
                check(st["rejected"] == case.J0 and st["calls"] == 0,
                      f"{case.cid}: all children rejected at zero calls")
            else:
                check((not lead_rejected) and lead_mask in st["active_masks"],
                      f"{case.cid}: leading child active just above threshold")
                check(st["rejected"] == case.J0 - 1 and st["active"] == 1,
                      f"{case.cid}: exactly the leading child remains active")
                check(case.bounds[lead_mask]["charge"] >
                      E - st["stage1_rejected_charge"],
                      f"{case.cid}: leading bound exceeds residual budget after satellites")
            check(st["checks"]["cell_ok"] if case.mode == "R" else st["checks"]["final_ok"],
                  f"{case.cid}: final rounding certified")
        # exact cancellation reference near zero
        if case.family == "cancel_exact":
            check(abs(ref["mid"][0]) + abs(ref["mid"][1]) < mp.mpf('1e-40'),
                  f"{case.cid}: exact cancellation reference ~ 0")
            # Interval-midpoint centers can be ~1e-10 at coarse phase rounding;
            # the rigorous statements are |center| <= charge and ref ~ 0.
            check(abs(uni["center"][0]) + abs(uni["center"][1]) < mp.mpf('1e-6') and
                  abs(uni["center"][0]) + abs(uni["center"][1]) <= uni["charge"] + mp.mpf('1e-60'),
                  f"{case.cid}: exact cancellation uniform center near 0 and <= charge")
            check(abs(st["center"][0]) + abs(st["center"][1]) < mp.mpf('1e-6') and
                  abs(st["center"][0]) + abs(st["center"][1]) <= st["charge"] + mp.mpf('1e-60'),
                  f"{case.cid}: exact cancellation staged center near 0 and <= charge")
        # Empirical (auxiliary) containment checks against high-precision reference
        for strat_name, res in (("uniform", uni), ("staged", st)):
            c_re, c_im = res["center"]
            r_re, r_im = ref["mid"]
            dist = mp.sqrt((c_re - r_re) ** 2 + (c_im - r_im) ** 2)
            # both certified balls contain the true value; check overlap/containment
            ok = dist + ref["radius"] <= res["charge"] + mp.mpf('1e-60')
            check(ok, f"{case.cid}: {strat_name} certified ball contains reference ball")
            if case.mode == "R":
                # reference midpoint is inside the same rounding cell
                lo = c_re - res["charge"]
                hi = c_re + res["charge"]
                check(lo <= r_re <= hi, f"{case.cid}: {strat_name} reference in final real interval")
            if not ok:
                print("    containment failure:", case.cid, strat_name,
                      fmt_mp(dist, 5), fmt_mp(ref["radius"], 5), fmt_mp(res["charge"], 5))

        saved_calls = 1 - mp.mpf(st["calls"]) / uni["calls"]
        saved_terms = 1 - mp.mpf(st["terms"]) / uni["terms"] if uni["terms"] else mp.mpf(0)
        results.append({
            "case": case, "uniform": uni, "staged": st, "ref": ref,
            "k_uni": k_uni,
            "saved_calls": saved_calls, "saved_terms": saved_terms,
        })
        # Free per-case interval caches to keep peak memory small.
        case._enclosure_cache.clear()
        case._factor_cache.clear()
        case._child_cache.clear()
    t_run1 = time.perf_counter()
    print(f"Ran {len(cases)} cases in {t_run1 - t_run0:.3f} s")
    print(f"Certified/auxiliary assertions so far: {PASS} passed, {FAIL} failed")

    # -----------------------------------------------------------------------
    # Detailed tables
    # -----------------------------------------------------------------------
    section("Mode R (E=1/4, nearest-integer rounding cell) per-case results")
    header = ("case", "s", "family", "kU", "dpsU/RU", "U.calls", "S.rej", "S.act",
              "S.calls", "refine", "failed0", "saveCalls", "saveTerms",
              "U.charge", "S.charge", "S.budget%", "certU", "certS", "round")
    print("%-18s %2s %-12s %2s %-7s %6s %5s %5s %7s %6s %7s %9s %9s %10s %10s %8s %6s %6s %5s" % header)
    for mode in ("R",):
        for r in results:
            c = r["case"]
            if c.mode != mode:
                continue
            u, st = r["uniform"], r["staged"]
            dps_u, R_u = LADDER[r["k_uni"]]
            print("%-18s %2d %-12s %2d %2d/%-4d %6d %5d %5d %7d %6d %7s %9s %9s %10s %10s %8s %6d %6d %5s" % (
                c.cid, c.s, c.family, r["k_uni"], dps_u, R_u,
                u["calls"], st["rejected"], st["active"], st["calls"],
                st["recomputations"], str(st["coarse_pass_failed"]),
                fmt_mp(r["saved_calls"], 4), fmt_mp(r["saved_terms"], 4),
                fmt_mp(u["charge"], 6), fmt_mp(st["charge"], 6),
                fmt_mp(100 * st["charge"] / c.E_target, 8),
                u["cert_bytes"], st["cert_bytes"],
                str(st["checks"]["cell_ok"])))

    section("Mode P (P=32 bits, E_eval=2^{-33}) per-case results")
    print("%-18s %2s %-12s %2s %-7s %6s %5s %5s %7s %6s %7s %9s %9s %10s %10s %8s %6s %6s %5s" % header)
    for r in results:
        c = r["case"]
        if c.mode != "P":
            continue
        u, st = r["uniform"], r["staged"]
        dps_u, R_u = LADDER[r["k_uni"]]
        print("%-18s %2d %-12s %2d %2d/%-4d %6d %5d %5d %7d %6d %7s %9s %9s %10s %10s %8s %6d %6d %5s" % (
            c.cid, c.s, c.family, r["k_uni"], dps_u, R_u,
            u["calls"], st["rejected"], st["active"], st["calls"],
            st["recomputations"], str(st["coarse_pass_failed"]),
            fmt_mp(r["saved_calls"], 4), fmt_mp(r["saved_terms"], 4),
            fmt_mp(u["charge"], 6), fmt_mp(st["charge"], 6),
            fmt_mp(100 * st["charge"] / c.E_target, 8),
            u["cert_bytes"], st["cert_bytes"],
            str(st["checks"]["cell_ok"] if c.mode == "R" else st["checks"]["final_ok"])))

    # Level distribution for nontrivial cases
    section("Staged accepted-level distribution and failed low-precision passes")
    print("case               kU  levels accepted (level:count)      att-before-accept>1  refine  failed0  mean_dps(U) mean_dps(S)")
    for r in results:
        c = r["case"]
        st = r["staged"]
        if st["active"] == 0:
            lv = "none (all rejected)"
        else:
            lv = ",".join(f"{k}:{v}" for k, v in sorted(st["final_levels"].items()))
        n_multi = sum(1 for m, cnt in st["level_attempt_counts"].items() if cnt > 1)
        dps_u = LADDER[r["k_uni"]][0]
        md_s = st["mean_dps_per_term"] if st["terms"] else mp.mpf(0)
        print("%-18s %2d  %-36s %20d %7d %8s %11d %11s" % (
            c.cid, r["k_uni"], lv, n_multi, st["recomputations"],
            str(st["coarse_pass_failed"]), dps_u, fmt_mp(md_s, 4)))

    # -----------------------------------------------------------------------
    # Threshold controls detail
    # -----------------------------------------------------------------------
    section("Threshold controls: geometric bound vs evolving global fair share")
    print("Below-threshold case: all children rejected at zero evaluations.")
    print("Above-threshold case: no child rejected; all children evaluated.")
    print("case               leading-status  B_lead(charge)  initial_share   calls  rejected  charge        rounding")
    for r in results:
        c = r["case"]
        if c.family not in ("thresh_below", "thresh_above", "lead_below", "lead_above"):
            continue
        st = r["staged"]
        b0 = c.bounds[0]
        initial_share = c.E_target / c.J0
        below = c.family.endswith("_below")
        lead_rej = 0 in st.get("rejected_masks", [])
        status = "rejected" if lead_rej else "active"
        print("%-18s %-15s %-15s %-15s %5d %8d  %-13s %s" % (
            c.cid, status, fmt_mp(b0["charge"], 8), fmt_mp(initial_share, 8),
            st["calls"], st["rejected"], fmt_mp(st["charge"], 8),
            str(st["checks"]["cell_ok"] if c.mode == "R" else st["checks"]["final_ok"])))
        if below:
            ratio = st["stage1_rejected_charge"] / c.E_target
            check(ratio <= 1, f"{c.cid}: rejected charge ledger <= E")
        if c.family in ("thresh_above", "lead_above"):
            if c.family == "thresh_above":
                check(c.bounds[0]["up"] > initial_share,
                      f"{c.cid}: first child above initial share")

    # -----------------------------------------------------------------------
    # Cost accounting aggregates
    # -----------------------------------------------------------------------
    section("Cost accounting aggregates by mode and family")
    print("Charged work model: 1 child call = 1 recursive child evaluation; terms =")
    print("lattice term evaluations (separable: sum of 1-D box lengths per child call;")
    print("correlated: product of box lengths); term_dps = terms * interval dps.")
    print()
    print("%-4s %-12s %3s %8s %8s %8s %8s %9s %9s %9s %10s %10s %9s %9s %9s" % (
        "mode", "family", "n", "U.calls", "S.calls", "U.terms", "S.terms",
        "saveCalls", "saveTerms", "saveTD", "U.charge", "S.charge",
        "certU", "certS", "certSmin"))
    groups = {}
    for r in results:
        key = (r["case"].mode, r["case"].family)
        groups.setdefault(key, []).append(r)
    for key in sorted(groups):
        rs = groups[key]
        Uc = sum(r["uniform"]["calls"] for r in rs)
        Sc = sum(r["staged"]["calls"] for r in rs)
        Ut = sum(r["uniform"]["terms"] for r in rs)
        St = sum(r["staged"]["terms"] for r in rs)
        Utd = sum(r["uniform"]["term_dps"] for r in rs)
        Std = sum(r["staged"]["term_dps"] for r in rs)
        Uce = sum(r["uniform"]["cert_bytes"] for r in rs)
        Sce = sum(r["staged"]["cert_bytes"] for r in rs)
        Sce_min = sum(r["staged"]["cert_bytes_final"] for r in rs)
        Uq = sum(r["uniform"]["charge"] for r in rs)
        Sq = sum(r["staged"]["charge"] for r in rs)
        print("%-4s %-12s %3d %8d %8d %8d %8d %9s %9s %9s %10s %10s %9d %9d %9d" % (
            key[0], key[1], len(rs), Uc, Sc, Ut, St,
            fmt_mp(1 - mp.mpf(Sc) / Uc, 4) if Uc else "n/a",
            fmt_mp(1 - mp.mpf(St) / Ut, 4) if Ut else "n/a",
            fmt_mp(1 - mp.mpf(Std) / Utd, 4) if Utd else "n/a",
            fmt_mp(Uq, 5), fmt_mp(Sq, 5), Uce, Sce, Sce_min))
    print()
    # By mode and dimension
    print("Aggregates by mode and dimension s (all families):")
    print("%-4s %2s %3s %7s %7s %9s %9s %9s %10s %10s" % (
        "mode", "s", "n", "U.calls", "S.calls", "saveCalls", "saveTerms",
        "saveTD", "rejects", "certRatio"))
    for mode in ("R", "P"):
        for s in range(2, 9):
            rs = [r for r in results if r["case"].mode == mode and r["case"].s == s]
            if not rs:
                continue
            Uc = sum(r["uniform"]["calls"] for r in rs)
            Sc = sum(r["staged"]["calls"] for r in rs)
            Ut = sum(r["uniform"]["terms"] for r in rs)
            St = sum(r["staged"]["terms"] for r in rs)
            Utd = sum(r["uniform"]["term_dps"] for r in rs)
            Std = sum(r["staged"]["term_dps"] for r in rs)
            rej = sum(r["staged"]["rejected"] for r in rs)
            Uce = sum(r["uniform"]["cert_bytes"] for r in rs)
            Sce = sum(r["staged"]["cert_bytes_final"] for r in rs)
            print("%-4s %2d %3d %7d %7d %9s %9s %9s %10d %10s" % (
                mode, s, len(rs), Uc, Sc,
                fmt_mp(1 - mp.mpf(Sc) / Uc, 4),
                fmt_mp(1 - mp.mpf(St) / Ut, 4),
                fmt_mp(1 - mp.mpf(Std) / Utd, 4),
                rej, fmt_mp(mp.mpf(Sce) / Uce, 4)))
    print()
    # Overall totals per mode
    print("Totals per mode (all families, all dimensions):")
    for mode in ("R", "P"):
        rs = [r for r in results if r["case"].mode == mode]
        Uc = sum(r["uniform"]["calls"] for r in rs)
        Sc = sum(r["staged"]["calls"] for r in rs)
        Ut = sum(r["uniform"]["terms"] for r in rs)
        St = sum(r["staged"]["terms"] for r in rs)
        Ucalls_rej = sum(r["staged"]["rejected"] for r in rs)
        Uc_ref = sum(r["staged"]["recomputations"] for r in rs)
        Utd = sum(r["uniform"]["term_dps"] for r in rs)
        Std = sum(r["staged"]["term_dps"] for r in rs)
        Uce = sum(r["uniform"]["cert_bytes"] for r in rs)
        Sce = sum(r["staged"]["cert_bytes"] for r in rs)
        Sce_min = sum(r["staged"]["cert_bytes_final"] for r in rs)
        print("  mode %s: cases=%d  calls U=%d S=%d (saved %s)  terms U=%d S=%d (saved %s)  "
              "term_dps U=%d S=%d (saved %s)" % (
                  mode, len(rs), Uc, Sc, fmt_mp(1 - mp.mpf(Sc) / Uc, 4),
                  Ut, St, fmt_mp(1 - mp.mpf(St) / Ut, 4),
                  Utd, Std, fmt_mp(1 - mp.mpf(Std) / Utd, 4)))
        print("          staged Stage-1 rejected=%d  recomputations=%d  "
              "cert bytes U=%d S_trace=%d (ratio %s) S_final=%d (ratio %s)  "
              "failed coarse passes=%d" % (
                  Ucalls_rej, Uc_ref, Uce, Sce, fmt_mp(mp.mpf(Sce) / Uce, 4),
                  Sce_min, fmt_mp(mp.mpf(Sce_min) / Uce, 4),
                  sum(1 for r in rs if r["staged"]["coarse_pass_failed"])))

    # -----------------------------------------------------------------------
    # Stopping-rule verdict
    # -----------------------------------------------------------------------
    section("Stopping-rule assessment by family and mode")
    print("%-4s %-12s %3s %10s %10s %10s %10s" % (
        "mode", "family", "n", "minSaveC", "maxSaveC", "minSaveT", "maxSaveT"))
    fam_summary = {}
    for key in sorted(groups):
        rs = groups[key]
        svc = [r["saved_calls"] for r in rs]
        svt = [r["saved_terms"] for r in rs]
        fam_summary[key] = (min(svc), max(svc), min(svt), max(svt),
                            sum(svc) / len(svc), sum(svt) / len(svt))
        print("%-4s %-12s %3d %10s %10s %10s %10s" % (
            key[0], key[1], len(rs), fmt_mp(min(svc), 4), fmt_mp(max(svc), 4),
            fmt_mp(min(svt), 4), fmt_mp(max(svt), 4)))
    print()
    # difficult controls: wide, cancel_exact, cancel_near, correlated in mode P;
    # plus wide/cancel in mode R.
    print("Verdict logic:")
    print("  EASY/rejection-heavy criterion: mean saved calls >= 20% and no case worse than uniform.")
    print("  DIFFICULT criterion: any family where staged calls > uniform calls on at least one dim.")
    for mode in ("R", "P"):
        for fam in ("generic", "narrow", "cancel_exact", "cancel_near", "wide",
                    "correlated", "thresh_below", "thresh_above",
                    "lead_below", "lead_above"):
            rs = groups.get((mode, fam), [])
            if not rs:
                continue
            worse = [r for r in rs if r["staged"]["calls"] > r["uniform"]["calls"]]
            better = [r for r in rs if r["staged"]["calls"] < r["uniform"]["calls"]]
            eq = [r for r in rs if r["staged"]["calls"] == r["uniform"]["calls"]]
            print(f"  mode={mode} family={fam:<12}: better={len(better)} equal={len(eq)} "
                  f"worse={len(worse)} mean_saved_calls={fmt_mp(sum(r['saved_calls'] for r in rs)/len(rs),4)}")
    # Overall stopping verdict
    difficult = []
    for mode in ("R", "P"):
        for fam in ("wide", "cancel_exact", "cancel_near"):
            difficult.extend(groups.get((mode, fam), []))
    hard_worse = sum(1 for r in difficult if r["staged"]["calls"] > r["uniform"]["calls"])
    hard_mean_saved = sum(r["saved_calls"] for r in difficult) / len(difficult)
    print()
    print(f"Difficult control set (wide + exact/near cancel, both modes): n={len(difficult)}, "
          f"cases with staged calls > uniform calls = {hard_worse}/{len(difficult)}, "
          f"mean saved calls = {fmt_mp(hard_mean_saved, 4)}")
    print("Stopping rule: stop using staged refinement on difficult controls where coarse")
    print("bounds stay large / repeated work exceeds uniform; retain only certified Stage-1")
    print("geometric rejection (zero-eval drops) and global-budget acceptance when cheap.")
    check(hard_worse > 0, "stopping rule triggered on difficult control set")
    check(hard_mean_saved < mp.mpf('0.2'), "difficult control set mean saving small or negative")

    # final rounding / ledger summary assertions
    section("Final ledger, rounding and reference containment summary")
    n_uniform_cell = sum(1 for r in results
                         if (r["uniform"]["checks"]["cell_ok"] if r["case"].mode == "R"
                             else r["uniform"]["checks"]["final_ok"]))
    n_staged_cell = sum(1 for r in results
                        if (r["staged"]["checks"]["cell_ok"] if r["case"].mode == "R"
                            else r["staged"]["checks"]["final_ok"]))
    print(f"Uniform final-rounding certificates: {n_uniform_cell}/{len(results)}")
    print(f"Staged  final-rounding certificates: {n_staged_cell}/{len(results)}")
    check(n_uniform_cell == len(results), "all uniform final rounding certificates")
    check(n_staged_cell == len(results), "all staged final rounding certificates")
    max_budget_frac_U = max(r["uniform"]["charge"] / r["case"].E_target for r in results)
    max_budget_frac_S = max(r["staged"]["charge"] / r["case"].E_target for r in results)
    print("max uniform charge / E_target =", fmt_mp(max_budget_frac_U, 10))
    print("max staged  charge / E_target =", fmt_mp(max_budget_frac_S, 10))
    check(max_budget_frac_S <= 1, "global budget respected on every staged case")
    # exact-cancel check strongest empirical check
    print("Exact-cancel mode R/P cases reference residual max |mid| (auxiliary):",
          fmt_mp(max(abs(r["ref"]["mid"][0]) + abs(r["ref"]["mid"][1])
                     for r in results if r["case"].family == "cancel_exact"), 6))

    # Sample final certificates for threshold s=8 mode R and narrow s=8 mode P
    section("Selected certificate transcript examples")
    for cid in ("T_below_s8_R", "T_above_s8_R", "N_s8_P", "W_s8_P", "C_exact_s8_P"):
        case = case_by_id.get(cid)
        if case is None:
            continue
        r = next(rr for rr in results if rr["case"].cid == cid)
        st = r["staged"]
        u = r["uniform"]
        print(f"\n[{cid}] E_target={fmt_mp(case.E_target, 8)} J0={case.J0} k_uni={r['k_uni']}")
        print(f"  uniform: calls={u['calls']} terms={u['terms']} charge={fmt_mp(u['charge'], 10)} "
              f"cert_bytes={u['cert_bytes']} rounding={checks_summary(u['checks'])}")
        print(f"  staged : rejected={st['rejected']} active={st['active']} calls={st['calls']} "
              f"terms={st['terms']} refine={st['recomputations']} "
              f"charge={fmt_mp(st['charge'], 10)} cert_bytes={st['cert_bytes']} "
              f"cert_final={st['cert_bytes_final']}")
        print(f"           final_levels={st['final_levels']} rounding={checks_summary(st['checks'])}")
        if st["rejected"]:
            m = st["rejected_masks"][0]
            print(f"           first rejected mask={m}: B_charge={fmt_mp(case.bounds[m]['charge'], 10)} "
                  f"<= share_at_decision={fmt_mp(st['share_at_decision'][m], 10)}")
        if st["active"]:
            m = st["active_masks"][0]
            lvl = next((rec["lvl"] for rec in st["records"]
                        if rec["i"] == m and rec["act"] == "eval"), None)
            enc = get_enclosure(case, m, lvl)
            print(f"           first active mask={m}: accepted level={lvl}, "
                  f"radius={fmt_mp(enc['radius'], 10)}, mid=({fmt_mp(enc['mid'][0], 8)}, "
                  f"{fmt_mp(enc['mid'][1], 8)})")

    # -----------------------------------------------------------------------
    # Runtime, memory, final summary
    # -----------------------------------------------------------------------
    section("Runtime and assertion summary")
    t_end = time.perf_counter()
    cur_mem, peak_mem = tracemalloc.get_traced_memory()
    print("Total deterministic script runtime: %.3f s" % (t_end - T_START))
    print("Peak traced Python memory: %.3f MiB" % (peak_mem / (1024 * 1024)))
    print("Assertions: %d passed, %d failed" % (PASS, FAIL))
    if FAIL:
        print("FAILED MESSAGES:")
        for m in FAIL_MSGS[:50]:
            print("  ", m)
    print()
    print("Scope / non-claims:")
    print("  - Certified proof rests on mpmath.iv outward-rounded interval arithmetic,")
    print("    explicit geometric tail bounds, exact rational Stage-1 bounds, and the")
    print("    asserted global ledger inequalities; reference enclosures are an")
    print("    independent auxiliary check (empirical), not part of the proof.")
    print("  - Separable instances are a feasible scaled surrogate for s=2..8 recursive")
    print("    child calls; correlated controls s=2,3 test the non-separable box bound.")
    print("  - No O(n^(1/3)), ECDLP, or asymptotic/leading-constant claim is made.")
    return 0 if FAIL == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
