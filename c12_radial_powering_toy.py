#!/usr/bin/env python3
"""
c12_radial_powering_toy.py

C12-19 exact toy: sum radial geometric weights by powering the pair
    (u^m, 1 + u + ... + u^{m-1})
via block concatenation, in truncated rings R[t]/(t^(K+1)) and in
auxiliary-prime evaluation rings.

Deterministic; standard library only; reuses codex9_interpolation_check.py
(ring, truncated series, interpolation helpers) without modifying it.

Fixtures reuse the C11-01 characteristic-3 p^e ring GR(27,5) and the C11-01
F3/F4 unit series U0 = 1 + t + 3 X t^2, V = 1 + t, W = 1 + t + 3 X t^2.
No full Zhang evaluator, no elliptic curve, no discrete-log tables for the
frequency coefficient are claimed.  All arithmetic is exact.
"""

import sys
import time
import tracemalloc
import gc
from math import log2

sys.path.insert(0, ".")
import codex9_interpolation_check as c9

# ---------------------------------------------------------------------------
# Global counters
# ---------------------------------------------------------------------------

ASSERT_PASS = 0
ASSERT_FAIL = 0
FAIL_MESSAGES = []
LOW_COEFF_EQ = 0
LOW_COEFF_REJ = 0
NEG_CONTROLS = 0
AUX_RESIDUE_EQ = 0
AUX_CHECK_POINT_EQ = 0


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
# Counting ring wrapper around c9.Ring
# ---------------------------------------------------------------------------

class CountingRing(c9.Ring):
    def __init__(self, base):
        self.__dict__.update(base.__dict__.copy())
        self.cnt = {'mul': 0, 'add': 0, 'sub': 0, 'smul': 0, 'inv': 0}

    def reset_counts(self):
        for k in self.cnt:
            self.cnt[k] = 0

    def snap(self):
        return dict(self.cnt)

    def mul(self, a, b):
        self.cnt['mul'] += 1
        return c9.Ring.mul(self, a, b)

    def add(self, a, b):
        self.cnt['add'] += 1
        return c9.Ring.add(self, a, b)

    def sub(self, a, b):
        self.cnt['sub'] += 1
        return c9.Ring.sub(self, a, b)

    def smul(self, c, a):
        self.cnt['smul'] += 1
        return c9.Ring.smul(self, c, a)

    def inv(self, a):
        self.cnt['inv'] += 1
        return c9.Ring.inv(self, a)


def ring_diff(a, b):
    return {k: a[k] - b[k] for k in a}


def ring_add_stats(dst, src):
    for k in dst:
        dst[k] += src.get(k, 0)


# ---------------------------------------------------------------------------
# Pair block concatenation over any ring-like object S with
# zero, one, add, mul, eq
# ---------------------------------------------------------------------------

class ScalarRing:
    def __init__(self, R):
        self.R = R
        self.zero = R.zero
        self.one = R.one

    def add(self, a, b):
        return self.R.add(a, b)

    def mul(self, a, b):
        return self.R.mul(a, b)

    def eq(self, a, b):
        return self.R.eq(a, b)


class TruncSeriesRing:
    """Truncated series ring S[t]/(t^(K+1)), series as length K+1 lists."""

    def __init__(self, R, K):
        self.R = R
        self.K = K
        self.zero = [R.zero] * (K + 1)
        self.one = [R.one] + [R.zero] * K
        self.stats = {'mul': 0, 'add': 0, 'smul': 0, 'inv': 0}

    def reset_stats(self):
        for k in self.stats:
            self.stats[k] = 0

    def snap(self):
        return dict(self.stats)

    def add(self, a, b):
        self.stats['add'] += 1
        return [self.R.add(x, y) for x, y in zip(a, b)]

    def eq(self, a, b):
        return len(a) == len(b) and all(self.R.eq(x, y) for x, y in zip(a, b))

    def mul(self, a, b):
        self.stats['mul'] += 1
        return c9.s_mul(self.R, a, b, self.K)

    def smul(self, c, a):
        self.stats['smul'] += 1
        return c9.s_smul(self.R, c, a)

    def inv(self, a):
        self.stats['inv'] += 1
        return c9.s_inv(self.R, a, self.K)

    def pow_unit(self, a, n):
        """Signed integer power, counting series multiplications honestly."""
        if n == 0:
            return list(self.one)
        if n < 0:
            a = self.inv(a)
            n = -n
        a = list(a[:self.K + 1])
        if n == 1:
            return a
        res = None
        base = a
        while n > 0:
            if n & 1:
                res = list(base) if res is None else self.mul(res, base)
            n >>= 1
            if n:
                base = self.mul(base, base)
        return res

    def from_const(self, elem):
        return [elem] + [self.R.zero] * self.K


def geom_pair(S, u, m):
    """Binary left-to-right block powering of B_1(u)=(u,1).
    Returns ((u^m, sum_{i<m} u^i), stats).
    Specialized squaring uses 2 mults + 1 add; appending B_1 uses 1 mult + 1 add.
    Works for m=0, u=0, u=1, nonunits, zero divisors.
    """
    st = {'mults': 0, 'adds': 0, 'squares': 0, 'appends': 0}
    if m == 0:
        return (S.one, S.zero), st
    a, b = u, S.one
    bits = bin(m)[3:]
    for bit in bits:
        ab = S.mul(a, b)
        st['mults'] += 1
        b_new = S.add(b, ab)
        st['adds'] += 1
        a_new = S.mul(a, a)
        st['mults'] += 1
        st['squares'] += 1
        a, b = a_new, b_new
        if bit == '1':
            b_new = S.add(b, a)
            st['adds'] += 1
            a_new = S.mul(a, u)
            st['mults'] += 1
            st['appends'] += 1
            a, b = a_new, b_new
    return (a, b), st


def pair_star(S, P, Q):
    a, b = P
    c, d = Q
    return (S.mul(a, c), S.add(b, S.mul(a, d)))


def direct_geom(S, u, m):
    """Naive sequential reference pair (m mults, m adds for m>=1)."""
    p = S.one
    s = S.zero
    for _ in range(m):
        s = S.add(s, p)
        p = S.mul(p, u)
    return (p, s)


def geom_pair_counts_formula(m):
    if m == 0:
        return 0, 0
    fl = m.bit_length() - 1
    pc = bin(m).count('1')
    return 2 * fl + (pc - 1), fl + (pc - 1)


# ---------------------------------------------------------------------------
# Section 1: scalar and truncated-series pair identities
# ---------------------------------------------------------------------------

def test_pair_identities():
    global LOW_COEFF_EQ, NEG_CONTROLS
    section("SECTION 1: block-concatenation pair identities in zero-divisor rings")

    Rz27 = c9.Ring(3, 2, 1, [0])          # literal Z/27Z
    R25, f25 = c9.make_ring(3, 2, 5)      # GR(27,5), C11-01 ring
    print("Rings: literal Z/27 (p=3,e=2,m=1,M0=27); GR(27,5) f~_lo=%s, M0=%d, |k*|=%d"
          % (R25.f_lo, R25.M, R25.p ** R25.m - 1))
    check(Rz27.M == 27 and R25.M == 27 and R25.p ** R25.m - 1 == 242,
          "ring fixtures should be Z/27 and GR(27,5)")

    X5 = (0, 1, 0, 0, 0)
    elts_z27 = [
        ('0', Rz27.zero), ('1', Rz27.one),
        ('3_nonunit', Rz27.from_int(3)), ('2_unit', Rz27.from_int(2)),
    ]
    elts_gr = [
        ('0', R25.zero), ('1', R25.one),
        ('3_nonunit', R25.from_int(3)),
        ('3X_nonunit', R25.smul(3, X5)),
        ('X_unit', X5), ('2_unit', R25.from_int(2)),
    ]
    check(not R25.is_unit(R25.from_int(3)) and not R25.is_unit(R25.smul(3, X5)),
          "3 and 3X should be nonunits in GR(27,5)")
    check(R25.is_unit(X5), "X should be a unit in GR(27,5) (residue field)")

    total_cases = 0
    total_concat = 0
    total_shift = 0
    ms = [0, 1, 2, 3, 4, 7, 8, 13, 31, 32]

    for ring_name, R, elts in [("Z/27", Rz27, elts_z27), ("GR(27,5)", R25, elts_gr)]:
        S = ScalarRing(R)
        for uname, u in elts:
            for m in ms:
                pair, st = geom_pair(S, u, m)
                ref = direct_geom(S, u, m)
                ok = R.eq(pair[0], ref[0]) and R.eq(pair[1], ref[1])
                check(ok, "%s u=%s m=%d pair != direct" % (ring_name, uname, m))
                total_cases += 1
                em, ea = geom_pair_counts_formula(m)
                check(st['mults'] == em and st['adds'] == ea,
                      "%s u=%s m=%d op count formula mismatch" % (ring_name, uname, m))
                if R.eq(u, R.one):
                    check(R.eq(pair[0], R.one) and R.eq(pair[1], R.from_int(m)),
                          "%s u=1 pair wrong" % ring_name)
                if R.eq(u, R.zero):
                    if m == 0:
                        check(R.eq(pair[0], R.one) and R.eq(pair[1], R.zero),
                              "%s u=0,m=0 pair wrong" % ring_name)
                    else:
                        check(R.eq(pair[0], R.zero) and R.eq(pair[1], R.one),
                              "%s u=0,m>=1 pair wrong" % ring_name)
            # block concatenation B_m1 * B_m2 = B_(m1+m2)
            for m1, m2 in [(0, 1), (1, 1), (3, 4), (7, 1), (15, 16), (1, 31), (2, 3)]:
                P, _ = geom_pair(S, u, m1)
                Q, _ = geom_pair(S, u, m2)
                comp = pair_star(S, P, Q)
                both, _ = geom_pair(S, u, m1 + m2)
                ok = R.eq(comp[0], both[0]) and R.eq(comp[1], both[1])
                check(ok, "%s u=%s concat %d+%d failed" % (ring_name, uname, m1, m2))
                total_concat += 1
            # shifted exponent: u^d * G_m(u) = sum_{i=d}^{d+m-1} u^i
            for m in [7, 8, 32]:
                P, _ = geom_pair(S, u, m)
                sum_m = P[1]
                ds = [0, 1, 5] + ([-3] if R.is_unit(u) else [])
                for d in ds:
                    ud = R.pow(u, d)
                    shifted = R.mul(ud, sum_m)
                    refsum = R.zero
                    for i in range(d, d + m):
                        refsum = R.add(refsum, R.pow(u, i))
                    check(R.eq(shifted, refsum),
                          "%s u=%s m=%d shift d=%d failed" % (ring_name, uname, m, d))
                    total_shift += 1

    print("  Scalar rings: %d (u,m) pair equalities, %d concat checks, %d shifted-exponent checks;"
          " all op-count formulas match." % (total_cases, total_concat, total_shift))
    print("  Pair ring multiplications/additions formula: m=8 (J=7): %s; m=32 (J=31): %s;"
          " m=13: %s; m=7: %s; m=31: %s"
          % (geom_pair_counts_formula(8), geom_pair_counts_formula(32),
             geom_pair_counts_formula(13), geom_pair_counts_formula(7),
             geom_pair_counts_formula(31)))

    # --- truncated series ring tests ---
    Rc = CountingRing(R25)
    S = TruncSeriesRing(Rc, 2)
    U0 = [Rc.one, Rc.one, Rc.smul(3, X5)]
    U1 = [Rc.one, Rc.zero, Rc.zero]
    Ubad = [Rc.from_int(3), Rc.one, Rc.zero]       # constant term 3 nonunit
    Unil = [Rc.smul(3, X5), Rc.zero, Rc.zero]      # nilpotent nonunit series
    Uzero = [Rc.zero, Rc.zero, Rc.zero]
    series_bases = [
        ('U0=1+t+3Xt^2', U0, True),
        ('U1=1', U1, True),
        ('Ubad=3+t', Ubad, False),
        ('Unil=3X', Unil, False),
        ('Uzero=0', Uzero, False),
    ]
    ser_cases = 0
    ser_concat = 0
    for sname, U, is_unit in series_bases:
        for m in [0, 1, 2, 4, 8, 16, 32]:
            pair, st = geom_pair(S, U, m)
            ref = direct_geom(S, U, m)
            check(S.eq(pair[0], ref[0]) and S.eq(pair[1], ref[1]),
                  "series %s m=%d pair != direct" % (sname, m))
            em, ea = geom_pair_counts_formula(m)
            check(st['mults'] == em and st['adds'] == ea,
                  "series %s m=%d op count mismatch" % (sname, m))
            if m >= 1:
                pw = S.pow_unit(U, m)
                check(S.eq(pair[0], pw), "series %s m=%d pair first comp != power" % (sname, m))
            ser_cases += 1
        for m1, m2 in [(3, 5), (15, 17), (1, 7)]:
            P, _ = geom_pair(S, U, m1)
            Q, _ = geom_pair(S, U, m2)
            comp = pair_star(S, P, Q)
            both, _ = geom_pair(S, U, m1 + m2)
            check(S.eq(comp[0], both[0]) and S.eq(comp[1], both[1]),
                  "series %s concat %d+%d failed" % (sname, m1, m2))
            ser_concat += 1
        # positive shift tests
        for m in [8, 32]:
            P, _ = geom_pair(S, U, m)
            for d in [0, 2]:
                ud = S.pow_unit(U, d)
                shifted = S.mul(ud, P[1])
                refsum = S.zero[:]
                cur = S.pow_unit(U, d)
                for _ in range(m):
                    refsum = S.add(refsum, cur)
                    cur = S.mul(cur, U)
                check(S.eq(shifted, refsum),
                      "series %s m=%d positive shift %d failed" % (sname, m, d))
        if not is_unit:
            raised = False
            try:
                _ = S.inv(U)
            except ZeroDivisionError:
                raised = True
            check(raised, "series %s nonunit inverse should raise" % sname)
            NEG_CONTROLS += 1
            print("  %s: nonunit constant term confirmed; series inverse raises (rejected)"
                  % sname)
    check(S.eq(S.pow_unit(U0, -7), S.inv(S.pow_unit(U0, 7))),
          "unit series negative power equals inverse power")
    print("  Truncated series ring R[t]/t^3: %d (base,m) pair equalities, %d concat checks,"
          " positive-shift and nonunit-inverse controls passed." % (ser_cases, ser_concat))
    print("  Pair series ops for J=7 (m=8): 6 series mults + 3 adds;"
          " J=31 (m=32): 10 series mults + 5 adds (independent of ring R).")
    return R25


# ---------------------------------------------------------------------------
# Section 2: radial table direct vs pair frequency sums in R[t]/t^3
# ---------------------------------------------------------------------------

def build_table_from_pref(S, step, pref_no_w, weights, a, J, shift, method='recurrence',
                          U=None):
    """T_j = w_j * U^{a(j-J)+shift}."""
    R = S.R
    M = R.M
    if method == 'recurrence':
        P = pref_no_w
        table = []
        for j in range(J + 1):
            w = weights[j] % M
            if w == 0:
                ser = list(S.zero)
            elif w == 1:
                ser = list(P)
            else:
                ser = S.smul(w, P)
            table.append(ser)
            if j < J:
                P = S.mul(P, step)
        return table
    elif method == 'naive':
        table = []
        for j in range(J + 1):
            e = a * (j - J) + shift
            fac = S.pow_unit(U, e)
            w = weights[j] % M
            if w == 0:
                ser = list(S.zero)
            elif w == 1:
                ser = fac
            else:
                ser = S.smul(w, fac)
            table.append(ser)
        return table
    raise ValueError("unknown method")


def radial_setup(S, U, a, w0, J, shift):
    M = S.R.M
    step = S.pow_unit(U, a) if a != 0 else list(S.one)
    P = S.pow_unit(U, shift - a * J)
    w = w0 % M
    if w == 0:
        pref = list(S.zero)
    elif w == 1:
        pref = list(P)
    else:
        pref = S.smul(w, P)
    return pref, step, P


def table_scan(S, table, phase_mode, phase):
    """Evaluate sum_j table[j] * phase^j by Horner (per-frequency scan)."""
    R = S.R
    M = R.M
    acc = list(table[-1])
    if phase_mode == 'scalar':
        z = phase % M
        for T in reversed(table[:-1]):
            if z != 1:
                acc = S.smul(z, acc)
            acc = S.add(acc, T)
    else:
        zser = S.from_const(phase)
        for T in reversed(table[:-1]):
            acc = S.mul(acc, zser)
            acc = S.add(acc, T)
    return acc


def radial_pair_freq(S, pref, step, J, r, phase_mode, phase):
    """sum_{j=0}^J w0 r^j U^{a(j-J)+shift} phase^j = pref * G_{J+1}(r*phase*step)."""
    R = S.R
    M = R.M
    rr = r % M
    if phase_mode == 'scalar':
        c = (rr * (phase % M)) % M
        if c == 0:
            v = list(S.zero)
        elif c == 1:
            v = list(step)
        else:
            v = S.smul(c, step)
    else:
        zser = S.from_const(phase)
        tmp = S.mul(step, zser)
        if rr == 0:
            v = list(S.zero)
        elif rr == 1:
            v = tmp
        else:
            v = S.smul(rr, tmp)
    (_, G), pst = geom_pair(S, v, J + 1)
    res = S.mul(pref, G)
    return res, pst


def recover_mod_p_series(R, series, D_w):
    p, e, M = R.p, R.e, R.M
    pe = p ** e
    if D_w % pe != 0:
        raise ValueError("D_w not divisible by p^e")
    Dp = D_w // pe
    if Dp % p == 0:
        raise ValueError("D' divisible by p")
    invDp = pow(Dp % p, p - 2, p)
    out = []
    div_ok = True
    for c in series:
        if not all(x % pe == 0 for x in c):
            div_ok = False
            out.append(tuple([-1] * R.m))
            continue
        out.append(tuple(((x // pe) * invDp) % p for x in c))
    return out, div_ok


def series_mismatch(R, a, b):
    return sum(1 for x, y in zip(a, b) if not R.eq(x, y))


def test_radial_ring(R25):
    global LOW_COEFF_EQ, LOW_COEFF_REJ, NEG_CONTROLS
    section("SECTION 2: radial table direct vs pair powering in R[t]/(t^3)")

    Rc = CountingRing(R25)
    R = Rc
    K = 2
    S = TruncSeriesRing(R, K)
    Xel = (0, 1, 0, 0, 0)
    U0 = [R.one, R.one, R.smul(3, Xel)]
    V = [R.one, R.one, R.zero]
    Wb = [R.one, R.one, R.smul(3, Xel)]
    print("Ring GR(27,5), p=3,e=2,m=5,M0=27, K=%d; U0=1+t+3Xt^2; V=1+t; W=1+t+3Xt^2"
          % K)
    results = {}

    def measure(fn):
        S.reset_stats()
        R.reset_counts()
        out = fn()
        return out, dict(S.stats), R.snap()

    # ---- A/B: J=7,31 constant/cleared weights, scalar and ring phases ----
    detailed = []
    for J in [7, 31]:
        for phase_mode, phase, plabel in [
            ('scalar', 1, 'z=1'),
            ('scalar', 2, 'z=2'),
            ('ring', Xel, 'z=X'),
        ]:
            for w0 in [1, 9, 18]:
                r = 1
                weights = [w0 % R.M] * (J + 1)
                # setup
                (pref, step, P0), s_setup, rc_setup = measure(
                    lambda: radial_setup(S, U0, 1, w0, J, 0))
                # direct table build (reusing setup prefactor without w0)
                (table, ), s_build, rc_build = measure(
                    lambda: (build_table_from_pref(S, step, P0, weights, 1, J, 0,
                                                   method='recurrence'),))
                # direct frequency scan
                direct, s_scan, rc_scan = measure(
                    lambda: table_scan(S, table, phase_mode, phase))
                # pair frequency
                (pair, pst), s_pair, rc_pair = measure(
                    lambda: radial_pair_freq(S, pref, step, J, r, phase_mode, phase))
                check(S.eq(pair, direct),
                      "J=%d %s w0=%d pair != direct" % (J, plabel, w0))
                LOW_COEFF_EQ += K + 1
                if w0 != 1:
                    rec, div_ok = recover_mod_p_series(R, pair, w0)
                    # unscaled target: weight 1, same phase and radial prefactor
                    pref1, _, _ = radial_setup(S, U0, 1, 1, J, 0)
                    unscaled, _ = radial_pair_freq(S, pref1, step, J, 1,
                                                   phase_mode, phase)
                    target_mod3 = [tuple(x % 3 for x in c) for c in unscaled]
                    check(div_ok and rec == target_mod3,
                          "J=%d %s w0=%d late division failed" % (J, plabel, w0))
                    LOW_COEFF_EQ += 2 * (K + 1)
                if w0 == 1 and ((J == 7 and plabel == 'z=2') or
                                (J == 31 and plabel == 'z=2')):
                    detailed.append({
                        'J': J, 'm': J + 1, 'label': plabel, 'w0': w0,
                        'phase_mode': phase_mode, 'phase': phase,
                        's_setup': s_setup, 'rc_setup': rc_setup,
                        's_build': s_build, 'rc_build': rc_build,
                        's_scan': s_scan, 'rc_scan': rc_scan,
                        's_pair': s_pair, 'rc_pair': rc_pair,
                        'pair_pst': pst,
                        'table_slots': (J + 1) * (K + 1),
                        'table_coords': (J + 1) * (K + 1) * R.m,
                        'pair_live_slots': 3 * (K + 1),
                        'pair_live_coords': 3 * (K + 1) * R.m,
                        'result': pair,
                    })
                    results['main_J%d' % J] = {
                        'pair': pair, 'direct': direct, 'table': table,
                        'pref': pref, 'step': step, 's_setup': s_setup,
                        's_build': s_build, 's_pair': s_pair, 's_scan': s_scan,
                        'rc_setup': rc_setup, 'rc_build': rc_build,
                        'rc_pair': rc_pair, 'rc_scan': rc_scan,
                    }

    print("  Main equality checks: constant/cleared weights w0 in {1,9,18}, J in {7,31},"
          " phases z in {1,2,X}: all direct-table scans equal pair-powering;")
    print("  late division by 9 recovered mod 3 for w0=9 (D'=1) and w0=18 (D'=2).")

    # ---- naive vs recurrence table construction ----
    for J in [7, 31]:
        weights = [1] * (J + 1)
        (pref, step, P0), _, _ = measure(lambda: radial_setup(S, U0, 1, 1, J, 0))
        (tab_rec, ), s_rec, rc_rec = measure(
            lambda: (build_table_from_pref(S, step, P0, weights, 1, J, 0,
                                           method='recurrence'),))
        (tab_naive, ), s_naive, rc_naive = measure(
            lambda: (build_table_from_pref(S, step, P0, weights, 1, J, 0,
                                           method='naive', U=U0),))
        same = all(S.eq(tab_rec[j], tab_naive[j]) for j in range(J + 1))
        check(same, "J=%d naive vs recurrence table differs" % J)
        print("  J=%d table construction: recurrence %d series mults %d series smuls /"
              " naive per-entry signed powers %d series mults %d series smuls %d series inv;"
              " equal on all %d radii."
              % (J, s_rec['mul'], s_rec['smul'], s_naive['mul'], s_naive['smul'],
                 s_naive['inv'], J + 1))

    # ---- detailed ledger for J=7,31 phase z=2 ----
    for d in detailed:
        J = d['J']
        print("  J=%d (m=%d) phase z=2, w0=1:" % (J, d['m']))
        print("    setup (shared once): series mults=%d, inv=%d; ring mul=%d add=%d smul=%d"
              % (d['s_setup']['mul'], d['s_setup']['inv'],
                 d['rc_setup']['mul'], d['rc_setup']['add'], d['rc_setup']['smul']))
        print("    direct table build: table slots=%d R-elements (%d mod-27 coords);"
              " build series mults=%d smuls=%d adds=%d; ring mul=%d add=%d"
              % (d['table_slots'], d['table_coords'], d['s_build']['mul'],
                 d['s_build']['smul'], d['s_build']['add'],
                 d['rc_build']['mul'], d['rc_build']['add']))
        print("    direct scan per frequency: series mults=%d smuls=%d adds=%d; ring mul=%d"
              % (d['s_scan']['mul'], d['s_scan']['smul'], d['s_scan']['add'],
                 d['rc_scan']['mul']))
        print("    pair per frequency: pair series mults=%d adds=%d (squares=%d appends=%d);"
              " total series mults=%d smuls=%d adds=%d; ring mul=%d add=%d smul=%d"
              % (d['pair_pst']['mults'], d['pair_pst']['adds'],
                 d['pair_pst']['squares'], d['pair_pst']['appends'],
                 d['s_pair']['mul'], d['s_pair']['smul'], d['s_pair']['add'],
                 d['rc_pair']['mul'], d['rc_pair']['add'], d['rc_pair']['smul']))
        print("    live pair slots ~%d R-elements (%d coords) + shared pref/step 2x%d slots;"
              " no O(JK) table materialized."
              % (d['pair_live_slots'], d['pair_live_coords'], K + 1))

    # ---- C: shifted exponent and shifted start-index ----
    for J in [7, 31]:
        for shift in [J, 5]:
            weights = [1] * (J + 1)
            (pref, step, P0), _, _ = measure(lambda: radial_setup(S, U0, 1, 1, J, shift))
            tab = build_table_from_pref(S, step, P0, weights, 1, J, shift,
                                        method='recurrence')
            for phase_mode, phase in [('scalar', 2), ('ring', Xel)]:
                direct = table_scan(S, tab, phase_mode, phase)
                pair, _ = radial_pair_freq(S, pref, step, J, 1, phase_mode, phase)
                check(S.eq(pair, direct),
                      "J=%d shift=%d phase=%s shifted exponent mismatch"
                      % (J, shift, phase_mode))
                LOW_COEFF_EQ += K + 1
        # shifted start index J0..J
        J0 = 3 if J == 7 else 5
        mlen = J - J0 + 1
        p_two, st_two, P0_two = radial_setup(S, U0, 1, 1, J, 0)
        tab = build_table_from_pref(S, st_two, P0_two, [1] * (J + 1), 1, J, 0,
                                    method='recurrence')
        for phase_mode, phase in [('scalar', 2), ('ring', Xel)]:
            # direct slice sum j=J0..J
            acc = list(S.zero)
            for j in range(J0, J + 1):
                if phase_mode == 'scalar':
                    term = S.smul(pow(phase, j) % R.M, tab[j])
                else:
                    zpow_elem = R.pow(Xel, j)
                    term = S.mul(tab[j], S.from_const(zpow_elem))
                acc = S.add(acc, term)
            # pair for slice: pref = U^{J0-J} * phase^{J0}
            Pslice = S.pow_unit(U0, J0 - J)
            if phase_mode == 'scalar':
                c0 = pow(phase, J0) % R.M
                pref_s = S.smul(c0, Pslice) if c0 != 1 else list(Pslice)
            else:
                pref_s = S.mul(Pslice, S.from_const(R.pow(Xel, J0)))
            vstep = S.pow_unit(U0, 1)
            if phase_mode == 'scalar':
                c = phase % R.M
                v = S.smul(c, vstep) if c != 1 else list(vstep)
            else:
                v = S.mul(vstep, S.from_const(Xel))
            (_, G), _ = geom_pair(S, v, mlen)
            pair = S.mul(pref_s, G)
            check(S.eq(pair, acc),
                  "J=%d J0=%d phase=%s shifted-start mismatch" % (J, J0, phase_mode))
            LOW_COEFF_EQ += K + 1
    print("  Shifted exponents (shift=J and shift=5) and shifted start-index slices"
          " J0=3 (J=7), J0=5 (J=31): direct vs pair equal.")

    # ---- D: geometric weights r=2, r=3 (nonunit), r=0; special controls ----
    for J in [7, 31]:
        for r in [2, 3]:
            for phase_mode, phase in [('scalar', 2), ('ring', Xel)]:
                weights = [pow(r, j) % R.M for j in range(J + 1)]
                (pref, step, P0), _, _ = measure(lambda: radial_setup(S, U0, 1, 1, J, 0))
                tab = build_table_from_pref(S, step, P0, weights, 1, J, 0,
                                            method='recurrence')
                direct = table_scan(S, tab, phase_mode, phase)
                pair, _ = radial_pair_freq(S, pref, step, J, r, phase_mode, phase)
                check(S.eq(pair, direct),
                      "J=%d r=%d phase=%s geometric weights mismatch"
                      % (J, r, phase_mode))
                LOW_COEFF_EQ += K + 1
        # r=0 and z=0 zero-divisor phase control
        weights = [1] + [0] * J
        (pref, step, P0), _, _ = measure(lambda: radial_setup(S, U0, 1, 1, J, 0))
        tab = build_table_from_pref(S, step, P0, weights, 1, J, 0, method='recurrence')
        for phase_mode, phase in [('scalar', 0), ('scalar', 2), ('ring', Xel)]:
            direct = table_scan(S, tab, phase_mode, phase)
            pair, _ = radial_pair_freq(S, pref, step, J, 0, phase_mode, phase)
            check(S.eq(pair, direct), "J=%d r=0 phase=%s mismatch" % (J, phase_mode))
            LOW_COEFF_EQ += K + 1
    print("  Geometric weights r=2, r=3 (nonunit in GR(27,5)), r=0 and zero phase z=0:"
          " direct vs pair equal for J=7,31.")

    # ---- E: u=1 / a=0 ----
    U1 = [R.one, R.zero, R.zero]
    for J in [7, 31]:
        for phase_mode, phase in [('scalar', 2), ('ring', Xel)]:
            # U0 with a=0 (table factor trivial)
            (pref, step, P0), _, _ = measure(lambda: radial_setup(S, U0, 0, 1, J, 0))
            tab = build_table_from_pref(S, step, P0, [1] * (J + 1), 0, J, 0,
                                        method='recurrence')
            direct = table_scan(S, tab, phase_mode, phase)
            pair, _ = radial_pair_freq(S, pref, step, J, 1, phase_mode, phase)
            check(S.eq(pair, direct), "J=%d a=0 phase=%s mismatch" % (J, phase_mode))
            LOW_COEFF_EQ += K + 1
            # U=1 series, a=1
            (pref, step, P0), _, _ = measure(lambda: radial_setup(S, U1, 1, 1, J, 0))
            tab1 = build_table_from_pref(S, step, P0, [1] * (J + 1), 1, J, 0,
                                         method='recurrence')
            direct1 = table_scan(S, tab1, phase_mode, phase)
            pair1, _ = radial_pair_freq(S, pref, step, J, 1, phase_mode, phase)
            check(S.eq(pair1, direct1), "J=%d U=1 phase=%s mismatch" % (J, phase_mode))
            check(S.eq(pair1, direct1), "J=%d U=1 scalar-table check" % J)
            LOW_COEFF_EQ += K + 1
    print("  u=1 series and a=0 fixture: direct vs pair equal for J=7,31 and both phases.")

    # ---- F: nonunit / zero series with shifted nonnegative exponents ----
    Ubad = [R.from_int(3), R.one, R.zero]
    Unil = [R.smul(3, Xel), R.zero, R.zero]
    Uzero = [R.zero, R.zero, R.zero]
    for J in [7, 31]:
        for name, Ubase in [('Ubad=3+t', Ubad), ('Unil=3X', Unil), ('Uzero=0', Uzero)]:
            shift = J  # exponent a(j-J)+shift = j >= 0
            for phase_mode, phase in [('scalar', 2), ('ring', Xel)]:
                (pref, step, P0), _, _ = measure(
                    lambda: radial_setup(S, Ubase, 1, 1, J, shift))
                tab = build_table_from_pref(S, step, P0, [1] * (J + 1), 1, J, shift,
                                            method='recurrence')
                direct = table_scan(S, tab, phase_mode, phase)
                pair, _ = radial_pair_freq(S, pref, step, J, 1, phase_mode, phase)
                check(S.eq(pair, direct),
                      "J=%d %s shift=J phase=%s mismatch" % (J, name, phase_mode))
                LOW_COEFF_EQ += K + 1
            if J == 7:
                raised = False
                try:
                    _ = S.pow_unit(Ubase, -1)
                except ZeroDivisionError:
                    raised = True
                check(raised, "%s negative exponent should raise" % name)
                NEG_CONTROLS += 1
    print("  Nonunit/zero bases Ubad=3+t, Unil=3X, Uzero=0 with shifted exponents j>=0:"
          " direct vs pair equal for J=7,31; unshifted negative power raises (rejected).")

    # ---- G: two-base C11-01 F4-style fixture ----
    for J in [7, 31]:
        a1, a2 = 1, 2
        # setup: ratio = V^a1 * W^a2, pref = ratio^{-J}
        Vp = S.pow_unit(V, a1)
        Wp = S.pow_unit(Wb, a2)
        ratio = S.mul(Vp, Wp)
        pref_two = S.pow_unit(V, -a1 * J)
        pref_two = S.mul(pref_two, S.pow_unit(Wb, -a2 * J))
        # direct table recurrence T_j = pref * ratio^j, weights 1
        P = pref_two
        tab = []
        for j in range(J + 1):
            tab.append(list(P))
            if j < J:
                P = S.mul(P, ratio)
        for phase_mode, phase in [('scalar', 2), ('ring', Xel)]:
            direct = table_scan(S, tab, phase_mode, phase)
            (_, G), _ = geom_pair(S, (S.smul(2, ratio) if phase_mode == 'scalar'
                                      else S.mul(ratio, S.from_const(Xel))), J + 1)
            pair = S.mul(pref_two, G)
            check(S.eq(pair, direct),
                  "J=%d two-base phase=%s mismatch" % (J, phase_mode))
            LOW_COEFF_EQ += K + 1
            # missing W factor control: use V only ratio
            pref_bad = S.pow_unit(V, -a1 * J)
            vbad = S.smul(2, Vp) if phase_mode == 'scalar' else S.mul(Vp, S.from_const(Xel))
            (_, Gbad), _ = geom_pair(S, vbad, J + 1)
            bad = S.mul(pref_bad, Gbad)
            mm = series_mismatch(R, bad, direct)
            check(mm > 0, "J=%d two-base missing-W control did not mismatch" % J)
            LOW_COEFF_REJ += mm
            NEG_CONTROLS += 1
    print("  Two-base V=1+t, W=1+t+3Xt^2 with a=(1,2), J=7,31: combined ratio"
          " V^a1 W^a2 direct table == pair; missing-W control mismatches (rejected).")

    # ---- H: mismatch / missing / wrong ratio controls ----
    J = 7
    base_weights = [2 ** j % R.M for j in range(J + 1)]
    (pref, step, P0), _, _ = measure(lambda: radial_setup(S, U0, 1, 1, J, 0))
    tab = build_table_from_pref(S, step, P0, base_weights, 1, J, 0, method='recurrence')
    true_phase = 2
    true_direct = table_scan(S, tab, 'scalar', true_phase)
    controls = []
    # missing prefactor
    v = S.smul(2 * true_phase % R.M, step)
    (_, G), _ = geom_pair(S, v, J + 1)
    controls.append(("missing_prefactor", G, true_direct))
    # wrong ratio r=1 (missing weight ratio)
    (_, G), _ = geom_pair(S, S.smul(1 * true_phase % R.M, step), J + 1)
    controls.append(("missing/wrong_ratio_r=1", S.mul(pref, G), true_direct))
    # wrong ratio r=5
    (_, G), _ = geom_pair(S, S.smul(5 * true_phase % R.M, step), J + 1)
    controls.append(("wrong_ratio_r=5", S.mul(pref, G), true_direct))
    # wrong exponent sign in prefactor (+J instead of -J)
    pref_bad = S.pow_unit(U0, J)
    (_, G), _ = geom_pair(S, v, J + 1)
    controls.append(("wrong_prefactor_sign", S.mul(pref_bad, G), true_direct))
    # wrong length J instead of J+1 (missing the j=J term)
    (_, G), _ = geom_pair(S, v, J)
    controls.append(("wrong_length_J", S.mul(pref, G), true_direct))
    # omitted phase z: computed with phase=1 but compared with true phase=2 target
    (_, G), _ = geom_pair(S, S.smul(2 * 1 % R.M, step), J + 1)
    controls.append(("omitted_phase", S.mul(pref, G), true_direct))
    print("  Mismatch controls (J=7, r=2, z=2, unscaled weights):")
    for cname, got, ref in controls:
        mm = series_mismatch(R, got, ref)
        check(mm > 0, "control %s did not mismatch" % cname)
        LOW_COEFF_REJ += mm
        NEG_CONTROLS += 1
        print("    %-26s low-coeff mismatch %d/%d (rejected)" % (cname, mm, K + 1))

    # ---- I: nongeometric rejection ----
    def geometric_ratio_int(ws):
        # positive integer sequence; check w0*w_{j+1} == w_j*w1 for all j
        if len(ws) <= 2:
            return True, (ws[1] // ws[0] if len(ws) == 2 and ws[0] and ws[1] % ws[0] == 0 else None)
        if ws[0] == 0:
            return all(x == 0 for x in ws), 0
        ok = all(ws[0] * ws[j + 1] == ws[j] * ws[1] for j in range(len(ws) - 1))
        ratio = ws[1] // ws[0] if ok and ws[1] % ws[0] == 0 else None
        return ok, ratio

    geo_true1, r1 = geometric_ratio_int([1] * (J + 1))
    geo_true2, r2 = geometric_ratio_int([2 ** j for j in range(J + 1)])
    ng_w = [j + 1 for j in range(J + 1)]
    geo_ng, rng = geometric_ratio_int(ng_w)
    check(geo_true1 and r1 == 1, "constant weights detection")
    check(geo_true2 and r2 == 2, "geometric 2^j detection")
    check(not geo_ng, "nongeometric weights j+1 should be rejected")
    # direct table with nongeometric integer weights
    ng_mod = [w % R.M for w in ng_w]
    tab_ng = build_table_from_pref(S, step, P0, ng_mod, 1, J, 0, method='recurrence')
    direct_ng = table_scan(S, tab_ng, 'scalar', 2)
    # forced geometric pair with inferred ratio 2 (from w0=1,w1=2)
    pair_ng, _ = radial_pair_freq(S, pref, step, J, 2, 'scalar', 2)
    mm_ng = series_mismatch(R, pair_ng, direct_ng)
    check(mm_ng > 0, "nongeometric forced pair did not mismatch")
    LOW_COEFF_REJ += mm_ng
    NEG_CONTROLS += 1
    print("  Nongeometric rejection: weights w_j=j+1 (J=7) detected non-geometric;"
          " forced r=2 pair mismatches direct table %d/%d (rejected);"
          " constant and 2^j sequences pass detection." % (mm_ng, K + 1))

    # ---- J: memory / live-coefficient measurement ----
    J = 31
    (pref, step, P0), _, _ = measure(lambda: radial_setup(S, U0, 1, 1, J, 0))
    gc.collect()
    tracemalloc.reset_peak()
    base_cur = tracemalloc.get_traced_memory()[0]
    tab_direct = build_table_from_pref(S, step, P0, [1] * (J + 1), 1, J, 0,
                                       method='recurrence')
    cur_d, peak_d = tracemalloc.get_traced_memory()
    del tab_direct
    gc.collect()
    tracemalloc.reset_peak()
    base_cur2 = tracemalloc.get_traced_memory()[0]
    _ = radial_pair_freq(S, pref, step, J, 1, 'scalar', 2)
    cur_p, peak_p = tracemalloc.get_traced_memory()
    print("  Memory J=31 (K=2,m=5): direct table %d R-elements=%d coords;"
          " pair working set 3 series=%d R-elements=%d coords (+shared pref/step)."
          % ((J + 1) * (K + 1), (J + 1) * (K + 1) * R.m,
             3 * (K + 1), 3 * (K + 1) * R.m))
    print("    tracemalloc peak delta: direct table build ~%d bytes; pair call ~%d bytes"
          % (max(0, peak_d - base_cur), max(0, peak_p - base_cur2)))
    results['memory'] = {
        'direct_peak_bytes': max(0, peak_d - base_cur),
        'pair_peak_bytes': max(0, peak_p - base_cur2),
    }
    return results


# ---------------------------------------------------------------------------
# Section 3: auxiliary-prime evaluation and CRT reconstruction
# ---------------------------------------------------------------------------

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


def primes_after(threshold):
    n = max(3, int(threshold) + 1)
    if n % 2 == 0:
        n += 1
    while True:
        if is_prime(n):
            yield n
        n += 2


def prime_list_for_bound(threshold, bound, max_count=10000):
    """Consecutive odd primes > threshold until product > 2*bound."""
    primes = []
    prod = 1
    for p in primes_after(threshold):
        primes.append(p)
        prod *= p
        if prod > 2 * bound:
            break
        if len(primes) >= max_count:
            raise RuntimeError("too many primes")
    return primes, prod


def poly_trim(a):
    a = list(a)
    while a and a[-1] == 0:
        a.pop()
    return a


def poly_deg(a):
    a = poly_trim(a)
    return len(a) - 1 if a else -1


def poly_l1(a):
    return sum(abs(x) for x in a)


def poly_add(a, b):
    n = max(len(a), len(b))
    out = [0] * n
    for i in range(n):
        if i < len(a):
            out[i] += a[i]
        if i < len(b):
            out[i] += b[i]
    return poly_trim(out)


def poly_mul(a, b):
    if not a or not b:
        return []
    out = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                if bj:
                    out[i + j] += ai * bj
    return poly_trim(out)


def poly_scale(a, c):
    if c == 0:
        return []
    return poly_trim([c * x for x in a])


def poly_eval_mod(a, x, p):
    acc = 0
    for c in reversed(a):
        acc = (acc * x + c) % p
    return acc


def poly_from_coords(coords):
    return poly_trim([x for x in coords])


class PolySeriesRing:
    """Series over Z[X] truncated mod t^(K+1), coefficients as trimmed int polys."""

    def __init__(self, K):
        self.K = K
        self.zero = [[] for _ in range(K + 1)]
        self.one = [[1]] + [[] for _ in range(K)]

    def add(self, a, b):
        return [poly_add(a[i], b[i]) for i in range(self.K + 1)]

    def mul(self, a, b):
        out = [[] for _ in range(self.K + 1)]
        for i in range(self.K + 1):
            if not a[i]:
                continue
            for j in range(self.K + 1 - i):
                if b[j]:
                    out[i + j] = poly_add(out[i + j], poly_mul(a[i], b[j]))
        return out

    def eq(self, a, b):
        return all(a[i] == b[i] for i in range(self.K + 1))


class FpSeriesRing:
    """Series over F_ell truncated mod t^(K+1), with exact operation counters."""

    def __init__(self, ell, K):
        self.ell = ell
        self.K = K
        self.zero = [0] * (K + 1)
        self.one = [1] + [0] * K
        self.stats = {'s_mul': 0, 's_add': 0, 'f_mul': 0, 'f_add': 0, 'scalar_mul': 0}

    def add(self, a, b):
        self.stats['s_add'] += 1
        ell = self.ell
        self.stats['f_add'] += self.K + 1
        return [(x + y) % ell for x, y in zip(a, b)]

    def mul(self, a, b):
        self.stats['s_mul'] += 1
        ell = self.ell
        K = self.K
        out = [0] * (K + 1)
        for i in range(K + 1):
            ai = a[i]
            if ai:
                for j in range(K + 1 - i):
                    bj = b[j]
                    if bj:
                        self.stats['f_mul'] += 1
                        self.stats['f_add'] += 1
                        out[i + j] = (out[i + j] + ai * bj) % ell
        return out

    def scalar_mul(self, c, a):
        ell = self.ell
        c %= ell
        self.stats['scalar_mul'] += 1
        self.stats['f_mul'] += self.K + 1
        return [(c * x) % ell for x in a]

    def eq(self, a, b):
        return a == b


def interp_mod(xs, ys, p):
    """Newton interpolation over F_p, returns monomial coeffs low->high."""
    n = len(xs)
    a = [y % p for y in ys]
    for j in range(1, n):
        for i in range(n - 1, j - 1, -1):
            num = (a[i] - a[i - 1]) % p
            den = (xs[i] - xs[i - j]) % p
            a[i] = num * pow(den, p - 2, p) % p
    res = [a[n - 1]]
    for i in range(n - 2, -1, -1):
        new = [0] * (len(res) + 1)
        xi = xs[i]
        for d, c in enumerate(res):
            new[d + 1] = (new[d + 1] + c) % p
            new[d] = (new[d] - c * xi) % p
        new[0] = (new[0] + a[i]) % p
        res = new
    return res


def reduce_poly_mod_M_f(poly, M0, f_lo, m):
    coeff = [x % M0 for x in poly]
    if len(coeff) < m:
        coeff += [0] * (m - len(coeff))
    for k in range(len(coeff) - 1, m - 1, -1):
        c = coeff[k] % M0
        if c:
            base = k - m
            for i in range(m):
                coeff[base + i] = (coeff[base + i] - c * f_lo[i]) % M0
    return tuple(coeff[i] % M0 for i in range(m))


def aux_reference_polys(K, J, U_polys, phase_kind, phase_value, weight):
    PZ = PolySeriesRing(K)
    v = []
    for c in range(K + 1):
        p = U_polys[c]
        if phase_kind == 'scalar':
            pc = poly_scale(p, phase_value)
        else:
            pc = poly_mul([0, 1], p)
        v.append(pc)
    (_, G), _ = geom_pair(PZ, v, J + 1)
    Z = [poly_scale(G[c], weight) for c in range(K + 1)]
    # direct sum over j in Z[X][t]/t^3, must equal pair
    acc = [[] for _ in range(K + 1)]
    term = [[1]] + [[] for _ in range(K)]
    for j in range(J + 1):
        acc = PZ.add(acc, term)
        if j < J:
            term = PZ.mul(term, v)
    Zdir = [poly_scale(acc[c], weight) for c in range(K + 1)]
    check(all(Z[c] == Zdir[c] for c in range(K + 1)),
          "Z[X] reference pair != direct for phase=%s J=%d" % (phase_kind, J))
    return Z, v


def aux_ring_result(R, K, U_polys, phase_kind, phase_value, weight, J):
    S = TruncSeriesRing(R, K)
    U_series = []
    for c in range(K + 1):
        p = U_polys[c]
        coords = [0] * R.m
        for i, val in enumerate(p):
            if i < R.m:
                coords[i] = val % R.M
        U_series.append(tuple(coords))
    if phase_kind == 'scalar':
        v = S.smul(phase_value % R.M, U_series)
        phase_label = phase_value
    else:
        Xel = tuple([0, 1] + [0] * (R.m - 2))
        v = S.mul(U_series, S.from_const(Xel))
        phase_label = 'X'
    (_, G), _ = geom_pair(S, v, J + 1)
    res = S.smul(weight % R.M, G)
    return res, G, S, U_series, v


def test_auxiliary_crt(R25):
    global LOW_COEFF_EQ, AUX_RESIDUE_EQ, AUX_CHECK_POINT_EQ
    section("SECTION 3: auxiliary-prime evaluation, CRT reconstruction, late division")
    R = R25
    K = 2
    M0 = R.M
    m = R.m
    f_lo = R.f_lo
    Xel = (0, 1, 0, 0, 0)

    # U coefficient polynomials in Z[X] for R elements (coordinates in [0,27))
    U0_polys = [[1], [1], [0, 3]]                         # 1 + t + 3 X t^2
    Ud_polys = [[1], [1, 1, 0, 1], [2, 0, 1, 0, 3]]       # 1 + (1+X+X^3)t + (2+X^2+3X^4)t^2

    specs = []

    # (A) scalar phase z=2, U0, J=7 and J=31
    for J in [7, 31]:
        L = 3
        DZ = 2
        UZ = 9 * (2 ** (J + 1)) * ((J + 1) ** 2) * (L ** 2)
        UZ_coarse = (J + 1) * M0 * (2 ** J) * ((m * M0) ** 2)
        specs.append({
            'name': 'scalar_z2_U0_J%d' % J, 'J': J, 'U_polys': U0_polys,
            'phase_kind': 'scalar', 'phase_value': 2, 'weight': 9,
            'DZ': DZ, 'UZ': UZ, 'UZ_coarse': UZ_coarse, 'L': L,
        })
    # (B) ring phase z=X, U0, J=7 and J=31 (stress test: exercises reduction mod f~)
    for J in [7, 31]:
        L = 3
        DZ = J + 2
        UZ = 9 * ((J + 1) ** 3) * (L ** 2)
        UZ_coarse = (J + 1) * M0 * ((m * M0) ** (J + 2))
        specs.append({
            'name': 'ring_phaseX_U0_J%d' % J, 'J': J, 'U_polys': U0_polys,
            'phase_kind': 'ring', 'phase_value': None, 'weight': 9,
            'DZ': DZ, 'UZ': UZ, 'UZ_coarse': UZ_coarse, 'L': L,
        })
    # (C) dense base, scalar phase z=2, J=31: D_Z stays J-independent and > m-1
    J = 31
    L = 6
    DZ = 6
    UZ = 9 * (2 ** (J + 1)) * ((J + 1) ** 2) * (L ** 2)
    UZ_coarse = (J + 1) * M0 * (2 ** J) * ((m * M0) ** 2)
    specs.append({
        'name': 'scalar_z2_Udense_J31', 'J': J, 'U_polys': Ud_polys,
        'phase_kind': 'scalar', 'phase_value': 2, 'weight': 9,
        'DZ': DZ, 'UZ': UZ, 'UZ_coarse': UZ_coarse, 'L': L,
    })

    summaries = []
    for spec in specs:
        t0 = time.time()
        J = spec['J']
        U_polys = spec['U_polys']
        phase_kind = spec['phase_kind']
        phase_value = spec['phase_value']
        weight = spec['weight']
        DZ = spec['DZ']
        UZ = spec['UZ']
        UZ_coarse = spec['UZ_coarse']

        # reference exact integer polynomials
        Z_ref, v_poly = aux_reference_polys(K, J, U_polys, phase_kind, phase_value,
                                            weight)
        act_deg = max(poly_deg(Z_ref[c]) for c in range(K + 1))
        act_max = max(max([abs(x) for x in Z_ref[c]] or [0]) for c in range(K + 1))
        act_l1 = max(poly_l1(Z_ref[c]) for c in range(K + 1))
        check(act_deg <= DZ, "%s actual degree %d > D_Z %d" % (spec['name'], act_deg, DZ))
        check(act_l1 <= UZ, "%s actual l1 %d > U_Z %d" % (spec['name'], act_l1, UZ))
        check(act_max <= UZ, "%s actual max %d > U_Z %d" % (spec['name'], act_max, UZ))

        # ring target via pair in R[t]/t^3 and reduction of Z_ref
        ring_res, ring_G_unscaled, Sring, U_series, v_ring = aux_ring_result(
            R, K, U_polys, phase_kind, phase_value, weight, J)
        red_ok = True
        for c in range(K + 1):
            rc = reduce_poly_mod_M_f(Z_ref[c], M0, f_lo, m)
            if not R.eq(rc, ring_res[c]):
                red_ok = False
        check(red_ok, "%s reduction of Z_ref != ring pair result" % spec['name'])
        LOW_COEFF_EQ += K + 1

        # base polynomials for threshold / root avoidance
        base_polys = [U_polys[c] for c in range(K + 1)]
        if phase_kind == 'ring':
            base_polys.append([0, 1])  # X
        sum_deg = sum(max(0, poly_deg(bp)) for bp in base_polys)
        threshold = DZ + sum_deg + 2
        primes, modulus = prime_list_for_bound(threshold, UZ)
        primes_coarse, modulus_coarse = prime_list_for_bound(threshold, UZ_coarse)
        # skip primes killing an entire base polynomial
        usable_primes = []
        killed = []
        for ell in primes:
            kills = any((len(poly_trim([coef % ell for coef in bp])) == 0) for bp in base_polys)
            if kills:
                killed.append(ell)
            else:
                usable_primes.append(ell)
        # if some killed, top up (none expected for these fixtures)
        if killed:
            gen = primes_after(usable_primes[-1] if usable_primes else threshold)
            prod = 1
            for ell in usable_primes:
                prod *= ell
            while prod <= 2 * UZ:
                ell = next(gen)
                if not any((len(poly_trim([coef % ell for coef in bp])) == 0)
                           for bp in base_polys):
                    usable_primes.append(ell)
                    prod *= ell
            primes = usable_primes
            modulus = prod
        check(len(killed) == 0, "%s unexpected killed auxiliary prime" % spec['name'])

        # CRT accumulators
        crt = [[0] * (DZ + 1) for _ in range(K + 1)]
        cur_mod = 1
        total_points = 0
        total_res_checks = 0
        total_interp_ops = 0
        field_pair_stats = {'s_mul': 0, 's_add': 0, 'f_mul': 0, 'f_add': 0, 'scalar_mul': 0}
        field_direct_stats = {'s_mul': 0, 's_add': 0, 'f_mul': 0, 'f_add': 0, 'scalar_mul': 0}
        skipped_roots = []
        prime_points = []
        prime_extra = []

        for pi, ell in enumerate(primes):
            # choose D_Z+2 points avoiding roots of all base polynomials
            pts = []
            skipped = 0
            cand = 0
            while len(pts) < DZ + 2:
                is_root = any(poly_eval_mod(bp, cand % ell, ell) == 0 for bp in base_polys)
                if is_root:
                    skipped += 1
                else:
                    pts.append(cand % ell)
                cand += 1
                if cand > ell + DZ + sum_deg + 5:
                    raise RuntimeError("not enough nonroot points")
            skipped_roots.append(skipped)
            interp_pts = pts[:DZ + 1]
            extra_pt = pts[DZ + 1]
            prime_points.append(len(interp_pts))
            prime_extra.append(extra_pt)
            total_points += len(pts)

            Fp = FpSeriesRing(ell, K)
            Fd = FpSeriesRing(ell, K)
            ys = []
            ys_extra = None
            for x in pts:
                u_eval = [poly_eval_mod(U_polys[c], x, ell) for c in range(K + 1)]
                if phase_kind == 'scalar':
                    pe = phase_value % ell
                else:
                    pe = x % ell
                v_ser = [(pe * u_eval[c]) % ell for c in range(K + 1)]
                # pair residue
                (_, G), _ = geom_pair(Fp, v_ser, J + 1)
                pair_ser = [(weight % ell) * g % ell for g in G]
                # direct field scan residue
                acc = [0] * (K + 1)
                term = [1] + [0] * K
                for j in range(J + 1):
                    acc = Fd.add(acc, term)
                    if j < J:
                        term = Fd.mul(term, v_ser)
                direct_ser = [(weight % ell) * a % ell for a in acc]
                ok = (pair_ser == direct_ser)
                check(ok, "%s ell=%d x=%d pair residue != direct residue"
                      % (spec['name'], ell, x))
                if ok:
                    AUX_RESIDUE_EQ += K + 1
                    total_res_checks += K + 1
                if x == extra_pt:
                    ys_extra = pair_ser
                else:
                    ys.append(pair_ser)
            # interpolate each t-coefficient polynomial in X mod ell
            coeffs_mod_ell = []
            for c in range(K + 1):
                yc = [ys[i][c] for i in range(len(interp_pts))]
                co = interp_mod(interp_pts, yc, ell)
                total_interp_ops += (DZ + 1) * (DZ + 1)
                # extra check point
                if poly_eval_mod(co, extra_pt, ell) != ys_extra[c]:
                    check(False, "%s ell=%d c=%d extra check failed"
                          % (spec['name'], ell, c))
                else:
                    AUX_CHECK_POINT_EQ += 1
                coeffs_mod_ell.append(co)
            # CRT update
            if cur_mod == 1:
                for c in range(K + 1):
                    for d in range(DZ + 1):
                        crt[c][d] = coeffs_mod_ell[c][d] % ell
                cur_mod = ell
            else:
                invM = pow(cur_mod % ell, ell - 2, ell)
                for c in range(K + 1):
                    for d in range(DZ + 1):
                        cur = crt[c][d] % cur_mod
                        res = coeffs_mod_ell[c][d]
                        t = ((res - cur) % ell) * invM % ell
                        crt[c][d] = cur + cur_mod * t
                cur_mod *= ell
            for k in field_pair_stats:
                field_pair_stats[k] += Fp.stats[k]
                field_direct_stats[k] += Fd.stats[k]

        check(cur_mod == modulus, "%s CRT modulus mismatch" % spec['name'])
        # centered CRT reconstruction
        half = cur_mod // 2
        Z_rec = []
        max_abs_rec = 0
        deg_rec = 0
        for c in range(K + 1):
            poly = []
            for d in range(DZ + 1):
                val = crt[c][d] % cur_mod
                if val > half:
                    val -= cur_mod
                poly.append(val)
                max_abs_rec = max(max_abs_rec, abs(val))
            poly = poly_trim(poly)
            deg_rec = max(deg_rec, len(poly) - 1 if poly else -1)
            Z_rec.append(poly)
        exact_match = all(Z_rec[c] == Z_ref[c] for c in range(K + 1))
        check(exact_match, "%s CRT reconstruction != Z_ref" % spec['name'])
        check(max_abs_rec <= UZ, "%s reconstructed coeff exceeds U_Z" % spec['name'])
        # reduce reconstructed polynomials to R and compare ring result
        rec_ring_ok = True
        for c in range(K + 1):
            rc = reduce_poly_mod_M_f(Z_rec[c], M0, f_lo, m)
            if not R.eq(rc, ring_res[c]):
                rec_ring_ok = False
        check(rec_ring_ok, "%s CRT reduction != ring result" % spec['name'])
        LOW_COEFF_EQ += K + 1
        # late division by 9 and reduction mod 3
        rec_mod_ok = True
        for c in range(K + 1):
            rc = reduce_poly_mod_M_f(Z_rec[c], M0, f_lo, m)
            if not all(v % 9 == 0 for v in rc):
                rec_mod_ok = False
                continue
            q = tuple((v // 9) % 3 for v in rc)
            target = tuple(v % 3 for v in ring_G_unscaled[c])
            if q != target:
                rec_mod_ok = False
        check(rec_mod_ok, "%s late division/recovery mod 3 failed" % spec['name'])
        LOW_COEFF_EQ += 2 * (K + 1)
        # unshifted undo: multiply shifted reconstructed series by U^{-J} in R
        inv_pow = Sring.pow_unit(U_series, -J)
        rec_series = [reduce_poly_mod_M_f(Z_rec[c], M0, f_lo, m) for c in range(K + 1)]
        Splain = TruncSeriesRing(R, K)
        unshifted_rec = Splain.mul(rec_series, inv_pow)
        # direct unshifted target via pair: weight U^{-J} G_{J+1}(phase U)
        pref_unshift, _, _ = radial_setup(Splain, U_series, 1, weight, J, 0)
        if phase_kind == 'scalar':
            v_un = Splain.smul(phase_value % R.M, U_series)
        else:
            v_un = Splain.mul(U_series, Splain.from_const(Xel))
        (_, G_un), _ = geom_pair(Splain, v_un, J + 1)
        direct_unshifted = Splain.mul(pref_unshift, G_un)
        check(Splain.eq(unshifted_rec, direct_unshifted),
              "%s unshifted undo mismatch" % spec['name'])
        LOW_COEFF_EQ += K + 1

        dt = time.time() - t0
        summary = {
            'name': spec['name'], 'J': J, 'phase_kind': phase_kind,
            'DZ': DZ, 'actual_degree': act_deg, 'actual_max_abs': act_max,
            'actual_l1': act_l1, 'UZ_bits': UZ.bit_length(),
            'UZ': UZ, 'primes': primes, 'n_primes': len(primes),
            'modulus_bits': modulus.bit_length(),
            'coarse_primes': len(primes_coarse),
            'coarse_modulus_bits': modulus_coarse.bit_length(),
            'threshold': threshold, 'sum_deg_base': sum_deg,
            'points_per_prime': DZ + 2, 'total_points': total_points,
            'residue_checks': total_res_checks,
            'skipped_roots': skipped_roots,
            'interp_quad_ops': total_interp_ops,
            'crt_coeffs': (K + 1) * (DZ + 1),
            'field_pair_stats': field_pair_stats,
            'field_direct_stats': field_direct_stats,
            'time': dt,
        }
        summaries.append(summary)
        print("  %-22s J=%2d phase=%-6s D_Z=%2d (actual %2d) U_Z=%d bits (coarse primes %d)"
              % (summary['name'], J, phase_kind, DZ, act_deg, summary['UZ_bits'],
                 summary['coarse_primes']))
        print("    primes>%d: %d primes %s; modulus=%d bits; coarse-bound primes=%d (%d bits)"
              % (threshold, len(primes), primes, summary['modulus_bits'],
                 summary['coarse_primes'], summary['coarse_modulus_bits']))
        print("    points: %d per prime (incl. check), total %d; root-skips %s;"
              " pair field mults=%d adds=%d series-mults=%d; direct-scan field mults=%d"
              % (DZ + 2, total_points, skipped_roots,
                 field_pair_stats['f_mul'], field_pair_stats['f_add'],
                 field_pair_stats['s_mul'], field_direct_stats['f_mul']))
        print("    actual max|coeff|=%d <= U_Z; actual l1=%d; interp D^2 ops~%d; CRT coeffs=%d;"
              " reconstruction exact=%s; ring reduction=%s; late /9 mod3=%s; unshifted undo=%s;"
              " time=%.3fs"
              % (act_max, act_l1, total_interp_ops, (K + 1) * (DZ + 1),
                 exact_match, rec_ring_ok, rec_mod_ok,
                 Splain.eq(unshifted_rec, direct_unshifted), dt))
    return summaries


# ---------------------------------------------------------------------------
# Section 4: cost accounting / 256-bit ledger / stopping
# ---------------------------------------------------------------------------

def test_cost_accounting(R25, radial_results, aux_summaries):
    section("SECTION 4: cost accounting, live coefficients, 256-bit ledger, stopping")
    m = R25.m
    K = 2
    for J in [7, 31]:
        rr = radial_results['main_J%d' % J]
        table_slots = (J + 1) * (K + 1)
        table_coords = table_slots * m
        table_bits = table_coords * log2(R25.M)
        pair_slots = 3 * (K + 1)
        pair_coords = pair_slots * m
        pair_bits = pair_coords * log2(R25.M)
        print("  J=%d (m_len=%d): table slots=%d R-elems=%d coords (~%.1f bits);"
              " pair live=%d R-elems=%d coords (~%.1f bits); ratio slots=%.1f"
              % (J, J + 1, table_slots, table_coords, table_bits,
                 pair_slots, pair_coords, pair_bits, table_slots / pair_slots))
        s_setup = rr['s_setup']
        s_build = rr['s_build']
        s_scan = rr['s_scan']
        s_pair = rr['s_pair']
        rc_pair = rr['rc_pair']
        print("    setup shared: %d series mults (inv=%d); direct build: %d series mults"
              " + %d smuls, scan/freq: %d series mults + %d smuls; pair/freq: %d series"
              " mults + %d smuls + %d adds; ring mults/freq=%d"
              % (s_setup['mul'], s_setup['inv'], s_build['mul'], s_build['smul'],
                 s_scan['mul'], s_scan['smul'], s_pair['mul'], s_pair['smul'],
                 s_pair['add'], rc_pair['mul']))
        check(s_build['mul'] == J, "J=%d recurrence build should use J series mults" % J)
        fl = (J + 1).bit_length() - 1
        pc = bin(J + 1).count('1')
        expected_pair_series = 2 * fl + (pc - 1)
        # pair_freq includes pref*G plus v smul (smul not series mult)
        check(s_pair['mul'] == expected_pair_series + 1,
              "J=%d pair freq series mults should be %d+1" % (J, expected_pair_series))

    # 256-bit illustrative arithmetic, from C11-01
    n_paper, a, A_rad = 259, 17, 256
    B = A_rad ** 2 + 1
    Jstar = a * (B - 1) ** 2 // 4
    entries = Jstar + 1
    fl = entries.bit_length() - 1
    pc = bin(entries).count('1')
    check(Jstar == 18_253_611_008 and entries == 18_253_611_009,
          "J* arithmetic mismatch")
    pair_series_per_freq = 2 * fl + (pc - 1) + 1
    table_slots_256 = entries * (K + 1)
    table_coords_256 = table_slots_256 * m
    pair_slots_256 = 3 * (K + 1)
    print("  256-bit ledger (C11-01 params n_paper=%d,a=%d,A=%d,B=%d): J*=%d, J*+1=%d,"
          " log2(J*+1)=%.6f, floorlog=%d, popcount=%d"
          % (n_paper, a, A_rad, B, Jstar, entries, log2(entries), fl, pc))
    print("    pair series mults per frequency (plus shared prefactor setup O(log J)) ~ %d;"
          " table slots (J*+1)*(K+1)=%d R-elems = %d coords;"
          " pair live=%d R-elems=%d coords (J-independent)"
          % (pair_series_per_freq, table_slots_256, table_coords_256,
             pair_slots_256, pair_slots_256 * m))
    print("    table bit-scale (coords*log2 M0) ~ %.3e bits; pair live ~ %.1f bits;"
          " ratio ~ %.3e" % (table_coords_256 * log2(27),
                             pair_slots_256 * m * log2(27),
                             table_slots_256 / pair_slots_256))
    check(table_slots_256 == 54_760_833_027, "256-bit table slots arithmetic")

    # coefficient growth, degree, and CRT summaries
    print("  Series truncation K=%d (%d t-coefficients); integer-lift polynomial growth:"
          % (K, K + 1))
    for s in aux_summaries:
        print("    %-22s actual degree=%2d, max|coeff|=%d (%d bits), l1=%d"
              % (s['name'], s['actual_degree'], s['actual_max_abs'],
                 max(1, s['actual_max_abs'].bit_length()), s['actual_l1']))
    print("  Auxiliary CRT summary (tight certified l1 bound vs paper-coarse uniform bound):")
    for s in aux_summaries:
        print("    %-22s D_Z=%2d primes %d vs coarse %d; modulus bits %d vs %d;"
              " points %d; interp D^2 ops %d; CRT coeffs %d; field pair mults %d"
              % (s['name'], s['DZ'], s['n_primes'], s['coarse_primes'],
                 s['modulus_bits'], s['coarse_modulus_bits'], s['total_points'],
                 s['interp_quad_ops'], s['crt_coeffs'],
                 s['field_pair_stats']['f_mul']))
    print("  Stopping outcomes:")
    print("    - geometric weights only: pair powering avoids O(JK) table and O(J) scan;")
    print("      nongeometric w_j=j+1 rejected; forced geometric ratio mismatches.")
    print("    - if all T_j are materialized to evaluate arbitrary phases, O(JK) storage")
    print("      and O(J) work per frequency are restored -> reject that interface.")
    print("    - cleared weights geometric only after reduction mod M0 are a caveat:")
    print("      auxiliary-prime pair ratio must match the reduced weight sequence.")
    print("    - scalar Fourier phase keeps D_Z J-independent (U0 scalar D_Z=2, dense D_Z=6);")
    print("      ring-valued phase z=X raises D_Z to J+2 (stress test, not the scalar table).")
    print("    - hidden savings only; leading constant sqrt(12) unchanged; no O(n^(1/3)) or")
    print("      practical ECDLP claim.")


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    t_start = time.time()
    tracemalloc.start()
    print("C12-19 radial geometric weights by pair powering -- exact toy checker")
    print("Deterministic; stdlib only; reuses codex9_interpolation_check.py.")
    R25 = test_pair_identities()
    radial_results = test_radial_ring(R25)
    aux_summaries = test_auxiliary_crt(R25)
    test_cost_accounting(R25, radial_results, aux_summaries)
    elapsed = time.time() - t_start
    cur_mem, peak_mem = tracemalloc.get_traced_memory()
    section("SUMMARY")
    print("Assertions passed: %d; failed: %d" % (ASSERT_PASS, ASSERT_FAIL))
    print("Low-coefficient equality checks: %d" % LOW_COEFF_EQ)
    print("Negative-control low-coefficient mismatches: %d; negative controls: %d"
          % (LOW_COEFF_REJ, NEG_CONTROLS))
    print("Auxiliary residue equalities (pair vs direct field scan): %d" % AUX_RESIDUE_EQ)
    print("Auxiliary extra-check-point equalities: %d" % AUX_CHECK_POINT_EQ)
    print("Peak tracemalloc Python memory: %d bytes (%.3f MiB)"
          % (peak_mem, peak_mem / (1024.0 * 1024.0)))
    print("Elapsed runtime: %.3f s" % elapsed)
    if ASSERT_FAIL:
        print("FAILURES:")
        for msg in FAIL_MESSAGES:
            print("  -", msg)
    tracemalloc.stop()
    return 0 if ASSERT_FAIL == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
